package main

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"strings"
	"time"
)

const stage4BodyLimit = 64 << 20

type stage4Envelope struct {
	SHA     string `json:"sha256"`
	Payload string `json:"payload"`
}

type stage4Input struct {
	SourceReviewID    string `json:"source_review_id"`
	AlignmentReviewID string `json:"alignment_review_id"`
	Members           []Sequence
	Analyses          map[string]struct {
		Alignment Result
		Tree      Result
	}
}

func (a *App) checkStage4Input(envelope stage4Envelope) error {
	if digest([]byte(envelope.Payload)) != envelope.SHA {
		return errors.New("Stage 4 input checksum differs")
	}
	var input stage4Input
	if err := json.Unmarshal([]byte(envelope.Payload), &input); err != nil {
		return err
	}
	if input.SourceReviewID != a.data.SourceReviewID || input.AlignmentReviewID != a.data.ReviewID || len(input.Analyses) == 0 {
		return errors.New("Stage 4 input belongs to a different review session")
	}
	for _, member := range input.Members {
		known, ok := a.byID[member.ID]
		var expected, supplied any
		if !ok || known.Protein != member.Protein || known.CDS != member.CDS || known.Group != member.Group || known.Reference != member.Reference || known.Label != member.Label ||
			json.Unmarshal(known.Metadata, &expected) != nil || json.Unmarshal(member.Metadata, &supplied) != nil || !reflect.DeepEqual(expected, supplied) {
			return fmt.Errorf("Model differs from the working session: %s", member.ID)
		}
	}
	for group, analysis := range input.Analyses {
		for _, supplied := range []Result{analysis.Alignment, analysis.Tree} {
			saved, err := a.verifiedResult(supplied.ID)
			if err != nil {
				return err
			}
			if saved.ReviewID != a.data.ReviewID || saved.Group != group {
				return errors.New("Saved result belongs to a different review group")
			}
			if err = scaledTreeViews(&saved); err != nil {
				return err
			}
			// The checkpoint endpoint returns this same typed representation.
			// Re-encoding normalizes JSON map order and numeric types.
			expected, err := json.Marshal(saved)
			if err != nil {
				return err
			}
			actual, err := json.Marshal(supplied)
			if err != nil {
				return err
			}
			if digest(expected) != digest(actual) {
				return errors.New("Stage 4 input differs from the saved alignment or tree")
			}
		}
	}
	return nil
}

func (a *App) runStage4(input, report string, verifyExisting bool) error {
	args := []string{"-m", "genecontext", "stage4", "--handoff", input, "--review-app", a.root, "--out", report, "--structure-provider", "none"}
	if verifyExisting {
		args = append(args, "--verify-existing")
	} else if a.stage4Structures != "" {
		args = append(args, "--structures", a.stage4Structures)
	}
	// A cold automatic S run may need full-proteome reciprocal searches.
	ctx, cancel := context.WithTimeout(context.Background(), 6*time.Hour)
	defer cancel()
	log, err := exec.CommandContext(ctx, a.stage4Python, args...).CombinedOutput()
	if ctx.Err() != nil {
		return errors.New("Stage 4 operation timed out")
	}
	if err != nil {
		return fmt.Errorf("Stage 4 operation failed: %s", strings.TrimSpace(string(log)))
	}
	return nil
}

func (a *App) saveStage4(envelope stage4Envelope) (string, error) {
	if err := a.checkStage4Input(envelope); err != nil {
		return "", err
	}
	var catalogueSHA string
	if a.stage4Structures != "" {
		raw, err := os.ReadFile(a.stage4Structures)
		if err != nil {
			return "", err
		}
		catalogueSHA = digest(raw)
	}
	// New source inputs or scoring code must create a new result rather than
	// returning the previous dossier under the same handoff-only key.
	ctx, cancel := context.WithTimeout(context.Background(), 5*time.Minute)
	defer cancel()
	identity, err := exec.CommandContext(ctx, a.stage4Python, "-m", "genecontext.synteny_auto", "--runtime-identity", a.root).CombinedOutput()
	if err != nil {
		return "", fmt.Errorf("Cannot verify automatic synteny inputs: %s", strings.TrimSpace(string(identity)))
	}
	identityText := strings.TrimSpace(string(identity))
	if len(identityText) != 64 || !validResultID(identityText) {
		return "", errors.New("Invalid automatic synteny input identity")
	}
	id := digest([]byte(envelope.SHA + ":" + catalogueSHA + ":" + identityText))
	base := filepath.Join(a.root, "stage4-results")
	final := filepath.Join(base, id)
	href := "/stage4-results/" + id + "/dossier/report.html"
	raw, err := json.Marshal(envelope)
	if err != nil {
		return "", err
	}
	verifyExisting := func() (string, error) {
		input := filepath.Join(final, "Stage4-input.json")
		saved, err := os.ReadFile(input)
		if err != nil {
			return "", err
		}
		if !bytes.Equal(saved, raw) {
			return "", errors.New("Saved Stage 4 input differs from the selected handoff")
		}
		if err = a.runStage4(input, filepath.Join(final, "dossier"), true); err != nil {
			return "", err
		}
		return href, nil
	}
	if _, err := os.Stat(final); err == nil {
		return verifyExisting()
	} else if !os.IsNotExist(err) {
		return "", err
	}
	if err := os.MkdirAll(base, 0755); err != nil {
		return "", err
	}
	temp, err := os.MkdirTemp(base, ".pending-")
	if err != nil {
		return "", err
	}
	defer os.RemoveAll(temp)
	input := filepath.Join(temp, "Stage4-input.json")
	if err = os.WriteFile(input, raw, 0600); err != nil {
		return "", err
	}
	report := filepath.Join(temp, "dossier")
	if err = a.runStage4(input, report, false); err != nil {
		return "", err
	}
	if _, err = os.Stat(filepath.Join(report, "seal.json")); err != nil {
		return "", errors.New("Stage 4 producer did not save a sealed report")
	}
	if err = os.Rename(temp, final); err != nil {
		if _, existing := os.Stat(final); existing != nil {
			return "", err
		}
		return verifyExisting()
	}
	return href, nil
}

func (a *App) handleStage4(w http.ResponseWriter, r *http.Request) {
	if a.stage4Python == "" {
		http.Error(w, "Start the app with gene-context review-workflow to open Stage 4 here", http.StatusNotFound)
		return
	}
	if r.Method != http.MethodPost {
		http.Error(w, "POST required", http.StatusMethodNotAllowed)
		return
	}
	a.mu.Lock()
	if a.busy || a.closing {
		a.mu.Unlock()
		http.Error(w, "Wait for the current operation", http.StatusConflict)
		return
	}
	a.busy = true
	a.mu.Unlock()
	defer func() {
		a.mu.Lock()
		a.busy = false
		a.mu.Unlock()
		a.touch()
	}()

	r.Body = http.MaxBytesReader(w, r.Body, stage4BodyLimit)
	decoder := json.NewDecoder(r.Body)
	var envelope stage4Envelope
	if err := decoder.Decode(&envelope); err != nil {
		fail(w, err)
		return
	}
	if err := decoder.Decode(new(json.RawMessage)); err != io.EOF {
		fail(w, errors.New("Expected one Stage 4 input"))
		return
	}
	href, err := a.saveStage4(envelope)
	if err != nil {
		fail(w, err)
		return
	}
	writeJSON(w, map[string]string{"report": href})
}

func (a *App) handleSnapshotReview(w http.ResponseWriter, r *http.Request) {
	parts := strings.Split(strings.TrimPrefix(r.URL.Path, "/api/stage4-review/"), "/")
	if a.stage4Python == "" || len(parts) != 2 || len(parts[0]) != 64 || !validResultID(parts[0]) {
		http.NotFound(w, r)
		return
	}
	id, action := parts[0], parts[1]
	methods := map[string]string{"manifest": http.MethodGet, "state": http.MethodGet,
		"assess": http.MethodPost, "save": http.MethodPost}
	if methods[action] == "" {
		http.NotFound(w, r)
		return
	}
	if r.Method != methods[action] {
		http.Error(w, "Unexpected request method", http.StatusMethodNotAllowed)
		return
	}
	root := filepath.Join(a.root, "stage4-results", id, "dossier")
	resolved, err := filepath.EvalSymlinks(root)
	relative, relErr := filepath.Rel(a.root, resolved)
	if err != nil || relErr != nil || relative != filepath.Join("stage4-results", id, "dossier") {
		http.NotFound(w, r)
		return
	}

	a.stage4ReviewMu.Lock()
	defer a.stage4ReviewMu.Unlock()
	ctx, cancel := context.WithTimeout(r.Context(), 45*time.Second)
	defer cancel()
	command := exec.CommandContext(ctx, a.stage4Python, "-m", "genecontext.review_workflow", resolved, action)
	if r.Method == http.MethodPost {
		command.Stdin = http.MaxBytesReader(w, r.Body, stage4BodyLimit)
	}
	var stderr strings.Builder
	command.Stderr = &stderr
	raw, err := command.Output()
	if err != nil || !json.Valid(raw) {
		w.Header().Set("Content-Type", "application/json")
		w.WriteHeader(http.StatusBadRequest)
		writeJSON(w, map[string]string{"error": strings.TrimSpace(stderr.String())})
		return
	}
	w.Header().Set("Content-Type", "application/json")
	w.Write(raw)
}
