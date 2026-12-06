package main

import (
	"encoding/hex"
	"encoding/json"
	"errors"
	"io"
	"net/http"
	"os"
	"path/filepath"
	"strings"
)

func (s *studyBrowser) locusDraft(w http.ResponseWriter, r *http.Request) {
	s.mu.Lock()
	row := s.rows["stage1"]
	s.mu.Unlock()
	if !stage1Reviewable(row) {
		http.NotFound(w, r)
		return
	}
	report, _, _ := strings.Cut(row.Report, "?")
	folder, err := s.hostPath(filepath.ToSlash(filepath.Dir(report)))
	if err != nil {
		fail(w, err)
		return
	}
	project, err := s.hostPath(s.project)
	if err != nil {
		fail(w, err)
		return
	}
	name := filepath.Base(folder) + ".json"
	browserDrafts := filepath.Join(project, ".gcf", "browser-drafts")
	draft := filepath.Join(browserDrafts, s.target, name)
	if r.Method == http.MethodGet {
		data, err := os.ReadFile(draft)
		if errors.Is(err, os.ErrNotExist) && s.target != "" {
			// A saved draft from an older browser can only follow its original review.
			if old, oldErr := os.ReadFile(filepath.Join(browserDrafts, name)); oldErr == nil && matchingLocusDraft(folder, old) {
				data, err = old, nil
			}
		}
		switch {
		case err == nil:
			w.Header().Set("Content-Type", "application/json")
			_, _ = w.Write(data)
		case errors.Is(err, os.ErrNotExist):
			s.savedLocusChoices(w, project, row.Decision)
		default:
			fail(w, err)
		}
		return
	}
	body, err := io.ReadAll(http.MaxBytesReader(w, r.Body, stage4BodyLimit))
	if err != nil || !matchingLocusDraft(folder, body) {
		http.Error(w, "The draft does not belong to the current locus report", http.StatusBadRequest)
		return
	}
	if err := writeLocusDraft(draft, body); err != nil {
		fail(w, err)
		return
	}
	w.WriteHeader(http.StatusNoContent)
}

func matchingLocusDraft(folder string, body []byte) bool {
	manifest, err := os.ReadFile(filepath.Join(folder, "manifest.json"))
	if err != nil {
		return false
	}
	var source, submitted struct {
		ID     string `json:"review_id"`
		Schema string `json:"schema"`
	}
	return json.Unmarshal(body, &submitted) == nil && json.Unmarshal(manifest, &source) == nil &&
		source.ID != "" && submitted.ID == source.ID &&
		(submitted.Schema == "stage1_pair_draft_v1" || submitted.Schema == "stage1_pair_draft_v2")
}

func (s *studyBrowser) savedLocusChoices(w http.ResponseWriter, project, fingerprint string) {
	if _, err := hex.DecodeString(fingerprint); err != nil || len(fingerprint) != 64 {
		w.WriteHeader(http.StatusNoContent)
		return
	}
	for _, format := range []struct{ suffix, contentType string }{
		{".json", "application/json"}, {".tsv", "text/tab-separated-values; charset=utf-8"},
	} {
		path := filepath.Join(project, ".gcf", "decisions", fingerprint[:2], fingerprint+format.suffix)
		data, err := os.ReadFile(path)
		if errors.Is(err, os.ErrNotExist) {
			continue
		}
		if err != nil || digest(data) != fingerprint {
			http.Error(w, "The saved locus choices could not be verified", http.StatusConflict)
			return
		}
		w.Header().Set("Content-Type", format.contentType)
		_, _ = w.Write(data)
		return
	}
	w.WriteHeader(http.StatusNoContent)
}

func writeLocusDraft(path string, body []byte) error {
	parent := filepath.Dir(path)
	if err := os.MkdirAll(parent, 0700); err != nil {
		return err
	}
	file, err := os.CreateTemp(parent, ".loci-")
	if err != nil {
		return err
	}
	defer os.Remove(file.Name())
	_, err = file.Write(body)
	closeErr := file.Close()
	if err != nil {
		return err
	}
	if closeErr != nil {
		return closeErr
	}
	return os.Rename(file.Name(), path)
}
