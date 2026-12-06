package main

import (
	"bufio"
	"bytes"
	"context"
	"crypto/rand"
	"crypto/subtle"
	_ "embed"
	"encoding/hex"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"net"
	"net/http"
	"net/url"
	"os"
	"os/exec"
	"os/signal"
	"path/filepath"
	"strconv"
	"strings"
	"sync"
	"syscall"
	"time"
)

//go:embed desktop.html
var desktopPage []byte

//go:embed desktop_loci.js
var desktopLoci string

var desktopRoot = flag.String("desktop-workspace", "", "Host folder mounted as /work in Docker")
var desktopProject = flag.String("desktop-project", "", "Study path inside /work")
var desktopTarget = flag.String("desktop-target", "", "Target to open first (defaults to the first project target)")
var desktopLauncher = flag.String("desktop-launcher", "", "Path to the BGCV Docker launcher")

type studyRow struct {
	Target    string `json:"target"`
	Gene      string `json:"gene"`
	Stage     string `json:"stage"`
	Status    string `json:"status"`
	Report    string `json:"report"`
	Decision  string `json:"decision_sha256"`
	Resumable bool   `json:"resumable"`
}

type studyTarget struct {
	ID   string `json:"id"`
	Gene string `json:"gene"`
}

type studyBrowser struct {
	work, project, target, launcher, origin, token string
	mu                                             sync.Mutex
	rows                                           map[string]studyRow
	job                                            string
	problem                                        string
	closing                                        bool
	workers                                        sync.WaitGroup
	reviewMu                                       sync.Mutex
	review                                         *studyReview
	saved                                          *savedProject
	title                                          string
	targets                                        []studyTarget
	sessions                                       map[string]*studyBrowser
	loadMu                                         sync.Mutex
	stageGate                                      *sync.Mutex
}

func startDesktop(noBrowser bool) error {
	if *desktopSavedProject != "" {
		project, err := readSavedProject(*desktopSavedProject)
		if err != nil {
			return err
		}
		return (&studyBrowser{saved: project}).listen(noBrowser)
	}
	if *desktopLauncher == "" {
		return errors.New("a BGCV Docker launcher is required")
	}
	work, err := filepath.EvalSymlinks(*desktopRoot)
	if err != nil {
		return err
	}
	s := &studyBrowser{work: work, project: *desktopProject, target: *desktopTarget, launcher: *desktopLauncher}
	p, err := s.hostPath(s.project)
	if err != nil {
		return err
	}
	info, err := os.Stat(p)
	if err != nil {
		return err
	}
	if !info.IsDir() && filepath.Base(p) != "project.json" {
		return errors.New("select a study folder or project.json")
	}
	if !info.IsDir() {
		s.project = filepath.ToSlash(filepath.Dir(s.project))
	}
	if err := s.loadTargets(); err != nil {
		return err
	}
	if err := s.ensureStatus(); err != nil {
		return err
	}
	return s.listen(noBrowser)
}

func (s *studyBrowser) loadTargets() error {
	filename, err := s.hostPath(s.project + "/project.json")
	if err != nil {
		return err
	}
	raw, err := os.ReadFile(filename)
	if err != nil {
		return err
	}
	var config struct {
		Name    string        `json:"name"`
		Targets []studyTarget `json:"targets"`
	}
	if err := json.Unmarshal(raw, &config); err != nil {
		return err
	}
	if len(config.Targets) == 0 {
		return errors.New("select a BGCV project with at least one target")
	}
	s.title, s.targets = config.Name, config.Targets
	if s.target == "" {
		s.target = config.Targets[0].ID
	}
	s.stageGate = &sync.Mutex{}
	s.sessions = make(map[string]*studyBrowser)
	for _, target := range config.Targets {
		if target.ID == s.target {
			s.sessions[target.ID] = s
		} else {
			s.sessions[target.ID] = &studyBrowser{
				work: s.work, project: s.project, launcher: s.launcher, target: target.ID, stageGate: s.stageGate,
			}
		}
	}
	if s.sessions[s.target] == nil {
		return fmt.Errorf("target %q is not in this project", s.target)
	}
	return nil
}

func (s *studyBrowser) listen(noBrowser bool) error {
	listener, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		return err
	}
	defer listener.Close()
	var token [32]byte
	if _, err = rand.Read(token[:]); err != nil {
		return err
	}
	s.origin = "http://" + listener.Addr().String()
	s.token = hex.EncodeToString(token[:])
	sessions := []*studyBrowser{s}
	if len(s.sessions) != 0 {
		sessions = sessions[:0]
		for _, session := range s.sessions {
			session.origin = s.origin
			sessions = append(sessions, session)
		}
	}
	address := s.origin + "/?study_token=" + s.token
	fmt.Println("Open BGCV project:", address)
	fmt.Println("Keep this terminal open while using the study in your browser.")
	if !noBrowser {
		openReviewBrowser(address)
	}
	server := &http.Server{Handler: http.HandlerFunc(s.serve), ReadHeaderTimeout: 10 * time.Second}
	signals := make(chan os.Signal, 1)
	signal.Notify(signals, os.Interrupt, syscall.SIGTERM)
	defer signal.Stop(signals)
	done := make(chan struct{})
	defer close(done)
	go func() {
		select {
		case <-signals:
			for _, session := range sessions {
				session.mu.Lock()
				session.closing = true
				session.mu.Unlock()
			}
			_ = server.Close()
		case <-done:
		}
	}()
	err = server.Serve(listener)
	for _, session := range sessions {
		session.workers.Wait()
		session.closeReview()
	}
	if errors.Is(err, http.ErrServerClosed) {
		return nil
	}
	return err
}

func (s *studyBrowser) hostPath(path string) (string, error) {
	if path == "/work" {
		return s.work, nil
	}
	if !strings.HasPrefix(path, "/work/") {
		return "", errors.New("project paths must be inside /work")
	}
	host, err := safePath(s.work, strings.TrimPrefix(path, "/work/"))
	if err != nil {
		return "", err
	}
	resolved, err := filepath.EvalSymlinks(host)
	if err != nil {
		return "", err
	}
	if _, err = safePath(s.work, relativeOrAbsolute(s.work, resolved)); err != nil {
		return "", err
	}
	return resolved, nil
}

func relativeOrAbsolute(root, path string) string {
	relative, err := filepath.Rel(root, path)
	if err != nil {
		return path
	}
	return relative
}

func (s *studyBrowser) command(args ...string) *exec.Cmd {
	return exec.Command("bash", append([]string{s.launcher, s.work}, args...)...)
}

func (s *studyBrowser) projectCommand(action string, args ...string) ([]byte, error) {
	cmd := s.command(append([]string{"project", action, "--project", s.project}, args...)...)
	var stderr bytes.Buffer
	cmd.Stderr = &stderr
	result, err := cmd.Output()
	if err != nil {
		message := strings.TrimSpace(stderr.String())
		if message == "" {
			message = strings.TrimSpace(string(result))
		}
		if len(message) > 4000 {
			message = message[len(message)-4000:]
		}
		return nil, fmt.Errorf("%s: %w\n%s", action, err, message)
	}
	return result, nil
}

func (s *studyBrowser) targetCommand(action string, args ...string) ([]byte, error) {
	return s.projectCommand(action, append([]string{"--target", s.target}, args...)...)
}

func (s *studyBrowser) status() (map[string]studyRow, error) {
	result, err := s.targetCommand("status", "--json")
	if err != nil {
		return nil, err
	}
	var rows []studyRow
	if err = json.Unmarshal(result, &rows); err != nil {
		return nil, err
	}
	scoped := map[string]studyRow{}
	for _, row := range rows {
		if row.Target == s.target {
			scoped[row.Stage] = row
		}
	}
	if scoped["stage1"].Target == "" {
		return nil, fmt.Errorf("target %q is not in this project", s.target)
	}
	return scoped, nil
}

func (s *studyBrowser) ensureStatus() error {
	s.loadMu.Lock()
	defer s.loadMu.Unlock()
	s.mu.Lock()
	loaded := s.rows != nil
	s.mu.Unlock()
	if loaded {
		return nil
	}
	rows, err := s.status()
	if err != nil {
		return err
	}
	s.mu.Lock()
	s.rows = rows
	s.mu.Unlock()
	return nil
}

func (s *studyBrowser) serve(w http.ResponseWriter, r *http.Request) {
	w.Header().Set("Cache-Control", "no-store")
	w.Header().Set("Referrer-Policy", "no-referrer")
	w.Header().Set("X-Content-Type-Options", "nosniff")
	if r.Host != strings.TrimPrefix(s.origin, "http://") {
		http.Error(w, "Use the BGCV address printed by the launcher", http.StatusForbidden)
		return
	}
	cookieName := "bgcv_study_" + strings.TrimPrefix(s.origin, "http://127.0.0.1:")
	match := func(token string) bool { return subtle.ConstantTimeCompare([]byte(token), []byte(s.token)) == 1 }
	if r.Method == http.MethodGet && r.URL.Path == "/" && match(r.URL.Query().Get("study_token")) {
		http.SetCookie(w, &http.Cookie{Name: cookieName, Value: s.token, Path: "/", HttpOnly: true, SameSite: http.SameSiteStrictMode})
		http.Redirect(w, r, "/", http.StatusSeeOther)
		return
	}
	cookie, err := r.Cookie(cookieName)
	if err != nil || !match(cookie.Value) || (r.Method == http.MethodPost && r.Header.Get("Origin") != s.origin) {
		http.Error(w, "Open BGCV using the link from its launcher", http.StatusForbidden)
		return
	}
	if r.Method == http.MethodGet && r.URL.Path == "/" {
		w.Header().Set("Content-Type", "text/html; charset=utf-8")
		_, _ = w.Write(desktopPage)
		return
	}
	if s.saved != nil {
		s.saved.serve(w, r)
		return
	}
	session := s
	if resource, scoped := strings.CutPrefix(r.URL.Path, "/targets/"); scoped {
		id, rest, found := strings.Cut(resource, "/")
		session = s.sessions[id]
		if !found || session == nil {
			http.NotFound(w, r)
			return
		}
		r = r.Clone(r.Context())
		r.URL.Path = "/" + rest
		r.URL.RawPath = ""
	} else if r.URL.Path == "/state" && r.URL.Query().Get("target") != "" {
		session = s.sessions[r.URL.Query().Get("target")]
		if session == nil {
			http.NotFound(w, r)
			return
		}
	}
	if err := session.ensureStatus(); err != nil {
		fail(w, err)
		return
	}
	session.serveTarget(w, r, s.title, s.targets)
}

func (s *studyBrowser) serveTarget(w http.ResponseWriter, r *http.Request, title string, targets []studyTarget) {
	switch {
	case r.Method == http.MethodGet && r.URL.Path == "/state":
		s.mu.Lock()
		defer s.mu.Unlock()
		writeJSON(w, map[string]any{"rows": s.rows, "job": s.job, "error": s.problem, "name": title, "target": s.target, "targets": targets})
	case (r.Method == http.MethodGet || r.Method == http.MethodPost) && r.URL.Path == "/draft/loci":
		s.locusDraft(w, r)
	case (r.Method == http.MethodGet || r.Method == http.MethodHead) && strings.HasPrefix(r.URL.Path, "/reports/"):
		s.serveReport(w, r)
	case r.Method == http.MethodPost && r.URL.Path == "/review":
		s.mu.Lock()
		available := s.job == "" && !s.closing && stage2Reviewable(s.rows["stage2"])
		s.mu.Unlock()
		if !available {
			http.Error(w, "Coding models must be prepared first", http.StatusConflict)
			return
		}
		address, err := s.openReview()
		if err != nil {
			fail(w, err)
			return
		}
		writeJSON(w, map[string]string{"url": address})
	case r.Method == http.MethodPost && strings.HasPrefix(r.URL.Path, "/run/"):
		s.submit(w, r, strings.TrimPrefix(r.URL.Path, "/run/"))
	default:
		http.NotFound(w, r)
	}
}

func stage1Reviewable(row studyRow) bool {
	switch row.Status {
	case "awaiting_review", "reviewed", "review_incomplete", "closed_no_selection":
		return row.Report != ""
	}
	return false
}

func stage2Reviewable(row studyRow) bool {
	switch row.Status {
	case "awaiting_review", "awaiting_model_review", "reviewed":
		return true
	}
	return false
}

func (s *studyBrowser) serveReport(w http.ResponseWriter, r *http.Request) {
	stage, name, ok := strings.Cut(strings.TrimPrefix(r.URL.Path, "/reports/"), "/")
	if !ok || (stage != "stage1" && stage != "stage4") || name == "" {
		http.NotFound(w, r)
		return
	}
	s.mu.Lock()
	row := s.rows[stage]
	s.mu.Unlock()
	if (stage == "stage1" && !stage1Reviewable(row)) || (stage == "stage4" && (row.Report == "" || row.Status != "completed")) {
		http.NotFound(w, r)
		return
	}
	report, _, _ := strings.Cut(row.Report, "?")
	root := filepath.ToSlash(filepath.Dir(report))
	if _, err := safePath(root, name); err != nil {
		http.NotFound(w, r)
		return
	}
	file, err := s.hostPath(root + "/" + name)
	if err != nil {
		http.NotFound(w, r)
		return
	}
	resolvedRoot, err := s.hostPath(root)
	if err != nil {
		http.NotFound(w, r)
		return
	}
	if _, err := safePath(resolvedRoot, relativeOrAbsolute(resolvedRoot, file)); err != nil {
		http.NotFound(w, r)
		return
	}
	info, err := os.Stat(file)
	if err != nil || !info.Mode().IsRegular() {
		http.NotFound(w, r)
		return
	}
	if stage == "stage1" && name == "report.html" {
		page, err := os.ReadFile(file)
		if err != nil {
			fail(w, err)
			return
		}
		w.Header().Set("Content-Type", "text/html; charset=utf-8")
		html := string(page)
		if end := strings.LastIndex(html, "</body>"); end >= 0 {
			html = html[:end] + "<script>" + desktopLoci + "</script>" + html[end:]
		}
		_, _ = io.WriteString(w, html)
		return
	}
	http.ServeFile(w, r, file)
}

func (s *studyBrowser) submit(w http.ResponseWriter, r *http.Request, operation string) {
	var body []byte
	switch operation {
	case "discover":
	case "models", "report":
		var err error
		body, err = io.ReadAll(http.MaxBytesReader(w, r.Body, stage4BodyLimit))
		if err != nil || len(bytes.TrimSpace(body)) == 0 {
			http.Error(w, "A complete review submission is required", http.StatusBadRequest)
			return
		}
	default:
		http.NotFound(w, r)
		return
	}
	s.mu.Lock()
	if s.closing || s.job != "" {
		s.mu.Unlock()
		http.Error(w, "A stage is already running", http.StatusConflict)
		return
	}
	rows := s.rows
	switch operation {
	case "discover":
		if rows["stage1"].Status != "ready" && rows["stage1"].Status != "failed" && rows["stage1"].Status != "completed_with_errors" && rows["stage1"].Status != "running_or_interrupted" && rows["stage1"].Status != "stale" {
			s.mu.Unlock()
			http.Error(w, "This search already has a result", http.StatusConflict)
			return
		}
	case "models":
		if !stage1Reviewable(rows["stage1"]) {
			s.mu.Unlock()
			http.Error(w, "Discover candidate loci first", http.StatusConflict)
			return
		}
	case "report":
		if !stage2Reviewable(rows["stage2"]) {
			s.mu.Unlock()
			http.Error(w, "Prepare and review coding models first", http.StatusConflict)
			return
		}
	}
	if s.stageGate != nil && !s.stageGate.TryLock() {
		s.mu.Unlock()
		http.Error(w, "A calculation is already running for another gene in this project.", http.StatusConflict)
		return
	}
	s.job, s.problem = operation, ""
	s.workers.Add(1)
	s.mu.Unlock()
	go func() {
		defer s.workers.Done()
		if s.stageGate != nil {
			defer s.stageGate.Unlock()
		}
		err := s.run(operation, body, rows)
		refreshed, statusErr := s.status()
		s.mu.Lock()
		defer s.mu.Unlock()
		if statusErr == nil {
			s.rows = refreshed
		}
		if err != nil {
			s.problem = err.Error()
		} else if statusErr != nil {
			s.problem = statusErr.Error()
		}
		s.job = ""
	}()
	w.WriteHeader(http.StatusAccepted)
}

func (s *studyBrowser) saveDecision(name string, body []byte) (string, error) {
	project, err := s.hostPath(s.project)
	if err != nil {
		return "", err
	}
	parent := filepath.Join(project, ".gcf", "browser-inputs")
	if err := os.MkdirAll(parent, 0700); err != nil {
		return "", err
	}
	folder, err := os.MkdirTemp(parent, "decision-")
	if err != nil {
		return "", err
	}
	path := filepath.Join(folder, name)
	if err := os.WriteFile(path, body, 0600); err != nil {
		return "", err
	}
	return "/work/" + filepath.ToSlash(relativeOrAbsolute(s.work, path)), nil
}

func (s *studyBrowser) run(operation string, body []byte, rows map[string]studyRow) error {
	stage, row := "discover", rows["stage1"]
	switch operation {
	case "models":
		path, err := s.saveDecision("loci.decisions.tsv", body)
		if err != nil {
			return err
		}
		result, err := s.targetCommand("decisions", "--stage", "discover", "--file", path)
		if err != nil {
			return err
		}
		var receipt struct {
			Ready    bool `json:"ready"`
			Selected int  `json:"selected"`
		}
		if err = json.Unmarshal(result, &receipt); err != nil {
			return err
		}
		if !receipt.Ready || receipt.Selected == 0 {
			return errors.New("No loci are selected for model preparation. Reopen the locus review and choose a locus to continue.")
		}
		stage = "prepare-models"
	case "report":
		path, err := s.saveDecision("review.json", body)
		if err != nil {
			return err
		}
		if _, err = s.targetCommand("handoff", "--file", path); err != nil {
			return err
		}
		stage = "report"
	}
	// The handoff can make an earlier result stale. Recheck the project before choosing a run mode.
	if operation != "discover" {
		current, err := s.status()
		if err != nil {
			return err
		}
		row = current[map[string]string{"models": "stage2", "report": "stage4"}[operation]]
	}
	args := []string{"--stage", stage}
	switch {
	case row.Resumable && operation == "models":
		args = append(args, "--resume")
	case row.Status == "stale" || row.Status == "failed" || row.Status == "completed_with_errors" || row.Status == "running_or_interrupted":
		args = append(args, "--new-attempt")
	}
	_, err := s.targetCommand("run", args...)
	return err
}

type studyReview struct {
	address string
	name    string
	done    chan struct{}
}

func (s *studyBrowser) openReview() (string, error) {
	s.reviewMu.Lock()
	defer s.reviewMu.Unlock()
	result, err := s.targetCommand("review")
	if err != nil {
		return "", err
	}
	var record struct {
		ID     string `json:"alignment_review_id"`
		Action string `json:"action"`
	}
	if err = json.Unmarshal(result, &record); err != nil {
		return "", err
	}
	if record.Action == "inspect_preparation" || record.ID == "" || strings.ContainsAny(record.ID, "/\\") || record.ID == "." || record.ID == ".." {
		return "", errors.New("open the preparation report to resolve model errors before review")
	}
	reviewPath := s.project + "/.gcf/browser-apps/" + record.ID
	if s.review != nil && strings.HasSuffix(s.review.name, "-"+record.ID) {
		select {
		case <-s.review.done:
			s.review = nil
		default:
			if s.review.address != "" {
				return s.review.address, nil
			}
		}
	}
	s.stopReview()
	if _, err = s.hostPath(reviewPath + "/review_data.json"); errors.Is(err, os.ErrNotExist) {
		if _, err = s.targetCommand("review", "--app-out", reviewPath); err != nil {
			return "", err
		}
	} else if err != nil {
		return "", err
	}
	listener, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		return "", err
	}
	port := strconv.Itoa(listener.Addr().(*net.TCPAddr).Port)
	_ = listener.Close()
	name := "bgcv-review-" + port + "-" + record.ID
	cmd := s.command("review-browser", reviewPath)
	cmd.Env = append(os.Environ(), "BGCV_REVIEW_PORT="+port, "BGCV_REVIEW_CONTAINER="+name, "BGCV_DESKTOP_ORIGIN="+s.origin)
	pipe, err := cmd.StdoutPipe()
	if err != nil {
		return "", err
	}
	cmd.Stderr = os.Stderr
	if err := cmd.Start(); err != nil {
		return "", err
	}
	review := &studyReview{name: name, done: make(chan struct{})}
	s.review = review
	ready := make(chan string, 1)
	go func() {
		defer close(review.done)
		scanner := bufio.NewScanner(pipe)
		for scanner.Scan() {
			address, ok := strings.CutPrefix(scanner.Text(), "Open: ")
			if !ok {
				continue
			}
			u, err := url.Parse(address)
			if err == nil && u.Scheme == "http" && u.Host == "127.0.0.1:"+port && u.Query().Get("review_token") != "" {
				ready <- address
			}
		}
		_ = cmd.Wait()
	}()
	select {
	case address := <-ready:
		review.address = address
		return address, nil
	case <-review.done:
		return "", errors.New("the local review runner stopped before opening")
	case <-time.After(45 * time.Second):
		s.stopReview()
		return "", errors.New("the local review runner did not start in time")
	}
}

func (s *studyBrowser) stopReview() {
	if s.review == nil {
		return
	}
	select {
	case <-s.review.done:
	default:
		ctx, cancel := context.WithTimeout(context.Background(), 15*time.Second)
		defer cancel()
		_ = exec.CommandContext(ctx, "docker", "stop", s.review.name).Run()
	}
	s.review = nil
}

func (s *studyBrowser) closeReview() {
	s.reviewMu.Lock()
	defer s.reviewMu.Unlock()
	s.stopReview()
}
