package main

import (
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func studyTestRoot(t *testing.T) string {
	t.Helper()
	work, err := filepath.EvalSymlinks(t.TempDir())
	if err != nil {
		t.Fatal(err)
	}
	return work
}

func TestStudyBrowserRequiresLoopbackSession(t *testing.T) {
	s := &studyBrowser{origin: "http://127.0.0.1:9876", token: strings.Repeat("a", 64)}
	request := func(method, host, path, origin string, cookie *http.Cookie) *httptest.ResponseRecorder {
		r := httptest.NewRequest(method, "http://"+host+path, nil)
		r.Header.Set("Origin", origin)
		if cookie != nil {
			r.AddCookie(cookie)
		}
		w := httptest.NewRecorder()
		s.serve(w, r)
		return w
	}
	host := "127.0.0.1:9876"
	start := request(http.MethodGet, host, "/?study_token="+s.token, "", nil)
	if start.Code != http.StatusSeeOther {
		t.Fatalf("launcher redirect: %d", start.Code)
	}
	cookies := start.Result().Cookies()
	if len(cookies) != 1 || cookies[0].Name != "bgcv_study_9876" || !cookies[0].HttpOnly || cookies[0].SameSite != http.SameSiteStrictMode {
		t.Fatalf("unexpected session cookie: %v", cookies)
	}
	for _, r := range []*httptest.ResponseRecorder{
		request(http.MethodGet, host, "/state", "", nil),
		request(http.MethodGet, "remote.invalid:9876", "/state", "", cookies[0]),
		request(http.MethodPost, host, "/run/discover", "http://elsewhere.invalid", cookies[0]),
	} {
		if r.Code != http.StatusForbidden {
			t.Fatalf("unexpected request accepted: %d", r.Code)
		}
	}
}

func TestStudyBrowserAddsHandoffToSavedLocusReport(t *testing.T) {
	work := studyTestRoot(t)
	path := filepath.Join(work, "discovery")
	if err := os.Mkdir(path, 0700); err != nil {
		t.Fatal(err)
	}
	original := "<!doctype html><body>Saved evidence</body>"
	if err := os.WriteFile(filepath.Join(path, "report.html"), []byte(original), 0600); err != nil {
		t.Fatal(err)
	}
	s := &studyBrowser{work: work, rows: map[string]studyRow{
		"stage1": {Status: "awaiting_review", Report: "/work/discovery/report.html"},
		"stage4": {Status: "stale", Report: "/work/discovery/report.html"},
	}}
	load := func(url string) *httptest.ResponseRecorder {
		w := httptest.NewRecorder()
		s.serveReport(w, httptest.NewRequest(http.MethodGet, url, nil))
		return w
	}
	result := load("/reports/stage1/report.html")
	if result.Code != http.StatusOK || !strings.Contains(result.Body.String(), "Use saved loci and prepare models") {
		t.Fatalf("saved report did not receive the handoff control: %d", result.Code)
	}
	b, err := os.ReadFile(filepath.Join(path, "report.html"))
	if err != nil || string(b) != original {
		t.Fatal("serving the report changed its saved evidence")
	}
	for _, url := range []string{"/reports/stage1/../project.json", "/reports/stage4/report.html"} {
		if response := load(url); response.Code != http.StatusNotFound {
			t.Fatalf("%s returned %d", url, response.Code)
		}
	}
}

func TestStudyBrowserRestoresRegisteredChoicesAndDrafts(t *testing.T) {
	work := studyTestRoot(t)
	run := filepath.Join(work, ".gcf", "runs", "gene", "stage1", "test-run")
	if err := os.MkdirAll(run, 0700); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(filepath.Join(run, "manifest.json"), []byte(`{"review_id":"test-review"}`), 0600); err != nil {
		t.Fatal(err)
	}
	choices := []byte("review_id\tdecision\ntest-review\tinspect\n")
	hash := digest(choices)
	folder := filepath.Join(work, ".gcf", "decisions", hash[:2])
	if err := os.MkdirAll(folder, 0700); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(filepath.Join(folder, hash+".tsv"), choices, 0600); err != nil {
		t.Fatal(err)
	}
	rows := map[string]studyRow{"stage1": {Status: "reviewed", Decision: hash, Report: "/work/.gcf/runs/gene/stage1/test-run/report.html"}}
	request := func(s *studyBrowser, method, content string) *httptest.ResponseRecorder {
		w := httptest.NewRecorder()
		s.locusDraft(w, httptest.NewRequest(method, "/draft/loci", strings.NewReader(content)))
		return w
	}
	s := &studyBrowser{work: work, project: "/work", rows: rows}
	if result := request(s, http.MethodGet, ""); result.Code != http.StatusOK || result.Body.String() != string(choices) {
		t.Fatal("registered TSV was not restored")
	}
	if result := request(s, http.MethodPost, `{"schema":"stage1_pair_draft_v1","review_id":"different-review"}`); result.Code != http.StatusBadRequest {
		t.Fatal("a draft from a different search was accepted")
	}
	draft := `{"schema":"stage1_pair_draft_v1","review_id":"test-review","pairs":[]}`
	if result := request(s, http.MethodPost, draft); result.Code != http.StatusNoContent {
		t.Fatalf("draft was not accepted: %s", result.Body.String())
	}
	reopened := &studyBrowser{work: work, project: "/work", rows: rows}
	if result := request(reopened, http.MethodGet, ""); result.Code != http.StatusOK || result.Body.String() != draft {
		t.Fatal("draft was not restored in the new session")
	}
}

func TestStudyBrowserRoutesReportsAndDraftsToSelectedGene(t *testing.T) {
	work := studyTestRoot(t)
	root := &studyBrowser{
		work: work, project: "/work", target: "first", title: "Two genes",
		origin: "http://127.0.0.1:9876", token: strings.Repeat("f", 64),
		targets: []studyTarget{{ID: "first", Gene: "FIRST"}, {ID: "second", Gene: "SECOND"}},
	}
	root.sessions = map[string]*studyBrowser{"first": root, "second": {work: work, project: "/work", target: "second"}}
	for id, session := range root.sessions {
		folder := filepath.Join(work, id, "discovery")
		if err := os.MkdirAll(folder, 0700); err != nil {
			t.Fatal(err)
		}
		for name, content := range map[string]string{
			"manifest.json": `{"review_id":"` + id + `"}`,
			"report.html":   "<body>" + id + " candidate loci</body>",
		} {
			if err := os.WriteFile(filepath.Join(folder, name), []byte(content), 0600); err != nil {
				t.Fatal(err)
			}
		}
		session.rows = map[string]studyRow{
			"stage1": {Target: id, Status: "awaiting_review", Report: "/work/" + id + "/discovery/report.html"},
		}
	}
	request := func(method, path, body string) *httptest.ResponseRecorder {
		r := httptest.NewRequest(method, root.origin+path, strings.NewReader(body))
		r.AddCookie(&http.Cookie{Name: "bgcv_study_9876", Value: root.token})
		r.Header.Set("Origin", root.origin)
		w := httptest.NewRecorder()
		root.serve(w, r)
		return w
	}
	for _, id := range []string{"first", "second"} {
		if state := request(http.MethodGet, "/state?target="+id, ""); state.Code != http.StatusOK ||
			!strings.Contains(state.Body.String(), `"target":"`+id+`"`) {
			t.Fatalf("wrong selected gene state: %s", state.Body.String())
		}
		prefix := "/targets/" + id
		report := request(http.MethodGet, prefix+"/reports/stage1/report.html", "")
		if report.Code != http.StatusOK || !strings.Contains(report.Body.String(), id+" candidate loci") {
			t.Fatalf("wrong report for %s: %d", id, report.Code)
		}
		draft := `{"schema":"stage1_pair_draft_v1","review_id":"` + id + `","pairs":[]}`
		if saved := request(http.MethodPost, prefix+"/draft/loci", draft); saved.Code != http.StatusNoContent {
			t.Fatalf("could not save %s: %s", id, saved.Body.String())
		}
	}
	for _, id := range []string{"first", "second"} {
		result := request(http.MethodGet, "/targets/"+id+"/draft/loci", "")
		if result.Code != http.StatusOK || !strings.Contains(result.Body.String(), `"review_id":"`+id+`"`) {
			t.Fatalf("another gene overwrote the %s draft: %s", id, result.Body.String())
		}
	}
	if result := request(http.MethodGet, "/state?target=unknown", ""); result.Code != http.StatusNotFound {
		t.Fatalf("unexpected status for a gene outside the project: %d", result.Code)
	}
}
