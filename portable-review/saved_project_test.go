package main

import (
	"archive/zip"
	"encoding/json"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"testing"
)

func TestSavedProjectServesReportsAndBlocksCalculation(t *testing.T) {
	root := t.TempDir()
	file, err := os.Create(filepath.Join(root, "models.zip"))
	if err != nil {
		t.Fatal(err)
	}
	archive := zip.NewWriter(file)
	for _, name := range []string{"review/report.html", "review/trees/one.svg", "other/secret.html"} {
		member, err := archive.Create(name)
		if err != nil {
			t.Fatal(err)
		}
		if _, err := member.Write([]byte(name)); err != nil {
			t.Fatal(err)
		}
	}
	if err := archive.Close(); err != nil {
		t.Fatal(err)
	}
	if err := file.Close(); err != nil {
		t.Fatal(err)
	}
	manifest := filepath.Join(root, "saved.json")
	raw := []byte(`{"name":"Example","targets":{"DND1":{"models":{"file":"models.zip","entry":"review/report.html"}}}}`)
	if err := os.WriteFile(manifest, raw, 0600); err != nil {
		t.Fatal(err)
	}
	project, err := readSavedProject(manifest)
	if err != nil {
		t.Fatal(err)
	}
	get := func(method, request string) *httptest.ResponseRecorder {
		w := httptest.NewRecorder()
		project.serve(w, httptest.NewRequest(method, request, nil))
		return w
	}
	var state struct {
		Saved  bool
		Target string
		Pages  map[string]string
	}
	response := get(http.MethodGet, "/state")
	if err := json.Unmarshal(response.Body.Bytes(), &state); err != nil || !state.Saved || state.Target != "DND1" {
		t.Fatalf("unexpected saved project state: %s", response.Body.String())
	}
	if response := get(http.MethodGet, state.Pages["models"]); response.Code != http.StatusOK || response.Body.String() != "review/report.html" {
		t.Fatalf("unexpected model report: %d %s", response.Code, response.Body.String())
	}
	if response := get(http.MethodGet, "/saved/DND1/models/trees/one.svg"); response.Code != http.StatusOK {
		t.Fatalf("linked asset: %d", response.Code)
	}
	if response := get(http.MethodGet, "/saved/DND1/models/../other/secret.html"); response.Code != http.StatusNotFound {
		t.Fatalf("unscoped asset: %d", response.Code)
	}
	if response := get(http.MethodPost, "/run/models"); response.Code != http.StatusMethodNotAllowed {
		t.Fatalf("unexpected calculation request status: %d", response.Code)
	}
}
