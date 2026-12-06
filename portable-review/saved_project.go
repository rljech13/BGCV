package main

import (
	"archive/zip"
	"encoding/json"
	"errors"
	"flag"
	"io"
	"mime"
	"net/http"
	"net/url"
	"os"
	"path"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
)

var desktopSavedProject = flag.String("desktop-saved-project", "", "Open a project from saved BGCV reports")

type savedPage struct {
	URL      string `json:"url,omitempty"`
	File     string `json:"file,omitempty"`
	Entry    string `json:"entry,omitempty"`
	Fragment string `json:"fragment,omitempty"`
	Assets   string `json:"assets,omitempty"`
	document string
}

type savedProject struct {
	Name    string                          `json:"name"`
	Targets map[string]map[string]savedPage `json:"targets"`
	ids     []string
}

func readSavedProject(filename string) (*savedProject, error) {
	raw, err := os.ReadFile(filename)
	if err != nil {
		return nil, err
	}
	var project savedProject
	if err = json.Unmarshal(raw, &project); err != nil {
		return nil, err
	}
	if project.Name == "" || len(project.Targets) == 0 {
		return nil, errors.New("a saved project needs a name and at least one target")
	}
	for id, pages := range project.Targets {
		if id == "" || strings.HasPrefix(id, ".") || strings.ContainsAny(id, "/\\") || len(pages) == 0 {
			return nil, errors.New("invalid saved project target")
		}
		project.ids = append(project.ids, id)
		for stage, page := range pages {
			if stage != "loci" && stage != "models" && stage != "score" {
				return nil, errors.New("invalid saved project stage")
			}
			if page.URL != "" {
				u, err := url.Parse(page.URL)
				if err != nil || u.Scheme != "http" || u.Hostname() != "127.0.0.1" || u.User != nil || page.File != "" || page.Entry != "" || page.Assets != "" {
					return nil, errors.New("saved report URLs must point to a local report server")
				}
			} else {
				file := filepath.Join(filepath.Dir(filename), page.File)
				if filepath.IsAbs(page.File) {
					file = page.File
				}
				info, err := os.Stat(file)
				if page.File == "" || err != nil || !info.Mode().IsRegular() {
					return nil, errors.New("saved report file missing for " + id + "/" + stage)
				}
				page.document = filepath.Base(file)
				if page.Entry != "" {
					if page.Assets != "" || !allowedSavedPath(page.Entry) {
						return nil, errors.New("invalid saved archive entry")
					}
					page.document = path.Base(page.Entry)
				} else if page.Assets != "" {
					assets, err := filepath.EvalSymlinks(filepath.Join(filepath.Dir(filename), page.Assets))
					if filepath.IsAbs(page.Assets) {
						assets, err = filepath.EvalSymlinks(page.Assets)
					}
					resolved, fileErr := filepath.EvalSymlinks(file)
					if err != nil || fileErr != nil {
						return nil, errors.New("invalid saved report assets")
					}
					relative, err := filepath.Rel(assets, resolved)
					page.document = filepath.ToSlash(relative)
					if err != nil || !allowedSavedPath(page.document) {
						return nil, errors.New("saved report is outside its assets")
					}
					page.Assets = assets
				}
				if !strings.HasSuffix(page.document, ".html") {
					return nil, errors.New("saved reports must be HTML")
				}
				page.File = file
				pages[stage] = page
			}
		}
	}
	slices.Sort(project.ids)
	return &project, nil
}

func (s *savedProject) serve(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodGet && r.Method != http.MethodHead {
		http.Error(w, "This project uses saved results.", http.StatusMethodNotAllowed)
		return
	}
	if r.URL.Path == "/state" {
		id := r.URL.Query().Get("target")
		if _, ok := s.Targets[id]; !ok {
			id = s.ids[0]
		}
		pages := make(map[string]string)
		for stage, page := range s.Targets[id] {
			address := page.URL
			if address == "" {
				address = "/saved/" + url.PathEscape(id) + "/" + stage + "/" + (&url.URL{Path: page.document}).EscapedPath()
			}
			if page.Fragment != "" {
				address += "#" + (&url.URL{Fragment: page.Fragment}).EscapedFragment()
			}
			pages[stage] = address
		}
		writeJSON(w, map[string]any{"saved": true, "name": s.Name, "targets": s.ids, "target": id, "pages": pages})
		return
	}
	resource, ok := strings.CutPrefix(r.URL.Path, "/saved/")
	id, rest, complete := strings.Cut(resource, "/")
	stage, resource, hasFile := strings.Cut(rest, "/")
	page, exists := s.Targets[id][stage]
	if !ok || !complete || !hasFile || !exists || page.File == "" || !allowedSavedPath(resource) {
		http.NotFound(w, r)
		return
	}
	if page.Entry == "" {
		if resource == page.document {
			http.ServeFile(w, r, page.File)
		} else if page.Assets != "" {
			asset, err := filepath.EvalSymlinks(filepath.Join(page.Assets, filepath.FromSlash(resource)))
			if err == nil {
				relative, relErr := filepath.Rel(page.Assets, asset)
				if relErr == nil && allowedSavedPath(filepath.ToSlash(relative)) {
					if info, err := os.Stat(asset); err == nil && info.Mode().IsRegular() {
						http.ServeFile(w, r, asset)
						return
					}
				}
			}
			http.NotFound(w, r)
		} else {
			http.NotFound(w, r)
		}
		return
	}
	s.serveArchive(w, r, page, resource)
}

func allowedSavedPath(resource string) bool {
	if resource == "" || path.IsAbs(resource) || path.Clean(resource) != resource || strings.Contains(resource, "\\") {
		return false
	}
	for _, segment := range strings.Split(resource, "/") {
		if strings.HasPrefix(segment, ".") {
			return false
		}
	}
	switch strings.ToLower(path.Ext(resource)) {
	case ".html", ".css", ".js", ".json", ".tsv", ".svg", ".png", ".webp", ".jpg", ".jpeg",
		".pdb", ".cif", ".faa", ".fna", ".fasta", ".nwk", ".treefile", ".txt", ".pdf", ".gz":
		return true
	}
	return false
}

func (s *savedProject) serveArchive(w http.ResponseWriter, r *http.Request, page savedPage, resource string) {
	z, err := zip.OpenReader(page.File)
	if err != nil {
		fail(w, err)
		return
	}
	defer z.Close()
	entry := path.Join(path.Dir(page.Entry), resource)
	for _, file := range z.File {
		if file.Name != entry || !file.Mode().IsRegular() {
			continue
		}
		reader, err := file.Open()
		if err != nil {
			fail(w, err)
			return
		}
		defer reader.Close()
		w.Header().Set("Content-Type", mime.TypeByExtension(path.Ext(entry)))
		w.Header().Set("Content-Length", strconv.FormatUint(file.UncompressedSize64, 10))
		if r.Method == http.MethodGet {
			_, _ = io.Copy(w, reader)
		}
		return
	}
	http.NotFound(w, r)
}
