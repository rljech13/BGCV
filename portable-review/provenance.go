package main

import (
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"io"
	"io/fs"
	"os"
	"path/filepath"
	"regexp"
	"runtime"
	"strings"
	"sync"
)

// Populated by scripts/build_review.py. Unpackaged development builds still
// identify the executable that ran.
var buildHash string

func fileDigest(path string) (string, error) {
	f, err := os.Open(path)
	if err != nil {
		return "", err
	}
	defer f.Close()
	h := sha256.New()
	if _, err := io.Copy(h, f); err != nil {
		return "", err
	}
	return hex.EncodeToString(h.Sum(nil)), nil
}

var helperIdentity = sync.OnceValues(func() (map[string]string, error) {
	path, err := os.Executable()
	if err != nil {
		return nil, err
	}
	sha, err := fileDigest(path)
	if err != nil {
		return nil, err
	}
	identity := map[string]string{"helper_binary_sha256": sha, "helper_go_version": runtime.Version()}
	if buildHash != "" {
		identity["helper_source_sha256"] = buildHash
	}
	return identity, nil
})

type toolIdentity struct {
	Version       string `json:"version"`
	ExecutableSHA string `json:"executable_sha256"`
	SupportSHA    string `json:"support_sha256,omitempty"`
	ArchiveSHA    string `json:"archive_sha256,omitempty"`
}

func identifyTool(path, version, support, archive string) (toolIdentity, error) {
	sha, err := fileDigest(path)
	tool := toolIdentity{Version: version, ExecutableSHA: sha, ArchiveSHA: archive}
	if err != nil || support == "" {
		return tool, err
	}
	support, err = filepath.EvalSymlinks(support)
	if err != nil {
		return tool, err
	}
	files := map[string]string{}
	err = filepath.WalkDir(support, func(path string, entry fs.DirEntry, err error) error {
		if err != nil || entry.IsDir() {
			return err
		}
		info, err := os.Stat(path)
		if err != nil || !info.Mode().IsRegular() {
			return err
		}
		name, err := filepath.Rel(support, path)
		if err != nil {
			return err
		}
		sum, err := fileDigest(path)
		if err == nil {
			files[filepath.ToSlash(name)] = sum
		}
		return err
	})
	if err != nil {
		return tool, err
	}
	raw, err := json.Marshal(files)
	if err == nil {
		tool.SupportSHA = digest(raw)
	}
	return tool, err
}

var mafftPrefix = regexp.MustCompile("(?m)^[\\t ]*prefix=(?:\"([^\r\n\"]+)\"|'([^\r\n']+)'|([^\\s#]+))[\\t ]*$")

func mafftSupport(path string, portable bool) (string, error) {
	if portable {
		return filepath.Dir(path), nil
	}
	if dir := os.Getenv("MAFFT_BINARIES"); dir != "" {
		return dir, nil
	}
	resolved, err := filepath.EvalSymlinks(path)
	if err != nil {
		return "", err
	}
	f, err := os.Open(resolved)
	if err != nil {
		return "", err
	}
	defer f.Close()
	raw, err := io.ReadAll(io.LimitReader(f, 64<<10))
	if err != nil || !strings.HasPrefix(string(raw), "#!") {
		return "", err
	}
	for _, match := range mafftPrefix.FindAllStringSubmatch(string(raw), -1) {
		for _, candidate := range match[1:] {
			if filepath.IsAbs(candidate) && !strings.ContainsAny(candidate, "$`") {
				if info, err := os.Stat(candidate); err == nil && info.IsDir() {
					return candidate, nil
				}
			}
		}
	}
	return "", nil
}
