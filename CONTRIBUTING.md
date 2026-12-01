# Development and review

Use `bgcv` or `python -m bgcv`; the Python distribution is
`batch-gene-conservation-visualizer`. See [command names](docs/COMMANDS.md).

Current development and release preparation take place on `main`. The package
version is a development version; a GitHub commit is not a stable release or
scientific approval of the study results. Open a feature branch and a pull
request for changes so that another contributor can review them.

## Start from a clean clone

```sh
git clone https://github.com/rljech13/gene-context-finder.git
cd gene-context-finder
python3 -m venv .venv
```

Activate the environment (`source .venv/bin/activate` on macOS/Linux or
`.venv\Scripts\Activate.ps1` in Windows PowerShell), then run:

```sh
python -m pip install -e '.[structures]'
python -m pip check
bgcv --help
bgcv doctor
python -m unittest discover -s tests -v
```

Python 3.10 or newer is required. Scientific executables and predictor weights
are separate dependencies: follow [setup](docs/SETUP_AND_DOWNLOAD.md). Some tests
skip when an optional executable or a platform-specific facility is missing;
read the reasons. A successful Python installation does not install all of the
analysis tools.

For the JavaScript report controls, install Node.js 22 or newer and run `npm ci`
then `npm test`. For the optional portable launcher, install Go and run
`go test ./...` from `portable-review`. GitHub Actions also checks installed
reports on Linux, macOS and Windows, source packaging and a CPU predictor control.

## What to review first

- [Manuscript contract](docs/MANUSCRIPT_ALIGNMENT.md): three public stages and
  compatibility with the older command/checkpoint names.
- [Conservation score](docs/CONSERVATION_SCORE.md): fixed B/A/S/D budgets, reference
  choice, missing-data bounds and exports.
- [Synteny method](docs/SYNTENY_SCORE.md): evidence, matching, species frame and S.
- [Architecture](docs/ARCHITECTURE.md) and [project workflow](docs/PROJECTS.md).

Use small synthetic or redistributable fixtures for regression tests. Keep
genomes, proteomes, model weights, generated reports, credentials and personal
workspaces outside Git. Refer to separately shared study data rather than
committing them. When a formula or cohort changes, update its documentation,
provenance and a test with a hand-checkable expected result. Gene-tree approval
is a separate review decision and must not add points to B/A/S/D.

Project-owned code is MIT; retain the third-party notices with redistributed
assets. See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
