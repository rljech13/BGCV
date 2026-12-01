# Open-source distribution and release readiness

## Distribution requirement

The user requires free, open-source distribution through GitHub. A hosted web
service is an additional way to use the same scientific engine; it must not be
required for running the published CLI or rebuilding the review application.
Publish the engine, CLI, review UI, build scripts and eventual service components
as source. Retain source-based installation alongside optional release binaries.

## Initial audit on 2026-12-01 (before release preparation)

- Repository: <https://github.com/rljech13/gene-context-finder>, already public.
- Remote `main`: `e59bcb69bb43ba4d1b3f5c49845f9eb371844a95`, version `0.10.2`.
- Local checkout: `a1378eddd856544646d57176ffd207069755c886`, with substantial
  uncommitted work and package version `0.13.2.dev4` at inspection time.
- No root project license, license metadata or GitHub Releases were present.
- Current automatic synteny, review workflow and wheel-builder files were absent
  from remote `main`. A public repository is not evidence that current work has
  been published.

These are inspection results, not a release or a claim of current installation
success from GitHub. Other chats share the development checkout; review and
assemble the intended changes before committing a release.

## License and attribution

The user selected MIT on 2026-12-01. Project-owned code is licensed under
`LICENSE`; package metadata and `CITATION.cff` identify the license and source.
The attribution names the Batch Gene Conservation Visualizer contributors. Include these
notices in both source and binary distributions. Preserve all
applicable third-party notices; do not relicense dependencies as project code.

Known checks:

- Vendored 3Dmol includes `genecontext/vendor/3Dmol-LICENSE.txt` (BSD-3-Clause and
  upstream attribution). Audit bundled notices against the actual JS bundle.
- The Go runtime notice is present at
  `genecontext/vendor/review/LICENSE-Go.txt`.
- Tiberius at the configured source commit
  `b3ea48f263a075260dbf1e91a412e82ccdc96d3c` has an MIT `LICENSE`, Git blob
  `ab06637cf3cb3bb7356fd2da1bcc8027addd53dd`. This check covers that source
  revision, not all model weights, training data or future versions.
- Complete an inventory of scientific executables, model weights, databases,
  browser assets and redistributed native binaries. Record versions, sources,
  license terms and whether they are bundled or fetched separately.

GitHub's licensing explanation:
<https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/licensing-a-repository>.
Proposed MIT terms: <https://choosealicense.com/licenses/mit/>.

## Installation and release contract

The source installation path is the documented `git clone` followed by the
environment setup in `SETUP_AND_DOWNLOAD.md`. Python packaging alone does not
install all scientific executables, model weights or databases. Document which
are required by each stage and provide `bgcv doctor` checks.

A release must pass installation and a representative synthetic end-to-end
analysis from a fresh clone of its exact tag, outside the development checkout.
Verify saved review decisions, stage restart, automatic synteny, report export
and reopening. Check supported platforms explicitly; distinguish native testing
from cross-compilation. Provide source builds for native helpers when compatible
prebuilt binaries are unavailable. Document resource requirements and predictor
limitations instead of claiming support for every organism without validation.

Publish a versioned tag and GitHub Release with source, release notes and
checksums. Optional wheels/native helpers must identify their source revision and
be reproducible from published scripts. PyPI is optional, not required for free
GitHub installation. Add installation CI using the released source artifact.

Keep large genomes, research workspaces, weights and generated study results out
of the source repository. Provide pinned download instructions and separate data
availability links with checksums; include small redistributable test inputs.
An external download must not rely on the developer's filesystem or account.

## Local release preparation

MIT, source/package metadata, `CITATION.cff`, third-party notices and source
archive contents are now included. `environment.yml` includes IQ-TREE; Python
installation resolves SciPy automatically. The predictor keeps its separate
CPU requirements and verified model downloads. The 3Dmol notice referenced by
its JS bundle is retained in both the package and generated structure reports.
Portable apps retain the project and Go licenses.

CI installs actual package dependencies, checks installation from a source
archive outside Git, and includes a real CPU prediction workflow. These workflow
edits are local until publication; they are not claims of completed GitHub runs.

For reproducible wheel builds from a Git checkout:

```sh
python -m pip install uv==0.6.6
python scripts/build_wheel.py --out /tmp/gcf-wheel
```

That helper records source hashes, revision, dirty status and build tools. A
normal `python -m pip install .` also works from the source archive without Git.
Go is needed only to build an optional launcher. Use
`python scripts/build_review.py --out /tmp/gcf-runtime`; the archive contains
those source files as well.

Before publication, preserve the exact checked source manifest, select the final
version/tag, and review the assembled changes. Publication is a separate action;
local preparation does not push code, create a public tag/Release or change
repository settings. The candidate is a development version, not an announced
stable release.

These items extend the reproducibility workstream; web-service tasks remain in
`WEB_SERVICE_PLAN.md` and use the same released engine.
