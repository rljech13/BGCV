# Report presentation and portable review

The generic package generates the same current presentation for arbitrary
gene/family labels. The pluripotency deployment is an application, not a
required server or input catalogue.

In Stage 2, choose models, review the protein/CDS alignment and tree, inspect
synteny, and confirm the final models. Existing `?view=synteny` links open the
synteny section. Stage 3 builds the evidence report from the final export. Full model
accessions and stable short identifiers are shown consistently in the model
list, alignment, outgroup controls and final dossier. Exon/splice marks use the
provided native CDS coordinates; protein-only references remain unmarked.

Alignment and tree comments belong to exact result identifiers and are carried
into the Stage 3 handoff and dossier. Changing a model or rebuilding an alignment
does not silently reuse an old final decision. No calculation starts on opening
an HTML file or launching the viewer.

## Viewing and calculation

| Operation | Requirements |
| --- | --- |
| Read a generated report | A current web browser and its linked result files |
| Interactive local alignment/tree review | Extracted portable package and matching native launcher; no Python, Conda or research server |
| New genome search and model preparation | Python package plus the external scientific tools and suitable predictor models described in the setup guide |

Build a launcher with `python scripts/build_review.py --out RUNTIME`. Set
`GCF_REVIEW_BIN_DIR` to that directory. For a project, run
`bgcv project review --project STUDY --target ID --app-out DIR`. For a
standalone workspace, run `bgcv review-package --results REVIEW --out DIR`.
Both package the current platform by default. For a portable bundle covering
multiple platforms,
build with `--platform all` and package with `--platform all` to include the
six configured OS/CPU launchers using `bgcv review-package`. Move the entire extracted folder, not only
its HTML. On a different OS/CPU, include that destination's launcher.

Exporting an existing session preserves the exact dataset bytes, saved choices,
checksum-verified alignment/tree results and sealed linked evidence reports.
Opening the exported package restores those results without recalculation.
Finish active calculations before exporting. Genome files, scientific caches
and machine-specific runtime configuration are external inputs; the review ZIP
does not copy them. To calculate a new full score after a move, configure the
matching datasets, fixed species frame and scoring references on the new machine.
Paths in a checksum-bound `synteny.runtime.json` may be relative to the app folder.

To rebuild a wheel from this checkout, run `python scripts/build_wheel.py
--out DIST` with uv available. Add `--runtime RUNTIME` to bundle the checked
launchers. The command pins the build backend and uses the Git revision's
timestamp, or the supplied `SOURCE_DATE_EPOCH`. The accompanying JSON records
the source checksums, tool versions and wheel hash. Use the same tool versions
and platform when reproducing a wheel byte-for-byte.

Successful CI builds also publish `review-runtime-all-platforms`, containing
the six launchers, their source/binary hashes and license. Download that bundle
to package a report without installing Go. Each `installed-report-OS` artifact
contains the wheel, a synthetic demonstration package and the browser checks
for that OS. CI artifacts are build outputs, not a tagged public release.

The viewer uses a suitable MAFFT on PATH, or downloads the pinned portable
distribution only when alignment is requested. Other explicitly requested
calculations similarly require their scientific engines. Architectures without
a compatible portable engine require a native installation. This is separate
from the ability to read the report or restore saved decisions. Full analysis
on Windows uses WSL; the portable viewer runs natively on Windows.

New calculations record the launcher and tool fingerprints in their saved
results and cache keys. MAFFT records the portable archive and installed
support files when their location can be resolved. Saved results retain
their original identifiers.

## Move from a Stage 3 model back to the editor

Start the linked workspace from an installed Batch Gene Conservation Visualizer with the
current portable runtime:

    bgcv review-workflow --app path/to/app

Use the same app folder on each launch. For an app built with an older launcher,
set `GCF_REVIEW_BIN_DIR` to the directory containing the updated portable runtime.
The original report and the session state stay in their existing locations.
Add `--structures path/to/catalogue.json` if the dossier should use a local
catalogue of exact-sequence structures.

1. In Stage 3, choose **Open updated Stage 3** after confirming the current
   alignment, tree and final model decisions.
2. From a model row in the dossier, choose **Model choice**, **Alignment**,
   **Tree** or **Synteny**. The app opens that step in the saved review for
   the exact model and comparison group.
3. Rebuild the affected result, show Stage 3 and confirm the current version.
   **Open updated Stage 3** saves a new dossier and returns to the model.
   Final roles remain available when the same models and reviewed synteny
   are retained. A replacement model needs its own final decision.

The saved app contains the editable catalogue, decisions and scientific
checkpoints. Each Stage 3 snapshot has its input and sealed dossier in
`stage4-results/`. The report link to the previous snapshot remains available
while editing. An exported standalone dossier can be opened offline. Editing
requires the matching portable app, which contains the prepared candidate pool.
Reopening a matching Stage 3 from the editor verifies the saved input, the
dossier checksums and the prepared synteny evidence before returning its link.

## Saving and recovery

Small choices retain their original browser keys. Large alignment, tree and
one-step undo checkpoints use IndexedDB, with migration of matching older
localStorage records. Conflicting older copies are retained. If persistent
browser storage is unavailable, file viewing remains available with a notice
to export changes before closing.

The native viewer saves this combined state to `.review/session-state.json`
in the extracted package folder. It restores that file before report scripts
run, including on a new localhost port or in a new browser context. The file
is bound to the exact dataset checksum. Another gene's state is excluded.
The save indicator reports pending writes and errors; Finish and clean up
waits for saving. A session file is limited to 128 MiB.

## Verification

`tests/installed_report_smoke.py` must run against an installed wheel from
outside the checkout. It checks the current rendered assets, exact handoff,
Stage 3 comments, package contents and preservation of source checkpoints.

`tests/report_portability_browser.cjs PROOF_DIRECTORY` launches the compiled
viewer in Chromium, runs MAFFT on synthetic models, checks migration, saves
an 18 MiB capacity-control record, reloads, shuts down and restarts on a new
origin/browser context. It verifies recovered alignment/comments, preservation
of another gene's choices and absence of duplicate calculations. Desktop and
narrow screenshots are saved with the verification record.

The `installed-reports` CI matrix runs this check on Linux, macOS and Windows.
Install browser-test dependencies with `npm ci` and `npx playwright install chromium`.
These controls exercise software behavior; they do not measure biological
specificity or prediction accuracy on new genes or taxa.
