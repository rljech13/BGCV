# Batch Gene Conservation Visualizer (BGCV)

A sequence-driven tool for finding and comparing candidate gene models across
assemblies. Genes, families, reference sequences and species are study inputs.
The pluripotency analyses are one application of the tool.

Supply protein, CDS or genomic DNA queries and local genome/annotation files.
The tool keeps exact sequences, evidence, comments and manual decisions tied to
their source checkpoints. It does not infer orthology or functional equivalence
from a name, tree or predicted structure alone.

## Workflow

| Stage | What happens |
| --- | --- |
| Stage 1 | Discover candidate loci and explicitly select genomic regions. |
| Stage 2 | Prepare annotation/prediction models; review CDS, protein alignment, gene tree, genomic context and final model choices. |
| Stage 3 | Export the evidence report and B/A/S/D conservation profile with exact sequences, assessed components and tree review. |

BGCV adds the measured B/A/S/D contributions, each worth up to 25 points.
An asterisk marks incomplete evidence. The report lists the assessed maximum
and why any component is unavailable. Use a fixed project reference standard
to record the comparison inputs across reports. See [score formulas and reference setup](docs/CONSERVATION_SCORE.md).

Reference-model approval is explicit and separate. Only that approval enables
preparation of an AlphaFold Server upload for the exact protein. Nothing is
submitted to a folding service automatically.

Use `bgcv project run` with `--stage discover`, `--stage prepare-models`
or `--stage report` to execute a study step. Use `bgcv project review` to
open the manual model workflow. [Command reference and migration](docs/COMMANDS.md).
Only the current command names are registered. Saved checkpoint formats and
research data remain readable without renaming them.

## Install

Start Docker and build the image from the repository root. Docker selects
Linux ARM64 or AMD64 for the host. The image includes BGCV, the Tiberius CPU
runtime, the sequence tools and the browser review launcher.

```sh
docker build -t bgcv:local .
docker run --rm bgcv:local --version
```

Try the first stage with a fresh copy of the included synthetic study.

```sh
EXAMPLE=$(mktemp -d "$HOME/bgcv-example.XXXXXX")
cp -R examples/minimal/. "$EXAMPLE/"
docker run --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --mount "type=bind,src=$EXAMPLE,dst=/work" bgcv:local \
  project run --project /work --target family_a --stage discover
```

Open `project-report.html` in the directory named by `EXAMPLE`. BGCV finds two
loci and stops for your selection. This example checks discovery and its
report. For model preparation, use your own inputs or the [full software
control](docs/DOCKER.md#run-the-software-control).

See [Docker setup](docs/DOCKER.md) for platform selection and model checksums,
or [native installation](docs/SETUP_AND_DOWNLOAD.md#install) to run BGCV with
Python, Conda and locally installed sequence tools.

## Start a study

Put your inputs under `work/inputs/`. Create `genomes.tsv` with `genome_id` and
`fasta` columns plus matching `gff3`, `protein` or `cds` when available.
Create `targets.tsv` with `id`, `gene`, `query` and `query_type`. Use
paths relative to the TSV for files in that folder. This walkthrough uses
one target with `id=family_a`. See [input preparation](docs/SETUP_AND_DOWNLOAD.md#use-files-downloaded-by-a-colleague).

Set up this helper in the same terminal. It keeps the project at `/work` and
the predictor cache at `/cache` inside each container. On the host, open
**`work/my-study/project-report.html`** after each project step.

```sh
mkdir -p work/inputs "$HOME/.cache/bgcv-docker"
BGCV_WORK="$(cd work && pwd)"
BGCV_CACHE="$HOME/.cache/bgcv-docker"
bgcv_docker() {
  docker run --rm --hostname bgcv --user "$(id -u):$(id -g)" -e HOME=/tmp \
    --mount "type=bind,src=$BGCV_WORK,dst=/work" \
    --mount "type=bind,src=$BGCV_CACHE,dst=/cache" bgcv:local "$@"
}
```

### 1. Find and select loci

```sh
bgcv_docker project init --name 'My study' --out /work/my-study \
  --genomes /work/inputs/genomes.tsv --targets /work/inputs/targets.tsv \
  --model-executor local
bgcv_docker project validate --project /work/my-study
bgcv_docker project run --project /work/my-study --target family_a --stage discover
```

Open the discovery report from the project page. Select and save loci for
follow-up, then export decisions as `work/my-study/loci.decisions.tsv`.

```sh
bgcv_docker project decisions --project /work/my-study --target family_a \
  --stage discover --file /work/my-study/loci.decisions.tsv
```

### 2. Prepare and review models

The image includes the predictor runtime. Stage 2 reads verified model files
from `$BGCV_CACHE/tiberius`. If you already prepared that cache, proceed to
the protein database command below. For a fresh vertebrate cache, put the
original pinned archive in `work/weights/vertebrates.tar.gz` and import it once.
The upstream vertebrate URL now serves a different version. The Docker
manual shows [how to find and verify the pinned archive or prepare the mammalian
model](docs/DOCKER.md#prepare-the-models-once).

```sh
bgcv_docker setup-predictor --models-only --models vertebrates \
  --model-archives /work/weights
bgcv_docker prepare-protein-database --fasta /work/inputs/proteins.faa \
  --out /work/protein-db
```

Use a versioned protein FASTA for the naming database. In
`work/my-study/project.json`, add the database path under `options`, keeping
the existing project fields. It is relative to `project.json`. Preparation
uses annotated neighbors to define its windows by default. For assemblies
without usable annotations, see [the window policies](docs/STAGE2.md#reannotation-bounds-from-preliminary-synteny).

```json
{
  "options": {
    "prepare-models": {
      "protein_db": "../protein-db"
    }
  }
}
```

```sh
bgcv_docker project plan --project /work/my-study --target family_a --stage prepare-models
bgcv_docker project run --project /work/my-study --target family_a --stage prepare-models
```

BGCV stops again when the models are ready. Package the review and start its
browser session on localhost.

```sh
bgcv_docker project review --project /work/my-study --target family_a \
  --app-out /work/my-study/family-a-review
docker run --rm --hostname bgcv --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --publish 127.0.0.1:8765:8765 \
  --mount "type=bind,src=$BGCV_WORK,dst=/work" \
  --mount "type=bind,src=$BGCV_CACHE,dst=/cache" bgcv:local \
  review-workflow --app /work/my-study/family-a-review --container-port 8765
```

Open the URL printed by the launcher. Save the coding model choices, inspect
the alignment and tree, review synteny, and assign the final model roles.
Select **Download Stage 3 input** and save the file as
`work/my-study/review.json`. Use **Finish and clean up** to close the session
with the review saved. For an interrupted preparation run, see
[Stage 2 recovery](docs/STAGE2.md#continue-an-interrupted-run).

### 3. Build the report and score

```sh
bgcv_docker project handoff --project /work/my-study --target family_a \
  --file /work/my-study/review.json
bgcv_docker project run --project /work/my-study --target family_a --stage report
```

Open `work/my-study/project-report.html` for the dossier and the current TSV
under `project-exports/`. Earlier attempts and decisions remain in the
project. See [project commands](docs/PROJECTS.md) for managed execution,
existing checkpoints and refreshing the overview.

## Reports and optional portable apps

An ordinary report needs no bundled executable. Build an optional local
launcher for your platform from the same source when local interactive
calculation is needed (Go 1.23+):

```sh
python scripts/build_review.py --out /tmp/gcf-review-runtime
export GCF_REVIEW_BIN_DIR=/tmp/gcf-review-runtime
bgcv review-package --results /path/to/model-review --out work/review-app
```

Extract the resulting app and run `Start_review` for your operating system.
Tools are obtained only on an explicit calculation when missing. Saved results
and choices stay in the extracted folder. `--platform all` is an explicit build
option; six platform executables are not shipped in the Python wheel or source tree.

Installed and portable reports use the same review presentation: readable model
labels, CDS exon/splice marks, per-result comments, alignment/tree controls and
the Stage 2 synteny step below them. Large checkpoints use IndexedDB. In the
portable app, decisions and checkpoints are also saved in `.review/session-state.json`
inside the extracted folder and restored when the app restarts on another port.
Keep that folder to continue a review or move it to another compatible computer.
Full analysis and the lightweight report viewer have different requirements;
see [report portability](docs/REPORT_PORTABILITY.md).

## Examples, compatibility and development

[Minimal synthetic study](examples/minimal/README.md): two unrelated artificial
families and two artificial assemblies, with protein and CDS input examples.
These are software controls, not biological results.

Existing checkpoints stay at their original locations. Projects created before
the sequential workflow retain their legacy route. Completed reports can be
[rebuilt without repeating scientific calculations](docs/COMPLETED_REVIEW_REBUILD.md).
[Earlier CLI reference](docs/CLI_REFERENCE.md).

```sh
python -m unittest discover -s tests
npm ci && npm test
(cd portable-review && go test ./...)
```

See [architecture](docs/ARCHITECTURE.md) for the boundaries between study state,
scientific engines, review pages and optional runtimes.
For installation, development and code review, start with
[CONTRIBUTING.md](CONTRIBUTING.md).

Gene trees retain their exact alignment, mask, aliases, outgroup and review
comments. Their review status is separate from B/A/S/D. Historical experimental
placement diagnostics remain available through the dedicated tree tools and
are not conservation components.

## License

Project-owned code uses the [MIT License](LICENSE). Included third-party
components retain their notices; see [third-party licenses](THIRD_PARTY_NOTICES.md).
The CLI runs independently of a hosted website.
