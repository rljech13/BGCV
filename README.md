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

Use `bgcv` or `python -m bgcv`. The primary commands are `discover`,
`prepare-models`, `review` and `report`. Studies use these same names in
`project ... --stage STEP`. [Command reference and migration](docs/COMMANDS.md).
Only the current command names are registered. Saved checkpoint formats and
research data remain readable without renaming them.

## Install

Use [Docker](docs/DOCKER.md) to run discovery, Tiberius model preparation,
browser review and final scoring with no Python installation on the host.

Python 3.10+; installation includes SciPy for automatic synteny optimization:

```sh
python -m pip install .
bgcv --help
```

BLAST+ and samtools are needed for discovery. Model preparation additionally
needs Tiberius and a local naming database. MAFFT and IQ-TREE are used during
explicit alignment/tree calculations. Existing exact structures can be imported;
`pip install '.[structures]'` adds the optional mmCIF parser.
See [setup and input preparation](docs/SETUP_AND_DOWNLOAD.md).

Gene names and species are unrestricted labels. Prediction quality depends on
appropriate models and data: supplied vertebrate/mammal predictor weights do
not establish support for every taxon. Custom predictor models can be configured.

## Start a study

Create a genome TSV (`genome_id`, `fasta`, optional matching `gff3`, `protein`,
`cds`) and a target TSV (`id`, `gene`, `query`, `query_type`). File paths are
relative to their TSV. Each target can have multiple reference FASTA records.

This walkthrough runs on a local analysis machine and uses one target with
`id=family_a`. Open **`work/my-study/project-report.html`** after each step for
the current review links and next actions.

### 1. Find and select loci

```sh
bgcv project init --name 'My study' --out work/my-study \
  --genomes inputs/genomes.tsv --targets inputs/targets.tsv --model-executor local
bgcv project validate --project work/my-study
bgcv project run --project work/my-study --target family_a --stage discover
```

Open the discovery report from the project page. Select the loci, save your
choices and export the decisions. Use the actual path of that download:

```sh
bgcv project decisions --project work/my-study --target family_a \
  --stage discover --file /path/to/loci.review.draft.json
```

### 2. Prepare and review models

Set up the predictor and build the local protein database once. Replace
`inputs/proteins.faa` with the versioned naming catalogue for your study.
If the vertebrate weight download fails checksum verification, see
[using an existing verified predictor cache](docs/SETUP_AND_DOWNLOAD.md#predictor-and-naming-caches).

```sh
bgcv setup-predictor --predictor-cache work/cache/tiberius --models vertebrates
bgcv prepare-protein-database --fasta inputs/proteins.faa --out work/cache/protein-db
```

Add these options to `work/my-study/project.json`, keeping its other fields.
These paths are relative to the project file.

```json
{
  "options": {
    "prepare-models": {
      "protein_db": "../cache/protein-db",
      "predictor_cache": "../cache/tiberius"
    }
  }
}
```

```sh
bgcv project plan --project work/my-study --target family_a --stage prepare-models
bgcv project run --project work/my-study --target family_a --stage prepare-models
```

If an unsealed local run stops after saving its checkpoint, repeat the run
command with `--resume`. For a managed queue, use `bgcv project sync --project
work/my-study` after the queue finishes. See [Stage 2 recovery](docs/STAGE2.md#continue-an-interrupted-run).

For interactive alignment and tree calculations, build the local review
launcher once from the source checkout (Go 1.23+) and package this target.

```sh
python scripts/build_review.py --out work/review-runtime
export GCF_REVIEW_BIN_DIR="$PWD/work/review-runtime"
bgcv project review --project work/my-study --target family_a \
  --app-out work/my-study/family-a-review
```

Run `Start_review` for your platform in `work/my-study/family-a-review`.
Choose the coding models, check the alignment and tree,
inspect synteny, confirm the final models and export the report input JSON.
For a static review page, omit `--app-out` and open the review from the project page.

### 3. Build the report and score

```sh
bgcv project handoff --project work/my-study --target family_a \
  --file /path/to/Stage4-input.json
bgcv project run --project work/my-study --target family_a --stage report
```

Return to the project page to open the report and score table. The project keeps
earlier attempts and decisions. For prepared checkpoints, managed execution or
an explicit refresh of the project overview, see [project commands](docs/PROJECTS.md).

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
