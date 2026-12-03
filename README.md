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
| Stage 3 | Export the evidence report and B/A/S/D conservation profile, with exact sequences, missing-data bounds and qualitative tree review. |

Each component has a maximum of 25. The calibrated mode uses a frozen reference
standard and can reuse saved measurements from manual review. The heatmap shows
lower-bound points on a 0–100 scale and marks incomplete evidence with an
asterisk. JSON and TSV preserve the bounds and reasons. Gene-tree approval
adds no conservation points. See [score formulas and reference setup](docs/CONSERVATION_SCORE.md).

Reference-model approval is explicit and separate. Only that approval enables
preparation of an AlphaFold Server upload for the exact protein. Nothing is
submitted to a folding service automatically.

Use `bgcv` or `python -m bgcv`. The primary commands are `discover`,
`prepare-models`, `review` and `report`. Studies use these same names in
`project ... --stage STEP`. [Command reference and migration](docs/COMMANDS.md).
Only the current command names are registered. Saved checkpoint formats and
research data remain readable without renaming them.

## Install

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

```sh
bgcv project init --name 'My study' --out work/my-study \
  --genomes inputs/genomes.tsv --targets inputs/targets.tsv
bgcv project validate --project work/my-study
bgcv project plan --project work/my-study --target all --stage discover
bgcv project run --project work/my-study --target all --stage discover
```

Review Stage 1, import its explicit exported choices with `project decisions`,
then plan/run preparation. New projects default to planning preparation; choose
local execution on your analysis machine or configure an existing managed queue.
Opening a report never starts prediction or crosses a manual stage.

After preparation, or to reuse an existing sealed model checkpoint:

```sh
bgcv project attach --project work/my-study --target family_a \
  --stage prepare-models --results /data/prepared-models
bgcv project review --project work/my-study --target family_a
```

The resulting Stage 2 page contains model/alignment/tree review and a synteny view. Once you
have reviewed and exported the report input JSON:

```sh
bgcv project handoff --project work/my-study --target family_a \
  --file /path/to/Stage4-input.json
bgcv project run --project work/my-study --target family_a --stage report
bgcv project report --project work/my-study
```

The handoff must match the exact prepared models, sequences, genomic context,
review workspace, alignment and tree. Changed inputs make downstream results
stale; prior attempts and decision exports stay in history.
[Study configuration and commands](docs/PROJECTS.md).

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
