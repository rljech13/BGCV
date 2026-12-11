# BGCV

Find, review and compare gene loci across user-supplied genomes and reference panels.

Start with the [project walkthrough](../README.md#start-a-study) to run all three stages. This page lists individual commands and older workflows. [COMMANDS.md](COMMANDS.md) maps current commands to former names.

After installation, try a project using the bundled small POU5 control windows:

```sh
bgcv project init --name 'POU5 controls' --out results/pou5-study \
  --targets examples/studies/pou5.targets.tsv \
  --genomes examples/queries/pou5_test/controls.genomes.tsv
bgcv project validate --project results/pou5-study
bgcv project run --project results/pou5-study --target all --stage discover
bgcv project report --project results/pou5-study
```

Open `project-report.html` in the study directory. Review Stage 1, import its export with `project decisions`, then explicitly run the next stage. New projects default to planning-only Stage 2 until a compute executor is configured. The six control windows are not whole-genome validation. Existing calculations continue on their pinned source; use `project attach` on the owning host after they complete, without copying or editing their data.

The [Stage 3 dossier](STAGE4.md) uses the reviewed Stage 2 handoff with its saved
alignment, tree and synteny. It presents the selected models, score components and
available exact-sequence structures. Imported legacy reports also support an
explicit preview. Generating a dossier starts no folding jobs.

The first review stop is **stage 1**: search all supplied genomes, assemble local matches into loci, automatically check available reference-neighbor contexts, and stop for manual selection. Multiple transcript variants and source species support one target/search group. The report ranks loci, maps matches for every query and supports selection by checkbox. Standard FASTA source headers are read automatically for every gene; a common source-dataset inventory can be reused across query panels. Missing source contexts remain explicit, and duplicate self comparisons are hidden by default.

## Install

```bash
git clone https://github.com/rljech13/BGCV.git
cd BGCV
conda env create -f environment.yml
conda activate bgcv
```

Stage 1 needs BLAST+ and samtools, already listed in `environment.yml`. Miniprot is optional. Genome annotation and annotated proteins/CDS enable the fast early-synteny pass; missing annotation is reported explicitly. This stage does not need Tiberius, model weights or Swiss-Prot.

## Try the POU5 panel

The included [test panel](../examples/queries/pou5_test/README.md) contains 16 annotated transcript/CDS variants from human, zebrafish, chicken and Xenopus tropicalis. Source gene symbols and accession versions are retained. The POU5 group includes separately labelled family members and is not a one-to-one orthology assertion.

```bash
bgcv discover --gene POU5 \
  --query examples/queries/pou5_test/proteins.faa --query-type protein \
  --query-metadata examples/queries/pou5_test/queries.tsv \
  --genomes examples/queries/pou5_test/controls.genomes.tsv \
  --out results/pou5_stage1 --threads 4
```

This searches six small reference windows from four species, **not complete genomes**. To search the study assemblies, replace `--genomes` with their explicit TSV (`genome_id`, `fasta`; relative or absolute paths, gzip accepted).

With annotated datasets the default search is BLASTP over all available protein isoforms, grouped by their annotated gene loci. `--discovery genome` requests whole-genome TBLASTN for rescue. DNA queries use BLASTN.

Stage 1 shares prepared search inputs across query panels. Reuse the same
`--neighbor-cache` directory for different genes: annotation-product BLAST databases,
expanded genomic FASTA/faidx and nucleotide BLAST databases are built once per exact
input/tool version. Without this option, serial and parallel runs use the same
default cache beside the result directory. Cache publication is locked and atomic;
all cached output hashes are checked before reuse. Corrupted entries are reported
and preserved. `genomes.summary.tsv` records reuse and database preparation time.
This changes preparation only; search parameters, locus IDs and manual review
stops retain their existing meaning. See [the optimization plan](OPTIMIZATION_PLAN.md).

Open `results/pou5_stage1/report.html`. Inspect the ranked loci, query tracks and available early-synteny evidence. Select loci, choose a short reason and save each pair decision. Validate and download the decision TSV. The next stage does not start automatically. The small control-window example does not include full annotation/proteome datasets, so its early context is explicitly unavailable; for study assemblies, include `gff3` and `protein` or `cds` in the genome TSV. Additional reference datasets can be supplied with `--source-datasets`.

```bash
bgcv select-loci --results results/pou5_stage1 \
  --decisions /path/to/downloaded/loci.decisions.tsv \
  --out results/pou5_selected
```

The output contains selected loci and windows in TSV/BED, a validation summary and the decision snapshot. It does not start gene prediction. The [stage 1 guide](STAGE1.md) explains automatic context preparation, source-query resolution, caching, the review screen and reuse of a saved search through `discovery-context`.

On host2, use the [constrained launcher](LIMITED_EXPERIMENTS.md) for every experiment. Its shared hard limit is 250 GiB RAM with swap disabled; use absolute `/mnt/data` paths. The installed source snapshot must contain v0.6.0 or later.

## Reannotate selected windows: stage 2

Prepare a broad local protein reference once, then run the selected windows through Tiberius and BLASTP:

The default stage-2 planner first refreshes ten coding neighbors per side from the matching full GFF3, without a distance cutoff. Run `plan-models` with `--genomes` to inspect the complete intervals and captured gene counts. Missing/short neighborhoods and oversized windows block prediction; dry planning retains their full spans for review. See [window planning](STAGE2.md#reannotation-bounds-from-preliminary-synteny).

```bash
bgcv prepare-protein-database --download-vertebrates --out /mnt/project/references/vertebrates_reviewed
bgcv setup-predictor --predictor-cache /mnt/project/cache/tiberius --models vertebrates mammalia
bgcv prepare-models --results results/pou5_stage1 --selection results/pou5_selected \
  --genomes /mnt/project/genomes.tsv --protein-db /mnt/project/references/vertebrates_reviewed \
  --predictor-cache /mnt/project/cache/tiberius --out results/pou5_stage2 --threads 8
```

Open `results/pou5_stage2/report.html` for **Stage 2**: compare provided annotation and DNA-only predictions, inspect broad-database naming alternatives and target-query support, and choose target models/neighbors. No model is pre-approved. Overlapping selected windows share one bounded prediction interval. The downloadable draft/decisions preserve exact stage 2 IDs. Full details, draft-input rules and host2 memory limits are in [the stage 2 guide](STAGE2.md). Analysis is offline; reference/model preparation is explicit.

Interrupted stage 2 runs can continue with the **same command plus `--resume`**.
Completed genome extraction, verified per-window predictions and completed protein
searches are reused. Use the same `--predictor-cache` across genes for prediction
reuse. Inputs, decisions, parameters and method identity must match; completed
review choices are retained. `--tiberius-worker-mode reuse` optionally keeps one
neural network in memory while each window gets independent chunking and a fresh
HMM. The default remains one process per uncached window.

For a smaller standalone HTML, keep the original and create a sibling file:

```bash
bgcv compact-report --report results/pou5_stage2/report.html \
  --out results/pou5_stage2/report.compact.html
```

This preserves the application script, coordinates, labels and zoom. It reduces
file size; it does not reduce the hydrated evidence or demonstrate lower browser
memory use. The compact file uses native browser gzip decompression and offers a
link to the original if that capability is unavailable.

At Stage 1, **Groups for stage 2 — families or copies** lets you assign selected loci to named sets across assemblies. Download each group's JSON and submit it as `prepare-models --draft` to its own output directory. Full grouped drafts and TSVs require `--analysis-group ID_OR_NAME`. This reuses the saved BLAST evidence and keeps families in separate Stage 2 reports; see [Stage 1 grouping](STAGE1.md#separate-familycopy-groups-after-stop-1).

## Review models, alignment, tree and synteny

For a current study, run `bgcv project review --project STUDY --target ID`
after completing or attaching Stage 2. Open the saved workspace in a
[local review session](REPORT_PORTABILITY.md) to build or revise its alignment
and tree. Confirm them to open the synteny section and save final model
decisions. Export `Stage4-input.json`, register it with `project handoff`, and
run `project run --stage report`. A linked session also offers **Open updated Stage 3**.

### Historical comparison reports

For a legacy native Stage 2 report, download `stage2.decisions.json` and run:

```bash
bgcv compare-models --results results/pou5_stage2 \
  --decisions /path/to/stage2.decisions.json \
  --out results/pou5_comparison --threads 8
```

This reuses the selected sequences, runs protein/codon and local genomic comparisons, and writes a traceable sequence catalogue. It does not repeat search or prediction. Use `--validate-only` first to check the handoff without starting tools. See [stage 3](STAGE3.md) for outputs and interpretation limits.

The report ends with two tables: at most one target representative per gene/genome, and separate cases for additional copies or uncertain assignments. Initial choices are explicit suggestions with source identity, CDS quality and reference identity/coverage evidence. You can change the representative, select none, and record the reason. Download split package exports the current tables and exact CDS/protein FASTAs. To apply exported choices to a separate full report without rerunning alignments:

```bash
bgcv finalize-models --results results/pou5_comparison \
  --decisions /path/to/stage3.final.decisions.json \
  --out results/pou5_final
```

This final assignment retains the original Stage 2 selection and all-by-all comparisons; it does not resolve orthology automatically.

In the current Stage 2 synteny review, **Approve model as reference** records a
separate approval for preparing structure-prediction input for the exact protein.
For existing completed reports, see [report migration](COMPLETED_REVIEW_REBUILD.md)
and [post-synteny approval](SYNTENY_REFERENCE.md).

## Earlier pipeline

The earlier `search-loci → contexts → compare-reviewed` workflow is preserved and documented in [the legacy workflow](LEGACY_WORKFLOW.md). Its model-first checkpoints differ from the new locus-first stage. Use the new `prepare-models` command for locus-first selections. Legacy `prepare-contexts` and `compare-contexts-reviewed` retain their different checkpoint format; they are not consumers of the new Stage 2 decisions.

## Tests

```bash
python -m unittest discover -s tests -v
```

Tests use local fixtures. Tool-dependent integration tests skip when executables are unavailable. The POU5 controls check annotated reference windows and neighbouring frog copies; they do not establish all-genome discovery accuracy.

Refresh an existing review into the compact layout without rerunning any search:

```bash
bgcv discovery-report --results results/nanog_stage1 --out results/nanog_compact
```

The original evidence and review/decision IDs are retained. The default view shows the first ten candidate loci in combined review order, each with a compact support table for every query variant. The score combines coverage- and identity-weighted BLAST support across source groups; contributions are available in Details and review_ranking.tsv. Synteny and technical details are collapsed; opening Synteny shows all available query-source neighborhoods. Curated GeneIDs can bind source neighborhoods across isoform differences while retaining sequence-discrepancy flags. See [metric definitions](STAGE1_METRICS.md).

Stage 1 retains at most **20 candidate loci per gene in each assembly** before preliminary synteny and manual review. Each assembly keeps its best loci by the existing weighted BLAST review ranking (bit score, query coverage and aligned identity across supplied source groups); synteny does not change this ordering. This is a review-pool limit, not a biological rejection of omitted hits. Raw search evidence is retained.

Use `--max-loci-per-assembly N` (1–20) with `discover` for a smaller pool. To restrict a completed checkpoint without another search or synteny calculation:

```sh
bgcv limit-loci --results original_checkpoint --out review_top20
```

The new checkpoint has its own review ID and blank decisions, retains the original locus IDs and full evidence for each kept locus, and points to the verified original checkpoint for raw BLAST files. Keep that original directory available. Old decisions belong to the original review and are not automatically approved for the restricted pool.

### Automatic S in Stage 3

`report --genomes genomes.tsv` prepares and scores synteny automatically (default
`--synteny-mode auto`). Managed projects pass the manifest themselves. Shared
controls: `--synteny-cache`, `--synteny-offline`, and either `--synteny-frame` or
`--synteny-species-tree` (independent rooted ultrametric Newick). `--synteny-mode
none` explicitly disables S. `synteny-auto --models selected_models.tsv --genomes
genomes.tsv --out new_folder` performs the same calculation without rebuilding
Stage 3. See `docs/SYNTENY_SCORE.md` for input columns and interpretation.

### Shared score heatmap

```sh
bgcv heatmap --input results/stage3/evidence.json --out results/heatmap
```

The same renderer is included automatically in generated Stage 3 dossiers and
`project report`. It writes preloaded offline HTML, SVG, TSV, normalized JSON,
a source/input manifest and checksums. It never starts sequence, synteny, tree
or structure calculations. `--lang ru` changes labels only.

Species/assemblies are columns; gene groups and their retained copies are rows.
Every model remains a separate cell, including separate cases. Copy slots are
stable display positions, not inferred orthology. The total colour scale is
always 0–100, including partial totals; components use their fixed 0–25 budgets.
NA and no selected model have distinct displays. Component switching changes
only the view. The cell's tooltip and card retain missing-component reasons.

Adapters for existing score grids may supply `schema: bgcv_score_heatmap_input_v1`
with an `entries` array: `row_id`, `row_label`, `column_id`, `column_label`,
`model_id`, `model_label`, `role`, `value`, `components` (B/A/S/D points or null),
`missing`, `reasons`, `reference`, `assessed_max` and `href`. Optional `rows` and
`columns` are ordered ID/label pairs. `value` is the existing total, not a
normalized or recalculated score. Duplicate model identities in the same cell,
nonfinite/out-of-budget values and unsafe links are rejected.
