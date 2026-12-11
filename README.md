# BGCV

Find candidate loci for a gene across genome assemblies, choose coding
models in the browser, and export the evidence and conservation scores.

**[Open the manuscript test project](https://rljech13.github.io/BGCV/)** · Explore the saved results in your browser.

**[Start your own project](#start-a-study)** · Analyze your genome assemblies with your query sequence.

## Start a study

Install BGCV once using [Quick start](#quick-start). Then open a terminal in
the cloned `BGCV` folder and create a folder for your inputs.

```sh
mkdir -p work/inputs
```

### Prepare the input files

For each assembly, supply a genome FASTA and its matching GFF3. The query FASTA
holds the sequence you want to find. Supply `proteins.faa` as the reference
protein set BGCV uses to identify the candidate coding models. The first word
of each reference FASTA header must be unique. Save the two TSVs in
`work/inputs/` with tab separators and replace the example filenames and gene
name with yours. These example assemblies use the `mammalia`
predictor. [Choosing or importing other predictor weights](docs/DOCKER.md#prepare-the-models-once)

**`genomes.tsv`**

```tsv
genome_id	fasta	gff3	tiberius_model
sample_a	sample-a.fna	sample-a.gff3	mammalia
sample_b	sample-b.fna	sample-b.gff3	mammalia
```

**`targets.tsv`**

```tsv
id	gene	query	query_type
my_gene	MY_GENE	query.faa	protein
```

Paths in each TSV are relative to that TSV. For a CDS or genomic DNA query,
use `cds` or `dna` in `query_type`. [Input formats](docs/SETUP_AND_DOWNLOAD.md#use-files-downloaded-by-a-colleague)

### Create and open the project

```sh
bash scripts/bgcv-docker work project init --name 'My study' --out /work/my-study \
  --genomes /work/inputs/genomes.tsv --targets /work/inputs/targets.tsv --model-executor local
bash scripts/bgcv-docker work prepare-protein-database \
  --fasta /work/inputs/proteins.faa --out /work/protein-db
```

Open `work/my-study/project.json` in a text editor. Replace the empty
`"options": {}` field with the snippet below and keep the comma before the
next field. The database path is relative to `project.json`.

```json
"options": {
  "prepare-models": {"protein_db": "../protein-db"}
}
```

### Use the stage buttons

```sh
bash scripts/bgcv-docker work project-browser /work/my-study
```

Keep the terminal open. Select **Gene** at the top of a multi-target project
to open that gene's latest available stage. Optionally add a target ID to the
command to choose which gene opens first. Search, manual review and scoring
run in the same browser tab.

#### 1. Search and review loci

Click **Find loci**. For each assembly in **Genome**, check the candidate
loci you want to investigate. Open **Decision / reason**, set **Action** and
**Short reason**, and click **Save pair decision**. When every assembly has
a saved decision, click **Use saved loci and prepare models**. BGCV starts
Tiberius and opens the Stage 2 review when the models are ready.

The default preparation needs a matching full GFF3 and at least five coding
neighbors on each side of the locus. If the window check stops preparation,
review the reported bounds. To use an explicitly chosen window policy, set
`window_policy` in `options.prepare-models` in `project.json`.
[Window settings](docs/STAGE2.md#reannotation-bounds-from-preliminary-synteny)

#### 2. Review models, alignment, tree and synteny

1. In **Choose gene models**, review the proposed CDS or choose another
   **Main model**. For each row, set the decision to **Use for next stage**,
   **Unresolved** or **Exclude**, then click **Save**.
2. Click **Save models and build alignment**. Inspect the alignment and the
   included sequences, then click **Build tree from this alignment**. Leave
   the outgroup empty for an unrooted tree. If BGCV reports insufficient
   evidence for a tree, continue with the saved alignment.
3. Click **Confirm current choices and review synteny**. Inspect the displayed
   neighbours and assign a role to each model in **Final models for Stage 3**.
   **Main model** designates the primary model for that genome and group.
4. Click **Calculate conservation score** to send your saved choices to the
   final stage.

#### 3. Open the score

BGCV opens **Evidence and scoring** when the report is ready. The project keeps
the saved decisions and reports. Use **Scores TSV ↓** to export the result.
For the whole study, use **Current primary model scores · TSV** in
`work/my-study/project-report.html`.

Use **Heatmap** for the overview and select a cell to open its **Gene card**.
The card shows the four contributions (up to 25 points each) and the assessed
maximum. Open **Protein alignment** for the GeCoS Blossom view. A saved tree
has its review status, zoom, tip search and downloads. If exact structure
coordinates are available, the card shows a backbone preview and opens the
interactive viewer. Generated dossiers and the project overview use one shared
heatmap: genes/copies by assembly, a fixed 0–100 colour scale, explicit missing
components, and a link from every cell to its model card. Additional copies and
separate cases are retained in separate display rows. The matrix is included in
the initial HTML and exports to SVG and TSV without a network connection.

To export the same heatmap from existing Stage 3 evidence without recalculating
scores, run `bgcv heatmap --input results/evidence.json --out results/heatmap`.

<details>
<summary>See the search, review and score screens</summary>

![Stage 1 locus review with a checked candidate and a saved pair decision](docs/images/bgcv-stage-1.jpg)

![Stage 2 table for choosing each CDS model and saving a decision](docs/images/bgcv-stage-2.jpg)

![Stage 2 alignment viewer with selected sequence rows](docs/images/bgcv-stage-2-alignment.jpg)

![Stage 2 final model roles after reviewing synteny](docs/images/bgcv-stage-2-synteny.jpg)

![Stage 3 PTGS2 gene card with component scores and the protein alignment](docs/images/bgcv-stage-3.jpg)

</details>

## Quick start

| Your machine | What to install |
| --- | --- |
| macOS | [Docker Desktop for Mac](https://docs.docker.com/desktop/setup/install/mac-install/) |
| Linux | [Docker Engine with Buildx](https://docs.docker.com/engine/install/) |
| Windows | [Docker Desktop with WSL 2 integration](https://docs.docker.com/desktop/features/wsl/). Run the commands in your Linux distribution's terminal. |

Install [Git](https://git-scm.com/install/) in the terminal you will use. Start
Docker and run `docker info` to check that it is ready. BGCV uses Linux ARM64
or AMD64 containers. The AMD64 predictor needs AVX.

Run the following in a terminal on macOS, Linux, or Windows with WSL 2.

```sh
git clone --depth 1 --branch main https://github.com/rljech13/BGCV.git BGCV && cd BGCV && bash scripts/bgcv-docker setup
```

Setup prints the path to `project-report.html` for the bundled **FACTOR_A**
search. Open it in your browser and click **Open locus review** to check the
installation. From an existing clone, run `bash scripts/bgcv-docker setup`.

[Start your own project](#start-a-study) · [Docker setup options](docs/DOCKER.md)

## Open the manuscript test project

The demo contains saved loci, model reviews and scores for **29 genes across
17 assemblies**. Start with **DND1** to see a result from search to score in
one tab.

1. **Stage 1 · Candidate-locus discovery.** [Open DND1 in the demo](https://rljech13.github.io/BGCV/?target=DND1)
   or use **Gene** to choose another target. In **Genome**, select an assembly
   to inspect its candidate loci and search evidence. Click **Open Stage 2 review**.
2. **Stage 2 · Coding models and context.** Follow **Models → Alignment → Tree
   → Synteny** within the same stage. Compare annotated and Tiberius models,
   inspect the saved alignment and source tree, and explore the selected locus.
   **Final models for Stage 3** shows the decisions used by the saved report.
   Click **Open Stage 3 report**.
3. **Stage 3 · Evidence and scoring.** Select **Gallus gallus** under **Assembly**.
   The DND1 card shows the reviewed model XM_040647049.2 and its score of
   **48.17 / 100** against the human reference. The two reference rows show
   the components separately. Open **Protein alignment**, **Gene tree · final
   review** or **Protein structure** to inspect the saved evidence. **Downloads**
   contains the score TSV and Figure 2 PDF.

Use **Heatmap** and **Gene cards** to switch views without leaving Stage 3.
Open the [study heatmap](https://rljech13.github.io/BGCV/?target=DND1&stage=score&view=heatmap)
to compare all genes and assemblies. Select a gene name to open its card or a
cell to open the score components for that assembly.

The demo is a read-only snapshot of the paper's analysis, including any missing
measurements. [How the score and its components are interpreted](docs/CONSERVATION_SCORE.md)

For offline use, [download the demo ZIP](https://github.com/rljech13/BGCV/releases/download/manuscript-demo-2026-12-10-r3/BGCV-manuscript-demo.zip),
extract it and run `python3 open-demo.py` from the extracted folder. The
[manuscript release](https://github.com/rljech13/BGCV/releases/tag/manuscript-demo-2026-12-10-r3)
records the code and web snapshot used to package the demo.

<details>
<summary>Open an existing saved project with Docker</summary>

From a BGCV clone, pass your `saved-project.json` and keep its referenced
reports accessible.

```sh
bash scripts/bgcv-docker article-demo /path/to/saved-project.json
```

</details>

## How locus reannotation works

Tiberius predicts coding models for selected DNA windows. The first run
downloads the matching Docker image and, when available, the required weights.
The review shows available assembly models alongside the predictions.

To revise a locus, return to **Candidate loci**, save the new decision and
click **Use saved loci and prepare models** again. BGCV reuses matching cached
predictions and marks the previous score as stale until you review the new
models and recalculate. [Window selection and reannotation](docs/STAGE2.md#reannotation-bounds-from-preliminary-synteny)

## Reference guides

[Docker and offline installation](docs/DOCKER.md) · [Project settings](docs/PROJECTS.md) ·
[Native installation](docs/SETUP_AND_DOWNLOAD.md) · [Portable reports](docs/REPORT_PORTABILITY.md) ·
[Development](CONTRIBUTING.md) · [License](LICENSE)
