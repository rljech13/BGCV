# BGCV

Find candidate loci for a gene across genome assemblies, choose coding
models in the browser, and export the evidence and conservation scores.

[Quick start](#quick-start) · [Manuscript test project](#open-the-manuscript-test-project) · [Use your own genomes](#start-a-study) · [Locus reannotation](#how-locus-reannotation-works) ·
[Install offline](#install-on-a-machine-without-internet) ·
[How scoring works](docs/CONSERVATION_SCORE.md)

## Quick start

### 1. Install Docker and Git

| Your machine | What to install |
| --- | --- |
| macOS | [Docker Desktop for Mac](https://docs.docker.com/desktop/setup/install/mac-install/) |
| Linux | [Docker Engine with Buildx](https://docs.docker.com/engine/install/) |
| Windows | [Docker Desktop with WSL 2 integration](https://docs.docker.com/desktop/features/wsl/). Run the commands in your Linux distribution's terminal. |

Install [Git](https://git-scm.com/install/) in the terminal you will use. Start
Docker and run `docker info` to check that it is ready. BGCV uses Linux ARM64
or AMD64 containers. The AMD64 predictor needs AVX.

### 2. Install BGCV in one step

On macOS, Linux, or Windows with WSL 2, run this in a terminal:

```sh
git clone https://github.com/rljech13/BGCV.git BGCV && (cd BGCV && bash scripts/bgcv-docker setup)
```

From an existing clone, run `bash scripts/bgcv-docker setup` or double-click
**Install BGCV.command** in Finder on macOS.

Setup downloads the lightweight Docker image for your checkout and runs a
two-locus example. Open the printed `project-report.html` path in your browser.
In WSL, you can open the containing folder with `explorer.exe .`. The first
model preparation downloads the matching Tiberius image and any needed Mammalia
weights. Later runs reuse both. To download everything for the Mammalia
example upfront, run `bash scripts/bgcv-docker setup --with-tiberius`.

Run `bash scripts/bgcv-docker demo` to repeat discovery with the installed
image. The [full software control](docs/DOCKER.md#run-the-software-control)
also runs Tiberius and scores the models.

### What opens after setup?

`project-report.html` is the overview for the bundled example. The search for
**FACTOR_A** has already run. In its **Stage 1 · candidate loci** cell, click
**Open locus review**. Try selecting and saving a locus for each assembly
using the [Stage 1 instructions](#1-search-and-review-loci). Setup stops at
this review. To analyse your own genomes, start a study in the terminal below.

![Overview after setup with the FACTOR_A search awaiting locus review](docs/images/bgcv-first-launch.jpg)

## Open the manuscript test project

[Open the BGCV manuscript demo](https://rljech13.github.io/BGCV/) to explore
the saved results for 30 genes across 17 assemblies. It runs in your browser
without an installation. Choose a gene from **Gene** and follow the buttons
in the same tab:

1. **Candidate loci** shows the saved search. Click **Continue to saved model
   review**.
2. Inspect the available models, alignment, tree and synteny in **Model review**.
   Click **Open saved conservation score**.
3. Choose a genome assembly in **Evidence and score**, or open **Heatmap** to see
   the full matrix of 30 genes × 17 assemblies.

The demo shows saved results, including any missing measurements. It does not
start new analyses.

For offline use, [download the demo ZIP](https://github.com/rljech13/BGCV/releases/download/manuscript-demo-2026-12-07/BGCV-manuscript-demo.zip),
extract it and run `python3 open-demo.py` from the extracted folder.

If you already have a saved project manifest and its referenced reports, you
can also open that project from the BGCV clone with Docker running:

```sh
bash scripts/bgcv-docker article-demo /path/to/saved-project.json
```

## Start a study

Open a terminal in the cloned `BGCV` folder. Put your inputs in `work/inputs/`
on your computer. Commands use `/work/inputs/` for the same folder inside Docker.

```sh
mkdir -p work/inputs
```

### Prepare the input files

Put the genome FASTA and matching GFF3 for each assembly, the query FASTA,
and a reference protein FASTA for model identification in that folder.
Create the two TSVs below using tab separators. Change the filenames and gene
name to match your data. The example uses the `mammalia` predictor for both
assemblies. [Choosing or importing other predictor weights](docs/DOCKER.md#prepare-the-models-once)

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

Paths in each TSV are relative to that TSV. For this walkthrough, name the
reference protein FASTA `proteins.faa`. For a CDS or genomic DNA query, use
`cds` or `dna` in `query_type`. [Input formats](docs/SETUP_AND_DOWNLOAD.md#use-files-downloaded-by-a-colleague)

### Create and open the project

```sh
bash scripts/bgcv-docker work project init --name 'My study' --out /work/my-study \
  --genomes /work/inputs/genomes.tsv --targets /work/inputs/targets.tsv --model-executor local
bash scripts/bgcv-docker work prepare-protein-database \
  --fasta /work/inputs/proteins.faa --out /work/protein-db
```

Set the `options` field in `work/my-study/project.json` to point to the
prepared protein database.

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
command to select the first gene. The three buttons keep you in the same tab.

#### 1. Search and review loci

Click **Find loci** for a gene without a search result. Choose an assembly
in **Genome** and inspect candidate coverage, identity and available synteny.
Use **Decision / reason** and save one decision per assembly. When ready,
click **Use saved loci and prepare models**.

![Stage 1 locus review with a checked candidate and a saved pair decision](docs/images/bgcv-stage-1.jpg)

#### 2. Review models, alignment, tree and synteny

BGCV prepares the coding models and opens **Model review** when ready.

1. In **Choose gene models**, review the proposed CDS or choose another
   **Main model**. For each row, set the decision to **Use for next stage**,
   **Unresolved** or **Exclude**, then click **Save**.
2. Click **Save models and build alignment**. Inspect the alignment and the
   included sequences, then click **Build tree from this alignment**.
3. Click **Confirm current choices and review synteny**. Inspect the displayed
   neighbours and assign a role to each model in **Final models for Stage 3**.
   **Main model** designates the primary model for that genome and group.
4. Click **Calculate conservation score** to send your saved choices to the
   final stage.

![Stage 2 table for choosing each CDS model and saving a decision](docs/images/bgcv-stage-2.jpg)

<details>
<summary>See the alignment and final model choices</summary>

![Stage 2 alignment viewer with selected sequence rows](docs/images/bgcv-stage-2-alignment.jpg)

![Stage 2 final model roles after reviewing synteny](docs/images/bgcv-stage-2-synteny.jpg)

</details>

#### 3. Open the score

BGCV opens **Evidence and score** when the report is ready. The project keeps
the saved decisions and reports. Use **Scores TSV ↓** to export the result.
For the whole study, use **Current primary model scores · TSV** in
`work/my-study/project-report.html`.

Expand **Four components** to see the contributions from sequence, alignment,
synteny and structure. Each can contribute up to 25 points. An asterisk
marks a score with unavailable components. **Assessed maximum** shows how
many points were available from the measured components.

![Stage 3 dossier with conservation scores, the component breakdown and Scores TSV](docs/images/bgcv-stage-3.jpg)

## How locus reannotation works

In a working project, **Use saved loci and prepare models** starts reannotation
after locus review. BGCV extracts DNA around the saved loci. By default it
uses the anchor and nearby coding genes from the assembly annotation to
set the window. For assemblies with limited annotation, review the
[window settings](docs/STAGE2.md#reannotation-bounds-from-preliminary-synteny).

Tiberius predicts coding models for the selected DNA windows on CPU.
BGCV reuses a verified prediction when the window, model weights and runtime
settings match. It keeps available assembly models alongside Tiberius
predictions and compares the candidate proteins by BLASTP. **Model review**
shows the assembly annotation and prediction as separate sources of evidence.

The browser shows **Preparing coding models…** while the job runs in Docker.
On completion, review and save the models manually before calculating the score.
To revise a previous locus choice, return to **Candidate loci**, save the change
and click **Use saved loci and prepare models** again. The project records a
new preparation when the selection changes, keeps earlier reports in its
history and waits for a new review before calculating an updated score.

[Stage 2 computation and outputs](docs/STAGE2.md#computation-and-outputs) ·
[Resume an interrupted preparation](docs/STAGE2.md#continue-an-interrupted-run) ·
[Project commands for terminal workflows](docs/PROJECTS.md#commands)

## Install on a machine without internet

Download the images and required weights on a connected computer. Use the
destination platform, either `linux/amd64` or `linux/arm64`.

```sh
DOCKER_DEFAULT_PLATFORM=linux/amd64 bash scripts/bgcv-docker setup --with-tiberius
image=ghcr.io/rljech13/bgcv:sha-$(git rev-parse HEAD)
docker image save -o bgcv.tar "$image" "$image-tiberius"
```

Transfer `bgcv.tar`, the BGCV checkout, the prepared weight cache and your
input files to the computer with Docker. Load the image there.

```sh
docker image load -i bgcv.tar
BGCV_OFFLINE=1 bash scripts/bgcv-docker demo
```

For a full offline study, place the prepared weight cache in
`~/.cache/bgcv-docker` or set `BGCV_DOCKER_CACHE` to its location. Use
`BGCV_OFFLINE=1` for batch commands and supply local references and structures
for the components you want to measure. [Offline study settings](docs/DOCKER.md#keep-a-study-offline)

[Docker handbook](docs/DOCKER.md) · [Native installation](docs/SETUP_AND_DOWNLOAD.md) ·
[Project settings](docs/PROJECTS.md) · [Portable reports](docs/REPORT_PORTABILITY.md) ·
[Development](CONTRIBUTING.md) · [License](LICENSE)
