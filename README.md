# BGCV

Find candidate loci for a gene across genome assemblies, choose coding
models in the browser, and export the evidence and conservation scores.

[Quick start](#quick-start) · [After setup](#what-opens-after-setup) · [Use your own genomes](#start-a-study) · [Stage buttons](#use-the-stage-buttons) ·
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
using the [Stage 1 instructions](#stage-1-search-and-locus-review). Setup stops at
this review. To analyse your own genomes, start a study in the terminal below.

![Overview after setup with the FACTOR_A search awaiting locus review](docs/images/bgcv-first-launch.jpg)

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

### Stage 1 search and locus review

```sh
bash scripts/bgcv-docker work project init --name 'My study' --out /work/my-study \
  --genomes /work/inputs/genomes.tsv --targets /work/inputs/targets.tsv --model-executor local
bash scripts/bgcv-docker work project run --project /work/my-study --target my_gene --stage discover
```

The first command creates the study. The second searches for `my_gene`, the
`id` from `targets.tsv`. Open **`work/my-study/project-report.html`** and click
**Open locus review** under **Stage 1 · candidate loci** for that target.

1. Choose an assembly in **Genome**. Check the loci you want to carry forward.
   The candidate cards show query coverage and sequence identity. Expand
   **Synteny** to inspect the available neighbourhood evidence.
2. Click **Decision / reason**, choose **Investigate selected loci** and a short
   reason, then click **Save pair decision**. To record an unresolved or excluded
   pair, clear its locus checkboxes, choose that outcome and save.
3. Use **Next pair** until the saved count includes every assembly. Open
   **Download or reload decisions** → **Validate and download decisions TSV**.
   Save or move the downloaded file to `work/my-study/loci.decisions.tsv`.

![Stage 1 locus review with a checked candidate and a saved pair decision](docs/images/bgcv-stage-1.jpg)

Register the downloaded choices in the study before preparing the models.

```sh
bash scripts/bgcv-docker work project decisions --project /work/my-study --target my_gene \
  --stage discover --file /work/my-study/loci.decisions.tsv
```

### Stage 2 model preparation and review

Build the protein database once for your reference catalogue.

```sh
bash scripts/bgcv-docker work prepare-protein-database \
  --fasta /work/inputs/proteins.faa --out /work/protein-db
```

Open `work/my-study/project.json` in a text editor. The `options` field should
include this entry.

```json
"options": {
  "prepare-models": {"protein_db": "../protein-db"}
},
```

If an assembly lacks usable annotation, configure the prediction window
before preparing the models. [Stage 2 window settings](docs/STAGE2.md#reannotation-bounds-from-preliminary-synteny)

```sh
bash scripts/bgcv-docker work project run --project /work/my-study --target my_gene --stage prepare-models
bash scripts/bgcv-docker work project review --project /work/my-study --target my_gene \
  --app-out /work/my-study/review-app
bash scripts/bgcv-docker work review-browser /work/my-study/review-app
```

Keep the terminal open and visit the printed localhost address.

1. In **Choose gene models**, review the proposed CDS or choose another
   **Main model**. For each row, set the decision to **Use for next stage**,
   **Unresolved** or **Exclude**, then click **Save**.
2. Click **Save models and build alignment**. Inspect the alignment and the
   included sequences, then click **Build tree from this alignment**.
3. Click **Confirm current choices and review synteny**. Inspect the displayed
   neighbours and assign a role to each model in **Final models for Stage 3**.
   **Main model** designates the primary model for that genome and group.
4. Click **Download Stage 3 input** and save or move the JSON to
   `work/my-study/review.json`. Click **Finish and clean up** when done.

![Stage 2 table for choosing each CDS model and saving a decision](docs/images/bgcv-stage-2.jpg)

<details>
<summary>See the alignment and final model choices</summary>

![Stage 2 alignment viewer with selected sequence rows](docs/images/bgcv-stage-2-alignment.jpg)

![Stage 2 final model roles and the Download Stage 3 input button](docs/images/bgcv-stage-2-synteny.jpg)

</details>

### Stage 3 report and score

```sh
bash scripts/bgcv-docker work project handoff --project /work/my-study --target my_gene \
  --file /work/my-study/review.json
bash scripts/bgcv-docker work project run --project /work/my-study --target my_gene --stage report
```

Reload `work/my-study/project-report.html`. Under **Stage 3 · evidence and
scoring**, open the report and click **Scores TSV ↓**. For the whole study,
use **Current primary model scores · TSV** in the overview.

Expand **Four components** to see the contributions from sequence, alignment,
synteny and structure. Each can contribute up to 25 points. An asterisk
marks a score with unavailable components. **Assessed maximum** shows how
many points were available from the measured components.

![Stage 3 dossier with conservation scores, the component breakdown and Scores TSV](docs/images/bgcv-stage-3.jpg)

## Use the stage buttons

For a local Docker study, create the project and configure `protein_db` as above.
Then open the project once from the repository folder.

```sh
bash scripts/bgcv-docker work project-browser /work/my-study my_gene
```

Keep this terminal open. In the browser, click **Find loci** if the study
has no search result yet. Save one decision per assembly and click
**Use saved loci and prepare models**. BGCV registers those decisions and
opens the model review when preparation finishes. Reopening the project
restores saved locus decisions for the same search.

Review the coding models, alignment, tree and synteny as usual. After
assigning the final roles, click **Calculate conservation score**. BGCV
registers the final choices and opens the result. The study keeps the
submitted decisions as part of its existing project history.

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
