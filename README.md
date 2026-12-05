# BGCV

Find candidate loci for a gene across genome assemblies, choose coding
models in the browser, and export the evidence and conservation scores.

[Quick start](#quick-start) · [Use your own genomes](#start-a-study) ·
[Install offline](#install-on-a-machine-without-internet) ·
[How scoring works](docs/CONSERVATION_SCORE.md)

![BGCV evidence report showing two selected coding models, their loci, conservation scores, and TSV downloads](docs/images/bgcv-dossier.png)

*Final report from the two-assembly Pou5f3 software control. The asterisk marks missing score components.*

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

## Start a study

Run the commands below from the repository root. Put your files in
`work/inputs/`. The launcher mounts `work/` as `/work` inside Docker
and keeps the model cache under `~/.cache/bgcv-docker` on the host.

```sh
mkdir -p work/inputs
```

### 1. Supply genomes and a query

Create these two tab-separated files in `work/inputs/`. Replace the file
names and gene name with yours. The example selects the mammalian
predictor for both assemblies.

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

Paths in each TSV are relative to that TSV. Use matching FASTA and GFF3 files
from the same assembly. A query can be a protein, CDS or genomic DNA. Put a
reference protein FASTA named `proteins.faa` in the same input folder for
naming predicted models. [Input formats](docs/SETUP_AND_DOWNLOAD.md#use-files-downloaded-by-a-colleague)

### 2. Search and save your loci

```sh
bash scripts/bgcv-docker work project init --name 'My study' --out /work/my-study \
  --genomes /work/inputs/genomes.tsv --targets /work/inputs/targets.tsv --model-executor local
bash scripts/bgcv-docker work project run --project /work/my-study --target my_gene --stage discover
```

Open **`work/my-study/project-report.html`** on your computer throughout the
study. Open the discovery report, save a decision for each assembly, and
export it to `work/my-study/loci.decisions.tsv`.

### 3. Prepare and review coding models

Build the protein database once for each reference catalogue. This example
uses the Mammalia predictor. For other species, choose an appropriate
predictor model. [Model selection and verified weight imports](docs/DOCKER.md#prepare-the-models-once)

```sh
bash scripts/bgcv-docker work prepare-protein-database \
  --fasta /work/inputs/proteins.faa --out /work/protein-db
```

In `work/my-study/project.json`, add
`"prepare-models": {"protein_db": "../protein-db"}` under `"options"`.
For assemblies without usable annotation, choose a supported prediction
window policy. [Stage 2 settings](docs/STAGE2.md#reannotation-bounds-from-preliminary-synteny)

```sh
bash scripts/bgcv-docker work project decisions --project /work/my-study --target my_gene \
  --stage discover --file /work/my-study/loci.decisions.tsv
bash scripts/bgcv-docker work project run --project /work/my-study --target my_gene --stage prepare-models
bash scripts/bgcv-docker work project review --project /work/my-study --target my_gene \
  --app-out /work/my-study/review-app
bash scripts/bgcv-docker work review-browser /work/my-study/review-app
```

Open the printed localhost address. Save your coding model choices, inspect
the alignment and tree, confirm the set for synteny review, and assign the
final model roles. Click **Download Stage 3 input** and save the JSON as
`work/my-study/review.json`. Click **Finish and clean up** when done.

### 4. Export the report and score

```sh
bash scripts/bgcv-docker work project handoff --project /work/my-study --target my_gene \
  --file /work/my-study/review.json
bash scripts/bgcv-docker work project run --project /work/my-study --target my_gene --stage report
```

Open the study overview again. It links to the final HTML dossier and the
current score TSV in `project-exports/`. The score sums the measured sequence,
alignment, synteny and structure components. Each contributes up to 25 points.
The report shows the assessed maximum when evidence is missing.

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
