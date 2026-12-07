# BGCV in Docker

Use the [README](../README.md#quick-start) to install Docker and run
`bash scripts/bgcv-docker setup` or open **Install BGCV.command** on macOS.
Setup pulls the lightweight image for the Git commit and runs the discovery
example. Preparing coding models pulls the matching image with Tiberius.
In WSL, change to the folder containing the printed `project-report.html`
and run `explorer.exe .` to open it from Windows Explorer.
Docker shares the base layers between the two images. To prepare both images
and the Mammalia weights in one command, run
`bash scripts/bgcv-docker setup --with-tiberius`.

For a checkout without published images, prefix the launcher with
`BGCV_BUILD_FROM_SOURCE=1` to build the same Docker targets locally.

## Prepare the models once

The first model preparation that uses Mammalia downloads its weights into the
shared cache. To prepare those weights separately, run the command below.
BGCV validates the archive and the
extracted files before inference.

```sh
mkdir -p work
bash scripts/bgcv-docker work setup-predictor --models-only --models mammalia
```

For the pinned vertebrate model used by existing BGCV projects, get
`models/vertebrates/archive.tar.gz` from a verified BGCV cache. The current
upstream vertebrate URL serves a replacement model. Copy the pinned archive
to `work/weights/vertebrates.tar.gz` and import it.

```sh
bash scripts/bgcv-docker work setup-predictor --models-only --models vertebrates \
  --model-archives /work/weights
```

| File in `work/weights/` | SHA-256 |
| --- | --- |
| `vertebrates.tar.gz` | `cffe4571ba515adbfe8d68b9fec58d2682320011836c4f167466cba5917c0149` |
| `mammalia.tar.gz` | `f57551eb5d6ee04a011d7b5c828e6283ded1e04d26135048185c9b27b1948053` |

Select the installed model per assembly with `tiberius_model` in
`genomes.tsv`. An empty value defaults to `vertebrates`. BGCV also accepts
a compatible local model directory. [Genome input format](SETUP_AND_DOWNLOAD.md#use-files-downloaded-by-a-colleague)

## Keep a study offline

### Install on a machine without internet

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
for the components you want to measure.

Use the same mount locations throughout a study or when resuming a run.
The launcher maps the first argument to `/work` and the cache to `/cache`.
`BGCV_IMAGE` and `BGCV_TIBERIUS_IMAGE` override the default image tags.
`BGCV_DOCKER_CACHE` selects a host cache. `BGCV_REVIEW_PORT` changes the
localhost port if 8765 is occupied.

To block network access for analysis containers, set `BGCV_OFFLINE=1`.
Set Stage 1 `query_metadata_lookup` to `"off"` if all queries are local.
For final synteny, set `synteny_offline` to `true` and supply the required
local evidence. Supply structure files locally for structural comparisons.
The review browser uses localhost. [Project settings](PROJECTS.md)

## Run the software control

The control runs packaged discovery and Tiberius on a small test dataset.
Use the public mammalian weights prepared above.

```sh
STUDY=$(mktemp -d "$HOME/bgcv-control.XXXXXX")
CACHE="$HOME/.cache/bgcv-docker"
bash scripts/bgcv-docker setup --with-tiberius
TIBERIUS_IMAGE=ghcr.io/rljech13/bgcv:sha-$(git rev-parse HEAD)-tiberius
docker run --rm --pull never --network none --hostname bgcv --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --mount "type=bind,src=$STUDY,dst=/work" \
  --mount "type=bind,src=$CACHE,dst=/cache" \
  --entrypoint python "$TIBERIUS_IMAGE" /opt/bgcv-control/tests/release_workflow_smoke.py \
  --model mammalia --out /work/control --predictor-cache /cache/tiberius --prepare-only
bash scripts/bgcv-docker "$STUDY" review-browser /work/control/review-app
```

Review the models using the steps in the [README](../README.md#2-review-models-alignment-tree-and-synteny).
Save the export as `control/review.json` inside `$STUDY`. Rerun the Docker
command with `--resume --review-export /work/control/review.json` in place of
`--prepare-only` to verify the final dossier and TSV. The
[browser test](../tests/container_review_browser.cjs) exercises the same controls.
