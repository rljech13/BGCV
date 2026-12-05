# Run BGCV in Docker

Start Docker and build `bgcv:local` using the [README](../README.md#quick-start).
Docker selects ARM64 or AMD64 for your machine. AMD64 needs AVX.

## Start a study

From the repository root, create `work/inputs/` and put your FASTA files,
`genomes.tsv`, `targets.tsv` and the protein naming reference `proteins.faa`
there. Use paths relative to each TSV. The commands use a target named
`family_a`. [Input formats](SETUP_AND_DOWNLOAD.md)

Run these commands in the same terminal. On the host, the study overview is
`work/my-study/project-report.html`.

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
bgcv_docker project run --project /work/my-study --target family_a --stage discover
```

Open the discovery report from the overview. Save a decision for each
assembly and export `work/my-study/loci.decisions.tsv`.

### 2. Prepare and review models

#### Prepare the models once

If the weights are already in `$BGCV_CACHE/tiberius`, proceed to the protein
database. Otherwise put the pinned archive from your verified BGCV cache
in `work/weights/vertebrates.tar.gz`. The upstream vertebrate URL now serves
a different model.

```sh
bgcv_docker setup-predictor --models-only --models vertebrates \
  --model-archives /work/weights
```

| Model archive | Pinned SHA-256 |
| --- | --- |
| `vertebrates.tar.gz` | `cffe4571ba515adbfe8d68b9fec58d2682320011836c4f167466cba5917c0149` |
| `mammalia.tar.gz` | `f57551eb5d6ee04a011d7b5c828e6283ded1e04d26135048185c9b27b1948053` |

For a mammal study, `bgcv_docker setup-predictor --models-only --models mammalia`
can fetch the pinned archive. Set `tiberius_model` to `mammalia` for the
applicable assemblies in `genomes.tsv`.

#### Run preparation and open review

Build the protein database once. In `work/my-study/project.json`, add
`"prepare-models": {"protein_db": "../protein-db"}` under `"options"`.
[Window settings and recovery](STAGE2.md)

```sh
bgcv_docker prepare-protein-database --fasta /work/inputs/proteins.faa --out /work/protein-db
bgcv_docker project decisions --project /work/my-study --target family_a \
  --stage discover --file /work/my-study/loci.decisions.tsv
bgcv_docker project run --project /work/my-study --target family_a --stage prepare-models
bgcv_docker project review --project /work/my-study --target family_a \
  --app-out /work/my-study/review-app
docker run --rm --hostname bgcv --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --publish 127.0.0.1:8765:8765 \
  --mount "type=bind,src=$BGCV_WORK,dst=/work" \
  --mount "type=bind,src=$BGCV_CACHE,dst=/cache" bgcv:local \
  review-workflow --app /work/my-study/review-app --container-port 8765
```

Open the printed URL. Save model choices, check the alignment and tree, review
synteny, and assign the final model roles. Click **Download Stage 3 input**
and save the export as `work/my-study/review.json`.

### 3. Build the report and score

```sh
bgcv_docker project handoff --project /work/my-study --target family_a --file /work/my-study/review.json
bgcv_docker project run --project /work/my-study --target family_a --stage report
```

Open `project-report.html` for the dossier and current TSV. Reuse the same
mount paths for future commands on this study.

## Run the software control

With the vertebrate weights prepared, run the control in a fresh folder.

```sh
STUDY=$(mktemp -d "$HOME/bgcv-control.XXXXXX")
CACHE="$HOME/.cache/bgcv-docker"
docker run --rm --network none --hostname bgcv --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --mount "type=bind,src=$STUDY,dst=/work" \
  --mount "type=bind,src=$CACHE,dst=/cache" \
  --entrypoint python bgcv:local /opt/bgcv-control/tests/release_workflow_smoke.py \
  --out /work/control --predictor-cache /cache/tiberius --prepare-only
```

Open `/work/control/review-app` with `review-workflow`. Save the JSON in the
control folder as `review.json`. Rerun the command with
`--resume --review-export /work/control/review.json` in place of `--prepare-only`.
The [browser test](../tests/container_review_browser.cjs) exercises the same
review controls.
