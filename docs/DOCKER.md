# Run BGCV in Docker

The image includes BGCV, the pinned Tiberius 2.0.9 CPU runtime, BLAST+,
samtools, miniprot, MAFFT, IQ-TREE, US-align and the browser review launcher.
The host needs Docker and a browser. Projects, reference catalogues, model
archives and calculation caches live outside the image.

## Build

From the repository root, build for your platform. Use `linux/arm64` on
Apple Silicon and other ARM64 hosts, or `linux/amd64` on x86-64 hosts.

```sh
PLATFORM=linux/arm64
IMAGE=bgcv:local
docker buildx build --platform "$PLATFORM" --load -t "$IMAGE" .
```

With Docker's containerd image store, use
`--platform linux/arm64,linux/amd64` to load both variants under the same tag.

The AMD64 TensorFlow runtime requires AVX. When testing AMD64 on Apple
Silicon, use an emulator that exposes AVX, or use a native x86-64 host.

## Prepare the models once

Use two local directories: `CACHE` for the shared prepared weights and
predictions, and `ARCHIVES` for the original model archives. The model
installer verifies the entire archive and all extracted model files. Copy
the pinned archives out of a verified previous BGCV cache, where they are
named `models/vertebrates/archive.tar.gz` and
`models/mammalia/archive.tar.gz`. Name them as shown below.

| Archive in `ARCHIVES` | Pinned SHA-256 |
| --- | --- |
| `vertebrates.tar.gz` | `cffe4571ba515adbfe8d68b9fec58d2682320011836c4f167466cba5917c0149` |
| `mammalia.tar.gz` | `f57551eb5d6ee04a011d7b5c828e6283ded1e04d26135048185c9b27b1948053` |

The Greifswald vertebrate URL now serves a replacement model, with SHA-256
`f19ceb647ca52ae6a48fe5f05b0922e7e6b529dcf0b90e66868e89aaa95a2ecc`
when inspected. Keep using the pinned vertebrate archive for reproducing BGCV
results. The official [mammalian archive](https://bioinf.uni-greifswald.de/bioinf/tiberius/models/tiberius_nosm_weights_v2.tar.gz)
still matches the mammalian pin. To prepare just that model from the official
source, run `setup-predictor --models-only --models mammalia` with network
access and the same cache mount.

```sh
mkdir -p "$CACHE"
docker run --rm --platform "$PLATFORM" --network none \
  --mount "type=bind,src=$CACHE,dst=/cache" \
  --mount "type=bind,src=$ARCHIVES,dst=/weights,readonly" \
  "$IMAGE" setup-predictor --models-only --model-archives /weights
```

The analysis just uses the verified cache after this step. A Linux user
can pass `--user "$(id -u):$(id -g)" -e HOME=/tmp` consistently to write output
with the host's ownership. Both the cache and output directories must be
writable by that user.

## Search, review and score

Create a study using the [project configuration](PROJECTS.md). Put inputs
under the mounted study folder or mount their files at the paths used in
its TSVs. Use the same mount destinations and hostname for each invocation
of a study, including a resumed calculation. For an existing study, reuse
the original paths recorded in its ledger. A fresh study mounted at
`/work` works the same way on either platform.

```sh
# Set STUDY to the absolute directory containing project.json.
bgcv_docker() {
  docker run --rm --platform "$PLATFORM" --hostname bgcv --network none \
    --mount "type=bind,src=$STUDY,dst=/work" \
    --mount "type=bind,src=$CACHE,dst=/cache" "$IMAGE" "$@"
}

bgcv_docker project run --project /work --target TARGET --stage discover
```

Open `project-report.html` in the study folder, inspect the loci and save
the decision export into that folder. Configure
`execution.prepare-models.mode` as `local` for a local Docker study and set
`options.prepare-models.protein_db` to a local catalogue. Prepare a catalogue
from a reference protein FASTA with `prepare-protein-database --fasta … --out …`.
The container's default predictor cache is `/cache/tiberius`. For a fully
offline study, disable external metadata lookups and use local references.

```sh
bgcv_docker project decisions --project /work --target TARGET --stage discover \
  --file /work/loci.decisions.tsv
bgcv_docker project run --project /work --target TARGET --stage prepare-models
bgcv_docker project review --project /work --target TARGET --app-out /work/review-app

docker run --rm --platform "$PLATFORM" --hostname bgcv \
  --publish 127.0.0.1:8765:8765 \
  --mount "type=bind,src=$STUDY,dst=/work" \
  --mount "type=bind,src=$CACHE,dst=/cache" \
  "$IMAGE" review-workflow --app /work/review-app --container-port 8765
```

Open the localhost URL printed by the launcher. Save the model decisions,
inspect the alignment and tree, confirm the synteny review and assign
the final model roles. Select **Download Stage 3 input** and save the JSON
in the study directory. **Finish and clean up** closes the launcher and keeps
review decisions and calculated results. The exported JSON goes through
the project ledger so the study overview and TSVs reflect the accepted score.

```sh
bgcv_docker project handoff --project /work --target TARGET \
  --file /work/Stage3-report-input-EXAMPLE.json
bgcv_docker project run --project /work --target TARGET --stage report
```

## Run the software control

Use a separate disposable study and a fresh calculation cache for each
architecture. Mount the control parent at `/work` and run with
`--entrypoint python`.

```sh
docker run --rm --network none --platform "$PLATFORM" --hostname bgcv \
  --mount "type=bind,src=$STUDY,dst=/work" \
  --mount "type=bind,src=$CACHE,dst=/cache" \
  --entrypoint python "$IMAGE" /opt/bgcv-control/tests/release_workflow_smoke.py \
  --out /work/control --predictor-cache /cache/tiberius --prepare-only
```

Start the review server with `--app /work/control/review-app`. The
[browser control](../tests/container_review_browser.cjs) makes test-only
selections in its UI and saves `browser-export.json`. Run the same control
command again with `--resume --review-export /work/control/browser-export.json`
in place of `--prepare-only`. Check `verification.json` and the conservation
TSV. The software fixture can have missing biological evidence, which is
shown by the assessed maximum in the final report.
