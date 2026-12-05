# Batch Gene Conservation Visualizer (BGCV)

Find candidate genes across genome assemblies, review the models in your
browser, and export a conservation score with its supporting evidence.

## Quick start

Start Docker. From the repository root, build the image and run the included
two-assembly example.

```sh
docker build -t bgcv:local .
EXAMPLE=$(mktemp -d "$HOME/bgcv-example.XXXXXX")
cp -R examples/minimal/. "$EXAMPLE/"
docker run --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
  --mount "type=bind,src=$EXAMPLE,dst=/work" bgcv:local \
  project run --project /work --target family_a --stage discover
printf 'Open %s\n' "$EXAMPLE/project-report.html"
```

If `bgcv:local` is already built, start with `EXAMPLE=`. Open the report at
the printed path. The example finds two loci and stops for your review.

## Start a study

Follow the [Docker walkthrough](docs/DOCKER.md#start-a-study) with your genome
files and a protein, CDS or DNA query.

1. **Find loci.** Run discovery and export your selections.
2. **Review models.** Run Tiberius, then review the models, alignment, tree
   and synteny in the browser. Export the final choices as JSON.
3. **Get the score.** Import that JSON and generate the report. Open
   `project-report.html` for the dossier and the current TSV.

BGCV adds the measured B/A/S/D contributions, each worth up to 25 points.
An asterisk marks missing evidence. The report lists the assessed maximum
and the reason for each unavailable component. [How the score works](docs/CONSERVATION_SCORE.md)

[Native install and inputs](docs/SETUP_AND_DOWNLOAD.md) ·
[Commands and project settings](docs/PROJECTS.md) ·
[Portable reports](docs/REPORT_PORTABILITY.md) ·
[Development](CONTRIBUTING.md) ·
[MIT license](LICENSE) ·
[Third-party notices](THIRD_PARTY_NOTICES.md)
