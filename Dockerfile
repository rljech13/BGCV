# syntax=docker/dockerfile:1
FROM python:3.12-slim-bookworm@sha256:44cf1793efa7c7a476bb0f2cff81443f4a072c90c1cb127e2924933daa3e8c64 AS python-base

FROM python-base AS engines
ARG TARGETARCH
RUN apt-get update && apt-get install -y --no-install-recommends build-essential curl zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
RUN curl -fLsS --retry 3 https://codeload.github.com/lh3/miniprot/tar.gz/refs/tags/v0.18 -o miniprot.tar.gz \
    && echo 'e1b5c08571fa3a4aa225da8ec9c6e744cd116b4dc50d9e187114cffe336921ee  miniprot.tar.gz' | sha256sum -c - \
    && tar -xzf miniprot.tar.gz && make -C miniprot-0.18 -j2 \
    && install -D miniprot-0.18/miniprot /tools/bin/miniprot \
    && install -Dm644 miniprot-0.18/LICENSE.txt /tools/share/licenses/miniprot/LICENSE
RUN curl -fLsS --retry 3 https://codeload.github.com/pylelab/USalign/tar.gz/23f14ffcf8647f2dc1c0e01043db3a7f3a661c28 -o usalign.tar.gz \
    && echo '2d485ac1e10ce04ce78372d4c7ea9b59567cffe3fa0463882b17bd71e9f79765  usalign.tar.gz' | sha256sum -c - \
    && mkdir usalign && tar -xzf usalign.tar.gz -C usalign --strip-components=1 \
    && make -C usalign USalign \
    && install -D usalign/USalign /tools/bin/USalign \
    && install -Dm644 usalign/LICENSE /tools/share/licenses/USalign/LICENSE
RUN case "$TARGETARCH" in \
      arm64) flavor=arm; digest=8a2c72418356b6e7a43462322fc33d7b68a6a485662ef92b6fa0b512d723db19 ;; \
      amd64) flavor=intel; digest=2fe1f38daba07a7fb00b696572291e9a72a4e18918619c57c70f63857096bdbc ;; \
      *) echo "Unsupported platform: $TARGETARCH" >&2; exit 1 ;; \
    esac \
    && archive="iqtree-3.0.1-Linux-$flavor" \
    && curl -fLsS --retry 3 "https://github.com/iqtree/iqtree3/releases/download/v3.0.1/$archive.tar.gz" -o iqtree.tar.gz \
    && echo "$digest  iqtree.tar.gz" | sha256sum -c - \
    && tar -xzf iqtree.tar.gz "$archive/bin/iqtree3" \
    && install -D "$archive/bin/iqtree3" /tools/bin/iqtree3 \
    && curl -fLsS --retry 3 https://raw.githubusercontent.com/iqtree/iqtree3/v3.0.1/LICENSE -o iqtree.LICENSE \
    && echo 'c03cea027b4b40e4402fabd08557736727ec3d5bc54ad64ab6472de432198cad  iqtree.LICENSE' | sha256sum -c - \
    && install -Dm644 iqtree.LICENSE /tools/share/licenses/iqtree/LICENSE

FROM python-base AS predictor
ARG TARGETARCH
ENV PIP_DISABLE_PIP_VERSION_CHECK=1
RUN apt-get update && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
COPY genecontext/tiberius_backend.py genecontext/tiberius_cpu_requirements.txt /locks/
RUN --mount=type=cache,target=/root/.cache/pip,id=bgcv-predictor-${TARGETARCH} \
    python -m venv /opt/tiberius \
    && TIBERIUS_REF="$(sed -n 's/^TIBERIUS_COMMIT = "\([0-9a-f]*\)"$/\1/p' /locks/tiberius_backend.py)" \
    && test "${#TIBERIUS_REF}" -eq 40 \
    && /opt/tiberius/bin/pip install -r /locks/tiberius_cpu_requirements.txt \
       "tiberius @ git+https://github.com/Gaius-Augustus/Tiberius.git@${TIBERIUS_REF}" \
    && /opt/tiberius/bin/pip check

FROM --platform=$BUILDPLATFORM golang:1.24-alpine@sha256:8bee1901f1e530bfb4a7850aa7a479d17ae3a18beb6e09064ed54cfd245b7191 AS launchers
RUN apk add --no-cache python3
WORKDIR /src
COPY portable-review/ portable-review/
COPY scripts/build_review.py scripts/
COPY LICENSE .
COPY genecontext/vendor/review/LICENSE-Go.txt genecontext/vendor/review/
RUN --mount=type=cache,target=/root/.cache/go-build \
    python3 scripts/build_review.py --platform all --out /launchers

FROM python-base AS bgcv-light
LABEL org.opencontainers.image.title="BGCV"
LABEL org.opencontainers.image.source="https://github.com/rljech13/BGCV"
ARG TARGETARCH
RUN apt-get update && apt-get install -y --no-install-recommends ncbi-blast+ samtools mafft libgomp1 libstdc++6 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=engines /tools/ /usr/local/
COPY --from=launchers /launchers/ /opt/bgcv-review/
ENV PYTHONDONTWRITEBYTECODE=1 PIP_DISABLE_PIP_VERSION_CHECK=1 \
    BGCV_PREDICTOR_CACHE=/cache/tiberius \
    GCF_REVIEW_BIN_DIR=/opt/bgcv-review XDG_CACHE_HOME=/cache
WORKDIR /src
COPY pyproject.toml README.md LICENSE THIRD_PARTY_NOTICES.md ./
COPY bgcv/ bgcv/
COPY genecontext/ genecontext/
RUN --mount=type=cache,target=/root/.cache/pip,id=bgcv-app-${TARGETARCH} \
    python -m pip install '.[structures]' scipy==1.18.1 numpy==2.5.5 gemmi==0.7.5 \
    && python -m pip check \
    && rm -rf /src/*
COPY tests/release_workflow_smoke.py /opt/bgcv-control/tests/
COPY tests/fixtures/HS04636.fna tests/fixtures/PTGS2.reference.faa /opt/bgcv-control/tests/fixtures/
COPY examples/queries/chicken_Pou5f3.cds.fna examples/queries/chicken_Pou5f3.protein.faa /opt/bgcv-control/examples/queries/
WORKDIR /work
ENTRYPOINT ["bgcv"]

FROM bgcv-light AS bgcv-tiberius
COPY --from=predictor /opt/tiberius/ /opt/tiberius/
ENV BGCV_TIBERIUS_PYTHON=/opt/tiberius/bin/python
RUN python -c 'from genecontext.tiberius_backend import runtime_info; runtime_info("/opt/tiberius/bin/python")'
