#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

if ! command -v docker >/dev/null && [[ -x /Applications/Docker.app/Contents/Resources/bin/docker ]]; then
    export PATH="/Applications/Docker.app/Contents/Resources/bin:$PATH"
fi

if ! command -v docker >/dev/null; then
    printf 'Install Docker Desktop for Mac, then open Install BGCV.command again.\n' >&2
    printf 'https://docs.docker.com/desktop/setup/install/mac-install/\n' >&2
    exit 1
fi

if ! docker info --format '{{.ServerVersion}}' >/dev/null 2>&1; then
    open -a Docker
    for ((attempt=0; attempt<30; attempt++)); do
        if docker info --format '{{.ServerVersion}}' >/dev/null 2>&1; then
            break
        fi
        sleep 2
    done
fi

export BGCV_OPEN_REPORT="${BGCV_OPEN_REPORT:-1}"
exec /bin/bash scripts/bgcv-docker setup
