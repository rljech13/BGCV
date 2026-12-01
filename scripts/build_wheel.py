#!/usr/bin/env python3
"""Build a reproducible wheel and record the exact source and tool versions."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from build_review import source_hashes, source_identity


BUILD_BACKEND = "setuptools==84.2.1"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git(root, *args):
    return subprocess.check_output(["git", *args], cwd=root)


def stage_sources(root, stage):
    names = sorted(set(git(root, "ls-files", "-co", "--exclude-standard", "-z").split(b"\0")))
    files = {}
    for raw in filter(None, names):
        name = os.fsdecode(raw)
        path = root / name
        if not path.is_file():
            continue
        dest = stage / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, dest)
        files[name] = sha256(dest)
    return files


def stage_launcher(runtime, stage):
    receipt = runtime / "build.json"
    build = json.loads(receipt.read_text(encoding="utf-8"))
    actual_sources = source_hashes(stage / "portable-review")
    if actual_sources != build["source_sha256"] or source_identity(actual_sources) != build["helper_source_sha256"]:
        raise ValueError("Portable launcher source differs from this wheel's source")
    vendor = stage / "genecontext/vendor/review"
    for name, digest in build["binaries_sha256"].items():
        source = runtime / name
        if sha256(source) != digest:
            raise ValueError("Portable launcher checksum differs: " + name)
        shutil.copyfile(source, vendor / name).chmod(0o755)
    shutil.copyfile(receipt, vendor / receipt.name)
    return build


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, help="Optional output from build_review.py")
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent.parent
    out = args.out.resolve()
    revision = git(root, "rev-parse", "HEAD").decode().strip()
    dirty = bool(git(root, "status", "--porcelain"))
    epoch = int(os.environ.get("SOURCE_DATE_EPOCH") or git(root, "log", "-1", "--format=%ct", revision))
    with tempfile.TemporaryDirectory(prefix="gcf-wheel-") as directory:
        work = Path(directory)
        stage = work / "source"
        sources = stage_sources(root, stage)
        embedded = stage_launcher(args.runtime.resolve(), stage) if args.runtime else None
        constraints = work / "constraints.txt"
        constraints.write_text(BUILD_BACKEND + "\n", encoding="utf-8")
        command = ["uv", "build", "--wheel", "--python", sys.executable, "--no-python-downloads",
                   "--build-constraints", str(constraints), "--out-dir", str(work / "dist"), str(stage)]
        if args.offline:
            command.append("--offline")
        subprocess.run(command, check=True, env=dict(os.environ, SOURCE_DATE_EPOCH=str(epoch), PYTHONHASHSEED="0"))
        wheel, = (work / "dist").glob("*.whl")
        digest = sha256(wheel)
        out.mkdir(parents=True, exist_ok=True)
        destination = out / wheel.name
        if destination.exists() and sha256(destination) != digest:
            raise ValueError("Build would overwrite a different wheel: " + str(destination))
        shutil.copyfile(wheel, destination)
        receipt = {"wheel": wheel.name, "wheel_sha256": digest, "source_date_epoch": epoch,
                   "git_revision": revision, "git_dirty": dirty, "source_sha256": sources,
                   "python": sys.version, "uv": subprocess.check_output(["uv", "--version"], text=True).strip(),
                   "build_backend": BUILD_BACKEND, "portable_runtime": embedded}
        destination.with_suffix(".build.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
        print(destination)


if __name__ == "__main__":
    main()
