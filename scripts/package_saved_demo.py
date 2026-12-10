#!/usr/bin/env python3
"""Package the exact published BGCV site from a Git commit."""

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import tarfile
from zipfile import ZIP_DEFLATED, ZipFile


README = """BGCV manuscript demo
====================

Extract the whole ZIP and run the following command in this folder:

    python3 open-demo.py

Keep the terminal open while browsing. Choose DND1 for a worked example.
Stage 1 shows candidate loci and search evidence. Stage 2 contains coding
models, alignment, tree, synteny and saved model choices. Stage 3 presents
the evidence and conservation scores.

The demo contains saved results. You can also serve the site/ folder with
a local web server. Keep each .bgcv file alongside its report.html.

See release.json for the exact software and web snapshot commits.
"""


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def package(site_repo, revision, output):
    code_repo = Path(__file__).resolve().parents[1]
    code = git(code_repo, "rev-parse", "HEAD").decode().strip()
    site = git(site_repo, "rev-parse", revision + "^{commit}").decode().strip()
    publication = json.loads(git(site_repo, "show", site + ":publication.json"))
    if publication["code_commit"] != code:
        raise ValueError("The published site points to a different source commit")
    release = {**publication, "site_commit": site}
    launcher = Path(__file__).with_name("open_saved_demo.py")
    with ZipFile(output, "x", compression=ZIP_DEFLATED, compresslevel=6) as bundle:
        bundle.write(launcher, "open-demo.py")
        bundle.writestr("README.txt", README)
        bundle.writestr("release.json", json.dumps(release, indent=2) + "\n")
        command = ["git", "-C", str(site_repo), "archive", "--format=tar", site]
        with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
            with tarfile.open(fileobj=process.stdout, mode="r|") as source:
                for member in source:
                    if member.isdir():
                        continue
                    path = PurePosixPath(member.name)
                    if not member.isfile() or path.is_absolute() or ".." in path.parts:
                        raise ValueError("Unsupported site archive entry: " + member.name)
                    with source.extractfile(member) as payload, bundle.open("site/" + member.name, "w") as dest:
                        shutil.copyfileobj(payload, dest)
            if process.wait():
                raise RuntimeError("Could not read the published site Git tree")
    digest = hashlib.sha256()
    with output.open("rb") as archive:
        for chunk in iter(lambda: archive.read(1024 * 1024), b""):
            digest.update(chunk)
    output.with_suffix(output.suffix + ".sha256").write_text(f"{digest.hexdigest()}  {output.name}\n")
    return release


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site_repo", type=Path)
    parser.add_argument("site_commit")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(package(args.site_repo, args.site_commit, args.output)))


if __name__ == "__main__":
    main()
