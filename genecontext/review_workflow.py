"""Start a saved portable review with linked, versioned Stage 3 dossiers."""

import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile

from .review_storage import SCRIPT


def editor_page(source, desktop_origin=None):
    root = Path(__file__).parent
    replaced = False

    def replace_handoff(match):
        nonlocal replaced
        opening, script, closing = match.groups()
        if not script.lstrip().startswith("// gcf-stop4-handoff-v1"):
            return match[0]
        if replaced:
            raise ValueError("The review app contains more than one Stage 3 handoff")
        replaced = True
        return opening + (root / "stop4_handoff.txt").read_text(encoding="utf-8") + closing

    html = SCRIPT.sub(replace_handoff, source)
    loader = '<script id="gcfReviewStorageLoader">'
    if not replaced or loader not in html:
        raise ValueError("Use an alignment-first Stage 2–3 app with saved review support")
    if "// gcf-stage4-navigation-v1" not in html:
        navigation = (root / "stage4_navigation.txt").read_text(encoding="utf-8")
        html = html.replace(loader, '<script type="application/x-gcf-review-script">' + navigation + '</script>' + loader, 1)
    if desktop_origin:
        if not re.fullmatch(r"http://127\.0\.0\.1:[1-9][0-9]{0,4}", desktop_origin):
            raise ValueError("Expected a local BGCV desktop origin")
        html = html.replace(loader, '<script>window.BGCVDesktopOrigin=' + json.dumps(desktop_origin) + ';</script>' + loader, 1)
    return html


def helper_path(app):
    system = platform.system().lower()
    machine = platform.machine().lower()
    arch = {"arm64": "arm64", "aarch64": "arm64", "x86_64": "amd64", "amd64": "amd64"}.get(machine)
    if system not in {"darwin", "linux", "windows"} or arch is None:
        raise ValueError("No portable review runtime for this platform")
    name = f"review-{system}-{arch}" + (".exe" if system == "windows" else "")
    override = os.environ.get("GCF_REVIEW_BIN_DIR")
    candidates = [Path(override)] if override else [Path(__file__).parent / "vendor" / "review", app / ".review" / "bin"]
    for folder in candidates:
        helper = (folder / name).resolve()
        if helper.is_file():
            return helper
    raise ValueError("The current review runtime is missing; provide it in GCF_REVIEW_BIN_DIR")


def serve(args):
    app = Path(args.app).resolve()
    dataset = json.loads((app / "review_data.json").read_text(encoding="utf-8"))
    if dataset.get("workflow") != "gcf_alignment_first_v1":
        raise ValueError("Expected an alignment-first Stage 2–3 app")
    page = editor_page((app / "report.html").read_text(encoding="utf-8"), getattr(args, "desktop_origin", None))
    helper = helper_path(app)
    capabilities = subprocess.run([str(helper), "-help"], capture_output=True, text=True, timeout=10)
    if "-report-python" not in capabilities.stderr + capabilities.stdout:
        raise ValueError("Update the portable review runtime to use linked Stage 3; the saved app can be reused")
    with tempfile.TemporaryDirectory(prefix="gcf-workflow-page-") as scratch:
        path = Path(scratch) / "report.html"
        path.write_text(page, encoding="utf-8")
        command = [str(helper), "-root", str(app), "-editor-page", str(path), "-report-python", sys.executable]
        if args.structures:
            command.extend(["-report-structures", str(Path(args.structures).resolve(strict=True))])
        if args.no_browser:
            command.append("-no-browser")
        if port := getattr(args, "container_port", None):
            if not 1 <= port <= 65535:
                raise ValueError("Container port must be between 1 and 65535")
            if "-container-port" not in capabilities.stderr + capabilities.stdout:
                raise ValueError("Update the review launcher to enable container port mapping")
            command.extend(["-container-port", str(port)])
        return subprocess.call(command)


def snapshot_review(root, action):
    """Handle one guarded review operation from the portable loopback runtime."""
    from .tree_review_service import ReviewState, prepare_overlay, validate_panel

    state = ReviewState(root)
    if action == "manifest":
        response = {"manifest": state.manifest}
    elif action == "state":
        saved = state.reviews()
        try:
            response = {"reviews": saved, "overlay": prepare_overlay(saved, state.manifest), "warnings": []}
        except ValueError as error:
            response = {"reviews": saved, "overlay": None, "warnings": [str(error)]}
    elif action == "assess":
        response = validate_panel(state.manifest, json.load(sys.stdin))
    elif action == "save":
        response = state.save(json.load(sys.stdin))
    else:
        raise ValueError("Unknown Stage 3 review operation")
    json.dump(response, sys.stdout, ensure_ascii=False, allow_nan=False)


if __name__ == "__main__":
    try:
        snapshot_review(Path(sys.argv[1]), sys.argv[2])
    except (ValueError, KeyError, TypeError, OSError) as error:
        print(str(error), file=sys.stderr)
        sys.exit(2)
