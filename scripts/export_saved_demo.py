#!/usr/bin/env python3
"""Export an existing manuscript review as a portable static BGCV website."""

import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit, urlunsplit
from zipfile import ZipFile


SCORE_DATA = re.compile(r'(<script id="stage4-data"[^>]*>)(.*?)(</script>)', re.S)
ANCHOR = re.compile(r'<a\b([^>]*?)\bhref="([^"]+)"([^>]*)>(.*?)</a>', re.I | re.S)
SCRIPT = re.compile(r'(<script\b[^>]*>.*?</script>)', re.I | re.S)
SCRIPT_SRC = re.compile(r'(<script\s+src=")([^"]+)(")', re.I)
LOCAL_PREFIXES = (b"/mnt/data/", b"/Users/", b"/home/", b"/Volumes/", b"/scratch/",
                  b"/srv/", b"/tmp/", b"127.0.0.1", b"localhost", b"host1", b"host2")
LOCAL_LOCATOR = re.compile(
    rb'(?:/(?:mnt/data|Users|home|Volumes|scratch|srv|tmp)/'
    rb'|https?://(?:127\.0\.0\.1|localhost|host1|host2)(?=[:/]))[^\s<>"\'\\,;()\[\]]*'
)
SCORE_ASSETS = (
    "protein_fasta", "cds_fasta", "alignment_fasta", "structure_link",
    "structure_preview", "structure_metrics_link", "synteny_score_link",
)
DEMO_STATUS = '<meta name="bgcv-saved-demo" content="true">'
MODEL_CSS = (
    '#realignSelected,#rebuildCurrentAlignment,#buildSelectedTree,#undoLastReviewStep,'
    '#alignmentAdvanced input[type=file],#interactiveReview label:has(input[type=file]),'
    '#finalContextHandoff,#legacyStudyNotice label:has(input[type=file]),'
    'a[href="review_app.zip"],[data-action="send-alphafold"]'
    '{display:none!important}'
)
LOCI_CSS = (
    '.actions:has(> #reviewChoiceTop),#pairChoicePanel,#analysisGroupsPanel,'
    'details:has(#draft),#savePair,#reviewChoiceTop,#savePairTop'
    '{display:none!important}'
)


def javascript_json(value):
    return (json.dumps(value, ensure_ascii=True, separators=(",", ":"))
            .replace("<", r"\u003c").replace("&", r"\u0026"))


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(content, str):
        path.write_text(content, encoding="utf-8")
    else:
        path.write_bytes(content)


def write_html(path, text):
    content = text.encode() if isinstance(text, str) else text
    if len(content) < 512 * 1024:
        write(path, content)
        return
    payload = path.with_suffix(".bgcv")
    write(payload, gzip.compress(content, compresslevel=6, mtime=0))
    loader = """<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Opening saved BGCV report</title><p role="status">Opening saved report…</p>
<script>
(async () => {
  try {
    const response = await fetch(PAYLOAD);
    if (!response.ok) throw Error('HTTP ' + response.status);
    const html = await new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).text();
    document.open();
    document.write(html);
    document.close();
  } catch (error) {
    document.querySelector('[role=status]').textContent = 'Unable to open this saved report. ' + error.message;
  }
})();
</script></html>
"""
    write(path, loader.replace("PAYLOAD", javascript_json(payload.name), 1))


def write_snapshot(text, css):
    if "</head>" not in text:
        raise ValueError("Expected a complete report")
    return text.replace("</head>", f"{DEMO_STATUS}<style>{css}</style></head>", 1)


def prune_links(text, keep):
    parts = SCRIPT.split(text)
    parts[::2] = (ANCHOR.sub(lambda m: m[0] if keep(m[2]) else "", part)
                  for part in parts[::2])
    return "".join(parts)


def file_for(manifest, name):
    return (manifest.parent / name).resolve()


def loci_report(manifest, page, gene, captures):
    if page.get("url"):
        if captures is None:
            raise ValueError(f"Supply a captured Stage 1 report for {gene}")
        raw = (captures / f"{gene}.html.gz").read_bytes()
    else:
        raw = file_for(manifest, page["file"]).read_bytes()
    while raw.startswith(b"\x1f\x8b"):
        raw = gzip.decompress(raw)

    text = prune_links(raw.decode(), lambda link: link.startswith(("https://", "#")))
    text = text.replace("Review a locus, inspect its neighbors, then choose what to investigate.",
                        "Browse the saved candidates, search evidence and neighboring genes.")
    text = re.sub(r"function persist\(\)\{try\{localStorage\.setItem\('gcf-pair-review-'[^\n]+",
                  "function persist(){}", text, count=1)
    return write_snapshot(text, LOCI_CSS)


def model_report(manifest, page, directory):
    entry = PurePosixPath(page["entry"])
    with ZipFile(file_for(manifest, page["file"])) as archive:
        text = archive.read(entry.as_posix()).decode()
        base = entry.parent / "historical_trees"
        tree_index = base / "index.html"
        if tree_index.as_posix() in archive.namelist():
            for info in archive.infolist():
                path = PurePosixPath(info.filename)
                if path.is_relative_to(base) and ".." not in path.parts and (
                    path == tree_index or path.name == "tree.svg"
                ) and not info.is_dir():
                    dest = directory / "historical_trees" / path.relative_to(base)
                    write(dest, archive.read(info))

    text = prune_links(text, lambda link: link.startswith(("https://", "#")) or (
        link == "historical_trees/index.html" and (directory / link).is_file()
    ))
    text = text.replace("status.textContent='Connecting to the alignment runner…';connectPromise=connect();",
                        "status.textContent='Saved project · browse the stored alignment.';")
    text = text.replace("const hosted=!token&&location.protocol!=='file:';", "const hosted=false;")
    text = text.replace("Choose an outgroup and build the tree", "Inspect the saved tree")
    text = text.replace("<p> ·  · </p>", "")
    memory_storage = """const demoValues=new Map();
  const legacy={getItem:key=>demoValues.get(key)??null,
    setItem:(key,value)=>demoValues.set(key,value),removeItem:key=>demoValues.delete(key)};"""
    text = text.replace("const legacy = window.localStorage;", memory_storage)
    text = text.replace("    await open();", "    /* Saved demo uses memory for viewer state. */")
    write_html(directory / "report.html", write_snapshot(text, MODEL_CSS))


class ScoreAssets:
    """Copy only linked files resolved under the supplied research output root."""

    def __init__(self, scope, output):
        self.scope = scope.resolve()
        self.output = output
        self.copied = {}
        self.unavailable = set()
        self.checked = set()

    def address(self, base, reference, prefix="assets/"):
        if not reference:
            return ""
        address = urlsplit(reference)
        if address.scheme or address.netloc or address.path.startswith("/"):
            self.unavailable.add(reference)
            return ""
        path = (base / unquote(address.path)).resolve()
        if not path.is_relative_to(self.scope) or not path.is_file():
            self.unavailable.add(reference)
            return ""
        if path not in self.copied:
            for parent in path.parents:
                if parent in self.checked or not parent.is_relative_to(self.scope):
                    break
                if (parent / ".REMOTE_DATA.json").is_file():
                    raise ValueError("A linked asset requires a verified server copy")
                self.checked.add(parent)
            content = path.read_bytes()
            if path.suffix.lower() == ".html":
                content = SCRIPT_SRC.sub(
                    lambda m: m[1] + self.address(path.parent, m[2], "") + m[3],
                    content.decode(),
                ).encode()
            name = hashlib.sha256(content).hexdigest()[:24] + path.suffix.lower()
            if path.suffix.lower() == ".html":
                write_html(self.output / name, content)
            else:
                write(self.output / name, content)
                if path.name == "3Dmol-min.js":
                    vendor = Path(__file__).resolve().parents[1] / "genecontext" / "vendor"
                    for notice in ("3Dmol-min.js.LICENSE.txt", "3Dmol-LICENSE.txt"):
                        write(self.output / notice, (vendor / notice).read_bytes())
            self.copied[path] = name
        return urlunsplit(("", "", prefix + self.copied[path], address.query, address.fragment))


def score_report(manifest, stage, genes, directory, scope):
    path = file_for(manifest, stage["file"])
    text = path.read_text(encoding="utf-8")
    match = SCORE_DATA.search(text)
    if not match:
        raise ValueError("Could not locate the saved score data")
    data = json.loads(match[2])
    if {r["panel"] for r in data["rows"]} != set(genes):
        raise ValueError("Gene panel in the final scores differs from the project manifest")

    assets = ScoreAssets(scope, directory / "assets")
    for row in data["rows"]:
        if row.get("model_id"):
            model_page = f'../{row["panel"]}/models/report.html'
            row["source_card"] = model_page
            row["synteny_link"] = model_page + "?view=synteny"
        for key in SCORE_ASSETS:
            row[key] = assets.address(path.parent, row.get(key))
    for gene, source in data["synteny_audit_links"].items():
        data["synteny_audit_links"][gene] = assets.address(path.parent, source)
    table = (path.parent / data["table_name"]).resolve()
    if not table.is_relative_to(scope.resolve()):
        raise ValueError("Saved score table is outside the supplied output root")
    table_bytes = table.read_bytes()
    table_hash = hashlib.sha256(table_bytes).hexdigest()
    if data.get("table_sha256") and table_hash != data["table_sha256"]:
        raise ValueError("Saved score TSV differs from its report checksum")
    data["table_name"] = "scores.tsv"
    write(directory / "scores.tsv", table_bytes)
    text = text[:match.start(2)] + javascript_json(data) + text[match.end(2):]
    write_html(directory / "report.html", text.replace('"stage4_evidence.tsv"', '"scores.tsv"', 1))
    return {
        "assemblies": len({r["assembly"] for r in data["rows"]}),
        "retained_models": sum(bool(r.get("model_id")) for r in data["rows"]),
        "score_table_sha256": table_hash,
        "score_assets": len(assets.copied),
        "unavailable_score_references": len(assets.unavailable),
    }


def sanitize_for_publication(site):
    """Redact study-local locators in the exported copy and re-seal its score TSV."""
    table = site / "reports" / "score" / "scores.tsv"
    original = table.read_bytes()
    source_digest = hashlib.sha256(original).hexdigest()
    score_report_path = table.with_name("report.bgcv")
    if not score_report_path.exists():
        score_report_path = table.with_name("report.html")
    public_table = LOCAL_LOCATOR.sub(b"[local study locator]", original)
    table_digest = hashlib.sha256(public_table).hexdigest()
    redactions = 0
    for file in site.rglob("*"):
        if file.suffix not in {".bgcv", ".html", ".json", ".tsv", ".txt", ".svg"} or not file.is_file():
            continue
        compressed = file.suffix == ".bgcv"
        content = file.read_bytes()
        if compressed:
            content = gzip.decompress(content)
        updated = content
        if any(prefix in content for prefix in LOCAL_PREFIXES):
            updated, count = LOCAL_LOCATOR.subn(b"[local study locator]", content)
            redactions += count
        if file == score_report_path:
            updated = updated.replace(
                f'"table_sha256":"{source_digest}"'.encode(),
                f'"table_sha256":"{table_digest}"'.encode(), 1,
            )
        if updated != content:
            file.write_bytes(gzip.compress(updated, compresslevel=6, mtime=0) if compressed else updated)
    return {"redacted_local_locators": redactions, "source_score_table_sha256": source_digest,
            "score_table_sha256": table_digest}


def export(args):
    manifest = args.manifest.resolve()
    project = json.loads(manifest.read_text(encoding="utf-8"))
    targets = project["targets"]
    if not targets or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", gene) for gene in targets):
        raise ValueError("Expected a nonempty saved gene panel")
    if any(set(page) != {"loci", "models", "score"} for page in targets.values()):
        raise ValueError("Every target must have all three saved stages")
    scores = {file_for(manifest, page["score"]["file"]) for page in targets.values()}
    if len(scores) != 1:
        raise ValueError("Expected a single shared score report")
    args.output.mkdir()
    site = args.output / "site"
    pages = {}
    for gene, stages in sorted(targets.items()):
        directory = site / "reports" / gene
        write_html(directory / "loci" / "report.html",
                   loci_report(manifest, stages["loci"], gene, args.loci_captures))
        model_report(manifest, stages["models"], directory / "models")
        fragment = stages["score"].get("fragment", "")
        pages[gene] = {
            "loci": f"reports/{gene}/loci/report.html",
            "models": f"reports/{gene}/models/report.html",
            "score": urlunsplit(("", "", "reports/score/report.html", "", fragment)),
        }
        print(f"Exported {gene}", flush=True)
    receipt = score_report(manifest, next(iter(targets.values()))["score"], targets,
                           site / "reports" / "score", args.asset_root)
    shell = Path(__file__).resolve().parents[1] / "portable-review" / "desktop.html"
    template = shell.read_text(encoding="utf-8")
    state = javascript_json({"name": project["name"], "targets": pages})
    write(site / "index.html", template.replace(
        "</head>", f"<script>window.BGCV_SAVED_DEMO = {state};</script></head>", 1
    ))
    if args.public:
        receipt.update(sanitize_for_publication(site))
    write(args.output / "open-demo.py", Path(__file__).with_name("open_saved_demo.py").read_bytes())
    write(args.output / "README.txt", """BGCV manuscript demo
====================

Open a terminal in this folder and run one command.

    python3 open-demo.py

Choose a gene in the browser that opens. The buttons open candidate loci,
saved model review and the conservation score in one tab. Keep this terminal
open while using the demo.

With Docker, run the following command from this folder on macOS or Linux.

    docker run --rm -p 127.0.0.1:8080:80 -v "$PWD/site:/usr/share/nginx/html:ro" nginx:alpine

The site/ directory can also be deployed to a static web server. Keep the
.bgcv files beside their HTML pages. They contain compressed reports and
are expanded on demand by a browser with DecompressionStream support.
The reports show saved results from the study. No computation is started.
""")
    report_bytes = sum(f.stat().st_size for f in site.rglob("*") if f.is_file())
    receipt.update(genes=len(targets), report_pages=len(targets) * 3, site_bytes=report_bytes)
    write(args.output / "export.json", json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="Saved BGCV manuscript project JSON")
    parser.add_argument("output", type=Path, help="New directory for the static demo")
    parser.add_argument("--asset-root", type=Path, required=True,
                        help="Research output root containing the score and its linked assets")
    parser.add_argument("--loci-captures", type=Path,
                        help="Local captures named GENE.html.gz for URL-backed locus reports")
    parser.add_argument("--public", action="store_true", help="Redact study-local file paths and URLs")
    export(parser.parse_args())
