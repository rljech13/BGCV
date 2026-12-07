#!/usr/bin/env python3
"""Export an existing manuscript review as a portable static BGCV website."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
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
    css += '[data-saved-demo-unavailable]{display:none!important}'
    return text.replace("</head>", f"{DEMO_STATUS}<style>{css}</style></head>", 1)


def prune_links(text, keep):
    def anchor(match):
        if keep(match[2]):
            return match[0]
        # The historical controller still updates these nodes. Removing an ID
        # breaks rendering before the selected model/region is initialized.
        identifier = re.search(r'\bid=("[^"]*"|\'[^\']*\')', match[1] + match[3])
        return (f'<a id={identifier[1]} data-saved-demo-unavailable hidden>{match[4]}</a>'
                if identifier else '')
    parts = SCRIPT.split(text)
    parts[::2] = (ANCHOR.sub(anchor, part) for part in parts[::2])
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


def model_report(manifest, page, directory, gene):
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
    navigation = Path(__file__).with_name("saved_synteny_navigation.js").read_text()
    navigation = navigation.replace("__PANEL_JSON__", javascript_json(gene))
    text = text.replace("</body>", "<script>" + navigation + "</script></body>", 1)
    write_html(directory / "report.html", write_snapshot(text, MODEL_CSS))


def calculated_synteny_report(text):
    """Keep the calculated diagram and make it directly addressable per model.

    The historical iframe is a different analysis. Never open it implicitly
    under the button for the score, or relabel it as calculated evidence.
    """
    route = '  const [view, panel, id] = parts;'
    if text.count(route) != 1:
        raise ValueError("Saved score report lacks the supported route handler")
    text = text.replace(route, route + '''
  if (view === "synteny") {
    const row = models.find(r => r.panel === panel && r.model_id === id) ||
      (!id && models.find(r => r.panel === panel && r.decision === "primary_target"));
    if (!row) {
      section("cards"); byId("card").replaceChildren();
      add(byId("card"), "p", "Calculated synteny is unavailable for this model.");
      return;
    }
    showAssembly(panel, row.assembly, row);
    const dialog = byId("synteny-blocks");
    if (dialog) dialog.showModal();
    else add(byId("card"), "p", "No calculated synteny was saved for this model.");
    return;
  }''', 1)
    start = text.index('        const blocks = button(part, "View synteny blocks",')
    end = text.index('        blocks.className = "action";', start)
    text = text[:start] + '''        const blocks = button(part, "View calculated synteny", () => {
          const next = ["synteny", row.panel, row.model_id].map(encodeURIComponent).join("/");
          if (location.hash.slice(1) === next) showRoute();
          else route("synteny", row.panel, row.model_id);
        });
''' + text[end:]
    start = text.index('  const original = add(dialog, "details", null, "context");')
    end = text.index('  add(dialog, "p", synteny.status);', start)
    text = text[:start] + text[end:]
    text = text.replace('  add(dialog, "p", synteny.status);',
                        '  add(dialog, "p", "Calculation status: " + details.status.replaceAll("_", " "));', 1)
    text = text.replace('  const windows = synteny.neighborsExamined;', '''  const windows = synteny.scoringTracks ? {
    upstream: synteny.scoringTracks.target.neighbors.filter(n => n.rank < 0).length,
    downstream: synteny.scoringTracks.target.neighbors.filter(n => n.rank > 0).length,
  } : null;''', 1)
    # Old reviewed-anchor choices remain historical evidence, not the current S.
    start = text.index('  const anchorById = new Map(synteny.anchors.map(')
    end = text.index('  const links = add(dialog, "div", null, "links");', start)
    text = text[:start] + text[end:]
    text = text.replace('"Review synteny evidence"', '"Calculated synteny evidence"', 1)
    text = text.replace('  dialog.id = "synteny-blocks";', '''  dialog.id = "synteny-blocks";
  dialog.dataset.modelId = row.model_id;
  dialog.dataset.referenceModelId = synteny.scoreDetails.reference_model_id || "";
  dialog.dataset.evidenceKind = "calculated-synteny";''', 1)
    text = text.replace('    line.append(create("title", {}, `${first.name} ↔ ${second.name}`));', '''    line.dataset.sourceGene = pair.source_gene;
    line.dataset.targetGene = pair.target_gene;
    line.append(create("title", {}, `${first.name} ↔ ${second.name}`));''', 1)
    text = text.replace('"Saved anchor audit · JSON"', '"Earlier anchor audit · JSON (not the S calculation)"', 1)
    text = text.replace('  link(links, "Open source neighborhood", row.synteny_link);', '''  link(links, "Calculated S and provenance · JSON", row.synteny_score_link);
  link(links, "Preliminary neighborhood · saved Stage 2", row.preliminary_synteny_link);''', 1)
    return text


def verify_calculated_synteny(data, source, scope):
    """Check the diagram against the actual linked calculation before export."""
    loaded = {}
    count = 0
    for row in data['rows']:
        if not row.get('model_id') or row.get('synteny_method') != 'joint-neighbor-gsc-v1':
            continue
        reference = row.get('synteny_score_link', '')
        parsed = urlsplit(reference)
        path = (source.parent / unquote(parsed.path)).resolve()
        if parsed.scheme or parsed.netloc or not path.is_relative_to(scope.resolve()):
            raise ValueError('Calculated synteny requires a local verified score packet')
        for parent in path.parents:
            if (parent / '.REMOTE_DATA.json').is_file():
                raise ValueError('Calculated synteny requires a verified server copy')
            if parent == scope.resolve():
                break
        if path not in loaded:
            loaded[path] = json.loads(path.read_text())
        packet = loaded[path]
        model = packet['models'][row['model_id']]
        view = data['synteny'][row['panel']+'/'+row['model_id']]
        if view['scoreDetails'] != model:
            raise ValueError('Saved diagram differs from calculated model: '+row['model_id'])
        value = row.get('score_synteny_25')
        if value not in (None, '', 'NA'):
            if model.get('S') is None or not math.isclose(float(value), model['S'], abs_tol=1e-7, rel_tol=0):
                raise ValueError('Saved S differs from calculated S: '+row['model_id'])
        elif model.get('S') is not None:
            raise ValueError('Missing S disagrees with calculation: '+row['model_id'])
        tracks = view.get('scoringTracks')
        if tracks:
            if tracks['pairs'] != model.get('lower_assignment', []):
                raise ValueError('Diagram pairs differ from calculated assignment: '+row['model_id'])
            for key, mid in [('target', row['model_id']), ('reference', model['reference_model_id'])]:
                geometry = packet['model_geometry'][mid]
                if any(tracks[key][k] != geometry[k] for k in ['contig','start','end','strand']):
                    raise ValueError('Diagram locus differs from calculation: '+mid)
            for side, field in [('reference', 'source_gene'), ('target', 'target_gene')]:
                ids = {n['gene'] for n in tracks[side]['neighbors']}
                used = [p[field] for p in tracks['pairs']]
                if not set(used) <= ids or len(used) != len(set(used)):
                    raise ValueError('Diagram assignment reuses or lacks a physical neighbor')
        elif model.get('lower_assignment'):
            raise ValueError('Calculated assignment has no saved scoring tracks')
        count += 1
    return count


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
    verified_synteny = verify_calculated_synteny(data, path, scope)

    assets = ScoreAssets(scope, directory / "assets")
    for row in data["rows"]:
        if row.get("model_id"):
            model_page = f'../{row["panel"]}/models/report.html'
            row["source_card"] = model_page
            row["preliminary_synteny_link"] = model_page + "?view=preliminary-synteny"
            row["synteny_link"] = 'report.html#synteny/' + row['panel'] + '/' + row['model_id']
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
    input_table_hash = table_hash
    rows = list(csv.reader(io.StringIO(table_bytes.decode()), delimiter='\t'))
    fields = {name: i for i, name in enumerate(rows[0])}
    links = {(r['panel'], r['model_id']): r['synteny_link'] for r in data['rows'] if r.get('model_id')}
    for cells in rows[1:]:
        key = cells[fields['panel']], cells[fields['model_id']]
        if key in links:
            cells[fields['synteny_link']] = links[key]
    output = io.StringIO()
    csv.writer(output, delimiter='\t', lineterminator='\n').writerows(rows)
    table_bytes = output.getvalue().encode()
    table_hash = hashlib.sha256(table_bytes).hexdigest()
    data["table_sha256"] = table_hash
    data["table_name"] = "scores.tsv"
    write(directory / "scores.tsv", table_bytes)
    text = text[:match.start(2)] + javascript_json(data) + text[match.end(2):]
    write_html(directory / "report.html", calculated_synteny_report(
        text.replace('"stage4_evidence.tsv"', '"scores.tsv"', 1)))
    return {
        "assemblies": len({r["assembly"] for r in data["rows"]}),
        "retained_models": sum(bool(r.get("model_id")) for r in data["rows"]),
        "score_table_sha256": table_hash,
        "input_score_table_sha256": input_table_hash,
        "verified_calculated_synteny_models": verified_synteny,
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
        model_report(manifest, stages["models"], directory / "models", gene)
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
