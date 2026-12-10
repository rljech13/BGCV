#!/usr/bin/env python3
"""Export an existing manuscript review as a portable static BGCV website."""

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import math
import re
import sys
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit, urlunsplit
from zipfile import ZipFile

# This exporter also runs directly from a source checkout.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genecontext.article_palette import recolor_html
from genecontext.alignment_blossom import BLOSSOM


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


def saved_alignment_script():
    implementation = Path(__file__).with_name("saved_alignment_view.js").read_text()
    return implementation.replace("/* BLOSSOM_PALETTE */ null", javascript_json(BLOSSOM), 1)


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
    return recolor_html(text.replace("</head>", f"{DEMO_STATUS}<style>{css}</style></head>", 1))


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


def saved_tree_script(gene):
    return f'<script src="../../../saved-model-tree.js" data-gene="{gene}"></script>'


def export_reviewed_trees(data, genes, site):
    """Export verified trees and their associated final-review alignments."""
    reviewed = {}
    sources = {}
    for row in data["rows"]:
        if row.get("tree_reviewed_newick"):
            key = f'{row["panel"]}/{row["tree_group"]}'
            reviewed.setdefault(key, set()).add((
                row["tree_reviewed_newick"].strip(), row["tree_review_status"]
            ))
            if row.get("tree_source_newick"):
                sources.setdefault(key, set()).add(row["tree_source_newick"].strip())
    panels = {gene: [] for gene in genes}
    for key, tree in data.get("trees", {}).items():
        gene, _, group = key.partition("/")
        if gene not in panels:
            continue
        newick = tree["reviewed_newick"].strip()
        svg = tree["reviewed"]
        source = reviewed.get(key, set())
        if not source or {value for value, _ in source} != {newick}:
            raise ValueError("Tree differs from the final review: " + key)
        if not newick.endswith(";") or not svg.startswith("<svg"):
            raise ValueError("Incomplete final tree: " + key)
        index = len(panels[gene]) + 1
        directory = site / "reports" / gene / "models"
        svg_path = f"reviewed-trees/tree-{index}.svg"
        newick_path = f"reviewed-trees/tree-{index}.nwk"
        write(directory / svg_path, svg)
        write(directory / newick_path, newick + "\n")
        entry = dict(group=group, svg=svg_path, newick=newick_path,
                     confirmed={status for _, status in source} == {"confirmed"})
        if tree.get("unrooted_newick") and tree.get("unrooted"):
            unrooted = tree["unrooted_newick"].strip()
            if sources.get(key) != {unrooted} or not unrooted.endswith(";") or not tree["unrooted"].startswith("<svg"):
                raise ValueError("Source tree differs from the final report's inference record: " + key)
            entry["source_svg"] = f"reviewed-trees/source-tree-{index}.svg"
            entry["source_newick"] = f"reviewed-trees/source-tree-{index}.nwk"
            write(directory / entry["source_svg"], tree["unrooted"])
            write(directory / entry["source_newick"], unrooted + "\n")
        if tree.get("alignment_fasta"):
            alignment_path = f"reviewed-trees/alignment-{index}.faa"
            write(directory / alignment_path, tree["alignment_fasta"])
            entry.update(alignment=alignment_path, labels=tree.get("alignment_labels", {}))
        panels[gene].append(entry)
    write(site / "saved-model-trees.json", json.dumps(panels, indent=2) + "\n")
    alignment_view = saved_alignment_script()
    tree_view = Path(__file__).with_name("saved_model_tree.js").read_text()
    write(site / "saved-model-tree.js", alignment_view + "\n" + tree_view)
    return sum(map(len, panels.values()))


def export_saved_handoff(rows, genes, site):
    """Show the archived final decisions at the end of the Stage 2 review."""
    panels = {gene: [] for gene in genes}
    for row in rows:
        if row["panel"] in panels and row.get("model_id") and row["decision"] in {"primary_target", "special_case"}:
            panels[row["panel"]].append({
                key: row.get(key, "") for key in ("model_id", "species", "assembly", "transcript", "decision")
            })
    for selections in panels.values():
        selections.sort(key=lambda row: (row["species"], row["assembly"], row["model_id"]))
    write(site / "saved-stage2-handoff.json", json.dumps(panels, indent=2) + "\n")
    return sum(map(len, panels.values()))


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
    text = text.replace("</body>", "<script>" + navigation + "</script>" + saved_tree_script(gene) + "</body>", 1)
    write_html(directory / "report.html", write_snapshot(text, MODEL_CSS))


def use_current_synteny_renderer(text):
    """Render the saved evidence with the shared BGCV comparison pane."""
    assets = Path(__file__).resolve().parents[1] / "genecontext"
    template = (assets / "stage2_review.txt").read_text()
    pane_start = '<section id="comparison1"'
    pane_code = "function createComparisonPane("
    pane_mount = "const pane = document.getElementById('comparison1');"
    if pane_start not in text:
        return text

    def section(html):
        start = html.index(pane_start)
        return start, html.index("</section>", start) + len("</section>")

    start, end = section(text)
    source_start, source_end = section(template)
    text = text[:start] + template[source_start:source_end] + text[end:]
    start = text.index(pane_code)
    end = text.index(pane_mount, start)
    boundary = template.index("const comparisons=[]")
    footer = template[template.index("__CLUSTER__") + len("__CLUSTER__"):boundary]
    comparison = (assets / "stage2_neighborhood.txt").read_text() + "\n"
    comparison += (assets / "stage2_cluster.txt").read_text() + footer
    text = text[:start] + comparison + "\n" + text[end:]

    css = template.split("<style>", 1)[1].split("</style>", 1)[0]
    start = text.index("<style>") + len("<style>")
    tail = text.find("body{background:white} section.comparison-pane", start, text.index("</style>", start))
    end = tail if tail >= 0 else text.index("</style>", start)
    return recolor_html(text[:start] + css + "\n" + text[end:])


def stage2_synteny_reports(data, manifest, genes, reports):
    """Export native models and matches verified against the Stage 2 checkpoint."""
    total_models = total_pairs = 0
    for gene, stages in genes.items():
        context = json.loads(gzip.decompress(base64.b64decode(data['review_contexts'][gene])))
        entry = PurePosixPath(stages['models']['entry']).parent
        with ZipFile(file_for(manifest, stages['models']['file'])) as archive:
            source_entry = next((p.as_posix() for p in [entry/'source.evidence.json', entry/'evidence.json', entry.parent/'evidence.json']
                if p.as_posix() in archive.namelist() and json.loads(archive.read(p.as_posix())).get('schema')=='stage2_review_v1'), None)
            if source_entry is None:
                raise ValueError('No prepared Stage 2 source in the saved checkpoint')
            raw = archive.read(source_entry); source = json.loads(raw)
            decision_entry = (entry/'decisions.snapshot.json').as_posix()
            if decision_entry not in archive.namelist():
                decision_entry = (entry/'review_data.json').as_posix()
            decisions = archive.read(decision_entry)
            supplement_entry = next((p.as_posix() for p in [entry/'annotation_context.json',entry.parent/'annotation_context.json']
                                     if p.as_posix() in archive.namelist()), None)
            supplement_raw = archive.read(supplement_entry) if supplement_entry else None
        if source.get('schema') != 'stage2_review_v1':
            raise ValueError('Synteny view must come from a prepared Stage 2 checkpoint')
        originals = {m['model_id']: m for m in source['models']}
        fields = ['contig','start','end','strand','region_id','source','original_model','cds_blocks','stop_blocks']
        for model in context['models']:
            original = originals[model['model_id']]
            if any(model.get(k) != original.get(k) for k in fields):
                raise ValueError('Stage 2 model geometry or CDS changed: '+model['model_id'])
        feature_fields = ['genome_id','original_gene','contig','start','end','strand','kind','biotype']
        # Context display IDs may be regenerated when the selected model gets
        # its own region. The native gene identity and geometry must be exact.
        annotation_features = source.get('annotation_features', [])
        if supplement_raw:
            supplement = json.loads(supplement_raw)
            if supplement.get('schema') != 'stage2_annotation_context_v1' or supplement.get('source_evidence_sha256') != hashlib.sha256(raw).hexdigest():
                raise ValueError('Stage 2 annotation supplement belongs to another checkpoint')
            annotation_features = supplement['features']
        features = {tuple(f.get(k) for k in feature_fields) for f in annotation_features}
        for feature in context.get('annotation_features', []):
            if tuple(feature.get(k) for k in feature_fields) not in features:
                raise ValueError('Stage 2 annotation geometry changed')
        original_pairs = {(p['model_a'], p['model_b']): p for p in source['neighbor_pairs']}
        for pair in context['neighbor_pairs']:
            original = original_pairs[(pair['model_a'], pair['model_b'])]
            if any(pair.get(k) != original.get(k) for k in
                   ['gene_a','gene_b','bitscore','identity','coverage_query','coverage_subject','kind','status']):
                raise ValueError('Stage 2 neighbor comparison changed')
        regions = {r['region_id'] for r in context['regions']}
        model_ids = {m['model_id'] for m in context['models']}
        for row in data['rows']:
            if row['panel'] == gene and row.get('model_id'):
                if row['model_id'] not in regions or row['model_id'] not in model_ids:
                    raise ValueError('Retained model is missing from the saved Stage 2 view')
        provenance = dict(schema='bgcv_saved_stage2_synteny_v1', panel=gene,
            source_schema=source['schema'], source_evidence_sha256=hashlib.sha256(raw).hexdigest(),
            source_entry=source_entry, saved_selection_entry=decision_entry,
            decisions_snapshot_sha256=hashlib.sha256(decisions).hexdigest(),
            models=len(context['models']), neighbor_pairs=len(context['neighbor_pairs']),
            native_model_geometry_and_CDS_verified=True, saved_pair_metrics_verified=True)
        provenance['native_annotation_geometry_verified'] = True
        provenance['annotation_supplement_sha256'] = hashlib.sha256(supplement_raw).hexdigest() if supplement_raw else None
        payload = javascript_json(dict(panel=context, selected=context['regions'][0]['region_id']))
        expression = "bgcvSelectSavedSynteny(" + payload + ")"
        text = data['review_context_viewer'].replace('/* STAGE4_CONTEXT_INPUT */', expression, 1)
        text = text.replace('<title>Stage 2–3 neighborhood comparison</title>',
                            '<title>Stage 2 · Synteny · '+gene+'</title>', 1)
        header = ('<script src="../../../saved-synteny-route.js"></script>'
                  '<header style="max-width:1440px;margin:24px auto;padding:0 24px">'
                  '<h1>Stage 2 · Synteny · '+gene+'</h1>'
                  '<p>Saved coding models, native genomic coordinates, and the neighbor comparisons from Stage 2.</p>'
                  '<nav><a href="../models/report.html">Model review</a> · '
                  '<a id="syntenyScoreDetails" href="../../score/report.html">S score details</a> · '
                  '<a href="provenance.json">Stage 2 source fingerprints</a></nav></header>')
        text = text.replace('</style>', '#comparisonPanels,#modelInfo{max-width:1440px;margin:20px auto;padding:0 24px}</style>'+header, 1)
        tail = '''<script>
const updateScoreLink=()=>{
  const selected=document.querySelector('[data-control="region"]').value;
  document.documentElement.dataset.modelId=selected;
  document.getElementById('syntenyScoreDetails').href='../../score/report.html#synteny-score/'+
    encodeURIComponent(PANEL)+'/'+encodeURIComponent(selected);
};
document.querySelector('[data-control="region"]').addEventListener('change',updateScoreLink);
updateScoreLink();
</script>'''.replace('PANEL', javascript_json(gene), 1)
        text = text.replace('</html>', tail+'</html>', 1)
        directory = reports/gene/'synteny'
        write_html(directory/'report.html', use_current_synteny_renderer(text))
        write(directory/'provenance.json', json.dumps(provenance, indent=2)+'\n')
        total_models += len(context['models']); total_pairs += len(context['neighbor_pairs'])
    write(reports.parent / "saved-synteny-route.js",
          Path(__file__).with_name("saved_synteny_route.js").read_bytes())
    return dict(stage2_synteny_views=len(genes), verified_stage2_models=total_models,
                verified_stage2_neighbor_comparisons=total_pairs)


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
    const url = new URL('../'+encodeURIComponent(panel)+'/synteny/report.html',location.href);
    if(id) url.searchParams.set('model',id);
    location.replace(url.href);
    return;
  }
  if (view === "synteny-score") {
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
    text = text[:start] + '''        button(part, "Open Stage 2 synteny", () => { location.href = row.synteny_link; });
        const blocks = button(part, "S score details", () => {
          const next = ["synteny-score", row.panel, row.model_id].map(encodeURIComponent).join("/");
          if (location.hash.slice(1) === next) showRoute();
          else route("synteny-score", row.panel, row.model_id);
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
  link(links, "Open Stage 2 synteny", row.synteny_link);''', 1)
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
    stage2_receipt = stage2_synteny_reports(data, manifest, genes, directory.parent)
    reviewed_trees = export_reviewed_trees(data, genes, directory.parent.parent)
    handoff_models = export_saved_handoff(data["rows"], genes, directory.parent.parent)

    assets = ScoreAssets(scope, directory / "assets")
    for row in data["rows"]:
        if row.get("model_id"):
            model_page = f'../{row["panel"]}/models/report.html'
            row["source_card"] = model_page
            row["synteny_link"] = '../'+row['panel']+'/synteny/report.html?model='+row['model_id']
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
    data.pop('review_contexts', None)
    data.pop('review_context_viewer', None)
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
        "reviewed_trees": reviewed_trees,
        "stage2_handoff_models": handoff_models,
        **stage2_receipt,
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
            "synteny": f"reports/{gene}/synteny/report.html",
            "score": urlunsplit(("", "", "reports/score/report.html", "", fragment)),
        }
        print(f"Exported {gene}", flush=True)
    receipt = score_report(manifest, next(iter(targets.values()))["score"], targets,
                           site / "reports" / "score", args.asset_root)
    shell = Path(__file__).resolve().parents[1] / "portable-review" / "desktop.html"
    template = shell.read_text(encoding="utf-8")
    demo = {"name": project["name"], "targets": pages}
    default = project.get("default_target")
    if isinstance(default, str) and default in pages:
        demo["default_target"] = default
    state = javascript_json(demo)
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
    receipt.update(genes=len(targets), report_pages=len(targets) * 4, site_bytes=report_bytes)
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
