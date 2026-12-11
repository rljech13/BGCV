"""Render the saved score views in an offline-capable Stage 3 dossier."""
import json
from pathlib import Path

from .alignment_blossom import BLOSSOM
from .sequence import sha256
from . import score_heatmap


ASSETS = Path(__file__).parent
VIEW_FILES = ('report_views.py','score_views.css','score_alignment_view.js','score_tree_view.js',
              'stage4_card_view.js','stage4_report.txt','alignment_blossom.py',
              'score_heatmap.py','score_heatmap.css','score_heatmap.js')


def script_json(value):
    return json.dumps(value, ensure_ascii=True, separators=(',', ':')).replace('<', r'\u003c').replace('&', r'\u0026')


def score_alignment_script():
    return (ASSETS/'score_alignment_view.js').read_text().replace('/* BLOSSOM_PALETTE */ null', script_json(BLOSSOM), 1)


def score_tree_script():
    return (ASSETS/'score_tree_view.js').read_text()


def score_views_css():
    return (ASSETS/'score_views.css').read_text()+'\n'+score_heatmap.css()


def dossier_heatmap(rows):
    entries=[score_heatmap.model_entry(row) for row in rows
             if row.get('classification') in ('primary_target','special_case')]
    return score_heatmap.matrix(entries)


def view_source_hashes():
    return {name:sha256(ASSETS/name) for name in VIEW_FILES}


def write_dossier_report(root, payload):
    evidence = {}
    present = {}
    for tree in payload['trees']:
        folder = root/tree['folder']
        files = dict(alignment='proteins.aligned.faa', svg='tree.svg', newick='ml.treefile',
                     source_svg='unrooted.svg', source_newick='unrooted.nwk')
        paths = {key:(folder/name).relative_to(root).as_posix() for key,name in files.items()
                 if (folder/name).is_file()}
        # Inline these two small evidence files for standalone file:// reports.
        for kind in ('alignment','svg','source_svg'):
            if kind in paths:
                evidence[paths[kind]] = (root/paths[kind]).read_text()
        labels = {sid:label for leaf in tree.get('leaves', [])
                  for sid,label in zip(leaf.get('sequence_ids',()),leaf.get('labels',()))}
        present[tree['group']] = dict(paths, labels=labels)
    html = (ASSETS/'stage4_report.txt').read_text().replace('/* SCORE_VIEWS_CSS */',score_views_css(),1)
    heatmap=dossier_heatmap(payload['rows'])
    (root/'conservation_heatmap.svg').write_text(score_heatmap.svg(heatmap),encoding='utf-8')
    (root/'conservation_heatmap.tsv').write_text(score_heatmap.tsv(heatmap),encoding='utf-8')
    html = html.replace('<!-- SCORE_HEATMAP_HTML -->',score_heatmap.render(heatmap,element_id='dossier-heatmap',svg_href='conservation_heatmap.svg',tsv_href='conservation_heatmap.tsv'),1)
    html = html.replace('/* SCORE_HEATMAP_VIEW */',score_heatmap.javascript(),1)
    html = html.replace('/* SCORE_ALIGNMENT_VIEW */',score_alignment_script(),1)
    html = html.replace('/* SCORE_TREE_VIEW */',score_tree_script(),1)
    html = html.replace('/* PROJECT_CARD_VIEW */',(ASSETS/'stage4_card_view.js').read_text(),1)
    html = html.replace('/* SCORE_EVIDENCE */ null',script_json(dict(text=evidence,groups=present)),1)
    if (root/'synteny.review.json').is_file():
        html = html.replace('Evidence JSON</a> ·','Evidence JSON</a> · <a href="synteny.review.json">Reviewed synteny</a> ·',1)
    (root/'report.html').write_text(html.replace('__DATA__',script_json(payload),1),encoding='utf-8')
