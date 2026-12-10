#!/usr/bin/env python3
"""Refresh the score view of an existing public BGCV demo from Figure 2 tables."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

from export_saved_demo import SCORE_DATA, javascript_json, write
from genecontext.report_views import score_alignment_script, score_tree_script, score_views_css


REFERENCES = ('chicken', 'human')
COMPONENTS = ('B', 'A', 'S', 'D')
ASSETS = ('protein_fasta', 'cds_fasta', 'alignment_fasta', 'structure_link', 'structure_preview')


def tsv(data):
    return list(csv.DictReader(io.StringIO(data.decode()), delimiter='\t'))


def comparison(total, components, accession, reason):
    if not total:
        return dict(reference_accession=accession, status=reason or 'unavailable', total=None)
    values = {key: float(components[key]) for key in COMPONENTS}
    if any(not 0 <= value <= 25 for value in values.values()) or not math.isclose(
        float(total), math.fsum(values.values()), rel_tol=0, abs_tol=1e-9
    ):
        raise ValueError('Invalid component sum in Figure 2 source table')
    return dict(reference_accession=accession, status='scored', total=float(total), **values)


def by_cell(rows, key=('panel', 'species')):
    result = {tuple(row[k] for k in key): row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f'Duplicate cells with fields {key}')
    return result


def read_source(bundle):
    with ZipFile(bundle) as archive:
        manifest = json.loads(archive.read('MANIFEST_SHA256.json'))

        def read(name):
            path = 'chapter_29_genes/' + name
            data = archive.read(path)
            if manifest[path] != dict(sha256=hashlib.sha256(data).hexdigest(), bytes=len(data)):
                raise ValueError('Unexpected source-table checksum: ' + name)
            return data

        return dict(main=tsv(read('reference_heatmap_cells.tsv')),
                    extra=tsv(read('reference_scores_cells.tsv')),
                    targeted=tsv(read('figure2_outlined_candidate_scores.tsv')),
                    inventory=tsv(read('panel_assembly_inventory.tsv')),
                    panel_groups=tsv(read('panel_groups.tsv')),
                    observed=json.loads(read('figure2_observed_window_synteny.json'))['scores'])


def annotate_observed(records, evidence):
    for row in evidence:
        record = records[row['panel'], row['species']]
        score = record['scores'][row['comparison']]
        pairs = row['matched_neighbors']
        if (row['model_id'] != record['model_id'] or row['reference_accession'] != score['reference_accession']
                or len({p['source_gene'] for p in pairs}) != len(pairs)
                or len({p['target_gene'] for p in pairs}) != len(pairs)
                or not math.isclose(score['S'], 25 * math.fsum(p['weight'] for p in pairs), abs_tol=1e-9)):
            raise ValueError('Short-window evidence differs from its published score')
        score['observed_flanks'] = row['observed_flanks']
        score['matched_neighbors'] = pairs


def reference_records(source, saved, site):
    inventory = by_cell(source['inventory'])
    supplements = by_cell(source['extra'])
    targeted = by_cell(source['targeted'], ('panel', 'species', 'reference'))
    model_rows = {row['model_id']: row for row in saved if row.get('model_id')}
    records = {}
    for row in source['main']:
        panel, species, assembly = (row[k] for k in ('panel', 'species', 'assembly'))
        key = (panel, species)
        saved_model = model_rows.get(row['model_id'])
        extra = supplements.pop(key, None)
        if inventory[key]['assembly'] != assembly or (extra and extra['assembly'] != assembly):
            raise ValueError(f'Mismatched assembly for {key}')
        record = dict(panel=panel, species=species, assembly=assembly, model_id=row['model_id'],
                      group=row['group'], source='unscored', review_status=inventory[key]['study_status'],
                      model_label='', links={}, scores={})
        if row['model_id']:
            if not saved_model or any(saved_model[k] != row[k] for k in ('panel', 'species', 'assembly')):
                raise ValueError(f'Cannot bind saved review to {key}')
            record.update(source='retained', model_label=saved_model.get('transcript') or row['model_id'])
            record['links'] = {k: saved_model[k] for k in ASSETS if saved_model.get(k)}
            if record['links'].get('structure_preview'):
                record['structure_preview_mode'] = saved_model.get('structure_preview_mode', '')
            record['links'].update(stage2= f'../{panel}/synteny/report.html?model={row["model_id"]}',
                                   review=f'../{panel}/models/report.html')
        if extra:
            if row['model_id']:
                raise ValueError(f'Reference row shadows a retained model for {key}')
            record.update(source='reference', model_label=extra['accession'])

        for ref in REFERENCES:
            candidate = targeted.pop((*key, ref), None)
            if candidate:
                if extra or row['model_id'] or candidate['assembly'] != assembly:
                    raise ValueError(f'Targeted recovery shadows an existing score for {key}')
                if record['model_id'] and record['model_id'] != candidate['model_id']:
                    raise ValueError(f'Different candidates across directions for {key}')
                record.update(source='targeted', model_id=candidate['model_id'], model_label=candidate['model_id'])
                score = comparison(candidate['full_score_100'], candidate, candidate['reference_accession'], '')
            else:
                current = extra or row
                if current[f'{ref}_partial']:
                    raise ValueError(f'Unexpected partial score for {key}/{ref}')
                accession_key = f'{ref}_accession' if extra else f'{ref}_reference'
                score = comparison(current[ref], {k: current['A' if k == 'A' else f'{ref}_{k}'] for k in COMPONENTS},
                                   current[accession_key], current[f'{ref}_reason'])
                if record['source'] == 'unscored':
                    if score['total'] is not None:
                        raise ValueError(f'Score without model provenance for {key}/{ref}')
                    score['status'] = 'no_scored_model'
            record['scores'][ref] = score
        for link in record['links'].values():
            path = link.split('?')[0].split('#')[0]
            if not (site/'reports'/'score'/path).is_file():
                raise ValueError('Broken saved evidence link: ' + link)
        records[key] = record
    if supplements or targeted or records.keys() != inventory.keys():
        raise ValueError('Source tables cover inconsistent sets of gene–assembly combinations')
    annotate_observed(records, source['observed'])
    return list(records.values())


def export_table(rows):
    fields = ['panel', 'species', 'assembly', 'group', 'model_id', 'model_label', 'source']
    score_columns = ('reference_accession', *COMPONENTS, 'total', 'status')
    supplemental_fields = ['model_assembly_or_source', 'model_status']
    output = io.StringIO()
    writer = csv.writer(output, delimiter='\t', lineterminator='\n')
    writer.writerow(fields + [f'{r}_{k}' for r in REFERENCES for k in score_columns]
                    + [f'{r}_{k}' for r in REFERENCES for k in ('partial', 'assessed_max')]
                    + supplemental_fields)
    for row in rows:
        writer.writerow([row[k] for k in fields] + [row['scores'][r].get(k) for r in REFERENCES for k in score_columns]
                        + [value for r in REFERENCES for value in (row['scores'][r].get('partial'),
                            row['scores'][r].get('assessed_max', 100 if row['scores'][r]['total'] is not None else None))]
                        + [row.get(k) for k in supplemental_fields])
    return output.getvalue().encode()


def archived_rows(path):
    return json.loads(SCORE_DATA.search(gzip.decompress(path.read_bytes()).decode())[2])['rows']


def saved_payload(site):
    report = (site/'reports'/'score'/'report.html').read_text()
    content = re.search(r'^const data = (\{.*\});$', report, re.M)
    if not content:
        raise ValueError('Missing saved records in the existing score report')
    return json.loads(content[1])


def saved_rows(site):
    previous_path = site/'reports'/'score'/'report.bgcv'
    if previous_path.is_file():
        return archived_rows(previous_path)
    rows = saved_payload(site)['rows']
    return [dict(row, transcript=row['model_label'], **row['links']) for row in rows if row['source']=='retained']


def export(bundle, site, output):
    source = read_source(bundle)
    rows = reference_records(source, saved_rows(site), site)
    counts = {ref: sum(row['scores'][ref]['total'] is not None for row in rows) for ref in REFERENCES}
    table = export_table(rows)
    digest = hashlib.sha256(table).hexdigest()
    panel_groups = source['panel_groups']
    if {row['panel'] for row in rows} != {row['panel'] for row in panel_groups}:
        raise ValueError('Heatmap groups do not cover the score panels')
    payload = dict(rows=rows, groups=panel_groups, counts=counts, table_sha256=digest)
    write_score_view(site, output, payload)
    write(output/'reports'/'score'/'scores.tsv', table)
    print(json.dumps(dict(panels=len(panel_groups), cells=len(rows), counts=counts, table_sha256=digest)))


def refresh_score_layout(site, output, evidence):
    """Update the saved viewer and recover verified preview links without recomputing scores."""
    payload = saved_payload(site)
    archive = {row['model_id']: row for row in archived_rows(evidence) if row.get('structure_preview')}
    for row in payload['rows']:
        original = archive.get(row['model_id'])
        if not original:
            continue
        links = row['links']
        if (not links.get('structure_link') or links['structure_link'] != original['structure_link']
                or any(row[key] != original[key] for key in ('panel', 'species', 'assembly'))):
            raise ValueError(f'Cannot bind the archived structure to {row["model_id"]}')
        preview = original['structure_preview']
        if not (site/'reports'/'score'/preview).is_file():
            raise ValueError('Missing archived structure preview: ' + preview)
        links['structure_preview'] = preview
        row['structure_preview_mode'] = original.get('structure_preview_mode', '')
    write_score_view(site, output, payload)


def write_score_view(site, output, payload):
    template = Path(__file__).with_name('saved_reference_scores.html').read_text()
    score_html = template.replace('/* SCORE_VIEWS_CSS */', score_views_css(), 1)
    score_html = score_html.replace('/* SAVED_ALIGNMENT_VIEW */', score_alignment_script(), 1)
    score_html = score_html.replace('/* SAVED_TREE_VIEW */', score_tree_script(), 1)
    score_html = score_html.replace('/* SCORE_DATA */ null', javascript_json(payload), 1)
    write(output/'reports'/'score'/'report.html', score_html)
    index = (site/'index.html').read_text()
    config = re.search(r'(window\.BGCV_SAVED_DEMO\s*=\s*)({.*?})(;\s*</script>)', index)
    if not config:
        raise ValueError('Missing saved-demo configuration on the landing page')
    state = json.loads(config[2])
    rows = payload['rows']
    panels = {row['panel'] for row in rows}
    if not panels <= state['targets'].keys():
        raise ValueError('Saved demo lacks a manuscript panel')
    state['targets'] = {panel: v for panel, v in state['targets'].items() if panel in panels}
    state['name'] = f'Manuscript study · {len(panels)} genes × {len({row["assembly"] for row in rows})} assemblies'
    state['score_revision'] = hashlib.sha256(score_html.encode()).hexdigest()[:12]
    shell = Path(__file__).resolve().parents[1] / 'portable-review' / 'desktop.html'
    index = shell.read_text().replace('</head>', f'<script>window.BGCV_SAVED_DEMO = {javascript_json(state)};</script></head>', 1)
    write(output/'index.html', index)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bundle', type=Path)
    parser.add_argument('site', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    export(args.bundle, args.site, args.output)
