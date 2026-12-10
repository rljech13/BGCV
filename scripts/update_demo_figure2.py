#!/usr/bin/env python3
"""Publish the verified, flat manuscript score export in the saved demonstration."""

import argparse
from collections import Counter
import hashlib
import math
from pathlib import Path

from export_demo_reference_scores import (
    COMPONENTS, REFERENCES, by_cell, export_table, saved_payload, tsv, write, write_score_view,
)


KEY = ('panel', 'species', 'reference')
FILES = ('Figure_2.pdf', 'Figure_2.png', 'Figure_2.svg',
         'figure2_comparison_coverage.tsv', 'figure2_nanos3_alternate_assemblies.tsv')


def measurement(item):
    status = item['status']
    result = dict(reference_accession=item['reference_accession'], total=None)
    if status not in ('full', 'partial'):
        result.update(status={'self': 'reference_species_excluded', 'empty': 'no_scored_model'}.get(status, status))
        if status != 'self':
            result['reason'] = item['reason']
        return result
    points = {key: float(item[key]) if item[key] else None for key in COMPONENTS}
    earned = [value for value in points.values() if value is not None]
    maximum, score = int(item['assessed_max']), float(item['score'])
    if (len(earned) * 25 != maximum or (status == 'full') != (maximum == 100)
            or any(not 0 <= p <= 25 for p in earned)
            or not math.isclose(math.fsum(earned), score, rel_tol=0, abs_tol=1e-9)):
        raise ValueError(f'Inconsistent component sum: {item}')
    result.update(points)
    if status == 'full':
        result.update(status='scored', total=score)
    else:
        result.update(status='partial', partial=score, assessed_max=maximum)
    return result


def keep_evidence(path, row, model, aliases):
    if row['model_id'] == model or (row['source'] == 'reference' and row['model_label'] == model):
        return True
    prior = row.get('evidence_model_id', row['model_id'])
    alias = aliases.get((prior, model))
    if not alias or not row['links'].get('protein_fasta'):
        return False
    fasta = (path/row['links']['protein_fasta']).read_text()
    protein = ''.join(fasta.splitlines()[1:]).rstrip('*').upper()
    if hashlib.sha256(protein.encode()).hexdigest() != alias['protein_sha256']:
        raise ValueError('Saved FASTA differs from the verified alias: ' + model)
    return True


def latest_figure(site, output, figure, revision, alias_table=None):
    data = saved_payload(site)
    path = site/'reports'/'score'
    files = {name: (figure/name).read_bytes() for name in FILES}
    directions = by_cell(tsv(files['figure2_comparison_coverage.tsv']), KEY)
    keys = {(row['panel'], row['species'], ref) for row in data['rows'] for ref in REFERENCES}
    if directions.keys() != keys:
        raise ValueError('The manuscript matrix and the demo use different panels or species')
    aliases = by_cell(tsv(alias_table.read_bytes()), ('saved_model_id','model_id')) if alias_table else {}
    changed = 0
    for row in data['rows']:
        items = {ref: directions[row['panel'],row['species'],ref] for ref in REFERENCES}
        if {item['assembly'] for item in items.values()} != {row['assembly']}:
            raise ValueError('Inconsistent study assembly: ' + row['assembly'])
        models = {item['model_id'] for item in items.values() if item['model_id']}
        if len(models) > 1:
            raise ValueError(f'Inconsistent model across references: {row["panel"]} / {row["species"]}')
        model = next(iter(models), '')
        compatible = keep_evidence(path,row,model,aliases)
        if model and model != row['model_id']:
            if compatible and row['links']:
                row['evidence_model_id'] = row.get('evidence_model_id',row['model_id'])
            elif not compatible:
                row.update(source='targeted',links={},model_label=model)
                row.pop('evidence_model_id',None)
        if not model:
            row.update(source='unscored',links={},model_label='')
            row.pop('evidence_model_id',None)
        row['model_id'] = model
        for ref, item in items.items():
            previous = row['scores'][ref]
            score = measurement(item)
            if any(previous.get(k) != score.get(k) for k in ('total','partial','assessed_max')):
                changed += 1
            if compatible and all(previous.get(k) == score.get(k) for k in ('reference_accession','S')) and 'observed_flanks' in previous:
                score.update(observed_flanks=previous['observed_flanks'],matched_neighbors=previous['matched_neighbors'])
            row['scores'][ref] = score
        if row['source'] in ('partial_candidate','targeted'):
            row['source'] = 'partial_candidate' if any(item['status']=='partial' for item in items.values()) else 'targeted'
        for field, key in [('model_assembly_or_source','model_assembly_or_source'),('model_status','model_status'),
                           ('figure_note','model_review_note')]:
            row[field] = next((item[key] for item in items.values() if item[key]), '')

    status = Counter(row['status'] for row in directions.values())
    data['coverage'].update(matrix_status=dict(status), applicable_directions=len(directions)-status['self']-status['not_applicable'],
                            applicable_without_any_score=status['empty'] + status['unavailable_reference'],
                            applicable_without_full_score=status['empty'] + status['unavailable_reference'] + status['partial'])
    data['alternate_nanos3'] = tsv(files['figure2_nanos3_alternate_assemblies.tsv'])
    data['counts'] = {ref: sum(row['reference'] == ref and row['status'] == 'full' for row in directions.values())
                      for ref in REFERENCES}
    data['figure_revision'] = revision
    scores = export_table(data['rows'])
    data['table_sha256'] = hashlib.sha256(scores).hexdigest()
    write_score_view(site, output, data)
    dest = output/'reports'/'score'
    write(dest/'scores.tsv', scores)
    for name, content in files.items():
        write(dest/('Figure_2_manuscript.png' if name == 'Figure_2.png' else name),content)
    print(f'Figure 2 ({revision}): {changed} score directions updated. Matrix: {dict(status)}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('site',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('figure',type=Path)
    parser.add_argument('revision')
    parser.add_argument('--alias-table',type=Path)
    args = parser.parse_args()
    latest_figure(args.site,args.output,args.figure,args.revision,args.alias_table)
