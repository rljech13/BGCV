"""Offline project overview and manuscript score matrix; never starts jobs."""
import csv
import hashlib
from html import escape
import io
from os import replace
from pathlib import Path
from shlex import join
from tempfile import NamedTemporaryFile, mkdtemp
from urllib.parse import quote

from .project_run import status_rows


def conservation_matrix(project, statuses, state):
    from .conservation import verify_scores
    import json
    panels=[];all_rows=[];has_completed_report=False
    with project.genomes.open() as stream:
        genomes=list(csv.DictReader(stream,delimiter='\t'))
    for tid,target in project.targets.items():
        status=next(r for r in statuses if r['target']==tid and r['stage']=='stage4')
        current=project.current(state,tid,'stage4');groups={};reason=status['status'].replace('_',' ')
        if current and status['status']=='completed':
            has_completed_report = True
            root=Path(current['output'])
            from .project import path_from
            options=project.options(tid,'stage4')
            ref=path_from(project.root,options['score_references']) if options.get('score_references') else None
            standard=path_from(project.root,options['scoring_standard']) if options.get('scoring_standard') else None
            saved = path_from(project.root, options['scoring_evidence']) if options.get('scoring_evidence') else None
            try:
                verify_scores(root, ref, standard_file=standard, evidence_file=saved)
                evidence=json.loads((root/'evidence.json').read_text())
                for row in evidence['rows']:
                    if row['classification']!='primary_target':continue
                    groups.setdefault(row['group'],[]).append(row)
                    all_rows.append(dict(target=tid,**{k:v for k,v in row.items() if not isinstance(v,(list,dict))}))
                reason='No selected primary model'
            except (OSError,ValueError,KeyError) as error:
                reason=str(error)
        if groups:
            for group,models in groups.items():
                panels.append((target['gene']+(' / '+group if len(groups)>1 else ''),models,Path(current['output'])/'report.html',reason))
        else:panels.append((target['gene'],[],None,reason))
    known={g['genome_id'] for g in genomes}
    for row in all_rows:
        if row['genome_id'] not in known:
            genomes.append(dict(genome_id=row['genome_id'],species=row['species']));known.add(row['genome_id'])
    matrix_records=[]
    heading='<h2>Conservation overview</h2><p>Scores are on a fixed 0–100 scale. * marks an unavailable component. Open a model report for components and assessed maximum. Gene-tree review is separate.</p>'
    header='<tr><th>Gene / group</th>'+''.join('<th>'+escape(g.get('species') or g['genome_id'])+'</th>'for g in genomes)+'</tr>'
    body=[]
    for name,models,report,reason in panels:
        lookup={r['genome_id']:r for r in models};cells=[]
        for genome in genomes:
            r=lookup.get(genome['genome_id']);p=r.get('score_profile') if r else None
            matrix_records.append(dict(gene=name,genome_id=genome['genome_id'],species=genome.get('species') or genome['genome_id'],model_id=r['model_id'] if r else '',score_label=p['label'] if p else 'NA',score=p['earned'] if p else None,assessed_max=p.get('assessed_max') if p else None,status=p['status'] if p else 'unavailable',reason=p.get('reason','') if p else reason,
                scoring_method=p.get('method','') if p else '',
                scoring_standard=r.get('score_standard_fingerprint','') if r else ''))
            if not p or p['earned'] is None:
                cells.append('<td title="'+escape(reason if not p else p.get('reason') or 'No measured conservation components',quote=True)+'">NA</td>');continue
            t=p['earned']/100;rgb=[round(a+(b-a)*t)for a,b in zip([250,246,250],[89,31,79])]
            color='white'if p['earned']>60 else '#3d2038'
            url=report_url(project, report)+'#model_'+quote(r['model_id'])
            title=(f"{r['original_model']}. BGCV {p['earned']:.2f} points on the 0–100 scale. "
                   f"Assessed maximum {p.get('assessed_max', 100)}")
            if p.get('standard'):
                title += f". Standard {p['standard']} {p['version']}"
            cells.append('<td style="text-align:center;background:rgb('+','.join(map(str,rgb))+')"><a style="color:'+color+'" href="'+escape(url,quote=True)+'" title="'+escape(title,quote=True)+'">'+escape(p['label'])+'</a></td>')
        body.append('<tr><th>'+escape(name)+'</th>'+''.join(cells)+'</tr>')
    fields=list(dict.fromkeys(k for r in all_rows for k in r))or ['target','model_id','score_earned_100','score_assessed_max']
    cell_fields = list(matrix_records[0]) if matrix_records else ['gene','genome_id','score_label']
    return dict(html='<div class="scroll"><table><thead>'+header+'</thead><tbody>'+''.join(body)+'</tbody></table></div>',
                heading=heading, has_completed_report=has_completed_report, tables={
                    'project-conservation.tsv': tsv_bytes(all_rows, fields),
                    'project-conservation-cells.tsv': tsv_bytes(matrix_records, cell_fields)})


def tsv_bytes(rows, fields):
    output = io.StringIO(newline='')
    writer = csv.DictWriter(output, fieldnames=fields, delimiter='\t', extrasaction='ignore')
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue().encode('utf-8')


def publish_tables(project, tables):
    """Reuse identical outputs and publish changed tables beside existing files."""
    parent = project.root/'project-exports'
    if parent.is_symlink():
        raise ValueError('Project export directory must be inside the project')
    parent.mkdir(exist_ok=True)
    digest = hashlib.sha256()
    for name, contents in tables.items():
        digest.update(name.encode())
        digest.update(hashlib.sha256(contents).digest())
    folder = parent/digest.hexdigest()[:20]
    try:
        folder.mkdir()
    except FileExistsError:
        # An edited table or a partial previous write stays intact.
        if not folder.is_symlink() and all(
                not (folder/name).is_symlink() and (folder/name).is_file()
                and (folder/name).read_bytes() == contents for name, contents in tables.items()):
            return {name: str(folder/name) for name in tables}
        folder = Path(mkdtemp(prefix=folder.name+'-', dir=parent))
    for name, contents in tables.items():
        with (folder/name).open('xb') as handle:
            handle.write(contents)
    return {name: str(folder/name) for name in tables}


def write_report(project):
    state = project.load()
    rows=status_rows(project,state);body=[]
    for tid,target in project.targets.items():
        cells=[]
        target_rows = {row['stage']: row for row in rows if row['target'] == tid}
        for stage in ('stage1', 'stage2', 'stage4'):
            row = target_rows[stage]
            label, action = next_action(project, row)
            parts = ['<strong>'+escape(label)+'</strong>']
            if row['status'] not in {'stale', 'integrity_error'}:
                report_labels = {
                    'stage1': 'Open locus review',
                    'stage2': 'Open model review' if row['status'] in {'awaiting_model_review', 'reviewed'} else 'Open preparation report',
                    'stage4': 'Open evidence and scores',
                }
                parts.append(report_link(project, row.get('report'), report_labels[stage]))
                if stage == 'stage2' and row['status'] in {'awaiting_model_review', 'reviewed'}:
                    parts.append(report_link(project, target_rows['stage3'].get('report'), 'Open synteny and final model choices'))
            if row.get('log') and row['status'] in {'failed', 'completed_with_errors', 'running_or_interrupted'}:
                parts.append(report_link(project, row['log'], 'Open run log'))
            if action:
                parts.append('<small>'+action+'</small>')
            if row.get('detail'):
                parts.append('<small>'+escape(row['detail'])+'</small>')
            cells.append('<td>'+''.join(parts)+'</td>')
        body.append('<tr><th>'+escape(target['gene'])+'<small>'+escape(tid)+'</small></th>'+''.join(cells)+'</tr>')
    html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>BGCV · study</title><style>body{font:15px/1.5 system-ui;color:#233a3e;background:#f4f7f6;max-width:1200px;margin:40px auto;padding:20px}table{border-collapse:collapse;width:100%;background:white}th,td{text-align:left;padding:14px;border-bottom:1px solid #d9e3e0;vertical-align:top}small{display:block;color:#52656a;margin-top:5px}a{color:#125d64}code{background:#e4edeb;padding:2px 5px}.scroll{overflow:auto}</style>
<p>BGCV</p><h1>__NAME__</h1><p>Stage 1: discover loci → Stage 2: review coding models, alignments, trees and synteny → Stage 3: evidence report and conservation scores.</p>
<p>Open the current review from each row. For terminal commands in a Docker study, follow the <a href="https://github.com/rljech13/BGCV#start-a-study">Docker walkthrough</a>.</p>
<div class="scroll"><table><thead><tr><th>Gene / group</th><th>Stage 1 · candidate loci</th><th>Stage 2 · model and context review</th><th>Stage 3 · evidence and scoring</th></tr></thead><tbody>__ROWS__</tbody></table></div>
__SCORES__<p>Refresh this overview with __REFRESH__.</p></html>'''
    path = project.root/'project-report.html'
    if path.exists() and not any(title in path.read_text() for title in ['<title>Gene Context study</title>', '<title>BGCV · study</title>']):
        raise ValueError('Refusing to replace an unrelated project-report.html')
    matrix = conservation_matrix(project, rows, state)
    exports = publish_tables(project, matrix['tables'])
    primary = quote(Path(exports['project-conservation.tsv']).relative_to(project.root).as_posix())
    cells = quote(Path(exports['project-conservation-cells.tsv']).relative_to(project.root).as_posix())
    if matrix['has_completed_report']:
        scores = (matrix['heading']+f'<p><a href="{primary}" download>Current primary model scores · TSV</a>'
                  f' · <a href="{cells}" download>All heatmap cells · TSV</a></p>'+matrix['html'])
    else:
        scores = ('<h2>Conservation overview</h2><p>Scores appear here after Stage 3.</p>'
                  '<details><summary>Score table templates</summary>'
                  f'<p><a href="{primary}" download>Primary scores template · TSV</a>'
                  f' · <a href="{cells}" download>Heatmap template · TSV</a></p></details>')
    html = (html.replace('__NAME__', escape(project.data['name'])).replace('__ROWS__', ''.join(body))
            .replace('__SCORES__', scores)
            .replace('__REFRESH__', command(project, 'report')))
    with NamedTemporaryFile(mode='w', encoding='utf-8', dir=project.root, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(html)
            handle.close()
            replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)
    return dict(report=str(path), exports=exports, calculations_started=False)


def report_url(project, path):
    path = path.resolve()
    return quote(path.relative_to(project.root).as_posix()) if path.is_relative_to(project.root) else path.as_uri()


def report_link(project, value, label):
    if not value:
        return ''
    filename, separator, query = value.partition('?')
    path = Path(filename)
    if not path.is_file():
        return ''
    url = report_url(project, path)
    return '<p><a href="'+escape(url+separator+query, quote=True)+'">'+escape(label)+'</a></p>'


def command(project, action, *options):
    return '<code>'+escape(join(['bgcv', 'project', action, '--project', str(project.path), *options]))+'</code>'


def next_action(project, row):
    stage, status = row['stage'], row['status']
    target = ['--target', row['target']]
    if stage == 'stage2':
        step = [*target, '--stage', 'prepare-models']
        if status == 'blocked':
            return 'Waiting for Stage 1 choices', ''
        if status == 'plan_only':
            return 'Preparation needs setup', 'Configure <code>execution.prepare-models.mode</code> and the protein database in <code>project.json</code>.'
        if status == 'ready':
            return 'Ready to prepare models', command(project, 'run', *step)
        if status in {'queued', 'submitting'} or row.get('sealed'):
            return 'Check preparation status', command(project, 'sync')
        if status in {'failed', 'running_or_interrupted', 'completed_with_errors'}:
            if row.get('resumable'):
                return 'Preparation can resume if stopped', command(project, 'run', *step, '--resume')
            if status == 'running_or_interrupted':
                return 'Preparation running or interrupted', command(project, 'sync')
            message = 'Inspect the preparation report or log, then retry with '
            return 'Preparation needs attention', message+command(project, 'run', *step, '--new-attempt')
        if status == 'awaiting_review':
            return 'Models prepared', command(project, 'review', *target)
        if status == 'awaiting_model_review':
            export = command(project, 'handoff', *target, '--file', 'review.json')
            app = command(project, 'review', *target, '--app-out', row['target']+'-review-app')
            return ('Manual review ready', 'To calculate alignment and tree locally, package the workspace with '+app+
                    ' and run Start_review in that folder. Review the models and synteny, then register the downloaded final JSON with '+export+'.')
        if status == 'reviewed':
            return 'Review registered', ''
    elif stage == 'stage4' and status == 'ready':
        return 'Ready to calculate scores', command(project, 'run', *target, '--stage', 'report')
    elif stage == 'stage4' and status == 'stale' and row.get('ready_for_report'):
        return 'Report needs updating', command(project, 'run', *target, '--stage', 'report', '--new-attempt')
    elif stage == 'stage4' and status in {'blocked', 'stale'}:
        return 'Waiting for Stage 2 choices', ''
    elif stage == 'stage1' and status == 'ready':
        return 'Ready to find loci', command(project, 'run', *target, '--stage', 'discover')
    elif stage == 'stage1' and status in {'awaiting_review', 'review_incomplete'}:
        return 'Locus review needed', 'Save a decision for each assembly, then download and register the decisions TSV with '+command(
            project, 'decisions', *target, '--stage', 'discover', '--file', 'loci.decisions.tsv')+'.'
    return status.replace('_', ' ').capitalize(), ''
