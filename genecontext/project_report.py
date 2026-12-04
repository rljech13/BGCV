"""Offline project overview and manuscript score matrix; never starts jobs."""
import csv
from html import escape
from pathlib import Path
from urllib.parse import quote

from .project_run import status_rows
from .sequence import write_tsv


def conservation_matrix(project, statuses):
    from .conservation import verify_scores
    import json
    state=project.load();panels=[];all_rows=[]
    with project.genomes.open() as stream:
        genomes=list(csv.DictReader(stream,delimiter='\t'))
    for tid,target in project.targets.items():
        status=next(r for r in statuses if r['target']==tid and r['stage']=='stage4')
        current=project.current(state,tid,'stage4');groups={};reason=status['status'].replace('_',' ')
        if current and status['status']=='completed':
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
            color='white'if p['earned']>60 else '#3d2038';url=report.as_uri()+'#model_'+quote(r['model_id'])
            title=f"{r['original_model']}. BGCV {p['earned']:.2f} / 100. Assessed maximum {p.get('assessed_max', 100)}"
            if p.get('standard'):
                title += f". Standard {p['standard']} {p['version']}"
            cells.append('<td style="text-align:center;background:rgb('+','.join(map(str,rgb))+')"><a style="color:'+color+'" href="'+escape(url,quote=True)+'" title="'+escape(title,quote=True)+'">'+escape(p['label'])+'</a></td>')
        body.append('<tr><th>'+escape(name)+'</th>'+''.join(cells)+'</tr>')
    fields=list(dict.fromkeys(k for r in all_rows for k in r))or ['target','model_id','score_earned_100','score_assessed_max']
    write_tsv(project.root/'project-conservation.tsv',all_rows,fields)
    write_tsv(project.root/'project-conservation-cells.tsv',matrix_records,list(matrix_records[0]) if matrix_records else ['gene','genome_id','score_label'])
    return heading+'<p><a href="project-conservation.tsv" download>Current primary model scores · TSV</a> · <a href="project-conservation-cells.tsv" download>All heatmap cells · TSV</a></p><div class="scroll"><table><thead>'+header+'</thead><tbody>'+''.join(body)+'</tbody></table></div>'


def write_report(project):
    rows=status_rows(project);body=[]
    for tid,target in project.targets.items():
        cells=[]
        for stages in [('stage1',),('stage2','stage3'),('stage4',)]:
            parts=[]
            for stage in stages:
                row=next(r for r in rows if r['target']==tid and r['stage']==stage)
                label=escape(row['status'].replace('_',' '))
                filename,_,query=(row.get('report')or '').partition('?');report=Path(filename)if filename else None
                if report and report.is_file():label='<a href="'+escape(report.as_uri()+('?' + query if query else ''),quote=True)+'">'+label+'</a>'
                prefix=({'stage2':'Models, alignment and tree: ','stage3':'Context and final models: '}.get(stage,'') if len(stages)>1 else '')
                parts.append('<p>'+prefix+label+('<small>'+escape(row['detail'])+'</small>'if row['detail']else '')+'</p>')
            cells.append('<td>'+''.join(parts)+'</td>')
        body.append('<tr><th>'+escape(target['gene'])+'<small>'+escape(tid)+'</small></th>'+''.join(cells)+'</tr>')
    html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>BGCV · study</title><style>body{font:15px/1.5 system-ui;color:#233a3e;background:#f4f7f6;max-width:1200px;margin:40px auto;padding:20px}table{border-collapse:collapse;width:100%;background:white}th,td{text-align:left;padding:14px;border-bottom:1px solid #d9e3e0;vertical-align:top}small{display:block;color:#52656a;margin-top:5px}a{color:#125d64}code{background:#e4edeb;padding:2px 5px}.scroll{overflow:auto}</style>
<p>Batch Gene Conservation Visualizer (BGCV)</p><h1>__NAME__</h1><p>Stage 1: discover loci → Stage 2: review coding models, alignments, trees and synteny → Stage 3: evidence report and conservation scores.</p>
<p>Each review remains explicit. Opening this overview starts no calculations and approves no models. Historical attempts and exact decisions remain in the project ledger.</p>
<div class="scroll"><table><thead><tr><th>Gene / group</th><th>Stage 1 · candidate loci</th><th>Stage 2 · model and context review</th><th>Stage 3 · evidence and scoring</th></tr></thead><tbody>__ROWS__</tbody></table></div>
__SCORES__<p>Refresh with <code>bgcv project report --project /path/to/project.json</code>. Server checkpoints should be viewed on their owning host or through its existing viewer.</p></html>'''.replace('__NAME__',escape(project.data['name'])).replace('__ROWS__',''.join(body)).replace('__SCORES__',conservation_matrix(project,rows))
    path=project.root/'project-report.html'
    if path.exists() and not any(title in path.read_text() for title in ['<title>Gene Context study</title>', '<title>BGCV · study</title>']):
        raise ValueError('Refusing to replace an unrelated project-report.html')
    path.write_text(html);return dict(report=str(path),calculations_started=False)
