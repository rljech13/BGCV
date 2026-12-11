"""One offline score-matrix renderer for studies, dossiers and saved results.

Display only: fixed budgets, no score fitting, averaging or best-copy selection.
Every supplied model occupies its own cell. Copy slots do not assert orthology.
"""
from collections import defaultdict
import csv
from html import escape
import io
import json
import math
from pathlib import Path
from urllib.parse import quote, urlsplit

ASSETS = Path(__file__).parent
AXES = {'B':'blast', 'A':'alignment', 'S':'synteny', 'D':'structure'}
PALETTE = ((250, 246, 250), (89, 31, 79))
TEXT = {
    'en':dict(title='BGCV · conservation heatmap', score='BGCV /100', copy='Copy', case='Separate',
              empty='No selected model', missing='Missing', model='Model', gene='Gene / copy',
              note='Fixed scale 0–100. NA is unassessed; — is no selected model, not gene absence. Copy slots are display positions, not orthology assignments.',
              choose='Colour by', total='BGCV total /100', details='Select a cell to open its model card.',
              svg='SVG', tsv='TSV', available='Assessed budget'),
    'ru':dict(title='BGCV · хитмап сохранности', score='BGCV /100', copy='Копия', case='Отдельная',
              empty='Нет выбранной модели', missing='Нет оценки', model='Модель', gene='Ген / копия',
              note='Фиксированная шкала 0–100. NA — нет оценки; — нет выбранной модели, а не отсутствие гена. Номера копий обозначают позиции отображения, не ортологию.',
              choose='Цвет', total='Сумма BGCV /100', details='Нажмите на ячейку, чтобы открыть карточку модели.',
              svg='SVG', tsv='TSV', available='Оценённый бюджет'),
}


def _number(value, maximum):
    if value is None or value == '':
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 <= value <= maximum:
        raise ValueError('Heatmap score outside its fixed budget')
    return float(value)


def colour(value, maximum=100):
    if maximum not in (25,100):raise ValueError('Heatmap budgets are 100 or 25')
    value = _number(value, maximum)
    if value is None:
        return '#e4e7e9'
    return '#'+''.join(f'{int(a+(b-a)*value/maximum+.5):02x}' for a,b in zip(*PALETTE))


def model_entry(row, *, row_id=None, row_label=None, column_id=None, column_label=None, href=None):
    """Adapt an ordinary Stage 3 row without choosing among its physical copies."""
    profile = row.get('score_profile') or {}
    parts = profile.get('components', {})
    components = {axis:_number(parts[key].get('points'),25) for axis,key in AXES.items() if key in parts}
    missing = [axis for axis in AXES if axis in components and components[axis] is None]
    reasons = {axis:parts[key].get('reason','') for axis,key in AXES.items() if axis in missing}
    return dict(row_id=str(row_id or row['group']), row_label=str(row_label or row.get('gene') or row['group']),
                column_id=str(column_id or row['genome_id']), column_label=str(column_label or row.get('species') or row['genome_id']),
                model_id=str(row['model_id']), model_label=str(row.get('original_model') or row['model_id']),
                role=row.get('classification','primary_target'), value=_number(profile.get('earned'),100),
                components=components, missing=missing, reasons=reasons,
                assessed_max=profile.get('assessed_max'), reference=profile.get('standard') or (profile.get('reference') or {}).get('id',''),
                reason=profile.get('reason',''), href=href if href is not None else '#model_'+quote(str(row['model_id']),safe=''))


def matrix(entries, *, rows=(), columns=(), title=None, lang='en'):
    """Normalize immutable input cells; preserve all assemblies, models and NA."""
    if lang not in TEXT:
        raise ValueError('Unsupported heatmap language')
    labels=TEXT[lang]; rr=dict(rows); cc=dict(columns); grouped=defaultdict(list); normalized=[]; seen=set()
    for entry in entries:
        e=dict(entry)
        for field in ['row_id','column_id','model_id']:
            if not isinstance(e.get(field),str) or not e[field]:
                raise ValueError('Named heatmap row, column and model IDs required')
        identity=e['row_id'],e['column_id'],e['model_id']
        if identity in seen:
            raise ValueError('Duplicate heatmap model in the same cell')
        seen.add(identity)
        e['value']=_number(e.get('value'),100)
        e['components']={a:_number(v,25) for a,v in e.get('components',{}).items() if a in AXES}
        e['missing']=[a for a in AXES if a in e.get('missing',[]) or a in e['components'] and e['components'][a] is None]
        e.setdefault('model_label',e['model_id']);e.setdefault('role','primary_target');e.setdefault('reasons',{})
        e.setdefault('href','');e.setdefault('reference','');e.setdefault('reason','');e.setdefault('assessed_max',None)
        if urlsplit(e['href']).scheme.lower() not in ('','http','https','file'):
            raise ValueError('Unsafe heatmap model link')
        # An adapter may have a legacy total with no component breakdown; never invent its missing axes.
        rr.setdefault(e['row_id'],e.get('row_label',e['row_id']));cc.setdefault(e['column_id'],e.get('column_label',e['column_id']))
        e['key']=str(len(normalized));normalized.append(e)
        grouped[e['row_id'],e['column_id'],e['role']!='primary_target'].append(e)
    for values in grouped.values():values.sort(key=lambda e:(e['model_label'],e['model_id']))
    display=[]
    for rid,label in rr.items():
        for separate in [False,True]:
            count=max((len(grouped[rid,cid,separate]) for cid in cc),default=0)
            if not separate:count=max(1,count)
            for slot in range(count):
                text=label
                if separate:text+=' · '+labels['case']+' '+str(slot+1)
                elif count>1:text+=' · '+labels['copy']+' '+str(slot+1)
                display.append(dict(id=rid, label=text, separate=separate, slot=slot,
                    cells=[grouped[rid,cid,separate][slot]['key'] if slot<len(grouped[rid,cid,separate]) else None for cid in cc]))
    return dict(schema='bgcv_score_heatmap_v1', title=title or labels['title'],lang=lang,labels=labels,
                maximum=100,palette=PALETTE,columns=[dict(id=k,label=v) for k,v in cc.items()],rows=display,entries=normalized)


def _tooltip(e, data):
    l=data['labels']; c=next(c['label'] for c in data['columns'] if c['id']==e['column_id'])
    parts=[c,e['model_label'],('NA' if e['value'] is None else f'{e["value"]:.1f}/100')]
    if e['reference']:parts.append(str(e['reference']))
    parts.extend(a+': '+('NA' if v is None else f'{v:.2f}/25') for a,v in e['components'].items())
    if e['missing']:parts.append(l['missing']+': '+','.join(e['missing']))
    if e['assessed_max'] is not None:parts.append(l['available']+': '+str(e['assessed_max'])+'/100')
    parts.extend(a+': '+str(v) for a,v in e['reasons'].items() if v)
    if e['reason']:parts.append(str(e['reason']))
    return ' · '.join(parts)


def css():return (ASSETS/'score_heatmap.css').read_text()
def javascript():return (ASSETS/'score_heatmap.js').read_text()


def render(data, *, element_id='bgcv-score-heatmap', svg_href=None, tsv_href=None):
    """Pre-render every cell: a standalone file is useful before JS executes."""
    l=data['labels']; by={e['key']:e for e in data['entries']}; E=lambda s:escape(str(s),quote=True)
    out=[f'<section id="{E(element_id)}" class="bgcv-heatmap" data-bgcv-heatmap><header><h2>{E(data["title"])}</h2><div class="bgcv-heatmap-tools"><label>{E(l["choose"])} <select data-heatmap-axis aria-label="{E(l["choose"])}"><option value="total">{E(l["total"])}</option>']
    out.extend(f'<option value="{a}">{a} /25</option>' for a in AXES)
    out.append('</select></label>')
    for href,label in [(svg_href,l['svg']),(tsv_href,l['tsv'])]:
        if href:out.append(f'<a href="{E(href)}" download>{E(label)}</a>')
    out.append(f'</div></header><p class="bgcv-heatmap-note">{E(l["note"])}</p><div class="bgcv-heatmap-legend"><b data-heatmap-budget>{E(l["score"])}</b>')
    for n in [0,25,50,75,100]:out.append(f'<span><i style="background:{colour(n)}"></i><span data-heatmap-tick="{n}">{n}</span></span>')
    out.append('<span><i class="is-na"></i>NA</span></div><div class="bgcv-heatmap-scroll" tabindex="0"><table class="bgcv-heatmap-table"><thead><tr><th scope="col">'+E(l['gene'])+'</th>')
    for c in data['columns']:out.append(f'<th scope="col" class="bgcv-heatmap-column" title="{E(c["id"])}"><span><i>{E(c["label"])}</i></span></th>')
    out.append('</tr></thead><tbody>')
    for row in data['rows']:
        attributes=' class="bgcv-heatmap-separate"' if row['separate'] else ''
        out.append(f'<tr{attributes}><th scope="row">{E(row["label"])}</th>')
        for key in row['cells']:
            if key is None:out.append(f'<td><span class="bgcv-score-empty" title="{E(l["empty"])}">—</span></td>');continue
            e=by[key];label='NA' if e['value'] is None else f'{e["value"]:.1f}';missing=','.join(e['missing']);title=_tooltip(e,data)
            out.append(f'<td><a class="bgcv-score-cell{(" is-na" if e["value"] is None else "")}" data-key="{key}" data-model-id="{E(e["model_id"])}" href="{E(e["href"] or "#")}" style="background-color:{colour(e["value"])};color:{"white" if e["value"] is not None and e["value"]>60 else "#302332"}" title="{E(title)}" aria-label="{E(title)}"><strong data-heatmap-value>{label}</strong><small data-heatmap-missing>{E("NA:"+missing if missing else "")}</small></a></td>')
        out.append('</tr>')
    payload=json.dumps(data,ensure_ascii=True,separators=(',',':')).replace('<',r'\u003c').replace('&',r'\u0026')
    out.append(f'</tbody></table></div><p class="bgcv-heatmap-note">{E(l["details"])}</p><script type="application/json" class="bgcv-heatmap-data">{payload}</script></section>')
    return ''.join(out)


def svg(data, *, axis='total'):
    if axis not in ['total',*AXES]:raise ValueError('Unknown heatmap axis')
    maximum=100 if axis=='total' else 25; by={e['key']:e for e in data['entries']};left=210;top=210;cw=62;rh=53;width=left+cw*len(data['columns'])+180;height=top+rh*len(data['rows'])+95
    out=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img" aria-label="{escape(data["title"],quote=True)}"><defs><pattern id="na" patternUnits="userSpaceOnUse" width="6" height="6"><rect width="6" height="6" fill="#e4e7e9"/><path d="M-1,1 l2,-2 M0,6 l6,-6 M5,7 l2,-2" stroke="#c9ced1" stroke-width="1"/></pattern></defs><rect width="100%" height="100%" fill="white"/><g font-family="DejaVu Sans,Arial,sans-serif" fill="#253742"><text x="20" y="30" font-size="22" font-weight="bold">{escape(data["title"])}</text><text x="20" y="54" font-size="13">{escape(data["labels"]["score"] if axis=="total" else axis+" /25")}</text>']
    for j,c in enumerate(data['columns']):
        x=left+j*cw+18;out.append(f'<text x="{x}" y="{top-12}" transform="rotate(-55 {x} {top-12})" font-size="12" font-style="italic">{escape(c["label"])}</text>')
    for i,row in enumerate(data['rows']):
        y=top+i*rh;out.append(f'<text x="20" y="{y+28}" font-size="13" font-weight="600">{escape(row["label"])}</text>')
        for j,key in enumerate(row['cells']):
            x=left+j*cw;e=by.get(key);v=(e['value'] if axis=='total' else e['components'].get(axis)) if e else None
            fill=colour(v,maximum) if e and v is not None else 'url(#na)' if e else '#f6f7f7';label='—' if not e else 'NA' if v is None else f'{v:.1f}';ink='white' if v is not None and v/maximum>.6 else '#302332'
            attributes=' data-model-id="'+escape(e['model_id'],quote=True)+'"' if e else ''
            out.append(f'<g{attributes}><rect x="{x}" y="{y}" width="{cw-1}" height="{rh-1}" rx="2" fill="{fill}"/><text x="{x+cw/2}" y="{y+25}" text-anchor="middle" font-size="14" font-weight="600" fill="{ink}">{label}</text>')
            if e:
                missing=','.join(e['missing']) if axis=='total' else axis if v is None else ''
                if missing:out.append(f'<text x="{x+cw/2}" y="{y+42}" text-anchor="middle" font-size="9" fill="{ink}">NA:{missing}</text>')
                out.append('<title>'+escape(_tooltip(e,data))+'</title>')
            out.append('</g>')
    y=top+rh*len(data['rows'])+23
    out.append(f'<text x="20" y="{y}" font-size="12">{escape(data["labels"]["score"] if axis=="total" else axis+" /25")}</text>')
    for k in range(100):out.append(f'<rect x="{left+k*3}" y="{y-12}" width="3" height="14" fill="{colour(k*maximum/99,maximum)}"/>')
    for n in [0,25,50,75,100]:out.append(f'<text x="{left+n*3}" y="{y+20}" text-anchor="middle" font-size="11">{n*maximum/100:g}</text>')
    # Keep the full semantic note in SVG metadata; visible lines stay compact.
    out.append(f'<text x="{left+330}" y="{y}" font-size="12">NA · {escape(data["labels"]["missing"])}; — · {escape(data["labels"]["empty"])}</text><desc>{escape(data["labels"]["note"])}</desc></g></svg>')
    return ''.join(out)


def tsv(data):
    f=io.StringIO(newline='');fields=['row_id','column_id','model_id','model_label','role','value','maximum','B','A','S','D','missing','reference','href'];w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
    for e in data['entries']:w.writerow({**{k:e.get(k,'') for k in fields if k not in AXES},'maximum':100,'missing':','.join(e['missing']),**{a:e['components'].get(a) for a in AXES}})
    return f.getvalue()


def run(args):
    """Export existing score evidence; never start scientific calculations."""
    from .sequence import sha256
    from .stage1 import new_output, dump
    source=Path(args.input).resolve();payload=json.loads(source.read_text())
    if payload.get('schema') in ('bgcv_score_heatmap_input_v1','bgcv_score_heatmap_v1'):
        exported=payload['schema']=='bgcv_score_heatmap_v1'
        rows=() if exported else payload.get('rows',())
        columns=[(c['id'],c['label']) for c in payload['columns']] if exported else payload.get('columns',())
        data=matrix(payload['entries'],rows=rows,columns=columns,title=payload.get('title'),lang=args.lang)
    elif isinstance(payload.get('rows'),list):
        report=source.parent/'report.html'
        data=matrix([model_entry(r,href=report.as_uri()+'#model_'+quote(str(r['model_id']),safe='') if report.is_file() else None) for r in payload['rows'] if r.get('classification') in ('primary_target','special_case')],lang=args.lang)
    else:raise ValueError('Expected Stage 3 evidence rows or bgcv_score_heatmap_input_v1')
    root=new_output(args.out)
    (root/'heatmap.svg').write_text(svg(data),encoding='utf-8');(root/'heatmap.tsv').write_text(tsv(data),encoding='utf-8');dump(root/'heatmap.json',data)
    page=render(data,svg_href='heatmap.svg',tsv_href='heatmap.tsv')
    (root/'index.html').write_text('<!doctype html><html lang="'+args.lang+'"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>BGCV · heatmap</title><style>body{font:14px/1.5 system-ui;background:#f3f5f5;margin:20px}'+css()+'</style>'+page+'<script>'+javascript()+'</script></html>',encoding='utf-8')
    dump(root/'manifest.json',dict(schema='bgcv_score_heatmap_export_v1',input_sha256=sha256(source),models=len(data['entries']),display_maximum=100,calculations_started=False,source_sha256={n:sha256(ASSETS/n) for n in ['score_heatmap.py','score_heatmap.css','score_heatmap.js']}))
    dump(root/'seal.json',{p.name:sha256(p) for p in root.iterdir() if p.is_file() and p.name!='seal.json'})
    print(json.dumps(dict(report=str(root/'index.html'),models=len(data['entries']),calculations_started=False)))
    return 0
