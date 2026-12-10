"""Offline 3D presentation of exact structures; never rerun trees or folding."""
import hashlib
import json
from pathlib import Path
import shutil
import time

from .sequence import sha256
from .stage1 import new_output,dump,now
from .stage4_structure import ca_atoms


def vendor_files():
    folder=Path(__file__).with_name('vendor')
    return [folder/name for name in ['3Dmol-min.js','3Dmol-LICENSE.txt','3Dmol-min.js.LICENSE.txt','3Dmol-source.json']]


def label_for(data,sid):
    row=next((r for r in data['rows'] if r['model_id']==sid),None)
    if row:return row['species']+' · '+row['original_model'],'Selected model'
    for tree in data['trees']:
        for leaf in tree.get('leaves',[]):
            if sid in leaf['sequence_ids']:
                return leaf['labels'][leaf['sequence_ids'].index(sid)],'Query reference'
    return sid,'Reference'


def backbone_preview(path, atoms, confidence):
    """Project the saved C-alpha coordinates onto their widest coordinate plane."""
    points = [tuple(float(atom['line'][start:start+8]) for start in (30,38,46)) for atom in atoms]
    lower = [min(axis) for axis in zip(*points)]
    ranges = [max(axis)-low for axis,low in zip(zip(*points),lower)]
    x,y,depth = sorted(range(3),key=ranges.__getitem__,reverse=True)
    scale = min(320/max(ranges[x],1),200/max(ranges[y],1))
    projection = [(180+(p[x]-lower[x]-ranges[x]/2)*scale,120-(p[y]-lower[y]-ranges[y]/2)*scale) for p in points]

    def color(atom):
        if not confidence:
            return '#60868b'
        plddt = atom['confidence']
        return '#0053d6' if plddt>=90 else '#65cbf3' if plddt>=70 else '#ffdb13' if plddt>=50 else '#ff7d45'

    lines = []
    for i in sorted(range(1,len(points)),key=lambda i:(points[i][depth]+points[i-1][depth])/2):
        a,b = projection[i-1],projection[i]
        lines.append(f'<path d="M{a[0]:.2f},{a[1]:.2f} L{b[0]:.2f},{b[1]:.2f}" stroke="{color(atoms[i])}"/>')
    if len(points)==1:
        lines.append(f'<circle cx="180" cy="120" r="2" fill="{color(atoms[0])}"/>')
    path.write_text('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 360 240">'
                    '<title>Protein C-alpha backbone</title><g fill="none" stroke-width="2" stroke-linecap="round">'
                    +''.join(lines)+'</g></svg>',encoding='utf-8')


def write_viewer(root,data):
    root=Path(root); files=vendor_files()
    if not all(p.is_file() for p in files):raise ValueError('Missing pinned local 3Dmol bundle; install the viewer assets first')
    assets={path.name:path for path in files}
    vendor=json.loads(assets['3Dmol-source.json'].read_text())
    for name,path in assets.items():
        if name != '3Dmol-source.json' and sha256(path)!=vendor['sha256'].get(name):
            raise ValueError('3Dmol asset hash mismatch: '+name)
    (root/'vendor').mkdir(exist_ok=True)
    (root/'structures').mkdir(exist_ok=True)
    for path in files:shutil.copyfile(path,root/'vendor'/path.name)
    entries=[];by_hash={};aliases={}
    # Prefer native selected models as representatives over identical query aliases.
    selected={r['model_id'] for r in data['rows']}
    for sid,s in sorted(data['structures'].items(),key=lambda item:item[0] not in selected):
        key=s['protein_sha256'];label,kind=label_for(data,sid)
        path=root/(s.get('full_file') or s['file'])
        if sha256(path)!=s.get('full_file_sha256',s['file_sha256']):raise ValueError('Viewer coordinates changed: '+sid)
        atoms=ca_atoms(path)
        if hashlib.sha256(''.join(a['aa'] for a in atoms).encode()).hexdigest()!=key:raise ValueError('Viewer sequence differs: '+sid)
        entry=by_hash.get(key)
        if not entry:
            preview = Path('structures')/(key+'.backbone.svg')
            backbone_preview(root/preview,atoms,s.get('confidence_kind')=='pLDDT')
            entry=dict(id=sid,label=label,kind=kind,source=s['source'],accession=s.get('accession',''),
                file=str(path.relative_to(root)),pdb=path.read_text(),length=s['full_length'],
                coordinate_scope=s.get('coordinate_scope','CA_trace'),
                confidence=s.get('confidence_kind','not_available'),preview=preview.as_posix(),aliases=[])
            entries.append(entry);by_hash[key]=entry
        entry['aliases'].append(dict(id=sid,label=label,kind=kind))
        aliases[sid]=entry['id'];s['viewer_file']='structure_viewer.html';s['preview_file']=entry['preview']
    payload=dict(entries=entries,aliases=aliases,library=dict(name='3Dmol.js',version=vendor['version']),
        comparisons=data.get('structure_similarity',[]),
        defaults={r['model_id']:r['structure_match']['reference_id'] for r in data['rows'] if r.get('structure_match')},
        note='Exact-sequence structures. Display is not functional or orthology validation.')
    text=json.dumps(payload,ensure_ascii=True,separators=(',',':')).replace('<','\\u003c').replace('&','\\u0026')
    (root/'structure_viewer.html').write_text(Path(__file__).with_name('stage4_viewer.txt').read_text().replace('__VIEWER_DATA__',text))
    return dict(unique_structures=len(entries),selected_models=sum(sid in selected for sid in aliases),
        viewer_file='structure_viewer.html',library_version=vendor['version'],library_sha256=vendor['sha256']['3Dmol-min.js'])


def attach(args):
    started=time.perf_counter();source=Path(args.results).resolve();target=Path(args.out).resolve()
    if source==target or source in target.parents or target in source.parents:raise ValueError('Use a separate viewer presentation directory')
    seal=json.loads((source/'seal.json').read_text())
    for name,digest in seal.items():
        path=(source/name).resolve()
        if source not in path.parents or not path.is_file() or sha256(path)!=digest:raise ValueError('Stage 3 seal mismatch: '+name)
    old_manifest=json.loads((source/'manifest.json').read_text())
    if old_manifest.get('stage') not in ['stage4_prototype','stage4_viewer_presentation'] or old_manifest['status']!='completed':raise ValueError('Completed Stage 3 required')
    data=json.loads((source/'evidence.json').read_text())
    catalogue=json.loads(Path(args.structures).read_text()) if args.structures else None
    if catalogue and catalogue.get('schema')!='stage4_structures_v1':raise ValueError('Expected stage4_structures_v1')
    replacements={}
    for entry in catalogue['entries'] if catalogue else []:
        sid=entry['sequence_id']
        if sid not in data['structures'] or sid in replacements:raise ValueError('Unknown or duplicate viewer structure: '+sid)
        old=data['structures'][sid]
        path=(Path(args.structures).resolve().parent/entry['file']).resolve()
        if sha256(path)!=entry['file_sha256'] or entry['protein_sha256']!=old['protein_sha256']:raise ValueError('Full-atom structure checksum differs: '+sid)
        full_ca=ca_atoms(path,entry.get('chain','A'));saved_ca=ca_atoms(source/old['file'])
        def signature(atoms):return [(a['aa'],a['line'][30:54],a['confidence']) for a in atoms]
        if signature(full_ca)!=signature(saved_ca):raise ValueError('Full-atom CA coordinates differ from the measured structure: '+sid)
        replacements[sid]=(path,entry)
    root=new_output(target)
    for name in seal:
        dest=root/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source/name,dest)
    for sid,(path,entry) in replacements.items():
        s=data['structures'][sid];dest=root/'structures'/(sid+'.full.pdb')
        atoms=[line for line in path.read_text().splitlines() if line.startswith('ATOM  ') and line[21:22]==entry.get('chain','A') and line[16:17] in (' ','A')]
        dest.write_text('\n'.join(atoms)+'\nEND\n')
        s.update(full_file=str(dest.relative_to(root)),full_file_sha256=sha256(dest),
                 coordinate_scope='all_atom_chain' if len(atoms)>s['full_length'] else 'CA_trace')
    for r in data['rows']:
        r['structure']=data['structures'].get(r['model_id'])
    geometry=None
    if getattr(args,'usalign',None):
        from .stage4_similarity import build_similarity
        geometry=build_similarity(root,data,args.usalign)
    data['structure_viewer']=write_viewer(root,data)
    dump(root/'evidence.json',data)
    from .report_views import view_source_hashes, write_dossier_report
    write_dossier_report(root, data)
    shutil.copyfile(source/'manifest.json',root/'source.stage4.manifest.json')
    dump(root/'manifest.json',dict(stage='stage4_viewer_presentation',status='completed',created=now(),
        source_manifest_sha256=sha256(source/'manifest.json'),source_seal_sha256=sha256(source/'seal.json'),
        structures_catalogue_sha256=sha256(args.structures) if args.structures else None,
        source_code_sha256={**view_source_hashes(), **{n:sha256(Path(__file__).with_name(n)) for n in ['stage4_viewer.py','stage4_viewer.txt','stage4_report.txt','stage4_similarity.py']}},
        viewer=data['structure_viewer'],elapsed_seconds=time.perf_counter()-started,
        scientific_recalculation=bool(geometry),structural_geometry=geometry,tree_or_sequence_recalculation=False,inherited_structure_similarity=bool(data.get('structure_similarity') and not geometry),biological_approval_asserted=False,preview=data['preview']))
    dump(root/'seal.json',{str(p.relative_to(root)):sha256(p) for p in root.rglob('*') if p.is_file() and p.name!='seal.json'})
    print(json.dumps(dict(report=str(root/'report.html'),viewer=data['structure_viewer'],elapsed_seconds=time.perf_counter()-started)))
    return 0
