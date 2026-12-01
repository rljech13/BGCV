"""Versioned, provenance-checked synteny scoring for any gene/species panel.

The input contains physical-neighbor evidence, not gene-name heuristics.
Missing evidence is bounded explicitly. A saved score is never authoritative
when the comparison frame, evidence or declared source files have changed.
"""
from __future__ import annotations
import hashlib
import json
import math
from pathlib import Path

METHOD='joint-neighbor-gsc-v1'
FRAME_SCHEMA='gcf_synteny_frame_v1'
EVIDENCE_SCHEMA='gcf_synteny_evidence_v1'
BOUNDED_SCHEMA='gcf_synteny_evidence_v2'
SCORE_SCHEMA='gcf_synteny_score_v1'


def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()


def file_sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb')as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


_CODE_FILES=['synteny_score.py','synteny_matching.py','phylogenetic_weights.py','experimental_synteny_assignment.py','synteny_inputs.py','experimental_synteny_soft.py']
_IMPORTED_CODE={name:file_sha(Path(__file__).parent/name)for name in _CODE_FILES}


def seal_frame(frame):
    """Seal a frame built independently of all per-gene evidence."""
    clean={k:v for k,v in frame.items()if k!='fingerprint'}
    if clean.get('schema')!=FRAME_SCHEMA or clean.get('method')!=METHOD:
        raise ValueError('Unsupported comparison frame')
    clean['fingerprint']=digest(clean)
    validate_frame(clean)
    return clean


def validate_frame(frame):
    if frame.get('schema')!=FRAME_SCHEMA or frame.get('method')!=METHOD:
        raise ValueError('Unsupported comparison frame')
    if frame.get('fingerprint')!=digest({k:v for k,v in frame.items()if k!='fingerprint'}):
        raise ValueError('Comparison frame checksum changed')
    caps=frame['species_weights'];taxa=frame['taxa']
    if len(caps)<2 or set(caps)!={t['id']for t in taxa} or len(taxa)!=len(caps):
        raise ValueError('Unique species IDs required in the fixed frame')
    taxids=[t.get('taxid')for t in taxa if t.get('taxid')is not None]
    if len(taxids)!=len(set(taxids)):raise ValueError('Duplicate TaxIDs must share one frame tip')
    if any(not isinstance(w,(float,int))or not math.isfinite(w)or w<=0 for w in caps.values())or not math.isclose(math.fsum(caps.values()),1.,abs_tol=1e-10):
        raise ValueError('Invalid fixed phylogenetic weights')
    if any(w>=1 for w in caps.values()):raise ValueError('No independent comparison mass')
    from .experimental_synteny import Node
    from .phylogenetic_weights import gsc_weights
    def decode(r):return Node(r['label'],tuple(decode(c)for c in r['children']),r['length'])
    expected=gsc_weights(decode(frame['tree']))
    if set(expected)!=set(caps)or any(not math.isclose(caps[s],expected[s],rel_tol=1e-9,abs_tol=1e-12)for s in caps):
        raise ValueError('Species weights do not match the pinned dated GSC tree')


def validate_edges(records,weights):
    if not isinstance(records,list):raise ValueError('Neighbor evidence must be an array')
    seen={}
    for e in records:
        a,b=e['source_gene'],e['target_gene']
        if a not in weights or not isinstance(b,str)or not b:raise ValueError('Unknown/empty physical gene ID')
        l,q=e['placed_quality'],e['supported_quality']
        if not all(isinstance(x,(int,float))and math.isfinite(x)for x in [l,q])or not 0<=l<=q<=1:
            raise ValueError('Require0 <= placed_quality <= supported_quality <=1')
        if (a,b)in seen and seen[a,b]!=(l,q):raise ValueError('Conflicting metrics for one physical pair')
        seen[a,b]=(l,q)


def evidence_bounds(records,weights):
    """Return validated edge bounds; None means an entirely unknown window."""
    if records is None:
        perfect=[dict(source_gene=a,target_gene=a,placed_quality=1.,supported_quality=1.)for a in weights]
        return [],perfect
    if isinstance(records,list):
        validate_edges(records,weights)
        return records,records
    if not isinstance(records,dict)or set(records)-{'lower','upper','provenance'} or not {'lower','upper'}<=set(records):
        raise ValueError('Bounded evidence needs lower and upper edge arrays')
    lo,hi=records['lower'],records['upper'];validate_edges(lo,weights);validate_edges(hi,weights)
    upper={(e['source_gene'],e['target_gene']):e for e in hi}
    for e in lo:
        u=upper.get((e['source_gene'],e['target_gene']))
        if u is None or u['placed_quality']<e['placed_quality'] or u['supported_quality']<e['supported_quality']:
            raise ValueError('Upper evidence must contain and dominate each observed lower edge')
    return lo,hi


def _q_signature(records):
    return sorted(set((r['source_gene'],r['target_gene'],r['supported_quality'])for r in records if r['supported_quality']>0))


def validate_packet(packet,frame):
    validate_frame(frame)
    if packet.get('schema')not in {EVIDENCE_SCHEMA,BOUNDED_SCHEMA}:raise ValueError('Unsupported synteny evidence schema')
    w=packet['reference']['weights']
    if not w or any(not isinstance(a,str)or not a for a in w):raise ValueError('Fixed reference catalogue is required')
    if any(not math.isfinite(x)or x<=0 for x in w.values())or not math.isclose(math.fsum(w.values()),1.,abs_tol=1e-10):
        raise ValueError('Positive fixed neighbor weights must sum to1')
    caps=frame['species_weights'];ids=[]
    if set(packet['witnesses'])-set(caps):raise ValueError('Witness outside frozen frame; create a new frame version')
    for records in packet['witnesses'].values():
        evidence_bounds(records,w)
    for model in packet['models']:
        ids.append(model['id'])
        if model['species']not in caps:raise ValueError('Model outside comparison frame')
        if type(model['available'])is not bool:raise ValueError('Explicit local availability required')
        if model['available']:
            evidence_bounds(dict(lower=model['candidates'],upper=model.get('upper_candidates',model['candidates'])),w)
    if len(ids)!=len(set(ids))or any(not i for i in ids):raise ValueError('Unique model IDs required')


def dependency_state(packet,data_root):
    failures=[];actual={};base=Path(data_root).resolve()
    for item in packet.get('dependencies',[]):
        logical=item['path'];p=(base/logical).resolve()
        if Path(logical).is_absolute()or not p.is_relative_to(base):raise ValueError('Dependencies must be relative to data root')
        value=file_sha(p)if p.is_file()else None
        actual[logical]=value
        if value!=item['sha256']:failures.append(logical)
    return dict(valid=not failures,failures=failures,observed_sha256=actual)


def implementation_id():
    here=Path(__file__).parent
    current={name:file_sha(here/name)for name in _CODE_FILES}
    if current!=_IMPORTED_CODE:raise RuntimeError('Scoring code changed during this process; restart before recomputing')
    return digest(_IMPORTED_CODE)


def input_identity(packet,frame):
    return dict(method=METHOD,implementation=implementation_id(),frame=frame['fingerprint'],evidence=digest(packet))


def is_current(saved,packet,frame,*,data_root='.'):
    """Used before displaying or reusing a saved score. Never trusts its label."""
    validate_packet(packet,frame)
    return (saved.get('schema')==SCORE_SCHEMA and saved.get('input_identity')==input_identity(packet,frame)
            and saved.get('fingerprint')==digest({k:v for k,v in saved.items()if k!='fingerprint'})
            and dependency_state(packet,data_root)['valid'])


def score_packet(packet,frame,*,data_root='.'):
    validate_packet(packet,frame)
    deps=dependency_state(packet,data_root)
    identity=input_identity(packet,frame)
    if not deps['valid']:
        return dict(schema=SCORE_SCHEMA,method=METHOD,status='stale_inputs',maximum=25,
                    input_identity=identity,dependencies=deps,models=[dict(id=m['id'],S=None,
                    lower=None,upper=None,status='stale_inputs')for m in packet['models']])
    try:
        from .synteny_matching import joint_score
    except ModuleNotFoundError as e:
        if e.name not in {'scipy','numpy'}:raise
        raise RuntimeError('Install the scoring extra: pip install "batch-gene-conservation-visualizer[synteny]"')from e
    from .experimental_synteny_assignment import maximum_assignment
    caps=frame['species_weights'];weights=packet['reference']['weights']
    witness={s:packet['witnesses'].get(s)for s in caps}
    bounds={s:evidence_bounds(rr,weights)for s,rr in witness.items()}
    lower={s:lo for s,(lo,hi)in bounds.items()}
    upper={s:hi for s,(lo,hi)in bounds.items()}
    out=[]
    for model in packet['models']:
        s=model['species'];missing=sorted(x for x in caps if x!=s and witness[x]is None)
        mass=math.fsum(caps[x]for x in caps if x!=s and witness[x]is not None)/(1-caps[s])
        partial=sorted(x for x in caps if x!=s and witness[x]is not None and _q_signature(lower[x])!=_q_signature(upper[x]))
        exact_mass=math.fsum(caps[x]for x in caps if x!=s and witness[x]is not None and x not in partial)/(1-caps[s])
        if not model['available']:
            out.append(dict(id=model['id'],S=None,lower=0.,upper=25.,maximum=25,status='unavailable_local_evidence',
                reason=model.get('unavailable_reason')or'Incomplete or unassessed reciprocal-neighbor evidence',
                missing_species=missing,assessed_comparison_mass=mass));continue
        focal_lo=model['candidates'];focal_hi=model.get('upper_candidates',focal_lo)
        local_partial=digest(focal_lo)!=digest(focal_hi)
        lo=joint_score(focal_lo,lower,weights,caps,s,maximum_assignment,detail=True)
        hi=joint_score(focal_hi,upper,weights,caps,s,maximum_assignment,detail=True)if missing or partial or local_partial else lo
        if not (0<=lo['S']<=hi['S']+1e-6 and hi['S']<=25+1e-6):raise ArithmeticError('Invalid score bounds')
        if max(lo['dual_bound']-lo['S'],hi['dual_bound']-hi['S'])>1e-5:
            raise ArithmeticError('Optimizer uncertainty is too large; no final score exported')
        lo_value=max(0.,min(25.,lo['S']));hi_value=max(lo_value,min(25.,hi['S']))
        # Floating point solver bounds, not a biological confidence interval.
        uncertainty=hi_value-lo_value;complete=uncertainty<=1e-8
        out.append(dict(id=model['id'],S=lo_value if complete else None,lower=lo_value,upper=hi_value,
            maximum=25,status='complete'if complete else 'partial_comparison',missing_species=missing,
            assessed_comparison_mass=mass,fully_assessed_comparison_mass=exact_mass,
            partial_species=partial,local_complete=not local_partial,
            uncertainty_sources=dict(local=local_partial,unknown_species=missing,partial_species=partial),
            lower_assignment=lo['pairs'],upper_assignment=hi['pairs'],
            anchor_details=lo['anchor_details'],numerical_upper_bound=hi['dual_bound'],
            meaning='Conserved genomic-context support in this fixed comparison frame; not orthology probability'))
    if identity['implementation']!=implementation_id():raise RuntimeError('Scoring implementation changed')
    result=dict(schema=SCORE_SCHEMA,method=METHOD,status='computed',maximum=25,input_identity=identity,
                reference=packet['reference'],dependencies=deps,models=out)
    result['freshness_scope']='declared_source_files_verified'if packet.get('dependencies')else 'self_contained_evidence_snapshot_only'
    result['fingerprint']=digest(result)
    return result


def run_score(args):
    packet=json.loads(Path(args.evidence).read_text());frame=json.loads(Path(args.frame).read_text())
    data_root=args.data_root or str(Path(args.evidence).resolve().parent)
    result=score_packet(packet,frame,data_root=data_root)
    Path(args.out).write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    if result['status']=='stale_inputs':raise ValueError('Source inputs changed; no numerical synteny score exported. Rebuild the neighbor evidence.')
    return result


def run_check(args):
    packet=json.loads(Path(args.evidence).read_text());frame=json.loads(Path(args.frame).read_text());saved=json.loads(Path(args.scores).read_text())
    current=is_current(saved,packet,frame,data_root=args.data_root or str(Path(args.evidence).resolve().parent))
    if not current:raise ValueError('Saved synteny score is stale: recompute before display/export')
    return dict(current=True,method=METHOD)


def run_pack(args):
    """Convert existing prepared-neighbor JSON/TSV exports without BLAST."""
    import csv
    traces_path=Path(args.traces).resolve();models_path=Path(args.models).resolve();weights_path=Path(args.weights).resolve()
    traces=json.loads(traces_path.read_text());all_weights=json.loads(weights_path.read_text())
    with models_path.open()as stream:
        rows=[r for r in csv.DictReader(stream,delimiter='\t')if r['panel']==args.panel]
    if not rows:raise ValueError('No models for requested panel')
    def flag(r,k):
        value=str(r[k]).casefold()
        if value not in {'true','false','1','0'}:raise ValueError('Explicit true/false required: '+k)
        return value in {'true','1'}
    refs=[r for r in rows if flag(r,'reference')]
    if len(refs)!=1:raise ValueError('Exactly one pinned neighborhood reference is required')
    w=all_weights[args.panel]['weights']
    ideal=[dict(source_gene=a,target_gene=a,placed_quality=1.,supported_quality=1.)for a in w]
    models=[];by_species={}
    for r in rows:
        mid=r['model_id'];raw=traces[mid]['raw'];bounded='lower'in raw and 'upper'in raw
        available=flag(r,'available')and (bounded or flag(r,'complete_window'))
        records=ideal if r is refs[0]else(raw['lower']if bounded else raw['candidates'])
        reason=''if available else('Incomplete genomic-neighbor window'if not flag(r,'complete_window')else r.get('unavailable_reason')or'Local reciprocal-neighbor evidence unavailable')
        model=dict(id=mid,species=r['species'],available=available,candidates=records,unavailable_reason=reason)
        if bounded and r is not refs[0]:model['upper_candidates']=raw['upper']
        models.append(model);by_species.setdefault(r['species'],[]).append((r,model))
    catalogue_path=Path(args.witnesses).resolve()if getattr(args,'witnesses',None)else None
    if catalogue_path:
        from .synteny_inputs import verified_witnesses
        witnesses=verified_witnesses(json.loads(catalogue_path.read_text()))
    else:
        witnesses={}
    for s,items in ([]if catalogue_path else by_species.items()):
        chosen=[m for r,m in items if r.get('primary','').casefold()in {'true','1'}]
        if not chosen and len(items)==1:chosen=[items[0][1]]
        if len(chosen)!=1:raise ValueError('One selected witness per species is required: '+s)
        m=chosen[0]
        witnesses[s]=(dict(lower=m['candidates'],upper=m['upper_candidates'])if 'upper_candidates'in m else m['candidates'])if m['available']else None
    root=Path(args.data_root).resolve()if args.data_root else traces_path.parent
    dependencies=[]
    for path in [traces_path,models_path,weights_path,*([catalogue_path]if catalogue_path else [])]:
        if not path.is_relative_to(root):raise ValueError('All prepared sources must be under --data-root')
        dependencies.append(dict(path=str(path.relative_to(root)),sha256=file_sha(path)))
    if catalogue_path:
        for row in json.loads(catalogue_path.read_text()):
            if row.get('locus_verified')is not True or row.get('locus_rejected')is True:continue
            proof=row['verification'];logical=proof['source'];source=(root/logical).resolve()
            if Path(logical).is_absolute()or not source.is_relative_to(root):raise ValueError('Locus proof must be relative to data root')
            if not source.is_file()or file_sha(source)!=proof['sha256']:raise ValueError('Comparator locus proof source changed or missing: '+logical)
            item=dict(path=str(source.relative_to(root)),sha256=proof['sha256'])
            if item not in dependencies:dependencies.append(item)
    packet=dict(schema=BOUNDED_SCHEMA if catalogue_path or any('upper_candidates'in m for m in models)else EVIDENCE_SCHEMA,panel=args.panel,reference=dict(id=refs[0]['model_id'],weights=w,
        evidence_method='fixed_soft_reciprocal_neighbor_evidence_v1'),witnesses=witnesses,models=models,
        dependencies=dependencies,source_scope='Prepared reciprocal-neighbor exports; upstream assembly changes require rebuilding that evidence')
    Path(args.out).write_text(json.dumps(packet,ensure_ascii=False,indent=2)+'\n')
    return dict(evidence=args.out,models=len(models),species=len(witnesses),reference=refs[0]['model_id'],data_root=str(root))


def main(argv=None):
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--evidence',required=True);parser.add_argument('--frame',required=True);parser.add_argument('--out',required=True);parser.add_argument('--data-root')
    args=parser.parse_args(argv);run_score(args)
if __name__=='__main__':main()
