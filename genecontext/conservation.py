"""Four fixed-budget manuscript components; trees remain a separate review.

Inputs are exact, already verified models, alignments and measurements. This
module never chooses models, reruns a tree, or maximizes across references.
"""
import hashlib
import json
import math
from pathlib import Path

from .sequence import write_tsv
from .point_scoring import REFERENCE_IDENTITY_NOTE, REFERENCE_IDENTITY_SOURCE, point_total

METHOD = 'bgcv-basd-points-v3'
CANONICAL = frozenset('ACDEFGHIKLMNPQRSTVWY')


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':'),
                                    allow_nan=False).encode()).hexdigest()


def component(points=None, reason='', **measurements):
    if points is not None and (not math.isfinite(points) or not 0 <= points <= 25):
        raise ValueError('Conservation component outside 0–25')
    return dict(points=points, maximum=25, status='assessed' if points is not None else 'unavailable',
                reason=reason, measurements=measurements)


def fraction(value):
    if isinstance(value, bool):
        raise ValueError('A measured fraction cannot be boolean')
    value = float(value)
    if not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError('Measured fraction outside 0–1')
    return value


def blast_component(hits, reference):
    if reference is None:
        return component(reason='A fixed protein reference is missing or ambiguous; fix one supplied target reference in the input configuration')
    aliases = set(reference['aliases']) | {reference['id']}
    eligible = [h for h in hits if h.get('subject', h.get('reference_id')) in aliases]
    if not eligible:
        return component(reason='No retained BLASTP HSP to the fixed reference; absence of a retained HSP is not a measured zero')
    try:
        best = min(eligible, key=lambda h: (-float(h['bitscore']), float(h.get('evalue', 1)), digest(h)))
        bit, evalue = float(best['bitscore']), float(best.get('evalue', 1))
        if not all(math.isfinite(v) and v >= 0 for v in (bit, evalue)):
            raise ValueError('Invalid BLASTP statistics')
        identity = fraction(best['identity'])
        query = fraction(best.get('coverage_query', best.get('coverage_model')))
        subject = fraction(best.get('coverage_subject', best.get('coverage_reference')))
    except (KeyError, TypeError, ValueError):
        return component(reason='The highest-bit-score fixed-reference HSP lacks valid identity, coverage or score measurements')
    return component(25*identity*min(query, subject), reference_id=reference['id'],
                     identity=identity, coverage_model=query, coverage_reference=subject,
                     bitscore=bit, evalue=evalue, selected_hsp=best)


def alignment_component(mid, group, genome_id, rows, alignments, sequences):
    aligned = alignments.get(group, {})
    if mid not in aligned:
        return component(reason='Selected model is absent from the saved alignment')
    focal = aligned[mid]
    if focal.replace('-', '') != sequences[mid]:
        raise ValueError('Scoring alignment differs from the exact selected protein: '+mid)
    peers = [r['model_id'] for r in rows if r['group']==group
             and r['classification']=='primary_target' and r['genome_id']!=genome_id]
    if any(p not in aligned for p in peers):
        return component(reason='A primary model from the declared comparison cohort is absent from the saved alignment')
    if len(peers) < 2:
        return component(reason='At least two primary models from other assemblies are required', peers=peers)
    if any(len(aligned[p])!=len(focal) for p in peers):
        raise ValueError('Unequal saved alignment widths')
    if any(aligned[p].replace('-', '')!=sequences[p] for p in peers):
        raise ValueError('A scoring peer differs from its exact selected protein')
    threshold = max(2, math.ceil(len(peers)/2))
    shared = {i for i in range(len(focal)) if sum(aligned[p][i] in CANONICAL for p in peers)>=threshold}
    valid = {i for i,aa in enumerate(focal) if aa in CANONICAL}
    both = len(shared & valid)
    if not shared or not valid:
        return component(reason='No assessable shared alignment columns or canonical model residues',
                         peers=peers, shared_columns=len(shared), model_residues=len(valid))
    return component(25*min(both/len(shared), both/len(valid)), peers=peers,
                     peer_threshold=threshold, shared_columns=len(shared), model_residues=len(valid),
                     residues_in_shared_columns=both)


def structure_component(mid, reference, sequences, comparisons):
    if reference is None:
        return component(reason='A fixed protein reference is missing or ambiguous; fix one supplied target reference in the input configuration')
    if hashlib.sha256(sequences[mid].encode()).hexdigest()==reference['protein_sha256']:
        return component(25, reason=REFERENCE_IDENTITY_NOTE, reference_id=reference['id'],
                         source=REFERENCE_IDENTITY_SOURCE)
    aliases = set(reference['sequence_ids'])
    pairs = [p for p in comparisons if p.get('status')=='computed' and p.get('scope')=='full_chain'
             and not p.get('same_protein_sequence') and
             ((p['sequence_a']==mid and p['sequence_b'] in aliases) or
              (p['sequence_b']==mid and p['sequence_a'] in aliases))]
    if not pairs:
        return component(reason='No exact full-chain structural comparison to the fixed reference')
    # Alias order is deterministic; a larger TM-score does not select a reference.
    pair = min(pairs, key=lambda p:(p['sequence_a'], p['sequence_b'], p.get('output_file','')))
    side, ref = ('a','b') if pair['sequence_a']==mid else ('b','a')
    try:
        tm = [fraction(pair['tm_score_'+s]) for s in (side,ref)]
        coverage = [fraction(pair['coverage_full_'+s]) for s in (side,ref)]
    except (KeyError, TypeError, ValueError):
        return component(reason='Full-chain structural measurements are incomplete or invalid')
    return component(25*min(tm)*min(coverage), reference_id=reference['id'], source='usalign',
                     tm_model=tm[0], tm_reference=tm[1], coverage_model=coverage[0],
                     coverage_reference=coverage[1], output_file=pair.get('output_file',''))


def choose_references(references, sequences, groups, specified=None):
    specified = specified or {}
    if set(specified)-set(groups):
        raise ValueError('Scoring reference configuration contains an unknown comparison group')
    result = {}
    for group in groups:
        candidates = [r for r in references if r['group']==group and r.get('role','supplied_query') in {'target','supplied_query'}]
        for r in candidates:
            if r['id'] not in sequences:
                raise ValueError('Fixed reference sequence is missing: '+r['id'])
        original_candidates = list(candidates)
        declared=[r for r in candidates if r.get('role')=='target']
        if group not in specified and declared:
            candidates=declared
        if group in specified:
            candidates = [r for r in candidates if specified[group] in [r['id'],*r.get('aliases',[])]]
            if not candidates:
                raise ValueError('Fixed scoring reference does not identify a supplied target protein: '+group)
        hashes = {hashlib.sha256(sequences[r['id']].encode()).hexdigest() for r in candidates}
        if len(hashes)!=1:
            result[group] = None
            continue
        chosen_hash=next(iter(hashes))
        candidates=[r for r in original_candidates if hashlib.sha256(sequences[r['id']].encode()).hexdigest()==chosen_hash]
        first = min(candidates, key=lambda r:r['id'])
        result[group] = dict(id=first['id'], group=group, protein_sha256=next(iter(hashes)),
                             sequence_ids=sorted(r['id'] for r in candidates),
                             aliases=sorted({a for r in candidates for a in [r['id'],*r.get('aliases',[])]}),
                             selection='explicit_fixed_reference' if group in specified else 'declared_target_reference' if declared else 'unique_supplied_target_protein')
    return result


def attach_scores(root, rows, alignments, sequences, references, hits, comparisons, *, reference_file=None, sources=None):
    root = Path(root)
    specified = {}
    reference_file_sha = None
    if reference_file:
        raw = Path(reference_file).read_bytes()
        spec = json.loads(raw)
        if spec.get('schema')!='gcf_score_references_v1' or not isinstance(spec.get('references'),dict):
            raise ValueError('Expected gcf_score_references_v1 with a references mapping')
        specified = spec['references']
        reference_file_sha = hashlib.sha256(raw).hexdigest()
    groups = sorted({r['group'] for r in rows})
    primary = [(r['group'],r['genome_id']) for r in rows if r['classification']=='primary_target']
    if len(primary)!=len(set(primary)):
        raise ValueError('Scoring requires one primary model per group and assembly')
    refs = choose_references(references, sequences, groups, specified)
    source_code = {name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                   for name in ['conservation.py','point_scoring.py']}
    input_rows=[{k:v for k,v in r.items() if not k.startswith(('score_', 'scoring_reference', 'tree_'))} for r in rows]
    inputs = dict(method=METHOD, models=input_rows, alignments=alignments, sequences=sequences,
                  references=refs, hsps=hits, structural_comparisons=comparisons,
                  reference_file_sha256=reference_file_sha, sources=sources or {}, source_code_sha256=source_code)
    fingerprint = digest(inputs)
    flat = []
    profiles = {}
    for row in rows:
        mid, group = row['model_id'], row['group']
        b = blast_component(hits.get(mid, []), refs[group])
        a = alignment_component(mid, group, row['genome_id'], rows, alignments, sequences)
        d = structure_component(mid, refs[group], sequences, comparisons)
        s = row.get('synteny_score') or dict(S=None, status='unavailable_local_evidence', reason='S not assessed')
        if s['status'] == 'stale_inputs':
            raise ValueError('Stale synteny cannot be used for scoring')
        p = point_total(dict(blast=b['points'], alignment=a['points'], structure=d['points'], synteny=s['S']))
        p.update(method=METHOD, synteny_method=s.get('method'), fingerprint=fingerprint,
                 reference=refs[group], components=dict(blast=b, alignment=a, structure=d,
                 synteny=component(s['S'], s.get('reason') or ('S is unavailable' if s['S'] is None else ''))),
                 tree_included=False)
        row['tree_score']=None
        row['tree_score_included']=False
        p['label']='NA' if p['earned'] is None else f"{p['earned']:.1f}"+('*' if p['status']!='complete' else '')
        profiles[mid] = p
        row.update(score_profile=p, score_blast_25=b['points'], score_alignment_25=a['points'],
                   score_synteny_25=s['S'], score_structure_25=d['points'],
                   score_structure_source=d['measurements'].get('source'),
                   score_earned_100=p['earned'], score_assessed_max=p['assessed_max'],
                   score_status=p['status'], score_label=p['label'], score_fingerprint=fingerprint,
                   scoring_reference_id=refs[group]['id'] if refs[group] else None,
                   scoring_reference_sha256=refs[group]['protein_sha256'] if refs[group] else None)
        item={k:v for k,v in row.items() if not isinstance(v,(dict,list))}
        for name,c in p['components'].items():
            item[name+'_score_reason']=c['reason']
            item[name+'_score_status']=c['status']
        flat.append(item)
    output = dict(schema='gcf_conservation_scores_v1',method=METHOD,maximum=100,
                  component_maximum=25,tree_included=False,fingerprint=fingerprint,
                  source_code_sha256=source_code,sources=sources or {},references=refs,models=profiles,
                  reference_file_sha256=reference_file_sha,
                  interpretation='The total sums assessed components on the fixed 0–100 scale. The assessed maximum identifies missing evidence.')
    (root/'conservation_scores.json').write_text(json.dumps(output,indent=2)+'\n')
    write_tsv(root/'conservation_scores.tsv', flat, list(flat[0]) if flat else ['model_id'])
    return {k:v for k,v in output.items() if k!='models'} | dict(file='conservation_scores.json',table='conservation_scores.tsv')


def reference_records(members):
    result=[]
    for s in members:
        if not s.get('reference'):
            continue
        meta=s.get('metadata',{})
        aliases={s['id']}
        if s['id'].startswith('reference_'):aliases.add(s['id'][10:])
        if meta.get('query_id'):aliases.add(meta['query_id'])
        for entry in meta.get('aliases',[]):
            if isinstance(entry,dict):
                aliases.update(str(entry[k]) for k in ('query','protein','accession') if entry.get(k))
        result.append(dict(id=s['id'],group=s['group'],aliases=sorted(aliases),
                           role=meta.get('reference_role','supplied_query')))
    return result


def verify_scores(root, reference_file=None, *, standard_file=None, evidence_file=None):
    saved=Path(root)/'conservation_scores.json'
    if not saved.exists():
        raise ValueError('Saved report predates the manuscript conservation score; rebuild the report')
    data=json.loads(saved.read_text())
    for name,expected in data['source_code_sha256'].items():
        if hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()!=expected:
            raise ValueError('Conservation scoring implementation changed; rebuild the report')
    if standard_file:
        from .manual_conservation import read_standard
        configured = read_standard(json.loads(Path(standard_file).read_text()))
        if configured['fingerprint'] != data.get('standard_fingerprint'):
            raise ValueError('Scoring standard changed; rebuild the report')
    if evidence_file:
        from .conservation_score import fingerprint
        actual = fingerprint(json.loads(Path(evidence_file).read_text()))
        if actual != data.get('evidence_fingerprint'):
            raise ValueError('Saved scoring evidence changed; rebuild the report')
    current=hashlib.sha256(Path(reference_file).read_bytes()).hexdigest() if reference_file else None
    if current!=data.get('reference_file_sha256'):
        raise ValueError('Fixed scoring references changed; rebuild the report')
    return data
