"""Prepare explicit locus and neighbor-evidence bounds without changing S.

Unknown sequence ends and missing self calibration are not measured absence.
No biological locus is approved here from a gene name or a high S.
"""
from collections import defaultdict
import copy
import math

from .experimental_synteny_soft import redundancy, geometry, hit_quality


def self_calibration_command(blastp, fasta, *, threads=2):
    """Use unmasked self-calibration uniformly, not only for missing diagonals.

    Homology detection retains its own search policy. Uniform settings for the
    entire self matrix keep diagonal and off-diagonal normalization consistent.
    """
    if type(threads) is not int or threads<1:
        raise ValueError('Positive thread count required')
    return [str(blastp),'-query',str(fasta),'-subject',str(fasta),'-evalue','1e-6',
            '-max_target_seqs','5000','-max_hsps','1','-seg','no','-comp_based_stats','2',
            '-num_threads',str(threads),'-outfmt',
            '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen']


def summarize_self_hits(records, required):
    """Keep exact diagonals separately from best-per-physical-gene hits.

    ``required`` maps query protein IDs to their already resolved physical gene.
    Input records use the same BLAST fields as prepared neighbor evidence.
    Never invent a diagonal if SEG/search reporting did not supply one.
    """
    best = defaultdict(dict)
    diagonal = {}
    for raw in records:
        q = raw['query']
        if q not in required:
            continue
        if raw['bitscore'] <= 0 or not math.isfinite(raw['bitscore']):
            continue
        row = dict(raw)
        gene = row['gene']
        key = (-row['bitscore'], row['evalue'], row['subject'])
        old = best[q].get(gene)
        if old is None or key < (-old['bitscore'], old['evalue'], old['subject']):
            best[q][gene] = row
        if row['subject'] == q:
            if gene != required[q]:
                raise ValueError('Exact self hit has inconsistent physical-gene membership')
            old = diagonal.get(q)
            if old is None or key < (-old['bitscore'], old['evalue'], old['subject']):
                diagonal[q] = row
    queries = {}
    for q in required:
        rows = list(best[q].values())
        if q in diagonal and not any(r['subject'] == q for r in rows):
            rows.append(diagonal[q])
        queries[q] = sorted(rows, key=lambda r: (r['gene'], r['subject']))
    return dict(queries=queries, exact_self=diagonal,
                missing_exact_self=sorted(set(required)-set(diagonal)))


def prepare_window(ref, target, forward, reverse, self_ref, self_target,
                   strict_pairs, *, complete=True, max_neighbors_per_side=10):
    """Bound the evidence of one observed genomic window.

    For a short/unknown extent, unknown slots share physical target IDs across
    reference genes. Each slot can therefore contribute only once in matching.
    Bounds condition on the fixed observed annotation, searches and reference.
    A new annotation or different sequence set is a new input, not a realization
    of these bounds. Known sequence ends can be declared complete upstream only
    with independent extent provenance; a short count alone proves neither end.
    """
    if type(complete) is not bool or type(max_neighbors_per_side) is not int or max_neighbors_per_side<1:
        raise ValueError('Explicit complete flag and positive neighbor limit required')
    if any(not r['rank'] for r in [*ref.values(),*target.values()]):
        raise ValueError('A neighbor cannot occupy the focal rank zero')
    sr = redundancy(ref, self_ref)  # a fixed calibrated reference is essential
    counts = {side: sum(r['rank']*side > 0 for r in target.values()) for side in (-1,1)}
    if any(n > max_neighbors_per_side for n in counts.values()):
        raise ValueError('Observed window exceeds the declared neighbor limit')
    try:
        tr = redundancy(target, self_target)
        calibrated = True
    except ValueError as error:
        tr = None
        calibrated = False
        calibration_reason = str(error)
    lower, upper = [], []
    for a, source in ref.items():
        query = forward.get(source['representative'])
        if query is None:
            raise ValueError('Required whole-proteome forward search missing')
        if not query['global_top2']:
            continue
        for f in query['local_hits']:
            b = f['gene']
            if b not in target:
                continue
            back = reverse.get(f['subject'])
            if back is None:
                raise ValueError('Required subject reverse search missing')
            if not back['global_top2']:
                continue
            choices = [r for r in back['local_hits']+back['global_top2'] if r['gene']==a]
            if not choices:
                continue
            r = min(choices,key=lambda r:(-r['bitscore'],r['evalue'],r['subject']))
            h = hit_quality(f,r,query['global_top2'][0]['bitscore'],back['global_top2'][0]['bitscore'])
            if not h:
                continue
            p = geometry(a,b,ref,target,sr['effective_positions'],
                         tr['effective_positions'] if tr else dict.fromkeys(target,0.),
                         strict_pairs,sr)
            q_lo = h*p['independent_context']
            # An unseen independent strict neighbor may strengthen a weak pair.
            q_hi = q_lo if complete else h
            if complete and calibrated:
                p_lo = p_hi = p['position']
            else:
                order_lo = order_hi = p['order'] if complete else None
                if not complete:
                    order_lo = 0.
                    order_hi = 1. if ref[a]['rank']*target[b]['rank']>0 else 0.
                d_lo,d_hi = (0.,1.)  # no invented self-normalized distance
                p_lo = (1+p['orientation']+order_lo+d_lo)/4
                p_hi = (1+p['orientation']+order_hi+d_hi)/4
            lower.append(dict(source_gene=a,target_gene=b,supported_quality=q_lo,placed_quality=q_lo*p_lo))
            upper.append(dict(source_gene=a,target_gene=b,supported_quality=q_hi,placed_quality=q_hi*p_hi))
    if not complete:
        if any(g.startswith('__unknown_neighbor_slot__') for g in target):
            raise ValueError('Observed gene collides with reserved unknown-slot namespace')
        for side,n in counts.items():
            for slot in range(max_neighbors_per_side-n):
                for a in ref:
                    upper.append(dict(source_gene=a,target_gene=f'__unknown_neighbor_slot__{side}_{slot}',
                                      supported_quality=1.,placed_quality=1.))
    return dict(available=True,lower=lower,upper=upper,reference_weights=sr['weights'],
                observed_counts=counts,complete_extent=complete,self_calibrated=calibrated,
                calibration_reason='' if calibrated else calibration_reason,
                assumptions='Fixed observed annotation; unknown extensions/geometry bounded without renormalization')


def verified_witnesses(catalogue):
    """Accept independent approved locus records, including reference-only loci.

    The evidence source is mandatory. Several verified records of one physical
    locus can collapse only if their bounds agree. Distinct accepted loci in a
    species remain ambiguous: do not pick by model score or by gene-name prefix.
    """
    by_species = defaultdict(dict)
    for row in catalogue:
        if row.get('locus_verified') is not True or row.get('locus_rejected') is True:
            continue
        proof = row.get('verification',{})
        h = proof.get('sha256','')
        if not proof.get('source') or len(h)!=64 or any(c not in '0123456789abcdef' for c in h):
            raise ValueError('Verified locus needs a source locator and SHA256')
        key = (row['assembly'],row['locus_id'])
        if not all(key) or not row['species']:
            raise ValueError('Physical locus and assembly required')
        bounds = row['bounds']
        old = by_species[row['species']].get(key)
        if old is not None and old != bounds:
            raise ValueError('Conflicting evidence for one physical locus')
        by_species[row['species']][key] = copy.deepcopy(bounds)
    result = {}
    for species, loci in by_species.items():
        if len(loci)!=1:
            raise ValueError('Several verified comparator loci; resolve locus identity before scoring: '+species)
        result[species] = next(iter(loci.values()))
    return result
