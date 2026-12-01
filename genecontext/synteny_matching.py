"""Joint one-use neighbor matching for the versioned synteny score.

S_i=25 max_{M_i,{M_j}} sum_a W_a l_ia(M_i)
       sum_{j!=species(i)} v_j q_ja(M_j)/(1-v_species(i)).
Each M uses physical source and target genes at most once. The reference
catalogue W, geometry, eligibility and species caps v are fixed inputs.
Only selected positive windows vote; controls replace the focal window only.
The species topology supplies caps, not evolutionary times or probabilities.
"""
import math
import time
import json
from collections import defaultdict
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array


def clean(records):
    out = {}
    for r in records:
        a, b = r['source_gene'], r['target_gene']
        l, q = float(r['placed_quality']), float(r['supported_quality'])
        if not (0 <= l <= 1 and 0 <= q <= 1):
            raise ValueError('Invalid edge quality')
        if q > 0:
            if (a, b) in out:
                if (out[a,b]['l'],out[a,b]['q'])==(l,q):continue
                raise ValueError('Conflicting metrics for the same physical pair')
            out[a, b] = dict(source_gene=a, target_gene=b, l=l, q=q)
    return [out[k] for k in sorted(out)]


def _joint_connected(focal, witnesses, weights, caps, focal_species, assignment,
                *, detail=False):
    """Exact MILP, checked using independent fixed-focal Hungarian replay.

    x focal assignments binary; y witness assignments continuous (the matching
    polytope is integral once x is fixed). z_ej <= x_e and <= Q_ja(y_j).
    All objective coefficients are nonnegative, so z=min(x,Q) at optimum.
    Maximizing this objective is monotone under fixed-cohort edge weakening.
    Unknown witness windows return NA rather than silently reallocating mass.
    """
    started = time.perf_counter()
    if not math.isclose(sum(weights.values()), 1, abs_tol=1e-10):
        raise ValueError('Complete fixed source weights required')
    if not math.isclose(sum(caps.values()), 1, abs_tol=1e-10):
        raise ValueError('Complete fixed species caps required')
    denominator = 1 - caps[focal_species]
    if denominator <= 0:
        return dict(S=None, reason='No independent comparison species')
    peers = {s: r for s, r in witnesses.items() if s != focal_species and caps.get(s, 0) > 0}
    if set(peers) != set(caps) - {focal_species} or any(r is None for r in peers.values()):
        return dict(S=None, reason='Unknown witness data retained; no renormalization')
    ff = [e for e in clean(focal) if e['l']>0]
    if not ff:
        return dict(S=0., pairs=[], anchor_details=[], seconds=time.perf_counter()-started,
                    dual_bound=0., gap=0., nodes=0, variables=0, constraints=0)
    peer_edges = {s: clean(r) for s, r in sorted(peers.items())}
    # Variable bookkeeping and sparse constraint assembly.
    cost, integer, rows, cols, data, upper = [], [], [], [], [], []
    def var(c=0., binary=False):
        k=len(cost); cost.append(c); integer.append(int(binary)); return k
    def constraint(coeff, limit):
        k=len(upper);upper.append(limit)
        for col, value in coeff.items():
            if value:
                rows.append(k);cols.append(col);data.append(value)
    x=[var(binary=True) for e in ff]
    def match_constraints(edges, indices):
        aa, bb = defaultdict(dict), defaultdict(dict)
        for e, k in zip(edges, indices):
            aa[e['source_gene']][k]=1.;bb[e['target_gene']][k]=1.
        for group in [aa,bb]:
            for coeff in group.values(): constraint(coeff,1.)
    match_constraints(ff,x)
    yy, by_source = {}, {}
    for s, edges in peer_edges.items():
        yy[s]=[var() for e in edges]; match_constraints(edges,yy[s])
        by_source[s]=defaultdict(dict)
        for e,k in zip(edges,yy[s]): by_source[s][e['source_gene']][k]=e['q']
    zz=defaultdict(list)
    for e,k in zip(ff,x):
        a=e['source_gene']
        for s in peer_edges:
            q=by_source[s].get(a)
            if not q: continue
            z=var(c=-25*weights[a]*e['l']*caps[s]/denominator)
            constraint({z:1.,k:-max(q.values())},0.)
            constraint({z:1.,**{j:-v for j,v in q.items()}},0.)
            zz[s,a].append(z)
    # Valid strengthening: the same source's witness support cannot be spent
    # multiple times across fractional focal edges in the LP relaxation.
    for (s,a),indices in zz.items():
        constraint({**{z:1. for z in indices},**{j:-v for j,v in by_source[s][a].items()}},0.)
    matrix=coo_array((np.asarray(data,float),(np.asarray(rows,np.int32),np.asarray(cols,np.int32))),
                     shape=(len(upper),len(cost))).tocsc()
    result=milp(np.asarray(cost),integrality=np.asarray(integer),bounds=Bounds(0.,1.),
                constraints=LinearConstraint(matrix,-np.inf,np.asarray(upper)),
                options=dict(mip_rel_gap=1e-10,time_limit=120.))
    if not result.success:
        raise RuntimeError('Joint optimum not certified: '+str(result.message))
    selected=[e for e,k in zip(ff,x) if result.x[k] > .5]
    assert len({e['source_gene'] for e in selected})==len(selected)==len({e['target_gene'] for e in selected})
    local={e['source_gene']:e['l'] for e in selected}
    broad={a:0. for a in weights}; used={}
    for s, edges in peer_edges.items():
        solved=assignment([(e['source_gene'],e['target_gene'],weights[e['source_gene']]*local.get(e['source_gene'],0)*e['q']) for e in edges],weights)
        lookup={(e['source_gene'],e['target_gene']):e for e in edges}
        used[s]=solved['pairs']
        for pair in solved['pairs']:
            e=lookup[pair['source_gene'],pair['target_gene']]
            broad[e['source_gene']]+=caps[s]/denominator*e['q']
    actual=25*math.fsum(weights[a]*l*broad[a] for a,l in local.items())
    if abs(actual+result.fun)>2e-6:
        raise AssertionError(('MILP/replay discrepancy',actual,result.fun))
    out=dict(S=actual,pairs=selected,seconds=time.perf_counter()-started,
             dual_bound=-float(result.mip_dual_bound),gap=float(result.mip_gap),
             nodes=int(result.mip_node_count),variables=len(cost),constraints=len(upper))
    if detail:
        out['anchor_details']=[dict(source_gene=a,weight=weights[a],local_quality=local.get(a,0.),
            breadth=broad[a],points=25*weights[a]*local.get(a,0.)*broad[a]) for a in weights]
        out['witness_assignments']=used
    return out


_CACHE={}
def joint_score(focal, witnesses, weights, caps, focal_species, assignment, *, detail=False):
    """Decompose exact objective over independent target-conflict components.

    This changes neither the formula nor its optimum. Singleton components have
    a closed form. Other components use the same certified MILP and replay.
    Cache uses exact input bytes, no approximate/rounded quality keys.
    """
    started=time.perf_counter()
    if not math.isclose(sum(weights.values()),1.,abs_tol=1e-10):raise ValueError('Fixed W required')
    if not math.isclose(sum(caps.values()),1.,abs_tol=1e-10):raise ValueError('Fixed caps required')
    peers={s:r for s,r in witnesses.items()if s!=focal_species and caps.get(s,0)>0}
    if set(peers)!=set(caps)-{focal_species}or any(r is None for r in peers.values()):
        return dict(S=None,reason='Unknown witness data; no renormalization')
    if 1-caps[focal_species]<=0:return dict(S=None,reason='No independent witness')
    ff=[e for e in clean(focal)if e['l']>0];ww={s:clean(r)for s,r in peers.items()}
    parent={a:a for a in weights}
    def find(a):
        while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
        return a
    def union(a,b):parent[find(a)]=find(b)
    for edges in [ff,*ww.values()]:
        targets=defaultdict(list)
        for e in edges:targets[e['target_gene']].append(e['source_gene'])
        for group in targets.values():
            for a in group[1:]:union(group[0],a)
    components=defaultdict(set)
    for a in weights:components[find(a)].add(a)
    total=0.;dual=0.;pairs=[];anchors=[];used=defaultdict(list);nodes=variables=constraints=0
    for comp in components.values():
        mass=sum(weights[a]for a in comp)
        fc=[e for e in ff if e['source_gene']in comp];wc={s:[e for e in edges if e['source_gene']in comp]for s,edges in ww.items()}
        def original(edges):return[dict(source_gene=e['source_gene'],target_gene=e['target_gene'],placed_quality=e['l'],supported_quality=e['q'])for e in edges]
        if len(comp)==1:
            a=next(iter(comp));e=max(fc,key=lambda e:e['l'])if fc else None;l=e['l']if e else 0.;broad=0.
            for s,edges in wc.items():
                p=max(edges,key=lambda e:e['q'])if edges else None
                if p is not None:
                    broad+=caps[s]/(1-caps[focal_species])*p['q']
                    if l>0:used[s].append(dict(source_gene=a,target_gene=p['target_gene'],weight=weights[a]*l*p['q']))
            val=25*weights[a]*l*broad;total+=val;dual+=val
            if e:pairs.append(e)
            anchors.append(dict(source_gene=a,weight=weights[a],local_quality=l,breadth=broad,points=val))
            continue
        cw={a:weights[a]/mass for a in sorted(comp)}
        key=json.dumps([fc,wc,cw,caps,focal_species],sort_keys=True,separators=(',',':'))
        if key not in _CACHE:
            if len(_CACHE)>=2048:_CACHE.pop(next(iter(_CACHE)))
            _CACHE[key]=_joint_connected(original(fc),{**{focal_species:[]},**{s:original(e)for s,e in wc.items()}},cw,caps,focal_species,assignment,detail=True)
        result=_CACHE[key]
        total+=mass*result['S'];dual+=mass*result['dual_bound'];pairs.extend(result['pairs'])
        nodes+=result['nodes'];variables+=result['variables'];constraints+=result['constraints']
        for r in result.get('anchor_details',[]):anchors.append({**r,'weight':r['weight']*mass,'points':r['points']*mass})
        # An empty component has no anchor_details in its zero shortcut.
        known={r['source_gene']for r in result.get('anchor_details',[])}
        for a in comp-known:anchors.append(dict(source_gene=a,weight=weights[a],local_quality=0.,breadth=0.,points=0.))
        for s,rr in result.get('witness_assignments',{}).items():used[s].extend({**r,'weight':r['weight']*mass}for r in rr)
    assert len({r['source_gene']for r in pairs})==len(pairs)==len({r['target_gene']for r in pairs})
    out=dict(S=total,pairs=pairs,dual_bound=dual,gap=max(0.,dual-total)/max(abs(total),1e-12),nodes=nodes,variables=variables,constraints=constraints,seconds=time.perf_counter()-started,components=len(components),largest_component=max(map(len,components.values())))
    if detail:out.update(anchor_details=anchors,witness_assignments=dict(used))
    return out
