"""Experimental continuous neighborhood evidence; not a calibrated orthology score.

A fixed reference window uses inverse similarity redundancy weights. No hard
family labels or coverage cutoff defines units/denominator. This adapts
self-normalized alignment-score and sequence-reweighting ideas, not a published
validated S formula. All choices are global, without gene/taxon-name rules.
"""
import math


def clip(x):return max(0.,min(1.,float(x)))


def redundancy(neighbors,self_queries,*,normalization='bilateral'):
    genes=sorted(neighbors)
    if not genes or normalization not in {'bilateral','min_self_sensitivity'}:raise ValueError('Invalid fixed reference/mode')
    ss={};hits={}
    for g in genes:
        q=neighbors[g]['representative']
        if q not in self_queries:raise ValueError('Self search missing for representative')
        rows=self_queries[q]
        exact=[h['bitscore']for h in rows if h['subject']==q]
        if not exact or max(exact)<=0:raise ValueError(f'Positive exact self score required: gene={g}, protein={q}')
        ss[g]=max(exact)
        hits[g]={}
        for h in rows:hits[g][h['gene']]=max(hits[g].get(h['gene'],0.),h['bitscore'])
    matrix={a:{}for a in genes}
    for a in genes:
        for b in genes:
            if a==b:r=1.
            elif neighbors[a]['rank']*neighbors[b]['rank']<0:r=0.
            elif normalization=='bilateral':r=min(hits[a].get(b,0)/ss[a],hits[b].get(a,0)/ss[b])
            else:r=min(hits[a].get(b,0),hits[b].get(a,0))/min(ss[a],ss[b])
            matrix[a][b]=clip(r)
    raw={a:1/(1+sum(matrix[a][b]**2 for b in genes if b!=a))for a in genes}
    total=sum(raw.values());weights={a:raw[a]/total for a in genes}
    positions={}
    for sign in[-1,1]:
        cumulative=0.
        for a in sorted((g for g in genes if neighbors[g]['rank']*sign>0),key=lambda g:abs(neighbors[g]['rank'])):
            positions[a]=sign*(cumulative+raw[a]/2);cumulative+=raw[a]
    return dict(similarity=matrix,raw_weights=raw,weights=weights,effective_count=total,effective_positions=positions,self_scores=ss)


def hit_quality(forward,reverse,best_forward,best_reverse,*,coverage_delta=0.,perturb_borderline_only=False):
    if max(forward['evalue'],reverse['evalue'])>1e-20:return 0.
    if min(best_forward,best_reverse)<=0:return 0.
    relative=min(forward['bitscore']/best_forward,reverse['bitscore']/best_reverse,1.)
    coverage=min(forward['coverage_query'],forward['coverage_subject'],reverse['coverage_query'],reverse['coverage_subject'])
    if not perturb_borderline_only or .5<=coverage<=.6:coverage=clip(coverage+coverage_delta)
    return clip(relative)*clip(coverage)


def geometry(a,b,ref_neighbors,target_neighbors,ref_positions,target_positions,strict_pairs,ref_redundancy):
    source,target=ref_neighbors[a],target_neighbors[b]
    checks=[]
    for c,d in sorted(strict_pairs):
        if c==a or d==b:continue
        independence=1-ref_redundancy['similarity'][a][c]**2
        weight=ref_redundancy['weights'][c]*independence
        if weight>0:checks.append((weight,int((source['rank']<ref_neighbors[c]['rank'])==(target['rank']<target_neighbors[d]['rank']))))
    same_side=source['rank']*target['rank']>0
    order=(sum(w*v for w,v in checks)/sum(w for w,_ in checks)if checks else 1.)if same_side else 0.
    orientation=int(source['relative_strand']==target['relative_strand'])
    distance=clip(1-abs(ref_positions[a]-target_positions[b])/20)
    positional=(1+order+orientation+distance)/4
    if(a,b)in strict_pairs:gate=1.
    else:gate=max((1-ref_redundancy['similarity'][a][c]**2 for c,d in strict_pairs if c!=a and d!=b),default=0.)
    return dict(presence=1,order=order,orientation=orientation,distance=distance,position=positional,independent_context=clip(gate))


def local_evidence(ref,target,forward,reverse,self_ref,self_target,strict_pairs,*,coverage_delta=0.,perturb_borderline_only=False,normalization='bilateral'):
    sr=redundancy(ref,self_ref,normalization=normalization);tr=redundancy(target,self_target,normalization=normalization)
    all_records=[];observed={a:0. for a in ref};placed={a:0. for a in ref};best={}
    for a,g in ref.items():
        query=forward.get(g['representative'])
        if query is None:raise ValueError('Representative search missing')
        if not query['global_top2']:continue
        bf=query['global_top2'][0]['bitscore']
        for f in query['local_hits']:
            b=f['gene']
            if b not in target:continue
            rquery=reverse.get(f['subject'])
            if rquery is None:raise ValueError('Required subject reverse search missing')
            if not rquery['global_top2']:continue
            choices=[h for h in rquery['local_hits']+rquery['global_top2']if h['gene']==a]
            if not choices:continue
            r=min(choices,key=lambda h:(-h['bitscore'],h['evalue'],h['subject']))
            h=hit_quality(f,r,bf,rquery['global_top2'][0]['bitscore'],coverage_delta=coverage_delta,perturb_borderline_only=perturb_borderline_only)
            if h<=0:continue
            p=geometry(a,b,ref,target,sr['effective_positions'],tr['effective_positions'],strict_pairs,sr)
            quality=h*p['independent_context'];value=quality*p['position']
            record=dict(source_gene=a,target_gene=b,quality=h,context_gate=p['independent_context'],supported_quality=quality,
                        placed_quality=value,**{k:v for k,v in p.items()if k!='independent_context'},forward=f,reverse=r,
                        strict=(a,b)in strict_pairs)
            all_records.append(record);observed[a]=max(observed[a],quality)
            if value>placed[a]or(value==placed[a]and a not in best):placed[a]=value;best[a]=record
    return dict(observed=observed,placed=placed,best=best,candidates=all_records,reference=sr,target=tr)


def soft_breadth(values,tree_branches):
    universe,edges=tree_branches
    if set(values)!=set(universe):raise ValueError('Provide the entire frozen species cohort; missing is explicit None')
    def endpoint(unknown):
        vv={s:unknown if v is None else clip(v)for s,v in values.items()}
        covered=sum(weight*min(max(vv[s]for s in side),max(vv[s]for s in universe-side))for side,weight in edges)
        return covered/sum(weight for _,weight in edges)
    lo,hi=endpoint(0.),endpoint(1.)
    return dict(lower=lo,upper=hi,complete=math.isclose(lo,hi,abs_tol=1e-12))


def total_score(weights,placed,widths,*,complete_window=True):
    if set(weights)!=set(placed)or set(weights)!=set(widths)or not math.isclose(sum(weights.values()),1.,abs_tol=1e-10):raise ValueError('Fixed complete weights required')
    if not complete_window:return dict(S=None,lower=0.,upper=25.,complete=False)
    lo=25*sum(weights[a]*placed[a]*widths[a]['lower']for a in weights)
    hi=25*sum(weights[a]*placed[a]*widths[a]['upper']for a in weights)
    done=math.isclose(lo,hi,abs_tol=1e-12)
    return dict(S=lo if done else None,lower=lo,upper=hi,complete=done)
