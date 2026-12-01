"""Exploratory local homolog-block scoring helpers; no production integration.

A block is a sequence-supported, contiguous, co-oriented homologous unit. It
can represent a tandem array or overlapping homologous gene annotations. It
does not assign orthologous copies or independently confirm the focal locus.
"""
from collections import defaultdict
from itertools import combinations


def qualifies(hit, coverage=.5):
    return (hit['identity'] >= .5 and min(hit['coverage_query'],hit['coverage_subject']) >= coverage
            and hit['evalue'] <= 1e-20)


def reciprocal_edges(first, second, forward, reverse, *, coverage=.5):
    """Qualifying gene-level edges from representatives in both directions."""
    edges=[]
    backward={g['gene']:{h['gene']:h for h in reverse.get(g['representative'],[]) if qualifies(h,coverage)}
              for g in second.values()}
    for a in first.values():
        for f in forward.get(a['representative'],[]):
            b=f['gene']
            r=backward.get(b,{}).get(a['gene'])
            if b not in second or not qualifies(f,coverage) or r is None: continue
            edges.append(dict(source_gene=a['gene'],target_gene=b,forward=f,reverse=r))
    return edges


def units_from_self(neighbors, self_hits, *, coverage=.5):
    """Collapse only full homology components that pass all local safeguards.

    Require a reciprocal clique, contiguous physical ranks on one flank, and
    common relative orientation. Reject chain-linked/fragmented components
    rather than selecting an arbitrary family subdivision.
    """
    graph={g:set() for g in neighbors}
    for edge in reciprocal_edges(neighbors,neighbors,self_hits,self_hits,coverage=coverage):
        a,b=edge['source_gene'],edge['target_gene']
        if a!=b: graph[a].add(b);graph[b].add(a)
    unseen=set(graph);groups=[];audit=[]
    while unseen:
        stack=[min(unseen)];component=set()
        while stack:
            a=stack.pop()
            if a in component: continue
            component.add(a);unseen.discard(a);stack.extend(graph[a]-component)
        ordered=sorted(component,key=lambda g:neighbors[g]['rank'])
        ranks=[neighbors[g]['rank']for g in ordered]
        checks=dict(reciprocal_clique=all(b in graph[a] for a,b in combinations(ordered,2)),
                    contiguous_one_flank=(ranks[0]*ranks[-1]>0 and ranks[-1]-ranks[0]+1==len(ranks)),
                    co_oriented=len({neighbors[g]['relative_strand']for g in ordered})==1)
        accepted=len(ordered)>1 and all(checks.values())
        if len(ordered)>1: audit.append(dict(genes=ordered,names=[neighbors[g]['name']for g in ordered],ranks=ranks,checks=checks,accepted=accepted))
        groups.extend([ordered]if accepted else[[g]for g in ordered])
    units=[]
    for sign in [-1,1]:
        side=sorted([g for g in groups if neighbors[g[0]]['rank']*sign>0],key=lambda gg:min(abs(neighbors[g]['rank'])for g in gg))
        for rank,genes in enumerate(side,1):
            genes=sorted(genes)
            unit_id='|'.join(genes)
            units.append(dict(id=unit_id,genes=genes,names=[neighbors[g]['name']for g in genes],rank=sign*rank,
                              relative_strand=neighbors[genes[0]]['relative_strand'],
                              physical_ranks=sorted(neighbors[g]['rank']for g in genes),block=len(genes)>1))
    return units,audit


def unit_correspondences(source_units, target_units, strict_matches, homolog_edges, *, rescue=False):
    """Strict evidence first; block rescue needs a separate strict anchor.

    Rescue is restricted to unique unit-to-unit reciprocal homology, covers all
    members of both units and involves multiple physical genes on at least one
    side. No isolated weak single/single homology is promoted to orthology.
    """
    sm={g:u['id']for u in source_units for g in u['genes']};tm={g:u['id']for u in target_units for g in u['genes']}
    su={u['id']:u for u in source_units};tu={u['id']:u for u in target_units}
    strict_by=defaultdict(set)
    strict_pairs=[]
    for match in strict_matches:
        a,b=sm[match['source_gene']],tm[match['target_gene']]
        strict_by[a].add(b);strict_pairs.append((a,b))
    mapping={a:next(iter(bs))for a,bs in strict_by.items()if len(bs)==1}
    target_counts=defaultdict(list)
    for a,b in mapping.items(): target_counts[b].append(a)
    mapping={a:b for a,b in mapping.items()if len(target_counts[b])==1}
    origins={a:'strict_gene_evidence'for a in mapping};audit=[]
    if rescue:
        grouped=defaultdict(set)
        for e in homolog_edges:
            a,b=e['source_gene'],e['target_gene'];grouped[sm[a],tm[b]].add((a,b))
        eligible=defaultdict(list)
        for (a,b),pairs in grouped.items():
            source,target=su[a],tu[b]
            many=len(source['genes'])>1 or len(target['genes'])>1
            if not many: continue
            checks=dict(all_source_members_covered={x for x,y in pairs}==set(source['genes']),
                        all_target_members_covered={y for x,y in pairs}==set(target['genes']),
                        independent_strict_anchor=any(x!=a and y!=b for x,y in strict_pairs))
            if all(checks.values()): eligible[a].append(b)
            audit.append(dict(source_unit=a,target_unit=b,checks=checks,eligible=all(checks.values()),
                              edges=len(pairs),source_copies=len(source['genes']),target_copies=len(target['genes'])))
        proposals={a:bs[0]for a,bs in eligible.items()if len(bs)==1}
        reverse_proposals=defaultdict(list)
        for a,b in proposals.items(): reverse_proposals[b].append(a)
        for a,b in proposals.items():
            if len(reverse_proposals[b])!=1: continue
            if a in mapping and mapping[a]!=b: continue
            if any(x!=a and y==b for x,y in mapping.items()): continue
            if a not in mapping: mapping[a]=b;origins[a]='reciprocal_local_homolog_block'
    matches=[]
    for a,b in sorted(mapping.items()):
        first,second=su[a],tu[b]
        matches.append(dict(source_gene=a,target_gene=b,source_rank=first['rank'],target_rank=second['rank'],
                            source_relative_strand=first['relative_strand'],target_relative_strand=second['relative_strand'],
                            origin=origins[a],source_physical_genes=first['genes'],target_physical_genes=second['genes']))
    return matches,audit


def refine_target_units(source_units,target_units,target_neighbors,strict_matches,homolog_edges):
    """Split a local clique when reference evidence distinguishes its members.

    A broad protein family can include separate adjacent reference units.
    Strict orthology assignments take precedence; otherwise a unique mutual
    homology signature is used. Ambiguous members cannot bridge units. No gene
    symbols or manually supplied family labels are consulted.
    """
    sm={g:u['id']for u in source_units for g in u['genes']}
    strict=defaultdict(set);homolog=defaultdict(set)
    for m in strict_matches:strict[m['target_gene']].add(sm[m['source_gene']])
    for e in homolog_edges:homolog[e['target_gene']].add(sm[e['source_gene']])
    groups=[];audit=[]
    for unit in target_units:
        if len(unit['genes'])==1:groups.append(unit['genes']);continue
        labels={}
        for g in unit['genes']:
            choices=strict[g]or homolog[g]
            labels[g]=next(iter(choices))if len(choices)==1 else None
        if not any(v is not None for v in labels.values()):
            groups.append(unit['genes']);continue
        ordered=sorted(unit['genes'],key=lambda g:target_neighbors[g]['rank'])
        runs=[];last=None
        for g in ordered:
            label=('reference',labels[g])if labels[g]is not None else('unresolved',g)
            if label!=last:runs.append([])
            runs[-1].append(g);last=label
        groups.extend(runs)
        if len(runs)>1:audit.append(dict(original_genes=unit['genes'],reference_signatures=labels,
                                         refined_groups=runs,reason='Distinct or unresolved reference-unit signatures; no family-name rule'))
    result=[]
    for sign in [-1,1]:
        side=sorted([g for g in groups if target_neighbors[g[0]]['rank']*sign>0],key=lambda gg:min(abs(target_neighbors[g]['rank'])for g in gg))
        for rank,genes in enumerate(side,1):
            genes=sorted(genes)
            result.append(dict(id='|'.join(genes),genes=genes,names=[target_neighbors[g]['name']for g in genes],rank=sign*rank,
                               relative_strand=target_neighbors[genes[0]]['relative_strand'],
                               physical_ranks=sorted(target_neighbors[g]['rank']for g in genes),block=len(genes)>1))
    return result,audit
