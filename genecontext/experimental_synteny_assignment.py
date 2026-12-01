"""Experimental one-use physical-neighbor assignment; no production imports.

Score weights and phylogenetic breadth are supplied frozen by the caller.
This solves a maximum-weight partial bipartite assignment, not orthology.
Zero dummy columns permit unmatched reference genes. No gene/taxon tuning.
"""
import math


def maximum_assignment(edges, source_ids=()):
    """Exact rectangular Hungarian assignment using only the standard library.

    edges are (source physical gene,target physical gene,nonnegative weight).
    Duplicate physical pairs use max, never sum. Output contains positive edges.
    Sorted IDs and strict comparisons make ties deterministic; ID tie-breaking
    has no biological interpretation.
    """
    values = {}
    sources = set(source_ids)
    for a, b, value in edges:
        value = float(value)
        if not a or not b or not math.isfinite(value) or value < 0:
            raise ValueError('Expected named physical genes and finite nonnegative weights')
        sources.add(a)
        if value > 0:
            values[a, b] = max(value, values.get((a, b), 0.))
    sources = sorted(sources)
    targets = sorted({b for a, b in values})
    n = len(sources)
    if not values:
        return dict(objective=0., pairs=[])
    # n dummies, each worth0, ensure an incomplete graph is always feasible.
    m = len(targets) + n
    cost = [[-values.get((a, b), 0.) for b in targets] + [0.] * n for a in sources]
    u, v, p, way = [0.] * (n + 1), [0.] * (m + 1), [0] * (m + 1), [0] * (m + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        dist, used = [math.inf] * (m + 1), [False] * (m + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta, j1 = math.inf, 0
            for j in range(1, m + 1):
                if used[j]:
                    continue
                current = cost[i0 - 1][j - 1] - u[i0] - v[j]
                if current < dist[j]:
                    dist[j], way[j] = current, j0
                if dist[j] < delta:
                    delta, j1 = dist[j], j
            for j in range(m + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    dist[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    pairs = []
    for j in range(1, len(targets) + 1):
        if p[j]:
            a, b = sources[p[j] - 1], targets[j - 1]
            if values.get((a, b), 0.) > 0:
                pairs.append(dict(source_gene=a, target_gene=b, weight=values[a, b]))
    pairs.sort(key=lambda r: (r['source_gene'], r['target_gene']))
    return dict(objective=math.fsum(r['weight'] for r in pairs), pairs=pairs)


def score_one_use(candidates, weights, widths, *, available=True):
    """Optimize each bound with fixed W and B; never renormalize missing genes.

    F(B)=25*max_M sum_(a,b in M) W_a B_a placed_quality_ab.
    Lower/upper maxima bound F for uncertain breadth; endpoints can choose
    different pairings. They are score bounds, not unique biological mappings.
    """
    if set(weights) != set(widths) or not math.isclose(sum(weights.values()), 1., abs_tol=1e-10):
        raise ValueError('Fixed complete source weights and breadth required')
    if not available:
        return dict(S=None, lower=0., upper=25., available=False, lower_pairs=[], upper_pairs=[])
    records = {}
    for r in candidates:
        a, b = r['source_gene'], r['target_gene']
        quality = float(r['placed_quality'])
        if a not in weights or not math.isfinite(quality) or not 0 <= quality <= 1:
            raise ValueError('Invalid candidate or source gene')
        previous = records.get((a, b))
        if previous is None or quality > previous['placed_quality']:
            records[a, b] = r
    results = {}
    for bound in ['lower', 'upper']:
        edges = [(a, b, 25 * weights[a] * widths[a][bound] * r['placed_quality']) for (a, b), r in records.items()]
        result = maximum_assignment(edges, weights)
        used_sources, used_targets = set(), set()
        pairs = []
        for pair in result['pairs']:
            a, b = pair['source_gene'], pair['target_gene']
            assert a not in used_sources and b not in used_targets
            used_sources.add(a); used_targets.add(b)
            pairs.append(dict(pair, record=records[a, b]))
        results[bound] = dict(score=result['objective'], pairs=pairs)
    lo, hi = results['lower']['score'], results['upper']['score']
    assert lo <= hi + 1e-10
    return dict(S=lo if math.isclose(lo, hi, abs_tol=1e-12) else None, lower=lo, upper=hi, available=True,
                lower_pairs=results['lower']['pairs'], upper_pairs=results['upper']['pairs'])
