"""Experimental single allocation for neighborhood presence and position.

B is not an input to pair choice. The same physical one-to-one pairs supply
presence Q for phylogenetic breadth and position L for the final score. This
removes repeated local evidence, not biological family/copy ambiguity.
"""
import math
from .experimental_synteny_assignment import maximum_assignment


def allocate_neighbors(candidates, weights):
    """Maximize sum W_a*L_ab with no B; reuse the chosen Q_ab and L_ab.

    Q is supported_quality (h*g), L is placed_quality (h*g*P). The physical
    source and target gene may each occur at most once. An unallocated source
    has0allocated evidence, which is not a biological absence call.
    """
    if not weights or any(not math.isfinite(w) or w < 0 for w in weights.values()) or not math.isclose(sum(weights.values()), 1., abs_tol=1e-10):
        raise ValueError('Complete fixed source weights required')
    records = {}
    for r in candidates:
        a, b = r['source_gene'], r['target_gene']
        q, l = float(r['supported_quality']), float(r['placed_quality'])
        if a not in weights or not b or not math.isfinite(q) or not math.isfinite(l) or not 0 <= l <= q <= 1:
            raise ValueError('Expected physical candidates with 0<=L<=Q<=1')
        old = records.get((a, b))
        # A stronger Q breaks an exact per-pair L tie; physical-pair ties
        # across genes are handled deterministically by the assignment solver.
        if old is None or (l, q) > (old['placed_quality'], old['supported_quality']):
            records[a, b] = r
    result = maximum_assignment([(a, b, weights[a] * r['placed_quality']) for (a, b), r in records.items()], weights)
    observed, placed, best = dict.fromkeys(weights, 0.), dict.fromkeys(weights, 0.), {}
    for pair in result['pairs']:
        a, b = pair['source_gene'], pair['target_gene']
        r = records[a, b]
        observed[a], placed[a], best[a] = r['supported_quality'], r['placed_quality'], r
    assert len(best) == len({r['target_gene'] for r in best.values()})
    return dict(observed=observed, placed=placed, best=best, objective=result['objective'])
