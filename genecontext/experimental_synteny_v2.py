"""Unadopted S2 experiment: positional evidence and flat sister-group caps.

No taxon/gene constants, network access, or production score imports. Callers
provide verified one-to-one physical-gene matches and a fixed rooted topology.
"""
from bisect import bisect_left
import math


def pair_score(matches, *, window_each_side=10, complete=True):
    """M/C/O/D score; a missing window does not become a measured zero.

    Match records contain source_gene, target_gene, source_rank, target_rank,
    source_relative_strand and target_relative_strand. Signed ranks and relative
    strands must already be normalized to the direction of the focal gene.
    """
    if not isinstance(window_each_side, int) or window_each_side < 1:
        raise ValueError('Invalid window size')
    source_ids, target_ids = set(), set()
    for match in matches:
        for key, seen in [('source_gene', source_ids), ('target_gene', target_ids)]:
            value = match[key]
            if not value or value in seen:
                raise ValueError('Matches must be one-to-one physical genes')
            seen.add(value)
        for key in ['source_rank', 'target_rank']:
            rank = match[key]
            if not isinstance(rank, int) or rank == 0 or abs(rank) > window_each_side:
                raise ValueError('Rank outside normalized flank window')
        for key in ['source_relative_strand', 'target_relative_strand']:
            if match[key] not in (-1, 1):
                raise ValueError('Relative strands must be -1 or +1')
    total = 2 * window_each_side
    ordered = sorted(matches, key=lambda m: m['source_rank'])
    C = 0
    for sign in [-1, 1]:
        tails = []
        for match in ordered:
            a, b = match['source_rank'], match['target_rank']
            if (a > 0) != (sign > 0) or a * b < 0:
                continue
            index = bisect_left(tails, b)
            if index == len(tails):
                tails.append(b)
            else:
                tails[index] = b
        C += len(tails)
    M = len(matches)
    O = sum(m['source_relative_strand'] == m['target_relative_strand'] for m in matches)
    D = sum(1 - abs(m['source_rank'] - m['target_rank']) / total for m in matches)
    if M > total:
        raise ValueError('More matches than physical neighbors')
    value = (M + C + O + D) / (4 * total)
    return dict(M=M, C=C, O=O, D=D, Q=value if complete else None,
                observed_Q_lower=value, complete=bool(complete), denominator=4 * total)


def sister_group_weights(tree, focal):
    """Equal budgets over off-path subtrees, then split within each subtree.

    All groups are derived before masking unavailable per-gene evidence. Unary
    nodes are ignored and polytomies retain their actual number of children.
    This is NOT recursive allocation of the whole tree from its root.
    """
    if focal not in tree.tips:
        raise ValueError('Focal species absent from project tree')
    path_groups = []
    node = tree
    while node.children:
        active = [child for child in node.children if focal in child.tips]
        if len(active) != 1:
            raise ValueError('Invalid focal path')
        path_groups.append([child for child in node.children if focal not in child.tips])
        node = active[0]
    groups = [child for level in reversed(path_groups) for child in sorted(level, key=lambda c: sorted(c.tips))]
    if not groups:
        raise ValueError('At least one other species required')
    weights, rows = {}, []

    def divide(node, budget):
        if not node.children:
            weights[node.label] = budget
            return
        for child in node.children:
            divide(child, budget / len(node.children))

    for index, group in enumerate(groups, 1):
        divide(group, 1 / len(groups))
        rows.append(dict(group=index, species=sorted(group.tips), cap=1 / len(groups)))
    if set(weights) != tree.tips - {focal} or not math.isclose(sum(weights.values()), 1):
        raise ValueError('Invalid species budget')
    return weights, rows


def aggregate_comparisons(weights, values):
    """Return complete S or an explicit partial interval without reweighting."""
    if any(not math.isfinite(w) or w <= 0 for w in weights.values()) or not math.isclose(sum(weights.values()), 1):
        raise ValueError('Expected a complete positive species budget')
    if not set(values) <= set(weights):
        raise ValueError('Comparison species absent from budget')
    observed = {s: value for s, value in values.items() if value is not None}
    if any(not math.isfinite(q) or not 0 <= q <= 1 for q in observed.values()):
        raise ValueError('Comparison outside [0,1]')
    mass = sum(weights[s] for s in observed)
    earned = 25 * sum(weights[s] * q for s, q in observed.items())
    complete = math.isclose(mass, 1, abs_tol=1e-12)
    return dict(S=earned if complete else None, earned=earned, assessed_maximum=25 * mass,
                assessed_mass=mass, complete=complete, interval_upper=min(25.0, earned + 25 * (1 - mass)),
                compared_species=len(observed), missing_species=sorted(set(weights) - set(observed)))
