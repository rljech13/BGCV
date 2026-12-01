"""Unadopted common-neighbor breadth experiment.

Breadth belongs to a reference neighbor's entire observed distribution. It is
shared by every focal model; no focal-dependent species budgets are allocated.
Branch-count mode measures topology coverage, not elapsed evolutionary time.
"""
from collections import defaultdict
import math

from .experimental_synteny_v2 import pair_score


def branches(tree, *, mode='topological'):
    if mode not in {'topological', 'length'} or len(tree.tips) < 2:
        raise ValueError('Expected topology or length coverage and at least two species')
    universe = frozenset(tree.tips)
    found = defaultdict(float)

    def visit(node):
        for child in node.children:
            left, right = frozenset(child.tips), universe - child.tips
            split = min([tuple(sorted(left)), tuple(sorted(right))], key=lambda x: (len(x), x))
            if mode == 'length':
                length = child.length
                if length is None or not math.isfinite(length) or length < 0:
                    raise ValueError('Length coverage needs finite nonnegative lengths on all branches')
                found[split] += length
            else:
                # A degree-two root must not create two unrooted splits.
                found[split] = 1
            visit(child)

    visit(tree)
    rows = [(frozenset(split), weight) for split, weight in found.items() if weight > 0]
    if not sum(weight for _, weight in rows):
        raise ValueError('Zero total tree coverage')
    return universe, rows


def breadth(support, tree_branches):
    universe, rows = tree_branches
    support = frozenset(support)
    if not support <= universe:
        raise ValueError('Support species absent from frozen tree')
    total = sum(weight for _, weight in rows)
    covered = sum(weight for side, weight in rows if support & side and support & (universe - side))
    return covered / total


def breadth_interval(present, unknown, tree_branches):
    present, unknown = set(present), set(unknown)
    if present & unknown:
        raise ValueError('Species cannot be both present and unknown')
    lower = breadth(present, tree_branches)
    upper = breadth(present | unknown, tree_branches)
    return dict(lower=lower, upper=upper, complete=math.isclose(lower, upper, abs_tol=1e-12))


def position_agreement(matches, *, window_each_side=10):
    """Per-neighbor M/C/O/D contributions, averaging ties in best chains.

    The fractional order membership is a combinatorial fraction of optimal
    chains, not an orthology probability. Its sum equals the S2 C count.
    """
    expected = pair_score(matches, window_each_side=window_each_side)
    order = dict.fromkeys((m['source_gene'] for m in matches), 0.0)
    for sign in [-1, 1]:
        candidates = sorted([m for m in matches if m['source_rank'] * m['target_rank'] > 0
                             and (m['source_rank'] > 0) == (sign > 0)], key=lambda m: m['source_rank'])
        if not candidates:
            continue
        n = len(candidates)
        left, right, count_left, count_right = [1]*n, [1]*n, [1]*n, [1]*n
        for i in range(n):
            previous = [j for j in range(i) if candidates[j]['target_rank'] < candidates[i]['target_rank']]
            if previous:
                best = max(left[j] for j in previous)
                left[i] = best + 1
                count_left[i] = sum(count_left[j] for j in previous if left[j] == best)
        for i in range(n-1, -1, -1):
            following = [j for j in range(i+1, n) if candidates[j]['target_rank'] > candidates[i]['target_rank']]
            if following:
                best = max(right[j] for j in following)
                right[i] = best + 1
                count_right[i] = sum(count_right[j] for j in following if right[j] == best)
        size = max(left)
        paths = sum(count_left[i] for i in range(n) if left[i] == size)
        for i, match in enumerate(candidates):
            if left[i] + right[i] - 1 == size:
                order[match['source_gene']] = count_left[i] * count_right[i] / paths
    result = {}
    for match in matches:
        gene = match['source_gene']
        orientation = int(match['source_relative_strand'] == match['target_relative_strand'])
        distance = 1 - abs(match['source_rank'] - match['target_rank']) / (2 * window_each_side)
        result[gene] = dict(presence=1, order=order[gene], orientation=orientation, distance=distance,
                            agreement=(1 + order[gene] + orientation + distance) / 4)
    if not math.isclose(sum(order.values()), expected['C'], abs_tol=1e-12):
        raise ValueError('Order tie averaging changed the number of conserved neighbors')
    if not math.isclose(sum(r['agreement'] for r in result.values()) / (2*window_each_side), expected['Q'], abs_tol=1e-12):
        raise ValueError('Per-neighbor positions do not reproduce the pairwise score')
    return result


def score(anchors, agreement, widths, *, own_window_complete=True):
    anchors = list(anchors)
    if not anchors or len(set(anchors)) != len(anchors) or set(widths) != set(anchors):
        raise ValueError('Expected a fixed set of distinct reference units')
    if not set(agreement) <= set(anchors) or any(not 0 <= p <= 1 for p in agreement.values()):
        raise ValueError('Invalid positional agreement')
    if any(not 0 <= widths[a]['lower'] <= widths[a]['upper'] <= 1 for a in anchors):
        raise ValueError('Invalid breadth bounds')
    lower = 25/len(anchors) * sum(agreement.get(a, 0) * widths[a]['lower'] for a in anchors)
    upper = 25/len(anchors) * sum(agreement.get(a, 0) * widths[a]['upper'] for a in anchors)
    if not own_window_complete:
        return dict(S=None, lower=0.0, upper=25.0, complete=False, observed_evidence=lower)
    complete = math.isclose(lower, upper, abs_tol=1e-12)
    return dict(S=lower if complete else None, lower=lower, upper=upper, complete=complete,
                observed_evidence=lower)


def local_homolog_blocks(edges):
    """Candidate blocks from caller-qualified local protein-homology edges.

    Connected many-to-many components are collapsed only when their physical
    genes form contiguous runs on one flank in both loci. This does NOT assign
    orthologous copies or replace a strict independent locus-identity anchor.
    """
    graph = defaultdict(set)
    ranks = {}
    for edge in edges:
        a, b = ('source', edge['source_gene']), ('target', edge['target_gene'])
        graph[a].add(b); graph[b].add(a)
        for endpoint, rank in [(a, edge['source_rank']), (b, edge['target_rank'])]:
            if endpoint in ranks and ranks[endpoint] != rank:
                raise ValueError('One physical gene has inconsistent positions')
            if rank == 0:
                raise ValueError('The focal gene is not a neighbor')
            ranks[endpoint] = rank
    unseen = set(graph)
    result = []
    def contiguous(nodes):
        values = sorted(ranks[n] for n in nodes)
        return (bool(values) and values[0]*values[-1] > 0 and
                len(set(values)) == len(values) and values[-1]-values[0]+1 == len(values))
    while unseen:
        stack = [min(unseen)]; component = set()
        while stack:
            node = stack.pop()
            if node in component:
                continue
            component.add(node); unseen.discard(node)
            stack.extend(graph[node] - component)
        source = sorted(n for n in component if n[0] == 'source')
        target = sorted(n for n in component if n[0] == 'target')
        repeated = len(source) > 1 or len(target) > 1
        local = contiguous(source) and contiguous(target)
        result.append(dict(source_genes=[n[1] for n in source], target_genes=[n[1] for n in target],
            source_ranks=sorted(ranks[n] for n in source), target_ranks=sorted(ranks[n] for n in target),
            status=('candidate_local_homolog_block' if repeated and local else
                    'ambiguous_noncontiguous_component' if repeated else 'single_homolog_pair'),
            orthologous_copy_assignment=False))
    return result
