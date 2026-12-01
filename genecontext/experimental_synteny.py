"""Experimental species-tree weights and consensus of synteny anchors.

This module does not replace the report scorer. It has no species/gene names,
taxonomic ranks, network access or gene-specific thresholds. Inputs are already
validated reciprocal-neighbor evidence, plus one independently rooted tree.
"""
from dataclasses import dataclass
import math
import re


@dataclass(frozen=True)
class Node:
    label: str = ''
    children: tuple = ()
    length: float | None = None

    @property
    def tips(self):
        return frozenset().union(*(c.tips for c in self.children)) if self.children else frozenset([self.label])


def parse_species_tree(text, *, rooted):
    """Read one Newick; require an explicit declaration of root provenance.

    Rootedness cannot be inferred from Newick punctuation. Unary nodes are
    suppressed and zero-length internal edges collapsed. Positive lengths are
    retained but not used by topology-only balancing. Tip labels are exact IDs:
    underscores are not silently converted to spaces.
    """
    if rooted is not True:
        raise ValueError('Species-tree rooting must be explicitly confirmed')
    if len(text) > 4 * 1024 * 1024:
        raise ValueError('Species tree exceeds 4 MiB')
    pattern = r"'(?:[^']|'')*'|\[[^\]]*\]|[(),:;]|[^\s(),:;\[\]']+"
    tokens = []
    end = 0
    for match in re.finditer(pattern, text):
        if text[end:match.start()].strip():
            raise ValueError('Invalid species Newick token')
        tokens.append(match.group())
        end = match.end()
    if text[end:].strip():
        raise ValueError('Invalid species Newick token')
    tokens = [t for t in tokens if not t.startswith('[')]
    pos = 0
    seen = set()

    def take():
        nonlocal pos
        if pos == len(tokens):
            raise ValueError('Truncated species Newick')
        result = tokens[pos]
        pos += 1
        return result

    def branch(depth=0):
        if depth > 500:
            raise ValueError('Species-tree depth exceeds 500')
        children = []
        if pos < len(tokens) and tokens[pos] == '(':
            take()
            children.append(branch(depth + 1))
            while pos < len(tokens) and tokens[pos] == ',':
                take()
                children.append(branch(depth + 1))
            if take() != ')':
                raise ValueError('Malformed species Newick branching')
        label = ''
        if pos < len(tokens) and tokens[pos] not in {':', ',', ')', ';'}:
            label = take()
            if label.startswith("'"):
                label = label[1:-1].replace("''", "'")
        length = None
        if pos < len(tokens) and tokens[pos] == ':':
            take()
            try:
                length = float(take())
            except ValueError as exc:
                raise ValueError('Invalid species-tree branch length') from exc
            if not math.isfinite(length) or length < 0:
                raise ValueError('Invalid species-tree branch length')
        if not children:
            if not label or label in seen:
                raise ValueError('Species-tree tips must have unique nonempty IDs')
            seen.add(label)
            return Node(label, (), length)
        expanded = []
        for child in children:
            expanded.extend(child.children if child.children and child.length == 0 else [child])
        if len(expanded) == 1:
            child = expanded[0]
            merged = child.length + length if child.length is not None and length is not None else None
            return Node(child.label, child.children, merged)
        return Node(label, tuple(expanded), length)

    tree = branch()
    if take() != ';' or pos != len(tokens):
        raise ValueError('Expected exactly one semicolon-terminated species tree')
    return tree


def to_newick(node):
    def quoted(value):
        return "'" + value.replace("'", "''") + "'" if value else ''
    def emit(n):
        return ('(' + ','.join(emit(c) for c in n.children) + ')' if n.children else '') + quoted(n.label)
    return emit(node) + ';'


def relabel(node, mapping):
    if not node.tips <= mapping.keys():
        raise ValueError('No species mapping for some tree tips')
    mapped = [mapping[s] for s in node.tips]
    if any(not s for s in mapped) or len(set(mapped)) != len(mapped):
        raise ValueError('Species mapping must have unique nonempty target IDs')
    def visit(n):
        return (Node(n.label, tuple(visit(c) for c in n.children), n.length)
                if n.children else Node(mapping[n.label], (), n.length))
    return visit(node)


def clade(tree, focus):
    focus = set(focus)
    if not focus or not focus <= tree.tips:
        raise ValueError('Focus IDs must be present in the species tree')
    current = tree
    while current.children:
        child = next((c for c in current.children if focus <= c.tips), None)
        if child is None:
            break
        current = child
    if current.tips != focus:
        raise ValueError('Focus IDs must describe a complete clade in the project tree')
    return current


def topology_weights(tree, subset=None):
    """Recursively divide each node's mass equally over represented children.

    This is explicit hierarchical averaging, not GSC or branch-length-based ED.
    A polytomy shares mass equally without inventing a binary resolution.
    The fixed project tree, not a per-gene pruned tree, determines base weights.
    """
    subset = tree.tips if subset is None else frozenset(subset)
    if not subset or not subset <= tree.tips:
        raise ValueError('Weighted taxa must be nonempty and in the species tree')
    result = {}
    def visit(node, mass):
        if not node.children:
            result[node.label] = mass
            return
        children = [c for c in node.children if c.tips & subset]
        for child in children:
            visit(child, mass / len(children))
    visit(tree, 1.0)
    return result


def comparison_weights(tree, focus, observed, *, mode, focus_share=0.5):
    """Return weights plus represented mass; missing required blocks give NA.

    Focus is project-level, identical for all genes. Neither the reference
    species nor the focal model can redefine it. Observed excludes unavailable
    neighborhoods; callers may remove the focal species for leave-one-out.
    """
    focus = frozenset(focus)
    clade(tree, focus)
    observed = frozenset(observed)
    if not observed <= tree.tips:
        raise ValueError('Observed species missing from tree')
    if not 0 <= focus_share <= 1:
        raise ValueError('Focus share must be between zero and one')
    if mode == 'pooled':
        return ({s: 1 / len(observed) for s in observed} if observed else None), {}
    if mode not in {'uniform', 'tree'}:
        raise ValueError('Unknown balancing method')
    weights, coverage = {}, {}
    for name, ids, share in [('focus', focus, focus_share), ('external', tree.tips - focus, 1 - focus_share)]:
        if share == 0:
            continue
        if not ids:
            raise ValueError('Positive block weight requires species in that block')
        base = topology_weights(tree, ids) if mode == 'tree' else {s: 1 / len(ids) for s in ids}
        represented = sum(w for s, w in base.items() if s in observed)
        coverage[name] = represented
        if represented == 0:
            return None, coverage
        weights.update({s: share * w / represented for s, w in base.items() if s in observed})
    return weights, coverage


def recursive_caps(tree, observed, *, excluded=()):
    """Freeze sibling-lineage caps before considering unavailable evidence.

    The caller supplies the analysis scope as a rooted subtree. Structural
    exclusions (the focal species and comparison reference) are applied once
    before allocating budgets; unavailable per-gene/scenario observations are
    subsequently masked without reallocating any of their mass.
    """
    observed, excluded = frozenset(observed), frozenset(excluded)
    if not observed <= tree.tips or not excluded <= tree.tips:
        raise ValueError('Cap observations/exclusions must belong to the scope tree')
    eligible = tree.tips - excluded
    base = topology_weights(tree, eligible) if eligible else {}
    weights = {s: w for s, w in base.items() if s in observed}
    return weights, dict(assessed_mass=sum(weights.values()), base_caps=base,
                         excluded_species=sorted(excluded),
                         missing_species=sorted(eligible - observed),
                         eligible_species=len(eligible), assessed_species=len(weights))


def capped_anchor_consensus(presence, context, reference_context, caps, *, denominator,
                            method, full_context, reference_full_context=None, distances=None):
    """Same anchor comparison with unspent missing-data budgets kept explicit.

    Returns earned points AND their assessable maximum. A partial result is not
    a complete S/25 estimate, and its deficit must not be called gene divergence.
    No inference is made about the future value after filling missing evidence.
    """
    mass = sum(caps.values())
    if any(not math.isfinite(w) or w <= 0 for w in caps.values()) or mass > 1 + 1e-10:
        raise ValueError('Caps must be positive and sum to at most one')
    if denominator <= 0 or method not in {'single', 'top3', 'multi'}:
        raise ValueError('Invalid capped consensus settings')
    is_reference = reference_context is not None
    if is_reference and not caps:
        return None
    prevalence = {a: sum(w for s, w in caps.items() if presence[a]['training'].get(s, False))
                  for a in sorted(presence)}
    positive = [a for a, p in prevalence.items() if p > 0]
    distances = distances or {}
    mixing = {}
    if positive:
        if method == 'single':
            selected = [min(positive, key=lambda a: (-prevalence[a],
                -sum(presence[a]['training'].get(s, False) for s in caps), distances.get(a, 0), a))]
            mixing = {selected[0]: 1.0}
        else:
            cutoff = sorted((prevalence[a] for a in positive), reverse=True)[min(3, len(positive))-1]
            selected = ([a for a in positive if prevalence[a] >= cutoff - 1e-12]
                        if method == 'top3' else positive)
            total = sum(prevalence[a] for a in selected)
            mixing = {a: prevalence[a] / total for a in selected}
        anchor = sum(mixing[a] * 10 * prevalence[a] * presence[a]['focal'] for a in selected)
        if is_reference:
            local = sum(mixing[a] * 10 * sum(w * reference_context[s][a] for s, w in caps.items()) / denominator
                        for a in selected)
        else:
            local = sum(mixing[a] * 10 * context[a] / denominator for a in selected)
    else:
        selected = []
        anchor = 0.0 if mass else None
        # With no supported independent anchor, the full inspected neighborhood
        # is still direct evidence. No arbitrary neighbor is removed from it.
        local = (10 * sum(w * reference_full_context[s] for s, w in caps.items()) / (denominator + 1)
                 if is_reference else 10 * full_context / (denominator + 1))
    maximum = 1.25 * (10 * mass + (10 * mass if is_reference else 10))
    earned = 1.25 * ((anchor or 0.0) + local)
    if not -1e-8 <= earned <= maximum + 1e-8:
        raise ValueError('Capped score exceeds its assessable maximum')
    return dict(synteny_earned=earned, assessed_maximum=maximum,
                complete=math.isclose(mass, 1.0, abs_tol=1e-10),
                anchor_10=anchor, anchor_assessed_max=10 * mass,
                context_10=local, context_assessed_max=10 * mass if is_reference else 10,
                anchors=selected, prevalence=prevalence, mixture=mixing)


def anchor_consensus(presence, context, reference_context, weights, *, denominator, method, distances=None):
    """Score each anchor using the old 10+10 rule, then select or average.

    presence[anchor] is focal-model presence (not inferred from other species).
    context[anchor] is ordered neighbors with that anchor removed. Reference
    models use a weighted mean of reference_context[species][anchor].
    Multi mode weights all supported anchors by their weighted prevalence.
    An empty recovered set yields zero recovered support, not a gene-loss call.
    """
    if weights is None or len(weights) < 2:
        return None
    if any(not math.isfinite(w) or w <= 0 for w in weights.values()) or not math.isclose(sum(weights.values()),1.0):
        raise ValueError('Comparison weights must be positive and sum to one')
    if denominator <= 0 or method not in {'single', 'multi', 'top3'}:
        raise ValueError('Invalid anchor consensus settings')
    anchors = sorted(presence)
    prevalence = {a: sum(w for s, w in weights.items() if presence[a]['training'].get(s, False)) for a in anchors}
    positive = [a for a in anchors if prevalence[a] > 0]
    if not positive:
        return dict(synteny_25=0.0, anchors=[], prevalence=prevalence, anchor_10=0.0, context_10=0.0)
    if method == 'single':
        distances = distances or {}
        selected = [min(positive, key=lambda a: (-prevalence[a], -sum(presence[a]['training'].get(s, False) for s in weights), distances.get(a, 0), a))]
        mixing = {selected[0]: 1.0}
    else:
        # A globally fixed three-anchor sensitivity control, with every tie at
        # the boundary retained; this is not a gene-specific selected optimum.
        cutoff = sorted((prevalence[a] for a in positive), reverse=True)[min(3, len(positive))-1]
        selected = ([a for a in positive if prevalence[a] >= cutoff - 1e-12]
                    if method == 'top3' else positive)
        total = sum(prevalence[a] for a in selected)
        mixing = {a: prevalence[a] / total for a in selected}
    anchor_points = sum(mixing[a] * 10 * prevalence[a] * presence[a]['focal'] for a in selected)
    if reference_context is None:
        context_points = sum(mixing[a] * 10 * context[a] / denominator for a in selected)
    else:
        context_points = sum(mixing[a] * 10 * sum(w * reference_context[s][a] for s, w in weights.items()) / denominator for a in selected)
    return dict(synteny_25=1.25 * (anchor_points + context_points), anchors=selected,
                prevalence=prevalence, mixture=mixing, anchor_10=anchor_points, context_10=context_points)
