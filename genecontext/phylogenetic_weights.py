"""Published tree weighting, independent of the gene under assessment.

GSC: Gerstein, Sonnhammer & Chothia (1994), JMB 236:1067–1078.
The implementation accepts an independently sourced rooted tree; it does not
infer branch lengths from the focal protein or pretend that node counts are
evolutionary time. The caller freezes the resulting comparison frame.
"""
from __future__ import annotations
import math


def gsc_weights(tree, *, require_ultrametric=True):
    """Return normalized GSC weights on a tree with label/children/length.

    A child's branch budget is allocated among its tips in proportion to the
    branch mass already below them. Zero-distance copies share the same mass.
    This is not fair-proportion weighting (which divides by leaf count).
    """
    tips={}; depths=[]
    def validate(node, depth=0., root=False):
        length=0. if root else node.length
        if length is None or not math.isfinite(length) or length < 0:
            raise ValueError('GSC requires finite nonnegative branch lengths')
        depth+=length
        if not node.children:
            if not node.label or node.label in tips:raise ValueError('Duplicate/empty species tip')
            tips[node.label]=1;depths.append(depth)
        for child in node.children:validate(child,depth)
    validate(tree,root=True)
    if len(tips)<2:raise ValueError('At least two comparison taxa are required')
    if require_ultrametric and not math.isclose(min(depths),max(depths),rel_tol=1e-7,abs_tol=1e-9):
        raise ValueError('Dated species tree is not ultrametric')
    def visit(node,root=False):
        edge=0. if root else float(node.length)
        if not node.children:return {node.label:edge}
        result={s:w for child in node.children for s,w in visit(child).items()}
        mass=math.fsum(result.values())
        if mass:
            return {s:w*(1+edge/mass) for s,w in result.items()}
        return {s:edge/len(result) for s in result}
    raw=visit(tree,True);total=math.fsum(raw.values())
    if not total:raise ValueError('Species tree has no positive branch length')
    return {s:raw[s]/total for s in sorted(raw)}


def prune_with_lengths(tree,keep):
    """Prune a tree while preserving path lengths; root stem is not scored."""
    keep=set(keep)
    def visit(node):
        if not node.children:return node if node.label in keep else None
        children=tuple(c for child in node.children if(c:=visit(child))is not None)
        if not children:return None
        if len(children)==1:
            child=children[0]
            length=(node.length or 0.)+(child.length or 0.)
            return type(node)(child.label,child.children,length)
        return type(node)(node.label,children,node.length)
    result=visit(tree)
    if result is None:raise ValueError('No retained species')
    return result
