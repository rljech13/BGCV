"""Experimental L times breadth of whole-window similarity to one reference.

B is a panel-level scalar: it does not certify the same anchor or particular
paralog across species. With a fixed edge graph and fixed W, L is a maximum
assignment objective; B and S are monotone functions of these L values.
"""
import math
from .experimental_synteny_assignment import maximum_assignment
from .experimental_synteny_soft import soft_breadth


def local_window(candidates, weights, *, available=True):
    if not weights or any(not math.isfinite(w) or w < 0 for w in weights.values()) or not math.isclose(sum(weights.values()), 1., abs_tol=1e-10):
        raise ValueError('Complete fixed reference weights required')
    if not available:
        return dict(L=None, similarity=None, pairs=[])
    edges=[]
    for r in candidates:
        a,b=r['source_gene'],r['target_gene'];value=float(r['placed_quality'])
        if a not in weights or not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError('Invalid local edge')
        edges.append((a,b,weights[a]*value))
    assignment=maximum_assignment(edges,weights)
    q=max(0.,min(1.,assignment['objective']))
    return dict(L=25*q,similarity=q,pairs=assignment['pairs'])


def window_breadth(local_by_species, tree_branches):
    values={s:r['similarity'] for s,r in local_by_species.items()}
    return soft_breadth(values,tree_branches)


def window_product(local,breadth):
    if local['L'] is None:
        return dict(S=None,lower=0.,upper=25.,available=False)
    lo,hi=local['L']*breadth['lower'],local['L']*breadth['upper']
    return dict(S=lo if math.isclose(lo,hi,abs_tol=1e-12)else None,lower=lo,upper=hi,available=True)
