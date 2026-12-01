"""Project a verified S result into the four-component 100-point profile.

Missing evidence keeps its budget. Bounds describe unavailable measurements,
not statistical confidence. No observed-only rescaling is performed.
"""
import math

from .synteny_score import METHOD


def profile(synteny, other_components):
    """``other_components`` supplies blast/alignment/structure on the 25 scale.

    The caller must verify the score packet's provenance before projection.
    A missing component is None; a measured zero is 0.
    """
    if set(other_components) != {'blast', 'alignment', 'structure'}:
        raise ValueError('Exactly three other fixed 25-point components required')
    known = []
    for value in other_components.values():
        if value is not None:
            if not math.isfinite(value) or not 0 <= value <= 25:
                raise ValueError('Component outside 0–25')
            known.append(value)
    if synteny.get('status') == 'stale_inputs':
        raise ValueError('Stale S cannot be displayed or added to a profile')
    if synteny.get('status') not in {'complete', 'partial_comparison',
            'unavailable_local_evidence', 'unavailable_reference', 'outside_study_frame'}:
        raise ValueError('Unknown S status')
    lo, hi, exact = synteny['lower'], synteny['upper'], synteny['S']
    if not all(math.isfinite(v) for v in (lo, hi)) or not 0 <= lo <= hi <= 25:
        raise ValueError('Invalid S bounds')
    complete = synteny['status'] == 'complete'
    if complete != (exact is not None) or (complete and (abs(exact-lo)>1e-8 or abs(hi-lo)>1e-8)):
        raise ValueError('S status disagrees with bounds')
    mass = synteny.get('assessed_comparison_mass', 0.)
    if not math.isfinite(mass) or not 0 <= mass <= 1 + 1e-10:
        raise ValueError('Invalid assessed comparison mass')
    if synteny['status'].startswith('unavailable') or synteny['status']=='outside_study_frame':
        if (lo,hi)!=(0.,25.):
            raise ValueError('Unavailable S must retain the full 0–25 budget')
    s_budget = 25. if complete else 25 * min(1., mass) if synteny['status'] == 'partial_comparison' else 0.
    if not complete and lo > s_budget + 1e-6:
        raise ValueError('Lower S bound exceeds the independently assessed budget')
    lower = math.fsum(known) + lo
    upper = math.fsum(known) + 25 * (3-len(known)) + hi
    assessed = 25*len(known)+s_budget
    return dict(method=METHOD, components=other_components | {'synteny': exact},
                lower=lower, upper=upper, earned=lower if assessed else None,
                assessed_max=assessed, maximum=100,
                status='complete' if len(known)==3 and complete else 'partial',
                interpretation='Earned is the confirmed lower bound; missing components retain their fixed budgets')
