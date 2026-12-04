"""Direct BGCV scores and fixed-budget totals."""

import math

from .conservation_score import AXES, interval

METHOD = 'bgcv-direct-points-v4'
REFERENCE_IDENTITY_SOURCE = 'reference_sequence_identity'
REFERENCE_IDENTITY_NOTE = 'Identical full protein sequence to the fixed reference. Full structural credit by reference identity.'


def measurement(value):
    """Validate a scalar measurement while preserving unavailable evidence."""
    if value is None:
        return None
    if not isinstance(value, (int, float)):
        raise ValueError('A scalar measurement or NA is required')
    return interval(value).lower


def observed_alignment_value(residues, shared_mass, gap_mass, missing_weight):
    """Weighted occupancy Jaccard normalized over the represented peers."""
    if residues <= 0 or not 0 <= missing_weight < 1:
        raise ValueError('A measured alignment requires residues and independent peers')
    return measurement(shared_mass / (residues * (1 - missing_weight) + gap_mass))


def point_total(points):
    present = [value for value in points.values() if value is not None]
    if any(not math.isfinite(value) or not 0 <= value <= 25 for value in present):
        raise ValueError('Component outside the 0–25 scale')
    if len(points) != 4:
        raise ValueError('Four component positions required')
    return dict(earned=math.fsum(present) if present else None,
                assessed_max=25 * len(present), maximum=100,
                status='complete' if len(present) == 4 else 'partial' if present else 'unavailable')


def direct_score(components):
    """Scale measurements directly and retain the fixed component budgets."""
    if set(components) != set(AXES):
        raise ValueError('Four named component positions are required')
    points = {}
    for axis in AXES:
        value = measurement(components[axis])
        points[axis] = None if value is None else 25 * value
    total = point_total(points)
    return dict(method=METHOD, index_100=total['earned'], assessed_max=total['assessed_max'],
                contributions_25=points, status=total['status'],
                incomplete_axes=[axis for axis in AXES if points[axis] is None])
