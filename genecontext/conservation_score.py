"""Experimental four-axis conservation index with frozen, bounded calibration.

A measures alignment occupancy architecture, not residue identity or MSA confidence.
S aggregates directed context evidence in a fixed species frame, never the best
available reference. This module does not alter existing report scores.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter
from dataclasses import dataclass
import hashlib
import json
import math

METHOD = 'bgcv-calibrated-arithmetic-as-v1-experimental'
AXES = ('B', 'A', 'S', 'D')


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
        separators=(',', ':'), allow_nan=False).encode()).hexdigest()


@dataclass(frozen=True)
class Interval:
    lower: float
    upper: float

    def __post_init__(self):
        if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v)
               for v in (self.lower, self.upper)):
            raise ValueError('Finite numeric bounds required')
        if not 0 <= self.lower <= self.upper <= 1:
            raise ValueError('Require 0 <= lower <= upper <= 1')

    def pair(self):
        return [self.lower, self.upper]


def interval(value):
    if value is None:
        return Interval(0., 1.)
    if isinstance(value, Interval):
        return value
    if isinstance(value, (list, tuple)) and len(value) == 2:
        return Interval(*value)
    return Interval(value, value)


def validate_weights(weights):
    if len(weights) < 2 or any(not isinstance(k, str) or not k for k in weights):
        raise ValueError('At least two named species required')
    if any(isinstance(w, bool) or not isinstance(w, (int, float)) or
           not math.isfinite(w) or not 0 < w < 1 for w in weights.values()):
        raise ValueError('Positive finite species weights required')
    if not math.isclose(math.fsum(weights.values()), 1., abs_tol=1e-10):
        raise ValueError('Fixed species weights must sum to one')


def build_alignment_profile(peer_rows, species_weights, *, exclude_species):
    """Freeze occupancy bounds on supplied MSA columns, excluding the query species.

    One selected row per species. Missing species remain unknown; they are not
    renormalized away. Additional unaligned residues outside these frozen columns
    are not modeled: a new MSA requires a new profile/version.
    """
    validate_weights(species_weights)
    if exclude_species not in species_weights or set(peer_rows) - set(species_weights):
        raise ValueError('Species outside fixed frame')
    peers = {s: seq.upper() for s, seq in peer_rows.items() if s != exclude_species}
    lengths = {len(s) for s in peers.values()}
    if len(lengths) != 1 or not lengths or not next(iter(lengths)):
        raise ValueError('A nonempty equal-length reference alignment is required')
    if any(set(seq) - set('ABCDEFGHIJKLMNOPQRSTUVWXYZ-') for seq in peers.values()):
        raise ValueError('MSA rows must contain residues or explicit gaps')
    n = next(iter(lengths))
    denom = 1 - species_weights[exclude_species]
    lower = [0.] * n
    missing = math.fsum(w for s, w in species_weights.items()
                        if s != exclude_species and s not in peers) / denom
    for s, seq in peers.items():
        w = species_weights[s] / denom
        for c, aa in enumerate(seq):
            if aa != '-':
                lower[c] += w  # X is a residue of unknown identity, not a deletion.
    lower = [min(1., max(0., x)) for x in lower]
    upper = [min(1., x + missing) for x in lower]
    profile = dict(schema='bgcv_alignment_occupancy_v1', columns=n,
        excluded_species=exclude_species, species_weights=dict(species_weights),
        observed_species=sorted(peers), missing_reference_mass=missing,
        sequence_sha256={s: hashlib.sha256(v.encode()).hexdigest() for s, v in peers.items()},
        occupancy_lower=lower, occupancy_upper=upper)
    profile['fingerprint'] = fingerprint(profile)
    return profile


def alignment_architecture(query, profile):
    """Soft Jaccard: overlap / (query residues + reference-only occupancy)."""
    if profile.get('fingerprint') != fingerprint({k: v for k, v in profile.items() if k != 'fingerprint'}):
        raise ValueError('Alignment profile checksum changed')
    query = query.upper()
    if len(query) != profile['columns'] or set(query) - set('ABCDEFGHIJKLMNOPQRSTUVWXYZ-'):
        raise ValueError('Query must use the frozen profile columns')
    present = [a != '-' for a in query]
    total = sum(present)
    if not total:
        raise ValueError('Empty query sequence')
    lo, hi = profile['occupancy_lower'], profile['occupancy_upper']
    overlap_lo = math.fsum(p for p, o in zip(lo, present) if o)
    overlap_hi = math.fsum(p for p, o in zip(hi, present) if o)
    extra_lo = math.fsum(p for p, o in zip(lo, present) if not o)
    extra_hi = math.fsum(p for p, o in zip(hi, present) if not o)
    score = Interval(max(0., overlap_lo / (total + extra_hi)),
                     min(1., overlap_hi / (total + extra_lo)))
    return dict(A=score.pair(), query_residues=total,
        supported_query_mass=[overlap_lo, overlap_hi], reference_only_mass=[extra_lo, extra_hi],
        missing_reference_mass=profile['missing_reference_mass'], profile_fingerprint=profile['fingerprint'],
        meaning='Occupancy architecture in frozen MSA columns, not residue identity or alignment confidence')


def synteny_ensemble(target_species, species_weights, directed_evidence):
    """Average [0,1] directed S bounds with fixed weights; absent comparisons stay [0,1]."""
    validate_weights(species_weights)
    if not isinstance(target_species, str) or not target_species or set(directed_evidence) - set(species_weights):
        raise ValueError('Species outside fixed frame')
    if target_species in directed_evidence:
        raise ValueError('Self-reference is not comparative evidence')
    # A query may be outside an anchor panel; a member never compares to itself.
    denom = 1 - species_weights.get(target_species, 0.)
    terms = []
    for ref in sorted(species_weights):
        if ref == target_species:
            continue
        value = interval(directed_evidence.get(ref))
        terms.append(dict(reference=ref, weight=species_weights[ref]/denom,
            lower=value.lower, upper=value.upper, observed=ref in directed_evidence and directed_evidence[ref] is not None))
    lo = math.fsum(t['weight']*t['lower'] for t in terms)
    hi = math.fsum(t['weight']*t['upper'] for t in terms)
    value = Interval(max(0., min(1., lo)), max(0., min(1., hi)))
    return dict(S=value.pair(), references=terms,
        reference_frame_fingerprint=fingerprint(species_weights),
        assessed_reference_mass=math.fsum(t['weight'] for t in terms if t['observed']),
        missing_reference_mass=math.fsum(t['weight'] for t in terms if not t['observed']),
        meaning='Expected directed context support in fixed reference frame; not orthology probability')


def directed_context_retention(lower_edges, upper_edges, neighbor_weights, *, available=True):
    """One-to-one physical-neighbor retention; no additional species-breadth factor.

    Weights cover the whole fixed reference catalog. Edges contain source_gene,
    target_gene and placed_quality in [0,1]. Unobserved edges must be bounded by
    the caller; an absent edge in a complete search is a measured absence.
    """
    if not available:
        return dict(S=[0.,1.], lower_pairs=[], upper_pairs=[], available=False)
    if not neighbor_weights or any(not isinstance(k,str) or not k for k in neighbor_weights):
        raise ValueError('Named complete physical-neighbor catalog required')
    if any(not math.isfinite(w) or w<=0 for w in neighbor_weights.values()) or not math.isclose(math.fsum(neighbor_weights.values()),1.,abs_tol=1e-10):
        raise ValueError('Positive neighbor weights must sum to one')
    def collect(rows):
        out={}
        for r in rows:
            a,b,q=r['source_gene'],r['target_gene'],r['placed_quality']
            if a not in neighbor_weights or not isinstance(b,str) or not b or not math.isfinite(q) or not 0<=q<=1:
                raise ValueError('Invalid physical-neighbor evidence')
            out[a,b]=max(q,out.get((a,b),0.))
        return out
    low,high=collect(lower_edges),collect(upper_edges)
    if any(pair not in high or high[pair]<q for pair,q in low.items()):
        raise ValueError('Upper evidence must contain and dominate lower evidence')
    from scipy.optimize import linear_sum_assignment
    def solve(values):
        sources=sorted(neighbor_weights);targets=sorted({b for a,b in values})
        matrix=[[-neighbor_weights[a]*values.get((a,b),0.) for b in targets]+[0.]*len(sources) for a in sources]
        ii,jj=linear_sum_assignment(matrix)
        pairs=[dict(source_gene=sources[i],target_gene=targets[j],weight=-matrix[i][j])
               for i,j in zip(ii,jj) if j<len(targets) and matrix[i][j]<0]
        return math.fsum(p['weight'] for p in pairs),pairs
    lo,lp=solve(low);hi,hp=solve(high)
    if hi<lo-1e-10:raise ArithmeticError('Assignment bound violation')
    return dict(S=[max(0.,min(1.,lo)),max(0.,min(1.,max(lo,hi)))],lower_pairs=lp,upper_pairs=hp,available=True)


class WeightedCDF:
    """Weighted midrank or uniform-kernel CDF, O(log n) per query."""
    def __init__(self, values, weights, bandwidth=0.):
        if not math.isfinite(bandwidth) or bandwidth < 0:
            raise ValueError('Nonnegative finite bandwidth required')
        if len(values) != len(weights) or len(values) == 0:
            raise ValueError('Nonempty paired values and weights required')
        if any(not math.isfinite(v) for v in values) or any(not math.isfinite(w) or w <= 0 for w in weights):
            raise ValueError('Finite values and positive weights required')
        ordered = sorted(zip(values, weights))
        self.values = tuple(v for v, _ in ordered)
        total = math.fsum(weights)
        self.mass = [0.]; self.moment = [0.]
        for v, w in ordered:
            self.mass.append(self.mass[-1] + w/total)
            self.moment.append(self.moment[-1] + w*v/total)
        self.bandwidth = bandwidth

    def __call__(self, x):
        if not math.isfinite(x):
            raise ValueError('Finite CDF query required')
        d = self.bandwidth
        if d == 0:
            a, b = bisect_left(self.values, x), bisect_right(self.values, x)
            result = (self.mass[a] + self.mass[b]) / 2
        else:
            a, b = bisect_right(self.values, x-d), bisect_left(self.values, x+d)
            result = self.mass[a] + (.5+x/(2*d))*(self.mass[b]-self.mass[a]) - (self.moment[b]-self.moment[a])/(2*d)
        return min(1., max(0., result))


class FrozenCalibrator:
    """Versioned reference set; scoring never refits to the submitted query list."""
    @classmethod
    def fit(cls, records, *, scope, bandwidths=None, feature_contract=None):
        data = []
        for r in records:
            if set(r['components']) != set(AXES):
                raise ValueError('All four component keys required, use None for unknown')
            data.append(dict(id=r['id'], group=r['group'],
                components={a: interval(r['components'][a]).pair() for a in AXES}))
        payload = dict(schema=METHOD, scope=scope, records=sorted(data, key=lambda r: r['id']),
            bandwidths=dict(bandwidths or {a: 0. for a in AXES}), weights={a: .25 for a in AXES},
            feature_contract=feature_contract)
        payload['fingerprint'] = fingerprint(payload)
        return cls(payload)

    def __init__(self, payload):
        self._payload = json.loads(json.dumps(payload, allow_nan=False))
        p = self._payload
        if p.get('schema') != METHOD or p.get('fingerprint') != fingerprint({k:v for k,v in p.items() if k != 'fingerprint'}):
            raise ValueError('Unsupported or changed calibration')
        if not isinstance(p.get('scope'), str) or not p['scope']:
            raise ValueError('Explicit calibration scope required')
        if set(p['bandwidths']) != set(AXES) or p['weights'] != {a:.25 for a in AXES}:
            raise ValueError('Explicit four-axis calibration and equal weights required')
        if p['feature_contract'] is not None and set(p['feature_contract']) != set(AXES):
            raise ValueError('Feature contract must name all four component definitions')
        records = p['records']
        if not records or len({r['id'] for r in records}) != len(records):
            raise ValueError('Unique reference IDs required')
        if any(not isinstance(r['id'], str) or not r['id'] or not isinstance(r['group'], str) or not r['group'] for r in records):
            raise ValueError('Named records and reference groups required')
        counts = Counter(r['group'] for r in records)
        weights = [1/(len(counts)*counts[r['group']]) for r in records]
        self.reference_groups = len(counts)
        complete=[r for r in records if all(interval(r['components'][a]).upper-interval(r['components'][a]).lower<1e-10 for a in AXES)]
        self.reference_complete_models=len(complete)
        self.reference_complete_groups=len({r['group'] for r in complete})
        self._cdf = {}
        for a in AXES:
            values = [interval(r['components'][a]) for r in records]
            d = p['bandwidths'][a]
            self._cdf[a] = (WeightedCDF([v.upper for v in values], weights, d),
                            WeightedCDF([v.lower for v in values], weights, d))
        indices = [self._index(self.transform(r['components'])) for r in records]
        self._rank = (WeightedCDF([v.upper for v in indices], weights),
                      WeightedCDF([v.lower for v in indices], weights))

    def to_dict(self):
        return json.loads(json.dumps(self._payload))

    def transform(self, components):
        if set(components) != set(AXES):
            raise ValueError('All four component keys required, use None for unknown')
        out = {}
        for a in AXES:
            value = interval(components[a]); low, high = self._cdf[a]
            out[a] = Interval(low(value.lower), high(value.upper))
        return out

    @staticmethod
    def _index(transformed):
        return Interval(math.fsum(v.lower for v in transformed.values())/4,
                        math.fsum(v.upper for v in transformed.values())/4)

    def score_with_synteny(self, components, synteny_result, *, feature_contract):
        """Use the disclosed S frame and reject another frame's calibration."""
        if set(components) != {'B', 'A', 'D'}:
            raise ValueError('Supply B/A/D; S is taken from the framed result')
        if synteny_result.get('S') is None:
            raise ValueError('S is not applicable; a four-axis index cannot be formed')
        if not feature_contract or feature_contract.get('S') != synteny_result['S_feature_contract']:
            raise ValueError('S reference frame differs from the calibration feature contract')
        result = self.score(dict(components, S=synteny_result['S']), feature_contract=feature_contract)
        result['synteny_reference'] = {k: synteny_result[k] for k in (
            'reference_mode', 'reference_name', 'reference_version',
            'reference_frame_fingerprint', 'reference_genomes', 'component_contract',
            'preparation_fingerprint', 'S_feature_contract')}
        return result

    def score(self, components, *, feature_contract=None):
        if feature_contract != self._payload['feature_contract']:
            raise ValueError('Features differ from the frozen calibration contract')
        transformed = self.transform(components)
        index = self._index(transformed)
        return dict(method=METHOD, scope=self._payload['scope'], calibration_fingerprint=self._payload['fingerprint'],
            index_100=[100*index.lower, 100*index.upper],
            reference_percentile=[100*self._rank[0](index.lower),100*self._rank[1](index.upper)],
            contributions_25={a:[25*v.lower,25*v.upper] for a,v in transformed.items()},
            reference_groups=self.reference_groups, reference_complete_models=self.reference_complete_models,
            reference_complete_groups=self.reference_complete_groups,
            insufficient_reference_groups=self.reference_complete_groups < 10,
            uncertainty='Missing-data and reference bounds, not a statistical confidence interval',
            status='experimental')
