"""Frozen query-genome or user-selected reference frames for local S.

This layer consumes measured directed S intervals. It never converts preliminary
anchor counts into local S, chooses a best paralog, or reruns homology searches.
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path

from .conservation_score import fingerprint, interval

SCHEMA = 'bgcv_synteny_reference_frame_v1'
KERNEL = 'local_one_to_one_context_retention_v1'
EVIDENCE_SCHEMA = 'bgcv_directed_synteny_batch_v1'


def _name(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError('Explicit '+field+' required')
    return value


def _seal(value):
    value['fingerprint'] = fingerprint(value)
    return value


def _digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def _locus(row):
    """Only physical reference identity enters the frame; no target batch paths."""
    keys = ('genome_id', 'gene_id', 'contig', 'start', 'end', 'strand')
    out = {k: row[k] for k in keys}
    out['group'] = _name(row.get('group', 'default'), 'gene group')
    for k in ('genome_id', 'gene_id', 'contig'):
        _name(out[k], k)
    if any(type(out[k]) is not int for k in ('start', 'end')) or not 0 <= out['start'] < out['end'] or out['strand'] not in ('+', '-'):
        raise ValueError('Reference locus requires native zero-based half-open coordinates')
    # Seal the actual reference window, not a displayed subset of arrows.
    for k in ('neighbors', 'limits', 'window_start', 'window_end'):
        if k in row:
            out[k] = copy.deepcopy(row[k])
    if 'neighbors' in out:
        out['neighbors'].sort(key=lambda g: (g['gene_id'], g.get('start', 0)))
    out['reference_id'] = row.get('reference_id') or 'R'+fingerprint({k: out[k] for k in (*keys, 'group')})[:20]
    _name(out['reference_id'], 'reference_id')
    return _seal(out)


class SyntenyReferenceFrame:
    """A frame is portable, sealed and independent of the target species list."""
    @classmethod
    def build(cls, genomes, loci, *, name, version, mode, weights=None,
              component_contract=None, inapplicable=None, groups=None):
        if mode not in ('standard', 'custom'):
            raise ValueError('Reference mode must be standard or custom')
        _name(name, 'frame name'); _name(version, 'frame version')
        gg = []
        for g in genomes:
            gid = _name(g['genome_id'], 'genome_id')
            hashes = dict(g.get('input_sha256', {}))
            if not hashes or any(not _digest(h) for h in hashes.values()):
                raise ValueError('Pinned input SHA-256 required for reference genome '+gid)
            gg.append(dict(genome_id=gid, species=_name(g.get('species'), 'reference species'),
                assembly_accession=g.get('assembly_accession', ''), input_sha256=hashes))
        gg.sort(key=lambda g: g['genome_id'])
        ids = {g['genome_id'] for g in gg}
        if not gg or len(ids) != len(gg):
            raise ValueError('Nonempty unique reference genomes required')
        w = dict(weights) if weights is not None else {g: 1/len(ids) for g in sorted(ids)}
        if set(w) != ids or any(type(v) not in (int, float) or not math.isfinite(v) or v <= 0 for v in w.values()) or not math.isclose(math.fsum(w.values()), 1., abs_tol=1e-10):
            raise ValueError('Fixed positive genome weights must cover the frame and sum to one')
        ll = sorted((_locus(l) for l in loci), key=lambda l: l['reference_id'])
        if any(l['genome_id'] not in ids for l in ll) or len({l['reference_id'] for l in ll}) != len(ll) or len({(l['group'], l['genome_id'], l['gene_id']) for l in ll}) != len(ll):
            raise ValueError('Reference loci must be unique and belong to the frame')
        groups = sorted(set(groups or [l['group'] for l in ll] or ['default']))
        if any(not isinstance(g, str) or not g for g in groups) or any(l['group'] not in groups for l in ll):
            raise ValueError('Every reference locus must belong to a named gene group')
        na = dict(inapplicable or {})
        if na and all(isinstance(v, str) for v in na.values()):
            if len(groups) != 1:
                raise ValueError('Inapplicable references must name a gene group')
            na = {groups[0]: na}
        if set(na) - set(groups) or any(not isinstance(v, dict) or set(v) - ids or any(not isinstance(r, str) or not r for r in v.values()) for v in na.values()) or any(l['genome_id'] in na.get(l['group'], {}) for l in ll):
            raise ValueError('Inapplicable references need a reason and cannot have a current locus')
        contract = copy.deepcopy(component_contract or dict(kernel=KERNEL))
        if contract.get('kernel') != KERNEL:
            raise ValueError('Only measured local one-to-one S is supported')
        return cls(_seal(dict(schema=SCHEMA, name=name, version=version, mode=mode,
            origin='original_query_genomes' if mode == 'standard' else 'user_assigned_references',
            genomes=gg, loci=ll, groups=groups, genome_weights=w, inapplicable=na,
            component_contract=contract)))

    def __init__(self, payload):
        self._data = copy.deepcopy(payload)
        p = self._data
        if p.get('schema') != SCHEMA or p.get('fingerprint') != fingerprint({k: v for k, v in p.items() if k != 'fingerprint'}):
            raise ValueError('Unsupported or changed S reference frame')
        # Validate round-tripped payloads as strictly as newly built frames.
        if p.get('mode') not in ('standard', 'custom') or not p.get('genomes') or not p.get('name') or not p.get('version'):
            raise ValueError('Incomplete S reference frame')
        ids = {g['genome_id'] for g in p['genomes']}
        w = p['genome_weights']
        if len(ids) != len(p['genomes']) or set(w) != ids or any(type(v) not in (int, float) or not math.isfinite(v) or v <= 0 for v in w.values()) or not math.isclose(math.fsum(w.values()), 1., abs_tol=1e-10):
            raise ValueError('Invalid reference weights')
        for g in p['genomes']:
            _name(g.get('species'), 'reference species')
            if not g.get('input_sha256') or any(not _digest(h) for h in g['input_sha256'].values()):
                raise ValueError('Reference inputs must be pinned')
        for l in p['loci']:
            if l != _locus(l) or l['genome_id'] not in ids:
                raise ValueError('Changed or foreign reference locus')
        if len({l['reference_id'] for l in p['loci']}) != len(p['loci']) or len({(l['group'], l['genome_id'], l['gene_id']) for l in p['loci']}) != len(p['loci']):
            raise ValueError('Duplicate reference locus')
        if not p.get('groups') or len(set(p['groups'])) != len(p['groups']) or any(not isinstance(g, str) or not g for g in p['groups']) or any(l['group'] not in p['groups'] for l in p['loci']):
            raise ValueError('Invalid reference gene groups')
        if p['component_contract'].get('kernel') != KERNEL:
            raise ValueError('Unsupported S component contract')
        na = p['inapplicable']
        if set(na) - set(p['groups']) or any(not isinstance(v, dict) or set(v) - ids or any(not isinstance(r, str) or not r for r in v.values()) for v in na.values()) or any(l['genome_id'] in na.get(l['group'], {}) for l in p['loci']):
            raise ValueError('Invalid inapplicable reference')
        expected_origin = 'original_query_genomes' if p['mode'] == 'standard' else 'user_assigned_references'
        if p.get('origin') != expected_origin:
            raise ValueError('Reference origin and mode disagree')

    def to_dict(self):
        return copy.deepcopy(self._data)

    @classmethod
    def from_query_sources(cls, data, *, early_synteny=None, version='1', name=None):
        """Use every original query owner, never every target or a species whitelist.

        Unresolved source genomes fail explicitly; a known source genome without
        a resolved locus remains in the frame with unknown evidence mass.
        """
        early = early_synteny if early_synteny is not None else data.get('early_synteny', {})
        refs = early.get('references', [])
        resolution = {r['query']: r for r in early.get('source_resolution', [])}
        metadata = {g['genome_id']: g for g in data.get('genomes', [])}
        for d in early.get('datasets', []):
            metadata[d['genome_id']] = dict(metadata.get(d['genome_id'], {}),
                **{k: v for k, v in d.items() if v not in ('', None)})
        owners = set(); declared_species = {}
        members = [m for q in data.get('queries', []) for m in q['members']]
        if not members:
            raise ValueError('Original query provenance is unavailable')
        for member in members:
            query = member['query']
            bound = {s['genome_id'] for s in resolution.get(query, {}).get('sources', [])}
            explicit = member.get('source_genome_id') or member.get('genome_id')
            if explicit:
                if bound - {explicit}:
                    raise ValueError('Query source conflicts with resolved origin: '+query)
                bound = {explicit}
            if not bound:
                bound = {r['genome_id'] for r in refs if query in r.get('queries', [])}
            if not bound:
                # An exact species/assembly declaration can identify an owner even
                # when its focal gene failed binding. Never choose among assemblies.
                candidates = [gid for gid, g in metadata.items() if member.get('assembly_accession')
                    and g.get('assembly_accession') == member['assembly_accession']
                    and (not member.get('species') or g.get('species') == member['species'])]
                if len(candidates) == 1:
                    bound = set(candidates)
            if not bound:
                raise ValueError('Query source genome unresolved: '+query+'; supply source datasets/metadata')
            if len(bound) > 1:
                raise ValueError('Query source assembly ambiguous: '+query+'; supply source_genome_id')
            owners.update(bound)
            for gid in bound:
                if member.get('species'):
                    if declared_species.get(gid, member['species']) != member['species']:
                        raise ValueError('Conflicting species for query genome '+gid)
                    declared_species[gid] = member['species']
        genomes = []
        for gid in sorted(owners):
            g = metadata.get(gid, {})
            hashes = {k: v['sha256'] for k, v in g.get('inputs', {}).items() if isinstance(v, dict) and v.get('sha256')}
            if g.get('fasta_sha256'):
                hashes['fasta'] = g['fasta_sha256']
            if g.get('species') and declared_species.get(gid, g['species']) != g['species']:
                raise ValueError('Query species conflicts with genome catalogue: '+gid)
            genomes.append(dict(genome_id=gid, species=g.get('species') or declared_species.get(gid, ''),
                assembly_accession=g.get('assembly_accession', ''), input_sha256=hashes))
        # Unrelated query names cannot silently introduce a locus into this frame.
        names = {m['query'] for m in members}
        group = data.get('config', {}).get('gene') or 'query-reference-frame'
        loci = [dict(r, group=group, reference_id='R'+fingerprint([group, r['genome_id'], r['gene_id']])[:20])
            for r in refs if r['genome_id'] in owners and names.intersection(r.get('queries', []))]
        parameters = early.get('parameters', {})
        contract = dict(kernel=KERNEL, reference_neighborhood=dict(
            neighbors_per_side=parameters.get('max_neighbors', 10), max_distance=parameters.get('max_distance', 0)),
            evidence_preparation='externally_pinned_in_directed_batch')
        return cls.build(genomes, loci, name=name or group, groups=[group],
            version=version, mode='standard', component_contract=contract)

    @classmethod
    def combine_query_frames(cls, frames, *, name, version):
        """Freeze one project-wide catalogue for shared cross-gene calibration."""
        frames = list(frames)
        if not frames or any(f._data['mode'] != 'standard' for f in frames):
            raise ValueError('Original query frames required')
        contract = frames[0]._data['component_contract']
        genomes = {}; loci = {}; groups = set(); na = {}
        for f in frames:
            p = f._data
            if p['component_contract'] != contract:
                raise ValueError('Query frames use different evidence preparation contracts')
            for g in p['genomes']:
                if g['genome_id'] in genomes and genomes[g['genome_id']] != g:
                    raise ValueError('Conflicting query-genome input identities')
                genomes[g['genome_id']] = g
            for l in p['loci']:
                if l['reference_id'] in loci and loci[l['reference_id']] != l:
                    raise ValueError('Conflicting query-reference locus identities')
                loci[l['reference_id']] = l
            groups.update(p['groups'])
            for group, values in p['inapplicable'].items():
                for gid, reason in values.items():
                    if gid in na.get(group, {}) and na[group][gid] != reason:
                        raise ValueError('Conflicting reference applicability')
                    na.setdefault(group, {})[gid] = reason
        return cls.build(list(genomes.values()), list(loci.values()), name=name, version=version,
            mode='standard', groups=sorted(groups), component_contract=contract, inapplicable=na)

    def select(self, genome_ids, *, name, version, weights=None):
        """Explicit user choice, including a single reference, creates a new frame."""
        ids = list(genome_ids)
        known = {g['genome_id'] for g in self._data['genomes']}
        if not ids or len(set(ids)) != len(ids) or set(ids) - known:
            raise ValueError('Choose unique genome IDs from the supplied reference catalogue')
        return self.build([g for g in self._data['genomes'] if g['genome_id'] in ids],
            [l for l in self._data['loci'] if l['genome_id'] in ids], name=name, version=version,
            mode='custom', weights=weights, component_contract=self._data['component_contract'],
            groups=self._data['groups'], inapplicable={group: {g: r for g, r in v.items() if g in ids}
                for group, v in self._data['inapplicable'].items()})

    def score(self, target_genome_id, directed_evidence, *, target_species, frame_fingerprint,
              component_contract, preparation_fingerprint, group=None):
        """Aggregate all fixed references; bound ambiguous copies by their hull.

        Every observed row names and fingerprints a frozen reference locus.
        Missing loci remain unknown. A missing search is not a measured zero.
        """
        p = self._data
        if frame_fingerprint != p['fingerprint'] or component_contract != p['component_contract']:
            raise ValueError('Directed evidence differs from the frozen S frame/contract')
        if not _digest(preparation_fingerprint):
            raise ValueError('Pinned evidence-preparation SHA-256 required (search rules and fixed neighbor weights)')
        _name(target_genome_id, 'target genome ID')
        _name(target_species, 'target species')
        known = {g['genome_id']: g['species'] for g in p['genomes']}
        if target_genome_id in known and known[target_genome_id] != target_species:
            raise ValueError('Target species conflicts with its frozen genome identity')
        excluded = {g for g, species in known.items() if species == target_species}
        if group is None and len(p['groups']) == 1:
            group = p['groups'][0]
        if group not in p['groups']:
            raise ValueError('Explicit gene group from the frozen catalogue required')
        by_id = {l['reference_id']: l for l in p['loci'] if l['group'] == group}
        observations = {}
        for row in directed_evidence:
            rid = row['reference_id']
            if rid not in by_id or rid in observations:
                raise ValueError('Unknown or duplicate reference locus: '+rid)
            ref = by_id[rid]
            if ref['genome_id'] in excluded:
                raise ValueError('Self-reference cannot contribute to comparative S')
            if row.get('locus_fingerprint') != ref['fingerprint']:
                raise ValueError('Directed evidence uses a different reference locus: '+rid)
            if row.get('S') is None and not row.get('reason'):
                raise ValueError('Unavailable directed evidence needs a reason')
            observations[rid] = (interval(row.get('S')), row.get('reason', ''), row.get('S') is not None)
        remaining = {g: w for g, w in p['genome_weights'].items() if g not in excluded}
        summary = dict(gene_group=group, reference_mode=p['mode'], reference_name=p['name'], reference_version=p['version'],
            reference_frame_fingerprint=p['fingerprint'], reference_genomes=copy.deepcopy(p['genomes']),
            component_contract=copy.deepcopy(p['component_contract']),
            preparation_fingerprint=preparation_fingerprint,
            S_feature_contract=fingerprint(dict(frame=p['fingerprint'], component=p['component_contract'],
                preparation=preparation_fingerprint)),
            self_reference_excluded=bool(excluded), excluded_reference_genomes=sorted(excluded))
        inapplicable = p['inapplicable'].get(group, {})
        if not remaining or set(remaining).intersection(inapplicable):
            return dict(summary, S=None, status='not_applicable', references=[],
                reason='no_independent_reference' if not remaining else 'reference_locus_not_applicable',
                inapplicable={g: r for g, r in inapplicable.items() if g in remaining})
        denom = math.fsum(remaining.values()); terms = []
        for gid, weight in sorted(remaining.items()):
            loci = [l for l in by_id.values() if l['genome_id'] == gid]
            values = [observations.get(l['reference_id'], (interval(None), 'comparison_unavailable', False)) for l in loci]
            if not values:
                values = [(interval(None), 'reference_locus_unresolved', False)]
            lo = min(v.lower for v, reason, observed in values); hi = max(v.upper for v, reason, observed in values)
            terms.append(dict(genome_id=gid, weight=weight/denom, lower=lo, upper=hi,
                reference_ids=[l['reference_id'] for l in loci], ambiguous_loci=len(loci) > 1,
                reasons=sorted({reason for v, reason, observed in values if reason}),
                all_loci_observed=all(observed for v, reason, observed in values)))
        lo = math.fsum(t['weight']*t['lower'] for t in terms); hi = math.fsum(t['weight']*t['upper'] for t in terms)
        return dict(summary, S=[max(0., min(1., lo)), max(0., min(1., hi))],
            status='exact' if hi-lo < 1e-10 else 'bounded', references=terms,
            unresolved_reference_mass=math.fsum(t['weight'] for t in terms if not t['all_loci_observed']),
            uncertainty='Conditional evidence bounds, not a statistical confidence interval')


def scalar_s(result):
    """Use the fixed panel loci once per reference assembly."""
    terms = [r for r in result['references'] if r['reference_ids']]
    weight = math.fsum(t['weight'] for t in terms)
    ready = bool(terms) and all(
        t['all_loci_observed'] and math.isclose(t['lower'], t['upper'], rel_tol=0, abs_tol=1e-10)
        for t in terms
    )
    value = math.fsum(t['lower'] * t['weight'] for t in terms) / weight if ready else None
    evidence = {k: v for k, v in result.items() if k not in {'references', 'uncertainty', 'unresolved_reference_mass'}}
    evidence.update(S=value, status='assessed' if ready else 'unavailable',
                    reason='' if ready else result.get('reason') or 'Fixed-reference synteny is unavailable',
                    references=[dict(genome_id=t['genome_id'], reference_ids=t['reference_ids'],
                                     weight=t['weight'] / weight, reasons=t['reasons']) for t in terms])
    return evidence


def create_frame(args):
    if args.results:
        from .stage1 import verify
        _, data = verify(args.results)
        frame = SyntenyReferenceFrame.from_query_sources(data, version=args.version, name=args.name)
    elif args.frame:
        frame = SyntenyReferenceFrame(json.loads(Path(args.frame).read_text()))
    elif args.query_frame:
        frame = SyntenyReferenceFrame.combine_query_frames(
            [SyntenyReferenceFrame(json.loads(Path(f).read_text())) for f in args.query_frame],
            name=args.name or 'project-query-references', version=args.version)
    else:
        catalogue = json.loads(Path(args.catalogue).read_text())
        frame = SyntenyReferenceFrame.build(catalogue['genomes'], catalogue['loci'],
            name=args.name or 'user-references', version=args.version, mode='custom',
            component_contract=catalogue.get('component_contract'), inapplicable=catalogue.get('inapplicable'),
            groups=catalogue.get('groups'))
    weights = json.loads(Path(args.weights).read_text()) if args.weights else None
    if args.reference_genome:
        frame = frame.select(args.reference_genome, name=args.name or frame.to_dict()['name'], version=args.version, weights=weights)
    elif weights is not None:
        raise ValueError('--weights requires explicit --reference-genome selections')
    elif args.frame:
        raise ValueError('--frame requires explicit --reference-genome selections')
    payload = frame.to_dict()
    with Path(args.out).open('x') as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(dict(output=args.out, mode=payload['mode'], reference_genomes=[g['genome_id'] for g in payload['genomes']], fingerprint=payload['fingerprint'])))
    return 0


def score_batch(args):
    frame = SyntenyReferenceFrame(json.loads(Path(args.frame).read_text()))
    packet = json.loads(Path(args.evidence).read_text())
    if packet.get('schema') != EVIDENCE_SCHEMA:
        raise ValueError('A measured directed S batch is required, not early-synteny anchor counts')
    results = []; seen = set()
    for row in packet['records']:
        key = (row['target_genome_id'], row['model_id'])
        if key in seen:
            raise ValueError('Duplicate target model in directed S batch')
        seen.add(key)
        result = frame.score(row['target_genome_id'], row['directed_evidence'],
            target_species=row['target_species'],
            frame_fingerprint=packet['reference_frame_fingerprint'], component_contract=packet['component_contract'],
            preparation_fingerprint=packet['preparation_fingerprint'], group=row.get('group'))
        results.append(dict(model_id=row['model_id'], target_genome_id=row['target_genome_id'],
            target_species=row['target_species'], **scalar_s(result)))
    payload = dict(schema='bgcv_synteny_scores_v2', frame=frame.to_dict(), records=results,
        directed_batch_sha256=fingerprint(packet))
    with Path(args.out).open('x') as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(dict(output=args.out, models=len(results), reference_frame_fingerprint=frame.to_dict()['fingerprint'])))
    return 0
