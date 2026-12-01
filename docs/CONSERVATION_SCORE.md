# Manuscript conservation score: B + A + S + D

The final evidence report (manuscript Stage 3; legacy CLI `stage4` or alias
`evidence-report`) uses the exact retained models. Each of four components has a
fixed budget of 25. Trees are a qualitative review result and add no points.
This implements the current working manuscript, not a calibrated probability
of orthology or conserved function. New normalization/calibration proposals are
not part of this version.

## Fixed protein reference

B and D use one fixed supplied protein per comparison group. An explicitly
declared target reference takes precedence over untyped query records. A unique supplied
target protein is unambiguous, including multiple aliases of the same full
sequence. Several different target references remain ambiguous; the software
does not choose the reference producing the highest score. Fix it in an input:

```json
{
  "schema": "gcf_score_references_v1",
  "references": {"YOUR_GROUP_ID": "reference_q0001"}
}
```

IDs are the `group` and reference `id` in the saved `review_data.json`; saved
query IDs/accession aliases can also identify a unique supplied target protein.
Paralog/outgroup-only references are not scoring targets. Use
`--score-references references.json` with `evidence-report`, or set
`options.stage4.score_references` in a study's `project.json`. Paths in project
configuration are relative to the project. New native review workspaces carry
this configuration in their checksum-bound local runtime. Changing its contents
invalidates reuse of the former result. No species/gene-specific reference is
hardcoded. If a reference is unavailable, B/D remain unavailable with reasons.

## B: local BLASTP similarity

Among retained HSPs to that fixed reference, choose the largest bit score, then
smallest E-value. Exact remaining ties use the canonical HSP-record hash; no
optimization by the resulting conservation points is performed.

`B = 25 × identity × min(model coverage, reference coverage)`

All three values are fractions. HSPs are not concatenated or summed. The exact
selected HSP is retained. A missing retained HSP is unavailable evidence, not an
invented measured zero: the saved search may have censored weak matches. A
measured identity/coverage of zero remains a measured zero.

## A: representation in the shared protein alignment

For the focal model, use other primary models in the same group from different
assemblies. Queries, special cases, excluded models and other models from the
focal assembly do not vote. At least two peer models are required. A shared
column contains a standard amino acid in at least `max(2, ceil(peers/2))` peers.

Let R be the focal model's standard residues, K the shared columns, and N the
focal standard residues within shared columns:

`A = 25 × min(N/R, N/K)`

The complete selected model supplies R; terminal gaps do not shorten that
model's native denominator. X/ambiguous residues are not standard amino acids.
Empty denominators or unavailable cohort rows produce NA. The report stores
peer IDs and the integer counts. The approved saved alignment is used without
rebuilding it.

## S: neighborhood conservation

The existing versioned [synteny method](SYNTENY_SCORE.md) supplies S or its
lower/upper bounds. It retains the fixed independent species frame and one-use
physical neighbor assignments. Unknown windows do not become absent neighbors.
An unavailable S retains the budget 0–25. This integration does not replace the
synteny formula or infer orthology from a high S.

## D: whole-chain structural similarity

Use a full-chain US-align comparison between exact selected-model and fixed
reference proteins:

`D = 25 × min(TM_model, TM_reference) × min(aligned/full_model, aligned/full_reference)`

Identical model/reference sequences do not supply an independent structural
comparison. Confident-residue (`plddt_ge70`) overlays remain available for viewing
and are not substituted for D. pLDDT is reported separately. Missing structures
or US-align measurements leave D unavailable; they are not zero-valued matches.

## Bounds and exports

The total lower bound adds measured B/A/D and the lower S bound. Its upper bound
adds 25 for each unavailable B/A/D component and the upper S bound. No component
budget is redistributed. These are missing-measurement bounds, not confidence
intervals. The heatmap displays the lower bound, with `*` for incomplete evidence;
when nothing has been assessed it displays NA. Cards show both endpoints and
component reasons. A fully assessed low score and an unavailable component are
different states.

Both native handoff and legacy checkpoint routes produce:

- `conservation_scores.json`: components, counts, references, fingerprints and reasons;
- `conservation_scores.tsv`: per-model components, bounds and availability;
- `final_table.tsv` / `special_cases.tsv`: the same scalar score fields;
- `project-report.html`: project-wide primary-model score matrix and model links;
- `project-conservation.tsv`: current primary model data across the study;
- `project-conservation-cells.tsv`: every displayed gene/assembly cell, including unavailable cases.

Reference sequences, selected protein/CDS, cohort/alignment, HSP measurements,
structural measurements, source checkpoint and scoring code are fingerprinted.
A current report never silently reuses a score after changed inputs or code.
Historical saved reports remain historical evidence and are not overwritten.
