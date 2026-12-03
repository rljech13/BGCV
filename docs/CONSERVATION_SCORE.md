# BGCV conservation scoring

The Stage 3 evidence report evaluates the coding models retained during manual
review. It exports four contributions on a 25-point scale and an overall
0–100 interval. Tree review and comments accompany the score as qualitative
evidence.

## Calibrated score

A frozen standard specifies the measurement definitions, reference protein for
each group, alignment species weights, the synteny reference frame and the
calibration records. The standard is built once with
`bgcv score-standard --frame frame.json --calibration-input calibration.json --out standard.json`.
Use `bgcv score-reference-frame` to extract the frame from verified query
provenance in a sealed Stage 1 checkpoint, combine frames from multiple groups,
or record explicitly selected reference assemblies. The standard fingerprint
changes if the measurements, weights or reference frame change.

- **B, sequence similarity.** Take the highest-bit-score BLASTP HSP to the
  group's declared reference protein. Multiply its amino acid identity
  fraction by the smaller of the model and reference coverage fractions.
  The pairwise search uses `-evalue 1e-6 -max_hsps 1 -seg yes -comp_based_stats 2`.
- **A, alignment.** In the saved alignment, use one primary model per species
  with fixed species weights. Exclude the focal species. For each column,
  estimate the weighted fraction of peers with a residue. The soft Jaccard
  score is the occupancy summed at focal residues divided by the focal
  residue count plus occupancy summed at focal gaps. Missing species widen
  the occupancy bounds.
- **S, synteny.** Measure the conservation of local neighborhoods against
  pinned loci from the original query genomes. The raw measurement uses up
  to ten flanking coding genes per side and a one-to-one assignment of
  neighbors, weighted by match quality and placement. The reference frame
  combines directed measurements with fixed genome weights and excludes
  the target species. Missing comparisons contribute uncertainty. If a
  reference genome has multiple eligible loci, the interval spans the
  possible comparisons. A custom reference frame has its own fingerprint.
- **D, structure.** Multiply the smaller of the two full-length-normalized
  TM-scores by the smaller aligned fraction of the two full chains. The
  compared structures must match the selected and declared reference protein
  sequences. Identical model and reference sequences provide no independent
  D comparison.

Each raw component lies between 0 and 1. BGCV maps each component to its
position in the frozen weighted reference distribution. Each calibration group
has equal weight, divided among its models. The standard records any smoothing
bandwidths. A component contributes 25 times its calibrated value, and the
overall interval sums the four lower and four upper contributions. Bounds
describe uncertainty from available evidence and calibration inputs. The
optional overall reference percentile is a separate quantity. The score
compares evidence within the specified standard.

### Run from verified manual review

```sh
bgcv report --handoff review.json --out evidence-report \
  --scoring-standard standard.json --scoring-evidence measurements.json
```

The handoff supplies the approved models and saved alignment and tree.
`--scoring-evidence` reuses saved raw B/A/S/D measurements with a matching
standard. The export gives every retained model a record keyed by model ID:

- `model_identity` contains `group`, `genome_id`, `contig`, `start`, `end`,
  `strand` and `protein_sha256`, using zero-based half-open coordinates.
- `components` contains raw `B`, `A` and `D`. Each is a number, a two-element
  interval, or `null` with a corresponding string in `reasons`.
- `synteny` contains `model_identity` (the same fields except `group`),
  `reference_frame_fingerprint`, `preparation_fingerprint` and
  `directed_evidence`. Each directed row identifies the reference locus by
  `reference_id` and `locus_fingerprint`, with an `S` measurement and a reason
  when unavailable.

The top-level JSON fields are `schema` (value `bgcv_scoring_evidence_v1`),
`standard_fingerprint` and `models`. The input file contains raw measurements
on the declared scale. Model identities and reference fingerprints are checked
before exports are sealed.

For a new analysis, omit `--scoring-evidence` and provide the datasets for
scoring with `--scoring-genomes` if they include query-source assemblies outside
the discovery manifest. Managed projects can set `scoring_standard`,
`scoring_evidence` or `scoring_genomes` under `options.report`; paths are
relative to the project. The output records the standard and measurement
provenance in JSON, with per-model bounds in TSV.

## Direct score

Projects without a calibrated standard use the direct score described below.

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
`--score-references references.json` with `bgcv report`, or set
`options.report.score_references` in a study's `project.json`. Paths in project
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
