# BGCV conservation scoring

Stage 3 evaluates the coding models retained during manual review. It exports
four contributions of up to 25 points and their sum on a fixed 0–100 scale.
Tree review and comments accompany the score as qualitative evidence.

## Scoring with fixed project references

The scoring standard fixes the reference protein for each group, the alignment
species weights and the synteny reference loci. Create it with
`bgcv score-standard --frame frame.json --inputs inputs.json --out standard.json`.
The input specifies `name`, `version`, `reference_by_group`, `reference_sequences`,
`species_weights` and `preparation_fingerprint`. An optional
`reference_structure_sha256` mapping pins the reference structures. Use
`bgcv score-reference-frame` to build a frame from verified query sources or
explicitly selected reference assemblies.

- **B, sequence similarity.** Take the highest-bit-score BLASTP HSP to the
  group's declared reference protein. Multiply amino acid identity by the
  smaller of the model and reference coverage fractions. The pairwise search
  uses `-evalue 1e-6 -max_hsps 1 -seg yes -comp_based_stats 2`.
- **A, alignment coverage.** Use the saved alignment with one primary model
  per other species. Normalize the fixed species weights over the peers
  present. For each column, compute the weighted fraction of peers with a
  standard residue. Divide the occupancy summed at focal residues by the focal
  residue count plus the occupancy summed at focal gaps.
- **S, synteny.** Compare up to ten flanking coding genes per side with the
  fixed reference loci. Neighbor assignments are one to one and weighted by
  match quality and placement. Take the weighted mean of the designated
  comparisons, excluding the target species. S is unavailable when a required
  comparison cannot be resolved.
- **D, structure.** Multiply the smaller of the two full-length-normalized
  TM-scores by the smaller aligned fraction of the two full chains. The
  compared structures must match the exact selected and declared reference
  proteins. An exact full-sequence reference match receives the maximum D by reference
  identity, recorded as its own evidence source.

Each measurement is a fraction between 0 and 1. Multiplying by 25 converts it
directly to points. The reported sum is independent of the distribution of
measurements on other models.

### Scoring a verified terminal flank

For a target near a verified telomere, a shorter observed flank can
contribute against the full reference neighborhood. In the scored frame's
`component_contract.verified_target_ends`, record the curated verification of
the gap-free interval between the chromosome end and the locus. Each entry
specifies `genome_id`, `contig`, `side` (`left` or `right` in native sequence
coordinates), zero-based half-open `start` and `end`, `gff3_sha256`, and
`interval_fasta_sha256` of the verified interval FASTA. The assembly report must provide
the chromosome length. BGCV checks interval coordinates and annotation identity
and retains the witness in directed scoring evidence. Each short flank needs
a matching witness. Windows with unresolved annotated neighbors remain incomplete.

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
- `components` contains raw `B`, `A` and `D`. Each is a number or `null` with a
  corresponding string in `reasons`.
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
provenance in JSON and the per-model scores and assessed maximum in TSV.

## Reports without a project standard

Reports without fixed project references use the reference and alignment rules
below. They use the same 25-point budgets and direct aggregation.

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

The versioned [synteny method](SYNTENY_SCORE.md) supplies a measured S when the
required neighborhood comparisons are available. The report shows NA for
unresolved S and preserves the existing neighbor-assignment rules.

## D: whole-chain structural similarity

Use a full-chain US-align comparison between exact selected-model and fixed
reference proteins:

`D = 25 × min(TM_model, TM_reference) × min(aligned/full_model, aligned/full_reference)`

An exact full-sequence reference match receives 25 structural points by
reference identity. The report and TSV label this evidence source. Confident-residue (`plddt_ge70`) overlays remain available for viewing
and are not substituted for D. pLDDT is reported separately. Missing structures
or US-align measurements leave D unavailable; they are not zero-valued matches.

## Totals and exports

Add the measured B/A/S/D points with a fixed budget of 25 per component.
The assessed maximum is 25 times the number of available components.
A measured zero contributes zero points and counts as available. The heatmap
uses an asterisk for incomplete evidence and shows NA when no component
is available. Model cards list the scores and reasons for missing values.

Both native handoff and legacy checkpoint routes produce:

- `conservation_scores.json`: components, counts, references, fingerprints and reasons;
- `conservation_scores.tsv`: per-model components, scores and availability;
- `final_table.tsv` / `special_cases.tsv`: the same scalar score fields;
- `project-report.html`: project-wide primary-model score matrix and model links;
- `project-exports/<export>/project-conservation.tsv`: current primary model data across the study;
- `project-exports/<export>/project-conservation-cells.tsv`: every displayed gene/assembly cell, including unavailable cases.

The overview links the current export. Reports marked stale do not contribute
scores to the current matrix or TSV.

Reference sequences, selected protein/CDS, cohort/alignment, HSP measurements,
structural measurements, source checkpoint and scoring code are fingerprinted.
A current report never silently reuses a score after changed inputs or code.
Historical saved reports remain historical evidence and are not overwritten.
