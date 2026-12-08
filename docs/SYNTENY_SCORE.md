# Versioned synteny score: joint-neighbor-gsc-v1

S measures support for conservation of the selected model's genomic
neighborhood against a pinned reference neighborhood and species frame. Its
maximum is 25. It is not a probability of orthology, gene presence or conserved
function. A neighboring gene inside the same conserved block can have a high
S; the target protein and coding model still require the other evidence.

## Fixed measurement

Automatic scoring chooses a reference for each focal model from the other
species in its panel. Candidates must be accepted primary loci with ten
calibrated coding neighbors on each flank. The closest candidate by path
length on the dated species tree is used. Exact distance ties are resolved by
species, assembly, and locus identifiers. The report and TSV identify the
chosen species and model. When no other eligible species is available, S is
reported as unavailable. Explicitly prepared evidence can pin a reference.

Within one calculation, the selected reference's 20 physical neighbors,
their redundancy weights W, and their positional evidence are fixed.
W sums to one. Similar reference copies share weight; they do not receive
independent full budgets. Alternative products of one physical gene are not
independent neighbors.

For model i, each allowed source/target neighbor pair supplies:

* Q: reciprocal sequence and independent-context support, from 0 to 1;
* l: Q multiplied by positional agreement, from 0 to Q.

The prepared evidence records the reciprocal-search, coverage, context and
position measurements. In the current preparation method, positional
agreement is the mean of presence, order/side, relative strand and effective
ordinal-distance terms. The score does not rerun BLAST or infer correspondence
from a gene name. The input preparation method and its source files are part
of provenance; changing them creates a new evidence version.

One physical source and one physical target may be used at most once in each
comparison. Correspondences are optimized jointly for the final score of the
card, not first for a local score and then for a different breadth objective.

Species weights v are calculated once, independently of all genes, from a
rooted ultrametric species tree using Gerstein–Sonnhammer–Chothia (GSC)
weighting. Descendant tips share each ancestral branch budget in proportion
to the branch mass already below them. This is the published GSC operation,
not equal division at every bifurcation and not fair-proportion weighting.
The weights sum to one and the focal species cannot confirm itself.

For each card:

```
S_i = 25 * max_joint sum_a W_a * l_i,a * B_i,a
B_i,a = sum_(j != species_i) v_j * Q_j,a / (1 - v_species_i)
```

The maximum ranges over the admissible one-use assignments in the focal
window and each comparison species. Different cards may select different
compatible paralog assignments. These are maximum compatible evidence, not
one accepted orthology mapping for the entire project. An exact MILP is used
for conflicting components; independent components have the same separable
objective and singleton components have a closed-form solution. Numerical
solver tolerances are separate from missing-data uncertainty.

## Species frame and sampling

The default frame builder obtains topology from OpenTree and published node
ages from TimeTree. A supplied independent rooted ultrametric species tree
can be used instead. A tree of the focal gene is never used to calibrate S.
TimeTree data are obtained in the user's own research cache and are not
distributed inside the tool. No ages are fabricated from node counts.
Unsupported splits or conflicting ages produce an explicit error.

The same frame applies to every gene in the project. It is fingerprinted and
reused; filtering a report or temporarily losing an observation does not
rebuild the denominator. `--refresh` explicitly creates a new frame version.
“Only birds” and “all vertebrates” are different comparison frames and their
scores must not be pooled as if they used the same calibration.

Duplicating an assembly of the same TaxID does not create another frame tip.
Distinct zero-distance duplicate witness tips share their original GSC budget.
Adding genuinely new evidence can change a score. An invariant number under
all possible changes of reference, species and assemblies would not measure
conservation.

## Missing data and freshness

An observed target window can contain fewer than ten genes on either flank.
S uses the full reference weight budget, with zero contribution from reference
genes that lack a supported match among the observed target neighbors.

An unknown comparison is `null`, not an empty array. An empty array means an
assessed window with no supported matching neighbors. Unknown comparisons
keep their frame weight. The scorer computes lower and upper bounds using
zero and maximum possible support at those positions. It returns a single
S only when the bounds agree. An unavailable focal window remains NA with
bounds 0–25. These bounds are not a statistical confidence interval and do
not establish biological absence.

Every output records fingerprints of its complete evidence packet, frame,
scoring implementation and declared source-file checksums. `synteny-check`
must pass before a saved number is reused or exported with changed inputs.
If source files changed, `synteny-score` exports no numerical values and exits
with an error; upstream neighbor evidence must be regenerated first.
Without declared external dependencies, freshness refers only to the
self-contained evidence snapshot, not to untracked original assemblies.

## Stability guarantees

With a fixed frame, reference weights, admissible graph and positional
coefficients:

* Removing or weakening positive matching evidence cannot increase S or
  either missing-data endpoint. Every feasible assignment has a nonnegative,
  monotone objective, and taking its maximum preserves that property.
* Exact repeated physical-pair records add no points. Conflicting metrics for
  one physical pair are rejected rather than combined into a fictitious hit.
* Renaming/reordering records does not change the mathematical optimum.
* A normalized peer-weight change from p to p' changes S by at most
  `25 * TV(p,p')`, where TV is half the summed absolute weight difference.
* Weakening all focal and witness qualities by a factor `(1-e)` changes S
  by the factor `(1-e)^2`. A single focal edge can lose at most
  `25 * W_a * e` points when its quality is reduced by at most e.

These statements do not claim invariance after changing assemblies,
rebuilding positional evidence, selecting a different reference or
redefining the study frame. Those are new scientific inputs and get new
fingerprints. Removing conflicting alternatives is also not the same as
weakening positive confirmation.

## Commands

Install from the tool's Git checkout, with its synteny optimizer:

```sh
python -m pip install '.[synteny]'
bgcv synteny-frame --taxa taxa.tsv --out frame.json
```

`taxa.tsv` has `name` and optional `id`, `taxid` columns. Without `--tree`,
species relationships and ages are retrieved automatically, once per frame.

Convert existing prepared reciprocal-neighbor exports without another search:

```sh
bgcv synteny-pack --traces prepared/traces.json \
  --models prepared/models.tsv --weights prepared/reference_weights.json \
  --panel MY_GENE --data-root prepared --out evidence.json
bgcv synteny-score --frame frame.json --evidence evidence.json \
  --data-root prepared --out scores.json
bgcv synteny-check --frame frame.json --evidence evidence.json \
  --data-root prepared --scores scores.json
```

The models TSV supplies `panel`, `model_id`, `species`, `reference`,
`available`, `complete_window` and, if multiple models exist for a species,
one selected `primary` witness. Model cards can still include alternatives.
`traces.json` maps model IDs to `raw.candidates`; `reference_weights.json`
maps panel IDs to their fixed `weights`. No gene names, taxonomic groups or
gene-specific coefficients are built into this scorer.

For a self-contained interchange packet:

```json
{
  "schema": "gcf_synteny_evidence_v1",
  "reference": {"id": "reference_model", "weights": {"neighbor_A": 1.0}},
  "witnesses": {
    "species_A": [],
    "species_B": [{"source_gene": "neighbor_A", "target_gene": "gene_B",
                   "supported_quality": 0.9, "placed_quality": 0.8}],
    "species_C": null
  },
  "models": [{"id": "candidate", "species": "species_A", "available": true,
              "candidates": [{"source_gene": "neighbor_A", "target_gene": "gene_A",
                              "supported_quality": 0.9, "placed_quality": 0.8}]}],
  "dependencies": []
}
```

## Published components

GSC: Gerstein, Sonnhammer & Chothia (1994), *J Mol Biol* 236:1067–1078;
also documented in [HMMER](https://eddylab.org/software/hmmer/CURRENT/Userguide.pdf).
Tree-based weighting assumptions and limitations are discussed by
[De Maio et al. (2021)](https://doi.org/10.1186/s12859-021-04183-8).
TimeTree: [Kumar et al. (2022)](https://doi.org/10.1093/molbev/msac174).
Specific neighboring genes are also used in
[Ensembl GOC](https://www.ensembl.org/info/genome/compara/Ortholog_qc_manual.html).
The combined S formula is this tool's operational measure. These citations
do not make it a published, calibrated orthology probability.

## Four-component report projection

`genecontext.synteny_projection.profile` combines a provenance-verified result
with BLASTP, alignment and structure contributions already expressed on their
25-point scales. It keeps each component's original budget. `earned` is the
confirmed lower bound. `lower` and `upper` include the retained missing-data
bounds; each missing other component contributes an interval0–25. An exact
zero is distinguishable from NA. An unassessed local S is NA, not a displayed
zero. `stale_inputs` is rejected before any total can be shown.

## Input preparation and optional bounds (schema v2)

`genecontext.synteny_inputs.prepare_window` emits equal `lower` and `upper`
edge lists for the observed neighbors by default. A short count describes
the available annotation. Explicit sensitivity analyses can use
`bound_unobserved=True` to create hypothetical extension slots. These slots
share physical target IDs across source genes, so one slot can supply at most
one match. Those bounds apply to the given annotation and searches.

Self calibration uses an entire uniformly unmasked (`-seg no`) self matrix via
`self_calibration_command`. Cross-species homology searches retain their own
settings. Exact protein diagonals are preserved separately when products are
collapsed to physical genes. Missing target self calibration leaves the
sequence, order and strand terms usable, with zero contribution from the
distance term in the observed score. The optional bounded calculation can
bracket that term. An uncalibrated reference cannot supply the fixed W budget.

`gcf_synteny_evidence_v2` accepts a witness as either a legacy edge list, `null`,
or `{"lower": [...], "upper": [...]}`. A model uses `candidates` and optional
`upper_candidates`. Each upper list must contain and dominate every observed
lower edge. `partial_species` identifies uncertain witness presence; uncertainty
only in a witness's positional P does not make its Q unknown. A locally bounded
model remains available and reports endpoints even when they do not agree.

`synteny-pack --witnesses approved_loci.json` permits an independently verified
genomic comparator without requiring an accepted primary protein. Each catalogue
record provides `species`, `assembly`, `locus_id`, `locus_verified: true`,
`verification: {"source": "review.json", "sha256": "..."}`, and `bounds`.
Proof sources must exist under `--data-root` and match their checksums; they
become tracked dependencies. Conflicting verified loci are rejected. Rejected
or unverified loci are not silently promoted. Omitting this option retains the
primary-model witness policy. `raw.lower`/`raw.upper` in a prepared trace are
used in place of the legacy `raw.candidates` list when present.

An `assessed_max` budget is a diagnostic, not proof that all measurements are
exact: local geometry can still be bounded with all comparator mass available.
Report projections must retain the `partial` status as well as endpoints.

`assessed_max` includes25 for an exact S; for a locally available partial S it
includes25 times the known independent comparator mass, and for an unavailable
local window it includes0. This field is diagnostic and is never a denominator
for rescaling a partial total. Heatmap numbers/colors use lower bounds with an
incomplete marker, while cards and machine-readable exports retain endpoints.
Gene-tree review remains separate and is not added as a fifth contribution.

## Automatic Stage 3 integration

Both reviewed Stage 2 handoffs and legacy Stage 3 checkpoints now call the same
`genecontext.synteny_auto` preparation before Stage 3 writes its tables and seal.
Managed projects automatically pass their dataset manifest and use a shared
project cache. A direct command supplies the same manifest used upstream:

```sh
bgcv report --handoff Stage4-input.json --genomes genomes.tsv --out Stage4
```

`genomes.tsv` uses the existing dataset format: `genome_id`, scientific `species`,
optional `taxid`, and matching `gff3`/GTF plus `protein` (or CDS/genomic FASTA from
which the established parser derives products). Paths are relative to the TSV.
The default obtains and pins OpenTree/TimeTree relationships for the **whole
dataset**, once, independently of the panel. `--synteny-frame` accepts an existing
frame; `--synteny-species-tree` accepts an independently rooted ultrametric
Newick whose tip labels exactly equal scientific species names. A gene tree or
`--species-tree` used by the separate gene-tree review is not reused for S.
`--synteny-offline` prohibits new relationship requests. Failed resolution or
missing ages remain explicit unavailability. No manual groups or per-gene
coefficients are introduced.

The preparer takes up to ten physical coding genes per side, outside the focal
interval. A neighbor without an unambiguous usable product leaves an unknown
slot; the preparer does not skip it and fill the quota with a farther gene.
Every supplied protein remains a full-proteome competitor, even if its locus is
unresolved. Exact full-sequence aliases inherit only unambiguous annotation
bindings. The first search uses a representative product; every reported local
best-per-gene candidate receives its own subject-specific reverse search.
Self calibration is uniformly unmasked. Same-assembly gene identity is resolved
by physical IDs and still receives positional assessment and independent
other-species breadth.

Reference selection requires an accepted primary locus with all twenty usable
neighbors and valid calibration. The closest eligible species on the dated
species tree is used, with ties resolved by species, assembly and locus IDs.
The resulting ID, fixed W and selection rule are saved in the packet. The rule
uses no S or target-protein similarity. A new dataset/annotation can select a
new reference, which is a new measurement; cross-reference invariance is not
claimed. A panel without an eligible reference remains NA. Several accepted
physical loci in one species leave that comparator ambiguous; no maximum-S
locus is silently promoted.

Cache keys include source hashes, preparation code, query IDs, executable hashes
and parameters. Cached raw files are checked by SHA before reuse. Original
inputs are hashed again on a new calculation. Each output includes
`synteny/summary.json`, frame, source fingerprints, search provenance, per-panel
prepared evidence and verified score files. The portable output has no raw
proteomes or databases and requires no original paths to display. Reusing a
managed result checks its score implementation/preparation identity; dataset
changes are also included in the project's run identity. Use a new output
folder for changed calculations; checkpoints and reviewer choices are retained.

Rows and TSV exports expose `synteny_S`, `synteny_lower`, `synteny_upper` and
`synteny_score_status`. A short target window alone yields one observed S.
The report can also display archived intervals or reasons for unavailable
measurements. Automatic S and manually reviewed anchors are separate evidence.
`--synteny-mode none` explicitly disables
this component; default is `auto`. Missing input files/tools or independent
species data never silently become measured zero. BLAST+ (`blastp`,
`makeblastdb`) is required; SciPy is installed with the Python package.

For an independent replay from an already accepted coordinate table:

```sh
bgcv synteny-auto --models selected_models.tsv --genomes genomes.tsv \
  --out synteny_run --threads 2
```

The models TSV supplies `model_id`, `group`, `genome_id`, `contig`, zero-based
half-open `start`, `end`, and `strand`. `classification` is `primary_target` or
`special_case` (default: primary target). The table represents already selected
loci; this command does not approve a locus merely because it has a gene name.

The native in-session Stage4 button also consumes a sealed local runtime configuration prepared by the project. Its result identity includes current input/tool/code hashes, so changed inputs get a different result. A cold native generation has a six-hour process limit; warm runs reuse verified search caches. Old reports and reviewer choices remain retained. Runtime configuration is local execution metadata, not a biological decision.

If annotation sequence names differ from selected-model accessions, the optional
`assembly_report` column supplies an official NCBI assembly report. A uniquely
assembly-matched `*_assembly_report.txt` beside the GFF/proteome/genome is also
discovered automatically. Sequence-name, GenBank, RefSeq and UCSC aliases are
matched only through its explicit rows; chromosome prefixes are never guessed.
The report is fingerprinted, ambiguous mappings are rejected, and annotated
bounds are checked against reported sequence lengths. This handles, for example,
a published numeric chromosome name and its accession without gene-specific
exceptions.

A shared protein accession explicitly attached by GFF to primary and alternative
assembly loci is available at each annotated location. The loader creates
locus-specific internal search records, preserving both physical-gene competitors
and recording their original product IDs. It never merges those loci. An unbound
FASTA alias matching several loci stays unresolved. This separates known product
availability from ambiguous homology assignment; the latter remains subject to
context support and one-use constraints. Miscellaneous multipart
`sequence_feature` records are excluded from the gene hierarchy, while repeated
structural gene/transcript IDs remain validation errors. A rejected source
catalogue is reported in input diagnostics and keeps its comparator budget
unknown rather than aborting every other species or supplying a false zero.
