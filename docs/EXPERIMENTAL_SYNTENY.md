# Species-tree balancing and anchor consensus: experimental contract

Status: the reusable implementation is `genecontext.experimental_synteny`; the standard report scorer and CLI have not been switched to it. This is an experiment, not an adopted scoring protocol. There are no gene names, named taxonomic ranks, or species-specific constants in the module.

## Project inputs

A balanced analysis requires an explicit, independently rooted **species tree**, shared by all gene panels. It may be uploaded or fetched by a separately recorded provider adapter. The frozen Newick file and provenance remain mandatory calculation inputs in either case. Gene trees are not substituted for it. Existing taxonomy TSV files are taxonomic scaffolds, a different declared source type; they are not silently promoted to an independent phylogeny.

Use a UTF-8 `.nwk` or `.newick` file containing exactly one semicolon-terminated Newick tree. Tips have unique, nonempty species IDs, matched exactly to a species mapping. Single-quoted labels with spaces are accepted. Underscores are literal characters, not automatically converted to spaces. Internal labels are optional. Polytomies are allowed; unary nodes are suppressed, zero-length internal edges collapsed. Invalid, negative or nonfinite branch lengths are rejected. This topology-only experiment does not use positive branch lengths, and needs neither dates nor invented unit branch lengths.

Example:

```newick
(((Gallus_gallus,Coturnix_japonica),Anas_platyrhynchos)birds,Homo_sapiens);
```

Recommended mapping TSV columns:

```tsv
assembly_id	species_id	species
chicken_assembly	Gallus_gallus	Gallus gallus
quail_assembly	Coturnix_japonica	Coturnix japonica
duck_assembly	Anas_platyrhynchos	Anas platyrhynchos
human_assembly	Homo_sapiens	Homo sapiens
```

Every compared species and reference must be represented. Different assemblies of one biological species map to the same species tip, never to independent tips; upstream evidence must be reduced to one primary comparison per species. Unmapped species, duplicate tips, ambiguous mappings or an unconfirmed root stop this balanced calculation with an explicit error. Newick punctuation cannot establish biological rooting: record `rooted: true`, the source and the root basis separately. Do not automatically reroot by the gene-tree outgroup.

One project-level focus clade is declared by a list of species IDs (or a resolved node in a future UI), then validated as the full descendant set of their MRCA. In the PGC study this is the seven birds. It is not redefined by the per-gene human/chicken/reptile reference. All other groups and weights are derived from the supplied hierarchy. The calculation needs no manually selected anchor, branch, taxonomic rank or group per gene.

The input manifest should record the Newick SHA-256, source URL or citation, source version (or an explicit user-supplied version), root basis, mapping SHA-256, focus IDs, weighting method, focus/external allocation, anchor aggregation method, missing-data policy and software hash. The experiment stores these in `experiment_config.json`, `tree_fetch_receipt.json` and the results receipt; a production CLI manifest is not implemented yet.

## Weighting and missing groups

At each node, divide its weight equally among its represented child lineages. Thus a dense cluster shares its lineage's mass; a close species contributes positively without receiving an independent full group budget. The basic topology-weighting principle has a published precedent in Robinson et al. (1998), *Sensitivity of the Relative-Rate Test to Taxonomic Sampling*, doi:10.1093/oxfordjournals.molbev.a026016, Weighting Scheme, p.1093. The present use for synteny, fixed project-tree weights, focal exclusion and focus/external mixture are adaptations, not the published relative-rate test.

Compute base weights on the frozen project tree separately for the focus and external taxa. For each panel and focal model, exclude the focal species and the reference's self-comparison. Missing/incomplete neighborhoods do not become zero recovery. Renormalize within an assessable block and report how much of its original tree mass is represented. If a block with positive allocated weight has no independent assessable species, the proposed combined S is NA; other available evidence remains accessible. A panel must not be silently pruned and presented as if all intended lineages were assessed.

The experiment compares global focus fractions 0.5, 0.75 and 1.0. These are shared sensitivity settings, not fitted optimal values. The main factorial comparison uses 0.5 for both uniform-within-block and tree-weighted controls to separate within-group balancing from the focus allocation.

Without an explicit tree, pairwise neighborhood evidence can still be shown. No tree-balanced S should be silently calculated from a hidden default tree. Optional automatic retrieval must produce the same frozen file, mapping and provenance as an upload.

## One or several anchors

For each recovered reference neighbor j, use the existing 10-point anchor prevalence plus 10-point ordered-neighborhood rule, removing j from its own context denominator. The focal model must actually retain j to earn its anchor contribution. The reference model's context is a weighted mean of independent comparison species.

Compare: the single best anchor; the three strongest prevalence-ranked anchors, retaining all ties at the boundary; and all positive-support anchors. Consensus is a prevalence-weighted mean of those single-anchor scores. The three-anchor target is one global experimental setting, not a value tuned for each gene. Ties may make the actual count larger than three. All-neighbor consensus has a broader biological meaning than evidence from the best anchor; reduced sampling variation alone does not validate it as a measure of model correctness.

Current and experimental scales are compared as S on a 0–25 scale. B/A/structure stay fixed in counterfactual totals. Incomplete AF keeps its original assessed maximum. The method is descriptive support conditional on references, input completeness and the chosen species topology, not an orthology probability or a validated universal conservation metric.

## Fixed recursive caps from a chosen scope root

A second experimental mode uses `recursive_caps` and `capped_anchor_consensus`.
It contains no focus/external allocation fraction. Supply either the complete
project tree or a validated focus subtree. Each node divides its budget equally
among child subtrees, recursively.

Remove only structurally ineligible comparisons (the focal species and the
reference's own self-comparison) before allocating caps. Allocate over all
remaining planned species in the scope. Then mask species lacking usable panel
evidence, retaining their caps as unspent; never prune them to increase the
weights of observed species. These role exclusions and missing observations
are distinct and are both recorded.

The returned S has `synteny_earned`, `assessed_maximum`, and `complete`. For a
nonreference model, the directly inspected ordered neighborhood can supply its
10 native points even if the independent comparison budget is incomplete. The
anchor's assessable maximum is 10 times represented cap mass. For the reference
model, both components depend on independent comparison context. Multiply by
25/20 as before. Partial earned points must not be presented as a complete
25-point conservation estimate, rescaled to 25, or interpreted as evidence of
biological absence. An actual focal neighborhood that is incomplete stays NA.
With no supported independent anchor, retain the full directly inspected
neighborhood context rather than removing an arbitrary neighbor.

This scope selection is project-level, shared across genes; no named group or
per-gene coefficient is needed. Root choice has large consequences. A sparse
basal lineage can receive half the whole-tree budget, even while a densely
nested focal group collectively receives very little. The bird-rooted and
whole-cohort-rooted values answer different questions and should remain
separately labelled.
