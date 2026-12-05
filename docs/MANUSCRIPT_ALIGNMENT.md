# Manuscript and code contract

Source: working Google Doc `16FeRTJHZsTovQ1qh6Xo5IEt0JLy9xogXa-Y4wJtsLLQ`,
read on 2026-12-01. The table records the implementation contract for that
manuscript draft. For the scoring rules in the current tool, see
[BGCV conservation scoring](CONSERVATION_SCORE.md).

| Current manuscript | Implementation |
| --- | --- |
| Stage 1: candidate-locus discovery | Existing `stage1`, explicit locus choices and seals |
| Stage 2: coding models, alignment, tree and synteny | Existing preparation/review and context/final-choice steps; legacy stage2/stage3 checkpoint keys retained |
| Stage 3: evidence report and scoring | `bgcv report` (internal checkpoint key `stage4`), both source routes |
| Four components, 25 each | Shared `conservation.py` plus existing versioned S; no T component |
| BLASTP fixed panel reference, largest bit score and E-value tie break | Exact retained HSP selection; unavailable reference/HSP remains NA |
| Shared MSA columns voted by other primary assemblies | Query/special/excluded/focal-assembly rows do not vote; at least two peers |
| Whole-chain US-align structural score | Full-chain only for D; pLDDT-filtered overlay is a separate display |
| Missing-data bounds, fixed 0–100 heatmap | Per-model score profile, cards, TSV/JSON and project matrix |
| Gene tree status and comments | Preserved separately; approving a tree cannot increase B/A/S/D |
| Reproducible inputs and code | Score/reference/code fingerprints and unchanged checkpoint seals |

The public interface uses three stages. Saved checkpoint/schema names remain readable for prior analyses. Older CLI
spellings are removed; see COMMANDS.md for migration. A technical key `stage4` in a project or
handoff is not an additional scientific stage. No historical run is renumbered,
rewritten or automatically approved. Large-scale recalibration/percentile ideas
being discussed elsewhere have not been adopted here.

The current manuscript's plain-text Methods has no full S formula paragraph;
the implementation retains `joint-neighbor-gsc-v1`, documented in
`SYNTENY_SCORE.md`, rather than inventing a replacement. The existing source
audit also identified 21 historical A values whose peer sets included an
excluded lamprey. New calculations follow the stated primary-cohort definition;
this code task does not silently rewrite the study heatmap or article numbers.

The paper's historical program versions and study inventory are provenance for
those analyses, not runtime restrictions or hardcoded species/gene lists in the
distributed tool. Source availability and an eventual public service are
separate from manuscript method validation.
