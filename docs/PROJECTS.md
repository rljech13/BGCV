# Studies with arbitrary targets and assemblies

A study is a `project.json` file plus its `.gcf/` ledger. Inputs stay read-only.
Open `project-report.html` in the same folder as `project.json`. BGCV creates
the overview at initialization and refreshes it after project actions that
change the study. It links the current reports even when their files live in
the hidden ledger. Use `bgcv project report --project STUDY` to refresh it on demand.
The overview links its current TSVs under `project-exports/`. Each distinct
set of tables gets its own folder. Existing tables, including older copies in
the project root, stay intact.
References can represent a gene, a family or a reviewed copy group. Their
labels do not select different code paths.

```json
{
  "schema": "gene_context_project_v1",
  "workflow": "sequential_v2",
  "name": "My families",
  "genomes": "../inputs/genomes.tsv",
  "targets": [
    {"id": "family_a", "gene": "FAMILY_A", "query": "../inputs/a.faa", "query_type": "protein"},
    {"id": "family_b", "gene": "FAMILY_B", "query": "../inputs/b.cds.fna", "query_type": "cds"}
  ],
  "options": {"discover": {"threads": 4}},
  "execution": {"prepare-models": {"mode": "plan"}}
}
```

Paths are relative to `project.json`. Genome-manifest paths are relative to the
TSV. Query types are `protein`, `cds` and `dna`. Options use native CLI destination
names with underscores; unknown options fail validation. Input/output and
handoff paths are owned by the project, never arbitrary option overrides.
Global options can be overridden within a target's `options` object.
An attached discovery must match the target's query type and the checksums of
the query FASTA and any query metadata. If those inputs change, run discovery
again with `--new-attempt`. A final report becomes stale when its handoff,
scoring options, checked inputs or scoring implementation change. Refresh the
overview to see that status and build a new report with `--new-attempt`.

For annotations using chromosome names different from NCBI genomic FASTA
accessions, supply the matching official `assembly_report` in the genome TSV.
Discovery, model extraction and context review use its exact sequence-name,
GenBank, RefSeq and UCSC equivalences. The parsed annotation uses RefSeq
accessions when present, otherwise GenBank accessions; the genomic FASTA must
use that accession namespace. Original GFF/GTF files stay unchanged. Conflicting
aliases and coordinates outside the declared sequence length are rejected.
The report hash is retained with the annotation inputs and cache identity.

## Commands

| Command | Effect |
| --- | --- |
| `project init` | Create a new sequential configuration from target/genome TSV files; start no calculations. |
| `project validate` | Validate configured local inputs/options and attached seals. |
| `project plan --target ID --stage discover` | Plan discovery without running it. |
| `project run --target ID --stage discover` | Run discovery, then stop for locus review. |
| `project decisions --target ID --stage discover --file EXPORT` | Store exact exported locus decisions after native validation. |
| `project plan/run --target ID --stage prepare-models` | Plan/run annotation and Tiberius preparation after locus selection. |
| `project run --target ID --stage prepare-models --resume` | Resume the current interrupted local preparation from its verified checkpoint. |
| `project sync` | Register sealed results from the configured queue or from an interrupted project command. |
| `project attach --target ID --stage prepare-models --results CHECKPOINT` | Reference an existing sealed preparation checkpoint in place. |
| `project review --target ID` | Create the manuscript Stage 2 model/alignment/tree/context workspace from prepared models; run no prediction/alignment/folding. |
| `project review --target ID --app-out DIR` | Create or reuse that workspace and package the interactive launcher in a new directory. Requires a built or bundled launcher. |
| `project handoff --target ID --file Stage4-input.json` | Validate and retain the exact final model/context review export. |
| `project plan/run --target ID --stage report` | Build the manuscript Stage 3 evidence/scoring report from the accepted handoff, reusing its MSA/tree. |
| `project status/report` | Read state or refresh an offline target × stage overview. |

Every command above except `init` requires `--project PATH`. Plan/run also accept
`--target all`. `bgcv project run --stage compare-models` is deliberately rejected for new
projects: it is a retained technical checkpoint name, not the manuscript report stage.
The manuscript has three user stages; see [the code mapping](MANUSCRIPT_ALIGNMENT.md).
The public `prepare-models` command maps to the retained `stage2` engine/checkpoint key.

The model/alignment/tree page and subsequent synteny section preserve source comments
and warnings. Final outcomes and post-synteny reference approval are distinct.
A candidate checkbox never authorizes folding. Export preparation never submits
a Server job. Cached alignments/trees are reused only for the bound exact input.

## Existing data and revised decisions

`attach` references the original sealed checkpoint; `review` writes only a new
workspace under the study's `.gcf/`. Decisions and handoffs are content-addressed
objects. The same valid review/result is reused; `--new-attempt` explicitly
creates another while keeping history. Old review IDs and source choices are
not overwritten or inherited as new approvals.

For a Stage 2 result imported before exact Stage 1 selection matching was
available, record the original Stage 1 export, then reattach the same Stage 2
directory with `--new-attempt`. The ledger checks the sealed selection snapshot
against the recorded export and records the link without recalculation.

Handoff validation binds the source and alignment review IDs, all member
sequences/metadata, model decisions, genomic regions and neighbor
correspondences to the prepared workspace. The saved MSA/tree checksums and
sequence identities are checked. A changed review or selected handoff makes
an earlier final result stale. `project handoff` is repeated for the new export;
existing finals are retained and rebuilt only with `--new-attempt`.

To revise one model from its dossier, open the original editable app with
`bgcv review-workflow --app APP`. The dossier links to the exact model
and stage. The linked app saves new dossiers beside its checkpoints. To also
update the study ledger, export the new `Stage4-input.json` and register it with
`project handoff`. See [the portable review guide](REPORT_PORTABILITY.md#move-from-a-stage-3-model-back-to-the-editor).

Configurations without `workflow` retain [legacy behavior](PROJECTS_LEGACY.md).
Create a new sequential study and attach their existing preparation checkpoints
when adopting the current flow; do not relabel a live legacy ledger in place.

## Execution and dependencies

Preparation is plan-only by default. Set `execution.prepare-models.mode` to `local` for
explicit local computation, or configure `queue` with the existing deployment's
`entrypoint`, `root`, `source` and optional `python`. A queued source must match
the reviewed package. The tool creates no competing dispatcher. Live server
jobs and their pinned source stay untouched.

For a local preparation with a saved resume checkpoint, use `--resume` after
the process has stopped. If the run produced a sealed partial result, open it
from the project overview to inspect the available models and errors. Correct
the input or runtime and use `--new-attempt` to prepare a new result for final
review and scoring. Queued runs are managed by the configured queue.

The configured queue Python is invoked through its original environment path.
Do not replace a venv's `bin/python` with its resolved system-interpreter target;
that bypasses the environment's installed dependencies.

The study runner currently targets Linux/macOS; Windows users can run analysis
under WSL. Optional portable review launchers also support Windows. External
search/prediction tools and appropriate organism models are separate dependencies.

`examples/minimal/` contains two unrelated synthetic targets, two assemblies,
matching annotation and both protein/CDS queries. It is a discovery software
control. `tests/test_project_review.py` separately covers the current route
from prepared models through the final dossier using small fixtures.
