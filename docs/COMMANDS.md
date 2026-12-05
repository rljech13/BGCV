# BGCV names and commands

Product: **Batch Gene Conservation Visualizer (BGCV)**. Python distribution:
`batch-gene-conservation-visualizer`. Launch with `bgcv` or `python -m bgcv`.
The GitHub URL is retained so existing source links continue to work.

## One workflow, three stages

| Public stage | Direct commands | Study command |
| --- | --- | --- |
| 1 — discover and select loci | `bgcv discover`, `bgcv select-loci` | `bgcv project run --project STUDY --target ID --stage discover` |
| 2 — prepare models and review models/alignment/tree/synteny | `bgcv prepare-models`, `bgcv review` | `bgcv project run --project STUDY --target ID --stage prepare-models`, then `bgcv project review --project STUDY --target ID` |
| 3 — evidence report and conservation score | `bgcv report` | `bgcv project handoff --project STUDY --target ID --file EXPORT.json`, then `bgcv project run --project STUDY --target ID --stage report` |

`bgcv project report --project STUDY` refreshes the study overview; `bgcv report`
builds one final evidence report. Opening either page starts no scientific job.
For a stopped local preparation with a saved checkpoint, add `--resume` to
`bgcv project run --project STUDY --target ID --stage prepare-models`. Add
`--app-out DIR` to `bgcv project review` to package the interactive review.

Project configuration uses those same step names:

```json
{
  "options": {
    "discover": {"threads": 4},
    "prepare-models": {"protein_db": "inputs/protein-db"},
    "report": {"score_references": "references.json"}
  },
  "execution": {"prepare-models": {"mode": "plan"}}
}
```

This is a fragment to add to a complete `project.json`; see [PROJECTS.md](PROJECTS.md).
No automatic change to an existing configuration, ledger or checkpoint occurs.
Supplying both public and old names for the same step in one options map is an
error: the tool never silently chooses one conflicting configuration.

## Migrating older command lines

| Preferred command after `bgcv` | Removed older command |
| --- | --- |
| `discover` | `stage1` |
| `discovery-context` | `stage1-context` |
| `discovery-report` | `stage1-report` |
| `filter-loci` | `stage1-filter` |
| `limit-loci` | `stage1-limit` |
| `select-loci` | `stage1-select` |
| `prepare-protein-database` | `prepare-stage2-db` |
| `prepare-models` | `stage2` |
| `plan-models` | `stage2-plan` |
| `models-report` | `stage2-report` |
| `check-models` | `stage2-quality` |
| `reconstruct-models` | `stage2-reconstruct` |
| `reidentify-models` | `stage2-reidentify` |
| `review` | `model-review` |
| `compare-models` | `stage3` |
| `comparison-report` | `stage3-report` |
| `finalize-models` | `stage3-finalize` |
| `report` | `stage4`, `evidence-report` |
| `structure-viewer` | `stage4-viewer` |

The old `gene-context` executable, `python -m genecontext`, numeric `stage1`–`stage4`
commands, `model-review` and `evidence-report` are removed. Rewrite older command
lines using this table. The same applies to `project --stage`: use `discover`,
`prepare-models` or `report`, not a numeric checkpoint key.

The additional diagnostic operations use `quick-run`, `diagnose`,
`compare-contexts`, `realign` and `tree-diagnostics`. Source/checkpoint import
helpers use `search-loci`, `import-loci`, `prepare-contexts`, `import-contexts`
and `compare-contexts-reviewed`. Their older command names are not registered.
`compare-models` is part of Stage 2 and is only a separate project step when
working with an imported comparison checkpoint. New studies use `project review`
and `project handoff`.

The implementation package `genecontext`, `gene_context_project_v1` and other
schema IDs, stored `stage1`–`stage4` keys, `.gcf` ledgers, existing cache paths,
environment variables and saved filenames are compatibility identifiers. Their
preservation prevents a naming update from invalidating or losing research data.
Earlier distribution metadata used `gene-context-finder`; the current
distribution has the BGCV name, with only the `bgcv` command entry point.

For direct scoring against fixed project references, use
`bgcv report --scoring-standard standard.json`.
Add `--scoring-evidence measurements.json` to reuse measurements from a finished
manual review. `score-reference-frame`, `score-synteny` and `score-standard`
freeze the reference frame, aggregate directed synteny measurements and build
the scoring standard. [Scoring and input formats](CONSERVATION_SCORE.md).

Scientific helper names such as `synteny-auto`, `tree-review`, `structure-fetch`
and `af3-import` are unchanged. `bgcv --help` and `bgcv COMMAND --help` describe
their required inputs. Renaming does not change B/A/S/D formulas or approvals.

Install this renamed distribution in a fresh virtual environment, following
[CONTRIBUTING.md](../CONTRIBUTING.md). Do not install it alongside the earlier
`gene-context-finder` distribution in one environment: both contain the same
internal scientific package. Older environments remain separate from saved
project data; BGCV can read that data without retaining the old executable.
