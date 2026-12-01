"""Public command names mapped to stable scientific checkpoint operations."""

COMMAND_NAMES = {
    'run': 'quick-run',
    'analyze': 'diagnose',
    'compare': 'compare-contexts',
    'align': 'realign',
    'search': 'search-loci',
    'review-search': 'import-loci',
    'contexts': 'prepare-contexts',
    'review-contexts': 'import-contexts',
    'compare-reviewed': 'compare-contexts-reviewed',
    'tree-assess': 'tree-diagnostics',
    'stage1': 'discover',
    'stage1-context': 'discovery-context',
    'stage1-report': 'discovery-report',
    'stage1-filter': 'filter-loci',
    'stage1-limit': 'limit-loci',
    'stage1-select': 'select-loci',
    'prepare-stage2-db': 'prepare-protein-database',
    'stage2': 'prepare-models',
    'stage2-plan': 'plan-models',
    'stage2-report': 'models-report',
    'stage2-quality': 'check-models',
    'stage2-reconstruct': 'reconstruct-models',
    'stage2-reidentify': 'reidentify-models',
    'model-review': 'review',
    'stage3': 'compare-models',
    'stage3-report': 'comparison-report',
    'stage3-finalize': 'finalize-models',
    'stage4': 'report',
    'stage4-viewer': 'structure-viewer',
}
INTERNAL_COMMANDS = {public: internal for internal, public in COMMAND_NAMES.items()}

STUDY_STEPS = {
    'discover': 'stage1',
    'prepare-models': 'stage2',
    'compare-models': 'stage3',  # Legacy study route only; part of public Stage 2.
    'report': 'stage4',
}
PUBLIC_STAGES = {'stage1': 1, 'stage2': 2, 'stage3': 2, 'stage4': 3}


def internal_stage(value):
    """Accept public names and unchanged historical numeric checkpoint keys."""
    if value in PUBLIC_STAGES:
        return value
    if value in STUDY_STEPS:
        return STUDY_STEPS[value]
    raise ValueError('Unknown study step: '+str(value))


def stage_options(value):
    """Normalize configuration aliases without rewriting a saved input file."""
    if not isinstance(value, dict):
        raise ValueError('Options must map BGCV study steps to option objects')
    result = {}
    for name, options in value.items():
        key = internal_stage(name)
        if key in result:
            raise ValueError('Duplicate names for the same study step: '+key)
        result[key] = options
    return result
