from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

from . import APP_NAME, __version__
from .naming import COMMAND_NAMES, INTERNAL_COMMANDS
from .download import run_download
from .alignment import realign
from .pipeline import run
from .tools import tool_versions
from .context_reference import DEFAULT_CACHE
from .tiberius_backend import DEFAULT_PREDICTOR_CACHE, MODELS


def fraction(value):
    value = float(value)
    if not 0 < value <= 1:
        raise argparse.ArgumentTypeError("must be >0 and <=1")
    return value


def positive(value):
    value = int(value)
    if value < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return value


def nonnegative(value):
    value = int(value)
    if value < 0:
        raise argparse.ArgumentTypeError("must be >=0")
    return value


def neighbor_limit(value):
    value = positive(value)
    if value > 10:
        raise argparse.ArgumentTypeError("must be between 1 and 10 genes per side")
    return value


def candidate_limit(value):
    value = positive(value)
    if value > 20:
        raise argparse.ArgumentTypeError('must be between 1 and 20 loci per gene per assembly')
    return value


def comparison_options(command):
    command.add_argument("--context-mode", choices=["predict", "annotation"], default="predict",
                         help="predict: predict genes in every window, then identify proteins; annotation: legacy GFF3/reference-supported contexts")
    command.add_argument("--augustus-species", help="AUGUSTUS trained species model; genome TSV augustus_species values override this default")
    predictor_options(command)
    command.add_argument("--offline", action="store_true", help="Require local model/reference caches; do not download missing files")
    command.add_argument("--include-partial", action="store_true",
                         help="Also compare clean partial coding models; disrupted models stay excluded")
    command.add_argument("--window", type=nonnegative, default=50000,
                         help="Context DNA on each side of the gene/model (bp)")
    command.add_argument("--dna-engine", choices=["blastn", "lastz"], default="blastn")
    command.add_argument("--context-proteins", help="Optional naming reference proteins for predicted context genes")
    command.add_argument("--context-reference", choices=["auto", "swissprot", "none"], default="swissprot",
                         help="auto: use Swiss-Prot if no local context proteins exist; swissprot: always add it; none: only local naming references")
    command.add_argument("--reference-cache", default=DEFAULT_CACHE,
                         help="Reusable Swiss-Prot cache; an existing release is pinned and reused offline")
    command.add_argument("--query-groups", help="Optional TSV: query, group; combine references of one target")
    command.add_argument("--select-loci", help="Optional TSV: group, genome_id, model_id; override ranked candidates")
    command.add_argument("--reference-genome", help="Genome ID used for the DNA plot; tables still compare all pairs")
    command.add_argument("--neighbor-coverage", type=fraction, default=0.5)
    command.add_argument("--neighbor-identity", type=fraction, default=0.3)
    command.add_argument("--dna-min-block", type=positive, default=50)
    command.add_argument("--dna-min-identity", type=fraction, default=0.6)
    command.add_argument("--max-window-bases", type=positive, default=2000000)


def predictor_options(command):
    command.add_argument("--predictor", choices=["tiberius", "augustus"], default="tiberius",
                         help="DNA-only window predictor (default: Tiberius on CPU)")
    command.add_argument("--tiberius-model", default="vertebrates",
                         help="vertebrates, mammalia, or an unmasked local model directory; TSV tiberius_model overrides this")
    command.add_argument("--prediction-models", help="Optional TSV: genome_id, model; overrides models for new or saved searches")
    command.add_argument("--predictor-cache", default=DEFAULT_PREDICTOR_CACHE)
    command.add_argument("--tiberius-python", default=os.environ.get("BGCV_TIBERIUS_PYTHON"),
                         help="Optional Python executable of an existing Tiberius 2.0.9 CPU environment")
    command.add_argument("--tiberius-worker-mode", choices=["isolated", "reuse"], default="isolated",
                         help="Reuse neural weights across independent windows, or start one process per window")
    command.add_argument("--tiberius-batch-size", type=positive, default=1,
                         help="Neural inference batch size; 1 limits CPU memory")


def early_synteny_options(command, disable_option=True):
    command.add_argument("--query-metadata-lookup", choices=["auto", "off"], default="auto", help="Resolve missing source GeneIDs from exact versioned RefSeq records; cached, sequence-verified, no query replacement")
    if disable_option:
        command.add_argument("--early-synteny", choices=["auto", "off"], default="auto",
                             help="Automatically check annotated neighbor contexts before Stage 1")
    else:
        command.set_defaults(early_synteny="auto", genomes=None)
    command.add_argument("--datasets", help="Optional complete datasets TSV; default: the search genome list")
    command.add_argument("--source-datasets", help="Optional source-reference datasets TSV; query-to-gene mapping is automatic")
    command.add_argument("--neighbor-cache", help="Reusable context/proteome cache; default: _genecontext_cache beside the output")
    command.add_argument("--synteny-neighbors", type=neighbor_limit, default=10,
                         help="Nearest coding neighbors per side; default 10")
    command.add_argument("--synteny-max-neighbors", type=neighbor_limit, default=10,
                         help="Maximum neighboring genes per side (1–10; hard upper bound 10)")
    command.add_argument("--synteny-max-distance", type=nonnegative, default=0,
                         help="Optional distance cutoff in bp; 0 (default) collects neighbors by count until the contig/annotation ends")


def search_options(command, comparative=False):
    command.add_argument("--query", required=True, help="FASTA with one or more query sequences")
    command.add_argument("--query-type", required=True, choices=["protein", "cds", "dna"])
    inputs = command.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--genomes", help="TSV: genome_id, fasta, optional annotation (GFF3 or GTF, paths relative to TSV)")
    inputs.add_argument("--genome-dir", help="Recursively discover every .fa/.fna/.fasta[.gz]; no annotation assumed")
    command.add_argument("--out", required=True, help="New or empty output directory")
    command.add_argument("--threads", type=positive, default=4)
    command.add_argument("--max-intron", type=positive, default=200000)
    command.add_argument("--max-hits", type=positive, default=1000, help="Miniprot alignment cap per query/genome")
    command.add_argument("--secondary-ratio", type=fraction, default=0.1)
    command.add_argument("--min-coverage", type=fraction, default=0.5, help="Fast-route minimum aligned query fraction; local discovery has its own lower gate")
    command.add_argument("--min-identity", type=fraction, default=0.3, help="Protein identity fraction")
    command.add_argument("--protein-search", choices=["tblastn", "miniprot"], default="tblastn",
                         help="tblastn: sensitive genome discovery then local coding reconstruction; miniprot: fast whole-genome mapping")
    command.add_argument("--candidate-min-coverage", dest="rescue_min_coverage", type=fraction, default=0.15,
                         help="Minimum BLASTP query fraction for a coding candidate; not a per-exon seed cutoff")
    command.add_argument("--seed-min-aa", dest="rescue_min_aa", type=positive, default=30)
    command.add_argument("--refine-flank", dest="rescue_flank", type=positive, default=50000,
                         help="DNA on either side of a translated seed for dense local coding reconstruction")
    command.add_argument("--max-refine-regions", dest="rescue_max_regions", type=positive, default=20,
                         help="Maximum unannotated seed regions refined per query/genome; all passing seeds are retained")
    command.add_argument("--protein-evalue", type=float, default=1e-5)
    command.add_argument("--dna-identity", type=fraction, default=0.7)
    command.add_argument("--min-dna-coverage", type=fraction, default=0.1,
                     help="Minimum union of nucleotide query HSP spans for annotated model association")
    command.add_argument("--dna-evalue", type=float, default=1e-5)
    command.add_argument("--word-size", type=positive, default=11, help="BLASTN word size (>=4)")
    command.add_argument("--min-dna-hsp", type=positive, default=30)
    command.add_argument("--min-cds-overlap", type=positive, default=30)
    command.add_argument("--dna-merge-distance", type=nonnegative, default=10000,
                     help="Merge nearby DNA HSP envelopes for region export only")
    command.add_argument("--max-alignment-bases", type=positive, default=2000000)
    if comparative:
        command.set_defaults(flank=0, context=0, skip_alignments=True, include_partial=False,
                             align_locus=False, dna_alignment="fast")
    else:
        command.add_argument("--flank", type=nonnegative, default=5000, help="Oriented flank length (bp)")
        command.add_argument("--context", type=nonnegative, default=50000, help="Neighbour-gene search radius (bp)")
        command.add_argument("--include-partial", action="store_true",
                         help="Also align clean but incomplete CDS (never disrupted models)")
        command.add_argument("--skip-alignments", action="store_true")
        command.add_argument("--dna-alignment", choices=["fast", "auto"], default="fast",
                         help="fast: progressive FFT-NS-2 DNA alignment; auto: allow MAFFT iterative refinement")
        command.add_argument("--align-locus", action="store_true", help="Also align whole gene+flank regions")


class BGCVParser(argparse.ArgumentParser):
    def parse_args(self, args=None, namespace=None):
        result = super().parse_args(args, namespace)
        if hasattr(result, 'command'):
            result.command = INTERNAL_COMMANDS.get(result.command, result.command)
        return result


def parser():
    parser = BGCVParser(prog='bgcv', description=APP_NAME+': discover loci, review models and compare conservation',
        epilog='Three stages: discover → prepare-models / review → report. See docs/COMMANDS.md for the command reference.')
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    from .project_run import register_cli
    register_cli(commands)
    def add_command(name, **kwargs):
        public = COMMAND_NAMES.get(name, name)
        return commands.add_parser(public, **kwargs)
    score_frame = commands.add_parser('score-reference-frame', help='Freeze the S reference frame from original query sources')
    refs = score_frame.add_mutually_exclusive_group(required=True)
    refs.add_argument('--results', help='Sealed Stage 1 checkpoint with verified query provenance')
    refs.add_argument('--query-frame', action='append', help='Saved query-frame JSON, repeat to combine groups')
    refs.add_argument('--frame', help='Frozen frame from which to select explicit user references')
    refs.add_argument('--catalogue', help='Explicit custom genome and locus catalogue')
    score_frame.add_argument('--reference-genome', action='append')
    score_frame.add_argument('--weights', help='JSON weights for explicitly selected references')
    score_frame.add_argument('--name')
    score_frame.add_argument('--version', default='1')
    score_frame.add_argument('--out', required=True)
    standard = commands.add_parser('score-standard', help='Freeze the scoring reference inputs')
    standard.add_argument('--frame', required=True)
    standard_inputs = standard.add_mutually_exclusive_group(required=True)
    standard_inputs.add_argument('--inputs', help='JSON scoring configuration including reference proteins and species weights')
    standard_inputs.add_argument('--calibration-input', dest='inputs', help=argparse.SUPPRESS)
    standard.add_argument('--out', required=True)
    directed = commands.add_parser('score-synteny', help='Aggregate measured S against a frozen query-reference frame')
    directed.add_argument('--frame', required=True)
    directed.add_argument('--evidence', required=True)
    directed.add_argument('--out', required=True)
    heatmap=commands.add_parser('heatmap',help='Export the shared offline heatmap from existing score evidence')
    heatmap.add_argument('--input',required=True,help='Stage 3 evidence.json or bgcv_score_heatmap_input_v1 JSON')
    heatmap.add_argument('--out',required=True,help='New output directory; no scores are recalculated')
    heatmap.add_argument('--lang',choices=['en','ru'],default='en')
    def automatic_synteny_options(command):
        command.add_argument('--genomes',help='Matching dataset TSV (GFF/GTF and full proteome/CDS/genome); projects supply this automatically')
        command.add_argument('--synteny-mode',choices=['auto','none'],help='Default: auto; none explicitly disables this component')
        command.add_argument('--synteny-cache',help='Reusable checksummed annotation/search/species-frame cache')
        frame=command.add_mutually_exclusive_group()
        frame.add_argument('--synteny-frame',help='Optional pinned independent species frame; default obtains OpenTree/TimeTree once per dataset')
        frame.add_argument('--synteny-species-tree',help='Optional independently rooted ultrametric Newick with dataset species names')
        command.add_argument('--synteny-offline',action='store_true',help='Use cached species relationships only; never fabricate missing dates')
    auto=add_command('synteny-auto',help='Prepare and score S directly from selected-model coordinates and matching datasets; no manual evidence JSON')
    auto.add_argument('--models',required=True,help='TSV: model_id,group,genome_id,contig,start,end,strand; optional classification (default primary_target)')
    auto.add_argument('--out',required=True)
    auto.add_argument('--threads',type=positive,default=2)
    automatic_synteny_options(auto)
    sf=add_command('synteny-frame',help='Freeze independent species topology, published dates and GSC weights once for all genes')
    sf.add_argument('--taxa',required=True,help='TSV/JSON: id (optional), scientific name, NCBI taxid (optional)')
    sf.add_argument('--out',required=True)
    sf.add_argument('--cache',help='Reusable checksummed OpenTree/TimeTree research request cache')
    sf.add_argument('--offline',action='store_true')
    sf.add_argument('--refresh',action='store_true',help='Explicitly replace an existing frame with a newly fingerprinted version')
    sf.add_argument('--tree',help='Optional independently rooted ultrametric species Newick; default fetches OpenTree topology and TimeTree dates')
    sf.add_argument('--tree-rooted',action='store_true')
    sf.add_argument('--tree-source',help='Provenance of an optional supplied independent species tree')
    ss=add_command('synteny-score',help='Compute versioned S/25 from saved physical-neighbor evidence; keep missing comparisons explicit')
    sc=add_command('synteny-check',help='Reject a saved synteny score if evidence, source files, frame or scoring code changed')
    for sub in [ss,sc]:
        sub.add_argument('--evidence',required=True,help='gcf_synteny_evidence_v1 JSON')
        sub.add_argument('--frame',required=True,help='Pinned independent species frame JSON')
        sub.add_argument('--data-root',help='Root for relative source-file checksums; default evidence directory')
    ss.add_argument('--out',required=True)
    sc.add_argument('--scores',required=True)
    sp=add_command('synteny-pack',help='Convert prepared reciprocal-neighbor traces and model selections into replayable score input; no searches')
    sp.add_argument('--traces',required=True,help='Prepared model_id -> raw.candidates JSON')
    sp.add_argument('--models',required=True,help='TSV: panel,model_id,species,reference,available,complete_window; optional primary')
    sp.add_argument('--weights',required=True,help='JSON: panel -> weights, from the fixed reference window')
    sp.add_argument('--witnesses',help='JSON approved comparator-locus catalogue, independent of primary protein-model selection')
    sp.add_argument('--panel',required=True)
    sp.add_argument('--data-root')
    sp.add_argument('--out',required=True)
    package = add_command('review-package', help='Export a saved Stage 2 model/comparison review app; no scientific calculations')
    package.add_argument('--results', required=True)
    package.add_argument('--out', required=True)
    package.add_argument('--platform', choices=['current', 'all', 'darwin-arm64', 'darwin-amd64', 'linux-arm64', 'linux-amd64', 'windows-arm64', 'windows-amd64'], default='current')
    models = add_command('model-review', help='Stage 2: build the model/alignment/tree/context review workspace; no calculation on opening')
    models.add_argument('--results', required=True, help='Sealed stage2 model-preparation checkpoint')
    models.add_argument('--scoring-standard', help='Carry the frozen scoring standard into the final handoff')
    models.add_argument('--scoring-genomes', help='Dataset TSV for measuring S, including query-source assemblies')
    models.add_argument('--scoring-evidence', help='Reuse saved raw B/A/S/D measurements with the matching standard')
    models.add_argument('--out', required=True)
    models.add_argument('--title', default='Candidate models')
    models.add_argument('--prepared-models', '--legacy-stage2', action='store_true', help='Compatibility flag: prepared models are always required')
    workflow = add_command('review-workflow', help='Continue saved Stage 2 review with linked Stage 3 reports')
    workflow.add_argument('--app', required=True, help='Folder containing the portable review app and its saved state')
    workflow.add_argument('--structures', help='Optional saved exact structure catalogue for Stage 3')
    workflow.add_argument('--no-browser', action='store_true')
    workflow.add_argument('--desktop-origin', help=argparse.SUPPRESS)
    workflow.add_argument('--container-port', type=positive,
                          help='Bind inside Docker; publish the same port on host loopback only')
    placement = add_command('tree-assess', help='Automatically assess every model on a gene tree against one independent species scaffold; no leaf/branch choice')
    placement.add_argument('--tree', dest='tree_file', required=True, help='Gene-tree Newick')
    placement.add_argument('--models', required=True, help='JSON list: model_id, tree_id, taxon; optional primary and protein_sha256')
    placement.add_argument('--out', required=True, help='New output directory')
    placement.add_argument('--support-kind', default='reported_branch_support')
    placement.add_argument('--support-field', type=nonnegative, help='Zero-based field only when Newick contains multiple support values; no guessing')
    placement.add_argument('--details', action='store_true', help='Export all assessed sampled quartets')
    expected = placement.add_mutually_exclusive_group()
    expected.add_argument('--species-tree', help='Independent species Newick, with taxon labels')
    expected.add_argument('--species-lineages', help='TSV: taxon (or species), lineage; default is the bundled study classification scaffold')
    tree_review = add_command('tree-review', help='Review the exact saved tree and outgroup; confirmation adds no conservation points')
    tree_review.add_argument('--results', required=True, help='BGCV evidence report or prepared tree review package')
    tree_review.add_argument('--out', help='Prepare a separate review copy from a sealed evidence report')
    tree_review.add_argument('--port', type=nonnegative, default=0)
    tree_review.add_argument('--no-browser', action='store_true')
    ref_review = tree_review.add_mutually_exclusive_group()
    ref_review.add_argument('--species-tree')
    ref_review.add_argument('--species-lineages')
    apply_tree = add_command('tree-review-apply', help='Validate a tree-review export and create a new Stage 3 report')
    apply_tree.add_argument('--results', required=True)
    apply_tree.add_argument('--reviews', required=True)
    apply_tree.add_argument('--out', required=True)
    doctor = add_command("doctor", help="Check sequence tools and the selected predictor")
    predictor_options(doctor)
    setup = add_command("setup-predictor", help="Install the pinned Tiberius CPU runtime and prepare shared model weights")
    setup.add_argument("--predictor-cache", default=DEFAULT_PREDICTOR_CACHE)
    setup.add_argument("--python", help="Python 3.12/3.13 used to create the isolated runtime")
    setup.add_argument("--models", nargs="+", choices=sorted(MODELS), default=["vertebrates", "mammalia"])
    setup_mode = setup.add_mutually_exclusive_group()
    setup_mode.add_argument("--models-only", action="store_true", help="Prepare weights without installing Python packages")
    setup_mode.add_argument("--runtime-only", action="store_true", help="Install CPU packages without fetching model weights")
    setup.add_argument("--model-archives", help="Directory with pinned vertebrates.tar.gz and/or mammalia.tar.gz files")
    setup.add_argument("--with-reference", action="store_true", help="Also prepare Swiss-Prot for subsequent offline identification")
    setup.add_argument("--reference-cache", default=DEFAULT_CACHE)
    reference = add_command("prepare-context", help="Download and checksum-pin Swiss-Prot for offline context annotation")
    reference.add_argument("--reference-cache", default=DEFAULT_CACHE)
    download = add_command("download", help="Download genome/GFF3 inputs and verify official MD5 checksums")
    download.add_argument("--manifest", required=True, help="TSV: genome_id, genome_url, optional gff_url and reference URLs")
    download.add_argument("--out", required=True, help="Managed download directory; produces genomes.tsv")
    download.add_argument("--only", nargs="+", help="Select genome IDs or exact assembly accessions")
    download.add_argument("--annotation-only", action="store_true", help="Fetch source GFF/proteins/CDS without the full genome; suitable for preliminary source contexts")
    download.add_argument("--include-reference", action="store_true", help="Also fetch listed reference CDS/proteomes")
    download.add_argument("--dry-run", action="store_true", help="Print plan without network calls or filesystem changes")
    align = add_command("align", help="Re-align saved extraction without repeating genome searches")
    align.add_argument("--results", required=True, help="Existing run directory with manifest.json, models.tsv and sequences/")
    align.add_argument("--out", required=True, help="Separate new/empty output directory")
    align.add_argument("--threads", type=positive, default=4)
    align.add_argument("--dna-alignment", choices=["fast", "auto"], default="fast")
    align.add_argument("--include-partial", action="store_true")
    align.add_argument("--align-locus", action="store_true")
    align.add_argument("--max-alignment-bases", type=positive, default=2000000)
    run = add_command("run", help="Search every input genome, extract models/context and align sequences")
    search_options(run)
    analyze = add_command("analyze", help="Automatic diagnostic search/comparison without manual stops")
    search_options(analyze, comparative=True)
    comparison_options(analyze)
    compare = add_command("compare", help="Automatic diagnostic comparison of saved search loci")
    compare.add_argument("--results", required=True)
    compare.add_argument("--out", required=True)
    compare.add_argument("--threads", type=positive, default=4)
    compare.add_argument("--max-alignment-bases", type=positive, default=2000000)
    comparison_options(compare)
    search = add_command("search", help="Stage 1: discover candidates and stage for manual locus review")
    search_options(search, comparative=True)
    search.add_argument("--query-groups", help="Optional TSV grouping reference queries of one target")
    review = add_command("review-search", help="Create Stage 1 from a saved search without searching genomes again")
    review.add_argument("--results", required=True)
    review.add_argument("--out", required=True)
    review.add_argument("--query-groups")
    contexts = add_command("contexts", help="Stage 2: inspect explicitly selected loci, predict genes, and stage for CDS/neighbour review")
    contexts.add_argument("--review", required=True, help="Stage 1 review directory")
    contexts.add_argument("--search-results", help="Relocated source search; fingerprints must match the checkpoint")
    contexts.add_argument("--decisions", required=True, help="Completed loci.decisions.tsv")
    contexts.add_argument("--out", required=True)
    contexts.add_argument("--threads", type=positive, default=4)
    contexts.add_argument("--max-alignment-bases", type=positive, default=2000000)
    comparison_options(contexts)
    imported = add_command("review-contexts", help="Create Stage 2 from saved comparisons without repeating prediction")
    imported.add_argument("--results", required=True, help="Existing comparison directory")
    imported.add_argument("--search-results", help="Relocated source search; fingerprints must match")
    imported.add_argument("--out", required=True)
    reviewed = add_command("compare-reviewed", help="Legacy comparison: approved CDS/neighbours, reusing predictions")
    reviewed.add_argument("--review", required=True, help="Stage 2 review directory")
    reviewed.add_argument("--search-results", help="Relocated source search; preserves the checkpoint review ID")
    reviewed.add_argument("--models", required=True, help="Completed models.decisions.tsv")
    reviewed.add_argument("--neighbors", required=True, help="Completed neighbors.decisions.tsv")
    reviewed.add_argument("--out", required=True)
    reviewed.add_argument("--threads", type=positive, default=4)
    reviewed.add_argument("--dna-engine", choices=["blastn", "lastz"])
    reviewed.add_argument("--dna-min-block", type=positive)
    reviewed.add_argument("--dna-min-identity", type=fraction)
    reviewed.add_argument("--reference-genome")
    reviewed.add_argument("--max-alignment-bases", type=positive)
    check = add_command("check-targets", help="Check saved candidate proteins against a local reference panel; no downloads or decisions")
    check.add_argument("--proteins", required=True, help="Candidate protein FASTA, e.g. model_options.proteins.faa")
    check.add_argument("--references", required=True, help="Local reference protein FASTA, including close paralogs")
    check.add_argument("--reference-labels", help="Optional complete TSV: reference, family; exact reference FASTA IDs")
    check.add_argument("--out", required=True, help="Separate new/empty directory")
    check.add_argument("--threads", type=positive, default=4)
    loci = add_command("stage1", help="Find annotated protein loci first, check contexts, then stage for review")
    loci.add_argument("--gene", required=True, help="One target/search-group label, e.g. POU5")
    loci.add_argument("--query", required=True)
    loci.add_argument("--query-type", required=True, choices=["protein", "cds", "dna"])
    loci.add_argument("--query-metadata", help="Complete TSV: query, species, optional group/gene_symbol/transcript")
    loci.add_argument("--genomes", required=True, help="TSV: genome_id, fasta; optional annotation (GFF3 or GTF), protein, cds (paths relative to TSV)")
    loci.add_argument("--discovery", choices=["auto", "blastp", "genome"], default="auto",
                      help="auto: BLASTP all annotated products when GFF exists, otherwise TBLASTN; blastp: require annotation; genome: explicit TBLASTN rescue. DNA always uses BLASTN")
    loci.set_defaults(genome_dir=None)
    loci.add_argument("--out", required=True)
    loci.add_argument("--threads", type=positive, default=4)
    loci.add_argument("--jobs", type=positive, default=1, help="Concurrent genomes; --threads is per genome, so CPU demand is jobs × threads")
    loci.add_argument("--max-loci-per-assembly", type=candidate_limit, default=20, help="At most 20 loci per gene per assembly, using the weighted BLAST review ranking")
    loci.add_argument("--search-evalue", type=float, default=1e-3, help="BLAST retrieval ceiling; weaker matches cannot be recovered by refiltering")
    loci.add_argument("--seed-min-length", type=positive, default=20, help="Minimum HSP alignment length: aa for protein/CDS, nt for DNA")
    loci.add_argument("--seed-min-identity", type=fraction, default=0.20)
    loci.add_argument("--max-intron", type=positive, default=200000)
    loci.add_argument("--chain-max-overlap", type=fraction, default=0.15)
    loci.add_argument("--max-locus-span", type=positive, default=2000000)
    loci.add_argument("--locus-shared-fraction", type=fraction, default=0.5, help="Shared aligned genomic bases / smaller chain; not envelope overlap")
    loci.add_argument("--refine", choices=["auto", "miniprot", "none"], default="none", help="Optional local boundary refinement for genomic searches; annotated BLASTP loci use GFF bounds")
    loci.add_argument("--refine-padding", type=nonnegative, default=50000)
    loci.add_argument("--refine-max-models", type=positive, default=10, help="Miniprot alternative-model cap per query/local window; does not cap discovered loci")
    loci.add_argument("--window", type=nonnegative, default=50000, help="Proposed synteny flank length; no context prediction runs here")
    early_synteny_options(loci)
    annotated = add_command("stage1-context", help="Add automatic early synteny to a saved locus search without repeating BLAST")
    annotated.add_argument("--results", required=True)
    annotated.add_argument("--out", required=True)
    annotated.add_argument("--query-source-fasta", help="Restore explicit source metadata from the unchanged original FASTA in an older checkpoint")
    annotated.add_argument("--threads", type=positive, default=4)
    early_synteny_options(annotated, disable_option=False)
    presentation = add_command("stage1-report", help="Refresh a saved report without searching, changing evidence or invalidating decision IDs")
    presentation.add_argument("--results", required=True)
    presentation.add_argument("--out", required=True, help="Separate new/empty report directory")
    filtered = add_command("stage1-filter", help="Change locus review thresholds without another genome search")
    filtered.add_argument("--results", required=True)
    filtered.add_argument("--out", required=True)
    limited = add_command('stage1-limit', help='Limit a saved one-gene checkpoint without another search or context computation')
    limited.add_argument('--results', required=True)
    limited.add_argument('--out', required=True)
    limited.add_argument('--max-loci-per-assembly', type=candidate_limit, default=20)
    selected = add_command("stage1-select", help="Validate explicit locus decisions and export chosen synteny windows")
    selected.add_argument("--results", required=True)
    selected.add_argument("--decisions", required=True)
    selected.add_argument("--out")
    selected.add_argument("--validate-only", action="store_true", help="List all decision errors and proposed windows without creating output")
    for command, defaults in [(loci, True), (filtered, False)]:
        command.add_argument("--min-query-coverage", type=fraction, default=0.20 if defaults else None)
        command.add_argument("--min-identity", type=fraction, default=0.25 if defaults else None)
        command.add_argument("--max-evalue", type=float, default=1e-5 if defaults else None)
    db = add_command("prepare-stage2-db", help="Prepare a pinned local BLASTP catalogue for window protein identification")
    source = db.add_mutually_exclusive_group(required=True)
    source.add_argument("--fasta", help="Local protein FASTA, plain or gzip; UniProt GN/OX metadata retained")
    source.add_argument("--download-vertebrates", action="store_true", help="Explicitly download reviewed UniProt vertebrate proteins and isoforms")
    db.add_argument("--out", required=True)
    s2 = add_command("stage2", help="Reannotate approved genomic windows and stage for model/neighbor review")
    s2p = add_command("stage2-plan", help="Resolve preliminary-neighborhood window bounds without extraction or prediction")
    for command in [s2,s2p]:
        command.add_argument("--results", required=True, help="Sealed locus-first stage 1 checkpoint")
        choice = command.add_mutually_exclusive_group(required=True)
        choice.add_argument("--decisions", help="Completed stage 1 decisions TSV")
        choice.add_argument("--selection", help="Approved output directory from stage1-select")
        choice.add_argument("--draft", help="Portable stage 1 draft; unsaved pairs are rejected unless --committed-only")
        command.add_argument("--analysis-group", help="One explicit Stage 1 group ID or exact name; scoped group JSON selects it automatically")
        command.add_argument("--committed-only", action="store_true", help="Explicitly process saved draft pairs only; never process unsaved checkboxes")
        command.add_argument("--only-genomes", nargs="+", help="Explicit subset of approved genome IDs, for a pilot")
        command.add_argument("--window-policy", choices=["annotation-neighbors","pre-synteny","fixed"], default="annotation-neighbors", help="Default: refresh ten coding neighbors per side from matching full GFF3, without a distance cutoff. pre-synteny reuses the saved context; fixed retains configured flanks.")
        command.add_argument("--neighbors-per-side", type=positive, default=10)
        command.add_argument("--minimum-neighbors-per-side", type=positive, default=5)
        command.add_argument("--allow-incomplete-neighborhood", action="store_true", help="Explicitly permit prediction despite a missing/short annotated neighborhood; does not waive window-size limits")
        command.add_argument("--max-window-bases", type=positive, default=2000000)
        command.add_argument("--out", required=True)
    s2.add_argument("--resume", action="store_true", help="Continue an interrupted stage2 output with identical inputs and parameters")
    s2.add_argument("--genomes", required=True, help="Dataset TSV with local genomic FASTA and optional matching GFF3")
    s2p.add_argument("--genomes", help="Matching GFF3 inventory; required for the default annotation-neighbors policy. Planning reads annotations only.")
    s2.add_argument("--protein-db", required=True, help="Verified local prepare-protein-database output; no downloads during analysis")
    s2.add_argument("--threads", type=positive, default=4)
    s2.add_argument("--identification-coverage", type=fraction, default=.5)
    s2.add_argument("--identification-identity", type=fraction, default=.3)
    s2.add_argument("--identification-evalue", type=float, default=1e-5)
    s2.add_argument("--competing-ratio", type=fraction, default=.95)
    predictor_options(s2)
    s2.set_defaults(predictor_cache=os.environ.get("BGCV_PREDICTOR_CACHE"))
    next(a for a in s2._actions if a.dest=="predictor").choices=["tiberius"]
    compact = add_command("compact-report", help="Create a smaller standalone HTML beside an existing report; retain the original")
    compact.add_argument("--report", required=True, help="Existing report.html")
    compact.add_argument("--out", required=True, help="New HTML filename in the same directory")
    s2r = add_command("stage2-report", help="Refresh Stage 2 presentation without prediction or protein searches")
    s2r.add_argument("--results", required=True)
    s2r.add_argument("--out", required=True)
    s2r.add_argument("--genomes", help="Add all gene-level annotation features from the original, hash-matched GFF3 files; no prediction/search")
    s2q = add_command("stage2-quality", help="Collect hash-matched original annotation flags for an existing Stage 2 checkpoint; no prediction")
    s2q.add_argument("--results", required=True)
    s2q.add_argument("--genomes", required=True)
    s2q.add_argument("--out", required=True)
    s2t = add_command("stage2-reconstruct", help="Reconstruct existing annotation CDS from exact splice-aware reference-transcript mapping")
    s2t.add_argument("--results", required=True)
    s2t.add_argument("--transcripts", required=True, help="Offline GenBank XML transcript records, including CDS coordinates")
    s2t.add_argument("--mapping", required=True, help="TSV with model_id and accession columns")
    s2t.add_argument("--out", required=True)
    s2t.add_argument("--minimap2", default="minimap2")
    s2t.add_argument("--threads", type=positive, default=4)
    s2t.add_argument("--max-intron", type=positive, default=1000000)
    s2t.add_argument("--attach", action="store_true", help="Attach verified supplement and FASTA/GFF exports; keep models, review ID and decisions unchanged")
    s2i = add_command("stage2-reidentify", help="Repeat broad protein identification from a sealed Stage 2 result, keeping predictions unchanged")
    s2i.add_argument("--results", required=True)
    s2i.add_argument("--protein-db", required=True)
    s2i.add_argument("--out", required=True)
    s2i.add_argument("--threads", type=positive, default=4)
    s3 = add_command("stage3", help="Compare models explicitly chosen in the new Stage 2 review; export selected sequences")
    s3.add_argument("--results", required=True, help="Sealed locus-first stage2 result")
    s3.add_argument("--decisions", required=True, help="Exported stage2.decisions.json (or a fully saved portable draft)")
    s3.add_argument("--out", required=True)
    s3.add_argument("--validate-only", action="store_true", help="Check decisions and sequence integrity without creating output or running aligners")
    s3.add_argument("--threads", type=positive, default=4)
    s3.add_argument("--include-partial", action="store_true")
    s3.add_argument("--genomic-context", action="store_true", help="Optional expensive genomic-window comparisons and DNA/flank exports; default compares selected proteins/CDS for Stage 3")
    s3.add_argument("--dna-engine", choices=["blastn", "lastz"], default="blastn")
    s3.add_argument("--dna-min-block", type=positive, default=50)
    s3.add_argument("--dna-min-identity", type=fraction, default=.6)
    s3.add_argument("--max-alignment-bases", type=positive, default=2000000)
    s3.add_argument("--control-run", action="store_true", help="Mark all outputs as a software control, not a biological approval")
    s3report=add_command("stage3-report",help="Refresh a sealed stage-3 report without repeating alignments")
    s3report.add_argument("--results",required=True)
    s3report.add_argument("--out",required=True)
    final=add_command("stage3-finalize",help="Apply exported primary-target/special-case choices without repeating alignments")
    final.add_argument("--results",required=True)
    final.add_argument("--decisions",required=True,help="Exported stage3.final.decisions.json")
    final.add_argument("--out",required=True)
    s4=add_command('stage4',help='Stage 3: build the evidence report, conservation scores and optional structural comparisons')
    automatic_synteny_options(s4)
    source4=s4.add_mutually_exclusive_group(required=True)
    source4.add_argument('--results',help='Completed legacy comparison checkpoint (technical key stage3)')
    source4.add_argument('--handoff',help='Verified Stage 2 review export; reuse its saved alignment and tree')
    s4.add_argument('--review-app', help=argparse.SUPPRESS)
    s4.add_argument('--scoring-standard', help='Fixed reference inputs for B/A/S/D scoring')
    s4.add_argument('--scoring-genomes', help='Dataset TSV for measuring S, including query-source assemblies')
    s4.add_argument('--scoring-evidence', help='Reuse saved raw B/A/S/D measurements with the matching standard')
    s4.add_argument('--verify-existing', action='store_true', help=argparse.SUPPRESS)
    s4.add_argument('--decisions',help='Exported final model choices from a legacy comparison checkpoint')
    s4.add_argument('--out',required=True)
    s4.add_argument('--preview',action='store_true',help='Explicitly allow unreviewed primary suggestions, visibly marked as preview')
    s4.add_argument('--tree',choices=['auto','none'],default='auto')
    s4.add_argument('--threads',type=positive,default=2)
    s4.add_argument('--bootstrap',type=positive,default=1000,help='UFBoot replicates (minimum 1000)')
    s4.add_argument('--occupancy',type=fraction,default=.5,help='Minimum canonical-residue column occupancy after full-sequence deduplication')
    s4.add_argument('--score-references',help='Optional gcf_score_references_v1 JSON fixing one supplied protein reference per group; ambiguous panels retain unavailable B/D')
    s4.add_argument('--reference-panel',help='Optional named target/paralog/outgroup reference JSON')
    reference4=s4.add_mutually_exclusive_group()
    reference4.add_argument('--species-tree',help='Independent species Newick for automatic per-model placement')
    reference4.add_argument('--species-lineages',help='Independent taxon/lineage TSV for automatic placement; default bundled scaffold')
    structures=s4.add_mutually_exclusive_group()
    structures.add_argument('--structures',help='Optional hash-verified exact-sequence PDB catalogue JSON')
    structures.add_argument('--structure-provider',choices=['none','afdb','alphafold-server','af3-prepare'],help='Opt-in AFDB retrieval or AlphaFold Server job preparation; no automatic paid jobs')
    from .alphafold_db import add_options as afdb_options
    afdb_options(s4)
    fetch=add_command('structure-fetch',help='Fetch existing exact-sequence AFDB models into a separate catalogue; no folding jobs')
    fetch.add_argument('--fasta',required=True)
    fetch.add_argument('--out',required=True)
    afdb_options(fetch)
    af3=add_command('af3-prepare',help='Prepare exact-protein AlphaFold 3 requests without submitting jobs or creating cloud resources')
    af3.add_argument('--fasta',required=True)
    af3.add_argument('--out',required=True)
    af3.add_argument('--approval',required=True,help='Explicit reviewed reference approval; candidate selections do not authorize folding')
    af3.add_argument('--limit',type=positive,help='Optional unique-protein limit; default prepares all selected proteins')
    campaign=add_command('af3-campaign',help='Prepare all selected proteins once in quota-sized Server upload batches')
    campaign.add_argument('--fasta',required=True)
    campaign.add_argument('--metadata',help='Optional JSON object keyed by FASTA sequence ID')
    campaign.add_argument('--completed',action='append',default=[],help='Verified completed af3-import directory to reuse; repeatable')
    campaign.add_argument('--out',required=True)
    campaign.add_argument('--approval',required=True)
    campaign.add_argument('--batch-size',type=positive,default=30)
    campaign.add_argument('--first-batch-size',type=positive)
    approval=add_command('af3-approval',help='Export only explicitly reviewed final primary references from a sealed legacy comparison checkpoint')
    approval.add_argument('--results',required=True)
    approval.add_argument('--decisions',help='Saved final model choices')
    approval.add_argument('--out',required=True)
    af3import=add_command('af3-import',help='Import a completed AlphaFold Server ZIP for exact prepared proteins into a new catalogue')
    af3import.add_argument('--requests',required=True,help='Prepared requests.json')
    af3import.add_argument('--archive',required=True,help='Original downloaded Server job ZIP')
    af3import.add_argument('--out',required=True,help='New result directory; old attempts are retained')
    af3import.add_argument('--source-url',default='',help='Optional Server job page URL for provenance')
    s4.add_argument('--iqtree',help='Optional IQ-TREE executable path')
    s4.add_argument('--usalign',help='Optional US-align executable path')
    view4=add_command('stage4-viewer',help='Attach an offline 3D viewer to a sealed Stage 3 without repeating scientific comparisons')
    view4.add_argument('--results',required=True)
    view4.add_argument('--out',required=True)
    view4.add_argument('--structures',help='Optional exact full-atom PDB catalogue; CA coordinates must match the measured structures')
    view4.add_argument('--usalign',help='Reproduce measured structural pairs with per-residue deviation coloring using this US-align executable')
    return parser


def main(argv=None):
    args = parser().parse_args(argv)
    args.command = INTERNAL_COMMANDS.get(args.command, args.command)
    if args.command in {'score-reference-frame', 'score-standard', 'score-synteny'}:
        try:
            from .synteny_frame import create_frame, score_batch
            from .manual_conservation import create_standard
            run_score_command = {'score-reference-frame': create_frame, 'score-standard': create_standard,
                                 'score-synteny': score_batch}
            return run_score_command[args.command](args)
        except (OSError, ValueError, KeyError, TypeError) as error:
            print('Scoring configuration error: '+str(error), file=sys.stderr)
            return 2
    if args.command=='evidence-report':
        args.command='stage4'
    if args.command=='heatmap':
        from .score_heatmap import run as heatmap
        try:return heatmap(args)
        except (OSError,ValueError,KeyError,TypeError) as error:
            print('ERROR: '+str(error),file=sys.stderr)
            return 2
    if args.command=='synteny-auto':
        try:
            if not args.genomes:raise ValueError('synteny-auto requires --genomes')
            if args.synteny_mode=='none':raise ValueError('synteny-auto requires automatic scoring')
            from .synteny_auto import run as run_automatic_synteny
            result=run_automatic_synteny(args)
            print(json.dumps(dict(status=result['status'],summary=str(Path(args.out)/'summary.json'),
                                  counts=result.get('counts',{}),reason=result.get('reason',''))))
            return 0 if result['status']=='computed' else 1
        except (ValueError,OSError,RuntimeError,ArithmeticError) as error:
            print('ERROR: '+str(error),file=sys.stderr)
            return 1
    if args.command in {'synteny-frame','synteny-score','synteny-check','synteny-pack'}:
        try:
            if args.command=='synteny-frame':
                from .species_frame import run_frame
                result=run_frame(args)
            else:
                from .synteny_score import run_score,run_check,run_pack
                result=run_pack(args)if args.command=='synteny-pack'else(run_score(args)if args.command=='synteny-score'else run_check(args))
                if args.command=='synteny-score':
                    result=dict(out=args.out,method=result['method'],models=len(result['models']),
                                complete=sum(m['S']is not None for m in result['models']))
            print(json.dumps(result,ensure_ascii=False))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError,ArithmeticError)as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command in {'tree-review','tree-review-apply'}:
        from . import tree_review_apply
        try:
            if args.command=='tree-review-apply':
                root=tree_review_apply.apply(args)
                print(json.dumps(dict(report=str(root/'report.html'),tree_review_applied=True)))
            else:
                from .tree_review_service import serve
                root=tree_review_apply.prepare(args) if args.out else args.results
                serve(root,port=args.port,no_browser=args.no_browser)
            return 0
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'review-workflow':
        from .review_workflow import serve
        try:
            return serve(args)
        except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
            print(f'ERROR: {error}', file=sys.stderr)
            return 2
    if args.command == 'tree-assess':
        from .tree_placement import run_cli
        try:
            return run_cli(args)
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'af3-approval':
        from .structure_approval import issue
        try:
            approval=issue(args.results,args.out,args.decisions)
            print(json.dumps(dict(approved_final_references=len(approval['proteins']))))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'af3-campaign':
        from .af3_campaign import prepare
        from .sequence import read_fasta
        try:
            metadata=json.loads(Path(args.metadata).read_text()) if args.metadata else {}
            plan=prepare(read_fasta(args.fasta),args.out,metadata,args.completed,args.batch_size,args.first_batch_size,args.approval)
            print(json.dumps(plan['counts']))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'af3-import':
        from .alphafold_server import import_result
        from zipfile import BadZipFile
        try:
            catalogue=import_result(args.requests,args.archive,args.out,args.source_url)
            print(json.dumps(dict(catalogue=str(catalogue),status='available')))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError,BadZipFile) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'af3-prepare':
        from .af3_requests import prepare
        from .sequence import read_fasta
        try:
            print(json.dumps(dict(rows=prepare(read_fasta(args.fasta),args.out,args.limit,approval=args.approval),prediction_submitted=False),indent=2))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'structure-fetch':
        from .alphafold_db import collect
        from .sequence import read_fasta
        try:
            catalogue,rows=collect(read_fasta(args.fasta),args.out,args.structure_cache,args.structure_limit,args.structure_offline,args.structure_refresh)
            print(json.dumps(dict(catalogue=str(catalogue),rows=rows,prediction_submitted=False),indent=2))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'model-review':
        from .alignment_review import build
        try:
            root,pool=build(args.results,args.out,legacy=True,args=args,title=args.title)
            print(json.dumps(dict(report=str(root/'report.html'),review_id=pool['review_id'],calculations_started=False)))
            return 0
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command == 'review-package':
        from .interactive_review import package_review
        try:
            print(json.dumps(package_review(args), indent=2))
            return 0
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            print(f'ERROR: {error}', file=sys.stderr)
            return 2
    if args.command == 'project':
        from .project_run import main as project_main
        try:
            return project_main(args)
        except (OSError, ValueError, RuntimeError, KeyError, subprocess.SubprocessError) as error:
            print(f'ERROR: {error}', file=sys.stderr)
            return 2
    if args.command == 'compact-report':
        from .compact_report import run as compact
        try:
            return compact(args)
        except (OSError, ValueError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command=='stage4-viewer':
        from .stage4_viewer import attach
        try:return attach(args)
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr);return 2
    if args.command=='stage4':
        from .stage4 import run as stage4
        try:
            if args.bootstrap<1000: raise ValueError('UFBoot requires at least 1000 replicates')
            if args.handoff:
                from .stage4_handoff import run as handoff
                return handoff(args)
            if args.review_app or args.verify_existing:
                raise ValueError('Review workspace verification requires --handoff')
            return stage4(args)
        except (OSError,ValueError,RuntimeError,KeyError) as error:
            print(f'ERROR: {error}',file=sys.stderr)
            return 2
    if args.command in {"stage3","stage3-report","stage3-finalize"}:
        from .stage3 import run as stage3
        from .stage3_report import refresh
        try:
            return (stage3 if args.command=="stage3" else refresh)(args)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command in {'stage2-quality','stage2-reconstruct'}:
        if args.command=='stage2-quality':
            from .stage2_quality import run as run_quality
            stage2_operation = run_quality
        else:
            from .stage2_reconstruct import run as run_reconstruction
            stage2_operation = run_reconstruction
        try:
            return stage2_operation(args)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command in {"stage2", "stage2-plan", "stage2-report", "stage2-reidentify", "prepare-stage2-db"}:
        from .stage2 import run as stage2, reidentify, plan
        from .stage2_db import prepare
        from .stage2_report import refresh
        try:
            return {"stage2":stage2,"stage2-plan":plan,"stage2-report":refresh,"stage2-reidentify":reidentify,"prepare-stage2-db":prepare}[args.command](args)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command in {"stage1", "stage1-filter", "stage1-select", "stage1-context", "stage1-report", "stage1-limit"}:
        from .stage1 import search, refilter, approve
        from .stage1_context import context
        from .stage1_report import refresh
        from .stage1_limit import restrict_checkpoint
        if args.command == "stage1" and args.jobs > 1:
            from .stage1_parallel import search
        try:
            return {"stage1": search, "stage1-filter": refilter, "stage1-select": approve, "stage1-context": context, "stage1-report": refresh, "stage1-limit": restrict_checkpoint}[args.command](args)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command == "check-targets":
        from .target_check import check_targets
        try:
            return check_targets(args)
        except (OSError, ValueError, RuntimeError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command in {"search", "review-search", "contexts", "compare-reviewed", "review-contexts"}:
        from .review import search, review_search, contexts, compare_reviewed, review_contexts
        function = {"search": search, "review-search": review_search, "contexts": contexts, "compare-reviewed": compare_reviewed, "review-contexts": review_contexts}[args.command]
        try:
            return function(args)
        except (OSError, ValueError, RuntimeError, KeyError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command == "doctor":
        versions = tool_versions(["samtools", "miniprot", "blastn", "blastp", "blastx", "tblastn", "makeblastdb", "mafft"] + (["augustus"] if args.predictor == "augustus" else []))
        if args.predictor == "tiberius":
            from .tiberius_backend import runtime_info, runtime_python, ensure_model
            python = runtime_python(args)
            try:
                versions["tiberius"] = dict(path=python, **runtime_info(python), model=ensure_model(args.tiberius_model, args.predictor_cache, offline=True))
            except (ValueError, OSError, RuntimeError) as error:
                versions["tiberius"] = dict(path=None, error=str(error))
        print(json.dumps(versions, indent=2))
        return 1 if any(not value["path"] for value in versions.values()) else 0
    if args.command == "setup-predictor":
        from .tiberius_backend import setup_predictor
        try:
            return setup_predictor(args)
        except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command == "download":
        try:
            return run_download(args)
        except (ValueError, OSError, RuntimeError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command == "prepare-context":
        from .context_reference import swissprot
        try:
            _, receipt = swissprot(args.reference_cache)
            print(json.dumps(receipt, indent=2))
            return 0
        except (ValueError, OSError, RuntimeError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command == "align":
        try:
            return realign(args)
        except (ValueError, OSError, RuntimeError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.command in {"compare", "analyze"}:
        from .comparison import compare, analyze
        try:
            return (compare if args.command == "compare" else analyze)(args)
        except (ValueError, OSError, RuntimeError) as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
    if args.word_size < 4 or args.protein_evalue <= 0 or args.dna_evalue <= 0:
        parser().error("word size must be >=4 and E-values must be positive")
    try:
        return run(args)
    except (ValueError, OSError, RuntimeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
