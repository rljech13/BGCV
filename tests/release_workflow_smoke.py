"""Release acceptance: real discovery/prediction, then explicit test-only reviews.

Run with an installed package, outside the checkout. Requires BLAST+, samtools,
miniprot, MAFFT and a prepared Tiberius CPU cache. No biological approval is made.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--predictor-cache', type=Path, required=True)
    p.add_argument('--resume', action='store_true')
    args = p.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=args.resume)
    import genecontext
    repo = Path(__file__).resolve().parents[1]
    assert not Path(genecontext.__file__).resolve().is_relative_to(repo)
    from genecontext.sequence import read_fasta, reverse_complement, write_fasta, write_tsv
    from genecontext.project import Project, SCHEMA, attach
    from genecontext.project_review import prepare, record_handoff
    from genecontext.project_run import plan, run_stage
    from genecontext.stage2_db import prepare as prepare_db
    from genecontext.stage2_choices import validate_choices, constraints
    from genecontext.legacy_review import import_analysis
    human = next(iter(read_fasta(repo/'tests/fixtures/HS04636.fna').values()))
    chicken = next(iter(read_fasta(repo/'examples/queries/chicken_Pou5f3.cds.fna').values()))
    protein = next(iter(read_fasta(repo/'examples/queries/chicken_Pou5f3.protein.faa').values()))
    sequence = human + 'N'*5000 + chicken + 'N'*5000
    rows = []
    for name, dna in [('forward', sequence), ('reverse', reverse_complement(sequence))]:
        path = root/(name+'.fna')
        write_fasta(path, [('chr', dna)])
        rows.append(dict(genome_id=name, fasta=str(path)))
    write_tsv(root/'genomes.tsv', rows, ['genome_id', 'fasta'])
    write_fasta(root/'query.faa', [('control GN=Pou5f3', protein)])
    references = list(read_fasta(repo/'tests/fixtures/PTGS2.reference.faa').items())
    references.append(('control GN=Pou5f3', protein))
    write_fasta(root/'references.faa', references)
    commands = []
    def cli(*argv):
        cmd = [sys.executable, '-m', 'bgcv', *map(str, argv)]
        commands.append(cmd)
        result = subprocess.run(cmd, capture_output=True, text=True)
        (root/('command-%02d.log' % len(commands))).write_text(result.stdout+result.stderr)
        if result.returncode:
            raise RuntimeError('Command failed: '+str(argv)+'\n'+result.stdout+result.stderr)
    if not (root/'stage1').exists():
        cli('discover', '--query', root/'query.faa', '--query-type', 'protein', '--gene', 'Pou5f3',
        '--genomes', root/'genomes.tsv', '--out', root/'stage1', '--threads', 1,
        '--early-synteny', 'off', '--query-metadata-lookup', 'off', '--window', 30000)
    first = json.loads((root/'stage1/evidence.json').read_text())
    loci = first['loci']
    assert {x['genome_id'] for x in loci} == {'forward', 'reverse'}
    write_tsv(root/'selection.tsv', [dict(review_id=first['review_id'], genome_id=x['genome_id'],
        locus_id=x['locus_id'], decision='inspect', reason='sequence_support',
        notes='Automated software acceptance only; not biological approval') for x in loci],
        ['review_id', 'genome_id', 'locus_id', 'decision', 'reason', 'notes'])
    if not (root/'db').exists():
        prepare_db(SimpleNamespace(out=str(root/'db'), fasta=str(root/'references.faa')))
    cli('prepare-models', '--results', root/'stage1', '--decisions', root/'selection.tsv',
        '--window-policy', 'pre-synteny', '--genomes', root/'genomes.tsv',
        '--protein-db', root/'db', '--predictor-cache', args.predictor_cache,
        '--threads', 1, '--out', root/'stage2', *(['--resume'] if (root/'stage2').exists() else []))
    native = json.loads((root/'stage2/evidence.json').read_text())
    assert native['status'] == 'awaiting_manual_review'
    chosen = {}
    for m in native['models']:
        if m.get('overlaps_anchor') and m.get('target_support'):
            chosen.setdefault(m['genome_id'], m['model_id'])
    assert set(chosen) == {'forward', 'reverse'}, native['models']
    selected = set(chosen.values())
    state = dict(schema='stage2_draft_v1', review_id=native['review_id'],
        regions={r['region_id']:dict(decision='inspect', saved=True, notes='Software control')
                 for r in native['regions']},
        models={m['model_id']:dict(decision='inspect' if m['model_id'] in selected else 'not_selected',
                 role='target' if m['model_id'] in selected else 'neighbor', notes='Software control')
                 for m in native['models']}, pairs={})
    assert not validate_choices(native, state), validate_choices(native, state)
    study = root/'study'
    study.mkdir(exist_ok=args.resume)
    (study/'project.json').write_text(json.dumps(dict(schema=SCHEMA, workflow='sequential_v2',
        name='Release software control', genomes='../genomes.tsv', targets=[dict(id='control',
        gene='Pou5f3', query='../query.faa', query_type='protein')], options={})))
    project = Project(study)
    attach(project, 'control', 'stage2', root/'stage2')
    review = prepare(project, 'control')
    pool = json.loads((project.root/review['directory']/'review_data.json').read_text())
    members = pool['sequences']
    active = [s for s in members if s['id'] in selected or s.get('reference')]
    assert len(active) >= 3
    # MAFFT is real; the temporary review selections are explicitly test-only.
    write_fasta(root/'alignment-input.faa', [(s['id'], s['protein']) for s in active])
    result = subprocess.run(['mafft', '--auto', '--thread', '1', str(root/'alignment-input.faa')],
                            capture_output=True, text=True, check=True)
    (root/'proteins.aligned.faa').write_text(result.stdout)
    aligned = read_fasta(root/'proteins.aligned.faa')
    groups = {s['group'] for s in active}
    analyses = {g:import_analysis(g, {'protein':{s['id']:aligned[s['id']] for s in active if s['group']==g}},
                  {s['id']:s for s in members}, pool['review_id'], {}) for g in groups}
    data = dict(schema='gcf_stop4_input_v1', source_review_id=pool['source_review_id'],
        alignment_review_id=pool['review_id'], stage2=state,
        stage3=dict(reviewed=True, decisions={s['id']:dict(role='primary_target', reason='Software control')
            for s in members if s['id'] in selected}, synteny=dict(regions=native['regions'],
            neighborhood=[dict(**{k:m[k] for k in ('model_id','region_id','source','contig','start','end','strand')},
                physical_id=constraints(native)[m['model_id']]['physical_id'])
                for m in native['models']], reviewed_pairs={})),
        members=members, analyses=analyses, test_fixture_only=True)
    payload = json.dumps(data)
    export = root/'stage4-input.json'
    export.write_text(json.dumps(dict(payload=payload, sha256=hashlib.sha256(payload.encode()).hexdigest())))
    record_handoff(project, 'control', export)
    final = run_stage(project, 'control', 'stage4')
    assert final['status'] == 'completed', final
    assert plan(project, 'control', 'stage4')['action'] == 'reuse'
    evidence = json.loads((Path(final['output'])/'evidence.json').read_text())
    assert len(evidence['rows']) == 2
    proof = dict(status='passed', software_control_only=True, real_stage1=True,
        real_tiberius_stage2=True, real_mafft=True, simulated_human_decisions=True,
        gene_tree_approval=False, stage4_reuse=True, package=genecontext.__version__,
        module=str(genecontext.__file__), stage1_loci=len(loci), prepared_models=len(native['models']),
        final_rows=len(evidence['rows']), commands=commands, final_output=final['output'])
    (root/'verification.json').write_text(json.dumps(proof, indent=2)+'\n')
    print(json.dumps(proof))


if __name__ == '__main__':
    main()
