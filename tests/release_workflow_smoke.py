"""Release acceptance: real discovery/prediction, then explicit test-only reviews.

Run with an installed package, outside the checkout. Requires BLAST+, samtools,
miniprot, MAFFT and a prepared Tiberius CPU cache. No biological approval is made.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--predictor-cache', type=Path, required=True)
    p.add_argument('--resume', action='store_true')
    p.add_argument('--model', choices=('vertebrates', 'mammalia'), default='vertebrates')
    stop = p.add_mutually_exclusive_group()
    stop.add_argument('--inputs-only', action='store_true', help='Prepare fresh inputs and a project for the browser control')
    stop.add_argument('--discover-only', action='store_true', help='Save the reviewed Stage 1 fixture before invoking Stage 2 separately')
    stop.add_argument('--prepare-only', action='store_true', help='Leave a portable app for browser review')
    stop.add_argument('--review-export', type=Path, help='Finish from the real browser export of a prepared app')
    args = p.parse_args()
    if args.inputs_only and args.resume:
        p.error('--inputs-only requires a fresh project')
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=args.resume)
    import genecontext
    repo = Path(__file__).resolve().parents[1]
    assert not Path(genecontext.__file__).resolve().is_relative_to(repo)
    from genecontext.sequence import read_fasta, reverse_complement, write_fasta, write_tsv
    from genecontext.project import SCHEMA
    def cli(*argv, json_output=True):
        cmd = [sys.executable, '-m', 'bgcv', *map(str, argv)]
        result = subprocess.run(cmd, capture_output=True, text=True)
        name = 'command-%02d.log' % (len(list(root.glob('command-*.log'))) + 1)
        (root/name).write_text(result.stdout+result.stderr)
        if result.returncode:
            raise RuntimeError('Command failed: '+str(argv)+'\n'+result.stdout+result.stderr)
        return json.loads(result.stdout) if json_output else result.stdout
    def managed(action, *options):
        return cli('project', action, '--project', root, '--target', 'control', *options)

    prepared_file = root/'review-control.json'
    if args.review_export:
        prepared = json.loads(prepared_file.read_text())
    else:
        human = next(iter(read_fasta(repo/'tests/fixtures/HS04636.fna').values()))
        chicken = next(iter(read_fasta(repo/'examples/queries/chicken_Pou5f3.cds.fna').values()))
        references = list(read_fasta(repo/'tests/fixtures/PTGS2.reference.faa').items())
        if args.model == 'mammalia':
            gene, query = 'PTGS2', references[-1]
        else:
            gene = 'Pou5f3'
            protein = next(iter(read_fasta(repo/'examples/queries/chicken_Pou5f3.protein.faa').values()))
            query = ('control GN=Pou5f3', protein)
            references.append(query)
        sequence = human + 'N'*5000 + chicken + 'N'*5000
        if not (root/'project.json').exists():
            rows = []
            for name, dna in [('forward', sequence), ('reverse', reverse_complement(sequence))]:
                path = root/(name+'.fna')
                write_fasta(path, [('chr', dna)])
                rows.append(dict(genome_id=name, fasta=path.name))
            write_tsv(root/'genomes.tsv', rows, ['genome_id', 'fasta'])
            write_fasta(root/'query.faa', [query])
            write_fasta(root/'references.faa', references)
            project = dict(schema=SCHEMA, workflow='sequential_v2', name='Release software control',
                genomes='genomes.tsv', targets=[dict(id='control', gene=gene, query='query.faa', query_type='protein')],
                options={'discover':dict(threads=1, early_synteny='off', query_metadata_lookup='off', window=30000),
                    'prepare-models':dict(threads=1, window_policy='pre-synteny', protein_db='db',
                        tiberius_model=args.model, predictor_cache=str(args.predictor_cache.resolve())),
                    'report':dict(threads=1, synteny_mode='none')},
                execution={'prepare-models':dict(mode='local')})
            (root/'project.json').write_text(json.dumps(project))
        elif not args.resume:
            raise ValueError('Use a new control directory or --resume with matching inputs')
        if not (root/'db').exists():
            cli('prepare-protein-database', '--fasta', root/'references.faa', '--out', root/'db', json_output=False)
        if args.inputs_only:
            return
        discovery = managed('run', '--stage', 'discover')[0]
        assert discovery['action']=='reuse' or discovery['status']=='awaiting_review', discovery
        prepared = dict(discovery=discovery['output'])
    first = json.loads((Path(prepared['discovery'])/'evidence.json').read_text())
    loci = first['loci']
    assert {x['genome_id'] for x in loci} == {'forward', 'reverse'}
    if not args.review_export:
        write_tsv(root/'selection.tsv', [dict(review_id=first['review_id'], genome_id=x['genome_id'],
            locus_id=x['locus_id'], decision='inspect' if x['rank_within_genome']==1 else 'exclude',
            pair_decision='inspect', selection_status='selected_for_followup' if x['rank_within_genome']==1 else 'not_selected_for_run',
            reason='sequence_support', notes='Software acceptance control') for x in loci],
            ['review_id', 'genome_id', 'locus_id', 'decision', 'pair_decision', 'selection_status', 'reason', 'notes'])
        managed('decisions', '--stage', 'discover', '--file', root/'selection.tsv')
        if args.discover_only:
            return
        result = managed('run', '--stage', 'prepare-models')[0]
        prepared['models'] = result['output']
    native = json.loads((Path(prepared['models'])/'evidence.json').read_text())
    assert native['status'] == 'awaiting_manual_review'
    prediction = native['provenance']['prediction']
    requirements = Path(genecontext.__file__).with_name('tiberius_cpu_requirements.txt')
    versions = dict(line.split('==', 1) for line in requirements.read_text().splitlines() if '==' in line)
    assert all(prediction['runtime']['packages'][package] == version
               for package, version in versions.items() if package in prediction['runtime']['packages'])
    batches = prediction['batches']
    assert len(batches)==2 and all(b['status']=='completed' and b['cpu_execution']['visible_devices'] for b in batches)
    assert len({b['weights']['archive_sha256'] for b in batches}) == 1
    chosen = {}
    for m in native['models']:
        if m.get('overlaps_anchor') and m.get('target_support') and m.get('source') == 'tiberius':
            chosen.setdefault(m['genome_id'], m['model_id'])
    assert set(chosen) == {'forward', 'reverse'}, native['models']
    selected = set(chosen.values())
    if not args.review_export:
        options = ['--app-out', root/'review-app'] if args.prepare_only and not (root/'review-app').exists() else []
        review = managed('review', *options)
        prepared['review'] = str(root/review['directory'])
        prepared['selected'] = {m['region_id']: m['model_id'] for m in native['models'] if m['model_id'] in selected}
        prepared['model'] = args.model
        prepared_file.write_text(json.dumps(prepared, indent=2)+'\n')
    if args.prepare_only:
        print(json.dumps(prepared))
        return
    if args.review_export:
        export = args.review_export
    else:
        export = fixture_export(root, native, selected, prepared['review'])
    managed('handoff', '--file', export)
    final = managed('run', '--stage', 'report')[0]
    assert final['action']=='reuse' or final['status']=='completed', final
    assert managed('plan', '--stage', 'report')[0]['action'] == 'reuse'
    output = Path(final['output'])
    evidence = json.loads((output/'evidence.json').read_text())
    assert len(evidence['rows']) == 2
    scores = json.loads((output/'conservation_scores.json').read_text())
    assert len(scores['models']) == 2 and all(model['earned'] is not None for model in scores['models'].values()), scores
    assert 'file:///work/' not in (root/'project-report.html').read_text()
    proof = dict(status='passed', software_control_only=True, real_stage1=True,
        real_tiberius_stage2=True, real_mafft=True, simulated_human_decisions=True,
        browser_export=bool(args.review_export), stage4_reuse=True, package=genecontext.__version__,
        machine=platform.machine(), tiberius_model=prepared['model'],
        predictor_runtime=prediction['runtime']['packages'], predictor_weights=batches[0]['weights']['archive_sha256'],
        real_prediction_batches=len(batches),
        module=str(genecontext.__file__), stage1_loci=len(loci), prepared_models=len(native['models']),
        final_rows=len(evidence['rows']), final_output=str(output),
        scores=sorted([dict(genome=row['genome_id'], label=row['score_label'], earned=row['score_earned_100'],
                     assessed_max=row['score_assessed_max']) for row in evidence['rows']], key=lambda row:row['genome']))
    (root/'verification.json').write_text(json.dumps(proof, indent=2)+'\n')
    print(json.dumps(proof))


def fixture_export(root, native, selected, review):
    from genecontext.legacy_review import import_analysis
    from genecontext.sequence import read_fasta, write_fasta
    from genecontext.stage2_choices import validate_choices, constraints

    state = dict(schema='stage2_draft_v1', review_id=native['review_id'],
        regions={r['region_id']:dict(decision='inspect', saved=True, notes='Software control')
                 for r in native['regions']},
        models={m['model_id']:dict(decision='inspect' if m['model_id'] in selected else 'not_selected',
                 role='target' if m['model_id'] in selected else 'neighbor', notes='Software control')
                 for m in native['models']}, pairs={})
    assert not validate_choices(native, state), validate_choices(native, state)
    pool = json.loads((Path(review)/'review_data.json').read_text())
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
    return export


if __name__ == '__main__':
    main()
