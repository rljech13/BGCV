"""Sequential review workspaces above immutable scientific checkpoints.

A review is an editable presentation, never an annotation run or inherited
approval. A handoff is accepted only against its exact workspace and native
model/context evidence. Historical reviews and exports remain in the ledger.
"""
import json
from pathlib import Path
from uuid import uuid4

from .project import atomic, now, verify_discovery_query, verify_record
from .sequence import sha256


def prepared_checkpoint(project, state, tid, full=False, *, allow_partial=False):
    parent = project.current(state, tid, 'stage2')
    if not parent or not parent.get('checkpoint'):
        raise ValueError('Complete or attach stage2 model preparation first')
    verify_record(parent, full)
    if parent['checkpoint']['status'] == 'completed_with_errors' and not allow_partial:
        raise ValueError('Model preparation finished with errors. Open its preparation report for details, then start a new preparation attempt.')
    if parent.get('source_run_id'):
        upstream = project.current(state, tid, 'stage1')
        if not upstream or upstream['id'] != parent['source_run_id']:
            raise ValueError('Prepared models belong to an earlier Stage 1 result')
        verify_record(upstream, full)
        choice = project.decision(state, upstream)
        if choice and choice['sha256'] != parent.get('decision_sha256'):
            raise ValueError('Prepared models belong to an earlier Stage 1 selection')
        verify_discovery_query(project, tid, upstream['output'])
    return parent


def current_review(project, state, tid, full=False):
    rid=state.get('selected_reviews',{}).get(tid)
    review=next((r for r in state.get('reviews',[]) if r['id']==rid),None)
    if not review:return None
    parent = prepared_checkpoint(project, state, tid, full)
    if parent['id'] != review['source_run_id']:
        raise ValueError('The review belongs to an earlier prepared model set')
    if parent['checkpoint']['seal_sha256']!=review['source_seal_sha256']:
        raise ValueError('Prepared model source changed')
    root=project.root/review['directory']
    if sha256(root/'seal.json')!=review['seal_sha256']:
        raise ValueError('Review seal changed')
    seal=json.loads((root/'seal.json').read_text())
    if full:
        for name,digest in seal.items():
            path=(root/name).resolve()
            if not path.is_relative_to(root.resolve()) or sha256(path)!=digest:
                raise ValueError('Review presentation changed: '+name)
    return review


def prepare(project,tid,new_attempt=False):
    project.target(tid)
    with project.locked() as state:
        parent=prepared_checkpoint(project,state,tid,allow_partial=True)
        if parent['checkpoint']['status'] == 'completed_with_errors':
            verify_record(parent, full=True)
            return dict(action='inspect_preparation', status='completed_with_errors',
                        report=str(Path(parent['output'])/'report.html'), calculations_started=False,
                        next_step='Inspect the preparation report and resolve the errors before starting a new preparation attempt.')
        selected_id = state.get('selected_reviews', {}).get(tid)
        selected = next((review for review in state.get('reviews', []) if review['id'] == selected_id), None)
        if selected and selected['source_run_id'] == parent['id'] and not new_attempt:
            review=current_review(project,state,tid,True)
            return dict(action='reuse',**review)
        verify_record(parent, full=True)
        from .alignment_review import build
        identity=uuid4().hex;out=project.store/'reviews'/tid/identity
        # The in-session native Stage4 button needs the same datasets/cache as
        # project run. Bind this local configuration to the new review seal.
        options={k:v for k,v in project.options(tid,'stage4').items()if k in
                 {'synteny_cache','synteny_frame','synteny_species_tree','synteny_offline','synteny_mode','score_references','scoring_standard','scoring_genomes','scoring_evidence'}}
        from .project import path_from
        for key in ['synteny_cache','synteny_frame','synteny_species_tree','score_references','scoring_standard','scoring_genomes','scoring_evidence']:
            if key in options:options[key]=str(path_from(project.root,options[key]))
        options['genomes']=str(project.genomes)
        options.setdefault('synteny_cache',str(project.store/'cache'/'synteny'))
        from types import SimpleNamespace
        root,pool=build(parent['output'],out,legacy=True,args=SimpleNamespace(**options),title=project.target(tid)['gene'])
        runtime=root/'synteny.runtime.json'
        runtime.write_text(json.dumps(dict(schema='gcf_synteny_runtime_v1',options=options),indent=2)+'\n')
        seal=json.loads((root/'seal.json').read_text());seal[runtime.name]=sha256(runtime)
        (root/'seal.json').write_text(json.dumps(seal,indent=2)+'\n')
        entry=dict(id=identity,target=tid,created=now(),directory=str(root.relative_to(project.root)),
            source_run_id=parent['id'],source_seal_sha256=parent['checkpoint']['seal_sha256'],
            source_review_id=pool['source_review_id'],alignment_review_id=pool['review_id'],
            seal_sha256=sha256(root/'seal.json'),report=str(root/'report.html'),calculations_started=False)
        state.setdefault('reviews',[]).append(entry);state.setdefault('selected_reviews',{})[tid]=identity
        project.save(state)
        return dict(action='created',**entry)


def verify_handoff(project, state, tid, review, path):
    """Validate an export against the already verified review and native seal."""
    from .stage4_handoff import read_handoff, verify_synteny_context
    from .stage2_choices import load_checkpoint_evidence, validate_choices, issue_text, constraints
    before=sha256(path);data,members=read_handoff(path)
    if (data['source_review_id'],data['alignment_review_id'])!=(review['source_review_id'],review['alignment_review_id']):
        raise ValueError('Handoff belongs to another review workspace')
    pool=json.loads((project.root/review['directory']/'review_data.json').read_text())
    exact={s['id']:s for s in pool['sequences']}
    for mid,member in members.items():
        if mid not in exact or member!=exact[mid]:
            raise ValueError('Handoff member differs from the prepared workspace: '+mid)
    parent = project.current(state, tid, 'stage2')
    native = load_checkpoint_evidence(parent['output'])
    issues=validate_choices(native,data['stage2'])
    if issues:raise ValueError('\n'.join(issue_text(native,issue) for issue in issues))
    verify_synteny_context(data, native, constraints(native))
    if sha256(path)!=before:raise ValueError('Handoff changed during validation')
    return before


def record_handoff(project,tid,path):
    path=Path(path).expanduser().resolve()
    with project.locked() as state:
        review = current_review(project, state, tid, True)
        if not review:
            raise ValueError('Create a project review workspace first')
        digest = verify_handoff(project, state, tid, review, path)
        obj,saved=project.snapshot_decision(path)
        if saved!=digest:raise ValueError('Handoff changed while saving')
        entry=dict(target=tid,review_id=review['id'],sha256=digest,object=str(obj.relative_to(project.root)),created=now())
        if not any(h['sha256']==digest and h['review_id']==review['id'] for h in state.get('handoffs',[])):
            state.setdefault('handoffs',[]).append(entry)
        state.setdefault('selected_handoffs',{})[tid]=dict(sha256=digest,review_id=review['id'])
        project.save(state);return entry


def handoff(project,state,tid,full=False,*,review=None):
    selection=state.get('selected_handoffs',{}).get(tid)
    if not selection:return None
    if review is None or full:
        review = current_review(project, state, tid, full)
    if not review or selection['review_id']!=review['id']:raise ValueError('Final handoff belongs to an earlier review')
    entry=next(h for h in state['handoffs'] if h['sha256']==selection['sha256'] and h['review_id']==review['id'])
    path=project.root/entry['object']
    digest = verify_handoff(project, state, tid, review, path) if full else sha256(path)
    if digest != entry['sha256']:
        raise ValueError('Saved final handoff changed')
    return entry


def final_request(project, tid, entry, output):
    from .project import signature
    from .project_run import options_argv, input_files
    from .cli import parser
    from .manual_conservation import active_context
    options = project.options(tid, 'stage4')
    defaults=['--genomes',str(project.genomes)]
    if 'synteny_cache' not in options:
        defaults += ['--synteny-cache',str(project.store/'cache'/'synteny')]
    args=parser().parse_args(['report','--handoff',str(project.root/entry['object']),'--out',str(output),
                              *defaults,*options_argv(project,tid,'stage4')])
    envelope = json.loads(Path(args.handoff).read_text())
    active_context(args, json.loads(envelope['payload']).get('scoring_context'))
    inputs=dict(input_files(project,tid,args),handoff_sha256=entry['sha256'])
    key=signature(dict(target=project.target(tid),handoff=entry['sha256'],review=entry['review_id'],options=options,inputs=inputs))
    return args, inputs, key


def verify_current_final(run, args, key):
    from .conservation import verify_scores
    if run.get('config_sha256') != key:
        raise ValueError('Report inputs or options changed.')
    verify_scores(run['output'], args.score_references,
                  standard_file=args.scoring_standard, evidence_file=args.scoring_evidence)


def plan_final(project,tid,new_attempt=False,state=None):
    from .project_run import argv_for
    import sys
    state=state or project.load();entry=handoff(project,state,tid,True)
    if not entry:raise ValueError('Import the explicit final model/context export with project handoff first')
    current=project.current(state,tid,'stage4')
    output = project.store/'runs'/tid/'stage4'/uuid4().hex
    args, inputs, key = final_request(project, tid, entry, output)
    if current and not new_attempt:
        if current.get('checkpoint') and current['status'] == 'completed':
            try:
                verify_current_final(current, args, key)
            except (OSError, ValueError, KeyError) as error:
                raise ValueError(f'{error} Use --new-attempt to retain the previous report.') from error
            verify_record(current,True)
            return dict(action='reuse',target=tid,stage='stage4',output=current['output'],run_id=current['id'])
        raise ValueError('A final result/attempt exists; --new-attempt retains it in history')
    return dict(action='run',target=tid,stage='stage4',output=args.out,argv=[sys.executable,'-m','bgcv',*argv_for(args)],config_sha256=key,
        source_run_id=project.current(state, tid, 'stage2')['id'],decision_sha256=entry['sha256'],inputs=inputs,windows=None,executor='local',next_stop='stage4',automatic_next_stage=False)


def status(project,state,rows):
    by_target = {}
    for row in rows:
        by_target.setdefault(row['target'], {})[row['stage']] = row
    for tid, selected in by_target.items():
        run = project.current(state, tid, 'stage4')
        try:
            review=current_review(project,state,tid)
            handoff_review = state.get('selected_handoffs', {}).get(tid, {}).get('review_id')
            final=handoff(project,state,tid,review=review) if review and handoff_review == review['id'] else None
            if review:
                selected['stage2']['report']=review['report']
                selected['stage2']['status']='reviewed' if final else 'awaiting_model_review'
                selected['stage3'].update(status='reviewed' if final else 'awaiting_synteny_review',report=review['report']+'?view=synteny')
            else:selected['stage3']['status']='blocked'
            if run and run.get('checkpoint'):
                if not final or run.get('decision_sha256')!=final['sha256']:
                    selected['stage4'].update(status='stale', ready_for_report=bool(final),
                                              detail='Final handoff changed; previous result retained.')
                elif selected['stage4']['status'] == 'completed':
                    try:
                        args, _, key = final_request(project, tid, final, run['output'])
                        verify_current_final(run, args, key)
                    except (OSError, ValueError, KeyError) as error:
                        selected['stage4'].update(status='stale', ready_for_report=True,
                                                  detail=str(error))
            elif final and not run:selected['stage4']['status']='ready'
        except (ValueError,OSError,KeyError) as error:
            selected['stage3'].update(status='stale',detail=str(error))
            selected['stage4']['status']='stale' if run else 'blocked'
    return rows
