"""The current study route must be generic, reproducible and source-preserving."""
from copy import deepcopy
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from genecontext.project import Project,attach
from genecontext.project_review import prepare,record_handoff,handoff
from genecontext.project_run import plan,run_stage,status_rows
from genecontext.legacy_review import import_analysis
from genecontext.stage2_report import write_report
from genecontext.sequence import sha256
from test_project import study,stage2,seal,hashes


def workspace(root):
    project=study(root)
    data=project.data;data['workflow']='sequential_v2';data['options']['stage4']={};project.path.write_text(json.dumps(data));project=Project(project.path)
    source,choices=stage2(root);native=json.loads((source/'evidence.json').read_text())
    write_report(source,native);seal(source)
    attach(project,'custom','stage2',source)
    review=prepare(project,'custom');return project,source,choices,review


def exported(project,review,choices,path):
    pool=json.loads((project.root/review['directory']/'review_data.json').read_text());members=pool['sequences']
    decision=json.loads(choices.read_text());group=members[0]['group']
    protein={s['id']:s['protein'] for s in members};analyses=import_analysis(group,{'protein':protein},{s['id']:s for s in members},pool['review_id'],{})
    native=json.loads((Path(project.current(project.load(),'custom','stage2')['output'])/'evidence.json').read_text())
    data=dict(schema='gcf_stop4_input_v1',source_review_id=pool['source_review_id'],alignment_review_id=pool['review_id'],
        stage2=decision,stage3=dict(reviewed=True,decisions={s['id']:dict(role='primary_target',reason='Temporary software-control choice') for s in members},
        synteny=dict(regions=native['regions'],neighborhood=[dict(model_id=s['id'],region_id=s['metadata']['region_id'],physical_id=s['metadata']['model_constraints']['physical_id'],**{k:s['metadata'][k] for k in ('source','contig','start','end','strand')}) for s in members],reviewed_pairs={})),members=members,analyses={group:analyses},test_fixture_only=True)
    save_export(path,data);return data


def save_export(path,data):
    text=json.dumps(data);path.write_text(json.dumps(dict(payload=text,sha256=hashlib.sha256(text.encode()).hexdigest())))


class SequentialStudy(unittest.TestCase):
    def test_project_home_created_and_refreshed_after_review(self):
        from genecontext.cli import main
        from genecontext.sequence import write_tsv
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sample = study(root)
            targets = root/'targets.tsv'
            write_tsv(targets, [dict(id='custom', gene='TEST', query='query.faa',
                                    query_type='protein')], ['id', 'gene', 'query', 'query_type'])
            project = root/'new study'
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(['project', 'init', '--name', 'Control', '--out', str(project),
                                       '--genomes', str(sample.genomes), '--targets', str(targets)]), 0)
            home = project/'project-report.html'
            self.assertIn('Ready to find loci', home.read_text())
            source, _ = stage2(root)
            write_report(source, json.loads((source/'evidence.json').read_text()))
            seal(source)
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(['project', 'attach', '--project', str(project), '--target', 'custom',
                                       '--stage', 'prepare-models', '--results', str(source)]), 0)
                self.assertIn('Models prepared', home.read_text())
                self.assertEqual(main(['project', 'review', '--project', str(project), '--target', 'custom']), 0)
            self.assertIn('Manual review ready', home.read_text())
            self.assertIn('project handoff', home.read_text())
            self.assertIn('?view=synteny', home.read_text())
            import platform
            from zipfile import ZipFile
            system = {'Darwin': 'darwin', 'Linux': 'linux', 'Windows': 'windows'}.get(platform.system())
            arch = {'arm64': 'arm64', 'aarch64': 'arm64', 'x86_64': 'amd64', 'AMD64': 'amd64'}.get(platform.machine())
            if system and arch:
                bins = root/'launchers'
                bins.mkdir()
                suffix = '.exe' if system == 'windows' else ''
                (bins/f'review-{system}-{arch}{suffix}').write_bytes(b'test launcher')
                (bins/'LICENSE-Go.txt').write_text('Test license')
                output = project/'interactive review'
                with patch.dict('os.environ', GCF_REVIEW_BIN_DIR=str(bins)), redirect_stdout(io.StringIO()):
                    self.assertEqual(main(['project', 'review', '--project', str(project), '--target', 'custom',
                                           '--app-out', str(output)]), 0)
                self.assertIn('gcf-separate-synteny-stop-v2', (output/'report.html').read_text())
                from genecontext.synteny_auto import runtime_options
                self.assertEqual(runtime_options(output)['genomes'], str(Project(project).genomes))
                with ZipFile(output/'review_app.zip') as archive:
                    self.assertIsNone(archive.testzip())
                self.assertEqual(len(Project(project).load()['reviews']), 1)

    def test_partial_preparation_is_inspectable_but_cannot_replace_review(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project, source, choices, review = workspace(root)
            export = root/'reviewed.json'
            exported(project, review, choices, export)
            partial = root/'partial-preparation'
            import shutil
            shutil.copytree(source, partial)
            data = json.loads((partial/'evidence.json').read_text())
            data.update(status='completed_with_errors', errors=[dict(stage='prediction', error='Fixture')])
            (partial/'evidence.json').write_text(json.dumps(data))
            seal(partial)
            attach(project, 'custom', 'stage2', partial, True)
            result = prepare(project, 'custom')
            self.assertEqual((result['action'], Path(result['report'])),
                             ('inspect_preparation', partial.resolve()/'report.html'))
            with self.assertRaisesRegex(ValueError, 'finished with errors'):
                record_handoff(project, 'custom', export)
            attach(project, 'custom', 'stage2', source, True)
            self.assertNotEqual(prepare(project, 'custom')['id'], review['id'])

    def test_result_comments_are_preserved_and_malformed_comments_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p,_,choices,review=workspace(root);path=root/'export.json'
            data=exported(p,review,choices,path)
            group=next(iter(data['analyses']))
            data['analyses'][group]['comments']={'alignment':'Inspect <gap> & CDS','tree':'Tree note'}
            save_export(path,data);record_handoff(p,'custom',path)
            result=run_stage(p,'custom','stage4')
            final=json.loads((Path(result['output'])/'evidence.json').read_text())
            self.assertEqual(final['trees'][0]['review_comments'],data['analyses'][group]['comments'])
            data['analyses'][group]['comments']={'tree':42}
            save_export(path,data)
            with self.assertRaisesRegex(ValueError,'review comment'):record_handoff(p,'custom',path)

    def test_prepared_models_to_final_dossier_without_recomputation_or_source_writes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p,source,choices,review=workspace(root);before=hashes(source)
            self.assertEqual(len(p.load()['reviews']),1)
            self.assertEqual(prepare(p,'custom')['id'],review['id'])
            self.assertFalse((p.root/review['directory']/'review_app.zip').exists())
            page=(p.root/review['directory']/'report.html').read_text()
            self.assertIn('gcf-separate-synteny-stop-v2',page)
            self.assertIn('gcf-synteny-reference-approval-v1',page)
            self.assertNotIn('DNMT3B',page)
            with self.assertRaisesRegex(ValueError,'project handoff'):plan(p,'custom','stage4')
            export=root/'export.json';exported(p,review,choices,export)
            from genecontext.cli import main
            home = p.root/'project-report.html'
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(['project', 'handoff', '--project', str(p.root), '--target', 'custom',
                                       '--file', str(export)]), 0)
                self.assertIn('Ready to calculate scores', home.read_text())
                self.assertEqual(main(['project', 'run', '--project', str(p.root), '--target', 'custom',
                                       '--stage', 'report']), 0)
            entry = handoff(p, p.load(), 'custom')
            self.assertEqual((p.root/entry['object']).read_bytes(),export.read_bytes())
            result = p.current(p.load(), 'custom', 'stage4')
            self.assertEqual(result['status'],'completed',result)
            self.assertIn('Conservation overview', home.read_text())
            self.assertEqual(plan(p,'custom','stage4')['action'],'reuse')
            output=Path(result['output']);evidence=json.loads((output/'evidence.json').read_text())
            self.assertEqual(len(evidence['rows']),2)
            self.assertFalse(evidence['conservation_scores']['tree_included'])
            self.assertTrue((output/'conservation_scores.tsv').is_file())
            for row in evidence['rows']:
                self.assertIsNone(row['tree_score'])
                if row['score_earned_100'] is None:
                    self.assertEqual(row['score_assessed_max'], 0)
                else:
                    self.assertTrue(0 <= row['score_earned_100'] <= row['score_assessed_max'] <= 100)
            self.assertIn('Stage 3 · Evidence', (output/'report.html').read_text())
            self.assertEqual(json.loads((output/'manifest.json').read_text())['commands'],[])
            self.assertEqual(hashes(source),before)
            self.assertEqual([r for r in status_rows(p) if r['stage']=='stage2'][0]['status'],'reviewed')
            self.assertEqual([r for r in status_rows(p) if r['stage']=='stage4'][0]['status'],'completed')
            settings = json.loads(p.path.read_text())
            settings['options']['stage4']['synteny_mode'] = 'none'
            p.path.write_text(json.dumps(settings))
            changed = Project(p.path)
            row = next(r for r in status_rows(changed) if r['stage'] == 'stage4')
            self.assertEqual(row['status'], 'stale')
            self.assertIn('inputs or options changed', row['detail'])
            with self.assertRaisesRegex(ValueError, 'Use --new-attempt'):
                plan(changed, 'custom', 'stage4')
            from genecontext.project_report import write_report as overview
            refreshed = overview(changed)
            self.assertIn('Report needs updating', home.read_text())
            with Path(refreshed['exports']['project-conservation.tsv']).open() as stream:
                self.assertEqual(len(stream.readlines()), 1)
            self.assertTrue((output/'report.html').is_file())

    def test_new_stage1_selection_blocks_reuse_of_old_model_preparation(self):
        from genecontext.project_review import prepared_checkpoint

        with tempfile.TemporaryDirectory() as tmp:
            project, _, _, _ = workspace(Path(tmp))
            state = project.load()
            stage2_record = project.current(state, 'custom', 'stage2')
            stage2_record.update(source_run_id='stage1-run', decision_sha256='old-selection')
            stage1_record = dict(id='stage1-run')
            with patch.object(project, 'current', side_effect=[stage2_record, stage1_record]), \
                    patch.object(project, 'decision', return_value={'sha256': 'new-selection'}), \
                    patch('genecontext.project_review.verify_record'):
                with self.assertRaisesRegex(ValueError, 'earlier Stage 1 selection'):
                    prepared_checkpoint(project, state, 'custom')

    def test_stage4_plan_verifies_native_and_review_seals_once(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project, source, choices, review = workspace(root)
            path = root/'export.json'
            exported(project, review, choices, path)
            record_handoff(project, 'custom', path)
            with patch('genecontext.project.sha256', wraps=sha256) as native, \
                    patch('genecontext.stage2_choices.sha256', wraps=sha256) as stage2, \
                    patch('genecontext.project_review.sha256', wraps=sha256) as presentation:
                self.assertEqual(plan(project, 'custom', 'stage4')['action'], 'run')
            reads = [Path(call.args[0]).resolve() for mock in (native, stage2, presentation)
                     for call in mock.call_args_list]
            self.assertEqual(reads.count((source/'windows.fna').resolve()), 1)
            self.assertEqual(reads.count(Path(review['report']).resolve()), 1)

    def test_foreign_workspace_and_self_consistent_modified_sequence_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p,_,choices,review=workspace(root);path=root/'export.json';base=exported(p,review,choices,path)
            data=deepcopy(base);data['alignment_review_id']='different';save_export(path,data)
            with self.assertRaises(ValueError):record_handoff(p,'custom',path)
            data=deepcopy(base);member=data['members'][0]
            member['cds']=member['cds'][:3]+'GTT'+member['cds'][6:]
            member['protein']=member['protein'][:1]+'V'+member['protein'][2:]
            for key in ('cds','protein'):member['metadata'][key+'_sha256']=hashlib.sha256(member[key].encode()).hexdigest()
            group=member['group'];data['analyses'][group]=import_analysis(group,{'protein':{s['id']:s['protein'] for s in data['members']}},
                {s['id']:s for s in data['members']},data['alignment_review_id'],{})
            save_export(path,data)
            from genecontext.stage4_handoff import read_handoff
            read_handoff(path)  # Internally consistent, but not the project's exact native models.
            with self.assertRaisesRegex(ValueError,'differs from the prepared workspace'):record_handoff(p,'custom',path)
            self.assertEqual(p.load().get('handoffs',[]),[])

    def test_source_context_tampering_and_changed_workspace_are_blocked(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p,_,choices,review=workspace(root);path=root/'export.json';base=exported(p,review,choices,path)
            data=deepcopy(base);data['stage3']['synteny']['regions'][0]['anchor_start']+=1;save_export(path,data)
            with self.assertRaisesRegex(ValueError,'Synteny region differs'):record_handoff(p,'custom',path)
            save_export(path,base);record_handoff(p,'custom',path)
            old_sha=handoff(p,p.load(),'custom')['sha256']
            next_review=prepare(p,'custom',True);self.assertNotEqual(next_review['id'],review['id'])
            with self.assertRaisesRegex(ValueError,'earlier review'):plan(p,'custom','stage4')
            self.assertTrue(any(h['sha256']==old_sha for h in p.load()['handoffs']))

    def test_linked_stage4_rejects_changed_context_in_self_consistent_export(self):
        from genecontext.cli import parser
        from genecontext.stage4_handoff import run

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project, _, choices, review = workspace(root)
            path = root/'export.json'
            data = exported(project, review, choices, path)
            argv = ['report', '--handoff', str(path), '--review-app',
                    str(project.root/review['directory']), '--out', str(root/'linked')]
            args = parser().parse_args(argv)
            self.assertEqual(run(args), 0)
            data['stage3']['synteny']['regions'][0]['anchor_start'] += 1
            save_export(path, data)
            args.out = str(root/'rejected')
            with self.assertRaisesRegex(ValueError, 'Synteny region differs'):
                run(args)
            self.assertFalse(Path(args.out).exists())

    def test_linked_stage4_verifies_cached_dossier_against_current_context(self):
        from genecontext.cli import parser
        from genecontext.legacy_review import encoded
        from genecontext.stage4_handoff import run

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            project, _, choices, review = workspace(root)
            path = root/'export.json'
            exported(project, review, choices, path)
            app = project.root/review['directory']
            dossier = root/'linked'
            argv = ['report', '--handoff', str(path), '--review-app', str(app), '--out', str(dossier)]
            self.assertEqual(run(parser().parse_args(argv)), 0)
            args = parser().parse_args([*argv, '--verify-existing'])
            before = hashes(dossier)
            self.assertEqual(run(args), 0)
            self.assertEqual(hashes(dossier), before)

            cached = dossier/'report.html'
            with cached.open('a') as report:
                report.write('changed')
            with self.assertRaisesRegex(ValueError, 'Checkpoint evidence changed: report.html'):
                run(args)

            source = app/'report.html'
            text = source.read_text()
            start = text.index('const DATA=') + len('const DATA=')
            data, size = json.JSONDecoder().raw_decode(text[start:])
            data['regions'][0]['anchor_start'] += 1
            source.write_text(text[:start] + encoded(data) + text[start+size:])
            with self.assertRaisesRegex(ValueError, 'Synteny region differs'):
                run(args)

    def test_comment_escaping_and_synteny_overview_link(self):
        with tempfile.TemporaryDirectory() as tmp:
            from genecontext.project_report import write_report as overview
            from genecontext.legacy_review import read_payload
            root=Path(tmp);p,source,_,review=workspace(root)
            raw=json.loads((source/'evidence.json').read_text());raw['regions'][0]['notes']='<gene> & </script> comment'
            # Re-render a new source fixture rather than editing an imported one.
            other=root/'new-source';import shutil;shutil.copytree(source,other)
            (other/'evidence.json').write_text(json.dumps(raw));write_report(other,raw);seal(other)
            attach(p,'custom','stage2',other,True);review=prepare(p,'custom',True)
            rendered=read_payload(p.root/review['directory']/'report.html')
            self.assertEqual(rendered['regions'][0]['notes'],raw['regions'][0]['notes'])
            summary=Path(overview(p)['report']).read_text()
            self.assertIn('?view=synteny',summary)

    def test_new_route_does_not_execute_the_legacy_stage3(self):
        with tempfile.TemporaryDirectory() as tmp:
            p,_,_,_=workspace(Path(tmp))
            with self.assertRaisesRegex(ValueError,'not a separate stage'):plan(p,'custom','stage3')

if __name__=='__main__':unittest.main()
