"""Public command migration preserves dispatch and saved scientific inputs."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from bgcv import APP_NAME, DISTRIBUTION_NAME, __version__
from genecontext.cli import main, parser
from genecontext.project import Project


class PublicNaming(unittest.TestCase):
    def test_public_identity_and_module_share_the_engine(self):
        import genecontext
        self.assertEqual(APP_NAME, 'Batch Gene Conservation Visualizer')
        self.assertEqual(DISTRIBUTION_NAME, 'batch-gene-conservation-visualizer')
        self.assertEqual(__version__, genecontext.__version__)
        self.assertIn(APP_NAME, parser().format_help())
        self.assertEqual(parser().prog, 'bgcv')

    def test_discovery_reaches_the_native_handler(self):
        for name in ['discover']:
            with self.subTest(command=name), patch('genecontext.stage1.search', return_value=0) as run:
                self.assertEqual(main([name, '--gene','ANY', '--query','q.faa', '--query-type','protein',
                                       '--genomes','g.tsv','--out','new']), 0)
                self.assertEqual(run.call_args.args[0].command, 'stage1')

    def test_report_reaches_the_handoff_handler(self):
        for name in ['report']:
            with self.subTest(command=name), patch('genecontext.stage4_handoff.run', return_value=0) as run:
                self.assertEqual(main([name, '--handoff','input.json','--out','new']),0)
                self.assertEqual(run.call_args.args[0].command, 'stage4')

    def test_preparation_and_review_public_commands_dispatch(self):
        with patch('genecontext.stage2.run', return_value=0) as run:
            self.assertEqual(main(['prepare-models','--results','source','--decisions','loci.tsv',
                                   '--genomes','g.tsv','--protein-db','db','--out','new']),0)
            self.assertEqual(run.call_args.args[0].command,'stage2')
        with patch('genecontext.alignment_review.build', return_value=(Path('new'),{'review_id':'exact'})), redirect_stdout(io.StringIO()):
            self.assertEqual(main(['review','--results','source','--out','new']),0)

    def test_project_uses_public_step_names(self):
        expected={'discover':'stage1','prepare-models':'stage2','report':'stage4',
                  'compare-models':'stage3'}
        for name, internal in expected.items():
            with self.subTest(step=name):
                args=parser().parse_args(['project','plan','--project','study','--target','x','--stage',name])
                self.assertEqual(args.stage,internal)

    def test_removed_commands_and_numeric_project_steps_are_rejected(self):
        from contextlib import redirect_stderr
        old=['stage1','stage2','stage3','stage4','stage1-select','stage2-plan',
             'stage3-finalize','stage4-viewer','model-review','evidence-report']
        for name in old:
            with self.subTest(command=name), redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as exit:
                    parser().parse_args([name,'--help'])
                self.assertEqual(exit.exception.code,2)
        for name in ['stage1','stage2','stage3','stage4']:
            with self.subTest(step=name), redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as exit:
                    parser().parse_args(['project','plan','--project','study','--target','x','--stage',name])
                self.assertEqual(exit.exception.code,2)

    def test_private_discovery_worker_uses_the_public_parser(self):
        import runpy
        argv=['worker','--gene','ANY','--query','q.faa','--query-type','protein',
              '--genomes','g.tsv','--out','new','--jobs','1']
        with patch('sys.argv',argv), patch('genecontext.stage1.search',return_value=0) as search:
            with self.assertRaises(SystemExit) as exit:
                runpy.run_module('genecontext.stage1_parallel',run_name='__main__')
            self.assertEqual(exit.exception.code,0)
            self.assertEqual(search.call_args.args[0].command,'stage1')
            self.assertTrue(search.call_args.args[0]._defer_candidate_limit)

    def test_public_configuration_and_legacy_configuration_have_the_same_options(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'project.json'
            data=dict(schema='gene_context_project_v1',name='Study',workflow='sequential_v2',genomes='g.tsv',
                targets=[dict(id='x',gene='ANY',query='q.faa',query_type='protein',options={'report':{'tree':'none'}})],
                options={'discover':{'threads':2},'report':{'score_references':'reference.json'}},
                execution={'prepare-models':{'mode':'plan'}})
            raw=json.dumps(data).encode();path.write_bytes(raw);current=Project(path)
            self.assertEqual(path.read_bytes(),raw)
            self.assertEqual(current.options('x','report'),{'score_references':'reference.json','tree':'none'})
            self.assertEqual(current.profile['mode'],'plan')
            data['options']={'stage1':{'threads':2},'stage4':{'score_references':'reference.json'}}
            data['execution']={'stage2':{'mode':'plan'}}
            path.write_text(json.dumps(data));old=Project(path)
            self.assertEqual(current.options('x','discover'),old.options('x','stage1'))
            self.assertEqual(current.options('x','report'),old.options('x','stage4'))
            data['options']['report']={'tree':'auto'};path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,'Duplicate names'):Project(path)


if __name__ == '__main__':
    unittest.main()
