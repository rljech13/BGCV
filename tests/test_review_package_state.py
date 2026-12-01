"""Exporting a saved review must preserve its checkpoint and session identity."""
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

from test_project_review import workspace
from genecontext.interactive_review import package_review
from genecontext.sequence import sha256
from genecontext.synteny_auto import runtime_options


class SavedReviewPackage(unittest.TestCase):
    def test_corrupt_saved_alignment_is_rejected_before_export(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            project,_,_,review=workspace(root)
            source=project.root/review['directory']
            result_id='c'*20
            saved=source/'review_results'/result_id
            saved.mkdir(parents=True)
            (saved/'result.json').write_text(json.dumps(dict(id=result_id,review_id=review['alignment_review_id'])))
            (saved/'checksums.json').write_text(json.dumps({'result.json':'0'*64}))
            out=root/'portable'
            with self.assertRaisesRegex(ValueError,'checksum failed'):
                package_review(SimpleNamespace(results=str(source),out=str(out),platform='linux-amd64'))
            self.assertFalse(out.exists())

    def test_portable_synteny_paths_resolve_from_the_app(self):
        with TemporaryDirectory() as tmp:
            app=Path(tmp)/'app'
            app.mkdir()
            options=dict(genomes='../inputs/genomes.tsv',synteny_frame='../inputs/frame.json',
                         score_references='../inputs/references.json',synteny_cache='../cache')
            runtime=app/'synteny.runtime.json'
            runtime.write_text(json.dumps(dict(schema='gcf_synteny_runtime_v1',options=options)))
            (app/'seal.json').write_text(json.dumps({runtime.name:sha256(runtime)}))
            resolved=runtime_options(app)
            self.assertEqual(resolved['genomes'],str((Path(tmp)/'inputs/genomes.tsv').resolve()))
            self.assertEqual(resolved['synteny_cache'],str((Path(tmp)/'cache').resolve()))

    def test_export_retains_exact_dataset_saved_choices_and_alignment(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            project, _, _, review = workspace(root)
            source = project.root / review['directory']
            raw = (source / 'review_data.json').read_bytes()
            state = dict(schema='gcf_portable_session_v2', dataset_sha256=hashlib.sha256(raw).hexdigest(),
                         values={'gcf-stage2-' + review['source_review_id']: '{"notes":"saved control"}'})
            (source / '.review').mkdir()
            (source / '.review/session-state.json').write_text(json.dumps(state))
            result_id = 'a' * 20
            saved = source / 'review_results' / result_id
            saved.mkdir(parents=True)
            result = dict(id=result_id, review_id=review['alignment_review_id'], phase='alignment')
            (saved / 'result.json').write_text(json.dumps(result))
            (saved / 'checksums.json').write_text(json.dumps({'result.json': hashlib.sha256((saved / 'result.json').read_bytes()).hexdigest()}))
            snapshot=source/'stage4-results'/('b'*64)
            dossier=snapshot/'dossier'
            dossier.mkdir(parents=True)
            payload=json.dumps(dict(alignment_review_id=review['alignment_review_id']))
            (snapshot/'Stage4-input.json').write_text(json.dumps(dict(payload=payload,sha256=hashlib.sha256(payload.encode()).hexdigest())))
            (dossier/'report.html').write_text('Saved evidence report control')
            (dossier/'seal.json').write_text(json.dumps({'report.html':sha256(dossier/'report.html')}))
            runtime = root / 'runtime'
            runtime.mkdir()
            (runtime / 'review-linux-amd64').write_bytes(b'launcher fixture')
            (runtime / 'LICENSE-Go.txt').write_text('fixture license')
            out = root / 'portable'
            args = SimpleNamespace(results=str(source), out=str(out), platform='linux-amd64')
            with patch.dict(os.environ, GCF_REVIEW_BIN_DIR=str(runtime)):
                package_review(args)
            self.assertEqual((out / 'review_data.json').read_bytes(), raw)
            self.assertEqual(json.loads((out / '.review/session-state.json').read_text()), state)
            self.assertEqual((out / 'review_results' / result_id / 'result.json').read_bytes(), (saved / 'result.json').read_bytes())
            with zipfile.ZipFile(out / 'review_app.zip') as archive:
                self.assertEqual(archive.read('Gene_context_review/review_data.json'), raw)
                self.assertEqual(json.loads(archive.read('Gene_context_review/.review/session-state.json')), state)
                self.assertEqual(archive.read('Gene_context_review/stage4-results/'+('b'*64)+'/dossier/report.html'),(dossier/'report.html').read_bytes())
