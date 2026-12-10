"""An exported score must show its own model, reference and assignment."""
import copy
import base64
import gzip
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

spec = importlib.util.spec_from_file_location('saved_demo_export',
    Path(__file__).resolve().parents[1]/'scripts/export_saved_demo.py')
exporter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(exporter)


class SavedSyntenyExport(unittest.TestCase):
    def stage2_fixture(self, root, legacy=False):
        model = dict(model_id='chosen', region_id='native-region', contig='chr',
                     start=10, end=40, strand='-', source='tiberius', original_model='prediction',
                     cds_blocks=[[10,40,0]], stop_blocks=[])
        pair = dict(model_a='chosen', model_b='chosen', gene_a='g', gene_b='g',
                    bitscore=10, identity=1, coverage_query=1, coverage_subject=1,
                    kind='neighbor_proposal', status='proposal')
        feature = dict(feature_id='source-feature',region_id='native-region',genome_id='species',
                       original_gene='native-gene',contig='chr',start=5,end=45,strand='-',kind='gene',biotype='protein_coding')
        context = dict(regions=[dict(region_id='chosen',source_region_id='native-region')],
                       models=[model], neighbor_pairs=[pair],
                       annotation_features=[dict(feature,feature_id='display-feature',region_id='chosen')])
        original = dict(schema='stage2_review_v1', models=[model], neighbor_pairs=[pair],annotation_features=[feature])
        with ZipFile(root/'checkpoint.zip', 'w') as z:
            folder='checkpoint/review/'
            z.writestr(folder+('evidence.json' if legacy else 'source.evidence.json'), json.dumps(original))
            z.writestr(folder+('review_data.json' if legacy else 'decisions.snapshot.json'), '{}')
        data = dict(rows=[dict(panel='AnyGene',model_id='chosen')],
                    review_contexts={'AnyGene':base64.b64encode(gzip.compress(json.dumps(context).encode())).decode()},
                    review_context_viewer='<html><title>Stage 2–3 neighborhood comparison</title><style></style><script>const input=/* STAGE4_CONTEXT_INPUT */;</script></html>')
        genes={'AnyGene':dict(models=dict(file='checkpoint.zip',entry='checkpoint/review/report.html'))}
        return data, genes

    def test_native_stage2_snapshot_accepts_both_checkpoint_layouts(self):
        for legacy in [False, True]:
            with self.subTest(legacy=legacy), tempfile.TemporaryDirectory() as folder:
                root=Path(folder); data,genes=self.stage2_fixture(root,legacy)
                result=exporter.stage2_synteny_reports(data,root/'manifest.json',genes,root/'out')
                self.assertEqual(result['verified_stage2_models'],1)
                p=json.loads((root/'out/AnyGene/synteny/provenance.json').read_text())
                self.assertEqual(p['source_schema'],'stage2_review_v1')
                self.assertTrue(p['native_model_geometry_and_CDS_verified'])
                page = (root/'out/AnyGene/synteny/report.html').read_text()
                self.assertIn('src="../../../saved-synteny-route.js"', page)
                self.assertIn('bgcvSelectSavedSynteny(', page)
                self.assertTrue((root/'saved-synteny-route.js').is_file())

    def test_current_synteny_renderer_preserves_the_saved_input(self):
        data = 'const payload={"panel":{"test":"unchanged"}};'
        old = (
            '<style>#comparison1{color:black}</style>'
            '<section id="comparison1"><p>Old controls</p></section>'
            '<script>' + data + 'function createComparisonPane(){}\n'
            "const pane = document.getElementById('comparison1');</script>"
        )
        page = exporter.use_current_synteny_renderer(old)
        self.assertIn(data, page)
        self.assertIn('<option value="fit" selected>Fit each locus', page)
        self.assertIn('function clusterNeighborhoodDiagram(', page)
        self.assertIn("const pane = document.getElementById('comparison1');", page)

    def test_changed_stage2_cds_or_pair_is_rejected(self):
        for field in ['cds','match','annotation']:
            with self.subTest(field=field),tempfile.TemporaryDirectory() as folder:
                root=Path(folder);data,genes=self.stage2_fixture(root)
                context=json.loads(gzip.decompress(base64.b64decode(data['review_contexts']['AnyGene'])))
                if field=='cds':context['models'][0]['cds_blocks'][0][1]+=3
                elif field=='match':context['neighbor_pairs'][0]['bitscore']=100
                else:context['annotation_features'][0]['end']+=3
                data['review_contexts']['AnyGene']=base64.b64encode(gzip.compress(json.dumps(context).encode())).decode()
                with self.assertRaisesRegex(ValueError,'Stage 2 .* changed'):
                    exporter.stage2_synteny_reports(data,root/'manifest.json',genes,root/'out')

    def test_annotation_supplement_must_bind_to_the_same_stage2_checkpoint(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);data,genes=self.stage2_fixture(root)
            with ZipFile(root/'checkpoint.zip','a') as z:
                z.writestr('checkpoint/annotation_context.json',json.dumps(dict(
                    schema='stage2_annotation_context_v1',source_evidence_sha256='wrong-source',features=[])))
            with self.assertRaisesRegex(ValueError,'another checkpoint'):
                exporter.stage2_synteny_reports(data,root/'manifest.json',genes,root/'out')

    def test_unavailable_file_link_keeps_the_controller_dom_id(self):
        result = exporter.prune_links('<a id="contextFile" href="missing.json">Context</a>', lambda link: False)
        self.assertIn('id="contextFile"', result)
        self.assertIn('data-saved-demo-unavailable', result)
        self.assertNotIn('href=', result)

    def fixture(self, root, value=0):
        geometry = dict(contig='chr', start=100, end=200, strand='+')
        pairs = [dict(source_gene='ref-neighbor', target_gene='own-neighbor', l=0, q=0)]
        model = dict(S=value, reference_model_id='reference', lower_assignment=pairs)
        packet = dict(models={'selected': model},
                      model_geometry={'selected': geometry, 'reference': geometry})
        (root/'calculated.json').write_text(json.dumps(packet))
        track = lambda gene: dict(geometry, neighbors=[dict(gene=gene)])
        data = dict(rows=[dict(panel='AnyGene', model_id='selected',
                              synteny_method='joint-neighbor-gsc-v1',
                              synteny_score_link='calculated.json', score_synteny_25=value)],
                    synteny={'AnyGene/selected': dict(scoreDetails=copy.deepcopy(model),
                        scoringTracks=dict(reference=track('ref-neighbor'), target=track('own-neighbor'), pairs=copy.deepcopy(pairs)))})
        return data

    def test_measured_zero_and_missing_remain_distinct(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            data = self.fixture(root)
            self.assertEqual(exporter.verify_calculated_synteny(data, root/'report.html', root), 1)
            data['rows'][0]['score_synteny_25'] = 'NA'
            with self.assertRaisesRegex(ValueError, 'Missing S'):
                exporter.verify_calculated_synteny(data, root/'report.html', root)

    def test_different_reference_cannot_masquerade_as_the_calculation(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder); data = self.fixture(root)
            data['synteny']['AnyGene/selected']['scoreDetails']['reference_model_id'] = 'older-reference'
            with self.assertRaisesRegex(ValueError, 'differs from calculated model'):
                exporter.verify_calculated_synteny(data, root/'report.html', root)

    def test_preliminary_pair_or_coordinate_cannot_replace_the_scored_pair(self):
        for field in ['pairs', 'coordinates']:
            with self.subTest(field=field), tempfile.TemporaryDirectory() as folder:
                root = Path(folder); data = self.fixture(root)
                tracks = data['synteny']['AnyGene/selected']['scoringTracks']
                if field == 'pairs': tracks['pairs'][0]['target_gene'] = 'different-gene'
                else: tracks['reference']['start'] += 50
                with self.assertRaisesRegex(ValueError, 'differ.*calculat'):
                    exporter.verify_calculated_synteny(data, root/'report.html', root)

    def test_remote_data_marker_requires_the_verified_server_copy(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder); data = self.fixture(root)
            (root/'.REMOTE_DATA.json').write_text('{}')
            with self.assertRaisesRegex(ValueError, 'verified server copy'):
                exporter.verify_calculated_synteny(data, root/'report.html', root)

    def test_same_found_neighbor_cannot_be_drawn_as_two_independent_matches(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder); data = self.fixture(root)
            view = data['synteny']['AnyGene/selected']
            duplicate = dict(source_gene='another-reference', target_gene='own-neighbor', l=0, q=0)
            view['scoringTracks']['reference']['neighbors'].append(dict(gene='another-reference'))
            view['scoringTracks']['pairs'].append(duplicate)
            view['scoreDetails']['lower_assignment'].append(duplicate)
            packet = json.loads((root/'calculated.json').read_text())
            packet['models']['selected']['lower_assignment'].append(duplicate)
            (root/'calculated.json').write_text(json.dumps(packet))
            with self.assertRaisesRegex(ValueError, 'reuses'):
                exporter.verify_calculated_synteny(data, root/'report.html', root)

    def test_unknown_report_template_is_rejected_instead_of_silently_misrouting(self):
        with self.assertRaisesRegex(ValueError, 'supported route handler'):
            exporter.calculated_synteny_report('<html>Different saved report</html>')


if __name__ == '__main__':
    unittest.main()
