"""An exported score must show its own model, reference and assignment."""
import copy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('saved_demo_export',
    Path(__file__).resolve().parents[1]/'scripts/export_saved_demo.py')
exporter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(exporter)


class SavedSyntenyExport(unittest.TestCase):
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
