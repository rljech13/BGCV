import copy
import csv
import io
import json
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

from genecontext import score_heatmap as H


def row(mid='m1', genome='assembly-1', value=35., separate=False):
    return dict(group='factor',gene='Factor',genome_id=genome,species='Species one',model_id=mid,
                original_model=mid,classification='special_case' if separate else 'primary_target',
                score_profile=dict(label='35.0*',earned=value,status='partial',assessed_max=50,
                    components={k:dict(points=v,reason='No exact structure' if k=='structure' else '')
                                for k,v in zip(H.AXES.values(),[10.,25.,None,None])}))


class HeatmapTests(unittest.TestCase):
    def test_all_physical_copies_and_alternative_are_preserved(self):
        source=[row('copy-b'),row('copy-a'),row('isoform',separate=True),row('assembly-two','assembly-2')]
        before=copy.deepcopy(source);data=H.matrix([H.model_entry(r) for r in source])
        self.assertEqual(source,before)
        self.assertEqual(len(data['columns']),2)  # Same species name is not the assembly identity.
        self.assertEqual(len(data['entries']),4)
        self.assertEqual(len(data['rows']),3)
        self.assertTrue(data['rows'][-1]['separate'])
        xml=ET.fromstring(H.svg(data))
        self.assertCountEqual([n.attrib['data-model-id'] for n in xml.iter() if 'data-model-id' in n.attrib],['copy-a','copy-b','isoform','assembly-two'])
        html=H.render(data)
        self.assertEqual(html.count('data-model-id='),4)
        self.assertIn('No selected model',html)

    def test_fixed_budget_zero_and_unknown_are_distinct(self):
        low=row(value=0);unknown=row('unknown',value=None)
        data=H.matrix([H.model_entry(low),H.model_entry(unknown)])
        self.assertIn('>0.0</strong>',H.render(data));self.assertIn('>NA</strong>',H.render(data))
        self.assertNotEqual(H.colour(0),H.colour(None))
        a=H.model_entry(row(value=40));b=H.model_entry(row('complete',value=40));b['assessed_max']=100
        data=H.matrix([a,b]);self.assertEqual(data['entries'][0]['value'],40)
        self.assertEqual(data['entries'][1]['value'],40)
        self.assertIn('40.0/100',H.render(data));self.assertNotIn('40.0/50',H.render(data))
        self.assertEqual(H.colour(100),'#591f4f')

    def test_explicit_unknown_components_and_unsafe_input(self):
        entry=H.model_entry(row());self.assertEqual(entry['missing'],['S','D'])
        for bad in [float('nan'),float('inf'),101,-1,True]:
            with self.assertRaises(ValueError):H.matrix([dict(entry,value=bad)])
        with self.assertRaises(ValueError):H.matrix([entry,entry])
        with self.assertRaises(ValueError):H.matrix([dict(entry,href='javascript:alert(1)')])
        data=H.matrix([dict(entry,model_label='</script><img onerror=alert(1)>')])
        self.assertNotIn('</script><img',H.render(data));ET.fromstring(H.svg(data))

    def test_project_overview_keeps_every_copy_in_exports(self):
        from genecontext.project_report import conservation_matrix
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);genomes=root/'genomes.tsv';genomes.write_text('genome_id\tspecies\nassembly-1\tSpecies one\nassembly-2\tSpecies one\n')
            source=[row('copy-a'),row('copy-b'),row('isoform',separate=True)]
            (root/'evidence.json').write_text(json.dumps({'rows':source}))
            project=SimpleNamespace(root=root,genomes=genomes,targets={'factor':{'gene':'Factor'}},current=lambda *a:{'output':str(root)},options=lambda *a:{})
            with patch('genecontext.conservation.verify_scores'):
                result=conservation_matrix(project,[dict(target='factor',stage='stage4',status='completed')],{})
            cells=list(csv.DictReader(io.StringIO(result['tables']['project-conservation-cells.tsv'].decode()),delimiter='\t'))
            self.assertCountEqual([r['model_id'] for r in cells if r['model_id']],['copy-a','copy-b','isoform'])
            self.assertEqual(result['html'].count('data-model-id='),3)
            ET.fromstring(result['tables']['project-conservation.svg'])

    def test_cli_export_is_offline_and_uses_same_preloaded_renderer(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'input.json';source.write_text(json.dumps({'rows':[row()]}));out=root/'out'
            with patch('genecontext.tools.Runner.run',side_effect=AssertionError('No scientific jobs')):
                self.assertEqual(H.run(SimpleNamespace(input=str(source),out=str(out),lang='en')),0)
            self.assertIn('data-model-id="m1"',(out/'index.html').read_text())
            self.assertFalse(json.loads((out/'manifest.json').read_text())['calculations_started'])
            self.assertEqual(len(list(csv.DictReader(io.StringIO((out/'heatmap.tsv').read_text()),delimiter='\t'))),1)
            with self.assertRaises(ValueError):H.run(SimpleNamespace(input=str(source),out=str(out),lang='en'))


if __name__=='__main__':unittest.main()
