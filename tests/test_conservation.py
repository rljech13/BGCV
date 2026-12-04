"""Manuscript examples and counterexamples for fixed B/A/S/D budgets."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from genecontext.conservation import (alignment_component, attach_scores, blast_component,
                                      choose_references, structure_component)


def ref():
    return dict(id='query', aliases=['q'],sequence_ids=['query'],protein_sha256=hashlib.sha256(b'MACD').hexdigest())


class Conservation(unittest.TestCase):
    def test_blast_uses_fixed_reference_then_bitscore_and_evalue(self):
        hits=[dict(subject='q',bitscore=100,evalue=1e-9,identity=.8,coverage_query=1,coverage_subject=.5),
              dict(subject='q',bitscore=100,evalue=1e-10,identity=.6,coverage_query=1,coverage_subject=.5),
              dict(subject='other',bitscore=1000,evalue=0,identity=1,coverage_query=1,coverage_subject=1)]
        self.assertAlmostEqual(blast_component(hits,ref())['points'],7.5)
        self.assertEqual(blast_component([dict(hits[0],identity=0)],ref())['points'],0)
        self.assertIsNone(blast_component([],ref())['points'])

    def test_invalid_top_hit_does_not_fall_back_to_a_more_favorable_hit(self):
        hits=[dict(subject='q',bitscore=100,evalue=0,identity='nan'),
              dict(subject='q',bitscore=90,evalue=0,identity=1,coverage_query=1,coverage_subject=1)]
        self.assertIsNone(blast_component(hits,ref())['points'])

    def test_alignment_excludes_queries_special_cases_and_the_same_assembly(self):
        rows=[dict(model_id=k,group='g',genome_id=g,classification=c)for k,g,c in
              [('a','one','primary_target'),('b','two','primary_target'),('c','three','primary_target'),
               ('alternate','one','special_case'),('paralog','four','special_case')]]
        aligned={'a':'MACDXX','b':'MACD--','c':'MACD--','alternate':'----AA','paralog':'----AA','query':'----AA'}
        sequences={k:v.replace('-','')for k,v in aligned.items()}
        result=alignment_component('a','g','one',rows,{'g':aligned},sequences)
        self.assertEqual(result['points'],25)
        self.assertEqual(result['measurements']['peers'],['b','c'])
        self.assertEqual(result['measurements']['model_residues'],4)  # X is not canonical.
        rows[2]['classification']='special_case'
        self.assertIsNone(alignment_component('a','g','one',rows,{'g':aligned},sequences)['points'])

    def test_alignment_keeps_the_full_model_denominator(self):
        rows=[dict(model_id=k,group='g',genome_id=k,classification='primary_target')for k in 'abc']
        aligned={'a':'MACDAA','b':'MACD--','c':'MACD--'}
        result=alignment_component('a','g','a',rows,{'g':aligned},{k:v.replace('-','')for k,v in aligned.items()})
        self.assertAlmostEqual(result['points'],25*4/6)

    def test_structure_uses_full_chains_not_confidence_filtered_or_best_reference(self):
        pair=dict(sequence_a='a',sequence_b='query',scope='full_chain',status='computed',
                  same_protein_sequence=False,tm_score_a=.8,tm_score_b=.6,coverage_full_a=1,coverage_full_b=.5)
        rows=[pair,dict(pair,scope='plddt_ge70',tm_score_a=1,tm_score_b=1,coverage_full_b=1),
              dict(pair,sequence_b='other',tm_score_a=1,tm_score_b=1,coverage_full_b=1)]
        sequences={'a':'MACDAA','query':'MACD'}
        self.assertAlmostEqual(structure_component('a',ref(),sequences,rows)['points'],7.5)
        sequences['a']='MACD'
        same = structure_component('a', ref(), sequences, [])
        self.assertEqual(same['points'], 25)
        self.assertEqual(same['measurements']['source'], 'reference_sequence_identity')

    def test_ambiguous_references_are_unknown_until_fixed(self):
        refs=[dict(id='q',group='g'),dict(id='r',group='g')];seq={'q':'MACD','r':'MACE'}
        self.assertIsNone(choose_references(refs,seq,['g'])['g'])
        self.assertEqual(choose_references(refs,seq,['g'],{'g':'q'})['g']['id'],'q')
        with self.assertRaises(ValueError):choose_references(refs,seq,['g'],{'typo':'q'})

    def test_missing_components_keep_fixed_budget_and_exclude_tree_points(self):
        rows=[dict(model_id=k,group='g',gene='g',genome_id=k,classification='primary_target',
              synteny_score=dict(S=None,lower=5.,upper=10.,status='partial_comparison',assessed_comparison_mass=.5,method='joint-neighbor-gsc-v1'),tree_score=15)
              for k in 'abc']
        sequences={k:'MACDAA' for k in 'abc'};sequences['query']='MACD'
        hits={k:[dict(subject='query',bitscore=100,evalue=0,identity=.8,coverage_query=.5,coverage_subject=1)]for k in 'abc'}
        with tempfile.TemporaryDirectory() as folder:
            result=attach_scores(folder,rows,{'g':{k:sequences[k] for k in 'abc'}},sequences,
                                 [dict(id='query',group='g')],hits,[])
            self.assertFalse(result['tree_included'])
            self.assertEqual(rows[0]['score_earned_100'], 35)
            self.assertEqual(rows[0]['score_assessed_max'], 50)
            self.assertEqual(rows[0]['score_label'], '35.0*')
            self.assertIsNone(rows[0]['score_synteny_25'])
            self.assertIsNone(rows[0]['score_structure_25'])
            self.assertTrue((Path(folder)/'conservation_scores.tsv').is_file())
            saved=json.loads((Path(folder)/'conservation_scores.json').read_text())
            self.assertEqual(saved['models']['a']['fingerprint'],rows[0]['score_fingerprint'])
            self.assertEqual(saved['models']['a']['synteny_method'],'joint-neighbor-gsc-v1')

    def test_direct_score_preserves_a_measured_zero(self):
        from genecontext.point_scoring import direct_score
        result = direct_score(dict(B=.5, A=1, S=0, D=None))
        self.assertEqual(result['contributions_25'], dict(B=12.5, A=25, S=0, D=None))
        self.assertEqual(result['index_100'], 37.5)
        self.assertEqual(result['assessed_max'], 75)

    def test_changed_reference_or_sequence_invalidates_the_fingerprint(self):
        def calculate(root,sequence):
            rows=[dict(model_id='a',group='g',gene='g',genome_id='a',classification='primary_target')]
            return attach_scores(root,rows,{'g':{'a':'MACDAA'}},{'a':'MACDAA','query':sequence},[dict(id='query',group='g')],{},[])['fingerprint']
        with tempfile.TemporaryDirectory() as folder:
            self.assertNotEqual(calculate(folder,'MACD'),calculate(folder,'MACE'))

    def test_reference_file_and_implementation_are_checked_before_reuse(self):
        from genecontext.conservation import verify_scores
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);configuration=root/'references.json'
            configuration.write_text(json.dumps(dict(schema='gcf_score_references_v1',references={'g':'q'})))
            rows=[dict(model_id='a',group='g',genome_id='a',classification='primary_target')]
            attach_scores(root,rows,{'g':{'a':'MACE'}},{'a':'MACE','q':'MACD'},[dict(id='q',group='g')],{},[],reference_file=configuration)
            self.assertEqual(verify_scores(root,configuration)['maximum'],100)
            configuration.write_text(json.dumps(dict(schema='gcf_score_references_v1',references={'g':'different'})))
            with self.assertRaisesRegex(ValueError,'references changed'):verify_scores(root,configuration)

    def test_native_reference_configuration_is_bound_even_when_s_is_disabled(self):
        from genecontext.synteny_auto import runtime_identity
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);config=root/'references.json';config.write_text('first')
            runtime=root/'synteny.runtime.json';runtime.write_text(json.dumps(dict(schema='gcf_synteny_runtime_v1',options=dict(synteny_mode='none',score_references=str(config)))))
            (root/'seal.json').write_text(json.dumps({runtime.name:hashlib.sha256(runtime.read_bytes()).hexdigest()}))
            first=runtime_identity(root);config.write_text('second')
            self.assertNotEqual(first,runtime_identity(root))


if __name__=='__main__':unittest.main()
