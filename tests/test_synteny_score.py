import copy
import importlib.util
import json
import math
from pathlib import Path
import tempfile
import unittest

from genecontext.experimental_synteny import Node,parse_species_tree
from genecontext.phylogenetic_weights import gsc_weights,prune_with_lengths
from genecontext.species_frame import frame_from_tree,ResearchCache,automatic_frame
from genecontext.synteny_score import (EVIDENCE_SCHEMA,score_packet,is_current,
    validate_frame,seal_frame,file_sha)


def edge(a='a',b='b',q=1.,p=1.):
    return dict(source_gene=a,target_gene=b,supported_quality=q,placed_quality=q*p)


def fixture():
    tree=parse_species_tree('(A:1,B:1,C:1);',rooted=True)
    frame=frame_from_tree(tree,[dict(id=s,name=s,taxid=i+1)for i,s in enumerate(['A','B','C'])],dict(source='synthetic_test',units='relative_time'))
    packet=dict(schema=EVIDENCE_SCHEMA,reference=dict(id='synthetic_reference',weights={'a':1.}),
        witnesses={'A':[edge(b='self')],'B':[edge(b='b')],'C':[edge(b='c',q=.5)]},
        models=[dict(id='model',species='A',available=True,candidates=[edge(b='local',q=.8)])])
    return packet,frame


class SpeciesWeightTests(unittest.TestCase):
    def test_published_gsc_example(self):
        tree=parse_species_tree('((A:2,B:2):3,C:5);',rooted=True)
        weights=gsc_weights(tree)
        self.assertAlmostEqual(weights['A'],3.5/12)
        self.assertAlmostEqual(weights['B'],3.5/12)
        self.assertAlmostEqual(weights['C'],5/12)

    def test_zero_distance_duplicates_share_budget(self):
        first=parse_species_tree('((A:2,B:2):3,C:5);',rooted=True)
        duplicate=parse_species_tree('(((A:0,Acopy:0):2,B:2):3,C:5);',rooted=True)
        a,b=gsc_weights(first),gsc_weights(duplicate)
        self.assertAlmostEqual(a['A'],b['A']+b['Acopy'])
        self.assertAlmostEqual(a['B'],b['B']);self.assertAlmostEqual(a['C'],b['C'])

    def test_scale_and_input_order_invariance(self):
        a=gsc_weights(parse_species_tree('((A:2,B:2):3,C:5);',rooted=True))
        b=gsc_weights(parse_species_tree('(C:500,(B:200,A:200):300);',rooted=True))
        for s in a:self.assertAlmostEqual(a[s],b[s])

    def test_pruning_preserves_distances(self):
        tree=parse_species_tree('(((A:1,B:1):2,C:3):2,D:5);',rooted=True)
        kept=prune_with_lengths(tree,{'A','C','D'})
        self.assertEqual(kept.tips,{'A','C','D'})
        gsc_weights(kept)  # rejects lost path length/non-ultrametric pruning

    def test_bad_lengths_not_fabricated(self):
        for text in ['(A,B);','(A:0,B:0);','(A:1,B:2);']:
            with self.assertRaises(ValueError):gsc_weights(parse_species_tree(text,rooted=True))

    def test_frame_rejects_hidden_manual_weights(self):
        _,frame=fixture();frame.pop('fingerprint');frame['species_weights']={'A':.2,'B':.3,'C':.5}
        with self.assertRaises(ValueError):seal_frame(frame)

    def test_cache_corruption_is_rejected(self):
        with tempfile.TemporaryDirectory()as td:
            cache=ResearchCache(td,offline=True)
            with self.assertRaises(ValueError):cache('https://example.invalid/api')
            from genecontext.synteny_score import digest
            key=dict(url='https://example.invalid/api',payload=None)
            p=Path(td)/(digest(key)+'.json');p.write_text(json.dumps(dict(request=key,body={'age':1},body_sha256='wrong')))
            with self.assertRaises(ValueError):cache(key['url'])

    def test_automatic_frame_uses_independent_sources_without_user_tree(self):
        def fetch(url,payload=None):
            if url.endswith('tnrs/match_names'):
                return {'results':[{'matches':[{'search_string':s,'taxon':{'ott_id':i,'tax_sources':['ncbi:'+str(i)]}}]}for s,i in [('A',1),('B',2)]]}
            if url.endswith('induced_subtree'):return {'newick':'(ott1,ott2)ott3;','synth_id':'synthetic_test'}
            if 'mrca/id/'in url:return dict(found_ids=[1,2],adjusted_age=10.)
            raise AssertionError(url)
        frame=automatic_frame([dict(id='A',name='A',taxid=1),dict(id='B',name='B',taxid=2)],fetch)
        self.assertEqual(frame['species_weights'],{'A':.5,'B':.5})
        self.assertEqual(frame['provenance']['topology'],'OpenTree')
        self.assertEqual(frame['provenance']['dating'],'TimeTree')

    def test_missing_split_age_never_becomes_an_invented_time(self):
        def fetch(url,payload=None):
            if url.endswith('tnrs/match_names'):
                return {'results':[{'matches':[{'search_string':s,'taxon':{'ott_id':i,'tax_sources':['ncbi:'+str(i)]}}]}for s,i in [('A',1),('B',2)]]}
            if url.endswith('induced_subtree'):return {'newick':'(ott1,ott2)ott3;'}
            if 'mrca/id/'in url:return dict(found_ids=[1],adjusted_age=10.)
            if url.endswith('taxonomy/taxon_info'):return dict(tax_sources=[])
            raise AssertionError(url)
        with self.assertRaisesRegex(ValueError,'No independent age'):
            automatic_frame([dict(id='A',name='A',taxid=1),dict(id='B',name='B',taxid=2)],fetch)


@unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
class SyntenyScoreTests(unittest.TestCase):
    def test_focal_does_not_confirm_itself(self):
        packet,frame=fixture();first=score_packet(packet,frame)
        self.assertAlmostEqual(first['models'][0]['S'],15.)
        packet['witnesses']['A']=[]
        self.assertAlmostEqual(score_packet(packet,frame)['models'][0]['S'],15.)

    def test_missing_is_interval_not_false_zero_or_pruning(self):
        packet,frame=fixture();packet['witnesses']['C']=None
        row=score_packet(packet,frame)['models'][0]
        self.assertIsNone(row['S']);self.assertEqual(row['status'],'partial_comparison')
        self.assertAlmostEqual(row['lower'],10.);self.assertAlmostEqual(row['upper'],20.)
        self.assertAlmostEqual(row['assessed_comparison_mass'],.5)

    def test_unavailable_local_window_stays_unknown(self):
        packet,frame=fixture();packet['models'][0]['available']=False
        packet['models'][0]['unavailable_reason']='Self-calibration missing despite complete genomic window'
        row=score_packet(packet,frame)['models'][0]
        self.assertIsNone(row['S']);self.assertEqual((row['lower'],row['upper']),(0.,25.))
        self.assertEqual(row['status'],'unavailable_local_evidence')
        self.assertIn('complete genomic window',row['reason'])

    def test_filtering_cards_does_not_prune_comparison_frame(self):
        packet,frame=fixture();before=score_packet(packet,frame)['models'][0]['S']
        packet['models'].append(dict(id='other_card',species='B',available=True,candidates=[edge(b='other',q=.7)]))
        result=score_packet(packet,frame)
        self.assertAlmostEqual(result['models'][0]['S'],before)

    def test_changed_sources_never_display_old_number(self):
        with tempfile.TemporaryDirectory()as td:
            p=Path(td)/'protein.fa';p.write_text('AAAA')
            packet,frame=fixture();packet['dependencies']=[dict(path='protein.fa',sha256=file_sha(p))]
            result=score_packet(packet,frame,data_root=td);self.assertTrue(is_current(result,packet,frame,data_root=td))
            p.write_text('AAAAA')
            self.assertFalse(is_current(result,packet,frame,data_root=td))
            new=score_packet(packet,frame,data_root=td)
            self.assertEqual(new['status'],'stale_inputs');self.assertIsNone(new['models'][0]['S'])

    def test_changed_data_and_forged_score_rejected(self):
        packet,frame=fixture();saved=score_packet(packet,frame)
        modified=copy.deepcopy(packet);modified['models'][0]['candidates'][0]['placed_quality']=.7
        self.assertFalse(is_current(saved,modified,frame))
        saved['models'][0]['S']=25
        self.assertFalse(is_current(saved,packet,frame))

    def test_duplicate_physical_pairs_never_add_points(self):
        packet,frame=fixture();original=score_packet(packet,frame)['models'][0]['S']
        packet['models'][0]['candidates']*=3
        packet['witnesses']['B']*=3
        self.assertAlmostEqual(score_packet(packet,frame)['models'][0]['S'],original)

    def test_same_target_cannot_confirm_two_source_neighbors(self):
        packet,frame=fixture();packet['reference']['weights']={'a':.5,'b':.5}
        packet['models'][0]['candidates']=[edge(a=a,b='one_local')for a in ['a','b']]
        packet['witnesses']={s:[edge(a=a,b='one_peer')for a in ['a','b']]for s in ['A','B','C']}
        self.assertAlmostEqual(score_packet(packet,frame)['models'][0]['S'],12.5)

    def test_positive_confirmation_weakening_cannot_increase_score(self):
        packet,frame=fixture();before=score_packet(packet,frame)['models'][0]['S']
        packet['witnesses']['B'][0]['supported_quality']=.5;packet['witnesses']['B'][0]['placed_quality']=.5
        after=score_packet(packet,frame)['models'][0]['S'];self.assertLessEqual(after,before)
        packet['models'][0]['candidates']=[]
        self.assertEqual(score_packet(packet,frame)['models'][0]['S'],0.)

    def test_upper_bound_stays_in_25_and_reference_not_special_cased(self):
        packet,frame=fixture()
        for records in [packet['models'][0]['candidates'],*packet['witnesses'].values()]:
            for e in records:e['supported_quality']=e['placed_quality']=1.
        self.assertAlmostEqual(score_packet(packet,frame)['models'][0]['S'],25.)


if __name__=='__main__':unittest.main()
