"""Scientific invariants for the experimental bounded conservation index."""
import json
import math
import random
import unittest

from genecontext.conservation_score import (Interval, WeightedCDF, FrozenCalibrator,
    build_alignment_profile, alignment_architecture, synteny_ensemble,directed_context_retention)


class ConservationScoreTests(unittest.TestCase):
    def setUp(self):
        self.weights = {'query':.25, 'one':.25, 'two':.5}

    def test_identical_deletion_insertion_and_identity_independence(self):
        p = build_alignment_profile({'one':'AAAA--','two':'AAAA--'},self.weights,exclude_species='query')
        self.assertEqual(alignment_architecture('AAAA--',p)['A'],[1,1])
        self.assertEqual(alignment_architecture('TTTT--',p)['A'],[1,1])
        self.assertEqual(alignment_architecture('XXAA--',p)['A'],[1,1])
        self.assertEqual(alignment_architecture('AA----',p)['A'],[.5,.5])
        self.assertEqual(alignment_architecture('AAAAAA',p)['A'],[4/6,4/6])

    def test_missing_peer_bounds_contain_full_observation(self):
        complete = build_alignment_profile({'one':'AA--','two':'AAAA'},self.weights,exclude_species='query')
        partial = build_alignment_profile({'one':'AA--'},self.weights,exclude_species='query')
        for q in ['AA--','AAAA','--AA']:
            exact=alignment_architecture(q,complete)['A'][0]
            low,high=alignment_architecture(q,partial)['A']
            self.assertLessEqual(low,exact);self.assertGreaterEqual(high,exact)

    def test_query_excluded_and_profile_sealed(self):
        rows={'query':'TTTT','one':'AAAA','two':'AAAA'}
        p=build_alignment_profile(rows,self.weights,exclude_species='query')
        rows['query']='----'
        self.assertEqual(p,build_alignment_profile(rows,self.weights,exclude_species='query'))
        p['occupancy_lower'][0]=0
        with self.assertRaises(ValueError):alignment_architecture('AAAA',p)

    def test_fixed_reference_weights_no_available_case_renormalization(self):
        s=synteny_ensemble('query',self.weights,{'one':1})
        self.assertAlmostEqual(s['S'][0],1/3);self.assertAlmostEqual(s['S'][1],1)
        self.assertAlmostEqual(s['missing_reference_mass'],2/3)
        exact=synteny_ensemble('query',self.weights,{'one':1,'two':0})
        self.assertEqual(exact['S'],[1/3,1/3])
        with self.assertRaises(ValueError):synteny_ensemble('query',self.weights,{'query':1})
        with self.assertRaises(ValueError):synteny_ensemble('query',self.weights,{'foreign':1})
        self.assertEqual(synteny_ensemble('outside',self.weights,{'query':1,'one':1,'two':1})['S'],[1,1])

    def test_indexed_cdf_agrees_with_naive_weighted_kernel(self):
        rng=random.Random(42)
        vals=[rng.choice([0,.2,.7,1]) for _ in range(40)];weights=[rng.random()+.01 for _ in vals]
        for d in [0,.02,.05,.5]:
            cdf=WeightedCDF(vals,weights,d)
            for x in [0,.01,.2,.7,.99,1]:
                kernel=lambda v: (float(v<x)+.5*float(v==x)) if not d else max(0,min(1,.5+(x-v)/(2*d)))
                expected=sum(w*kernel(v) for v,w in zip(vals,weights))/sum(weights)
                self.assertAlmostEqual(cdf(x),expected,places=11)

    def test_frozen_roundtrip_batch_invariance_and_contribution_sum(self):
        records=[dict(id=str(i),group=str(i),components={a:i/10 for a in 'BASD'}) for i in range(1,10)]
        cal=FrozenCalibrator.fit(records,scope='test',bandwidths=dict(B=0,A=.05,S=0,D=0))
        same=FrozenCalibrator(json.loads(json.dumps(cal.to_dict())))
        q=dict(B=.8,A=.99,S=.4,D=None)
        first=cal.score(q)
        cal.score(dict(B=.1,A=.1,S=.1,D=.1))
        self.assertEqual(first,cal.score(q));self.assertEqual(first,same.score(q))
        for side in [0,1]:self.assertAlmostEqual(first['index_100'][side],sum(v[side] for v in first['contributions_25'].values()))
        broken=cal.to_dict();broken['records'][0]['components']['A']=[0,1]
        with self.assertRaises(ValueError):FrozenCalibrator(broken)

    def test_bounded_calibration_and_bandwidth_lipschitz(self):
        rows=[dict(id=str(i),group=str(i),components={a:[i/20,(i+2)/20] for a in 'BASD'}) for i in range(1,10)]
        cal=FrozenCalibrator.fit(rows,scope='test',bandwidths=dict(B=0,A=.05,S=0,D=0))
        for lo in [.1,.3,.7]:
            q={a:[lo,lo+.1] for a in 'BASD'};s=cal.score(q)
            for v in s['contributions_25'].values():self.assertLessEqual(v[0],v[1])
        base=cal.transform(dict(B=.5,A=.5,S=.5,D=.5))['A']
        changed=cal.transform(dict(B=.5,A=.501,S=.5,D=.5))['A']
        self.assertLessEqual(changed.lower-base.lower,.001/(2*.05)+1e-12)

    def test_invalid_bounds_and_missing_axis_rejected(self):
        for value in [(float('nan'),1),(.7,.2),(-1,1),(0,2),(True,1)]:
            with self.assertRaises(ValueError):Interval(*value)
        with self.assertRaises(ValueError):FrozenCalibrator.fit([dict(id='x',group='x',components={'B':.5})],scope='test')

    def test_component_contract_prevents_mixing_score_versions(self):
        record=dict(id='x',group='g',components={a:.5 for a in 'BASD'})
        contract={a:a+'-v1' for a in 'BASD'}
        cal=FrozenCalibrator.fit([record],scope='test',feature_contract=contract)
        with self.assertRaises(ValueError):cal.score(record['components'])
        wrong=contract|{'S':'nearest-v0'}
        with self.assertRaises(ValueError):cal.score(record['components'],feature_contract=wrong)
        self.assertEqual(cal.score(record['components'],feature_contract=contract)['status'],'experimental')

    def test_neighbor_matching_is_global_and_one_to_one(self):
        rows=[dict(source_gene=a,target_gene=b,placed_quality=q) for a,b,q in [('a','x',.8),('b','x',.9),('b','y',.7)]]
        s=directed_context_retention(rows,rows,{'a':.5,'b':.5})
        self.assertAlmostEqual(s['S'][0],.75)
        self.assertEqual(len({p['target_gene'] for p in s['lower_pairs']}),2)
        self.assertEqual(s,directed_context_retention(rows+rows,rows+rows,{'a':.5,'b':.5}))
        self.assertEqual(directed_context_retention([],[],{'a':1})['S'],[0,0])
        self.assertEqual(directed_context_retention([],[],{'a':1},available=False)['S'],[0,1])

    def test_neighbor_upper_bound_and_incomplete_reference_flag(self):
        lo=[dict(source_gene='a',target_gene='x',placed_quality=.2)]
        hi=[dict(source_gene='a',target_gene='x',placed_quality=.8)]
        self.assertEqual(directed_context_retention(lo,hi,{'a':1})['S'],[.2,.8])
        with self.assertRaises(ValueError):directed_context_retention(hi,lo,{'a':1})
        records=[dict(id=str(i),group=str(i),components=dict(B=.5,A=.5,S=None,D=.5)) for i in range(12)]
        cal=FrozenCalibrator.fit(records,scope='test')
        result=cal.score(records[0]['components'])
        self.assertEqual(result['reference_groups'],12)
        self.assertEqual(result['reference_complete_groups'],0)
        self.assertTrue(result['insufficient_reference_groups'])


if __name__=='__main__':unittest.main()
