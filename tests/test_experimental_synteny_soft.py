import unittest
from genecontext.experimental_synteny_soft import redundancy,hit_quality,soft_breadth,total_score,geometry


def neighbor(g,rank,strand=1):return dict(gene=g,representative=g,rank=rank,relative_strand=strand)
def hit(q,s,g,score=100,cov=1):return dict(query=q,subject=s,gene=g,bitscore=score,evalue=1e-30,coverage_query=cov,coverage_subject=cov)


class SoftSyntenyTest(unittest.TestCase):
 def test_unrelated_neighbors_have_equal_weights(self):
  n={g:neighbor(g,i+1)for i,g in enumerate('abc')};s={g:[hit(g,g,g)]for g in n}
  r=redundancy(n,s);self.assertEqual(r['effective_count'],3);self.assertTrue(all(abs(w-1/3)<1e-12 for w in r['weights'].values()))
 def test_identical_same_flank_copies_share_one_vote(self):
  n={g:neighbor(g,i+1)for i,g in enumerate('abcd')};s={g:[hit(g,h,h)for h in 'abc']if g!='d'else[hit('d','d','d')]for g in n}
  r=redundancy(n,s);self.assertAlmostEqual(sum(r['weights'][g]for g in'abc'),.5);self.assertAlmostEqual(r['weights']['d'],.5)
 def test_orientation_does_not_split_redundancy(self):
  n={'a':neighbor('a',1,1),'b':neighbor('b',2,-1)};s={g:[hit(g,h,h)for h in n]for g in n}
  self.assertAlmostEqual(redundancy(n,s)['effective_count'],1)
 def test_opposite_flanks_remain_distinct(self):
  n={'a':neighbor('a',-1),'b':neighbor('b',1)};s={g:[hit(g,h,h)for h in n]for g in n}
  self.assertEqual(redundancy(n,s)['effective_count'],2)
 def test_partial_coverage_is_continuous(self):
  f=hit('a','b','B',80,.55);r=hit('b','a','A',90,.9)
  self.assertAlmostEqual(hit_quality(f,r,100,100),.44)
  self.assertAlmostEqual(hit_quality(f,r,100,100,coverage_delta=.05,perturb_borderline_only=True),.48)
  self.assertAlmostEqual(hit_quality(f,r,100,100,coverage_delta=-.05,perturb_borderline_only=True),.40)
 def test_weak_significance_does_not_get_a_vote(self):
  f=hit('a','b','B');f['evalue']=1e-8;r=hit('b','a','A')
  self.assertEqual(hit_quality(f,r,100,100),0)
 def test_breadth_reduces_to_binary_tree_coverage_and_is_monotone(self):
  tree=({'a','b','c'},[(frozenset({'a'}),1),(frozenset({'b'}),1),(frozenset({'c'}),1)])
  before=soft_breadth(dict(a=1,b=0,c=0),tree);self.assertEqual(before['lower'],0)
  after=soft_breadth(dict(a=1,b=.5,c=0),tree);self.assertAlmostEqual(after['lower'],1/3)
  more=soft_breadth(dict(a=1,b=.5,c=.5),tree);self.assertGreater(more['lower'],after['lower'])
 def test_unknown_species_keeps_uncertainty(self):
  tree=({'a','b'},[(frozenset({'a'}),1)])
  self.assertEqual(soft_breadth(dict(a=1,b=None),tree),dict(lower=0.,upper=1.,complete=False))
 def test_missing_weight_does_not_renormalize(self):
  b=dict(a=dict(lower=1,upper=1),b=dict(lower=1,upper=1));r=total_score(dict(a=.5,b=.5),dict(a=1,b=0),b)
  self.assertEqual(r['S'],12.5)
  with self.assertRaises(ValueError):total_score(dict(a=.5,b=.5),dict(a=1),b)
 def test_geometry_rewards_orientation_and_position(self):
  ref={'a':neighbor('a',-1),'c':neighbor('c',1)};target={'b':neighbor('b',-1),'d':neighbor('d',1)}
  s={g:[hit(g,g,g)]for g in ref};rr=redundancy(ref,s)
  p=geometry('a','b',ref,target,dict(a=-.5,c=.5),dict(b=-.5,d=.5),{('c','d')},rr)
  self.assertEqual(p['position'],1);self.assertEqual(p['independent_context'],1)
  target['b']['relative_strand']=-1
  bad=geometry('a','b',ref,target,dict(a=-.5,c=.5),dict(b=-.5,d=.5),{('c','d')},rr)
  self.assertEqual(bad['position'],.75)

if __name__=='__main__':unittest.main()
