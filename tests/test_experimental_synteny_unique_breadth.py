import unittest
from genecontext.experimental_synteny_unique_breadth import allocate_neighbors
from genecontext.experimental_synteny_soft import soft_breadth,total_score


def hit(a,b,q,l):return dict(source_gene=a,target_gene=b,supported_quality=q,placed_quality=l)


class UniqueBreadthTest(unittest.TestCase):
 def test_one_target_does_not_confirm_two_sources(self):
  p=allocate_neighbors([hit('a','x',1,1),hit('b','x',.9,.9)],{'a':.5,'b':.5})
  self.assertEqual(sum(v>0 for v in p['observed'].values()),1);self.assertEqual(p['observed']['b'],0)
 def test_global_alternative_retains_both_sources(self):
  p=allocate_neighbors([hit('a','x',1,1),hit('a','y',.9,.9),hit('b','x',.8,.8)],{'a':.5,'b':.5})
  self.assertEqual(p['best']['a']['target_gene'],'y');self.assertEqual(p['best']['b']['target_gene'],'x')
 def test_presence_and_position_use_the_same_pair(self):
  p=allocate_neighbors([hit('a','x',1,.4),hit('a','y',.8,.7)],{'a':1})
  self.assertEqual(p['observed']['a'],.8);self.assertEqual(p['placed']['a'],.7)
 def test_unmatched_does_not_renormalize(self):
  p=allocate_neighbors([hit('a','x',1,1)],{'a':.25,'b':.75})
  self.assertEqual(p['objective'],.25)
 def test_records_order_and_duplicates_do_not_change_allocation(self):
  rr=[hit('a','x',1,1),hit('a','y',1,1),hit('b','x',1,1),hit('b','y',1,1)];w={'a':.5,'b':.5}
  self.assertEqual(allocate_neighbors(rr,w),allocate_neighbors(list(reversed(rr+rr)),w))
 def test_no_context_no_allocated_support(self):
  p=allocate_neighbors([hit('a','x',0,0)],{'a':1});self.assertEqual(p['best'],{})
 def test_exact_self_reference_is_identity(self):
  p=allocate_neighbors([hit(g,g,1,1)for g in'ab'],{'a':.5,'b':.5});self.assertEqual(p['observed'],{'a':1,'b':1})
 def test_allocated_presence_reduces_breadth(self):
  tree=(frozenset('xyz'),[(frozenset('x'),1),(frozenset('y'),1),(frozenset('z'),1)])
  self.assertLess(soft_breadth(dict(x=1,y=0,z=0),tree)['lower'],soft_breadth(dict(x=1,y=1,z=1),tree)['lower'])
 def test_unknown_species_is_not_zero(self):
  tree=(frozenset('xy'),[(frozenset('x'),1)])
  b=soft_breadth(dict(x=1,y=None),tree);self.assertEqual((b['lower'],b['upper']),(0,1))
 def test_invalid_q_l_rejected(self):
  with self.assertRaises(ValueError):allocate_neighbors([hit('a','x',.4,.8)],{'a':1})

if __name__=='__main__':unittest.main()
