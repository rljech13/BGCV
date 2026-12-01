import unittest
from genecontext.experimental_synteny_window_product import local_window,window_breadth,window_product


def edge(a,b,value):return dict(source_gene=a,target_gene=b,placed_quality=value)
TREE=(frozenset('xyz'),[(frozenset('x'),1),(frozenset('y'),1),(frozenset('z'),1)])


class WindowProductTest(unittest.TestCase):
 def test_one_target_used_once(self):
  p=local_window([edge('a','u',1),edge('b','u',.9)],{'a':.5,'b':.5});self.assertEqual(p['L'],12.5);self.assertEqual(len(p['pairs']),1)
 def test_global_alternative_is_used(self):
  p=local_window([edge('a','u',1),edge('a','v',.9),edge('b','u',.8)],{'a':.5,'b':.5});self.assertAlmostEqual(p['L'],21.25)
 def test_missing_is_unknown(self):
  local={s:dict(similarity=v)for s,v in dict(x=1,y=.5,z=None).items()};b=window_breadth(local,TREE);self.assertGreater(b['upper'],b['lower']);self.assertIsNone(window_product(dict(L=None),b)['S'])
 def test_removal_cannot_increase_any_score(self):
  w={'a':.5,'b':.5};old=local_window([edge('a','u',1),edge('b','u',.9),edge('a','v',.8)],w);new=local_window([edge('b','u',.9),edge('a','v',.8)],w)
  oo=dict(x=dict(L=25,similarity=1),y=old,z=dict(L=10,similarity=.4));nn=dict(oo,y=new);b0=window_breadth(oo,TREE);b1=window_breadth(nn,TREE)
  for s in oo:self.assertLessEqual(window_product(nn[s],b1)['lower'],window_product(oo[s],b0)['lower']+1e-12)
 def test_weaker_edge_cannot_increase_score(self):
  w={'a':1};before=local_window([edge('a','u',.8),edge('a','v',.79)],w);after=local_window([edge('a','u',.792),edge('a','v',.79)],w);self.assertLessEqual(after['L'],before['L'])
 def test_duplicate_and_permutation_invariance(self):
  r=[edge('a','u',1),edge('a','v',1),edge('b','u',1),edge('b','v',1)];w={'a':.5,'b':.5};self.assertEqual(local_window(r,w),local_window(list(reversed(r+r)),w))
 def test_same_optimal_value_same_breadth_despite_labels(self):
  r1=local_window([edge('a','u',1),edge('b','u',1)],{'a':.5,'b':.5});r2=local_window([edge('a','v',1),edge('b','v',1)],{'a':.5,'b':.5});self.assertEqual(r1['similarity'],r2['similarity'])
 def test_fixed_denominator(self):
  self.assertEqual(local_window([edge('a','u',1)],{'a':.2,'b':.8})['L'],5)
 def test_reference_self_score(self):
  self.assertEqual(local_window([edge('a','a',1),edge('b','b',1)],{'a':.5,'b':.5})['L'],25)
 def test_invalid_edge_rejected(self):
  with self.assertRaises(ValueError):local_window([edge('a','u',-1)],{'a':1})

if __name__=='__main__':unittest.main()
