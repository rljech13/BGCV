import itertools,math,random,unittest
from genecontext.experimental_synteny_assignment import maximum_assignment,score_one_use


def brute(edges):
 values={}
 for a,b,v in edges:values[a,b]=max(v,values.get((a,b),0))
 sources=sorted({a for a,b in values});targets=sorted({b for a,b in values});best=0
 for assignments in itertools.product([None]+targets,repeat=len(sources)):
  used=[b for b in assignments if b is not None]
  if len(used)!=len(set(used)):continue
  best=max(best,sum(values.get((a,b),0)for a,b in zip(sources,assignments)))
 return best


class AssignmentTest(unittest.TestCase):
 def test_global_optimum_beats_greedy(self):
  r=maximum_assignment([('a','x',10),('a','y',9),('b','x',8)])
  self.assertEqual(r['objective'],17)
  self.assertEqual({(p['source_gene'],p['target_gene'])for p in r['pairs']},{('a','y'),('b','x')})
 def test_competing_sources_use_one_target_once(self):
  r=maximum_assignment([('a','x',4),('b','x',3),('c','x',2)])
  self.assertEqual(r['objective'],4);self.assertEqual(len(r['pairs']),1)
 def test_one_source_cannot_vote_twice(self):
  self.assertEqual(maximum_assignment([('a','x',4),('a','y',3)])['objective'],4)
 def test_incomplete_graph_and_empty(self):
  self.assertEqual(maximum_assignment([],['a','b'])['pairs'],[])
  self.assertEqual(maximum_assignment([('a','x',2)],['a','b','c'])['objective'],2)
 def test_duplicates_and_order_invariance(self):
  edges=[('a','x',1),('a','y',1),('b','x',1),('b','y',1)]
  expected=maximum_assignment(edges)
  for perm in itertools.permutations(edges):self.assertEqual(maximum_assignment([*perm,*perm]),expected)
 def test_exact_against_exhaustive_search(self):
  rng=random.Random(20261128)
  for n in range(1,5):
   for m in range(1,5):
    for trial in range(20):
     edges=[(str(a),str(b),rng.choice([0,0,1,2,3,5])/7)for a in range(n)for b in range(m)]
     self.assertAlmostEqual(maximum_assignment(edges)['objective'],brute(edges),places=12)
 def test_edge_addition_never_reduces_fixed_objective(self):
  edges=[('a','x',2),('b','x',3)]
  self.assertGreaterEqual(maximum_assignment(edges+[('a','y',1)])['objective'],maximum_assignment(edges)['objective'])
 def test_rejects_invalid_weights(self):
  for v in[-1,float('inf'),float('nan')]:
   with self.assertRaises(ValueError):maximum_assignment([('a','x',v)])
 def test_fixed_denominator_and_bounds(self):
  candidates=[dict(source_gene='a',target_gene='x',placed_quality=1),dict(source_gene='b',target_gene='x',placed_quality=.9)]
  weights={'a':.5,'b':.5};widths={g:dict(lower=.5,upper=1)for g in weights}
  result=score_one_use(candidates,weights,widths)
  self.assertEqual(result['lower'],6.25);self.assertEqual(result['upper'],12.5);self.assertIsNone(result['S'])
 def test_unavailable_does_not_become_zero(self):
  r=score_one_use([],{'a':1},{'a':dict(lower=0,upper=1)},available=False)
  self.assertIsNone(r['S']);self.assertEqual((r['lower'],r['upper']),(0,25))

if __name__=='__main__':unittest.main()
