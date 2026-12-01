import unittest
from genecontext.experimental_synteny_catalogue import freeze,score_fixed,comparable,units_from_family_assignments


class CatalogueTest(unittest.TestCase):
    def setUp(self):
        self.cat=freeze([dict(id='array',genes=['a','b','c']),dict(id='x',genes=['x'])],{'kind':'control'},expected_genes={'a','b','c','x'})

    def test_missing_budget_is_not_renormalized(self):
        value=score_fixed(self.cat,{'array':0,'x':1},{'array':1,'x':1})
        self.assertEqual(value['S'],12.5)
        with self.assertRaises(ValueError):score_fixed(self.cat,{'x':1},{'x':1})

    def test_unknown_is_an_interval_not_absence(self):
        value=score_fixed(self.cat,{'array':None,'x':1},{'array':1,'x':1})
        self.assertIsNone(value['S']);self.assertEqual((value['lower'],value['upper']),(12.5,25))

    def test_independent_array_copies_cannot_add_votes(self):
        value=score_fixed(self.cat,{'array':1,'x':0},{'array':1,'x':1})
        self.assertEqual(value['S'],12.5)
        # A presentation-only expansion cannot add valid catalogue entries.
        with self.assertRaises(ValueError):score_fixed(self.cat,{'a':1,'b':1,'c':1,'x':0},{'a':1,'b':1,'c':1,'x':1})

    def test_catalogue_change_cannot_be_reported_as_evidence_gain(self):
        other=freeze([dict(id='a',genes=['a']),dict(id='b',genes=['b']),dict(id='c',genes=['c']),dict(id='x',genes=['x'])],{'kind':'control'})
        a=score_fixed(self.cat,{'array':0,'x':1},{'array':1,'x':1})
        b=score_fixed(other,dict(a=0,b=0,c=0,x=1),dict(a=1,b=1,c=1,x=1))
        with self.assertRaises(ValueError):comparable(a,b)

    def test_positive_evidence_is_monotone_on_fixed_positions(self):
        first=score_fixed(self.cat,dict(array=1,x=1),dict(array=.2,x=.4))
        second=score_fixed(self.cat,dict(array=1,x=1),dict(array=.5,x=.4))
        self.assertTrue(comparable(first,second));self.assertGreater(second['S'],first['S'])

    def test_no_gene_is_dropped_during_freezing(self):
        with self.assertRaises(ValueError):freeze([dict(id='x',genes=['x'])],{'kind':'control'},expected_genes={'x','unknown'})

    def test_orientation_does_not_redefine_families(self):
        neighbors={g:dict(gene=g,rank=r,relative_strand=s)for g,r,s in [('a',-1,1),('b',-2,-1),('x',-3,1)]}
        units=units_from_family_assignments(neighbors,{('sp','a'):'OG1',('sp','b'):'OG1'},species='sp')
        self.assertEqual(len(units),2);self.assertEqual(units[0]['genes'],['a','b']);self.assertFalse(units[1]['family_known'])

if __name__=='__main__':unittest.main()
