import unittest

from genecontext.experimental_synteny import parse_species_tree
from genecontext.experimental_synteny_v2 import aggregate_comparisons, pair_score, sister_group_weights


def hit(a, b, *, name='a', source_strand=1, target_strand=1):
    return dict(source_gene=name, target_gene='other_' + name, source_rank=a,
                target_rank=b, source_relative_strand=source_strand,
                target_relative_strand=target_strand)


class ExperimentalS2(unittest.TestCase):
    def tree(self, text):
        return parse_species_tree(text, rooted=True)

    def test_full_identity_and_tested_zero(self):
        records = [hit(i, i, name=str(i)) for i in list(range(-10, 0)) + list(range(1, 11))]
        self.assertEqual(pair_score(records)['Q'], 1)
        self.assertEqual(pair_score([])['Q'], 0)
        self.assertIsNone(pair_score([], complete=False)['Q'])

    def test_explained_example_and_pair_symmetry(self):
        records = [hit(-2, -2, name='A'), hit(-1, 2, name='B'),
                   hit(1, 1, name='E', target_strand=-1), hit(2, 3, name='F')]
        q = pair_score(records)
        self.assertEqual((q['M'], q['C'], q['O']), (4, 3, 3))
        self.assertAlmostEqual(q['D'], 3.8)
        self.assertAlmostEqual(q['Q'], .1725)
        reverse = [dict(source_gene=m['target_gene'], target_gene=m['source_gene'],
                        source_rank=m['target_rank'], target_rank=m['source_rank'],
                        source_relative_strand=m['target_relative_strand'],
                        target_relative_strand=m['source_relative_strand']) for m in records]
        self.assertEqual(pair_score(reverse), q)

    def test_order_and_strand_are_separate(self):
        q = pair_score([hit(1, 2, name='a'), hit(2, 1, name='b'), hit(3, 3, name='c', target_strand=-1)])
        self.assertEqual((q['M'], q['C'], q['O']), (3, 2, 2))
        changed = pair_score([hit(1, 1, target_strand=-1)])
        self.assertEqual((changed['M'], changed['C'], changed['O'], changed['D']), (1, 1, 0, 1))

    def test_sister_caps_are_flat_before_internal_splitting(self):
        w, groups = sister_group_weights(self.tree('(((I,(A,B)),C),D);'), 'I')
        self.assertEqual([g['species'] for g in groups], [['A', 'B'], ['C'], ['D']])
        self.assertAlmostEqual(w['A'], 1/6)
        self.assertAlmostEqual(w['C'], 1/3)
        self.assertAlmostEqual(w['D'], 1/3)
        self.assertNotIn('I', w)
        w2, _ = sister_group_weights(self.tree('(D,(C,((B,A),I)));'), 'I')
        self.assertEqual(w, w2)

    def test_polytomy_and_close_taxon_redundancy(self):
        w, _ = sister_group_weights(self.tree('((I,(A,B,C,D)),E);'), 'I')
        self.assertAlmostEqual(sum(w[s] for s in 'ABCD'), .5)
        self.assertEqual(w['E'], .5)
        baseline = aggregate_comparisons(w, dict(A=.8, B=.8, C=.8, D=.8, E=0))
        w2, _ = sister_group_weights(self.tree('((I,A),E);'), 'I')
        self.assertAlmostEqual(baseline['S'], aggregate_comparisons(w2, dict(A=.8, E=0))['S'])
        w3, _ = sister_group_weights(self.tree('(I,A,B,C);'), 'I')
        self.assertEqual(w3, dict(A=1/3, B=1/3, C=1/3))

    def test_missing_comparisons_retain_unspent_mass(self):
        result = aggregate_comparisons(dict(A=.25, B=.75), dict(A=.8, B=None))
        self.assertIsNone(result['S'])
        self.assertEqual(result['earned'], 5)
        self.assertEqual(result['assessed_maximum'], 6.25)
        self.assertEqual(result['interval_upper'], 23.75)
        self.assertEqual(result['missing_species'], ['B'])

    def test_duplicate_loci_or_invalid_rank_rejected(self):
        for matches in [[hit(0, 1)], [hit(1, 1), hit(2, 2)], [hit(-11, 1)]]:
            with self.assertRaises(ValueError):
                pair_score(matches)


if __name__ == '__main__':
    unittest.main()
