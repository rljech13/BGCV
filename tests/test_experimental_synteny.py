import unittest

from genecontext.experimental_synteny import (
    anchor_consensus, capped_anchor_consensus, clade, comparison_weights,
    parse_species_tree, recursive_caps, relabel, topology_weights)


class SpeciesBalancedSynteny(unittest.TestCase):
    def tree(self, text):
        return parse_species_tree(text, rooted=True)

    def test_tree_contract(self):
        for text in ['(A,A);', '(A,B)', '(A:-1,B);', '(A,B);(C,D);', "('A,B);", '(A,B)[unclosed;']:
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.tree(text)
        with self.assertRaises(ValueError):
            parse_species_tree('(A,B);', rooted=False)
        self.assertEqual(self.tree("[&R](((A)),('B B',C));").tips, {'A', 'B B', 'C'})

    def test_close_taxa_share_clade_budget(self):
        weights = topology_weights(self.tree('((A,B,C,D),E);'))
        self.assertEqual(weights['E'], .5)
        self.assertAlmostEqual(sum(weights[s] for s in 'ABCD'), .5)
        reordered = topology_weights(self.tree('(E,(D,C,A,B));'))
        self.assertEqual(weights, reordered)

    def test_polytomy_and_zero_length_edges_do_not_invent_resolution(self):
        self.assertEqual(topology_weights(self.tree('((A,B):0,C);')),
                         topology_weights(self.tree('(A,B,C);')))

    def test_focus_and_missingness(self):
        tree = self.tree('(((A,B),C),(D,E));')
        weights, coverage = comparison_weights(tree, {'A','B','C'}, {'A','C','D'}, mode='tree')
        self.assertAlmostEqual(sum(weights[s] for s in {'A','C'}), .5)
        self.assertEqual(weights['D'], .5)
        self.assertEqual(coverage, dict(focus=.75, external=.5))
        missing, coverage = comparison_weights(tree, {'A','B','C'}, {'D','E'}, mode='tree')
        self.assertIsNone(missing)
        self.assertEqual(coverage['focus'], 0)
        with self.assertRaises(ValueError):
            clade(tree, {'A','D'})
        with self.assertRaises(ValueError):
            comparison_weights(tree, {'A','B','C'}, {'X'}, mode='tree')

    def test_mapping_cannot_silently_merge_species(self):
        with self.assertRaises(ValueError):
            relabel(self.tree('(A,B);'), dict(A='same',B='same'))
        with self.assertRaises(ValueError):
            relabel(self.tree('(A,B);'), dict(A='one'))

    def test_single_and_multi_are_means_of_the_same_anchor_rule(self):
        presence = dict(a=dict(focal=True,training=dict(X=True,Y=True)),
                        b=dict(focal=False,training=dict(X=True,Y=False)))
        arguments = dict(presence=presence,context=dict(a=2,b=3),reference_context=None,
                         weights=dict(X=.5,Y=.5),denominator=19)
        single = anchor_consensus(**arguments, method='single')
        multi = anchor_consensus(**arguments, method='multi')
        self.assertAlmostEqual(single['synteny_25'], 1.25*(10+20/19))
        self.assertAlmostEqual(multi['synteny_25'], (2/3)*single['synteny_25']+(1/3)*1.25*30/19)
        # Other species cannot supply a focal anchor that was not recovered.
        presence['a']['focal'] = False
        result = anchor_consensus(**arguments, method='multi')
        self.assertEqual(result['anchor_10'], 0)

    def test_top_three_keeps_ties_without_using_gene_names(self):
        presence={a:dict(focal=True,training=dict(X=True,Y=True)) for a in 'abcd'}
        value=anchor_consensus(presence,dict.fromkeys('abcd',0),None,dict(X=.5,Y=.5),denominator=19,method='top3')
        self.assertEqual(value['anchors'],list('abcd'))

    def test_fixed_caps_do_not_transfer_missing_lineage_budget(self):
        tree=self.tree('((A,B),(C,D),E);')
        caps, audit=recursive_caps(tree, {'A','B','C'})
        self.assertAlmostEqual(caps['A'], 1/6)
        self.assertAlmostEqual(caps['C'], 1/6)
        self.assertAlmostEqual(audit['assessed_mass'], .5)
        self.assertEqual(audit['missing_species'], ['D','E'])
        # Only structural exclusions precede allocation; unavailable D keeps
        # its budget even when a focal/reference leaf is excluded.
        caps, audit=recursive_caps(tree, {'B','C'}, excluded={'A','E'})
        self.assertAlmostEqual(caps['B'], .5)
        self.assertAlmostEqual(caps['C'], .25)
        self.assertEqual(audit['missing_species'], ['D'])

    def test_capped_score_exposes_partial_assessment(self):
        p=dict(a=dict(focal=True,training=dict(X=True)))
        result=capped_anchor_consensus(p,dict(a=19),None,dict(X=.5),
            denominator=19,method='single',full_context=20)
        self.assertEqual(result['synteny_earned'],18.75)
        self.assertEqual(result['assessed_maximum'],18.75)
        self.assertFalse(result['complete'])
        ref=capped_anchor_consensus(p,{},dict(X=dict(a=19)),dict(X=.5),
            denominator=19,method='single',full_context=0,reference_full_context=dict(X=20))
        self.assertEqual(ref['synteny_earned'],12.5)
        self.assertEqual(ref['assessed_maximum'],12.5)

    def test_no_independent_anchor_preserves_direct_context(self):
        p=dict(a=dict(focal=True,training=dict(X=False)))
        result=capped_anchor_consensus(p,dict(a=2),None,dict(X=1),
            denominator=19,method='multi',full_context=3)
        self.assertAlmostEqual(result['synteny_earned'],1.25*10*3/20)
        missing=capped_anchor_consensus(p,dict(a=2),None,{},
            denominator=19,method='multi',full_context=3)
        self.assertIsNone(missing['anchor_10'])
        self.assertEqual(missing['assessed_maximum'],12.5)

    def test_caps_match_old_rule_when_every_comparison_is_available(self):
        p=dict(a=dict(focal=True,training=dict(X=True,Y=False)),
               b=dict(focal=False,training=dict(X=True,Y=True)))
        for method in ['single','top3','multi']:
            old=anchor_consensus(p,dict(a=4,b=5),None,dict(X=.5,Y=.5),denominator=19,method=method)
            new=capped_anchor_consensus(p,dict(a=4,b=5),None,dict(X=.5,Y=.5),
                denominator=19,method=method,full_context=5)
            self.assertAlmostEqual(old['synteny_25'],new['synteny_earned'])
            self.assertEqual(new['assessed_maximum'],25)


if __name__ == '__main__':
    unittest.main()
