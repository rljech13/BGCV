import unittest

from genecontext.experimental_synteny import parse_species_tree
from genecontext.experimental_synteny_breadth import branches, breadth, breadth_interval, position_agreement, score, local_homolog_blocks


class CommonBreadth(unittest.TestCase):
    def tree(self, text):
        return parse_species_tree(text, rooted=True)

    def test_singleton_zero_and_all_species_one(self):
        edges = branches(self.tree('(((A,B),C),(D,E));'))
        self.assertEqual(breadth({'A'}, edges), 0)
        self.assertEqual(breadth(set('ABCDE'), edges), 1)

    def test_same_distribution_has_same_score_for_all_focal_models(self):
        edges = branches(self.tree('((((A,B),C),D),(E,F));'))
        width = breadth(set('ABCD'), edges)
        anchors = [str(i) for i in range(20)]
        widths = {a:dict(lower=width,upper=width) for a in anchors}
        results = [score(anchors,dict.fromkeys(anchors,1),widths)['S'] for _ in 'ABCD']
        self.assertEqual(len(set(results)), 1)

    def test_far_confirmation_adds_more_coverage_on_known_lengths(self):
        edges = branches(self.tree('((A:1,B:1):9,C:10);'), mode='length')
        self.assertGreater(breadth({'A','C'},edges), breadth({'A','B'},edges))
        self.assertGreaterEqual(breadth({'A','B','C'},edges), breadth({'A','C'},edges))

    def test_zero_length_duplicate_does_not_inflate_dated_coverage(self):
        first = branches(self.tree('((A:1,B:1):9,C:10);'), mode='length')
        second = branches(self.tree('((A:1,(B:0,D:0):1):9,C:10);'), mode='length')
        self.assertEqual(breadth({'A','B'}, first), breadth({'A','B','D'}, second))

    def test_unknown_data_produces_bounds_without_imputation(self):
        edges = branches(self.tree('((A,B),C);'))
        value = breadth_interval({'A'}, {'C'}, edges)
        self.assertEqual(value['lower'],0)
        self.assertGreater(value['upper'],0)
        anchors=[str(i) for i in range(20)]
        value=score(anchors,dict.fromkeys(anchors,1),dict.fromkeys(anchors,value))
        self.assertIsNone(value['S'])

    def test_reversed_order_ties_do_not_choose_arbitrary_anchor(self):
        def hit(a,b,name):
            return dict(source_gene=name,target_gene=name,source_rank=a,target_rank=b,
                        source_relative_strand=1,target_relative_strand=1)
        values=position_agreement([hit(1,2,'A'),hit(2,1,'B'),hit(3,3,'C')])
        self.assertEqual(values['A']['order'],.5)
        self.assertEqual(values['B']['order'],.5)
        self.assertEqual(values['C']['order'],1)

    def test_unrooted_topology_coverage_does_not_depend_on_root_placement(self):
        first=branches(self.tree('((A,B),(C,D));'))
        second=branches(self.tree('(A,(B,(C,D)));'))
        self.assertEqual(breadth({'A','B'},first),breadth({'A','B'},second))

    def test_tandem_copies_form_one_candidate_block_without_copy_assignment(self):
        edges=[dict(source_gene=a,target_gene=b,source_rank=ar,target_rank=br)
               for a,ar in [('a1',-3),('a2',-2),('a3',-1)]
               for b,br in [('b1',-2),('b2',-1)]]
        blocks=local_homolog_blocks(edges)
        self.assertEqual(len(blocks),1)
        self.assertEqual(blocks[0]['status'],'candidate_local_homolog_block')
        self.assertFalse(blocks[0]['orthologous_copy_assignment'])
        anchors=['single','family']
        value=score(anchors,dict.fromkeys(anchors,1),dict.fromkeys(anchors,dict(lower=1,upper=1)))
        self.assertEqual(value['S'],25)

    def test_disconnected_paralogs_are_not_collapsed_into_a_local_block(self):
        blocks=local_homolog_blocks([dict(source_gene='a',target_gene='b',source_rank=-1,target_rank=-1),
            dict(source_gene='a',target_gene='c',source_rank=-1,target_rank=3)])
        self.assertEqual(blocks[0]['status'],'ambiguous_noncontiguous_component')


if __name__=='__main__':
    unittest.main()
