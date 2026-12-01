import unittest

from genecontext.protein_loci import resolve_protein_loci


class ProteinLoci(unittest.TestCase):
    def test_duplicate_isoforms_are_one_locus_without_prefix_assumptions(self):
        sequences = {'annotated.4': 'MABCDE', 'other_name': 'MABCDE', 'annotated.2': 'MABCDF'}
        original = {'annotated.4': {'G'}}
        memberships, records = resolve_protein_loci(sequences, original)
        self.assertEqual(memberships['other_name'], {'G'})
        self.assertNotIn('annotated.2', memberships)
        self.assertEqual(original, {'annotated.4': {'G'}})
        audit = {r['protein_id']: r for r in records}
        self.assertEqual(audit['other_name']['annotation_linked_proteins'], ['annotated.4'])
        self.assertEqual(audit['annotated.2']['status'], 'unresolved')

    def test_identical_paralogs_remain_distinct_and_alias_is_ambiguous(self):
        memberships, records = resolve_protein_loci(
            {'p1': 'MAAA', 'p2': 'MAAA', 'extra': 'MAAA'}, {'p1': {'G1'}, 'p2': {'G2'}})
        self.assertEqual(memberships, {'p1': {'G1'}, 'p2': {'G2'}, 'extra': {'G1', 'G2'}})
        self.assertEqual(records[0]['status'], 'exact_sequence_ambiguous_loci')

    def test_unbound_duplicates_cannot_validate_each_other(self):
        memberships, records = resolve_protein_loci({'a': 'MAAA', 'b': 'MAAA'}, {})
        self.assertEqual(memberships, {})
        self.assertTrue(all(r['status'] == 'unresolved' for r in records))


if __name__ == '__main__':
    unittest.main()
