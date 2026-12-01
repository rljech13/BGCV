"""Official chromosome aliases must survive discovery and native CDS extraction."""
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from genecontext.assembly_input import canonical_contigs
from genecontext.cli import parser
from genecontext.early_synteny import build_catalog, iter_products, parse_dataset_annotation
from genecontext.sequence import CODE, sha256, write_fasta
from genecontext.stage1 import search, verify
from genecontext.stage2 import extract_genome
from genecontext.tools import Runner


class AssemblyNames(unittest.TestCase):
    def fixture(self, root):
        protein = 'M' + 'ACDEFGHIKLMNPQRSTVWY' * 6
        codons = {aa: codon for codon, aa in CODE.items() if aa != '*'}
        cds = ''.join(codons[aa] for aa in protein) + 'TAA'
        dna = 'N' * 100 + cds + 'N' * 100
        fa, gff, pep, report = [root / n for n in ['genome.fna', 'genes.gff3', 'proteins.faa', 'assembly_report.txt']]
        write_fasta(fa, [('CM000004.1', dna)])
        write_fasta(pep, [('P1', protein)])
        gff.write_text(''.join(f'4\tx\t{kind}\t101\t{100 + len(cds)}\t.\t+\t{phase}\t{attrs}\n'
                              for kind, phase, attrs in [
                                  ('gene', '.', 'ID=G1;Name=opaque'),
                                  ('mRNA', '.', 'ID=T1;Parent=G1'),
                                  ('CDS', '0', 'Parent=T1;protein_id=P1')]))
        report.write_text(f'4\tassembled-molecule\t4\tChromosome\tCM000004.1\t=\tna\tPrimary Assembly\t{len(dna)}\tchr4\n')
        return dict(genome_id='sample', fasta=str(fa), gff3=str(gff), protein=str(pep),
                    assembly_report=str(report)), protein

    def test_catalogue_keeps_gene_product_and_contig_extent_in_one_namespace(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            row, protein = self.fixture(root)
            genes, models, regions = parse_dataset_annotation(row)
            self.assertEqual(genes['G1']['contig'], 'CM000004.1')
            self.assertEqual(models['T1']['model'].contig, 'CM000004.1')
            self.assertEqual(regions, {'CM000004.1': (0, len(protein) * 3 + 203)})
            catalog = build_catalog(row, root / 'cache', Runner(root))
            product, = iter_products(catalog)
            self.assertEqual(product['contig'], 'CM000004.1')
            self.assertEqual(catalog['inputs']['assembly_report']['sha256'], sha256(row['assembly_report']))
            Path(row['assembly_report']).write_text(Path(row['assembly_report']).read_text() + '# new metadata\n')
            other = build_catalog(row, root / 'cache', Runner(root))
            self.assertNotEqual(catalog['key'], other['key'])

    def test_conflicting_official_alias_is_rejected(self):
        with TemporaryDirectory() as tmp:
            report = Path(tmp) / 'report.txt'
            report.write_text('4\tx\t4\tx\tCM1.1\t=\tna\tx\t100\tchr4\n'
                              '4\tx\t4\tx\tCM2.1\t=\tna\tx\t100\tchr4\n')
            with self.assertRaisesRegex(ValueError, 'Ambiguous'):
                canonical_contigs(report)

    @unittest.skipUnless(shutil.which('blastp') and shutil.which('makeblastdb'), 'requires BLAST+')
    def test_real_discovery_then_exact_cds_and_context_extraction(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            row, protein = self.fixture(root)
            query = root / 'query.faa'
            write_fasta(query, [('opaque', protein)])
            manifest = root / 'genomes.tsv'
            manifest.write_text('\t'.join(row) + '\n' + '\t'.join(row.values()) + '\n')
            out = root / 'search'
            args = parser().parse_args(['discover', '--gene', 'ANY', '--query', str(query),
                '--query-type', 'protein', '--genomes', str(manifest), '--out', str(out),
                '--threads', '1', '--window', '50', '--early-synteny', 'off', '--query-metadata-lookup', 'off'])
            self.assertEqual(search(args), 0)
            _, data = verify(out)
            locus, = data['loci']
            self.assertEqual(locus['contig'], 'CM000004.1')
            region = dict(region_id='window', genome_id='sample', locus_id=locus['locus_id'],
                contig=locus['contig'], strand='+', anchor_start=locus['start'], anchor_end=locus['end'],
                window_start=locus['window_start'], window_end=locus['window_end'])
            extraction = extract_genome('sample', [region], row, [], {locus['locus_id']: locus},
                {'sample': data['genomes'][0]}, sha256(row['fasta']))
            self.assertEqual(extraction['staged'][0][2], protein)
            self.assertEqual(extraction['staged'][0][0]['contig'], 'CM000004.1')
            self.assertEqual(extraction['annotation_features'][0]['contig'], 'CM000004.1')


if __name__ == '__main__':
    unittest.main()
