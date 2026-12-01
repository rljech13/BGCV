import gzip
from pathlib import Path
from random import Random
import shutil
from tempfile import TemporaryDirectory
import unittest

from genecontext.annotation_context import read_features
from genecontext.cli import parser
from genecontext.early_synteny import build_catalog, datasets, iter_products, parse_annotation
from genecontext.sequence import CODE, read_gff, sha256, write_fasta
from genecontext.stage1 import search, verify
from genecontext.stage2 import extract_genome
from genecontext.tools import Runner


class GtfAnnotation(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_gtf_uses_explicit_parents_with_or_without_parent_rows(self):
        annotation = self.root / 'genes.gtf'
        annotation.write_text(
            'chr\tsrc\tgene\t10\t100\t.\t-\t.\tgene_id "G"; gene_name "A; B";\n'
            'chr\tsrc\tCDS\t80\t99\t.\t-\t0\tgene_id "G"; transcript_id "T1"; protein_id "P"; protein_version 2;\n'
            'chr\tsrc\tCDS\t20\t38\t.\t-\t1\tgene_id "G"; transcript_id "T1";\n'
            'chr\tsrc\tCDS\t55\t78\t.\t-\t0\tgene_id "G"; transcript_id "T2";\n'
            'chr\tsrc\texon\t120\t130\t.\t+\t.\tgene_id "N"; transcript_id "NC";\n')
        genes, models, _ = parse_annotation(annotation)
        self.assertEqual(genes['G']['name'], 'A; B')
        self.assertEqual((genes['G']['start'], genes['G']['end']), (9, 100))
        self.assertEqual(models['T1']['protein_ids'], ['P', 'P.2'])
        self.assertEqual(models['T1']['model'].cds, [(79, 99, 0), (19, 38, 1)])
        self.assertIs(genes['N']['coding'], False)
        self.assertEqual(
            [(model.id, model.gene) for model in read_gff(annotation)[0]],
            [('T1', 'G'), ('T2', 'G')])
        hits = read_features(annotation, [dict(genome_id='sample', region_id='window',
                             contig='chr', window_start=0, window_end=140)])
        self.assertEqual([hit['original_gene'] for hit in hits], ['G', 'N'])

    def test_rejects_conflicting_annotation_columns(self):
        manifest = self.root / 'genomes.tsv'
        manifest.write_text('genome_id\tfasta\tannotation\tgff3\nsample\tgenome.fa\ta.gtf\tb.gff3\n')
        with self.assertRaisesRegex(ValueError, 'Conflicting annotation paths'):
            datasets(manifest)

    def test_supplied_products_match_versioned_gtf_accessions(self):
        annotation = self.root / 'genes.gtf'
        annotation.write_text(
            'chr\tsrc\tCDS\t11\t19\t.\t+\t0\tgene_id "G"; transcript_id "T"; '
            'transcript_version 3; protein_id "P"; protein_version 2;\n')
        protein = self.root / 'proteins.faa'
        write_fasta(protein, [('P.2|T.3|G', 'MA')])
        cds = self.root / 'cds.fna'
        write_fasta(cds, [('T.3', 'ATGGCTTAA')])
        for product, path in [('protein', protein), ('cds', cds)]:
            with self.subTest(product=product):
                row = {'genome_id': 'sample', 'gff3': str(annotation), product: str(path)}
                catalog = build_catalog(row, self.root / 'cache', Runner(self.root))
                model, = iter_products(catalog)
                self.assertEqual((model['gene_id'], model['model_id']), ('G', 'T'))
                self.assertEqual(model['protein_aa'], 2)

    def test_proteome_aliases_require_unique_full_sequence_locus(self):
        annotation = self.root / 'genes.gtf'
        annotation.write_text(''.join(
            f'chr\tsrc\tCDS\t{start}\t{start + 8}\t.\t+\t0\t'
            f'gene_id "{gene}"; transcript_id "{transcript}"; protein_id "{pid}";\n'
            for start, gene, transcript, pid in [(11, 'G1', 'T1', 'P1'), (31, 'G2', 'T2', 'P2')]))
        protein = self.root / 'proteins.faa'
        write_fasta(protein, [('P1', 'MA'), ('P2', 'MA'), ('ambiguous', 'MA'), ('P1.2', 'MC')])
        row = dict(genome_id='sample', gff3=str(annotation), protein=str(protein))
        catalog = build_catalog(row, self.root / 'cache', Runner(self.root))
        self.assertEqual(catalog['protein_genes'], 2)
        self.assertNotIn('ambiguous', catalog['aliases'])
        self.assertNotIn('P1.2', catalog['aliases'])
        write_fasta(protein, [('P1', 'MA'), ('P2', 'MC'), ('unrelated_alias', 'MA')])
        catalog = build_catalog(row, self.root / 'cache', Runner(self.root))
        self.assertEqual(catalog['aliases']['unrelated_alias'][0][0], 'G1')
        self.assertEqual(len(list(iter_products(catalog))), 2)

    @unittest.skipUnless(all(shutil.which(tool) for tool in ('blastp', 'makeblastdb', 'samtools')),
                         'Requires BLAST+ and samtools')
    def test_gzipped_gtf_auto_search_and_stage2_extraction(self):
        rng = Random(316)
        protein = 'M' + ''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=89))
        codons = {aa: next(codon for codon, value in CODE.items() if value == aa)
                  for aa in set(protein)}
        coding = ''.join(codons[aa] for aa in protein)
        genome = self.root / 'genome.fa'
        sequence = 'A' * 10 + coding[:136] + 'A' * 100 + coding[136:] + 'A' * 20 + 'TAA' + 'A' * 20
        write_fasta(genome, [('chr', sequence)])
        query = self.root / 'query.faa'
        write_fasta(query, [('Q', protein)])
        annotation = self.root / 'genes.gtf.gz'
        with gzip.open(annotation, 'wt') as handle:
            handle.write(
                'chr\tsrc\tgene\t11\t403\t.\t+\t.\tgene_id "G"; gene_name "Target";\n'
                'chr\tsrc\ttranscript\t11\t403\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
                'chr\tsrc\tCDS\t11\t146\t.\t+\t0\tgene_id "G"; transcript_id "T";\n'
                'chr\tsrc\tCDS\t247\t380\t.\t+\t2\tgene_id "G"; transcript_id "T";\n'
                'chr\tsrc\tstop_codon\t401\t403\t.\t+\t0\tgene_id "G"; transcript_id "T";\n')
        manifest = self.root / 'genomes.tsv'
        manifest.write_text('genome_id\tfasta\tannotation\nsample\tgenome.fa\tgenes.gtf.gz\n')
        output = self.root / 'stage1'
        args = parser().parse_args([
            'discover', '--gene', 'TEST', '--genomes', str(manifest), '--query', str(query),
            '--query-type', 'protein', '--out', str(output), '--threads', '1', '--early-synteny', 'off'])
        self.assertEqual(search(args), 0)
        _, evidence = verify(output)
        locus, = evidence['loci']
        self.assertEqual(locus['discovery_engine'], 'blastp')
        self.assertEqual((locus['annotation_gene_id'], locus['start'], locus['end']), ('G', 10, 403))
        source, = evidence['genomes']
        digest = sha256(annotation)
        self.assertEqual(source['annotation_inputs']['gff3']['sha256'], digest)

        region = dict(genome_id='sample', region_id='window', locus_id=locus['locus_id'],
                      contig='chr', strand='+', window_start=0, window_end=len(sequence),
                      anchor_start=locus['start'], anchor_end=locus['end'])
        result = extract_genome('sample', [region], datasets(manifest)[0], [],
                                {locus['locus_id']: locus}, {'sample': source}, sha256(genome))
        self.assertEqual(result['receipt']['annotation_sha256'], digest)
        (model, observed_cds, observed_protein), = result['staged']
        self.assertEqual(model['cds_blocks'], [[10, 146, 0], [246, 380, 2]])
        self.assertEqual(model['stop_blocks'], [[400, 403]])
        self.assertEqual(observed_cds, coding + 'TAA')
        self.assertEqual(observed_protein, protein)
        self.assertEqual(result['annotation_features'][0]['name'], 'Target')
