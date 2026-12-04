"""Real multipart/trans-spliced annotation must not destroy unrelated analysis."""
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genecontext.early_synteny import (parse_annotation, build_catalog, iter_products,
    unsupported_annotation_models, GeneIndex, gene_projections)
from genecontext.sequence import CODE, sha256, write_fasta
from genecontext.tools import Runner

FIXTURE=Path(__file__).with_name('fixtures')/'dmel_mod_mdg4.gff3'


def ordinary(root):
    protein='M'+'ACDEFGHIKLMNPQRSTVWY'*6
    codons={aa:c for c,aa in CODE.items()if aa!='*'}
    coding=''.join(codons[a] for a in protein)+'TAA'
    fa=root/'genome.fna';write_fasta(fa,[('ordinary', 'N'*100+coding+'N'*100)])
    gff=root/'genes.gff3'
    gff.write_text(FIXTURE.read_text()+f'##sequence-region ordinary 1 {len(coding)+200}\n'+''.join(
        f'ordinary\ttest\t{k}\t101\t{100+len(coding)}\t.\t+\t{phase}\t{attrs}\n'for k,phase,attrs in [
        ('gene','.','ID=GATA;Name=target'),('mRNA','.','ID=target_RNA;Parent=GATA'),
        ('CDS','0','Parent=target_RNA;protein_id=TARGET')]))
    pep=root/'proteins.faa';write_fasta(pep,[('TARGET',protein)])
    return dict(genome_id='sample',species='Test species',fasta=str(fa),gff3=str(gff),protein=str(pep)),protein


class MultipartAnnotation(unittest.TestCase):
    def test_official_excerpt_preserves_five_parts_and_all_31_limited_models(self):
        genes,models,_=parse_annotation(FIXTURE);gene=genes['gene-Dmel_CG32491']
        self.assertEqual(len(gene['parts']),5)
        self.assertEqual([p['strand']for p in gene['parts']],['-','+','-','+','-'])
        self.assertEqual(gene['strand'],'.');self.assertTrue(gene['coding']);self.assertFalse(models)
        limited=unsupported_annotation_models(genes)
        self.assertEqual(len(limited),31);self.assertEqual({x['reason']for x in limited},{'unsupported_trans_splicing'})
        mixed=[m for m in limited if len({p['strand']for p in m['parts']if p['kind']=='CDS'})>1]
        self.assertEqual(len(mixed),9)

    def test_unrelated_ordinary_model_is_retained_and_catalogue_is_explicit(self):
        with TemporaryDirectory()as d:
            root=Path(d);row,protein=ordinary(root)
            genes,models,_=parse_annotation(row['gff3'])
            self.assertEqual(list(models),['target_RNA'])
            catalog=build_catalog(row,root/'cache',Runner(root))
            self.assertEqual(catalog['all_product_models'],1)
            self.assertEqual(catalog['unavailable_product_models'],31)
            self.assertEqual(next(iter_products(catalog))['gene_id'],'GATA')
            self.assertEqual(len(catalog['annotation_diagnostics']),1)
            self.assertFalse(catalog['fasta_read'])
            self.assertEqual(sha256(row['gff3']),catalog['inputs']['gff3']['sha256'])

    def test_linear_discontinuous_gene_and_cds_use_all_parts(self):
        with TemporaryDirectory()as d:
            p=Path(d)/'x.gff';p.write_text('chr\tt\tgene\t1\t30\t.\t+\t.\tID=G;part=1\n'
                'chr\tt\tgene\t101\t130\t.\t+\t.\tID=G;part=2\n'
                'chr\tt\tmRNA\t1\t130\t.\t+\t.\tID=T;Parent=G\n'
                'chr\tt\tCDS\t1\t30\t.\t+\t0\tParent=T\n'
                'chr\tt\tCDS\t101\t130\t.\t+\t0\tParent=T\n')
            g,m,_=parse_annotation(p);self.assertEqual(g['G']['geometry_status'],'linear')
            self.assertEqual((g['G']['start'],g['G']['end']),(0,130));self.assertEqual(len(m['T']['model'].cds),2)
            self.assertEqual(len(GeneIndex(dict(genes=list(g.values()))).neighbors('chr',200,220,'+',10,0)['neighbors']),1)

    def test_conflicting_duplicates_still_fail(self):
        cases=[('chr\tt\tgene\t11\t20\t.\t+\t.\tID=G;Name=other','conflicting'),
               ('chr\tt\tgene\t1\t10\t.\t+\t.\tID=G;Name=original','duplicate coordinates'),
               ('chr\tt\tmRNA\t11\t20\t.\t+\t.\tID=G;Name=original','feature type')]
        for line,error in cases:
            with self.subTest(error=error),TemporaryDirectory()as d:
                p=Path(d)/'x.gff';p.write_text('chr\tt\tgene\t1\t10\t.\t+\t.\tID=G;Name=original\n'+line+'\n')
                with self.assertRaisesRegex(ValueError,error):parse_annotation(p)

    def test_undeclared_cross_strand_cds_is_not_silently_quarantined(self):
        with TemporaryDirectory()as d:
            p=Path(d)/'x.gff';p.write_text('chr\tt\tgene\t1\t100\t.\t+\t.\tID=G\n'
                'chr\tt\tmRNA\t1\t100\t.\t+\t.\tID=T;Parent=G\n'
                'chr\tt\tCDS\t1\t30\t.\t+\t0\tParent=T\nchr\tt\tCDS\t70\t99\t.\t-\t0\tParent=T\n')
            with self.assertRaisesRegex(ValueError,'Transcript spans'):parse_annotation(p)

    def test_multicontig_gene_projections_keep_one_identity_and_validate_all_parts(self):
        from genecontext.early_synteny import parse_dataset_annotation
        with TemporaryDirectory()as d:
            p=Path(d)/'x.gff';p.write_text('c1\tt\tgene\t1\t10\t.\t+\t.\tID=G;part=1\n'
                'c2\tt\tgene\t1\t30\t.\t+\t.\tID=G;part=2\n')
            genes,_,_=parse_annotation(p);self.assertEqual(len(list(gene_projections(genes['G']))),2)
            report=Path(d)/'assembly_report.txt';report.write_text('c1\tx\tx\tx\tc1\t=\tna\tx\t20\tna\n'
                'c2\tx\tx\tx\tc2\t=\tna\tx\t20\tna\n')
            with self.assertRaisesRegex(ValueError,'exceeds'):parse_dataset_annotation(dict(gff3=str(p),assembly_report=str(report)))

    def test_display_parts_have_distinct_ids_but_one_gene_group(self):
        from genecontext.annotation_context import read_features
        region=dict(region_id='r',genome_id='dmel',contig='NT_033777.3',window_start=21350000,window_end=21378000)
        rows=read_features(FIXTURE,[region]);self.assertEqual(len(rows),5)
        self.assertEqual(len({r['feature_id']for r in rows}),5)
        self.assertEqual(len({r['feature_group']for r in rows}),1)

    def test_both_s_engines_preserve_competitors_and_mark_touching_windows_unknown(self):
        from genecontext import synteny_auto,synteny_prepare
        with TemporaryDirectory()as d:
            root=Path(d);row,_=ordinary(root)
            # A complex product still belongs to its real gene in global BLAST competition.
            genes,_,_=parse_annotation(FIXTURE);alias=genes['gene-Dmel_CG32491']['unsupported_models'][0]['protein_ids'][0]
            with Path(row['protein']).open('a')as f:f.write('>'+alias+'\nM'+'ACDEFGHIKLMNPQRSTVWY'*6+'\n')
            for engine in [synteny_auto,synteny_prepare]:
                g,reason=engine.load_genome(row,root/'cache',Runner(root));self.assertFalse(reason)
                self.assertEqual(g['membership'][alias],{'gene-Dmel_CG32491'})
                near=engine.window(g,dict(contig='NT_033777.3',start=21351000,end=21352000,strand='-'))
                self.assertIn('gene-Dmel_CG32491',near['unsupported_annotation_features']);self.assertFalse(near['complete'])
                far=engine.window(g,dict(contig='ordinary',start=101,end=200,strand='+'))
                self.assertFalse(far['unavailable_reason'])

    def test_calibrated_s_returns_unknown_before_searching_complex_geometry(self):
        from genecontext.synteny_prepare import LocalSPreparation,load_genome
        with TemporaryDirectory()as d:
            root=Path(d);row,_=ordinary(root);g,_=load_genome(row,root/'cache',Runner(root))
            service=object.__new__(LocalSPreparation)
            service.checked_reference=lambda ref:g;service.genome=lambda gid:g
            service._engine=lambda:self.fail('No search should measure unsupported geometry as zero')
            result=service.directed(dict(genome_id='sample',contig='NT_033777.3',start=21351000,end=21352000,strand='-'),
                dict(reference_id='reference',fingerprint='f'*64,genome_id='sample',contig='ordinary',start=101,end=200,strand='+'))
            self.assertIsNone(result['S']);self.assertIn('Unsupported annotation geometry',result['reason'])

    @unittest.skipUnless(shutil.which('blastp')and shutil.which('makeblastdb'),'requires BLAST+')
    def test_actual_discovery_and_stage2_extraction_survive_unrelated_complex_gene(self):
        from genecontext.cli import parser
        from genecontext.stage1 import search,verify
        from genecontext.stage2 import extract_genome
        with TemporaryDirectory()as d:
            root=Path(d);row,protein=ordinary(root);query=root/'query.faa';write_fasta(query,[('target',protein)])
            manifest=root/'genomes.tsv';manifest.write_text('\t'.join(row)+'\n'+'\t'.join(row.values())+'\n')
            out=root/'discover';args=parser().parse_args(['discover','--gene','test','--query',str(query),
                '--query-type','protein','--genomes',str(manifest),'--out',str(out),'--early-synteny','off',
                '--query-metadata-lookup','off','--threads','1','--window','50'])
            self.assertEqual(search(args),0);_,data=verify(out);self.assertEqual(data['genomes'][0]['status'],'completed')
            self.assertEqual(len(data['genomes'][0]['annotation_diagnostics']),1)
            locus,=data['loci'];region=dict(region_id='r',genome_id='sample',locus_id=locus['locus_id'],contig='ordinary',
                strand='+',anchor_start=locus['start'],anchor_end=locus['end'],window_start=locus['window_start'],window_end=locus['window_end'])
            extracted=extract_genome('sample',[region],row,[],{locus['locus_id']:locus},{'sample':data['genomes'][0]},sha256(row['fasta']))
            self.assertEqual(extracted['staged'][0][2],protein)
            self.assertEqual(len(extracted['receipt']['annotation_diagnostics']),1)
            self.assertIn('Annotation diagnostics', (out/'report.html').read_text())


if __name__=='__main__':unittest.main()
