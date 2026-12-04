"""Raw GFF/proteome -> real BLAST -> bounded S -> Stage4, without evidence JSON."""
import csv
import json
from pathlib import Path
import random
import shutil
import tempfile
import unittest
from unittest.mock import patch

from genecontext.cli import parser
from genecontext.experimental_synteny import Node
from genecontext.species_frame import frame_from_tree
from genecontext.synteny_auto import calculate,attach,load_genome,window,obtain_frame
from genecontext.synteny_auto import runtime_options,runtime_identity,verify_export
from genecontext.sequence import write_tsv,write_fasta
from genecontext.tools import Runner

try:
    import scipy.optimize
    READY=bool(shutil.which('blastp') and shutil.which('makeblastdb'))
except ImportError:READY=False


def fixture(root,wrong=False):
    rng=random.Random(241)
    seqs={i:'M'+''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY',k=199))for i in range(21)}
    other={i:'M'+''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY',k=199))for i in range(21)}
    entries=[];models=[]
    for gid,species in [('a','Species mA'),('b','Species mB')]:
        gff=[];proteins=[]
        for contig,values in [('chr1',seqs)]+([('wrong',other)]if wrong and gid=='b'else []):
            for i,seq in values.items():
                name=f'{gid}_{contig}_{i}';start=1000+i*1000;end=start+600
                gff.extend([f'{contig}\tt\tgene\t{start+1}\t{end}\t.\t+\t.\tID=g_{name}',
                            f'{contig}\tt\tmRNA\t{start+1}\t{end}\t.\t+\t.\tID=t_{name};Parent=g_{name}',
                            f'{contig}\tt\tCDS\t{start+1}\t{end}\t.\t+\t0\tParent=t_{name};protein_id=p_{name}'])
                proteins.append((f'p_{name}',seq))
        (root/(gid+'.gff')).write_text('\n'.join(gff)+'\n');write_fasta(root/(gid+'.faa'),proteins)
        entries.append(dict(genome_id=gid,species=species,fasta='',gff3=gid+'.gff',protein=gid+'.faa'))
        models.append(dict(model_id='m'+gid,group='generic_gene',genome_id=gid,species=species,
            contig='chr1',start=11000,end=11600,strand='+',classification='primary_target'))
    if wrong:models.append(dict(models[-1],model_id='wrong',contig='wrong',classification='special_case'))
    write_tsv(root/'genomes.tsv',entries,list(entries[0]))
    frame=frame_from_tree(Node('',tuple(Node(e['species'],(),1.)for e in entries),None),
        [dict(id=e['species'],name=e['species'],taxid=None)for e in entries],dict(source='synthetic_independent_tree'))
    (root/'frame.json').write_text(json.dumps(frame))
    return models


@unittest.skipUnless(READY,'Real BLAST+ and synteny optimizer required')
class AutomaticSyntenyTests(unittest.TestCase):
    def test_explicit_shared_accession_is_available_at_both_loci_without_merging_them(self):
        from genecontext.sequence import read_fasta
        from genecontext.early_synteny import datasets
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root)
            with(root/'b.gff').open('a')as stream:
                stream.write('alt\tt\tgene\t1001\t1600\t.\t+\t.\tID=g_alt\n'
                             'alt\tt\tmRNA\t1001\t1600\t.\t+\t.\tID=t_alt;Parent=g_alt\n'
                             'alt\tt\tCDS\t1001\t1600\t.\t+\t0\tParent=t_alt;protein_id=p_b_chr1_0\n')
            sequence=read_fasta(root/'b.faa')['p_b_chr1_0']
            with(root/'b.faa').open('a')as stream:stream.write('>unbound_identical\n'+sequence+'\n')
            g,_=load_genome(datasets(root/'genomes.tsv')[1],root/'cache',Runner(root))
            first=g['genes']['g_b_chr1_0']['representative'];second=g['genes']['g_alt']['representative']
            self.assertTrue(first);self.assertTrue(second);self.assertNotEqual(first,second)
            self.assertEqual(g['membership'][first],{'g_b_chr1_0'})
            self.assertEqual(g['membership']['unbound_identical'],{'g_b_chr1_0','g_alt'})
            result=calculate(models,root/'genomes.tsv',root/'out',root/'cache',frame=root/'frame.json')
            self.assertAlmostEqual(result['models']['mb']['S'],25)

    def test_rejected_annotation_is_unknown_and_other_species_keep_their_budget(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root)
            # Exact duplicate coordinates are invalid; a distinct additional
            # part with this ID is a legal discontinuous GFF3 feature.
            with (root/'b.gff').open('a')as stream:stream.write('chr1\tt\tgene\t1001\t1600\t.\t+\t.\tID=g_b_chr1_0\n')
            result=calculate(models,root/'genomes.tsv',root/'out',root/'cache',frame=root/'frame.json')
            self.assertEqual(result['models']['mb']['status'],'unavailable_local_evidence')
            self.assertEqual(result['models']['ma']['status'],'unavailable_reference')
            self.assertEqual((result['models']['ma']['lower'],result['models']['ma']['upper']),(0,25))
            self.assertIn('Source catalogue rejected',result['diagnostics'][0]['reason'])

    def test_wrong_locus_with_many_copies_of_one_neighbor_does_not_gain_support(self):
        from genecontext.sequence import read_fasta
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root,wrong=True);proteins=read_fasta(root/'b.faa')
            sequence=proteins['p_b_chr1_0']
            for pid in proteins:
                if '_wrong_'in pid:proteins[pid]=sequence
            write_fasta(root/'b.faa',proteins.items())
            result=calculate(models,root/'genomes.tsv',root/'out',root/'cache',frame=root/'frame.json')
            self.assertEqual(result['models']['wrong']['S'],0)
            self.assertGreater(result['models']['mb']['S'],20)

    def test_official_sequence_aliases_match_the_same_locus(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root);gff=root/'b.gff'
            lines=[]
            for line in gff.read_text().splitlines():
                f=line.split('\t');f[0]='1';lines.append('\t'.join(f))
            gff.write_text('\n'.join(lines)+'\n')
            (root/'b_assembly_report.txt').write_text('1\tassembled-molecule\t1\tChromosome\tGB01.1\t=\tRS01.1\tPrimary Assembly\t30000\tchr1\n')
            models[1]['contig']='RS01.1'
            result=calculate(models,root/'genomes.tsv',root/'out',root/'cache',frame=root/'frame.json')
            self.assertEqual(result['models']['mb']['S'],25)
            sources=json.loads((root/'out/sources.json').read_text())
            self.assertIn('assembly_report',sources['datasets']['b'])

    def test_raw_inputs_correct_loci_wrong_locus_and_cached_repeat(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root,wrong=True);cache=root/'cache';runner=Runner(root)
            result=calculate(models,root/'genomes.tsv',root/'first',cache,frame=root/'frame.json',runner=runner)
            self.assertEqual(result['status'],'computed')
            self.assertAlmostEqual(result['models']['ma']['S'],25)
            self.assertAlmostEqual(result['models']['mb']['S'],25)
            self.assertAlmostEqual(result['models']['wrong']['S'],0)
            self.assertEqual(result['models']['ma']['reference_model_id'],'mb')
            self.assertEqual(result['models']['mb']['reference_model_id'],'ma')
            first_commands=len(runner.commands);self.assertGreater(first_commands,0)
            again=calculate(models,root/'genomes.tsv',root/'second',cache,frame=root/'frame.json',runner=runner)
            self.assertEqual(len(runner.commands),first_commands)
            self.assertEqual(result['models'],again['models'])
            verify_export(root/'first')
            with patch('genecontext.synteny_score.implementation_id',return_value='changed'):
                with self.assertRaisesRegex(ValueError,'stale'):verify_export(root/'first')
            # Changed original inputs cannot reuse the former searches.
            path=root/'b.faa';path.write_text(path.read_text().replace('M','A'))
            changed=calculate(models,root/'genomes.tsv',root/'third',cache,frame=root/'frame.json',runner=runner)
            self.assertGreater(len(runner.commands),first_commands)
            self.assertNotEqual(result['sources_sha256'],changed['sources_sha256'])

    def test_uses_nearest_species_for_each_accepted_model(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            models = fixture(root)
            for suffix in ('gff', 'faa'):
                text = (root/f'b.{suffix}').read_text()
                (root/f'c.{suffix}').write_text(text.replace('b_chr1', 'c_chr1'))
            models.append(dict(models[1], model_id='mc', genome_id='c', species='Species mC'))
            manifest = root/'genomes.tsv'
            entries = list(csv.DictReader(manifest.read_text().splitlines(), delimiter='\t'))
            entries.append(dict(entries[1], genome_id='c', species='Species mC', gff3='c.gff', protein='c.faa'))
            write_tsv(manifest, entries, list(entries[0]))
            tree = Node('', (Node('Species mA', (), 5.), Node('', (
                Node('Species mB', (), 2.), Node('Species mC', (), 2.)), 3.)), None)
            frame = frame_from_tree(tree, [dict(id=m['species'], name=m['species'], taxid=None) for m in models],
                                    dict(source='synthetic_independent_tree'))
            (root/'frame.json').write_text(json.dumps(frame))
            result = calculate(models, manifest, root/'out', root/'cache', frame=root/'frame.json')
            scores = result['models']
            self.assertEqual({mid: row['reference_model_id'] for mid, row in scores.items()},
                             {'ma': 'mb', 'mb': 'mc', 'mc': 'mb'})
            self.assertEqual(scores['mb']['reference_distance'], 4.)
            self.assertEqual(scores['ma']['reference_distance'], 10.)
            self.assertTrue(all(abs(row['S']-25) < 1e-8 for row in scores.values()))
            verify_export(root/'out')

    def test_short_window_retains_evidence_and_bounds_the_hidden_neighbor(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root);gff=root/'b.gff'
            gff.write_text('\n'.join(line for line in gff.read_text().splitlines()if '_chr1_20'not in line)+'\n')
            result=calculate(models,root/'genomes.tsv',root/'out',root/'cache',frame=root/'frame.json')
            bounded=result['models']['mb']
            self.assertIsNone(bounded['S']);self.assertGreater(bounded['lower'],0)
            self.assertGreaterEqual(bounded['upper'],25-1e-8)
            self.assertEqual(bounded['status'],'partial_comparison')

    def test_exact_alias_does_not_compete_with_its_own_physical_gene(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);fixture(root)
            from genecontext.sequence import read_fasta
            path=root/'b.faa';seq=next(iter(read_fasta(path).values()))
            with path.open('a')as stream:stream.write('>UNBOUND_ALIAS\n'+seq+'\n')
            from genecontext.early_synteny import datasets
            genome,reason=load_genome(datasets(root/'genomes.tsv')[1],root/'cache',Runner(root))
            self.assertFalse(reason)
            self.assertEqual(genome['membership']['UNBOUND_ALIAS'],{'g_b_chr1_0'})

    def test_legacy_stage4_exports_automatic_synteny(self):
        # Legacy sealed Stage3 -> Stage4 with real annotation/proteome searches.
        from test_stage4 import fixture as stage3,seal
        from genecontext.stage3_analysis import read_table
        from genecontext.stage4 import run
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);fixture(root);source=root/'source';source.mkdir();stage3(source,True)
            catalogue=read_table(source/'sequence_catalogue.tsv')
            for row in catalogue:
                row.update(start=11000,end=11124,genome_id='a'if row['model_id']=='mA'else'b')
            # Finalization buckets and signature are validated, so adapt them too.
            from test_stage4 import digest
            ev=json.loads((source/'finalization.evidence.json').read_text())
            for b in ev['spec']['buckets']:b['genome_id']='a'if b['model_ids']==['mA']else'b'
            ev['spec']['set_id']=digest(json.dumps(['r',sorted([('g',r['genome_id'],r['model_id'],r['cds_sha256'])for r in catalogue])],sort_keys=True))
            (source/'finalization.evidence.json').write_text(json.dumps(ev))
            state=json.loads((source/'finalization.decisions.json').read_text());state['set_id']=ev['spec']['set_id'];(source/'finalization.decisions.json').write_text(json.dumps(state))
            comp=json.loads((source/'comparison.json').read_text())
            for row in comp['selected']:row['genome_id']='a'if row['model_id']=='mA'else'b'
            (source/'comparison.json').write_text(json.dumps(comp));write_tsv(source/'sequence_catalogue.tsv',catalogue,list(catalogue[0]));seal(source)
            args=parser().parse_args(['report','--results',str(source),'--out',str(root/'dossier'),'--tree','none','--genomes',str(root/'genomes.tsv'),'--synteny-frame',str(root/'frame.json')])
            run(args);payload=json.loads((root/'dossier/evidence.json').read_text())
            self.assertEqual(payload['automatic_synteny']['status'],'computed')
            self.assertTrue(all(abs(r['synteny_S']-25)<1e-8 for r in payload['rows']))
            with (root/'dossier/final_table.tsv').open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            self.assertEqual({r['species']:r['synteny_reference_species'] for r in rows},
                             {'Species mA':'Species mB', 'Species mB':'Species mA'})
            self.assertIn('Reference: ', (root/'dossier/report.html').read_text())

    def test_current_stage3_handoff_exports_automatic_synteny(self):
        from test_project_review import workspace,exported,save_export
        from genecontext.stage4_handoff import run
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);project,_,choices,review=workspace(root)
            raw=root/'raw';raw.mkdir();fixture(raw)
            handoff=root/'handoff.json';data=exported(project,review,choices,handoff)
            mapping={}
            for i,s in enumerate(data['members']):
                gid=['a','b'][i];meta=s['metadata'];mapping[meta['region_id']]=gid
                meta.update(genome_id=gid,contig='chr1',start=11000,end=11600,strand='+')
                s['label']='Species m'+['A','B'][i]+' · selected model'
            for region in data['stage3']['synteny']['regions']:
                region.update(genome_id=mapping[region['region_id']],contig='chr1')
            save_export(handoff,data)
            args=parser().parse_args(['report','--handoff',str(handoff),'--out',str(root/'dossier'),
                '--genomes',str(raw/'genomes.tsv'),'--synteny-frame',str(raw/'frame.json')])
            run(args);payload=json.loads((root/'dossier/evidence.json').read_text())
            self.assertEqual(payload['automatic_synteny']['status'],'computed')
            self.assertTrue(all(abs(r['synteny_S']-25)<1e-8 for r in payload['rows']))
            self.assertIn('synteny/summary.json',json.loads((root/'dossier/seal.json').read_text()))


class AutomaticContractTests(unittest.TestCase):
    def test_repeated_misc_feature_ids_do_not_merge_or_drop_physical_genes(self):
        from genecontext.early_synteny import datasets,parse_annotation
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);fixture(root);gff=root/'b.gff'
            with gff.open('a')as stream:
                for start in [1,101]:stream.write(f'chr1\tt\tsequence_feature\t{start}\t{start+20}\t.\t+\t.\tID=misc_repeated;Note=split leader\n')
            g,_=load_genome(datasets(root/'genomes.tsv')[1],root/'cache',Runner(root))
            self.assertEqual(len(g['genes']),21)
            with gff.open('a')as stream:stream.write('chr1\tt\tgene\t1001\t1600\t.\t+\t.\tID=g_b_chr1_0\n')
            with self.assertRaisesRegex(ValueError,'Repeated annotation ID'):parse_annotation(gff)

    def test_cli_dispatch_reports_status_and_output(self):
        from genecontext.cli import main
        from contextlib import redirect_stdout
        import io
        output=io.StringIO()
        with patch('genecontext.synteny_auto.run',return_value=dict(status='computed',counts={})),redirect_stdout(output):
            self.assertEqual(main(['synteny-auto','--models','models.tsv','--genomes','genomes.tsv','--out','scores']),0)
        self.assertEqual(json.loads(output.getvalue())['summary'],str(Path('scores')/'summary.json'))

    def test_local_runtime_is_checksum_bound_and_changes_with_original_data(self):
        from genecontext.sequence import sha256
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);fixture(root);review=root/'review';review.mkdir()
            path=review/'synteny.runtime.json';path.write_text(json.dumps(dict(schema='gcf_synteny_runtime_v1',options=dict(genomes=str(root/'genomes.tsv')))))
            (review/'seal.json').write_text(json.dumps({path.name:sha256(path)}))
            self.assertEqual(Path(runtime_options(review)['genomes']).resolve(),(root/'genomes.tsv').resolve())
            before=runtime_identity(review);(root/'a.faa').write_text('>changed\nMA\n')
            self.assertNotEqual(before,runtime_identity(review))
            path.write_text('{}')
            with self.assertRaisesRegex(ValueError,'review seal'):runtime_options(review)

    def test_no_reference_does_not_start_network_or_blast(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);models=fixture(root)
            for p in root.glob('*.gff'):p.write_text('')
            with patch('genecontext.synteny_auto.obtain_frame',side_effect=AssertionError('Network should not start')):
                result=calculate(models,root/'genomes.tsv',root/'out',root/'cache')
            self.assertEqual(result['status'],'unavailable')
            self.assertTrue(all(r['status']=='unavailable_reference'for r in result['models'].values()))

    def test_missing_manifest_is_explicit_in_stage4(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);rows=[dict(model_id='m')];args=parser().parse_args(['report','--handoff','input.json','--out',str(root)])
            summary=attach(root,rows,args,Runner(root))
            self.assertEqual(summary['status'],'unavailable');self.assertIsNone(rows[0]['synteny_S'])
            self.assertIn('--genomes',summary['reason'])

    def test_species_frame_is_obtained_once_then_reused_offline(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);fixture(root)
            from genecontext.early_synteny import datasets
            frame=json.loads((root/'frame.json').read_text());entries=datasets(root/'genomes.tsv')
            with patch('genecontext.synteny_auto.automatic_frame',return_value=frame)as fetch:
                obtain_frame(entries,root/'cache');fetch.assert_called_once()
            with patch('genecontext.synteny_auto.automatic_frame',side_effect=AssertionError('Must use pinned cache')):
                self.assertEqual(obtain_frame(entries,root/'cache',offline=True),frame)

if __name__=='__main__':unittest.main()
