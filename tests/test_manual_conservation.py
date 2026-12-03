"""BGCV is produced by the existing manual STOP4 action, after review only."""
import copy,hashlib,json,os,random,shutil,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from genecontext.cli import parser
from genecontext.conservation_score import fingerprint
from genecontext.manual_conservation import make_standard,read_standard
from genecontext.stage4_handoff import run,read_handoff
from genecontext.stage4_structure import RESIDUES
from genecontext.synteny_frame import SyntenyReferenceFrame

CODONS=dict(zip('ACDEFGHIKLMNPQRSTVWY','GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()))
def sha(s):return hashlib.sha256(s.encode()).hexdigest()


def fixture(root):
    rng=random.Random(1407);a='M'+''.join(rng.choice(list(CODONS)) for _ in range(79));b=a[:40]+('A' if a[40]!='A' else 'G')+a[41:]
    seq={'a':a,'b':b,'reference_q':a};members=[];models={};regions={};contexts=[];roles={}
    for mid in ['a','b']:
        cds=''.join(CODONS[c] for c in seq[mid])+'TAA';gid='genome_'+mid;rid='region_'+mid
        meta=dict(model_id=mid,region_id=rid,genome_id=gid,contig='chr1',start=3000,end=3243,strand='+',
            protein_sha256=sha(seq[mid]),cds_sha256=sha(cds),original_model='rna_'+mid,source='annotation',coding_status='complete_predicted',window_edge=False)
        members.append(dict(id=mid,protein=seq[mid],cds=cds,group='G',label='Species '+mid+' · model',reference=False,metadata=meta))
        models[mid]=dict(decision='inspect',role='target');regions[rid]=dict(decision='inspect',saved=True)
        contexts.append(dict(region_id=rid,genome_id=gid,contig='chr1'))
        roles[mid]=dict(role='primary_target',reason='Reviewed control')
    members.append(dict(id='reference_q',protein=a,cds='',group='G',reference=True,label='Reference species · query',metadata=dict(aliases=[dict(species='Reference species')])) )
    coding={m['id']:m['cds'][:-3] for m in members if not m['reference']}
    alignment=dict(id='a'*24,review_id='alignment-review',phase='alignment',group='G',ids=list(seq),protein=seq,cds=coding)
    phy=dict(status='not_computed',reason='Three-protein synthetic control',leaves=[dict(tree_id='T'+str(i),sequence_ids=[mid],protein_sha256=sha(seq[mid]),included=True,labels=[mid]) for i,mid in enumerate(seq)])
    tree=dict(copy.deepcopy(alignment),id='b'*24,phase='tree',alignment_id=alignment['id'],phylogeny=phy)
    data=dict(schema='gcf_stop4_input_v1',source_review_id='source-review',alignment_review_id='alignment-review',
        stage2=dict(schema='stage2_draft_v1',review_id='source-review',models=models,regions=regions),
        stage3=dict(reviewed=True,decisions=roles,synteny=dict(regions=contexts,reviewed_pairs={},neighborhood=[])),
        members=members,analyses=dict(G=dict(alignment=alignment,tree=tree)))
    frame=SyntenyReferenceFrame.build([dict(genome_id='query_genome',species='Reference species',input_sha256={'gff3':'c'*64})],
        [dict(genome_id='query_genome',group='G',gene_id='focal',contig='chr1',start=3000,end=3243,strand='+')],name='query owners',version='1',mode='standard')
    standard=make_standard(name='Synthetic manual integration control',version='1',frame=frame,reference_by_group={'G':'reference_q'},
        reference_sequences={'reference_q':a},species_weights={'Species a':.5,'Species b':.5},
        records=[dict(id=str(i),group='family'+str(i),components={x:v for x in 'BASD'}) for i,v in enumerate([.2,.8])],preparation_fingerprint=fingerprint('saved-local-S'))
    p=frame.to_dict();loc=p['loci'][0];scoring=dict(standard=standard,synteny={})
    for m in members:
        if m['reference']:continue
        identity={k:m['metadata'][k] for k in ('genome_id','contig','start','end','strand','protein_sha256')}
        edge=dict(source_gene='neighbor',target_gene='matched',placed_quality=.6)
        scoring['synteny'][m['id']]=dict(model_identity=identity,reference_frame_fingerprint=p['fingerprint'],preparation_fingerprint=standard['preparation_fingerprint'],
            directed_evidence=[dict(reference_id=loc['reference_id'],locus_fingerprint=loc['fingerprint'],prepared=dict(lower=[edge],upper=[edge],reference_weights={'neighbor':1}))])
    data['scoring_context']=scoring
    return data,seq


def handoff(path,data):
    raw=json.dumps(data);path.write_text(json.dumps(dict(payload=raw,sha256=sha(raw))))


def structures(root,seq):
    reverse={v:k for k,v in RESIDUES.items()};entries=[]
    for sid,protein in seq.items():
        path=root/(sid+'.pdb')
        path.write_text('\n'.join(f'ATOM  {i:5d}  CA  {reverse[aa]:3s} A{i:4d}    {i*1.:8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{85.:6.2f}           C' for i,aa in enumerate(protein,1))+'\nEND\n')
        entries.append(dict(sequence_id=sid,file=path.name,file_sha256=sha(path.read_text()),protein_sha256=sha(protein),source='Synthetic test control'))
    cat=root/'structures.json';cat.write_text(json.dumps(dict(schema='stage4_structures_v1',entries=entries)))
    engine=root/'usalign-control';engine.write_text('#!/usr/bin/env python3\nimport sys\nn=sum(l.startswith("ATOM") for l in open(sys.argv[1]))\nprint(f"Aligned length= {n}, RMSD= 1.0, Seq_ID=n_identical/n_aligned= 0.9\\nTM-score= 0.85 (normalized by length of Structure_1: L={n})\\nTM-score= 0.80 (normalized by length of Structure_2: L={n})")\n');engine.chmod(0o755)
    return cat,engine


class ManualConservation(unittest.TestCase):
    @unittest.skipUnless(shutil.which('blastp'),'requires local BLAST+')
    def test_existing_stop4_action_produces_one_score_four_contributions_and_exports(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,seq=fixture(root);f=root/'manual.json';handoff(f,data);cat,engine=structures(root,seq)
            out=root/'STOP4';args=parser().parse_args(['report','--handoff',str(f),'--out',str(out),'--structures',str(cat),'--usalign',str(engine)])
            self.assertEqual(run(args),0)
            result=json.loads((out/'evidence.json').read_text());self.assertEqual(result['conservation']['status'],'computed')
            rows={r['model_id']:r for r in result['rows']};score=rows['b']['conservation']
            self.assertIsNotNone(score['measurements']['B'])
            for v in score['measurements']['A']:self.assertAlmostEqual(v,1)
            self.assertEqual(score['measurements']['S'],[.6,.6]);self.assertEqual(score['measurements']['D'],.8)
            for side in [0,1]:self.assertAlmostEqual(score['index_100'][side],sum(v[side] for v in score['contributions_25'].values()))
            self.assertEqual(score['index_100'][0],score['index_100'][1]);self.assertEqual(score['synteny_reference']['reference_mode'],'standard')
            self.assertIsNone(rows['a']['conservation']['measurements']['D'])
            self.assertLess(rows['a']['conservation']['index_100'][0],rows['a']['conservation']['index_100'][1])
            self.assertIn('BGCV_lower',(out/'final_table.tsv').read_text());self.assertTrue((out/'conservation/scores.tsv').is_file())
            self.assertIn('BGCV /100',(out/'report.html').read_text());self.assertIn('conservation/scores.json',(out/'seal.json').read_text())

    @unittest.skipUnless(shutil.which('blastp') and shutil.which('makeblastdb'),'requires BLAST+')
    def test_manual_finish_can_measure_local_S_from_registered_datasets(self):
        from genecontext.synteny_prepare import preparation_fingerprint
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,seq=fixture(root);rng=random.Random(17)
            neighbors=['M'+''.join(rng.choice(list(CODONS)) for _ in range(79)) for _ in range(20)]
            rows=[];hashes={}
            for gid,sp,focal in [('query_genome','Reference species',seq['reference_q']),('genome_a','Species a',seq['a']),('genome_b','Species b',seq['b'])]:
                gff=root/(gid+'.gff');protein=root/(gid+'.faa')
                features=['##gff-version 3','##sequence-region chr1 1 10000'];proteins=[]
                spans=[(1000+i*150,neighbors[i]) for i in range(10)]+[(3500+i*150,neighbors[i+10]) for i in range(10)]+[(3000,focal)]
                for i,(start,aa) in enumerate(spans):
                    gene='focal' if i==20 else 'n'+str(i);pid='protein_'+gene
                    end=start+243
                    features += [f'chr1\ttest\tgene\t{start+1}\t{end}\t.\t+\t.\tID={gene};gene_biotype=protein_coding',
                        f'chr1\ttest\tmRNA\t{start+1}\t{end}\t.\t+\t.\tID=rna_{gene};Parent={gene}',
                        f'chr1\ttest\tCDS\t{start+1}\t{end-3}\t.\t+\t0\tParent=rna_{gene};protein_id={pid}']
                    proteins.append('>'+pid+'\n'+aa+'\n')
                gff.write_text('\n'.join(features)+'\n');protein.write_text(''.join(proteins))
                rows.append(dict(genome_id=gid,species=sp,gff3=gff.name,protein=protein.name))
                hashes[gid]=dict(gff3=hashlib.sha256(gff.read_bytes()).hexdigest(),protein=hashlib.sha256(protein.read_bytes()).hexdigest())
            from genecontext.sequence import write_tsv
            manifest=root/'datasets.tsv';write_tsv(manifest,rows,['genome_id','species','gff3','protein'])
            frame=SyntenyReferenceFrame.build([dict(genome_id='query_genome',species='Reference species',input_sha256=hashes['query_genome'])],
                [dict(genome_id='query_genome',group='G',gene_id='focal',contig='chr1',start=3000,end=3243,strand='+')],name='query owners',version='raw-test',mode='standard')
            old=data['scoring_context']['standard']
            data['scoring_context']=dict(standard=make_standard(name='Raw manual S control',version='1',frame=frame,
                reference_by_group=old['reference_by_group'],reference_sequences=old['reference_sequences'],species_weights=old['species_weights'],
                records=old['calibration']['records'],preparation_fingerprint=preparation_fingerprint(frame)),
                datasets=dict(path=str(manifest),sha256=hashlib.sha256(manifest.read_bytes()).hexdigest()))
            f=root/'manual.json';handoff(f,data);cat,engine=structures(root,seq);out=root/'STOP4'
            args=parser().parse_args(['report','--handoff',str(f),'--out',str(out),'--structures',str(cat),'--usalign',str(engine)])
            run(args)
            result=json.loads((out/'evidence.json').read_text());scores=[r['conservation'] for r in result['rows']]
            for value in scores:
                for bound in value['measurements']['S']:self.assertAlmostEqual(bound,1)
            self.assertTrue((out/'conservation/synteny_pairs.json').is_file())
            b=next(r for r in scores if r['model_id']=='b');self.assertEqual(b['index_100'][0],b['index_100'][1])

    def test_unreviewed_and_stale_data_do_not_produce_a_final_score(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,seq=fixture(root);f=root/'manual.json';data['stage3']['reviewed']=False;handoff(f,data)
            with self.assertRaises(ValueError):read_handoff(f)
            self.assertFalse((root/'STOP4').exists())
            data['stage3']['reviewed']=True;data['scoring_context']['synteny']['a']['model_identity']['start']=2999;handoff(f,data)
            args=parser().parse_args(['report','--handoff',str(f),'--out',str(root/'STOP4')])
            with patch('genecontext.manual_conservation.measure_b',return_value=(.7,{})):
                with self.assertRaisesRegex(ValueError,'another model'):run(args)
            self.assertFalse((root/'STOP4/seal.json').exists())

    def test_standard_mismatch_and_changed_calibration_are_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            data,_=fixture(Path(d));p=data['scoring_context']['standard'];p['calibration']['records'][0]['components']['B']=[1,1]
            p['fingerprint']=fingerprint({k:v for k,v in p.items() if k!='fingerprint'})
            with self.assertRaises(ValueError):read_standard(p)

    def test_scoring_does_not_force_the_registered_reference_into_reviewed_alignment(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,_=fixture(root);data['members']=[m for m in data['members'] if not m['reference']]
            for phase in ['alignment','tree']:
                checkpoint=data['analyses']['G'][phase];checkpoint['ids'].remove('reference_q');checkpoint['protein'].pop('reference_q')
            data['analyses']['G']['tree']['phylogeny']['leaves']=[l for l in data['analyses']['G']['tree']['phylogeny']['leaves'] if 'reference_q' not in l['sequence_ids']]
            f=root/'manual.json';handoff(f,data);out=root/'STOP4';args=parser().parse_args(['report','--handoff',str(f),'--out',str(out)])
            with patch('genecontext.manual_conservation.measure_b',return_value=(.7,{})):run(args)
            payload=json.loads((out/'evidence.json').read_text())
            self.assertEqual(len(payload['rows']),2)
            self.assertTrue(all('A' not in r['conservation']['incomplete_axes'] for r in payload['rows']))
            self.assertTrue(all(r['conservation']['measurements']['B']==.7 for r in payload['rows']))

    def test_unavailable_standard_is_explicit_and_does_not_fit_on_candidates(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,_=fixture(root);data.pop('scoring_context');f=root/'manual.json';handoff(f,data)
            args=parser().parse_args(['report','--handoff',str(f),'--out',str(root/'STOP4')])
            with patch('genecontext.manual_conservation.measure_b',side_effect=AssertionError('No uncalibrated automatic score')):
                run(args)
            out=json.loads((root/'STOP4/evidence.json').read_text())
            self.assertEqual(out['conservation']['status'],'standard_not_configured')
            self.assertTrue(all('conservation' not in r for r in out['rows']))

    def test_saved_measurements_replay_without_running_analysis(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,_=fixture(root);f=root/'manual.json';handoff(f,data)
            context=data['scoring_context']
            evidence=dict(schema='bgcv_scoring_evidence_v1',
                standard_fingerprint=context['standard']['fingerprint'],models={})
            for mid,synteny in context['synteny'].items():
                evidence['models'][mid]=dict(model_identity=dict(group='G', **synteny['model_identity']),
                    components=dict(B=.7,A=[.5,.9],D=None),reasons={'D':'no structure'},
                    synteny=synteny)
            saved=root/'measurements.json';saved.write_text(json.dumps(evidence))
            out=root/'report'
            args=parser().parse_args(['report','--handoff',str(f),'--out',str(out),'--scoring-evidence',str(saved)])
            with patch('genecontext.manual_conservation.measure_b',side_effect=AssertionError('BLASTP rerun')), \
                 patch('genecontext.manual_conservation.alignment_scores',side_effect=AssertionError('A rerun')), \
                 patch('genecontext.manual_conservation.structure_d',side_effect=AssertionError('D rerun')):
                self.assertEqual(run(args),0)
            artifact=json.loads((out/'evidence.json').read_text())
            self.assertTrue(all(r['conservation']['measurements']==dict(B=.7,A=[.5,.9],S=[.6,.6],D=None)
                                for r in artifact['rows']))
            self.assertEqual(artifact['conservation']['evidence_fingerprint'],fingerprint(evidence))
            self.assertTrue((out/'conservation/imported_measurements.json').is_file())
            evidence['models']['a']['model_identity']['start']-=1
            saved.write_text(json.dumps(evidence))
            with self.assertRaisesRegex(ValueError,'Saved scoring evidence changed'):
                from genecontext.conservation import verify_scores
                verify_scores(out,evidence_file=saved)
            args.out=str(root/'stale')
            with self.assertRaisesRegex(ValueError,'another model'):
                run(args)

    def test_absent_primary_species_stays_unknown_in_manual_A(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,_=fixture(root);old=data['scoring_context']['standard']
            data['scoring_context']['standard']=make_standard(name='Missing peer control',version='1',
                frame=SyntenyReferenceFrame(old['frame']),reference_by_group=old['reference_by_group'],
                reference_sequences=old['reference_sequences'],species_weights={'Species a':1/3,'Species b':1/3,'Missing species':1/3},
                records=old['calibration']['records'],preparation_fingerprint=old['preparation_fingerprint'])
            f=root/'manual.json';handoff(f,data);out=root/'STOP4';args=parser().parse_args(['report','--handoff',str(f),'--out',str(out)])
            with patch('genecontext.manual_conservation.measure_b',return_value=(.7,{})):run(args)
            result=json.loads((out/'evidence.json').read_text())
            for row in result['rows']:
                self.assertAlmostEqual(row['conservation']['measurements']['A'][0],.5)
                self.assertAlmostEqual(row['conservation']['measurements']['A'][1],1)
                self.assertIn('A',row['conservation']['incomplete_axes'])

    def test_project_standard_carried_from_model_review_without_extra_scoring_step(self):
        from genecontext.alignment_review import build
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);data,_=fixture(root);context=data['scoring_context'];p=root/'standard.json';p.write_text(json.dumps(context['standard']))
            pool=dict(sequences=data['members'],selected=['a','b','reference_q'],visible=['a','b','reference_q'])
            provenance=dict(source_review_id='old',kind='synthetic')
            with patch('genecontext.alignment_review.legacy_pool',return_value=(pool,provenance)):
                _,saved=build('source',root/'review',legacy=True,args=SimpleNamespace(scoring_standard=str(p)))
            self.assertEqual(saved['scoring_context']['standard'],context['standard'])
            script=Path(__import__('genecontext.stage4_handoff',fromlist=['x']).__file__).with_name('stop4_handoff.txt').read_text()
            self.assertIn('scoring_context:seed.scoring_context',script)

if __name__=='__main__':unittest.main()
