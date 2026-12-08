import copy
import csv
import json
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from genecontext.synteny_inputs import summarize_self_hits,prepare_window,verified_witnesses,self_calibration_command
from genecontext.synteny_prepare import verified_target_window
from genecontext.experimental_synteny_soft import local_evidence
from genecontext.synteny_score import score_packet,file_sha,run_pack,evidence_bounds
from test_synteny_score import fixture,edge
from test_experimental_synteny_soft import neighbor,hit


def inputs():
    ref={'a':neighbor('a',-1),'c':neighbor('c',1)}
    target={'b':neighbor('b',-1),'d':neighbor('d',1)}
    f={a:dict(global_top2=[hit(a,b,b)],local_hits=[hit(a,b,b)])for a,b in [('a','b'),('c','d')]}
    r={b:dict(global_top2=[hit(b,a,a)],local_hits=[hit(b,a,a)])for a,b in [('a','b'),('c','d')]}
    sr={a:[hit(a,a,a)]for a in ref};st={b:[hit(b,b,b)]for b in target}
    return ref,target,f,r,sr,st,{('a','b'),('c','d')}


class InputPreparationTests(unittest.TestCase):
    def test_short_flank_uses_only_a_verified_end_that_reaches_the_model(self):
        target = dict(genome_id="target", contig="chr", start=100, end=200, strand="-")
        genome = dict(contig_lengths={"chr": 500}, inputs={"gff3": "a" * 64})
        window = dict(complete=False, counts={"-1": 9, "1": 10}, unresolved_neighbor_genes=[])
        proof = dict(genome_id="target", contig="chr", side="right", start=200, end=500,
                     gff3_sha256="a" * 64, interval_fasta_sha256="b" * 64)
        measured = verified_target_window(window, genome, target, [proof])
        self.assertTrue(measured["complete"])
        self.assertEqual(measured["verified_target_ends"], [proof])
        self.assertEqual(measured["counts"], window["counts"])
        self.assertFalse(verified_target_window(window, genome, target, [proof | {"start": 201}])["complete"])
        self.assertFalse(verified_target_window(window, genome, target | {"strand": "+"}, [proof])["complete"])
        self.assertFalse(verified_target_window(window | {"counts": {"-1": 9, "1": 9}},
                                                genome, target, [proof])["complete"])
        unresolved = window | {"unresolved_neighbor_genes": ["missing_product"]}
        self.assertFalse(verified_target_window(unresolved, genome, target, [proof])["complete"])
        with self.assertRaisesRegex(ValueError, "different annotation"):
            verified_target_window(window, genome, target, [proof | {"gff3_sha256": "c" * 64}])
        with self.assertRaisesRegex(ValueError, "stated chromosome end"):
            verified_target_window(window, genome, target, [proof | {"end": 499}])

    def test_self_calibration_is_uniformly_unmasked(self):
        argv=self_calibration_command('blastp','all_neighbors.faa',threads=2)
        self.assertEqual(argv[argv.index('-seg')+1],'no')
        self.assertEqual(argv[argv.index('-query')+1],argv[argv.index('-subject')+1])

    def test_gene_collapsed_export_preserves_exact_diagonal(self):
        rows=[hit('Z','A','g'),hit('Z','Z','g')]
        result=summarize_self_hits(rows,{'Z':'g'})
        self.assertEqual({r['subject']for r in result['queries']['Z']},{'A','Z'})
        self.assertEqual(result['missing_exact_self'],[])

    def test_absent_diagonal_is_never_invented(self):
        result=summarize_self_hits([hit('Z','A','g')],{'Z':'g'})
        self.assertEqual(result['missing_exact_self'],['Z'])
        self.assertEqual(result['exact_self'],{})

    def test_complete_calibrated_window_matches_previous_preparation(self):
        args=inputs();old=local_evidence(*args);new=prepare_window(*args)
        keys=('source_gene','target_gene','supported_quality','placed_quality')
        self.assertEqual([{k:r[k]for k in keys}for r in old['candidates']],new['lower'])
        self.assertEqual(new['lower'],new['upper'])

    def test_missing_target_self_only_bounds_geometry_and_preserves_presence(self):
        ref,target,f,r,sr,st,seeds=inputs();st['b']=[]
        result=prepare_window(ref,target,f,r,sr,st,seeds,bound_unobserved=True)
        self.assertFalse(result['self_calibrated'])
        self.assertGreater(sum(x['placed_quality']for x in result['lower']),0)
        self.assertEqual([x['supported_quality']for x in result['lower']],
                         [x['supported_quality']for x in result['upper']])
        self.assertTrue(any(lo['placed_quality']<hi['placed_quality']for lo,hi in zip(result['lower'],result['upper'])))

    def test_short_window_is_bounded_instead_of_discarded(self):
        ref,target,f,r,sr,st,seeds=inputs();target.pop('d')
        result=prepare_window(ref,target,f,r,sr,st,{('a','b')},complete=False,max_neighbors_per_side=1,bound_unobserved=True)
        self.assertTrue(result['available'])
        self.assertGreater(result['lower'][0]['placed_quality'],0)
        unknown=[r for r in result['upper']if r['target_gene'].startswith('__unknown')]
        self.assertEqual(len({r['target_gene']for r in unknown}),1)
        self.assertEqual(len(unknown),2) # two alternatives, only one physical slot

    def test_short_window_scores_only_observed_genes_with_full_reference_weights(self):
        ref,target,f,r,sr,st,seeds=inputs();target.pop('d')
        result=prepare_window(ref,target,f,r,sr,st,{('a','b')},complete=False,max_neighbors_per_side=1)
        self.assertFalse(result['complete_extent'])
        self.assertEqual(result['lower'],result['upper'])
        observed = prepare_window(ref, target, f, r, sr, st, {('a', 'b')})
        self.assertEqual(result['lower'], observed['lower'])
        self.assertEqual(result['reference_weights'],{'a':.5,'c':.5})
        self.assertEqual([edge['target_gene'] for edge in result['lower']],['b'])

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_hidden_neighbor_bounds_contain_the_fully_observed_score(self):
        args=inputs();full=prepare_window(*args)
        ref,target,f,r,sr,st,seeds=copy.deepcopy(args);target.pop('d')
        partial=prepare_window(ref,target,f,r,sr,st,{('a','b')},complete=False,max_neighbors_per_side=1,bound_unobserved=True)
        p,frame=fixture();p['reference']['weights']=full['reference_weights']
        p['witnesses']={s:full['lower'] for s in ['A','B','C']}
        p['models'][0]['candidates']=full['lower']
        exact=score_packet(p,frame)['models'][0]['S']
        p['models'][0].update(candidates=partial['lower'],upper_candidates=partial['upper'])
        bounded=score_packet(p,frame)['models'][0]
        self.assertLessEqual(bounded['lower'],exact)
        self.assertGreaterEqual(bounded['upper'],exact)

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_missing_self_bounds_contain_the_calibrated_score(self):
        args=inputs();full=prepare_window(*args)
        ref,target,f,r,sr,st,seeds=copy.deepcopy(args);st['b']=[]
        partial=prepare_window(ref,target,f,r,sr,st,seeds,bound_unobserved=True)
        p,frame=fixture();p['reference']['weights']=full['reference_weights']
        p['witnesses']={s:full['lower'] for s in ['A','B','C']}
        p['models'][0]['candidates']=full['lower']
        exact=score_packet(p,frame)['models'][0]['S']
        p['models'][0].update(candidates=partial['lower'],upper_candidates=partial['upper'])
        bounded=score_packet(p,frame)['models'][0]
        self.assertLessEqual(bounded['lower'],exact)
        self.assertGreaterEqual(bounded['upper'],exact)

    def test_verified_nonprimary_locus_is_eligible(self):
        catalogue=[dict(species='B',assembly='assembly_B',locus_id='gene_B',locus_verified=True,
                        verification=dict(source='review.json',sha256='0'*64),bounds=[edge()])]
        self.assertEqual(verified_witnesses(catalogue),{'B':[edge()]})
        catalogue[0]['locus_rejected']=True
        self.assertEqual(verified_witnesses(catalogue),{})

    def test_unverified_and_competing_loci_are_not_silently_selected(self):
        row=dict(species='B',assembly='asm',locus_id='one',locus_verified=True,
                 verification=dict(source='review.json',sha256='0'*64),bounds=[edge()])
        with self.assertRaisesRegex(ValueError,'Several'):
            verified_witnesses([row,row|dict(locus_id='two')])
        self.assertEqual(verified_witnesses([row|dict(locus_verified=False)]),{})

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_pack_accepts_proven_loci_without_primary_models_and_tracks_their_proof(self):
        with tempfile.TemporaryDirectory()as td:
            root=Path(td);proof=root/'review.json';proof.write_text('{"synthetic_review":true}')
            rows=[dict(panel='gene',model_id='ref',species='A',reference='True',available='True',complete_window='True'),
                  dict(panel='gene',model_id='short',species='B',reference='False',available='True',complete_window='False')]
            with(root/'models.tsv').open('w')as f:
                writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)
            (root/'traces.json').write_text(json.dumps({'ref':{'raw':{'candidates':[]}},
                                                      'short':{'raw':{'candidates':[edge()]}}}))
            (root/'weights.json').write_text(json.dumps({'gene':{'weights':{'a':1.}}}))
            catalogue=[dict(species=s,assembly='asm_'+s,locus_id='locus_'+s,locus_verified=True,
                           verification=dict(source='review.json',sha256=file_sha(proof)),bounds=[edge(b=s)])for s in ['A','B','C']]
            (root/'loci.json').write_text(json.dumps(catalogue))
            args=SimpleNamespace(traces=str(root/'traces.json'),models=str(root/'models.tsv'),weights=str(root/'weights.json'),witnesses=str(root/'loci.json'),panel='gene',data_root=str(root),out=str(root/'packet.json'))
            run_pack(args);packet=json.loads((root/'packet.json').read_text());_,frame=fixture()
            scored = {m['id']: m for m in score_packet(packet, frame, data_root=root)['models']}
            self.assertAlmostEqual(scored['ref']['S'],25)
            self.assertAlmostEqual(scored['short']['S'],25)
            proof.write_text('{"synthetic_review":false}')
            self.assertEqual(score_packet(packet,frame,data_root=root)['status'],'stale_inputs')
            with self.assertRaisesRegex(ValueError,'proof source changed'):
                run_pack(args)

    def test_bounds_cannot_delete_or_weaken_an_observed_edge(self):
        with self.assertRaisesRegex(ValueError,'dominate'):
            evidence_bounds(dict(lower=[edge(q=1)],upper=[edge(q=.5)]),{'a':1})

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_local_uncertainty_retains_a_nonzero_lower_score(self):
        p,frame=fixture();p['models'][0]['candidates']=[edge(q=.8,p=.5)]
        p['models'][0]['upper_candidates']=[edge(q=.8,p=1)]
        r=score_packet(p,frame)['models'][0]
        self.assertAlmostEqual(r['lower'],7.5);self.assertAlmostEqual(r['upper'],15)
        self.assertFalse(r['local_complete']);self.assertIsNone(r['S'])

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_partial_witness_uses_both_bounds_and_keeps_frame_mass(self):
        p,frame=fixture();p['witnesses']['B']=dict(lower=[edge(q=.2)],upper=[edge(q=1)])
        r=score_packet(p,frame)['models'][0]
        self.assertAlmostEqual(r['lower'],7);self.assertAlmostEqual(r['upper'],15)
        self.assertEqual(r['partial_species'],['B'])
        self.assertAlmostEqual(r['assessed_comparison_mass'],1)
        self.assertAlmostEqual(r['fully_assessed_comparison_mass'],.5)

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_geometry_uncertainty_of_witness_does_not_make_its_presence_unknown(self):
        p,frame=fixture();p['witnesses']['B']=dict(lower=[edge(p=.5)],upper=[edge(p=1)])
        r=score_packet(p,frame)['models'][0]
        self.assertAlmostEqual(r['S'],15);self.assertEqual(r['partial_species'],[])

    @unittest.skipUnless(importlib.util.find_spec('scipy'),'Install scoring extra')
    def test_one_unknown_target_slot_cannot_be_reused_for_two_sources(self):
        p,frame=fixture();p['reference']['weights']={'a':.5,'c':.5}
        p['models'][0]['candidates']=[]
        p['models'][0]['upper_candidates']=[edge(a=a,b='unknown_slot')for a in ['a','c']]
        p['witnesses']={s:[edge(a=a,b=a)for a in ['a','c']]for s in ['A','B','C']}
        r=score_packet(p,frame)['models'][0]
        self.assertEqual(r['lower'],0);self.assertAlmostEqual(r['upper'],12.5)

if __name__=='__main__':unittest.main()
