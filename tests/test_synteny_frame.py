"""Reference identity, sampling invariance and calibration contracts for S."""
import copy
import io
import json
from pathlib import Path
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from unittest.mock import patch
from types import SimpleNamespace

from genecontext.conservation_score import FrozenCalibrator, fingerprint
from genecontext.synteny_frame import SyntenyReferenceFrame, KERNEL, EVIDENCE_SCHEMA


def genome(gid):
    return dict(genome_id=gid, species='Species '+gid, assembly_accession='ASM_'+gid,
        input_sha256=dict(gff3=fingerprint(gid)))


def locus(gid, gene=None):
    return dict(genome_id=gid, gene_id=gene or gid+'_gene', contig='chr1', start=10, end=20,
        strand='+', neighbors=[dict(gene_id=gid+'_neighbor', start=30, end=40)])


def frame(ids=('duck', 'frog', 'shark', 'turtle')):
    return SyntenyReferenceFrame.build([genome(g) for g in ids], [locus(g) for g in ids],
        name='query-test', version='1', mode='standard')


def observations(f, values):
    return [dict(reference_id=r['reference_id'], locus_fingerprint=r['fingerprint'],
        S=values[r['gene_id']], **({'reason':'search_unavailable'} if values[r['gene_id']] is None else {}))
        for r in f.to_dict()['loci'] if r['gene_id'] in values]


def score(f, values, gid='other', species='Species other', prep=None):
    p=f.to_dict()
    return f.score(gid, observations(f, values), target_species=species,
        frame_fingerprint=p['fingerprint'], component_contract=p['component_contract'],
        preparation_fingerprint=prep or fingerprint('fixed-preparation'))


def stage1_input():
    ids=['duck','frog','shark','turtle']
    gs=[genome(g) for g in ids]
    return dict(config=dict(gene='GENE'), queries=[dict(id='q'+g, members=[dict(query='query_'+g,
        species='Species '+g)]) for g in ids], genomes=[dict(genome_id='target-only')],
        early_synteny=dict(parameters=dict(max_neighbors=10,max_distance=0),
            datasets=[dict(genome_id=g['genome_id'], species=g['species'], assembly_accession=g['assembly_accession'],
                inputs={k:dict(sha256=v) for k,v in g['input_sha256'].items()}) for g in gs],
            source_resolution=[dict(query='query_'+g, sources=[dict(genome_id=g,gene_id=g+'_gene')]) for g in ids],
            references=[dict(locus(g),queries=['query_'+g]) for g in ids]))


class FrameTests(unittest.TestCase):
    def test_all_actual_query_genomes_and_no_target_batch_dependency(self):
        data=stage1_input(); before=copy.deepcopy(data)
        a=SyntenyReferenceFrame.from_query_sources(data).to_dict()
        self.assertEqual({g['genome_id'] for g in a['genomes']},{'duck','frog','shark','turtle'})
        self.assertEqual(data,before)
        data['genomes'] += [dict(genome_id='outgroup')]
        data['early_synteny']['datasets'] += [dict(genome_id='outgroup', inputs=dict(gff3=dict(sha256='a'*64)))]
        data['loci']=[dict(genome_id='outgroup',locus_id='unrelated')]
        self.assertEqual(a,SyntenyReferenceFrame.from_query_sources(data).to_dict())
        data['queries'].reverse();data['early_synteny']['references'].reverse()
        self.assertEqual(a,SyntenyReferenceFrame.from_query_sources(data).to_dict())

    def test_unresolved_source_is_not_silently_dropped_or_guessed_from_species(self):
        data=stage1_input();data['early_synteny']['source_resolution'][0]['sources']=[]
        data['early_synteny']['references']=data['early_synteny']['references'][1:]
        with self.assertRaisesRegex(ValueError,'source genome unresolved'):
            SyntenyReferenceFrame.from_query_sources(data)
        data['queries'][0]['members'][0]['source_genome_id']='duck'
        f=SyntenyReferenceFrame.from_query_sources(data)
        result=score(f,{g+'_gene':1 for g in ['frog','shark','turtle']})
        self.assertEqual(result['S'],[.75,1]);self.assertEqual(result['unresolved_reference_mass'],.25)
        self.assertEqual(result['references'][0]['reasons'],['reference_locus_unresolved'])

    def test_missing_mass_zero_and_custom_selection_have_different_meanings(self):
        f=frame(('duck','frog'))
        result=score(f,{'duck_gene':1})
        self.assertEqual(result['S'],[.5,1])
        self.assertEqual(score(f,{'duck_gene':1,'frog_gene':0})['S'],[.5,.5])
        self.assertEqual(score(f,{'duck_gene':1,'frog_gene':None})['S'],[.5,1])
        custom=f.select(['duck'],name='chosen duck',version='2')
        self.assertEqual(score(custom,{'duck_gene':1})['S'],[1,1])
        self.assertEqual(score(custom,{'duck_gene':1})['reference_mode'],'custom')
        self.assertNotEqual(f.to_dict()['fingerprint'],custom.to_dict()['fingerprint'])
        with self.assertRaises(ValueError):f.select(['foreign'],name='x',version='1')

    def test_ambiguous_copies_remain_a_hull_including_unobserved_alternatives(self):
        f=SyntenyReferenceFrame.build([genome('duck')],[locus('duck','copy1'),locus('duck','copy2')],name='copies',version='1',mode='custom')
        self.assertEqual(score(f,{'copy1':.8,'copy2':.2})['S'],[.2,.8])
        self.assertEqual(score(f,{'copy1':.8})['S'],[0,1])

    def test_same_species_in_another_assembly_cannot_be_a_self_reference(self):
        f=frame(('duck','frog'))
        self.assertEqual(score(f,{'frog_gene':.4},gid='other_duck_assembly',species='Species duck')['S'],[.4,.4])
        with self.assertRaisesRegex(ValueError,'Self-reference'):
            score(f,{'duck_gene':1},gid='other_duck_assembly',species='Species duck')
        with self.assertRaisesRegex(ValueError,'conflicts'):
            score(f,{},gid='duck',species='Wrong species')
        single=f.select(['duck'],name='duck',version='1')
        self.assertIsNone(score(single,{},gid='duck',species='Species duck')['S'])

    def test_not_applicable_is_not_unknown_or_zero(self):
        f=SyntenyReferenceFrame.build([genome('duck')],[],name='lost',version='1',mode='custom',inapplicable={'duck':'verified focal locus absent'})
        r=score(f,{})
        self.assertIsNone(r['S']);self.assertEqual(r['status'],'not_applicable')
        r2=score(SyntenyReferenceFrame.build([genome('duck')],[],name='unresolved',version='1',mode='custom'),{})
        self.assertEqual(r2['S'],[0,1])

    def test_seal_and_measurement_identity_are_checked(self):
        f=frame();p=f.to_dict();p['loci'][0]['end']=21
        with self.assertRaises(ValueError):SyntenyReferenceFrame(p)
        f=frame();p=f.to_dict();rows=observations(f,{'duck_gene':1});rows[0]['locus_fingerprint']='a'*64
        with self.assertRaisesRegex(ValueError,'different reference locus'):
            f.score('x',rows,target_species='x',frame_fingerprint=p['fingerprint'],component_contract=p['component_contract'],preparation_fingerprint='b'*64)
        with self.assertRaises(ValueError):
            f.score('x',[],target_species='x',frame_fingerprint='x',component_contract=p['component_contract'],preparation_fingerprint='b'*64)
        with self.assertRaises(ValueError):
            f.score('x',[],target_species='x',frame_fingerprint=p['fingerprint'],component_contract=p['component_contract'],preparation_fingerprint='unversioned')

    def test_full_composite_rejects_custom_frame_and_changed_preparation(self):
        f=frame();s=score(f,{g+'_gene':.5 for g in ['duck','frog','shark','turtle']})
        contract=dict(B='B1',A='A1',S=s['S_feature_contract'],D='D1')
        c=FrozenCalibrator.fit([dict(id='one',group='g',components={a:.5 for a in 'BASD'})],scope='test',feature_contract=contract)
        result=c.score_with_synteny(dict(B=.5,A=.5,D=.5),s,feature_contract=contract)
        self.assertEqual(result['synteny_reference']['reference_frame_fingerprint'],f.to_dict()['fingerprint'])
        self.assertEqual(result['index_100'],[50,50])
        for other in [score(f,{},prep=fingerprint('changed weights')),score(f.select(['duck'],name='duck',version='1'),{})]:
            with self.assertRaises(ValueError):c.score_with_synteny(dict(B=.5,A=.5,D=.5),other,feature_contract=contract)

    def test_cli_end_to_end_and_no_implicit_anchor_count_conversion(self):
        from genecontext.cli import main
        with tempfile.TemporaryDirectory() as d,redirect_stdout(io.StringIO()),redirect_stderr(io.StringIO()):
            root=Path(d);fpath=root/'frame.json';result=root/'scores.json'
            with patch('genecontext.stage1.verify',return_value=(root,stage1_input())):
                self.assertEqual(main(['score-reference-frame','--results',str(root),'--out',str(fpath)]),0)
            f=SyntenyReferenceFrame(json.loads(fpath.read_text()));p=f.to_dict()
            packet=dict(schema=EVIDENCE_SCHEMA,reference_frame_fingerprint=p['fingerprint'],component_contract=p['component_contract'],preparation_fingerprint=fingerprint('prep'),
                records=[dict(model_id='m',target_genome_id='other',target_species='Other species',directed_evidence=observations(f,{'duck_gene':1,'frog_gene':.5}))])
            ep=root/'directed.json';ep.write_text(json.dumps(packet))
            self.assertEqual(main(['score-synteny','--frame',str(fpath),'--evidence',str(ep),'--out',str(result)]),0)
            self.assertIsNone(json.loads(result.read_text())['records'][0]['S'])
            complete = root/'complete.json'
            packet['records'][0]['directed_evidence'] = observations(f, {
                'duck_gene': 1, 'frog_gene': .5, 'shark_gene': 1, 'turtle_gene': 0})
            ep.write_text(json.dumps(packet))
            self.assertEqual(main(['score-synteny','--frame',str(fpath),'--evidence',str(ep),'--out',str(complete)]),0)
            self.assertEqual(json.loads(complete.read_text())['records'][0]['S'], .625)
            self.assertEqual(main(['score-synteny','--frame',str(fpath),'--evidence',str(ep),'--out',str(result)]),2)
            custom=root/'custom.json'
            self.assertEqual(main(['score-reference-frame','--frame',str(fpath),'--reference-genome','duck','--out',str(custom)]),0)
            self.assertEqual(json.loads(custom.read_text())['mode'],'custom')
            packet['schema']='early_synteny_v1';ep.write_text(json.dumps(packet))
            self.assertEqual(main(['score-synteny','--frame',str(fpath),'--evidence',str(ep),'--out',str(root/'bad.json')]),2)
            self.assertFalse((root/'bad.json').exists())

    def test_stage1_automatically_exports_the_query_frame_and_preserves_context(self):
        from genecontext.stage1_context import attach
        data=stage1_input();early=data.pop('early_synteny')
        data.update(review_id='review', commands=[], loci=[], query_provenance={})
        data['config']['query_type']='protein'
        early.update(loci=[],errors=[])
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'raw').mkdir();manifest=root/'datasets.tsv';manifest.write_text('genome_id\n')
            args=SimpleNamespace(early_synteny='auto',datasets=str(manifest),threads=1,neighbor_cache=str(root/'cache'))
            with patch('genecontext.early_synteny.run_early_synteny',return_value=copy.deepcopy(early)), \
                 patch('genecontext.query_source_lookup.enrich',return_value={'records':[]}), \
                 patch('genecontext.stage1_limit.apply_limit'):
                self.assertFalse(attach(args,root,data))
            saved=json.loads((root/'raw/early_synteny/synteny_reference_frame.json').read_text())
            self.assertEqual(data['early_synteny']['score_reference_frame']['frame'],saved)
            self.assertEqual(len(saved['genomes']),4)
            self.assertEqual(len(data['early_synteny']['references']),4)

    def test_project_catalogue_keeps_genes_separate_on_one_calibration_contract(self):
        data=stage1_input()
        a=SyntenyReferenceFrame.from_query_sources(data)
        data['config']['gene']='OTHER'
        for r in data['early_synteny']['references']:
            r['gene_id'] += '_other'
            r['start'] += 100
            r['end'] += 100
        b=SyntenyReferenceFrame.from_query_sources(data)
        project=SyntenyReferenceFrame.combine_query_frames([a,b],name='project',version='1')
        p=project.to_dict();out=[]
        for group,value in [('GENE',.2),('OTHER',.8)]:
            rows=[dict(reference_id=r['reference_id'],locus_fingerprint=r['fingerprint'],S=value)
                for r in p['loci'] if r['group']==group]
            result=project.score('outside',rows,group=group,target_species='Other species',
                frame_fingerprint=p['fingerprint'],component_contract=p['component_contract'],
                preparation_fingerprint=fingerprint('global prep'))
            self.assertEqual(result['S'],[value,value]);out.append(result)
        self.assertEqual(out[0]['S_feature_contract'],out[1]['S_feature_contract'])
        self.assertEqual(project.to_dict(),SyntenyReferenceFrame.combine_query_frames([b,a],name='project',version='1').to_dict())


if __name__=='__main__':unittest.main()
