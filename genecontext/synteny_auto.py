"""Automatic raw-input preparation for the versioned synteny objective.

Shared by both Stage 3 producers and the standalone command. No study paths,
manual gene groups, gene-name correspondences or score-driven reference choice.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import json
import re
from pathlib import Path
import shutil
import tempfile

from .early_synteny import (datasets, parse_annotation, fasta_records, cache_lock,
                            verified_cache, seal_cache, build_catalog, iter_products, AA, parse_dataset_annotation)
from .protein_loci import resolve_protein_loci
from .sequence import read_fasta, write_fasta, sha256
from .tools import Runner
from . import annotation_input
from .synteny_score import (METHOD, BOUNDED_SCHEMA, digest, score_packet,
                           is_current, validate_frame, implementation_id)
from .synteny_inputs import prepare_window, summarize_self_hits, self_calibration_command
from .experimental_synteny_soft import redundancy, geometry
from .species_frame import ResearchCache, automatic_frame, frame_from_tree
from .experimental_synteny import parse_species_tree

PARAMETERS=dict(evalue='1e-6',max_target_seqs=5000,max_hsps=1,seg='yes',comp_based_stats=2)
OUTFMT='6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'


class DatasetUnavailable(ValueError):
    """An otherwise reviewed model has no matching supplied dataset metadata."""


def assembly_report(row):
    """Find only an explicit or uniquely assembly-matched official alias table."""
    if row.get('assembly_report'):
        p=Path(row['assembly_report'])
        if not p.is_file():raise ValueError('Assembly report is unavailable')
        return p
    candidates=set()
    for key in ['gff3','fasta','protein']:
        if row.get(key):candidates.update(Path(row[key]).parent.glob('*_assembly_report.txt'))
    accession=re.search(r'GC[AF]_\d+\.\d+',row.get('assembly_accession')or row['genome_id'])
    if accession:candidates={p for p in candidates if accession[0]in p.name}
    if len(candidates)>1:raise ValueError('Several possible assembly reports; specify the matching assembly_report column')
    return next(iter(candidates),None)


def contig_aliases(report,genes):
    """Use official sequence-name/GenBank/RefSeq/UCSC equivalence, no heuristics."""
    if report is None:return {},{}
    observed={g['contig']for g in genes.values()};mapping={};lengths={};ownership={}
    with report.open()as stream:
        for line in stream:
            if line.startswith('#')or not line.strip():continue
            f=line.rstrip('\n').split('\t')
            if len(f)<9:raise ValueError('Malformed NCBI assembly report')
            names={f[i]for i in [0,4,6]+([9]if len(f)>9 else[])if f[i]not in {'na','-',''}}
            key=tuple(sorted(names))
            for name in names:
                if name in ownership and ownership[name]!=key:raise ValueError('Ambiguous assembly sequence alias: '+name)
                ownership[name]=key;lengths[name]=int(f[8])
                mapping[name]=sorted(names&observed)
    for g in genes.values():
        if g['contig']in lengths and g['end']>lengths[g['contig']]:raise ValueError('Annotation exceeds the assembly sequence length')
    return mapping,lengths


def dump(path,value):
    Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n')


def preparation_dependencies():
    return {name:sha256(Path(__file__).with_name(name))for name in
            ['synteny_auto.py','early_synteny.py','protein_loci.py','annotation_input.py','assembly_input.py','stage2_quality.py']}


def cached(cache,category,identity,build):
    path=Path(cache)/category/digest(identity)
    with cache_lock(path.with_suffix('.lock')):
        if not verified_cache(path,identity):
            tmp=Path(tempfile.mkdtemp(prefix=path.name+'.building-',dir=path.parent))
            try:
                build(tmp);seal_cache(tmp,identity);tmp.rename(path)
            except BaseException:
                shutil.rmtree(tmp,ignore_errors=True);raise
    return path


def expand_direct_products(sequences,membership,direct):
    """Separate explicit locus products; do not resolve unbound aliases by force."""
    bindings={}
    for pid,gs in direct.items():
        if len(gs)<2:continue
        seq=sequences.pop(pid);membership.pop(pid,None)
        for gene in sorted(gs):
            internal='__gcf_locus_product__'+hashlib.sha256((pid+'\0'+gene).encode()).hexdigest()
            if internal in sequences:raise ValueError('Locus-specific product ID collision')
            sequences[internal]=seq;membership[internal]={gene}
            bindings[internal]=dict(source_product_id=pid,gene_id=gene,basis='explicit_annotation_product_binding')
    return bindings


def load_genome(row,cache,runner):
    """Keep every supplied protein as a competitor, including unbound IDs."""
    if not row.get('gff3'):
        return None,'Matching annotation is unavailable'
    for key in ['gff3','protein','cds']:
        if row.get(key) and not Path(row[key]).is_file():
            return None,'Dataset file is unavailable: '+key
    keys=['gff3']+(['protein']if row.get('protein')else
         ['cds']if row.get('cds')else ['fasta'])
    if row.get('annotation_provenance'):keys.append('annotation_provenance')
    report=assembly_report(row)
    if report is not None:row=dict(row,assembly_report=str(report));keys.append('assembly_report')
    for key in keys:
        if not row.get(key)or not Path(row[key]).is_file():return None,'Dataset file is unavailable: '+key
    stats={k:Path(row[k]).stat()for k in keys}
    initial={k:sha256(row[k])for k in keys}
    if row.get('annotation_provenance'):
        proof=json.loads(Path(row['annotation_provenance']).read_text())
        if (proof.get('genome_id')!=row['genome_id']or proof.get('snapshot_sha256')!=initial['gff3']
                or not proof.get('source_sha256')or proof.get('source_sha256')!=proof.get('expected_sha256')):
            raise ValueError('Annotation provenance does not match the selected dataset')
    genes,models,_=parse_dataset_annotation(row)
    aliases_by_contig,lengths=contig_aliases(report,genes)
    gtf=annotation_input.is_gtf(row['gff3'])
    if row.get('protein'):
        sequences={}
        for header,seq in fasta_records(row['protein']):
            pid=header.split()[0]
            if gtf:pid=pid.split('|',1)[0]
            if pid in sequences:raise ValueError('Duplicate supplied protein ID: '+pid)
            if not seq or '*' in seq or set(seq)-AA:continue
            sequences[pid]=seq
        annotated=defaultdict(set)
        for item in models.values():
            for pid in item['aliases']:
                if pid in sequences:annotated[pid].add(item['model'].gene)
        membership,aliases=resolve_protein_loci(sequences,annotated)
        direct=annotated
        inputs=initial
    else:
        # The established annotation parser can derive products from CDS/genome.
        catalog=build_catalog(row,Path(cache)/'annotation',runner)
        sequences=read_fasta(catalog['all_products_fasta']);membership=defaultdict(set)
        for product in iter_products(catalog):membership[product['search_id']].add(product['gene_id'])
        direct={pid:set(gs)for pid,gs in membership.items()}
        aliases=[];inputs={k:v['sha256']for k,v in catalog['inputs'].items()}
        if report is not None:inputs['assembly_report']=initial['assembly_report']
    bindings=expand_direct_products(sequences,membership,direct)
    by_gene=defaultdict(list)
    for pid,gs in membership.items():
        if len(gs)==1 and pid in sequences:by_gene[next(iter(gs))].append(pid)
    for gid,gene in genes.items():
        gene['representative']=min(by_gene[gid],key=lambda p:(-len(sequences[p]),p))if by_gene[gid]else None
    for key,before in stats.items():
        after=Path(row[key]).stat()
        if (before.st_size,before.st_mtime_ns,before.st_ctime_ns)!=(after.st_size,after.st_mtime_ns,after.st_ctime_ns):
            raise ValueError('Dataset changed while preparing automatic synteny: '+key)
    result=dict(genes=genes,sequences=sequences,membership=membership,inputs=inputs,
                contig_aliases=aliases_by_contig,contig_lengths=lengths,
                explicit_product_bindings=bindings,
                identity=digest(dict(inputs=inputs,parser=sha256(Path(__file__)),
                    annotation_parser=sha256(Path(__file__).with_name('early_synteny.py')),
                    annotation_input=sha256(Path(annotation_input.__file__)),
                    alias_parser=sha256(Path(__file__).with_name('protein_loci.py')))),
                aliases=Counter(r['status']for r in aliases))
    return result,''


def window(genome,model):
    neighbors={};counts={};unresolved=[]
    contig=model['contig'];known={g['contig']for g in genome['genes'].values()}
    if contig not in known:
        aliases=genome.get('contig_aliases',{}).get(contig,[])
        if len(aliases)>1:raise ValueError('Several annotation sequences match the focal assembly alias')
        if aliases:contig=aliases[0]
    for side in [-1,1]:
        choices=[]
        for gid,g in genome['genes'].items():
            if not g['coding'] or g['contig']!=contig:continue
            if g['end']<=model['start']:s=-1 if model['strand']=='+'else 1;d=model['start']-g['end']
            elif g['start']>=model['end']:s=1 if model['strand']=='+'else -1;d=g['start']-model['end']
            else:continue
            if s==side:choices.append((d,gid,g))
        choices.sort(key=lambda v:(v[0],v[1]))
        for rank,(_,gid,g)in enumerate(choices[:10],1):
            if g['representative'] is None:
                unresolved.append(gid);continue
            neighbors[gid]=dict(gene=gid,rank=side*rank,relative_strand=1 if g['strand']==model['strand']else -1,
                representative=g['representative'],start=g['start'],end=g['end'],strand=g['strand'])
        counts[str(side)]=sum(g['rank']*side>0 for g in neighbors.values())
    return dict(neighbors=neighbors,complete=all(n==10 for n in counts.values()),counts=counts,
                unresolved_neighbor_genes=unresolved)


class Searches:
    def __init__(self,genomes,cache,runner,threads,blastp,makeblastdb):
        self.genomes=genomes;self.cache=Path(cache);self.runner=runner;self.threads=threads
        self.blastp=blastp;self.makeblastdb=makeblastdb;self.tool_sha=sha256(blastp)
        self.bindings={};self.artifacts={}
        for gid,g in genomes.items():
            encoded={'P'+hashlib.sha256(p.encode()).hexdigest()[:32]:p for p in g['sequences']}
            if len(encoded)!=len(g['sequences']):raise ValueError('Encoded protein ID collision')
            self.bindings[gid]=encoded

    def database(self,gid):
        g=self.genomes[gid];identity=dict(genome=g['identity'],makeblastdb=sha256(self.makeblastdb))
        def build(p):
            write_fasta(p/'proteins.faa',[(sid,g['sequences'][pid])for sid,pid in sorted(self.bindings[gid].items())])
            self.runner.run([self.makeblastdb,'-in',p/'proteins.faa','-dbtype','prot','-parse_seqids','-out',p/'db'],p/'database.stdout')
        return cached(self.cache,'databases',identity,build)/'db'

    def parse(self,path,a,b):
        ga,gb=self.genomes[a],self.genomes[b]
        with Path(path).open()as stream:
            for line in stream:
                f=line.rstrip().split('\t')
                if len(f)!=12:raise ValueError('Unexpected BLAST tabular record')
                q=self.bindings[a][f[0]];s=self.bindings[b][f[1]]
                gs=gb['membership'].get(s,set());gene=next(iter(gs))if len(gs)==1 else '__unresolved_protein__'+s
                yield dict(query=q,subject=s,gene=gene,identity=float(f[2])/100,evalue=float(f[8]),bitscore=float(f[9]),
                    coverage_query=(abs(int(f[5])-int(f[4]))+1)/int(f[10]),coverage_subject=(abs(int(f[7])-int(f[6]))+1)/int(f[11]))

    def search(self,a,b,wanted):
        if not wanted:return {}
        ga,gb=self.genomes[a],self.genomes[b]
        identity=dict(source=ga['identity'],target=gb['identity'],queries=sorted(wanted),blastp=self.tool_sha,parameters=PARAMETERS)
        def build(p):
            write_fasta(p/'queries.faa',[(sid,ga['sequences'][pid])for sid,pid in sorted(self.bindings[a].items())if pid in wanted])
            argv=[self.blastp,'-query',p/'queries.faa','-db',self.database(b),'-outfmt',OUTFMT,'-num_threads',str(self.threads)]
            for key,value in PARAMETERS.items():argv += ['-'+key,str(value)]
            self.runner.run(argv,p/'hits.tsv')
        folder=cached(self.cache,'searches',identity,build);self.artifacts[digest(identity)]=dict(identity=identity,raw_sha256=sha256(folder/'hits.tsv'),
            query_bindings={q:ga['explicit_product_bindings'][q]for q in wanted if q in ga['explicit_product_bindings']})
        hits={q:{}for q in wanted}
        for h in self.parse(folder/'hits.tsv',a,b):
            previous=hits[h['query']].get(h['gene'])
            if previous is None or(-h['bitscore'],h['evalue'],h['subject'])<(-previous['bitscore'],previous['evalue'],previous['subject']):hits[h['query']][h['gene']]=h
        return {q:sorted(rows.values(),key=lambda h:(-h['bitscore'],h['evalue'],h['subject']))for q,rows in hits.items()}

    def self_search(self,gid,wanted):
        if not wanted:return {}
        g=self.genomes[gid];required={q:next(iter(g['membership'][q]))for q in wanted}
        identity=dict(source=g['identity'],queries=sorted(wanted),blastp=self.tool_sha,parameters='uniform_self_SEG_no_comp_based_stats_2')
        def build(p):
            write_fasta(p/'queries.faa',[(sid,g['sequences'][pid])for sid,pid in sorted(self.bindings[gid].items())if pid in wanted])
            self.runner.run(self_calibration_command(self.blastp,p/'queries.faa',threads=self.threads),p/'hits.tsv')
        folder=cached(self.cache,'self',identity,build)
        # Self matrices search only requested representatives, not the proteome.
        result=summarize_self_hits(self.parse(folder/'hits.tsv',gid,gid),required)
        self.artifacts[digest(identity)]=dict(identity=identity,raw_sha256=sha256(folder/'hits.tsv'),missing_self=result['missing_exact_self'],
            query_bindings={q:g['explicit_product_bindings'][q]for q in wanted if q in g['explicit_product_bindings']})
        return result['queries']


def traces(rows,allowed):
    return {q:dict(global_top2=hits[:2],local_hits=[h for h in hits if h['gene']in allowed])for q,hits in rows.items()}


def strict_pairs(ref,target,forward,reverse):
    def decisive(h):return bool(h)and(len(h)==1 or h[0]['bitscore']>=1.1*h[1]['bitscore'])
    pairs=set()
    for source,dest,fwd,rev,flip in [(ref,target,forward,reverse,False),(target,ref,reverse,forward,True)]:
        for a,n in source.items():
            f=fwd[n['representative']]['global_top2']
            if not decisive(f)or f[0]['gene']not in dest:continue
            r=rev[f[0]['subject']]['global_top2']
            if not decisive(r)or r[0]['gene']!=a:continue
            f,r=f[0],r[0]
            if min(f['coverage_query'],f['coverage_subject'],r['coverage_query'],r['coverage_subject'])<.8 or min(f['identity'],r['identity'])<.5 or max(f['evalue'],r['evalue'])>1e-20:continue
            pairs.add((f['gene'],a)if flip else(a,f['gene']))
    ca,cb=Counter(a for a,b in pairs),Counter(b for a,b in pairs)
    return {(a,b)for a,b in pairs if ca[a]==cb[b]==1}


def eligible_witnesses(models,windows):
    groups=defaultdict(list)
    for m in models:
        if m['classification']=='primary_target':groups[m['species']].append(m)
    result={}
    for species,part in groups.items():
        loci={(m['genome_id'],m['contig'],m['start'],m['end'],m['strand'])for m in part}
        if len(loci)==1:
            # Products at one locus are not independent votes.
            result[species]=min(part,key=lambda m:m['model_id'])['model_id']
        else:result[species]=None
    return result


def species_distances(tree):
    """Patristic distances on the independent, dated comparison tree."""
    distances = {}

    def visit(node):
        if not node['children']:
            return {node['label']: 0.}
        tips = {}
        for child in node['children']:
            branch = {label: depth + child['length'] for label, depth in visit(child).items()}
            for a, depth_a in tips.items():
                for b, depth_b in branch.items():
                    distances[a, b] = distances[b, a] = depth_a + depth_b
            tips.update(branch)
        return tips

    visit(tree)
    return distances


def closest_reference(model, candidates, distances):
    """Select a complete primary window from the nearest different species."""
    species = model['species']
    return min((other for other in candidates if other['species'] != species),
               key=lambda other: (distances[species, other['species']], other['species'],
                                  other['genome_id'], other['contig'], other['start'], other['model_id']),
               default=None)


def obtain_frame(rows,cache,*,frame=None,tree=None,offline=False):
    taxa=[];seen=set()
    for r in rows:
        name=r.get('species','').strip();taxid=r.get('taxid')or r.get('ncbi_taxid')
        if not name:raise ValueError('Scientific species name missing: '+r['genome_id'])
        if name in seen:continue
        seen.add(name);taxa.append(dict(id=name,name=name,taxid=int(taxid)if taxid else None))
    taxa=sorted(taxa,key=lambda t:t['id'])
    key=digest(taxa);path=Path(cache)/'frames'/(key+'.json');path.parent.mkdir(parents=True,exist_ok=True)
    if frame:
        result=json.loads(Path(frame).read_text());validate_frame(result)
        if set(result['species_weights'])!={t['id']for t in taxa}:raise ValueError('Pinned frame differs from dataset species')
        return result
    if tree:
        return frame_from_tree(parse_species_tree(Path(tree).read_text(),rooted=True),taxa,
                               dict(source='user_supplied_independent_species_tree',tree_sha256=sha256(tree)))
    with cache_lock(path.with_suffix('.lock')):
        if path.exists():
            result=json.loads(path.read_text());validate_frame(result)
            if result['taxa']and {t['id']for t in result['taxa']}!={t['id']for t in taxa}:raise ValueError('Cached species frame differs')
            return result
        result=automatic_frame(taxa,ResearchCache(Path(cache)/'species_requests',offline=offline));dump(path,result)
    return result


def normalize_models(models,entries):
    meta={g['genome_id']:g for g in entries};result=[]
    for raw in models:
        m=dict(raw);mid=m.get('model_id',m.get('id'));gid=m['genome_id']
        if not mid:raise ValueError('Model identity missing')
        if gid not in meta:raise DatasetUnavailable('Matching dataset missing: '+gid)
        species=meta[gid].get('species')or m.get('species')
        if not species:raise DatasetUnavailable('Species name unavailable: '+gid)
        if m.get('classification')not in (None,'','primary_target','special_case'):raise ValueError('Only selected primary/special-case models can be scored')
        if m.get('species')and m['species']!=species:raise ValueError('Model/dataset species conflict: '+mid)
        if not meta[gid].get('species'):meta[gid]['species']=species
        start,end=int(m['start']),int(m['end'])
        if not 0<=start<end or m['strand']not in {'+','-'}:raise ValueError('Invalid focal coordinates')
        result.append(m|dict(model_id=mid,species=species,start=start,end=end,
                            group=m.get('group')or m.get('panel')or m.get('gene')or 'target',
                            classification=m.get('classification')or 'primary_target'))
    if len({m['model_id']for m in result})!=len(result):raise ValueError('Duplicate model ID')
    return result


def calculate(models,genomes_manifest,out,cache,*,frame=None,tree=None,offline=False,threads=2,runner=None):
    """Create portable evidence, scores, sources and diagnostics from raw inputs."""
    if type(threads)is not int or threads<1:raise ValueError('Positive thread count required')
    out=Path(out).resolve();cache=Path(cache).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError('Use a new or empty automatic-synteny output directory')
    out.mkdir(parents=True,exist_ok=True);cache=Path(cache);cache.mkdir(parents=True,exist_ok=True)
    if cache==out or out in cache.parents:raise ValueError('Keep the reusable cache outside the sealed output')
    runner=runner or Runner(out)
    entries=datasets(genomes_manifest)if Path(genomes_manifest).is_file()else []
    summary=dict(schema='gcf_synteny_automatic_v2',method=METHOD,status='preparing',models={},panels={},diagnostics=[])
    def unavailable(reason,status='unavailable_local_evidence'):
        summary.update(status='unavailable',reason=reason)
        for m in models:summary['models'][m['model_id']]=dict(id=m['model_id'],S=None,lower=0.,upper=25.,maximum=25,status=status,reason=reason)
        dump(out/'summary.json',summary);return summary
    try:models=normalize_models(models,entries)
    except DatasetUnavailable as e:return unavailable(str(e))
    if len({r.get('species')for r in entries})<2:return unavailable('At least two distinct species are required')
    genomes={};sources={}
    required={m['genome_id']for m in models}
    for r in entries:
        if r['genome_id']not in required:continue
        try:g,reason=load_genome(r,cache,runner)
        except (ValueError,OSError)as error:
            g=None;reason='Source catalogue rejected: '+str(error)
        if g:genomes[r['genome_id']]=g;sources[r['genome_id']]=g['inputs']
        else:summary['diagnostics'].append(dict(genome_id=r['genome_id'],reason=reason))
    windows={m['model_id']:window(genomes[m['genome_id']],m)for m in models if m['genome_id']in genomes}
    # No network, optimizer or search is needed if no accepted reference can exist.
    if not any(m['classification']=='primary_target' and windows.get(m['model_id'],{}).get('complete')for m in models):
        return unavailable('No accepted primary locus has a complete20-neighbor reference window','unavailable_reference')
    try:species_frame=obtain_frame(entries,cache,frame=frame,tree=tree,offline=offline)
    except(OSError,ValueError,KeyError)as e:return unavailable('Independent species frame unavailable: '+str(e))
    distances = species_distances(species_frame['tree'])
    blastp,makeblastdb=shutil.which('blastp'),shutil.which('makeblastdb')
    if not blastp or not makeblastdb:return unavailable('BLAST+ blastp and makeblastdb are required')
    try:import scipy.optimize
    except ImportError:return unavailable('Install batch-gene-conservation-visualizer[synteny] for the optimizer')
    engine=Searches(genomes,cache,runner,threads,blastp,makeblastdb)
    plans=defaultdict(set)
    for m in models:
        if m['model_id']in windows:plans[m['genome_id']].update(g['representative']for g in windows[m['model_id']]['neighbors'].values())
    selfs={g:engine.self_search(g,wanted)for g,wanted in plans.items()}
    dump(out/'frame.json',species_frame)
    source_identity=dict(datasets=sources,datasets_manifest_sha256=sha256(genomes_manifest),
        preparation_sha256=sha256(Path(__file__)),preparation_dependencies=preparation_dependencies(),scoring_implementation=implementation_id(),parameters=PARAMETERS,
        blastp_sha256=engine.tool_sha,models=[{k:m[k]for k in ['model_id','genome_id','species','group','contig','start','end','strand','classification']}for m in models])
    dump(out/'sources.json',source_identity)
    tracks = {}
    for model in models:
        mid = model['model_id']
        if mid not in windows:
            continue
        genes = genomes[model['genome_id']]['genes']
        tracks[mid] = dict(species=model['species'], contig=model['contig'], start=model['start'],
                           end=model['end'], strand=model['strand'],
                           neighbors=[neighbor | dict(name=genes[gid]['name'], contig=genes[gid]['contig'])
                                      for gid, neighbor in windows[mid]['neighbors'].items()])
    dump(out/'tracks.json', tracks)
    groups=defaultdict(list)
    for m in models:groups[m['group']].append(m)
    for group,part in sorted(groups.items()):
        witnesses=eligible_witnesses(part,windows);by_id={m['model_id']:m for m in part}
        for species,mid in witnesses.items():
            if mid is None:summary['diagnostics'].append(dict(panel=group,species=species,reason='Several accepted physical loci; no comparator selected by score'))
        candidates = []
        reference_weights = {}
        for mid in witnesses.values():
            if mid is None or mid not in windows or not windows[mid]['complete']:
                continue
            model = by_id[mid]
            try:
                reference_weights[mid] = redundancy(windows[mid]['neighbors'], selfs[model['genome_id']])['weights']
            except ValueError:
                continue
            candidates.append(model)

        by_reference = defaultdict(set)
        for model in part:
            reference = closest_reference(model, candidates, distances)
            mid = model['model_id']
            if reference is None:
                summary['models'][mid] = dict(
                    id=mid, S=None, lower=0., upper=25., maximum=25, status='unavailable_reference',
                    reason='No other species has an accepted primary locus with a calibrated complete 20-neighbor window')
            else:
                by_reference[reference['model_id']].add(mid)

        comparisons = []
        witness_ids = set(witnesses.values()) - {None}
        for rid, focal_ids in sorted(by_reference.items()):
            reference = by_id[rid]
            ref = windows[rid]['neighbors']
            rg = reference['genome_id']
            profiles, packet_models = {}, []
            needed = focal_ids | witness_ids
            for m in part:
                mid=m['model_id'];own=windows.get(mid);lo=[];hi=[];reason=''
                if mid not in needed:
                    continue
                if own is None:reason='Matching annotation/proteome unavailable'
                elif not own['neighbors']:reason='No usable annotated neighbors; not measured absence'
                elif mid==rid:lo=hi=[dict(source_gene=a,target_gene=a,supported_quality=1.,placed_quality=1.)for a in ref]
                else:
                    tg=m['genome_id'];target=own['neighbors']
                    if rg==tg:
                        seeds={(a,a)for a in ref if a in target}
                        def identity_traces(first,second):
                            result={}
                            for a,n in first.items():
                                hits=[]
                                if a in second:
                                    hits=[dict(query=n['representative'],subject=second[a]['representative'],gene=a,
                                        identity=1.,evalue=0.,bitscore=1.,coverage_query=1.,coverage_subject=1.)]
                                result[n['representative']]=dict(global_top2=hits,local_hits=hits)
                            return result
                        ft,rt=identity_traces(ref,target),identity_traces(target,ref)
                    else:
                        # All local candidates get an exact-subject reverse query.
                        f=engine.search(rg,tg,{g['representative']for g in ref.values()})
                        r=engine.search(tg,rg,{g['representative']for g in target.values()})
                        extra_r={h['subject']for hh in f.values()for h in hh if h['gene']in target}
                        extra_f={h['subject']for hh in r.values()for h in hh if h['gene']in ref}
                        r.update(engine.search(tg,rg,extra_r-set(r)));f.update(engine.search(rg,tg,extra_f-set(f)))
                        ft,rt=traces(f,set(target)),traces(r,set(ref))
                        seeds=strict_pairs(ref,target,ft,rt)
                    prepared=prepare_window(ref,target,ft,rt,selfs[rg],selfs[tg],seeds,complete=own['complete'])
                    lo,hi=prepared['lower'],prepared['upper']
                profiles[mid]=None if reason else dict(lower=lo,upper=hi)
                if mid in focal_ids:
                    packet_models.append(dict(id=mid,species=m['species'],available=not reason,candidates=lo,upper_candidates=hi,unavailable_reason=reason))

            peer = {species: profiles.get(witnesses.get(species)) for species in species_frame['species_weights']}
            reference_info = dict(id=rid, species=reference['species'], genome_id=rg,
                                  weights=reference_weights[rid], selection='closest_other_complete_primary_on_species_tree')
            packet = dict(schema=BOUNDED_SCHEMA, reference=reference_info, witnesses=peer, models=packet_models,
                          dependencies=[dict(path='sources.json', sha256=sha256(out/'sources.json'))])
            result = score_packet(packet, species_frame, data_root=out)
            if not is_current(result, packet, species_frame, data_root=out):
                raise ArithmeticError('New S result did not verify')
            key = digest([group, rid])[:20]
            evidence_path, scores_path = key + '.evidence.json', key + '.scores.json'
            dump(out/evidence_path, packet)
            dump(out/scores_path, result)
            for row in result['models']:
                mid = row['id']
                summary['models'][mid] = row | dict(reference_model_id=rid, reference_species=reference['species'],
                                                   reference_genome_id=rg,
                                                   reference_distance=distances[by_id[mid]['species'], reference['species']])
            comparisons.append(dict(reference_model_id=rid, reference_species=reference['species'],
                                    evidence=evidence_path, scores=scores_path))
        summary['panels'][group] = dict(status='computed' if comparisons else 'unavailable_reference',
                                        comparisons=comparisons)
    dump(out/'search_provenance.json',engine.artifacts)
    summary.update(status='computed',frame_fingerprint=species_frame['fingerprint'],sources_sha256=sha256(out/'sources.json'),
                   tracks_sha256=sha256(out/'tracks.json'),
                   counts=dict(Counter(r['status']for r in summary['models'].values())),
                   freshness_scope='Immutable prepared evidence; automatic reruns hash original inputs before cache reuse')
    dump(out/'summary.json',summary);return summary


def verify_export(folder):
    """Check prepared scores before a managed Stage4 checkpoint is reused."""
    folder=Path(folder);summary=json.loads((folder/'summary.json').read_text())
    if summary['status']!='computed':return
    sources=json.loads((folder/'sources.json').read_text())
    if sources['preparation_sha256']!=sha256(Path(__file__)):
        raise ValueError('Automatic synteny preparation changed; recompute before reusing S')
    if sources.get('preparation_dependencies')!=preparation_dependencies():
        raise ValueError('Automatic synteny input parser changed; recompute before reusing S')
    if sha256(folder/'tracks.json') != summary['tracks_sha256']:
        raise ValueError('Automatic synteny tracks differ from the saved comparison')
    frame=json.loads((folder/'frame.json').read_text())
    for panel in summary['panels'].values():
        for comparison in panel['comparisons']:
            packet=json.loads((folder/comparison['evidence']).read_text())
            saved=json.loads((folder/comparison['scores']).read_text())
            if not is_current(saved,packet,frame,data_root=folder):
                raise ValueError('Saved automatic synteny is stale; recompute before reusing S')


def attach(root,rows,args,runner):
    """Used before tables, JSON and seal are written by either Stage4 path."""
    if getattr(args,'review_app',None):
        for key,value in runtime_options(args.review_app).items():
            if getattr(args,key,None)in (None,False):setattr(args,key,value)
    folder=Path(root)/'synteny';folder.mkdir()
    if getattr(args,'synteny_mode','auto')=='none':
        summary=dict(status='disabled',reason='Automatic synteny explicitly disabled',models={})
        dump(folder/'summary.json',summary)
    elif not getattr(args,'genomes',None):
        summary=dict(status='unavailable',reason='Matching dataset manifest unavailable; supply --genomes or run through a project',models={})
        dump(folder/'summary.json',summary)
    else:
        summary=calculate(rows,args.genomes,folder,getattr(args,'synteny_cache',None)or Path(root).parent/'.gcf-synteny-cache',
            frame=getattr(args,'synteny_frame',None),tree=getattr(args,'synteny_species_tree',None),
            offline=getattr(args,'synteny_offline',False),threads=args.threads,runner=runner)
    for row in rows:
        r=summary['models'].get(row['model_id'])or dict(S=None,lower=0.,upper=25.,status='unavailable_local_evidence',reason=summary.get('reason','Unavailable'))
        row.update(synteny_score=r,synteny_S=r['S'],synteny_lower=r['lower'],synteny_upper=r['upper'],
                   synteny_score_status=r['status'],synteny_reference_species=r.get('reference_species'),
                   synteny_reference_model_id=r.get('reference_model_id'))
    return {k:v for k,v in summary.items()if k!='models'}|dict(file='synteny/summary.json')


def run(args):
    with Path(args.models).open()as stream:models=list(csv.DictReader(stream,delimiter='\t'))
    return calculate(models,args.genomes,args.out,args.synteny_cache or Path(args.out).resolve().parent/'.gcf-synteny-cache',
        frame=args.synteny_frame,tree=args.synteny_species_tree,offline=args.synteny_offline,threads=args.threads)


def runtime_options(review_app):
    """Read only a checksum-bound local launcher configuration, never page text."""
    root=Path(review_app);path=root/'synteny.runtime.json'
    if not path.exists():return {}
    seal=json.loads((root/'seal.json').read_text())
    if seal.get(path.name)!=sha256(path):raise ValueError('Synteny runtime configuration differs from the review seal')
    value=json.loads(path.read_text())
    allowed={'genomes','synteny_cache','synteny_frame','synteny_species_tree','synteny_offline','synteny_mode','score_references','scoring_standard','scoring_genomes','scoring_evidence'}
    if value.get('schema')!='gcf_synteny_runtime_v1' or set(value['options'])-allowed:
        raise ValueError('Unexpected synteny runtime configuration')
    options=dict(value['options'])
    for key in ['genomes','synteny_cache','synteny_frame','synteny_species_tree','score_references','scoring_standard','scoring_genomes','scoring_evidence']:
        if options.get(key):options[key]=str((root/Path(options[key]).expanduser()).resolve())
    return options


def runtime_identity(review_app):
    options=runtime_options(review_app);sources={}
    genomes = options.get('scoring_genomes') if options.get('scoring_standard') else None
    genomes = genomes or options.get('genomes')
    if genomes and options.get('synteny_mode','auto') != 'none':
        manifest=Path(genomes);sources['manifest']=sha256(manifest)if manifest.is_file()else None
        if manifest.is_file():
            for row in datasets(manifest):
                keys=['gff3','annotation_provenance']+(['protein']if row.get('protein')else
                     ['cds']if row.get('cds')else ['fasta'])
                for key in keys:
                    if row.get(key):
                        p=Path(row[key]);sources[row['genome_id']+':'+key]=sha256(p)if p.is_file()else None
                report=assembly_report(row)
                if report is not None:sources[row['genome_id']+':assembly_report']=sha256(report)
        for key in ['synteny_frame','synteny_species_tree']:
            if options.get(key):
                p=Path(options[key]);sources[key]=sha256(p)if p.is_file()else None
    for key in ('score_references', 'scoring_standard', 'scoring_evidence'):
        if options.get(key):
            p = Path(options[key])
            sources[key] = sha256(p) if p.is_file() else None
    return digest(dict(options=options,sources=sources,environment=runtime_environment()))


def runtime_environment():
    tools={}
    for name in ['blastp','makeblastdb']:
        path=shutil.which(name);tools[name]=sha256(path)if path else None
    return dict(preparation=preparation_dependencies(),scoring=implementation_id(),tools=tools)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--runtime-identity',required=True);args=p.parse_args()
    print(runtime_identity(args.runtime_identity))
