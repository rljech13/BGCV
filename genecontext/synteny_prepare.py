"""Raw local-S preparation, reusing the verified fixed-window search algorithm.

Selected generic functions migrated from the retained implementation; no species
whitelist, study paths, legacy breadth multiplier or live-workspace dependency.
"""
from collections import Counter,defaultdict
import hashlib,json,math,re,shutil,tempfile
from pathlib import Path
from .early_synteny import (parse_annotation,fasta_records,build_catalog,iter_products,
    AA,cache_lock,verified_cache,seal_cache)
from .protein_loci import resolve_protein_loci
from .sequence import read_fasta,write_fasta,sha256
from .synteny_inputs import prepare_window,summarize_self_hits,self_calibration_command
from .conservation_score import fingerprint as digest,directed_context_retention

PARAMETERS=dict(evalue='1e-6',max_target_seqs=5000,max_hsps=1,seg='yes',comp_based_stats=2)
OUTFMT='6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'
SEGMENTS={'V_segment','D_segment','J_segment','C_region'}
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
    from .early_synteny import gene_projections
    observed={p['contig']for g in genes.values()for p in gene_projections(g)};mapping={};lengths={};ownership={}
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
    for gene in genes.values():
        for g in gene_projections(gene):
            if g['contig']in lengths and g['end']>lengths[g['contig']]:raise ValueError('Annotation exceeds the assembly sequence length')
    return mapping,lengths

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
    genes,models,_=parse_annotation(row['gff3'])
    aliases_by_contig,lengths=contig_aliases(report,genes)
    gtf=Path(row['gff3']).name.lower().endswith(('.gtf','.gtf.gz'))
    if gtf:raise ValueError('Raw S requires normalized GFF3; do not treat GTF as GFF3')
    if row.get('protein'):
        sequences={}
        for header,seq in fasta_records(row['protein']):
            pid=header.split()[0]
            if gtf:pid=pid.split('|',1)[0]
            if pid in sequences:raise ValueError('Duplicate supplied protein ID: '+pid)
            if not seq or '*' in seq or set(seq)-AA:continue
            sequences[pid]=seq
        annotated=defaultdict(set)
        from .early_synteny import annotation_product_bindings
        for gene_id, aliases_for_model in annotation_product_bindings(genes,models):
            for pid in aliases_for_model:
                if pid in sequences:annotated[pid].add(gene_id)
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
        usable=by_gene[gid] if gene.get('geometry_status','linear')=='linear' and gene['models'] else []
        gene['representative']=min(usable,key=lambda p:(-len(sequences[p]),p))if usable else None
    for key,before in stats.items():
        after=Path(row[key]).stat()
        if (before.st_size,before.st_mtime_ns,before.st_ctime_ns)!=(after.st_size,after.st_mtime_ns,after.st_ctime_ns):
            raise ValueError('Dataset changed while preparing automatic synteny: '+key)
    result=dict(genes=genes,sequences=sequences,membership=membership,inputs=inputs,
                contig_aliases=aliases_by_contig,contig_lengths=lengths,
                explicit_product_bindings=bindings,
                identity=digest(dict(inputs=inputs,parser=sha256(Path(__file__)),
                    annotation_parser=sha256(Path(__file__).with_name('early_synteny.py')),
                    alias_parser=sha256(Path(__file__).with_name('protein_loci.py')))),
                aliases=Counter(r['status']for r in aliases))
    return result,''

def window(genome,model):
    from .early_synteny import annotated_neighbor_window
    return annotated_neighbor_window(genome,model)


def verified_target_window(neighborhood, genome, model, evidence):
    """Close a short flank only with a pinned, independently verified terminal interval."""
    if (neighborhood["complete"] or neighborhood.get("unavailable_reason")
            or neighborhood.get("unresolved_neighbor_genes") or not evidence):
        return neighborhood
    contig = model["contig"]
    length = genome["contig_lengths"].get(contig)
    short = {int(side) for side, count in neighborhood["counts"].items() if count < 10}
    needed = {side: "left" if (side == -1) == (model["strand"] == "+") else "right"
              for side in short}
    accepted = {}
    for proof in evidence:
        side = proof["side"]
        if side not in needed.values() or (proof["genome_id"], proof["contig"]) != (model["genome_id"], contig):
            continue
        if proof["gff3_sha256"] != genome["inputs"].get("gff3"):
            raise ValueError("Verified terminal interval belongs to a different annotation")
        start, end = proof["start"], proof["end"]
        if length is None or not 0 <= start < end <= length:
            raise ValueError("Verified terminal interval requires matching assembly-report coordinates")
        if not (start == 0 if side == "left" else end == length):
            raise ValueError("Verified terminal interval must reach the stated chromosome end")
        reaches_model = end >= model["start"] if side == "left" else start <= model["end"]
        if reaches_model:
            accepted[side] = proof
    if needed and set(needed.values()) <= accepted.keys():
        return neighborhood | {"complete": True, "verified_target_ends": [accepted[s] for s in sorted(needed.values())]}
    return neighborhood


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


def preparation_fingerprint(frame):
    """Fixed rules, reference identities and code, never the target query batch."""
    return digest(dict(method='raw_local_one_to_one_v1', frame=frame.to_dict()['fingerprint'],
        parameters=PARAMETERS, neighbors=10, scope='conventional_protein20_v1',
        code={n:sha256(Path(__file__).with_name(n)) for n in (
            'synteny_prepare.py','synteny_inputs.py','experimental_synteny_soft.py',
            'protein_loci.py','early_synteny.py')}))


class LocalSPreparation:
    verified_target_ends = ()

    def __init__(self, frame, rows, cache, runner, threads=2, blastp=None, makeblastdb=None):
        self.frame=frame;self.rows={r['genome_id']:r for r in rows};self.cache=Path(cache)
        self.runner=runner;self.threads=threads;self.genomes={};self.engine=None
        self.blastp=blastp or shutil.which('blastp');self.makeblastdb=makeblastdb or shutil.which('makeblastdb')
        self.selfs={};self.audit=[]
        contract=frame.to_dict()['component_contract'];neighbors=contract.get('reference_neighborhood',{})
        if neighbors.get('neighbors_per_side',10)!=10 or neighbors.get('max_distance',0)!=0:
            raise ValueError('Raw S currently requires ten neighbors per side without a distance cap')
        if contract.get('scope','conventional_protein20_v1')!='conventional_protein20_v1':
            raise ValueError('Raw S scope differs from the frozen preparation')
        self.verified_target_ends = contract.get("verified_target_ends", [])
        if not isinstance(self.verified_target_ends, list):
            raise ValueError("Verified target ends must be a list")
        end_keys = set()
        for proof in self.verified_target_ends:
            key = proof["genome_id"], proof["contig"], proof["side"]
            if (key in end_keys or key[2] not in {"left", "right"}
                    or any(type(proof[k]) is not int for k in ("start", "end"))
                    or any(not isinstance(proof[k], str) or not re.fullmatch(r"[0-9a-f]{64}", proof[k])
                           for k in ("gff3_sha256", "interval_fasta_sha256"))):
                raise ValueError("Invalid or duplicate verified target end")
            end_keys.add(key)

    def genome(self,gid):
        if gid not in self.genomes:
            if gid not in self.rows:raise FileNotFoundError('Genome dataset not supplied: '+gid)
            g,reason=load_genome(self.rows[gid],self.cache,self.runner)
            if g is None:raise FileNotFoundError(reason+': '+gid)
            g=dict(g,genes={k:v for k,v in g['genes'].items() if v['biotype'] not in SEGMENTS})
            self.genomes[gid]=g
            if self.engine is not None:
                self.engine.genomes[gid]=g
                self.engine.bindings[gid]={'P'+hashlib.sha256(p.encode()).hexdigest()[:32]:p for p in g['sequences']}
        return self.genomes[gid]

    def checked_reference(self, ref):
        g=self.genome(ref['genome_id']);found=g['genes'].get(ref['gene_id'])
        if found is None or any(found[k]!=ref[k] for k in ['contig','start','end','strand']):
            raise ValueError('Frozen reference locus differs from supplied annotation: '+ref['reference_id'])
        meta=next(x for x in self.frame.to_dict()['genomes'] if x['genome_id']==ref['genome_id'])
        for name,h in meta['input_sha256'].items():
            actual=g['inputs'].get(name)
            if actual is None and self.rows[ref['genome_id']].get(name):actual=sha256(self.rows[ref['genome_id']][name])
            if actual!=h:raise ValueError('Frozen reference input changed: '+ref['genome_id']+'/'+name)
        return g

    def _engine(self):
        if not self.blastp or not self.makeblastdb:
            raise FileNotFoundError('BLAST+ blastp/makeblastdb are required to measure S')
        if self.engine is None:
            self.engine=Searches(self.genomes,self.cache,self.runner,self.threads,self.blastp,self.makeblastdb)
        return self.engine

    def _self(self,gid,neighbors):
        key=(gid,tuple(sorted(n['representative'] for n in neighbors.values())))
        if key not in self.selfs:self.selfs[key]=self._engine().self_search(gid,set(key[1]))
        return self.selfs[key]

    def directed(self, model, ref):
        rg=ref['genome_id'];tg=model['genome_id'];source=self.checked_reference(ref)
        target=self.genome(tg);rw=window(source,ref);tw=window(target,model)
        tw=verified_target_window(tw,target,model,self.verified_target_ends)
        row=dict(reference_id=ref['reference_id'],locus_fingerprint=ref['fingerprint'])
        if rw.get('unavailable_reason') or tw.get('unavailable_reason'):
            return dict(row,S=None,reason=rw.get('unavailable_reason') or tw['unavailable_reason'])
        if not rw['complete']:
            return dict(row,S=None,reason='reference_window_incomplete',reference_counts=rw['counts'])
        if not tw['neighbors']:
            return dict(row,S=None,reason='no_usable_target_neighbors',target_counts=tw['counts'])
        engine=self._engine();a,b=rw['neighbors'],tw['neighbors']
        forward=engine.search(rg,tg,{n['representative'] for n in a.values()})
        reverse=engine.search(tg,rg,{n['representative'] for n in b.values()})
        extra={h['subject'] for hits in forward.values() for h in hits if h['gene'] in b}-set(reverse)
        reverse.update(engine.search(tg,rg,extra))
        extra={h['subject'] for hits in reverse.values() for h in hits if h['gene'] in a}-set(forward)
        forward.update(engine.search(rg,tg,extra))
        f=traces(forward,set(b));r=traces(reverse,set(a));seeds=strict_pairs(a,b,f,r)
        prepared=prepare_window(a,b,f,r,self._self(rg,a),self._self(tg,b),seeds,complete=tw['complete'])
        result=directed_context_retention(prepared['lower'],prepared['upper'],prepared['reference_weights'])
        item=dict(row,S=result['S'],reason='',
            target_counts=tw['counts'],reference_weights=prepared['reference_weights'],selected_pairs=result)
        if tw.get("verified_target_ends"):
            item["verified_target_ends"] = tw["verified_target_ends"]
        self.audit.append(dict(model_id=model['model_id'],**item));return item

    def score(self, model):
        p=self.frame.to_dict();refs=[r for r in p['loci'] if r['group']==model['group'] and
            next(g['species'] for g in p['genomes'] if g['genome_id']==r['genome_id'])!=model['species']]
        evidence=[]
        for ref in refs:
            try:evidence.append(self.directed(model,ref))
            except FileNotFoundError as error:
                evidence.append(dict(reference_id=ref['reference_id'],locus_fingerprint=ref['fingerprint'],S=None,reason=str(error)))
        result=self.frame.score(model['genome_id'],evidence,target_species=model['species'],group=model['group'],
            frame_fingerprint=p['fingerprint'],component_contract=p['component_contract'],
            preparation_fingerprint=preparation_fingerprint(self.frame))
        return result,evidence
