"""Obtain and freeze an independent species comparison frame automatically.

OpenTree supplies topology. TimeTree supplies independently published ages.
No branch length is invented from the number of nodes; no gene tree is used.
Fetched trees are kept in the user's research cache, not bundled as tool data.
"""
from __future__ import annotations
import csv
import json
import math
from pathlib import Path
import re
from urllib.request import Request,urlopen
from uuid import uuid4
from .experimental_synteny import Node,parse_species_tree
from .phylogenetic_weights import gsc_weights
from .synteny_score import FRAME_SCHEMA,METHOD,digest,seal_frame

OT='https://api.opentreeoflife.org/v3/'
TT='https://api.timetree.org/'


class ResearchCache:
    def __init__(self,path,*,offline=False):
        self.path=Path(path);self.path.mkdir(parents=True,exist_ok=True);self.offline=offline;self.requests=[]
    def __call__(self,url,payload=None):
        key=dict(url=url,payload=payload);p=self.path/(digest(key)+'.json')
        if p.exists():
            record=json.loads(p.read_text())
            if record.get('request')!=key or record.get('body_sha256')!=digest(record['body']):
                raise ValueError('Research cache checksum mismatch: '+p.name)
        else:
            if self.offline:raise ValueError('Offline research cache missing: '+url)
            data=None if payload is None else json.dumps(payload).encode()
            request=Request(url,data=data,headers={'Content-Type':'application/json','User-Agent':'GeneContextFinder/species-frame-v1'})
            with urlopen(request,timeout=45)as response:
                if int(response.headers.get('Content-Length','0'))>32*1024*1024:raise ValueError('Species response too large')
                raw=response.read(32*1024*1024+1)
                if len(raw)>32*1024*1024:raise ValueError('Species response too large')
                body=json.loads(raw)
            record=dict(request=key,body=body,body_sha256=digest(body))
            temp=p.with_name(p.name+'.'+uuid4().hex+'.tmp');temp.write_text(json.dumps(record,ensure_ascii=False));temp.replace(p)
        self.requests.append(dict(request=key,body_sha256=record['body_sha256']))
        return record['body']


def encode_tree(node):
    return dict(label=node.label,length=node.length,children=[encode_tree(c)for c in sorted(node.children,key=lambda c:min(c.tips))])


def decode_tree(value):
    return Node(value['label'],tuple(decode_tree(c)for c in value['children']),value['length'])


def frame_from_tree(tree,taxa,provenance):
    ids=[str(t['id'])for t in taxa]
    if set(ids)!=set(tree.tips)or len(ids)!=len(set(ids)):raise ValueError('Species metadata and tree tips differ')
    weights=gsc_weights(tree)
    return seal_frame(dict(schema=FRAME_SCHEMA,method=METHOD,taxa=sorted(taxa,key=lambda t:t['id']),
                    tree=encode_tree(tree),species_weights=weights,provenance=provenance,
                    interpretation='GSC-weighted support in a pinned independent species frame; not gene-tree agreement'))


def read_taxa(path):
    path=Path(path)
    if path.suffix.lower()=='.json':
        value=json.loads(path.read_text());records=value if isinstance(value,list)else value['taxa']
    else:records=list(csv.DictReader(path.open(),delimiter='\t'))
    result=[];seen=set()
    for r in records:
        taxid=int(r['taxid'])if r.get('taxid')else None
        if taxid is not None and taxid<=0:raise ValueError('Positive NCBI TaxID required')
        name=r.get('name')or r.get('species')
        if not name:raise ValueError('Scientific species name required')
        # Multiple assemblies of one species do not become independent votes.
        key=('ncbi',taxid)if taxid else('name',name)
        if key in seen:continue
        seen.add(key);result.append(dict(id=r.get('id')or name,name=name,taxid=taxid))
    if len(result)<2:raise ValueError('At least two distinct species are required')
    return result


def automatic_frame(taxa,fetch):
    taxa=sorted(taxa,key=lambda t:t['id'])
    names=[t['name']for t in taxa]
    answer=fetch(OT+'tnrs/match_names',dict(names=names,do_approximate_matching=False,include_suppressed=False))
    by_name={}
    for row in answer['results']:
        matches=[m for m in row['matches']if not m.get('is_approximate_match')and not m['taxon'].get('is_suppressed')]
        if len(matches)!=1:raise ValueError('Species name is unresolved or ambiguous: '+str(row.get('id')))
        m=matches[0];taxon=m['taxon'];source=[int(x.split(':')[1])for x in taxon.get('tax_sources',[])if x.startswith('ncbi:')]
        # TNRS provides the original name as id by default. Match scientific
        # names only; never substring-match or substitute a close relative.
        query=m.get('search_string','').casefold()
        by_name[query]=(taxon['ott_id'],source)
    enriched=[];ott_to_id={};id_to_taxid={}
    for t in taxa:
        if t['name'].casefold()not in by_name:raise ValueError('No exact OpenTree species match: '+t['name'])
        ott,sources=by_name[t['name'].casefold()]
        taxid=t.get('taxid')
        if taxid is None:
            if len(sources)!=1:raise ValueError('No unique NCBI TaxID: '+t['name'])
            taxid=sources[0]
        elif sources and taxid not in sources:raise ValueError('Name/TaxID conflict: '+t['name'])
        if ott in ott_to_id:raise ValueError('Two species IDs map to the same OpenTree tip')
        row={**t,'taxid':taxid,'ott_id':ott};enriched.append(row);ott_to_id[ott]=t['id'];id_to_taxid[t['id']]=taxid
    response=fetch(OT+'tree_of_life/induced_subtree',dict(ott_ids=sorted(ott_to_id),label_format='id'))
    tree=parse_species_tree(response['newick'],rooted=True)
    def rename(n):
        if n.children:return Node(n.label,tuple(rename(c)for c in n.children),None)
        match=re.fullmatch(r'ott(\d+)',n.label)
        if not match or int(match[1])not in ott_to_id:raise ValueError('Unexpected OpenTree tip')
        return Node(ott_to_id[int(match[1])],(),None)
    tree=rename(tree);ages={};dating=[];versions=set()
    def named_age(n):
        match=re.fullmatch(r'ott(\d+)',n.label)
        if not match:return None
        info=fetch(OT+'taxonomy/taxon_info',dict(ott_id=int(match[1])))
        ncbi=[int(x.split(':')[1])for x in info.get('tax_sources',[])if x.startswith('ncbi:')]
        if len(ncbi)!=1:return None
        observed=[]
        # Require two independent API timelines to agree about the same named
        # clade; this is not an imputed species date or a guessed substitute.
        for taxid in sorted(id_to_taxid[s]for s in n.tips):
            try:timeline=fetch(TT+f'timeline/{taxid}/json')
            except (OSError,ValueError):continue
            for entry in timeline:
                if entry.get('ncbi_id')==ncbi[0]:
                    age=entry['branch'].get('adjusted_age')
                    if age is not None:
                        observed.append(float(age))
                        if entry.get('version'):versions.add(str(entry['version']))
            if len(observed)>=2:break
        if len(observed)<2 or not all(math.isclose(a,observed[0],rel_tol=1e-9,abs_tol=1e-9)for a in observed):return None
        return observed[0],dict(source='exact_named_clade_timelines',ott_id=int(match[1]),ncbi_id=ncbi[0],checked_timelines=len(observed))
    def date(n):
        if not n.children:return
        for child in n.children:date(child)
        taxids=sorted(id_to_taxid[s]for s in n.tips)
        # One representative per child preserves the split for a very large
        # clade; ordinary projects query all exact tips.
        if len(taxids)>100:taxids=sorted({min(id_to_taxid[s]for s in c.tips)for c in n.children})
        reply=fetch(TT+'mrca/id/'+'+'.join(map(str,taxids))+'/json')
        found=set(map(int,reply.get('found_ids',[])))
        represented=all(found&{id_to_taxid[s]for s in c.tips}for c in n.children)
        age=reply.get('adjusted_age');source=dict(source='mrca',requested_ids=taxids,found_ids=sorted(found))
        if age is None or not represented:
            fallback=named_age(n)
            if fallback is None:raise ValueError('No independent age for species split '+n.label+'; no score will be fabricated')
            age,source=fallback
        if not math.isfinite(float(age))or float(age)<0:raise ValueError('Invalid species divergence age')
        ages[n.label]=float(age);dating.append(dict(node=n.label,age=float(age),**source))
    date(tree)
    if len(versions)>1:raise ValueError('Mixed TimeTree versions; use a fresh request cache')
    def lengths(n,parent_age=None):
        age=ages[n.label]if n.children else 0.
        edge=None if parent_age is None else parent_age-age
        if edge is not None and edge < -1e-7:raise ValueError('OpenTree topology and ages conflict; no automatic smoothing')
        return Node(n.label,tuple(lengths(c,age)for c in n.children),None if edge is None else max(0.,edge))
    dated=lengths(tree)
    provenance=dict(topology='OpenTree',synth_id=response.get('synth_id','not_reported'),dating='TimeTree',
        dating_version=next(iter(versions),'not_reported'),units='million_years',node_age_evidence=dating,
        citation='Gerstein et al.1994; Kumar et al.2022 doi:10.1093/molbev/msac174',
        research_cache_only=True,requests=fetch.requests if hasattr(fetch,'requests')else [])
    return frame_from_tree(dated,enriched,provenance)


def run_frame(args):
    out=Path(args.out)
    if out.exists()and not args.refresh:raise ValueError('Frame exists; reuse it or explicitly --refresh to create a new version')
    taxa=read_taxa(args.taxa)
    if args.tree:
        if not args.tree_rooted:raise ValueError('Explicit --tree-rooted is required for a supplied independent species tree')
        tree=parse_species_tree(Path(args.tree).read_text(),rooted=True)
        frame=frame_from_tree(tree,taxa,dict(source=args.tree_source or 'user_supplied_independent_species_tree',units='relative_time',gene_tree_used=False))
    else:
        cache=args.cache or str(out.parent/'species_request_cache')
        frame=automatic_frame(taxa,ResearchCache(cache,offline=args.offline))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(frame,ensure_ascii=False,indent=2)+'\n')
    return dict(frame=str(out),fingerprint=frame['fingerprint'],species=len(frame['taxa']),method=METHOD)
