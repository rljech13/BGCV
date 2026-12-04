"""BGCV at the end of reviewed manual STOP 1–3; no new model selection.

The project scoring standard fixes the reference inputs and species weights.
STOP 4 consumes exact reviewed sequences/columns and reports one index and four
contributions. Unavailable components are recorded separately.
"""
from __future__ import annotations

import copy,csv,hashlib,json,math,re,shutil
from pathlib import Path

from .point_scoring import (METHOD, REFERENCE_IDENTITY_NOTE, REFERENCE_IDENTITY_SOURCE, direct_score,
    measurement, observed_alignment_value)
from .conservation_score import (alignment_architecture,
    build_alignment_profile,directed_context_retention,fingerprint,interval)
from .synteny_frame import SyntenyReferenceFrame, scalar_s
from .sequence import write_fasta,write_tsv,sha256

SCHEMA = 'bgcv_manual_scoring_standard_v3'
LEGACY_SCHEMAS = {'bgcv_manual_scoring_standard_v1', 'bgcv_manual_scoring_standard_v2'}


def make_standard(*, name, version, frame, reference_by_group, reference_sequences,
                  species_weights, preparation_fingerprint, reference_structure_sha256=None):
    """Bind the reference inputs once, independently of the scored models."""
    p=dict(schema=SCHEMA,name=name,version=version,frame=frame.to_dict(),
        reference_by_group=reference_by_group,reference_sequences=reference_sequences,
        species_weights=species_weights,preparation_fingerprint=preparation_fingerprint,
        reference_structure_sha256=reference_structure_sha256 or {})
    p['fingerprint']=fingerprint(p)
    return read_standard(p)


def read_standard(value):
    p=copy.deepcopy(value)
    if p.get('schema') not in LEGACY_SCHEMAS | {SCHEMA} or p.get('fingerprint')!=fingerprint({k:v for k,v in p.items() if k!='fingerprint'}):
        raise ValueError('Changed or unsupported manual BGCV standard')
    if not isinstance(p.get('name'),str) or not p['name'] or not isinstance(p.get('version'),str) or not p['version']:
        raise ValueError('Named and versioned manual scoring standard required')
    frame=SyntenyReferenceFrame(p['frame'])
    if not p.get('reference_by_group') or set(p['reference_by_group'])-set(p['frame']['groups']):
        raise ValueError('Scoring groups differ from S reference catalogue')
    for rid in p['reference_by_group'].values():
        seq=p['reference_sequences'].get(rid,'')
        if not re.fullmatch('[A-Z]+',seq):raise ValueError('Exact reference protein required: '+rid)
    weights=p['species_weights']
    from .conservation_score import validate_weights
    validate_weights(weights)
    if not re.fullmatch('[0-9a-f]{64}',p.get('preparation_fingerprint','')):
        raise ValueError('Pinned local-S preparation identity required')
    return p


def create_standard(args):
    frame = SyntenyReferenceFrame(json.loads(Path(args.frame).read_text()))
    inputs = json.loads(Path(args.inputs).read_text())
    from .synteny_prepare import preparation_fingerprint
    expected = preparation_fingerprint(frame)
    if inputs.pop('preparation_fingerprint', None) != expected:
        raise ValueError('Scoring configuration must match the current frame and local-S preparation')
    # Accept previous input files while ignoring their retired fitting parameters.
    inputs.pop('records', None)
    inputs.pop('bandwidths', None)
    standard = make_standard(frame=frame, preparation_fingerprint=expected, **inputs)
    with Path(args.out).open('x') as handle:
        json.dump(standard, handle, indent=2)
        handle.write('\n')
    return 0


def load_context(args, embedded=None):
    """One project resource, optionally carried through the manual handoff."""
    context=copy.deepcopy(embedded or {})
    file=getattr(args,'scoring_standard',None)
    if file:
        standard = read_standard(json.loads(Path(file).read_text()))
        if context.get('standard') and read_standard(context['standard'])['fingerprint'] != standard['fingerprint']:
            raise ValueError('Explicit scoring standard conflicts with the reviewed handoff')
        context['standard'] = standard
    elif context.get('standard'):
        context['standard']=read_standard(context['standard'])
    evidence_file = getattr(args, 'scoring_evidence', None)
    if evidence_file:
        evidence = json.loads(Path(evidence_file).read_text())
        if context.get('measurements') and context['measurements'] != evidence:
            raise ValueError('Explicit scoring evidence conflicts with the reviewed handoff')
        context['measurements'] = evidence
    if 'measurements' in context:
        evidence = context['measurements']
        if (not context.get('standard') or not isinstance(evidence, dict)
                or evidence.get('schema') != 'bgcv_scoring_evidence_v1'
                or evidence.get('standard_fingerprint') != context['standard']['fingerprint']
                or not isinstance(evidence.get('models'), dict)):
            raise ValueError('Saved scoring evidence requires its matching frozen standard')
    if getattr(args,'scoring_genomes',None):
        path=Path(args.scoring_genomes).resolve()
        digest = sha256(path)
        if context.get('datasets') and digest != context['datasets']['sha256']:
            raise ValueError('Explicit scoring datasets conflict with the reviewed handoff')
        context['datasets'] = dict(path=str(path), sha256=digest)
    elif context.get('datasets') and args is not None:
        row=context['datasets'];path=Path(row['path'])
        if path.is_file():
            if sha256(path)!=row['sha256']:raise ValueError('Project S dataset manifest changed')
            args.scoring_genomes=str(path)
    return context


def active_context(args, embedded=None):
    context = load_context(args, embedded)
    if context.get('standard') and getattr(args, 'score_references', None):
        raise ValueError('--score-references conflicts with the reference proteins in --scoring-standard')
    return context if context.get('standard') else None


def measure_b(root, mid, protein, reference, runner, threads):
    engine=shutil.which('blastp')
    if not engine:return None,dict(reason='blastp_unavailable')
    folder=Path(root)/'conservation'/'blast'/fingerprint([protein,reference])[:24];folder.mkdir(parents=True,exist_ok=True)
    write_fasta(folder/'model.faa',[('model',protein)]);write_fasta(folder/'reference.faa',[('reference',reference)])
    raw=folder/'hits.tsv'
    runner.run([engine,'-query',folder/'model.faa','-subject',folder/'reference.faa','-evalue','1e-6',
        '-max_hsps','1','-seg','yes','-comp_based_stats','2','-num_threads',str(threads),
        '-outfmt','6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'],raw)
    hits=[]
    for line in raw.read_text().splitlines():
        f=line.split('\t')
        if len(f)!=12:raise ValueError('Malformed saved protein comparison')
        if int(f[10])!=len(protein) or int(f[11])!=len(reference):raise ValueError('BLAST protein lengths differ from reviewed sequences')
        if not all(1<=int(f[i])<=n for i,n in [(4,len(protein)),(5,len(protein)),(6,len(reference)),(7,len(reference))]):
            raise ValueError('BLAST interval exceeds a reviewed protein')
        coverage=min((abs(int(f[5])-int(f[4]))+1)/len(protein),(abs(int(f[7])-int(f[6]))+1)/len(reference))
        hit=(float(f[9]),float(f[8]),float(f[2])/100,coverage)
        if not all(math.isfinite(v) for v in hit) or hit[0]<=0 or hit[1]<0 or not 0<=hit[2]<=1:
            raise ValueError('Invalid saved protein-comparison metrics')
        hits.append(hit)
    if not hits:return None,dict(reason='no_reported_pairwise_HSP',raw_file=str(raw.relative_to(root)))
    bits,evalue,identity,coverage=sorted(hits,key=lambda h:(-h[0],h[1]))[0]
    value=identity*coverage;interval(value)
    return value,dict(identity=identity,min_coverage=coverage,bitscore=bits,evalue=evalue,
        raw_file=str(raw.relative_to(root)),raw_sha256=sha256(raw),engine_sha256=sha256(engine))


def alignment_scores(rows,alignments,sequences,reference_species,weights):
    result={};profiles={}
    for group,aln in alignments.items():
        own=[r for r in rows if r['group']==group]
        peers={}
        for r in own:
            if r['classification']!='primary_target':continue
            sp=r['species'];mid=r['model_id']
            if sp in peers:raise ValueError('Several primary models in one species/group')
            if mid not in aln or aln[mid].replace('-','')!=sequences[mid]:raise ValueError('Reviewed alignment no longer matches model '+mid)
            if sp in weights:peers[sp]=aln[mid]
        # Keep the established A definition: one reviewed primary per species.
        # Query proteins and extra copies do not fill absent species implicitly.
        for r in own:
            mid,sp=r['model_id'],r['species']
            if mid not in aln or aln[mid].replace('-','')!=sequences[mid]:raise ValueError('Reviewed alignment differs from exact model '+mid)
            if sp not in weights:
                result[mid]=(None,dict(reason='species_outside_fixed_alignment_frame'));continue
            if not any(s!=sp for s in peers):
                result[mid]=(None,dict(reason='independent_alignment_profile_unavailable'));continue
            profile=build_alignment_profile(peers,weights,exclude_species=sp)
            measured = alignment_architecture(aln[mid], profile)
            missing = measured['missing_reference_mass']
            a = observed_alignment_value(measured['query_residues'], measured['supported_query_mass'][0],
                                         measured['reference_only_mass'][0], missing)
            result[mid] = a, dict(A=a, observed_species=profile['observed_species'],
                                  missing_reference_mass=missing, profile_fingerprint=profile['fingerprint'])
            profiles[profile['fingerprint']] = dict(
                observed_species=profile['observed_species'], missing_reference_mass=missing,
                occupancy=[min(1., v / (1 - missing)) for v in profile['occupancy_lower']])
    return result,profiles


def structure_d(root,payload,mid,rid,protein,reference,standard):
    structs=payload.get('structures',{});target=structs.get(mid)
    if not target or target.get('protein_sha256')!=hashlib.sha256(protein.encode()).hexdigest():
        return None,dict(reason='exact_model_structure_unavailable')
    refhash=hashlib.sha256(reference.encode()).hexdigest()
    refs={k:v for k,v in structs.items() if v.get('protein_sha256')==refhash}
    expected=standard.get('reference_structure_sha256',{}).get(rid)
    if expected:
        refs={k:v for k,v in refs.items() if expected in {v.get('input_file_sha256'),v.get('file_sha256'),v.get('full_file_sha256')}}
    for pair in payload.get('structure_comparisons',[]):
        if pair['status']!='computed' or pair.get('scope')!='full_chain':continue
        a,b=pair['sequence_a'],pair['sequence_b']
        if not ((a==mid and b in refs) or (b==mid and a in refs)):continue
        n=pair['aligned_residues']
        if not 0<n<=min(len(protein),len(reference)):raise ValueError('Structural alignment length differs')
        ca=n/(len(protein) if a==mid else len(reference));cb=n/(len(reference) if a==mid else len(protein))
        if not math.isclose(ca,pair['coverage_full_a'],abs_tol=1e-10) or not math.isclose(cb,pair['coverage_full_b'],abs_tol=1e-10):
            raise ValueError('Structural coverage differs from exact full protein lengths')
        value=min(pair['tm_score_a'],pair['tm_score_b'])*min(ca,cb);interval(value)
        return value,dict(source='usalign',reference_id=b if a==mid else a,scope='full_chain',raw_file=pair['output_file'],
            tm_a=pair['tm_score_a'],tm_b=pair['tm_score_b'],coverage_a=ca,coverage_b=cb)
    return None,dict(reason='independent_full_chain_structural_comparison_unavailable')


def prepared_s(model, context, frame, prep):
    record=context.get('synteny',{}).get(model['model_id'])
    if record is None:return None
    identity={k:model[k] for k in ('genome_id','contig','start','end','strand','protein_sha256')}
    if record.get('model_identity')!=identity:raise ValueError('Saved S belongs to another model/sequence')
    if record.get('preparation_fingerprint')!=prep:raise ValueError('Saved S preparation differs from standard')
    evidence=[]
    for row in record['directed_evidence']:
        row=copy.deepcopy(row)
        if 'prepared' in row:
            q=row.pop('prepared');row['S']=directed_context_retention(q['lower'],q['upper'],q['reference_weights'])['S']
        evidence.append(row)
    p=frame.to_dict()
    return frame.score(model['genome_id'],evidence,target_species=model['species'],group=model['group'],
        frame_fingerprint=record['reference_frame_fingerprint'],component_contract=p['component_contract'],preparation_fingerprint=prep)


def imported_measurements(models, context):
    """Reuse measured inputs for this handoff without starting BLAST or structure comparisons."""
    evidence = context['measurements']['models']
    verified = {}
    for model in models:
        mid = model['model_id']
        record = evidence.get(mid)
        if record is None:
            raise ValueError('Saved scoring evidence missing for ' + mid)
        identity = {k: model[k] for k in (
            'group', 'genome_id', 'contig', 'start', 'end', 'strand', 'protein_sha256')}
        if record.get('model_identity') != identity:
            raise ValueError('Saved scoring evidence belongs to another model: ' + mid)
        scores = record.get('components')
        if not isinstance(scores, dict) or set(scores) != {'B', 'A', 'D'}:
            raise ValueError('Saved scoring evidence must include B, A and D for ' + mid)
        reasons = record.get('reasons', {})
        values = {}
        for axis, value in scores.items():
            if isinstance(value, list):
                prior = interval(value)
                if axis == 'A' and prior.lower != prior.upper:
                    continue
                if prior.lower != prior.upper:
                    raise ValueError('Saved measurement is not a scalar: ' + mid + '/' + axis)
                value = prior.lower
            measurement(value)
            reason = reasons.get(axis, '')
            if value is None and not reason:
                raise ValueError('Missing saved measurement needs a reason: ' + mid + '/' + axis)
            values[axis] = (value, dict(source='saved_measurement', reason=reason))
        synteny = record.get('synteny')
        if synteny is None:
            raise ValueError('Saved directed S evidence missing for ' + mid)
        verified[mid] = (values, synteny)
    return verified


def attach(root,payload,*,sequences,alignments,reference_species=None,context,args,runner):
    """Called by STOP 4 only after the existing manual-decision gate succeeds."""
    root=Path(root);rows=payload['rows'];standard=context.get('standard')
    if payload.get('preview'):
        payload['conservation']=dict(status='awaiting_manual_review',reason='Final model choices have not been reviewed')
        return
    if not standard:
        payload['conservation']=dict(status='standard_not_configured',reason='A frozen project scoring standard is required')
        return
    standard=read_standard(standard);frame=SyntenyReferenceFrame(standard['frame'])
    prep=standard['preparation_fingerprint']
    for group,rid in standard['reference_by_group'].items():
        if group in {r['group'] for r in rows}:
            if rid in sequences and sequences[rid]!=standard['reference_sequences'][rid]:
                raise ValueError('Manual query reference differs from project scoring standard: '+rid)
    imported = imported_measurements(rows, context) if 'measurements' in context else None
    aa, profiles = {}, {}
    if imported is None or any('A' not in values for values, _ in imported.values()):
        aa, profiles = alignment_scores(rows, alignments, sequences, reference_species, standard['species_weights'])
    if imported is not None:
        context = dict(context, synteny={mid: item[1] for mid, item in imported.items()})
    rawprep=None;manifest=getattr(args,'scoring_genomes',None) or getattr(args,'genomes',None)
    synteny_enabled = getattr(args, 'synteny_mode', None) != 'none'
    if imported is not None and not synteny_enabled:
        raise ValueError('Saved scoring evidence cannot be used with --synteny-mode none')
    if imported is not None or not synteny_enabled:
        manifest = None
    if manifest:
        from .early_synteny import datasets
        from .synteny_prepare import LocalSPreparation,preparation_fingerprint
        if preparation_fingerprint(frame)!=prep:
            if not context.get('synteny'):
                raise ValueError('Raw S implementation differs from the fixed preparation')
            manifest=None
    if manifest:
        datasets_rows=datasets(manifest)
        for g in datasets_rows:
            if g.get('assembly_report'):g['assembly_report']=str((Path(manifest).resolve().parent/g['assembly_report']).resolve())
        cache=(getattr(args,'scoring_cache',None) or getattr(args,'synteny_cache',None)
               or root.parent/'_genecontext_cache'/'conservation')
        rawprep=LocalSPreparation(frame,datasets_rows,cache,runner,args.threads)
    results=[]
    for model in rows:
        mid=model['model_id'];group=model['group']
        if group not in standard['reference_by_group']:raise ValueError('No standard for reviewed gene group '+group)
        rid=standard['reference_by_group'][group];reference=standard['reference_sequences'][rid]
        if imported is None:
            b,bb=measure_b(root,mid,sequences[mid],reference,runner,args.threads)
            a,ab=aa.get(mid,(None,dict(reason='reviewed_alignment_unavailable')))
        else:
            saved, _ = imported[mid]
            (b, bb) = saved['B']
            (a, ab) = saved.get('A', aa.get(mid, (None, dict(reason='reviewed_alignment_unavailable'))))
        if sequences[mid] == reference:
            d, db = 1., dict(source=REFERENCE_IDENTITY_SOURCE, reference_id=rid, reason=REFERENCE_IDENTITY_NOTE)
        elif imported is not None:
            d, db = saved['D']
        else:
            d, db = structure_d(root, payload, mid, rid, sequences[mid], reference, standard)
        s=prepared_s(model,context,frame,prep) if synteny_enabled else None
        if s is None and rawprep is not None:s,_=rawprep.score(model)
        if s is None:
            p=frame.to_dict();s=frame.score(model['genome_id'],[],target_species=model['species'],group=group,
                frame_fingerprint=p['fingerprint'],component_contract=p['component_contract'],preparation_fingerprint=prep)
            if not synteny_enabled:
                s['reason'] = 'synteny_disabled'
        s = scalar_s(s)
        measurements = dict(B=b, A=a, S=s['S'], D=d)
        score = direct_score(measurements)
        score['synteny_reference'] = {k: s[k] for k in (
            'reference_mode', 'reference_name', 'reference_version', 'reference_frame_fingerprint')}
        result=dict(model_id=mid,protein_sha256=model['protein_sha256'],standard_name=standard['name'],
            standard_version=standard['version'],standard_fingerprint=standard['fingerprint'],
            measurements=measurements,evidence=dict(B=bb,A=ab,S=s,D=db),**score)
        model['conservation']=result;results.append(result)
    folder=root/'conservation';folder.mkdir(exist_ok=True)
    (folder/'scores.json').write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
    (folder/'alignment_profiles.json').write_text(json.dumps(profiles,ensure_ascii=False,indent=2)+'\n')
    if imported is not None:
        (folder/'imported_measurements.json').write_text(json.dumps(context['measurements'], ensure_ascii=False, indent=2)+'\n')
    (folder/'standard.json').write_text(json.dumps(standard,ensure_ascii=False,indent=2)+'\n')
    flat=[]
    for r in results:
        item = dict(model_id=r['model_id'], BGCV_score=r['index_100'], BGCV_assessable_max=r['assessed_max'],
                    BGCV_status=r['status'], D_source=r['evidence']['D'].get('source'))
        for axis in 'BASD':
            item[axis + '_points'] = r['contributions_25'][axis]
        item.update(BGCV_standard=standard['name'],BGCV_version=standard['version'],BGCV_reference_frame=frame.to_dict()['fingerprint']);flat.append(item)
    write_tsv(folder/'scores.tsv',flat,list(flat[0]) if flat else ['model_id','BGCV_score','BGCV_assessable_max','BGCV_status'])
    index={r['model_id']:r for r in flat}
    for name in ('final_table.tsv','special_cases.tsv'):
        path=root/name
        if not path.exists():continue
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            deprecated = {'BGCV_lower', 'BGCV_upper', *(a + suffix for a in 'BASD' for suffix in ('_lower', '_upper'))}
            columns = [k for k in (reader.fieldnames or []) if k not in deprecated]
            table = [{k: r[k] for k in columns} for r in reader]
        added=[k for k in (list(flat[0]) if flat else []) if k!='model_id']
        for row in table:row.update({k:v for k,v in index.get(row['model_id'],{}).items() if k!='model_id'})
        write_tsv(path,table,columns+[k for k in added if k not in columns])
    if rawprep is not None:
        (folder/'synteny_pairs.json').write_text(json.dumps(rawprep.audit,ensure_ascii=False,indent=2)+'\n')
        artifacts=rawprep.engine.artifacts if rawprep.engine is not None else {}
        (folder/'synteny_provenance.json').write_text(json.dumps(dict(preparation_fingerprint=prep,
            datasets={gid:g['inputs'] for gid,g in rawprep.genomes.items()},search_artifacts=artifacts),
            ensure_ascii=False,indent=2)+'\n')
    payload['conservation']=dict(status='computed',standard_name=standard['name'],standard_version=standard['version'],
        standard_fingerprint=standard['fingerprint'],models=len(results),scores='conservation/scores.json',table='conservation/scores.tsv',
        method=METHOD, reference_frame=frame.to_dict()['fingerprint'],
        evidence_fingerprint=fingerprint(context['measurements']) if imported is not None else None)


def attach_report(root, rows, alignments, sequences, structures, comparisons, context, args, runner, *, preview=False):
    """Publish the direct score through the report's shared export contract."""
    payload = dict(rows=rows, structures=structures, structure_comparisons=comparisons, preview=preview)
    attach(root, payload, sequences=sequences, alignments=alignments, context=context, args=args, runner=runner)
    standard = context['standard']
    profiles = {}
    for row in rows:
        result = row.get('conservation', {})
        earned = result.get('index_100')
        assessed = result.get('assessed_max', 0)
        axes = result.get('contributions_25') or {}
        status = result.get('status', payload['conservation']['status'])
        label = 'NA' if earned is None else f'{earned:.2f}' + ('*' if assessed < 100 else '')
        names = dict(zip('BASD', ('blast', 'alignment', 'synteny', 'structure'), strict=True))
        components = {
            name: dict(points=axes.get(axis),
                       reason=result.get('evidence', {}).get(axis, {}).get('reason', ''))
            for axis, name in names.items()
        }
        profile = dict(method=METHOD, label=label, earned=earned, assessed_max=assessed, status=status,
                       components=components, standard=standard['name'], version=standard['version'],
                       reason=result.get('reason', ''), tree_included=False)
        row.update(score_profile=profile, score_status=status, score_earned_100=earned,
                   score_structure_source=result.get('evidence', {}).get('D', {}).get('source'),
                   score_assessed_max=assessed, score_label=label, scoring_method=METHOD,
                   score_standard_fingerprint=standard['fingerprint'], tree_score=None, tree_score_included=False,
                   BGCV_score=earned, BGCV_assessable_max=assessed, BGCV_status=status,
                   BGCV_standard=standard['name'], BGCV_version=standard['version'],
                   BGCV_reference_frame=standard['frame']['fingerprint'])
        for name, contribution in components.items():
            row[f'score_{name}_25'] = contribution['points']
        profiles[row['model_id']] = profile
    source_code = {name: sha256(Path(__file__).with_name(name)) for name in (
        'manual_conservation.py', 'conservation_score.py', 'point_scoring.py', 'synteny_frame.py', 'synteny_prepare.py',
        'synteny_inputs.py', 'experimental_synteny_soft.py', 'early_synteny.py', 'protein_loci.py')}
    data = dict(payload['conservation'], method=METHOD, source_code_sha256=source_code,
                reference_file_sha256=None, standard_fingerprint=standard['fingerprint'])
    (root/'conservation_scores.json').write_text(json.dumps(dict(data, models=profiles), indent=2)+'\n')
    table = [dict(model_id=row['model_id'], **{k: v for k, v in row.items() if k.startswith('score_')
                  and not isinstance(v, dict)}) for row in rows]
    write_tsv(root/'conservation_scores.tsv', table, list(table[0]) if table else ['model_id'])
    return dict(data, file='conservation_scores.json', table='conservation_scores.tsv')
