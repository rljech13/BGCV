"""Create a fresh real-format review via the public CLI, with synthetic evidence.

The first locus has no neighbor match; two other loci have a saved direct pair.
This checks generation and packaging, without asserting biological approval.
"""
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

from test_project import stage2, seal, hashes
from genecontext.sequence import read_fasta, write_fasta
from genecontext.stage2_report import write_report


def prepare(root):
    source, _ = stage2(root)
    data = json.loads((source/'evidence.json').read_text())
    coding = dict(read_fasta(source/'cds.fna'))
    proteins = dict(read_fasta(source/'proteins.faa'))
    windows = dict(read_fasta(source/'windows.fna'))
    isolated = deepcopy(data['regions'][0])
    isolated.update(region_id='isolated', locus_id='isolated', genome_id='Isolated_species')
    model = deepcopy(data['models'][0])
    model.update(model_id='isolated_target', region_id='isolated', genome_id='Isolated_species',
                 gene_group='isolated_target', original_gene='isolated_target')
    coding[model['model_id']] = coding[data['models'][0]['model_id']]
    proteins[model['model_id']] = proteins[data['models'][0]['model_id']]
    windows['isolated'] = windows[data['regions'][0]['region_id']]
    neighbors = []
    for i, target in enumerate(data['models']):
        neighbor = deepcopy(target)
        nt = coding[target['model_id']]
        start = 600 + 100*i
        neighbor.update(model_id='neighbor_'+str(i), gene_group='neighbor_'+str(i),
                        original_gene='neighbor_'+str(i), original_model='neighbor_'+str(i),
                        annotation_name='NEIGHBOR', overlaps_anchor=False,
                        start=start, end=start+len(nt), cds_blocks=[[start,start+len(nt),0]],
                        target_support=[])
        neighbors.append(neighbor)
        coding[neighbor['model_id']] = nt
        proteins[neighbor['model_id']] = proteins[target['model_id']]
        rid = target['region_id']
        windows[rid] = windows[rid][:start]+nt+windows[rid][start+len(nt):]
    a,b = neighbors
    data['neighbor_pairs'] = [dict(model_a=a['model_id'], model_b=b['model_id'],
        gene_a=a['gene_group'], gene_b=b['gene_group'], kind='neighbor_proposal',
        status='reciprocal_best', identity=1., coverage_query=1., coverage_subject=1., bitscore=100)]
    data['regions'].insert(0, isolated)
    data['models'] = [model]+data['models']+neighbors
    (source/'evidence.json').write_text(json.dumps(data))
    for name, records in [('cds.fna',coding),('proteins.faa',proteins),('windows.fna',windows)]:
        write_fasta(source/name, records.items())
    write_report(source,data)
    seal(source)
    before = hashes(source)
    output = root/'new-review'
    subprocess.run([sys.executable,'-m','bgcv','review','--results',str(source),
                    '--out',str(output),'--title','Synteny generation control'],
                   capture_output=True,text=True,check=True)
    assert hashes(source) == before
    pool = json.loads((output/'review_data.json').read_text())
    assert pool['source_review_id'] == data['review_id']
    assert pool['review_id'] != data['review_id']
    # Completed-study rebuilding shares the cluster renderer, but keeps its
    # own adapted page. Exercise that route too, including its asset inventory.
    from genecontext.legacy_review import read_payload, render
    payload = read_payload(source/'report.html')
    migration = dict(source_review_id=pool['source_review_id'],
        alignment_review_id=pool['review_id'], original_review_id='previous_review',
        original_set_id='previous_set', baseline=dict(schema='stage2_draft_v1',
        review_id=pool['source_review_id'],regions={},models={},pairs={}),
        members=[],buckets=[],analyses={},default_final=dict(choices={}))
    legacy = root/'legacy-review'
    legacy.mkdir()
    (legacy/'report.html').write_text(render(payload,pool,migration,'Rebuild control'))
    return output/'report.html'


if __name__ == '__main__':
    root = Path(sys.argv[1]).resolve()
    root.mkdir(exist_ok=True,parents=True)
    print(prepare(root))
