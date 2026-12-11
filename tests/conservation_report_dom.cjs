/* A display-only score fixture checks the actual report template and tree messages. */
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{JSDOM,VirtualConsole}=require('jsdom');
const template=fs.readFileSync(path.join(__dirname,'../genecontext/stage4_report.txt'),'utf8');
const {execFileSync}=require('node:child_process');
const heatmapJS=fs.readFileSync(path.join(__dirname,'../genecontext/score_heatmap.js'),'utf8');
function reportFixture(data){
 const html=execFileSync('python3',['-c',`import json,sys
from genecontext.report_views import dossier_heatmap
from genecontext.score_heatmap import render
print(render(dossier_heatmap(json.load(sys.stdin)['rows']),element_id='dossier-heatmap'))`],{cwd:path.join(__dirname,'..'),input:JSON.stringify(data),encoding:'utf8'});
 return template.replace('<!-- SCORE_HEATMAP_HTML -->',html).replace('/* SCORE_HEATMAP_VIEW */',heatmapJS).replace('__DATA__',JSON.stringify(data));
}
function model(id,label,partial){
 const component=p=>({measurements:{identity:.8,coverage_model:.5,coverage_reference:1,residues_in_shared_columns:4,model_residues:4,shared_columns:4,peers:['b','c'],tm_model:1,tm_reference:1},points:p,reason:p==null?'Structure not available':'',status:p==null?'unavailable':'assessed'});
 return {model_id:id,group:'generic',gene:'Arbitrary gene',species:label,genome_id:label,classification:'primary_target',original_model:id,source:'software fixture',contig:'chr',start:0,end:12,strand:'+',protein_aa:4,protein_sha256:'a'.repeat(64),protein_file:'protein.faa',cds_file:'cds.fna',identity_assessment:'Reviewed candidate',model_assessment:'Coding consistent',model_notes:'software fixture',decision_origin:'reviewed',synteny_status:'reviewed',facts:[],limitations:[],tree_score:999,tree_reviewed:false,
  score_profile:{label:partial?'35.0*':'100.0',earned:partial?35:100,assessed_max:partial?50:100,status:partial?'partial':'complete',reference:{id:'fixed'},components:{blast:component(partial?10:25),alignment:component(25),synteny:{...component(partial?null:25),lower:partial?5:25,upper:partial?10:25},structure:component(partial?null:25)}}};
}
const errors=[],vc=new VirtualConsole();vc.on('jsdomError',e=>errors.push(e.message));
const partial=model('a','Species one',true),complete=model('b','Species two',false);
partial.synteny_score={S:null,status:'disabled',reason:'Automatic synteny explicitly disabled'};
complete.score_profile.components.structure.measurements.source='reference_sequence_identity';
const data={rows:[partial,complete],trees:[{group:'generic',gene:'Arbitrary gene',status:'not_computed',reason:'No inference in UI fixture',leaves:[]}],counts:{},preview:false};
const dom=new JSDOM(reportFixture(data),{runScripts:'dangerously',pretendToBeVisual:true,url:'http://127.0.0.1/report.html',virtualConsole:vc});
const doc=dom.window.document;
assert.equal(doc.querySelectorAll('#scoreHeatmap td a').length,2);
assert.deepEqual([...doc.querySelectorAll('#scoreHeatmap [data-heatmap-value]')].map(e=>e.textContent),['35.0','100.0']);
assert(doc.querySelector('#scoreHeatmap').textContent.includes('Fixed scale 0–100'));
assert(doc.querySelector('#primary tbody tr').textContent.includes('Assessed maximum 50'));
assert(doc.querySelector('#primary tbody tr').textContent.includes('Structure not available'));
assert(!doc.querySelector('main').textContent.includes('999'));
assert(!doc.querySelector('main').textContent.includes('T/15'));
assert(doc.title.startsWith('BGCV · Stage 3'));
assert.equal(doc.querySelector('meta[name="application-name"]').content, 'BGCV');
assert.equal(doc.querySelectorAll('#primary th').length,8);
assert.equal(doc.querySelector('#primary tbody tr').cells.length,8);
assert.equal(doc.querySelector('[data-column="tree-review"]').textContent,'Tree not computed');
assert.equal(doc.querySelector('.basis > details').open,false);
assert.match(doc.querySelector('.basis > details').textContent,/Automatic synteny explicitly disabled/);
assert.match(doc.querySelector('#primary tbody tr:last-child').cells[6].textContent,/D from sequence identity/);
assert(doc.querySelector('a[href="conservation_scores.tsv"]'));
assert.deepEqual(errors,[]);dom.window.close();
console.log(JSON.stringify({status:'passed',score_cells:true,fixed_scale:true,assessed_max:true,no_tree_points:true,three_stage_labels:true}));

const standardized = model('a', 'Species one', true);
standardized.score_profile.standard = 'Study scoring standard';
standardized.score_profile.version = '2';
standardized.score_structure_source = 'reference_sequence_identity';
standardized.score_profile.components.alignment = {points:18.5};
const standardizedData = {...data, rows:[standardized], conservation:{standard_fingerprint:'example'}};
const standardizedDom = new JSDOM(reportFixture(standardizedData),
    {runScripts:'dangerously', pretendToBeVisual:true, url:'http://127.0.0.1/report.html', virtualConsole:vc});
const standardizedDocument = standardizedDom.window.document;
assert(standardizedDocument.querySelector('#score-method').textContent.includes('original query genomes'));
assert(standardizedDocument.querySelector('#primary tbody tr').textContent.includes('18.50'));
assert(standardizedDocument.querySelector('#primary tbody tr').textContent.includes('Study scoring standard 2'));
assert.match(standardizedDocument.querySelector('#primary tbody tr').cells[6].textContent,/D from sequence identity/);
assert.deepEqual(errors,[]);
standardizedDom.window.close();
