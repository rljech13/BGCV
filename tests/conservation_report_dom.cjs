/* A display-only score fixture checks the actual report template and tree messages. */
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{JSDOM,VirtualConsole}=require('jsdom');
const template=fs.readFileSync(path.join(__dirname,'../genecontext/stage4_report.txt'),'utf8');
function model(id,label,partial){
 const component=p=>({measurements:{identity:.8,coverage_model:.5,coverage_reference:1,residues_in_shared_columns:4,model_residues:4,shared_columns:4,peers:['b','c'],tm_model:1,tm_reference:1},points:p,reason:p==null?'Structure not available':'',status:p==null?'unavailable':'assessed'});
 return {model_id:id,group:'generic',gene:'Arbitrary gene',species:label,genome_id:label,classification:'primary_target',original_model:id,source:'software fixture',contig:'chr',start:0,end:12,strand:'+',protein_aa:4,protein_sha256:'a'.repeat(64),protein_file:'protein.faa',cds_file:'cds.fna',identity_assessment:'Reviewed candidate',model_assessment:'Coding consistent',model_notes:'software fixture',decision_origin:'reviewed',synteny_status:'reviewed',facts:[],limitations:[],tree_score:999,tree_reviewed:false,
  score_profile:{label:partial?'40.0*':'100.0',lower:partial?40:100,upper:partial?70:100,earned:partial?40:100,status:partial?'partial':'complete',reference:{id:'fixed'},components:{blast:component(partial?10:25),alignment:component(25),synteny:{...component(partial?null:25),lower:partial?5:25,upper:partial?10:25},structure:component(partial?null:25)}}};
}
const errors=[],vc=new VirtualConsole();vc.on('jsdomError',e=>errors.push(e.message));
const data={rows:[model('a','Species one',true),model('b','Species two',false)],trees:[{group:'generic',gene:'Arbitrary gene',status:'not_computed',reason:'No inference in UI fixture',leaves:[]}],counts:{},preview:false};
const dom=new JSDOM(template.replace('__DATA__',JSON.stringify(data)),{runScripts:'dangerously',pretendToBeVisual:true,url:'http://127.0.0.1/report.html',virtualConsole:vc});
const doc=dom.window.document;
assert.equal(doc.querySelectorAll('#scoreHeatmap td a').length,2);
assert.deepEqual([...doc.querySelectorAll('#scoreHeatmap td a')].map(e=>e.textContent),['40.0*','100.0']);
assert(doc.querySelector('#scoreHeatmap').textContent.includes('fixed 0–100'));
assert(doc.querySelector('#primary tbody tr').textContent.includes('Bounds 40.0–70.0'));
assert(doc.querySelector('#primary tbody tr').textContent.includes('Structure not available'));
assert(!doc.querySelector('main').textContent.includes('999'));
assert(!doc.querySelector('main').textContent.includes('T/15'));
assert(doc.title.startsWith('BGCV · Stage 3'));
assert.equal(doc.querySelector('meta[name="application-name"]').content, 'Batch Gene Conservation Visualizer');
assert.equal(doc.querySelectorAll('#primary th').length,8);
assert.equal(doc.querySelector('#primary tbody tr').cells.length,8);
assert.equal(doc.querySelector('[data-column="tree-review"]').textContent,'Not reviewedQualitative evidence; no conservation points');
assert(doc.querySelector('a[href="conservation_scores.tsv"]'));
assert.deepEqual(errors,[]);dom.window.close();
console.log(JSON.stringify({status:'passed',score_cells:true,fixed_scale:true,missing_bounds:true,no_tree_points:true,three_stage_labels:true}));

const calibrated = model('a', 'Species one', true);
calibrated.score_profile.standard = 'Study scoring standard';
calibrated.score_profile.version = '2';
calibrated.score_profile.components.alignment = {points:null,lower:18,upper:21};
const calibratedData = {...data, rows:[calibrated], conservation:{standard_fingerprint:'example'}};
const calibratedDom = new JSDOM(template.replace('__DATA__', JSON.stringify(calibratedData)),
    {runScripts:'dangerously', pretendToBeVisual:true, url:'http://127.0.0.1/report.html', virtualConsole:vc});
const calibratedDocument = calibratedDom.window.document;
assert(calibratedDocument.querySelector('#score-method').textContent.includes('original query genomes'));
assert(calibratedDocument.querySelector('#primary tbody tr').textContent.includes('18.00–21.00'));
assert(calibratedDocument.querySelector('#primary tbody tr').textContent.includes('Study scoring standard 2'));
assert.deepEqual(errors,[]);
calibratedDom.window.close();
