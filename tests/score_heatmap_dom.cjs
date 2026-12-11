/* Synthetic display fixtures exercise the packaged shared component, not study HTML. */
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const {execFileSync}=require('node:child_process'),{JSDOM,VirtualConsole}=require('jsdom');
const source=[
 {row_id:'A',row_label:'Factor A',column_id:'s1',column_label:'Species one',model_id:'m1',model_label:'copy1',value:35,components:{B:10,A:25,S:null,D:null},missing:['S','D'],role:'primary_target',href:'#model_m1'},
 {row_id:'A',row_label:'Factor A',column_id:'s1',column_label:'Species one',model_id:'m2',model_label:'copy2',value:0,components:{B:0,A:0,S:0,D:0},missing:[],role:'primary_target',href:'#model_m2'},
 {row_id:'A',row_label:'Factor A',column_id:'s1',column_label:'Species one',model_id:'alt',model_label:'alternative',value:40,components:{B:15,A:25,S:null,D:null},missing:['S','D'],role:'special_case',href:'#model_alt'},
 {row_id:'B',row_label:'Factor B',column_id:'s2',column_label:'Species two',model_id:'m1',model_label:'shared identifier',value:80,components:{B:20,A:20,S:20,D:20},missing:[],role:'primary_target',href:'#model_m1'},
];
const html=execFileSync('python3',['-c','import sys,json;from genecontext.score_heatmap import matrix,render;print(render(matrix(json.load(sys.stdin))))'],{cwd:path.join(__dirname,'..'),input:JSON.stringify(source),encoding:'utf8'});
const js=fs.readFileSync(path.join(__dirname,'../genecontext/score_heatmap.js'),'utf8'),errors=[],vc=new VirtualConsole();vc.on('jsdomError',e=>errors.push(e.message));
const css=fs.readFileSync(path.join(__dirname,'../genecontext/score_heatmap.css'),'utf8');
const dom=new JSDOM('<style>'+css+'</style>'+html+'<script>'+js+'</script>',{url:'https://example.test/software-fixture',runScripts:'dangerously',virtualConsole:vc});
const w=dom.window,doc=w.document,root=doc.querySelector('[data-bgcv-heatmap]');
let selected;w.BGCVHeatmap.mount(root,{onSelect:e=>selected=[e.row_id,e.model_id]});
const cells=[...root.querySelectorAll('.bgcv-score-cell')];assert.equal(cells.length,4);
assert.equal(root.querySelectorAll('tbody tr').length,4);
const zero=cells.find(c=>c.dataset.modelId==='m2');assert.equal(zero.querySelector('strong').textContent,'0.0');assert(!zero.classList.contains('is-na'));
assert(root.textContent.includes('BGCV /100'));assert(!root.textContent.includes('35.0/50'));
w.BGCVHeatmap.filter(root,e=>e.row_id==='A');assert.equal(cells.filter(c=>!c.hidden).length,3);
assert.equal(w.getComputedStyle(cells.find(c=>c.hidden)).display,'none');
cells.find(c=>!c.hidden&&c.dataset.modelId==='m1').click();assert.deepEqual(Array.from(selected),['A','m1']);
const axis=root.querySelector('[data-heatmap-axis]');axis.value='D';axis.dispatchEvent(new w.Event('change'));
assert.equal(root.querySelector('[data-heatmap-budget]').textContent,'D /25');assert.equal(zero.querySelector('strong').textContent,'0.0');
assert(cells.find(c=>c.dataset.modelId==='alt').classList.contains('is-na'));
w.BGCVHeatmap.filter(root,e=>e.row_id==='B');const shared=cells.find(c=>!c.hidden);shared.click();assert.deepEqual(Array.from(selected),['B','m1']);
assert.equal(shared.querySelector('strong').textContent,'20.0');
assert.equal(w.BGCVHeatmap.colour(100,100,[[250,246,250],[89,31,79]]),'#591f4f');
assert.deepEqual(errors,[]);dom.window.close();console.log('Shared heatmap: all copies, zero/NA, component switch, scoped filtering and card callback passed.');
