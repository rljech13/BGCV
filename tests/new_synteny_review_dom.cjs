// Check the generated complete production page, not extracted renderer slices.
const fs=require('node:fs'),assert=require('node:assert/strict'),{webcrypto}=require('node:crypto'),{JSDOM,VirtualConsole}=require('jsdom');
const html=fs.readFileSync(process.argv[2],'utf8'),errors=[],vc=new VirtualConsole();vc.on('jsdomError',e=>errors.push(e.message));
const dom=new JSDOM(html,{url:'https://fixture.invalid/report.html'+(process.argv[3]==='legacy'?'':'?view=synteny'),runScripts:'dangerously',virtualConsole:vc,beforeParse(w){Object.defineProperty(w,'crypto',{value:webcrypto});w.TextEncoder=TextEncoder;w.HTMLElement.prototype.scrollIntoView=function(){};w.fetch=()=>{throw Error('Opening a new review must not start calculations')}}});
(async()=>{await new Promise(resolve=>setTimeout(resolve,50));const w=dom.window,d=w.document;
assert.deepEqual(errors,[]);assert.ok(d.querySelector('#initialModelChoices'));assert.ok(d.querySelector('#interactiveReview'));assert.ok(d.querySelector('#treeBuildStep'));assert.ok(d.querySelector(process.argv[3]==='legacy'?'#comparisonPanels':'#syntenyReview'));
assert.equal(d.querySelector('#scale').value,'fit');
const svg=d.querySelector('#comparisonPanels svg'),paths=[...svg.querySelectorAll('.synteny-chain')];assert.equal(svg.querySelectorAll('[data-locus-name]').length,3);assert.equal(paths.length,1,'A newly generated review shows the block outside its disconnected first locus');assert.deepEqual(JSON.parse(paths[0].dataset.modelPairs),[['neighbor_0','neighbor_1']]);assert.equal(d.querySelectorAll('#pairTable input[data-pair-key]').length,1);
const centers=[...svg.querySelectorAll('.cluster-row-ruler')].map(n=>Number(n.dataset.rulerCenter));assert.ok(centers.every(x=>Math.abs(x-centers[0])<1e-8),'Native asymmetric flanks do not move the target column');
const state=w.eval('exportState()');assert.equal(Object.keys(state.models).length,0,'Fresh review never inherits approval');assert.equal(Object.keys(state.pairs).length,0);
dom.window.close();console.log(JSON.stringify({status:'passed',public_cli_generation:true,complete_review_sections:true,nonfocal_block:true,exact_pair:true,aligned_targets:true,no_inherited_approval:true,no_calculation_on_open:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
