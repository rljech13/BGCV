/* The main synteny action must show the prepared Stage 2 picture. */
const assert=require('node:assert/strict'),fs=require('node:fs');
const {chromium}=require('playwright');
(async()=>{
 const [base,receipt,screenshot]=process.argv.slice(2);
 const browser=await chromium.launch({headless:true});
 const page=await browser.newPage({viewport:{width:1440,height:1000}});
 const errors=[];page.on('pageerror',e=>errors.push(e.message));
 await page.goto(new URL('reports/score/report.html',base).href);
 await page.waitForSelector('#stage4-data',{state:'attached'});
 const rows=await page.evaluate(()=>data.rows.filter(r=>r.model_id).map(r=>({panel:r.panel,id:r.model_id,species:r.species,link:r.synteny_link})));
 assert.equal(rows.length,440);
 for(const r of rows)assert.equal(r.link,`../${r.panel}/synteny/report.html?model=${r.id}`);
 const selected=[...new Map(rows.map(r=>[r.panel,r])).values()];
 const chicken=rows.find(r=>r.panel==='DND1'&&r.species==='Gallus gallus');selected.push(chicken);
 let stage2Arrows=0,stage2Ribbons=0;
 for(const row of selected){
  await page.goto(new URL('reports/score/'+row.link,base).href);
  await page.waitForSelector('#links svg');
  const actual=await page.evaluate(id=>{
   const target=DATA.models.find(m=>m.model_id===id);
   const arrow=[...document.querySelectorAll('.gene-span-arrow')].find(p=>p.dataset.modelIds.split(' ').includes(id));
   return {kind:document.documentElement.dataset.evidenceKind,id:document.documentElement.dataset.modelId,
    selected:document.querySelector('[data-control="region"]').value,
    source:document.querySelector('[data-control="modelSource"]').value,
    options:[...document.querySelector('[data-control="modelSource"]').options].map(o=>o.value),
    models:DATA.models.length,arrows:document.querySelectorAll('.gene-span-arrow').length,
    ribbons:document.querySelectorAll('svg .neighbor-link').length,
    native:target&&{start:target.start,end:target.end},
    arrow:arrow&&{start:Number(arrow.dataset.start),end:Number(arrow.dataset.end)},
    scoreOnly:!!document.querySelector('dialog[open][data-evidence-kind="calculated-synteny"]')};
  },row.id);
  assert.equal(actual.kind,'stage2-synteny');assert.equal(actual.id,row.id);assert.equal(actual.selected,row.id);
  assert.equal(actual.source,'all');assert.deepEqual(actual.options,['all','annotation','tiberius']);
  assert(actual.models>0&&actual.arrows>0);assert.equal(actual.scoreOnly,false);
  stage2Arrows+=actual.arrows;stage2Ribbons+=actual.ribbons;
  if(row===chicken){
   assert.deepEqual(actual.native,{start:867523,end:870067});
   // The Stage 2 arrow shows the full annotated gene, including its UTR span.
   assert.deepEqual(actual.arrow,{start:866832,end:870522});
   assert.equal(actual.models,1658);await page.screenshot({path:screenshot});
   await page.getByRole('link',{name:'S score details',exact:true}).click();
   await page.waitForSelector('dialog[open][data-evidence-kind="calculated-synteny"]');
   const scored=await page.evaluate(()=>{const q=document.querySelector('dialog[open]');return{
    id:q.dataset.modelId,reference:q.dataset.referenceModelId,
    pairs:[...q.querySelectorAll('svg path[data-source-gene]')].map(p=>[p.dataset.sourceGene,p.dataset.targetGene]),
    expected:data.synteny['DND1/M6462a91cd551f34ef1b9df09'].scoringTracks.pairs.map(p=>[p.source_gene,p.target_gene])}});
   assert.equal(scored.id,row.id);assert.equal(scored.reference,'Mdea4b1deb39bb9d334d3a0a8');
   assert.deepEqual(scored.pairs,scored.expected);assert.equal(scored.pairs.length,17);
   await page.getByRole('button',{name:'Close',exact:true}).click();
   await page.getByRole('button',{name:'S score details',exact:true}).click();
   await page.waitForSelector('dialog[open]');
  }
 }
 await page.goto(new URL('reports/DND1/models/report.html',base).href);
 await page.locator('#stage2SyntenyLink').waitFor();
 assert.equal(await page.locator('#syntenyReview').isVisible(),false);
 await page.locator('#stage2SyntenyLink').click();await page.waitForSelector('#links svg');
 assert.equal(await page.locator('html').getAttribute('data-evidence-kind'),'stage2-synteny');
 for(const view of ['synteny','preliminary-synteny']){
  await page.goto(new URL(`reports/DND1/models/report.html?view=${view}&model=${chicken.id}`,base).href);
  await page.waitForSelector('#links svg');
  assert.equal(await page.locator('html').getAttribute('data-model-id'),chicken.id);
  assert.equal(await page.locator('html').getAttribute('data-evidence-kind'),'stage2-synteny');
 }
 assert.deepEqual(errors,[]);
 fs.writeFileSync(receipt,JSON.stringify({status:'passed',routes:440,genes:30,browserModels:selected.length,
  primaryView:'saved Stage 2 synteny',stage2Arrows,stage2Ribbons,annotationAndTiberius:true,
  dnd1Stage2Models:1658,dnd1NativeStart:867523,dnd1NativeEnd:870067,
  scoreDetailsSeparate:true,dnd1ScorePairs:17,oldBookmarksRedirect:true,pageErrors:errors},null,2)+'\n');
 await browser.close();
})().catch(e=>{console.error(e);process.exit(1)});
