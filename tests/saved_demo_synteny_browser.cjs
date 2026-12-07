/* Exercise the real exported archive, including the scored SVG connections. */
const assert=require('node:assert/strict');
const fs=require('node:fs');
const {chromium}=require('playwright');
(async()=>{
  const base=process.argv[2], receipt=process.argv[3], screenshot=process.argv[4];
  const browser=await chromium.launch({headless:true});
  const page=await browser.newPage({viewport:{width:1440,height:1000}});
  const errors=[];page.on('pageerror',error=>errors.push(error.message));
  await page.goto(new URL('reports/score/report.html',base).href);
  await page.waitForSelector('#stage4-data',{state:'attached'});
  const rows=await page.evaluate(()=>data.rows.filter(r=>r.model_id).map(r=>({
    panel:r.panel,id:r.model_id,species:r.species,link:r.synteny_link
  })));
  assert.equal(rows.length,440);
  for(const r of rows)assert.equal(r.link,`report.html#synteny/${r.panel}/${r.id}`);
  const selected=[...new Map(rows.map(r=>[r.panel,r])).values()];
  const chicken=rows.find(r=>r.panel==='DND1'&&r.species==='Gallus gallus');
  selected.push(chicken);
  let pairs=0;
  for(const row of selected){
    await page.goto(new URL('reports/score/'+row.link,base).href);
    await page.waitForFunction(id=>document.querySelector('dialog[open]')?.dataset.modelId===id,row.id);
    const actual=await page.evaluate(({panel,id})=>{
      const dialog=document.querySelector('dialog[open]'),v=data.synteny[panel+'/'+id];
      return {id:dialog.dataset.modelId,reference:dialog.dataset.referenceModelId,
        expectedReference:v.scoreDetails.reference_model_id||'',kind:dialog.dataset.evidenceKind,
        pairs:[...dialog.querySelectorAll('svg path[data-source-gene]')].map(p=>[p.dataset.sourceGene,p.dataset.targetGene]),
        expected:v.scoringTracks?.pairs.map(p=>[p.source_gene,p.target_gene])||[],
        preliminaryFrames:dialog.querySelectorAll('iframe').length,
        preliminaryLink:[...dialog.querySelectorAll('a')].find(a=>a.textContent.startsWith('Preliminary neighborhood'))?.getAttribute('href')};
    },{panel:row.panel,id:row.id});
    assert.equal(actual.kind,'calculated-synteny');
    assert.equal(actual.reference,actual.expectedReference);
    assert.deepEqual(actual.pairs,actual.expected);
    assert.equal(actual.preliminaryFrames,0);
    assert.match(actual.preliminaryLink,/view=preliminary-synteny$/);
    pairs+=actual.pairs.length;
    if(row===chicken){
      assert.equal(actual.reference,'Mdea4b1deb39bb9d334d3a0a8');
      assert.equal(actual.pairs.length,17);
      await page.screenshot({path:screenshot});
    }
  }
  await page.getByRole('button',{name:'Close',exact:true}).click();
  await page.getByRole('button',{name:'View calculated synteny',exact:true}).click();
  await page.waitForSelector('dialog[open][data-evidence-kind="calculated-synteny"]');
  await page.goto(new URL('reports/DND1/models/report.html',base).href);
  await page.locator('#calculatedSyntenyLink').waitFor();
  assert.equal(await page.locator('#syntenyReview').isVisible(),false);
  await page.locator('#calculatedSyntenyLink').click();
  await page.waitForSelector('dialog[open][data-evidence-kind="calculated-synteny"]');
  // Existing bookmarks to the old synteny view now resolve to calculated S.
  await page.goto(new URL('reports/DND1/models/report.html?view=synteny&model='+chicken.id,base).href);
  await page.waitForFunction(id=>document.querySelector('dialog[open]')?.dataset.modelId===id,chicken.id);
  await page.getByRole('link',{name:'Preliminary neighborhood · saved Stage 2',exact:true}).click();
  await page.waitForURL(/view=preliminary-synteny/);
  await page.locator('#syntenyReview').waitFor({state:'visible'});
  assert.match(await page.locator('#syntenyReview>summary').textContent(),/Preliminary neighborhood/);
  assert.deepEqual(errors,[]);
  fs.writeFileSync(receipt,JSON.stringify({status:'passed',routes:rows.length,
    genes:new Set(selected.map(r=>r.panel)).size,browserModels:selected.length,verifiedRenderedPairs:pairs,
    dnd1ChickenPairs:17,dnd1Reference:'Coturnix japonica',noPreliminaryIframe:true,
    oldBookmarksRedirect:true,preliminaryExplicitOnly:true,pageErrors:errors},null,2)+'\n');
  await browser.close();
})().catch(error=>{console.error(error);process.exit(1)});
