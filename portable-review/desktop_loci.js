(() => {
 if (window.parent===window||typeof exportRows!=='function'||typeof validateAll!=='function') return;
 const save=document.getElementById('savePairTop'),status=document.getElementById('saveStatusTop');
 if (!save) return;
 const advance=document.createElement('button');
 advance.type='button';
 advance.className='primary';
 advance.textContent='Use saved loci and prepare models';
 advance.disabled=true;
 save.after(advance);

 let pending=Promise.resolve(true);
 const draftURL=location.pathname.split('/reports/')[0]+'/draft/loci';
 window.addEventListener('message',async event=>{
  if(event.source!==window.parent||event.origin!==location.origin||event.data?.type!=='bgcv-flush-review')return;
  const ok=await pending;
  window.parent.postMessage({type:'bgcv-review-flushed',id:event.data.id,ok},event.origin);
 });
 const initial=JSON.stringify(draft());
 fetch(draftURL).then(async response=>{
  if(response.status===204)return;
  if(!response.ok)throw Error(await response.text());
  const isDraft=response.headers.get('Content-Type')?.startsWith('application/json');
  const content=await response.text();
  if(JSON.stringify(draft())!==initial)return;
  if(isDraft)loadDraft(JSON.parse(content));else loadTSV(withDefaultAnchors(content));
  persist();render();
 }).catch(error=>{status.textContent='Could not restore locus choices. '+error.message})
   .finally(()=>{advance.disabled=false});

 function withDefaultAnchors(content){
  const lines=content.trimEnd().split(/\r?\n/),headers=lines[0].split('\t');
  const locusColumn=headers.indexOf('locus_id'),decisionColumn=headers.indexOf('decision');
  let anchorColumn=headers.indexOf('anchor_intervals');
  if(anchorColumn<0){anchorColumn=headers.length;headers.push('anchor_intervals')}
  return [headers.join('\t'),...lines.slice(1).map(line=>{
   const values=line.split('\t'),locus=lmap.get(values[locusColumn]);
   if(locus&&values[decisionColumn]==='inspect'&&!values[anchorColumn])values[anchorColumn]=`${locus.start}:${locus.end}`;
   return values.join('\t');
  })].join('\n')+'\n';
 }

 document.getElementById('savePair').addEventListener('click',()=>{
  if(!currentState().committed)return;
  const body=JSON.stringify(draft());
  pending=pending.then(async()=>{
   const response=await fetch(draftURL,{method:'POST',body});
   if(!response.ok)throw Error(await response.text());
   document.getElementById('pairFeedback').textContent='Decision saved in this project.';
   status.textContent='Decision saved in this project.';
   return true;
  }).catch(error=>{status.textContent='Could not save to the project. '+error.message;return false});
 });

 advance.addEventListener('click',async()=>{
  let tsv;
  if(typeof decisionsTSV==='function')tsv=decisionsTSV();
  else if(!validateAll().length){
   const clean=value=>String(value??'').replace(/[\t\r\n]/g,' ');
   tsv=[columns.join('\t'),...exportRows().map(row=>columns.map(key=>clean(row[key])).join('\t'))].join('\n')+'\n';
  }
  if(tsv==null){
   const validation=document.getElementById('validation');
   validation.closest('details').open=true;
   validation.scrollIntoView();
   return;
  }
  if(await pending)window.parent.postMessage({type:'bgcv-selected-loci',tsv},location.origin);
 });
})();
