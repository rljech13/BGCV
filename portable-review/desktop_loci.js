(() => {
 if (window.parent===window||typeof exportRows!=='function'||typeof validateAll!=='function') return;
 const save=document.getElementById('savePairTop');
 if (!save) return;
 const advance=document.createElement('button');
 advance.type='button';
 advance.className='primary';
 advance.textContent='Use saved loci and prepare models';
 advance.addEventListener('click',()=>{
  let tsv;
  if(typeof decisionsTSV==='function') tsv=decisionsTSV();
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
  window.parent.postMessage({type:'bgcv-selected-loci',tsv},location.origin);
 });
 save.after(advance);
})();
