/* Shared display-only enhancement of the Python-preloaded BGCV matrix. */
(function(global){
 'use strict';
 function colour(value,maximum,palette){if(value==null)return '#e4e7e9';return '#'+palette[0].map((a,i)=>Math.floor(a+(palette[1][i]-a)*value/maximum+.5).toString(16).padStart(2,'0')).join('')}
 function mount(root,options){
  if(!root)return;const supplied=options!==undefined;options=options||{};
  if(root._bgcvHeatmap){if(supplied)root._bgcvHeatmap.onSelect=options.onSelect;return root._bgcvHeatmap}
  const data=JSON.parse(root.querySelector('.bgcv-heatmap-data').textContent),entries=new Map(data.entries.map(e=>[e.key,e]));
  const state={data,onSelect:options.onSelect};root._bgcvHeatmap=state;
  root.querySelector('[data-heatmap-axis]').addEventListener('change',function(){const axis=this.value,maximum=axis==='total'?100:25;
   root.querySelector('[data-heatmap-budget]').textContent=axis==='total'?data.labels.score:axis+' /25';
   root.querySelectorAll('[data-heatmap-tick]').forEach(n=>n.textContent=String(Number(n.dataset.heatmapTick)*maximum/100));
   root.querySelectorAll('.bgcv-score-cell').forEach(cell=>{const e=entries.get(cell.dataset.key),v=axis==='total'?e.value:e.components[axis],missing=axis==='total'?e.missing:(v==null?[axis]:[]);
    cell.style.backgroundColor=colour(v,maximum,data.palette);cell.style.color=v!=null&&v/maximum>.6?'white':'#302332';cell.classList.toggle('is-na',v==null);
    cell.querySelector('[data-heatmap-value]').textContent=v==null?'NA':Number(v).toFixed(1);cell.querySelector('[data-heatmap-missing]').textContent=missing.length?'NA:'+missing.join(','):'';
   });
  });
  root.addEventListener('click',event=>{const cell=event.target.closest('.bgcv-score-cell');if(!cell||!root.contains(cell))return;const e=entries.get(cell.dataset.key);
   root.dispatchEvent(new CustomEvent('bgcv:heatmap-model',{detail:e,bubbles:true}));
   if(state.onSelect){event.preventDefault();state.onSelect(e)}
  });return state;
 }
 function init(scope){(scope||document).querySelectorAll('[data-bgcv-heatmap]').forEach(root=>mount(root))}
 function filter(root,allowed){const state=mount(root),data=state.data,keys=new Set(data.entries.filter(allowed).map(e=>e.key)),columns=new Set();
  data.rows.forEach(row=>row.cells.forEach((key,j)=>{if(keys.has(key))columns.add(j)}));
  root.querySelectorAll('thead .bgcv-heatmap-column').forEach((th,j)=>th.hidden=!columns.has(j));
  root.querySelectorAll('tbody tr').forEach((tr,i)=>{const row=data.rows[i];tr.hidden=!row.cells.some(key=>keys.has(key));
   Array.from(tr.querySelectorAll('td')).forEach((td,j)=>{td.hidden=!columns.has(j);const cell=td.querySelector('.bgcv-score-cell');if(cell)cell.hidden=!keys.has(row.cells[j])});
  });
 }
 global.BGCVHeatmap={mount,init,colour,filter};
 if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',()=>init());else init();
})(window);
