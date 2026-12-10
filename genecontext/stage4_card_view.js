function add(parent, tag, text, className) {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  if (className) node.className = className;
  parent.append(node);
  return node;
}
function choices(select, values, selected) {
  select.replaceChildren(...values.map(([value,name])=>new Option(name,value)));
  select.value = selected;
}
function download(parent, title, path) {
  const anchor = add(parent,'a',title);
  anchor.href = path;
  anchor.download = '';
}
async function readEvidence(path) {
  if (Object.hasOwn(SCORE_EVIDENCE.text,path)) return {text:async()=>SCORE_EVIDENCE.text[path]};
  const response = await fetch(path);
  if (!response.ok) throw Error('HTTP ' + response.status);
  return response;
}

function addProjectComponents(box, row) {
  const profile = row.score_profile;
  const section = add(box,'section',undefined,'reference-score');
  const header = add(section,'header',undefined,'project-score-tone');
  const title = add(header,'h3','Conservation score');
  const reference = profile?.standard ? [profile.standard,profile.version].filter(Boolean).join(' ') : profile?.reference?.id;
  if (reference) add(title,'span',reference,'assembly');
  if (profile?.earned == null) {
    add(header,'strong','NA','total');
  } else {
    add(header,'strong',Number(profile.earned).toFixed(2) + '/' + profile.assessed_max,'total');
  }
  const list = add(section,'dl',undefined,'score-components');
  const labels = {blast:'Sequence (B)', alignment:'Alignment (A)', synteny:'Synteny (S)', structure:'Structure (D)'};
  for (const [key,label] of Object.entries(labels)) {
    const item = add(list,'div');
    add(item,'dt',label);
    const component = profile?.components?.[key];
    const value = add(item,'dd',component?.points == null ? 'NA' : Number(component.points).toFixed(2) + '/25');
    value.dataset.component = key;
    if (component?.reason) value.title = component.reason;
  }
  if (profile?.earned == null)
    add(section,'p',profile?.reason || 'Conservation score unavailable','muted');
  else if (profile.assessed_max < 100)
    add(section,'p','Partial score · assessed maximum ' + profile.assessed_max,'muted');
}
function setProjectTreeStatus(badge, row) {
  badge.classList.toggle('confirmed',row.tree_reviewed === true);
  badge.textContent = row.tree_reviewed === true ? 'Tree review confirmed' : 'Tree review not confirmed · no saved approval';
}
function addProjectTree(parent, row, paths) {
  const details = add(parent,'details');
  details.open = true;
  add(details,'summary','Gene tree · final review');
  if (paths?.svg && paths.newick) {
    const badge = add(details,'div',undefined,'tree-status');
    setProjectTreeStatus(badge,row);
    viewSavedTree(add(details,'figure'),row,paths,'');
  } else {
    const reason = DATA.trees.find(tree=>tree.group===row.group)?.reason || 'Tree not computed';
    add(details,'p',reason,'muted');
  }
}
function addProjectAlignment(parent, row, paths) {
  const details = add(parent,'details');
  add(details,'summary','Protein alignment');
  if (!paths?.alignment) {
    add(details,'p','No saved protein alignment is available for this model.','muted');
    return;
  }
  const body = add(details,'div');
  download(body,'Download alignment FASTA',paths.alignment);
  details.addEventListener('toggle',async function open() {
    if (!details.open) return;
    details.removeEventListener('toggle',open);
    const status = add(body,'p','Opening the saved protein alignment…','muted');
    try {
      const alignment = await (await readEvidence(paths.alignment)).text();
      const labels = {...paths.labels};
      for (const item of DATA.rows.filter(item=>item.group===row.group))
        labels[item.model_id] ||= item.species + ' · ' + item.original_model;
      viewSavedProteinAlignment(body,status,alignment,labels,row.model_id);
    } catch {
      status.textContent = 'Unable to display the saved protein alignment.';
    }
  });
}
function addProjectStructure(parent, row) {
  const details = add(parent,'details');
  add(details,'summary','Protein structure');
  const structure = row.structure;
  if (!structure) {
    add(details,'p',row.structure_retrieval?.reason || 'No saved structure is available for this model.','muted');
    return;
  }
  details.open = Boolean(structure.preview_file);
  if (structure.preview_file) {
    const figure = add(details,'figure',undefined,'structure-preview');
    const image = add(figure,'img');
    image.src = structure.preview_file;
    image.loading = 'lazy';
    image.alt = 'Protein backbone · ' + row.gene + ' · ' + row.species;
    add(figure,'figcaption',structure.confidence_kind === 'pLDDT' ? 'Cα backbone · prediction confidence (pLDDT)' : 'Cα backbone','muted');
  }
  if (structure.viewer_file) {
    const button = add(details,'button','Open interactive 3D');
    button.type = 'button';
    button.setAttribute('aria-expanded','false');
    let frame;
    button.addEventListener('click',()=>{
      if (frame) { frame.remove(); frame = undefined; }
      else {
        frame = add(details,'iframe',undefined,'structure-viewer');
        frame.title = 'Interactive protein structure · ' + row.gene + ' · ' + row.species;
        frame.src = structure.viewer_file + '?model=' + encodeURIComponent(row.model_id);
      }
      button.setAttribute('aria-expanded',String(Boolean(frame)));
      button.textContent = frame ? 'Close interactive 3D' : 'Open interactive 3D';
    });
  }
  const files = add(details,'div',undefined,'links');
  if (structure.full_file || structure.file) download(files,'Download structure PDB',structure.full_file || structure.file);
}
let visibleProjectModels = [];
function refreshProjectCards(rows) {
  const picker = document.getElementById('modelPick');
  visibleProjectModels = rows;
  const previous = picker.value;
  const model = rows.find(row=>row.model_id===previous) || rows.find(row=>row.classification==='primary_target') || rows[0];
  choices(picker,rows.map(row=>[row.model_id,row.gene + ' · ' + row.species + ' · ' + row.original_model]),model?.model_id);
  picker.disabled = !rows.length;
  renderProjectCard(model);
}
function renderProjectCard(row) {
  const box = document.getElementById('modelCard');
  box.replaceChildren();
  if (!row) {
    add(box,'h2','No model matches this selection');
    return;
  }
  add(box,'h2',row.gene + ' · ' + row.species);
  add(box,'p',[row.original_model,row.genome_id,row.source].filter(Boolean).join(' · '),'muted');
  addProjectComponents(box,row);
  const evidence = add(box,'div',undefined,'card-evidence');
  const paths = SCORE_EVIDENCE.groups[row.group];
  addProjectAlignment(evidence,row,paths);
  addProjectTree(evidence,row,paths);
  addProjectStructure(evidence,row);
  const links = add(box,'div',undefined,'links');
  if(row.protein_file) download(links,'Protein FASTA',row.protein_file);
  if(row.cds_file) download(links,'CDS FASTA',row.cds_file);
  box.insertAdjacentHTML('beforeend',editLinks(row));
}
function showProjectScoreView(hash) {
  const matrix = hash === '#heatmap';
  document.getElementById('scoreHeatmap').hidden = !matrix;
  document.getElementById('geneCards').hidden = matrix;
  document.getElementById(matrix?'heatmapTab':'cardTab').setAttribute('aria-current','page');
  document.getElementById(matrix?'cardTab':'heatmapTab').removeAttribute('aria-current');
  if (!hash.startsWith('#model_')) return;
  let id;
  try { id = decodeURIComponent(hash.slice(7)); } catch { return; }
  const row = visibleProjectModels.find(model=>model.model_id===id);
  if (row) {
    document.getElementById('modelPick').value = id;
    renderProjectCard(row);
    document.getElementById('modelCard').scrollIntoView?.({block:'nearest'});
  }
}
