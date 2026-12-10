// Controls for the archived drawings. The exported SVG keeps its original geometry.
function viewSavedTree(figure, row, entry, base) {
  const versions = {reviewed: {svg: entry.svg, newick: entry.newick}};
  if (entry.source_svg && entry.source_newick)
    versions.source = {svg: entry.source_svg, newick: entry.source_newick};

  const tools = add(figure,'div',undefined,'tree-controls');
  const control = (text, tag) => {
    const input = add(add(tools,'label',text),tag);
    input.setAttribute('aria-label',text);
    return input;
  };
  const version = control('Tree','select');
  version.add(new Option('Saved review version','reviewed'));
  if (versions.source) version.add(new Option('Unrooted source','source'));
  const tip = control('Find tip','select');
  const zoom = control('Zoom','select');
  for (const percent of [100,125,150,200]) zoom.add(new Option(percent + '%',percent));
  const support = control('Branch support','input');
  support.type = 'checkbox';
  support.checked = true;
  const frame = add(figure,'div',undefined,'tree-scroll');
  frame.tabIndex = 0;
  frame.setAttribute('aria-label','Scrollable gene tree');
  const files = add(figure,'div',undefined,'links');
  download(files,'Download Newick',base + entry.newick);
  download(files,'Download SVG',base + entry.svg);
  const [newick, svgFile] = files.children;
  let drawing, labels = [], revision = 0;

  function highlight(jump) {
    labels.forEach(label => label.classList.remove('active-tip'));
    if (!tip.value) return;
    const target = labels[Number(tip.value)];
    target.classList.add('active-tip');
    if (jump) {
      const here = frame.getBoundingClientRect(), there = target.getBoundingClientRect();
      frame.scrollTo({
        left: frame.scrollLeft + there.left - here.left - 40,
        top: frame.scrollTop + there.top - here.top - 40,
      });
    }
  }
  function display() {
    if (!drawing) return;
    drawing.style.width = zoom.value + '%';
    for (const node of drawing.querySelectorAll('text[font-size="9"]')) node.style.display = support.checked ? '' : 'none';
  }
  async function show() {
    const run = ++revision;
    const selected = versions[version.value];
    newick.href = base + selected.newick;
    svgFile.href = base + selected.svg;
    drawing = undefined;
    choices(tip,[['','Choose a tip']],'');
    tip.disabled = true;
    const status = add(frame,'p','Opening the saved tree…','muted');
    frame.replaceChildren(status);
    try {
      const text = await (await readEvidence(base + selected.svg)).text();
      if (run !== revision) return;
      drawing = savedTreeDrawing(text);
      drawing.setAttribute('aria-label',row.panel + ' · ' + version.selectedOptions[0].text);
      labels = [...drawing.querySelectorAll('text')].filter(label=>label.querySelector('title'));
      const names = labels.map(label=>label.querySelector('title').textContent);
      const match = names.findIndex(name=>name === entry.labels?.[row.evidence_model_id || row.model_id] ||
        (row.source === 'retained' && row.model_label && name.startsWith(row.species + ' · ') &&
         [row.model_label,'rna-' + row.model_label].includes(name.split(' · ')[1])));
      choices(tip,[['','Choose a tip'],...names.map((name,index)=>[String(index),name])],match < 0 ? '' : String(match));
      tip.disabled = !labels.length;
      frame.replaceChildren(drawing);
      display();
      highlight(false);
    } catch {
      if (run !== revision) return;
      status.textContent = 'Unable to display the saved tree. The source files are available below.';
    }
  }
  version.addEventListener('change',show);
  tip.addEventListener('change',()=>highlight(true));
  zoom.addEventListener('change',display);
  support.addEventListener('change',display);
  show();
}

function savedTreeDrawing(text) {
  const ns = 'http://www.w3.org/2000/svg';
  const source = new DOMParser().parseFromString(text,'image/svg+xml').documentElement;
  if (source.namespaceURI !== ns || source.localName !== 'svg') throw Error('Invalid tree image');
  const attributes = {
    svg:['viewBox'], g:['fill','font-family','font-size'], rect:['width','height','fill'],
    path:['d','stroke','fill'], text:['x','y','font-size'], title:[],
  };
  function copy(node) {
    const out = document.createElementNS(ns,node.localName);
    for (const name of attributes[node.localName]) {
      const value = node.getAttribute(name);
      if (value === null || (['fill','stroke'].includes(name) && !/^(#[\da-f]{3,8}|[a-z]+)$/i.test(value))) continue;
      out.setAttribute(name,value);
    }
    for (const child of node.childNodes) {
      if (child.nodeType === Node.TEXT_NODE) out.append(document.createTextNode(child.data));
      if (child.namespaceURI === ns && Object.hasOwn(attributes,child.localName) && child.localName !== 'svg')
        out.append(copy(child));
    }
    return out;
  }
  const drawing = copy(source);
  drawing.setAttribute('role','img');
  return drawing;
}
