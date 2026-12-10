const savedProteinPalette = {"A":"#8bc4b4","C":"#0893fe","D":"#5fa505","E":"#dbb501","F":"#f74fa8","G":"#00d382","H":"#ff5701","I":"#9abaf3","K":"#fea527","L":"#cda5dc","M":"#f5a1b8","N":"#b5c206","P":"#10d631","Q":"#bf8527","R":"#fc9502","S":"#7e9d59","T":"#00a29c","V":"#87c0e4","W":"#fe08fb","Y":"#ff4e7a"};

// Render an existing FASTA alignment with horizontal scrolling and row comparison.
function viewSavedProteinAlignment(view, status, fasta, labels = {}, selectedId) {
  const element = (tag, text) => {
    const node = document.createElement(tag);
    if (text) node.textContent = text;
    return node;
  };
  const rows = fasta.trim().split(/^>/m).filter(Boolean).map(record => {
    const [header, ...lines] = record.trim().split(/\r?\n/);
    const id = header.split(/\s/, 1)[0];
    return {id, name: labels[id] || header, sequence: lines.join('')};
  });
  status.textContent = rows.length + ' sequences · ' + (rows[0]?.sequence.length || 0) + ' alignment columns';
  const selected = rows.findIndex(row => row.id === selectedId);
  const filter = element('input');
  filter.type = 'search';
  filter.placeholder = 'Filter sequences';
  filter.setAttribute('aria-label', 'Filter alignment sequences');
  const comparison = element('select');
  comparison.setAttribute('aria-label', 'Highlight differences from an alignment row');
  comparison.add(new Option('Highlight differences from…', ''));
  for (const [i, row] of rows.entries()) comparison.add(new Option(row.name, i));
  const filters = element('div');
  filters.className = 'saved-alignment-controls';
  filters.append(filter, comparison);
  const legend = element('p','GeCoS Blossom · colours identify amino acids. Underlines mark substitutions relative to the selected row.');
  legend.className = 'muted';
  if (selected !== -1) comparison.value = selected;
  const table = element('div');
  table.className = 'saved-alignment';
  table.tabIndex = 0;
  table.setAttribute('aria-label', 'Scrollable protein alignment');
  function redraw() {
    const query = filter.value.trim().toLowerCase();
    const reference = rows[comparison.value]?.sequence;
    const lines = rows.filter(row => row.name.toLowerCase().includes(query)).map(row => {
      const line = element('div');
      if (row.id === selectedId) line.className = 'selected-alignment-row';
      const label = element('span', row.name);
      label.title = row.name;
      const code = element('code');
      for (let offset = 0; offset < row.sequence.length; offset++) {
        const residue = row.sequence[offset];
        const colour = savedProteinPalette[residue.toUpperCase()];
        if (!colour) {
          code.append(document.createTextNode(residue));
          continue;
        }
        const differs = reference && savedProteinPalette[reference[offset]?.toUpperCase()] && residue !== reference[offset];
        const cell = element(differs ? 'mark' : 'span', residue);
        cell.style.cssText = `background:${colour};color:#111;${differs ? 'text-decoration:underline' : ''}`;
        code.append(cell);
      }
      line.append(label, code);
      return line;
    });
    table.replaceChildren(...(lines.length ? lines : [element('p', 'No sequences match this filter.')]));
  }
  filter.addEventListener('input', redraw);
  comparison.addEventListener('change', redraw);
  view.append(filters, legend, table);
  redraw();
}

// Explore the reviewed alignment and tree alongside the saved coding models.
(() => {
  const source = document.currentScript;
  const main = document.querySelector('main');
  if (!main || !source || document.getElementById('savedModelTree')) return;
  const gene = source.dataset.gene;

  const element = (tag, text) => {
    const node = document.createElement(tag);
    if (text) node.textContent = text;
    return node;
  };
  const action = (text, path) => {
    const link = element('a', text);
    link.href = path;
    link.download = '';
    return link;
  };
  async function read(url) {
    const response = await fetch(url);
    if (!response.ok) throw Error('HTTP ' + response.status);
    return response;
  }
  let index;
  const groups = () => index ||= read(new URL('saved-model-trees.json', source.src))
    .then(response => response.json()).catch(error => { index = null; throw error; });

  let previous = document.getElementById('stage2SyntenyLink')?.closest('nav');
  function disclosure(id, title, render) {
    const panel = element('details');
    const content = element('div');
    panel.id = id;
    panel.className = 'saved-model-evidence';
    panel.append(element('summary', title), content);
    if (previous) previous.after(panel);
    else main.prepend(panel);
    previous = panel;
    let requested = false;
    panel.addEventListener('toggle', async () => {
      if (!panel.open || requested) return;
      requested = true;
      const status = element('p', 'Opening saved evidence…');
      status.setAttribute('role', 'status');
      content.replaceChildren(status);
      try {
        render(content, (await groups())[gene] || []);
        status.remove();
      } catch (error) {
        requested = false;
        status.textContent = 'Unable to open saved evidence. ' + error.message;
      }
    });
    return panel;
  }

  const alignment = disclosure('savedAlignment', 'Protein alignment', (content, entries) => {
    const aligned = entries.filter(entry => entry.alignment);
    if (!aligned.length) {
      content.append(element('p', 'No saved review alignment is available for this gene.'));
      return;
    }
    const group = element('select');
    group.setAttribute('aria-label', 'Alignment group');
    for (const [i, entry] of aligned.entries()) group.add(new Option(entry.group, i));
    if (aligned.length > 1) content.append(group);
    const view = element('section');
    content.append(view);
    let current;
    async function showGroup() {
      const entry = aligned[Number(group.value)];
      const request = {};
      current = request;
      const status = element('p', 'Opening protein alignment…');
      status.setAttribute('role', 'status');
      view.replaceChildren(action('Download alignment FASTA', entry.alignment), status);
      try {
        const fasta = await (await read(entry.alignment)).text();
        if (current !== request) return;
        viewSavedProteinAlignment(view, status, fasta, entry.labels);
      } catch (error) {
        if (current === request) status.textContent = 'Unable to open the saved alignment. ' + error.message;
      }
    }
    group.addEventListener('change', showGroup);
    showGroup();
  });

  const tree = disclosure('savedModelTree', 'Gene tree', (content, entries) => {
    const inferred = entries.filter(entry => entry.source_svg);
    if (!inferred.length) {
      content.append(element('p', 'No saved source tree is available for this gene.'));
      return;
    }
    for (const entry of inferred) {
      const figure = element('figure');
      const caption = element('figcaption');
      const label = 'Unrooted source tree from the saved alignment.';
      caption.append(element('p', (inferred.length > 1 ? entry.group + ' · ' : '') + label),
        action('Download source Newick', entry.source_newick));
      const image = element('img');
      image.src = entry.source_svg;
      image.alt = gene + ' unrooted source gene tree';
      image.addEventListener('error', () => image.replaceWith(element('p', 'Unable to display the saved tree image.')), {once: true});
      figure.append(caption, image);
      content.append(figure);
    }
  });

  document.head.append(element('style',
    '#treeBuildStep,#candidateTree,#interactiveReview{display:none!important}' +
    '.saved-model-evidence{background:white;border:1px solid #D2DCDD;border-radius:8px;padding:12px 16px;margin:12px 0 18px;color:#253742}' +
    '.saved-model-evidence>summary{color:#7C5B85;font-weight:600;cursor:pointer}' +
    '.saved-model-evidence figure{margin:12px 0;overflow:auto}' +
    '.saved-model-evidence img{display:block;width:100%;min-width:700px;max-width:1200px}' +
    '.saved-alignment-controls{display:flex;gap:8px;flex-wrap:wrap;margin:8px 0}' +
    '.saved-alignment-controls select{max-width:100%}' +
    '.saved-alignment{max-height:55vh;overflow:auto;border:1px solid #D2DCDD}' +
    '.saved-alignment>div{display:flex;min-width:max-content;border-bottom:1px solid #D2DCDD}' +
    '.saved-alignment>div>span{position:sticky;left:0;flex:0 0 min(260px,32vw);overflow:hidden;text-overflow:ellipsis;white-space:nowrap;background:#F3F5F5;padding:3px 8px}' +
    '.saved-alignment code{padding:3px 8px;white-space:pre}' +
    '.saved-alignment mark{background:#F2E8CA;color:inherit}'
  ));

  document.addEventListener('click', event => {
    const view = event.target.closest('button[aria-label^="View locus "]');
    if (!view) return;
    event.preventDefault();
    event.stopPropagation();
    const url = new URL('../synteny/report.html', location.href);
    url.searchParams.set('region', view.getAttribute('aria-label').slice('View locus '.length));
    location.href = url.href;
  }, true);

  function openFromLink() {
    const params = {'#savedAlignment': alignment, '#interactiveReview': alignment,
      '#savedModelTree': tree, '#treeBuildStep': tree};
    const panel = params[location.hash];
    if (!panel) return;
    panel.open = true;
    panel.scrollIntoView();
  }
  window.addEventListener('hashchange', openFromLink);
  openFromLink();
})();
