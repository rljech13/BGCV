const savedProteinPalette = /* BLOSSOM_PALETTE */ null;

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
