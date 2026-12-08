// Display the final reviewed tree alongside the read-only model review.
(() => {
  const source = document.currentScript;
  const main = document.querySelector('main');
  if (!main || !source || document.getElementById('savedModelTree')) return;

  const element = (tag, text) => {
    const node = document.createElement(tag);
    if (text) node.textContent = text;
    return node;
  };
  const panel = element('details');
  panel.id = 'savedModelTree';
  panel.append(element('summary', 'Tree · final review'));
  const content = element('div');
  panel.append(content);
  const stage2 = document.getElementById('stage2SyntenyLink');
  if (stage2) stage2.closest('nav').after(panel);
  else main.prepend(panel);

  const style = element('style',
    '#treeBuildStep,#candidateTree{display:none!important}' +
    '#savedModelTree{background:white;border:1px solid #D2DCDD;border-radius:8px;padding:12px 16px;margin:12px 0 18px;color:#253742}' +
    '#savedModelTree>summary{color:#7C5B85;font-weight:600;cursor:pointer}' +
    '#savedModelTree figure{margin:12px 0;overflow:auto}' +
    '#savedModelTree img{display:block;width:100%;min-width:700px;max-width:1200px}');
  document.head.append(style);

  let requested = false;
  async function load() {
    if (!panel.open || requested) return;
    requested = true;
    const status = element('p', 'Opening the saved tree…');
    status.setAttribute('role', 'status');
    content.replaceChildren(status);
    try {
      const response = await fetch(new URL('saved-model-trees.json', source.src));
      if (!response.ok) throw Error('HTTP ' + response.status);
      const trees = (await response.json())[source.dataset.gene] || [];
      status.remove();
      if (!trees.length) {
        content.append(element('p', 'No tree from the final review is available for this gene.'));
        return;
      }
      for (const tree of trees) {
        const figure = element('figure');
        const caption = element('figcaption');
        const label = tree.confirmed ? 'Confirmed in the final review.' : 'Reviewed in the final report; confirmation not recorded.';
        caption.append(element('p', (trees.length > 1 ? tree.group + ' · ' : '') + label));
        const link = element('a', 'Download Newick');
        link.href = tree.newick;
        link.download = '';
        caption.append(link);
        const image = element('img');
        image.src = tree.svg;
        image.alt = source.dataset.gene + ' gene tree from the final review';
        image.addEventListener('error', () => {
          image.replaceWith(element('p', 'Unable to display the saved tree image.'));
        }, {once: true});
        figure.append(caption, image);
        content.append(figure);
      }
    } catch (error) {
      requested = false;
      status.textContent = 'Unable to open the saved tree. ' + error.message;
    }
  }

  function openFromLink() {
    if (location.hash !== '#savedModelTree' && location.hash !== '#treeBuildStep') return;
    panel.open = true;
    panel.scrollIntoView();
  }
  panel.addEventListener('toggle', load);
  window.addEventListener('hashchange', openFromLink);
  openFromLink();
})();
