// Resolve model links and the native region IDs used in saved model-review tables.
function bgcvSelectSavedSynteny(payload) {
  const params = new URLSearchParams(location.search);
  const model = params.get('model');
  const region = params.get('region');
  const regions = payload.panel.regions;
  const exact = regions.find(item => item.region_id === (model || region));
  const matched = exact || (!model && region && regions.find(item => item.source_region_id === region));
  if ((model || region) && !matched) {
    const status = document.createElement('p');
    status.setAttribute('role', 'status');
    status.textContent = 'Synteny was not saved for that locus. Choose another prepared locus below.';
    const header = document.querySelector('header');
    if (header) header.append(status);
    else document.body.prepend(status);
  }
  if (matched) payload.selected = matched.region_id;
  document.documentElement.dataset.evidenceKind = 'stage2-synteny';
  document.documentElement.dataset.modelId = payload.selected;
  document.addEventListener('DOMContentLoaded', bgcvShowSavedHandoff, {once: true});
  document.addEventListener('change', event => {
    if (!event.target.matches('[data-control="region"]') || !event.target.value) return;
    const address = new URL(location.href);
    address.searchParams.delete('region');
    address.searchParams.set('model', event.target.value);
    history.replaceState(null, '', address);
  });
  return payload;
}

// Use the same resolver for the precompressed manuscript reports.
function bgcvUseSavedSyntenyRoute(html) {
  const start = html.indexOf("let selected=params.get('model');\nif(!selected && params.has('region'))");
  const marker = 'return payload;\n})()';
  const end = html.indexOf(marker, start);
  if (start < 0 || end < 0) return html;
  return html.slice(0, start) + 'return bgcvSelectSavedSynteny(payload);' +
    html.slice(end + 'return payload;'.length);
}

async function bgcvShowSavedHandoff() {
  const header = document.querySelector('header');
  const comparisons = document.getElementById('comparisonPanels');
  if (!header || !comparisons) return;
  const node = (tag, text) => {
    const element = document.createElement(tag);
    if (text) element.textContent = text;
    return element;
  };
  const gene = decodeURIComponent(location.pathname.split('/').at(-3));
  const section = node('section');
  section.id = 'savedFinalModels';
  section.style.cssText = 'max-width:1400px;margin:20px auto;overflow:auto';
  section.append(node('h2', 'Final models for Stage 3'));
  comparisons.after(section);
  const nav = header.querySelector('nav');
  const link = node('a', 'Final models for Stage 3');
  link.href = '#savedFinalModels';
  const score = document.getElementById('syntenyScoreDetails');
  if (nav) nav.append(document.createTextNode(' · '), link);
  try {
    const response = await fetch(new URL('../../../saved-stage2-handoff.json', location.href));
    if (!response.ok) throw Error('HTTP ' + response.status);
    const models = (await response.json())[gene] || [];
    if (score) {
      score.textContent = 'Stage 3 · S score for this model';
      const update = () => {
        const selected = document.querySelector('[data-control="region"]')?.value;
        score.hidden = !models.some(row => row.model_id === selected && row.decision === 'primary_target');
      };
      document.querySelector('[data-control="region"]')?.addEventListener('change', update);
      update();
    }
    section.append(node('p', 'Saved decisions used for the Stage 3 report.'));
    const table = node('table');
    const heading = node('tr');
    for (const label of ['Species', 'Assembly', 'Coding model', 'Final role']) {
      const cell = node('th', label);
      cell.scope = 'col';
      heading.append(cell);
    }
    const head = node('thead');
    head.append(heading);
    const body = node('tbody');
    for (const model of models) {
      const row = node('tr');
      row.dataset.modelId = model.model_id;
      for (const value of [model.species, model.assembly, model.transcript || model.model_id,
        model.decision === 'primary_target' ? 'Main model' : 'Separate case']) row.append(node('td', value));
      body.append(row);
    }
    table.append(head, body);
    if (models.length) section.append(table);
    else section.append(node('p', 'No final model was saved for this gene.'));
  } catch {
    if (score) score.hidden = true;
    section.append(node('p', 'The saved final model list could not be opened.'));
  }
}
