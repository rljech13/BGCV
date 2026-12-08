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
