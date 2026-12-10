const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const {JSDOM} = require('jsdom');

const template = fs.readFileSync(path.join(__dirname, '../scripts/saved_reference_scores.html'), 'utf8');
const score = {B: 10, A: 15, S: 20, D: 5, total: 50, status: 'scored'};
const rows = ['assembly-a', 'assembly-b'].map((assembly, i) => ({
  panel: 'DND1', assembly, species: 'Species ' + (i + 1), model_id: 'model-' + i,
  model_label: 'model-' + i, source: 'retained', links: {},
  scores: {chicken: score, human: score},
}));
const data = {rows, groups: [{panel: 'DND1', group: 'PGC'}], counts: {chicken: 2, human: 2}};

(async () => {
  const dom = new JSDOM(template.replace('/* SCORE_DATA */ null', JSON.stringify(data)), {
    url: 'https://example.test/reports/score/report.html#assembly/DND1/assembly-b',
    runScripts: 'dangerously',
    beforeParse(window) { window.scrollTo = () => {}; },
  });
  const {window} = dom;
  const doc = window.document;
  const byId = id => doc.getElementById(id);
  const switchView = async id => {
    const changed = new Promise(resolve => window.addEventListener('hashchange', resolve, {once: true}));
    byId(id).click();
    await changed;
  };

  assert.equal(byId('assembly').value, 'assembly-b');
  assert.equal(byId('gene-link').getAttribute('aria-current'), 'page');
  await switchView('heatmap-link');
  assert.equal(byId('overview').hidden, false);
  assert.equal(byId('gene-view').hidden, true);
  assert.equal(doc.querySelectorAll('#matrix .matrix-cell').length, 2);
  await switchView('gene-link');
  assert.equal(byId('assembly').value, 'assembly-b');
  assert.match(byId('card').textContent, /Species 2/);
  assert.equal(byId('overview').hidden, true);
  assert.equal(byId('score-downloads').open, false);
  window.close();
  const shell = fs.readFileSync(path.join(__dirname, '../portable-review/desktop.html'), 'utf8');
  const demo = {
    name: 'Saved study', score_revision: 'current-score',
    targets: {DND1: {score: 'reports/score/report.html#assembly/DND1/assembly-b'}},
  };
  const study = new JSDOM(shell.replace('</head>', `<script>window.BGCV_SAVED_DEMO = ${JSON.stringify(demo)};</script></head>`), {
    url: 'https://example.test/?target=DND1&stage=score', runScripts: 'dangerously',
  });
  await new Promise(resolve => setImmediate(resolve));
  const scoreAddress = new URL(study.window.document.getElementById('stage').src);
  assert.equal(scoreAddress.searchParams.get('v'), 'current-score');
  assert.equal(scoreAddress.hash, '#assembly/DND1/assembly-b');
  study.window.close();

  console.log('The heatmap and cards share one switch and keep the selected comparison.');
})().catch(error => {
  console.error(error);
  process.exitCode = 1;
});
