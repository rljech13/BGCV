const assert = require('node:assert/strict');
const {execFileSync} = require('node:child_process');
const fs = require('node:fs');
const path = require('node:path');
const {JSDOM} = require('jsdom');

const template = fs.readFileSync(path.join(__dirname, '../scripts/saved_reference_scores.html'), 'utf8');
const alignmentView = execFileSync('python3', ['-c', 'from genecontext.report_views import score_alignment_script; print(score_alignment_script())'], {
  cwd: path.join(__dirname, '..'), encoding: 'utf8', env: {...process.env, PYTHONPATH: 'scripts'},
});
const treeView = fs.readFileSync(path.join(__dirname, '../genecontext/score_tree_view.js'), 'utf8');
const score = {B: 10, A: 15, S: 20, D: 5, total: 50, status: 'scored'};
const rows = ['assembly-a', 'assembly-b'].map((assembly, i) => ({
  panel: 'DND1', assembly, species: 'Species ' + (i + 1), model_id: 'model-' + i,
  model_label: 'model-' + i, source: 'retained', links: i ? {
    alignment_fasta: 'assets/alignment.faa', structure_preview: 'assets/preview.jpg',
    structure_link: 'assets/viewer.html',
  } : {},
  scores: {chicken: score, human: score},
}));
const data = {rows, groups: [{panel: 'DND1', group: 'PGC'}], counts: {chicken: 2, human: 2}};

(async () => {
  const report = template.replace('/* SAVED_ALIGNMENT_VIEW */', alignmentView)
    .replace('/* SAVED_TREE_VIEW */', treeView)
    .replace('/* SCORE_DATA */ null', JSON.stringify(data));
  const dom = new JSDOM(report, {
    url: 'https://example.test/reports/score/report.html#assembly/DND1/assembly-b',
    runScripts: 'dangerously',
    beforeParse(window) {
      window.scrollTo = () => {};
      window.fetch = async url => {
        if (url.endsWith('saved-model-trees.json')) {
          return {ok: true, json: async () => ({DND1: [{svg:'tree.svg',newick:'tree.nwk', confirmed:false,
            source_svg:'source.svg', source_newick:'source.nwk', labels:{'model-1':'Species 2'}}]})};
        }
        if (url.endsWith('.svg')) return {ok:true,text:async()=>'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 10 10"><text font-size="9">90</text><text><title>Species 2</title>Species 2</text></svg>'};
        assert.equal(url, 'assets/alignment.faa');
        return {ok: true, text: async () => '>model-1\nAAA\n>model-0\nATA\n'};
      };
    },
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
  assert.equal(byId('card').querySelector('[data-component="total"]').textContent, '50.00/100');
  assert.equal(byId('card').querySelector('[data-component="A"]').textContent, '15.00/25');
  await new Promise(resolve => window.setTimeout(resolve, 10));
  assert.match(byId('card').querySelector('.tree-status').textContent, /Tree review not confirmed/);
  assert.equal(byId('card').querySelector('.tree-scroll .active-tip').querySelector('title').textContent, 'Species 2');
  const treeVersion = byId('card').querySelector('.tree-controls select');
  treeVersion.value = 'source';
  treeVersion.dispatchEvent(new window.Event('change'));
  assert.equal(byId('card').querySelector('a[download][href$="source.nwk"]').textContent, 'Download Newick');
  assert.equal(byId('card').querySelector('.structure-preview img').getAttribute('src'), 'assets/preview.jpg');
  const button = byId('card').querySelector('.card-evidence button');
  assert.equal(byId('card').querySelector('.structure-viewer'), null);
  button.click();
  assert.equal(byId('card').querySelector('.structure-viewer').getAttribute('src'), 'assets/viewer.html');
  button.click();
  const details = [...doc.querySelectorAll('#card details')].find(section => section.querySelector('summary').textContent === 'Protein alignment');
  details.open = true;
  await new Promise(resolve => window.setTimeout(resolve, 10));
  assert.match(details.querySelector('.selected-alignment-row').textContent, /Species 2.*AAA/);
  assert.equal(details.querySelector('.saved-alignment mark').textContent, 'T');
  assert.equal(details.querySelector('.saved-alignment mark').style.backgroundColor, 'rgb(0, 162, 156)');
  await switchView('heatmap-link');
  const otherCard = doc.querySelector('#matrix .matrix-cell');
  const changed = new Promise(resolve => window.addEventListener('hashchange', resolve, {once: true}));
  otherCard.click();
  await changed;
  assert.equal(byId('card').querySelector('.structure-viewer'), null);
  assert.match(byId('card').textContent, /No saved protein alignment/);
  assert.match(byId('card').textContent, /No saved structure/);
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
  const heatmap = new JSDOM(shell.replace('</head>', `<script>window.BGCV_SAVED_DEMO = ${JSON.stringify(demo)};</script></head>`), {
    url: 'https://example.test/?target=DND1&stage=score&view=heatmap', runScripts:'dangerously',
  });
  await new Promise(resolve => setImmediate(resolve));
  assert.equal(new URL(heatmap.window.document.getElementById('stage').src).hash, '#heatmap');
  heatmap.window.close();

  console.log('The heatmap and cards share one switch and keep the selected comparison.');
})().catch(error => {
  console.error(error);
  process.exitCode = 1;
});
