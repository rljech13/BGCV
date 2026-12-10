/* Run against project-browser on the Mammalia release software fixture.
 * The fixture contains its inputs and protein database, with no previous runs.
 */
const assert = require('node:assert/strict');
const fs = require('node:fs');
const {chromium} = require('playwright');

async function main(logPath) {
  const log = fs.readFileSync(logPath, 'utf8');
  const address = log.match(/^Open BGCV project: (http:\/\/127\.0\.0\.1:\d+\/\?study_token=[0-9a-f]+)$/m)?.[1];
  assert.ok(address, 'Wait for project-browser to start');
  const browser = await chromium.launch({headless: true});
  try {
    const context = await browser.newContext();
    const page = await context.newPage();
    const stages = [];
    const downloads = [];
    const errors = [];
    const extraTabs = [];
    context.on('page', tab => extraTabs.push(tab));
    page.on('pageerror', error => errors.push(error.message));
    page.on('download', file => downloads.push(file.suggestedFilename()));
    page.on('request', req => {
      const stage = new URL(req.url()).pathname.match(/^\/(?:targets\/[^/]+\/)?run\/([^/]+)$/)?.[1];
      if (req.method() === 'POST' && stage) stages.push(stage);
    });
    await page.goto(address);
    const iframe = page.frameLocator('#stage');
    await page.getByRole('button', {name: 'Find loci', exact: true}).click();
    await iframe.getByRole('button', {name: 'Use saved loci and prepare models', exact: true}).waitFor({timeout: 120000});
    await iframe.getByRole('button', {name: 'Use saved loci and prepare models', exact: true}).click();
    await iframe.locator('#validation').waitFor({state: 'visible'});
    assert.deepEqual(stages, ['discover'], 'Incomplete choices must leave model preparation stopped');

    for (let i = 0; i < 2; i++) {
      await iframe.getByRole('checkbox', {name: /Investigate locus/}).first().check();
      await iframe.getByRole('button', {name: 'Decision / reason', exact: true}).click();
      await iframe.getByRole('combobox', {name: 'Action', exact: true}).selectOption('inspect');
      await iframe.getByRole('combobox', {name: 'Short reason', exact: true}).selectOption('sequence_support');
      await iframe.getByRole('button', {name: 'Save pair decision', exact: true}).click();
      await iframe.locator('#saveStatusTop').filter({hasText: 'Decision saved in this project.'}).waitFor();
      if (i === 0) {
        await page.reload();
        await iframe.getByText(/Saved pairs: 1 \/ 2/).waitFor();
        await iframe.getByRole('button', {name: 'Decision / reason', exact: true}).click();
        await iframe.getByRole('button', {name: 'Next pair', exact: true}).click();
      }
    }
    await iframe.getByRole('button', {name: 'Use saved loci and prepare models', exact: true}).click();
    const buildAlignment = iframe.getByRole('button', {name: 'Save models and build alignment', exact: true});
    await buildAlignment.waitFor({timeout: 240000});
    assert.deepEqual(stages, ['discover', 'models'], 'Prepared models must stop for the model review');

    const choices = iframe.getByRole('combobox', {name: /^Gene decision locus_/});
    assert.equal(await choices.count(), 2);
    for (const choice of await choices.all()) {
      const label = await choice.getAttribute('aria-label');
      await choice.selectOption('inspect');
      await iframe.getByRole('button', {name: label.replace('Gene decision', 'Save gene'), exact: true}).click();
    }
    await buildAlignment.click();
    const tree = iframe.getByRole('button', {name: 'Build tree from this alignment', exact: true});
    await iframe.getByRole('heading', {name: '3 · Choose an outgroup and build the tree', exact: true}).waitFor({timeout: 120000});
    await tree.click({timeout: 120000});
    await iframe.getByText('Tree not computed. You can continue to synteny with the saved alignment.', {exact: true}).waitFor({timeout: 120000});
    await iframe.getByRole('button', {name: 'Confirm current choices and review synteny', exact: true}).click();
    const calculate = iframe.getByRole('button', {name: 'Calculate conservation score', exact: true});
    await calculate.waitFor();
    const finalRoles = iframe.locator('[data-final-model-id] select');
    assert.equal(await finalRoles.count(), 2);
    for (const role of await finalRoles.all()) await role.selectOption('primary_target');
    assert.deepEqual(stages, ['discover', 'models'], 'Saving choices must leave scoring stopped');

    await calculate.click();
    await iframe.getByRole('heading', {name: /PTGS2 · Candidate dossier/}).waitFor({timeout: 120000});
    assert.equal(await iframe.getByRole('link', {name: 'Scores TSV ↓', exact: true}).count(), 1);
    assert.equal(await iframe.locator('#primary tbody tr').count(), 2);
    const scoreLabels = await iframe.locator('#primary tbody tr td:nth-child(3) .metric').allTextContents();
    assert.equal(scoreLabels.length, 2);
    for (const label of scoreLabels) {
      const score = Number.parseFloat(label);
      assert.ok(score >= 0 && score <= 100, `Expected a displayed BGCV score, got ${label}`);
    }
    const card = iframe.locator('#modelCard');
    await card.locator('.score-components').waitFor();
    assert.equal(await card.locator('[data-component]').count(), 4);
    await card.getByText('Protein alignment', {exact:true}).click();
    await card.locator('.saved-alignment .selected-alignment-row').waitFor();
    await iframe.getByRole('link', {name:'Heatmap', exact:true}).click();
    await iframe.locator('#scoreHeatmap a').last().click();
    await card.locator('.score-components').waitFor();
    assert.equal(await iframe.getByRole('link', {name:'Gene cards',exact:true}).getAttribute('aria-current'),'page');
    assert.deepEqual(stages, ['discover', 'models', 'report']);
    assert.deepEqual(downloads, [], 'The browser must not download the intermediate decisions');
    assert.equal(extraTabs.length, 0, 'The workflow must stay in the original tab');
    assert.deepEqual(context.pages(), [page]);
    assert.deepEqual(errors, []);
    console.log(JSON.stringify({status: 'passed', stages, tabs: 1, downloads, restoredLocusDraft: true, finalRows: 2, scoreLabels}));
  } finally {
    await browser.close();
  }
}

main(process.argv[2]).catch(error => {
  console.error(String(error.stack || error).replace(/((?:study|review)_token=)[0-9a-f]+/gi, '$1[redacted]'));
  process.exitCode = 1;
});
