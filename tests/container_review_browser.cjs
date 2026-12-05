/* Run the human review controls for the software-only Docker fixture. */
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const {chromium} = require('playwright');

async function run(root, launcherLog) {
  const prepared = JSON.parse(fs.readFileSync(path.join(root, 'review-control.json'), 'utf8'));
  const open = fs.readFileSync(launcherLog, 'utf8').match(/Open: (http:\/\/127\.0\.0\.1:\d+\/\?review_token=[a-f0-9]+)/);
  assert.ok(open, 'Wait for the review launcher to start');
  const browser = await chromium.launch({headless: true});
  const errors = [];
  let page;
  try {
    page = await browser.newPage({viewport: {width: 1440, height: 1000}});
    page.on('pageerror', error => errors.push(error.message));
    const jobs = [];
    page.on('request', request => {
      if (request.method() === 'POST' && /\/api\/(align|tree|stage4)$/.test(request.url())) jobs.push(new URL(request.url()).pathname);
    });
    await page.goto(open[1]);
    await page.waitForSelector('html[data-gcf-review-ready="true"]');
    assert.deepEqual(jobs, [], 'Opening review must leave manual stops intact');
    for (const [region, model] of Object.entries(prepared.selected)) {
      await page.getByLabel('Main model ' + region, {exact: true}).selectOption(model);
      const row = page.getByRole('row').filter({has: page.getByLabel('Gene decision ' + region, {exact: true})});
      await row.locator('details.queue-options').evaluate(details => { details.open = true; });
      await page.getByLabel('Review comment ' + region, {exact: true}).fill('Container software verification');
      await page.getByLabel('Gene decision ' + region, {exact: true}).selectOption('inspect');
      await page.getByRole('button', {name: 'Save gene ' + region, exact: true}).click();
      await row.locator('.queue-status').getByText('Saved', {exact: true}).waitFor();
    }

    const buildAlignment = page.getByRole('button', {name: 'Save models and build alignment', exact: true});
    await buildAlignment.click();
    await page.waitForFunction(() => Boolean(window.GCFAlignmentWorkflow?.savedAlignment()), null, {timeout: 120000});
    const alignment = await page.evaluate(() => window.GCFAlignmentWorkflow.savedAlignment().id);
    await page.locator('#buildSelectedTree').click();
    await page.waitForFunction(() => window.GCFAlignmentWorkflow?.current().result?.phase === 'tree', null, {timeout: 120000});
    const tree = await page.evaluate(() => {
      const result = window.GCFAlignmentWorkflow.current().result;
      return {id: result.id, status: result.phylogeny.status, reason: result.phylogeny.reason};
    });
    await page.locator('#openSyntenyStop').click();
    const download = page.getByRole('button', {name: 'Download Stage 3 input', exact: true});
    await download.waitFor();
    for (const model of Object.values(prepared.selected)) {
      const row = page.locator('[data-final-model-id="' + model + '"]');
      await row.locator('select').selectOption('primary_target');
      await row.locator('textarea').fill('Primary model for the container software control');
    }
    const [file] = await Promise.all([page.waitForEvent('download'), download.click()]);
    const exported = path.join(root, 'browser-export.json');
    await file.saveAs(exported);
    const payload = JSON.parse(JSON.parse(fs.readFileSync(exported, 'utf8')).payload);
    assert.deepEqual(Object.keys(payload.stage3.decisions).sort(), Object.values(prepared.selected).sort());
    assert.ok(Object.values(payload.analyses).every(analysis => analysis.tree?.phylogeny));
    assert.ok(jobs.includes('/api/align'), 'The browser must run the packaged alignment engine');
    const reportResponse = page.waitForResponse(response =>
      response.request().method() === 'POST' && new URL(response.url()).pathname === '/api/stage4',
      {timeout: 120000});
    await page.getByRole('button', {name: 'Open updated Stage 3', exact: true}).click();
    const response = await reportResponse;
    assert.ok(response.ok(), await response.text());
    await page.waitForURL(url => /^\/stage4-results\/[a-f0-9]{64}\/dossier\/report\.html$/.test(url.pathname));
    assert.match(await page.title(), /BGCV|Stage 3/i);
    assert.deepEqual(errors, []);
    const proof = {status: 'passed', alignment, tree, browserExport: 'browser-export.json', linkedReport: true, jobs};
    fs.writeFileSync(path.join(root, 'browser-verification.json'), JSON.stringify(proof, null, 2) + '\n');
    console.log(JSON.stringify(proof));
  } catch (error) {
    if (page) {
      await page.screenshot({path: path.join(root, 'review-error.png'), fullPage: true}).catch(() => {});
      console.error((await page.locator('[role="status"]').allTextContents()).filter(Boolean).slice(-15));
    }
    console.error(errors);
    throw error;
  } finally {
    await browser.close();
  }
}

run(process.argv[2], process.argv[3]).catch(error => {
  console.error(error.message);
  process.exitCode = 1;
});
