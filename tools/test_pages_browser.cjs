// Exercise the real generated synthetic dashboard with its packaged Three.js runtime.
const assert = require('node:assert/strict');
const path = require('node:path');
const { pathToFileURL } = require('node:url');
const { chromium } = require('playwright');

(async () => {
  const browser = await chromium.launch({
    args: ['--enable-webgl', '--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'],
  });
  try {
    const page = await browser.newPage({ viewport: { width: 1363, height: 768 } });
    const errors = [];
    page.on('pageerror', error => errors.push(error.message));
    await page.goto(pathToFileURL(path.resolve('_site/index.html')).href);
    await page.locator('#canvas3d').waitFor();
    for (const width of [1363, 850, 390, 320]) {
      await page.setViewportSize({ width, height: 844 });
      await page.waitForFunction(() => {
        const canvas = document.querySelector('#canvas3d');
        const view = document.querySelector('#viewport-container');
        return Math.abs(canvas.clientWidth - view.clientWidth) <= 1 &&
          Math.abs(canvas.clientHeight - view.clientHeight) <= 1 &&
          canvas.width >= view.clientWidth && canvas.height >= view.clientHeight;
      });
      const dimensions = await page.evaluate(() => {
        const root = document.documentElement;
        const sidebar = document.querySelector('#sidebar');
        const view = document.querySelector('#viewport-container');
        const regions = [...document.querySelectorAll('.table-scroll')];
        return {
          rootClient: root.clientWidth, rootScroll: root.scrollWidth,
          sideClient: sidebar.clientWidth, sideScroll: sidebar.scrollWidth,
          vw: view.clientWidth, vh: view.clientHeight,
          regions: regions.map(el => ({ client: el.clientWidth, scroll: el.scrollWidth, tab: el.tabIndex })),
          stacked: sidebar.getBoundingClientRect().top >= view.getBoundingClientRect().bottom - 1
        };
      });
      assert(dimensions.rootScroll <= dimensions.rootClient + 1, 'document overflow: ' + JSON.stringify(dimensions));
      assert(dimensions.sideScroll <= dimensions.sideClient + 1, 'sidebar overflow: ' + JSON.stringify(dimensions));
      assert(dimensions.vw >= 300 && dimensions.vh >= 300, 'viewport collapsed');
      assert.equal(dimensions.regions.length, 2);
      assert(dimensions.regions.every(r => r.tab === 0), 'tables must be keyboard reachable');
      if (width <= 850) assert(dimensions.stacked, 'mobile sidebar must follow viewport');
      if (width <= 390) {
        const first = page.locator('.table-scroll').first();
        await first.focus();
        await first.evaluate(el => { el.scrollLeft = el.scrollWidth; });
        assert(await first.evaluate(el => el.scrollLeft > 0), 'narrow table must scroll internally');
      }
      await page.getByLabel('CAD Wireframe Mode').check();
      await page.getByLabel('CAD Wireframe Mode').uncheck();
      const slider = page.getByRole('slider', { name: 'Point size', exact: true });
      await slider.fill('4');
      assert.equal(await page.locator('#point-size-val').textContent(), '4 px');
      await slider.fill('2.5');
      console.log('Synthetic viewer layout and controls passed at ' + width + 'px');
    }
    assert.deepEqual(errors, [], 'browser runtime errors');
  } finally {
    await browser.close();
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
