// Draws docs/assets/card.jpg (1200x630) and docs/assets/icon-180.png. Needs Playwright with Chromium.
const path = require("path"), { pathToFileURL } = require("url"), { chromium } = require("playwright");
const here = f => pathToFileURL(path.join(__dirname, f)).href, out = f => path.join(__dirname, "../../docs/assets", f);
(async () => {
  const browser = await chromium.launch();
  const card = await browser.newPage({ viewport: { width: 1200, height: 630 }, deviceScaleFactor: 1 });
  await card.goto(here("card.html")); await card.evaluate(() => document.fonts.ready);
  await card.screenshot({ path: out("card.jpg"), type: "jpeg", quality: 93 });
  const icon = await browser.newPage({ viewport: { width: 180, height: 180 }, deviceScaleFactor: 1 });
  await icon.setContent(`<body style="margin:0;background:#08203a">${require("fs").readFileSync(out("icon.svg"), "utf8").replace("<svg", '<svg width="180" height="180" style="display:block"')}</body>`);
  await icon.screenshot({ path: out("icon-180.png") });
  await browser.close();
})();
