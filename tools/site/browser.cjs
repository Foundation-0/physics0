#!/usr/bin/env node
/* Serves docs/ under /physics0/, operates every control at several screen sizes and fails on any console message.
     node tools/site/browser.cjs [FOLDER_FOR_SCREENSHOTS]
   Needs Playwright with Chromium. */
"use strict";
const fs = require("fs"), path = require("path"), http = require("http"), { chromium } = require("playwright");
const DOCS = path.join(__dirname, "../../docs"), SHOTS = process.argv[2];
const TYPE = { ".html": "text/html; charset=utf-8", ".css": "text/css", ".js": "text/javascript", ".svg": "image/svg+xml", ".woff2": "font/woff2", ".png": "image/png", ".jpg": "image/jpeg" };
const server = http.createServer((q, r) => {
  let p = decodeURIComponent(q.url.split("?")[0]); if (!p.startsWith("/physics0/")) { r.writeHead(404); return r.end(); }
  p = path.join(DOCS, p.slice(9)); if (p.endsWith("/")) p += "index.html";
  fs.readFile(p, (e, d) => { r.writeHead(e ? 404 : 200, { "content-type": TYPE[path.extname(p)] || "text/plain" }); r.end(d); });
});
let bad = 0;

async function run(browser, url, v) {
  const log = []; let checks = 0, failed = 0; const t = (n, p, x = "") => { checks++; if (!p) failed++; if (!p || process.env.VERBOSE) log.push(`  ${p ? "ok  " : "FAIL"} ${n} ${x}`); };
  const ctx = await browser.newContext({ viewport: { width: v.w, height: v.h }, hasTouch: !!v.touch, isMobile: !!v.touch, deviceScaleFactor: v.touch ? 2 : 1, reducedMotion: v.still ? "reduce" : "no-preference" });
  const page = await ctx.newPage(), noise = [], outside = [];
  page.on("console", m => noise.push(m.text())); page.on("pageerror", e => noise.push(e.message));
  page.on("response", r => { if (r.status() >= 400) noise.push(r.status() + " " + r.url()); });
  page.on("request", r => { if (!r.url().startsWith(url)) outside.push(r.url()); });
  await page.goto(url, { waitUntil: "load" }); await page.evaluate(() => document.fonts.ready);
  const text = s => page.locator(s).innerText(), hit = s => v.touch ? page.locator(s).tap() : page.locator(s).click();
  const pixels = s => page.locator(s).evaluate(c => c.toDataURL());
  const slide = async (s, f) => { // press the track at a fraction of its length, as a person would
    await page.locator(s).scrollIntoViewIfNeeded(); const b = await page.locator(s).boundingBox(), x = b.x + 8 + (b.width - 16) * f, y = b.y + b.height / 2;
    if (v.touch) await page.touchscreen.tap(x, y); else { await page.mouse.move(b.x + b.width / 2, y); await page.mouse.down(); await page.mouse.move(x, y, { steps: 4 }); await page.mouse.up(); }
  };
  const num = s => parseFloat(s.replace(/−/g, "-").replace(/[^0-9.\-]/g, ""));

  // hero
  const a = await text("#hero-tilt-out"), h0 = await pixels("#field"); await page.waitForTimeout(900); const b = await text("#hero-tilt-out");
  if (v.still) { t("hero stays still when motion is reduced", a === b && await text("#hero-play") === "Play"); }
  else { t("hero turns", num(b) > num(a) && h0 !== await pixels("#field"), `${a} to ${b}`); await hit("#hero-play"); const c = await text("#hero-tilt-out"); await page.waitForTimeout(300); t("hero pauses", c === await text("#hero-tilt-out") && await text("#hero-play") === "Play"); }
  await slide("#hero-tilt", 1); t("hero slider", num(await text("#hero-tilt-out")) >= 88, await text("#hero-tilt-out"));
  await hit("#hero-play"); await page.waitForTimeout(400); t("hero plays again", await text("#hero-play") === "Pause"); await hit("#hero-play");

  // point charges
  for (const [id, n, two] of [["n3-triangle", 4, 3], ["n4-triangle-plus-centre", 9, 6], ["n4-eleven", 11, 7], ["n6-abk-plus-centre", 29, 17], ["n7-abk-second-pair", 44, 25], ["n5-abk-bipyramid", 24, 14]]) {
    const was = await pixels("#plate"); await hit(`[data-cfg="${id}"]`);
    t(id, await pixels("#plate") !== was && await text("#plate-two") === String(two) && await text("#plate-one") === String(n - two) && await page.locator(`[data-cfg="${id}"]`).getAttribute("aria-pressed") === "true" && await page.locator('#configs [aria-pressed="true"]').count() === 1);
    await slide("#plate-zoom", 0); t(id + " all in view when zoomed out", await text("#plate-seen") === "all " + n, await text("#plate-seen"));
    await slide("#plate-zoom", 1); t(id + " zooms in", num(await text("#plate-zoom-out")) > 5, await text("#plate-zoom-out"));
  }
  await slide("#plate-zoom", .35); const flat = await pixels("#plate"), inFlat = await text("#plate-in"); await slide("#plate-tilt", .5); const mid = await text("#plate-in"); await slide("#plate-tilt", 1); t("slice turns", num(await text("#plate-tilt-out")) === 90 && await pixels("#plate") !== flat && num(mid) < num(inFlat), `${inFlat}, ${mid}, ${await text("#plate-in")}`);
  await page.locator("#plate-tilt").focus(); await page.keyboard.press("Home"); t("slice by keyboard", await text("#plate-tilt-out") === "0°" && await pixels("#plate") === flat);

  // Bell
  await slide("#bell-s", 0); t("Bell at 2", /^1\.0/.test(await text("#bell-g")), await text("#bell-g")); await slide("#bell-s", 1); t("Bell at the quantum maximum", num(await text("#bell-g")) < .52 && await page.locator("#bell-plot .tangent").count() < 2, await text("#bell-g"));
  await page.locator("#bell-s").focus(); await page.keyboard.press("Home"); const seen = []; for (let i = 0; i < 9; i++) { await hit("#bell-next"); seen.push(await text("#bell-g")); } t("nine exact points", new Set(seen).size === 9 && seen.some(s => s.startsWith("3/5 = 0.6000")), seen.join(" | "));
  const tug = async (svg, out) => { await page.locator(svg).scrollIntoViewIfNeeded(); const was = await text(out), q = await page.locator(svg).boundingBox(); if (v.touch) await page.touchscreen.tap(q.x + q.width * .3, q.y + q.height * .5); else { await page.mouse.move(q.x + q.width * .8, q.y + q.height * .5); await page.mouse.down(); await page.mouse.move(q.x + q.width * .3, q.y + q.height * .5, { steps: 5 }); await page.mouse.up(); } t(svg + " dragged", await text(out) !== was, `${was} to ${await text(out)}`); };
  await tug("#bell-plot", "#bell-s-out");

  // magnet
  await slide("#magnet-g", .1); t("magnet below the crossing", num(await text("#magnet-gap")) > 0 && await page.locator("#lattice rect").count() === 0); await slide("#magnet-g", .7); t("magnet above the crossing", num(await text("#magnet-gap")) < 0 && await page.locator("#lattice rect").count() === 1 && /cannot be the ground state/.test(await text("#magnet-say"))); await tug("#magnet-plot", "#magnet-g-out");
  await page.locator("#magnet-g").evaluate(e => { e.value = .714; e.dispatchEvent(new Event("input")); }); const g1 = num(await text("#magnet-gap")); await page.locator("#magnet-g").focus(); await page.keyboard.press("ArrowRight"); t("crossing lies between 0.714 and 0.715", g1 > 0 && num(await text("#magnet-gap")) < 0);

  // light
  const r0 = await pixels("#rays"); await slide("#light-b", 0); t("light near", num(await text("#light-extra")) > 20 && r0 !== await pixels("#rays"), await text("#light-extra")); await slide("#light-b", 1); t("light far", num(await text("#light-extra")) < 2 && num(await text("#light-gr")) < 9, `${await text("#light-gr")} ${await text("#light-extra")}`); await tug("#light-plot", "#light-b-out");

  // observer
  await hit('#ring-presets [data-labels="00000001"]'); await slide("#ring-k", 0); t("ring slowest", await text("#ring-d") === "2/8" && await text("#ring-a") === "3/14" && await text("#ring-ks") === "7 readings"); await slide("#ring-k", 1); t("ring recovered", await text("#ring-d") === "8/8" && /full state/.test(await text("#ring-say")));
  await hit('#ring-presets [data-labels="00010111"]'); t("ring fastest", await text("#ring-ks") === "3 readings"); await hit('#ring-presets [data-labels="01010101"]'); t("ring symmetry", await text("#ring-ks") === "never" && await text("#ring-d") === "2/8");
  const node = page.locator('#ring [role="button"]').nth(2); await (v.touch ? node.tap() : node.click()); t("state pressed", await text("#ring-ks") !== "never" && await page.locator('#ring-presets [aria-pressed="true"]').count() === 0); await node.focus(); await page.keyboard.press("Space"); t("state by keyboard", await text("#ring-ks") === "never");

  // solitons
  const w0 = await pixels("#wave"); await hit("#wave-play"); await page.waitForTimeout(500); t("wave plays", await text("#wave-play") === "Pause" && w0 !== await pixels("#wave")); await hit("#wave-play"); t("wave pauses", await text("#wave-play") === "Play"); await slide("#wave-t", .9); t("wave time", num(await text("#wave-t-out")) > 0);
  for (const [k, f] of [["2", "9 and 1/9"], ["0.75", "25 and 1/25"], ["1", "9 and 1/9"]]) { await hit(`#wave-pairs [data-fast="${k}"]`); t("pair " + k, await text("#wave-factor") === f, await text("#wave-factor")); }

  // index
  t("index starts complete", await text("#found") === "40 entries"); await hit('[data-area="condensed-matter"]'); t("area filter", await text("#found") === "3 of 40 entries" && await page.locator(".area:visible").count() === 1);
  await hit('[data-area="all"]'); await page.fill("#find", "ising"); t("search", await page.locator(".area li:visible").count() === 2, await text("#found")); await page.fill("#find", "zzz"); t("nothing found is explained", /Nothing matches/.test(await text("#found"))); await page.fill("#find", ""); t("search clears", await text("#found") === "40 entries");
  for (const id of ["results", "areas", "next", "checking"]) { await page.evaluate(() => scrollTo({ top: 0, behavior: "instant" })); await hit(`nav a[href="#${id}"]`); await page.waitForFunction(i => Math.abs(document.getElementById(i).getBoundingClientRect().top) < 60 || innerHeight + scrollY >= document.documentElement.scrollHeight - 2, id, { timeout: 4000 }).catch(() => t("nav " + id, false)); }

  // layout
  const lay = await page.evaluate(() => ({
    over: document.documentElement.scrollWidth - innerWidth,
    spill: [...document.querySelectorAll("main *, header *")].filter(e => { if (e.closest("svg, pre, .scroll, [hidden], .skip, .vh, math")) return false; const b = e.getBoundingClientRect(); return b.width && (b.right > innerWidth + 1 || b.left < -1); }).map(e => e.tagName + "." + e.className).slice(0, 5),
    math: [...document.querySelectorAll("math")].filter(m => m.scrollWidth > m.clientWidth + 1 && m.clientWidth).length,
    small: [...document.querySelectorAll("button, input, nav a, .sources a")].filter(e => e.offsetParent && e.getBoundingClientRect().height < 43.5).map(e => e.id || e.textContent).slice(0, 5),
    fonts: ["National Park", "STIX Two Text", "STIX Two Math"].filter(f => ![...document.fonts].some(x => x.family.replace(/"/g, "") === f && x.status === "loaded"))
  }));
  t("nothing wider than the screen", lay.over <= 0 && !lay.spill.length, JSON.stringify(lay)); t("formulas fit", !lay.math); t("controls are at least 44 px tall", !lay.small.length, lay.small.join()); t("own typefaces load", !lay.fonts.length, lay.fonts.join());
  t("no console messages", !noise.length, noise.join("\n")); t("no outside requests", !outside.length, outside.join());
  if (SHOTS) { await page.evaluate(() => scrollTo({ top: 0, behavior: "instant" })); await page.waitForTimeout(200); await page.screenshot({ path: path.join(SHOTS, `page-${v.w}${v.still ? "-still" : ""}.png`), fullPage: true }); }
  bad += failed; console.log(log.concat(`${failed ? "FAIL" : "ok  "} ${v.w} x ${v.h}${v.touch ? ", touch" : ", mouse"}${v.still ? ", reduced motion" : ""}: ${checks - failed} of ${checks}`).join("\n")); await ctx.close();
}
server.listen(0, "127.0.0.1", async () => {
  const url = `http://127.0.0.1:${server.address().port}/physics0/`, browser = await chromium.launch();
  await Promise.all([{ w: 1440, h: 900 }, { w: 1920, h: 1080, still: true }, { w: 820, h: 1180, touch: true }, { w: 390, h: 844, touch: true }, { w: 320, h: 640, touch: true }].map(v => run(browser, url, v).catch(e => { bad++; console.log("FAIL", v.w, e.message); })));
  const ctx = await browser.newContext({ javaScriptEnabled: false }), page = await ctx.newPage(); await page.goto(url); const plain = await page.locator(".area li:visible").count() === 40 && await page.locator("noscript p").isVisible(); if (!plain) bad++; console.log(plain ? "ok   readable without JavaScript" : "FAIL without JavaScript"); await ctx.close();
  await browser.close(); server.close(); console.log(bad ? `${bad} failed` : "all passed"); process.exitCode = bad ? 1 : 0;
});
