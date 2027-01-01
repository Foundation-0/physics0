#!/usr/bin/env node
/* Compares what the page computes and links to with the files in this repository.
     node tools/site/check.cjs [PATH_TO_point-charges_CHECKOUT]
   Needs Node only. browser.cjs operates the page itself. These are checks of the site, not of the research. */
"use strict";
const fs = require("fs"), path = require("path");
const ROOT = path.join(__dirname, "../.."), DOCS = path.join(ROOT, "docs"), PC = process.argv[2];
const read = f => fs.readFileSync(path.join(ROOT, f), "utf8"), json = f => JSON.parse(read(f));
globalThis.window = globalThis;
for (const f of ["data", "field", "models"]) require(path.join(DOCS, "js", f + ".js"));
const P0 = globalThis.P0;
let bad = 0;
const ok = (name, pass, note = "") => { if (!pass) bad++; console.log(`${pass ? "ok  " : "FAIL"} ${name}${note ? "  " + note : ""}`); };
const frac = s => { const [a, b = "1"] = String(s).split("/"); return Number(a) / Number(b); };
const near = (a, b, tol = 1e-12) => Math.abs(a - b) <= tol * Math.max(1, Math.abs(b));

/* Point charges: every stored equilibrium balances, with the stored index. */
for (const c of P0.charges) {
  let worst = 0, wrong = 0;
  for (const [x, y, z, k] of c.zeros) {
    const g = [0, 0, 0], H = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; let size = 0;
    for (const s of c.sites) {
      const d = [x - s[0], y - s[1], z - s[2]], r = Math.hypot(...d); size += s[3] / r ** 2;
      for (let i = 0; i < 3; i++) { g[i] -= s[3] * d[i] / r ** 3; for (let j = 0; j < 3; j++) H[i][j] += s[3] * (3 * d[i] * d[j] / r ** 5 - (i === j) / r ** 3); }
    }
    worst = Math.max(worst, Math.hypot(...g) / size);
    // V is harmonic away from the charges, so trace H = 0 and det H > 0 means two falling directions
    const det = H[0][0] * (H[1][1] * H[2][2] - H[1][2] ** 2) - H[0][1] * (H[0][1] * H[2][2] - H[1][2] * H[0][2]) + H[0][2] * (H[0][1] * H[1][2] - H[1][1] * H[0][2]);
    if ((det > 0 ? 2 : 1) !== k) wrong++;
  }
  const two = c.zeros.filter(z => z[3] === 2).length, one = c.count - two;
  ok(`${c.name}: ${c.count} equilibria`, worst < 1e-10 && !wrong && c.zeros.length === c.count && two - one === c.n - 1, `relative force ${worst.toExponential(1)}, index ${two}/${one}`);
}

/* Bell curve */
{
  const curve = json("studies/bell_di_exact_operator_sos_curve/CERTIFICATES.json").curve, B = P0.bell;
  const pts = curve.map(p => ({ s: frac(p.chsh[0]) + frac(p.chsh[1]) * Math.SQRT2, g: frac(p.guess), p }));
  const match = pts.filter(({ p }) => B.exact.some(e => e[1] === p.guess && near(e[2] ** 2, 8 - 4 * frac(p.bias) ** 2)));
  ok("Bell: nine certified points lie on the curve", curve.length === 9 && match.length === 9 && B.exact.every(e => near(B.guess(e[2]), e[3], 1e-7) && near(frac(e[1]), e[3])));
  let gap = 1, touch = 0;
  for (let s = 2.01; s < 2.82; s += .01) { const t = B.tilt(s); touch = Math.max(touch, Math.abs(B.line(s, t) - B.guess(s))); for (let q = 2; q < B.max; q += .01) gap = Math.min(gap, B.line(q, t) - B.guess(q)); }
  ok("Bell: each tilted line touches the curve and never goes below it", touch < 1e-12 && gap > -1e-12);
}

/* Shastry-Sutherland tile */
{
  const r = json("studies/quantum_magnetism_exact_tightenings/CERTIFICATES.json").results, M = P0.magnet, W = r.witnesses;
  ok("Magnet: slopes and intercepts", M.lines.every(([n, a, b]) => near(a, frac(W.lines[n].slope), 1e-15) && near(b, frac(W.lines[n].intercept), 1e-15)) && Object.values(W.lines).filter(l => l.crossing).length === M.lines.length);
  const [, a, b] = M.lines[0];
  ok("Magnet: first crossing and lower bound", near(M.first, frac(W.first_crossing), 1e-15) && near(a * M.first + b, M.dimer, 1e-14) && near(M.lower[1], frac(r.patch.lower_at_three_quarters)) && M.best(M.first - 1e-6).name === "dimer" && M.best(M.first + 1e-6).name === "3/4");
  const html = read("docs/index.html"), rows = Object.values(r.magnets).filter(m => m.margin !== "0");
  ok("Magnet: table of lowered bounds", rows.length === 10 && rows.every(m => html.includes(`>${m.old.replace("-", "−")}</td><td class="num">${m.new.replace("-", "−")}</td><td class="num">${m.margin}</td>`)));
}

/* Light bending */
{
  const g = json("studies/polarizable_vacuum_kk_de_sitter_exact_audit/CERTIFICATES.json").geometry, L = P0.light;
  ok("Light: series coefficients", ["pv", "gr"].every(k => g["deflection_" + k].every(([p, q], i) => near(L.series[k][i], p / q))));
  let worst = 0; for (const k of ["pv", "gr"]) for (const b of [60, 100, 200]) worst = Math.max(worst, Math.abs(L.ray(k, b, 4000).deflection / L.sum(k, b) - 1));
  ok("Light: integral agrees with the series far out", worst < 1e-7, `worst ${worst.toExponential(1)}`);
  // Darwin's strong-field limit for Schwarzschild fixes the near end independently
  const b = L.critical.gr * 1.002, strong = -Math.log(b / L.critical.gr - 1) + Math.log(216 * (7 - 4 * Math.sqrt(3))) - Math.PI, got = L.ray("gr", b, 200000).deflection;
  ok("Light: strong-field limit for Schwarzschild", Math.abs(got - strong) < .01, `${got.toFixed(4)} and ${strong.toFixed(4)} radians`);
  const coarse = Math.max(...["pv", "gr"].map(k => Math.abs(L.ray(k, 5.5).deflection - L.ray(k, 5.5, 40000).deflection))) * 180 / Math.PI;
  ok("Light: drawn step is fine enough at b = 5.5", coarse < .005, `error ${coarse.toExponential(1)} degrees`);
}

/* Observer on a ring of eight states */
{
  const O = P0.observer, at = s => O.study([...s].map(Number), 1).kstar; let good = true, mono = true;
  for (let m = 1; m < 255; m++) {
    const l = Array.from({ length: 8 }, (_, i) => m >> i & 1), r = O.study(l, 1); if (r.kstar !== null && (r.kstar < 3 || r.kstar > 7)) good = false;
    const sym = [1, 2, 4].some(p => l.every((v, i) => v === l[(i + p) % 8])); if (sym !== (r.kstar === null)) good = false;
    let last = 1; for (let k = 1; k <= 8; k++) { const a = O.study(l, k).ambiguity; if (a > last + 1e-12) mono = false; last = a; }
  }
  ok("Observer: all 254 labellings obey 3 <= k* <= 7, or have a symmetry", good && mono);
  ok("Observer: presets reach 7, 3 and never", at("00000001") === 7 && at("00010111") === 3 && at("01010101") === null);
}

/* KdV solitons */
{
  const rows = read("certs/fluids-plasma/hydrodynamics-shallow-water-kdv/data/waves.jsonl").trim().split("\n").map(JSON.parse).filter(r => r.kind === "pair"), K = P0.kdv;
  ok("KdV: 28 certified shift factors", rows.length === 28 && rows.every(r => { const a = frac(r.fast), b = frac(r.slow), [f, s] = K.shift(a, b); return near(Math.exp(2 * a * f), frac(r.fast_shift_exp), 1e-10) && near(Math.exp(2 * b * s), frac(r.slow_shift_exp), 1e-10); }));
  const shown = [[1, .5], [.75, .5], [2, 1]];
  ok("KdV: the three pairs shown are certified pairs", shown.every(([a, b]) => rows.some(r => frac(r.fast) === a && frac(r.slow) === b)));
  const h = .01, D = (f, x) => (f(x + h) - f(x - h)) / 2 / h; let res = 0, far = 0;
  for (const [a, b] of shown.slice(0, 2)) {
    for (let x = -4; x <= 4; x += .5) for (const t of [-.3, 0, .4]) { const u = q => K.u(q, t, a, b); res = Math.max(res, Math.abs(D(q => K.u(x, q, a, b), t) + 6 * u(x) * D(u, x) + (u(x + 2 * h) - 2 * u(x + h) + 2 * u(x - h) - u(x - 2 * h)) / 2 / h ** 3)); }
    const [f, s] = K.shift(a, b), T = 40; // long before and after, the pair is two displaced solitons
    for (const sg of [-1, 1]) for (const k of [a, b]) for (let d = -2; d <= 2; d += .25) { const x = 4 * k * k * sg * T + sg * (k === a ? f : s) / 2 + d; far = Math.max(far, Math.abs(K.u(x, sg * T, a, b) - K.alone(x, sg * T, k, sg * (k === a ? f : s) / 2))); }
  }
  ok("KdV: the drawn wave solves the equation and has the stated shifts", res < .02 && far < 1e-9, `residual ${res.toExponential(1)}, far field ${far.toExponential(1)}`);
}

/* The page: links, relative paths, index coverage, share card */
{
  const html = read("docs/index.html"), links = [...html.matchAll(/(?:href|src)="([^"]+)"/g)].map(m => m[1]), ids = new Set([...html.matchAll(/ id="([^"]+)"/g)].map(m => m[1]));
  const local = links.filter(l => !/^(https?:|#)/.test(l)), own = links.map(l => l.match(/^https:\/\/github\.com\/Foundation-0\/physics0\/(?:blob|tree)\/main\/([^#]+)/)).filter(Boolean).map(m => m[1]);
  ok(`Page: ${local.length} relative files exist`, local.every(l => !l.startsWith("/") && fs.existsSync(path.join(DOCS, l))));
  ok("Page: anchors exist and ids are unique", links.filter(l => l[0] === "#").every(l => ids.has(l.slice(1))) && ids.size === [...html.matchAll(/ id="/g)].length);
  const lost = own.filter(l => !fs.existsSync(path.join(ROOT, l))); ok(`Page: ${own.length} links into this repository resolve`, !lost.length, lost.join(" "));
  if (PC) { const pc = links.map(l => l.match(/Foundation-0\/point-charges\/blob\/main\/([^#]+)/)).filter(Boolean).map(m => m[1]); ok(`Page: ${pc.length} links into point-charges resolve`, pc.every(l => fs.existsSync(path.join(PC, l)))); }
  const dirs = f => fs.readdirSync(path.join(ROOT, f), { withFileTypes: true }).filter(d => d.isDirectory()).map(d => `${f}/${d.name}`);
  const want = [...dirs("studies"), ...dirs("certs").flatMap(dirs)].filter(d => fs.existsSync(path.join(ROOT, d, "README.md"))), area = html.slice(html.indexOf('id="areas"'), html.indexOf('id="next"'));
  const missing = want.filter(d => !area.includes(`/main/${d}/README.md"`)); ok(`Page: the index lists all ${want.length} studies and suites`, !missing.length, missing.join(" "));
  const meta = k => (html.match(new RegExp(`<meta (?:property|name)="${k}" content="([^"]*)"`)) || [])[1], base = "https://foundation-0.github.io/physics0/";
  const img = meta("og:image"), file = path.join(DOCS, img.replace(base, "")), b = fs.readFileSync(file); let i = 2, size; while (!size) { const len = b.readUInt16BE(i + 2); if (b[i + 1] >= 0xc0 && b[i + 1] <= 0xc2) size = [b.readUInt16BE(i + 7), b.readUInt16BE(i + 5)]; i += 2 + len; }
  ok("Card: 1200 x 630 and described truthfully", size.join() === "1200,630" && meta("og:image:width") === "1200" && meta("og:image:height") === "630" && meta("og:image:type") === "image/jpeg" && img === meta("twitter:image") && meta("twitter:card") === "summary_large_image" && meta("og:url") === base && ["og:title", "og:description", "og:image:alt", "twitter:title", "twitter:description", "twitter:image:alt", "description"].every(k => meta(k)), `${(b.length / 1024).toFixed(0)} KB`);
}
console.log(bad ? `${bad} failed` : "all passed"); process.exit(bad ? 1 : 0);
