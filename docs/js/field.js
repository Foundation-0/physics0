/* Equipotentials of point charges, drawn from exact certificate data.
   V(p) - V(0) is summed in a form without cancellation, so the picture holds at every zoom. */
(function () {
  "use strict";
  const P0 = window.P0 = window.P0 || {};
  const RATIO = 1.5, LOGR = Math.log(RATIO);

  /* Potential relative to the centre. A charge at the centre contributes its full q/r. */
  P0.potential = function (sites, x, y, z) {
    let sum = 0;
    const p2 = x * x + y * y + z * z;
    for (const s of sites) {
      const R2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
      if (R2 === 0) { sum += s[3] / Math.sqrt(p2); continue; }
      const d = 2 * (x * s[0] + y * s[1] + z * s[2]) - p2; // |s|^2 - |p - s|^2
      const R = Math.sqrt(R2), r = Math.sqrt(R2 - d);
      sum += s[3] * d / (r * R * (r + R));
    }
    return sum;
  };

  P0.plane = function (tilt) {
    const c = Math.cos(tilt), s = Math.sin(tilt);
    return { u: [1, 0, 0], v: [0, c, s], w: [0, -s, c] };
  };
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

  /* view: {cfg, half, tilt, cx, cy, cell, points, labels}
     half is the half-height of the view in the length unit of the certificate. */
  P0.drawField = function (canvas, view) {
    const box = canvas.getBoundingClientRect();
    const W = Math.round(box.width), H = Math.round(box.height);
    if (W < 2 || H < 2) return null;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    }
    const g = canvas.getContext("2d");
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, W, H);

    const { cfg, half, tilt } = view;
    const span = Math.min(H, view.span || H);
    const px = span / 2 / half;                      // pixels per length unit
    const X0 = W * (view.cx ?? .5), Y0 = H * (view.cy ?? .5);
    const { u, v, w } = P0.plane(tilt);
    const cell = view.cell || 5;
    const nx = Math.ceil(W / cell) + 1, ny = Math.ceil(H / cell) + 1;
    const val = new Float64Array(nx * ny);
    for (let j = 0, k = 0; j < ny; j++) {
      const b = (Y0 - j * cell) / px;
      for (let i = 0; i < nx; i++, k++) {
        const a = (i * cell - X0) / px;
        val[k] = P0.potential(cfg.sites, a * u[0] + b * v[0], a * u[1] + b * v[1], a * u[2] + b * v[2]);
      }
    }

    // Charges and equilibria in plane coordinates.
    const place = p => ({ x: X0 + dot(p, u) * px, y: Y0 - dot(p, v) * px, off: dot(p, w) * px, p });
    const charges = cfg.sites.map(s => ({ ...place(s), q: s[3] }));
    const zeros = cfg.zeros.map(z => ({ ...place(z), index: z[3] }));
    for (const z of zeros) z.inPlane = Math.abs(z.off) < .75;

    // Level sets: fixed geometric ladder on both sides of the central value.
    const cells = (nx - 1) * (ny - 1);
    const sample = [];
    for (let k = 0; k < val.length; k += Math.max(1, Math.floor(val.length / 400))) sample.push(Math.abs(val[k]));
    sample.sort((a, b) => a - b);
    const typical = sample[sample.length >> 1] || 1;
    const kLow = Math.floor(Math.log(typical) / LOGR) - 8;
    const floor = Math.exp(kLow * LOGR);
    const rung = t => { // monotone index of a value on the ladder
      const m = Math.abs(t);
      if (m <= floor) return 0;
      return Math.sign(t) * (Math.log(m / floor) / LOGR);
    };
    const level = k => k > 0 ? floor * Math.pow(RATIO, k) : -floor * Math.pow(RATIO, -k);

    const paths = { high: new Path2D(), low: new Path2D(), fineHigh: new Path2D(), fineLow: new Path2D() };
    const trace = (path, i, j, L, a, b, c, d) => {
      const x = i * cell, y = j * cell, pts = [];
      if ((a < L) !== (b < L)) pts.push(x + cell * (L - a) / (b - a), y);
      if ((b < L) !== (c < L)) pts.push(x + cell, y + cell * (L - b) / (c - b));
      if ((d < L) !== (c < L)) pts.push(x + cell * (L - d) / (c - d), y + cell);
      if ((a < L) !== (d < L)) pts.push(x, y + cell * (L - a) / (d - a));
      if (pts.length === 4) { path.moveTo(pts[0], pts[1]); path.lineTo(pts[2], pts[3]); }
      else if (pts.length === 8) { // saddle inside the cell: the mean decides the pairing
        const mid = (a + b + c + d) / 4, same = (mid < L) === (a < L);
        const o = same ? [0, 1, 2, 3] : [3, 0, 1, 2];
        for (let t = 0; t < 4; t += 2) {
          path.moveTo(pts[2 * o[t]], pts[2 * o[t] + 1]); path.lineTo(pts[2 * o[t + 1]], pts[2 * o[t + 1] + 1]);
        }
      }
    };
    const crit = [];
    if (view.critical !== false) {
      for (const z of zeros) if (z.inPlane) {
        const t = P0.potential(cfg.sites, z.p[0], z.p[1], z.p[2]);
        if (!crit.some(c => Math.abs(c - t) < 1e-9 * Math.abs(typical) + 1e-7 * Math.abs(t))) crit.push(t);
      }
    }
    const critical = new Path2D();
    for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
      const k = j * nx + i, a = val[k], b = val[k + 1], d = val[k + nx], c = val[k + nx + 1];
      const lo = Math.min(a, b, c, d), hi = Math.max(a, b, c, d);
      if (!isFinite(hi)) continue;
      const from = Math.ceil(rung(lo)), to = Math.floor(rung(hi));
      const crowded = to - from > 4; // steep cells keep only the outer rungs
      if (to - from < 40) for (let q = from; q <= to; q++) {
        if (q === 0 || (crowded && Math.abs(q) < Math.max(Math.abs(from), Math.abs(to)) - 2)) continue;
        const L = level(q);
        if (L < lo || L >= hi) continue;
        const major = Math.abs(q + kLow) % 2 === 0;
        trace(q > 0 ? (major ? paths.high : paths.fineHigh) : (major ? paths.low : paths.fineLow), i, j, L, a, b, c, d);
      }
      for (const L of crit) if (L > lo && L <= hi) trace(critical, i, j, L, a, b, c, d);
    }
    g.lineJoin = g.lineCap = "round";
    const ink = view.ink || 1;
    const stroke = (p, color, width) => { g.strokeStyle = color; g.lineWidth = width; g.stroke(p); };
    stroke(paths.fineLow, `rgba(122,178,226,${.34 * ink})`, .8);
    stroke(paths.low, `rgba(140,194,238,${.55 * ink})`, 1);
    stroke(paths.fineHigh, `rgba(206,230,250,${.42 * ink})`, .8);
    stroke(paths.high, `rgba(226,241,253,${.74 * ink})`, 1.1);
    stroke(critical, `rgba(255,184,46,${.9 * ink})`, 1.3);

    // Charges: open discs with a plus sign. Only those lying in the slice are solid.
    for (const c of charges) {
      const near = Math.abs(c.off) < 1, R = view.chargeR || 9;
      g.globalAlpha = near ? 1 : .38;
      g.beginPath(); g.arc(c.x, c.y, R, 0, 7); g.fillStyle = "#08203a"; g.fill();
      g.strokeStyle = "#eef6fd"; g.lineWidth = 1.5; g.stroke();
      g.beginPath(); g.moveTo(c.x - R * .5, c.y); g.lineTo(c.x + R * .5, c.y);
      g.moveTo(c.x, c.y - R * .5); g.lineTo(c.x, c.y + R * .5); g.stroke();
    }
    // Equilibria: filled disc for index 2, open diamond for index 1.
    const r = view.pointR || 5;
    zeros.sort((a, b) => a.inPlane - b.inPlane);
    for (const z of zeros) {
      g.globalAlpha = z.inPlane ? 1 : .68;
      const s = z.inPlane ? r : r * .72;
      g.beginPath();
      if (z.index === 2) g.arc(z.x, z.y, s, 0, 7);
      else { const t = s * 1.35; g.moveTo(z.x, z.y - t); g.lineTo(z.x + t, z.y); g.lineTo(z.x, z.y + t); g.lineTo(z.x - t, z.y); g.closePath(); }
      if (z.index === 2) { g.fillStyle = "#ffb82e"; g.fill(); g.strokeStyle = "#08203a"; g.lineWidth = 1.5; g.stroke(); }
      else { g.fillStyle = "#08203a"; g.fill(); g.strokeStyle = "#ffb82e"; g.lineWidth = 1.9; g.stroke(); }
    }
    g.globalAlpha = 1;

    if (view.scaleBar) {
      const want = Math.min(120, W * .25) / px, e = Math.pow(10, Math.floor(Math.log10(want)));
      const len = want >= 5 * e ? 5 * e : want >= 2 * e ? 2 * e : e, L = len * px;
      const x = W - 18 - L, y = H - 18;
      g.strokeStyle = "#eef6fd"; g.lineWidth = 1.5; g.beginPath();
      g.moveTo(x, y - 5); g.lineTo(x, y); g.lineTo(x + L, y); g.lineTo(x + L, y - 5); g.stroke();
      const text = (len >= .01 ? String(+len.toPrecision(1)) : len.toExponential(0).replace("e-", " × 10⁻").replace(/\d+$/, m => [...m].map(d => "⁰¹²³⁴⁵⁶⁷⁸⁹"[d]).join(""))) + (len === 1 ? " unit" : " units");
      g.font = '500 14px "National Park", sans-serif'; g.textAlign = "right";
      g.lineWidth = 4; g.strokeStyle = "#08203a"; g.strokeText(text, x + L, y - 10); g.fillStyle = "#eef6fd"; g.fillText(text, x + L, y - 10);
    }
    const seen = zeros.filter(z => z.x > 0 && z.x < W && z.y > 0 && z.y < H);
    return { shown: seen.length, inPlane: seen.filter(z => z.inPlane).length, cells };
  };
})();
