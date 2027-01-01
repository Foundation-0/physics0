/* Six instruments. Each one redraws from its controls and nothing else. */
(function () {
  "use strict";
  const P0 = window.P0, $ = (s, r = document) => r.querySelector(s), $$ = (s, r = document) => [...r.querySelectorAll(s)];
  const NS = "http://www.w3.org/2000/svg";
  const still = matchMedia("(prefers-reduced-motion: reduce)");
  const C = { ink: "#eef6fd", soft: "#bdd5ea", rule: "#2b5580", edge: "#4a7aa8", sodium: "#ffb82e", sky: "#8fc7f2", well: "#08203a" };
  const fix = (x, d) => (Math.abs(x) < .5 * 10 ** -d ? 0 : x).toFixed(d).replace("-", "−");
  const set = (id, text) => { const e = document.getElementById(id); if (e && e.textContent !== text) e.textContent = text; };

  const el = (name, at = {}, text) => {
    const e = document.createElementNS(NS, name);
    for (const k in at) e.setAttribute(k, at[k]);
    if (text != null) e.textContent = text;
    return e;
  };
  /* Redraw when the element changes width, and once at the start. */
  const onSize = (node, draw) => { let w = 0; new ResizeObserver(([e]) => { const n = Math.round(e.contentRect.width); if (n !== w && n > 0) { w = n; draw(); } }).observe(node); };

  /* Small plot frame: linear axes, ticks, titles with units. Returns scales and a group. */
  function frame(svg, { h, x, y, xt, yt, xl, yl, left = 52, xf = String, yf = String }) {
    const W = Math.max(260, svg.parentNode.clientWidth ? svg.getBoundingClientRect().width || 400 : 400), H = h;
    svg.setAttribute("viewBox", `0 0 ${W} ${H}`); svg.replaceChildren();
    const m = { l: left, r: 14, t: 30, b: 46 };
    const sx = v => m.l + (v - x[0]) / (x[1] - x[0]) * (W - m.l - m.r), sy = v => H - m.b - (v - y[0]) / (y[1] - y[0]) * (H - m.t - m.b);
    for (const v of yt) { svg.append(el("line", { x1: m.l, x2: W - m.r, y1: sy(v), y2: sy(v), stroke: C.rule, "stroke-width": 1 }), el("text", { x: m.l - 9, y: sy(v) + 5, "text-anchor": "end" }, yf(v))); }
    for (const v of xt) svg.append(el("line", { x1: sx(v), x2: sx(v), y1: H - m.b, y2: H - m.b + 6, stroke: C.edge }), el("text", { x: sx(v), y: H - m.b + 22, "text-anchor": "middle" }, xf(v)));
    svg.append(el("line", { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: C.edge }));
    svg.append(el("text", { x: 0, y: 14 }, yl), el("text", { x: W - m.r, y: H - 4, "text-anchor": "end" }, xl));
    return { sx, sy, W, H, m, back: px => x[0] + (px - m.l) / (W - m.l - m.r) * (x[1] - x[0]) };
  }
  const line = (f, a, b, sx, sy, n = 160) => { let d = ""; for (let i = 0; i <= n; i++) { const x = a + (b - a) * i / n; d += (i ? "L" : "M") + sx(x).toFixed(2) + " " + sy(f(x)).toFixed(2); } return d; };
  /* Dragging on a plot moves its slider. */
  const drag = (svg, input, get) => {
    const move = e => { const b = svg.getBoundingClientRect(), s = svg.viewBox.baseVal.width / b.width; input.value = get((e.clientX - b.left) * s); input.dispatchEvent(new Event("input", { bubbles: true })); };
    svg.addEventListener("pointerdown", e => { svg.setPointerCapture(e.pointerId); move(e); });
    svg.addEventListener("pointermove", e => { if (svg.hasPointerCapture(e.pointerId)) move(e); });
  };
  const press = (group, button) => $$("button", group).forEach(b => b.setAttribute("aria-pressed", String(b === button)));

  /* ---------------------------------------------------------------- hero */
  (function hero() {
    const box = $(".hero"), canvas = $("#field"), tilt = $("#hero-tilt"), play = $("#hero-play");
    const cfg = P0.charges.find(c => c.name === "n5-abk-bipyramid");
    let running = false, visible = true, raf = 0, last = 0, phase = 0;
    const draw = () => {
      const narrow = innerWidth <= 680, deg = +tilt.value;
      P0.drawField(canvas, {
        cfg, half: narrow ? .6 : .64, tilt: deg * Math.PI / 180, span: narrow ? innerWidth * 1.02 : undefined,
        cx: narrow ? .54 : innerWidth < 1100 ? .7 : .67, cy: narrow ? .29 : .47, cell: running ? 5 : 4,
        pointR: narrow ? 4.5 : 6, chargeR: narrow ? 9 : 12
      });
      set("hero-tilt-out", Math.round(deg) + "°"); tilt.setAttribute("aria-valuetext", Math.round(deg) + " degrees from the plane of the triangle");
    };
    const tick = now => {
      raf = 0; if (!running || !visible) return;
      if (now - last > 40) {
        phase += Math.min(now - last, 100) / 1000 * .19; last = now;
        tilt.value = 45 - 45 * Math.cos(phase); draw();
      }
      raf = requestAnimationFrame(tick);
    };
    const go = on => {
      running = on; play.textContent = on ? "Pause" : "Play";
      if (on) { phase = Math.acos(Math.max(-1, Math.min(1, 1 - tilt.value / 45))); last = performance.now(); raf = raf || requestAnimationFrame(tick); } else draw();
    };
    play.addEventListener("click", () => go(!running));
    tilt.addEventListener("input", () => { if (running) go(false); else draw(); });
    new IntersectionObserver(([e]) => { visible = e.isIntersecting; if (visible && running && !raf) { last = performance.now(); raf = requestAnimationFrame(tick); } }).observe(box);
    new ResizeObserver(draw).observe(canvas);
    go(!still.matches);
    still.addEventListener?.("change", () => still.matches && go(false));
  })();

  /* ---------------------------------------------------------------- point charges */
  (function plate() {
    const canvas = $("#plate"), group = $("#configs"), zoom = $("#plate-zoom"), tilt = $("#plate-tilt");
    // closest useful view of each arrangement, as a power of ten of the half-height
    const near = { "n3-triangle": -.3, "n4-triangle-plus-centre": -.9, "n4-eleven": -2, "n5-abk-bipyramid": -1.3, "n6-abk-plus-centre": -3.6, "n7-abk-second-pair": -3.9 };
    const far = { "n4-eleven": .05 }, start = { "n3-triangle": .5, "n4-triangle-plus-centre": .05, "n4-eleven": -1.5, "n5-abk-bipyramid": -.2, "n6-abk-plus-centre": -.2, "n7-abk-second-pair": -.2 };
    const note = {
      "n3-triangle": "Three equal charges at the corners of a triangle. All four equilibria lie in the plane of the triangle.",
      "n4-triangle-plus-centre": "A charge of 1/1024 sits at the centre of the triangle. All nine equilibria lie in the plane.",
      "n4-eleven": "Four unequal charges on a skew tetrahedron. The eleven equilibria huddle near one spot, and the slice passes closest to all of them.",
      "n5-abk-bipyramid": "Two charges of 541/131072 sit above and below the centre. Turn the slice to 90° to bring them into view.",
      "n6-abk-plus-centre": "A sixth charge of 2⁻⁴⁴ at the centre adds a tiny ring of equilibria. Zoom all the way in to find it.",
      "n7-abk-second-pair": "A second, much smaller pair of charges repeats the trick inside the first. Zoom in to find the new cluster."
    };
    let cfg;
    const draw = () => {
      const lo = near[cfg.name], hi = far[cfg.name] ?? .5, e = hi + (lo - hi) * zoom.value / 1000, half = 10 ** e, deg = +tilt.value;
      const r = P0.drawField(canvas, { cfg, half, tilt: deg * Math.PI / 180, cell: canvas.clientWidth > 700 ? 4 : 3.5, pointR: 6, chargeR: 10, scaleBar: true });
      const times = 10 ** (hi - e), z = times < 10 ? times.toFixed(1) : String(+times.toPrecision(2)).replace(/\B(?=(\d{3})+$)/g, ",");
      set("plate-zoom-out", "×" + z); zoom.setAttribute("aria-valuetext", "magnified " + z + " times");
      set("plate-tilt-out", Math.round(deg) + "°"); tilt.setAttribute("aria-valuetext", Math.round(deg) + " degrees");
      if (r) set("plate-seen", r.shown === cfg.count ? "all " + cfg.count : r.shown + " of " + cfg.count);
      set("plate-in", r ? String(r.inPlane) : "");
    };
    const pick = b => {
      cfg = P0.charges.find(c => c.name === b.dataset.cfg); press(group, b);
      const lo = near[cfg.name], hi = far[cfg.name] ?? .5;
      zoom.value = Math.round((start[cfg.name] - hi) / (lo - hi) * 1000); tilt.value = 0;
      const ones = cfg.zeros.filter(z => z[3] === 1).length;
      set("plate-one", String(ones)); set("plate-two", String(cfg.count - ones)); set("plate-note", note[cfg.name]);
      canvas.setAttribute("aria-label", `Equipotential lines of ${cfg.n} positive charges with their ${cfg.count} equilibria marked. ${note[cfg.name]}`);
      draw();
    };
    $$("button", group).forEach(b => b.addEventListener("click", () => pick(b)));
    zoom.addEventListener("input", draw); tilt.addEventListener("input", draw);
    pick($('[data-cfg="n5-abk-bipyramid"]', group)); new ResizeObserver(draw).observe(canvas);
  })();

  /* ---------------------------------------------------------------- CHSH */
  (function bell() {
    const svg = $("#bell-plot"), s = $("#bell-s"), next = $("#bell-next"), B = P0.bell;
    let exact = null;
    const value = () => exact ? exact[2] : Math.min(B.max, +s.value);
    const draw = () => {
      const v = value(), tau = B.tilt(v), G = B.guess(v);
      const f = frame(svg, { h: 330, x: [2, 2.86], y: [.45, 1.02], xt: [2, 2.2, 2.4, 2.6, B.max], yt: [.5, .6, .7, .8, .9, 1], xl: "CHSH score s (no units)", yl: "Eve’s best chance of a right guess", xf: x => x === B.max ? "2√2" : x.toFixed(1), yf: y => y.toFixed(1) });
      svg.append(el("path", { d: line(B.guess, 2, B.max, f.sx, f.sy, 400) + `L${f.sx(B.max)} ${f.sy(1.02)}L${f.sx(2)} ${f.sy(1.02)}Z`, fill: C.rule, opacity: .38 }));
      svg.append(el("text", { x: f.sx(2.85), y: f.sy(.955), "text-anchor": "end" }, "ruled out"));
      if (tau > 1e-4) {
        const at = y => Math.sqrt(8 + 2 * tau * tau) - tau * (2 * y - 1);
        const x1 = Math.max(2, at(1.02)), x2 = Math.min(2.86, at(.45));
        svg.append(el("line", { x1: f.sx(x1), y1: f.sy(B.line(x1, tau)), x2: f.sx(x2), y2: f.sy(B.line(x2, tau)), stroke: C.sky, "stroke-width": 2, "stroke-dasharray": "7 5", class: "tangent" }));
      }
      svg.append(el("path", { d: line(B.guess, 2, B.max, f.sx, f.sy, 400), fill: "none", stroke: C.ink, "stroke-width": 2.5 }));
      for (const p of B.exact) svg.append(el("circle", { cx: f.sx(p[2]), cy: f.sy(p[3]), r: 4.5, fill: C.well, stroke: C.ink, "stroke-width": 1.8 }));
      svg.append(el("circle", { cx: f.sx(v), cy: f.sy(G), r: 8, fill: C.sodium, stroke: C.well, "stroke-width": 2 }));
      set("bell-s-out", exact ? exact[0] : v.toFixed(3)); set("bell-g", exact && exact[1] !== "1" ? `${exact[1]} = ${G.toFixed(4)}` : G.toFixed(4)); set("bell-tau", tau.toFixed(3));
      s.setAttribute("aria-valuetext", `score ${v.toFixed(3)}, guess at most ${G.toFixed(3)}`);
      set("bell-say", v < 2.0005 ? "At a score of 2, shared instructions explain everything. Eve may know the outcome for certain."
        : v > B.max - .0005 ? "At the quantum maximum the outcome is a fair coin to Eve. No tilt is needed in the limit."
          : `At this score Eve is right at most ${(100 * G).toFixed(1)}% of the time. The dashed line is the single inequality, with tilt τ = ${tau.toFixed(2)}, that proves it here.`);
    };
    s.addEventListener("input", () => { exact = null; draw(); });
    next.addEventListener("click", () => { const v = value(); exact = B.exact.find(p => p[2] > v + 1e-9) || B.exact[0]; s.value = exact[2]; draw(); });
    drag(svg, s, px => { const W = svg.viewBox.baseVal.width; return 2 + (px - 52) / (W - 66) * .86; }); onSize(svg, draw);
  })();

  /* ---------------------------------------------------------------- magnet */
  (function magnet() {
    const svg = $("#magnet-plot"), lat = $("#lattice"), g = $("#magnet-g"), M = P0.magnet;
    const site = (x, y) => [20 + x * 46, 20 + (5 - y) * 46];
    const draw = () => {
      const v = +g.value, best = M.best(v), past = v > M.first;
      const f = frame(svg, { h: 320, x: [.6, 1], y: [-.55, -.35], xt: [.6, .7, .8, .9, 1], yt: [-.55, -.5, -.45, -.4, -.35], xl: "coupling g (edge bond / dimer bond)", yl: "energy per spin, in units of the dimer bond", left: 56, xf: x => x.toFixed(1), yf: y => fix(y, 2) });
      const clip = el("clipPath", { id: "magnet-clip" }), plot = el("g", { "clip-path": "url(#magnet-clip)" });
      clip.append(el("rect", { x: f.m.l, y: f.m.t, width: f.W - f.m.l - f.m.r, height: f.H - f.m.t - f.m.b })); svg.append(clip, plot);
      M.lines.slice(1).forEach(([, a, b]) => plot.append(el("path", { d: line(x => a * x + b, .6, 1, f.sx, f.sy, 1), stroke: C.edge, "stroke-width": 1.2, fill: "none" })));
      const [, a, b] = M.lines[0];
      plot.append(el("path", { d: line(x => a * x + b, .6, 1, f.sx, f.sy, 1), stroke: C.sodium, "stroke-width": 2.5, fill: "none" }));
      svg.append(el("path", { d: line(() => M.dimer, .6, 1, f.sx, f.sy, 1), stroke: C.ink, "stroke-width": 2.5, fill: "none" }));
      svg.append(el("text", { x: f.sx(.995), y: f.sy(M.dimer) - 9, "text-anchor": "end", class: "big" }, "dimers"), el("text", { x: f.sx(.87), y: f.sy(a * .87 + b) - 12, class: "big" }, "16-spin tile"));
      svg.append(el("line", { x1: f.sx(.75), x2: f.sx(.75), y1: f.sy(a * .75 + b), y2: f.sy(M.lower[1]), stroke: C.sky, "stroke-width": 3 }), el("line", { x1: f.sx(.75) - 7, x2: f.sx(.75) + 7, y1: f.sy(M.lower[1]), y2: f.sy(M.lower[1]), stroke: C.sky, "stroke-width": 3 }), el("text", { x: f.sx(.75), y: f.sy(M.lower[1]) + 20, "text-anchor": "middle" }, "proved floor"));
      svg.append(el("line", { x1: f.sx(v), x2: f.sx(v), y1: f.m.t, y2: f.H - f.m.b, stroke: C.soft, "stroke-width": 1, "stroke-dasharray": "3 4" }), el("circle", { cx: f.sx(v), cy: f.sy(best.e), r: 7.5, fill: C.sodium, stroke: C.well, "stroke-width": 2 }));

      lat.replaceChildren();
      const bond = (p, q, on) => { const [x1, y1] = site(...p), [x2, y2] = site(...q); lat.append(el("line", { x1, y1, x2, y2, stroke: on === "d" ? (past ? C.soft : C.ink) : C.edge, "stroke-width": on === "d" ? (past ? 2 : 6) : 1 + 2.2 * (v - .6) / .4, "stroke-linecap": "round", opacity: on === "x" ? .9 : 1 })); };
      if (past) { const [x, y] = site(1, 3); lat.append(el("rect", { x: x - 15, y: y - 15, width: 3 * 46 + 30, height: 3 * 46 + 30, rx: 5, fill: "none", stroke: C.sodium, "stroke-width": 2.5 })); }
      for (let x = 0; x < 6; x++) for (let y = 0; y < 6; y++) { if (x < 5) bond([x, y], [x + 1, y], "x"); if (y < 5) bond([x, y], [x, y + 1], "x"); }
      for (let x = 0; x < 5; x++) for (let y = 0; y < 5; y++) { if (x % 2 === 0 && y % 2 === 0) bond([x, y], [x + 1, y + 1], "d"); if (x % 2 && y % 2) bond([x + 1, y], [x, y + 1], "d"); }
      for (let x = 0; x < 6; x++) for (let y = 0; y < 6; y++) { const [cx, cy] = site(x, y), inTile = past && x >= 1 && x <= 4 && y <= 3; lat.append(el("circle", { cx, cy, r: 6, fill: inTile ? C.sodium : C.well, stroke: inTile ? C.well : C.ink, "stroke-width": 1.8 })); }
      lat.setAttribute("aria-label", past ? "Square lattice with diagonal dimers. A repeating block of sixteen spins is outlined." : "Square lattice with diagonal dimers drawn heavily. Each dimer holds one singlet pair.");
      set("magnet-g-out", v.toFixed(3)); set("magnet-e", fix(a * v + b, 5)); set("magnet-gap", fix(a * v + b - M.dimer, 5));
      g.setAttribute("aria-valuetext", `coupling ${v.toFixed(3)}, ${past ? "the tile has lower energy" : "the dimer state has lower energy"}`);
      set("magnet-say", past ? "The 16-spin tile already has less energy than the dimers, so the dimer state cannot be the ground state at this coupling." : "The dimers have less energy than every tile supplied here. That leaves the true ground state undecided.");
    };
    g.addEventListener("input", draw); drag(svg, g, px => { const W = svg.viewBox.baseVal.width; return .6 + (px - 56) / (W - 70) * .4; }); onSize(svg, draw);
  })();

  /* ---------------------------------------------------------------- light bending */
  (function light() {
    const canvas = $("#rays"), svg = $("#light-plot"), b = $("#light-b"), L = P0.light;
    const grid = []; for (let i = 0; i <= 61; i++) { const x = i < 15 ? 5.5 + i / 10 : 7 + (i - 15) / 2; grid.push([x, L.ray("pv", x, 500).deflection, L.ray("gr", x, 500).deflection]); }
    const deg = r => r * 180 / Math.PI;
    const draw = () => {
      const v = +b.value, pv = L.ray("pv", v), gr = L.ray("gr", v);
      // rays
      const box = canvas.getBoundingClientRect(), W = box.width, H = box.height, d = Math.min(devicePixelRatio || 1, 2);
      canvas.width = W * d; canvas.height = H * d; const g = canvas.getContext("2d"); g.setTransform(d, 0, 0, d, 0, 0);
      const half = Math.max(12, v * 1.25), px = H / 2 / half, X = W * .46, Y = H * .5;
      g.strokeStyle = C.rule; g.lineWidth = 1; g.beginPath(); g.moveTo(0, Y - v * px); g.lineTo(W, Y - v * px); g.stroke();
      const path = (ray, color, dash) => {
        // closest approach sits at angle pi/2 + deflection/2 measured so that the ray arrives along +x
        const mid = Math.PI / 2 - ray.deflection / 2, pts = [];
        for (let i = ray.points.length - 1; i >= 0; i--) { const [r, a] = ray.points[i]; pts.push([r, mid + a]); }
        for (const [r, a] of ray.points) pts.push([r, mid - a]);
        g.beginPath(); g.setLineDash(dash); pts.forEach(([r, a], i) => { const x = X + r * Math.cos(a) * px, y = Y - r * Math.sin(a) * px; i ? g.lineTo(x, y) : g.moveTo(x, y); });
        g.strokeStyle = color; g.lineWidth = 2.5; g.stroke(); g.setLineDash([]);
      };
      g.save(); g.beginPath(); g.rect(0, 0, W, H); g.clip(); path(gr, C.sky, []); path(pv, C.sodium, [9, 5]); g.restore();
      g.beginPath(); g.arc(X, Y, 5, 0, 7); g.fillStyle = C.ink; g.fill(); g.font = '600 15px "National Park", sans-serif'; g.fillText("M", X + 10, Y + 5);
      const bar = 5 * px; g.strokeStyle = C.ink; g.lineWidth = 1.5; g.beginPath(); g.moveTo(14, H - 18); g.lineTo(14, H - 12); g.lineTo(14 + bar, H - 12); g.lineTo(14 + bar, H - 18); g.stroke(); g.font = '500 14px "National Park", sans-serif'; g.fillText("5 M", 20, H - 20);
      // curves
      const f = frame(svg, { h: 250, x: [5, 30], y: [0, 180], xt: [5, 10, 15, 20, 25, 30], yt: [0, 45, 90, 135, 180], xl: "impact parameter b (units of M)", yl: "total bending (degrees)" });
      [[2, C.sky, ""], [1, C.sodium, "9 5"]].forEach(([k, c, dash]) => {
        let path = "", on = false;
        for (const p of grid) { const y = deg(p[k]); if (y > 184) continue; path += (on ? "L" : "M") + f.sx(p[0]).toFixed(1) + " " + f.sy(y).toFixed(1); on = true; }
        svg.append(el("path", { d: path, fill: "none", stroke: c, "stroke-width": 2.5, "stroke-dasharray": dash }));
      });
      svg.append(el("line", { x1: f.sx(v), x2: f.sx(v), y1: f.m.t, y2: f.H - f.m.b, stroke: C.soft, "stroke-dasharray": "3 4" }));
      [[gr, C.sky], [pv, C.sodium]].forEach(([r, c]) => { const y = deg(r.deflection); if (y <= 184) svg.append(el("circle", { cx: f.sx(v), cy: f.sy(y), r: 6, fill: c, stroke: C.well, "stroke-width": 2 })); });
      const extra = 100 * (pv.deflection / gr.deflection - 1);
      set("light-b-out", v.toFixed(1) + " M"); set("light-pv", deg(pv.deflection).toFixed(2) + "°"); set("light-gr", deg(gr.deflection).toFixed(2) + "°"); set("light-extra", "+" + extra.toFixed(1) + "%");
      b.setAttribute("aria-valuetext", `impact parameter ${v.toFixed(1)} M, exponential metric bends ${extra.toFixed(1)} percent more`);
      set("light-say", v > 15 ? "Far out, both metrics bend light by about 4M/b. The gap between them closes as the ray moves away." : v > 7 ? "Closer in, the second and third orders matter, and the exponential metric bends light more." : "Near the critical distances, the two rays part company. The exponential metric captures light inside 2eM ≈ 5.44 M, Schwarzschild inside √27 M ≈ 5.20 M.");
    };
    b.addEventListener("input", draw); drag(svg, b, px => { const W = svg.viewBox.baseVal.width; return 5 + (px - 52) / (W - 66) * 25; }); onSize(svg, draw); new ResizeObserver(draw).observe(canvas);
    document.fonts?.ready.then(draw);
  })();

  /* ---------------------------------------------------------------- observer */
  (function observer() {
    const svg = $("#ring"), list = $("#ring-words"), k = $("#ring-k"), group = $("#ring-presets");
    let labels = [0, 0, 0, 0, 0, 0, 0, 1];
    const at = (i, r) => { const a = -Math.PI / 2 + i * Math.PI / 4; return [150 + r * Math.cos(a), 150 + r * Math.sin(a)]; };
    const nodes = labels.map((_, i) => {
      const n = el("g", { role: "button", tabindex: 0 }), [x, y] = at(i, 112);
      n.append(el("circle", { cx: x, cy: y, r: 25, fill: "none", class: "halo" }), el("circle", { cx: x, cy: y, r: 20, class: "dot", "stroke-width": 2 }), el("text", { x, y: y + 6, "text-anchor": "middle", "font-weight": 600, style: "font-size:18px", class: "lab" }));
      const flip = () => { labels[i] = 1 - labels[i]; press(group, null); draw(); };
      n.addEventListener("click", flip); n.addEventListener("keydown", e => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); flip(); } });
      return n;
    });
    const links = el("g"), arrows = el("g");
    for (let i = 0; i < 8; i++) { const a = -Math.PI / 2 + (i + .5) * Math.PI / 4, x = 150 + 105 * Math.cos(a), y = 150 + 105 * Math.sin(a); arrows.append(el("path", { d: "M-4 -5L4 0L-4 5", fill: "none", stroke: C.soft, "stroke-width": 1.8, transform: `translate(${x} ${y}) rotate(${a * 180 / Math.PI + 90})` })); }
    svg.append(links, arrows, ...nodes);
    const draw = () => {
      const K = +k.value, r = P0.observer.study(labels, K), sure = new Set();
      for (const xs of r.classes.values()) if (xs.length === 1) sure.add(xs[0]);
      links.replaceChildren();
      for (const xs of r.classes.values()) for (let i = 0; i < xs.length; i++) for (let j = i + 1; j < xs.length; j++) { const [x1, y1] = at(xs[i], 88), [x2, y2] = at(xs[j], 88); links.append(el("line", { x1, y1, x2, y2, stroke: C.edge, "stroke-width": 1.2 })); }
      nodes.forEach((n, i) => {
        const on = sure.has(i); n.querySelector(".dot").setAttribute("fill", on ? C.sodium : C.well); n.querySelector(".dot").setAttribute("stroke", on ? C.sodium : C.ink);
        const t = n.querySelector(".lab"); t.textContent = "AB"[labels[i]]; t.style.fill = on ? C.well : C.ink;
        n.setAttribute("aria-label", `State ${i + 1} of 8 shows ${"AB"[labels[i]]}, ${on ? "identified" : "not yet identified"}. Press to change what it shows.`);
      });
      list.replaceChildren(...[...r.classes].sort((a, b) => b[1].length - a[1].length || (a[0] < b[0] ? -1 : 1)).map(([w, xs]) => { const li = document.createElement("li"); if (xs.length === 1) li.className = "alone"; const a = document.createElement("span"), b = document.createElement("span"); a.className = "w"; a.textContent = [...w].map(c => "AB"[c]).join(""); b.textContent = xs.length === 1 ? "1 state" : xs.length + " states"; li.append(a, b); return li; }));
      const frac = x => { for (let d = 1; d <= 840; d++) if (Math.abs(x * d - Math.round(x * d)) < 1e-9) return d === 1 ? String(Math.round(x)) : Math.round(x * d) + "/" + d; return x.toFixed(3); };
      set("ring-k-out", K === 1 ? "1 reading" : K + " readings"); k.setAttribute("aria-valuetext", `${K} readings in a row, ${r.D} of 8 histories distinct`);
      set("ring-d", r.D + "/8"); set("ring-a", frac(r.ambiguity)); set("ring-ks", r.kstar ? r.kstar + " readings" : "never");
      set("ring-say", r.symbols < 2 ? "Every state shows the same letter, so no amount of watching can tell them apart."
        : r.kstar === null ? (r.ambiguity < 1e-9 ? "The next letter is already certain, yet the state never will be. Turning the ring by a hidden symmetry changes nothing you can see." : "This labelling has a hidden symmetry. Some states will look alike for ever.")
          : K >= r.kstar ? "Every state now has its own history. Watching has recovered the full state." : r.ambiguity < 1e-9 ? "The next letter is certain." : "States joined by a line have shown the same letters so far. The next letter is still uncertain, although the system is fully deterministic and in equilibrium.");
    };
    $$("button", group).forEach(b => b.addEventListener("click", () => { labels = [...b.dataset.labels].map(Number); press(group, b); draw(); }));
    k.addEventListener("input", draw); draw();
  })();

  /* ---------------------------------------------------------------- KdV */
  (function kdv() {
    const wave = $("#wave"), track = $("#track"), t = $("#wave-t"), play = $("#wave-play"), group = $("#wave-pairs"), K = P0.kdv;
    let k1 = 1, k2 = .5, span = 20, T = 5, map = null, running = false, raf = 0, last = 0, visible = true;
    const size = c => { const b = c.getBoundingClientRect(), d = Math.min(devicePixelRatio || 1, 2); c.width = Math.round(b.width * d); c.height = Math.round(b.height * d); const g = c.getContext("2d"); g.setTransform(d, 0, 0, d, 0, 0); return [g, b.width, b.height]; };
    const buildMap = () => { // u(x,t) for the whole meeting, time upwards
      const w = 320, h = 110, c = document.createElement("canvas"); c.width = w; c.height = h; const g = c.getContext("2d"), im = g.createImageData(w, h), top = 2 * k1 * k1;
      for (let j = 0; j < h; j++) for (let i = 0; i < w; i++) {
        const v = Math.min(1, Math.sqrt(Math.max(0, K.u((i / (w - 1) * 2 - 1) * span, (1 - j / (h - 1) * 2) * T, k1, k2) / top))), q = 4 * (j * w + i);
        im.data[q] = 8 + v * 230; im.data[q + 1] = 32 + v * 214; im.data[q + 2] = 58 + v * 195; im.data[q + 3] = 255;
      }
      g.putImageData(im, 0, 0); map = c;
    };
    const draw = () => {
      const now = +t.value / 1000 * T, top = 2 * k1 * k1, [s1, s2] = K.shift(k1, k2);
      { const [g, W, H] = size(wave), X = x => (x / span + 1) / 2 * W, Y = u => H - 24 - u / (top * 1.1) * (H - 46);
        g.strokeStyle = C.edge; g.lineWidth = 1; g.beginPath(); g.moveTo(0, Y(0)); g.lineTo(W, Y(0)); g.stroke();
        g.font = '500 14px "National Park", sans-serif'; g.fillStyle = C.soft; g.textAlign = "center";
        for (let x = -span; x <= span; x += span / 2) { g.beginPath(); g.moveTo(X(x), Y(0)); g.lineTo(X(x), Y(0) + 5); g.stroke(); if (Math.abs(x) < span) g.fillText(x === 0 ? "x = 0" : fix(x, 0), X(x), H - 4); }
        const curve = (fn, color, width, dash) => { g.beginPath(); g.setLineDash(dash); for (let i = 0; i <= W; i += 1.5) { const u = fn((i / W * 2 - 1) * span); i ? g.lineTo(i, Y(u)) : g.moveTo(i, Y(u)); } g.strokeStyle = color; g.lineWidth = width; g.stroke(); g.setLineDash([]); };
        curve(x => K.alone(x, now, k1, -s1 / 2), C.sky, 1.5, [5, 5]); curve(x => K.alone(x, now, k2, -s2 / 2), C.sky, 1.5, [5, 5]);
        curve(x => K.u(x, now, k1, k2), C.sodium, 2.6, []);
        g.textAlign = "left"; g.fillStyle = C.soft; g.fillText("height u", 0, 14);
      }
      { const [g, W, H] = size(track), X = x => (x / span + 1) / 2 * W, Y = s => (1 - s / T) / 2 * H;
        g.imageSmoothingQuality = "high"; g.drawImage(map, 0, 0, W, H);
        g.setLineDash([5, 5]); g.strokeStyle = C.sky; g.lineWidth = 1.5;
        for (const [k, s] of [[k1, s1], [k2, s2]]) { g.beginPath(); g.moveTo(X(-4 * k * k * T - s / 2), Y(-T)); g.lineTo(X(4 * k * k * T - s / 2), Y(T)); g.stroke(); }
        g.setLineDash([]); g.strokeStyle = C.sodium; g.lineWidth = 2; g.beginPath(); g.moveTo(0, Y(now)); g.lineTo(W, Y(now)); g.stroke();
        g.font = '500 14px "National Park", sans-serif'; g.fillStyle = C.ink; g.fillText("later ↑", 8, 18); g.fillText("earlier", 8, H - 8);
      }
      set("wave-t-out", "t = " + fix(now, 2)); t.setAttribute("aria-valuetext", "time " + fix(now, 2));
    };
    const pick = b => {
      k1 = +b.dataset.fast; k2 = +b.dataset.slow; press(group, b); span = 20 / k2 / 2.2; span = Math.round(span / 2) * 2; T = span / (4 * k1 * k1) * .78;
      const A = K.A(k1, k2), [s1, s2] = K.shift(k1, k2), n = Math.round(1 / A);
      set("wave-speed", `${+(4 * k1 * k1).toFixed(3)} and ${+(4 * k2 * k2).toFixed(3)}`); set("wave-peak", `${+(2 * k1 * k1).toFixed(3)} and ${+(2 * k2 * k2).toFixed(3)}`);
      set("wave-fast", "+" + s1.toFixed(3)); set("wave-slow", fix(s2, 3)); set("wave-factor", `${n} and 1/${n}`);
      buildMap(); draw();
    };
    const tick = now => { raf = 0; if (!running || !visible) return; t.value = +t.value + Math.min(60, now - last) * .28; last = now; if (+t.value >= 1000) { go(false); return; } draw(); raf = requestAnimationFrame(tick); };
    const go = on => { running = on; play.textContent = on ? "Pause" : "Play"; if (on) { if (+t.value >= 999) t.value = -1000; last = performance.now(); raf = raf || requestAnimationFrame(tick); } else draw(); };
    play.addEventListener("click", () => { visible = true; go(!running); }); t.addEventListener("input", () => { if (running) go(false); else draw(); });
    $$("button", group).forEach(b => b.addEventListener("click", () => pick(b)));
    new IntersectionObserver(([e]) => { visible = e.isIntersecting; if (!visible && running) go(false); }).observe(wave.parentNode);
    pick($("button", group)); new ResizeObserver(draw).observe(wave); document.fonts?.ready.then(draw);
  })();

  /* ---------------------------------------------------------------- index */
  (function finder() {
    const form = $(".finder"); form.hidden = false;
    const q = $("#find"), group = $("#area-pick"), areas = $$(".area"); let area = "all";
    const apply = () => {
      const words = q.value.toLowerCase().split(/\s+/).filter(Boolean); let n = 0, total = 0;
      for (const a of areas) { let here = 0; for (const li of $$("li", a)) { total++; const ok = (area === "all" || a.id === area) && words.every(w => (li.textContent + " " + $("h3", a).textContent).toLowerCase().includes(w)); li.hidden = !ok; if (ok) { here++; n++; } } a.hidden = !here; }
      set("found", n === 0 ? "Nothing matches. Try a broader word, or choose All areas." : n === total ? `${total} entries` : `${n} of ${total} entries`);
    };
    $$("button", group).forEach(b => b.addEventListener("click", () => { area = b.dataset.area; press(group, b); apply(); }));
    q.addEventListener("input", apply); form.addEventListener("submit", e => e.preventDefault()); apply();
  })();
})();
