/* The published formulas behind each instrument, as plain functions.
   Each block names its source. tools/site/check.cjs compares them with the certificates. */
(function (root) {
  "use strict";
  const P0 = root.P0 = root.P0 || {};

  /* studies/bell_di_exact_operator_sos_curve/MANUSCRIPT.md, sections 3 and 4 */
  P0.bell = {
    max: 2 * Math.SQRT2,
    bias: s => Math.sqrt(Math.max(0, 2 - s * s / 4)),
    guess: s => (1 + P0.bell.bias(s)) / 2,
    tilt: s => 2 * P0.bell.bias(s) / (s / 2),
    // the straight line proved by one tilt: G <= (1 + (sqrt(8 + 2 tau^2) - s) / tau) / 2
    line: (s, tau) => (1 + (Math.sqrt(8 + 2 * tau * tau) - s) / tau) / 2,
    exact: [ // CERTIFICATES.json, "curve"
      ["2", "1", 2, 1], ["2√34/5", "9/10", 2 * Math.sqrt(34) / 5, .9], ["2√41/5", "4/5", 2 * Math.sqrt(41) / 5, .8],
      ["34/13", "10/13", 34 / 13, 10 / 13], ["46/17", "12/17", 46 / 17, 12 / 17], ["2√1201/25", "16/25", 2 * Math.sqrt(1201) / 25, .64],
      ["14/5", "3/5", 14 / 5, .6], ["82/29", "15/29", 82 / 29, 15 / 29], ["2√2", "1/2", 2 * Math.SQRT2, .5]]
  };

  /* studies/quantum_magnetism_exact_tightenings/MANUSCRIPT.md, section 1 */
  P0.magnet = {
    dimer: -3 / 8,
    first: 11223529618243007 / 15706160136742410,
    earlier: 697 / 1000,
    lower: [3 / 4, -4403443 / 1e7],
    lines: [ // built at coupling, slope a, intercept b
      ["3/4", -7853080068371205 / 14343113088161848, 466194802121621 / 28686226176323696],
      ["39/50", -7439478379059343 / 13501063260900584, 511347572823203 / 27002126521801168],
      ["4/5", -450643903887578 / 814920693506547, 267122900066327 / 13038731096104752],
      ["17/20", -964787138199399 / 1732365440929648, 287669355440357 / 12126558086507536],
      ["1", -5938771435193655 / 10532775387034768, 316570527300897 / 10532775387034768]],
    best(g) { // lowest of the supplied trial energies
      let e = P0.magnet.dimer, name = "dimer";
      for (const [n, a, b] of P0.magnet.lines) if (a * g + b < e) { e = a * g + b; name = n; }
      return { e, name };
    }
  };

  /* studies/polarizable_vacuum_kk_de_sitter_exact_audit/MANUSCRIPT.md, section 1.
     G = c = 1, lengths in units of M. y = M/rho with rho = r n(r). */
  const metrics = {
    pv: { n: u => Math.exp(2 * u), slope: u => 2 * u, top: .5 },
    gr: { n: u => Math.pow(1 + u / 2, 3) / (1 - u / 2), slope: u => 1.5 * u / (1 + u / 2) + .5 * u / (1 - u / 2), top: 2 * (2 - Math.sqrt(3)) }
  };
  P0.light = {
    critical: { pv: 2 * Math.E, gr: Math.sqrt(27) },
    series: { // CERTIFICATES.json; even orders carry a factor pi
      pv: [4, 4, 48, 64, 8000 / 9, 1296, 4302592 / 225, 262144 / 9],
      gr: [4, 15 / 4, 128 / 3, 3465 / 64, 3584 / 5, 255255 / 256, 98304 / 7, 334639305 / 16384]
    },
    solve(kind, y) { // u on the outer branch of y = u / n(u)
      const m = metrics[kind]; let lo = 0, hi = m.top;
      let u = Math.min(y * (1 + 2 * y), hi);
      for (let i = 0; i < 60; i++) {
        const f = u / m.n(u) - y; if (f > 0) hi = u; else lo = u;
        const d = (1 - m.slope(u)) / m.n(u); let next = u - f / d;
        if (!(next > lo && next < hi)) next = (lo + hi) / 2;
        if (Math.abs(next - u) < 1e-15) { u = next; break; } u = next;
      }
      return u;
    },
    // outgoing half of the ray as [r, angle from closest approach], and the total deflection
    ray(kind, b, steps = 900) {
      const m = metrics[kind], pts = []; let sum = 0;
      const w = th => { const u = P0.light.solve(kind, Math.sin(th) / b), D = m.slope(u); return [D / (1 - D), u]; };
      const h = Math.PI / 2 / steps;
      for (let i = 0; i < steps; i++) { // midpoint rule in theta, from closest approach outwards
        const th = Math.PI / 2 - (i + .5) * h, [Y, u] = w(th);
        pts.push([1 / u, (i + .5) * h + sum + Y * h / 2]);
        sum += Y * h;
      }
      return { deflection: 2 * sum, points: pts };
    },
    sum(kind, b) { let t = 0; P0.light.series[kind].forEach((c, i) => { t += c * (i % 2 ? Math.PI : 1) / Math.pow(b, i + 1); }); return t; }
  };

  /* studies/exact_equilibrium_finite_reconstruction_observer_inversion/MANUSCRIPT.md, sections 1 and 2.
     The dynamics is one cycle x -> x + 1 of N states, observed through a labelling. */
  P0.observer = {
    study(labels, k) {
      const N = labels.length, word = (x, len) => Array.from({ length: len }, (_, t) => labels[(x + t) % N]).join("");
      const split = len => { const m = new Map(); for (let x = 0; x < N; x++) { const w = word(x, len); m.has(w) ? m.get(w).push(x) : m.set(w, [x]); } return m; };
      const now = split(k), next = split(k + 1);
      let kept = 0;
      for (const [wa, xs] of next) kept += xs.length * xs.length / now.get(wa.slice(0, k)).length;
      let full = null;
      for (let j = 1; j <= N; j++) if (split(j).size === N) { full = j; break; }
      return { classes: now, D: now.size, ambiguity: 1 - kept / N, kstar: full, symbols: new Set(labels).size };
    }
  };

  /* certs/fluids-plasma/hydrodynamics-shallow-water-kdv/README.md, solitons.
     u_t + 6 u u_x + u_xxx = 0, tau = 1 + X1 + X2 + A X1 X2, u = 2 (log tau)_xx. */
  P0.kdv = {
    A: (k1, k2) => Math.pow((k1 - k2) / (k1 + k2), 2),
    u(x, t, k1, k2) { // phases chosen so that the meeting is centred on x = 0, t = 0
      const la = Math.log(P0.kdv.A(k1, k2));
      const e1 = 2 * k1 * x - 8 * k1 ** 3 * t - la / 2, e2 = 2 * k2 * x - 8 * k2 ** 3 * t - la / 2;
      const e = [0, e1, e2, e1 + e2 + la], r = [0, 2 * k1, 2 * k2, 2 * (k1 + k2)], top = Math.max(...e);
      let z = 0, m = 0, q = 0; // (log tau)_xx is the variance of the rates under these weights
      for (let i = 0; i < 4; i++) { const w = Math.exp(e[i] - top); z += w; m += w * r[i]; q += w * r[i] * r[i]; }
      m /= z; return 2 * (q / z - m * m);
    },
    alone(x, t, k, shift) { const s = 1 / Math.cosh(k * (x - 4 * k * k * t - shift)); return 2 * k * k * s * s; },
    shift: (k1, k2) => { const l = -Math.log(P0.kdv.A(k1, k2)); return [l / (2 * k1), -l / (2 * k2)]; }
  };
  if (typeof module !== "undefined") module.exports = P0;
})(typeof window !== "undefined" ? window : globalThis);
