/*
 * HEI10 coarsening model of meiotic crossover positioning, in JavaScript.
 *
 * A port of simulation/new_sim.jl (Morgan, Fozard et al. 2021, Nature Communications,
 * https://doi.org/10.1038/s41467-021-24827-w) that runs in the browser.
 *
 * Model: HEI10 diffuses along the synaptonemal complex (SC) with concentration c(x, t) and
 * is exchanged with N recombination intermediates (RIs) at positions x_j, holding amounts C_j(t):
 *
 *   dc/dt   = D d2c/dx2 - sum_j delta(x - x_j) (alpha c(x_j) - beta C_j / (1 + (C_j/K_C)^gamma))
 *   dC_j/dt = alpha c(x_j) - beta C_j / (1 + (C_j/K_C)^gamma)
 *
 * The SC is split into M compartments (finite differences, zero-flux ends), as in the Julia code.
 * The stiff ODE system is solved with the L-stable, second-order Rosenbrock method ROS2
 * (Verwer et al. 1999) with adaptive steps. The Jacobian is tridiagonal plus one off-diagonal
 * pair per RI, so each linear solve eliminates the RI rows and then runs the Thomas algorithm:
 * O(M + N) work per step.
 *
 * Usable as a classic script in a page or a Web Worker (defines self.HEI10) and from Node (module.exports).
 */
(function (root) {
  'use strict';

  // Default parameters: simulation/run_simulations.py (default_params) and new_sim.jl.
  const DEFAULTS = {
    L: 45.7,          // mean SC length (µm), chromosome 3
    Ls: 5.86,         // s.d. of SC length (µm)
    density: 0.5,     // RI density rho (µm^-1)
    u0: 1.2,          // initial HEI10 concentration on the SC c_0 (a.u.)
    C0: 6.8,          // mean initial RI HEI10 C_0 (a.u.)
    C0_noise: 2.2,    // s.d. of initial RI HEI10 sigma (a.u.)
    dosage: 1.0,      // multiplies u0, C0 and C0_noise (paper: OX 4.5, UX 0.6)
    t_C0_ratio2: 2.0, // extra RI loading at the SC ends f_e
    t_L: 0.1,         // length of the end regions, as a fraction of the SC x_e
    t_exp: false,     // exponential instead of linear end loading
    D: 1.1,           // HEI10 diffusion coefficient on the SC D_c (µm^2 s^-1)
    a_nodes: 2.1,     // RI HEI10 absorption rate alpha (µm s^-1)
    b_nodes: 0.5,     // RI HEI10 escape rate beta (s^-1)
    K: 1.0,           // Hill threshold K_C (a.u.)
    n_c: 1.25,        // Hill coefficient gamma
    T: 36000,         // simulated time (s): n_ts * dt = 100 * 360 s
    m: 2000,          // number of SC compartments M
    co_frac: 0.4,     // a crossover is an RI with HEI10 >= co_frac * the largest on its SC
  };

  // Mean and s.d. of Arabidopsis SC lengths (µm) for chromosomes 1-5 (run_simulations.py).
  const CHROMOSOMES = {
    Lm: [37.5, 40.4, 45.7, 53.8, 59.8],
    Ls: [4.93, 5.06, 5.86, 7.18, 7.13],
  };

  // ── Random numbers ────────────────────────────────────────────────────
  // Seeded xoshiro128**; seeds do not reproduce the Julia (MersenneTwister) runs.
  function makeRng(seed) {
    let s = (seed >>> 0) || 1;
    const sm = () => { // splitmix32 to fill the state
      s = (s + 0x9e3779b9) | 0;
      let z = s;
      z = Math.imul(z ^ (z >>> 16), 0x85ebca6b);
      z = Math.imul(z ^ (z >>> 13), 0xc2b2ae35);
      return (z ^ (z >>> 16)) >>> 0;
    };
    let a = sm(), b = sm(), c = sm(), d = sm();
    function next() {
      const r = Math.imul(rotl(Math.imul(b, 5), 7), 9);
      const t = b << 9;
      c ^= a; d ^= b; b ^= c; a ^= d; c ^= t; d = rotl(d, 11);
      return (r >>> 0) / 4294967296;
    }
    function rotl(x, k) { return (x << k) | (x >>> (32 - k)); }
    let spare = null;
    function normal() {
      if (spare !== null) { const v = spare; spare = null; return v; }
      let u, v, q;
      do { u = 2 * next() - 1; v = 2 * next() - 1; q = u * u + v * v; } while (q >= 1 || q === 0);
      const f = Math.sqrt(-2 * Math.log(q) / q);
      spare = v * f;
      return u * f;
    }
    return { uniform: next, normal };
  }

  // ── Initial state for one SC ──────────────────────────────────────────
  // Follows simulate() in new_sim.jl. `L` may be given to fix the SC length.
  function setup(params, seed, fixed = {}) {
    const p = Object.assign({}, DEFAULTS, params);
    const rng = makeRng(seed);
    const L = fixed.L ?? (p.L + p.Ls * Math.min(3, Math.max(-3, rng.normal())));
    const N = Math.round(L * p.density);
    const m = p.m | 0;
    const dL = L / m;

    const x = new Float64Array(N);
    for (let j = 0; j < N; j++) x[j] = L * rng.uniform();
    x.sort();
    const nodes = new Int32Array(N);
    for (let j = 0; j < N; j++) nodes[j] = Math.min(m - 1, Math.max(0, Math.ceil(x[j] / dL) - 1));

    // Initial RI loading: normal(C0, sigma) truncated to [max(0, C0 - 3 sigma), C0 + 3 sigma]
    const C0 = p.C0 * p.dosage, sd = p.C0_noise * p.dosage, u0 = p.u0 * p.dosage;
    const lo = Math.max(0, C0 - 3 * sd), hi = C0 + 3 * sd;
    const Cinit = new Float64Array(N);
    for (let j = 0; j < N; j++) {
      let v;
      if (sd <= 0) v = C0;
      else { let k = 0; do { v = C0 + sd * rng.normal(); } while ((v < lo || v > hi) && ++k < 1000); }
      Cinit[j] = Math.max(0, Math.min(hi, Math.max(lo, v)));
    }

    // Extra loading of RIs near the SC ends
    const fe = p.t_C0_ratio2, xe = p.t_L;
    for (let j = 0; j < N; j++) {
      const q = x[j] / L;
      if (!p.t_exp) {
        if (q < xe) { const r = q / xe; Cinit[j] *= r + fe * (1 - r); }
        else if (q > 1 - xe) { const r = (1 - q) / xe; Cinit[j] *= r + fe * (1 - r); }
      } else {
        Cinit[j] *= (fe - 1) * (Math.exp(-2 * q / xe) + Math.exp(-2 * (1 - q) / xe)) + 1;
      }
    }

    const y0 = new Float64Array(m + N);
    y0.fill(u0, 0, m);
    y0.set(Cinit, m);
    return { p, seed, L, N, m, dL, x, nodes, y0 };
  }

  // ── Solver ─────────────────────────────────────────────────────────────
  // opts.outTimes: sorted times (s) at which to record RI HEI10 (and a coarse SC profile, opts.scBins).
  // opts.rtol / opts.atol: error tolerances. opts.shouldStop(): return true to abort.
  function solve(prob, opts = {}) {
    const { p, m, N, nodes, dL } = prob;
    const n = m + N;
    const r = p.D / (dL * dL);
    const a = p.a_nodes, b = p.b_nodes, K = p.K, g = p.n_c;
    const T = p.T;
    const rtol = opts.rtol ?? 1e-5, atol = opts.atol ?? 1e-8;
    const outTimes = opts.outTimes || [];
    const scBins = opts.scBins || 0;

    const bC = (C) => { const c = C > 0 ? C : 0; return c / (1 + Math.pow(c / K, g)); };
    const dbC = (C) => {
      if (C <= 0) return 1;
      const u = C / K, up = Math.pow(u, g), den = 1 + up;
      return 1 / den - (C / (den * den)) * (g / K) * (up / u);
    };

    function f(y, dy) {
      dy[0] = r * (y[1] - y[0]);
      for (let i = 1; i < m - 1; i++) dy[i] = r * (y[i + 1] - 2 * y[i] + y[i - 1]);
      dy[m - 1] = r * (y[m - 2] - y[m - 1]);
      for (let j = 0; j < N; j++) {
        const k = nodes[j];
        const A = a * y[k] - b * bC(y[m + j]);
        dy[k] -= A / dL;
        dy[m + j] = A;
      }
    }

    // Factorization of W = I - G J, G = gamma * h
    const diag = new Float64Array(m), den = new Float64Array(m), cp = new Float64Array(m), rhs = new Float64Array(m);
    const mcc = new Float64Array(N), mcn = new Float64Array(N), mnc = new Float64Array(N);
    let e = 0; // off-diagonal of the SC block
    function factor(y, G) {
      e = -G * r;
      diag.fill(1 + 2 * G * r);
      diag[0] = diag[m - 1] = 1 + G * r;
      for (let j = 0; j < N; j++) {
        const k = nodes[j], db = dbC(y[m + j]);
        mcc[j] = 1 + G * b * db;          // W[C_j, C_j]
        mcn[j] = -G * a;                  // W[C_j, c_k]
        mnc[j] = -G * b * db / dL;        // W[c_k, C_j]
        diag[k] += G * a / dL - mnc[j] * mcn[j] / mcc[j];
      }
      den[0] = diag[0]; cp[0] = e / den[0];
      for (let i = 1; i < m; i++) { den[i] = diag[i] - e * cp[i - 1]; cp[i] = e / den[i]; }
    }
    function linsolve(v) { // solves W x = v in place
      for (let i = 0; i < m; i++) rhs[i] = v[i];
      for (let j = 0; j < N; j++) rhs[nodes[j]] -= mnc[j] * v[m + j] / mcc[j];
      v[0] = rhs[0] / den[0];
      for (let i = 1; i < m; i++) v[i] = (rhs[i] - e * v[i - 1]) / den[i];
      for (let i = m - 2; i >= 0; i--) v[i] -= cp[i] * v[i + 1];
      for (let j = 0; j < N; j++) v[m + j] = (v[m + j] - mcn[j] * v[nodes[j]]) / mcc[j];
    }
    // Largest G for which every W[C_j, C_j] stays >= 0.5 (dbC < 0 where escape saturates)
    function maxG(y) {
      let lim = Infinity;
      for (let j = 0; j < N; j++) { const db = dbC(y[m + j]); if (db < 0) lim = Math.min(lim, 0.5 / (b * -db)); }
      return lim;
    }

    const GAM = 1 + Math.SQRT1_2;
    let y = Float64Array.from(prob.y0);
    const k1 = new Float64Array(n), k2 = new Float64Array(n), ytmp = new Float64Array(n);
    let ynew = new Float64Array(n);

    const out = { t: [], C: [], sc: [] };
    let oi = 0;
    function record(t, yy) {
      out.t.push(t);
      out.C.push(yy.slice(m, m + N));
      if (scBins) {
        const s = new Float32Array(scBins);
        for (let bi = 0; bi < scBins; bi++) {
          const i0 = Math.floor(bi * m / scBins), i1 = Math.max(i0 + 1, Math.floor((bi + 1) * m / scBins));
          let acc = 0; for (let i = i0; i < i1; i++) acc += yy[i];
          s[bi] = acc / (i1 - i0);
        }
        out.sc.push(s);
      }
    }
    while (oi < outTimes.length && outTimes[oi] <= 0) record(0, y), oi++;

    let t = 0, h = opts.h0 ?? 1e-3, steps = 0, rejected = 0;
    while (t < T) {
      if (opts.shouldStop && (steps & 63) === 0 && opts.shouldStop()) { out.stopped = true; break; }
      const tNext = oi < outTimes.length ? Math.min(outTimes[oi], T) : T;
      let hs = Math.min(h, tNext - t);
      const gLim = maxG(y);
      if (GAM * hs > gLim) hs = gLim / GAM;
      const last = t + hs >= tNext * (1 - 1e-12);

      // ROS2: W k1 = h f(y);  W k2 = h f(y + k1) - 2 k1;  y' = y + 3/2 k1 + 1/2 k2
      factor(y, GAM * hs);
      f(y, k1);
      for (let i = 0; i < n; i++) k1[i] *= hs;
      linsolve(k1);
      for (let i = 0; i < n; i++) ytmp[i] = y[i] + k1[i];
      f(ytmp, k2);
      for (let i = 0; i < n; i++) k2[i] = hs * k2[i] - 2 * k1[i];
      linsolve(k2);

      // Error: difference from the embedded first-order solution y + k1
      let err = 0, neg = false;
      for (let i = 0; i < n; i++) {
        const yn = y[i] + 1.5 * k1[i] + 0.5 * k2[i];
        ynew[i] = yn;
        if (yn < -atol) neg = true;
        const sc = atol + rtol * Math.max(Math.abs(y[i]), Math.abs(yn));
        const ei = (0.5 * k1[i] + 0.5 * k2[i]) / sc;
        err += ei * ei;
      }
      err = Math.sqrt(err / n);
      steps++;

      if (err <= 1 && !neg && Number.isFinite(err)) {
        t = last ? tNext : t + hs;
        const tmp = y; y = ynew; ynew = tmp;
        while (oi < outTimes.length && outTimes[oi] <= t * (1 + 1e-12)) { record(outTimes[oi], y); oi++; }
        const fac = err > 0 ? 0.9 / Math.sqrt(err) : 5;
        h = hs * Math.min(5, Math.max(0.2, fac));
      } else {
        rejected++;
        h = hs * (neg || !Number.isFinite(err) ? 0.25 : Math.max(0.2, 0.9 / Math.sqrt(err)));
        if (h < 1e-12) throw new Error('Step size too small at t = ' + t.toFixed(3) + ' s');
      }
    }
    out.final = y.slice(m, m + N);
    out.scFinal = y.slice(0, m);
    out.stats = { steps, rejected };
    return out;
  }

  // Crossovers: RIs with HEI10 >= frac * the largest on the SC (pc() in plotting/julia_plots.py).
  // If every RI passes, none are called.
  function callCOs(C, frac) {
    let mx = 0;
    for (const v of C) mx = Math.max(mx, v);
    const idx = [];
    for (let j = 0; j < C.length; j++) if (C[j] >= frac * mx) idx.push(j);
    return idx.length === C.length ? [] : idx;
  }

  function simulate(params, seed, opts = {}) {
    const prob = setup(params, seed, opts.fixed || {});
    const sol = solve(prob, opts);
    const cos = callCOs(sol.final, prob.p.co_frac);
    return { prob, sol, cos };
  }

  // One job for the web app: { kind: 'single' | 'batch', params, seed, opts, tag }.
  // 'single' also returns the recorded time course.
  function runJob(msg) {
    const now = typeof performance !== 'undefined' ? () => performance.now() : () => Date.now();
    const t0 = now();
    const { prob, sol, cos } = simulate(msg.params, msg.seed, msg.opts || {});
    const res = {
      tag: msg.tag, seed: msg.seed, L: prob.L, N: prob.N, x: prob.x, final: sol.final, cos,
      stats: sol.stats, ms: 0,
    };
    if (msg.kind === 'single') {
      res.C0 = prob.y0.slice(prob.m);
      res.u0 = prob.y0[0];
      res.t = sol.t; res.C = sol.C; res.sc = sol.sc;
    }
    res.ms = now() - t0;
    return res;
  }

  function transferables(res) {
    const list = [res.x.buffer, res.final.buffer];
    if (res.C0) list.push(res.C0.buffer);
    if (res.C) for (const a of res.C) list.push(a.buffer);
    if (res.sc) for (const a of res.sc) list.push(a.buffer);
    return list;
  }

  const api = { DEFAULTS, CHROMOSOMES, makeRng, setup, solve, callCOs, simulate, runJob, transferables };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.HEI10 = api;
})(typeof self !== 'undefined' ? self : this);
