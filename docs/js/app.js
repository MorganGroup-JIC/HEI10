// HEI10Sim user interface.
(function () {
  'use strict';
  const H = window.HEI10, P = window.Plot, COL = P.COL;
  const $ = (s) => document.querySelector(s);

  // ── Parameters ─────────────────────────────────────────────────────────
  const DEF = Object.assign({}, H.DEFAULTS, { length_ratio: 1, T_h: 10, m: 1000, tol: 'standard', chrom: '2' });
  DEF.L = H.CHROMOSOMES.Lm[2]; DEF.Ls = H.CHROMOSOMES.Ls[2];

  const GROUPS = [
    { title: 'Bivalent', items: [
      { key: 'L', label: 'SC length', sym: 'L', unit: 'µm', step: 0.1, min: 1, hint: 'Mean SC length. Set by the chromosome menu; editing it switches the menu to Custom.' },
      { key: 'Ls', label: 'Length s.d.', sym: 'L<sub>s</sub>', unit: 'µm', step: 0.1, min: 0, hint: 'Standard deviation of SC length between bivalents (clipped at ±3 s.d.).' },
      { key: 'length_ratio', label: 'Length factor', unit: '×', step: 0.05, min: 0.05, hint: 'Multiplies SC length and its s.d. The paper used 0.6 for female meiosis.' },
      { key: 'density', label: 'RI density', sym: 'ρ', unit: 'µm⁻¹', step: 0.05, min: 0.01, hint: 'Recombination intermediates (RIs) per µm of SC.' },
    ] },
    { title: 'HEI10 loading', items: [
      { key: 'dosage', label: 'HEI10 dosage', unit: '×', step: 0.1, min: 0, hint: 'Multiplies the initial HEI10 on the SC and at RIs (c0, C0 and σ). The paper used 4.5 for the over-expresser and 0.6 for the under-expresser.' },
      { key: 'u0', label: 'On the SC', sym: 'c<sub>0</sub>', unit: 'a.u.', step: 0.1, min: 0, hint: 'Initial HEI10 concentration along the SC.' },
      { key: 'C0', label: 'At RIs, mean', sym: 'C<sub>0</sub>', unit: 'a.u.', step: 0.1, min: 0, hint: 'Mean initial HEI10 at each RI.' },
      { key: 'C0_noise', label: 'At RIs, s.d.', sym: 'σ', unit: 'a.u.', step: 0.1, min: 0, hint: 'Standard deviation of the initial HEI10 at RIs (truncated at ±3 s.d.).' },
      { key: 't_C0_ratio2', label: 'End loading', sym: 'f<sub>e</sub>', unit: '×', step: 0.1, min: 0, hint: 'Extra HEI10 at RIs at the very ends of the SC. 1 means no extra loading.' },
      { key: 't_L', label: 'End region', sym: 'x<sub>e</sub>', unit: 'of L', step: 0.01, min: 0.001, max: 0.5, hint: 'Length of each end region with extra loading, as a fraction of the SC length.' },
      { key: 't_exp', label: 'End profile', type: 'select', options: [[false, 'Linear'], [true, 'Exponential']], hint: 'How the extra loading falls off away from the SC ends.' },
    ] },
    { title: 'Kinetics', items: [
      { key: 'D', label: 'Diffusion', sym: 'D<sub>c</sub>', unit: 'µm²/s', step: 0.1, min: 0, hint: 'HEI10 diffusion coefficient along the SC.' },
      { key: 'a_nodes', label: 'RI absorption', sym: 'α', unit: 'µm/s', step: 0.1, min: 0, hint: 'Rate at which RIs absorb HEI10 from the SC.' },
      { key: 'b_nodes', label: 'RI escape', sym: 'β', unit: '1/s', step: 0.05, min: 0, hint: 'Rate at which HEI10 escapes from RIs back onto the SC.' },
      { key: 'K', label: 'Escape threshold', sym: 'K<sub>C</sub>', unit: 'a.u.', step: 0.1, min: 0.001, hint: 'Escape slows once an RI holds more than about this much HEI10.' },
      { key: 'n_c', label: 'Hill coefficient', sym: 'γ', unit: '', step: 0.05, min: 0, hint: 'Steepness of the escape slow-down. Coarsening needs γ > 1.' },
    ] },
    { title: 'Simulation', items: [
      { key: 'T_h', label: 'Duration', sym: 'T', unit: 'h', step: 0.5, min: 0.01, max: 1000, hint: 'Simulated time. The paper used 10 h.' },
      { key: 'm', label: 'SC compartments', sym: 'M', unit: '', step: 100, min: 50, max: 20000, int: true, hint: 'Spatial resolution of the SC. The paper used 2,000; 1,000 calls the same crossovers in about half the time.' },
      { key: 'tol', label: 'Accuracy', type: 'select', options: [['standard', 'Standard'], ['precise', 'High (slower)']], hint: 'Solver error tolerance: relative 1e-5 (standard) or 1e-7 (high).' },
      { key: 'co_frac', label: 'CO threshold', unit: 'of max', step: 0.05, min: 0.01, max: 1, hint: 'Crossovers are RIs holding at least this fraction of the largest HEI10 amount on their SC. The paper used 0.4.' },
    ] },
  ];
  const ITEMS = {};
  for (const g of GROUPS) for (const it of g.items) ITEMS[it.key] = it;

  const PRESETS = [
    ['wt', 'Wild type', {}],
    ['ox', 'HEI10 over-expresser (OX, 4.5×)', { dosage: 4.5 }],
    ['ux', 'HEI10 under-expresser (UX, 0.6×)', { dosage: 0.6 }],
    ['female', 'Female meiosis (SC length 0.6×)', { length_ratio: 0.6 }],
    ['noends', 'No extra loading at SC ends', { t_C0_ratio2: 1 }],
    ['expends', 'Exponential end loading', { t_exp: true }],
  ];
  const PRESET_KEYS = ['dosage', 'length_ratio', 't_C0_ratio2', 't_exp'];

  const vals = {};
  const inputs = {};

  function load() {
    Object.assign(vals, DEF);
    try {
      const saved = JSON.parse(localStorage.getItem('hei10sim.params') || 'null');
      if (saved) for (const k of Object.keys(DEF)) if (k in saved && typeof saved[k] === typeof DEF[k]) vals[k] = saved[k];
    } catch (e) { /* storage unavailable */ }
  }
  function save() {
    try { localStorage.setItem('hei10sim.params', JSON.stringify(vals)); } catch (e) { /* storage unavailable */ }
  }

  function buildControls() {
    const host = $('#params');
    for (const g of GROUPS) {
      const h = document.createElement('h2'); h.textContent = g.title; host.appendChild(h);
      for (const it of g.items) {
        const row = document.createElement('div'); row.className = 'row2';
        const id = 'p_' + it.key;
        const lab = document.createElement('label'); lab.htmlFor = id;
        lab.innerHTML = it.label + (it.sym ? ' <i>' + it.sym + '</i>' : '');
        if (it.hint) lab.title = it.hint;
        row.appendChild(lab);
        let el;
        if (it.type === 'select') {
          el = document.createElement('select');
          for (const [v, t] of it.options) { const o = document.createElement('option'); o.value = String(v); o.textContent = t; el.appendChild(o); }
          el.addEventListener('change', () => { vals[it.key] = parseVal(it, el.value); afterChange(it.key); });
          row.appendChild(el);
        } else {
          const wrap = document.createElement('div'); wrap.className = 'inp';
          el = document.createElement('input'); el.type = 'number'; el.step = it.step;
          if (it.min != null) el.min = it.min;
          if (it.max != null) el.max = it.max;
          el.addEventListener('input', () => {
            const v = Number(el.value);
            const ok = el.value !== '' && Number.isFinite(v) && (it.min == null || v >= it.min) && (it.max == null || v <= it.max);
            el.style.borderColor = ok ? '' : 'var(--danger)';
            if (ok) { vals[it.key] = it.int ? Math.round(v) : v; afterChange(it.key); }
          });
          wrap.appendChild(el);
          const u = document.createElement('span'); u.className = 'unit'; u.textContent = it.unit || ''; wrap.appendChild(u);
          row.appendChild(wrap);
        }
        el.id = id;
        if (it.hint) el.title = it.hint;
        inputs[it.key] = el;
        host.appendChild(row);
      }
    }
    const ps = $('#preset');
    for (const [k, t] of PRESETS) { const o = document.createElement('option'); o.value = k; o.textContent = t; ps.appendChild(o); }
    const oc = document.createElement('option'); oc.value = 'custom'; oc.textContent = 'Custom'; oc.hidden = true; ps.appendChild(oc);
    ps.addEventListener('change', () => {
      const p = PRESETS.find(x => x[0] === ps.value);
      if (!p) return;
      for (const k of PRESET_KEYS) vals[k] = DEF[k];
      Object.assign(vals, p[2]);
      syncInputs(); save();
    });

    const cs = $('#chrom');
    H.CHROMOSOMES.Lm.forEach((L, i) => { const o = document.createElement('option'); o.value = String(i); o.textContent = `Chromosome ${i + 1}`; cs.appendChild(o); });
    const cc = document.createElement('option'); cc.value = 'custom'; cc.textContent = 'Custom length'; cs.appendChild(cc);
    cs.addEventListener('change', () => {
      vals.chrom = cs.value;
      if (cs.value !== 'custom') { vals.L = H.CHROMOSOMES.Lm[+cs.value]; vals.Ls = H.CHROMOSOMES.Ls[+cs.value]; }
      syncInputs(); save();
    });

    $('#btnReset').addEventListener('click', () => { Object.assign(vals, DEF); syncInputs(); save(); });
  }

  function parseVal(it, v) {
    if (it.key === 't_exp') return v === 'true';
    return v;
  }

  function afterChange(key) {
    if (key === 'L' || key === 'Ls') {
      const c = vals.chrom;
      if (c !== 'custom' && (vals.L !== H.CHROMOSOMES.Lm[+c] || vals.Ls !== H.CHROMOSOMES.Ls[+c])) vals.chrom = 'custom';
    }
    syncInputs(true); save();
  }

  function syncInputs(skipValues) {
    for (const [k, el] of Object.entries(inputs)) {
      if (!skipValues) { el.value = String(vals[k]); el.style.borderColor = ''; }
      el.classList.toggle('changed', vals[k] !== DEF[k] && !(k === 'L' || k === 'Ls'));
    }
    $('#chrom').value = vals.chrom;
    const match = PRESETS.find(([, , set]) => PRESET_KEYS.every(k => vals[k] === (k in set ? set[k] : DEF[k])));
    $('#preset').value = match ? match[0] : 'custom';
  }

  // Model parameters for one run. chrom: chromosome index for whole-cell runs.
  function modelParams(chrom) {
    const L = chrom == null ? vals.L : H.CHROMOSOMES.Lm[chrom];
    const Ls = chrom == null ? vals.Ls : H.CHROMOSOMES.Ls[chrom];
    return {
      L: L * vals.length_ratio, Ls: Ls * vals.length_ratio, density: vals.density,
      u0: vals.u0, C0: vals.C0, C0_noise: vals.C0_noise, dosage: vals.dosage,
      t_C0_ratio2: vals.t_C0_ratio2, t_L: vals.t_L, t_exp: vals.t_exp,
      D: vals.D, a_nodes: vals.a_nodes, b_nodes: vals.b_nodes, K: vals.K, n_c: vals.n_c,
      T: vals.T_h * 3600, m: vals.m, co_frac: vals.co_frac,
    };
  }
  function tolerances() { return vals.tol === 'precise' ? { rtol: 1e-7, atol: 1e-10 } : { rtol: 1e-5, atol: 1e-8 }; }

  // ── Worker pool ────────────────────────────────────────────────────────
  // Runs jobs in Web Workers; falls back to the main thread where workers are unavailable (e.g. file://).
  const Pool = (() => {
    const size = Math.max(1, Math.min(12, (navigator.hardwareConcurrency || 4) - 1));
    let workers = [], queue = [], fallback = false, fbBusy = false;
    const CANCELLED = new Error('cancelled');

    function spawn() {
      let w;
      try { w = new Worker('js/worker.js'); } catch (e) { fallback = true; return null; }
      w.job = null;
      w.onmessage = (ev) => {
        const job = w.job; w.job = null;
        if (job) { if (ev.data.ok) job.resolve(ev.data.result); else job.reject(new Error(ev.data.error)); }
        pump();
      };
      w.onerror = (ev) => {
        ev.preventDefault();
        const job = w.job; w.job = null;
        w.terminate(); workers = workers.filter(x => x !== w);
        if (!workers.length) fallback = true;
        if (job) queue.unshift(job);
        pump();
      };
      return w;
    }
    function pump() {
      if (fallback) {
        if (fbBusy || !queue.length) return;
        fbBusy = true;
        const job = queue.shift();
        setTimeout(() => {
          try { job.resolve(H.runJob(job.msg)); } catch (e) { job.reject(e); }
          fbBusy = false; pump();
        }, 0);
        return;
      }
      for (const w of workers) if (!w.job && queue.length) { w.job = queue.shift(); w.postMessage(w.job.msg); }
    }
    function run(msg, parallel = size) {
      return new Promise((resolve, reject) => {
        queue.push({ msg, resolve, reject });
        while (!fallback && workers.length < parallel) { const w = spawn(); if (!w) break; workers.push(w); }
        pump();
      });
    }
    function cancel() {
      for (const j of queue) j.reject(CANCELLED);
      queue = [];
      for (const w of workers) { if (w.job) w.job.reject(CANCELLED); w.terminate(); }
      workers = [];
    }
    return { run, cancel, size, CANCELLED, get usingWorkers() { return !fallback; } };
  })();

  // ── Status bar ─────────────────────────────────────────────────────────
  function status(text, err) { const s = $('#statusText'); s.textContent = text; s.classList.toggle('err', !!err); }
  function hoverInfo(text) { $('#hoverInfo').textContent = text || ''; }
  const f1 = (v) => v.toFixed(1), f2 = (v) => v.toFixed(2);

  function cards(host, list) {
    host.innerHTML = '';
    for (const c of list) {
      const d = document.createElement('div'); d.className = 'stat';
      d.innerHTML = `<div class="k"></div><div class="v"></div><div class="s"></div>`;
      d.children[0].textContent = c.k; d.children[1].textContent = c.v; d.children[2].textContent = c.s || '';
      if (c.small) d.children[1].classList.add('small');
      host.appendChild(d);
    }
  }

  // ── Single bivalent ────────────────────────────────────────────────────
  let single = null, hover = -1;
  const NOUT = 240;

  async function runSingle() {
    const seed = Math.max(1, Math.round(Number($('#seed').value) || 1));
    $('#seed').value = seed;
    const params = modelParams(null);
    const T = params.T;
    const outTimes = []; for (let k = 0; k <= NOUT; k++) outTimes.push(T * (k / NOUT) * (k / NOUT));
    $('#btnRun').disabled = true;
    status('Simulating…');
    try {
      const res = await Pool.run({ kind: 'single', params, seed, opts: Object.assign({ outTimes, scBins: 240 }, tolerances()) }, 1);
      res.params = params;
      res.cosSet = new Set(res.cos);
      single = res; hover = -1;
      buildHeatmap();
      drawSingle();
      singleCards();
      $('#btnExportSingle').disabled = false;
      status(`Done: seed ${seed}, ${res.stats.steps.toLocaleString()} solver steps in ${(res.ms / 1000).toFixed(2)} s`);
    } catch (e) {
      if (e !== Pool.CANCELLED) status('Simulation failed: ' + e.message, true);
    } finally {
      $('#btnRun').disabled = false;
    }
  }

  function singleCards() {
    const r = single;
    let tot = 0; for (const v of r.final) tot += v;
    const pos = r.cos.map(j => f1(r.x[j])).join(', ');
    cards($('#singleCards'), [
      { k: 'SC length', v: f1(r.L) + ' µm', s: `seed ${r.seed}` },
      { k: 'Recombination intermediates', v: String(r.N), s: `${f2(r.params.density)} per µm` },
      { k: 'Crossovers', v: String(r.cos.length), s: r.cos.length ? `at ${pos} µm` : 'none called' },
      { k: 'HEI10 in crossovers', v: Math.round(100 * r.cos.reduce((s, j) => s + r.final[j], 0) / tot) + '%', s: 'of HEI10 at RIs at the end' },
    ]);
    $('#finalNote').textContent = `CO threshold ${Math.round(r.params.co_frac * 100)}% of max`;
  }

  // SC concentration image: one row per recorded time, one column per SC bin.
  let heat = null;
  function buildHeatmap() {
    const r = single, rows = r.sc.length, cols = r.sc[0].length;
    let lo = Infinity, hi = 0;
    for (const row of r.sc) for (const v of row) { if (v > 0) lo = Math.min(lo, v); hi = Math.max(hi, v); }
    lo = Math.max(lo, hi * 1e-3);
    const c = document.createElement('canvas'); c.width = cols; c.height = rows;
    const ctx = c.getContext('2d'), img = ctx.createImageData(cols, rows);
    const bg = [19, 22, 27], ac = [110, 128, 173];
    const span = Math.log(hi / lo) || 1;
    for (let k = 0; k < rows; k++) for (let i = 0; i < cols; i++) {
      const v = r.sc[k][i];
      const q = v > lo ? Math.min(1, Math.log(v / lo) / span) : 0;
      const a = 0.05 + 0.6 * q, o = 4 * (k * cols + i);
      img.data[o] = bg[0] + (ac[0] - bg[0]) * a; img.data[o + 1] = bg[1] + (ac[1] - bg[1]) * a;
      img.data[o + 2] = bg[2] + (ac[2] - bg[2]) * a; img.data[o + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
    heat = c;
  }

  function timeAxis(Th) {
    const sqrt = $('#kymoTime').value === 'sqrt';
    const cand = sqrt ? [0, 0.1, 0.5, 1, 2, 4, 6, 8, 10, 15, 20, 30, 50, 100] : null;
    let ticks = null;
    if (sqrt) { ticks = cand.filter(v => v <= Th + 1e-9); if (ticks[ticks.length - 1] < Th * 0.9) ticks.push(+Th.toPrecision(3)); }
    return { map: sqrt ? Math.sqrt : null, ticks };
  }

  function drawSingle() {
    const cvs = ['#cvKymo', '#cvFinal', '#cvTime'];
    if (!single) { for (const s of cvs) P.message($(s), 'Press “Run simulation” to simulate one bivalent'); return; }
    drawKymo(); drawFinal(); drawTime();
  }

  function cmax() { let mx = 0; for (const row of single.C) for (const v of row) mx = Math.max(mx, v); return mx; }

  function drawKymo() {
    const r = single, cv = $('#cvKymo');
    const { ctx, w, h } = P.prep(cv);
    const Th = r.params.T / 3600, ta = timeAxis(Th);
    const f = P.frame(ctx, w, h, { x: [0, r.L], y: [0, Th], yflip: true, ymap: ta.map, yticks: ta.ticks, xlabel: 'Position along SC (µm)', ylabel: 'Time (h)' });
    const { box } = f, ts = r.t.map(t => t / 3600);
    // SC shading
    ctx.imageSmoothingEnabled = true;
    if (ta.map) ctx.drawImage(heat, f.X(0), box.t, f.X(r.L) - f.X(0), box.b - box.t);
    else for (let k = 0; k < ts.length - 1; k++) {
      const ya = f.Y(ts[k]), yb = f.Y(ts[k + 1]);
      ctx.drawImage(heat, 0, k, heat.width, 1, f.X(0), ya, f.X(r.L) - f.X(0), Math.max(0.5, yb - ya));
    }
    // RI strips
    const mx = cmax();
    const order = [...Array(r.N).keys()].sort((a, b) => (r.cosSet?.has(a) ? 1 : 0) - (r.cosSet?.has(b) ? 1 : 0));
    for (const j of order) {
      const x = f.X(r.x[j]), co = r.cosSet?.has(j);
      for (let k = 0; k < ts.length - 1; k++) {
        const q = Math.sqrt(Math.max(0, r.C[k][j]) / mx);
        const wd = 1.2 + 10 * q;
        const ya = f.Y(ts[k]), yb = f.Y(ts[k + 1]);
        ctx.globalAlpha = 0.3 + 0.7 * q;
        ctx.fillStyle = j === hover ? '#ffffff' : co ? COL.gold : COL.ri;
        ctx.fillRect(x - wd / 2, ya, wd, yb - ya + 0.5);
      }
    }
    ctx.globalAlpha = 1;
    single.kymoFrame = f;
  }

  function drawFinal() {
    const r = single, cv = $('#cvFinal');
    const { ctx, w, h } = P.prep(cv);
    let mx = 0; for (const v of r.final) mx = Math.max(mx, v);
    const f = P.frame(ctx, w, h, { x: [0, r.L], y: [0, mx * 1.12], xlabel: 'Position along SC (µm)', ylabel: 'HEI10 at RI (a.u.)' });
    const thr = r.params.co_frac * mx;
    ctx.setLineDash([4, 4]); ctx.strokeStyle = COL.accent2; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(f.box.l, f.Y(thr)); ctx.lineTo(f.box.r, f.Y(thr)); ctx.stroke(); ctx.setLineDash([]);
    ctx.fillStyle = COL.accent2; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
    ctx.fillText('CO threshold', f.box.r - 2, f.Y(thr) - 2);
    for (let j = 0; j < r.N; j++) {
      const x = f.X(r.x[j]), y = f.Y(r.final[j]), co = r.cosSet.has(j);
      const c = j === hover ? '#ffffff' : co ? COL.gold : COL.ri;
      ctx.strokeStyle = c; ctx.lineWidth = co ? 2 : 1.2; ctx.globalAlpha = co || j === hover ? 1 : 0.6;
      ctx.beginPath(); ctx.moveTo(x, f.box.b); ctx.lineTo(x, y); ctx.stroke();
      ctx.fillStyle = c; ctx.beginPath(); ctx.arc(x, y, co ? 4 : 2.5, 0, 2 * Math.PI); ctx.fill();
    }
    ctx.globalAlpha = 1;
    single.finalFrame = f;
  }

  function drawTime() {
    const r = single, cv = $('#cvTime');
    const { ctx, w, h } = P.prep(cv);
    const log = $('#tcScale').value === 'log';
    let mx = 0, mn = Infinity;
    for (const row of r.C) for (const v of row) { mx = Math.max(mx, v); if (v > 0) mn = Math.min(mn, v); }
    const Th = r.params.T / 3600, ta = timeAxis(Th);
    const y0 = log ? Math.max(mn * 0.8, mx * 1e-4) : 0;
    const f = P.frame(ctx, w, h, { x: [0, Th], xmap: ta.map, xticks: ta.ticks, y: [y0, log ? mx * 1.6 : mx * 1.1], ylog: log, xlabel: 'Time (h)', ylabel: 'HEI10 at RI (a.u.)' });
    const ts = r.t.map(t => t / 3600);
    ctx.save(); ctx.beginPath(); ctx.rect(f.box.l, f.box.t, f.box.r - f.box.l, f.box.b - f.box.t); ctx.clip();
    const line = (j) => {
      ctx.beginPath();
      for (let k = 0; k < ts.length; k++) { const X = f.X(ts[k]), Y = f.Y(Math.max(y0, r.C[k][j])); if (k) ctx.lineTo(X, Y); else ctx.moveTo(X, Y); }
      ctx.stroke();
    };
    ctx.lineWidth = 1; ctx.strokeStyle = COL.ri; ctx.globalAlpha = 0.45;
    for (let j = 0; j < r.N; j++) if (!r.cosSet.has(j)) line(j);
    ctx.globalAlpha = 1; ctx.lineWidth = 1.8; ctx.strokeStyle = COL.gold;
    for (const j of r.cos) line(j);
    if (hover >= 0) { ctx.strokeStyle = '#ffffff'; ctx.lineWidth = 2; line(hover); }
    ctx.restore();
  }

  function onSingleHover(ev, frameKey) {
    if (!single || !single[frameKey]) return;
    const rect = ev.currentTarget.getBoundingClientRect(), f = single[frameKey];
    const px = ev.clientX - rect.left;
    let best = -1, bd = 10;
    for (let j = 0; j < single.N; j++) { const d = Math.abs(f.X(single.x[j]) - px); if (d < bd) { bd = d; best = j; } }
    if (best !== hover) {
      hover = best; drawSingle();
      if (best >= 0) {
        const r = single;
        hoverInfo(`RI ${best + 1} of ${r.N} · x = ${f2(r.x[best])} µm · HEI10 ${f2(r.C0[best])} → ${f2(r.final[best])} a.u.${r.cosSet.has(best) ? ' · crossover' : ''}`);
      } else hoverInfo('');
    }
  }

  function exportSingle() {
    const r = single;
    const lines = ['RI,position_um,relative_position,initial_HEI10,final_HEI10,crossover'];
    for (let j = 0; j < r.N; j++) lines.push([j + 1, r.x[j].toFixed(4), (r.x[j] / r.L).toFixed(4), r.C0[j].toFixed(5), r.final[j].toFixed(5), r.cosSet.has(j) ? 1 : 0].join(','));
    download(`hei10sim_seed${r.seed}.csv`, header(r.params, { seed: r.seed, SC_length_um: r.L.toFixed(4) }) + lines.join('\n') + '\n');
  }

  // ── Many bivalents ─────────────────────────────────────────────────────
  let batch = null;

  async function runBatch() {
    const n = Math.max(1, Math.min(20000, Math.round(Number($('#batchN').value) || 1)));
    const seed0 = Math.max(1, Math.round(Number($('#batchSeed').value) || 1));
    $('#batchN').value = n; $('#batchSeed').value = seed0;
    const cell = $('#batchUnit').value === 'cell';
    const jobs = [];
    for (let i = 0; i < n; i++) {
      if (cell) for (let c = 0; c < 5; c++) jobs.push({ unit: i, chrom: c, params: modelParams(c), seed: (seed0 + i) * 8 + c });
      else jobs.push({ unit: i, chrom: vals.chrom === 'custom' ? null : +vals.chrom, params: modelParams(null), seed: seed0 + i });
    }
    batch = { cell, n, seed0, jobs, recs: new Array(jobs.length), done: 0, t0: performance.now(), params: jobs[0].params, running: true };
    $('#btnBatch').disabled = true; $('#btnCancel').disabled = false; $('#btnExportBatch').disabled = true;
    $('#progress').hidden = false; setProgress(0);
    $('#hNumTitle').textContent = cell ? 'Crossovers per cell' : 'Crossovers per bivalent';
    status(`Simulating ${jobs.length.toLocaleString()} bivalents on ${Pool.usingWorkers ? Pool.size + ' threads' : 'the main thread'}…`);
    const tol = tolerances();
    const b = batch;
    const all = jobs.map((jb, idx) => Pool.run({ kind: 'batch', params: jb.params, seed: jb.seed, opts: tol, tag: idx }).then(res => {
      if (b !== batch) return;
      b.recs[idx] = { unit: jb.unit, chrom: jb.chrom, seed: jb.seed, L: res.L, N: res.N, cos: res.cos.map(j => res.x[j]) };
      b.done++;
      setProgress(b.done / jobs.length);
      scheduleBatchDraw();
    }));
    try {
      await Promise.all(all);
      status(`Done: ${jobs.length.toLocaleString()} bivalents in ${((performance.now() - b.t0) / 1000).toFixed(1)} s`);
    } catch (e) {
      if (e === Pool.CANCELLED) status(`Cancelled after ${b.done.toLocaleString()} of ${jobs.length.toLocaleString()} bivalents`);
      else { Pool.cancel(); status('Simulation failed: ' + e.message, true); }
    } finally {
      b.running = false;
      $('#btnBatch').disabled = false; $('#btnCancel').disabled = true; $('#progress').hidden = true;
      $('#btnExportBatch').disabled = !b.done;
      drawBatch();
    }
  }

  function setProgress(q) { $('#progress > div').style.width = (100 * q).toFixed(1) + '%'; }
  let drawPending = false;
  function scheduleBatchDraw() {
    if (drawPending) return;
    drawPending = true;
    setTimeout(() => { drawPending = false; drawBatch(); }, 250);
  }

  function batchStats() {
    const recs = batch.recs.filter(Boolean);
    const nco = recs.map(r => r.cos.length);
    const mean = nco.reduce((a, b) => a + b, 0) / (nco.length || 1);
    const sd = Math.sqrt(nco.reduce((a, b) => a + (b - mean) ** 2, 0) / Math.max(1, nco.length - 1));
    let units = null;
    if (batch.cell) {
      const by = new Map();
      for (const r of recs) { const u = by.get(r.unit) || { n: 0, co: 0 }; u.n++; u.co += r.cos.length; by.set(r.unit, u); }
      units = [...by.values()].filter(u => u.n === 5).map(u => u.co);
    }
    return { recs, nco, mean, sd, units };
  }

  function drawBatch() {
    const ids = ['#cvNum', '#cvPos', '#cvDist', '#cvLen'];
    if (!batch || !batch.done) {
      for (const s of ids) P.message($(s), 'Press “Run” to simulate many bivalents');
      cards($('#batchCards'), []);
      return;
    }
    const S = batchStats(), { recs } = S;
    const counts = S.units || S.nco;

    // Summary cards
    const list = [{ k: 'Bivalents simulated', v: recs.length.toLocaleString(), s: batch.running ? `of ${batch.jobs.length.toLocaleString()}` : '' }];
    if (S.units) {
      const m = S.units.reduce((a, b) => a + b, 0) / (S.units.length || 1);
      const sd = Math.sqrt(S.units.reduce((a, b) => a + (b - m) ** 2, 0) / Math.max(1, S.units.length - 1));
      list.push({ k: 'Crossovers per cell', v: S.units.length ? f2(m) : '–', s: S.units.length ? `± ${f2(sd)} s.d., ${S.units.length} cells` : '' });
      const per = [0, 1, 2, 3, 4].map(c => { const a = recs.filter(r => r.chrom === c); return a.length ? f2(a.reduce((s, r) => s + r.cos.length, 0) / a.length) : '–'; });
      list.push({ k: 'Per chromosome', v: per.join('  '), s: 'mean COs on chromosomes 1–5', small: true });
    } else {
      list.push({ k: 'Crossovers per bivalent', v: f2(S.mean), s: `± ${f2(S.sd)} s.d.` });
    }
    const zero = S.nco.filter(v => v === 0).length;
    list.push({ k: 'Bivalents with no CO', v: (100 * zero / recs.length).toFixed(1) + '%', s: `${zero} of ${recs.length}` });
    list.push({ k: 'Mean SC length', v: f1(recs.reduce((s, r) => s + r.L, 0) / recs.length) + ' µm' });
    cards($('#batchCards'), list);

    // Crossover number
    const maxK = Math.max(1, ...counts);
    const hist = new Array(maxK + 1).fill(0); for (const v of counts) hist[v]++;
    const tot = counts.length || 1;
    P.bars($('#cvNum'), hist.map((c, k) => ({ x0: k - 0.5, x1: k + 0.5, y: c / tot })), {
      x: [-0.5, maxK + 0.5], xticks: tickInts(maxK), xlabel: batch.cell ? 'Crossovers per cell' : 'Crossovers per bivalent', ylabel: batch.cell ? 'Fraction of cells' : 'Fraction of bivalents', color: COL.accent,
    });

    // Positions
    const filt = $('#posFilter').value;
    const pos = new Array(10).fill(0); let np = 0;
    for (const r of recs) {
      const k = r.cos.length;
      if (filt !== 'all' && (filt === '3' ? k < 3 : k !== +filt)) continue;
      for (const x of r.cos) { pos[Math.min(9, Math.floor(10 * x / r.L))]++; np++; }
    }
    if (np) P.bars($('#cvPos'), pos.map((c, i) => ({ x0: i / 10, x1: (i + 1) / 10, y: c / np })), {
      x: [0, 1], xlabel: `Relative position along SC (${np.toLocaleString()} COs)`, ylabel: 'Fraction of COs', color: COL.gold,
    });
    else P.message($('#cvPos'), 'No crossovers in this group');

    // Distances between adjacent COs
    const d = [];
    for (const r of recs) for (let i = 1; i < r.cos.length; i++) d.push(r.cos[i] - r.cos[i - 1]);
    if (d.length) {
      const bw = 2, maxD = Math.max(...d), nb = Math.max(1, Math.ceil(maxD / bw));
      const hd = new Array(nb).fill(0); for (const v of d) hd[Math.min(nb - 1, Math.floor(v / bw))]++;
      const mean = d.reduce((a, b) => a + b, 0) / d.length;
      P.bars($('#cvDist'), hd.map((c, i) => ({ x0: i * bw, x1: (i + 1) * bw, y: c / d.length })), {
        x: [0, nb * bw], xlabel: `Distance (µm), mean ${f1(mean)} µm, ${d.length.toLocaleString()} pairs`, ylabel: 'Fraction of CO pairs', color: COL.accent2,
      });
    } else P.message($('#cvDist'), 'No bivalents with two or more crossovers yet');

    drawLen(recs);
  }

  function tickInts(max) { const step = Math.max(1, Math.ceil(max / 12)); const t = []; for (let k = 0; k <= max; k += step) t.push(k); return t; }

  function drawLen(recs) {
    const cv = $('#cvLen');
    const { ctx, w, h } = P.prep(cv);
    const Ls = recs.map(r => r.L), lo = Math.floor(Math.min(...Ls)) - 1, hi = Math.ceil(Math.max(...Ls)) + 1;
    const maxK = Math.max(1, ...recs.map(r => r.cos.length));
    const f = P.frame(ctx, w, h, { x: [lo, hi], y: [-0.5, maxK + 0.5], yticks: tickInts(maxK), xlabel: 'SC length (µm)', ylabel: 'Crossovers per bivalent' });
    const rng = H.makeRng(7);
    ctx.fillStyle = COL.accent; ctx.globalAlpha = Math.max(0.08, Math.min(0.5, 40 / recs.length));
    for (const r of recs) { ctx.beginPath(); ctx.arc(f.X(r.L), f.Y(r.cos.length + (rng.uniform() - 0.5) * 0.5), 2, 0, 2 * Math.PI); ctx.fill(); }
    ctx.globalAlpha = 1;
    const bins = new Map();
    for (const r of recs) { const b = Math.floor(r.L / 2); const a = bins.get(b) || []; a.push(r.cos.length); bins.set(b, a); }
    const pts = [...bins.entries()].filter(([, a]) => a.length >= 3).sort((a, b) => a[0] - b[0]).map(([b, a]) => {
      const m = a.reduce((s, v) => s + v, 0) / a.length;
      const sd = Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / Math.max(1, a.length - 1));
      return { x: b * 2 + 1, m, sd };
    });
    ctx.strokeStyle = COL.gold; ctx.fillStyle = COL.gold; ctx.lineWidth = 1.5;
    for (const p of pts) { ctx.beginPath(); ctx.moveTo(f.X(p.x), f.Y(p.m - p.sd)); ctx.lineTo(f.X(p.x), f.Y(p.m + p.sd)); ctx.stroke(); }
    ctx.lineWidth = 2; ctx.beginPath();
    pts.forEach((p, i) => (i ? ctx.lineTo(f.X(p.x), f.Y(p.m)) : ctx.moveTo(f.X(p.x), f.Y(p.m))));
    ctx.stroke();
    for (const p of pts) { ctx.beginPath(); ctx.arc(f.X(p.x), f.Y(p.m), 3, 0, 2 * Math.PI); ctx.fill(); }
  }

  function exportBatch() {
    const recs = batch.recs.filter(Boolean);
    const lines = [(batch.cell ? 'cell,chromosome,' : 'bivalent,') + 'seed,SC_length_um,n_RI,n_CO,CO_positions_um'];
    for (const r of recs) lines.push([r.unit + 1, ...(batch.cell ? [r.chrom + 1] : []), r.seed, r.L.toFixed(4), r.N, r.cos.length, r.cos.map(x => x.toFixed(3)).join(';')].join(','));
    const extra = { mode: batch.cell ? 'whole cells (chromosomes 1-5; SC length per chromosome)' : 'bivalents', first_seed: batch.seed0 };
    download(`hei10sim_${batch.cell ? 'cells' : 'bivalents'}_${recs.length}.csv`, header(batch.params, extra) + lines.join('\n') + '\n');
  }

  // ── CSV helpers ────────────────────────────────────────────────────────
  function header(p, extra) {
    const kv = Object.assign({}, extra, p, { tolerance: vals.tol });
    return '# HEI10Sim (https://morgangroup-jic.github.io/HEI10/), ' + new Date().toISOString() + '\n' +
      '# ' + Object.entries(kv).map(([k, v]) => `${k}=${typeof v === 'number' ? +v.toPrecision(6) : v}`).join(', ') + '\n';
  }
  function download(name, text) {
    const url = URL.createObjectURL(new Blob([text], { type: 'text/csv' }));
    const a = document.createElement('a'); a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  // ── Tabs, events, start-up ─────────────────────────────────────────────
  function showTab(name) {
    for (const b of document.querySelectorAll('.tabs button')) b.classList.toggle('on', b.dataset.tab === name);
    for (const p of document.querySelectorAll('.pane')) p.hidden = p.id !== 'pane-' + name;
    try { localStorage.setItem('hei10sim.tab', name); } catch (e) { /* storage unavailable */ }
    redraw();
  }
  function redraw() {
    if (!$('#pane-single').hidden) drawSingle();
    if (!$('#pane-batch').hidden) drawBatch();
  }

  load();
  buildControls();
  syncInputs();
  for (const b of document.querySelectorAll('.tabs button')) b.addEventListener('click', () => showTab(b.dataset.tab));
  $('#btnRun').addEventListener('click', runSingle);
  $('#btnRandSeed').addEventListener('click', () => { $('#seed').value = 1 + Math.floor(Math.random() * 99999); runSingle(); });
  $('#seed').addEventListener('keydown', (e) => { if (e.key === 'Enter') runSingle(); });
  $('#btnExportSingle').addEventListener('click', exportSingle);
  $('#btnBatch').addEventListener('click', runBatch);
  $('#btnCancel').addEventListener('click', () => Pool.cancel());
  $('#btnExportBatch').addEventListener('click', exportBatch);
  $('#posFilter').addEventListener('change', drawBatch);
  $('#kymoTime').addEventListener('change', drawSingle);
  $('#tcScale').addEventListener('change', drawSingle);
  $('#cvKymo').addEventListener('mousemove', (e) => onSingleHover(e, 'kymoFrame'));
  $('#cvFinal').addEventListener('mousemove', (e) => onSingleHover(e, 'finalFrame'));
  for (const s of ['#cvKymo', '#cvFinal']) $(s).addEventListener('mouseleave', () => { if (hover >= 0) { hover = -1; hoverInfo(''); drawSingle(); } });
  let rt = null;
  new ResizeObserver(() => { clearTimeout(rt); rt = setTimeout(redraw, 60); }).observe($('#main'));

  let tab = 'single';
  try { tab = localStorage.getItem('hei10sim.tab') || 'single'; } catch (e) { /* storage unavailable */ }
  showTab(['single', 'batch', 'about'].includes(tab) ? tab : 'single');
  // Canvas text uses the web fonts: redraw once they have loaded.
  if (document.fonts) document.fonts.ready.then(redraw);
  runSingle();
})();
