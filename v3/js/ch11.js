/* Chapter 11 — What Can DFT Not Do? */
(function () {
  'use strict';
  const TAU = Math.PI * 2;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const lerp = (a, b, t) => a + (b - a) * t;
  const fx = (v, d = 3) => (Math.abs(v) < 0.5 * Math.pow(10, -d) ? 0 : v).toFixed(d);

  function hud(api, l, r, host) {
    (host || api.viz).insertAdjacentHTML('beforeend', `<div class="hud"><span>${l || ''}</span><span>${r || ''}</span></div>`);
  }
  function sub(host, css) { const d = document.createElement('div'); d.style.cssText = 'position:absolute;' + css; host.appendChild(d); return d; }
  function rr(ctx, x, y, w, h, r) {
    ctx.beginPath(); ctx.moveTo(x + r, y); ctx.arcTo(x + w, y, x + w, y + h, r); ctx.arcTo(x + w, y + h, x, y + h, r);
    ctx.arcTo(x, y + h, x, y, r); ctx.arcTo(x, y, x + w, y, r); ctx.closePath();
  }
  function legend(ctx, x, y, items) {
    let cx = x;
    ctx.save(); ctx.font = DFT.draw.font(13);
    items.forEach((it) => {
      ctx.strokeStyle = it.c; ctx.fillStyle = it.c; ctx.lineWidth = 3; ctx.setLineDash(it.dash || []);
      if (it.box) ctx.fillRect(cx, y - 6, 18, 12); else { ctx.beginPath(); ctx.moveTo(cx, y); ctx.lineTo(cx + 20, y); ctx.stroke(); }
      ctx.setLineDash([]);
      ctx.fillStyle = DFT.col.fg2; ctx.textBaseline = 'middle'; ctx.textAlign = 'left'; ctx.fillText(it.t, cx + 26, y);
      cx += 26 + ctx.measureText(it.t).width + 22;
    });
    ctx.restore();
  }

  /* ================================================================== exactly solvable two-electron model
     H = Σ_i [−½ d²/dx_i² + ½ x_i²] + λ / sqrt((x1−x2)² + 1)   (1D "harmonium", soft-Coulomb)
     Exact singlet ground state by imaginary-time relaxation on a G×G grid; exchange-only KS (= HF for
     two electrons); exact KS potential by inversion of the exact density. Shared by slides 1–3. */
  const TE = (function () {
    const G = 56, Lb = 5.5, h = (2 * Lb) / (G + 1), G2 = G * G, tau = 0.01;
    const x = new Float64Array(G); for (let i = 0; i < G; i++) x[i] = -Lb + (i + 1) * h;
    const w = (u) => 1 / Math.sqrt(u * u + 1);
    const cache = new Map(), hfCache = new Map(), ksCache = new Map();
    const key = (l) => l.toFixed(2);
    let E1e = null;
    const e1 = () => { if (E1e == null) E1e = DFT.num.schrodinger1D(x, x.map((v) => 0.5 * v * v), 1).E[0]; return E1e; };
    function normalize(p) { let s = 0; for (let k = 0; k < G2; k++) s += p[k] * p[k]; const f = 1 / Math.sqrt(s * h * h); for (let k = 0; k < G2; k++) p[k] *= f; }
    function nearest(lam) { let best = null, bd = 1e9; cache.forEach((v) => { const d = Math.abs(v.lam - lam); if (d < bd) { bd = d; best = v; } }); return best; }
    function makeJob(lam, init) {
      const V = new Float64Array(G2);
      for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) V[i * G + j] = 0.5 * (x[i] * x[i] + x[j] * x[j]) + lam * w(x[i] - x[j]);
      let psi;
      const nb = init || (nearest(lam) || {}).psi;
      if (nb) psi = Float64Array.from(nb);
      else { psi = new Float64Array(G2); for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) psi[i * G + j] = Math.exp(-(x[i] * x[i] + x[j] * x[j]) / 2); }
      normalize(psi);
      return { lam, V, psi, Hp: new Float64Array(G2), E: 0, res: 1, steps: 0, done: false };
    }
    function applyH(p, V, out) {
      const c = 0.5 / (h * h);
      for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) {
        const k = i * G + j; let lap = -4 * p[k];
        if (i > 0) lap += p[k - G]; if (i < G - 1) lap += p[k + G]; if (j > 0) lap += p[k - 1]; if (j < G - 1) lap += p[k + 1];
        out[k] = -c * lap + V[k] * p[k];
      }
    }
    function run(job, n) {
      if (job.done) return;
      const { psi, Hp, V } = job;
      for (let s = 0; s < n; s++) {
        applyH(psi, V, Hp);
        let nn = 0;
        for (let k = 0; k < G2; k++) { psi[k] -= tau * Hp[k]; nn += psi[k] * psi[k]; }
        const f = 1 / Math.sqrt(nn * h * h); for (let k = 0; k < G2; k++) psi[k] *= f;
        job.steps++;
      }
      applyH(psi, V, Hp);
      let e = 0, nn = 0; for (let k = 0; k < G2; k++) { e += psi[k] * Hp[k]; nn += psi[k] * psi[k]; }
      job.E = e / nn;
      let r = 0; for (let k = 0; k < G2; k++) { const d = Hp[k] - job.E * psi[k]; r += d * d; }
      job.res = Math.sqrt(r / nn);
      if (job.res < 1e-6 || job.steps > 9000) { job.done = true; cache.set(key(job.lam), { lam: job.lam, E: job.E, n: density(psi), psi: Float64Array.from(psi) }); }
    }
    function density(p) { const n = new Float64Array(G); for (let i = 0; i < G; i++) { let s = 0; for (let j = 0; j < G; j++) s += p[i * G + j] * p[i * G + j]; n[i] = 2 * s * h; } return n; }
    /** exchange-only KS for two electrons in one orbital (identical to Hartree–Fock): v = ½x² + λ ∫|φ|² w */
    function hf(lam) {
      const k = key(lam); if (hfCache.has(k)) return hfCache.get(k);
      let n1 = x.map((v) => Math.exp(-v * v) / Math.sqrt(Math.PI));
      let eps = 0, phi = null;
      for (let it = 0; it < 300; it++) {
        const V = new Float64Array(G);
        for (let i = 0; i < G; i++) { let s = 0; for (let j = 0; j < G; j++) s += n1[j] * w(x[i] - x[j]); V[i] = 0.5 * x[i] * x[i] + lam * s * h; }
        const r = DFT.num.schrodinger1D(x, V, 1); phi = r.psi[0]; eps = r.E[0];
        let d = 0; const nn = new Float64Array(G);
        for (let i = 0; i < G; i++) { nn[i] = 0.5 * n1[i] + 0.5 * phi[i] * phi[i]; d += Math.abs(nn[i] - n1[i]); }
        n1 = nn; if (d * h < 1e-11) break;
      }
      let J = 0; for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) J += n1[i] * n1[j] * w(x[i] - x[j]);
      J *= h * h;
      const out = { E: 2 * eps - lam * J, eps, phi };
      hfCache.set(k, out); return out;
    }
    /** exact KS potential from the exact density: v_s = ε0 + ½ φ''/φ with φ = sqrt(n/2), ε0 = −I = E(2) − E(1) */
    function ks(lam) {
      const k = key(lam); if (ksCache.has(k)) return ksCache.get(k);
      const ent = cache.get(k); if (!ent) return null;
      const phi = Array.from(ent.n, (v) => Math.sqrt(Math.max(v, 0) / 2));
      const eps0 = ent.E - e1();
      const vs = new Float64Array(G), asy = (q) => 0.5 * q * q + lam * w(q);
      let iL = -1, iR = -1;
      for (let i = 0; i < G; i++) {
        if (ent.n[i] > 1e-4) {
          if (iL < 0) iL = i; iR = i;
          const pl = i > 0 ? phi[i - 1] : 0, pr = i < G - 1 ? phi[i + 1] : 0;
          vs[i] = eps0 + (0.5 * (pr - 2 * phi[i] + pl)) / (h * h * phi[i]);
        }
      }
      const sL = vs[iL] - asy(x[iL]), sR = vs[iR] - asy(x[iR]);
      for (let i = 0; i < iL; i++) vs[i] = asy(x[i]) + sL;
      for (let i = iR + 1; i < G; i++) vs[i] = asy(x[i]) + sR;
      const r = DFT.num.schrodinger1D(x, vs, 3);
      const out = { vs, phi, eps: r.E, psi: r.psi, eps0 };
      ksCache.set(k, out); return out;
    }
    return { G, x, h, cache, key, makeJob, run, hf, ks, e1, density };
  })();

  /** offscreen heat map helper */
  function heat(G) {
    const cv = document.createElement('canvas'); cv.width = G; cv.height = G;
    const g = cv.getContext('2d'), img = g.createImageData(G, G);
    return {
      cv,
      put(fn) { // fn(i, j) -> [r,g,b]; i → x1 (columns), j → x2 (rows, upward)
        for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) {
          const c = fn(i, j), p = ((G - 1 - j) * G + i) * 4;
          img.data[p] = c[0]; img.data[p + 1] = c[1]; img.data[p + 2] = c[2]; img.data[p + 3] = 255;
        }
        g.putImageData(img, 0, 0);
      },
    };
  }

  /* ================================================================== slide 1: exact Ψ vs KS determinant */
  function psiViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'exactly solvable 1D two-electron model');
    const G = TE.G, X = TE.x, h = TE.h;
    const st = { lam: 1, job: null };
    const H = [heat(G), heat(G), heat(G)];
    let shown = null; // {psi, E, n}
    function select(l) {
      st.lam = l;
      const ent = TE.cache.get(TE.key(l));
      if (ent) { st.job = null; shown = ent; }
      else { st.job = TE.makeJob(l, shown && shown.psi); }
      paint();
    }
    let info = { S: 1, dmax: 0 };
    function paint() {
      const psi = st.job ? st.job.psi : shown.psi;
      const n = TE.density(psi), phi = Array.from(n, (v) => Math.sqrt(v / 2));
      let pm = 0, dm = 0, S = 0;
      for (let k = 0; k < G * G; k++) pm = Math.max(pm, psi[k]);
      for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) { const d = psi[i * G + j] - phi[i] * phi[j]; dm = Math.max(dm, Math.abs(d)); S += psi[i * G + j] * phi[i] * phi[j]; }
      S *= h * h;
      H[0].put((i, j) => api.cmap.density(psi[i * G + j] / pm));
      H[1].put((i, j) => api.cmap.density((phi[i] * phi[j]) / pm));
      H[2].put((i, j) => api.cmap.phase((psi[i * G + j] - phi[i] * phi[j]) / (dm || 1)));
      info = { S, dmax: dm / pm, n, phi };
    }
    api.slider({ label: 'λ (interaction)', min: 0, max: 2, step: 0.25, value: st.lam, fmt: (v) => v.toFixed(2), onInput: (v) => select(v) });
    st.job = TE.makeJob(st.lam); shown = null;
    if (TE.cache.get(TE.key(st.lam))) select(st.lam); else paint();
    let frame = 0;
    api.raf(() => {
      if (st.job && !st.job.done) { TE.run(st.job, 40); if (frame++ % 3 === 0 || st.job.done) paint(); if (st.job.done) { shown = TE.cache.get(TE.key(st.job.lam)); st.job = null; paint(); } }
      const { ctx, w, h: H0 } = c; ctx.clearRect(0, 0, w, H0);
      const gap = 40, S = Math.min((w - 70 - 2 * gap) / 3, H0 * 0.42), top = 70;
      const titles = ['Ψ(x₁,x₂) exact', 'Φ_KS = φ(x₁)φ(x₂)', 'Ψ − Φ_KS  (×' + (info.dmax > 0 ? (1 / info.dmax).toFixed(0) : '1') + ')'];
      for (let k = 0; k < 3; k++) {
        const ox = 50 + k * (S + gap);
        ctx.save(); ctx.imageSmoothingEnabled = true; ctx.shadowColor = 'rgba(0,0,0,0.25)'; ctx.shadowBlur = 12;
        ctx.drawImage(H[k].cv, ox, top, S, S); ctx.restore();
        ctx.strokeStyle = api.col.line2; ctx.lineWidth = 1; ctx.strokeRect(ox - 0.5, top - 0.5, S + 1, S + 1);
        draw.text(ctx, titles[k], ox + S / 2, top - 14, { size: 14, align: 'center', color: k === 2 ? col.hot : col.fg });
        draw.text(ctx, 'x₁', ox + S - 4, top + S + 18, { size: 13, align: 'right', color: col.muted });
        draw.text(ctx, 'x₂', ox - 8, top + 12, { size: 13, align: 'right', color: col.muted });
        if (k === 2) { ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg, 0.35); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(ox, top + S); ctx.lineTo(ox + S, top); ctx.stroke(); ctx.restore(); draw.text(ctx, 'x₁ = x₂', ox + S * 0.62, top + S * 0.3, { size: 13, color: col.fg2 }); }
      }
      // density
      const P = { x: 70, y: top + S + 80, w: w - 110, h: H0 - (top + S + 80) - 44 };
      const ax = draw.axes(ctx, P, { xmin: -4.5, xmax: 4.5, ymin: 0, ymax: 1.2, xticks: 9, yticks: [0, 0.4, 0.8, 1.2], xlabel: 'x', ylabel: 'n(x): exact (line) and KS 2|φ|² (dots), identical by construction' });
      ctx.save(); ctx.beginPath(); ctx.rect(P.x, P.y - 4, P.w, P.h + 8); ctx.clip();
      draw.path(ctx, X, info.n, ax, { color: col.pos, width: 2.5, fill: DFT.rgba(col.pos, 0.15), base: 0 });
      ctx.restore();
      for (let i = 0; i < G; i += 2) if (X[i] > -4.5 && X[i] < 4.5) draw.dot(ctx, ax.sx(X[i]), ax.sy(2 * info.phi[i] * info.phi[i]), 3, col.neg);
      const busy = st.job && !st.job.done;
      const E = busy ? st.job.E : shown.E;
      api.out(`<span class="tag">λ</span> <b>${st.lam.toFixed(2)}</b> <span class="tag">E<sub>0</sub> exact</span> <b>${E.toFixed(5)} Ha</b> <span class="tag">⟨Ψ|Φ<sub>KS</sub>⟩</span> <b>${info.S.toFixed(5)}</b> ` +
        (busy ? `<span class="tag">relaxing Ψ… residual</span> <b>${st.job.res.toExponential(1)}</b>` : `<span style="color:var(--ok)">same n(x), different Ψ</span>`));
    });
  }

  /* ================================================================== slide 2: intrinsic uncertainty (exact vs exchange-only) */
  function uncertaintyViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'same 1D two-electron model');
    const LAMS = [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2];
    const fine = api.num.linspace(0, 2, 41), Ehf = Array.from(fine, (l) => TE.hf(l).E);
    const st = { lam: 1, show: 'model', job: null };
    api.seg({ label: 'reference', options: [{ value: 'model', label: 'exact known (model)' }, { value: 'real', label: 'exact unknown (reality)' }], value: st.show, onChange: (v) => { st.show = v; } });
    api.slider({ label: 'λ', min: 0, max: 2, step: 0.25, value: st.lam, fmt: (v) => v.toFixed(2), onInput: (v) => { st.lam = v; } });
    api.raf((t) => {
      const todo = LAMS.find((l) => !TE.cache.has(TE.key(l)));
      if (todo != null) { if (!st.job || st.job.lam !== todo) st.job = TE.makeJob(todo); TE.run(st.job, 70); }
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const done = LAMS.filter((l) => TE.cache.has(TE.key(l)));
      const Ex = done.map((l) => TE.cache.get(TE.key(l)).E), Ec = done.map((l, i) => 1000 * (Ex[i] - TE.hf(l).E));
      const real = st.show === 'real';
      const A = { x: 80, y: 60, w: w - 120, h: h * 0.42 };
      const ax = draw.axes(ctx, A, { xmin: 0, xmax: 2, ymin: 0.9, ymax: 2.7, xticks: 4, yticks: 4, xlabel: 'λ', ylabel: 'ground-state energy E₀ (Ha)' });
      if (!real && done.length > 1) {
        ctx.save(); ctx.beginPath();
        done.forEach((l, i) => { const p = [ax.sx(l), ax.sy(TE.hf(l).E)]; i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); });
        for (let i = done.length - 1; i >= 0; i--) ctx.lineTo(ax.sx(done[i]), ax.sy(Ex[i]));
        ctx.closePath(); ctx.fillStyle = DFT.rgba(col.hot, 0.35); ctx.fill(); ctx.restore();
      }
      draw.path(ctx, fine, Ehf, ax, { color: col.pos, width: 2.5 });
      if (!real) { draw.path(ctx, done, Ex, ax, { color: col.ok, width: 2.5 }); done.forEach((l, i) => draw.dot(ctx, ax.sx(l), ax.sy(Ex[i]), 4, col.ok, 3)); }
      else {
        const tt = api.reduceMotion ? 0 : t;
        for (let k = 0; k < 30; k++) { const l = (k / 29) * 2, e = TE.hf(l).E; const off = 0.07 * (1 + 0.5 * Math.sin(tt * 1.7 + k)); ctx.fillStyle = DFT.rgba(col.muted, 0.12); ctx.beginPath(); ctx.arc(ax.sx(l), ax.sy(e - off), 14, 0, TAU); ctx.fill(); }
        draw.text(ctx, '?  true E₀ lies somewhere below — size unknown', A.x + 20, ax.sy(2.25), { size: 15, color: col.fg2 });
      }
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg2, 0.35); ctx.setLineDash([3, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(st.lam), A.y); ctx.lineTo(ax.sx(st.lam), A.y + A.h); ctx.stroke(); ctx.restore();
      legend(ctx, A.x + 10, A.y + 14, [{ c: col.pos, t: 'approximate functional (exchange-only)' }].concat(real ? [] : [{ c: col.ok, t: 'exact (model only)' }, { c: DFT.rgba(col.hot, 0.6), t: 'missing correlation', box: true }]));
      // correlation energy
      const B = { x: 80, y: A.y + A.h + 76, w: w - 120, h: h - (A.y + A.h + 76) - 50 };
      const ax2 = draw.axes(ctx, B, { xmin: 0, xmax: 2, ymin: -60, ymax: 0, xticks: 4, yticks: [-60, -40, -20, 0], xlabel: 'λ', ylabel: 'error of the approximation  E₀ − E_x-only  (mHa)' });
      if (!real) {
        done.forEach((l, i) => { const x0 = ax2.sx(l), bw = 22; ctx.fillStyle = DFT.rgba(col.hot, 0.75); ctx.fillRect(x0 - bw / 2, ax2.sy(0), bw, ax2.sy(Math.max(-60, Ec[i])) - ax2.sy(0)); });
      } else draw.text(ctx, 'unknown without a reference — compare with experiment', B.x + B.w / 2, B.y + B.h / 2, { size: 16, align: 'center', color: col.muted });
      const k = TE.key(st.lam), ent = TE.cache.get(k), ehf = TE.hf(st.lam).E;
      api.out(`<span class="tag">λ</span> <b>${st.lam.toFixed(2)}</b> <span class="tag">E<sub>x-only</sub></span> <b>${ehf.toFixed(5)} Ha</b> ` +
        (ent ? (real ? '<span class="tag">exact</span> <b>?</b>' : `<span class="tag">E<sub>exact</sub></span> <b>${ent.E.toFixed(5)} Ha</b> <span class="tag">error</span> <b style="color:var(--hot)">${(1000 * (ent.E - ehf)).toFixed(2)} mHa = ${((ent.E - ehf) * 27.2114).toFixed(3)} eV</b>`)
          : `<span class="tag">solving exact Ψ… ${done.length}/${LAMS.length}</span>`));
    });
  }

  /* ================================================================== slide 3: excited states — KS gap vs true excitation */
  function excitedViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'same model · exact KS potential by inversion of exact n(x)');
    const X = TE.x;
    const st = { lam: 1.5, job: null };
    api.slider({ label: 'λ (interaction)', min: 0, max: 2, step: 0.25, value: st.lam, fmt: (v) => v.toFixed(2), onInput: (v) => { st.lam = v; st.job = null; } });
    const vext = Array.from(X, (q) => 0.5 * q * q);
    api.raf((t) => {
      const k = TE.key(st.lam);
      if (!TE.cache.has(k)) { if (!st.job) st.job = TE.makeJob(st.lam); TE.run(st.job, 70); }
      const K = TE.ks(st.lam);
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      if (!K) {
        draw.text(ctx, `solving the two-electron problem for λ = ${st.lam.toFixed(2)} …  residual ${st.job ? st.job.res.toExponential(1) : ''}`, w / 2, h / 2, { size: 16, align: 'center', color: col.fg2 });
        api.out('<span class="tag">computing exact ground state…</span>');
        return;
      }
      const e0 = K.eps[0], e1 = K.eps[1], e2 = K.eps[2];
      const P = { x: 70, y: 60, w: w * 0.62 - 70, h: h - 120 };
      const ymin = Math.floor((e0 - 1.2) * 2) / 2, ymax = ymin + 4.5;
      const ax = draw.axes(ctx, P, { xmin: -4.5, xmax: 4.5, ymin, ymax, xticks: 9, yticks: 5, xlabel: 'x', ylabel: 'potential / energy (Ha)' });
      ctx.save(); ctx.beginPath(); ctx.rect(P.x, P.y, P.w, P.h); ctx.clip();
      draw.path(ctx, X, vext, ax, { color: col.muted, width: 2, dash: [6, 5] });
      draw.path(ctx, X, K.vs, ax, { color: col.pos, width: 3 });
      [[e0, col.neg, K.psi[0]], [e1, col.violet, K.psi[1]], [e2, col.fg2, null]].forEach(([e, cc, p]) => {
        ctx.strokeStyle = cc; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(P.x, ax.sy(e)); ctx.lineTo(P.x + P.w, ax.sy(e)); ctx.stroke();
        if (p) { const ys = Array.from(p, (v) => e + 0.9 * v); draw.path(ctx, X, ys, ax, { color: cc, width: 2, fill: DFT.rgba(cc, 0.18), base: e }); }
      });
      ctx.restore();
      draw.text(ctx, 'ε₀', P.x + P.w + 6, ax.sy(e0) + 5, { size: 14, color: col.neg });
      draw.text(ctx, 'ε₁', P.x + P.w + 6, ax.sy(e1) + 5, { size: 14, color: col.violet });
      if (ax.sy(e2) > P.y) draw.text(ctx, 'ε₂', P.x + P.w + 6, ax.sy(e2) + 5, { size: 14, color: col.fg2 });
      legend(ctx, P.x + 10, P.y + P.h - 36, [{ c: col.pos, t: 'exact v_s' }]); legend(ctx, P.x + 10, P.y + P.h - 16, [{ c: col.muted, t: 'v_ext', dash: [6, 5] }]);
      // bars
      const bx = w * 0.7, bw = w * 0.26, by = 90, bh = h - 190;
      const vmax = 1.4, sy = (v) => by + bh - (v / vmax) * bh;
      ctx.strokeStyle = col.line2; ctx.beginPath(); ctx.moveTo(bx, by); ctx.lineTo(bx, by + bh); ctx.lineTo(bx + bw, by + bh); ctx.stroke();
      [0, 0.5, 1].forEach((v) => draw.text(ctx, v.toFixed(1), bx - 8, sy(v) + 4, { size: 13, align: 'right', color: col.muted }));
      const bars = [{ v: 1, c: col.ok, t: 'E₁ − E₀', s: 'exact' }, { v: e1 - e0, c: col.pos, t: 'ε₁ − ε₀', s: 'KS' }];
      bars.forEach((b, i) => {
        const x0 = bx + 22 + i * (bw / 2), ww = bw / 2 - 34;
        const g = ctx.createLinearGradient(0, sy(b.v), 0, by + bh); g.addColorStop(0, DFT.rgba(b.c, 0.95)); g.addColorStop(1, DFT.rgba(b.c, 0.25));
        ctx.fillStyle = g; ctx.fillRect(x0, sy(b.v), ww, by + bh - sy(b.v));
        draw.text(ctx, b.v.toFixed(3), x0 + ww / 2, sy(b.v) - 8, { size: 14, align: 'center', color: col.fg });
        draw.text(ctx, b.t, x0 + ww / 2, by + bh + 20, { size: 14, align: 'center', color: b.c });
        draw.text(ctx, b.s, x0 + ww / 2, by + bh + 38, { size: 13, align: 'center', color: col.muted });
      });
      draw.text(ctx, 'lowest excitation (Ha)', bx, by - 22, { size: 13, color: col.fg2 });
      draw.text(ctx, 'exact = ω (Kohn’s theorem)', bx, by + bh + 64, { size: 13, color: col.muted });
      const ent = TE.cache.get(k);
      api.out(`<span class="tag">λ</span> <b>${st.lam.toFixed(2)}</b> <span class="tag">ε₀ = −I</span> <b>${e0.toFixed(4)}</b> <span class="tag">(E(2)−E(1) = ${(ent.E - TE.e1()).toFixed(4)})</span> <span class="tag">KS gap ε₁−ε₀</span> <b>${(e1 - e0).toFixed(4)} Ha</b> <span class="tag">true</span> <b>1.0000 Ha</b> <span class="tag">error</span> <b style="color:var(--hot)">${((e1 - e0 - 1) * 27.2114).toFixed(2)} eV</b>`);
    });
  }

  /* ================================================================== slide 4: band gaps, experiment vs PBE */
  const GAPS = [
    { m: 'Ge', exp: 0.74, pbe: 0.0 }, { m: 'Si', exp: 1.17, pbe: 0.6 }, { m: 'GaAs', exp: 1.52, pbe: 0.5 },
    { m: 'ZnO', exp: 3.44, pbe: 0.7 }, { m: 'diamond', exp: 5.48, pbe: 4.1 }, { m: 'MgO', exp: 7.8, pbe: 4.5 },
  ];
  function gapViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', '≈ typical literature values (PBE)');
    const st = { view: 'bars', D: 0, t0: 0 };
    api.seg({ label: 'view', options: [{ value: 'bars', label: 'bars' }, { value: 'parity', label: 'PBE vs exp.' }], value: st.view, onChange: (v) => { st.view = v; st.t0 = -1; } });
    api.slider({ label: 'scissor Δ (eV)', min: 0, max: 3, step: 0.05, value: 0, fmt: (v) => v.toFixed(2), onInput: (v) => { st.D = v; } });
    api.button('Replay', () => { st.t0 = -1; });
    st.t0 = -1;
    api.raf((t) => {
      if (st.t0 < 0) st.t0 = t;
      const g = api.reduceMotion ? 1 : clamp((t - st.t0) / 1.4, 0, 1), ge = 1 - Math.pow(1 - g, 3);
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      let mae0 = 0, mae = 0;
      GAPS.forEach((d) => { mae0 += Math.abs(d.exp - d.pbe); mae += Math.abs(d.exp - (d.pbe + st.D)); });
      mae0 /= GAPS.length; mae /= GAPS.length;
      if (st.view === 'bars') {
        const A = { x: 70, y: 70, w: w - 100, h: h - 150 };
        const ax = draw.axes(ctx, A, { xmin: 0, xmax: GAPS.length, ymin: 0, ymax: 9, xticks: [], yticks: [0, 2, 4, 6, 8], ylabel: 'band gap E_g (eV)' });
        const gw = A.w / GAPS.length;
        GAPS.forEach((d, i) => {
          const x0 = A.x + i * gw + gw * 0.14, bw = gw * 0.3;
          const hE = ax.sy(0) - ax.sy(d.exp * ge), hP = ax.sy(0) - ax.sy(d.pbe * ge);
          const gr = (cc, y) => { const q = ctx.createLinearGradient(0, y, 0, ax.sy(0)); q.addColorStop(0, DFT.rgba(cc, 1)); q.addColorStop(1, DFT.rgba(cc, 0.3)); return q; };
          ctx.fillStyle = gr(col.neg, ax.sy(0) - hE); ctx.fillRect(x0, ax.sy(0) - hE, bw, hE);
          ctx.fillStyle = gr(col.pos, ax.sy(0) - hP); ctx.fillRect(x0 + bw + 6, ax.sy(0) - hP, bw, hP);
          // missing part
          ctx.save(); ctx.strokeStyle = DFT.rgba(col.hot, 0.8); ctx.setLineDash([4, 3]); ctx.lineWidth = 1.5;
          ctx.strokeRect(x0 + bw + 6, ax.sy(d.exp * ge), bw, ax.sy(d.pbe * ge) - ax.sy(d.exp * ge)); ctx.restore();
          if (st.D > 0) { ctx.save(); ctx.strokeStyle = col.violet; ctx.lineWidth = 3; const yS = ax.sy((d.pbe + st.D) * ge); ctx.beginPath(); ctx.moveTo(x0 + bw + 2, yS); ctx.lineTo(x0 + 2 * bw + 10, yS); ctx.stroke(); ctx.restore(); }
          draw.text(ctx, d.m, x0 + bw + 3, ax.sy(0) + 22, { size: 15, align: 'center', color: col.fg });
          if (g >= 1) {
            draw.text(ctx, d.exp.toFixed(2), x0 + bw / 2, ax.sy(d.exp) - 8, { size: 13, align: 'center', color: col.neg });
            draw.text(ctx, '≈' + d.pbe.toFixed(1), x0 + bw * 1.5 + 6, ax.sy(d.pbe) - 8, { size: 13, align: 'center', color: col.pos });
          }
        });
        legend(ctx, A.x + 10, h - 26, [{ c: col.neg, t: 'experiment', box: true }, { c: col.pos, t: 'PBE (GGA)', box: true }, { c: col.hot, t: 'missing gap', dash: [4, 3] }].concat(st.D > 0 ? [{ c: col.violet, t: 'PBE + Δ' }] : []));
      } else {
        const S = Math.min(w - 160, h - 140), A = { x: (w - S) / 2 + 20, y: 60, w: S, h: S };
        const ax = draw.axes(ctx, A, { xmin: 0, xmax: 9, ymin: 0, ymax: 9, xticks: [0, 2, 4, 6, 8], yticks: [0, 2, 4, 6, 8], xlabel: 'E_g experiment (eV)', ylabel: 'E_g computed (eV)' });
        ctx.save(); ctx.strokeStyle = DFT.rgba(col.ok, 0.7); ctx.setLineDash([6, 5]); ctx.beginPath(); ctx.moveTo(ax.sx(0), ax.sy(0)); ctx.lineTo(ax.sx(9), ax.sy(9)); ctx.stroke(); ctx.restore();
        draw.text(ctx, 'perfect agreement', ax.sx(6.6), ax.sy(7.3), { size: 13, color: col.ok, rotate: -Math.PI / 4 });
        GAPS.forEach((d) => {
          const px = ax.sx(d.exp), py = ax.sy(lerp(d.exp, d.pbe, ge));
          ctx.save(); ctx.strokeStyle = DFT.rgba(col.hot, 0.6); ctx.beginPath(); ctx.moveTo(px, ax.sy(d.exp)); ctx.lineTo(px, py); ctx.stroke(); ctx.restore();
          draw.dot(ctx, px, py, 6, col.pos, 3);
          if (st.D > 0) draw.dot(ctx, px, ax.sy(d.pbe + st.D), 5, col.violet, 2.5);
          draw.text(ctx, d.m, px + 10, py + 16, { size: 13, color: col.fg2 });
        });
        legend(ctx, A.x, h - 26, [{ c: col.pos, t: 'PBE' }].concat(st.D > 0 ? [{ c: col.violet, t: 'PBE + Δ (scissor)' }] : []));
      }
      api.out(`<span class="tag">mean |E<sub>g</sub><sup>exp</sup> − E<sub>g</sub><sup>PBE</sup>|</span> <b>${mae0.toFixed(2)} eV</b> <span class="tag">with scissor Δ = ${st.D.toFixed(2)} eV</span> <b>${mae.toFixed(2)} eV</b> <span class="tag">largest miss</span> <b>ZnO ${(3.44 - 0.7).toFixed(2)} eV</b>`);
    });
  }

  /* ================================================================== slide 5: E(N), derivative discontinuity */
  function enViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'model numbers (eV)');
    const I = 7, A = 2, sH = -5.6, sL = -4.2; // exact I, A; approximate (LDA-like) frontier slopes
    const cH = I + sH, cL = -A - sL;
    const Eex = (d) => (d < 0 ? -I * d : -A * d);
    const Eap = (d) => (d < 0 ? sH * d + cH * d * d : sL * d + cL * d * d);
    const Mex = (d) => (d < 0 ? -I : -A);
    const Map = (d) => (d < 0 ? sH + 2 * cH * d : sL + 2 * cL * d);
    const epsN = -I, epsN1 = -I + (sL - sH); // exact KS frontier eigenvalues (KS gap taken equal to the approximate one)
    const dxc = -A - epsN1;
    const st = { d: -0.5, showAp: true };
    api.slider({ label: 'N (electrons)', min: -1, max: 1, step: 0.01, value: st.d, fmt: (v) => (v === 0 ? 'N' : v > 0 ? 'N+' + v.toFixed(2) : 'N−' + (-v).toFixed(2)), onInput: (v) => { st.d = v; } });
    api.seg({ label: 'curves', options: [{ value: true, label: 'exact + LDA/GGA' }, { value: false, label: 'exact only' }], value: true, onChange: (v) => { st.showAp = v; } });
    const D = api.num.linspace(-1, 1, 401);
    const yE = Array.from(D, Eex), yA = Array.from(D, Eap), mE = Array.from(D, Mex), mA = Array.from(D, Map);
    const fmtN = (v) => (Math.abs(v) < 1e-9 ? 'N' : v > 0 ? 'N+1' : 'N−1');
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const d = st.d;
      const T = { x: 80, y: 56, w: w - 130, h: h * 0.38 };
      const ax = draw.axes(ctx, T, { xmin: -1, xmax: 1, ymin: -3, ymax: 8, xticks: [-1, 0, 1], yticks: [-2, 0, 2, 4, 6, 8], fmtX: fmtN, ylabel: 'E(N) − E(N₀)  (eV)' });
      if (st.showAp) draw.path(ctx, D, yA, ax, { color: col.pos, width: 2.5 });
      draw.path(ctx, D, yE, ax, { color: col.fg, width: 3 });
      [[-1, I], [0, 0], [1, -A]].forEach(([q, e]) => draw.dot(ctx, ax.sx(q), ax.sy(e), 5, col.fg, 2));
      draw.text(ctx, 'I = E(N−1) − E(N)', ax.sx(-1) + 34, ax.sy(I) + 2, { size: 13, color: col.fg2 });
      draw.text(ctx, 'A = E(N) − E(N+1)', ax.sx(1) - 10, ax.sy(-A) - 34, { size: 13, align: 'right', color: col.fg2 });
      // tangents
      const tang = (f, m, cc) => { const y0 = f(d), s = m(d), L = 0.28; ctx.save(); ctx.strokeStyle = cc; ctx.lineWidth = 2; ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(d - L), ax.sy(y0 - s * L)); ctx.lineTo(ax.sx(d + L), ax.sy(y0 + s * L)); ctx.stroke(); ctx.restore(); draw.dot(ctx, ax.sx(d), ax.sy(y0), 6, cc, 3); };
      tang(Eex, Mex, col.ok);
      if (st.showAp) tang(Eap, Map, col.pos);
      // slopes
      const B = { x: 80, y: T.y + T.h + 80, w: w - 130, h: h - (T.y + T.h + 80) - 56 };
      const bx = draw.axes(ctx, B, { xmin: -1, xmax: 1, ymin: -8, ymax: -1, xticks: [-1, 0, 1], yticks: [-8, -6, -4, -2], fmtX: fmtN, ylabel: '∂E/∂N = frontier eigenvalue (Janak)  (eV)' });
      const half = (arr, neg) => { const xs = [], ys = []; for (let i = 0; i < D.length; i++) if (neg ? D[i] < 0 : D[i] > 0) { xs.push(D[i]); ys.push(arr[i]); } return [xs, ys]; };
      if (st.showAp) { let [a1, b1] = half(mA, true); draw.path(ctx, a1, b1, bx, { color: col.pos, width: 2.5 }); [a1, b1] = half(mA, false); draw.path(ctx, a1, b1, bx, { color: col.pos, width: 2.5 }); }
      let [x1, y1] = half(mE, true); draw.path(ctx, x1, y1, bx, { color: col.fg, width: 3 }); [x1, y1] = half(mE, false); draw.path(ctx, x1, y1, bx, { color: col.fg, width: 3 });
      // discontinuity at N
      const x0 = bx.sx(0);
      const vArrow = (xx, ya, yb, cc, lab, right) => { draw.arrow(ctx, xx, bx.sy(ya), xx, bx.sy(yb), { color: cc, width: 2, head: 8 }); draw.arrow(ctx, xx, bx.sy(yb), xx, bx.sy(ya), { color: cc, width: 2, head: 8 }); draw.text(ctx, lab, xx + (right ? 10 : -10), (bx.sy(ya) + bx.sy(yb)) / 2 + 5, { size: 14, align: right ? 'left' : 'right', color: cc }); };
      vArrow(x0 - 16, epsN, epsN1, col.neg, '', false); draw.text(ctx, 'ε_{N+1} − ε_N (KS gap)', x0 - 16, bx.sy(epsN1) - 14, { size: 13, color: col.neg, align: 'right' });
      vArrow(x0 + 16, epsN1, -A, col.hot, '', true); draw.text(ctx, 'Δ_xc', x0 + 28, bx.sy(-A) + 26, { size: 13, color: col.hot });
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.neg, 0.6); ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(x0 - 40, bx.sy(epsN1)); ctx.lineTo(x0 + 40, bx.sy(epsN1)); ctx.stroke(); ctx.restore();
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg2, 0.35); ctx.setLineDash([3, 4]); [ax, bx].forEach((a) => { ctx.beginPath(); ctx.moveTo(a.sx(d), a.box.y); ctx.lineTo(a.sx(d), a.box.y + a.box.h); ctx.stroke(); }); ctx.restore();
      draw.dot(ctx, bx.sx(d), bx.sy(Mex(d)), 5, col.ok, 3);
      if (st.showAp) draw.dot(ctx, bx.sx(d), bx.sy(Map(d)), 5, col.pos, 3);
      legend(ctx, B.x, h - 18, [{ c: col.fg, t: 'exact: straight lines (PPLB)' }].concat(st.showAp ? [{ c: col.pos, t: 'LDA/GGA: smooth, convex' }] : []));
      api.out(`<span class="tag">∂E/∂N exact</span> <b>${Mex(d).toFixed(2)}</b> ` + (st.showAp ? `<span class="tag">LDA/GGA</span> <b>${Map(d).toFixed(2)} eV</b> ` : '') +
        `<span class="tag">E<sub>g</sub> = I − A</span> <b>${(I - A).toFixed(1)}</b> <span class="tag">KS gap</span> <b>${(epsN1 - epsN).toFixed(1)}</b> <span class="tag">Δ<sub>xc</sub></span> <b style="color:var(--hot)">${dxc.toFixed(1)} eV</b>` + (st.showAp ? ` <span class="tag">LDA/GGA gap</span> <b style="color:var(--pos)">${(sL - sH).toFixed(1)} eV</b>` : ''));
    });
  }

  /* ================================================================== slide 6: van der Waals, DFT-D */
  function vdwViz(api) {
    const { col, draw } = api;
    const host = api.viz;
    const top = sub(host, 'left:0;top:0;right:0;height:40%;');
    const bot = sub(host, 'left:0;top:40%;right:0;bottom:0;');
    hud(api, '', 'Ar₂ · all curves are models');
    const eps = 10.3, sig = 3.4; // LJ reference, meV / Å
    const C6 = 38420, R0 = 3.35, dd = 20; // C6 = 64.3 a.u. in meV·Å⁶; Fermi damping
    const De = 1.7, am = 1.35, Re = 4.45; // GGA-like (Morse-type, exponentially decaying) model
    const LJ = (R) => 4 * eps * (Math.pow(sig / R, 12) - Math.pow(sig / R, 6));
    const GGA = (R) => De * (Math.pow(1 - Math.exp(-am * (R - Re)), 2) - 1);
    const fd = (R) => 1 / (1 + Math.exp(-dd * (R / R0 - 1)));
    const st = { R: 3.8, D: false, s6: 1 };
    const Edisp = (R) => -st.s6 * fd(R) * C6 / Math.pow(R, 6);
    const sR = api.slider({ label: 'R (Å)', min: 3.2, max: 8, step: 0.02, value: st.R, fmt: (v) => v.toFixed(2), onInput: (v) => { st.R = v; } });
    const sg = api.seg({ label: 'dispersion', options: [{ value: false, label: 'GGA only' }, { value: true, label: 'GGA + D' }], value: false, onChange: (v) => { st.D = v; } });
    api.slider({ label: 's₆', min: 0, max: 1.5, step: 0.05, value: 1, fmt: (v) => v.toFixed(2), onInput: (v) => { st.s6 = v; } });
    api.onStep((n, init) => { st.D = n >= 1; sg.set(st.D, true); });
    void sR;
    // 3D atoms
    const T = api.three(top, { z: 9, fov: 36, spin: 0.08, rx: 0.15 });
    let A3 = null;
    if (T) {
      const { THREE, root } = T;
      const mk = (cc) => {
        const g = new THREE.Group();
        const core = new THREE.Mesh(new THREE.SphereGeometry(0.22, 24, 24), new THREE.MeshBasicMaterial({ color: DFT.col.fg }));
        const cloud = new THREE.Mesh(new THREE.SphereGeometry(1.0, 40, 40), new THREE.MeshBasicMaterial({ color: new THREE.Color(cc), transparent: true, opacity: 0.22, depthWrite: false, blending: THREE.AdditiveBlending }));
        const cloud2 = new THREE.Mesh(new THREE.SphereGeometry(0.7, 32, 32), new THREE.MeshBasicMaterial({ color: new THREE.Color(cc), transparent: true, opacity: 0.3, depthWrite: false, blending: THREE.AdditiveBlending }));
        const arrow = new THREE.ArrowHelper(new THREE.Vector3(1, 0, 0), new THREE.Vector3(0, 0, 0), 1, new THREE.Color(col.hot).getHex(), 0.25, 0.16);
        g.add(core); g.add(cloud); g.add(cloud2); g.add(arrow); root.add(g);
        return { g, cloud, cloud2, arrow };
      };
      A3 = [mk(col.neg), mk(col.neg)];
      const axm = new THREE.LineBasicMaterial({ color: new THREE.Color(col.line2), transparent: true, opacity: 0.6 });
      root.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(-5, -1.4, 0), new THREE.Vector3(5, -1.4, 0)]), axm));
    }
    const c = api.canvas(bot);
    const Rs = api.num.linspace(3.2, 8, 300);
    api.raf((t, dt) => {
      const R = st.R, tt = api.reduceMotion ? t * 0.2 : t;
      // correlated fluctuating dipoles: d_B follows d_A with coupling ∝ 1/R³
      const dA = [0.6 * Math.sin(3.1 * tt) + 0.35 * Math.sin(5.3 * tt + 1), 0.25 * Math.sin(2.3 * tt + 2), 0.2 * Math.sin(4.1 * tt)];
      const kap = Math.min(1, Math.pow(3.8 / R, 3));
      const nB = [0.6 * Math.sin(2.7 * tt + 4) + 0.3 * Math.sin(4.4 * tt), 0.25 * Math.sin(3.3 * tt + 1), 0.2 * Math.sin(3.7 * tt + 3)];
      const dB = dA.map((v, i) => kap * v + (1 - kap) * nB[i]);
      if (T && A3) {
        const sep = R * 0.62;
        [[A3[0], -sep / 2, dA], [A3[1], sep / 2, dB]].forEach(([a, x0, dp]) => {
          a.g.position.set(x0, 0, 0);
          a.cloud.position.set(-dp[0] * 0.35, -dp[1] * 0.35, -dp[2] * 0.35); a.cloud2.position.copy(a.cloud.position).multiplyScalar(1.2);
          const L = Math.hypot(dp[0], dp[1], dp[2]) + 1e-6;
          a.arrow.setDirection(new T.THREE.Vector3(dp[0] / L, dp[1] / L, dp[2] / L)); a.arrow.setLength(0.3 + 1.6 * L, 0.25, 0.16);
        });
        T.render(dt);
      }
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const P = { x: 80, y: 40, w: w - 120, h: h - 96 };
      const ax = draw.axes(ctx, P, { xmin: 3.2, xmax: 8, ymin: -14, ymax: 10, xticks: [4, 5, 6, 7, 8], yticks: [-12, -8, -4, 0, 4, 8], xlabel: 'R (Å)', ylabel: 'E(R) (meV)' });
      ctx.save(); ctx.beginPath(); ctx.rect(P.x, P.y, P.w, P.h); ctx.clip();
      ctx.strokeStyle = col.line2; ctx.beginPath(); ctx.moveTo(P.x, ax.sy(0)); ctx.lineTo(P.x + P.w, ax.sy(0)); ctx.stroke();
      draw.path(ctx, Rs, Rs.map(LJ), ax, { color: col.fg, width: 2, dash: [7, 5] });
      draw.path(ctx, Rs, Rs.map(GGA), ax, { color: col.pos, width: 2.5, alpha: st.D ? 0.5 : 1 });
      if (st.D) {
        draw.path(ctx, Rs, Rs.map(Edisp), ax, { color: col.violet, width: 2, alpha: 0.8 });
        draw.path(ctx, Rs, Rs.map((r) => GGA(r) + Edisp(r)), ax, { color: col.neg, width: 3 });
      }
      ctx.restore();
      const Ecur = GGA(R) + (st.D ? Edisp(R) : 0);
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg2, 0.4); ctx.setLineDash([3, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(R), P.y); ctx.lineTo(ax.sx(R), P.y + P.h); ctx.stroke(); ctx.restore();
      draw.dot(ctx, ax.sx(R), ax.sy(clamp(Ecur, -14, 10)), 6, st.D ? col.neg : col.pos, 3);
      ((all) => all.forEach((it, k) => legend(ctx, P.x + P.w * 0.52, P.y + P.h - 16 - 20 * (all.length - 1 - k), [it])))([{ c: col.fg, t: 'reference (LJ: ε ≈ 10.3 meV, σ ≈ 3.40 Å)', dash: [7, 5] }, { c: col.pos, t: 'GGA-like' }].concat(st.D ? [{ c: col.violet, t: 'E_disp' }, { c: col.neg, t: 'GGA + D' }] : []));
      // minimum of current model
      let best = 0; const f = st.D ? (r) => GGA(r) + Edisp(r) : GGA;
      for (let i = 1; i < Rs.length; i++) if (f(Rs[i]) < f(Rs[best])) best = i;
      api.out(`<span class="tag">R</span> <b>${R.toFixed(2)} Å</b> <span class="tag">E(R)</span> <b>${Ecur.toFixed(2)} meV</b> <span class="tag">E<sub>disp</sub></span> <b>${st.D ? Edisp(R).toFixed(2) : '0.00'} meV</b> <span class="tag">f<sub>damp</sub></span> <b>${fd(R).toFixed(3)}</b> <span class="tag">well</span> <b>${f(Rs[best]).toFixed(1)} meV at ${Rs[best].toFixed(2)} Å</b> <span class="tag">ref.</span> <b>−10.3 meV at 3.82 Å</b>`);
    });
  }

  /* ================================================================== slide 7: computational expense */
  function costViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'illustrative: all normalised to 1 min at N = 10');
    const st = { lg: 2 };
    api.slider({ label: 'N atoms', min: 0.7, max: 4, step: 0.01, value: st.lg, fmt: (v) => String(Math.round(Math.pow(10, v))), onInput: (v) => { st.lg = v; } });
    const ser = [{ p: 3, c: col.pos, t: 'standard KS-DFT ∝ N³' }, { p: 4, c: col.violet, t: 'hybrid DFT ∝ N⁴' }, { p: 7, c: col.hot, t: 'CCSD(T) ∝ N⁷' }];
    const human = (min) => {
      if (min < 1) return (min * 60).toFixed(1) + ' s';
      if (min < 120) return min.toFixed(1) + ' min'; const hr = min / 60; if (hr < 48) return hr.toFixed(1) + ' h';
      const dy = hr / 24; if (dy < 730) return dy.toFixed(0) + ' days'; const yr = dy / 365; return yr < 1e6 ? yr.toPrecision(3) + ' yr' : yr.toExponential(1) + ' yr';
    };
    const rnd = api.num.rng(5), pts = []; for (let i = 0; i < 10000; i++) pts.push([rnd(), rnd(), rnd()]);
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const N = Math.round(Math.pow(10, st.lg));
      // atom box (pseudo-3D supercell)
      const bs = Math.min(h * 0.3, 190), bx = 60, by = 56;
      const ang = api.reduceMotion ? 0.5 : 0.5 + 0.25 * Math.sin(t * 0.4);
      const proj = (p) => { const x = p[0] - 0.5, y = p[1] - 0.5, z = p[2] - 0.5; const cs = Math.cos(ang), sn = Math.sin(ang); const X = x * cs + z * sn, Z = -x * sn + z * cs; return [bx + bs * 0.6 + X * bs * 0.85, by + bs * 0.55 + y * bs * 0.85 + Z * bs * 0.18, Z]; };
      const corners = []; for (let k = 0; k < 8; k++) corners.push(proj([k & 1, (k >> 1) & 1, (k >> 2) & 1]));
      ctx.strokeStyle = DFT.rgba(col.fg2, 0.4); ctx.lineWidth = 1; ctx.beginPath();
      for (let a = 0; a < 8; a++) for (let b = a + 1; b < 8; b++) { const x = a ^ b; if (x === 1 || x === 2 || x === 4) { ctx.moveTo(corners[a][0], corners[a][1]); ctx.lineTo(corners[b][0], corners[b][1]); } }
      ctx.stroke();
      const r = clamp(5 / Math.cbrt(N), 0.8, 4);
      const cc = st.lg < 2.5 ? col.ok : st.lg < 3 ? col.pos : col.hot;
      ctx.fillStyle = DFT.rgba(cc, 0.85);
      ctx.beginPath(); for (let i = 0; i < N; i++) { const q = proj(pts[i]); ctx.moveTo(q[0] + r, q[1]); ctx.arc(q[0], q[1], r, 0, TAU); } ctx.fill();
      draw.text(ctx, `${N} atoms`, bx + bs * 0.6, by + bs * 1.25, { size: 16, align: 'center', color: cc, weight: 500 });
      const regime = N <= 300 ? 'routine (up to hundreds of atoms)' : N < 1000 ? 'demanding' : 'only on the world’s largest computers';
      draw.text(ctx, regime, bx + bs * 0.6, by + bs * 1.25 + 22, { size: 13, align: 'center', color: col.fg2 });
      // times table
      const tx = bx + bs * 1.5, ty = by + 20;
      ser.forEach((s, i) => {
        const m = Math.pow(N / 10, s.p);
        draw.text(ctx, s.t, tx, ty + i * 44, { size: 15, color: s.c, weight: 500 });
        draw.text(ctx, human(m), w - 40, ty + i * 44, { size: 18, align: 'right', color: col.fg, weight: 500 });
      });
      draw.text(ctx, 'time if 10 atoms take 1 minute', w - 40, ty + 3 * 44 - 6, { size: 13, align: 'right', color: col.muted });
      // log-log
      const P = { x: 90, y: by + bs * 1.25 + 80, w: w - 130, h: h - (by + bs * 1.25 + 80) - 50 };
      const ax = draw.axes(ctx, P, { xmin: 0.7, xmax: 4, ymin: 1e-1, ymax: 1e15, logY: true, xticks: [1, 2, 3, 4], fmtX: (v) => '10' + ['⁰', '¹', '²', '³', '⁴'][Math.round(v)], fmtY: (v) => { const e = Math.round(Math.log10(v)); return e % 3 === 0 ? '1e' + e : ''; }, xlabel: 'number of atoms N', ylabel: 'relative cost (minutes)' });
      ctx.fillStyle = DFT.rgba(col.ok, 0.07); ctx.fillRect(P.x, P.y, ax.sx(Math.log10(300)) - P.x, P.h);
      ctx.fillStyle = DFT.rgba(col.hot, 0.07); ctx.fillRect(ax.sx(3), P.y, P.x + P.w - ax.sx(3), P.h);
      draw.text(ctx, 'routine', P.x + 8, P.y + 16, { size: 13, color: col.ok });
      draw.text(ctx, 'largest computers', ax.sx(3) + 8, P.y + 16, { size: 13, color: col.hot });
      const L = api.num.linspace(0.7, 4, 120);
      ctx.save(); ctx.beginPath(); ctx.rect(P.x, P.y, P.w, P.h); ctx.clip();
      ser.forEach((s) => draw.path(ctx, L, Array.from(L, (l) => Math.pow(Math.pow(10, l) / 10, s.p)), ax, { color: s.c, width: 2.5 }));
      ctx.restore();
      ser.forEach((s) => { const y = Math.pow(N / 10, s.p); if (y < 1e15) draw.dot(ctx, ax.sx(st.lg), ax.sy(y), 5, s.c, 3); });
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg2, 0.4); ctx.setLineDash([3, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(st.lg), P.y); ctx.lineTo(ax.sx(st.lg), P.y + P.h); ctx.stroke(); ctx.restore();
      api.out(`<span class="tag">N</span> <b>${N}</b> <span class="tag">cost ratio vs N = 10:</span> <span class="tag">N³</span> <b>${Math.pow(N / 10, 3).toExponential(1)}</b> <span class="tag">N⁴</span> <b>${Math.pow(N / 10, 4).toExponential(1)}</b> <span class="tag">N⁷</span> <b>${Math.pow(N / 10, 7).toExponential(1)}</b> <span class="tag">doubling N costs</span> <b>×8 (KS)</b>`);
    });
  }

  DFT.chapter({
    n: 11,
    title: 'What Can DFT Not Do?',
    outline: ['Exact Ψ vs Kohn–Sham orbitals', 'Intrinsic uncertainty', 'Excited states', 'Band-gap underestimation', 'van der Waals interactions', 'Computational expense'],
    slides: [
      {
        title: 'Exact Ψ vs Kohn–Sham orbitals',
        html: String.raw`<ul>
<li>Practical DFT is <em>not</em> an exact solution of the full Schrödinger equation: the exact functional is unknown.</li>
<li>The exact N-particle wavefunction is simply not available in DFT (Ch. 8).</li>
<li>KS orbitals and their eigenvalues have no strict physical meaning.</li>
</ul>
<div class="eq">\[ \Phi_{\text{KS}}=\phi(x_1)\phi(x_2)\neq\Psi(x_1,x_2),\quad \text{yet}\quad 2|\phi(x)|^2=n(x) \]</div>
<div class="eq"><div class="eq-label">model: two electrons, 1D</div>\[ \hat H=\sum_{i=1}^{2}\Big[-\tfrac12\tfrac{\dd^2}{\dd x_i^2}+\tfrac12x_i^2\Big]+\frac{\lambda}{\sqrt{(x_1-x_2)^2+1}} \]</div>`,
        viz: psiViz,
      },
      {
        title: 'Intrinsic uncertainty',
        html: String.raw`<ul>
<li>There is always an intrinsic uncertainty between DFT energies and the true ground-state energies of the Schrödinger equation.</li>
<li>No direct way to estimate its size, apart from careful comparison with <em>experiment</em>.</li>
<li>Still, DFT is often accurate enough for powerful predictions.</li>
</ul>
<div class="eq">\[ \delta E=E_0^{\text{exact}}-E_0^{\text{approx}}\ =\ ?\qquad(\text{unknown in practice}) \]</div>
<p><small>Here the model is solvable, so we can see the error of an approximate functional (exchange-only, which equals Hartree–Fock for two electrons). Switch to “reality” to see what you actually know.</small></p>`,
        viz: uncertaintyViz,
      },
      {
        title: 'Excited states',
        html: String.raw`<ul>
<li>DFT has limited accuracy for electronic <em>excited</em> states.</li>
<li>The Hohenberg–Kohn theorems apply to the <b>ground state</b> only.</li>
<li>Excited-state predictions are possible but not on the same footing (beyond this course).</li>
</ul>
<div class="eq">\[ \varepsilon_1^{\text{KS}}-\varepsilon_0^{\text{KS}}\;\neq\;E_1-E_0 \]</div>
<div class="eq">\[ v_s=\varepsilon_0+\frac{\phi''}{2\phi},\quad \phi=\sqrt{n/2},\quad \varepsilon_0=-I \]</div>
<p><small>Even the <em>exact</em> KS potential (inverted from the exact density) gives the wrong excitation energy. For a harmonic trap the true lowest excitation is exactly ω = 1 Ha (Kohn’s theorem).</small></p>`,
        viz: excitedViz,
      },
      {
        title: 'Band-gap underestimation',
        html: String.raw`<ul>
<li>For semiconductors and insulators, standard DFT almost always <em>underestimates</em> the band gap.</li>
<li>Mainly due to the approximate xc functional; the error can exceed <b>1 eV</b>.</li>
<li>Even the formally exact KS functional suffers from the same underlying problem (next section).</li>
</ul>
<div class="eq">\[ E_g^{\text{PBE}}\lt E_g^{\text{exp}} \]</div>
<p><small>A “scissor” shift Δ moves all computed gaps up by a constant: it helps on average, but no single Δ fits every material.</small></p>`,
        viz: gapViz,
      },
      {
        title: 'Derivative discontinuity',
        html: String.raw`<ul>
<li>Exact E(N) is <em>straight lines</em> between integer N, with a kink at each integer.</li>
<li>LDA/GGA give a smooth convex curve: no Δ<sub>xc</sub>, gap too small.</li>
</ul>
<div class="eq">\[ I=E(N-1)-E(N),\qquad A=E(N)-E(N+1) \]
\[ \frac{\partial E}{\partial f_i}=\varepsilon_i\quad(\text{Janak}) \]</div>
<div class="eq">\[ E_g=I-A=\big(\varepsilon_{N+1}^{\text{KS}}-\varepsilon_N^{\text{KS}}\big)+\Delta\xc \]</div>
<small class="cite">Perdew, Parr, Levy &amp; Balduz, PRL 49, 1691 (1982); L. J. Sham &amp; M. Schlüter, PRL 51, 1888 (1983).</small>`,
        viz: enViz,
      },
      {
        title: 'van der Waals interactions',
        layout: 'wide',
        html: String.raw`<ul>
<li>vdW attraction is a result of <em>long-range electron correlation</em>: fluctuating dipoles. Semi-local DFT misses it.</li>
<li class="step">Simple remedy: add a pairwise dispersion energy.</li>
</ul>
<div class="eq step">\[ E_{\text{DFT-D}}=E_{\text{KS}}+E_{\text{disp}} \]
\[ E_{\text{disp}}=-s_6\!\sum_{A\lt B}\!f_{\text{damp}}(R_{AB})\frac{C_6^{AB}}{R_{AB}^6} \]
\[ f_{\text{damp}}=\frac{1}{1+e^{-d\,(R/R_0-1)}} \]</div>
<p class="step"><small>Schemes: DFT-D (Grimme) · Tkatchenko–Scheffler · many-body dispersion (MBD). Here C₆ ≈ 64 a.u. (Ar), d = 20, R₀ = 3.35 Å.</small></p>`,
        viz: vdwViz,
      },
      {
        title: 'Computational expense',
        html: String.raw`<ul>
<li>A fundamental limit: the cost of solving the KS problem.</li>
<li>Hundreds of atoms are now <span class="ok">routine</span>; a thousand or more only on the <span class="hot">world’s largest computers</span>.</li>
<li>One must connect results from such small systems to real materials.</li>
</ul>
<div class="eq">\[ t_{\text{KS}}\propto N^3,\qquad t_{\text{hybrid}}\propto N^4,\qquad t_{\text{CCSD(T)}}\propto N^7 \]</div>
<p><small>KS cost is dominated by orthogonalizing/diagonalizing N orbitals, each expanded in a basis that also grows with N.</small></p>`,
        viz: costViz,
      },
    ],
  });
})();
