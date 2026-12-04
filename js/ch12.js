/* Chapter 12 — Practical Aspects */
(function () {
  'use strict';
  const TAU = Math.PI * 2;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const lerp = (a, b, t) => a + (b - a) * t;
  const ease = (s) => s * s * (3 - 2 * s);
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
    const tw = items.reduce((s, it) => s + 48 + ctx.measureText(it.t).width, -22);
    ctx.fillStyle = DFT.rgba(DFT.col.ink2, 0.82); rr(ctx, x - 6, y - 11, tw + 12, 22, 5); ctx.fill();
    items.forEach((it) => {
      ctx.strokeStyle = it.c; ctx.fillStyle = it.c; ctx.lineWidth = 3; ctx.setLineDash(it.dash || []);
      if (it.box) ctx.fillRect(cx, y - 6, 18, 12); else if (it.dot) { ctx.beginPath(); ctx.arc(cx + 9, y, 4, 0, TAU); ctx.fill(); } else { ctx.beginPath(); ctx.moveTo(cx, y); ctx.lineTo(cx + 20, y); ctx.stroke(); }
      ctx.setLineDash([]);
      ctx.fillStyle = DFT.col.fg2; ctx.textBaseline = 'middle'; ctx.textAlign = 'left'; ctx.fillText(it.t, cx + 26, y);
      cx += 26 + ctx.measureText(it.t).width + 22;
    });
    ctx.restore();
  }
  function vline(ctx, ax, x, color) { ctx.save(); ctx.strokeStyle = color || DFT.rgba(DFT.col.fg2, 0.4); ctx.setLineDash([3, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(x), ax.box.y); ctx.lineTo(ax.sx(x), ax.box.y + ax.box.h); ctx.stroke(); ctx.restore(); }
  function hline(ctx, ax, y, color, dash) { ctx.save(); ctx.strokeStyle = color; ctx.setLineDash(dash || [5, 4]); ctx.beginPath(); ctx.moveTo(ax.box.x, ax.sy(y)); ctx.lineTo(ax.box.x + ax.box.w, ax.sy(y)); ctx.stroke(); ctx.restore(); }

  /** complementary error function, Abramowitz & Stegun 7.1.26 (|error| < 1.5e-7) */
  function erfc(x) {
    const z = Math.abs(x), t = 1 / (1 + 0.3275911 * z);
    const p = t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    const r = p * Math.exp(-z * z);
    return x >= 0 ? r : 2 - r;
  }
  /** pseudo-inverse solve of a small symmetric positive (semi)definite system */
  function spdSolve(A, b) {
    const e = DFT.num.symEig(A), n = b.length, lmax = Math.max(...e.values), x = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      if (e.values[k] < 1e-13 * lmax) continue;
      const v = e.vectors[k]; let s = 0; for (let i = 0; i < n; i++) s += v[i] * b[i];
      s /= e.values[k]; for (let i = 0; i < n; i++) x[i] += s * v[i];
    }
    return x;
  }

  /* ================================================================== slide 1: accuracy — hydrogen atom in a Gaussian basis */
  // optimized even-tempered exponents α_j = c·β^(j−(K−1)/2) (variational scan, precomputed)
  const ET = [null, [1, 0.28294], [5.98, 0.47], [4.99, 0.822], [4.17, 1.132], [3.48, 1.439], [3.28, 1.982], [3.09, 2.73], [2.91, 3.759], [2.74, 4.412], [2.58, 4.779], [2.43, 4.779], [2.43, 4.779]];
  function hydrogenK(K) {
    const [beta, c] = ET[K], al = []; for (let j = 0; j < K; j++) al.push(c * Math.pow(beta, j - (K - 1) / 2));
    const S = [], H = [];
    for (let i = 0; i < K; i++) { S.push([]); H.push([]); for (let j = 0; j < K; j++) { const a = al[i], b = al[j], p = a + b, s = Math.pow(Math.PI / p, 1.5); S[i].push(s); H[i].push(((3 * a * b) / p) * s - (2 * Math.PI) / p); } }
    const es = DFT.num.symEig(S), keep = [];
    for (let k = 0; k < K; k++) if (es.values[k] > 1e-11 * es.values[K - 1]) keep.push(k);
    const X = keep.map((k) => Array.from(es.vectors[k], (v) => v / Math.sqrt(es.values[k])));
    const m = X.length, Hp = [];
    for (let a = 0; a < m; a++) { Hp.push([]); for (let b = 0; b < m; b++) { let s = 0; for (let i = 0; i < K; i++) for (let j = 0; j < K; j++) s += X[a][i] * H[i][j] * X[b][j]; Hp[a].push(s); } }
    const eh = DFT.num.symEig(Hp), y = eh.vectors[0], co = new Float64Array(K);
    for (let a = 0; a < m; a++) for (let i = 0; i < K; i++) co[i] += y[a] * X[a][i];
    let s0 = 0; for (let i = 0; i < K; i++) s0 += co[i];
    if (s0 < 0) for (let i = 0; i < K; i++) co[i] = -co[i];
    return { E: eh.values[0], al, co };
  }
  function accuracyViz(api) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', 'H atom, exact Ĥ, s-type Gaussians');
    const sols = [null]; for (let K = 1; K <= 12; K++) sols.push(hydrogenK(K));
    const PHYS = 0.5 - 0.479; // LSDA H atom ≈ −0.479 Ha (literature) vs exact −0.5 Ha
    const st = { K: 3, play: false, clock: 0 };
    const sK = api.slider({ label: 'K (basis functions)', min: 1, max: 12, step: 1, value: st.K, fmt: (v) => String(v), onInput: (v) => { st.K = Math.round(v); } });
    const pb = api.button('▶ Increase K', () => { st.play = !st.play; if (st.play && st.K >= 12) sK.set(1); pb.innerHTML = st.play ? '❚❚ Pause' : '▶ Increase K'; });
    const R = num.linspace(0, 5, 300), ex = Array.from(R, (r) => Math.exp(-r) / Math.sqrt(Math.PI));
    api.raf((t, dt) => {
      if (st.play) { st.clock += dt; if (st.clock > 0.9) { st.clock = 0; if (st.K < 12) sK.set(st.K + 1); else { st.play = false; pb.innerHTML = '▶ Increase K'; } } }
      const S = sols[st.K];
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const A = { x: 70, y: 60, w: w * 0.55 - 80, h: h - 130 };
      const ax = draw.axes(ctx, A, { xmin: 0, xmax: 5, ymin: -0.05, ymax: 0.62, xticks: 5, yticks: [0, 0.2, 0.4, 0.6], xlabel: 'r (bohr)', ylabel: 'ψ(r)' });
      S.co.forEach((cj, j) => draw.path(ctx, R, Array.from(R, (r) => cj * Math.exp(-S.al[j] * r * r)), ax, { color: col.violet, width: 1.2, alpha: 0.45 }));
      const fit = Array.from(R, (r) => { let s = 0; for (let j = 0; j < S.co.length; j++) s += S.co[j] * Math.exp(-S.al[j] * r * r); return s; });
      ctx.save(); ctx.beginPath();
      for (let i = 0; i < R.length; i++) { const p = [ax.sx(R[i]), ax.sy(ex[i])]; i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
      for (let i = R.length - 1; i >= 0; i--) ctx.lineTo(ax.sx(R[i]), ax.sy(fit[i]));
      ctx.closePath(); ctx.fillStyle = DFT.rgba(col.hot, 0.35); ctx.fill(); ctx.restore();
      draw.path(ctx, R, ex, ax, { color: col.fg, width: 2, dash: [6, 5] });
      draw.path(ctx, R, fit, ax, { color: col.pos, width: 3 });
      legend(ctx, A.x + A.w * 0.3, A.y + 14, [{ c: col.fg, t: 'exact e^(−r)/√π', dash: [6, 5] }]);
      legend(ctx, A.x + A.w * 0.3, A.y + 36, [{ c: col.pos, t: `Σ c_j e^(−α_j r²), K = ${st.K}` }]);
      legend(ctx, A.x + A.w * 0.3, A.y + 58, [{ c: col.violet, t: 'basis functions' }]);
      // convergence
      const B = { x: w * 0.6 + 30, y: 60, w: w * 0.4 - 60, h: h - 130 };
      const bx = draw.axes(ctx, B, { xmin: 0.5, xmax: 12.5, ymin: 1e-7, ymax: 1, logY: true, xticks: [1, 4, 8, 12], xlabel: 'K', ylabel: 'error vs exact −0.5 Ha (Ha)' });
      ctx.save(); ctx.fillStyle = DFT.rgba(col.hot, 0.08); ctx.fillRect(B.x, bx.sy(PHYS), B.w, B.y + B.h - bx.sy(PHYS)); ctx.restore();
      hline(ctx, bx, PHYS, col.hot);
      draw.text(ctx, 'physical error of LSDA ≈ 0.02 Ha', B.x + 6, bx.sy(PHYS) - 8, { size: 13, color: col.hot });
      const ks = [], es = []; for (let K = 1; K <= 12; K++) { ks.push(K); es.push(sols[K].E + 0.5); }
      draw.path(ctx, ks, es, bx, { color: col.pos, width: 2 });
      ks.forEach((K, i) => draw.dot(ctx, bx.sx(K), bx.sy(es[i]), K === st.K ? 7 : 3.5, K === st.K ? col.pos : col.fg2, K === st.K ? 3 : 0));
      draw.text(ctx, 'numerical error', bx.sx(6), bx.sy(es[5]) - 14, { size: 13, color: col.pos });
      const numErr = S.E + 0.5;
      api.out(`<span class="tag">K</span> <b>${st.K}</b> <span class="tag">E(K)</span> <b>${S.E.toFixed(6)} Ha</b> <span class="tag">numerical error</span> <b style="color:var(--pos)">${numErr.toExponential(2)} Ha</b> <span class="tag">physical (LSDA ≈ −0.479 Ha)</span> <b style="color:var(--hot)">≈ 2.1e-2 Ha</b> ${numErr < PHYS ? '<span style="color:var(--ok)">basis error now below functional error</span>' : ''}`);
    });
  }

  /* ================================================================== slide 2: basis sets — plane waves vs Gaussians */
  function basisViz(api) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', 'target: 3s-like model with cusp, L = 16 bohr');
    const L = 16, f = (x) => { const a = Math.abs(x); return (1 - 2.4 * a + a * a) * Math.exp(-1.6 * a); };
    // Fourier coefficients of the even function on [−L/2, L/2]
    const NQ = 8000, hq = 8 / NQ, MMAX = 100;
    const cm = new Float64Array(MMAX + 1); let F2 = 0;
    for (let i = 0; i <= NQ; i++) { const x = i * hq, wt = i === 0 || i === NQ ? 0.5 : 1, fv = f(x); F2 += wt * fv * fv; for (let m = 0; m <= MMAX; m++) cm[m] += wt * fv * Math.cos((TAU * m * x) / L); }
    for (let m = 0; m <= MMAX; m++) cm[m] *= (2 / L) * hq;
    F2 *= (2 / L) * hq; // (1/L)∫f²
    const pwErr = (M) => { let s = F2 - cm[0] * cm[0]; for (let m = 1; m <= M; m++) s -= 2 * cm[m] * cm[m]; return Math.sqrt(Math.max(s, 1e-30) / F2); };
    // Gaussian projections b_j = ∫ f e^{−α x²} dx (substitution x = 8u³ resolves the cusp)
    const alphaG = (j) => 0.1 * Math.pow(3, j);
    const NU = 3000, bj = [];
    for (let j = 0; j < 12; j++) { const a = alphaG(j); let s = 0; for (let i = 1; i <= NU; i++) { const u = (i - 0.5) / NU, x = 8 * u * u * u; s += f(x) * Math.exp(-a * x * x) * 24 * u * u / NU; } bj.push(2 * s); }
    const intF2 = F2 * L;
    function gFit(K) {
      const Gm = []; for (let i = 0; i < K; i++) { Gm.push([]); for (let j = 0; j < K; j++) Gm[i].push(Math.sqrt(Math.PI / (alphaG(i) + alphaG(j)))); }
      const b = bj.slice(0, K), cc = spdSolve(Gm, b);
      let e2 = intF2; for (let i = 0; i < K; i++) { e2 -= 2 * cc[i] * b[i]; for (let j = 0; j < K; j++) e2 += cc[i] * Gm[i][j] * cc[j]; }
      return { c: cc, err: Math.sqrt(Math.max(e2, 1e-30) / intF2) };
    }
    const gfits = [null]; for (let K = 1; K <= 12; K++) gfits.push(gFit(K));
    const st = { E: 20, K: 5 };
    const Mof = (E) => Math.min(MMAX, Math.floor((Math.sqrt(2 * E) * L) / TAU));
    api.slider({ label: 'E_cut (Ha)', min: 0.5, max: 400, step: 0.5, value: st.E, fmt: (v) => v.toFixed(1), onInput: (v) => { st.E = v; } });
    api.slider({ label: 'K Gaussians', min: 1, max: 12, step: 1, value: st.K, fmt: (v) => String(v), onInput: (v) => { st.K = Math.round(v); } });
    const X = num.linspace(-3, 3, 481), fX = Array.from(X, f);
    const pwX = [], gX = [];
    for (let M = 0; M <= 72; M++) { pwX.push([2 * M + 1, pwErr(M)]); }
    for (let K = 1; K <= 12; K++) gX.push([K, gfits[K].err]);
    let cacheKey = '', pw = null, gs = null;
    api.raf(() => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const M = Mof(st.E), Npw = 2 * M + 1, G = gfits[st.K];
      if (cacheKey !== M + ':' + st.K) {
        cacheKey = M + ':' + st.K;
        pw = Array.from(X, (x) => { let s = cm[0]; for (let m = 1; m <= M; m++) s += 2 * cm[m] * Math.cos((TAU * m * x) / L); return s; });
        gs = Array.from(X, (x) => { let s = 0; for (let j = 0; j < st.K; j++) s += G.c[j] * Math.exp(-alphaG(j) * x * x); return s; });
      }
      const panel = (box, fit, cc, label) => {
        const ax = draw.axes(ctx, box, { xmin: -3, xmax: 3, ymin: -0.25, ymax: 1.1, xticks: 6, yticks: [0, 0.5, 1], ylabel: label });
        ctx.save(); ctx.beginPath();
        for (let i = 0; i < X.length; i++) { const p = [ax.sx(X[i]), ax.sy(fX[i])]; i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
        for (let i = X.length - 1; i >= 0; i--) ctx.lineTo(ax.sx(X[i]), ax.sy(fit[i]));
        ctx.closePath(); ctx.fillStyle = DFT.rgba(col.hot, 0.35); ctx.fill(); ctx.restore();
        draw.path(ctx, X, fX, ax, { color: col.fg, width: 1.8, dash: [6, 5] });
        draw.path(ctx, X, fit, ax, { color: cc, width: 2.6 });
        return ax;
      };
      const lw = w * 0.6 - 70, ph = (h - 150) / 2;
      panel({ x: 70, y: 56, w: lw, h: ph }, pw, col.pos, `plane waves |G| ≤ G_max: ${Npw} functions`);
      const ax2 = panel({ x: 70, y: 56 + ph + 64, w: lw, h: ph }, gs, col.neg, `Gaussians e^(−α_j x²): ${st.K} functions`);
      for (let j = 0; j < st.K; j++) draw.path(ctx, X, Array.from(X, (x) => G.c[j] * Math.exp(-alphaG(j) * x * x)), ax2, { color: col.violet, width: 1, alpha: 0.4 });
      draw.text(ctx, 'x (bohr)', 70 + lw, h - 30, { size: 14, align: 'right', color: col.fg2 });
      // error vs number of basis functions
      const B = { x: w * 0.64 + 40, y: 76, w: w * 0.36 - 70, h: h - 170 };
      const bx = draw.axes(ctx, B, { xmin: 0.7, xmax: 160, ymin: 1e-4, ymax: 1, logY: true, xticks: [1, 40, 80, 120, 160], xlabel: 'basis size N', ylabel: 'relative rms error' });
      ctx.save(); ctx.beginPath(); ctx.rect(B.x, B.y, B.w, B.h); ctx.clip();
      draw.path(ctx, pwX.map((p) => p[0]), pwX.map((p) => p[1]), bx, { color: col.pos, width: 2.2 });
      draw.path(ctx, gX.map((p) => p[0]), gX.map((p) => p[1]), bx, { color: col.neg, width: 2.2 });
      ctx.restore();
      draw.dot(ctx, bx.sx(Math.min(160, Npw)), bx.sy(pwErr(M)), 6, col.pos, 3);
      draw.dot(ctx, bx.sx(st.K), bx.sy(G.err), 6, col.neg, 3);
      legend(ctx, B.x, h - 30, [{ c: col.pos, t: 'PW' }, { c: col.neg, t: 'Gaussian' }]);
      api.out(`<span class="tag">E<sub>cut</sub> = G<sub>max</sub>²/2</span> <b>${st.E.toFixed(1)} Ha</b> <span class="tag">G<sub>max</sub></span> <b>${Math.sqrt(2 * st.E).toFixed(2)} bohr⁻¹</b> <span class="tag">N<sub>PW</sub></span> <b>${Npw}</b> <span class="tag">error</span> <b style="color:var(--pos)">${(100 * pwErr(M)).toFixed(2)} %</b> <span class="tag">K</span> <b>${st.K}</b> <span class="tag">error</span> <b style="color:var(--neg)">${(100 * G.err).toFixed(2)} %</b>`);
    });
  }

  /* ================================================================== 1D crystal, plane-wave "central equation" (a = 2π bohr ⇒ b = 1 bohr⁻¹) */
  function central(k, V1, M, nb) {
    const n = 2 * M + 1, d = new Float64Array(n), e = new Float64Array(Math.max(1, n - 1));
    for (let i = 0; i < n; i++) { const q = k + (i - M); d[i] = 0.5 * q * q; }
    for (let i = 0; i < n - 1; i++) e[i] = -V1;
    if (n === 1) return { values: Float64Array.from([d[0]]), vectors: [Float64Array.from([1])] };
    return DFT.num.tridiagLowest(d, e, Math.min(nb, n));
  }

  /* ================================================================== slide 3: Bloch's theorem */
  function blochViz(api) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', 'V(x) = −2V₁cos(2πx/a), a = 2π bohr · time sped up');
    const M = 6;
    const st = { k: 0.2, V1: 0.15, band: 0, sol: null };
    const solve = () => { const r = central(st.k, st.V1, M, 2); st.sol = { E: r.values[st.band], c: r.vectors[st.band] }; };
    api.slider({ label: 'k (2π/a)', min: -0.5, max: 0.5, step: 0.005, value: st.k, fmt: (v) => v.toFixed(3), onInput: (v) => { st.k = v; solve(); } });
    api.slider({ label: 'V₁ (Ha)', min: 0, max: 0.4, step: 0.01, value: st.V1, fmt: (v) => v.toFixed(2), onInput: (v) => { st.V1 = v; solve(); } });
    api.seg({ label: 'n', options: [{ value: 0, label: 'band 1' }, { value: 1, label: 'band 2' }], value: 0, onChange: (v) => { st.band = v; solve(); } });
    solve();
    const NX = 480, XA = num.linspace(0, 4, NX); // x in units of a
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const { E, c: cf } = st.sol, k = st.k;
      const ur = new Float64Array(NX), ui = new Float64Array(NX), pr = new Float64Array(NX), p2 = new Float64Array(NX);
      const tt = api.reduceMotion ? 0 : t * 4;
      for (let i = 0; i < NX; i++) {
        const x = XA[i] * TAU; let a = 0, b = 0;
        for (let j = 0; j < cf.length; j++) { const m = j - M; a += cf[j] * Math.cos(m * x); b += cf[j] * Math.sin(m * x); }
        ur[i] = a; ui[i] = b;
        const ph = k * x - E * tt, cs = Math.cos(ph), sn = Math.sin(ph);
        pr[i] = cs * a - sn * b; p2[i] = a * a + b * b;
      }
      const lx = 126, lw = w - 150;
      const rows = [h * 0.08, h * 0.27, h * 0.5, h * 0.73], rh = h * 0.15;
      // row 0: potential & ions
      const a0 = draw.axes(ctx, { x: lx, y: rows[0], w: lw, h: rh * 0.8 }, { xmin: 0, xmax: 4, ymin: -0.9, ymax: 0.9, xticks: [], yticks: [], noFrame: true, grid: false });
      draw.path(ctx, XA, Array.from(XA, (q) => -2 * st.V1 * Math.cos(TAU * q) / 0.9), a0, { color: col.muted, width: 1.5 });
      for (let j = 0; j <= 4; j++) draw.dot(ctx, a0.sx(j), a0.sy(0), 7, col.fg2, 2.5);
      draw.text(ctx, 'V(x), ions', 14, rows[0] + rh * 0.45, { size: 13, color: col.muted });
      // row 1: u(x)
      const a1 = draw.axes(ctx, { x: lx, y: rows[1], w: lw, h: rh }, { xmin: 0, xmax: 4, ymin: -1.6, ymax: 1.6, xticks: [], yticks: [0], grid: true });
      draw.path(ctx, XA, ur, a1, { color: col.pos, width: 2.4 });
      draw.path(ctx, XA, ui, a1, { color: col.neg, width: 2, dash: [5, 4] });
      draw.text(ctx, 'u_nk(x)', 14, rows[1] + rh * 0.45, { size: 14, color: col.pos });
      draw.text(ctx, 'u(x+a) = u(x)', 14, rows[1] + rh * 0.45 + 18, { size: 13, color: col.muted });
      // row 2: plane wave helix e^{i(kx − εt)}
      const yc = rows[2] + rh / 2, A = rh * 0.42;
      draw.text(ctx, 'e^(ikx)', 14, yc - 4, { size: 14, color: col.violet });
      draw.text(ctx, 'Re ↕, Im ↗', 14, yc + 14, { size: 13, color: col.muted });
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.line2, 0.8); ctx.beginPath(); ctx.moveTo(lx, yc); ctx.lineTo(lx + lw, yc); ctx.stroke(); ctx.restore();
      for (let i = 1; i < NX; i++) {
        const P = (q) => { const ph = k * XA[q] * TAU - E * tt; return [lx + (XA[q] / 4) * lw + Math.sin(ph) * A * 0.55, yc - Math.cos(ph) * A + Math.sin(ph) * A * 0.25, Math.sin(ph)]; };
        const p0 = P(i - 1), p1 = P(i);
        ctx.strokeStyle = DFT.rgba(col.violet, 0.35 + 0.55 * (0.5 - 0.5 * p1[2])); ctx.lineWidth = 2.2;
        ctx.beginPath(); ctx.moveTo(p0[0], p0[1]); ctx.lineTo(p1[0], p1[1]); ctx.stroke();
      }
      // row 3: Re psi, |psi|^2
      const a3 = draw.axes(ctx, { x: lx, y: rows[3], w: lw, h: rh * 1.25 }, { xmin: 0, xmax: 4, ymin: -1.7, ymax: 2.6, xticks: [0, 1, 2, 3, 4], yticks: [0], xlabel: 'x / a', fmtX: (v) => String(v) });
      draw.path(ctx, XA, p2, a3, { color: col.ok, width: 1.6, fill: DFT.rgba(col.ok, 0.14), base: 0 });
      draw.path(ctx, XA, pr, a3, { color: col.fg, width: 2.6 });
      draw.text(ctx, 'Re ψ_nk(x,t)', 14, rows[3] + rh * 0.5, { size: 14, color: col.fg });
      draw.text(ctx, '|ψ|² periodic', 14, rows[3] + rh * 0.5 + 18, { size: 13, color: col.ok });
      const lam = Math.abs(k) > 1e-6 ? (1 / Math.abs(k)).toFixed(2) + ' a' : '∞';
      api.out(`<span class="tag">k</span> <b>${k.toFixed(3)} · 2π/a</b> <span class="tag">ε<sub>nk</sub></span> <b>${fx(E, 4)} Ha</b> <span class="tag">wavelength 2π/k</span> <b>${lam}</b> <span class="tag">ψ(x+a) = e<sup>ika</sup>ψ(x), ka</span> <b>${(360 * k).toFixed(1)}°</b>`);
    });
  }

  /* ================================================================== slide 4: band structure from the central equation */
  function bandViz(api) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', 'real computation · a = 2π bohr, b = 1 bohr⁻¹');
    const st = { V1: 0.12, E: 8, bands: null, conv: null };
    const K = num.linspace(-0.5, 0.5, 101), NB = 5;
    const Mof = (E) => Math.floor(Math.sqrt(2 * E));
    const ECS = []; for (let e = 0.5; e <= 50.001; e += 0.5) ECS.push(e);
    function solve() {
      const M = Mof(st.E), nb = Math.min(NB, 2 * M + 1);
      st.bands = []; for (let n = 0; n < nb; n++) st.bands.push(new Float64Array(K.length));
      K.forEach((k, i) => { const r = central(k, st.V1, M, nb); for (let n = 0; n < nb; n++) st.bands[n][i] = r.values[n]; });
      const ref = central(0, st.V1, 30, 1).values[0];
      st.ref = ref;
      st.conv = ECS.map((e) => Math.max(1e-15, central(0, st.V1, Mof(e), 1).values[0] - ref));
    }
    api.slider({ label: 'V₁ (Ha)', min: 0, max: 0.4, step: 0.01, value: st.V1, fmt: (v) => v.toFixed(2), onInput: (v) => { st.V1 = v; solve(); } });
    api.slider({ label: 'E_cut (Ha)', min: 0.5, max: 50, step: 0.5, value: st.E, fmt: (v) => v.toFixed(1), onInput: (v) => { st.E = v; solve(); } });
    solve();
    const free = []; for (let m = -3; m <= 3; m++) free.push(Array.from(K, (k) => 0.5 * (k + m) * (k + m)));
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const M = Mof(st.E), Npw = 2 * M + 1;
      const A = { x: 80, y: 56, w: w * 0.58 - 90, h: h - 120 };
      const ax = draw.axes(ctx, A, { xmin: -0.5, xmax: 0.5, ymin: -0.45, ymax: 2.2, xticks: [-0.5, 0, 0.5], yticks: [0, 0.5, 1, 1.5, 2], fmtX: (v) => (v === 0 ? 'Γ' : v > 0 ? '+π/a' : '−π/a'), xlabel: 'k', ylabel: 'ε_n(k) (Ha)' });
      ctx.save(); ctx.beginPath(); ctx.rect(A.x, A.y, A.w, A.h); ctx.clip();
      free.forEach((y) => draw.path(ctx, K, y, ax, { color: col.muted, width: 1, dash: [4, 4], alpha: 0.6 }));
      const cl = [col.pos, col.neg, col.violet, col.ok, col.fg2];
      st.bands.forEach((b, n) => draw.path(ctx, K, b, ax, { color: cl[n], width: 2.8 }));
      ctx.restore();
      // zone-boundary gap
      let gap = NaN;
      if (st.bands.length > 1) {
        const i = K.length - 1, y1 = st.bands[0][i], y2 = st.bands[1][i]; gap = y2 - y1;
        const xg = ax.sx(0.5) - 16;
        draw.arrow(ctx, xg, ax.sy(y1), xg, ax.sy(y2), { color: col.hot, head: 7 }); draw.arrow(ctx, xg, ax.sy(y2), xg, ax.sy(y1), { color: col.hot, head: 7 });
        draw.text(ctx, `gap ${gap.toFixed(3)}`, xg - 8, (ax.sy(y1) + ax.sy(y2)) / 2 + 4, { size: 13, align: 'right', color: col.hot });
      }
      // sweeping k: plane-wave coefficients
      const ks = api.reduceMotion ? 0.42 : 0.5 * Math.sin(t * 0.35);
      vline(ctx, ax, ks, DFT.rgba(col.fg, 0.5));
      const r = central(ks, st.V1, M, Math.min(2, Npw));
      draw.dot(ctx, ax.sx(ks), ax.sy(r.values[0]), 5, col.pos, 3);
      if (r.values.length > 1) draw.dot(ctx, ax.sx(ks), ax.sy(r.values[1]), 5, col.neg, 3);
      const B = { x: w * 0.62 + 30, y: 76, w: w * 0.38 - 60, h: h * 0.36 - 20 };
      const mR = Math.min(3, M);
      const bx = draw.axes(ctx, B, { xmin: -mR - 0.6, xmax: mR + 0.6, ymin: 0, ymax: 1, xticks: Array.from({ length: 2 * mR + 1 }, (_, i) => i - mR), yticks: [0, 0.5, 1], ylabel: '|c_{k+G}|² at moving k', fmtX: (v) => (v === 0 ? '0' : (v > 0 ? '+' : '−') + Math.abs(v) + 'b') });
      for (let n = 0; n < Math.min(2, r.vectors.length); n++) {
        const v = r.vectors[n];
        for (let m = -mR; m <= mR; m++) { const val = v[m + M] * v[m + M], x0 = bx.sx(m) + (n ? 2 : -14); ctx.fillStyle = n ? col.neg : col.pos; ctx.fillRect(x0, bx.sy(val), 12, bx.sy(0) - bx.sy(val)); }
      }
      // convergence
      const C2 = { x: w * 0.62 + 30, y: 56 + h * 0.36 + 80, w: w * 0.38 - 60, h: h - (56 + h * 0.36 + 80) - 64 };
      const cx2 = draw.axes(ctx, C2, { xmin: 0, xmax: 50, ymin: 1e-14, ymax: 1, logY: true, xticks: [0, 25, 50], fmtY: (v) => { const e = Math.round(Math.log10(v)); return e % 4 === 0 ? '1e' + e : ''; }, xlabel: 'E_cut (Ha)', ylabel: 'ε₁(Γ) error (Ha)' });
      draw.path(ctx, ECS, st.conv, cx2, { color: col.ok, width: 2 });
      const ic = clamp(Math.round(st.E / 0.5) - 1, 0, ECS.length - 1);
      draw.dot(ctx, cx2.sx(st.E), cx2.sy(st.conv[ic]), 5, col.ok, 3);
      api.out(`<span class="tag">N<sub>PW</sub></span> <b>${Npw}</b> <span class="tag">|G| ≤</span> <b>${Math.sqrt(2 * st.E).toFixed(2)}</b> <span class="tag">gap at π/a</span> <b>${isFinite(gap) ? gap.toFixed(4) : '—'} Ha</b> <span class="tag">2|V₁|</span> <b>${(2 * st.V1).toFixed(4)} Ha</b> <span class="tag">ε₁(Γ)</span> <b>${fx(st.ref, 5)} Ha</b>`);
    });
  }

  /* ================================================================== slide 5: fcc gold, 1st Brillouin zone */
  function fccViz(api) {
    const { col, draw } = api;
    const host = api.viz;
    const left = sub(host, 'left:0;top:0;width:58%;bottom:0;');
    const right = sub(host, 'left:58%;top:0;right:0;bottom:0;');
    hud(api, 'drag to rotate', '', left);
    const st = { mode: 'k', s: 0 };
    api.seg({ label: 'space', options: [{ value: 'k', label: 'reciprocal: 1st BZ' }, { value: 'r', label: 'real: fcc Au cell' }], value: 'k', onChange: (v) => { st.mode = v; } });
    const T = api.three(left, { z: 6.4, fov: 40, spin: 0.12, rx: 0.42, ry: 0.6 });
    const SC = 1.55;
    // BZ geometry (units 2π/a)
    const V = [];
    const perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    perms.forEach(([p, q, r]) => { [1, -1].forEach((s1) => [1, -1].forEach((s2) => { const v = [0, 0, 0]; v[p] = s1; v[q] = s2 / 2; v[r] = 0; if (!V.some((u) => u[0] === v[0] && u[1] === v[1] && u[2] === v[2])) V.push(v); })); });
    const PTS = { 'Γ': [0, 0, 0], X: [0, 1, 0], L: [0.5, 0.5, 0.5], W: [0.5, 1, 0], K: [0.75, 0.75, 0], U: [0.25, 1, 0.25] };
    const PATH = ['Γ', 'X', 'W', 'L', 'Γ', 'K'];
    const segs = []; let tot = 0;
    for (let i = 0; i + 1 < PATH.length; i++) { const a = PTS[PATH[i]], b = PTS[PATH[i + 1]], l = Math.hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]); segs.push({ a, b, l, s0: tot }); tot += l; }
    const at = (s) => { s = clamp(s, 0, tot - 1e-9); const g = segs.find((q) => s <= q.s0 + q.l) || segs[segs.length - 1]; const u = (s - g.s0) / g.l; return [lerp(g.a[0], g.b[0], u), lerp(g.a[1], g.b[1], u), lerp(g.a[2], g.b[2], u)]; };
    // empty-lattice bands, a = 4.08 Å: E = ½(2π/a)²|κ+G|² = 9.036 eV·|κ+G|²
    const E0 = 9.036, Gs = [];
    for (let i = -3; i <= 3; i++) for (let j = -3; j <= 3; j++) for (let k = -3; k <= 3; k++) { const par = ((i & 1) + (j & 1) + (k & 1)); if ((par === 0 || par === 3) && i * i + j * j + k * k <= 12) Gs.push([i, j, k]); }
    const NS = 300, SS = [], BAND = []; const NBD = 9;
    for (let n = 0; n < NBD; n++) BAND.push(new Float64Array(NS));
    for (let q = 0; q < NS; q++) {
      const s = (q / (NS - 1)) * tot; SS.push(s); const kk = at(s);
      const es = Gs.map((G) => E0 * ((kk[0] + G[0]) ** 2 + (kk[1] + G[1]) ** 2 + (kk[2] + G[2]) ** 2)).sort((a, b) => a - b);
      for (let n = 0; n < NBD; n++) BAND[n][q] = es[n];
    }
    const EF = 5.53; // free-electron Fermi energy for 1 e⁻/atom, a = 4.08 Å
    let G3k = null, G3r = null, mover = null;
    if (T) {
      const { THREE, root } = T;
      root.add(new THREE.AmbientLight(0xffffff, 0.55));
      const dl = new THREE.DirectionalLight(0xffffff, 0.9); dl.position.set(3, 4, 5); T.scene.add(dl);
      T.scene.add(new THREE.AmbientLight(0xffffff, 0.3));
      G3k = new THREE.Group(); G3r = new THREE.Group(); root.add(G3k); root.add(G3r);
      const vec = (p) => new THREE.Vector3(p[0] * SC, p[2] * SC, p[1] * SC); // display: k_z up
      // edges
      const ep = [];
      for (let i = 0; i < V.length; i++) for (let j = i + 1; j < V.length; j++) { const d2 = (V[i][0] - V[j][0]) ** 2 + (V[i][1] - V[j][1]) ** 2 + (V[i][2] - V[j][2]) ** 2; if (Math.abs(d2 - 0.5) < 1e-9) ep.push(vec(V[i]), vec(V[j])); }
      G3k.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(ep), new THREE.LineBasicMaterial({ color: new THREE.Color(col.neg), transparent: true, opacity: 0.9 })));
      // faces
      const centres = [];
      for (let a = 0; a < 3; a++) [1, -1].forEach((s) => { const cc = [0, 0, 0]; cc[a] = s; centres.push({ c: cc, sq: true }); });
      [1, -1].forEach((a) => [1, -1].forEach((b) => [1, -1].forEach((d) => centres.push({ c: [a / 2, b / 2, d / 2], sq: false }))));
      const pos = [];
      centres.forEach(({ c: cc, sq }) => {
        const c2 = cc[0] ** 2 + cc[1] ** 2 + cc[2] ** 2;
        const fv = V.filter((v) => Math.abs(v[0] * cc[0] + v[1] * cc[1] + v[2] * cc[2] - c2) < 1e-9);
        const n = Math.sqrt(c2), nn = cc.map((q) => q / n);
        let u = [fv[0][0] - cc[0], fv[0][1] - cc[1], fv[0][2] - cc[2]]; const ul = Math.hypot(...u); u = u.map((q) => q / ul);
        const wv = [nn[1] * u[2] - nn[2] * u[1], nn[2] * u[0] - nn[0] * u[2], nn[0] * u[1] - nn[1] * u[0]];
        fv.sort((p, q) => { const ang = (v) => Math.atan2((v[0] - cc[0]) * wv[0] + (v[1] - cc[1]) * wv[1] + (v[2] - cc[2]) * wv[2], (v[0] - cc[0]) * u[0] + (v[1] - cc[1]) * u[1] + (v[2] - cc[2]) * u[2]); return ang(p) - ang(q); });
        for (let i = 1; i + 1 < fv.length; i++) [fv[0], fv[i], fv[i + 1]].forEach((v) => { const p = vec(v); pos.push(p.x, p.y, p.z); });
        void sq;
      });
      const fg = new THREE.BufferGeometry(); fg.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
      G3k.add(new THREE.Mesh(fg, new THREE.MeshBasicMaterial({ color: new THREE.Color(col.neg), transparent: true, opacity: 0.09, side: THREE.DoubleSide, depthWrite: false })));
      // path
      const pp = []; for (let i = 0; i <= 200; i++) pp.push(vec(at((i / 200) * tot)));
      G3k.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pp), new THREE.LineBasicMaterial({ color: new THREE.Color(col.pos) })));
      Object.values(PTS).forEach((p) => { const m = new THREE.Mesh(new THREE.SphereGeometry(0.045, 12, 12), new THREE.MeshBasicMaterial({ color: new THREE.Color(col.fg) })); m.position.copy(vec(p)); G3k.add(m); });
      mover = new THREE.Mesh(new THREE.SphereGeometry(0.09, 20, 20), new THREE.MeshBasicMaterial({ color: new THREE.Color(col.pos) }));
      const halo = new THREE.Mesh(new THREE.SphereGeometry(0.2, 20, 20), new THREE.MeshBasicMaterial({ color: new THREE.Color(col.pos), transparent: true, opacity: 0.25, depthWrite: false, blending: THREE.AdditiveBlending }));
      mover.add(halo); G3k.add(mover);
      const axm = new THREE.LineBasicMaterial({ color: new THREE.Color(col.line2), transparent: true, opacity: 0.7 });
      G3k.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints([vec([-1.5, 0, 0]), vec([1.5, 0, 0]), vec([0, -1.5, 0]), vec([0, 1.5, 0]), vec([0, 0, -1.5]), vec([0, 0, 1.5])]), axm));
      // real space: conventional cube (a → 2.4 units) with 14 atoms; primitive cell
      const A0 = 2.4, o = -A0 / 2, rv = (p) => new THREE.Vector3(o + p[0] * A0, o + p[2] * A0, o + p[1] * A0);
      const cube = []; for (let a = 0; a < 8; a++) for (let b = a + 1; b < 8; b++) { const x = a ^ b; if (x === 1 || x === 2 || x === 4) cube.push(rv([a & 1, (a >> 1) & 1, (a >> 2) & 1]), rv([b & 1, (b >> 1) & 1, (b >> 2) & 1])); }
      G3r.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(cube), new THREE.LineBasicMaterial({ color: new THREE.Color(col.fg2), transparent: true, opacity: 0.6 })));
      const gold = new THREE.MeshStandardMaterial({ color: 0xffc35a, metalness: 0.55, roughness: 0.3, emissive: 0x3a2400 });
      const atoms = [];
      for (let a = 0; a < 8; a++) atoms.push([a & 1, (a >> 1) & 1, (a >> 2) & 1]);
      [[0.5, 0.5, 0], [0.5, 0.5, 1], [0.5, 0, 0.5], [0.5, 1, 0.5], [0, 0.5, 0.5], [1, 0.5, 0.5]].forEach((p) => atoms.push(p));
      atoms.forEach((p) => { const m = new THREE.Mesh(new THREE.SphereGeometry(0.22, 24, 24), gold); m.position.copy(rv(p)); G3r.add(m); });
      const a1 = [0, 0.5, 0.5], a2 = [0.5, 0, 0.5], a3 = [0.5, 0.5, 0];
      const add = (...v) => v.reduce((s, q) => [s[0] + q[0], s[1] + q[1], s[2] + q[2]], [0, 0, 0]);
      const P8 = [[0, 0, 0], a1, a2, a3, add(a1, a2), add(a1, a3), add(a2, a3), add(a1, a2, a3)];
      const pe = [[0, 1], [0, 2], [0, 3], [1, 4], [1, 5], [2, 4], [2, 6], [3, 5], [3, 6], [4, 7], [5, 7], [6, 7]];
      const pl = []; pe.forEach(([i, j]) => pl.push(rv(P8[i]), rv(P8[j])));
      G3r.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(pl), new THREE.LineBasicMaterial({ color: new THREE.Color(col.violet) })));
      [a1, a2, a3].forEach((v) => { const L = A0 * Math.hypot(v[0], v[1], v[2]), d = new THREE.Vector3(v[0] * A0 / L, v[2] * A0 / L, v[1] * A0 / L); G3r.add(new THREE.ArrowHelper(d, rv([0, 0, 0]), L, new THREE.Color(col.violet).getHex(), 0.18, 0.1)); });
    }
    const ov = api.canvas(left); ov.cv.style.pointerEvents = 'none';
    const c = api.canvas(right);
    const proj = (p3) => { const v = p3.clone().applyMatrix4(T.root.matrixWorld).project(T.camera); return [(v.x * 0.5 + 0.5) * ov.w, (-v.y * 0.5 + 0.5) * ov.h]; };
    api.raf((t, dt) => {
      const kmode = st.mode === 'k';
      if (!api.reduceMotion) st.s = (st.s + dt * 0.45) % tot;
      const kk = at(st.s);
      if (T) {
        G3k.visible = kmode; G3r.visible = !kmode;
        mover.position.set(kk[0] * SC, kk[2] * SC, kk[1] * SC);
        T.render(dt);
      }
      const o = ov.ctx; o.clearRect(0, 0, ov.w, ov.h);
      if (T) {
        const V3 = T.THREE.Vector3;
        if (kmode) Object.entries(PTS).forEach(([n, p]) => { const q = proj(new V3(p[0] * SC, p[2] * SC, p[1] * SC)); draw.text(o, n, q[0] + (n === 'K' ? -22 : 8), q[1] + (n === 'K' ? -10 : -6), { size: 17, color: n === 'Γ' ? col.pos : col.fg, weight: 500, font: 'body' }); });
        else {
          const A0 = 2.4, oo = -A0 / 2, rv = (p) => new V3(oo + p[0] * A0, oo + p[2] * A0, oo + p[1] * A0);
          [['a₁', [0, 0.5, 0.5]], ['a₂', [0.5, 0, 0.5]], ['a₃', [0.5, 0.5, 0]]].forEach(([n, p]) => { const q = proj(rv(p)); draw.text(o, n, q[0] + 6, q[1] - 6, { size: 16, color: col.violet }); });
        }
      }
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      if (kmode) {
        const B = { x: 60, y: 56, w: w - 80, h: h - 120 };
        const ax = draw.axes(ctx, B, { xmin: 0, xmax: tot, ymin: 0, ymax: 22, xticks: segs.map((g) => g.s0).concat([tot]), yticks: [0, 5, 10, 15, 20], fmtX: (v) => { const i = segs.findIndex((g) => Math.abs(g.s0 - v) < 1e-6); return i >= 0 ? PATH[i] : PATH[PATH.length - 1]; }, ylabel: 'E (eV), empty lattice' });
        segs.forEach((g) => vline(ctx, ax, g.s0, DFT.rgba(col.line2, 0.9)));
        ctx.save(); ctx.beginPath(); ctx.rect(B.x, B.y, B.w, B.h); ctx.clip();
        BAND.forEach((b, n) => draw.path(ctx, SS, b, ax, { color: n === 0 ? col.pos : DFT.rgba(col.pos, 0.75), width: n === 0 ? 2.6 : 1.6 }));
        ctx.restore();
        hline(ctx, ax, EF, col.ok);
        draw.text(ctx, 'E_F (free e⁻)', B.x + B.w - 4, ax.sy(EF) - 6, { size: 13, align: 'right', color: col.ok });
        vline(ctx, ax, st.s, col.fg);
        const iS = Math.round((st.s / tot) * (NS - 1));
        for (let n = 0; n < 3; n++) draw.dot(ctx, ax.sx(st.s), ax.sy(BAND[n][iS]), 4, col.pos, 3);
        api.out(`<span class="tag">k</span> <b>(${kk.map((v) => v.toFixed(2)).join(', ')}) · 2π/a</b> <span class="tag">ε₁(k)</span> <b>${BAND[0][iS].toFixed(2)} eV</b> <span class="tag">a</span> <b>4.08 Å</b> <span class="tag">E = ½(2π/a)²|κ+G|²</span> <span class="tag">BZ: truncated octahedron, 8 hexagons + 6 squares</span>`);
      } else {
        const lines = [['Conventional cubic cell', col.fg2], ['8 × ⅛ + 6 × ½ = 4 Au atoms', col.fg], ['V = a³ ≈ 67.9 Å³', col.fg2], ['', null], ['Primitive cell (violet)', col.violet], ['a₁ = a(0,½,½), a₂ = a(½,0,½)', col.fg], ['a₃ = a(½,½,0)', col.fg], ['1 Au atom, V = a³/4 ≈ 17.0 Å³', col.fg2], ['', null], ['Bloch: one primitive cell + k', col.pos], ['describes the whole crystal', col.pos]];
        lines.forEach(([s, cc], i) => { if (s) draw.text(ctx, s, 30, 80 + i * 34, { size: 17, color: cc, font: 'body', weight: i % 4 === 0 ? 600 : 400 }); });
        api.out('<span class="tag">fcc Au, a ≈ 4.08 Å</span> <span class="tag">primitive vectors a₁, a₂, a₃ → reciprocal b₁, b₂, b₃ (bcc) → BZ</span>');
      }
    });
  }

  /* ================================================================== slide 6: core region & pseudopotential */
  function pseudoViz(api) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', 'model: hydrogen-like 3s, Z = 4 (not norm-conserving)');
    const Z = 4, beta = Z / 3, eps = -(Z * Z) / 18;
    const R = (r) => { const q = Z * r; return (27 - 18 * q + 2 * q * q) * Math.exp(-q / 3); };
    const dR = (r) => { const q = Z * r, P = 27 - 18 * q + 2 * q * q, P1 = -18 + 4 * q; return Z * (P1 - P / 3) * Math.exp(-q / 3); };
    const d2R = (r) => { const q = Z * r, P = 27 - 18 * q + 2 * q * q, P1 = -18 + 4 * q; return Z * Z * (4 - (2 * P1) / 3 + P / 9) * Math.exp(-q / 3); };
    const cim = (re, im, n) => { const m = Math.pow(Math.hypot(re, im), -n), a = -n * Math.atan2(im, re); return m * Math.sin(a); };
    const FTae = (q) => ((4 * Math.PI) / q) * (27 * cim(beta, -q, 2) - 36 * Z * cim(beta, -q, 3) + 12 * Z * Z * cim(beta, -q, 4));
    let Nae = 0; { const h = 0.001; for (let r = h / 2; r < 30; r += h) Nae += r * r * R(r) * R(r) * h; Nae *= 4 * Math.PI; }
    const NQ = 400, QMAX = 60, Qs = Array.from({ length: NQ }, (_, i) => ((i + 1) / NQ) * QMAX);
    const missing = (FT, N) => { const out = new Float64Array(NQ); let cum = 0, prev = 0; const dq = QMAX / NQ; for (let i = 0; i < NQ; i++) { const f = FT(Qs[i]), wv = (Qs[i] * Qs[i] * f * f) / (2 * Math.PI * Math.PI) / N; cum += 0.5 * (wv + prev) * dq; prev = wv; out[i] = Math.max(1e-12, 1 - cum); } return out; };
    const mAE = missing(FTae, Nae);
    const st = { rc: 2.8, tol: 1e-3, step: 0, ps: null };
    function build() {
      const rc = st.rc, Rv = R(rc), d1 = dR(rc) / Rv, d2 = d2R(rc) / Rv - d1 * d1;
      const c4 = (d2 * rc - d1) / (8 * rc * rc * rc), c2 = (d1 - 4 * c4 * rc * rc * rc) / (2 * rc), c0 = Math.log(Rv) - c2 * rc * rc - c4 * Math.pow(rc, 4);
      const Rps = (r) => (r < rc ? Math.exp(c0 + c2 * r * r + c4 * r * r * r * r) : R(r));
      const Vps = (r) => { if (r >= rc) return -Z / r; const p1 = 2 * c2 * r + 4 * c4 * r * r * r, p2 = 2 * c2 + 12 * c4 * r * r; return eps + 0.5 * (p2 + p1 * p1 + (r > 1e-9 ? (2 * p1) / r : 4 * c2)); };
      const n = 1200, h = rc / n, rr0 = [], dd = [];
      for (let i = 0; i <= n; i++) { const r = i * h, wt = (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) * (h / 3); rr0.push(r); dd.push(wt * r * (R(r) - Rps(r))); }
      const FT = (q) => { let s = 0; for (let i = 0; i <= n; i++) s += dd[i] * Math.sin(q * rr0[i]); return FTae(q) - ((4 * Math.PI) / q) * s; };
      let dN = 0; for (let i = 0; i <= n; i++) { const r = rr0[i], wt = (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) * (h / 3); dN += wt * r * r * (R(r) ** 2 - Rps(r) ** 2); }
      dN *= 4 * Math.PI;
      let qin = 0, qps = 0; for (let i = 0; i <= n; i++) { const r = rr0[i], wt = (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) * (h / 3); qin += wt * r * r * R(r) ** 2; qps += wt * r * r * Rps(r) ** 2; }
      st.ps = { Rps, Vps, m: missing(FT, Nae - dN), qin, qps };
    }
    const qAt = (m) => { for (let i = 0; i < NQ; i++) if (m[i] < st.tol) return Qs[i]; return Infinity; };
    api.slider({ label: 'r_c (bohr)', min: 2.4, max: 3.6, step: 0.02, value: st.rc, fmt: (v) => v.toFixed(2), onInput: (v) => { st.rc = v; build(); } });
    api.slider({ label: 'accuracy (missing norm)', min: 2, max: 5, step: 0.25, value: 3, fmt: (v) => '1e−' + v.toFixed(2).replace(/\.?0+$/, ''), onInput: (v) => { st.tol = Math.pow(10, -v); } });
    api.onStep((n) => { st.step = n; });
    build();
    const RX = num.linspace(-6, 6, 601), RR = num.linspace(0.02, 6, 400);
    const sc = 1 / 27;
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const showPS = st.step >= 1, P = st.ps;
      const lw = w * 0.56 - 80;
      // (a) wavefunction along a line through the nucleus
      const A = { x: 70, y: 52, w: lw, h: h * 0.42 - 40 };
      const ax = draw.axes(ctx, A, { xmin: -6, xmax: 6, ymin: -0.4, ymax: 1.1, xticks: 6, yticks: [0, 0.5, 1], ylabel: 'ψ along a line through the nucleus' });
      const rcx = showPS ? st.rc : 2.2;
      ctx.fillStyle = DFT.rgba(col.hot, 0.08); ctx.fillRect(ax.sx(-rcx), A.y, ax.sx(rcx) - ax.sx(-rcx), A.h);
      draw.text(ctx, 'core', ax.sx(0), A.y + 16, { size: 13, align: 'center', color: col.hot });
      draw.text(ctx, 'interstitial', ax.sx(4.4), A.y + 16, { size: 13, align: 'center', color: col.ok });
      draw.text(ctx, 'interstitial', ax.sx(-4.4), A.y + 16, { size: 13, align: 'center', color: col.ok });
      draw.path(ctx, RX, Array.from(RX, (x) => R(Math.abs(x)) * sc), ax, { color: col.pos, width: 2.4 });
      if (showPS) draw.path(ctx, RX, Array.from(RX, (x) => P.Rps(Math.abs(x)) * sc), ax, { color: col.neg, width: 3 });
      if (showPS) [-st.rc, st.rc].forEach((x) => vline(ctx, ax, x, DFT.rgba(col.fg, 0.5)));
      // (b) potentials
      const B = { x: 70, y: A.y + A.h + 70, w: lw, h: h - (A.y + A.h + 70) - 56 };
      const bx = draw.axes(ctx, B, { xmin: 0, xmax: 6, ymin: -7, ymax: 2, xticks: 6, yticks: [-6, -4, -2, 0, 2], xlabel: 'r (bohr)', ylabel: 'V(r) (Ha)' });
      ctx.save(); ctx.beginPath(); ctx.rect(B.x, B.y, B.w, B.h); ctx.clip();
      draw.path(ctx, RR, Array.from(RR, (r) => -Z / r), bx, { color: col.pos, width: 2.4 });
      if (showPS) draw.path(ctx, RR, Array.from(RR, (r) => P.Vps(r)), bx, { color: col.neg, width: 3 });
      ctx.restore();
      hline(ctx, bx, eps, DFT.rgba(col.fg2, 0.6), [2, 4]);
      draw.text(ctx, 'ε = −Z²/18', B.x + B.w - 4, bx.sy(eps) - 6, { size: 13, align: 'right', color: col.fg2 });
      if (showPS) vline(ctx, bx, st.rc, DFT.rgba(col.fg, 0.5));
      legend(ctx, B.x + 10, B.y + 12, [{ c: col.pos, t: 'all-electron, −Z/r' }].concat(showPS ? [{ c: col.neg, t: 'pseudo' }] : []));
      // (c) spectrum: missing norm beyond q, plotted vs E = q²/2
      const C2 = { x: w * 0.6 + 40, y: 76, w: w * 0.4 - 70, h: h - 164 };
      const cx2 = draw.axes(ctx, C2, { xmin: 0, xmax: 3.3, ymin: 1e-6, ymax: 1, logY: true, xticks: [0, 1, 2, 3], fmtX: (v) => '10' + ['⁰', '¹', '²', '³'][Math.round(v)], xlabel: 'E_cut = q²/2 (Ha)', ylabel: 'norm missing above E_cut' });
      const lE = Array.from(Qs, (q) => Math.log10(Math.max(1, (q * q) / 2)));
      ctx.save(); ctx.beginPath(); ctx.rect(C2.x, C2.y, C2.w, C2.h); ctx.clip();
      draw.path(ctx, lE, mAE, cx2, { color: col.pos, width: 2.5 });
      if (showPS) draw.path(ctx, lE, P.m, cx2, { color: col.neg, width: 2.5 });
      ctx.restore();
      hline(ctx, cx2, st.tol, col.hot);
      const qa = qAt(mAE), qp = qAt(P.m), Ea = (qa * qa) / 2, Ep = (qp * qp) / 2;
      const mark = (E, cc) => { if (isFinite(E)) { const x = Math.log10(Math.max(1, E)); draw.dot(ctx, cx2.sx(x), cx2.sy(st.tol), 6, cc, 3); } };
      mark(Ea, col.pos); if (showPS) mark(Ep, col.neg);
      const fmtE = (E) => (isFinite(E) ? E.toFixed(E < 10 ? 1 : 0) + ' Ha' : '> 1800 Ha');
      api.out(`<span class="tag">E<sub>cut</sub> all-electron</span> <b style="color:var(--pos)">${fmtE(Ea)}</b>` + (showPS ? ` <span class="tag">pseudo</span> <b style="color:var(--neg)">${fmtE(Ep)}</b> <span class="tag">N<sub>PW</sub> ratio ∝ (E<sub>AE</sub>/E<sub>PS</sub>)<sup>3/2</sup></span> <b>${isFinite(Ea / Ep) ? Math.pow(Ea / Ep, 1.5).toFixed(0) + '×' : '—'}</b> <span class="tag">norm inside r<sub>c</sub> PS/AE</span> <b>${(P.qps / P.qin).toFixed(2)}</b>` : ' <span class="tag">press → for the pseudopotential</span>'));
    });
  }

  /* ================================================================== slide 7: energy cutoff in a 2D reciprocal lattice */
  const ECUT = { list: [1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 36, 40], E: new Map(), ref: null, V0: 10, s: 0.5 };
  function gset(Ec) { const M = Math.floor(Math.sqrt(2 * Ec)), out = []; for (let i = -M; i <= M; i++) for (let j = -M; j <= M; j++) if (0.5 * (i * i + j * j) <= Ec + 1e-12) out.push([i, j]); return out; }
  /** lowest eigenvalue at Γ of H_GG' = ½|G|² δ + V_{G−G'} (Gaussian wells), preconditioned block Rayleigh–Ritz */
  function lowest2D(Ec) {
    const Gs = gset(Ec), N = Gs.length, { V0, s } = ECUT, H = new Float64Array(N * N);
    for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) { const dx = Gs[i][0] - Gs[j][0], dy = Gs[i][1] - Gs[j][1]; H[i * N + j] = -V0 * ((s * s) / TAU) * Math.exp((-(dx * dx + dy * dy) * s * s) / 2) + (i === j ? 0.5 * (Gs[i][0] ** 2 + Gs[i][1] ** 2) : 0); }
    const mv = (x) => { const y = new Float64Array(N); for (let i = 0; i < N; i++) { let q = 0; const o = i * N; for (let j = 0; j < N; j++) q += H[o + j] * x[j]; y[i] = q; } return y; };
    const dot = (a, b) => { let q = 0; for (let i = 0; i < N; i++) q += a[i] * b[i]; return q; };
    let x = new Float64Array(N); for (let i = 0; i < N; i++) x[i] = Math.exp((-(Gs[i][0] ** 2 + Gs[i][1] ** 2) * s * s) / 4);
    const n0 = Math.sqrt(dot(x, x)); for (let i = 0; i < N; i++) x[i] /= n0;
    let p = null, th = 0;
    for (let it = 0; it < 200; it++) {
      const Hx = mv(x); th = dot(x, Hx);
      const r = new Float64Array(N); for (let i = 0; i < N; i++) r[i] = Hx[i] - th * x[i];
      if (Math.sqrt(dot(r, r)) < 1e-10) break;
      for (let i = 0; i < N; i++) r[i] /= 0.5 * (Gs[i][0] ** 2 + Gs[i][1] ** 2) + 1;
      const Q = [];
      [x, r, p].forEach((b) => { if (!b) return; const v = Float64Array.from(b); Q.forEach((q) => { const cc = dot(q, v); for (let i = 0; i < N; i++) v[i] -= cc * q[i]; }); const nn = Math.sqrt(dot(v, v)); if (nn > 1e-10) { for (let i = 0; i < N; i++) v[i] /= nn; Q.push(v); } });
      const HQ = Q.map(mv), A = Q.map((qa) => HQ.map((hb) => dot(qa, hb)));
      const y = DFT.num.symEig(A).vectors[0];
      const xn = new Float64Array(N), pn = new Float64Array(N);
      Q.forEach((q, a) => { for (let i = 0; i < N; i++) { xn[i] += y[a] * q[i]; if (a) pn[i] += y[a] * q[i]; } });
      x = xn; p = pn;
    }
    return th;
  }
  function ecutViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', '2D square lattice, a = 2π bohr · Gaussian wells (model)');
    const st = { E: 8, Gd: Math.sqrt(16) };
    api.slider({ label: 'E_cut (Ha)', min: 0.5, max: 40, step: 0.5, value: st.E, fmt: (v) => v.toFixed(1), onInput: (v) => { st.E = v; } });
    const nCount = (E) => gset(E).length;
    const NE = []; for (let e = 0.5; e <= 40.001; e += 0.5) NE.push([e, nCount(e)]);
    api.raf((t, dt) => {
      if (ECUT.ref == null) ECUT.ref = lowest2D(90);
      else { const todo = ECUT.list.find((e) => !ECUT.E.has(e)); if (todo != null) ECUT.E.set(todo, lowest2D(todo)); }
      const Gt = Math.sqrt(2 * st.E); st.Gd += (Gt - st.Gd) * Math.min(1, dt * (api.reduceMotion ? 30 : 6));
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const S = Math.min(h - 70, w * 0.56), cx = 24 + S / 2, cy = h / 2 + 12, R = 9.6, u = S / (2 * R);
      ctx.save(); ctx.beginPath(); ctx.rect(cx - S / 2, cy - S / 2, S, S); ctx.clip();
      const g = ctx.createRadialGradient(cx, cy, 0, cx, cy, st.Gd * u);
      g.addColorStop(0, DFT.rgba(col.pos, 0.02)); g.addColorStop(0.85, DFT.rgba(col.pos, 0.08)); g.addColorStop(1, DFT.rgba(col.pos, 0.2));
      ctx.fillStyle = g; ctx.beginPath(); ctx.arc(cx, cy, st.Gd * u, 0, TAU); ctx.fill();
      ctx.strokeStyle = col.pos; ctx.lineWidth = 2; ctx.shadowColor = col.pos; ctx.shadowBlur = 12; ctx.stroke(); ctx.shadowBlur = 0;
      let inside = 0;
      for (let i = -9; i <= 9; i++) for (let j = -9; j <= 9; j++) {
        const x = cx + i * u, y = cy - j * u, inn = 0.5 * (i * i + j * j) <= st.E + 1e-12;
        if (inn) { inside++; draw.dot(ctx, x, y, 3.2, col.pos, 2.6); } else { ctx.fillStyle = DFT.rgba(col.muted, 0.55); ctx.beginPath(); ctx.arc(x, y, 1.8, 0, TAU); ctx.fill(); }
      }
      ctx.restore();
      ctx.strokeStyle = col.line2; ctx.strokeRect(cx - S / 2, cy - S / 2, S, S);
      draw.arrow(ctx, cx, cy, cx + st.Gd * u * 0.7071, cy - st.Gd * u * 0.7071, { color: col.fg, width: 1.6, head: 8 });
      draw.text(ctx, 'G_cut = √(2E_cut)', cx + st.Gd * u * 0.36 + 8, cy - st.Gd * u * 0.36, { size: 14, color: col.fg });
      draw.text(ctx, 'reciprocal lattice, b = 1 bohr⁻¹', cx - S / 2, cy - S / 2 - 10, { size: 13, color: col.muted });
      // convergence
      const bx0 = 24 + S + 70, bw = w - bx0 - 26;
      const A = { x: bx0, y: 76, w: bw, h: h * 0.38 - 20 };
      const ax = draw.axes(ctx, A, { xmin: 0, xmax: 40, ymin: 1e-4, ymax: 10, logY: true, xticks: [0, 10, 20, 30, 40], ylabel: 'E₀(E_cut) − E₀(∞) (Ha)' });
      const done = ECUT.list.filter((e) => ECUT.E.has(e));
      if (ECUT.ref != null && done.length) {
        const ys = done.map((e) => Math.max(1e-6, ECUT.E.get(e) - ECUT.ref));
        draw.path(ctx, done, ys, ax, { color: col.ok, width: 2.4 });
        done.forEach((e, i) => draw.dot(ctx, ax.sx(e), ax.sy(ys[i]), 3, col.ok));
      }
      vline(ctx, ax, st.E, DFT.rgba(col.fg, 0.5));
      const B = { x: bx0, y: A.y + A.h + 80, w: bw, h: h - (A.y + A.h + 80) - 56 };
      const bxa = draw.axes(ctx, B, { xmin: 0, xmax: 40, ymin: 0, ymax: 280, xticks: [0, 10, 20, 30, 40], yticks: [0, 100, 200], xlabel: 'E_cut (Ha)', ylabel: 'N_PW' });
      draw.path(ctx, NE.map((p) => p[0]), NE.map((p) => p[1]), bxa, { color: col.pos, width: 2 });
      draw.path(ctx, [0, 40], [0, TAU * 40], bxa, { color: col.fg2, width: 1.5, dash: [5, 4] });
      draw.dot(ctx, bxa.sx(st.E), bxa.sy(nCount(st.E)), 5, col.pos, 3);
      legend(ctx, B.x + 10, B.y + 12, [{ c: col.pos, t: 'counted' }]);
      legend(ctx, B.x + 10, B.y + 32, [{ c: col.fg2, t: '2D: πG²/b² = 2πE_cut', dash: [5, 4] }]);
      const N = nCount(st.E), E0 = ECUT.E.get(ECUT.list.reduce((a, e) => (e <= st.E && ECUT.E.has(e) ? e : a), ECUT.list[0]));
      const G = Math.sqrt(2 * st.E);
      api.out(`<span class="tag">G<sub>cut</sub></span> <b>${G.toFixed(2)} bohr⁻¹</b> <span class="tag">N<sub>PW</sub> (2D)</span> <b>${N}</b> <span class="tag">≈ 2πE<sub>cut</sub></span> <b>${(TAU * st.E).toFixed(0)}</b> <span class="tag">same E<sub>cut</sub> in 3D: (4π/3)G³</span> <b>${((4 * Math.PI) / 3 * G * G * G).toFixed(0)}</b> ` + (E0 != null && ECUT.ref != null ? `<span class="tag">E₀ (Γ)</span> <b>${E0.toFixed(4)} Ha</b>` : '<span class="tag">computing…</span>'));
    });
  }

  /* ================================================================== k-point sampling helpers (2D square BZ, k in units of b) */
  const TB = { mu: -1, refMetal: null, refIns: null };
  const epsTB = (kx, ky) => -2 * (Math.cos(TAU * kx) + Math.cos(TAU * ky));
  const fold = (v) => { let r = v - Math.round(v); if (r <= -0.5 + 1e-12) r += 1; return r; };
  function kgrid(M, type) { const ks = []; for (let r = 1; r <= M; r++) ks.push(type === 'mp' ? (2 * r - M - 1) / (2 * M) : fold((r - 1) / M)); return ks; }
  function sumGrid(M, type, fn) { const ks = kgrid(M, type), cs = ks.map((k) => Math.cos(TAU * k)); let s = 0; for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) s += fn(-2 * (cs[i] + cs[j])); return (2 * s) / (M * M); }
  const metalF = (e) => (e < TB.mu ? e : 0);
  const insF = (e) => -Math.sqrt(1 + e * e);
  function refs() {
    if (TB.refMetal == null) TB.refMetal = sumGrid(1200, 'mp', metalF);
    if (TB.refIns == null) TB.refIns = sumGrid(200, 'mp', insF);
  }

  /* ================================================================== slide 8: Monkhorst–Pack grid & irreducible wedge */
  function kptViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'square BZ, C₄ᵥ symmetry · tight-binding model');
    const st = { M: 4, type: 'gamma', fold: 0, foldT: 0, pts: null, irr: null };
    refs();
    function build() {
      const ks = kgrid(st.M, st.type), pts = [], map = new Map();
      ks.forEach((kx) => ks.forEach((ky) => {
        const a = Math.abs(kx), b = Math.abs(ky), X = Math.max(a, b), Y = Math.min(a, b), key = X.toFixed(6) + ',' + Y.toFixed(6);
        if (!map.has(key)) map.set(key, { x: X, y: Y, w: 0 });
        map.get(key).w++;
        pts.push({ x: kx, y: ky, tx: X, ty: Y });
      }));
      st.pts = pts; st.irr = [...map.values()];
      st.conv = {};
      ['gamma', 'mp'].forEach((ty) => { st.conv[ty] = []; for (let M = 1; M <= 24; M++) st.conv[ty].push([M, Math.max(1e-13, Math.abs(sumGrid(M, ty, metalF) - TB.refMetal)), Math.max(1e-13, Math.abs(sumGrid(M, ty, insF) - TB.refIns))]); });
    }
    api.slider({ label: 'M (M×M grid)', min: 1, max: 12, step: 1, value: st.M, fmt: (v) => `${v}×${v}`, onInput: (v) => { st.M = Math.round(v); build(); } });
    api.seg({ label: 'grid', options: [{ value: 'gamma', label: 'Γ-centred' }, { value: 'mp', label: 'Monkhorst–Pack' }], value: st.type, onChange: (v) => { st.type = v; build(); } });
    const fb = api.button('Fold into IBZ', () => { st.fold = st.fold ? 0 : 1; fb.innerHTML = st.fold ? 'Unfold' : 'Fold into IBZ'; }, { primary: true });
    build();
    // Fermi contour ε = μ
    const fs = []; for (let i = 0; i <= 200; i++) { const kx = -0.5 + i / 200, cy = -TB.mu / 2 - Math.cos(TAU * kx); if (Math.abs(cy) <= 1) fs.push([kx, Math.acos(cy) / TAU]); }
    api.raf((t, dt) => {
      st.foldT += ((st.fold ? 1 : 0) - st.foldT) * Math.min(1, dt * (api.reduceMotion ? 30 : 2.6));
      const f = ease(clamp(st.foldT, 0, 1));
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const S = Math.min(h - 80, w * 0.55), ox = 40, oy = (h - S) / 2 + 6;
      const X = (kx) => ox + (kx + 0.5) * S, Y = (ky) => oy + (0.5 - ky) * S;
      ctx.fillStyle = DFT.rgba(col.ink3 || '#16203a', 0.6); ctx.fillRect(ox, oy, S, S);
      // grid lines
      ctx.strokeStyle = DFT.rgba(col.line2, 0.6); ctx.lineWidth = 1; ctx.beginPath();
      for (let i = 1; i < 4; i++) { ctx.moveTo(X(-0.5 + i / 4), oy); ctx.lineTo(X(-0.5 + i / 4), oy + S); ctx.moveTo(ox, Y(-0.5 + i / 4)); ctx.lineTo(ox + S, Y(-0.5 + i / 4)); }
      ctx.stroke();
      // mirror lines
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg2, 0.25); ctx.setLineDash([4, 5]); ctx.beginPath(); ctx.moveTo(X(-0.5), Y(-0.5)); ctx.lineTo(X(0.5), Y(0.5)); ctx.moveTo(X(-0.5), Y(0.5)); ctx.lineTo(X(0.5), Y(-0.5)); ctx.stroke(); ctx.restore();
      // irreducible wedge
      ctx.save(); ctx.beginPath(); ctx.moveTo(X(0), Y(0)); ctx.lineTo(X(0.5), Y(0)); ctx.lineTo(X(0.5), Y(0.5)); ctx.closePath();
      ctx.fillStyle = DFT.rgba(col.ok, 0.12 + 0.1 * f); ctx.fill(); ctx.strokeStyle = DFT.rgba(col.ok, 0.8); ctx.lineWidth = 1.5; ctx.stroke(); ctx.restore();
      draw.text(ctx, 'IBZ = 1/8', X(0.5) - 8, Y(0.06), { size: 13, align: 'right', color: col.ok });
      // Fermi contour (4 quadrants)
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.violet, 0.6); ctx.lineWidth = 1.5;
      [1, -1].forEach((sy) => { ctx.beginPath(); fs.forEach((p, i) => { const x = X(p[0]), y = Y(sy * p[1]); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }); ctx.stroke(); });
      ctx.restore();
      ctx.strokeStyle = col.line2; ctx.strokeRect(ox, oy, S, S);
      draw.text(ctx, 'Γ', X(0) - 14, Y(0) + 16, { size: 14, color: col.fg }); draw.text(ctx, 'X', X(0.5) + 6, Y(0) + 5, { size: 14, color: col.fg }); draw.text(ctx, 'M', X(0.5) + 6, Y(0.5) + 5, { size: 14, color: col.fg });
      // points
      const r = clamp(S / (st.M * 5), 3, 9);
      st.pts.forEach((p) => { const x = X(lerp(p.x, p.tx, f)), y = Y(lerp(p.y, p.ty, f)); draw.dot(ctx, x, y, r, col.pos, f > 0.98 ? 0 : 2.2); });
      if (f > 0.98) st.irr.forEach((q) => { const x = X(q.x), y = Y(q.y); draw.dot(ctx, x, y, r * 1.25, col.pos, 3); draw.text(ctx, String(q.w), x + r + 3, y - r - 2, { size: 13, color: col.fg }); });
      // convergence
      const bx0 = ox + S + 70, A = { x: bx0, y: 60, w: w - bx0 - 26, h: h - 150 };
      const ax = draw.axes(ctx, A, { xmin: 0, xmax: 24, ymin: 1e-12, ymax: 10, logY: true, xticks: [1, 6, 12, 18, 24], fmtY: (v) => { const e = Math.round(Math.log10(v)); return e % 3 === 0 ? '1e' + e : ''; }, xlabel: 'M', ylabel: 'error |E(M) − E(∞)|' });
      const cv = st.conv[st.type];
      draw.path(ctx, cv.map((p) => p[0]), cv.map((p) => p[1]), ax, { color: col.pos, width: 2.2 });
      draw.path(ctx, cv.map((p) => p[0]), cv.map((p) => p[2]), ax, { color: col.neg, width: 2.2 });
      const cur = cv[st.M - 1];
      draw.dot(ctx, ax.sx(st.M), ax.sy(cur[1]), 5, col.pos, 3); draw.dot(ctx, ax.sx(st.M), ax.sy(cur[2]), 5, col.neg, 3);
      legend(ctx, A.x + A.w * 0.35, A.y + 12, [{ c: col.pos, t: 'metal (Fermi surface)' }]);
      legend(ctx, A.x + A.w * 0.35, A.y + 32, [{ c: col.neg, t: 'insulator (full band)' }]);
      api.out(`<span class="tag">k-points</span> <b>${st.M * st.M}</b> <span class="tag">irreducible</span> <b style="color:var(--ok)">${st.irr.length}</b> <span class="tag">weights</span> <b>${st.irr.map((q) => q.w).join(', ')}</b> <span class="tag">metal error</span> <b>${cur[1].toExponential(1)}</b> <span class="tag">insulator error</span> <b>${cur[2].toExponential(1)}</b>`);
    });
  }

  /* ================================================================== slide 9: metals — smearing and the tetrahedron (triangle) method */
  function smearViz(api) {
    const { col, draw } = api;
    const host = api.viz;
    const c = api.canvas();
    hud(api, '', 'tight-binding ε = −2t(cos k_xa + cos k_ya), μ = −t, t = 1');
    refs();
    const mu = TB.mu;
    const st = { sig: 0.15, kind: 'fd', M: 8 };
    const occ = (e, s, kind) => { if (s <= 0) return e < mu ? 1 : e > mu ? 0 : 0.5; const x = (e - mu) / s; return kind === 'fd' ? (x > 40 ? 0 : x < -40 ? 1 : 1 / (1 + Math.exp(x))) : 0.5 * erfc(x); };
    const MS = []; for (let M = 2; M <= 40; M++) MS.push(M);
    function triE(M) { // Γ-centred corners, two triangles per square, ε linear in each triangle
      let s = 0; const E = (i, j) => epsTB(i / M, j / M);
      const tri = (p) => {
        const poly = [];
        for (let k = 0; k < 3; k++) { const a = p[k], b = p[(k + 1) % 3], ia = a[2] < mu, ib = b[2] < mu; if (ia) poly.push(a); if (ia !== ib) { const q = (mu - a[2]) / (b[2] - a[2]); poly.push([a[0] + q * (b[0] - a[0]), a[1] + q * (b[1] - a[1]), mu]); } }
        let v = 0; for (let i = 1; i + 1 < poly.length; i++) { const A = poly[0], B = poly[i], C = poly[i + 1]; const ar = Math.abs((B[0] - A[0]) * (C[1] - A[1]) - (C[0] - A[0]) * (B[1] - A[1])) / 2; v += ar * (A[2] + B[2] + C[2]) / 3; }
        return v;
      };
      for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) {
        const x0 = i / M, x1 = (i + 1) / M, y0 = j / M, y1 = (j + 1) / M;
        const a = [x0, y0, E(i, j)], b = [x1, y0, E(i + 1, j)], cc = [x1, y1, E(i + 1, j + 1)], d = [x0, y1, E(i, j + 1)];
        s += tri([a, b, cc]) + tri([a, cc, d]);
      }
      return 2 * s;
    }
    const triC = MS.map((M) => Math.max(1e-9, Math.abs(triE(M) - TB.refMetal)));
    const sharpC = MS.map((M) => Math.max(1e-9, Math.abs(sumGrid(M, 'mp', metalF) - TB.refMetal)));
    let cur = null, faint = null, img = null;
    const HW = 150, off = document.createElement('canvas'); off.width = HW; off.height = HW; const og = off.getContext('2d'); img = og.createImageData(HW, HW);
    const curve = (s, kind) => { const fn = (e) => occ(e, s, kind) * e; const ref = s > 0 ? sumGrid(400, 'mp', fn) : TB.refMetal; return { ref, err: MS.map((M) => Math.max(1e-9, Math.abs(sumGrid(M, 'mp', fn) - ref))) }; };
    function build() {
      cur = curve(st.sig, st.kind);
      faint = [0.05, 0.3].map((s) => curve(s, st.kind));
      for (let i = 0; i < HW; i++) for (let j = 0; j < HW; j++) {
        const kx = -0.5 + (i + 0.5) / HW, ky = 0.5 - (j + 0.5) / HW, o = occ(epsTB(kx, ky), st.sig, st.kind);
        const cc = api.cmap.density(0.12 + 0.78 * o), p = (j * HW + i) * 4; img.data[p] = cc[0]; img.data[p + 1] = cc[1]; img.data[p + 2] = cc[2]; img.data[p + 3] = 255;
      }
      og.putImageData(img, 0, 0);
    }
    api.slider({ label: 'σ (t)', min: 0, max: 0.5, step: 0.01, value: st.sig, fmt: (v) => v.toFixed(2), onInput: (v) => { st.sig = v; build(); } });
    api.seg({ label: 'f', options: [{ value: 'fd', label: 'Fermi–Dirac' }, { value: 'g', label: 'Gaussian' }], value: st.kind, onChange: (v) => { st.kind = v; build(); } });
    api.slider({ label: 'M', min: 2, max: 40, step: 1, value: st.M, fmt: (v) => `${v}×${v}`, onInput: (v) => { st.M = Math.round(v); } });
    build();
    void host;
    const EE = api.num.linspace(-1, 1, 201);
    api.raf(() => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const S = Math.min(h - 90, w * 0.46), ox = 30, oy = 60;
      ctx.save(); ctx.imageSmoothingEnabled = true; ctx.drawImage(off, ox, oy, S, S); ctx.restore();
      ctx.strokeStyle = col.line2; ctx.strokeRect(ox, oy, S, S);
      const ks = api.num.linspace(-0.5, 0.5, st.M + 1); const kk = []; for (let r = 1; r <= st.M; r++) kk.push((2 * r - st.M - 1) / (2 * st.M));
      const rd = clamp(S / (st.M * 4), 1.6, 6);
      kk.forEach((kx) => kk.forEach((ky) => { const o = occ(epsTB(kx, ky), st.sig, st.kind); ctx.fillStyle = o > 0.5 ? DFT.rgba('#ffffff', 0.35 + 0.6 * o) : DFT.rgba(col.neg, 0.5 + 0.5 * (1 - o)); ctx.beginPath(); ctx.arc(ox + (kx + 0.5) * S, oy + (0.5 - ky) * S, rd, 0, TAU); ctx.fill(); }));
      void ks;
      draw.text(ctx, 'f(ε_k) over the BZ (bright = occupied)', ox, oy - 12, { size: 13, color: col.muted });
      // f(eps)
      const bx0 = ox + S + 60, bw = w - bx0 - 24;
      const A = { x: bx0, y: 76, w: bw, h: h * 0.3 - 20 };
      const ax = draw.axes(ctx, A, { xmin: -1, xmax: 1, ymin: 0, ymax: 1.05, xticks: [-1, 0, 1], yticks: [0, 0.5, 1], xlabel: 'ε − μ (t)', ylabel: 'occupation f' });
      draw.path(ctx, EE, Array.from(EE, (e) => (e < 0 ? 1 : 0)), ax, { color: col.hot, width: 1.6, dash: [5, 4] });
      if (st.sig > 0) {
        draw.path(ctx, EE, Array.from(EE, (e) => occ(e + mu, st.sig, 'fd')), ax, { color: col.pos, width: st.kind === 'fd' ? 3 : 1.4, alpha: st.kind === 'fd' ? 1 : 0.5 });
        draw.path(ctx, EE, Array.from(EE, (e) => occ(e + mu, st.sig, 'g')), ax, { color: col.neg, width: st.kind === 'g' ? 3 : 1.4, alpha: st.kind === 'g' ? 1 : 0.5 });
      }
      legend(ctx, A.x, A.y + A.h + 46, [{ c: col.hot, t: 'step', dash: [5, 4] }, { c: col.pos, t: 'Fermi–Dirac' }, { c: col.neg, t: 'Gaussian' }]);
      // convergence
      const B = { x: bx0, y: A.y + A.h + 100, w: bw, h: h - (A.y + A.h + 100) - 52 };
      const bxa = draw.axes(ctx, B, { xmin: 0, xmax: 40, ymin: 1e-8, ymax: 1, logY: true, xticks: [0, 10, 20, 30, 40], fmtY: (v) => { const e = Math.round(Math.log10(v)); return e % 2 === 0 ? '1e' + e : ''; }, xlabel: 'M (M×M k-points)', ylabel: '|E_σ(M) − E_σ(∞)|' });
      faint.forEach((fc) => draw.path(ctx, MS, fc.err, bxa, { color: col.muted, width: 1.4, alpha: 0.7 }));
      draw.path(ctx, MS, sharpC, bxa, { color: col.hot, width: 2 });
      draw.path(ctx, MS, triC, bxa, { color: col.violet, width: 2.2 });
      draw.path(ctx, MS, cur.err, bxa, { color: col.pos, width: 3 });
      const iM = st.M - 2;
      draw.dot(ctx, bxa.sx(st.M), bxa.sy(cur.err[iM]), 5, col.pos, 3);
      vline(ctx, bxa, st.M, DFT.rgba(col.fg, 0.4));
      legend(ctx, B.x + B.w * 0.42, B.y + 12, [{ c: col.hot, t: 'σ = 0' }, { c: col.pos, t: `σ = ${st.sig.toFixed(2)}` }]);
      legend(ctx, B.x + B.w * 0.42, B.y + 32, [{ c: col.muted, t: 'σ = 0.05, 0.3' }, { c: col.violet, t: 'triangles' }]);
      const bias = cur.ref - TB.refMetal;
      api.out(`<span class="tag">E<sub>σ</sub>(M)</span> <b>${sumGrid(st.M, 'mp', (e) => occ(e, st.sig, st.kind) * e).toFixed(5)}</b> <span class="tag">error vs E<sub>σ</sub>(∞)</span> <b>${cur.err[iM].toExponential(1)}</b> <span class="tag">smearing bias E<sub>σ</sub>(∞) − E<sub>0</sub>(∞)</span> <b style="color:var(--hot)">${bias.toExponential(2)} t</b> <span class="tag">triangle method error</span> <b style="color:var(--violet)">${triC[iM].toExponential(1)}</b>`);
    });
  }

  /* ================================================================== slide 10: ionic relaxation (LJ model) */
  function relaxViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'LJ model, reduced units ε = σ = 1');
    const N = 9;
    let seed = 7;
    const st = { algo: 'fire', ftol: 1e-3, x: null, y: null, vx: null, vy: null, dt: 0.004, a: 0.1, np: 0, step: 0, hist: [], done: false, E: 0, F: null };
    function energyForces(x, y) {
      let E = 0; const fx2 = new Float64Array(N), fy2 = new Float64Array(N);
      for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
        const dx = x[i] - x[j], dy = y[i] - y[j], r2 = dx * dx + dy * dy, ir6 = 1 / (r2 * r2 * r2);
        E += 4 * (ir6 * ir6 - ir6);
        const ff = (24 * (2 * ir6 * ir6 - ir6)) / r2; fx2[i] += ff * dx; fy2[i] += ff * dy; fx2[j] -= ff * dx; fy2[j] -= ff * dy;
      }
      return { E, fx: fx2, fy: fy2 };
    }
    function reset(newRandom) {
      if (newRandom) seed += 1;
      const rnd = api.num.rng(seed * 97 + 3), x = [], y = [];
      while (x.length < N) { const px = (rnd() - 0.5) * 4.2, py = (rnd() - 0.5) * 4.2; if (x.every((q, i) => (q - px) ** 2 + (y[i] - py) ** 2 > 1.1 * 1.1)) { x.push(px); y.push(py); } }
      st.x = Float64Array.from(x); st.y = Float64Array.from(y); restart();
    }
    function restart() { st.vx = new Float64Array(N); st.vy = new Float64Array(N); st.dt = 0.01; st.a = 0.1; st.np = 0; st.step = 0; st.hist = []; st.done = false; evalNow(); }
    function evalNow() { const r = energyForces(st.x, st.y); st.E = r.E; st.F = r; st.fmax = 0; for (let i = 0; i < N; i++) st.fmax = Math.max(st.fmax, Math.hypot(r.fx[i], r.fy[i])); }
    function stepOnce() {
      const F = st.F;
      if (st.algo === 'sd') {
        for (let i = 0; i < N; i++) { let dx = 0.006 * F.fx[i], dy = 0.006 * F.fy[i]; const l = Math.hypot(dx, dy); if (l > 0.05) { dx *= 0.05 / l; dy *= 0.05 / l; } st.x[i] += dx; st.y[i] += dy; }
      } else {
        let P = 0, vn = 0, fn = 0;
        for (let i = 0; i < N; i++) { P += F.fx[i] * st.vx[i] + F.fy[i] * st.vy[i]; vn += st.vx[i] ** 2 + st.vy[i] ** 2; fn += F.fx[i] ** 2 + F.fy[i] ** 2; }
        vn = Math.sqrt(vn); fn = Math.sqrt(fn) || 1;
        if (P > 0) {
          for (let i = 0; i < N; i++) { st.vx[i] = (1 - st.a) * st.vx[i] + (st.a * vn * F.fx[i]) / fn; st.vy[i] = (1 - st.a) * st.vy[i] + (st.a * vn * F.fy[i]) / fn; }
          if (++st.np > 5) { st.dt = Math.min(st.dt * 1.1, 0.04); st.a *= 0.99; }
        } else { st.vx.fill(0); st.vy.fill(0); st.dt *= 0.5; st.a = 0.1; st.np = 0; }
        for (let i = 0; i < N; i++) { st.vx[i] += F.fx[i] * st.dt; st.vy[i] += F.fy[i] * st.dt; st.x[i] += st.vx[i] * st.dt; st.y[i] += st.vy[i] * st.dt; }
      }
      st.step++; evalNow();
      st.hist.push([st.step, st.E, Math.max(st.fmax, 1e-9)]); if (st.hist.length > 4000) st.hist.shift();
      if (st.fmax < st.ftol) st.done = true;
    }
    api.seg({ label: 'algorithm', options: [{ value: 'fire', label: 'FIRE' }, { value: 'sd', label: 'steepest descent' }], value: st.algo, onChange: (v) => { st.algo = v; restart(); } });
    api.slider({ label: 'f_tol', min: -4, max: -1, step: 0.25, value: -3, fmt: (v) => '1e' + v.toFixed(2).replace(/\.?0+$/, ''), onInput: (v) => { st.ftol = Math.pow(10, v); st.done = st.fmax < st.ftol; } });
    api.button('Shake', () => { const rnd = api.num.rng((seed += 13)); for (let i = 0; i < N; i++) { st.x[i] += (rnd() - 0.5) * 0.5; st.y[i] += (rnd() - 0.5) * 0.5; } restart(); });
    api.button('New cluster', () => reset(true), { primary: true });
    reset(false);
    api.raf((t, dt) => {
      if (!st.done) { const n = api.reduceMotion ? 1 : st.algo === 'sd' ? 6 : 3; for (let k = 0; k < n && !st.done; k++) stepOnce(); }
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const S = Math.min(h - 70, w * 0.52), cx0 = 30 + S / 2, cy0 = h / 2 + 8;
      let mx = 0, my = 0; for (let i = 0; i < N; i++) { mx += st.x[i]; my += st.y[i]; } mx /= N; my /= N;
      const u = S / 6.5, X = (q) => cx0 + (q - mx) * u, Y = (q) => cy0 - (q - my) * u;
      ctx.strokeStyle = DFT.rgba(col.line2, 0.6); ctx.strokeRect(cx0 - S / 2, cy0 - S / 2, S, S);
      ctx.strokeStyle = DFT.rgba(col.neg, 0.35); ctx.lineWidth = 2; ctx.beginPath();
      for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) if (Math.hypot(st.x[i] - st.x[j], st.y[i] - st.y[j]) < 1.35) { ctx.moveTo(X(st.x[i]), Y(st.y[i])); ctx.lineTo(X(st.x[j]), Y(st.y[j])); }
      ctx.stroke();
      for (let i = 0; i < N; i++) {
        const px = X(st.x[i]), py = Y(st.y[i]), rad = u * 0.42;
        const g = ctx.createRadialGradient(px - rad * 0.35, py - rad * 0.35, rad * 0.1, px, py, rad);
        g.addColorStop(0, '#fff6e0'); g.addColorStop(0.45, col.pos); g.addColorStop(1, DFT.rgba(col.pos, 0.25));
        ctx.fillStyle = g; ctx.beginPath(); ctx.arc(px, py, rad, 0, TAU); ctx.fill();
        const fl = Math.hypot(st.F.fx[i], st.F.fy[i]);
        if (fl > 1e-6) { const L = clamp(Math.log10(fl / st.ftol + 1) * 14, 0, u * 1.6); draw.arrow(ctx, px, py, px + (st.F.fx[i] / fl) * L, py - (st.F.fy[i] / fl) * L, { color: fl < st.ftol ? col.ok : col.hot, width: 2.2, head: 8 }); }
      }
      draw.text(ctx, 'arrows: F_I (log length)', cx0 - S / 2, cy0 - S / 2 - 10, { size: 13, color: col.muted });
      const bx0 = 30 + S + 70, bw = w - bx0 - 26;
      const hs = st.hist, n = Math.max(20, st.step);
      const A = { x: bx0, y: 56, w: bw, h: h * 0.36 };
      let emin = 0, emax = -1; hs.forEach((p) => { emin = Math.min(emin, p[1]); emax = Math.max(emax, p[1]); });
      if (emax <= emin) emax = emin + 1;
      const ax = draw.axes(ctx, A, { xmin: 0, xmax: n, ymin: emin - 0.05 * (emax - emin), ymax: emax + 0.05 * (emax - emin), xticks: 4, yticks: 4, ylabel: 'E (ε)' });
      draw.path(ctx, hs.map((p) => p[0]), hs.map((p) => p[1]), ax, { color: col.pos, width: 2.2 });
      const B = { x: bx0, y: A.y + A.h + 76, w: bw, h: h - (A.y + A.h + 76) - 52 };
      const bxa = draw.axes(ctx, B, { xmin: 0, xmax: n, ymin: 1e-5, ymax: 1e3, logY: true, xticks: 4, xlabel: 'optimization step', ylabel: 'max_I |F_I| (ε/σ)' });
      hline(ctx, bxa, st.ftol, col.ok);
      draw.path(ctx, hs.map((p) => p[0]), hs.map((p) => p[2]), bxa, { color: st.done ? col.ok : col.hot, width: 2 });
      api.out(`<span class="tag">step</span> <b>${st.step}</b> <span class="tag">E</span> <b>${st.E.toFixed(5)} ε</b> <span class="tag">max|F<sub>I</sub>|</span> <b>${st.fmax.toExponential(2)}</b> <span class="tag">f<sub>tol</sub></span> <b>${st.ftol.toExponential(0)}</b> ${st.done ? '<b style="color:var(--ok)">relaxed: all |F| &lt; f_tol ✓</b>' : '<span class="tag">relaxing…</span>'}`);
    });
  }

  /* ================================================================== slide 11: DFT codes */
  const CODES = [
    { n: 'ABINIT', basis: 'plane waves', pot: 'norm-conserving · PAW', url: 'www.abinit.org', tags: ['pw', 'nc', 'paw'], kind: 'paw' },
    { n: 'VASP', basis: 'plane waves', pot: 'PAW (also ultrasoft)', url: 'www.vasp.at', tags: ['pw', 'paw', 'us'], kind: 'paw' },
    { n: 'Quantum ESPRESSO', basis: 'plane waves', pot: 'NC · ultrasoft · PAW', url: 'www.quantum-espresso.org', tags: ['pw', 'nc', 'us', 'paw'], kind: 'us' },
    { n: 'WIEN2k', basis: 'FP-(L)APW + lo', pot: 'all-electron', url: 'susi.theochem.tuwien.ac.at', tags: ['ae'], kind: 'ae' },
    { n: 'CASTEP', basis: 'plane waves', pot: 'ultrasoft · norm-conserving', url: 'www.castep.org', tags: ['pw', 'us', 'nc'], kind: 'nc' },
  ];
  function codesViz(api) {
    const { col, draw } = api;
    const host = api.viz;
    host.style.display = 'grid'; host.style.gridTemplateColumns = 'repeat(5, 1fr)'; host.style.gap = '18px';
    const st = { filter: 'all' };
    const cards = CODES.map((cd) => {
      const card = document.createElement('div'); card.className = 'card'; card.style.cssText = 'transition:opacity .3s,border-color .3s,transform .3s;position:relative;';
      const ic = document.createElement('div'); ic.style.cssText = 'position:relative;height:190px;border-radius:8px;overflow:hidden;background:rgba(10,15,30,.6);';
      card.appendChild(ic);
      card.insertAdjacentHTML('beforeend', `<h3>${cd.n}</h3><p><b style="color:var(--pos)">${cd.basis}</b></p><p>${cd.pot}</p><p style="font-family:var(--f-mono);font-size:14px;color:var(--muted);word-break:break-all">${cd.url}</p>`);
      host.appendChild(card);
      return { cd, card, cv: api.canvas(ic) };
    });
    api.seg({ label: 'highlight', options: [{ value: 'all', label: 'all' }, { value: 'pw', label: 'plane waves' }, { value: 'paw', label: 'PAW' }, { value: 'us', label: 'ultrasoft' }, { value: 'nc', label: 'norm-conserving' }, { value: 'ae', label: 'all-electron' }], value: 'all', onChange: (v) => { st.filter = v; } });
    function icon(c, kind, t) {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const yc = h * 0.55, atoms = [w * 0.3, w * 0.72], rc = Math.min(w * 0.13, h * 0.24);
      atoms.forEach((ax) => {
        const g = ctx.createRadialGradient(ax, yc, 0, ax, yc, rc); g.addColorStop(0, DFT.rgba(col.pos, 0.35)); g.addColorStop(1, DFT.rgba(col.pos, 0));
        ctx.fillStyle = g; ctx.beginPath(); ctx.arc(ax, yc, rc, 0, TAU); ctx.fill();
        ctx.save(); ctx.strokeStyle = DFT.rgba(kind === 'ae' ? col.violet : col.fg2, 0.6); ctx.setLineDash(kind === 'paw' || kind === 'ae' ? [] : [3, 3]); ctx.beginPath(); ctx.arc(ax, yc, rc, 0, TAU); ctx.stroke(); ctx.restore();
        draw.dot(ctx, ax, yc, 3, '#ffffff');
      });
      const wave = (x, sharp) => {
        let y = 0.55 * Math.cos((TAU * x) / w * 1.0 - t * 1.6) + 0.3 * Math.cos((TAU * x) / w * 2.0 - t * 2.3 + 1) + 0.15 * Math.cos((TAU * x) / w * 3.0 - t * 3.1);
        if (sharp) atoms.forEach((ax) => { const d = Math.abs(x - ax) / rc; if (d < 1) y += 0.6 * Math.cos(d * 9 - t * 2) * (1 - d) * (1 - d); });
        return yc - y * h * 0.25;
      };
      const showAE = kind === 'ae' || kind === 'paw', m0 = 14, m1 = w - 14;
      const trace = (sharp) => { ctx.beginPath(); for (let x = m0; x <= m1; x += 2) { const y = wave(x, sharp); x > m0 ? ctx.lineTo(x, y) : ctx.moveTo(x, y); } ctx.stroke(); };
      if (showAE) { ctx.strokeStyle = DFT.rgba(kind === 'ae' ? col.violet : col.hot, kind === 'ae' ? 0.95 : 0.55); ctx.lineWidth = kind === 'ae' ? 2.4 : 1.4; trace(true); }
      if (kind !== 'ae') { ctx.strokeStyle = col.neg; ctx.lineWidth = 2.4; trace(false); }
      const lab = { paw: 'smooth PW + PAW augmentation', us: 'smooth PW, ultrasoft core', nc: 'smooth PW, norm-conserving', ae: 'atomic-like in spheres + PW outside' }[kind];
      draw.text(ctx, lab, 10, 20, { size: 13, color: col.fg2 });
    }
    api.raf((t) => {
      const tt = api.reduceMotion ? 0 : t;
      cards.forEach((k) => {
        const on = st.filter === 'all' || k.cd.tags.includes(st.filter);
        k.card.style.opacity = on ? '1' : '0.3'; k.card.style.borderColor = on && st.filter !== 'all' ? 'var(--pos)' : ''; k.card.style.transform = on && st.filter !== 'all' ? 'translateY(-4px)' : '';
        icon(k.cv, k.cd.kind, tt);
      });
    });
  }

  DFT.chapter({
    n: 12,
    title: 'Practical Aspects',
    outline: ['How accurate is DFT?', 'Basis set', 'Pseudopotential approach', 'Energy cutoff', 'Brillouin-zone integration', 'Ionic relaxation'],
    slides: [
      {
        title: 'How accurate are DFT calculations?',
        html: String.raw`<ul>
<li><b>Physical accuracy</b>: how close is a predicted property to the value measured in experiment? (set by the xc functional)</li>
<li><b>Numerical accuracy</b>: is the calculation a well-converged solution of the KS equations? Continuous orbitals make it an infinite-dimensional problem.</li>
<li>Check separately: basis set size, number of k points.</li>
</ul>
<div class="eq">\[ \psi(\vr)=\sum_{j=1}^{K}c_j\,e^{-\alpha_j r^2},\qquad E(K)\ \xrightarrow{K\to\infty}\ E_{\text{exact}} \]</div>
<small class="cite">LSDA H atom ≈ −0.479 Ha vs exact −0.5 Ha (Perdew &amp; Zunger 1981). Sholl &amp; Steckel, Ch. 3.</small>`,
        viz: accuracyViz,
      },
      {
        title: 'Basis set',
        html: String.raw`<ul>
<li>The wavefunction is a linear combination of basis functions (a complete set).</li>
<li><span class="neg">Localized</span> (Gaussian) orbitals: molecules, decay to zero far away; few functions.</li>
<li><span class="pos">Plane waves</span>: first choice for crystals and (nearly) free electrons; definite momentum, systematic.</li>
</ul>
<div class="eq">\[ \psi(x)=\sum_i c_i\,\varphi_i(x) \]
\[ \varphi_G=\tfrac{1}{\sqrt L}e^{iGx},\ \ |G|\le G_{\max},\ \ E_{\text{cut}}=\tfrac12G_{\max}^2 \]
\[ \varphi_j=e^{-\alpha_jx^2},\quad \alpha_j=0.1\cdot3^{\,j} \]</div>
<p><small>The cusp and core wiggles need very short wavelengths (Heisenberg: Δx·Δp ≳ ħ), so plane waves converge slowly there.</small></p>`,
        viz: basisViz,
      },
      {
        title: 'Bloch’s theorem',
        html: String.raw`<ul>
<li>For non-interacting electrons in a periodic potential \(v(\vr+\vR)=v(\vr)\):</li>
</ul>
<div class="eq">\[ \psi_{n\vk}(\vr)=e^{i\vk\cdot\vr}\,u_{n\vk}(\vr),\qquad u_{n\vk}(\vr+\vR)=u_{n\vk}(\vr) \]</div>
<ul>
<li>One primitive cell suffices instead of a macroscopic crystal.</li>
<li>All states are labelled by \(\vk\) in the 1st Brillouin zone and band index \(n\).</li>
</ul>
<div class="eq">\[ \psi(x+a)=e^{ika}\,\psi(x),\qquad |\psi(x+a)|^2=|\psi(x)|^2 \]</div>`,
        viz: blochViz,
      },
      {
        title: 'Plane waves → band structure',
        html: String.raw`<p>Expand \(u_{nk}\) in reciprocal-lattice plane waves; the Schrödinger equation becomes a matrix (“central”) equation at every \(k\):</p>
<div class="eq">\[ \psi_{nk}(x)=\sum_{G}c_{n,k+G}\,e^{i(k+G)x} \]
\[ \sum_{G'}\Big[\tfrac12|k+G|^2\delta_{GG'}+V_{G-G'}\Big]c_{G'}=\varepsilon_{nk}\,c_G \]</div>
<div class="eq">\[ V(x)=-2V_1\cos\tfrac{2\pi x}{a}\ \Rightarrow\ V_{\pm b}=-V_1,\qquad \Delta\varepsilon_{\pi/a}\approx2|V_1| \]</div>
<p><small>Sweeping marker: the eigenvector at that k. Near ±π/a two plane waves mix equally: standing waves open the gap.</small></p>`,
        viz: bandViz,
      },
      {
        title: 'fcc gold: cell & Brillouin zone',
        layout: 'wide',
        html: String.raw`<ul>
<li>Bulk Au: conventional cubic cell (4 atoms) or primitive cell (1 atom).</li>
<li>States are specified by \(\vk\) in the 1st BZ: for fcc a truncated octahedron.</li>
</ul>
<div class="eq">\[ \Gamma(0,0,0),\ X(0,1,0),\ L(\tfrac12,\tfrac12,\tfrac12) \]
\[ W(\tfrac12,1,0),\ K(\tfrac34,\tfrac34,0),\ U(\tfrac14,1,\tfrac14) \]
<div class="eq-label">in units of 2π/a</div></div>
<div class="eq">\[ \varepsilon_n(\vk)=\tfrac12\big|\vk+\vG\big|^2\quad(\text{empty lattice}) \]</div>
<small>Bands along Γ–X–W–L–Γ–K for free electrons in the fcc lattice (a = 4.08 Å): the s–p skeleton of the real Au bands, without the d bands.</small>`,
        viz: fccViz,
      },
      {
        title: 'Core region & pseudopotentials',
        layout: 'wide',
        html: String.raw`<ul>
<li><span class="hot">Core</span>: rapidly oscillating wavefunction → huge \(E_{\text{cut}}\). <span class="ok">Interstitial</span>: smooth, few plane waves.</li>
<li class="step">Only valence electrons bond: replace −Z/r by a smooth \(V^{\text{PS}}\) (“frozen core”).</li>
</ul>
<div class="eq step">\[ \psi^{\text{PS}}=\psi^{\text{AE}},\ \ V^{\text{PS}}=-\tfrac{Z}{r}\quad(r\ge r_c) \]
\[ V^{\text{PS}}=\varepsilon+\frac{(r\psi^{\text{PS}})''}{2\,r\psi^{\text{PS}}}\quad(r\lt r_c) \]</div>
<small class="step">Norm-conserving: Hamann, Schlüter &amp; Chiang, PRL 43, 1494 (1979) · ultrasoft: Vanderbilt, PRB 41, 7892 (1990) · PAW: Blöchl, PRB 50, 17953 (1994). APW: plane waves outside, atomic-like functions inside spheres, matched at the sphere.</small>`,
        viz: pseudoViz,
      },
      {
        title: 'Energy cutoff',
        html: String.raw`<ul>
<li>Periodic \(u_{\vk}\) expands in plane waves with reciprocal-lattice vectors \(\vG\): an infinite sum.</li>
<li>Low-energy components matter most → keep only kinetic energies below \(E_{\text{cut}}\).</li>
</ul>
<div class="eq">\[ \psi_{\vk}(\vr)=\sum_{\frac12|\vk+\vG|^2\lt E_{\text{cut}}}c_{\vk+\vG}\,e^{i(\vk+\vG)\cdot\vr} \]</div>
<div class="eq">\[ N_{\text{PW}}\approx\frac{\Omega}{6\pi^2}\,(2E_{\text{cut}})^{3/2}\ \ (3\text{D}),\qquad \propto E_{\text{cut}}\ \ (2\text{D}) \]</div>
<small class="cite">Converge E_cut like fcc Cu in Sholl &amp; Steckel (12×12×12 k points).</small>`,
        viz: ecutViz,
      },
      {
        title: 'Brillouin-zone integration',
        html: String.raw`<ul>
<li>Density etc. need \(\sum_n\) and \(\int_{\text{BZ}}\dd\vk\) → a sum over k points, M × M × M.</li>
<li>Symmetry: evaluate only the <span class="ok">irreducible</span> wedge, with weights.</li>
</ul>
<div class="eq">\[ \frac{1}{\Omega_{\text{BZ}}}\int_{\text{BZ}}F(\vk)\,\dd\vk\approx\sum_{\vk\in\text{IBZ}}w_{\vk}F(\vk) \]
\[ k_r=\frac{2r-M-1}{2M}\,b,\quad r=1,\dots,M\ \ (\text{MP}) \]</div>
<small class="cite">Monkhorst &amp; Pack, PRB 13, 5188 (1976). 4×4 in 2D: Γ-centred → 6, shifted → 3 irreducible k points.</small>`,
        viz: kptViz,
      },
      {
        title: 'Metals: Fermi surface & smearing',
        layout: 'wide',
        html: String.raw`<ul>
<li>The occupation jumps from 1 to 0 at the Fermi surface → many k points.</li>
<li><span class="violet">Tetrahedron</span> method: interpolate linearly inside tetrahedra (triangles in 2D).</li>
<li><span class="pos">Smearing</span>: make the step continuous.</li>
</ul>
<div class="eq">\[ f_{\text{FD}}=\frac{1}{1+e^{(\varepsilon-\mu)/\sigma}} \]
\[ f_{\text{G}}=\tfrac12\,\text{erfc}\Big(\frac{\varepsilon-\mu}{\sigma}\Big) \]
\[ E_\sigma(M)=\frac{2}{M^2}\sum_{\vk}f(\varepsilon_{\vk})\,\varepsilon_{\vk} \]</div>
<small class="cite">Blöchl, Jepsen &amp; Andersen, PRB 49, 16233 (1994). Larger σ converges faster but shifts the answer.</small>`,
        viz: smearViz,
      },
      {
        title: 'Ionic relaxation',
        html: String.raw`<ul>
<li>Hellmann–Feynman: forces on ions analytically from the ground state.</li>
<li>Equilibrium: all forces zero (in practice below \(f_{\text{tol}}\)).</li>
<li>Forces are sensitive to errors in the ground state; the same theorem gives the stress.</li>
</ul>
<div class="eq">\[ \mathbf F_I=-\frac{\partial E}{\partial\vR_I}=-\bra{\Psi}\frac{\partial\hat H}{\partial\vR_I}\ket{\Psi} \]</div>
<div class="eq"><div class="eq-label">model energy surface</div>\[ E=\sum_{I\lt J}4\varepsilon\Big[\Big(\tfrac{\sigma}{R_{IJ}}\Big)^{12}-\Big(\tfrac{\sigma}{R_{IJ}}\Big)^{6}\Big],\quad \max_I|\mathbf F_I|\lt f_{\text{tol}} \]</div>`,
        viz: relaxViz,
      },
      {
        title: 'Existing programs for DFT',
        layout: 'full',
        html: String.raw`<p>Widely used codes differ mainly in the <b>basis</b> and in how they treat the <b>core</b>.</p>`,
        panel: '<div class="viz bare" data-viz></div><div class="controls"></div>',
        viz: codesViz,
      },
    ],
  });
})();
