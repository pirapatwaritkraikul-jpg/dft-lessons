/* Chapter 8 — Kohn–Sham Density Functional Theory
 * Everything numerical on these slides comes from two real solvers written below:
 *  (1) a 1D Kohn–Sham model (soft-Coulomb ions + Hartree, LDA-type exchange, doubly occupied orbitals),
 *  (2) exact diagonalisation (Lanczos) of a 1D two-electron molecule + exact Kohn–Sham inversion. */
(function () {
  'use strict';
  const D = window.DFT, num = D.num, C = D.col, rgba = D.rgba, draw = D.draw;
    const CX = Math.cbrt(3 / Math.PI);  // v_x = −(3n/π)^{1/3} = −CX n^{1/3}

  /* ---------------------------------------------------------------- styles (chapter-scoped) */
  try {
    const st = document.createElement('style');
    st.textContent = `
      .c08-legend{position:absolute;right:16px;top:12px;display:flex;gap:16px;font:14px var(--f-mono);color:var(--fg-2);pointer-events:none}
      .c08-legend i{display:inline-block;width:16px;height:3px;border-radius:2px;vertical-align:middle;margin-right:6px}
      .c08-small .eq{font-size:19px;padding:10px 14px}
      .c08-small p,.c08-small li{font-size:20px}
    `;
    document.head.appendChild(st);
  } catch (e) {}

  /* ================================================================= 1D Kohn–Sham model */
  /** Diatomic 1D "molecule": two soft-Coulomb ions of charge Z = N/2 at ±d/2, N electrons in N/2 doubly occupied orbitals.
   *  v_ext(x) = −Σ_A Z/√((x−X_A)²+1),  v_H(x) = ∫ n(x')/√((x−x')²+1) dx',  v_x = −(3n/π)^{1/3}  (3D-LDA form on the 1D density: toy). */
  function KSModel(N, d, opt) {
    opt = opt || {};
    const L = opt.L || 12, M = opt.M || 301;
    const x = num.linspace(-L, L, M), h = x[1] - x[0], Z = N / 2, XA = -d / 2, XB = d / 2, k = N / 2;
    const vext = new Float64Array(M);
    for (let i = 0; i < M; i++) vext[i] = -Z / Math.sqrt((x[i] - XA) ** 2 + 1) - Z / Math.sqrt((x[i] - XB) ** 2 + 1);
    const wk = new Float64Array(M);
    for (let j = 0; j < M; j++) wk[j] = h / Math.sqrt((j * h) ** 2 + 1);
    const Enn = (Z * Z) / Math.sqrt(d * d + 1);
    function hartree(n) {
      const v = new Float64Array(M);
      for (let i = 0; i < M; i++) { let s = 0; for (let j = 0; j < M; j++) s += n[j] * wk[i > j ? i - j : j - i]; v[i] = s; }
      return v;
    }
    function vxOf(n) { const v = new Float64Array(M); for (let i = 0; i < M; i++) v[i] = -CX * Math.cbrt(Math.max(n[i], 0)); return v; }
    const integ = (a, b) => { let s = 0; if (b) for (let i = 0; i < M; i++) s += a[i] * b[i]; else for (let i = 0; i < M; i++) s += a[i]; return s * h; };
    /** one KS cycle: n_in → v_eff → {φ_i, ε_i} → n_out.  E = Σ f ε − E_H[n_in] − ∫v_xc n_in + E_xc[n_in]  (f = 2) */
    function iterate(nin) {
      const vH = hartree(nin), vx = vxOf(nin), veff = new Float64Array(M);
      for (let i = 0; i < M; i++) veff[i] = vext[i] + vH[i] + vx[i];
      const sol = num.schrodinger1D(x, veff, k);
      const nout = new Float64Array(M);
      sol.psi.forEach((p) => { for (let i = 0; i < M; i++) nout[i] += 2 * p[i] * p[i]; });
      let Eband = 0; for (let i = 0; i < k; i++) Eband += 2 * sol.E[i];
      const EH = 0.5 * integ(vH, nin), Evxc = integ(vx, nin), Exc = 0.75 * Evxc;
      let R = 0; for (let i = 0; i < M; i++) R += Math.abs(nout[i] - nin[i]); R *= h;
      return { nin, nout, vH, vx, veff, eps: sol.E, psi: sol.psi, R, E: Eband - EH - Evxc + Exc, Eband, EH, Evxc, Exc };
    }
    /** energy terms of E_KS evaluated at the output of a (converged) iteration */
    function components(r) {
      const Ts = r.Eband - integ(r.veff, r.nout);
      const Eext = integ(vext, r.nout);
      const vHo = hartree(r.nout), EH = 0.5 * integ(vHo, r.nout);
      const vxo = vxOf(r.nout), Exc = 0.75 * integ(vxo, r.nout);
      const Eel = Ts + Eext + EH + Exc;
      return { Ts, Eext, EH, Exc, Eel, Enn, Etot: Eel + Enn, vHo, vxo };
    }
    /** superposition of normalised Gaussians on the ions (width w); kind 'asym' puts 1% more charge on the left ion */
    function guess(kind, w) {
      const n = new Float64Array(M); if (kind === 'zero') return n;
      w = w || 1.2; const fA = kind === 'asym' ? 1.01 : 1, fB = kind === 'asym' ? 0.99 : 1, nr = 1 / (Math.sqrt(2 * Math.PI) * w);
      for (let i = 0; i < M; i++) n[i] = Z * nr * (fA * Math.exp(-((x[i] - XA) ** 2) / (2 * w * w)) + fB * Math.exp(-((x[i] - XB) ** 2) / (2 * w * w)));
      return n;
    }
    /** quick robust SCF (symmetrised density, linear mixing) used where only the converged answer is shown */
    function solve(n0, o) {
      o = o || {}; const a = o.alpha || 0.4, tol = o.tol || 1e-7, maxIt = o.maxIt || 400;
      let n = n0 ? Float64Array.from(n0) : guess('atoms'), r = null;
      for (let it = 0; it < maxIt; it++) {
        r = iterate(n); if (r.R < tol) break;
        const nn = new Float64Array(M);
        for (let i = 0; i < M; i++) nn[i] = (1 - a) * n[i] + a * r.nout[i];
        for (let i = 0; i < M; i++) n[i] = 0.5 * (nn[i] + nn[M - 1 - i]);
      }
      r.comp = components(r);
      return r;
    }
    /** Hellmann–Feynman force on ion B (positive = pushes B outward): F_B = Z∫n (x−X_B)/((x−X_B)²+1)^{3/2} dx + Z² d/(d²+1)^{3/2} */
    function forceB(n) {
      let s = 0; for (let i = 0; i < M; i++) { const u = x[i] - XB; s += n[i] * u / Math.pow(u * u + 1, 1.5); }
      return -Z * s * h + (Z * Z * d) / Math.pow(d * d + 1, 1.5);
    }
    return { N, d, L, M, x, h, Z, XA, XB, k, vext, Enn, hartree, vxOf, iterate, components, guess, solve, forceB, integ };
  }
  const ksCache = new Map();
  function ksSolved(N, d) {
    const key = N + ':' + d.toFixed(3);
    if (ksCache.has(key)) return ksCache.get(key);
    const m = KSModel(N, d); const r = m.solve(); const out = { m, r };
    if (ksCache.size > 60) ksCache.clear();
    ksCache.set(key, out); return out;
  }

  /* ================================================================= exact two-electron 1D molecule */
  /** H(x1,x2) = −½(∂₁²+∂₂²) + v_ext(x1) + v_ext(x2) + λ/√((x1−x2)²+1), ions Z = 1 at ±d/2. Lanczos with full re-orthogonalisation.
   *  Returns ground state Ψ (spatially symmetric singlet), E, density n(x) = 2∫|Ψ(x,x')|²dx'. */
  function exact2e(d, lam, M, L) {
    M = M || 90; L = L || 9;
    const x = num.linspace(-L, L, M), h = x[1] - x[0], t = 1 / (2 * h * h), n2 = M * M;
    const ve = new Float64Array(M);
    for (let i = 0; i < M; i++) ve[i] = -1 / Math.sqrt((x[i] + d / 2) ** 2 + 1) - 1 / Math.sqrt((x[i] - d / 2) ** 2 + 1);
    const V = new Float64Array(n2);
    for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) V[i * M + j] = ve[i] + ve[j] + lam / Math.sqrt((x[i] - x[j]) ** 2 + 1);
    const H = (v, out) => {
      for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) {
        const q = i * M + j; let s = (4 * t + V[q]) * v[q];
        if (i > 0) s -= t * v[q - M]; if (i < M - 1) s -= t * v[q + M];
        if (j > 0) s -= t * v[q - 1]; if (j < M - 1) s -= t * v[q + 1];
        out[q] = s;
      }
    };
    const dot = (a, b) => { let s = 0; for (let q = 0; q < n2; q++) s += a[q] * b[q]; return s; };
    const Vs = [], al = [], be = [];
    let v = new Float64Array(n2);
    for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) v[i * M + j] = Math.exp(-0.25 * (x[i] * x[i] + x[j] * x[j]));
    let nv = Math.sqrt(dot(v, v)); for (let q = 0; q < n2; q++) v[q] /= nv;
    let w = new Float64Array(n2), Eold = 1e9;
    for (let it = 0; it < 220; it++) {
      Vs.push(v); H(v, w);
      if (it > 0) { const b = be[it - 1], p = Vs[it - 1]; for (let q = 0; q < n2; q++) w[q] -= b * p[q]; }
      const a = dot(w, v); al.push(a); for (let q = 0; q < n2; q++) w[q] -= a * v[q];
      for (let r = 0; r < 2; r++) for (const u of Vs) { const s = dot(w, u); for (let q = 0; q < n2; q++) w[q] -= s * u[q]; }
      if (it % 10 === 9) {
        const T = num.tridiagLowest(Float64Array.from(al), Float64Array.from(be), 1);
        if (Math.abs(T.values[0] - Eold) < 1e-11) break; Eold = T.values[0];
      }
      const b = Math.sqrt(dot(w, w)); if (b < 1e-12) break; be.push(b);
      v = w; for (let q = 0; q < n2; q++) v[q] /= b; w = new Float64Array(n2);
    }
    const m = al.length, T = num.tridiagLowest(Float64Array.from(al), Float64Array.from(be.slice(0, m - 1)), 1);
    const s = T.vectors[0], psi = new Float64Array(n2);
    for (let j = 0; j < m; j++) { const sj = s[j], Vj = Vs[j]; for (let q = 0; q < n2; q++) psi[q] += sj * Vj[q]; }
    let nn = Math.sqrt(dot(psi, psi) * h * h); let sg = 0; for (let q = 0; q < n2; q++) sg += psi[q]; if (sg < 0) nn = -nn;
    for (let q = 0; q < n2; q++) psi[q] /= nn;
    const n = new Float64Array(M);
    for (let i = 0; i < M; i++) { let a = 0; for (let j = 0; j < M; j++) a += psi[i * M + j] ** 2; n[i] = 2 * a * h; }
    let Vexp = 0; for (let q = 0; q < n2; q++) Vexp += V[q] * psi[q] * psi[q]; Vexp *= h * h;
    let Vee = 0; for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) Vee += psi[i * M + j] ** 2 / Math.sqrt((x[i] - x[j]) ** 2 + 1); Vee *= lam * h * h;
    return { x, h, M, L, d, lam, ve, psi, E: T.values[0], n, T: T.values[0] - Vexp, Vee };
  }
  /** exact Kohn–Sham inversion for two electrons in one orbital: φ = √(n/2), v_s = ε + ½φ''/φ, ε = −I = E(2e) − E(1e) */
  function ksInvert(ex) {
    const { x, h, M, n, ve } = ex;
    const E1 = num.schrodinger1D(x, ve, 1).E[0], eps = ex.E - E1;
    const phi = new Float64Array(M); for (let i = 0; i < M; i++) phi[i] = Math.sqrt(Math.max(n[i], 0) / 2);
    let nmax = 0; for (let i = 0; i < M; i++) nmax = Math.max(nmax, n[i]);
    const vs = new Float64Array(M), ok = new Uint8Array(M);
    let i0 = M, i1 = -1;
    for (let i = 1; i < M - 1; i++) if (n[i] > 2e-5 * nmax) { ok[i] = 1; i0 = Math.min(i0, i); i1 = Math.max(i1, i); }
    for (let i = 0; i < M; i++) {
      const j = Math.max(i0, Math.min(i1, i));
      vs[i] = eps + (0.5 * (phi[j + 1] - 2 * phi[j] + phi[j - 1])) / (h * h * phi[j]);
    }
    // check: solve the KS equation in the inverted potential and rebuild the density
    const sol = num.schrodinger1D(x, vs, 1), ns = new Float64Array(M);
    for (let i = 0; i < M; i++) ns[i] = 2 * sol.psi[0][i] ** 2;
    let dn = 0; for (let i = 0; i < M; i++) dn = Math.max(dn, Math.abs(ns[i] - n[i]));
    let Ts = 0; for (let i = 0; i < M - 1; i++) Ts += (phi[i + 1] - phi[i]) ** 2; Ts += phi[0] ** 2 + phi[M - 1] ** 2; Ts *= 2 * 0.5 / h;
    return { E1, eps, phi, vs, ok, ns, dn, Ts, epsSolved: sol.E[0] };
  }
  const exCache = new Map();
  function exactCached(d, lam) {
    const key = d.toFixed(2) + ':' + lam.toFixed(2);
    if (exCache.has(key)) return exCache.get(key);
    const ex = exact2e(d, lam); const ks = ksInvert(ex); const o = { ex, ks };
    if (exCache.size > 24) exCache.clear();
    exCache.set(key, o); return o;
  }

  /* ================================================================= small drawing helpers */
  function panelBox(ctx, x, y, w, h, title) {
    ctx.save();
    ctx.fillStyle = rgba(C.ink, 0.35); ctx.strokeStyle = rgba(C.line2, 0.7); ctx.lineWidth = 1;
    roundRect(ctx, x, y, w, h, 10); ctx.fill(); ctx.stroke();
    if (title) draw.text(ctx, title, x + 12, y + 20, { size: 13, color: C.muted });
    ctx.restore();
  }
  function roundRect(ctx, x, y, w, h, r) {
    ctx.beginPath(); ctx.moveTo(x + r, y); ctx.lineTo(x + w - r, y); ctx.quadraticCurveTo(x + w, y, x + w, y + r);
    ctx.lineTo(x + w, y + h - r); ctx.quadraticCurveTo(x + w, y + h, x + w - r, y + h); ctx.lineTo(x + r, y + h);
    ctx.quadraticCurveTo(x, y + h, x, y + h - r); ctx.lineTo(x, y + r); ctx.quadraticCurveTo(x, y, x + r, y); ctx.closePath();
  }
  function ionMarks(ctx, ax, xs, label) {
    xs.forEach((X) => {
      const px = ax.sx(X), py = ax.box.y + ax.box.h;
      draw.dot(ctx, px, py - 7, 5, C.fg, 2.6);
      if (label) draw.text(ctx, label, px, py - 16, { size: 13, color: C.fg2, align: 'center' });
    });
  }
  const fmt = (v, p = 3) => (Number.isFinite(v) ? v.toFixed(p) : '—');
  const lerpArr = (disp, target, k) => { if (!disp || disp.length !== target.length) return Float64Array.from(target); for (let i = 0; i < target.length; i++) disp[i] += (target[i] - disp[i]) * k; return disp; };
  function heatImage(M, val, vmax, gamma) {
    const cv = document.createElement('canvas'); cv.width = M; cv.height = M;
    const cx = cv.getContext('2d'), img = cx.createImageData(M, M);
    for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) {
      const v = Math.pow(Math.max(0, val(i, j)) / vmax, gamma || 0.6), c = D.cmap.density(v), p = ((M - 1 - j) * M + i) * 4;
      img.data[p] = c[0]; img.data[p + 1] = c[1]; img.data[p + 2] = c[2]; img.data[p + 3] = 255;
    }
    cx.putImageData(img, 0, 0); return cv;
  }
  /** draw.path clipped to the axes box (data arrays may extend beyond the plotted x-range) */
  function clipPath(ctx, xs, ys, ax, o) { ctx.save(); ctx.beginPath(); ctx.rect(ax.box.x, ax.box.y - 3, ax.box.w, ax.box.h + 6); ctx.clip(); draw.path(ctx, xs, ys, ax, o); ctx.restore(); }
  /** canvas that re-fits itself when the panel height changes (controls / readout wrapping) */
  function mkCanvas(api, host) { const c = api.canvas(host); api.raf(() => { const p = c.cv.parentNode; if (p && p.clientWidth > 0 && (p.clientHeight !== c.h || p.clientWidth !== c.w)) c.fit(); }); return c; }
  function sliderVisual(sl, v, txt) { sl.input.value = v; const mn = +sl.input.min, mx = +sl.input.max; sl.input.style.setProperty('--p', ((v - mn) / (mx - mn)) * 100 + '%'); const o = sl.el.querySelector('output'); if (o) o.textContent = txt; }
  function toggleBtn(api, label, on, onChange, parent) {
    const b = api.button(label, () => { on = !on; b.classList.toggle('primary', on); onChange(on); }, { primary: on }, parent);
    return b;
  }

  /* ================================================================= slides */
  const slides = [];

  /* ---------------------------------------------------------------- 1. Kohn–Sham approach */
  slides.push({
    title: 'Kohn–Sham approach',
    html: String.raw`
      <p>Kohn &amp; Sham (1965): replace the real system of <em>N interacting</em> electrons by an artificial system of <em>N non-interacting</em> electrons that has the <strong>same density</strong>.</p>
      <div class="eq">\[ n_{\text{real}}(\vr)\;=\;n_s(\vr)=\sum_{i=1}^{N}|\varphi_i(\vr)|^2 \]</div>
      <ul>
        <li>Problem moves from the unknown universal \(F[n]\) to finding this non-interacting system.</li>
        <li class="step"><span class="pos">Left:</span> exact \(\Psi(x_1,x_2)\) of a 1D two-electron molecule. The diagonal \(x_1=x_2\) is depleted: the electrons avoid each other.</li>
        <li class="step"><span class="neg">Right:</span> KS system: one doubly occupied orbital in the potential \(v_s(x)\) that reproduces \(n\). No hole on the diagonal, same \(n(x)\).</li>
      </ul>
      <small>1D soft-Coulomb model, Z = 1 ions. Ψ: exact diagonalisation (Lanczos); v<sub>s</sub>: exact inversion of n. Dots: Monte-Carlo samples.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let d = 2.0, lam = 1.0, data = null, dirty = true, lastIn = -1e9, imgL = null, imgR = null;
      const rng = num.rng(11);
      const W = { L: { i: 40, j: 50, trail: [] }, R: { i: 40, j: 50, trail: [] } };
      const disp = { L: [0, 0], R: [0, 0] };
      function compute() {
        data = exactCached(d, lam);
        const { ex, ks } = data, M = ex.M;
        let vmax = 0;
        for (let q = 0; q < M * M; q++) vmax = Math.max(vmax, ex.psi[q] ** 2);
        for (let i = 0; i < M; i++) vmax = Math.max(vmax, (ks.phi[i] ** 2) * (ks.phi[i] ** 2));
        imgL = heatImage(M, (i, j) => ex.psi[i * M + j] ** 2, vmax);
        imgR = heatImage(M, (i, j) => ks.phi[i] ** 2 * ks.phi[j] ** 2, vmax);
        dirty = false;
        api.out(`<span><span class="tag">E₀ (exact)</span> <b>${fmt(ex.E, 4)}</b> Ha</span><span><span class="tag">T</span> <b>${fmt(ex.T, 4)}</b></span><span><span class="tag">T<sub>s</sub></span> <b>${fmt(ks.Ts, 4)}</b></span><span><span class="tag">T−T<sub>s</sub></span> <b>${fmt(ex.T - ks.Ts, 4)}</b></span><span><span class="tag">ε = −I</span> <b>${fmt(ks.eps, 4)}</b></span><span><span class="tag">max|n−n<sub>s</sub>|</span> <b>${ks.dn.toExponential(1)}</b></span>`);
      }
      api.slider({ label: 'd (bond)', min: 0, max: 6, step: 0.1, value: d, fmt: (v) => v.toFixed(1) + ' bohr', onInput: (v) => { d = v; dirty = true; lastIn = performance.now(); } });
      api.slider({ label: 'λ (e–e strength)', min: 0, max: 1, step: 0.05, value: lam, fmt: (v) => v.toFixed(2), onInput: (v) => { lam = v; dirty = true; lastIn = performance.now(); } });
      function mcStep(side) {
        const { ex, ks } = data, M = ex.M, w = W[side];
        const P = side === 'L' ? (i, j) => ex.psi[i * M + j] ** 2 : (i, j) => ks.phi[i] ** 2 * ks.phi[j] ** 2;
        for (let s = 0; s < 3; s++) {
          let i = w.i, j = w.j; const dl = Math.round((rng() * 2 - 1) * 5);
          if (rng() < 0.5) i += dl; else j += dl;
          if (i < 0 || j < 0 || i >= M || j >= M) continue;
          const p0 = P(w.i, w.j), p1 = P(i, j);
          if (p1 >= p0 || rng() * p0 < p1) { w.i = i; w.j = j; }
        }
        w.trail.push([w.i, w.j]); if (w.trail.length > 70) w.trail.shift();
      }
      let acc = 0;
      api.raf((t, dt) => {
        const { ctx, w, h } = c;
        if (dirty && performance.now() - lastIn > 140) compute();
        ctx.clearRect(0, 0, w, h);
        if (!data) return;
        const { ex, ks } = data, M = ex.M, x = ex.x;
        acc += dt; const rate = api.reduceMotion ? 0.25 : 0.06;
        while (acc > rate) { acc -= rate; mcStep('L'); mcStep('R'); }
        const pad = 18, hw = (w - 3 * pad) / 2, S = Math.max(120, Math.min(hw - 60, h - 44 - 100 - 200));
        const xr = 6;
        ['L', 'R'].forEach((side, si) => {
          const x0 = pad + si * (hw + pad), col = si ? C.neg : C.pos;
          panelBox(ctx, x0, 6, hw, 140 + S + 26);
          draw.text(ctx, si ? 'KOHN–SHAM: non-interacting' : 'REAL: interacting electrons', x0 + 14, 28, { size: 14, color: col, weight: 500 });
          draw.text(ctx, si ? 'v_s(x)' : 'v_ext(x)', x0 + hw - 14, 28, { size: 13, color: C.muted, align: 'right' });
          // strip: potential + two electrons
          const ax = draw.axes(ctx, { x: x0 + 40, y: 42, w: hw - 60, h: 78 }, { xmin: -xr, xmax: xr, ymin: -2.4, ymax: 0.6, xticks: [], yticks: [-2, -1, 0], grid: false });
          const vv = si ? ks.vs : ex.ve, xs = [], ys = [];
          for (let i = 0; i < M; i++) if (Math.abs(x[i]) <= xr) { xs.push(x[i]); ys.push(Math.max(-2.4, Math.min(0.6, vv[i]))); }
          clipPath(ctx, xs, ys, ax, { color: si ? C.neg : rgba(C.fg2, 0.9), width: 2, fill: rgba(si ? C.neg : C.fg2, 0.07), base: 0.6 });
          if (si) { const yE = ax.sy(ks.eps); ctx.save(); ctx.setLineDash([5, 4]); ctx.strokeStyle = rgba(C.neg, 0.6); ctx.beginPath(); ctx.moveTo(ax.box.x, yE); ctx.lineTo(ax.box.x + ax.box.w, yE); ctx.stroke(); ctx.restore(); draw.text(ctx, 'ε', ax.box.x + ax.box.w + 4, yE + 4, { size: 13, color: C.neg }); }
          const wk = W[side], tgt = [x[wk.i], x[wk.j]];
          const dp = disp[side]; dp[0] += (tgt[0] - dp[0]) * 0.3; dp[1] += (tgt[1] - dp[1]) * 0.3;
          const ey = 42 + 78 - 10, p1 = ax.sx(Math.max(-xr, Math.min(xr, dp[0]))), p2 = ax.sx(Math.max(-xr, Math.min(xr, dp[1])));
          if (!si && lam > 0) {
            const r = Math.abs(dp[0] - dp[1]), a = Math.min(0.9, lam / Math.sqrt(r * r + 1));
            ctx.save(); ctx.strokeStyle = rgba(C.hot, a); ctx.lineWidth = 2; ctx.setLineDash([4, 4]);
            ctx.beginPath(); ctx.moveTo(p1, ey); ctx.quadraticCurveTo((p1 + p2) / 2, ey - 34, p2, ey); ctx.stroke(); ctx.restore();
            draw.text(ctx, '1/|x₁−x₂|', (p1 + p2) / 2, ey - 26, { size: 13, color: rgba(C.hot, Math.max(0.35, a)), align: 'center' });
          }
          draw.dot(ctx, p1, ey, 6, col, 3); draw.dot(ctx, p2, ey, 6, col, 3);
          // heatmap
          const hx = x0 + (hw - S) / 2 + 12, hy = 150;
          const i0 = Math.max(0, Math.round((-xr - x[0]) / ex.h)), i1 = Math.min(M - 1, Math.round((xr - x[0]) / ex.h));
          ctx.save(); ctx.imageSmoothingEnabled = true;
          ctx.drawImage(si ? imgR : imgL, i0, M - 1 - i1, i1 - i0 + 1, i1 - i0 + 1, hx, hy, S, S);
          ctx.strokeStyle = C.line2; ctx.strokeRect(hx + 0.5, hy + 0.5, S, S);
          const mapX = (v) => hx + ((v - x[i0]) / (x[i1] - x[i0])) * S, mapY = (v) => hy + S - ((v - x[i0]) / (x[i1] - x[i0])) * S;
          ctx.setLineDash([5, 5]); ctx.strokeStyle = rgba(C.fg, 0.35); ctx.beginPath(); ctx.moveTo(mapX(-xr), mapY(-xr)); ctx.lineTo(mapX(xr), mapY(xr)); ctx.stroke(); ctx.setLineDash([]);
          wk.trail.forEach((p, k) => { ctx.fillStyle = rgba(C.fg, 0.08 + 0.5 * (k / wk.trail.length)); ctx.beginPath(); ctx.arc(mapX(x[p[0]]), mapY(x[p[1]]), 2.2, 0, 7); ctx.fill(); });
          draw.dot(ctx, mapX(dp[0]), mapY(dp[1]), 5, col, 3);
          ctx.restore();
          draw.text(ctx, 'x₁', hx + S - 4, hy + S + 18, { size: 13, color: C.muted, align: 'right' });
          draw.text(ctx, 'x₂', hx - 8, hy + 12, { size: 13, color: C.muted, align: 'right' });
          draw.text(ctx, si ? '|φ(x₁)φ(x₂)|²' : '|Ψ(x₁,x₂)|²', hx + 8, hy + 20, { size: 14, color: C.fg });
          if (!si && lam > 0.05) draw.text(ctx, 'x₁ = x₂ depleted', mapX(1.2), mapY(2.6), { size: 13, color: C.hot });
        });
        // bottom: the densities coincide
        const by = 150 + S + 46, bh = h - by - 52;
        if (bh > 50) {
          const nmax = Math.max(...ex.n) * 1.15;
          const ax = draw.axes(ctx, { x: pad + 44, y: by, w: w - 2 * pad - 60, h: bh }, { xmin: -xr, xmax: xr, ymin: 0, ymax: nmax, yticks: 3, xlabel: 'x (bohr)', ylabel: 'n(x)' });
          const xs = [], a = [], b = [];
          for (let i = 0; i < M; i++) if (Math.abs(x[i]) <= xr) { xs.push(x[i]); a.push(ex.n[i]); b.push(ks.ns[i]); }
          clipPath(ctx, xs, a, ax, { color: C.pos, width: 3, fill: rgba(C.pos, 0.16) });
          clipPath(ctx, xs, b, ax, { color: C.neg, width: 2.5, dash: [8, 6] });
          ionMarks(ctx, ax, [-d / 2, d / 2]);
          draw.text(ctx, '— n from Ψ', ax.box.x + 12, by + 18, { size: 13, color: C.pos });
          draw.text(ctx, '- - n_s = 2|φ|², φ solved in v_s', ax.box.x + ax.box.w - 12, by + 18, { size: 13, color: C.neg, align: 'right' });
        }
      });
    },
  });

  /* ---------------------------------------------------------------- 2. KS energy functional */
  slides.push({
    title: 'Kohn–Sham energy functional',
    html: String.raw`<div class="c08-small" style="display:flex;flex-direction:column;gap:14px">
      <p>Orbital-free DFT: everything is a functional of \(n\):</p>
      <div class="eq">\[E[n]=T[n]+\int v_{\text{ext}}\,n\,\dd\vr+E_{ee}[n]\]</div>
      <p>Kohn–Sham: use the kinetic energy of the <em>non-interacting</em> electrons, written with orbitals:</p>
      <div class="eq">\[E=T_s[\{\varphi_i\}]+\int v_{\text{ext}}\,n\,\dd\vr+E_H[n]+E\xc[n]\]
      \[T_s=-\tfrac12\sum_i f_i\bra{\varphi_i}\nabla^2\ket{\varphi_i},\qquad n=\sum_i f_i|\varphi_i|^2\]</div>
      <p class="step">\(E\xc=(T-T_s)+(E_{ee}-E_H)\): all that we do not know exactly.</p>
      <small>Live: converged 1D KS model, f<sub>i</sub> = 2. Each bar = area under its energy-density curve (right).</small></div>`,
    viz(api) {
      const c = mkCanvas(api);
      let N = 4, d = 2.0, res = null, hover = -1;
      const dispV = {};
      const terms = [
        { k: 'Ts', label: 'T_s', col: C.pos },
        { k: 'Eext', label: 'E_ext', col: C.neg },
        { k: 'EH', label: 'E_H', col: C.violet },
        { k: 'Exc', label: 'E_xc', col: DFT.col.blue },
        { k: 'Eel', label: 'E_el', col: C.fg, total: true },
        { k: 'Enn', label: 'E_nn', col: C.muted },
        { k: 'Etot', label: 'E_tot', col: C.ok, total: true },
      ];
      function compute() {
        res = ksSolved(N, d);
        const cp = res.r.comp;
        api.out(terms.map((t) => `<span><span class="tag">${t.label.replace('_', '<sub>') + '</sub>'}</span> <b>${fmt(cp[t.k], 3)}</b></span>`).join('') + '<span class="tag">Ha</span>');
      }
      api.seg({ label: 'N', options: [2, 4, 6, 8], value: N, onChange: (v) => { N = v; compute(); } });
      api.slider({ label: 'd (bond)', min: 0.6, max: 6, step: 0.1, value: d, fmt: (v) => v.toFixed(1) + ' bohr', onInput: (v) => { d = v; compute(); } });
      compute();
      c.cv.addEventListener('pointermove', (e) => { const p = c.pointer(e); hover = -1; if (c._bars) c._bars.forEach((b, i) => { if (p.x >= b.x && p.x <= b.x + b.w) hover = i; }); });
      c.cv.addEventListener('pointerleave', () => (hover = -1));
      let yr = null;
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const cp = res.r.comp, m = res.m, r = res.r, k = Math.min(1, dt * 7);
        terms.forEach((tm) => { dispV[tm.k] = dispV[tm.k] == null ? cp[tm.k] : dispV[tm.k] + (cp[tm.k] - dispV[tm.k]) * k; });
        // waterfall
        const WW = Math.round(w * 0.47), bx = 70, by = 50, bw = WW - bx - 10, bh = h - by - 70;
        let cum = 0, lo = 0, hi = 0; const segs = [];
        terms.forEach((tm) => {
          const v = dispV[tm.k];
          if (tm.total) { segs.push({ a: 0, b: v, tm }); cum = v; }
          else { segs.push({ a: cum, b: cum + v, tm }); cum += v; }
          lo = Math.min(lo, segs[segs.length - 1].a, segs[segs.length - 1].b); hi = Math.max(hi, segs[segs.length - 1].a, segs[segs.length - 1].b);
        });
        const tr = [lo * 1.12 - 0.5, hi * 1.12 + 0.5];
        yr = yr ? [yr[0] + (tr[0] - yr[0]) * k, yr[1] + (tr[1] - yr[1]) * k] : tr;
        const ax = draw.axes(ctx, { x: bx, y: by, w: bw, h: bh }, { xmin: 0, xmax: terms.length, ymin: yr[0], ymax: yr[1], xticks: [], yticks: 6, ylabel: 'energy (Ha)' });
        const zy = ax.sy(0); ctx.strokeStyle = rgba(C.fg2, 0.5); ctx.beginPath(); ctx.moveTo(bx, zy); ctx.lineTo(bx + bw, zy); ctx.stroke();
        const slot = bw / terms.length; c._bars = [];
        segs.forEach((s, i) => {
          const x0 = bx + i * slot + slot * 0.16, ww = slot * 0.68, y1 = ax.sy(Math.max(s.a, s.b)), y2 = ax.sy(Math.min(s.a, s.b));
          c._bars.push({ x: x0, w: ww });
          ctx.save();
          const on = hover === i;
          ctx.shadowColor = s.tm.col; ctx.shadowBlur = on ? 22 : 10;
          const g = ctx.createLinearGradient(0, y1, 0, y2); g.addColorStop(0, rgba(s.tm.col, s.tm.total ? 0.55 : 0.9)); g.addColorStop(1, rgba(s.tm.col, s.tm.total ? 0.25 : 0.45));
          ctx.fillStyle = g; roundRect(ctx, x0, y1, ww, Math.max(2, y2 - y1), 4); ctx.fill();
          ctx.shadowBlur = 0; if (s.tm.total) { ctx.strokeStyle = s.tm.col; ctx.lineWidth = 1.5; ctx.stroke(); }
          ctx.restore();
          if (i < segs.length - 1 && !segs[i + 1].tm.total) { ctx.save(); ctx.setLineDash([3, 3]); ctx.strokeStyle = rgba(C.fg2, 0.4); ctx.beginPath(); ctx.moveTo(x0 + ww, ax.sy(s.b)); ctx.lineTo(x0 + slot, ax.sy(s.b)); ctx.stroke(); ctx.restore(); }
          draw.text(ctx, s.tm.label, x0 + ww / 2, by + bh + 22, { size: 14, color: s.tm.col, align: 'center' });
          const val = dispV[s.tm.k];
          draw.text(ctx, (val >= 0 ? '+' : '') + val.toFixed(2), x0 + ww / 2, (val >= 0 && !s.tm.total) || (s.tm.total && val > 0) ? y1 - 6 : y2 + 16, { size: 13, color: C.fg, align: 'center' });
        });
        draw.text(ctx, 'waterfall: E_el = T_s + E_ext + E_H + E_xc', bx, 16, { size: 13, color: C.fg2 });
        // energy densities (integrands)
        const px0 = WW + 50, pw = w - px0 - 20, x = m.x, M = m.M, f = 2;
        const ts = new Float64Array(M), ee = new Float64Array(M), eh = new Float64Array(M), ex = new Float64Array(M);
        r.psi.forEach((p) => { for (let i = 0; i < M - 1; i++) { const g = (p[i + 1] - p[i]) / m.h; ts[i] += 0.5 * f * g * g; } });
        for (let i = 0; i < M; i++) { ee[i] = m.vext[i] * r.nout[i]; eh[i] = 0.5 * cp.vHo[i] * r.nout[i]; ex[i] = 0.75 * cp.vxo[i] * r.nout[i]; }
        const curves = [[ts, C.pos, 0], [ee, C.neg, 1], [eh, C.violet, 2], [ex, DFT.col.blue, 3]];
        let ymin = 0, ymax = 0; curves.forEach(([a]) => { for (let i = 0; i < M; i++) { ymin = Math.min(ymin, a[i]); ymax = Math.max(ymax, a[i]); } });
        const xr = Math.min(9, d / 2 + 5);
        const ax2 = draw.axes(ctx, { x: px0, y: by, w: pw, h: bh }, { xmin: -xr, xmax: xr, ymin: ymin * 1.08, ymax: ymax * 1.15 + 0.05, yticks: 6, xlabel: 'x (bohr)', ylabel: 'energy density (Ha/bohr)' });
        const zz = ax2.sy(0); ctx.strokeStyle = rgba(C.fg2, 0.5); ctx.beginPath(); ctx.moveTo(px0, zz); ctx.lineTo(px0 + pw, zz); ctx.stroke();
        const hk = hover >= 0 && hover < 4 ? hover : -1;
        curves.forEach(([a, col, idx]) => { const on = hk < 0 || hk === idx; clipPath(ctx, x, a, ax2, { color: rgba(col, on ? 1 : 0.25), width: on ? 2.6 : 1.5, fill: rgba(col, on ? (hk === idx ? 0.3 : 0.1) : 0.03) }); });
        ionMarks(ctx, ax2, [m.XA, m.XB]);
        draw.text(ctx, 'hover a bar → its integrand', px0 + pw, 22, { size: 13, color: C.muted, align: 'right' });
      });
    },
  });

  /* ---------------------------------------------------------------- 3. Minimise over orbitals → KS equation */
  slides.push({
    title: 'Minimising over orbitals',
    html: String.raw`<div class="c08-small" style="display:flex;flex-direction:column;gap:12px">
      <p>\(E\) depends on \(n\), and \(n\) on the orbitals: minimise \(E\) w.r.t. \(\varphi_i^*\), keeping them orthonormal:</p>
      <div class="eq">\[\mathcal L=E[\{\varphi_i\}]-\sum_{ij}\varepsilon_{ij}\big(\braket{\varphi_i|\varphi_j}-\delta_{ij}\big)\]</div>
      <div class="eq step">\[\frac{\delta E}{\delta\varphi_i^*}=\frac{\delta T_s}{\delta\varphi_i^*}+\frac{\delta E}{\delta n}\frac{\delta n}{\delta\varphi_i^*}=\Big[-\tfrac12\nabla^2+v_{\text{eff}}\Big]\varphi_i\]</div>
      <div class="eq step">\[\hat h_{\text{KS}}\,\varphi_i=\sum_j\varepsilon_{ij}\,\varphi_j\]</div>
      <div class="eq step">\[\varphi_i'=\sum_j U_{ij}\varphi_j:\quad n'=n,\quad \hat h_{\text{KS}}\varphi_i'=\varepsilon_i\varphi_i'\]</div>
      <small>Live: steepest descent φ<sub>i</sub> ← φ<sub>i</sub> − τ(ĥφ<sub>i</sub> − Σ<sub>j</sub>ε<sub>ij</sub>φ<sub>j</sub>) + re-orthonormalisation, 1D model N = 4. Then rotate with U.</small></div>`,
    viz(api) {
      const c = mkCanvas(api);
      const m = KSModel(4, 2.5, { L: 10, M: 201 }), M = m.M, h = m.h, x = m.x;
      const ref = m.solve(null, { tol: 1e-10 });
      const E0 = ref.comp.Eel;
      let phi, th = 0, thAnim = null, playing = true, steps = 0, hist = [], last = null, seed = 3;
      const tau = 0.009;
      function orthonorm(P) {
        for (let a = 0; a < P.length; a++) {
          for (let b = 0; b < a; b++) { let s = 0; for (let i = 0; i < M; i++) s += P[a][i] * P[b][i]; s *= h; for (let i = 0; i < M; i++) P[a][i] -= s * P[b][i]; }
          let nn = 0; for (let i = 0; i < M; i++) nn += P[a][i] ** 2; nn = Math.sqrt(nn * h); for (let i = 0; i < M; i++) P[a][i] /= nn;
        }
      }
      function randomStart() {
        const r = num.rng(seed++);
        phi = [0, 1].map(() => { const c0 = (r() * 2 - 1) * 4, s = 0.6 + r() * 1.4, c1 = (r() * 2 - 1) * 4, a1 = r() * 2 - 1; const p = new Float64Array(M); for (let i = 0; i < M; i++) p[i] = Math.exp(-((x[i] - c0) ** 2) / (2 * s * s)) + a1 * Math.exp(-((x[i] - c1) ** 2) / 2); return p; });
        orthonorm(phi); th = 0; thAnim = null; steps = 0; hist = []; playing = true; if (thS) sliderVisual(thS, 0, '0°'); evalState();
      }
      const density = (P) => { const n = new Float64Array(M); P.forEach((p) => { for (let i = 0; i < M; i++) n[i] += 2 * p[i] * p[i]; }); return n; };
      function applyH(p, v) { const o = new Float64Array(M), t = 1 / (2 * h * h); for (let i = 0; i < M; i++) o[i] = (2 * t + v[i]) * p[i] - t * ((i > 0 ? p[i - 1] : 0) + (i < M - 1 ? p[i + 1] : 0)); return o; }
      function evalState(P) {
        P = P || phi;
        const n = density(P), vH = m.hartree(n), vx = m.vxOf(n), veff = new Float64Array(M);
        for (let i = 0; i < M; i++) veff[i] = m.vext[i] + vH[i] + vx[i];
        const HP = P.map((p) => applyH(p, veff));
        const eps = [[0, 0], [0, 0]];
        for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) { let s = 0; for (let i = 0; i < M; i++) s += P[b][i] * HP[a][i]; eps[a][b] = s * h; }
        let Ts = 0; P.forEach((p) => { let s = p[0] ** 2 + p[M - 1] ** 2; for (let i = 0; i < M - 1; i++) s += (p[i + 1] - p[i]) ** 2; Ts += (2 * 0.5 * s) / h; });
        const E = Ts + m.integ(m.vext, n) + 0.5 * m.integ(vH, n) + 0.75 * m.integ(vx, n);
        let g2 = 0; const G = P.map((p, a) => { const g = new Float64Array(M); for (let i = 0; i < M; i++) { g[i] = HP[a][i] - eps[a][0] * P[0][i] - eps[a][1] * P[1][i]; g2 += g[i] * g[i]; } return g; });
        last = { n, veff, eps, E, gn: Math.sqrt(g2 * h), G };
        return last;
      }
      function sdStep() { const s = evalState(); for (let a = 0; a < 2; a++) for (let i = 0; i < M; i++) phi[a][i] -= tau * s.G[a][i]; orthonorm(phi); steps++; }
      const rot = (P, a) => { const cs = Math.cos(a), sn = Math.sin(a); return [Float64Array.from(P[0], (v, i) => cs * v + sn * P[1][i]), Float64Array.from(P[1], (v, i) => -sn * P[0][i] + cs * v)]; };
      const playB = api.button('Pause', () => { if (th !== 0) { phi = rot(phi, th); th = 0; sliderVisual(thS, 0, '0°'); } playing = !playing; playB.textContent = playing ? 'Pause' : 'Minimise'; }, { primary: true });
      api.button('New random start', () => { randomStart(); playB.textContent = 'Pause'; });
      api.button('Diagonalise ε<sub>ij</sub> (apply U)', () => {
        playing = false; playB.textContent = 'Minimise';
        const e = evalState(rot(phi, 0)).eps; // ε in the un-rotated basis
        let target = 0.5 * Math.atan2(2 * e[0][1], e[0][0] - e[1][1]) + Math.PI / 2; // lower eigenvalue in φ1'
        while (target > Math.PI / 2) target -= Math.PI; while (target < -Math.PI / 2) target += Math.PI;
        thAnim = { from: th, to: target, t: 0 };
      });
      const thS = api.slider({ label: 'θ (rotation U)', min: -90, max: 90, step: 1, value: 0, fmt: (v) => v.toFixed(0) + '°', onInput: (v) => { if (playing) { playing = false; playB.textContent = 'Minimise'; } th = (v * Math.PI) / 180; thAnim = null; } });
      randomStart();
      api.raf((t, dt) => {
        const { ctx, w, h: H } = c; ctx.clearRect(0, 0, w, H);
        if (playing) {
          const nst = api.reduceMotion ? 8 : steps < 300 ? 4 : 30;
          for (let s = 0; s < nst; s++) { sdStep(); }
          const st = evalState(); hist.push([steps, Math.max(1e-12, st.E - E0), Math.max(1e-12, st.gn)]);
          if (hist.length > 600) hist.shift();
          if (st.gn < 2e-6) { playing = false; playB.textContent = 'Minimise'; }
        }
        if (thAnim) { thAnim.t = Math.min(1, thAnim.t + dt / 1.4); const u = thAnim.t < 0.5 ? 2 * thAnim.t * thAnim.t : 1 - Math.pow(-2 * thAnim.t + 2, 2) / 2; th = thAnim.from + (thAnim.to - thAnim.from) * u; sliderVisual(thS, (th * 180) / Math.PI, ((th * 180) / Math.PI).toFixed(0) + '°'); if (thAnim.t >= 1) thAnim = null; }
        const P = th ? rot(phi, th) : phi, st = evalState(P);
        const n0 = density(phi); let dn = 0; for (let i = 0; i < M; i++) dn += Math.abs(st.n[i] - n0[i]); dn *= h;
        // top: orbitals + density
        const top = { x: 60, y: 40, w: w - 90, h: H * 0.4 };
        let amax = 0.1; P.forEach((p) => { for (let i = 0; i < M; i++) amax = Math.max(amax, Math.abs(p[i])); });
        const nmax = Math.max(...st.n);
        const ax = draw.axes(ctx, top, { xmin: -8, xmax: 8, ymin: -amax * 1.15, ymax: Math.max(amax, nmax) * 1.15, yticks: 4, xlabel: 'x (bohr)' });
        clipPath(ctx, x, st.n, ax, { color: rgba(C.fg, 0.7), width: 1.5, fill: rgba(C.fg, 0.08), base: 0 });
        const conv = !playing && st.gn < 1e-4;
        if (conv) {
          const sol = num.schrodinger1D(x, st.veff, 2);
          sol.psi.forEach((p, a) => { let s = 0; for (let i = 0; i < M; i++) s += p[i] * P[a][i]; const sg = s < 0 ? -1 : 1; clipPath(ctx, x, Array.from(p, (v) => sg * v), ax, { color: rgba(C.fg, 0.75), width: 1.5, dash: [3, 5] }); });
        }
        clipPath(ctx, x, P[0], ax, { color: C.pos, width: 2.8 });
        clipPath(ctx, x, P[1], ax, { color: C.neg, width: 2.8 });
        ionMarks(ctx, ax, [m.XA, m.XB]);
        draw.text(ctx, 'φ₁', top.x + 10, top.y - 12, { size: 15, color: C.pos, weight: 500 });
        draw.text(ctx, 'φ₂', top.x + 46, top.y - 12, { size: 15, color: C.neg, weight: 500 });
        draw.text(ctx, 'n = 2(|φ₁|²+|φ₂|²)', top.x + 82, top.y - 12, { size: 14, color: C.fg2 });
        if (conv) draw.text(ctx, '- - eigenvectors of ĥ_KS', top.x + top.w, top.y - 12, { size: 13, color: C.fg2, align: 'right' });
        // bottom-left: convergence
        const by = top.y + top.h + 66, bh = H - by - 52, bw = w * 0.56 - 70;
        const smax = Math.max(400, hist.length ? hist[hist.length - 1][0] : 0);
        const ax2 = draw.axes(ctx, { x: 70, y: by, w: bw, h: bh }, { xmin: 0, xmax: smax, ymin: 1e-10, ymax: 100, logY: true, yticks: [1e2, 1e-2, 1e-6, 1e-10], xticks: 4, xlabel: 'steepest-descent step', ylabel: 'E − E₀ (Ha)   ‖ĥφ − Σεφ‖' });
        if (hist.length > 1) {
          clipPath(ctx, hist.map((p) => p[0]), hist.map((p) => p[1]), ax2, { color: C.pos, width: 2.4 });
          clipPath(ctx, hist.map((p) => p[0]), hist.map((p) => p[2]), ax2, { color: C.violet, width: 2, dash: [6, 4] });
        }
        // bottom-right: Lagrange matrix
        const mx = 70 + bw + 50, mw = w - mx - 24, cell = Math.min((mw - 10) / 2, (bh - 30) / 2);
        draw.text(ctx, 'ε_ij = ⟨φ_j|ĥ_KS|φ_i⟩', mx, by - 12, { size: 14, color: C.fg2 });
        for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) {
          const v = st.eps[a][b], off = a !== b, cx = mx + b * cell, cy = by + 6 + a * cell;
          const bad = off && Math.abs(v) > 1e-3, good = off && Math.abs(v) <= 1e-3;
          ctx.save(); ctx.fillStyle = off ? rgba(bad ? C.hot : C.ok, bad ? Math.min(0.5, 0.1 + Math.abs(v) * 2) : 0.12) : rgba(a ? C.neg : C.pos, 0.18);
          ctx.strokeStyle = off ? (bad ? C.hot : C.ok) : a ? C.neg : C.pos; if (bad) { ctx.shadowColor = C.hot; ctx.shadowBlur = 14; }
          roundRect(ctx, cx + 3, cy + 3, cell - 6, cell - 6, 8); ctx.fill(); ctx.shadowBlur = 0; ctx.stroke(); ctx.restore();
          draw.text(ctx, v.toFixed(4), cx + cell / 2, cy + cell / 2 + 12, { size: 16, color: C.fg, align: 'center' });
          draw.text(ctx, `ε${a + 1}${b + 1}`, cx + 12, cy + 24, { size: 13, color: C.fg2 });
        }
        api.out(`<span><span class="tag">step</span> <b>${steps}</b></span><span><span class="tag">E</span> <b>${st.E.toFixed(6)}</b> Ha</span><span><span class="tag">E₀ (SCF)</span> <b>${E0.toFixed(6)}</b></span><span><span class="tag">‖gradient‖</span> <b>${st.gn.toExponential(1)}</b></span><span><span class="tag">θ</span> <b>${((th * 180) / Math.PI).toFixed(0)}°</b></span><span><span class="tag">∫|n(θ)−n(0)|</span> <b>${dn.toExponential(0)}</b></span>`);
      });
    },
  });

  /* ---------------------------------------------------------------- 4. KS equation: the effective potential */
  slides.push({
    title: 'Kohn–Sham equation',
    html: String.raw`
      <div class="eq">\[\Big[-\tfrac12\nabla^2+v_{\text{eff}}(\vr)\Big]\varphi_i(\vr)=\varepsilon_i\,\varphi_i(\vr)\]</div>
      <div class="eq">\[v_{\text{eff}}=v_{\text{ext}}+\underbrace{\int\!\frac{n(\vr')}{|\vr-\vr'|}\dd\vr'}_{v_H}+\underbrace{\frac{\delta E\xc}{\delta n}}_{v\xc}\]</div>
      <ul>
        <li>A single-particle, Schrödinger-like equation for the KS orbitals</li>
        <li>Each non-interacting electron moves in \(v_{\text{eff}}\); together they give the ground-state density of the interacting system</li>
      </ul>
      <small>Toy 1D model: soft-Coulomb 1/√((x−x′)²+1), LDA-type exchange v<sub>xc</sub> ≈ v<sub>x</sub> = −(3n/π)<sup>1/3</sup>. Orbitals drawn at their eigenvalues. Picture idea: Mattsson et al., MSMSE 13, R1 (2005).</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let N = 6, d = 2.4, res = null, mouse = null;
      const show = { ext: true, H: true, xc: true, eff: true };
      const disp = {};
      function compute() { res = ksSolved(N, d); }
      api.seg({ label: 'N', options: [2, 4, 6, 8], value: N, onChange: (v) => { N = v; compute(); } });
      api.slider({ label: 'd (bond)', min: 0.6, max: 7, step: 0.1, value: d, fmt: (v) => v.toFixed(1) + ' bohr', onInput: (v) => { d = v; compute(); } });
      toggleBtn(api, 'v<sub>ext</sub>', true, (o) => (show.ext = o));
      toggleBtn(api, 'v<sub>H</sub>', true, (o) => (show.H = o));
      toggleBtn(api, 'v<sub>xc</sub>', true, (o) => (show.xc = o));
      toggleBtn(api, 'v<sub>eff</sub>', true, (o) => (show.eff = o));
      compute();
      c.cv.addEventListener('pointermove', (e) => (mouse = c.pointer(e)));
      c.cv.addEventListener('pointerleave', () => (mouse = null));
      let yr = null;
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const m = res.m, r = res.r, x = m.x, M = m.M, k = Math.min(1, dt * 6);
        const tg = { ext: m.vext, H: r.vH, xc: r.vx, eff: r.veff };
        Object.keys(tg).forEach((key) => (disp[key] = lerpArr(disp[key], tg[key], k)));
        disp.eps = lerpArr(disp.eps && disp.eps.length === r.eps.length ? disp.eps : null, r.eps, k);
        let lo = 0, hi = 0.5;
        for (let i = 0; i < M; i++) { lo = Math.min(lo, r.veff[i], m.vext[i]); hi = Math.max(hi, r.vH[i]); }
        const tr = [lo - 0.4, hi + 0.5]; yr = yr ? [yr[0] + (tr[0] - yr[0]) * k, yr[1] + (tr[1] - yr[1]) * k] : tr;
        const xr = 9, box = { x: 66, y: 60, w: w - 100, h: h - 110 };
        const ax = draw.axes(ctx, box, { xmin: -xr, xmax: xr, ymin: yr[0], ymax: yr[1], yticks: 7, xlabel: 'x (bohr)', ylabel: 'potential / energy (Ha)' });
        const zy = ax.sy(0); ctx.strokeStyle = rgba(C.fg2, 0.35); ctx.beginPath(); ctx.moveTo(box.x, zy); ctx.lineTo(box.x + box.w, zy); ctx.stroke();
        // density in the background
        let nmax = 0; for (let i = 0; i < M; i++) nmax = Math.max(nmax, r.nout[i]);
        const nscale = (0.35 * (yr[1] - yr[0])) / nmax;
        clipPath(ctx, x, Array.from(r.nout, (v) => yr[0] + v * nscale), ax, { color: rgba(C.fg, 0.25), width: 1, fill: rgba(C.fg, 0.05), base: yr[0] });
        if (show.ext) clipPath(ctx, x, disp.ext, ax, { color: C.neg, width: 2.2 });
        if (show.H) clipPath(ctx, x, disp.H, ax, { color: C.violet, width: 2.2 });
        if (show.xc) clipPath(ctx, x, disp.xc, ax, { color: DFT.col.blue, width: 2.2 });
        if (show.eff) { ctx.save(); ctx.shadowColor = C.pos; ctx.shadowBlur = 12; clipPath(ctx, x, disp.eff, ax, { color: C.pos, width: 3.4 }); ctx.restore(); }
        // orbitals at their eigenvalues
        let gmin = 1e9; for (let i = 1; i < r.eps.length; i++) gmin = Math.min(gmin, r.eps[i] - r.eps[i - 1]);
        const amp = Math.max(0.035 * (yr[1] - yr[0]), Math.min(0.08 * (yr[1] - yr[0]), 0.7 * gmin));
        r.psi.forEach((p, i) => {
          const e = disp.eps[i] != null ? disp.eps[i] : r.eps[i];
          let i0 = 0, i1 = M - 1; while (i0 < M - 1 && r.veff[i0] > e) i0++; while (i1 > 0 && r.veff[i1] > e) i1--;
          const ye = ax.sy(e);
          ctx.save(); ctx.strokeStyle = rgba(C.fg, 0.55); ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(Math.max(-xr, x[i0] - 1.5)), ye); ctx.lineTo(ax.sx(Math.min(xr, x[i1] + 1.5)), ye); ctx.stroke(); ctx.restore();
          let pm = 0; for (let j = 0; j < M; j++) pm = Math.max(pm, Math.abs(p[j]));
          const ys = Array.from(p, (v) => e + (v / pm) * amp), col = i % 2 ? C.neg : C.pos;
          clipPath(ctx, x, ys, ax, { color: rgba(col, 0.95), width: 2, fill: rgba(col, 0.12), base: e });
          draw.text(ctx, `ε${i + 1} = ${e.toFixed(3)}`, box.x + box.w - 4, ye - 6, { size: 13, color: C.fg, align: 'right' });
        });
        ionMarks(ctx, ax, [m.XA, m.XB], '+' + m.Z);
        // legend
        const lg = [['v_ext', C.neg, show.ext], ['v_H', C.violet, show.H], ['v_xc', DFT.col.blue, show.xc], ['v_eff', C.pos, show.eff], ['n(x)', rgba(C.fg, 0.5), true]];
        let lx = box.x + 8; lg.forEach(([s, col, on]) => { ctx.globalAlpha = on ? 1 : 0.3; ctx.fillStyle = col; ctx.fillRect(lx, 17, 18, 3); draw.text(ctx, s, lx + 24, 23, { size: 14, color: C.fg2 }); lx += 30 + s.length * 9 + 14; ctx.globalAlpha = 1; });
        // hover probe
        let probe = '';
        if (mouse && mouse.x > box.x && mouse.x < box.x + box.w) {
          const xv = ax.ix(mouse.x), i = Math.max(0, Math.min(M - 1, Math.round((xv - x[0]) / m.h)));
          ctx.save(); ctx.strokeStyle = rgba(C.fg, 0.4); ctx.beginPath(); ctx.moveTo(mouse.x, box.y); ctx.lineTo(mouse.x, box.y + box.h); ctx.stroke(); ctx.restore();
          probe = `<span><span class="tag">x</span> <b>${x[i].toFixed(2)}</b></span><span><span class="tag">v<sub>ext</sub></span> <b>${m.vext[i].toFixed(3)}</b></span><span><span class="tag">v<sub>H</sub></span> <b>${r.vH[i].toFixed(3)}</b></span><span><span class="tag">v<sub>xc</sub></span> <b>${r.vx[i].toFixed(3)}</b></span><span><span class="tag">= v<sub>eff</sub></span> <b>${r.veff[i].toFixed(3)}</b> Ha</span>`;
        }
        api.out(probe || `<span><span class="tag">N</span> <b>${N}</b> electrons in <b>${N / 2}</b> doubly occupied orbitals</span><span><span class="tag">ε<sub>HOMO</sub></span> <b>${r.eps[r.eps.length - 1].toFixed(4)}</b> Ha</span><span class="tag">hover the plot to read v(x)</span>`);
      });
    },
  });

  /* ---------------------------------------------------------------- 5. SCF: the chicken-and-egg problem */
  slides.push({
    title: 'Self-consistency: a loop',
    html: String.raw`
      <div class="eq">\[n(\vr)=\sum_{i}^{\text{occ}}f_i\,|\varphi_i(\vr)|^2\]</div>
      <ul>
        <li>To get the orbitals \(\varphi_i\) we need \(v_{\text{eff}}\)…</li>
        <li>…but \(v_{\text{eff}}=v_{\text{ext}}+v_H[n]+v\xc[n]\) needs \(n\)…</li>
        <li>…and \(n\) needs the orbitals.</li>
      </ul>
      <div class="callout">Guess \(n_{\text{in}}\), solve, get \(n_{\text{out}}\). Only when \(n_{\text{out}}=n_{\text{in}}\) is the solution <em>self-consistent</em>.</div>
      <small>Try to guess by hand: n<sub>in</sub> = Gaussians of width w on the ions. Even the best w leaves a mismatch, so we must iterate.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let N = 4, wv = 1.2, m, scan = [], cur = null, best = null;
      const d = 2.5, ws = num.linspace(0.3, 3.2, 59);
      function rebuild() { m = KSModel(N, d); scan = Array.from(ws, (wq) => m.iterate(m.guess('atoms', wq)).R); let b = 0; scan.forEach((v, i) => { if (v < scan[b]) b = i; }); best = { w: ws[b], R: scan[b] }; update(); }
      function update() { cur = m.iterate(m.guess('atoms', wv)); }
      api.seg({ label: 'N', options: [2, 4, 6, 8], value: N, onChange: (v) => { N = v; rebuild(); } });
      const wS = api.slider({ label: 'w (guess width)', min: 0.3, max: 3.2, step: 0.02, value: wv, fmt: (v) => v.toFixed(2) + ' bohr', onInput: (v) => { wv = v; update(); } });
      api.button('Jump to best w', () => wS.set(best.w));
      rebuild();
      api.raf((t) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const x = m.x, M = m.M, pw = w * 0.64;
        // top: n_in vs n_out
        let nmax = 0; for (let i = 0; i < M; i++) nmax = Math.max(nmax, cur.nin[i], cur.nout[i]);
        const ax = draw.axes(ctx, { x: 60, y: 44, w: pw - 70, h: h * 0.5 - 40 }, { xmin: -7, xmax: 7, ymin: 0, ymax: nmax * 1.12, yticks: 4, xlabel: 'x (bohr)', ylabel: 'density' });
        ctx.save(); ctx.beginPath();
        for (let i = 0; i < M; i++) { const px = ax.sx(x[i]), py = ax.sy(cur.nin[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
        for (let i = M - 1; i >= 0; i--) ctx.lineTo(ax.sx(x[i]), ax.sy(cur.nout[i]));
        ctx.closePath(); ctx.fillStyle = rgba(C.hot, 0.28); ctx.fill(); ctx.restore();
        clipPath(ctx, x, cur.nin, ax, { color: C.neg, width: 2.5, dash: [8, 5] });
        clipPath(ctx, x, cur.nout, ax, { color: C.pos, width: 3 });
        ionMarks(ctx, ax, [m.XA, m.XB]);
        draw.text(ctx, '- - n_in (guess)', ax.box.x + ax.box.w, 30, { size: 14, color: C.neg, align: 'right' });
        draw.text(ctx, '— n_out (from φ_i)', ax.box.x + ax.box.w - 170, 30, { size: 14, color: C.pos, align: 'right' });
        draw.text(ctx, 'mismatch', ax.box.x + 8, 62, { size: 13, color: C.hot });
        // bottom: R(w)
        const ax2 = draw.axes(ctx, { x: 60, y: h * 0.5 + 60, w: pw - 70, h: h * 0.5 - 116 }, { xmin: 0.3, xmax: 3.2, ymin: 1e-2, ymax: 10, logY: true, xlabel: 'guess width w (bohr)', ylabel: 'R = ∫|n_out − n_in| dx' });
        clipPath(ctx, ws, scan, ax2, { color: C.hot, width: 2.4 });
        draw.dot(ctx, ax2.sx(best.w), ax2.sy(best.R), 4, C.ok, 2.5);
        draw.text(ctx, `best: R = ${best.R.toFixed(3)} ≠ 0`, ax2.sx(best.w) + 8, ax2.sy(best.R) + 18, { size: 13, color: C.ok });
        draw.dot(ctx, ax2.sx(wv), ax2.sy(cur.R), 6, C.fg, 3);
        // right: the loop
        const cx = pw + (w - pw) / 2, cy = h * 0.42, bw = Math.min(104, (w - pw) * 0.44), R = Math.max(70, Math.min((w - pw) / 2 - bw / 2 - 8, h * 0.26)) ;
        const nodes = [['n(x)', C.pos, -Math.PI / 2], ['v_eff[n]', C.violet, Math.PI / 6], ['φ_i, ε_i', C.neg, (5 * Math.PI) / 6]];
        const ph = api.reduceMotion ? 0 : t * 0.9;
        ctx.save(); ctx.strokeStyle = rgba(C.fg2, 0.5); ctx.lineWidth = 2; ctx.setLineDash([10, 8]); ctx.lineDashOffset = -ph * 30;
        ctx.beginPath(); ctx.arc(cx, cy, R, 0, Math.PI * 2); ctx.stroke(); ctx.restore();
        for (let a = 0; a < 3; a++) { const an = -Math.PI / 2 + ((a + 0.5) * 2 * Math.PI) / 3; const px = cx + R * Math.cos(an), py = cy + R * Math.sin(an); const ta = an + Math.PI / 2; draw.arrow(ctx, px - 8 * Math.cos(ta), py - 8 * Math.sin(ta), px + 8 * Math.cos(ta), py + 8 * Math.sin(ta), { color: C.fg2, head: 12 }); }
        const tok = -Math.PI / 2 + ((ph % 3) / 3) * 2 * Math.PI; draw.dot(ctx, cx + R * Math.cos(tok), cy + R * Math.sin(tok), 5, C.fg, 3);
        nodes.forEach(([s, col, an]) => { const px = cx + R * Math.cos(an), py = cy + R * Math.sin(an); ctx.save(); ctx.fillStyle = C.ink2; ctx.strokeStyle = col; ctx.lineWidth = 2; ctx.shadowColor = col; ctx.shadowBlur = 14; roundRect(ctx, px - bw / 2, py - 20, bw, 40, 4); ctx.fill(); ctx.stroke(); ctx.restore(); draw.text(ctx, s, px, py + 5, { size: 15, color: C.fg, align: 'center' }); });
        if (R > 90) draw.text(ctx, 'which comes first?', cx, cy + 5, { size: 14, color: C.muted, align: 'center' });
        draw.text(ctx, 'R = 0  ⇔  self-consistent', cx, cy + R + 70, { size: 14, color: C.fg2, align: 'center' });
        api.out(`<span><span class="tag">w</span> <b>${wv.toFixed(2)}</b> bohr</span><span><span class="tag">R = ∫|n<sub>out</sub>−n<sub>in</sub>|dx</span> <b style="color:${cur.R < 0.05 ? C.ok : C.hot}">${cur.R.toFixed(4)}</b></span><span><span class="tag">best guess in this family</span> <b>${best.R.toFixed(4)}</b></span>`);
      });
    },
  });

  /* ---------------------------------------------------------------- 6. SCF procedure — live solver */
  slides.push({
    title: 'SCF procedure',
    layout: 'wide',
    html: String.raw`<div class="c08-small" style="display:flex;flex-direction:column;gap:12px">
      <p>Iterate until the density stops changing:</p>
      <div class="eq">\[n_{\text{in}}^{(k+1)}=(1-\alpha)\,n_{\text{in}}^{(k)}+\alpha\,n_{\text{out}}^{(k)}\]</div>
      <div class="eq">\[E=\sum_i f_i\varepsilon_i-E_H[n]-\!\int\! v\xc\,n\,\dd x+E\xc[n]\]</div>
      <ul>
        <li>Stop when \(R=\int|n_{\text{out}}-n_{\text{in}}|\,\dd x<10^{-4}\)</li>
        <li>Small \(\alpha\): safe but slow</li>
        <li>Large \(\alpha\): over-shoots, charge “sloshes” between the atoms</li>
      </ul>
      <small>A real 1D Kohn–Sham solver running in your browser: 301-point grid, soft-Coulomb ions (Z = N/2) and Hartree, LDA-type exchange (toy 1D model), f<sub>i</sub> = 2. E evaluated with n = n<sub>in</sub>.</small></div>`,
    viz(api) {
      const c = mkCanvas(api);
      const S = { N: 2, d: 3.0, alpha: 0.3, guess: 'asym', speed: 3 };
      let m, nin, ninOld, it, hist, stage, stageT, playing, stopAt, res, status, nmaxSeen, Fb, veffCur;
      const TOL = 1e-4, MAXIT = 100;
      function reset() {
        m = KSModel(S.N, S.d); nin = m.guess(S.guess); ninOld = null; it = 0; hist = []; stage = 'guess'; stageT = 0;
        res = null; status = 'run'; nmaxSeen = 0.2; Fb = null; stopAt = null; veffCur = null;
        for (let i = 0; i < m.M; i++) nmaxSeen = Math.max(nmaxSeen, nin[i]);
      }
      const order = { guess: 'veff', veff: 'solve', solve: 'nout', nout: 'check', mix: 'veff' };
      function enter(st) {
        stage = st; stageT = 0;
        if (st === 'veff') { const vH = m.hartree(nin), vx = m.vxOf(nin); veffCur = new Float64Array(m.M); for (let i = 0; i < m.M; i++) veffCur[i] = m.vext[i] + vH[i] + vx[i]; }
        if (st === 'solve') { res = m.iterate(nin); for (let i = 0; i < m.M; i++) nmaxSeen = Math.max(nmaxSeen, res.nout[i]); }
        if (st === 'check') { hist.push({ k: it, R: res.R, E: res.E }); }
        if (st === 'mix') { ninOld = Float64Array.from(nin); const nn = new Float64Array(m.M); for (let i = 0; i < m.M; i++) nn[i] = (1 - S.alpha) * nin[i] + S.alpha * res.nout[i]; res.ninNext = nn; }
        if (st === 'done') { status = 'done'; playing = false; Fb = m.forceB(res.nout); res.comp = m.components(res); updButtons(); }
      }
      function advance() {
        if (stage === 'check') {
          if (res.R < TOL) return enter('done');
          if (it + 1 >= MAXIT) { status = 'fail'; playing = false; updButtons(); return; }
          return enter('mix');
        }
        if (stage === 'mix') { nin = res.ninNext; ninOld = null; it++; if (stopAt != null && it >= stopAt) { playing = false; stopAt = null; updButtons(); } }
        if (order[stage]) enter(order[stage]);
      }
      reset(); playing = false;
      const playB = api.button('▶ Play', () => { if (status !== 'run') reset(); playing = !playing; stopAt = null; updButtons(); }, { primary: true });
      api.button('Step', () => { if (status !== 'run') return; stopAt = it + 1; playing = true; updButtons(); });
      api.button('Reset', () => { reset(); playing = false; updButtons(); });
      function updButtons() { playB.innerHTML = playing ? '❚❚ Pause' : status === 'run' ? '▶ Play' : '↺ Run again'; }
      api.seg({ label: 'N', options: [2, 4, 6, 8], value: S.N, onChange: (v) => { S.N = v; reset(); playing = false; updButtons(); } });
      api.slider({ label: 'd', min: 1, max: 6, step: 0.1, value: S.d, fmt: (v) => v.toFixed(1), onInput: (v) => { S.d = v; reset(); playing = false; updButtons(); } });
      api.slider({ label: 'α (mixing)', min: 0.05, max: 1, step: 0.05, value: S.alpha, fmt: (v) => v.toFixed(2), onInput: (v) => { S.alpha = v; } });
      api.seg({ label: 'guess', options: [{ value: 'atoms', label: 'atoms' }, { value: 'asym', label: 'atoms ±1%' }, { value: 'zero', label: 'n = 0' }], value: S.guess, onChange: (v) => { S.guess = v; reset(); playing = false; updButtons(); } });
      api.seg({ label: 'speed', options: [{ value: 1, label: '1×' }, { value: 3, label: '3×' }, { value: 12, label: '12×' }], value: S.speed, onChange: (v) => (S.speed = v) });

      const nodes = [
        { id: 'guess', w: 118, l: ['initial guess', 'n_in(x)'] },
        { id: 'veff', w: 150, l: ['build v_eff', 'v_ext+v_H+v_xc'] },
        { id: 'solve', w: 168, l: ['solve KS eq.', '[−½∂²+v_eff]φ=εφ'] },
        { id: 'nout', w: 140, l: ['new density', 'n_out=Σf|φ|²'] },
        { id: 'check', w: 124, l: ['R < 10⁻⁴ ?'], diamond: true },
        { id: 'done', w: 120, l: ['converged', 'E, forces'] },
      ];
      function drawFlow(ctx, w, t) {
        const sum = nodes.reduce((a, n) => a + n.w, 0), gap = Math.max(14, (w - 32 - sum) / 5), sc = Math.min(1, (w - 32 - 5 * 14) / sum);
        let xx = 16; const y = 18, bh = 62;
        nodes.forEach((n) => { n.ww = n.w * sc; n.x = xx; n.cx = xx + n.ww / 2; xx += n.ww + gap * (sc < 1 ? 14 / gap : 1); });
        const cy = y + bh / 2, loopY = y + bh + 40;
        // edges
        for (let i = 0; i < nodes.length - 1; i++) {
          const a = nodes[i], b = nodes[i + 1];
          draw.arrow(ctx, a.x + a.ww + 3, cy, b.x - 3, cy, { color: rgba(C.fg2, 0.7), head: 9, width: 1.6 });
        }
        draw.text(ctx, 'yes', (nodes[4].x + nodes[4].ww + nodes[5].x) / 2, cy - 8, { size: 13, color: C.ok, align: 'center' });
        // return loop through "mix"
        const ck = nodes[4], ve = nodes[1];
        ctx.save(); ctx.strokeStyle = rgba(stage === 'mix' ? C.pos : C.fg2, stage === 'mix' ? 0.95 : 0.6); ctx.lineWidth = 1.6;
        ctx.beginPath(); ctx.moveTo(ck.cx, y + bh + 2); ctx.lineTo(ck.cx, loopY); ctx.lineTo(ve.cx, loopY); ctx.stroke(); ctx.restore();
        draw.arrow(ctx, ve.cx, loopY, ve.cx, y + bh + 4, { color: rgba(stage === 'mix' ? C.pos : C.fg2, 0.8), head: 9, width: 1.6 });
        draw.text(ctx, 'no', ck.cx + 8, y + bh + 20, { size: 13, color: C.hot });
        const mx = (ck.cx + ve.cx) / 2, mw = Math.min(ck.cx - ve.cx - 30, 390);
        const actMix = stage === 'mix';
        ctx.save(); ctx.fillStyle = actMix ? rgba(C.pos, 0.18) : C.ink2; ctx.strokeStyle = actMix ? C.pos : C.line2; ctx.lineWidth = actMix ? 2 : 1;
        if (actMix) { ctx.shadowColor = C.pos; ctx.shadowBlur = 20; }
        roundRect(ctx, mx - mw / 2, loopY - 15, mw, 30, 15); ctx.fill(); ctx.stroke(); ctx.restore();
        draw.text(ctx, `mix: n_in ← (1−α)n_in + α n_out   α=${S.alpha.toFixed(2)}`, mx, loopY + 5, { size: 13, color: actMix ? C.fg : C.fg2, align: 'center' });
        // nodes
        nodes.forEach((n) => {
          const act = stage === n.id || (n.id === 'done' && status === 'done');
          const col = n.id === 'done' ? (status === 'done' ? C.ok : C.line2) : n.id === 'check' && status === 'fail' ? C.hot : act ? C.pos : C.line2;
          ctx.save();
          ctx.fillStyle = act ? rgba(n.id === 'done' ? C.ok : C.pos, 0.16) : C.ink2; ctx.strokeStyle = col; ctx.lineWidth = act ? 2.2 : 1.2;
          if (act) { ctx.shadowColor = col; ctx.shadowBlur = 18 + 6 * Math.sin(t * 6); }
          if (n.diamond) { ctx.beginPath(); ctx.moveTo(n.cx, y - 4); ctx.lineTo(n.x + n.ww, cy); ctx.lineTo(n.cx, y + bh + 4); ctx.lineTo(n.x, cy); ctx.closePath(); }
          else roundRect(ctx, n.x, y, n.ww, bh, 10);
          ctx.fill(); ctx.stroke(); ctx.restore();
          n.l.forEach((s, k) => draw.text(ctx, s, n.cx, n.l.length === 1 ? cy + 5 : cy - 6 + k * 20, { size: k ? 13 : 14, color: k ? C.fg2 : C.fg, align: 'center', weight: k ? 400 : 500 }));
        });
        return loopY + 22;
      }
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        if (playing) {
          const dur = (stage === 'mix' ? 0.5 : 0.32) / S.speed;
          stageT += dt / dur; if (stageT >= 1) advance();
        }
        const top = drawFlow(ctx, w, t) + 14;
        const x = m.x, M = m.M, lw = w * 0.58;
        // --- v_eff strip
        const vy = top + 6, vh = 70;
        const showV = !!veffCur;
        const veffArr = veffCur;
        const levels = res && stage !== 'veff' && status === 'run' ? res.eps : res && status !== 'run' ? res.eps : null;
        let vlo = -1, vhi = 0.3; if (veffArr) for (let i = 0; i < M; i++) { vlo = Math.min(vlo, veffArr[i]); vhi = Math.max(vhi, veffArr[i]); }
        const axv = draw.axes(ctx, { x: 56, y: vy, w: lw - 66, h: vh }, { xmin: -8, xmax: 8, ymin: vlo - 0.2, ymax: Math.max(0.2, vhi), xticks: [], yticks: 2, grid: false });
        draw.text(ctx, 'v_eff[n_in]', 66, vy + 52, { size: 13, color: C.violet });
        if (showV && veffArr) {
          clipPath(ctx, x, veffArr, axv, { color: C.violet, width: 2, alpha: stage === 'veff' ? 0.5 + 0.5 * stageT : 1 });
          if (levels) levels.forEach((e, i) => { const ye = axv.sy(e); ctx.save(); ctx.strokeStyle = rgba(i % 2 ? C.neg : C.pos, 0.9); ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(axv.sx(-5), ye); ctx.lineTo(axv.sx(5), ye); ctx.stroke(); ctx.restore(); });
        }
        // --- density plot
        const dy = vy + vh + 26, dh = h - dy - 52;
        const ax = draw.axes(ctx, { x: 56, y: dy, w: lw - 66, h: dh }, { xmin: -8, xmax: 8, ymin: 0, ymax: nmaxSeen * 1.1, yticks: 4, xlabel: 'x (bohr)', ylabel: 'n(x)' });
        let nshow = nin;
        if (stage === 'mix' && res.ninNext) { const u = Math.min(1, stageT); nshow = Float64Array.from(nin, (v, i) => v + (res.ninNext[i] - v) * u); }
        const outVisible = res && (stage === 'nout' || stage === 'check' || stage === 'mix' || stage === 'done' || status !== 'run');
        if (outVisible) {
          ctx.save(); ctx.beginPath();
          for (let i = 0; i < M; i++) { const px = ax.sx(x[i]), py = ax.sy(nshow[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
          for (let i = M - 1; i >= 0; i--) ctx.lineTo(ax.sx(x[i]), ax.sy(res.nout[i]));
          ctx.closePath(); ctx.fillStyle = rgba(status === 'done' ? C.ok : C.hot, 0.22); ctx.fill(); ctx.restore();
        }
        if (stage === 'mix' && ninOld) clipPath(ctx, x, ninOld, ax, { color: rgba(C.neg, 0.45), width: 1.5, dash: [3, 4] });
        clipPath(ctx, x, nshow, ax, { color: C.neg, width: 2.6, fill: rgba(C.neg, 0.1) });
        if (outVisible) clipPath(ctx, x, res.nout, ax, { color: C.pos, width: 2.6, alpha: stage === 'nout' ? Math.min(1, 0.3 + stageT) : 1 });
        ionMarks(ctx, ax, [m.XA, m.XB]);
        draw.text(ctx, '— n_in', ax.box.x + ax.box.w - 130, dy + 24, { size: 14, color: C.neg });
        draw.text(ctx, '— n_out', ax.box.x + ax.box.w - 12, dy + 24, { size: 14, color: C.pos, align: 'right' });
        // --- residual + energy
        const rx = lw + 62, rw = w - rx - 18, rh = (h - top - 22 - 56 - 52) / 2;
        const xmax = Math.max(20, Math.ceil((it + 2) / 10) * 10);
        const axr = draw.axes(ctx, { x: rx, y: top + 22, w: rw, h: rh }, { xmin: 0, xmax, ymin: 1e-6, ymax: 10, logY: true, xticks: 4, ylabel: 'R = ∫|n_out − n_in| dx' });
        ctx.save(); ctx.setLineDash([6, 4]); ctx.strokeStyle = rgba(C.ok, 0.8); const ty = axr.sy(TOL); ctx.beginPath(); ctx.moveTo(rx, ty); ctx.lineTo(rx + rw, ty); ctx.stroke(); ctx.restore();
        draw.text(ctx, 'tol 10⁻⁴', rx + rw - 4, ty - 5, { size: 13, color: C.ok, align: 'right' });
        if (hist.length) {
          clipPath(ctx, hist.map((p) => p.k), hist.map((p) => Math.max(1e-7, p.R)), axr, { color: C.hot, width: 2 });
          hist.forEach((p, i) => draw.dot(ctx, axr.sx(p.k), axr.sy(Math.max(1e-7, p.R)), i === hist.length - 1 ? 4.5 : 2.5, p.R < TOL ? C.ok : C.hot, i === hist.length - 1 ? 3 : 0));
        }
        const ey = top + 22 + rh + 56;
        let elo = 0, ehi = 0;
        if (hist.length) { const es = hist.map((p) => p.E); const last = es[es.length - 1]; const span = Math.max(1e-3, ...es.map((e) => Math.abs(e - last))); elo = last - Math.min(span, 2) * 1.1; ehi = last + Math.min(span, 2) * 1.1; } else { elo = -1; ehi = 1; }
        const axe = draw.axes(ctx, { x: rx, y: ey, w: rw, h: rh }, { xmin: 0, xmax, ymin: elo, ymax: ehi, xticks: 4, yticks: 3, xlabel: 'iteration k', ylabel: 'E (Ha)', fmtY: (v) => v.toFixed(3) });
        if (hist.length) {
          const ks = hist.map((p) => p.k), es = hist.map((p) => Math.max(elo, Math.min(ehi, p.E)));
          clipPath(ctx, ks, es, axe, { color: C.pos, width: 2 });
          hist.forEach((p, i) => draw.dot(ctx, axe.sx(p.k), axe.sy(es[i]), 2.5, C.pos));
        }
        // status banner
        if (status === 'done') draw.text(ctx, `✓ converged in ${it + 1} iterations`, ax.box.x + 10, dy + 26, { size: 15, color: C.ok, weight: 500 });
        if (status === 'fail') draw.text(ctx, `✗ not converged after ${MAXIT} iterations: reduce α`, ax.box.x + 10, dy + 26, { size: 15, color: C.hot, weight: 500 });
        const lastH = hist[hist.length - 1], prevH = hist[hist.length - 2];
        let o = `<span><span class="tag">iteration</span> <b>${it + (stage === 'guess' ? 0 : 1)}</b></span>`;
        if (lastH) o += `<span><span class="tag">R</span> <b style="color:${lastH.R < TOL ? C.ok : C.hot}">${lastH.R.toExponential(2)}</b></span><span><span class="tag">E</span> <b>${lastH.E.toFixed(6)}</b> Ha</span>`;
        if (prevH) o += `<span><span class="tag">ΔE</span> <b>${(lastH.E - prevH.E).toExponential(1)}</b></span>`;
        if (res) o += `<span><span class="tag">ε<sub>HOMO</sub></span> <b>${res.eps[res.eps.length - 1].toFixed(4)}</b></span>`;
        if (status === 'done') o += `<span><span class="tag">E<sub>tot</sub> = E + E<sub>nn</sub></span> <b>${(res.comp.Eel + m.Enn).toFixed(5)}</b></span><span><span class="tag">F<sub>B</sub> (Hellmann–Feynman)</span> <b>${Fb.toFixed(4)}</b> Ha/bohr</span>`;
        api.out(o);
      });
    },
  });

  /* ---------------------------------------------------------------- 7. Kohn–Sham orbitals */
  slides.push({
    title: 'Kohn–Sham orbitals',
    html: String.raw`
      <ul>
        <li>The Slater determinant of KS orbitals is <span class="hot">not</span> the true many-electron wavefunction</li>
        <li>The exact \(\Psi\) of the interacting system is simply not available in DFT</li>
        <li>The only link to the real world: the sum of their squares is the exact density</li>
        <li>Likewise the eigenvalues \(\varepsilon_i\) have no strict physical meaning</li>
      </ul>
      <div class="eq">\[\Phi_{\text{KS}}=\tfrac{1}{\sqrt{N!}}\det[\varphi_i(\vx_j)]\;\neq\;\Psi\]\[\sum_i f_i|\varphi_i(\vr)|^2=n(\vr)\]</div>
      <small>Exception: for the exact functional, ε<sub>HOMO</sub> = −I (ionisation energy). Inset: exact 1D two-electron |Ψ|² vs the KS product |φ(x₁)φ(x₂)|² (d = 2 bohr).</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let N = 8, d = 2.4, res = null, t0 = 0, inset = null;
      function compute() { res = ksSolved(N, d); t0 = performance.now(); }
      api.seg({ label: 'N', options: [2, 4, 6, 8], value: N, onChange: (v) => { N = v; compute(); } });
      api.slider({ label: 'd (bond)', min: 0.6, max: 7, step: 0.1, value: d, fmt: (v) => v.toFixed(1) + ' bohr', onInput: (v) => { d = v; res = ksSolved(N, d); } });
      api.button('Build n from orbitals', () => (t0 = performance.now()), { primary: true });
      compute();
      api.raf((t) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        if (!inset) { const { ex, ks } = exactCached(2.0, 1.0); const M = ex.M; let vmax = 0; for (let q = 0; q < M * M; q++) vmax = Math.max(vmax, ex.psi[q] ** 2); for (let i = 0; i < M; i++) vmax = Math.max(vmax, ks.phi[i] ** 4); inset = { M, x: ex.x, h: ex.h, a: heatImage(M, (i, j) => ex.psi[i * M + j] ** 2, vmax), b: heatImage(M, (i, j) => ks.phi[i] ** 2 * ks.phi[j] ** 2, vmax) }; }
        const m = res.m, r = res.r, x = m.x, M = m.M, k = r.psi.length;
        const el = (performance.now() - t0) / 1000, per = api.reduceMotion ? 0.01 : 0.7;
        const pw = w * 0.6;
        let nmax = 0; for (let i = 0; i < M; i++) nmax = Math.max(nmax, r.nout[i]);
        const ax = draw.axes(ctx, { x: 60, y: 50, w: pw - 80, h: h - 110 }, { xmin: -8, xmax: 8, ymin: 0, ymax: nmax * 1.15, yticks: 5, xlabel: 'x (bohr)', ylabel: 'density' });
        const cum = new Float64Array(M);
        for (let o = 0; o < k; o++) {
          const u = Math.max(0, Math.min(1, (el - o * per) / per)), e = u < 1 ? 1 - Math.pow(1 - u, 3) : 1;
          if (u <= 0) break;
          const base = Float64Array.from(cum), col = o % 2 ? C.neg : C.pos;
          for (let i = 0; i < M; i++) cum[i] += 2 * r.psi[o][i] ** 2 * e;
          ctx.save(); ctx.beginPath(); ctx.rect(ax.box.x, ax.box.y, ax.box.w, ax.box.h); ctx.clip(); ctx.beginPath();
          for (let i = 0; i < M; i++) { const px = ax.sx(x[i]), py = ax.sy(cum[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
          for (let i = M - 1; i >= 0; i--) ctx.lineTo(ax.sx(x[i]), ax.sy(base[i]));
          ctx.closePath(); ctx.fillStyle = rgba(col, 0.18 + 0.1 * (o % 2)); ctx.fill(); ctx.strokeStyle = rgba(col, 0.9); ctx.lineWidth = 1.5; ctx.stroke(); ctx.restore();
          let im = 0; for (let i = 0; i < M; i++) if (r.psi[o][i] ** 2 > r.psi[o][im] ** 2) im = i;
          if (e > 0.6) draw.text(ctx, `2|φ${o + 1}|²`, ax.sx(x[im]) + (o % 2 ? 26 : -26), ax.sy((cum[im] + base[im]) / 2) + 5, { size: 13, color: C.fg, align: 'center' });
        }
        const allIn = el > k * per;
        if (allIn) { ctx.save(); ctx.shadowColor = C.ok; ctx.shadowBlur = 12; clipPath(ctx, x, r.nout, ax, { color: C.ok, width: 2.4 }); ctx.restore(); draw.text(ctx, 'Σ f_i|φ_i|² = n(x)  ✓ physical', ax.box.x + 10, ax.box.y + 18, { size: 15, color: C.ok, weight: 500 }); }
        ionMarks(ctx, ax, [m.XA, m.XB]);
        // eigenvalue ladder
        const lx = pw - 6, ly = 60, lh = h * 0.42;
        const emin = Math.min(...r.eps) - 0.1, emax = 0;
        draw.text(ctx, 'ε_i (Ha)', lx, ly - 14, { size: 13, color: C.muted });
        r.eps.forEach((e, i) => { const yy = ly + ((e - emin) / (emax - emin)) * -lh + lh; ctx.strokeStyle = i % 2 ? C.neg : C.pos; ctx.lineWidth = 2.5; ctx.beginPath(); ctx.moveTo(lx, yy); ctx.lineTo(lx + 40, yy); ctx.stroke(); draw.text(ctx, e.toFixed(2), lx + 46, yy + 5, { size: 13, color: C.fg2 }); });
        draw.text(ctx, '“no strict', lx, ly + lh + 22, { size: 13, color: C.muted });
        draw.text(ctx, ' meaning”', lx, ly + lh + 40, { size: 13, color: C.muted });
        // inset: Ψ vs Φ_KS
        const ix = pw + 120, iw = w - ix - 18, S = Math.min(iw, (h - 130) / 2 - 30), iy = 30;
        const sub = (img, yy, lbl, col) => {
          const xr = 6, i0 = Math.round((-xr - inset.x[0]) / inset.h), i1 = Math.round((xr - inset.x[0]) / inset.h);
          ctx.save(); ctx.drawImage(img, i0, inset.M - 1 - i1, i1 - i0 + 1, i1 - i0 + 1, ix, yy, S, S); ctx.strokeStyle = C.line2; ctx.strokeRect(ix + 0.5, yy + 0.5, S, S);
          ctx.setLineDash([4, 4]); ctx.strokeStyle = rgba(C.fg, 0.3); ctx.beginPath(); ctx.moveTo(ix, yy + S); ctx.lineTo(ix + S, yy); ctx.stroke(); ctx.restore();
          draw.text(ctx, lbl, ix + 6, yy + 18, { size: 14, color: col, weight: 500 });
        };
        sub(inset.a, iy, 'Ψ (exact)', C.pos);
        sub(inset.b, iy + S + 40, 'Φ_KS', C.neg);
        draw.text(ctx, '≠', ix + S / 2, iy + S + 30, { size: 26, color: C.hot, align: 'center', weight: 600 });
        // big crossed-out Ψ over the KS determinant
        ctx.save(); const cxx = ix + S / 2, cyy = iy + S + 40 + S / 2;
        ctx.globalAlpha = 0.85; draw.text(ctx, 'Ψ', cxx, cyy + 22, { size: 64, color: C.fg, align: 'center', font: 'display', weight: 600 });
        ctx.strokeStyle = C.hot; ctx.lineWidth = 5; ctx.lineCap = 'round'; ctx.beginPath(); ctx.moveTo(cxx - 34, cyy - 34); ctx.lineTo(cxx + 34, cyy + 34); ctx.moveTo(cxx + 34, cyy - 34); ctx.lineTo(cxx - 34, cyy + 34); ctx.stroke(); ctx.restore();
        draw.text(ctx, 'same n(x), no x₁=x₂ hole', ix + S / 2, iy + 2 * S + 64, { size: 13, color: C.muted, align: 'center' });
        api.out(`<span><span class="tag">N</span> <b>${N}</b></span><span><span class="tag">∫n dx</span> <b>${m.integ(r.nout).toFixed(4)}</b></span>` + Array.from(r.eps).map((e, i) => `<span><span class="tag">ε<sub>${i + 1}</sub></span> <b>${e.toFixed(3)}</b></span>`).join(''));
      });
    },
  });

  D.chapter({
    n: 8,
    title: 'Kohn–Sham Density Functional Theory',
    outline: ['Kohn–Sham approach', 'Kohn–Sham equation', 'Self-consistent field procedure', 'Kohn–Sham orbitals'],
    slides,
  });
  D._c08 = { KSModel, exact2e, ksInvert };
})();
