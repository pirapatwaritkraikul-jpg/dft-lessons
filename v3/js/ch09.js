/* Chapter 9 — Exchange–Correlation Functional
 * Numbers on these slides are computed live: PZ81 / PW92 LDA, PBE and B88 exchange, PBE correlation,
 * evaluated on model atomic densities built from screened hydrogenic orbitals; the HEG exchange hole;
 * a sum-rule-normalised model hole on a 2D toy density; erf from Abramowitz–Stegun 7.1.26. */
(function () {
  'use strict';
  const D = window.DFT, num = D.num, C = D.col, rgba = D.rgba, draw = D.draw;
  const PI = Math.PI;

  try {
    const st = document.createElement('style');
    st.textContent = `
      .c09-small .eq{font-size:19px;padding:10px 14px}
      .c09-small p,.c09-small li{font-size:20px}
      .c09-card{position:absolute;left:16px;top:16px;width:300px;background:color-mix(in srgb,var(--ink-2) 88%,transparent);border:1px solid var(--line-2);border-radius:12px;padding:14px 16px;font-family:var(--f-mono);color:var(--fg-2);font-size:16px;line-height:1.4;pointer-events:none;z-index:2}
      .c09-card h3{margin:0 0 4px;font-family:var(--f-display);font-size:26px;color:var(--fg);font-weight:600}
      .c09-card .lab{color:var(--muted);font-size:12px;letter-spacing:.08em;text-transform:uppercase;margin-top:8px}
      .c09-card .ing{color:var(--pos);font-size:16px}
      .c09-card .c09-cost{height:10px;border-radius:5px;background:var(--line);overflow:hidden;margin-top:4px}
      .c09-card .c09-cost i{display:block;height:100%;background:linear-gradient(90deg,var(--ok),var(--pos),var(--hot));transition:width .6s cubic-bezier(.2,.7,.2,1)}
      .c09-rungs li{cursor:default}
      .c09-rungs li.c09-on{color:var(--fg)}
    `;
    document.head.appendChild(st);
  } catch (e) {}

  /* ================================================================= XC numerics */
  const rsOf = (n) => Math.cbrt(3 / (4 * PI * n));
  const epsX = (rs) => -0.458165293283143 / rs;               // −(3/4)(3/π)^{1/3} n^{1/3} = −0.4582/r_s
  const PZ = { g: -0.1423, b1: 1.0529, b2: 0.3334, A: 0.0311, B: -0.048, C: 0.002, D: -0.0116 };
  function epsC(rs) { if (rs >= 1) return PZ.g / (1 + PZ.b1 * Math.sqrt(rs) + PZ.b2 * rs); const l = Math.log(rs); return PZ.A * l + PZ.B + PZ.C * rs * l + PZ.D * rs; }
  function vC(rs) { // d(n ε_c)/dn for PZ81
    if (rs >= 1) { const s = Math.sqrt(rs), den = 1 + PZ.b1 * s + PZ.b2 * rs; return (PZ.g * (1 + (7 / 6) * PZ.b1 * s + (4 / 3) * PZ.b2 * rs)) / (den * den); }
    const l = Math.log(rs); return PZ.A * l + (PZ.B - PZ.A / 3) + (2 / 3) * PZ.C * rs * l + ((2 * PZ.D - PZ.C) / 3) * rs;
  }
  const epsXC = (n) => (n > 1e-14 ? epsX(rsOf(n)) + epsC(rsOf(n)) : 0);
  const vXC = (n) => (n > 1e-14 ? (4 / 3) * epsX(rsOf(n)) + vC(rsOf(n)) : 0);
  function epsC_PW92(rs) { const A = 0.031091, a1 = 0.2137, b1 = 7.5957, b2 = 3.5876, b3 = 1.6382, b4 = 0.49294, s = Math.sqrt(rs); return -2 * A * (1 + a1 * rs) * Math.log(1 + 1 / (2 * A * (b1 * s + b2 * rs + b3 * rs * s + b4 * rs * rs))); }
  const KAPPA = 0.804, MU = 0.21951, BPBE = 0.06672455060314922, GPBE = (1 - Math.log(2)) / (PI * PI);
  const sOf = (n, g) => g / (2 * Math.cbrt(3 * PI * PI) * Math.pow(n, 4 / 3));
  const FxPBE = (s) => 1 + KAPPA - KAPPA / (1 + (MU * s * s) / KAPPA);
  const B88B = 0.0042, CXS = 1.5 * Math.cbrt(3 / (4 * PI)), XS = Math.pow(2, 4 / 3) * Math.cbrt(3 * PI * PI);
  const FxB88 = (s) => { const x = XS * s; return 1 + (B88B * x * x) / (CXS * (1 + 6 * B88B * x * Math.asinh(x))); }; // x_σ = 2^{4/3}(3π²)^{1/3} s (unpolarised)
  function epsC_PBE(n, g) {
    const rs = rsOf(n), kF = Math.cbrt(3 * PI * PI * n), ks = Math.sqrt((4 * kF) / PI), t = g / (2 * ks * n), ec = epsC_PW92(rs);
    const A = BPBE / GPBE / (Math.exp(-ec / GPBE) - 1), t2 = t * t, At2 = A * t2;
    return ec + GPBE * Math.log(1 + ((BPBE / GPBE) * t2 * (1 + At2)) / (1 + At2 + At2 * At2));
  }
  /** erf: Abramowitz & Stegun 7.1.26, |error| < 1.5e-7 */
  function erf(x) { const s = x < 0 ? -1 : 1; x = Math.abs(x); const t = 1 / (1 + 0.3275911 * x); return s * (1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x)); }

  /** spherical model atoms from screened hydrogenic orbitals (Slater-rule exponents), radial midpoint grid */
  function atomModel(name, zeta) {
    const NR = 3000, RM = 15, dr = RM / NR, r = new Float64Array(NR);
    for (let i = 0; i < NR; i++) r[i] = (i + 0.5) * dr;
    const R1 = (Z) => [Float64Array.from(r, (x) => 2 * Math.pow(Z, 1.5) * Math.exp(-Z * x)), Float64Array.from(r, (x) => -2 * Math.pow(Z, 2.5) * Math.exp(-Z * x))];
    const R2s = (Z) => { const c = Math.pow(Z, 1.5) / (2 * Math.SQRT2); return [Float64Array.from(r, (x) => c * (2 - Z * x) * Math.exp((-Z * x) / 2)), Float64Array.from(r, (x) => c * (-Z - (Z / 2) * (2 - Z * x)) * Math.exp((-Z * x) / 2))]; };
    const R2p = (Z) => { const c = Math.pow(Z, 1.5) / (2 * Math.sqrt(6)); return [Float64Array.from(r, (x) => c * Z * x * Math.exp((-Z * x) / 2)), Float64Array.from(r, (x) => c * Z * (1 - (Z * x) / 2) * Math.exp((-Z * x) / 2))]; };
    const ov = (a, b) => { let s = 0; for (let i = 0; i < NR; i++) s += a[i] * b[i] * r[i] * r[i]; return s * dr; };
    const orth = (A, B) => { const c = ov(A[0], B[0]), nr = Math.sqrt(1 - c * c); return [Float64Array.from(B[0], (v, i) => (v - c * A[0][i]) / nr), Float64Array.from(B[1], (v, i) => (v - c * A[1][i]) / nr)]; };
    let orbs, label;
    if (name === 'He') { const z = zeta || 1.6875; orbs = [{ RR: R1(z), occ: 2, l: 0, lab: '1s' }]; label = `He 1s² (ζ = ${z.toFixed(3)})`; }
    else if (name === 'Be') { const a = R1(3.7); orbs = [{ RR: a, occ: 2, l: 0, lab: '1s' }, { RR: orth(a, R2s(1.95)), occ: 2, l: 0, lab: '2s' }]; label = 'Be 1s²2s²'; }
    else { const a = R1(9.7); orbs = [{ RR: a, occ: 2, l: 0, lab: '1s' }, { RR: orth(a, R2s(5.85)), occ: 2, l: 0, lab: '2s' }, { RR: R2p(5.85), occ: 6, l: 1, lab: '2p' }]; label = 'Ne 1s²2s²2p⁶'; }
    const n = new Float64Array(NR), dn = new Float64Array(NR), tau = new Float64Array(NR);
    orbs.forEach((o) => { const [R, dR] = o.RR; for (let i = 0; i < NR; i++) { n[i] += (o.occ * R[i] * R[i]) / (4 * PI); dn[i] += (o.occ * 2 * R[i] * dR[i]) / (4 * PI); tau[i] += (o.occ / (8 * PI)) * (dR[i] * dR[i] + (o.l * (o.l + 1) * R[i] * R[i]) / (r[i] * r[i])); } });
    const integ = (f) => { let s = 0; for (let i = 0; i < NR; i++) s += f(i) * 4 * PI * r[i] * r[i]; return s * dr; };
    return { name, label, r, dr, NR, n, dn, tau, orbs, integ };
  }
  function energies(at) {
    const { n, dn, integ } = at, g = (i) => Math.abs(dn[i]), ok = (i) => n[i] > 1e-12;
    return {
      ExLDA: integ((i) => (ok(i) ? n[i] * epsX(rsOf(n[i])) : 0)),
      EcLDA: integ((i) => (ok(i) ? n[i] * epsC(rsOf(n[i])) : 0)),
      ExPBE: integ((i) => (ok(i) ? n[i] * epsX(rsOf(n[i])) * FxPBE(sOf(n[i], g(i))) : 0)),
      ExB88: integ((i) => (ok(i) ? n[i] * epsX(rsOf(n[i])) * FxB88(sOf(n[i], g(i))) : 0)),
      EcPBE: integ((i) => (ok(i) ? n[i] * epsC_PBE(n[i], g(i)) : 0)),
    };
  }
  const atomCache = {};
  const atom = (name) => atomCache[name] || (atomCache[name] = atomModel(name));
  const HE = () => { const a = atom('He'); if (!a.E) a.E = energies(a); return a; };
  const HE_EXX = (-5 * 1.6875) / 8;   // exact (HF) exchange of the model He density: −J₁ₛ₁ₛ = −5ζ/8
  const HE_EC_REF = -0.042;           // ≈ exact He correlation energy (literature value)

  /* ================================================================= helpers */
  function mkCanvas(api, host) { const c = api.canvas(host); api.raf(() => { const p = c.cv.parentNode; if (p && p.clientWidth > 0 && (p.clientHeight !== c.h || p.clientWidth !== c.w)) c.fit(); }); return c; }
  function roundRect(ctx, x, y, w, h, r) { ctx.beginPath(); ctx.moveTo(x + r, y); ctx.arcTo(x + w, y, x + w, y + h, r); ctx.arcTo(x + w, y + h, x, y + h, r); ctx.arcTo(x, y + h, x, y, r); ctx.arcTo(x, y, x + w, y, r); ctx.closePath(); }
  const tag = (k, v, u) => `<span><span class="tag">${k}</span> <b>${v}</b>${u ? ' ' + u : ''}</span>`;
  function hline(ctx, ax, y, col, dash) { const p = ax.sy(y); ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = 1.2; if (dash) ctx.setLineDash(dash); ctx.beginPath(); ctx.moveTo(ax.box.x, p); ctx.lineTo(ax.box.x + ax.box.w, p); ctx.stroke(); ctx.restore(); }
  function vline(ctx, ax, x, col, dash) { const p = ax.sx(x); ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = 1.2; if (dash) ctx.setLineDash(dash); ctx.beginPath(); ctx.moveTo(p, ax.box.y); ctx.lineTo(p, ax.box.y + ax.box.h); ctx.stroke(); ctx.restore(); }
  function legend(ctx, items, x, y) { let lx = x; items.forEach(([s, col, dash]) => { ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = 3; if (dash) ctx.setLineDash(dash); ctx.beginPath(); ctx.moveTo(lx, y - 5); ctx.lineTo(lx + 20, y - 5); ctx.stroke(); ctx.restore(); draw.text(ctx, s, lx + 26, y, { size: 14, color: C.fg2 }); lx += 40 + s.length * 8.4; }); }
  function sub(arr, i0, i1) { return Array.prototype.slice.call(arr, i0, i1); }
  function glowTexture(THREE, col) {
    const cv = document.createElement('canvas'); cv.width = cv.height = 64; const g = cv.getContext('2d');
    const gr = g.createRadialGradient(32, 32, 0, 32, 32, 32); gr.addColorStop(0, DFT.col.glow ? 'rgba(255,255,255,1)' : DFT.rgba(col, 1)); gr.addColorStop(0.3, DFT.rgba(col, DFT.col.glow ? 0.9 : 0.8)); gr.addColorStop(1, DFT.rgba(col, 0));
    g.fillStyle = gr; g.fillRect(0, 0, 64, 64); return new THREE.CanvasTexture(cv);
  }
  function textSprite(THREE, text, o) {
    o = o || {}; const size = o.size || 44, cv = document.createElement('canvas'), g = cv.getContext('2d');
    g.font = draw.font(size, 'display', o.weight || 600);
    const w = Math.ceil(g.measureText(text).width) + 24; cv.width = w; cv.height = size + 24;
    g.font = draw.font(size, 'display', o.weight || 600); g.fillStyle = o.color || DFT.col.fg; g.textBaseline = 'middle'; g.fillText(text, 12, cv.height / 2);
    const tex = new THREE.CanvasTexture(cv); tex.minFilter = THREE.LinearFilter;
    const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, transparent: true, depthWrite: false }));
    const h = o.h || 0.32; sp.scale.set((h * w) / cv.height, h, 1); return sp;
  }

  const slides = [];

  /* ---------------------------------------------------------------- 1. XC potential */
  slides.push({
    title: 'Exchange–correlation potential',
    html: String.raw`
      <p>Solve the KS equation, build \(n=\sum_i f_i|\varphi_i|^2\), evaluate \(E[n]\). Each KS electron feels</p>
      <div class="eq">\[v_{\text{eff}}(\vr)=v_{\text{ext}}(\vr)+v_H(\vr)+v\xc(\vr)\]</div>
      <div class="eq">\[v\xc(\vr)=\frac{\delta E\xc[n]}{\delta n(\vr)}\quad\Leftrightarrow\quad\delta E\xc=\int v\xc(\vr)\,\delta n(\vr)\,\dd\vr\]</div>
      <ul><li>\(v\xc\) accounts for all quantum-mechanical many-body effects</li>
      <li>Drag a small extra charge \(\delta n\) into the atom: the change of \(E\xc\) is \(v\xc\) at that place</li></ul>
      <small>He model density n = 2ζ³/π e<sup>−2ζr</sup>, E<sub>xc</sub> = LDA (Slater exchange + PZ81 correlation), δn = q × normalised Gaussian shell.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let zeta = 1.6875, r0 = 1.0, q = 0.05, at, base, drag = false;
      const W = 0.12;
      function build() {
        at = atomModel('He', zeta);
        base = { E: at.integ((i) => at.n[i] * epsXC(at.n[i])), v: Float64Array.from(at.n, (x) => vXC(x)), e: Float64Array.from(at.n, (x) => epsXC(x)) };
      }
      function bump() { const g = Float64Array.from(at.r, (x) => Math.exp(-((x - r0) ** 2) / (2 * W * W))); const nr = at.integ((i) => g[i]); for (let i = 0; i < g.length; i++) g[i] *= q / nr; return g; }
      build();
      const r0S = api.slider({ label: 'r₀ (position of δn)', min: 0.15, max: 3.5, step: 0.01, value: r0, fmt: (v) => v.toFixed(2) + ' bohr', onInput: (v) => (r0 = v) });
      api.slider({ label: 'q = ∫δn', min: 0.005, max: 0.5, step: 0.005, value: q, fmt: (v) => v.toFixed(3) + ' e', onInput: (v) => (q = v) });
      api.slider({ label: 'ζ (He exponent)', min: 1.0, max: 2.5, step: 0.01, value: zeta, fmt: (v) => v.toFixed(2), onInput: (v) => { zeta = v; build(); } });
      let ax1 = null;
      c.cv.addEventListener('pointerdown', (e) => { drag = true; c.cv.setPointerCapture(e.pointerId); move(e); });
      c.cv.addEventListener('pointermove', (e) => drag && move(e));
      c.cv.addEventListener('pointerup', () => (drag = false));
      function move(e) { if (!ax1) return; const p = c.pointer(e); r0S.set(Math.max(0.15, Math.min(3.5, ax1.ix(p.x)))); }
      api.raf(() => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const r = at.r, M = 900; // show r up to 4.5 bohr (first 900 points)
        const g = bump(), nP = new Float64Array(at.NR); for (let i = 0; i < at.NR; i++) nP[i] = at.n[i] + g[i];
        const E1 = at.integ((i) => nP[i] * epsXC(nP[i])), dEx = E1 - base.E, lin = at.integ((i) => base.v[i] * g[i]);
        const i0 = Math.min(at.NR - 1, Math.round(r0 / at.dr - 0.5)), vAt = base.v[i0];
        const rr = sub(r, 0, M), rad = sub(at.n, 0, M).map((x, i) => 4 * PI * rr[i] * rr[i] * x), radB = sub(g, 0, M).map((x, i) => 4 * PI * rr[i] * rr[i] * x);
        const ymax = Math.max(...rad.map((v, i) => v + radB[i])) * 1.12;
        ax1 = draw.axes(ctx, { x: 70, y: 40, w: w - 100, h: h * 0.42 - 40 }, { xmin: 0, xmax: 4.5, ymin: 0, ymax, yticks: 4, ylabel: '4πr² n(r)   (electrons / bohr)' });
        draw.path(ctx, rr, rad, ax1, { color: C.pos, width: 2.6, fill: rgba(C.pos, 0.14) });
        ctx.save(); ctx.beginPath(); rr.forEach((x, i) => { const px = ax1.sx(x), py = ax1.sy(rad[i] + radB[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }); for (let i = rr.length - 1; i >= 0; i--) ctx.lineTo(ax1.sx(rr[i]), ax1.sy(rad[i])); ctx.closePath(); ctx.fillStyle = rgba(C.hot, 0.55); ctx.fill(); ctx.restore();
        draw.path(ctx, rr, rad.map((v, i) => v + radB[i]), ax1, { color: C.hot, width: 2 });
        draw.path(ctx, rr, rad, ax1, { color: C.pos, width: 2.6 });
        vline(ctx, ax1, r0, rgba(C.hot, 0.6), [4, 4]);
        draw.text(ctx, 'δn  (drag me)', ax1.sx(r0) + 8, ax1.box.y + 18, { size: 14, color: C.hot });
        const ax2 = draw.axes(ctx, { x: 70, y: h * 0.42 + 56, w: w - 100, h: h * 0.58 - 106 }, { xmin: 0, xmax: 4.5, ymin: -2.0, ymax: 0, yticks: 5, xlabel: 'r (bohr)', ylabel: 'potential / energy (Ha)' });
        draw.path(ctx, rr, sub(base.v, 0, M), ax2, { color: C.pos, width: 3 });
        draw.path(ctx, rr, sub(base.e, 0, M), ax2, { color: C.neg, width: 2.2, dash: [7, 5] });
        vline(ctx, ax2, r0, rgba(C.hot, 0.6), [4, 4]);
        draw.dot(ctx, ax2.sx(r0), ax2.sy(Math.max(-2, vAt)), 6, C.hot, 3);
        draw.text(ctx, `v_xc(r₀) = ${vAt.toFixed(3)} Ha`, ax2.sx(r0) + 12, ax2.sy(Math.max(-2, vAt)) + 22, { size: 14, color: C.fg });
        legend(ctx, [['v_xc = δE_xc/δn', C.pos], ['ε_xc (per particle)', C.neg, [7, 5]]], ax2.box.x + ax2.box.w - 430, ax2.box.y + ax2.box.h - 14);
        api.out(tag('ΔE<sub>xc</sub> = E<sub>xc</sub>[n+δn] − E<sub>xc</sub>[n]', (dEx * 1000).toFixed(3), 'mHa') + tag('∫v<sub>xc</sub>δn', (lin * 1000).toFixed(3), 'mHa') + tag('q·v<sub>xc</sub>(r₀)', (q * vAt * 1000).toFixed(3), 'mHa') + tag('E<sub>xc</sub>[n]', base.E.toFixed(4), 'Ha'));
      });
    },
  });

  /* ---------------------------------------------------------------- 2. XC energy density */
  slides.push({
    title: 'XC energy density',
    html: String.raw`
      <ul><li>The true form of \(E\xc[n]\) is simply not known</li><li>…but it can be approximated. Exchange and correlation functionals are usually written as</li></ul>
      <div class="eq">\[E\xc[n]=\int n(\vr)\,\varepsilon\xc\big(n(\vr)\big)\,\dd\vr\]</div>
      <p>\(\varepsilon\xc\): exchange–correlation energy <em>per particle</em>. Weighting it with \(n\) and summing over space gives \(E\xc\).</p>
      <small>Live: LDA ε<sub>xc</sub> = ε<sub>x</sub> + ε<sub>c</sub> (PZ81) on model atomic densities (Slater-screened hydrogenic orbitals). The sweep integrates outward: E<sub>xc</sub>(R) = ∫<sub>0</sub><sup>R</sup> 4πr² n ε<sub>xc</sub> dr.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let name = 'He', at = null, t0 = performance.now(), prof = null;
      function build() {
        at = atom(name); const { n, r, NR, dr } = at;
        const ex = Float64Array.from(n, (x) => (x > 1e-14 ? epsX(rsOf(x)) : 0)), ec = Float64Array.from(n, (x) => (x > 1e-14 ? epsC(rsOf(x)) : 0));
        const integ = new Float64Array(NR), cum = new Float64Array(NR); let s = 0;
        for (let i = 0; i < NR; i++) { integ[i] = 4 * PI * r[i] * r[i] * n[i] * (ex[i] + ec[i]); s += integ[i] * dr; cum[i] = s; }
        const rmax = name === 'Ne' ? 2.5 : name === 'Be' ? 6 : 4;
        prof = { ex, ec, integ, cum, rmax, M: Math.min(NR, Math.round(rmax / dr)), Ex: at.integ((i) => n[i] * ex[i]), Ec: at.integ((i) => n[i] * ec[i]) };
        t0 = performance.now();
      }
      api.seg({ label: 'atom', options: ['He', 'Be', 'Ne'], value: name, onChange: (v) => { name = v; build(); } });
      api.button('↻ Integrate again', () => (t0 = performance.now()), { primary: true });
      build();
      api.raf(() => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const { r } = at, P = prof, M = P.M, rr = sub(r, 0, M);
        const u = api.reduceMotion ? 1 : Math.min(1, (performance.now() - t0) / 4000), R = P.rmax * (1 - Math.pow(1 - u, 2));
        const iR = Math.min(M - 1, Math.round(R / at.dr));
        // top: ε_x, ε_c, ε_xc per particle
        const exs = sub(P.ex, 0, M), ecs = sub(P.ec, 0, M), exc = exs.map((v, i) => v + ecs[i]);
        const ymin = Math.max(-6, Math.min(...exc) * 1.05);
        const ax1 = draw.axes(ctx, { x: 74, y: 40, w: w - 100, h: h * 0.4 - 40 }, { xmin: 0, xmax: P.rmax, ymin, ymax: 0, yticks: 4, ylabel: 'ε (Ha per electron)' });
        draw.path(ctx, rr, exs.map((v) => Math.max(ymin, v)), ax1, { color: C.violet, width: 2, dash: [6, 4] });
        draw.path(ctx, rr, ecs, ax1, { color: DFT.col.blue, width: 2, dash: [2, 4] });
        draw.path(ctx, rr, exc.map((v) => Math.max(ymin, v)), ax1, { color: C.neg, width: 3 });
        legend(ctx, [['ε_xc', C.neg], ['ε_x', C.violet, [6, 4]], ['ε_c', DFT.col.blue, [2, 4]]], ax1.box.x + ax1.box.w - 300, ax1.box.y + ax1.box.h - 12);
        // bottom: integrand + cumulative
        const ing = sub(P.integ, 0, M), imin = Math.min(...ing) * 1.1;
        const ax2 = draw.axes(ctx, { x: 74, y: h * 0.4 + 62, w: w - 160, h: h * 0.6 - 112 }, { xmin: 0, xmax: P.rmax, ymin: imin, ymax: 0, yticks: 4, xlabel: 'r (bohr)', ylabel: '4πr² n ε_xc  (Ha/bohr)' });
        draw.path(ctx, rr, ing, ax2, { color: rgba(C.pos, 0.35), width: 1.5 });
        draw.path(ctx, rr.slice(0, iR + 1), ing.slice(0, iR + 1), ax2, { color: C.pos, width: 2.6, fill: rgba(C.pos, 0.3), base: 0 });
        // cumulative on right axis
        const Etot = P.cum[at.NR - 1], cy = (v) => ax2.box.y + (v / Etot) * ax2.box.h;
        ctx.save(); ctx.strokeStyle = C.ok; ctx.lineWidth = 2.4; ctx.beginPath();
        for (let i = 0; i <= iR; i++) { const px = ax2.sx(rr[i]), py = cy(P.cum[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
        ctx.stroke(); ctx.restore();
        [0, 0.5, 1].forEach((f) => draw.text(ctx, (f * Etot).toFixed(2), ax2.box.x + ax2.box.w + 8, cy(f * Etot) + 4, { size: 13, color: C.ok }));
        draw.text(ctx, 'E_xc(R)', ax2.box.x + ax2.box.w + 8, ax2.box.y - 18, { size: 13, color: C.ok });
        vline(ctx, ax2, R, rgba(C.fg, 0.5), [4, 4]); vline(ctx, ax1, R, rgba(C.fg, 0.3), [4, 4]);
        draw.dot(ctx, ax2.sx(R), cy(P.cum[iR]), 5, C.ok, 3);
        draw.text(ctx, `E_xc(${R.toFixed(2)}) = ${P.cum[iR].toFixed(3)} Ha`, Math.min(ax2.sx(R) + 10, ax2.box.x + ax2.box.w - 230), cy(P.cum[iR]) - 10, { size: 14, color: C.fg });
        api.out(tag('model', at.label) + tag('E<sub>x</sub><sup>LDA</sup>', P.Ex.toFixed(4), 'Ha') + tag('E<sub>c</sub><sup>LDA</sup>', P.Ec.toFixed(4), 'Ha') + tag('E<sub>xc</sub><sup>LDA</sup>', (P.Ex + P.Ec).toFixed(4), 'Ha') + tag('∫n', at.integ((i) => at.n[i]).toFixed(3)));
      });
    },
  });

  /* ---------------------------------------------------------------- 3. XC hole */
  slides.push({
    title: 'Exchange–correlation hole',
    html: String.raw`
      <div class="eq">\[\varepsilon\xc(\vr)=\frac12\int\frac{n\xc(\vr,\vr')}{|\vr-\vr'|}\,\dd\vr'\]</div>
      <ul><li>Hole \(n\xc(\vr,\vr')\): around an electron at \(\vr\), other electrons are unlikely to be found (Pauli + Coulomb)</li>
      <li>\(n\xc\) = coupling-constant averaged xc hole</li></ul>
      <div class="eq">\[\int n\xc(\vr,\vr')\,\dd\vr'=-1\]</div>
      <p>The “hole” sum rule: one constraint the exact \(E\xc\) must fulfil.</p>
      <small>Drag the electron. 2D toy density (N = 2). Model hole n<sub>xc</sub> = −n(r′)e<sup>−|r−r′|²/2σ²</sup>, σ(r) fixed by the sum rule; “fixed σ” breaks it.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      const NX = 120, NY = 60, X0 = -6, Y0 = -3, hh = 0.1, nG = new Float64Array(NX * NY);
      const xs = Float64Array.from({ length: NX }, (_, i) => X0 + (i + 0.5) * hh), ys = Float64Array.from({ length: NY }, (_, j) => Y0 + (j + 0.5) * hh);
      const a0 = 0.6; let tot = 0;
      for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) { const ra = Math.hypot(xs[i] + 1.3, ys[j]), rb = Math.hypot(xs[i] - 1.3, ys[j]); const v = (Math.exp(-ra / a0) + Math.exp(-rb / a0)) / (2 * PI * a0 * a0); nG[j * NX + i] = v; tot += v * hh * hh; }
      for (let k = 0; k < nG.length; k++) nG[k] *= 2 / tot; // ∫n = N = 2 on the grid
      let nmax = 0; for (let k = 0; k < nG.length; k++) nmax = Math.max(nmax, nG[k]);
      let ex = 0.6, ey = 0.4, mode = 'rule', auto = true, drag = false, hole = new Float64Array(NX * NY), info = {};
      function solveHole() {
        const d2 = new Float64Array(NX * NY);
        for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) d2[j * NX + i] = (xs[i] - ex) ** 2 + (ys[j] - ey) ** 2;
        const f = (s) => { let t = 0; const k = 1 / (2 * s * s); for (let q = 0; q < d2.length; q++) t += nG[q] * Math.exp(-d2[q] * k); return t * hh * hh; };
        let sig = 1;
        if (mode === 'rule') { let lo = 0.02, hi = 40; for (let it = 0; it < 40; it++) { const m = Math.sqrt(lo * hi); if (f(m) < 1) lo = m; else hi = m; } sig = Math.sqrt(lo * hi); }
        const k = 1 / (2 * sig * sig); let s = 0, e = 0;
        for (let q = 0; q < d2.length; q++) { const v = -nG[q] * Math.exp(-d2[q] * k); hole[q] = v; s += v; e += v / Math.max(Math.sqrt(d2[q]), 0.2836 * hh); }
        info = { sig, sum: s * hh * hh, eps: 0.5 * e * hh * hh };
      }
      api.seg({ label: 'hole model', options: [{ value: 'rule', label: 'σ from sum rule' }, { value: 'fixed', label: 'fixed σ = 1' }], value: mode, onChange: (v) => { mode = v; solveHole(); } });
      const autoB = api.button('Auto-move: on', () => { auto = !auto; autoB.textContent = 'Auto-move: ' + (auto ? 'on' : 'off'); });
      solveHole();
      const off = document.createElement('canvas'); off.width = NX; off.height = NY; const octx = off.getContext('2d'), img = octx.createImageData(NX, NY);
      let hm = { x: 40, y: 40, w: 500, h: 250 };
      const toW = (p) => ({ x: X0 + ((p.x - hm.x) / hm.w) * NX * hh, y: Y0 + (1 - (p.y - hm.y) / hm.h) * NY * hh });
      c.cv.addEventListener('pointerdown', (e) => { const p = c.pointer(e); if (p.x >= hm.x && p.x <= hm.x + hm.w && p.y >= hm.y && p.y <= hm.y + hm.h) { drag = true; auto = false; autoB.textContent = 'Auto-move: off'; c.cv.setPointerCapture(e.pointerId); const q = toW(p); ex = q.x; ey = q.y; solveHole(); } });
      c.cv.addEventListener('pointermove', (e) => { if (!drag) return; const q = toW(c.pointer(e)); ex = Math.max(-5.9, Math.min(5.9, q.x)); ey = Math.max(-2.9, Math.min(2.9, q.y)); solveHole(); });
      c.cv.addEventListener('pointerup', () => (drag = false));
      let tt = 0;
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        if (auto) { tt += dt * (api.reduceMotion ? 0.1 : 0.35); ex = 3.2 * Math.sin(tt); ey = 1.2 * Math.sin(2 * tt + 0.6); solveHole(); }
        hm = { x: 40, y: 36, w: Math.min(w - 250, 2 * (h * 0.45)), h: 0 }; hm.h = hm.w / 2;
        for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) {
          const q = j * NX + i, v = Math.max(0, nG[q] + hole[q]) / nmax, cc = D.cmap.density(Math.pow(v, 0.7)), p = ((NY - 1 - j) * NX + i) * 4;
          img.data[p] = cc[0]; img.data[p + 1] = cc[1]; img.data[p + 2] = cc[2]; img.data[p + 3] = 255;
        }
        octx.putImageData(img, 0, 0);
        ctx.save(); ctx.imageSmoothingEnabled = true; ctx.drawImage(off, hm.x, hm.y, hm.w, hm.h); ctx.strokeStyle = C.line2; ctx.strokeRect(hm.x + 0.5, hm.y + 0.5, hm.w, hm.h); ctx.restore();
        const px = hm.x + ((ex - X0) / (NX * hh)) * hm.w, py = hm.y + (1 - (ey - Y0) / (NY * hh)) * hm.h, sr = (info.sig / (NX * hh)) * hm.w;
        ctx.save(); ctx.setLineDash([5, 5]); ctx.strokeStyle = rgba(C.fg, 0.6); ctx.beginPath(); ctx.arc(px, py, Math.min(sr, 2000), 0, 7); ctx.stroke(); ctx.restore();
        draw.dot(ctx, px, py, 7, C.pos, 3.5);
        draw.text(ctx, 'n(r′) + n_xc(r, r′): what the other electrons see', hm.x, hm.y - 12, { size: 14, color: C.fg2 });
        draw.text(ctx, `σ = ${info.sig.toFixed(2)} bohr`, px + 12, py - 12, { size: 13, color: C.fg });
        // gauge
        const gx = hm.x + hm.w + 40, gy = hm.y + 10, gh = hm.h - 20, gw = 34, val = info.sum, ok = Math.abs(val + 1) < 2e-3;
        const gsy = (v) => gy + ((0.2 - v) / 1.8) * gh;
        ctx.save(); ctx.fillStyle = C.ink3; roundRect(ctx, gx, gy, gw, gh, 8); ctx.fill(); ctx.strokeStyle = C.line2; ctx.stroke();
        ctx.fillStyle = rgba(ok ? C.ok : C.hot, 0.75); ctx.shadowColor = ok ? C.ok : C.hot; ctx.shadowBlur = 14; ctx.fillRect(gx + 4, gsy(0), gw - 8, gsy(Math.max(-1.6, val)) - gsy(0)); ctx.restore();
        [0, -1].forEach((v) => { ctx.strokeStyle = C.fg2; ctx.beginPath(); ctx.moveTo(gx - 6, gsy(v)); ctx.lineTo(gx + gw + 6, gsy(v)); ctx.stroke(); draw.text(ctx, v.toFixed(0), gx - 10, gsy(v) + 5, { size: 13, color: C.fg2, align: 'right' }); });
        draw.text(ctx, '∫n_xc dr′', gx + gw / 2, gy + gh + 22, { size: 13, color: C.muted, align: 'center' });
        draw.text(ctx, val.toFixed(3), gx + gw + 12, gsy(Math.max(-1.6, val)) + 5, { size: 16, color: ok ? C.ok : C.hot, weight: 500 });
        // ridge plot of n + n_xc
        const ry = hm.y + hm.h + 50, rh = h - ry - 16, rw = w - 80, depth = Math.min(110, rh * 0.45), zs = (rh - depth - 10) / nmax, skew = 70;
        const rows = []; for (let j = NY - 1; j >= 0; j -= 2) rows.push(j);
        rows.forEach((j) => {
          const fr = j / (NY - 1), bx = 40 + skew * fr, by = ry + rh - 6 - depth * fr, sxw = rw - skew;
          ctx.beginPath(); ctx.moveTo(bx, by);
          for (let i = 0; i < NX; i++) { const v = Math.max(0, nG[j * NX + i] + hole[j * NX + i]); ctx.lineTo(bx + (i / (NX - 1)) * sxw, by - v * zs); }
          ctx.lineTo(bx + sxw, by); ctx.closePath(); ctx.fillStyle = C.ink2; ctx.fill();
          const near = Math.abs(ys[j] - ey) < 0.15;
          ctx.strokeStyle = near ? C.pos : rgba(C.neg, 0.35 + 0.5 * (1 - fr)); ctx.lineWidth = near ? 2 : 1.1; ctx.stroke();
        });
        const frE = (ey - Y0) / (NY * hh), ebx = 40 + skew * frE + ((ex - X0) / (NX * hh)) * (rw - skew), eby = ry + rh - 6 - depth * frE;
        ctx.save(); ctx.setLineDash([3, 4]); ctx.strokeStyle = rgba(C.pos, 0.7); ctx.beginPath(); ctx.moveTo(ebx, eby); ctx.lineTo(ebx, eby - rh * 0.55); ctx.stroke(); ctx.restore();
        draw.dot(ctx, ebx, eby - rh * 0.55, 6, C.pos, 3);
        draw.text(ctx, 'hole digs into n(r′) and follows the electron', 40, ry - 8, { size: 13, color: C.muted });
        api.out(tag('electron at', `(${ex.toFixed(2)}, ${ey.toFixed(2)})`) + tag('∫n<sub>xc</sub>dr′', `<span style="color:${ok ? C.ok : C.hot}">${val.toFixed(4)}</span>`) + tag('∫(n+n<sub>xc</sub>)dr′ = N−1', (2 + val).toFixed(4)) + tag('ε<sub>xc</sub>(r) (model, 2D)', info.eps.toFixed(3), 'Ha'));
      });
    },
  });

  /* ---------------------------------------------------------------- 4. LDA idea */
  slides.push({
    title: 'Local density approximation',
    html: String.raw`
      <p>At every point \(\vr\), use the xc energy density of the <em>homogeneous electron gas</em> (HEG) with the local density \(n(\vr)\):</p>
      <div class="eq">\[E\xc^{\text{LDA}}[n]=\int n(\vr)\,\varepsilon\xc^{\text{HEG}}\big(n(\vr)\big)\,\dd\vr\]</div>
      <ul><li>HEG: constant density (and potential): the only case where \(\varepsilon\xc\) is known (numerically) exactly</li>
      <li class="step">Split into exchange and correlation: \(\varepsilon\xc=\varepsilon_x+\varepsilon_c\)</li></ul>
      <small>Model: density varying along x only (a slab, energies per unit area). Each column is replaced by a box of HEG with its mean density; dots = uniform gas. LDA itself is the limit of infinitely thin columns.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      const XM = 9, NF = 1801, xf = num.linspace(-XM, XM, NF), dxf = xf[1] - xf[0];
      const nf = Float64Array.from(xf, (x) => 0.02 / (1 + Math.exp((Math.abs(x) - 5) / 0.6)) + 0.06 * Math.exp(-((x - 2.2) ** 2) / 0.6) + 0.06 * Math.exp(-((x + 2.2) ** 2) / 0.6));
      const nmax = Math.max(...nf), ef = Float64Array.from(nf, (n) => epsXC(n));
      let Eexact = 0; for (let i = 0; i < NF; i++) Eexact += nf[i] * ef[i] * dxf;
      let Mc = 12, cols = [], tBuild = performance.now(), dots = [];
      const rng = num.rng(5);
      function build() {
        cols = []; const dw = (2 * XM) / Mc;
        for (let k = 0; k < Mc; k++) { const a = -XM + k * dw, b = a + dw; let s = 0, m = 0; for (let i = 0; i < NF; i++) if (xf[i] >= a && xf[i] < b) { s += nf[i]; m++; } const n = m ? s / m : 0; cols.push({ a, b, n, e: epsXC(n) }); }
        dots = []; const K = 2600;
        cols.forEach((cl, k) => { const cnt = Math.min(120, Math.round(cl.n * (cl.b - cl.a) * K)); for (let q = 0; q < cnt; q++) dots.push({ k, u: rng(), v: rng(), du: (rng() - 0.5) * 0.4, dv: (rng() - 0.5) * 0.4 }); });
        tBuild = performance.now();
      }
      api.slider({ label: 'columns', min: 3, max: 72, step: 1, value: Mc, fmt: (v) => v.toFixed(0), onInput: (v) => { Mc = Math.round(v); build(); } });
      api.button('Chop again', () => build());
      build();
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const ax = draw.axes(ctx, { x: 74, y: 40, w: w - 104, h: h * 0.52 - 40 }, { xmin: -XM, xmax: XM, ymin: 0, ymax: nmax * 1.15, yticks: 4, ylabel: 'n(x)  (bohr⁻³)' });
        const el = (performance.now() - tBuild) / 1000;
        let Ecol = 0;
        cols.forEach((cl, k) => {
          const g = api.reduceMotion ? 1 : Math.max(0, Math.min(1, (el - k * (0.9 / Mc)) / 0.35)), e = 1 - Math.pow(1 - g, 3);
          Ecol += cl.n * cl.e * (cl.b - cl.a);
          const x0 = ax.sx(cl.a) + 1, x1 = ax.sx(cl.b) - 1, y0 = ax.sy(cl.n * e), yb = ax.sy(0);
          const cc = D.cmap.density(0.25 + 0.75 * (cl.n / nmax));
          ctx.fillStyle = `rgba(${cc[0]},${cc[1]},${cc[2]},0.28)`; ctx.fillRect(x0, y0, x1 - x0, yb - y0);
          ctx.strokeStyle = `rgba(${cc[0]},${cc[1]},${cc[2]},0.9)`; ctx.lineWidth = 1.2; ctx.strokeRect(x0 + 0.5, y0 + 0.5, x1 - x0 - 1, yb - y0);
          if (x1 - x0 > 62 && cl.n > 1e-4 && e > 0.9) draw.text(ctx, 'r_s=' + rsOf(cl.n).toFixed(1), (x0 + x1) / 2, y0 - 6, { size: 13, color: C.fg2, align: 'center' });
        });
        const sp = api.reduceMotion ? 0 : 1;
        dots.forEach((d) => {
          const cl = cols[d.k]; d.u += d.du * dt * sp; d.v += d.dv * dt * sp;
          if (d.u < 0 || d.u > 1) { d.du = -d.du; d.u = Math.max(0, Math.min(1, d.u)); } if (d.v < 0 || d.v > 1) { d.dv = -d.dv; d.v = Math.max(0, Math.min(1, d.v)); }
          const g = Math.max(0, Math.min(1, (el - d.k * (0.9 / Mc)) / 0.35));
          if (g < 1 && !api.reduceMotion) return;
          const x = ax.sx(cl.a + 0.06 + d.u * (cl.b - cl.a - 0.12)), y = ax.sy(d.v * cl.n * 0.95);
          ctx.fillStyle = rgba(C.fg, 0.75); ctx.fillRect(x - 1, y - 1, 2.2, 2.2);
        });
        draw.path(ctx, xf, nf, ax, { color: C.pos, width: 3 });
        // bottom: ε_xc local vs per column
        const ax2 = draw.axes(ctx, { x: 74, y: h * 0.52 + 64, w: w - 104, h: h * 0.48 - 114 }, { xmin: -XM, xmax: XM, ymin: -0.6, ymax: 0, yticks: 3, xlabel: 'x (bohr)', ylabel: 'ε_xc^HEG (Ha)' });
        draw.path(ctx, xf, ef, ax2, { color: C.neg, width: 2.6 });
        ctx.save(); ctx.strokeStyle = C.pos; ctx.lineWidth = 2; ctx.beginPath();
        cols.forEach((cl, k) => { const y = ax2.sy(Math.max(-0.6, cl.e)); if (k === 0) ctx.moveTo(ax2.sx(cl.a), y); else ctx.lineTo(ax2.sx(cl.a), y); ctx.lineTo(ax2.sx(cl.b), y); });
        ctx.stroke(); ctx.restore();
        legend(ctx, [['ε_xc(n(x)) local', C.neg], ['one HEG per column', C.pos]], ax2.box.x + 10, ax2.box.y + ax2.box.h - 10);
        const err = ((Ecol - Eexact) / Math.abs(Eexact)) * 100;
        api.out(tag('Σ<sub>cols</sub> n̄ ε<sub>xc</sub>(n̄) Δx', Ecol.toFixed(5), 'Ha/bohr²') + tag('∫ n ε<sub>xc</sub>(n) dx (LDA)', Eexact.toFixed(5)) + tag('difference', err.toFixed(2) + ' %'));
      });
    },
  });

  /* ---------------------------------------------------------------- 5. LDA ε_x, ε_c (r_s) */
  slides.push({
    title: 'LDA: exchange and correlation',
    layout: 'wide',
    html: String.raw`<div class="c09-small" style="display:flex;flex-direction:column;gap:12px">
      <div class="eq">\[\varepsilon_x=-\tfrac34\big(\tfrac3\pi\big)^{1/3}n^{1/3}=-\frac{0.4582}{r_s},\quad r_s=\Big(\frac{3}{4\pi n}\Big)^{1/3}\]</div>
      <div class="eq">\[\varepsilon_c\!=\!\begin{cases}A\ln r_s\!+\!B\!+\!Cr_s\ln r_s\!+\!Dr_s & r_s\lt 1\\[2pt] \dfrac{\gamma}{1+\beta_1\sqrt{r_s}+\beta_2r_s} & r_s\ge1\end{cases}\]</div>
      <ul><li>High density, \(r_s\to0\): weak correlation, \(\varepsilon_c\to A\ln r_s+B\)</li><li>Low density, \(r_s\to\infty\): strong correlation, \(\varepsilon_c\approx\gamma/(\beta_2 r_s)\)</li></ul>
      <small>Perdew–Zunger 1981, unpolarised (Ha): A = 0.0311, B = −0.048, C = 0.0020, D = −0.0116; γ = −0.1423, β₁ = 1.0529, β₂ = 0.3334. Fits to the QMC data of Ceperley–Alder; others: VWN, CP, PW92.</small></div>`,
    panel: '<div class="viz" data-viz><div class="c09-3d" style="position:absolute;left:0;top:0;width:40%;height:100%"></div><div class="c09-plot" style="position:absolute;right:0;top:0;width:60%;height:100%"></div></div><div class="readout"></div><div class="controls"></div>',
    viz(api) {
      const host3 = api.$('.c09-3d'), hostP = api.$('.c09-plot');
      let rs = 2.0;
      api.slider({ label: 'r_s', min: 0.5, max: 8, step: 0.05, value: rs, fmt: (v) => v.toFixed(2) + ' bohr', onInput: (v) => (rs = v) });
      const c = mkCanvas(api, hostP);
      const T = api.three(host3, { z: 9, fov: 40, spin: 0.15 });
      let pts = null, ws = null, wsw = null, NP = 3000, base = null;
      const S3 = 0.3, BOX = 10; // world units per bohr; box side in bohr
      if (T) {
        const { THREE, root, scene } = T;
        scene.add(new THREE.AmbientLight(0xffffff, 0.6));
        const rng = num.rng(9); base = new Float32Array(NP * 3);
        for (let i = 0; i < NP * 3; i++) base[i] = rng() - 0.5;
        const geo = new THREE.BufferGeometry(); geo.setAttribute('position', new THREE.BufferAttribute(new Float32Array(NP * 3), 3));
        pts = new THREE.Points(geo, new THREE.PointsMaterial({ size: 0.28, map: glowTexture(THREE, DFT.col.neg), transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, color: 0xffffff }));
        root.add(pts);
        const box = new THREE.LineSegments(new THREE.EdgesGeometry(new THREE.BoxGeometry(BOX * S3, BOX * S3, BOX * S3)), new THREE.LineBasicMaterial({ color: DFT.col.line2, transparent: true, opacity: 0.8 }));
        root.add(box);
        ws = new THREE.Mesh(new THREE.SphereGeometry(1, 40, 28), new THREE.MeshBasicMaterial({ color: DFT.col.pos, transparent: true, opacity: 0.12, depthWrite: false }));
        wsw = new THREE.Mesh(new THREE.SphereGeometry(1, 20, 14), new THREE.MeshBasicMaterial({ color: DFT.col.pos, wireframe: true, transparent: true, opacity: 0.28 }));
        root.add(ws); root.add(wsw);
        const core = new THREE.Sprite(new THREE.SpriteMaterial({ map: glowTexture(THREE, DFT.col.pos), transparent: true, depthWrite: false, blending: THREE.AdditiveBlending }));
        core.scale.set(0.7, 0.7, 1); root.add(core);
      }
      api.raf((t, dt) => {
        const n = 3 / (4 * PI * rs ** 3), count = Math.min(NP, Math.round(n * BOX ** 3));
        let inside = 0;
        if (T) {
          const pos = pts.geometry.attributes.position.array;
          for (let i = 0; i < count; i++) { for (let k = 0; k < 3; k++) pos[3 * i + k] = base[3 * i + k] * BOX * S3; const d = Math.hypot(base[3 * i], base[3 * i + 1], base[3 * i + 2]) * BOX; if (d < rs) inside++; }
          pts.geometry.attributes.position.needsUpdate = true; pts.geometry.setDrawRange(0, count);
          const R = rs * S3; ws.scale.set(R, R, R); wsw.scale.set(R, R, R);
          T.render(dt);
        }
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const ax = draw.axes(ctx, { x: 70, y: 40, w: w - 96, h: h - 96 }, { xmin: 0, xmax: 8, ymin: -1.0, ymax: 0.02, yticks: 5, xlabel: 'r_s (bohr)', ylabel: 'energy per electron (Ha)' });
        ctx.fillStyle = rgba(C.ok, 0.07); ctx.fillRect(ax.sx(2), ax.box.y, ax.sx(6) - ax.sx(2), ax.box.h);
        draw.text(ctx, 'valence electrons in solids: r_s ≈ 2–6', ax.sx(4), ax.sy(-0.86), { size: 13, color: C.ok, align: 'center' });
        const R = num.linspace(0.3, 8, 400), cl = (v) => Math.max(-1.0, v);
        draw.path(ctx, R, Array.from(R, (r) => cl(epsX(r))), ax, { color: C.violet, width: 2.4 });
        draw.path(ctx, R, Array.from(R, (r) => epsC(r)), ax, { color: DFT.col.blue, width: 2.4 });
        draw.path(ctx, R, Array.from(R, (r) => cl(epsX(r) + epsC(r))), ax, { color: C.pos, width: 3.2 });
        const Rh = num.linspace(0.3, 2.5, 80), Rl = num.linspace(1, 8, 80);
        draw.path(ctx, Rh, Array.from(Rh, (r) => PZ.A * Math.log(r) + PZ.B), ax, { color: rgba(C.fg, 0.55), width: 1.5, dash: [4, 4] });
        draw.path(ctx, Rl, Array.from(Rl, (r) => cl(PZ.g / (PZ.b2 * r))), ax, { color: rgba(C.fg, 0.55), width: 1.5, dash: [8, 5] });
        draw.text(ctx, 'A ln r_s + B', ax.sx(2.55), ax.sy(PZ.A * Math.log(2.5) + PZ.B) + 4, { size: 13, color: C.fg2 });
        draw.text(ctx, 'γ/(β₂ r_s)', ax.sx(1.25), ax.sy(-0.42) + 4, { size: 13, color: C.fg2 });
        vline(ctx, ax, rs, rgba(C.fg, 0.5), [4, 4]);
        const ex = epsX(rs), ec = epsC(rs);
        [[ex, C.violet], [ec, DFT.col.blue], [ex + ec, C.pos]].forEach(([v, col]) => v > -1 && draw.dot(ctx, ax.sx(rs), ax.sy(v), 5, col, 3));
        legend(ctx, [['ε_x', C.violet], ['ε_c (PZ81)', DFT.col.blue], ['ε_xc', C.pos]], ax.box.x + ax.box.w - 330, ax.box.y + ax.box.h - 14);
        if (T) draw.text(ctx, '', 0, 0);
        api.out(tag('n', n.toExponential(3), 'bohr⁻³') + tag('ε<sub>x</sub>', ex.toFixed(4)) + tag('ε<sub>c</sub>', ec.toFixed(4)) + tag('ε<sub>xc</sub>', (ex + ec).toFixed(4), 'Ha') + tag('ε<sub>c</sub>/ε<sub>x</sub>', ((ec / ex) * 100).toFixed(1) + ' %') + tag('others inside WS sphere', `${inside} (mean 4πr<sub>s</sub>³n/3 = 1)`));
      });
      host3.insertAdjacentHTML('beforeend', '<div class="hud"><span>Wigner–Seitz sphere: radius r<sub>s</sub>, holds one electron · box 10 bohr</span></div>');
    },
  });

  /* ---------------------------------------------------------------- 6. Why LDA works */
  slides.push({
    title: 'Why LDA works',
    html: String.raw`
      <ul><li>Exact only for the HEG, so expected to work only for slowly varying \(n\)</li>
      <li>Successful also for strongly varying \(n\): large <em>cancellation of errors</em> between exchange and correlation</li>
      <li>The LDA hole is the hole of a real system (the HEG), so it fulfils the sum rule exactly:</li></ul>
      <div class="eq">\[\int n_x^{\text{HEG}}(u)\,4\pi u^2\dd u=-1,\quad\frac{n_x^{\text{HEG}}(u)}{n}=-\frac92\Big[\frac{j_1(k_Fu)}{k_Fu}\Big]^2\]</div>
      <small>k<sub>F</sub> = (3π²n)<sup>1/3</sup>; numerical integral + analytic tail. Right: He model density; exact x = −5ζ/8 for this density; E<sub>c</sub> ≈ −0.042 Ha (literature).</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let rs = 2.0, t0 = performance.now();
      api.slider({ label: 'r_s', min: 0.8, max: 6, step: 0.05, value: rs, fmt: (v) => v.toFixed(2) + ' bohr', onInput: (v) => { rs = v; } });
      api.button('↻ Integrate', () => (t0 = performance.now()), { primary: true });
      const he = HE();
      api.raf(() => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const n = 3 / (4 * PI * rs ** 3), kF = Math.cbrt(3 * PI * PI * n), UM = 14, NU = 2000, us = num.linspace(1e-4, UM, NU), du = us[1] - us[0];
        const hole = Array.from(us, (u) => { const y = kF * u, j1 = (Math.sin(y) - y * Math.cos(y)) / (y * y); return -4.5 * (j1 / y) ** 2; });
        const cum = []; let s = 0; for (let i = 0; i < NU; i++) { s += hole[i] * n * 4 * PI * us[i] * us[i] * du; cum.push(s); }
        const XT = kF * UM, tail = -((18 * PI * n) / kF ** 3) * (1 / (2 * XT) - Math.sin(2 * XT) / (4 * XT * XT)); // ∫_X^∞ j₁² ≈ 1/2X − sin2X/4X²
        const lw = w * 0.56;
        const ax = draw.axes(ctx, { x: 66, y: 40, w: lw - 80, h: h * 0.45 - 40 }, { xmin: 0, xmax: UM, ymin: -0.55, ymax: 0.05, yticks: [-0.5, -0.25, 0], ylabel: 'n_x(u) / n' });
        draw.path(ctx, us, hole, ax, { color: C.neg, width: 2.6, fill: rgba(C.neg, 0.2), base: 0 });
        draw.text(ctx, 'on top: n_x(0) = −n/2', ax.box.x + 62, ax.sy(-0.5) + 2, { size: 13, color: C.fg2 });
        const u = api.reduceMotion ? 1 : Math.min(1, (performance.now() - t0) / 3500), iu = Math.round(u * (NU - 1));
        const ax2 = draw.axes(ctx, { x: 66, y: h * 0.45 + 64, w: lw - 80, h: h * 0.55 - 114 }, { xmin: 0, xmax: UM, ymin: -1.15, ymax: 0.05, yticks: [-1, -0.5, 0], xlabel: 'u = |r′ − r| (bohr)', ylabel: '∫₀ᵘ n_x 4πu′² du′' });
        hline(ctx, ax2, -1, rgba(C.ok, 0.8), [6, 4]);
        draw.path(ctx, us.slice(0, iu + 1), cum.slice(0, iu + 1), ax2, { color: C.pos, width: 2.8 });
        draw.dot(ctx, ax2.sx(us[iu]), ax2.sy(cum[iu]), 5, C.pos, 3);
        draw.text(ctx, '−1', ax2.box.x + ax2.box.w - 4, ax2.sy(-1) - 6, { size: 13, color: C.ok, align: 'right' });
        // He bars: LDA vs exact
        const bx = lw + 30, bw = w - bx - 20, by = 50, bh = h - 120;
        const E = he.E, rows = [['E_x', E.ExLDA, HE_EXX], ['E_c', E.EcLDA, HE_EC_REF], ['E_xc', E.ExLDA + E.EcLDA, HE_EXX + HE_EC_REF]];
        draw.text(ctx, 'He: LDA vs exact', bx, by - 16, { size: 14, color: C.fg });
        const scale = bh / 3 / 1.25, gw = bw / 3;
        rows.forEach(([lab, lda, ex], k) => {
          const x0 = bx + k * gw, y0 = by + 10, bwid = gw * 0.32;
          [[lda, C.pos, 'LDA'], [ex, C.neg, 'exact']].forEach(([v, col, nm], q) => {
            const hh = Math.abs(v) * scale * (lab === 'E_c' ? 8 : 1);
            ctx.save(); ctx.fillStyle = rgba(col, 0.7); ctx.shadowColor = col; ctx.shadowBlur = 8; ctx.fillRect(x0 + 8 + q * (bwid + 6), y0, bwid, hh); ctx.restore();
            draw.text(ctx, v.toFixed(3), x0 + 8 + q * (bwid + 6) + bwid / 2, y0 + hh + 16, { size: 13, color: C.fg, align: 'center' });
          });
          const err = ((lda - ex) / Math.abs(ex)) * 100;
          draw.text(ctx, lab + (lab === 'E_c' ? ' (×8)' : ''), x0 + 8, by + bh - 34, { size: 14, color: C.fg2 });
          draw.text(ctx, (err > 0 ? '+' : '') + err.toFixed(0) + ' %', x0 + 8, by + bh - 14, { size: 15, color: Math.abs(err) < 12 ? C.ok : C.hot, weight: 500 });
        });
        legend(ctx, [['LDA', C.pos], ['exact', C.neg]], bx, h - 22);
        api.out(tag('k<sub>F</sub>', kF.toFixed(3), 'bohr⁻¹') + tag('∫₀<sup>' + us[iu].toFixed(1) + '</sup>', cum[iu].toFixed(4)) + tag('∫₀<sup>∞</sup> (with tail)', (cum[NU - 1] + tail).toFixed(4)) + tag('hole width ~ 1/k<sub>F</sub>', (1 / kF).toFixed(2), 'bohr'));
      });
    },
  });

  /* ---------------------------------------------------------------- 7. GGA */
  slides.push({
    title: 'Generalized gradient approximation',
    layout: 'wide',
    html: String.raw`<div class="c09-small" style="display:flex;flex-direction:column;gap:12px">
      <p>Use the local density <em>and</em> its gradient:</p>
      <div class="eq">\[E\xc^{\text{GGA}}=\int n\,\varepsilon_x^{\text{HEG}}(n)\,F\xc(n,s)\,\dd\vr\]\[s=\frac{|\nabla n|}{2(3\pi^2)^{1/3}n^{4/3}}\]</div>
      <div class="eq">\[F_x^{\text{PBE}}(s)=1+\kappa-\frac{\kappa}{1+\mu s^2/\kappa}\]</div>
      <ul><li>Many ways to use \(\nabla n\), many GGAs: PBE, PW91, BLYP (B88 + LYP)</li><li>Usually a correction to LDA: \(E\xc^{\text{GGA}}=E\xc^{\text{LDA}}+\Delta E\xc[n,\nabla n]\)</li></ul>
      <small>κ = 0.804, μ = 0.21951. B88: β = 0.0042, x<sub>σ</sub> = 2<sup>4/3</sup>(3π²)<sup>1/3</sup>s. Bottom: He model density.</small></div>`,
    viz(api) {
      const c = mkCanvas(api);
      const he = HE(); let rP = 1.5;
      api.slider({ label: 'r (position in He)', min: 0.05, max: 4, step: 0.01, value: rP, fmt: (v) => v.toFixed(2) + ' bohr', onInput: (v) => (rP = v) });
      const M = Math.round(4 / he.dr), rr = sub(he.r, 0, M), ss = rr.map((x, i) => sOf(he.n[i], Math.abs(he.dn[i]))), rad = rr.map((x, i) => 4 * PI * x * x * he.n[i]);
      const S = num.linspace(0, 3, 200);
      api.raf(() => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const ax = draw.axes(ctx, { x: 70, y: 40, w: w - 100, h: h * 0.44 - 40 }, { xmin: 0, xmax: 3, ymin: 0.9, ymax: 1.9, yticks: 5, xlabel: 's', ylabel: 'exchange enhancement F_x(s)' });
        ctx.fillStyle = rgba(C.hot, 0.06); ctx.fillRect(ax.sx(1), ax.box.y, ax.sx(3) - ax.sx(1), ax.box.h);
        hline(ctx, ax, 1 + KAPPA, rgba(C.pos, 0.5), [3, 4]);
        draw.text(ctx, 'Lieb–Oxford-based bound 1 + κ = 1.804', ax.box.x + 8, ax.sy(1 + KAPPA) - 6, { size: 13, color: C.fg2 });
        draw.path(ctx, S, Array.from(S, () => 1), ax, { color: C.neg, width: 2.4 });
        draw.path(ctx, S, Array.from(S, FxPBE), ax, { color: C.pos, width: 3 });
        draw.path(ctx, S, Array.from(S, FxB88), ax, { color: C.violet, width: 2.4, dash: [7, 4] });
        legend(ctx, [['LDA: F_x = 1', C.neg], ['PBE', C.pos], ['B88', C.violet, [7, 4]]], ax.box.x + ax.box.w - 360, ax.box.y + ax.box.h - 12);
        const iP = Math.min(M - 1, Math.round(rP / he.dr - 0.5)), sP = ss[iP];
        if (sP <= 3) { draw.dot(ctx, ax.sx(sP), ax.sy(FxPBE(sP)), 6, C.pos, 3); draw.dot(ctx, ax.sx(sP), ax.sy(FxB88(sP)), 5, C.violet, 3); vline(ctx, ax, sP, rgba(C.fg, 0.4), [4, 4]); }
        // bottom: s(r) in He
        const ax2 = draw.axes(ctx, { x: 70, y: h * 0.44 + 64, w: w - 100, h: h * 0.56 - 114 }, { xmin: 0, xmax: 4, ymin: 0, ymax: 4, yticks: 4, xlabel: 'r (bohr)', ylabel: 's(r)  and  4πr²n (scaled)' });
        const rmax = Math.max(...rad);
        draw.path(ctx, rr, rad.map((v) => (v / rmax) * 2.5), ax2, { color: rgba(C.fg, 0.5), width: 1.5, fill: rgba(C.fg, 0.06) });
        // shading where s > 1
        ctx.save(); ctx.fillStyle = rgba(C.hot, 0.12); let inR = false, xa = 0;
        for (let i = 0; i < M; i++) { const on = ss[i] > 1; if (on && !inR) { xa = rr[i]; inR = true; } if ((!on || i === M - 1) && inR) { ctx.fillRect(ax2.sx(xa), ax2.box.y, ax2.sx(rr[i]) - ax2.sx(xa), ax2.box.h); inR = false; } }
        ctx.restore();
        draw.path(ctx, rr, ss.map((v) => Math.min(4, v)), ax2, { color: C.pos, width: 3 });
        draw.text(ctx, 's > 1: gradient corrections matter (core cusp & density tail)', ax2.box.x + ax2.box.w - 4, ax2.box.y + 16, { size: 13, color: C.hot, align: 'right' });
        vline(ctx, ax2, rP, rgba(C.fg, 0.5), [4, 4]); draw.dot(ctx, ax2.sx(rP), ax2.sy(Math.min(4, sP)), 6, C.pos, 3);
        const E = he.E;
        api.out(tag('s(r)', sP.toFixed(3)) + tag('F<sub>x</sub><sup>PBE</sup>', FxPBE(sP).toFixed(3)) + tag('He E<sub>x</sub>: LDA', E.ExLDA.toFixed(4)) + tag('PBE', E.ExPBE.toFixed(4)) + tag('B88', E.ExB88.toFixed(4)) + tag('exact', HE_EXX.toFixed(4), 'Ha'));
      });
    },
  });

  /* ---------------------------------------------------------------- 8. Jacob's ladder */
  const RUNGS = [
    { name: 'Hartree world', ing: 'no exchange–correlation', ex: 'E_xc = 0', cost: 2, get col() { return DFT.col.muted; } },
    { name: 'LDA', ing: 'n(r)', ex: 'PZ81, PW92, VWN', cost: 8, get col() { return DFT.col.neg; } },
    { name: 'GGA', ing: 'n, ∇n', ex: 'PBE, PW91, BLYP', cost: 10, get col() { return DFT.col.ok; } },
    { name: 'meta-GGA', ing: 'n, ∇n, τ (or ∇²n)', ex: 'TPSS, PKZB, SCAN', cost: 14, get col() { return DFT.col.gold; } },
    { name: 'Hybrid', ing: '+ occupied orbitals (exact exchange)', ex: 'B3LYP, PBE0, HSE', cost: 55, get col() { return DFT.col.pos; } },
    { name: 'RPA-like', ing: '+ unoccupied orbitals', ex: 'RPA, double hybrids', cost: 90, get col() { return DFT.col.hot; } },
  ];
  slides.push({
    title: "Jacob's ladder",
    layout: 'wide',
    html: String.raw`<div class="c09-small" style="display:flex;flex-direction:column;gap:12px">
      <p>GGA uses \(n\) and \(\nabla n\); more physical ingredients give higher rungs, usually more accurate and more costly (Perdew).</p>
      <ul class="c09-rungs">
        <li class="step"><b>LDA</b>: \(n\)</li>
        <li class="step"><b>GGA</b>: \(n,\nabla n\)</li>
        <li class="step"><b>meta-GGA</b>: \(+\,\tau\) or \(\nabla^2 n\)</li>
        <li class="step"><b>hybrid</b>: + exact exchange (occupied orbitals)</li>
        <li class="step"><b>generalised RPA</b>: + unoccupied orbitals (exact exchange + exact partial correlation)</li>
      </ul>
      <small>Press → to climb, or use the buttons. Drag to rotate. Cost bar: schematic, relative to LDA in a plane-wave code; it varies strongly with system and code. Picture idea: Sholl &amp; Steckel, <i>DFT: A Practical Introduction</i>.</small></div>`,
    panel: '<div class="viz" data-viz><div class="c09-card"></div></div><div class="readout"></div><div class="controls"></div>',
    viz(api) {
      const card = api.$('.c09-card');
      let sel = 0, cam = -2.6;
      const yOf = (k) => -2.6 + k * 1.15;
      function setRung(k) {
        sel = Math.max(0, Math.min(RUNGS.length - 1, k)); const R = RUNGS[sel];
        card.innerHTML = `<div class="lab">rung ${sel}</div><h3 style="color:${R.col}">${R.name}</h3><div class="lab">ingredient</div><div class="ing">${R.ing}</div><div class="lab">examples</div><div>${R.ex}</div><div class="lab">relative cost (schematic)</div><div class="c09-cost"><i style="width:${R.cost}%"></i></div>`;
        api.$$('.c09-rungs li').forEach((li, i) => li.classList.toggle('c09-on', i + 1 === sel));
        api.out(tag('rung', sel) + tag('functional class', R.name) + tag('uses', R.ing));
      }
      api.button('▲ climb', () => setRung(sel + 1), { primary: true });
      api.button('▼ down', () => setRung(sel - 1));
      const T = api.three(api.viz, { z: 10, fov: 42, spin: 0.12, rx: 0.12 });
      const rungMeshes = [];
      let climber = null, heaven = null;
      if (T) {
        const { THREE, root, scene, camera } = T;
        scene.add(new THREE.AmbientLight(0xffffff, 0.45));
        const pl = new THREE.PointLight(0xffe2b0, 1.4, 40); pl.position.set(3, 6, 6); scene.add(pl);
        const dl = new THREE.DirectionalLight(0x9fd8ff, 0.5); dl.position.set(-4, 2, 5); scene.add(dl);
        const railMat = new THREE.MeshStandardMaterial({ color: DFT.col.line2, metalness: 0.2, roughness: 0.35 });
        const top = yOf(RUNGS.length) + 0.4, bot = yOf(0) - 0.4, len = top - bot;
        [-1.1, 1.1].forEach((x) => { const m = new THREE.Mesh(new THREE.CylinderGeometry(0.07, 0.07, len, 16), railMat); m.position.set(x, (top + bot) / 2, 0); root.add(m); });
        RUNGS.forEach((R, k) => {
          if (k === 0) return;
          const mat = new THREE.MeshStandardMaterial({ color: new THREE.Color(R.col), emissive: new THREE.Color(R.col), emissiveIntensity: 0.15, metalness: 0.3, roughness: 0.4 });
          const m = new THREE.Mesh(new THREE.CylinderGeometry(0.06, 0.06, 2.2, 14), mat); m.rotation.z = Math.PI / 2; m.position.set(0, yOf(k), 0); root.add(m); rungMeshes[k] = m;
          const sp = textSprite(THREE, R.name, { color: R.col, h: 0.36 }); sp.position.set(1.35 + sp.scale.x / 2, yOf(k), 0); root.add(sp);
        });
        const grid = new THREE.GridHelper(8, 16, DFT.col.line2, DFT.col.line); grid.position.y = yOf(0) - 0.4; root.add(grid);
        const hw = textSprite(THREE, 'Hartree world', { color: DFT.col.fg2, h: 0.34 }); hw.position.set(0, yOf(0) - 0.05, 1.4); root.add(hw);
        const hv = textSprite(THREE, 'heaven of chemical accuracy', { color: DFT.col.gold, h: 0.32 }); hv.position.set(0, top + 0.45, 0); root.add(hv);
        const NP = 500, pos = new Float32Array(NP * 3), rng = num.rng(4);
        for (let i = 0; i < NP; i++) { const a = rng() * 6.28, r = Math.sqrt(rng()) * 3; pos[3 * i] = r * Math.cos(a); pos[3 * i + 1] = top + 0.85 + rng() * 0.8; pos[3 * i + 2] = r * Math.sin(a); }
        const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
        heaven = new THREE.Points(g, new THREE.PointsMaterial({ size: DFT.col.glow ? 0.35 : 0.16, map: glowTexture(THREE, DFT.col.gold), transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, opacity: 0.55 }));
        root.add(heaven);
        climber = new THREE.Sprite(new THREE.SpriteMaterial({ map: glowTexture(THREE, DFT.col.pos), transparent: true, depthWrite: false, blending: THREE.AdditiveBlending }));
        climber.scale.set(0.8, 0.8, 1); climber.position.set(0, yOf(0), 0.25); root.add(climber);
        camera.position.set(0, yOf(0) + 1, 10);
      }
      setRung(0);
      api.onStep((n) => setRung(n));
      api.raf((t, dt) => {
        if (!T) return;
        const target = yOf(sel), k = Math.min(1, dt * 3);
        climber.position.y += (target + 0.18 - climber.position.y) * k;
        cam += (target - cam) * k * 0.8;
        { const wide = api.viz.clientWidth > 620, z = wide ? 14.2 : 17.5; T.camera.position.set(wide ? -1.3 : 0.6, 2.4 + 0.12 * cam, z); T.camera.lookAt(wide ? -1.3 : 0.6, 1.55, 0); }
        rungMeshes.forEach((m, i) => { if (!m) return; const on = i === sel; m.material.emissiveIntensity += ((on ? 0.9 + 0.25 * Math.sin(t * 5) : i < sel ? 0.35 : 0.1) - m.material.emissiveIntensity) * k; const s = on ? 1.25 : 1; m.scale.set(s, 1, s); });
        heaven.rotation.y += dt * (api.reduceMotion ? 0 : 0.1);
        heaven.material.opacity = 0.35 + 0.08 * sel;
        T.render(dt);
      });
    },
  });

  /* ---------------------------------------------------------------- 9. meta-GGA */
  slides.push({
    title: 'Meta-GGA functionals',
    html: String.raw`
      <p>Rung 3 adds \(\nabla^2 n\) or, in practice, the kinetic-energy density of the KS orbitals:</p>
      <div class="eq">\[\tau(\vr)=\frac12\sum_i^{\text{occ}}|\nabla\varphi_i(\vr)|^2\]</div>
      <div class="eq">\[\alpha=\frac{\tau-\tau_W}{\tau_{\text{unif}}},\;\;\tau_W=\frac{|\nabla n|^2}{8n},\;\;\tau_{\text{unif}}=\tfrac{3}{10}(3\pi^2)^{2/3}n^{5/3}\]</div>
      <ul><li>\(\alpha=0\): one-orbital region; \(\alpha\approx1\): HEG-like; \(\alpha\gg1\): between shells</li><li>Examples: TPSS, PKZB (and SCAN, built on α)</li></ul>
      <small>Model atoms from Slater-screened hydrogenic orbitals (He ζ = 1.6875; Be 3.70/1.95; Ne 9.70/5.85), τ summed over occupied spin-orbitals.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let name = 'Be', rP = 1.0, P = null;
      function build() {
        const at = atom(name), rmax = name === 'Ne' ? 2.5 : name === 'Be' ? 5 : 3, M = Math.round(rmax / at.dr);
        const rr = sub(at.r, 0, M), tau = [], tw = [], tu = [], al = [];
        for (let i = 0; i < M; i++) { const n = at.n[i], t = at.tau[i], w = at.dn[i] ** 2 / (8 * n), u = 0.3 * Math.pow(3 * PI * PI, 2 / 3) * Math.pow(n, 5 / 3); tau.push(t); tw.push(w); tu.push(u); al.push(Math.max(0, (t - w) / u)); }
        const shells = at.orbs.map((o) => rr.map((x, i) => (4 * PI * x * x * o.occ * o.RR[0][i] ** 2) / (4 * PI)));
        P = { at, M, rr, tau, tw, tu, al, rmax, shells };
        rS && rP > rmax && rS.set(rmax * 0.5);
      }
      api.seg({ label: 'atom', options: ['He', 'Be', 'Ne'], value: name, onChange: (v) => { name = v; build(); } });
      const rS = api.slider({ label: 'r', min: 0.02, max: 5, step: 0.01, value: rP, fmt: (v) => v.toFixed(2) + ' bohr', onInput: (v) => (rP = v) });
      build();
      api.raf(() => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const { rr, M, rmax } = P, r2 = rr.map((x) => 4 * PI * x * x);
        const T1 = P.tau.map((v, i) => v * r2[i]), T2 = P.tw.map((v, i) => v * r2[i]);
        const ymax = Math.max(...T1) * 1.15;
        const ax = draw.axes(ctx, { x: 70, y: 40, w: w - 100, h: h * 0.5 - 40 }, { xmin: 0, xmax: rmax, ymin: 0, ymax, yticks: 4, ylabel: '4πr² × kinetic-energy density (Ha/bohr)' });
        const smax = Math.max(...P.shells.flat());
        P.shells.forEach((s, k) => draw.path(ctx, rr, s.map((v) => (v / smax) * ymax * 0.8), ax, { color: rgba([C.neg, C.violet, DFT.col.blue][k], 0.35), width: 1, fill: rgba([C.neg, C.violet, DFT.col.blue][k], 0.06) }));
        draw.path(ctx, rr, T1, ax, { color: C.pos, width: 3 });
        draw.path(ctx, rr, T2, ax, { color: C.neg, width: 2.4, dash: [7, 4] });
        legend(ctx, [['τ (KS orbitals)', C.pos], ['τ_W (von Weizsäcker)', C.neg, [7, 4]], ['shells', rgba(C.violet, 0.6)]], ax.box.x + ax.box.w - 470, ax.box.y + 18);
        const ax2 = draw.axes(ctx, { x: 70, y: h * 0.5 + 62, w: w - 100, h: h * 0.5 - 112 }, { xmin: 0, xmax: rmax, ymin: 0, ymax: 10, yticks: [0, 1, 2, 5, 10], xlabel: 'r (bohr)', ylabel: 'α = (τ − τ_W)/τ_unif  (clipped at 10)' });
        hline(ctx, ax2, 1, rgba(C.ok, 0.7), [6, 4]);
        draw.text(ctx, 'α = 1: HEG-like', ax2.box.x + ax2.box.w - 4, ax2.sy(1) - 6, { size: 13, color: C.ok, align: 'right' });
        draw.path(ctx, rr, P.al.map((v) => Math.min(10, v)), ax2, { color: C.pos, width: 3, fill: rgba(C.pos, 0.12), base: 0 });
        const i = Math.min(M - 1, Math.round(rP / P.at.dr - 0.5));
        vline(ctx, ax, rP, rgba(C.fg, 0.4), [4, 4]); vline(ctx, ax2, rP, rgba(C.fg, 0.4), [4, 4]);
        draw.dot(ctx, ax2.sx(rP), ax2.sy(Math.min(10, P.al[i])), 6, C.fg, 3);
        const reg = P.al[i] < 0.15 ? 'one-orbital region' : P.al[i] > 1.5 ? 'between shells' : 'slowly varying';
        api.out(tag('model', P.at.label) + tag('τ', P.tau[i].toExponential(2)) + tag('τ<sub>W</sub>', P.tw[i].toExponential(2)) + tag('τ<sub>unif</sub>', P.tu[i].toExponential(2)) + tag('α', P.al[i].toFixed(3)) + tag('→', reg));
      });
    },
  });

  /* ---------------------------------------------------------------- 10. Hybrids */
  slides.push({
    title: 'Hybrid functionals',
    html: String.raw`<div class="c09-small" style="display:flex;flex-direction:column;gap:12px">
      <p>Mix in exact (Hartree–Fock) exchange:</p>
      <div class="eq">\[E\xc^{\text{hyb}}=a\,E_x^{\text{HF}}+(1-a)\,E_x^{\text{DFA}}+E_c^{\text{DFA}}\]</div>
      <div class="eq">\[E\xc^{\text{PBE0}}=\tfrac14E_x^{\text{HF}}+\tfrac34E_x^{\text{PBE}}+E_c^{\text{PBE}}\]</div>
      <div class="eq" style="font-size:18px">\[\begin{aligned}E\xc^{\text{B3LYP}}&=E\xc^{\text{LDA}}+a_0\big(E_x^{\text{HF}}-E_x^{\text{LDA}}\big)\\&+a_x\big(E_x^{\text{GGA}}-E_x^{\text{LDA}}\big)+a_c\big(E_c^{\text{GGA}}-E_c^{\text{LDA}}\big)\end{aligned}\]</div>
      <small>a₀ = 0.20, a<sub>x</sub> = 0.72, a<sub>c</sub> = 0.81 (GGA x = B88, GGA c = LYP, LDA c = VWN). Live numbers: He model density; E<sub>x</sub><sup>HF</sup> = −5ζ/8 exactly for it; E<sub>c</sub><sup>PBE</sup> computed (PW92 + gradient term).</small></div>`,
    viz(api) {
      const c = mkCanvas(api);
      const he = HE(), E = he.E; let a = 0.25, disp = a;
      api.slider({ label: 'a (HF fraction)', min: 0, max: 1, step: 0.01, value: a, fmt: (v) => v.toFixed(2), onInput: (v) => (a = v) });
      api.button('PBE (a = 0)', () => (a = 0)); api.button('PBE0 (a = ¼)', () => (a = 0.25)); api.button('a = 1', () => (a = 1));
      const ref = HE_EXX + HE_EC_REF;
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        disp += (a - disp) * Math.min(1, dt * 8);
        // stacked horizontal bar
        const bx = 150, bw = w - bx - 40, sc = bw / 1.2, by = 60, bh = 46;
        const segs = [['a·E_x^HF', disp * HE_EXX, C.pos], ['(1−a)·E_x^PBE', (1 - disp) * E.ExPBE, C.neg], ['E_c^PBE', E.EcPBE, C.violet]];
        draw.text(ctx, 'He: E_xc = a E_x^HF + (1−a) E_x^PBE + E_c^PBE', bx, 30, { size: 14, color: C.fg2 });
        let x = bx;
        segs.forEach(([lab, v, col]) => {
          const ww = Math.abs(v) * sc; ctx.save(); ctx.fillStyle = rgba(col, 0.75); ctx.shadowColor = col; ctx.shadowBlur = 10; roundRect(ctx, x, by, Math.max(1, ww), bh, 6); ctx.fill(); ctx.restore();
          if (ww > 70) draw.text(ctx, v.toFixed(3), x + ww / 2, by + bh / 2 + 5, { size: 14, color: DFT.col.onpos, align: 'center', weight: 500 });
          x += ww;
        });
        draw.text(ctx, 'hybrid', bx - 14, by + bh / 2 + 5, { size: 14, color: C.fg, align: 'right' });
        const rx = bx + Math.abs(ref) * sc;
        ctx.save(); ctx.strokeStyle = C.ok; ctx.lineWidth = 2; ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(rx, by - 12); ctx.lineTo(rx, by + bh + 12); ctx.stroke(); ctx.restore();
        draw.text(ctx, 'exact ≈ ' + ref.toFixed(3), rx, by + bh + 28, { size: 13, color: C.ok, align: 'center' });
        legend(ctx, segs.map((s) => [s[0], s[2]]), bx, by + bh + 58);
        // E_xc(a) curve
        const ax = draw.axes(ctx, { x: 90, y: by + bh + 110, w: w * 0.55 - 100, h: h - (by + bh + 110) - 50 }, { xmin: 0, xmax: 1, ymin: -1.12, ymax: -1.05, yticks: 4, xlabel: 'a', ylabel: 'E_xc (Ha)', fmtY: (v) => v.toFixed(3) });
        const A = num.linspace(0, 1, 50), f = (q) => q * HE_EXX + (1 - q) * E.ExPBE + E.EcPBE;
        hline(ctx, ax, ref, rgba(C.ok, 0.8), [5, 4]);
        draw.path(ctx, A, Array.from(A, f), ax, { color: C.pos, width: 2.6 });
        [[0.25, 'PBE0'], [0.2, 'a₀(B3LYP)']].forEach(([q, l], k) => { vline(ctx, ax, q, rgba(C.fg, 0.3), [3, 4]); draw.text(ctx, l, ax.sx(q) + (k ? -4 : 5), ax.box.y + 18 + k * 20, { size: 13, color: C.fg2, align: k ? 'right' : 'left' }); });
        draw.dot(ctx, ax.sx(disp), ax.sy(f(disp)), 6, C.pos, 3);
        // B3LYP recipe
        const qx = w * 0.55 + 30, qw = w - qx - 30, qy = by + bh + 120;
        draw.text(ctx, 'B3LYP recipe (weights)', qx, qy - 14, { size: 14, color: C.fg });
        const recipes = [['exchange', [['LDA', 0.08, C.neg], ['HF', 0.2, C.pos], ['B88', 0.72, C.violet]]], ['correlation', [['VWN', 0.19, C.neg], ['LYP', 0.81, DFT.col.blue]]]];
        recipes.forEach(([lab, parts], k) => {
          const yy = qy + 20 + k * 90; let xx = qx; draw.text(ctx, lab, qx, yy - 6, { size: 13, color: C.muted });
          parts.forEach(([nm, wgt, col]) => { const ww = wgt * qw; ctx.fillStyle = rgba(col, 0.7); ctx.fillRect(xx, yy, ww - 2, 32); draw.text(ctx, wgt >= 0.15 ? `${nm} ${wgt.toFixed(2)}` : nm, wgt < 0.15 ? xx - 2 : xx + (ww - 2) / 2 + (nm === 'HF' ? 16 : 0), yy + 52, { size: 13, color: C.fg2, align: wgt < 0.15 ? 'left' : 'center' }); xx += ww; });
        });
        const val = f(disp);
        api.out(tag('E<sub>x</sub><sup>HF</sup>', HE_EXX.toFixed(4)) + tag('E<sub>x</sub><sup>PBE</sup>', E.ExPBE.toFixed(4)) + tag('E<sub>c</sub><sup>PBE</sup>', E.EcPBE.toFixed(4)) + tag('E<sub>xc</sub>(a = ' + disp.toFixed(2) + ')', val.toFixed(4), 'Ha') + tag('error', ((val - ref) * 1000).toFixed(1), 'mHa'));
      });
    },
  });

  /* ---------------------------------------------------------------- 11. HSE */
  slides.push({
    title: 'Screened hybrid: HSE',
    html: String.raw`
      <p>Split the Coulomb operator into short- and long-range parts:</p>
      <div class="eq">\[\frac1r=\underbrace{\frac{\operatorname{erfc}(\omega r)}{r}}_{\text{SR}}+\underbrace{\frac{\operatorname{erf}(\omega r)}{r}}_{\text{LR}}\]</div>
      <div class="eq" style="font-size:19px">\[E\xc^{\text{HSE}}=\tfrac14E_x^{\text{HF,SR}}(\omega)+\tfrac34E_x^{\text{PBE,SR}}(\omega)+E_x^{\text{PBE,LR}}(\omega)+E_c^{\text{PBE}}\]</div>
      <ul><li>Exact exchange only at short range: cheaper for solids and metals</li><li>HSE06: ω = 0.2 Å⁻¹ ≈ 0.11 bohr⁻¹; ω → 0 gives PBE0, ω → ∞ gives PBE</li></ul>`,
    viz(api) {
      const c = mkCanvas(api);
      let om = 0.106;
      const oS = api.slider({ label: 'ω', min: 0, max: 1, step: 0.002, value: om, fmt: (v) => v.toFixed(3) + ' bohr⁻¹', onInput: (v) => (om = v) });
      api.button('HSE06', () => oS.set(0.106), { primary: true }); api.button('ω → 0 (PBE0)', () => oS.set(0)); api.button('large ω (→ PBE)', () => oS.set(1));
      const R = num.linspace(0.05, 25, 500);
      api.raf((t) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const ax = draw.axes(ctx, { x: 70, y: 40, w: w - 100, h: h * 0.58 - 40 }, { xmin: 0, xmax: 25, ymin: 0, ymax: 1.0, yticks: 5, ylabel: 'interaction (Ha, unit charges)' });
        const inv = Array.from(R, (r) => Math.min(1.0, 1 / r)), sr = Array.from(R, (r) => Math.min(1.0, (1 - erf(om * r)) / r)), lr = Array.from(R, (r) => erf(om * r) / r);
        draw.path(ctx, R, lr, ax, { color: C.neg, width: 2.6, fill: rgba(C.neg, 0.18), base: 0 });
        draw.path(ctx, R, sr, ax, { color: C.pos, width: 2.6, fill: rgba(C.pos, 0.18), base: 0 });
        draw.path(ctx, R, inv, ax, { color: C.fg, width: 1.8, dash: [6, 4] });
        let rc = null;
        if (om > 0) { rc = 0.476936 / om; if (rc < 25) { vline(ctx, ax, rc, rgba(C.fg, 0.5), [3, 4]); draw.text(ctx, `SR = LR at r = 0.477/ω = ${rc.toFixed(1)} bohr`, Math.min(ax.sx(rc) + 8, ax.box.x + ax.box.w - 290), ax.box.y + 20, { size: 13, color: C.fg }); } }
        legend(ctx, [['1/r', C.fg, [6, 4]], ['erfc(ωr)/r  SR', C.pos], ['erf(ωr)/r  LR', C.neg]], ax.box.x + ax.box.w - 470, ax.box.y + 52);
        // probe
        const rp = api.reduceMotion ? 6 : 12.5 + 11.5 * Math.sin(t * 0.4), fsr = 1 - erf(om * rp);
        draw.dot(ctx, ax.sx(rp), ax.sy(Math.min(1, 1 / rp)), 5, C.fg, 3);
        const ax2 = draw.axes(ctx, { x: 70, y: h * 0.58 + 64, w: w - 100, h: h * 0.42 - 114 }, { xmin: 0, xmax: 25, ymin: 0, ymax: 0.3, yticks: [0, 0.1, 0.2, 0.25, 0.3], xlabel: 'r (bohr)', ylabel: 'HF exchange fraction ¼·erfc(ωr)' });
        hline(ctx, ax2, 0.25, rgba(C.pos, 0.4), [3, 4]);
        draw.path(ctx, R, Array.from(R, (r) => 0.25 * (1 - erf(om * r))), ax2, { color: C.pos, width: 2.8, fill: rgba(C.pos, 0.15), base: 0 });
        draw.dot(ctx, ax2.sx(rp), ax2.sy(0.25 * fsr), 5, C.fg, 3);
        draw.text(ctx, 'PBE0: ¼ everywhere', ax2.box.x + ax2.box.w - 4, ax2.sy(0.25) - 6, { size: 13, color: C.fg2, align: 'right' });
        api.out(tag('ω', om.toFixed(3), 'bohr⁻¹ = ' + (om / 0.529177).toFixed(3) + ' Å⁻¹') + tag('crossover r', rc && rc < 1e4 ? rc.toFixed(2) + ' bohr' : '∞') + tag('at r = ' + rp.toFixed(1), `SR ${(fsr * 100).toFixed(0)} % · LR ${((1 - fsr) * 100).toFixed(0)} %`));
      });
    },
  });

  /* ---------------------------------------------------------------- 12. Remark */
  slides.push({
    title: 'Remark: choose wisely',
    html: String.raw`
      <ul><li>Hartree–Fock exchange makes the potential <em>orbital-dependent</em> (non-local)</li>
      <li>Hybrids: successful and accurate, but they drastically increase the computational demand, which limits the system size</li>
      <li>Different functionals give somewhat different results for the same atomic configuration. Choose the “right” functional for your calculation!</li>
      <li class="step">How to know which one? Test against experiment or higher-level theory for your class of systems, and report what you used.</li></ul>
      <small>Plot: formal scaling with system size, plane-wave codes: semilocal ~N³, hybrid ~N⁴. Prefactors are illustrative only.</small>`,
    viz(api) {
      const c = mkCanvas(api);
      let N = 64, prog = [0, 0];
      api.slider({ label: 'N (atoms)', min: 8, max: 512, step: 8, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => { N = v; prog = [0, 0]; } });
      api.button('↻ Race', () => (prog = [0, 0]), { primary: true });
      const cost = (n, k) => (k ? 10 * Math.pow(n / 8, 4) : Math.pow(n / 8, 3));
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const ax = draw.axes(ctx, { x: 80, y: 40, w: w - 110, h: h * 0.6 - 40 }, { xmin: 0.9, xmax: 2.75, ymin: 1e-1, ymax: 1e9, logY: true, xticks: [1, 1.5, 2, 2.5], fmtX: (v) => String(Math.round(Math.pow(10, v))), xlabel: 'N atoms (log)', ylabel: 'relative CPU time (log, illustrative)' });
        const L = num.linspace(0.9, 2.75, 100);
        draw.path(ctx, L, Array.from(L, (l) => cost(Math.pow(10, l), 0)), ax, { color: C.neg, width: 3 });
        draw.path(ctx, L, Array.from(L, (l) => cost(Math.pow(10, l), 1)), ax, { color: C.pos, width: 3 });
        vline(ctx, ax, Math.log10(N), rgba(C.fg, 0.5), [4, 4]);
        [0, 1].forEach((k) => draw.dot(ctx, ax.sx(Math.log10(N)), ax.sy(cost(N, k)), 6, k ? C.pos : C.neg, 3));
        legend(ctx, [['LDA / GGA  ~N³', C.neg], ['hybrid  ~N⁴', C.pos]], ax.box.x + 12, ax.box.y + 18);
        // race: progress ∝ time / cost
        const by = h * 0.6 + 50, bw = w - 250;
        const speed = api.reduceMotion ? 0.5 : 0.35;
        [0, 1].forEach((k) => {
          prog[k] = Math.min(1, prog[k] + (dt * speed * cost(64, 0)) / cost(N, k));
          const yy = by + k * 56; draw.text(ctx, k ? 'hybrid' : 'GGA', 80, yy + 20, { size: 15, color: k ? C.pos : C.neg });
          ctx.fillStyle = C.ink3; roundRect(ctx, 170, yy, bw, 28, 8); ctx.fill();
          ctx.save(); ctx.fillStyle = rgba(k ? C.pos : C.neg, 0.8); ctx.shadowColor = k ? C.pos : C.neg; ctx.shadowBlur = 10; roundRect(ctx, 170, yy, Math.max(8, bw * prog[k]), 28, 8); ctx.fill(); ctx.restore();
          draw.text(ctx, prog[k] >= 1 ? 'done ✓' : (prog[k] * 100).toFixed(1) + ' %', 170 + bw + 10, yy + 20, { size: 14, color: prog[k] >= 1 ? C.ok : C.fg2 });
        });
        api.out(tag('N', N) + tag('hybrid / GGA cost', '≈ ' + (cost(N, 1) / cost(N, 0)).toFixed(0) + '×') + tag('scaling', 'N³ vs N⁴ (formal)'));
      });
    },
  });

  D.chapter({
    n: 9,
    title: 'Exchange–Correlation Functional',
    outline: ['XC potential / energy density / hole', 'Local density approximation', 'Generalized gradient approximation', "Jacob's ladder", 'Meta-GGA', 'Hybrid functionals'],
    slides,
  });
  D._c09 = { epsX, epsC, vC, FxPBE, FxB88, epsC_PBE, erf, atomModel, energies };
})();
