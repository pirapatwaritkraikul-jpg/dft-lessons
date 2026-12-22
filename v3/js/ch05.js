/* Chapter 5 — Systems of Non-Interacting Electrons */
(function () {
  'use strict';
  const D = window.DFT; if (!D) return;
  const C = D.col, rgba = D.rgba;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const easeIO = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
  const fm = (v, d = 3) => (v < 0 ? '−' : '') + Math.abs(v).toFixed(d);
  const SUB = '₀₁₂₃₄₅₆₇₈₉';
  const sub = (k) => String(k).split('').map((d) => SUB[+d] || d).join('');
  const SERIES = new Proxy([], { get: (_, i) => DFT.col[['pos', 'neg', 'violet', 'ok'][i]] });

  function bg(ctx, w, h) {
    ctx.clearRect(0, 0, w, h);
    const g = ctx.createRadialGradient(w * 0.72, h * 0.2, 0, w * 0.72, h * 0.2, Math.max(w, h) * 0.85);
    g.addColorStop(0, 'rgba(0,0,0,0)'); g.addColorStop(1, 'rgba(0,0,0,0)');
    ctx.fillStyle = g; ctx.fillRect(0, 0, w, h);
  }
  function txt(ctx, s, x, y, o) { D.draw.text(ctx, s, x, y, o || {}); }
  function outer(api) { let last = ''; return (s) => { if (s !== last) { last = s; api.out(s); } }; }
  function glow(ctx, xs, ys, ax, color, width, extra) {
    ctx.save(); ctx.shadowColor = color; ctx.shadowBlur = 14;
    D.draw.path(ctx, xs, ys, ax, Object.assign({ color, width: width || 2.6 }, extra || {}));
    ctx.restore();
  }
  function Heat(nx, ny) {
    const cv = document.createElement('canvas'); cv.width = nx; cv.height = ny;
    const cx = cv.getContext('2d'), img = cx.createImageData(nx, ny);
    return {
      paint(val, cmap) {
        const d = img.data;
        for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { const c = cmap(val(i, j)), p = ((ny - 1 - j) * nx + i) * 4; d[p] = c[0]; d[p + 1] = c[1]; d[p + 2] = c[2]; d[p + 3] = 255; }
        cx.putImageData(img, 0, 0);
      },
      draw(ctx, x, y, w, h, alpha) { ctx.save(); if (alpha != null) ctx.globalAlpha = alpha; ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = 'high'; ctx.drawImage(cv, x, y, w, h); ctx.restore(); },
    };
  }

  /* exact two electrons on a line (imaginary time) — same model as Chapter 4 */
  function TwoE(n, L) {
    const h = (2 * L) / (n - 1), x = new Float64Array(n);
    for (let i = 0; i < n; i++) x[i] = -L + i * h;
    const v = new Float64Array(n), W = new Float64Array(n * n), V = new Float64Array(n * n);
    let psi = new Float64Array(n * n), tmp = new Float64Array(n * n);
    const t = 1 / (2 * h * h);
    const o = { n, L, h, x, v, W, dtau: 1 / (4 / (h * h) + 8), lastE: 0, dE: 1 };
    o.setV = function (vf) { for (let i = 0; i < n; i++) v[i] = vf(x[i]); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const u = x[i] - x[j]; W[i * n + j] = 1 / Math.sqrt(u * u + 1); V[i * n + j] = v[i] + v[j] + W[i * n + j]; } };
    function norm(p) { let s = 0; for (let k = 0; k < p.length; k++) s += p[k] * p[k]; s = 1 / Math.sqrt(s * h * h); for (let k = 0; k < p.length; k++) p[k] *= s; }
    o.reset = function () { for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) psi[i * n + j] = Math.exp(-(x[i] * x[i] + x[j] * x[j]) / 8); norm(psi); o.dE = 1; o.lastE = o.energies().E; };
    o.step = function (k) {
      const dt = o.dtau;
      for (let s = 0; s < k; s++) {
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
          const q = i * n + j, c = psi[q];
          const lap = (i > 0 ? psi[q - n] : 0) + (i < n - 1 ? psi[q + n] : 0) + (j > 0 ? psi[q - 1] : 0) + (j < n - 1 ? psi[q + 1] : 0) - 4 * c;
          tmp[q] = c - dt * (-t * lap + V[q] * c);
        }
        const sw = psi; psi = tmp; tmp = sw; norm(psi);
      }
      const E = o.energies().E; o.dE = Math.abs(E - o.lastE) / Math.max(1, k); o.lastE = E;
    };
    o.energies = function () {
      let T = 0, Ve = 0, Vee = 0;
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
        const q = i * n + j, c = psi[q];
        const lap = (i > 0 ? psi[q - n] : 0) + (i < n - 1 ? psi[q + n] : 0) + (j > 0 ? psi[q - 1] : 0) + (j < n - 1 ? psi[q + 1] : 0) - 4 * c;
        T += -t * lap * c; Ve += (v[i] + v[j]) * c * c; Vee += W[q] * c * c;
      }
      const h2 = h * h; return { T: T * h2, Vext: Ve * h2, Vee: Vee * h2, E: (T + Ve + Vee) * h2 };
    };
    o.psi = () => psi;
    return o;
  }
  /** restricted Hartree–Fock for the same two-electron singlet: Ψ = φ(x1)φ(x2),
   *  [−½∂² + v + v_H] φ = εφ with v_H(x) = ∫|φ(x')|² w(x−x') dx'  (closed shell, N = 2),
   *  E_HF = 2ε − J,  J = ∬|φ|²|φ|² w */
  function hartreeFock(S) {
    const n = S.n, h = S.h, x = S.x;
    let r = D.num.schrodinger1D(x, S.v, 1);
    const rho = new Float64Array(n); for (let i = 0; i < n; i++) rho[i] = r.psi[0][i] * r.psi[0][i];
    const V = new Float64Array(n), vJ = new Float64Array(n);
    let E = 0, phi = r.psi[0];
    for (let it = 0; it < 40; it++) {
      for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += rho[j] * S.W[i * n + j]; vJ[i] = s * h; V[i] = S.v[i] + vJ[i]; }
      r = D.num.schrodinger1D(x, V, 1); phi = r.psi[0];
      let J = 0; for (let i = 0; i < n; i++) J += phi[i] * phi[i] * vJ[i] * h;
      E = 2 * r.E[0] - J;
      for (let i = 0; i < n; i++) rho[i] = 0.5 * rho[i] + 0.5 * phi[i] * phi[i];
    }
    return { E, phi };
  }
  const vMol = (R) => (x) => -1 / Math.sqrt((x - R / 2) * (x - R / 2) + 1) - 1 / Math.sqrt((x + R / 2) * (x + R / 2) + 1);

  DFT.chapter({
    n: 5,
    title: 'Systems of Non-Interacting Electrons',
    outline: ['Interacting vs non-interacting electrons', 'Hartree approximation', 'Pauli exclusion principle', 'Hartree–Fock method', 'Electron density'],
    slides: [
      /* ------------------------------------------------------------ 1 */
      {
        title: 'Interacting → non-interacting',
        html: `
          <div class="eq">\\[ \\Hop_e=\\sum_i\\Big[-\\tfrac12\\nabla_i^2+v_{\\rm ext}(\\vr_i)\\Big]+\\color{#3fd0c9}{\\sum_{i\\lt j}\\frac{1}{|\\vr_i-\\vr_j|}} \\]</div>
          <ul>
            <li>Replace the pair repulsion by an <em>average</em> potential felt by each electron:</li>
          </ul>
          <div class="eq">\\[ \\Hop_{\\rm eff}=\\sum_{i=1}^{N}\\hat h(i),\\quad \\hat h=-\\tfrac12\\nabla^2+v_{\\rm ext}(\\vr)+\\color{#ffb347}{v_H(\\vr)} \\]
          \\[ v_H(\\vr)=\\int\\frac{n(\\vr')}{|\\vr-\\vr'|}\\,\\dd\\vr' \\]</div>
          <small>Picture: 2D illustration. \\(n\\) is the time-averaged density of the moving electrons; \\(v_H\\) is computed from it (soft-core 1/r).</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, rng = api.num.rng(21);
          let N = 8, mode = 0, m = 0;
          const GX = 48, GY = 32, X0 = -6, Y0 = -4, dc = 0.25;
          const nG = new Float64Array(GX * GY), vH = new Float64Array(GX * GY), hm = Heat(GX, GY);
          const P = [...Array(16)].map(() => ({ A: 1.2 + rng() * 3.3, B: 0.8 + rng() * 2.4, w1: 0.4 + rng() * 0.5, w2: 0.35 + rng() * 0.55, p: rng() * 6.3, q: rng() * 6.3 }));
          const pos = (p, t) => [p.A * Math.cos(p.w1 * t + p.p), p.B * Math.sin(p.w2 * t + p.q)];
          let vmax = 1;
          function build() {
            nG.fill(0);
            for (let e = 0; e < N; e++) for (let k = 0; k < 300; k++) {
              const [x, y] = pos(P[e], k * 0.731), ci = (x - X0) / dc, cj = (y - Y0) / dc;
              for (let j = Math.max(0, Math.floor(cj - 3)); j <= Math.min(GY - 1, Math.ceil(cj + 3)); j++)
                for (let i = Math.max(0, Math.floor(ci - 3)); i <= Math.min(GX - 1, Math.ceil(ci + 3)); i++) {
                  const d2 = (i - ci) * (i - ci) + (j - cj) * (j - cj); nG[j * GX + i] += Math.exp(-d2 / 2);
                }
            }
            let s = 0; for (let k = 0; k < nG.length; k++) s += nG[k]; s = N / (s * dc * dc);
            for (let k = 0; k < nG.length; k++) nG[k] *= s;
            vmax = 0;
            for (let j = 0; j < GY; j++) for (let i = 0; i < GX; i++) {
              let v = 0;
              for (let jj = 0; jj < GY; jj++) for (let ii = 0; ii < GX; ii++) { const q = nG[jj * GX + ii]; if (q < 1e-6) continue; const dx = (i - ii) * dc, dy = (j - jj) * dc; v += q / Math.sqrt(dx * dx + dy * dy + 0.25); }
              vH[j * GX + i] = v * dc * dc; vmax = Math.max(vmax, vH[j * GX + i]);
            }
            hm.paint((i, j) => Math.pow(vH[j * GX + i] / vmax, 1.3), D.cmap.density);
          }
          build();
          api.seg({ label: 'model', options: [{ value: 0, label: 'interacting Σ 1/r<sub>ij</sub>' }, { value: 1, label: 'mean field v<sub>H</sub>(r)' }], value: 0, onChange: (v) => (mode = v) });
          api.slider({ label: 'N', min: 2, max: 16, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => { N = v; build(); } });
          const OUT = outer(api);
          let time = 0;
          api.raf((t, dt) => {
            time += api.reduceMotion ? dt * 0.15 : dt;
            m += ((mode ? 1 : 0) - m) * Math.min(1, dt * 3);
            const { w, h } = c; bg(ctx, w, h);
            const s = Math.min((w - 40) / 12, (h - 70) / 8), cx = w / 2, cy = 50 + (h - 70) / 2;
            const SX = (x) => cx + x * s, SY = (y) => cy - y * s;
            if (m > 0.01) {
              hm.draw(ctx, SX(X0), SY(Y0 + GY * dc), GX * dc * s, GY * dc * s, 0.85 * m);
              // force field −∇v_H
              ctx.save(); ctx.globalAlpha = 0.6 * m;
              for (let j = 2; j < GY - 1; j += 4) for (let i = 2; i < GX - 1; i += 4) {
                const gx = -(vH[j * GX + i + 1] - vH[j * GX + i - 1]) / (2 * dc), gy = -(vH[(j + 1) * GX + i] - vH[(j - 1) * GX + i]) / (2 * dc);
                const x = X0 + i * dc, y = Y0 + j * dc, L = Math.hypot(gx, gy); if (L < 1e-3) continue;
                const k = Math.min(0.55, 0.5 * L) / L;
                D.draw.arrow(ctx, SX(x), SY(y), SX(x + gx * k), SY(y + gy * k), { color: C.fg2, width: 1.2, head: 5 });
              }
              ctx.restore();
            }
            const e = []; for (let i = 0; i < N; i++) e.push(pos(P[i], time));
            if (m < 0.99) {
              ctx.save(); ctx.globalAlpha = 1 - m; ctx.shadowColor = C.neg; ctx.shadowBlur = 6;
              for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
                const d = Math.hypot(e[i][0] - e[j][0], e[i][1] - e[j][1]);
                ctx.strokeStyle = rgba(C.neg, clamp(0.9 / d, 0.12, 0.85)); ctx.lineWidth = clamp(2.4 / d, 0.5, 3.5);
                ctx.beginPath(); ctx.moveTo(SX(e[i][0]), SY(e[i][1])); ctx.lineTo(SX(e[j][0]), SY(e[j][1])); ctx.stroke();
              }
              ctx.restore();
            }
            e.forEach((p, i) => D.draw.dot(ctx, SX(p[0]), SY(p[1]), 6, i % 2 ? C.neg : C.pos, 3.5));
            const pairs = (N * (N - 1)) / 2;
            ctx.save(); ctx.globalAlpha = 1 - m; txt(ctx, `${pairs} pair terms  1/|rᵢ − rⱼ|`, 20, 32, { size: 22, color: C.neg, font: 'display', weight: 600 }); ctx.restore();
            ctx.save(); ctx.globalAlpha = m; txt(ctx, `${N} one-electron terms  ĥ(i)  in the same v_H(r)`, 20, 32, { size: 22, color: C.pos, font: 'display', weight: 600 }); ctx.restore();
            if (m > 0.5) txt(ctx, 'arrows: force −∇v_H', w - 16, h - 12, { size: 13, color: C.muted, align: 'right' });
            OUT(`<span><span class="tag">pair terms N(N−1)/2</span> <b>${pairs}</b></span><span><span class="tag">one-electron terms</span> <b>${N}</b></span><span><span class="tag">max v<sub>H</sub></span> <b>${vmax.toFixed(2)} Ha</b></span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 2 */
      {
        title: 'Spin orbitals & the Hartree product',
        html: `
          <div class="eq">\\[ \\hat h\\,\\varphi_i(\\vr)=\\varepsilon_i\\,\\varphi_i(\\vr) \\]
          \\[ \\chi(\\vx)=\\varphi(\\vr)\\,\\sigma(\\omega),\\quad \\sigma\\in\\{\\alpha{\\uparrow},\\beta{\\downarrow}\\} \\]
          \\[ \\Psi_{\\rm HP}=\\chi_1(\\vx_1)\\chi_2(\\vx_2)\\cdots\\chi_N(\\vx_N),\\qquad E=\\sum_{i=1}^{N}\\varepsilon_i \\]</div>
          <ul>
            <li>Each electron solves its own one-electron problem (Hartree, 1927).</li>
            <li>The Hartree product is mathematically fine but <span class="hot">not antisymmetric</span>: nothing stops all electrons from taking the lowest spin orbital.</li>
            <li><strong>Pauli:</strong> at most one electron per spin orbital → two per spatial orbital.</li>
          </ul>
          <small>Model: \\(\\hat h=-\\tfrac12\\tfrac{\\dd^2}{\\dd x^2}+\\tfrac12x^2\\) (ω = 1), solved numerically; analytic \\(\\varepsilon_k=k+\\tfrac12\\).</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const x = api.num.linspace(-7, 7, 320), V = x.map((q) => 0.5 * q * q);
          const sol = api.num.schrodinger1D(x, V, 8);
          let N = 5, mode = 'H';
          const el = [...Array(16)].map((_, i) => ({ lev: 0, sl: 0.5, a: 0, spin: i % 2 ? -1 : 1 }));
          api.seg({ label: 'wavefunction', options: [{ value: 'H', label: 'Hartree product' }, { value: 'P', label: 'antisymmetric (Pauli)' }], value: mode, onChange: (v) => (mode = v) });
          api.slider({ label: 'N', min: 1, max: 16, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => (N = v) });
          const OUT = outer(api);
          api.raf((t, dt) => {
            const k = Math.min(1, dt * 4);
            const occ = []; // per electron target [level, slot 0..1]
            for (let i = 0; i < N; i++) occ.push(mode === 'H' ? [0, (i + 0.5) / N] : [i >> 1, i % 2 ? 0.68 : 0.32]);
            el.forEach((e, i) => { const on = i < N; e.a += ((on ? 1 : 0) - e.a) * k; if (on) { e.lev += (occ[i][0] - e.lev) * k; e.sl += (occ[i][1] - e.sl) * k; } });
            const { w, h } = c; bg(ctx, w, h);
            const pw = w * 0.6;
            const ax = D.draw.axes(ctx, { x: 60, y: 40, w: pw - 60, h: h - 110 }, { xmin: -5, xmax: 5, ymin: 0, ymax: 8.6, xticks: [-4, -2, 0, 2, 4], yticks: [0, 2, 4, 6, 8], xlabel: 'x (bohr)', ylabel: 'energy (Ha)' });
            ctx.save(); ctx.beginPath(); ctx.rect(60, 30, pw - 60, h - 100); ctx.clip();
            glow(ctx, x, V, ax, C.neg, 2.4);
            const nOcc = new Array(8).fill(0); for (let i = 0; i < N; i++) nOcc[occ[i][0]]++;
            for (let l = 0; l < 8; l++) {
              const E = sol.E[l], tp = Math.sqrt(2 * E), on = nOcc[l] > 0;
              ctx.strokeStyle = rgba(on ? C.fg : C.muted, on ? 0.7 : 0.35); ctx.beginPath(); ctx.moveTo(ax.sx(-tp - 0.6), ax.sy(E)); ctx.lineTo(ax.sx(tp + 0.6), ax.sy(E)); ctx.stroke();
              const ph = sol.psi[l], ys = ph.map((p) => E + 0.42 * p / 0.76);
              D.draw.path(ctx, x, ys, ax, { color: on ? SERIES[l % 4] : rgba(C.muted, 0.6), width: on ? 2.2 : 1.2 });
            }
            ctx.restore();
            // ladder
            const lx = pw + 40, lw = w - lx - 20;
            txt(ctx, 'occupation', lx, 30, { size: 14, color: C.muted });
            let viol = false;
            for (let l = 0; l < 8; l++) {
              const Y = ax.sy(sol.E[l]);
              let up = 0, dn = 0; for (let i = 0; i < N; i++) if (occ[i][0] === l) (el[i].spin > 0 ? up++ : dn++);
              const bad = up > 1 || dn > 1; viol = viol || bad;
              ctx.save(); if (bad) { ctx.shadowColor = C.hot; ctx.shadowBlur = 12; }
              ctx.strokeStyle = bad ? C.hot : C.line2; ctx.lineWidth = bad ? 2.5 : 1.5; ctx.beginPath(); ctx.moveTo(lx, Y); ctx.lineTo(lx + lw, Y); ctx.stroke(); ctx.restore();
              txt(ctx, 'ε' + sub(l + 1) + ' = ' + sol.E[l].toFixed(3), lx, Y + 18, { size: 13, color: C.fg2 });
              if (bad) txt(ctx, '✗ Pauli', lx + lw, Y + 18, { size: 14, color: C.hot, align: 'right' });
            }
            el.forEach((e) => {
              if (e.a < 0.02) return;
              const lv = Math.floor(e.lev), fr = e.lev - lv, E = sol.E[Math.min(7, lv)] + fr * ((sol.E[Math.min(7, lv + 1)] || 0) - sol.E[Math.min(7, lv)]);
              const X = lx + e.sl * lw, Y = ax.sy(E), col = e.spin > 0 ? C.pos : C.neg;
              ctx.save(); ctx.globalAlpha = e.a; ctx.shadowColor = col; ctx.shadowBlur = 10;
              D.draw.arrow(ctx, X, Y + 12 * e.spin, X, Y - 14 * e.spin, { color: col, width: 2.6, head: 8 });
              ctx.restore();
            });
            let E = 0, Ep = 0; for (let i = 0; i < N; i++) { E += sol.E[occ[i][0]]; Ep += sol.E[i >> 1]; }
            const terms = []; for (let i = 0; i < Math.min(N, 4); i++) terms.push(`φ${sub(occ[i][0] + 1)}${el[i].spin > 0 ? 'α' : 'β'}(x${sub(i + 1)})`);
            txt(ctx, 'Ψ = ' + terms.join(' ') + (N > 4 ? ' …' : ''), 60, h - 14, { size: 15, color: viol ? C.hot : C.fg });
            OUT(`<span><span class="tag">E = Σε<sub>i</sub></span> <b style="color:${viol ? 'var(--hot)' : 'var(--ok)'}">${E.toFixed(3)} Ha</b></span><span><span class="tag">with Pauli</span> <b>${Ep.toFixed(3)} Ha</b></span><span class="tag">${viol ? 'Hartree product puts same-spin electrons in one orbital — forbidden' : 'allowed: ≤ 1 electron per spin orbital'}</span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 3 */
      {
        title: 'Antisymmetry: the Slater determinant', ratio: 0.6,
        html: `
          <div class="eq">\\[ \\Psi_{\\rm HP}=\\chi_a(\\vx_1)\\chi_b(\\vx_2) \\]
          \\[ \\Psi_{\\rm SD}=\\frac{1}{\\sqrt2}\\begin{vmatrix}\\chi_a(\\vx_1)&\\chi_b(\\vx_1)\\\\ \\chi_a(\\vx_2)&\\chi_b(\\vx_2)\\end{vmatrix}=-\\Psi_{\\rm SD}(\\vx_2,\\vx_1) \\]</div>
          <ul>
            <li>N electrons: \\(\\Psi=\\frac{1}{\\sqrt{N!}}\\det[\\chi_j(\\vx_i)]\\) (Fock, 1930), orthonormal χ.</li>
            <li>Two identical columns → <span class="hot">determinant = 0</span>: Pauli exclusion follows.</li>
            <li>Same spin: probability vanishes on \\(x_1=x_2\\).</li>
          </ul>
          <small>Map: pair density \\(P(x_1,x_2)=\\sum_{\\sigma_1\\sigma_2}|\\Psi|^2\\) for two electrons in a box [0,1], \\(\\varphi_k=\\sqrt2\\sin k\\pi x\\). Drag on the map to move \\(x_1\\).</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, G = 110, hm = Heat(G, G);
          let mode = 'S', spin = 'same', a = 1, b = 2, x1s = 0.3, drag = false, flash = 0;
          const phi = (k, x) => Math.SQRT2 * Math.sin(k * Math.PI * x);
          function P(x1, x2) {
            const A = phi(a, x1) * phi(b, x2), B = phi(b, x1) * phi(a, x2);
            if (mode === 'H') return A * A;
            if (spin === 'same') return 0.5 * (A - B) * (A - B);
            return 0.5 * (A * A + B * B);
          }
          const cur = new Float32Array(G * G), tgt = new Float32Array(G * G);
          const gx = (i) => (i + 0.5) / G;
          function build() { for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) tgt[i * G + j] = P(gx(i), gx(j)); if (mode === 'S' && spin === 'same' && a === b) flash = 1; }
          build(); cur.set(tgt);
          const ctl = (o) => api.seg(Object.assign(o, { onChange: (v) => { o.set(v); build(); } }));
          ctl({ label: 'Ψ', options: [{ value: 'H', label: 'Hartree product' }, { value: 'S', label: 'Slater det.' }], value: mode, set: (v) => (mode = v) });
          ctl({ label: 'spins', options: [{ value: 'same', label: '↑↑' }, { value: 'opp', label: '↑↓' }], value: spin, set: (v) => (spin = v) });
          ctl({ label: 'a', options: [1, 2, 3], value: a, set: (v) => (a = v) });
          ctl({ label: 'b', options: [1, 2, 3], value: b, set: (v) => (b = v) });
          let geo = null;
          const setX = (e) => { if (!geo) return; const p = c.pointer(e); x1s = clamp((p.x - geo.bx) / geo.s, 0.005, 0.995); };
          c.cv.style.cursor = 'crosshair';
          c.cv.addEventListener('pointerdown', (e) => { drag = true; c.cv.setPointerCapture(e.pointerId); setX(e); });
          c.cv.addEventListener('pointermove', (e) => { if (drag) setX(e); });
          c.cv.addEventListener('pointerup', () => (drag = false));
          const OUT = outer(api), xs = api.num.linspace(0, 1, 201);
          api.raf((t, dt) => {
            const k = Math.min(1, dt * 5); for (let q = 0; q < cur.length; q++) cur[q] += (tgt[q] - cur[q]) * k;
            flash = Math.max(0, flash - dt * 0.5);
            const { w, h } = c; bg(ctx, w, h);
            const s = Math.min(h - 92, w * 0.55), bx = 58, by = 36; geo = { bx, s };
            hm.paint((i, j) => Math.pow(clamp(cur[i * G + j] / 4.2, 0, 1), 0.7), D.cmap.density);
            hm.draw(ctx, bx, by, s, s);
            const ax = D.draw.axes(ctx, { x: bx, y: by, w: s, h: s }, { xmin: 0, xmax: 1, ymin: 0, ymax: 1, grid: false, xticks: [0, 0.5, 1], yticks: [0, 0.5, 1], xlabel: 'x₁', ylabel: 'x₂' });
            ctx.save(); ctx.setLineDash([5, 6]); ctx.strokeStyle = rgba(C.fg, 0.5); ctx.beginPath(); ctx.moveTo(ax.sx(0), ax.sy(0)); ctx.lineTo(ax.sx(1), ax.sy(1)); ctx.stroke(); ctx.restore();
            ctx.save(); ctx.strokeStyle = C.violet; ctx.lineWidth = 2; ctx.shadowColor = C.violet; ctx.shadowBlur = 8; ctx.beginPath(); ctx.moveTo(ax.sx(x1s), ax.sy(0)); ctx.lineTo(ax.sx(x1s), ax.sy(1)); ctx.stroke(); ctx.restore();
            txt(ctx, 'P(x₁,x₂)', bx + s, by - 8, { size: 14, color: C.pos, align: 'right' });
            // symmetry test & norms
            let sym = 0, mx = 0, diag = 0, tot = 0;
            for (let i = 0; i < G; i++) for (let j = 0; j < G; j++) { const v = tgt[i * G + j]; mx = Math.max(mx, v); sym = Math.max(sym, Math.abs(v - tgt[j * G + i])); tot += v; }
            tot /= G * G; for (let i = 0; i < G; i++) diag += tgt[i * G + i]; diag /= G;
            // slice
            const rx = bx + s + 64, rw = w - rx - 18;
            const ptop = Math.max(4.5, mx * 1.18);
            const a2 = D.draw.axes(ctx, { x: rx, y: by + 20, w: rw, h: s * 0.62 }, { xmin: 0, xmax: 1, ymin: 0, ymax: ptop, xticks: [0, 0.5, 1], yticks: ptop > 9 ? [0, 5, 10] : [0, 2, 4, 6, 8].filter((q) => q < ptop), xlabel: 'x₂', ylabel: 'P(x₁ = ' + x1s.toFixed(2) + ', x₂)' });
            const sl = xs.map((q) => { const i = Math.min(G - 1, Math.floor(x1s * G)), j = Math.min(G - 1, Math.floor(q * G)); return cur[i * G + j]; });
            D.draw.path(ctx, xs, sl, a2, { width: 0, fill: rgba(C.violet, 0.2), base: 0 });
            glow(ctx, xs, sl, a2, C.violet, 2.4);
            ctx.save(); ctx.setLineDash([4, 4]); ctx.strokeStyle = rgba(C.fg, 0.6); ctx.beginPath(); ctx.moveTo(a2.sx(x1s), a2.sy(0)); ctx.lineTo(a2.sx(x1s), a2.sy(ptop)); ctx.stroke(); ctx.restore();
            txt(ctx, 'x₂ = x₁', a2.sx(x1s) + 6, a2.sy(ptop * 0.93), { size: 13, color: C.fg2 });
            const yy = by + s * 0.62 + 90;
            txt(ctx, sym < 1e-9 ? 'P(x₁,x₂) = P(x₂,x₁)  ✓' : 'P(x₁,x₂) ≠ P(x₂,x₁)  — electrons labelled', rx, yy, { size: 15, color: sym < 1e-9 ? C.ok : C.hot });
            txt(ctx, '∫P(x,x)dx = ' + diag.toFixed(3) + (diag < 1e-9 && mx > 0 ? '' : ''), rx, yy + 26, { size: 15, color: C.fg2 });
            if (flash > 0 || mx < 1e-9) {
              ctx.save(); ctx.globalAlpha = Math.max(flash, mx < 1e-9 ? 0.9 : 0); ctx.shadowColor = C.hot; ctx.shadowBlur = 20;
              txt(ctx, 'Ψ ≡ 0', bx + s / 2, by + s / 2 - 8, { size: 44, color: C.hot, align: 'center', font: 'display', weight: 600 });
              txt(ctx, 'two identical columns — forbidden (Pauli)', bx + s / 2, by + s / 2 + 26, { size: 16, color: C.hot, align: 'center' });
              ctx.restore();
            }
            OUT(`<span><span class="tag">∬P</span> <b>${tot.toFixed(3)}</b></span><span><span class="tag">orbitals</span> <b>φ${sub(a)}↑, φ${sub(b)}${spin === 'same' ? '↑' : '↓'}</b></span><span class="tag">${mode === 'H' ? 'Hartree product: not antisymmetric' : spin === 'same' ? 'same spin → exchange hole on the diagonal' : 'opposite spin → no hole (no correlation in HF)'}</span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 4 */
      {
        title: 'Exchange: the Fermi hole',
        html: `
          <ul>
            <li>Minimising E with a Slater determinant adds an <em>exchange</em> term to the effective potential (Hartree–Fock).</li>
            <li>Given an electron at x, same-spin electrons are pushed away:</li>
          </ul>
          <div class="eq" style="font-size:20px">\\[ h_x(x'|x)=-\\frac{|\\rho_\\sigma(x,x')|^2}{n_\\sigma(x)} \\]
          \\[ \\rho_\\sigma(x,x')=\\sum_{i}^{\\rm occ}\\varphi_i(x)\\varphi_i(x') \\]
          \\[ \\int h_x(x'|x)\\,\\dd x'=-1 \\]</div>
          <ul>
            <li>Exactly one electron is removed around x; \\(h_x(x|x)=-n_\\sigma(x)\\).</li>
            <li class="hot">Opposite spins: no hole in HF — Coulomb correlation is neglected.</li>
          </ul>
          <small>Model: closed-shell determinant, M electrons per spin in a 1D box of length 10 bohr.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, Lb = 10, NX = 301;
          const xs = api.num.linspace(0, Lb, NX), dx = xs[1] - xs[0];
          let M = 4, xr = 3, play = true;
          const phi = (k, x) => Math.sqrt(2 / Lb) * Math.sin((k * Math.PI * x) / Lb);
          const ns = new Float64Array(NX), cond = new Float64Array(NX), hole = new Float64Array(NX);
          function compute() {
            let nx0 = 0; for (let k = 1; k <= M; k++) nx0 += phi(k, xr) * phi(k, xr);
            for (let i = 0; i < NX; i++) {
              let n = 0, r = 0; for (let k = 1; k <= M; k++) { const p = phi(k, xs[i]); n += p * p; r += p * phi(k, xr); }
              ns[i] = n; hole[i] = nx0 > 1e-12 ? -(r * r) / nx0 : 0; cond[i] = n + hole[i];
            }
          }
          api.slider({ label: 'M (per spin)', min: 1, max: 8, step: 1, value: M, fmt: (v) => v.toFixed(0), onInput: (v) => (M = v) });
          const xsl = api.slider({ label: 'x (ref. electron)', min: 0.2, max: 9.8, step: 0.01, value: xr, fmt: (v) => v.toFixed(2), onInput: (v) => { xr = v; play = false; pb.textContent = 'animate'; } });
          const pb = api.button('pause', () => { play = !play; pb.textContent = play ? 'pause' : 'animate'; });
          const OUT = outer(api);
          let time = 0;
          api.raf((t, dt) => {
            if (play && !api.reduceMotion) { time += dt; xr = Lb / 2 + 0.44 * Lb * Math.sin(time * 0.45); }
            compute();
            const { w, h } = c; bg(ctx, w, h);
            let mx = 0; for (let i = 0; i < NX; i++) mx = Math.max(mx, ns[i]);
            const ax = D.draw.axes(ctx, { x: 66, y: 46, w: w - 100, h: h - 150 }, { xmin: 0, xmax: Lb, ymin: -mx * 1.05, ymax: mx * 1.35, xticks: [0, 2, 4, 6, 8, 10], yticks: 4, xlabel: "x' (bohr)", ylabel: 'electrons / bohr' });
            ctx.strokeStyle = C.line2; ctx.beginPath(); ctx.moveTo(ax.sx(0), ax.sy(0)); ctx.lineTo(ax.sx(Lb), ax.sy(0)); ctx.stroke();
            // hole
            D.draw.path(ctx, xs, hole, ax, { width: 0, fill: rgba(C.hot, 0.28), base: 0 });
            glow(ctx, xs, hole, ax, C.hot, 2);
            D.draw.path(ctx, xs, ns, ax, { color: rgba(C.pos, 0.75), width: 2, dash: [6, 5] });
            // the gap between n_σ and conditional
            D.draw.path(ctx, xs, cond, ax, { width: 0, fill: rgba(C.pos, 0.14), base: 0 });
            glow(ctx, xs, cond, ax, C.pos, 2.8);
            const nOff = ns.map((v) => v * 1.0);
            D.draw.path(ctx, xs, nOff, ax, { color: rgba(C.neg, 0.85), width: 1.6, dash: [2, 4] });
            // reference electron
            const X = ax.sx(xr);
            ctx.save(); ctx.strokeStyle = rgba(C.fg, 0.35); ctx.setLineDash([3, 5]); ctx.beginPath(); ctx.moveTo(X, ax.sy(mx * 1.3)); ctx.lineTo(X, ax.sy(-mx)); ctx.stroke(); ctx.restore();
            D.draw.dot(ctx, X, ax.sy(mx * 1.22), 8, C.pos, 3.5);
            D.draw.arrow(ctx, X + 16, ax.sy(mx * 1.22) + 10, X + 16, ax.sy(mx * 1.22) - 12, { color: C.pos, width: 2.2, head: 7 });
            // legend
            const ly = h - 52;
            [[C.pos, 'same-spin density seen by the electron at x: n_σ + h_x', false], [rgba(C.pos, 0.75), 'n_σ(x′) without the reference electron', true], [C.neg, 'opposite spin n_−σ(x′): unchanged in HF', true], [C.hot, 'Fermi (exchange) hole h_x', false]].forEach((L, i) => {
              const lx = 66 + (i % 2) * ((w - 100) / 2), yy = ly + Math.floor(i / 2) * 22;
              ctx.save(); ctx.strokeStyle = L[0]; ctx.lineWidth = 3; if (L[2]) ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(lx, yy - 5); ctx.lineTo(lx + 22, yy - 5); ctx.stroke(); ctx.restore();
              txt(ctx, L[1], lx + 30, yy, { size: 13, color: C.fg2 });
            });
            let I = 0; for (let i = 0; i < NX; i++) I += hole[i]; I = (I - 0.5 * (hole[0] + hole[NX - 1])) * dx;
            let nx0 = 0; for (let k = 1; k <= M; k++) nx0 += phi(k, xr) ** 2;
            if (play) { xsl.input.value = xr; xsl.input.style.setProperty('--p', ((xr - 0.2) / 9.6) * 100 + '%'); xsl.el.querySelector('output').textContent = xr.toFixed(2); }
            OUT(`<span><span class="tag">∫h<sub>x</sub> dx′</span> <b style="color:var(--ok)">${fm(I, 3)}</b></span><span><span class="tag">h<sub>x</sub>(x|x)</span> <b>${fm(-nx0, 3)}</b> = −n<sub>σ</sub>(x) <b>${fm(-nx0, 3)}</b></span><span><span class="tag">N</span> <b>${2 * M}</b></span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 5 */
      {
        title: 'Electron density of non-interacting electrons',
        html: `
          <div class="eq">\\[ n(\\vr)=N\\!\\int|\\Psi_{\\rm SD}|^2\\,\\dd\\sigma_1\\dd\\vx_2\\cdots\\dd\\vx_N=\\sum_{i=1}^{N}|\\chi_i(\\vx)|^2 \\]
          \\[ n(\\vr)=2\\sum_{i=1}^{N/2}|\\varphi_i(\\vr)|^2 \\]</div>
          <ul>
            <li>For a Slater determinant the density is simply the sum over <em>occupied orbitals</em>.</li>
            <li>Even N: every spatial orbital doubly occupied (↑↓).</li>
            <li>\\(\\int n\\,\\dd\\vr=N\\) because every \\(\\varphi_i\\) is normalised.</li>
          </ul>
          <small>Orbitals from \\(\\hat h=-\\tfrac12\\tfrac{\\dd^2}{\\dd x^2}+v(x)\\) solved numerically; odd N puts the last electron alone in the top orbital.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const x = api.num.linspace(-8, 8, 401), dx = x[1] - x[0];
          const pots = {
            harm: { label: 'harmonic', v: (q) => 0.5 * 0.36 * q * q },
            box: { label: 'box', v: (q) => (Math.abs(q) < 5 ? 0 : 30) },
            dw: { label: 'double well', v: (q) => 0.02 * (q * q - 16) * (q * q - 16) },
          };
          let N = 6, pk = 'harm', sol = null, V = null;
          const disp = new Float64Array(8);
          function solve() { V = x.map(pots[pk].v); sol = api.num.schrodinger1D(x, V, 8); }
          solve();
          api.seg({ label: 'v(x)', options: Object.keys(pots).map((k) => ({ value: k, label: pots[k].label })), value: pk, onChange: (v) => { pk = v; solve(); } });
          api.slider({ label: 'N', min: 1, max: 16, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => (N = v) });
          const OUT = outer(api);
          api.raf((t, dt) => {
            const occ = []; for (let i = 0; i < 8; i++) occ.push(clamp(N - 2 * i, 0, 2));
            for (let i = 0; i < 8; i++) disp[i] += (occ[i] - disp[i]) * Math.min(1, dt * 4);
            const { w, h } = c; bg(ctx, w, h);
            const pw = w * 0.7;
            const tot = new Float64Array(x.length);
            let mx = 0; const layers = [];
            for (let i = 0; i < 8; i++) { const base = Float64Array.from(tot); for (let j = 0; j < x.length; j++) tot[j] += disp[i] * sol.psi[i][j] * sol.psi[i][j]; layers.push([base, Float64Array.from(tot)]); }
            for (let j = 0; j < x.length; j++) mx = Math.max(mx, tot[j]);
            const ax = D.draw.axes(ctx, { x: 62, y: 40, w: pw - 62, h: h - 100 }, { xmin: -8, xmax: 8, ymin: 0, ymax: Math.max(0.3, mx * 1.2), xticks: [-8, -4, 0, 4, 8], yticks: 4, xlabel: 'x (bohr)', ylabel: 'n(x)' });
            for (let i = 7; i >= 0; i--) {
              if (disp[i] < 0.01) continue;
              const [b0, b1] = layers[i];
              ctx.beginPath();
              for (let j = 0; j < x.length; j++) { const px = ax.sx(x[j]), py = ax.sy(b1[j]); j ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
              for (let j = x.length - 1; j >= 0; j--) ctx.lineTo(ax.sx(x[j]), ax.sy(b0[j]));
              ctx.closePath(); ctx.fillStyle = rgba(SERIES[i % 4], 0.32); ctx.fill();
            }
            // potential (scaled, faint)
            let vmax = 0; V.forEach((q) => { if (q < 10) vmax = Math.max(vmax, q); });
            const vcap = vmax || 1, vs = V.map((q) => (vmax ? (q <= vcap ? (q / vcap) * mx * 1.1 : NaN) : q > 10 ? NaN : 0));
            D.draw.path(ctx, x, vs, ax, { color: rgba(C.neg, 0.35), width: 1.5, dash: [4, 5] });
            glow(ctx, x, tot, ax, C.fg, 2.6);
            // level ladder
            const lx = pw + 36, lw = w - lx - 18, emin = sol.E[0], emax = sol.E[7], ly0 = 50, ly1 = h - 70;
            const LY = (E) => ly1 - ((E - emin) / (emax - emin || 1)) * (ly1 - ly0);
            txt(ctx, 'orbitals', lx, 30, { size: 14, color: C.muted });
            for (let i = 0; i < 8; i++) {
              const Y = LY(sol.E[i]), on = occ[i] > 0;
              ctx.strokeStyle = on ? SERIES[i % 4] : C.line2; ctx.lineWidth = on ? 2.5 : 1.2; ctx.beginPath(); ctx.moveTo(lx, Y); ctx.lineTo(lx + lw * 0.55, Y); ctx.stroke(); ctx.lineWidth = 1;
              if (occ[i] >= 1) D.draw.arrow(ctx, lx + lw * 0.18, Y + 9, lx + lw * 0.18, Y - 11, { color: C.pos, width: 2, head: 6 });
              if (occ[i] >= 2) D.draw.arrow(ctx, lx + lw * 0.38, Y - 9, lx + lw * 0.38, Y + 11, { color: C.neg, width: 2, head: 6 });
              txt(ctx, sol.E[i].toFixed(2), lx + lw, Y + 5, { size: 13, color: on ? C.fg2 : C.muted, align: 'right' });
            }
            txt(ctx, 'ε (Ha)', lx + lw, ly1 + 26, { size: 13, color: C.muted, align: 'right' });
            let I = 0; for (let j = 0; j < x.length; j++) I += tot[j]; I = (I - 0.5 * (tot[0] + tot[x.length - 1])) * dx;
            let E = 0; for (let i = 0; i < 8; i++) E += occ[i] * sol.E[i];
            OUT(`<span><span class="tag">∫n dx</span> <b>${I.toFixed(3)}</b> = N = <b>${N}</b></span><span><span class="tag">occupied orbitals</span> <b>${Math.ceil(N / 2)}</b></span><span><span class="tag">Σ ε<sub>i</sub></span> <b>${E.toFixed(3)} Ha</b></span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 6 */
      {
        title: 'Electronic correlation', ratio: 0.52,
        html: `
          <ul>
            <li>HF includes <span class="pos">exchange</span> (parallel spins) but neglects the <span class="hot">Coulomb correlation</span> of electron positions.</li>
          </ul>
          <div class="eq">\\[ E_c = E_{\\rm exact}-E_{\\rm HF}\\;<\\;0 \\]</div>
          <ul>
            <li>Exact Ψ(x₁,x₂) has a <em>Coulomb hole</em> on \\(x_1=x_2\\); HF \\(\\varphi(x_1)\\varphi(x_2)\\) has none.</li>
            <li>Stretching the bond (R ↑) makes the error grow strongly.</li>
            <li>HF (and Hartree) were also very expensive in practice.</li>
          </ul>
          <small>1D two-electron singlet model (soft-Coulomb). Exact: imaginary-time relaxation on a 64² grid. HF: self-consistent \\([-\\tfrac12\\partial^2+v+v_H]\\varphi=\\varepsilon\\varphi\\), \\(E_{\\rm HF}=2\\varepsilon-J\\).</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const S = TwoE(64, 7), n = S.n, h1 = Heat(n, n), h2 = Heat(n, n), h3 = Heat(n, n);
          let R = 1.5, hf = null, conv = false, en = null;
          function setR() { S.setV(vMol(R)); hf = hartreeFock(S); conv = false; S.dE = 1; }
          S.setV(vMol(R)); S.reset(); S.step(400); setR(); en = S.energies();
          api.slider({ label: 'R (bohr)', min: 0, max: 7, step: 0.1, value: R, fmt: (v) => v.toFixed(1), onInput: (v) => { R = v; setR(); } });
          const OUT = outer(api);
          api.raf(() => {
            if (!conv) { S.step(api.reduceMotion ? 120 : 30); en = S.energies(); if (S.dE < 2e-9) conv = true; }
            const { w, h } = c; bg(ctx, w, h);
            const psi = S.psi(), phi = hf.phi;
            let m1 = 0, m2 = 0, md = 0;
            const Ph = (i, j) => phi[i] * phi[i] * phi[j] * phi[j];
            for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const a = psi[i * n + j] ** 2, b = Ph(i, j); m1 = Math.max(m1, a); m2 = Math.max(m2, b); md = Math.max(md, Math.abs(a - b)); }
            const mm = Math.max(m1, m2);
            h1.paint((i, j) => Math.pow(psi[i * n + j] ** 2 / mm, 0.8), D.cmap.density);
            h2.paint((i, j) => Math.pow(Ph(i, j) / mm, 0.8), D.cmap.density);
            h3.paint((i, j) => (psi[i * n + j] ** 2 - Ph(i, j)) / (md || 1), D.cmap.phase);
            const q = Math.min((w - 60 - 2 * 34) / 3, h - 230), y0 = 40;
            [[h1, 'exact |Ψ|²', C.pos], [h2, 'HF |φ(x₁)φ(x₂)|²', C.neg], [h3, 'exact − HF', C.violet]].forEach((H, k) => {
              const X = 50 + k * (q + 34);
              H[0].draw(ctx, X, y0, q, q);
              ctx.strokeStyle = C.line2; ctx.strokeRect(X + 0.5, y0 + 0.5, q, q);
              ctx.save(); ctx.setLineDash([4, 5]); ctx.strokeStyle = rgba(C.fg, 0.4); ctx.beginPath(); ctx.moveTo(X, y0 + q); ctx.lineTo(X + q, y0); ctx.stroke(); ctx.restore();
              txt(ctx, H[1], X, y0 - 10, { size: 14, color: H[2] });
            });
            txt(ctx, 'x₁ →', 50 + q, y0 + q + 18, { size: 13, color: C.muted, align: 'right' });
            txt(ctx, 'x₂ ↑', 46, y0 + 12, { size: 13, color: C.muted, align: 'right' });
            txt(ctx, 'teal = HF too large on x₁ = x₂ → Coulomb hole missing', 50 + 2 * (q + 34) + q, y0 + q + 18, { size: 13, color: C.neg, align: 'right' });
            // energy line
            const ly = y0 + q + 80, lx = 80, lw = w - 160;
            const E1 = en.E, E2 = hf.E, lo = Math.min(E1, E2) - 0.08, hi = Math.max(E1, E2) + 0.08;
            const X = (E) => lx + ((E - lo) / (hi - lo)) * lw;
            ctx.strokeStyle = C.line2; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(lx, ly); ctx.lineTo(lx + lw, ly); ctx.stroke(); ctx.lineWidth = 1;
            D.draw.niceTicks(lo, hi, 5).forEach((v) => { ctx.fillStyle = C.muted; ctx.fillRect(X(v), ly - 4, 1, 8); txt(ctx, fm(v, 2), X(v), ly + 22, { size: 13, color: C.muted, align: 'center' }); });
            txt(ctx, 'E (Ha)', lx + lw + 8, ly + 5, { size: 13, color: C.muted });
            ctx.save(); ctx.fillStyle = rgba(C.hot, 0.25); ctx.fillRect(Math.min(X(E1), X(E2)), ly - 18, Math.abs(X(E2) - X(E1)), 36); ctx.restore();
            D.draw.dot(ctx, X(E1), ly, 8, conv ? C.ok : C.pos, 3); D.draw.dot(ctx, X(E2), ly, 8, C.neg, 3);
            txt(ctx, 'exact', X(E1), ly - 26, { size: 14, color: conv ? C.ok : C.pos, align: 'center' });
            txt(ctx, 'HF', X(E2), ly - 26, { size: 14, color: C.neg, align: 'center' });
            txt(ctx, 'E_c = ' + fm(E1 - E2, 4) + ' Ha', (X(E1) + X(E2)) / 2, ly + 48, { size: 16, color: C.hot, align: 'center' });
            OUT(`<span><span class="tag">E<sub>exact</sub></span> <b>${fm(E1, 4)}</b></span><span><span class="tag">E<sub>HF</sub></span> <b>${fm(E2, 4)}</b></span><span><span class="tag">E<sub>c</sub></span> <b style="color:var(--hot)">${fm(E1 - E2, 4)} Ha</b></span><span class="tag">${conv ? 'exact Ψ converged ✓' : 'relaxing exact Ψ…'}</span>`);
          });
        },
      },
    ],
  });
})();
