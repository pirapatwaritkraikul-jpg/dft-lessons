/* Chapter 3 — Born–Oppenheimer Approximation
 * Slides: many-body H & BO freeze (H2O) · Dirac 1929 + cost scaling · BO time scales (H2 Morse) ·
 *         electronic Hamiltonian & spin · properties of wavefunctions / antisymmetry · Bloch's theorem preview (fcc Au) */
(function () {
  'use strict';
  const R = String.raw;
  const SUBS = '₀₁₂₃₄₅₆₇₈₉';
  const subn = (n) => String(n).replace(/\d/g, (d) => SUBS[+d]);
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const ease = (x) => x * x * (3 - 2 * x);

  (function () {
    if (document.getElementById('c03-style')) return;
    const s = document.createElement('style'); s.id = 'c03-style';
    s.textContent = `
.c03-sm{gap:6px!important}.c03-sm li{font-size:19px;line-height:1.4}
.c03-p{font-size:19px!important;line-height:1.45!important}
.c03-eqs{display:flex;flex-direction:column;gap:10px}.c03-eqs .eq{font-size:18px;padding:9px 14px}
.c03-quote{position:relative;font-family:var(--f-display);font-size:23px;line-height:1.45;color:var(--fg);padding:18px 22px 18px 54px;border-radius:12px;
 background:linear-gradient(135deg,rgba(255,179,71,.08),rgba(63,208,201,.05));border:1px solid var(--line)}
.c03-quote::before{content:"\\201C";position:absolute;left:14px;top:-6px;font-size:84px;color:var(--pos);opacity:.8;font-family:Georgia,serif}
.c03-quote span{display:block;margin-top:10px;font-family:var(--f-mono);font-size:14px;color:var(--muted)}
.c03-props{gap:4px!important}.c03-props li{font-size:18px;line-height:1.35}
`;
    document.head.appendChild(s);
  })();

  function sub(api, css) { const d = document.createElement('div'); d.style.cssText = 'position:absolute;' + css; api.viz.appendChild(d); return d; }
  function hud(parent, l, r) { const h = document.createElement('div'); h.className = 'hud'; h.innerHTML = '<span>' + (l || '') + '</span><span>' + (r || '') + '</span>'; parent.appendChild(h); return h; }
  function rrect(ctx, x, y, w, h, r) { r = Math.min(r, w / 2, h / 2); ctx.beginPath(); ctx.moveTo(x + r, y); ctx.arcTo(x + w, y, x + w, y + h, r); ctx.arcTo(x + w, y + h, x, y + h, r); ctx.arcTo(x, y + h, x, y, r); ctx.arcTo(x, y, x + w, y, r); ctx.closePath(); }
  function clipBox(ctx, b) { ctx.save(); ctx.beginPath(); ctx.rect(b.x, b.y - 1, b.w, b.h + 2); ctx.clip(); }

  /* ======================================================================
     1. Systems of many interacting particles → Born–Oppenheimer (H2O)
     ====================================================================== */
  const boSlide = {
    title: 'Many particles → Born–Oppenheimer',
    layout: 'wide',
    html: R`
<p class="c03-p" style="font-size:18px!important">Nuclei + electrons, atomic units:</p>
<div class="eq" style="font-size:16px">\[ \begin{aligned}\Hop=&\underbrace{-\sum_I\frac{\nabla_I^2}{2M_I}}_{\color{#ff5d7a}{\hat T_n}}\underbrace{-\sum_i\frac{\nabla_i^2}{2}}_{\color{#ffb347}{\hat T_e}}\underbrace{-\sum_{i,I}\frac{Z_I}{|\vr_i-\vR_I|}}_{\color{#3fd0c9}{\hat V_{ne}}}\\&\underbrace{+\sum_{i<j}\frac{1}{|\vr_i-\vr_j|}}_{\color{#a48bff}{\hat V_{ee}}}\underbrace{+\sum_{I<J}\frac{Z_IZ_J}{|\vR_I-\vR_J|}}_{\color{#7ee08a}{\hat V_{nn}}}\end{aligned} \]</div>
<p class="c03-p" style="font-size:18px!important">\(\Psi(\vr_1..\vr_N,\vR_1..\vR_M)\): far too many degrees of freedom.</p>
<p class="c03-p step" style="font-size:18px!important"><strong>BO:</strong> nuclei are ~10³–10⁵× heavier → frozen. <span class="hot">\(\hat T_n\)</span> is separated out, <span class="ok">\(V_{nn}\)</span> becomes a constant.</p>
<div class="eq step" style="font-size:17px">\[ \Hop_{\text{el}}=\hat T_e+\hat V_{ne}+\hat V_{ee},\qquad E_{\text{tot}}=E_{\text{el}}+V_{nn} \]</div>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas(), rng = api.num.rng(13);
      const dOH = 1.81, half = ((104.5 / 2) * Math.PI) / 180, Z = [8, 1, 1];
      let bo = 0, boT = 0, tn = 0;
      const sg = api.seg({ options: [{ value: 0, label: 'full problem' }, { value: 1, label: 'Born–Oppenheimer' }], value: 0, onChange: (v) => { boT = v; } });
      api.onStep((n) => { boT = n >= 1 ? 1 : 0; sg.set(boT, true); });
      const nuc = (tt) => {
        const s = 0.16 * Math.sin(2 * Math.PI * 0.55 * tt), b = 0.1 * Math.sin(2 * Math.PI * 0.37 * tt + 1), as = 0.12 * Math.sin(2 * Math.PI * 0.62 * tt + 2);
        const O = [0, -0.55];
        const H1 = [O[0] - (dOH + s + as) * Math.sin(half + b), O[1] + (dOH + s + as) * Math.cos(half + b)];
        const H2 = [O[0] + (dOH + s - as) * Math.sin(half + b), O[1] + (dOH + s - as) * Math.cos(half + b)];
        const b1 = [-dOH * Math.sin(half), O[1] + dOH * Math.cos(half)], b2 = [dOH * Math.sin(half), b1[1]];
        const dx = -((H1[0] - b1[0]) + (H2[0] - b2[0])) / 16, dy = -((H1[1] - b1[1]) + (H2[1] - b2[1])) / 16;
        return [[O[0] + dx, O[1] + dy], H1, H2];
      };
      const g = (x, y, p, s) => { const dx = x - p[0], dy = y - p[1]; return Math.exp(-(dx * dx + dy * dy) / (2 * s * s)) / (2 * Math.PI * s * s); };
      const rho = (x, y, N) => 2 * g(x, y, N[0], 0.22) + 4 * g(x, y, N[0], 0.75) + 2 * g(x, y, N[1], 0.5) + 2 * g(x, y, N[2], 0.5);
      const Vnn = (N) => { let v = 0; for (let i = 0; i < 3; i++) for (let j = i + 1; j < 3; j++) v += (Z[i] * Z[j]) / Math.hypot(N[i][0] - N[j][0], N[i][1] - N[j][1]); return v; };
      let N = nuc(0);
      const W = []; for (let i = 0; i < 10; i++) { const k = i < 6 ? 0 : i < 8 ? 1 : 2; W.push({ x: N[k][0] + 0.4 * rng.gauss(), y: N[k][1] + 0.4 * rng.gauss() }); }
      const GX = 140, GY = 92, off = document.createElement('canvas'); off.width = GX; off.height = GY;
      const octx = off.getContext('2d'), img = octx.createImageData(GX, GY);
      const X0 = -4.2, X1 = 4.2, Y0 = -2.7, Y1 = 2.9;
      let dirty = true, frame = 0, vnnHist = [];
      api.raf((t, dt) => {
        frame++;
        bo += (boT - bo) * Math.min(1, dt * 3);
        const move = api.reduceMotion ? 0 : 1 - bo;
        if (move > 0.002) { tn += dt * move; N = nuc(tn); dirty = true; }
        // electrons: fast Metropolis sampling of the (instantaneous) density
        const steps = api.reduceMotion ? 1 : 5;
        for (let s = 0; s < steps; s++) for (const p of W) { const nx = p.x + 0.3 * rng.gauss(), ny = p.y + 0.3 * rng.gauss(); if (rng() * rho(p.x, p.y, N) < rho(nx, ny, N)) { p.x = nx; p.y = ny; } }
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const S = Math.min((w - 60) / (X1 - X0), (h - 170) / (Y1 - Y0)), cx = w / 2, cy = 112 + ((h - 170) / 2) - ((Y0 + Y1) / 2) * S;
        const P = (p) => [cx + p[0] * S, cy + p[1] * S];
        if (dirty) {
          const d = img.data; let mx = 0; const tmp = new Float32Array(GX * GY);
          for (let j = 0; j < GY; j++) for (let i = 0; i < GX; i++) { const v = rho(X0 + ((i + 0.5) / GX) * (X1 - X0), Y0 + ((j + 0.5) / GY) * (Y1 - Y0), N); tmp[j * GX + i] = v; if (v > mx) mx = v; }
          for (let k = 0; k < tmp.length; k++) { const cc = api.cmap.density(Math.pow(tmp[k] / mx, 0.38) * 0.9); d[4 * k] = cc[0]; d[4 * k + 1] = cc[1]; d[4 * k + 2] = cc[2]; d[4 * k + 3] = 255; }
          octx.putImageData(img, 0, 0); dirty = false;
        }
        const tl = P([X0, Y0]), br = P([X1, Y1]);
        ctx.save(); rrect(ctx, tl[0], tl[1], br[0] - tl[0], br[1] - tl[1], 14); ctx.clip(); ctx.imageSmoothingEnabled = true; ctx.globalAlpha = 0.85; ctx.drawImage(off, tl[0], tl[1], br[0] - tl[0], br[1] - tl[1]); ctx.restore();
        // nuclei
        N.forEach((p, k) => {
          const q = P(p), r = k ? 9 : 14;
          draw.dot(ctx, q[0], q[1], r, col.pos, 2.6);
          draw.text(ctx, k ? 'H' : 'O', q[0], q[1] + 5, { size: 14, color: col.ink, align: 'center', weight: 600 });
          if (bo > 0.05) { ctx.strokeStyle = rgba(col.ok, bo); ctx.setLineDash([4, 4]); ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(q[0], q[1], r + 9, 0, 7); ctx.stroke(); ctx.setLineDash([]); }
        });
        if (bo > 0.5) draw.text(ctx, 'nuclei frozen at R_I (parameters)', P(N[0])[0], P(N[0])[1] - 34, { size: 13, color: col.ok, align: 'center' });
        W.forEach((p) => { const q = P([p.x, p.y]); draw.dot(ctx, q[0], q[1], 4.2, col.neg, 3.4); });
        // term chips
        const v = Vnn(N); vnnHist.push(v); if (vnnHist.length > 60) vnnHist.shift();
        const chips = [['T̂n', 'nuclear kinetic', col.hot], ['T̂e', 'electron kinetic', col.pos], ['V̂ne', 'e–n attraction', col.neg], ['V̂ee', 'e–e repulsion', col.violet], ['V̂nn', bo > 0.5 ? `const = ${v.toFixed(2)} Ha` : `${v.toFixed(2)} Ha`, col.ok]];
        const cw = (w - 40) / 5;
        chips.forEach(([a, b, cc], k) => {
          let x = 20 + k * cw, al = 1;
          if (k === 0) { x += bo * 26; al = 1 - 0.75 * bo; }
          ctx.globalAlpha = al;
          rrect(ctx, x + 4, 14, cw - 8, 54, 10); ctx.fillStyle = rgba(cc, k === 4 && bo > 0.5 ? 0.22 : 0.1); ctx.fill(); ctx.strokeStyle = rgba(cc, 0.7); ctx.lineWidth = 1.2; ctx.stroke();
          draw.text(ctx, a, x + cw / 2, 38, { size: 17, color: cc, align: 'center', weight: 500 });
          draw.text(ctx, b, x + cw / 2, 58, { size: 13, color: col.fg2, align: 'center' });
          if (k === 0 && bo > 0.02) { ctx.strokeStyle = col.hot; ctx.lineWidth = 2.5; ctx.beginPath(); ctx.moveTo(x + 10, 42); ctx.lineTo(x + 10 + (cw - 20) * bo, 34); ctx.stroke(); }
          ctx.globalAlpha = 1;
        });
        if (bo > 0.05) draw.text(ctx, 'separated out', 20 + 26 + cw / 2, 88, { size: 13, color: rgba(col.hot, bo), align: 'center' });
        // V_nn trace: fluctuates while nuclei move, flat once frozen
        const tx = 20 + 4 * cw + 8, tw = cw - 16, ty = 76, th = 26;
        let a0 = Math.min(...vnnHist), a1 = Math.max(...vnnHist); if (a1 - a0 < 0.05) { a0 -= 0.025; a1 += 0.025; }
        ctx.strokeStyle = rgba(col.ok, 0.85); ctx.lineWidth = 1.5; ctx.beginPath();
        vnnHist.forEach((q, i) => { const X = tx + (i / 59) * tw, Y = ty + th - ((q - a0) / (a1 - a0)) * th; i ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); }); ctx.stroke();
        if (frame % 6 === 0) {
          api.out(bo < 0.5
            ? `<span><span class="tag">Ψ(r₁…r₁₀, R₁…R₃):</span> <b style="color:var(--hot)">39</b> <span class="tag">coordinates</span></span><span><span class="tag">V<sub>nn</sub> = Σ Z<sub>I</sub>Z<sub>J</sub>/|R<sub>I</sub>−R<sub>J</sub>| =</span> <b>${v.toFixed(3)} Ha</b> <span class="tag">(changing)</span></span>`
            : `<span><span class="tag">Ψ<sub>el</sub>(r₁…r₁₀; {R}):</span> <b style="color:var(--ok)">30</b> <span class="tag">coordinates</span></span><span><span class="tag">V<sub>nn</sub> =</span> <b>${v.toFixed(3)} Ha</b> <span class="tag">(constant)</span></span><span><span class="tag">Ĥ<sub>el</sub> terms: kinetic</span> <b>10</b> <span class="tag">e–n</span> <b>30</b> <span class="tag">e–e</span> <b>45</b></span>`);
        }
        draw.text(ctx, 'H₂O · schematic electron density, 10 electrons sampled from it · nuclear motion exaggerated', w - 14, h - 12, { size: 13, color: col.muted, align: 'right' });
      });
    },
  };

  /* ======================================================================
     2. Dirac 1929 — and why approximate methods are needed
     ====================================================================== */
  function log10Binom(n, k) { let s = 0; for (let i = 1; i <= k; i++) s += Math.log10(n - k + i) - Math.log10(i); return s; }
  const diracSlide = {
    title: 'Dirac, 1929',
    html: R`
<div class="c03-quote">The underlying physical laws necessary for the mathematical theory of a large part of physics and the whole of chemistry are thus completely known, and the difficulty is only that the exact application of these laws leads to equations much too complicated to be soluble.<span>— P. A. M. Dirac, Proc. R. Soc. Lond. A 123, 714 (1929)</span></div>
<p class="c03-p">It therefore becomes desirable that <span class="pos">approximate practical methods</span> of applying quantum mechanics be developed, which explain the main features of complex atomic systems without too much computation.</p>
<small>Plot: schematic cost scaling with N electrons (prefactors set to 1).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let lgN = 1.3;
      const methods = [
        ['exact (full CI) ∝ C(2N, N)', (n) => log10Binom(2 * n, n), col.hot],
        ['CCSD(T) ∝ N⁷', (n) => 7 * Math.log10(n), col.violet],
        ['Hartree–Fock ∝ N⁴', (n) => 4 * Math.log10(n), col.neg],
        ['Kohn–Sham DFT ∝ N³', (n) => 3 * Math.log10(n), col.pos],
        ['linear scaling ∝ N', (n) => Math.log10(n), col.ok],
      ];
      const LIMIT = Math.log10(1e18 * 86400);
      api.slider({ label: 'N (electrons)', min: 0.3, max: 3, step: 0.01, value: lgN, fmt: (v) => String(Math.round(Math.pow(10, v))), onInput: (v) => { lgN = v; } });
      let frame = 0;
      api.raf((t) => {
        frame++;
        const prog = api.reduceMotion ? 1 : clamp(t / 1.8, 0, 1);
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 76, y: 44, w: w - 106, h: h - 104 };
        const ax = draw.axes(ctx, box, { xmin: 0.3, xmax: 3, ymin: 0, ymax: 40, xticks: [1, 2, 3], fmtX: (v) => String(Math.round(Math.pow(10, v))), yticks: [0, 10, 20, 30, 40], fmtY: (v) => '10^' + v, xlabel: 'N electrons (log)', ylabel: 'operations (schematic)' });
        ctx.fillStyle = rgba(col.hot, 0.06); ctx.fillRect(box.x, box.y, box.w, ax.sy(LIMIT) - box.y);
        ctx.strokeStyle = rgba(col.hot, 0.8); ctx.setLineDash([6, 5]); ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(box.x, ax.sy(LIMIT)); ctx.lineTo(box.x + box.w, ax.sy(LIMIT)); ctx.stroke(); ctx.setLineDash([]);
        draw.text(ctx, '≈ 1 day on an exascale computer (10¹⁸ op/s)', box.x + box.w - 6, ax.sy(LIMIT) - 8, { size: 13, color: col.hot, align: 'right' });
        const lgEnd = 0.3 + (3 - 0.3) * prog;
        clipBox(ctx, box);
        methods.forEach(([name, f, cc]) => {
          const xs = [], ys = [];
          for (let lg = 0.3; lg <= lgEnd + 1e-9; lg += 0.01) { xs.push(lg); ys.push(f(Math.max(1, Math.round(Math.pow(10, lg))))); }
          draw.path(ctx, xs, ys, ax, { color: cc, width: 2.6 });
        });
        ctx.restore();
        // labels at right / where curves leave the plot
        methods.forEach(([name, f, cc], k) => {
          let lgL = 3; while (lgL > 0.35 && f(Math.round(Math.pow(10, lgL))) > 38) lgL -= 0.01;
          const y = ax.sy(Math.min(38, f(Math.round(Math.pow(10, lgL)))));
          draw.text(ctx, name, ax.sx(lgL) - 6, y - 8 + (k === 3 ? 34 : k === 2 ? -4 : 0), { size: 13, color: cc, align: 'right' });
        });
        const N = Math.round(Math.pow(10, lgN));
        ctx.strokeStyle = rgba(col.fg, 0.4); ctx.beginPath(); ctx.moveTo(ax.sx(lgN), box.y); ctx.lineTo(ax.sx(lgN), box.y + box.h); ctx.stroke();
        const vals = methods.map(([n, f, cc]) => { const v = f(N); if (v <= 40) draw.dot(ctx, ax.sx(lgN), ax.sy(v), 5.5, cc, 3); return v; });
        if (frame % 6 === 0) api.out(`<span><span class="tag">N =</span> <b>${N}</b></span>` + methods.map(([n, f, cc], k) => `<span><span class="tag">${n.split(' ∝')[0]}</span> <b style="color:${vals[k] > LIMIT ? 'var(--hot)' : 'var(--fg)'}">10<sup>${vals[k].toFixed(0)}</sup></b></span>`).join(''));
      });
    },
  };

  /* ======================================================================
     3. BO physics — H2 on a Morse curve, electrons follow (almost) instantly
     ====================================================================== */
  const bohSlide = {
    title: 'Why the nuclei can be frozen',
    layout: 'wide',
    html: R`
<ul class="c03-sm">
  <li>Nuclei move much more slowly than electrons: \(m_p/m_e\approx 1836\).</li>
  <li>Electrons equilibrate <em>instantaneously</em> at each nuclear position → solve for the electrons with the nuclei fixed.</li>
</ul>
<div class="c03-eqs">
<div class="eq"><div class="eq-label">H₂ potential-energy curve (Morse model)</div>
\[ E(R)=D_e\big(1-e^{-a(R-R_e)}\big)^2-D_e \]</div>
<div class="eq">\[ \omega=a\sqrt{2D_e/\mu},\;\; \mu=\tfrac{M}{2},\qquad \frac{\tau_{\text{nuc}}}{\tau_{\text{el}}}\sim\sqrt{\frac{M}{m_e}} \]</div>
</div>
<small>H₂ ≈ D<sub>e</sub> 0.174 Ha, R<sub>e</sub> 1.40 bohr, a 1.03 bohr⁻¹. Electron cloud follows with relaxation time τ<sub>el</sub> = 5 a.u. (schematic). Levels: Morse \(E_v=\omega(v+\tfrac12)-\omega^2(v+\tfrac12)^2/4D_e\).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const De = 0.174, Re = 1.4, aM = 1.03, tauE = 5;
      const E = (r) => De * (1 - Math.exp(-aM * (r - Re))) ** 2 - De;
      const dE = (r) => { const e = Math.exp(-aM * (r - Re)); return 2 * De * aM * (1 - e) * e; };
      let lgM = Math.log10(1836), Ev = 0.05, Rn = Re, vR = 0, c1 = -Re / 2, c2 = Re / 2;
      const mu = () => Math.pow(10, lgM) / 2, omega = () => aM * Math.sqrt((2 * De) / mu());
      const reset = () => { Rn = Re; vR = Math.sqrt((2 * Ev) / mu()); c1 = -Re / 2; c2 = Re / 2; };
      api.slider({ label: 'M / mₑ', min: 0, max: Math.log10(1836), step: 0.01, value: lgM, fmt: (v) => String(Math.round(Math.pow(10, v))), onInput: (v) => { lgM = v; reset(); } });
      api.slider({ label: 'E_vib (Ha)', min: 0.01, max: 0.15, step: 0.005, value: Ev, fmt: (v) => v.toFixed(3), onInput: (v) => { Ev = v; reset(); } });
      reset();
      const GX = 180, GY = 54, off = document.createElement('canvas'); off.width = GX; off.height = GY;
      const octx = off.getContext('2d'), img = octx.createImageData(GX, GY);
      const X0 = -4.2, X1 = 4.2, Y0 = -1.26, Y1 = 1.26;
      let frame = 0, lag = 0;
      api.raf((t, dt) => {
        frame++;
        const w0 = omega(), Tv = (2 * Math.PI) / w0, rate = (Tv / 2.6) * (api.reduceMotion ? 0.2 : 1);
        let tau = dt * rate; const hstep = Tv / 400; let nsub = Math.ceil(tau / hstep); const hh = tau / Math.max(1, nsub);
        for (let s = 0; s < nsub; s++) {
          const m = mu(); vR += (-dE(Rn) / m) * hh * 0.5; Rn += vR * hh; vR += (-dE(Rn) / m) * hh * 0.5;
          const k = 1 - Math.exp(-hh / tauE); c1 += (-Rn / 2 - c1) * k; c2 += (Rn / 2 - c2) * k;
        }
        lag = Math.max(Math.abs(c1 + Rn / 2), Math.abs(c2 - Rn / 2));
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        // molecule: density of two 1s-like clouds centred where the electrons *are*
        const d = img.data; let mx = 0; const tmp = new Float32Array(GX * GY);
        for (let j = 0; j < GY; j++) for (let i = 0; i < GX; i++) { const x = X0 + ((i + 0.5) / GX) * (X1 - X0), y = Y0 + ((j + 0.5) / GY) * (Y1 - Y0); const v = Math.exp(-2 * Math.hypot(x - c1, y)) + Math.exp(-2 * Math.hypot(x - c2, y)); tmp[j * GX + i] = v; if (v > mx) mx = v; }
        for (let k = 0; k < tmp.length; k++) { const cc = api.cmap.density(Math.pow(tmp[k] / mx, 0.5) * 0.92); d[4 * k] = cc[0]; d[4 * k + 1] = cc[1]; d[4 * k + 2] = cc[2]; d[4 * k + 3] = 255; }
        octx.putImageData(img, 0, 0);
        const mw = w - 60, mh = (mw * (Y1 - Y0)) / (X1 - X0), mx0 = 30, my0 = 30, mscale = mw / (X1 - X0);
        ctx.save(); rrect(ctx, mx0, my0, mw, mh, 12); ctx.clip(); ctx.imageSmoothingEnabled = true; ctx.drawImage(off, mx0, my0, mw, mh); ctx.restore();
        const nx = (x) => mx0 + (x - X0) * mscale, ny = my0 + mh / 2;
        [-Rn / 2, Rn / 2].forEach((x) => draw.dot(ctx, nx(x), ny, 7, col.hot, 3));
        draw.text(ctx, 'nuclei (dots) · electron cloud (density)', mx0 + 10, my0 + mh - 10, { size: 13, color: col.fg2 });
        if (lag > 0.05) draw.text(ctx, `cloud lags by ${lag.toFixed(2)} bohr — BO breaks down`, mx0 + mw - 10, my0 + 22, { size: 14, color: col.hot, align: 'right', weight: 500 });
        else draw.text(ctx, 'cloud follows the nuclei instantly', mx0 + mw - 10, my0 + 22, { size: 14, color: col.ok, align: 'right', weight: 500 });
        // E(R)
        const box = { x: 80, y: my0 + mh + 60, w: w - 110, h: h - (my0 + mh + 60) - 56 };
        const ax = draw.axes(ctx, box, { xmin: 0.5, xmax: 5, ymin: -0.2, ymax: 0.1, yticks: [-0.2, -0.1, 0, 0.1], xlabel: 'R (bohr)', ylabel: 'E(R) (Ha)' });
        const Rs = api.num.linspace(0.5, 5, 300);
        clipBox(ctx, box);
        // Morse vibrational levels
        let nlev = 0;
        for (let v = 0; v < 60; v++) { const q = v + 0.5, Evv = w0 * q - (w0 * w0 * q * q) / (4 * De); if (w0 * q >= 2 * De || Evv >= De) break; nlev++; const y = ax.sy(Evv - De); const xl = Re - Math.log(1 + Math.sqrt(Evv / De)) / aM, xr = Re - Math.log(1 - Math.sqrt(Evv / De)) / aM; ctx.strokeStyle = rgba(col.violet, 0.45); ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(ax.sx(xl), y); ctx.lineTo(ax.sx(Math.min(5, xr)), y); ctx.stroke(); }
        draw.path(ctx, Rs, Float64Array.from(Rs, E), ax, { color: col.pos, width: 3 });
        const Etot = Ev - De; ctx.strokeStyle = rgba(col.fg, 0.4); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(box.x, ax.sy(Etot)); ctx.lineTo(box.x + box.w, ax.sy(Etot)); ctx.stroke(); ctx.setLineDash([]);
        ctx.restore();
        draw.dot(ctx, ax.sx(Rn), ax.sy(E(Rn)), 8, col.hot, 3);
        draw.text(ctx, nlev ? `${nlev} bound vibrational levels` : 'no bound vibrational level', box.x + box.w - 6, box.y + 16, { size: 13, color: col.violet, align: 'right' });
        if (frame % 6 === 0) {
          const M = Math.pow(10, lgM);
          api.out(`<span><span class="tag">μ =</span> <b>${mu().toFixed(1)} mₑ</b></span><span><span class="tag">ω =</span> <b>${w0.toFixed(4)} Ha</b> <span class="tag">(${(w0 * 219474.6).toFixed(0)} cm⁻¹)</span></span><span><span class="tag">T<sub>vib</sub> =</span> <b>${(Tv * 0.024189).toFixed(2)} fs</b></span><span><span class="tag">√(M/mₑ) =</span> <b>${Math.sqrt(M).toFixed(1)}</b></span><span><span class="tag">τ<sub>el</sub>/T<sub>vib</sub> =</span> <b>${(tauE / Tv).toFixed(3)}</b></span><span class="tag">playback 1 s ≙ ${((rate / (api.reduceMotion ? 0.2 : 1)) * 0.024189).toFixed(2)} fs</span>`);
        }
      });
    },
  };

  /* ======================================================================
     4. Electronic Hamiltonian, total energy and spin
     ====================================================================== */
  const elSlide = {
    title: 'Electronic problem &amp; spin',
    html: R`
<p class="c03-p">The problem reduces to interacting electrons in the field of fixed nuclei:</p>
<div class="c03-eqs">
<div class="eq">\[ \Hop_{\text{el}}=-\frac12\sum_i\nabla_i^2-\sum_{i,I}\frac{Z_I}{|\vr_i-\vR_I|}+\sum_{i<j}\frac{1}{|\vr_i-\vr_j|} \]</div>
<div class="eq">\[ E_{\text{tot}}(\{\vR\})=E_{\text{el}}(\{\vR\})+\sum_{I<J}\frac{Z_IZ_J}{|\vR_I-\vR_J|} \]</div>
</div>
<ul class="c03-sm">
  <li>Each electron also carries <strong>spin</strong> \(\sigma=\pm\tfrac12\) (↑/↓): an extra degree of freedom, \(\vx=(\vr,\sigma)\), \(\Psi(\vx_1,\dots,\vx_N)\).</li>
  <li>H₂O: 10 electrons in the field of 3 frozen nuclei.</li>
</ul>
<small>Curves for H₂ use the Morse model (E<sub>tot</sub>(∞) = −1 Ha, two H atoms); E<sub>el</sub> = E<sub>tot</sub> − 1/R.</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas(), rng = api.num.rng(5);
      const De = 0.174, Re = 1.4, aM = 1.03;
      const Etot = (r) => -1 + De * (1 - Math.exp(-aM * (r - Re))) ** 2 - De, Enn = (r) => 1 / r, Eel = (r) => Etot(r) - 1 / r;
      let Rb = 1.4, s2 = -1;
      api.slider({ label: 'R (bohr)', min: 0.6, max: 5, step: 0.01, value: Rb, onInput: (v) => { Rb = v; } });
      api.seg({ label: 'spins', options: [{ value: -1, label: '↑↓' }, { value: 1, label: '↑↑' }], value: -1, onChange: (v) => { s2 = v; } });
      const els = [{ x: -0.7, y: 0 }, { x: 0.7, y: 0 }];
      const rho = (x, y) => Math.exp(-2 * Math.hypot(x + Rb / 2, y)) + Math.exp(-2 * Math.hypot(x - Rb / 2, y));
      let frame = 0;
      api.raf((t) => {
        frame++;
        if (!api.reduceMotion || frame % 4 === 0) for (let k = 0; k < 3; k++) for (const p of els) { const nx = p.x + 0.25 * rng.gauss(), ny = p.y + 0.25 * rng.gauss(); if (rng() * rho(p.x, p.y) < rho(nx, ny)) { p.x = nx; p.y = ny; } }
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 76, y: 44, w: w - 100, h: h * 0.58 - 44 };
        const ax = draw.axes(ctx, box, { xmin: 0.5, xmax: 5, ymin: -3, ymax: 1.2, yticks: [-3, -2, -1, 0, 1], xlabel: 'R (bohr)', ylabel: 'E (Ha)' });
        const Rs = api.num.linspace(0.55, 5, 300);
        clipBox(ctx, box);
        draw.path(ctx, Rs, Float64Array.from(Rs, Enn), ax, { color: col.hot, width: 2.4 });
        draw.path(ctx, Rs, Float64Array.from(Rs, Eel), ax, { color: col.neg, width: 2.4 });
        draw.path(ctx, Rs, Float64Array.from(Rs, Etot), ax, { color: col.pos, width: 3.2 });
        ctx.strokeStyle = rgba(col.fg, 0.35); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(Rb), box.y); ctx.lineTo(ax.sx(Rb), box.y + box.h); ctx.stroke(); ctx.setLineDash([]);
        ctx.restore();
        [[Enn, col.hot], [Eel, col.neg], [Etot, col.pos]].forEach(([f, cc]) => { const v = f(Rb); if (v > -3 && v < 1.2) draw.dot(ctx, ax.sx(Rb), ax.sy(v), 5.5, cc, 3); });
        draw.text(ctx, 'V_nn = 1/R', ax.sx(1.1), ax.sy(0.95), { size: 13, color: col.hot });
        draw.text(ctx, 'E_el(R)', ax.sx(4.3), ax.sy(Eel(4.3)) + 20, { size: 13, color: col.neg });
        draw.text(ctx, 'E_tot(R)', ax.sx(4.3), ax.sy(Etot(4.3)) - 10, { size: 13, color: col.pos });
        // H2 with two spin-carrying electrons
        const my = h * 0.58 + 60, mh = h - my - 20, mcx = w / 2, sc = Math.min(70, (w - 200) / 7);
        rrect(ctx, 20, my, w - 40, mh, 12); ctx.fillStyle = rgba(col.ink, 0.5); ctx.fill(); ctx.strokeStyle = col.line; ctx.stroke();
        const cyy = my + mh / 2;
        const gr = ctx.createRadialGradient(mcx, cyy, 0, mcx, cyy, sc * (Rb / 2 + 1.2));
        gr.addColorStop(0, rgba(col.neg, 0.18)); gr.addColorStop(1, rgba(col.neg, 0)); ctx.fillStyle = gr; ctx.beginPath(); ctx.ellipse(mcx, cyy, sc * (Rb / 2 + 1.3), sc * 1.2, 0, 0, 7); ctx.fill();
        [-Rb / 2, Rb / 2].forEach((x) => { draw.dot(ctx, mcx + x * sc, cyy, 8, col.pos, 3); draw.text(ctx, '+', mcx + x * sc, cyy + 5, { size: 14, color: col.ink, align: 'center', weight: 600 }); });
        els.forEach((p, k) => {
          const X = mcx + p.x * sc, Y = cyy + clamp(p.y * sc, -mh / 2 + 18, mh / 2 - 18), up = k === 0 ? true : s2 > 0;
          draw.dot(ctx, X, Y, 5, col.neg, 3);
          draw.arrow(ctx, X + 10, Y + (up ? 10 : -10), X + 10, Y + (up ? -12 : 12), { color: up ? col.pos : col.violet, width: 2.4, head: 7 });
          draw.text(ctx, `x${subn(k + 1)} = (r${subn(k + 1)}, ${up ? '↑' : '↓'})`, k === 0 ? 40 : w - 40, my + 26, { size: 15, color: col.fg, align: k === 0 ? 'left' : 'right' });
        });
        if (s2 > 0) draw.text(ctx, '↑↑ (triplet) H₂ is not bound — curves shown are for the ↑↓ ground state', mcx, my + mh - 12, { size: 13, color: col.hot, align: 'center' });
        else draw.text(ctx, '2ᴺ spin configurations: H₂ → 4, H₂O → 2¹⁰ = 1024', mcx, my + mh - 12, { size: 13, color: col.muted, align: 'center' });
        if (frame % 6 === 0) api.out(`<span><span class="tag">R =</span> <b>${Rb.toFixed(2)} bohr</b></span><span><span class="tag">E<sub>el</sub> =</span> <b>${Eel(Rb).toFixed(3)}</b></span><span><span class="tag">+ V<sub>nn</sub> = 1/R =</span> <b>${Enn(Rb).toFixed(3)}</b></span><span><span class="tag">= E<sub>tot</sub> =</span> <b style="color:var(--pos)">${Etot(Rb).toFixed(3)} Ha</b></span>`);
      });
    },
  };

  /* ======================================================================
     5. Properties of wavefunctions — antisymmetry
     ====================================================================== */
  const antiSlide = {
    title: 'Properties of wavefunctions',
    html: R`
<ul class="c03-props">
  <li>contain all measurable information about the system</li>
  <li>continuous, finite and single-valued</li>
  <li>respect the indistinguishability of electrons</li>
  <li><strong>antisymmetric</strong> (fermions)</li>
  <li>permit expectation values and 3D probability distributions</li>
</ul>
<div class="c03-eqs">
<div class="eq"><div class="eq-label">exchange of space + spin coordinates</div>
\[ \Psi(\vx_1,\vx_2,\dots)=-\Psi(\vx_2,\vx_1,\dots) \]</div>
<div class="eq">\[ \Psi_\pm=\tfrac{1}{\sqrt2}\big[\varphi_a(x_1)\varphi_b(x_2)\pm\varphi_b(x_1)\varphi_a(x_2)\big] \]</div>
</div>
<p class="c03-p step">\(\Psi_-\) vanishes on \(x_1=x_2\) and is <span class="hot">identically zero</span> for \(a=b\): the Pauli principle.</p>
<small>Two same-spin particles in a box, \(\varphi_n=\sqrt2\sin n\pi x\).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let na = 1, nb = 2, sgn = -1, flip = 0, flipT = 0;
      const G = 120, F = new Float64Array(G * G), off = document.createElement('canvas'); off.width = G; off.height = G;
      const octx = off.getContext('2d'), img = octx.createImageData(G, G);
      const NS = 40, Pm = new Float64Array(NS), Pp = new Float64Array(NS);
      let maxAbs = 1, pClose = 0, zero = false;
      const phi = (n, x) => Math.SQRT2 * Math.sin(n * Math.PI * x);
      function pairDist(sg, out) {
        out.fill(0); let tot = 0;
        for (let j = 0; j < G; j++) for (let i = 0; i < G; i++) { const x1 = (i + 0.5) / G, x2 = (j + 0.5) / G; let v = phi(na, x1) * phi(nb, x2) + sg * phi(nb, x1) * phi(na, x2); v *= v; tot += v; out[Math.min(NS - 1, Math.floor(Math.abs(x1 - x2) * NS))] += v; }
        if (tot > 1e-12) for (let k = 0; k < NS; k++) out[k] /= tot * (1 / NS); return tot;
      }
      function compute() {
        let mx = 0, nrm = 0, close = 0;
        for (let j = 0; j < G; j++) for (let i = 0; i < G; i++) {
          const x1 = (i + 0.5) / G, x2 = 1 - (j + 0.5) / G;   // row 0 = top = x2 → 1
          const v = (phi(na, x1) * phi(nb, x2) + sgn * phi(nb, x1) * phi(na, x2)) / Math.SQRT2;
          F[j * G + i] = v; mx = Math.max(mx, Math.abs(v)); nrm += v * v; if (Math.abs(x1 - x2) < 0.1) close += v * v;
        }
        zero = mx < 1e-9; maxAbs = zero ? 1 : mx; pClose = nrm > 1e-12 ? close / nrm : 0;
        const d = img.data;
        for (let k = 0; k < G * G; k++) { const cc = api.cmap.phase(F[k] / maxAbs); d[4 * k] = cc[0]; d[4 * k + 1] = cc[1]; d[4 * k + 2] = cc[2]; d[4 * k + 3] = 255; }
        octx.putImageData(img, 0, 0);
        pairDist(-1, Pm); pairDist(1, Pp);
        api.out(`<span><span class="tag">Ψ${sgn < 0 ? '₋' : '₊'}(x,x) on the diagonal</span> <b>${sgn < 0 ? '= 0' : '≠ 0'}</b></span><span><span class="tag">P(|x₁−x₂| &lt; 0.1)</span> <b>${zero ? '—' : (100 * pClose).toFixed(1) + ' %'}</b></span>` + (zero ? '<span><b style="color:var(--hot)">a = b: Ψ₋ ≡ 0 — Pauli exclusion</b></span>' : ''));
      }
      api.seg({ options: [{ value: -1, label: 'antisymmetric (fermions)' }, { value: 1, label: 'symmetric' }], value: -1, onChange: (v) => { sgn = v; compute(); } });
      api.slider({ label: 'a', min: 1, max: 4, step: 1, value: na, fmt: (v) => String(v), onInput: (v) => { na = v; compute(); } });
      api.slider({ label: 'b', min: 1, max: 4, step: 1, value: nb, fmt: (v) => String(v), onInput: (v) => { nb = v; compute(); } });
      api.button('exchange x₁ ↔ x₂', () => { flipT = flipT ? 0 : Math.PI; }, { primary: true });
      compute();
      api.raf((t, dt) => {
        flip += (flipT - flip) * Math.min(1, dt * (api.reduceMotion ? 20 : 3));
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const S = Math.min(h - 110, w * 0.58), hx = 64, hy = 44, cx = hx + S / 2, cy = hy + S / 2;
        // the picture of Ψ(x1,x2), mirrored about the diagonal by the exchange
        ctx.save(); rrect(ctx, hx - 2, hy - 2, S + 4, S + 4, 8); ctx.clip();
        ctx.fillStyle = col.ink; ctx.fillRect(hx, hy, S, S);
        ctx.translate(cx, cy); ctx.rotate(-Math.PI / 4); ctx.scale(1, Math.cos(flip)); ctx.rotate(Math.PI / 4);
        ctx.imageSmoothingEnabled = true; ctx.drawImage(off, -S / 2, -S / 2, S, S);
        ctx.restore();
        ctx.strokeStyle = col.line2; ctx.lineWidth = 1; ctx.strokeRect(hx, hy, S, S);
        ctx.strokeStyle = rgba(sgn < 0 ? col.hot : col.fg, 0.8); ctx.setLineDash([6, 5]); ctx.lineWidth = 1.8; ctx.beginPath(); ctx.moveTo(hx, hy + S); ctx.lineTo(hx + S, hy); ctx.stroke(); ctx.setLineDash([]);
        draw.text(ctx, 'x₁ = x₂', hx + S - 8, hy + 22, { size: 13, color: sgn < 0 ? col.hot : col.fg2, align: 'right' });
        draw.text(ctx, 'x₁ →', hx + S, hy + S + 22, { size: 14, color: col.fg2, align: 'right' });
        draw.text(ctx, 'x₂ ↑', hx - 10, hy + 6, { size: 14, color: col.fg2, align: 'right', baseline: 'top' });
        draw.text(ctx, '0', hx - 8, hy + S + 18, { size: 13, color: col.muted, align: 'right' });
        draw.text(ctx, '1', hx + S, hy + S + 38, { size: 13, color: col.muted, align: 'center' });
        if (zero) { draw.text(ctx, 'Ψ₋ ≡ 0', cx, cy + 8, { size: 30, color: col.hot, align: 'center', weight: 600, font: 'display' }); }
        const done = Math.abs(flip - Math.PI) < 0.05;
        if (done) draw.text(ctx, sgn < 0 ? 'Ψ(x₂,x₁) = −Ψ(x₁,x₂)  (colours swap)' : 'Ψ(x₂,x₁) = +Ψ(x₁,x₂)  (unchanged)', cx, hy - 14, { size: 15, color: sgn < 0 ? col.hot : col.ok, align: 'center', weight: 500 });
        else draw.text(ctx, sgn < 0 ? 'Ψ₋(x₁, x₂)   amber +, teal −' : 'Ψ₊(x₁, x₂)   amber +, teal −', cx, hy - 14, { size: 14, color: col.fg2, align: 'center' });
        // right column: orbitals and pair-distance distribution
        const rx = hx + S + 70, rw = w - rx - 20, xs = api.num.linspace(0, 1, 160);
        const ob = { x: rx, y: 44, w: rw, h: (h - 150) * 0.42 };
        const oa = draw.axes(ctx, ob, { xmin: 0, xmax: 1, ymin: -1.6, ymax: 1.6, xticks: [0, 1], yticks: [0], xlabel: 'x', ylabel: 'φa, φb' });
        draw.path(ctx, xs, Float64Array.from(xs, (x) => phi(nb, x)), oa, { color: col.neg, width: 2.2 });
        draw.path(ctx, xs, Float64Array.from(xs, (x) => phi(na, x)), oa, { color: col.pos, width: 2.2, dash: na === nb ? [6, 5] : null });
        const pb = { x: rx, y: ob.y + ob.h + 80, w: rw, h: h - (ob.y + ob.h + 80) - 50 };
        let pm = 2; for (let k = 0; k < NS; k++) pm = Math.max(pm, Pm[k], Pp[k]);
        const pa = draw.axes(ctx, pb, { xmin: 0, xmax: 1, ymin: 0, ymax: pm * 1.1, xticks: [0, 0.5, 1], yticks: [], xlabel: '|x₁ − x₂|', ylabel: 'pair distribution' });
        const ss = Float64Array.from({ length: NS }, (_, k) => (k + 0.5) / NS);
        draw.path(ctx, ss, Pp, pa, { color: rgba(col.fg2, sgn > 0 ? 1 : 0.4), width: sgn > 0 ? 2.6 : 1.5, fill: sgn > 0 ? rgba(col.fg2, 0.1) : null });
        if (!zero || sgn > 0) draw.path(ctx, ss, Pm, pa, { color: rgba(col.hot, sgn < 0 ? 1 : 0.45), width: sgn < 0 ? 2.6 : 1.5, fill: sgn < 0 ? rgba(col.hot, 0.1) : null });
        draw.text(ctx, '— antisym.', pb.x + pb.w, pb.y + 12, { size: 13, color: col.hot, align: 'right' });
        draw.text(ctx, '— sym.', pb.x + pb.w, pb.y + 30, { size: 13, color: col.fg2, align: 'right' });
        if (sgn < 0 && !zero) draw.text(ctx, 'exchange hole', pa.sx(0.02), pb.y + pb.h - 10, { size: 13, color: col.hot });
      });
    },
  };

  /* ======================================================================
     6. Bloch's theorem — fcc gold, conventional vs primitive cell
     ====================================================================== */
  const blochSlide = {
    title: 'Bloch’s theorem',
    layout: 'wide',
    html: R`
<p class="c03-p">If the system is <strong>periodic</strong> (crystalline solids), the problem simplifies further:</p>
<div class="c03-eqs">
<div class="eq">\[ V(\vr+\vR)=V(\vr),\quad \vR=n_1\mathbf a_1+n_2\mathbf a_2+n_3\mathbf a_3 \]</div>
<div class="eq">\[ \psi_{\vk}(\vr)=e^{i\vk\cdot\vr}\,u_{\vk}(\vr),\qquad u_{\vk}(\vr+\vR)=u_{\vk}(\vr) \]</div>
<div class="eq" style="font-size:17px"><div class="eq-label">fcc primitive vectors</div>
\[ \mathbf a_1=\tfrac a2(0,1,1),\;\mathbf a_2=\tfrac a2(1,0,1),\;\mathbf a_3=\tfrac a2(1,1,0) \]</div>
</div>
<p class="c03-p" style="font-size:18px!important">Bulk Au: conventional cell <span class="pos">4 atoms</span>, primitive cell <span class="neg">1 atom</span> — only one cell has to be solved.</p>
<small>Au: a ≈ 4.08 Å. Bottom strip: 1D model, \(u(x)=1+0.5\cos(2\pi x/a)\).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const top = sub(api, 'left:0;top:0;right:0;bottom:178px');
      const bot = sub(api, 'left:0;right:0;bottom:0;height:178px;border-top:1px solid var(--line)');
      const c = api.canvas(bot);
      const a = 4.08, sc = 0.33, A = a * sc;
      let cell = 'conv', mix = 0, kk = 0.35;
      const T3 = api.three(top, { z: 7.6, fov: 36, spin: 0.25, rx: 0.42, ry: 0.6 });
      const hd = hud(top, '', '');
      let groups = null, ghost = null, ghostEdges = [];
      if (T3) {
        const { THREE, root } = T3;
        root.add(new THREE.AmbientLight(0xffffff, 0.5));
        const dl = new THREE.DirectionalLight(0xffffff, 0.9); dl.position.set(4, 6, 8); T3.scene.add(dl);
        const pl = new THREE.PointLight(DFT.col.pos, 0.6, 40); pl.position.set(-6, -2, 5); T3.scene.add(pl);
        const world = new THREE.Group(); world.position.set(-A / 2, -A / 2, -A / 2); root.add(world);
        const half = (i, j, k) => new THREE.Vector3((i * A) / 2, (j * A) / 2, (k * A) / 2);
        const sph = new THREE.SphereGeometry(0.2, 24, 18), cyl = new THREE.CylinderGeometry(0.022, 0.022, 1, 8);
        const bgMat = new THREE.MeshStandardMaterial({ color: 0xd9a940, metalness: 0.6, roughness: 0.35, transparent: true, opacity: 0.22 });
        const all = [];
        for (let i = -1; i <= 3; i++) for (let j = -1; j <= 3; j++) for (let k = -1; k <= 3; k++) if (((i + j + k) % 2 + 2) % 2 === 0) all.push([i, j, k]);
        all.forEach((p) => { const m = new THREE.Mesh(sph, bgMat); m.position.copy(half(...p)); m.scale.setScalar(0.85); world.add(m); });
        const mk = (atoms, edges, color, arrows) => {
          const g = new THREE.Group();
          const am = new THREE.MeshStandardMaterial({ color: DFT.col.gold, emissive: 0x6b4a10, metalness: 0.55, roughness: 0.25, transparent: true });
          const em = new THREE.MeshStandardMaterial({ color, emissive: new THREE.Color(color).multiplyScalar(0.5), transparent: true, opacity: 0.9 });
          atoms.forEach((p) => { const m = new THREE.Mesh(sph, am); m.position.copy(half(...p)); g.add(m); });
          edges.forEach(([p, q]) => { const m = new THREE.Mesh(cyl, em); placeBond(THREE, m, half(...p), half(...q)); g.add(m); });
          const mats = [am, em];
          (arrows || []).forEach(([v, cc]) => {
            const mm = new THREE.MeshStandardMaterial({ color: cc, emissive: new THREE.Color(cc).multiplyScalar(0.5), transparent: true });
            const end = half(...v), dir = end.clone().normalize(), L = end.length();
            const sh = new THREE.Mesh(new THREE.CylinderGeometry(0.045, 0.045, 1, 10), mm); placeBond(THREE, sh, new THREE.Vector3(), end.clone().addScaledVector(dir, -0.22)); g.add(sh);
            const cone = new THREE.Mesh(new THREE.ConeGeometry(0.11, 0.26, 16), mm); cone.position.copy(end).addScaledVector(dir, -0.13); cone.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), dir); g.add(cone);
            mats.push(mm); void L;
          });
          g.userData.mats = mats; world.add(g); return g;
        };
        const cube = [];
        const cv = [[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2], [2, 2, 0], [2, 0, 2], [0, 2, 2], [2, 2, 2]];
        cv.forEach((p, i) => cv.forEach((q, j) => { if (j > i && Math.abs(p[0] - q[0]) + Math.abs(p[1] - q[1]) + Math.abs(p[2] - q[2]) === 2) cube.push([p, q]); }));
        const convAtoms = all.filter((p) => p.every((v) => v >= 0 && v <= 2));
        const a1 = [0, 1, 1], a2 = [1, 0, 1], a3 = [1, 1, 0], add = (...vs) => vs.reduce((s, v) => [s[0] + v[0], s[1] + v[1], s[2] + v[2]], [0, 0, 0]);
        const pv = [[0, 0, 0], a1, a2, a3, add(a1, a2), add(a1, a3), add(a2, a3), add(a1, a2, a3)];
        const pe = [];
        const vecs = [a1, a2, a3];
        pv.forEach((p, i) => vecs.forEach((v) => { const q = add(p, v); const j = pv.findIndex((r) => r[0] === q[0] && r[1] === q[1] && r[2] === q[2]); if (j > i) pe.push([p, q]); }));
        groups = {
          conv: mk(convAtoms, cube, col.pos, null),
          prim: mk(pv, pe, col.neg, [[a1, col.pos], [a2, col.neg], [a3, col.violet]]),
        };
        // ghost cell that is translated by lattice vectors R
        ghost = new THREE.Group(); world.add(ghost);
        const gm = new THREE.MeshBasicMaterial({ color: DFT.col.fg, transparent: true, opacity: 0.0, depthWrite: false });
        const mkGhost = (edges) => { const g = new THREE.Group(); edges.forEach(([p, q]) => { const m = new THREE.Mesh(cyl, gm); placeBond(THREE, m, half(...p), half(...q)); g.add(m); }); ghost.add(g); return g; };
        ghostEdges = [mkGhost(cube), mkGhost(pe)]; ghost.userData = { gm, vecsConv: [[2, 0, 0], [0, 2, 0], [0, 0, 2]], vecsPrim: vecs, half };
      }
      api.seg({ options: [{ value: 'conv', label: 'conventional (4 atoms)' }, { value: 'prim', label: 'primitive (1 atom)' }], value: cell, onChange: (v) => { cell = v; } });
      api.slider({ label: 'k (π/a)', min: -1, max: 1, step: 0.01, value: kk, onInput: (v) => { kk = v; } });
      let frame = 0;
      api.raf((t, dt) => {
        frame++;
        if (T3) {
          mix += ((cell === 'prim' ? 1 : 0) - mix) * Math.min(1, dt * 4);
          const setG = (g, al) => { g.visible = al > 0.01; g.userData.mats.forEach((m, i) => (m.opacity = i === 1 ? 0.9 * al : al)); };
          setG(groups.conv, 1 - mix); setG(groups.prim, mix);
          // translation of the cell by R (loops a1 → a2 → a3)
          const per = 2.4, ph = api.reduceMotion ? 0 : (t % (3 * per)) / per, idx = Math.floor(ph), u = ph - idx;
          const vecs = cell === 'prim' ? ghost.userData.vecsPrim : ghost.userData.vecsConv, v = vecs[idx % 3], e = ease(clamp(u * 1.3, 0, 1));
          const H = ghost.userData.half(v[0] * e, v[1] * e, v[2] * e); ghost.position.copy(H);
          ghostEdges[0].visible = cell !== 'prim'; ghostEdges[1].visible = cell === 'prim';
          ghost.userData.gm.opacity = api.reduceMotion ? 0 : 0.45 * Math.sin(Math.PI * clamp(u, 0, 1));
          T3.render(dt);
        }
        hd.innerHTML = cell === 'prim' ? '<span style="color:var(--neg)">primitive: 8 × ⅛ = 1 atom · V = a³/4</span><span>ghost: cell + R</span>' : '<span style="color:var(--pos)">conventional: 8 × ⅛ + 6 × ½ = 4 atoms · V = a³</span><span>ghost: cell + R</span>';
        // 1D Bloch wave strip
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 60, y: 30, w: w - 80, h: h - 84 };
        const ax = draw.axes(ctx, box, { xmin: 0, xmax: 6, ymin: -1.7, ymax: 1.7, xticks: [0, 1, 2, 3, 4, 5, 6], fmtX: (v) => (v ? v + 'a' : '0'), yticks: [0], xlabel: 'x', grid: false });
        const xs = api.num.linspace(0, 6, 600), k = kk * Math.PI, wt = api.reduceMotion ? 0 : t * 1.6;
        const u = Float64Array.from(xs, (x) => 1 + 0.5 * Math.cos(2 * Math.PI * x));
        draw.path(ctx, xs, u, ax, { color: rgba(col.violet, 0.8), width: 1.5, dash: [5, 4] });
        draw.path(ctx, xs, Float64Array.from(u, (v) => -v), ax, { color: rgba(col.violet, 0.8), width: 1.5, dash: [5, 4] });
        draw.path(ctx, xs, Float64Array.from(xs, (x, i) => u[i] * Math.sin(k * x - wt)), ax, { color: col.neg, width: 2 });
        draw.path(ctx, xs, Float64Array.from(xs, (x, i) => u[i] * Math.cos(k * x - wt)), ax, { color: col.pos, width: 2.6 });
        for (let n = 0; n <= 6; n++) draw.dot(ctx, ax.sx(n), ax.sy(0), 4, DFT.col.gold, 2.5);
        draw.text(ctx, 'Re ψₖ', box.x + 4, box.y - 8, { size: 13, color: col.pos });
        draw.text(ctx, 'Im ψₖ', box.x + 64, box.y - 8, { size: 13, color: col.neg });
        draw.text(ctx, '±u(x) periodic', box.x + 124, box.y - 8, { size: 13, color: col.violet });
        if (frame % 6 === 0) {
          const V = a ** 3, ph = (k * 1).toFixed(2);
          api.out(`<span><span class="tag">a =</span> <b>4.08 Å</b></span><span><span class="tag">V<sub>cell</sub> =</span> <b>${cell === 'prim' ? (V / 4).toFixed(1) : V.toFixed(1)} Å³</b></span><span><span class="tag">atoms / cell</span> <b>${cell === 'prim' ? 1 : 4}</b></span><span><span class="tag">nearest neighbour a/√2 =</span> <b>${(a / Math.SQRT2).toFixed(3)} Å</b></span><span><span class="tag">ψ(x+a) = e<sup>ika</sup>ψ(x), ka =</span> <b>${ph}</b></span>`);
        }
      });
    },
  };
  let _up = null;
  function placeBond(THREE, m, a, b) {
    if (!_up) _up = new THREE.Vector3(0, 1, 0);
    const d = new THREE.Vector3().subVectors(b, a), L = d.length() || 1e-6;
    m.position.copy(a).addScaledVector(d, 0.5); m.scale.set(1, L, 1);
    m.quaternion.setFromUnitVectors(_up, d.multiplyScalar(1 / L));
  }

  DFT.chapter({
    n: 3,
    title: 'Born–Oppenheimer Approximation',
    outline: ['Many interacting particles', 'Born–Oppenheimer', 'Properties of wavefunctions', 'Bloch’s theorem'],
    slides: [boSlide, diracSlide, bohSlide, elSlide, antiSlide, blochSlide],
  });
})();
