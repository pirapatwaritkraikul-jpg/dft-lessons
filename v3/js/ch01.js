/* Chapter 1 — Introduction to The Field
 * Slides: course · what is DFT · scales · carbon stability · TiAlN spinodal · LaH10 · properties · materials design */
(function () {
  'use strict';
  const R = String.raw;
  const SUBS = '₀₁₂₃₄₅₆₇₈₉';
  const subn = (n) => String(n).replace(/\d/g, (d) => SUBS[+d]);
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));

  /* ---------- chapter-local style (all selectors prefixed .c01-) ---------- */
  (function () {
    if (document.getElementById('c01-style')) return;
    const s = document.createElement('style'); s.id = 'c01-style';
    s.textContent = `
.c01-list{gap:8px!important}.c01-list li{font-size:19px;line-height:1.4}
.c01-bar{display:flex;height:18px;border-radius:9px;overflow:hidden;gap:3px;margin:8px 0 6px}
.c01-bar i{display:block;transform-origin:left center;animation:c01grow 1.1s cubic-bezier(.2,.7,.2,1) both}
.c01-bar i:nth-child(2){animation-delay:.15s}.c01-bar i:nth-child(3){animation-delay:.3s}
@keyframes c01grow{from{transform:scaleX(0);opacity:0}}
.c01-legend{display:flex;flex-direction:column;gap:6px}
.c01-legend p{font-size:18px;line-height:1.35}
.c01-legend b{display:inline-block;min-width:38px;font-family:var(--f-mono);font-weight:500}
.c01-src{display:grid;grid-template-columns:1fr 1fr;gap:8px 28px;font-size:15px;color:var(--fg-2);line-height:1.4}
.c01-src i{color:var(--fg);font-style:normal}
.c01-props{gap:6px!important}
.c01-props li{opacity:.45;transition:opacity .35s,color .35s;font-size:19px;line-height:1.35}
.c01-props li.on{opacity:1;color:var(--fg)}
.c01-props li b{color:var(--fg);font-weight:600}
.c01-sm li{font-size:19px;line-height:1.4}
.c01-sm p{font-size:19px;line-height:1.45}
.c01-eqs .eq{font-size:19px;padding:10px 14px}
.c01-teq{position:absolute;left:16px;top:12px;font-size:17px;color:var(--fg);pointer-events:none}
`;
    document.head.appendChild(s);
  })();

  /* ---------- small helpers ---------- */
  function sub(api, css) { const d = document.createElement('div'); d.style.cssText = 'position:absolute;' + css; api.viz.appendChild(d); return d; }
  function hud(parent, l, r) { const h = document.createElement('div'); h.className = 'hud'; h.innerHTML = '<span>' + (l || '') + '</span><span>' + (r || '') + '</span>'; parent.appendChild(h); return h; }
  function rrect(ctx, x, y, w, h, r) { r = Math.min(r, w / 2, h / 2); ctx.beginPath(); ctx.moveTo(x + r, y); ctx.arcTo(x + w, y, x + w, y + h, r); ctx.arcTo(x + w, y + h, x, y + h, r); ctx.arcTo(x, y + h, x, y, r); ctx.arcTo(x, y, x + w, y, r); ctx.closePath(); }
  function clipBox(ctx, b) { ctx.save(); ctx.beginPath(); ctx.rect(b.x, b.y - 1, b.w, b.h + 2); ctx.clip(); }
  function lights(T) {
    const { THREE, scene } = T;
    scene.add(new THREE.AmbientLight(0xffffff, 0.62));
    const d = new THREE.DirectionalLight(0xffffff, 0.55); d.position.set(4, 6, 8); scene.add(d);
    const p = new THREE.PointLight(DFT.col.pos, 0.18, 40); p.position.set(-6, -3, 5); scene.add(p);
    const q = new THREE.PointLight(DFT.col.neg, 0.18, 40); q.position.set(6, -2, -4); scene.add(q);
  }
  function glowTex(api, THREE) {
    const cv = document.createElement('canvas'); cv.width = cv.height = 128;
    const g = cv.getContext('2d'), gr = g.createRadialGradient(64, 64, 0, 64, 64, 64);
    gr.addColorStop(0, 'rgba(255,255,255,1)'); gr.addColorStop(0.22, 'rgba(255,255,255,0.5)'); gr.addColorStop(1, 'rgba(255,255,255,0)');
    g.fillStyle = gr; g.fillRect(0, 0, 128, 128);
    const t = new THREE.CanvasTexture(cv); api.cleanup(() => t.dispose()); return t;
  }
  function glowSprite(THREE, tex, color, size, opacity) {
    const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, color: new THREE.Color(color), transparent: true, opacity: opacity == null ? 0.6 : opacity, blending: THREE.AdditiveBlending, depthWrite: false }));
    s.scale.set(size, size, 1); return s;
  }
  let _up = null;
  function placeBond(THREE, m, a, b) {
    if (!_up) _up = new THREE.Vector3(0, 1, 0);
    const d = new THREE.Vector3().subVectors(b, a), L = d.length() || 1e-6;
    m.position.copy(a).addScaledVector(d, 0.5); m.scale.set(1, L, 1);
    m.quaternion.setFromUnitVectors(_up, d.multiplyScalar(1 / L));
  }

  /* ======================================================================
     1. Course & examination
     ====================================================================== */
  const courseSlide = {
    title: 'Lecture series &amp; examination', layout: 'text',
    html: R`
<div class="grid" style="grid-template-columns:1.15fr 1fr;gap:20px;margin-top:2px">
  <div class="card"><h3>Throughout the course you will learn</h3>
    <ul class="c01-list">
      <li>the <strong>fundamental theory</strong> of density functional theory (DFT) simulations</li>
      <li>how DFT is <strong>implemented in practice</strong> to model condensed materials — in particular crystalline solids</li>
      <li>how DFT is <strong>applied in today’s research</strong> in computational materials science and chemistry</li>
      <li>how DFT results are <strong>properly interpreted</strong> — and their limitations</li>
    </ul></div>
  <div class="card"><h3>Examination · hand-in assignments <span class="pos">(100 points)</span></h3>
    <div class="c01-bar"><i style="flex:30;background:var(--pos)"></i><i style="flex:50;background:var(--neg)"></i><i style="flex:20;background:var(--violet)"></i></div>
    <div class="c01-legend">
      <p><b class="pos">30</b>Problem set to be answered / solved*</p>
      <p><b class="neg">50</b>Exercises on the practical implementation of DFT*</p>
      <p><b class="violet">20</b>Oral presentation and group discussion*</p>
    </div>
    <small>* Collaboration among the students is allowed.</small></div>
</div>
<div class="card"><h3>Suggested sources</h3>
  <div class="c01-src">
    <span>R. G. Parr &amp; W. Yang — <i>Density-Functional Theory of Atoms and Molecules</i> (ISBN 978-0195092769)</span>
    <span>R. O. Jones &amp; O. Gunnarsson — <i>The density functional formalism, its applications and prospects</i>, Rev. Mod. Phys. 61, 689 (1989)</span>
    <span>J. Kohanoff — <i>Electronic Structure Calculations for Solids and Molecules</i> (ISBN 978-0521815918)</span>
    <span>R. M. Martin — <i>Electronic Structure: Basic Theory and Practical Methods</i> (ISBN 978-0521534402)</span>
    <span>W. Kohn — <i>Nobel Lecture</i>, Chemistry 1998 (nobelprize.org)</span>
    <span>K. Capelle — <i>A bird’s-eye view of density-functional theory</i>, Braz. J. Phys. 36, 1318 (2006)</span>
  </div></div>`,
  };

  /* ======================================================================
     2. What is DFT?  N electrons (3N variables) → one density (3 variables)
     ====================================================================== */
  const whatSlide = {
    title: 'What is density functional theory?',
    html: R`
<p class="c01-sm" style="font-size:20px">DFT is a phenomenally successful approach to finding solutions to the fundamental equation of the quantum behaviour of atoms and molecules — the <em>Schrödinger equation</em> — in settings of practical value.</p>
<div class="eq"><div class="eq-label">time-dependent Schrödinger equation · one non-relativistic particle</div>
\[ i\hbar\,\frac{\partial \Psi(\vr,t)}{\partial t}=\Big[-\frac{\hbar^2}{2m}\nabla^2+V(\vr,t)\Big]\Psi(\vr,t) \]</div>
<div class="eq"><div class="eq-label">N electrons → one density</div>
\[ n(\vr)=N\!\int\!|\Psi(\vr,\vr_2,\dots,\vr_N)|^2\,\dd\vr_2\cdots\dd\vr_N \]</div>
<p class="step" style="font-size:20px">\(\Psi\) depends on <span class="hot">3N</span> coordinates — the density \(n(\vr)\) on only <span class="ok">3</span>.</p>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const rng = api.num.rng(11);
      // model |Ψ|² marginal: a water-like molecule (O + 2 H), schematic
      const G = [{ x: 0.5, y: 0.42, w: 8, s: 0.085, l: 'O' }, { x: 0.27, y: 0.68, w: 1.4, s: 0.07, l: 'H' }, { x: 0.73, y: 0.68, w: 1.4, s: 0.07, l: 'H' }];
      const P = (x, y) => { let v = 0; for (const g of G) { const dx = x - g.x, dy = y - g.y; v += g.w * Math.exp(-(dx * dx + dy * dy) / (2 * g.s * g.s)); } return v; };
      const mass = G.map((g) => g.w * g.s * g.s), mtot = mass[0] + mass[1] + mass[2];
      const sample = () => { let u = rng() * mtot, k = 0; while (k < 2 && u > mass[k]) { u -= mass[k]; k++; } const g = G[k]; return { x: clamp(g.x + g.s * rng.gauss(), 0.03, 0.97), y: clamp(g.y + g.s * rng.gauss(), 0.03, 0.97) }; };
      let N = 10; const W = [];
      const HX = 72, HY = 56, H = new Float32Array(HX * HY);
      const off = document.createElement('canvas'); off.width = HX; off.height = HY;
      const octx = off.getContext('2d'), img = octx.createImageData(HX, HY);
      const flights = [];
      function out() {
        api.out(`<span><span class="tag">Ψ(r₁…r<sub>N</sub>) needs</span> <b style="color:var(--hot)">3N = ${3 * N}</b> <span class="tag">coordinates</span></span>` +
          `<span><span class="tag">n(r) needs</span> <b style="color:var(--ok)">3</b></span>` +
          `<span><span class="tag">on a 10-point grid per coordinate:</span> <b>10<sup>${3 * N}</sup></b> <span class="tag">vs</span> <b>10<sup>3</sup></b> <span class="tag">numbers</span></span>`);
      }
      function setN(n) { N = n; while (W.length < N) W.push(sample()); W.length = N; out(); }
      api.slider({ label: 'N (electrons)', min: 1, max: 100, step: 1, value: 10, fmt: (v) => String(v), onInput: setN });
      api.button('clear n(r)', () => H.fill(0));
      setN(10);
      let frame = 0;
      api.raf((t, dt) => {
        frame++;
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const pad = 22, gap = 100, bw = (w - 2 * pad - gap) / 2, by = 64, bh = h - by - 64;
        const b1 = { x: pad, y: by, w: bw, h: bh }, b2 = { x: pad + bw + gap, y: by, w: bw, h: bh };
        // Metropolis sampling of |Ψ|²: each walker is one electron coordinate r_i
        const nsteps = api.reduceMotion ? (frame % 4 === 0 ? 1 : 0) : 2;
        for (let s = 0; s < nsteps; s++) for (const p of W) {
          const nx = p.x + 0.035 * rng.gauss(), ny = p.y + 0.035 * rng.gauss();
          if (nx < 0.02 || nx > 0.98 || ny < 0.02 || ny > 0.98) continue;
          if (rng() * P(p.x, p.y) < P(nx, ny)) { p.x = nx; p.y = ny; }
        }
        // density accumulates (exponential memory)
        for (let i = 0; i < H.length; i++) H[i] *= 0.997;
        for (const p of W) { const ix = (p.x * HX) | 0, iy = (p.y * HY) | 0; H[iy * HX + ix] += 1; }
        if (frame % 2 === 0 && W.length && flights.length < 40) { const p = W[(rng() * W.length) | 0]; flights.push({ x: p.x, y: p.y, t: 0 }); }
        // boxes
        [b1, b2].forEach((b, k) => {
          rrect(ctx, b.x, b.y, b.w, b.h, 12); ctx.fillStyle = rgba(col.ink, 0.55); ctx.fill();
          ctx.strokeStyle = rgba(k ? col.ok : col.hot, 0.35); ctx.lineWidth = 1.2; ctx.stroke();
        });
        // density heatmap
        let mx = 1e-9; for (let i = 0; i < H.length; i++) if (H[i] > mx) mx = H[i];
        const d = img.data;
        for (let i = 0; i < H.length; i++) { const v = Math.pow(H[i] / mx, 0.6), cc = api.cmap.density(v); d[4 * i] = cc[0]; d[4 * i + 1] = cc[1]; d[4 * i + 2] = cc[2]; d[4 * i + 3] = 255; }
        octx.putImageData(img, 0, 0);
        ctx.save(); rrect(ctx, b2.x + 1, b2.y + 1, b2.w - 2, b2.h - 2, 11); ctx.clip();
        ctx.imageSmoothingEnabled = true; ctx.globalAlpha = 0.95; ctx.drawImage(off, b2.x, b2.y, b2.w, b2.h); ctx.restore();
        // nuclei in both boxes
        [b1, b2].forEach((b) => G.forEach((g) => {
          const x = b.x + g.x * b.w, y = b.y + g.y * b.h;
          ctx.strokeStyle = rgba(col.fg, 0.55); ctx.lineWidth = 1.2; ctx.beginPath(); ctx.arc(x, y, g.l === 'O' ? 9 : 6, 0, 7); ctx.stroke();
          draw.text(ctx, g.l, x, y - 14, { size: 13, color: col.fg2, align: 'center' });
        }));
        // electrons (left)
        W.forEach((p, i) => {
          const x = b1.x + p.x * b1.w, y = b1.y + p.y * b1.h;
          draw.dot(ctx, x, y, N > 40 ? 2.5 : 3.5, col.pos, 4);
          if (i < 8 && N <= 30) draw.text(ctx, 'r' + subn(i + 1), x + 6, y - 6, { size: 13, color: rgba(col.fg, 0.8) });
        });
        // flights: each sampled position integrates into n(r)
        for (let i = flights.length - 1; i >= 0; i--) {
          const f = flights[i]; f.t += dt * 1.3;
          if (f.t >= 1) { flights.splice(i, 1); continue; }
          const e = 1 - Math.pow(1 - f.t, 3), x0 = b1.x + f.x * b1.w, x1 = b2.x + f.x * b2.w, yy = b1.y + f.y * b1.h;
          const x = x0 + (x1 - x0) * e, y = yy - Math.sin(Math.PI * e) * 40;
          ctx.globalAlpha = 1 - f.t * 0.6; draw.dot(ctx, x, y, 2.2, col.pos, 3); ctx.globalAlpha = 1;
        }
        // labels
        draw.text(ctx, 'many-electron wavefunction', b1.x + 4, by - 30, { size: 15, color: col.fg2 });
        draw.text(ctx, 'Ψ(r₁, r₂, …, r_N)', b1.x + 4, by - 10, { size: 15, color: col.fg });
        draw.text(ctx, 'electron density', b2.x + 4, by - 30, { size: 15, color: col.fg2 });
        draw.text(ctx, 'n(r)', b2.x + 4, by - 10, { size: 15, color: col.fg });
        draw.text(ctx, `3N = ${3 * N} variables`, b1.x + 14, b1.y + b1.h + 30, { size: 18, color: col.hot, weight: 500 });
        draw.text(ctx, '3 variables', b2.x + 14, b2.y + b2.h + 30, { size: 18, color: col.ok, weight: 500 });
        const cy = by + bh / 2;
        draw.arrow(ctx, b1.x + b1.w + 10, cy, b2.x - 10, cy, { color: col.fg2, width: 2 });
        draw.text(ctx, 'N∫|Ψ|²', (b1.x + b1.w + b2.x) / 2, cy - 14, { size: 14, color: col.fg, align: 'center' });
        draw.text(ctx, 'dr₂…dr_N', (b1.x + b1.w + b2.x) / 2, cy + 24, { size: 13, color: col.muted, align: 'center' });
        draw.text(ctx, 'model molecule, sampled from |Ψ|²', w - pad, h - 12, { size: 13, color: col.muted, align: 'right' });
      });
    },
  };

  /* ======================================================================
     3. What can DFT do? — length & time scales, N³ cost
     ====================================================================== */
  const scaleSlide = {
    title: 'What can DFT do?',
    html: R`
<ul class="c01-sm">
  <li><strong>Not everything can be done with DFT!</strong> It resolves electrons: Ångström–nanometre lengths, femto–picosecond times.</li>
  <li>The cost of a Kohn–Sham calculation grows roughly as the <span class="hot">cube</span> of the number of atoms:</li>
</ul>
<div class="eq">\[ t_{\text{CPU}}\;\propto\;N^{3} \]</div>
<ul class="c01-sm">
  <li>Larger and slower phenomena are handled by molecular dynamics, kinetic Monte Carlo, phase-field and continuum models — often <em>parameterised from DFT</em>.</li>
</ul>
<small>Picture after the multiscale-modelling scheme in the original slide (SKF, “bearing research going to the atomic scale”).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let lgN = 2;
      const Lm = (N) => 2.3e-10 * Math.cbrt(N);                 // ≈ (12 Å³ per atom)^(1/3)
      const tStep = (N) => 600 * Math.pow(N / 100, 3);           // model: 10 min per DFT step at N = 100
      const BUDGET = 30 * 86400;                                 // one CPU-month
      const reach = (N) => (BUDGET / tStep(N)) * 1e-15;          // 1 fs MD time step
      const fmtT = (s) => { const u = [[1, 's'], [1e-3, 'ms'], [1e-6, 'μs'], [1e-9, 'ns'], [1e-12, 'ps'], [1e-15, 'fs']]; for (const [v, n] of u) if (s >= v) return (s / v).toPrecision(3) + ' ' + n; return (s / 1e-15).toPrecision(2) + ' fs'; };
      const fmtS = (s) => s < 60 ? s.toPrecision(2) + ' s' : s < 3600 ? (s / 60).toPrecision(2) + ' min' : s < 86400 ? (s / 3600).toPrecision(2) + ' h' : s < 3.15e7 ? (s / 86400).toPrecision(2) + ' d' : (s / 3.15e7).toPrecision(2) + ' yr';
      const regions = [
        { name: 'DFT (electrons)', x0: -10.3, x1: -8, y0: -15.5, y1: -11, color: col.pos },
        { name: 'molecular dynamics', x0: -9.3, x1: -6.5, y0: -14, y1: -7.5, color: col.neg },
        { name: 'kinetic MC · phase field', x0: -8, x1: -3.5, y0: -10, y1: 0, color: col.violet },
        { name: 'continuum (FEM)', x0: -5.5, x1: 0, y0: -6, y1: 3, color: col.ok },
      ];
      const lenLbl = { '-10': '1 Å', '-9': '1 nm', '-6': '1 μm', '-3': '1 mm', '0': '1 m' };
      const tLbl = { '-15': 'fs', '-12': 'ps', '-9': 'ns', '-6': 'μs', '-3': 'ms', '0': 's', '3': 'ks' };
      function out() {
        const N = Math.round(Math.pow(10, lgN));
        const r = reach(N);
        api.out(`<span><span class="tag">N</span> <b>${N.toLocaleString('en-US')}</b></span><span><span class="tag">size ≈</span> <b>${(Lm(N) * 1e9).toPrecision(2)} nm</b></span><span><span class="tag">one DFT step ≈</span> <b>${fmtS(tStep(N))}</b></span><span><span class="tag">MD reachable in 1 CPU-month ≈</span> <b style="color:${r < 1e-15 ? 'var(--hot)' : 'var(--fg)'}">${r < 1e-15 ? '< 1 step' : fmtT(r)}</b></span>`);
      }
      api.slider({ label: 'N (atoms)', min: 0.3, max: 6, step: 0.01, value: 2, fmt: (v) => Math.round(Math.pow(10, v)).toLocaleString('en-US'), onInput: (v) => { lgN = v; out(); } });
      out();
      api.raf((t) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 86, y: 44, w: w - 116, h: h - 104 };
        const ax = draw.axes(ctx, box, { xmin: -11, xmax: 0.5, ymin: -16, ymax: 3.5, xticks: [-10, -9, -6, -3, 0], yticks: [-15, -12, -9, -6, -3, 0, 3], fmtX: (v) => lenLbl[String(v)] || '', fmtY: (v) => tLbl[String(v)] || '', xlabel: 'length scale', ylabel: 'time scale' });
        regions.forEach((r) => {
          const x0 = ax.sx(r.x0), x1 = ax.sx(r.x1), y0 = ax.sy(r.y1), y1 = ax.sy(r.y0);
          rrect(ctx, x0, y0, x1 - x0, y1 - y0, 14); ctx.fillStyle = rgba(r.color, 0.1); ctx.fill(); ctx.strokeStyle = rgba(r.color, 0.6); ctx.lineWidth = 1.4; ctx.stroke();
          draw.text(ctx, r.name, x0 + 10, y0 + 20, { size: 14, color: r.color, weight: 500 });
        });
        // DFT-MD frontier (model)
        clipBox(ctx, box);
        ctx.setLineDash([6, 5]); ctx.strokeStyle = rgba(col.hot, 0.85); ctx.lineWidth = 2; ctx.beginPath();
        for (let lg = 0; lg <= 7; lg += 0.05) { const N = Math.pow(10, lg), x = ax.sx(Math.log10(Lm(N))), y = ax.sy(Math.max(-16, Math.log10(reach(N)))); lg ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
        ctx.stroke(); ctx.setLineDash([]); ctx.restore();
        draw.text(ctx, 'DFT-MD reach, 1 CPU-month', ax.sx(-9.6), ax.sy(-4.2), { size: 13, color: col.hot });
        draw.text(ctx, '(model: t ∝ N³)', ax.sx(-9.6), ax.sy(-4.2) + 17, { size: 13, color: col.hot });
        // current N
        const N = Math.pow(10, lgN), xl = Math.log10(Lm(N)), r = reach(N), yr = Math.log10(Math.max(r, 1e-16));
        const px = ax.sx(xl), pTop = ax.sy(Math.max(yr, -15)), pBot = ax.sy(-15);
        const g = ctx.createLinearGradient(0, pTop, 0, pBot); g.addColorStop(0, rgba(col.pos, 0.55)); g.addColorStop(1, rgba(col.pos, 0.05));
        ctx.fillStyle = g; ctx.fillRect(px - 5, pTop, 10, Math.max(0, pBot - pTop));
        const pulse = api.reduceMotion ? 0 : 0.5 + 0.5 * Math.sin(t * 4);
        draw.dot(ctx, px, ax.sy(Math.max(yr, -15.6)), 6 + pulse * 2, r < 1e-15 ? col.hot : col.pos, 3.5);
        // atom-cluster icon (system size)
        const cx = box.x + box.w - 78, cy = box.y + box.h - 86, n = Math.min(7, Math.ceil(Math.cbrt(N))), cnt = Math.min(Math.round(N), n * n * n);
        const a = api.reduceMotion ? 0.6 : t * 0.5, ca = Math.cos(a), sa = Math.sin(a), tl = 0.45, ct = Math.cos(tl), st = Math.sin(tl);
        const pts = [];
        for (let i = 0; i < cnt; i++) {
          const ix = i % n, iy = ((i / n) | 0) % n, iz = (i / (n * n)) | 0;
          const u = n > 1 ? (ix / (n - 1) - 0.5) * 2 : 0, v = n > 1 ? (iy / (n - 1) - 0.5) * 2 : 0, ww = n > 1 ? (iz / (n - 1) - 0.5) * 2 : 0;
          const X = u * ca + ww * sa, Z = -u * sa + ww * ca, Y = v * ct - Z * st, Z2 = v * st + Z * ct;
          pts.push([X, Y, Z2]);
        }
        pts.sort((p, q) => p[2] - q[2]);
        pts.forEach((p) => { const s = 1 + 0.25 * p[2]; ctx.fillStyle = rgba(col.pos, 0.35 + 0.3 * (p[2] + 1) / 2); ctx.beginPath(); ctx.arc(cx + p[0] * 36, cy + p[1] * 36, Math.max(1.2, (n > 4 ? 2.4 : 4) * s), 0, 7); ctx.fill(); });
        draw.text(ctx, Math.round(N) > cnt ? `N = ${Math.round(N).toLocaleString('en-US')} (shown ${cnt})` : `N = ${Math.round(N)}`, cx, cy + 66, { size: 13, color: col.fg2, align: 'center' });
      });
    },
  };

  /* ======================================================================
     4. Thermodynamic stability of carbon allotropes
     ====================================================================== */
  const carbonSlide = {
    title: 'Thermodynamic stability of carbon',
    layout: 'wide',
    html: R`
<p class="c01-sm" style="font-size:19px">Graphite and diamond are <strong>both carbon</strong>. Which one is stable at room temperature and pressure?</p>
<p class="c01-sm" style="font-size:19px">At constant \(T\) and \(P\) the stable phase has the <span class="pos">lowest Gibbs free energy</span>:</p>
<div class="c01-eqs">
<div class="eq">\[ G = H - TS = E + PV - TS \]</div>
<div class="eq">\[ \Delta G = G_{\text{dia}}-G_{\text{gra}} \approx \Delta V\,\big[P-P_{\text{eq}}(T)\big] \]</div>
</div>
<p class="c01-sm" style="font-size:18px">DFT gives \(E\), \(V\) and (via phonons) \(S\) of each phase → \(G\) → phase diagram.</p>
<small class="cite">ΔV ≈ −1.88 cm³/mol; \(P_{\text{eq}}\) ≈ 1.94 + 0.0025·T[°C] GPa (approx. line after Kennedy &amp; Kennedy, JGR 81, 2467 (1976)). Full diagram: L. M. Ghiringhelli et al., PRL 94, 145701 (2005).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const left = sub(api, 'left:0;top:0;width:60%;height:100%');
      const right = sub(api, 'right:0;top:0;width:40%;height:100%');
      const c = api.canvas(left);
      const st = { T: 25, P: 0.0001 };
      const Peq = (T) => 1.94 + 0.0025 * T;
      const dG = (T, P) => -1.88 * (P - Peq(T));      // kJ/mol, ΔV = −1.88 cm³/mol
      let box = null, ax = null, dragging = false;
      const setFromPointer = (e) => { if (!ax) return; const p = c.pointer(e); st.T = clamp(ax.ix(p.x), 0, 3000); st.P = clamp(ax.iy(p.y), 0.0001, 12); out(); };
      c.cv.style.cursor = 'crosshair';
      c.cv.addEventListener('pointerdown', (e) => { dragging = true; c.cv.setPointerCapture(e.pointerId); setFromPointer(e); });
      c.cv.addEventListener('pointermove', (e) => { if (dragging) setFromPointer(e); });
      c.cv.addEventListener('pointerup', () => { dragging = false; });
      const preset = (T, P) => { st.T = T; st.P = P; out(); };
      api.button('ambient', () => preset(25, 0.0001));
      api.button('HPHT synthesis', () => preset(1400, 6.0));
      api.button('upper mantle (~150 km)', () => preset(1200, 5.0));
      // 3D lattices
      const T3 = api.three(right, { z: 6.6, fov: 38, spin: 0.3 });
      const hd = hud(right, '', '');
      let phase = 'gra', mix = 0;   // mix: 0 → graphite shown, 1 → diamond shown
      const groups = {};
      if (T3) {
        const { THREE, root } = T3; lights(T3);
        const s = 0.33, sph = new THREE.SphereGeometry(0.16, 22, 16), cyl = new THREE.CylinderGeometry(0.045, 0.045, 1, 10);
        const build = (atoms, maxBond, color) => {
          const g = new THREE.Group();
          const mA = new THREE.MeshStandardMaterial({ color, emissive: new THREE.Color(color).multiplyScalar(0.08), roughness: 0.55, metalness: 0.1, transparent: true });
          const mB = new THREE.MeshStandardMaterial({ color: DFT.col.muted, roughness: 0.5, transparent: true, opacity: 0.6 });
          const V = atoms.map((p) => new THREE.Vector3(p[0] * s, p[1] * s, p[2] * s));
          V.forEach((v) => { const m = new THREE.Mesh(sph, mA); m.position.copy(v); g.add(m); });
          for (let i = 0; i < atoms.length; i++) for (let j = i + 1; j < atoms.length; j++) {
            const d = Math.hypot(atoms[i][0] - atoms[j][0], atoms[i][1] - atoms[j][1], atoms[i][2] - atoms[j][2]);
            if (d < maxBond) { const m = new THREE.Mesh(cyl, mB); placeBond(THREE, m, V[i], V[j]); g.add(m); }
          }
          g.userData = { mA, mB }; root.add(g); return g;
        };
        // graphite: honeycomb layers (C–C 1.42 Å), AB stacking, 3.35 Å apart; layers horizontal
        const gra = [], a0 = 2.46, dcc = 1.42;
        [-1, 0, 1].forEach((L) => {
          const shift = L === 0 ? dcc : 0;
          for (let i = -5; i <= 5; i++) for (let j = -5; j <= 5; j++) {
            const x = i * a0 + j * a0 / 2, z = j * a0 * Math.sqrt(3) / 2;
            [[x, z], [x, z + dcc]].forEach(([px, pz]) => { const zz = pz + shift - dcc / 2; if (Math.hypot(px, zz) < 4.3) gra.push([px, L * 3.35, zz]); });
          }
        });
        // diamond: fcc + basis (¼,¼,¼), a = 3.567 Å
        const dia = [], ad = 3.567, fcc = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]];
        for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) for (let k = -2; k <= 2; k++) fcc.forEach((f) => [0, 0.25].forEach((b) => {
          const p = [(i + f[0] + b - 0.125) * ad, (j + f[1] + b - 0.125) * ad, (k + f[2] + b - 0.125) * ad];
          if (Math.hypot(p[0], p[1], p[2]) < 4.6) dia.push(p);
        }));
        groups.gra = build(gra, 1.5, col.neg); groups.dia = build(dia, 1.6, col.pos);
      }
      function out() {
        const g = dG(st.T, st.P), stable = g > 0 ? 'graphite' : 'diamond';
        phase = g > 0 ? 'gra' : 'dia';
        api.out(`<span><span class="tag">T</span> <b>${st.T.toFixed(0)} °C</b></span><span><span class="tag">P</span> <b>${st.P < 0.01 ? '≈ 0 (1 atm)' : st.P.toFixed(2) + ' GPa'}</b></span><span><span class="tag">P<sub>eq</sub>(T) ≈</span> <b>${Peq(st.T).toFixed(2)} GPa</b></span><span><span class="tag">ΔG = G<sub>dia</sub> − G<sub>gra</sub> ≈</span> <b>${(g >= 0 ? '+' : '') + g.toFixed(2)} kJ/mol</b></span><span><span class="tag">stable:</span> <b style="color:${g > 0 ? 'var(--neg)' : 'var(--pos)'}">${stable}</b></span>`);
        hd.innerHTML = g > 0 ? '<span style="color:var(--neg)">graphite · sp² layers, 3.35 Å apart</span>' : '<span style="color:var(--pos)">diamond · sp³, a = 3.567 Å</span>';
      }
      out();
      api.raf((t, dt) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        box = { x: 70, y: 40, w: w - 96, h: h - 104 };
        ax = draw.axes(ctx, box, { xmin: 0, xmax: 3000, ymin: 0, ymax: 12, xticks: 6, yticks: 6, xlabel: 'T (°C)', ylabel: 'P (GPa)' });
        // regions split by the equilibrium line
        const x0 = ax.sx(0), x1 = ax.sx(3000), yl0 = ax.sy(Peq(0)), yl1 = ax.sy(Peq(3000));
        ctx.fillStyle = rgba(col.pos, 0.1); ctx.beginPath(); ctx.moveTo(x0, box.y); ctx.lineTo(x1, box.y); ctx.lineTo(x1, yl1); ctx.lineTo(x0, yl0); ctx.closePath(); ctx.fill();
        ctx.fillStyle = rgba(col.neg, 0.1); ctx.beginPath(); ctx.moveTo(x0, box.y + box.h); ctx.lineTo(x1, box.y + box.h); ctx.lineTo(x1, yl1); ctx.lineTo(x0, yl0); ctx.closePath(); ctx.fill();
        // ΔG iso-lines (the same linear ΔG)
        clipBox(ctx, box);
        [-8, -6, -4, -2, 2, 4, 6, 8].forEach((gv) => {
          const off = -gv / 1.88; ctx.strokeStyle = rgba(gv > 0 ? col.neg : col.pos, 0.22); ctx.lineWidth = 1; ctx.setLineDash([3, 5]);
          ctx.beginPath(); ctx.moveTo(x0, ax.sy(Peq(0) + off)); ctx.lineTo(x1, ax.sy(Peq(3000) + off)); ctx.stroke();
        });
        ctx.setLineDash([]); ctx.restore();
        ctx.strokeStyle = col.fg; ctx.lineWidth = 2.5; ctx.beginPath(); ctx.moveTo(x0, yl0); ctx.lineTo(x1, yl1); ctx.stroke();
        draw.text(ctx, 'ΔG = 0', x1 - 6, yl1 - 10, { size: 13, color: col.fg, align: 'right' });
        draw.text(ctx, 'ΔG = −4', x1 - 6, ax.sy(Peq(3000) + 4 / 1.88) - 6, { size: 13, color: rgba(col.pos, 0.8), align: 'right' });
        draw.text(ctx, 'ΔG = +4 kJ/mol', x1 - 6, ax.sy(Peq(3000) - 4 / 1.88) + 16, { size: 13, color: rgba(col.neg, 0.9), align: 'right' });
        draw.text(ctx, 'DIAMOND stable', box.x + 16, box.y + 28, { size: 17, color: col.pos, weight: 500, font: 'display' });
        draw.text(ctx, 'GRAPHITE stable', box.x + box.w - 16, box.y + box.h - 18, { size: 17, color: col.neg, weight: 500, font: 'display', align: 'right' });
        // reference points
        [[25, 0.0001, 'ambient'], [1400, 6.0, 'HPHT'], [1200, 5.0, 'mantle']].forEach(([T, P, l]) => {
          const x = ax.sx(T), y = ax.sy(P); ctx.strokeStyle = rgba(col.fg2, 0.7); ctx.lineWidth = 1.2; ctx.beginPath(); ctx.arc(x, y, 4.5, 0, 7); ctx.stroke();
          const lo = l === 'mantle'; draw.text(ctx, l, x + (lo ? 2 : l === 'ambient' ? 18 : -10), y + (lo ? 24 : l === 'ambient' ? -30 : -10), { size: 13, color: col.muted, align: lo || l === 'ambient' ? 'left' : 'right' });
        });
        // state point and its distance to equilibrium (∝ ΔG)
        const g = dG(st.T, st.P), px = ax.sx(st.T), py = ax.sy(st.P), pe = ax.sy(Peq(st.T));
        draw.arrow(ctx, px, py, px, pe, { color: g > 0 ? col.neg : col.pos, width: 2, dash: [4, 4], head: 8 });
        const pulse = api.reduceMotion ? 0 : 0.5 + 0.5 * Math.sin(t * 3.5);
        ctx.strokeStyle = rgba(g > 0 ? col.neg : col.pos, 0.5 * (1 - pulse)); ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(px, py, 10 + 14 * pulse, 0, 7); ctx.stroke();
        draw.dot(ctx, px, py, 7, g > 0 ? col.neg : col.pos, 3.5);
        draw.text(ctx, 'drag me', px + 18, Math.min(py + 22, box.y + box.h - 12), { size: 13, color: col.muted });
        // 3D crossfade
        if (T3) {
          const target = phase === 'dia' ? 1 : 0; mix += (target - mix) * Math.min(1, dt * 5);
          const set = (grp, a) => { grp.visible = a > 0.01; grp.userData.mA.opacity = a; grp.userData.mB.opacity = 0.6 * a; const sc = 0.8 + 0.2 * a; grp.scale.set(sc, sc, sc); };
          set(groups.gra, 1 - mix); set(groups.dia, mix);
          T3.render(dt);
        }
      });
    },
  };

  /* ======================================================================
     5. Age hardening of c-Ti1−xAlxN — Cahn–Hilliard spinodal decomposition
     ====================================================================== */
  function makeFFT2(n) {
    const levels = Math.round(Math.log2(n)), rev = new Uint32Array(n);
    for (let i = 0; i < n; i++) { let r = 0; for (let b = 0; b < levels; b++) r |= ((i >> b) & 1) << (levels - 1 - b); rev[i] = r; }
    const cs = new Float64Array(n / 2), sn = new Float64Array(n / 2);
    for (let i = 0; i < n / 2; i++) { cs[i] = Math.cos((2 * Math.PI * i) / n); sn[i] = Math.sin((2 * Math.PI * i) / n); }
    function fft1(re, im, off, stride, inv) {
      for (let i = 0; i < n; i++) { const j = rev[i]; if (j > i) { const a = off + i * stride, b = off + j * stride; let t = re[a]; re[a] = re[b]; re[b] = t; t = im[a]; im[a] = im[b]; im[b] = t; } }
      for (let size = 2; size <= n; size <<= 1) {
        const half = size >> 1, step = n / size;
        for (let i = 0; i < n; i += size) for (let j = 0; j < half; j++) {
          const k = j * step, wr = cs[k], wi = inv ? sn[k] : -sn[k];
          const a = off + (i + j) * stride, b = off + (i + j + half) * stride;
          const tr = re[b] * wr - im[b] * wi, ti = re[b] * wi + im[b] * wr;
          re[b] = re[a] - tr; im[b] = im[a] - ti; re[a] += tr; im[a] += ti;
        }
      }
    }
    return function (re, im, inv) {
      for (let r = 0; r < n; r++) fft1(re, im, r * n, 1, inv);
      for (let q = 0; q < n; q++) fft1(re, im, q, n, inv);
      if (inv) { const s = 1 / (n * n); for (let i = 0; i < n * n; i++) { re[i] *= s; im[i] *= s; } }
    };
  }
  const tialnSlide = {
    title: 'Age hardening of c-Ti₁₋ₓAlₓN',
    layout: 'wide',
    html: R`
<ul class="c01-sm" style="gap:6px">
  <li>Diamond is generally <span class="hot">not</span> used to cut steel: at 1000–1500 K it reacts with iron. Commercial coatings: TiN, TiCN, TiAlN.</li>
  <li>c-Ti₁₋ₓAlₓN becomes <strong>harder</strong> while used at ≈ 900 °C. Why?</li>
  <li><strong>Spinodal decomposition</strong> into coherent <span class="neg">c-TiN</span> and <span class="pos">c-AlN</span> nanodomains.</li>
</ul>
<div class="c01-eqs">
<div class="eq">\[ \frac{\partial c}{\partial t}=\nabla^2\Big[f'(c)-\kappa\nabla^2 c\Big] \]</div>
<div class="eq">\[ f=\tfrac12(\theta-1)\,\phi^2+\tfrac14\phi^4,\quad \phi=2c-1 \]</div>
</div>
<p class="c01-sm" style="font-size:18px">Unstable where \(f''(c)<0\) — inputs for \(f\) come from DFT mixing energies.</p>
<small>Model: dimensionless Cahn–Hilliard phase field, θ = T/T<sub>c</sub>, κ = 4. <span class="cite">Abrikosov et al., Materials 4, 1599 (2011); Shulumba et al., PRL 117, 205502 (2016).</span></small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const n = 128, NN = n * n, fft2 = makeFFT2(n), rng = api.num.rng(3);
      const C = new Float64Array(NN), Cr = new Float64Array(NN), Ci = new Float64Array(NN), Gr = new Float64Array(NN), Gi = new Float64Array(NN), K2 = new Float64Array(NN);
      for (let r = 0; r < n; r++) for (let q = 0; q < n; q++) { const kx = (2 * Math.PI * (q < n / 2 ? q : q - n)) / n, ky = (2 * Math.PI * (r < n / 2 ? r : r - n)) / n; K2[r * n + q] = kx * kx + ky * ky; }
      const kappa = 4, A = 7;
      let x = 0.5, theta = 0.55, time = 0, domain = 0;
      const off = document.createElement('canvas'); off.width = n; off.height = n;
      const octx = off.getContext('2d'), img = octx.createImageData(n, n);
      const hist = new Float64Array(40);
      function restart() {
        for (let i = 0; i < NN; i++) { C[i] = x + 0.01 * (rng() - 0.5) * 2; Cr[i] = C[i]; Ci[i] = 0; }
        fft2(Cr, Ci, false); time = 0; domain = 0;
      }
      function step(dt) {
        for (let i = 0; i < NN; i++) { const p = 2 * C[i] - 1; Gr[i] = 2 * ((theta - 1) * p + p * p * p); Gi[i] = 0; }
        fft2(Gr, Gi, false);
        for (let i = 0; i < NN; i++) {
          const k2 = K2[i], den = 1 + dt * A * k2 + dt * kappa * k2 * k2, num = 1 + dt * A * k2;
          Cr[i] = (Cr[i] * num - dt * k2 * Gr[i]) / den; Ci[i] = (Ci[i] * num - dt * k2 * Gi[i]) / den;
          Gr[i] = Cr[i]; Gi[i] = Ci[i];
        }
        fft2(Gr, Gi, true);
        for (let i = 0; i < NN; i++) C[i] = Gr[i];
        time += dt;
      }
      const fpp = (cc) => { const p = 2 * cc - 1; return 4 * ((theta - 1) + 3 * p * p); };
      const fval = (cc) => { const p = 2 * cc - 1; return 0.5 * (theta - 1) * p * p + 0.25 * p * p * p * p; };
      const sx = api.slider({ label: 'x (Al)', min: 0.1, max: 0.9, step: 0.01, value: x, onInput: (v) => { x = v; restart(); } });
      const st = api.slider({ label: 'θ = T/T<sub>c</sub>', min: 0.2, max: 1.2, step: 0.01, value: theta, onInput: (v) => { theta = v; } });
      api.button('↻ quench again', () => restart(), { primary: true });
      restart();
      // click on the phase diagram → (x, θ)
      let pd = null, drag = false;
      const pick = (e) => { if (!pd) return; const p = c.pointer(e); if (p.x < pd.box.x - 10 || p.x > pd.box.x + pd.box.w + 10 || p.y < pd.box.y - 10 || p.y > pd.box.y + pd.box.h + 10) return false; sx.set(+clamp(pd.ix(p.x), 0.1, 0.9).toFixed(2)); st.set(+clamp(pd.iy(p.y), 0.2, 1.2).toFixed(2)); return true; };
      c.cv.addEventListener('pointerdown', (e) => { if (pick(e) !== false) { drag = true; c.cv.setPointerCapture(e.pointerId); } });
      c.cv.addEventListener('pointermove', (e) => { if (drag) pick(e); });
      c.cv.addEventListener('pointerup', () => { drag = false; });
      let frame = 0;
      api.raf(() => {
        frame++;
        const nst = api.reduceMotion ? (frame % 3 === 0 ? 1 : 0) : 2;
        for (let s = 0; s < nst; s++) step(Math.min(2, 0.3 + 0.004 * time));
        if (frame % 8 === 0) { let sk = 0, sw = 0; for (let i = 1; i < NN; i++) { const p = Cr[i] * Cr[i] + Ci[i] * Ci[i]; sw += p; sk += p * Math.sqrt(K2[i]); } domain = sw > 1e-12 ? (2 * Math.PI) / (sk / sw) : 0; }
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        // heatmap: φ scaled by the equilibrium value ±√(1−θ)
        const phEq = theta < 1 ? Math.sqrt(1 - theta) : 0.35, d = img.data;
        hist.fill(0);
        for (let i = 0; i < NN; i++) {
          const v = clamp((2 * C[i] - 1) / phEq, -1, 1), cc = api.cmap.phase(v);
          d[4 * i] = cc[0]; d[4 * i + 1] = cc[1]; d[4 * i + 2] = cc[2]; d[4 * i + 3] = 255;
          const b = Math.floor(clamp(C[i], 0, 0.9999) * 40); hist[b]++;
        }
        octx.putImageData(img, 0, 0);
        const S = Math.min(h - 70, w * 0.56), hx = 18, hy = 40;
        ctx.save(); rrect(ctx, hx, hy, S, S, 10); ctx.clip(); ctx.imageSmoothingEnabled = true; ctx.drawImage(off, hx, hy, S, S); ctx.restore();
        ctx.strokeStyle = col.line2; ctx.lineWidth = 1; rrect(ctx, hx, hy, S, S, 10); ctx.stroke();
        draw.text(ctx, '■ c-TiN-rich', hx, hy - 12, { size: 14, color: col.neg });
        draw.text(ctx, '■ c-AlN-rich', hx + 130, hy - 12, { size: 14, color: col.pos });
        draw.text(ctx, `t = ${time.toFixed(0)}`, hx + S, hy - 12, { size: 14, color: col.fg2, align: 'right' });
        // right column: phase diagram + free energy
        const rx = hx + S + 74, rw = w - rx - 22, h1 = (h - 120) * 0.5;
        const pbox = { x: rx, y: 40, w: rw, h: h1 };
        pd = draw.axes(ctx, pbox, { xmin: 0, xmax: 1, ymin: 0, ymax: 1.25, xticks: [0, 0.5, 1], yticks: [0, 0.5, 1], ylabel: 'θ = T/Tc', xlabel: 'x' });
        const xs = api.num.linspace(0.001, 0.999, 120);
        const bin = Float64Array.from(xs, (q) => 1 - (2 * q - 1) ** 2), spn = Float64Array.from(xs, (q) => 1 - 3 * (2 * q - 1) ** 2);
        clipBox(ctx, pbox);
        draw.path(ctx, xs, bin, pd, { color: col.ok, width: 2, fill: rgba(col.violet, 0.12), base: 0 });
        draw.path(ctx, xs, spn, pd, { color: col.hot, width: 2, fill: rgba(col.hot, 0.14), base: 0 });
        ctx.restore();
        draw.text(ctx, 'binodal', pd.sx(0.5), pd.sy(1.0) - 8, { size: 13, color: col.ok, align: 'center' });
        draw.text(ctx, 'spinodal', pd.sx(0.5), pd.sy(0.35), { size: 13, color: col.hot, align: 'center' });
        draw.dot(ctx, pd.sx(x), pd.sy(theta), 6, col.fg, 3);
        // f(c) and the composition histogram
        const fbox = { x: rx, y: 40 + h1 + 70, w: rw, h: h - (40 + h1 + 70) - 50 };
        const fy = Float64Array.from(xs, fval); let fmin = Infinity, fmax = -Infinity; fy.forEach((v) => { fmin = Math.min(fmin, v); fmax = Math.max(fmax, v); });
        const pad = (fmax - fmin) * 0.12 + 1e-3;
        const fa = draw.axes(ctx, fbox, { xmin: 0, xmax: 1, ymin: fmin - pad, ymax: fmax + pad, xticks: [0, 0.5, 1], yticks: [], ylabel: 'f(c)  ·  histogram of c', xlabel: 'c' });
        let hm = 1; for (let i = 0; i < 40; i++) hm = Math.max(hm, hist[i]);
        for (let i = 0; i < 40; i++) { const hh = (hist[i] / hm) * fbox.h * 0.9; ctx.fillStyle = rgba(i < 20 ? col.neg : col.pos, 0.35); ctx.fillRect(fbox.x + (i / 40) * fbox.w + 1, fbox.y + fbox.h - hh, fbox.w / 40 - 2, hh); }
        draw.path(ctx, xs, fy, fa, { color: col.fg2, width: 2 });
        // spinodal part of f highlighted
        ctx.save(); ctx.strokeStyle = col.hot; ctx.lineWidth = 3; ctx.beginPath(); let on = false;
        for (let i = 0; i < xs.length; i++) { if (fpp(xs[i]) < 0) { const X = fa.sx(xs[i]), Y = fa.sy(fy[i]); on ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); on = true; } else on = false; }
        ctx.stroke(); ctx.restore();
        if (theta < 1) { const pe = Math.sqrt(1 - theta); [(1 - pe) / 2, (1 + pe) / 2].forEach((q) => draw.dot(ctx, fa.sx(q), fa.sy(fval(q)), 4.5, col.ok, 3)); }
        ctx.strokeStyle = rgba(col.fg, 0.6); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(fa.sx(x), fbox.y); ctx.lineTo(fa.sx(x), fbox.y + fbox.h); ctx.stroke(); ctx.setLineDash([]);
        if (frame % 6 === 1) {
          const f2 = fpp(x), state = theta >= 1 ? '<b style="color:var(--fg)">single phase (θ ≥ 1)</b>' : f2 < 0 ? '<b style="color:var(--hot)">unstable → spinodal decomposition</b>' : '<b style="color:var(--violet)">metastable → needs nucleation</b>';
          api.out(`<span><span class="tag">f″(x) =</span> <b>${f2.toFixed(2)}</b></span><span>${state}</span><span><span class="tag">domain size ≈</span> <b>${domain > 0 && domain < 200 ? domain.toFixed(1) : '—'}</b> <span class="tag">grid units</span></span><span><span class="tag">⟨c⟩ =</span> <b>${x.toFixed(2)}</b> <span class="tag">(conserved)</span></span>`);
        }
      });
    },
  };

  /* ======================================================================
     6. Near room-temperature superconductor LaH10
     ====================================================================== */
  function lah10Cage(xf) {
    const fcc = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]], L = [0, 0, 0.5], pts = [];
    const add = (p, type) => {
      for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) for (let k = -1; k <= 1; k++) for (const f of fcc) {
        const q = [p[0] + f[0] + i - L[0], p[1] + f[1] + j - L[1], p[2] + f[2] + k - L[2]];
        if (Math.hypot(q[0], q[1], q[2]) < 0.47 && !pts.some((o) => Math.hypot(o.f[0] - q[0], o.f[1] - q[1], o.f[2] - q[2]) < 1e-6)) pts.push({ f: q, type });
      }
    };
    for (const a of [-1, 1]) for (const b of [-1, 1]) for (const cc of [-1, 1]) { add([a * xf, b * xf, cc * xf], '32f'); add([a * 0.25, b * 0.25, cc * 0.25], '8c'); }
    const edges = [];
    for (let i = 0; i < pts.length; i++) for (let j = i + 1; j < pts.length; j++) { const p = pts[i].f, q = pts[j].f; if (Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) < 0.27) edges.push([i, j]); }
    return { pts, edges };
  }
  const lahSlide = {
    title: 'Near room-temperature superconductors',
    layout: 'wide',
    html: R`
<ul class="c01-sm" style="gap:6px">
  <li><strong>Lanthanum hydrides under high pressure.</strong> A structure-searching approach + DFT predicted LaH₁₀ with \(T_c\) close to room temperature at ≈ 200 GPa.</li>
  <li>Since verified experimentally: \(T_c\) ≈ 250–260 K at ≈ 170–190 GPa.</li>
  <li>Each La sits in an H₃₂ clathrate cage (Fm\(\bar3\)m).</li>
</ul>
<div class="eq" style="font-size:18px"><div class="eq-label">Allen–Dynes (McMillan) estimate · inputs from DFT electron–phonon calculations</div>
\[ T_c=\frac{\omega_{\log}}{1.2}\exp\!\Big[\frac{-1.04(1+\lambda)}{\lambda-\mu^*(1+0.62\lambda)}\Big] \]</div>
<small>λ, ω<sub>log</sub> sliders are illustrative inputs (μ* = 0.10); cage geometry schematic, a(P) from a Murnaghan EOS anchored at a ≈ 5.1 Å near 170 GPa.</small>
<small class="cite">Liu et al., PNAS 114, 6990 (2017); Somayazulu et al., PRL 122, 027001 (2019); Drozdov et al., Nature 569, 528 (2019).</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const left = sub(api, 'left:0;top:0;width:56%;height:100%');
      const right = sub(api, 'right:0;top:0;width:44%;height:100%');
      const c = api.canvas(right);
      let P = 170, lam = 2.2, wlog = 1300;
      const mu = 0.1;
      const aOfP = (p) => 5.10 * Math.pow((1 + (4 * p) / 150) / (1 + (4 * 170) / 150), -1 / 12);   // Murnaghan, B0 = 150 GPa, B0' = 4 (schematic)
      const Tc = () => { const den = lam - mu * (1 + 0.62 * lam); return den > 0 ? (wlog / 1.2) * Math.exp((-1.04 * (1 + lam)) / den) : 0; };
      const cage = lah10Cage(0.12);
      const T3 = api.three(left, { z: 7.2, fov: 36, spin: 0.22 });
      hud(left, 'La (violet) · H₃₂ cage — schematic', '');
      let Hm = [], Bm = [], base = [], dir = [], ph = [], THREE = null;
      if (T3) {
        THREE = T3.THREE; lights(T3);
        const tex = glowTex(api, THREE);
        const la = new THREE.Mesh(new THREE.SphereGeometry(0.42, 32, 24), new THREE.MeshStandardMaterial({ color: col.violet, emissive: new THREE.Color(col.violet).multiplyScalar(0.35), roughness: 0.3, metalness: 0.2 }));
        T3.root.add(la); T3.root.add(glowSprite(THREE, tex, col.violet, 2.6, 0.55));
        const hg = new THREE.SphereGeometry(0.12, 18, 12), hm = new THREE.MeshStandardMaterial({ color: DFT.theme === 'dark' ? '#f2f5ff' : '#f7fbfa', emissive: new THREE.Color(col.neg).multiplyScalar(DFT.theme === 'dark' ? 0.3 : 0.12), roughness: 0.25 });
        const bg = new THREE.CylinderGeometry(0.028, 0.028, 1, 8), bm = new THREE.MeshStandardMaterial({ color: col.neg, emissive: new THREE.Color(col.neg).multiplyScalar(0.3), transparent: true, opacity: 0.75 });
        const rng = api.num.rng(9);
        cage.pts.forEach(() => {
          const m = new THREE.Mesh(hg, hm); T3.root.add(m); Hm.push(m);
          const sp = glowSprite(THREE, tex, col.neg, 0.55, 0.35); m.add(sp);
          let u = [rng.gauss(), rng.gauss(), rng.gauss()]; const L = Math.hypot(u[0], u[1], u[2]) || 1; dir.push(u.map((v) => v / L)); ph.push(rng() * 6.283);
        });
        cage.edges.forEach(() => { const m = new THREE.Mesh(bg, bm); T3.root.add(m); Bm.push(m); });
        base = cage.pts.map(() => new THREE.Vector3());
      }
      function out() {
        const a = aOfP(P);
        const dLa = Math.min(...cage.pts.map((p) => Math.hypot(p.f[0], p.f[1], p.f[2]))) * a;
        let dHH = Infinity; cage.edges.forEach(([i, j]) => { const p = cage.pts[i].f, q = cage.pts[j].f; dHH = Math.min(dHH, Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) * a); });
        api.out(`<span><span class="tag">a ≈</span> <b>${a.toFixed(2)} Å</b></span><span><span class="tag">La–H ≈</span> <b>${dLa.toFixed(2)} Å</b></span><span><span class="tag">H–H ≈</span> <b>${dHH.toFixed(2)} Å</b></span><span><span class="tag">T<sub>c</sub> (Allen–Dynes) =</span> <b style="color:var(--pos)">${Tc().toFixed(0)} K</b></span>`);
      }
      api.slider({ label: 'P (GPa)', min: 120, max: 300, step: 1, value: P, fmt: (v) => v.toFixed(0), onInput: (v) => { P = v; out(); } });
      api.slider({ label: 'λ', min: 0.5, max: 3.5, step: 0.05, value: lam, onInput: (v) => { lam = v; out(); } });
      api.slider({ label: 'ω<sub>log</sub> (K)', min: 400, max: 2000, step: 10, value: wlog, fmt: (v) => v.toFixed(0), onInput: (v) => { wlog = v; out(); } });
      out();
      const tmp = THREE ? [new THREE.Vector3(), new THREE.Vector3()] : null;
      api.raf((t, dt) => {
        // 3D: cage scales with a(P); H atoms vibrate (amplitude ∝ 1/√ω, frequency ∝ ω, slowed for display)
        if (T3) {
          const s = 0.62, a = aOfP(P) * s, amp = api.reduceMotion ? 0 : 0.11 * Math.sqrt(1000 / wlog), w = 2 * Math.PI * 0.7 * (wlog / 1000);
          cage.pts.forEach((p, i) => { const q = Math.sin(w * t + ph[i]) * amp; base[i].set(p.f[0] * a + dir[i][0] * q, p.f[1] * a + dir[i][1] * q, p.f[2] * a + dir[i][2] * q); Hm[i].position.copy(base[i]); });
          cage.edges.forEach(([i, j], k) => { tmp[0].copy(base[i]); tmp[1].copy(base[j]); placeBond(THREE, Bm[k], tmp[0], tmp[1]); });
          T3.render(dt);
        }
        // T_c vs P with literature points
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 64, y: 50, w: w - 84, h: h - 116 };
        const ax = draw.axes(ctx, box, { xmin: 100, xmax: 300, ymin: 0, ymax: 340, xticks: 4, yticks: 6, xlabel: 'P (GPa)', ylabel: 'Tc (K)' });
        ctx.setLineDash([6, 5]); ctx.strokeStyle = rgba(col.hot, 0.8); ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(box.x, ax.sy(293)); ctx.lineTo(box.x + box.w, ax.sy(293)); ctx.stroke();
        draw.text(ctx, 'room temperature', box.x + 6, ax.sy(293) - 7, { size: 13, color: col.hot });
        const tc = Tc();
        ctx.strokeStyle = rgba(col.pos, 0.9); ctx.beginPath(); ctx.moveTo(box.x, ax.sy(tc)); ctx.lineTo(box.x + box.w, ax.sy(tc)); ctx.stroke(); ctx.setLineDash([]);
        draw.text(ctx, `Allen–Dynes: ${tc.toFixed(0)} K`, box.x + box.w - 4, ax.sy(Math.min(tc, 330)) + (tc > 270 && tc < 300 ? 18 : -7), { size: 13, color: col.pos, align: 'right' });
        // pressure cursor
        ctx.strokeStyle = rgba(col.violet, 0.8); ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(ax.sx(P), box.y); ctx.lineTo(ax.sx(P), box.y + box.h); ctx.stroke();
        // literature (≈)
        const liu = ax.sx(210);
        ctx.strokeStyle = col.fg; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(liu, ax.sy(274)); ctx.lineTo(liu, ax.sy(286)); ctx.stroke();
        ctx.beginPath(); ctx.arc(liu, ax.sy(280), 6, 0, 7); ctx.stroke();
        draw.text(ctx, 'DFT prediction', liu + 12, ax.sy(280) + 2, { size: 13, color: col.fg });
        draw.text(ctx, '(Liu 2017)', liu + 12, ax.sy(280) + 22, { size: 13, color: col.muted });
        draw.dot(ctx, ax.sx(170), ax.sy(250), 6, col.ok, 3);
        draw.text(ctx, 'Drozdov 2019', ax.sx(170) - 8, ax.sy(250) + 22, { size: 13, color: col.ok, align: 'right' });
        ctx.strokeStyle = col.ok; ctx.beginPath(); ctx.moveTo(ax.sx(180), ax.sy(260)); ctx.lineTo(ax.sx(200), ax.sy(260)); ctx.stroke();
        draw.dot(ctx, ax.sx(190), ax.sy(260), 6, col.ok, 3);
        draw.text(ctx, 'Somayazulu 2019', ax.sx(190) + 4, ax.sy(260) + 24, { size: 13, color: col.ok });
        draw.text(ctx, 'all literature values ≈', box.x + box.w, h - 12, { size: 13, color: col.muted, align: 'right' });
      });
    },
  };

  /* ======================================================================
     7. DFT-derived properties (model curves)
     ====================================================================== */
  function wl2rgb(l) {
    let r = 0, g = 0, b = 0;
    if (l < 440) { r = -(l - 440) / 60; b = 1; } else if (l < 490) { g = (l - 440) / 50; b = 1; } else if (l < 510) { g = 1; b = -(l - 510) / 20; }
    else if (l < 580) { r = (l - 510) / 70; g = 1; } else if (l < 645) { r = 1; g = -(l - 645) / 65; } else r = 1;
    const f = l < 420 ? 0.3 + (0.7 * (l - 380)) / 40 : l > 700 ? 0.3 + (0.7 * (780 - l)) / 80 : 1;
    return [Math.round(255 * Math.pow(r * f, 0.8)), Math.round(255 * Math.pow(g * f, 0.8)), Math.round(255 * Math.pow(b * f, 0.8))];
  }
  const propsSlide = {
    title: 'DFT-derived materials properties',
    html: R`
<p class="c01-sm" style="font-size:19px">Beyond thermodynamics, DFT gives access to many physical and chemical properties of condensed matter:</p>
<ul class="c01-props">
  <li data-p="struct"><b>Structural</b> — lattice parameters, chemical bonds</li>
  <li data-p="elec"><b>Electronic</b> — electron-density maps, band structure</li>
  <li data-p="elast"><b>Elastic</b> — elastic constants and moduli</li>
  <li data-p="vib"><b>Vibrational</b> — phonon dispersion, Raman spectra</li>
  <li data-p="opt"><b>Optical</b> — transmission, reflection, absorption</li>
</ul>
<p class="c01-sm" style="font-size:18px">Not only crystals: clusters, nanoparticles and molecules too — e.g. designing a ZnO/Cu catalyst for CO₂ → methanol, or protein–drug interactions.</p>
<div class="callout neg" style="font-size:18px">How do DFT properties compare with experiment? Lattice parameters typically agree within a few per cent.</div>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const eqDiv = document.createElement('div'); eqDiv.className = 'c01-teq'; api.viz.appendChild(eqDiv);
      const holder = document.createElement('div'); holder.style.display = 'contents';
      let key = 'struct', p = 0;
      const GPa = 1 / 160.2177; // eV/Å³
      const P = {
        struct: {
          eq: R`E(V)=E_0+\tfrac{9V_0B_0}{16}\Big\{\big[(\tfrac{V_0}{V})^{\frac23}-1\big]^3B_0'+\big[(\tfrac{V_0}{V})^{\frac23}-1\big]^2\big[6-4(\tfrac{V_0}{V})^{\frac23}\big]\Big\}`,
          sl: { label: 'B₀ (GPa)', min: 40, max: 300, step: 1, value: 140, fmt: (v) => v.toFixed(0) },
          draw(ctx, w, h, t) {
            const V0 = 11.8, Bp = 5, B = p * GPa;
            const E = (V) => { const y = Math.pow(V0 / V, 2 / 3) - 1; return ((9 * V0 * B) / 16) * (y * y * y * Bp + y * y * (6 - 4 * Math.pow(V0 / V, 2 / 3))); };
            const box = { x: 80, y: 96, w: w - 110, h: h * 0.5 - 58 };
            const ax = draw.axes(ctx, box, { xmin: 8.5, xmax: 16, ymin: 0, ymax: 0.6, xlabel: 'V (Å³/atom)', ylabel: 'E − E₀ (eV/atom)' });
            const xs = api.num.linspace(8.5, 16, 200), ys = Float64Array.from(xs, E);
            clipBox(ctx, box); draw.path(ctx, xs, ys, ax, { color: col.pos, width: 3, fill: rgba(col.pos, 0.08) }); ctx.restore();
            const V = V0 + 2.4 * Math.sin(t * 0.9);
            draw.dot(ctx, ax.sx(V), ax.sy(Math.min(0.6, E(V))), 6, col.fg, 3);
            ctx.setLineDash([4, 4]); ctx.strokeStyle = rgba(col.ok, 0.7); ctx.beginPath(); ctx.moveTo(ax.sx(V0), box.y); ctx.lineTo(ax.sx(V0), box.y + box.h); ctx.stroke(); ctx.setLineDash([]);
            draw.text(ctx, 'V₀ (equilibrium)', ax.sx(V0) + 6, box.y + 14, { size: 13, color: col.ok });
            // fcc face breathing with a = (4V)^{1/3}
            const a = Math.cbrt(4 * V), a0 = Math.cbrt(4 * V0), sc = (h * 0.34) / 4.6, cx = w / 2, cy = h * 0.79;
            ctx.setLineDash([5, 5]); ctx.strokeStyle = rgba(col.ok, 0.6); ctx.strokeRect(cx - (a0 * sc) / 2, cy - (a0 * sc) / 2, a0 * sc, a0 * sc); ctx.setLineDash([]);
            ctx.strokeStyle = rgba(col.pos, 0.8); ctx.lineWidth = 2; ctx.strokeRect(cx - (a * sc) / 2, cy - (a * sc) / 2, a * sc, a * sc);
            [[-1, -1], [1, -1], [-1, 1], [1, 1], [0, 0]].forEach(([u, v]) => draw.dot(ctx, cx + (u * a * sc) / 2, cy + (v * a * sc) / 2, 10, col.pos, 2.5));
            draw.text(ctx, `a = (4V)^⅓ = ${a.toFixed(2)} Å`, cx + (a0 * sc) / 2 + 30, cy, { size: 15, color: col.fg2 });
            draw.text(ctx, `a₀ = ${a0.toFixed(3)} Å`, cx + (a0 * sc) / 2 + 30, cy + 22, { size: 15, color: col.ok });
            return `<span><span class="tag">B₀ =</span> <b>${p.toFixed(0)} GPa</b></span><span><span class="tag">V₀ =</span> <b>11.8 Å³</b></span><span><span class="tag">a₀ = (4V₀)<sup>1/3</sup> =</span> <b>${a0.toFixed(3)} Å</b></span><span class="tag">model: Cu-like fcc, B₀′ = 5</span>`;
          },
        },
        elec: {
          eq: R`E_\pm(k)=\pm\sqrt{\Delta^2+4t^2\cos^2(ka/2)}`,
          sl: { label: 'Δ (eV)', min: 0, max: 1.5, step: 0.01, value: 0.5 },
          draw(ctx, w, h, t) {
            const tt = 1, D = p, E = (k) => Math.sqrt(D * D + 4 * tt * tt * Math.cos(k / 2) ** 2);
            const box = { x: 80, y: 96, w: w - 110, h: h * 0.5 - 58 };
            const ax = draw.axes(ctx, box, { xmin: -Math.PI, xmax: Math.PI, ymin: -2.6, ymax: 2.6, xticks: [-Math.PI, 0, Math.PI], fmtX: (v) => (v < -1 ? '−π/a' : v > 1 ? 'π/a' : 'Γ'), xlabel: 'k', ylabel: 'E (eV)' });
            ctx.fillStyle = rgba(col.hot, 0.08); ctx.fillRect(box.x, ax.sy(D), box.w, ax.sy(-D) - ax.sy(D));
            const xs = api.num.linspace(-Math.PI, Math.PI, 200);
            draw.path(ctx, xs, Float64Array.from(xs, (k) => -E(k)), ax, { color: col.pos, width: 3 });
            draw.path(ctx, xs, Float64Array.from(xs, (k) => E(k)), ax, { color: col.neg, width: 3 });
            draw.text(ctx, 'valence (filled)', box.x + 8, ax.sy(-2.35), { size: 13, color: col.pos });
            draw.text(ctx, 'conduction (empty)', box.x + 8, ax.sy(2.25), { size: 13, color: col.neg });
            if (D > 0.12) draw.text(ctx, `E_g = 2Δ`, ax.sx(Math.PI) - 8, ax.sy(0) + 5, { size: 13, color: col.hot, align: 'right' });
            const k = Math.PI * Math.sin(t * 0.5), e = E(k);
            draw.arrow(ctx, ax.sx(k), ax.sy(-e), ax.sx(k), ax.sy(e), { color: col.fg, width: 2, head: 9 });
            draw.dot(ctx, ax.sx(k), ax.sy(-e), 5, col.pos, 3);
            // chain: valence-state weight on A (−Δ) vs B (+Δ) at this k
            const wA = 0.5 * (1 + D / e), cy = h * 0.8, n = 8, dx = (w - 160) / (n - 1);
            ctx.strokeStyle = rgba(col.fg2, 0.4); ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(80, cy); ctx.lineTo(80 + dx * (n - 1), cy); ctx.stroke();
            for (let i = 0; i < n; i++) { const isA = i % 2 === 0, wt = isA ? wA : 1 - wA; draw.dot(ctx, 80 + i * dx, cy, 6 + 22 * Math.sqrt(wt), isA ? col.pos : col.neg, 2.2); }
            draw.text(ctx, 'A (−Δ)', 80, cy + 50, { size: 13, color: col.pos, align: 'center' });
            draw.text(ctx, 'B (+Δ)', 80 + dx, cy + 50, { size: 13, color: col.neg, align: 'center' });
            draw.text(ctx, `valence-state weight on A at marked k: ${(wA * 100).toFixed(0)} %`, w / 2, cy - 52, { size: 14, color: col.fg2, align: 'center' });
            return `<span><span class="tag">t =</span> <b>1 eV</b></span><span><span class="tag">gap E<sub>g</sub> = 2Δ =</span> <b>${(2 * D).toFixed(2)} eV</b></span><span><span class="tag">transition at k:</span> <b>${(2 * e).toFixed(2)} eV</b></span><span class="tag">model: 1D two-site tight binding</span>`;
          },
        },
        elast: {
          eq: R`\frac{E}{V}=\tfrac12\,C\,\varepsilon^2,\qquad \sigma=\frac{1}{V}\frac{\partial E}{\partial\varepsilon}=C\,\varepsilon`,
          sl: { label: 'C (GPa)', min: 50, max: 500, step: 5, value: 200, fmt: (v) => v.toFixed(0) },
          draw(ctx, w, h, t) {
            const C = p, eps = 0.03 * Math.sin(t * 1.2);
            const box = { x: 80, y: 96, w: w - 110, h: h * 0.5 - 58 };
            const ax = draw.axes(ctx, box, { xmin: -4, xmax: 4, ymin: 0, ymax: 420, xlabel: 'ε (%)', ylabel: 'E/V (MJ/m³)' });
            const xs = api.num.linspace(-4, 4, 160);
            clipBox(ctx, box); draw.path(ctx, xs, Float64Array.from(xs, (e) => 0.5 * C * (e / 100) ** 2 * 1000), ax, { color: col.pos, width: 3, fill: rgba(col.pos, 0.08) }); ctx.restore();
            const u = 0.5 * C * eps * eps * 1000;
            draw.dot(ctx, ax.sx(eps * 100), ax.sy(u), 6, col.fg, 3);
            // strained block (strain drawn ×5)
            const cy = h * 0.79, nx = 7, ny = 4, d0 = 34, ex = 1 + 5 * eps, ey = 1 - 0.3 * 5 * eps, x0 = w / 2 - ((nx - 1) * d0 * ex) / 2, y0 = cy - ((ny - 1) * d0 * ey) / 2;
            ctx.strokeStyle = rgba(col.fg2, 0.35); ctx.lineWidth = 1.5;
            for (let j = 0; j < ny; j++) { ctx.beginPath(); ctx.moveTo(x0, y0 + j * d0 * ey); ctx.lineTo(x0 + (nx - 1) * d0 * ex, y0 + j * d0 * ey); ctx.stroke(); }
            for (let i = 0; i < nx; i++) { ctx.beginPath(); ctx.moveTo(x0 + i * d0 * ex, y0); ctx.lineTo(x0 + i * d0 * ex, y0 + (ny - 1) * d0 * ey); ctx.stroke(); }
            for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) draw.dot(ctx, x0 + i * d0 * ex, y0 + j * d0 * ey, 7, col.neg, 2);
            const sig = C * eps, L = clamp(sig * 4, -70, 70), xr = x0 + (nx - 1) * d0 * ex + 14, xl = x0 - 14;
            if (Math.abs(L) > 3) { draw.arrow(ctx, xr, cy, xr + L, cy, { color: col.pos, width: 3 }); draw.arrow(ctx, xl, cy, xl - L, cy, { color: col.pos, width: 3 }); }
            draw.text(ctx, 'strain drawn ×5', w / 2, cy + 82, { size: 13, color: col.muted, align: 'center' });
            return `<span><span class="tag">ε =</span> <b>${(eps * 100).toFixed(2)} %</b></span><span><span class="tag">σ = Cε =</span> <b>${sig.toFixed(2)} GPa</b></span><span><span class="tag">E/V =</span> <b>${u.toFixed(1)} MJ/m³</b></span><span class="tag">model: uniaxial, harmonic</span>`;
          },
        },
        vib: {
          eq: R`\omega_\pm^2=K\Big(\tfrac1{m_1}+\tfrac1{m_2}\Big)\pm K\sqrt{\Big(\tfrac1{m_1}+\tfrac1{m_2}\Big)^2-\tfrac{4\sin^2(ka/2)}{m_1m_2}}`,
          sl: { label: 'm₂/m₁', min: 1, max: 5, step: 0.05, value: 2.5 },
          draw(ctx, w, h, t) {
            const m1 = 1, m2 = p, K = 1, s = 1 / m1 + 1 / m2;
            const om = (k, sg) => Math.sqrt(Math.max(0, K * s + sg * K * Math.sqrt(Math.max(0, s * s - (4 * Math.sin(k / 2) ** 2) / (m1 * m2)))));
            const box = { x: 80, y: 96, w: w - 110, h: h * 0.5 - 58 };
            const ax = draw.axes(ctx, box, { xmin: -Math.PI, xmax: Math.PI, ymin: 0, ymax: 2.1, xticks: [-Math.PI, 0, Math.PI], fmtX: (v) => (v < -1 ? '−π/a' : v > 1 ? 'π/a' : 'Γ'), xlabel: 'k', ylabel: 'ω (√(K/m₁))' });
            const xs = api.num.linspace(-Math.PI, Math.PI, 200);
            draw.path(ctx, xs, Float64Array.from(xs, (k) => om(k, 1)), ax, { color: col.pos, width: 3 });
            draw.path(ctx, xs, Float64Array.from(xs, (k) => om(k, -1)), ax, { color: col.neg, width: 3 });
            draw.text(ctx, 'optical', ax.sx(0) + 8, ax.sy(om(0, 1)) - 8, { size: 13, color: col.pos });
            draw.text(ctx, 'acoustic', ax.sx(1.9) + 6, ax.sy(om(1.9, -1)) + 18, { size: 13, color: col.neg });
            const k = Math.PI * Math.sin(t * 0.3);
            [1, -1].forEach((sg) => draw.dot(ctx, ax.sx(k), ax.sy(om(k, sg)), 5.5, col.fg, 3));
            // eigenvectors of D(k) → atom displacements (drawn transverse)
            const D11 = (2 * K) / m1, D22 = (2 * K) / m2, cr = -K * (1 + Math.cos(k)) / Math.sqrt(m1 * m2), ci = K * Math.sin(k) / Math.sqrt(m1 * m2);
            const rows = [[1, h * 0.72, col.pos, 'optical'], [-1, h * 0.88, col.neg, 'acoustic']];
            rows.forEach(([sg, cy, cc, name]) => {
              const wv = om(k, sg), lamb = wv * wv;
              let e1r = cr, e1i = ci, e2r = lamb - D11, e2i = 0;
              let nr = Math.hypot(e1r, e1i, e2r);
              if (nr < 1e-6) { if (Math.abs(lamb - D11) < Math.abs(lamb - D22)) { e1r = 1; e1i = 0; e2r = 0; } else { e1r = 0; e1i = 0; e2r = 1; } nr = 1; }
              e1r /= nr; e1i /= nr; e2r /= nr;
              const u1r = e1r / Math.sqrt(m1), u1i = e1i / Math.sqrt(m1), u2r = e2r / Math.sqrt(m2), sc = 16 / Math.max(Math.hypot(u1r, u1i), Math.abs(u2r), 1e-6);
              const ph0 = -wv * t * 2.2, n = 9, dx = (w - 200) / (2 * n);
              ctx.strokeStyle = rgba(col.fg2, 0.25); ctx.lineWidth = 1.2; ctx.beginPath(); ctx.moveTo(150, cy); ctx.lineTo(150 + dx * 2 * n, cy); ctx.stroke();
              for (let j = 0; j < n; j++) {
                const pr = Math.cos(k * j + ph0), pi = Math.sin(k * j + ph0);
                const y1 = (u1r * pr - u1i * pi) * sc, y2 = (u2r * pr) * sc;
                draw.dot(ctx, 150 + dx * (2 * j), cy - y1, 5 * Math.cbrt(m1) + 1, cc, 2);
                draw.dot(ctx, 150 + dx * (2 * j + 1), cy - y2, 5 * Math.cbrt(m2) + 1, rgba(cc, 0.75), 0);
              }
              draw.text(ctx, name, 140, cy + 5, { size: 13, color: cc, align: 'right' });
            });
            return `<span><span class="tag">at marked k:</span> <b>ω<sub>ac</sub> = ${om(k, -1).toFixed(2)}</b> <b>ω<sub>op</sub> = ${om(k, 1).toFixed(2)}</b></span><span><span class="tag">gap at π/a:</span> <b>${Math.sqrt((2 * K) / m2).toFixed(2)} – ${Math.sqrt((2 * K) / m1).toFixed(2)}</b></span><span class="tag">model: diatomic chain (displacements drawn transverse)</span>`;
          },
        },
        opt: {
          eq: R`\alpha(\hbar\omega)\;\propto\;\frac{\sqrt{\hbar\omega-E_g}}{\hbar\omega}\quad(\hbar\omega>E_g)`,
          sl: { label: 'E<sub>g</sub> (eV)', min: 0.5, max: 4, step: 0.01, value: 2.2 },
          draw(ctx, w, h, t) {
            const Eg = p, al = (E) => (E > Eg ? Math.sqrt(E - Eg) / E : 0);
            const box = { x: 80, y: 96, w: w - 110, h: h * 0.5 - 58 };
            const ax = draw.axes(ctx, box, { xmin: 0, xmax: 6, ymin: 0, ymax: 0.75, yticks: [], xlabel: 'ħω (eV)', ylabel: 'α (arb. units)' });
            for (let E = 1.65; E < 3.26; E += 0.02) { const c3 = wl2rgb(1239.84 / E); ctx.fillStyle = `rgba(${c3[0]},${c3[1]},${c3[2]},0.22)`; ctx.fillRect(ax.sx(E), box.y, ax.sx(E + 0.02) - ax.sx(E) + 0.5, box.h); }
            draw.text(ctx, 'visible', ax.sx(2.45), box.y + 14, { size: 13, color: col.fg2, align: 'center' });
            const xs = api.num.linspace(0, 6, 300);
            draw.path(ctx, xs, Float64Array.from(xs, al), ax, { color: col.pos, width: 3, fill: rgba(col.pos, 0.1) });
            ctx.strokeStyle = rgba(col.hot, 0.8); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(Eg), box.y); ctx.lineTo(ax.sx(Eg), box.y + box.h); ctx.stroke(); ctx.setLineDash([]);
            draw.text(ctx, 'E_g', ax.sx(Eg) + 5, box.y + box.h - 8, { size: 13, color: col.hot });
            // light through a slab: T = exp(−α d)
            const cy = h * 0.8, sx0 = w * 0.42, sw = 90, dthick = 14;
            let R2 = 0, G2 = 0, B2 = 0;
            for (let i = 0; i < 7; i++) {
              const l = 400 + i * 50, E = 1239.84 / l, c3 = wl2rgb(l), Tr = Math.exp(-al(E) * dthick), y = cy - 60 + i * 20;
              const phase = api.reduceMotion ? 0 : (t * 120) % 40;
              ctx.strokeStyle = `rgb(${c3[0]},${c3[1]},${c3[2]})`; ctx.lineWidth = 4; ctx.setLineDash([24, 16]); ctx.lineDashOffset = -phase;
              ctx.beginPath(); ctx.moveTo(90, y); ctx.lineTo(sx0, y); ctx.stroke();
              ctx.globalAlpha = Tr; ctx.beginPath(); ctx.moveTo(sx0 + sw, y); ctx.lineTo(w - 70, y); ctx.stroke(); ctx.globalAlpha = 1; ctx.setLineDash([]);
              R2 += c3[0] * Tr; G2 += c3[1] * Tr; B2 += c3[2] * Tr;
            }
            const m = Math.max(R2, G2, B2, 1), br = Math.min(1, m / 600);
            ctx.fillStyle = `rgba(${Math.round((R2 / m) * 255 * br)},${Math.round((G2 / m) * 255 * br)},${Math.round((B2 / m) * 255 * br)},0.85)`;
            rrect(ctx, sx0, cy - 78, sw, 156, 10); ctx.fill(); ctx.strokeStyle = col.line2; ctx.lineWidth = 1; ctx.stroke();
            draw.text(ctx, 'slab', sx0 + sw / 2, cy + 98, { size: 13, color: col.muted, align: 'center' });
            const lam = 1239.84 / Eg, kind = Eg > 3.26 ? 'transparent in the visible' : Eg < 1.65 ? 'absorbs all visible light' : 'coloured (absorbs λ < ' + lam.toFixed(0) + ' nm)';
            return `<span><span class="tag">E<sub>g</sub> =</span> <b>${Eg.toFixed(2)} eV</b></span><span><span class="tag">absorption edge λ = hc/E<sub>g</sub> =</span> <b>${lam.toFixed(0)} nm</b></span><span><b>${kind}</b></span><span class="tag">model: direct gap</span>`;
          },
        },
      };
      const lis = api.$$('.c01-props li');
      api.seg({ label: '', options: [{ value: 'struct', label: 'Structural' }, { value: 'elec', label: 'Electronic' }, { value: 'elast', label: 'Elastic' }, { value: 'vib', label: 'Vibrational' }, { value: 'opt', label: 'Optical' }], value: key, onChange: (v) => choose(v) });
      api.controls.appendChild(holder);
      function choose(k) {
        key = k; const d = P[k];
        lis.forEach((li) => li.classList.toggle('on', li.dataset.p === k));
        holder.innerHTML = ''; p = d.sl.value;
        api.slider(Object.assign({}, d.sl, { onInput: (v) => { p = v; } }), holder);
        api.tex(eqDiv, d.eq, false);
      }
      choose(key);
      api.cleanup(() => lis.forEach((li) => li.classList.remove('on')));
      let frame = 0;
      api.raf((t) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const tt = api.reduceMotion ? 0.8 : t;
        const html = P[key].draw(ctx, w, h, tt);
        if (frame++ % 5 === 0) api.out(html);
      });
    },
  };

  /* ======================================================================
     8. Computational materials design — screening funnel
     ====================================================================== */
  const designSlide = {
    title: 'Computational materials design',
    html: R`
<ol class="c01-sm" style="margin:0;padding-left:1.2em;display:flex;flex-direction:column;gap:8px">
  <li class="step">Select a set of material systems to study.</li>
  <li class="step">Derive (theoretically) their properties with DFT.</li>
  <li class="step">Single out those having the <span class="pos">desired properties</span>, \(p\ge p^*\).</li>
  <li class="step">Evaluate their phase stability from the Gibbs free energy:
    <div style="margin-top:4px">• <span class="hot">unstable</span> (\(\Delta G>0\)) — discard<br>• <span class="ok">stable</span> (\(\Delta G\le 0\)) — search for a synthesis route</div></li>
</ol>
<div class="eq step" style="font-size:19px">\[ \Delta G=G_{\text{candidate}}-\min G_{\text{competing phases}} \]</div>
<small>Model population: random p and ΔG, for illustration only.</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const rng = api.num.rng(21);
      let pStar = 0.6, parts = [], done = [], spawnT = 0, stage = 4;
      api.slider({ label: 'p* (property threshold)', min: 0.1, max: 0.95, step: 0.01, value: pStar, onInput: (v) => { pStar = v; } });
      api.button('↻ restart', () => { parts = []; done = []; });
      api.onStep((n) => { stage = clamp(n, 1, 4); });
      let frame = 0;
      api.raf((t, dt) => {
        frame++;
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const fx = 30, fw = w * 0.44, top = 58, bot = h - 120, bandH = (bot - top) / 4, cx = fx + fw / 2;
        const width = (y) => { const u = clamp((y - top) / (bot - top), 0, 1); return (fw - 20) * (1 - u) + 70 * u; };
        // funnel bands
        const names = ['1 · candidates', '2 · DFT properties', '3 · p ≥ p* ?', '4 · ΔG ≤ 0 ?'], bc = [col.fg2, col.violet, col.pos, col.ok];
        for (let b = 0; b < 4; b++) {
          const y0 = top + b * bandH, y1 = y0 + bandH, w0 = width(y0), w1 = width(y1);
          ctx.beginPath(); ctx.moveTo(cx - w0 / 2, y0); ctx.lineTo(cx + w0 / 2, y0); ctx.lineTo(cx + w1 / 2, y1); ctx.lineTo(cx - w1 / 2, y1); ctx.closePath();
          ctx.fillStyle = rgba(bc[b], b < stage ? 0.1 : 0.03); ctx.fill(); ctx.strokeStyle = rgba(bc[b], b < stage ? 0.55 : 0.15); ctx.lineWidth = 1.2; ctx.stroke();
          draw.text(ctx, names[b], cx, y0 + bandH / 2 + 5, { size: 14, color: rgba(bc[b], b < stage ? 1 : 0.35), align: 'center', weight: 500 });
        }
        // bins
        const binY = bot + 34;
        rrect(ctx, fx, binY, fw * 0.42, 52, 10); ctx.fillStyle = rgba(col.hot, 0.08); ctx.fill(); ctx.strokeStyle = rgba(col.hot, 0.5); ctx.stroke();
        rrect(ctx, fx + fw * 0.58, binY, fw * 0.42, 52, 10); ctx.fillStyle = rgba(col.ok, 0.1); ctx.fill(); ctx.strokeStyle = rgba(col.ok, 0.6); ctx.stroke();
        // spawn candidates
        spawnT += dt;
        while (spawnT > 0.11) { spawnT -= 0.11; if (parts.length < 160) parts.push({ u: rng() - 0.5, y: top + 2, p: rng(), g: 0.06 + 0.1 * rng.gauss(), fate: null, vx: 0, vy: 0, x: 0, a: 1 }); }
        // move
        for (let i = parts.length - 1; i >= 0; i--) {
          const q = parts[i];
          if (!q.fate) {
            q.y += dt * 95; q.x = cx + q.u * width(q.y);
            const lim = top + stage * bandH;
            if (q.y > top + 2 * bandH && !q.seen) { q.seen = true; done.push(q); if (done.length > 900) done.shift(); }
            if (stage >= 3 && q.y > top + 3 * bandH && q.p < pStar) { q.fate = 'p'; q.vx = -60 - 60 * Math.random(); q.vy = 30; }
            else if (stage >= 4 && q.y > bot) { q.fate = q.g > 0 ? 'g' : 'ok'; q.tx = q.fate === 'ok' ? fx + fw * 0.79 + (rng() - 0.5) * fw * 0.3 : fx + fw * 0.21 + (rng() - 0.5) * fw * 0.3; q.t0 = 0; q.x0 = q.x; q.y0 = q.y; }
            else if (q.y > lim) { parts.splice(i, 1); continue; }
          } else if (q.fate === 'p') { q.vy += 300 * dt; q.x += q.vx * dt; q.y += q.vy * dt; q.a -= dt * 1.2; if (q.a <= 0) { parts.splice(i, 1); continue; } }
          else { q.t0 += dt * 1.6; const e = Math.min(1, q.t0); q.x = q.x0 + (q.tx - q.x0) * e; q.y = q.y0 + (binY + 26 - q.y0) * e + Math.sin(Math.PI * e) * -10; if (q.t0 > 1.4) { parts.splice(i, 1); continue; } }
          const cc = q.fate === 'p' ? col.hot : q.fate === 'g' ? col.hot : q.fate === 'ok' ? col.ok : q.y > top + bandH ? col.violet : col.fg2;
          ctx.globalAlpha = Math.max(0, q.a); draw.dot(ctx, q.x, q.y, 3.2, cc, 3); ctx.globalAlpha = 1;
        }
        // counts (with the current threshold)
        let nScr = done.length, nP = 0, nS = 0;
        done.forEach((q) => { if (q.p >= pStar) { nP++; if (q.g <= 0) nS++; } });
        draw.text(ctx, `discard  ${nScr - nS}`, fx + fw * 0.21, binY + 32, { size: 15, color: col.hot, align: 'center', weight: 500 });
        draw.text(ctx, `synthesize  ${nS}`, fx + fw * 0.79, binY + 32, { size: 15, color: col.ok, align: 'center', weight: 500 });
        draw.text(ctx, 'screening funnel', fx, 26, { size: 15, color: col.fg2 });
        // scatter p vs ΔG
        const box = { x: fx + fw + 80, y: 50, w: w - (fx + fw + 80) - 24, h: h - 140 };
        const ax = draw.axes(ctx, box, { xmin: 0, xmax: 1, ymin: -0.25, ymax: 0.35, xticks: [0, 0.5, 1], yticks: 6, xlabel: 'property p', ylabel: 'ΔG (eV/atom)' });
        ctx.fillStyle = rgba(col.ok, 0.1); ctx.fillRect(ax.sx(pStar), ax.sy(0), ax.sx(1) - ax.sx(pStar), ax.sy(-0.25) - ax.sy(0));
        ctx.strokeStyle = rgba(col.pos, 0.9); ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(ax.sx(pStar), box.y); ctx.lineTo(ax.sx(pStar), box.y + box.h); ctx.stroke();
        ctx.strokeStyle = rgba(col.fg2, 0.6); ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(box.x, ax.sy(0)); ctx.lineTo(box.x + box.w, ax.sy(0)); ctx.stroke(); ctx.setLineDash([]);
        draw.text(ctx, 'p*', ax.sx(pStar) + 5, box.y + 14, { size: 13, color: col.pos });
        draw.text(ctx, 'target', box.x + box.w - 6, ax.sy(-0.22), { size: 13, color: col.ok, align: 'right' });
        done.forEach((q) => {
          if (q.p < pStar || stage < 3) { ctx.fillStyle = rgba(col.muted, 0.5); ctx.fillRect(ax.sx(q.p) - 1, box.y + box.h - 8, 2, 8); return; }
          if (stage < 4) { draw.dot(ctx, ax.sx(q.p), box.y + box.h - 16, 2.5, col.pos, 0); return; }
          draw.dot(ctx, ax.sx(q.p), ax.sy(clamp(q.g, -0.25, 0.35)), 3, q.g <= 0 ? col.ok : col.hot, 0);
        });
        draw.text(ctx, 'ΔG only computed for p ≥ p*', box.x + box.w, h - 18, { size: 13, color: col.muted, align: 'right' });
        if (frame % 6 === 0) api.out(`<span><span class="tag">screened</span> <b>${nScr}</b></span><span><span class="tag">p ≥ p*</span> <b>${nP}</b></span><span><span class="tag">stable</span> <b style="color:var(--ok)">${nS}</b></span><span><span class="tag">hit rate</span> <b>${nScr ? ((100 * nS) / nScr).toFixed(1) : '0'} %</b></span>`);
      });
    },
  };

  DFT.chapter({
    n: 1,
    title: 'Introduction to The Field',
    outline: ['What is DFT', 'What can DFT do', 'Carbon allotropes', 'Cutting tools', 'Superconductors', 'Materials design'],
    slides: [courseSlide, whatSlide, scaleSlide, carbonSlide, tialnSlide, lahSlide, propsSlide, designSlide],
  });
})();
