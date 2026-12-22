/* Chapter 2 — Revisiting Quantum Mechanics
 * Slides: duality (double slit) · wave function · Hamiltonian & stationary states · infinite well ·
 *         harmonic oscillator · many-body Hamiltonians (exponential wall) · expectation values */
(function () {
  'use strict';
  const R = String.raw;
  const SUBS = '₀₁₂₃₄₅₆₇₈₉';
  const subn = (n) => String(n).replace(/\d/g, (d) => SUBS[+d]);
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));

  (function () {
    if (document.getElementById('c02-style')) return;
    const s = document.createElement('style'); s.id = 'c02-style';
    s.textContent = `
.c02-sm li{font-size:19px;line-height:1.4}.c02-sm{gap:7px!important}
.c02-p{font-size:19px!important;line-height:1.45!important}
.c02-eqs .eq{font-size:19px;padding:9px 14px}
.c02-eqs{display:flex;flex-direction:column;gap:10px}
.c02-small .eq{font-size:17px}
`;
    document.head.appendChild(s);
  })();

  function rrect(ctx, x, y, w, h, r) { r = Math.min(r, w / 2, h / 2); ctx.beginPath(); ctx.moveTo(x + r, y); ctx.arcTo(x + w, y, x + w, y + h, r); ctx.arcTo(x + w, y + h, x, y + h, r); ctx.arcTo(x, y + h, x, y, r); ctx.arcTo(x, y, x + w, y, r); ctx.closePath(); }
  function clipBox(ctx, b) { ctx.save(); ctx.beginPath(); ctx.rect(b.x, b.y - 1, b.w, b.h + 2); ctx.clip(); }
  /** fill y(x) around a baseline: positive part amber, negative part teal (phase colours) */
  function phaseFill(ctx, xs, ys, ax, base, api, alpha) {
    const { col, rgba } = api, yb = ax.sy(base), n = xs.length;
    [[col.pos, true], [col.neg, false]].forEach(([cc, up]) => {
      ctx.save(); ctx.beginPath();
      if (up) ctx.rect(ax.box.x, ax.box.y - 400, ax.box.w, yb - ax.box.y + 400); else ctx.rect(ax.box.x, yb, ax.box.w, 2000);
      ctx.clip(); ctx.beginPath(); ctx.moveTo(ax.sx(xs[0]), yb);
      for (let i = 0; i < n; i++) ctx.lineTo(ax.sx(xs[i]), ax.sy(base + ys[i]));
      ctx.lineTo(ax.sx(xs[n - 1]), yb); ctx.closePath(); ctx.fillStyle = rgba(cc, alpha); ctx.fill(); ctx.restore();
    });
  }

  /* ======================================================================
     1. Wave–particle duality: electrons through a double slit
     ====================================================================== */
  const dualitySlide = {
    title: 'Wave–particle duality',
    html: R`
<p class="c02-p">In 1925 Erwin Schrödinger proposed an equation for any quantum-mechanical system:</p>
<div class="eq">\[ i\hbar\,\frac{\partial\Psi(\vr,t)}{\partial t}=\Hop\,\Psi(\vr,t) \]</div>
<ul class="c02-sm">
  <li>Every particle may be described as a particle <em>or</em> a wave, \(\lambda = h/p\).</li>
  <li>Electrons do not travel along definite paths — they are distributed throughout space.</li>
</ul>
<div class="eq" style="font-size:18px"><div class="eq-label">double slit · far field (slit spacing d, width a, screen distance L)</div>
\[ I(y)\propto\cos^2\!\Big(\frac{\pi d\,y}{\lambda L}\Big)\,\mathrm{sinc}^2\!\Big(\frac{\pi a\,y}{\lambda L}\Big) \]</div>
<p class="c02-p step">Each electron lands as <span class="pos">one dot</span> — the pattern of many dots is the <span class="neg">wave</span>.</p>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const rng = api.num.rng(4);
      let lam = 1.0, d = 2.0, fast = false;
      const a = 0.4, Lm = 1.0, Ymax = 4, NB = 100;
      const I = (y) => { const u = (Math.PI * d * 1e-6 * y * 1e-3) / (lam * 1e-9 * Lm), v = (Math.PI * a * 1e-6 * y * 1e-3) / (lam * 1e-9 * Lm), s = Math.abs(v) < 1e-9 ? 1 : Math.sin(v) / v; return Math.cos(u) ** 2 * s * s; };
      let hits = [], hist = new Float64Array(NB), Iint = 1;
      const flights = [];
      function reset() { hits = []; hist = new Float64Array(NB); let s = 0; const dy = (2 * Ymax) / 2000; for (let i = 0; i < 2000; i++) s += I(-Ymax + (i + 0.5) * dy) * dy; Iint = s; out(); }
      const sampleY = () => { for (let k = 0; k < 1000; k++) { const y = (rng() * 2 - 1) * Ymax; if (rng() < I(y)) return y; } return 0; };
      function out() {
        const E = 1.5042 / (lam * lam);
        api.out(`<span><span class="tag">λ =</span> <b>${lam.toFixed(2)} nm</b></span><span><span class="tag">E = h²/2mλ² =</span> <b>${E.toFixed(2)} eV</b></span><span><span class="tag">fringe spacing λL/d =</span> <b>${((lam * 1e-9 * Lm) / (d * 1e-6) * 1e3).toFixed(2)} mm</b></span><span><span class="tag">electrons</span> <b>${hits.length}</b></span>`);
      }
      api.slider({ label: 'λ (nm)', min: 0.5, max: 2, step: 0.01, value: lam, onInput: (v) => { lam = v; reset(); } });
      api.slider({ label: 'd (μm)', min: 1, max: 4, step: 0.05, value: d, onInput: (v) => { d = v; reset(); } });
      api.seg({ options: [{ value: false, label: 'one by one' }, { value: true, label: 'fast' }], value: false, onChange: (v) => { fast = v; } });
      api.button('clear', reset);
      reset();
      let spawn = 0, frame = 0;
      api.raf((t, dt) => {
        frame++;
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const sx = 30, px = w * 0.27, D = w * 0.4, scX = px + D, top = 36, bot = h - 40, Hv = bot - top, cy = (top + bot) / 2;
        const ypx = (y) => cy - (y / Ymax) * (Hv / 2);
        const dv = 35 * d, av = 35 * a;
        const lamV = ((lam * 1e-9) / (d * 1e-6)) * ((Lm * 1000) / D) * (Hv / (2 * Ymax)) * dv;
        const speed = api.reduceMotion ? 0 : 45, ph = (t * speed) % lamV;
        // incoming plane waves
        ctx.strokeStyle = rgba(col.neg, 0.25); ctx.lineWidth = 1.5; ctx.beginPath();
        for (let x = px - lamV + ph; x > sx + 10; x -= lamV) { ctx.moveTo(x, cy - 90); ctx.lineTo(x, cy + 90); }
        ctx.stroke();
        // Huygens wavelets from the two slits (crests every λ): their overlap is the interference
        ctx.save(); ctx.beginPath(); ctx.rect(px, top, D, Hv); ctx.clip();
        [cy - dv / 2, cy + dv / 2].forEach((ys) => {
          for (let r = ph; r < D * 1.25; r += lamV) {
            ctx.strokeStyle = rgba(col.pos, 0.28 * (1 - r / (D * 1.3))); ctx.lineWidth = 1.4;
            ctx.beginPath(); ctx.arc(px, ys, Math.max(0.1, r), -Math.PI / 2, Math.PI / 2); ctx.stroke();
          }
        });
        ctx.restore();
        // plate with two slits
        ctx.fillStyle = col.line2;
        const s1 = cy - dv / 2, s2 = cy + dv / 2;
        ctx.fillRect(px - 4, top, 8, s1 - av / 2 - top); ctx.fillRect(px - 4, s1 + av / 2, 8, s2 - av / 2 - (s1 + av / 2)); ctx.fillRect(px - 4, s2 + av / 2, 8, bot - (s2 + av / 2));
        draw.text(ctx, 'd', px - 14, cy + 5, { size: 14, color: col.fg2, align: 'right' });
        // source
        draw.dot(ctx, sx, cy, 6, col.neg, 3); draw.text(ctx, 'e⁻ gun', sx - 6, cy + 30, { size: 13, color: col.muted });
        // screen
        ctx.strokeStyle = col.fg2; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(scX, top); ctx.lineTo(scX, bot); ctx.stroke();
        draw.text(ctx, 'screen', scX - 6, top - 10, { size: 13, color: col.muted, align: 'right' });
        // electrons
        spawn += dt * (fast ? 70 : 5);
        while (spawn > 1) { spawn--; flights.push({ t: 0, y: sampleY(), j: (rng() - 0.5) * 6 }); }
        for (let i = flights.length - 1; i >= 0; i--) {
          const f = flights[i]; f.t += dt;
          if (f.t < 0.5) { draw.dot(ctx, sx + (px - sx) * (f.t / 0.5), cy + f.j, 3, col.pos, 3.5); }
          else if (f.t < 0.9) { const u = (f.t - 0.5) / 0.4; ctx.strokeStyle = rgba(col.pos, 0.5 * (1 - u)); ctx.lineWidth = 1.5; [s1, s2].forEach((ys) => { ctx.beginPath(); ctx.arc(px, ys, 4 + u * 26, -Math.PI / 2, Math.PI / 2); ctx.stroke(); }); }
          else { hits.push(f.y); if (hits.length > 6000) hits.shift(); const b = Math.floor(((f.y + Ymax) / (2 * Ymax)) * NB); if (b >= 0 && b < NB) hist[b]++; flights.splice(i, 1); f.flash = 1; }
        }
        // hits on the screen
        ctx.fillStyle = rgba(col.pos, 0.55);
        for (let i = 0; i < hits.length; i++) { const yy = ypx(hits[i]), xx = scX - 6 + ((i * 7919) % 11) - 5; ctx.fillRect(xx, yy, 2, 2); }
        for (let i = Math.max(0, hits.length - 3); i < hits.length; i++) draw.dot(ctx, scX - 6, ypx(hits[i]), 3, col.fg, 4);
        // histogram + theory (expected counts per bin = N·I(y)Δy/∫I)
        const hx = scX + 18, hw = w - 16 - hx, dyb = (2 * Ymax) / NB, N = hits.length;
        let mx = Math.max(1, (N * dyb) / Iint); for (let i = 0; i < NB; i++) mx = Math.max(mx, hist[i]);
        for (let i = 0; i < NB; i++) { const y0 = ypx(-Ymax + (i + 1) * dyb), y1 = ypx(-Ymax + i * dyb), L = (hist[i] / mx) * hw * 0.92; ctx.fillStyle = rgba(col.pos, 0.45); ctx.fillRect(hx, y0 + 0.5, L, y1 - y0 - 1); }
        if (N > 0) {
          ctx.strokeStyle = col.neg; ctx.lineWidth = 2; ctx.beginPath();
          for (let k = 0; k <= 400; k++) { const y = -Ymax + (k / 400) * 2 * Ymax, L = ((N * I(y) * dyb) / Iint / mx) * hw * 0.92; k ? ctx.lineTo(hx + L, ypx(y)) : ctx.moveTo(hx + L, ypx(y)); }
          ctx.stroke();
        }
        draw.text(ctx, 'counts', hx, top - 10, { size: 13, color: col.pos });
        draw.text(ctx, 'I(y)', hx + 62, top - 10, { size: 13, color: col.neg });
        [-4, -2, 0, 2, 4].forEach((y) => draw.text(ctx, (y > 0 ? '+' : '') + y + ' mm', scX - 12, ypx(y) + 4, { size: 13, color: col.muted, align: 'right' }));
        if (frame % 10 === 0) out();
      });
    },
  };

  /* ======================================================================
     2. The wave function — free Gaussian wave packet (exact)
     ====================================================================== */
  const waveSlide = {
    title: 'The wave function Ψ',
    html: R`
<ul class="c02-sm">
  <li>A complex function — a solution of the Schrödinger equation — that contains all measurable information, but is <strong>not measurable itself</strong>.</li>
  <li>Born rule: \(|\Psi(x,t)|^2\,\dd x\) is the probability of finding the particle in \(\dd x\):</li>
</ul>
<div class="c02-eqs">
<div class="eq">\[ \int_{-\infty}^{\infty}|\Psi(x,t)|^2\,\dd x = 1 \]</div>
<div class="eq" style="font-size:17px"><div class="eq-label">free wave packet (atomic units), \(\gamma = 1+\dfrac{it}{2\sigma_0^2}\)</div>
\[ \Psi=\frac{(2\pi\sigma_0^2)^{-1/4}}{\sqrt{\gamma}}\exp\!\Big[-\frac{(x-x_0-k_0t)^2}{4\sigma_0^2\gamma}+ik_0(x-x_0)-\frac{ik_0^2t}{2}\Big] \]</div>
</div>
<p class="c02-p"><span class="pos">Re Ψ</span>, <span class="neg">Im Ψ</span>, <span style="color:var(--fg)">|Ψ|²</span>; dots = individual position measurements.</p>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas(), rng = api.num.rng(8);
      let k0 = 2, s0 = 1.2, t0 = 0, tt = 0;
      const x0 = -5, XS = api.num.linspace(-15, 65, 700), re = new Float64Array(700), im = new Float64Array(700), pr = new Float64Array(700);
      const dots = [];
      api.slider({ label: 'k₀ (bohr⁻¹)', min: 0, max: 3, step: 0.01, value: k0, onInput: (v) => { k0 = v; tt = 0; } });
      api.slider({ label: 'σ₀ (bohr)', min: 0.5, max: 4, step: 0.01, value: s0, onInput: (v) => { s0 = v; tt = 0; } });
      api.button('↻ t = 0', () => { tt = 0; });
      let frame = 0;
      api.raf((t, dt) => {
        frame++;
        tt += dt * (api.reduceMotion ? 1 : 4);
        const beta = tt / (2 * s0 * s0), st = s0 * Math.sqrt(1 + beta * beta), xm = x0 + k0 * tt;
        if (xm > 55 - 2 * st || st > 14) tt = 0;
        const g2 = 1 + beta * beta, A = Math.pow(2 * Math.PI * s0 * s0, -0.25) / Math.pow(g2, 0.25), argg = -0.5 * Math.atan2(beta, 1);
        for (let i = 0; i < XS.length; i++) {
          const x = XS[i], u = x - x0 - k0 * tt, re_e = (-u * u) / (4 * s0 * s0 * g2), im_e = (u * u * beta) / (4 * s0 * s0 * g2) + k0 * (x - x0) - (k0 * k0 * tt) / 2 + argg;
          const m = A * Math.exp(re_e); re[i] = m * Math.cos(im_e); im[i] = m * Math.sin(im_e); pr[i] = m * m;
        }
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const amp = Math.pow(2 * Math.PI * s0 * s0, -0.25), ymax = Math.max(1.15 * amp, 0.25);
        const box = { x: 70, y: 46, w: w - 96, h: h - 150 };
        const ax = draw.axes(ctx, box, { xmin: -15, xmax: 65, ymin: -ymax, ymax: ymax, yticks: 4, xlabel: 'x (bohr)', ylabel: 'Ψ (bohr^-1/2), |Ψ|² (bohr^-1)' });
        draw.path(ctx, XS, pr, ax, { color: col.fg, width: 2, fill: rgba(col.fg, 0.12), base: 0 });
        draw.path(ctx, XS, im, ax, { color: col.neg, width: 2 });
        draw.path(ctx, XS, re, ax, { color: col.pos, width: 2.4 });
        // ⟨x⟩ and ±σ
        ctx.strokeStyle = rgba(col.fg, 0.4); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(ax.sx(xm), box.y); ctx.lineTo(ax.sx(xm), box.y + box.h); ctx.stroke(); ctx.setLineDash([]);
        const yb = box.y + box.h - 16; ctx.strokeStyle = rgba(col.violet, 0.9); ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(ax.sx(xm - st), yb); ctx.lineTo(ax.sx(xm + st), yb); ctx.stroke();
        draw.text(ctx, '2σ(t)', ax.sx(xm + st) + 6, yb + 4, { size: 13, color: col.violet });
        // measurements sampled from |Ψ|² (Born rule)
        if (!api.reduceMotion || frame % 4 === 0) for (let k = 0; k < 2; k++) dots.push({ x: xm + st * rng.gauss(), age: 0 });
        const my = box.y + box.h + 50;
        draw.text(ctx, 'position measurements (sampled from |Ψ|²)', box.x, my + 24, { size: 13, color: col.muted });
        for (let i = dots.length - 1; i >= 0; i--) {
          const q = dots[i]; q.age += dt; if (q.age > 1.6) { dots.splice(i, 1); continue; }
          if (q.x < -15 || q.x > 65) continue;
          ctx.globalAlpha = 1 - q.age / 1.6; draw.dot(ctx, ax.sx(q.x), my + ((i * 37) % 13) - 6, 2.6, col.pos, 3); ctx.globalAlpha = 1;
        }
        if (frame % 6 === 0) {
          const norm = api.num.trapz(pr, XS[1] - XS[0]);
          api.out(`<span><span class="tag">t =</span> <b>${tt.toFixed(1)} a.u.</b></span><span><span class="tag">⟨x⟩ = x₀ + k₀t =</span> <b>${xm.toFixed(1)}</b></span><span><span class="tag">σ(t) = σ₀√(1+(t/2σ₀²)²) =</span> <b>${st.toFixed(2)}</b></span><span><span class="tag">⟨E⟩ = k₀²/2 + 1/8σ₀² =</span> <b>${(k0 * k0 / 2 + 1 / (8 * s0 * s0)).toFixed(3)} Ha</b></span><span><span class="tag">∫|Ψ|²dx =</span> <b>${norm.toFixed(4)}</b></span>`);
        }
      });
    },
  };

  /* ======================================================================
     3. Hamiltonian, time-independent SE, stationary states
     ====================================================================== */
  const hamSlide = {
    title: 'Hamiltonian &amp; stationary states',
    html: R`
<p class="c02-p">The Hamiltonian is the operator of the total (kinetic + potential) energy. One particle:</p>
<div class="c02-eqs">
<div class="eq">\[ \Hop=-\frac{\hbar^2}{2m}\nabla^2+V(\vr)\;\;\xrightarrow{\text{a.u.}}\;\;-\tfrac12\nabla^2+V(\vr) \]</div>
<div class="eq"><div class="eq-label">if V does not depend on t — separation of variables</div>
\[ \Psi(\vr,t)=\psi(\vr)\,e^{-iEt/\hbar}\;\Rightarrow\;\Hop\,\psi=E\,\psi \]</div>
</div>
<ul class="c02-sm">
  <li>An <strong>eigenvalue equation</strong>: stationary states are standing waves; \(|\Psi|^2\) and all observables are time-independent.</li>
  <li class="step">A superposition of two eigenstates is <span class="hot">not</span> stationary: \(|\Psi|^2\) oscillates at \(\omega=(E_b-E_a)/\hbar\).</li>
</ul>
<small>Model potential \(V=\tfrac12x^2+0.04x^4\) (a.u.), eigenstates solved numerically.</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      const X = api.num.linspace(-7, 7, 501), V = Float64Array.from(X, (x) => 0.5 * x * x + 0.04 * x ** 4);
      const sol = api.num.schrodinger1D(X, V, 4), E = sol.E, psi = sol.psi;
      let mode = 's01';
      const modes = { s0: [0], s1: [1], s2: [2], s01: [0, 1], s12: [1, 2] };
      api.seg({ label: 'state', options: [{ value: 's0', label: 'ψ₀' }, { value: 's1', label: 'ψ₁' }, { value: 's2', label: 'ψ₂' }, { value: 's01', label: '(ψ₀+ψ₁)/√2' }, { value: 's12', label: '(ψ₁+ψ₂)/√2' }], value: mode, onChange: (v) => { mode = v; } });
      api.onStep((n, init) => { if (!init) { mode = n >= 1 ? 's01' : 's0'; } });
      const re = new Float64Array(X.length), im = new Float64Array(X.length), pr = new Float64Array(X.length);
      let tau = 0, frame = 0;
      api.raf((t, dt) => {
        frame++; tau += dt * (api.reduceMotion ? 0.3 : 1.5);
        const comp = modes[mode], cf = 1 / Math.sqrt(comp.length);
        re.fill(0); im.fill(0);
        comp.forEach((n) => { const cph = Math.cos(-E[n] * tau), sph = Math.sin(-E[n] * tau), p = psi[n]; for (let i = 0; i < X.length; i++) { re[i] += cf * p[i] * cph; im[i] += cf * p[i] * sph; } });
        let xm = 0; for (let i = 0; i < X.length; i++) { pr[i] = re[i] * re[i] + im[i] * im[i]; xm += X[i] * pr[i]; } xm *= X[1] - X[0];
        const Eref = comp.reduce((s, n) => s + E[n], 0) / comp.length;
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 64, y: 40, w: w - 280, h: h - 90 };
        const ax = draw.axes(ctx, box, { xmin: -5.5, xmax: 5.5, ymin: 0, ymax: E[3] + 0.6, xlabel: 'x (bohr)', ylabel: 'E (Ha)' });
        clipBox(ctx, box);
        draw.path(ctx, X, V, ax, { color: rgba(col.fg2, 0.7), width: 2 });
        for (let n = 0; n < 3; n++) { ctx.strokeStyle = rgba(comp.includes(n) ? col.fg : col.muted, comp.includes(n) ? 0.6 : 0.3); ctx.setLineDash([5, 5]); ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.x, ax.sy(E[n])); ctx.lineTo(box.x + box.w, ax.sy(E[n])); ctx.stroke(); ctx.setLineDash([]); }
        const sA = (0.42 * (E[1] - E[0])) / 0.75, sP = (0.8 * (E[1] - E[0])) / 0.6;
        draw.path(ctx, X, Float64Array.from(pr, (v) => Eref + sP * v), ax, { color: col.fg, width: 1.5, fill: rgba(col.fg, 0.14), base: Eref });
        draw.path(ctx, X, Float64Array.from(im, (v) => Eref + sA * v), ax, { color: col.neg, width: 2 });
        draw.path(ctx, X, Float64Array.from(re, (v) => Eref + sA * v), ax, { color: col.pos, width: 2.4 });
        ctx.restore();
        for (let n = 0; n < 3; n++) draw.text(ctx, `E${subn(n)} = ${E[n].toFixed(3)}`, box.x + box.w - 6, ax.sy(E[n]) - 6, { size: 13, color: comp.includes(n) ? col.fg : col.muted, align: 'right' });
        // ⟨x⟩(t)
        draw.dot(ctx, ax.sx(xm), ax.sy(Eref), 6, col.violet, 3);
        draw.text(ctx, '⟨x⟩', ax.sx(xm), ax.sy(Eref) + 22, { size: 13, color: col.violet, align: 'center' });
        // phasors e^{−iE_n t}
        const px = box.x + box.w + 120;
        draw.text(ctx, 'phase factors', px, 44, { size: 14, color: col.fg2, align: 'center' });
        comp.forEach((n, k) => {
          const cy = 130 + k * 170, r = 52, ang = -E[n] * tau;
          ctx.strokeStyle = rgba(col.fg2, 0.35); ctx.lineWidth = 1.2; ctx.beginPath(); ctx.arc(px, cy, r, 0, 7); ctx.stroke();
          ctx.beginPath(); ctx.moveTo(px - r - 6, cy); ctx.lineTo(px + r + 6, cy); ctx.moveTo(px, cy - r - 6); ctx.lineTo(px, cy + r + 6); ctx.stroke();
          draw.arrow(ctx, px, cy, px + r * Math.cos(ang), cy - r * Math.sin(ang), { color: k ? col.violet : col.pos, width: 2.5 });
          draw.text(ctx, `e^(−iE${subn(n)}t)`, px, cy + r + 26, { size: 14, color: col.fg, align: 'center' });
          draw.text(ctx, `ω = ${E[n].toFixed(2)}`, px, cy + r + 44, { size: 13, color: col.muted, align: 'center' });
        });
        if (comp.length === 1) draw.text(ctx, 'one phasor → |Ψ|² frozen', px, 360, { size: 13, color: col.ok, align: 'center' });
        else draw.text(ctx, 'relative phase → |Ψ|² moves', px, 500, { size: 13, color: col.hot, align: 'center' });
        if (frame % 6 === 0) {
          if (comp.length === 1) api.out(`<span><span class="tag">Ĥψ = Eψ:</span> <b>E${subn(comp[0])} = ${E[comp[0]].toFixed(4)} Ha</b></span><span><span class="tag">⟨x⟩ =</span> <b>${xm.toFixed(3)}</b></span><span><b style="color:var(--ok)">stationary: |Ψ(x,t)|² = |ψ(x)|²</b></span>`);
          else { const dE = E[comp[1]] - E[comp[0]]; api.out(`<span><span class="tag">⟨E⟩ =</span> <b>${Eref.toFixed(4)} Ha</b></span><span><span class="tag">ω = E<sub>b</sub> − E<sub>a</sub> =</span> <b>${dE.toFixed(4)}</b></span><span><span class="tag">period 2π/ω =</span> <b>${((2 * Math.PI) / dE).toFixed(2)} a.u.</b></span><span><span class="tag">⟨x⟩(t) =</span> <b>${xm.toFixed(3)}</b></span>`); }
        }
      });
    },
  };

  /* ======================================================================
     4. Infinite square well
     ====================================================================== */
  const wellSlide = {
    title: 'Infinite square well',
    html: R`
<p class="c02-p">Recall the one-dimensional infinite square well, \(V=0\) for \(0<x<L\), \(V=\infty\) outside:</p>
<div class="c02-eqs">
<div class="eq">\[ \psi_n(x)=\sqrt{\tfrac{2}{L}}\,\sin\frac{n\pi x}{L},\qquad n=1,2,3,\dots \]</div>
<div class="eq">\[ E_n=\frac{n^2\pi^2\hbar^2}{2mL^2}\;\xrightarrow{\text{a.u.}}\;\frac{n^2\pi^2}{2L^2} \]</div>
<div class="eq step" style="font-size:18px"><div class="eq-label">superposition → moving expectation value</div>
\[ \Psi=\tfrac{1}{\sqrt2}\big(\psi_1e^{-iE_1t}+\psi_ne^{-iE_nt}\big),\quad \braket{x}(t)=\!\int\!x|\Psi|^2\dd x \]</div>
</div>
<small>Example: π electrons along a conjugated chain (β-carotene) ≈ a particle in a box.</small>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let n = 2, L = 1, sup = false;
      const NX = 400, xs = new Float64Array(NX), re = new Float64Array(NX), im = new Float64Array(NX), pr = new Float64Array(NX);
      const hist = []; let tau = 0, frame = 0;
      const En = (k) => (k * k * Math.PI * Math.PI) / (2 * L * L);
      api.slider({ label: 'n', min: 1, max: 8, step: 1, value: n, fmt: (v) => String(v), onInput: (v) => { n = v; hist.length = 0; tau = 0; } });
      api.slider({ label: 'L (bohr)', min: 1, max: 10, step: 0.1, value: L, fmt: (v) => v.toFixed(1), onInput: (v) => { L = v; hist.length = 0; } });
      const sg = api.seg({ options: [{ value: false, label: 'ψₙ' }, { value: true, label: '(ψ₁+ψₙ)/√2' }], value: false, onChange: (v) => { sup = v; hist.length = 0; tau = 0; } });
      api.onStep((s, init) => { if (!init) sg.set(s >= 1); });
      api.raf((t, dt) => {
        frame++;
        const comps = sup && n > 1 ? [1, n] : [n], cf = 1 / Math.sqrt(comps.length);
        const per = comps.length > 1 ? (2 * Math.PI) / (En(n) - En(1)) : (2 * Math.PI) / En(n);
        const rate = per / (comps.length > 1 ? 3 : 2.5);
        tau += dt * rate * (api.reduceMotion ? 0.25 : 1);
        let xm = 0, Em = 0;
        for (let i = 0; i < NX; i++) xs[i] = (L * i) / (NX - 1);
        re.fill(0); im.fill(0);
        comps.forEach((k) => { const e = En(k), cp = Math.cos(-e * tau), sp = Math.sin(-e * tau); Em += cf * cf * e; for (let i = 0; i < NX; i++) { const v = Math.sqrt(2 / L) * Math.sin((k * Math.PI * xs[i]) / L); re[i] += cf * v * cp; im[i] += cf * v * sp; } });
        for (let i = 0; i < NX; i++) { pr[i] = re[i] * re[i] + im[i] * im[i]; xm += xs[i] * pr[i]; }
        xm *= L / (NX - 1);
        hist.push(xm / L); if (hist.length > 360) hist.shift();
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        // main plot (Ψ in units of √(2/L), |Ψ|² in units of 2/L)
        const u = Math.sqrt(2 / L), box = { x: 66, y: 44, w: w * 0.6 - 66, h: h * 0.58 - 44 };
        const ax = draw.axes(ctx, box, { xmin: -0.08 * L, xmax: 1.08 * L, ymin: -1.5, ymax: 2.1, xticks: [0, L / 2, L], fmtX: (v) => v.toFixed(L < 3 ? 2 : 1), yticks: [-1, 0, 1, 2], xlabel: 'x (bohr)', ylabel: 'Ψ / √(2/L)' });
        ctx.fillStyle = rgba(col.hot, 0.12); ctx.fillRect(box.x, box.y, ax.sx(0) - box.x, box.h); ctx.fillRect(ax.sx(L), box.y, box.x + box.w - ax.sx(L), box.h);
        ctx.strokeStyle = col.hot; ctx.lineWidth = 3; ctx.beginPath(); ctx.moveTo(ax.sx(0), box.y); ctx.lineTo(ax.sx(0), box.y + box.h); ctx.moveTo(ax.sx(L), box.y); ctx.lineTo(ax.sx(L), box.y + box.h); ctx.stroke();
        draw.text(ctx, 'V = ∞', box.x + 26, box.y + 26, { size: 13, color: col.hot, rotate: Math.PI / 2 });
        draw.path(ctx, xs, Float64Array.from(pr, (v) => v / (u * u)), ax, { color: col.fg, width: 1.5, fill: rgba(col.fg, 0.13), base: 0 });
        draw.path(ctx, xs, Float64Array.from(im, (v) => v / u), ax, { color: col.neg, width: 2 });
        draw.path(ctx, xs, Float64Array.from(re, (v) => v / u), ax, { color: col.pos, width: 2.5 });
        draw.dot(ctx, ax.sx(xm), ax.sy(0), 6, col.violet, 3);
        draw.text(ctx, '⟨x⟩', ax.sx(xm), ax.sy(0) + 22, { size: 13, color: col.violet, align: 'center' });
        // ⟨x⟩(t) strip
        const sbox = { x: 66, y: h * 0.58 + 46, w: w * 0.6 - 66, h: h - (h * 0.58 + 46) - 52 };
        const sa = draw.axes(ctx, sbox, { xmin: 0, xmax: 360, ymin: 0, ymax: 1, xticks: [], yticks: [0, 0.5, 1], fmtY: (v) => (v === 0 ? '0' : v === 1 ? 'L' : 'L/2'), ylabel: '⟨x⟩(t)', xlabel: 'time →' });
        if (hist.length > 1) { ctx.strokeStyle = col.violet; ctx.lineWidth = 2; ctx.beginPath(); hist.forEach((v, i) => { const X = sa.sx(360 - hist.length + i), Y = sa.sy(v); i ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); }); ctx.stroke(); }
        // level ladder
        const lx = w * 0.6 + 70, lw = w - lx - 20, lbox = { x: lx, y: 44, w: lw, h: h * 0.5 - 44 };
        const Emax = En(8) * 1.08, la = draw.axes(ctx, lbox, { xmin: 0, xmax: 1, ymin: 0, ymax: Emax, xticks: [], yticks: 4, ylabel: 'E (Ha)' });
        for (let k = 1; k <= 8; k++) { const on = comps.includes(k), y = la.sy(En(k)); ctx.strokeStyle = on ? (k === n ? col.pos : col.neg) : rgba(col.muted, 0.6); ctx.lineWidth = on ? 3 : 1.4; ctx.beginPath(); ctx.moveTo(lx + 10, y); ctx.lineTo(lx + lw * 0.55, y); ctx.stroke(); if (la.sy(En(k)) - la.sy(En(k + 1)) > 13 || (on && k === n)) draw.text(ctx, `n=${k}`, lx + lw * 0.58, y + 4, { size: 13, color: on ? col.fg : col.muted }); }
        // E_n(L) ∝ 1/L²
        const ebox = { x: lx, y: h * 0.5 + 54, w: lw, h: h - (h * 0.5 + 54) - 52 };
        const ea = draw.axes(ctx, ebox, { xmin: 1, xmax: 10, ymin: 0.01, ymax: 500, logY: true, xticks: [1, 5, 10], xlabel: 'L (bohr)', ylabel: `E${subn(n)}(L) (Ha)` });
        const Ls = api.num.linspace(1, 10, 120);
        draw.path(ctx, Ls, Float64Array.from(Ls, (l) => (n * n * Math.PI * Math.PI) / (2 * l * l)), ea, { color: col.pos, width: 2.5 });
        draw.dot(ctx, ea.sx(L), ea.sy(En(n)), 5.5, col.fg, 3);
        if (frame % 6 === 0) {
          api.out(`<span><span class="tag">E${subn(n)} = n²π²/2L² =</span> <b>${En(n).toFixed(3)} Ha</b> <span class="tag">(${(En(n) * 27.2114).toFixed(2)} eV)</span></span>` + (comps.length > 1 ? `<span><span class="tag">⟨E⟩ = (E₁+E${subn(n)})/2 =</span> <b>${Em.toFixed(3)} Ha</b></span><span><span class="tag">⟨x⟩(t) =</span> <b>${xm.toFixed(3)}</b></span><span class="tag">playback 1 s ≙ ${rate.toPrecision(2)} a.u.</span>` : `<span><span class="tag">⟨x⟩ =</span> <b>${xm.toFixed(3)} = L/2</b></span><span class="tag">stationary</span>`));
        }
      });
    },
  };

  /* ======================================================================
     5. Quantum harmonic oscillator
     ====================================================================== */
  function hermiteFns(x, w, nmax) {
    const out = []; for (let n = 0; n <= nmax; n++) out.push(new Float64Array(x.length));
    const pre = Math.pow(w / Math.PI, 0.25);
    for (let i = 0; i < x.length; i++) {
      const xi = Math.sqrt(w) * x[i]; let p0 = pre * Math.exp(-xi * xi / 2), p1 = Math.SQRT2 * xi * p0;
      out[0][i] = p0; if (nmax >= 1) out[1][i] = p1;
      for (let n = 1; n < nmax; n++) { const p2 = Math.sqrt(2 / (n + 1)) * xi * p1 - Math.sqrt(n / (n + 1)) * p0; out[n + 1][i] = p2; p0 = p1; p1 = p2; }
    }
    return out;
  }
  const qhoSlide = {
    title: 'Quantum harmonic oscillator',
    html: R`
<p class="c02-p">Recall the one-dimensional quantum harmonic oscillator (atomic units, \(m=1\)):</p>
<div class="c02-eqs">
<div class="eq">\[ \Hop=-\frac12\frac{\dd^2}{\dd x^2}+\frac12\omega^2x^2 \]</div>
<div class="eq">\[ E_n=\hbar\omega\Big(n+\tfrac12\Big),\qquad \psi_n\propto H_n(\sqrt{\omega}\,x)\,e^{-\omega x^2/2} \]</div>
</div>
<ul class="c02-sm">
  <li>Equally spaced levels, zero-point energy \(\tfrac12\hbar\omega\).</li>
  <li>Each eigenstate turns with its own phase \(e^{-iE_nt}\): <span class="pos">+</span>/<span class="neg">−</span> lobes breathe at different rates.</li>
  <li>A <em>coherent state</em> oscillates like the classical particle with \(\braket{E}=\tfrac12\omega^2A^2+\tfrac12\omega\).</li>
</ul>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let w0 = 1, A = 2, coh = false;
      const X = api.num.linspace(-6, 6, 400);
      let H = hermiteFns(X, w0, 5), tau = 0, frame = 0;
      api.slider({ label: 'ω (Ha)', min: 0.4, max: 1.2, step: 0.01, value: w0, onInput: (v) => { w0 = v; H = hermiteFns(X, w0, 5); } });
      api.seg({ options: [{ value: false, label: 'eigenstates' }, { value: true, label: 'coherent state' }], value: false, onChange: (v) => { coh = v; tau = 0; } });
      api.slider({ label: 'A (bohr)', min: 0, max: 3, step: 0.05, value: A, onInput: (v) => { A = v; } });
      const re = new Float64Array(X.length), im = new Float64Array(X.length), pr = new Float64Array(X.length);
      api.raf((t, dt) => {
        frame++;
        const rate = coh ? (2 * Math.PI) / w0 / 3 : 1.2;
        tau += dt * rate * (api.reduceMotion ? 0.25 : 1);
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 64, y: 40, w: w - 90, h: h - 98 };
        const ax = draw.axes(ctx, box, { xmin: -6, xmax: 6, ymin: 0, ymax: 7.2, xlabel: 'x (bohr)', ylabel: 'E (Ha)' });
        clipBox(ctx, box);
        draw.path(ctx, X, Float64Array.from(X, (x) => 0.5 * w0 * w0 * x * x), ax, { color: rgba(col.fg2, 0.75), width: 2 });
        if (!coh) {
          for (let n = 0; n <= 5; n++) {
            const En = w0 * (n + 0.5); if (En > 7) break;
            ctx.strokeStyle = rgba(col.muted, 0.5); ctx.setLineDash([4, 5]); ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.x, ax.sy(En)); ctx.lineTo(box.x + box.w, ax.sy(En)); ctx.stroke(); ctx.setLineDash([]);
            let mx = 0; for (let i = 0; i < X.length; i++) mx = Math.max(mx, Math.abs(H[n][i]));
            const s = (0.44 * w0) / (mx || 1), cph = Math.cos(En * tau);
            const ys = Float64Array.from(H[n], (v) => s * v * cph);
            phaseFill(ctx, X, ys, ax, En, api, 0.3);
            draw.path(ctx, X, Float64Array.from(ys, (v) => En + v), ax, { color: rgba(col.fg, 0.85), width: 1.6 });
          }
        } else {
          const xc = A * Math.cos(w0 * tau), pc = -A * w0 * Math.sin(w0 * tau), Em = 0.5 * w0 * w0 * A * A + 0.5 * w0, pre = Math.pow(w0 / Math.PI, 0.25);
          for (let i = 0; i < X.length; i++) { const x = X[i], m = pre * Math.exp((-w0 * (x - xc) ** 2) / 2), ph = pc * x - (xc * pc) / 2 - (w0 * tau) / 2; re[i] = m * Math.cos(ph); im[i] = m * Math.sin(ph); pr[i] = m * m; }
          const s = (0.9 * w0) / pre, sp = (1.4 * w0) / (pre * pre);
          ctx.strokeStyle = rgba(col.fg, 0.4); ctx.setLineDash([4, 5]); ctx.beginPath(); ctx.moveTo(box.x, ax.sy(Em)); ctx.lineTo(box.x + box.w, ax.sy(Em)); ctx.stroke(); ctx.setLineDash([]);
          draw.path(ctx, X, Float64Array.from(pr, (v) => Em + sp * v), ax, { color: col.fg, width: 1.5, fill: rgba(col.fg, 0.14), base: Em });
          draw.path(ctx, X, Float64Array.from(im, (v) => Em + s * v), ax, { color: col.neg, width: 2 });
          draw.path(ctx, X, Float64Array.from(re, (v) => Em + s * v), ax, { color: col.pos, width: 2.4 });
          draw.dot(ctx, ax.sx(xc), ax.sy(0.5 * w0 * w0 * xc * xc), 8, col.hot, 3);
          draw.text(ctx, 'classical particle', ax.sx(xc), ax.sy(0.5 * w0 * w0 * xc * xc) + 26, { size: 13, color: col.hot, align: 'center' });
        }
        ctx.restore();
        if (!coh) for (let n = 0; n <= 5; n++) { const En = w0 * (n + 0.5); if (En > 7) break; draw.text(ctx, `n=${n}  E=${En.toFixed(2)}`, box.x + box.w - 6, ax.sy(En) - 6, { size: 13, color: col.fg2, align: 'right' }); }
        if (frame % 6 === 0) {
          if (!coh) api.out(`<span><span class="tag">E<sub>n</sub> = ω(n+½):</span> <b>${[0, 1, 2, 3].map((k) => (w0 * (k + 0.5)).toFixed(2)).join(', ')} …</b></span><span><span class="tag">spacing ħω =</span> <b>${w0.toFixed(2)} Ha</b></span><span><span class="tag">zero-point</span> <b>${(w0 / 2).toFixed(3)} Ha</b></span>`);
          else api.out(`<span><span class="tag">⟨x⟩ = A cos ωt =</span> <b>${(A * Math.cos(w0 * tau)).toFixed(2)}</b></span><span><span class="tag">⟨E⟩ = ½ω²A² + ½ω =</span> <b>${(0.5 * w0 * w0 * A * A + 0.5 * w0).toFixed(3)} Ha</b></span><span><span class="tag">period 2π/ω =</span> <b>${((2 * Math.PI) / w0).toFixed(2)} a.u.</b></span>`);
        }
      });
    },
  };

  /* ======================================================================
     6. From H to H2O to N electrons — the exponential wall
     ====================================================================== */
  const manySlide = {
    title: 'Many interacting particles',
    layout: 'wide',
    html: R`
<div class="c02-small c02-eqs">
<p class="c02-p" style="font-size:18px!important">H atom — still solvable analytically:</p>
<div class="eq">\[ \Hop=-\tfrac{1}{2M}\nabla_{\vR}^2-\tfrac12\nabla_{\vr}^2-\frac{1}{|\vr-\vR|} \]</div>
<p class="c02-p step" style="font-size:18px!important">He atom — \(1/|\vr_1-\vr_2|\) couples the electrons:</p>
<div class="eq step">\[ \Hop=-\tfrac{1}{2M}\nabla_{\vR}^2-\tfrac12\!\sum_{i=1}^{2}\nabla_i^2-\sum_{i=1}^{2}\frac{2}{|\vr_i-\vR|}+\frac{1}{|\vr_1-\vr_2|} \]</div>
<p class="c02-p step" style="font-size:18px!important">H₂O: 10 electrons, 3 nuclei. In general (a.u.):</p>
<div class="eq step" style="font-size:16px">\[ \begin{aligned}\Hop=&-\sum_I\frac{\nabla_I^2}{2M_I}-\sum_i\frac{\nabla_i^2}{2}-\sum_{i,I}\frac{Z_I}{|\vr_i-\vR_I|}\\&+\sum_{i<j}\frac{1}{|\vr_i-\vr_j|}+\sum_{I<J}\frac{Z_IZ_J}{|\vR_I-\vR_J|}\end{aligned} \]</div>
<div class="callout hot step" style="font-size:18px">Solving for \(\Psi(\vr_1,\dots,\vr_N,\vR_1,\dots,\vR_M)\) is impractical! DFT: solutions <em>in practice</em>.</div>
</div>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let Ne = 1, M = 1;
      const rng = api.num.rng(17);
      let els = [];
      function build() {
        els = [];
        for (let i = 0; i < Ne; i++) els.push({ nuc: i % M, r: 0.55 + 0.9 * rng(), w: (0.8 + rng() * 1.4) * (rng() < 0.5 ? -1 : 1), ph: rng() * 6.28, tilt: rng() * 3.14, ecc: 0.3 + 0.6 * rng() });
        out();
      }
      function nucPos(k, cx, cy, s) {
        if (M === 1) return [cx, cy];
        if (M === 3 && Ne === 10) { const ang = (104.5 / 2) * (Math.PI / 180), d = 1.6 * s; return k === 0 ? [cx, cy - 0.5 * s] : [cx + (k === 1 ? -1 : 1) * d * Math.sin(ang), cy - 0.5 * s + d * Math.cos(ang)]; }
        const ring = Math.ceil(Math.sqrt(M)), gx = k % ring, gy = Math.floor(k / ring);
        return [cx + (gx - (ring - 1) / 2) * 2.1 * s, cy + (gy - (Math.ceil(M / ring) - 1) / 2) * 2.1 * s];
      }
      const slNe = api.slider({ label: 'N (electrons)', min: 1, max: 60, step: 1, value: 1, fmt: (v) => String(v), onInput: (v) => { Ne = v; build(); } });
      const slM = api.slider({ label: 'M (nuclei)', min: 1, max: 10, step: 1, value: 1, fmt: (v) => String(v), onInput: (v) => { M = v; build(); } });
      const preset = (ne, m) => { slNe.set(ne); slM.set(m); };
      const sg = api.seg({ options: [{ value: 'H', label: 'H' }, { value: 'He', label: 'He' }, { value: 'H2O', label: 'H₂O' }], value: 'H', onChange: (v) => (v === 'H' ? preset(1, 1) : v === 'He' ? preset(2, 1) : preset(10, 3)) });
      api.onStep((n, init) => { const v = n >= 3 ? 'H2O' : n >= 1 ? 'He' : 'H'; if (init) { sg.set(v); } else sg.set(v); });
      function out() {
        const vars = 3 * (Ne + M);
        api.out(`<span><span class="tag">coordinates 3(N+M) =</span> <b>${vars}</b></span><span><span class="tag">terms: kinetic</span> <b>${Ne + M}</b> <span class="tag">e–n</span> <b>${Ne * M}</b> <span class="tag">e–e</span> <b>${(Ne * (Ne - 1)) / 2}</b> <span class="tag">n–n</span> <b>${(M * (M - 1)) / 2}</b></span><span><span class="tag">Ψ on 10 pts/coord:</span> <b style="color:var(--hot)">10<sup>${vars}</sup></b> <span class="tag">numbers</span></span>`);
      }
      build();
      api.raf((t) => {
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const lw = w * 0.56, cx = lw / 2, cy = h * 0.47, s = Math.min(70, 220 / Math.max(1, Math.ceil(Math.sqrt(M))));
        const tt = api.reduceMotion ? 0 : t;
        const N = M > 0 ? [...Array(M)].map((_, k) => nucPos(k, cx, cy, s)) : [];
        const E = els.map((e) => { const nn = N[e.nuc], a = e.ph + e.w * tt, rx = e.r * s, ry = e.r * s * e.ecc, ct = Math.cos(e.tilt), st = Math.sin(e.tilt), X = rx * Math.cos(a), Y = ry * Math.sin(a); return [nn[0] + X * ct - Y * st, nn[1] + X * st + Y * ct]; });
        // pair interaction lines
        ctx.lineWidth = 1;
        ctx.strokeStyle = rgba(col.violet, Math.max(0.05, 0.35 - Ne * 0.005)); ctx.beginPath();
        for (let i = 0; i < E.length; i++) for (let j = i + 1; j < E.length; j++) { ctx.moveTo(E[i][0], E[i][1]); ctx.lineTo(E[j][0], E[j][1]); }
        ctx.stroke();
        ctx.strokeStyle = rgba(col.neg, Math.max(0.06, 0.3 - Ne * 0.004)); ctx.beginPath();
        for (const e of E) for (const nn of N) { ctx.moveTo(e[0], e[1]); ctx.lineTo(nn[0], nn[1]); }
        ctx.stroke();
        ctx.strokeStyle = rgba(col.hot, 0.6); ctx.lineWidth = 2; ctx.beginPath();
        for (let i = 0; i < N.length; i++) for (let j = i + 1; j < N.length; j++) { ctx.moveTo(N[i][0], N[i][1]); ctx.lineTo(N[j][0], N[j][1]); }
        ctx.stroke();
        N.forEach((nn) => { draw.dot(ctx, nn[0], nn[1], 11, col.pos, 3); draw.text(ctx, '+', nn[0], nn[1] + 5, { size: 15, color: col.ink, align: 'center', weight: 500 }); });
        E.forEach((e) => draw.dot(ctx, e[0], e[1], 4, col.neg, 3.2));
        // legend
        const ly = h - 28;
        [['e–e  1/|rᵢ−rⱼ|', col.violet], ['e–n  −Z/|rᵢ−R_I|', col.neg], ['n–n  Z_IZ_J/|R_I−R_J|', col.hot]].forEach(([l, cc], k) => { ctx.fillStyle = cc; ctx.fillRect(16 + k * 182, ly - 5, 16, 3); draw.text(ctx, l, 38 + k * 182, ly, { size: 13, color: col.fg2 }); });
        // exponential wall (log10 of the number of stored values)
        const bx = lw + 40, bw = w - bx - 24, vars = 3 * (Ne + M);
        const xmax = Math.max(100, Math.ceil((vars + 12) / 20) * 20);
        const box = { x: bx, y: 70, w: bw, h: h * 0.62 };
        draw.text(ctx, 'log₁₀(numbers to store)', bx, 40, { size: 14, color: col.fg2 });
        const bars = [['laptop memory ≈ 10¹⁰ B', 9.3, col.ok], ['atoms in the universe ≈ 10⁸⁰', 80, col.violet], [`Ψ, 10 points per coordinate`, vars, col.hot], ['n(r), same grid', 3, col.neg]];
        const bh = 34, gap = (box.h - bars.length * bh) / (bars.length + 1);
        const ax = (v) => bx + (v / xmax) * bw;
        ctx.strokeStyle = rgba(col.line, 0.8); ctx.lineWidth = 1; draw.niceTicks(0, xmax, 5).forEach((v) => { ctx.beginPath(); ctx.moveTo(ax(v), box.y); ctx.lineTo(ax(v), box.y + box.h); ctx.stroke(); draw.text(ctx, String(v), ax(v), box.y + box.h + 18, { size: 13, color: col.muted, align: 'center' }); });
        bars.forEach(([l, v, cc], k) => {
          const y = box.y + gap + k * (bh + gap), L = Math.max(2, ax(v) - bx);
          const g = ctx.createLinearGradient(bx, 0, bx + L, 0); g.addColorStop(0, rgba(cc, 0.25)); g.addColorStop(1, rgba(cc, 0.8));
          rrect(ctx, bx, y, L, bh, 6); ctx.fillStyle = g; ctx.fill();
          draw.text(ctx, l, bx + 4, y - 6, { size: 13, color: col.fg2 });
          draw.text(ctx, v === 9.3 ? '~10¹⁰' : '10^' + Math.round(v), Math.min(bx + L + 8, bx + bw - 60), y + bh / 2 + 5, { size: 14, color: col.fg, weight: 500 });
        });
        if (vars > 80) draw.text(ctx, 'more numbers than atoms in the universe!', bx + bw, box.y + box.h + 46, { size: 14, color: col.hot, align: 'right', weight: 500 });
      });
    },
  };

  /* ======================================================================
     7. Expectation values of operators
     ====================================================================== */
  const expSlide = {
    title: 'Expectation values',
    html: R`
<ul class="c02-sm">
  <li>Every observable (energy, position, momentum …) has a quantum-mechanical <strong>operator</strong> \(\hat A\).</li>
  <li>The measured property is the expectation (average) value:</li>
</ul>
<div class="c02-eqs">
<div class="eq">\[ \braket{A}=\int\Psi^*(x)\,\hat A\,\Psi(x)\,\dd x \quad(\textstyle\int|\Psi|^2\dd x=1) \]</div>
<div class="eq"><div class="eq-label">total energy of one particle</div>
\[ E=\braket{\Psi|\Hop|\Psi}=\int\Psi^*\Big[-\tfrac12\frac{\dd^2}{\dd x^2}+V\Big]\Psi\,\dd x \]</div>
<div class="eq" style="font-size:17px"><div class="eq-label">trial \(\psi_\alpha\propto e^{-\alpha(x-x_0)^2}\) in \(V=\tfrac12\omega^2x^2\), \(\omega=1\)</div>
\[ E(\alpha)=\underbrace{\tfrac{\alpha}{2}}_{\braket{T}}+\underbrace{\tfrac12\omega^2\Big(x_0^2+\tfrac{1}{4\alpha}\Big)}_{\braket{V}}\;\ge\;\tfrac12\omega \]</div>
</div>`,
    viz(api) {
      const { col, draw, rgba } = api;
      const c = api.canvas();
      let alpha = 0.25, x0 = 0, op = 'H';
      const X = api.num.linspace(-8, 8, 801), hx = X[1] - X[0], NX = X.length;
      const psi = new Float64Array(NX), Apsi = new Float64Array(NX), integ = new Float64Array(NX), cum = new Float64Array(NX);
      let total = 0, analytic = 0;
      const ops = { x: ['x̂', 'x'], x2: ['x̂²', 'x²'], T: ['T̂ = −½ d²/dx²', 'T'], H: ['Ĥ = T̂ + ½x²', 'H'] };
      function compute() {
        const nrm = Math.pow((2 * alpha) / Math.PI, 0.25);
        for (let i = 0; i < NX; i++) psi[i] = nrm * Math.exp(-alpha * (X[i] - x0) ** 2);
        for (let i = 0; i < NX; i++) {
          const lap = i > 0 && i < NX - 1 ? (psi[i + 1] - 2 * psi[i] + psi[i - 1]) / (hx * hx) : 0, T = -0.5 * lap, Vx = 0.5 * X[i] * X[i];
          Apsi[i] = op === 'x' ? X[i] * psi[i] : op === 'x2' ? X[i] * X[i] * psi[i] : op === 'T' ? T : T + Vx * psi[i];
          integ[i] = psi[i] * Apsi[i];
        }
        let s = 0; for (let i = 0; i < NX; i++) { s += integ[i] * hx; cum[i] = s; } total = s;
        analytic = op === 'x' ? x0 : op === 'x2' ? x0 * x0 + 1 / (4 * alpha) : op === 'T' ? alpha / 2 : alpha / 2 + 0.5 * (x0 * x0 + 1 / (4 * alpha));
      }
      api.seg({ label: 'Â', options: [{ value: 'x', label: 'x̂' }, { value: 'x2', label: 'x̂²' }, { value: 'T', label: 'T̂' }, { value: 'H', label: 'Ĥ' }], value: op, onChange: (v) => { op = v; compute(); } });
      api.slider({ label: 'α (bohr⁻²)', min: 0.08, max: 2, step: 0.01, value: alpha, onInput: (v) => { alpha = v; compute(); } });
      api.slider({ label: 'x₀ (bohr)', min: -2, max: 2, step: 0.01, value: x0, onInput: (v) => { x0 = v; compute(); } });
      compute();
      let frame = 0;
      api.raf((t) => {
        frame++;
        const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
        const box = { x: 70, y: 44, w: w - 100, h: h * 0.52 - 44 };
        let ym = 0.3; for (let i = 0; i < NX; i++) ym = Math.max(ym, Math.abs(integ[i]), psi[i]);
        const ax = draw.axes(ctx, box, { xmin: -6, xmax: 6, ymin: -ym * 1.15, ymax: ym * 1.15, yticks: 4, xlabel: 'x (bohr)', ylabel: `ψ  ·  integrand ψ ${ops[op][0].split(' ')[0]} ψ` });
        const sweep = api.reduceMotion ? 1 : clamp(((t % 4) / 3), 0, 1), iMax = Math.floor(sweep * (NX - 1));
        // integrand coloured by sign (orange +, teal −), revealed by the integration cursor
        clipBox(ctx, { x: box.x, y: box.y, w: ax.sx(X[iMax]) - box.x, h: box.h });
        phaseFill(ctx, X, integ, ax, 0, api, 0.45);
        ctx.restore();
        clipBox(ctx, box);
        draw.path(ctx, X, integ, ax, { color: rgba(col.fg, 0.35), width: 1.2 });
        draw.path(ctx, X, psi, ax, { color: col.pos, width: 2.6 });
        ctx.restore();
                const xc = ax.sx(X[iMax]); ctx.strokeStyle = rgba(col.violet, 0.9); ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(xc, box.y); ctx.lineTo(xc, box.y + box.h); ctx.stroke();
        draw.text(ctx, `∫ = ${cum[iMax].toFixed(4)}`, Math.min(xc + 6, box.x + box.w - 110), box.y + 16, { size: 14, color: col.violet });
        // E(α) — variational curve
        const ebox = { x: 70, y: h * 0.52 + 60, w: w - 100, h: h - (h * 0.52 + 60) - 52 };
        const Ea = (a) => a / 2 + 0.5 * (x0 * x0 + 1 / (4 * a));
        const ea = draw.axes(ctx, ebox, { xmin: 0, xmax: 2, ymin: 0, ymax: 2.2, xlabel: 'α (bohr⁻²)', ylabel: '⟨Ĥ⟩(α) (Ha)' });
        ctx.strokeStyle = rgba(col.ok, 0.9); ctx.setLineDash([6, 5]); ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(ebox.x, ea.sy(0.5)); ctx.lineTo(ebox.x + ebox.w, ea.sy(0.5)); ctx.stroke(); ctx.setLineDash([]);
        draw.text(ctx, 'exact E₀ = ½ω', ebox.x + ebox.w - 4, ea.sy(0.5) + 18, { size: 13, color: col.ok, align: 'right' });
        const as = api.num.linspace(0.06, 2, 200);
        clipBox(ctx, ebox); draw.path(ctx, as, Float64Array.from(as, Ea), ea, { color: col.pos, width: 2.5 }); ctx.restore();
        draw.dot(ctx, ea.sx(alpha), ea.sy(Math.min(2.2, Ea(alpha))), 6, col.fg, 3);
        if (frame % 6 === 0) api.out(`<span><span class="tag">⟨${ops[op][1]}⟩ numerical ∫ =</span> <b>${total.toFixed(4)}</b></span><span><span class="tag">analytic =</span> <b>${analytic.toFixed(4)}</b></span><span><span class="tag">⟨Ĥ⟩ =</span> <b>${Ea(alpha).toFixed(4)} Ha</b> <span class="tag">≥ ½</span></span>`);
      });
    },
  };

  DFT.chapter({
    n: 2,
    title: 'Revisiting Quantum Mechanics',
    outline: ['Wave–particle duality', 'Schrödinger equation', 'Hamiltonian', 'Expectation values'],
    slides: [dualitySlide, waveSlide, hamSlide, wellSlide, qhoSlide, manySlide, expSlide],
  });
})();
