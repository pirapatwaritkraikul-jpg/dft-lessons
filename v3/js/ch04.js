/* Chapter 4 — Electronic Systems */
(function () {
  'use strict';
  const D = window.DFT; if (!D) return;
  const C = D.col, rgba = D.rgba;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const easeIO = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
  const fm = (v, d = 3) => (v < 0 ? '−' : '') + Math.abs(v).toFixed(d);
  const SUP = { '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹', '-': '⁻' };
  const sup = (s) => String(s).split('').map((ch) => SUP[ch] || ch).join('');

  function bg(ctx, w, h) {
    ctx.clearRect(0, 0, w, h);
    const g = ctx.createRadialGradient(w * 0.72, h * 0.2, 0, w * 0.72, h * 0.2, Math.max(w, h) * 0.85);
    g.addColorStop(0, 'rgba(0,0,0,0)'); g.addColorStop(1, 'rgba(0,0,0,0)');
    ctx.fillStyle = g; ctx.fillRect(0, 0, w, h);
  }
  function txt(ctx, s, x, y, o) { D.draw.text(ctx, s, x, y, o || {}); }
  /** readout writer that only touches the DOM when the text changes */
  function outer(api) { let last = ''; return (s) => { if (s !== last) { last = s; api.out(s); } }; }
  function glow(ctx, xs, ys, ax, color, width, extra) {
    ctx.save(); ctx.shadowColor = color; ctx.shadowBlur = 14;
    D.draw.path(ctx, xs, ys, ax, Object.assign({ color, width: width || 2.6 }, extra || {}));
    ctx.restore();
  }
  /** small offscreen heat-map */
  function Heat(nx, ny) {
    const cv = document.createElement('canvas'); cv.width = nx; cv.height = ny;
    const cx = cv.getContext('2d'), img = cx.createImageData(nx, ny);
    return {
      cv,
      /** val(i,j) with i → x (left→right), j → y (bottom→top); returns 0..1 */
      paint(val, cmap) {
        const d = img.data;
        for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
          const v = val(i, j), c = cmap(v), p = ((ny - 1 - j) * nx + i) * 4;
          d[p] = c[0]; d[p + 1] = c[1]; d[p + 2] = c[2]; d[p + 3] = 255;
        }
        cx.putImageData(img, 0, 0);
      },
      draw(ctx, x, y, w, h) { ctx.save(); ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = 'high'; ctx.drawImage(cv, x, y, w, h); ctx.restore(); },
    };
  }

  /* ---------------------------------------------------------------------------
     Two electrons on a line (1D model, soft-Coulomb), solved exactly by
     imaginary-time relaxation  Ψ ← Ψ − Δτ ĤΨ  (then renormalise).
     Ĥ = Σ_i [−½ ∂²_i + v(x_i)] + w(x1−x2),  w(u) = 1/√(u²+1)                */
  function TwoE(n, L) {
    const h = (2 * L) / (n - 1), x = new Float64Array(n);
    for (let i = 0; i < n; i++) x[i] = -L + i * h;
    const v = new Float64Array(n), W = new Float64Array(n * n), V = new Float64Array(n * n);
    let psi = new Float64Array(n * n), tmp = new Float64Array(n * n);
    const t = 1 / (2 * h * h);
    const o = { n, L, h, x, v, W, tau: 0, dtau: 1 / (4 / (h * h) + 8), lastE: 0, dE: 1 };
    o.setV = function (vf) {
      for (let i = 0; i < n; i++) v[i] = vf(x[i]);
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const u = x[i] - x[j]; W[i * n + j] = 1 / Math.sqrt(u * u + 1); V[i * n + j] = v[i] + v[j] + W[i * n + j]; }
    };
    o.reset = function (width) {
      const s = width || 8;
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) psi[i * n + j] = Math.exp(-(x[i] * x[i] + x[j] * x[j]) / s) * (1 + 0.15 * Math.cos(x[i] - x[j]));
      norm(psi); o.tau = 0; o.dE = 1; o.lastE = o.energies().E;
    };
    function norm(p) { let s = 0; for (let k = 0; k < p.length; k++) s += p[k] * p[k]; s = 1 / Math.sqrt(s * h * h); for (let k = 0; k < p.length; k++) p[k] *= s; }
    o.step = function (k) {
      const dt = o.dtau;
      for (let s = 0; s < k; s++) {
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
          const q = i * n + j, c = psi[q];
          const lap = (i > 0 ? psi[q - n] : 0) + (i < n - 1 ? psi[q + n] : 0) + (j > 0 ? psi[q - 1] : 0) + (j < n - 1 ? psi[q + 1] : 0) - 4 * c;
          tmp[q] = c - dt * (-t * lap + V[q] * c);
        }
        const sw = psi; psi = tmp; tmp = sw; norm(psi); o.tau += dt;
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
      const h2 = h * h; T *= h2; Ve *= h2; Vee *= h2;
      return { T, Vext: Ve, Vee, E: T + Ve + Vee };
    };
    o.psi = () => psi;
    /** n(x) = 2 ∫ |Ψ(x, x2)|² dx2   (two electrons, spin integrated) */
    o.density = function (out) { for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += psi[i * n + j] * psi[i * n + j]; out[i] = 2 * s * h; } return out; };
    return o;
  }
  /** soft-Coulomb nuclei Z=1 at ±R/2 (R = 0 → one Z = 2 "He-like" centre) */
  const vMol = (R) => (x) => -1 / Math.sqrt((x - R / 2) * (x - R / 2) + 1) - 1 / Math.sqrt((x + R / 2) * (x + R / 2) + 1);

  DFT.chapter({
    n: 4,
    title: 'Electronic Systems',
    outline: ['Simplified many-body equation', 'Electronic energy', 'Electron density', 'Wavefunction-based numerical solution'],
    slides: [
      /* ------------------------------------------------------------ 1 */
      {
        title: 'Simplified many-body equation',
        html: `
          <ul>
            <li>Born–Oppenheimer: nuclei are frozen, only the <em>interacting electrons</em> remain.</li>
          </ul>
          <div class="eq">\\[ \\Hop_e\\,\\Psi(\\vx_1,\\vx_2,\\dots,\\vx_N)=E\\,\\Psi(\\vx_1,\\vx_2,\\dots,\\vx_N) \\]
          \\[ \\vx_i=(\\vr_i,\\sigma_i)\\quad\\text{all degrees of freedom of electron } i \\]</div>
          <ul>
            <li>Ψ depends on <span class="pos">4N variables</span> (3 space + 1 spin each).</li>
            <li>Tabulating Ψ on a grid of \\(M\\) points per axis needs \\((2M^3)^N\\) numbers — a formidable task beyond a few electrons.</li>
          </ul>
          <div class="callout">Is there any way to simplify the problem even further?</div>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, r = api.num.rng(11);
          let N = 6, M = 10;
          const nuc = [{ x: 0.3, y: 0.42 }, { x: 0.68, y: 0.35 }, { x: 0.52, y: 0.7 }];
          const el = [...Array(30)].map((_, i) => ({ bx: 0.1 + r() * 0.8, by: 0.12 + r() * 0.76, px: r() * 6.3, py: r() * 6.3, fx: 0.35 + r() * 0.5, fy: 0.3 + r() * 0.5, spin: i % 2 ? -1 : 1, a: 0 }));
          api.slider({ label: 'N', min: 1, max: 30, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => { N = v; upd(); } });
          api.slider({ label: 'M (grid pts/axis)', min: 4, max: 20, step: 1, value: M, fmt: (v) => v.toFixed(0), onInput: (v) => { M = v; upd(); } });
          function upd() {
            const lg = N * Math.log10(2 * M * M * M);
            api.out(`<span><span class="tag">variables</span> 4N = <b>${4 * N}</b></span><span><span class="tag">numbers to store Ψ</span> (2M³)<sup>N</sup> = <b>10<sup>${lg.toFixed(1)}</sup></b></span><span><span class="tag">e–e pairs</span> <b>${(N * (N - 1)) / 2}</b></span>`);
          }
          upd();
          api.raf((t, dt) => {
            const { w, h } = c; bg(ctx, w, h);
            const tt = api.reduceMotion ? 0 : t;
            // ---- left: configuration snapshot
            const bx = 20, by = 44, bw = w * 0.44, bh = h - 120;
            ctx.save(); ctx.strokeStyle = rgba(C.line2, 0.7); ctx.setLineDash([4, 6]); ctx.strokeRect(bx, by, bw, bh); ctx.restore();
            txt(ctx, 'one configuration (x₁ … x_N)', bx, by - 14, { size: 14, color: C.muted });
            nuc.forEach((p) => {
              const X = bx + p.x * bw, Y = by + p.y * bh;
              D.draw.dot(ctx, X, Y, 9, C.violet, 3.2);
              txt(ctx, '+', X, Y + 5, { size: 16, align: 'center', color: DFT.col.onpos, weight: 600 });
            });
            txt(ctx, 'nuclei frozen (BO)', bx + bw - 8, by + bh - 10, { size: 13, color: C.violet, align: 'right' });
            el.forEach((e, i) => {
              e.a += ((i < N ? 1 : 0) - e.a) * Math.min(1, dt * 6);
              if (e.a < 0.02) return;
              const X = bx + (e.bx + 0.05 * Math.sin(tt * e.fx * 2 + e.px)) * bw, Y = by + (e.by + 0.05 * Math.cos(tt * e.fy * 2 + e.py)) * bh;
              const col = e.spin > 0 ? C.pos : C.neg;
              ctx.globalAlpha = e.a;
              D.draw.dot(ctx, X, Y, 5.5, col, 3.5);
              D.draw.arrow(ctx, X + 11, Y + 8 * e.spin, X + 11, Y - 9 * e.spin, { color: col, width: 1.8, head: 6 });
              if (N <= 12) txt(ctx, 'x' + (i + 1), X - 9, Y - 10, { size: 13, color: C.fg2, align: 'right' });
              ctx.globalAlpha = 1;
            });
            txt(ctx, `Ψ(x₁, …, x${N}) → ${4 * N} variables`, bx, by + bh + 34, { size: 18, color: C.fg, font: 'mono' });
            // ---- right: storage cost (log scale)
            const per = Math.log10(2 * M * M * M);
            const ymax = Math.max(90, Math.ceil((per * 30) / 20) * 20);
            const ax = D.draw.axes(ctx, { x: w * 0.56, y: 44, w: w * 0.4, h: h - 120 }, { xmin: 0.5, xmax: 30.5, ymin: 0, ymax, xticks: [1, 5, 10, 15, 20, 25, 30], yticks: 5, xlabel: 'N electrons', ylabel: 'log₁₀(# numbers)' });
            const bwid = (ax.sx(2) - ax.sx(1)) * 0.72;
            for (let k = 1; k <= 30; k++) {
              const v = k * per, X = ax.sx(k) - bwid / 2, Y = ax.sy(v), y0 = ax.sy(0);
              const on = k <= N;
              const g = ctx.createLinearGradient(0, Y, 0, y0);
              g.addColorStop(0, rgba(v > 80 ? C.hot : C.pos, on ? 0.95 : 0.16)); g.addColorStop(1, rgba(C.pos, on ? 0.25 : 0.05));
              ctx.fillStyle = g; ctx.fillRect(X, Y, bwid, y0 - Y);
            }
            const ref = (yv, s, col) => { const Y = ax.sy(yv); if (Y < 44) return; ctx.save(); ctx.strokeStyle = col; ctx.setLineDash([6, 5]); ctx.beginPath(); ctx.moveTo(ax.sx(0.5), Y); ctx.lineTo(ax.sx(30.5), Y); ctx.stroke(); ctx.restore(); txt(ctx, s, ax.sx(1), Y - 6, { size: 13, color: col }); };
            ref(80, '≈10⁸⁰ atoms in the observable universe', C.hot);
            ref(11, '1 TB of RAM ≈ 10¹¹ numbers', C.fg2);
            const vN = N * per;
            txt(ctx, '10' + sup(vN.toFixed(0)), ax.sx(N), Math.max(60, ax.sy(vN) - 10), { size: 16, align: 'center', color: vN > 80 ? C.hot : C.pos, weight: 500 });
          });
        },
      },
      /* ------------------------------------------------------------ 2 */
      {
        title: 'Electronic Hamiltonian',
        html: `
          <div class="eq">\\[ \\Hop_e = \\underbrace{-\\tfrac12\\sum_{i}\\nabla_i^2}_{\\color{#a48bff}{\\hat T}}
            + \\underbrace{\\sum_{i\\lt j}\\frac{1}{|\\vr_i-\\vr_j|}}_{\\color{#3fd0c9}{\\hat V_{ee}}}
            + \\underbrace{\\sum_i v_{\\rm ext}(\\vr_i)}_{\\color{#ffb347}{\\hat V_{\\rm ext}}} \\]
            \\[ v_{\\rm ext}(\\vr)=-\\sum_A \\frac{Z_A}{|\\vr-\\vR_A|} \\]</div>
          <ul>
            <li><span class="violet">Kinetic energy</span> of every electron</li>
            <li><span class="neg">Electron–electron</span> repulsion: one term per pair, \\(N(N-1)/2\\)</li>
            <li><span class="pos">Electron–nuclei</span> attraction: nuclei act as an external field</li>
          </ul>
          <small>Picture: classical point charges on prescribed paths (illustration of the three terms, not a quantum solution). Atomic units.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, r = api.num.rng(5);
          let N = 4, R = 2.8, hl = 'all';
          const P = [...Array(6)].map((_, i) => ({ k: i % 2, a: 0.8 + r() * 1.1, b: 0.7 + r() * 1.1, w1: 0.55 + r() * 0.55, w2: 0.5 + r() * 0.6, p: r() * 6.3, q: r() * 6.3 }));
          const sm = { T: 0, Vee: 0, Vext: 0 };
          api.seg({ label: 'highlight', options: [{ value: 'all', label: 'all' }, { value: 'T', label: 'T̂' }, { value: 'Vee', label: 'V̂ee' }, { value: 'Vext', label: 'V̂ext' }], value: hl, onChange: (v) => (hl = v) });
          api.slider({ label: 'N', min: 2, max: 6, step: 2, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => (N = v) });
          api.slider({ label: 'R (bohr)', min: 1.4, max: 5, step: 0.1, value: R, fmt: (v) => v.toFixed(1), onInput: (v) => (R = v) });
          let time = 0;
          api.raf((t, dt) => {
            time += api.reduceMotion ? dt * 0.2 : dt;
            const { w, h } = c; bg(ctx, w, h);
            const sw = w * 0.6, sh = h - 30, s = Math.min(sw / 11, sh / 7.5), cx0 = 20 + sw / 2, cy0 = 20 + sh / 2;
            const X = (x) => cx0 + x * s, Y = (y) => cy0 - y * s;
            const Z = N / 2, nucs = [{ x: -R / 2, y: 0 }, { x: R / 2, y: 0 }];
            const e = [];
            for (let i = 0; i < N; i++) {
              const p = P[i], n0 = nucs[p.k];
              e.push({ x: n0.x + p.a * Math.cos(p.w1 * time + p.p), y: n0.y + p.b * Math.sin(p.w2 * time + p.q), vx: -p.a * p.w1 * Math.sin(p.w1 * time + p.p), vy: p.b * p.w2 * Math.cos(p.w2 * time + p.q), s: i % 2 ? -1 : 1 });
            }
            let T = 0, Vee = 0, Vext = 0;
            e.forEach((a) => { T += 0.5 * (a.vx * a.vx + a.vy * a.vy); nucs.forEach((n0) => (Vext -= Z / Math.hypot(a.x - n0.x, a.y - n0.y))); });
            for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) Vee += 1 / Math.hypot(e[i].x - e[j].x, e[i].y - e[j].y);
            const k = Math.min(1, dt * 8); sm.T += (T - sm.T) * k; sm.Vee += (Vee - sm.Vee) * k; sm.Vext += (Vext - sm.Vext) * k;
            const al = (key) => (hl === 'all' || hl === key ? 1 : 0.12);
            // e–n lines
            ctx.save(); ctx.globalAlpha = al('Vext'); ctx.setLineDash([3, 5]);
            e.forEach((a) => nucs.forEach((n0) => { const d = Math.hypot(a.x - n0.x, a.y - n0.y); ctx.strokeStyle = rgba(C.pos, clamp(0.9 / d, 0.15, 0.9)); ctx.lineWidth = clamp(2.2 / d, 0.6, 3); ctx.beginPath(); ctx.moveTo(X(a.x), Y(a.y)); ctx.lineTo(X(n0.x), Y(n0.y)); ctx.stroke(); }));
            ctx.restore();
            // e–e lines
            ctx.save(); ctx.globalAlpha = al('Vee'); ctx.shadowColor = C.neg; ctx.shadowBlur = 8;
            for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) { const d = Math.hypot(e[i].x - e[j].x, e[i].y - e[j].y); ctx.strokeStyle = rgba(C.neg, clamp(1.2 / d, 0.2, 0.95)); ctx.lineWidth = clamp(3 / d, 0.7, 5); ctx.beginPath(); ctx.moveTo(X(e[i].x), Y(e[i].y)); ctx.lineTo(X(e[j].x), Y(e[j].y)); ctx.stroke(); }
            ctx.restore();
            // nuclei
            nucs.forEach((n0) => { D.draw.dot(ctx, X(n0.x), Y(n0.y), 12, C.violet, 3); txt(ctx, '+' + Z, X(n0.x), Y(n0.y) + 5, { size: 14, align: 'center', color: DFT.col.onpos, weight: 600 }); });
            // electrons + velocity
            e.forEach((a) => {
              const col = a.s > 0 ? C.pos : C.neg;
              D.draw.dot(ctx, X(a.x), Y(a.y), 6, C.fg, 3);
              ctx.save(); ctx.globalAlpha = al('T');
              D.draw.arrow(ctx, X(a.x), Y(a.y), X(a.x + a.vx * 0.7), Y(a.y + a.vy * 0.7), { color: C.violet, width: 2.2, head: 8 });
              ctx.restore();
              txt(ctx, a.s > 0 ? '↑' : '↓', X(a.x) - 12, Y(a.y) - 8, { size: 14, color: col, align: 'center' });
            });
            txt(ctx, `${(N * (N - 1)) / 2} e–e pairs · ${N * 2} e–n terms`, 24, h - 14, { size: 14, color: C.muted });
            // bars
            const bx = w * 0.66, bw = w * 0.31, rows = [['T', sm.T, C.violet], ['Vee', sm.Vee, C.neg], ['Vext', sm.Vext, C.pos], ['E', sm.T + sm.Vee + sm.Vext, C.fg]];
            const lim = Math.max(4, Math.abs(sm.Vext) * 1.1), x0 = bx + bw * (lim / (lim + lim * 0.6));
            const sc = (bw * 0.95) / (lim * 1.6);
            txt(ctx, 'energy (Ha)', bx, 40, { size: 14, color: C.muted });
            ctx.strokeStyle = C.line2; ctx.beginPath(); ctx.moveTo(x0 + 0.5, 56); ctx.lineTo(x0 + 0.5, 56 + rows.length * 74); ctx.stroke();
            rows.forEach((rw, i) => {
              const y = 70 + i * 74, v = rw[1], on = hl === 'all' || hl === rw[0] || rw[0] === 'E';
              const len = clamp(v, -lim, lim * 0.6) * sc;
              ctx.save(); ctx.globalAlpha = on ? 1 : 0.25; ctx.shadowColor = rw[2]; ctx.shadowBlur = 10;
              ctx.fillStyle = rgba(rw[2], rw[0] === 'E' ? 0.5 : 0.8); ctx.fillRect(Math.min(x0, x0 + len), y, Math.abs(len), 24); ctx.restore();
              const lab = { T: 'T', Vee: 'V_ee', Vext: 'V_ext', E: 'E (sum)' }[rw[0]];
              txt(ctx, lab, bx, y + 46, { size: 15, color: rw[2] });
              txt(ctx, fm(v, 2), bx + bw, y + 46, { size: 15, color: C.fg, align: 'right' });
            });
          });
          api.out('<span class="tag">nuclear repulsion Z<sub>A</sub>Z<sub>B</sub>/R is a constant under BO and is added separately</span>');
        },
      },
      /* ------------------------------------------------------------ 3 */
      {
        title: 'Electronic energy', ratio: 0.63,
        html: `
          <div class="eq">\\[ E=\\frac{\\bra{\\Psi}\\Hop_e\\ket{\\Psi}}{\\braket{\\Psi|\\Psi}}=\\int\\Psi^*\\,\\Hop_e\\,\\Psi\\;\\dd\\vx_1\\cdots\\dd\\vx_N \\]
          \\[ E = T + V_{ee} + V_{\\rm ext} \\]</div>
          <ul>
            <li>Exact example: <strong>two electrons on a line</strong>, Ψ(x₁, x₂) on a 64×64 grid.</li>
            <li>Ψ relaxes to the ground state by \\(\\Psi\\leftarrow\\Psi-\\Delta\\tau\\,\\Hop_e\\Psi\\) (imaginary time); each term is evaluated with the same Ĥ.</li>
            <li>Note the dip of |Ψ|² along \\(x_1=x_2\\): electrons avoid each other.</li>
          </ul>
          <small>1D model: \\(v(x)=-\\sum_A 1/\\sqrt{(x-X_A)^2+1}\\), \\(w(u)=1/\\sqrt{u^2+1}\\). R = 0 is He-like.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const S = TwoE(64, 7), n = S.n, hm = Heat(n, n);
          let R = 0, conv = false; const hist = [];
          S.setV(vMol(R)); S.reset();
          api.slider({ label: 'R (bohr)', min: 0, max: 6, step: 0.1, value: R, fmt: (v) => v.toFixed(1), onInput: (v) => { R = v; S.setV(vMol(R)); conv = false; } });
          api.button('restart from trial Ψ', () => { S.reset(); hist.length = 0; conv = false; }, { primary: true });
          let en = S.energies();
          api.raf(() => {
            if (!conv) { S.step(api.reduceMotion ? 60 : 5); en = S.energies(); hist.push([S.tau, en.E]); if (hist.length > 600) hist.shift(); if (S.dE < 2e-9) conv = true; }
            const { w, h } = c; bg(ctx, w, h);
            const s = Math.min(h - 96, w * 0.52), bx = 62, by = 38;
            const psi = S.psi(); let mx = 0; for (let k = 0; k < psi.length; k++) mx = Math.max(mx, psi[k] * psi[k]);
            hm.paint((i, j) => Math.pow((psi[i * n + j] * psi[i * n + j]) / mx, 0.8), D.cmap.density);
            hm.draw(ctx, bx, by, s, s);
            const ax = D.draw.axes(ctx, { x: bx, y: by, w: s, h: s }, { xmin: -7, xmax: 7, ymin: -7, ymax: 7, grid: false, xticks: [-6, -3, 0, 3, 6], yticks: [-6, -3, 0, 3, 6], xlabel: 'x₁ (bohr)', ylabel: 'x₂' });
            ctx.save(); ctx.setLineDash([5, 6]); ctx.strokeStyle = rgba(C.fg, 0.45); ctx.beginPath(); ctx.moveTo(ax.sx(-7), ax.sy(-7)); ctx.lineTo(ax.sx(7), ax.sy(7)); ctx.stroke(); ctx.restore();
            txt(ctx, 'x₁ = x₂', ax.sx(4.6), ax.sy(5.3), { size: 13, color: C.fg2, rotate: -Math.PI / 4 });
            txt(ctx, '|Ψ(x₁,x₂)|²', bx + s, by - 10, { size: 14, color: C.pos, align: 'right' });
            [-R / 2, R / 2].forEach((X) => { D.draw.dot(ctx, ax.sx(X), by + s + 2, 4, C.violet, 3); D.draw.dot(ctx, bx - 2, ax.sy(X), 4, C.violet, 3); });
            // bars
            const rx = bx + s + 64, rw = w - rx - 18;
            const rows = [['T', en.T, C.violet], ['V_ee', en.Vee, C.neg], ['V_ext', en.Vext, C.pos], ['E', en.E, conv ? C.ok : C.fg]];
            const lo = -4, hi = 1.5, X0 = rx + (rw * -lo) / (hi - lo), sc = rw / (hi - lo);
            txt(ctx, '⟨Ψ|term|Ψ⟩  (Ha)', rx, by + 4, { size: 14, color: C.muted });
            ctx.strokeStyle = C.line2; ctx.beginPath(); ctx.moveTo(X0 + 0.5, by + 16); ctx.lineTo(X0 + 0.5, by + 16 + 4 * 48); ctx.stroke();
            rows.forEach((rr, i) => {
              const y = by + 22 + i * 48, len = clamp(rr[1], lo, hi) * sc;
              ctx.save(); ctx.shadowColor = rr[2]; ctx.shadowBlur = 10; ctx.fillStyle = rgba(rr[2], 0.75); ctx.fillRect(Math.min(X0, X0 + len), y, Math.abs(len), 16); ctx.restore();
              txt(ctx, rr[0], rx, y + 34, { size: 14, color: rr[2] });
              txt(ctx, fm(rr[1], 4), rx + rw, y + 34, { size: 14, color: C.fg, align: 'right' });
            });
            // history
            const hy = by + 250, hh = s - 250 + by - 20;
            if (hist.length > 1 && hh > 60) {
              let ymin = Infinity, ymax = -Infinity; hist.forEach((p) => { ymin = Math.min(ymin, p[1]); ymax = Math.max(ymax, p[1]); });
              const pad = Math.max(0.05, (ymax - ymin) * 0.12);
              const a2 = D.draw.axes(ctx, { x: rx + 30, y: hy, w: rw - 30, h: hh }, { xmin: hist[0][0], xmax: Math.max(hist[hist.length - 1][0], hist[0][0] + 1), ymin: ymin - pad, ymax: ymax + pad, xticks: 3, yticks: 3, xlabel: 'τ', ylabel: 'E(τ)' });
              glow(ctx, hist.map((p) => p[0]), hist.map((p) => p[1]), a2, conv ? C.ok : C.pos, 2.2);
            }
          });
          api.raf(() => (api.__o || (api.__o = outer(api)))(`<span><span class="tag">τ</span> <b>${S.tau.toFixed(2)}</b></span><span><span class="tag">E</span> <b style="color:${conv ? 'var(--ok)' : 'var(--fg)'}">${fm(en.E, 4)} Ha</b></span><span><span class="tag">T</span> <b>${fm(en.T, 3)}</b></span><span><span class="tag">V<sub>ee</sub></span> <b>${fm(en.Vee, 3)}</b></span><span><span class="tag">V<sub>ext</sub></span> <b>${fm(en.Vext, 3)}</b></span><span class="tag">${conv ? 'converged ✓' : 'relaxing…'}</span>`));
        },
      },
      /* ------------------------------------------------------------ 4 */
      {
        title: 'Electron density', ratio: 0.63,
        html: `
          <div class="eq" style="font-size:19px">\\[ n(\\vr)=N\\!\\int\\!|\\Psi(\\vr,\\sigma_1,\\vx_2,\\dots,\\vx_N)|^2\\,\\dd\\sigma_1\\dd\\vx_2\\cdots\\dd\\vx_N \\]
          \\[ \\int n(\\vr)\\,\\dd\\vr = N \\]</div>
          <ul>
            <li>Every sample of |Ψ|² is a <em>snapshot</em> of all electron positions.</li>
            <li>Drop every electron of every snapshot onto the same axis → the histogram is \\(n\\).</li>
            <li>The many-variable Ψ collapses to a function of <span class="pos">one point r</span>.</li>
          </ul>
          <small>Same 1D two-electron model (N = 2): \\(n(x)=2\\int|\\Psi(x,x_2)|^2\\dd x_2\\).</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, rng = api.num.rng(3);
          const S = TwoE(64, 7), n = S.n, hm = Heat(n, n), NB = 56;
          let R = 2, rate = 30, paused = false, dirty = true, acc = 0;
          const nx = new Float64Array(n), cdf = new Float64Array(n * n), hist = new Float64Array(NB);
          let samples = 0; const dots = []; const flights = []; let snap = null;
          S.setV(vMol(R)); S.reset(); S.step(900);
          function rebuild() {
            const p = S.psi(); let s = 0; for (let k = 0; k < p.length; k++) { s += p[k] * p[k]; cdf[k] = s; }
            for (let k = 0; k < p.length; k++) cdf[k] /= s;
            S.density(nx); hist.fill(0); samples = 0; dots.length = 0; flights.length = 0;
          }
          function sample() {
            const u = rng(); let lo = 0, hi = cdf.length - 1;
            while (lo < hi) { const m = (lo + hi) >> 1; if (cdf[m] < u) lo = m + 1; else hi = m; }
            const i = (lo / n) | 0, j = lo % n;
            return [S.x[i] + (rng() - 0.5) * S.h, S.x[j] + (rng() - 0.5) * S.h];
          }
          const bin = (x) => clamp(Math.floor(((x + 7) / 14) * NB), 0, NB - 1);
          api.slider({ label: 'samples / s', min: 0, max: 3.3, step: 0.01, value: Math.log10(rate), fmt: (v) => Math.round(Math.pow(10, v)).toString(), onInput: (v) => (rate = Math.pow(10, v)) });
          api.slider({ label: 'R (bohr)', min: 0, max: 5, step: 0.1, value: R, fmt: (v) => v.toFixed(1), onInput: (v) => { R = v; S.setV(vMol(R)); S.dE = 1; dirty = true; } });
          const pb = api.button('pause', () => { paused = !paused; pb.textContent = paused ? 'play' : 'pause'; });
          api.button('clear', () => rebuild());
          let geo = null;
          api.raf((t, dt) => {
            if (dirty) { S.step(80); if (S.dE < 1e-8) { dirty = false; rebuild(); } }
            const { w, h } = c; bg(ctx, w, h);
            const s = Math.min(h - 196, w * 0.44), bx = 62, by = 36;
            const p = S.psi(); let mx = 0; for (let k = 0; k < p.length; k++) mx = Math.max(mx, p[k] * p[k]);
            hm.paint((i, j) => 0.45 * Math.pow((p[i * n + j] * p[i * n + j]) / mx, 0.8), D.cmap.density);
            hm.draw(ctx, bx, by, s, s);
            const ax = D.draw.axes(ctx, { x: bx, y: by, w: s, h: s }, { xmin: -7, xmax: 7, ymin: -7, ymax: 7, grid: false, xticks: [-6, -3, 0, 3, 6], yticks: [-6, -3, 0, 3, 6], xlabel: 'x₁', ylabel: 'x₂' });
            txt(ctx, 'snapshots (x₁, x₂) ~ |Ψ|²', bx + s, by - 10, { size: 14, color: C.pos, align: 'right' });
            const dx0 = bx + s + 70, dw = w - dx0 - 22;
            let nmax = 0; for (let i = 0; i < n; i++) nmax = Math.max(nmax, nx[i]);
            const a2 = D.draw.axes(ctx, { x: dx0, y: by, w: dw, h: s }, { xmin: -7, xmax: 7, ymin: 0, ymax: Math.max(0.1, nmax * 1.35), xticks: [-6, -3, 0, 3, 6], yticks: 4, xlabel: 'x (bohr)', ylabel: 'n(x)' });
            geo = { ax, a2 };
            // sampling
            if (!dirty && !paused) {
              acc += rate * dt; let k = Math.min(400, Math.floor(acc)); acc -= k;
              while (k-- > 0) {
                const sm = sample(); snap = { x1: sm[0], x2: sm[1], t };
                dots.push([sm[0], sm[1], t]); if (dots.length > 1400) dots.shift();
                if (rate < 12) { flights.push({ x: sm[0], from: sm, t0: t, c: C.pos }, { x: sm[1], from: sm, t0: t, c: C.neg }); }
                else { hist[bin(sm[0])]++; hist[bin(sm[1])]++; samples++; }
              }
            }
            // dots
            dots.forEach((d) => { const age = t - d[2], a = clamp(1 - age / 6, 0.18, 1); ctx.fillStyle = rgba(C.fg, 0.55 * a); ctx.beginPath(); ctx.arc(ax.sx(d[0]), ax.sy(d[1]), 1.8, 0, 7); ctx.fill(); });
            if (snap && t - snap.t < 0.6) D.draw.dot(ctx, ax.sx(snap.x1), ax.sy(snap.x2), 4, C.fg, 4);
            // histogram n_est = counts / (S Δx)
            const db = 14 / NB;
            if (samples > 0) {
              for (let b = 0; b < NB; b++) {
                const v = hist[b] / (samples * db), X1 = a2.sx(-7 + b * db), X2 = a2.sx(-7 + (b + 1) * db);
                ctx.fillStyle = rgba(C.neg, 0.35); ctx.fillRect(X1 + 1, a2.sy(Math.min(v, a2.o.ymax)), X2 - X1 - 2, a2.sy(0) - a2.sy(Math.min(v, a2.o.ymax)));
              }
            }
            glow(ctx, S.x, nx, a2, C.pos, 2.6);
            // flights
            for (let i = flights.length - 1; i >= 0; i--) {
              const f = flights[i], u = (t - f.t0) / 0.55;
              if (u >= 1) { hist[bin(f.x)]++; if (f.c === C.neg) samples++; flights.splice(i, 1); continue; }
              const e = easeIO(clamp(u, 0, 1)), X0 = ax.sx(f.from[0]), Y0 = ax.sy(f.from[1]), X1 = a2.sx(f.x), Y1 = a2.sy(0);
              const X = X0 + (X1 - X0) * e, Y = Y0 + (Y1 - Y0) * e - Math.sin(Math.PI * e) * 50;
              D.draw.dot(ctx, X, Y, 4.5, f.c, 3.5);
            }
            // wire: the physical line with one snapshot
            const wy = by + s + 92, wl = 62, wr = w - 22, WX = (x) => wl + ((x + 7) / 14) * (wr - wl);
            ctx.strokeStyle = C.line2; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(wl, wy); ctx.lineTo(wr, wy); ctx.stroke(); ctx.lineWidth = 1;
            [-R / 2, R / 2].forEach((X) => D.draw.dot(ctx, WX(X), wy, 7, C.violet, 3));
            txt(ctx, 'physical line: one snapshot of the 2 electrons  (● nuclei)', wl, wy - 22, { size: 13, color: C.muted });
            if (snap) { D.draw.dot(ctx, WX(snap.x1), wy, 6, C.pos, 4); D.draw.dot(ctx, WX(snap.x2), wy, 6, C.neg, 4); txt(ctx, 'e₁', WX(snap.x1), wy + 24, { size: 13, color: C.pos, align: 'center' }); txt(ctx, 'e₂', WX(snap.x2), wy + 24, { size: 13, color: C.neg, align: 'center' }); }
            if (dirty) txt(ctx, 'relaxing Ψ for new R…', dx0 + dw, by + 20, { size: 14, color: C.pos, align: 'right' });
          });
          api.raf(() => {
            let I = 0; for (let i = 0; i < n; i++) I += nx[i]; I = (I - 0.5 * (nx[0] + nx[n - 1])) * S.h;
            (api.__o || (api.__o = outer(api)))(`<span><span class="tag">snapshots</span> <b>${samples}</b></span><span><span class="tag">electrons dropped</span> <b>${2 * samples}</b></span><span><span class="tag">∫n dx</span> <b>${I.toFixed(3)}</b> = N</span><span><span style="color:var(--pos)">━</span> exact n(x) <span style="color:var(--neg)">▮</span> histogram</span>`);
          });
          rebuild();
        },
      },
      /* ------------------------------------------------------------ 5 */
      {
        title: 'External potential via the density',
        html: `
          <div class="eq">\\[ V_{\\rm ext}=\\Big\\langle\\Psi\\Big|\\sum_{i} v_{\\rm ext}(\\vr_i)\\Big|\\Psi\\Big\\rangle=\\int v_{\\rm ext}(\\vr)\\,n(\\vr)\\,\\dd\\vr \\]</div>
          <ul>
            <li>Under Born–Oppenheimer the nuclei are an <em>external field</em> for the electrons.</li>
            <li>The N-electron integral reduces to a 3D integral over \\(n(\\vr)\\).</li>
          </ul>
          <div class="eq">\\[ E = T[\\Psi] + V_{ee}[\\Psi] + \\int v_{\\rm ext}(\\vr)\\,n(\\vr)\\,\\dd\\vr \\]</div>
          <small>Same exact two-electron 1D model. The sweep accumulates \\(\\int_{-\\infty}^{x} v\\,n\\,\\dd x'\\); it ends at the value of \\(\\bra{\\Psi}\\hat V_{\\rm ext}\\ket{\\Psi}\\) computed from Ψ(x₁,x₂).</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const S = TwoE(64, 7), n = S.n;
          let R = 2.5, dirty = true, sweep0 = 0;
          const nx = new Float64Array(n), prod = new Float64Array(n), run = new Float64Array(n);
          S.setV(vMol(R)); S.reset(); S.step(700);
          let ev = S.energies();
          function rebuild() { S.density(nx); let a = 0; for (let i = 0; i < n; i++) { prod[i] = S.v[i] * nx[i]; if (i > 0) a += 0.5 * (prod[i] + prod[i - 1]) * S.h; run[i] = a; } ev = S.energies(); }
          api.slider({ label: 'R (bohr)', min: 0, max: 6, step: 0.1, value: R, fmt: (v) => v.toFixed(1), onInput: (v) => { R = v; S.setV(vMol(R)); S.dE = 1; dirty = true; } });
          api.button('replay sweep', () => (sweep0 = -1));
          api.raf((t) => {
            if (dirty) { S.step(80); rebuild(); if (S.dE < 1e-8) dirty = false; }
            if (sweep0 < 0) sweep0 = t;
            const u = api.reduceMotion ? 1 : clamp((t - sweep0) / 4, 0, 1), xc = -7 + 14 * easeIO(u);
            const { w, h } = c; bg(ctx, w, h);
            const L = 70, Wd = w - L - 80, h1 = (h - 120) * 0.52;
            let nmax = 0; for (let i = 0; i < n; i++) nmax = Math.max(nmax, nx[i]);
            const a1 = D.draw.axes(ctx, { x: L, y: 38, w: Wd, h: h1 }, { xmin: -7, xmax: 7, ymin: -2.2, ymax: 0.4, yticks: [-2, -1.5, -1, -0.5, 0], xticks: [-6, -3, 0, 3, 6], ylabel: 'v_ext(x) (Ha)' });
            // n(x) on a right-hand scale
            const nTop = Math.max(0.1, nmax * 1.15), ny = (v) => a1.sy(-2.2) - (v / nTop) * (a1.sy(-2.2) - a1.sy(0.4));
            const axn = { sx: a1.sx, sy: ny, o: { ymin: 0, ymax: nTop } };
            D.draw.path(ctx, S.x, nx, axn, { color: C.pos, width: 0, fill: rgba(C.pos, 0.16), base: 0 });
            glow(ctx, S.x, nx, axn, C.pos, 2.6);
            glow(ctx, S.x, S.v, a1, C.neg, 2.6);
            txt(ctx, 'n(x)', L + Wd + 8, ny(nmax), { size: 14, color: C.pos });
            [0, nTop / 2].forEach((v) => txt(ctx, v.toFixed(2), L + Wd + 8, ny(v) + 4, { size: 13, color: rgba(C.pos, 0.8) }));
            [-R / 2, R / 2].forEach((X) => D.draw.dot(ctx, a1.sx(X), a1.sy(0.25), 6, C.violet, 3));
            // integrand + running integral
            const y2 = 38 + h1 + 62, h2 = h - y2 - 58;
            let pmin = 0; for (let i = 0; i < n; i++) pmin = Math.min(pmin, prod[i]);
            const a2 = D.draw.axes(ctx, { x: L, y: y2, w: Wd, h: h2 }, { xmin: -7, xmax: 7, ymin: pmin * 1.2 - 0.01, ymax: 0.05, yticks: 3, xticks: [-6, -3, 0, 3, 6], xlabel: 'x (bohr)', ylabel: 'v_ext(x)·n(x)' });
            const k = clamp(Math.round(((xc + 7) / 14) * (n - 1)), 1, n - 1);
            D.draw.path(ctx, S.x.subarray(0, k + 1), prod.subarray(0, k + 1), a2, { width: 0, fill: rgba(C.violet, 0.4), base: 0 });
            glow(ctx, S.x, prod, a2, C.violet, 2.2);
            const rmin = Math.min(-0.01, run[n - 1]);
            const ry = (v) => a2.sy(0.05) + ((0.05 - v) / (0.05 - rmin * 1.1)) * (a2.sy(pmin * 1.2 - 0.01) - a2.sy(0.05));
            const axr = { sx: a2.sx, sy: ry, o: { ymin: rmin, ymax: 0 } };
            D.draw.path(ctx, S.x.subarray(0, k + 1), run.subarray(0, k + 1), axr, { color: C.ok, width: 2.4, dash: [6, 4] });
            ctx.strokeStyle = rgba(C.fg, 0.5); ctx.beginPath(); ctx.moveTo(a2.sx(S.x[k]), 38); ctx.lineTo(a2.sx(S.x[k]), y2 + h2); ctx.stroke();
            D.draw.dot(ctx, a2.sx(S.x[k]), ry(run[k]), 5, C.ok, 3);
            txt(ctx, '∫ = ' + fm(run[k], 4), a2.sx(S.x[k]) + (k > n * 0.7 ? -10 : 10), ry(run[k]) - 10, { size: 15, color: C.ok, align: k > n * 0.7 ? 'right' : 'left' });
            txt(ctx, 'running ∫ v n dx  - -', L + Wd - 4, ry(run[n - 1]) - 12, { size: 13, color: C.ok, align: 'right' });
          });
          api.raf(() => {
            let I = 0; for (let i = 0; i < n; i++) I += nx[i]; I = (I - 0.5 * (nx[0] + nx[n - 1])) * S.h;
            (api.__o || (api.__o = outer(api)))(`<span><span class="tag">∫ v n dx</span> <b>${fm(run[n - 1], 4)} Ha</b></span><span><span class="tag">⟨Ψ|V̂<sub>ext</sub>|Ψ⟩</span> <b>${fm(ev.Vext, 4)} Ha</b></span><span><span class="tag">∫ n dx</span> <b>${I.toFixed(3)}</b></span>${dirty ? '<span class="tag">relaxing Ψ…</span>' : ''}`);
          });
          rebuild();
        },
      },
      /* ------------------------------------------------------------ 6 */
      {
        title: 'Variational principle',
        html: `
          <div class="eq">\\[ E[\\Psi_{\\rm trial}]=\\frac{\\bra{\\Psi_{\\rm trial}}\\Hop\\ket{\\Psi_{\\rm trial}}}{\\braket{\\Psi_{\\rm trial}|\\Psi_{\\rm trial}}}\\;\\ge\\;E_0 \\]
          \\[ E_0=\\min_{\\Psi}E[\\Psi] \\]</div>
          <ul>
            <li>Ĥ is Hermitian → any approximate Ψ gives an energy <em>above</em> \\(E_0\\); equality only for \\(\\Psi=\\Psi_0\\).</li>
            <li>Hydrogen atom, two trial families:</li>
          </ul>
          <div class="eq" style="font-size:19px">\\[ e^{-\\zeta r}:\\; E(\\zeta)=\\tfrac{\\zeta^2}{2}-\\zeta \\]
          \\[ e^{-\\alpha r^2}:\\; E(\\alpha)=\\tfrac{3\\alpha}{2}-2\\sqrt{\\tfrac{2\\alpha}{\\pi}} \\]</div>
          <div class="callout hot">For N electrons the search runs over Ψ with 4N variables — extremely expensive. How do we continue?</div>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          let fam = 'S', p = 0.45, target = null, trail = [];
          const F = {
            S: { lo: 0.2, hi: 2.5, sym: 'ζ', E: (z) => (z * z) / 2 - z, T: (z) => (z * z) / 2, V: (z) => -z, g: (z) => z - 1, P: (z, r) => 4 * z * z * z * r * r * Math.exp(-2 * z * r), opt: 1, Eopt: -0.5 },
            G: { lo: 0.03, hi: 1.2, sym: 'α', E: (a) => 1.5 * a - 2 * Math.sqrt((2 * a) / Math.PI), T: (a) => 1.5 * a, V: (a) => -2 * Math.sqrt((2 * a) / Math.PI), g: (a) => 1.5 - Math.sqrt(2 / (Math.PI * a)), P: (a, r) => 4 * Math.PI * r * r * Math.pow((2 * a) / Math.PI, 1.5) * Math.exp(-2 * a * r * r), opt: 8 / (9 * Math.PI), Eopt: -4 / (3 * Math.PI) },
          };
          const rs = api.num.linspace(0, 8, 241);
          const exact = rs.map((r) => 4 * r * r * Math.exp(-2 * r));
          api.seg({ label: 'trial', options: [{ value: 'S', label: 'Slater e<sup>−ζr</sup>' }, { value: 'G', label: 'Gaussian e<sup>−αr²</sup>' }], value: fam, onChange: (v) => { fam = v; target = null; trail = []; sl.el.querySelector('label').textContent = F[fam].sym; const f = F[fam]; sl.input.min = f.lo; sl.input.max = f.hi; sl.input.step = (f.hi - f.lo) / 400; syncing = true; sl.set(fam === 'S' ? 0.45 : 0.9); syncing = false; } });
          let syncing = false;
          const sl = api.slider({ label: 'ζ', min: 0.2, max: 2.5, step: 2.3 / 400, value: p, fmt: (v) => v.toFixed(3), onInput: (v) => { p = v; if (!syncing) { target = null; trail = []; } } });
          api.button('minimise ↓', () => { target = true; trail = []; }, { primary: true });
          let iterT = 0, iters = 0;
          api.raf((t, dt) => {
            const f = F[fam];
            if (target) {
              iterT += dt;
              if (iterT > (api.reduceMotion ? 0.02 : 0.11)) {
                iterT = 0; iters++;
                const g = f.g(p), step = clamp(-0.6 * g, -0.12 * (f.hi - f.lo), 0.12 * (f.hi - f.lo));
                trail.push(p); p = clamp(p + step, f.lo, f.hi); syncing = true; sl.set(p); syncing = false;
                if (Math.abs(g) < 1e-5) target = null;
              }
            }
            const { w, h } = c; bg(ctx, w, h);
            // left: radial probability
            const lw = w * 0.42;
            const a1 = D.draw.axes(ctx, { x: 60, y: 40, w: lw - 60, h: h - 100 }, { xmin: 0, xmax: 8, ymin: 0, ymax: 1.4, xticks: [0, 2, 4, 6, 8], yticks: [0, 0.5, 1], xlabel: 'r (bohr)', ylabel: 'P(r) = 4πr²|ψ|²' });
            D.draw.path(ctx, rs, exact, a1, { color: C.ok, width: 2.2, dash: [7, 5] });
            const tr = rs.map((r) => f.P(p, r));
            D.draw.path(ctx, rs, tr, a1, { width: 0, fill: rgba(C.pos, 0.18), base: 0 });
            glow(ctx, rs, tr, a1, C.pos, 2.8);
            txt(ctx, 'trial', a1.box.x + a1.box.w - 92, a1.box.y + 26, { size: 14, color: C.pos });
            txt(ctx, '- - exact 1s', a1.box.x + a1.box.w - 92, a1.box.y + 48, { size: 14, color: C.ok });
            // right: E(p)
            const rx = lw + 70, rw = w - rx - 24;
            const ps = api.num.linspace(f.lo, f.hi, 200), Es = ps.map(f.E);
            const a2 = D.draw.axes(ctx, { x: rx, y: 40, w: rw, h: h - 100 }, { xmin: f.lo, xmax: f.hi, ymin: -0.6, ymax: 0.7, yticks: [-0.5, -0.25, 0, 0.25, 0.5], xticks: 5, xlabel: f.sym, ylabel: 'E(' + f.sym + ') (Ha)' });
            ctx.save(); ctx.strokeStyle = C.ok; ctx.setLineDash([7, 5]); ctx.beginPath(); ctx.moveTo(rx, a2.sy(-0.5)); ctx.lineTo(rx + rw, a2.sy(-0.5)); ctx.stroke(); ctx.restore();
            txt(ctx, 'E₀ = −0.5 Ha (exact)', rx + rw - 4, a2.sy(-0.5) - 8, { size: 14, color: C.ok, align: 'right' });
            glow(ctx, ps, Es, a2, C.neg, 2.6);
            trail.forEach((q, i) => { ctx.fillStyle = rgba(C.pos, 0.25 + (0.5 * i) / Math.max(1, trail.length)); ctx.beginPath(); ctx.arc(a2.sx(q), a2.sy(f.E(q)), 3, 0, 7); ctx.fill(); });
            const E = f.E(p), X = a2.sx(p), Y = a2.sy(clamp(E, -0.6, 0.7));
            ctx.save(); ctx.strokeStyle = C.hot; ctx.lineWidth = 3; ctx.shadowColor = C.hot; ctx.shadowBlur = 10; ctx.beginPath(); ctx.moveTo(X, a2.sy(-0.5)); ctx.lineTo(X, Y); ctx.stroke(); ctx.restore();
            txt(ctx, 'E − E₀ = ' + (E + 0.5).toFixed(4), X + 12, (Y + a2.sy(-0.5)) / 2 + 5, { size: 14, color: C.hot });
            D.draw.dot(ctx, X, Y, 9, C.pos, 3);
            D.draw.dot(ctx, a2.sx(f.opt), a2.sy(f.Eopt), 3, C.fg, 0);
            txt(ctx, `min: ${f.sym} = ${f.opt.toFixed(4)}, E = ${fm(f.Eopt, 4)}`, a2.sx(f.opt), a2.sy(f.Eopt) + 26, { size: 13, color: C.fg2, align: fam === 'S' ? 'center' : 'left' });
            (api.__o || (api.__o = outer(api)))(`<span><span class="tag">${f.sym}</span> <b>${p.toFixed(4)}</b></span><span><span class="tag">⟨T⟩</span> <b>${f.T(p).toFixed(4)}</b></span><span><span class="tag">⟨V⟩</span> <b>${fm(f.V(p), 4)}</b></span><span><span class="tag">E</span> <b>${fm(E, 4)} Ha</b> ≥ E₀ = −0.5</span><span><span class="tag">−⟨V⟩/⟨T⟩</span> <b>${(-f.V(p) / f.T(p)).toFixed(3)}</b> (virial: 2 at the minimum)</span>`);
          });
        },
      },
    ],
  });
})();
