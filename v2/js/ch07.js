/* Chapter 7 — Orbital-Free Density Functional Theory */
(function () {
  'use strict';
  const D = window.DFT; if (!D) return;
  const C = D.col, rgba = D.rgba;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const easeIO = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
  const fm = (v, d = 3) => (v < 0 ? '−' : '') + Math.abs(v).toFixed(d);
  const PI = Math.PI;
  const CF = 0.3 * Math.pow(3 * PI * PI, 2 / 3);      // 2.8712
  const CX = 0.75 * Math.pow(3 / PI, 1 / 3);          // 0.7386

  function bg(ctx, w, h) {
    ctx.clearRect(0, 0, w, h);
    const g = ctx.createRadialGradient(w * 0.7, h * 0.2, 0, w * 0.7, h * 0.2, Math.max(w, h) * 0.85);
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
  function sub(host, css) { const d = document.createElement('div'); d.style.cssText = 'position:absolute;' + css; host.appendChild(d); return d; }
  function dotTexture(THREE) {
    const cv = document.createElement('canvas'); cv.width = cv.height = 64;
    const g = cv.getContext('2d'), gr = g.createRadialGradient(32, 32, 0, 32, 32, 32);
    gr.addColorStop(0, 'rgba(255,255,255,1)'); gr.addColorStop(0.3, 'rgba(255,255,255,0.7)'); gr.addColorStop(1, 'rgba(255,255,255,0)');
    g.fillStyle = gr; g.fillRect(0, 0, 64, 64);
    return new THREE.CanvasTexture(cv);
  }
  const trapz = (y, dx) => D.num.trapz(y, dx);

  /* ---------------------------------------------------------------------------
     Thomas–Fermi atom (3D, spherical) solved iteratively on a log radial grid:
       (5/3) C_F n^{2/3} − Z/r + v_H(r) = μ  ⇔  n = [(3/5)(μ − v_eff)/C_F]^{3/2}
     v_H from the shell theorem; μ by bisection so that ∫n dV = N.               */
  function TFAtom(Z, N) {
    const M = 1000, r0 = 1e-7, r1 = 300, dl = Math.log(r1 / r0) / (M - 1);
    const r = new Float64Array(M), w = new Float64Array(M);
    for (let i = 0; i < M; i++) { r[i] = r0 * Math.exp(i * dl); w[i] = 4 * PI * r[i] * r[i] * r[i] * dl * (i === 0 || i === M - 1 ? 0.5 : 1); }
    const veff = new Float64Array(M), n = new Float64Array(M), vH = new Float64Array(M), Q = new Float64Array(M), O = new Float64Array(M);
    const o = { Z, N, r, w, veff, n, vH, mu: 0, it: 0, res: 1, E: 0, T: 0, Ven: 0, J: 0, hist: [] };
    for (let i = 0; i < M; i++) veff[i] = -Z / r[i];
    const nfor = (mu) => { let s = 0; for (let i = 0; i < M; i++) { const d = mu - veff[i]; n[i] = d > 0 ? Math.pow((0.6 * d) / CF, 1.5) : 0; s += n[i] * w[i]; } return s; };
    o.solveMu = function () { let a = -Z * Z, b = 0; for (let k = 0; k < 60; k++) { const m = 0.5 * (a + b); if (nfor(m) > N) b = m; else a = m; } o.mu = 0.5 * (a + b); nfor(o.mu); };
    o.hartree = function () {
      let q = 0; for (let i = 0; i < M; i++) { q += n[i] * w[i]; Q[i] = q; }
      let s = 0; for (let i = M - 1; i >= 0; i--) { s += (n[i] * w[i]) / r[i]; O[i] = s; }
      for (let i = 0; i < M; i++) vH[i] = Q[i] / r[i] + O[i] - (n[i] * w[i]) / r[i];
    };
    o.energy = function () { let T = 0, V = 0, J = 0; for (let i = 0; i < M; i++) { T += CF * Math.pow(n[i], 5 / 3) * w[i]; V += (-Z / r[i]) * n[i] * w[i]; J += 0.5 * vH[i] * n[i] * w[i]; } o.T = T; o.Ven = V; o.J = J; o.E = T + V + J; };
    o.conv = false;
    o.step = function () {
      const Ep = o.E;
      o.solveMu(); o.hartree(); o.energy();
      let res = 0;
      for (let i = 0; i < M; i++) { const nv = -Z / r[i] + vH[i]; if (r[i] < 20) res = Math.max(res, Math.abs(nv - veff[i]) * r[i]); veff[i] = 0.7 * veff[i] + 0.3 * nv; }
      o.res = res; o.it++;
      const dE = Math.abs(o.E - Ep) / Math.max(1e-12, Math.abs(o.E));
      o.hist.push(o.it > 1 ? dE : 1); if (o.hist.length > 200) o.hist.shift();
      // neutral TF atoms have a marginal (μ → 0) tail that jitters at the 1e-7 level: converge on the energy
      const last = o.hist.slice(-5);
      o.conv = o.it > 6 && last.every((q) => q < 2e-6);
    };
    o.solveMu(); o.hartree(); o.energy();
    return o;
  }

  DFT.chapter({
    n: 7,
    title: 'Orbital-Free Density Functional Theory',
    outline: ['Thomas–Fermi model', 'Thomas–Fermi–Dirac model', 'Functionals & functional derivatives', 'Orbital-free DFT'],
    slides: [
      /* ------------------------------------------------------------ 1 */
      {
        title: 'Thomas–Fermi model (1927)',
        html: `
          <ul><li>HK (1964): E is a functional of n, but F[n] is unknown. Thomas & Fermi had already proposed an approximate one:</li></ul>
          <div class="eq" style="font-size:20px">\\[ \\begin{aligned} E_{\\rm TF}[n]=\\;&C_F\\!\\int\\! n^{5/3}\\dd\\vr-Z\\!\\int\\!\\frac{n(\\vr)}{r}\\dd\\vr\\\\ &+\\frac12\\!\\iint\\!\\frac{n(\\vr)n(\\vr')}{|\\vr-\\vr'|}\\dd\\vr\\,\\dd\\vr' \\end{aligned} \\]</div>
          <ul>
            <li><span class="pos">Kinetic energy</span> of a <em>uniform</em> electron gas, used locally; then electron–nucleus and <span class="neg">Hartree</span> energy.</li>
          </ul>
          <div class="eq" style="font-size:20px">\\[ k_F=(3\\pi^2n)^{1/3},\\quad \\frac{T}{V}=\\frac35\\,n\\,\\frac{k_F^2}{2}=C_F\\,n^{5/3} \\]
          \\[ C_F=\\tfrac{3}{10}(3\\pi^2)^{2/3}=2.871 \\]</div>
          <small>Picture: plane-wave states \\(\\vk=\\tfrac{2\\pi}{L}(i,j,k)\\) in a periodic box L = 20 bohr; each state inside the Fermi sphere holds 2 electrons.</small>`,
        viz(api) {
          const v = api.viz;
          const left = sub(v, 'left:0;top:0;bottom:0;width:58%;');
          const right = sub(v, 'right:0;top:0;bottom:0;width:42%;');
          const T = api.three(left, { z: 7.6, spin: 0.2, rx: 0.4 });
          const c = api.canvas(right), ctx = c.ctx;
          const L = 20, dk = (2 * PI) / L, KS = 1.1, R7 = 7;
          let nT = 0.08, kFd = Math.cbrt(3 * PI * PI * nT);
          const pts = [];
          for (let i = -R7; i <= R7; i++) for (let j = -R7; j <= R7; j++) for (let k = -R7; k <= R7; k++) pts.push([i * dk, j * dk, k * dk, Math.sqrt(i * i + j * j + k * k) * dk]);
          let geo = null, col = null, sph = null, wire = null;
          if (T) {
            const THREE = T.THREE, tex = dotTexture(THREE); api.cleanup(() => tex.dispose());
            const pos = new Float32Array(pts.length * 3); col = new Float32Array(pts.length * 3);
            pts.forEach((p, q) => { pos[3 * q] = p[0] * KS; pos[3 * q + 1] = p[1] * KS; pos[3 * q + 2] = p[2] * KS; });
            geo = new THREE.BufferGeometry(); geo.setAttribute('position', new THREE.BufferAttribute(pos, 3)); geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
            T.root.add(new THREE.Points(geo, new THREE.PointsMaterial({ size: 0.11, map: tex, vertexColors: true, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending })));
            sph = new THREE.Mesh(new THREE.SphereGeometry(1, 48, 32), new THREE.MeshBasicMaterial({ color: DFT.col.neg, transparent: true, opacity: 0.1, depthWrite: false }));
            wire = new THREE.Mesh(new THREE.SphereGeometry(1, 24, 16), new THREE.MeshBasicMaterial({ color: DFT.col.neg, wireframe: true, transparent: true, opacity: 0.16 }));
            T.root.add(sph); T.root.add(wire);
            const ax = new THREE.AxesHelper(2.6); ax.material.transparent = true; ax.material.opacity = 0.35; T.root.add(ax);
          }
          const hud = sub(left, 'left:14px;top:10px;pointer-events:none;font-family:var(--f-mono);font-size:14px;color:var(--fg-2)');
          hud.innerHTML = '<span style="color:var(--neg)">Fermi sphere |k| &lt; k<sub>F</sub></span> · <span style="color:var(--pos)">● occupied</span> · drag to rotate';
          api.slider({ label: 'n (bohr⁻³)', min: 0.003, max: 0.3, step: 0.001, value: nT, fmt: (x) => x.toFixed(3), onInput: (x) => (nT = x) });
          const OUT = outer(api);
          const ns = api.num.linspace(0, 0.3, 200), ts = ns.map((q) => CF * Math.pow(q, 5 / 3));
          api.raf((t, dt) => {
            const kF = Math.cbrt(3 * PI * PI * nT);
            kFd += (kF - kFd) * Math.min(1, dt * 5);
            let occ = 0;
            if (T) {
              pts.forEach((p, q) => {
                const inside = p[3] < kFd; if (p[3] < kF) occ++;
                const edge = clamp(1 - Math.abs(p[3] - kFd) / (0.6 * dk), 0, 1);
                if (DFT.theme !== 'dark') { const m = inside ? [0.75, 0.35, 0] : [0.76, 0.82, 0.82]; col[3 * q] = m[0]; col[3 * q + 1] = m[1]; col[3 * q + 2] = m[2]; }
                else if (inside) { col[3 * q] = 1; col[3 * q + 1] = 0.62 + 0.3 * edge; col[3 * q + 2] = 0.22 + 0.5 * edge; }
                else { col[3 * q] = 0.1; col[3 * q + 1] = 0.13; col[3 * q + 2] = 0.24; }
              });
              geo.attributes.color.needsUpdate = true;
              sph.scale.setScalar(kFd * KS); wire.scale.setScalar(kFd * KS);
              T.render(dt);
            } else pts.forEach((p) => { if (p[3] < kF) occ++; });
            const { w, h } = c; bg(ctx, w, h);
            const ax = D.draw.axes(ctx, { x: 64, y: 50, w: w - 90, h: h - 120 }, { xmin: 0, xmax: 0.3, ymin: 0, ymax: 0.42, xticks: [0, 0.1, 0.2, 0.3], yticks: [0, 0.1, 0.2, 0.3], xlabel: 'n (bohr⁻³)', ylabel: 'T/V = C_F n^5/3 (Ha/bohr³)' });
            D.draw.path(ctx, ns, ts, ax, { width: 0, fill: rgba(C.pos, 0.1), base: 0 });
            glow(ctx, ns, ts, ax, C.pos, 2.6);
            const tv = CF * Math.pow(nT, 5 / 3);
            ctx.save(); ctx.setLineDash([4, 4]); ctx.strokeStyle = rgba(C.fg, 0.4); ctx.beginPath(); ctx.moveTo(ax.sx(nT), ax.sy(0)); ctx.lineTo(ax.sx(nT), ax.sy(tv)); ctx.lineTo(ax.sx(0), ax.sy(tv)); ctx.stroke(); ctx.restore();
            D.draw.dot(ctx, ax.sx(nT), ax.sy(tv), 7, C.pos, 3.5);
            txt(ctx, 'k_F = ' + kF.toFixed(3) + ' bohr⁻¹', 70, h - 34, { size: 14, color: C.neg });
            txt(ctx, 'E_F = k_F²/2 = ' + (kF * kF / 2).toFixed(3) + ' Ha', 70, h - 14, { size: 14, color: C.fg2 });
            const rs = Math.cbrt(3 / (4 * PI * nT));
            OUT(`<span><span class="tag">n</span> <b>${nT.toFixed(3)}</b> (r<sub>s</sub> = ${rs.toFixed(2)})</span><span><span class="tag">C<sub>F</sub>n<sup>5/3</sup></span> <b>${tv.toFixed(4)}</b> = (3/5)nE<sub>F</sub> <b>${(0.6 * nT * kF * kF / 2).toFixed(4)}</b></span><span><span class="tag">electrons in sphere</span> 2×${occ} = <b>${2 * occ}</b> ≈ nL³ = <b>${(nT * L * L * L).toFixed(0)}</b></span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 2 */
      {
        title: 'Thomas–Fermi–Dirac model (1928)',
        html: `
          <ul><li>Dirac added the <span class="neg">exchange energy of the uniform electron gas</span> (Pauli principle):</li></ul>
          <div class="eq">\\[ E_{\\rm TFD}[n]=E_{\\rm TF}[n]-C_x\\!\\int n^{4/3}(\\vr)\\,\\dd\\vr \\]
          \\[ C_x=\\tfrac34\\big(\\tfrac{3}{\\pi}\\big)^{1/3}=0.7386 \\]</div>
          <ul><li>Per electron, with \\(n=3/(4\\pi r_s^3)\\):</li></ul>
          <div class="eq" style="font-size:20px">\\[ \\varepsilon=C_F n^{2/3}-C_x n^{1/3}=\\frac{1.105}{r_s^2}-\\frac{0.458}{r_s}\\ \\text{Ha} \\]</div>
          <ul><li>Kinetic energy pushes electrons apart, exchange binds: a minimum appears.</li></ul>
          <small>Correlation is still missing. Metal r<sub>s</sub> values (≈, valence electrons): Al 2.07, Na 3.93, Cs 5.62.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          let rs = 3, rsd = 3;
          api.slider({ label: 'r_s (bohr)', min: 0.8, max: 8, step: 0.01, value: rs, fmt: (v) => v.toFixed(2), onInput: (v) => (rs = v) });
          const a = CF * Math.pow(3 / (4 * PI), 2 / 3), b = CX * Math.pow(3 / (4 * PI), 1 / 3), rmin = (2 * a) / b;
          const R = api.num.linspace(0.8, 8, 300), ek = R.map((r) => a / (r * r)), ex = R.map((r) => -b / r), et = R.map((r, i) => ek[i] + ex[i]);
          const metals = [['Al', 2.07], ['Na', 3.93], ['Cs', 5.62]];
          const OUT = outer(api);
          api.raf((t, dt) => {
            rsd += (rs - rsd) * Math.min(1, dt * 6);
            const { w, h } = c; bg(ctx, w, h);
            // Wigner–Seitz spheres strip
            const sh = 150, ppb = 9;
            ctx.save(); ctx.beginPath(); ctx.rect(16, 14, w - 32, sh); ctx.clip();
            ctx.fillStyle = rgba(C.ink3 || DFT.col.ink3, 0.5); ctx.fillRect(16, 14, w - 32, sh);
            const Rp = rsd * ppb, step = 2 * Rp;
            for (let y = 14 + Rp, row = 0; y < 14 + sh + Rp; y += step * 0.866, row++)
              for (let x = 16 + (row % 2 ? Rp : 0); x < w + Rp; x += step) {
                ctx.strokeStyle = rgba(C.neg, 0.4); ctx.beginPath(); ctx.arc(x, y, Rp, 0, 7); ctx.stroke();
                D.draw.dot(ctx, x, y, 3, C.pos, 3);
              }
            ctx.restore();
            txt(ctx, 'one electron per sphere of radius r_s  (scale: ' + ppb + ' px / bohr)', 24, sh + 34, { size: 13, color: C.muted });
            const ax = D.draw.axes(ctx, { x: 70, y: sh + 70, w: w - 100, h: h - sh - 134 }, { xmin: 0.8, xmax: 8, ymin: -0.5, ymax: 0.5, xticks: [1, 2, 3, 4, 5, 6, 7, 8], yticks: [-0.4, -0.2, 0, 0.2, 0.4], xlabel: 'r_s (bohr)', ylabel: 'energy per electron (Ha)' });
            ctx.save(); ctx.beginPath(); ctx.rect(ax.box.x, ax.box.y, ax.box.w, ax.box.h); ctx.clip();
            ctx.strokeStyle = C.line2; ctx.beginPath(); ctx.moveTo(ax.sx(0.8), ax.sy(0)); ctx.lineTo(ax.sx(8), ax.sy(0)); ctx.stroke();
            glow(ctx, R, ek, ax, C.pos, 2.2); glow(ctx, R, ex, ax, C.neg, 2.2); glow(ctx, R, et, ax, C.fg, 3);
            metals.forEach((m) => { const X = ax.sx(m[1]); ctx.save(); ctx.strokeStyle = rgba(C.violet, 0.5); ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(X, ax.sy(0.5)); ctx.lineTo(X, ax.sy(-0.5)); ctx.stroke(); ctx.restore(); txt(ctx, m[0], X + 4, ax.sy(0.44), { size: 13, color: C.violet }); });
            const emin = a / (rmin * rmin) - b / rmin;
            D.draw.dot(ctx, ax.sx(rmin), ax.sy(emin), 4, C.ok, 3);
            txt(ctx, 'min r_s = ' + rmin.toFixed(2), ax.sx(rmin), ax.sy(emin) + 24, { size: 13, color: C.ok, align: 'center' });
            const k = a / (rsd * rsd), x = -b / rsd;
            [[k, C.pos], [x, C.neg], [k + x, C.fg]].forEach((p) => D.draw.dot(ctx, ax.sx(rsd), ax.sy(clamp(p[0], -0.5, 0.5)), 6, p[1], 3));
            ctx.restore();
            txt(ctx, 'kinetic  C_F n^2/3', ax.sx(2.25), ax.sy(0.27), { size: 13, color: C.pos });
            txt(ctx, 'exchange  −C_x n^1/3', ax.sx(5.4), ax.sy(-0.17), { size: 13, color: C.neg });
            txt(ctx, 'total', ax.sx(7.3), ax.sy(-0.02) - 8, { size: 13, color: C.fg });
            const n = 3 / (4 * PI * rs * rs * rs);
            OUT(`<span><span class="tag">n</span> <b>${n.toFixed(4)}</b> bohr⁻³</span><span><span class="tag">ε<sub>kin</sub></span> <b>${(a / (rs * rs)).toFixed(4)}</b></span><span><span class="tag">ε<sub>x</sub></span> <b>${fm(-b / rs, 4)}</b></span><span><span class="tag">ε</span> <b>${fm(a / (rs * rs) - b / rs, 4)} Ha</b></span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 3 */
      {
        title: 'Function vs functional',
        html: `
          <ul>
            <li>A <strong>function</strong> takes number(s) and returns a number:</li>
          </ul>
          <div class="eq">\\[ f(x)=x^2:\\quad 3\\;\\mapsto\\;9 \\]</div>
          <ul>
            <li>A <strong>functional</strong> takes a <em>whole function</em> and returns a number:</li>
          </ul>
          <div class="eq">\\[ N[n]=\\int n(x)\\,\\dd x,\\qquad F[n]=\\int n^{5/3}(x)\\,\\dd x \\]</div>
          <ul><li>Compare with the TF kinetic energy \\(T_{\\rm TF}[n]=C_F\\int n^{5/3}\\dd\\vr\\).</li></ul>
          <div class="callout">Draw any n(x) on the panel — the numbers follow the whole curve.</div>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const NX = 401, xs = api.num.linspace(0, 10, NX), dx = xs[1] - xs[0];
          const n = new Float64Array(NX);
          const presets = {
            gauss: (x) => 0.9 * Math.exp(-((x - 5) ** 2) / 2),
            two: (x) => 1.1 * Math.exp(-((x - 3) ** 2) / 0.5) + 0.6 * Math.exp(-((x - 7) ** 2) / 1.2),
            flat: (x) => (x > 2 && x < 8 ? 0.5 : 0),
            zero: () => 0,
          };
          const setP = (k) => { for (let i = 0; i < NX; i++) n[i] = presets[k](xs[i]); sweep0 = -1; };
          let sweep0 = -1, drawing = false, last = -1, geo = null;
          setP('two');
          api.button('Gaussian', () => setP('gauss'));
          api.button('two bumps', () => setP('two'));
          api.button('step', () => setP('flat'));
          api.button('clear', () => setP('zero'));
          c.cv.style.cursor = 'crosshair'; c.cv.style.touchAction = 'none';
          const paint = (e) => {
            if (!geo) return; const p = c.pointer(e), ax = geo;
            const xv = ax.ix(p.x), yv = clamp(ax.iy(p.y), 0, 1.6), i = Math.round((xv / 10) * (NX - 1));
            if (i < 0 || i >= NX) { last = -1; return; }
            if (last >= 0 && last !== i) { const a = Math.min(last, i), b = Math.max(last, i), ya = n[last]; for (let k = a; k <= b; k++) n[k] = ya + ((yv - ya) * (k - last)) / (i - last); }
            for (let k = Math.max(0, i - 2); k <= Math.min(NX - 1, i + 2); k++) n[k] = yv;
            last = i;
          };
          c.cv.addEventListener('pointerdown', (e) => { drawing = true; last = -1; c.cv.setPointerCapture(e.pointerId); paint(e); });
          c.cv.addEventListener('pointermove', (e) => { if (drawing) paint(e); });
          const stop = () => { drawing = false; last = -1; sweep0 = -1; };
          c.cv.addEventListener('pointerup', stop); c.cv.addEventListener('pointercancel', stop);
          const OUT = outer(api);
          api.raf((t) => {
            if (sweep0 < 0) sweep0 = t;
            const u = drawing || api.reduceMotion ? 1 : clamp((t - sweep0) / 2.2, 0, 1), xc = 10 * easeIO(u);
            const { w, h } = c; bg(ctx, w, h);
            const pw = w * 0.66;
            const ax = D.draw.axes(ctx, { x: 58, y: 42, w: pw - 70, h: h - 104 }, { xmin: 0, xmax: 10, ymin: 0, ymax: 1.6, xticks: [0, 2, 4, 6, 8, 10], yticks: [0, 0.5, 1, 1.5], xlabel: 'x', ylabel: 'n(x)  — draw here' });
            geo = ax;
            const n53 = Array.from(n, (q) => Math.pow(Math.max(q, 0), 5 / 3));
            const k = Math.round((xc / 10) * (NX - 1));
            D.draw.path(ctx, xs.subarray(0, k + 1), n.subarray(0, k + 1), ax, { width: 0, fill: rgba(C.pos, 0.16), base: 0 });
            D.draw.path(ctx, xs.subarray(0, k + 1), n53.slice(0, k + 1), ax, { width: 0, fill: rgba(C.violet, 0.22), base: 0 });
            glow(ctx, xs, n, ax, C.pos, 3);
            D.draw.path(ctx, xs, n53, ax, { color: C.violet, width: 2, dash: [6, 4] });
            if (u < 1) { ctx.strokeStyle = rgba(C.fg, 0.5); ctx.beginPath(); ctx.moveTo(ax.sx(xc), ax.sy(0)); ctx.lineTo(ax.sx(xc), ax.sy(1.6)); ctx.stroke(); }
            txt(ctx, 'n(x)', pw - 14, 52, { size: 14, color: C.pos, align: 'right' });
            txt(ctx, '- - n^5/3', pw - 14, 72, { size: 14, color: C.violet, align: 'right' });
            // functional values (partial while sweeping)
            const Nfull = trapz(n, dx), Ffull = trapz(n53, dx);
            const Np = k > 0 ? trapz(n.subarray(0, k + 1), dx) : 0, Fp = k > 0 ? trapz(Float64Array.from(n53.slice(0, k + 1)), dx) : 0;
            const rx = pw + 10, rw = w - rx - 20;
            const card = (y, label, val, color, sub) => {
              ctx.save(); ctx.fillStyle = rgba(color, 0.07); ctx.strokeStyle = rgba(color, 0.6); ctx.shadowColor = color; ctx.shadowBlur = 12;
              ctx.beginPath(); ctx.roundRect ? ctx.roundRect(rx, y, rw, 130, 12) : ctx.rect(rx, y, rw, 130); ctx.fill(); ctx.stroke(); ctx.restore();
              txt(ctx, label, rx + 16, y + 30, { size: 16, color });
              txt(ctx, val.toFixed(3), rx + rw - 16, y + 86, { size: 38, color: C.fg, align: 'right', font: 'display', weight: 600 });
              txt(ctx, sub, rx + 16, y + 116, { size: 13, color: C.muted });
            };
            card(36, 'N[n] = ∫ n dx', Np, C.pos, 'number of electrons');
            card(186, 'F[n] = ∫ n^5/3 dx', Fp, C.violet, 'C_F·F = ' + (CF * Fp).toFixed(3) + ' (TF-like)');
            txt(ctx, 'function → number', rx + rw / 2, 360, { size: 14, color: C.fg2, align: 'center' });
            D.draw.arrow(ctx, rx + rw / 2, 332, rx + rw / 2, 342, { color: C.fg2 });
            OUT(`<span><span class="tag">N[n]</span> <b>${Nfull.toFixed(3)}</b></span><span><span class="tag">F[n]</span> <b>${Ffull.toFixed(3)}</b></span><span class="tag">one number each, for the whole curve</span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 4 */
      {
        title: 'Functional derivative',
        html: `
          <div class="eq" style="font-size:20px">\\[ \\dd f=\\sum_i\\frac{\\partial f}{\\partial x_i}\\dd x_i\\quad\\longleftrightarrow\\quad \\delta F=\\int\\frac{\\delta F}{\\delta n(x)}\\,\\delta n(x)\\,\\dd x \\]</div>
          <div class="eq" style="font-size:20px">\\[ \\frac{\\delta F}{\\delta n(x_0)}=\\lim_{\\varepsilon\\to0}\\frac{F[n+\\varepsilon\\,\\delta_{x_0}]-F[n]}{\\varepsilon} \\]</div>
          <ul>
            <li>Perturb n by a small bump at \\(x_0\\) (width w, area 1 → δ-function as w → 0).</li>
          </ul>
          <div class="eq" style="font-size:20px">\\[ F[n]=\\int n^{5/3}\\dd x\\;\\Rightarrow\\;\\frac{\\delta F}{\\delta n(x)}=\\frac53\\,n^{2/3}(x) \\]</div>
          <small>The panel evaluates the finite-difference quotient numerically and compares with the analytic result.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const NX = 1001, xs = api.num.linspace(0, 10, NX), dx = xs[1] - xs[0];
          const n = xs.map((x) => 0.6 * Math.exp(-((x - 3.5) ** 2) / 1.5) + 0.9 * Math.exp(-((x - 6.8) ** 2) / 0.8) + 0.05);
          const F = (arr) => { let s = 0; for (let i = 0; i < NX; i++) s += Math.pow(arr[i], 5 / 3); return (s - 0.5 * (Math.pow(arr[0], 5 / 3) + Math.pow(arr[NX - 1], 5 / 3))) * dx; };
          const F0 = F(n), dF = n.map((q) => (5 / 3) * Math.pow(q, 2 / 3));
          let x0 = 3.5, le = -0.3, w = 0.6, anim = null, drag = false;
          const pert = new Float64Array(NX), g = new Float64Array(NX);
          const conv = []; let convKey = '';
          function quotient(eps) { for (let i = 0; i < NX; i++) pert[i] = n[i] + eps * g[i]; return (F(pert) - F0) / eps; }
          function setG() { const a = 1 / (w * Math.sqrt(2 * PI)); for (let i = 0; i < NX; i++) g[i] = a * Math.exp(-((xs[i] - x0) ** 2) / (2 * w * w)); }
          const eS = api.slider({ label: 'log₁₀ ε', min: -6, max: 0.5, step: 0.01, value: le, fmt: (v) => v.toFixed(2), onInput: (v) => { le = v; if (!anim) anim = null; } });
          const wS = api.slider({ label: 'w', min: 0.03, max: 1.5, step: 0.01, value: w, fmt: (v) => v.toFixed(2), onInput: (v) => (w = v) });
          const xS = api.slider({ label: 'x₀', min: 0.5, max: 9.5, step: 0.01, value: x0, fmt: (v) => v.toFixed(2), onInput: (v) => (x0 = v) });
          api.button('ε, w → 0', () => (anim = { t0: -1, le0: le, w0: w }), { primary: true });
          api.button('reset', () => { anim = null; eS.set(-0.3); wS.set(0.6); });
          let geo = null;
          c.cv.style.cursor = 'ew-resize'; c.cv.style.touchAction = 'none';
          c.cv.addEventListener('pointerdown', (e) => { drag = true; c.cv.setPointerCapture(e.pointerId); if (geo) xS.set(clamp(geo.ix(c.pointer(e).x), 0.5, 9.5)); });
          c.cv.addEventListener('pointermove', (e) => { if (drag && geo) xS.set(clamp(geo.ix(c.pointer(e).x), 0.5, 9.5)); });
          c.cv.addEventListener('pointerup', () => (drag = false));
          const OUT = outer(api);
          api.raf((t) => {
            if (anim) {
              if (anim.t0 < 0) anim.t0 = t;
              const u = api.reduceMotion ? 1 : clamp((t - anim.t0) / 3, 0, 1), e = easeIO(u);
              eS.set(anim.le0 + (-6 - anim.le0) * e); wS.set(anim.w0 + (0.03 - anim.w0) * e);
              if (u >= 1) anim = null;
            }
            setG();
            const key = x0.toFixed(3) + '|' + w.toFixed(3);
            if (key !== convKey) { convKey = key; conv.length = 0; for (let k = 0; k <= 26; k++) { const l = -6 + k * 0.25; conv.push([l, quotient(Math.pow(10, l))]); } }
            const eps = Math.pow(10, le), q = quotient(eps); // last call: pert = n + ε g for the picture
            let sm = 0; for (let i = 0; i < NX; i++) sm += dF[i] * g[i]; sm *= dx;
            const ex = (5 / 3) * Math.pow(0.6 * Math.exp(-((x0 - 3.5) ** 2) / 1.5) + 0.9 * Math.exp(-((x0 - 6.8) ** 2) / 0.8) + 0.05, 2 / 3);
            const { w: W, h } = c; bg(ctx, W, h);
            const L = 64, PW = W - L - 30, h1 = (h - 120) * 0.47;
            const a1 = D.draw.axes(ctx, { x: L, y: 42, w: PW, h: h1 }, { xmin: 0, xmax: 10, ymin: 0, ymax: 1.5, xticks: [0, 2, 4, 6, 8, 10], yticks: [0, 0.5, 1, 1.5], ylabel: 'n(x)  and  n + ε δ' });
            geo = a1;
            ctx.save(); ctx.beginPath(); ctx.rect(L, 38, PW, h1 + 4); ctx.clip();
            const top = Array.from(pert);
            D.draw.path(ctx, xs, top, a1, { width: 0, fill: rgba(C.violet, 0.3), base: 0 });
            D.draw.path(ctx, xs, top, a1, { color: C.violet, width: 2 });
            D.draw.path(ctx, xs, n, a1, { width: 0, fill: rgba(C.pos, 0.14), base: 0 });
            glow(ctx, xs, n, a1, C.pos, 2.8);
            ctx.restore();
            txt(ctx, 'bump area ε = ' + eps.toExponential(1), Math.min(a1.sx(x0) + 10, W - 190), 60, { size: 13, color: C.violet });
            ctx.save(); ctx.setLineDash([3, 4]); ctx.strokeStyle = rgba(C.fg, 0.45); ctx.beginPath(); ctx.moveTo(a1.sx(x0), 42); ctx.lineTo(a1.sx(x0), h - 64); ctx.stroke(); ctx.restore();
            // derivative curve
            const y2 = 42 + h1 + 50, h2 = h - y2 - 62;
            const a2 = D.draw.axes(ctx, { x: L, y: y2, w: PW * 0.62, h: h2 }, { xmin: 0, xmax: 10, ymin: 0, ymax: 2, xticks: [0, 2, 4, 6, 8, 10], yticks: [0, 1, 2], xlabel: 'x', ylabel: 'δF/δn = (5/3) n^2/3' });
            glow(ctx, xs, dF, a2, C.neg, 2.4);
            ctx.save(); ctx.strokeStyle = C.ok; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(a2.sx(x0), a2.sy(ex), 9, 0, 7); ctx.stroke(); ctx.restore();
            D.draw.dot(ctx, a2.sx(x0), a2.sy(clamp(q, 0, 2)), 5.5, C.pos, 3.5);
            // convergence inset: quotient vs log ε
            const cx = L + PW * 0.62 + 70, cw = PW * 0.38 - 70;
            let lo = Infinity, hi = -Infinity; conv.forEach((p) => { lo = Math.min(lo, p[1]); hi = Math.max(hi, p[1]); }); lo = Math.min(lo, ex); hi = Math.max(hi, ex);
            const pad = Math.max(0.02, (hi - lo) * 0.15);
            const a3 = D.draw.axes(ctx, { x: cx, y: y2, w: cw, h: h2 }, { xmin: -6, xmax: 0.5, ymin: lo - pad, ymax: hi + pad, xticks: [-6, -4, -2, 0], yticks: 3, xlabel: 'log₁₀ ε', ylabel: 'quotient' });
            ctx.save(); ctx.setLineDash([5, 4]); ctx.strokeStyle = C.ok; ctx.beginPath(); ctx.moveTo(cx, a3.sy(ex)); ctx.lineTo(cx + cw, a3.sy(ex)); ctx.stroke(); ctx.restore();
            D.draw.path(ctx, conv.map((p) => p[0]), conv.map((p) => p[1]), a3, { color: C.pos, width: 2.2 });
            D.draw.dot(ctx, a3.sx(le), a3.sy(q), 5, C.pos, 3);
            OUT(`<span><span class="tag">quotient</span> <b style="color:var(--pos)">${q.toFixed(5)}</b></span><span><span class="tag">ε→0 with this w: ∫(5/3)n<sup>2/3</sup>δ<sub>w</sub></span> <b>${sm.toFixed(5)}</b></span><span><span class="tag">(5/3)n(x₀)<sup>2/3</sup></span> <b style="color:var(--ok)">${ex.toFixed(5)}</b></span><span><span class="tag">error</span> <b style="color:var(--hot)">${Math.abs(q - ex).toExponential(1)}</b></span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 5 */
      {
        title: 'Orbital-free DFT: the Euler equation',
        html: `
          <div class="eq" style="font-size:20px">\\[ \\mathcal L[n]=E[n]-\\mu\\Big(\\int n(\\vr)\\,\\dd\\vr-N\\Big),\\qquad \\frac{\\delta\\mathcal L}{\\delta n(\\vr)}=0 \\]
          \\[ \\Rightarrow\\;\\frac{\\delta E}{\\delta n(\\vr)}=\\mu \\]</div>
          <ul><li>Thomas–Fermi atom (nucleus Z, N electrons):</li></ul>
          <div class="eq" style="font-size:20px">\\[ \\tfrac53C_Fn^{2/3}(\\vr)-\\frac{Z}{r}+\\int\\!\\frac{n(\\vr')}{|\\vr-\\vr'|}\\dd\\vr'=\\mu \\]</div>
          <ul>
            <li>Water-level picture: n fills \\(v_{\\rm eff}=-Z/r+v_H\\) up to μ, depth \\(\\tfrac53C_Fn^{2/3}=k_F^2/2\\).</li>
            <li>Solved iteratively: n → v_H → v_eff → n … (self-consistency).</li>
          </ul>
          <small>Real 3D spherical TF atom on a radial grid; μ fixed each step by \\(\\int n\\,\\dd\\vr=N\\). Neutral-atom check: \\(E_{\\rm TF}=-0.7687\\,Z^{7/3}\\) Ha.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          let Z = 10, N = 10, A = TFAtom(Z, N), fr = 0;
          const restart = () => { A = TFAtom(Z, Math.min(N, Z)); };
          api.slider({ label: 'Z', min: 2, max: 36, step: 1, value: Z, fmt: (v) => v.toFixed(0), onInput: (v) => { Z = v; restart(); } });
          api.slider({ label: 'N', min: 1, max: 36, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => { N = v; restart(); } });
          api.button('restart iterations', restart, { primary: true });
          const OUT = outer(api);
          api.raf(() => {
            fr++;
            if (!A.conv && A.it < 400 && (api.reduceMotion || fr % 4 === 0)) A.step();
            const { w, h } = c; bg(ctx, w, h);
            const L = 70, W = w - L - 30, h1 = (h - 110) * 0.5;
            const r = A.r, M = r.length, lx = [], vv = [], vext = [], dn = [];
            for (let i = 0; i < M; i += 2) { if (r[i] < 0.01 || r[i] > 15) continue; lx.push(Math.log10(r[i])); vv.push(A.veff[i]); vext.push(-Z / r[i]); dn.push(4 * PI * r[i] * r[i] * r[i] * A.n[i]); }
            const ymin = -3 * Z, ymax = 0.5 * Z;
            const fx = (v) => { const p = Math.pow(10, v); return p >= 1 ? p.toFixed(0) : String(+p.toPrecision(1)); };
            const a1 = D.draw.axes(ctx, { x: L, y: 42, w: W, h: h1 }, { xmin: -2, xmax: Math.log10(15), ymin, ymax, xticks: [-2, -1, 0, 1], yticks: 4, fmtX: fx, ylabel: 'potential (Ha)' });
            ctx.save(); ctx.beginPath(); ctx.rect(L, 42, W, h1); ctx.clip();
            // water between v_eff and μ
            ctx.beginPath(); let started = false;
            for (let k = 0; k < lx.length; k++) { const yv = Math.min(vv[k], A.mu); const X = a1.sx(lx[k]), Y = a1.sy(yv); started ? ctx.lineTo(X, Y) : (ctx.moveTo(X, Y), (started = true)); }
            ctx.lineTo(a1.sx(lx[lx.length - 1]), a1.sy(A.mu)); ctx.lineTo(a1.sx(lx[0]), a1.sy(A.mu)); ctx.closePath();
            const gr = ctx.createLinearGradient(0, a1.sy(A.mu), 0, a1.sy(ymin)); gr.addColorStop(0, rgba(C.neg, 0.42)); gr.addColorStop(1, rgba(C.neg, 0.08));
            ctx.fillStyle = gr; ctx.fill();
            D.draw.path(ctx, lx, vext, a1, { color: rgba(C.fg2, 0.5), width: 1.5, dash: [3, 4] });
            glow(ctx, lx, vv, a1, C.violet, 2.6);
            ctx.save(); ctx.strokeStyle = C.ok; ctx.lineWidth = 2; ctx.setLineDash([8, 5]); ctx.beginPath(); ctx.moveTo(L, a1.sy(A.mu)); ctx.lineTo(L + W, a1.sy(A.mu)); ctx.stroke(); ctx.restore();
            ctx.restore();
            txt(ctx, 'μ = ' + fm(A.mu, 3), L + W - 6, a1.sy(A.mu) - 8, { size: 14, color: C.ok, align: 'right' });
            txt(ctx, '━ v_eff = −Z/r + v_H', L + W - 6, 42 + h1 - 50, { size: 14, color: C.violet, align: 'right' });
            txt(ctx, '- - −Z/r (bare nucleus)', L + W - 6, 42 + h1 - 30, { size: 13, color: C.fg2, align: 'right' });
            txt(ctx, 'teal: electrons fill up to μ', L + W - 6, 42 + h1 - 10, { size: 13, color: C.neg, align: 'right' });
            // local Fermi depth marker
            const ir = lx.findIndex((q) => q > -0.3);
            if (ir > 0 && vv[ir] < A.mu) {
              const X = a1.sx(lx[ir]); D.draw.arrow(ctx, X, a1.sy(Math.max(vv[ir], ymin)), X, a1.sy(A.mu), { color: C.neg, width: 1.8, head: 7 });
              txt(ctx, 'k_F²/2 = (5/3)C_F n^2/3', X + 8, a1.sy((Math.max(vv[ir], ymin) + A.mu) / 2), { size: 13, color: C.neg });
            }
            // radial density
            const y2 = 42 + h1 + 56, h2 = h - y2 - 56;
            let mx = 0; dn.forEach((q) => (mx = Math.max(mx, q)));
            const a2 = D.draw.axes(ctx, { x: L, y: y2, w: W, h: h2 }, { xmin: -2, xmax: Math.log10(15), ymin: 0, ymax: Math.max(0.5, mx * 1.15), xticks: [-2, -1, 0, 1], yticks: 3, fmtX: fx, xlabel: 'r (bohr, log scale)', ylabel: 'dN/d ln r = 4πr³n(r)' });
            D.draw.path(ctx, lx, dn, a2, { width: 0, fill: rgba(C.pos, 0.2), base: 0 });
            glow(ctx, lx, dn, a2, C.pos, 2.8);
            // residual sparkline
            const sx = L + W - 170, sy = y2 + 8;
            txt(ctx, '|ΔE/E| per iteration (log)', sx, sy + 6, { size: 13, color: C.muted });
            ctx.strokeStyle = A.conv ? C.ok : C.hot; ctx.lineWidth = 1.6; ctx.beginPath();
            A.hist.forEach((v, k) => { const X = sx + (k / 200) * 170, Y = sy + 14 + clamp(-Math.log10(Math.max(v, 1e-12)) / 12, 0, 1) * 50; k ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); }); ctx.stroke(); ctx.lineWidth = 1;
            let Nn = 0; for (let i = 0; i < M; i++) Nn += A.n[i] * A.w[i];
            const ref = -0.7687 * Math.pow(Z, 7 / 3);
            OUT(`<span><span class="tag">iteration</span> <b>${A.it}</b></span><span><span class="tag">∫n dr</span> <b>${Nn.toFixed(3)}</b></span><span><span class="tag">μ</span> <b>${fm(A.mu, 4)}</b></span><span><span class="tag">E<sub>TF</sub></span> <b style="color:${A.conv ? 'var(--ok)' : 'var(--fg)'}">${fm(A.E, 2)} Ha</b></span><span class="tag">${A.conv ? 'self-consistent ✓' : 'iterating…'}</span>${N >= Z ? `<span><span class="tag">−0.7687 Z<sup>7/3</sup></span> <b>${fm(ref, 2)}</b></span>` : ''}${N > Z ? '<span class="tag" style="color:var(--hot)">TF binds no negative ions: N set to Z</span>' : ''}`);
          });
        },
      },
      /* ------------------------------------------------------------ 6 */
      {
        title: 'Limits of orbital-free DFT',
        html: `
          <ul>
            <li>Accuracy too low for most applications: the local kinetic functional is crude and correlation is neglected.</li>
            <li>TF densities have <span class="hot">no shell structure</span>, and TF theory binds no molecules (Teller).</li>
            <li>von Weizsäcker (1935): gradient correction to the kinetic energy</li>
          </ul>
          <div class="eq">\\[ T_W[n]=\\frac18\\int\\frac{|\\nabla n(\\vr)|^2}{n(\\vr)}\\,\\dd\\vr \\]
          \\[ T[n]\\approx T_{\\rm TF}[n]+\\lambda\\,T_W[n] \\]</div>
          <div class="callout neg">Orbitals bring the shells back → Kohn–Sham DFT (next chapter).</div>
          <small>Shell curve: illustration from hydrogenic orbitals with Slater-rule effective charges (not a self-consistent calculation). TF curve: the converged TF atom.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const el = {
            Ne: { Z: 10, sh: [[1, 0, 2, 9.7], [2, 0, 2, 5.85], [2, 1, 6, 5.85]] },
            Ar: { Z: 18, sh: [[1, 0, 2, 17.7], [2, 0, 2, 13.85], [2, 1, 6, 13.85], [3, 0, 2, 6.75], [3, 1, 6, 6.75]] },
          };
          const Rnl = (n, l, Zf, r) => {
            const z = Zf, p = z * r, z32 = Math.pow(z, 1.5);
            if (n === 1) return 2 * z32 * Math.exp(-p);
            if (n === 2 && l === 0) return (z32 / (2 * Math.SQRT2)) * (2 - p) * Math.exp(-p / 2);
            if (n === 2 && l === 1) return (z32 / (2 * Math.sqrt(6))) * p * Math.exp(-p / 2);
            if (n === 3 && l === 0) return ((2 * z32) / (81 * Math.sqrt(3))) * (27 - 18 * p + 2 * p * p) * Math.exp(-p / 3);
            return ((4 * z32) / (81 * Math.sqrt(6))) * (6 * p - p * p) * Math.exp(-p / 3);
          };
          const rs = api.num.linspace(0.002, 3.5, 500), dr = rs[1] - rs[0];
          let key = 'Ar', showSh = false, data = null;
          const cache = {};
          function build() {
            if (!cache[key]) {
              const E = el[key], A = TFAtom(E.Z, E.Z); for (let k = 0; k < 120 && !A.conv; k++) A.step();
              const tf = rs.map((r) => { // interpolate on log grid
                const lr = Math.log(r / A.r[0]) / Math.log(A.r[1] / A.r[0]), i = Math.floor(lr), f = lr - i;
                const a = 4 * PI * r * r * A.n[i], b = 4 * PI * r * r * A.n[i + 1]; return a + (b - a) * f;
              });
              const parts = E.sh.map((s) => rs.map((r) => s[2] * Math.pow(Rnl(s[0], s[1], s[3], r), 2) * r * r));
              const tot = rs.map((_, i) => parts.reduce((acc, p) => acc + p[i], 0));
              cache[key] = { tf, parts, tot, Z: E.Z, sh: E.sh };
            }
            data = cache[key];
          }
          build();
          api.seg({ label: 'atom', options: ['Ne', 'Ar'], value: key, onChange: (v) => { key = v; build(); sweep0 = -1; } });
          api.seg({ label: 'shells', options: [{ value: false, label: 'total' }, { value: true, label: 'by shell' }], value: false, onChange: (v) => (showSh = v) });
          let sweep0 = -1;
          const cum = (arr, k) => { let s = 0; for (let i = 1; i <= k; i++) s += 0.5 * (arr[i] + arr[i - 1]) * dr; return s; };
          const OUT = outer(api);
          const shellCol = { 1: C.pos, 2: C.neg, 3: C.violet };
          api.raf((t) => {
            if (sweep0 < 0) sweep0 = t;
            const u = api.reduceMotion ? 1 : ((t - sweep0) % 7) / 6, rc = 3.5 * easeIO(clamp(u, 0, 1));
            const { w, h } = c; bg(ctx, w, h);
            let mx = 0; for (let i = 0; i < rs.length; i++) mx = Math.max(mx, data.tot[i], data.tf[i]);
            const ax = D.draw.axes(ctx, { x: 70, y: 40, w: w - 100, h: h - 110 }, { xmin: 0, xmax: 3.5, ymin: 0, ymax: mx * 1.12, xticks: 7, yticks: 4, xlabel: 'r (bohr)', ylabel: '4πr² n(r)  (electrons / bohr)' });
            const k = clamp(Math.round(rc / dr), 1, rs.length - 1);
            if (showSh) {
              const byN = {}; data.sh.forEach((s, i) => { byN[s[0]] = byN[s[0]] || new Float64Array(rs.length); for (let j = 0; j < rs.length; j++) byN[s[0]][j] += data.parts[i][j]; });
              Object.keys(byN).forEach((nn) => { D.draw.path(ctx, rs, byN[nn], ax, { width: 0, fill: rgba(shellCol[nn], 0.18), base: 0 }); D.draw.path(ctx, rs, byN[nn], ax, { color: shellCol[nn], width: 2 }); });
            } else {
              D.draw.path(ctx, rs, data.tot, ax, { width: 0, fill: rgba(C.neg, 0.14), base: 0 });
              glow(ctx, rs, data.tot, ax, C.neg, 2.6);
            }
            glow(ctx, rs, data.tf, ax, C.pos, 3);
            ctx.strokeStyle = rgba(C.fg, 0.45); ctx.beginPath(); ctx.moveTo(ax.sx(rs[k]), ax.sy(0)); ctx.lineTo(ax.sx(rs[k]), ax.sy(mx * 1.1)); ctx.stroke();
            const Ntf = cum(data.tf, k), Nsh = cum(data.tot, k);
            const tx = ax.sx(rs[k]) + (k > rs.length * 0.6 ? -12 : 12), al = k > rs.length * 0.6 ? 'right' : 'left';
            txt(ctx, 'N(<r): TF ' + Ntf.toFixed(2), tx, ax.sy(mx * 1.02), { size: 14, color: C.pos, align: al });
            txt(ctx, 'N(<r): shells ' + Nsh.toFixed(2), tx, ax.sy(mx * 1.02) + 20, { size: 14, color: C.neg, align: al });
            txt(ctx, 'Thomas–Fermi (smooth)', w - 36, 64, { size: 14, color: C.pos, align: 'right' });
            txt(ctx, 'shell structure (illustration)', w - 36, 84, { size: 14, color: C.neg, align: 'right' });
            OUT(`<span><span class="tag">Z</span> <b>${data.Z}</b></span><span><span class="tag">∫ TF</span> <b>${cum(data.tf, rs.length - 1).toFixed(2)}</b> (tail beyond 3.5 bohr not shown)</span><span><span class="tag">∫ shells</span> <b>${cum(data.tot, rs.length - 1).toFixed(2)}</b></span><span class="tag">shells hold 2 · 8 · 8 electrons; TF has no shells</span>`);
          });
        },
      },
    ],
  });
})();
