/* Chapter 6 — Hohenberg–Kohn Theorems */
(function () {
  'use strict';
  const D = window.DFT; if (!D) return;
  const C = D.col, rgba = D.rgba;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const easeIO = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
  const fm = (v, d = 3) => (v < 0 ? '−' : '') + Math.abs(v).toFixed(d);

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
  function dotTexture(THREE) {
    const cv = document.createElement('canvas'); cv.width = cv.height = 64;
    const g = cv.getContext('2d'), gr = g.createRadialGradient(32, 32, 0, 32, 32, 32);
    gr.addColorStop(0, 'rgba(255,255,255,1)'); gr.addColorStop(0.25, 'rgba(255,255,255,0.75)'); gr.addColorStop(1, 'rgba(255,255,255,0)');
    g.fillStyle = gr; g.fillRect(0, 0, 64, 64);
    return new THREE.CanvasTexture(cv);
  }
  function overlay(host, css) { const d = document.createElement('div'); d.style.cssText = 'position:absolute;pointer-events:none;' + css; host.appendChild(d); return d; }
  /** soft-Coulomb nuclei on a line */
  const vNuc = (nuc, Cst) => (x) => { let v = Cst || 0; nuc.forEach((n) => (v -= n.Z / Math.sqrt((x - n.X) * (x - n.X) + 1))); return v; };
  /** density of N non-interacting electrons, doubly occupied orbitals */
  function densityOf(x, V, N) {
    const k = Math.ceil(N / 2), r = D.num.schrodinger1D(x, V, k), n = new Float64Array(x.length);
    let E = 0;
    for (let i = 0; i < k; i++) { const occ = Math.min(2, N - 2 * i); E += occ * r.E[i]; for (let j = 0; j < x.length; j++) n[j] += occ * r.psi[i][j] * r.psi[i][j]; }
    return { n, E, eps: r.E };
  }

  DFT.chapter({
    n: 6,
    title: 'Hohenberg–Kohn Theorems',
    outline: ['Electron density', '1st Hohenberg–Kohn theorem', '2nd Hohenberg–Kohn theorem', 'Universal functional'],
    slides: [
      /* ------------------------------------------------------------ 1 */
      {
        title: 'Why the electron density?',
        html: `
          <ul>
            <li>Ψ(x₁,…,x_N) of N interacting electrons depends on <span class="hot">4N variables</span>.</li>
            <li>The density depends on only <span class="ok">3 variables</span>, whatever N is:</li>
          </ul>
          <div class="eq">\\[ \\Psi(\\vx_1,\\dots,\\vx_N)\\;\\longrightarrow\\; n(\\vr)=n(x,y,z) \\]</div>
          <ul>
            <li>n(r) is <em>observable</em>, e.g. by X-ray diffraction.</li>
            <li>But the Schrödinger equation is written for Ψ, not n. Can the energy be expressed through n?</li>
          </ul>
          <div class="eq">\\[ E=\\bra{\\Psi}\\hat T+\\hat V_{ee}\\ket{\\Psi}+\\int v_{\\rm ext}(\\vr)\\,n(\\vr)\\,\\dd\\vr \\]</div>
          <small>Cloud: 9000 points sampled from \\(n(\\vr)\\propto|e^{-|\\vr-\\vR_A|}+e^{-|\\vr-\\vR_B|}|^2\\) (H₂⁺-like bonding orbital). Drag to rotate.</small>`,
        viz(api) {
          const T = api.three(api.viz, { z: 8.5, spin: 0.25, rx: 0.3 });
          if (!T) return;
          const THREE = T.THREE, NP = 9000, rng = api.num.rng(17), sc = 0.62;
          const tex = dotTexture(THREE); api.cleanup(() => tex.dispose());
          const cur = new Float32Array(NP * 3), tgt = new Float32Array(NP * 3), col = new Float32Array(NP * 3);
          const geo = new THREE.BufferGeometry();
          geo.setAttribute('position', new THREE.BufferAttribute(cur, 3));
          geo.setAttribute('color', new THREE.BufferAttribute(col, 3));
          const mat = new THREE.PointsMaterial({ size: 0.075, map: tex, vertexColors: true, transparent: true, opacity: 0.9, depthWrite: false, blending: THREE.AdditiveBlending });
          T.root.add(new THREE.Points(geo, mat));
          const nucs = [0, 1].map(() => { const m = new THREE.Mesh(new THREE.SphereGeometry(0.09, 20, 14), new THREE.MeshBasicMaterial({ color: DFT.col.violet })); T.root.add(m); return m; });
          let R = 2, N = 10;
          function sample() {
            let k = 0, vmax = 0; const vals = new Float32Array(NP);
            while (k < NP) {
              const cA = rng() < 0.5 ? -R / 2 : R / 2;
              const r = -(Math.log(rng() + 1e-12) + Math.log(rng() + 1e-12) + Math.log(rng() + 1e-12)) / 2;
              const ct = 2 * rng() - 1, st = Math.sqrt(1 - ct * ct), ph = 6.2832 * rng();
              const x = cA + r * st * Math.cos(ph), y = r * st * Math.sin(ph), z = r * ct;
              const a = Math.exp(-Math.hypot(x + R / 2, y, z)), b = Math.exp(-Math.hypot(x - R / 2, y, z));
              if (rng() > ((a + b) * (a + b)) / (2 * (a * a + b * b))) continue;
              tgt[3 * k] = x * sc; tgt[3 * k + 1] = y * sc; tgt[3 * k + 2] = z * sc;
              vals[k] = (a + b) * (a + b); vmax = Math.max(vmax, vals[k]); k++;
            }
            for (let i = 0; i < NP; i++) { const c = D.cmap.density(0.3 + 0.7 * Math.pow(vals[i] / vmax, 0.35)); col[3 * i] = c[0] / 255; col[3 * i + 1] = c[1] / 255; col[3 * i + 2] = c[2] / 255; }
            geo.attributes.color.needsUpdate = true;
            nucs[0].position.set((-R / 2) * sc, 0, 0); nucs[1].position.set((R / 2) * sc, 0, 0);
          }
          sample(); cur.set(tgt);
          const hud = overlay(api.viz, 'left:18px;top:14px;right:18px;font-family:var(--f-mono);font-size:15px;color:var(--fg-2);');
          function hudUpd() {
            const sq = (n, c) => Array.from({ length: n }, () => `<i style="display:inline-block;width:7px;height:7px;margin:1px;border-radius:2px;background:${c}"></i>`).join('');
            hud.innerHTML = `<div style="display:flex;gap:28px;align-items:flex-start"><div style="max-width:360px"><div style="color:var(--hot)">Ψ: 4N = <b style="font-size:22px">${4 * N}</b> variables</div><div style="line-height:0;margin-top:6px">${sq(Math.min(4 * N, 400), DFT.rgba(DFT.col.hot, 0.75))}</div></div><div><div style="color:var(--ok)">n(r): <b style="font-size:22px">3</b> variables</div><div style="line-height:0;margin-top:6px">${sq(3, DFT.rgba(DFT.col.ok, 0.9))}</div></div></div>`;
            api.out(`<span><span class="tag">N</span> <b>${N}</b></span><span><span class="tag">Ψ variables</span> <b>${4 * N}</b></span><span><span class="tag">n variables</span> <b>3</b></span><span><span class="tag">R</span> <b>${R.toFixed(1)} bohr</b></span>`);
          }
          hudUpd();
          api.slider({ label: 'N', min: 1, max: 100, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => { N = v; hudUpd(); } });
          api.slider({ label: 'R (bohr)', min: 0.6, max: 4.5, step: 0.1, value: R, fmt: (v) => v.toFixed(1), onInput: (v) => { R = v; sample(); hudUpd(); } });
          api.raf((t, dt) => {
            const k = Math.min(1, dt * 3.5);
            for (let i = 0; i < cur.length; i++) cur[i] += (tgt[i] - cur[i]) * k;
            geo.attributes.position.needsUpdate = true;
            mat.size = 0.075 * (1 + (api.reduceMotion ? 0 : 0.06 * Math.sin(t * 2)));
            T.render(dt);
          });
        },
      },
      /* ------------------------------------------------------------ 2 */
      {
        title: 'Different potentials ↔ different densities',
        html: `
          <ul>
            <li>For given N, the nuclear positions and charges fix \\(v_{\\rm ext}\\), hence \\(\\Hop_e\\), Ψ and n:</li>
          </ul>
          <div class="eq">\\[ v_{\\rm ext}(\\vr)\\;\\Rightarrow\\;\\Hop_e\\;\\Rightarrow\\;\\Psi\\;\\Rightarrow\\;n(\\vr) \\]
          \\[ v(x)=-\\sum_A\\frac{Z_A}{\\sqrt{(x-X_A)^2+1}}\\;(+\\,C) \\]</div>
          <ul>
            <li><strong>Drag the nuclei.</strong> Every change of v (beyond a constant) changes n.</li>
            <li>Adding a constant C shifts all energies by C but leaves Ψ and n untouched.</li>
            <li>HK-I: the arrow can be reversed, \\(n(\\vr)\\Rightarrow v_{\\rm ext}(\\vr)\\) (up to C).</li>
          </ul>
          <small>1D model with non-interacting electrons in doubly occupied orbitals (to keep it instantaneous); the theorem itself holds for interacting electrons.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          const x = api.num.linspace(-10, 10, 261), dx = x[1] - x[0];
          const nuc = [{ X: -2, Z: 2 }, { X: 2.5, Z: 1 }];
          let N = 4, Cst = 0, Cd = 0, res = null, ghost = null, pulse = 0, drag = -1;
          const solve = () => { res = densityOf(x, x.map(vNuc(nuc, Cd)), N); pulse = 1; };
          solve(); ghost = Float64Array.from(res.n);
          const mark = () => { ghost = Float64Array.from(res.n); };
          const s1 = api.slider({ label: 'Z₁', min: 0.5, max: 3, step: 0.1, value: nuc[0].Z, fmt: (v) => v.toFixed(1), onInput: (v) => { nuc[0].Z = v; solve(); } });
          const s2 = api.slider({ label: 'Z₂', min: 0.5, max: 3, step: 0.1, value: nuc[1].Z, fmt: (v) => v.toFixed(1), onInput: (v) => { nuc[1].Z = v; solve(); } });
          const s3 = api.slider({ label: 'N', min: 1, max: 8, step: 1, value: N, fmt: (v) => v.toFixed(0), onInput: (v) => { N = v; solve(); } });
          [s1, s2, s3].forEach((s) => s.input.addEventListener('pointerdown', mark));
          const cb = api.button('v → v + C', () => { mark(); Cst = Cst ? 0 : 1.5; cb.textContent = Cst ? 'remove C' : 'v → v + C'; });
          let geo = null;
          c.cv.style.cursor = 'grab'; c.cv.style.touchAction = 'none';
          c.cv.addEventListener('pointerdown', (e) => {
            if (!geo) return; const p = c.pointer(e);
            let best = -1, bd = 30; nuc.forEach((n, i) => { const d = Math.hypot(p.x - geo.ax.sx(n.X), p.y - geo.hy); if (d < bd) { bd = d; best = i; } });
            if (best < 0) { // also grab near the well bottom
              nuc.forEach((n, i) => { if (Math.abs(p.x - geo.ax.sx(n.X)) < 26 && p.y > geo.ax.box.y && p.y < geo.ax.box.y + geo.ax.box.h) best = i; });
            }
            if (best >= 0) { drag = best; mark(); c.cv.setPointerCapture(e.pointerId); c.cv.style.cursor = 'grabbing'; }
          });
          c.cv.addEventListener('pointermove', (e) => { if (drag < 0 || !geo) return; const p = c.pointer(e); nuc[drag].X = clamp(geo.ax.ix(p.x), -7, 7); solve(); });
          const up = () => { drag = -1; c.cv.style.cursor = 'grab'; };
          c.cv.addEventListener('pointerup', up); c.cv.addEventListener('pointercancel', up);
          const OUT = outer(api);
          api.raf((t, dt) => {
            if (Math.abs(Cst - Cd) > 1e-4) { Cd += (Cst - Cd) * Math.min(1, dt * 4); if (Math.abs(Cst - Cd) < 2e-3) Cd = Cst; solve(); }
            pulse = Math.max(0, pulse - dt * 1.2);
            const { w, h } = c; bg(ctx, w, h);
            const L = 64, W = w - L - 30, h1 = (h - 150) * 0.5;
            const ax = D.draw.axes(ctx, { x: L, y: 52, w: W, h: h1 }, { xmin: -10, xmax: 10, ymin: -6.5, ymax: 2.5, xticks: [-10, -5, 0, 5, 10], yticks: [-6, -4, -2, 0, 2], ylabel: 'v(x) (Ha)' });
            const hy = 30;
            geo = { ax, hy };
            const V = x.map(vNuc(nuc, Cd));
            ctx.save(); ctx.beginPath(); ctx.rect(L, 40, W, h1 + 14); ctx.clip();
            D.draw.path(ctx, x, V, ax, { width: 0, fill: rgba(C.neg, 0.1), base: 2.5 });
            glow(ctx, x, V, ax, C.neg, 2.8);
            const nk = Math.ceil(N / 2);
            for (let i = 0; i < nk; i++) { ctx.strokeStyle = rgba(C.fg2, 0.5); ctx.setLineDash([3, 4]); ctx.beginPath(); ctx.moveTo(L, ax.sy(res.eps[i])); ctx.lineTo(L + W, ax.sy(res.eps[i])); ctx.stroke(); ctx.setLineDash([]); }
            ctx.restore();
            if (Cd > 0.01) { ctx.save(); ctx.strokeStyle = C.violet; ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(L, ax.sy(Cd)); ctx.lineTo(L + W, ax.sy(Cd)); ctx.stroke(); ctx.restore(); txt(ctx, 'C = ' + Cd.toFixed(2), L + W - 4, ax.sy(Cd) - 6, { size: 13, color: C.violet, align: 'right' }); }
            nuc.forEach((n, i) => {
              const X = ax.sx(n.X);
              ctx.save(); ctx.strokeStyle = rgba(C.violet, 0.45); ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(X, hy); ctx.lineTo(X, ax.sy(-6.5)); ctx.stroke(); ctx.restore();
              D.draw.dot(ctx, X, hy, 13 + 2 * n.Z, C.violet, drag === i ? 3.4 : 2.4);
              txt(ctx, '+' + n.Z.toFixed(1), X, hy + 4, { size: 10, align: 'center', color: DFT.col.onpos, weight: 600 });
            });
            // chain
            const cy = 52 + h1 + 44, steps = ['v(x)', 'Ĥ', 'φᵢ, Ψ', 'n(x)'], sx0 = L + 20, sw = (W - 40) / 3;
            steps.forEach((s, i) => {
              const X = sx0 + i * sw, a = clamp(pulse * 3 - (3 - i) * 0.6, 0, 1);
              ctx.save(); ctx.shadowColor = C.pos; ctx.shadowBlur = 16 * a; txt(ctx, s, X, cy + 6, { size: 18, color: a > 0.05 ? C.fg : C.fg2, align: 'center', font: 'display', weight: 600 }); ctx.restore();
              if (i < 3) {
                D.draw.arrow(ctx, X + 40, cy, X + sw - 40, cy, { color: rgba(C.pos, 0.5 + 0.5 * a), width: 2 });
              }
            });
            ctx.save(); ctx.setLineDash([5, 5]); ctx.strokeStyle = C.neg; ctx.beginPath(); ctx.moveTo(sx0 + 3 * sw, cy + 16); ctx.quadraticCurveTo(sx0 + 1.5 * sw, cy + 44, sx0, cy + 16); ctx.stroke(); ctx.restore();
            txt(ctx, 'HK-I: n ⇒ v (+C)', sx0 + 1.5 * sw, cy + 44, { size: 13, color: C.neg, align: 'center' });
            // density
            const y2 = cy + 70, h2 = h - y2 - 54;
            let mx = 0; for (let i = 0; i < x.length; i++) mx = Math.max(mx, res.n[i], ghost[i]);
            const a2 = D.draw.axes(ctx, { x: L, y: y2, w: W, h: h2 }, { xmin: -10, xmax: 10, ymin: 0, ymax: Math.max(0.2, mx * 1.15), xticks: [-10, -5, 0, 5, 10], yticks: 3, xlabel: 'x (bohr)', ylabel: 'n(x)' });
            D.draw.path(ctx, x, ghost, a2, { color: rgba(C.fg2, 0.6), width: 1.6, dash: [5, 5] });
            D.draw.path(ctx, x, res.n, a2, { width: 0, fill: rgba(C.pos, 0.2), base: 0 });
            glow(ctx, x, res.n, a2, C.pos, 2.8);
            let dn = 0, I = 0; for (let i = 0; i < x.length; i++) { dn += Math.abs(res.n[i] - ghost[i]); I += res.n[i]; }
            dn *= dx; I *= dx;
            OUT(`<span><span class="tag">∫n dx</span> <b>${I.toFixed(3)}</b></span><span><span class="tag">Σ ε<sub>i</sub></span> <b>${fm(res.E, 3)} Ha</b></span><span><span class="tag">∫|n − n<sub>before</sub>| dx</span> <b style="color:${dn < 1e-6 ? 'var(--ok)' : 'var(--pos)'}">${dn < 1e-6 ? '0.000 (identical)' : dn.toFixed(3)}</b></span><span class="tag">- - density before the last change</span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 3 */
      {
        title: '1st HK theorem: proof by contradiction',
        html: `
          <div class="eq" style="font-size:19px">\\[ \\Hop-\\Hop'=\\sum_i\\big[v(\\vr_i)-v'(\\vr_i)\\big],\\quad v-v'\\neq\\text{const} \\]</div>
          <p class="step" style="font-size:19px">Assume both ground states give the <em>same</em> n(r). Let \\(\\Delta=\\int[v-v']\\,n\\,\\dd\\vr\\).</p>
          <div class="eq step" style="font-size:19px">\\[ E_0\\lt\\bra{\\Psi'}\\Hop\\ket{\\Psi'}=E_0'+\\Delta \\quad(1) \\]</div>
          <div class="eq step" style="font-size:19px">\\[ E_0'\\lt\\bra{\\Psi}\\Hop'\\ket{\\Psi}=E_0-\\Delta \\quad(2) \\]</div>
          <div class="eq step" style="font-size:19px;border-color:var(--hot)">\\[ (1)+(2):\\; E_0+E_0'\\lt E_0'+E_0 \\;\\; \\color{#ff5d7a}{\\text{impossible!}} \\]</div>
          <div class="callout step" style="font-size:19px">⇒ different v always give different n: <span class="ok">n(r) ↔ v_ext(r)</span> one-to-one (up to a constant). <strong>1st Hohenberg–Kohn theorem.</strong></div>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx;
          let st = 0, E0 = -1.0, E0p = -0.7, Dl = 0.6, Dd = 0.6;
          api.onStep((k) => (st = k));
          api.slider({ label: 'Δ = ∫(v−v′)n', min: -1.2, max: 1.2, step: 0.01, value: Dl, fmt: (v) => fm(v, 2), onInput: (v) => (Dl = v) });
          api.slider({ label: "E₀′", min: -1.5, max: -0.4, step: 0.01, value: E0p, fmt: (v) => fm(v, 2), onInput: (v) => (E0p = v) });
          const OUT = outer(api);
          api.raf((t, dt) => {
            Dd += (Dl - Dd) * Math.min(1, dt * 8);
            const { w, h } = c; bg(ctx, w, h);
            const A = E0p + Dd, B = E0 - Dd, ok1 = E0 < A, ok2 = E0p < B;
            // ---- left: energy columns
            const lx = 30, lw = w * 0.5, top = 60, bot = h - 60;
            const Y = (E) => clamp(bot - ((E + 2.4) / 3.2) * (bot - top), top - 10, bot + 8);
            ctx.strokeStyle = C.line2; ctx.beginPath(); ctx.moveTo(lx + 40, top - 10); ctx.lineTo(lx + 40, bot + 10); ctx.stroke();
            txt(ctx, 'E (Ha)', lx + 34, top - 18, { size: 13, color: C.muted });
            [-2, -1.5, -1, -0.5, 0, 0.5].forEach((v) => { txt(ctx, fm(v, 1), lx + 32, Y(v) + 4, { size: 13, color: C.muted, align: 'right' }); });
            const col = [lx + 70, lx + 70 + (lw - 90) / 2];
            const cw = (lw - 110) / 2;
            txt(ctx, 'system v', col[0] + cw / 2, bot + 34, { size: 15, color: C.pos, align: 'center' });
            txt(ctx, "system v′", col[1] + cw / 2, bot + 34, { size: 15, color: C.neg, align: 'center' });
            const level = (X, E, color, label, dash) => { ctx.save(); ctx.strokeStyle = color; ctx.lineWidth = 3; ctx.shadowColor = color; ctx.shadowBlur = 10; if (dash) ctx.setLineDash([7, 5]); ctx.beginPath(); ctx.moveTo(X, Y(E)); ctx.lineTo(X + cw, Y(E)); ctx.stroke(); ctx.restore(); txt(ctx, label, X + cw + 4, Y(E) + 5, { size: 13, color }); };
            level(col[0], E0, C.pos, 'E₀');
            level(col[1], E0p, C.neg, 'E₀′');
            if (st >= 2) {
              level(col[0], A, ok1 ? C.ok : C.hot, '⟨Ψ′|Ĥ|Ψ′⟩', true);
              D.draw.arrow(ctx, col[0] + cw * 0.5, Y(E0), col[0] + cw * 0.5, Y(A), { color: ok1 ? C.ok : C.hot, width: 2 });
              txt(ctx, ok1 ? '(1) ✓' : '(1) ✗', col[0] + cw * 0.5 + 8, (Y(E0) + Y(A)) / 2, { size: 14, color: ok1 ? C.ok : C.hot });
            }
            if (st >= 3) {
              level(col[1], B, ok2 ? C.ok : C.hot, '⟨Ψ|Ĥ′|Ψ⟩', true);
              D.draw.arrow(ctx, col[1] + cw * 0.5, Y(E0p), col[1] + cw * 0.5, Y(B), { color: ok2 ? C.ok : C.hot, width: 2 });
              txt(ctx, ok2 ? '(2) ✓' : '(2) ✗', col[1] + cw * 0.5 + 8, (Y(E0p) + Y(B)) / 2, { size: 14, color: ok2 ? C.ok : C.hot });
            }
            // ---- right: number line for Δ
            const rx = lw + 40, rw = w - rx - 30, ry = top + 40;
            txt(ctx, 'which Δ satisfies the inequalities?', rx, top, { size: 15, color: C.fg2 });
            const DX = (d) => rx + ((d + 1.2) / 2.4) * rw, crit = E0 - E0p;
            ctx.strokeStyle = C.line2; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(rx, ry + 60); ctx.lineTo(rx + rw, ry + 60); ctx.stroke(); ctx.lineWidth = 1;
            [-1, -0.5, 0, 0.5, 1].forEach((v) => { ctx.fillStyle = C.muted; ctx.fillRect(DX(v), ry + 56, 1, 8); txt(ctx, fm(v, 1), DX(v), ry + 82, { size: 13, color: C.muted, align: 'center' }); });
            txt(ctx, 'Δ', rx + rw, ry + 104, { size: 14, color: C.fg2, align: 'right' });
            const band = (y, a, b, color, label) => { ctx.save(); ctx.fillStyle = rgba(color, 0.35); ctx.shadowColor = color; ctx.shadowBlur = 10; ctx.fillRect(Math.min(a, b), y, Math.abs(b - a), 14); ctx.restore(); txt(ctx, label, Math.min(a, b) + 4, y - 6, { size: 13, color }); };
            if (st >= 2) band(ry, DX(crit), rx + rw, C.pos, '(1): Δ > E₀ − E₀′');
            if (st >= 3) band(ry + 22, rx, DX(crit), C.neg, '');
            if (st >= 3) txt(ctx, '(2): Δ < E₀ − E₀′', rx + 4, ry + 130, { size: 13, color: C.neg });
            if (st >= 2) { ctx.save(); ctx.setLineDash([4, 4]); ctx.strokeStyle = C.fg2; ctx.beginPath(); ctx.moveTo(DX(crit), ry - 20); ctx.lineTo(DX(crit), ry + 66); ctx.stroke(); ctx.restore(); }
            D.draw.dot(ctx, DX(Dd), ry + 60, 7, st >= 3 ? (ok1 && ok2 ? C.ok : C.hot) : C.fg, 3);
            if (st >= 4) {
              const a = 0.6 + 0.4 * Math.sin(t * 5);
              ctx.save(); ctx.globalAlpha = api.reduceMotion ? 1 : a; ctx.shadowColor = C.hot; ctx.shadowBlur = 18;
              txt(ctx, 'no Δ satisfies both', rx + rw / 2, ry + 170, { size: 22, color: C.hot, align: 'center', font: 'display', weight: 600 });
              txt(ctx, 'E₀ + E₀′ < E₀ + E₀′  ✗', rx + rw / 2, ry + 200, { size: 18, color: C.hot, align: 'center' });
              ctx.restore();
              ctx.save(); ctx.strokeStyle = C.hot; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(DX(crit), ry + 60, 9, 0, 7); ctx.stroke(); ctx.restore();
            }
            if (st >= 5) {
              txt(ctx, '⇒ the assumption was false:', rx + rw / 2, ry + 250, { size: 16, color: C.ok, align: 'center' });
              txt(ctx, 'same n ⇒ same v (up to a constant)', rx + rw / 2, ry + 274, { size: 16, color: C.ok, align: 'center' });
            }
            OUT(`<span><span class="tag">E₀</span> <b>${fm(E0, 2)}</b></span><span><span class="tag">E₀′</span> <b>${fm(E0p, 2)}</b></span><span><span class="tag">Δ</span> <b>${fm(Dl, 2)}</b></span>${st >= 2 ? `<span><span class="tag">(1)</span> <b style="color:${E0 < E0p + Dl ? 'var(--ok)' : 'var(--hot)'}">${E0 < E0p + Dl ? 'holds' : 'fails'}</b></span>` : ''}${st >= 3 ? `<span><span class="tag">(2)</span> <b style="color:${E0p < E0 - Dl ? 'var(--ok)' : 'var(--hot)'}">${E0p < E0 - Dl ? 'holds' : 'fails'}</b></span>` : ''}<span class="tag">press → to advance the proof</span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 4 */
      {
        title: '2nd HK theorem',
        layout: 'wide',
        html: `
          <div class="eq" style="font-size:19px">\\[ E_v[n]=F[n]+\\int v_{\\rm ext}\\,n\\,\\dd\\vr\\;\\ge\\;E_0 \\]
          \\[ E_0=\\min_n E_v[n],\\quad n_0=\\arg\\min \\]</div>
          <ul>
            <li>The <em>global</em> minimum is the ground-state density.</li>
            <li>For one electron F is known exactly:</li>
          </ul>
          <div class="eq" style="font-size:19px">\\[ F[n]=T_W[n]=\\frac18\\int\\frac{|n'(x)|^2}{n(x)}\\dd x \\]</div>
          <ul><li>Trial: Gaussian n with centre c and width s</li></ul>
          <div class="eq" style="font-size:19px">\\[ E(c,s)=\\frac{1}{8s^2}+\\int v\\,n_{c,s}\\,\\dd x \\]</div>
          <small>1D, N = 1, \\(v=0.04(x^2-6.25)^2+d\\,x\\). E₀: exact numerical ground state.</small>`,
        viz(api) {
          const T = api.three(api.viz, { z: 6.6, fov: 42, autoRotate: false, rx: 0.62, ry: -0.45 });
          if (!T) return;
          const THREE = T.THREE;
          const tex = dotTexture(THREE); api.cleanup(() => tex.dispose());
          let d = 0.12, E0 = 0, n0 = null, cc = 2.6, ss = 0.9, vc = 0, vs = 0, rolling = false, syncing = false, trailN = 0;
          const CMIN = -4.5, CMAX = 4.5, SMIN = 0.3, SMAX = 2.2, GC = 90, GS = 60, EMAX = 2.4;
          const xg = api.num.linspace(-8, 8, 500);
          const vf = (x) => 0.04 * (x * x - 6.25) * (x * x - 6.25) + d * x;
          const Ef = (c, s) => 1 / (8 * s * s) + 0.04 * (c ** 4 + 6 * c * c * s * s + 3 * s ** 4 - 12.5 * (c * c + s * s) + 39.0625) + d * c;
          const grad = (c, s) => [0.04 * (4 * c ** 3 + 12 * c * s * s - 25 * c) + d, -1 / (4 * s ** 3) + 0.04 * (12 * c * c * s + 12 * s ** 3 - 25 * s)];
          const PX = (c) => c * 0.55, PZ = (s) => -(s - 1.25) * 1.6, PY = (E) => Math.min(E - E0, EMAX) * 0.85 - 1.1;
          const pos = new Float32Array(GC * GS * 3), col = new Float32Array(GC * GS * 3), idx = [];
          for (let j = 0; j < GS - 1; j++) for (let i = 0; i < GC - 1; i++) { const a = j * GC + i; idx.push(a, a + 1, a + GC, a + 1, a + GC + 1, a + GC); }
          const sg = new THREE.BufferGeometry();
          sg.setAttribute('position', new THREE.BufferAttribute(pos, 3)); sg.setAttribute('color', new THREE.BufferAttribute(col, 3)); sg.setIndex(idx);
          const surf = new THREE.Mesh(sg, new THREE.MeshBasicMaterial({ vertexColors: true, side: THREE.DoubleSide, transparent: true, opacity: 0.9 }));
          T.root.add(surf);
          // grid lines
          const lpos = [];
          for (let j = 0; j < GS; j += 6) for (let i = 0; i < GC - 1; i++) lpos.push(j * GC + i, j * GC + i + 1);
          for (let i = 0; i < GC; i += 9) for (let j = 0; j < GS - 1; j++) lpos.push(j * GC + i, (j + 1) * GC + i);
          const lg = new THREE.BufferGeometry(); lg.setAttribute('position', new THREE.BufferAttribute(pos, 3)); lg.setIndex(lpos);
          T.root.add(new THREE.LineSegments(lg, new THREE.LineBasicMaterial({ color: DFT.col.fg, transparent: true, opacity: 0.12 })));
          // E0 plane
          const pl = new THREE.Mesh(new THREE.PlaneGeometry(5.4, 3.3), new THREE.MeshBasicMaterial({ color: DFT.col.ok, transparent: true, opacity: 0.1, side: THREE.DoubleSide, depthWrite: false }));
          pl.rotation.x = -Math.PI / 2; pl.position.y = -1.1; T.root.add(pl);
          const plEdge = new THREE.LineSegments(new THREE.EdgesGeometry(new THREE.PlaneGeometry(5.4, 3.3)), new THREE.LineBasicMaterial({ color: DFT.col.ok, transparent: true, opacity: 0.6 }));
          plEdge.rotation.x = -Math.PI / 2; plEdge.position.y = -1.1; T.root.add(plEdge);
          // ball + trail
          const ball = new THREE.Mesh(new THREE.SphereGeometry(0.075, 24, 16), new THREE.MeshBasicMaterial({ color: DFT.col.pos }));
          const halo = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, color: DFT.col.pos, transparent: true, opacity: 0.8, depthWrite: false, blending: THREE.AdditiveBlending }));
          halo.scale.set(0.5, 0.5, 0.5); ball.add(halo); T.root.add(ball);
          const drop = new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]), new THREE.LineDashedMaterial({ color: DFT.col.hot, dashSize: 0.05, gapSize: 0.04 }));
          T.root.add(drop);
          const TR = 600, tpos = new Float32Array(TR * 3), tg = new THREE.BufferGeometry(); tg.setAttribute('position', new THREE.BufferAttribute(tpos, 3)); tg.setDrawRange(0, 0);
          T.root.add(new THREE.Line(tg, new THREE.LineBasicMaterial({ color: DFT.col.pos, transparent: true, opacity: 0.7 })));
          // global min marker (exact over the family) — found on the grid then refined
          const gm = new THREE.Mesh(new THREE.RingGeometry(0.06, 0.09, 24), new THREE.MeshBasicMaterial({ color: DFT.col.ok, side: THREE.DoubleSide }));
          gm.rotation.x = -Math.PI / 2; T.root.add(gm);
          let gmin = { c: 0, s: 1, E: 0 };
          function build() {
            const sol = api.num.schrodinger1D(xg, xg.map(vf), 1); E0 = sol.E[0]; n0 = sol.psi[0].map((p) => p * p);
            gmin = { E: Infinity };
            for (let j = 0; j < GS; j++) for (let i = 0; i < GC; i++) {
              const cv = CMIN + ((CMAX - CMIN) * i) / (GC - 1), sv = SMIN + ((SMAX - SMIN) * j) / (GS - 1), E = Ef(cv, sv), k = (j * GC + i) * 3;
              pos[k] = PX(cv); pos[k + 1] = PY(E); pos[k + 2] = PZ(sv);
              const u = clamp((E - E0) / EMAX, 0, 1), cl = D.cmap.density(1 - Math.pow(u, 0.55) * 0.88);
              col[k] = cl[0] / 255; col[k + 1] = cl[1] / 255; col[k + 2] = cl[2] / 255;
              if (E < gmin.E) gmin = { c: cv, s: sv, E };
            }
            for (let it = 0; it < 4000; it++) { const g = grad(gmin.c, gmin.s); gmin.c -= 0.02 * g[0]; gmin.s = clamp(gmin.s - 0.005 * g[1], SMIN, SMAX); }
            gmin.E = Ef(gmin.c, gmin.s);
            sg.attributes.position.needsUpdate = true; sg.attributes.color.needsUpdate = true; lg.attributes.position.needsUpdate = true;
            sg.computeBoundingSphere(); lg.computeBoundingSphere();
            gm.position.set(PX(gmin.c), PY(gmin.E) + 0.01, PZ(gmin.s));
          }
          build();
          // inset 2D canvas
          const box = overlay(api.viz, 'right:12px;top:12px;width:min(300px,46%);height:172px;background:color-mix(in srgb,var(--ink-2) 88%,transparent);border:1px solid var(--line);border-radius:10px;');
          const ic = api.canvas(box); const ictx = ic.ctx;
          const hud = overlay(api.viz, 'left:16px;top:12px;font-family:var(--f-mono);font-size:14px;color:var(--fg-2);line-height:1.5');
          hud.innerHTML = '<span style="color:var(--pos)">surface: E(c, s) − E₀</span><br><span style="color:var(--ok)">green plane: E₀ (exact)</span><br><span style="color:var(--muted)">axes: c → left/right, s → depth · drag to rotate</span>';
          api.slider({ label: 'd (tilt)', min: -0.3, max: 0.3, step: 0.01, value: d, fmt: (v) => fm(v, 2), onInput: (v) => { d = v; build(); } });
          const sc = api.slider({ label: 'c', min: CMIN, max: CMAX, step: 0.01, value: cc, fmt: (v) => fm(v, 2), onInput: (v) => { if (syncing) return; cc = v; rolling = false; trailN = 0; } });
          const ssl = api.slider({ label: 's', min: SMIN, max: SMAX, step: 0.01, value: ss, fmt: (v) => v.toFixed(2), onInput: (v) => { if (syncing) return; ss = v; rolling = false; trailN = 0; } });
          const rng = api.num.rng(9);
          api.button('roll ↓ (gradient descent)', () => { rolling = true; vc = vs = 0; trailN = 0; }, { primary: true });
          api.button('random start', () => { cc = CMIN + 0.5 + rng() * (CMAX - CMIN - 1); ss = 0.4 + rng() * 1.6; rolling = true; vc = vs = 0; trailN = 0; });
          const OUT = outer(api), xs = api.num.linspace(-6, 6, 241);
          api.raf((t, dt) => {
            if (rolling) {
              for (let k = 0; k < 6; k++) {
                const g = grad(cc, ss);
                vc = 0.9 * vc - 0.004 * clamp(g[0], -20, 20); vs = 0.9 * vs - 0.0015 * clamp(g[1], -40, 40);
                cc = clamp(cc + vc, CMIN, CMAX); ss = clamp(ss + vs, SMIN, SMAX);
              }
              if (trailN < TR) { tpos[3 * trailN] = PX(cc); tpos[3 * trailN + 1] = PY(Ef(cc, ss)) + 0.02; tpos[3 * trailN + 2] = PZ(ss); trailN++; tg.attributes.position.needsUpdate = true; }
              const g = grad(cc, ss); if (Math.hypot(vc, vs) < 1e-5 && Math.hypot(g[0], g[1]) < 1e-3) rolling = false;
              syncing = true; sc.set(cc); ssl.set(ss); syncing = false;
            }
            tg.setDrawRange(0, trailN);
            const E = Ef(cc, ss);
            ball.position.set(PX(cc), PY(E) + 0.06, PZ(ss));
            const dp = drop.geometry.attributes.position; dp.setXYZ(0, PX(cc), PY(E), PZ(ss)); dp.setXYZ(1, PX(cc), -1.1, PZ(ss)); dp.needsUpdate = true; drop.computeLineDistances();
            T.render(dt);
            // inset
            const { w, h } = ic; ictx.clearRect(0, 0, w, h);
            const ax = D.draw.axes(ictx, { x: 50, y: 30, w: w - 64, h: h - 66 }, { xmin: -6, xmax: 6, ymin: 0, ymax: 0.75, xticks: [-5, 0, 5], yticks: [0, 0.5], grid: false });
            const vy = xs.map((q) => clamp(vf(q) / 3, 0, 0.75));
            ictx.save(); ictx.beginPath(); ictx.rect(ax.box.x, ax.box.y - 4, ax.box.w, ax.box.h + 8); ictx.clip(); // keep curves inside the inset plot
            D.draw.path(ictx, xs, vy, ax, { color: rgba(C.neg, 0.55), width: 1.5 });
            const nt = xs.map((q) => Math.exp(-((q - cc) ** 2) / (2 * ss * ss)) / (ss * Math.sqrt(2 * Math.PI)));
            D.draw.path(ictx, xs, nt, ax, { width: 0, fill: rgba(C.pos, 0.25), base: 0 });
            D.draw.path(ictx, xs, nt, ax, { color: C.pos, width: 2.2 });
            D.draw.path(ictx, xg, n0, ax, { color: C.ok, width: 1.8, dash: [5, 4] });
            ictx.restore();
            {
              // legend laid out from measured widths so it never runs past the inset's right edge
              ictx.font = D.draw.font(13); let lx = 14;
              [['trial n', C.pos], ['- - n₀ exact', C.ok], ['v/3', C.neg]].forEach(([s, cl]) => { txt(ictx, s, lx, 18, { size: 13, color: cl }); ictx.font = D.draw.font(13); lx += ictx.measureText(s).width + 18; });
            }
            const gap = E - E0;
            OUT(`<span><span class="tag">c, s</span> <b>${fm(cc, 2)}, ${ss.toFixed(2)}</b></span><span><span class="tag">T<sub>W</sub></span> <b>${(1 / (8 * ss * ss)).toFixed(3)}</b></span><span><span class="tag">∫vn</span> <b>${fm(E - 1 / (8 * ss * ss), 3)}</b></span><span><span class="tag">E<sub>v</sub>[n]</span> <b>${fm(E, 4)}</b> ≥ E₀ = <b style="color:var(--ok)">${fm(E0, 4)}</b></span><span><span class="tag">gap</span> <b style="color:var(--hot)">${gap.toFixed(4)}</b></span><span><span class="tag">best Gaussian</span> <b>${fm(gmin.E, 4)}</b> ${Math.abs(E - gmin.E) < 2e-4 ? '<b style="color:var(--ok)">global min ✓</b>' : !rolling && Math.hypot(...grad(cc, ss)) < 2e-3 ? '<b style="color:var(--hot)">stuck in local min</b>' : ''}</span>`);
          });
        },
      },
      /* ------------------------------------------------------------ 5 */
      {
        title: 'The universal functional',
        html: `
          <div class="eq">\\[ E_v[n]=\\underbrace{T[n]+V_{ee}[n]}_{F[n]}+\\int v_{\\rm ext}(\\vr)\\,n(\\vr)\\,\\dd\\vr \\]</div>
          <ul>
            <li class="step"><strong>HK-I:</strong> v_ext is determined uniquely (up to a constant) by the ground-state density n₀.</li>
            <li class="step"><strong>HK-II:</strong> F[n] is <em>universal</em> — the same for every external potential. For any v, E₀ is the global minimum of E_v[n], reached at n = n₀.</li>
            <li class="step"><span class="hot">Unfortunately, the explicit form of F[n] is not known.</span></li>
          </ul>
          <small>Densities in the picture: two non-interacting electrons in each 1D model potential (illustration). The \\(\\int v\\,n\\) part is computed; F[n] is not available.</small>`,
        viz(api) {
          const c = api.canvas(), ctx = c.ctx, rng = api.num.rng(4);
          const x = api.num.linspace(-10, 10, 301), dx = x[1] - x[0];
          const sys = {
            atom: { label: 'atom', v: (q) => -2 / Math.sqrt(q * q + 1) },
            mol: { label: 'molecule', v: (q) => -1 / Math.sqrt((q - 1.6) ** 2 + 1) - 1 / Math.sqrt((q + 1.6) ** 2 + 1) },
            solid: { label: 'chain', v: (q) => { let s = 0; for (let k = -4; k <= 4; k++) s -= 0.6 / Math.sqrt((q - 2.2 * k) ** 2 + 1); return s; } },
          };
          let key = 'atom', V = null, res = null, Ivn = 0, Id = 0, stp = 0;
          function build() { V = x.map(sys[key].v); res = densityOf(x, V, 2); Ivn = 0; for (let i = 0; i < x.length; i++) Ivn += V[i] * res.n[i]; Ivn *= dx; }
          build(); Id = Ivn;
          api.seg({ label: 'v_ext', options: Object.keys(sys).map((k) => ({ value: k, label: sys[k].label })), value: key, onChange: (v) => { key = v; build(); } });
          api.onStep((k) => (stp = k));
          const parts = [...Array(70)].map(() => ({ u: rng(), x: (rng() - 0.5) * 12, sp: 0.25 + rng() * 0.3, tgt: rng() < 0.5 ? 0 : 1 }));
          const OUT = outer(api);
          api.raf((t, dt) => {
            Id += (Ivn - Id) * Math.min(1, dt * 4);
            const { w, h } = c; bg(ctx, w, h);
            const L = 64, W = w - L - 30, h1 = (h - 60) * 0.42;
            let mx = 0; for (let i = 0; i < x.length; i++) mx = Math.max(mx, res.n[i]);
            const ax = D.draw.axes(ctx, { x: L, y: 42, w: W, h: h1 }, { xmin: -10, xmax: 10, ymin: -2.4, ymax: 1.2, xticks: [-10, -5, 0, 5, 10], yticks: [-2, -1, 0, 1], ylabel: 'v_ext (teal) · n (orange, scaled)' });
            glow(ctx, x, V, ax, C.neg, 2.4);
            const ns = Array.from(res.n, (q) => (q / mx) * 1.1);
            D.draw.path(ctx, x, ns, ax, { width: 0, fill: rgba(C.pos, 0.2), base: 0 });
            glow(ctx, x, ns, ax, C.pos, 2.4);
            // machines
            const by = 42 + h1 + 80, bh = h - by - 30, bw = W * 0.36;
            const bF = { x: L + W * 0.06, y: by, w: bw, h: bh }, bV = { x: L + W * 0.58, y: by, w: bw, h: bh };
            const pulseF = 0.5 + 0.5 * Math.sin(t * 3);
            const drawBox = (b, color, glowA) => { ctx.save(); ctx.shadowColor = color; ctx.shadowBlur = 24 * glowA; ctx.fillStyle = rgba(color, 0.08); ctx.strokeStyle = color; ctx.lineWidth = 2; ctx.beginPath(); ctx.roundRect ? ctx.roundRect(b.x, b.y, b.w, b.h, 14) : ctx.rect(b.x, b.y, b.w, b.h); ctx.fill(); ctx.stroke(); ctx.restore(); };
            drawBox(bF, C.violet, api.reduceMotion ? 0.6 : pulseF);
            drawBox(bV, C.pos, 0.5);
            txt(ctx, 'F[n] = T[n] + V_ee[n]', bF.x + bF.w / 2, bF.y + 30, { size: 16, color: C.violet, align: 'center' });
            txt(ctx, '?', bF.x + bF.w / 2, bF.y + bF.h / 2 + 34, { size: 64 + (api.reduceMotion ? 0 : 6 * pulseF), color: stp >= 3 ? C.hot : C.violet, align: 'center', font: 'display', weight: 600 });
            txt(ctx, 'universal — same for every system', bF.x + bF.w / 2, bF.y + bF.h - 12, { size: 13, color: C.muted, align: 'center' });
            txt(ctx, '∫ v_ext n dx', bV.x + bV.w / 2, bV.y + 30, { size: 16, color: C.pos, align: 'center' });
            txt(ctx, fm(Id, 3) + ' Ha', bV.x + bV.w / 2, bV.y + bV.h / 2 + 16, { size: 34, color: C.fg, align: 'center', font: 'display', weight: 600 });
            txt(ctx, 'system-specific, easy', bV.x + bV.w / 2, bV.y + bV.h - 12, { size: 13, color: C.muted, align: 'center' });
            txt(ctx, '+', L + W * 0.5, by + bh / 2 + 12, { size: 34, color: C.fg2, align: 'center' });
            // particles of density flowing into both boxes
            parts.forEach((p) => {
              p.u += dt * p.sp * (api.reduceMotion ? 0.2 : 1); if (p.u > 1) { p.u -= 1; p.x = (rng() - 0.5) * 12; p.tgt = rng() < 0.5 ? 0 : 1; }
              const b = p.tgt ? bV : bF, x0 = ax.sx(p.x), y0 = ax.sy(0), x1 = b.x + b.w / 2, y1 = b.y + 4, e = easeIO(p.u);
              const X = x0 + (x1 - x0) * e, Y = y0 + (y1 - y0) * e;
              ctx.fillStyle = rgba(p.tgt ? C.pos : C.violet, 0.75 * Math.sin(Math.PI * p.u)); ctx.beginPath(); ctx.arc(X, Y, 2.6, 0, 7); ctx.fill();
            });
            txt(ctx, 'n(x)', L + 6, ax.sy(0) + 22, { size: 13, color: C.pos });
            OUT(`<span><span class="tag">system</span> <b>${sys[key].label}</b></span><span><span class="tag">E<sub>v</sub>[n]</span> = <b style="color:var(--violet)">F[n] (?)</b> + <b>${fm(Ivn, 3)} Ha</b></span>`);
          });
        },
      },
    ],
  });
})();
