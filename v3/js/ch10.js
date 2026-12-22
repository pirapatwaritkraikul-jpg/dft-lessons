/* Chapter 10 — Spin-Polarized DFT Calculations */
(function () {
  'use strict';
  const TAU = Math.PI * 2;
  const lerp = (a, b, t) => a + (b - a) * t;
  const ease = (s) => s * s * (3 - 2 * s);
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const fx = (v, d = 3) => (Math.abs(v) < 0.5 * Math.pow(10, -d) ? 0 : v).toFixed(d);

  function hud(api, l, r) {
    api.viz.insertAdjacentHTML('beforeend', `<div class="hud"><span>${l || ''}</span><span>${r || ''}</span></div>`);
  }
  function rr(ctx, x, y, w, h, r) {
    ctx.beginPath(); ctx.moveTo(x + r, y); ctx.arcTo(x + w, y, x + w, y + h, r); ctx.arcTo(x + w, y + h, x, y + h, r);
    ctx.arcTo(x, y + h, x, y, r); ctx.arcTo(x, y, x + w, y, r); ctx.closePath();
  }
  function legend(ctx, x, y, items) {
    let cx = x;
    ctx.save(); ctx.font = DFT.draw.font(13);
    items.forEach((it) => {
      ctx.strokeStyle = it.c; ctx.lineWidth = 3; ctx.setLineDash(it.dash || []);
      ctx.beginPath(); ctx.moveTo(cx, y); ctx.lineTo(cx + 20, y); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = DFT.col.fg2; ctx.textBaseline = 'middle'; ctx.textAlign = 'left'; ctx.fillText(it.t, cx + 26, y);
      cx += 26 + ctx.measureText(it.t).width + 22;
    });
    ctx.restore();
  }
  /** spin arrow centred at (x,y); ang = 0 points up, π points down */
  function spinArrow(ctx, x, y, L, ang, color, glow) {
    ctx.save(); ctx.translate(x, y); ctx.rotate(ang);
    if (glow) { ctx.shadowColor = color; ctx.shadowBlur = glow; }
    ctx.strokeStyle = ctx.fillStyle = color; ctx.lineWidth = 2.6; ctx.lineCap = 'round';
    ctx.beginPath(); ctx.moveTo(0, L / 2); ctx.lineTo(0, -L / 2 + 6); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(0, -L / 2); ctx.lineTo(-5.5, -L / 2 + 9); ctx.lineTo(5.5, -L / 2 + 9); ctx.closePath(); ctx.fill();
    ctx.restore();
  }

  /* ================================================================== slides 1 & 3: restricted ↔ unrestricted levels */
  function levelsViz(api, mode0) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', 'model · 1D harmonic well, exchange shift ∓Δ/2');
    const X = num.linspace(-7, 7, 241), NX = X.length, hx = X[1] - X[0];
    const NL = 5;
    const st = { mode: mode0, s: mode0 === 'U' ? 1 : 0, N: 5, D: 0.8 };
    let d = null;

    function solve() {
      const v = new Float64Array(NX), vu = new Float64Array(NX), vd = new Float64Array(NX);
      for (let i = 0; i < NX; i++) {
        const g = Math.exp((-X[i] * X[i]) / 8);
        v[i] = 0.5 * X[i] * X[i]; vu[i] = v[i] - 0.5 * st.D * g; vd[i] = v[i] + 0.5 * st.D * g;
      }
      const r0 = num.schrodinger1D(X, v, NL), ru = num.schrodinger1D(X, vu, NL), rd = num.schrodinger1D(X, vd, NL);
      const N = st.N;
      const elR = []; for (let j = 0; j < N; j++) elR.push({ lev: j >> 1, up: j % 2 === 0 });
      const cand = [];
      for (let i = 0; i < NL; i++) { cand.push({ E: ru.E[i], up: true, lev: i }); cand.push({ E: rd.E[i], up: false, lev: i }); }
      cand.sort((a, b) => a.E - b.E || (a.up ? -1 : 1));
      const elU = cand.slice(0, N);
      const Ru = elR.filter((e) => e.up), Rd = elR.filter((e) => !e.up);
      const Uu = elU.filter((e) => e.up).sort((a, b) => a.lev - b.lev), Ud = elU.filter((e) => !e.up).sort((a, b) => a.lev - b.lev);
      const pairs = [];
      const mu = Math.min(Ru.length, Uu.length), md = Math.min(Rd.length, Ud.length);
      for (let k = 0; k < mu; k++) pairs.push([Ru[k], Uu[k]]);
      for (let k = 0; k < md; k++) pairs.push([Rd[k], Ud[k]]);
      const restR = Ru.slice(mu).concat(Rd.slice(md)), restU = Uu.slice(mu).concat(Ud.slice(md));
      for (let k = 0; k < restR.length; k++) pairs.push([restR[k], restU[k]]);
      const nR = new Float64Array(NX), nUu = new Float64Array(NX), nUd = new Float64Array(NX);
      elR.forEach((e) => { const p = r0.psi[e.lev]; for (let i = 0; i < NX; i++) nR[i] += p[i] * p[i]; });
      elU.forEach((e) => { const p = (e.up ? ru : rd).psi[e.lev], t = e.up ? nUu : nUd; for (let i = 0; i < NX; i++) t[i] += p[i] * p[i]; });
      let ym = 0; for (let i = 0; i < NX; i++) ym = Math.max(ym, nR[i] / 2, nUu[i], nUd[i]);
      d = { r0, ru, rd, pairs, Nu: Uu.length, Nd: Ud.length, nR, nUu, nUd, ym: ym * 1.15 || 1 };
      report();
    }
    function report() {
      if (st.mode === 'U') {
        let M = 0; for (let i = 0; i < NX; i++) M += (d.nUu[i] - d.nUd[i]) * hx;
        api.out(`<span class="tag">N↑</span> <b>${d.Nu}</b> <span class="tag">N↓</span> <b>${d.Nd}</b> <span class="tag">M = N↑−N↓</span> <b>${d.Nu - d.Nd} μ<sub>B</sub></b> <span class="tag">∫m dx</span> <b>${fx(M, 3)}</b> <span class="tag">ε<sub>1↑</sub>, ε<sub>1↓</sub></span> <b>${fx(d.ru.E[0], 3)}, ${fx(d.rd.E[0], 3)} Ha</b>`);
      } else {
        const odd = st.N % 2 === 1;
        api.out(`<span class="tag">N</span> <b>${st.N}</b> <span class="tag">per spin</span> <b>${st.N / 2}</b> <span class="tag">m(x)</span> <b>≡ 0</b> ` +
          (odd ? '<span style="color:var(--hot)">odd N → an unpaired electron: closed-shell form fails</span>' : '<span style="color:var(--ok)">all electrons paired</span>'));
      }
    }
    api.seg({ label: 'scheme', options: [{ value: 'R', label: 'Restricted' }, { value: 'U', label: 'Unrestricted' }], value: mode0, onChange: (v) => { st.mode = v; report(); } });
    api.slider({ label: 'N', min: 1, max: 8, step: 1, value: st.N, fmt: (v) => String(v), onInput: (v) => { st.N = Math.round(v); solve(); } });
    api.slider({ label: 'Δ (Ha)', min: 0, max: 1.6, step: 0.05, value: st.D, fmt: (v) => v.toFixed(2), onInput: (v) => { st.D = v; solve(); } });
    solve();

    api.raf((t, dt) => {
      const tgt = st.mode === 'U' ? 1 : 0;
      st.s += (tgt - st.s) * Math.min(1, dt * (api.reduceMotion ? 30 : 3.2));
      if (Math.abs(st.s - tgt) < 1e-4) st.s = tgt;
      const e = ease(st.s);
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      // ---- level ladder
      const L = { x: 78, y: 70, w: Math.round(w * 0.42) - 78, h: h - 130 };
      const Emin = 0, Emax = 5.4;
      const ey = (E) => L.y + L.h - ((E - Emin) / (Emax - Emin)) * L.h;
      ctx.save(); ctx.font = draw.font(13); ctx.fillStyle = col.muted; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      for (let E = 0; E <= 5; E++) { ctx.fillText(String(E), L.x - 14, ey(E)); ctx.fillStyle = col.muted; }
      ctx.strokeStyle = col.line2; ctx.beginPath(); ctx.moveTo(L.x - 6, L.y); ctx.lineTo(L.x - 6, L.y + L.h); ctx.stroke();
      ctx.restore();
      draw.text(ctx, 'ε (Ha)', L.x - 40, L.y - 16, { size: 13, color: col.fg2 });
      const cx0 = L.x + L.w / 2, cU = L.x + L.w * 0.27, cD = L.x + L.w * 0.75;
      const hw = lerp(L.w * 0.36, L.w * 0.19, e);
      const cxs = [lerp(cx0, cU, e), lerp(cx0, cD, e)];
      const sets = [d.ru, d.rd];
      for (let sp = 0; sp < 2; sp++) {
        for (let i = 0; i < NL; i++) {
          const E = lerp(d.r0.E[i], sets[sp].E[i], e), y = ey(E);
          if (y < L.y - 4) continue;
          ctx.save();
          ctx.strokeStyle = e < 0.5 ? DFT.rgba(col.fg2, 0.9 - e) : DFT.rgba(sp ? col.neg : col.pos, 0.35 + 0.6 * e);
          if (e >= 0.5) { ctx.shadowColor = sp ? col.neg : col.pos; ctx.shadowBlur = 8 * e; }
          ctx.lineWidth = 3; ctx.beginPath(); ctx.moveTo(cxs[sp] - hw, y); ctx.lineTo(cxs[sp] + hw, y); ctx.stroke();
          ctx.restore();
        }
      }
      // headers
      ctx.save(); ctx.globalAlpha = 1 - e;
      draw.text(ctx, 'φᵢ shared by ↑ and ↓', cx0, L.y - 30, { size: 15, align: 'center', color: col.fg });
      ctx.globalAlpha = e;
      draw.text(ctx, 'φᵢ↑', cU, L.y - 30, { size: 16, align: 'center', color: col.pos, weight: 500 });
      draw.text(ctx, 'φᵢ↓', cD, L.y - 30, { size: 16, align: 'center', color: col.neg, weight: 500 });
      ctx.restore();
      // electrons
      const bob = api.reduceMotion ? 0 : 1;
      d.pairs.forEach(([a, b], k) => {
        const xa = cx0 + (a.up ? -15 : 15), ya = ey(d.r0.E[a.lev]);
        const xb = b.up ? cU : cD, yb = ey((b.up ? d.ru : d.rd).E[b.lev]);
        const ang = lerp(a.up ? 0 : Math.PI, b.up ? 0 : Math.PI, e);
        const x = lerp(xa, xb, e), y = lerp(ya, yb, e) - 15 + bob * 1.5 * Math.sin(t * 2.2 + k);
        const upish = Math.cos(ang) > 0;
        spinArrow(ctx, x, y, 26, ang, upish ? col.pos : col.neg, 10);
      });
      // unpaired highlight in restricted mode
      if (st.N % 2 === 1 && e < 0.5) {
        const lev = (st.N - 1) >> 1, y = ey(d.r0.E[lev]);
        ctx.save(); ctx.globalAlpha = (1 - 2 * e) * (0.6 + 0.4 * Math.sin(t * 4)); ctx.strokeStyle = col.hot; ctx.setLineDash([5, 4]); ctx.lineWidth = 1.5;
        rr(ctx, cx0 - hw - 8, y - 36, 2 * hw + 16, 46, 8); ctx.stroke(); ctx.restore();
        draw.text(ctx, 'unpaired', cx0 + hw + 12, y - 10, { size: 13, color: col.hot });
      }
      // ---- densities
      const P = { x: Math.round(w * 0.5) + 30, y: 64, w: w - Math.round(w * 0.5) - 60, h: h - 140 };
      const ax = draw.axes(ctx, P, { xmin: -5, xmax: 5, ymin: -d.ym, ymax: d.ym, xticks: 5, yticks: 4, xlabel: 'x (bohr)', ylabel: 'n↑ (up) · n↓ (mirrored)', fmtY: (v) => String(+Math.abs(v).toPrecision(2)) });
      const nu = new Float64Array(NX), nd = new Float64Array(NX), nm = new Float64Array(NX), mm = new Float64Array(NX);
      for (let i = 0; i < NX; i++) { nu[i] = lerp(d.nR[i] / 2, d.nUu[i], e); nd[i] = lerp(d.nR[i] / 2, d.nUd[i], e); nm[i] = -nd[i]; mm[i] = nu[i] - nd[i]; }
      ctx.save(); ctx.beginPath(); ctx.rect(P.x, P.y - 4, P.w, P.h + 8); ctx.clip();
      draw.path(ctx, X, nu, ax, { color: col.pos, fill: DFT.rgba(col.pos, 0.22), base: 0, width: 2.5 });
      draw.path(ctx, X, nm, ax, { color: col.neg, fill: DFT.rgba(col.neg, 0.22), base: 0, width: 2.5 });
      draw.path(ctx, X, mm, ax, { color: col.violet, width: 2.5 });
      ctx.restore();
      ctx.save(); ctx.strokeStyle = col.line2; ctx.beginPath(); ctx.moveTo(P.x, ax.sy(0)); ctx.lineTo(P.x + P.w, ax.sy(0)); ctx.stroke(); ctx.restore();
      legend(ctx, P.x, h - 22, [{ c: col.pos, t: 'n↑' }, { c: col.neg, t: 'n↓' }, { c: col.violet, t: 'm = n↑ − n↓' }]);
    });
  }

  /* ================================================================== slide 2: Ising Monte Carlo */
  function isingViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'model Hamiltonian, not DFT · Metropolis MC');
    const L = 32, N = L * L, rnd = api.num.rng(10);
    const S = new Int8Array(N);
    const st = { T: 1.6, J: 1, hist: [], mAvg: 0, msAvg: 0, sweeps: 0 };
    const randomize = () => { for (let i = 0; i < N; i++) S[i] = rnd() < 0.5 ? 1 : -1; st.hist = []; };
    const order = () => { for (let i = 0; i < N; i++) S[i] = st.J > 0 ? 1 : (((i % L) + ((i / L) | 0)) % 2 ? -1 : 1); st.hist = []; };
    randomize();
    const Tc = 2 / Math.log(1 + Math.SQRT2); // Onsager, |J| = 1
    let w4 = 0, w8 = 0;
    const setT = () => { w4 = Math.exp(-4 / st.T); w8 = Math.exp(-8 / st.T); };
    setT();
    function sweep() {
      for (let k = 0; k < N; k++) {
        const i = (rnd() * N) | 0, x = i % L, y = (i / L) | 0;
        const nb = S[y * L + ((x + 1) % L)] + S[y * L + ((x + L - 1) % L)] + S[((y + 1) % L) * L + x] + S[((y + L - 1) % L) * L + x];
        const dE = 2 * st.J * S[i] * nb;
        if (dE <= 0 || rnd() < (dE === 4 ? w4 : dE === 8 ? w8 : Math.exp(-dE / st.T))) S[i] = -S[i];
      }
      st.sweeps++;
    }
    const onsager = (T) => (T >= Tc ? 0 : Math.pow(1 - Math.pow(Math.sinh(2 / T), -4), 1 / 8));
    api.slider({ label: 'T (|J|/k_B)', min: 0.2, max: 5, step: 0.05, value: st.T, fmt: (v) => v.toFixed(2), onInput: (v) => { st.T = v; setT(); } });
    api.seg({ label: 'J', options: [{ value: 1, label: 'J &gt; 0 ferro' }, { value: -1, label: 'J &lt; 0 antiferro' }], value: 1, onChange: (v) => { st.J = v; st.hist = []; } });
    api.button('Randomize', () => randomize());
    api.button('Order', () => order());

    api.raf((t, dt) => {
      const nsw = api.reduceMotion ? (Math.random() < 0.25 ? 1 : 0) : 1;
      for (let k = 0; k < nsw; k++) sweep();
      let m = 0, ms = 0, eb = 0;
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
        const s = S[y * L + x]; m += s; ms += (x + y) % 2 ? -s : s;
        eb += s * (S[y * L + ((x + 1) % L)] + S[((y + 1) % L) * L + x]);
      }
      m /= N; ms /= N; const e = (-st.J * eb) / N;
      st.mAvg += (Math.abs(m) - st.mAvg) * 0.08; st.msAvg += (Math.abs(ms) - st.msAvg) * 0.08;
      st.hist.push([Math.abs(m), Math.abs(ms)]); if (st.hist.length > 240) st.hist.shift();
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const SZ = Math.min(h - 70, w * 0.6), cell = SZ / L, ox = 28, oy = (h - SZ) / 2 + 12;
      // cell tint
      ctx.fillStyle = DFT.rgba(col.pos, 0.16); ctx.beginPath();
      for (let i = 0; i < N; i++) if (S[i] > 0) ctx.rect(ox + (i % L) * cell, oy + ((i / L) | 0) * cell, cell, cell);
      ctx.fill();
      ctx.fillStyle = DFT.rgba(col.neg, 0.16); ctx.beginPath();
      for (let i = 0; i < N; i++) if (S[i] < 0) ctx.rect(ox + (i % L) * cell, oy + ((i / L) | 0) * cell, cell, cell);
      ctx.fill();
      // arrows
      const al = cell * 0.36, hd = cell * 0.2;
      [1, -1].forEach((sg) => {
        ctx.strokeStyle = sg > 0 ? col.pos : col.neg; ctx.lineWidth = 1.6; ctx.beginPath();
        for (let i = 0; i < N; i++) {
          if (S[i] !== sg) continue;
          const cx = ox + ((i % L) + 0.5) * cell, cy = oy + (((i / L) | 0) + 0.5) * cell;
          ctx.moveTo(cx, cy + sg * al); ctx.lineTo(cx, cy - sg * al);
          ctx.moveTo(cx - hd, cy - sg * (al - hd)); ctx.lineTo(cx, cy - sg * al); ctx.lineTo(cx + hd, cy - sg * (al - hd));
        }
        ctx.stroke();
      });
      ctx.strokeStyle = col.line2; ctx.lineWidth = 1; ctx.strokeRect(ox - 0.5, oy - 0.5, SZ + 1, SZ + 1);
      draw.text(ctx, `${L}×${L} spins · periodic`, ox, oy - 10, { size: 13, color: col.muted });
      // right: trace
      const bx = ox + SZ + 70, bw = w - bx - 24;
      const A = { x: bx, y: oy + 18, w: bw, h: SZ * 0.36 };
      const ax = draw.axes(ctx, A, { xmin: 0, xmax: 240, ymin: 0, ymax: 1.05, xticks: [0, 120, 240], yticks: [0, 0.5, 1], ylabel: '|m|, |m_s| vs MC sweep' });
      const xs = st.hist.map((_, i) => i), y1 = st.hist.map((p) => p[0]), y2 = st.hist.map((p) => p[1]);
      draw.path(ctx, xs, y1, ax, { color: col.pos, width: 2 });
      draw.path(ctx, xs, y2, ax, { color: col.violet, width: 2 });
      // Onsager curve
      const B = { x: bx, y: oy + SZ * 0.36 + 90, w: bw, h: SZ * 0.4 };
      const bx2 = draw.axes(ctx, B, { xmin: 0, xmax: 5, ymin: 0, ymax: 1.05, xticks: [0, 1, 2, 3, 4, 5], yticks: [0, 0.5, 1], xlabel: 'T', ylabel: 'order parameter (Onsager, exact)' });
      const Ts = [], Ms = []; for (let i = 0; i <= 200; i++) { const T = 0.01 + (i / 200) * 4.99; Ts.push(T); Ms.push(onsager(T)); }
      draw.path(ctx, Ts, Ms, bx2, { color: col.fg2, width: 2, fill: DFT.rgba(col.fg2, 0.06), base: 0 });
      ctx.save(); ctx.strokeStyle = col.hot; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(bx2.sx(Tc), B.y); ctx.lineTo(bx2.sx(Tc), B.y + B.h); ctx.stroke(); ctx.restore();
      draw.text(ctx, 'T_c ≈ 2.269', bx2.sx(Tc) + 5, B.y + 12, { size: 13, color: col.hot });
      const op = st.J > 0 ? st.mAvg : st.msAvg;
      draw.dot(ctx, bx2.sx(st.T), bx2.sy(op), 6, st.J > 0 ? col.pos : col.violet, 3);
      legend(ctx, bx, oy + SZ + 4, [{ c: col.pos, t: '|m|' }, { c: col.violet, t: '|m_s|' }]);
      const phase = st.T < Tc ? (st.J > 0 ? 'ferromagnet' : 'antiferromagnet') : 'paramagnet';
      api.out(`<span class="tag">m (moment/atom)</span> <b>${fx(m, 3)}</b> <span class="tag">m<sub>s</sub></span> <b>${fx(ms, 3)}</b> <span class="tag">E/N</span> <b>${fx(e, 3)} |J|</b> <span class="tag">T/T<sub>c</sub></span> <b>${(st.T / Tc).toFixed(2)}</b> <span class="tag">equilibrium phase</span> <b>${phase}</b>`);
    });
  }

  /* ================================================================== slide 4: spin-resolved functional, flow diagram */
  function functionalViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'values: uniform electron gas, Ha per electron');
    const st = { z: 0.4, rs: 2, step: 0 };
    api.slider({ label: 'ζ', min: -1, max: 1, step: 0.01, value: st.z, fmt: (v) => v.toFixed(2), onInput: (v) => { st.z = v; } });
    api.slider({ label: 'r_s (bohr)', min: 1, max: 8, step: 0.1, value: st.rs, fmt: (v) => v.toFixed(1), onInput: (v) => { st.rs = v; } });
    api.onStep((n) => { st.step = n; });
    const bez = (p, u) => { const v = 1 - u; return [v * v * v * p[0] + 3 * v * v * u * p[2] + 3 * v * u * u * p[4] + u * u * u * p[6], v * v * v * p[1] + 3 * v * v * u * p[3] + 3 * v * u * u * p[5] + u * u * u * p[7]]; };
    const curve = (a, b) => { const dx = (b[0] - a[0]) * 0.5; return [a[0], a[1], a[0] + dx, a[1], b[0] - dx, b[1], b[0], b[1]]; };
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const z = st.z, su = (1 + z) / 2, sd = (1 - z) / 2;
      const kF = Math.cbrt((9 * Math.PI) / 4) / st.rs, t0 = 0.3 * kF * kF, ex0 = (-3 / (4 * Math.PI)) * kF;
      const Tu = t0 * 0.5 * Math.pow(1 + z, 5 / 3), Td = t0 * 0.5 * Math.pow(1 - z, 5 / 3);
      const Ex = ex0 * 0.5 * (Math.pow(1 + z, 4 / 3) + Math.pow(1 - z, 4 / 3));
      const bx = w * 0.6, bw = w * 0.37, bh = h * 0.125, rows = [0, 1, 2, 3, 4].map((k) => h * (0.08 + 0.18 * k));
      const srcU = [w * 0.12, h * 0.25], srcD = [w * 0.12, h * 0.6], mrg = [w * 0.4, h * 0.8];
      const inp = (k, dy = 0) => [bx, rows[k] + bh / 2 + dy];
      const paths = [
        { p: curve([srcU[0] + 30, srcU[1]], inp(0)), c: col.pos, n: su },
        { p: curve([srcD[0] + 30, srcD[1]], inp(1)), c: col.neg, n: sd },
        { p: curve([srcU[0] + 30, srcU[1]], inp(2, -10)), c: col.pos, n: su },
        { p: curve([srcD[0] + 30, srcD[1]], inp(2, 10)), c: col.neg, n: sd },
        { p: curve([srcU[0] + 30, srcU[1]], mrg), c: col.pos, n: su },
        { p: curve([srcD[0] + 30, srcD[1]], mrg), c: col.neg, n: sd },
        { p: curve(mrg, inp(3)), c: col.violet, n: 1 },
        { p: curve(mrg, inp(4)), c: col.violet, n: 1 },
      ];
      const tt = api.reduceMotion ? 0 : t;
      paths.forEach((P, pi) => {
        ctx.save(); ctx.strokeStyle = DFT.rgba(P.c, 0.18 + 0.3 * P.n); ctx.lineWidth = 1 + 5 * P.n;
        ctx.beginPath(); ctx.moveTo(P.p[0], P.p[1]); ctx.bezierCurveTo(P.p[2], P.p[3], P.p[4], P.p[5], P.p[6], P.p[7]); ctx.stroke(); ctx.restore();
        const K = Math.round(12 * P.n);
        for (let j = 0; j < K; j++) {
          const u = ((j / K) + tt * 0.22 + pi * 0.13) % 1; const q = bez(P.p, u);
          draw.dot(ctx, q[0], q[1], 3.2, P.c, 3);
        }
      });
      // sources
      [[srcU, su, col.pos, 'n↑ = n(1+ζ)/2'], [srcD, sd, col.neg, 'n↓ = n(1−ζ)/2']].forEach(([p, s, cc, lab]) => {
        const r = 8 + 34 * Math.sqrt(s);
        const g = ctx.createRadialGradient(p[0] - r * 0.3, p[1] - r * 0.3, 1, p[0], p[1], r);
        g.addColorStop(0, DFT.rgba('#ffffff', 0.85)); g.addColorStop(0.35, DFT.rgba(cc, 0.9)); g.addColorStop(1, DFT.rgba(cc, 0.15));
        ctx.fillStyle = g; ctx.beginPath(); ctx.arc(p[0], p[1], r, 0, TAU); ctx.fill();
        draw.text(ctx, lab, p[0] - 40, p[1] + r + 22, { size: 14, color: cc });
      });
      // merge node
      ctx.save(); ctx.shadowColor = col.violet; ctx.shadowBlur = 16; ctx.fillStyle = DFT.rgba(col.violet, 0.9);
      ctx.beginPath(); ctx.arc(mrg[0], mrg[1], 15, 0, TAU); ctx.fill(); ctx.restore();
      draw.text(ctx, 'n = n↑ + n↓', mrg[0], mrg[1] + 36, { size: 14, align: 'center', color: col.violet });
      // boxes
      const items = [
        { t: 'T_s[n↑]', v: `${fx(Tu, 3)} Ha`, c: col.pos, g: 1 },
        { t: 'T_s[n↓]', v: `${fx(Td, 3)} Ha`, c: col.neg, g: 1 },
        { t: 'E_xc[n↑, n↓]', v: `x: ${fx(Ex, 3)} Ha`, c: col.fg, g: 1 },
        { t: '∫ v_ext n dr', v: 'n only · ζ-independent', c: col.violet, g: 2 },
        { t: 'E_H[n]', v: 'n only · ζ-independent', c: col.violet, g: 2 },
      ];
      items.forEach((it, k) => {
        const lit = st.step === it.g, dim = st.step > 0 && !lit;
        ctx.save();
        if (lit) { ctx.shadowColor = it.c; ctx.shadowBlur = 18 + 6 * Math.sin(t * 3); }
        rr(ctx, bx, rows[k], bw, bh, 10); ctx.fillStyle = DFT.rgba(DFT.col.ink3, dim ? 0.5 : 0.95); ctx.fill();
        ctx.lineWidth = lit ? 2.5 : 1.2; ctx.strokeStyle = DFT.rgba(it.c === col.fg ? col.fg2 : it.c, dim ? 0.3 : 0.9); ctx.stroke();
        ctx.restore();
        ctx.save(); ctx.globalAlpha = dim ? 0.4 : 1;
        draw.text(ctx, it.t, bx + 16, rows[k] + bh * 0.42, { size: 18, color: it.c === col.fg ? col.fg : it.c, font: 'body', weight: 600 });
        draw.text(ctx, it.v, bx + 16, rows[k] + bh * 0.82, { size: 14, color: col.fg2 });
        ctx.restore();
      });
      api.out(`<span class="tag">n↑/n</span> <b>${su.toFixed(2)}</b> <span class="tag">n↓/n</span> <b>${sd.toFixed(2)}</b> <span class="tag">T_s[n↑]+T_s[n↓]</span> <b>${fx(Tu + Td, 4)} Ha</b> <span class="tag">E_x</span> <b>${fx(Ex, 4)} Ha</b> <span class="tag">(per electron, r<sub>s</sub> = ${st.rs.toFixed(1)})</span>`);
    });
  }

  /* ================================================================== slide 5: LSDA spin scaling */
  function lsdaViz(api) {
    const { col, draw } = api;
    const c = api.canvas();
    hud(api, '', 'uniform electron gas · exchange only');
    const st = { z: 0.5, rs: 4 };
    const fz = (z) => (Math.pow(1 + z, 4 / 3) + Math.pow(1 - z, 4 / 3) - 2) / (Math.pow(2, 4 / 3) - 2);
    const d5 = (z) => 0.5 * (Math.pow(1 + z, 5 / 3) + Math.pow(1 - z, 5 / 3));
    api.slider({ label: 'ζ', min: -1, max: 1, step: 0.01, value: st.z, fmt: (v) => v.toFixed(2), onInput: (v) => { st.z = v; } });
    api.slider({ label: 'r_s (bohr)', min: 1, max: 10, step: 0.05, value: st.rs, fmt: (v) => v.toFixed(2), onInput: (v) => { st.rs = v; } });
    const Z = api.num.linspace(-1, 1, 201);
    const F = Z.map(fz);
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const z = st.z, rs = st.rs;
      const kF = Math.cbrt((9 * Math.PI) / 4) / rs, t0 = 0.3 * kF * kF;
      const exU = (-3 / (4 * Math.PI)) * kF, exP = Math.cbrt(2) * exU;
      const ex = exU + (exP - exU) * fz(z);
      // --- Fermi spheres
      const R0 = Math.min(w * 0.09, h * 0.14), cyS = h * 0.27, tt = api.reduceMotion ? 0 : t;
      [[w * 0.12, Math.cbrt(1 + z), col.pos, 'k_F↑'], [w * 0.33, Math.cbrt(Math.max(0, 1 - z)), col.neg, 'k_F↓']].forEach(([cx, s, cc, lab], k) => {
        const R = R0 * s;
        if (R > 0.5) {
          const g = ctx.createRadialGradient(cx - R * 0.35, cyS - R * 0.35, R * 0.05, cx, cyS, R);
          g.addColorStop(0, DFT.rgba('#ffffff', 0.55)); g.addColorStop(0.4, DFT.rgba(cc, 0.55)); g.addColorStop(1, DFT.rgba(cc, 0.08));
          ctx.fillStyle = g; ctx.beginPath(); ctx.arc(cx, cyS, R, 0, TAU); ctx.fill();
          ctx.strokeStyle = DFT.rgba(cc, 0.45); ctx.lineWidth = 1;
          for (let j = 0; j < 4; j++) { const ph = ((j / 4) * Math.PI + tt * 0.6 * (k ? -1 : 1)) % Math.PI; ctx.beginPath(); ctx.ellipse(cx, cyS, Math.abs(Math.cos(ph)) * R, R, 0, 0, TAU); ctx.stroke(); }
          ctx.beginPath(); ctx.ellipse(cx, cyS, R, R * 0.28, 0, 0, TAU); ctx.stroke();
        } else { draw.text(ctx, 'empty', cx, cyS + 5, { size: 14, align: 'center', color: col.muted }); }
        draw.text(ctx, `${lab} = k_F(1${k ? '−' : '+'}ζ)^⅓`, cx, cyS + R0 * 1.26 + 26, { size: 13, align: 'center', color: cc });
        draw.text(ctx, `= ${(s).toFixed(3)} k_F`, cx, cyS + R0 * 1.26 + 44, { size: 13, align: 'center', color: cc });
      });
      draw.text(ctx, 'spin-resolved Fermi spheres (volume ∝ n_σ)', w * 0.225, 46, { size: 13, align: 'center', color: col.muted });
      // --- f(zeta)
      const B = { x: w * 0.56, y: 58, w: w * 0.4, h: h * 0.36 };
      const ax = draw.axes(ctx, B, { xmin: -1, xmax: 1, ymin: 0, ymax: 1, xticks: [-1, -0.5, 0, 0.5, 1], yticks: [0, 0.5, 1], xlabel: 'ζ', ylabel: 'f(ζ)' });
      draw.path(ctx, Z, F, ax, { color: col.violet, width: 2.5, fill: DFT.rgba(col.violet, 0.1), base: 0 });
      draw.dot(ctx, ax.sx(z), ax.sy(fz(z)), 6, col.violet, 3);
      // --- energies vs zeta (relative to zeta = 0), mHa
      const dT = Z.map((q) => 1000 * t0 * (d5(q) - 1)), dX = Z.map((q) => 1000 * (exP - exU) * fz(q)), dS = Z.map((q, i) => dT[i] + dX[i]);
      let lo = 0, hi = 0; for (let i = 0; i < Z.length; i++) { lo = Math.min(lo, dT[i], dX[i], dS[i]); hi = Math.max(hi, dT[i], dX[i], dS[i]); }
      const pad = 0.1 * (hi - lo || 1);
      const Cb = { x: 80, y: h * 0.56, w: w - 120, h: h * 0.34 };
      const ax2 = draw.axes(ctx, Cb, { xmin: -1, xmax: 1, ymin: lo - pad, ymax: hi + pad, xticks: [-1, -0.5, 0, 0.5, 1], yticks: 5, xlabel: 'ζ', ylabel: 'energy per electron relative to ζ = 0 (mHa)' });
      draw.path(ctx, Z, dT, ax2, { color: col.pos, width: 2.2, dash: [6, 5] });
      draw.path(ctx, Z, dX, ax2, { color: col.neg, width: 2.2, dash: [6, 5] });
      draw.path(ctx, Z, dS, ax2, { color: col.fg, width: 3 });
      let imin = 0; for (let i = 1; i < Z.length; i++) if (dS[i] < dS[imin] - 1e-12) imin = i;
      draw.dot(ctx, ax2.sx(Z[imin]), ax2.sy(dS[imin]), 5, col.ok, 3);
      const iz = Math.round((z + 1) * 100);
      draw.dot(ctx, ax2.sx(z), ax2.sy(dS[iz]), 6, col.fg, 3);
      ctx.save(); ctx.strokeStyle = DFT.rgba(col.fg2, 0.4); ctx.setLineDash([3, 4]); ctx.beginPath(); ctx.moveTo(ax2.sx(z), Cb.y); ctx.lineTo(ax2.sx(z), Cb.y + Cb.h); ctx.stroke(); ctx.restore();
      legend(ctx, Cb.x, h - 16, [{ c: col.pos, t: 'Δt_s', dash: [6, 5] }, { c: col.neg, t: 'Δε_x', dash: [6, 5] }, { c: col.fg, t: 'Δt_s + Δε_x' }, { c: col.ok, t: 'minimum' }]);
      const ferro = Math.abs(Z[imin]) > 0.5;
      api.out(`<span class="tag">f(ζ)</span> <b>${fz(z).toFixed(3)}</b> <span class="tag">ε<sub>x</sub><sup>U</sup></span> <b>${fx(exU, 4)}</b> <span class="tag">ε<sub>x</sub>(n,ζ)</span> <b>${fx(ex, 4)} Ha</b> <span class="tag">exchange-only ground state</span> <b style="color:var(--${ferro ? 'pos' : 'neg'})">${ferro ? 'ferromagnetic (ζ = ±1)' : 'paramagnetic (ζ = 0)'}</b> <span class="tag">r<sub>s</sub>* = 5.45</span>`);
    });
  }

  /* ================================================================== slide 6: coupled SCF for two spin Hamiltonians */
  function scfViz(api) {
    const { col, draw, num } = api;
    const c = api.canvas();
    hud(api, '', '1D model · soft-Coulomb Hartree · LSDA-form exchange');
    const X = num.linspace(-8, 8, 161), NX = X.length, hx = X[1] - X[0];
    const vext = X.map((x) => 0.5 * 0.25 * x * x);
    const W = new Float64Array(NX * NX);
    for (let i = 0; i < NX; i++) for (let j = 0; j < NX; j++) W[i * NX + j] = 1 / Math.sqrt((X[i] - X[j]) * (X[i] - X[j]) + 1);
    const occs = { '2-1': [2, 1], '2-2': [2, 2], '3-1': [3, 1] };
    const st = { occ: '2-1', alpha: 0.3, it: 0, res: [], nin: null, nout: null, eps: [0, 0], conv: false, clock: 0, ang: 0, lastIt: -1 };
    const cx3 = Math.cbrt(6 / Math.PI);
    function solveSpin(nIn, Ns) {
      const n = new Float64Array(NX); for (let i = 0; i < NX; i++) n[i] = nIn[0][i] + nIn[1][i];
      const vH = new Float64Array(NX);
      for (let i = 0; i < NX; i++) { let s = 0; for (let j = 0; j < NX; j++) s += W[i * NX + j] * n[j]; vH[i] = s * hx; }
      const out = [], eps = [];
      for (let sp = 0; sp < 2; sp++) {
        const k = Ns[sp], ns = new Float64Array(NX);
        if (k > 0) {
          const v = new Float64Array(NX);
          for (let i = 0; i < NX; i++) v[i] = vext[i] + vH[i] - cx3 * Math.cbrt(Math.max(0, nIn[sp][i]));
          const r = num.schrodinger1D(X, v, k);
          for (let o = 0; o < k; o++) { const p = r.psi[o]; for (let i = 0; i < NX; i++) ns[i] += p[i] * p[i]; }
          eps.push(r.E[k - 1]);
        } else eps.push(NaN);
        out.push(ns);
      }
      return { out, eps };
    }
    function restart() {
      const Ns = occs[st.occ];
      const r = num.schrodinger1D(X, vext, 3);
      st.nin = [0, 1].map((sp) => { const n = new Float64Array(NX); for (let o = 0; o < Ns[sp]; o++) { const p = r.psi[o]; for (let i = 0; i < NX; i++) n[i] += p[i] * p[i]; } return n; });
      st.nout = st.nin.map((a) => Float64Array.from(a));
      st.it = 0; st.res = []; st.conv = false; st.clock = 0; st.lastIt = -1;
    }
    function iterate() {
      const Ns = occs[st.occ];
      const r = solveSpin(st.nin, Ns);
      let res = 0; for (let sp = 0; sp < 2; sp++) for (let i = 0; i < NX; i++) res += Math.abs(r.out[sp][i] - st.nin[sp][i]) * hx;
      st.nout = r.out; st.eps = r.eps; st.res.push(Math.max(res, 1e-16)); st.it++;
      for (let sp = 0; sp < 2; sp++) for (let i = 0; i < NX; i++) st.nin[sp][i] = (1 - st.alpha) * st.nin[sp][i] + st.alpha * r.out[sp][i];
      if (res < 1e-7 || st.it >= 120) st.conv = true;
    }
    api.seg({ label: 'N↑, N↓', options: [{ value: '2-1', label: '2, 1' }, { value: '2-2', label: '2, 2' }, { value: '3-1', label: '3, 1' }], value: st.occ, onChange: (v) => { st.occ = v; restart(); } });
    api.slider({ label: 'mixing α', min: 0.05, max: 1, step: 0.05, value: st.alpha, fmt: (v) => v.toFixed(2), onInput: (v) => { st.alpha = v; } });
    api.button('Restart SCF', () => restart(), { primary: true });
    restart();
    function gear(ctx, x, y, R, teeth, ang, cc, label) {
      ctx.save(); ctx.translate(x, y); ctx.rotate(ang);
      ctx.beginPath();
      for (let k = 0; k < teeth * 2; k++) {
        const a0 = (k / (teeth * 2)) * TAU, a1 = ((k + 1) / (teeth * 2)) * TAU, rr0 = k % 2 ? R * 0.84 : R;
        ctx.lineTo(Math.cos(a0 + 0.04) * rr0, Math.sin(a0 + 0.04) * rr0); ctx.lineTo(Math.cos(a1 - 0.04) * rr0, Math.sin(a1 - 0.04) * rr0);
      }
      ctx.closePath();
      const g = ctx.createRadialGradient(0, 0, R * 0.2, 0, 0, R);
      g.addColorStop(0, DFT.rgba(cc, 0.12)); g.addColorStop(1, DFT.rgba(cc, 0.38));
      ctx.fillStyle = g; ctx.fill(); ctx.strokeStyle = cc; ctx.lineWidth = 2; ctx.stroke();
      ctx.beginPath(); ctx.arc(0, 0, R * 0.55, 0, TAU); ctx.strokeStyle = DFT.rgba(cc, 0.5); ctx.lineWidth = 1; ctx.stroke();
      ctx.restore();
      draw.text(ctx, label, x, y + 6, { size: 17, align: 'center', color: col.fg, font: 'body', weight: 600 });
    }
    api.raf((t, dt) => {
      const period = api.reduceMotion ? 0.9 : 0.32;
      if (!st.conv) { st.clock += dt; if (st.clock >= period) { st.clock = 0; iterate(); } }
      const r = st.res.length ? st.res[st.res.length - 1] : 1;
      const speed = st.conv ? 0 : clamp((Math.log10(r) + 7.5) / 6, 0.05, 1) * 2.6;
      st.ang += speed * dt;
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const gy = h * 0.22, Rg = h * 0.12;
      const pU = [w * 0.2, gy], pD = [w * 0.8, gy], pN = [w * 0.5, gy - 6];
      // links: n_sigma out -> n ; v_H[n] back
      const ph = st.conv ? -1 : st.clock / period;
      [[pU, col.pos], [pD, col.neg]].forEach(([p, cc]) => {
        ctx.save(); ctx.strokeStyle = DFT.rgba(cc, 0.35); ctx.lineWidth = 2; ctx.setLineDash([6, 6]);
        ctx.beginPath(); ctx.moveTo(p[0], p[1] - Rg * 0.5); ctx.quadraticCurveTo((p[0] + pN[0]) / 2, gy - Rg * 1.45, pN[0], pN[1] - Rg * 0.75); ctx.stroke();
        ctx.strokeStyle = DFT.rgba(col.violet, 0.35);
        ctx.beginPath(); ctx.moveTo(pN[0], pN[1] + Rg * 0.75); ctx.quadraticCurveTo((p[0] + pN[0]) / 2, gy + Rg * 1.45, p[0], p[1] + Rg * 0.5); ctx.stroke();
        ctx.restore();
        if (ph >= 0) {
          const u = ph < 0.5 ? ph * 2 : (ph - 0.5) * 2;
          const q = (a, b, cpt, s) => [(1 - s) * (1 - s) * a[0] + 2 * (1 - s) * s * cpt[0] + s * s * b[0], (1 - s) * (1 - s) * a[1] + 2 * (1 - s) * s * cpt[1] + s * s * b[1]];
          const pt = ph < 0.5 ? q([p[0], p[1] - Rg * 0.5], [pN[0], pN[1] - Rg * 0.75], [(p[0] + pN[0]) / 2, gy - Rg * 1.45], u)
            : q([pN[0], pN[1] + Rg * 0.75], [p[0], p[1] + Rg * 0.5], [(p[0] + pN[0]) / 2, gy + Rg * 1.45], u);
          draw.dot(ctx, pt[0], pt[1], 5, ph < 0.5 ? cc : col.violet, 4);
        }
      });
      draw.text(ctx, 'n↑ out', w * 0.32, gy - Rg * 1.2, { size: 13, color: col.pos, align: 'center' });
      draw.text(ctx, 'n↓ out', w * 0.68, gy - Rg * 1.2, { size: 13, color: col.neg, align: 'center' });
      draw.text(ctx, 'v_H[n], n → both', w * 0.5, gy + Rg * 1.35, { size: 13, color: col.violet, align: 'center' });
      gear(ctx, pU[0], pU[1], Rg, 12, st.ang, col.pos, 'ĥ↑');
      gear(ctx, pD[0], pD[1], Rg, 12, -st.ang, col.neg, 'ĥ↓');
      gear(ctx, pN[0], pN[1], Rg * 0.68, 9, -st.ang * 1.6, col.violet, 'n');
      // densities
      const P = { x: 70, y: h * 0.5, w: w * 0.52 - 90, h: h * 0.38 };
      let ym = 0; for (let i = 0; i < NX; i++) ym = Math.max(ym, st.nin[0][i], st.nin[1][i]);
      ym = Math.max(0.05, ym * 1.15);
      const ax = draw.axes(ctx, P, { xmin: -7, xmax: 7, ymin: -ym, ymax: ym, xticks: 5, yticks: 4, xlabel: 'x', ylabel: 'n↑ (up), n↓ (mirrored)', fmtY: (v) => String(+Math.abs(v).toPrecision(2)) });
      const nd = st.nin[1].map((v) => -v);
      draw.path(ctx, X, st.nin[0], ax, { color: col.pos, fill: DFT.rgba(col.pos, 0.2), base: 0 });
      draw.path(ctx, X, nd, ax, { color: col.neg, fill: DFT.rgba(col.neg, 0.2), base: 0 });
      // residual
      const Rb = { x: w * 0.6 + 20, y: h * 0.5, w: w * 0.4 - 50, h: h * 0.38 };
      const nIt = Math.max(10, st.res.length);
      const ax2 = draw.axes(ctx, Rb, { xmin: 0, xmax: nIt, ymin: 1e-8, ymax: 10, logY: true, xticks: 4, xlabel: 'SCF iteration', ylabel: 'Σσ ∫|n_σ^out − n_σ^in| dx' });
      ctx.save(); ctx.strokeStyle = col.ok; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(Rb.x, ax2.sy(1e-7)); ctx.lineTo(Rb.x + Rb.w, ax2.sy(1e-7)); ctx.stroke(); ctx.restore();
      draw.path(ctx, st.res.map((_, i) => i + 1), st.res, ax2, { color: st.conv ? col.ok : col.hot, width: 2.2 });
      if (st.res.length) draw.dot(ctx, ax2.sx(st.res.length), ax2.sy(st.res[st.res.length - 1]), 4, st.conv ? col.ok : col.hot, 3);
      let M = 0; for (let i = 0; i < NX; i++) M += (st.nin[0][i] - st.nin[1][i]) * hx;
      const ep = (v) => (isFinite(v) ? fx(v, 4) : '—');
      api.out(`<span class="tag">iteration</span> <b>${st.it}</b> <span class="tag">ε<sub>HOMO</sub>↑</span> <b>${ep(st.eps[0])}</b> <span class="tag">ε<sub>HOMO</sub>↓</span> <b>${ep(st.eps[1])} Ha</b> <span class="tag">residual</span> <b>${r.toExponential(1)}</b> <span class="tag">M</span> <b>${fx(M, 3)}</b> ${st.conv ? (r < 1e-7 ? '<b style="color:var(--ok)">self-consistent ✓</b>' : '<b style="color:var(--hot)">not converged — lower α</b>') : ''}`);
    });
  }

  DFT.chapter({
    n: 10,
    title: 'Spin-Polarized DFT Calculations',
    outline: ['Restricted closed-shell', 'Paired & unpaired electrons', 'Unrestricted spin-polarized', 'Kohn–Sham energy functional', 'Kohn–Sham Hamiltonian'],
    slides: [
      {
        title: 'Restricted closed-shell',
        html: String.raw`<ul>
<li>So far DFT was done <em>without explicit spin</em>: it makes calculations faster.</li>
<li>Each state holds two electrons, <span class="pos">one ↑</span> and <span class="neg">one ↓</span>, in the <b>same spatial orbital</b>: “restricted closed-shell” or non-spin-polarized.</li>
</ul>
<div class="eq"><div class="eq-label">spin orbital = spatial orbital × spin function</div>\[ \chi_{i\sigma}(\vr,s)=\phi_i(\vr)\,\sigma(s),\qquad \sigma\in\{\alpha{=}{\uparrow},\,\beta{=}{\downarrow}\} \]</div>
<div class="eq">\[ \phi_i^{\uparrow}=\phi_i^{\downarrow}\equiv\phi_i\;\Rightarrow\; n(\vr)=2\sum_{i=1}^{N/2}|\phi_i(\vr)|^2 \]</div>
<p><small>Try an odd <b>N</b>: one electron has no partner, which the closed-shell form cannot represent. Toggle to the unrestricted scheme to see the ladders split.</small></p>`,
        viz: (api) => levelsViz(api, 'R'),
      },
      {
        title: 'Paired and unpaired electrons',
        html: String.raw`<ul>
<li>When spin matters (nonzero total spin) it must be included, e.g. <em>magnetic materials</em> with states holding only one electron.</li>
<li>Unpaired spins can order in many ways: ferro-, antiferromagnetic, or disordered.</li>
</ul>
<div class="eq"><div class="eq-label">model Hamiltonian (Heisenberg → Ising limit)</div>\[ H=-J\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j\;\to\;-J\sum_{\langle ij\rangle}S_iS_j,\quad S_i=\pm1 \]</div>
<div class="eq">\[ m=\frac1N\sum_i S_i,\qquad m_s=\frac1N\sum_i(-1)^{i_x+i_y}S_i \]</div>
<div class="callout">The average electron spin per atom is the <b>magnetic moment</b>.</div>
<small class="cite">Sholl &amp; Steckel, DFT: A Practical Introduction (Wiley). T in units of |J|/k_B.</small>`,
        viz: isingViz,
      },
      {
        title: 'Unrestricted spin-polarized',
        html: String.raw`<ul>
<li>Restricted closed-shell calculations cannot describe <b>unpaired</b> electrons.</li>
<li>Unrestricted (spin-polarized) DFT: ↑ and ↓ spin orbitals are free to have <em>different spatial orbitals</em>.</li>
</ul>
<div class="eq">\[ \chi_{i\sigma}(\vr,s)=\phi_i^{\sigma}(\vr)\,\sigma(s),\qquad \phi_i^{\uparrow}\neq\phi_i^{\downarrow} \]</div>
<div class="eq">\[ n=n_\uparrow+n_\downarrow,\quad n_\sigma=\sum_{i=1}^{N_\sigma}|\phi_i^\sigma|^2 \]
\[ m=n_\uparrow-n_\downarrow,\qquad \zeta=\frac{m}{n}\in[-1,1] \]</div>
<p><small>Model: ↑ electrons feel an exchange shift −Δ/2, ↓ electrons +Δ/2; levels fill by aufbau across both ladders, so large Δ flips spins and raises M.</small></p>`,
        viz: (api) => levelsViz(api, 'U'),
      },
      {
        title: 'Kohn–Sham energy functional',
        html: String.raw`<div class="eq">\[ \begin{aligned} E[n_\uparrow,n_\downarrow]&=T_s[n_\uparrow]+T_s[n_\downarrow]+\int v_{\text{ext}}\,n\,\dd\vr\\ &\quad+E_H[n]+E\xc[n_\uparrow,n_\downarrow]\end{aligned} \]</div>
<div class="eq">\[ T_s[n_\sigma]=\sum_{i=1}^{N_\sigma}\bra{\phi_i^\sigma}-\tfrac12\nabla^2\ket{\phi_i^\sigma},\qquad n=n_\uparrow+n_\downarrow \]</div>
<ul>
<li class="step">Kinetic and xc functionals are <span class="pos">separated for each spin</span> state.</li>
<li class="step">Hartree and external energies are evaluated from the <span class="violet">total density</span>.</li>
</ul>
<small>Box values: uniform electron gas, T<sub>s</sub>[n<sub>σ</sub>] = (3/10)k<sub>F</sub>² (1±ζ)<sup>5/3</sup>/2 per electron. Press → to highlight each group.</small>`,
        viz: functionalViz,
      },
      {
        title: 'LSDA: spin scaling',
        html: String.raw`<p>The xc energy needs both spin densities. In the local spin-density approximation:</p>
<div class="eq">\[ E\xc^{\text{LSDA}}=\int n\,\varepsilon\xc(n,\zeta)\,\dd\vr \]</div>
<div class="eq">\[ \varepsilon_x(n,\zeta)=\varepsilon_x^{U}+\big[\varepsilon_x^{P}-\varepsilon_x^{U}\big]f(\zeta) \]
\[ f(\zeta)=\frac{(1+\zeta)^{4/3}+(1-\zeta)^{4/3}-2}{2^{4/3}-2} \]
\[ \varepsilon_x^{U}=-\tfrac34\Big(\tfrac{3n}{\pi}\Big)^{1/3},\qquad \varepsilon_x^{P}=2^{1/3}\varepsilon_x^{U} \]</div>
<small>U: unpolarized (ζ = 0), P: fully polarized (ζ = 1). Exchange favours polarization, kinetic energy opposes it; exchange-only, the gas turns ferromagnetic for r<sub>s</sub> &gt; 5.45 (Bloch). Correlation pushes this to far lower densities.</small>`,
        viz: lsdaViz,
      },
      {
        title: 'Kohn–Sham Hamiltonian',
        html: String.raw`<ul>
<li>Each spin state gets its own Kohn–Sham Hamiltonian.</li>
<li>Both depend on the <b>total</b> density through the Hartree potential, so they are <em>coupled</em> and solved together by SCF.</li>
</ul>
<div class="eq">\[ \hat h^{\sigma}\phi_i^{\sigma}=\varepsilon_i^{\sigma}\phi_i^{\sigma},\qquad \sigma={\uparrow},{\downarrow} \]
\[ \hat h^{\sigma}=-\tfrac12\nabla^2+v_{\text{ext}}+v_H[n]+v\xc^{\sigma}[n_\uparrow,n_\downarrow] \]</div>
<div class="eq">\[ v\xc^{\sigma}=\frac{\delta E\xc}{\delta n_\sigma},\qquad n_\sigma\leftarrow(1-\alpha)\,n_\sigma^{\text{in}}+\alpha\,n_\sigma^{\text{out}} \]</div>
<small>1D model: v<sub>ext</sub> = ½ω²x² (ω = 0.5), soft-Coulomb Hartree, v<sub>x</sub><sup>σ</sup> = −(6n<sub>σ</sub>/π)<sup>1/3</sup>. Gears turn while the residual is large and stop at self-consistency.</small>`,
        viz: scfViz,
      },
    ],
  });
})();
