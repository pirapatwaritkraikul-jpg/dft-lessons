/* DFT Lecture — presentation engine
 * Chapters register with DFT.chapter({...}); the engine builds slides, scales the
 * 1600x900 stage, runs exactly one live visualization at a time and tears it down
 * when the slide is left. See README section at the bottom of this file for the API. */
(function () {
  'use strict';
  const DFT = (window.DFT = window.DFT || {});
  DFT.W = 1600; DFT.H = 900; DFT.scale = 1;
  const chapters = [];
  const slides = [];        // flat list: {el, def, chapter, idx, typeset, steps, stepAt}
  let cur = -1;
  let live = null;          // {cleanups:[], rafs:Set, stepFns:[]}
  let reduceMotion = false;
  try { reduceMotion = matchMedia('(prefers-reduced-motion: reduce)').matches; } catch (e) {}
  DFT.reduceMotion = reduceMotion;

  /* ------------------------------------------------------------------ colours */
  // Figures are always drawn on a dark "instrument screen" (in the slide deck and inside the lesson
  // pages' figure cards, whatever the page theme), so their palette is fixed here rather than read from the page.
  DFT.col = {
    ink: '#0a0f1e', ink2: '#0f1628', ink3: '#16203a',
    line: '#24304d', line2: '#33426a',
    fg: '#e9edf7', fg2: '#b6c0d9', muted: '#7c89a8',
    pos: '#ffb347', neg: '#3fd0c9', hot: '#ff5d7a',
    ok: '#7ee08a', violet: '#a48bff',
  };
  DFT.rgba = function (hex, a) {
    const h = hex.replace('#', '');
    const n = parseInt(h.length === 3 ? h.split('').map((c) => c + c).join('') : h, 16);
    return `rgba(${(n >> 16) & 255},${(n >> 8) & 255},${n & 255},${a})`;
  };
  const lerp = (a, b, t) => a + (b - a) * t;
  function rampFn(stops) {
    return function (t) {
      t = Math.max(0, Math.min(1, t));
      for (let i = 1; i < stops.length; i++) {
        if (t <= stops[i][0]) {
          const a = stops[i - 1], b = stops[i], u = (t - a[0]) / (b[0] - a[0] || 1);
          return [lerp(a[1], b[1], u) | 0, lerp(a[2], b[2], u) | 0, lerp(a[3], b[3], u) | 0];
        }
      }
      const l = stops[stops.length - 1]; return [l[1], l[2], l[3]];
    };
  }
  DFT.cmap = {
    // 0 → ink, 1 → near white through teal and amber: an "electron density" ramp
    density: rampFn([[0, 10, 15, 30], [0.25, 22, 70, 98], [0.5, 46, 160, 160], [0.75, 255, 170, 70], [1, 255, 245, 220]]),
    // −1 teal … 0 ink … +1 amber: wavefunction phase
    phase: (v) => (v >= 0 ? rampFn([[0, 10, 15, 30], [0.55, 150, 95, 40], [1, 255, 190, 100]])(v) : rampFn([[0, 10, 15, 30], [0.55, 30, 110, 115], [1, 90, 230, 220]])(-v)),
  };

  /* ------------------------------------------------------------------ numerics */
  const num = (DFT.num = {});
  num.linspace = (a, b, n) => { const o = new Float64Array(n); for (let i = 0; i < n; i++) o[i] = a + ((b - a) * i) / (n - 1); return o; };
  num.trapz = (y, dx) => { let s = 0; for (let i = 0; i < y.length; i++) s += y[i]; return (s - 0.5 * (y[0] + y[y.length - 1])) * dx; };
  num.rng = function (seed) { // mulberry32
    let a = seed >>> 0 || 1;
    const r = () => { a |= 0; a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    r.gauss = () => { let u = 0, v = 0; while (u === 0) u = r(); while (v === 0) v = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
    return r;
  };
  /** Lowest k eigenpairs of a real symmetric tridiagonal matrix (diag d[n], off-diagonal e[n-1]).
   *  Sturm bisection + inverse iteration. Returns {values:Float64Array(k), vectors:[Float64Array(n)] (unit 2-norm)} */
  num.tridiagLowest = function (d, e, k) {
    const n = d.length; k = Math.min(k, n);
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < n; i++) {
      const r = (i > 0 ? Math.abs(e[i - 1]) : 0) + (i < n - 1 ? Math.abs(e[i]) : 0);
      lo = Math.min(lo, d[i] - r); hi = Math.max(hi, d[i] + r);
    }
    const count = (x) => { let c = 0, q = d[0] - x; if (q < 0) c++; for (let i = 1; i < n; i++) { if (q === 0) q = 1e-300; q = d[i] - x - (e[i - 1] * e[i - 1]) / q; if (q < 0) c++; } return c; };
    const values = new Float64Array(k);
    for (let j = 0; j < k; j++) {
      let a = lo, b = hi;
      for (let it = 0; it < 100 && b - a > 1e-13 * Math.max(1, Math.abs(a) + Math.abs(b)); it++) { const m = 0.5 * (a + b); if (count(m) > j) b = m; else a = m; }
      values[j] = 0.5 * (a + b);
    }
    const vectors = [];
    const sub = new Float64Array(n), dia = new Float64Array(n), sup = new Float64Array(n), cp = new Float64Array(n), dp = new Float64Array(n);
    for (let j = 0; j < k; j++) {
      const shift = values[j] + 1e-10 * Math.max(1, Math.abs(values[j]));
      let v = new Float64Array(n); for (let i = 0; i < n; i++) v[i] = 1 + 0.01 * Math.sin(1.7 * i + j);
      for (let it = 0; it < 4; it++) {
        for (let i = 0; i < n; i++) { dia[i] = d[i] - shift; sub[i] = i > 0 ? e[i - 1] : 0; sup[i] = i < n - 1 ? e[i] : 0; }
        // Thomas algorithm
        cp[0] = sup[0] / (dia[0] || 1e-300); dp[0] = v[0] / (dia[0] || 1e-300);
        for (let i = 1; i < n; i++) { let m = dia[i] - sub[i] * cp[i - 1]; if (m === 0) m = 1e-300; cp[i] = sup[i] / m; dp[i] = (v[i] - sub[i] * dp[i - 1]) / m; }
        const y = new Float64Array(n); y[n - 1] = dp[n - 1];
        for (let i = n - 2; i >= 0; i--) y[i] = dp[i] - cp[i] * y[i + 1];
        for (const u of vectors) { let s = 0; for (let i = 0; i < n; i++) s += u[i] * y[i]; for (let i = 0; i < n; i++) y[i] -= s * u[i]; }
        let nn = 0; for (let i = 0; i < n; i++) nn += y[i] * y[i]; nn = Math.sqrt(nn) || 1;
        for (let i = 0; i < n; i++) y[i] /= nn; v = y;
      }
      // fix sign: make the largest lobe positive for stable pictures
      let mi = 0; for (let i = 1; i < n; i++) if (Math.abs(v[i]) > Math.abs(v[mi])) mi = i;
      if (v[mi] < 0) for (let i = 0; i < n; i++) v[i] = -v[i];
      vectors.push(v);
    }
    return { values, vectors };
  };
  /** 1D Schrödinger, ħ = m = 1 (atomic units): [-½ d²/dx² + V(x)] ψ = E ψ on uniform grid x with ψ=0 at both ends.
   *  Returns {E:Float64Array(k), psi:[Float64Array] normalised so that ∫|ψ|² dx = 1}. */
  num.schrodinger1D = function (x, V, k) {
    const n = x.length, h = x[1] - x[0], t = 1 / (2 * h * h);
    const d = new Float64Array(n), e = new Float64Array(n - 1);
    for (let i = 0; i < n; i++) d[i] = 2 * t + V[i];
    for (let i = 0; i < n - 1; i++) e[i] = -t;
    const r = num.tridiagLowest(d, e, k), s = 1 / Math.sqrt(h);
    r.vectors.forEach((v) => { for (let i = 0; i < n; i++) v[i] *= s; });
    return { E: r.values, psi: r.vectors };
  };
  /** Dense real-symmetric eigen-decomposition (cyclic Jacobi). A: array of arrays (n ≤ ~80). Returns ascending {values, vectors (columns as arrays)} */
  num.symEig = function (A) {
    const n = A.length, a = A.map((r) => Float64Array.from(r)), v = [];
    for (let i = 0; i < n; i++) { v.push(new Float64Array(n)); v[i][i] = 1; }
    for (let sweep = 0; sweep < 60; sweep++) {
      let off = 0; for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
      if (off < 1e-22) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        if (Math.abs(a[p][q]) < 1e-300) continue;
        const th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) { const akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
        for (let k = 0; k < n; k++) { const apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
        for (let k = 0; k < n; k++) { const vkp = v[k][p], vkq = v[k][q]; v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq; }
      }
    }
    const idx = [...Array(n).keys()].sort((i, j) => a[i][i] - a[j][j]);
    return { values: idx.map((i) => a[i][i]), vectors: idx.map((i) => Float64Array.from(v.map((row) => row[i]))) };
  };

  /* ------------------------------------------------------------------ drawing */
  const draw = (DFT.draw = {});
  // Lecturer's choice: Times New Roman everywhere (STIX Two Text as the web fallback where Times is not installed).
  // Times sets smaller than the sans faces it replaced, so canvas text is scaled up a little.
  const SERIF = '"Times New Roman", "STIX Two Text", Times, serif';
  const FONTS = { mono: SERIF, body: SERIF, display: SERIF };
  draw.font = (size = 14, kind = 'mono', weight = 400) => `${weight >= 500 ? 700 : 400} ${Math.round(size * 1.15)}px ${FONTS[kind] || SERIF}`;
  draw.text = function (ctx, s, x, y, o = {}) {
    ctx.save(); ctx.font = draw.font(o.size || 14, o.font || 'mono', o.weight || 400);
    ctx.fillStyle = o.color || DFT.col.fg2; ctx.textAlign = o.align || 'left'; ctx.textBaseline = o.baseline || 'alphabetic';
    if (o.rotate) { ctx.translate(x, y); ctx.rotate(o.rotate); ctx.fillText(s, 0, 0); } else ctx.fillText(s, x, y);
    ctx.restore();
  };
  function niceTicks(a, b, count) {
    const span = b - a; if (!(span > 0)) return [a];
    const raw = span / Math.max(1, count), mag = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / mag;
    const step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * mag, out = [];
    for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + 1e-9 * step; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return out;
  }
  draw.niceTicks = niceTicks;
  const fmtTick = (v) => { const a = Math.abs(v); if (a === 0) return '0'; if (a >= 1e4 || a < 1e-3) return v.toExponential(0); return String(+v.toPrecision(4)); };
  /** axes(ctx, box{x,y,w,h}, opts) → {sx, sy, ix, iy, box}. opts: xmin,xmax,ymin,ymax,xticks,yticks (arrays or counts),
   *  xlabel,ylabel,grid(bool),fmtX,fmtY,logY(bool),noFrame */
  draw.axes = function (ctx, box, o) {
    const { x, y, w, h } = box;
    const ly = !!o.logY, ymin = ly ? Math.log10(o.ymin) : o.ymin, ymax = ly ? Math.log10(o.ymax) : o.ymax;
    const sx = (v) => x + ((v - o.xmin) / (o.xmax - o.xmin)) * w;
    const sy = (v) => y + h - (((ly ? Math.log10(Math.max(v, 1e-300)) : v) - ymin) / (ymax - ymin)) * h;
    const ix = (px) => o.xmin + ((px - x) / w) * (o.xmax - o.xmin);
    const iy = (py) => { const t = ymin + ((y + h - py) / h) * (ymax - ymin); return ly ? Math.pow(10, t) : t; };
    const xt = Array.isArray(o.xticks) ? o.xticks : niceTicks(o.xmin, o.xmax, o.xticks || 6);
    let yt;
    if (Array.isArray(o.yticks)) yt = o.yticks;
    else if (ly) { yt = []; for (let p = Math.ceil(ymin); p <= Math.floor(ymax); p++) yt.push(Math.pow(10, p)); }
    else yt = niceTicks(o.ymin, o.ymax, o.yticks || 5);
    ctx.save();
    ctx.lineWidth = 1;
    if (o.grid !== false) {
      ctx.strokeStyle = DFT.rgba(DFT.col.line, 0.6);
      ctx.beginPath();
      yt.forEach((v) => { const p = Math.round(sy(v)) + 0.5; ctx.moveTo(x, p); ctx.lineTo(x + w, p); });
      ctx.stroke();
    }
    ctx.strokeStyle = DFT.col.line2;
    if (!o.noFrame) { ctx.beginPath(); ctx.moveTo(x + 0.5, y); ctx.lineTo(x + 0.5, y + h + 0.5); ctx.lineTo(x + w, y + h + 0.5); ctx.stroke(); }
    const fx = o.fmtX || fmtTick, fy = o.fmtY || (ly ? (v) => '1e' + Math.round(Math.log10(v)) : fmtTick);
    ctx.font = draw.font(13); ctx.fillStyle = DFT.col.muted;
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    xt.forEach((v) => { const p = sx(v); if (p < x - 1 || p > x + w + 1) return; ctx.fillText(fx(v), p, y + h + 7); ctx.beginPath(); ctx.moveTo(p, y + h); ctx.lineTo(p, y + h + 4); ctx.stroke(); });
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    yt.forEach((v) => { const p = sy(v); if (p < y - 1 || p > y + h + 1) return; ctx.fillText(fy(v), x - 8, p); });
    if (o.xlabel) { ctx.textAlign = 'right'; ctx.textBaseline = 'top'; ctx.fillStyle = DFT.col.fg2; ctx.fillText(o.xlabel, x + w, y + h + 26); }
    if (o.ylabel) { ctx.textAlign = 'left'; ctx.textBaseline = 'bottom'; ctx.fillStyle = DFT.col.fg2; ctx.fillText(o.ylabel, x - 4, y - 10); }
    ctx.restore();
    return { sx, sy, ix, iy, box, o };
  };
  /** path(ctx, xs, ys, ax, {color,width,dash,fill,alpha,base}) — draws y(x) through axis mapping; fill = colour to fill down to `base` (default ymin) */
  draw.path = function (ctx, xs, ys, ax, o = {}) {
    const n = Math.min(xs.length, ys.length); if (n < 2) return;
    ctx.save();
    ctx.beginPath();
    for (let i = 0; i < n; i++) { const px = ax.sx(xs[i]), py = ax.sy(ys[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
    if (o.fill) {
      const b = ax.sy(o.base != null ? o.base : ax.o.logY ? ax.o.ymin : Math.max(ax.o.ymin, Math.min(ax.o.ymax, 0)));
      ctx.lineTo(ax.sx(xs[n - 1]), b); ctx.lineTo(ax.sx(xs[0]), b); ctx.closePath();
      ctx.fillStyle = o.fill; ctx.fill();
      ctx.beginPath();
      for (let i = 0; i < n; i++) { const px = ax.sx(xs[i]), py = ax.sy(ys[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }
    }
    if (o.width !== 0) {
      ctx.strokeStyle = o.color || DFT.col.pos; ctx.lineWidth = o.width || 2.5; ctx.lineJoin = 'round'; ctx.lineCap = 'round';
      if (o.dash) ctx.setLineDash(o.dash);
      if (o.alpha != null) ctx.globalAlpha = o.alpha;
      ctx.stroke();
    }
    ctx.restore();
  };
  draw.arrow = function (ctx, x1, y1, x2, y2, o = {}) {
    const hl = o.head || 10, a = Math.atan2(y2 - y1, x2 - x1);
    ctx.save(); ctx.strokeStyle = ctx.fillStyle = o.color || DFT.col.fg2; ctx.lineWidth = o.width || 2;
    if (o.dash) ctx.setLineDash(o.dash);
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2 - Math.cos(a) * hl * 0.6, y2 - Math.sin(a) * hl * 0.6); ctx.stroke();
    ctx.setLineDash([]);
    ctx.beginPath(); ctx.moveTo(x2, y2); ctx.lineTo(x2 - hl * Math.cos(a - 0.4), y2 - hl * Math.sin(a - 0.4)); ctx.lineTo(x2 - hl * Math.cos(a + 0.4), y2 - hl * Math.sin(a + 0.4)); ctx.closePath(); ctx.fill();
    ctx.restore();
  };
  draw.dot = function (ctx, x, y, r, color, glow) {
    ctx.save();
    if (glow) { const g = ctx.createRadialGradient(x, y, 0, x, y, r * glow); g.addColorStop(0, DFT.rgba(color, 0.45)); g.addColorStop(1, DFT.rgba(color, 0)); ctx.fillStyle = g; ctx.beginPath(); ctx.arc(x, y, r * glow, 0, 7); ctx.fill(); }
    ctx.fillStyle = color; ctx.beginPath(); ctx.arc(x, y, r, 0, 7); ctx.fill(); ctx.restore();
  };
  draw.clear = (ctx, w, h, color) => { if (color) { ctx.fillStyle = color; ctx.fillRect(0, 0, w, h); } else ctx.clearRect(0, 0, w, h); };

  /* ------------------------------------------------------------------ slide API */
  function makeApi(slide) {
    const el = slide.el;
    const L = (live = { cleanups: [], rafs: new Set(), stepFns: [], resizeFns: [] });
    /** Refit a canvas/renderer whenever its host box changes size (controls wrapping, MathJax finishing, window
     *  resize), so drawings always match the visible panel and never spill past or get cut at its edge. */
    function watchSize(host, fn) {
      if (!window.ResizeObserver) return;
      let w = host.clientWidth, h = host.clientHeight;
      // ResizeObserver callbacks already run before paint, so refit synchronously (rAF would stall in background tabs)
      const ro = new ResizeObserver(() => {
        if (host.clientWidth === w && host.clientHeight === h) return;
        w = host.clientWidth; h = host.clientHeight;
        try { fn(); } catch (e) { console.error(e); }
      });
      ro.observe(host);
      L.cleanups.push(() => ro.disconnect());
    }
    const api = {
      slide: el,
      $: (s) => el.querySelector(s),
      $$: (s) => [...el.querySelectorAll(s)],
      viz: el.querySelector('[data-viz]') || el.querySelector('.viz'),
      controls: el.querySelector('.controls'),
      readout: el.querySelector('.readout'),
      col: DFT.col, draw, num, cmap: DFT.cmap, rgba: DFT.rgba,
      reduceMotion,
      cleanup: (fn) => L.cleanups.push(fn),
      onStep: (fn) => { L.stepFns.push(fn); fn(slide.stepAt, true); },
      out: (html) => { if (api.readout) api.readout.innerHTML = html; },
    };
    /** canvas(el?, {pixelRatio}) → {cv, ctx, w, h, pointer(e)→{x,y}, onResize(fn)} — draw in CSS (stage) pixels */
    api.canvas = function (host, opts = {}) {
      host = host || api.viz;
      const cv = document.createElement('canvas');
      host.appendChild(cv);
      const c = { cv, ctx: cv.getContext('2d'), w: 0, h: 0, fns: [] };
      c.fit = function () {
        const w = host.clientWidth, h = host.clientHeight;
        const k = Math.min(3, DFT.scale * (window.devicePixelRatio || 1) * (opts.pixelRatio || 1));
        c.w = w; c.h = h; c.k = k;
        cv.style.width = w + 'px'; cv.style.height = h + 'px';
        cv.width = Math.max(1, Math.round(w * k)); cv.height = Math.max(1, Math.round(h * k));
        c.ctx.setTransform(k, 0, 0, k, 0, 0);
        c.fns.forEach((f) => f(c));
      };
      c.onResize = (fn) => c.fns.push(fn);
      c.pointer = function (e) { const r = cv.getBoundingClientRect(); return { x: ((e.clientX - r.left) / r.width) * c.w, y: ((e.clientY - r.top) / r.height) * c.h }; };
      c.fit();
      L.resizeFns.push(() => c.fit());
      watchSize(host, () => c.fit());
      return c;
    };
    /** raf(fn(t, dt)) — animation loop alive while this slide is shown. Returns a stop function. */
    api.raf = function (fn) {
      let id = 0, last = performance.now(), t0 = last;
      const rec = { stop: () => cancelAnimationFrame(id) };
      const tick = (now) => {
        // rAF timestamps are frame-start times and can precede t0 on the first frame: clamp at 0
        const dt = Math.max(0, Math.min(0.05, (now - last) / 1000)); last = Math.max(last, now);
        try { fn(Math.max(0, (now - t0) / 1000), dt); } catch (err) { console.error(err); rec.stop(); return; }
        id = requestAnimationFrame(tick);
      };
      id = requestAnimationFrame(tick);
      L.rafs.add(rec);
      return rec.stop;
    };
    const ctlHost = (p) => p || api.controls;
    /** slider({label,min,max,step,value,fmt,onInput}, parent?) → {input, value (getter), set(v)} */
    api.slider = function (o, parent) {
      const wrap = document.createElement('div'); wrap.className = 'ctl';
      const id = 's' + Math.random().toString(36).slice(2, 8);
      wrap.innerHTML = `<label for="${id}">${o.label}</label><input id="${id}" type="range" min="${o.min}" max="${o.max}" step="${o.step || (o.max - o.min) / 100}" value="${o.value}"><output></output>`;
      ctlHost(parent).appendChild(wrap);
      const input = wrap.querySelector('input'), out = wrap.querySelector('output');
      const fmt = o.fmt || ((v) => (+v).toFixed(2));
      const paint = () => { const p = ((input.value - o.min) / (o.max - o.min)) * 100; input.style.setProperty('--p', p + '%'); out.textContent = fmt(+input.value); };
      input.addEventListener('input', () => { paint(); o.onInput && o.onInput(+input.value); });
      input.addEventListener('pointerup', () => input.blur());
      paint();
      return { input, el: wrap, get value() { return +input.value; }, set(v) { input.value = v; paint(); o.onInput && o.onInput(+input.value); } };
    };
    /** seg({label, options:[{value,label}|string], value, onChange}, parent?) → {value, set(v)} */
    api.seg = function (o, parent) {
      const wrap = document.createElement('div'); wrap.className = 'ctl';
      if (o.label) { const l = document.createElement('label'); l.textContent = o.label; wrap.appendChild(l); }
      const box = document.createElement('div'); box.className = 'seg'; wrap.appendChild(box);
      let val = o.value;
      const opts = o.options.map((p) => (typeof p === 'object' ? p : { value: p, label: String(p) }));
      const btns = opts.map((p) => { const b = document.createElement('button'); b.type = 'button'; b.innerHTML = p.label; b.onclick = () => { set(p.value); b.blur(); }; box.appendChild(b); return b; });
      function set(v, silent) { val = v; btns.forEach((b, i) => b.classList.toggle('on', opts[i].value === v)); if (!silent && o.onChange) o.onChange(v); }
      set(val, true);
      ctlHost(parent).appendChild(wrap);
      return { el: wrap, get value() { return val; }, set };
    };
    api.button = function (label, onClick, o = {}, parent) {
      const b = document.createElement('button'); b.type = 'button'; b.className = 'btn' + (o.primary ? ' primary' : ''); b.innerHTML = label;
      b.onclick = (e) => { onClick(e); b.blur(); };
      ctlHost(parent).appendChild(b); return b;
    };
    /** tex(el, latex, display?) — (re)typeset a small piece of math into el */
    api.tex = function (target, latex, display) {
      target.textContent = display ? `\\[${latex}\\]` : `\\(${latex}\\)`;
      if (window.MathJax && MathJax.typesetPromise) {
        try { MathJax.typesetClear && MathJax.typesetClear([target]); } catch (e) {}
        MathJax.typesetPromise([target]).catch(() => {});
      }
    };
    /** three(host?, {fov, z, autoRotate, drag}) — Three.js scene with drag-to-rotate `root` group; disposed on leave */
    api.three = function (host, o = {}) {
      host = host || api.viz;
      const THREE = window.THREE;
      if (!THREE) { host.innerHTML = '<div class="hud"><span>3D library failed to load (offline?)</span></div>'; return null; }
      const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
      renderer.setClearColor(0x000000, 0);
      host.appendChild(renderer.domElement);
      renderer.domElement.style.position = 'absolute'; renderer.domElement.style.inset = '0';
      const scene = new THREE.Scene();
      const camera = new THREE.PerspectiveCamera(o.fov || 40, 1, 0.01, 1000);
      camera.position.set(0, 0, o.z || 6);
      const root = new THREE.Group(); scene.add(root);
      const fit = () => {
        const w = host.clientWidth, h = host.clientHeight;
        renderer.setPixelRatio(Math.min(2.5, DFT.scale * (window.devicePixelRatio || 1)));
        renderer.setSize(w, h, false);
        renderer.domElement.style.width = w + 'px'; renderer.domElement.style.height = h + 'px';
        camera.aspect = w / h; camera.updateProjectionMatrix();
      };
      fit(); L.resizeFns.push(fit); watchSize(host, fit);
      const st = { rx: o.rx != null ? o.rx : 0.35, ry: o.ry || 0, vx: 0, vy: 0, drag: false, auto: o.autoRotate !== false, lastUser: -1e9 };
      if (o.drag !== false) {
        const cv = renderer.domElement; cv.style.cursor = 'grab'; cv.style.touchAction = 'none';
        let px = 0, py = 0;
        cv.addEventListener('pointerdown', (e) => { st.drag = true; px = e.clientX; py = e.clientY; cv.setPointerCapture(e.pointerId); cv.style.cursor = 'grabbing'; });
        cv.addEventListener('pointermove', (e) => { if (!st.drag) return; const dx = e.clientX - px, dy = e.clientY - py; px = e.clientX; py = e.clientY; st.vy = dx * 0.006; st.vx = dy * 0.006; st.ry += st.vy; st.rx += st.vx; st.lastUser = performance.now(); });
        const up = () => { st.drag = false; cv.style.cursor = 'grab'; };
        cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
      }
      const T = { THREE, scene, camera, renderer, root, state: st };
      T.render = function (dt = 0.016) {
        if (!st.drag) {
          st.vx *= 0.94; st.vy *= 0.94; st.rx += st.vx; st.ry += st.vy;
          if (st.auto && !reduceMotion && performance.now() - st.lastUser > 2500) st.ry += dt * (o.spin || 0.18);
        }
        st.rx = Math.max(-1.4, Math.min(1.4, st.rx));
        root.rotation.set(st.rx, st.ry, 0);
        renderer.render(scene, camera);
      };
      L.cleanups.push(() => {
        scene.traverse((ob) => { if (ob.geometry) ob.geometry.dispose(); if (ob.material) [].concat(ob.material).forEach((m) => m.dispose()); });
        renderer.dispose(); try { renderer.forceContextLoss(); } catch (e) {}
      });
      return T;
    };
    return api;
  }

  function teardown() {
    if (!live) return;
    live.rafs.forEach((r) => r.stop());
    live.cleanups.forEach((f) => { try { f(); } catch (e) { console.error(e); } });
    live = null;
  }

  /* ------------------------------------------------------------------ building */
  DFT.chapter = function (def) { chapters.push(def); };

  /* Hooks for the lesson-page runtime (js/lesson.js), which shows the same figures in a scrolling page:
     one figure is live at a time; it is mounted with mount() and torn down with unmount(). */
  DFT._chapters = chapters;
  DFT._mount = function (slide) { teardown(); const api = makeApi(slide); slide.def.viz(api); return api; };
  DFT._unmount = function () { teardown(); };
  DFT._resizeLive = function () { if (live) live.resizeFns.forEach((f) => { try { f(); } catch (e) {} }); };
  DFT._stepLive = function (slide, n) { slide.stepAt = n; if (live) live.stepFns.forEach((f) => f(n, false)); };

  function kickerHtml(ch) {
    if (ch.n === 0 || ch.n > 12) return `<div class="kicker"><b>${ch.short || ''}</b></div>`;
    return `<div class="kicker"><b>Chapter ${ch.n}</b><span>${ch.title}</span></div>`;
  }
  const DEFAULT_PANEL = '<div class="viz" data-viz></div><div class="readout"></div><div class="controls"></div>';

  /** Inside \( … \) and \[ … \], a bare "<" (e.g. \sum_{i<j}) would be parsed by the browser as the start of an
   *  HTML tag and swallow the rest of the slide. Rewrite it to TeX's \lt before the HTML is parsed. */
  function safeMath(html) {
    if (!html) return '';
    return html.replace(/\\\(([\s\S]*?)\\\)|\\\[([\s\S]*?)\\\]/g, (m) => m.replace(/</g, '\\lt '));
  }
  DFT.safeMath = safeMath;

  function buildSlide(ch, def) {
    const el = document.createElement('section');
    const layout = def.layout || 'split';
    el.className = 'slide l-' + layout;
    el.setAttribute('aria-roledescription', 'slide');
    const panel = safeMath(def.panel != null ? def.panel : DEFAULT_PANEL);
    const body = safeMath(def.html);
    const head = `${kickerHtml(ch)}<h1>${def.title}</h1>`;
    if (layout === 'split' || layout === 'wide') el.innerHTML = `<div class="col-text">${head}${body}</div><div class="col-viz">${panel}</div>`;
    else if (layout === 'full') el.innerHTML = `<header class="col-text">${head}${body}</header><div class="col-viz">${panel}</div>`;
    else if (layout === 'text') el.innerHTML = `<div class="col-text">${head}${body}</div>`;
    else el.innerHTML = body; // 'title', 'chapter' or raw
    return el;
  }

  function chapterDivider(ch) {
    const outline = (ch.outline || []).map((s) => `<span>${s}</span>`).join('');
    return {
      id: 'intro', title: ch.title, layout: 'chapter', isDivider: true,
      html: `<div class="chapcard"><div class="viz bare" data-viz></div><div class="copy"><div class="num">${String(ch.n).padStart(2, '0')}</div><h1>${ch.title}</h1><div class="outline">${outline}</div></div></div>`,
      viz: (api) => DFT.ambient(api, ch.n),
    };
  }

  /** Ambient chapter background: animated iso-density contours of a drifting many-centre density */
  DFT.ambient = function (api, seed) {
    const c = api.canvas(api.viz, { pixelRatio: 0.75 });
    const r = num.rng(seed * 7919 + 3), K = 7;
    const cen = [...Array(K)].map(() => ({ x: 0.35 + r() * 0.65, y: r(), a: 0.6 + r() * 0.8, s: 0.06 + r() * 0.09, px: r() * 6.3, py: r() * 6.3, f: 0.05 + r() * 0.08 }));
    const GX = 96, GY = 54, F = new Float32Array((GX + 1) * (GY + 1));
    const levels = [0.25, 0.45, 0.7, 1.0, 1.4, 1.9, 2.5, 3.2];
    api.raf((t) => {
      const { ctx, w, h } = c; ctx.clearRect(0, 0, w, h);
      const tt = reduceMotion ? 0 : t;
      const P = cen.map((p) => ({ x: p.x + 0.04 * Math.sin(tt * p.f * 6 + p.px), y: p.y + 0.05 * Math.cos(tt * p.f * 5 + p.py), a: p.a, s2: p.s * p.s * 2 }));
      for (let j = 0; j <= GY; j++) for (let i = 0; i <= GX; i++) {
        const x = i / GX, y = j / GY; let v = 0;
        for (const p of P) { const dx = (x - p.x) * 1.78, dy = y - p.y; v += p.a * Math.exp(-(dx * dx + dy * dy) / p.s2); }
        F[j * (GX + 1) + i] = v * 2;
      }
      const sx = w / GX, sy = h / GY;
      levels.forEach((L, li) => {
        ctx.strokeStyle = DFT.rgba(li % 2 ? DFT.col.neg : DFT.col.pos, 0.08 + 0.05 * li);
        ctx.lineWidth = 1.2; ctx.beginPath();
        for (let j = 0; j < GY; j++) for (let i = 0; i < GX; i++) {
          const a = F[j * (GX + 1) + i], b = F[j * (GX + 1) + i + 1], cc = F[(j + 1) * (GX + 1) + i + 1], d = F[(j + 1) * (GX + 1) + i];
          const code = (a > L ? 8 : 0) | (b > L ? 4 : 0) | (cc > L ? 2 : 0) | (d > L ? 1 : 0);
          if (code === 0 || code === 15) continue;
          const e = [];
          const ip = (p, q) => (L - p) / (q - p);
          if ((a > L) !== (b > L)) e.push([i + ip(a, b), j]);
          if ((b > L) !== (cc > L)) e.push([i + 1, j + ip(b, cc)]);
          if ((d > L) !== (cc > L)) e.push([i + ip(d, cc), j + 1]);
          if ((a > L) !== (d > L)) e.push([i, j + ip(a, d)]);
          for (let k = 0; k + 1 < e.length; k += 2) { ctx.moveTo(e[k][0] * sx, e[k][1] * sy); ctx.lineTo(e[k + 1][0] * sx, e[k + 1][1] * sy); }
        }
        ctx.stroke();
      });
    });
  };

  /* ------------------------------------------------------------------ navigation */
  const stage = () => document.getElementById('stage');
  function fitStage() {
    const vw = window.innerWidth, vh = window.innerHeight;
    DFT.scale = Math.min(vw / DFT.W, vh / DFT.H);
    const s = stage();
    s.style.transform = `scale(${DFT.scale}) translate(-50%, -50%)`;
    s.style.transformOrigin = '0 0';
    // translate(-50%) in scaled space: put the top-left at centre minus half
    s.style.transform = `translate(${-(DFT.W * DFT.scale) / 2}px, ${-(DFT.H * DFT.scale) / 2}px) scale(${DFT.scale})`;
    if (live) live.resizeFns.forEach((f) => { try { f(); } catch (e) {} });
  }

  function typeset(slide) {
    if (slide.typeset || !window.MathJax || !MathJax.typesetPromise) return Promise.resolve();
    slide.typeset = true;
    return MathJax.typesetPromise([slide.el]).catch((e) => console.warn('MathJax', e));
  }
  DFT.mathReady = function () { if (cur >= 0) typeset(slides[cur]); if (cur + 1 < slides.length) setTimeout(() => typeset(slides[cur + 1]), 300); };

  function applySteps(slide, n) {
    slide.stepAt = n;
    slide.steps.forEach((s, i) => s.classList.toggle('pending', i >= n));
    if (live && slides[cur] === slide) live.stepFns.forEach((f) => f(n, false));
  }

  function show(i, dir = 1, stepAll = false) {
    i = Math.max(0, Math.min(slides.length - 1, i));
    const prev = slides[cur], next = slides[i];
    if (prev && prev !== next) {
      teardown(); prev.el.classList.remove('active');
      // restore the panel exactly as authored (some panels keep their own elements inside the viz box)
      const cv = prev.el.querySelector('.col-viz');
      if (cv && prev.panelHTML != null) cv.innerHTML = prev.panelHTML;
      else { prev.el.querySelectorAll('[data-viz], .viz').forEach((v) => (v.innerHTML = '')); prev.el.querySelectorAll('.controls, .readout').forEach((c) => (c.innerHTML = '')); }
    }
    const same = prev === next;
    cur = i;
    if (!same) {
      next.el.classList.remove('enter-fwd', 'enter-back');
      if (!reduceMotion) next.el.classList.add(dir >= 0 ? 'enter-fwd' : 'enter-back');
      next.el.classList.add('active');
      void next.el.offsetWidth;
      next.el.classList.remove('enter-fwd', 'enter-back');
      applySteps(next, stepAll ? next.steps.length : 0);
      typeset(next).then(() => { if (cur + 1 < slides.length) setTimeout(() => typeset(slides[cur + 1]), 200); });
      if (next.def.viz) {
        const api = makeApi(next);
        try { next.def.viz(api); }
        catch (err) {
          console.error('viz error on', next.hash, err);
          const v = api.viz; if (v) v.insertAdjacentHTML('beforeend', `<div class="hud"><span style="color:var(--hot)">Visualization error: ${String(err.message || err)}</span></div>`);
        }
      }
    }
    try { history.replaceState(null, '', '#' + next.hash); } catch (e) { location.hash = next.hash; }
    updateBar();
  }
  function nextStep() { const s = slides[cur]; if (s.stepAt < s.steps.length) applySteps(s, s.stepAt + 1); else if (cur < slides.length - 1) show(cur + 1, 1); }
  function prevStep() { const s = slides[cur]; if (s.stepAt > 0 && s.steps.length) applySteps(s, s.stepAt - 1); else if (cur > 0) show(cur - 1, -1, true); }
  DFT.next = nextStep; DFT.prev = prevStep;
  DFT.go = (hash) => { const i = slides.findIndex((s) => s.hash === hash); if (i >= 0) show(i, i >= cur ? 1 : -1); };
  DFT.goChapter = (n) => { const i = slides.findIndex((s) => s.chapter.n === n); if (i >= 0) show(i, 1); };

  function updateBar() {
    const s = slides[cur], ch = s.chapter;
    document.querySelector('#bar .where').innerHTML = ch.n > 0 && ch.n <= 12 ? `<b>Ch ${ch.n}</b> · ${ch.title} — ${s.def.title}` : `<b>${s.def.title}</b>`;
    document.querySelector('#bar .count').textContent = `${cur + 1} / ${slides.length}`;
    document.querySelectorAll('#progress span').forEach((sp) => {
      const n = +sp.dataset.ch, list = slides.filter((x) => x.chapter.n === n), first = slides.indexOf(list[0]);
      const f = cur < first ? 0 : cur >= first + list.length ? 100 : ((cur - first + 1) / list.length) * 100;
      sp.style.setProperty('--f', f + '%');
    });
  }

  function buildOverview() {
    const ov = document.getElementById('overview');
    let html = '<div class="wrap"><header><h2>Density Functional Theory · 2304517</h2><span class="hint">Click a slide · Esc to close</span></header>';
    chapters.forEach((ch) => {
      const list = slides.filter((s) => s.chapter === ch);
      html += `<div class="chap"><h3><span>${ch.n > 0 && ch.n <= 12 ? 'CHAPTER ' + ch.n : ''}</span>${ch.title}</h3><div class="list">${list.map((s) => `<button type="button" data-i="${slides.indexOf(s)}">${s.def.isDivider ? 'Overview' : s.def.title}</button>`).join('')}</div></div>`;
    });
    ov.innerHTML = html + '</div>';
    ov.addEventListener('click', (e) => { const b = e.target.closest('button[data-i]'); if (b) { toggleOverview(false); show(+b.dataset.i, 1); } });
  }
  function toggleOverview(force) {
    const ov = document.getElementById('overview');
    const open = force != null ? force : ov.hidden;
    ov.hidden = !open;
    if (open) { ov.querySelectorAll('button.cur').forEach((b) => b.classList.remove('cur')); const b = ov.querySelector(`button[data-i="${cur}"]`); if (b) { b.classList.add('cur'); b.scrollIntoView({ block: 'center' }); b.focus(); } }
  }
  DFT.overview = toggleOverview;

  function fullscreen() {
    const d = document;
    try { if (!d.fullscreenElement) d.documentElement.requestFullscreen().catch(() => {}); else d.exitFullscreen().catch(() => {}); } catch (e) {}
  }

  DFT.start = function () {
    chapters.sort((a, b) => a.n - b.n);
    const st = stage();
    chapters.forEach((ch) => {
      const defs = (ch.divider === false ? [] : [chapterDivider(ch)]).concat(ch.slides || []);
      defs.forEach((def, k) => {
        const el = buildSlide(ch, def);
        st.appendChild(el);
        const cvz = el.querySelector('.col-viz');
        const s = { el, def, chapter: ch, hash: `c${ch.n}-${k}`, typeset: false, steps: [...el.querySelectorAll('.step')], stepAt: 0, panelHTML: cvz ? cvz.innerHTML : null };
        slides.push(s);
      });
    });
    // progress bar segments
    const pg = document.getElementById('progress');
    pg.innerHTML = chapters.map((ch) => `<span data-ch="${ch.n}" style="--n:${slides.filter((s) => s.chapter === ch).length}" title="${ch.title}"><i></i></span>`).join('');
    pg.addEventListener('click', (e) => { const sp = e.target.closest('span[data-ch]'); if (sp) DFT.goChapter(+sp.dataset.ch); });
    buildOverview();
    fitStage();
    window.addEventListener('resize', fitStage);
    const fromHash = () => { const h = (location.hash || '').slice(1); const i = slides.findIndex((s) => s.hash === h); return i; };
    window.addEventListener('hashchange', () => { const i = fromHash(); if (i >= 0 && i !== cur) show(i, i > cur ? 1 : -1); });
    const i0 = fromHash();
    show(i0 >= 0 ? i0 : 0, 1);

    document.getElementById('b-prev').onclick = () => prevStep();
    document.getElementById('b-next').onclick = () => nextStep();
    document.getElementById('b-ov').onclick = () => toggleOverview();
    document.getElementById('b-fs').onclick = () => fullscreen();

    document.addEventListener('keydown', (e) => {
      const ov = !document.getElementById('overview').hidden;
      if (e.key === 'Escape') { if (ov) toggleOverview(false); return; }
      if (ov) return;
      const t = e.target, tag = t && t.tagName;
      const inRange = tag === 'INPUT' && t.type === 'range';
      if ((tag === 'INPUT' && !inRange) || tag === 'TEXTAREA' || tag === 'SELECT') return;
      if (e.ctrlKey || e.metaKey || e.altKey) return;
      const k = e.key;
      if (inRange && (k === 'ArrowLeft' || k === 'ArrowRight' || k === 'ArrowUp' || k === 'ArrowDown')) return;
      if (k === 'ArrowRight' || k === 'PageDown' || k === ' ' || k === 'ArrowDown') { e.preventDefault(); nextStep(); }
      else if (k === 'ArrowLeft' || k === 'PageUp' || k === 'ArrowUp') { e.preventDefault(); prevStep(); }
      else if (k === 'Home') show(0, -1);
      else if (k === 'End') show(slides.length - 1, 1);
      else if (k === 'o' || k === 'O' || k === 'g' || k === 'G') toggleOverview();
      else if (k === 'f' || k === 'F') fullscreen();
    });
    // swipe
    let sx = null, sy = null;
    st.addEventListener('touchstart', (e) => { if (e.touches.length === 1 && !e.target.closest('canvas, input, button')) { sx = e.touches[0].clientX; sy = e.touches[0].clientY; } else sx = null; }, { passive: true });
    st.addEventListener('touchend', (e) => { if (sx == null) return; const dx = e.changedTouches[0].clientX - sx, dy = e.changedTouches[0].clientY - sy; if (Math.abs(dx) > 50 && Math.abs(dx) > Math.abs(dy)) (dx < 0 ? nextStep : prevStep)(); sx = null; }, { passive: true });
    // idle chrome
    let idleT = 0; const wake = () => { document.body.classList.remove('idle'); clearTimeout(idleT); idleT = setTimeout(() => document.body.classList.add('idle'), 3000); };
    ['mousemove', 'pointerdown', 'keydown'].forEach((ev) => document.addEventListener(ev, wake, { passive: true })); wake();
  };
})();

/* ============================================================================
 README — writing a chapter file (js/chNN.js)

 DFT.chapter({
   n: 8, title: 'Kohn–Sham Density Functional Theory',
   outline: ['Kohn–Sham approach', 'Kohn–Sham equation', 'SCF procedure', 'Kohn–Sham orbitals'],
   slides: [ { title, layout, html, panel?, viz? }, ... ]
 });
 A chapter divider slide (big number, outline chips, ambient animation) is added automatically.

 layout: 'split' (560px text | live panel), 'wide' (440px text | bigger panel), 'full' (header on top, panel below),
         'text' (text only). Stage is 1600×900; slide padding 64/72/92 → usable ≈ 1456×744.
 html:   left-column HTML after the auto kicker + <h1>. Use <p>, <ul><li>, <div class="eq">\[ … \]</div>,
         <div class="callout">, <small class="cite">. Inline math \( … \). Add class="step" to reveal on → key.
         Colour words: <span class="pos|neg|hot|ok|violet">.
 panel:  optional custom right-column HTML. Default: <div class="viz" data-viz></div><div class="readout"></div><div class="controls"></div>
 viz(api): called every time the slide is shown; everything is torn down when it is left.
   api.canvas(host?) → {ctx,w,h,pointer(e),onResize(fn)}   draw in stage px; host defaults to api.viz
   api.raf((t,dt)=>{})        animation loop for this slide only
   api.slider({label,min,max,step,value,fmt,onInput}) → {value,set}
   api.seg({label,options,value,onChange}) → {value,set}
   api.button(label, onClick, {primary})
   api.out(html)              readout line under the panel; use <span class="tag">x</span> <b>1.23</b>
   api.tex(el, latex, display) re-typeset a live equation
   api.onStep(fn(n, initial))  react to → reveals
   api.three(host?, {z, fov, autoRotate, spin}) → {THREE, scene, camera, root, render(dt)} (call render in raf)
   api.cleanup(fn)
   api.draw.axes/path/text/arrow/dot, api.num.schrodinger1D/tridiagLowest/symEig/linspace/trapz/rng, api.cmap.density/phase, api.col.*
 MathJax macros: \vr \vk \vG \vR \vx (bold vectors), \Hop (Ĥ), \xc (_xc), \dd (upright d), \bra \ket \braket
============================================================================ */
