/* DFT lessons v2 — figure engine.
 * Colour, type and axes live here, so every figure follows the page theme and shares one journal-style look.
 * Chapters call DFT.chapter({...}); each figure is a function viz(api). Several figures can be mounted at once;
 * each instance owns its canvases, loops and controls, pauses off screen and is rebuilt when the theme changes. */
(function () {
  'use strict';
  const DFT = (window.DFT = window.DFT || {});
  const chapters = [];
  DFT.chapters = chapters;
  DFT.chapter = (def) => chapters.push(def);
  let reduceMotion = false;
  try { reduceMotion = matchMedia('(prefers-reduced-motion: reduce)').matches; } catch (e) {}
  DFT.reduceMotion = reduceMotion;

  /* ---------------------------------------------------------------- colour
     One sweep runs through the whole course: a hypsometric tint for electron density, from the faint outer
     tail to the hot nucleus. The home relief, the density heat maps and each lesson's tone are samples of it. */
  const hex2 = (h) => { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; };
  const toHex = (c) => '#' + c.map((v) => Math.round(Math.max(0, Math.min(255, v))).toString(16).padStart(2, '0')).join('');
  const lin = (v) => { v /= 255; return v <= 0.04045 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); };
  const gam = (v) => 255 * (v <= 0.0031308 ? 12.92 * v : 1.055 * Math.pow(Math.max(v, 0), 1 / 2.4) - 0.055);
  const lab = (h) => { const [r, g, b] = hex2(h).map(lin), l = Math.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b), m = Math.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b), s = Math.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b); return [0.2104542553 * l + 0.793617785 * m - 0.0040720468 * s, 1.9779984951 * l - 2.428592205 * m + 0.4505937099 * s, 0.0259040371 * l + 0.7827717662 * m - 0.808675766 * s]; };
  const unlab = ([L, a, b]) => { const l = (L + 0.3963377774 * a + 0.2158037573 * b) ** 3, m = (L - 0.1055613458 * a - 0.0638541728 * b) ** 3, s = (L - 0.0894841775 * a - 1.291485548 * b) ** 3; return [4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s, -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s, -0.0041960863 * l - 0.7034186147 * m + 1.707614701 * s].map(gam); };
  /** perceptual ramp through [position, hex] stops → t ↦ [r,g,b], tabulated */
  DFT.ramp = ramp;
  function ramp(stops) {
    const S = stops.map(([t, h]) => [t, lab(h)]), T = [];
    for (let i = 0; i <= 256; i++) {
      const t = i / 256; let k = 1; while (k < S.length - 1 && t > S[k][0]) k++;
      const [t0, a] = S[k - 1], [t1, b] = S[k], u = Math.max(0, Math.min(1, (t - t0) / (t1 - t0 || 1)));
      T.push(unlab(a.map((v, j) => v + (b[j] - v) * u)).map((v) => Math.round(Math.max(0, Math.min(255, v)))));
    }
    return (t) => T[Math.round(256 * Math.max(0, Math.min(1, t || 0)))];
  }
  /** mix two hex colours in OKLab */
  const mixHex = (DFT.mix = (p, q, t) => { const u = lab(p), v = lab(q); return toHex(unlab(u.map((x, i) => x + (v[i] - x) * t))); });
  const lumOf = (h) => { const [r, g, b] = hex2(h).map(lin); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  DFT.contrast = (p, q) => { const x = lumOf(p), y = lumOf(q); return (Math.max(x, y) + 0.05) / (Math.min(x, y) + 0.05); };
  /* One strong colour per lesson. It fills the opening screen; the figure stage and the page take a trace of it. */
  DFT.tones = ['#00604f', '#00728f', '#0b5cc9', '#2b3fd6', '#4a2bc9', '#7424b8', '#a3189a', '#c8125f', '#d5252b', '#ec5a13', '#f59a00', '#c6d300'];
  const THEMES = {
    light: {
      page: (t) => '#ffffff', stage: (t) => mixHex('#ffffff', t, 0.055), ground: (t) => t,
      col: { line2: '#a4a9b6', fg: '#13141a', fg2: '#353945', muted: '#5f6472', pos: '#d14a00', neg: '#00778c', hot: '#cf1546', ok: '#157a3c', violet: '#5b35d5', blue: '#1b5fd6', gold: '#c78a00', onpos: '#ffffff', glow: 0 },
      sweep: [[0, '#bfeee2'], [0.3, '#19b3b8'], [0.5, '#1673d1'], [0.64, '#4a35c9'], [0.76, '#b2249b'], [0.88, '#ff3d55'], [1, '#ff9a2b']],
      dens: (s) => [[0, s], [0.1, mixHex(s, '#a5e8da', 0.75)], [0.28, '#2fb9bd'], [0.45, '#1673d1'], [0.6, '#4a35c9'], [0.74, '#b2249b'], [0.87, '#ff3d55'], [0.95, '#ff8b2b'], [1, '#ffd84a']],
      plus: (s) => [[0, s], [0.35, '#ffc58a'], [0.7, '#f7702c'], [1, '#b8280f']], minus: (s) => [[0, s], [0.35, '#97dfe0'], [0.7, '#1195ab'], [1, '#07486a']],
    },
    dark: {
      page: (t) => mixHex('#0c0d11', t, 0.07), stage: (t) => mixHex('#14151b', t, 0.13), ground: (t) => mixHex('#07080b', t, 0.46),
      col: { line2: '#5b6070', fg: '#f4f5f8', fg2: '#c3c7d2', muted: '#949aaa', pos: '#ff9a52', neg: '#3fd3e0', hot: '#ff6482', ok: '#6ede8a', violet: '#b29cff', blue: '#7aaeff', gold: '#ffce54', onpos: '#1d0b00', glow: 1 },
      sweep: [[0, '#155a5e'], [0.3, '#1ea7ad'], [0.5, '#3a8dea'], [0.64, '#7a62f0'], [0.76, '#cf4bbd'], [0.88, '#ff5a6c'], [1, '#ffb347']],
      dens: (s) => [[0, s], [0.14, mixHex(s, '#0f6d72', 0.75)], [0.32, '#19a0a8'], [0.48, '#2b7fe0'], [0.62, '#6a50e6'], [0.75, '#c63bb0'], [0.87, '#ff5064'], [0.95, '#ff9a3c'], [1, '#ffe36b']],
      plus: (s) => [[0, s], [0.4, '#8a3f14'], [0.75, '#ff7f35'], [1, '#ffd49a']], minus: (s) => [[0, s], [0.4, '#0d5563'], [0.75, '#22b3c4'], [1, '#b6f6f8']],
    },
  };
  DFT.col = {}; DFT.cmap = {};
  let F = null; DFT.tone = '#2b3fd6';
  /** the figures sit directly on the stage, so their colour maps start from the stage colour */
  DFT.setTheme = function (name, tone) {
    const T = THEMES[name] || THEMES.light; DFT.theme = name; if (tone) DFT.tone = tone; const t = DFT.tone, page = T.page(t), stage = T.stage(t);
    Object.assign(DFT.col, T.col, { ink: page, ink2: stage, ink3: mixHex(stage, T.col.fg, name === 'dark' ? 0.09 : 0.05), line: mixHex(stage, T.col.fg, 0.14) });
    F = { sweep: ramp(T.sweep), dens: ramp(T.dens(stage)), plus: ramp(T.plus(stage)), minus: ramp(T.minus(stage)) };
    if (window.THREE) { THREE.AdditiveBlending = name === 'dark' ? 2 : 1; } // additive light only exists on a dark ground
    return { page, stage, ground: T.ground(t), raised: DFT.col.ink3 };
  };
  DFT.groundOf = (name, tone) => (THEMES[name] || THEMES.light).ground(tone);
  DFT.cmap.density = (t) => F.dens(t);
  DFT.cmap.phase = (v) => (v >= 0 ? F.plus(v) : F.minus(-v));
  DFT.cmap.sweep = (t) => F.sweep(t);
  DFT.rgba = function (hex, a) {
    if (hex[0] !== '#') return hex;
    const h = hex.length === 4 ? '#' + [...hex.slice(1)].map((c) => c + c).join('') : hex, [r, g, b] = hex2(h);
    return `rgba(${r},${g},${b},${a})`;
  };
  /** readable text colour for a filled swatch */
  DFT.on = (hex) => { const [r, g, b] = hex2(hex).map(lin); return 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.3 ? '#14120a' : '#ffffff'; };
  DFT.setTheme(document.documentElement.dataset.theme === 'dark' ? 'dark' : 'light');

  /* ---------------------------------------------------------------- mathematical labels
     Figure labels are written as plain strings ("v_eff[n_in]", "10^6"); both canvas and HTML set real sub- and
     superscripts from them. */
  const TOK = /([_^])(\{[^}]*\}|\([^)]*\)|[-−+]?\d+\/3|[-−+]?[\p{L}\p{N}↑↓*]+)/gu;
  // plain-text numbers to typography: 1.9e-6 → 1.9×10^{−6}, -3 → −3
  const norm = (s) => String(s).replace(/(\d(?:\.\d+)?)e([+\-−]?)(\d+)(?![\d.])/g, (m, a, g, b) => (+b === 0 ? a : (a === '1' ? '' : a + '×') + '10^{' + (g && g !== '+' ? '−' : '') + +b + '}')).replace(/(^|[\s=(\[|·≈,])-(?=\.?\d)/g, '$1−');
  const INNER = { i: 'ᵢ', j: 'ⱼ', n: 'ₙ', k: 'ₖ', x: 'ₓ' };
  function parts(s) {
    const out = []; let last = 0; TOK.lastIndex = 0;
    for (let m; (m = TOK.exec(s)); ) {
      if (m.index > last) out.push([0, s.slice(last, m.index)]);
      let b = m[2]; if (b[0] === '{' || b[0] === '(') b = b.slice(1, -1); b = b.replace(/_(\w)/g, (q, c) => INNER[c] || c);
      out.push([m[1] === '_' ? -1 : 1, b]); last = m.index + m[0].length;
    }
    if (last < s.length) out.push([0, s.slice(last)]);
    return out;
  }
  const isRich = (s) => /[_^]/.test(s);
  DFT.mathHtml = (s) => (/[<]/.test(s) || !isRich((s = norm(s))) ? s : parts(s).map(([k, t]) => (k < 0 ? `<sub>${t}</sub>` : k > 0 ? `<sup>${t}</sup>` : t)).join(''));
  /** teach one 2D context to set sub/superscripts in fillText and measureText, and to keep glows off paper */
  function richContext(ctx) {
    const fill0 = ctx.fillText.bind(ctx), halo = ctx.strokeText.bind(ctx), seen = new Map(), measure = ctx.measureText.bind(ctx);
    // labels knock out whatever runs behind them, so a curve never strikes through a word
    const dark = (c) => { if (!seen.has(c)) seen.set(c, typeof c === 'string' && /^#[0-9a-f]{6}$/.test(c) && DFT.contrast(c, DFT.col.ink2) > 2.6); return seen.get(c); };
    const fill = (t, x, y) => { if (dark(ctx.fillStyle) && ctx.globalAlpha > 0.5) { const a = [ctx.strokeStyle, ctx.lineWidth, ctx.lineJoin, ctx.shadowBlur], ds = ctx.getLineDash(); ctx.setLineDash([]); ctx.strokeStyle = DFT.rgba(DFT.col.ink2, 0.78); ctx.lineWidth = 4; ctx.lineJoin = 'round'; ctx.shadowBlur = 0; halo(t, x, y); ctx.strokeStyle = a[0]; ctx.lineWidth = a[1]; ctx.lineJoin = a[2]; ctx.shadowBlur = a[3]; ctx.setLineDash(ds); } fill0(t, x, y); };
    const FS = /(\d+(?:\.\d+)?)px/;
    const run = (s, cb) => {
      const f0 = ctx.font, m = FS.exec(f0), px = m ? +m[1] : 14, small = f0.replace(FS, (px * 0.7).toFixed(1) + 'px'); let w = 0;
      const ps = parts(s); let prevW = 0, prevK = 0, base = 0;
      ps.forEach(([k, t]) => {
        ctx.font = k ? small : f0; const tw = measure(t).width;
        if (k && prevK && k !== prevK) { // E_x^HF: stack the two scripts
          if (cb) cb(t, base, -k * px * (k > 0 ? 0.36 : 0.2), k); w = Math.max(w, base + tw); prevK = 0;
        } else { base = w; if (cb) cb(t, w, k ? -k * px * (k > 0 ? 0.36 : 0.2) : 0, k); w += tw; prevK = k; }
      });
      ctx.font = f0; return w;
    };
    ctx.measureText = (s) => { s = norm(s); return isRich(s) ? { width: run(s) } : measure(s); };
    ctx.fillText = (s, x, y) => {
      s = norm(s); const al = ctx.textAlign, w = isRich(s) ? run(s) : measure(s).width, T = ctx.getTransform();
      if (!T.b && !T.e) { // a label never runs past the edge of its own figure
        const l = al === 'center' ? x - w / 2 : al === 'right' || al === 'end' ? x - w : x, W = ctx.canvas.width / (T.a || 1); if (w < W - 6) x += Math.max(0, 3 - l) - Math.max(0, l + w - W + 3);
      }
      if (!isRich(s)) return fill(s, x, y);
      const x0 = al === 'center' ? x - w / 2 : al === 'right' || al === 'end' ? x - w : x;
      ctx.save(); ctx.textAlign = 'left'; run(s, (t, dx, dy) => fill(t, x0 + dx, y + dy)); ctx.restore();
    };
    if (!DFT.col.glow) { // shadows used as neon glow become a faint contact shadow
      const d = Object.getOwnPropertyDescriptor(CanvasRenderingContext2D.prototype, 'shadowBlur');
      Object.defineProperty(ctx, 'shadowBlur', { get: () => d.get.call(ctx), set: (v) => d.set.call(ctx, v * 0.12), configurable: true });
    }
    return ctx;
  }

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

  /* ---------------------------------------------------------------- drawing: a journal figure */
  const draw = (DFT.draw = {});
  const SERIF = '"Times New Roman", "STIX Two Text", Times, serif';
  draw.font = (size = 14, kind, weight = 400) => `${weight >= 500 ? 700 : 400} ${Math.max(15, Math.round(size * 1.2))}px ${SERIF}`;
  draw.text = function (ctx, s, x, y, o = {}) {
    ctx.save(); ctx.font = draw.font(o.size || 14, 0, o.weight || 400);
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
  const minus = (s) => String(s).replace(/^-/, '−');
  const fmtTick = (v) => { const a = Math.abs(v); if (a === 0) return '0'; if (a >= 1e4 || a < 1e-3) { const [m, e] = v.toExponential(0).split('e'); return minus((m === '1' ? '' : m + '×') + '10^{' + minus(+e) + '}'); } return minus(+v.toPrecision(4)); };
  /** Framed plot with inward ticks on all four sides. Same signature as v1: returns {sx, sy, ix, iy, box, o}. */
  draw.axes = function (ctx, box, o) {
    const { x, y, w, h } = box, C = DFT.col, ly = !!o.logY;
    const ymin = ly ? Math.log10(o.ymin) : o.ymin, ymax = ly ? Math.log10(o.ymax) : o.ymax;
    const sx = (v) => x + ((v - o.xmin) / (o.xmax - o.xmin)) * w;
    const sy = (v) => y + h - (((ly ? Math.log10(Math.max(v, 1e-300)) : v) - ymin) / (ymax - ymin)) * h;
    const ix = (px) => o.xmin + ((px - x) / w) * (o.xmax - o.xmin);
    const iy = (py) => { const t = ymin + ((y + h - py) / h) * (ymax - ymin); return ly ? Math.pow(10, t) : t; };
    const xt = Array.isArray(o.xticks) ? o.xticks : niceTicks(o.xmin, o.xmax, o.xticks || 6);
    let yt;
    if (Array.isArray(o.yticks)) yt = o.yticks;
    else if (ly) { yt = []; const st = Math.max(1, Math.ceil((ymax - ymin) / (h / 24))); for (let p = Math.ceil(ymin); p <= Math.floor(ymax); p += st) yt.push(Math.pow(10, p)); }
    else yt = niceTicks(o.ymin, o.ymax, Math.min(o.yticks || 5, Math.max(2, Math.floor(h / 26))));
    const R = Math.round, X0 = R(x) + 0.5, X1 = R(x + w) + 0.5, Y0 = R(y) + 0.5, Y1 = R(y + h) + 0.5;
    ctx.save(); ctx.lineWidth = 1; ctx.setLineDash([]);
    if (o.grid !== false && o.ymin < 0 && o.ymax > 0 && !ly) { // only the zero line: the frame carries the scale
      ctx.strokeStyle = DFT.rgba(C.line2, 0.55); const p = R(sy(0)) + 0.5; ctx.beginPath(); ctx.moveTo(X0, p); ctx.lineTo(X1, p); ctx.stroke();
    }
    ctx.strokeStyle = DFT.theme === 'dark' ? C.line2 : C.fg2; ctx.beginPath();
    if (!o.noFrame) ctx.rect(X0, Y0, X1 - X0, Y1 - Y0);
    const inX = (p) => p > x + 1 && p < x + w - 1, inY = (p) => p > y + 1 && p < y + h - 1;
    xt.forEach((v) => { const p = R(sx(v)) + 0.5; if (!inX(p)) return; ctx.moveTo(p, Y1); ctx.lineTo(p, Y1 - 6); if (!o.noFrame) { ctx.moveTo(p, Y0); ctx.lineTo(p, Y0 + 6); } });
    if (!o.noFrame) yt.forEach((v) => { const p = R(sy(v)) + 0.5; if (!inY(p)) return; ctx.moveTo(X0, p); ctx.lineTo(X0 + 6, p); ctx.moveTo(X1, p); ctx.lineTo(X1 - 6, p); });
    if (!Array.isArray(o.xticks) && xt.length > 1) { const d = (xt[1] - xt[0]) / 2; for (let v = xt[0] - d; v <= o.xmax; v += d) { const p = R(sx(v)) + 0.5; if (inX(p)) { ctx.moveTo(p, Y1); ctx.lineTo(p, Y1 - 3); } } }
    ctx.stroke();
    const fx = o.fmtX || fmtTick, fy = o.fmtY || (ly ? (v) => '10^{' + minus(Math.round(Math.log10(v))) + '}' : fmtTick);
    ctx.font = draw.font(13); ctx.fillStyle = C.fg2; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    xt.forEach((v) => { const p = sx(v); if (p < x - 1 || p > x + w + 1) return; ctx.fillText(minus(fx(v)), p, y + h + 6); });
    ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    yt.forEach((v) => { const p = sy(v); if (p < y - 1 || p > y + h + 1) return; ctx.fillText(minus(fy(v)), x - 7, p); });
    ctx.fillStyle = C.fg;
    if (o.xlabel) { ctx.textAlign = 'right'; ctx.textBaseline = 'top'; ctx.fillText(o.xlabel, x + w, y + h + 25); }
    if (o.ylabel) { ctx.textAlign = 'left'; ctx.textBaseline = 'bottom'; ctx.fillText(o.ylabel, x - 4, y - 8); }
    ctx.restore();
    return { sx, sy, ix, iy, box, o };
  };
  draw.path = function (ctx, xs, ys, ax, o = {}) {
    const n = Math.min(xs.length, ys.length); if (n < 2) return;
    const trace = () => { ctx.beginPath(); for (let i = 0; i < n; i++) { const px = ax.sx(xs[i]), py = ax.sy(ys[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); } };
    ctx.save();
    if (ax.box && !o.noclip) { ctx.beginPath(); ctx.rect(ax.box.x - 1.5, ax.box.y - 1.5, ax.box.w + 3, ax.box.h + 3); ctx.clip(); }
    if (o.fill) {
      const b = ax.sy(o.base != null ? o.base : ax.o.logY ? ax.o.ymin : Math.max(ax.o.ymin, Math.min(ax.o.ymax, 0)));
      trace(); ctx.lineTo(ax.sx(xs[n - 1]), b); ctx.lineTo(ax.sx(xs[0]), b); ctx.closePath(); ctx.fillStyle = o.fill; ctx.fill();
    }
    if (o.width !== 0) {
      trace(); ctx.strokeStyle = o.color || DFT.col.pos; ctx.lineWidth = o.width || 2.4; ctx.lineJoin = 'round'; ctx.lineCap = 'round';
      if (o.dash) ctx.setLineDash(o.dash); if (o.alpha != null) ctx.globalAlpha = o.alpha; ctx.stroke();
    }
    ctx.restore();
  };
  draw.arrow = function (ctx, x1, y1, x2, y2, o = {}) {
    const hl = o.head || 10, a = Math.atan2(y2 - y1, x2 - x1);
    ctx.save(); ctx.strokeStyle = ctx.fillStyle = o.color || DFT.col.fg2; ctx.lineWidth = o.width || 2;
    if (o.dash) ctx.setLineDash(o.dash);
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2 - Math.cos(a) * hl * 0.6, y2 - Math.sin(a) * hl * 0.6); ctx.stroke(); ctx.setLineDash([]);
    ctx.beginPath(); ctx.moveTo(x2, y2); ctx.lineTo(x2 - hl * Math.cos(a - 0.36), y2 - hl * Math.sin(a - 0.36)); ctx.lineTo(x2 - hl * Math.cos(a + 0.36), y2 - hl * Math.sin(a + 0.36)); ctx.closePath(); ctx.fill();
    ctx.restore();
  };
  draw.dot = function (ctx, x, y, r, color, glow) {
    ctx.save();
    if (glow && color[0] === '#') {
      if (DFT.col.glow) { const g = ctx.createRadialGradient(x, y, 0, x, y, r * glow); g.addColorStop(0, DFT.rgba(color, 0.4)); g.addColorStop(1, DFT.rgba(color, 0)); ctx.fillStyle = g; ctx.beginPath(); ctx.arc(x, y, r * glow, 0, 7); ctx.fill(); }
      else { ctx.fillStyle = DFT.rgba(color, 0.14); ctx.beginPath(); ctx.arc(x, y, r * Math.min(1.9, glow), 0, 7); ctx.fill(); }
    }
    ctx.fillStyle = color; ctx.beginPath(); ctx.arc(x, y, r, 0, 7); ctx.fill(); ctx.restore();
  };
  draw.clear = (ctx, w, h, color) => { if (color) { ctx.fillStyle = color; ctx.fillRect(0, 0, w, h); } else ctx.clearRect(0, 0, w, h); };

  /* ---------------------------------------------------------------- figure instances */
  const PANEL = '<div class="viz" data-viz></div><div class="readout"></div><div class="controls"></div>';
  // Design width of each figure's drawing (px). The drawing is laid out at this width and scaled to its panel;
  // read-outs and controls are ordinary page elements and are never scaled.
  const DESIGN = { split: 840, wide: 960, full: 1240 }, PHONE = { split: 620, wide: 700, full: 620 };

  /** inline \( … \) may contain a bare "<", which HTML would read as a tag */
  DFT.safeMath = (html) => (html || '').replace(/\\\(([\s\S]*?)\\\)|\\\[([\s\S]*?)\\\]/g, (m) => m.replace(/</g, '\\lt '));
  DFT.typeset = function (els) {
    els = els.filter((e) => e && !e._ts); if (!els.length || !window.MathJax || !MathJax.typesetPromise) return Promise.resolve();
    els.forEach((e) => (e._ts = true)); const shown = () => els.forEach((e) => e.classList.add("set")); return MathJax.typesetPromise(els).then(shown, (e) => { console.warn(e); shown(); });
  };

  /** figure(host, def, {el, stepAt}) → instance {run(bool), step(n), theme(), destroy(), controls} */
  DFT.figure = function (host, def, o = {}) {
    let L = null, running = false, stepAt = o.stepAt || 0;
    const inst = { host, def, controls: [], onControl: null };
    const layout = DESIGN[def.layout] ? def.layout : 'split';

    function fit() {
      if (!L) return;
      L.frames.forEach((f) => {
        if (def.layout === 'full') return; // page elements, not a drawing: flows at natural size
        const W = f.wrap.clientWidth, H = f.wrap.clientHeight; if (!W || !H) return;
        const share = W / Math.max(1, host.clientWidth), phone = host.clientWidth < 620;
        const want = (phone ? (def.phone ? { [layout]: def.phone } : PHONE) : DESIGN)[layout] * share; let k = W / want;
        k = Math.min(k, 1.7); if (!phone) k = Math.min(k, H / 500); // keep at least 500 design px of height
        f.viz.style.width = W / k + 'px'; f.viz.style.height = H / k + 'px'; f.viz.style.transform = `scale(${k})`; L.scale = k;
      });
      L.fresh = performance.now() + 200; // a resized canvas is blank: repaint it even while paused
      L.resizeFns.forEach((g) => { try { g(); } catch (e) { console.error(e); } });
    }
    function build(keep) {
      host.innerHTML = DFT.safeMath(def.panel != null ? def.panel : PANEL);
      L = { cleanups: [], loops: new Set(), stepFns: [], resizeFns: [], frames: [], scale: 1 };
      host.querySelectorAll('.viz').forEach((v) => { const wrap = document.createElement('div'); wrap.className = 'vizwrap' + (def.layout === 'full' ? ' flow' : ''); v.before(wrap); wrap.appendChild(v); L.frames.push({ wrap, viz: v }); });
      inst.controls = []; fit(); keep = keep || o.keep; o.keep = null;
      const api = makeApi(L);
      try { def.viz(api); } catch (err) { console.error('figure "' + def.title + '"', err); const v = api.viz; if (v) v.innerHTML = '<p class="figfail">This figure could not start. Reload the page to try again.</p>'; }
      if (keep) keep.forEach((v, i) => { const c = inst.controls[i]; if (c && c.value !== v) { try { c.set(v); } catch (e) {} } });
      if (window.ResizeObserver) { const ro = new ResizeObserver(() => { const f = L && L.frames[0]; if (!f) return; const s = f.wrap.clientWidth + 'x' + f.wrap.clientHeight; if (s !== L.size) { L.size = s; fit(); } }); L.frames.forEach((f) => ro.observe(f.wrap)); L.cleanups.push(() => ro.disconnect()); L.size = L.frames[0] ? L.frames[0].wrap.clientWidth + 'x' + L.frames[0].wrap.clientHeight : ''; }
      fit();
    }
    function tear() { if (!L) return; const l = L; L = null; l.loops.forEach((r) => r.stop()); l.cleanups.forEach((f) => { try { f(); } catch (e) { console.error(e); } }); }

    function makeApi(L) {
      const slideEl = o.el || host;
      const pick = (s) => host.querySelector(s) || slideEl.querySelector(s);
      const api = {
        slide: slideEl, $: pick, $$: (s) => [...host.querySelectorAll(s), ...(slideEl !== host ? [...slideEl.querySelectorAll(s)].filter((e) => !host.contains(e)) : [])],
        viz: host.querySelector('[data-viz]') || host.querySelector('.viz'), controls: host.querySelector('.controls'), readout: host.querySelector('.readout'),
        col: DFT.col, draw, num, cmap: DFT.cmap, rgba: DFT.rgba, reduceMotion,
        cleanup: (fn) => L.cleanups.push(fn),
        onStep: (fn) => { L.stepFns.push(fn); fn(stepAt, true); },
        out: (html) => { if (api.readout && api.readout._h !== html) { api.readout._h = html; api.readout.innerHTML = html.replace(/>([^<>]+)</g, (m, t) => '>' + DFT.mathHtml(t) + '<'); } },
      };
      api.canvas = function (h, opts = {}) {
        h = h || api.viz; const cv = document.createElement('canvas'); h.appendChild(cv);
        const c = { cv, ctx: richContext(cv.getContext('2d')), w: 0, h: 0, fns: [] };
        c.fit = () => {
          const w = h.clientWidth, hh = h.clientHeight, k = Math.min(3, Math.max(1, L.scale * (window.devicePixelRatio || 1)) * (opts.pixelRatio || 1));
          c.w = w; c.h = hh; c.k = k; cv.style.width = w + 'px'; cv.style.height = hh + 'px';
          cv.width = Math.max(1, Math.round(w * k)); cv.height = Math.max(1, Math.round(hh * k)); c.ctx.setTransform(k, 0, 0, k, 0, 0); c.fns.forEach((f) => f(c));
        };
        c.onResize = (fn) => c.fns.push(fn);
        c.pointer = (e) => { const r = cv.getBoundingClientRect(); return { x: ((e.clientX - r.left) / r.width) * c.w, y: ((e.clientY - r.top) / r.height) * c.h }; };
        c.fit(); L.resizeFns.push(c.fit); return c;
      };
      api.raf = function (fn) {
        let id = 0, last = 0, t = 0, warm = 3; const rec = { stop: () => { cancelAnimationFrame(id); L.loops.delete(rec); } };
        const tick = (now) => {
          const dt = last ? Math.max(0, Math.min(0.05, (now - last) / 1000)) : 0; last = now;
          if (running || warm > 0 || now < L.fresh) { warm--; t += dt; try { fn(t, dt); } catch (err) { console.error('figure "' + def.title + '"', err); rec.stop(); return; } }
          id = requestAnimationFrame(tick);
        };
        id = requestAnimationFrame(tick); L.loops.add(rec); return rec.stop;
      };
      const ctl = (p) => p || api.controls;
      const reg = (c) => { inst.controls.push(c); return c; };
      const touched = (c) => { if (inst.onControl) inst.onControl(c); };
      api.slider = function (s, parent) {
        const wrap = document.createElement('div'); wrap.className = 'ctl'; const id = 's' + Math.random().toString(36).slice(2, 8);
        wrap.innerHTML = `<label for="${id}">${DFT.mathHtml(s.label)}</label><output for="${id}"></output><input id="${id}" type="range" min="${s.min}" max="${s.max}" step="${s.step || (s.max - s.min) / 100}" value="${s.value}">`;
        ctl(parent).appendChild(wrap); const input = wrap.querySelector('input'), out = wrap.querySelector('output'), fmt = s.fmt || ((v) => (+v).toFixed(2));
        const paint = () => { wrap.style.setProperty('--p', (input.value - s.min) / (s.max - s.min)); out.innerHTML = DFT.mathHtml(String(fmt(+input.value)).replace(/^-/, '−')); };
        const c = reg({ label: s.label.replace(/<\/?su[bp]>/g, ''), input, el: wrap, get value() { return +input.value; }, set(v) { input.value = v; paint(); s.onInput && s.onInput(+input.value); } });
        input.addEventListener('input', () => { paint(); s.onInput && s.onInput(+input.value); touched(c); });
        paint(); return c;
      };
      api.seg = function (s, parent) {
        const wrap = document.createElement('div'); wrap.className = 'ctl seg'; wrap.setAttribute('role', 'group');
        if (s.label) { const l = document.createElement('span'); l.className = 'lab'; l.innerHTML = DFT.mathHtml(s.label); wrap.appendChild(l); }
        const box = document.createElement('div'); box.className = 'segbox'; wrap.appendChild(box); let val = s.value;
        const opts = s.options.map((p) => (typeof p === 'object' ? p : { value: p, label: String(p) }));
        const btns = opts.map((p) => { const b = document.createElement('button'); b.type = 'button'; b.innerHTML = DFT.mathHtml(p.label); b.onclick = () => { set(p.value); touched(c); }; box.appendChild(b); return b; });
        function set(v, silent) { val = v; btns.forEach((b, i) => { b.classList.toggle('on', opts[i].value === v); b.setAttribute('aria-pressed', opts[i].value === v); }); if (!silent && s.onChange) s.onChange(v); }
        set(val, true); ctl(parent).appendChild(wrap); const c = reg({ label: (s.label || '').replace(/<\/?su[bp]>/g, ''), el: wrap, get value() { return val; }, set }); return c;
      };
      api.button = function (label, onClick, s = {}, parent) {
        const b = document.createElement('button'); b.type = 'button'; b.className = 'act' + (s.primary ? ' primary' : ''); b.innerHTML = DFT.mathHtml(label);
        b.onclick = (e) => { onClick(e); touched({ label: b.textContent, button: true }); }; ctl(parent).appendChild(b); return b;
      };
      api.tex = function (t, latex, display) {
        t.textContent = display ? `\\[${latex}\\]` : `\\(${latex}\\)`;
        if (window.MathJax && MathJax.typesetPromise) { try { MathJax.typesetClear && MathJax.typesetClear([t]); } catch (e) {} MathJax.typesetPromise([t]).catch(() => {}); }
      };
      api.three = function (h, s = {}) {
        h = h || api.viz; const THREE = window.THREE;
        if (!THREE) { h.innerHTML = '<p class="figfail">The 3D library did not load. Check your connection and reload.</p>'; return null; }
        const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true }); renderer.setClearColor(0, 0);
        const cv = renderer.domElement; cv.className = 'gl'; h.appendChild(cv);
        const scene = new THREE.Scene(), camera = new THREE.PerspectiveCamera(s.fov || 40, 1, 0.01, 1000); camera.position.set(0, 0, s.z || 6);
        const root = new THREE.Group(); scene.add(root);
        const fit3 = () => {
          const w = h.clientWidth, hh = h.clientHeight; if (!w || !hh) return;
          renderer.setPixelRatio(Math.min(2.5, Math.max(1, L.scale * (window.devicePixelRatio || 1)))); renderer.setSize(w, hh, false); cv.style.width = w + 'px'; cv.style.height = hh + 'px';
          camera.aspect = w / hh; const need = s.minAspect || 1; camera.zoom = Math.min(1, camera.aspect / need); camera.updateProjectionMatrix();
        };
        fit3(); L.resizeFns.push(fit3);
        const st = { rx: s.rx != null ? s.rx : 0.35, ry: s.ry || 0, vx: 0, vy: 0, drag: false, auto: s.autoRotate !== false, lastUser: -1e9 };
        if (s.drag !== false) {
          cv.style.cursor = 'grab'; cv.style.touchAction = 'pan-y'; let px = 0, py = 0;
          cv.addEventListener('pointerdown', (e) => { st.drag = true; px = e.clientX; py = e.clientY; cv.setPointerCapture(e.pointerId); cv.style.cursor = 'grabbing'; });
          cv.addEventListener('pointermove', (e) => { if (!st.drag) return; const dx = e.clientX - px, dy = e.clientY - py; px = e.clientX; py = e.clientY; st.vy = dx * 0.006; st.vx = dy * 0.006; st.ry += st.vy; st.rx += st.vx; st.lastUser = performance.now(); });
          const up = () => { st.drag = false; cv.style.cursor = 'grab'; }; cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
        }
        const T = { THREE, scene, camera, renderer, root, state: st };
        T.render = function (dt = 0.016) {
          if (!st.drag) { st.vx *= 0.94; st.vy *= 0.94; st.rx += st.vx; st.ry += st.vy; if (st.auto && !reduceMotion && performance.now() - st.lastUser > 2500) st.ry += dt * (s.spin || 0.18); }
          st.rx = Math.max(-1.4, Math.min(1.4, st.rx)); root.rotation.set(st.rx, st.ry, 0); renderer.render(scene, camera);
        };
        L.cleanups.push(() => { scene.traverse((ob) => { if (ob.geometry) ob.geometry.dispose(); if (ob.material) [].concat(ob.material).forEach((m) => m.dispose()); }); renderer.dispose(); try { renderer.forceContextLoss(); } catch (e) {} });
        return T;
      };
      return api;
    }

    inst.run = (v) => { running = v; };
    inst.step = (n) => { stepAt = n; if (L) L.stepFns.forEach((f) => { try { f(n, false); } catch (e) { console.error(e); } }); };
    inst.rebuild = () => { const keep = inst.controls.map((c) => c.value); tear(); build(keep); };
    inst.destroy = () => { tear(); };
    /** value of the control whose label starts with the given text */
    inst.get = (label) => { const c = inst.controls.find((x) => x.label.startsWith(label)); return c ? c.value : undefined; };
    build();
    return inst;
  };
})();
