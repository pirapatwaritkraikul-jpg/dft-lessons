/* DFT interactive lessons — page runtime (home page + lesson pages).
 * Reuses the slide definitions registered by js/chNN.js through DFT.chapter(); each slide becomes a lesson
 * section with an explanation column and a live figure. Only one figure runs at a time (the one in view). */
(function () {
  'use strict';
  const DFT = window.DFT;
  const LOGICAL = { split: [840, 744], wide: [968, 744], full: [1456, 600] };
  const DEFAULT_PANEL = '<div class="viz" data-viz></div><div class="readout"></div><div class="controls"></div>';
  const reduce = DFT.reduceMotion;
  const base = document.documentElement.dataset.base || '';
  const store = {
    get(k, d) { try { const v = localStorage.getItem(k); return v == null ? d : JSON.parse(v); } catch (e) { return d; } },
    set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); } catch (e) {} },
  };
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const pad = (n) => String(n).padStart(2, '0');
  const slugify = (s) => String(s).toLowerCase().replace(/<[^>]+>/g, '').replace(/&[a-z#0-9]+;/g, ' ').replace(/[–—−]/g, '-').normalize('NFKD').replace(/[^\w\s-]/g, '').trim().replace(/\s+/g, '-').slice(0, 48) || 'section';

  /* ---------------------------------------------------------------- shared chrome */
  const ICON = {
    sun: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"><circle cx="12" cy="12" r="4.2"/><path d="M12 2.5v2.2M12 19.3v2.2M4.6 4.6l1.6 1.6M17.8 17.8l1.6 1.6M2.5 12h2.2M19.3 12h2.2M4.6 19.4l1.6-1.6M17.8 6.2l1.6-1.6"/></svg>',
    moon: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"><path d="M20 14.6A8.2 8.2 0 0 1 9.4 4a8.2 8.2 0 1 0 10.6 10.6Z"/></svg>',
    slides: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"><rect x="3" y="4.5" width="18" height="12" rx="2"/><path d="M12 16.5v3.5M8 20h8"/></svg>',
    grid: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8"><rect x="3.5" y="3.5" width="7" height="7" rx="1.6"/><rect x="13.5" y="3.5" width="7" height="7" rx="1.6"/><rect x="3.5" y="13.5" width="7" height="7" rx="1.6"/><rect x="13.5" y="13.5" width="7" height="7" rx="1.6"/></svg>',
  };
  function isDark() { return document.documentElement.dataset.theme === 'dark'; }
  function themeButton() {
    const b = document.createElement('button'); b.type = 'button'; b.className = 'tb-btn'; b.setAttribute('aria-label', 'Switch colour theme');
    const paint = () => { b.innerHTML = (isDark() ? ICON.sun : ICON.moon) + `<span class="lbl">${isDark() ? 'Light' : 'Dark'}</span>`; };
    b.onclick = () => { const t = isDark() ? 'light' : 'dark'; document.documentElement.dataset.theme = t; store.set('dft-theme', t); paint(); };
    paint(); return b;
  }
  function topbar(crumb) {
    const h = document.createElement('header'); h.className = 'topbar';
    h.innerHTML = `<div class="wrap"><a class="brand" href="${base}index.html"><span class="mark"></span>DFT <small>2304517</small></a>
      <div class="crumb">${crumb || ''}</div><span class="spacer"></span>
      <a class="tb-btn" href="${base}index.html#lessons">${ICON.grid}<span class="lbl">Lessons</span></a>
      <a class="tb-btn" href="${base}slides/index.html">${ICON.slides}<span class="lbl">Slide mode</span></a>
      <span data-theme-slot></span></div><div class="progress-line"></div>`;
    h.querySelector('[data-theme-slot]').replaceWith(themeButton());
    document.body.prepend(h);
    const line = h.querySelector('.progress-line');
    const onScroll = () => { const d = document.documentElement, p = d.scrollTop / Math.max(1, d.scrollHeight - d.clientHeight); line.style.setProperty('--p', (p * 100).toFixed(1) + '%'); };
    window.addEventListener('scroll', onScroll, { passive: true }); onScroll();
    return h;
  }
  function footer() {
    const f = document.createElement('footer'); f.className = 'footer';
    f.innerHTML = `<div class="wrap"><span>Density Functional Theory · 2304517 · interactive lessons built from the course lecture notes</span><span><a href="${base}index.html#lessons">All lessons</a> · <a href="${base}slides/index.html">Slide mode</a></span></div>`;
    document.body.appendChild(f);
  }
  function reveal(root) {
    const els = [...(root || document).querySelectorAll('.reveal')];
    if (!('IntersectionObserver' in window) || reduce) { els.forEach((e) => e.classList.add('in')); return; }
    const io = new IntersectionObserver((ents) => ents.forEach((en) => { if (en.isIntersecting) { en.target.classList.add('in'); io.unobserve(en.target); } }), { rootMargin: '0px 0px -8% 0px' });
    els.forEach((e) => io.observe(e));
  }
  /** Tiny canvas+loop helper for decorative hero backgrounds (not counted as the live figure). */
  function miniApi(host) {
    const loops = []; let visible = true;
    const api = {
      viz: host, reduceMotion: reduce,
      canvas(h, o = {}) {
        h = h || host; const cv = document.createElement('canvas'); h.appendChild(cv);
        const c = { cv, ctx: cv.getContext('2d'), w: 0, h: 0 };
        c.fit = () => { const w = h.clientWidth, hh = h.clientHeight, k = Math.min(2, window.devicePixelRatio || 1) * (o.pixelRatio || 1); c.w = w; c.h = hh; cv.style.width = w + 'px'; cv.style.height = hh + 'px'; cv.width = Math.max(1, w * k | 0); cv.height = Math.max(1, hh * k | 0); c.ctx.setTransform(k, 0, 0, k, 0, 0); };
        c.fit(); window.addEventListener('resize', c.fit); return c;
      },
      raf(fn) { const t0 = performance.now(); let last = t0; const tick = (now) => { if (visible) fn(Math.max(0, (now - t0) / 1000), Math.max(0, Math.min(0.05, (now - last) / 1000))); last = Math.max(last, now); requestAnimationFrame(tick); }; requestAnimationFrame(tick); },
    };
    if ('IntersectionObserver' in window) new IntersectionObserver((e) => { visible = e[0].isIntersecting; }).observe(host);
    return api;
  }
  function typeset(el) {
    if (!el || el._ts) return; el._ts = true;
    if (window.MathJax && MathJax.typesetPromise) MathJax.typesetPromise([el]).catch(() => {});
    else (DFT._mathQueue = DFT._mathQueue || []).push(el), (el._ts = false);
  }
  DFT.mathReady = function () { (DFT._mathQueue || []).splice(0).forEach((el) => typeset(el)); document.querySelectorAll('[data-math-now]').forEach((el) => typeset(el)); if (DFT._onMath) DFT._onMath(); };

  /* ---------------------------------------------------------------- lesson page */
  DFT.startLesson = function (n) {
    document.documentElement.classList.add('js');
    const ch = DFT._chapters.find((c) => c.n === n);
    const meta = (window.LESSONS || []).find((l) => l.n === n) || { title: ch.title, goal: '', takeaways: [], quiz: [] };
    document.title = `${n}. ${meta.title} · DFT interactive lessons`;
    topbar(`<b>Lesson ${n}</b> · ${esc(meta.title)}`);

    // hero
    const hero = document.createElement('section'); hero.className = 'hero lesson-hero';
    const slides = ch.slides || [];
    const nFig = slides.filter((s) => s.viz && s.layout !== 'text').length;
    hero.innerHTML = `<div class="hero-viz"></div><div class="wrap"><div class="num">${pad(n)}</div>
      <div class="eyebrow"><b>Lesson ${n}</b> of 12 · Density Functional Theory</div>
      <h1>${esc(meta.title)}</h1>
      <div class="chips">${(ch.outline || []).map((o) => `<span>${esc(o)}</span>`).join('')}</div>
      <div class="meta"><span>${slides.length} sections</span><span>${nFig} interactive figures</span><span>≈ ${Math.max(15, slides.length * 5)} min</span><span>${meta.quiz.length}-question check</span></div></div>`;
    document.body.appendChild(hero);
    DFT.ambient(miniApi(hero.querySelector('.hero-viz')), n);

    // body
    const main = document.createElement('main'); main.className = 'wrap lesson-grid'; main.id = 'top';
    const toc = document.createElement('nav'); toc.className = 'toc'; toc.setAttribute('aria-label', 'Lesson contents');
    const content = document.createElement('div'); content.className = 'lesson-content';
    content.innerHTML = `<p class="goal reveal">${esc(meta.goal)}</p>`;
    main.append(toc, content); document.body.appendChild(main);

    const seenKey = `dft-seen-${n}`, seen = new Set(store.get(seenKey, []));
    store.set(`dft-total-${n}`, slides.length);
    const secs = [];
    const usedIds = new Set();
    slides.forEach((def, i) => {
      const layout = def.layout || 'split';
      const hasFig = !!def.viz && layout !== 'text' && LOGICAL[layout];
      let id = slugify(def.title); while (usedIds.has(id)) id += '-x'; usedIds.add(id);
      const el = document.createElement('section');
      el.className = `sec ${hasFig ? (layout === 'split' ? '' : layout) : 'textonly'} reveal`; el.id = id;
      const body = DFT.safeMath(def.html || '');
      const [W, H] = hasFig ? LOGICAL[layout] : [0, 0];
      el.innerHTML = `<div class="sec-text"><div class="sec-head"><span class="sec-num">${n}.${i + 1}</span></div><h2>${def.title}</h2>${body}</div>` +
        (hasFig ? `<div class="figure"><div class="fig-bar"><span class="live-dot"><i></i>Interactive figure</span><span><button type="button" data-act="expand" aria-label="Expand figure">Expand ⤢</button></span></div>
          <div class="fig-frame"><div class="fig-stage col-viz" style="width:${W}px;height:${H}px">${DFT.safeMath(def.panel != null ? def.panel : DEFAULT_PANEL)}</div>
          <div class="fig-idle"><div class="play"><i>▶</i><span>Scroll here or tap to run</span></div></div></div>
          <div class="fig-hint">On a phone: tap Expand ⤢ or pinch to zoom into the figure.</div></div>` : '');
      content.appendChild(el);
      const s = { el, def, i, id, W, H, hasFig, layout, stepAt: 0, panelHTML: hasFig ? el.querySelector('.fig-stage').innerHTML : '', steps: [...el.querySelectorAll('.sec-text .step, .fig-stage .step')], fig: el.querySelector('.figure'), scale: 1 };
      if (hasFig && el.querySelector('.sec-text').scrollHeight > 900) el.classList.add('tall-text');
      if (s.steps.length) addStepper(s);
      secs.push(s);
    });

    // takeaways, quiz, pager
    const tk = document.createElement('section'); tk.className = 'takeaways reveal'; tk.id = 'takeaways';
    tk.innerHTML = `<div class="block-title"><span>Summary</span><h2>Key takeaways</h2></div><ul>${meta.takeaways.map((t) => `<li>${esc(t)}</li>`).join('')}</ul>`;
    content.appendChild(tk);
    const qz = buildQuiz(n, meta.quiz); content.appendChild(qz);
    const pager = document.createElement('nav'); pager.className = 'pager';
    const prev = n > 1 ? (window.LESSONS || [])[n - 2] : null, next = n < 12 ? (window.LESSONS || [])[n] : null;
    pager.innerHTML = (prev ? `<a href="${pad(n - 1)}.html"><small>← Lesson ${n - 1}</small><b>${esc(prev.title)}</b></a>` : `<a href="${base}index.html#lessons"><small>← Home</small><b>All lessons</b></a>`) +
      (next ? `<a class="next" href="${pad(n + 1)}.html"><small>Lesson ${n + 1} →</small><b>${esc(next.title)}</b></a>` : `<a class="next" href="${base}index.html#lessons"><small>Finished →</small><b>Back to all lessons</b></a>`);
    content.appendChild(pager);
    footer();

    // contents sidebar
    toc.innerHTML = `<h4>In this lesson</h4><ol>${secs.map((s) => `<li><a href="#${s.id}" data-id="${s.id}" class="${seen.has(s.id) ? 'seen' : ''}"><span>${n}.${s.i + 1}</span>${s.def.title}</a></li>`).join('')}</ol>
      <div class="toc-extra"><a href="#takeaways">Key takeaways</a><a href="#quiz">Check your understanding</a></div>`;
    typeset(toc); typeset(hero);

    // live-figure state (declared before the first fit, which reads it)
    let live = null; const ratio = new Map(); let pickT = 0;

    // figure scaling
    function fitFigure(s, availW, availH) {
      if (!s.hasFig) return;
      const frame = s.el.querySelector('.fig-frame') || s.fig.querySelector('.fig-frame'), stage = s.fig.querySelector('.fig-stage');
      const cs = getComputedStyle(s.fig), padX = parseFloat(cs.paddingLeft) + parseFloat(cs.paddingRight);
      const w = availW != null ? availW : s.fig.clientWidth - padX;
      let k = w / s.W; if (availH != null) k = Math.min(k, availH / s.H);
      k = Math.max(0.2, Math.min(1.25, k));
      s.scale = k; stage.style.transform = `scale(${k})`;
      frame.style.width = availH != null ? s.W * k + 'px' : ''; frame.style.margin = availH != null ? '0 auto' : '';
      frame.style.height = s.H * k + 'px';
      if (live === s) { DFT.scale = k; DFT._resizeLive(); }
    }
    let modal = null;
    const fitAll = () => secs.forEach((s) => { if (!(modal && modal.s === s)) fitFigure(s); });
    fitAll();
    window.addEventListener('resize', () => { fitAll(); if (modal) fitModal(); });
    if (window.ResizeObserver) { const ro = new ResizeObserver(() => fitAll()); ro.observe(content); }

    // live figure management
    function deactivate() {
      if (!live) return; const s = live; live = null;
      DFT._unmount();
      s.fig.classList.remove('live');
      // put the panel back exactly as authored (some panels keep their own elements inside the viz box)
      s.fig.querySelector('.fig-stage').innerHTML = s.panelHTML;
    }
    function activate(s) {
      if (!s || !s.hasFig || live === s) return;
      deactivate(); live = s;
      typeset(s.el);
      DFT.scale = s.scale;
      s.fig.classList.add('live');
      try { DFT._mount({ el: s.el, def: s.def, stepAt: s.stepAt, steps: s.steps }); }
      catch (err) { console.error('figure error', s.id, err); const v = s.el.querySelector('.fig-stage [data-viz], .fig-stage .viz'); if (v) v.insertAdjacentHTML('beforeend', `<div class="hud"><span style="color:var(--hot)">Figure error: ${esc(err.message || err)}</span></div>`); }
      markSeen(s);
    }
    let manual = null; // a figure the reader started by hand stays live until it is mostly scrolled away
    function pick() {
      if (modal) return;
      if (manual && live === manual && (ratio.get(manual) || 0) >= 0.2) return;
      manual = null;
      let best = null, br = 0;
      secs.forEach((s) => { const r = ratio.get(s) || 0; if (r > br) { br = r; best = s; } });
      if (best && br >= 0.35) activate(best);
      else if (live && (ratio.get(live) || 0) < 0.08) deactivate();
    }
    if ('IntersectionObserver' in window) {
      const io = new IntersectionObserver((ents) => {
        ents.forEach((en) => { const s = secs.find((x) => x.fig === en.target); if (s) ratio.set(s, en.isIntersecting ? en.intersectionRatio : 0); });
        clearTimeout(pickT); pickT = setTimeout(pick, 160);
      }, { threshold: [0, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 1] });
      secs.forEach((s) => s.hasFig && io.observe(s.fig));
      // typeset a little ahead of the reader
      const tio = new IntersectionObserver((ents) => ents.forEach((en) => { if (en.isIntersecting) { typeset(en.target); tio.unobserve(en.target); } }), { rootMargin: '900px 0px' });
      secs.forEach((s) => tio.observe(s.el)); tio.observe(tk); tio.observe(qz);
      // contents highlight
      const sio = new IntersectionObserver((ents) => ents.forEach((en) => { if (en.isIntersecting) { const a = toc.querySelector(`a[data-id="${en.target.id}"]`); toc.querySelectorAll('a.on').forEach((x) => x.classList.remove('on')); if (a) a.classList.add('on'); } }), { rootMargin: '-35% 0px -60% 0px' });
      secs.forEach((s) => sio.observe(s.el));
    } else secs.forEach((s) => typeset(s.el));
    secs.forEach((s) => { if (!s.hasFig) return; s.fig.querySelector('.fig-idle').addEventListener('click', () => { manual = s; activate(s); }); s.fig.querySelector('[data-act="expand"]').addEventListener('click', () => (modal ? closeModal() : openModal(s))); });
    function markSeen(s) { if (seen.has(s.id)) return; seen.add(s.id); store.set(seenKey, [...seen]); const a = toc.querySelector(`a[data-id="${s.id}"]`); if (a) a.classList.add('seen'); }
    // text-only sections count as seen when read
    if ('IntersectionObserver' in window) { const rio = new IntersectionObserver((ents) => ents.forEach((en) => { if (en.isIntersecting) { const s = secs.find((x) => x.el === en.target); if (s && !s.hasFig) markSeen(s); } }), { threshold: 0.6 }); secs.forEach((s) => rio.observe(s.el)); }

    // expand to full screen
    function openModal(s) {
      activate(s);
      const ph = document.createComment('figure'); s.fig.before(ph);
      const m = document.createElement('div'); m.className = 'fig-modal'; m.setAttribute('role', 'dialog'); m.setAttribute('aria-label', 'Expanded figure');
      document.body.appendChild(m); m.appendChild(s.fig);
      s.fig.querySelector('[data-act="expand"]').textContent = 'Close ✕';
      modal = { s, ph, m }; document.body.style.overflow = 'hidden';
      m.addEventListener('click', (e) => { if (e.target === m) closeModal(); });
      fitModal();
    }
    function fitModal() { const { s, m } = modal; const fr = s.fig.querySelector('.fig-frame'); fr.style.height = '0px'; const bar = s.fig.querySelector('.fig-bar'); const small = m.clientWidth < 700; const aw = m.clientWidth - (small ? 24 : 60), ah = m.clientHeight - bar.offsetHeight - (small ? 30 : 70); fitFigure(s, aw, ah); }
    function closeModal() {
      if (!modal) return; const { s, ph, m } = modal; modal = null;
      ph.replaceWith(s.fig); m.remove(); document.body.style.overflow = '';
      s.fig.querySelector('[data-act="expand"]').textContent = 'Expand ⤢';
      fitFigure(s); s.fig.scrollIntoView({ block: 'center' });
    }
    document.addEventListener('keydown', (e) => { if (e.key === 'Escape' && modal) closeModal(); });

    // step-by-step reveals
    function addStepper(s) {
      s.steps.forEach((x) => x.classList.add('pending'));
      const bar = document.createElement('div'); bar.className = 'stepper';
      bar.innerHTML = `<button type="button" class="pbtn primary">Next step ▸</button><button type="button" class="pbtn" aria-label="Reset steps">↺</button><span class="cite"></span>`;
      s.el.querySelector('.sec-text').appendChild(bar);
      const [nx, rs, lab] = bar.children;
      const apply = (k) => {
        s.stepAt = k; s.steps.forEach((x, j) => x.classList.toggle('pending', j >= k));
        nx.disabled = k >= s.steps.length; lab.textContent = `step ${k} of ${s.steps.length}`;
        nx.textContent = k >= s.steps.length ? 'All steps shown' : 'Next step ▸';
        if (live === s) DFT._stepLive(s, k); else activate(s);
      };
      nx.onclick = () => apply(Math.min(s.steps.length, s.stepAt + 1));
      rs.onclick = () => apply(0);
      lab.textContent = `step 0 of ${s.steps.length}`;
    }

    reveal(document);
    if (location.hash) { const t = document.getElementById(location.hash.slice(1)); if (t) setTimeout(() => t.scrollIntoView(), 50); }
  };

  /* ---------------------------------------------------------------- quiz */
  function buildQuiz(n, items) {
    const box = document.createElement('section'); box.className = 'quiz reveal'; box.id = 'quiz';
    const best = store.get(`dft-quiz-${n}`, null);
    box.innerHTML = `<div class="block-title"><span>Self-check</span><h2>Check your understanding</h2></div>` +
      items.map((q, i) => `<div class="q" data-i="${i}"><h3><span>${i + 1}.</span>${esc(q.q)}</h3><div class="opts">${q.options.map((o, j) => `<button type="button" class="opt" data-j="${j}"><b>${'ABCD'[j]}</b>${esc(o)}</button>`).join('')}</div></div>`).join('') +
      `<div class="score">${best != null ? `Best score so far: <b>${best}</b> / ${items.length}` : 'Pick an answer for each question to see the explanation.'}</div>`;
    let answered = 0, right = 0;
    box.addEventListener('click', (e) => {
      const b = e.target.closest('.opt'); if (!b) return;
      const qd = b.closest('.q'), q = items[+qd.dataset.i], j = +b.dataset.j;
      qd.querySelectorAll('.opt').forEach((o) => { o.disabled = true; if (+o.dataset.j === q.answer) o.classList.add('right'); });
      const ok = j === q.answer; if (!ok) b.classList.add('wrong');
      qd.insertAdjacentHTML('beforeend', `<div class="why ${ok ? '' : 'bad'}"><b>${ok ? 'Correct.' : 'Not quite.'}</b> ${esc(q.why)}</div>`);
      answered++; if (ok) right++;
      if (answered === items.length) {
        const prevBest = store.get(`dft-quiz-${n}`, 0); store.set(`dft-quiz-${n}`, Math.max(prevBest || 0, right));
        box.querySelector('.score').innerHTML = `You scored <b>${right}</b> / ${items.length}. <button type="button" class="pbtn" data-retry>Try again</button>`;
      }
    });
    box.addEventListener('click', (e) => { if (e.target.closest('[data-retry]')) { const fresh = buildQuiz(n, items); fresh.classList.add('in'); box.replaceWith(fresh); } });
    return box;
  }

  /* ---------------------------------------------------------------- home page */
  DFT.startHome = function () {
    document.documentElement.classList.add('js');
    topbar('');
    const L = window.LESSONS || [];
    const hero = document.createElement('section'); hero.className = 'hero home-hero';
    hero.innerHTML = `<div class="hero-viz" data-viz></div><div class="wrap">
        <div class="eyebrow"><b>2304517</b> · Interactive lessons</div>
        <h1>Density Functional <span>Theory</span></h1>
        <p class="lead">From the many-body Schrödinger equation to calculations on real materials, in twelve lessons. Every figure runs the equation next to it, so you can move a slider and watch the physics change.</p>
        <div class="cta-row"><a class="cta primary" href="lessons/01.html">Start lesson 1 →</a><a class="cta ghost" href="#lessons">Browse lessons</a><a class="cta ghost" href="slides/index.html">Slide mode</a></div>
      </div><div class="t00-label"></div>`;
    document.body.appendChild(hero);
    const main = document.createElement('main'); main.className = 'wrap';
    main.innerHTML = `<div class="how">
        <div class="reveal"><i>1</i><div><h3>Read</h3><p>Each section explains one idea in a few lines, with the key equation beside it.</p></div></div>
        <div class="reveal"><i>2</i><div><h3>Play</h3><p>Drag sliders, press play, rotate 3D views. The figure in view runs live; expand it to full screen.</p></div></div>
        <div class="reveal"><i>3</i><div><h3>Check</h3><p>Finish with the key takeaways and a three-question self-check. Your progress is saved in this browser.</p></div></div>
      </div>
      <div id="lessons"></div>`;
    document.body.appendChild(main);
    const parts = [
      ['Part I', 'Foundations', 'Quantum mechanics of many electrons, and why solving it directly is hopeless.', [1, 2, 3, 4, 5]],
      ['Part II', 'Density functional theory', 'From the density as the basic variable to Kohn–Sham, exchange–correlation and spin.', [6, 7, 8, 9, 10]],
      ['Part III', 'DFT in practice', 'What DFT cannot do, and the numerical choices behind every real calculation.', [11, 12]],
    ];
    const host = main.querySelector('#lessons');
    parts.forEach(([k, t, p, ns]) => {
      const sec = document.createElement('section'); sec.className = 'part';
      sec.innerHTML = `<div class="part-head reveal"><span>${k}</span><h2>${t}</h2><p>${p}</p></div><div class="cards">${ns.map((n) => {
        const l = L[n - 1] || { title: 'Lesson ' + n, goal: '' };
        const seen = store.get(`dft-seen-${n}`, []).length, tot = store.get(`dft-total-${n}`, 0), qb = store.get(`dft-quiz-${n}`, null);
        const pct = tot ? Math.round((100 * Math.min(seen, tot)) / tot) : 0;
        const status = tot && seen ? `${Math.min(seen, tot)} of ${tot} sections${qb != null ? ` · quiz ${qb}/3` : ''}` : 'Not started';
        return `<a class="lcard reveal" href="lessons/${pad(n)}.html"><span class="n">${pad(n)}</span><span class="k">Lesson ${n}</span><h3>${esc(l.title)}</h3><p>${esc(l.goal)}</p><div class="foot"><span>${status}</span><span class="bar"><i style="--p:${pct}%"></i></span></div></a>`;
      }).join('')}</div>`;
      host.appendChild(sec);
    });
    footer();
    // 3D tilt on lesson cards
    if (!reduce) document.querySelectorAll('.lcard').forEach((c) => {
      c.addEventListener('pointermove', (e) => { const r = c.getBoundingClientRect(), x = (e.clientX - r.left) / r.width, y = (e.clientY - r.top) / r.height; c.style.setProperty('--ry', ((x - 0.5) * 8).toFixed(2) + 'deg'); c.style.setProperty('--rx', ((0.5 - y) * 8).toFixed(2) + 'deg'); c.style.setProperty('--mx', x * 100 + '%'); c.style.setProperty('--my', y * 100 + '%'); });
      c.addEventListener('pointerleave', () => { c.style.setProperty('--rx', '0deg'); c.style.setProperty('--ry', '0deg'); });
    });
    // live 3D orbital in the hero (paused while scrolled away)
    const title = (DFT._chapters.find((c) => c.n === 0) || { slides: [] }).slides[0];
    if (title && title.viz) {
      DFT.scale = 1;
      const slide = { el: hero, def: title, stepAt: 0, steps: [] };
      let on = false;
      const start = () => { if (on) return; on = true; try { DFT._mount(slide); } catch (e) { console.error(e); } };
      const stop = () => { if (!on) return; on = false; DFT._unmount(); hero.querySelector('.hero-viz').innerHTML = ''; };
      if ('IntersectionObserver' in window) new IntersectionObserver((e) => (e[0].isIntersecting ? start() : stop()), { threshold: 0.05 }).observe(hero); else start();
      window.addEventListener('resize', () => DFT._resizeLive());
    }
    reveal(document);
  };
})();
