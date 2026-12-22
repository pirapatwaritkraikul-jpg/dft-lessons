/* DFT lessons v3 — pages: DFT.home() and DFT.lesson(n) */
(function () {
  'use strict';
  const DFT = window.DFT, L = window.LESSONS, IX = window.INDEX, root = document.documentElement, calm = DFT.reduceMotion;
  const store = { get(k, d) { try { const v = localStorage.getItem('dft3-' + k); return v == null ? d : JSON.parse(v); } catch (e) { return d; } }, set(k, v) { try { localStorage.setItem('dft3-' + k, JSON.stringify(v)); } catch (e) {} } };
  const esc = (s) => String(s).replace(/&(?!\w+;)/g, '&amp;').replace(/</g, '&lt;');
  const rich = (s) => esc(s).replace(/_([A-Za-z]+)/g, '<sub>$1</sub>').replace(/\^\{([^}]*)\}/g, '<sup>$1</sup>').replace(/\^\(([^)]*)\)/g, '<sup>$1</sup>');
  const textMath = (h) => h.split(/(\\\([\s\S]*?\\\)|\\\[[\s\S]*?\\\]|<[^>]+>)/).map((t, i) => (i % 2 ? t : DFT.mathHtml(t))).join(''); // scripts in running text; TeX and tags untouched
  const file = (n) => String(n).padStart(2, '0') + '.html', $ = (h) => { const t = document.createElement('template'); t.innerHTML = h.trim(); return t.content.firstChild; };
  const themed = [], clamp = (v, a, b) => Math.max(a, Math.min(b, v)), dark = () => DFT.theme === 'dark';
  const ICON = { sun: '<circle cx="12" cy="12" r="4.2"/><path d="M12 2.5v2.4M12 19.1v2.4M2.5 12h2.4M19.1 12h2.4M5.3 5.3 7 7M17 17l1.7 1.7M18.7 5.3 17 7M7 17l-1.7 1.7"/>', moon: '<path d="M20 14.2A8.3 8.3 0 0 1 9.8 4a8.3 8.3 0 1 0 10.2 10.2z"/>', find: '<circle cx="10.6" cy="10.6" r="6.6"/><path d="m15.6 15.6 5 5"/>', close: '<path d="M5 5l14 14M19 5 5 19"/>', grow: '<path d="M4 9.5V4h5.5M20 14.5V20h-5.5M4 4l6.2 6.2M20 20l-6.2-6.2"/>', go: '<path d="M4 12h15M13 6l6 6-6 6"/>', list: '<path d="M4 7h16M4 12h16M4 17h10"/>' };
  const svg = (k) => `<svg viewBox="0 0 24 24" aria-hidden="true">${ICON[k]}</svg>`;

  /* colour: the lesson tone sets page, stage and ground; text versions are pushed until they read clearly */
  function paint(n) {
    const t = DFT.tones[n - 1], c = DFT.setTheme(DFT.theme, t), S = (k, v) => root.style.setProperty(k, v);
    let tone = dark() ? DFT.mix(t, '#ffffff', 0.18) : t; for (let k = 0; k < 14 && DFT.contrast(tone, c.stage) < (dark() ? 5 : 4.6); k++) tone = DFT.mix(tone, dark() ? '#ffffff' : '#000000', 0.1);
    S('--page', c.page); S('--stage', c.stage); S('--raised', c.raised); S('--ground', c.ground); S('--on', DFT.on(c.ground)); S('--tone', tone); S('--on-tone', DFT.on(tone)); S('--line', DFT.col.line);
  }
  const groundOf = (n) => DFT.groundOf(DFT.theme, DFT.tones[n - 1]);
  const dress = (S, n) => { S.ground(groundOf(n)); S.material(dark() ? '#dfe1ea' : '#f7f6f3', dark() ? '#0f1016' : '#1a1c26', 1); };
  function themeButton() {
    const b = $('<button type="button" class="pill icon"></button>'), face = () => { b.innerHTML = svg(dark() ? 'sun' : 'moon'); b.setAttribute('aria-label', dark() ? 'Switch to light theme' : 'Switch to dark theme'); b.title = b.getAttribute('aria-label'); };
    b.onclick = () => { const go = () => { DFT.theme = root.dataset.theme = dark() ? 'light' : 'dark'; store.set('theme', DFT.theme); face(); themed.forEach((f) => f()); }; if (document.startViewTransition && !calm) document.startViewTransition(go); else go(); };
    face(); return b;
  }

  /* the index: search across every section of the course */
  let index = null;
  function openIndex() {
    if (!index) {
      index = $(`<dialog class="index" aria-label="All lessons and sections"><div class="find"><input type="search" placeholder="Find a topic" aria-label="Find a topic" autocomplete="off" spellcheck="false"><button type="button" class="pill icon" aria-label="Close">${svg('close')}</button></div><div class="all">${IX.map((l) => `<section data-n="${l.n}"><a class="L" href="${file(l.n)}">${l.n}. ${esc(l.title)}</a>${l.sections.map((s, i) => `<a href="${file(l.n)}#s${i + 1}"><span>${l.n}.${i + 1}</span><b style="font-weight:400">${s}</b></a>`).join('')}</section>`).join('')}<p class="none" hidden>Nothing matches. Try a shorter word, such as “hole” or “band”.</p></div></dialog>`);
      document.body.appendChild(index); const inp = index.querySelector('input'), secs = [...index.querySelectorAll('section')], none = index.querySelector('.none'); let first = null;
      const plain = (s) => s.toLowerCase().normalize('NFKD').replace(/[\u0300-\u036f’']/g, '').replace(/[–—-]/g, ' ');
      const run = () => { const q = plain(inp.value).split(/\s+/).filter(Boolean); if (first) first.classList.remove('first'); first = null; secs.forEach((s) => { const head = s.querySelector('.L'), H = plain(head.textContent), whole = q.length && q.every((w) => H.includes(w)); let any = !q.length || whole; s.querySelectorAll('a:not(.L)').forEach((a) => { const T = plain(a.textContent) + ' ' + H, ok = !q.length || whole || (q.every((w) => T.includes(w)) && q.some((w) => plain(a.textContent).includes(w))); a.hidden = !ok; if (ok) { any = true; if (q.length && !first) first = a; } }); s.hidden = !any; }); if (first) first.classList.add('first'); none.hidden = secs.some((s) => !s.hidden); };
      inp.addEventListener('input', run); inp.addEventListener('keydown', (e) => { if (e.key === 'Enter' && first) first.click(); });
      index.querySelector('button').onclick = () => index.close(); index.addEventListener('click', (e) => { if (e.target.closest('a')) index.close(); });
      const tint = () => secs.forEach((s) => { let c = DFT.tones[s.dataset.n - 1]; for (let k = 0; k < 14 && DFT.contrast(c, DFT.col.ink) < 4.6; k++) c = DFT.mix(c, dark() ? '#ffffff' : '#000000', 0.12); s.style.setProperty('--c', c); }); tint(); themed.push(tint);
    }
    index.showModal(); const inp = index.querySelector('input'); if (matchMedia('(hover:hover)').matches) { inp.focus(); inp.select(); } else index.querySelector('button').focus();
  }
  addEventListener('keydown', (e) => { if (e.key === '/' && !/INPUT|TEXTAREA/.test(e.target.tagName) && !e.ctrlKey && !e.metaKey) { e.preventDefault(); openIndex(); } });

  /** a slider that moves the cutting plane */
  function slicer(get) {
    const LO = 1.05, HI = -0.75, w = $('<div class="ctl"><label for="cut">Cut deeper</label><input id="cut" type="range" min="0" max="100" step="0.5"></div>'), i = w.querySelector('input');
    const put = (c) => { const v = clamp(((LO - c) / (LO - HI)) * 100, 0, 100); i.value = v; w.style.setProperty('--p', v / 100); };
    i.addEventListener('input', () => { const S = get(); w.style.setProperty('--p', i.value / 100); if (S) { S.held = true; S.cut = LO + (HI - LO) * (i.value / 100); } w.dispatchEvent(new Event('use')); });
    return { el: w, put };
  }
  const captionOf = (i) => { const f = DFT.fields[i]; return `${DFT.mathHtml(f.what)}<i>${DFT.mathHtml(f.eq)}</i>`; };

  /* ---------------------------------------------------------------- home */
  DFT.home = function () {
    let cur = clamp(store.get('last', 6), 1, 12) - 1, auto = !calm, timer = 0; paint(cur + 1);
    const done = (n) => { const s = store.get('seen-' + n, []).length, t = IX[n - 1].sections.length; return s ? (s >= t ? 'read' : `${s} of ${t}`) : ''; };
    const main = $(`<main class="home on-ground"><header><span>Course 2304517</span></header><h1>Density Functional Theory</h1>
      <ol class="pick">${L.map((l, i) => `<li><a href="${file(l.n)}" data-i="${i}"><span class="n">${l.n}</span><span>${esc(l.title)}</span><span class="s">${done(l.n)}</span></a></li>`).join('')}</ol>
      <div class="about"><p class="goal"></p><p class="caption"></p><a class="pill solid" href="#"></a></div></main>`);
    document.body.appendChild(main);
    const head = main.querySelector('header'), find = $(`<button type="button" class="pill">${svg('find').replace('<svg', '<svg width="20" height="20" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"')}Find a topic</button>`); find.onclick = openIndex; head.append(find, themeButton());
    const foot = $('<footer class="foot on-ground"><a href="../slides/index.html">Slides for the classroom</a><a href="../v2/index.html">Second version</a><a href="../index.html">First version</a></footer>'); document.body.appendChild(foot);
    const list = main.querySelector('.pick'), links = [...list.querySelectorAll('a')], goal = main.querySelector('.goal'), cap = main.querySelector('.caption'), start = main.querySelector('.about .pill'), cut = slicer(() => S);
    start.before(cut.el);
    const phone = () => innerWidth <= 1020;
    const S = DFT.sculpt(main, { ground: groundOf(cur + 1), pointer: main, onUse: () => { auto = false; }, place: (w, h) => (phone() ? { x: 0, y: h / 2 - 76 - Math.min(w * 0.492, 360) - (innerHeight - 76 - Math.min(w * 0.492, 360) - 268) / 2 + 8, size: Math.min(w * 0.9, innerHeight - 76 - Math.min(w * 0.492, 360) - 262) } : { x: w * 0.018, y: -h * 0.09, size: Math.min(h * 0.72, w * 0.375) }) });
    if (!S) cut.el.remove(); else main.querySelector('h1').after(main.querySelector('.sculpt'));
    function pick(i, first) {
      if (i === cur && !first) return; cur = i; list.style.setProperty('--i', i); links.forEach((a, k) => a.classList.toggle('on', k === i)); paint(i + 1);
      goal.innerHTML = `<span>${rich(L[i].goal)}</span>`; cap.innerHTML = captionOf(i); start.href = file(i + 1); start.innerHTML = `Open lesson ${i + 1}${svg('go').replace('<svg', '<svg width="20" height="20" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"')}`;
      if (S) { S.held = false; dress(S, i + 1); S.show(i); cut.put(DFT.fields[i].cut); }
    }
    pick(cur, true); themed.push(() => { paint(cur + 1); if (S) dress(S, cur + 1); });
    const use = () => { auto = false; }; cut.el.addEventListener('use', use);
    links.forEach((a, i) => { a.addEventListener('pointerenter', (e) => { if (e.pointerType === 'mouse') { use(); clearTimeout(timer); timer = setTimeout(() => pick(i), 60); } }); a.addEventListener('focus', () => { if (a.matches(':focus-visible')) { use(); pick(i); } }); });
    list.addEventListener('pointerleave', () => clearTimeout(timer));
    setInterval(() => { if (auto && !document.hidden && scrollY < innerHeight * 0.4 && !(index && index.open)) pick((cur + 1) % 12); }, 6500);
    if (S) { let k = 0; const warm = () => { if (k < 12) S.prefetch((cur + 1 + k++) % 12).then(() => setTimeout(warm, 60)); }; setTimeout(warm, 900); }
    DFT._home = { S, pick };
  };

  /** single-plot figures that can afford larger labels on a phone */
  const ROOMY = new Set('1-2 1-3 1-5 1-7 1-8 2-2 2-4 2-5 2-7 3-2 3-3 3-4 4-4 4-5 5-5 6-1 6-2 6-4 7-2 7-3 7-4 7-5 7-6 8-3 8-4 9-1 9-2 9-3 9-4 9-7 9-12 10-4 10-6 11-1 11-4 11-5 12-2 12-3 12-10'.split(' '));

  /* ---------------------------------------------------------------- lesson */
  DFT.lesson = function (n) {
    const ch = DFT.chapters.find((c) => c.n === n), meta = L[n - 1], defs = ch.slides, T = window.CHALLENGES || {}, M = defs.length;
    paint(n); store.set('last', n); const seen = new Set(store.get('seen-' + n, []));
    const bar = $(`<header class="bar on-ground" style="background:none"><button type="button" class="pill" aria-label="All lessons">${svg('list').replace('<svg', '<svg width="22" height="22" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"')}<span class="label">Lessons</span></button><span class="here"></span><nav class="segs" aria-label="Sections of this lesson">${defs.map((d, i) => `<a href="#s${i + 1}" aria-label="${n}.${i + 1} ${d.title.replace(/<[^>]+>|"/g, '')}"></a>`).join('')}<span class="tip" aria-hidden="true"></span></nav></header>`);
    bar.firstChild.onclick = openIndex; bar.appendChild(themeButton()); document.body.appendChild(bar);
    const segs = [...bar.querySelectorAll('.segs a')], tip = bar.querySelector('.tip'), here = bar.querySelector('.here');
    segs.forEach((a, i) => a.addEventListener('pointerenter', () => { tip.innerHTML = `${n}.${i + 1} ${defs[i].title}`; const w = tip.parentNode.clientWidth; tip.style.right = clamp(w - ((i + 0.5) / M) * w - tip.offsetWidth / 2, -56, 1e4) + 'px'; }));

    const op = $(`<section class="opener on-ground${meta.title.length > 30 ? " long" : ""}"><div class="words1"><p class="no">Lesson ${n}</p><h1>${esc(meta.title).replace(/\w+-\w+/g, '<span style="white-space:nowrap">$&</span>')}</h1><p class="goal">${rich(meta.goal)}</p></div><div class="side"><p class="caption">${captionOf(n - 1)}</p></div></section>`);
    op.firstChild.appendChild($(`<ol class="in">${defs.map((d, i) => `<li><a href="#s${i + 1}"><span>${i + 1}</span><b>${d.title}</b></a></li>`).join('')}</ol>`)); document.body.appendChild(op);
    const desk = () => innerWidth >= 1080, cut = slicer(() => S); op.querySelector('.side').appendChild(cut.el); cut.put(DFT.fields[n - 1].cut);
    // on phones the solid has its own gap between the summary and the list of sections
    const gapPlace = (w, h) => { const g = op.querySelector('.goal'), l = op.querySelector('.in'), t = g.offsetParent.offsetTop + g.offsetTop + g.offsetHeight, b = l.offsetParent.offsetTop + l.offsetTop; return { x: 0, y: h / 2 - (t + b) / 2, size: Math.min(w * 0.9, (b - t) * 0.94) }; };
    /** desktop: the solid fills the room right of the title and above its caption, so no words lie on it */
    const roomPlace = (w, h) => {
      const g = document.createRange(), o = op.getBoundingClientRect(); g.selectNodeContents(op.querySelector('h1'));
      const l = g.getBoundingClientRect().right - o.left + 14, b = op.querySelector('.side').getBoundingClientRect().top - o.top - 14, t = 62;
      const size = Math.min((b - t) * 1.04, w * 0.5, Math.max(w - l - 10, w * 0.34)), cx = Math.min(Math.max(w * 0.725, l + size / 2), w - size / 2 - 6);
      return { x: cx - w / 2, y: h / 2 - (t + b) / 2, size };
    };
    const S = DFT.sculpt(op, { i: n - 1, ground: groundOf(n), pointer: op, place: (w, h) => (desk() ? roomPlace(w, h) : gapPlace(w, h)) });
    if (S) { dress(S, n); op.firstChild.before(op.querySelector('.sculpt')); } else cut.el.remove(); DFT._solid = S;

    const main = document.createElement('main'); document.body.appendChild(main); let run = null;
    const beats = defs.map((def, i) => {
      if (ROOMY.has(n + '-' + (i + 1))) def.phone = 520; if (['5-4', '10-2', '11-2', '12-8', '12-9'].includes(n + '-' + (i + 1))) def.phone = 760;
      const hasFig = !!def.viz && def.layout !== 'text', staged = hasFig && def.layout !== 'full', task = T[n + '-' + (i + 1)], done = store.get('try-' + n + '-' + (i + 1), false);
      const el = $(`<section id="s${i + 1}" class="beat ${staged ? '' : 'solo'}"><div class="words"><h2>${def.title}</h2>${textMath(DFT.safeMath(def.html))}${task ? `<div class="try ${done ? 'done' : ''}"><svg viewBox="0 0 30 30" aria-hidden="true"><circle cx="15" cy="15" r="13"/><path d="m9 15.6 4.2 4.2L21.5 11"/></svg><p>${rich(task.ask)}</p><div class="won" aria-live="polite"><p>${done ? rich(task.won) : ''}</p></div></div>` : ''}</div></section>`);
      if (staged) { if (!run) { run = $('<div class="run"><div class="col"></div><div><div class="stage"></div></div></div>'); main.appendChild(run); } run.firstChild.appendChild(el); } else { run = null; main.appendChild(el); }
      const words = el.firstChild, b = { el, def, i, words, staged, stage: run && run.querySelector('.stage'), steps: [...words.querySelectorAll('.step')], at: 0, inst: null, keep: null, vis: false, near: false, task, done };
      if (hasFig) {
        b.fig = $(`<figure class="fig ${def.ratio ? 'short' : ''} ${def.layout || ''}" ${def.ratio ? `style="--r-fig:${def.ratio}"` : ''}><figcaption class="cap"><span>Figure ${n}.${i + 1}</span><button type="button" class="pill icon" aria-label="Full screen" title="Full screen">${svg('grow')}</button></figcaption><div class="panel"></div></figure>`);
        b.panel = b.fig.querySelector('.panel'); b.fig.querySelector('.cap button').onclick = () => zoom(b); if (!staged) { el.appendChild(b.fig); }
      }
      if (b.steps.length) { const m = $('<div class="more"><button type="button" class="act primary">Next step</button><span></span></div>'), t = words.querySelector('.try'); t ? t.before(m) : words.appendChild(m); b.more = m; m.firstChild.onclick = () => setStep(b, b.at >= b.steps.length ? 0 : b.at + 1, true); setStep(b, 0); }
      return b;
    });
    /** on wide screens figures live on the stage, on phones each one follows its own heading */
    let wasDesk = null; function house() { const d = desk(); if (d === wasDesk) return; wasDesk = d; beats.forEach((b) => { if (b.staged) d ? b.stage.appendChild(b.fig) : b.words.querySelector('h2').after(b.fig); }); cur = -1; }
    const top = (e) => e.getBoundingClientRect().top + scrollY, barH = () => bar.offsetHeight;
    function setStep(b, k, byHand) {
      if (byHand && b.pin) { const [y0, y1] = range(b); scrollTo({ top: y0 + ((k + 0.5) / (b.steps.length + 1)) * (y1 - y0), behavior: 'smooth' }); return; }
      b.at = k; b.steps.forEach((s, j) => s.classList.toggle('pending', j >= k)); if (b.inst) b.inst.step(k); b.more.firstChild.textContent = k >= b.steps.length ? 'Start again' : 'Next step'; b.more.lastChild.textContent = `${k} of ${b.steps.length}`;
    }
    const range = (b) => { const y0 = top(b.el) - barH(); return [y0, Math.max(y0 + 1, y0 + b.el.offsetHeight - (innerHeight - barH()))]; }; // scroll span over which a pinned section stands still
    function zoom(b) {
      const f = b.fig, btn = f.querySelector('.cap button'), face = (open) => { btn.innerHTML = svg(open ? 'close' : 'grow'); btn.setAttribute('aria-label', open ? 'Close' : 'Full screen'); btn.title = open ? 'Close' : 'Full screen'; }, leave = () => { f.classList.remove('max'); face(false); document.body.style.overflow = ''; };
      if (document.fullscreenElement) return document.exitFullscreen(); if (f.classList.contains('max')) return leave();
      const soft = () => { f.classList.add('max'); face(true); document.body.style.overflow = 'hidden'; };
      if (f.requestFullscreen && matchMedia('(min-width:700px)').matches) f.requestFullscreen().then(() => { face(true); f.addEventListener('fullscreenchange', function h() { if (!document.fullscreenElement) { face(false); f.removeEventListener('fullscreenchange', h); } }); }).catch(soft); else soft();
    }

    // figures: built when near, run when shown, released when far away (their settings are remembered)
    const wire = (b) => { if (!b.task || b.done) return; const check = () => { if (b.done || !b.inst) return; let ok = false; try { ok = b.task.ok((k) => (k === '' ? (b.inst.controls.find((c) => c.label === '') || {}).value : b.inst.get(k)), b.panel.querySelector('.readout') ? b.panel.querySelector('.readout').textContent : ''); } catch (e) {} if (ok && b.touched) win(b); }; b.inst.onControl = () => { b.touched = true; setTimeout(check, 60); }; clearInterval(b.poll); b.poll = setInterval(() => b.vis && check(), 700); };
    function win(b) { b.done = true; clearInterval(b.poll); store.set('try-' + n + '-' + (b.i + 1), true); const t = b.words.querySelector('.try'); t.querySelector('.won p').innerHTML = rich(b.task.won); t.classList.add('done', 'just'); setTimeout(layout, 650); }
    const mount = (b) => { if (b.inst || !b.panel) return; b.inst = DFT.figure(b.panel, b.def, { el: b.el, stepAt: b.at, keep: b.keep }); wire(b); b.inst.run(b.vis); };
    const release = (b) => { if (!b.inst || b.fig.classList.contains('max') || document.fullscreenElement === b.fig) return; clearInterval(b.poll); b.keep = b.inst.controls.map((c) => c.value); b.inst.destroy(); b.inst = null; };
    themed.push(() => { paint(n); if (S) dress(S, n); beats.forEach((b) => { if (b.inst) { b.inst.rebuild(); wire(b); } }); });
    const near = new IntersectionObserver((es) => es.forEach((e) => { const b = beats.find((x) => x.el === e.target); b.near = e.isIntersecting; if (b.near) { DFT.typeset([b.words]).then(layout); mount(b); } else release(b); }), { rootMargin: '90% 0px' });
    const vis = new IntersectionObserver((es) => es.forEach((e) => { const b = beats.find((x) => x.panel === e.target); b.seenNow = e.isIntersecting; show(b); }), { threshold: 0.02 });
    const show = (b) => { const v = b.staged && desk() ? b.i === cur || (cur < 0 && b.i === 0) : !!b.seenNow; if (v === b.vis && b.inst) return; b.vis = v; if (v) mount(b); if (b.inst) b.inst.run(v); };
    beats.forEach((b) => { near.observe(b.el); if (b.panel) vis.observe(b.panel); });

    function layout() {
      const d = desk(), room = innerHeight - barH(), at0 = beats.find((b) => innerHeight * 0.5 < b.el.getBoundingClientRect().bottom), ref = scrollY > top(main) - 200 ? (at0 || beats[M - 1]).el : null, gap = ref && ref.getBoundingClientRect().top;
      house();
      beats.forEach((b) => b.words.querySelectorAll('.eq').forEach((e) => { e.style.removeProperty('font-size'); const o = e.scrollWidth / Math.max(1, e.clientWidth); if (o > 1) e.style.setProperty('font-size', Math.max(13, (parseFloat(getComputedStyle(e).fontSize) / o) * 0.99) + 'px', 'important'); }));
      beats.forEach((b) => { if (!b.staged) return; b.el.classList.remove('pin'); b.el.style.minHeight = ''; b.pin = d && b.steps.length > 0 && !calm && b.words.scrollHeight <= room - 56; b.el.classList.toggle('pin', b.pin); if (b.pin) b.el.style.minHeight = `calc(${100 + b.steps.length * 42}svh)`; });
      if (ref) { const m = ref.getBoundingClientRect().top - gap; if (Math.abs(m) > 1) scrollBy(0, m); } // text above changed height: keep the reader's place
      onScroll();
    }
    let cur = -1;
    function onScroll() {
      const y = scrollY, mid = innerHeight * 0.52, R = beats.map((b) => b.el.getBoundingClientRect()), before = R[0].top > mid; let i = R.findIndex((r) => mid < r.bottom); const after = i < 0; if (after) i = M - 1;
      bar.classList.toggle('past', op.getBoundingClientRect().bottom < barH() + 2); bar.classList.toggle('on-ground', !bar.classList.contains('past'));
      segs.forEach((s, k) => s.style.setProperty('--f', clamp((mid - R[k].top) / R[k].height, 0, 1).toFixed(3)));
      if (S && !S.held && y < innerHeight) { S.cut = DFT.fields[n - 1].cut - (y / innerHeight) * 1.3; cut.put(S.cut); }
      if (i !== cur || before !== onScroll.b) { onScroll.b = before; cur = i; here.innerHTML = before ? '' : `${n}.${i + 1} ${defs[i].title}`; beats.forEach((b) => { if (b.fig) { b.fig.classList.toggle('on', b.i === i); b.fig.classList.toggle('up', b.i < i); } show(b); }); if (beats[i].stage) { const st = beats[i].stage; st.querySelectorAll('.fig').forEach(() => 0); } }
      if (!before && !seen.has(i + 1)) { seen.add(i + 1); store.set('seen-' + n, [...seen]); }
      beats.forEach((q) => { if (!q.pin) return; const [y0, y1] = range(q), p = (y - y0) / (y1 - y0), k = clamp(Math.floor(p * (q.steps.length + 1)), 0, q.steps.length); if (k !== q.at && q.near) setStep(q, k); });
    }
    let tick = 0; addEventListener('scroll', () => { if (!tick) tick = requestAnimationFrame(() => { tick = 0; onScroll(); }); }, { passive: true }); addEventListener('resize', layout);
    const jump = (b, smooth) => { const y = b.pin ? range(b)[0] + 2 : top(b.el) - barH() + (b.staged && desk() ? Math.max(0, Math.min((b.el.offsetHeight - (innerHeight - barH())) / 2, 40)) : 0); scrollTo({ top: y, behavior: smooth && !calm ? 'smooth' : 'auto' }); };
    document.addEventListener('click', (e) => { const a = e.target.closest('a'); if (!a) return; const u = new URL(a.href, location.href), m = /^#s(\d+)$/.exec(u.hash); if (m && u.pathname === location.pathname && beats[m[1] - 1]) { e.preventDefault(); history.replaceState(null, '', u.hash); jump(beats[m[1] - 1], Math.abs(m[1] - 1 - cur) < 2); } });
    addEventListener('keydown', (e) => {
      if (index && index.open) return; if (e.key === 'Escape') { const m = beats.find((b) => b.fig && b.fig.classList.contains('max')); if (m) zoom(m); return; }
      if (/INPUT|TEXTAREA|SELECT/.test(e.target.tagName) || e.ctrlKey || e.metaKey || e.altKey || (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft')) return;
      e.preventDefault(); const d = e.key === 'ArrowRight' ? 1 : -1, b = beats[cur]; if (onScroll.b) { if (d > 0) jump(beats[0], true); return; }
      if (b.steps.length && b.at + d >= 0 && b.at + d <= b.steps.length) return setStep(b, b.at + d, b.pin);
      const t = beats[cur + d]; if (t) jump(t, true); else scrollTo({ top: d < 0 ? 0 : top(document.querySelector('.panelband')) - barH(), behavior: 'smooth' });
    });

    // end matter
    const keep = $(`<section class="panelband"><h2>What to keep</h2><ul class="keep">${meta.takeaways.map((t) => `<li>${rich(t)}</li>`).join('')}</ul></section>`), qz = $('<section class="panelband tint"><div class="quiz" id="check"></div></section>'); document.body.append(keep, qz); quiz(qz.firstChild, n, meta.quiz);
    const nx = L[n] ? n + 1 : 1, a = $(`<a class="nextup" href="${L[n] ? file(nx) : 'index.html'}"><div><span>${L[n] ? 'Next, lesson ' + nx : 'That was the last lesson'}</span><b>${L[n] ? esc(L[n].title) : 'Back to the start'}</b><span class="pill solid">${L[n] ? 'Open lesson ' + nx : 'All lessons'}</span></div></a>`);
    document.body.appendChild(a); let S2 = null; const tintNext = () => { const c = groundOf(nx); a.style.cssText = `--ground:${c};--on:${DFT.on(c)};background:${c};color:${DFT.on(c)}`; if (S2) dress(S2, nx); }; tintNext(); themed.push(tintNext);
    new IntersectionObserver((es, ob) => { if (!es[0].isIntersecting) return; ob.disconnect(); S2 = DFT.sculpt(a, { i: nx - 1, place: (w, h) => (desk() ? { x: w * 0.23, y: -h * 0.04, size: Math.min(h * 0.86, w * 0.5) } : { x: w * 0.05, y: -h * 0.2, size: Math.min(w * 0.9, h * 0.52) }) }); if (S2) { dress(S2, nx); a.firstChild.before(a.querySelector('.sculpt')); } }, { rootMargin: '60% 0px' }).observe(a);

    layout(); const go = /^#s(\d+)$/.exec(location.hash); if (go && beats[go[1] - 1]) requestAnimationFrame(() => jump(beats[go[1] - 1]));
    setTimeout(() => beats.forEach((b) => b.words.classList.add('set')), 12000); // if the maths library never arrives, show the text anyway
    DFT._beats = beats; DFT._jump = jump; DFT.mathReady = async () => { for (const b of [...beats].sort((x, y) => Math.abs(x.i - cur) - Math.abs(y.i - cur))) { await DFT.typeset([b.words]); layout(); } };
  };

  function quiz(box, n, items) {
    let k = 0, score = 0;
    const render = () => {
      if (k >= items.length) { store.set('quiz-' + n, Math.max(score, store.get('quiz-' + n, 0) || 0)); box.innerHTML = `<h2>Check yourself</h2><p class="q">${score} of ${items.length} right${score === items.length ? '. You have this lesson.' : '. The explanations point to the sections worth another look.'}</p><button type="button" class="act primary">Answer again</button>`; box.querySelector('button').onclick = () => { k = score = 0; render(); }; return; }
      const q = items[k]; box.innerHTML = `<h2>Check yourself</h2><p class="q">${rich(q.q)}</p><div class="opts">${q.options.map((o, j) => `<button type="button" data-j="${j}">${rich(o)}</button>`).join('')}</div><p class="why" aria-live="polite"></p><div class="footer"><span>Question ${k + 1} of ${items.length}</span><button type="button" class="act primary" hidden>${k + 1 < items.length ? 'Next question' : 'See result'}</button></div>`;
      const go = box.querySelector('.footer button'); go.onclick = () => { k++; render(); };
      box.querySelectorAll('.opts button').forEach((b) => (b.onclick = () => { const ok = +b.dataset.j === q.answer; if (ok) score++; box.querySelectorAll('.opts button').forEach((x, i) => { x.disabled = true; if (i === q.answer) x.classList.add('right'); }); if (!ok) b.classList.add('wrong'); box.querySelector('.why').innerHTML = rich(q.why); go.hidden = false; go.focus({ preventScroll: true }); }));
    };
    render();
  }
})();
