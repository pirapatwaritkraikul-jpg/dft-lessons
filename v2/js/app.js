/* DFT lessons v2 — pages: DFT.home() and DFT.lesson(n) */
(function () {
  'use strict';
  const DFT = window.DFT, L = window.LESSONS, root = document.documentElement;
  const store = { get(k, d) { try { const v = localStorage.getItem('dft2-' + k); return v == null ? d : JSON.parse(v); } catch (e) { return d; } }, set(k, v) { try { localStorage.setItem('dft2-' + k, JSON.stringify(v)); } catch (e) {} } };
  const esc = (s) => String(s).replace(/&(?!\w+;)/g, '&amp;').replace(/</g, '&lt;');
  const rich = (s) => esc(s).replace(/_([A-Za-z]+)/g, '<sub>$1</sub>').replace(/\^\{([^}]*)\}/g, '<sup>$1</sup>').replace(/\^\(([^)]*)\)/g, '<sup>$1</sup>');
  /** sub/superscripts in running text, leaving TeX and tags alone */
  const textMath = (h) => h.split(/(\\\([\s\S]*?\\\)|\\\[[\s\S]*?\\\]|<[^>]+>)/).map((t, i) => (i % 2 ? t : DFT.mathHtml(t))).join('');
  const file = (n) => String(n).padStart(2, '0') + '.html';
  const themed = []; // callbacks run after a theme change

  /* the lesson tone, darkened or lightened until it is readable as text on the page */
  const rgb = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16)), hex = (c) => '#' + c.map((v) => Math.round(v).toString(16).padStart(2, '0')).join('');
  const lum = (h) => { const [r, g, b] = rgb(h).map((v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4; }); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const contrast = (a, b) => { const x = lum(a), y = lum(b); return (Math.max(x, y) + 0.05) / (Math.min(x, y) + 0.05); };
  const readable = (t) => { const bg = DFT.theme === 'dark' ? '#0f1b1f' : '#eef3f2', to = rgb(DFT.theme === 'dark' ? '#ffffff' : '#0d1f24'); let c = t; for (let k = 1; k <= 20 && contrast(c, bg) < 4.6; k++) c = hex(rgb(t).map((v, i) => v + ((to[i] - v) * k) / 20)); return c; };
  function applyTone(n) { const t = DFT.tones[n - 1]; root.style.setProperty('--tone', t); root.style.setProperty('--tone-text', readable(t)); root.style.setProperty('--on-tone', DFT.on(t)); }

  function themeButton() {
    const b = document.createElement('button'); b.className = 'themebtn'; b.type = 'button';
    const paint = () => { const d = DFT.theme === 'dark'; b.setAttribute('aria-label', d ? 'Switch to light theme' : 'Switch to dark theme'); b.title = b.getAttribute('aria-label'); b.innerHTML = `<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.4"><circle cx="12" cy="12" r="10"/><circle cx="12" cy="12" r="6"/><circle cx="12" cy="12" r="2.4" fill="currentColor"/>${d ? '' : '<path d="M12 2a10 10 0 0 1 0 20z" fill="currentColor" stroke="none"/>'}</svg>`; };
    b.onclick = () => {
      const go = () => { const t = DFT.theme === 'dark' ? 'light' : 'dark'; root.dataset.theme = t; store.set('theme', t); DFT.setTheme(t); paint(); themed.forEach((f) => f()); };
      if (document.startViewTransition && !DFT.reduceMotion) document.startViewTransition(go); else go();
    };
    paint(); return b;
  }
  const progress = (n) => ({ seen: store.get('seen-' + n, []).length, total: store.get('total-' + n, 0), quiz: store.get('quiz-' + n, null) });

  /* ---------------------------------------------------------------- home */
  DFT.home = function () {
    const main = document.createElement('main'); main.className = 'home';
    main.innerHTML = `<div class="left"><h1>Density<br>Functional<br>Theory</h1>
      <p class="lead">Twelve lessons, each one contour closer to the nucleus. Every figure solves the equation beside it while you move the controls.</p>
      <ol class="toc">${L.map((l, i) => { const p = progress(l.n), s = p.total ? (p.seen >= p.total ? 'done' : `${p.seen} of ${p.total}`) : ''; return `<li class="${i === 5 || i === 10 ? 'part' : ''}"><a href="${file(l.n)}" data-i="${i}"><span class="n">${l.n}</span><span class="t">${esc(l.title)}</span><span class="s">${s}</span></a></li>`; }).join('')}</ol></div>
      <div class="map"><p class="hintline">Electron density of a water molecule, cut at twelve values. Drag an atom to reshape it.</p><div class="picked" aria-hidden="true"><b></b><span></span><a href="#">Open this lesson</a></div></div>`;
    document.body.appendChild(main); main.appendChild(themeButton());
    const foot = document.createElement('footer'); foot.className = 'colophon';
    foot.innerHTML = '<span>Course 2304517, built from the lecture notes</span><a href="../slides/index.html">Slides for the classroom</a><a href="../index.html">First version of this site</a>';
    document.body.appendChild(foot);
    const map = main.querySelector('.map'), pk = main.querySelector('.picked'), links = [...main.querySelectorAll('.toc a')];
    const tint = () => links.forEach((a, i) => { a.style.setProperty('--c', DFT.tones[i]); a.style.setProperty('--oc', DFT.on(DFT.tones[i])); });
    tint(); themed.push(tint); applyTone(6); themed.push(() => applyTone(6));
    const show = (i) => { links.forEach((a, k) => a.classList.toggle('on', k === i)); pk.classList.toggle('on', i != null); if (i != null) { pk.querySelector('b').textContent = `${i + 1}. ${L[i].title}`; pk.querySelector('span').innerHTML = rich(L[i].goal); pk.querySelector('a').href = file(i + 1); } };
    const R = DFT.relief(map, { onHover: show, onPick: (i) => { location.href = file(i + 1); }, span: 8.7, tall: 7.6 });
    if (R) { DFT._relief = R; themed.push(R.theme); }
    links.forEach((a, i) => { const on = () => { show(i); R && R.setActive(i); }, off = () => { show(null); R && R.setActive(null); }; a.addEventListener('pointerenter', (e) => e.pointerType === 'mouse' && on()); a.addEventListener('pointerleave', off); a.addEventListener('focus', on); a.addEventListener('blur', off); });
  };

  /* ---------------------------------------------------------------- lesson */
  DFT.lesson = function (n) {
    const ch = DFT.chapters.find((c) => c.n === n), meta = L[n - 1], defs = ch.slides, T = window.CHALLENGES || {};
    applyTone(n); themed.push(() => applyTone(n)); store.set('total-' + n, defs.length);
    const seen = new Set(store.get('seen-' + n, []));

    // top axis: one tick per section
    const bar = document.createElement('header'); bar.className = 'bar';
    const M = defs.length, at = (i) => ((i + 0.5) / M) * 100;
    bar.innerHTML = `<a class="home-link" href="index.html" aria-label="All lessons">All lessons</a><nav class="axis" aria-label="Sections of this lesson">${defs.map((d, i) => `<a href="#s${i + 1}" data-i="${i}" style="left:${at(i)}%" class="${seen.has(i + 1) ? 'seen' : ''}" aria-label="${n}.${i + 1} ${d.title.replace(/"/g, '')}">${i + 1}</a>`).join('')}<i></i><span class="name"></span></nav>`;
    bar.appendChild(themeButton()); document.body.appendChild(bar);
    const axis = bar.querySelector('.axis'), ticks = [...axis.querySelectorAll('a')], nm = axis.querySelector('.name');
    ticks.forEach((a, i) => a.addEventListener('pointerenter', () => { nm.innerHTML = defs[i].title; const w = axis.clientWidth, x = (at(i) / 100) * w; nm.style.left = Math.max(0, Math.min(w - nm.offsetWidth, x - nm.offsetWidth / 2)) + 'px'; }));

    const op = document.createElement('section'); op.className = 'opener';
    op.innerHTML = `<div><p class="where">Lesson ${n}</p><h1>${esc(meta.title)}</h1><p class="goal">${rich(meta.goal)}</p></div><div class="map" aria-hidden="true"></div>`;
    document.body.appendChild(op);
    const R = DFT.relief(op.querySelector('.map'), { focus: n - 1, open: 0.8, span: 9.4, tall: 8.2 }); if (R) themed.push(R.theme);

    const main = document.createElement('main'); document.body.appendChild(main);
    const beats = defs.map((def, i) => {
      const hasFig = !!def.viz && def.layout !== 'text', el = document.createElement('section'); el.id = 's' + (i + 1);
      el.className = 'beat ' + (hasFig ? (def.layout === 'wide' || def.layout === 'full' ? def.layout : '') : 'textonly');
      const task = T[n + '-' + (i + 1)], done = store.get('try-' + n + '-' + (i + 1), false);
      const words = document.createElement('div'); words.className = 'words';
      words.innerHTML = `<h2>${def.title}</h2>${textMath(DFT.safeMath(def.html))}` + (task ? `<div class="try ${done ? 'done' : ''}"><svg viewBox="0 0 34 34" aria-hidden="true"><circle cx="17" cy="17" r="16"/><circle cx="17" cy="17" r="10.5"/><circle cx="17" cy="17" r="5"/></svg><p>${rich(task.ask)}</p><div class="won" aria-live="polite"><p>${done ? rich(task.won) : ''}</p></div></div>` : '');
      el.appendChild(words);
      const b = { el, def, i, words, steps: [...words.querySelectorAll('.step')], at: 0, inst: null, vis: false, near: false };
      if (hasFig) {
        const sh = document.createElement('div'); sh.className = 'sheet' + (def.ratio ? ' short' : ''); if (def.ratio) sh.style.setProperty('--r', def.ratio);
        sh.innerHTML = `<figure class="fig"><figcaption class="cap"><span><b>Figure ${n}.${i + 1}</b></span><button type="button" class="textbtn">Full screen</button></figcaption><div class="panel"></div></figure>`;
        el.appendChild(sh); b.fig = sh.firstChild; b.panel = sh.querySelector('.panel');
        b.fig.querySelector('.cap button').onclick = () => zoom(b);
      }
      if (b.steps.length) {
        const m = document.createElement('div'); m.className = 'more'; m.innerHTML = '<button type="button" class="act primary">Next step</button><span></span>';
        const t = words.querySelector('.try'); t ? t.before(m) : words.appendChild(m); b.more = m;
        m.firstChild.onclick = () => setStep(b, b.at >= b.steps.length ? 0 : b.at + 1, true);
      }
      main.appendChild(el); if (b.steps.length) setStep(b, 0); b.task = task; b.done = done; return b;
    });
    function setStep(b, k, byHand) {
      if (byHand && b.pin) { const [y0, y1] = range(b), y = y0 + ((k + 0.5) / (b.steps.length + 1)) * (y1 - y0); scrollTo({ top: y, behavior: 'smooth' }); return; }
      b.at = k; b.steps.forEach((s, j) => s.classList.toggle('pending', j >= k)); if (b.inst) b.inst.step(k);
      b.more.firstChild.textContent = k >= b.steps.length ? 'Start again' : 'Next step'; b.more.lastChild.textContent = `${k} of ${b.steps.length}`;
    }
    /** scroll positions between which a pinned section stands still */
    function range(b) { const pad = parseFloat(getComputedStyle(b.el).paddingTop), y0 = b.el.offsetTop + pad - 70; return [y0, Math.max(y0 + 1, b.el.offsetTop + b.el.offsetHeight - pad - (innerHeight - 88) - 70)]; }
    function zoom(b) {
      const f = b.fig, btn = f.querySelector('.cap button'), leave = () => { f.classList.remove('max'); btn.textContent = 'Full screen'; document.body.style.overflow = ''; };
      if (document.fullscreenElement) return document.exitFullscreen(); if (f.classList.contains('max')) return leave();
      const soft = () => { f.classList.add('max'); btn.textContent = 'Close'; document.body.style.overflow = 'hidden'; };
      if (f.requestFullscreen && matchMedia('(min-width:700px)').matches) f.requestFullscreen().then(() => { btn.textContent = 'Close'; f.addEventListener('fullscreenchange', function h() { if (!document.fullscreenElement) { btn.textContent = 'Full screen'; f.removeEventListener('fullscreenchange', h); } }); }).catch(soft); else soft();
    }

    // figures: build when near, run when visible, release when far away
    const wire = (b) => { if (b.task && !b.done) { const check = () => { if (b.done || !b.inst) return; let ok = false; try { ok = b.task.ok((k) => (k === '' ? (b.inst.controls.find((c) => c.label === '') || {}).value : b.inst.get(k)), b.panel.querySelector('.readout') ? b.panel.querySelector('.readout').textContent : ''); } catch (e) {} if (ok && b.touched) win(b); }; b.inst.onControl = () => { b.touched = true; setTimeout(check, 60); }; clearInterval(b.poll); b.poll = setInterval(() => b.vis && check(), 700); } };
    function win(b) { b.done = true; clearInterval(b.poll); store.set('try-' + n + '-' + (b.i + 1), true); const t = b.words.querySelector('.try'); t.querySelector('.won p').innerHTML = rich(b.task.won); t.classList.add('done', 'just'); layout(); }
    const mount = (b) => { if (b.inst || !b.panel) return; b.inst = DFT.figure(b.panel, b.def, { el: b.el, stepAt: b.at }); wire(b); };
    const release = (b) => { if (!b.inst) return; clearInterval(b.poll); b.inst.destroy(); b.inst = null; };
    themed.push(() => beats.forEach((b) => { if (b.inst) { b.inst.rebuild(); wire(b); } }));
    const near = new IntersectionObserver((es) => es.forEach((e) => { const b = beats.find((x) => x.el === e.target); b.near = e.isIntersecting; if (e.isIntersecting) { DFT.typeset([b.words]).then(layout); mount(b); } else release(b); }), { rootMargin: '90% 0px' });
    const vis = new IntersectionObserver((es) => es.forEach((e) => { const b = beats.find((x) => x.panel === e.target); b.vis = e.isIntersecting; if (b.inst) b.inst.run(b.vis); else if (b.vis) { mount(b); b.inst.run(true); } }), { threshold: 0.02 });
    beats.forEach((b) => { near.observe(b.el); if (b.panel) vis.observe(b.panel); });

    // where words fit beside the figure they centre on it; revealed steps then advance with the scroll
    function layout() {
      const desk = innerWidth >= 1080, room = innerHeight - 60 - 28, here = scrollY + innerHeight * 0.45, at0 = beats.find((b) => here < b.el.offsetTop + b.el.offsetHeight), ref = scrollY > beats[0].el.offsetTop - 200 ? (at0 || beats[beats.length - 1]).el : null, gap = ref && ref.offsetTop - scrollY;
      beats.forEach((b) => b.words.querySelectorAll('.eq').forEach((e) => { e.style.removeProperty('font-size'); const o = e.scrollWidth / Math.max(1, e.clientWidth); if (o > 1.005) e.style.setProperty('font-size', Math.max(13, (parseFloat(getComputedStyle(e).fontSize) / o) * 0.99) + 'px', 'important'); }));
      beats.forEach((b) => { if (!b.panel || b.def.layout === 'full') return; b.el.classList.remove('fits', 'pin'); b.el.style.minHeight = ''; const fits = desk && b.words.scrollHeight <= Math.min(room, 900); b.pin = fits && b.steps.length > 0 && !DFT.reduceMotion; b.el.classList.toggle('fits', fits); b.el.classList.toggle('pin', b.pin); if (b.pin) b.el.style.minHeight = `calc(${100 + b.steps.length * 42}svh)`; });
      if (ref && Math.abs(ref.offsetTop - gap - scrollY) > 1) scrollTo(0, ref.offsetTop - gap); // text above changed height: keep the reader's place
      onScroll();
    }
    let cur = -1;
    function onScroll() {
      const y = scrollY, mid = y + innerHeight * 0.45; let i = beats.findIndex((b) => mid < b.el.offsetTop + b.el.offsetHeight); if (i < 0) i = beats.length - 1;
      const b0 = beats[0].el.offsetTop, b = beats[i], f = mid < b0 ? 0 : Math.max(0, Math.min(1, (mid - b.el.offsetTop) / b.el.offsetHeight));
      axis.style.setProperty('--x', (mid < b0 ? 0 : ((i + f) / M) * 100) + '%');
      if (i !== cur) { cur = i; ticks.forEach((t, k) => t.classList.toggle('on', k === i)); }
      if (mid >= b0 && !seen.has(i + 1)) { seen.add(i + 1); store.set('seen-' + n, [...seen]); ticks[i].classList.add('seen'); }
      beats.forEach((q) => { if (!q.pin) return; const [y0, y1] = range(q), p = (y - y0) / (y1 - y0), k = Math.max(0, Math.min(q.steps.length, Math.floor(p * (q.steps.length + 1)))); if (k !== q.at && q.near) setStep(q, k); });
    }
    addEventListener('scroll', onScroll, { passive: true }); addEventListener('resize', layout);
    addEventListener('keydown', (e) => {
      if (e.key === 'Escape') { const m = beats.find((b) => b.fig && b.fig.classList.contains('max')); if (m) zoom(m); return; }
      if (/INPUT|TEXTAREA|SELECT/.test(e.target.tagName) || e.ctrlKey || e.metaKey || e.altKey || (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft')) return;
      e.preventDefault(); const d = e.key === 'ArrowRight' ? 1 : -1, b = beats[cur], inMain = scrollY > beats[0].el.offsetTop - 200;
      if (inMain && b.steps.length && b.at + d >= 0 && b.at + d <= b.steps.length) return setStep(b, b.at + d, b.pin);
      const t = beats[inMain ? cur + d : d > 0 ? 0 : -1]; if (t) scrollTo({ top: t.el.offsetTop - 60, behavior: DFT.reduceMotion ? 'auto' : 'smooth' }); else scrollTo({ top: d < 0 ? 0 : document.querySelector('.ends').offsetTop - 60, behavior: 'smooth' });
    });

    // end matter
    const ends = document.createElement('section'); ends.className = 'ends';
    ends.innerHTML = `<div><h2>What to keep</h2><ul class="keep">${meta.takeaways.map((t) => `<li>${rich(t)}</li>`).join('')}</ul></div><div class="quiz" id="check"></div>`;
    document.body.appendChild(ends); quiz(ends.querySelector('.quiz'), n, meta.quiz);
    const nx = L[n], a = document.createElement('a'); a.className = 'nextup'; a.href = nx ? file(n + 1) : 'index.html'; a.innerHTML = nx ? `<span>Next, lesson ${n + 1}</span><b>${esc(nx.title)}</b>` : '<span>That was the last lesson</span><b>Back to the map</b>';
    const tintNext = () => { const c = DFT.tones[nx ? n : 0]; a.style.setProperty('--nt', c); a.style.setProperty('--no', DFT.on(c)); }; tintNext(); themed.push(tintNext); document.body.appendChild(a);

    layout(); if (location.hash) { const t = document.getElementById(location.hash.slice(1)); if (t) requestAnimationFrame(() => t.scrollIntoView()); }
    DFT._beats = beats; DFT.mathReady = async () => { for (const b of [...beats].sort((x, y) => Math.abs(x.i - cur) - Math.abs(y.i - cur))) { await DFT.typeset([b.words]); layout(); } };
  };

  function quiz(box, n, items) {
    let k = 0, score = 0;
    const render = () => {
      if (k >= items.length) { const best = Math.max(score, store.get('quiz-' + n, 0) || 0); store.set('quiz-' + n, best); box.innerHTML = `<h2>Check yourself</h2><p class="q">${score} of ${items.length} right${score === items.length ? '. You have this lesson.' : '. The explanations above point to the sections worth another look.'}</p><button type="button" class="act">Answer again</button>`; box.querySelector('button').onclick = () => { k = score = 0; render(); }; return; }
      const q = items[k]; box.innerHTML = `<h2>Check yourself</h2><p class="q">${rich(q.q)}</p><div class="opts">${q.options.map((o, j) => `<button type="button" data-j="${j}"><span>${'abcd'[j]}</span><span>${rich(o)}</span></button>`).join('')}</div><p class="why" aria-live="polite"></p><div class="foot"><span>Question ${k + 1} of ${items.length}</span><button type="button" class="act primary" hidden>${k + 1 < items.length ? 'Next question' : 'See result'}</button></div>`;
      const go = box.querySelector('.foot button'); go.onclick = () => { k++; render(); };
      box.querySelectorAll('.opts button').forEach((b) => (b.onclick = () => { const j = +b.dataset.j, ok = j === q.answer; if (ok) score++; box.querySelectorAll('.opts button').forEach((x, i) => { x.disabled = true; if (i === q.answer) x.classList.add('right'); }); if (!ok) b.classList.add('wrong'); box.querySelector('.why').innerHTML = rich(q.why); go.hidden = false; go.focus({ preventScroll: true }); }));
    };
    render();
  }
})();
