/* Title slide and closing roadmap */
(function () {
  'use strict';

  /* ---------- hydrogen orbitals (atomic units, a0 = 1) ---------- */
  const E = Math.exp, S = Math.sqrt;
  const ORBS = [
    { name: '1s', R: (r) => 2 * E(-r), Y: () => 1, L: 6, formula: 'ψ ∝ e^(−r)', En: -0.5 },
    { name: '2p_z', R: (r) => (1 / (2 * S(6))) * r * E(-r / 2), Y: (x, y, z, r) => z / r, L: 16, formula: 'ψ ∝ r e^(−r/2) cos θ', En: -0.125 },
    { name: '3d_z²', R: (r) => (4 / (81 * S(30))) * r * r * E(-r / 3), Y: (x, y, z, r) => (3 * z * z - r * r) / (r * r), L: 30, formula: 'ψ ∝ r² e^(−r/3) (3cos²θ − 1)', En: -0.0556 },
    { name: '2s', R: (r) => (1 / (2 * S(2))) * (2 - r) * E(-r / 2), Y: () => 1, L: 18, formula: 'ψ ∝ (2 − r) e^(−r/2)', En: -0.125 },
    { name: '3d_xy', R: (r) => (4 / (81 * S(30))) * r * r * E(-r / 3), Y: (x, y, z, r) => (x * y) / (r * r), L: 30, formula: 'ψ ∝ r² e^(−r/3) sin²θ sin2φ', En: -0.0556 },
    { name: '3p_z', R: (r) => (4 / (81 * S(6))) * (6 * r - r * r) * E(-r / 3), Y: (x, y, z, r) => z / r, L: 30, formula: 'ψ ∝ (6r − r²) e^(−r/3) cos θ', En: -0.0556 },
  ];

  /** Exact sampling of |ψ|²: r from the radial distribution r²R² (inverse CDF), direction by rejection on |Y|² */
  function sample(orb, N, rnd) {
    const M = 3000, L = orb.L, dr = L / M, cdf = new Float64Array(M + 1);
    for (let i = 1; i <= M; i++) { const r = i * dr, R = orb.R(r); cdf[i] = cdf[i - 1] + r * r * R * R * dr; }
    const tot = cdf[M];
    let ymax = 0;
    for (let i = 0; i < 4000; i++) { const z = 2 * rnd() - 1, p = 2 * Math.PI * rnd(), s = Math.sqrt(1 - z * z); const y = orb.Y(s * Math.cos(p), s * Math.sin(p), z, 1); ymax = Math.max(ymax, y * y); }
    ymax *= 1.05;
    const pos = new Float32Array(N * 3), sgn = new Float32Array(N), scale = 1.9 / (orb.L * 0.62);
    for (let k = 0; k < N; k++) {
      // radial
      const u = rnd() * tot; let lo = 0, hi = M;
      while (hi - lo > 1) { const m = (lo + hi) >> 1; if (cdf[m] < u) lo = m; else hi = m; }
      const r = (lo + (u - cdf[lo]) / (cdf[hi] - cdf[lo] || 1)) * dr;
      // angular
      let x, y, z, Yv;
      for (let t = 0; t < 1000; t++) {
        z = 2 * rnd() - 1; const p = 2 * Math.PI * rnd(), s = Math.sqrt(1 - z * z); x = s * Math.cos(p); y = s * Math.sin(p);
        Yv = orb.Y(x, y, z, 1); if (rnd() * ymax < Yv * Yv) break;
      }
      pos[3 * k] = x * r * scale; pos[3 * k + 1] = z * r * scale; pos[3 * k + 2] = y * r * scale; // z-axis drawn upward
      sgn[k] = Math.sign(orb.R(r) * Yv) || 1;
    }
    return { pos, sgn };
  }

  function titleViz(api) {
    const T = api.three(api.viz, { z: 6.2, fov: 40, spin: 0.22, rx: 0.28 });
    const label = api.$('.t00-label');
    if (!T) return;
    const { THREE, root } = T;
    // keep the cloud in the right half whatever the host's aspect ratio (slide stage or wide home hero)
    const placeCloud = () => { const host = api.viz, aspect = host.clientWidth / Math.max(1, host.clientHeight); root.position.x = Math.tan((20 * Math.PI) / 180) * 6.2 * aspect * (aspect > 1.9 ? 0.52 : 0.44); };
    placeCloud(); root.position.y = 0.05;
    window.addEventListener('resize', placeCloud); api.cleanup(() => window.removeEventListener('resize', placeCloud));
    const N = api.reduceMotion ? 6000 : 9000, rnd = api.num.rng(1964);
    const sets = ORBS.map((o) => sample(o, N, rnd));
    const pa = new THREE.Color(api.col.pos), na = new THREE.Color(api.col.neg);
    const geo = new THREE.BufferGeometry();
    const P = new Float32Array(N * 3), C = new Float32Array(N * 3);
    geo.setAttribute('position', new THREE.BufferAttribute(P, 3));
    geo.setAttribute('color', new THREE.BufferAttribute(C, 3));
    // soft round sprite
    const sc = document.createElement('canvas'); sc.width = sc.height = 64;
    const g = sc.getContext('2d'), gr = g.createRadialGradient(32, 32, 0, 32, 32, 32);
    gr.addColorStop(0, 'rgba(255,255,255,1)'); gr.addColorStop(0.35, 'rgba(255,255,255,0.55)'); gr.addColorStop(1, 'rgba(255,255,255,0)');
    g.fillStyle = gr; g.fillRect(0, 0, 64, 64);
    const tex = new THREE.CanvasTexture(sc);
    const mat = new THREE.PointsMaterial({ size: 0.075, map: tex, vertexColors: true, transparent: true, opacity: 0.85, depthWrite: false, blending: THREE.AdditiveBlending, sizeAttenuation: true });
    root.add(new THREE.Points(geo, mat));
    api.cleanup(() => tex.dispose());
    // nucleus + axes
    const nuc = new THREE.Mesh(new THREE.SphereGeometry(0.035, 16, 16), new THREE.MeshBasicMaterial({ color: 0xffffff }));
    root.add(nuc);
    const axm = new THREE.LineBasicMaterial({ color: new THREE.Color(api.col.line2), transparent: true, opacity: 0.55 });
    [[2.4, 0, 0], [0, 2.4, 0], [0, 0, 2.4]].forEach((v) => { const gg = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(-v[0], -v[1], -v[2]), new THREE.Vector3(v[0], v[1], v[2])]); root.add(new THREE.Line(gg, axm)); });
    // equatorial rings for depth
    for (let i = 1; i <= 3; i++) {
      const pts = []; for (let a = 0; a <= 64; a++) pts.push(new THREE.Vector3(Math.cos((a / 64) * 6.2832) * i * 0.75, 0, Math.sin((a / 64) * 6.2832) * i * 0.75));
      root.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), new THREE.LineBasicMaterial({ color: new THREE.Color(api.col.line2), transparent: true, opacity: 0.25 })));
    }
    const HOLD = 4.2, MORPH = 2.2, PER = HOLD + MORPH;
    let shown = -1;
    const ease = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
    function setLabel(i) {
      if (shown === i || !label) return; shown = i; const o = ORBS[i];
      const n = o.name.replace('_', '<sub>').replace(/$/, o.name.includes('_') ? '</sub>' : '');
      label.innerHTML = `<b>${n}</b> hydrogen orbital &nbsp;·&nbsp; ${o.formula} &nbsp;·&nbsp; E = ${o.En.toFixed(4)} Ha<br><span>${N.toLocaleString()} electron positions drawn from |ψ|² · amber ψ&gt;0 · teal ψ&lt;0 · drag to rotate</span>`;
    }
    api.raf((t, dt) => {
      const tt = api.reduceMotion ? 0 : t;
      const k = Math.floor(tt / PER), ph = tt - k * PER;
      const a = sets[k % sets.length], b = sets[(k + 1) % sets.length];
      const u = ph < HOLD ? 0 : ease((ph - HOLD) / MORPH);
      setLabel(u < 0.5 ? k % sets.length : (k + 1) % sets.length);
      const breathe = 1 + 0.015 * Math.sin(tt * 1.3);
      for (let i = 0; i < N; i++) {
        const i3 = 3 * i;
        // swirl during morph: rotate interpolated point about the vertical axis
        let x = a.pos[i3] + (b.pos[i3] - a.pos[i3]) * u, y = a.pos[i3 + 1] + (b.pos[i3 + 1] - a.pos[i3 + 1]) * u, z = a.pos[i3 + 2] + (b.pos[i3 + 2] - a.pos[i3 + 2]) * u;
        const sw = Math.sin(Math.PI * u) * 0.9, cs = Math.cos(sw), sn = Math.sin(sw);
        P[i3] = (x * cs - z * sn) * breathe; P[i3 + 1] = y * breathe; P[i3 + 2] = (x * sn + z * cs) * breathe;
        const s = a.sgn[i] + (b.sgn[i] - a.sgn[i]) * u; // −1..1
        const w = (s + 1) / 2;
        C[i3] = na.r + (pa.r - na.r) * w; C[i3 + 1] = na.g + (pa.g - na.g) * w; C[i3 + 2] = na.b + (pa.b - na.b) * w;
      }
      geo.attributes.position.needsUpdate = true; geo.attributes.color.needsUpdate = true;
      T.render(dt);
    });
  }

  const CHAIN = [
    [1, 'Introduction', 'What DFT is for: stability, properties, design'],
    [2, 'Quantum mechanics', 'Ψ, Ĥ, eigenstates, expectation values'],
    [3, 'Born–Oppenheimer', 'Freeze the nuclei, keep the electrons'],
    [4, 'Electronic systems', '4N variables, density, variational principle'],
    [5, 'Non-interacting electrons', 'Hartree, Slater determinant, exchange'],
    [6, 'Hohenberg–Kohn', 'n(r) fixes v(r); E[n] is minimal at n₀'],
    [7, 'Orbital-free DFT', 'Thomas–Fermi(–Dirac), functional derivatives'],
    [8, 'Kohn–Sham', 'Fictitious non-interacting system, SCF loop'],
    [9, 'Exchange–correlation', 'LDA → GGA → meta-GGA → hybrids'],
    [10, 'Spin polarization', 'n↑, n↓, magnetic moments, LSDA'],
    [11, 'Limitations', 'Band gaps, van der Waals, cost'],
    [12, 'Practice', 'Basis, pseudopotentials, E_cut, k-points, forces'],
  ];

  function closingViz(api) {
    DFT.ambient(api, 13);
    const onClick = (e) => { const b = e.target.closest('[data-go]'); if (b) DFT.goChapter(+b.dataset.go); };
    api.slide.addEventListener('click', onClick);
    api.cleanup(() => api.slide.removeEventListener('click', onClick));
    // light the chain one card at a time
    const cards = api.$$('.t00-card');
    api.raf((t) => {
      const k = api.reduceMotion ? -1 : Math.floor(t / 0.9) % (cards.length + 4);
      cards.forEach((c, i) => c.classList.toggle('lit', i === k));
    });
  }

  const style = document.createElement('style');
  style.textContent = `
  .t00-label { position:absolute; right:72px; bottom:110px; text-align:right; font-family:var(--f-mono); font-size:16px; color:var(--fg-2); line-height:1.6; pointer-events:none; }
  .t00-label b { color:var(--pos); font-weight:500; font-size:20px; }
  .t00-label span { color:var(--muted); font-size:13px; }
  .t00-eq { position:absolute; left:96px; bottom:116px; font-size:26px; color:var(--fg-2); pointer-events:none; }
  .t00-close { position:absolute; inset:0; padding:64px 72px 92px; display:flex; flex-direction:column; gap:26px; }
  .t00-close h1 { font-size:60px; }
  .t00-close p.lead { font-size:22px; color:var(--fg-2); max-width:1000px; }
  .t00-chain { display:grid; grid-template-columns:repeat(6, 1fr); gap:14px; }
  .t00-card { text-align:left; background:rgba(15,22,40,.82); border:1px solid var(--line); border-radius:12px; padding:14px 16px 16px; cursor:pointer;
              display:flex; flex-direction:column; gap:6px; transition:border-color .3s, transform .3s, background .3s; font:inherit; color:inherit; position:relative; }
  .t00-card:hover, .t00-card:focus-visible { border-color:var(--pos); transform:translateY(-3px); outline:none; }
  .t00-card.lit { border-color:var(--neg); background:rgba(20,40,52,.9); }
  .t00-card i { font-style:normal; font-family:var(--f-mono); font-size:13px; color:var(--pos); letter-spacing:.1em; }
  .t00-card b { font-family:var(--f-display); font-size:21px; font-weight:600; color:var(--fg); line-height:1.15; }
  .t00-card span { font-size:15px; color:var(--muted); line-height:1.35; }
  .t00-card:not(:nth-child(6n))::after { content:'→'; position:absolute; right:-13px; top:50%; transform:translateY(-50%); color:var(--line2, #33426a); font-family:var(--f-mono); font-size:14px; }
  .t00-codes { font-family:var(--f-mono); font-size:15px; color:var(--muted); }
  `;
  document.head.appendChild(style);

  DFT.chapter({
    n: 0, title: 'Density Functional Theory', short: '2304517', divider: false,
    slides: [{
      title: 'Density Functional Theory', layout: 'title', viz: titleViz,
      html: `<div class="titlecard"><div class="viz bare" data-viz></div>
        <div class="copy">
          <div class="code">2304517 · LECTURE SERIES</div>
          <h1>Density<br>Functional<br><span>Theory</span></h1>
          <div class="sub">From the many-body Schrödinger equation to calculations on real materials. Twelve chapters; every equation on these slides is running live.</div>
          <div class="keys"><kbd>→</kbd><kbd>Space</kbd> next &nbsp; <kbd>←</kbd> back &nbsp; <kbd>O</kbd> all slides &nbsp; <kbd>F</kbd> full screen</div>
        </div>
        <div class="t00-eq">\\( E_0 = \\min_{n}\\Big\\{ F[n] + \\int v_{\\text{ext}}(\\vr)\\, n(\\vr)\\, \\dd\\vr \\Big\\} \\)</div>
        <div class="t00-label"></div></div>`,
    }],
  });

  DFT.chapter({
    n: 13, title: 'Summary', short: 'Summary', divider: false,
    slides: [{
      title: 'The whole chain', layout: 'title', viz: closingViz,
      html: `<div class="chapcard"><div class="viz bare" data-viz></div></div>
        <div class="t00-close">
          <div class="kicker"><b>Summary</b><span>2304517</span></div>
          <h1>From Ĥ&Psi; = E&Psi; to a number you can compare with experiment</h1>
          <p class="lead">Each step trades an impossible exact problem for a solvable one, and each trade has a price you now know how to check. Click a step to revisit it.</p>
          <div class="t00-chain">${CHAIN.map(([n, t, s]) => `<button type="button" class="t00-card" data-go="${n}"><i>CH ${String(n).padStart(2, '0')}</i><b>${t}</b><span>${s}</span></button>`).join('')}</div>
          <div class="t00-codes">Codes: ABINIT · VASP · Quantum ESPRESSO · WIEN2k · CASTEP</div>
        </div>`,
    }],
  });
})();
