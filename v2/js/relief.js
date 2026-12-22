/* The course as a contour map: the electron density of a water molecule cut into twelve sheets, one per lesson.
 * n(r) = Σ_A a_A exp(−ζ |r − R_A|). Sheets are the regions n > n_k for twelve iso-values equally spaced in ln n,
 * recomputed with marching squares whenever an atom moves. */
(function () {
  'use strict';
  const DFT = window.DFT, Z = 1.9, DLN = 0.494, R0 = 3.1, N = 12;
  const EQ = [{ el: 'O', a: 1, x: 0, y: -0.55 }, { el: 'H', a: 0.42, x: -1.42, y: 0.58 }, { el: 'H', a: 0.42, x: 1.42, y: 0.58 }];
  const X0 = -5.4, Y0 = -4.6, STEP = 0.085, W = 128, H = 112, CELLS = W * H;
  const LNL = [...Array(N)].map((_, k) => -Z * R0 + k * DLN);
  const F = new Float32Array(CELLS), nextE = new Int32Array(2 * CELLS), stamp = new Int32Array(2 * CELLS);
  let mark = 0;

  function field(at) {
    for (let j = 0; j < H; j++) for (let i = 0; i < W; i++) {
      const x = X0 + i * STEP, y = Y0 + j * STEP; let s = 0;
      for (const p of at) s += p.a * Math.exp(-Z * Math.sqrt((x - p.x) ** 2 + (y - p.y) ** 2 + 0.004));
      F[j * W + i] = i === 0 || j === 0 || i === W - 1 || j === H - 1 ? -99 : Math.log(s);
    }
  }
  /** closed loops of ln n = L, higher density on the left (outer loops counter-clockwise, holes clockwise) */
  function loops(L) {
    mark++; const V = CELLS, starts = [];
    const add = (a, b) => { nextE[a] = b; stamp[a] = mark; starts.push(a); };
    for (let j = 0; j < H - 1; j++) for (let i = 0; i < W - 1; i++) {
      const o = j * W + i, a = F[o] > L, b = F[o + 1] > L, c = F[o + W + 1] > L, d = F[o + W] > L, code = a | (b << 1) | (c << 2) | (d << 3);
      if (code === 0 || code === 15) continue;
      const B = o, T = o + W, Lf = V + o, R = V + o + 1;
      switch (code) {
        case 1: add(B, Lf); break; case 2: add(R, B); break; case 4: add(T, R); break; case 8: add(Lf, T); break;
        case 3: add(R, Lf); break; case 6: add(T, B); break; case 12: add(Lf, R); break; case 9: add(B, T); break;
        case 7: add(T, Lf); break; case 14: add(Lf, B); break; case 13: add(B, R); break; case 11: add(R, T); break;
        default: { const mid = (F[o] + F[o + 1] + F[o + W] + F[o + W + 1]) / 4 > L; if (code === 5) mid ? (add(B, R), add(T, Lf)) : (add(B, Lf), add(T, R)); else mid ? (add(Lf, B), add(R, T)) : (add(R, B), add(Lf, T)); }
      }
    }
    const pt = (e) => { const v = e >= V, o = v ? e - V : e, i = o % W, j = (o / W) | 0, f0 = F[o], f1 = F[v ? o + W : o + 1], t = Math.max(0, Math.min(1, (L - Math.max(f0, L - 3)) / (Math.max(f1, L - 3) - Math.max(f0, L - 3) || 1))); return [X0 + (i + (v ? 0 : t)) * STEP, Y0 + (j + (v ? t : 0)) * STEP]; };
    const out = [];
    for (const s of starts) {
      if (stamp[s] !== mark) continue; const p = []; let e = s, k = 0;
      while (stamp[e] === mark && k++ < 5000) { stamp[e] = 0; if (k % 2) p.push(pt(e)); e = nextE[e]; }
      if (p.length > 5) out.push(p);
    }
    return out;
  }
  const area = (p) => { let s = 0; for (let i = 0, j = p.length - 1; i < p.length; j = i++) s += p[j][0] * p[i][1] - p[i][0] * p[j][1]; return s / 2; };
  const inside = (q, p) => { let r = false; for (let i = 0, j = p.length - 1; i < p.length; j = i++) if (p[i][1] > q[1] !== p[j][1] > q[1] && q[0] < ((p[j][0] - p[i][0]) * (q[1] - p[i][1])) / (p[j][1] - p[i][1]) + p[i][0]) r = !r; return r; };

  /** relief(host, {focus, onHover(i|null), onPick(i)}) */
  DFT.relief = function (host, o = {}) {
    const THREE = window.THREE; if (!THREE) return null;
    let renderer; try { renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true }); } catch (e) { return null; }
    renderer.setClearColor(0, 0); renderer.shadowMap.enabled = true; renderer.shadowMap.type = THREE.PCFSoftShadowMap; renderer.outputEncoding = THREE.sRGBEncoding;
    const cv = renderer.domElement; host.appendChild(cv); cv.style.cssText = 'position:absolute;inset:0;width:100%;height:100%;touch-action:pan-y';
    const scene = new THREE.Scene(), cam = new THREE.PerspectiveCamera(26, 1, 1, 100), world = new THREE.Group(); scene.add(world);
    const hemi = new THREE.HemisphereLight(0xffffff, 0xffffff, 0.6), sun = new THREE.DirectionalLight(0xffffff, 0.9);
    sun.position.set(-5, 6, 11); sun.castShadow = true; sun.shadow.mapSize.set(2048, 2048); sun.shadow.radius = 5; sun.shadow.bias = -0.0008; sun.shadow.normalBias = 0.02;
    Object.assign(sun.shadow.camera, { left: -7, right: 7, top: 7, bottom: -7, near: 2, far: 30 }); scene.add(hemi, sun);
    const table = new THREE.Mesh(new THREE.PlaneGeometry(40, 40), new THREE.ShadowMaterial({ opacity: 0.16 })); table.receiveShadow = true; table.position.z = -0.12; world.add(table);
    const TH = 0.075, GAP = 0.17, atoms = EQ.map((p) => ({ ...p, vx: 0, vy: 0 }));
    const sheets = [...Array(N)].map((_, i) => {
      const mat = new THREE.MeshStandardMaterial({ roughness: 0.82, metalness: 0 }), m = new THREE.Mesh(new THREE.BufferGeometry(), mat);
      m.castShadow = m.receiveShadow = true; m.userData.i = i;
      const line = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ transparent: true })); m.add(line); world.add(m);
      return { m, mat, line, z: i * GAP, v: 0 };
    });
    // nuclei: handles standing on the summit
    const label = (t, fg) => { const c = document.createElement('canvas'); c.width = c.height = 96; const g = c.getContext('2d'); g.font = 'bold 62px "Times New Roman",Times,serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillStyle = fg; g.fillText(t, 48, 52); return new THREE.CanvasTexture(c); };
    const pins = atoms.map((p) => {
      const g = new THREE.Group(), r = p.el === 'O' ? 0.235 : 0.19, ball = new THREE.Mesh(new THREE.SphereGeometry(r, 32, 24), new THREE.MeshStandardMaterial({ roughness: 0.4 }));
      ball.castShadow = true; const tag = new THREE.Sprite(new THREE.SpriteMaterial({ transparent: true, depthWrite: false })); tag.scale.set(r * 1.9, r * 1.9, 1); tag.renderOrder = 5;
      const stem = new THREE.Mesh(new THREE.CylinderGeometry(0.022, 0.022, 1, 10), new THREE.MeshStandardMaterial({ roughness: 0.6 })); stem.rotation.x = Math.PI / 2;
      g.add(ball, tag, stem); world.add(g); return { g, ball, tag, stem, r };
    });

    function paint() {
      const dark = DFT.theme === 'dark', C = DFT.col, tones = DFT.tones, base = new THREE.Color(dark ? '#1b2c32' : '#e6edec').convertSRGBToLinear();
      hemi.intensity = dark ? 0.4 : 0.6; hemi.groundColor.set(dark ? 0x10242a : 0xcfdcdc); sun.intensity = dark ? 0.62 : 0.5; table.material.opacity = dark ? 0.4 : 0.15;
      sheets.forEach((s, i) => {
        const c = new THREE.Color(tones[i]).convertSRGBToLinear(); if (o.focus != null && i !== o.focus) c.lerp(base, 0.8);
        s.mat.color.copy(c); s.mat.emissive.copy(c).multiplyScalar(dark ? 0.12 : 0);
        s.line.material.color.set(dark ? '#ffffff' : '#0d1f24'); s.line.material.opacity = dark ? 0.2 : 0.22;
      });
      pins.forEach((p, k) => { const c = new THREE.Color(dark ? '#eef5f4' : '#10262c').convertSRGBToLinear(); p.ball.material.color.copy(c); p.stem.material.color.copy(c); if (p.tag.material.map) p.tag.material.map.dispose(); p.tag.material.map = label(atoms[k].el, dark ? '#10262c' : '#ffffff'); p.tag.material.needsUpdate = true; });
      dirty = true;
    }
    function rebuild() {
      field(atoms);
      sheets.forEach((s, k) => {
        const ls = loops(LNL[k]), outer = ls.filter((p) => area(p) > 0), holes = ls.filter((p) => area(p) < 0);
        const pos = [], nor = [], lin = []; let any = false;
        outer.forEach((p) => {
          any = true; const hs = holes.filter((h) => inside(h[0], p)), all = [p, ...hs], v2 = all.map((r) => r.map(([x, y]) => new THREE.Vector2(x, y)));
          const tri = THREE.ShapeUtils.triangulateShape(v2[0], v2.slice(1)), flat = all.flat();
          for (const t of tri) for (const q of t) { pos.push(flat[q][0], flat[q][1], TH); nor.push(0, 0, 1); }
          all.forEach((r) => {
            const n = r.length, nm = r.map((q, i) => { const a = r[(i + n - 1) % n], b = r[(i + 1) % n], dx = b[0] - a[0], dy = b[1] - a[1], l = Math.hypot(dx, dy) || 1; return [dy / l, -dx / l]; });
            for (let i = 0; i < n; i++) {
              const j = (i + 1) % n, a = r[i], b = r[j], na = nm[i], nb = nm[j];
              pos.push(a[0], a[1], 0, b[0], b[1], 0, b[0], b[1], TH, a[0], a[1], 0, b[0], b[1], TH, a[0], a[1], TH);
              nor.push(na[0], na[1], 0, nb[0], nb[1], 0, nb[0], nb[1], 0, na[0], na[1], 0, nb[0], nb[1], 0, na[0], na[1], 0);
              lin.push(a[0], a[1], TH + 0.004, b[0], b[1], TH + 0.004);
            }
          });
        });
        s.m.visible = any; s.m.geometry.dispose(); s.line.geometry.dispose();
        const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute('normal', new THREE.Float32BufferAttribute(nor, 3)); if (any) g.computeBoundingSphere(); s.m.geometry = g;
        const lg = new THREE.BufferGeometry(); lg.setAttribute('position', new THREE.Float32BufferAttribute(lin, 3)); s.line.geometry = lg;
      });
      pins.forEach((p, k) => { const a = atoms[k], i = Math.max(0, Math.min(W - 1, Math.round((a.x - X0) / STEP))), j = Math.max(0, Math.min(H - 1, Math.round((a.y - Y0) / STEP))); p.top = Math.max(-1, Math.min(N - 1, Math.floor((F[j * W + i] - LNL[0]) / DLN + 1e-6))); });
    }
    let dirty = true, active = o.focus != null ? o.focus : null, hover = null, drag = null, visible = true, raf = 0, last = 0, t = 0, moved = 0, tilt = [0, 0], want = [0, 0], frame = 0;
    const toCam = new THREE.Vector3(), ray = new THREE.Raycaster(), M = new THREE.Vector2();
    const aim = (e) => { const r = cv.getBoundingClientRect(); M.set(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1); ray.setFromCamera(M, cam); };
    const hitPin = () => { let b = null, bd = 0.42; pins.forEach((p, k) => { const w = p.ball.getWorldPosition(new THREE.Vector3()), d = ray.ray.distanceToPoint(w); if (d < bd) { bd = d; b = k; } }); return b; };
    const hitSheet = () => { const h = ray.intersectObjects(sheets.map((s) => s.m), false)[0]; return h ? h.object.userData.i : null; };
    const setHover = (i) => { if (i === hover) return; hover = i; if (o.focus == null) active = i; if (o.onHover) o.onHover(i); };
    cv.addEventListener('pointermove', (e) => {
      aim(e); if (e.pointerType === 'mouse') want = [M.x, M.y];
      if (drag) {
        const pl = new THREE.Plane(), n = new THREE.Vector3(0, 0, 1).transformDirection(world.matrixWorld), p0 = drag.pin.ball.getWorldPosition(new THREE.Vector3()); pl.setFromNormalAndCoplanarPoint(n, p0);
        const h = ray.ray.intersectPlane(pl, new THREE.Vector3()); if (!h) return; world.worldToLocal(h);
        const a = atoms[drag.k]; a.x = Math.max(-2.7, Math.min(2.7, h.x)); a.y = Math.max(-2.1, Math.min(1.9, h.y)); a.vx = a.vy = 0; moved++; dirty = true; return;
      }
      const p = hitPin(); cv.style.cursor = p != null ? 'grab' : 'default';
      const s = p != null ? null : hitSheet(); if (s != null && o.focus == null) cv.style.cursor = 'pointer'; if (e.pointerType === 'mouse') setHover(s);
    });
    cv.addEventListener('pointerdown', (e) => { aim(e); const k = hitPin(); moved = 0; if (k != null) { drag = { k, pin: pins[k] }; cv.setPointerCapture(e.pointerId); cv.style.cursor = 'grabbing'; cv.style.touchAction = 'none'; } });
    cv.addEventListener('pointerup', (e) => { const was = drag; drag = null; cv.style.touchAction = 'pan-y'; if (was) return; aim(e); const s = hitSheet(); if (e.pointerType === 'mouse') { if (s != null && o.onPick) o.onPick(s); } else if (s != null) { if (s === hover && o.onPick) o.onPick(s); else setHover(s); } });
    cv.addEventListener('pointercancel', () => { drag = null; });
    cv.addEventListener('pointerleave', () => { want = [0, 0]; if (!drag) setHover(null); });

    function fit() {
      const w = host.clientWidth, h = host.clientHeight; if (!w || !h) return; renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1)); renderer.setSize(w, h, false);
      cam.aspect = w / h; const need = o.span || 9.4, half = Math.tan((cam.fov * Math.PI) / 360); cam.userData.d = Math.max(need / 2 / half / cam.aspect, (o.tall || 8.6) / 2 / half); cam.updateProjectionMatrix();
    }
    function loop(now) {
      raf = requestAnimationFrame(loop); const dt = last ? Math.min(0.04, (now - last) / 1000) : 0; last = now; if (!visible) return; t += dt; frame++;
      let busy = false;
      atoms.forEach((a, k) => { // released atoms relax back to the equilibrium geometry
        if (drag && drag.k === k) return; const e = EQ[k], b = DFT.reduceMotion || o.still ? 0 : 0.05 * Math.sin(t * 1.5) * (k ? 1 : -0.35), d = Math.hypot(e.x, e.y + 0.55) || 1, tx = e.x + (k ? (e.x / d) * b : 0), ty = e.y + (k ? ((e.y + 0.55) / d) * b : b * 0.6);
        a.vx += (60 * (tx - a.x) - 7 * a.vx) * dt; a.vy += (60 * (ty - a.y) - 7 * a.vy) * dt; a.x += a.vx * dt; a.y += a.vy * dt; if (Math.hypot(a.vx, a.vy) > 0.004) busy = true;
      });
      const spring = drag || atoms.some((a, k) => Math.hypot(a.x - EQ[k].x, a.y - EQ[k].y) > 0.09);
      if (dirty || spring || (busy && frame % 3 === 0)) { rebuild(); dirty = false; }
      sheets.forEach((s, i) => { const open = active != null && !drag ? (i > active ? (o.open || 0.62) : i === active ? 0.1 : 0) : 0, z = i * GAP + open; s.v += (120 * (z - s.z) - 17 * s.v) * dt; s.z += s.v * dt; s.m.position.z = s.z; });
      toCam.set(0, 0, 1).applyQuaternion(world.quaternion.clone().invert());
      pins.forEach((p, k) => { const z0 = p.top >= 0 ? sheets[p.top].z + TH : 0, len = 0.3; p.g.position.set(atoms[k].x, atoms[k].y, z0); p.stem.scale.y = len; p.stem.position.z = len / 2; p.ball.position.z = len + p.r * 0.8; p.tag.position.copy(toCam).multiplyScalar(p.r * 1.7); p.tag.position.z += p.ball.position.z; });
      tilt[0] += (want[0] - tilt[0]) * Math.min(1, dt * 4); tilt[1] += (want[1] - tilt[1]) * Math.min(1, dt * 4);
      world.rotation.set(-0.72 - tilt[1] * 0.1, 0, 0.2 + tilt[0] * 0.13, 'XYZ'); world.position.set(0, 0.25, 0);
      cam.position.set(0, 0, cam.userData.d || 30); cam.lookAt(0, 0, 0); renderer.render(scene, cam);
    }
    const ro = new ResizeObserver(fit); ro.observe(host); const io = new IntersectionObserver((e) => { visible = e[0].isIntersecting; }); io.observe(host);
    fit(); paint(); raf = requestAnimationFrame(loop);
    return { setActive: (i) => { active = i; }, theme: paint, atoms, bench: () => { const a = performance.now(); for (let i = 0; i < 20; i++) rebuild(); return (performance.now() - a) / 20; }, destroy() { cancelAnimationFrame(raf); ro.disconnect(); io.disconnect(); renderer.dispose(); cv.remove(); } };
  };
})();
