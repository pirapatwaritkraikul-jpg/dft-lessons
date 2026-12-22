/* Lesson sculptures: one three-dimensional field per lesson, evaluated on a grid from the formula in its caption and
 * drawn by ray-marching its iso-surface. A plane fixed to the viewer cuts the solid open; turning the solid therefore
 * sweeps the section through it, and the face shows the field inside, with contour lines at equal steps of ln n. */
(function () {
  'use strict';
  const DFT = window.DFT, N = 72, { exp, sqrt, abs, cos, sin, log, PI, min, max, hypot } = Math;
  const S3 = sqrt(3), flat = (f) => (x, y, z) => f(x, z, y);
  // ---- helpers for molecules (positions and lengths in bohr)
  const atoms = (list) => (x, y, z) => { let s = 0; for (const a of list) s += a[3] * exp(-a[4] * sqrt((x - a[0]) ** 2 + (y - a[1]) ** 2 + (z - a[2]) ** 2)); return s; };
  const ring = (r, z = 0) => [...Array(6)].map((_, k) => [r * cos((k * PI) / 3), r * sin((k * PI) / 3), z]);
  const box = (x, y, z, h, r) => { const a = max(abs(x) - h + r, 0), b = max(abs(y) - h + r, 0), c = max(abs(z) - h + r, 0); return r - sqrt(a * a + b * b + c * c); }; // >0 inside a rounded cube
  const h2 = (R) => { const n = (x, y, z) => { const a = exp(-1.15 * hypot(x - R / 2, y, z)), b = exp(-1.15 * hypot(x + R / 2, y, z)); return ((a + b) ** 2) / (2 + 2 * exp(-1.15 * R) * (1 + 1.15 * R + (1.15 * R) ** 2 / 3)); }; return n; };
  // j1(x)/x · 3
  const j3 = (x) => (x < 0.05 ? 1 - (x * x) / 10 : (3 * (sin(x) - x * cos(x))) / (x * x * x));

  /* Each entry: half = half-width of the grid box, n(x,y,z) = the field, or g for a field that is already on a log/linear
   * scale; lo = iso-value of the outer surface; top = ln(n_max/lo) shown at the hot end; sign = phase or spin. */
  const oh = 1.81, ang = (104.5 / 2) * (PI / 180), R6 = ring(2.63), H6 = ring(4.68);
  const cc = 2.69, sheet = (z, sx) => { const o = []; for (let i = -4; i <= 4; i++) for (let j = -4; j <= 4; j++) for (const b of [0, 1]) { const x = cc * S3 * (i + j / 2) + sx, y = cc * (1.5 * j + b) - cc / 2; if (x * x + y * y < 60) o.push([x, y, z, 1, 1.9]); } return o; };
  const FIELDS = [
    { what: 'Model electron density of a water molecule', eq: 'n(r) = Σ_A a_A exp(−ζ_A|r − R_A|)', half: 4.4, lo: 0.05, top: 3.4, n: atoms([[0, -0.55, 0, 3.2, 1.75], [oh * sin(ang), oh * cos(ang) - 0.55, 0, 0.62, 1.55], [-oh * sin(ang), oh * cos(ang) - 0.55, 0, 0.62, 1.55]]), tilt: [0.25, 0.3], cut: 0.12 },
    { what: 'A stationary state of hydrogen, 3d_{z²}', eq: '|ψ|² with ψ ∝ (3z² − r²) e^{−r/3}', half: 24, lo: 0.012, top: 3.4, n: (x, z, y) => { const r2 = x * x + y * y + z * z; return ((3 * z * z - r2) * exp(-sqrt(r2) / 3)) ** 2 * 0.004; }, sign: (x, z, y) => 3 * z * z - (x * x + y * y + z * z), tilt: [0.32, 0.5], cut: 0.3 },
    { what: 'H₂ with its nuclei moving; the electrons follow', eq: 'n(r; R), R from 1.1 to 2.6 bohr', half: 3.7, lo: 0.03, top: 2.5, n: h2(1.1), n2: h2(2.6), osc: 2.6, tilt: [0.22, 0.35], cut: 0.1 },
    { what: 'Three electrons, seen by a fourth of the same spin', eq: 'n(r) − |γ(r, r′)|² / n(r′)', half: 3.5, lo: 0.012, top: 2.9, n: (x, y, z) => { const e = exp(-(x * x + y * y + z * z)), q = [0.85, 0.35, 0.75], qq = 1 + 2 * (q[0] ** 2 + q[1] ** 2 + q[2] ** 2), g = 1 + 2 * (x * q[0] + y * q[1] + z * q[2]); return e * (1 + 2 * (x * x + y * y + z * z) - (g * g) / qq) * 0.18; }, tilt: [0.2, -0.3], cut: 0.1 },
    { what: 'Fourteen independent electrons in a cubic box', eq: 'n(r) = 2 Σ_i |φ_i(r)|²', half: 0.57, lo: 0.35, top: 3.5, n: (x, y, z) => { if (max(abs(x), abs(y), abs(z)) >= 0.5) return 1e-6; const s = (k, u) => sin(k * PI * (u + 0.5)) ** 2, a = s(1, x), b = s(1, y), c = s(1, z), A = s(2, x), B = s(2, y), C = s(2, z); return 2 * (a * b * c + A * b * c + a * B * c + a * b * C + A * B * c + A * b * C + a * B * C); }, tilt: [0.5, 0.6], cut: 0.32 },
    { what: 'Benzene (model). The density alone gives away every nucleus', eq: 'n(r) ↔ v_ext(r)', half: 7, lo: 0.014, top: 4.4, n: flat(atoms([...R6.map((p) => [...p, 1.6, 1.7]), ...H6.map((p) => [...p, 0.45, 1.6])])), tilt: [0.8, 0.1], cut: 0.1 },
    { what: 'Thomas–Fermi density in a crystal potential', eq: 'n(r) ∝ [μ − v(r)]^{3/2}', half: 1.08, lo: 1, top: 1.25, g: (x, y, z) => { const c = cos(2 * PI * x) + cos(2 * PI * y) + cos(2 * PI * z); return min(1.15 * (c + 0.12) * 0.62, 9 * box(x, y, z, 0.96, 0.06)); }, tilt: [0.5, 0.6], cut: 0.35 },
    { what: 'One occupied orbital of benzene, built from six p_z functions', eq: 'φ_i(r) = Σ_A c_A p_z(r − R_A), light and dark for its two signs', half: 7.4, lo: 0.0034, top: 3.4, ...(() => { const c = [1, 0.5, -0.5, -1, -0.5, 0.5], p = (x, y, z) => { let s = 0; for (let k = 0; k < 6; k++) s += c[k] * z * exp(-0.98 * sqrt((x - R6[k][0]) ** 2 + (y - R6[k][1]) ** 2 + z * z)); return s; }; return { n: flat((x, y, z) => p(x, y, z) ** 2 * 0.3), sign: flat(p) }; })(), tilt: [0.6, 0.2], cut: 0.25 },
    { what: 'The exchange hole of the electron gas, ringed by weaker shells', eq: 'n_x ∝ [ j_1(k_F u) / (k_F u) ]²', half: 11.6, lo: 0.0011, top: 6.4, g: (x, y, z) => { const r = hypot(x, y, z), h = j3(r) ** 2; return min(log(h / 0.0011 + 1e-6), (10.9 - r) * 2); }, tilt: [0.2, 0.3], cut: 0.0 },
    { what: 'An antiferromagnet: neighbours carry opposite spin', eq: 'm(r) = n_↑(r) − n_↓(r)', half: 1.2, lo: 0.26, top: 1.25, ...(() => { const site = (x, y, z) => { const r2 = x * x + y * y + z * z + 1e-9, r = sqrt(r2), a = (x * x - y * y) / r2, b = (3 * z * z - r2) / r2 / S3; return (a * a + b * b) * (r / 0.19) ** 4 * exp(4 - r / 0.0475); }; const f = (x, y, z) => { let s = 0; const X = x < 0 ? 0 : 1, Y = y < 0 ? 0 : 1, Z = z < 0 ? 0 : 1; s = site(x - X + 0.5, y - Y + 0.5, z - Z + 0.5) * ((X + Y + Z) % 2 ? -1 : 1); return s; }; return { n: (x, y, z) => abs(f(x, y, z)) + 1e-7, sign: f }; })(), tilt: [0.42, 0.5], cut: 0.55 },
    { what: 'Two graphene sheets, held only by van der Waals forces', eq: 'n(r) ≈ 0 between the sheets, 3.35 Å apart', half: 10, lo: 0.06, top: 2.6, n: flat(atoms([...sheet(-3.17, 0), ...sheet(3.17, 0).map((a) => [a[0], a[1] + cc, a[2], a[3], a[4]])])), tilt: [0.45, 0.0], cut: 0.35 },
    { what: 'Fermi surface of a noble metal in its Brillouin zone', eq: 'E(k) = E_F for a half-filled fcc band', half: 1.18, lo: 1, top: 2.6, g: (x, y, z) => { const c = [cos(PI * x), cos(PI * y), cos(PI * z)], e = -(c[0] * c[1] + c[1] * c[2] + c[2] * c[0]) - 0.1 * (cos(2 * PI * x) + cos(2 * PI * y) + cos(2 * PI * z)), a = abs(x), b = abs(y), d = abs(z), bz = min(1 - max(a, b, d), (1.5 - a - b - d) / S3); const p = 1.15 * (0.326 - e), q = 7 * bz; return -log(exp(-9 * max(-5, p)) + exp(-9 * max(-5, q))) / 9; }, tilt: [0.42, 0.55], cut: 0.3 },
  ];
  DFT.fields = FIELDS;

  /** evaluate a field on the N³ grid in slices so the page never stalls */
  const cache = [];
  function grid(i) {
    if (cache[i]) return cache[i];
    return (cache[i] = (async () => {
      const f = FIELDS[i], val = (k, x, y, z) => (f.g ? f.g(x, y, z) : log((k ? f.n2 : f.n)(x, y, z) + 1e-30) - log(f.lo)); let ext = 0, rad = 0;
      { const M = 44; for (let c = 0; c < M; c++) for (let b = 0; b < M; b++) for (let a = 0; a < M; a++) { const p = [a, b, c].map((k) => ((k + 0.5) / M * 2 - 1) * f.half); if (val(0, ...p) > 0 || (f.n2 && val(1, ...p) > 0)) { ext = max(ext, abs(p[0]), abs(p[1]), abs(p[2])); rad = max(rad, hypot(...p)); } } ext += f.half / M; rad += f.half / M; await new Promise((r) => setTimeout(r, 0)); }
      const H = min(f.half, ext * 1.07); f.r = rad / H;
      const out = [new Float32Array(2 * N * N * N)]; if (f.n2) out.push(new Float32Array(2 * N * N * N));
      let t0 = performance.now(); const u = (k) => ((k + 0.5) / N * 2 - 1) * H;
      for (let c = 0; c < N; c++) {
        for (let b = 0; b < N; b++) for (let a = 0; a < N; a++) {
          const x = u(a), y = u(b), z = u(c), o = 2 * (a + N * (b + N * c)), s = f.sign ? (f.sign(x, y, z) < 0 ? -1 : 1) : 0;
          const edge = a === 0 || b === 0 || c === 0 || a === N - 1 || b === N - 1 || c === N - 1;
          out.forEach((A, k) => { const v = max(-5, min(12, edge ? min(-0.3, val(k, x, y, z)) : val(k, x, y, z))); A[o] = s ? s * log(1 + exp(v / 2)) : v; A[o + 1] = s; });
        }
        if (performance.now() - t0 > 7) { await new Promise((r) => setTimeout(r, 0)); t0 = performance.now(); }
      }
      return out;
    })());
  }

  const VS = '#version 300 es\nin vec2 p;out vec2 v;void main(){v=p;gl_Position=vec4(p,0.,1.);}';
  const FS = `#version 300 es
precision highp float;precision highp sampler3D;
in vec2 v;out vec4 o;
uniform sampler3D A,B;uniform sampler2D ramp;uniform float mx,cut,px,top,sgn,asp,zoom,shade;uniform vec2 off;uniform mat3 R;uniform vec3 ground,porc,alt,cn;
const vec3 L=normalize(vec3(-.55,.8,.62));
uniform vec2 sg;
vec2 V(vec2 c,float s){if(s<.5)return vec2(c.r,0.);return vec2(2.*log(max(exp(abs(c.r))-1.,1e-3)),sign(c.r));}
vec2 F(vec3 p){vec3 q=p*.5+.5;return mix(V(texture(A,q).rg,sg.x),V(texture(B,q).rg,sg.y),mx);}
float g(vec3 p){return F(p).r;}
vec3 grad(vec3 p){const float e=.03;return vec3(g(p+vec3(e,0,0))-g(p-vec3(e,0,0)),g(p+vec3(0,e,0))-g(p-vec3(0,e,0)),g(p+vec3(0,0,e))-g(p-vec3(0,0,e)))/(2.*e);}
float open_(vec3 p){return step(dot(p,cn),cut);} // 1 where the solid is kept
void main(){
  vec2 u=(v-off)*vec2(asp,1.)/zoom;
  vec3 ro=vec3(0,0,5.2),rd=normalize(vec3(u*.36,-1.));
  vec3 O=transpose(R)*ro,D=transpose(R)*rd,N0=transpose(R)*cn,LL=transpose(R)*L;
  vec3 a=(-1.-O)/D,b=(1.-O)/D,lo=min(a,b),hi=max(a,b);
  float t0=max(max(lo.x,lo.y),lo.z),t1=min(min(hi.x,hi.y),hi.z);
  o=vec4(0);if(t1<=t0)return;
  float dn=dot(rd,cn),tp=(cut-dot(ro,cn))/dn;bool plane=false;
  if(dn<0.&&tp>t0){t0=tp;plane=true;} // everything in front of the plane is removed
  if(t1<=t0)return;
  float dt=(t1-t0)/84.,t=t0,gp=g(O+D*t0),best=gp,tb=t0;bool hit=false,face=false;
  if(gp>0.){hit=true;face=plane;}
  else for(int i=0;i<84;i++){t+=dt;float q=g(O+D*t);if(q>best){best=q;tb=t;}if(q>0.){float x0=t-dt,x1=t,q0=gp,q1=q;for(int k=0;k<4;k++){float m=mix(x0,x1,clamp(q0/(q0-q1),.05,.95)),qm=g(O+D*m);if(qm>0.){x1=m;q1=qm;}else{x0=m;q0=qm;}}t=x1;hit=true;break;}gp=q;}
  float alpha=1.;
  if(!hit){float s=length(grad(O+D*tb)),w=px*tb*.36/zoom;alpha=smoothstep(-w*s*1.1,0.,best);if(alpha<.01)return;t=tb;}
  vec3 p=O+D*t;vec2 f=F(p);vec3 n=-normalize(grad(p)+1e-5);
  vec3 mat=mix(porc,alt,clamp(-f.g*1.5,0.,1.)*sgn),c;
  // light: one key, a sky of the ground colour, occlusion read from the field itself
  float occ=1.;for(int k=1;k<4;k++){float h=.06*float(k)*float(k);vec3 q=p+n*h;occ-=.2*smoothstep(-.4,.9,g(q))*step(dot(R*q,cn),cut);}
  float sh=1.;for(int k=0;k<14;k++){float s=.05+.075*float(k);vec3 q=p+LL*s+n*.03;if(dot(R*q,cn)<cut&&max(abs(q.x),max(abs(q.y),abs(q.z)))<1.)sh=min(sh,1.-smoothstep(-.12,.5,g(q)));}
  if(face){
    float tt=clamp(f.r/top,0.,1.),w=fwidth(f.r)+1e-4,k=f.r/(top/11.),line=1.-smoothstep(.0,1.35,abs(fract(k-.5)-.5)/(w/(top/11.)));
    float row=sgn>.5?(f.g<0.?.8333:.5):.1667;c=texture(ramp,vec2(tt*.98+.01,row)).rgb;
    c=mix(c,c*.35,line*.42*step(.5,k)*step(w,.6));
    float rim=1.-smoothstep(0.,1.6*w,f.r-.0);c=mix(c,mat*.82,max(rim,0.)*.9);
    c*=mix(1.,.86,shade*(1.-sh)*.6);
  }else{
    vec3 N=R*n,V=-rd;float dif=max(dot(N,L),0.)*mix(1.,sh,.72),sky=.5+.5*N.y,fr=pow(1.-max(dot(N,V),0.),3.2);vec3 H=normalize(L+V);float sp=pow(max(dot(N,H),0.),48.)*sh;
    vec3 amb=mix(ground*.95,mix(ground,vec3(1.),.72),sky);
    c=mat*(amb*.62*max(occ,.25)+dif*.72)+vec3(1.)*sp*.22+mix(ground,vec3(1.),.5)*fr*.34*max(occ,.3);
  }
  c=c/(1.+max(max(c.r,max(c.g,c.b))-1.,0.)*.9);
  o=vec4(pow(clamp(c,0.,1.),vec3(1./2.2)),1.)*alpha;
}`;
  const lin = (h) => [1, 3, 5].map((k) => (parseInt(h.slice(k, k + 2), 16) / 255) ** 2.2);
  // section colours: the course's density ramp, then the two signs of an orbital or a spin density
  const RAMP = DFT.ramp ? [DFT.ramp([[0, '#eafaf5'], [0.14, '#8fe3d2'], [0.32, '#19b3b8'], [0.48, '#1673d1'], [0.62, '#4a35c9'], [0.75, '#b2249b'], [0.87, '#ff3d55'], [0.95, '#ff8b2b'], [1, '#ffd84a']]), DFT.ramp([[0, '#fff3e6'], [0.4, '#ffb057'], [0.75, '#ff5a2a'], [1, '#c4123f']]), DFT.ramp([[0, '#dff6ff'], [0.4, '#46bdf0'], [0.75, '#1f63e0'], [1, '#3a1fa8']])] : null;

  /** sculpt(host, {i, ground, dark}) → {show(i), ground(hex), cut(v), destroy} */
  DFT.sculpt = function (host, o = {}) {
    const cv = document.createElement('canvas'), gl = cv.getContext('webgl2', { alpha: true, premultipliedAlpha: true, antialias: false, powerPreference: 'high-performance' });
    if (!gl || !RAMP) return null;
    cv.className = 'sculpt'; host.appendChild(cv);
    const sh = (ty, src) => { const s = gl.createShader(ty); gl.shaderSource(s, src); gl.compileShader(s); return s; }, P = gl.createProgram();
    gl.attachShader(P, sh(gl.VERTEX_SHADER, VS)); gl.attachShader(P, sh(gl.FRAGMENT_SHADER, FS)); gl.linkProgram(P);
    if (!gl.getProgramParameter(P, gl.LINK_STATUS)) { gl.getAttachedShaders(P).forEach((s) => console.error('sculpt: ' + gl.getShaderInfoLog(s))); cv.remove(); return null; }
    gl.useProgram(P); const U = {}; for (let k = 0, m = gl.getProgramParameter(P, gl.ACTIVE_UNIFORMS); k < m; k++) { const a = gl.getActiveUniform(P, k); U[a.name] = gl.getUniformLocation(P, a.name); }
    gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer()); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW); const loc = gl.getAttribLocation(P, 'p'); gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, 2, gl.FLOAT, false, 0, 0);
    const rt = gl.createTexture(), px = new Uint8Array(256 * 3 * 4); RAMP.forEach((r, j) => { for (let k = 0; k < 256; k++) { const c = r(k / 255), q = 4 * (j * 256 + k); px[q] = c[0]; px[q + 1] = c[1]; px[q + 2] = c[2]; px[q + 3] = 255; } });
    gl.activeTexture(gl.TEXTURE2); gl.bindTexture(gl.TEXTURE_2D, rt); gl.texImage2D(gl.TEXTURE_2D, 0, gl.SRGB8_ALPHA8, 256, 3, 0, gl.RGBA, gl.UNSIGNED_BYTE, px); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    const vol = [];
    const volume = async (i) => { if (vol[i]) return vol[i]; const g = await grid(i); if (dead) return null; vol[i] = vol[i] || g.map((d) => { const t = gl.createTexture(); gl.activeTexture(gl.TEXTURE3); gl.bindTexture(gl.TEXTURE_3D, t); gl.texImage3D(gl.TEXTURE_3D, 0, gl.RG16F, N, N, N, 0, gl.RG, gl.FLOAT, d); [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER].forEach((k) => gl.texParameteri(gl.TEXTURE_3D, k, gl.LINEAR)); [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T, gl.TEXTURE_WRAP_R].forEach((k) => gl.texParameteri(gl.TEXTURE_3D, k, gl.CLAMP_TO_EDGE)); return t; }); return vol[i]; };
    let dead = false, cur = -1, from = -1, mix = 1, want = -1, visible = true, raf = 0, last = 0, t = 0, W = 0, Hh = 0, q = 1, slow = 0, fast = 0, frames = 0, dirty = true;
    const qmax = (window.devicePixelRatio || 1) < 1.5 ? 1.5 : 1; let ry = 0, rx = 0, vx = 0, vy = 0, drag = null, cut = 1.6, cutTo = null, user = -1e9, still = false;
    let ground = lin(o.ground || '#2b3fd6'), porc = lin('#f7f6f3'), alt = lin('#1a1c26'), shade = 1;
    const cn = (() => { const n = [0.42, 0.34, 0.84], l = hypot(...n); return n.map((k) => k / l); })();
    async function show(i, now) {
      want = i; const v = await volume(i); if (dead || !v || want !== i || cur === i) return;
      if (cur < 0 || now) { from = cur = i; mix = 1; } else { from = cur; cur = i; mix = 0; }
      if (cutTo == null) cutTo = FIELDS[i].cut; else if (!api.held) cutTo = FIELDS[i].cut; dirty = true; if (o.onShow) o.onShow(i);
    }
    const api = { show, held: false, get cut() { return cutTo; }, set cut(x) { cutTo = x; dirty = true; }, get at() { return cur; }, ground(h) { ground = lin(h); dirty = true; }, material(p, a, s) { porc = lin(p); alt = lin(a); shade = s; dirty = true; }, prefetch: volume, get stats() { return { q, W, Hh, frames }; }, freeze(v) { still = v; }, destroy() { dead = true; cancelAnimationFrame(raf); ro.disconnect(); io.disconnect(); const e = gl.getExtension('WEBGL_lose_context'); if (e) e.loseContext(); cv.remove(); } };
    function fit() { const w = cv.clientWidth, h = cv.clientHeight; if (!w || !h) return; const d = min(window.devicePixelRatio || 1, 2) * q; W = max(1, Math.round(w * d)); Hh = max(1, Math.round(h * d)); if (cv.width !== W || cv.height !== Hh) { cv.width = W; cv.height = Hh; } dirty = true; }
    const m3 = () => { const f = FIELDS[max(cur, 0)], g = FIELDS[max(from, 0)], e = ease(mix), k = (a) => g.tilt[a] + (f.tilt[a] - g.tilt[a]) * e, a = k(0) + rx, b = k(1) + ry, ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b); return [cb, sa * sb, -ca * sb, 0, ca, sa, sb, -sa * cb, ca * cb]; }; // R = Rx·Ry, column-major
    const ease = (x) => x * x * (3 - 2 * x);
    function loop(now) {
      raf = requestAnimationFrame(loop); const raw = last ? now - last : 16, dt = min(0.05, raw / 1000); last = now; if (!visible || cur < 0 || !W) return;
      const F1 = FIELDS[cur], F0 = FIELDS[from];
      if (!still) { t += dt; if (!drag) { rx += vx; ry += vy; vx *= 0.93; vy *= 0.93; if (!DFT.reduceMotion && now - user > 1600) { ry += dt * 0.26; rx += (0 - rx) * dt * 0.8; } } }
      if (mix < 1) mix = min(1, mix + dt / 0.9); const d = cutTo - cut; cut += d * min(1, dt * 4.2);
      if (still && !dirty && abs(d) < 1e-3 && mix === 1) return; if (DFT.reduceMotion && !dirty && !drag && abs(d) < 1e-3 && mix === 1 && hypot(vx, vy) < 1e-4) return; dirty = false;
      const osc = F1.osc && mix === 1, A = osc ? vol[cur][0] : vol[from][0], B = osc ? vol[cur][1] : vol[cur][0], e = osc ? 0.5 - 0.5 * cos((2 * PI * t) / F1.osc) : ease(mix); if (!osc && F1.osc) t = 0;
      gl.viewport(0, 0, W, Hh); gl.useProgram(P); gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_3D, A); gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_3D, B);
      gl.uniform1i(U.A, 0); gl.uniform1i(U.B, 1); gl.uniform1i(U.ramp, 2); const em = ease(mix);
      gl.uniform1f(U.mx, e); gl.uniform1f(U.cut, cut); gl.uniform1f(U.px, 2 / Hh); gl.uniform1f(U.top, F0.top + (F1.top - F0.top) * em); gl.uniform1f(U.sgn, (F0.sign ? 1 - em : 0) + (F1.sign ? em : 0)); gl.uniform1f(U.shade, shade); gl.uniform2f(U.sg, (osc ? F1 : F0).sign ? 1 : 0, F1.sign ? 1 : 0);
      const s = o.place ? o.place(cv.clientWidth, cv.clientHeight) : { x: 0, y: 0, size: min(cv.clientWidth, cv.clientHeight) }; // where the solid sits, in CSS px
      gl.uniform1f(U.asp, cv.clientWidth / cv.clientHeight); gl.uniform1f(U.zoom, (s.size / cv.clientHeight) * (1.86 / (F0.r + (F1.r - F0.r) * em))); gl.uniform2f(U.off, (2 * s.x) / cv.clientWidth, (2 * s.y) / cv.clientHeight);
      gl.uniformMatrix3fv(U.R, false, m3()); gl.uniform3fv(U.ground, ground); gl.uniform3fv(U.porc, porc); gl.uniform3fv(U.alt, alt); gl.uniform3fv(U.cn, cn); gl.drawArrays(gl.TRIANGLES, 0, 3); frames++;
      // hold the frame rate: fewer pixels on slow machines, more when there is room
      if (frames > 12) { if (raw > 30) { slow++; fast = 0; } else if (raw < 19) { fast++; slow = max(0, slow - 0.5); } if (slow > 10 && q > 0.45) { q *= 0.8; slow = fast = 0; frames = 0; fit(); } else if (fast > 90 && q < qmax && !api.capped) { q = min(qmax, q * 1.2); if (api.raised) api.capped = true; api.raised = true; fast = 0; frames = 0; fit(); } }
    }
    const nearSolid = (e) => { const r = cv.getBoundingClientRect(), s = o.place ? o.place(r.width, r.height) : { x: 0, y: 0, size: min(r.width, r.height) }; return hypot(e.clientX - r.left - r.width / 2 - s.x, e.clientY - r.top - r.height / 2 + s.y) < s.size * 0.46; };
    const src = o.pointer || cv;
    src.addEventListener('pointerdown', (e) => { if (e.button || e.target.closest('a,button,input,li') || !nearSolid(e)) return; drag = { x: e.clientX, y: e.clientY, id: e.pointerId }; if (e.pointerType === 'mouse') { src.setPointerCapture(e.pointerId); e.preventDefault(); } src.classList.add('turning'); if (o.onUse) o.onUse(); });
    src.addEventListener('pointermove', (e) => { if (!drag) { src.classList.toggle('over', e.pointerType === 'mouse' && !e.target.closest('a,button,input') && nearSolid(e)); return; } if (e.pointerId !== drag.id) return; vy = (e.clientX - drag.x) * 0.0075; vx = e.pointerType === 'mouse' ? (e.clientY - drag.y) * 0.0075 : 0; drag.x = e.clientX; drag.y = e.clientY; ry += vy; rx = max(-1.5, min(1.5, rx + vx)); user = performance.now(); dirty = true; });
    const up = () => { drag = null; src.classList.remove('turning'); user = performance.now(); }; src.addEventListener('pointerup', up); src.addEventListener('pointercancel', up);
    cv.addEventListener('webglcontextlost', (e) => { e.preventDefault(); visible = false; });
    const ro = new ResizeObserver(fit); ro.observe(cv); const io = new IntersectionObserver((e) => { visible = e[0].isIntersecting; last = 0; }); io.observe(host);
    fit(); raf = requestAnimationFrame(loop); if (o.i != null) show(o.i, true); return api;
  };
})();
