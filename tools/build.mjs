// Generates index.html, lessons/01.html … lessons/12.html and slides/index.html from one template.
// Run from the repository root:  node tools/build.mjs
import { writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = join(dirname(fileURLToPath(import.meta.url)), '..');
const pad = (n) => String(n).padStart(2, '0');
const TITLES = ['Introduction to the Field', 'Revisiting Quantum Mechanics', 'Born–Oppenheimer Approximation', 'Electronic Systems',
  'Systems of Non-Interacting Electrons', 'Hohenberg–Kohn Theorems', 'Orbital-Free Density Functional Theory', 'Kohn–Sham Density Functional Theory',
  'Exchange–Correlation Functional', 'Spin-Polarized DFT Calculations', 'What Can DFT Not Do?', 'Practical Aspects'];

const CDN = {
  fonts: '<link rel="preconnect" href="https://fonts.googleapis.com">\n<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>\n<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=STIX+Two+Text:ital,wght@0,400;0,700;1,400&display=swap">',
  mathjax: '<script src="https://cdn.jsdelivr.net/npm/mathjax@4.0.0/tex-svg.js" defer></script>',
  three: '<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>',
};
const themeBoot = `<script>try{document.documentElement.dataset.theme=JSON.parse(localStorage.getItem('dft-theme'))||'light'}catch(e){document.documentElement.dataset.theme='light'}</script>`;

function page({ base, title, desc, scripts, start }) {
  return `<!doctype html>
<html lang="en" data-base="${base}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">
<title>${title}</title>
<meta name="description" content="${desc}">
<meta name="theme-color" content="#0b1122">
${themeBoot}
${CDN.fonts}
<link rel="stylesheet" href="${base}css/site.css">
<script src="${base}js/mathjax-config.js"></script>
${CDN.mathjax}
${CDN.three}
</head>
<body>
<noscript><p style="padding:2rem">These lessons need JavaScript to run their interactive figures.</p></noscript>
<script src="${base}js/engine.js"></script>
${scripts.map((s) => `<script src="${base}js/${s}"></script>`).join('\n')}
<script src="${base}js/lessons.js"></script>
<script src="${base}js/site.js"></script>
<script>${start}</script>
</body>
</html>
`;
}

const out = (rel, text) => { const p = join(root, rel); mkdirSync(dirname(p), { recursive: true }); writeFileSync(p, text); console.log('wrote', rel); };

out('index.html', page({
  base: '', title: 'Density Functional Theory · Interactive lessons',
  desc: 'Twelve interactive lessons on density functional theory (course 2304517): every figure runs its equation live.',
  scripts: ['ch00.js'], start: 'DFT.startHome();',
}));

for (let n = 1; n <= 12; n++) {
  out(`lessons/${pad(n)}.html`, page({
    base: '../', title: `${n}. ${TITLES[n - 1]} · DFT interactive lessons`,
    desc: `Lesson ${n} of 12 in the interactive density functional theory course: ${TITLES[n - 1]}.`,
    scripts: [`ch${pad(n)}.js`], start: `DFT.startLesson(${n});`,
  }));
}

// Slide mode: the original lecture deck (all chapters on one 16:9 stage)
out('slides/index.html', `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">
<title>Density Functional Theory · Slide mode</title>
<meta name="description" content="Animated lecture deck for density functional theory (2304517).">
${CDN.fonts}
<link rel="stylesheet" href="../css/deck.css">
<script src="../js/mathjax-config.js"></script>
${CDN.mathjax}
${CDN.three}
</head>
<body>
<div id="viewport"><div id="stage" role="region" aria-label="Lecture slides"></div></div>
<nav id="bar" aria-label="Slide navigation">
  <button type="button" id="b-prev" aria-label="Previous">←</button>
  <button type="button" id="b-next" aria-label="Next">→</button>
  <span class="where"></span>
  <div id="progress"></div>
  <span class="count"></span>
  <button type="button" id="b-ov" title="All slides (O)">Slides</button>
  <button type="button" id="b-fs" title="Full screen (F)">Full screen</button>
  <a href="../index.html" style="color:var(--fg-2);border:1px solid var(--line-2);border-radius:7px;padding:5px 10px;text-decoration:none">Lessons</a>
</nav>
<div id="overview" hidden></div>
<script src="../js/engine.js"></script>
${Array.from({ length: 13 }, (_, i) => `<script src="../js/ch${pad(i)}.js"></script>`).join('\n')}
<script>window.addEventListener('load', function () { DFT.start(); });</script>
</body>
</html>
`);
