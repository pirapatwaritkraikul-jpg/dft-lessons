// Generates v2/index.html and v2/01.html … v2/12.html.  Run from anywhere:  node tools/build-v2.mjs
import { writeFileSync, copyFileSync, readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
const root = join(dirname(fileURLToPath(import.meta.url)), '..'), v2 = join(root, 'v2');
const pad = (n) => String(n).padStart(2, '0');
copyFileSync(join(root, 'js/lessons.js'), join(v2, 'js/lessons.js')); copyFileSync(join(root, 'js/mathjax-config.js'), join(v2, 'js/mathjax-config.js'));
const w = {}; new Function('window', readFileSync(join(v2, 'js/lessons.js'), 'utf8'))(w);
const STAMP = Date.now().toString(36); // cache-buster: a returning visitor never mixes old and new files
const page = ({ title, desc, scripts, start, math }) => `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">
<title>${title}</title>
<meta name="description" content="${desc}">
<link rel="icon" href="icon.svg" type="image/svg+xml">
<meta property="og:type" content="website">
<meta property="og:title" content="${title}">
<meta property="og:description" content="${desc}">
<meta property="og:image" content="https://pirapatwaritkraikul-jpg.github.io/dft-lessons/v2/preview.png">
<meta name="twitter:card" content="summary_large_image">
<script>try{document.documentElement.dataset.theme=JSON.parse(localStorage.getItem('dft2-theme'))||'light'}catch(e){document.documentElement.dataset.theme='light'}</script>
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=STIX+Two+Text:ital,wght@0,400;0,700;1,400&display=swap">
<link rel="stylesheet" href="css/site.css?${STAMP}">
<script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
${math ? `<script src="js/mathjax-config.js?${STAMP}"></script>\n<script src="https://cdn.jsdelivr.net/npm/mathjax@4.0.0/tex-svg.js" defer></script>\n` : ''}</head>
<body>
<noscript><p style="padding:2rem">These lessons need JavaScript to run their figures.</p></noscript>
${scripts.map((s) => `<script src="js/${s}?${STAMP}"></script>`).join('\n')}
<script>${start}</script>
</body>
</html>
`;
writeFileSync(join(v2, 'index.html'), page({ title: 'Density Functional Theory, in twelve contours', desc: 'Twelve interactive lessons on density functional theory. Every figure solves the equation beside it.', scripts: ['engine.js', 'relief.js', 'lessons.js', 'app.js'], start: 'DFT.home()' }));
for (let n = 1; n <= 12; n++) writeFileSync(join(v2, pad(n) + '.html'), page({ title: `${w.LESSONS[n - 1].title} · DFT lesson ${n}`, desc: w.LESSONS[n - 1].goal.replace(/"/g, ''), math: true, scripts: ['engine.js', 'relief.js', 'lessons.js', 'challenges.js', `ch${pad(n)}.js`, 'app.js'], start: `DFT.lesson(${n})` }));
console.log('built v2: 13 pages');
