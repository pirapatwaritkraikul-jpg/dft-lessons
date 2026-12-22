# Density Functional Theory — interactive lessons (2304517)

Twelve interactive lessons on density functional theory, from the many-body Schrödinger equation to practical
plane-wave calculations. Every figure computes the equation shown beside it, live in the browser: drag a slider
and the physics changes. Examples include a real 1D Kohn–Sham SCF solver, LDA/GGA functionals, a 3D Brillouin zone
and plane-wave band structures.

**Open the lessons (version 3):** https://pirapatwaritkraikul-jpg.github.io/dft-lessons/v3/

Version 2: https://pirapatwaritkraikul-jpg.github.io/dft-lessons/v2/ · Version 1: https://pirapatwaritkraikul-jpg.github.io/dft-lessons/

Version 3 cuts the electron cloud open: each lesson has its own solid (a density, an orbital, an exchange hole, a
Fermi surface…), computed from its formula on the graphics card. Drag to turn it, use "Cut deeper" to move the cutting
plane. In a lesson the explanation scrolls beside a figure that stays in view; 22 tasks are checked by the page itself,
and figures follow the light or dark theme.

| | |
|---|---|
| Lessons | `v3/01.html` … `v3/12.html`: explanation + live figure per section, checked tasks, 3-question self-check |
| Slide mode | `slides/index.html`: the same figures as a 16:9 lecture deck (← → keys, `O` overview, `F` full screen) |

Works in any modern browser on a computer, tablet or phone (needs an internet connection for the math and 3D
libraries). On a phone, tap the arrows at the corner of a figure to see it full screen.

## Lessons

1. Introduction to the Field
2. Revisiting Quantum Mechanics
3. Born–Oppenheimer Approximation
4. Electronic Systems
5. Systems of Non-Interacting Electrons
6. Hohenberg–Kohn Theorems
7. Orbital-Free Density Functional Theory
8. Kohn–Sham Density Functional Theory
9. Exchange–Correlation Functional
10. Spin-Polarized DFT Calculations
11. What Can DFT Not Do?
12. Practical Aspects

## How it is built

Plain HTML, CSS and JavaScript with no build step needed to view it. MathJax 4 (STIX2 font) renders the equations
and Three.js draws the 3D scenes; both load from public CDNs. Text is set in Times New Roman.

```
index.html            home page
lessons/NN.html       one page per lesson (generated)
slides/index.html     slide mode (generated)
js/engine.js          shared figure engine: canvas/3D helpers, plotting, numerics (eigen-solvers, 1D Schrödinger)
js/chNN.js            the sections and live figures of chapter NN (used by both lessons and slides)
js/lessons.js         lesson goals, key takeaways and quiz questions
js/site.js            lesson-page and home-page runtime
css/site.css          lesson site styles      css/deck.css   slide-mode styles
v3/                   version 3: sculpt.js (solids and cutting plane, WebGL2), engine.js (figures, theme), app.js (pages),
                      challenges.js, chNN.js (figures), css/site.css
v2/                   version 2: engine.js (figures, theme), relief.js (contour model), app.js (pages),
                      challenges.js (self-checking tasks), chNN.js (figures), css/site.css
tools/build-v3.mjs    regenerates v3/index.html and v3/NN.html
tools/build-v2.mjs    regenerates v2/index.html and v2/NN.html
tools/build.mjs       regenerates index.html, lessons/*.html and slides/index.html
```

Run locally with any static server, for example:

```
python -m http.server 8000
```

then open http://localhost:8000. After editing the page template in `tools/build.mjs`, run `node tools/build.mjs`.

Where a figure uses an illustrative model rather than real data, the slide says so ("model"). Literature values
are marked "≈".
