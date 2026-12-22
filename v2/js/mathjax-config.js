/* MathJax 4 with the STIX2 font (lecturer's choice: STIX for mathematics) */
window.MathJax = {
  loader: { paths: { 'mathjax-stix2': 'https://cdn.jsdelivr.net/npm/@mathjax/mathjax-stix2-font@4.0.0' } },
  output: { font: 'mathjax-stix2' },
  tex: {
    inlineMath: [['\\(', '\\)']],
    displayMath: [['\\[', '\\]']],
    macros: {
      vr: '\\mathbf{r}', vk: '\\mathbf{k}', vG: '\\mathbf{G}', vR: '\\mathbf{R}', vx: '\\mathbf{x}',
      Hop: '\\hat{H}', xc: '_{\\mathrm{xc}}', dd: '\\mathrm{d}',
      bra: ['\\langle #1 \\vert', 1], ket: ['\\vert #1 \\rangle', 1], braket: ['\\langle #1 \\rangle', 1],
    },
  },
  svg: { fontCache: 'global' },
  options: { enableMenu: false },
  startup: {
    typeset: false,
    ready() { MathJax.startup.defaultReady(); if (window.DFT && DFT.mathReady) DFT.mathReady(); },
  },
};
