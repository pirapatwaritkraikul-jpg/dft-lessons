/* Lesson metadata: goal line, key takeaways and a short self-check per chapter.
 * The interactive sections themselves come from js/chNN.js (shared with the slide deck). */
window.LESSONS = [
  {
    n: 1, title: 'Introduction to the Field', short: 'Introduction',
    goal: 'What density functional theory is, what it can predict about real materials, and where it sits in computational materials design.',
    takeaways: [
      'DFT is a practical route to ground-state solutions of the many-electron Schrödinger equation for real materials.',
      'At fixed T and P the stable phase has the lowest Gibbs free energy; DFT supplies the energies that decide it.',
      'Structure, bands, elastic constants, phonons and optical spectra all start from DFT total energies, and so does screening for new materials.',
    ],
    quiz: [
      { q: 'At room temperature and ambient pressure, which carbon allotrope has the lower Gibbs free energy?', options: ['Diamond', 'Graphite', 'Both are equal', 'Neither is stable'], answer: 1, why: 'Graphite is the stable phase at ambient conditions. Diamond is metastable and survives only because the transformation is kinetically very slow.' },
      { q: 'What makes cubic Ti₁₋ₓAlₓN harder while it is used at about 900 °C?', options: ['Surface oxidation', 'Spinodal decomposition into c-TiN and c-AlN nanodomains', 'Partial melting', 'Formation of diamond at the cutting edge'], answer: 1, why: 'The alloy sits inside the spinodal region, so composition fluctuations grow into coherent c-TiN and c-AlN domains that obstruct dislocations.' },
      { q: 'In computational materials design, what happens to candidates predicted to be thermodynamically unstable?', options: ['They are synthesised first', 'They are discarded from further investigation', 'They become the reference state', 'They are relaxed again until stable'], answer: 1, why: 'Only candidates that are stable (lowest Gibbs free energy) go on to a search for a synthesis route.' },
    ],
  },
  {
    n: 2, title: 'Revisiting Quantum Mechanics', short: 'Quantum mechanics',
    goal: 'Refresh the wave function, the Hamiltonian, stationary states and expectation values, and see why the many-body problem explodes.',
    takeaways: [
      'Ψ holds all measurable information but is not measurable itself; |Ψ|² is a probability density.',
      'If V does not depend on time, Ĥψ = Eψ is an eigenvalue problem whose solutions are stationary states.',
      'Storing a many-body Ψ on a grid needs ~10^{3N} numbers: the direct route is hopeless beyond a few electrons.',
    ],
    quiz: [
      { q: 'For a particle in an infinite well of width L, the energy levels scale as', options: ['E_n ∝ n', 'E_n ∝ n²', 'E_n ∝ 1/n²', 'E_n ∝ √n'], answer: 1, why: 'E_n = n²π²ħ²/(2mL²), so the levels grow with n² and fall with 1/L².' },
      { q: 'For a stationary state Ψ(x,t) = ψ(x)e^{−iEt/ħ}, the probability density |Ψ|²', options: ['oscillates in time', 'is constant in time', 'decays exponentially', 'spreads out like a free packet'], answer: 1, why: 'The phase factor has modulus 1, so |Ψ|² = |ψ|² does not change. Motion appears only in superpositions of different energies.' },
      { q: 'Storing Ψ(r₁…r_N) with 10 grid points per coordinate needs how many numbers?', options: ['10N', '3N', '10^{3N}', 'N³'], answer: 2, why: 'There are 3N coordinates and 10 values for each: 10^{3N}. For N = 10 that is already 10³⁰.' },
    ],
  },
  {
    n: 3, title: 'Born–Oppenheimer Approximation', short: 'Born–Oppenheimer',
    goal: 'Freeze the nuclei, keep the electrons: how the full Hamiltonian is reduced, what a valid wavefunction must satisfy, and why crystals need only a unit cell.',
    takeaways: [
      'Nuclei are ≥1836× heavier than electrons, so electrons adjust instantly to nuclear positions.',
      'With nuclei fixed, their kinetic energy separates out and the nucleus–nucleus repulsion is a constant.',
      'Electron wavefunctions are antisymmetric; in a periodic crystal Bloch’s theorem reduces the problem to one cell.',
    ],
    quiz: [
      { q: 'Within the Born–Oppenheimer approximation the nucleus–nucleus repulsion becomes', options: ['zero', 'a constant for given nuclear positions', 'an operator acting on the electrons', 'part of the electronic kinetic energy'], answer: 1, why: 'With the nuclei clamped at {R}, V_nn = Σ Z_I Z_J /|R_I − R_J| is just a number added to the electronic energy.' },
      { q: 'Exchanging the coordinates (space and spin) of two electrons multiplies Ψ by', options: ['+1', '−1', 'i', '0'], answer: 1, why: 'Electrons are fermions, so the wavefunction is antisymmetric under exchange.' },
      { q: 'How many atoms are in the conventional cubic cell of fcc gold?', options: ['1', '2', '4', '8'], answer: 2, why: '8 corners × 1/8 + 6 faces × 1/2 = 4 atoms. The primitive cell holds 1.' },
    ],
  },
  {
    n: 4, title: 'Electronic Systems', short: 'Electronic systems',
    goal: 'Write the electronic Hamiltonian and energy, introduce the electron density, and use the variational principle.',
    takeaways: [
      'The electronic Ψ depends on 4N variables (three space coordinates and one spin per electron); n(r) depends on only 3.',
      'The external-potential energy is exactly ∫ v_ext(r) n(r) dr.',
      'Any trial wavefunction gives E ≥ E₀ (variational principle), but minimising over 4N-variable functions is very expensive.',
    ],
    quiz: [
      { q: 'A Gaussian trial function for hydrogen gives at best −0.424 Ha, above the exact −0.5 Ha. This illustrates', options: ['that Gaussians are exact', 'the variational principle: E[Ψ_trial] ≥ E₀', 'that energies can fall below E₀', 'that hydrogen is unbound'], answer: 1, why: 'No trial function can go below the true ground-state energy; a better trial family gets closer.' },
      { q: 'Which energy term can be written exactly using only the density?', options: ['Kinetic energy', 'Electron–electron repulsion', 'External-potential energy', 'Exchange energy'], answer: 2, why: 'E_ext = ∫ v_ext n dr is exact because v_ext is a one-body local potential.' },
      { q: 'How many variables does the wavefunction of N electrons depend on, counting spin?', options: ['3N', '4N', 'N', '3'], answer: 1, why: 'Each electron has x = (r, σ): three spatial coordinates plus spin.' },
    ],
  },
  {
    n: 5, title: 'Systems of Non-Interacting Electrons', short: 'Non-interacting electrons',
    goal: 'Replace interactions by an average field, build antisymmetric wavefunctions, and see what Hartree–Fock captures and misses.',
    takeaways: [
      'The Hartree potential v_H(r) = ∫ n(r′)/|r − r′| dr′ replaces pairwise repulsion by an average field.',
      'A Hartree product is not antisymmetric; a Slater determinant is, and it enforces the Pauli principle and gives exchange.',
      'Hartree–Fock includes exchange exactly but neglects Coulomb correlation.',
    ],
    quiz: [
      { q: 'A Slater determinant in which two spin orbitals are identical', options: ['doubles in size', 'vanishes', 'is normalised to 1/2', 'becomes symmetric'], answer: 1, why: 'Two equal columns make a determinant zero: the Pauli exclusion principle.' },
      { q: 'Beyond the Hartree mean field, Hartree–Fock adds exactly', options: ['Coulomb correlation between opposite spins', 'exchange between electrons of the same spin', 'van der Waals dispersion', 'nothing'], answer: 1, why: 'Antisymmetry yields the exchange term (Fermi hole). Coulomb correlation is still missing.' },
      { q: 'For a closed-shell system the density is', options: ['Σ φ_i(r)', '2 Σ_{i=1}^{N/2} |φ_i(r)|²', '|Σ φ_i(r)|²', 'Π |φ_i(r)|²'], answer: 1, why: 'Each spatial orbital holds two electrons (↑ and ↓), and the density is the sum of occupied |φ_i|².' },
    ],
  },
  {
    n: 6, title: 'Hohenberg–Kohn Theorems', short: 'Hohenberg–Kohn',
    goal: 'Why the ground-state density alone determines everything, and how the energy becomes a functional to be minimised.',
    takeaways: [
      'HK I: the ground-state density fixes v_ext up to a constant, so every ground-state property is a functional of n.',
      'HK II: E_v[n] = F[n] + ∫ v n dr is minimised by the true ground-state density n₀, with minimum E₀.',
      'F[n] = T[n] + V_ee[n] is universal (the same for every system), but its explicit form is unknown.',
    ],
    quiz: [
      { q: 'The first Hohenberg–Kohn theorem states that', options: ['v_ext is determined (up to a constant) by the ground-state density', 'excited states follow directly from n', 'Kohn–Sham orbitals are physical', 'F[n] is known exactly'], answer: 0, why: 'Different potentials (beyond a constant) cannot give the same ground-state density.' },
      { q: 'Adding a constant to v_ext changes the ground-state density', options: ['strongly', 'not at all', 'by a factor of two', 'only for large N'], answer: 1, why: 'A constant shifts every energy equally and leaves the Hamiltonian’s eigenfunctions, and hence n, unchanged.' },
      { q: 'In E_v[n] = F[n] + ∫ v n dr, which part is universal?', options: ['F[n]', '∫ v n dr', 'Both', 'Neither'], answer: 0, why: 'F[n] contains only kinetic and electron–electron terms, which are the same for all electronic systems.' },
    ],
  },
  {
    n: 7, title: 'Orbital-Free Density Functional Theory', short: 'Orbital-free DFT',
    goal: 'Thomas–Fermi and Thomas–Fermi–Dirac models, functionals and functional derivatives, and why orbital-free DFT is not accurate enough.',
    takeaways: [
      'Thomas–Fermi approximates the kinetic energy by the uniform gas: T ≈ C_F ∫ n^{5/3} dr; TFD adds −C_x ∫ n^{4/3} dr.',
      'A functional maps a function to a number; its derivative δF/δn(r) is the response to a local change of n.',
      'Minimising with fixed N gives the Euler equation μ = δE/δn. TF lacks shell structure and molecular binding.',
    ],
    quiz: [
      { q: 'δ/δn of F[n] = ∫ n(x)^{5/3} dx equals', options: ['(5/3) n^{2/3}', 'n^{5/3}', '(3/5) n^{2/3}', '(5/3) n^{8/3}'], answer: 0, why: 'For a local functional ∫ f(n) dx, the functional derivative is f′(n).' },
      { q: 'The Thomas–Fermi–Dirac model adds which term to Thomas–Fermi?', options: ['Correlation', 'Exchange of the uniform electron gas, −C_x ∫ n^{4/3}', 'A gradient correction', 'Spin polarisation'], answer: 1, why: 'Dirac (1930) added the local exchange energy of the homogeneous electron gas.' },
      { q: 'The main weakness of Thomas–Fermi-type orbital-free DFT is', options: ['the crude kinetic-energy functional (no shells, no binding)', 'its very high cost', 'that it needs orbitals', 'that it violates the HK theorems'], answer: 0, why: 'The local kinetic functional misses shell structure; Teller showed TF molecules do not bind.' },
    ],
  },
  {
    n: 8, title: 'Kohn–Sham Density Functional Theory', short: 'Kohn–Sham',
    goal: 'The fictitious non-interacting system, the Kohn–Sham equations, the self-consistent loop and what the orbitals do (and do not) mean.',
    takeaways: [
      'Kohn–Sham replaces interacting electrons by non-interacting ones that have the same density, so T_s is computed exactly from orbitals.',
      'Each orbital obeys [−½∇² + v_ext + v_H + v_xc] φ_i = ε_i φ_i, and v_eff depends on n, which depends on the orbitals.',
      'The equations are solved self-consistently with density mixing. KS orbitals and eigenvalues have no strict physical meaning.',
    ],
    quiz: [
      { q: 'What do the real system and the Kohn–Sham system share exactly?', options: ['The many-body wavefunction', 'The ground-state density', 'The kinetic energy', 'The electron–electron interaction'], answer: 1, why: 'The KS system is constructed to reproduce n(r); T_s differs from the true T, and the difference goes into E_xc.' },
      { q: 'Why must the Kohn–Sham equations be solved iteratively?', options: ['v_eff depends on n, which depends on the orbitals being solved for', 'The matrices are too large', 'Because of spin', 'To obtain excited states'], answer: 0, why: 'The Hamiltonian depends on its own solution, so one iterates until n_in = n_out.' },
      { q: 'In the live SCF solver, a very large mixing parameter α tends to', options: ['always converge faster', 'make the density oscillate (charge sloshing) and fail to converge', 'change the converged energy', 'change the number of electrons'], answer: 1, why: 'Too much of n_out overshoots; charge sloshes between atoms. The converged energy is the same whenever it converges.' },
    ],
  },
  {
    n: 9, title: 'Exchange–Correlation Functional', short: 'Exchange–correlation',
    goal: 'The XC hole and energy density, LDA, GGA, Jacob’s ladder, meta-GGA and hybrid functionals.',
    takeaways: [
      'E_xc holds every many-body effect beyond T_s and Hartree; its XC hole integrates to exactly −1 electron.',
      'LDA uses the homogeneous electron gas at the local density; GGA adds the reduced gradient s.',
      'Higher rungs (meta-GGA, hybrids, RPA) add ingredients and cost. PBE0 mixes 25 % exact exchange; HSE screens it at long range.',
    ],
    quiz: [
      { q: 'The LDA exchange energy per electron scales with density as', options: ['n^{1/3}', 'n^{4/3}', 'n^{5/3}', 'n'], answer: 0, why: 'ε_x = −(3/4)(3/π)^{1/3} n^{1/3} = −0.458/r_s Ha; the energy density n ε_x goes as n^{4/3}.' },
      { q: 'What fraction of exact (Hartree–Fock) exchange does PBE0 contain?', options: ['0 %', '20 %', '25 %', '50 %'], answer: 2, why: 'E_xc^{PBE0} = ¼ E_x^{HF} + ¾ E_x^{PBE} + E_c^{PBE}. (B3LYP uses a₀ = 0.20.)' },
      { q: 'Which extra ingredient does a GGA use compared with LDA?', options: ['The density gradient', 'Occupied KS orbitals', 'Unoccupied orbitals', 'The spin only'], answer: 0, why: 'GGAs depend on n and ∇n through s = |∇n| / (2(3π²)^{1/3} n^{4/3}).' },
    ],
  },
  {
    n: 10, title: 'Spin-Polarized DFT Calculations', short: 'Spin polarization',
    goal: 'Restricted versus unrestricted calculations, magnetic moments, and the coupled Kohn–Sham equations for ↑ and ↓ spin.',
    takeaways: [
      'Restricted closed-shell calculations put ↑ and ↓ in the same spatial orbital; they cannot describe unpaired electrons.',
      'Unrestricted calculations let φ↑ ≠ φ↓; m = n↑ − n↓ gives the magnetic moment.',
      'T_s and E_xc split by spin, E_H and E_ext use the total n; the two KS Hamiltonians are coupled and solved together.',
    ],
    quiz: [
      { q: 'A restricted closed-shell calculation cannot describe', options: ['closed-shell molecules', 'systems with unpaired electrons, such as magnets', 'insulators', 'any metal'], answer: 1, why: 'Forcing φ↑ = φ↓ with double occupation leaves no room for a net spin.' },
      { q: 'In spin-polarized KS-DFT, which energy terms depend only on the total density?', options: ['T_s and E_xc', 'E_H and E_ext', 'All of them', 'None of them'], answer: 1, why: 'Hartree and external energies see only the charge n = n↑ + n↓.' },
      { q: 'For a fully polarized gas (ζ = 1), the spin-interpolation function f(ζ) equals', options: ['0', '0.5', '1', '2'], answer: 2, why: 'f(ζ) = [(1+ζ)^{4/3} + (1−ζ)^{4/3} − 2]/(2^{4/3} − 2) is 0 at ζ = 0 and 1 at ζ = 1.' },
    ],
  },
  {
    n: 11, title: 'What Can DFT Not Do?', short: 'Limitations',
    goal: 'Where practical DFT fails or needs care: KS orbitals, intrinsic uncertainty, excited states, band gaps, van der Waals forces and cost.',
    takeaways: [
      'The exact functional is unknown, so every DFT result carries an intrinsic uncertainty, checked only against experiment.',
      'LDA/GGA lack the derivative discontinuity of E(N) and underestimate band gaps, often by more than 1 eV.',
      'Dispersion (vdW) is long-range correlation, which semilocal functionals miss; add DFT-D, TS or MBD. Cost grows ~N³.',
    ],
    quiz: [
      { q: 'Why do LDA and GGA underestimate band gaps?', options: ['Their E(N) is smooth and convex, with no derivative discontinuity', 'Too many k-points', 'The pseudopotential', 'Spin polarization'], answer: 0, why: 'The exact E(N) is piecewise linear with a kink Δ_xc at integer N; semilocal functionals miss it, so E_g ≈ ε_{N+1} − ε_N is too small.' },
      { q: 'A common practical fix for van der Waals binding in DFT is', options: ['raising E_cut', 'adding a damped pairwise −C₆/R⁶ dispersion term (DFT-D)', 'switching to LDA', 'using more k-points'], answer: 1, why: 'E_DFT-D = E_KS + E_disp with E_disp = −Σ f_damp C₆/R⁶.' },
      { q: 'The cost of standard Kohn–Sham DFT scales roughly as', options: ['N', 'N²', 'N³', 'e^N'], answer: 2, why: 'Diagonalisation and orthogonalisation give ~N³; hybrids are ~N⁴ and CCSD(T) ~N⁷.' },
    ],
  },
  {
    n: 12, title: 'Practical Aspects', short: 'Practice',
    goal: 'What controls numerical accuracy in real calculations: basis sets, pseudopotentials, cutoff energy, k-point sampling, smearing and forces.',
    takeaways: [
      'Distinguish physical accuracy (vs experiment) from numerical accuracy (convergence of the KS problem).',
      'Plane waves are truncated at E_cut; pseudopotentials or PAW smooth the core region so far fewer plane waves are needed.',
      'Converge M×M×M k-points (symmetry reduces them); metals need dense grids, smearing or tetrahedra. Hellmann–Feynman forces drive relaxation.',
    ],
    quiz: [
      { q: 'Why are pseudopotentials used with plane-wave basis sets?', options: ['Core oscillations would need a huge E_cut; smoothing them cuts the number of plane waves', 'They add the core electrons back', 'They are required for k-points', 'They make metals insulating'], answer: 0, why: 'Only valence electrons bond; replacing the core by a smooth potential lowers the cutoff dramatically.' },
      { q: 'Raising the plane-wave cutoff E_cut', options: ['includes more plane waves: the total energy converges, at higher cost', 'makes results less accurate', 'changes the k-point grid', 'has no effect'], answer: 0, why: 'More plane waves make the basis more complete; you increase E_cut until the energy stops changing.' },
      { q: 'Why do metals need denser k-point grids or smearing?', options: ['Occupations jump from 1 to 0 at the Fermi surface', 'Metals have no symmetry', 'Their cells are larger', 'Because of spin'], answer: 0, why: 'A discontinuous integrand converges slowly; smearing or the tetrahedron method makes it tractable.' },
    ],
  },
];
