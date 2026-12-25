# Open problems

Every open problem and lead of the programme, grouped. Each is a row of `STATUS_LEDGER.md`, which carries its
routes, its checks and every place it is stated; this list is written from the ledger, and
`python3 build/check_open_problems.py` confirms that every open or lead row appears here. A problem that standard
physics shares is not a gap in KS. The work the archive itself still owes is at the end.

## Shared with standard physics

- **What sets the value of $\ell$**, de Sitter's radius (row 24). It is measured, as $H_0$ is. There is no vacuum-energy
  problem in KS: the tension is stiffness and does not gravitate (row 59, Proposition 34k.7); the hosted fields' vacuum
  energies enter the tension and need no condition (derivation §97); and the observed term is the multipole sum on the
  leaf of radius $\ell$, $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$ with coefficient one (derivation §50, §70.1). The term itself is required and
  positive, and what the leaf holds caps $\ell$ (row 209). Nothing in the geometry picks it: the only length is the wall's, so what
  is left to set is a count, 142 e-folds of advance (Remark 5.9).
- **The Yang–Mills gap on a large leaf** (row 60). On every walled leaf the interacting measure is built: finite,
  reflection positive, a unique vacuum and a gap (§74). Whether the gap stays at $\Lambda_{\rm QCD}$ as the leaf
  grows, at the wall's measured coupling (row 50), is the open part.

## Predictions under test

These are definite; the data decide them (derivation §72.2).

- $w = -1$ against DESI and DES (rows 4–5). Closed curvature absorbs none of the evolving-$w$ preference
  (§85); the refit with the full CMB likelihood is row 76.
- A cosmological constant that is zero or negative, so an expansion that will end, kills KS (row 209). Fits of a light field
  over a negative constant are testing it now.
- The three DESI–CMB hints go together: open space, $w < -1$ in the past and neutrinos below 0.059 eV are one 2.2% offset in
  the CMB's matter density (row 206).
- An era of black holes before nucleosynthesis leaves $\Delta N_{\rm eff} = 0.053$ to $0.113$, with nothing to choose (rows 122, 203).
- No elementary axion, KSVZ's and DFSZ's included, and no CP-odd Higgs particle that couples to quarks (row 8).
- $\beta = 0$ against ACT DR6's birefringence at 2.9σ (row 10).
- A confirmed open universe kills KS (row 6).
- No spontaneous collapse radiation in the underground experiments, at any sensitivity (row 26): collapse is the
  conditional wavefunction's, with no noise term.
- No gravitational-wave echoes after ringdown (row 157).
- BMV gravitational entanglement positive (row 160), and never full before each mass has been held in two places for longer
  than $\hbar/E_G$. A single isolated mass held that long tests the same thing sooner: it keeps its superposition.
- CPT exact, with the wall (row 158).
- No species-dependent speed of light; the first Lorentz violation at $O((E/\Lambda)^4)$ (row 163).
- The primordial state is Bunch–Davies, with no $\alpha$-vacuum and no non-Bunch–Davies bispectrum (row 183).

## Open

### Major

1. **The zeros' heights as free-fermion nodes** (row 54). Weil's positivity on the stack is settled: Weil's form is the
   Alexandrov–Fenchel deficit of the stack's form of pairs and ignitions, with Pólya's kernel as the round leaf, and RH
   (Alpöge, November 2026, formalized in Lean) makes the deficit non-negative (derivation §69.4–§69.5). The heights as a
   spectrum are the reconstruction of §54.8. This item asks for the heights as the nodes of the leaf's free fermions, which
   gives Montgomery–Dyson's $\beta = 2$ through the Vandermonde: the matrix's cells 5.8, 7.8 and 23.8.
2. **What sets $\ell$** (row 24).
3. **Generations** (row 20; the triality route closed, RETRACTIONS F33).

### Cosmology and the early leaf

- the inflaton's potential from the geometry (row 46);
- the minimally coupled scalar's full action per unit advance on the de Sitter stack (row 48);
- neutrino masses with the closed-curvature window: on the background distances it tightens $\sum m_\nu$ and favours the
  normal ordering; with CMB lensing and the full likelihood (row 74);
- the refit with the full CMB likelihood (row 76); DESI's own compression and Union3 are done (§85.3).

### Matter and fields

- the size of the baryon asymmetry, its sign derived (row 49);
- the Hurwitz lattice's fermions after the gauge average, the wall for interacting fields (row 163). The overlap Dirac
  fermion on its 24-unit Wilson kernel, with the advance along a Hurwitz unit, is reflection positive for
  $0 < M_0 < 0.58852587$, free across the leaf zone and in every reflection-symmetric SU(2) background tried
  (`test_700`). Its kernel decays exponentially but is not of finite range, as no Ginsparg–Wilson operator on the
  hypercubic lattice can be (Horváth 1998), so Osterwalder–Seiler's split into halves does not carry the positivity
  through the gauge average; this item asks for that step. Two routes: the two seas (the massless determinant is
  $\lvert\langle\Omega_-|\Omega_+\rangle\rvert^2$, the overlap of two filled Dirac seas, Narayanan and Neuberger; build
  the seas leaf by leaf along the advance, so that the reflected form is a norm), and chirality from a wall.

### Gravity and black holes

- the Penrose inequality on a closed leaf for a horizon whose edge is neither convex nor mean-convex and star-shaped (row 57;
  derived for every other, with any number of holes, row 154);
- the hoop in collapse: without spherical symmetry, that the density cap is reached only behind a horizon (row 25). For a leaf
  at rest the hoop conjecture is a theorem, for any matter (Proposition 76.6);
- how a flow approaches the kernel's density cap (row 66);
- the ceiling at a near-extremal Kerr horizon (row 80): at $O(a^2)$ the corrugation on the bridge carries
  $a^2M(8M - 3r)P_2/r^4$ of the radial metric, $a^2/8M^2$ at the throat (Proposition 32.7); whether it stays under
  Condition 18.1 beyond that order in the bridge's polar cap above $(\sqrt3/2)M$, up to $a = M$ (on the infalling leaf
  it stays below $a/r_+ < 1$ at every spin, Proposition 32.8, and a curved base would keep it at $0.885$ at $a = M$
  itself if its $(r, \theta)$ flatness equation is solved, Remark 32.10);
- a binary black hole as one leaf, a closed $S^3$ with two throats (row 71).

### Mathematics of the realizable set

- the $C^{1,1/2}$ estimate for the chiral realizability equations, ½ being the only possible threshold (row 58);
- conformal factors with $(df\otimes df)^{TT} = 0$ outside the $O(2)$-invariant sector on $S^3$: the Codazzi system of row 147
  (rows 22, 36); locally the rank-one families are not all the solutions (row 151); globally none is triaxial
  everywhere, and none comes from a cubic, a first-order bifurcation or an $O(2)\times O(2)$ metric (row 192), so what
  remains is a solution with a proper triaxial region;
- whether every indefinite realizable leaf connects to the convex branch (row 67; the revolution class connected, MB Proposition 7.4);
- §26a carried across the degenerate locus with Theorem 39.2 (row 68);
- $J \le 2\pi^2$ on all of $\mathcal U(S^3)$ (row 187), derived on the left-invariant metrics (row 149), the
  $O(2)\times O(2)$-invariant metrics (row 193) and near every convex realizable metric (row 186);
- quantitative almost-rigidity (row 78);
- the four Sbrana–Cartan classes through the operator (row 79).

### The matrix's rows 31–37

- the full shape derivative of a moving, non-round wall (row 62);
- a wall-adapted displaced stack (row 63);
- whether the advance's angular transfer carries material density (row 64);
- whole-leaf branch weights for absolute curvature (row 65).

## Leads

- the two scalar towers balancing the TT tower (row 40);
- the Standard Model fibre algebra's identification (row 42);
- the reflection amplitude that meets $\zeta$, the theta group's cusp scattering (row 52);
- the step's half as Euler–Maclaurin's (row 55);
- the primordial lift inside the ceiling down to the lumps' funnels (row 56);
- an inhomogeneous slip's helicity as a quantized Chern–Simons level (row 72; the homogeneous slip has no leaf);
- the inflaton as the field that thaws today (row 81).

## Work the archive owes

- **The ledger in full.** The derivation's main results have rows (82–142); its remaining propositions get theirs, each
  in the Part that proves it.
- **Severity grading.** Apply §37a's grades to every claim of the derivation.
- **Cross-checks.** `working docs/current/KS_cross_checks.md` lists what needs checking harder: possible issues,
  claims that may go further or less far than written, and results nobody has checked independently.
