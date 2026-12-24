# Kinematic Selection — The Complete Mathematical Derivation

### Single volume. Every result derived from the postulate, by topic.

---

**How to read this.** There is one argument here, set out by topic. The Parts are ordered so that, as far as the topics allow, a result comes after what it uses; a mention of a later section points to where a result is extended or applied. Standard theorems are stated with their hypotheses, and the hypotheses are then verified to hold in the case at hand rather than assumed. A reader should be able to begin at §1 and reach the end without taking anything on trust. Where a proof is long and its home is one of the mathematics papers, MA, MB or M1–M10, the result is stated here with its hypotheses and the theorem cited; those papers are part of the record, with their scripts. The physics papers are cited by key: R1–R3, G1, S1, S2, S4, S5, Q1 and W1–W8, each deposited at Zenodo with its DOI in `README_sep26.md`. Papers I–VIII and mathematics papers 1–5 are the earlier deposits that MA, MB and these papers replace; where a section names one, it names the result's first statement.

**Section numbers.** Each section keeps the number every paper, test and document cites, so the numbers follow the order in which the results were first written down, not the order of the Parts. Each Part opens with the rows of `STATUS_LEDGER.md` it carries, with every route the ledger records; the ledger decides their status.

**Labels.** **[E4]**: a statement in $E^4$. **[OS]**: read through the reconstruction, on the Minkowski side. **[M]**: mathematics, true whatever the physics. An arrow, as in [E4 → OS], marks a result carried across the reconstruction.

**What this document is not.** It is not a summary, not a survey, and not a companion to be dipped into. The physics papers state results; this states proofs, and MA, MB and M1–M10 carry the longest of them in full.


---

## Contents

**Part 1 — The postulate, the advance and the reconstruction**
§1 The postulate · §2 The four-speed budget · §3 The arrow · §4 Reflection positivity and the reconstruction of Lorentz invariance · §4a What the postulate supplies to the reconstruction · §4b Fermions: the advance orientation and chirality · §94 The flat ambient is forced: the advance is a change of scale only in $E^4$

**Part 2 — The cosmological constant and the equation of state**
§5 The cosmological constant and the equation of state

**Part 3 — Selection: the two conditions**
§6 The two conditions · §7 Condition (A): the Frobenius criterion · §8 The threading theorem · §9 Constructing irrotational congruences: the Hamilton–Jacobi route · §10 Condition (A) summary

**Part 4 — Realizability in $E^4$**
§11 Gauss and Codazzi in codimension one · §12 The radial graph and its exact identity · §13 The first-order boundary · §14 Exclusion: negative spatial curvature · §15 Exclusion: homogeneous anisotropy · §52 Theorem 15.1(a′): the exceptional set is real · §16 Exclusion: non-trivial topology · §17 Corrugations: what codimension one can carry · §18 The two conditions on admitted corrugations · §19 Tensor content requires $\ell \geq 2$ · §20 Condition (B) summary · §34 The boundary is not an artefact of three dimensions

**Part 5 — The shell family and the canal tie**
§21 Quasi-spherical Szekeres and the Möbius chart · §22 The canal tie · §23 Derivation I · §24 Derivation II · §90 Hypersurfaces swept by round 2-spheres: the radial coefficient is $H^2$ plus a free out-of-plane term, so the $\ell = 1$ amplitude is free · §103 Intrinsically round shells: not extrinsically round in general, umbilic in the drifting Möbius chart

**Part 6 — Placement**
§25 The placement freedom · §25a Placement is ADM gauge

**Part 7 — The realizable set**
§26a The degenerate branch is empty for compact leaves · §26b Three routes to the round leaf, and the classical trichotomy · §26c Connectivity of the realizable set · §27a Sol³, and the two tiers of the exclusion method

**Part 8 — Rotation**
§26 Rotating dust: van Stockum · §27 Rotating dust: Gödel · §32 The exact Kerr leaf · §33 A slowly rotating star

**Part 9 — Horizons, collapse and the Big Bang**
§28 The leaf boundary at a horizon · §29 Collapse · §30 Thermal periodicity from the leaf's shape · §31 The Big Bang

**Part 10 — The integral ladder and its thermodynamics**
§34a The ladder · §34b The ladder is a derivative chain along the advance · §34c The equation-of-state correspondence · §34f The chain rule is the first law · §34g Thermodynamic consistency selects the round leaf · §34h The second law is monotone Hadwiger · §34i Two ladders: bulk and boundary · §34d The renormalization audit · §34ca The corrugation sector IS the tensor sector · §104 The Steiner ladder at every amplitude: the deficits, the advance's two charges, and Noether's two theorems

**Part 11 — The Euclidean measure and induced gravity**
§34j The Euclidean measure: the ceiling is derived, and it forces the tension · §34k Gravity is induced, and the metric is not sourced · §34l The area law is a consequence, not an input · §34m Parameter counting · §34n In $n = 3$ the Einstein–Hilbert rung is Fisher information · §34e Embedding gravity and KS: two different ideas

**Part 12 — Terminology and grading**
§35 Distinct quantities that are routinely confused · §36 Two distinct normalities · §35a Unitarity is geometrically unobstructed · §36a The two halves of the framework are coupled through the geometry · §37a Grading checks by severity

**Part 13 — What would falsify it**
§37 What would falsify the framework

**Part 14 — The realizability operator**
§38 Realizability is chiral flatness · §39 The realizability operator: further results · §88 The realizability operator's symbol at every nondegenerate point: where $F$ is elliptic, five conditions, and Cartan's test · §89 The round sphere with the full nonlinear operator: the straight conformal path leaves the realizable set at second order · §91 The polynomial form of realizability at the degenerate locus: silent on realizable metrics, a genuine condition where rank $\mathbb M = 2$ · §92 The symbol's kernel is the immersions', five conditions at every $K$, Cartan's test in exact arithmetic, and a polynomial form of Rivertz's bidegree · §93 The paper's verification bundle: realizability as one parallel spinor, the drift's double root on every base, and the symbol near the degenerate locus · §100 $(df\otimes df)^{TT} = 0$ as a Codazzi condition · §101 Rivertz's six equalities span $W$ · §102 $J$ on every closed orientable 3-manifold and on left-invariant metrics, and $(df\otimes df)^{TT} = 0$ locally · §111 The ten maths papers: the realizable set near every convex leaf, floors on $J$, the global Codazzi equation, folds, the round odd spheres and the space forms

**Part 15 — Gauge fields and matter**
§40 Gauge fields on the leaf · §40a Maxwell and gravitoelectromagnetism on the advancing leaf · §49 The gauge bosons leave $G$ alone · §50 A minimally coupled scalar on the de Sitter stack · §48 The $\Gamma/K$ split and the electroweak coset; five gates for generations · §53 Vorticity, parity, one spin structure, baryogenesis, holography and running · §74 Yang–Mills on the walled leaf: finite, reflection positive and gapped on every leaf · §95 The charge sum from neutrality · §97 The Higgs quartic at the wall and the wall's vacuum energy · §98 Triality relates one generation, its mirror and the Higgs-like vector · §109 Neutrino oscillations from the four-speed budget, and QED on the walled leaf; the wall for interacting fields is the Hurwitz lattice

**Part 16 — Black holes**
§41 ER=EPR and the Page curve · §75 Simple connectivity is causal: one sentence in two signatures · §76 Cosmic censorship in KS: no singularity, and the walled cap is reached only behind a horizon · §105 Black holes: Penrose on the closed leaf, the Noether charges, the freeze-out at one nat, and no echoes

**Part 17 — The plane of the advance**
§46 The plane of the advance: $i$ is the quarter turn · §47 Mass is reach along the advance · §107 CPT is a rotation of $E^4$, and it is exact with the wall

**Part 18 — The quantum**
§42 Liouville and point–wake duality · §43 The wavefunction · §59 de Broglie–Bohm on the stack · §108 Several nodes on one leaf: Bell, no signalling, the closed-leaf Diósi–Penrose energy, and BMV

**Part 19 — Shorter proofs**
§51 Shorter proofs

**Part 20 — Number and information**
§44 The zeta function on the stack · §54 The explicit formula on the stack · §58 Shannon and Dyson on the stack · §62 The wall is the step; Riemann's $\Gamma$ is the heat trace; the end of evaporation sits at $-\zeta(-1)$

**Part 21 — Cosmology and the measured spectrum**
§45 The decay floor, the drift's running, and the measured spectrum through OS · §63 The lift is cosmology's curvature perturbation, and the lift is $\delta N$ · §64 The microwave background, dark energy, and seven problems · §70 The $\Lambda$ route and the collapse smearing length · §85 The refit: KS's late universe against DESI DR2, the CMB and three supernova samples · §110 Neutrino masses and the closed window

**Part 22 — General relativity checked**
§82 The uniform star: GR's exactly, leaf and lapse; the tilt is the whole lapse only where $\rho + p = 0$ · §83 The lapse inside matter: the tilt times the focusing of radial light, Jacobson's null equation; on the round leaf, growth plus restacking · §84 The Einstein tensor, sector by sector: radiation, rotation and the cosmological stack · §106 Memory and ringdown are GR's, from the classical sector; BMS from placement

**Part 23 — The octality matrix and what two leaves share**
§77 Poincaré, the leaf in $E^4$, and the Möbius group · §78 Rows 31–37 of the matrix, and one stage operator under every row · §79 Five cells of rows 31–37: the TT sector speaks $P_3$, the count of ten, placement in the field and in holography, each shell a frame · §80 What two leaves share depends only on their distance in the space of leaves: most advance, least shared information and least slip are one placement; the stack is Markov along the advance · §81 The ladder along the advance: the leaf cools as $1/a$ and gains entropy like a horizon, while a bath of evenly spaced modes cools by dilution in step · §86 What two leaves share, exactly: three terms, three cells · §87 Seven cells of rows 31–37: the temperature as a spectral residue, the shells, a folded family, the critical spinor · §65 The forty-one cells of rows 1–30, rederived from KS's own objects · §66 Paneitz to $Q$, the seam's fold, the instanton's information metric, the collar, and where the Higgs mass sits · §67 Closing the matrix: cell 17.8, the leads and the remaining specifications, from parts KS already has · §69 17.8 on the native measure, the shape-splitting Fisher law, the conformal Fisher ladder and Pólya's kernel on the stack, the one positive direction of the pairs-and-ignitions form · §71 The conformal Fisher 9/4 and the tension's 9/4: one leaf, one number · §55 One object, many jobs: the coherence register · §61 The octality matrix: thirty-seven objects in thirteen fields

**Part 24 — Relation to existing work**
§36b Read in full · §36c Standing on classical results · §36d Read but not in full, or not read · §60 Positioning: what is classical and what is new · §68 Constraints from known physics, sorted · §73 References (arXiv and others) · §96 The spectral dimension of the lift's kernel · §99 The leaf's free energy in closed form, its prior art, and what two leaves share as a sum over the gap's harmonics

**Part 25 — What is open**
§72 Open problems

**Appendix — the sources of §§45–110**

*The record of corrections is `derivation/CHANGELOG.md`.*

---

## What standard physics assumes and KS derives

General relativity and quantum field theory are built from separate assumptions, each taken as given in its own
domain. KS derives each of them from one postulate, (P), and gets the same verified numbers with none of the
assumptions. That is its strength: one geometry in place of many independent inputs, with sharper predictions
where the numbers differ (§37).

| standard physics assumes | KS derives it | where |
|---|---|---|
| **Spacetime and relativity** | | |
| the Lorentzian signature $(-,+,+,+)$ | the four-speed budget under the quarter turn | Prop 2.1a, Thm 4.2 (rows 3, 82) |
| Lorentz invariance and a universal $c$ | one metric on $E^4$, one null cone, one $c$ | Prop 2.1a, Cor 4.4 (rows 82, 83) |
| the mass shell $E^2 = p^2 + m^2$ | the four-speed budget, divided by $E^2$ | Prop 2.1a (row 82) |
| time dilation and Einstein's velocity addition | the tilt's cosine and tangent addition, turned | Prop 2.1a, Cors 2.2–2.3 (row 82) |
| an arrow of time | the advance is forced, forward only | Thm 3.1 (row 2) |
| the imaginary unit of quantum mechanics, and Wick rotation as a formal step | the quarter turn, a real rotation in the plane of the advance | §46 (row 37) |
| mass as a parameter of a field | reach along the advance; the Higgs mass term lies along the normal | §47, §66.5 (row 126) |
| the spectrum condition $E \ge c\lvert p\rvert$ | reflection positivity orients the cone | Prop 2.1a, §4 |
| **Gravity** | | |
| Einstein's equations and the value of $G$ | induced by the one corrugation field, varied from one action: $G\Lambda^2 = 6\pi$, $\sigma = 9/4$; counting the modes under the wall gives the same $G$ | Thm 34j.3, Prop 34k.1, Thm 34k.10, Remark 34j.11 (rows 113, 114, 165, 175) |
| a graviton to quantize | the stretch quantum: a corrugation pair bound through the leaf's own metric, which the area's square root integrates; massless because the tension is the zero-point energy | Remark 34k.4 (row 44) |
| two polarizations of spin 2 | the corrugation sector is the tensor sector | §34ca (row 115) |
| gravitational waves at $c$ with Newton's $G$ | only the corrugation's two modes radiate; Isaacson's flux, the quadrupole formula | §84 (row 136) |
| free fall along geodesics | the Hamilton–Jacobi congruence: unit, irrotational, geodesic | Thm 9.1 (row 90) |
| PPN $\beta = \gamma = 1$ | the Flamm leaf and its tilt reconstruct Schwarzschild exactly | §84.4 (row 41) |
| $G$ running with the matter content | matter defines the metric and does not correct $G$; the count under the wall is mass-blind | Cor 34k.2, Remark 34j.11 (rows 114, 127, 165) |
| a Planck-scale vacuum energy to be cancelled by hand | the tension's sweep is a boundary term: it does not gravitate | Prop 34k.7 (row 59) |
| positive mass | negative ADM mass excluded near infinity; Penrose on the closed leaf | §64.3, §105.2 (rows 19, 154) |
| causal matter, $p \le \rho$ | sound within the four-speed budget | §76.1 |
| **Cosmology** | | |
| a cosmological constant with $w = -1$, stable under renormalization | the reflection leaf's well, $w = -1$ exactly; rungs cannot mix | §70.1, Prop 34d.1 (row 4) |
| closed or open, as a parameter | closed, forced | Thm 14.1 (row 6) |
| isotropy at the start | the first leaves are round; anisotropic homogeneous leaves are forbidden | §64, Thm 15.1 (row 94) |
| a low-entropy start | the first leaves have no Weyl curvature to have | Cor 3.3, §64 |
| a trivial spatial topology | the leaf is $S^3$; quotients and handles are excluded | Thms 16.1, 16.3, §75 (rows 95, 133) |
| no rotating universe | rotating cosmologies are excluded, Gödel and van Stockum among them | Cor 7.3, Thm 26.3 (rows 88, 103) |
| vorticity-free cosmic flow | $\omega = 0$ persists for every barotropic fluid | Thm 8.1 (row 89) |
| a Big Bang singularity | the stack's first leaf | Prop 31.1 (row 109) |
| the vacuum state of inflation (Bunch–Davies) | the reconstruction's state, for every $m^2 + 12\xi > 0$, and the only one: the measure's covariance is the unique inverse of $-\Delta + M^2$ on $S^4$, so every $\alpha$-vacuum is excluded | Prop 4a.2 (row 183) |
| the closed universe's Casimir energy | $31/240a$, for every wall | Remark 34j.9 |
| **Black holes and thermodynamics** | | |
| the Hawking and Unruh temperatures | the Flamm profile's vertex curvature and the full turn in the plane of the advance; every stationary temperature, de Sitter's and Deser–Levin's with them, one over its circle's circumference | Prop 30.1, Props 4a.2e–g, §46 (rows 108, 179) |
| $S = A/4G$ | the corrugation's entanglement | Prop 41.2 (row 122) |
| the first and second laws for horizons | the ladder's chain rule and monotone Hadwiger | Props 34f.1–34f.4 (row 111) |
| information loss, to be resolved | the Page curve on one leaf, no remnant, no firewall | Props 41.3, 41.5, §64.3 (row 122) |
| singularities, to be cut off by hand | none: the density cap from the kernel | Prop 40.3, §76 (rows 107, 121) |
| cosmic censorship, as a conjecture | derived under the cap | §76 (row 134) |
| a smooth horizon | nothing at the horizon reflects: no echoes | §105.5 (row 157) |
| **Quantum theory** | | |
| a Hilbert space with positive energy | reflection positivity for scalars of every mass, spinors and photons; the reconstruction builds it | §4a, §4b (rows 84, 86) |
| the Schrödinger equation | from the stack, with Madelung's ontology | Thm 43.1 (row 124) |
| the Born rule and one outcome | the measure on the one leaf | Thm 43.1 (row 124) |
| a collapse postulate | the conditional wavefunction on the one leaf; no collapse rate, no noise | §43.3 (row 26) |
| Heisenberg's uncertainty bound | Cramér–Rao from the Jacobian | §58 (row 142) |
| the quantum potential | the Fisher information of the leaf's measure | §34n (row 29) |
| Tsirelson's bound and no signalling | several nodes on one leaf: Fisher superadditivity | §108 (row 159) |
| gravitational entanglement through a graviton | BMV entanglement, each configuration sourcing its own lift | §108 (row 160) |
| **Fields and particles** | | |
| CPT and spin–statistics | exact: $-I_4$ is a rotation of $E^4$ | §107 (row 158) |
| $\bar\theta$ small, and an axion to make it so | $\bar\theta = 0$ from the positive measure; no fundamental axion | Prop 40.5 (rows 7, 8) |
| the gauge group $(SU(3)\times SU(2)\times U(1))/\mathbb Z_6$, one generation's charges and one Higgs doublet | the algebra, from the Hopf structure and the quaternions on the leaf | §40.6 (row 42) |
| a neutral universe and the charge sum $N_cy_Q + y_L = 0$ | the closed leaf's Gauss law | Remark 40.2a, §95 (rows 21, 144) |
| no magnetic monopoles, no NUT charge | the closed leaf has none | §40a (row 21) |
| one chirality, consistently | one orientation of the advance everywhere | §4b, Remark 4b.3b (row 86) |
| the sign of the baryon asymmetry | the boundary bias of the forward pole | Prop 4b.6 (row 49) |
| a gauge gap, to be found | $2/a$ on the closed leaf, with no flat connections | Props 40.1–40.2 (row 120) |
| the Yang–Mills measure, to be constructed | finite, reflection positive, a unique vacuum and a gap on every walled leaf | §74 (row 132) |
| a regulator chosen by hand | the wall, forced; the Hurwitz lattice for interacting fields | Thm 34j.3, §109.4 (rows 113, 163) |
| Lorentz invariance surviving loops | no anisotropic operator through dimension six | §109.4 (row 163) |
| the neutrino oscillation phase | the advance's share of the four-speed budget | §109.1 (row 161) |
| Fermi pressure on a curved space | Thomas–Fermi on the leaf, exact to $25/12K^2$, with its curvature correction | §42.3 (rows 32, 51) |

## The action at a glance

Gravity in KS is one Euclidean action, one wall and the reconstruction. Nothing in it is a free gravitational
parameter, and nothing in it is time.

- **The measure** (in $E^4$, before any continuation):
  $$Z_E = \int_{\lambda_\ell \le (\Lambda a)^2}\mathcal Df\,\mathcal D\Phi\;
  \exp\Big(-\sigma\int\sqrt{1 + \lvert\nabla f\rvert^2}\,dV_3\,da - S_E^{\rm matter}[\Phi, g]\Big).$$
  One corrugation field $f$, whose tension and stiffness are the zeroth and second orders of one swept area
  (Remark 5.5). One wall: the ceiling $\lvert\nabla f\rvert < 1$ as the step on the leaf's slope harmonics,
  $\lambda_\ell = \ell(\ell+2) \le (\Lambda a)^2$, with $\sigma = 9/4$ and $\Lambda = \sqrt{6\pi}$ in Planck units
  (Theorem 34j.3). Matter enters the kernel, $K = \sigma\delta + T$, which defines the one metric, $\sqrt g\,g^{ij} =
  K^{ij}$ (Proposition 34k.1). There is no sum over topologies and no metric beyond the leaf's own, which the area's square root integrates (Remark 34k.4): every leaf is a closed $S^3$
  in $E^4$ with $W_3 = 2\pi^2$ (§16). For interacting fields the wall is the Hurwitz lattice, with no
  anisotropic operator through dimension six (§109.4, row 163; its fermions are the overlap along a Hurwitz unit, and
  their positivity after the gauge average is the row's open part).
- **The induced action** (integrating out $f$):
  $$I_E[g, \Phi] = \sigma\,\mathrm{Vol}_{E^4} - \frac1{16\pi G}\int\sqrt g\,R\,d^4x - \frac1{8\pi G}\oint\sqrt h\,K\,d^3x
  + \int\sqrt g\,\mathcal L_{R^2}\,d^4x + I_E^{\rm matter},\qquad G = \frac{6\pi}{\Lambda^2},$$
  per unit advance on the $S^3$ stack $(\Lambda^4/16\pi^2)W_0 + (\Lambda^2/24\pi^2)W_2 + 31/240a$ (Route 2, Remark 34j.9).
- **The field equations** (Theorem 34k.10):
  $$G_{\mu\nu} + \Lambda_{\rm obs}\,g_{\mu\nu} = 8\pi G\,T_{\mu\nu} + O(R/\Lambda^2),$$
  the curvature-squared terms vanishing on every vacuum solution. The tension counts $E^4$'s volume and does not gravitate (Proposition 34k.7, row 59).
  The observed term is the reflection leaf's well, $\Lambda_{\rm obs} = 3/\ell^2$ with $w = -1$ (Remark 5.4); what sets
  $\ell$ is row 24.
- **Time** (§4): the measure is reflection positive along the advance, and Osterwalder–Schrader gives the Hilbert
  space, the Hamiltonian, unitary evolution and the boosts. The quarter turn $\tau = it$ takes the induced action to
  $S_L = (1/16\pi G)\int\sqrt{-g}\,R\,d^4x + (1/8\pi G)\oint\sqrt{\lvert h\rvert}\,K\,d^3x - \int\sqrt{-g}\,\mathcal L_{R^2}\,d^4x +
  S_L^{\rm matter}$, whose Euler–Lagrange equations are general relativity's (`test_669`). The classical saddle
  radiates with the quadrupole formula (§84.1), as the coherent state of the stretch quantum: the leaf's own metric,
  which the area's square root integrates, with the pole $32\pi G/k^2$ and the two-corrugon continuum above it
  (Remark 34k.4).

## The argument in one page

One postulate — space is flat $E^4$ with no time in it, and matter lies on hypersurfaces of it, its proper-time level sets — and the following are consequences rather than assumptions. The first is the monotone one-way advance itself: the leaf advances along its normal, never reverses, and runs from small leaves to large (Theorem 3.1).

*Signature* comes out of the reconstruction of §4; the four-speed budget is its pointwise form, compatible with the Minkowski interval through two identifications at a point (§2). *$c$ universal*: $E^4$ has one metric, so one complex null cone, which the quarter turn makes one light cone for every field (Proposition 2.1a); light is the case where the whole budget is spent within the leaf, which follows for any field whose measure on the stack is conformal, Maxwell's among them (Corollary 2.5). *The arrow* is complete monotonicity from positive energy (§3). *Lorentz invariance* is the output of the Osterwalder–Schrader theorem, whose four hypotheses the postulate supplies rather than assumes (§4). *Wick rotation* is the map between the stage and its reconstruction, taken about the physically distinguished axis (Remark 4.5). *Chirality* is possible because a distinguished axis exists (Remark 4.6). *$\Lambda$*: the tension does not gravitate (Proposition 34k.7); the observed term is the reflection leaf's well, and *$w=-1$* is exact because it is a vacuum stress with nothing to evolve it (§5, §70.1).

Selection then has two conditions. A configuration must be *writable* as a stack of matter proper-time level sets — a Frobenius condition (§7) — and each leaf must *fit* in flat $E^4$ in codimension one (§11). The second is savagely restrictive because Gauss is a square system, leaving Codazzi with nothing to satisfy it (§11.3), and near the round sphere it forces the leaf to be a radial graph whose induced metric is exact at quadratic order (§12); leaves with horizons, such as the Flamm paraboloid, are not single radial graphs (§§20, 30). The first-order boundary is then conformal $+$ Lie (not a direct sum, §13) with the tensor sector excluded (§13) — **the selection boundary is the scalar/tensor divide, derived rather than imposed.**

From that single divide follow the exclusions of negative curvature (§14), homogeneous anisotropy (§15), non-trivial topology (§16) and rotating dust cosmologies (§§26–27) — every one a possibility general relativity admits freely, and none observed.

Tensor content is not thereby denied. It rides as a $C^{1,\alpha}$ corrugation, which is isometric, needs only the one normal direction codimension one already supplies, and leaves the intrinsic geometry exactly the smooth object general relativity specifies (§17). It faces two conditions and no others: a causal ceiling, and zero average (§18) — and every bounded source passes the second automatically, while the unique failure is the homogeneous mode, which no bounded source can produce (§18.4).

---

## Status

*The body states current results. The record of how they were reached, with every change and its test, is in `derivation/CHANGELOG.md`; the status of every result is in `STATUS_LEDGER.md`.* The suite runs to `test_670`, with Gemini's `test_3001`–`test_3033` beside it: `TEST_INDEX_sep26.md` says what each test checks, and `RETRACTIONS_sep26.md` records every failed idea.

---

# Part 1 — The postulate, the advance and the reconstruction

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 1 | (P): space is flat $E^4$ with no time; matter lies on its proper-time level sets, hypersurfaces of $E^4$ (the leaf); OS is the only bridge | postulate (the only one) | — |
| 2 | the leaf advances along its normal, monotonically, from small leaves to large | forced (Theorem 3.1) | reconstruction's forward semigroup (Prop 3.2, Bernstein); parallel hypersurfaces exist outward forever and focus inward (Riccati $dk/dd = -k^2$); nucleation (Coleman; Coleman–Glaser–Martin): the round leaf grows after continuation; the soap bubble (Alexandrov; Segre–Levi-Civita; Thm 25.4): concentric spheres, advance = radius; entropy (monotone Hadwiger, §34h): every rung grows iff outward; thermodynamic consistency (Alexandrov–Fenchel, §34g); observation: expansion with $w = -1$ never turns over |
| 3 | signature $(-,+,+,+)$ | derived | OS reconstruction (§4); the four-speed budget under the quarter turn, $\mathrm{diag}(1,1) \to \mathrm{diag}(-1,1)$ (Prop 2.1a, `test_658` P2) |
| 47 | the OS step to first order in the drift of $\ell$ (the reverse pipeline's part 2) | derived | Proposition 4a.2h |
| 77 | reflection positivity for a light minimally coupled field on an expanding leaf: the inflaton | derived | the mass lowers de Sitter's well and keeps it even about the reflection leaf (Prop 4a.2g, `test_652` P7) |
| 82 | the four-speed budget under the quarter turn: the worldline's tilt continues to the rapidity, $\alpha = -i\eta$, giving $\gamma$, $u\cdot u = -1$, $v = c\tanh\eta < c$, Einstein's addition and one light cone (the complex null cone of $E^4$'s one metric), so $c$ is units and universal; the budget is the mass shell, $u_w = m/E$; the ceiling is the same cone on the leaf; time dilation; light has no clock | derived | Pythagoras in $E^4$; the quarter turn (§46); the complex quadric (§77) |
| 83 | the postulate supplies OS's hypotheses; the isometry group and $c$'s invariance are the reconstruction's | derived | Prop 4.3; Theorem 4.2 |
| 84 | reflection positivity for free scalars of every mass, spinors and (with $b_1 = 0$) photons: on the static leaf; on the expanding leaf, de Sitter's, the dilation carries the conformal fields and the weight every $m^2 + 12\xi > 0$; at every point the turn in the plane of the advance carries every mass (Liouville's wall) | derived | conformal map to the Einstein cylinder; Kontorovich–Lebedev; Bisognano–Wichmann |
| 85 | de Sitter's symmetry on the stack: the reflection leaf, the depth-2 Pöschl–Teller well, the operators on the reflection leaf | derived | inversion through the reflection leaf |
| 86 | fermions: the OS reflection is chirality conjugation; mass is the unique chirality coupling; the arrow makes fermion reconstruction positive; helicity locked to chirality; the boundary bias $\eta(0) = \tfrac12$, reduced $\tfrac14 \bmod \mathbb Z$ | derived | $\gamma_4P_L\gamma_4 = P_R$; the forward pole's kernel |
| 143 | the flat ambient is forced: only in $E^4$ is the advance a change of scale | derived | the space-form Steiner chain; Laugwitz's similarity theorem |
| 180 | the wall in an accelerated detector: Unruh's response while the boosted leaf-frame momenta stay under the wall; the total excitation finite, $a\tau_{\rm eff} \approx 2\ln(2\Lambda/a)$ | derived | the step in the leaf's frame (Remark 4.3a); the cutoff Wightman function in closed form |
| 183 | Bunch–Davies is the measure's only vacuum: with de Sitter's weight the covariance is the unique inverse of $-\Delta + M^2$ on the round $S^4$ ($M^2\ell^2 = m^2\ell^2 + 12\xi > 0$, no zero mode), regular at the antipode with unit Hadamard strength; every $\alpha$-vacuum (Mottola, Allen 1985) solves the equation with a second source at the antipode, so no measure has it; a non-Bunch–Davies primordial state is excluded | derived | the spectral inverse on $S^4$ (Gegenbauer sum); the hypergeometric equation's exponents $0$ and $-1$ at the antipode; the conformal point $M^2\ell^2 = 2$ is the conformal vacuum (`test_222` P4) |

## §1. The postulate

One statement, and nothing else is assumed.

**(P)** **Space** is a flat four-dimensional Euclidean space $E^4$ with metric $\delta_{\mu\nu} = \mathrm{diag}(+,+,+,+)$.
Time is not a separate kind of dimension and does not exist in $E^4$. **Matter lies on its own proper-time level sets,
which are hypersurfaces of $E^4$: the leaf.** Osterwalder–Schrader reconstruction (§4) is the only bridge from $E^4$ to
physics. Time is what the leaf's normal direction becomes under it, and **spacetime** — with its signature, its light
cone and its Lorentz group — is the *output* of Theorem 4.2, not the object named here. $E^4$ is space.

Everything below is a consequence. That the leaf advances along its normal, that the advance is monotone and that it
runs from small leaves to large is Theorem 3.1. No new field, no new force, no modification of general relativity or of
quantum field theory, and no additional dimensions: four coordinates, four dimensions, codimension one.

**Definition 1.1 (the leaf).** The leaf $\Sigma_\tau$ is the level set of the matter's proper time. It is a codimension-one submanifold of $E^4$ carrying the induced Riemannian metric.

This definition is used without exception throughout. A surface which is not a matter proper-time level set is not a leaf, however convenient a slicing it may be.

---

## §2. The four-speed budget

**Proposition 2.1.** Let a material point trace a curve in $E^4$ parametrised by arc length $s$. Write its tangent as $u^\mu = dx^\mu/ds$, so that

$$\delta_{\mu\nu}u^\mu u^\nu = 1$$

identically. Decompose $u$ into the component along the advance direction $\hat w$ and the components within the leaf:

$$u = \dot w\,\hat w + \dot{\mathbf x}, \qquad \dot w^2 + |\dot{\mathbf x}|^2 = 1,$$

with $\dot w = dw/ds$ and $\dot{\mathbf x} = d\mathbf x/ds$.

*Proof.* Immediate from the unit-norm condition and orthogonal decomposition in a Euclidean space. $\square$

**What the unit norm says.** A curve measured by its own length has a unit tangent, so in $E^4$ the norm $\lvert u\rvert = 1$ is arc length and says nothing more. The one datum at a point of a worldline is its tilt $\alpha$ against the advance: $\dot w = \cos\alpha$, $\lvert\dot{\mathbf x}\rvert = \sin\alpha$. The sideways distance per unit of advance, $\tan\alpha$, is unbounded. Speed, its limit and its addition law come from the reconstruction's quarter turn (Proposition 2.1a).

**Proposition 2.1a (the budget under the quarter turn).** [E4 → OS] The reconstruction continues the advance by the quarter turn in the plane of the advance, $w = ic\,t$ (§46). Then a worldline's displacement $(dw, dx) = ds\,(\cos\alpha, \sin\alpha)$ continues with $ds = ic\,d\tau$: the advance becomes the leaf frame's time, the worldline's own length becomes $i$ times its proper time, and the tilt becomes imaginary, $\alpha = -i\eta$.

| in $E^4$ | after the turn |
|---|---|
| $\cos\alpha = dw/ds$ | $\cosh\eta = dt/d\tau = \gamma$ |
| $\sin\alpha$ | $-i\sinh\eta = -i\gamma\beta$ |
| $\tan\alpha = dx/dw$ | $-i\tanh\eta = -i\beta$, so $v = c\tanh\eta < c$ |
| $\cos^2\alpha + \sin^2\alpha = 1$ | $\cosh^2\eta - \sinh^2\eta = 1$: $u\cdot u = -1$ in $(-,+,+,+)$ |
| the rotation by $\alpha$ in the $(w, x)$ plane | the boost of rapidity $\eta$ |
| $\tan(\alpha_1 + \alpha_2) = \dfrac{\tan\alpha_1 + \tan\alpha_2}{1 - \tan\alpha_1\tan\alpha_2}$ | $\beta = \dfrac{\beta_1 + \beta_2}{1 + \beta_1\beta_2}$, Einstein's addition |
| the complex zero set of $w^2 + x^2$, $w = \pm ix$ | the light cone, $x = \pm ct$ |

Reflection positivity orients the cone: the advance's kernel $\int dk_w\,e^{ik_ww}/(k_w^2 + E^2) = (\pi/E)e^{-E\lvert w\rvert}$, with $E = \sqrt{k^2 + m^2}$, continues to the positive frequency $e^{-iEt}$, and $E \ge c\lvert k\rvert$ (§4). (`test_658` P1–P4, P6)

What this establishes:
- **$c$ is units.** It converts the advance's length into time.
- **$c$ is universal** because $E^4$ has one metric, so one complex null cone, which the turn makes one light cone for every field.
- **The limit is $\tanh\eta < 1$**, the image of the right angle.
- **The budget is the mass shell.** The Euclidean propagator $1/(k_w^2 + k^2 + m^2)$ has its poles at $k_w = \pm iE$. Divided by $E^2$ the shell reads $(m/E)^2 + (\lvert k\rvert/E)^2 = 1$: the budget's circle (below) with $u_w = m/E$, the advance's share (ledger row 161), which for a particle is $1/\gamma = d\tau/dt$. (P5)
- **Mass is a clock.** A field's mass is how fast it decays along the advance, and the turn makes that decay the clock's phase $e^{-im\tau}$. A massless field has no scale along the advance and no clock (Corollary 2.5).
- **The ceiling is the same cone on the leaf.** A graph leaf $w = f(x)$ has induced metric $\delta + \nabla f\nabla f$, and the turn makes it $\delta - \nabla f\nabla f$, of determinant $1 - \lvert\nabla f\rvert^2$: spacelike exactly when $\lvert\nabla f\rvert < 1$, Condition 18.1's ceiling (§34j), whose saturation at the cutoff fixes $\sigma = 9/4$ (Theorem 34j.3). (P7)
- **On the concentric stack the cone is $\lvert\Delta\chi\rvert = \lvert\Delta\eta\rvert$.** $dr^2 + r^2d\Omega_3^2 = r^2(du^2 + d\Omega_3^2)$ with $u = \ln r$, and the turn $u = i\eta$ gives $r^2(-d\eta^2 + d\chi^2 + \ldots)$: a signal crosses at most one radian of leaf per unit of conformal advance. (P7)

**Corollary 2.2 (time dilation).** A worldline moving at $v$ within the leaf has

$$\frac{d\tau}{dt} = \sqrt{1 - \frac{v^2}{c^2}} \;\equiv\; \gamma^{-1}.$$

*Proof.* By Proposition 2.1a, $dt/d\tau = \cos\alpha = \cosh\eta$ and $v = c\tanh\eta$, so $d\tau/dt = \mathrm{sech}\,\eta = \sqrt{1 - \tanh^2\eta}$. $\square$

This is the Lorentz factor, from Pythagoras in $E^4$ and the reconstruction's quarter turn, with no Lorentzian structure assumed. The turn is §4's continuation, the only bridge to time (Remark 2.6c), and below the wall the measure's $SO(4)$ returns as the Lorentz group with exact boosts (Remark 4.3a).

**Corollary 2.3 (the interval).** Let $ds$ be the Euclidean arc length along the worldline, $dw$ its component along the advance, and $dx$ its component within the leaf. Pythagoras in $E^4$ gives $ds^2 = dw^2 + dx^2$, and the quarter turn, $dw = ic\,dt$ and $ds = ic\,d\tau$, makes it
$$c^2d\tau^2 = c^2dt^2 - dx^2 .$$
*Proof.* Proposition 2.1a. The minus sign is the quarter turn (§46). $\square$

**The budget's ratios.** The same equation as a right triangle, $(c\,dt)^2 = (c\,d\tau)^2 + dx^2$ (Epstein's diagram, 1981), has the ratios $u_w = d\tau/dt$ and $\lvert\mathbf u_\perp\rvert = v/c$ as its sides: the budget, a unit circle like Proposition 2.1's, which is the hyperbola $u\cdot u = -1$ divided by $\gamma^2$. In that form the advance's share reads as proper time and the hypotenuse as leaf-frame time, the identifications (I1) $dw = c\,d\tau$ and (I2) $ds = c\,dt$; the turn shows what the lengths themselves become. The ratio circle's angle $\theta$ and the $E^4$ tilt $\alpha$ are related by $\cos\theta\cos\alpha = 1$ after the turn, where $\cos\alpha$ has become $\cosh\eta$: $\cos\theta = \mathrm{sech}\,\eta$, $\sin\theta = \tanh\eta$, so $\theta = \mathrm{gd}(\eta)$, the Gudermannian (W4 Proposition 5.2; `test_658` P8).

**The ratios are identifications at a point.** Corollaries 2.2 and 2.3 use them only through the budget's components, $u_w = d\tau/dt$ and $|\mathbf u_\perp| = v/c$, which say how a worldline tilts against the leaf (Remark 2.6ca). Read that way they apply on every stack. Read as statements about the distance between leaves, they apply on a stack of parallel hyperplanes and on no other. On the concentric stack of §25.4 the distance between two leaves along a comoving radial line is the growth of the radius, $da = \dot a\,d\tau$: a distance in $E^4$. Time is what the advance becomes under the reconstruction of §4 ((P); Remark 2.6c).

**Corollary 2.4 (signature).** The signature $(-,+,+,+)$ of the reconstructed metric is fixed by the postulate: the leaf's normal is the reconstruction's axis, along which the leaf advances (Theorem 3.1), and Theorem 4.2 returns the signature. It is not an input.

**Corollary 2.5 ($c$ universal).** $E^4$ has one metric, so one complex null cone, and the quarter turn makes it one light cone for every field: one $c$ (Proposition 2.1a). Light is the case $u_w = m/E = 0$: on the mass shell the whole budget is within the leaf, and a photon's proper time does not increment.

For light this is a consequence, for any field whose measure on the stack is conformal (`test_300`). [E4] The Hodge star on $k$-forms scales as $\Omega^{n-2k}$ under $g\to\Omega^2g$, so in four dimensions it is blind to scale on 2-forms only. The leaves differ only by scale, so Maxwell's measure cannot tell one leaf from the next: its modes are the leaf's curl eigenforms, and along the advance each falls off at exactly its curl eigenvalue, while a mass term would pick up $e^{2u}$ ($u = \ln r$) and make the measure depend on the leaf. [OS] Those modes continue to $E = |p|$, and the budget's share along the advance is $u_w = m/E$, so $u_w = 0$. The photon's two helicities are the self-dual and anti-self-dual modes built on the leaf's two $SU(2)$s (§38).

**Remark 2.6 (rotations and boosts).** In $E^4$ the constraint surface $\delta_{\mu\nu}u^\mu u^\nu = 1$ is the three-sphere of unit vectors, with symmetry $SO(4)$. Under the quarter turn it continues to the unit hyperboloid $H^3$, with symmetry $SO(3,1)$: the rotations in planes containing the advance become the boosts, and the rotations within the leaf stay rotations (Proposition 2.1a). The global isometry group is the reconstruction's (§4, Remark 4.3a), and §35 separates the three objects called "Lorentz".

**Remark 2.6a ($S^3$ and $H^3$ are one quadric).** $S^3$ and $H^3$ are real forms of one complex quadric,
$\{z \in \mathbb C^4: z\cdot z = 1\}$, on which $SO(4,\mathbb C)$ acts (§77). The quarter turn takes the real points of one to
the other:
- angle addition to rapidity addition (Proposition 2.1a);
- the normal fraction $\cos\alpha = 1/\sqrt{1 + \tan^2\alpha}$, with the Euclidean speed $v_E = c\tan\alpha = -iv$, to
  $1/\sqrt{1 - v^2/c^2} = \gamma$, exactly, at every order. Read without the turn the same expression,
  $1/\sqrt{1 + v^2/c^2}$, agrees with $\gamma^{-1}$ only to $O(v^2/c^2)$ (`test_658` C2).

So §2 with the turn gives one worldline's special-relativistic kinematics: dilation, composition, the limit and the
light cone. The turn is the reconstruction's own continuation (§4, §46), not a second bridge. The global isometry
group, with the boosts relating different worldlines, is §4's (Remark 4.3a).

**Remark 2.6bb (the advance is a direction field, not a constant axis).**

**The advance is one object and it is globally defined.** It is the orientation of the
foliation: one parameter, increasing in one direction, everywhere on the stack. Reflection in
the Osterwalder–Schrader construction is reflection *in that parameter*, sending the leaf at
$\tau_0 + s$ to the leaf at $\tau_0 - s$, and is therefore defined globally on any stack.

**What varies is only its representation as a vector of $E^4$.** On a stack of parallel
hyperplanes the advance is a single constant vector and the word "axis" is literal. On the
concentric stack it is the outward unit normal, which is a globally defined and consistently
oriented field but not a constant vector — the outward normal to a sphere points differently
at different points, which is a fact about spheres and not about the framework. Nothing in
this document uses constancy: the Codazzi normal, the reflection, the sign orienting $H$ in
§34b, and the direction of differentiation there all refer to the normal at a point, and the
field supplying it is global.

*The coherence observation of Proposition 4.3 and §34b — that one structure serves several roles at
once — is therefore a statement about a globally defined oriented normal field, which is a
single object. The advance is a normal field on the leaf, and closed leaves curve, so no fixed vector of $E^4$ is
normal to a whole leaf.*

**Remark 2.6ca (the budget is local, not global).**

> The four-speed budget is a **local tangent-space property of matter moving relative to the
> leaf**. It is **not** the global embedding relation of the leaf moving through $E^4$.

Conflating the leaf's advance rate $\dot a$ with the particle budget speed $c$ is what
generates the recurring difficulty. The first is a statement about how a worldline is
oriented with respect to the leaf at a point; the second is a statement about how the whole
leaf sits in the ambient. Remark 25a.1a reads the Friedmann equation as the induced action's field
equation, not a second budget, for exactly this reason, and Remark 2.6a's scope follows from it.

**Remark 2.6c (one space, one bridge).**

The framework has one $E^4$, and it is space. The Euclidean space of the reconstruction in §4
and the space the leaves sit in are the same $E^4$, and that is what makes the reflection axis
physical rather than conventional (§4a(i)). This is a claim about the world, and the kill conditions of §37 test it.

Nothing in $E^4$ is a time, and nothing in it is measured in units of time. The distance
between two leaves is a distance. By (P), time is what the advance becomes under the
reconstruction of §4: reflection in the advance parameter (Remark 2.6bb), with positivity
from the forward-only advance (§3). That reconstruction is the only bridge between $E^4$ and
spacetime, and the way back is the same construction run in reverse. No length in $E^4$ is
set equal to a time except through it, so no conversion factor between the two arises. Three
consequences follow.

- **The budget is local.** (I1) and (I2) concern how a worldline tilts against the leaf at a
  point (Remark 2.6ca). §2 uses them only through the budget's components,
  $u_w = d\tau/dt$ and $|\mathbf u_\perp| = v/c$: the interval comes from the quarter turn
  (Proposition 2.1a), and (I1)–(I2) are its ratios. Neither sets the distance between two leaves
  equal to an elapsed time.
- **Spacing shared by the whole leaf is not a clock rate.** On a static stack it is the
  placement freedom (Lemma 25.2). On the concentric stack it is the growth of the radius,
  $da = \dot a\,d\tau$. How that relates to the matter's clock is the history $a(\tau)$, which
  says which leaf carries which proper time (Definition 1.1). That is dynamics (§25a), not a conversion of
  units.
- **Spacing that varies along a leaf is a clock rate.** Where the separation between
  consecutive leaves changes from point to point, the postulate makes the change a difference in proper
  time, and the reconstruction reads it as gravitational time dilation (Proposition 25.7, for a
  static exterior).

So (I2) holds. Reflection positivity on a growing leaf is §4a.2's subject.

**One leaf.** There is one leaf. The stack is not a set of leaves that coexist in $E^4$: it is the one leaf's history,
every position it takes along the advance drawn together, which is what the reconstruction reads. "The stack", "the
concentric stack" and "the de Sitter stack" mean that history throughout, and "between two leaves" means between two of
its positions.

*See also §46.*

---

## §3. The arrow

**Theorem 3.1 (the advance is forced).** *Under the postulate the leaf advances along its normal; the advance is
monotone, $d\tau > 0$ along every material worldline, and the leaf never reverses; and it runs from small leaves to
large. None of the three is assumed.*

*Proof.* Seven routes, each checked (`test_622`, 12 checks, all pass).

1. **Reconstruction.** The bridge of the postulate needs reflection positivity, which gives a positive generator along
   the normal. Its Euclidean evolution $e^{-\tau H}$ is a contraction semigroup defined for $\tau \ge 0$ only, and the
   correlations along the normal are completely monotone (Proposition 3.2). The backward operator $e^{+\tau H}$ is
   unbounded. So the advance is monotone and does not oscillate or reverse (P5).
2. **Parallel hypersurfaces.** A hypersurface with shape operator $K$ has, at signed normal distance $d$, the parallel
   hypersurface with shape operator $K(I + dK)^{-1}$; each principal curvature becomes $k/(1 + dk)$, the solution of
   the Riccati equation $dk/dd = -k^2$. For a convex leaf the outward family exists for every $d \ge 0$, smooth and
   convex, while the inward family reaches a focal point at $d = -1/k_{\max}$, where the curvature blows up and the leaf
   stops being a hypersurface. For the round leaf that point is the centre. So a stack of leaves has exactly one end,
   on the small side, and its advance runs away from it (P1, P2).
3. **Nucleation** (Coleman 1977; Coleman, Glaser and Martin 1978). The least-action nucleated surface in flat
   $E^4$ is the $O(4)$-symmetric round $S^3$. Continued through its equator ($\tau = it$), $x^2 + \tau^2 = R^2$ becomes
   $r^2 - t^2 = R^2$: at rest at nucleation and growing after, with $dr/dt \to 1$. De Sitter about its throat,
   $a = \ell\cosh(\tau/\ell)$, is the same curve (Proposition 4a.2c; P4).
4. **The soap bubble.** The homogeneous stack is concentric round spheres (Theorem 25.4; the isoparametric route,
   Theorem 26b.1; for a single closed embedded leaf of constant mean curvature, Alexandrov's soap-bubble theorem,
   Alexandrov 1962). Its advance is the radius. A centre rising at $\dot V$ keeps the outward speed
   $\dot a - \dot V\cos\chi$ positive everywhere only if $\lvert\dot V\rvert < \dot a$ (Remark 25.8; P6).
5. **Entropy.** By monotone Hadwiger (§34h) every rung of the ladder grows exactly when the advance is outward, and the
   leaf's entropy is $S = W_1/4G$, so $dS/da = 3\pi^2a/G > 0$: the entropy arrow and the advance are one arrow (P3).
   The low-entropy start is forced (Corollary 3.3).
6. **Thermodynamic consistency.** The ladder's free energy is its Einstein–Hilbert rung only on the round leaf, the
   equality case of Alexandrov–Fenchel (§34g), so route 5 holds exactly along the whole stack.
7. **Observation.** After reconstruction the advance is cosmic expansion. With $w = -1$ (§5) and a closed leaf at the
   observed values, $H^2 > 0$ on every later leaf: the expansion never turns over (P7). $\square$

*Orientation.* Which of the two normals is called "forward" is a $\mathbb Z_2$ label (Proposition 38.3). Route 2 makes
the physical direction independent of it: the stack's only end is on the small side, so the advance is outward
whichever label is used.

**Proposition 3.2 (the reconstruction route).** Monotonicity follows from positivity of energy, via complete
monotonicity of the Euclidean two-point function.

*Statement of the standard input.* A function $f:(0,\infty)\to\mathbb{R}$ is completely monotone if $(-1)^n f^{(n)}(x)\geq 0$ for all $n\geq0$. By Bernstein's theorem, $f$ is completely monotone iff it is the Laplace transform of a positive measure,
$$f(x) = \int_0^\infty e^{-x\lambda}\,d\mu(\lambda), \qquad \mu \geq 0.$$

*Application.* The Euclidean two-point function of a reflection-positive field theory with a positive spectral measure (i.e. positive energy) is completely monotone in the separation along the reflection axis. Along the advance, the correlation decays monotonically and without oscillation: the advance does not reverse.

*What this does and does not select.* Complete monotonicity along a given axis is equivalent to positivity of the generator of translations along it, by Bernstein's theorem. In an $SO(4)$-covariant reflection-positive theory this holds along **every** axis, since covariance transports reflection positivity from one hyperplane to all of them, which is why the axioms of Theorem 4.2 need only one hyperplane. Covariance alone gives only that the two-point function depends on $|x - y|$; complete monotonicity needs, in addition, the positivity of the spectral measure, which is the reflection-positivity input. Because every axis would serve, the physical axis is free to be the one the matter picks, at no cost to the reconstruction. The division of labour is therefore:

- **The leaf supplies the axis:** its normal (the postulate). A statement about the configuration.
- **Complete monotonicity supplies the character of the advance along it** — monotone, non-oscillating, no reversal. A statement about the dynamics.
- **The geometry of the stack supplies its direction**, small to large (Theorem 3.1, routes 2–4).

**Corollary 3.3.** The **directional** arrow of time is a property of the geometry and needs no hypothesis (Theorem 3.1).
The thermodynamic arrow of the leaf's entropy is the same arrow (route 5), and its low start is forced: below
$\Lambda a = \sqrt8$ no shape mode fits under the wall, so the first leaves are round, their Weyl curvature is zero, and
the gravitational entropy starts at zero (Remark 31.3, `test_265`, `test_307` P2; §64.3 #4). That is
Penrose's Weyl curvature hypothesis, here a consequence. No thermodynamic condition, no boundary condition and no
separate postulate about time is needed.

*See also §64.*

---

## §4. Reflection positivity and the reconstruction of Lorentz invariance

The Euclidean picture of §2 supplies dilation. The full Lorentz group is recovered here.

**Definition 4.1 (reflection positivity).** Let $\theta$ denote reflection in the hyperplane orthogonal to the advance axis at $w = 0$, and let $\mathcal{A}_+$ be the algebra of observables supported in $w > 0$. A Euclidean theory with measure $\mu$ is *reflection positive* if

$$\langle \theta(F)\,F\rangle_\mu \;\geq\; 0 \qquad \text{for all } F \in \mathcal{A}_+.$$

**Theorem 4.2 (Osterwalder–Schrader).** Let a Euclidean field theory satisfy: (i) Euclidean covariance under the Euclidean group $E(N) = \mathbb{R}^N\rtimes SO(N)$ of flat $\mathbb{R}^N$ (Axiom E1); (ii) reflection positivity with respect to a distinguished hyperplane; (iii) regularity (OS II's linear growth condition), permutation symmetry and clustering. Then there exists a reconstructed Wightman theory on Minkowski space $\mathbb{R}^{1,N-1}$, with a positive-definite Hilbert space, a self-adjoint Hamiltonian with spectrum bounded below, and a unitary representation of the **Lorentz group**.

**Proposition 4.3 (the postulate supplies the hypotheses).** In Kinematic Selection, Theorem 4.2's hypotheses are not additional assumptions. They are the content of the postulate and of Theorem 3.1:

| OS requires | KS supplies |
|---|---|
| flat Euclidean space | (P): $E^4$, flat, globally — not merely in a tangent space |
| a distinguished reflection axis | the leaf's normal (P), along which it advances (Theorem 3.1) |
| reflection positivity | §3: positive energy / complete monotonicity (Proposition 3.2) |
| $E(N)$ covariance | the symmetry of the **measure** on flat $E^4$: its translations and $SO(4)$, unbroken (see below) |
| regularity, symmetry, clustering | the measure is Gaussian leaf by leaf (§34j, Route 2), so its Schwinger functions are a free field's: tempered and symmetric; their correlations fall along the advance as $(a_</a_>)^n$ (§80.4), which is clustering |

*Consequence.* **Lorentz invariance is the output of Theorem 4.2, not an input to the
framework.** The direction of the argument is the point: $SO(4)$ is the *natural* symmetry
group of flat four-dimensional Euclidean space — the group one would write down without
knowing relativity existed — while $SO(3,1)$ is the exotic one. That the exotic group emerges
as a theorem's conclusion, from natural hypotheses, is why no circularity occurs. Nothing in
§§1–3 assumes a Lorentzian signature, and the minus sign is produced here rather than
posited.

*A distinction that must not be mistaken for a weakening.* The covariance of the **field equations** is a
statement about whose equations are used: general relativity, induced (§34k), and the quantum theory of the hosted fields are
used unchanged, and their covariance comes with them. The fields' content is hosted; their Hilbert space and positivity
are built by the reconstruction (§4a, §4b). It is not a statement about where the signature comes from. The signature is the output
of Theorem 4.2. The two claims concern different objects and are both true; §35.0 keeps them
apart.

*The group count is a coset dimension, and it comes out right configuration by
configuration — which is evidence for the output claim, not a replacement for it.* Axiom E1
asks for invariance under the Euclidean group $E(4)$; what survives is the subgroup preserving
the stack, and on a homogeneous stack the boosts of the reconstruction are the generators acting **transversally**
to the foliation, the rotations that tilt the leaves as a whole: $\dim SO(4) - \dim(\text{leaf-preserving})$. For parallel hyperplanes:
$6 - 3 = 3$ boosts, giving the Poincaré group in ten dimensions. For the concentric stack of
Theorem 25.4: $6 - 6 = 0$, and the reconstruction returns closed Friedmann–Robertson–Walker with
isometry group $SO(4)$ in six dimensions — correct, since closed FRW has no global boosts.
**The reconstruction returns the six-dimensional group a closed universe has: the machinery
working exactly.** The count is for these two homogeneous stacks. De Sitter's four boosts are conformal maps that tilt the
reflection leaf (Proposition 4a.2c), outside $SO(4)$, and a lumpy leaf keeps the symmetries its lumps leave.

**Remark 4.3a (measure versus configuration — the distinction the $SO(N)$ row depends on).** The $SO(4)$ covariance required by hypothesis (i) is a property of the **measure**, and below the wall it is **exactly unbroken**. It is what manufactures the boosts: rotations in the $(w,x)$ plane are precisely the ones that continue to boosts in the $(t,x)$ plane. Were $SO(4)$ broken in the measure, those rotations would not be symmetries, would not continue, and the reconstruction would deliver $SO(3)$ together with translations — no boosts, which is the very thing being derived.

What the leaf breaks is the **configuration**: which hypersurface is the leaf, which way it advances (Theorem 3.1), which orientation is held. That is a statement about the state, not about the law. Symmetric law, asymmetric solution — Maxwell's equations are Lorentz invariant and a given charge distribution is not. On this reading the distinguished axis is free: it is picked out physically without costing anything in the reconstruction, because hypothesis (i) concerns the measure and remains untouched.

$SO(4)$ holds as a symmetry of the law below the wall, so hypothesis (i) holds. At the wall itself the regulator is tied to the leaf, because no $SO(4)$-invariant regulator keeps reflection positivity and cuts off the ultraviolet (Remark 34j.7). So the cutoff has a frame, and it is the leaf, the matter's rest frame. Below the wall every mode continues to energy equal to momentum exactly (Remark 34j.7), so dispersion is unmodified and the boosts are exact; for the interacting fields on the Hurwitz lattice the first departure is $O((E/\Lambda)^4)$ (row 163). This is the status of Lorentz invariance in any theory with a physical cutoff. The medium shifts of §34k are a separate matter: they belong to the configuration, and their frame is set by the matter present (Remark 34k.6).

*The wall in an accelerated detector.* With the step in the leaf's frame the massless Wightman function is
$$W_\Lambda(t, r) = \frac1{8\pi^2r}\Big[\frac{1 - e^{i\Lambda(r - t)}}{r - t} + \frac{1 - e^{-i\Lambda(r + t)}}{r + t}\Big]$$
in closed form. A uniformly accelerated detector's response at frequency $\nu a$ is Unruh's Planck spectrum carried by
leaf-frame momenta up to $Z = \Lambda/a$: the fraction $\Phi(\nu, Z)$ is 1 to $10^{-9}$ at $Z = 25$ and $0.998$ at
$Z = 4$, and falls to $0.52$ at $Z = 1$ and $0.03$ at $Z = 0.3$. The detector's rapidity against the leaf grows with its
proper time, and so do the leaf-frame momenta of the modes it couples to; it clicks at Unruh's rate while they stay under
the wall. Its total excitation probability is therefore finite, $a\tau_{\rm eff} = 2\langle\mathrm{arccosh}(\Lambda/az)\rangle
\approx 2\ln(2\Lambda/a)$ ($7.50$ at $\Lambda/a = 20$), a rapidity window over a hundred wide for any acceleration below
$10^{25}$ m/s² (`test_3021` P7). Below the wall the boosts are exact, as above; the window is where a boost carries
the detector's modes past it.

**Corollary 4.4 (the two senses of $c$).** *Universality* of $c$ is geometric: one metric, one null cone, one $c$ (Proposition 2.1a, Corollary 2.5). *Invariance* of $c$ under change of observer is the reconstruction: it is a statement about the group, delivered by Theorem 4.2. These are distinct claims with distinct sources and no overlap.

**Remark 4.5 (Wick rotation).** In conventional practice, Wick rotation is justified by analyticity: correlation functions are analytic in a strip, Euclidean time is a computational device, and Lorentzian time is the physical variable. Here the status is inverted. $E^4$ is the stage, the advance is physical, and the reflection of Definition 4.1 is taken about that same physically distinguished axis. Wick rotation is then not a trick licensed by analyticity but the map between the stage and its reconstruction.

**Remark 4.6 (chirality).** The leaf's normal is a distinguished axis, which is precisely what is required for a chirality to be definable at all. Which normal is outward is fixed (Theorem 3.1); which hand is called left is the orientation of $E^4$, a convention. The postulate therefore permits chirality without selecting a hand by name.

---

## §4a. What the postulate supplies to the reconstruction

Proposition 4.3 lists the hypotheses. This section states precisely what changes relative to standard practice, and what does not.

**Standard practice.** In conventional Euclidean field theory the Euclidean section is a computational device. The reflection hyperplane is *chosen*; the rotation to imaginary time is licensed by analyticity of the correlation functions in a strip; and reflection positivity is *imposed* as an axiom, from which a positive Hamiltonian is then derived.

**Under the postulate.** Each of those becomes a structural fact rather than a convention.

**(i) The axis is physical, not chosen.** The leaf's normal is a distinguished direction, the advance (Theorem 3.1), and the reflection of Definition 4.1 is taken about it. One does not select a hyperplane; there is one.

**(ii) The Euclidean space is primary and flat globally.** Theorem 4.2's flatness hypothesis is satisfied on the whole of $E^4$, not merely in a tangent space. This is a stronger condition than the local Lorentz invariance which general relativity assumes pointwise.

**(iii) Positivity is a consequence, not an imposition.** The logical order is *positive energy $\Rightarrow$ reflection positivity*, and the implication needed is a **semigroup fact about a single generator**, not a statement about a group: if $H$ is self-adjoint and bounded below, then $e^{-tH}$ has a completely monotone kernel, and reflection positivity about a hyperplane orthogonal to the advance follows. The advance supplies that generator directly. Nothing Lorentzian enters, and the chain

$$\text{positive energy along the advance} \;\longrightarrow\; \text{reflection positivity} \;\longrightarrow\; [\text{Theorem 4.2} + SO(4)] \;\longrightarrow\; SO(3,1)$$

imports no boost, no light cone and no Poincaré group at any step. **Proposition 4a.1 is that argument executed, from a purely Riemannian operator on the leaf, and it is the route used here.**

Theorem 4.2 also runs the other way — given a Wightman theory, analytic continuation produces Schwinger functions satisfying reflection positivity — and since the framework hosts quantum field theory unchanged, that direction is an independent consistency check. The derivation is the constructive route above: it uses positivity of one generator, strictly weaker than invariance under a group, so Lorentz invariance comes out of Theorem 4.2 without going in. The converse direction starts from a Wightman theory, which carries Poincaré covariance as an axiom, and that is why it serves as the check.

**(iv) Wick rotation acquires a referent.** The rotation is the map between the stage and its reconstruction, taken about the physically distinguished axis of (i), rather than a contour deformation justified by analyticity.

**Proposition 4a.1 (the leaf as a spectral arena).** The selection rule supplies the analytic hypotheses that spectral constructions on the leaf would otherwise have to assume. Specifically, for a leaf which is a radial graph over $S^3$ in the sense of Definition 12.1:

1. A smooth graph over the compact $S^3$ has $1 + u$ bounded away from zero and $|\nabla u|$ bounded, which makes $g[u]$ of Theorem 12.2 uniformly comparable to the round $\gamma$, so the leaf is a **complete** Riemannian manifold of **bounded geometry** — and, being a graph over the compact $S^3$, compact.
2. The Gauss solve of Theorem 11.4 with $\det \mathbb M > 0$ bounds the intrinsic curvature.
3. Hence for $H = -\Delta_g + m^2 + \xi R$ with $m^2, \xi \geq 0$, the potential is bounded below and $H$ is essentially self-adjoint on $C_c^\infty(\Sigma)$, with $H \ge m^2 + \xi\min_\Sigma R$. On every leaf with $R \ge 0$ the potential is non-negative: on the convex leaves by Gauss ($R = 2\sigma_2(K) > 0$), and on every time-symmetric leaf with $\rho \ge 0$, where $R = 16\pi G\rho$ (§88.2).
4. Hence on those leaves $H$ is positive and self-adjoint with discrete spectrum, and so is $\sqrt H$, by the functional calculus. The generator along the advance is $\sqrt H$, the first-order operator of the Euclidean $-\partial_u^2 + H$, and the free field's two-point function is
$$C(u,x;v,y) \;=\; \Big(\frac{e^{-|u-v|\sqrt H}}{2\sqrt H}\Big)(x,y) \;=\; \int_0^\infty \frac{e^{-|u-v|\sqrt\lambda}}{2\sqrt\lambda}\,d\langle\delta_x, E(\lambda)\,\delta_y\rangle,$$
with $E$ the projection-valued spectral measure of $H$. The kernel $d\langle\delta_x, E(\lambda)\delta_y\rangle$ is positive-definite in $(x,y)$; it is not pointwise non-negative for $x \ne y$, and positive-definiteness is what step 5 uses. The zero mode, present only at $m = \xi = 0$, is treated separately.
5. Reflecting through $u = 0$ and forming the quadratic form on fields supported in $u > 0$ gives, for $F = \sum_i c_i\phi(u_i,x_i)$,
$$Q(F) = \sum_{i,j}\bar c_ic_j\,C(-u_i,x_i;u_j,x_j) = \int_0^\infty \frac{\big\langle f(\lambda), dE(\lambda)\, f(\lambda)\big\rangle}{2\sqrt\lambda} \geq 0, \qquad f(\lambda) = \sum_i c_ie^{-u_i\sqrt\lambda}\delta_{x_i}.$$

*Remark (the source of reflection positivity).* Steps 3–5 are the standard argument by which a positive self-adjoint generator yields a reflection-positive Gaussian measure, and by §4a(iii) this proposition is **the source of reflection positivity for the framework**: it is what makes the reconstruction non-circular.

What the framework contributes is steps 1–2: the selection rule delivers a **compact** leaf (a graph over $S^3$) carrying a curvature bound, hence a discrete spectrum and a trace-class heat kernel, hence the spectral representation of step 4 with no further assumption. On a closed manifold, completeness, bounded geometry and essential self-adjointness of $-\Delta + V$ on $C_c^\infty$ are all automatic.

**Remark 4a.1a (interacting fields).** Interacting fields are constructed on the walled leaf: Yang–Mills and QED on the Hurwitz lattice at $1/\Lambda$ are finite and reflection positive, with a unique vacuum and a gap on every leaf (§74, §109; ledger rows 132, 162), and there is no continuum limit to take; the fermions' lattice action is the overlap along a Hurwitz unit, reflection positive free and in every symmetric background tried (row 163). In standard quantum field theory rigorous interacting models exist in two and three dimensions, $\phi^4_4$ is trivial (Aizenman and Duminil-Copin 2021), and Yang–Mills existence in the continuum is open (§72.1). The geometric hypotheses of the reconstruction are supplied by the postulate, and Proposition 4a.1 shows the free construction runs on the leaf with no further assumption.

### §4a.2 Reflection positivity on an expanding leaf, for every mass

*Proposition 4a.1's chain needs an advance-independent generator (time-independent, after OS). One $E^4$ measure has
two advances through it: the dilation of the concentric stack and the turn in the plane of the advance, one quarter turn
apart (§77.6(b), $\theta = i\,\Delta\sigma$). The dilation carries the conformal fields and the turn carries every mass.
`test_652`; `test_3021` P5.*

**Proposition 4a.2 (the dilation: conformal fields).** *At $\xi = 1/6$ and $m = 0$ the extension closes.*
Friedmann–Robertson–Walker geometry is conformally flat, and the conformal
weight in four dimensions is $-(D-2)/2 = -1$, so $\tilde\varphi = a\varphi$ maps
the problem to a free massless field on the static Einstein cylinder
$\mathbb R\times S^3$ — which is the setting Proposition 4a.1 already covers.
Photons are included, Maxwell being conformally invariant in four dimensions.
The state is Bunch–Davies. For the conformal field it is the conformal vacuum, the image of the cylinder's ground state
(`test_222` P4). With de Sitter's weight the reconstruction's state is the round $S^4$'s Euclidean vacuum, which is
Bunch–Davies for every $m^2 + 12\xi > 0$ (Proposition 4a.2g; Gibbons and Hawking 1977; Allen 1985). **It is the only
one.** On the compact $S^4$ of radius $\ell$ the operator $-\Delta + M^2$, $M^2\ell^2 = m^2\ell^2 + 12\xi > 0$, has no zero
mode, so the measure's covariance is its unique inverse: the Bunch–Davies function, regular at the antipode, with unit
Hadamard strength at coincidence. Every other de Sitter-invariant state, an $\alpha$-vacuum (Mottola 1985; Allen
1985), has a Euclidean function that solves the same equation with a second source at the antipode, so no measure on
$S^4$ has it as covariance. A non-Bunch–Davies primordial state is excluded (§37; `test_670`, ledger row 183).

**Proposition 4a.2b (the dilation cannot carry a mass).** *For $m\neq0$ the conformal map does
not close, in any dimension.* Under $g\to\Omega^2g$, $\varphi\to\Omega^w\varphi$, invariance of the
kinetic term requires $w = 1 - D/2$ and invariance of the mass term requires
$w = -D/2$. **The difference is exactly $-1$, independent of $D$**, so a mass
leaves behind an advance-dependent $m^2a(\eta)^2$ on the cylinder (time-dependent, after OS).
The measure says the same: reflected through a leaf by inversion, the massive form is rank one and
indefinite at every level, while at $m = 0$ it is the cylinder's positive form (`test_652` P5).
So the mass goes through the turn.

**Proposition 4a.2e (the turn carries every mass: Liouville's wall).** *In the plane of the
advance take polar coordinates $(\rho, \theta)$ with $u = \ln\rho$, and transverse momentum $k$
in the other two directions, $\mu^2 = m^2 + k^2$. For the free scalar of mass $m$ on $E^4$,*
$$\rho^2(-\Delta + m^2) = -\partial_\theta^2 + L_\mu,\qquad L_\mu = -\partial_u^2 + \mu^2e^{2u}.$$
- *$L_\mu$ is Liouville's wall, and it does not depend on $\theta$: the mass sits in the wall on the
  leaf, not in the clock. It is self-adjoint and positive with spectrum $[0, \infty)$ and
  eigenfunctions $K_{i\Omega}(\mu e^u)$ (Kontorovich–Lebedev; `test_652` P1).*
- *So Proposition 4a.1's chain runs with the advance-independent generator $\sqrt{L_\mu}$, for every
  $m \ge 0$. Over the full turn the covariance is*
  $$\frac1{\pi^2}\int_0^\infty\cosh\Omega(\pi - \Delta\theta)\,K_{i\Omega}(\mu\rho_1)K_{i\Omega}(\mu\rho_2)\,d\Omega
  = \frac1{2\pi}K_0(\mu|X_1 - X_2|)\qquad\text{(P2)},$$
  *and summed over $k$ it is the four-dimensional massive kernel $mK_1(mR)/4\pi^2R$ (P4).*
- *Reflection through the leaf $\theta = 0$:
  $\cosh\Omega(\pi - \theta_1 - \theta_2) = \tfrac12e^{\pi\Omega}e^{-\Omega\theta_1}e^{-\Omega\theta_2} +
  \tfrac12e^{-\pi\Omega}e^{\Omega\theta_1}e^{\Omega\theta_2}$, so the reflected form is a positive
  integral of squares, mode by mode (P3, P4).*
- *[OS] After the reconstruction this is Bisognano–Wichmann: the wedge's modular flow is the boost
  at $\beta = 2\pi$, for every mass, and the turn's period is the Unruh temperature (§46,
  `test_3021`).*

**Proposition 4a.2f (the quarter turn to the expanding leaf).** *The quarter turn takes
$u = \ln\rho$ to $\ln\tau + i\pi/2$, so the wall $\mu^2e^{2u}$ becomes $-\mu^2\tau^2$ and the turn's
eigenfunction becomes*
$$K_{i\Omega}(im\tau) = -\tfrac{i\pi}2e^{\pi\Omega/2}H^{(2)}_{i\Omega}(m\tau),$$
*the massive mode positive-frequency (P6): in flat spacetime the turn's modes fill the light cone of its point,
on Milne's hyperboloids, in the state the reconstruction returns. On the dilation side the
same wall is the massive field's clock: the level-$\nu$ Green function is
$I_\nu(me^{u_<})K_\nu(me^{u_>})$, and summed over levels it is the same four-dimensional kernel
(P5). One measure, two advances.*

**Proposition 4a.2g (de Sitter's weight with a mass).** *With de Sitter's weight (Propositions
4a.2c–d, in §4a.2c below, which define $D$, the advance variable $\sigma = \ln(r/\ell)$ and the weight),*
$$(D + m^2)(\cosh\sigma\,h) = \cosh^3\sigma\,\big(-\partial^2 + n^2 - (2 - m^2)\,\mathrm{sech}^2\sigma\big)h .$$
*The mass lowers the well from depth 2 to $2 - m^2$ and keeps it even about the reflection leaf, so
reflection through that leaf is positive for every mass (P7). The floor of level $n = 1$ is
$1 - \lambda^2 > 0$ with $\lambda(\lambda + 1) = 2 - m^2$, and $n^2$ once $m^2 > 2$. Curvature
coupling adds $12\xi$ to $m^2$. So the inflaton, with its mass, is reflection positive through de
Sitter's reflection leaf.*

**Coverage.**

| field | route | status |
|---|---|---|
| static leaf, any $m$, any $\xi$ | Proposition 4a.1 | **derived** |
| expanding leaf, $\xi = 1/6$, $m = 0$; photons | the dilation, Proposition 4a.2 | **derived** |
| the plane of the advance at any point of the leaf, any $m \ge 0$ | the turn, Propositions 4a.2e–f (Bisognano–Wichmann; its quarter turn fills flat spacetime's light cone) | **derived** |
| the expanding leaf, de Sitter's: $m^2 + 12\xi > 0$, the inflaton included | the weight, Proposition 4a.2g | **derived** |
| Dirac fields | Theorem 4b.3 | **derived** |
| Yang–Mills on the walled leaf | §74 | **derived** |
| de Sitter's weight, $m = \xi = 0$ exactly, level $n = 1$ | — | the constant zero mode: that field has no de Sitter-invariant state (Allen 1985), in any framework |

$\xi = 1/8$ does not license the conformal rescaling: it is the leaf's coupling, not the stack's
(§35.5).

### §4a.2b What §4a gains over standard practice

**What is standard.** For a free field on a static compact leaf, all
Osterwalder–Schrader axioms hold, for the standard reasons: compactness gives a discrete spectrum, positivity gives a
contraction semigroup, and complete monotonicity gives reflection positivity.

**What the framework adds.**
- **The axis.** In ordinary Euclidean field theory the reflection hyperplane is a **convention**: one picks an axis,
  calls it Euclidean time, and matches to a pre-existing Lorentzian theory. Here the axis is supplied by the leaf's
  normal before any reconstruction, so **a convention becomes a fact**.
- **The compact leaf.** It is forced, a closed $S^3$ (Theorem 14.1, ledger row 6; §75), not chosen.
- **Every mass.** The dilation carries only conformal fields (Proposition 4a.2b). On the expanding leaf, de Sitter's,
  positivity for every mass comes from the weight (Proposition 4a.2g), and at every point of the leaf the turn in the
  plane of the advance carries every mass (Propositions 4a.2e–f); the state is Bunch–Davies (Proposition 4a.2).

**One identity.** That reflection positivity is equivalent to a positive transfer matrix is an **identity of
Euclidean field theory**; here the transfer matrix is the advance (§4a).

**The spectral-flow value.** Where a discrete index is computed, the value can sit on a spectral-flow crossing,
which moves the integer and leaves the fractional part. For the leaf's boundary operator the fractional part is
exactly $\tfrac14$ and the crossing accounts for the integer (Remark 4b.7, §66.4).

### §4a.2c De Sitter run back through OS, and where the inflaton lives

*`test_272`. The only crossing is OS, run in reverse on correlators: no metric is continued, and $E^4$ stays the
one space (Remark 2.6c). This is part 1 of the reverse pipeline.*

**Proposition 4a.2c (de Sitter's symmetry on the stack).** *Take the leaf $r = \ell$ as the
reflection leaf and let $\sigma = \ln(r/\ell)$ be the advance from it.*

[OS] *Run back through OS, the symmetry of de Sitter space with $H = 1/\ell$ acts on $E^4$ as
a group of conformal maps, and correlators in its invariant state come back invariant under
it:*
- *its time reflection, about its throat (the slice of least radius, $a = \ell$, where the
  expansion stops), is reflection through the leaf $r = \ell$: inversion, $\sigma\to-\sigma$;*
- *its rotations are the rotations about the stack's centre, which keep every leaf;*
- *its four boosts are four maps that tilt the reflection leaf,
  $V_i = -(\ell^2\partial_i+K_i)/(2\ell)$ with $K_i = 2x_i(x\cdot\partial)-r^2\partial_i$. On
  the reflection leaf their normal part is a pure $\ell = 1$ tilt, which is the freedom to
  move the foliation's centre (restacking, §25a). That freedom already appears as a zero mode
  in three places: the tie's zero at $\ell = 1$ in §24.8, the missing density dipole of
  `test_271` P2, and the bounce of `test_265` B1.*

[E4] *These maps keep one weight on $E^4$, $\Omega = 2\ell^2/(\ell^2+r^2)$. The weighted
metric $\Omega^2dx^2 = \ell^2\,\mathrm{sech}^2\sigma\,(d\sigma^2+\gamma)$ is the round
four-sphere of radius $\ell$ ($\mathrm{Ric} = 3g/\ell^2$), which is Euclidean de Sitter's
usual form. With the weight, the leaves are its latitudes, of radius
$\ell\,\mathrm{sech}\,\sigma = 2\ell^2r/(\ell^2+r^2)$; the points $r = 0$ and $r = \infty$ are
its poles; and the reflection leaf is its equator. The maps do not keep the flat metric of
$E^4$: inversion multiplies it by $(\ell/r)^4$. Measured with the weight, the reflection leaf
is the only leaf with zero bending, $k = (\ell^2-r^2)/(2\ell^2r)$; in $E^4$ itself every leaf
has $k = 1/r$.*

*The standard picture reaches the same de Sitter by continuing the weighted metric across the
equator ($\sigma = it$; Gibbons and Hawking 1977, Hartle and Hawking 1983), and `test_272` P2
checks that as a cross-check. It is not the route used here. In this framework the metric of
$E^4$ is never continued; only correlators cross, by OS.*

**Proposition 4a.2d (the operators on the reflection leaf).** [E4] *Work on $S^3$ level $n$
(eigenvalue $n^2-1$) with $\ell = 1$. The Laplacian of the weighted metric is
$D = \cosh^2\sigma\,(-\partial^2+2\tanh\sigma\,\partial+n^2-1)$, with $\partial \equiv \partial_\sigma$, and
with $P := D(D+2)$ it satisfies three identities, each a composition of operators (so the second reads
$(D+2)(\mathrm{sech}\,\sigma\,f) = \cosh^3\sigma\,(-\partial^2+n^2)f$):*

$$D(D+2) = \cosh^4\sigma\,(-\partial^2+(n-1)^2)(-\partial^2+(n+1)^2),\qquad
D+2 = \cosh^3\sigma\,(-\partial^2+n^2)\,\mathrm{sech}\,\sigma,$$
$$D(\cosh\sigma\,h) = \cosh^3\sigma\,\big(-\partial^2+n^2-2\,\mathrm{sech}^2\sigma\big)\,h .$$

*In words:*
- *The first says the stack's $\Delta^2$ (`test_266`) is the Paneitz operator of the weighted
  metric. Nothing is chosen: $\Delta^2$ is conformally covariant in four dimensions, so the
  weight only changes the factor in front.*
- *The second says the weighted metric's conformal Laplacian is the stage operator, the
  corrugation's (`test_262` P1), for the same reason.*
- *The third says that a field minimally coupled with the weight is, on the stack, the
  corrugation's operator plus a reflectionless Pöschl–Teller well of depth 2. The well sits
  on the reflection leaf and is one e-fold of radius wide.*

*Hence $P^{-1} = \tfrac12\big(D^{-1}-(D+2)^{-1}\big)$. On the reflection leaf, for each level
$n\ge2$, the three Green functions are*

$$G_{\rm conf} = \frac1{2n},\qquad G_P = \frac1{4n(n^2-1)},\qquad G_{\min} = \frac{n}{2(n^2-1)} = G_{\rm conf}+2G_P ,$$

*and the identity $G_{\min} = G_{\rm conf}+2G_P$ holds between any two leaves. In position
space on the leaf these are $1/(4\pi^2\,\mathrm{chord}^2)$, $-(1/8\pi^2)\ln\mathrm{chord}$, and
the combination. The corrugation's piece is blue and the $\Delta^2$ piece is flat. They are
equal at $n^2 = 2$, which is the leaf's own scale.*

**What this settles.** The inflaton, run back through OS, has a home on the stack: it is the
field minimally coupled with de Sitter's weight. KS's own fields are minimally coupled in
$E^4$, which on the stack is conformal coupling (`test_262` P1), so the weight is invisible to
them. The inflaton sees it, through the well. Remark 31.3's flat $\Delta^2$ measure is, on the
reflection leaf, half the difference between the inflaton's Green function and the
corrugation's.

**What comes from elsewhere.**
- $\ell$, i.e. which leaf reflects. $H = 1/\ell$ comes with de Sitter's weight; during inflation $H$ is set by
  the inflaton's potential (ledger rows 24, 46).
- The field's potential, which sets the amplitude and the tilt (row 46).
- The homogeneous level $n = 1$ at $m = \xi = 0$ exactly. There $G_{\min}$ and $G_P$ both diverge:
  this is the constant zero mode, and a massless minimally coupled field has no de Sitter-invariant
  state (Allen 1985). Any mass lifts it (Proposition 4a.2g).

*Part 2 (ledger row 47): these leaf correlations run forward through OS, with $\ell$ drifting.*

**Proposition 4a.2h (the drifting throat).** [E4][OS] *Let a field's pump on the stack be $z(\sigma) > 0$, so that at
$S^3$ level $n$ the leaf operator is $H_n = -\partial^2 + n^2 - 1 + z''/z$ (Proposition 4a.2d's reduction), and take a
leaf $\sigma_*$ as the reflection leaf.*
1. *(Rank one.) For every $z$ and every $\sigma_*$ the reflected kernel is rank one,
   $G_n(\sigma_* - s, \sigma_* + t) = u_L(\sigma_* - s)\,u_R(\sigma_* + t)/W$, with $u_L$, $u_R$ the solutions decaying to the left
   and right and $W$ their Wronskian. The reflection form is non-negative exactly when $u_L(\sigma_* - s) = u_R(\sigma_* + s)$,
   that is when $H_n$ is even about $\sigma_*$; otherwise its negative part is of order $\lvert u_L - u_R\rvert^2$.*
2. *(First order in the drift.) A drift of $\ell$ of size $\varepsilon$ per e-fold moves the throat to the leaf $\sigma_*$
   where $z$ is extremal and changes $u_L - u_R$ at first order only, so the reflection form is non-negative through first
   order: the OS step runs to first order in the drift. For the monotonic drift $\ell(\sigma) = \ell e^{\varepsilon\sigma}$,
   $\sigma_* = \operatorname{artanh}\varepsilon$ and the first-order change of the potential is odd about $\sigma_*$, so the
   reflected kernel changes only antisymmetrically at first order and the equal-time correlator on the reflection leaf has
   no first-order shift.*
3. *(Exact, for a drift even about the reflection leaf.) For $z = \mathrm{sech}^{\nu}\sigma$, $\nu = 1 + \delta$, the
   operator is the reflectionless well $H_n = -\partial^2 + \mu^2 - \nu(\nu + 1)\,\mathrm{sech}^2\sigma$ with
   $\mu^2 = n^2 - 1 + \nu^2$. Its ground state is $\mathrm{sech}^\nu\sigma$ at $n^2 - 1$ for every $\delta$, so §4a.2c's
   $n = 1$ zero stays at zero and every $n \ge 2$ is gapped; the reflection is exact at every order; and on the
   reflection leaf*
   $$G_n(0, 0; \delta) = \frac{\Gamma\big(\tfrac{\mu - \nu}{2}\big)\,\Gamma\big(\tfrac{\mu + \nu + 1}{2}\big)}{4\,\Gamma\big(\tfrac{\mu - \nu + 1}{2}\big)\,\Gamma\big(\tfrac{\mu + \nu + 2}{2}\big)},$$
   *which is Proposition 4a.2d's $n/(2(n^2 - 1))$ at $\delta = 0$.*
4. *(Forward through OS.) Continuing the correlators by $\sigma = iT$, with $T$ the closed slicing's conformal time, turns
   $H_n$ into the closed-slicing Mukhanov–Sasaki operator with pump $z = \sec^\nu T$. Near the end of the slicing,
   $z \propto (-\eta)^{-\nu}$ with $\eta = T - \pi/2$, so the modes are Hankel functions of index $\tfrac32 + \delta$ and the
   curvature spectrum has $n_s - 1 = -2\delta$. With $\delta = 3\varepsilon - \eta_V$ this is the first-order slow-roll tilt,
   and it is §45.3's $n_s - 1 = 2(1 - s)$ with the well's exponent $s = \nu$.*

*`test_678`; Gemini's derivation `test_3059`.* The tilt is the known first-order slow-roll result (Stewart and Lyth 1993),
which standard inflation reaches by the in-in calculation in the Bunch–Davies state (Maldacena 2003). KS's route is the
leaf operator's reflected kernel: it is rank one at every leaf, so whether the OS step goes through is one comparison,
$u_L$ against $u_R$, and its failure is quadratic in the asymmetry. Running the step to first order in the drift needs
nothing more; run exactly, the drift enters evenly about the reflection leaf.

### §4a.3 Reflection positivity for free Dirac fields

*Companion to Proposition 4a.1, which covers a scalar field. The Standard Model is not
scalar, and §4a is the step from the Euclidean measure to the OS reconstruction.*

**Conventions.** Euclidean $\gamma_\mu$ Hermitian with
$\{\gamma_\mu,\gamma_\nu\} = 2\delta_{\mu\nu}$; advance direction $e_4$; $\theta$ the
reflection in the hyperplane orthogonal to it; $\gamma_5 = \gamma_1\gamma_2\gamma_3\gamma_4$.
For spatial momentum $\mathbf p$, mass $m$, $\omega = \sqrt{|\mathbf p|^2+m^2}$,
$$S(\pm) = \frac{\pm\omega\gamma_4 - i\boldsymbol\gamma\!\cdot\!\mathbf p + m}{2\omega},
\qquad \mathcal R(\pm) = \gamma_4 S(\pm).$$

**Lemma 4a.3a.** $\gamma_4P_L\gamma_4 = P_R$ and $\gamma_4P_R\gamma_4 = P_L$, immediate from
$\{\gamma_5,\gamma_\mu\} = 0$. The identity is standard; what the framework adds is that the
reflection hyperplane is fixed by the leaf rather than chosen by convention: in ordinary Euclidean field theory the corresponding axis is a gauge choice made
by matching to a pre-existing Lorentzian theory.

**Proposition 4a.3.** For every $\mathbf p$ and every $m \ge 0$:
(1) $\mathcal R(+)$ is positive semi-definite, a rank-two orthogonal projector with spectrum exactly
$\{0,0,1,1\}$, so $2\omega\mathcal R(+)$ has $\{0,0,2\omega,2\omega\}$, Theorem 4b.3's convention; (2) $\mathcal R(-)$ is **not** positive
semi-definite, its non-zero spectrum being strictly negative; (3) the chirality-mixing part
satisfies $\|P_L\mathcal RP_R + P_R\mathcal RP_L\|\cdot2\omega = m$ exactly, so at $m=0$ the
form is block-diagonal in chirality.

*Verified* (`test_148`): independent gamma build, six random $(\mathbf p,m)$ with masses drawn
both zero and non-zero, spectrum asserted programmatically; forward PSD in every case,
backward in none; coupling $0.0000$ at $m=0$ and $1.3000$ at $m=1.3$.

**Consequence.** The advance orientation that makes the generator positive is the same one
that makes the fermionic reflection form positive. Reversing it does not weaken positivity; it
destroys it.

**Scope.** Proposition 4a.3 is the free fields' statement; the interacting fields are constructed on the walled leaf
(Remark 4a.1a).

The leaf is three-dimensional; the fourth direction becomes time only under the continuation. So the interacting
problem is **the interacting $E^4$ measure and its OS flip**, and there is no continuum limit to take: the causal
ceiling is a geometric UV cutoff and the compact leaf an IR one, both physical, so there are no cutoffs to remove:
**removing** them is where constructive field theory's difficulty lies. The non-Gaussian construction itself is shared with standard
physics (§72.1); `test_241` establishes that reflection positivity is not its obstruction, and §74 constructs it for
Yang–Mills on the walled leaf.

Part (3) is a statement about the two-point kernel, and it holds independently of a local action: a Weyl fermion has
no Hermitian local Euclidean action, and, as with Pauli–Villars, a well-behaved propagator need not come from one. The
framework **signs** chirality-sensitive quantities and removes their arbitrariness. The algebra of one chiral
generation is derived on the leaf (the 16-plet and its charges, §40.6, ledger row 42; the charge sum, §95, row 144);
its identification with the Standard Model's fields is a lead (row 42).

*See also §51, §66.*

---

## §4b. Fermions: the advance orientation and chirality

Euclidean Clifford algebra $\{\gamma_\mu,\gamma_\nu\} = 2\delta_{\mu\nu}$, all $\gamma_\mu$ Hermitian, with $\gamma_4$ the advance and reflection axis; $\gamma_5 = \gamma_1\gamma_2\gamma_3\gamma_4$; projectors $P_{L,R} = \tfrac12(1\pm\gamma_5)$.

**Proposition 4b.1 (the reflection *is* chirality conjugation).** Since $\gamma_4\gamma_5 = -\gamma_5\gamma_4$,
$$\gamma_4\,P_L\,\gamma_4 = P_R.$$
The Osterwalder–Schrader reflection $\Theta\psi(x) = \gamma_4\,\psi(\theta x)$ therefore exchanges left and right. Under the postulate the reflection axis is the physical advance direction, so this exchange is a structural identity rather than a choice of convention.

**Proposition 4b.2 (mass is the unique chirality coupling).** The reflection-positivity kernel from the forward propagator pole is $R = \gamma_4\tilde S$, with
$$2\omega R = \omega\,\mathbb 1 - i\gamma_4\gamma_jp_j + m\gamma_4, \qquad \omega = \sqrt{\vec p^{\,2}+m^2}.$$
The $\omega\mathbb 1$ and $-i\gamma_4\gamma_jp_j$ terms are chirality-diagonal; the **only** off-diagonal piece is the mass term, and it is exactly $m$ times the pure swap. In the chiral basis, $\gamma_5 = \mathrm{diag}(I,-I)$, $\gamma_4 = \begin{pmatrix}0&I\\I&0\end{pmatrix}$ and $\gamma_j = \begin{pmatrix}0&-i\sigma_j\\i\sigma_j&0\end{pmatrix}$,
$$P_LRP_R + P_RRP_L = \frac{m}{2\omega}\begin{pmatrix}0&I\\I&0\end{pmatrix}.$$

**Theorem 4b.3 (the arrow is what makes fermion reconstruction positive).** At generic momentum and any $m \geq 0$, the eigenvalues of $2\omega R$ from the **forward** (decaying) pole are
$$\{0,\;0,\;2\omega,\;2\omega\} \;\geq\; 0,$$
so the form is positive semi-definite and reflection positivity holds. From the **backward** pole they are
$$\{-2\omega,\;-2\omega,\;0,\;0\},$$
and positivity fails.

*Both spectra follow from one line.* Write $2\omega R = \omega\mathbb 1 + N$ with $N = \gamma_4(-i\gamma_jp_j + m)$. Since $\gamma_4$ anticommutes with each $\gamma_j$, one has $\gamma_4(-i\gamma_jp_j + m)\gamma_4 = i\gamma_jp_j + m$, whence
$$N^2 = (i\gamma_jp_j + m)(-i\gamma_jp_j + m) = (\gamma_jp_j)^2 + m^2 = \vec p^{\,2} + m^2 = \omega^2\mathbb 1.$$
So $N$ has eigenvalues $\pm\omega$, each doubly degenerate since $\mathrm{tr}\,N = 0$, and $2\omega R$ has eigenvalues $\omega \pm \omega$. The trace check is immediate: $\mathrm{tr}(2\omega R) = 4\omega$ for the forward pole and $-4\omega$ for the backward one.

*Consequence.* The orientation which makes the Hamiltonian bounded below is the same orientation which makes fermionic reconstruction positive. The energy-boundedness condition of §3 and the reflection positivity of §4 are **one condition doing two jobs**, and the advance orientation is what fixes it.

**Remark 4b.3a (one orientation choice, two manifestations).** The branch involution of §11 — $K \to -K$, an orientation
reversal of the **leaf** — and Proposition 4b.1's $\gamma_4P_L\gamma_4 = P_R$ — an
orientation reversal of the **spinor** — are the **same $\mathbb Z_2$**, and both
are broken the same way: the branch by $\det\mathbb M > 0$, the chirality by
forward reflection positivity.

> **The framework makes one orientation choice, and it surfaces as both the
> embedding branch and the fermion handedness.**

*In connection form the swap is $A^+ \leftrightarrow A^-$ (Proposition 38.3).*

**Remark 4b.3b (the handedness).** *Left and right are labels; what is observed is that the weak interaction
couples to **one** chirality consistently. **The advance fixes that correlation: the leaf and the spinors are
oriented together**, so one orientation everywhere gives one chirality everywhere.*

**Remark 4b.3c (two arrows, one direction).** *Theorem 4b.3 gives a time asymmetry
from the fermion measure. §34h gives a second, independent one: every rung of the
ladder is non-decreasing under the advance, by monotone Hadwiger. **They point the
same way.***

**Corollary 4b.4 (helicity).** Within each chirality block the kernel has one positive and one null eigenvalue, so forward selection retains a single helicity per chirality: the arrow together with a chiral field locks helicity to chirality for the physical states.

**Corollary 4b.5 (mass requires both chiralities).** At $m = 0$ the kernel is chirality-block-diagonal, so a single Weyl field carries its own positive form and reconstructs alone. At $m \neq 0$ the unique off-diagonal term of Proposition 4b.2 forces both chiralities to be present and coupled: a lone Weyl field cannot carry a Dirac mass, and the reflection form states this directly.

**Proposition 4b.6 (the boundary bias is a pure number).** Near a boundary leaf the Dirac operator collar-decomposes as $D = \gamma^n(\partial_n + B)$ with $B = \slashed D_Y + \tfrac12 K$, $K$ the trace of the extrinsic curvature. With the Hermitian convention above, $(\gamma^n)^2 = 1$, and $\slashed D_Y = \gamma^n\gamma^a\nabla^Y_a$ is built with the tangential Clifford action $\gamma^n\gamma^a$, which is anti-Hermitian and squares to $-1$; so $\slashed D_Y$ is self-adjoint and $B$ has real spectrum. The first leaf is a round $S^3$ of radius $a$ in flat $E^4$, which is **umbilic**: all three principal curvatures equal $1/a$, so
$$K = \frac{3}{a} \qquad\Longrightarrow\qquad Ka = 3 \quad\text{exactly, for every } a.$$
The dimensionless bias $s = \tfrac12 Ka$ is therefore a pure number, scale-free as $a \to 0$, with no free parameter. Using the round-$S^3$ Dirac spectrum $\pm(k+\tfrac32)/a$ with multiplicity $(k+1)(k+2)$, the resulting boundary contribution is $O(1)$ — of order a quarter, not the large values a large-bias asymptotic would give.

**Remark 4b.7 (what the orientation fixes).** The advance orientation **fixes the sign** of every chirality-sensitive quantity and removes its arbitrariness. $\gamma_5$'s split of the Dirac representation is the spinor structure of $E^4$, and the algebra of one chiral generation is derived on the leaf (§40.6, ledger row 42; §95, row 144). Proposition 4b.6's value is exact: $\eta(0) = -6\zeta(-1) = \tfrac12$, the reduced eta $\tfrac54 \equiv \tfrac14 \pmod{\mathbb Z}$, and its two zero modes are the first spectral-flow crossing, which moves the integer and leaves the quarter (§65.1, §66.4; `test_308` P2, `test_309`). On the round untwisted collar the index is accounted to the integer, and with an interior bundle it is that bundle's instanton charge plus $d_R$ times the collar's (§67.7). *Strong CP, weak CP and the electroweak frame group are §40.*

*See also §47, §64, §65, §66.*

---

## §94. The flat ambient is forced: the advance is a change of scale only in $E^4$ — Holds (`test_633`)

[E4] The postulate takes the ambient flat. This section shows that nothing else carries the ladder and the wall.

**Proposition 94.1 (the ladder in a space form).** *In a space form of curvature $c$, under unit normal advance
($\kappa_i' = -(\kappa_i^2 + c)$, $dV' = \sigma_1\,dV$),*
$$\frac{d}{dr}\big(\sigma_k\,dV\big) = \big[(k+1)\,\sigma_{k+1} - c\,(4-k)\,\sigma_{k-1}\big]\,dV ,$$
*pointwise, for any principal curvatures.* With $c = 0$ each rung feeds only the one above and the top rung is the
degree, a constant. With $c \ne 0$ every rung also feeds the one below and $W_3$ moves along the advance.

**Proposition 94.2 (the first law needs a flat ambient).** With §34f's $E = W_2/4\pi G$ and $S = W_1/4G$, the
temperature the first law needs, $(dE/dr)/(dS/dr)$, is $1/2\pi a$ on the round leaves of $E^4$. On geodesic spheres
of $S^4$ it is $(3\cos^2r - 2)/\pi(\tfrac32\sin2r - \tan r)$, neither the curvature over $2\pi$ nor the intrinsic
radius's, and it changes sign at $\tan^2r = \tfrac12$; on $H^4$ it tends to $1/\pi$.

**Proposition 94.3 (similarity).** Principal curvature times intrinsic radius is $1$ in $E^4$, $\cos r$ in $S^4$ and
$\cosh r$ in $H^4$: only in $E^4$ are the leaves copies of one another at different scales, which $s = \ln a$, the
ignition steps $\ln n$ and the two-leaf correlator $e^{-n\lvert\Delta\ln a\rvert}$ all use. A complete Riemannian
manifold with a similarity that is not an isometry is flat: completeness makes the contraction's basin the whole manifold, and $\lvert\mathrm{Riem}\rvert(p) = \lambda^{2k}\lvert\mathrm{Riem}\rvert(\varphi^kp) \to 0$
at the fixed point's basin, and the injectivity radius at the fixed point satisfies $r = \lambda r$, so it is
infinite and the manifold is $E^n$ (Laugwitz, *Differential and Riemannian Geometry*, Thm 13.6.1). **So "the
advance is a change of scale" forces $E^4$.**

**Scope.** $E^4$, $S^4$ and $H^4$ are conformal to one another and the conformal sector cannot tell them apart
(§4a.2c uses the $S^4$ frame). The forcing is for the ladder and the wall, which are not conformal.

# Part 2 — The cosmological constant and the equation of state

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 4 | $w = -1$ | derived: the observed term is the reflection leaf's well, a vacuum stress with nothing to evolve it | the well's form (§70.1); renormalization cannot move it |
| 5 | an evolving total $w$ | hosted: a scalar on top of the cosmological term | — |
| 6 | the universe is closed ($\Omega_k < 0$); a confirmed open universe kills KS | derived | Gauss on a negatively curved leaf (§14); `test_307` P7 |
| 30 | the throat's vacuum energy is its free energy, $\rho_\Lambda W_0(\ell) = F(\ell)$ | derived: the integrated Hamiltonian constraint at $K_{ij} = 0$ | the ladder's $F$; the constraint |
| 31 | today's leaf: $a_0/\ell \ge 17.3$ ($\lvert\Omega_k\rvert < 0.0023$, DESI DR2 + CMB) and $\ge 27.9$ (0.00088, with Lyman-$\alpha$) | derived from data | §85 refit |
| 59 | the tension does not gravitate at its Planck value | derived | the kernel's baseline (Prop 34k.1); the sweep counts $E^4$ distance, a boundary term in the history (Remark 2.6c) |
| 81 | the inflaton as the field that thaws today (quintessential inflation; Peebles–Vilenkin); one canonical scalar cannot give a phantom phase | lead | — |
| 87 | the tension's stress is $-\sigma g_{ab}$, the form of a cosmological term, with $w = -1$; it does not gravitate (row 59) | derived | Prop 5.1; Prop 34k.7 |

## §5. The cosmological constant and the equation of state

**Proposition 5.1 (the tension's stress).** A codimension-one surface with intrinsic tension $\sigma$ carries a stress proportional to the induced metric,
$$T_{ab} = -\sigma\,g_{ab},$$
which is the form of a cosmological term. Read on the proper volume it would be a cosmological constant $8\pi G\sigma/c^4$, at the Planck scale; the tension's sweep counts $E^4$ distance instead, and it does not gravitate (Proposition 34k.7).

*Proof.* The action of a tense hypersurface is $S = -\sigma\int\sqrt{g}\,d^3x$; varying with respect to $g^{ab}$ gives $T_{ab} = -\sigma g_{ab}$ directly. $\square$

**Theorem 5.2 ($w = -1$ exactly).** The equation-of-state parameter of the tension term is $w = -1$, with no evolution.

*Proof.* From Proposition 5.1, $T_{ab} = -\sigma g_{ab}$ has pressure $p = -\sigma$ and energy density $\rho = \sigma$, hence $w = p/\rho = -1$. The tension $\sigma$ is a property of the leaf, not a field: it carries no dynamical degree of freedom, and there is therefore nothing to evolve it. $\square$

*The dimensional step.* Proposition 5.1 varies a three-dimensional action, and the equation of state is read in four dimensions. On the leaf's history the sweep counts the advance as $E^4$ distance, $\sigma\int\sqrt{g_3}\,d^3x\,da$, not as proper time (Remark 2.6c). Read on the proper volume, $\sigma\int\sqrt{g_4}\,d^4x$, it would be a cosmological term at $8\pi G\sigma$. Read on $E^4$'s, it is a boundary term in the history and does not gravitate (Proposition 34k.7; `test_653` P4(a), P7, P10). Its stress has $w = -1$ either way.

**Corollary 5.3 (what the data test).** The observed cosmological term has $w = -1$ exactly. It is the reflection leaf's well, a vacuum stress with no dynamical variable (Remark 5.4, §70.1); the tension's stress is also $w = -1$, and it does not gravitate (Proposition 34k.7). With no field beyond the base, $w = -1$ is the prediction, with nothing to fit. The framework hosts fields beyond the base (§34d), so a confirmed evolving total $w$ would be a hosted field rolling on top of the cosmological term, and the data would be telling us that such a field exists. One canonical scalar has $w \ge -1$, so it cannot give a phantom phase.

**Remark 5.4 (the cosmological term).** The *value* of $\sigma$ is fixed by the measure — $\sigma = 9/4$ in Planck units (§34j, Route 2) — and the observed cosmological term is about $10^{-122}$ of $8\pi G\sigma$. The tension does not gravitate (Proposition 34k.7), so its Planck value is not the cosmological term. On the de Sitter stack the reflection leaf's well carries exactly the vacuum energy its throat needs, $3/8\pi G\ell^2$, with coefficient one and $w = -1$, so the $10^{-122}$ is $1/(\Lambda\ell)^2$, the throat's count of Planck cells (write-up L25.1). What sets $\ell$ is ledger row 24, a question standard cosmology shares.

**Remark 5.5 (the Euclidean origin of the tension, and the ceiling).** *Proposition 5.1 is stated at its Lorentzian end. Its Euclidean origin is the swept tension, $S_E = +\sigma\int\sqrt{g_3}\,d^3x\,da$, with the advance $da$ counted as $E^4$ distance: $\sigma$ times the $E^4$ volume swept, which the two positions of the leaf that bound it fix. Its stress has Proposition 5.1's form, $T_{ab} = -\sigma g_{ab}$, $w = -1$, invariant under every boost, and it does not gravitate (Proposition 34k.7, Theorem 34k.10). The same tension functional, for a leaf displaced by $f$ along the advance, is $\sigma\sqrt{1+\lvert\nabla f\rvert^2} = \sigma + \tfrac{\sigma}{2}\lvert\nabla f\rvert^2 + \dots$: the vacuum term and the corrugation stiffness of §34j are one $\sigma$. Continued, the displaced leaf has $\det g = 1 - \lvert\nabla f\rvert^2$, so the tension action is real only for $\lvert\nabla f\rvert < 1$. **Condition 18.1 is the reality condition of the continued tension.*** `test_257` A.

**Remark 5.6 (the 122 orders as the ladder's spacing).** *On the ladder the tension rung and the energy rung differ by exactly $\sigma W_0/(W_2/4\pi G) = (\Lambda a)^2/2$. DESI DR2 with the CMB bounds $\lvert\Omega_k\rvert < 0.0023$ in KS's window at $\Delta\chi^2 = 4$ (§85), so today's leaf radius is at least about $1.7\times10^{62}\,\ell_p$, $a_0/\ell \ge 17.3$, and the ratio is at least $2.9\times10^{125}$; with the Lyman-$\alpha$ full shape, $\lvert\Omega_k\rvert < 0.00088$, $a_0 \ge 2.8\times10^{62}\,\ell_p$ and $a_0/\ell \ge 27.9$. Against it the observed $\sigma/\rho_\Lambda \approx 2\times10^{123}$. This is the old fact $10^{122}\approx(R_H/\ell_p)^2$ behind holographic dark energy (Cohen, Kaplan and Nelson 1999), with the leaf radius as the cutoff. The energy rung's own density, $3/(4\pi G a^2)$, is twice a closed universe's curvature term: it dilutes as $a^{-2}$ ($w = -1/3$) and holds at most about $1/140$ of $\rho_\Lambda$. More generally $W_k/W_0 \propto a^{-k}$ reads as $w = -1 + k/3$, so only the tension rung is $w = -1$. What carries the vacuum energy is the reflection leaf's well (Remark 5.4): at the throat $\rho_\Lambda W_0(\ell) = F(\ell)$, the leaf's free energy, so $\rho_\Lambda/\sigma = (\Lambda\ell)^{-2}$ exactly, and what sets $\ell$ is ledger row 24.* `test_266` D, `test_322`, `test_623` P5.

**Remark 5.7 (the vacuum energy of the throat is its free energy).** On the round leaf of radius $\ell$ the ladder's
free energy is $F = E - TS = W_2/4\pi G - (1/2\pi\ell)(W_1/4G) = 3\pi\ell/4G$, and the vacuum energy of that leaf is
$\rho_\Lambda W_0(\ell) = (3/8\pi G\ell^2)(2\pi^2\ell^3)$, the same number. The identity is the integrated Hamiltonian
constraint at the throat, where $K_{ij} = 0$: $\int R\,dV/16\pi G = \rho V$ with $R = 6/\ell^2$. With the tension's
$\sigma W_0/F = (\Lambda a)^2$ it gives one more route to the vacuum ratio of Remark 5.6. Today's leaf has
$a_0/\ell = \sqrt{\Omega_\Lambda/\lvert\Omega_k\rvert} \ge 17.3$ at $\lvert\Omega_k\rvert < 0.0023$ (DESI DR2 with the CMB, §85) and $\ge 27.9$ at
$0.00088$ (with the DR2 Lyman-$\alpha$ full shape). (`test_623` P5)

*See also §64, §68, §70.*

---

# Part 3 — Selection: the two conditions

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 88 | condition (A): the matter congruence is hypersurface-orthogonal; rigid rotation is excluded and the only rotating family with a leaf is $\Omega \propto 1/r^2$ | derived | Frobenius |
| 89 | vorticity: $\omega = 0$ persists for dust and for every barotropic fluid; a rotating body is structure within a leaf | derived | the vorticity propagation equation; Kelvin, Ehlers |
| 90 | the Hamilton–Jacobi congruence is unit, irrotational and geodesic, and fixed by its data on one leaf | derived | $u_a = -\partial_aS$ |

## §6. The two conditions

A configuration proposed by general relativity is admissible under Kinematic Selection iff it satisfies both of the following. They are logically independent.

**(A) Foliation existence.** The configuration must be *writable* as a leaf stack: the matter's proper-time level sets must exist as surfaces. By Definition 1.1 this is a condition on the matter four-velocity.

**(B) Realizability.** Each leaf's induced three-geometry must admit an isometric embedding as a codimension-one submanifold of flat $E^4$.

Condition (A) is developed in §§7–10; condition (B) in §§11–20.

**Remark 6.1 (no time in the bulk).** Condition (A) is kinematic. As shown in §7, it reduces to the integrability of a distribution of three-planes — exterior calculus on a one-form, with no time parameter and no evolution. In $E^4$ terms: matter worldlines thread the stack; if the distribution fails to integrate, there is no consistent stack for them to thread. The Lorentzian metric is used only to identify *which* three-surfaces are the leaves; those surfaces carry positive-definite geometry, and it is that Riemannian object which condition (B) embeds. Nothing Lorentzian is ever embedded in anything.

---

## §7. Condition (A): the Frobenius criterion

**Theorem 7.1 (Frobenius).** Let $u$ be a unit timelike vector field on a Lorentzian manifold and $u_\flat$ its metric dual one-form. The orthogonal distribution $u^\perp$ is integrable — i.e. the proper-time level sets exist as hypersurfaces — if and only if

$$u_\flat \wedge du_\flat = 0,$$

equivalently iff the vorticity tensor
$$\omega_{ab} \;=\; h^m{}_a h^n{}_b\,\nabla_{[m}u_{n]}, \qquad h_{ab} = g_{ab} + u_au_b$$
vanishes identically.

*Note on the computation.* Since the Christoffel symbols are symmetric in their lower indices, they cancel in the antisymmetrisation: $\nabla_{[m}u_{n]} = \partial_{[m}u_{n]}$. The vorticity is therefore computable from partial derivatives alone.

**Proposition 7.2 (rotating congruences in flat space).** For the stationary axisymmetric congruence
$$u \;=\; \gamma\big(\partial_t + \Omega(r)\,\partial_\phi\big), \qquad \gamma = \big(1-r^2\Omega^2\big)^{-1/2}$$
in Minkowski space with $g = \mathrm{diag}(-1,1,r^2,1)$ in cylindrical coordinates $(t, r, \phi, z)$,

$$\omega^2 \;\equiv\; \tfrac12\,\omega_{ab}\omega^{ab} \;=\; \frac{\big(r\Omega' + 2\Omega\big)^2}{4\big(1-r^2\Omega^2\big)^2},$$

so that
$$\omega = 0 \iff \frac{d}{dr}\big(r^2\Omega\big) = 0 \iff \Omega = C/r^2.$$

*Proof.* Two independent routes.

*(i) Tensor route.* With $u^\mu = \gamma(1,0,\Omega,0)$ one has $u_\mu = \gamma(-1,0,r^2\Omega,0)$, and $u\cdot u = \gamma^2(-1+r^2\Omega^2) = -1$ confirms normalisation. Forming $h_{ab} = g_{ab}+u_au_b$, projecting $\partial_{[m}u_{n]}$, and contracting gives the displayed $\omega^2$.

*(ii) Frobenius route.* Write $u_\flat = \gamma(-dt + A\,d\phi)$ with $A = r^2\Omega$. Then
$$du_\flat = d\gamma\wedge(-dt + A\,d\phi) + \gamma A'\,dr\wedge d\phi,$$
and in $u_\flat\wedge du_\flat$ the first term vanishes identically because the one-form $(-dt+A\,d\phi)$ appears twice. Hence
$$u_\flat\wedge du_\flat = -\gamma^2 A'\,dt\wedge dr\wedge d\phi,$$
which vanishes iff $A' = (r^2\Omega)' = 0$. The normalisation factor $\gamma$ drops out entirely. $\square$

**Corollary 7.3.** Rigid rotation (constant $\Omega$) is **not** hypersurface-orthogonal. The unique rotating family admitting a proper-time foliation is $\Omega \propto 1/r^2$ — the potential (irrotational) vortex.

**Corollary 7.4 (domain).** The expression requires $r|\Omega| < 1$ for the congruence to be timelike. Outside that range $\gamma$ is imaginary and the formula is meaningless rather than merely large.

---

## §8. The threading theorem

Corollary 7.3 excludes rotating cosmologies; rotating bodies are structure within a leaf, for the following reason.

**Theorem 8.1 (vorticity conservation for geodesic dust).** For a timelike congruence with expansion $\theta$, shear $\sigma_{ab}$, acceleration $a^b$ and vorticity $\omega^a$, the vorticity propagates as

$$\dot\omega^{\langle a\rangle} \;=\; -\tfrac{2}{3}\theta\,\omega^a \;+\; \sigma^a{}_b\,\omega^b \;+\; \tfrac{1}{2}\,\mathrm{curl}(a)^a.$$

If the flow is geodesic ($a^b = 0$), the equation is **linear and homogeneous in $\omega$**. Hence $\omega = 0$ on one leaf implies $\omega \equiv 0$ on every leaf.

*Proof.* With $a^b = 0$ every term on the right-hand side carries a factor of $\omega$, so $\omega = 0$ is an exact fixed point of the evolution. $\square$

**Corollary 8.2 (threading).** An irrotational cosmic dust congruence remains irrotational for all time, whatever rotating structure forms within it. A rotating body is therefore *structure within a leaf*, not a leaf of its own: the cosmic congruence defines the foliation and threads the rotating region.

**Remark 8.3 (the hypothesis is load-bearing).** Theorem 8.1 needs every term on the right to carry a factor of $\omega$. For dust $a^b = 0$. For any barotropic fluid the acceleration is a gradient, $a_b = -D_b\!\int dp/(\rho+p)$, and the projected curl of a gradient is proportional to $\omega$, so $\omega = 0$ is again an exact fixed point (Kelvin; Ehlers). Theorem 8.1's conclusion therefore holds for every barotropic fluid, through the radiation era as well as after recombination (§53). Vorticity is sourced from zero only where the pressure is not a function of the density alone. That the cosmic congruence starts irrotational is Condition (A) (§7).

**Scaling.** In a Friedmann background with $\sigma_{ab} = 0$ and $\theta = 3H$, Theorem 8.1 reduces to $\dot\omega = -2H\omega$, giving $\omega \propto a^{-2}$.

*See also §53.*

---

## §9. Constructing irrotational congruences: the Hamilton–Jacobi route

Theorem 8.1 guarantees existence; the following construction produces irrotational geodesic congruences directly.

**Theorem 9.1.** Let $S$ satisfy the Hamilton–Jacobi equation
$$g^{ab}\,\partial_aS\,\partial_bS \;=\; -1,$$
and set $u_a = -\partial_a S$. Then $u$ is (i) unit timelike, (ii) irrotational exactly and at all orders, and (iii) geodesic.

*Proof.*
(i) Immediate from the Hamilton–Jacobi equation.
(ii) $u_\flat = -dS$ is exact, so $du_\flat = 0$ identically, hence $u_\flat\wedge du_\flat = 0$ by Theorem 7.1 — with no expansion and no approximation.
(iii) Using symmetry of the Hessian of a scalar,
$$u^b\nabla_b u_a = -u^b\nabla_b\partial_aS = -u^b\nabla_a\partial_bS = u^b\nabla_a u_b = \tfrac12\nabla_a(u\cdot u) = \tfrac12\nabla_a(-1) = 0. \qquad \square$$

**Remark 9.2.** This is the most direct realisation of the postulate available: the level sets of $S$ *are* the leaves by construction. Building the labelling function is building the stack. *$S$ is also the phase of the wavefunction (Theorem 43.1).*

**Proposition 9.3 (uniqueness).** In a given spacetime, the irrotational geodesic congruence is determined by its data on one leaf. Freedoms which appear in the construction — an additive function constant along the leaves, and the energy parameter — are respectively pure gauge (a uniform relabelling of the proper-time origin, changing no leaf) and physical data fixed by the matter's state.

---

## §10. Condition (A) summary

A configuration passes condition (A) iff its matter four-velocity satisfies Theorem 7.1. By Corollary 8.2 this is a condition on the *cosmic* congruence; local rotating structure does not violate it. By Theorem 9.1 the qualifying congruence can be constructed explicitly wherever the Hamilton–Jacobi equation can be solved.

---

# Part 4 — Realizability in $E^4$

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 17 | the $\ell = 1$ kernel: Lie orbit iff first harmonics iff $\delta R = 0$; the shell dipole is local | derived | MA Prop 6.2 |
| 91 | Gauss solved: $K = g\,\mathrm{adj}(\mathbb M)/\sqrt{\det\mathbb M}$ on $\det\mathbb M > 0$; the existence gate $\det\mathbb M \ge 0$; realizability is Codazzi on $\tilde K$ | derived | the square count; the adjugate |
| 92 | the radial graph's induced metric is $(1+u)^2\gamma + du\otimes du$ exactly | derived | — |
| 93 | the first-order boundary at the round $S^3$: conformal + Lie, with the TT tower excluded by the multiplier $-(\lambda+2)/2$; dimension-general, sharpening with $n$ | derived | MA Theorem E |
| 94 | anisotropic homogeneous (Bianchi) leaves | forbidden | the Codazzi system (a′) |
| 95 | compact flat leaves and non-trivial spherical quotients; detected non-trivial cosmic topology kills KS | forbidden | the elliptic point; do Carmo–Lima rigidity |
| 96 | the tensor dressing rides as a $C^{1,\alpha}$ corrugation in codimension one; the intrinsic geometry is exact; Gauss cancels the rough parts; selectivity lives in the smooth background | derived | Nash–Kuiper |
| 97 | bounded sources always pass: a traceless far field averages to zero; the unique failure is homogeneous shear; the trichotomy | derived | coarse-graining |
| 98 | tensor content on a shell needs $\ell \ge 2$: $(\Lambda - 2) = (\ell-1)(\ell+2)$ | derived | the traceless harmonic tensor on $S^2$ |

## §11. Gauss and Codazzi in codimension one

Let $\Sigma$ be a three-dimensional Riemannian manifold with metric $g_{ab}$, immersed in flat $E^4$ with second fundamental form $K_{ab}$ and unit normal $n$.

**Theorem 11.1 (Gauss equation).** The intrinsic Riemann tensor of $\Sigma$ satisfies
$$R_{abcd} \;=\; K_{ac}K_{bd} - K_{ad}K_{bc}.$$

**Theorem 11.2 (Codazzi–Mainardi equation).**
$$\nabla_a K_{bc} - \nabla_b K_{ac} \;=\; 0.$$

*(Both follow from flatness of the ambient space: the ambient Riemann tensor vanishes, and the Gauss–Codazzi decomposition of $\bar R_{\mu\nu\rho\sigma}$ into tangential and normal parts gives the two equations.)*

**Proposition 11.3 (the counting).** In three dimensions the Riemann tensor has six independent components, and so does the symmetric $K_{ab}$. The Gauss equation is therefore a **square** algebraic system: it determines $K$ from the intrinsic geometry, up to sign, with no freedom remaining. The Codazzi equations then arrive as **additional** conditions with nothing left to satisfy them.

*Consequence.* Isometrically embeddable three-metrics form a set of infinite codimension within all three-metrics. Generic metrics are not embeddable in codimension one; by the Cartan–Janet theorem a generic analytic $n$-metric requires $n(n+1)/2$ flat dimensions locally, which is six for $n = 3$. That Kinematic Selection asks for four is the source of all its selectivity.

**Theorem 11.4 (solving Gauss).** Define
$$\mathbb M \;=\; g^{-1}\big(-G\big), \qquad G_{ab} = R_{ab} - \tfrac12 R\,g_{ab}.$$
Where $\det \mathbb M > 0$, the Gauss equation has the solution
$$K \;=\; g\,\sqrt{\det \mathbb M}\;\mathbb M^{-1} \;=\; \frac{g\,\mathrm{adj}(\mathbb M)}{\sqrt{\det \mathbb M}},$$
unique up to overall sign.

**Remark 11.4a (Gauss holds by construction).** Wherever $\det \mathbb M > 0$, the tensor $\tilde K := \sqrt{\det \mathbb M}\,\mathbb M^{-1}$ satisfies $\mathrm{adj}(\tilde K) = \mathbb M$ **identically**: if $\mathbb M$ has eigenvalues $m_i$ then $\kappa_i = \sqrt{\det \mathbb M}/m_i$ and $\kappa_j\kappa_k = \det \mathbb M/(m_jm_k) = m_i$. Since the Gauss equation for a hypersurface in flat $E^4$ is exactly $\mathbb M = \mathrm{adj}(K)$, the Gauss equation is satisfied by construction on $\{\det \mathbb M > 0\}$, and the realizability map $F(g) = \mathrm{Cod}(\tilde K)$ tests **only** Codazzi. Equivalently $\tilde K = \mathrm{sign}(\det K)\,K$, and Gauss, being quadratic in $K$, is insensitive to the branch.

**Remark 11.4b (the classical antecedent).** That the metric determines the second fundamental form here is classical. The Beez–Killing rigidity theorem (Beez 1876; Killing 1885; Chen 2013 for the modern statement) says a hypersurface of $E^{n+1}$ whose second fundamental form has rank $\geq 3$ is locally rigid, and for $n=3$ that hypothesis is exactly $\det K \neq 0$. The branch statement above is therefore the classical determination written explicitly.

The part that is not classical is the other direction. Beez–Killing presupposes an immersion and concludes that $K$ is unique; the formula $\tilde K = \sqrt{\det \mathbb M}\,\mathbb M^{-1}$ presupposes only a metric, is defined on the whole of $\{\det \mathbb M > 0\}$, and satisfies the Gauss equation there whether or not the metric is realizable at all. Rigidity gives uniqueness for a surface assumed to exist; this gives a canonical candidate for every metric, and that is what makes $F(g) = 0$ an operator on metrics rather than a property of surfaces. That reading has a Lorentzian antecedent: Bryan, Ivaki and Scheuer (arXiv:1906.02381, Theorem 3.4) characterise embeddability in $\mathbb R^{3,1}$ by the Codazzi condition on $\sqrt{\det\mathcal E}\,\mathcal E^{-1}$. The analysis of that operator (its linearisation, kernel, closed range, symbol and involutivity) is MA's (Theorems A–G), and its global theory on closed manifolds is MB's. The deformable rank-$\leq2$ complement is Sbrana (1909) and Cartan (1916), described through the Gauss parametrisation by Dajczer–Gromoll (1985); it is the degenerate branch $\det \mathbb M = 0$, where Theorem 11.4 is silent.

Note also that $\mathbb M$ **positive definite** is strictly stronger than $\det \mathbb M > 0$, and is the geometrically meaningful condition: $\mathbb M > 0$ iff all $k_ik_j > 0$ iff $K$ is definite iff the leaf is locally convex. $\det \mathbb M > 0$ alone permits signature $(-,-,+)$, and $\mathbb M$ can never be negative definite since $m_1m_2m_3 = (\det K)^2 > 0$.

**Remark 11.4c (a branch-free reformulation).** The sign in $\tilde K$ is avoidable. Set

$$\boxed{P \;:=\; \operatorname{adj}\mathbb M \;=\; \operatorname{adj}(\operatorname{adj}K) \;=\; (\det K)\,K.}$$

| property | |
|---|---|
| **polynomial in $\mathbb M$** | hence polynomial in the curvature — no sign, no root |
| **even** under $K\to-K$ | $\operatorname{adj}(\operatorname{adj}(-K)) = \operatorname{adj}(\operatorname{adj}K)$ |
| **regular** at $\det\mathbb M = 0$ | it **vanishes** there rather than blowing up |
| $P > 0 \iff K$ definite | checked on all eight sign patterns |

*That last line is the useful one: $(+,+,+)$ and $(-,-,-)$ give the **same**
positive $P$, which is correct — one surface, two orientations.*

**Proposition 11.4d (the equation, and equivalence).** *The Codazzi condition is
equivalent, on $\{\det\mathbb M > 0\}$, to*

$$2(\det\mathbb M)\,\mathrm{Cod}(P)_{abc} \;=\; (\nabla_a\det\mathbb M)P_{bc} - (\nabla_b\det\mathbb M)P_{ac},$$

*which is polynomial, sign-free and regular across the degenerate locus.*

*Proof.* With $\varphi = \sqrt{\det\mathbb M}$ and $P = \varphi\tilde K$, the
Codazzi product rule

$$\mathrm{Cod}(\varphi T)_{abc} = \varphi_aT_{bc} - \varphi_bT_{ac} + \varphi\,\mathrm{Cod}(T)_{abc}$$

together with $2\varphi\varphi_a = \nabla_a\det\mathbb M$ give

$$2(\det\mathbb M)\mathrm{Cod}(P) - (\nabla\det\mathbb M)\wedge P \;=\; 2\varphi^3\,\mathrm{Cod}(\tilde K),$$

and $\varphi^3 > 0$ wherever $\det\mathbb M > 0$. **Equivalent, not merely
implied.** $\square$

**Remark 11.4e (the reformulation covers the indefinite branch).** *Its domain is $\det\mathbb M > 0$, not
$\det K > 0$: $\mathrm{Sol}^3$ has $\mathbb M$ of signature $(+,-,-)$ with $\det\mathbb M = +1 > 0$, so the
reformulation covers the indefinite branch. Where $\det\mathbb M < 0$ the rewriting has $\varphi$ imaginary and no real
$\tilde K$ exists (Corollary 11.5).*

**Remark 11.4f (what it fixes, and the degenerate locus).** *The **discontinuity** is
removed: $P$ passes smoothly through $\det K = 0$. At the **degenerate locus** of a realizable metric, $\det\mathbb M = 0$
forces $\mathrm{rank}\,\mathbb M \le 1$, so $P = 0$ and both sides vanish; §91 reads the locus.* *(§91, `test_329`. Where $\mathrm{rank}\,\mathbb M = 2$, which no realizable metric reaches, $P \neq 0$ and the
equation is the first-order condition $d(\det\mathbb M) \parallel v^\flat$, $v$ spanning $\ker\mathbb M$; the example
$E_{ryy} = 24$ there.)*

**Remark 11.4g (attribution).** *The double-adjugate identity is **Thomas (1936), equation (9.3)**, and §10 of the
same paper clears the same square root the same way, by multiplying the Codazzi conditions by $[Q(B)]^{3/2}$, which is
$\varphi^3$. What Proposition 11.4d adds is the compact **tensor** equation. Thomas eliminates the unknown entirely and
lands on a resultant system he does not write out; the tensor equation has a principal symbol, computed at every
nondegenerate point in §88.*

**Remark 11.4h (the sign field is globally orientable).** *Thomas §9 and §11: the
algebraic signs can be chosen so that the second fundamental form is continuous on
a **simply connected** domain, uniquely determined by one choice at one point. And
§11 of that paper gives conditions that are **necessary and sufficient** for a
space of type $\ge3$ over a simply connected topological space. **$S^3$ is simply
connected**, so for a metric on $S^3$ with $\det\mathbb M \neq 0$ everywhere the criterion certifies **global**
realizability, not merely local immersion; such a metric has $\mathbb M > 0$ throughout, since the farthest point is
elliptic (Lemma 26a.1). On a leaf that crosses a seam it applies on each simply connected region of
$\{\det\mathbb M \neq 0\}$, and carrying it across the seam is row 68.*

**Corollary 11.5 (the existence gate).** $\det \mathbb M \geq 0$ is necessary for embeddability. Where $\det \mathbb M < 0$ no real $K$ exists and the metric is not realizable, pointwise, by algebra.

**Remark 11.6 (the gate and the criterion).** Corollary 11.5 is the Gauss gate; Codazzi is the second condition, $F(g) = 0$, and the two together decide realizability. Where a surface is exhibited by construction, $\det \mathbb M = (\det K)^2 \ge 0$ (Remark 11.4a), and $\det \mathbb M = 0$ marks the degenerate branch, which §91 reads.

*Pointer.* Gauss and Codazzi together are the flatness of the two chiral halves of the leaf's frame connection, and $F(g)$ is half their curvature difference (Theorem 38.1, Corollary 38.2).

---

## §12. The radial graph and its exact identity

**Definition 12.1.** A leaf is a *radial graph* over $S^3$ if it can be written
$$X(\hat n) \;=\; \big(1 + u(\hat n)\big)\,\hat n, \qquad \hat n \in S^3,$$
for a single scalar function $u$.

**Theorem 12.2 (exact induced metric).** The induced metric of the radial graph of Definition 12.1 is
$$g[u] \;=\; (1+u)^2\,\gamma \;+\; du\otimes du,$$
where $\gamma$ is the round metric on the unit $S^3$. This expression is **exact** — it terminates at quadratic order in $u$ and receives no higher corrections.

*Proof.* Differentiate $X = (1+u)\hat n$:
$$dX = du\,\hat n + (1+u)\,d\hat n.$$
Since $\hat n\cdot\hat n = 1$ we have $\hat n\cdot d\hat n = 0$, so the two terms are orthogonal, and $d\hat n\cdot d\hat n = \gamma$. Hence
$$dX\cdot dX = du^2 + (1+u)^2\gamma. \qquad \square$$

**Corollary 12.3 (the traceless part).** The second-order term $du\otimes du$ is **rank one**, being the outer product of a single covector with itself, with eigenvalues $(|\nabla u|^2,0,0)$. Subtracting the trace shifts every eigenvalue by the same amount, giving eigenvalues in the ratio $(2,-1,-1)$: **two of the three coincide, so the traceless part is degenerate** in the sense of having a repeated eigenvalue.

*Rank one and degenerate.* "Rank one" describes $du\otimes du$, which has two zero eigenvalues. "Degenerate" describes its traceless part, which has a **repeated** eigenvalue but full rank three — all three of $(2,-1,-1)$ are nonzero. Nothing has both properties; the degeneracy of the second is inherited from the rank of the first, and is not the same statement.

*The diagnostic and its chart-free partner.* The eigenvalue pattern is computed for the traceless part of a perturbation relative to the fixed background $\gamma$ in the $S^3$ radial chart, and a diffeomorphism changes the perturbation by a Lie derivative. As a positive test, exhibiting the $(2,-1,-1)$ pattern and concluding graph form, it is exact. The chart-free test that content lies outside conformal and gauge is a nonzero Cotton tensor, as for the Kerr leaf (Theorem 32.4).

Corollary 12.3 is the diagnostic used repeatedly below: a candidate perturbation whose traceless part has three *distinct* eigenvalues cannot be of radial-graph form in the radial chart; as a negative test it carries the chart condition of the scope note above.

---

## §13. The first-order boundary

**Definition 13.1.** Let $F$ denote the realizability map, taking a metric to its Gauss–Codazzi obstruction, and $DF_\gamma$ its linearisation at the round metric $\gamma$ on $S^3$.

**Theorem 13.2 (the boundary).** The most general first-order deformation of the round $S^3$ lying in $\ker DF_\gamma$ is

$$\ker DF_\gamma \;=\; \{\text{conformal}\} + \{\text{Lie}\},$$

i.e. conformal rescalings together with diffeomorphisms. The complement — the transverse-traceless sector — is excluded.

*(The sum is **not** direct: a conformal Killing field $\xi$ on $S^3$ has $\mathcal{L}_\xi\gamma \in \{f\gamma\}$, so the two summands intersect. The kernel is nevertheless exactly $\mathrm{TT}^\perp$.)*

**Proposition 13.2a (what the $\ell=1$ part of the kernel contains).** Because the sum is not direct, membership in it does not say which summand a direction lies in, and at $\ell = 1$ the question has a definite answer supplied by an invariant. On conformal directions $h = 2u\gamma$ the linearised scalar curvature is
$$\delta R \;=\; -4(\Delta + 3)\,u,$$
a diffeomorphism-invariant functional at this background, since $R$ is constant there. It annihilates exactly the profiles with $-\Delta u = 3u$, which are the first harmonics of $S^3$. Those are precisely the rigid translations of the leaf in $E^4$: translating the unit sphere by $\varepsilon$ along an axis gives the radial graph $u = \varepsilon f$ with $-\Delta f = 3f$, whose induced perturbation is $h = 2u\gamma$ exactly, and which is simultaneously Lie by Obata's identity $\nabla\nabla f = -f\gamma$ — the concrete reason the sum fails to be direct.

So $\delta R$ detects conformal directions modulo the Lie orbit: $2u\gamma$ lies in the Lie orbit if and only if $u$ is in the span of the first harmonics, if and only if $\delta R(2u\gamma) = 0$ (MA, Proposition 6.2). The flat-profile shell dipole is local, not a smooth modulus. In hyperspherical coordinates $\gamma = dr^2 + \sin^2 r\,\hat\gamma$, on the punctured region $0 < r < \pi$, the tensor $h = 2\lambda\cos\theta\,dr^2$ equals $2w\gamma + \mathcal L_\eta\gamma$ with $w = (\lambda + c\sin r)\cos\theta$ for any constant $c$; the $c\sin r$ member is a translation, and on the $\lambda$ member $\delta R = 4\lambda(2\cot^2 r - 1)\cos\theta$, which grows like $8\lambda\cos\theta/r^2$ at the poles. So $h$ is annihilated by $DF_\gamma$ on punctured shells, is not in the Lie orbit there, and does not extend to a smooth tensor on $S^3$. Kernel membership asserts realizability, not triviality.

**Theorem 13.3 (the TT multiplier).** On the transverse-traceless tower of $S^3$, with $h_n$ the eigenmodes,
$$DF(h_n) \;=\; -\,m(\lambda_n)\;\mathrm{Cod}(h_n), \qquad m(\lambda) = -\frac{\lambda+2}{2},$$
which is strictly signed on the entire spectrum: its zero sits at $\lambda^\ast = -2$, which is off-spectrum. Moreover $\mathrm{Cod}$ is injective on the TT sector, since a transverse-traceless Codazzi tensor would require $\lambda = -3$, also off-spectrum.

*The eigenmode form is the shadow of an operator identity.* On TT one has $\delta G = -\tfrac12\Delta h$ — from $\nabla^c\nabla_a h_{bc} = 3h_{ab}$, whence $\delta R_{ab} = 3h - \tfrac12\Delta h$ and $\delta R = 0$ — hence $\delta K = \tfrac12(-\Delta+4)h$, while the variation of the Codazzi operator through the connection contributes exactly $-\mathrm{Cod}(h)$ at $K_0 = \gamma$. Therefore
$$DF_\gamma\big|_{\mathrm{TT}} \;=\; \mathrm{Cod}\circ\frac{-\Delta+2}{2},$$
which reproduces $m(\lambda) = -(\lambda+2)/2$ on eigenmodes and is branch-robust: taking $K_0 = -\gamma$ flips both factors together. Injectivity is then immediate, since $(-\Delta+2)/2$ has eigenvalues $\geq 4$ on TT and $\mathrm{Cod}$ is injective there.

*The symbol statement, exactly.* For $\xi \neq 0$ and $H$ symmetric with $\mathrm{tr}\,H = 0$ and $\xi^aH_{ab} = 0$,
$$\Vert\sigma(\mathrm{Cod})(\xi)H\Vert^2 \;=\; 2|\xi|^2\Vert H\Vert^2$$
with equality, not merely a bound; the constant $\sqrt2$ is therefore a theorem and not a measured minimum. On the full symmetric space $\ker\sigma(\mathrm{Cod})(\xi) = \mathrm{span}\{\xi\otimes\xi\}$, one dimension. Since $\mathrm{tr}(\xi\otimes\xi) = |\xi|^2 \neq 0$, **either** trace-freeness **or** transversality removes that kernel on its own, so either alone suffices for injectivity; transversality is what upgrades injectivity to the isometric identity above, which fails on trace-free tensors that are not transverse.

*Consequence.* $\ker DF_\gamma$ contains no TT content at any wavelength. **The selection boundary is exactly the scalar/tensor divide**, and it is derived, not imposed.

**Corollary 13.4 (the mode taxonomy).** For deformations of the round leaf:

| sector | status |
|---|---|
| scalar | **native** — carried by the radial graph of §12 |
| vector | **gauge** intrinsically; appears in the lean, not the intrinsic geometry |
| tensor | **excluded** from the native sector at every wavelength |

**Remark 13.5 (scope of Theorem 13.2).** This is a statement about the tangent structure of the realizable set at the round leaf — a *first-order* statement. It says that TT content is excluded from the graph-carriable sector; tensor content is carried by the corrugation (§§17–20).

---

## §14. Exclusion: negative spatial curvature

**Theorem 14.1.** A homogeneous, isotropic leaf of negative spatial curvature is not realizable in $E^4$.

*Proof.* For the three homogeneous isotropic geometries of curvature radius $a$:

| geometry | $\det \mathbb M$ |
|---|---|
| closed, $S^3$ | $+1/a^6 > 0$ |
| flat, $E^3$ | $0$ |
| open, $H^3$ | $-1/a^6 < 0$ |

By Corollary 11.5 the open case admits no real $K$ and is excluded pointwise, by algebra. The closed case is the round sphere, which embeds as the umbilic surface with $K \propto g$. The flat case sits exactly on the boundary. $\square$

**Corollary 14.2 (kill condition).** A confirmed open universe falsifies the framework: negative spatial
curvature, which is $\Omega_k > 0$ in the standard sign convention $\Omega_k = -k/(a_0H_0)^2$ (Planck's).
The framework requires $\Omega_k \le 0$: a closed universe, with flat as the limiting case.

---

## §15. Exclusion: homogeneous anisotropy

*Structure of the argument.* The exclusion runs in **two stages**,
and the first disposes of a class the second never reaches. **Stage one:** the intrinsically
flat anisotropic types — Bianchi I among them — have vanishing intrinsic curvature, so the
Einstein endomorphism vanishes identically, $\det\mathbb M = 0$, and they sit on the
degenerate branch where Theorem 11.4 is silent. They are excluded not by the machinery below
but by flatness together with §16's compactness argument. **Stage two**, which is what
follows, treats the curved anisotropic types on the nondegenerate branch.

*Kantowski–Sachs.* The Bianchi classification does not exhaust the homogeneous anisotropic geometries.
**Kantowski–Sachs, $S^2\times\mathbb R$, is homogeneous, anisotropic, and not of Bianchi type**, and it is
realizable: the round cylinder $S^2(r)\times\mathbb R \subset E^3\times\mathbb R = E^4$ has $K = \mathrm{diag}(1/r,1/r,0)$ and
$\operatorname{adj}K = \mathrm{diag}(0,0,1/r^2) = \mathbb M$, with Codazzi satisfied and $\det\mathbb M = 0$. It is not a closed
leaf: **$S^2\times\mathbb R$ is not compact**, and Theorems 15.1 and 26a.2 are statements
about **closed** leaves. **The closed version is excluded:** $S^2\times S^1$ carries $K = \operatorname{diag}(1/r,1/r,0)$
everywhere, hence $\det\mathbb M = 0$ everywhere, while Theorem 26a.2 requires $\det\mathbb M > 0$ at the point farthest
from the origin. *Compact: excluded; non-compact: not a closed leaf.*

**Theorem 15.1.** An anisotropic homogeneous (Bianchi) leaf is not realizable.

*Proof, in two regimes.*

*(a) Every amplitude, non-perturbatively.* A homogeneous metric has a transitive isometry group, and $\mathbb M = -G$ is built from the metric, so its eigenvalues are constant on the leaf, and so is $\det\mathbb M$. There are three cases.
- $\det\mathbb M < 0$: no real $K$ exists (Corollary 11.5).
- $\det\mathbb M > 0$: Gauss has the unique solution $\pm\tilde K = \pm\sqrt{\det\mathbb M}\,\mathbb M^{-1}$ (Theorem 11.4), whose principal curvatures are functions of $\mathbb M$'s eigenvalues and so are constant. A realization would be an isoparametric hypersurface with $\det K \neq 0$, hence a round sphere by the Segre–Levi-Civita classification (stated as Theorem 26b.1). A round sphere is umbilic and carries no shear.
- $\det\mathbb M \equiv 0$ on the closed leaf: at the point farthest from the origin every principal curvature is at least $1/R$ (the elementary farthest-point argument, Lemma 26a.1), so $\det\mathbb M > 0$ there, a contradiction.

So an anisotropic homogeneous leaf on $S^3$ is not $C^2$-realizable at any amplitude, with no appeal to the first-order kernel or to a chart. *Scope:* of the curved Bianchi classes only IX lives on $S^3$. The others are not leaves of this topology and are treated by the atlas: the gate for VIII, Theorem 26a.2 for compactified I and VII$_0$, Proposition 27a.1 for VI$_0$ (Sol³).

*(a′) The same, by algebra alone.* [E4] A Bianchi IX leaf is a left-invariant metric on $SU(2)$. In a Milnor frame, with structure constants $\lambda_k\epsilon_{ijk}$ and every $\lambda_k > 0$, $\mathbb M$ is diagonal with constant entries, and so is $\tilde K$. For a constant diagonal $K$ the Codazzi residual is linear in the principal curvatures, and its three components form a system of rank 2 whose kernel is $\kappa_1 = \kappa_2 = \kappa_3$, except where one $\sqrt{\lambda_i}$ equals the sum of the other two. On that exceptional set $R = 0$ and $\det\mathbb M < 0$, so the first case of (a) has already excluded it. Everywhere with $\det\mathbb M > 0$, Codazzi therefore forces $\tilde K$ to be umbilic, $\mathbb M = \operatorname{adj}\tilde K$ to be a multiple of the identity, and $\lambda_1 = \lambda_2 = \lambda_3$: the round sphere. No classification theorem is used. `test_302`.

*(b) Small shear, at first order.* (a) now covers every amplitude; this is the independent first-order check. A small-anisotropy leaf is $\gamma + \varepsilon h$ with $h$ a constant-coefficient transverse-traceless tensor, i.e. the **homogeneous bottom rung of the TT tower**, at $\lambda = 6$ (test 67; the triplet's Laplacian eigenvalue is $-6$). By Theorem 13.3 its multiplier is $(\lambda+2)/2 = 4 \neq 0$, so it is excluded at first order by the kernel theorem directly.

Two regimes, two theorems, both in hand. $\square$

**Corollary 15.2 (one rule at all amplitudes).** The leaf's intrinsic geometry is conformal and shear-free relative to the round $S^3$. Theorem 15.1 and Theorem 13.2 are the same statement at finite and infinitesimal amplitude respectively.

*See also §52.*

---

## §52. Theorem 15.1(a′): the exceptional set is real — Holds (`test_303` P1, `test_302`)
The linear Codazzi system of Theorem 15.1(a′) has rank 2 off the set where one $\sqrt{\lambda_i}$ is the sum of the
other two, and on that set it has a non-umbilic solution. At $\lambda = (1,4,9)$, where $\sqrt9 = \sqrt1 + \sqrt4$,
$K = \mathrm{diag}(-2,1,0)$ satisfies all three Codazzi equations: a constant non-umbilic Codazzi tensor. The
$2\times2$ minors are $\pm$(Heron's product)$/4 \propto R$ (`test_302`). There $\mathbb M = \mathrm{diag}(12, 24, -36)$ and
$\det\mathbb M = -10368 = -8s^4t^4(s+t)^4$ at $(s,t) = (1,2)$, negative, so the first case of (a) excludes the set,
as Theorem 15.1(a′) states.

---

## §16. Exclusion: non-trivial topology

**Theorem 16.1 (elliptic point).** A compact hypersurface immersed in $E^4$ must possess a point at which all principal curvatures share a sign — a point of strictly positive sectional curvature.

*Proof sketch (Hartman–Nirenberg type).* Consider the point of the compact surface at maximal distance from an interior origin. The surface lies inside the sphere through that point, so its second fundamental form there is definite. $\square$

**Corollary 16.2.** A compact flat leaf — a three-torus or any flat quotient — is excluded: a flat manifold possesses no point of positive curvature.

**Theorem 16.3 (spherical quotients).** Non-trivial quotients $S^3/\Gamma$ are likewise excluded, by the rigidity of codimension-one immersions of the round sphere (do Carmo–Lima): the immersion is the standard one, which does not descend to a quotient.

**Corollary 16.4 (kill condition).** Detected non-trivial cosmic topology falsifies the framework.

*See also §53.*

---

## §17. Corrugations: what codimension one can carry

Theorem 13.2 excludes TT content from the *native* sector. Physical spacetimes carry tensor content — gravitational waves exist. The resolution is the following, and it requires no additional dimensions.

**Theorem 17.1 (Nash–Kuiper).** Let $(M^n, g)$ be a Riemannian manifold and $f: M \to \mathbb{R}^{n+1}$ a short immersion (one that decreases lengths). Then $f$ can be uniformly approximated by $C^1$ isometric immersions into $\mathbb{R}^{n+1}$.

**Corollary 17.2 (one normal direction always suffices).** A $C^{1,\alpha}$ corrugation realises the target metric in codimension one, **for $\alpha$ below the flexibility threshold** (see Remark 17.5a). **No configuration's tensor dressing can require a further spatial dimension.** Cartan–Janet's six dimensions (Proposition 11.3) constrains *smooth* isometric embedding; the dressing is not smooth, and for it the answer is different.

**Theorem 17.3 (the corrugation is isometric).** A Nash–Kuiper corrugation reproduces the target metric pointwise and exactly. The intrinsic geometry of the leaf therefore remains exactly the smooth geometry general relativity specifies. What is rough is the **second fundamental form** — an extrinsic quantity which the field equations never reference.

**Proposition 17.4 (the Gauss cancellation).** Under corrugation at wavenumber $N$ and **slope** amplitude $a$ (profile displacement $a/N$), the second fundamental form grows without bound as $\sim aN$, while the intrinsic curvature is unchanged. The Gauss equation (Theorem 11.1) is *quadratic* in $K$: the rough $O(aN)$ pieces cancel in the combination $K_{ac}K_{bd} - K_{ad}K_{bc}$, leaving exactly the smooth curvature the target demands. The metric is stretched by $a^2/2$, set by amplitude alone and independent of $N$.

**Corollary 17.5 (the division of labour).** Codimension one bites on the **smooth background**, which must be a radial graph in the sense of §12; the tensor dressing rides as a $C^{1,\alpha}$ corrugation and is never obstructed. All of the framework's selectivity lives in the background. *Under averaging, the dressing is the even part of the chiral curvature (Proposition 38.5).*

**Remark 17.5a (the regularity threshold, and why the division of labour needs it).** The exclusions of §16 rest on the split above. Corollary 16.2 rules out a compact flat leaf because a flat manifold has no point of positive curvature — an argument that runs in the $C^2$ category. Nash–Kuiper, in the $C^1$ category, permits an isometric embedding of the flat 3-torus in $E^4$: precisely the object §16 excludes. The two are consistent because they are statements in different categories, and each carries its category.

Quantitatively, Theorem 17.1 delivers $C^1$; the $C^{1,\alpha}$ refinement is due to Borisov and to Conti–De Lellis–Székelyhidi and holds **only below a threshold** in $\alpha$, above which rigidity returns and the $C^2$ exclusions apply. For $n = 3$ the flexible regime is $\alpha < 1/7$ (Cao–Hirsch–Inauen 2025, improving Borisov’s $1/13$; their $n=2$ threshold is $1/3$, coinciding with the Onsager exponent). Rigidity returns above $2/3$, and the conjectured sharp value is $1/2$. The corrugation slopes the framework requires sit far below any such bound, and the threshold is what separates §16's rigidity from §17's flexibility, so it belongs in the statement. The split also has a theorem form: on a closed three-manifold the zero set of $F$, which contains the realizable metrics, is closed with empty interior in the nondegenerate domain, so nowhere dense (MA Theorem D). That states as a theorem what the category argument shows, with no appeal to the $h$-principle.

*Why the whole leaf cannot be flexible.* [E4] Two facts of the measure close this.
- *The wall keeps every configuration smooth.* The measure carries only the modes below the wall (§34j, Route 2, as a limit of smooth walls), so every derivative of the leaf has finite variance and every configuration it carries is smooth. Convex integration needs infinitely many stages at unbounded frequency, which the wall excludes, so no configuration in the measure is a Nash–Kuiper immersion. $C^{1,\alpha}$ enters only as the coarse-grained limit of the corrugations: at fixed slope their effect on the averaged metric is set by the slope alone, while their curvature grows with frequency, the regime of §38.5's weak limit.
- *Only decaying content hides in corrugations.* Coarse-graining averages away content that decays, $p > 0$ (Theorem 18.2). Homogeneous or global content, such as a topology or a homogeneous shear, has $p = 0$: it cannot be a zero-mean corrugation (§18.4), so it belongs to the coarse-grained background, which is $C^2$ and obeys §§14–16 and §26a.


**Remark 17.6 (amplitudes are fixed by the tensor sector).** Corrugation amplitudes are fixed by general relativity's tensor sector with no free parameter. There is no adjustable budget.

---

## §18. The two conditions on admitted corrugations

Corollary 17.2 shows corrugations are never obstructed by dimension. They face exactly two conditions.

**Condition 18.1 (causal ceiling).** The corrugation slope must satisfy $|\nabla f| < 1$. This is the one hard wall: it is the statement that the leaf's tilt cannot reach the advance direction. It is also the reality condition of the continued tension (Remark 5.5), and it is the measure's regulator (§34j, Route 2 and Remark 34j.7).

**Theorem 18.2 (zero average).** Let a traceless perturbation have far field falling as $r^{-p}$. Coarse-graining over a ball of radius $L$, with $V \sim L^3$ and $dV \sim r^2dr$:

$$\langle h\rangle \;\sim\; \begin{cases} L^{-p}, & 0 < p < 3,\\[2pt] \ln(L)/L^3, & p = 3,\\[2pt] L^{-3}, & p > 3.\end{cases}$$

> *Notation.* **The exponent here is written $p$, not $n$**, the leaf dimension; both take the value 3, in
> unrelated senses. **$p$ is a far-field decay rate; $n$ is a dimension.**

In every case $\langle h\rangle \to 0$.

*Proof.* $\int^L r^{-p}\,r^2dr$ behaves as $L^{3-p}$ for $p<3$, as $\ln L$ at $p = 3$, and converges for $p > 3$; divide by $V \sim L^3$. $\square$

**Corollary 18.3 (bounded sources always pass).** Every bounded source has a multipole expansion whose leading far-field term decays with $p \geq 1$. By Theorem 18.2 its coarse-grained average vanishes. No per-object computation is required.

**Corollary 18.4 (the unique failure).** The only mode with $p = 0$ — neither decaying nor oscillating — is the homogeneous one, which is the Bianchi anisotropy of §15. **A bounded source cannot produce one**: a homogeneous transverse-traceless mode has no source, being a property of the global background.

**Corollary 18.5 (the trichotomy).**

| mode | mechanism | status |
|---|---|---|
| radiative | oscillates, zero-mean by construction | admitted |
| localised | decays, $\langle h\rangle \to 0$ by Theorem 18.2 | admitted |
| homogeneous | neither decays nor oscillates | **excluded** |

Observed structure is radiative or bounded, and passes by its nature. The excluded case is an order-one homogeneous shear, which is a stated kill condition.

---

## §19. Tensor content requires $\ell \geq 2$

**Theorem 19.1.** On $S^2$, the traceless symmetric tensor built from a scalar harmonic,
$$T_{ab}[Y_\ell] \;=\; \Big(\nabla_a\nabla_b - \tfrac12\gamma_{ab}\nabla^2\Big)Y_\ell,$$
vanishes **identically** for $\ell = 0$ and $\ell = 1$, and is non-vanishing for $\ell \geq 2$.

*Proof.* Direct computation on the unit sphere. For $\ell = 0$, $Y$ is constant and both terms vanish. For $\ell = 1$, $Y = \cos\theta$ gives $\nabla_\theta\nabla_\theta Y = -\cos\theta$ and $\nabla^2 Y = -2\cos\theta$, so $T_{\theta\theta} = -\cos\theta + \cos\theta = 0$; the remaining components follow by tracelessness and axisymmetry. From $\ell = 2$ the two terms do not cancel. $\square$

**Corollary 19.2 (the eigenvalue).** The combination controlling tensor content is
$$\Lambda - 2 \;=\; \ell(\ell+1) - 2 \;=\; (\ell-1)(\ell+2),$$
which vanishes at $\ell = 1$ — and **only** at $\ell = 1$ among the multipole indices. At $\ell = 0$ it equals $-2$, not zero. The quantity that vanishes at both is the squared norm of the tensor itself, which carries an extra factor of $\Lambda$:
$$\big\|T_{ab}[Y_\ell]\big\|^2 \;\propto\; \Lambda(\Lambda-2) \;=\; \ell(\ell+1)\big(\ell(\ell+1)-2\big),$$
zero at $\ell = 0$ through $\Lambda$, zero at $\ell = 1$ through $\Lambda - 2$, positive from $\ell = 2$. (Verified by symbolic integration: the ratio is $12$ at $\ell = 2$ and $60$ at $\ell = 3$.)

Any quantity measuring the traceless-tensor content of an angular perturbation must therefore carry $\Lambda(\Lambda-2)$ — or the factor $(\Lambda-2)$ alone if it separately carries a gradient, which independently annihilates $\ell = 0$. The Codazzi residual of §24 is of the second kind: its two zeros sit in different factors. *($\Lambda - 2$ vanishes only at $\ell = 1$; at $\ell = 0$ it is $-2$.)*

**Corollary 19.3 (multipole counting).** A configuration whose entire angular structure is $\ell \leq 1$ carries **no** tensor content. The budgets do not overlap; this is a counting statement, not a bound.

---

## §20. Condition (B) summary

*Reach.* On $S^3$ the all-orders statement below holds on all of $\mathcal U$, the metrics with $\det\mathbb M > 0$ everywhere (MB Theorems 3.5–3.6). On the convex cone
the finite-amplitude result is the mathematics paper's Theorem C: realization for any $C^{k,\alpha}$ metric with $\mathbb M > 0$ and
$F(g) = 0$, via the fundamental theorem of hypersurfaces together with the Hadamard–van Heijenoort–Sacksteder–do
Carmo–Lima circle. Where that theorem applies it is the statement to cite.

**The convex cone, stated exactly.** Theorem C holds on $\mathbb M > 0$, the condition that all three principal
curvatures share a sign. A leaf containing a Schwarzschild exterior bends the other way somewhere —
$\kappa_{\rm mer} < 0$, and the corpus's own degree tests run to $\min\kappa_{\rm mer} = -23$ — so such a leaf lies
on the indefinite branch.

**On the indefinite branch the criterion decides.** Leaves with horizons lie in the region $\det\mathbb M > 0$ with
$\mathbb M$ indefinite: the nondegenerate branch, so $\tilde K$ is defined and Gauss holds by construction. There
realizability is decided by the criterion $F(g) = 0$ itself, the second tier of §27a, with $\mathrm{Sol}^3$ the
worked example. The defining criterion covers the convex and the indefinite branch alike.

A leaf passes condition (B) iff its smooth background is realizable: on $S^3$ a metric in $\mathcal U$ is realizable iff $F(g) = 0$, and its realization is then a strictly convex radial graph, at every order (MB Theorems 3.5–3.6); near the round leaf this is the radial-graph sector of §12. The background must also satisfy Theorems 13.2 and 15.1 and the exclusions of §§14–16, and its tensor dressing must satisfy Condition 18.1 and Theorem 18.2. By Corollary 17.2 the dressing never requires a further dimension.

---

## §34. The boundary is not an artefact of three dimensions

**Theorem 34.1.** The first-order boundary of Theorem 13.2 is dimension-general: for the round $S^n$ with $n \geq 3$, the most general first-order deformation lying in $\ker DF$ is conformal $+$ Lie (not a direct sum, Theorem 13.2), and the transverse-traceless sector is excluded.

**Proposition 34.2.** The exclusion mechanism *sharpens* with dimension. At $n = 3$ the case is marginal — three dimensions is the most permissive — and the obstruction becomes more decisive as $n$ increases.

**Remark 34.3 (scope).** Theorem 34.1 is a first-order statement, exactly as Remark 13.5. Second-order corrugations remain admitted at every $n$ and require no additional dimensions, since Corollary 17.2 holds in every codimension-one setting. The dimension-generality therefore concerns *where the smooth background may live*; the dressing never needs more room.

**Remark 34.2a (why $n=3$, and how this squares with Thomas).** *Proposition 34.2 and the classical literature appear to point
in opposite directions, and reconciling them says what this framework is.*

**Count the Gauss system.** A Riemannian $n$-manifold has $n^2(n^2-1)/12$
independent curvature components against $n(n+1)/2$ components of $K$, and

$$\frac{n^2(n^2-1)}{12} - \frac{n(n+1)}{2} \;=\; \frac{n(n-3)(n+1)(n+2)}{12},$$

**which vanishes if and only if $n = 3$.**

| $n$ | curvature components | $K$ components | Gauss is |
|---|---|---|---|
| **3** | **6** | **6** | **SQUARE** |
| 4 | 20 | 10 | overdetermined by 10 |
| 5 | 50 | 15 | overdetermined by 35 |
| 6 | 105 | 21 | overdetermined by 84 |

> **$n = 3$ is the unique dimension in which the Gauss equation is square, and that is why it can be solved for $K$ at all.**

**And that reconciles the two statements.** *Thomas (§6) shows that at
$\operatorname{rank}b \ge 4$ the **Codazzi** equations follow from Gauss, so above
$n=3$ the Codazzi condition has no independent content. Proposition 34.2 says the
**exclusion** sharpens with dimension. **Both are true and they are the same
fact:***

| | |
|---|---|
| $n = 3$ | Gauss is **square**, so it solves for $K$ and **does not obstruct**; the obstruction moves to **Codazzi**, which is where §11 and §13 live |
| $n \ge 4$ | Gauss is **overdetermined**, so **Gauss itself is the obstruction**, sharpening as $n$ grows — and Codazzi becomes redundant |

**So the criterion has content at $n=3$ precisely because Gauss does not obstruct
there.**

**Remark 34.2b (where the classical programmes stop).** *Every classical treatment
of local realizability in codimension one requires more than three dimensions:
**Thomas** needs $\operatorname{rank}b\ge4$, which at $n=3$ is impossible since the
rank is at most $3$; **Vilms** needs $n\ge5$, because Chow's theorem requires
$\dim V \ge 5$; **Cartan** and **Dajczer–Jimenez–Vlachos** need $n\ge5$, with $n=4$
open. And $\dim\Lambda^2V = \binom n2$ equals $n$ only at $n=3$, which is why the
bivector methods degenerate there.*

> **The criterion has content precisely in the dimension where the classical
> machinery does not reach — and the statement must be made in that direction.
> $\operatorname{rank}\ge4$ makes Codazzi REDUNDANT, not the criterion
> UNSTATABLE.**

**Remark 34.4 (why it is recorded).** The physical leaf is three-dimensional. Theorem 34.1 shows that the selection filter is a feature of codimension-one embedding in every dimension, not a coincidence of $n = 3$. What is special to $n = 3$ is recorded where it arises: the Gauss equation is square only at $n = 3$, so it solves for $K$ (Remark 34.2a), $\dim\Lambda^2V = n$ only at $n = 3$ (Remark 34.2b), the conformal Fisher ladder's $d^2/(d+1) = (d/2)^2$ only at $d = 3$ (§71), and the advance is a pure change of scale only in $E^4$ (§94).

---

# Part 5 — The shell family and the canal tie

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 99 | the Szekeres leaf: the chart flow is purely $\ell = 1$, so Szekeres carries no tensor content and embeds smoothly; the lapse split | derived | — |
| 100 | the canal tie's angular half: the lapse's angular part is $\ell \le 1$ at first order on every base | derived | the shell multiplier |
| 101 | second order at $\ell = 1$: pure $\ell = 2$ residual, removed by the drift with a double root on every base, or by the tilt | derived | — |
| 139 | the swept-sphere family: radial coefficient $H^2 + (\alpha + \Phi\,b\cdot\hat n)^2$ | derived | — |
| 152 | intrinsically round shells: not extrinsically round in general (the family $X_\omega$, rigid on the convex branch); umbilic in the drifting Möbius chart iff $T_{AB}[\Psi] = 0$, MA Prop 7.4's swept spheres (MA's open problem 2 answered) | derived | explicit embedding + MA Thm A(3); the Lagrange cancellation $(\tilde K_{AB})^{\rm tf} = -\Psi^3T_{AB}[\Psi]/(\mathcal N^4\Phi^2\sqrt{\det\mathbb M})$ |

## §21. Quasi-spherical Szekeres and the Möbius chart

**Definition 21.1.** The quasi-spherical Szekeres constant-$\tau$ slice has metric
$$g \;=\; a^2\,dr^2 \;+\; \frac{\Phi(r)^2}{E^2}\big(dp^2 + dq^2\big),$$
$$E \;=\; \frac{(p-P)^2 + (q-Q)^2 + S^2}{2S},$$
with the Möbius (stereographic chart) data $P(r), Q(r), S(r)$, and lapse $a = H/\sqrt{1-k}$, $H = \Phi' - \Phi E'/E$.

**Definition 21.2 (direction cosines).**
$$n_1 = \frac{p-P}{E}, \qquad n_2 = \frac{q-Q}{E}, \qquad n_3 = 1 - \frac{S}{E}.$$

*Check, for general $S$.* Write $u = (p-P)/S$, $v = (q-Q)/S$, so that $E = S\tilde E$ with $\tilde E = (u^2+v^2+1)/2$. Then $n_1 = u/\tilde E$, $n_2 = v/\tilde E$, $n_3 = 1 - 1/\tilde E$, and
$$n_1^2+n_2^2+n_3^2 = \frac{u^2+v^2}{\tilde E^2} + 1 - \frac{2}{\tilde E} + \frac{1}{\tilde E^2} = \frac{(u^2+v^2)+1}{\tilde E^2} + 1 - \frac{2}{\tilde E} = \frac{2\tilde E}{\tilde E^2} + 1 - \frac{2}{\tilde E} = 1. \qquad \square$$

*(The factors of $S$ matter. The unit-norm condition holds for all $S$ only with the normalisation above; a version carrying an extra $S$ in the denominators is unit only at $S=1$ and cannot be read as a set of direction cosines.)*

**Theorem 21.3 (the chart-flow split).** Exactly,
$$\frac{E'}{E} \;=\; -\,\vec W\cdot\hat n, \qquad \vec W \;=\; \Big(\frac{P'}{S},\;\frac{Q'}{S},\;\frac{S'}{S}\Big).$$

*Proof.* Differentiating Definition 21.1,
$$E' = \frac{-(p-P)P' - (q-Q)Q' + SS'}{S} - \frac{S'E}{S},$$
so
$$\frac{E'}{E} = \frac{-(p-P)P' - (q-Q)Q' + SS'}{SE} - \frac{S'}{S}.$$
By Definition 21.2, $(p-P)/E = n_1$ and $(q-Q)/E = n_2$, so the first two terms are $-(P'/S)n_1 - (Q'/S)n_2$. For the third, $n_3 = 1 - S/E$ gives $S/E = 1-n_3$, hence $S'/E = (S'/S)(1-n_3)$, and
$$\frac{E'}{E} = -\frac{P'}{S}n_1 - \frac{Q'}{S}n_2 + \frac{S'}{S}(1-n_3) - \frac{S'}{S} = -\frac{P'}{S}n_1 - \frac{Q'}{S}n_2 - \frac{S'}{S}n_3. \qquad \square$$

**Corollary 21.4 (the chart drift dipole).** The Möbius chart flow is **purely $\ell = 1$** — there is no $\ell = 0$ part and no higher multipole — and its dipole is $\vec W = (P'/S,\,Q'/S,\,S'/S)$.

**Corollary 21.5 (Szekeres carries no tensor content).** By Corollary 21.4 the Szekeres angular budget is $\ell \leq 1$; by Corollary 19.3 tensor content requires $\ell \geq 2$. The budgets do not overlap, so the Szekeres leaf carries no TT content and embeds smoothly, with no corrugation.

*Three senses of "tensor content".* **(a)** the TT sector of symmetric 2-tensors on $S^3$ (§13); **(b)** traceless symmetric harmonics on $S^2$ (§19); **(c)** gravitational radiation, the magnetic Weyl tensor. Corollary 21.4 gives (b). The embedding gives the whole three-metric directly: Szekeres is swept by round 2-spheres, and every such metric is realized (§90; MA Proposition 7.4, Corollary 7.5), so the full leaf is a smooth hypersurface carrying no corrugation. In sense (c) these are the classical silent universes, with vanishing magnetic Weyl tensor and no gravitational radiation.

**Corollary 21.6 (the lapse split).** $H = \Phi' - \Phi E'/E$ has $\ell = 0$ part $\Phi'$ and $\ell = 1$ part $\Phi\,(\vec W\cdot\hat n)$, with no other multipole present.

---

## §22. The canal tie

**Theorem 22.1 (the canal tie).** On the quasi-spherical Szekeres shell family, the Codazzi equation holds **if** the lapse's $\ell=1$ angular part equals $\Phi$ times the chart drift dipole,
$$H\big|_{\ell=1} \;=\; \Phi\,\big(\vec W\cdot\hat n\big),$$
and conversely it forces the lapse's angular part to be $\ell = 1$ (the angular half). It does not force the amplitude: a tilt of the shells' 3-planes realizes an $\ell = 1$ radial coefficient with no chart drift (§90; MA Corollary 7.5).



*The statement is about a larger family than Szekeres.* Within the quasi-spherical Szekeres class the right-hand side holds **identically**: Corollary 21.6 shows $H = \Phi' - \Phi E'/E$ has $\ell=1$ part exactly $\Phi(\vec W\cdot\hat n)$, as a consequence of Theorem 21.3. Read as a condition on Szekeres data the theorem would therefore be vacuous. Its content is a constraint on the **general lapse family** over a spherically symmetric shell family — which is what §24 computes — and Corollary 21.6 then records that Szekeres sits on the tie automatically.

*Scope.* The **angular** half, that the lapse's angular part is $\ell = 1$, holds on every base of the positive branch (Corollaries 24.3 and 24.4a). The **amplitude** is free: a rigid sphere in $E^4$ can tilt its 3-plane as well as translate. The tilt adds $\Phi\,b\cdot\hat n$ to the out-of-plane normal speed with no chart drift, and the resulting metrics are realizable on the convex branch, axisymmetric ones included. The angular half and Corollary 21.6's identity, the definition of the in-plane normal speed, hold.

The proof occupies §§23–24: §23 gives the rigid-motion argument in the axisymmetric case, where a rigid motion of a shell is a translation of its centre or a tilt of its 3-plane, and §24 establishes the **angular half** in general by computing the per-multipole response in closed form. See Corollary 24.4 for what each supplies and what remains.

---

## §23. Derivation I — the Möbius decomposition (axisymmetric)

**Proposition 23.1.** For axisymmetric chart data ($Q' = S' = 0$), a translation of the shell's centre that matches the stereographic label flow carries exactly the radial shadow $\Phi P'$ at $\ell = 1$ (with $S$ constant the labels are scaled so that $S = 1$; otherwise read $P'/S$ for $P'$, as in Definition 21.2). A rigid motion of the shell in $E^4$ can also tilt its 3-plane toward its normal; the tilt has no tangential shadow, so the chart flow does not fix it, and it changes the out-of-plane normal speed by $\Phi\,b\cdot\hat n$ (§90). The tie holds on the hypersurfaces whose shells do not tilt.

*Proof.* The flow of the stereographic chart decomposes as
$$\partial_u\hat n \;=\; \mathrm{grad}(n_x) \;-\; \hat y\times\hat n,$$
with $u$ the label flow's parameter along $r$,
a conformal translation plus a rotation.

The rotation piece is cancelled by the shell spin: the moving frame carries an angular velocity $(Q'/S,\,-P'/S,\,0)$, which is precisely the rotation generated by the chart flow.

The conformal piece cannot be cancelled by any rotation within the shell's 3-plane. Its tangential shadow is matched by a translation of the shell's centre, which forces
$$c' \;=\; \Phi\,P',$$
where $c(r)$ is the centre displacement. The same translation has a *radial* shadow, and that shadow is exactly $\Phi P'$ at $\ell = 1$. A tilt of the 3-plane toward its normal has no tangential shadow, so the label flow leaves it free, and its radial shadow is also $\ell = 1$ (§90.2; `test_328` P6). With no tilt, $H|_{\ell=1} = \Phi P'$, the tie for axisymmetric data. $\square$

---

## §24. Derivation II — the per-multipole response (general)

This section proves the angular half of Theorem 22.1 on a general base (the $\ell = 1$ amplitude is free, §22 and §90) and, as a by-product, establishes the exclusion of all higher multipoles.

### 24.1 Setup

Let the base be any spherically symmetric three-metric
$$g_0 \;=\; A(r)^2dr^2 \;+\; \Phi(r)^2\big(d\theta^2 + \sin^2\!\theta\,d\phi^2\big),$$
with $A,\Phi > 0$, admitting a codimension-one embedding. Perturb the lapse by a pure multipole,
$$A \;\longmapsto\; A\big(1+\varepsilon Y(\theta)\big), \qquad \nabla^2_{S^2}Y = -\Lambda Y, \quad \Lambda = \ell(\ell+1).$$

### 24.2 Background curvature operator

Write the two independent sectional curvatures
$$Q \;\equiv\; K_{\theta\phi} \;=\; \frac{A^2-\Phi'^2}{A^2\Phi^2}, \qquad P \;\equiv\; K_{r\theta} = K_{r\phi} \;=\; \frac{A'\Phi' - A\Phi''}{A^3\Phi}.$$

In three dimensions the Einstein tensor of a diagonal metric is minus the complementary sectional curvature in each slot, so $-G = \mathrm{diag}(Q,P,P)$ in the orthonormal frame, and since $\mathbb M = g^{-1}(-G)$ is mixed $(1,1)$ and diagonal,
$$\mathbb M_0 \;=\; \mathrm{diag}(Q,\,P,\,P).$$

*Round-sphere check.* $A=1$, $\Phi=\sin r$: $Q = (1-\cos^2r)/\sin^2r = 1$, $P = \sin r/\sin r = 1$, so $\mathbb M_0 = \mathbb{1}$ — the umbilic case.

*LTB.* $A = \Phi'/\sqrt{1-k}$ gives $\Phi'/A = \sqrt{1-k}$, hence $Q = k/\Phi^2$ and $P = k'/(2\Phi'\Phi)$.

### 24.3 Background second fundamental form

By Theorem 11.4, $\det \mathbb M_0 = QP^2$ and $\sqrt{\det \mathbb M_0} = P\sqrt Q$, so
$$K_0 \;=\; \mathrm{diag}\Big(\frac{P}{\sqrt Q},\;\sqrt Q,\;\sqrt Q\Big)$$
in orthonormal-frame components. §§24.5–24.6 use the coordinate $(0,2)$ form, $(K_0)_{ab} = \mathrm{diag}(A^2P/\sqrt Q,\;\Phi^2\sqrt Q,\;\Phi^2\sin^2\theta\,\sqrt Q)$, as §24.4a states. Codazzi holds on the background by spherical symmetry.

### 24.4 The perturbed curvature operator

With $g_1 = \mathrm{diag}(2A^2Y,0,0)$, the $O(\varepsilon)$ part of $\mathbb M$ has exactly five nonzero components:

$$\mathbb M_1{}^r{}_r = \frac{2Y\Phi'^2}{A^2\Phi^2}, \qquad \mathbb M_1{}^r{}_\theta = -\frac{\Phi'\,\partial_\theta Y}{A^2\Phi}, \qquad \mathbb M_1{}^\theta{}_r = -\frac{\Phi'\,\partial_\theta Y}{\Phi^3},$$

$$\mathbb M_1{}^\theta{}_\theta = -\frac{\partial_\theta Y}{\Phi^2\tan\theta} + \frac{2Y\Phi''}{A^2\Phi} - \frac{2YA'\Phi'}{A^3\Phi}, \qquad \mathbb M_1{}^\phi{}_\phi = -\frac{\partial_\theta^2Y}{\Phi^2} + \frac{2Y\Phi''}{A^2\Phi} - \frac{2YA'\Phi'}{A^3\Phi}.$$

Two features govern everything that follows. The **off-diagonal** components are generated purely by $\partial_\theta Y$: the perturbation is not spherically symmetric, so $\mathbb M$ acquires mixed radial–angular structure. And the **angular Laplacian** enters only through $\mathbb M_1{}^\theta{}_\theta + \mathbb M_1{}^\phi{}_\phi$, whose angular part is $-(\partial_\theta^2Y + \cot\theta\,\partial_\theta Y)/\Phi^2 = -\nabla^2Y/\Phi^2 = \Lambda Y/\Phi^2$. That is the sole channel by which $\ell$ reaches the residual, which is why the answer depends on $\ell$ only through $\Lambda$.

### 24.5 Linearising $K$

With $\mathbb M = \mathbb M_0 + \varepsilon \mathbb M_1$,
$$\det \mathbb M = \det \mathbb M_0\big(1+\varepsilon\,\mathrm{tr}(\mathbb M_0^{-1}\mathbb M_1)\big), \qquad \mathbb M^{-1} = \mathbb M_0^{-1} - \varepsilon \mathbb M_0^{-1}\mathbb M_1\mathbb M_0^{-1},$$
so from Theorem 11.4,
$$K_1 \;=\; \sqrt{\det \mathbb M_0}\,\Big[g_1\mathbb M_0^{-1} + \tfrac12\mathrm{tr}\big(\mathbb M_0^{-1}\mathbb M_1\big)g_0\mathbb M_0^{-1} - g_0\mathbb M_0^{-1}\mathbb M_1\mathbb M_0^{-1}\Big].$$

### 24.6 The Codazzi residual

Linearising Theorem 11.2 with **both** connection contributions retained,
$$C^{(1)}_{abc} = \partial_aK_1{}_{bc} - \partial_bK_1{}_{ac} - \Gamma^{(0)d}{}_{ab}K_1{}_{dc} - \Gamma^{(0)d}{}_{ac}K_1{}_{bd} + \Gamma^{(0)d}{}_{ba}K_1{}_{dc} + \Gamma^{(0)d}{}_{bc}K_1{}_{ad}$$
$$\qquad\qquad - \Gamma^{(1)d}{}_{ab}K_0{}_{dc} - \Gamma^{(1)d}{}_{ac}K_0{}_{bd} + \Gamma^{(1)d}{}_{ba}K_0{}_{dc} + \Gamma^{(1)d}{}_{bc}K_0{}_{ad}.$$

Substituting $\partial_\theta^2Y = -\Lambda Y - \cot\theta\,\partial_\theta Y$ throughout and evaluating the $(r,\theta,r)$ component gives
$$C_{r\theta r} \;=\; \frac{(\Lambda-2)\,A^7\Phi\,\partial_\theta Y}{2\big(A^3\Phi'' - A^2A'\Phi' - A\Phi'^2\Phi'' + A'\Phi'^3\big)}\,\sqrt{\mathcal D},$$
$$\mathcal D = \frac{(A'^2-\Phi''^2)A^2\Phi'^2 + A^4\Phi''^2 - 2A^3A'\Phi'\Phi'' + 2AA'\Phi'^3\Phi'' - A'^2\Phi'^4}{A^8\Phi^4}.$$

### 24.7 The collapse

Both expressions factor.

**Denominator.**
$$A^3\Phi'' - A^2A'\Phi' - A\Phi'^2\Phi'' + A'\Phi'^3 = A^2\big(A\Phi''-A'\Phi'\big) - \Phi'^2\big(A\Phi''-A'\Phi'\big) = \big(A^2-\Phi'^2\big)\big(A\Phi''-A'\Phi'\big).$$
By §24.2, $A^2-\Phi'^2 = QA^2\Phi^2$ and $A\Phi''-A'\Phi' = -PA^3\Phi$, so the denominator equals $-QP\,A^5\Phi^3$.

**Square root.** Group the numerator of $\mathcal D$:
$$\underbrace{A^4\Phi''^2 - 2A^3A'\Phi'\Phi'' + A^2A'^2\Phi'^2}_{A^2(A\Phi''-A'\Phi')^2} \;\underbrace{-\,A^2\Phi''^2\Phi'^2 + 2AA'\Phi'^3\Phi'' - A'^2\Phi'^4}_{-\Phi'^2(A\Phi''-A'\Phi')^2} \;=\; \big(A\Phi''-A'\Phi'\big)^2\big(A^2-\Phi'^2\big),$$
hence
$$\sqrt{\mathcal D} = \frac{|A\Phi''-A'\Phi'|\,\sqrt{A^2-\Phi'^2}}{A^4\Phi^2} = |P|\sqrt Q.$$

**Assembling** (positive branch):
$$C_{r\theta r} = \frac{(\Lambda-2)A^7\Phi\,\partial_\theta Y}{2(-QPA^5\Phi^3)}\cdot P\sqrt Q = -\frac{(\Lambda-2)A^2\,\partial_\theta Y}{2\sqrt Q\,\Phi^2},$$
and with $\sqrt Q = \sqrt{A^2-\Phi'^2}/(A\Phi)$:

$$\boxed{\;C_{r\theta r} \;=\; -\,\frac{\Lambda-2}{2}\;\frac{A^3}{\Phi\sqrt{A^2-\Phi'^2}}\;\partial_\theta Y\;}$$

### 24.8 Consequences

**Corollary 24.1 (the multiplier).** $m(\ell) \propto \Lambda - 2 = (\ell-1)(\ell+2)$. The entire $\ell$-dependence factorises into $(\Lambda-2)$, which contains no reference to $A$ or $\Phi$: **the multiplier's $\ell$-structure is background-independent.**

**Corollary 24.2 (the kernel — two mechanisms, kept apart).** The **multiplier** vanishes iff $\ell = 1$: the other root of $(\ell-1)(\ell+2)$ is $\ell = -2$, not a multipole index. The **residual** vanishes on $\{\ell = 0, 1\}$, since it carries an overall $\partial_\theta Y$ which annihilates $\ell = 0$ independently of the multiplier — a constant rescaling of $A$ is another spherically symmetric metric, hence Codazzi by symmetry, and the multiplier there is $-2 \neq 0$. Both statements hold on every base.

**Corollary 24.3 (exclusion of higher multipoles).** $m(\ell) \neq 0$ for all $\ell \geq 2$, on every base.

**Corollary 24.4 (what §24 establishes).** The $\ell\geq2$ sector is excluded by Corollary 24.3, so no higher multipole may appear in the lapse. The $\ell=1$ sector is annihilated at first order by Corollary 24.2; at second order the drift's double root and the tilt each realize it (Corollary 24.4b, §90). The $\ell=0$ sector contributes nothing because $\partial_\theta Y_0 = 0$.

Together these establish the **angular half** of Theorem 22.1: the lapse's angular part is $\ell = 1$. Its amplitude is free. The drift and the tilt each realize the $\ell = 1$ direction, independently (§90, MA Corollary 7.5), and a first-order computation that annihilates the whole $\ell = 1$ sector could not select one.

**Corollary 24.4b (second order at $\ell=1$).** Holding the $\ell=1$ lapse deformation pure to second order, the residual first appears at $O(\varepsilon^2)$ and its angular content is **pure $\ell = 2$**: the mechanism is $(\ell{=}1)\times(\ell{=}1) \to \ell{=}0 \oplus \ell{=}2$ with the $\ell=0$ part annihilated by the gradient prefactor. The obstruction is removable by two inequivalent routes: a second-order $\ell=2$ correction to the lapse with no drift, or a first-order shell-centre drift. Within the drift class the removal occurs at
$$\beta_{\mathrm{pred}} \;=\; -\,\frac{\Phi A^2\lambda}{\Phi'},$$
obtained by matching the drift's induced lapse modulation to the lapse amplitude, and reducing to $-\tan r$ on the round base — the value the exact drifting-centre canal surface of §23 carries. Writing $\beta = s\,\beta_{\mathrm{pred}}$, each component is exactly quadratic in $s$, quadratic dependence being forced by order counting since the drift is first-order data entering a second-order residual.

The multiplicity. With the drift's own functions, $\beta(r) = s\,\beta_{\mathrm{pred}}(r)$ and $\mu(r) = \mu_{\mathrm{pred}}(r)$, every family, the $\mathfrak D\,T_{ab}$ family included, has a **double** root at $s = 1$ on every base: $F(g(s)) = -\varepsilon^2(1 - s)^2\,DF_{g_0}\big(A^4\alpha^{-2}\cos^2\theta\,dr^2\big) + O(\varepsilon^3)$ for every shell metric $A^2dr^2 + \Phi^2\hat\gamma$ on the positive branch with $\Phi' \neq 0$ (MA Theorem 7.7), so the removal is tangential on every base (`test_340`; §93.2). Here $g(s)$ is MA Theorem 7.7's family, $g_{rr} = A^2(1 + 2\varepsilon\cos\theta) + \varepsilon^2\mu$ and $g_{r\theta} = \varepsilon\beta\sin\theta$ with the shells unchanged, $\mu_{\rm pred} = A^4/\Phi'^2$, and $\alpha = \sqrt{A^2 - \Phi'^2}$ (§90.1). The three families vanish simultaneously at $s = 1$ and nowhere else. With $\beta$ and $\mu$ frozen at $r_0$ the $\mathfrak D$ family shows a simple root and a base-dependent second root, because freezing drops $\beta'$, which only that family sees. On the round base $\mathfrak D \equiv 0$ and the third family is absent.

*Scope.* Every shell base of the positive branch with $\Phi' \neq 0$ (MA Theorem 7.7), checked on three disjoint non-round bases across eight base–radius pairs and three angular points (`test_340`). Second-order terms depending on $r$ alone never obstruct, being spherically symmetric and hence Codazzi at all orders; this is checked directly, the whole quadratic being unchanged when the $O(\varepsilon^2)$ lapse companion is rescaled or set to zero. The drift matching degenerates at $\Phi' = 0$. Across classes, second order rigidifies the extension without selecting it, and the $\ell = 1$ amplitude is free (§90). The two removal routes are the two rigid motions of a sphere in $E^4$: route 1, the second-order $\ell = 2$ correction with no drift, is the tilt (§90.3), and route 2 is the drift.

*Two further scope conditions.* (i) §24.6 computes a single component; $C_{r\theta r} = 0$ does not by itself give $C = 0$, so the kernel direction needs the full residual. On the **round** base that computation is complete — the remaining components are $C_{\theta\phi\phi} = -\tfrac{\Lambda-2}{2}\sin^2\!\theta\,\partial_\theta Y$ and $C_{r\theta\theta} = C_{r\phi\phi} = 0$ identically, giving covariantly
$$C_{rar} = -\frac{\Lambda-2}{2}\frac{\partial_a Y}{\sin^2 r}, \qquad C_{abc} = -\frac{\Lambda-2}{2}\big(\hat\gamma_{bc}\partial_a Y - \hat\gamma_{ac}\partial_b Y\big), \qquad C_{rab} = 0,$$
so the iff closes there. On a general base the three extra components are computed in §24.4a, and the iff closes there too (Corollary 24.4a). (ii) The closure is local, on $\{0 < r < \pi\}$ for the round base and $\{\Phi > 0\}$ in general: where the shell foliation degenerates, a non-constant $Y(\theta)$ is not smooth. $\square$

**Corollary 24.5 (why the kernel is where it is).** By Corollary 19.2, $(\Lambda-2)$ is the traceless-tensor harmonic eigenvalue on $S^2$. The Codazzi residual of a lapse perturbation therefore *measures the traceless-tensor content of the angular perturbation*, and vanishes at $\ell \leq 1$ because there is none to measure. This is why Corollary 24.2 is background-independent, and why the rigid-motion reading of §23 is correct: an infinitesimal $\ell=1$ lapse change acts to first order as a rigid translation of the shell family, and a rigid motion of $E^4$, a translation of the shells' centres or a tilt of their 3-planes, cannot source a Codazzi violation.

**Remark 24.6 (the two multipliers).** Theorem 13.3's TT-tower multiplier is $m(\lambda) = -(\lambda+2)/2$; Corollary 24.1's is $\propto -(\Lambda-2)/2$. Both are affine in the eigenvalue, and their zeros sit differently. The TT tower's zero is at $\lambda = -2$, below the spectrum since $-\Delta \geq 0$ on any closed manifold, so the multiplier is nonzero on every TT mode. The tie's zero is at $\Lambda = 2$, i.e. $\ell = 1$, **on** the accessible spectrum and geometrically realised: it is the freedom to move the centre of the spherical foliation, or to tilt the shells' 3-planes (Corollary 24.5, §90).

### 24.4a The remaining families on a general base

The three extra components are in closed form on any base, which closes the iff there.

Since $\tilde K = \sqrt{\det \mathbb M}\,\mathbb M^{-1}$ is not a spectral function of $\mathbb M$ alone — the scalar $\sqrt{\det \mathbb M}$ varies separately — differentiate the two factors:
$$\delta\tilde{\mathbb K} \;=\; \sqrt{\det \mathbb M}\,\Big[\tfrac12\,\mathrm{tr}\big(\mathbb M^{-1}\mathbb M_1\big)\,\mathbb M^{-1} \;-\; \mathbb M^{-1}\mathbb M_1\mathbb M^{-1}\Big].$$
On $\mathbb M_0 = \mathrm{diag}(Q,P,P)$ with $\sqrt{\det \mathbb M_0} = \sqrt Q\,P$, write $S := \tfrac12\mathrm{tr}(\mathbb M_0^{-1}\mathbb M_1)$. Using the shell eigenrelation to collapse the two angular Hessian slots, $\mathbb M_1{}^\theta{}_\theta + \mathbb M_1{}^\varphi{}_\varphi = \Lambda Y/\Phi^2 - 4YP$, and $Q^{-1} = A^2\Phi^2/(A^2-\Phi'^2)$,
$$S \;=\; \frac{Y\Phi'^2}{A^2-\Phi'^2} \;+\; \frac{\Lambda Y}{2\Phi^2P} \;-\; 2Y.$$
Lowering with $g_0$ gives the components of $\tilde h$; the off-diagonal slot loses the trace term and reads
$$\tilde h_{r\theta} \;=\; \frac{A\,\Phi'}{\sqrt{A^2-\Phi'^2}}\;\partial_\theta Y,$$
reducing to $\cot r\,\partial_\theta Y$ on the round base. The two angular diagonal slots differ only through $\mathbb M_1{}^\theta{}_\theta - \mathbb M_1{}^\varphi{}_\varphi$, which is $2/\Phi^2$ times the traceless Hessian $T_{\theta\theta}[Y]$, so the trace-free part of $\tilde h$ on the shell is $-(\sqrt Q/P)\,T_{ab}[Y]$ and
$$C_{rab} \;=\; \Big[f' - \frac{\Phi'}{\Phi}f - j\Big]T_{ab}[Y] \;=\; \mathfrak D(r)\,T_{ab}[Y], \qquad \mathfrak D \;=\; -\,\partial_r\!\Big(\frac{\sqrt Q}{P}\Big) \;+\; \frac{\Phi'}{\Phi}\cdot\frac{\sqrt Q}{P} \;-\; \frac{A\Phi'}{\sqrt{A^2-\Phi'^2}},$$
with $f = -\sqrt Q/P$ the trace-free shell coefficient of $\tilde h$ and $j = A\Phi'/\sqrt{A^2-\Phi'^2}$ its $r$-angular coefficient. There are **three** $\Gamma^c{}_{ra}$ contractions, not two: two in $\nabla_r\tilde h_{ab}$ giving $-2(\Phi'/\Phi)f$, and a third inside $\nabla_a\tilde h_{rb}$ which is subtracted and so returns as $+(\Phi'/\Phi)f$, for a net coefficient of $-1$. Three features are forced by this derivation rather than observed: $\mathfrak D$ carries no $\ell$-dependence, no angular dependence, and no dependence on the trace parts of $\tilde h$, which never enter. The expression is homogeneous under $(A,\Phi)\mapsto(cA,c\Phi)$, and on the round base $\sqrt Q/P = 1$, $\Phi'/\Phi = \cot r$ give $0 + \cot r - \cot r = 0$ identically, which is why this family is invisible there.

**Proposition 24.4c (the prefactor as a curvature invariant).** In the revolution frame realizing the base, $\sqrt Q = \kappa_{\mathrm{sph}}$ and $P = \kappa_{\mathrm{mer}}\kappa_{\mathrm{sph}}$, so $\sqrt Q/P$ is the reciprocal meridional curvature; using the base's own Codazzi equation the expression collapses to
$$\mathfrak D \;=\; \frac{1}{\kappa_{\mathrm{mer}}}\;\partial_r \ln\!\frac{\kappa_{\mathrm{mer}}}{\kappa_{\mathrm{sph}}}.$$
Hence $\mathfrak D(r_0) = 0$ iff the principal-curvature ratio is stationary at $r_0$, and $\mathfrak D \equiv 0$ iff the ratio is constant — the family $\Phi'^2 = A^2(1-C^2\Phi^{2c})$, ratio $c$, round base at $C = c = 1$. Verified symbolically on a general base and against the full nonlinear chain on four disjoint bases including a constant-ratio member.

The second family assembles the same way, giving
$$C_{abc} \;=\; -\frac{\Lambda-2}{2}\cdot\frac{\sqrt{A^2-\Phi'^2}}{A\,\Phi\,P}\,\big(\hat\gamma_{bc}\partial_aY - \hat\gamma_{ac}\partial_bY\big),$$
the factor $(\Lambda-2)$ arriving from the $\Lambda Y/(2\Phi^2P)$ term of $S$ against the $-2Y$ term, the two coinciding exactly at $\Lambda = 2$.

**Corollary 24.4a (the iff on a general base).** With all three families in hand, the residual vanishes iff $\ell \in \{0,1\}$ on any base of the positive branch: at $\ell = 0$ through $\partial_aY = 0$ and $T[\mathrm{const}] = 0$; at $\ell = 1$ through $\Lambda - 2 = 0$ in the first two families and through Obata's identity $T_{ab}[Y_1] = 0$ in the third, independently of $\mathfrak D$. The exclusion of $\ell \geq 2$ follows from the first family alone, whose prefactor is strictly positive on the branch.

### 24.9 Specialisations

**Round $S^3$** ($A=1$, $\Phi=\sin r$, $A^2-\Phi'^2=\sin^2r$):
$$C_{r\theta r} = -\frac{\Lambda-2}{2}\cdot\frac{\partial_\theta Y}{\sin^2 r}.$$

**LTB** ($A = \Phi'/\sqrt{1-k}$, so $A^2-\Phi'^2 = \Phi'^2k/(1-k)$ and $\sqrt{A^2-\Phi'^2} = A\sqrt k$):
$$C_{r\theta r} = -\frac{\Lambda-2}{2}\cdot\frac{A^2}{\Phi\sqrt k}\cdot\partial_\theta Y = -\frac{\Lambda-2}{2}\cdot\frac{\Phi'^2}{(1-k)\Phi\sqrt k}\cdot\partial_\theta Y.$$

### 24.10 Regularity and domain

The result holds wherever the Gauss solve of Theorem 11.4 is defined, i.e. $\det \mathbb M_0 = QP^2 > 0$, requiring $Q > 0$ (equivalently $A > |\Phi'|$) and $P \neq 0$; the assembly of §24.7 additionally takes the positive branch $P > 0$, and for $P < 0$ the closed form carries a factor $\mathrm{sgn}(P)$, which changes no conclusion.

**Two distinct degenerations, not to be conflated.** As $Q \to 0$ the closed form diverges; this is the vertical-tangent locus, where the shell family's radial tangent degenerates. Separately, as $\Phi \to 0$ the shell foliation itself degenerates, the two-spheres shrinking to points. On the round base it is the **second** that makes the closed form diverge, as $1/\sin^2 r$ at $r = 0,\pi$ — there $Q \equiv 1$ everywhere and the vertical-tangent locus is absent entirely. The perturbation is not a smooth tensor field where $\Phi \to 0$ unless $Y$ is constant, so the theorem is local on $\{\Phi > 0\}$. It is a property of the chart, not an obstruction: on the round sphere the two apparently singular products close analytically, with
$$v_4 = \mathrm{sign}(\Phi')\,\sqrt{\tfrac{k}{1-k}}\,\Phi' = \sin r, \qquad \text{tilt} = -\mathrm{sign}(\Phi')\sqrt{\tfrac{k}{1-k}}\,W = -2\delta\sin^2 r,$$
both finite and smooth through the equator, where $W = \lvert\vec W\rvert = \delta\sin2r$ is the chart drift dipole's amplitude for a drift of amplitude $\delta$.

Since $\Lambda$ enters only via $\nabla^2Y = -\Lambda Y$, the theorem holds for any eigenfunction of the sphere's Laplacian; the azimuthal index $m$ never appears.

*See also §51.*

---

## §90. Hypersurfaces swept by round 2-spheres: the radial coefficient is $H^2$ plus a free out-of-plane term, so the $\ell = 1$ amplitude is free — Holds (`test_328`)
*Quasi-spherical metrics on a non-round base pass the polynomial form of $F = 0$ exactly at generic
points, and so does a family with no chart drift but tilting shell 3-planes: the $\ell = 1$ amplitude has two sources
(MA §7). `test_328`, 6 checks, all pass.*

### §90.1 The family [M]
- **The set-up.** Take a one-parameter family of round 2-spheres in $E^4$:
  $x(r, \omega) = C(r) + \Phi(r)R(r)(\omega, 0)$, with $R(r) \in SO(4)$ and $\omega \in S^2$. Write
  $R^{\mathsf T}C' = (a, \alpha)$ (here $a \in \mathbb R^3$, not §21's radial coefficient), and split $R^{\mathsf T}R'$ into a rotation $\rho$ within the 3-plane and a
  tilt $b \in \mathbb R^3$ of the 3-plane toward its normal.
- **The metric.** Use coordinates that follow the orthogonal trajectories of the shells, labelled by a
  Möbius chart $z = p + iq$. The induced metric is
  $$g = \big[H^2 + (\alpha + \Phi\,b\cdot\hat n)^2\big]\,dr^2 + \frac{\Phi^2}{E^2}(dp^2 + dq^2), \qquad H = \Phi' + \Phi\,\vec W\cdot\hat n,$$
  where $\vec W = a/\Phi$ is the chart drift dipole of Theorem 21.3, $E'/E = -\vec W\cdot\hat n$.
- **Proof.** $\partial_rx$ has three parts:
  - along $\hat n$, $\Phi' + a\cdot\hat n$;
  - along the 3-plane's normal, $\alpha + \Phi\,b\cdot\hat n$;
  - tangential, $a_T + \Phi\rho\times\hat n$, which the orthogonal-trajectory chart removes.

  The chart's flow is therefore a conformal Killing field on $S^2$, and the shells are umbilic in the
  hypersurface. So the chart stays conformal, and $(\ln E^{-2})' = 2\,(a/\Phi)\cdot\hat n$.
- **The converse.** Every metric of this form, for any $\Phi$, $\alpha$, $b$ and chart data $(P, Q, S)$, is
  realized. Integrate $R' = R\Omega$ and $C' = R(a, \alpha)$, with $a = \Phi\vec W$ and $\rho$ fixed by the chart's
  rotation.
  - P1: an explicit embedding, with $\alpha$ and $b$ chosen independently of the drift, reproduces the
    metric to $10^{-10}$.
  - P3: $F = 0$ holds exactly on a general member.
- **The Szekeres subfamily.** The quasi-spherical (Szekeres) metrics are the subfamily $\alpha = s\Phi'$,
  $b = s\vec W$ with $s^2 = k/(1-k)$. For them the bracket is $H^2/(1-k)$ (P3). This subfamily's
  shift–rotate–tilt embedding is Buckley and Schlegel's (2019, §VIII), confirmed by Hellaby et al. (arXiv:2012.03192),
  and Paper VI re-derived it. The general family, with the tilt free, is what this section adds.

### §90.2 The $\ell = 1$ amplitude is free: drift and tilt [M]
- **What Theorem 22.1 says.** Codazzi holds if the lapse's $\ell = 1$ part equals $\Phi\,\vec W\cdot\hat n$: the drift realizes the
  $\ell = 1$ direction.
- **The tilt.** Take $\vec W = 0$, a concentric chart, and $b \neq 0$. The metric
  $[\Phi'^2 + (s\Phi' + \Phi\,b\cdot\hat n)^2]dr^2 + \Phi^2\hat\gamma$ is realizable. Its radial coefficient has an
  $\ell = 1$ part, while the chart drift vanishes.
  - On a non-round base, $F = 0$ exactly at two points, with $\mathbb M$ positive definite: the convex branch,
    definite Gauss data (P2).
  - The axisymmetric tilt does the same (P6), so for axisymmetric data too the tilt is a second source of the $\ell = 1$ amplitude (Proposition 23.1).
- **First order.** About a spherically symmetric base,
  $$\frac{\delta A}{A_0} = \frac{\Phi(\vec W + s\,b)\cdot\hat n}{\Phi'(1 + s^2)}$$
  (P5). Drift and tilt enter independently: the $\ell = 1$ amplitude has two sources.
- **What holds.**
  - The angular half: $\ell \leq 1$ at first order on every base (Corollaries 24.3 and 24.4a).
  - Corollary 21.6's identity $H\vert_{\ell=1} = \Phi\,\vec W\cdot\hat n$. This is the definition of the in-plane normal
    speed.
- **Rotations compensate too.** In $E^4$ a rigid motion of the shell can also rotate its 3-plane
  toward its normal. That rotation has no tangential shadow, and its radial shadow is $\ell = 1$: it changes the
  out-of-plane normal speed by $\Phi\,b\cdot\hat n$ (§23).
- **What the dialled tests show.** Test 75 dials the lapse's $\ell = 1$ amplitude by scaling and rotating
  it, which reaches the drift's family; the tilts form the second family, $\sqrt{H^2 + (\alpha + \Phi b\cdot\hat n)^2}$.
  The variational statement of tests 145–147 (that $J$ is maximised at
  the tie, with a quartic deficit) uses the same kind of dial, and holds as stated for it.

### §90.3 Route 1 of Theorem E is the tilt [M]
- **The identification.** Take the round base: $\Phi = \sin r$, $s = \tan r$, $\alpha = \sin r$. The tilt
  $b = (\varepsilon/\sin^2r)\,\hat e_3$ gives exactly
  $$A = 1 + \varepsilon\cos\theta + \varepsilon^2\Big[\frac{\cot^2r}6 + \frac{\cot^2r}3P_2(\cos\theta)\Big] + O(\varepsilon^3)$$
  (P4). This is MA Theorem G's route 1: "a second-order $\ell = 2$ correction to the radial
  coefficient, with no off-diagonal term". It comes with an $r$-only $\ell = 0$ companion, which never
  obstructs.
- **What it means.** Route 1 is a hypersurface: the round sphere, foliated by shells whose 3-planes tilt.
  Route 2 is the drift. The two removal routes of Theorem E are the two rigid motions of a sphere in $E^4$
  that change the radial coefficient at first order.
- **In plain terms.** An $\ell = 1$ change of the radial coefficient is always a rigid motion of the shells.
  In three dimensions that would have to be a translation of their centres. In $E^4$ it can also be a tilt
  of their planes, and that freedom is the amplitude's second source.

**References:** Buckley and Schlegel, arXiv:1908.02697, §VIII; Hellaby et al., arXiv:2012.03192.

---

## §103. Intrinsically round shells: not extrinsically round in general, umbilic in the drifting Möbius chart (MA open problem 2) — Holds (`test_3012`, `test_3013`)
*Checked here: the intrinsic roundness of the shells and the rigidity step by hand.*

**Theorem 103.1 (no in general).** *For a unit-speed plane curve $(f_\omega, g_\omega)$,*
$$X_\omega(r, \theta, \varphi) = \big(\Phi\sin\theta\cos\varphi,\ \Phi\sin\theta\sin\varphi,\ \Phi f_\omega(\cos\theta),\ Z + \Phi g_\omega(\cos\theta)\big)$$
*has intrinsically round shells of radius $\Phi(r)$ and is realizable on the convex branch. For $\omega \ne 0$ its shells are
neither extrinsically round nor umbilic ($g_{r\theta} \ne 0$, every odd harmonic). By MA Theorem A(3) the realization is
rigid, so no realization has round shells.*

**Theorem 103.2 (yes in the drifting Möbius chart).** *Write a metric with round shells in the drifting Möbius chart of
MA §7.3, $g = \mathcal N^2dr^2 + \Phi^2E^{-2}(dp^2 + dq^2)$, with $H = \Phi' + \Phi\,\vec W\cdot\hat n$ and $\Psi = \sqrt{\mathcal N^2 - H^2} > 0$, with $m$ the unit normal of a shell within $\Sigma$ and $A, B$ shell directions. At
every amplitude*
$$\mathbb M_{mm} = \frac{\Psi^2}{\mathcal N^2\Phi^2}, \qquad (\mathbb M_{AB})^{\rm tf} - \frac{(\mathbb M_{mA}\mathbb M_{mB})^{\rm tf}}{\mathbb M_{mm}} = \frac{\Psi}{\mathcal N^2}\,T_{AB}[\Psi], \qquad (\tilde K_{AB})^{\rm tf} = -\frac{\Psi^3}{\mathcal N^4\Phi^2\sqrt{\det\mathbb M}}\,T_{AB}[\Psi],$$
*with $T_{AB}$ the trace-free Hessian on the unit sphere. So the shells are umbilic iff $T_{AB}[\Psi] = 0$, iff
$\Psi = \alpha(r) + \Phi\,\vec b(r)\cdot\hat n$: the swept spheres of MA Proposition 7.4.* Every gradient-squared term cancels
(the Lagrange cancellation). (`test_3013`, at finite amplitude) Both are MA §7.5, Theorems 7.8–7.9.

---

# Part 6 — Placement

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 102 | placement is gauge: no per-leaf functional places the leaves; the homogeneous stacking is forced; inhomogeneous matter slips; a restacking is a lapse-and-shift change, with a residual linear in compactness | derived | — |

## §25. The placement freedom

**Definition 25.1.** Given a family of leaves realizable individually, the *placement* is their arrangement along the advance axis. The residual freedom after per-leaf realizability and boundary matching is a single function $W_0(\tau)$.

**Lemma 25.2 (no per-leaf functional can place the leaves).** $W_0$ acts on each leaf as a rigid translation along the advance axis. A rigid translation preserves both fundamental forms, so every *per-leaf* geometric functional — area, bending energy $\int|\mathrm{II}|^2dA$, any curvature energy — is blind to $W_0$.

*Proof.* Under $X \mapsto X + c\,\hat w$ with $c$ constant on the leaf, the tangent vectors and the normal are unchanged, hence $g$ and $K$ are unchanged. $\square$

**Corollary 25.3.** Placement is fixed by a relation *between* consecutive leaves, not by any property of a single leaf.

**Theorem 25.4 (homogeneous case).** For the closed Friedmann leaf, the concentric stacking is forced: the leaves are concentric growing round three-spheres, matter moves along radial rays normal to the leaves, and the advance coordinate is $a(\tau)$ with speed $\dot a$.

*Proof.* Writing the candidate stacking as concentric plus a rigid offset $c$, the leaf-to-leaf slip functional is
$$\mathcal K(c) = \dot a^2 A + 2c\dot a\int\cos\chi\,dA + c^2A,$$
where $\mathcal K = \int_{\rm leaf}\lvert\dot a\,\hat n + c\,\hat e\rvert^2dA$ is the leaf-to-leaf slip, the squared
displacement of the leaf's points from one leaf to the next (least slip, Remark 25.8), and $\int_0^\pi \cos\chi\,\sin^2\chi\,d\chi = 0$ by symmetry, so the cross term vanishes and $\mathcal K$ is minimised at $c^\ast = 0$. $\square$

**Remark 25.5.** The naive expectation that successive leaves are rigid advance-translates fails, and Theorem 25.4 shows why: the advance speed is $\dot a$, which is not constant.

**Proposition 25.6 (inhomogeneous case).** For an inhomogeneous exterior, matter cannot be simultaneously metric-realizing and advance-normal. The dust necessarily slips tangentially, and the obstruction is local and measurable.

**Proposition 25.7 (the lapse is not in the placement freedom).** For a static exterior the advance–normal overlap is $\sqrt f = \sqrt{1-2M/r}$, which is the ADM lapse: an $r$-**dependent** separation between consecutive leaves. By Lemma 25.2, $W_0$ is an $r$-**independent** rigid translation. The two therefore live in different spaces: $\sqrt f$ is not in the range of the placement freedom and cannot be produced or contradicted by any principle acting on it.

*What fixes $\sqrt f$.* The postulate's identification (Definition 1.1): advance parameter $=$ matter proper time. For static matter in a static exterior this reads, pointwise, $d\tau|_r = \sqrt{f(r)}\,dt$, with no freedom remaining. The horizon cap, where $\sqrt f \to 0$, follows from the same identification.

**Remark 25.8 (least slip, read through the reconstruction).** Between
one leaf and the next, matter moves through $E^4$ in two parts at each point: **lift**, along
the leaf's normal, and **slip**, along the leaf. Lift is what Proposition 25.7 is about: where
the separation between consecutive leaves varies along a leaf, the postulate makes the variation a
difference in proper time, which the reconstruction reads as gravitational time dilation
(Remark 2.6c). Slip is a tilt of a worldline against the leaf's normal, and by §2's budget a
tilt reads as a velocity relative to the leaf (Corollary 2.2). Least slip, the principle
behind Theorem 25.4, therefore says that the leaf is the matter's rest frame as nearly as the
matter allows; for the cosmic dust congruence that is the frame of the microwave background
(§35.2). Split into harmonics on $S^3$, the slip has four parts.

- **$\ell = 0$: none.** A tangent field on $S^3$ has no $\ell = 0$ part, so the monopole of the
  advance is all lift. On a round leaf it is growth.
- **Gradient $\ell = 1$: restacking.** Moving the leaf's centre gives §25a's shift,
  $N^\chi = \dot V\sin\chi/a$, the gradient of an $\ell = 1$ harmonic. In a homogeneous
  universe it is gauge (§25a), and least slip sets it to zero (Theorem 25.4); with lumps,
  least slip removes as much slip as a move of the centre can. Monotone advance bounds it too:
  the leaf's outward speed is $\dot a - \dot V\cos\chi$ (Proposition 25a.1), Theorem 3.1
  keeps that positive everywhere, and so $|\dot V| < \dot a$. A round leaf advances by
  growing, and any rise of its centre must be slower than its growth. On this reading an
  observer's own velocity against the rest frame is what the dipole of the microwave sky
  measures.
- **Rotational $\ell = 1$: excluded.** The leaf turning under the matter is a rotating
  congruence, which has no proper-time foliation (Theorem 7.1, Corollary 7.3); rotating
  cosmologies are excluded (§§26–27).
- **$\ell \ge 2$: forced by lumps.** In an inhomogeneous universe matter cannot be both
  metric-realizing and advance-normal (Proposition 25.6), and the residual is not removed by
  restacking (Proposition 25a.2). This is the measurable part of the slip.

In a homogeneous universe least slip only picks the matter's own slicing, which is why §25a
calls the homogeneous placement gauge; the slip that lumps force is the physical part. Run
back through OS, de Sitter's boosts are exactly the $\ell = 1$ tilts that move the foliation's
centre (§4a.2c): with no matter, nothing picks a rest frame, and every centre is as good as
another.

*Least slip as Hamilton's principle.* [E4] On the static leaf of a lump the Flamm profile height $w$
has slope $|\nabla w|^2 = (1-f)/f$, $f = 1 - 2M/r$, and its tilt against the advance is
$\cos\alpha = (1 + |\nabla w|^2)^{-1/2} = \sqrt f$, Proposition 25.7's lapse. [OS] In the weak
field a worldline moving at $v$ along the leaf has $d\tau/dt = \sqrt{f - v^2} \approx
1 - \tfrac12(v^2 + |\nabla w|^2)$, and $\tfrac12|\nabla w|^2 \approx M/r = -\Phi_N$. So maximising
the proper advance is minimising $\int\tfrac12(v^2 + |\nabla w|^2)\,dt = \int(\tfrac12v^2 - \Phi_N)\,dt$:
Hamilton's principle for Newtonian gravity, with the Newtonian potential minus half the squared
slope of the leaf. The two squares are the slip and the leaf's own tilt, and the minus sign in
$T - V$ is the sign of $\Phi_N = -\tfrac12|\nabla w|^2$. `test_302`. *Scope (§§82–83): this is the vacuum case of the lapse rule. The tilt
is the whole lapse where radial light is unfocused, $\rho + p_r = 0$: in vacuum, where the static leaf is
Flamm's, and for vacuum energy. Inside matter the lapse is the tilt times the focusing of radial light by
$\rho + p$, Jacobson's null equation, which is GR's lapse exactly (§83.2–§83.3). At Newtonian order
$-\tfrac12|\nabla w|^2 = -Gm(r)/r$ is the potential of the mass inside $r$, and the focusing adds that of the
shells outside $r$, which put no slope in the leaf; the dent law (Proposition 42.1) is their sum (`test_317`,
`test_318`). Hamilton's principle itself holds inside matter too, with the full lapse:
$d\tau/dt = \sqrt{N^2 - v^2}$ and $\Phi_N = \ln N$.*

---

## §25a. Placement is ADM gauge

*Placement is ADM gauge, a lapse-and-shift change. The kinetic scalar it leaves is not gauge, and it is derived: the
induced Einstein–Hilbert action on the closed Friedmann–Robertson–Walker geometry the reconstruction returns, sitting at
the orbit's minimum.*

**Setup.** Embed the homogeneous stack in $E^4$ as a family of surfaces of revolution over
$S^2$, with the pole placed by $V(\tau)$ along the advance axis (written $W_0$ in the inhomogeneous case below):

$$X(\tau,\chi,\hat n) \;=\; \big(a(\tau)\sin\chi\;\hat n,\;\; -a(\tau)\cos\chi + V(\tau)\big),$$

where $V \equiv 0$ is the forced concentric stacking of §25 and $V \neq 0$ is a restacking.

**The language, before the statement.** What follows computes the induced four-metric on the region of $E^4$ swept
by the stack, and decomposes it in the form used for ADM. It is a metric of $E^4$, which is space; spacetime's metric
comes from the reconstruction (§4). The words "lapse" and "shift" name the shape of the formulae. Read against §35.1, which
distinguishes this $N$ from the $A$ of §§21 and 24.

**Proposition 25a.1.** *A restacking induces exactly a lapse-and-shift change in the swept
four-metric, in the sense just qualified. Explicitly,*

$$h_{ij} \;=\; a^2\big(d\chi^2 + \sin^2\chi\,d\Omega^2\big) \quad\text{(unchanged)},$$
$$N^{\chi} \;=\; \frac{\dot V \sin\chi}{a}, \qquad N \;=\; \big|\dot a - \dot V\cos\chi\big| ,$$

*and the swept kinetic scalar is*

$$\int \big|\partial_\tau X\big|^2\,dV \;=\; 2\pi^2 a^3\big(\dot a^2 + \dot V^2\big),$$

*the cross term vanishing by parity.*

*Proof.* Direct computation of the induced four-metric and its ADM decomposition; verified
symbolically. $\square$

**Consequences.** Three, and the second is the one that matters.

*First,* the placement orbit is general relativity's foliation gauge freedom, read on the embedding side: lapse and shift have the orbit's shape. The intrinsic three-geometry, the object §§13 and 20 act on, is untouched by it.

*Second,* the kinetic scalar is **not** pure gauge. Restacking can only increase it, and the orbit minimum $a^3\dot a^2$, attained at $\dot V = 0$, is invariant along the orbit. It has the form of general relativity's Friedmann kinetic term. **The term is derived: it is the induced Einstein–Hilbert action's (§34j Route 2, §34k) on the closed Friedmann–Robertson–Walker geometry the reconstruction returns (§4), and the orbit minimum is where it sits.** The swept four-metric is $\dot a^2d\tau^2 + a^2d\Omega^2 = da^2 + a^2d\Omega^2$, which is flat $E^4$ whatever the history $a(\tau)$: the history says only which leaf carries which proper time (Definition 1.1). It stays in $E^4$; the cosmology's time comes from the reconstruction of §4 (Remark 2.6c), and the Friedmann form of the kinetic term is the induced Einstein–Hilbert action's, at the orbit minimum.
**The dynamics is general relativity's own, already in the induced action.** The stack action couples neighbouring
slices, as general relativity's does, and the quantized sector, fields on the classical background, factorises per
leaf.

*Setup for the inhomogeneous case* (`test_152a`, `test_176`, `test_177`). Label the exterior shells by $i$, with Novikov labels $R_i^*$ and mass $M$. Each runs on its cycloid, $\tau = T_i(\eta + \sin\eta)$, $R_i = \tfrac12R_i^*(1 + \cos\eta)$, $T_i = \sqrt{R_i^{*3}/8M}$. Its worldline in $E^4$ is $(R_i(\tau), W_i(\tau))$ in the meridian plane, with $W_i$ the advance coordinate built by integrating the realizability slope $w' = \lvert R'\rvert\sqrt{k/(1-k)}$ across the labels from the pole $W_0$. The worldline is straight in $E^4$ exactly when $\dot R_i\ddot W_i - \dot W_i\ddot R_i = 0$, i.e. when its **need** $n_i = \dot W_iq_i - \ddot W_i$ vanishes, with $q_i = \ddot R_i/\dot R_i$. A restacking $W_0 \to W_0 + V(\tau)$ moves every $W_i$ by $V$, so $n_i \to n_i + \dot Vq_i - \ddot V$: the orbit is $\mathrm{span}\{q, \mathbf 1\}$, and $r$ below is the part of the need-vector $n$ transverse to it.

*Third,* pointwise path curvature $\kappa$ is gauge-covariant, not an intrinsic observable.
Under $W\to W+V$ each label's required straightening shifts by
$\Delta_i = \dot V q_i - \ddot V$ with $q_i = \ddot R_i/\dot R_i$, so the orbit acts through
two parameters. **The invariant statement is existence-type**: that no single stacking
straightens all exterior labels quantifies over the orbit and is invariant.

**Remark 25a.1a (the Friedmann equation is the induced action's field equation).** The closed Friedmann equation is
the Euler–Lagrange equation of the induced Einstein–Hilbert action (§34j Route 2, §34k) on the closed
Friedmann–Robertson–Walker geometry the reconstruction returns (§4). Rearranged as
$$\dot a^2 + c^2 \;=\; \tfrac{8\pi G}{3}\rho a^2 + \tfrac{\Lambda c^2}{3}a^2 ,$$
it invites reading $\dot a$ and $c$ as the two legs of a Euclidean budget, and two facts show it is the field equation
instead. *First*, §2's budget is $|u| = 1$ for a unit four-velocity, with the hypotenuse fixed by construction, while
the right-hand side above varies with $a$. *Second*, a fixed hypotenuse would force $\dot a < c$, and $\dot a = Ha$
exceeds $c$ outside the Hubble radius, as general relativity allows. The identity is the $k=+1$ Friedmann equation
with the curvature term moved to the left.

**Proposition 25a.2 (the residual).** *In the inhomogeneous case the need-vector does not
lie in the orbit. Computed with exact derivatives — no finite differences, the cycloid being
analytic — the component transverse to $\mathrm{span}\{q,\mathbf 1\}$ is nonzero, converged,
invariant under restacking, and scales linearly with compactness:*

$$\frac{\|r\|}{\|n\|} \;\propto\; \frac{M}{R_0} \quad\text{to leading order.}$$

*Verified: convergence to $5\times10^{-28}$ under increasing precision; invariance under
three restackings to $1.2\times10^{-47}$; monotone in compactness over a fivefold range.*

**Reading.** By Proposition 25a.1 the placement freedom in the homogeneous case is
*entirely* ADM gauge. The residual is therefore the part of the placement freedom that is
**not** ADM gauge — inhomogeneity breaking the equivalence between placement freedom and
foliation gauge. That is why it tracks $M/R_0$.

**Scope.** The result is the linear scaling, universal across label sets; the coefficient
depends on the labels sampled, varying by a factor of $2.5$ across them.

---

# Part 7 — The realizable set

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 18 | $\widetilde E(2)$: every non-flat metric has $\det\mathbb M < 0$ | derived | MB §4 |
| 67 | whether every indefinite realizable leaf connects to the convex branch | open | — |
| 79 | the four Sbrana–Cartan classes (surface-like, ruled, continuous, discrete) through the operator | open | surface-like excluded for compact leaves (Theorem 26a.2) |
| 104 | no compact three-manifold with $\det\mathbb M \equiv 0$ is $C^2$-realizable: $\det\mathbb M \ge 1/R^6$ at the farthest point | derived | the farthest point |
| 105 | the eight Thurston geometries settled: only $S^3$ is realizable as a compact leaf; Sol³ excluded by the criterion | derived | screens, then the operator; isoparametric (Segre, Levi-Civita) |
| 106 | embedded indefinite realizable leaves exist ($r = 1 + \varepsilon\cos2\chi$, $\varepsilon > 1/5$) | derived | — |

## §26a. The degenerate branch is empty for compact leaves

*This section closes the degenerate branch of the exclusion atlas for compact $C^2$ leaves. It works alongside the
$C^2/C^{1,\alpha}$ category split of Remark 17.5a; see the scope note after Theorem 26a.2.*

**Lemma 26a.1 (farthest point).** *Let $\Sigma$ be a closed $C^2$ hypersurface of $E^4$ and let
$p\in\Sigma$ be at maximal distance $R$ from the origin. Then $\Sigma$ lies in the closed
ball of radius $R$, the sphere of radius $R$ is tangent to $\Sigma$ at $p$ from outside, and
with the outward normal every principal curvature at $p$ satisfies $\kappa_i \ge 1/R > 0$.*

**Theorem 26a.2.** *A closed $C^2$ hypersurface of $E^4$ satisfies $\det\mathbb M > 0$ somewhere;
indeed $\det\mathbb M \ge 1/R^6$ at the farthest point. Consequently **no compact
Riemannian three-manifold with $\det\mathbb M \equiv 0$ is $C^2$-realizable**.*

*Proof.* By Lemma 26a.1, $\det K \ge 1/R^3$ at $p$, and $\det\mathbb M = (\det K)^2$ by
Remark 11.4a. $\square$

*Scope.* The lemma needs principal curvatures, so both statements are in
the $C^2$ category, the smooth background of Corollary 17.5. Nash–Kuiper (Theorem 17.1,
Remark 17.5a) still gives $C^{1,\alpha}$ isometric embeddings, $\alpha < 1/7$, of $T^3$ and
$S^2\times S^1$, for which $K$ is not classically defined. What Theorem 26a.2 replaces is the
curvature screening of the $C^2$ degenerate branch, extending Theorem 16.1's argument to every
compact $\det\mathbb M \equiv 0$ leaf. The $C^2/C^{1,\alpha}$ split of Remark 17.5a stays. The branch on an open region is Corollary 39.3.

*Verified numerically.* The unit sphere **saturates** the bound, $\det\mathbb M = 1$ against
$1/R^6 = 1$; a prolate spheroid gives $24.05$ against $0.041$; and a non-convex profile with
$\min\det K = -1.78$ over the surface still has $\det K = +2.11$ at its farthest point. The
lemma needs convexity at one point only, and supplies it.

**What this excludes.** Everything on the degenerate branch that a leaf could be:

| compact geometry | note |
|---|---|
| $S^2\times S^1$ | product metric; $\mathbb M = \mathrm{diag}(0,0,1/r^2)$ |
| $T^3$, and $E^3$ compactified | excluded as a $C^2$ leaf; the $C^{1,\alpha}$ case rests on Remark 17.5a |
| $H^2\times\mathbb R$ compactified | new |
| $\tilde E(2)$, Bianchi VII$_0$ | *not* degenerate unless flat: for $\lambda = (\lambda_1, \lambda_2, 0)$ with $\lambda_1, \lambda_2 > 0$, $\det\mathbb M = -(\lambda_1-\lambda_2)^4(3\lambda_1+\lambda_2)(\lambda_1+3\lambda_2)/64 < 0$ on every non-flat left-invariant metric, so the gate excludes it (MB §4); listed here to complete the Thurston row |
| $\widetilde{SL}_2(\mathbb R)$, Bianchi VIII | *not* degenerate — excluded by the gate, $\det\mathbb M = -7/64$; listed here to complete the Thurston row |
| Bianchi I | flat; excluded here elementarily, as in §16 |

**Two remarks.**

*This settles the $S^2\times\mathbb R$ question raised in §15.* That geometry **is**
realizable — the round cylinder $S^2(r)\times\mathbb R\subset E^3\times\mathbb R$ has
$\operatorname{adj}K = \mathbb M$ with $\nabla K = 0$ — and the Bianchi-based argument of
§15 misses it structurally. But it is **not compact**, and a leaf is. The compact version
$S^2\times S^1$ has the same $\mathbb M$ pointwise and falls to Theorem 26a.2. The shear
exclusion is therefore intact.

*The exclusion method gains a tier zero.* Compactness together with $\det\mathbb M\equiv0$
excludes before any screen of §27a is applied, on the $C^2$ background; the $C^{1,\alpha}$
category is Remark 17.5a's.

**Four consequences for the atlas.**

- **The atlas is complete for compact leaves.** $S^2\times\mathbb R$ and $H^2\times\mathbb R$ sit on $\det\mathbb M = 0$ and are
  excluded in their compact forms by Theorem 26a.2, which uses no screen at all.
- **No gate is needed for $H^2\times\mathbb R$**, which has $-G = \mathrm{diag}(0,0,-1/r^2)$, on $\det\mathbb M = 0$, where the gate
  is silent.
- **Compactness is load-bearing.** "Round $S^3$ is forced" uses spatial compactness: Theorem 26a.2 uses it explicitly
  and fails without it, $S^2\times\mathbb R$ being the witness.
- **The regularity split.** Theorem 26a.2 excludes the flat three-torus as a $C^2$ leaf, by elementary means. Its
  $C^{1,\alpha}$ embeddings are not configurations of the measure: the wall keeps every configuration smooth, and a
  topology is not zero-mean corrugation content (§17, *Why the whole leaf cannot be flexible*). The theorem form of
  the split is MA's Theorem D (Remark 17.5a).

**Scope.** The framework's leaves are closed (Theorem 14.1); $S^2\times\mathbb R$, realizable, is not one. On compact
leaves where $\det\mathbb M$ vanishes on a **proper subset**, the degenerate locus has its own realizability system
(Theorem 39.2, Corollary 39.3), and carrying this theorem across it is ledger row 68.

---

## §26b. Three routes to the round leaf, and the classical trichotomy

**The exclusions and the atlas (§§14–16, 26a, 27a) are a case check. Two classification arguments reach
the same conclusion without enumeration.**

### The isoparametric route

Let $\{\Sigma_a\}$ be a parallel family with $\lvert\nabla a\rvert = 1$. If some
ambient-harmonic function is constant on each leaf, $C = F(a)$, then
$F'' + F'\Delta a = 0$, so $\Delta a = B(a)$ — **which with
$\lvert\nabla a\rvert = 1$ is exactly the isoparametric condition.**

**Theorem 26b.1 (Segre; Levi-Civita).** *The Euclidean isoparametric hypersurfaces
are pieces of hyperplanes, spherical cylinders $S^k\times\mathbb R^{n-k}$, and
round spheres.* **Of these only $S^3$ has $\det K \neq 0$**, the others carrying a
zero principal curvature.

$$\text{isoparametric} \;+\; \det\mathbb M \neq 0 \;\Longrightarrow\; \text{round } S^3 .$$

**And the hypothesis is weaker than umbilicity.** *Umbilic implies constant mean
curvature: if $K = \lambda g$, Codazzi contracts to give three times the gradient
of $\lambda$ equal to itself, hence $\nabla\lambda = 0$. But isoparametric requires only
$\Delta a = B(a)$ with $\lvert\nabla a\rvert = 1$: constant mean curvature on **every** leaf of
the parallel family, which by Cartan's identity is constant principal curvatures. That is
strictly weaker than umbilicity, though stronger than constant mean curvature on a single
leaf.* **So the classification does
more work than the umbilic filter, and covers geometries the atlas never
enumerated.**

### The thermodynamic route

**§34g**: the free energy of the ladder equals its Einstein–Hilbert rung **if and
only if** the body is a ball, the failure being the Alexandrov–Fenchel deficit.
*Three routes — case check, classification, convex inequality — from three fields
with no common premise.*

### The classical trichotomy

**Beez–Killing** gives local rigidity for $\operatorname{rank}K \ge 3$. **Its
complement is classical**: Sbrana (1909) and Cartan (1916) classified the
nowhere-flat locally **deformable** Euclidean hypersurfaces at $n\ge3$, and **they
have rank exactly two**, in four classes — surface-like, ruled, continuous,
discrete.

| $\operatorname{rank}K$ | classical status | this framework's locus |
|---|---|---|
| $3$ | **rigid** | the non-degenerate branch |
| $2$ | **Sbrana–Cartan**, deformable | **the degenerate locus** |
| $\le1$ | flat, highly deformable | excluded by Theorem 26a.2 |

> **The deformable hypersurfaces are exactly those on the degenerate locus. The
> classical trichotomy and the branch structure are the same trichotomy.**

*And the surface-like class — products with Euclidean factors of surfaces in
$\mathbb R^3$, and cones over surfaces in $S^3$ — is already excluded for compact
leaves by Theorem 26a.2.*

---

## §26c. Connectivity of the realizable set

**Huisken's volume-preserving mean curvature flow** in flat space: from any
strictly convex hypersurface it exists for all time, preserves the enclosed
volume, decreases the area, and converges to the round sphere. **Pushing forward
along the flow, every induced metric on the path is realizable by construction.**

> **The convex realizable set is path-connected and contracts to the round metric,
> and the contraction is exhibited rather than merely established.**

*Linearising in support-function form, a perturbation $h = R + \varepsilon Y_\ell$
obeys $\dot\varepsilon = -[\ell(\ell+2)-3]\varepsilon/R^2$: every $\ell\ge2$ mode
decays, $\ell = 1$ is neutral — and those are exactly the translations — and
$\ell = 0$ is removed by the volume constraint. **The $\ell=1$ zero is a check, not
an accident.***

**Remark 26c.1 (connectivity, and the two flows).** *The cross curvature flow requires
**definite** sectional curvature; on Bianchi IX metrics
$\mathrm{diag}(1+e,1,1-e)$ definiteness fails at $e = 0.2071$, so its basin is a
neighbourhood of roughly 21% anisotropy. **Connectivity needs no flow.** The straight line
from a centred support function to $h = 1$ stays strictly convex, because $L_h$ is linear in $h$ (MB
Theorem 7.1). The advance itself, $h \to h + \delta$, adds $\delta\gamma$ to $L_h$, so it only makes a leaf more
convex (`test_222` P1–P2). Huisken's flow is a second, geometric route; the cross curvature flow
corroborates near the round metric.*

**Remark 26c.2 (meagreness is compatible with this).** *A line in the plane has
empty interior and is connected and contractible. The realizable set is thin **and**
connected, and §26a and this section are about different things.*

**Remark 26c.3 (the indefinite branch, and the paths to it).** *The flows need a sign condition, so they serve the
convex branch. **The indefinite branch is populated by embedded leaves**: the peanut and dumbbell profiles, §26a's non-convex
profile, and the radial graph $r = 1+\varepsilon\cos2\chi$, embedded for every
$\varepsilon < 1$ and indefinite on an equatorial band for $\varepsilon > 1/5$
(`test_255`). On a radial graph the meridional curvature is
$(r^2+2r'^2-rr'')/(r^2+r'^2)^{3/2}$, which can be negative while the polar angle stays
strictly increasing (`test_267`). On a closed leaf an indefinite region always sits
behind a degenerate locus, since $\det\mathbb M > 0$ everywhere forces $\mathbb M > 0$,
and the homotopy $u_t = t\varepsilon\cos2\chi$ is a realizable path from the round
sphere that crosses it at $t^* = 1/(5\varepsilon)$ (`test_255`). The whole revolution class connects the same way: closed embedded
hypersurfaces of revolution whose profile is a graph over the axis form a convex set in $u = \rho^2$, so each joins the
round sphere by a path of realizable metrics, crossing the degenerate locus (MB Proposition 7.4). Every indefinite
realizable leaf is ledger row 67.*

---

## §27a. Sol³, and the two tiers of the exclusion method

The exclusions of §§14–16 and the atlas use cheap **necessary** screens: the branch gate
$\det\mathbb M < 0$, the Chern–Lashof certificate $J < 2\pi^2$, and the
Alexandrov–Fenchel bound on the first heat-kernel coefficient. They are cheap because they
apply to whole families at once. Sol³ shows the criterion deciding beyond them.

**All three screens are silent on Sol.** With the standard left-invariant metric
$ds^2 = e^{2z}dx^2 + e^{-2z}dy^2 + dz^2$, Sol is unimodular — it is $E(1,1)$ in Milnor's
classification, structure constants $(1,-1,0)$ — and

$$\mathrm{Ric} = \mathrm{diag}(0,0,-2),\quad R = -2,\quad
\mathbb M = \mathrm{diag}(-1,-1,+1),\quad \det\mathbb M = +1 .$$

So the gate passes, since $\det\mathbb M>0$; the Alexandrov–Fenchel leg is inapplicable,
since $\mathbb M$ is **indefinite** and that bound requires convexity; and Chern–Lashof is
one-directional, so $J\ge2\pi^2$ excludes nothing.

**The criterion decides.** On the nondegenerate branch Gauss holds by
construction — here $\operatorname{adj}(\tilde K) = \mathbb M$ identically, with principal
curvatures $(-1,-1,+1)$ — so $F(g) = \mathrm{Cod}(\tilde K(g))$ is directly computable.

**Proposition 27a.1.** *Sol³ is not realizable as a hypersurface of $E^4$.*

*Proof.* Computing the Codazzi tensor of $\tilde K$ gives

$$C_{xzx} = 2e^{2z},\quad C_{yzy} = -2e^{-2z},\quad C_{zxx} = -2e^{2z},\quad
C_{zyy} = 2e^{-2z},$$

and the invariant norm, contracting with the metric, is

$$\lVert \mathrm{Cod}(\tilde K)\rVert^2 \;=\; C_{abc}C_{def}\,g^{ad}g^{be}g^{cf} \;=\; 16,$$

**constant, and nowhere vanishing.** $\square$

> The invariant norm is $16$ exactly, by direct computation of the Christoffel symbols of the standard
> left-invariant metric and full contraction with $g^{-1}$. The sum of squares of the coordinate components,
> $16\cosh(4z)$, is not a tensor norm.

**Two structural points follow.**

*The method has two tiers.* The screens are tier one, applying to families at the cost of an
eigenvalue computation. The criterion is tier two, applying to a single geometry at the cost
of one symbolic Codazzi computation. There is no third thing needed: the "missing leg" of
the pincer is the operator the programme is built on.

*On the indefinite region the criterion decides.* The cheap screens are exhausted there, and the answer is the
criterion's: the radial graph $r = 1 + \varepsilon\cos2\chi$, $\varepsilon > 1/5$, of Remark 26c.3 is a **realizable** surface with $\mathbb M$ indefinite, and Sol is a non-realizable
one.

**The Berger repair, for the same reason.** The Alexandrov–Fenchel leg certifies
non-convex-realizability, so on the Berger family it pairs with the gate:
for $\varepsilon \ge 2/\sqrt3$ the gate excludes with no convexity input, and for
$\varepsilon < 2/\sqrt3$ positive-definiteness of $\mathbb M$ makes $K$ definite, the
immersion bounds a convex body, and the bound applies. Together the two legs cover the family.

---

# Part 8 — Rotation

The leaf around a spinning body is a level set of the zero-angular-momentum free-fall congruence from rest at
infinity (Theorem 9.1): $u_a = -\partial_aS$, $S = t + W$, $g^{ab}\partial_aS\,\partial_bS = -1$. Around a Kerr hole it is known
exactly at every spin (§32). Around a star, to $O(J^2)$, it is Kerr's leaf plus the response to the star's excess
quadrupole (§33).

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 12 | the exact Kerr leaf: no drift, three squares, $R = -4Ma^2rP_2/\Sigma^3$, not conformally flat, and $\det\mathbb M < 0$ at every point for $a \ne 0$, so its content is corrugation | derived | own Christoffels; untwisted BL; vacuum Hamiltonian constraint; Cotton tensor; $\mathbb M$ in closed form |
| 13 | the star's drift is $\propto Q - Q_{\rm Kerr}$ | derived | Hartle–Thorne in one chart |
| 176 | the star's far leaf reads the quadrupole: at $O(1/r^5)$, $\mathbb M = Q\,\mathbb M_{\rm closed}$ for every slowly rotating body, $R = 4QP_2/r^5$; the free-fall leaf stays radially flat at $O(J^2)$ | derived | the eikonal with $g_{tt}g_{rr} = -1$; the Hartle–Thorne and Doran leaves at $O(1/r^5)$ |
| 80 | Kerr at fast spin: Kerr's two leaves are Schwarzschild's plus spin. The infalling leaf crosses every horizon and carries Smarr's metric there; it is outside the Gauss gate at every spin, so all of its spin is corrugation. The bridge's throat is Smarr's horizon, totally geodesic, with $\det\mathbb M = \tfrac14K_S^2(K_S - R)$ there and $K_S^3/4$ at its poles, so the bridge is inside the Gauss gate for $a \le (\sqrt3/2)M$ and a polar cap leaves it above; at $O(a^2)$ about Flamm one function is left for the corrugation, $a^2M(8M - 3r)P_2/r^4$ | derived; open: the ceiling beyond $O(a^2)$ at a near-extremal horizon (§72) | Doran's leaf at $r_+$; the Boyer–Lindquist slice through its throat; Gauss for a totally geodesic surface; the lift along Flamm's normal |
| 14 | the truncated metric's $O(J^2)$ drift | artefact | — |
| 103 | van Stockum and Gödel carry no leaf, and are excluded twice over, independently of their closed timelike curves | forbidden | vorticity; causality |

## §26. Rotating dust: van Stockum

**Definition 26.1.** The van Stockum interior — rigidly rotating dust — has, in coordinates $(t,r,z,\phi)$,
$$ds^2 = -\big(dt - ar^2d\phi\big)^2 + r^2d\phi^2 + e^{-a^2r^2}\big(dr^2+dz^2\big),$$
with comoving four-velocity $u^\mu = (1,0,0,0)$, hence $u_\mu = (-1,0,0,ar^2)$.

**Proposition 26.2 (it is exact dust).** $G_{\mu\nu} = 8\pi\rho\,u_\mu u_\nu$ identically, with
$$\rho = \frac{a^2e^{a^2r^2}}{2\pi} > 0.$$

**Theorem 26.3 (no leaf).** The comoving congruence has
$$|\omega| \;=\; a\,e^{a^2r^2/2},$$
nonzero for every $a>0$ and every $r>0$.

*Proof.* Two routes. *(i)* By Theorem 7.1 applied to $u_\flat = -dt + ar^2d\phi$: $du_\flat = 2ar\,dr\wedge d\phi$, so
$$u_\flat\wedge du_\flat = -2ar\,dt\wedge dr\wedge d\phi \neq 0.$$
*(ii)* Direct computation of $\omega_{ab}$ from Definition 26.1 gives the displayed magnitude. $\square$

**Corollary 26.4.** By condition (A) there is no matter proper-time foliation anywhere in this spacetime, hence no leaf. Rigid rotation fails Corollary 7.3 at every radius.

**Proposition 26.5 (the exclusion is uniform).** $|\omega| \geq a$ and $R \geq 4a^2$ everywhere, both increasing outward. There is no region — weakly curved or otherwise — in which the obstruction softens.

**Proposition 26.6 (independent exclusion by causality).** $g_{\phi\phi} = r^2(1-a^2r^2)$ turns negative for $ar > 1$, so the azimuthal circles become timelike and closed timelike curves exist outside that radius.

**Corollary 26.7 (the two exclusions are independent).** Causality excludes only $ar>1$; condition (A) excludes every radius, including the causally innocent interior. The vorticity criterion is therefore **strictly stronger** on this solution, and the two filters are not restatements of one another: a spacetime can be entirely causal and still carry no leaf.

---

## §27. Rotating dust: Gödel

**Proposition 27.1.** For the Gödel metric
$$ds^2 = a_G^2\Big[-\big(dt + e^xdz\big)^2 + dx^2 + \tfrac12e^{2x}dz^2 + dy^2\Big],$$
with dust $u = \partial_t/a_G$, the vorticity is constant and nonzero,
$$|\omega| = \frac{\sqrt2}{2a_G}.$$

**Corollary 27.2.** Gödel carries no leaf, and additionally admits closed timelike curves. The two classical rotating dust cosmologies are excluded twice over, on independent grounds, and neither is observed.

---

## §32. The exact Kerr leaf [E4]

In Boyer–Lindquist coordinates write $\Sigma = r^2 + a^2\cos^2\theta$, $\Delta = r^2 - 2Mr + a^2$ and
$\alpha = \sqrt{2Mr(r^2 + a^2)}$.

**Proposition 32.1 (no meridional drift at any order).** *For any $W(r, \theta)$,*
$$\Sigma\big(g^{ab}\partial_aS\,\partial_bS + 1\big) = \Delta W_r^2 + W_\theta^2 - \Big[\frac{(r^2 + a^2)^2}{\Delta} - r^2 - a^2\Big].$$
*The bracket does not depend on $\theta$, so $W = W(r)$ with $W' = \alpha/\Delta$ solves the Hamilton–Jacobi equation
exactly, and $u_\theta = 0$ at every order in $a$. This is Carter's constant set to zero, the value regular on the axis;
the leaves are the time slices of Doran's coordinates (Doran 2000).* (`test_604` P1–P2, `test_621` P1)

**Proposition 32.2 (the leaf metric).** *With the radial twist $d\tilde\phi = d\phi + \dfrac{a\alpha}{\Delta(r^2 + a^2)}\,dr$, the
induced metric on $S = \mathrm{const}$ is a sum of three squares,*
$$h = \frac{\Sigma}{r^2 + a^2}\Big(dr - \frac{a\sin^2\theta\,\alpha}{\Sigma}\,d\tilde\phi\Big)^2 + \Sigma\,d\theta^2 + (r^2 + a^2)\sin^2\theta\,d\tilde\phi^2 .$$
*No factor of $\Delta$ survives, so the leaf is smooth through the ergosphere and the horizon. Its volume element is
$\sqrt{\det h} = \Sigma\sin\theta$, independent of $M$: the volume element of flat space in oblate spheroidal
coordinates. At $M = 0$ the leaf is flat space in those coordinates.* (`test_621` P2)

**Theorem 32.3 (the exact curvature).** *At every spin and every $r > 0$,*
$$R(h) = -\frac{4Ma^2r\,P_2(\cos\theta)}{\Sigma^3} = \frac{2Ma^2r\,(1 - 3\cos^2\theta)}{(r^2 + a^2\cos^2\theta)^3}.$$
*Three routes give it: the leaf's own Christoffel symbols; the untwisted Boyer–Lindquist induced metric; and the
vacuum Hamiltonian constraint $R = K_{ij}K^{ij} - K^2$, with $K_{\mu\nu} = \nabla_\mu u_\nu$ computed from the Kerr metric and
pulled back to the leaf. The expansion is $K = \alpha'/\Sigma$.* (`test_621` P3–P4)

**Theorem 32.4 (the content is tensor).** *The leaf is not conformally flat: its Cotton tensor is nonzero (exactly, at
rational points), and vanishes identically at $M = 0$. So the leaf around a spinning hole carries genuine tensor
content, which is neither conformal nor gauge, and it carries it with no meridional drift.* (`test_621` P6)

**Theorem 32.4a (nowhere smoothly realizable).** *With $x = \cos\theta$, the 1-form $d\tilde\phi$ is an eigenvector of
$\mathbb M = -h^{-1}G(h)$ ($\mathbb M^{\tilde\phi}{}_r = \mathbb M^{\tilde\phi}{}_x = 0$; equivalently its metric dual
$h^{-1}d\tilde\phi$ is an eigenvector, while $\partial_{\tilde\phi}$ is not, since $h_{r\tilde\phi} \ne 0$) with eigenvalue $Ma^2r(1 + x^2)/\Sigma^3 > 0$, the meridional block is linear in $M$ at every
order in $a$,*
$$\mathbb M^r{}_r = \frac{3Ma^2r\,[r^2 - 3(r^2 + a^2)x^2 + a^2x^4]}{\Sigma^4}, \qquad \mathbb M^x{}_x = \frac{Ma^2r\,[-3r^2 + (5r^2 + 9a^2)x^2 - 7a^2x^4]}{\Sigma^4},$$
$$\mathbb M^r{}_x = \frac{Ma^2x\,[r^2(7r^2 + 9a^2) - a^2(5r^2 + 3a^2)x^2]}{\Sigma^4}, \qquad \mathbb M^x{}_r = \frac{1 - x^2}{r^2 + a^2}\,\mathbb M^r{}_x,$$
*and*
$$\det\mathbb M = -\frac{M^3a^6r(1 + x^2)}{\Sigma^9(r^2 + a^2)}\Big[3r^2(r^2 + a^2)(3 + x^2) + (4r^4 + 9r^2a^2 + 9a^4)\,x^2(1 - x^2)\Big] < 0$$
*at every point when $a \ne 0$. So no open piece of the leaf is smoothly realizable (Corollary 11.5): its content is
carried by the corrugation, as Corollary 32.6 says.* The trace is $\tfrac12R$, Theorem 32.3. (`test_3014`, `test_3015`;
$\det\mathbb M$, $\mathbb M^{\tilde\phi}{}_{\tilde\phi}$, $\mathbb M^{\tilde\phi}{}_r = 0$ and $R$ also computed here from the metric's own
Christoffel symbols at three rational points, agreeing to 15 digits; `test_687` P1 checks the eigen-1-form exactly.)
Proposition 112.1 writes the leaf as a unit-determinant shear of flat space, and Theorem 112.2 writes its corrugation
down.

**Corollary 32.5 (order by order).**
- $O(a^0)$: the flat Painlevé–Gullstrand leaf.
- $O(a)$: $h_{r\tilde\phi} = -a\sin^2\theta\sqrt{2M/r} + O(a^3)$, which is pure gauge. The twist
  $\tilde\phi = \hat\phi - \tfrac23a\sqrt{2M}\,r^{-3/2}$ removes it, and its orthonormal generator falls as $r^{-1/2}$, so it is
  admissible. Frame dragging at this order changes the chart, not the geometry (Corollary 13.4).
- $O(a^2)$: $R = -4Ma^2P_2(\cos\theta)/r^5$, with zero average over every sphere: pure $\ell = 2$, the lowest multipole
  at which tensor structure exists (Theorem 19.1). Rotation supplies the $\ell = 2$ angular structure; the Möbius chart
  flow of Corollary 21.4 does not, which is why Szekeres carries none.
- $O(a^4)$: $+6Ma^4\cos^2\theta(3\cos^2\theta - 1)/r^7$.
(`test_621` P5)

**Corollary 32.6 (it is admissible).** *The metric content falls as $Ma^2/r^3$ and the curvature as $r^{-5}$, so by
Theorem 18.2 its coarse-grained average vanishes, and no homogeneous shear survives. Read against Schwarzschild's
smooth leaf, what the corrugation carries at $O(a^2)$ is one function, $a^2M(8M - 3r)P_2(\cos\theta)/r^4$ of the radial
metric on the bridge (Proposition 32.7), $a^2/8M^2$ at the horizon, so at this order its slope is far below the
ceiling of Condition 18.1 for every spin.*

**Proposition 32.7 (Kerr's two leaves at a fast horizon).** *Schwarzschild has two smooth leaves: the flat
Painlevé–Gullstrand leaf of dust falling from rest, and Flamm's leaf of the observers at rest (W7's bridge). Kerr's
leaves are each of them plus spin: Doran's leaf (Proposition 32.2), and the Boyer–Lindquist slice, the rest spaces of
the observers who do not rotate relative to infinity,*
$$h = \frac{4\Sigma}{\rho^2 + r_+ - r_-}\,d\rho^2 + \Sigma\,d\theta^2 + \frac{A\sin^2\theta}{\Sigma}\,d\phi^2, \qquad r = r_+ + \rho^2, \quad A = (r^2 + a^2)^2 - a^2\Delta\sin^2\theta,$$
*smooth through its throat $\rho = 0$. Here $r_\pm = M \pm \sqrt{M^2 - a^2}$ and $\Sigma_+ = r_+^2 + a^2\cos^2\theta$.*
1. *The infalling leaf crosses the horizon of every Kerr hole, $0 \le a \le M$ (Proposition 32.2), and its section
   $r = r_+$ is Smarr's horizon, $\Sigma_+\,d\theta^2 + (r_+^2 + a^2)^2\sin^2\theta\,d\tilde\phi^2/\Sigma_+$, as every
   cross-section of the horizon is. It is outside the Gauss gate at every point for every $a \ne 0$ (Theorem 32.4a,
   recomputed at $r_+$ for $a/M = \tfrac12, \tfrac{\sqrt3}2, 0.9, 0.998, 1$), so its flat base takes none of the spin
   and the corrugation carries all of it, at every spin alike.*
2. *The bridge has Smarr's horizon as its throat, and the throat is totally geodesic, so the sectional curvature of
   its plane is Smarr's Gauss curvature*
   $$K_S = \frac{(r_+^2 + a^2)(r_+^2 - 3a^2\cos^2\theta)}{\Sigma_+^3}.$$
   *At the throat $\mathbb M = \mathrm{diag}\big(K_S,\ \tfrac12(R - K_S),\ -\tfrac12K_S\big)$ in $(\rho, \theta, \phi)$, so*
   $$\det\mathbb M = \tfrac14K_S^2\,(K_S - R).$$
   *The slice is maximal, so $R = |K|^2 \ge 0$, and $R$ vanishes at the throat's poles, where*
   $$\det\mathbb M = \frac{K_S^3}{4} = \frac{(r_+^2 - 3a^2)^3}{4(r_+^2 + a^2)^6}.$$
3. *So the bridge is inside the Gauss gate everywhere for $a < (\sqrt3/2)M$, and there, with $R \ge 0$, TT-elliptic
   (§88.2, ledger row 172). At $a = (\sqrt3/2)M$ the throat's poles reach the gate's edge; above it a polar cap of the
   throat leaves the gate, reaching lower latitudes as $a$ grows and the equator only at $a = M$, where $R = K_S$ there.*
4. *At $O(a^2)$ about Flamm's embedding $X = ((2M + \rho^2)\,\omega,\ \sqrt{8M}\,\rho)$ the spin splits into a
   relabelling, a lift along Flamm's normal, and what is left. The $\ell = 0$ part and three of the four $\ell = 2$
   components are taken by the relabelling $Y = Z_2P_2\,\partial_\rho + W_2\,\partial_\theta P_2\,\partial_\theta$ and the
   lift $U_2P_2$,*
   $$W_2 = -\frac{4M + \rho^2}{6r^3}, \qquad Z_2 = -\frac{\rho\,(5M + \rho^2)}{6r^3}, \qquad U_2 = -\frac{\sqrt{2M}\,(4M + \rho^2)}{2r^{5/2}},$$
   *regular through the throat, and one function is left for the corrugation, $a^2c\,P_2(\cos\theta)\,d\rho^2$ with*
   $$\frac{c}{g_{\rho\rho}} = \frac{M(8M - 3r)}{r^4}: \qquad \frac{a^2}{8M^2}\ \text{at the throat}, \qquad -\frac{3Ma^2}{r^3}\ \text{far out}.$$
   *Without the lift, as over a flat base, the $\ell = 2$ trace is not taken.*

(`test_679` P1–P6, C1–C3: the throat in closed form, the gate checked over the bridge out to $r \approx 38M$ at eleven
spins; Gemini's `test_3061` for the horizon section.)

So Kerr is Schwarzschild plus spin on either leaf, and what the spin costs the corrugation depends on the smooth leaf
it rides. On the infalling leaf the base is flat and takes nothing: the whole of the spin is corrugation, at every
spin, and Smarr's value leaves no mark. On the bridge the base is Flamm's curved leaf, whose lift takes all but one
function, and Smarr's spin is where the leaf itself changes. Its throat is Smarr's surface; a totally geodesic
surface's Gauss curvature is the normal eigenvalue of $\mathbb M$; and the poles carry no scalar curvature, so there
$\det\mathbb M = K_S^3/4$. The horizon surface alone embeds in $E^4$ at every spin (Frolov 2006); what Smarr's sign
marks in $E^4$ is the Gauss gate of the leaf whose throat it is. On the infalling leaf the corrugation stays under
Condition 18.1 at every spin below $a = M$ (Proposition 32.8); in the bridge's polar cap above $(\sqrt3/2)M$, beyond
$O(a^2)$, it is ledger row 80's open part (§72).

**Proposition 32.8 (the infalling leaf under the ceiling at every spin).** *Pull the flat base back by the radial map
and the twist*
$$d\tilde r = \frac{dr}{\sqrt{1 + b^2}},\quad \tilde r(r_+) = r_+, \qquad d\tilde\phi = d\hat\phi + w\,dr, \qquad
b^2 = \frac{2Ma^2}{r(r^2 + a^2)},\quad w = \frac{r\,b}{(r^2 + a^2)(1 + b^2)},$$
*the base being flat space in oblate spheroidal coordinates $(\tilde r, \theta, \hat\phi)$; $w \to a\sqrt{2M}\,r^{-5/2}$
is Corollary 32.5's pure-gauge twist. Then Proposition 32.2's leaf is strictly short over the base on $r \ge r_+$ at
every spin. On the $(r, \tilde\phi)$ block, with $\kappa^2 = r^2\sin^2\theta/\Sigma \in [0, 1]$,*
$$\det\big(g_{\rm base}^{-1}h\big) = 1 + b^2, \qquad (\lambda_1 - 1)(\lambda_2 - 1) = \frac{b^4\kappa^2(1 - \kappa^2)}{1 + b^2} \ge 0,$$
*so both eigenvalues are at least 1 and the trace excess lies in $[0, b^2]$. The corrugation's slope $s$,
$s^2 = \mathrm{tr}(g_{\rm base}^{-1}h) - 3$, satisfies*
$$s \le \frac{a}{r_+} = \frac{a}{M + \sqrt{M^2 - a^2}} < 1 \qquad (0 \le a < M),$$
*with equality at the horizon's equator, where $b^2(r_+) = a^2/r_+^2$ and the deficit is rank one and azimuthal. So on
the infalling leaf the corrugation stays inside Condition 18.1 at every sub-extremal spin, at $1/\sqrt3$ at Smarr's
spin, and reaches the ceiling only at $a = M$.* (Gemini's `test_3064` P1–P3, over a round $S^3(a_c)$ of radius
$10^5M$; `test_689` independently over the flat base, $r_+ \le r \le 60M$ at eight spins to $a = 0.999M$: smallest
eigenvalue 1, $s \le a/r_+$ attained at the horizon's equator, the block identities to 50 digits; controls: without the
twist the leaf is not short, and Theorem 112.2's uniformly scaled base needs $s = 1.81$ at $a = 0.9M$, against $0.63$.)

The slope over the adapted base is Proposition 112.1's shear bound $\beta \le a/r_+$. The twist takes the frame
dragging and the radial map the radial compression; what is left for the corrugation is the shear, largest at the
horizon's equator. Over the round $S^3(a_c)$ leaf of a closed universe the base's curvature shortens it further
($\operatorname{sinc}(\rho/a_c) \le 1$) and adds $O(r^2/a_c^2)$ to the slope (`test_3064` P2–P3).

**Remark 32.9 (a rotating star over the same base).** *For a star of mass $M$, spin $\chi = J/M^2$, radius $R$ and
quadrupole $Q = -\bar q\chi^2M^3$ ($\bar q \ge 1$), take the same base with the polar compression absorbed at the surface,
$\tilde r(R) = R\sqrt{1 + cK(R)}$, $c = \tfrac54(\bar q - 1)\chi^2$. The exterior is strictly short, its corrugation
carries the whole quadrupole ($\det\mathbb M = Q^3\det\mathbb M_{\rm closed} < 0$, Proposition 33.4), and the drift
reads the excess $Q - Q_{\rm Kerr}$ (Theorem 33.2). At $R = 5.5M$, $\chi = 0.4$ the slope is $0.04$–$0.27$ for
$\bar q = 1$–$8$.* (`test_3064` P4, C3.) Over this base, Condition 18.1 bounds a compact body's excess quadrupole:
the slope reaches 1 at $R = 2.47M$–$3.69M$ for the four neutron-star models of `test_3067` P3–P4 (Gemini's Step 4,
Theorem 3, in `working docs/current/kerr_pappas_14dec26/`).

**Remark 32.10 (toward $a = M$ on a curved base: a lead).** *Over the flat base the slope touches the ceiling at
$a = M$, on the horizon's equator (Proposition 32.8). A curved base can lower it. The pure-$r$ twist
$d\hat\phi = d\tilde\phi - \tfrac12\,a\sqrt{2Mr}\,(r^2 + a^2)^{-3/2}\,dr$ is independent of $\theta$, because
$\beta e_1^0 = a\sqrt{2Mr}\,(r^2 + a^2)^{-3/2}\,dr$ times $e_3^0/d\tilde\phi$, and it takes Proposition 112.1's shear form to
$H_{ab}(\beta)\,\hat e^a\hat e^b + (e_2^0)^2$ on the $(e_1^0, \hat e_3)$ block, with*
$$H(\beta) = \begin{pmatrix}1 - \tfrac34\beta^2 + \tfrac14\beta^4 & \tfrac12\beta(\beta^2 - 1)\\[2pt]
\tfrac12\beta(\beta^2 - 1) & 1 + \beta^2\end{pmatrix},\qquad \det H = 1,$$
*unsheared at $\beta = 1$. Take an axisymmetric base in $E^4$ whose azimuthal radius is $c$ times Smarr's, with
$c^2 = 16/27$, the largest for which its meridian fits ($\max(R'_{\rm Smarr})^2/\Sigma_+ = 27/16$ at $\cos^2\theta = 1/3$),
and which matches $h$ along $\theta$ and along the lower $(r, \hat\phi)$ direction. The deficit is then rank one, with
stretch $1/D(\beta^2)$, $D(u) = \tfrac{16}{27}\big(1 - \tfrac4{11}u(1 - u)^2\big)$, at most $8019/4496$: slope
$\sqrt{3523/4496} = 0.885$ at $a = M$. Such a base needs the $(r, \theta)$ metric less $dR^2$ to be flat, one more
equation, which is the step left; with it the infalling leaf sits strictly inside Condition 18.1 at $a = M$ itself.*
(`test_706`; the bridge's polar cap is row 80's open part. From AI Studio's Exploration 5,
`working docs/current/ai_studio_audit_24dec26/`.)

---

## §33. A slowly rotating star [E4]

**Proposition 33.1 (the truncated metric's drift is spurious).** *For the first-order frame-dragging metric*
$$ds^2 = -f\,dt^2 + f^{-1}dr^2 + r^2d\Omega^2 - \frac{4J}{r}\sin^2\theta\,dt\,d\phi, \qquad f = 1 - \frac{2M}{r},$$
*the $J^2$ coefficient of $g^{tt}$ is $+4\sin^2\theta/f^2r^4$, so the Hamilton–Jacobi equation needs $W = W_0 + J^2W_2$ with
$W_2 = -2\sin^2\theta\,I(r)$, $I' = 1/f^2r^4\sqrt{1 - f}$. This metric differs from Kerr's at $O(a^2)$ in $g_{tt}$, $g_{rr}$,
$g_{\theta\theta}$ and $g_{\phi\phi}$; with those terms restored the $\theta$-dependent source cancels (Proposition 32.1).*
(`test_604` P3–P5)

So any second-order effect must be computed in Kerr's metric or, for a star, in Hartle and Thorne's.

To $O(J^2)$ the exterior of a slowly rotating star is Kerr's to $O(a^2)$, $a = J/M$, plus a static quadrupole
perturbation of Schwarzschild with amplitude $c = -\tfrac54(Q - Q_{\rm Kerr})/M^3$, $Q_{\rm Kerr} = -J^2/M$ (Hartle and
Thorne 1968, in the form of Abramowicz et al. 2003). With $x = r/M - 1$ and $Q_2^m$ the associated Legendre functions of
the second kind,
$$g_{tt} = -f(1 + cAP_2), \quad g_{rr} = f^{-1}(1 - cAP_2), \quad g_{\theta\theta} = r^2(1 + cKP_2), \quad g_{\phi\phi} = \sin^2\theta\,g_{\theta\theta},$$
$$A = Q_2^2(x), \qquad K = \frac{2M}{\sqrt{r(r - 2M)}}\,Q_2^1(x) - Q_2^2(x),$$
which solves the linearised vacuum equations exactly (`test_619` P1); at large $r$ the $g_{tt}$ perturbation tends to
$+2(Q - Q_{\rm Kerr})P_2/r^3$, the potential of the excess quadrupole (`test_619` P5). The Hartle–Thorne to
Boyer–Lindquist change of coordinates is built from $M$ and $a$ alone, so acting on the quadrupole term, which is
already $O(J^2)$, it contributes only at $O(J^4)$: to $O(J^2)$ the whole exterior is written in one chart, Kerr's part in
Boyer–Lindquist form and the quadrupole in Regge–Wheeler gauge.

**Theorem 33.2 (the star's drift measures the no-hair deficit).** *To $O(J^2)$ the free-fall congruence around the star is
$S = t + W_0^{\rm Kerr}(r) + c\,w(r)P_2(\cos\theta)$ with*
$$w'(r) = -\frac{A(r)\,(2 - f)}{2f\sqrt{1 - f}},$$
*and its meridional component is $u_\theta = \tfrac32\,c\,w(r)\sin2\theta \propto Q - Q_{\rm Kerr}$. It vanishes identically if and
only if $Q = -J^2/M$, that is, if and only if the exterior is Kerr's to $O(J^2)$. The angular function $K$ does not enter at
this order. At large $r$, $w'$ tends to the Newtonian Hamilton–Jacobi value $-A/2\sqrt{2M/r}$ for dust falling in the
quadrupole potential, with the exact ratio $(1 + 2M/r)/(1 - 2M/r)$.* (`test_619` P2–P3)

So the leaf around a star is Kerr's leaf (§32), with its tensor content, plus the excess quadrupole's tangential pull on
the infalling dust. For a neutron star $Q$ is several times $Q_{\rm Kerr}$, so the drift is real and of order $J^2$.

**The leaf stays radially flat** (`test_3016` P5). Solving the eikonal equation as an exact first-order jet in $c$
returns Theorem 33.2's $w'$, and the leaf's radial component $h_{rr} = g_{rr} + g_{tt}(\partial_rS)^2$ is $1 + 0\cdot c$.
The reason is one line. Whenever $g_{tt}g_{rr} = -1$, the radial eikonal gives $(\partial_rS)^2 = (1 - N^2)/N^4$ with
$N^2 = -g_{tt}$, and then $h_{rr} = 1$ exactly: the Painlevé–Gullstrand leaf's flat radial direction. Schwarzschild's
mass keeps $g_{tt}g_{rr} = -1$, and so does the Hartle–Thorne quadrupole at $O(c)$; a perturbation that breaks the
product, $g_{rr} = f^{-1}(1 - \tfrac32cAP_2)$, leaves $h_{rr}^{(1)} = -\tfrac12AP_2$ (control). So the excess quadrupole
reaches the leaf through its angular directions and the drift, and the leaf's radial line element stays Euclidean.
At large $r$, with $u = M/(r - M)$, $A = Q_2^2 = \tfrac85u^3 + \tfrac{64}{35}u^5 + O(u^7)$ and
$K = -\tfrac85u^3 + \tfrac45u^4 + O(u^5)$: the series behind Theorem 33.2's limit (P6).

**Proposition 33.4 (the far leaf reads the quadrupole).** *At $O(1/r^5)$ the leaf's curvature endomorphism
$\mathbb M = -G$ is the mass quadrupole $Q$ times one closed form $\mathbb M_{\rm closed}(r, x)$, $x = \cos\theta$, the same
for every slowly rotating body: the Hartle–Thorne proper-time leaf, for any $Q$, and Kerr's Doran leaf, with
$Q = Q_{\rm Kerr}$, agree in all nine components. Its invariants are $R = 4QP_2(x)/r^5$, which is §32's exact
$R = -4Ma^2rP_2/\Sigma^3$ at large $r$, now for every $Q$, and*
$$\det\mathbb M_{\rm closed} = \frac{(1 + x^2)(9 + 7x^2 - 4x^4)}{r^{15}},$$
*whose numerator is at least 9 on $[-1, 1]$.* (`test_3016` P7; reversing the sign of the leaf's shift term breaks the
match, control.)

So far from any rotating body the leaf's curvature reads the whole quadrupole, whatever carries it, as the multipole
moments fix the far field in general relativity; the drift of Theorem 33.2 reads the excess $Q - Q_{\rm Kerr}$, the part
that tells a star from a black hole.

**Proposition 33.5 (every multipole on the free-fall leaf).** *In the weak-field exterior of a body with mass multipoles
$M_\ell$ and spin multipoles $S_\ell$:*
1. *A mass multipole keeps $h_{rr} = 1$ and enters the leaf through the free-fall slip
   $h_{r\theta} = \tfrac{2}{2\ell - 1}M_\ell\,\partial_\theta P_\ell/r^\ell$, with scalar curvature*
   $$R^{(M_\ell)} = \frac{6\ell(\ell - 1)}{2\ell - 1}\,\frac{M_\ell P_\ell(\cos\theta)}{r^{\ell + 3}}$$
   *for every $\ell$ ($\ell = 2$: Proposition 33.4's $4QP_2/r^5$; $\ell = 4$: $\tfrac{72}{7}M_4P_4/r^7$), because the angular
   part gives $-2\ell(\ell - 1)$ and the slip $2\ell(\ell - 1)(\ell + 1)\cdot\tfrac{2}{2\ell - 1}$, and
   $-(2\ell - 1) + 2(\ell + 1) = 3$. Its $\mathbb M$ is block-diagonal in $(r, \theta)\oplus(\phi)$ and its Cotton–York tensor
   off-diagonal in $(r\phi, \theta\phi)$. Unlike $\ell = 2$, the hexadecapole's $\det\mathbb M$ changes sign, at
   $\sin^2\theta_* = (8 - 2\sqrt2)/7$ ($\theta_* \approx 59.3^\circ$).*
2. *The spin dipole is pure gauge (Corollary 32.5). Every higher spin multipole $S_\ell$, $\ell = 3, 5, \ldots$, enters
   through $h_{r\phi} = \tfrac2\ell\sqrt{2M}\,S_\ell\sin^2\theta\,P_\ell'(\cos\theta)/r^{\ell + 1/2}$ and is not gauge: the leaf
   stays scalar-flat with an off-diagonal $\mathbb M$,*
   $$M_{\hat r\hat\phi}^{(S_\ell)} = -\frac{(\ell + 2)(\ell - 1)}{\ell}\,P_\ell^1\,\frac{\sqrt{2M}\,S_\ell}{r^{\ell + 7/2}}, \qquad
   M_{\hat\theta\hat\phi}^{(S_\ell)} = -\frac{2\ell + 1}{2\ell}\,P_\ell^2\,\frac{\sqrt{2M}\,S_\ell}{r^{\ell + 7/2}},$$
   *and a block-diagonal Cotton–York tensor. So mass and spin multipoles exchange the Einstein and Cotton–York blocks,
   and $S_3$ reaches the leaf at $r^{-13/2}$, ahead of $M_4$ at $r^{-7}$, though it cannot enter the dust drift
   linearly.*

(Gemini's `test_3067` P1–P2, C1–C2, by the linearised curvature; `test_690` independently, by the full Ricci scalar
of the perturbed metric: $\ell = 1, 2, 3, 4, 6$, the spin dipole's Ricci tensor zero and $S_3$'s not; control: without
the slip $\ell = 4$ gives $-24$, not $\tfrac{72}7$.) In York's split on the round leaf the quadrupole order $J^2$ lights
the polar TT modes and the order $J^3$, through $3Qa - 5S_3$, the axial ones (the Pappas note's `test_3069` P5).

**Remark 33.6 (Codazzi's obstruction and the seam on a rotating body's leaf).** *With
$\mathbb M = QA_5/r^5 + M\Delta M_2A_6/r^6$ (Proposition 33.4 and the excess quadrupole $\Delta M_2 = Q - Q_{\rm Kerr}$),
the dual of MA Proposition 8.1's root-free Rivertz tensor lives in the $(r\phi, \theta\phi)$ block: at $r^{-16}$ it reads
the total $Q^3$,*
$$W^{(16)}_{r\phi} = \frac{Q^3}{r^{16}}\,x\sin\theta\,(24\sin^4\theta - 95\sin^2\theta + 92), \qquad
W^{(16)}_{\theta\phi} = \frac{3Q^3}{2r^{16}}\sin^2\theta\,(\sin^2\theta - 2)(12\sin^2\theta - 23),$$
*and at $r^{-17}$ it vanishes for Kerr and reads $MQ^2\Delta M_2$, with $W^{(17)}_{\theta\phi}/W^{(16)}_{\theta\phi} =
\tfrac{992}{55}\,M\Delta M_2/(Qr)$ on the equator. On a closed leaf of radius $R_0$, at leading order $\mathbb M_{\rm bg} + \mathbb M_{\rm rot}$ with
$\mathbb M_{\rm bg} = R_0^{-2}I$ is positive outside*
$$r_{\rm seam}(\theta) = \Big[\big(2\cos^2\theta + \sqrt{7\cos^2\theta + 9}\big)\,\lvert Q\rvert R_0^2\Big]^{1/5}$$
*for an oblate body, and reaches $\det\mathbb M = 0$ there with rank 2, first at the poles, $(6\lvert Q\rvert R_0^2)^{1/5}$, and
last on the equator, $(3\lvert Q\rvert R_0^2)^{1/5}$; by MA Proposition 8.2(1) no realizable metric has a rank-2 zero, so a
smooth realization cannot reach the seam and the corrugation starts outside $(6\lvert Q\rvert R_0^2)^{1/5}$.* (Gemini's `test_3070` P2, P4, C2–C3.) On Kerr's equator
$\mathbb M = (Ma^2/r^5)\,\mathrm{diag}(3, -3, 1)$ at every $r$ (Theorem 32.4a at $x = 0$); as mathematics on MA's
Lorentzian branch this puts Kerr's equator on the TT-characteristic wall, which a star's $\Delta M_2 < 0$ leaves
(`test_3070` P1). The leaf itself is in $E^4$, where this content is the corrugation (Theorem 32.4a).

**Proposition 33.3 (inside the star: the frame-dragging weight is the inverse focusing).** *For a static star,
$ds^2 = -e^\nu dt^2 + e^\lambda dr^2 + r^2d\Omega^2$, the lapse factorises as $N = N_{\rm tilt}F$, with
$N_{\rm tilt} = e^{-\lambda/2}$ the tilt of the Flamm embedding and $F = \exp(-4\pi G\int_r^R r'g_{rr}(\rho + p)\,dr')$ the
focusing of radial light. Hartle's weight is $j = e^{-(\nu + \lambda)/2} = 1/(N\sqrt{g_{rr}}) = 1/F$:*
$$(\ln j)' = -4\pi G\,r\,g_{rr}(\rho + p) = -(\ln F)',$$
*so the second term of Hartle's equation is $-16\pi G\,g_{rr}(\rho + p)\,j\,\bar\omega$: the momentum $(\rho + p)(\Omega - \omega)$
that drags frames, weighted by the inverse focusing.* (`test_620`)

The $\rho + p$ that slows static clocks below the tilt is the same $\rho + p$ that carries the momentum dragging the
frames, and the same factor $F$ appears in both, once as a product and once as a reciprocal.

---

# Part 9 — Horizons, collapse and the Big Bang

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 107 | the static leaf caps at the horizon; collapsing dust threads it and is stopped by the density cap, with no singularity | derived | — |
| 108 | the surface gravity is the Flamm profile's vertex curvature; the temperature is the full turn of the advance plane | derived | — |
| 109 | the Big Bang is the stack's first leaf; a horizon is the edge of a leaf | derived | — |
| 182 | the collapse's ladder: on the closed leaf every rung rises with $W_3 = 2\pi^2$; the first law at the dust cap's temperature $1/2\pi a_{\rm in}$; the Alexandrov–Fenchel deficit rises; the entropy rung gains more than $4\pi GM^2$ | derived | the three-piece leaf (cosmic cap, Flamm collar, dust cap) in closed form; the ladder (§81) |

## §28. The leaf boundary at a horizon

**Proposition 28.1 (the static family).** For a static exterior, the advance–normal overlap is the lapse $N = \sqrt{f} = \sqrt{1-2M/r}$ (Proposition 25.7), which vanishes at $r = 2M$.

**Theorem 28.2 (the cap).** The static leaf family does not continue through the horizon. As $r \to 2M$ the overlap $\sqrt f \to 0$, and below $r = 2M$ general relativity's $f$ is negative: the static Killing vector there is spacelike, so **there is no static congruence and hence no static matter whose proper time could define a leaf**. The family terminates because the object that defines it does.

*(Below $r = 2M$, $\sqrt f$ does not change sign; it becomes imaginary, the quarter turn of §46. The statement above is also Corollary 29.3's: the two regions are distinguished by whether matter is present to define proper time.)*

**Remark 28.3 (scope).** Theorem 28.2 is a statement about the *static* leaf family, the proper-time foliation of a static exterior. Collapsing matter has its own leaves, labelled by the dust's proper time (§29).

**Remark 28.4 (the turning point, the inflection, and where each branch lives).** On a
spherically symmetric leaf, a hypersurface of revolution with profile $(R(l), Z(l))$ and
$R'^2 + Z'^2 = 1$, the adjugate is $\mathbb M = \mathrm{diag}(Q,P,P)$ with
$$Q = \frac{1-R'^2}{R^2} = \kappa_{\rm sph}^2, \qquad P = -\frac{R''}{R} = \kappa_{\rm mer}\kappa_{\rm sph},$$
and the advance–normal overlap is $\lvert n\cdot\hat w\rvert = R'$, the cosine of the
profile's tilt; for a static exterior it is the lapse $\sqrt f$ of Proposition 25.7. Two
points of the profile are therefore distinct. The **turning point** $R' = 0$ is where the
leaf is edge-on to the advance and the lapse vanishes: the horizon of Proposition 28.1. It
is not degenerate. [OS] Read after OS, this is GR's time-symmetric case (the leaf is a mirror
leaf); off it the turning-point condition picks up the rate $\dot R$ at which the sphere radius
changes along the advance, and becomes $2\dot R/R + 2k = 0$ (`test_260`'s family, locally Schwarzschild–AdS). On the Flamm leaf $Q = 1/4M^2$, $P = -1/8M^2$ and
$\det\mathbb M = 1/(256M^6) > 0$, so the throat lies in the indefinite branch, and
$\lvert\kappa_{\rm mer}\rvert = R''$ there is the surface gravity of Proposition 30.1. The
**inflection** $R'' = 0$ is the degenerate sphere, where the overlap is stationary. Read
statically through the Hamiltonian constraint, $R'^2 = 1 - 2Gm/R$ gives
$$Q = \tfrac{8\pi G}{3}\,\bar\rho, \qquad P = 4\pi G\big(\rho - \tfrac13\bar\rho\big),$$
with $\bar\rho$ the mean density inside $R$: the leaf is convex where $\rho > \bar\rho/3$ and
indefinite where $\rho < \bar\rho/3$. Uniform matter keeps it convex; concentration makes the
indefinite zone. A point lump on the round leaf of radius $a$,
$R'^2 = 1 - 2M/R - R^2/a^2$, has $P = 1/a^2 - M/R^3$: indefinite inside $R_*^3 = Ma^2$ and
convex outside, with $R_*$ on the leaf iff $27M^2 < a^2$. The degenerate sphere is the seam
where the lump's funnel turns back into the round leaf. This leaf is the
$t = \mathrm{const}$ slice of Kottler with $\Lambda = 3/a^2$, and there
$R_* = (3GM/\Lambda)^{1/3}$ is the static radius of general relativity, where the lapse
peaks and the lump's pull equals the cosmic push. `test_261`.

*Pointer.* Every isolated lump has the seam $P = 0$ near its edge (Proposition 39.6), and the branch there is Corollary 39.3.

*See also §46, §65, §67.*

---

## §29. Collapse

**Proposition 29.1.** For pressureless collapse, the leaves are labelled by the dust's own proper time and the admissibility gate is a function of the shell *label*, not of the areal radius. The gate therefore does not register $r = 2M$, and the leaves thread the horizon without incident.

**Corollary 29.2.** The collapsing matter does not reach a singularity: the kernel caps its density below $\sigma$ (Proposition 40.3), and the walled cap is reached only behind a horizon (§76): untrapped dust takes under a fifth of the advance stiffness from every walled mode. A cloud too light to be trapped runs through general relativity's crash time with the measure intact, and a heavier one meets the cap behind a horizon, whose end is Proposition 41.5's final burst.

**Corollary 29.3 (the two families).** Theorem 28.2 and Proposition 29.1 concern different foliations of different configurations, distinguished by whether matter is present to define proper time. A static exterior has static matter and caps at the horizon; collapsing dust threads it and is stopped by the density cap, with no singularity (Corollary 29.2). Definition 1.1 tells the two apart.

**Proposition 29.4 (the collapse's ladder).** [E4] *Let dust of mass $M$ collapse on the closed leaf $S^3(a)$
(Oppenheimer–Snyder). At each stage the leaf is three pieces: the cosmic cap of $S^3(a)$ outside the dust's shell at
areal radius $R_0 = (2Ma^2)^{1/3}$, the Flamm collar from $R_0$ down to the star's surface $R_s$, and the dust's own cap
of $S^3(a_{\rm in})$, $a_{\rm in} = 2M/x^3$ with $x = \sqrt{2M/R_s}$. As $R_s$ falls:*
1. *$W_3 = 2\pi^2$ throughout, the leaf staying $S^3$, and every other rung rises: $dW_k/dx = C_kg(x)$ with
   $C_0 = 48\pi M^3/x^7$, $C_1 = 48\pi M^2/x^4$, $C_2 = 12\pi M/x$ and one common factor*
   $$g(x) = \frac2{\sqrt{1 - x^2}} - \frac{3(\arcsin x - x\sqrt{1 - x^2})}{x^3} > 0;$$
2. *the ladder's first law holds along the collapse at the dust cap's ladder temperature,
   $dE/dS = (dW_2/4\pi G)/(dW_1/4G) = 1/2\pi a_{\rm in}$ (§81);*
3. *the Alexandrov–Fenchel deficit rises, $d(W_2^2 - 3W_1W_3)/dx = 12\pi^2(dW_2/dx)(\bar h - a_{\rm in}) > 0$ with
   $\bar h = W_2/6\pi^2$;*
4. *by the time the surface reaches $r = 2M$, the leaf's entropy rung has gained more than the hole's area entropy,
   $\Delta W_1/4G > 4\pi GM^2$.*

(`test_3033` P12: the collar's integrals in closed form, checked by quadrature; the derivatives at six stages.) The
collapse carries the ladder's thermodynamics with it: the collar's contributions share the dust cap's factor, so the
first law reads the dust cap's temperature, the leaf moves away from round as the lump forms, and the entropy it gains
on the way down exceeds what the horizon will carry.

---

## §30. Thermal periodicity from the leaf's shape

**Standard treatment.** In the conventional Euclidean approach, the Euclidean Schwarzschild solution has a conical singularity at $r = 2M$ unless the Euclidean time coordinate is identified with period
$$\beta = 8\pi M,$$
from which the Hawking temperature $T = 1/\beta$ is read off. The identification is imposed to remove the conical defect.

**Proposition 30.1 (the surface gravity as a profile curvature).** Embedding the spatial Schwarzschild slice as a surface of revolution in $E^4$ with profile $Z'^2 = 1/f - 1$ gives $Z = 2\sqrt{2M(r-2M)}$, so $r(Z) = 2M + Z^2/8M$, a parabola whose vertex is a smooth minimum for every $M$; the throat is a two-sphere of radius $2M$, not a point. For any $f$ with a simple zero at $r_+$, writing $f \approx 2\kappa(r-r_+)$ near the horizon gives $r = r_+ + (\kappa/2)Z^2$, so the curvature of the profile curve at its vertex equals $\kappa = f'(r_+)/2$ exactly: **the surface gravity is the curvature of the leaf's profile in flat $E^4$**. For Schwarzschild this is $1/4M$, with osculating circumference $8\pi M$; for Reissner–Nordström it is $(r_+-r_-)/2r_+^2$, giving $\beta = 4\pi r_+^2/(r_+-r_-)$ and reducing to $8\pi M$ as $r_- \to 0$, by the same identity, which holds at any simple zero.

**The period is one full turn in the plane of the advance.** [E4] The Euclidean section's polar plane at the horizon is a real plane of $E^4$: the plane of the advance, spanned by the observer's normal and the radial direction, in which $i$ is the quarter turn (§46). Its radial axis is an exact leaf quantity: $\rho = \int dr/\sqrt f$ is the proper radial distance within the leaf and the arc length of the profile curve, since $\int\sqrt{\Phi'^2+Z'^2}\,dr = \int\sqrt{g_{rr}}\,dr$, with no near-horizon limit needed for either identity. Its angle is the rotation in that plane, at the rate $\kappa$ the profile's vertex curvature sets. A plane of flat $E^4$ closes after one full turn with no conical defect, so the period is $2\pi/\kappa$, the osculating circumference of the profile: $\beta = 8\pi M$ for Schwarzschild. Nothing is imposed, on the leaf or on the section. [OS] The horizon is the quarter turn of the same rotation (§46), and the reconstructed temperature is $T = \kappa/2\pi$.

Theorem 28.2 stands: the horizon is a one-sided boundary of the leaf, and the leaf does not close there. The periodicity belongs to the plane of the advance, not to a termination of the leaf.

**Corollary 30.2.** The periodicity is the full turn of the plane of the advance, not an identification imposed on a coordinate, and its scale $\kappa$ is the shape of the leaf in flat space. The temperature follows from the geometry of the leaf rather than from a convention about a variable declared unphysical.

*Pointer.* The Flamm leaf as the Einstein–Rosen bridge, its entropy, the Page curve and the end of evaporation are §41.

*See also §64.*

---

## §31. The Big Bang

**Proposition 31.1.** In the stack picture the Big Bang is *where the stack begins*: the first leaf, degenerate. It is a **time**, not a place, and nothing is singular about the surrounding geometry — the stack simply has a first element.

**Corollary 31.2.** Together with Theorem 28.2, general relativity's two singularity types acquire structural readings: the Big Bang is the beginning of the stack, and a horizon is the edge of a leaf.

**Remark 31.3 (what the first leaves must supply to the scalar spectrum).** *The lift of a
leaf, $\zeta = \delta\ln a$, has dimension zero under the dilatations of $E^4$. A uniform
lift is exactly a move along the stack, to the next leaf, and an $\ell = 1$ lift is a
translation, so the observable lift starts at $\ell = 2$. A lift with no built-in scale is
flat on $S^3$: the zonal coefficients of $-\ln|x-y|$ are $1/\lambda_\ell$, which gives
$\Delta^2(n) = n^2/(n^2-1)$ with $n = \ell+1$, and $S^3$ alone tilts it by $-2/(n^2-1)$, below
$10^{-7}$ at CMB scales. Births at the slope wall, $\Lambda a_\ell = \sqrt{\lambda_\ell}$, do
not tilt it, since every mode meets the wall at the same physical wavenumber. The observed
tilt therefore has to be a drift of the birth amplitude with the leaf radius, about $-0.035$
per e-fold near $a \approx 10^3\ell_p$, where the pivot scale is born. A mode born at the wall
is inside the Hubble radius unless $H > \Lambda$ at its birth, so super-horizon initial
conditions have to come from a later accelerated stage or from the Euclidean leaf-wide
correlation. The corrugation's own lift is blue, $n_s = 3$ (`test_263`). If the lift is the
leaf dented by matter, read statically ($R = 16\pi G\rho$, which on a spherical leaf is
$2Q + 4P$), a density lump in mode $\ell$ dents the leaf by
$\zeta_\ell = 4\pi G a^2\,\delta\rho_\ell/(\lambda_\ell - 3)$. That is Poisson's equation on small
scales, with no dipole on a closed leaf and the round leaf's Jacobi operator, which is GR's
closed-universe operator $(\nabla^2 + 3K)$, exact on the reflection leaf, with $\ell = 1$ GR's
$n = 2$ gauge mode (`test_298`); to first order
the dent only rescales the leaf's metric (`test_271`). A flat dent therefore needs
Harrison–Zel'dovich lumps, $P_{\delta\rho}\propto k$. The leaf's own vacuum gives
lumps that start at $k^2$, since the vacuum's Ward identity removes
the $k^0$ term, so its dent is blue, $n_s - 1 \ge 1$. The area law that caps of the leaf show,
$\mathrm{Var}\sim L_{\max}^4\times$ area, comes from the caps' edges, not from lumps on the
caps' own scale. A temperature gives white-noise lumps and a red dent, $n_s = 0$ (`test_264`,
`test_271`). The first leaves
are round: below $\Lambda a = \sqrt8$ only the gauge modes $\ell = 0, 1$ fit under the wall.
Lumpiness peaks near $\zeta_{\rm rms} = 0.4$ just after and fades as $\sqrt2/\Lambda a$, and
the stack forgets a lump as $(a'/a)^{\ell+1}$, so each leaf carries only its own lift. A
bounce leaf, if a volume term is allowed, keeps every $\ell \ge 2$ with weight
$1/((\ell-1)(\ell+3))$ and is blue (`test_265`). The flat target is the Green function of the
stage's fourth-order operator. On the stack $r^4\Delta^2 =
(-\partial_u^2+\ell^2)(-\partial_u^2+(\ell+2)^2)$ carries no factor of $a$, and on a leaf it
gives $1/(4n\lambda_\ell)$, which is $-\ln|x-y|$ exactly; the stage field's own $\Delta$ gives
$1/(2n)$ and $n_s = 3$. $\Delta^2$ is the flat Paneitz operator, which the trace anomaly
induces for a conformal factor with the Euler coefficient in front, and the lift is a
conformal factor of the leaf. A tilt $-\varepsilon$ is a scaling dimension $-\varepsilon/2$
for the lift, the chord power $-|x-y|^\varepsilon/\varepsilon$ (`test_266`). A crossover of
the tension's stiffness and the $\Delta^2$ term, read where each mode is born, tilts the spectrum
red by about the observed amount and runs at least twice its own size, $-0.069$ where
it matches $-0.035$, against Planck's $-0.0045\pm0.0067$ (`test_268`). The ladder's one
scale-free term, the leaf's Casimir energy $31/(240a)$ (Remark 34j.9), has, on a mode's birth leaf, a grip on the corrugation's lift of about $0.9/\lambda$ of the
tension's, $4\times10^{-8}$ at CMB scales (`test_269`, `test_270`). The lift carries this
measure as the curvature perturbation, $\delta N$ (§63). Run back through OS, the
measure has a reading. On the reflection leaf, twice the $\Delta^2$ Green function is the
inflaton's Green function minus the corrugation's, so the flat measure is what the inflaton
adds to the stack (§4a.2c, `test_272`). The known anomaly
calculation gives the opposite sign of tilt (Antoniadis, Mazur and Mottola 1997). The seed
and its amplitude are the hosted inflaton's (§45.3, `test_297`). Its home on the stack is derived: the reflection
leaf's well, its positivity with mass and its Bunch–Davies state (Propositions 4a.2, 4a.2c–g).*

*See also §63.*

---

# Part 10 — The integral ladder and its thermodynamics

*The invariants used separately in earlier Parts are
rungs of one classical family, and reading them that way settles the renormalization
question of §37.*

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 15 | $dE/da = 3\pi\chi/2$ on the ladder ($G = 1$) | derived | Prop 34f.3 |
| 27 | $E^3/V \ge 27\pi/16G^3$, equality on the ball | derived | the two Alexandrov–Fenchel inequalities |
| 28 | Alexandrov–Fenchel is concavity along the advance (the geometric Costa and Stam) | derived | $W_k$ chain + Alexandrov–Fenchel |
| 39 | the collar's 4-volume is the Steiner polynomial, holding every rung; $G = -\mathrm{adj}\,K$ gives $\delta W_2 = 3\int\sigma_3\varphi$ | derived | Steiner; Gauss |
| 110 | the quermassintegral ladder: $\frac{d}{da}\int\sigma_k = (k+1)\int\sigma_{k+1}$, ending at $2\pi^2$; $w_k = -1 + k/3$; the $k = 1$ rung is Gibbons–Hawking–York; in flat $E^4$ the action is its boundary term | derived | — |
| 111 | the ladder is thermodynamics: the chain rule is the first law, monotone Hadwiger the second; the free energy is the action; the temperature a ratio of rungs | derived | — |
| 112 | thermodynamic consistency holds iff the leaf is round (the Alexandrov–Fenchel equality case) | derived | — |
| 115 | the corrugation sector is the tensor sector: two polarizations, no preferred one | derived | — |
| 168 | the Steiner quartic in the advance: its Newton inequalities are Brunn–Minkowski's and Alexandrov–Fenchel's; its fourfold zero is the round leaf | derived | row 39; Remark 34g.5 |
| 169 | the leaf's one normal field is the lift at first order and the corrugation at second; the second variation at fixed volume is the dent operator; $n^2 - s^2$ helicity-$s$ modes per chirality | derived | one normal in $E^4$ |
| 174 | the Gauss map is a degree-one Skyrme field whose quartic term is $\lvert G\rvert^2$; Faddeev's bound through $J$, saturated only by the round leaf | derived | Weingarten; Gauss; MB Proposition 5.1 |
| 153 | the Steiner ladder at every amplitude: $W_2^2 - 3W_1W_3 = 6\pi^2a^2\int\zeta(B^2 - 4)\zeta$, $E - 2TS = \int\zeta\,\delta\rho\,dV$, the $W_1^2 - 3W_0W_2$ identity; the advance's second charge $\mathcal C_3 = \int\det L_{\tilde f}$ beside $\mathcal C_2$; $W_1 = 0$ at $u_{\rm crit} = (2G/3\pi)\sqrt{\mathcal C_2}$; Noether's sixteen translation laws | derived | $L_\zeta$ Codazzi ($T_1$ and adj divergence-free); S5's dent law; the depressed Steiner cubic |
| 177 | Noether's second theorem on every rung: on $\mathcal U$ the entropy rung $W_1 = \int\mathrm{tr}\,\tilde K$ is a functional of the metric, its fourth-order gradient divergence-free, and $(\nabla W_1)\cdot K = R/2$ gives Steiner's step $\delta W_1 = 2\int\sigma_2\varphi$ | derived | $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ with the advance's orientation; diffeomorphism invariance |
| 178 | the ladder in the tensor directions: the four rungs' TT Hessians at the round leaf; both Alexandrov–Fenchel deficits have Hessian $\tfrac34(n^2 - 1)^2$, strictly stable, agreeing because $\lambda_0 - \lambda_1 + \lambda_2 - \lambda_3 = 0$; $\zeta$-traces $-5, -9, -4, 0$ and $+3$ | derived | analytic TT eigentensors on $S^3$; the advance's cubic at the focal point |

## §34a. The ladder

For a closed hypersurface let $\sigma_k$ be the $k$-th elementary symmetric function of the
principal curvatures. On a round leaf of radius $a$, with $k_i = 1/a$ and total volume
$2\pi^2a^3$,

$$\int \sigma_k\,dV \;=\; \binom{3}{k}\,2\pi^2\,a^{\,3-k},$$

giving $2\pi^2a^3$, $6\pi^2a^2$, $6\pi^2a$, $2\pi^2$ at $k = 0,1,2,3$. **Descending powers
of $a$, terminating in a scale-invariant top rung** — and it terminates there because
$n = 3$: the top elementary symmetric function is the Gauss–Kronecker curvature, whose
integral is the degree of the Gauss map.

| $k$ | integral | role in this document |
|---|---|---|
| 0 | $\int dV$ | the tension term, §5 |
| 1 | $\int H\,dV$ | the boundary rung: Gibbons–Hawking–York (§34b.1), and the entropy $\int\sigma_1\,dV/4G$ (§34f) |
| 2 | $\tfrac12\int R\,dV$ | Einstein–Hilbert of the leaf |
| 3 | $\int \sigma_3\,dV = J_{\rm signed}$ | the degree, $2\pi^2\deg\nu$ (§35.4) |

*Here $H \equiv \sigma_1 = \mathrm{tr}\,K$, the unnormalised sum of principal curvatures, throughout §§34a–34n.*

**This is the classical quermassintegral family** — Minkowski, Alexandrov, Fenchel — and
Alexandrov–Fenchel is precisely the inequality system relating its rungs, which is why the
$a_1$ bound of §27a imports without friction. The internal relations are the
Hsiung–Minkowski formulas; nothing about the ladder itself is claimed as new. **What is
specific to this framework is the assignment: which physical object sits on which rung.**

---

## §34b. The ladder is a derivative chain along the advance

**Proposition 34b.1.** $\displaystyle \frac{d}{da}\int\sigma_k\,dV = (k+1)\int\sigma_{k+1}\,dV$,
*and the chain terminates because $\int\sigma_3 = 2\pi^2$ is constant.*

So the tension term differentiated along the advance gives the $H$ rung; that differentiated
gives Einstein–Hilbert; that differentiated gives the certificate, which is constant and
stops it.

**The $k=1$ rung, and why the leaf metric cannot see it.** $\int H\,dV = d(\mathrm{Vol})/da$ is the
advance-derivative of the tension term. It is also the only rung the leaf metric cannot see:
Gauss makes the **even** elementary symmetric functions intrinsic — $\sigma_2 = R/2$, and
$\sigma_3$ up to sign — while $\sigma_1 = H$ is odd in $K$ and flips under the sign
ambiguity that Gauss cannot fix. That is the same parity fact that makes §34 an odd-$n$
statement.

**Corrugation response, measured.** On a corrugated revolution leaf with profile angle
$\psi = \sigma + A\sin 2k\sigma$, the rungs respond in three different ways:

| quantity | excess under corrugation |
|---|---|
| $\int R\,dV$ (rung $k=2$) | **exactly invariant** |
| $\int H\,dV$ (rung $k=1$) | $\propto A^2$, i.e. $s^2/k^2$ |
| $\int\lvert K\rvert^2dV$ (off-ladder) | $\propto s^2$, wavenumber-independent |

The first is exact rather than approximate: integrating by parts reduces the integrand to
$4\pi\int(1+\cos^2\psi)\,d\sigma$ plus a boundary term killed by closure, and Jacobi–Anger
gives $\int_0^\pi\cos^2(\sigma + A\sin2k\sigma)\,d\sigma = \pi/2$ **exactly** for every
integer $k>1$, no Bessel harmonic resonating with the $\cos2\sigma$. Measured residual flat
at $10^{-10}$ across a twentyfold range in slope.

**Both conditions of §18 have a geometric job here, and neither was introduced for it.** For
a radial graph, $H = 3 - \Delta u - 3u$ and $dV = (1+3u)dV_\gamma$, so
$\int H\,dV = 6\pi^2 + 6\int u\,dV_\gamma + O(u^2)$ — the entire first-order term is six
times the volume average of $u$, killed exactly by the zero-average condition. The causal
ceiling then bounds the second-order term. *An external referee predicted the second-order
term would be wavenumber-independent; it is not, falling as $1/k^2$, so the rung is more
protected than predicted. Recorded as measured rather than as predicted.*

**And what fixes the sign of $H$ is the orientation of the normal, which Theorem 3.1 fixes outward.** The
tension term, the Einstein–Hilbert term and the certificate are intrinsic and would exist
without the advance. $H$ is the one rung that requires it.

### §34b.1 The $k=1$ rung is the Gibbons–Hawking–York term

*The Gibbons–Hawking–York term exists to make the variational problem well-posed under Dirichlet boundary
conditions, and the $k=1$ rung serves that purpose here (§34b.2).*

The Gibbons–Hawking–York term is
$$S_{\rm GHY} \;=\; \frac{1}{8\pi G}\oint_{\partial M} K\sqrt h\,d^3x,$$
the trace of the extrinsic curvature of a **boundary**, integrated over that boundary. Here
the leaf *is* a boundary: it bounds a region of $E^4$. The two integrals are the same object,
and the normalisations agree — for a ball of radius $a$,
$$S_{\rm GHY} = \frac{1}{8\pi G}\int H\,dV = \frac{1}{8\pi G}\cdot 6\pi^2a^2
= \frac{3\pi a^2}{4G},$$
the ladder's combinatorial factor $\binom31 = 3$ and the GHY $1/8\pi G$ combining without a
stray constant. *(The factors combine exactly.)*

**Proposition 34b.1a.** *In a flat ambient the entire gravitational action of a region is its
boundary term.* For a region $M \subset E^4$ bounded by the leaf,
$$S = \frac{1}{16\pi G}\int_M R\sqrt g\,d^4x + \frac{1}{8\pi G}\oint_{\partial M}K\sqrt h\,d^3x ,$$
and $E^4$ is flat, so $R = 0$ **identically** — not approximately, not after subtraction, and
with nothing to cancel. Hence $S = (1/8\pi G)\int H\,dV$ exactly. $\square$

*The collar.* [M] The thin region swept by one advance step $\delta$ has 4-volume
$$\Delta\mathrm{Vol}_4 = W_0\delta + \tfrac12W_1\delta^2 + \tfrac13W_2\delta^3 + \tfrac14W_3\delta^4,$$
since the parallel area element is $\det(1 + tK) = 1 + t\sigma_1 + t^2\sigma_2 + t^3\sigma_3$ (Steiner). At $\delta = \Lambda^{-1}$, times $\Lambda^4$, it
holds every rung: the tension's $W_0$, the boundary and entropy rung $W_1$, the Einstein–Hilbert rung $W_2$ at the
order of $G^{-1}$, and the topological $W_3$. The rungs are linked by the Einstein tensor itself: on a hypersurface
of flat space $G = -\mathrm{adj}\,K$, so along a normal advance $\delta g = 2\varphi K$,
$\delta W_2 = -\tfrac12\int G^{ab}\delta g_{ab}\,dV = \int\mathrm{tr}(\mathrm{adj}\,K\,K)\varphi\,dV = 3\int\sigma_3\varphi\,dV$, Steiner's step (`test_631` P3). The entropy rung's own metric gradient gives $\delta W_1 = 2\int\sigma_2\varphi\,dV$
the same way (§104).

**So in a flat arena all gravitational action is boundary action**, which is to say it lives
on the leaf. That is a consequence of the arena being flat and primitive, and is independent
of the rest of this framework.

**And it explains the parity of §34b rather than merely recording it.** The rung $k=2$ is the
leaf's **own** Einstein–Hilbert term — intrinsic, even in $K$. The rung $k=1$ is the leaf **as
boundary** of a four-region — extrinsic, odd in $K$. The rung the leaf metric cannot see is
precisely the one that is about the *embedding* rather than about the leaf, and the Gauss
equation is blind to the sign of an embedding. The two rungs are not two versions of one
thing; they have different jobs.

### §34b.2 What the identification settles

The
Gibbons–Hawking–York term makes $\delta S$ well posed when the induced metric is held fixed on
the boundary, and the $k=1$ rung serves that purpose here. §34f reads the same rung as the
entropy, $S = \int\sigma_1\,dV/4G$; §34i places it on the boundary ladder; and §34l derives
that entropy from the same cutoff that induces $G$, so the rung and the corrugation measure of
§34j are tied through the area law.

What is established: the identification is exact, correctly normalised, forced in a flat
ambient, and explanatory of the parity. The dynamics and the coefficients come from §34j's
measure. The
domain-wall reading of $w = -2/3$ is untouched by any of it.

*See also §64, §65.*

---

## §34c. The equation-of-state correspondence

Treat a term on rung $k$ as an energy $E_k \propto a^{3-k}$ against $V = 2\pi^2a^3$, and
read off $\rho = E/V$, $p = -dE/dV$:

$$\boxed{\;w_k \;=\; -1 + \tfrac{k}{3}\;}$$

giving $-1$, $-2/3$, $-1/3$, $0$ at $k = 0,1,2,3$. **These are exactly the equations of
state of a network of $p$-dimensional defects in three spatial dimensions**, $w = -p/3$,
with $p = 3-k$ identically: space-filling, domain walls, cosmic strings, dust.

> **The $k=2$ entry, $w = -1/3$, has a second reading alongside the defect one.** A fluid with $w=-1/3$
> scales as $\rho\sim a^{-2}$, which is **also the curvature term of a closed
> universe**. *Both readings are correct and they are not competing: cosmic strings
> and spatial curvature share the exponent. The companion thermodynamics paper
> derives $w = -1/3$ for the ladder's own $E$ and $V$ — which is this $k=2$ entry —
> and reads it as the curvature contribution. **Same number, same rung, two
> equally valid labels.***

Both labels track one exponent, which is why the audit below is short. It also gives the $k = 1$ rung a third property: $w = -2/3$.
**Whatever occupies $k=1$ must be the advance-derivative of the tension term, invisible to
the leaf metric, and of domain-wall equation of state, simultaneously.**

---

## §34f. The chain rule is the first law

The derivative chain of §34b is a geometric identity, and **with the entropy and the temperature KS derives it is the
first law of thermodynamics.**

**The two.** The area law $S = \int\sigma_1\,dV/4G$, Bekenstein–Hawking entropy on the $k=1$ rung, derived from the
induced measure (§34j, Proposition 41.2); and the temperature $T = \kappa/2\pi$, with $\kappa = 1/a$ on the round leaf,
from the full turn in the plane of the advance (§30), which the ladder itself returns as a ratio of rungs
(Proposition 34f.3).

**Proposition 34f.1.** *(Units with $G = 1$ in Propositions 34f.1–34f.3.) Integrating $T\,dS$ gives*

$$E \;=\; \int T\,dS \;=\; \frac{3\pi a}{2} \;=\; \frac{1}{4\pi}\int\sigma_2\,dV .$$

> **The energy lands exactly on the Einstein–Hilbert rung.** *Nothing required the
> integral to produce a ladder element; it could have been any function of $a$.*

**Proposition 34f.2 (the free energy is the action).**

$$F \;=\; E - TS \;=\; \frac{3\pi a}{4} \;=\; \frac{1}{8\pi}\int\sigma_2\,dV .$$

**And $TS = F$ here, so $E = F + TS = 2F$.**

> **The intrinsic Einstein–Hilbert action of the leaf metric is the FREE ENERGY,
> not the energy, and the factor of two between them is the Legendre transform.**

*This is the standard Euclidean relation. Gibbons–Hawking: the Euclidean
gravitational action is $\beta F$; for Schwarzschild $I_E = \beta M/2$, giving
$F = M/2$ and $E = 2F = M$. **The ladder produces the same structure with no black
hole present** — a round leaf, its rungs, and §34b.*

*In $d$ dimensions the three are separate: $A : TS = \binom d2 : d$, $TS : F = d - 2$ and $A : F = \binom{d-1}2$, with $A$
the intrinsic Einstein–Hilbert term, all one exactly at $d = 3$ (Remark 34j.12). And a closed leaf has zero total
energy, so its action per unit advance is $0 - TS = -F$: the sign of the induced Einstein–Hilbert term (Theorem 34k.10's
proof, ledger row 201).*

**Proposition 34f.3 (the temperature is a ratio of rungs).** *From §34b,*

$$\frac{dS}{da} = \frac{1}{2}\int\sigma_2\,dV,
\qquad
\frac{dE}{da} = \frac{3}{4\pi}\int\sigma_3\,dV \ \ \textit{— constant,}$$

*so*

$$T \;=\; \frac{dE/da}{dS/da} \;=\; \frac{3\int\sigma_3}{2\pi\int\sigma_2} \;=\; \frac{1}{2\pi a} \;=\; \frac{\kappa}{2\pi}.$$

> **The topological rung over the Einstein–Hilbert rung — and it equals the
> surface-gravity temperature by a completely different route.** *And since
> $\int\sigma_3 = 2\pi^2\chi$ always, the numerator of the temperature is a
> topological invariant and cannot vary.*

*Which $\chi$.* Here and below $\chi = \chi(M^4) = \deg\nu = 1$: the Euler
characteristic of the four-dimensional body the leaf bounds, equal to the degree of its Gauss
map, $\int\sigma_3\,dV = \lvert S^3\rvert\deg\nu$. The leaf's own Euler characteristic
$\chi(S^3)$ is zero, and $\chi$ is also the polar angle elsewhere in this document.

**Corollary 34f.4.** *The four rungs carry four thermodynamic quantities:*

| rung | parity (§34a) | role |
|---|---|---|
| $\int\sigma_0$ | even | the enclosed volume |
| $\int\sigma_1$ | **odd, boundary** | **entropy** |
| $\int\sigma_2$ | even, bulk | **free energy**; $E = 2F$ |
| $\int\sigma_3$ | **odd, integer** | sets the **temperature** |

*with $E - TS - F = 0$ exact. **The parity grading of §34a maps onto the
thermodynamic roles** — and that grading was derived from the behaviour of
$\sigma_k$ under $K\to-K$, long before any thermodynamics.*

**Remark 34f.5 (where the content is).** *In Planck units the scalings are
forced by dimensions — $S\sim a^2$, $T\sim a^{-1}$, $E\sim a$ — so $dE = T\,dS$ is
dimensionally automatic up to a constant. **The content is that $E$ lands on a
rung, that $T$ is reproduced independently, and that the role assignment is
forced rather than chosen.***

**Remark 34f.6 (the remaining step).** $\frac{d}{da}\int\sigma_2 = 3\int\sigma_3$
reads $dE/da = 3\pi\chi/2$ ($G = 1$), constant: **the energy grows linearly in the advance at a
rate fixed by the Euler characteristic.** *All three chain-rule steps are now
interpreted — geometric, the first law, and the topological rate.*

**Remark 34f.7 (Brown–York).** *The total mean curvature $\int\sigma_1$ appears in
the definitions of the Brown–York and Liu–Yau quasilocal masses, and here it is
the entropy. The two agree: $E_{BY} = \tfrac1{8\pi}\oint(k-k_0)$ subtracts a
flat reference, and **the leaf is already in flat space, so $k_0 = k$ and
$E_{BY} = 0$.** The leaf bounds a flat region and carries no quasilocal mass.*

**Proposition 34f.8 (the energy is the price of a shared bit).** [E4] *OpenAI's tensor prices place the indices of a
tensor at points of a Euclidean space; a label with $q$ values shared among sites $S$ costs $W(S)\log_2q$, where
$W(S) = \sqrt{2\pi}\,\mathbb E\max_{s\in S}\langle g, s\rangle$ is the first intrinsic volume $V_1$ of their convex hull,
normalised so that a segment costs its length (OpenAI 2026, Theorem 1.1). For every convex leaf in $E^4$:*
1. *The price of one bit shared across the leaf is its ladder energy, with coefficient one:*
   $$V_1 = \frac3{4\pi}\int_{S^3}h\,d\Omega = \frac1{4\pi}\int\sigma_2\,dV = E,$$
   *by Minkowski's formula $\int_{S^3}h\,d\Omega = \tfrac13\int\sigma_2\,dV$ ($h$ the support function).*
2. *Shape is free: $E = \tfrac{3\pi}2\bar h$, with $\bar h$ the $\ell = 0$ part of $h$. The leaf's shape, at every
   amplitude, costs nothing; only the advance does.*
3. *Along the advance $dE/da = \tfrac{3\pi}2 = V_1(B^4)$ and $dE = T\,dS$, with $TE = \tfrac34$ for every convex leaf
   (Proposition 34f.3, $\int\sigma_3 = 2\pi^2$).*
4. *On a time-symmetric leaf, Gauss ($R = 2\sigma_2$) and the Hamiltonian constraint ($R = 16\pi G\rho$) make the price
   $GE = \tfrac1{8\pi}\int R\,dV = 2GM$: one bit shared across the leaf costs its Schwarzschild radius.*
5. *The price is heard. By Gauss it is intrinsic to the leaf's metric, $\tfrac1{8\pi}\int R\,dV$, so it is the
   leaf's first heat-trace coefficient: $\mathrm{Tr}\,e^{t\Delta} = W_0/(4\pi t)^{3/2} + \text{price}/6\sqrt{\pi t} +
   O(t^{1/2})$ and $\mathrm{Res}_{s=1/2}\,\zeta_\Delta = \text{price}/6\pi$ (Minakshisundaram–Pleijel; McKean–Singer).
   Convex leaves with the same Laplace spectrum have the same price.*
6. *The energy is a function of the temperature alone, $E = 3/4GT$ for every convex leaf, so $dE/dT = -3/4GT^2 < 0$;
   and Alexandrov–Fenchel ($E \ge 2TS$, Theorem 34g.1) reads $S \le 2\,\text{price}^2/3G$, equality only round.*
7. *Convexity is where the price and the energy meet. The price sees only the convex hull, $V_1(\mathrm{conv}\,\Sigma)$;
   the energy is the additive extension of $V_1$ to the body. On the equal double bubble (unit balls with centres a unit
   apart) the price is $3\pi/2 + 1$ and $GE = 2\pi - \sqrt3/4$, larger; on M7's Clifford plateau $W_2 < 0$, smaller.*

(`test_683` P1–P5, on an ellipsoid and on a leaf with finite $\ell = 2$ and $\ell = 3$ content, from the fundamental
forms alone; `test_684` P1–P3, P6, the residue on the unit sphere from its eigenvalues, $\int R\,dV$ on two ellipsoids
and the rounded double bubble from their induced metrics.)

Their price is forced to be $V_1$, Hadwiger's degree-one valuation, and the ladder's rungs are the intrinsic volumes
($\int\sigma_k\,dV \propto V_{3-k}$ on convex leaves), so the two meet with nothing adjusted: their normalisation gives
a segment its length, and the ladder's comes from integrating $T\,dS$. The exponent's side is §69.3. There the tripod's
pairwise wires $a_i + a_j$ are the tip-to-tip resistances of the same resistor star whose centre-to-tips resistance is
subtracted in $D_* = L - R_{\rm eff}$, so the wires total the tips' Kirchhoff index; and the stack's middle-leaf variance
(§80.4) is exactly $2n$ times the two-leg resistance with a mass $n$, the Green function of $-d^2/da^2 + n^2$ with both
ends held (`test_684` P4–P5).

*See also §67.*

---

## §34g. Thermodynamic consistency selects the round leaf

§34f was computed on the round leaf. **Off the round leaf the roles separate,
and how they separate is the result: Theorem 34g.1.**

**What is general.** The chain rule of §34b holds for any convex body — outward
displacement sends every principal radius $\lambda_i\to\lambda_i+\delta$, so the
relation is pointwise in the eigenvalues. So does
$T = 3\pi\chi/\int\sigma_2$, since $\int\sigma_3 = 2\pi^2\chi$ always.

**Off the round leaf.**

*Definitions off the round leaf.* The rung assignments are held fixed,
$S = \int\sigma_1\,dV/4G$ and $E = \int\sigma_2\,dV/4\pi G$, and $T$ is defined by the
advance along the parallel family $K_\delta = K + \delta B^4$ (here $K$ is the convex body the leaf bounds),
$T = (dE/d\delta)/(dS/d\delta) = 3\int\sigma_3/(2\pi\int\sigma_2)$. Integrating $T\,dS$ alone
would fix $E$ only up to a $\delta$-independent constant; on the ball-plus-segment body below,
$\int\sigma_2 = 6\pi^2(r+\delta) + 8\pi t$, and the $8\pi t$ is such a constant. With these
definitions $F = E - TS$ gives the display below by substitution.

**Theorem 34g.1.** *$F$ equals the Einstein–Hilbert rung if and only if*

$$\Big(\int\sigma_2\Big)^{\!2} \;=\; 3\int\sigma_1\int\sigma_3 ,$$

*and that holds if and only if the body is a ball.*

The condition is the **equality case of the Alexandrov–Fenchel inequality** in
this normalisation. *Verification on an explicit non-round convex body: the
Minkowski sum of a ball of radius $r$ with a segment of half-length $t$, whose
rungs are elementary Steiner derivatives of
$\mathrm{Vol}(\delta) = \tfrac{\pi^2}{2}(r+\delta)^4 + \tfrac{8\pi t}{3}(r+\delta)^3$,
gives*

$$\Big(\int\sigma_2\Big)^{\!2} - 3\int\sigma_1\int\sigma_3 \;=\; 64\pi^2t^2 \;\ge\; 0,$$

**strictly positive for $t>0$ and zero exactly at $t = 0$ — the ball.** Hence

$$F - \frac{1}{8\pi G}\int\sigma_2 \;=\; \frac{\big(\int\sigma_2\big)^2 - 3\int\sigma_1\int\sigma_3}{8\pi G\int\sigma_2} \;\ge\; 0 .$$

> **The free energy exceeds the Einstein–Hilbert rung on every non-round convex
> body, and they coincide only on the sphere.**

**This is a third route to the round leaf**, alongside the exclusion atlas of
§§26a–27a and the isoparametric classification. *The round leaf is the unique
convex body whose free energy equals its Einstein–Hilbert rung.*

**Remark 34g.2 (what is proved and what is cited).** *The first inequality of the
chain, $W_2^2 \ge 3W_1W_3$, is proved here for every strictly convex leaf at every
amplitude, with its equality case (§104). The second, $W_1^2 \ge 3W_0W_2$, is Alexandrov–Fenchel's,
and §104 writes its deficit exactly in terms of the first and $\int\det L_\zeta$. And this
document's normalisation is $\int\sigma_k\,dV$ — **the
published inequality absorbs binomial factors, so any quoted form must be
converted first.***

**Remark 34g.3 (the inequalities are the classical ones).** *Brendle, Hung and
Wang's Minkowski-type inequality reads, in this normalisation,
$\int\sigma_1 \ge 3(\int\sigma_3)^{1/3}(\int\sigma_0)^{2/3}$, with equality on the
sphere. A different inequality, in the same family, with the same equality case.*

**Remark 34g.4 (the second inequality bounds energy against volume).** With $S = W_1/4G$, $E = W_2/4\pi G$ and
$V = W_0$, the two Alexandrov–Fenchel inequalities $W_2^2 \ge 3W_1W_3$ and $W_1^2 \ge 3W_0W_2$ read
$S \le \tfrac23GE^2$ and $S^2 \ge (3\pi/4G)\,VE$. Together,
$$\frac{E^3}{V} \;\ge\; \frac{27\pi}{16\,G^3},$$
with equality exactly on the ball. (`test_623` P7)

**Remark 34g.5 (Alexandrov–Fenchel is concavity along the advance).** Along the parallel advance $W_0' = W_1$,
$W_1' = 2W_2$, $W_2' = 3W_3$, so
$$\big(W_0^{1/3}\big)'' = \tfrac29W_0^{-5/3}\big(3W_0W_2 - W_1^2\big) \le 0, \qquad
\big(W_1^{1/2}\big)'' = W_1^{-3/2}\big(3W_1W_3 - W_2^2\big) \le 0,$$
$$\big(\ln W_0\big)'' = \frac{2W_0W_2 - W_1^2}{W_0^2} \;\le\; -\tfrac13\big((\ln W_0)'\big)^2 ,$$
each an equality exactly on the ball. With $\ln W_0$ the leaf's uniform-measure entropy, the last is the
geometric form of Costa's concavity of entropy power (Costa 1985), whose equality case is the Gaussian; Minkowski's
$\int\sigma_1 \ge 3(\int\sigma_3)^{1/3}(\int\sigma_0)^{2/3}$ (Remark 34g.3) is the counterpart of Stam's Fisher–Shannon
inequality. (`test_623` P4: strict on the parallel bodies of a box, equalities on the ball.)

**Remark 34g.6 (the Steiner quartic and its zeros).** [M] The collar's four-volume (row 39) is a quartic in the
advance,
$$V(\Omega + \delta B) = V + W_0\delta + \tfrac12W_1\delta^2 + \tfrac13W_2\delta^3 + \tfrac14W_3\delta^4,$$
with Remark 34g.5's $W_k = \int\sigma_k$, and the advance acts on it by shifts, so its zeros move only by the shift.
Its three Newton inequalities are $3W_0^2 \ge 4VW_1$ (Brunn–Minkowski's concavity of $V^{1/4}$), $W_1^2 \ge 3W_0W_2$
and $W_2^2 \ge 3W_1W_3$ (Remark 34g.5's two): **Alexandrov–Fenchel is Newton's inequalities for this polynomial**, the
second-order shadow of real zeros, as Turán's inequalities are for $\xi$. All three are equalities exactly when the
quartic is $V(1 + \delta/R)^4$, one fourfold zero at $-R$: the round leaf, this section's equality case. Near the
round leaf a smooth convex zonal deformation ($\ell = 2, 3$) keeps every inequality strict and splits the fourfold
zero into two real zeros and a complex pair, linearly in the amplitude. Real zeros are shared by other bodies: the
unit 4-cube's quartic $1 + 8\delta + 6\pi\delta^2 + \tfrac{16\pi}3\delta^3 + \tfrac{\pi^2}2\delta^4$ has four real
zeros ($-1.557$, $-1.033$, $-0.592$, $-0.213$), and so has each of its parallel bodies, which are $C^{1,1}$; in two
dimensions real zeros are the isoperimetric inequality and hold for every convex body. **The round leaf's mark on
the polynomial is the fourfold zero**, the equality in every Newton inequality, which is this section's selection;
§69.4 carries the same shape to the stack. `test_661`.

**Remark 34g.7 (the Gauss map is a Skyrme field of degree one).** [M] By Weingarten $d\nu = K$, so the Gauss map's
strain, the pull-back of the round metric of $S^3$ (Manton's form of the Skyrme model), is $K^2$, the third fundamental
form. Its invariants are $\sigma_1(K^2) = \lvert K\rvert^2$, $\sigma_2(K^2) = \lvert\mathrm{adj}\,K\rvert^2 = \lvert\mathbb M\rvert^2 =
\lvert G\rvert^2$ and $\sigma_3(K^2) = \det\mathbb M$: **the Gauss map's quartic Skyrme term is the squared intrinsic Einstein
tensor.** Its degree is one on every leaf (§35, $\deg\nu = \chi = 1$). For
$\mathcal E = \tfrac{\kappa_2}2\int\lvert K\rvert^2\,dV + \tfrac{\kappa_4}2\int\lvert\mathbb M\rvert^2\,dV$ and $\ell_s = \sqrt{\kappa_4/\kappa_2}$,
completing the square with $\mathrm{tr}(K\,\mathrm{adj}\,K) = 3\det K$ gives
$$\tfrac{\kappa_2}2\lvert K\rvert^2 + \tfrac{\kappa_4}2\lvert\mathbb M\rvert^2 = \tfrac{\kappa_2}2\lvert K - s\,\ell_s\,\mathrm{adj}\,K\rvert^2 + 3\sqrt{\kappa_2\kappa_4}\,\lvert\det K\rvert,
\qquad s = \mathrm{sign}\det K,$$
so $\mathcal E \ge 3\sqrt{\kappa_2\kappa_4}\,J \ge 6\pi^2\sqrt{\kappa_2\kappa_4}$ ($J \ge 2\pi^2$, MB Proposition 5.1): Faddeev's bound, with
equality only on the round leaf of radius $\ell_s$ (Derrick's balance; Manton 1987). It is one more selection of the
round leaf. Canon's round-leaf energy has the same form, $3\pi a/2G + 31/240a$ (the energy rung and Remark 34j.9's
Casimir term), with $\kappa_2 = 1/2\pi G$ and $\kappa_4 = 31/720\pi^2$: its balance is at $\Lambda\ell_s = \sqrt{31/60} = 0.72$, below
the first ignition, so on every leaf that carries a mode the energy grows with $a$. Off the round leaf canon's energy
rung is $\int\sigma_2$; the two agree on round leaves. `test_668`.

---

## §34h. The second law is monotone Hadwiger

**Monotone Hadwiger** classifies the monotone rigid-motion-invariant valuations on
convex bodies as the **nonnegative** combinations of intrinsic volumes. Outward
displacement grows the body, so **every rung is non-decreasing under the
advance**:

$$\frac{d}{da}\Big(\int\sigma_0,\int\sigma_1,\int\sigma_2,\int\sigma_3\Big) = \big(6\pi^2a^2,\ 12\pi^2a,\ 6\pi^2,\ 0\big) \;\ge\; 0 .$$

> **The second law here is a classification theorem of convex geometry.** *Not
> dynamics, not a computation — and §34b makes it immediate, since every rung is
> nonnegative.*

**Remark 34h.1 (Huisken's flow is a proof device; the advance is the evolution).** *Huisken's
volume-preserving mean curvature flow preserves the enclosed volume and decreases
the area, hence decreases $S$. **That flow is not time evolution — the advance
is.** The advance changes the volume; Huisken preserves it, and they move in
different directions in the space of bodies. **The flows that converge to the
sphere are proof devices; the physical evolution grows.***

---

## §34i. Two ladders: bulk and boundary

Two asymptotic expansions carry geometric information about a domain. The
**heat-kernel trace** $\mathrm{Tr}\,e^{-t\Delta}$ expands in **integer** powers of
$t$ with **bulk** invariants as coefficients. The **heat content** expands in
powers of $\sqrt t$ with **boundary** invariants.

The Steiner polynomial of §34b is an expansion in the displacement $\delta$, and
the bridge is the diffusion relation $\delta\sim\sqrt t$, under which
$\delta^k \to t^{k/2}$:

| $k$ | rung | power of $t$ | series | parity |
|---|---|---|---|---|
| 0 | volume | $t^0$ | **bulk** heat kernel | even |
| 1 | area / GHY | $t^{1/2}$ | **boundary** heat content | **odd** |
| 2 | Einstein–Hilbert | $t^1$ | **bulk** heat kernel | even |
| 3 | Gauss–Bonnet | $t^{3/2}$ | **boundary** heat content | **odd** |

> **Even rungs carry integer powers and belong to the bulk series; odd rungs carry
> half-integer powers and belong to the boundary series. The parity grading of
> §34a IS that split.**

**And this separates two families that are otherwise easy to conflate:**

| series | coefficients | what they give |
|---|---|---|
| $\mathrm{Tr}\,e^{-t\Delta}$ | $a_0, a_1, a_2$ | **the couplings** — a cosmological term, $G$, the conformal anomaly |
| heat content | $\int\sigma_0\ldots\int\sigma_3$ | **the action terms**, and the thermodynamics of §34f |

**Two ladders with different index sets, and they meet at the boundary** — which
is why, in a flat ambient, the whole gravitational action is a boundary term.

**Remark 34i.1.** *Jacobson and Satz show that the bulk Einstein–Hilbert and
boundary Gibbons–Hawking terms renormalize differently — non-minimal couplings
affect the bulk but not the boundary couplings. **That is this same grading, seen
from the renormalization side**, and it is used in §34j.*

**Remark 34i.2 (the expansion).** *The half-integer structure of heat-content
asymptotics, with boundary geometry as its coefficients, is a standard theorem (van den
Berg and Gilkey 1994); this section places the ladder's rungs on it.*

---

## §34d. The renormalization audit

The induced coefficient of the corrugation sector grows as $\Lambda^{3/2}/3$ (here $\Lambda$ is an eigenvalue cutoff, $\lambda \le \Lambda$; from §34j on it is a wavenumber), matching the
heat-kernel pole class, so absorbing it requires counterterms. In the induced-gravity
literature this is where the gravitational couplings are known to be radiatively unstable:
$\Lambda$ and $G$ are extremely sensitive to the matter sector and to the cutoff. Since
the tension's $w=-1$ is a prediction (Corollary 5.3), the audit must ask whether counterterms can move it.

**Proposition 34d.1.** *They cannot.* A term's rung is fixed by its degree in curvature; the
degree fixes the $a$-scaling; the $a$-scaling fixes $w$ by §34c. Renormalization rescales
**coefficients on rungs**. Moving a term **between** rungs would require changing its degree
in curvature, which no rescaling does. Since $k\mapsto w_k$ is injective, rungs cannot mix.

The available counterterms are $a_0$ at $k=0$ carrying $w=-1$; $a_1$ at $k=2$ carrying
$w=-1/3$; and $a_2$, which is **off** the ladder — quadratic in curvature, $k_{\rm eff}=4$ —
carrying $w = +1/3$, radiation. Each has its own definite equation of state and none can
change another's.

**So $w=-1$ for the tension sector is protected against reshuffling among the ladder’s own counterterms.** Two things follow. *First*, the audit has force because gravity is induced (§34k): the counterterms are the heat-kernel coefficients of the one corrugation field. *Second*, **a scalar field sits off the ladder.** A quintessence field is not a quermassintegral rung, so the rung statement is about the tension sector; and the hosted fields include scalars, and the inflaton is one (§45.3). **So the tension sector has $w=-1$ exactly and immovably, and a scalar rolling on top of the cosmological term is hosted physics that the data test (Corollary 5.3, §85).** The
instability in the induced-gravity programme is an instability of *coefficients*; the kill
condition is a statement about the *rung*.

**Scope.** This is the homogeneous round leaf, where the $a$-scaling is exact. On the walled leaf
nothing diverges: the sum stops at the wall, and the action per unit advance is exactly the two rungs plus the
scale-free $31/240a$, for every wall shape and width (Remark 34j.9, `test_269`, `test_303`). The tension does not
gravitate (Proposition 34k.7); the observed term's value is set by the reflection leaf's throat $\ell$ (§70.1, ledger
row 24).

---

## §34ca. The corrugation sector IS the tensor sector

> ***By `test_192`.*** **The corrugation
> sector is the tensor sector. The two statements below are the same statement
> seen from two sides, and there is no tension.**
>
> `test_192` shows, with all five checks passing: **the trace-free stretches span
> the full five-dimensional space** (P2); **transverse corrugations span exactly the
> two polarizations — not one, which would be too few to carry a wave, and not
> three, which would exceed the transverse-traceless sector** (P3); and **the
> induced measure has no preferred polarization**, circular concentration 0.016
> (P4). *Both polarizations are the coarse-grained stretch of **one** corrugation
> field (`test_257` C1); the measure integrates that one field (Remark 34j.8).*
>
> **So the corrugation is not a representation of a gravitational wave that exists
> elsewhere. It is that wave, seen from $E^4$, and the degrees of freedom are the
> same degrees of freedom.** *The measure over corrugations is therefore the
> $E^4$-side account of where the tensor degrees of freedom live — not a duplicate
> of a hosted field. The field equations are unmodified; that does not say the degrees of freedom have no
> $E^4$ origin, and if $E^4$ is primitive they must have one.*
>
> ***The question it answers:***

Two statements in this corpus point in opposite directions and both are load-bearing.

- **§17.3**: the intrinsic geometry of the leaf is exactly that of general relativity,
  transverse-traceless content included. Gravitational waves are carried by the leaf's own
  three-geometry as a finite-bending corrugation.
- **The quantization thread**: three-dimensional gravity has no propagating metric degrees
  of freedom, and the selection boundary excludes the transverse-traceless sector from
  *smooth* per-leaf configurations, so the propagating degrees of freedom must live in the
  corrugation sector.

**The corrugation sector is the tensor sector, so these are the same statement seen from two sides.** The first
reading treats corrugation as the representation of a field the framework hosts, the second as the location of
degrees of freedom the framework supplies a measure for, and **`test_192` shows the two readings are one reading.**

**One field, two orders** (`test_662`). [E4] The leaf has one normal, so its displacement is one function $h$. For
$r = a(1 + h)$ the induced metric is $a^2[(1 + h)^2\gamma + dh\otimes dh]$: at first order $h$ is the lift, a
conformal factor; at second order $dh\otimes dh$ is the stretch, the corrugation. The volume element is
$1 + 3h + 3h^2 + \tfrac12\lvert\nabla h\rvert^2$, and at fixed enclosed four-volume the second variation is
$\tfrac12(\lvert\nabla h\rvert^2 - 3h^2)$, the dent operator, $n^2 - 4$ on level $n$. **The measure's second variation
under a lift is the corrugation term: lift and corrugation are the one field at two orders.** With its sign reversed
it is the leaf's Alexandrov–Fenchel form, $4 - n^2$: one positive direction (the uniform lift, $n = 1$), a null level
(the translations, $n = 2$), and every shape mode negative. Level $n$ carries $n^2 - s^2$ modes of helicity $s$ in
each chirality, the representation $\big(\tfrac{n-1+s}2, \tfrac{n-1-s}2\big)$ and its mirror, which is the eigenvalue
of $D_0 - s^2$ on the level: $D_0$ for the scalar, $-\Delta$ for the vector, the dent operator for the tensor, whose
two chiralities are the corrugation's two polarizations. The scalar ladder's count $n^2$ is the multiplicative one, so
$\zeta$ sits in the scalar ladder's spectrum (Proposition 44.2) and the vector and tensor ladders give
$\zeta(w - 2) - s^2\zeta(w)$: the prime structure rides on the one displacement field's conformal levels.

**The stretch's quantum** (`test_708`). The stretch is quadratic in the displacement, so its quantum is a corrugation
pair. The area's square root, written out, binds the pair through the leaf's own metric into one massless helicity-2
packet, the stretch quantum (Remark 34k.4), and free pairs are the continuum above it (`test_262`).

---

## §104. The Steiner ladder at every amplitude: the deficits, the advance's two charges, and Noether's two theorems — Holds (`test_3017`, `test_3019`, `test_3020`)
*Checked here: each identity re-derived by hand.*

A strictly convex leaf has support function $h = a(1 + \zeta)$ with $\int\zeta\,d\nu = 0$, $L_h = \nabla^2h + h\gamma$, and
$W_k = \int_{S^3}\sigma_{3-k}(L_h)\,d\nu$; $E = W_2/4\pi G$, $S = W_1/4G$, $T = 3W_3/2\pi W_2$ (paper G1).

- **The first deficit, exactly.** $L_\zeta$ is Codazzi, so $T_1(L_\zeta)$ is divergence-free, and
  $$W_2^2 - 3W_1W_3 = 6\pi^2a^2\int\zeta(B^2 - 4)\zeta\,d\nu = 6\pi^2a^2\sum_{\ell\ge2}(\ell - 1)(\ell + 3)\lVert\zeta_\ell\rVert^2$$
  at every amplitude. With S5's dent law $(B^2 - 4)\zeta = 4\pi Ga^2\,\delta\rho$ the prefactors cancel:
  $E - 2TS = (W_2^2 - 3W_1W_3)/4\pi GW_2 = \int_{S^3(a)}\zeta\,\delta\rho\,dV$.
- **The second deficit, exactly.** $\mathrm{adj}\,L_\zeta$ is divergence-free (MA Lemma 4.6(2)), so
  $\int\det L_\zeta\,d\nu = \tfrac13\int\zeta\,\sigma_2(L_\zeta)\,d\nu$, and
  $$W_1^2 - 3W_0W_2 = a^2(W_2^2 - 3W_1W_3) - 18\pi^2a^4\int\det L_\zeta\,d\nu + \frac{(W_2^2 - 3W_1W_3)^2}{36\pi^4}.$$
- **The advance's two charges.** Under the parallel advance $h \to h + \delta$, $W_0(\delta) = W_3\delta^3 + W_2\delta^2 + W_1\delta + W_0$. A cubic
  with fixed leading coefficient has two invariants under $\delta \to \delta + c$:
  $$\mathcal C_2 = E^2 - \frac{3S}{2G} = \frac{W_2^2 - 3W_1W_3}{16\pi^2G^2} = \frac{3\pi a}{2G}\int_{S^3(a)}\zeta\,\delta\rho\,dV \quad\text{(paper G1, Proposition 4.3)},$$
  $$\mathcal C_3 = \frac{27W_0W_3^2 - 9W_1W_2W_3 + 2W_2^3}{27W_3^2} = W_0 - \frac{8G^2}{3\pi}ES + \frac{32G^3}{27\pi}E^3 = \int\det L_{\tilde f}\,d\nu, \qquad \tilde f = h - \bar h.$$
  In the mean radius $u$: $W_2 = 6\pi^2u$, $W_1 = 6\pi^2u^2 - \tfrac83G^2\mathcal C_2$, $W_0 = 2\pi^2u^3 - \tfrac83G^2\mathcal C_2u + \mathcal C_3$. So a non-round leaf
  advanced inward reaches $W_1 = 0$ at $u_{\rm crit} = (2G/3\pi)\sqrt{\mathcal C_2} > 0$, and the sign of $\mathcal C_3$ decides whether its
  volume or its entropy goes first ($\mathcal C_3/2\pi^2 = \pm\tfrac5{64}$ for $\tilde f = \pm(x_0^2 - \tfrac14)$). For a dent with
  $(d\tilde f\otimes d\tilde f)^{TT} = 0$, $S_{\tilde f} = \nabla^2\tilde\varphi + \tilde\varphi\gamma$ (§100) and
  $\mathcal C_3 = -\tfrac23\int\tilde\varphi\,(B^2 - 4)\tilde f\,d\nu$: the second charge pairs Ferus's potential with the matter. On the zonal quadrupole $\tilde f = x_0^2 - \tfrac14$,
  $(B^2 - 4)\tilde f = 5\tilde f$ and the potential is $\tilde\varphi = -x_0^4/6 - x_0^2/4 + 1/32$ (`test_3019` P3).
- **Noether's first theorem.** Translations shift $h$ by a pure $\ell = 1$ function, which $L$ annihilates, so
  $\int\nu\,\sigma_{3-k}(L_h)\,d\nu = 0$ for every $k$ (sixteen laws; at $k = 1$ the zero mass dipole of Proposition 42.1).
  Scalings give Minkowski–Hsiung: $3W_0 = \int h\,\sigma_2(L_h)$, $W_1 = \int h\,\mathrm{tr}\,L_h$, $W_2 = 3\int h$, and on the round leaf
  $W_1 = aW_2$ is $E = 2TS$.
- **Noether's second theorem, on every rung.** On $\mathcal U$, with the advance fixing the normal outward (§34b),
  $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ makes $W_1 = \int\mathrm{tr}\,\tilde K\,dV = 4GS$ a functional of the leaf's metric
  alone: the entropy rung, the one rung that needs the advance's orientation. Its metric gradient $\nabla W_1$ is fourth
  order, an ADM term plus a double-curl term $D_B$. The off-shell Euler–Lagrange identity and the scaling trace law hold
  identically on a generic non-realizable metric of $\mathcal U$, and diffeomorphism invariance makes the gradient
  divergence-free, $\mathrm{div}_g\nabla W_1 = 0$ (exact degree-5 jets); dropping $D_B$ breaks both (control). On a
  realizable leaf $D_B\cdot K = 0$ and $(\nabla W_1)\cdot K = R/2$, so along the advance $\delta g = 2\varphi K$ the gradient
  gives $\delta W_1 = 2\int\sigma_2\varphi\,dV$: Steiner's step, as the Einstein tensor gives $\delta W_2 = 3\int\sigma_3\varphi$
  (§34b). Every rung's metric gradient is divergence-free: $W_0$'s is the metric, $W_1$'s this one, $W_2$'s the Einstein
  tensor (the contracted Bianchi identity), $W_3 = J$'s §102.1's. (`test_3020` P3–P5)
- **The ladder in the tensor directions.** At the round leaf, on a TT tensor of level $n$, the second derivatives of
  $w_k = W_k/2\pi^2$ per unit mean square are
  $$\lambda_0 = -\tfrac12,\qquad \lambda_1 = \tfrac18(n^4 - 3n^2 - 6),\qquad \lambda_2 = -\tfrac14(n^2 + 1),\qquad
  \lambda_3 = -\tfrac18n^2(n^2 - 1),$$
  the last being $J$'s, twice §79.1's quadratic coefficient $-P_1P_3/16$. Both Alexandrov–Fenchel deficits, whose first
  variations vanish on TT, have the same Hessian,
  $$6\lambda_2 - 3\lambda_1 - 9\lambda_3 = 6\lambda_1 - 3\lambda_2 - 9\lambda_0 = \tfrac34(n^2 - 1)^2 = \tfrac34(P_3/P_1)^2,$$
  positive on every TT mode ($n \ge 3$): the round leaf's equality is strictly stable in every tensor direction, the
  tensor partner of the scalar form $(\ell - 1)(\ell + 3)$ above. The two agree because $\lambda_0 - \lambda_1 + \lambda_2 -
  \lambda_3 = 0$: the advance's cubic at the round leaf's focal point, $w_0 - w_1 + w_2 - w_3$, is zero there and stays
  zero to second order in every TT direction. With multiplicity $2(n^2 - 4)$ the $\zeta$-regularized traces are
  $-5, -9, -4, 0$ for $\lambda_0, \dots, \lambda_3$ ($J$'s zero is §79.1's) and $+3$ for both deficits. (`test_3020` P6–P7)

---

# Part 11 — The Euclidean measure and induced gravity

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 29 | in $n = 3$, $W_2(\rho^2\gamma) = 3\int\rho + I_{\rm Fisher}[\rho]$, its variation Bohm's $Q$; the log-Sobolev bound $\int\rho\ln\rho \le I/6$ | derived | the conformal curvature formula; the sharp spherical log-Sobolev (Mueller–Weissler; Bakry–Émery) |
| 44 | the stretch quantum: the TT pole $32\pi G/k^2$, massless, with the two-corrugon continuum above it | derived | the area's square root written out (Polyakov); the pairs' induced action; the tension is the zero-point energy (W1 Corollary 5.3) |
| 113 | the tension is forced: $\sigma = 9/4$ and $G\Lambda^2 = 6\pi$, from the ceiling and the step | derived | Route 2 (the rungs); the equal-time correlator; the Fisher 9/4 (§71) |
| 114 | the matter kernel defines the metric; matter does not correct $G$; only the corrugation induces it | derived | heat kernel of Laplace–Beltrami |
| 165 | counting the modes under the wall gives $G = 6\pi/\Lambda^2$: the step-cutoff spectral action is $X^4/16a$, one term, half Route 2's zero-point sum ($E = 2F$), the two agreeing on a three-dimensional leaf and on no other (row 202) | derived | Chamseddine–Connes's principle with the forced step on the closed leaf |
| 201 | the induced action's sign and size: $I_E = -S_{\rm modes}$, one nat per mode under the wall, attractive, $G\Lambda^2 = 6\pi$; $\ln Z$ alone gives half | derived | Gibbons–Hawking's $I_E = \beta F$; the Legendre transform (Prop 34f.2); the closed leaf's zero energy |
| 202 | one $G$, and only in three dimensions: $G_{\rm action}/G_{\rm energy} = \frac{(d-2)(2d-3)}{2d}r(d)$, one only at $d = 3$; the energy is the Einstein–Hilbert term alone on every closed leaf only at $d = 3$ | derived | Mukhopadhyay–Padmanabhan's surface-to-bulk constant; Archimedes' hat-box theorem; $\lvert\rho\rvert^2 = R/6$ on a group |
| 175 | the induced action varied: $G_{\mu\nu} + \Lambda_{\rm obs}g_{\mu\nu} = 8\pi G\,T_{\mu\nu}$, the tension absent, every correction of order $R/\Lambda^2$ and zero on every vacuum, the Lorentzian action by the continuation | derived | the heat kernel of the kernel's metric; Hilbert's variation; the sweep a boundary term in the history; the reflection leaf's well; Osterwalder–Schrader |

## §34j. The Euclidean measure: the ceiling is derived, and it forces the tension

*The corrugation measure is referred to in
several places above; this section and the three that follow give it a home.*

*Notation.* From here on $\Lambda$ is the UV wavenumber cutoff. In §5 it is the
cosmological constant $8\pi G\sigma/c^4$, and in §34d's mode count it is a Laplacian eigenvalue
cutoff.

The leaf carries a scalar corrugation field $f$ with Euclidean action
$\tfrac\sigma2\int(\partial f)^2$, and the leaf must remain spacelike after
continuation — the **causal ceiling** $\lvert\nabla f\rvert < 1$ of §18.

**Proposition 34j.1 (the equal-time correlator).** *$f$ is a **four**-dimensional
field. Integrating out the frequency in the propagator $1/\sigma k^2$ gives the
equal-time three-dimensional correlator $1/2\sigma\lvert\mathbf k\rvert$, hence*

$$\big\langle\lvert\nabla f\rvert^2\big\rangle \;=\; \int\!\frac{d^3k}{(2\pi)^3}\,\frac{\lvert\mathbf k\rvert^2}{2\sigma\lvert\mathbf k\rvert} \;=\; \frac{\Lambda^4}{16\pi^2\sigma}.$$

> **The measure gives the four-dimensional form $1/2\sigma\lvert\mathbf k\rvert$.** *The three-dimensional form
> $1/\sigma k^2$ would introduce a ten-percent discrepancy.*

**Corollary 34j.2.** *Saturating the ceiling gives*

$$\Lambda_{\rm ceiling} \;=\; \big(16\pi^2\sigma\big)^{1/4}.$$

**Theorem 34j.3 (the tension is forced).** *The heat-kernel cutoff at which the
induced Newton constant equals the measured one is fixed by
$G_4 = 6\pi/\Lambda^2$; with $G=1$ that is $\Lambda = \sqrt{6\pi}$. **At
$\sigma = 9/4$ the ceiling gives exactly the same number**, and reading the
condition the other way,*

$$\big(16\pi^2\sigma\big)^{1/4} = \sqrt{6\pi} \;\Longrightarrow\; 16\pi^2\sigma = 36\pi^2 \;\Longrightarrow\; \sigma = \tfrac{36}{16} = \tfrac94 .$$

> ### $\sigma = 9/4$ is the unique value at which the causal ceiling saturates at the same scale as the heat-kernel cutoff that produces Newton's constant.

**Two independent conditions, one number, nothing tuned, a clean rational.**
*Verified symbolically: the difference is zero, not a small number.*

**Remark 34j.4 (this identity is purely Euclidean).** *Both sides are computed on
the $E^4$ side, before any continuation. **The standing caution about comparing
quantities across the Osterwalder–Schrader axis does not apply here** — only to
comparing either quantity to a Lorentzian observable.*

**Remark 34j.5 (the leaf size cancels identically).** *The scalar Laplacian on
$S^3(a)$ has eigenvalue $k(k+2)/a^2$ with degeneracy $(k+1)^2$; the eigenvalue
cancels against the propagator, leaving a degeneracy sum with leading term
$K^3/3$. With $K = \Lambda a$ against $\mathrm{Vol} = 2\pi^2a^3$ the
$a$-dependence vanishes **identically**, not asymptotically.*

**Remark 34j.6 (the one-quantum proxy).** *Assigning one quantum per mode gives $\kappa_*\to\sqrt{\pi/8}$, off by a
factor of $6.9$ from Proposition 34j.1, which is three lines and exact. The proxy is not used.*

**Route 2 (native, on the $S^3$ stack).** *Everything above, recomputed on the
selected geometry with nothing taken from flat-space field theory. The leaves are
round $S^3$ nested by radius $a$ in flat $E^4$; the advance is the radial
direction. The measure is the positive two-point function between leaves, harmonic
by harmonic ($\lambda_\ell = \ell(\ell+2)$, multiplicity $(\ell+1)^2$, $n = \ell+1$):*

$$G_\ell(a,a') \;=\; \frac{a_<^{\ell}}{2\sigma n\,a_>^{\ell+2}} \;=\; \frac{e^{-n\lvert\ln a-\ln a'\rvert}}{2\sigma n\,a a'} .$$

*The wall sits on each harmonic's slope on the leaf, $\lambda_\ell \le (\Lambda a)^2$ —
Condition 18.1's hard wall — taken as the limit of smooth walls. On the exactly round leaf a literal cut on the
discrete levels leaves an Einstein–Hilbert-sized oscillation; on the physical leaf the bumps spread each level into a
band, and the literal sharp cut gives the same coefficients (W1 Proposition 4.5, `test_611` P11–P12). Then:*

- *the ceiling is $\langle\lvert\nabla f\rvert^2\rangle = \Lambda^4/16\pi^2\sigma$ —
  Proposition 34j.1 exactly, the leaf size entering only at $O((\Lambda a)^{-4})$;*
- *the measure's action per unit advance is
  $(\Lambda^4/16\pi^2)\,W_0 + (\Lambda^2/24\pi^2)\,W_2$ — even rungs only, as the
  parity grading requires;*
- *through OS the action per unit advance is energy, and the energy rung is
  $E = W_2/4\pi G$ (§34f), so $G = 6\pi/\Lambda^2$ **with one corrugation field**;*
- *saturating the ceiling with $G = 1$ gives $\sigma = 9/4$.*

*The Einstein–Hilbert rung comes from the leaf's own curvature: the slope spectrum
is $\lambda_\ell = n^2 - 1$, and a wall the curvature does not shift gives no $W_2$
term. At saturation the cosmological rung's coefficient equals $\sigma$ for every
wall shape — the tension is the corrugation's own zero-point energy (§34m).*
`test_258`.

**Remark 34j.7 (the regulator is forced).** *The Euclidean measure must stay
reflection positive, or the reconstruction of §4 does not exist. A cutoff on the
leaf's modes, with the dependence along the advance left exact, keeps it: each mode
carries a positive exponential, and continues to a mode whose energy equals its
momentum, so corrugations move at $c$. A covariant proper-time cutoff breaks it. And
no $SO(4)$-invariant regulator can keep reflection positivity and cut off the
ultraviolet, since a reflection-positive invariant propagator is a positive sum of
$1/(k^2+m^2)$ and cannot fall faster than $1/k^2$. So the wall is tied to the leaf —
which is what Condition 18.1 says it is. The breaking sits at the wall only: below it the measure
is $SO(4)$-covariant and each mode continues to energy equal to momentum, so the cutoff's one
frame is the leaf (Remark 4.3a).* `test_257` B. *This is the corrugation's wall. The corrugation is free, so nothing
in it runs in loops. Interacting hosted fields need a wall that is also gauge-invariant and keeps one speed of light
through loops: the Hurwitz lattice (§109.4). The no-go above is for continuum $SO(4)$ regulators; a lattice's
symmetry is a finite group.*

**Remark 34j.8 (one field).** *The leaf has one normal, so the corrugation is one
field. Both tensor polarizations live in its coarse-grained stretch (§34ca): one
scalar with modes along several leaf directions reaches both. Route 2 obtains
$G = 6\pi/\Lambda^2$ with that one field; no polarization count enters.*
`test_257` C, `test_258`.

**Remark 34j.9 (the ladder's scale-free term).** *The action per unit advance has one more
term than the two rungs: $(\Lambda^4/16\pi^2)W_0 + (\Lambda^2/24\pi^2)W_2 + 31/(240a)$, for every
wall shape and width. The last term is the leaf's Casimir energy. $1/(240a)$ is the textbook
value for a conformal field on a 3-sphere universe, and $1/(8a) = (1/576\pi^2)\int R^2\,dV$
comes from the wall sitting on the curvature-shifted spectrum $\lambda = n^2 - 1$, the shift
that also makes the Einstein–Hilbert rung. In ordinary field theory this $1/a$ term moves
with an $R^2$ counterterm; here the wall is fixed, so the number is. The action inside a leaf
therefore grows by $31/240$ per e-fold, the ladder's only scale-free term. It rivals the
tension at the first leaves and falls as $(\Lambda a)^{-4}$ against it.* `test_269`. *A lump
of amplitude $\varepsilon$ in mode $\ell$ raises $\int R^2\,dV$ by
$(16\lambda^2 - 78\lambda + 18)\,\varepsilon^2/a$, so the Casimir term resists lumps at fourth
order and scale-free, with the $\lambda^2$ of the stage's $\Delta^2$ operator. On a mode's
birth leaf that is $2.1\%$ of the tension's resistance for $\ell = 2$ (peaking at $2.5\%$ for
$\ell = 3$), falling as $0.9/\lambda$, so it shapes only the first lumps at the phase change.*
`test_270`. *The same $\zeta(-3)$ is the $c = 1$ string's genus-two coefficient (§42.2), and it
sits in the leaf's own spectral zeta function (Proposition 44.2).*

**Remark 34j.10 (Ceiling–Flamm).** [E4/OS] *A ball at the ceiling
density $\sigma = 9/4$ reaches its Schwarzschild radius, $R = 2GM(R)$, at*
$$R_{\rm crit} = \sqrt{\frac{3}{8\pi G\sigma}} = \frac1{\sqrt{6\pi}} = \Lambda^{-1}$$
*in Planck units: any region larger than one cutoff length turns the leaf edge-on, a horizon, before it
reaches the ceiling density.* It is the identity $H^2 = 8\pi G\sigma/3 = \Lambda^2$, the Hubble rate a
source at the ceiling density drives, seen from a horizon: the cutoff length, the ceiling-density horizon and
that Hubble radius coincide. The tension itself does not gravitate (Proposition 34k.7). `test_274` P2.

*Which property of the step does it.* Measure each wall in its own scale, $u = \lambda/(\Lambda a)^2$, with moments
$M_p = \int u^p\varphi(u)\,du$ as in §71. Route 2 gives $\sigma G^2 = \tfrac92M_1/M_0^2$, and a ball at that wall's ceiling
density has $2GM/R = (2M_1/M_0)(\Lambda R)^2$. The horizon lands at exactly one cutoff length because the step's first
moment is half its zeroth, $M_1/M_0 = \tfrac12$: the same two moments that give $\sigma = 9/4$. Smooth walls put it
elsewhere: $2M_1/M_0 = 2/3$ for $1 - u$, $\tfrac12$ for $(1 - u)^2$ and $2$ for $e^{-u}$ (`test_3017` P3 and its control).

**Remark 34j.11 (the count).** [E4] *Chamseddine and Connes's spectral action with a step cutoff is the number of
modes under the wall. On the stack in the frame where the advance is a length, the cylinder $\mathbb R\times S^3(a)$,
with the scalar's modes $n^2 - 1 + (a\omega)^2 \le (\Lambda a)^2$, the count per unit advance is exactly*
$$N = \frac{X^4}{16a} = \frac{\Lambda^4a^3}{16} + \frac{\Lambda^2a}8 + \frac1{16a},\qquad X^2 = (\Lambda a)^2 + 1,$$
*one term in $X$, because the stage operator's heat trace stops (§54.4), with no $X^2$ term from discreteness. Read as
the Einstein–Hilbert action per unit advance, $(1/16\pi G)\int R = 3\pi a/4G$, its $\Lambda^2$ term gives
$G = 6\pi/\Lambda^2$:* **counting the modes under the wall gives $G$.** *Route 2's zero-point sum is $X^4/8a$, twice the
count term by term, and twice the count's $R^2$ term is Remark 34j.9's $1/8a$. The count is the ladder's free energy
$F$ and the zero-point sum its energy $E$ (§34f), with $E = 2F$. On a leaf of dimension $d$ the ratio of zero-point
sum to count is $\pi/((d+1)\,\mathrm B(d/2, 3/2))$, which is $1$, $\pi/2$, $2$, $3\pi/4$ at $d = 1, \dots, 4$, while a
ladder with the Einstein–Hilbert rung, the area law and $T \propto 1/a$ has $E/F = d - 1$: the two agree at $d = 3$ and
at no other $d$ (M5 Theorem 4.2(3); for the curvature terms, Remark 34j.12). So the action and the energy give one $G$ on the three-dimensional leaf, as §69.3's
$d^2/(d+1) = (d/2)^2$ holds in $E^4$.* What the spectral action puts in, the stack supplies: Euclidean signature ($E^4$
and the reconstruction, §4), a compact space (the closed leaf), the cutoff function (the step, which maximum entropy
under the ceiling picks, §54.5, §62), and $\Lambda$, fixed with $G$ by $6\pi$. Chamseddine and Connes found the
expansion on $S^3\times S^1$ and $S^4$ exact up to exponentially small terms ("The uncanny precision of the spectral
action", Commun. Math. Phys. 293 (2010) 867); on the stack that is the stage operator's heat trace stopping (§54.4,
§86). The count is mass-blind: the wall sits on the leaf's level, so a hosted field's mass changes no count, and the
$G$ the count gives sees no hosted mass (§97). `test_659`.

**Remark 34j.12 (one $G$, and only in three dimensions).** [E4] *Run the stack in $E^{d+1}$ with every rule kept: a round
leaf $S^d(a)$ advancing along its normal, one corrugation field below the step wall, the temperature $1/2\pi a$ (one full
turn in the plane of the advance, the same in every dimension), the area law $W_1/4G$, the first law along the advance,
zero total energy on a closed leaf, the energy as Route 2's zero-point sum and the action as minus the modes' entropy
(Theorem 34k.10's proof). The action and the energy each fix Newton's constant, and*
$$\frac{G_{\rm action}}{G_{\rm energy}} \;=\; \frac{d-2}2\cdot r(d)\cdot\frac{g(d)}{w(d)} \;=\; \frac{(d-2)(2d-3)}{2d}\,r(d),
\qquad r(d) = \frac{\sqrt\pi\,\Gamma(\frac{d+1}2)}{\Gamma(\frac d2)},$$
*which is $0$, $1$, $2.945$, $5.600$, $8.836$ at $d = 2, \dots, 6$ and increases with $d$: one $G$ at $d = 3$ and at no
other $d$.* Each factor has its reading (`test_695`, `test_696`):
- **The ladder.** With $A = (1/16\pi G)\int R\,dV$ per unit advance, $A : TS = \binom d2 : d$, turns within the leaf to
  tilts out of it; $TS : F = d - 2$, the directions a plane leaves over, whatever the area law's coefficient or the
  temperature's; $A : F = \binom{d-1}2$, the planes across a direction. All three are one exactly at $d = 3$, which is
  Proposition 34f.2's $A = TS = F$. The Einstein–Hilbert term adds over pairs of directions ($\sigma_2$), the entropy over
  single directions ($\sigma_1$), and there are as many pairs as singles only in three dimensions. $TS$ is the
  Gibbons–Hawking–York term times $1/a$, so $A = TS$ reads bulk equals boundary.
- **One nat per mode.** The curvature term weights the modes under the wall by $x^{(d-3)/2}$, $x = \lambda/\Lambda^2$, so
  the average entropy per mode is $w(d) = \frac{d+1}{2(d-1)}$ nats, one only at $d = 3$.
- **Archimedes.** $r(d)$ is one over the average of $\lvert\cos\theta\rvert$ over the directions in the leaf, whose height
  has density $(1 - x^2)^{(d-3)/2}$: flat only on the two-sphere, Archimedes' sphere and cylinder. So $r(3) = 2$, and
  Proposition 34f.2's $E = 2F$ is the hat-box theorem.
- **The leaf is a group.** Curvature enters the energy twice, in the number of modes under the wall (the heat kernel's
  $R/6$) and in each mode's frequency ($\lvert\rho\rvert^2 = (\frac{d-1}2)^2$): the energy's curvature term is
  $[(d-2)\frac R6 + \lvert\rho\rvert^2]/(d-1)$, and $g(d)$, its ratio to $\frac R6$, is one exactly when
  $\lvert\rho\rvert^2 = R/6$, which on a sphere means the sphere is a Lie group (Freudenthal and de Vries): $S^3$, the unit
  quaternions. At $d = 3$ the count and the shift contribute a half each.

*On every shape.* With the zero-point energy as $\tfrac12\mathrm{Tr}\,\mathcal B$ under the wall, $\mathcal B$ the mean of
the field's decay rates outward and inward from the leaf (Route 2's $n/a$ on the round leaf), Theorem 112.7's symbol gives
its curvature term on any closed leaf as
$$\int\Big[g(d)\,\frac R6 \;-\; \frac{d-3}{4(d-1)(d+2)}\,\lvert K^{\rm tf}\rvert^2\Big]dV .$$
Only at $d = 3$ is it the Einstein–Hilbert term alone. In any other dimension the energy sees how the leaf is bent, and no
single $G$ can be read from it. At $d = 3$ it gives $E = W_2/4\pi G$ with $G = 6\pi/\Lambda^2$ on every closed leaf: Route 2,
computed on the round stack, carried to every shape. Direct Bessel sums on five cylinders, in two to five dimensions,
agree (`test_696` P3, P4).

*It does not hang on one choice* (`test_695` P7, C1). With the action as the count, with the free energy as the action and
the area law's coefficient unused, or with that coefficient free and fixed by zero total energy, the only dimension that
closes is $3$ each time. With $\ln Z$ alone as the action no dimension closes, which backs Theorem 34k.10's sign from
outside.

*Where it sits.* Remarkable. Nothing in the rules knows the dimension, and general relativity runs in any. Two separate
computations, a sum over energies and an entropy of modes, have to land on one constant, and the dimension is the only
thing left to vary: they land together at the observed three, and each factor says why (pairs against singles,
Archimedes' sphere, the quaternions). Three stays an observation; what is derived is that the leaf's gravity is
consistent with it and with no other. Mukhopadhyay and Padmanabhan (hep-th/0608120, eq. (16)) relate the Einstein–Hilbert
action's surface and bulk parts by $1/[(D/2) - 1]$ and note that it is one at $D = 4$; with $D = d + 1$ that is
$TS : A = 2/(d - 1)$, the count of tilts against turns, which gives their four its reason and joins it to the wall. M5
Theorem 4.2(3) has the leading powers' ratio $r(d)$ against the ladder's $d - 1$ for every $d$; `test_697` (P1, P3, P6)
checks the root, the group condition and that ratio.

*See also §51, §58, §62, §66, §67, §68, §71.*

---

## §34k. Gravity is induced, and the metric is not sourced

**Proposition 34k.1 (the matter kernel defines the metric).** *With matter stress
$T$ present the corrugation operator is $-\partial_i(K^{ij}\partial_j)$ with
$K^{ij} = \sigma\delta^{ij} + T^{ij}$. **That is $-\sqrt g\,\Delta_g$ exactly, for
the one metric with $\sqrt g\,g^{ij} = K^{ij}$** — in four dimensions*

$$g_{ij} \;=\; (\det K)^{1/2}\,(K^{-1})_{ij},\qquad
g_{ij} \;\simeq\; \sigma\Big(\delta_{ij} - \frac{T_{ij} - \tfrac12\delta_{ij}\,\mathrm{tr}\,T}{\sigma}\Big)\ \text{to first order},$$

*the trace-reversed combination, as a contact term (Remark 34k.4). The operator's
symbol metric is $K^{-1} \simeq \frac1\sigma(\delta - T/\sigma)$, which differs from
$g$ by the conformal factor $(\det K)^{1/2}$.* `test_256`. *Normalisation:* at $T = 0$ this gives $g = \sigma\delta$, a constant rescaling; $G$ in Corollary 34k.2 is read off the unit-normalised metric $g/\sigma$, i.e. with the kinetic operator divided by $\sigma$.

**$T$ does not add a term to the operator — it defines the metric.**

**Corollary 34k.2.** *The heat kernel of Laplace–Beltrami for **any** metric gives
$(c_1\Lambda^2)\int\sqrt g\,R_g$ with $c_1$ **universal**. Hence
$1/16\pi G = c_1\Lambda^2$ is the same with or without $T$: **matter does not
correct the coupling; it enters the metric the coupling multiplies.*** *Scope:
this uses a measure covariant in $g$; with the flat measure the symbol metric and an
endomorphism term enter (`test_256` P2). For the leaf-by-leaf measure of §34j Route 2,
where $G$ comes from the energy rung, matter changes $G$ only through the ratio
$\gamma = \sigma_s/\sigma_a$ of its leaf and advance stiffnesses, as
$G_T/G = 2\sqrt\gamma/(1+\gamma)$: exactly unchanged for 4D-isotropic stress ($T_{ij}\propto\delta_{ij}$, i.e. vacuum
energy, where $\sigma_s = \sigma_a$), unchanged at first order for any matter, and shifted at second order by
$-(\rho+p)^2/8\sigma^2$ — a medium effect suppressed by the square of density over
Planck density.* `test_259`. *The caps that the kernel's positivity puts on every field are Proposition 40.3.*

> **There is one metric — the leaf's induced metric. The corrugation propagates on
> it, matter lives on it, and the Einstein–Hilbert term is its own. The theory is
> not bimetric, and the self-consistency question closes by construction.**

**Remark 34k.3 (the metric's dynamics come from the effective action).** *"$\langle T\rangle$ sources
$h$" is the **semiclassical** picture. In an induced theory the metric's dynamics
come from varying the effective action, not from a composite expectation value.*

**Remark 34k.4 (the stretch quantum).** [E4/OS] *The leaf's area is a square root, $\sigma\sqrt{\det g}$ with
$g = \delta + \nabla f\otimes\nabla f$, and the square root of a determinant is the stationary value of the Polyakov form
over an intrinsic metric $\gamma$ (Brink, Di Vecchia and Howe 1976; Howe and Tucker 1977): in four dimensions*
$$\sigma\sqrt{\det g} = \mathop{\rm stat}_\gamma\ \tfrac\sigma2\sqrt\gamma\,\big(\gamma^{mn}g_{mn} - 2\big),$$
*a minimum along $\gamma$'s shape and a maximum along its scale, the conformal factor's usual sign. So the corrugation
measure, written out, already integrates the leaf's intrinsic metric, and nothing is added: $f$ enters only through
$\tfrac\sigma2\sqrt\gamma\,\gamma^{mn}\partial_mf\,\partial_nf$, Proposition 34k.1's kernel. Integrating the corrugation
gives $\gamma$ the pairs' induced action, the Einstein–Hilbert term with $G\Lambda^2 = 6\pi$ and the pairs' zero-point
energy $c_v\sqrt\gamma$. About flat space the transverse-traceless part of $\gamma$ then carries*
$$\frac1{64\pi G}\,(\partial h)^2 + \frac{\sigma - c_v}4\,h^2,$$
*the tension's pinning against the pairs' zero-point energy. They are one quantity, counted once (W1 Corollary 5.3;
§34m), so $c_v = \sigma$, the mass term vanishes, and the propagator is $32\pi G\,P^{TT}/k^2$: a pole with general
relativity's residue. This is the stretch quantum: a corrugation pair bound into one packet through the area's own
metric, with two helicities (§34ca), massless and moving at $c$, which OS reconstructs as general relativity's graviton
at low energy.* `test_708`; `test_707` P6–P7.
- *The free pairs sit above it.* Two corrugons that are not bound form the continuum, a convolution of two massless
  propagators with a branch cut. Its TT weight grows as $s^2$ from $s = 0$ (`test_707` P2), and on the $S^3$ stack TT
  level $L$ starts at frequency $L + 4$, above the one-quantum level $\sqrt{L(L+2)}$ (`test_262`).
  $\langle\nabla_if\,\nabla_jf\rangle$ itself is a one-loop expectation value, algebraic in $T$: Proposition 34k.1's
  contact term.
- *Why the pole is needed.* Matter couples to the corrugation only in pairs (§84.5), and pairs cannot carry what is
  observed. Pair emission from PSR B1913+16 is $3\times10^{-282}$ of the quadrupole power, against $0.9983 \pm 0.0016$
  observed. A pair moving at $c$ is collinear and carries no TT polarization, so $2\times10^{-43}$ of the continuum's
  weight lies inside GW170817's speed window. Pair exchange between two masses falls as $r^{-7}$, not $r^{-1}$
  (`test_707` P3–P5). Newton's law and the radiation are the induced action's saddle in $\gamma$ (Theorem 34k.10), and
  the stretch quantum is the fluctuation about that saddle, with the same weight and the same $G$.
- *Why it is massless.* With $c_v \ne \sigma$ the mode would have $m^2 = 16\pi G(\sigma - c_v)$, $36\pi$ in Planck units
  ($10.6\,m_P$) with no zero-point term. The identity that keeps the tension from gravitating (Proposition 34k.7) keeps
  the stretch quantum massless. In four dimensions the remainder $\tfrac\sigma2\sqrt\gamma\,\gamma^{mn}\delta_{mn}$ has no
  TT quadratic part at any scale (`test_708` P4). $\gamma$'s conformal factor has no stationary point at $c_v = \sigma$:
  it is the advance and the lift, which the stack fixes (Proposition 34k.7, §34ca).
- *Where it sits.* The graviton itself is a landing on a known result. KS's route is the area's square root:
  Sakharov–Adler induced gravity gets its pole by integrating an independent metric, and here that integral is the
  leaf's own area written out, with no second metric. **Remarkable:** a massless spin-2 mode built from a scalar
  normally needs an emergent gauge symmetry to protect it (Gu and Wen's lattice models, arXiv:0907.1203), and an
  induced graviton's mass is normally a separate fine-tuning; here the mass is the tension minus the zero-point energy,
  which W1's saturation already sets to zero. Weinberg–Witten does not apply: it needs exact Lorentz invariance, and here
  Lorentz invariance is reconstructed below the wall, broken at order $(E/\Lambda)^4$ by the Hurwitz lattice (§109.4).

**Remark 34k.5 (classical radiation is the stretch quanta's coherent state).** *Classical gravitational
radiation follows the Euler–Lagrange equation of the induced action, general relativity's, with the quadrupole formula.
The stretch quantum has the same weight and the same $G$, so the classical wave is its coherent state, as a sound wave
is the phonons': the pole is the corrugated leaf's quasiparticle, and the two-corrugon continuum is the free pairs above
it. Binary pulsar timing is unaffected. Corrugations move at $c$ exactly: the leaf-by-leaf two-point function continues, mode by mode, to energy equal to momentum (Remark 34j.7). The only radiating modes are the stretch's two helicities, and the quadrupole formula, Isaacson's flux and Peters–Mathews' enhancement follow from the induced field equations, meeting PSR B1913+16, PSR J0737−3039 and GW170817 (§84.1, `test_319`).*

**Remark 34k.6 (the continuation of the kernel).** *Splitting the advance
direction off and sending $\tau\to it$ gives the dispersion
$(\sigma+T^{\tau\tau})\omega^2 = (\sigma\delta^{ab}+T^{ab})k_ak_b$, hence
$c^2 = 1 + T_{kk}/\sigma - T^{\tau\tau}/\sigma$ — **a direction-dependent light
speed set by the local stress.** This is a **medium** effect, not a violation of
Lorentz invariance: there is no preferred frame, and the frame is set by whatever
matter is present. Its size at nuclear density is of order $10^{-79}$.*

**Proposition 34k.7 (the tension does not gravitate).** [E4/OS] *The tension $\sigma$ does not gravitate. It is
the baseline the kernel's metric is measured against, and gravity is matter's departure from it.* `test_653`.

*Proof.*
- *The kernel.* A stress constant in $E^4$, $T = c\,\delta$, only rescales the kernel, $K = (\sigma + c)\delta$, and
  Proposition 34k.1 then gives $g = (\sigma + c)\delta$: a constant factor, the unit, which the normalisation $g/\sigma$
  removes. Nothing is curved, and $G$ is unchanged (Corollary 34k.2, exactly for 4D-isotropic stress). The tension is
  such a stress: it is the corrugation's zero-point energy (§34m), the baseline $\sigma\delta$ the kernel is built on.
  A stress that varies across $E^4$ does deform the metric. (P1, P2)
- *The sweep counts $E^4$ distance.* Between two leaves the advance is a distance, not a time (Remark 2.6c). The native
  measure counts the tension as $\sigma W_0$ per unit of advance (§34j, Route 2), so on the concentric stack the sweep
  is $\sigma\int W_0\,da = 2\pi^2\sigma\int a^3\,da$. As a functional of the history $a(t)$ (which leaf carries which
  proper time) this is a boundary term: its Euler–Lagrange expression vanishes identically. (P7) For any leaf, round or
  not, the sweep between two of its positions is $\sigma$ times the $E^4$ volume between them, which those two positions
  alone fix, so no deformation of the history between them changes it (Theorem 34k.10's $\sigma\,\mathrm{Vol}_{E^4}$).
- *The history.* Label the leaves by their $E^4$ radius $a$, and let the lapse $N_a = dt/da$, the proper time per unit
  of advance, be the history's unknown. The Einstein–Hilbert and matter terms depend on $N_a$; the tension's sweep
  does not. Varying $N_a$ gives $H^2 + 1/a^2 = (8\pi G/3)\rho$, with $\sigma$ absent. (P10)

*Where §5 differed.* §5's dimensional step read the sweep's $d\tau$ as the matter's proper time, $N\,dt$. That puts
$\sigma$ on the proper volume and into the constraint, $H^2 + 1/a^2 = (8\pi G/3)(\sigma + \rho)$, with $H = \Lambda$ in
vacuum (Remark 34j.10). Remark 2.6c rules that reading out on every stack but one of parallel hyperplanes: spacing
shared by the whole leaf is not a clock rate. (P4(a))

*Two other readings.*
- With the volume held fixed, the history frees a constant with $w = -1$ (the unimodular class).
- With the lapse fixed before varying, it frees a $C/a^3$ term, the comoving matter's normalisation (the mimetic class,
  Chamseddine and Mukhanov 2013).

$\sigma$ is absent in both. (P4(b), P4(c), P9)

*Scope.* What gravitates is stress that is not constant in $E^4$:
- matter, through $\rho + p$ (row 17.8);
- vacuum energy that is constant in the physical metric of a curved history, which varies across the stack.

The observed cosmological term is the reflection leaf's well, $3/8\pi G\ell^2$, with $w = -1$ (Remarks 5.4 and 5.7,
§50, §70.1): the multipole sum on the leaf of radius $\ell$, with coefficient one and ratio $1/(\Lambda\ell)^2$ to the
tension, and no cancellation anywhere. The hosted fields' vacuum energies enter the wall's zero-point sum, counted once
in the tension, and need no condition (§97). There is no vacuum-energy problem: $\ell$ is measured, as $H_0$ is, and
what sets its value is ledger row 24.

*Prior art.* Unimodular gravity removes vacuum energy from the field equations by fixing the volume form, and makes
the cosmological term a constant of integration (Anderson and Finkelstein 1971; Weinberg 1989, §VII; Henneaux and
Teitelboim 1989; Ellis, van Elst, Murugan and Uzan 2011). KS reaches the decoupling from $E^4$'s own volume: the tension
lives on the ambient's distances, not on the reconstructed spacetime's.

**Remark 34k.8 (the tension as stiffness: what gravity is measured against).** *Gravity on the leaf is matter
denting it against the tension's pull to the round sphere. The dent law, the closed-leaf Gauss law (Proposition 42.1;
`test_271`, `test_298`), is the constraint $R = 16\pi G\rho$ read on the leaf. The tension does not appear in it as a
source; it sets how far a given density dents the leaf. With $G = 6\pi/\Lambda^2$ and $\sigma = \Lambda^4/16\pi^2$,
$G = 3/2\sqrt\sigma$ in Planck units: a stiffer leaf, a weaker gravity. The gravitational action is all on the leaf
(§34b): the flat region's action is its boundary rung, Gibbons–Hawking–York (§34b.1), whose change along the advance is
the Einstein–Hilbert rung by Steiner's chain. The tension rung is the flat ambient's own volume.*

**Remark 34k.9 (mass sets the volume element, light does not).** *The kernel's volume element is
$\sqrt g = (\det K)^{1/2}$, with $\det(\sigma\delta + T) = \sigma^4 + \sigma^3\,\mathrm{tr}\,T + O(T^2)$ and
$\mathrm{tr}\,T = -\rho + 3p$.*
- *Radiation is traceless, so it leaves the volume element unchanged at first order. Dust changes it by $-\rho/2\sigma$.*
- *Mass is also the advance's share of the four-speed budget, $u_w = m/E$ (row 161). In the kernel the volume, the clock
  and the mass are one quantity.*
- *Light still gravitates, through $\rho + p$. But it has no proper time and defines no leaf (Corollary 2.5, (P)): it
  rides on the reconstruction that massive matter's clocks carry.*
- *Radiation does change the volume element at second order, by $O(\rho^2/\sigma^2)$.* (P8)

**Theorem 34k.10 (the action gives Einstein's equations).** [E4/OS] *Let the measure be the postulate's: the one
corrugation field $f$ below the step wall, $\lambda_\ell = \ell(\ell+2) \le (\Lambda a)^2$, and the hosted fields $\Phi$
with stress $T$, with no sum over topologies and no metric beyond the leaf's own, which the area's square root
integrates (Remark 34k.4, §41.4):*
$$Z_E = \int_{\lambda_\ell \le (\Lambda a)^2}\mathcal Df\,\mathcal D\Phi\;e^{-S_E[f,\Phi]},\qquad
S_E = \sigma\int\sqrt{1 + \lvert\nabla f\rvert^2}\,dV_3\,da + S_E^{\rm matter}[\Phi, g],$$
*whose quadratic part is $\tfrac12\int\mathsf K^{ij}\partial_if\,\partial_jf$ with the kernel $\mathsf K = \sigma\delta + T$ (Proposition 34k.1).
Integrating out $f$ gives the Euclidean effective action, a functional of the kernel's metric $g$ and of $\Phi$, with $K$
the boundary's extrinsic curvature trace:*
$$I_E[g, \Phi] = \sigma\,\mathrm{Vol}_{E^4} - \frac1{16\pi G}\int\sqrt g\,R\,d^4x - \frac1{8\pi G}\oint\sqrt h\,K\,d^3x
+ \int\sqrt g\,\mathcal L_{R^2}\,d^4x + I_E^{\rm matter}[\Phi, g],$$
*with $1/16\pi G = c_1\Lambda^2 = \Lambda^2/96\pi^2$ ($G\Lambda^2 = 6\pi$), $\sigma = \Lambda^4/16\pi^2 = 9/4$, and
$\mathcal L_{R^2}$ quadratic in the curvature with dimensionless coefficients that the wall fixes. Then:*
1. *The tension's term counts $E^4$'s volume, not $g$'s, and drops out of the variation (Proposition 34k.7).*
2. *Stationarity in $g$ gives*
   $$G_{\mu\nu} + \Lambda_{\rm obs}\,g_{\mu\nu} = 8\pi G\,T_{\mu\nu} + E_{\mu\nu},$$
   *with $T^{\mu\nu} = -(2/\sqrt g)\,\delta I_E^{\rm matter}/\delta g_{\mu\nu}$, $\Lambda_{\rm obs} = 3/\ell^2$ the reflection
   leaf's well (Remark 5.4), and $E_{\mu\nu}$ the variation of $\mathcal L_{R^2}$. $E_{\mu\nu}$ vanishes on every Einstein
   metric, $R_{\mu\nu} = \Lambda_{\rm obs}g_{\mu\nu}$, so Schwarzschild, Kerr, Kottler and de Sitter solve the equations
   exactly. Inside matter it is of order $R/\Lambda^2$ against $G_{\mu\nu}$: $6\times10^{-80}$ at nuclear density.*
3. *The continuation $\tau = it$ (§4) takes $I_E$ to $-iS_L$,*
   $$S_L[g, \Phi] = \frac1{16\pi G}\int\sqrt{-g}\,R\,d^4x + \frac1{8\pi G}\oint\sqrt{\lvert h\rvert}\,K\,d^3x
   - \int\sqrt{-g}\,\mathcal L_{R^2}\,d^4x + S_L^{\rm matter}[\Phi, g],$$
   *whose Euler–Lagrange equations are the same equations in Lorentzian signature. That is general relativity, with
   $G$ and $\Lambda_{\rm obs}$ fixed and every correction of order curvature over $\Lambda^2$.* `test_669`.

*Proof.*
- *The effective action.* The heat kernel of the kernel's Laplace–Beltrami operator gives three local terms: $\Lambda^4$
  times the volume, the tension (§34m); $\Lambda^2\int\sqrt g\,R$ with a universal coefficient, for any metric and with
  or without matter (Corollary 34k.2); and curvature squared at order $\Lambda^0$, whose coefficients the wall fixes
  (Remark 34j.9: on the round leaf this is the $(1/576\pi^2)\int R^2\,dV$ in $31/240a$). The boundary term is the flat
  region's own action, its Gibbons–Hawking–York rung, which changes along the advance by the Einstein–Hilbert rung
  (Steiner's chain, Remark 34k.8): on the round leaf both are $3\pi a/2G$ (P4). On the $S^3$ stack these are Route 2's
  rungs, $(\Lambda^4/16\pi^2)W_0 + (\Lambda^2/24\pi^2)W_2 + 31/240a$ per unit advance (Theorem 34j.3, Remark 34j.9).
  The metric is the kernel's, the only one (Proposition 34k.1); the area's square root integrates it, and nothing
  else does (Remark 34k.4).
- *The sign and the size* (`test_694`; ledger row 201). The induced action is minus the modes' entropy,
  $I_E = -S_{\rm modes}$ with $S_{\rm modes} = \ln Z + \langle S_E\rangle$, the Legendre transform of Proposition 34f.2.
  Mode by mode on $\mathbb R\times S^3$, with $E^2 = n^2 - 1$ and $W^2 = \Lambda^2 - E^2$ on the unit leaf,
  $-\ln Z = \sum_nn^2[E\arctan(W/E) - W]/\pi$: the zero-point part's curvature term is $+\tfrac12$ in units of
  $\Lambda^2/96\pi^2$, the count of frequencies under the wall $-1$, total $-\tfrac12$ (P4). $\langle S_E\rangle$ adds a half
  per mode by equipartition, so $S_{\rm modes}$'s coefficient is $1$, on $\mathbb R\times S^3$, $S^4$ and $S^2\times S^2$
  alike (P2, P3). The reason is that the count is the entropy: a Gaussian mode at $x = \lambda/\Lambda^2$, with the
  measure's unit fixed at the wall, carries $\tfrac12 - \tfrac12\ln x$ nats, the curvature term weights every $x$ in
  $[0, 1]$ equally, and $\int_0^1(\tfrac12 - \tfrac12\ln x)\,dx = 1$: one nat per mode (P1). So
  $I_E \supset -(\Lambda^2/96\pi^2)\int\sqrt g\,R = -(1/16\pi G)\int\sqrt g\,R$, attractive, with $G\Lambda^2 = 6\pi$. The
  same line is in the ladder: a closed leaf has zero total energy, matter and gravity together (the Hamiltonian
  constraint), so its action per unit advance is $0 - TS = -F = -(1/16\pi G)\int R$ (Proposition 34f.2), the reduced
  Euclidean Lagrangian of the closed leaf at rest, $-3\pi a/4G$ (P5). Route 2's zero-point sum,
  $+(\Lambda^2/48\pi^2)\int R$, is the energy rung and carries the opposite sign (C1); $\ln Z$ alone has half the
  coefficient, $G\Lambda^2 = 12\pi$ and $\sigma = 9$, the values `test_257`'s one-field proper-time $G$ found (P6). So
  $\sigma$ is read from the energy rung (Route 2) and $G$ from the entropy; the volume term of $-S_{\rm modes}$,
  $-\tfrac38\Lambda^4/16\pi^2$ per unit volume, drops out of the variation as the tension's does (Proposition 34k.7).
  Remark 34j.7's wall cuts the leaf's modes and leaves the advance exact, as reflection positivity needs; the count's
  wall, $n^2 - 1 + (a\omega)^2 \le (\Lambda a)^2$, cuts mode and frequency together. Both sit at $\Lambda$: the energy is
  read on the first and the entropy on the second.
- *(1)* The sweep counts $E^4$ distance: in any leaf label it is the derivative of $\pi^2\sigma a^4/2$, a boundary term
  in the history, while the proper-volume reading puts $\sigma$ into Friedmann's equation (P2; Proposition 34k.7).
- *(2)* Hilbert's variation: $\delta(\sqrt g\,R) = -\sqrt g\,G^{\mu\nu}\delta g_{\mu\nu}$ plus a divergence, which the
  boundary term cancels (P1, on the general spherically symmetric metric). The matter's variation defines $T$. The
  reflection leaf's well is a vacuum stress $-\rho_\Lambda g_{\mu\nu}$ with $\rho_\Lambda = 3/8\pi G\ell^2 =
  \sigma/(\Lambda\ell)^2$; moved to the left it is $\Lambda_{\rm obs} = 8\pi G\rho_\Lambda = 3/\ell^2$, and $S^4(\ell)$ solves
  the vacuum equations (P3). In four dimensions the Gauss–Bonnet combination is a total derivative (P6(a)), so
  $\mathcal L_{R^2}$ acts through $R^2$ and $R_{\mu\nu}R^{\mu\nu}$. Their variations are built from $R_{\mu\nu}$ and $R$
  and vanish where $R_{\mu\nu} = \Lambda_{\rm obs}g_{\mu\nu}$ (P6(b), on $S^4$ and on Euclidean Schwarzschild). Inside
  matter $R_{\mu\nu}$ is set by $8\pi GT_{\mu\nu}$, so $E_{\mu\nu}/G_{\mu\nu} = O(R/\Lambda^2)$ (P6(c)). The leaf's
  Casimir term is of the same order: $31/240a$ against the Einstein–Hilbert rung $\Lambda^2a/4$ is $(31/60)/(\Lambda a)^2$.
- *(3)* With $\tau = it$ and the lapse continued, the reduced Euclidean Lagrangian is minus the Lorentzian one, so
  $I_E = -iS_L$, and the Euclidean constraint $(a'/N)^2 - 1 = -(8\pi G/3)\rho a^2$ becomes Friedmann's (P5). In
  general, OS reconstructs the Lorentzian theory from the measure (§4), and the continued action's saddle is the
  classical solution: closed FRW (Remark 25a.1a), static stars with the lapse as tilt times focusing (§83), frame
  dragging with $j = 1/F$ (Proposition 33.3), Kerr's leaf (§32), and radiation with the quadrupole formula (§84.1).
  The metric's TT two-point function is the stretch quantum's pole, $32\pi G/k^2$, with the two-corrugon continuum
  above it (Remark 34k.4).

*Where it sits.* The field equations are general relativity's, a landing on a known result. KS's route is one
field, one wall and the kernel's metric in $E^4$. Standard physics posits the Einstein–Hilbert action and measures
$G$; here the action is induced, with $G$ fixed by the wall ($G\Lambda^2 = 6\pi$), and the tension, which would be a
Planck-scale cosmological term, does not gravitate. Two features are cleaner than an effective field theory gives
them. The curvature-squared coefficients are numbers, not running counterterms, because the wall is fixed. And
their corrections vanish on every vacuum solution, so the black holes, the exterior of every star and gravitational
waves in vacuum are general relativity's exactly; matter sees a correction of order $10^{-79}$ at nuclear density, and
the leaf's Casimir term is $1/(\Lambda a)^2$ of the Einstein–Hilbert rung. The restrictions the leaf adds on top (the
selection of §§11–16, the ceiling, the density cap) are the stronger content: they exclude possibilities general
relativity admits freely, none of them observed.

*See also §49, §58, §65, §67, §68, §69.*

---

## §34l. The area law is a consequence, not an input

Free-field entanglement entropy across a surface of area $A$ with cutoff
$\varepsilon = 1/\Lambda$ is $S_{\rm EE}\sim\kappa A\Lambda^2$, and induced gravity
gives $1/16\pi G = c_1\Lambda^2$. **The ratio $S_{\rm EE}/(A/G)$ is therefore
independent of $\Lambda$:**

> **$S = A/4G$ is not a coincidence of coefficients. It is the same cutoff doing
> both jobs.** *This is the induced-gravity account of black hole entropy, due to
> Jacobson.*

**Remark 34l.1 (why the usual obstruction is absent).** *In induced-gravity models
the constituents carry **non-minimal coupling**, and then the entropy is $S - Q$
rather than the entanglement entropy alone. **The reason the coupling is needed is
specific: to eliminate divergences in $G$.** And Jacobson and Satz identify why it
breaks the match — non-minimal couplings **affect the bulk but not the boundary
couplings**. So $\xi$ shifts $G$, a bulk coupling, while the entanglement entropy
is a **boundary** quantity. **That mismatch is a bulk–boundary grading statement,
and it is the same grading as §34i.** Here the cutoff is physical and finite — the
ceiling of §34j — so the divergence never arises and no non-minimal coupling is
required to cancel it.*

**Remark 34l.2 (volume against area).** *A **thermal** count of modes in a region
scales as volume; an **entanglement** count across a surface scales as area. The
area law requires the entanglement reading — a thermal count of corrugation modes
below the ceiling would give the $k=0$ rung, not $k=1$, and would contradict §34f.
**The ceiling regulates the entanglement sum; it is not a phase-space cell.***

**Remark 34l.3 (the route).** *The last step is Susskind–Uglum's and Jacobson's theorem, in the case where it is
clean: one minimally coupled field and no contact term. KS supplies everything that feeds it: gravity induced by the
embedding's one corrugation field (§34j, Corollary 34k.2), so the entanglement across the surface and $1/4G$ come from
the same field. The argument is on the **static** leaf. The corrugation, minimally coupled in
flat $E^4$, is conformally coupled on the $S^3$ stack in $u = \ln a$ (§4a.2c, `test_262`),
which Proposition 4a.2 covers, and it is reflection positive mode by mode (§34j Route 2,
Remark 37.2). Every massive field is covered by the turn (Proposition 4a.2e).*

---

## §34m. Parameter counting

The coefficients $a_0$, $a_1$, $a_2$ of **one** heat-kernel expansion furnish the
cosmological term, Newton's constant, and the conformal anomaly. **The cutoff is
not free — it is the causal ceiling — and $\sigma$ is forced by Theorem 34j.3.**

| | free parameters in the gravity sector |
|---|---|
| general relativity $+\ \Lambda + R^2$ | **three** |
| here | **zero** |

**Field content.** Only the corrugation induces $G$, and it is one field (Remark 34j.8). Every
other field enters as stress in the kernel and leaves $G$ unchanged (Corollary 34k.2, `test_259`),
and the caps cover every field (Proposition 40.3).

**Counting.** *At ceiling saturation the induced $a_0$ equals $\sigma$ exactly, for every wall
shape and in every dimension (§34j, Route 2; §71): the tension is the corrugation's own
zero-point energy, one quantity counted once. It does not gravitate (Proposition 34k.7). The observed
term, the reflection leaf's well, is $1/(\Lambda\ell)^2$ of it in size, the throat's count of Planck cells
(Remark 5.4); what sets $\ell$ is the open step.*

*See also §49, §50, §70.*

---

## §34n. In $n = 3$ the Einstein–Hilbert rung is Fisher information

**Proposition 34n.1.** *For a conformal leaf $g = \rho^2\gamma$ on the unit $S^3$, with $\zeta = \ln\rho$,*
$$R(g) = \rho^{-2}\big(6 - 4\Delta\zeta - 2\lvert\nabla\zeta\rvert^2\big), \qquad
W_2 = \tfrac12\int R\,dV_g = 3\int\rho\,dV_\gamma + \int\frac{\lvert\nabla\rho\rvert^2}{\rho}\,dV_\gamma .$$
*So the Einstein–Hilbert rung is three times the conformal factor's mass plus its Fisher information, and its excess
over the round value $6\pi^2$ at fixed $\int\rho = 2\pi^2$ is exactly the Fisher information. With $\rho$ normalised to unit
mean, the sharp logarithmic Sobolev inequality on $S^3$ gives $\int\rho\ln\rho \le \tfrac16\int\lvert\nabla\rho\rvert^2/\rho$
(Bakry–Émery, with $\mathrm{Ric} = 2$; Mueller and Weissler 1982), so the rung bounds the conformal factor's entropy.*
The identity holds only in $n = 3$: there $dV_g = \rho^3dV_\gamma$ and the factor $\rho^{-2}$ in $R$ leave one power of $\rho$,
so that the integration by parts of $-4\rho\Delta\zeta$ gives $4\int\lvert\nabla\rho\rvert^2/\rho$. Varying the excess gives
$-4\Delta\sqrt\rho/\sqrt\rho$, the form of Bohm's quantum potential (§58). (`test_623` P3)

---

## §34e. Embedding gravity and KS: two different ideas

*The physics prior art cited in Papers I, II and IV and in the mathematics paper, collected here.*

The Regge–Teitelboim programme and its descendants also treat spacetime as an embedded
object in a flat ambient space. The two are not variants of one idea, and the differences are
structural rather than presentational.

| | Regge–Teitelboim and descendants | this framework |
|---|---|---|
| ambient | Minkowski | **Euclidean** |
| embedded object | **spacetime**, the world volume | a **spatial slice** |
| method | vary the Einstein–Hilbert action with respect to the embedding functions | vary no embedding: realizability is a constraint, and the induced action is varied in the metric (Theorem 34k.10) |
| field equations | Einstein's contracted with the extrinsic curvature — **weaker** than Einstein's | Einstein's, **unchanged** |
| effect on solutions | **more** of them; the surplus is read as geometrical dark matter | **fewer** configurations |

References: Regge and Teitelboim (1977); Deser, Pirani and Robinson (1976); Pavšič (1985);
Tapia (1989); Paston and Franke (2007); Paston and Sheykin (2013). The
codimension matters too: those programmes generally work at codimension $\ge 2$, where the
Gauss equation does **not** determine the second fundamental form and the algebraic reduction
of §11 is unavailable.

**In short: that programme generalises general relativity by making the embedding dynamical;
this one restricts it by making the embedding a selection criterion.** Opposite directions on
a superficially similar setup.

---

# Part 12 — Terminology and grading

## §35. Distinct quantities that are routinely confused

The following are separated by definition.

### §35.0 Three objects called "Lorentz"

1. **The tangent-space stabiliser**, $O(3,1)$ at a point, boosts included. Automatic from the
   signature, hence from Corollary 2.4. Present at every point of every spacetime.
2. **The isometry group of the spacetime**, solution-dependent. Contains boosts only for
   Minkowski, de Sitter and anti-de Sitter; closed FRW has $SO(4)$ and no boosts. This is
   what the reconstruction of §4 returns, and it returns whichever group the reconstructed
   geometry has.
3. **The symmetry of the four-velocity constraint surface**: $S^3$ with $SO(4)$ in $E^4$,
   and $H^3$ with $SO(3,1)$ in special relativity: angle addition and rapidity addition. They are
   real forms of one complex quadric, and the quarter turn takes one to the other (Proposition 2.1a,
   Remark 2.6a).

The covariance of the field equations refers to (1): a statement about whose equations are being used. **It is not a statement about
where the signature comes from, which is the output of Theorem 4.2 (Proposition 4.3).** "The
reconstruction returns the isometry group" refers to (2). (3) is the quarter turn's (Proposition 2.1a,
Remark 2.6a).

### §35.1 Two objects called "lapse"

The symbol $A$ in §§21 and 24 is the **radial metric function** of a
spherically symmetric leaf, $g_{rr} = A^2$; it is a property of the three-geometry. The $N$
of §§25.7, 28 and 25a is the **ADM lapse** of a four-dimensional decomposition, $N=\sqrt f$
at a horizon. They are different objects and the shared word is an accident of usage.

### §35.2 The congruence, named once

Throughout, **the leaf is the proper-time foliation of the cosmic
dust congruence**; the frame it defines is the CMB frame; and local structure *threads* that
foliation rather than defining a second one. Several apparent ambiguities in §§6, 25 and 26 dissolve once it is
stated.

### §35.3 The original four

The following are routinely confused and are here separated by definition.

**Lift.** $\sqrt{k/(1-k)}$, the rate at which the shell family climbs into the fourth Euclidean direction: $v_4 = \mathrm{sign}(\Phi')\cdot\mathrm{lift}\cdot\Phi'$. Condition (B). *Two other uses, distinct objects:* the leaf-normal part of matter's leaf-to-leaf advance, as against the tangential slip (Remark 25.8); and the conformal perturbation $\zeta = \delta\ln a$ of a leaf (Remark 31.3).

**Slip.** The leaf-*tangential* part of matter's motion in $E^4$ (Proposition 25.6). Condition (B); a statement about placement and threading. Carries no tensor content.

**Meridional drift.** The latitude component $u_\theta$ of the matter four-velocity in the Lorentzian spacetime, required for irrotationality in a rotating field. Condition (A). Note that the congruence of Theorem 9.1 is normal to the leaf by construction, so the drift is not matter sliding along the leaf: it is the leaf normal tilting in latitude.

**Chart drift dipole.** $\vec W = (P'/S,\,Q'/S,\,S'/S)$, with the factors of $S$ that Theorem 21.3 carries: the $\ell=1$ part of the Möbius chart flow (Corollary 21.4). Condition (B); a statement about how the stereographic chart moves from shell to shell. It shares the word "drift" with the meridional drift and is a different object.

### §35.4 Two integrals both called $J$

The corpus computes **two** integrals and reports them side by side:

$$J_{\rm signed} = \int \det K\,dV \;=\; \deg(\nu)\,\lvert S^3\rvert \;=\; 2\pi^2,
\qquad
J_{\rm abs} = \int \lvert\det K\rvert\,dV .$$

Since $\sqrt{\det\mathbb M} = \lvert\det K\rvert$, the intrinsic integral $\int\sqrt{\det\mathbb M}\,dV_g$
is $J_{\rm abs}$; $J_{\rm signed}$ needs the branch sign $\mathrm{sgn}\det K = \mathrm{sgn}\,P$ as well.

The **signed** one is topological. It survives arbitrary corrugation: measured
$J_{\rm signed}/2\pi^2 = 1.000000000000$ at $\min\kappa_{\rm mer} = -23$. The
**unsigned** one is Chern–Lashof total absolute curvature; at that same
configuration it is $15.29\times 2\pi^2$, as the bound requires. They agree while
$\det K$ keeps one sign and separate exactly at $2kA = 1$, with $k$ and $A$ the wavenumber and
amplitude of §34b's corrugated profile $\psi = \sigma + A\sin2k\sigma$ (not the $A$ of §35.1).

Bare $J$ (MB's notation, Remark 34g.7, §39.5, §102) is the intrinsic $\int\sqrt{\det\mathbb M}\,dV_g$: it is $J_{\rm abs}$ on a
realization, and it is defined on every metric of $\mathcal U$, realizable or not.

**The degree identity (§34a, §35a) is about $J_{\rm signed}$; the non-realizability
certificate is about $J_{\rm abs}$.** They are two integrals, so the equality holding at
$\min\kappa_{\rm mer} = -23$ and the bound violated there concern different quantities.

### §35.5 Two conformal couplings

$\xi_c(D) = (D-2)/4(D-1)$, so

- $\xi = 1/8$ is the **three**-dimensional value: the Yamabe coupling of the
  **leaf**, the value at which the trace law matches the conformal Laplacian,
  and the coupling governing the conformal mode of the three-geometry;
- $\xi = 1/6$ is the **four**-dimensional value: the coupling at which a
  **matter field on the stack** is conformally invariant.

**Each holds in its own dimension.** See §4a.2 for what turns on it.

**What each coupling does.** A matter field on the stack is conformally coupled at $\xi = 1/6$, and its mode operator
on the leaf is $\lambda_n + 1 = n^2$, the four-dimensional conformal field's spectrum: **for matter, the leaf's spectral
geometry is quantum field theory's** (the stage operator $-\Delta + R/6$, §54.4; the Casimir term, Remark 34j.9; S1,
S2). The value $\xi = 1/8$ is the leaf's own: its Yamabe operator, $\lambda_n + \tfrac34$, governs the conformal mode of
the three-geometry, and the derived trace law reproduces it (on the unit $S^3$, $6\xi$ is $\xi R$; `test_169`).

### §35.6 Three objects called $\Lambda$

- **The cosmological constant** $\Lambda_{\rm cosm} = 8\pi G\sigma/c^4$ of §5.
- **The $S^2$ eigenvalue** $\Lambda = \ell(\ell + 1)$ of the shell harmonics in §§23–24.
- **The ultraviolet cutoff.** From §34j on, $\Lambda$ is the wavenumber cutoff, the wall; in §34d's mode count it is a
  Laplacian eigenvalue cutoff.

### §35.7 Two objects called $\chi$

- **The polar angle** on $S^3$, as in $d\chi^2 + \sin^2\chi\,d\Omega^2$.
- **The Euler characteristic** $\chi(M^4) = \deg\nu = 1$ of the four-dimensional body the leaf bounds, equal to the degree
  of its Gauss map (§34f). The leaf's own $\chi(S^3)$ is zero.

### §35.8 Objects called $\sigma$ and $K$

- **$\sigma$.** The tension ($\sigma = 9/4$ in Planck units, §5, §34j); the elementary symmetric functions $\sigma_k$ of the
  shape operator (§34a, with $\sigma_1 = H$); the advance variable $\sigma = \ln(r/\ell)$ on the stack (§4a.2c, §42.4);
  and the arc length of a profile curve, as in $\psi = \sigma + A\sin2k\sigma$ (§34b, §35.4). Each is local to its section.
- **$K$.** The shape operator or second fundamental form $K_{ab}$, throughout; the trace of a boundary's extrinsic
  curvature in a Gibbons–Hawking–York term (§34b.1, Theorem 34k.10); a convex body (§34g); and the mode count
  $K = \Lambda a$ (Remark 34j.5, §42.3). The stiffness kernel $K^{ij} = \sigma\delta^{ij} + T^{ij}$ of Proposition 34k.1 is written $\mathsf K$ where it meets a
  curvature $K$ (Theorem 34k.10, §65).

---

## §36. Two distinct normalities

**Lorentzian normality.** $u \perp \Sigma$ in the spacetime metric. This is hypersurface-orthogonality, automatic for any proper-time foliation, and is what Theorem 7.1 tests.

**$E^4$ advance-normality.** The displacement through the stack aligned with the Euclidean normal. Proposition 25.6 shows this fails for inhomogeneous matter, while Theorem 9.1 guarantees the former.

---

## §35a. Unitarity is geometrically unobstructed

**Nothing closes.** The profile vertex is a smooth minimum and the throat a 2-sphere, so the
leaf passes through. The leaf therefore remains a **single connected complete $S^3$** for the
entire history, and every leaf contains everything.

**No topology change.** A smooth family of embedded hypersurfaces cannot disconnect:
disconnection requires passing through a singular member at which the induced metric
degenerates and the configuration leaves $C^{k,\alpha}$ entirely.

**The arrow is orientational, not dissipative.** It comes from positivity of the generator and
complete monotonicity of the semigroup kernel; it fixes which direction is forward and
destroys nothing.

**The thermal parameters come from the leaf's own shape**, by Proposition 30.1: $\kappa$ is the
curvature of the profile curve at its vertex, and $\beta = 2\pi/\kappa$.

**The information problem.** A substantial part of the information-loss worry concerns
slices pinching off — the interior ending on a disconnected piece, information behind a
horizon that is subsequently not there. **Here the leaf stays connected**, because
hypersurfaces do not spontaneously disconnect, and the Page curve runs on the one leaf: the
radiation's entropy turns over at $\sqrt{\beta/(1+\beta)}\,M_0$, $0.796\,M_0$ on the leaf, and
returns to zero, with no remnant (the end of evaporation at $M/T = -\zeta(-1)$) and no firewall
(Propositions 41.3 and 41.5, §64.3 #6; ledger row 122). Unitarity holds.

**Where the Page curve comes from.** §41 obtains it from two saddles, the empty cut and the throat, the dominant one
taken (Proposition 41.3), as the island-formula derivations obtain the minimum by extremising generalised entropy.
Imposing $S = \min(S_{\rm rad}, S_{\rm throat})$ directly would assume the answer: feed a rising and a falling curve
into a minimum and a Page curve appears whatever the curves are. The geometric identifications (island $=$ unswept
worldline segment, entangling surface $=$ throat) are KS's interpretive contribution.

**The evaporation law.** $A \sim M^2$ comes from the certified Flamm embedding and $T \sim 1/M$ from Proposition 30.1,
so $dM/dt \propto -1/M^2$ follows from KS's own ingredients. The $T^4$ exponent is dimensional in three spatial
dimensions. The coefficient is the greybody-weighted sum over the channels: the hosted fields' and, in the
gravitational channel, the corrugon's $s = 0$ mode and the stretch quantum's two helicities (Proposition 41.3).

**The strong version — enforced for every leaf: by convexity for convex leaves, by topology for the rest.** Connectedness holds on every leaf. **For convex leaves:** a convex body cannot pinch and Huisken's flow preserves convexity (§26c). **Non-convex embedded leaves do exist** — a radial graph is star-shaped, strictly weaker than convex — and for them topology does the work:
**What protects connectedness for non-convex leaves is topology, not the criterion.**
Along an embedded family closing toward a neck pinch, the criterion stays satisfied —
$\tilde K = \mathrm{sign}(\det K)\,K$, so Codazzi holds on each side — and is silent only on
degenerate spheres that close onto the neck; the neck's curvature diverges,
$\det\mathbb M \sim 16(1-\varepsilon)^{-8}$; and the topological rung
$W_3 = \int\det K\,dV = 2\pi^2$ is pinned along the whole family, while two separate lobes
would need $4\pi^2$ (`test_260`). So no smooth family crosses a pinch — $W_3$ would have to
jump — and the criterion never diverges on the way. Nor can the advance drive a leaf there.
The advance is monotone, so the regions the leaves enclose are nested and no neck narrows;
a pinch from outside, two parts of the leaf meeting, is the disconnection excluded above.
For convex leaves §34h adds that every rung is non-decreasing.

---

## §36a. The two halves of the framework are coupled through the geometry

Selection acts on the leaf's geometry: a metric is realizable as a hypersurface of $E^4$ or
it is not (§11). The measure is the Euclidean corrugation field on that leaf (§34j). **The
two are coupled, and the coupling is geometric, not an equation:**

- **One metric.** The corrugation propagates on the leaf's induced metric, matter lives on
  it, and the induced Einstein–Hilbert term is its own (§34k). Matter enters through the
  kernel $\sigma\delta + T$, which defines that metric rather than adding a term to the
  operator.
- **One cutoff, two roles.** The causal ceiling is the selection condition on admitted
  corrugations — the leaf stays spacelike after continuation (§18) — and it is the
  measure's ultraviolet cutoff (§34j).
- **Gravity and its entropy come from the measure.** The induced Newton constant is the
  measure's heat-kernel coefficient (§34k), and the area law is the measure's entanglement
  entropy with the same cutoff (§34l). The corrugation sector in which both act is the
  tensor sector (§34ca).

**There is no equation to formulate between a quantum side and a classical side, and none
is missing.** General relativity and quantum field theory sit on opposite sides of the
Osterwalder–Schrader axis, and gravity is the corrugation measure on the Euclidean side
(Sakharov; Jacobson). The selected geometry is the metric the measure lives on, and that is
the coupling. The semiclassical picture, in which $\langle T\rangle$ sources the metric,
does not belong here (Remark 34k.3).

---

## §37a. Grading checks by severity

*The ledger grades **claims** by status: postulate, forced, derived, hosted, forbidden, open, lead (`STATUS_LEDGER.md`). This section grades
**checks** by how much they could have told us, which is a different axis: it separates what follows at once from what
could have gone the other way, so each result carries its own weight.*

| grade | meaning |
|---|---|
| **C0** | **Immediate.** Definitional, or automatic from a structural feature already in hand: a consequence of the postulate rather than a test of it |
| **C1** | **An expected landing.** A known value reached by KS's own route, or immediate from something already established |
| **C2** | **Genuine severity.** The outcome was uncertain in advance and failure was a live possibility |
| **C3** | **High severity, or a near-miss.** Failure was likely a priori, or the check *did* fail on a first attempt and was caught |

**The corpus's own checks, graded.**

| check | grade | why |
|---|---|---|
| Rotating dust excluded (Gödel, van Stockum) | **C0** | Once the leaf is a proper-time level set, Frobenius makes the exclusion definitional |
| Spherically symmetric leaves embed | **C0** | Surfaces of revolution satisfy Codazzi automatically; Flamm (1916) drew the equatorial slice in $E^3$, and here the whole slice is the leaf in $E^4$ |
| $H^3$ excluded | **C0** | One sign computation, $\det\mathbb M = -1/a^6$ |
| Bianchi I excluded | **C0** | Falls at the first stage on flatness; no machinery involved |
| Berger and small-anisotropy Bianchi IX | **C1** | The bottom TT rung; immediate once Theorem 13.2 is in hand |
| Free scalar reflection positivity on a compact leaf | **C1** | Standard once a discrete spectrum and Bernstein's theorem are available |
| Reflection positivity for every mass on the expanding leaf (Props 4a.2e–g) | **C2** | Inversion through a leaf is indefinite for $m > 0$ (Prop 4a.2b), so the turn had to carry the mass |
| Scalars and gauge fields reflection positive on the Hurwitz lattice (§74.3) | **C2** | It could have failed, as Wilson-type fermions do (`test_657` P4) |
| Maxwell RP via $b_1 = 0$ | **C1** | Immediate once $b_1=0$ |
| Nil³ and Sol³ excluded | **C2** | Genuinely uncertain in advance; Sol³ needed the criterion rather than a screen |
| A spectral gap exists on the leaf | **C2** | Could have failed on a different leaf geometry |
| The Hawking temperature from the leaf's shape (Proposition 30.1, §30) | **C2** | A computation in $E^4$ that could have failed and did not: the embedded leaf's vertex curvature is the surface gravity, and the plane of the advance closing in one full turn gives the period with nothing imposed. **This is the content of the horizon thread** |
| One axis serving foliation, reflection and orientation | **C2** | No a priori reason these are the same structure. The first is a normal *field* and the second an *axis*; every axis serves the reconstruction (§3), so the reflection is taken along the normal at each point |
| The Yamabe spectrum match | **C1** | Definitional: on the unit $S^3$, $6\xi$ is $\xi R$ (`test_169`) |
| Matter on the stack has the four-dimensional conformal spectrum $n^2$ (the stage operator), with its Casimir and thermal terms | **C2** | It could have come out as the Yamabe spectrum or anything else |
| $\ker DF_\gamma$ = conformal + Lie, TT excluded (**at $\gamma$**) | **C2** | Could have come out with TT in the kernel, which would have ended the central claim |
| Oppenheimer–Snyder foliates through $r=2M$ | **C2** | An obstruction at the horizon was a live possibility |
| **Szekeres embeds, no symmetry assumed: swept by round 2-spheres (§90, MA Corollary 7.5), locally a radial graph (`test_74`)** | **C3** | **The highest-severity check in the corpus.** Failure was a live possibility, and it is the check that discriminates against the leading alternative reading |
| Scalar Codazzi obstruction resolved | **C3** | A genuine near-miss: it *did* fail on the first ansatz and resolved only when the correct radial-graph induced metric was used |
| The `expand_trig` positive control | **C3** | The pipeline *did* fail — it "excluded" the round sphere — and was caught. The corpus's best piece of methodology |

**Four notes on how the list above should be read.**

*One postulate, three results.* With $E^4$ as space ((P)), the arena, the reflection axis (the leaf's normal,
Theorem 3.1) and horizon thermality (the full turn, §30) come together, and the table counts them once; Proposition
30.1 is the computation that ties the horizon to the leaf's shape.

*The dimensional argument.* Janet–Cartan embeds a generic analytic three-metric locally in $n(n+1)/2 = 6$
dimensions, so codimension one is a **severe** restriction, not a mild one: the filter is tight because the dimension
is small (§60).

*Theorem C is a finite-amplitude statement on the whole convex cone, not a near-round one*, so Theorem 13.2 is not a
repackaging of "hypersurfaces near a round sphere are radial graphs".

*"Nowhere to tilt" is the symmetry.* For a centred round leaf every ambient rotation is
already an on-leaf rotation, so the tilt is one of the leaf's own rotations.

**And one observation about the failure record.** Every entry in RETRACTIONS is a *derivation within* the framework
that was corrected (an overclaimed void result, a drift-run overreach, a prefactor with the wrong sign, a conflated
coupling); the framework itself stands. Its empirical standing comes from the kill conditions of §37 and the
predictions that now face live data: $w = -1$ against DESI and DES (Corollary 5.3; an evolving $w$ would be a hosted
field on top of the cosmological term), $\beta = 0$ against ACT's birefringence, and no spontaneous collapse radiation (§43.3).


**Two axes.** A claim's proof grade is its ledger status; a check's severity grade is given in the tables above. The
two axes are independent: a THEOREM can rest on a
C0 check and a MEASURED result on a C3 one.

---

# Part 13 — What would falsify it

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 11 | $r = 16\varepsilon$, $n_t = -2\varepsilon$: the stretch quantum's vacuum fluctuation, with the hosted inflaton's $\varepsilon$ | derived | Remark 37.2 (Remark 34k.4; `test_707` P8) |

## §37. What would falsify the framework

Each of the following is excluded by a theorem of this derivation. The first six are possibilities that general relativity admits
freely; the rest are possibilities that other proposals for quantum gravity, for the strong CP problem and for collapse
admit.

| observation | excluded by |
|---|---|
| confirmed open universe ($\Omega_k > 0$, Planck's sign) | Theorem 14.1 (Corollary 14.2) |
| order-one homogeneous shear | Theorem 15.1, Corollary 18.4 |
| detected non-trivial topology | Theorems 16.1, 16.3 (Corollary 16.4) |
| rotating dust cosmology | Corollary 7.3; Theorem 26.3, Proposition 27.1 |
| confirmed net electric charge of the universe | Theorem 14.1 with the Gauss constraint on a closed leaf (Remark 40.2a) |
| a non-Bunch–Davies primordial state: an $\alpha$-vacuum, or the folded bispectrum of Planck's non-Bunch–Davies templates (consistent with zero in Planck 2018, the largest about $2\sigma$ before the look-elsewhere correction) | Proposition 4a.2 (`test_670`; ledger row 183) |
| any CPT violation | §107 (`test_3022`; ledger row 158) |
| gravitational-wave echoes after ringdown | §105.5 (`test_3029`; ledger row 157) |
| no gravitational entanglement between two masses in a BMV experiment | §108 (`test_3023`; ledger row 160) |
| $\bar\theta \ne 0$: a neutron electric dipole moment from strong CP | Proposition 40.5 (ledger row 7) |
| spontaneous collapse radiation in the underground experiments | §43.3 (`test_655`; ledger row 26) |
| a species-dependent speed of light, or any Lorentz violation before $O((E/\Lambda)^4)$ | §109.4 (`test_656`; ledger row 163) |


**On $w$.** $w = -1$ is a consequence of the tension term's form, and renormalization of the
induced sector cannot move it (Proposition 34d.1): a term's equation of state is fixed by its rung on the
ladder of §34a, rungs cannot mix under rescaling, and the counterterms available carry
$w = -1$, $-1/3$ and $+1/3$ respectively. The condition is therefore protected against reshuffling among those counterterms. A scalar field is not on the ladder, and the inflaton is one: the tension sector and the reflection leaf's well are $w = -1$ exactly (Remark 5.4), and DESI and DES test whether any scalar still rolls today. See §34d.
Note also that this concerns the equation of state. The tension does not gravitate (Proposition 34k.7); the
observed term's value is set by the reflection leaf's throat $\ell$ (§70.1, ledger row 24), and the size of the hosted
fields' vacuum energies is shared with standard physics.

**Remark 37.1 (the thermodynamics).**

*The thermodynamics of §§34f–34i is the derived geometry read thermally: the first law is
§34b's chain rule, the second law is monotone Hadwiger, and the equation of state at $k=2$
is §34c's ladder entry. **It is the same geometry as the rows above, and is counted with
them.***

**Two things sharpen what is already here.**

**First, the row on homogeneous shear is stronger.** *§34g shows the
thermodynamic identification holds **if and only if** the leaf is round — the
Alexandrov–Fenchel equality case. A confirmed departure from roundness at the
homogeneous level would break Theorem 15.1 **and** the thermodynamic consistency
of the ladder. **Two independent failures from one observation.***

**Second, §34m removes the dials.** *The
gravitational sector has **zero free parameters**: $a_0$, $a_1$ and $a_2$ are
coefficients of one heat-kernel expansion, the cutoff is the causal ceiling, and
the tension is forced by Theorem 34j.3.*

> **A framework with three adjustable couplings can absorb a discrepancy. This one
> cannot. Every row above is a hard condition: there is nothing to turn.**

*The field content is closed: only the corrugation induces $G$, and every other field leaves it unchanged at first
order (Corollary 34k.2, §68).*

**Remark 37.2 (the tensor-to-scalar ratio).** *The primordial tensors are the stretch quantum's vacuum fluctuation
(Remark 34k.4). It is not conformally coupled: its weight is the induced Einstein–Hilbert term, which makes it the
minimally coupled TT mode, so expansion amplifies it and it freezes out at horizon exit like any massless helicity-2
field. With the residue $32\pi G$, $P_t = 2\cdot32\pi G\,(H/2\pi)^2 = 16GH^2/\pi = 2H^2/\pi^2\bar M^2$, and with the hosted
inflaton's scalar spectrum $r = 16\varepsilon$ and $n_t = -2\varepsilon$, single-field inflation's consistency relations
(`test_707` P8). The size of $r$ is the hosted inflaton's (row 46): Starobinsky's potential gives $12/N^2 \approx 0.003$,
and a B-mode detection measures $\varepsilon$. The single corrugon is conformally coupled on the stack: flat $E^4$
written in $u = \ln a$ is $a^2$ times the cylinder $du^2 + d\Omega^2$, so its quanta are not amplified, and its free pairs'
TT composite, a reflection-positive continuum from frequency $L + 4$ at level $L$ (`test_262`), adds nothing at CMB
scales. A scalar's transverse-traceless stress, $(\partial_i\delta\phi\,\partial_j\delta\phi)^{TT}$, adds tensors at second
order on top.*

None of these is exotic; each is an actively searched possibility. That the excluded set coincides with what is not observed is the framework's empirical content, and §§18–19 supply the reason rather than the coincidence: observed structure is radiative or bounded, and both pass by their nature. The rest follow from the measure: CPT from the rotation group of $E^4$ (§107), no echoes from the smooth horizon (§105.5), BMV entanglement and no collapse radiation from the node reading (§108, §43.3), no low-order Lorentz violation from the Hurwitz lattice (§109.4), and $\bar\theta = 0$ from the positive measure (Proposition 40.5).

*See also §53, §64.*

---

# Part 14 — The realizability operator

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 16 | the symbol module is the immersions' module at every nondegenerate $K$ | derived | MA Thm C(3) |
| 22 | conformal factors with $(df\otimes df)^{TT} = 0$ beyond the zonal ones (see row 36) | derived: every restriction of a function with Hessian of rank $\le 1$ near $S^3$ ($g(a\cdot x) + b\cdot x$, e.g. $x_0^2 + x_1$; $v\psi(a\cdot x/v)$, e.g. $x_0^2/(1 + bx_1)$); they are not all the local solutions (row 151); whether they are all the solutions on $S^3$ is open, with no global solution triaxial everywhere and none among the cubics, the first-order bifurcations from rank one or the $O(2)\times O(2)$ metrics (row 192), so what remains is a proper triaxial region; the condition is the Codazzi system of row 147 | Saint-Venant; MB's quartic coefficient (Corollary 5.11) |
| 34 | the Rivertz dualisation: $W^{cd} = \tfrac12\epsilon^{cab}\mathcal R_{ab}{}^d$ is symmetric (the trace identities), the cyclic identity is $\mathrm{tr}(W\mathbb P) = 0$; Rivertz's six equalities span $W$, up to an invertible constant linear change | derived | $\epsilon$-dualisation; the finite span check on the generic 3-jet; Agaoka–Hashinaga Props 4.9, 4.11 (not Schur's lemma alone) |
| 36 | $(df\otimes df)^{TT} = 0$ in the $O(2)$-invariant sector (MB open problem 7): $(df\otimes df)^{TT} = 0$ iff $\det D^2F = 0$ (developable graphs: cylinders, cones, tangent developables); the Möbius images of zonal functions are not solutions; outside the sector open on $S^3$ (locally they are not all, row 151), the Codazzi system of row 147 | derived in the sector; open outside | averaging + 2-d Saint-Venant; locality of $DF_\gamma$; MA Thm E(1) |
| 38 | the round leaf's chiral pair is $(A^+, A^-) = (g^{-1}dg, 0)$, $\deg\nu = 1 - 0$ | derived | left-invariant frame; Gauss and Codazzi |
| 69 | a manifold chart for the realizable set modulo diffeomorphisms near $\gamma$ (the Ebin–Marsden half) | derived (row 185; M8 Theorem 2.2) | the implicit function theorem on the TT complement, $DF_\gamma\vert_{TT}$ invertible (MA Thm E); Ebin's divergence-free slice |
| 70 | gravitational-wave energy is the weak-limit defect of $K\wedge K$: Burnett's limit sits at the $C^{1,1/2}$ threshold, the leading curvature is a null Lagrangian, the defect of $\mathbb M = \mathrm{adj}\,K$ is $\tfrac14\langle\partial^ih\,\partial_jh - \tfrac12\delta|\partial h|^2\rangle$, and after the turn the leaf and the advance give half of Isaacson's energy each, the trace-reversed defect his stress | derived | Prop 38.5's split; §64.3 #2's threshold; the null Lagrangian $2\sigma_2(D^2f)$; Isaacson, Burnett, Green–Wald; the fluid parallel (Reynolds stress, Onsager's ⅓) |
| 116 | Gauss and Codazzi are the flatness of two chiral connections; the realizability operator is the chiral curvature; reversing the normal swaps them | derived | — |
| 117 | the degenerate locus: rank duality, the Codazzi block system, realizability there | derived | — |
| 118 | $\int\lvert K\rvert^3 \ge 6\sqrt3\,\pi^2$ on every closed hypersurface, and $(\int R)^3/\mathrm{Vol} \ge 864\pi^4$ on convex leaves and on every star-shaped leaf with $R \ge 0$ (every time-symmetric star-shaped leaf with $\rho \ge 0$), equality only round where $R > 0$; without $R \ge 0$ it fails, even for star-shaped mean-convex hypersurfaces (row 197) | derived | AM–GM with Chern–Lashof; Alexandrov–Fenchel; for $R \ge 0$, $\sigma_2 > 0$ forces $\sigma_1 > 0$ (2-convexity), with Huang–Wu and mean curvature flow at $R \ge 0$, then Guan–Li's quermassintegral inequalities on star-shaped 2-convex hypersurfaces |
| 119 | every isolated lump carries a rank-two seam near its edge | derived | — |
| 138 | the realizability operator's symbol: injective modulo the immersions on $\{\det\mathbb M > 0\}$; five conditions; Cartan's test $78 = 55 + 19 + 4$; TT a complement iff $\xi^{\mathsf T}T_1\xi \ne 0$ | derived | — |
| 140 | realizability as one parallel spinor (one chirality suffices on $\det\mathbb M > 0$) | derived | Lawn–Roth |
| 141 | the polynomial forms at the degenerate locus | derived | Jacobi's formula |
| 147 | $(df\otimes df)^{TT} = 0$ as a Codazzi condition (MB open problem 7): $DF_\gamma(df\otimes df) = \mathrm{Cod}_\gamma(S_f)$, $S_f = -\mathrm{adj}_\gamma L_f + \tfrac12\sigma_2(L_f)\gamma$, $L_f = \nabla^2f + f\gamma$; so $(df\otimes df)^{TT} = 0$ iff $S_f$ is Codazzi, iff $S_f = \nabla^2\varphi + \varphi\gamma$ for some $\varphi$ (Ferus); $S_f = 0$ only where $\mathrm{rank}\,L_f \le 1$, which the known solutions are not | derived | $DF_\gamma = DC_\gamma$ (row 33); $\tilde K$ on the conformal ray to $t^2$; the radial lift is realizable (MA Prop 6.3); Ferus (1981) |
| 148 | $J$'s integrand is $\sqrt{\det(-G_{ab})}\,d^3x$ and Myers's density $\mathcal Q(G, \tilde K) = 4\sqrt{\det\mathbb M}$ on all of $\mathcal U$; $J$ is stationary at every metric of $\mathcal U$ with $F = 0$ on every closed orientable 3-manifold (on $S^3$ the realizable metrics; elsewhere, for instance, the round spherical space forms); $\nabla_b(\nabla J)^{bi} = 0$ at every metric | derived | Cayley–Hamilton; the exterior identity with $\mathcal R_{ab} = b_a\wedge b_b$ and Codazzi; Noether's second theorem |
| 149 | left-invariant metrics on $S^3$: none on the indefinite branch; on $\mathcal U$, $J \le 2\pi^2$ with equality only at the round metric, the only critical point (MB §9 problems 1 and 2 on this family); the Alexandrov–Fenchel deficit is $\tfrac32ABC\lVert\mathbb M^{\rm tf}\rVert^2$ | derived | Milnor's frame; AM–GM; Jacobian $32XYZ$; Palais's symmetric criticality; Newton's identity |
| 150 | no non-round left-invariant metric in $\mathcal U$ is conformally immersible in $E^4$: its normalized Chern–Simons invariant lies strictly between $-2$ and $-1$ | derived | Chern–Simons (1974); Schur's inequality $XYZ \le ABC$; Berger values against the APS and Hitchin $\eta$-invariants |
| 151 | $(df\otimes df)^{TT} = 0$ locally (MB open problem 7): $L_f$ has a double eigenvalue $\psi$ iff $S_f = \psi L_f - \tfrac12\psi^2\gamma$, and then $\mathrm{Cod}_\gamma S_f = d\psi\wedge(L_f - \psi\gamma)$; quadratic $f$ and the four-axis cubic give Family 1 only; where $L_f$ has three distinct eigenvalues the system is involutive, with local solutions depending on six functions of one variable, so the rank-one families are not all the local solutions | derived | eigenvalue algebra; the top Clebsch–Gordan shell; the symbol $\xi\wedge(P_\xi L_fP_\xi)^{\rm tf}$, six characteristic covectors, Cartan's test with $s_1 = 6$ |
| 172 | on $\{\det\mathbb M > 0\}$, $R \ge 0$ makes the first Newton tensor definite: every time-symmetric leaf with $\rho \ge 0$ is TT-elliptic there, funnels included | derived | Gauss ($R = 2\sigma_2$); §88.2's criterion |
| 173 | the rotation curve reads the static leaf: $Q = 2v^2/c^2r^2$, $P = (v^2)'/c^2r$; rising convex, falling a funnel, every seam a peak | derived | Proposition 39.6; $v^2 = Gm/r$ |
| 185 | the realizable set near the round metric and near every strictly convex realizable metric on $S^3$ is a smooth Banach submanifold of $\mathrm{Met}^{k,\alpha}$ with tangent space $\ker DF$; at $\gamma$, Ebin's divergence-free slice meets it transversely, a chart for $\mathcal Z/\mathrm{Diff}(S^3)$ near $[\gamma]$ modulo $O(4)$ (MA open problem 1; MB open problem 5) | derived | the implicit function theorem on the TT complement, $DF_\gamma\vert_{TT}$ invertible (MA Thm E); at a convex realizable $g_0$, the coercive estimate on the slice $\mathcal S(g_0)$ (row 188) |
| 186 | $J \le 2\pi^2$ near the round metric and near every strictly convex realizable metric, with $J(g) \le 2\pi^2 - c\lVert w - \Psi(v)\rVert_{H^2}^2$ and equality exactly at the realizable metrics (MB open problem 2, locally); on $\mathcal U_+$, $J'(\varphi\tilde K) = -\tfrac14\int\varphi\lvert\tilde K^{1/2}Y\tilde K^{-1/2}\rvert^2$, so $\nabla J = 0$ there iff $F = 0$ | derived | the chart of row 185; $J''$ strictly $H^2$-coercive on the slice (MB Thm 5.5 at $\gamma$; on the convex cone by homotopy, M8 Thm 4.2); the normal-variation identity |
| 187 | $J \le 2\pi^2$ on all of $\mathcal U(S^3)$, with equality only at the realizable metrics (MB open problem 2) | open; derived on the left-invariant metrics (row 149), the $O(2)\times O(2)$-invariant metrics (row 193) and near every convex realizable metric (row 186) | the variational characterisation of the convex leaves |
| 188 | coercive estimates for $DF$ off umbilics (MA open problem 4): on the slice $\mathcal S(g_0)$ at every strictly convex realizable metric, in $C^{k,\alpha}$ and $H^s$; and at every metric of $\mathcal U_+ \cup \mathcal U_-$ for the augmented operator in the $K$-adapted gauge, whose symbol norm is an exact four-term sum of squares, positive past the TT-characteristic wall and on the $\mathbb M$-null cone | derived | Agmon–Douglis–Nirenberg; the exact symbol norm |
| 189 | the generic birth of folds (MB open problem 4): for an open dense set of one-parameter families leaving the convex cone, the first exit is a simple zero $\kappa_1 = 0 < \kappa_2 \le \kappa_3$ at an isolated point (a double zero is ten Codazzi-constrained jet equations in four variables, codimension 6), so MB's $\delta^{5/2}$ law is generic; at an $A_{2m-1}$ onset, $J - 2\pi^2 \propto \delta^{2 + 1/(2m)}$ with an exact coefficient | derived | Thom transversality; the $A_{2m-1}$ normal forms of Arnold, Gusein-Zade and Varchenko; MB Prop 6.6 |
| 190 | off the realizable set: the chiral spinor Weitzenböck identity on every $g \in \mathcal U$, in which $R$ cancels by Gauss and the Clifford term is the contracted Codazzi obstruction; a fold seam's 1-jet recovered intrinsically, with the tight embedded $S^2\times S^1$ tube ($J = 4\pi^2$); the complete two-ended Flamm paraboloid has $J = 2\pi^2$ at every mass | derived | Lichnerowicz with the chiral connection; the seam's frame-independent 1-jet |
| 191 | the round odd spheres $S^{2m+1}$: $\delta\mathbb M^{(n)} = \tfrac{1}{n-2}\,\delta(-G)$, so $DF^{(n)}_\gamma = DC_\gamma$ on all of $\mathrm{Sym}^2$, factorising as MA Theorem E (MA open problem 5 at the round sphere), and $\zeta_{TT}^{(n)}(0) = \dim SO(n+1,1)$; at $n = 3$, $2{\star}DF_\gamma = \mathrm{curl}\circ(-\Delta + 2)$ is Branson's intertwiner in the conformal BGG sequence, the TT determinants are elementary closed forms, the Kontsevich–Vishik anomaly vanishes, and the spin-2 and spin-0 traces balance level by level | derived | the Lovelock adjugate's first variation; Rubin–Ordóñez's TT multiplicities with Hurwitz zeta; Gilkey's odd-dimensional heat coefficients |
| 192 | $(df\otimes df)^{TT} = 0$ globally on $S^3$ (MB open problem 7): the closed Lamé forms $H_i\theta^i$ of a Codazzi pair, so no global solution has three distinct eigenvalues everywhere; no non-zonal cubic solves it; no nondegenerate ruled rank-one solution bifurcates at first order (the kernel is the restriction of the ambient first-order rank-one tangent space); every $O(2)\times O(2)$ solution is constant; the global conformal-potential lock $w = \tfrac12f^2 - \varphi$; on $H^3$ a global two-parameter family | derived | Ferus potentials; the triply orthogonal system; the flat Lorentzian metric $P(L)$ |
| 193 | $J$ on closed hypersurfaces and metrics: $J \ge 2\pi^2(1 + g)$ with $g$ the Heegaard genus, and $J < 4\pi^2$ only for $S^3$; tubes saturate the floors; on $O(2)\times O(2)$-invariant metrics of $\mathcal U(S^3)$, $2\pi^2 - J = 2\pi^2\int(\sqrt{A'A''} - \sqrt{-B'B''})^2$, zero exactly on the convex realizable ones; no conformally round or $SO(3)$-symmetric metric of $\mathcal U(S^3)$ is on the indefinite branch; the chiral Chern–Simons sum and the Berger helicity $H(g_r) = 32\pi^2r^2(r^2 - 1)^2/(4 - 3r^2) \ge 0$ | derived | Chern–Lashof with Morse theory and Heegaard splittings; the warped-product square; Obata-type signature argument |
| 194 | the Steiner chain's invariants: the depressed Steiner cubic's complete invariant pair $(I_2, \mathcal C_3)$; Noether's sixteen translation laws and three Minkowski–Hsiung scaling laws; flat $E^4$ the only base whose Steiner chain is scale-invariant; the scale-invariant isoperimetric bound from Costa–Stam concavity | derived | Steiner's formula; Noether's first theorem; Minkowski–Hsiung |
| 195 | the conformal Fisher ladder $d^2/(d+1)$ characterises $d = 3$ three ways; the spectral cutoff's bathtub minimum is $\tfrac94$ at $d = 3$, rational only there, for every $d$ (S7 Proposition 6.1); the cylinder Weyl count matches Euler–Legendre scaling only at $d = 3$; the $d$-leg resistor ratio's extremum is $d^2/(d+1)$ at equal arms, crossing the complete-graph tensor ladder $d^2/4$ only at $d = 3$ | derived | the spherical Cauchy family's Fisher metric; the bathtub principle; Hurwitz zeta; Zhou's quadratic mass (row 184) |
| 196 | Kubota's formulas in $E^4$: the exact projection constants for $q = 3, 2, 1$; a signed Kubota theorem on non-convex hypersurfaces, its fold excesses and convexity rigidity; the Kubota Newton-flux integrands separate the branches of $\mathcal U$ by sign | derived | the Reilly–Newton Stokes identity on lit regions; the Gauss map's degree |
| 197 | the quermassintegral floors off convexity in $E^4$: $SO(3)$-symmetric hypersurfaces satisfy both; without $R \ge 0$ both $W_2^3/W_0 \ge 108\pi^4$ and $W_2^4/V \ge 2592\pi^6$ fail (the Clifford plateau with $W_2 < 0$; a star-shaped mean-convex hyperboloid for the first; a non-star-shaped mean-convex one for both); with $R \ge 0$ both hold on star-shaped hypersurfaces, and $W_2^2 \ge 6\pi^2W_1$ on every $S^3$ (row 118) | derived | exact Sturm certificates on rational hyperboloids; 2-convexity from $R \ge 0$ |
| 198 | three-manifolds in the four-dimensional space forms $M^4(\kappa)$: the shifted Einstein adjugate; $J_\kappa$ not stationary for $\kappa \ne 0$; every left-invariant metric on $SU(2)$ and every unimodular Lie group classified; the eight Thurston geometries' atlas (row 105 at $\kappa = 0$); Sol as an explicit complete hypersurface of $H^4(-1)$, unique and extrinsically non-homogeneous; no compact quotient of Sol immerses in any $M^4(\kappa)$; Cartan's isoparametric family has Chern–Simons invariant $-20$ | derived | Gauss–Codazzi in $M^4(\kappa)$; Milnor frames; Bryant–Florit–Ziller's curvature-homogeneous classification, reproved and identified |

## §38. Realizability is chiral flatness

**Setting.** [E4] On a leaf with adapted frame $(e_1,e_2,e_3,n)$, the flat connection of $E^4$
restricts to an $\mathfrak{so}(4)$-valued 1-form $\Omega$. Its leaf block is the leaf's own
Levi-Civita connection $\omega_{ij}$, and its normal block is the shape operator,
$\Omega_{ni} = K_{ij}\theta^j$. In $E^4$, $\mathfrak{so}(4) = \mathfrak{su}(2)_+\oplus\mathfrak{su}(2)_-$
splits into two commuting **real** halves, the self-dual and anti-self-dual parts. Write
$A^\pm$ for the two parts of $\Omega$; schematically $A^\pm = \Gamma \pm K$, with
$\Gamma^i = \tfrac12\epsilon^{ijk}\omega_{jk}$.

**Theorem 38.1 (Gauss and Codazzi are chiral flatness).** *$A^+$ and $A^-$ are independent
connections, $[A^+, A^-] = 0$, and their curvatures are the self-dual and anti-self-dual parts
of $F = d\Omega + \Omega\wedge\Omega$:*
$$F(A^\pm) \;=\; \mathcal G \;\pm\; \mathcal C,$$
*where the even part $\mathcal G$ is the Gauss residual (Riemann minus $K\wedge K$) and the
odd part $\mathcal C = d_\Gamma K$ is the Codazzi residual. So $(g, K)$ satisfies Gauss and
Codazzi exactly when both chiral connections are flat.* `test_295` P0–P3: on a non-umbilic
radial graph both curvatures vanish to $10^{-15}$; $\lambda K$ with $\lambda = 1.3$ fails Gauss
alone and a non-Codazzi $K$ fails Codazzi, and either way both chiral curvatures are non-zero.

**Corollary 38.2 (the realizability operator is the chiral curvature).** [E4] *On
$\det\mathbb M > 0$, $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ solves Gauss identically
(Remark 11.4a). With $K = \tilde K$ the even part vanishes and $F(A^\pm) = \pm\,\mathrm{Cod}(\tilde K)$:
the two chiral curvatures are equal and opposite, and the realizability operator is half their
difference,*
$$F(g) \;=\; \mathrm{Cod}(\tilde K) \;=\; \tfrac12\big(F(A^+) - F(A^-)\big).$$
*A leaf is realizable exactly when both are zero.* `test_295` P5: on a metric that is not
realizable, the Gauss part vanishes to $10^{-40}$ and the odd part equals $\mathrm{Cod}(\tilde K)$
computed independently from covariant derivatives.

**Proposition 38.3 (one normal, one swap).** [E4/OS] *Reversing the normal, $n \to -n$, sends
$K \to -K$ and $\Omega \to R\,\Omega R$ with $R = \mathrm{diag}(1,1,1,-1)$. This exchanges $A^+$
and $A^-$, and the reflected leaf is realizable too* (`test_295` P4). It is Remark 4b.3a in
connection form: the branch $\mathbb Z_2$ ($K \to -K$, §11) and chirality conjugation
($\gamma_4P_L\gamma_4 = P_R$, Proposition 4b.1) are one swap of the two chiral halves. **One
orientation fixes five signs at once:**
- the OS semigroup, reflection positive only forward (§4);
- the forward fermion projector (Theorem 4b.3);
- the Gauss branch $\mathrm{sgn}\det K$, with $\mathrm{adj}\,K$ unchanged because $n$ is odd;
- the odd rungs $W_1$ and $W_3$, with the even ones kept (§34b.1);
- the Steiner arrow, $dW_k/da = (k+1)W_{k+1} \ge 0$ (§34h).

So unitarity, handedness, the branch, the sign of entropy and the arrow of time are fixed by one
orientation choice in $E^4$.

*The witness on the round leaf.* [E4] On the unit $S^3 = SU(2)$ with left-invariant coframe,
$d\theta^i = -\epsilon_{ijk}\theta^j\wedge\theta^k$ and $T_i = -\tfrac i2\sigma_i$, the Levi-Civita connection is $\Gamma = \theta^iT_i$ and the
outward shape 1-form ($K = \gamma$) is $b = \theta^iT_i$. So
$$A^+ = 2\theta^iT_i = g^{-1}dg, \qquad A^- = 0:$$
both flat (Gauss and Codazzi), with $CS(A^+) = 1$ and $CS(A^-) = 0$, so $\deg\nu = CS(A^+) - CS(A^-) = 1$ (§67.4). The
outward choice doubles the connection into the full Maurer–Cartan form in one half and cancels it in the other;
reversing the normal swaps $(1, 0)$ for $(0, -1)$ (`test_631` P2).

**Remark 38.4 (the spinor form).** A realizable leaf carries spinors parallel for
$\nabla_X \pm \tfrac12K(X)\cdot$, the restrictions of $E^4$'s constant spinors of each chirality.
These are the generalized Killing spinors of Bär, Gauduchon and Moroianu (arXiv math/0303095),
whose theorem gives the local converse: a generalized Killing spinor for a Codazzi tensor makes
the metric a hypersurface of a Ricci-flat manifold carrying a parallel spinor. *(§93.1: in dimension three that ambient is flat near the leaf, since one chirality and Codazzi force Gauss. The two-chirality characterization is Lawn and Roth (2010; arXiv:0803.2621), of which Theorem 38.1 is the connection form. On $\{\det\mathbb M > 0\}$ one chirality suffices for $\tilde K$, with no Codazzi hypothesis; `test_334`.)*

**Proposition 38.5 (what corrugations do to the split).** [E4] *At every finite wavenumber a
corrugated leaf is a genuine embedding, so both chiral connections are flat; Proposition 17.4's
rough $O(aN)$ pieces cancel in Gauss. Averaged over the corrugation, the two equations part.
Codazzi is linear in $K$ and passes to the weak limit. Gauss is quadratic: the intrinsic
curvature is the weak limit of the quadratic term, not a product of averaged shape operators.
The difference is the curvature the smooth background cannot carry, Corollary 17.5's tensor
dressing, and it enters $F(A^+)$ and $F(A^-)$ with the same sign. It is even, not chiral: the
tensor sector of §34ca, not a gauge field.* This fits Remark 17.5a's exponents. Above
$\alpha = 2/3$ the rigidity argument of Conti, De Lellis and Székelyhidi works by showing that the
Gauss map's Jacobian passes to the limit, so the quadratic term averages to the product and no
dressing fits.

**Remark 38.6 (the real split is Euclidean).** In $E^4$, $\mathrm{Spin}(4) = SU(2)\times SU(2)$ has
two real halves (`test_295` P0). In Minkowski the halves of $SL(2,\mathbb C)$ are complex
conjugates, which is why chiral (Ashtekar-type) connections in Lorentzian gravity are complex.
Here both are real, and the reconstruction carries the result across (§40.6).

**Proposition 38.7 (gravitational-wave energy is the weak-limit defect of $K\wedge K$).** [E4 → OS] *Let a leaf carry
a gravitational wave in Burnett's limit: amplitude and wavelength both of order $\varepsilon$, so $h \sim \varepsilon$
and $\partial h \sim 1$.*
1. *The limit sits at §64.3 #2's threshold. A corrugation of height $\varepsilon^{1+\alpha}f(x/\varepsilon)$ has slope
   $\varepsilon^\alpha$, stretch $\varepsilon^{2\alpha}$ and shape operator $\varepsilon^{\alpha - 1}$. The leading term
   of its curvature, $2\sigma_2(D^2f) = \partial_i(f_i\,\Delta f - f_jf_{ij})$, is a null Lagrangian and averages to
   zero. The next term is $\varepsilon^{4\alpha - 2}\langle c\rangle$, with*
   $$c = -|\nabla f|^2\sigma_2(D^2f) - 2\sigma_1(D^2f)\,\nabla f\cdot D^2f\,\nabla f + 2\,\nabla f\cdot(D^2f)^2\,\nabla f.$$
   *So the averaged curvature vanishes above $\alpha = \tfrac12$, is finite at it, and grows without bound below it. At
   $\alpha = \tfrac12$ the stretch is $\varepsilon$, which is Burnett's scaling. A corrugation in one variable (a
   cylinder) or in two (a surface times a line, whose total curvature Gauss–Bonnet kills) carries no defect.*
2. *The wave is outside the Gauss gate. For $h_+$, $h_\times$ along $z$, at leading order
   $\det\mathbb M = -\tfrac1{16}|h''|^2|h'|^2 < 0$, so the wave rides as corrugation (Theorem 17.3, Corollary 17.5). The
   weak limit of $\mathbb M = \mathrm{adj}\,K$ exceeds the smooth background's by*
   $$\mathcal D^i{}_j = \tfrac14\big\langle\partial^ih_{ab}\,\partial_jh_{ab} - \tfrac12\delta^i{}_j\,|\partial h|^2\big\rangle,$$
   *which is $\tfrac18\langle|\partial_zh|^2\rangle\,\mathrm{diag}(-1, -1, +1)$ for one wave: Proposition 38.5's defect,
   even in the chiral split.*
3. *After the turn, the averaged Hamiltonian constraint splits evenly. The leaf's part is
   $\langle R\rangle = 2\,\mathrm{tr}\,\mathcal D = -\tfrac14\langle|\partial h|^2\rangle$ and the advance's is
   $\langle2\sigma_2(K^{(4)})\rangle = -\tfrac14\langle|\dot h|^2\rangle$, equal on shell. The smooth background takes
   their negative as its source, $16\pi G\,t_{00} = -\langle R\rangle - \langle2\sigma_2(K^{(4)})\rangle$, so
   $t_{00} = \langle\dot h_{ab}\dot h_{ab}\rangle/32\pi G$, half from each (§84.1). The trace-reversed defect is
   Isaacson's stress, for a wave in any direction and for crossed waves:*
   $$8\pi G\,t^i{}_j = \mathcal D^i{}_j - \delta^i{}_j\,\mathrm{tr}\,\mathcal D = \tfrac14\big\langle\partial^ih_{ab}\,\partial_jh_{ab}\big\rangle,$$
   *with $|\partial h|^2 = \partial_kh_{ab}\,\partial_kh_{ab}$ summed over all indices.*

(`test_680` P1–P6, C1–C2; Gemini's `test_3062`.)

So the energy a gravitational wave carries is what Gauss's quadratic loses in the average. The regularity at which
that loss is finite is the threshold §64.3 #2 found for the Gauss map's Jacobian, and it is the scaling at which
Burnett's limit gives the wave a finite energy (Isaacson 1968; Burnett 1989; Green and Wald 2011). For fluids
Onsager's ⅓ plays the same part, with the Reynolds stress as the defect (Isett 2018). Here the exponent is ½ because
the one nonlinearity is a product of two derivatives of the normal. The estimate at ½ itself is ledger row 58.

*See also §64.*

---

## §39. The realizability operator: further results

### §39.1 The degenerate branch on an open region

**Proposition 39.1 (rank duality and the Bianchi split).** [E4] $\mathrm{rank}\,K = 2 \iff
\mathrm{rank}\,\mathbb M = 1$. In a principal frame $K = \mathrm{diag}(k_1,k_2,0)$ and
$\mathbb M = \mu\,v\otimes v$, with $\mu = k_1k_2 = R/2$, $v$ spanning $\ker K$ (the ruling), and
$P = \mathrm{adj}\,\mathbb M = 0$. For **any** Riemannian three-manifold with
$-G_{ab} = \mu v_av_b$, $|v| = 1$ and $\mu \neq 0$, the contracted Bianchi identity splits into
$$\nabla_a(\mu v^a) = 0, \qquad v^a\nabla_av^b = 0 .$$
The Einstein tensor has the form of pressureless dust: its flow lines are geodesic rulings, and
$\mu\,dV$ is conserved along them. This is the classical fact that relative-nullity leaves are
totally geodesic, derived intrinsically, from Bianchi alone. `test_279` P2.

**Theorem 39.2 (the Codazzi block system).** [E4] *Put $B_{ab} = \langle e_b, \nabla_{e_a}v\rangle$
on $v^\perp$. Since $v$ is the Einstein tensor's eigenvector, $B$ is intrinsic. Codazzi with
$Kv = 0$ gives*
$$\det K_\perp = \mu, \qquad BK_\perp = K_\perp B^{\mathsf T}, \qquad \nabla_vK_\perp = -BK_\perp,$$
*together with the two remaining Codazzi equations on $v^\perp$.* `test_291`.
- The second equation is one algebraic condition,
  $B_{21}K_{11} + K_{12}(B_{22}-B_{11}) - B_{12}K_{22} = 0$, which in a principal frame reads
  $k_2B_{12} = k_1B_{21}$. Where the first two are independent they leave one free parameter at each
  point (P3), of the two that $\mathbb M$ alone leaves (`test_282`: the ratio $k_1/k_2$ and the principal angle).
  Where $B$ is scalar, as on the cone over a Clifford torus ($B = I/t$), the second is automatic and both
  remain before the differential equations are imposed (MA, Theorem 8.4; `test_354` P6).
- The twist of $v^\perp$ is $B_{12} - B_{21}$. Equal principal curvatures force no twist, and a
  pure rotation of the rulings forces the block to be traceless, so $\mu < 0$ there (P2).
- The third equation transports the block along the rulings. Its trace, by Jacobi's formula, is
  Proposition 39.1's $\nabla_a(\mu v^a) = 0$ again (P4).
- On the cone over a Clifford torus all three hold exactly, with $B = I/t$ (P5).

**Corollary 39.3 (paper 4's problem 6).** *On $\det\mathbb M = 0$ the operator $F$ is built
from $\tilde K = P/\sqrt{\det\mathbb M}$, which is $0/0$. Everything it reads there collapses to
$(\mu, v)$, which every deformable class shares, so $F$ cannot tell the classes apart.
Realizability passes to the block system of Theorem 39.2, which on an open region of the branch is
the Sbrana–Cartan system. There the leaf is generically fixed by its metric, and it deforms
isometrically exactly when the system has further solutions. The four classes are the ways it
can: surface-like and ruled, with deformations depending on functions; continuous, a
one-parameter family; and discrete, exactly one other* (M. Dajczer, L. Florit and R. Tojeiro,
*On deformable hypersurfaces in space forms*, Ann. Mat. Pura Appl. **174** (1998) 361–390;
M. Dajczer and R. Tojeiro, *Submanifold Theory: Beyond an Introduction*, Springer, 2019). *On a
seam (§39.4), $K$ is fixed by continuity: wherever $\det\mathbb M > 0$,
$\tilde K = \mathrm{sign}(\det K)\,K$, and across a seam $\tilde K$ flips sign while $K$ stays
continuous* (`test_291` P6). So the classes are invisible to $F$, visible to the block's Codazzi
system, and needed only for an open rank-two region.

### §39.2 Two scale-free bounds

**Proposition 39.4 (the cubic bound).** [E4] *Every closed hypersurface of $E^4$ has*
$$\int_\Sigma|K|^3\,dV \;\ge\; 6\sqrt3\,\pi^2,$$
*with equality exactly for the round $S^3$. No convexity is assumed.* *Proof.* AM–GM gives
$|K|^3 \ge 3\sqrt3\,|k_1k_2k_3|$, with equality at umbilic points; Chern–Lashof gives
$\int|k_1k_2k_3|\,dV \ge 2\pi^2$, with equality exactly for convex leaves. $\square$ On
$\det\mathbb M > 0$ this reads $\int|\tilde K|^3\,dV \ge 6\sqrt3\pi^2$, with
$|\tilde K|^2 = (\det\mathbb M)\,\mathrm{tr}\,\mathbb M^{-2}$. Among all closed leaves the round one
is the least curved in a scale-free sense. `test_279` P1; `test_281` on non-convex radial graphs.

**Proposition 39.5 (a floor under total scalar curvature).** [E4] *On every closed convex
realizable leaf*
$$\frac{\big(\int R\,dV\big)^3}{\mathrm{Vol}} \;\ge\; 864\,\pi^4,$$
*with equality exactly for the round $S^3$.* *Proof.* With $W_k = \int\sigma_k\,dV$,
Alexandrov–Fenchel in Schneider's normalisation gives $W_2^2 \ge 3W_1W_3$ and
$W_1^2 \ge 3W_0W_2$, hence $W_2^3/W_0 \ge 27W_3^2 = 108\pi^4$; and $W_2 = \tfrac12\int R$.
$\square$ Over all metrics this scale-free Einstein–Hilbert functional has no floor. Realizability
supplies one, at the round value: a further route to the round ground state. `test_280` P1.
The floor holds on every star-shaped leaf with $R \ge 0$, so on every time-symmetric star-shaped leaf with
$\rho \ge 0$ (M7 Theorem 5.1, `test_3049` P5): $R = 2\sigma_2 \ge 0$ forces 2-convexity (Huang–Wu, with mean curvature
flow at $R \ge 0$), and Guan–Li's quermassintegral inequalities hold on star-shaped 2-convex hypersurfaces, with
equality only round when $R > 0$. Without $R \ge 0$ it fails, even on star-shaped mean-convex hypersurfaces (§111.7,
ledger row 197).

### §39.3 Why $n = 3$: one more reason

To Remark 34.2a's list: at $n = 3$, $\dim\Lambda^2 = n$, so a 2-form is a vector. The magnetic
2-form is $\mathbf B$, and the Frobenius twist $du_\flat$ is the vorticity vector, which is why the
gravitomagnetic field is the vorticity (§42.4) only in three dimensions. The count behind the
whole list is $n^2(n^2-1)/12 - n(n+1)/2 = n(n-3)(n+1)(n+2)/12$, zero only at $n = 3$.

### §39.4 Seams are generic

**Proposition 39.6.** [E4] *On a spherical leaf $\mathbb M = \mathrm{diag}(Q,P,P)$, with
$P = 4\pi G(\rho - \tfrac13\bar\rho)$ read statically (Remark 28.4). $P$ is positive at the
centre of any isolated lump and negative outside it, so every lump carries a rank-two seam near
its edge:*
- *a Gaussian $\rho_0e^{-r^2/w^2}$ at $r_*/w = 1.51122\ldots$, the root of
  $x^3e^{-x^2} + \tfrac x2e^{-x^2} = \tfrac{\sqrt\pi}4\,\mathrm{erf}\,x$;*
- *Plummer at $r = \sqrt2$ in its scale length;*
- *a uniform ball at its surface;*
- *Kottler at GR's static radius, $R_*^3 = Ma^2$, which needs $27M^2 \le a^2$ (Remark 28.4).*

`test_278` P3, `test_283`. The degenerate branch is not exotic: every static mass has it at its
turnaround radius and every lump at its edge, which is what makes Corollary 39.3 physical.

**The rotation curve reads the leaf** (`test_667`). For cold matter the circular speed is $v^2 = Gm(r)/r$, and
Proposition 39.6's eigenvalues are $Q = 2v^2/c^2r^2$ and $P = (v^2)'/c^2r$. So the static leaf is convex where the
rotation curve rises, a funnel, $(+,-,-)$ with $\det\mathbb M = QP^2 > 0$ as on the Flamm exterior, where it falls, and on
the rank-one locus where it turns: every seam above is its lump's rotation-curve peak (Plummer at $\sqrt2$, a Gaussian at
$1.51122$, a uniform ball at its surface).

### §39.5 The indefinite branch, and three checks

- **Radial graphs reach the indefinite branch at $\varepsilon = 1/5$.** For
  $r = 1 + \varepsilon\cos2\chi$, $k_{\rm mer}(\pi/2) = (1-5\varepsilon)/(1-\varepsilon)^2$, and the
  rotational curvature is $k_{\rm rot} = (r - r'\cot\chi)/(r\sqrt{r^2+r'^2})$, which is
  $1/(1-\varepsilon)$ on the equator. Below $\varepsilon = 1/5$ the leaf is convex; at $1/5$ the
  equator is a rank-two seam; for $1/5 < \varepsilon < 1$ an equatorial band is indefinite,
  $(+,-,-)$ with $\det\mathbb M > 0$, while the leaf stays smoothly embedded (Remark 26c.3;
  `test_255`, `test_267`, `test_280` P2, `test_281`).
- **Sol³.** The invariant norm $\|\mathrm{Cod}\,\tilde K\|_g^2 = 16$ is constant; the coordinate
  sum $16\cosh4z$ is not an invariant (§27a). `test_280`.
- **The Einstein–Hilbert rung is blind to corrugation at every amplitude.** For
  $\psi = \sigma + A\sin2k\sigma$ with integer $k \ge 2$, every Jacobi–Anger frequency $2 + 2kn$
  is non-zero, so $\int_0^\pi\cos^2\psi\,d\sigma = \pi/2$ exactly, for every $A$. It fails at
  $k = 1$. `test_280`.
- **Bochner.** On the conformal sector of the unit $S^3$, $\delta^2J$ reduces to
  $\tfrac14\big((\Delta u)^2 - |\nabla^2u|^2 - 2|\nabla u|^2\big)$, which integrates to zero with
  $\mathrm{Ric} = 2\gamma$. `test_280`.

### §39.6 Halo shapes: the scope of Theorem D

Maths paper 1's Theorem D computes one family: round $S^2$ shells, with $A = \sqrt{g_{rr}}$
multiplied by $1 + \varepsilon Y_\ell$. It bars that family above $\ell = 1$, not every
$\ell \geq 2$ shape. Those are realizable through the lift and normal graphs, which lie in
$\ker DF_\gamma$ (Theorem 13.2); four-image lenses need them. With round shells, the one
distortion that needs no source is $\ell = 1$, read in galaxies as lopsidedness. Drift and tilt
realize it independently and its amplitude is free (§24, §90; MA Corollary 7.5), so every amplitude and every growth
with radius is realizable; Theorem E (MA Theorem 7.7) fixes the drift once the $\ell = 1$ radial coefficient is given
and the shells do not tilt. Ellipticity and bars follow the visible matter and the environment.

*See also §66.*

---

## §88. The realizability operator's symbol at every nondegenerate point: where $F$ is elliptic, five conditions, and Cartan's test — Holds (`test_325`, `test_326`, `test_354`)
*Built independently of tests 228–232 and 246, in exact arithmetic wherever it can be. `test_325`, 6
checks, all pass.*

### §88.1 The symbol and its kernel [M]
- At a point, in an orthonormal frame, $F(g) = \mathrm{Cod}(\tilde K)$ with $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$
  and $\mathbb M = -G = \mathrm{adj}\,K$. The third-order symbol at $\xi \ne 0$ is
  $$\sigma(\xi) = \sigma(\mathrm{Cod})(\xi)\circ(D\,\mathrm{adj}_K)^{-1}\circ\sigma_2(D\mathbb M)(\xi),$$
  from symmetric $h$ (6 dimensions) to tensors $C_{abc} = -C_{bac}$ (9). The middle factor is invertible
  because $\mathrm{adj}(\mathrm{adj}\,K) = (\det K)K$, so $\mathrm{adj}$ is a local diffeomorphism where $\det K \ne 0$.
- **Theorem.** For every $K$ with $\det K \ne 0$ and every $\xi \ne 0$, $\sigma(\xi)$ has rank exactly 2 and
  $$\ker\sigma(\xi) = \{\xi\odot v\} \oplus \mathrm{span}\{Q_\xi\}, \qquad Q_\xi = PKP,$$
  $P$ the projection off $\xi$. *Proof.* Take $\lvert\xi\rvert = 1$. The linearised Einstein symbol kills the
  gauge directions and on the transverse block is $\sigma(\mathbb M)(\xi)h = -\tfrac12\,\mathrm{adj}_2(PhP)$, the
  two-dimensional adjugate on $\xi^\perp$, so its image is all of $\mathrm{Sym}^2(\xi^\perp)$. Cod's symbol
  $L \mapsto \xi\wedge L$ has kernel $\mathrm{span}\{\xi\xi^{\mathsf T}\}$ on symmetric $L$. And
  $D\,\mathrm{adj}_K(\xi\xi^{\mathsf T}) = \det K\,[(\xi^{\mathsf T}K^{-1}\xi)K^{-1} - K^{-1}\xi\xi^{\mathsf T}K^{-1}]$ annihilates $\xi$; by the
  Schur complement it equals $\mathrm{adj}_2(Q_\xi)$. So exactly one direction of $\mathrm{Sym}^2(\xi^\perp)$, the one
  reached from $Q_\xi$, is lost, and the rank is $3 - 1 = 2$. $Q_\xi = 0$ would make $K = \xi\odot w$, of rank
  at most 2, so $Q_\xi$ is not gauge. ∎ The symbolic check covers diagonal $K$ with symbolic entries and
  symbolic $\xi$; the rank is exact at twelve random rational $K$, definite and indefinite (P1).
- The fourth direction is conformal at a given $\xi$ iff $Q_\xi$ is a multiple of $P$, and for every $\xi$ iff
  $K \propto g$. $K = \mathrm{diag}(3,2,2)$ with $\xi = e_1$ is non-umbilic and coincides (P2).

### §88.2 Where $F$ is TT-elliptic: the first Newton tensor [M]
- Let $T_1 = \sigma_1g - K$, the first Newton transformation. **Theorem.** $\sigma(\xi)$ is injective on
  $TT_\xi = \{h : h\xi = 0,\ \mathrm{tr}\,h = 0\}$ iff $\xi^{\mathsf T}T_1\xi \ne 0$. *Proof.* A kernel element is
  $h = cQ_\xi + \xi\odot v$. Transversality gives $v = 0$, since $Q_\xi\xi = 0$. Then $h = cQ_\xi$ is trace-free iff
  $c\,\mathrm{tr}\,Q_\xi = c\,\xi^{\mathsf T}T_1\xi = 0$. ∎
- So the symbol is TT-injective at a point iff $T_1$ is definite there: $F$ is TT-elliptic there, while modulo the
  linearised immersions it is injective at every point of $\{\det\mathbb M > 0\}$ (§92.1). With $k_1 \le k_2 \le k_3$ the
  eigenvalues of $T_1$ are the pairwise sums, and a characteristic covector exists iff
  $k_1 + k_2 \le 0 \le k_2 + k_3$. Definite $T_1$ means the would-be hypersurface is 2-convex up to
  orientation. That always holds on the convex branch. On the indefinite branch it holds iff $k_1 + k_2$
  and $k_2 + k_3$ share a sign: $\mathrm{diag}(2,2,-1)$ is TT-elliptic and $\mathrm{diag}(2,3,-3)$ is not. At $\xi = e_1$ the
  latter has the TT kernel element $h = \mathrm{diag}(0,1,-1)$, exactly. The Schwarzschild exterior sheet,
  with $K = \mathrm{diag}(-k/2, k, k)$, has $T_1 = \mathrm{diag}(2k, k/2, k/2)$: TT-elliptic.
  Definite $T_1$ is where the TT slice serves: there the symbol is TT-injective. The kernel of $\sigma(\xi)$ is
  gauge $+\,\mathrm{span}\{K\}$ at every $\xi$, the symbol of the linearised immersions, so $F$ is nowhere elliptic modulo
  diffeomorphisms alone and injective modulo the immersions everywhere on $\{\det\mathbb M > 0\}$ (`test_332` P3; MA
  Corollary 4.2).
- **Nonnegative scalar curvature makes the TT slice serve everywhere on $\{\det\mathbb M > 0\}$** (`test_666`). Take
  $\det K > 0$ ($T_1(-K) = -T_1(K)$). Either $K > 0$ and $T_1 > 0$, or $K = \mathrm{diag}(-a, -b, c)$ with $a, b, c > 0$, and
  then $R = 2\sigma_2 = 2(ab - c(a + b)) \ge 0$ gives $c \le ab/(a + b) < \min(a, b)$, so $T_1$'s eigenvalues $c - b$,
  $c - a$ and $-(a + b)$ are all negative. So on every time-symmetric leaf with $\rho \ge 0$, where $R = 16\pi G\rho$, the
  symbol is TT-injective wherever $\det\mathbb M > 0$, the funnels included: the Schwarzschild exterior and every static
  star's leaf off its seam. Positive energy density and the ellipticity of the embedding problem are one inequality.
- Numerically, the TT singular value at null covectors of $T_1$ is $1.5\times10^{-14}$. The smallest over
  definite-$T_1$ cases is $0.114$ (P2).
- Meagreness does not need ellipticity: $DF_g \ne 0$ at every $g$ in the nondegenerate domain, because the
  symbol has rank 2.

### §88.3 Five conditions, not nine [M]
- The nine components of $C = \mathrm{Cod}\,K$, $C_{abc} = \nabla_aK_{bc} - \nabla_bK_{ac}$, satisfy four identities for
  **every** symmetric $K$ on a Riemannian 3-manifold:
  - the cyclic identity $C_{abc} + C_{bca} + C_{cab} = 0$;
  - the contracted Bianchi identity in Codazzi form,
    $$\nabla^a(\mathrm{adj}\,K)_{ab} = B_b(C) = K^c{}_bC^a{}_{ca} - \sigma_1C^a{}_{ba} + K^{ac}C_{abc},$$
    with $\mathrm{adj}\,K = K^2 - \sigma_1K + \sigma_2g$.

  For $K = \tilde K$ the left side is $\nabla^a\mathbb M_{ab} = -\nabla^aG_{ab} = 0$, so $B(F(g)) = 0$ identically in $g$.
- The four are independent at generic $K$ and span the left null space of the order-3 symbol map
  $\tau_3 : S^3V^*\otimes\mathrm{Sym}^2 \to U$, whose rank is 5 (P3, as `test_232` P1 had it). So $F = 0$ is five
  genuine conditions per point. Against six metric components less three diffeomorphisms, that is
  overdetermined by two, which is the symbol's rank per covector.

### §88.4 Cartan's test: involutive at order 3 [M]
- Write $g_q = \ker\tau_q \subset S^qV^*\otimes\mathrm{Sym}^2$, with $g_{q,k}$ its elements independent of the first $k$
  variables in generic coordinates. Cartan's test says $\dim g_{q+1} \le \dim g_q + \dim g_{q,1} + \dim g_{q,2}$,
  with equality iff $g_q$ is involutive.
- **At $q = 3$:** $\dim g_3 = 55$, $\dim g_{3,1} = 19$, $\dim g_{3,2} = 4$. The prolonged symbol $\tau_4$ has rank
  **12**, so $\dim g_4 = 90 - 12 = 78 = 55 + 19 + 4$. **Equality: the symbol is involutive at order 3**
  (P4, two $K$, definite and indefinite, each in a random frame).
- The prolongation carries three relations beyond the twelve prolonged identities: the functionals
  $\xi\wedge C$. They are the symbol of
  $$d_\nabla\,\mathrm{Cod}\,K = d_\nabla^2K = R\cdot K,$$
  that is, by the Ricci identity and the first Bianchi identity,
  $\sum_{\mathrm{cyc}(d,a,b)}\nabla_dC_{abc} = -(R^e{}_{cda}K_{be} + R^e{}_{cab}K_{de} + R^e{}_{cbd}K_{ae})$.
  This vanishes identically once $R$ is Gauss's curvature of $K$: with $R_{ecda} = K_{ed}K_{ca} - K_{ea}K_{cd}$
  the sum is a cyclic sum of $K^2\otimes K$ terms that cancel by symmetry. $\tilde K$ satisfies Gauss by
  construction, so these three are identities too (P6, exact at a curved point, plus a symbolic
  cancellation).
- So every relation at the first prolongation is an exact identity, the prolongation adds no
  integrability condition, and with an involutive symbol the system $F = 0$ is involutive
  (Goldschmidt's criterion). Its general analytic solution depends on **four functions of three variables**
  (Cartan–Kähler). The count is P5's: $\dim g_q = 55, 78, 105, 136, 171, 210, 253$ for $q = 3, \ldots, 9$,
  second differences 4, with $\dim g_{q,2} = 4$. The four functions are the embedding $\Sigma \to E^4$: three
  diffeomorphisms and one normal displacement, matching the per-covector kernel $3 + 1$. The joint kernel
  of $\sigma(\xi)$ over all $\xi$ is $\mathrm{span}\{K\}$, the normal variation $\delta g = -2\varphi K$ (P5).

### §88.5 Against the deposited papers [M]
- Papers 4 (§§2.3, 6, 8) and 5 (§6.1), as deposited, state overdetermined ellipticity wherever $\det\mathbb M \ne 0$, and
  rank $\tau_4 = 15$ with no new relations. TT-ellipticity holds exactly where $T_1$ is definite, $F$ being injective modulo the immersions everywhere
  (§88.2, §92.1), and rank
  $\tau_4 = 12$ (§88.4), the three further relations being $\xi\wedge C$. With rank 15 Cartan's test would fail
  ($75 < 78$); with 12 it holds with equality. MA replaces both deposits.
- The rank 15 came from a prolongation that multiplied each block by the monomial's multiplicity (`test_232` P2);
  in jet coordinates $\partial_a\partial^\alpha g = \partial^{\alpha + e_a}g$ with coefficient one, and without that factor the same
  construction gives rank 12. `test_231`'s characters $(2,2,1)$ stacked single covectors, where Cartan's test needs
  the full restriction of $\tau_3$ to a flag of covector planes, rank 5 on a 2-plane, so $\dim g_{3,1} = 19$.
- The trace form and the existence criterion are the audit's (P4-C01, XP03), as are the uniform proof by the same
  route (P4-X01: $\delta\mathbb M\vert_{\xi^\perp} = -\tfrac12\mathrm{adj}_2$ and $D\,\mathrm{adj}_K(\xi\xi^{\mathsf T}) = \mathrm{adj}_2(Q_\xi)$) and the
  condition $\mathrm{tr}\,K - K(\xi,\xi) \ne 0$, which is $\xi^{\mathsf T}T_1\xi \ne 0$ (P4-X02). Added here: the name, the
  2-convexity reading, and that $D\,\mathrm{adj}_K(\xi\xi^{\mathsf T}) = \mathrm{adj}_2(Q_\xi)$ is a polynomial identity for every
  symmetric $K$, from $D\,\mathrm{adj}_K(X) = KX + XK - \sigma_1X - (\mathrm{tr}\,X)K + (\sigma_1\mathrm{tr}\,X - \mathrm{tr}\,KX)g$
  (`test_325` P1–P2).

### §88.6 The symbol module is the immersions' module at every nondegenerate shape operator [M] (`test_326`, 4 checks; `test_354`)

- **Why special points.** Involutivity is a claim at each point, and `test_325` ran it at two generic $K$. The
  round sphere is umbilic, so the special $K$ matter.
- **What was run.** `test_326` runs Cartan's test at fifteen shape operators in an exact rational frame:
  umbilic, two equal eigenvalues on both branches, the TT-characteristic $\mathrm{diag}(2,3,-3)$, the
  boundary $k_1 + k_2 = 0$, a near-degenerate one, and generic ones. All give
  $\dim g_3 = 55$, $\dim g_{3,1} = 19$, $\dim g_{3,2} = 4$, $\dim g_4 = 78$ (equality) and $\dim g_5 = 105$ (P3).
- **Why those numbers.**
  - $\sigma(\xi)$ kills $\xi\odot v$ and $K$ itself for every $\xi$, so $g_q$ contains
    $M_K^q = \{\partial\odot\omega + \varphi K\}$, the symbols of the linearised immersions $\delta x = X + \varphi N$.
  - The map $(\omega, \varphi) \mapsto \partial\odot\omega + \varphi K$ is injective for $q \ge 2$. The linearised curvature
    of $\partial\odot\omega$ vanishes, and in dimension three the Kulkarni–Nomizu map $A \mapsto A\mathbin{\bar\wedge}K$ has
    determinant $2(\det K)^2$ (P4).
  - So $\dim g_q \ge (q+2)(2q+5) = 55, 78, 105, 136, \ldots$ at every nondegenerate $K$.
  - Equality, $g_q = M_K^q$, holds at every $K$ tested: $q \le 5$ for the fifteen, $q \le 9$ for `test_325`'s
    two (P2–P3).
- **In plain terms.** The formal solutions of the symbol are exactly the linearised immersions. "Four
  functions of three variables" is three for the tangential part and one for the normal displacement.
- **The lemmas behind Theorem B, exactly.**
  - $\sigma_2(D\mathbb M)(\xi)h = -\tfrac12\mathrm{adj}_2(PhP)$, zero on gauge.
  - $D\,\mathrm{adj}_K(X) = KX + XK - \sigma_1X - (\mathrm{tr}\,X)K + (\sigma_1\mathrm{tr}\,X - \mathrm{tr}\,KX)g$ for every symmetric $K$.
  - $D\,\mathrm{adj}_K(\xi\xi^{\mathsf T}) = \mathrm{adj}_2(PKP)$ (P1).
- **At every nondegenerate $K$.** $g_q = M_K^q$ at every nondegenerate shape operator, proved in MA, Theorem C(3),
  with its identities, the reconstruction of $g_3$, three further $K$ and the fifteen functionals checked in
  `test_354` P1–P4.

---

## §89. The round sphere with the full nonlinear operator: the straight conformal path leaves the realizable set at second order — Holds (`test_327`)
*The test computes $F$ in full, independent of tests 79–105, `test_315` and the October 2026 maths audit's scripts.
`test_327`, 5 checks, all pass.*

### §89.1 What was computed [M]
- $F(g) = \mathrm{Cod}_g(\sqrt{\det\mathbb M}\,\mathbb M^{-1})$ is computed in full: Christoffels, curvature, $\mathbb M$, the root, the
  inverse and Codazzi. Everything is an exact rational jet at one point of the unit $S^3$ (hyperspherical
  coordinates, $\cos r = 3/5$, $\cos\theta = 5/13$), to spatial degree 3 and order $t^2$ in a path parameter.
- It is validated where the answer is known (P1–P2):
  - $F(\gamma) = 0$ and $R = 6$;
  - $F$ vanishes through $t^2$ on the radial graph $(1+u)^2\gamma + du\otimes du$, for a random cubic $u$;
  - the $t$-linear part vanishes on $2u\gamma$ and on $\mathcal L_X\gamma$.

### §89.2 The straight path and the lift [M]
- For $f = x_0x_1$, $F(e^{2tf}\gamma) = -t^2DF_\gamma(df\otimes df) + O(t^3)$, and $DF_\gamma(df\otimes df) \neq 0$: its
  components at the point include $384/845$ and $-55296/105625$.
- The radial lift $e^{2tf}(\gamma + t^2df\otimes df)$, the metric of $x_t(p) = e^{tf(p)}p$, gives zero through $t^2$ (P3).
- In plain terms: the kernel direction $2f\gamma$ is tangent to the realizable set, along the radial lift.
  The straight line in that direction leaves the set at second order.
- The straight path stays realizable to second order exactly when $df\otimes df$ has no TT part, and
  that holds well beyond the zonal $f$: for every restriction to $S^3$ of a function whose Hessian has rank at most one
  near $S^3$, since then $dF\otimes dF = \mathcal L_\xi\delta$ by Saint-Venant and its pullback is Lie plus conformal (MB
  Proposition 5.12). Examples are $x_0^2 + x_1$, a polynomial, and $x_0^2/(1 + bx_1)$ with $\lvert b\rvert < 1$ (`test_624`, with MB's
  quartic coefficient vanishing on both). In the $O(2)$-invariant sector MB Proposition 5.13 settles which they are (developable graphs); locally the
  solutions are more than these (six functions of one variable, §102.3, ledger row 151); on the whole $S^3$ the
  classification is rows 22 and 36. The condition is local and third order: $S_f = -\mathrm{adj}_\gamma L_f + \tfrac12\sigma_2(L_f)\gamma$ is
  Codazzi (§100).

### §89.3 The detector and the count [M]
- $\delta R(2u\gamma) = -4(\Delta + 3)u$ exactly, at a curved point. It is zero on a first harmonic. On the shell
  dipole it is $5\lambda/26$ at the point, matching $4\lambda(2\cot^2r - 1)\cos\theta$ (P4).
- $\zeta(0) = 2[\zeta_H(-2,3) - 4\zeta_H(0,3)] = 10$ for any eigenvalues $\lambda_n = c\,n^p(1 + a_1n^{-2} + a_2n^{-4} + \cdots)$,
  in even powers of $1/n$, over the TT multiplicities. The continuation adds nothing, because no pole is reached
  (P5). Odd powers shift it (§92.4).

---

## §91. The polynomial form of realizability at the degenerate locus: silent on realizable metrics, a genuine condition where rank $\mathbb M = 2$ — Holds (`test_329`)
*`test_329`, 4 checks, all pass, independent of the October 2026 maths audit's polynomial-check script and of tests 246,
279 and 291.*

### §91.1 Where $\det\mathbb M = 0$ [M]
- **The algebra.** $\mathrm{rank}\,\mathrm{adj}\,K$ is 3, 1 or 0 as $\mathrm{rank}\,K$ is 3, 2 or at most 1. So a rank-2 $\mathbb M$ is never $\mathrm{adj}\,K$,
  and on a realizable metric $\det\mathbb M = 0$ forces $\mathrm{rank}\,\mathbb M \le 1$ (P1).
- **Realizable points.** $P = \mathrm{adj}\,\mathbb M = 0$, so $E = 2(\det\mathbb M)\mathrm{Cod}(P) - d(\det\mathbb M)\wedge P$ vanishes identically. On
  the cone over a Clifford torus, $\mathbb M = \mathrm{diag}(-1/t^2, 0, 0)$, $P = 0$ and $E = 0$. The rulings $\partial_t$ are
  geodesic and $\mathrm{div}(\mu\,\partial_t) = 0$, which is Proposition 39.1 (P3–P4).
- **Rank-2 points.** These never occur on a realizable metric. There $P = m_1m_2\,v\otimes v \neq 0$, and $E = 0$ is the
  first-order condition $d(\det\mathbb M) \parallel v^\flat$. For
  $g = dr^2 + (1+r+r^3)^2dx^2 + (1+r+r^2)^2dy^2$ at $r = 0$ (an example):
  - $\mathbb M = \mathrm{diag}(-1,-2,0)$, with $\partial_r\det\mathbb M = -12$;
  - $P = \mathrm{diag}(0,0,2)$;
  - $E_{ryy} = 24$, the only nonzero component (P2).
- **In plain terms.** At the degenerate locus the polynomial equation is silent exactly on the metrics that
  could be realizable, and makes a real demand only on metrics that cannot be.

---

## §92. The symbol's kernel is the immersions', five conditions at every $K$, Cartan's test in exact arithmetic, and a polynomial form of Rivertz's bidegree — Holds (`test_331`–`test_333`, `test_626`)
*15 checks in four tests, all pass.*

### §92.1 The symbol's kernel is the immersions' [M]
- $K - Q_\xi = \xi\odot w$ with $w = 2K\xi - K(\xi,\xi)\,\xi$. So §88's kernel $\{\xi\odot v\}\oplus\mathrm{span}\{Q_\xi\}$ equals
  $\{\xi\odot v\}\oplus\mathrm{span}\{K\}$. That is the symbol of the linearised immersions $\mathcal L_Xg - 2\varphi K$, at every $\xi$,
  on both branches.
- So $F$ is **nowhere** elliptic modulo diffeomorphisms alone: there is always one extra kernel direction, the
  normal variation. And $F$ is injective modulo the immersions **everywhere**. On
  $S_\xi = \{h\xi = 0,\ \langle h, Q_\xi\rangle = 0\}$, the symbol of $\mathrm{div}\,h = 0$, $\langle h, \tilde K\rangle = 0$, $\sigma(\xi)$ is injective at every $\xi$.
  At umbilics $S_\xi = TT_\xi$.
- §88.2's theorem is a statement about the TT slice: TT is a complement iff $\xi^{\mathsf T}T_1\xi \ne 0$.
  2-convexity is where TT serves. At $\mathrm{diag}(2,3,-3)$ and $e_1$, $\sigma$ has rank 1 on TT and rank 2 on $S_\xi$
  (`test_332` P3).
- **In plain terms.** The symbol misses exactly what real hypersurfaces can do: slide along themselves (three
  directions) and move along their normal (one). Measured against those four, the operator does as well as it
  can at every point. The 2-convexity condition is a property of the measuring stick, TT.

### §92.2 Theorem C in exact arithmetic [M]
- **Five conditions at every nondegenerate $K$.** In a principal frame:
  - the four identity functionals have the $4\times4$ minor $\pm k_1k_2k_3$;
  - the images of $\sigma(e_1), \sigma(e_2), \sigma(e_3)$ have a $5\times5$ minor $k_1^8k_2^8k_3^9/256$ (after scaling by $(\det K)^{10}$).

  So rank $\tau_3 = 5$ at every point of $\{\det\mathbb M > 0\}$ (`test_332` P1).
- **Cartan's test, exactly.** Ranks modulo $2^{31} - 1$ at sixteen $K$ give, over $\mathbb Q$:
  $\dim g_3 = 55$, $\dim g_{3,1} = 19$, $\dim g_{3,2} = 4$, $\dim g_4 = 78$ and $\dim g_5 = 105$. Three bounds make the
  modular values exact:
  - a modular rank bounds the rational rank from below;
  - $M_K^q$ bounds it from above;
  - Cartan's inequality squeezes the flag sum.

  The exceptional set is real-algebraic (rank drops in every frame) and proper (`test_332` P2). `test_325` and
  `test_326` compute the same ranks in floating point.

### §92.3 A polynomial form of Rivertz's bidegree [M]
- **Prior art.** Rivertz (Oslo thesis, 1999) found six polynomial equalities in $R$ and
  $\nabla R$. Agaoka and Hashinaga (arXiv:2206.03634, 2022) proved that, with $\lvert\tilde R\rvert > 0$, they characterize
  the hypersurfaces of $\mathbb R^4$ locally. Their Gauss solution is minors over $\sqrt{\lvert\tilde R\rvert}$, which is $\tilde K$.
  Their characterization is algebraic; the operator analysis is MA's (§88).
- **The form.** With $\mathbb P = \mathrm{adj}\,\mathbb M$, the polynomial
  $\mathcal R_{ab}{}^d = \tfrac12(\partial_a\det\mathbb M\,\delta_b{}^d - \partial_b\det\mathbb M\,\delta_a{}^d) - ((\nabla_a\mathbb M)\mathbb P)^d{}_b + ((\nabla_b\mathbb M)\mathbb P)^d{}_a$
  equals $\sqrt{\det\mathbb M}\,F\cdot\mathbb M$ on $\{\det\mathbb M > 0\}$.
  - Its bidegree in $(R, \nabla R)$ is $(2,1)$, against $(4,1)$ for the Thomas form $E$ of §91.
  - It has nine components and three trace identities, from $\mathrm{div}\,\mathbb M = 0$. That leaves six, which is
    Rivertz's count. The cyclic identity leaves Theorem C's five.
  - It vanishes on realizable metrics everywhere, the degenerate locus included.
  - At the audit's rank-2 point, $\mathcal R_{rx}{}^x = -6$ and $\mathcal R_{ry}{}^y = 6$.

  All checked in `test_331`.
- **The dualisation.** $W^{cd} = \tfrac12\epsilon^{cab}\mathcal R_{ab}{}^d$ carries the nine components. The three trace identities say
  exactly that $W$ is symmetric, so $W$ is a symmetric tensor of bidegree $(2,1)$, defined for every metric: six
  components. The cyclic identity is the one scalar identity $\mathrm{tr}(W\mathbb P) = 0$, since
  $\epsilon^{abc}\sum_{\rm cyc}\mathcal R_{ab}{}^d\mathbb P_{dc} = 6\,\mathrm{tr}(W\mathbb P)$, and that leaves Theorem C's five (MA §8; `test_626`).
- Rivertz's six equalities span the six components of $W$, up to an invertible constant linear change (§101; ledger
  row 34; MA Theorem 8.6).

### §92.4 Scope [M]
- **The count of ten.** $\zeta(0) = 10$ holds for multipliers with an expansion in **even** powers of $1/n$, and for
  every multiplier $\zeta_{TT,\lambda}(0) = 10 + (8c_1 - 2c_3)/p$, with $c_j$ the coefficients of $\ln(\lambda_n/cn^p)$
  (M4 Theorem 3.1(2); `test_691`): only the $n^{-1}$ and $n^{-3}$ coefficients move it. For $\lambda_n = n^3(1 + a/n)$
  it is $10 + 8a/3 - 2a^3/9$ (`test_333`). Why ten: §79.1 and `test_627`.
- **The tilt.** Its $\ell = 1$ part is $2\alpha\Phi\,b\cdot\hat n$, so it needs $\alpha \not\equiv 0$. The regular form is
  $\delta A/A_0 = \Phi(\Phi'\vec W + \alpha b)\cdot\hat n/A_0^2$. The tilt realizes the $\ell = 1$ direction exactly. The drift
  realizes it plus an off-diagonal $\ell = 1$ term in shell coordinates, with $\beta = -\tan r$ on the round base
  (test 100).
- **Theorem G and Theorem 7.7.** MA's Theorem G is the round base's; on every base of the
  positive branch with $\Phi' \neq 0$ the drift's double root is MA Theorem 7.7, checked in `test_340` (§93.2). The earlier
  general-base runs (test 105, t107d–h, t109) are records with printed verdicts.

---

## §93. The paper's verification bundle: realizability as one parallel spinor, the drift's double root on every base, and the symbol near the degenerate locus — Holds (`test_334`–`test_344`)
*For MA. The paper's verification as gated scripts (tests 334–343, library `ratjets.py`): 76 checks in ten scripts,
all pass. §93.4 adds `test_344`.*

### §93.1 Realizability as one parallel spinor [M]
- The half-spin representations of $\mathfrak{so}(4)$ restrict to the spin representation of $\mathfrak{so}(3)$, twisted by the normal
  part with opposite signs. So $A^\pm$ induce $\nabla_X \mp \tfrac12K(X)\cdot$ on spinors, with curvature the image of $F_{A^\pm}$.
- A nonzero element of $\mathfrak{su}(2)$ kills no nonzero spinor. Hence one parallel spinor makes that half flat.
- Prior art: Lawn and Roth (2010, *Differential Geom. Appl.* 28, 205–219; arXiv:0803.2621). A hypersurface of $\mathbb R^4$
  iff both spinor equations have solutions; one suffices when $K$ is Codazzi (their Remark 6). Theorem 38.1 is the
  connection form of their theorem.
- New: on $\{\det\mathbb M > 0\}$ with $K = \tilde K$, $F_{A^\pm} = \pm F$. So realizability is **one** parallel spinor for $\tilde K$, with
  no Codazzi hypothesis. And Bär–Gauduchon–Moroianu's Ricci-flat ambient is flat near $\Sigma$ in dimension three.
- The Dirac identity is $D\psi = \mp\tfrac12(\mathrm{tr}\,K)\psi$ with $X\cdot X\cdot = -\lvert X\rvert^2$. The sign is convention-dependent.
- Checked in `test_334`: the two representations; the spinor curvature against Gauss and Codazzi computed
  separately; both chiralities on the paraboloid in $\mathbb R^4$; Killing spinors on $S^3$.
- **In plain terms.** Locally, where the curvature is nondegenerate, a 3-geometry sits in flat 4-space exactly when
  one special spinor field can be carried around it without twisting.

### §93.2 The drift removes the second-order obstruction tangentially on every base [M]
- With $\beta(r) = s\beta_{\rm pred}(r)$ and $\mu(r) = \mu_{\rm pred}(r)$, the drift's own functions, $s = 1$ is the drifting
  hypersurface exactly. Every component then has a **double** root there, the $\mathfrak D$ family included, on every base
  (MA Theorem 7.7), checked on three non-round bases, eight base–radius pairs, three angles and two constant-ratio
  bases (`test_340`).
- With the coefficients frozen at the point ($\beta$ and $\mu$ constants) the $(\Lambda - 2)$ families are unchanged, and the
  $\mathfrak D$ family has a simple root with a base-dependent second root: freezing drops $\beta'$, which only the $\mathfrak D$
  family sees.
- So the round base is not special: the drift removes the obstruction on every base (Corollary 24.4b).
- **In plain terms.** The drift is a perfect fix on every base. Freezing its coefficients is what makes it look
  imperfect on lumpy backgrounds.

### §93.3 Smaller [M]
- **The symbol near $\det K = 0$.** The largest TT singular value grows like $1/k_3$ at every covector. The smallest
  stays bounded only at covectors orthogonal to the vanishing principal direction, so `test_233` P4 holds at such a
  covector and not in general (`test_341` P3).
- **Further checks.** The symbol formula (4.1) against the full nonlinear $F$ (`test_335` P5). Theorem E(2)
  as an operator identity on random TT jets (`test_336` P1). Theorem F's second family (`test_337` P3).
- **Exactness of the older scripts.** Scripts that pass results through sympy's `nsimplify` can substitute a
  different algebraic number agreeing to about 15 digits, so their exactness claims hold to that precision.

### §93.4 Proof details [M]
*`test_344`, 4 checks, all pass.*

- **Theorem E(2).** On TT at the unit $S^3$, $\Delta_L = -\Delta + 6$, so $\delta\mathrm{Ric} = 3h - \tfrac12\Delta h$ and
  $\delta G = -\tfrac12\Delta h$; dropping the Lichnerowicz curvature term would give $\mathrm{Cod}\circ\tfrac12(-\Delta - 2)$, which
  `test_336` P1's operator identity rules out.
- **Theorem F.** The printed components of $\delta\mathbb M$ are coordinate components, and the lowered tensor is
  symmetric (`test_344` P2).
- **The chart's rotation** in the swept-sphere construction is $\rho = (u_2', -u_1', 0)/u_3$ (`test_344` P1; MA
  Proposition 7.4(2)).
- **Theorem D** follows directly from the openness of $\mathcal U$.
- **Theorem C.** The flag bounds $\dim g_{3,1} \geq 19$, $\dim g_{3,2} \geq 4$ hold at every nondegenerate $K$, from the
  linearised immersions restricted to the flag (`test_344` P4). Goldschmidt's criterion applies: the ranks are
  constant off the closed set $\mathcal X$, and every compatibility functional is the symbol of an identity of the
  operator, so the first prolongation is onto.
- **The polynomial forms are silent pointwise** wherever $\mathrm{rank}\,\mathbb M \leq 1$, by Jacobi's formula, not only where the
  rank stays low nearby (`test_344` P3). So MA Proposition 8.1(4) needs no derivative of $K$.
- **Theorem 8.4** needs a frame parallel along $v$, $\ln\lvert\mu\rvert$, and a nonzero rotation for $\mathrm{tr}\,K_\perp = 0$.
- **MA Observation 7.7.** The residual is unchanged under rescaling $\mu$, with the drift's functions as with $\beta$
  frozen (`test_340` P6), because changing the radial coefficient by a function of $r$ leaves a realizable shell
  metric.
- **Citations.** Rozenson's three papers (1940–43); Gromov for the $h$-principle. The $1/2$ conjecture carries no
  attribution.

---

## §100. A closed form for $DF_\gamma(df\otimes df)$: $(df\otimes df)^{TT} = 0$ is a Codazzi condition (MB Proposition 5.14; MB open problem 7) — Holds (`test_639`)
*`test_639`, 5 checks, all pass.*

### §100.1 The closed form [M]
On the unit round $S^3$ put $L_f = \nabla^2f + f\gamma$, the round Hessian plus $f\gamma$, and read it as an endomorphism
with $\gamma$. Write $\sigma_2(L_f)$ for its second symmetric function and $\mathrm{adj}_\gamma L_f = \gamma\cdot\mathrm{adj}(\gamma^{-1}L_f)$.

**Theorem 100.1.** *For every smooth $f$ on $S^3$,*
$$DF_\gamma(df\otimes df) = \mathrm{Cod}_\gamma(S_f), \qquad S_f = -\mathrm{adj}_\gamma L_f + \tfrac12\,\sigma_2(L_f)\,\gamma .$$

*Proof.* (1) $DF_\gamma(H) = \mathrm{Cod}_\gamma(\dot{\mathrm{Ric}} - \tfrac14\dot R\gamma - 2H)$, the first variation of the Cotton tensor about
$P = \gamma/2$ (row 33, $DF_\gamma = DC_\gamma$): varying the connection in $\mathrm{Cod}(\tfrac12 g)$ contributes $-\tfrac12\mathrm{Cod}_\gamma H$, and
$\dot P = \dot{\mathrm{Ric}} - \tfrac14\dot R\gamma - \tfrac32H$. (2) In dimension three $\mathbb M = (\mathrm{tr}\,P)\,\mathrm{Id} - P$ as endomorphisms; with
$P = \tfrac12\mathrm{Id} + E$, $\sqrt{\det\mathbb M}\,\mathbb M^{-1} = \mathrm{Id} + E + \mathrm{adj}\,E - \tfrac12\sigma_2(E)\,\mathrm{Id} + O(\lvert E\rvert^3)$. On the conformal ray
$c(t) = e^{2tf}\gamma$, $P_c = \tfrac12\gamma - t\nabla^2f + O(t^2)$, so $E = -t\gamma^{-1}L_f + O(t^2)$ and
$$\tilde K(c) = P_c + \tfrac12c + t^2\big(\mathrm{adj}_\gamma L_f - \tfrac12\sigma_2(L_f)\gamma\big) + O(t^3).$$
(3) $c$ is conformally flat, so $\mathrm{Cod}_c(P_c) = 0$, and $\mathrm{Cod}_c(c) = 0$: hence $F(c(t)) = t^2\,\mathrm{Cod}_\gamma(\mathrm{adj}_\gamma L_f - \tfrac12\sigma_2\gamma) + O(t^3)$.
(4) The radial lift $r(t) = e^{2tf}(\gamma + t^2df\otimes df)$ is realizable (MA Proposition 6.3), so
$F(c(t)) = F(r(t)) - t^2DF_\gamma(df\otimes df) + O(t^3) = -t^2DF_\gamma(df\otimes df) + O(t^3)$. Compare. $\square$

`test_639`: (1) for general polynomial $H$ (P1); (2) for $x_0x_1$ and a generic cubic (P2); the theorem itself, both
sides computed independently, for $x_0x_1$, $x_0^2$, $x_0^2 + x_1$, $x_0^2/(1 + x_1/3)$ and a cubic (P3). All exact, at two
rational points, in stereographic coordinates. Theorem 100.1 and §100.2 are MB Proposition 5.14.

### §100.2 The classification as a Codazzi system [M]
- **A local equation.** $DF_\gamma$ is third order, so $DF_\gamma(df\otimes df) = 0$ looked like a fourth-order condition on $f$.
  The fourth derivatives cancel: $(df\otimes df)^{TT} = 0$ iff $S_f$ is a Codazzi tensor, a quadratic third-order system.
- **Ferus's form.** On a space of constant curvature every Codazzi tensor is locally $\nabla^2\varphi + \kappa\varphi g$ (Ferus 1981, LNM
  838, p. 257); on $S^3$ the potential is unique up to the four first harmonics, and $S^3$ is simply connected, so
  globally. So the condition is $S_f = \nabla^2\varphi + \varphi\gamma$ for some $\varphi$, and then, tracing, $\tfrac12\sigma_2(L_f) = (\Delta + 3)\varphi$.
  For the zonal $x_0^2$: $S_f = \nabla^2\varphi + \varphi\gamma$ with $\varphi = -x_0^4/6$ (`test_639` P5).
- **Where $S_f$ vanishes.** $\mathrm{tr}\,S_f = \tfrac12\sigma_2(L_f)$, so $S_f = 0$ iff $\mathrm{rank}\,L_f \leq 1$. The known solutions have $S_f \ne 0$, Codazzi.
  For $f = F|_{S^3}$, $L_f = D^2F|_T + (F - x\cdot DF)\gamma$; for the second family of MB Proposition 5.12, $F = v\psi(a\cdot x/v)$,
  the last term is $\partial_vF\,\gamma$, so $L_f$ is rank one plus a multiple of $\gamma$, and $S_f \ne 0$ but is Codazzi (`test_639`
  P4–P5, identically on $S^3$ in the quaternion frame).
- **What the Codazzi form gives.** The classification of solutions is a question about this Codazzi system. Locally
  it is answered: the system is involutive, with solutions depending on six functions of one variable, more than the
  rank-one families (§102.3, row 151). In the $O(2)$-invariant sector it reduces to $\det D^2F = 0$ (§89.2; MB
  Proposition 5.13). On the whole $S^3$ it is rows 22 and 36, and no solution is triaxial everywhere (§111.3, row 192).

---

## §101. Rivertz's six equalities span $W$ (MA Theorem 8.6) — Holds (`test_640`)
*The finite check settles it; the reason
is Agaoka and Hashinaga's Propositions 4.9 and 4.11. `test_640`, 4 checks, all pass.*

### §101.1 The statement [M]
**Theorem 101.1.** *On the generic 3-jet of a three-dimensional metric, at a point in an orthonormal frame, the six
components of $W^{cd} = \tfrac12\epsilon^{cab}\mathcal R_{ab}{}^d$ (§92.3) and Rivertz's six polynomials $r_1, \ldots, r_6$ span the same
six-dimensional space of polynomials in $(R, \nabla R)$: they differ by an invertible constant linear map.*

*Proof (finite).* (1) $r_1$ and $r_2$, as Agaoka and Hashinaga print them (arXiv:2206.03634, introduction), each lie in the
rational span of the six $W^{cd}$, which has rank 6 (`test_640` P2; $R$ from its six components, $\nabla R$ from eighteen cut to
fifteen by the second Bianchi identity). (2) The images of $r_1$ and $r_2$ under the six relabellings of the frame span
six dimensions (P3). Relabellings are permutation matrices, in $GL(3)$, and $r_1, \ldots, r_6$ are a basis of the
$GL(3)$-irreducible six-dimensional space $r_1$ generates (their Remark 4.13(2)), so the images span exactly
$\langle r_1, \ldots, r_6\rangle$, and that is $\langle W^{cd}\rangle$. $\square$ This is MA Theorem 8.6.

Controls (P1): on a hypersurface jet ($R$ and $\nabla R$ from $\alpha$ and a totally symmetric $\beta = \nabla\alpha$ by the Gauss equation
and its derivative) $W$, $r_1$ and $r_2$ vanish; with $\beta$ not totally symmetric they do not.

### §101.2 Why the six span $W$ [M]
- **The reason.** Agaoka and Hashinaga write $r = |A_0|\,h^0$ (Proposition 4.9) and the Codazzi defect of their Gauss
  solution $\alpha^0$ as $|A_0|(\beta^0_{ipq} - \beta^0_{iqp}) = -(\alpha^0h^0)_{ipq}$ (Proposition 4.11). Here $\alpha^0 = \tilde K$ and $|A_0| = \det\tilde K = \sqrt{\det\mathbb M}$. MA's
  $\mathcal R = \sqrt{\det\mathbb M}\,F\cdot\mathbb M$ with $\tilde K\mathbb M = \sqrt{\det\mathbb M}\,\mathrm{Id}$, so $W$ is a constant multiple of their $h^0$ times $\sqrt{\det\mathbb M}$:
  a constant multiple of $r$.
- **Schur's lemma needs one more input.** The Schur argument (both sit in the irreducible $(\det T^*)\otimes\mathrm{Sym}^2T$) needs that
  type to occur once among the polynomials of bidegree $(2,1)$; $(\mathrm{tr}\,\mathbb M)^2$ times the Cotton–York tensor is a second
  tensor of that type, natural under $O(3)$ (`test_640` P4), so the span rests on Agaoka and Hashinaga's propositions
  and the finite check.
- **So** $W$ is Rivertz's six up to an invertible constant change, and MA §8.1's polynomial form is Agaoka and
  Hashinaga's characterization in tensor form (ledger row 34; MA §8.4).

---

## §102. $J$ on every closed orientable 3-manifold and on left-invariant metrics, and $(df\otimes df)^{TT} = 0$ locally (MB open problem 7) — Holds (`test_3001`–`test_3008`, `test_3025`)
*Checked here: the Milnor identities in sympy; the exterior identity, the eigenvalue algebra, the symbol and its six covectors by hand.*

### §102.1 The integrand, and stationarity everywhere [M]
- On every $g \in \mathcal U$, realizable or not, with $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$: Myers's Gauss–Bonnet
  density is $\mathcal Q(G, \tilde K) = J_{\rm Myers}(\tilde K) - 2G_{ab}\tilde K^{ab} = -2\det\tilde K + 6\det\tilde K = 4\sqrt{\det\mathbb M}$
  (Cayley–Hamilton), and $\sqrt{\det\mathbb M}\,dV_g = \sqrt{\det(-G_{ab})}\,d^3x$. $J$'s integrand is a density of the Einstein
  tensor alone.
- **Theorem 102.1.** *$J$ is stationary at every metric of $\mathcal U$ with $F = 0$ on every closed orientable 3-manifold: on $S^3$
  these are the realizable metrics (MB Theorem 3.6); elsewhere none is realizable (MB Corollary 3.7), and the round
  spherical space forms $S^3/\Gamma$ are examples, with $J = 2\pi^2/\lvert\Gamma\rvert$.* With the
  shape 1-forms $b_a = \tilde K_{ai}\theta^i$, Gauss's equation is $\mathcal R_{ab} = b_a\wedge b_b$ and
  $\sqrt{\det\mathbb M}\,dV = b_1\wedge b_2\wedge b_3$, so
  $$\delta\big(\sqrt{\det\mathbb M}\,dV\big) = \tfrac14\epsilon^{abc}\,\delta\mathcal R_{ab}\wedge b_c = \tfrac14\epsilon^{abc}\,\delta\omega_{ab}\wedge d_\omega b_c + d\big(\tfrac14\epsilon^{abc}\,\delta\omega_{ab}\wedge b_c\big).$$
  Both forms are $SO(3)$-invariant, so global, and $d_\omega b = 0$ is the Codazzi equation. This is MB Proposition 5.10
  with $S^3$ replaced by any closed orientable 3-manifold (MB Theorem 5.19; the integrand, MB Proposition 5.18).
- **Noether's second theorem.** $J$ is diffeomorphism-invariant, so its gradient is divergence-free at every metric of
  $\mathcal U$: $\nabla_b(\nabla J)^{bi} = 0$ (exact degree-5 jets at a non-realizable metric, `test_3003`).

### §102.2 Left-invariant metrics on $S^3$ [M]
In a Milnor frame, $g = A\theta_1^2 + B\theta_2^2 + C\theta_3^2$ has $\mathbb M = \mathrm{diag}(P_1, P_2, P_3)/ABC$ with
$P_1 = 2A(B + C) + (B - C)^2 - 3A^2$ and cyclic. With $X = B + C - A$ and cyclic, $P_1 = XY + XZ - YZ$, $P_1 + P_2 = 2XY$,
and $S + P_1 = 4XA$ for $S = P_1 + P_2 + P_3$.

**Theorem 102.2.** *(i) No left-invariant metric lies on the indefinite branch: for $A \ge B \ge C$,
$P_2 = (A - B + C)^2 + 4(A - B)(B - C) > 0$ and $P_3 = C(2A + 2B - 3C) + (A - B)^2 > 0$. (ii) On $\mathcal U$,*
$$\Big(\frac{J}{2\pi^2}\Big)^2 = \frac{512\,P_1P_2P_3\,(P_1 + P_2)(P_2 + P_3)(P_3 + P_1)}{(S + P_1)^2(S + P_2)^2(S + P_3)^2} \le 1,$$
*with equality only at the round metric (AM–GM twice). (iii) The round metric is the only critical point of $J$ among
left-invariant metrics in $\mathcal U$: $(A, B, C) \mapsto P$ has Jacobian $32XYZ > 0$, and for $P_1 < P_3$,
$\partial_{P_1}\ln F_J - \partial_{P_3}\ln F_J > (P_3 - P_1)/2P_1P_3 > 0$. By Palais's symmetric criticality these are
critical points of $J$ on all metrics.* (MB Theorem 5.20.) So the first two problems of MB §9 are answered on the whole left-invariant family:
$J \le 2\pi^2$, and no non-realizable critical point (`test_3003`).

On this family the Alexandrov–Fenchel deficit is a square. $\mathbb M$ is constant in the Milnor frame, so with
$w_k = W_k/2\pi^2$ built from $\tilde K$ the integrands are constant and
$$w_2^2 - 3w_1w_3 = ABC\,\big[(\mathrm{tr}\,\mathbb M)^2 - 3\sigma_2(\mathbb M)\big] = \tfrac32\,ABC\,\lVert\mathbb M^{\rm tf}\rVert^2:$$
the pointwise Newton identity carried to the whole leaf. The deficit is the squared departure from an Einstein metric,
zero only at the round one (Koszul's connection at four points, `test_3020` P8; at $(1, 1, 5)$, outside $\mathcal U$,
$\mathbb M$ has a negative eigenvalue, control).

**Theorem 102.3 (no conformal immersion).** *On $\mathcal U$, where $X, Y, Z > 0$, a left-invariant metric has
Chern–Simons invariant $CS_{\rm Pont} = -4 + 2XYZ/ABC \in (-4, -2]$, with $-2$ only at the round metric. So the normalized
invariant of a non-round one lies strictly between $-2$ and $-1$, and by Chern and Simons (1974) it is not even
conformally immersible in $E^4$.* On Berger spheres the spectral invariants agree with Atiyah–Patodi–Singer's and
Hitchin's, $\eta_{\rm sig} = -\tfrac23(\lambda^2 - 1)^2$ and $\eta_D = -\tfrac16(\lambda^2 - 1)^2$ for $0 < \lambda < 4$, computed from the
$SU(2)$ spectrum (`test_3025`). This strengthens Corollary 4.6 of MB: those metrics are not realizable, and not
realizable up to a conformal factor either (MB Proposition 5.21).

### §102.3 $(df\otimes df)^{TT} = 0$ locally: involutive, six functions of one variable (MB open problem 7) [M]
- **Theorem 102.4 (double eigenvalue).** *If $L_f$ has eigenvalues $\lambda_i$, then $S_f$ has
  $\mu_i = \tfrac12(\lambda_i\lambda_j + \lambda_i\lambda_k - \lambda_j\lambda_k)$, with $\mu_i - \mu_j = \lambda_k(\lambda_i - \lambda_j)$. So $L_f$ has a double eigenvalue
  $\psi$ at a point iff $S_f = \psi L_f - \tfrac12\psi^2\gamma$ there, and then, because $\mathrm{Cod}_\gamma L_f = 0$ for every $f$,*
  $$\mathrm{Cod}_\gamma S_f = d\psi\wedge(L_f - \psi\gamma).$$
  For $f = F|_{S^3}$ with $\mathrm{rank}\,D^2F \le 1$, $\psi = F - x\cdot DF$ and $d\psi$ is parallel to the rank-one direction, which is MB
  Proposition 5.12 in three lines. Conversely, a solution with a double eigenvalue everywhere is the restriction of a
  function with ambient Hessian of rank at most one. So MB open problem 7 asks whether $\mathrm{Cod}_\gamma S_f = 0$ forces a
  double eigenvalue.
- **Quadratic $f$ and the four-axis cubic.** For quadratic $f$, $\mathrm{Cod}_\gamma S_f = 0$ iff three eigenvalues of the ambient
  matrix coincide: Family 1 only. For $f = \sum_ic_ix_i^3$, the six cross-term tensors have full rank on $S^3$, so at most one
  $c_i$ is nonzero (`test_3004`–`test_3006`, `test_3008`).
- **Theorem 102.5 (local solutions with three distinct eigenvalues).** *Where $L_f$ has three distinct eigenvalues, the symbol of $f \mapsto \mathrm{Cod}_\gamma S_f$ is*
  $$\sigma(\xi) = \xi\wedge(P_\xi L_fP_\xi)^{\rm tf},$$
  *zero iff $\xi^\perp$ is a circular section of $L_f$: six characteristic covectors, two real and four complex. The system is
  involutive (characters $s_1 = 6$, $s_2 = s_3 = 0$; kernel dimension 6 at jet orders 3 to 6, with no compatibility
  condition), so by Cartan–Kähler it has local real-analytic solutions with three distinct eigenvalues of $L_f$,
  depending on six functions of one variable.* (`test_3007`) The local solutions are more than the rank-one families;
  the classification on $S^3$ is rows 22 and 36, with no global solution triaxial everywhere (§111.3). On flat $\mathbb R^3$ the triaxial
  quadratic already has $(df\otimes df)^{TT} = 0$ at full rank three. (MB Propositions 5.15–5.16, Theorem 5.17.)

---

## §111. The ten maths papers: the realizable set near every convex leaf, floors on $J$, the global Codazzi equation, folds, the round odd spheres and the space forms — Holds (`test_3034`–`test_3049`)
*M1–M10 (December 2026) extend MA and MB, assuming nothing about the framework. Each carries its scripts and run log in
`papers/maths/M<n>/`; the DOIs are in `README_sep26.md`. Their results are ledger rows 185–198, and
rows 22, 69 and 118 move with them.*

### §111.1 The realizable set near every convex leaf (M8; rows 69, 185, 186, 188)
- **Theorem 111.1 (the chart; M8 Theorems 2.2, 5.2).** *Near $\gamma$, and near every strictly convex realizable
  metric on $S^3$, $\mathcal Z = \{g \in \mathcal U : F(g) = 0\}$ is a smooth Banach submanifold of $\mathrm{Met}^{k,\alpha}$
  with tangent space $\ker DF$. At $\gamma$, Ebin's divergence-free slice meets it transversely: a chart for
  $\mathcal Z/\mathrm{Diff}(S^3)$ near $[\gamma]$, modulo $O(4)$.* The implicit function theorem runs on the TT
  complement, where $DF_\gamma\vert_{TT}$ is invertible (MA Theorem E); at a convex $g_0$ it runs on the slice
  $\mathcal S(g_0)$ with the coercive estimate below. MA open problem 1 and MB open problem 5 (`test_3042` P4b,
  `test_3034` P5).
- **Theorem 111.2 ($J$ near every convex leaf; M8 Theorems 2.3, 4.2, 5.1, 5.3).** *There
  $J(g) \le 2\pi^2 - c\lVert w - \Psi(v)\rVert_{H^2}^2$, with equality exactly on $\mathcal Z$. On $\mathcal U_+$,
  $J'(\varphi\tilde K) = -\tfrac14\int\varphi\lvert\tilde K^{1/2}Y\tilde K^{-1/2}\rvert^2$, so $\nabla J = 0$ there iff
  $F = 0$.* $J''$ is strictly $H^2$-coercive on the slice, at $\gamma$ by MB Theorem 5.5 and across the convex cone by
  homotopy (`test_3034` P2c, P3). The bound on all of $\mathcal U(S^3)$ is row 187.
- **Coercivity off umbilics (M8 Theorems 5.2(1), 6.1; MA open problem 4).** On the slice at every strictly convex
  realizable metric, $DF$ satisfies Douglis–Nirenberg estimates in $C^{k,\alpha}$ and $H^s$. At every metric of
  $\mathcal U_+ \cup \mathcal U_-$ the augmented operator in the $K$-adapted gauge is elliptic: its symbol norm is an
  exact four-term sum of squares, positive past the TT-characteristic wall and on the $\mathbb M$-null cone
  (`test_3034` P6a–P6c, `test_3042` P5).

### §111.2 Floors on $J$ (M1; rows 149, 174, 193)
- **Theorem 111.3 (M1 Theorems 3.1–3.4).** *On every closed hypersurface of $E^4$, $J \ge 2\pi^2(1 + g)$ with $g$ the
  Heegaard genus, and $J < 4\pi^2$ only for $S^3$; tubes saturate the floors.* Chern–Lashof with Morse theory and
  Heegaard splittings (`test_3044`).
- **Theorem 111.4 (M1 Theorem 4.1).** *On the $O(2)\times O(2)$-invariant metrics of $\mathcal U(S^3)$,
  $2\pi^2 - J = 2\pi^2\int(\sqrt{A'A''} - \sqrt{-B'B''})^2$, zero exactly on the convex realizable ones.* MB open
  problem 2 on a second family after the left-invariant metrics (row 149; `test_3037` P1–P2a).
- No conformally round or $SO(3)$-symmetric metric of $\mathcal U(S^3)$ lies on the indefinite branch (M1 Theorem 4.2);
  the chiral Chern–Simons sum gives the Berger helicity $H(g_r) = 32\pi^2r^2(r^2 - 1)^2/(4 - 3r^2) \ge 0$ (M1 Theorem 5.1,
  `test_3040` P2, `test_3025`); the Gauss map's Skyrme bound is row 174 (M1 Theorem 6.1).

### §111.3 The conformal Codazzi equation on the whole sphere (M2; rows 22, 36, 147, 151, 192)
- **Theorem 111.5 (M2 Theorem 4.2).** *A Codazzi pair on $S^3$ has closed Lamé forms $H_i\theta^i$, so no global
  solution of $(df\otimes df)^{TT} = 0$ has three distinct eigenvalues everywhere.*
- No non-zonal homogeneous cubic solves it (M2 Theorem 3.2); no nondegenerate ruled rank-one solution bifurcates at first order (Theorem
  3.3: the kernel is the restriction of the ambient first-order rank-one tangent space, the extension built through the
  two tangent rulings, `test_3103`); every $O(2)\times O(2)$ solution is constant (Theorem 5.1, through the flat Lorentzian metric $P(L)$); a global
  solution satisfies the conformal-potential lock $w = \tfrac12f^2 - \varphi$ (Theorem 7.1); on $H^3$ there is a global
  two-parameter family (Theorem 6.2). `test_3006`–`test_3008`, `test_3035`, `test_3036`, `test_3043`. What remains of
  row 22 is a solution with a proper triaxial region.

### §111.4 Folds, and the metrics off the realizable set (M10; rows 172, 189, 190)
- **Theorem 111.6 (M10 Theorem 5.1; MB open problem 4).** *For an open dense set of one-parameter families leaving the
  convex cone, the first exit is a simple zero $\kappa_1 = 0 < \kappa_2 \le \kappa_3$ at an isolated point, so MB's
  $\delta^{5/2}$ law is generic; at an $A_{2m-1}$ onset $J - 2\pi^2 \propto \delta^{2 + 1/(2m)}$, with an exact
  coefficient.* A double zero is ten Codazzi-constrained jet equations in four variables, codimension 6 (Thom
  transversality; `test_3039` P4a–P4c, `test_355` P3).
- On every $g \in \mathcal U$, realizable or not, the chiral spinor Weitzenböck identity holds: $R$ cancels by Gauss and
  the Clifford term is the contracted Codazzi obstruction (M10 Theorem 3.1). A fold seam's 1-jet is recovered
  intrinsically, with the tight embedded $S^2\times S^1$ tube at $J = 4\pi^2$ (Theorem 4.1); the complete two-ended
  Flamm paraboloid has $J = 2\pi^2$ at every mass (Proposition 2.2); $R \ge 0$ gives 2-convexity and TT-ellipticity on
  both branches (Theorem 2.1, row 172).

### §111.5 The operator at the round odd spheres (M4; rows 40, 191)
- **Theorem 111.7 (M4).** *On $S^{2m+1}$, $\delta\mathbb M^{(n)} = \tfrac{1}{n-2}\,\delta(-G)$, so $DF^{(n)}_\gamma = DC_\gamma$
  on all of $\mathrm{Sym}^2$, factorising as MA Theorem E, and $\zeta_{TT}^{(n)}(0) = \dim SO(n+1,1)$.* At $n = 3$,
  $2{\star}DF_\gamma = \mathrm{curl}\circ(-\Delta + 2)$ is Branson's intertwiner in the conformal BGG sequence; the TT
  determinants are elementary closed forms, the Kontsevich–Vishik anomaly vanishes, and the spin-2 and spin-0 traces
  balance level by level (row 40). `test_3040`, `test_672`, `test_3045`. MA open problem 5 holds at the round sphere;
  the operator off it for odd $n \ge 5$ is the part that remains.

### §111.6 The Steiner chain, the Fisher ladder and Kubota (M3, M5, M6; rows 130, 153, 184, 194–196)
- The depressed Steiner cubic has the complete invariant pair $(I_2, \mathcal C_3)$; Noether gives sixteen translation
  laws and three Minkowski–Hsiung scaling laws; flat $E^4$ is the only base whose Steiner chain is scale-invariant
  (M3 Theorems 3.1, 4.1, 4.3; `test_623`, `test_633`, `test_661`, `test_662`).
- The conformal Fisher ladder $d^2/(d+1)$ characterises $d = 3$ three ways; the spectral cutoff's bathtub minimum is
  $\tfrac94$ at $d = 3$, rational only there, for every $d$ (S7 Proposition 6.1); the $d$-leg resistor ratio's extremum is $d^2/(d+1)$
  at equal arms, and it crosses the complete-graph tensor ladder $d^2/4$ only at $d = 3$ (§69.3) (M5 Theorems 2.1, 3.1,
  3.2, 4.1, 4.2; `test_606`, `test_651`, `test_312`, `test_659`, `test_3046`, `test_688`, `test_3093`). The price
  of one bit shared across the leaf is its energy (Proposition 34f.8, row 184).
- Kubota's projection constants in $E^4$ are exact for $q = 3, 2, 1$; a signed Kubota theorem holds on non-convex
  hypersurfaces, with its fold excesses and convexity rigidity, and the Newton-flux integrands separate the branches of
  $\mathcal U$ by sign (M6; `test_3047`).

### §111.7 The quermassintegral floors off convexity (M7; rows 118, 197)
- **Theorem 111.8 (M7 Theorem 5.1).** *With $R \ge 0$, both $W_2^3/W_0 \ge 108\pi^4$ and $W_2^4/V \ge 2592\pi^6$ hold on
  every star-shaped hypersurface of $E^4$, and $W_2^2 \ge 6\pi^2W_1$ on every embedded $S^3$.* Proposition 39.5 thus holds on
  every time-symmetric star-shaped leaf with $\rho \ge 0$.
- $SO(3)$-symmetric hypersurfaces satisfy both (M7 Theorem 2.1). Without $R \ge 0$ both fail: the Clifford plateau
  with $W_2 < 0$, a star-shaped mean-convex hyperboloid for the first, a non-star-shaped mean-convex one for both
  (Theorems 3.2, 4.1, 4.3), certified by exact Sturm sequences on rational hyperboloids (`test_3048`, `test_3049`).

### §111.8 The four-dimensional space forms (M9; rows 105, 198)
- **Theorem 111.9 (M9 Theorem 3.1).** *In $M^4(\kappa)$ with $\kappa \ne 0$, $J_\kappa$ is not stationary at the
  realizable metrics, and for $\kappa > 0$ it has no critical point anywhere on the definite branch.* Among the space
  forms, flat $E^4$ alone makes the Einstein volume stationary on its leaves (row 148).
- Every left-invariant metric on $SU(2)$ and every unimodular Lie group is classified in $M^4(\kappa)$ (Theorems 4.1,
  5.1); the eight Thurston geometries' atlas extends row 105 (Theorem 6.1); Sol is an explicit complete hypersurface of
  $H^4(-1)$, unique and extrinsically non-homogeneous, and no compact quotient of Sol immerses in any $M^4(\kappa)$
  (Theorem 6.2, Corollary 6.3); Cartan's isoparametric family has Chern–Simons invariant $-20$ (Proposition 4.4).
  `test_3038`, `test_3041`, `test_671`.

## §112. The extensions of 11–13 December: Kerr's leaf in $E^4$, the Einstein volume in every odd dimension, the leaf's Dirichlet-to-Neumann operator, conformal realizability, the Lorentzian mirror, and the odd spheres — Holds (`test_3050`–`test_3058`, `test_687`)
*Nine extensions, each with its write-up, every proof and its script in `working docs/current/further_explore_11dec26/`
(the review is its `REVIEW_20dec26.md`). Every script passes blind under `python3 -I` (72 checks), and `test_687`
recomputes four of the claims by routes of its own. Each result extends the rows named in its heading, at the status
the ledger gives them.*

### §112.1 Kerr's leaf in $E^4$ (rows 12, 80, 96, 176)
- **Proposition 112.1 (the shear form; Piece 0, Propositions 1.1, 4.1).** *In the flat oblate-spheroidal frame of
  Proposition 32.2's leaf, $h = (e_1^0 - \beta e_3^0)^2 + (e_2^0)^2 + (e_3^0)^2$ with
  $\beta = a\sin\theta\sqrt{2Mr}/\sqrt{(r^2 + a^2)\Sigma}$: a unit-determinant shear of flat space, with
  $\beta \le a/r_+ \le 1$ on the exterior. The corrugation kernel $K = \sigma h^{-1}$ is positive on all of $r > 0$, and
  on $r \ge r_+$ its eigenvalues lie in $[\varphi^{-2}\sigma, \varphi^2\sigma]$ ($\varphi$ the golden ratio) for every
  $0 \le a \le M$, the bounds reached only at the extremal horizon's equator.* The kernel never reaches the density cap
  outside the ring.
- **Theorem 112.2 (the corrugation written down; Piece 0, Theorem 4.2).** *For $0 < c < c_{\max}(a) = \lambda_-(a/r_+)^{1/2}$
  ($c_{\max} \ge \varphi^{-1}$ for every $a \le M$), the scaled flat map $c\,x_0$ is strictly short on $r \ge r_+$, and
  $h - c^2h_0$ splits into three positive rank-one primitives, so the exterior is a $C^{1,\alpha}$ corrugation of $E^4$
  ($\alpha < 1/7$, Cao–Hirsch–Inauen 2025) at every spin up to extremality.* This is Corollary 32.6's corrugation made
  explicit. For this uniformly scaled background the stretch ratio reaches 2 at $a/M \approx 0.6213$; over the
  adapted background of Proposition 32.8 (a radial map and the pure-gauge twist) the slope stays below
  $a/r_+ < 1$ at every spin below $a = M$.
- **Proposition 112.3 (both signs of the quadrupole; Piece 0, Proposition 2.2).** *Oblate exteriors ($Q < 0$, Kerr) fail
  the Gauss gate (Theorem 32.4a); prolate Hartle–Thorne exteriors ($Q > 0$) pass it and fail Codazzi at
  $O(r^{-7/2})$.* So no $C^2$ realization exists for either sign of $Q \ne 0$, and Proposition 33.4's far-leaf quadrupole
  is corrugation content in both cases. As a spacelike hypersurface of $\mathbb R^{3,1}$, Kerr's Doran leaf also fails
  Codazzi, with orthonormal components $\pm 11\sqrt M a/(2r^{7/2})$ and $\pm 11\sqrt M a/(6r^{7/2})$.
- **Theorem 112.4 (the content at $O(a^2)$; Piece 0, Theorem 3.2).** *After [R3]'s $O(a)$ gauge, the $O(a^2)$
  perturbation splits in closed form as $2\zeta_2\delta + \mathcal L_{X_2}\delta + h_2^{TT}$, with a harmonic resonance
  $\ln(r/r_0)$ term carried by $T_{\rm harm} = \mathcal K(X_{\rm harm})$ (scalar curvature and Cotton–York tensor zero,
  Ricci tensor not), and its Cotton–York tensor is purely axial and independent of $r_0$.* (`test_3050`.)

### §112.2 The Einstein volume in every odd dimension (rows 148, 174, 186, 191)
- **Theorem 112.5 (Piece 1, Theorems 2.1–5.1, Proposition 4.2).** *For $J^{(n)}$ on $\Sigma^{2m+1}$: the first
  variation holds off-shell on all of $\mathrm{Met}(\Sigma^{2m+1})$ (MB Theorem 5.19 at $n = 3$); at the round sphere the
  TT Hessian has $\mathrm{Tr}_\zeta = 0$, and on $S^5$*
  $$\ln\det{}_\zeta\big(-Q^{(5)}_{TT}\big) = -\frac{9\zeta(5)}{4\pi^4} + \frac{9\zeta(3)}{2\pi^2} - 90\ln2 - 21\ln3 - 21\ln\pi;$$
  *the normal-variation square holds with a cubic Gauss-defect remainder $O(\lVert\mathcal G\rVert\lVert F^{(n)}\rVert^2)$
  (M8 Theorem 5.1 at $n = 3$); the power-weighted Lovelock flows' isotropic exponent equals the Gauss-curvature-flow
  exponent only at $n = 3$; and the Lovelock–Skyrme Bogomol'nyi bound is saturated only by round spheres (M1 Theorem 6.1
  at $n = 3$).* An advance on MA's problem 5, row 191's open part. (`test_3051`.)

### §112.3 The curved Calabi–BGG complex, and the leaf's Dirichlet-to-Neumann operator (rows 23, 35, 185, 188; §66.3)
- **Theorem 112.6 (M4's problem 3; Piece 2, Theorems 1.1–2.1).** *At every strictly convex realizable metric the
  curved Calabi–BGG complex is exact, with a Gauss-map pullback to $(S^3, \gamma)$, and
  $\zeta_{\mathcal S(g_0)}(0) = 10$ across the convex cone (Kontsevich–Vishik's odd class): row 23's round value holds at
  every convex leaf, and $\binom{n+2}{2}$ in every odd dimension.*
- **Theorem 112.7 (the leaf's Dirichlet-to-Neumann operator; three in four; Piece 2, Theorem 3.1).** *For a closed
  hypersurface $\Sigma^n \subset E^{n+1}$ let $\mathcal B_\Sigma = \tfrac12(\Lambda_{\rm in} + \Lambda_{\rm out})$, the
  half-sum of the ambient Dirichlet-to-Neumann maps; the trace of a free field of $E^{n+1}$ on $\Sigma$ has precision
  $2\mathcal B_\Sigma$, and on the round leaf this is §66.3's one-leaf marginal, precision $2\sigma a^2 B$. Its interior–exterior jump has symbol $\xi^{\mathsf T}T_1(K)\xi/2\lvert\xi\rvert^2$, MA's TT
  characteristics, and the first heat coefficient of $\mathcal B_\Sigma^2$ is*
  $$\frac{n - 3}{(4\pi)^{n/2}}\int_\Sigma\Big[\frac{\lvert K^{\rm tf}\rvert^2}{4(n + 2)} - \frac{R}{12n}\Big]\,dV.$$
  *It vanishes for every shape only at $n = 3$: on every closed leaf of $E^4$ the trace of the ambient free field has the
  conformal Laplacian's first heat coefficient, and the leaf's extrinsic shape enters nowhere.* On the round $S^3$ this
  is §66.3's $B^2 = -\Delta + 1 = -\Delta + R/6$; off it, intrinsic and extrinsic curvature cancel together, a fact of
  three dimensions in four beside S6's §5. (`test_3052` P3–P4; `test_687` P2 recomputes it on ten cylinders
  $S^p \times \mathbb R^{n-p}$ from Debye's expansions of $I_\nu$ and $K_\nu$.)
- **Theorem 112.7a (the half-sum in every dimension and in a curved ambient; S7, Theorems 3.3–3.4).** *The kernel of
  $\mathcal B_\Sigma^{-1}$ is twice the ambient Green function (the jump relation: $\Lambda_{\rm in} + \Lambda_{\rm out}$ inverts the
  single layer), which in flat $E^{n+1}$ has no logarithm on the diagonal, so $\mathrm{res}\,\mathcal B_\Sigma^{-1} = 0$ and
  $\mathrm{Tr}\,e^{-t\mathcal B_\Sigma^2}$ has no $t^{-1/2}$ term, for every $n \ge 2$ and every shape; for odd $n$ that is the
  curvature term of order $(n - 1)/2$, the first only at $n = 3$. For a closed hypersurface of a closed four-manifold with
  operator $-\Delta + V$, the $t^{-1/2}$ coefficient is*
  $$\frac1{8\pi^{3/2}}\int_\Sigma\Big(\frac{\bar R}6 - V\Big)dV,$$
  *from the $\tfrac12(V - \bar R/6)\ln r$ term of Hadamard's parametrix: it does not see how $\Sigma$ is bent, and it vanishes
  for the conformal Laplacian.* Theorem 112.7 is its $n = 3$ flat case read through the symbol. (`s7_checks.py` P1, C1,
  five exact cases; `test_697` P4–P5, C1–C2.)

### §112.4 Conformal realizability and chiral balance (rows 22, 36, 147, 150, 151)
- **Theorem 112.8 (Piece 3, Theorems 1.1–2.1).** *$\mathbb M(e^{2u}g) = e^{-2u}\mathbb M_u(g)$ and
  $\tilde K(e^{2u}g) = e^u K_u(g)$ reduce conformal immersibility of any curved $(\Sigma^3, g)$ in $E^4$ to one
  third-order scalar equation, whose symbol has six projective characteristics, two real and four complex, on both
  branches* (MB Theorem 5.17, on every curved three-manifold).
- **Theorem 112.9 (chiral balance; Piece 3, Theorems 3.1–3.2).** *At the critical scaling $u = \sqrt\varepsilon f$ for
  $\gamma + \varepsilon h$, conformal immersibility is the prescribed-Cotton equation
  $\mathrm{Cod}_\gamma(S_f) = DC_\gamma(h)$, equivalently $h^{TT} = (df\otimes df)^{TT}$; and for every $f$ on $S^3$,*
  $$\int_{S^3}\langle df\otimes df, DY_\gamma(df\otimes df)\rangle\,dV = 0, \qquad
  CS_{\rm Pont}(\gamma + t^2h) = -2 - \frac{t^4}{8\pi^2}\int_{S^3}\langle h, DY_\gamma h\rangle\,dV + O(t^6).$$
  *So every chirally imbalanced TT mode is out of reach of a conformal factor:* the infinitesimal mechanism of row 150,
  since a left-invariant perturbation is purely single-chiral ($DY_\gamma h = 12h$). Row 36's global question is as the
  ledger states it. (`test_3053`.)

### §112.5 The Lorentzian mirror (rows 105, 189, 193, 198)
- **Theorem 112.10 (Piece 4, Proposition 1.1, Theorems 2.1–3.1).** *In $\mathrm{dS}_4$, $\mathbb R^{3,1}$ and
  $\mathrm{AdS}_4$ the spacelike Gauss gate is $\det(+G) > 0$, the complement of the Euclidean one, so the two gates
  partition the generic metrics. The Euclidean chiral connections and their Lorentzian twins are one holomorphic
  $\mathfrak{sl}(2, \mathbb C)$ Chern–Simons functional (Ashtekar's $\beta = i$); the flow $\partial_t g = +\tilde K_0^L$
  is forward parabolic; the closed hyperbolic TT Hessian is $-\tfrac1{16}\langle h, (-\Delta - 3)(-\Delta - 2)h\rangle \le 0$
  with kernel Mess's deformations; and the Lorentzian Witten–Sen–Codazzi spinor identity holds.*
- **Theorem 112.11 (Piece 4, Theorems 4.1–4.2, Corollary 4.3).** *A left-invariant metric on $SU(2)$ immerses as a
  spacelike hypersurface of a Lorentzian space form only if it is round. Sol embeds explicitly and globally in
  $\mathrm{AdS}_4(-1) \subset \mathbb R^{3,2}$,*
  $$X^L = \Big(\tfrac{e^z}{\sqrt2}\cosh\sqrt2u,\ \tfrac{e^z}{\sqrt2}\sinh\sqrt2u,\ \tfrac{e^{-z}}{\sqrt2}\cosh\sqrt2v,\
  \tfrac{e^{-z}}{\sqrt2}\sinh\sqrt2v,\ \sqrt2\sinh z\Big),$$
  *with shape operator $\mathrm{diag}(\sqrt2e^{-z}, -\sqrt2e^z, 0)$ and $\lvert K\rvert^2 = 4\cosh2z$, so no compact quotient
  of Sol immerses in any Lorentzian space form; and Nil and the $O(2)$-symmetric $\widetilde{SL}_2(\mathbb R)$ immerse in
  none of the six four-dimensional space forms.* (`test_3054`; `test_687` P3 for Sol.)

### §112.6 Darboux–Egorov in every dimension (rows 36, 147, 151, 192)
- **Theorem 112.12 (Piece 5, Theorems 1.1–4.1).** *For a Codazzi tensor with distinct eigenvalues in every dimension
  $n \ge 3$: the flat metric $P(L) = p'(L)$ has alternating signature $(\lceil n/2\rceil, \lfloor n/2\rfloor)$ and the
  Pythagorean law $\sum(-1)^{n-i}h_i^2 = 0$ holds; the closed-Lamé system has rank $n - 2$ with a universal Lagrange
  syzygy; the single quadratic companion $S_2(L)$ of M2 is a Codazzi companion only at $n = 3$; a closed manifold with
  finite fundamental group carries no everywhere-distinct solution (the cover is $T^n$, of degree at most $2^n$); and the
  pair $(\eta^{-1}, g^{-1})$ is a Dubrovin flat pencil only for constant eigenvalues.* (`test_3055`.)

### §112.7 Kubota and the quermassintegral floors in every dimension (rows 196, 197)
- **Theorem 112.13 (Piece 6, Theorems 1.1–4.1).** *M6's signed non-convex Kubota formulas, fold excess
  $2\binom{n-1}{r}\omega_{n-1}$ and branch-sign parity hold in every $E^{n+1}$, by a generating-function Newton–Schur
  identity. On the smoothed $SO(p)\times SO(q)$ hyperboloids $m$-convexity interpolates linearly with a strictly increasing
  waist ladder, and strictly star-shaped $(n - 2)$-convex hypersurfaces break the top-pair inequality
  $\widetilde W_{n-1}^2 \ge \widetilde W_{n-2}\widetilde W_n$ in $E^4$ to $E^8$:* Guan–Li's and Li–Li's
  $(n - 1)$-convexity is sharp. M7's problem 1 is as row 197 states it. (`test_3056`.)

### §112.8 Witten spinors on asymptotically flat leaves, and Grassmannian Skyrmions (rows 140, 174, 190, 193)
- **Theorem 112.14 (M10's problem 2; Piece 7, Theorems 2.1–3.1).** *On an asymptotically Schwarzschild spin exterior
  with $R \ge 0$ the chiral boundary-mass identity gives $4\pi(m_{\rm ADM} - 2c^2)$; on the Flamm leaf the parallel spinor
  $\psi_{\rm par}$ is exact at every finite $r$ and absorbs all of the ADM mass; the chiral curvature is the Codazzi
  defect, and the Flamm defect identity splits Brill–Witten's quadratic mass from $\lVert DF(h^{TT})\rVert^2$.*
- **Theorem 112.15 (Piece 7, Theorems 4.1–5.1).** *M1's Gauss-map Skyrme bound holds in every codimension: the
  Grassmannian Skyrme–Gauss–Ricci identity, Böttcher–Wenzel's bound $\sigma_2(D) \ge \lvert G\rvert^2$ with curved normal
  bundle, a Bogomol'nyi bound with homothetic rigidity, and the BPS spectrum $S^3 \subset E^4$,
  $S^2\times S^1 \subset E^5$, $T^3 \subset E^6$.* (`test_3057`.)

### §112.9 The odd spheres: mutual information and the Eisenstein tower (rows 130, 164, 165, 166)
- **Theorem 112.16 (Piece 8, Theorems 1.1–4.1).** *What two round spheres share (§86) extends to every odd sphere
  $S^{2m+1} \subset E^{2m+2}$: an exact $(m + 2)$-term expansion, the one-sphere entropy with Giombi–Klebanov's
  alternating sign, the Casimir energies $\tfrac1{240}$, $-\tfrac{31}{60480}$, $\tfrac{289}{3628800}$,
  $-\tfrac{317}{22809600}$ for $S^3$ to $S^9$, a weight-$(2j + 2)$ Eisenstein duality tower with closed-form remainders,
  completed-Mellin symmetry and Ramanujan's formulas for every $\zeta(2j + 1)$ (row 164 at $j = 1$). The curved
  $\tau^{-(d-2)}$ pole of the cylinder's mutual information carries $(3 - d)\int R$, so it vanishes on every closed
  three-manifold, as Theorem 112.7's coefficient does on every leaf.* (`test_3058`; `test_687` P4 for the Casimir
  energies and the $S^9$ coefficient.)

---

# Part 15 — Gauge fields and matter

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 7 | $\bar\theta = 0$ | derived | the positive $E^4$ measure (Vafa–Witten premise) |
| 8 | a fundamental axion (elementary $aF\tilde F$ coupling) | forbidden | the coupling is odd under the reflection, so a phase; the positive measure excludes it |
| 9 | a pseudoscalar coupled to $F\tilde F$ through a chiral fermion sector's anomaly | allowed | the fermion determinant's phase after bosonisation (Fujikawa; Wess–Zumino) |
| 10 | isotropic birefringence $\beta = 0$ from the base and the Standard Model | derived | #8 |
| 20 | generations | open | five gates (§48), the fifth: the OS reflection kernel along the advance has rank one per mode, so profiles along the advance cannot multiply species; the triality route closed (row 43, §98) |
| 21 | Maxwell and gravitoelectromagnetism on the advancing leaf: $F = d\sigma\wedge E + B$ (electricity turns under OS, magnetism does not); light has no clock; two real helicities in balance, lowest $2/a$; monopole and NUT excluded together; neutral universe; lift and slip as the potentials, $\mathbf B_g$ the vorticity exactly; the spin-1 to spin-2 multipole ladder; the Hopf clasp | derived | the split; Hodge scaling; $\star^2 = 1$; Peter–Weyl curl spectrum; threading form; closed-leaf topology |
| 42 | the Standard Model fibre algebra on $(\Sigma^3 \subset E^4)$: $U(2)$ from the Hopf structure, $U(3)$ two ways, the 16-plet with anomalies cancelling, the $\mathbb Z_6$ quotient, one Higgs doublet, quaternion Yukawas | the algebra derived; the identification a lead (unsoldered internal bundle) | quaternions; Pati–Salam; $O(6)\cap Sp(6) = U(3)$ |
| 43 | triality on $T\oplus T^*E^4$ relates one generation, its mirror and a vector | derived | space $\times$ internal: matter, mirror matter, a vector (§98) |
| 48 | the minimally coupled scalar's full action per unit advance on the de Sitter stack | open | — |
| 49 | the size of the baryon asymmetry | open; its sign derived (Prop 4b.6, Prop 38.3) | — |
| 50 | the gauge couplings at the cutoff, $\alpha_s$ among them | hosted (measured, §97); the charges and their ratios derived (row 42) | two-loop running |
| 51 | the curvature correction to the fermion Jacobian: $E = E_{\rm TF} - \tfrac5{48}\int R\rho$ (§42.3) | derived | the exact shell sums (row 32) |
| 60 | the Yang–Mills gap on a large walled leaf stays at $\Lambda_{\rm QCD}$, at the wall's actual coupling | open; finite, reflection positive, unique vacuum and a gap on every leaf derived | the Hurwitz lattice (§109.4); Osterwalder–Seiler |
| 120 | the closed leaf's gauge gap $2/a$; no flat connections | derived | Hodge spectrum on $S^3$ |
| 121 | the density cap $\rho < \sigma$ from the kernel; the instanton floor | derived | the kernel's positivity |
| 127 | the gauge bosons leave $G$ unchanged | derived | — |
| 129 | the cosmological constant reduced: the reflection leaf's well is the coefficient-one de Sitter vacuum energy, $w = -1$, $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$ | derived as a reduction | — |
| 132 | Yang–Mills on every walled leaf: finite, reflection positive, a unique vacuum and a gap | derived | the Hurwitz lattice with Celmaster's triangle action (§109.4); Osterwalder–Seiler's site reflection; the transfer matrix (Lüscher) |
| 144 | the charge sum $N_cy_Q + y_L = 0$ from neutrality and the admitted sectors | derived | the weak step's charge; Remark 40.2a; Prop 40.2; $\mathrm{tr}(B-L) = 0$ |
| 61 | the Higgs quartic at the wall; the wall's vacuum energy through $\mathrm{Str}\,M^2$ and $\mathrm{Str}\,M^4$ | hosted (measured, §97); the Hurwitz lattice's matching moves it by $6.8\times10^{-4}$ | two-loop running |
| 161 | the neutrino oscillation phase is the advance's share of the four-speed budget: $-m\tau + Et = pL$, $\Delta\phi = -\Delta m^2L/2E$; in a static field $\frac{\Delta m^2}{2E_\infty}\int F\,dr$ | derived | §2's budget; §83's focusing |
| 162 | QED on the walled leaf: a sharp cut gives the photon a mass of order $e\Lambda$, so §74.2's lattice is the wall for abelian fields too; tree amplitudes, the optical theorem, $g - 2$ and the Lamb shift unchanged to $O(m^2/\Lambda^2)$ | derived | the Ward identity at one loop; §74.2 |
| 163 | the wall for interacting hosted fields is the Hurwitz lattice ($\mathbb H$'s integers, $D_4$, point group $W(F_4)$) at $1/\Lambda$, the corrugation kept continuous: its symmetry forbids every anisotropic operator through dimension 6, so loops induce no species-dependent speed of light and the first Lorentz violation is $O((E/\Lambda)^4)$; a lattice on the leaf alone shifts $c$ by $O(\alpha)$ (Collins, Perez, Sudarsky, Urrutia and Vucetich 2004), and the hypercubic lattice's dimension-6 terms exceed the cosmic-ray bounds; with the advance along a Hurwitz unit its scalars and gauge fields are reflection positive, and so is the overlap Dirac fermion on its 24 units for $0 < M_0 < 0.58852587$, free and in every reflection-symmetric background tried | derived; open: positivity after the gauge average (the overlap's kernel is not of finite range) | the invariant tensors of $W(F_4)$ (characters, Molien); the 24-cell a 5-design; Osterwalder–Seiler's site reflection; Celmaster's triangle action; Wilson's term lifts its 71 doublers; Neuberger's overlap |

## §40. Gauge fields on the leaf

**§40.1 The conformal frame.** [E4] Pure Yang–Mills is classically conformal. §4a.2c's weight
makes the stack a round $S^4$ with the reflection leaf as its equator, so Yang–Mills on the stack
is Yang–Mills on $S^4$.

**§40.2 Levels along the advance.** [E4] Between leaves,
$\Delta k = \frac1{8\pi^2}\int\mathrm{Tr}\,F\wedge F = CS(\sigma_2) - CS(\sigma_1)$. A BPST instanton
steps $CS$ by $+1$ and an anti-instanton by $-1$; the advance does not choose the sign. The
instanton is a real $E^4$ configuration, and [OS] its tunnelling reading comes through the
reconstruction. `test_274`.

**Proposition 40.1 (the closed leaf's gauge gap).** [E4] On $S^3(a)$, $b_1 = 0$ and transverse
1-forms have Hodge eigenvalues $(n+1)^2/a^2$, $n \ge 1$: the rough part plus
$\mathrm{Ric} = 2/a^2$. [OS] The lowest transverse frequency is
$$\Delta_{\rm YM} = 2/a,$$
and the longitudinal $\ell = 1$ mode is pure gauge, so a closed universe has no gauge zero modes.
*Scope:* this is an infrared gap at the inverse cosmic radius; the hadronic gap is QCD's, and on the walled leaf
§74's (ledger row 60). `test_274`.

**Proposition 40.2 (what the topology admits).** [E4]
- $\pi_1(S^3) = 0$: no flat connections and no Aharonov–Bohm phases.
- $H^2(S^3;\mathbb Z) = 0$: every U(1) bundle is trivial and every closed surface bounds, so **the
  net monopole charge on a leaf is zero**. The same holds for gravitomagnetic (NUT) charge,
  which would need the advance to be periodic.
- $\pi_3(SU(2)) = \mathbb Z$: every instanton sector is admitted; the Maurer–Cartan connection
  $U^{-1}dU$ has $F = 0$ and $CS = \pm1$.

`test_277`.

**Remark 40.2a (a closed leaf carries no net charge).** [E4] The leaf is closed (§14 excludes the open
case), so the Gauss constraint $\nabla\cdot\mathbf E = \rho$ integrates to $\oint_{S^3}\rho\,dV = 0$
by the divergence theorem: the net electric charge on a leaf is zero, and every physical state is
a global colour singlet. This is global neutrality, not confinement, which is local and stays
hosted. It is the same kind of statement as the missing mass dipole (`test_271`): a closed
leaf forbids one harmonic of the source, $\ell = 0$ for charge, $\ell = 1$ for mass. [OS] So KS
predicts an electrically neutral universe, a consequence of §37's first row.

**Proposition 40.3 (the caps from the kernel).** [E4/OS] *Proposition 34k.1's kernel
$K = \sigma\delta + T$ must stay positive for the corrugation measure to exist. Read as in
`test_259` ($T_{\tau\tau} = -\rho$), the advance stiffness is $\sigma - \rho$ and the leaf
stiffnesses are $\sigma + t_i$ for the principal stresses, so*
$$\rho < \sigma, \qquad -t_i < \sigma .$$
*The cap is one-sided: positive pressure is not capped. Beyond it $\det K < 0$, and the metric of
Proposition 34k.1 does not exist.*
- For a gauge field, $(E^2+B^2)/2 < \sigma$, and the magnetic tension $B^2/2 < \sigma$.
- For a viscous stress $p\,\delta - 2\eta s$, the shear is capped, $2\eta s_{\max} < \sigma + p$.
  After OS, with the strain bounded, vorticity grows at most exponentially, so no finite-time
  singular flow is carried by a leaf. The caps are Planck-scale; how a flow approaches them is ledger
  row 66.
- The cap acts on the total stress, so it covers every field on the leaf with no second
  regulator, and it does not move $G$ at first order; the medium shifts it at second order, by
  $-(\rho + p)^2/8\sigma^2$ (Corollary 34k.2).
- The measure needs the kernel positive on the walled modes (Theorem 34k.10); pointwise positivity is sufficient, and
  for configurations smooth on $\ell$ the two agree. For spherical dust the walled form stays positive until a sphere of
  radius about $4.5\pi\ell$ is trapped (§76.1, `test_703`).

`test_284`, `test_294` P1–P2.

**Proposition 40.4 (the instanton floor).** [E4/OS] *A self-dual instanton has zero classical
stress, and at one loop its isotropic anomalous stress $dI$, with $d = b/128\pi^2 > 0$, stiffens
the kernel: $\rho_{\rm anom} = -dI$, and every stiffness rises by $dI$. So the instanton itself
never reaches the cap. The fluctuations about it, at its own size $\rho$, carry about one quantum
$1/\rho$ over that region, and the cap gives*
$$\rho_{\min} \;=\; \frac{(16\pi^2c)^{1/4}}{\Lambda} \;\approx\; \frac{2.5\text{–}3.5}{\Lambda} \;\approx\; 0.6\text{–}0.8\,\ell_p,$$
*with $c$ set by the localisation and no leaf radius in it.* `test_273` P1, `test_285`,
`test_294` P3. The anomaly's trace in Minkowski form has the opposite sign; put into the $E^4$
kernel it would soften rather than stiffen, which is the wrong reading. The floor fits Remark
34j.10: a region at ceiling density larger than one cutoff length has already turned the leaf edge-on, a horizon.

**Proposition 40.5 (strong CP, and weak CP).** [E4]
$Q = \frac1{8\pi^2}\int\mathrm{Tr}\,F\wedge F = CS(\sigma_2) - CS(\sigma_1)$ is a boundary
term along the advance, odd under the reflection, and the weight $e^{i\theta Q}$ is a phase.
- The $E^4$ measure of the vector-like QCD sector is real and positive in every winding sector at
  $\bar\theta = 0$, Vafa and Witten's premise. So *the positive QCD measure fixes
  $\bar\theta = \theta - \arg\det(M_uM_d) = 0$.* No axion is needed, and QCD contributes nothing
  to the neutron's electric dipole moment. ($\theta = \pi$ is real but not positive.)
- The positivity doing the work is the measure's: an advance boundary term is a phase on each leaf's states and
  cancels in $\langle\Theta F, F\rangle$, so reflection positivity alone is blind to it.
- **No fundamental axion.** A fundamental pseudoscalar $a$ coupled to photons or gluons enters the $E^4$ action
  as $\tfrac{i}{4}g_{a\gamma\gamma}\int a\,\epsilon_{\mu\nu\rho\sigma}F_{\mu\nu}F_{\rho\sigma}$. A real bosonic field is even under the
  reflection, $(\Theta a)(x) = a(\theta x)$ (with a minus sign its free two-point function would give
  $\langle\Theta F, F\rangle < 0$), while $\epsilon FF$ is odd, as $Q$ is. So the coupling is a phase, and the positive
  measure that fixes $\bar\theta = 0$ excludes it in the same way. A pseudoscalar whose coupling to $\mathrm{Tr}\,F\wedge F$
  comes from a chiral fermion sector is allowed: that coupling is the fermion determinant's phase after
  bosonisation (Fujikawa; Wess–Zumino), which the chiral sector already carries. $\pi^0 \to \gamma\gamma$ is the
  standard case, and the invisible axions of KSVZ and DFSZ, whose couplings come only through that anomaly, are of
  this kind.
- **Weak CP survives.** The CKM phase sits in the relative rotation of the up and down mass
  bases, which has unit determinant and never enters $\det M$. For three generations
  $\det[M_uM_u^\dagger, M_dM_d^\dagger]$ is purely imaginary and proportional to the Jarlskog
  invariant. The chiral electroweak sector gives the $E^4$ fermion determinant a phase of its
  own, already in $E^4$; that phase is parity violation, and it does not depend on the QCD
  winding.

`test_294` P4.

**§40.6 Electroweak: the frame group.** [E4] By Theorem 38.1 both chiral halves of the leaf's
frame connection are flat on every leaf, so neither carries field strength and neither is the
$W$ field. The weak gauge field is the Standard Model's. What the geometry supplies is where it
sits: one half of a real frame group (Remark 38.6), picked out by the advance, with the other half
its OS image (Proposition 38.3). That real split is what the graviweak line (Nesti and Percacci,
arXiv 0706.3307) needs. The leaf's own isometries are not the electroweak group: they move
points rather than internal labels, and a $U(2)$-invariant hypersurface of $E^4$ is round.

*The Higgs identification (ledger row 42's lead).* The Higgs sector's custodial symmetry is
$SO(4) = SU(2)_L\times SU(2)_R$ acting on the doublet as a vector of $\mathbb R^4$, broken to
$SO(3)$ by the vacuum direction, a point of $S^3$. KS breaks $E^4$'s $SO(4)$ to the leaf's
$SO(3)$ by the normal, in the same pattern. If the Higgs direction is an $E^4$ direction,
custodial symmetry, and with it $\rho = 1$ at tree level, is the leaf's rotation group. As it
stands this is a matching pattern.

**The fibre algebra.** [M; the algebra derived, its identification a lead (ledger row 42)] The Standard Model's group and one generation's representations can be
built from the structure $(\Sigma^3 \subset E^4)$ alone. Write $E^4 = \mathbb H$, with $\mathrm{Spin}(4) = SU(2)_L\times SU(2)_R$ acting on
vectors by $q \mapsto p_Lq\bar p_R$ and on the two Weyl spinors by left multiplication.
- *Electroweak.* The Hopf fibration picks the complex structure $R_i(q) = qi$ from $\mathfrak{su}(2)_R$. Its centraliser in
  $\mathfrak{so}(4)$ is four-dimensional, $\mathfrak{su}(2)_L\oplus\mathfrak u(1)_R$, and in $SO(4)$ it is $(SU(2)_L\times U(1)_R)/\mathbb Z_2 \cong U(2)$. Fixing the
  normal $\nu = 1$ leaves one generator, $L_i - R_i$, the vector-like $Q = T_{3L} + T_{3R}$, and breaks three.
- *Colour and $B - L$.* Two routes give $U(3) \cong (SU(3)\times U(1))/\mathbb Z_3$: the subgroup of $SU(4)$ keeping the split
  $\mathbb C^4 = \mathbb C^3_{\rm leaf}\oplus\mathbb C_{\rm advance}$, whose traceless $U(1)$ is $B - L = \mathrm{diag}(\tfrac13, \tfrac13, \tfrac13, -1)$ (Pati–Salam); and
  $O(6)\cap Sp(6, \mathbb R) = U(3)$ on a node's phase space $T^*_x\Sigma \cong \mathbb R^6$, with $\mathbb C^3$ at $B - L = \tfrac13$ and $\det^{-1}$ at $-1$.
- *One generation.* On $(S_L\oplus S_R)\otimes(\mathbb C^3\oplus\det^{-1})$, sixteen complex dimensions, $Y = 2T_{3R} + (B - L)$ gives
  $Q_L(\mathbf 3, \mathbf 2, \tfrac13)$, $u_R(\mathbf 3, \mathbf 1, \tfrac43)$, $d_R(\mathbf 3, \mathbf 1, -\tfrac23)$, $L_L(\mathbf 1, \mathbf 2, -1)$, $\nu_R(\mathbf 1, \mathbf 1, 0)$,
  $e_R(\mathbf 1, \mathbf 1, -2)$, with $Q = T_{3L} + Y/2$, no exotic states, and every gauge and gravitational anomaly
  cancelling. The group acting faithfully on it and on the Higgs is $(SU(3)\times SU(2)\times U(1)_Y)/\mathbb Z_6$.
- *One Higgs doublet.* $\mathbb H$ with the Hopf complex structure is one complex doublet, not a bi-doublet, and the
  quaternion product $\bar H\psi_L = (\bar\phi_0u + \bar\phi_1d) + j(\phi_0d - \phi_1u)$ gives both Yukawa contractions, $H^\dagger\psi_L$ and
  $\tilde H^\dagger\psi_L$, at once.

All of this is checked (`test_631` P6). It is an exact model of the internal fibre and its representations. To
carry Yang–Mills curvature while the leaf's own frame connections are flat (Theorem 38.1), and for a left-handed
fermion to carry spin and isospin both, the fibre has to be an unsoldered internal bundle commuting with the
spacetime $\mathrm{Spin}(4)$ (Coleman–Mandula; the algebraic-spinor and graviweak separation of Nesti and Percacci). That nature's internal
bundle is this one is the lead of ledger row 42.

*See also §48, §66, §67.*

---

## §40a. Maxwell and gravitoelectromagnetism on the advancing leaf — Holds (`test_630`; `test_300`, `test_276`, `test_277`, `test_302`, `test_303`, `test_310`, `test_320`)

Electricity, magnetism and their gravitational counterparts are one split of a 2-form along the leaf and the
advance. This section collects every route. Labels: [E4], [OS], [M].

**§40a.1 The split.** [E4] Along the leaf $\Sigma^3$ and the advance $d\sigma$ every 2-form is
$$F = d\sigma\wedge E + B, \qquad E \in \Lambda^1(\Sigma), \quad B \in \Lambda^2(\Sigma).$$
- *Magnetism is in the leaf.* $B$ has no advance index. In three dimensions, and only there, a 2-form is a vector,
  $\mathbf B = \star_3B = \nabla\times\mathbf A$ ($\binom n2 = n$ iff $n = 3$, §39.3).
- *Electricity is the bridge.* $E_a = F_{\sigma a}$ has one index along the advance and one in the leaf.
- *The equations.* $dF = 0$ and $d\star F = 0$ are exactly $\nabla\cdot\mathbf B = 0$, $\partial_\sigma\mathbf B = \nabla\times\mathbf E$,
  $\nabla\cdot\mathbf E = 0$, $\partial_\sigma\mathbf E = \nabla\times\mathbf B$ (`test_630` P1).
- [E4 → OS] *The quarter turn* (§46). With $\sigma = it$ the advance index turns and the leaf indices do not:
  $\mathbf E_E = i\mathbf E$, $\mathbf B$ unchanged. The system becomes vacuum Maxwell, $\partial_t\mathbf B = -\nabla\times\mathbf E$,
  $\partial_t\mathbf E = \nabla\times\mathbf B$, and the one positive $E^4$ density $\tfrac12(E_E^2 + B^2)$ becomes $\tfrac12(B^2 - E^2)$,
  minus Maxwell's Lagrangian, while the energy $T_{00} = \tfrac12(E^2 + B^2)$ stays positive (`test_630` P2).
  Electricity is the half of $F$ that turns, and magnetism is the half that does not.

**§40a.2 Light has no clock.** [E4 → OS] Routes:
1. *Scale blindness.* Under $g \to \Omega^2g$ the Hodge star on $k$-forms in $n$ dimensions scales as $\Omega^{n-2k}$. It is
   blind to scale only on 2-forms in four dimensions. The leaves differ only by scale, so Maxwell's measure cannot
   tell one leaf from the next, and the budget's share along the advance is $u_w = m/E = 0$ (Corollary 2.5;
   `test_300` P1–P2).
2. *The modes.* On the cylinder $\mathbb R\times S^3$, conformal to $E^4$, each mode falls off along the advance at
   exactly its curl eigenvalue and continues to $E = \lvert p\rvert$ (`test_300` P3).
3. *The contrast.* A Proca mass term picks up $e^{2\sigma}$ and sees the advance; the Maxwell density does not
   (`test_300` P4).

**§40a.3 Two real helicities.** [E4] On 2-forms in $E^4$, $\star^2 = +1$, so the self-dual and anti-self-dual parts
$\mathbf F^\pm = \mathbf E \pm \mathbf B$ are real ($\star F = \pm F$ iff $\mathbf B = \pm\mathbf E$). They obey two first-order systems,
$$\partial_\sigma\mathbf F^\pm = \pm\nabla\times\mathbf F^\pm, \qquad \nabla\cdot\mathbf F^\pm = 0,$$
built on the two real halves $\mathfrak{su}(2)_+\oplus\mathfrak{su}(2)_-$ of $\mathfrak{so}(4)$ (§38) (`test_630` P1; `test_300` P5). On the
leaf $S^3(a)$ the coexact 1-forms satisfy $\mathrm{curl}^2 = \Delta_{\rm Hodge} = \nabla^*\nabla + 2/a^2$; the curl's eigenvalues are
$\pm m/a$, $m \ge 2$, each with multiplicity $m^2 - 1$ (`test_630` P3). So:
- [OS] each Euclidean mode $e^{\mp m\sigma/a}$ turns into a circularly polarised wave at $\omega = m/a$, and the two
  helicities are in balance at every level;
- the lowest frequency is $2/a$, Proposition 40.1's gap, carried by the $3 + 3$ Killing forms (left- and right-invariant);
- the total multiplicity is $2(m^2 - 1) = 2\lambda_m$, twice the leaf's slope eigenvalue (§49).

**§40a.4 What a closed leaf admits.** [E4]
- No gauge zero modes, and the gap $\Delta_{\rm YM} = 2/a$ (Proposition 40.1; `test_274`).
- No flat connections or Aharonov–Bohm phases ($\pi_1(S^3) = 0$), and no net magnetic monopole and no
  gravitomagnetic NUT charge ($H^2(S^3;\mathbb Z) = 0$), excluded together (Proposition 40.2; `test_277`).
- No net electric charge: the Gauss constraint integrates to $\oint_{S^3}\rho\,dV = 0$, so the universe is neutral and
  every state is a global colour singlet (Remark 40.2a; `test_302`).
- The caps: $(E^2 + B^2)/2 < \sigma$ and $B^2/2 < \sigma$ (Proposition 40.3). [OS] The tension continued is Born–Infeld's
  Lagrangian, real only below the wall, so Condition 18.1 is Born–Infeld's maximal field (Remark 5.5).
- No fundamental axion; an anomaly-induced pseudoscalar coupling is allowed (Proposition 40.5).

**§40a.5 The gauge bosons leave $G$ alone.** [E4/OS] The multiplicity $2\lambda_m$ under the one wall cancels the
curvature shift, so the photon and all twelve gauge bosons give no Einstein–Hilbert rung (§49; `test_303` P3).

**§40a.6 Gravitoelectromagnetism: the lift and the slip as potentials.** [E4] In the threading form
$$ds^2 = e^{2(\sigma + \zeta)}\big[(d\sigma + A_adx^a)^2 + \gamma_{ab}dx^adx^b\big]$$
the stack's own connection is $(-\zeta, A_a)$, and its field strength splits the same way (§42.4; `test_276` P1):
$$\mathbf E_g = -\nabla\zeta - \partial_\sigma\mathbf A, \qquad \mathbf B_g = \nabla\times\mathbf A.$$
- *Gravitoelectric.* The lift is the scalar potential: the clock rate after OS (Proposition 25.7), inside matter the
  tilt times the focusing of radial light, GR's lapse (§83.3). It is the half with an advance index, the half OS turns,
  and the field conjugate to $s$ in §54.7.
- *Gravitomagnetic.* The slip is the vector potential, the velocity after OS (Remark 25.8). Where nothing depends on the
  advance, the unit field along it has $u_\flat = e^{\sigma + \zeta}(d\sigma + A)$ and
  $$u_\flat\wedge du_\flat = e^{2(\sigma + \zeta)}\,(d\sigma + A)\wedge F_{\rm mag}$$
  exactly, so the congruence is twist-free iff $\mathbf B_g = 0$, and $\mathbf B_g$ is its vorticity (`test_630` P4; `test_276` P2).
  [OS] Half its curl is Lense–Thirring frame dragging, tested by Gravity Probe B and LAGEOS–LARES (§84.2; `test_320`).
- *The same exclusions.* $H^2(S^3;\mathbb Z) = 0$ removes the magnetic monopole and the NUT charge together (§40a.4).

**§40a.7 The ladder from spin 1 to spin 2.** [E4/OS] A closed leaf forbids one harmonic of each source, and the
first radiating multipole is the next one up.

| multipole | spin 1 (Maxwell) | spin 2 (lift, slip, corrugation) |
|---|---|---|
| $\ell = 0$ | the net charge is zero on a closed leaf (Remark 40.2a); there is no $\ell = 0$ transverse mode | a static mass is admitted; the lift follows its source instant by instant, no monopole radiation (§84.1) |
| $\ell = 1$ | the first radiating mode: the lowest transverse frequency $2/a$ (Proposition 40.1; `test_630` P3) | no net mass dipole: restacking is gauge (Proposition 42.1; $(\ell - 1)(\ell + 3) = 0$ only at $\ell = 1$, `test_276` P3); the $O(J)$ slip is pure gauge (Corollary 32.5); no dipole radiation (§84.1) |
| $\ell \ge 2$ | higher multipoles | the first radiating mode: the $O(J^2)$ gravitomagnetic shear $B_rB_\theta \propto \partial_\theta P_2$ is pure $\ell = 2$, as is the exact Kerr leaf's $-4Ma^2P_2/r^5$ (§42.4, Theorem 32.3); the two corrugation polarisations at $c$ (§34ca, §84.1) |

This is GR's and Maxwell's pattern (charge conservation removes monopole radiation, momentum conservation removes
mass-dipole radiation), read on the closed leaf.

**§40a.8 The Hopf clasp.** [E4] The leaf is the Hopf bundle over $S^2$, Haldane's monopole bundle. A rigid Clifford
rotation along the fibres has $\alpha\wedge d\alpha = 2\,\mathrm{vol}$, so $\mathrm{curl}\,\xi = 2\xi$: a Beltrami field, and the lowest
transverse mode of §40a.3 ($m = 2$). Read as $\mathbf B_g$ it is gravitomagnetic vorticity; projected to the base it is
the uniform monopole field, whose filled lowest Landau level is the $\beta = 2$ log-gas of the Paneitz kernel
(§67.5; `test_310` P4). The monopole lives on the base $S^2$, where $H^2(S^2;\mathbb Z) = \mathbb Z$; on the leaf the total
space has none.

**The slip's helicity.** [E4] A homogeneous Hopf slip $A = \Omega\alpha$ has helicity $\int A\wedge dA = 4\pi^2\Omega^2$, one
unit at $\Omega = 1$ (`test_3025` P7). The leaf it threads is the constant-$\sigma$ slice of §40a.6's form,
$\gamma + \Omega^2\alpha\otimes\alpha$: a Berger sphere with $\lambda^2 = 1 + \Omega^2$, in $\mathcal U$ only for $\Omega^2 < \tfrac13$
(where $\det\mathbb M$ meets zero) and realizable only at $\Omega = 0$ (Theorem 15.1, Theorem 102.3). So no leaf carries a
homogeneous slip, as no leaf rotates rigidly (Corollary 7.3), and its spectral invariants are §102.2's with
$\lambda^2 - 1 = \Omega^2$, $\eta_{\rm sig} = -\tfrac23\Omega^4$. An inhomogeneous slip's helicity as a quantized Chern–Simons level
is the lead (ledger row 72).

**§40a.9 Electroweak, and the Higgs.** The frame group's real split and the custodial pattern are §40.6.

---

## §49. The gauge bosons leave $G$ alone — Holds (`test_303` P3)
[E4/OS] **The count.** Transverse 1-forms on $S^3$ (Proposition 40.1) at frequency $m/a$ have
multiplicity
$$2(m^2-1) \;=\; 2\lambda_m,$$
exactly twice the leaf's own slope eigenvalue at level $m$. Under the one wall on the leaf's
level, $\lambda_m \le (\Lambda a)^2$, set $u^2 = \lambda_m$: the photon's zero-point sum becomes
$\int 2u^3w\,du$, the cosmological rung only, with no Einstein–Hilbert rung. Numerically, with a
Gaussian regulator at $N = 100$ and $200$: no $N^2$ term, and a finite part of $-19/(120a)$.

**What decides it is where the wall sits.** A wall on frequency gives $-N^2/2$; a wall on the rough
Laplacian ($m^2 - 2$) gives $+N^2/2$. Canon has one wall and no second regulator (Proposition 40.3),
and matter does not correct $G$ (Corollary 34k.2). The count shows it mode by mode on the stack:
**the curvature shift sits in the photon's multiplicity, and it cancels the same shift in the
wall.** All twelve gauge bosons contribute zero to the Einstein–Hilbert rung.

**Consequence.** The gauge sector is closed. Every Standard Model field is matter on the leaf: it enters the kernel
as stress and moves $G$ at second order only, by $-(\rho+p)^2/8\sigma^2$ (Corollary 34k.2, `test_259`), and only the
corrugation induces $G$ (Remark 34j.8). §40a collects the photon's other properties.

---

## §50. A minimally coupled scalar on the de Sitter stack — Holds (`test_303` P4)
**The arithmetic is exact.** Proposition 4a.2d's depth-2 Pöschl–Teller well raises the
reflection-leaf Green function by $1/(2n(n^2-1))$, and by $\mathrm{sech}^2\sigma$ times that on
the other leaves. With Route 2's own normalisation,
$$\frac\sigma2\,\Delta\langle\lvert\nabla f\rvert^2\rangle \;=\; \frac1{8\pi^2\ell^4}\sum_n n \;\to\; \frac{\Lambda^2}{16\pi^2\ell^2} \;=\; \frac3{8\pi G\ell^2}:$$
the $(n^2-1)$ of the gradient cancels the $(n^2-1)$ of the Paneitz piece, and $\sigma$ cancels
between the variance and the energy, so the number does not depend on the corrugation's stiffness.

**Two facts from canon.**
- **Whose well it is.** By Proposition 4a.2d the well belongs to a field minimally coupled with de
  Sitter's weight: the inflaton's home. KS's own corrugation is conformal on the stack and does not
  see the weight.
- **What kind of term it is.** $\Lambda^2/(16\pi^2\ell^2)$ is half the corrugation's own rung density on the same leaf,
  $\Lambda^2/(8\pi^2\ell^2)$, by the leaf-gradient count. The well's energy is a de Sitter-invariant,
  four-dimensionally isotropic vacuum stress, for which Corollary 34k.2 leaves $G$ exactly unchanged
  (`test_259`).

**What it is.** The coefficient-one de Sitter vacuum energy of a minimally coupled scalar under the one wall,
$3/8\pi G\ell^2$ with $w = -1$: the base of §70's $\Lambda$ route. With §49, neither the gauge bosons nor a scalar's
vacuum moves $G$. The full action per unit advance (the advance part as well as the leaf gradient) is open (ledger
 row 48).

---

## §48. The $\Gamma/K$ split and the electroweak coset; five gates for generations — Holds (generations: ledger row 20)
[E4] By Theorem 38.1, $A^\pm = \Gamma \pm K$. Choosing the normal breaks the frame group $SO(4)$
to the $SO(3)$ that fixes it. The parallel with electroweak breaking is exact as group theory:
- the coset is $S^3$, the space of unit normals, which is the vacuum manifold of the Higgs's
  custodial $SO(4)/SO(3)$;
- the Gauss map $\nu$ is an $S^3$-valued field on the leaf, and the shape operator is its
  differential, $K = d\nu$: the axial part, as $U^\dagger dU$ is in the chiral Lagrangian;
- $\Gamma$ is the unbroken vector part. Its counterpart is custodial $SO(3)$, the symmetry that
  keeps $\rho = 1$, not the photon, which is one $U(1)$.

The frame group is spacetime's and the custodial group is internal (Coleman–Mandula), so this is
a parallel of structure. It is the same split that gives chirality (Proposition 38.3) and the graviweak
placement (§40.6, Nesti–Percacci), read by an observer on the leaf.

**Three generations: five gates.** Canon has three threes on shells, all real, which a route to $N_{\rm gen} = 3$
from the leaf's dimension ($K$ is $3\times3$) and the shell slots of §24.4a and §33 would use:
- the principal curvatures on a shell base, $\mathbb M = \mathrm{diag}(Q,P,P)$;
- §24.4a's three residual families (Theorem D);
- the three directions of the $\ell = 1$ canal drift on Szekeres shells.

Five gates decide any route to flavour, and these three close at them:
- generations are three copies of one fermion, with the same spin and charges, differing only in
  mass, and a rotation never turns an electron into a muon. All three threes are labelled by
  directions or tensor types on the leaf, so rotations mix them;
- they collapse on the round leaf: the leaf is umbilic, so its curvatures are one number, and the
  third residual family vanishes identically there (§24.4a);
- only $\mathrm{tr}\,K$ enters the Dirac operator;
- $K$ is real and symmetric, so mass matrices built from it have $\det[A,B] = 0$ and Jarlskog
  invariant zero: no CP phase (`test_303` P8);
- along the advance the OS reflection kernel has rank one per mode of the leaf. For
  $-\partial_\sigma^2 + m^2 + U(\sigma)$ with $U$ even, the Green function for $\sigma < \sigma'$ is $u_-(\sigma)u_+(\sigma')/W$, so
  $G(-\sigma, \sigma')$ with $\sigma, \sigma' > 0$ is a single product, however many bound states $U$ has (`test_623` P2, two
  bound states, second singular value $10^{-14}$ of the first). The reconstructed one-particle space per mode is
  one-dimensional: profiles along the advance cannot multiply species, and the domain-wall route to generations, which
  needs an extra *spatial* direction, is closed. A route must act on the leaf.

Any route has to pass these five.

**Triality, a route closed in §98** (once the internal group acts as well as the leaf's rotations, the three eights are matter, mirror matter and a vector). [M] $T_xE^4\oplus T^*_xE^4$ is real 8-dimensional, and $\mathrm{Spin}(8)$ is the one spin group with
an outer automorphism of order three (Cartan's triality, the $S_3$ symmetry of the $D_4$ diagram), permuting the
three 8-dimensional representations $8_v, 8_+, 8_-$. Write $\mathbb R^8 = \mathbb O = \mathbb H\oplus\mathbb H\ell$ by Cayley–Dickson doubling of
$E^4 = \mathbb H$. The maps
$$\varphi_{p,q}(a + b\ell) = p\,a\,\bar p + (q\,b\,\bar p)\,\ell, \qquad (p, q) \in \big(SU(2)\times SU(2)\big)/\{\pm(1,1)\} = SO(4),$$
are automorphisms of $\mathbb O$, so they lie in $G_2$, the fixed subgroup of triality, and they preserve $\mathbb H = E^4$; the $2\pi$
rotation $(p, q) = (-1, 1)$ acts as $+1$ on $\mathbb H$ and $-1$ on $\mathbb H\ell$, a fermionic sign (`test_631` P7). Against the gates:
an element of $G_2$ acts identically on $8_v$, $8_+$ and $8_-$, so leaf rotations do not mix the three (gate 1); the
construction is algebraic and survives on the round leaf (gate 2); it acts on one leaf's fibre at fixed $\sigma$ (gate 5).
Once space and the internal group act together, the three 8's are one generation (row 42's matter), its mirror,
and a vector, position plus a Higgs-like internal vector: a group acting alike on all three has rank at most 2,
and $B - L$ differs between them (§98, `test_637`; ledger row 43). Triality relates one generation, its mirror and the
Higgs; the count of generations is ledger row 20.

---

## §53. Vorticity, parity, one spin structure, baryogenesis, holography and running
- **Vorticity through the radiation era — Holds.** For a barotropic fluid the
  acceleration is a gradient, $a_b = -D_b\!\int dp/(\rho+p)$, so $\mathrm{curl}\,a$ is
  proportional to $\omega$ (the projected curl of a gradient picks up a vorticity term), and $\omega = 0$ stays
  exactly zero through the radiation era as well as after recombination (Kelvin, Ehlers). Theorem 8.1 holds for any
  barotropic fluid (Remark 8.3).
- **Parity — Holds; a live discriminator.**
  - Zero chiral asymmetry in gravitational waves is KS-native: corrugations enter $F(A^+)$ and
    $F(A^-)$ with the same sign (Proposition 38.5).
  - Zero isotropic cosmic birefringence: the positive measure forbids a fundamental axion
    (Proposition 40.5), so the base and the Standard Model give $\beta = 0$.
  - The data: ACT DR6 gives $\beta = 0.215° \pm 0.074°$ (2.9σ, arXiv 2509.13654), consistent
    with the Planck reanalyses at about $0.3°$; the joint ACT–Planck value is $0.277° \pm 0.057°$.
    Confirmed, it would need a pseudoscalar coupled to photons through a chiral fermion sector,
    the only coupling the positive measure allows. A sharp test.
- **One spin structure — Holds.** $\Sigma \cong S^3$ (§§14–16, §26a) and
  $H^1(S^3;\mathbb Z_2) = 0$.
- **Baryogenesis — the sign derived, the size open (ledger row 49).** KS fixes the sign of an asymmetry
  (Proposition 4b.6's sign-definite bias; Proposition 38.3's one orientation); its size is ledger row 49.
- **On one leaf the entanglement entropy is the area of $\partial B$ itself** (§34l). Ryu–Takayanagi minimises over
  surfaces in a bulk; the single leaf gives the area law directly.
- **Dimensional transmutation — Holds, as hosted running.** Standard Model running from
  $\alpha_s(M_Z) = 0.118$ gives $\alpha_s(\Lambda_{\rm UV}) \approx 1/54$ at
  $\Lambda_{\rm UV} = \sqrt{6\pi}\,M_{\rm Pl}$. The one-loop estimate of $Gm_p^2$ from it is about $3\times10^{-40}$,
  against $(m_p/M_{\rm Pl})^2 \approx 6\times10^{-39}$. $\alpha_s(\Lambda_{\rm UV})$ is measured, as the hosted
   fields' masses are (§97, ledger row 50).
- **No smearing length is needed.** Collapse is the conditional wavefunction's (§43.3). The coupled minimum of the
  Diósi–Penrose lift energy plus the Fisher term is the Schrödinger–Newton length $\hbar^2/Gm^3$, about $10^{22}$ m for a
  nucleon, a different scale (§70.2).
- **The curvature correction to the fermion Jacobian — Holds.** Theorem 42.2's Fermi term on $S^3(a)$ is corrected by
  $-\tfrac5{48}\int R\rho$: the levels' curvature shift $R/12$ and the closed shells of degeneracy $n^2$ (§42.3;
  `test_623` P6, `test_609` P8; ledger row 51).

---

## §74. Yang–Mills on the walled leaf: finite, reflection positive and gapped on every leaf — Holds (the gap's scale on a large leaf: ledger row 60)
*From what canon already has: §40 (§§40.1–40.2, Propositions 40.1–40.5), Corollary 2.5, Remark 34j.7, Condition 18.1, §53's dimensional
transmutation and §64's #7. Standard theorems are cited where they carry a step; `test_656` checks the lattice (§74.2–74.4).*

### §74.1 The setting [E4]

- Pure Yang–Mills on $E^4$ is classically conformal (§40.1; the Hodge star on 2-forms is
  scale-blind in four dimensions, Corollary 2.5). With $u = \ln r$ the stack is the cylinder
  $\mathbb R_u\times S^3$, so Yang–Mills on the stack is Yang–Mills on the cylinder, with the advance
  $u$ as its Euclidean direction and each leaf an $S^3$.
- The Euclidean action is $S_E = \frac1{2g^2}\int\mathrm{tr}\,F\wedge{*F}$ with $F = dA + A\wedge A$:
  quadratic, cubic and quartic in $A$. The measure is $e^{-S_E}$. It is real and positive in every
  winding sector at $\theta = 0$ (Proposition 40.5).

### §74.2 The two cutoffs, made gauge-invariant [E4]

- **Ultraviolet: the wall.** Condition 18.1 and Route 2 put the wall on the leaf's modes with the
  advance left exact (Remark 34j.7). That is the corrugation's wall, and it stays. For an interacting
  field the wall has two more things to do. A sharp cut on modes is not gauge-covariant, so it must be a
  lattice; and loops must not shift the speed of light species by species, which a lattice on the leaf
  alone does (§109.4). The wall for interacting hosted fields is therefore the **Hurwitz lattice**,
  $\mathbb H$'s integers ($D_4$, point group $W(F_4)$), at the cutoff length $\varepsilon \sim 1/\Lambda$ (§109.4).
  - The advance is one of its axes, so the leaves are its layers: a Hurwitz unit ($1, i, j, k$), along which its
    scalars, gauge fields and overlap fermions are reflection positive (§109.4).
  - Link variables $U \in SU(N)$ sit on its 24 nearest-neighbour bonds, and Celmaster's action
    (1982) sums $\beta(1 - \tfrac{1}{N}\,\mathrm{Re}\,\mathrm{tr}\,U_{\triangle})$ over its triangles.
  - Its bivectors' second moment is a multiple of the identity, so expanded in $\varepsilon$ it gives
    $\frac1{2g^2}\mathrm{tr}\,F_{\mu\nu}F_{\mu\nu}$ with the quadratic, cubic and quartic terms above.
  - On the leaf's curvature the lattice is local, at $1/\Lambda$; the curvature enters at $(\Lambda a)^{-2}$.
- **Abelian fields too.** A sharp cut on the leaf's momenta breaks the Ward identity even for QED, giving the photon a
  mass of order $e\Lambda$; the Hurwitz lattice of §74.2, which discretises the advance with the leaf, removes it (§109.2, §109.4). So the wall
  is this lattice for every gauge field.
- **Infrared: the leaf.** The leaf is a closed $S^3(a)$, so it has finitely many links.

### §74.3 Reflection positivity [E4 → OS]

Every bond of the Hurwitz lattice joins a layer to itself or to a neighbouring layer, and every triangle
lies in two adjacent layers (`test_656` P5). So no plaquette has sites strictly on both sides of a layer.
The action splits as $A_+ + \Theta A_+$ for the reflection $\Theta$ through a layer (Proposition 4a.2c, §40.1's
equator), with $\Theta$ acting on links by complex conjugation and the plaquettes inside the layer shared
half and half. Then $\langle\Theta F, F\rangle = \int d\mu({\rm layer})\,\big\lvert\int F\,e^{-A_+}\big\rvert^2 \ge 0$. **The
measure is reflection positive** (Osterwalder and Seiler's site reflection, 1978). The two-layer transfer
matrix $T$ is positive and self-adjoint, and OS's reconstruction returns $H = -\tfrac1{2\varepsilon}\ln T$ on the
gauge-invariant Hilbert space (Lüscher 1977). The free scalar on the same lattice passes the same test
(`test_656` P5).

### §74.4 A unique vacuum and a gap on every leaf [E4/OS]

- The configuration space of a layer's links is a compact manifold, $SU(N)^{\rm links}$, and $T$ is an
  integral operator on it with a continuous, strictly positive kernel. So $T$ is compact, and $H$ has a
  **discrete spectrum**.
- $T$ is positivity-improving, so by Perron–Frobenius the ground state is **unique**. It is
  gauge-invariant, since gauge transformations commute with $T$.
- Discrete spectrum and a unique ground state give **a gap**, $\Delta(a) = E_1 - E_0 > 0$, on every leaf, in
  the gauge-invariant sector (Gauss's law).
- On a small leaf the gap is the free one, $2/a$ (Proposition 40.1). Every leaf has one, and nothing is infinite:
  the wall and the leaf are both physical.

### §74.5 The scale the wall sets [OS]

- The coupling runs from the wall. At one loop the scale it reaches is
  $$\Lambda_{\rm QCD} = \Lambda\,\exp\!\Big(-\frac{8\pi^2}{b_0\,g^2(\Lambda)}\Big) = \Lambda\,e^{-S_{\rm inst}/b_0},$$
  with $S_{\rm inst} = 8\pi^2/g^2$ the BPST instanton's Euclidean action at the cutoff size (§40.2, Proposition 40.4).
- The anomaly stiffens the kernel, $\sigma \to \sigma + dF^2$ with $d = b_0/128\pi^2 > 0$ for an
  asymptotically free group (Proposition 40.4, `test_285`): the bag constant's sign.
- **At strong coupling at the wall** the cluster expansion gives the gap and an area law uniformly
  as the leaf grows (Osterwalder–Seiler 1978).

### §74.6 The gap's scale on a large leaf

Two finite numbers compete on today's leaf ($a \ge 1.7\times10^{62}\,\ell_p$, Remark 5.6). The free gap is
$2/a \lesssim 1.4\times10^{-34}$ eV. The confinement scale is $\Lambda_{\rm QCD}$, where lattice simulations put the
lightest glueball at about 1.7 GeV. That the walled leaf's gap $\Delta(a)$ stays at $\Lambda_{\rm QCD}$ as the leaf
grows, at the wall's coupling, is ledger row 60; the running estimate $\alpha_s(\Lambda) \approx 1/54$ (§53) is weak
coupling, and $g(\Lambda)$ is measured (§97, ledger row 50). No infinity enters: the question is which of two finite numbers the gap
is on a large finite leaf.

**References:** Wilson, PRD 10, 2445 (1974); Kogut and Susskind, PRD 11, 395 (1975); Lüscher,
Commun. Math. Phys. 54, 283 (1977); Osterwalder and Seiler, Ann. Phys. 110, 440 (1978); Celmaster, PRD 26, 2955
(1982), gauge theory on the body-centred hypercubic (Hurwitz) lattice.

---

## §95. The charge sum from the closed leaf's neutrality and the admitted sectors — Holds (`test_634`)

[E4], with the measured hypercharges hosted. A unit step of the weak Chern–Simons level creates one of each
left-handed doublet per generation, so it creates hypercharge, and electric charge, $2N_{\rm gen}(N_cy_Q + y_L)$. Every
leaf has zero net charge (Remark 40.2a) and every sector is admitted (Proposition 40.2). Together:
$$N_c\,y_Q + y_L = 0 .$$
With $y_Q = \tfrac16$, $y_L = -\tfrac12$ that is $N_c = 3$, the statement $Q(uud) + Q(e) = 0$. It is the mixed
$SU(2)^2U(1)$ anomaly condition reached from the leaf's $\ell = 0$ kernel: an anomalous assignment would be a leaf with
net charge. The same equation is $\mathrm{tr}(B - L) = 0$ on three leaf slots and one advance slot (row 42), with
$y = (B - L)/2$ on the doublets: $N_c = 3$ is the leaf's dimension in one route and the charge balance in the other.

## §97. The Higgs quartic at the wall and the wall's vacuum energy — Measured (`test_636`, `test_665`, `test_682`)

[OS], hosted numbers. Two-loop running of $(g_1, g_2, g_3, y_t, \lambda)$ from Buttazzo et al.'s matched values at the
top mass (arXiv:1307.3536, eqs 55–60), validated against their three-loop couplings at the Planck scale (all five to
$0.004$, the quartic to $0.0008$), with the 2024 inputs $M_t = 172.57 \pm 0.29$ GeV, $M_h = 125.20 \pm 0.11$ GeV,
$\alpha_s = 0.1180 \pm 0.0009$, gives at the wall $\Lambda = \sqrt{6\pi}\,M_{\rm Pl} = 5.30\times10^{19}$ GeV:
- $\lambda(\Lambda) = -0.0099 \pm 0.0036$, and $\beta_\lambda(\Lambda) = +2.3\times10^{-4}$;
- the quartic's minimum is $-0.0105$ at $3.6\times10^{17}$ GeV; it crosses zero at $5\times10^{10}$ GeV;
- $\lambda(\Lambda) = 0$ needs $M_t = 171.0$ GeV.

**What the base says.** §77.6 (e) asked whether the wall sets the quartic to zero. Its reason would be the wall's
maximum-entropy law. That law is Gaussian at fixed mean slope (§62) because the corrugation's height is a
displacement of the leaf in $E^4$, a symmetry; the law governs the corrugation and leaves a matter scalar's potential to
measurement. The Standard Model arrives at the wall nearly critical, a measured fact, and the base gives the scale to
quote it at.

**The wall's vacuum energy and the hosted masses** (`test_665`). [OS], hosted numbers. The wall sits on the leaf's level
(§49, Remark 34j.7), so the number of modes under it is the same whatever a hosted field's mass: the count is
mass-blind, and so is the $G$ it gives (Remark 34j.11). The zero-point sum sees the mass,
$$\tfrac12\sum_{n\le N}n^2\sqrt{n^2 + \mu^2} = \tfrac12\sum_{n\le N}n^3 + \frac{\mu^2N^2}8 - \frac{\mu^4}{16}\ln N + \dots,$$
so hosted fields reach the wall's vacuum energy through two supertraces: $\mathrm{Str}\,M^2$, Veltman's combination, and
$\mathrm{Str}\,M^4$, the quartic's beta function at zero quartic. The tension is the corrugation's own zero-point energy,
counted once (§34m), and does not gravitate (Proposition 34k.7), and the hosted fields leave $G$ alone (§49, §68): the
tension does not depend on the Higgs length, and neither supertrace is a condition on the hosted fields. Measured at the
wall with the running above:
- Veltman's combination $6\lambda + \tfrac94g^2 + \tfrac34g'^2 - 6y_t^2$ is $-0.152$, the bosons' $0.682$ against the
  top's $0.834$; it vanishes at $7.7\times10^{22}$ GeV, 1460 times the wall;
- the quartic combination's gauge and top parts are $0.068$ and $0.058$.

The cutoff term in the Higgs mass squared at the wall is $(-0.152/16\pi^2)\,\Lambda^2 \approx -0.001\,\Lambda^2$: a finite
number at a physical wall, which the measured Higgs mass sits against, as a hosted mass. The Standard Model arrives at
the wall nearly blind to the Higgs length in both supertraces, a measured fact quoted at the scale the base gives.
Froggatt and Nielsen (1996) and Shaposhnikov and Wetterich (2009) put a Planck-scale condition in to predict the top
and Higgs masses; here none is put in.

**The wall's own lattice** (`test_682` P5–P6, Gemini's `test_3060`; ledger row 61). The wall's lattice is Hurwitz's
(§109.4). Its 24-neighbour Laplacian is isotropic through $k^4$, $p^2 = k^2 - (k^2)^2/24 + O(k^6)$, where the
hypercubic one is not ($-1/12$ on an axis, $-1/48$ on a diagonal). Its one-loop bubble's matching constant is
$C = 6.06$ (hypercubic: $3.79$), so matching the running above to the lattice at the wall moves the quartic uniformly
by $(C/2)\,\beta_\lambda(\Lambda) = 6.8\times10^{-4}$, a fifth of its uncertainty. The near-criticality is the
measured fact in either scheme; $\lambda(\Lambda) = 0$ needs $M_t = 171.0$ GeV in both.

**The gauge couplings at the wall** (`test_682` P1–P4, Gemini's `test_3060`; ledger row 50). [OS], hosted numbers. The
same running gives $1/g_i^2(\Lambda) = (2.566, 3.974, 4.344)$ for $(g_1, g_2, g_3)$, $g_1$ in GUT normalisation, so
$\alpha_s(\Lambda) = 1/54.6$. The leaf derives the charges: the 16-plet, its anomalies cancelling, and the ratios of
its traces (§40.6, ledger row 42). The couplings' size at the wall is measured, as the hosted masses are, and three
routes to it fail there:
- compositeness, $1/g^2 = 0$ at the wall (Terazawa, Chikashige and Akama 1977), runs down with
  $b = (41/10, -19/6, -7)$ to $1/\alpha_i(M_Z) = (26.69, -20.62, -45.57)$: the wrong sign for $SU(2)$ and $SU(3)$,
  whose $b$ would turn positive only with 6 and 9 generations;
- the wall's own count, the spectral action's dimensionless term with $f_0 = 1$ for the step, gives
  $1/g^2 = 2f_0/\pi^2 = 0.203$ (Chamseddine, Connes and Marcolli's normalisation), 21 times short of the measured
  $1/g_3^2(\Lambda)$, and one value for all three where the measured ones are split by a factor 1.69;
- the 16-plet's traces give $\sin^2\theta_W = \mathrm{tr}\,T_{3L}^2/\mathrm{tr}\,Q^2 = 3/8$, against the measured
  $0.4816$ at the wall.

So the charges are the leaf's and the couplings' size at the wall is measured, as every theory measures it
(RETRACTIONS F35).

## §98. Triality relates one generation, its mirror and the Higgs-like vector — Holds (`test_637`)

[M]. §48's triality route ($\mathrm{Spin}(8)$ on $T_xE^4\oplus T^*_xE^4 \cong \mathbb O$, with $SO(4) \subset G_2$; `test_631` P7) passed
gates 1, 2 and 5 against the leaf's rotations alone. The test that decides it is space and the internal group
together, $\mathrm{Spin}(4)_{\rm space}\times\mathrm{Spin}(4)_{\rm int}\subset\mathrm{Spin}(8)$:
- the three eights are $(2,2;1,1)+(1,1;2,2)$, $(2,1;2,1)+(1,2;1,2)$ and $(2,1;1,2)+(1,2;2,1)$: a vector of each factor,
  like-chirality bispinors and unlike-chirality bispinors. The third is the matter content of row 42, the second
  mirror matter, the first a position vector and a Higgs-like internal vector;
- the three characters agree on $G_2$'s two-parameter torus and differ on generic rank-3 and rank-4 tori, so a group
  acting alike on all three has rank at most 2; the Standard Model group has rank 4;
- $B - L = \mathrm{diag}(\tfrac13,\tfrac13,\tfrac13,-1)$ is $\{\pm1, \pm\tfrac13\}$ on the vector and on one spinor eight and
  $\{0, \pm\tfrac23\}$ on the other.

So triality relates matter, mirror matter and the vector, the relation supersymmetry uses in ten dimensions: a
boson–fermion relation. Generations: ledger row 20, with five gates.

## §109. Neutrino oscillations from the four-speed budget, and QED on the walled leaf — Holds (`test_3027`, `test_3030`); the wall for interacting fields is the Hurwitz lattice (`test_656`)
*Checked here: the budget identity by hand; the QED numbers against the standard values.*

### §109.1 The oscillation phase [OS]
Over a baseline $L$ a mass eigenstate has $t = LE/p$ and proper time $\tau = Lm/p$, so its phase is $-m\tau + Et = pL$
exactly, and $\Delta\phi_{ij} = -\Delta m^2_{ij}L/2E$: the phase is the advance's share of the four-speed budget ($u_w = m/E$,
§2), with no factor-of-two ambiguity. Packets separate at $L_{\rm coh} = 2\sqrt2\,\sigma_x/\lvert\Delta v_{ij}\rvert$. In a static field the phase
is $\frac{\Delta m^2}{2E_\infty}\int F\,dr$, with the focusing factor of §83 ($F = 1$ in vacuum, $1/j$ inside matter).

### §109.2 QED needs the lattice too [E4]
A sharp cut on the leaf's momenta breaks the Ward identity at one loop even for an abelian field: the photon gets a
mass of order $e\Lambda$, about $3\times10^{18}$ GeV, while the uncut advance keeps $\Pi_{44}(0) = 0$. A lattice keeps the
Ward identity exactly and removes it. So §74.2's construction, the Hurwitz lattice (§109.4), is the wall for every
gauge field.

### §109.3 Precision QED is untouched [OS]
On the walled leaf the tree amplitudes ($e^-e^+ \to \mu^-\mu^+$, Compton with its Ward identity, Klein–Nishina and the
Thomson limit), the optical theorem at one loop, $g - 2$ and the Lamb shift agree with the continuum to
$O(m^2/\Lambda^2)$: $\lvert\Delta a_e\rvert \sim 10^{-50}$, $\lvert\Delta a_\mu\rvert \sim 10^{-45}$.

### §109.4 The wall for interacting fields is the Hurwitz lattice [E4/OS]
*The wall for interacting hosted fields is the lattice of Hurwitz quaternions at $1/\Lambda$, with the advance along
one of its units and the corrugation kept continuous. Its symmetry forbids every anisotropic operator through
dimension 6, so loops induce no species-dependent speed of light, and the first Lorentz violation is
$O((E/\Lambda)^4)$. Its scalars and gauge fields are reflection positive, and so is its overlap Dirac fermion for
$0 < M_0 < M_0^* = 0.58852587$, free across the leaf zone and in every reflection-symmetric background tried.*
(`test_656`, `test_700`; ledger row 163)
- **What the wall must do for interacting fields.**
  - It must keep reflection positivity, or OS returns nothing (Remark 34j.7, W4).
  - It must keep gauge invariance, so it is a lattice: a sharp cut gives the photon a mass (§109.2).
  - It must keep one speed of light through loops, as the four-speed budget has for every species (§2).
    A regulator's symmetry is exact, so every operator the loops generate has coefficient tensors invariant
    under the lattice's point group $G$. At dimension 4 those tensors have rank $\le 2$, or rank 4 with
    antisymmetric pairs ($F F$). At dimension 6 they have rank $\le 4$, or rank 6 with antisymmetric pairs
    ($(DF)^2$, $F^3$). Odd ranks vanish when $-I \in G$.
- **The leaf-only lattice allows a species-dependent $c$.** A lattice on the leaf with the advance exact (the Kogut–Susskind form) has symmetry
  $W(B_3)\times\{\pm1\}$. That allows two rank-2 invariants, so the kinetic terms along the advance and along the
  leaf renormalise separately, and loops shift $c$ species by species at $O(\alpha)$, unsuppressed by $\Lambda$ (Collins,
  Perez, Sudarsky, Urrutia and Vucetich 2004). With a cylinder cut $(c_e - c_\gamma)/c = \alpha/15\pi$, and
  $\delta c_\gamma/c = -2.4\times10^{-4}$ on that lattice, against bounds near $10^{-15}$. (C1)
- **The hypercubic lattice's dimension-6 terms exceed the cosmic-ray bound.**
  - Wilson's lattice has $W(B_4)$, order 384, which contains the quarter turn taking the advance into the leaf.
    Through rank 4 its only extra invariant is totally symmetric, so every dimension-4 operator is isotropic.
  - At rank 6 it has invariants that are not symmetric, such as $\sum_{\mu\nu}\mathrm{tr}(D_\mu F_{\mu\nu})^2$. Its free
    dispersion carries $-\tfrac{a^2}{12}\sum_\mu p_\mu^4$.
  - Continued with the advance as time, that gives $E^2 = p^2 - \tfrac{a^2}{12}(E^4 + \sum_ip_i^4)$, so
    $\eta = -(a^2M_{\rm Pl}^2/12)(1 + \sum_in_i^4)$. At $a = 1/\Lambda$, with $G\Lambda^2 = 6\pi$, $\lvert\eta\rvert$ lies between
    $1/54\pi$ and $1/36\pi$, that is $5.9$–$8.8\times10^{-3}$.
  - The cosmic rays bound the dimension-6 proton coefficient at $10^{-6}$ in Planck units, $10^{-3}$ in a narrow band
    (Maccione, Taylor, Mattingly and Liberati 2009). So the hypercubic lattice at the wall is excluded unless its
    dimension-6 terms are tuned away at every order. (P2, P4, C2)
- **The Hurwitz lattice passes.** $\mathbb H$'s integers are canon's $E^4$ as the quaternions (§46, §48). Their 24 units
  ($\pm1, \pm i, \pm j, \pm k, \tfrac12(\pm1 \pm i \pm j \pm k)$, the 24-cell and the binary tetrahedral group) have the
  point group $W(F_4)$, order 1152.
  - Its invariant tensors are $O(4)$'s through rank 4. At rank 6 its one extra is totally symmetric and vanishes on
    every antisymmetric pair (characters and Molien's series: $N_2, N_4, N_6 = 1, 3, 16$, against $O(4)$'s
    $1, 3, 15$).
  - So **no anisotropic operator exists through dimension 6**. This is exact, at every loop order, with nothing
    tuned.
  - The 24 units are a spherical 5-design and not a 6-design, so the free dispersion is
    $p^2 - \tfrac{a^2}{24}(p^2)^2 + O(a^4p^6)$. Its $p^4$ term is $O(4)$-invariant, so after OS it is a function of
    the four-momentum squared and on shell shifts $m^4$ only.
  - The first anisotropy is at dimension 8, $O((E/\Lambda)^4)$: below $10^{-34}$ at $10^{20}$ eV. (P1–P4)
- **Reflection positivity.**
  - Right multiplication by $(1 + i)/\sqrt2$ maps the Hurwitz units onto the $D_4$ roots. With the advance along a
    $D_4$ axis the layers are its leaves, and every bond joins a layer to itself or a neighbour.
  - Every triangle of Celmaster's action lies in two adjacent layers, so Osterwalder and Seiler's site reflection
    applies to gauge fields and scalars as on Wilson's lattice (§74.3). The free scalar's reflected covariance is
    positive on a $6^4$ lattice. (P5, C3)
  - With the advance along a Hurwitz unit, one of $\mathbb H$'s own axes $1, i, j, k$, the layers sit at
    $x_4 \in \tfrac12\mathbb Z$, alternately $\mathbb Z^3$ and its shift by $(\tfrac12, \tfrac12, \tfrac12)$, and each bond
    joins a layer to itself or to one at most a unit away. Every Celmaster triangle with vertices on both sides of
    $x_4 = 0$ is $(-\tfrac12, 0, \tfrac12)$, its off-plane vertices joined by a pure-advance unit, so it is its own mirror
    image, and with that link set to 1 its weight is a sum of terms $\Theta(F)\,F$. Site reflection applies along this
    axis too, and the free scalar's reflected covariance is positive across the leaf zone (`test_700` P2). This is the
    axis the fermions need.
- **Fermions** (ledger row 163; `test_657`, `test_700`, `test_701`).
  - *Doublers.* On any lattice, momentum lives on a torus, so naive fermions double in pairs of opposite chirality
    (Nielsen–Ninomiya). In the continuum the advance is a line and splits chirality cleanly (§4b); discretizing it
    for isotropy makes it a circle.
  - The Hurwitz lattice has 71 doublers, with indices summing to zero (Celmaster and Krausz, Phys. Rev. D 28, 1527 (1983), found the doubling).
    A Wilson term on its 24 bonds gives every doubler a mass between $2/a$ and $2.67/a$, at the wall. The resulting
    Wilson–Dirac operator is $O(4)$-covariant through order $a^3$, while the hypercubic one carries
    $-\tfrac16\sum_\mu\gamma_\mu p_\mu^3$. (P2–P3)
  - *Positivity.* Wilson's hypercubic action at $r = 1$ is reflection positive, exactly (Lüscher 1977; P1). No
    $W(F_4)$-symmetric Wilson-type action tried is:
    - one shell, at every $r$ and $m$, with the advance along a $D_4$ axis or along a Hurwitz unit;
    - two shells, whose parameters fitted to a set of leaf momenta only move the violation to others. (P4)
    - Along a $D_4$ axis the one-shell obstruction is one line. With $C = \sum_a\cos p_a$ and $\mathbf S = (\sin p_a)$ the
      forward block is $A = -\sqrt2C + 2rC\gamma_4 - i\sqrt2\gamma_4(\mathbf S\cdot\boldsymbol\gamma)$, and
      $(A + \sqrt2C)^2 = 4r^2C^2 + 2\lvert\mathbf S\rvert^2$, so $A$ has eigenvalues of both signs at every $r$ once
      $\mathbf S \ne 0$ (`test_700` P1).
  - *The overlap is reflection positive along a Hurwitz unit* (`test_700`). The chiral overlap (Weyl) fermion is not
    reflection positive at finite spacing (Lu and Shao 2026); the overlap Dirac fermion is, on the hypercubic lattice
    with Wilson's kernel (Kikukawa and Usui 2010). On the Hurwitz lattice take the 24-unit Wilson operator $D_W$ as the
    kernel, $D_{\rm ov} = M_0\big(1 + \gamma_5\,\mathrm{sgn}(\gamma_5D_W)\big)$, with mass $D = (1 - m/2M_0)D_{\rm ov} + m$.
    - Along a $D_4$ axis it fails. At $\mathbf p_* = (\tfrac\pi2, \tfrac\pi2, \tfrac\pi2)$ the advance component of $D_W$
      vanishes identically, so $\mathrm{tr}(\gamma_4G) = 0$ at every $k_4$ and the reflected block is indefinite, massive
      or massless (P4).
    - Along a Hurwitz unit it holds for $0 < M_0 < M_0^* = 0.58852587$. The pure-advance units $\pm1$ are in the first
      shell, so $s_4 = \tfrac13\sin k_4 + \tfrac43\cos\tfrac{p_1}2\cos\tfrac{p_2}2\cos\tfrac{p_3}2\sin\tfrac{k_4}2$ never
      vanishes identically. At $\mathbf p = 0$ the branch points of $\mathrm{sgn}(\gamma_5D_W)$ on the imaginary $k_4$ axis
      are the roots $x = \cosh(\omega/2) > 1$ of
      $$f(x) = 4x^3 + (3 + 2\tilde M)x^2 + (8\tilde M - 36)x + (\tilde M - 5)^2 + 4, \qquad \tilde M = \tfrac32M_0,$$
      which is $\tfrac94(W^2 + s_4^2)$ there, exactly. The two roots meet at $M_0^*$ and leave the axis (P3). Below $M_0^*$
      the reflected propagator is positive semidefinite on every layer across the leaf zone (612 momenta with its
      boundary, to roundoff; the worst case positive at 40 digits); above it the form goes negative at $\mathbf p = 0$
      (P5, P6, C1). Every doubler keeps a Wilson mass above $M_0^*$, so one Ginsparg–Wilson flavour remains, and the
      kernel keeps $W(F_4)$ and with it the isotropy above.
    - In every reflection-symmetric SU(2) background tried ($g$ up to $0.6$, three tori, three seeds each) the reflected
      form $M_{(xa),(yb)} = -[G(y, \theta x)\gamma_4]_{(ba)}$ stays positive. Wilson's hypercubic action passes the same
      form in every such background, as Osterwalder and Seiler require; above $M_0^*$ the overlap fails it, and so does
      the 24-unit Wilson action under it (P7, P8, C2, C3).
  - *Why the axis matters.* A spinor obeys a first-order equation, which sees the advance's orientation, its forward
    and backward projectors $(1 \pm \gamma_{\rm adv})/2$ (§4b: the arrow makes fermion reconstruction positive). A boson
    obeys a second-order one, which sees only the line. On Wilson's lattice the crossing bonds are pure advance and carry
    the projector. Along a $D_4$ axis every crossing bond of the Hurwitz lattice also steps along the leaf, and at
    $\mathbf p_*$ the advance drops out of the Dirac operator altogether. Along a Hurwitz unit two of the 24 units are pure
    advance; the overlap's sign function carries their $\gamma_4$ into every momentum, and the reflected propagator is
    positive though the Wilson kernel under it is not.
  - **Where it sits.** Remarkable. On the hypercubic lattice the overlap's kernel, Wilson's action at $r = 1$, is
    reflection positive itself; here the kernel is not, and the overlap is positive anyway, with its threshold an exact
    cubic at $\mathbf p = 0$ that governs the whole zone. What makes it work is the advance along one of $\mathbb H$'s own
    units, the quaternion axes $1, i, j, k$: the frame in which the 24 units contain the advance itself.
  - *Kähler–Dirac fermions on the cells* (Becher and Joos 1982; Rabin 1982). $d - \delta$ on the 16-cell honeycomb, the
    Delaunay complex of $D_4$ (72 cells per vertex), with circumcentric Hodge weights $(1, \tfrac16, \tfrac14, \tfrac32,
    \tfrac34)$, has exactly the 16 harmonic modes of $T^4$ (four Dirac tastes) and no other light mode, a Clifford algebra
    on them, and equal $k^4$ terms along a $D_4$ axis, a root and a unit. Its form reflection is fixed up to scale: the
    layer blocks' commutant is one-dimensional (`test_701`). On the hypercubic lattice this is the staggered form,
    reflection positive under link reflection (Sharatchandra, Thun and Weisz 1981; `test_701` 2a).
  - **What is left.** The overlap's kernel is not of finite range. It decays exponentially (Hernández, Jansen and
    Lüscher 1999) but couples sites at every separation, as every Ginsparg–Wilson operator on the hypercubic lattice
    must (Horváth 1998; Bietenholz 1999): exact chirality on a lattice costs finite range. So Osterwalder and Seiler's
    split of the action into a half and its mirror does not apply, and positivity after the gauge average is the row's
    open part. Two routes.
    - *The two seas* (lead). The massless determinant of a Ginsparg–Wilson operator is $\lvert\langle\Omega_-|\Omega_+\rangle\rvert^2$,
      the overlap of two many-body ground states, the filled Dirac seas of $\gamma_5D_W$ with masses of opposite sign
      (Narayanan and Neuberger 1993; Narayanan 1998), and $\mathrm{sgn}(\gamma_5D_W) = P_+ - P_-$ is the difference of
      the seas' projectors. Positivity after the gauge average then asks whether the seas are built leaf by leaf along
      the advance, so that the reflected form is a norm rather than a split of the action. The 24-unit Wilson kernel
      is not itself positive, while its sign is (`test_700`), so the step from leaf to leaf has to come from the
      projector, not from the kernel's own transfer matrix.
    - *Chirality from a wall.* Domain-wall constructions get one chirality from a codimension-one wall's orientation,
      as the advance does here (Proposition 38.3, Theorem 4b.3).
  - The lattice construction of chiral gauge theories is shared with standard physics on every lattice. Any
    construction that keeps $W(F_4)$ inherits the isotropy above.
- **The corrugation stays continuous.** It is free, so it has no loops to shift its speed: Remark 34j.7's wall on the
  leaf's modes, with the advance exact, keeps it at $c$ exactly. On a four-dimensional lattice it would give
  $\sigma G^2 = \tfrac94(1 + 7\eta^4/11520 + \ldots)$ (`test_3031`), and continuous it keeps $\sigma = 9/4$ exact.
- **CPT.** $-I_4 \in W(F_4)$, so the Hurwitz lattice keeps Jost's rotation, and CPT stays exact (§107); for the
  fermions Jost's step uses their reflection-positive action, the Hurwitz-unit overlap's (after the gauge average, the
  row's open part).

---

# Part 16 — Black holes

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 45 | under the cap, collapsing dust's Kretschmann scalar stays below $192\pi^2\sigma^2$ (sharp supremum) | derived | the exact LTB form, positive definite, maximised at a vertex |
| 122 | the Einstein–Rosen bridge is one leaf; area/4G is entanglement; the Page curve, $M_{\rm Page} = \sqrt{\beta/(1+\beta)}\,M_0$ with $\beta > 1$ mode by mode, and on the leaf (photons, the corrugon, $s = 0$, and the stretch quantum, $s = 2$) $\beta = 1.7305$, $M_{\rm Page} = 0.7961\,M_0$, the evaporation time $0.335$ of GR's; the end of evaporation at $M = 1/4\Lambda$, $M/T = -\zeta(-1)$, the temperature one cutoff length from every horizon; a round ball's modular flow the turn about its edge | derived | Susskind–Uglum, Jacobson; the entropy bound $s(\Gamma n) > \Gamma nx$ (Zurek, Page); the greybody spectra with the corrugon and the stretch quantum as the gravitational channels; Casini–Huerta–Myers |
| 133 | simple connectivity of the leaf is the causal statement after OS (topological censorship) | derived | $\pi_1(\mathbb R\times\Sigma) = \pi_1(\Sigma)$; the leaf is $S^3$ (Theorem 14.1), so $\pi_1 = 0$; a horizon is the edge of a leaf (Cor 31.2), with nothing behind it; no energy condition |
| 134 | cosmic censorship under the cap: spherical dust forms no naked singularity, and the walled cap is reached only behind a horizon, so the maximal density is never visible | derived | the kernel's density cap (Prop 40.3); causality, $p \le \rho$; Ceiling–Flamm, $2M/R = (\Lambda R)^2$ at $\bar\rho = \sigma$, the step's $2M_1/M_0 = 1$; GR's naked LTB dust run through the cap |
| 154 | the Penrose inequality on the closed leaf for a non-overhanging region with a convex or mean-convex star-shaped throat: $\mathcal M_a(S_{\rm eq}) \ge \mathcal M_a(S_h) \ge \sqrt{A_h/16\pi}\,(1 - A_h/4\pi a^2)$ | derived | the Newton-flux identity $\mathrm{div}(-T_1\nabla u) = R(\nu\cdot\hat w)$ on any hypersurface; Minkowski + isoperimetric |
| 155 | Wald's charge on the Flamm horizon is $TS = M/2$; inside every static star the Komar charge is $F(m + 4\pi r^3p_r) = (m + 4\pi r^3p_r)/j$, exactly $m(r)$ for the uniform star | derived | the full turn in the plane of the advance (§30); the lapse as tilt times focusing (§83) with TOV; $j = 1/F$ (R3) |
| 156 | horizon shear freezes at the wall: $\ell(\ell + 1) \le (2GM\Lambda)^2 = 6S$, so the quadrupole freezes at $S = 1$ nat, $M = 2\sqrt6\,M_{\rm end}$ | derived | $G\Lambda^2 = 6\pi$, $S = 4\pi GM^2$ |
| 157 | no gravitational-wave echoes: the horizon reflects nothing | derived (a prediction) | smooth horizon, no firewall (§64.3 #6); the infalling mode far below the wall |

## §41. ER=EPR and the Page curve

**Proposition 41.1 (the bridge is one leaf).** [E4] The Schwarzschild slice embeds as the Flamm
paraboloid, $\rho(Z) = 2M + Z^2/8M$ for all $Z$ (Proposition 30.1): real-analytic, two sheets on
one connected leaf, vertex curvature $1/4M = \kappa$. $A(Z) = 4\pi\rho^2$ is stationary only at
$Z = 0$, where $A'' = 8\pi(\rho'^2 + \rho\rho'') = 4\pi$, and each side is foliated by
mean-convex spheres: the throat is the only closed minimal surface. `test_273` P3.

**Proposition 41.2 (area/4G is entanglement).** [E4/OS] Gravity is induced by the corrugation
measure, $1/16\pi G = c_1\Lambda^2$ (§§34k–34l), so the leading cutoff-regulated entanglement
entropy of the corrugation across any surface is $\mathrm{Area}/4G$; across the throat it is
$4\pi M^2/G$. This is Susskind–Uglum's and Jacobson's result, native here. There is one entropy:
$G$ comes from the corrugation alone (Corollary 34k.2), so no other field brings Kabat's
contact term.

**The ball's modular flow is a turn.** [E4/OS] The Möbius map of $E^4$ that sends a ball $B^3(R)$ on a leaf to the
half-space $\{x' > 0\}$ is conformal, $\Omega(X_1)\Omega(X_2)/\lvert Y_1 - Y_2\rvert^2 = 1/\lvert X_1 - X_2\rvert^2$; it carries
the line through the ball's centre along the advance to the circle $x'^2 + w'^2 = R^2$, and it pulls the wedge's
rotation $x'\partial_{w'} - w'\partial_{x'}$ back to $\frac{R^2 - \lvert x\rvert^2}{2R}\,\partial_w$ on the leaf. That is Casini,
Huerta and Myers's modular Hamiltonian for a ball: the turn of the plane of the advance about the ball's edge
(`test_3021` P6; a point outside the ball lands in the other wedge, control). So for a round ball the modular flow, and
with it Proposition 41.2's entanglement, is the same turn as at the throat.

**Proposition 41.3 (the Page curve).** [OS] The two saddles are the empty cut, whose entropy is
the radiation's, and the throat, $S_2 = A/4G$. Let $\beta$ be the radiation's entropy per unit of
area entropy lost, $\beta = dS_{\rm rad}/(-dS_{\rm BH}) = T\dot S_{\rm rad}/P$. For massless quanta
$\beta$ depends only on the species: the greybody factors depend on $M\omega$ alone and
$T = 1/8\pi M$. So $S_1 = \beta(A_0 - A)/4G$, and $S = \min(S_1, S_2)$ exchanges at
$A = \beta A_0/(1 + \beta)$:
$$M_{\rm Page} = \sqrt{\frac{\beta}{1 + \beta}}\,M_0, \qquad \frac{t_{\rm Page}}{\tau} = 1 - \Big(\frac{\beta}{1 + \beta}\Big)^{3/2},$$
where the entropy peaks at $\beta/(1 + \beta)$ of the initial area entropy. (`test_654` P1)
- **$\beta > 1$, mode by mode.** A mode at $x = \omega/T$ leaves with occupation $\Gamma n$, where $0 < \Gamma \le 1$
  by flux conservation and $n$ is the Bose or Fermi occupation. The entropy it carries exceeds its energy over $T$:
  $s(\Gamma n) > \Gamma nx$. At $\Gamma = 1$ this is $s_B = \ln(1 + n) + nx$ and $s_F = -\ln(1 - n) + nx$, and $s$ is
  concave with $s(0) = 0$, so it holds for every $\Gamma$. Hence $\dot S_{\rm rad} > P/T$, $\beta > 1$ strictly, and
  $M_{\rm Page} > M_0/\sqrt2$ (Zurek 1982; Page 1983). $\beta = 1$ takes the radiation's entropy to be the area lost.
  That is the reversible limit of a hole in a bath at its own temperature. On the closed leaf there is no bath
  (§41.4): the radiation streams out into the growing leaf. Blackbody emission gives $\beta = 4/3$ exactly, for bosons
  and fermions alike, so $M_{\rm Page} = \sqrt{4/7}\,M_0 = 0.756\,M_0$. (P2–P3)
- **The leaf's channels.** The hosted fields radiate as in GR (Page 1976, 1983): photons with $\beta = 1.5003$, and
  each two-component neutrino lighter than $T$ with $\beta = 1.6390$. The gravitational channels are the corrugation's
  two kinds of quantum.
  - Gravity is induced by one corrugation field (§34j, Remark 34j.8), and it radiates in two ways: its single quanta, and
    the stretch quantum, the corrugation pair bound through the leaf's own metric (Remark 34k.4).
  - The single corrugon moves at $c$ on the induced metric (Remark 34j.7) and is conformally coupled (`test_262`). On the
    Flamm exterior $R = 0$, so it radiates as one massless $s = 0$ field: $M^2P = 7.44\times10^{-5}$ and $\beta = 1.854$.
  - The stretch quantum radiates as a massless helicity-2 field with general relativity's greybody factors:
    $M^2P = 3.84\times10^{-6}$ and $\beta = 1.348$ (Page 1976, 1983).
  - The corrugation is the field whose entanglement across the throat is $A/4G$ (Proposition 41.2). The full turn (§30)
    makes every channel thermal at $\kappa/2\pi$.
- **The turnover on the leaf.**
  - A hole radiating photons, the corrugon and the stretch quantum, with $T$ below every neutrino mass:
    $\beta = 1.7305$, $M_{\rm Page} = 0.7961\,M_0$ and $t_{\rm Page} = 0.4955\,\tau$.
  - With the lightest neutrino flavour massless, $\beta = 1.6918$ ($0.7928\,M_0$); with all three massless,
    $\beta = 1.6676$ ($0.7907\,M_0$).
  - GR's photons and gravitons give Page's $\beta = 1.4847$, $0.773\,M_0$ and $0.5381\,\tau$ (Page 2013), which the
    same computation reproduces. (P4–P7; `test_707` P9)
- **The evaporation rate.** The corrugon's one scalar mode carries more power than the two helicities. Photons, the
  corrugon and the stretch quantum give $M^2P = 1.119\times10^{-4}$, against $3.75\times10^{-5}$ for GR's photons and
  gravitons, so a hole radiating only these evaporates in $0.335$ of GR's time. (P7; `test_707` P9)

**§41.4 The closed universe, pinch-off, and the thermofield double.**
- KS's closed universe carries a full Hilbert space. Gravity is induced and the topology is fixed (§35a), so the
  measure runs over the leaf and its matter alone; the one-dimensional Hilbert space that gravity's sum over metrics and
  topologies gives a closed universe belongs to that sum. OS builds the matter Hilbert space on the compact leaf,
  which the hole and its radiation share with no bath.
- A smooth family of embedded leaves stays connected, and $W_3 = 2\pi^2$ is pinned (`test_260`), so the leaf keeps
  everything while $M > 0$: nothing leaves through a baby universe.
- OS in the advance, around the throat, prepares the thermofield double, with $\beta = 8\pi M$
  from Proposition 30.1's cap periodicity. $Z \mapsto -Z$ swaps the two sides; with complex
  conjugation it is the modular conjugation, which is antilinear and distinct from the OS reflection.
  Tracing out one sheet leaves the other thermal at
  $\beta = 2\pi/\kappa$.

**Proposition 41.5 (the end of evaporation).** [E4/OS] *As $M \to 0$ the vertex curvature $1/4M$
diverges, so the ceiling sets the end. The throat's curvature reaches $\Lambda$ at
$M_{\rm end} = 1/4\Lambda \approx 0.058\,m_P$, where $T_{\rm end} = \Lambda/2\pi$, the throat's
entropy is $S = 1/24$ nat and $M_{\rm end}/T_{\rm end} = 1/12$; both are exact, and $\Lambda$
cancels from both. The hole runs out of quanta first: $M = T$ at $2\sqrt3\,M_{\rm end} \approx
0.20\,m_P$, where $S = \tfrac12$ nat, and $S = 1$ nat at $2\sqrt6\,M_{\rm end} \approx 0.28\,m_P$,
with vertex curvature $0.29\Lambda$ and $0.20\Lambda$. No throat is lighter than $M_{\rm end}$, so an emission that would
leave less ends the hole: the band $M - M_{\rm end} < \omega \le M$ of the spectrum is the ending channel, present at every mass
and the whole spectrum at $M_{\rm end}$. With energy conserved and the rates positive (Parikh–Wilczek, weight
$e^{S(M - \omega) - S(M)}$), the ending rate has a positive minimum on $[M_{\rm end}, M_0]$, so with probability one the hole ends
in a final burst that carries all it has left, and no remnant remains: the Page curve has returned the information.*
In GR the semiclassical description runs into the Planck scale at the last step; in KS the throat's curvature never
exceeds the ceiling, and a hole at the ceiling has only the ending channel. `test_290`, `test_292`, `test_702` (the ending
band is 61% of the spectrum at $M = T$; with it removed every history stalls at the ceiling).

The same temperature stands one cutoff length from every horizon. Near the throat the Flamm height is the proper
distance $\rho$ from the horizon and the local temperature is $T_H/N = 1/2\pi\rho$, so at $\rho = 1/\Lambda$ it is
$\Lambda/2\pi = T_{\rm end}$ for every hole large against the cutoff: 't Hooft's brick wall, at the wall (`test_3033` P6,
from the exact lapse at $M = 10^4$, to $2\times10^{-11}$).

*See also §58, §62, §64, §65, §68.*

---

## §75. Simple connectivity is causal: one sentence in two signatures — Holds
*"Simply connected" on the leaf and "the light-cone relations stay unbroken" after OS are the same statement.*

### §75.1 The statement
- [E4] Every loop on the leaf contracts to a point: $\pi_1(S^3) = 0$.
- [OS] The reconstruction returns $\mathbb R \times S^3$, and for any product spacetime
  $\pi_1(\mathbb R\times\Sigma) = \pi_1(\Sigma)$. So every causal curve between two events can be deformed
  into every other: light never reaches an observer by topologically different routes.
- These are one property read in the two signatures. The converse shows what it means. On a leaf
  with $\pi_1 \ne 0$ (a 3-torus, say), light from one source reaches an observer along routes that
  wind differently, once it has had time to go round, and the same object is seen more than once.

### §75.2 The test
Multiple imaging from cosmic topology shows up as matched circles in the microwave background.
WMAP's and Planck's searches found none (Planck 2013 XXVI; Planck 2015 XVIII). The leaf is $S^3$, so
there is nothing to find: an exclusion, and so a prediction, and the searches agree.

### §75.3 Mainstream GR found the same link from the other side
- **Topological censorship** (Friedman, Schleich and Witt, 1993). In a globally hyperbolic,
  asymptotically flat spacetime with the null energy condition, every causal curve from past to
  future null infinity is homotopic to a trivial one: the region observers can communicate with is
  simply connected, and nontrivial topology hides behind horizons. Krasnikov (2010) points to a
  gap in the original proof. KS's statement is stronger and direct: the leaf is $S^3$, and a horizon is the edge of a leaf
  (Corollary 31.2), so there is nothing behind one to hide topology, and no energy condition enters.
- **Wormhole time machines** (Morris, Thorne and Yurtsever, 1988). The standard route to closed timelike
  curves needs a spatial handle, a slice that is not simply connected. A simply connected leaf
  removes it, with the monotone advance removing the rest (Corollary 3.3; Gödel and van Stockum
  excluded).

### §75.4 Poincaré
- [M] He defined the fundamental group, the notion that every loop contracts, in *Analysis Situs*
  (1895), and asked in 1904 whether a closed simply connected 3-manifold must be $S^3$. Perelman proved
  it (2002–2003). KS reaches $S^3$ by a different question, which closed leaves fit in $E^4$ under
  realizability; the object is the same.
- [M] In 1905–06 he wrote the Lorentz transformations as rotations of a four-dimensional space with
  $x_4 = ict$. $SO(4)$ and the Lorentz group are two real forms of $SO(4,\mathbb C)$, each with $\pi_1 = \mathbb Z_2$,
  and their simply connected covers $SU(2)\times SU(2)$ and $SL(2,\mathbb C)$ are the spinor groups of the two
  signatures. So the leaf's unique spin structure ($H^1(S^3;\mathbb Z_2) = 0$, §53) is also one statement in
  both: the loops and the spinors cross OS together.
- His *Science and Hypothesis* (1902) held that geometry is a convention, so physics can always be
  written in Euclidean geometry; Einstein held that it is empirical. KS takes the Euclidean arena as
  forced, by realizability and the reconstruction, and testable through its exclusions.

---

## §76. Cosmic censorship in KS: no singularity, and the walled cap is reached only behind a horizon — Holds (`test_313`, `test_703`)
*The pieces are in canon; this puts them together and runs them on GR's textbook counterexample.*

### §76.1 The statement
- [E4/OS] **No singularity forms.** The kernel caps every energy density below $\sigma$ (Proposition 40.3),
  so no density, and no curvature, diverges. Causality bounds the pressure by the density:
  matter's sound speed is within the four-speed budget, so $dp/d\rho \le 1$ from $p = 0$ at $\rho = 0$ and $p \le \rho$. Every principal
  stress then lies between $-\sigma$ and $\sigma$, so the Ricci curvature is bounded. In spherical symmetry the Weyl
  part is set by the stresses and $m/R^3 = \tfrac{4\pi}3\bar\rho < \tfrac{4\pi}3\sigma$. For collapsing dust, with
  $\mu = m/R^3$, $R_{abcd}R^{abcd} = 48\mu^2 - 128\pi\mu\rho + 192\pi^2\rho^2$ is a positive definite form, so on the box
  $0 \le \mu \le \tfrac{4\pi}3\sigma$, $0 \le \rho \le \sigma$ its maximum is at a vertex: $R_{abcd}R^{abcd} < 192\pi^2\sigma^2$, the
  sharp supremum (`test_615` P6–P7).
- [OS] **Ceiling–Flamm in mean-density form.** A spherical region of areal radius $R$ and mean density
  $\bar\rho$ has $2M/R = \tfrac{8\pi}3\bar\rho R^2$; at $\bar\rho = \sigma = 9/4$ this is exactly $(\Lambda R)^2$. So a region at
  the ceiling turns the leaf edge-on, a horizon, once $R \ge 1/\Lambda$, and a region of mean density $\bar\rho$ once
  $R \ge \sqrt{\sigma/\bar\rho}/\Lambda$ (`test_313` P1).
- [E4/OS] **The walled cap is reached only behind a horizon.** The measure is over the corrugation below the wall
  (Theorem 34k.10), so the kernel has to be positive on the walled modes, $\lvert k\rvert \le \Lambda$, not at every point;
  pointwise $K > 0$ is sufficient. Let marginally bound spherical dust, on its own flat proper-time leaves
  (Proposition 29.1), have no trapped sphere of areal radius $r_0$ or more: $2m(R) < \max(R, r_0)$. In each sector of the
  unitary Hankel transform Cauchy–Schwarz bounds the spherical mean of $g^2$ on the sphere of radius $R$ by
  $B(R) = (\Lambda^3/2\pi^2)\max_l X^{-3}\int_0^Xj_l^2x^2dx$ ($X = \Lambda R$), and integrating by parts against $dm$ gives
  $\int\rho g^2 \le c(\Lambda r_0)\,\sigma\int g^2$ for every walled $g = \partial_\tau f$, with $c(0) = 0.169$ (exactly
  $\tfrac16$ in the $l = 0$ sector, from $\int_0^\infty(u - \sin u)u^{-3}du = \pi/4$), $c(1) = 0.173$, and $c < 1$ for
  $\Lambda r_0 \le 14.0$. So the advance stiffness stays positive on every walled mode until a sphere of radius about
  $4.5\pi\ell$ is trapped (`test_703` P1–P5, C2). One length does both jobs: $\ell$ is the finest scale the walled modes
  resolve and the radius at which ceiling density traps.
- **Together:** nothing ever diverges, and the maximal density is never visible: the cap is reached only behind a
  horizon. Penrose's conjecture allows singularities so long as they are clothed; KS has none, and in spherical symmetry
  the wall clothes its cap.

### §76.2 GR's counterexample, run through KS
- [OS] **In GR** (Eardley–Smarr 1979, Christodoulou 1984): marginally bound Lemaître–Tolman–Bondi dust with
  $\rho_0(r) = \rho_c(1 - r^2/L^2)$. Shells crash at $t_c(r) = \sqrt{2r^3/9M(r)}$, later outward, and shell $r$'s
  apparent horizon forms at $t_c(r) - 4M(r)/3$. For a cloud smaller than its free-fall scale every
  horizon forms after the central crash, so the central singularity is globally naked; a large cloud
  of the same profile is trapped first and covers it (`test_313` P2, three clouds and one covered).
- [OS] **In KS:** general relativity's pointwise central density meets $\sigma$ at $t^* = t_c(0)(1 - \sqrt{\rho_c/\sigma})$,
  with every shell untrapped ($2M/R \le 0.1$; P3, to $10^{-8}$), and that is not where the measure ends. The small
  cloud's whole mass is $0.013211$, so no sphere of radius $\ell$ or more is ever trapped ($2M/\ell = 0.115$), and
  gathered at one point it would take $0.81\%$ of the advance stiffness from any walled mode. The measure and its
  reconstruction exist through $t_c(0)$: along general relativity's own profile the central density reaches $10^{10}$ while
  the walled form stays at $0.0167$. Run as walled dust, every shell passes the centre and the cloud re-expands. The same
  profile scaled up by $300$ ($M = 3.96$), naked in general relativity, meets the walled cap only while a sphere of radius
  at least $14.5\ell$ is trapped (`test_703` P6–P8, C1).

### §76.3 At the ceiling, and beyond spherical symmetry
- The cap is reached only behind a horizon (§76.1), and the hole ends in Proposition 41.5's final burst.
- Beyond spherical symmetry the mean-density form becomes a hoop statement, Thorne's hoop conjecture in KS's form
  (ledger row 25).

---

## §105. Black holes: Penrose on the closed leaf, the Noether charges, the freeze-out at one nat, and no echoes — Holds (`test_3020`, `test_3024`, `test_3028`, `test_3029`)
*Checked here: the Newton-flux identity, the Komar law and the freeze-out by hand.*

### §105.1 The Newton flux on any hypersurface [E4]
For any hypersurface of $E^4$, with height $u = X\cdot\hat w$ along the advance and $T_1 = Hg - K$ (divergence-free by
Codazzi), $\nabla^2u = -K(\nu\cdot\hat w)$, so
$$\mathrm{div}\big(-T_1\nabla u\big) = 2\sigma_2(K)\,(\nu\cdot\hat w) = R\,(\nu\cdot\hat w):$$
Lam's identity (§64.3 #1) with no symmetry and no graph.

### §105.2 Penrose on the closed leaf [E4]
**Theorem 105.1.** *Let $\Omega$ be a non-overhanging region ($\nu\cdot\hat w \ge 0$) of the closed leaf, with $R = 16\pi G\rho + 6/a^2$,
bounded by vertical-tangent sections $S_h$ (a throat) and $S_{\rm eq}$. With*
$$\mathcal M_a(S) = \frac1{16\pi}\oint_S H\,dA - \frac3{8\pi a^2}V_{\rm flat}(S), \qquad \mathcal M_a(S_{\rm eq}) - \mathcal M_a(S_h) = G\int_\Omega\rho\,(\nu\cdot\hat w)\,dV \ge 0,$$
*and for a convex, or mean-convex star-shaped, throat Minkowski's inequality and the isoperimetric inequality point the
same way, so*
$$\mathcal M_a(S_{\rm eq}) \ge \mathcal M_a(S_h) \ge \sqrt{\frac{A_h}{16\pi}}\Big(1 - \frac{A_h}{4\pi a^2}\Big),$$
*with equality only for a round throat and no matter (Kottler).* (`test_3024`; triaxial throats included) The Penrose
inequality on general closed leaves is ledger row 57.

### §105.3 Wald's and Komar's charges [E4/OS]
- The Wick-rotated Killing generator is the rotation $\kappa(X\partial_Y - Y\partial_X)$ in the plane of the advance (§30). Its
  Wald charge on the bifurcation sphere is $\kappa A/8\pi G = TS = M/2$.
- Inside any static star, the lapse is the tilt times the focusing, $N = \cos\alpha\,F$ (§83), with $F = 1/j$ (Proposition
  33.3), and TOV gives $N'/N = G(m + 4\pi r^3p_r)/(r^2\cos^2\alpha)$. So
  $$Q_{\rm Komar}(r) = F(r)\big(m(r) + 4\pi r^3p_r(r)\big) = \frac{m + 4\pi r^3p_r}{j}, \qquad \frac{dQ_{\rm Komar}}{dr} = 4\pi r^2F\,(\rho + p_r + 2p_t),$$
  with $p_r$ and $p_t$ the radial and tangential pressures (equal for a perfect fluid),
  and for the uniform star $Q_{\rm Komar}(r) = m(r)$ exactly. One focusing factor slows the clocks, weights frame dragging
  and weights the active mass.

### §105.4 Horizon shear freezes at one nat [E4]
Horizon modes with $\ell(\ell + 1) > (2GM\Lambda)^2$ lie above the wall, and with $G\Lambda^2 = 6\pi$ and $S = 4\pi GM^2$ that bound is $6S$.
So the quadrupole freezes at $S = 1$ nat, $M = 2\sqrt6\,M_{\rm end}$: W3's one-nat threshold, where the last quanta go (§58.5,
Proposition 41.5). (`test_3028`)

### §105.5 No echoes [OS]
The horizon is smooth, with no firewall (§64.3 #6), and an infalling mode at the horizon of a $30M_\odot$ hole sits at
$k/\Lambda \sim 3\times10^{-41}$, far below the wall. Nothing reflects there, so KS predicts no gravitational-wave echoes after
ringdown. For contrast, a reflecting wall at one cutoff length would echo after $8GM\ln(4GM\Lambda) + 2GM(1 - 2\ln2)$, about
0.11 s at $30M_\odot$ (`test_3029`).

---

# Part 17 — The plane of the advance

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 37 | $i$ is the quarter turn in the advance–leaf plane | derived | (i) the plane rotation (§46); (ii) $I = \hat eN \in \mathrm{Cl}(4,0)$, $I^2 = -1$, $w\tilde w = dl^2 + dn^2$; (iii) OS, $\tau = it$ |
| 126 | $i$, mass and the advance: mass is reach along the advance; the photon's 2-form is scale-blind | derived | the budget $u_w = m/E$ (§2); the fermion kernel's $m\gamma_4$ (Prop 4b.2); the lift's slope $\Phi_N = -\tfrac12\lvert\nabla w\rvert^2$ (Remark 25.8); Hodge scaling (Cor 2.5) |
| 158 | CPT exact, with the leaf-frame wall: $-I_4$ is a rotation of $E^4$, $U_+(\pi) = \gamma_5$, $U_+(\pi)U_-(\pi) = -I$ | derived (a prediction) | Jost's argument in $E^4$; the wall is invariant under $k \to -k$ |
| 179 | every stationary temperature is one over the circumference of the observer's Euclidean circle: Unruh, Gibbons–Hawking, Deser–Levin ($T = \sqrt{T_U^2 + T_{GH}^2} = T_{GH}/\cos\chi$), the observer hovering at a horizon | derived | the full turn (§30); the circle in flat $E^4$, on $S^4(\ell)$, on the stack with its weight |

## §46. The plane of the advance: $i$ is the quarter turn — Holds
[E4] Take the 2-plane spanned by an observer's normal (their advance) and a leaf direction. It
is a real plane in $E^4$, and $i$ is the quarter turn in it. The advance is the one direction the
observer does not exist in, so they can only write it with $i$; [OS] $\tau = it$ is exactly that
bookkeeping. The $i$ does not mean imaginary. It means perpendicular to your existence.

One rotation in that plane, by the angle $\theta$ between the observer's normal and the leaf's
normal at a point, does all of this:
- **The mass shell.** The four-speed budget is unit length in the plane, $u_w = \cos\theta$,
  $u_\perp = \sin\theta$, and $u_w^2 + u_\perp^2 = 1$ is $E^2 = m^2 + p^2$ (§2, `test_300` P1).
- **The lapse.** The share along my normal, $\cos\theta$, is my clock rate: Remark 28.4's
  advance–normal overlap, Proposition 25.7's $\sqrt f$.
- **The horizon.** At the quarter turn the leaf is edge-on to my advance and my time does not
  reach there. Every horizon is this one statement:
  - the Flamm turning point $R' = 0$ (Remark 28.4), the black hole's horizon;
  - the slope wall $\lvert\nabla f\rvert = 1$, where the continued leaf goes null (Remark 5.5,
    Paper IV), and the ceiling-density ball larger than one cutoff length, around which the leaf has already turned (Remark 34j.10);
  - **de Sitter's static horizon.** On the reflection leaf $S^3(\ell)$ the overlap of the
    normals at polar angle $\chi$ is $\hat n(\chi)\cdot\hat n(0) = \cos\chi$, which is exactly the
    static-patch lapse $\sqrt{1-R^2/\ell^2}$ with $R = \ell\sin\chi$. The horizon is $\chi = \pi/2$.
- **The Lorentzian minus sign.** [OS] It is $i^2$, perpendicular twice: $d\tau^2 \to (i\,dt)^2 = -dt^2$.
- **Past the quarter turn.** $\cos\theta < 0$, heading to $i\cdot i = -1$ at $180°$. [OS] This
  is the reversed Killing time GR gives on the far side of a bifurcation surface: past the Flamm
  throat is the second sheet (Proposition 41.1), Kruskal's other exterior; past $\chi = \pi/2$ is
  the antipodal static patch.
- **What GR calls the inside.** $\sqrt{1-2M/r} = i\sqrt{2M/r-1}$: past the quarter turn the radial direction points
  along my perpendicular, which is GR's "$r$ becomes timelike". In KS that region is on no static leaf: the static
  leaf caps at the horizon (Theorem 28.2) and continues through the throat to the second sheet (Proposition 41.1),
  and collapsing matter's own leaves, labelled by its proper time, run through $r = 2M$ (Proposition 29.1), and the
  density cap stops the collapse (Corollary 29.2).

**Equivalence.** Past my horizon is $E^4$ for me: my normal has no forward share there, so none of
my time is there. An observer sitting at my horizon has their own normal and their own patch,
and says the same about where I am. Every observer's patch is the same construction, an OS along
their own advance, and de Sitter's symmetry carries one patch to another: its boosts are
Proposition 4a.2c's maps that tilt the reflection leaf, a pure $\ell = 1$ restacking. One leaf;
each observer's time is their own normal; all the patches are equivalent. This is the geometric
form of de Sitter's static-patch complementarity, with no observer privileged.

**The window.** For each observer, Lorentzian physics lives between the wall (below $1/\Lambda$)
and their horizon (past the quarter turn).

**Every stationary temperature is a circumference.** [E4/OS] A stationary observer's Euclidean orbit is a circle in
the plane of the advance, and the full turn (§30) makes the observer's temperature one over that circle's
circumference (`test_3021` P1, P3, P4):
- *Unruh.* Uniform acceleration $a$ in flat $E^4$ is the circle $x^2 + w^2 = a^{-2}$, so $T_U = a/2\pi$. The chord
  between two of its points is $(4/a^2)\sin^2(\Delta\theta/2)$, and the image sum $\sum_k(z + ik\beta)^{-2} =
  (\pi/\beta)^2/\sinh^2(\pi z/\beta)$ is the KMS form at $\beta = 2\pi/a$.
- *Gibbons–Hawking.* The geodesic observer of de Sitter's Euclidean section $S^4(\ell)$ orbits a great circle:
  $T_{GH} = 1/2\pi\ell$.
- *Deser–Levin.* An observer held at acceleration $a$ in de Sitter orbits a small circle at latitude $\chi$,
  $\tan\chi = a\ell$, of circumference $2\pi\ell\cos\chi$:
  $$T = \frac{T_{GH}}{\cos\chi} = \sqrt{T_U^2 + T_{GH}^2}.$$
  On the stack, with Proposition 4a.2c's weight $\Omega$, the observer at radius $r_0 = \ell e^{-\sigma_0}$ has geodesic
  acceleration $(1/\Omega)\,d\ln(r\Omega)/dr = \sinh\sigma_0/\ell = \tan\chi/\ell$ and $\kappa_{\rm eff} = 1/\Omega r_0 =
  \sqrt{a^2 + H^2}$. A detector carried there responds with the Planck spectrum at $T$ in detailed balance,
  $F(-\omega)/F(\omega) = e^{\omega/T}$, for the conformal, the $2G_P$ and the minimal leaf Green functions.
- *Hawking.* The observer hovering just outside a black hole's horizon is Unruh's, $T_U(a)/(T_H/N) \to 1$, and the
  horizon's own circle is the Flamm profile's osculating circle (Proposition 30.1).

Standard physics reaches these four temperatures by four calculations: Bogoliubov coefficients, de Sitter's mode sums,
Deser and Levin's embedding in five-dimensional Minkowski space, and Hawking's. Here they are one move.

**The Clifford form.** [E4] The same quarter turn is an element of the real Clifford algebra $\mathrm{Cl}(4,0)$ of
positive-definite $E^4$. With $N$ the unit normal and $\hat e$ a unit leaf direction, $I = \hat eN$ satisfies $I^2 = -1$ over
$\mathbb R$, with $\hat eI = N$ (a quarter turn off the leaf into the advance) and $NI = -\hat e$. For a step
$dX = dl\,\hat e + dn\,N$, the observer's reading $w = \hat e\,dX = dl + dn\,I$ lies in $\mathbb R\oplus\mathbb RI \cong \mathbb C$: the leaf
displacement on the real axis, the advance on the $I$ axis. Reversion is complex conjugation, $\tilde I = -I$, and
$w\tilde w = dl^2 + dn^2$ is the four-speed budget in $E^4$. The quarter turn, $dn = ic\,dt$ with $w\tilde w = (ic\,d\tau)^2$,
makes it the interval $c^2d\tau^2 = c^2dt^2 - dl^2$, and light, with $d\tau = 0$ ($u_w = 0$), is on its null cone
(`test_631` P1).

**The metric is the quarter turn's.** KS's proper time is the $E^4$ path length continued by the quarter
turn, $ds = ic\,d\tau$ (§2, Proposition 2.1a); its ratio to the leaf frame's time is the budget's share $u_w = d\tau/dt$, and
the photon is null at $u_w = 0$. The reflection
$\Theta = \delta - 2nn$ (Proposition 38.3's $R$) is a different object: its bilinear form gives a unit $E^4$ velocity
$g(u,u) = 1 - 2u_w^2$, which would put null at $u_w^2 = \tfrac12$.

---

## §47. Mass is reach along the advance — Holds (`test_303` P7)
[E4/OS] Mass is the advance component, in three independent places:
- **the budget:** $u_w = d\tau/dt = m/E$ (§2);
- **the fermion kernel:** the only chirality-off-diagonal piece of Proposition 4b.2's kernel is
  $m\gamma_4$, on the advance axis;
- **gravity:** $\Phi_N = -\tfrac12\lvert\nabla w\rvert^2$, the lift's slope (Remark 25.8). In vacuum this is the whole
  of Newton's potential. Inside matter it is the part from the mass inside $r$; the shells outside add
  $-4\pi G\int_r^R\rho\,r'dr'$, with no slope in the leaf, and the full lapse is the tilt times the focusing of
  radial light by $\rho + p$ (§83.3).

A massless field is one the advance cannot see: the photon's 2-form is scale-blind on the stack
(Corollary 2.5).

**What $\tfrac12K$ is.** In the collar, $\gamma^n(D+m) = \partial_n + \slashed D_Y + \tfrac12K + \gamma^nm$.
$\gamma^n\gamma^a$ and the identity are chirality-diagonal and $\gamma^n$ is off-diagonal (`test_303` P7), so
$\tfrac12K$ sits in a diagonal slot and the mass in the off-diagonal one. $\tfrac12K$ is a three-dimensional Dirac
mass for the leaf's operator $B = \slashed D_Y + \tfrac12K$, whose spectrum on the round leaf is lopsided,
$\{(k+3)/a,\ -k/a\}$: Proposition 4b.6's bias. The four-dimensional mass is Proposition 4b.2's $m\gamma_4$.

---

## §107. CPT is a rotation of $E^4$, and it is exact with the wall — Holds (`test_3022`)
*Checked here: the Spin(4) path and the two anticommutations by hand.*

- In $E^4$, $-I_4 = R_{14}(\pi)R_{23}(\pi)$ lies in the identity component of $SO(4)$. Along
  $U_\pm(\phi) = \exp(\tfrac\phi2\gamma_1\gamma_4)\exp(\pm\tfrac\phi2\gamma_2\gamma_3)$ it lifts to $\mathrm{Spin}(4)$ with $U_+(\pi) = \gamma_5$ and
  $U_+(\pi)U_-(\pi) = -I$: the half-turn is half of the full turn in the plane of the advance (§30, §46), and the sign is
  spin–statistics.
- A Euclidean measure invariant under this rotation becomes, through OS, a theory invariant under CPT: Jost's argument,
  which in $E^4$ is a rotation rather than a continuation.
- The leaf-frame wall cuts $\lvert\mathbf k\rvert \le \Lambda$ and is invariant under $k \to -k$, and $-I_4$ is in the Hurwitz lattice's point group
  (§109.4), so $-I_4$ preserves the walled measure even where
  boosts do not (Remark 4.3a). **CPT is exact**, a prediction with no exception at or above the wall. Jost's step uses
  the measure's reflection positivity as well as its $-I_4$ invariance; every sector has both except the interacting
  fermions on the Hurwitz lattice, whose overlap action is reflection positive free and in symmetric backgrounds, with
  the gauge average row 163's open part, and any $W(F_4)$-symmetric
  action keeps $-I_4$.
- On the closed leaf the same map is the rotation $\mathrm{diag}(+1, -1, -1, -1, -1)$ of $S^4(\ell)$, inside $SO(5) \subset SO^+(4,1)$.

---

# Part 18 — The quantum

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 32 | Thomas–Fermi on the leaf is exact to $25/12K^2$ (no $1/K$ term); $E = E_{\rm TF} - \tfrac5{48}\int R\rho + O(K)$ | derived | exact shell sums |
| 52 | the reflection amplitude that meets $\zeta$: the theta group's cusp scattering (a ratio of completed zetas; Selberg, Faddeev–Pavlov), against Zamolodchikov's, with the heat trace supplying the $\Gamma$ factor | lead (RH) | — |
| 123 | the node-to-lift map and its Jacobian | derived | the closed-leaf Gauss law inverted with $\ell = 1$ removed (its Green function); Jevicki–Sakita's collective-field Jacobian; zeta regularisation |
| 26 | the base's collapse rate: there is none. The particle is the node, and a measurement's outcome is the conditional wavefunction given the one leaf's configuration, at the rate the measuring interaction sets; no spontaneous noise and no spontaneous radiation, so the underground bounds are met at every sensitivity | derived (a prediction) | the node reading forced by no signalling (§108.3); Bohm's equations (§59); the conditional wavefunction (Dürr, Goldstein and Zanghì) |
| 124 | Schrödinger from the stack: the particle is the node, and the bundle's crossing density $\lvert\psi\rvert^2$ is the measure it is distributed by (the Born rule); one leaf, one outcome (no Many-Worlds) | derived | Madelung; de Broglie–Bohm (§59) |
| 159 | several nodes on one leaf: Fisher superadditivity on $(\Sigma^3)^N$; Tsirelson's bound; no signalling with the lift sourced configuration by configuration, where a gravitating collapsing bundle would signal ($\Delta\langle F^2\rangle = \tfrac14(F_L - F_R)^2$); the closed-leaf Diósi–Penrose energy is $\tfrac12(E - 2TS)[\Delta\zeta] = (G/3\pi a)\,\mathcal C_2[\Delta\zeta]$ | derived | the chain rule; Gisin–Polchinski; §104 |
| 160 | BMV gravitational entanglement positive | derived (a prediction) | the node reading: each configuration sources its own lift |

## §42. Liouville and point–wake duality

**§42.1 The field identification.** [E4] The leaf's conformal factor in cylinder variables is
$\sigma + \zeta$. So the lift $\zeta = \delta\ln a$ plays the Liouville field, and the tension's
volume term, $\propto e^{4\sigma}$, plays the Liouville wall. In four dimensions
$r^4\Delta^2 = (-\partial_u^2+\ell^2)(-\partial_u^2+(\ell+2)^2)$ is the flat Paneitz operator,
which the trace anomaly induces for a conformal factor (Riegert). On the reflection leaf
$$G_{\min} = \frac n{2(n^2-1)} = \frac1{2n} + 2\cdot\frac1{4n(n^2-1)},$$
the conformal piece plus twice the Paneitz piece (§4a.2c; `test_272`, `test_274`).
Zamolodchikov's reflection amplitude and $\zeta$'s gamma ratio are both unitary phases on the line, and they are
different functions; the amplitude that meets $\zeta$ is the theta group's cusp scattering, a ratio of completed zetas
(ledger row 52). The reflectionless mode well $-2\,\mathrm{sech}^2\sigma$ is §4a.2c's, distinct from the Liouville wall.

**§42.2 The shared $\sum n^3$.** [E4] The $c = 1$ free energy's $-1/240 = B_4/8$ is the
**genus-two** coefficient, multiplying $\mu^{-2}$; genus one is the logarithm. It matches the leaf
for a definite reason: $1/(4\sinh^2(t/2)) = \sum_n n\,e^{-nt}$ has $t^2$ coefficient
$\tfrac12\sum n^3 = \zeta(-3)/2 = 1/240$, the same regularised sum as the leaf's conformal Casimir
(Remark 34j.9). `test_289`.

**§42.3 Point and wake.** [E4] A worldline crosses the leaf at a point
($\dim\Gamma + \dim\Sigma - \dim E^4 = 0$). What it leaves on the leaf is its wake: the lift and
the corrugations. The two are descriptions of one object, so "particle or field" is a choice of
description. The $c = 1$ string's duality with free fermions is the precedent, with Das and
Jevicki's collective field in the role of the lift; here the closed-leaf Gauss law is the
statement that the lift is the collective field of the node density.

**Proposition 42.1 (the node-to-lift map).** [E4] *The closed-leaf Gauss law,
$(-\Delta_{S^3}-3)\zeta = 4\pi Ga^2\delta\rho$ (`test_271`; its $\ell = 1$ part is the restacking
gauge, so a closed leaf carries no net dipole), inverts to*
$$\zeta(\hat n) = \frac{4\pi G}{a}\sum_I m_I\,\mathcal G\big(\chi(\hat n,\hat n_I)\big), \qquad
\mathcal G(\chi) = \frac{(\pi-\chi)\cos2\chi}{4\pi^2\sin\chi} + \frac1{6\pi^2} - \frac{\cos\chi}{8\pi^2}.$$
*$\mathcal G$ is the Green function with the $\ell = 1$ part removed: a unit point source (pole
$1/4\pi\chi$), finite at the antipode, orthogonal to $\ell = 0$ and $\ell = 1$. Near each node
$\zeta \to Gm_I/r$: Newton, exactly. Conjugating by $\sin\chi$ turns the Gauss operator into the
one-dimensional $-(d^2/d\chi^2 + 4)$, with multiplier $n^2 - 4 = (\ell-1)(\ell+3)$. That is the
radial reduction, and it is how the $c = 1$ relation carries over to the leaf.* `test_293`.

**Theorem 42.2 (the Jacobian).** [E4/OS] *$E^4$ has no dynamics; there is only the measure, and
the node-to-lift map is a change of variables in it.*
- *Density to lift is linear, so its Jacobian is a constant,
  $\ln\det(-\Delta_{S^3}-3)\big|_{\ell\ge2} = -\zeta_L'(0) = 0.76862\ldots$ by zeta
  regularisation. It only normalises.*
- *Nodes to density, $\{\hat n_I\}\mapsto\rho$, carries the content. Its Jacobian
  (Jevicki–Sakita) gives the density's action on each leaf the term*
  $$\frac{\hbar^2}{8m}\int\frac{|\nabla\rho|^2}{\rho}\,dV,$$
  *the Fisher information of the node density. After OS it is the quantum pressure.*
- *For fermion nodes the Jacobian carries Pauli exclusion and becomes the Fermi pressure:
  $(\pi^2/6)\rho^3$ in one dimension, Das and Jevicki's cubic term, and
  $\tfrac3{10}(6\pi^2)^{2/3}\rho^{5/3}$ per spin state on the three-dimensional leaf.*

`test_296`: the constant by two routes; the Fisher term equal to the quantum-potential energy on
the closed leaf; a one-dimensional condensate's exact $N/2$; one-dimensional fermions' exact
$N^2/2$; Thomas–Fermi against the exact shell sum to $3\times10^{-5}$. The error is exact: with $N = \sum n^2$ and
$E = \sum n^2(n^2 - 1)/2$ over the filled shells $n \le K$, $E = K^5/10 + K^4/4 - K^2/4 - K/10$ and
$E_{TF} = (3N)^{5/3}/10$ exceeds it by the relative amount $25/12K^2 - 25/12K^3 + O(K^{-4})$, with no $1/K$ term because
the closed leaf has no boundary. The excess is $\tfrac5{48}\int R\rho$ with $R = 6$, to $O(K)$:
$E_{TF} - E - \tfrac5{48}\int R\rho = -K/1440 + O(1)$. It is the leaf's own spectrum, in two parts. Since
$E = \tfrac12\sum n^4 - N/2$ exactly, the levels' curvature shift $R/12$ gives $\tfrac1{12}\int R\rho = N/2$, the
leaf-curvature correction for fermion nodes, and the closed shells of degeneracy $n^2$ give the remaining $N/8$ (`test_623` P6;
S5 Proposition 5.2, `test_609` P8). The boson
term holds on any metric.

**§42.4 The four-way duality.** [E4] Write the stack as
$ds^2 = e^{2(\sigma+\zeta)}\big[(d\sigma + A_adx^a)^2 + \gamma_{ab}dx^adx^b\big]$. The connection
$(-\zeta, A_a)$ gives
$$E_a = -\partial_a\zeta - \partial_\sigma A_a, \qquad \mathbf B = \nabla\times\mathbf A .$$
- The lift is the gravitoelectric potential, the clock rate after OS (Proposition 25.7), and the
  slip is the gravitomagnetic potential, the velocity after OS (Remark 25.8). Inside matter the clock rate is
  the tilt times the focusing of radial light by $\rho + p$, GR's lapse exactly (§83.3), and its first order
  is the dent law's $\zeta$; Proposition 25.7's tilt alone is the case $\rho + p_r = 0$, vacuum and vacuum
  energy.
- Where nothing depends on the advance ($\partial_\sigma = 0$; stationary, after OS), the unit field has
  $u_\flat = e^{\sigma+\zeta}(d\sigma + A)$ and $u_\flat\wedge du_\flat = e^{2(\sigma+\zeta)}(d\sigma + A)\wedge F_{\rm mag}$ exactly, so $\mathbf B$ is
  the vorticity of the worldline congruence; that it is a vector is specific to $n = 3$ (§39.3) (`test_630` P4).
- At $O(J)$ the twist is pure gauge (Corollary 32.5). At $O(J^2)$ the dipole's shear,
  $T_{r\theta} = B_rB_\theta = -\frac{2J^2}{3r^6}\,\partial_\theta P_2$, is pure $\ell = 2$, as is the exact Kerr
  leaf's $O(a^2)$ curvature $-4Ma^2P_2/r^5$ (Theorem 32.3); the diagonal carries an $\ell = 0$ energy part.
- $\ell \ge 2$ acceleration excites the corrugations, with two polarisations at $c$ (§34ca).

`test_276`.

*See also §51, §58, §63, §65, §66, §67.*

---

## §43. The wavefunction

**Theorem 43.1 (Schrödinger from the stack).** [E4/OS/M] *Write $\psi = \sqrt\rho\,e^{iS}$.*
- *The modulus is the worldline bundle's crossing density. The bundle is the family of worldlines
  the phase guides, and its width is the wavefunction's spread. The particle is the node, a point
  of the leaf moving along one of them. Continuity keeps the crossing density equal to $|\psi|^2$,
  so a node distributed by the measure on one leaf is distributed by it on every leaf, and that is
  the Born rule.*
- *The phase is Theorem 9.1's Hamilton–Jacobi function, $u_\flat = -dS$. An irrotational bundle
  satisfies Frobenius at every width, so nothing geometric limits free spreading (`test_278` P1).*
- *The quantum term is Theorem 42.2's Jacobian: $|\nabla\psi|^2 = \rho|\nabla S|^2 +
  |\nabla\rho|^2/4\rho$ pointwise on the leaf, and $\int\rho Q\,dV$ with
  $Q = -(\hbar^2/2m)\,\Delta\sqrt\rho/\sqrt\rho$ equals Theorem 42.2's Fisher term, $(\hbar^2/8m)\int|\nabla\rho|^2/\rho\,dV$, on the closed leaf
  (`test_296` P2). [OS] In the non-relativistic limit the Hamilton–Jacobi equation becomes
  Madelung's, $\partial_tS + |\nabla S|^2/2m + V + Q = 0$.*

*So the classical congruence is the $\hbar\to0$ limit of the same picture, and the point–wake
duality of §42 is particle–wave duality.*

**Proposition 43.2 (one leaf, one outcome).** The leaf cannot split: $W_3$ is topological (§35a),
and splitting would need a jump of $2\pi^2$. The leaf is the physical reality and the Hilbert
space is built from it by OS, so the leaf has no branches and there are no Many-Worlds. The
wavefunction's branches are terms of $\psi$; the leaf carries one configuration of nodes, and its
lift is that configuration's (Proposition 42.1).

**§43.3 Measurement: the conditional wavefunction.** [E4/OS] *The particle is the node, and a
measurement's outcome is the conditional wavefunction of the measured system given the actual
configuration of everything else on the leaf. There is no fundamental collapse rate, no
spontaneous noise and no spontaneous radiation.* (`test_655`)
- **The node reading is forced.** The lift is sourced configuration by configuration: if the bundle
  $|\psi|^2$ gravitated and collapsed, the variance of a field Bob reads would depend on Alice's
  choice of basis, by $\tfrac14(F_L - F_R)^2$ (§108.3; Gisin 1990, Polchinski 1991). So what
  gravitates, and what the one leaf carries (Proposition 43.2), is the configuration: the particle
  is the node, and the bundle is the wavefunction that guides it. (P1)
- **Born's frequencies from deterministic nodes.** Nodes distributed by the measure, $|\psi|^2$, move
  along the bundle's worldlines with no randomness. They cannot cross, and they arrive in each
  outgoing packet with its weight $|c_k|^2$ (equivariance). The randomness of an outcome is
  where the node is under the measure the theory is built from, not a noise in the dynamics. (P2)
- **Effective collapse.** A measuring interaction correlates the system with an apparatus or an
  environment until the branches of the wavefunction have disjoint supports in configuration space. The
  leaf's actual configuration then lies in one branch, and the conditional wavefunction
  $\psi_Y(x) = \Psi(x, Y)$, with $Y$ the actual configuration of the rest, is that branch: the other
  branches' amplitudes at $Y$ fall as Gaussians in the pointer's separation (Dürr, Goldstein and
  Zanghì 1992). The electric or magnetic coupling correlates the nodes of the apparatus and its
  environment with the system, and that is the decoherence that separates the branches. The leaf's
  own geometry is not the bath: the lift follows its source and carries nothing away (§84.1). (P3;
  `test_3023` P4)
- **No fundamental rate.** The time to separate the branches is set by the measuring interaction,
  $t_c = (w/\lambda)\sqrt{\ln(\lvert c_-/c_+\rvert/\epsilon)}$ for a pointer of width $w$ coupled at
  $\lambda$; it holds no $G$, no mass and no $E_G$. In $E^4$ there is no rate at all, since a rate
  exists only after OS. (P4)
- **No spontaneous radiation.** The dynamics is the universal wavefunction's Schrödinger evolution
  with deterministic nodes, with no noise term. A localising noise of the Diósi–Penrose or GRW kind
  multiplies the density matrix by $e^{-(x - x')^2/4r^2}$ at each hit and raises $\langle p^2\rangle$
  at $L/2r^2$. Those kicks are what make charged particles radiate in the underground tests (Donadi et
  al. 2021; the Majorana Demonstrator, $R_0 > 2.54$ Å). The leaf has none, and an isolated crystal
  in its bound states emits nothing spontaneously, so the bound is met at every sensitivity: no
  smearing length is needed. A real stationary state's nodes are at rest. (P5)
- **Diósi–Penrose's energy is a cost, not a rate.** $E_G = \frac1{8\pi G}\int|\nabla(\Phi_A - \Phi_B)|^2\,dV$
  is the Dirichlet energy of the difference of two lifts, on the closed leaf $\tfrac12(E - 2TS)[\Delta\zeta]$
  (§108.4). Each configuration sources its own lift, so two branches with different mass
  configurations pick up different Newtonian phases: that is BMV's entanglement (§108.5). One leaf
  never carries two dents at the same place, because it carries one configuration.
- Nothing in a measurement approaches the light-cylinder wall of Proposition 7.2: rotating structure
  lives inside a leaf (Corollary 8.2).

**A prediction.** Spontaneous collapse radiation in the underground experiments, at any rate, would
contradict the leaf's dynamics. KS predicts a null result at every sensitivity.

*See also §58, §59, §65, §69, §70.*

---

## §59. de Broglie–Bohm on the stack — Holds
*No new computation: every step cites a tested result.*

**KS supplies every piece of Bohm's equations, with no added postulate.**
- **The foliation.** Bohmian mechanics needs a real foliation for many-particle guidance. In KS it
  is the leaf's history along the advance (Theorem 3.1). As in Bohm, quantum equilibrium hides it from local
  experiments: below the wall the measure is $SO(4)$-covariant and Lorentz invariance is reconstructed (Remark
  4.3a, Remark 34j.7). It is the frame least slip makes the matter's rest frame, the microwave
  background's (Remark 25.8).
- **The guidance law.** $u_\flat = -dS$ (Theorem 9.1) is the phase of $\psi = \sqrt\rho\,e^{iS}$
  (Theorem 43.1); [OS] its slip is the guidance velocity $\mathbf v = \nabla S/m$ (§42.4).
- **Bohm's quantum potential is the Jacobian.** $\int\rho Q\,dV = (\hbar^2/8m)\int\lvert\nabla\rho\rvert^2/\rho\,dV$
  is the node-to-density Jacobian (Theorem 42.2, `test_296` P2). Bohm took $Q$ from Schrödinger's
  equation; here it has a mechanical origin, a change of variables in the measure. By §58.1 it is
  the entropy production of Gaussian smoothing, and by §58.2 it gives Heisenberg.
- **Quantum equilibrium holds by construction.** The modulus is the crossing density and
  continuity keeps it equal to $\lvert\psi\rvert^2$ (Theorem 43.1). Bohmian mechanics has to
  postulate $\rho = \lvert\psi\rvert^2$ or derive it by relaxation (Valentini's H-theorem); KS
  needs neither.

**What the particle is.** The particle is the node (Theorem 43.1, §43.3). With Bohm's equations:
- Bohm's trajectories are the bundle's worldlines, distributed as $\lvert\psi\rvert^2$, each moving with
  $\mathbf v = \nabla S/m$: Madelung's fluid, made of worldlines. The node moves along one of them.
- The lift is sourced by the actual configuration of nodes, configuration by configuration
  (Proposition 42.1, §108.3): the gravitational wake. Bohm's wave is $(\rho, S)$, the guidance of
  the configuration.
- One outcome comes from there being one leaf with one configuration (Proposition 43.2): a
  measurement's result is the conditional wavefunction given that configuration (§43.3).

So KS has **Bohm's equations, with the node as the particle, quantum equilibrium as the measure, and
collapse as the conditional wavefunction** (§43.3).

**Equilibrium holds by construction, not by smoothing.** §58.1's smoothing raises the entropy of $\rho$; equilibrium is
the crossing density itself (Theorem 43.1).

**KS takes a side.** Interpretations share the equations by design and differ in what is real. KS has one leaf (no
Many-Worlds, Proposition 43.2), the node as the particle, and the conditional wavefunction in place of Copenhagen's
measurement postulate. It differs from spontaneous-collapse theories in a testable way: no spontaneous radiation
at any sensitivity (§43.3; Donadi et al.; the Majorana Demonstrator).

---

## §108. Several nodes on one leaf: Bell, no signalling, the closed-leaf Diósi–Penrose energy, and BMV — Holds (`test_3023`)
*Checked here: the signalling computation and the energy identity by hand, with $\mathcal C_2 = (3\pi a/2G)\int\zeta\,\delta\rho\,dV$.*

1. **Superadditivity.** On $(\Sigma^3)^N$, Fisher information is superadditive by the chain rule,
   $\mathcal I_1[P_2] = \mathcal I[\rho_A] + \int\rho_A\,\mathcal I_1[p(\cdot\,|\,x_1)]\,dV_1 \ge \mathcal I[\rho_A]$, and the quantum potential couples the nodes,
   $\partial_{x_2}Q_1 \ne 0$: Theorem 43.1's guidance for $N$ nodes is nonlocal.
2. **Bell.** Two nodes in the singlet reach Tsirelson's bound, $S_{\rm CHSH} = 2\sqrt2$, and OS's correlators carry no signal.
3. **The node reading and signalling.** If the bundle $\lvert\psi\rvert^2$ gravitated and collapsed, the variance of the field Bob
   measures would depend on Alice's choice, $\Delta\langle F^2\rangle = \tfrac14(F_L - F_R)^2 > 0$: a signal (Gisin 1990; Polchinski 1991).
   With the lift sourced configuration by configuration on one leaf (the node reading, §43) there is none.
4. **The closed-leaf Diósi–Penrose energy.** For two configurations,
   $$E_G^{\rm closed}(\rho_A - \rho_B) = (F - F_{\rm round})[\Delta\zeta] = \tfrac12(E - 2TS)[\Delta\zeta] = \frac{G}{3\pi a}\,\mathcal C_2[\Delta\zeta],$$
   zero on the $\ell = 1$ shifts (§104).
5. **BMV.** For two masses each in two places on one leaf, every configuration sources its own lift, so each branch pair
   picks up its own Newtonian phase and the masses entangle (concurrence to 1, entropy to $\ln2$); a gravitating bundle,
   as in Schrödinger–Newton, entangles nothing. **KS predicts positive BMV entanglement**, mediated
   as in GR by the stretch quantum's Newtonian field (Remark 34k.4).

---

# Part 19 — Shorter proofs

## §51. Shorter proofs — Hold
- **Remark 34j.9 by Euler–Maclaurin.** With
  $F(n) = n^3w(n^2-1)$:
  - the boundary term $-\tfrac{B_4}{4!}F'''(0) = \tfrac1{120}$ gives $\tfrac1{240a} = \zeta(-3)/2a$
    for every wall;
  - on $[1,\infty)$ the substitution $u^2 = n^2-1$ ($n\,dn = u\,du$) gives exactly
    $(u^2+1)u\,w(u^2)\,du$, the $W_0$ and $W_2$ rungs, with nothing at order $1/a$;
  - the interval $[0,1]$ below the lowest mode gives $\tfrac14$, that is
    $\tfrac1{8a} = \tfrac1{576\pi^2}\int R^2\,dV$.

  The sum is $31/(240a)$ for every wall, and the curvature-shift term lives entirely below the
  lowest mode. This proves `test_269`'s numerical "every wall" (`test_303` P2).
- **Proposition 4a.2d.** $h = \mathrm{sech}\,\sigma\,f$ turns Identity 3 into Identity 2 in
  one line (`test_303` P6).
- **§24.4a.** On a spherically symmetric base the $r$–shell connection components are
  umbilic, so with only the trace parts of $\tilde h$ both terms of $C_{rab}$ are pure trace and the
  trace-free projection removes them before any component algebra. This is why the trace parts
  "never enter".
- **Proposition 42.1.** $n/(n^2-4) = \tfrac12\big(1/(n-2) + 1/(n+2)\big)$; the logarithms
  cancel between the two shifted sums, leaving
  $\tfrac{\pi-\chi}2\cos2\chi + \tfrac13\sin\chi - \tfrac18\sin2\chi$, which over
  $2\pi^2\sin\chi$ is canon's $\mathcal G$ (`test_303` P5).

---

# Part 20 — Number and information

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 53 | RH: Weil's form is the Alexandrov–Fenchel deficit of the stack's form of pairs and ignitions, Pólya's kernel the round leaf; its negative squares number the quartets of zeros off the line; with RH (Alpöge, November 2026, Lean-certified) the form has exactly one positive direction | derived | Weil's criterion; Alexandrov–Fenchel as the Hodge index theorem; Bombieri's count; RH from Alpöge |
| 54 | the zeros' heights as free-fermion nodes (the zeros on the critical line by GRH, Alpöge 2026); the heights as a spectrum are row 199 | open | — |
| 199 | Weil's form turned: the correlator from $\xi$ with no zero supplied, reflection positive with RH; the reconstruction's Hamiltonian has the zeros' heights as its spectrum, the first to $7\times10^{-19}$ | derived | Osterwalder–Schrader; Lagarias's Euclidean partner; RH from Alpöge |
| 200 | the ladder counts the zeros off the line: $\kappa$ negative rungs of each parity, $2\kappa$ negative squares on the circle | derived | Stieltjes; Li; Heine |
| 55 | the step's half in $M_{\rm end}/T_{\rm end} = -\zeta(-1)$ is Euler–Maclaurin's half (the ratio from $\sum n$ directly) | lead | — |
| 125 | RH's structure on the stack: OS reflection is $s \leftrightarrow 1 - s$; $\zeta$ in the leaf's spectrum; primes from the ignition steps; the counterterm carries the zeros; every part of Weil's explicit formula has a home | derived | Connes; Berry–Keating |
| 128 | the wall is the step: maximum entropy under the hard bound; the endpoint ratios $1/12 = -\zeta(-1)$ and $1/24$ | derived | Shannon |
| 142 | Shannon and Dyson on the stack: the Fisher bound, the Gaussian measure as maximum entropy, the walled leaf continuous and discrete, the Paneitz kernel the four-dimensional Coulomb gas, Dyson's graviton | derived | de Bruijn's identity (Stam); Cramér–Rao; Shannon's maximum entropy; Shannon–Nyquist on the walled leaf; Dyson's log-gas at $\beta = 2$ |
| 170 | the lift's second variation: a positive Lévy measure of pairs and ignitions minus the continuum; the trivial zeros' term is $I_1(\ln x)$, the curvature offset reversed | derived | §54, §86; $-\Delta = D_0 - 1$ |

## §44. The zeta function on the stack

*The Hilbert–Pólya route, with a geometric basis. Weil's positivity on the stack is a signature: Weil's form is the
Alexandrov–Fenchel deficit of the stack's form of pairs and ignitions, and RH makes the deficit non-negative (§69.4–§69.5,
ledger row 53).*

**Proposition 44.1 (the reflection).** [E4] OS reflection is inversion through the reflection
leaf, $a \mapsto \ell^2/a$ (§4a.2c). Acting unitarily on the half-density,
$(U\phi)(a) = (\ell/a)\,\phi(\ell^2/a)$, it sends the Mellin transform to
$$M[U\phi](s) = \ell^{2s-1}M[\phi](1-s):$$
the reflection $s \leftrightarrow 1 - s$, with fixed line $\mathrm{Re}\,s = \tfrac12$. This is
Riemann's own mechanism, the theta inversion $t \mapsto 1/t$. The line's position is a
normalisation (with the stack's measure $a^3da$ it is $\mathrm{Re}\,s = 2$, $s\leftrightarrow4-s$);
the reflection is not. Symmetry alone gives mirror pairs, not the line. `test_287` P1.

**Proposition 44.2 ($\zeta$ in the leaf's spectrum).** [E4] *For the conformally coupled field on
$S^3(a)$, with frequencies $n/a$ and degeneracy $n^2$, the spectral zeta function is*
$$\sum_{n\ge1}n^2\Big(\frac na\Big)^{-2s} \;=\; a^{2s}\,\zeta(2s-2):$$
*Riemann's $\zeta$ is in the leaf's own spectrum.* The Casimir bridge is the same function: the
functional equation sends $\zeta(4) = \pi^4/90$ to $\zeta(-3) = 1/120$, and the conformal
zero-point sum regularises to $\zeta(-3)/2a = 1/240a$. The wall's curvature shift adds $1/8a$,
giving Remark 34j.9's $31/240a$, and §42.2's $c = 1$ coefficient is the same $\zeta(-3)$.
`test_273` P2, `test_287` P2.

**Proposition 44.3 (primes from the ignition steps).** [E4] *Modes ignite at leaves $a_n$; with
$\Lambda a_n = n$ the steps from the first are $\Delta\sigma_n = \ln n$, and unique factorisation
makes every step a sum of log-prime steps. Weighting each by $n^{-w}$, the step sum is
$\zeta(w) = \prod_p(1-p^{-w})^{-1}$, with its Euler product, and $-\zeta'/\zeta =
\sum\Lambda(n)n^{-w}$ gives the von Mangoldt weights.* The steps compose while the harmonics on
$S^3$ do not, and both are true. *Conditions:* the weight $n^{-w}$ is the Mellin transform across the stack (§54.4), and
exactness takes ignitions at exactly $n$, the stage operator's conformal levels (Proposition 4a.2d, §62), where §54.4's
$\zeta$ lives. On the slope's spectrum, $\Lambda a_n = \sqrt{n^2-1}$, the steps shift by $\tfrac12\ln(1-1/n^2) \approx -1/2n^2$,
which is the explicit formula's trivial-zeros term (§54.10).
`test_287` P3–P4.

**Proposition 44.4 (the counterterm carries the zeros).** [E4] *With $P(w) = \sum_pp^{-w}$,
$\zeta(w) = e^{P(w)}/\det_2$, where $\det_2 = \prod_p(1-p^{-w})e^{p^{-w}}$ is finite and non-zero
on $\mathrm{Re}\,w > \tfrac12$ whatever $\zeta$ does. So $P$ carries a logarithmic singularity at every
zero: the counterterm does not remove the zeros, it carries them.* `test_288`: $\det_2$ stays
finite at the first zero while $\mathrm{Re}\,P \to -\infty$.

**RH in KS** is therefore the statement that *the lift's response has no singularity for
$\mathrm{Re}\,w > \tfrac12$*: the dent built up by the ignitions up to $x$ stays within about
$\sqrt x$ of its smooth part. RH is proved (Alpöge, November 2026, through GRH, formalized in Lean), so this holds: the lift's response is
regular on the whole half-plane. The prime sum converges only to the right of the strip and exists inside it only by
extension. On the stack the positivity sits on the form of pairs and ignitions, where it is a signature: one positive
direction, Pólya's kernel, and the rest negative (§69.4–§69.5, row 53).

**§44.5 The remaining ingredients.**
- [OS] Reflection positivity gives a positive self-adjoint Hamiltonian, so its spectrum is real:
  the Hilbert–Pólya shape. Turned, Weil's form is reflection positive, and the reconstruction returns a Hamiltonian
  whose spectrum is exactly the zeros' heights (§54.8, ledger row 199). The heights as free-fermion nodes is ledger
  row 54.
- Least slip (Theorem 25.4) keeps the reflection exact: no slip phase mixes with the advance.
  With a "no zeros to the right of the line" result, the reflection then puts every zero on it.
- $-i\partial_\sigma$ has no self-adjoint extension on a half-line, and on an interval its spectra
  are evenly spaced, which the zeros are not. The operator needed is the dressed one, with the
  ignitions and the lift: the reconstruction of ledger row 199 is that operator, read from $\xi$'s turned correlator.

**The positivity on the right object (ledger row 53).** RH is proved (Alpöge, November 2026, through GRH, formalized in
Lean), and on the stack its positivity takes the form Weil's proof for curves gives it. Alexandrov–Fenchel is the convex-geometry form
of the Hodge index theorem (Khovanskii–Teissier), and the Hodge index theorem is what puts the
zeros on the line in Weil's proof for curves over finite fields, applied to the graph of the
Frobenius map on the curve paired with itself. In KS, Frobenius corresponds to the advance step by
$\ln p$, and the surface to the stack paired with itself. KS carries the reflection (Proposition 44.1), $\zeta$ in its
steps and its spectrum (Propositions 44.2–44.3), a self-adjoint generator, and two positivities, and the positivity has
Alexandrov–Fenchel's form: Weil's form is the deficit of the stack's form of pairs and ignitions, with Pólya's kernel as
the round body (§69.4). That form has one positive direction and is negative on the rest exactly when RH holds, and in
general its further positive directions number the quartets of zeros off the line (§69.5). With RH it has exactly one,
and the reflection, turned, is the reconstruction whose spectrum is the zeros' heights (§54.8). (The advance has an orientation, which after OS is the arrow of time. The
zeros' GUE statistics are Dyson's $\beta = 2$, which free-fermion nodes give through the Vandermonde with no argument
about time reversal (§58.6); the zeros' heights as those nodes is ledger row 54.)

*See also §54, §58, §62, §69.*

---

## §54. The explicit formula on the stack — Holds (`test_304`); Weil's positivity as the stack's signature (`test_664`, `test_693`)

*This is §44's Hilbert–Pólya route, with Connes' absorption spectrum and Berry–Keating's dilation, which is the
advance, plus a new link: every part of Weil's explicit formula has a home on the stack.*

### §54.1 Turning and stretching along the advance

[E4] On half-densities (Proposition 44.1), $s - \tfrac12 = \delta + i\gamma$ acts along the advance
$\sigma = \ln a$ as $e^{\delta\sigma}e^{i\gamma\sigma}$: $\gamma$ is turning in §46's plane and
$\delta$ is stretching along the advance. On the line a zero is pure turning at unit length, the
same rule as the four-speed budget: length fixed, only rotation allowed. Off the line a zero has a
real stretch along the advance, a Euclidean leak. [OS] The quarter turn is the OS step: a
self-adjoint generator, from reflection positivity, has real heights $\gamma$, and real heights
are zeros on the line.

### §54.2 One operation: the discrete sum minus its continuum
The Casimir term and $\zeta$ inside the strip come from the same Euler–Maclaurin
step, the discrete sum over ignitions minus its smooth continuum. Outside the strip, $\sum n^3$
minus the $W_0$ and $W_2$ integrals leaves $\zeta(-3)/2a$ (with §51's curvature shift); inside it,
$\sum_{n\le N}n^{-w}$ minus $N^{1-w}/(1-w)$ leaves $\zeta(w)$. In Weil's explicit formula the
continuum is the pole term.

### §54.3 The zeros see the ignitions (Landau 1911; `test_304` P1)
$$\sum_{0<\gamma\le T}\cos(\gamma\ln x) \;=\; -\frac T{2\pi}\,\frac{\Lambda(x)}{\sqrt x} \;+\; O(\log T).$$

With the first 200 zeros the sum is within 15% of this at every prime power up to 13 (ratios 0.90
to 1.01) and small at 6, 10 and 12. A scan along the advance puts the deepest dips at 0.693,
1.099, 1.387, 1.610, 1.946, 2.079, 2.197, 2.398 and 2.564, which are $\ln$ 2, 3, 4, 5, 7, 8, 9, 11
and 13. With 400 zeros: $-51.9$ against $-53.0$ at $x = 2$, $-78.9$ against $-79.6$
at $x = 7$, and $\ln 17 = 2.833$ appears.

Every factor is canon: $\sigma = \ln n$ is Proposition 44.3's ignition step, $\Lambda(n)$ its von
Mangoldt weight, and $1/\sqrt n$ Proposition 44.1's half-density. **The zeros, read as turning
rates along the advance, interfere exactly at the prime-power ignition leaves.** Both sides of
the explicit formula sit on one stack.

### §54.4 The stage operator's heat trace is Riemann's theta (`test_304` P2–P4)
[E4] Take the stage operator's heat trace on each conformal level, $e^{-\pi(n/\Lambda a)^2}$, at proper time
$1/(\Lambda a)^2$. (The wall itself is the step, which $G = 6\pi/\Lambda^2$ and $\sigma = 9/4$ need: §62.) Then:
- the level count, as the half-density $\theta(a)/a$, is fixed by Proposition 44.1's
  reflection through $a = 1/\Lambda$: **Riemann's theta inversion is the OS reflection**;
- its Mellin transform across the stack is $\pi^{-s/2}\Gamma(s/2)\zeta(s)$, Riemann's completed
  zeta, $\Gamma$ factor included (to 15 digits at $s = -1, -2.5, -3.5$; $0.523598775598$ at
  $s = -1$);
- the mode count, multiplicity $n^2$, gives the completed zeta at $2u-2$ times $(u-1)/\pi$;
- the leaf the reflection goes through, $a = 1/\Lambda$, is Remark 34j.10's leaf, where the
  cutoff length, the ceiling-density horizon and the tension's Hubble radius coincide. **The theta
  inversion is the OS reflection of the tension's own de Sitter.**

So all three parts of Weil's functional have a home on the stack: **the primes are the ignitions
(§54.3), the smooth part is the continuum (§54.2), and the $\Gamma$ part is the stage operator's heat trace.**

### §54.5 What thermodynamics picks — Holds
The ceiling is a hard bound on the slope, not a mean, so maximum entropy under it picks the step: the wall (§62). At
fixed mean, maximum entropy picks a Gibbs weight, $e^{-\lambda/(\Lambda a)^2}$: the Gaussian measure, `test_301`'s
smooth wall. $\zeta$ comes from the stage operator's heat trace, whose spectrum is exactly $n^2$ (Proposition 4a.2d).
A Gibbs weight on the slope, $\lambda = n^2-1$, carries the curvature shift (the $-1$ that makes $G$); it differs
from the Gaussian on $n$ by the level-independent factor $e^{\pi y}$, and its Mellin transform is not the completed
zeta (`test_304` P4). **The slope's spectrum gives gravity; the conformal level's gives exact $\xi$.** Both
operators are canon.

The inequality that pins the sphere thermodynamically, Alexandrov–Fenchel (§34g), is the positivity §44 names for
RH through the Hodge index theorem (§54.8).

### §54.6 $\xi'/\xi$ is the mean advance, and RH is a Lee–Yang statement (`test_304` P5–P6)
[E4] $\xi$ is a sum over leaves weighted by $a^s$, so $\xi'/\xi = \langle\ln a\rangle$, the mean
advance from the reflection leaf under the tilt (checked at $s = -1.5$). At $s = \tfrac12$ the
tilt is reflection-symmetric and the mean vanishes, $\xi'(\tfrac12) = 0$. Then:
- **Thermodynamics, exactly.** $\ln\xi$ is a free energy, $s$ is the variable conjugate to the
  advance (as inverse temperature is to energy), $\xi'/\xi$ is the mean (energy-like), and its
  derivative is the variance (heat-capacity-like). §34f's temperature, $T = dE/dS$, is the ratio
  of rung derivatives; $\xi'/\xi$ is the energy, not $T$.
- **Lagarias (1999):** RH holds if and only if $\mathrm{Re}\,\xi'/\xi > 0$ everywhere to the right
  of the line: the mean advance stays outward for complex tilts too (checked at four points right
  of the line and their mirrors, consistent with the low zeros).
- **RH is a Lee–Yang statement.** Lee and Yang (1952) proved that a ferromagnet's partition
  function has all its zeros at purely imaginary field, by a positivity. Here the partition function
  is the stack's heat-trace count, the field is $s - \tfrac12$, and the zeros must sit at purely
  imaginary field: purely perpendicular, in §46's plane. Newman, of de Bruijn–Newman, came to $\xi$
  from exactly this side.
- **Riemann's integral has the OS shape.**
  $\Lambda(s) = -\tfrac1s - \tfrac1{1-s} + \int_1^\infty\omega(x)\big(x^{s/2} + x^{(1-s)/2}\big)\tfrac{dx}x$:
  the heat-trace count on one side of the reflection leaf, plus its mirror image, plus two pole terms
  (checked at $s = 2, 3$; real on the line; zero at the first zero).

### §54.7 The electric half, and Liouville
[E4/OS] $s$ couples to $\ln a$, and a lift is a shift of $\ln a$ ($\zeta = \delta\ln a$, §42.1), so
$s$ is the field conjugate to the lift: §42.4's gravitoelectric potential, the clock rate after
OS. The Lee–Yang field is the electric-type one. That fits the $i$: the electric part of the field
strength is the part with an advance index, $E_a = -\partial_a\zeta - \partial_\sigma A_a$, which
is exactly the part OS turns by $i$, while the magnetic part $\nabla\times\mathbf A$ lives in the
leaf and does not turn. "Zeros only at purely imaginary field" becomes: every zero is a lift-field
turned fully perpendicular to the advance, which is real on the observer's side.

§42.1 makes the lift the Liouville field. Liouville's normalizable exponentials $e^{2\alpha\phi}$
sit on $\alpha = Q/2 + iP$ with $P$ real, a critical line fixed by Liouville's reflection
$\alpha \to Q - \alpha$. Here $a^s$ is an exponential of the lift and $\mathrm{Re}\,s = \tfrac12$
is fixed by Proposition 44.1: **every zero on the line reads as every zero being a normalizable
exponential of the lift.** §42.1: Zamolodchikov's reflection amplitude and $\zeta$'s gamma ratio are
both unitary phases on the line, and the amplitude that meets $\zeta$, with the heat trace supplying its gamma factor,
is the theta group's cusp scattering (ledger row 52).

### §54.8 Which positivity: the target, exactly (`test_304` P7)
- **The free positivity.** $-\zeta'/\zeta = \sum\Lambda(n)n^{-s}$ is the transform along the
  advance of a positive measure sitting on the ignition steps, with $\Lambda(n) \ge 0$ at every
  ignition. It is genuine and KS's own, and it reaches $\mathrm{Re}\,s = 1$.
- **What it costs to enter the strip.** The continuum is subtracted (§54.2), and the weights become
  $\Lambda(n) - 1$: negative at $n = 6$, and at 1,676 of the first 1,999 $n$. RH is the statement
  that what is left wanders only about $\sqrt x$. That is §44's own line: the prime sum "exists
  inside it only by extension, which is where any KS proof has to land".
- **Theta's positivity is on the turned side.** Pólya's kernel $\Phi(u)$, the heat-trace count along the advance,
  falls faster than any exponential, and a reflection-positive correlator is a positive mixture of decaying modes, so
  on the theta object the positivity is the state's, Weil's, across the turn (next bullet).
- **No slack.** In stack language the de Bruijn–Newman flow is a Gaussian weight $e^{tu^2}$ along
  the advance, centred on the reflection leaf ($u = -\sigma/2$ from the cutoff leaf; $\Phi$ is even
  because of the reflection). Rodgers and Tao (2018) proved that any damping, $t < 0$, pushes zeros
  off the line. The positivity has to be exact.
- **Weil's criterion in stack language.** RH holds if and only if $W(g * \Theta g) \ge 0$ for every
  test function $g$, with $\Theta$ the inversion of Proposition 44.1 and $W$ the explicit-formula
  functional. $g * \Theta g$ is an autocorrelation, so sliding $g$ along the advance changes
  nothing: asking only for one-sided $g$ is the same condition. Its kernel is a difference, $w(u - u')$, so it is
  the positivity of a state, on the Lorentzian side of the turn; reflection positivity has a sum kernel,
  $S(u + u')$. The OS theorem takes the second to the first, and the Euclidean partner of Weil's form is
  Lagarias's, $\sum_\gamma 1/(k^2 + \gamma^2)$.
- **The positivity, on the measure's own form.** RH is proved (Alpöge, November 2026, through GRH, formalized in Lean),
  so $W \ge 0$. On the stack $W$ is the Alexandrov–Fenchel deficit of the measure's own form of pairs and ignitions
  (§34g's inequality, the Hodge index theorem's convex form), with Pólya's kernel as the round leaf (§69.4): that form
  has exactly one positive direction and is negative on the rest. The count of §69.5 makes the identification exact:
  each quartet of zeros off the line would be one more positive direction, so the signature is RH, and RH fixes it. The
  framework's forced positivity (Remark 34j.7: no positivity, no reconstruction, no physics) and Weil's are one
  signature on one form.
- **The Euclidean partner, reconstructed** (`test_693` P2–P4; ledger row 199). Put $m(k^2) = \xi'/\xi(\tfrac12 + k)/2k$,
  Lagarias's sum, a sum of free propagators in $k$ by Hadamard's product. Its transform along the ray $\arg k = \pi/4$,
  $$S(\tau) = \frac1\pi\,\mathrm{Re}\int_0^{e^{i\pi/4}\infty}m(k^2)\,e^{ik\tau}\,dk,$$
  runs through $\mathrm{Re}\,s > \tfrac12$ and needs no zero. It equals $\sum_{\Omega_+}m_\omega e^{-\omega\tau}/2\omega$
  (largest difference $7\times10^{-37}$ on $\tau \in [0.4, 2.8]$), and its reflection form
  $\sum c_ic_jS(\tau_i + \tau_j)$ has exactly as many negative squares as there are quartets off the line (§69.5). With
  RH it is reflection positive, and the Osterwalder–Schrader reconstruction gives a Hilbert space and $H \ge 0$ with
  simple spectrum, exactly the zeros' heights; continuing $\tau \to iu$ turns $e^{-\tau H}$ into translation along the
  advance and the state into Weil's. Run on $S$ alone, six separations and the transfer matrix give the first four
  heights as $14.13472514$, $21.02203964$, $25.01085796$, $30.4303$, with errors $7\times10^{-19}$, $7\times10^{-11}$,
  $4\times10^{-7}$ and $6\times10^{-3}$; the leaf's own correlator $\sum_ne^{-n\tau}/2n$ returns $1, 2, 3$ (C2). This
  is the Hilbert–Pólya operator reached by the programme's own bridge, the turn (§4). Suzuki reaches the same spectrum
  from the Lorentzian side, as the generator of translations on the space completed under Weil's form.

### §54.9 What the known routes assume, and what KS supplies
- **Assumed elsewhere.** Hilbert–Pólya assumes a self-adjoint operator. Berry–Keating assumes
  $H = xp$ with orbits of length $\ln p$. Connes needs a space with the right positivity. Weil's
  criterion needs a positivity.
- **Supplied here:**
  - the reflection (Proposition 44.1);
  - the $\ln p$ steps (Proposition 44.3);
  - the critical line as unit-length turning (§54.1);
  - $\zeta$ in the leaf's own spectrum (Proposition 44.2);
  - the $\Gamma$ factor as the stage operator's heat trace (§54.4), with thermodynamics fixing the wall (§54.5);
  - the smooth part as the continuum (§54.2);
  - and a positivity that is forced, not assumed.

**The assumption becomes the framework.** The positivity on $W$ is the stack's signature (§54.8, §69.4–§69.5;
ledger row 53), and its turned form is the reconstruction whose spectrum is the zeros' heights (ledger row 199).

### §54.10 The lift's second variation: pairs and ignitions minus the continuum — Holds (`test_663`)
[M] The measure's second variation under a lift is $(\ln\xi)''$, the variance of the advance under the tilt
(§54.6–§54.7). With $\xi(s) = (s - 1)\pi^{-s/2}\Gamma(\tfrac s2 + 1)\zeta(s)$ and, on $v > 0$,
$$\mu(dv) = \frac{dv}{e^{2v} - 1} + \sum_n\Lambda(n)\,\delta(v - \ln n)\qquad\text{(pairs and ignitions)},$$
$$(\ln\xi)''(s) = -\frac1{(s - 1)^2} + \int_0^\infty v\,e^{-sv}\,\mu(dv).$$
At $s = 5.5$ that is $-0.04938$ (continuum) $+\,0.07633$ (pairs) $+\,0.01446$ (ignitions) $= 0.04141$, to 14 digits.
- **$\mu(dv)/v$ is the lift's Lévy measure.** The pairs and the ignitions are infinitely divisible, with a positive Lévy
  measure made of the ignitions (Proposition 44.3's comb) and the pairs; the continuum enters with the opposite sign,
  so $\xi$ itself is not: §54.2's
  discrete sum minus its continuum, as a statement about cumulants. Its positive part is §54.8's free positivity,
  which reaches the continuum's pole.
- **The pairs are the lift's own oscillator seen from two leaves.** $1/(e^{2v} - 1) = -I_1'(v)$, with $I_1$ §86.3's
  $n = 1$ term: the Bose energy of the uniform mode, the lift, at inverse temperature $2v$. So the $\Gamma$ part of
  Weil's functional (§54.4) is the first level of what two leaves share (§86). With the half-density its kernel is
  $e^{-v/2}/(1 - e^{-2v}) = e^{-v/2}\sum_\ell e^{-2\ell v}$, the trace of the angular transfer $e^{-u(B-1)}$ (matrix row 22)
  squared: two quanta of the one field between two leaves (Gauss's formula for $\psi$).
- **The trivial zeros are the curvature shift.** Integrated,
  $I_1(\ln x) = -\tfrac12\ln(1 - x^{-2}) = \ln x - \ln\sqrt{x^2 - 1} = \sum_{k\ge1}x^{-2k}/2k$, and this is exactly the
  trivial zeros' term of the explicit formula for the prime count,
  $\psi(x) = x - \sum_\rho x^\rho/\rho - \ln2\pi - \tfrac12\ln(1 - x^{-2})$: each zero at $-2k$ gives
  $-x^{-2k}/(-2k)$, so the trivial zeros contribute the uniform mode's mutual information $I_1(\ln x) > 0$. At $x = n$ it
  is the conformal step $\ln n$ minus the slope's step $\ln\sqrt{n^2 - 1}$, Proposition 44.3's offset with its sign
  reversed. **The conformal levels carry the primes, and the curvature shift, the $-1$ in $-\Delta = D_0 - 1$ that makes
  the Einstein–Hilbert rung (§54.5, Route 2), carries the trivial zeros.** §54.5's two operators sit in the one formula,
  and Proposition 44.3's shift is its trivial-zeros term.
- **The quarter turn of the discrete sum minus its continuum is exact.** By Abel–Plana,
  $\sum_{n\ge0}f(n) - \int_0^\infty f - \tfrac12f(0) = i\int_0^\infty[f(it) - f(-it)]\,dt/(e^{2\pi t} - 1)$: the ignitions
  sit on the radius, and their excess over the continuum sits on the two quarter-turned axes (§46), Planck-weighted at
  the full turn's temperature $1/2\pi$, the ladder's (§99). §54.2's Euler–Maclaurin step is its expansion along the
  real axis.

---

## §58. Shannon and Dyson on the stack — Holds (`test_305`)
*`test_305`, 13 checks, all pass.*

### §58.1 The quantum pressure is the entropy production of Gaussian smoothing — Holds (P1)
[E4] **de Bruijn's identity** (Stam 1959, de Bruijn): under Gaussian smoothing, the Shannon
entropy $H = -\int\rho\ln\rho\,dV$ of a density rises at exactly its Fisher information,
$dH/dt = J = \int\lvert\nabla\rho\rvert^2/\rho\,dV$ for $\partial_t\rho = \Delta\rho$ (checked on
$S^3$ to 12 digits). Theorem 42.2's Jacobian term is $(\hbar^2/8m)J$. So **the quantum pressure of
the node density is, exactly, the rate at which Gaussian smoothing raises its Shannon entropy.**
It is the same N. G. de Bruijn as de Bruijn–Newman (§54.8), and not by accident: both results are
about heat flow, one applied to entropy and one to $\xi$'s kernel.

**Which smoothing.** The smoothing is the stage operator's heat flow (§54.4) on every field (§49), not a diffusion
along the advance: motion along the advance is Schrödinger after OS. The identity is exact either way.

### §58.2 Heisenberg from the Jacobian — Holds (P2)
[E4/OS] On the same Fisher term, **Cramér–Rao** gives $J\,\mathrm{Var}(x) \ge 1$, with equality
only for the Gaussian. For $\psi = \sqrt\rho$, $\langle p^2\rangle = \hbar^2J/4$. Together:
$$\Delta x\,\Delta p \;\ge\; \frac\hbar2,$$
equality only for the Gaussian (checked on a Gaussian, a two-bump mixture and a $\mathrm{sech}^2$
density). This is Stam's 1959 route. In KS the uncertainty principle comes out of the node map's
Jacobian, the same term that gives the quantum pressure (Theorem 42.2) and Schrödinger (Theorem
43.1).

### §58.3 Shannon's maximum entropy gives both the measure and the wall — Holds (P3)
- **The measure.** At fixed variance the Gaussian has the largest entropy (against uniform, Laplace
  and a mixture). So at fixed mean slope, which the ceiling fixes, the maximum-entropy measure is
  the Gaussian $\exp[-(\sigma/2)\int\lvert\nabla f\rvert^2]$: **the corrugation's measure is
  Shannon's maximum-entropy measure at the ceiling.** The Gaussian measure belongs to the corrugations, not the
  lift.
- **The levels and the wall.** Across the levels, at fixed normalisation and mean $\lambda$, the Gibbs weights
  $e^{-\beta\lambda}$ are the strict maximum: stationary, with the entropy strictly concave; a power law is not
  stationary. That is maximum entropy at a fixed mean. The wall is set by a hard bound, under which maximum entropy
  gives the step (§54.5, §62).

So Shannon supplies the measure (at the fixed mean slope) and the wall (under the hard bound). Riemann's $\Gamma$
factor is the stage operator's heat trace on the conformal levels (§54.4–§54.5).

### §58.4 Sampling: smooth and discrete at once — Holds (P4)
[E4] With the hard wall $\lambda \le (\Lambda a)^2$ the leaf's configurations span
$\sum n^2 \approx (\Lambda a)^3/3$ dimensions, and every configuration in that space is analytic.
A band-limited configuration is fixed exactly by finitely many samples: 12 samples rebuild a
12-level zonal configuration. **The walled leaf is continuous and discrete at once** —
Shannon–Nyquist on the leaf, and the answer to "continuous or discrete?".

**The count is a volume; the area law is entanglement.** The mode count grows as the volume (Remark 34l.2), and the
area law is entanglement across a surface.

### §58.5 The burst carries the last bit — Holds (P5)
[OS] Proposition 41.5's numbers, with $S = 4\pi M^2$ and $T = 1/8\pi M$:
- $S = 1$ nat at $2\sqrt6\,M_{\rm end} \approx 0.28\,m_P$;
- $S = \ln 2$, one bit, at $0.235\,m_P$;
- $M = T$ at $2\sqrt3\,M_{\rm end} \approx 0.20\,m_P$, where $S = \tfrac12$ nat $= 0.72$ bits.

**What it says physically.** At $M = T$ a typical quantum is as heavy as the hole, and the ending band of
Proposition 41.5 is already 61% of the spectrum (`test_702` P3). What has fallen below one by then is the entropy
counted in bits, and that is GR's own number, $S = 4\pi M^2$ at $M = T_H$, in any account. So **energy and
information run out together: the burst carries the last bit.** Nothing is left for a
remnant (Proposition 41.5): the Page curve has returned the information, and the throat's curvature never exceeds the
ceiling ($0.29\Lambda$ at $M = T$).

The order is one nat first, then one bit, then the burst.

### §58.6 The Paneitz kernel is the four-dimensional Coulomb gas — Holds (P6; the magnetic reading, §67.5)
[E4] $\Delta^2$ in four dimensions does what $\Delta$ does in two: it is conformally covariant, and
its fundamental solution is $\ln r$ (both annihilate it away from the origin, and in 4D
$\Delta\ln r = 2/r^2$). So **the Paneitz gas is the four-dimensional Coulomb gas.** On the unit
$S^3$ the chord at angle $\chi$ is $2\sin(\chi/2)$, so Proposition 4a.2d's
$G_P = -(1/8\pi^2)\ln\mathrm{chord}$ is exactly Dyson's circular log-gas potential, and on any
great circle it is the CUE potential. At $\beta = 2$ the gas's Boltzmann weight
$\prod\lvert e^{i\theta_i} - e^{i\theta_j}\rvert^2$ is the Vandermonde, which is the squared
Slater determinant of free fermions on the circle: **Dyson's $\beta = 2$ is Pauli exclusion.**
That is the microscopic form of the Das–Jevicki $\rho^3$ term in Theorem 42.2.

- **The electric half.** A Coulomb gas is charges with only electrostatic repulsion. Here it is
  sourced by the lift (§42.1, the Liouville field; Riegert's anomaly gives the conformal factor
  exactly this Paneitz action), so it sits on the gravitoelectric side of §42.4, the same side as
  §54.7's Lee–Yang field. Exponentials of a Liouville field interacting through a log kernel form a
  Coulomb gas, as in two-dimensional Liouville theory.
- **The magnetic reading.** The same $\beta = 2$ gas is electrons in the lowest Landau
  level of a magnetic field: Laughlin's plasma analogy, and the Ginibre ensemble. On our side the
  magnetic counterpart is the slip: §42.4's $\mathbf B$ is the congruence's vorticity, and a
  rotating frame gives Landau levels (rotating condensates use exactly this). The leaf's Hopf fibration carries the
  Landau levels, and the field is the vorticity of a Clifford rotation of the leaf (§67.5, `test_310` P4).
- **Montgomery–Dyson.** $\beta = 2$ statistics need no argument about antiunitary time reversal: free-fermion
  nodes give them through the Vandermonde. The zeros' heights as those nodes is ledger row 54.

### §58.7 Dyson's quasicrystal meets Lee–Yang — Holds (`test_304` P1; P7)
Dyson (2009, *Birds and Frogs*): if RH holds, the zeros form a one-dimensional quasicrystal, a
point set whose Fourier transform is also discrete. RH is proved (Alpöge, November 2026), so they do. **`test_304`'s scan is that quasicrystal's
diffraction pattern**: summing over the zeros along the advance gives Bragg peaks at the ignition
steps $\ln p^m$, with von Mangoldt weights (§54.3).

The literature has already joined this to §54.6:
- Kurasov and Sarnak (2020) built Fourier quasicrystals from Lee–Yang (stable) polynomials;
- Alon, Kummer, Kurasov and Vinzant (2023) showed that every real-rooted exponential polynomial is
  the restriction of a Lee–Yang polynomial.

So Dyson's quasicrystal and Lee–Yang already meet in mathematics, and both sit on the stack. The
mechanism, checked on a ferromagnetic Ising ring: every zero of the partition function in the
fugacity lies on $\lvert z\rvert = 1$, purely imaginary field; on an antiferromagnetic ring the
zeros leave the circle (P7). **Positivity puts the zeros on the line.**

### §58.8 Dyson's graviton — Holds
Dyson (2013, "Is a graviton detectable?") argued that single gravitons cannot be detected: a
detector precise enough would collapse into a black hole. The argument concerns detection, and KS says more:
- the one-quantum state exists, the stretch quantum (Remark 34k.4), so Dyson's question is KS's as it is GR's;
- classical waves are its coherent states (Remark 34k.5);
- Dyson's black-hole step is Ceiling–Flamm (Remark 34j.10): a region at the cutoff density larger than one
  cutoff length has already turned the leaf edge-on, a horizon.

KS agrees with Dyson's mechanism and goes further.

### §58.9 Register rows
| object | the jobs it does |
|---|---|
| **information: Shannon entropy and Fisher information** | the measure as maximum entropy at the ceiling (§58.3); the Gibbs maximum at a fixed mean and the step under the hard bound (§58.3, §54.5); Riemann's $\Gamma$ as the heat trace (§54.4); the quantum pressure as entropy production (§58.1); Heisenberg by Cramér–Rao (§58.2); the leaf smooth and discrete at once (§58.4); the the burst carrying the last bit (§58.5) |
| **the logarithmic kernel** (Proposition 4a.2d's $G_P$) | the four-dimensional Coulomb gas (§58.6); Dyson's circular log-gas on a great circle; with $\beta = 2$, Pauli exclusion and the Das–Jevicki term (Theorem 42.2); the lift's Liouville/Riegert action (§42.1); the gravitoelectric side of the split (§42.4, §54.7) |
| **heat flow** | de Bruijn's identity (§58.1); the de Bruijn–Newman flow (§54.8); Riemann's $\Gamma$ as the stage operator's heat trace at time $1/(\Lambda a)^2$ (§54.4) |
| **Lee–Yang positivity** | RH as zeros at purely imaginary field (§54.6); Dyson's quasicrystal through Kurasov–Sarnak (§58.7); the Ising ring (P7) |

**Names added:** Shannon, Nyquist, Stam, de Bruijn (the identity), Cramér–Rao, Heisenberg, Dyson
(the log-gas, the threefold $\beta$, the quasicrystal, the graviton), Kurasov–Sarnak,
Alon–Kummer–Kurasov–Vinzant, Ising; as leads, Laughlin and Ginibre.

---

## §62. The wall is the step; Riemann's $\Gamma$ is the heat trace; the end of evaporation sits at $-\zeta(-1)$ — Holds (`test_306` P1–P4)
**The finding.** $G$ depends on the wall's shape. With the ceiling fixing $\Lambda$ (Proposition
34j.1), the Einstein–Hilbert rung gives
$$G\Lambda^2 = 6\pi\,\frac{\sqrt{m_3}}{m_1}, \qquad m_k = \int x^k\,w(x)\,dx,$$
so the step gives $6\pi$, and $\sigma = 9/4$ at $G = 1$, while a Gaussian gives $6\sqrt2\,\pi$ and
$\sigma = 9/2$. This is checked from the mode sums themselves: the tension rung is $\Lambda^4/16\pi^2$
for both, and the Einstein–Hilbert rung is $\Lambda^2/24\pi^2$ for the step and $1/\sqrt2$ of that
for the Gaussian. Canon's wall is the step: Route 2 uses "Condition 18.1's hard wall", and Remark 5.5
makes $\lvert\nabla f\rvert < 1$ a reality condition, a bound. $G = 6\pi/\Lambda^2$, $\sigma = 9/4$,
Ceiling–Flamm's $R_{\rm crit} = 1/\Lambda$, and Proposition 41.5's exact endpoint numbers all need
the step.

**Shannon gives both, with the constraint that fits each:**
- **at fixed mean slope** the maximum-entropy law is the Gaussian: that is **the measure** (§58.3, the measure);
- **under a hard bound** the maximum-entropy weighting is uniform up to the bound: that is **the
  step**, the wall (`test_306` P2).

**Where Riemann's $\Gamma$ comes from: the heat trace.** The function §54.4 and `test_304` work
with, $\sum_{n\ge1}e^{-\pi n^2y}$, is the heat trace of the leaf's stage operator on its zonal sector:
$(-\Delta + 1)$ has levels $n^2$ on the unit $S^3$, and conjugated by $\sin\chi$ it becomes
$-d^2/d\chi^2$ (Proposition 42.1's radial reduction; `test_306` P3). A Gaussian measure's own
determinant is built from its heat trace ($\ln\det = -\int\frac{dt}t\,\mathrm{Tr}\,e^{-tD}$,
Schwinger): on this sector the trace's Mellin transform is $\Gamma(s)\zeta(2s)$, and its regularised
determinant is $e^{-2\zeta'(0)} = 2\pi$. So **Riemann's $\pi^{-s/2}\Gamma(s/2)$ is the Mellin transform
of the measure's own heat trace, on the stage operator.** It is not a property of the wall. With the
proper time at the cutoff, $y = 1/(\Lambda a)^2$, the theta inversion is the OS reflection through
$a = 1/\Lambda$, Remark 34j.10's leaf.

**Two operators, two jobs.** §54.4 and `test_304` compute this function. The stage operator's spectrum is exactly
$n^2$, so exact $\xi$ needs no choice between the slope and the conformal level: gravity uses the step on the slope
($n^2 - 1$), and $\zeta$ uses the heat trace of the stage operator ($n^2$). Both are canon operators.

**The end of evaporation sits at $-\zeta(-1)$.** Proposition 41.5's ratio is
$M_{\rm end}/T_{\rm end} = \pi/(2G\Lambda^2) = m_1/(12\sqrt{m_3})$, so with the step:
$$\frac{M_{\rm end}}{T_{\rm end}} = \frac1{12} = -\zeta(-1), \qquad S_{\rm end} = \frac1{24} = -\frac{\zeta(-1)}2,$$
exactly; a Gaussian cutoff gives neither. The route: $1/12$ is the leaf's curvature shift, $R/6$ on
the unit leaf (the $-1$ in $\lambda = n^2 - 1$ that makes $G$), times the step's half. And
$\zeta(-1) = -B_2/2$ with $B_2 = 1/6$: the same sixth, since in four dimensions the conformal
coupling equals $B_2$. **So the one wall that gives $G$, $\sigma = 9/4$ and Ceiling–Flamm also puts
$\zeta(-1)$ at the end of evaporation.** That the step's half is Euler–Maclaurin's half, so that the ratio comes
from $\sum n$ directly, is a lead (ledger row 55).

---

# Part 21 — Cosmology and the measured spectrum

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 19 | negative ADM mass is excluded near infinity, $\det\mathbb M = 2M^3/r^9$ | derived | the Gauss gate $\det\mathbb M = (\det K)^2 \ge 0$ on an asymptotically Schwarzschild end; with the graph mass (Ge–Wang–Wu) and Penrose for graph leaves, three routes to positive mass |
| 46 | the inflaton's potential from the geometry | open; the inflaton is hosted | — |
| 56 | the primordial lift stays inside the ceiling down to the lumps' funnels (with the transfer function and the seam) | lead | — |
| 57 | the Penrose inequality with the throat's area on the closed leaf | open in general; the leaf-area form derived, and the throat form for a non-overhanging region with a convex or mean-convex star-shaped throat (row 154) | Alexandrov–Fenchel + the energy rung; the Newton flux on any hypersurface |
| 58 | the $C^{1,1/2}$ estimate for the chiral realizability equations (Bony's paraproduct on $K\wedge K$, $\mathcal C = 0$ as div–curl input) | open; ½ derived as the only possible threshold | Brezis–Nguyen |
| 73 | primordial non-Gaussianity from the lift: the lift's nonlinear term is a displacement along the advance, gauge in exact de Sitter; with the hosted inflaton and Bunch–Davies the bispectrum is Maldacena's, $f_{\rm NL}^{\rm local} = \tfrac5{12}(1 - n_s) = 0.0146$ (the consistency relation), equilateral $+\tfrac{25}{36}\varepsilon$; no folded shape; KS's own corrections below $(H/\Lambda)^2 < 4\times10^{-10}$ | derived (a prediction) | §63's lift as $\delta N$; Proposition 4a.2; the in-in integrals; Theorem 34k.10 |
| 76 | the cosmology refit with Union3 and the full CMB likelihood | open | the compressed-CMB refit done (§85) |
| 137 | the measured spectrum through OS: OS keeps the tilt; the lift is $\mathcal R$ and $\delta N$, the carrier; the source is the hosted inflaton in its derived home on the stack, KS's own sector sitting at the wall | derived | the $S^4$ Green function through the chord; the dent law as the curvature-perturbation identity; $\delta N$ |

## §45. The decay floor, the drift's running, and the measured spectrum through OS

### §45.1 The decay floor — Holds
*`test_286`.*

- The physical viscous force comes from the shear stress $-2\eta\sigma_{ab}$, so its operator is the deformation
  operator, not the Hodge Laplacian.
- On $S^3$ the six lowest transverse modes, $n = 1$, are the Killing fields, the rigid rotations. They have zero
  shear and **never decay**.
- Every flow with no rigid-rotation component decays at a positive rate, set by the deformation operator's gap on
  that complement.

### §45.2 A log drift runs at the tilt squared — Holds
*`test_275` P2.*

- $\mathcal P = 1/(1 + \varepsilon\ln(k/k_0))$ gives $n_s - 1 = -\varepsilon$ and $\alpha_s = +\varepsilon^2$.
- $\mathcal P = 1 - \varepsilon\ln(k/k_0)$ gives $n_s - 1 = -\varepsilon$ and $\alpha_s = -\varepsilon^2$.
- At ACT's $\varepsilon \approx 0.026$ the size is about $7\times10^{-4}$, inside current bounds.

The sign is fixed by the mechanism, so a log drift is a **diagnostic**: it runs at $\pm(\text{tilt})^2$, with a
crossover at about $2\times\text{tilt}$, and the running says which mechanism made the tilt.

### §45.3 The measured spectrum, reversed through OS — Holds (`test_297`, `test_299`)
*The questions: reversed through OS, what does the measured spectrum measure? Can the uniform lift of the first
leaves split into the spectrum as modes turn on? Can the rigidity of the early leaf drive the expansion? Or is a
scalar field needed?*

**The step.** [E4/OS] $E^4$ has no time. A spectrum on one leaf is the $E^4$ object, and OS acts
only along the normal, so on the reflection leaf the leaf correlator is the $t = 0$ equal-time
correlator, unchanged. The CMB is read on our leaf, far along the advance from the reflection
leaf (in Minkowski, a late slice), on scales far above the Hubble radius.
For correlators fixed by the stack's conformal group (Proposition 4a.2c) the step runs through
the chord. On a late flat slice the equal-time chord is $x/|\eta|$, unbounded, where every
Euclidean leaf chord is at most $2\ell$, and a chord power keeps its power (P2):
- $1/\mathrm{chord}^2$ (the corrugation) gives $n_s = 3$ (`test_263`);
- $-\ln\mathrm{chord}$ (the $\Delta^2$ piece) gives a flat spectrum;
- $-\mathrm{chord}^{\varepsilon}/\varepsilon$ gives $n_s - 1 = -\varepsilon$, `test_266`'s red form;
- $\mathrm{chord}^{-\varepsilon}$ gives blue.

OS keeps the tilt of a leaf spectrum. The step is computed from the $S^4$ Green function itself
(`test_299`): its integral over $S^4$ is $1/\mu$, so the homogeneous mode has the sign of $\mu$, and continued to
the late slice the same function falls as $(-Z)^{-\Delta_-}$, so $n_s - 1 = 2\Delta_-$ with its sign. The leaf
spectrum, computed by quadrature on $S^3$, is proportional to $\Gamma(n-1-\varepsilon/2)/\Gamma(n+2+\varepsilon/2)$.

**What the measured spectrum needs in $E^4$.** [E4] Only a scalar degree of freedom gives that
leaf function. With one $\ell$ for the whole stack (exact de Sitter) it would need
$m^2 \approx -0.053/\ell^2$, and the curvature perturbation would not exist. So the field's mean
value has to change slowly from leaf to leaf, with $\ell$ changing with it: slow roll, read in
$E^4$.

**KS's own sector sits at the wall.** [E4]
- The homogeneous lift's potential is the ladder: tension, curvature and Casimir. None of them
  is flat.
- The ladder's $R^2$ piece, $(1/576\pi^2)\int R^2\,dV = 1/(8a)$ (Remark 34j.9), read as
  Starobinsky's on the static leaf, where the leaf's curvature is the 4D curvature, puts the
  scalaron at $M = \Lambda$ exactly: the ceiling rate (Remark 34j.10). At the observed amplitude
  Starobinsky needs a much lighter scalaron. From the leading-order relation $A_s = N^2M^2/(24\pi^2M_{\rm pr}^2)$, $M_{\rm pr} = (8\pi G)^{-1/2}$ the reduced Planck mass,
  at $N = 55$, $M \approx 2.6\times10^{-6}$ ($G = 1$), so $\Lambda$ is $1.7\times10^6$ times too heavy and the
  coefficient $3\times10^{12}$ too small (`test_297` P3–P4); from the potential itself,
  $V = (1 - e^{-\sqrt{2/3}\,\phi})^2$, $M/M_{\rm pr} = 1.22\times10^{-5}$ and $\Lambda/M = 1.8\times10^6$
  (`test_299` P4).
- Everything KS makes on its own sits at the wall: the cutoff, the ceiling rate and the
  scalaron. That is the rigid first-leaf stage, real and Planck-scale, with an amplitude of order one;
  the measured amplitude with $\varepsilon < 1$ caps $H$ at $8\times10^{-5}$, so the CMB's source sits far below the wall.
- The splitting of the uniform lift is Remark 31.3's births at the wall. Modes appearing one by
  one give no tilt, and the leaf's own vacuum gives blue.

**So the inflaton is hosted**, as the Standard Model is, and its home on the stack is derived (below; Propositions
4a.2c–g). Its potential from the geometry is ledger row 46.

**What it looks like in $E^4$.** [E4]
- Its home is Proposition 4a.2c: on the stack, the corrugation operator plus a Pöschl–Teller well
  on the reflection leaf. The reflection leaf is inflation's throat, of radius $1/H$:
  $8\times10^5\,\ell_p$ for a Starobinsky-shaped potential, and at least $1.2\times10^4\,\ell_p$ from
  the amplitude alone.
- The potential changes only the well's depth (P5):
  $(D + \mu)(\cosh\sigma\,h) = \cosh^3\sigma\,(-h'' + n^2h - (2 - \mu)\,\mathrm{sech}^2\sigma\,h)$,
  with $\mu = m^2\ell^2$. Massless is depth 2, which puts the homogeneous level's bound state at
  zero: §4a.2c's $n = 1$ gap.
- The bound state is $\mathrm{sech}^s\sigma$ with $s(s+1) = 2 - \mu$, at $n^2 - s^2$, and
  $s = 1 - \Delta_-$, so $n_s - 1 = 2(1 - s)$ (P6). Red, a well deeper than 2, a homogeneous
  bound state below zero and $\mu < 0$ are one condition. At Planck's tilt the depth is 2.053 and
  the bound state $-0.0354$, about $n_s - 1$; at ACT's 0.974 the depth is 2.039.
- The slow change of $\ell$ from leaf to leaf ($\varepsilon \approx 2.5\times10^{-4}$ for
  Starobinsky) makes the curvature perturbation exist and sets the amplitude. The well carries
  96% of the tilt (P7; `test_299` P4 from the potential).
- The CMB is the lift's spectrum: the curvature perturbation is the conformal factor of the
  spatial metric, which is what canon's lift is. The inflaton writes the pattern onto it.

**Checks in $E^4$.**
1. The negative homogeneous mode is the background, the thing that tells one leaf from the next.
   It is held fixed, not integrated. Every other $S^4$ level stays positive,
   $L(L+3) + \mu > 0$ for $L \ge 1$ (P6).
2. Vacuum energy is 4D-isotropic, so $G$ is exactly unchanged (Corollary 34k.2). The cap needs
   $V < \sigma$, and the amplitude gives $V \le 8\times10^{-10}$, below it by $3\times10^9$.
3. Each mode is born at the wall with $H/\Lambda < 2\times10^{-5}$, deep inside the Hubble radius: the
   standard starting condition. KS has no modes shorter than the wall, so inflation's
   trans-Planckian problem does not arise, and any imprint is at most $H/\Lambda$.
4. With $\ell$ changing, no leaf is an exact mirror. The reflected kernel is rank one at every leaf, so positivity
   fails only at second order in the asymmetry: the OS step runs to first order in the drift, and exactly when the drift
   enters evenly about the reflection leaf, where it gives $n_s - 1 = -2\delta$ (Proposition 4a.2h; ledger row 47).
   Standard physics runs the same step by the in-in calculation (Maldacena 2003).

**The precondition is derived.** The tension is a Planck-scale vacuum energy, which would give $H = \Lambda$. For the
inflaton's potential to set $H$ the tension must not gravitate, and it does not (Proposition 34k.7, ledger row 59).
Standard inflation takes the same as given.

**Data.** A Starobinsky-shaped potential gives $n_s \approx 0.964$–$0.965$; ACT's 0.974 puts it under
pressure. KS takes whichever scalar potential the data selects. In $E^4$ each is a different well
depth.

**Tensors.** The hosted inflaton sets the scalar spectrum, and the stretch quantum's vacuum fluctuation gives the
tensors with single-field inflation's consistency relation, $r = 16\varepsilon$ (Remark 37.2). Standard inflation's
tensor bound on $H$ ($r < 0.034 \Rightarrow H < 3.8\times10^{-6}$; Balkenhol et al. 2025) applies as it stands, beside the
amplitude bounds $H/\Lambda < 2\times10^{-5}$ and $V \ll \sigma$.

---

## §63. The lift is cosmology's curvature perturbation, and the lift is $\delta N$ — Holds (`test_306` P5–P6)
**The identity.** [E4] The leaf's metric with a lift is $a^2e^{2\zeta}\gamma$: the radial graph
$r = ae^\zeta$ has induced metric $a^2e^{2\zeta}(\gamma + d\zeta^2)$, conformal at first order. The
conformal formula then gives
$$R = \frac6{a^2} - \frac4{a^2}(\nabla^2 + 3)\zeta + O(\zeta^2) = \frac6{a^2} + \frac{4(\lambda-3)\zeta}{a^2}:$$
**canon's dent law (Remark 31.3, `test_298`) is the textbook relation
$\delta^{(3)}R = -(4/a^2)(\nabla^2 + 3K)\mathcal R$ between the 3-curvature and the comoving curvature
perturbation on a closed slice, with the lift as $\mathcal R$.** The leaf is the matter's proper-time,
comoving slice (Definition 1.1), so the lift is the comoving curvature perturbation, and on superhorizon scales,
for adiabatic perturbations, $\mathcal R = \zeta$ on uniform-density slices.

**$\delta N$.** $\ln a$ is the advance, so a lift is the local offset in how far the leaf has advanced:
**the lift is $\delta N$** (Starobinsky 1985; Sasaki and Stewart 1996; Lyth, Malik and Sasaki 2005).
The separate-universe picture is native: each patch of the leaf advances as its own Friedmann leaf,
and the lift records the offset.

**What follows.**
- **The primordial perturbation is a lift.** The perturbation the microwave background measures,
  $\mathcal R \approx 4.6\times10^{-5}$ per $\ln k$ ($A_s = 2.1\times10^{-9}$), is a pattern of dents of
  the leaf in $E^4$.
- **How the hosted inflaton writes KS's own variable.** [OS] Where the inflaton's fluctuation
  delays the end of inflation, the leaf advances further: $\mathcal R = -H\,\delta\phi/\dot\phi$ is §45.3's
  hosted field written onto the leaf as a lift.
- **The scalar/tensor divide matches the sky.** The lift is the radial graph, KS's native sector
  (Theorem 13.2), and the tensors are the stretch quantum's, $r = 16\varepsilon$ (Remark 37.2). The observed
  primordial perturbation is scalar, with $r < 0.034$, as a small $\varepsilon$ gives.
- **Conservation.** $\mathcal R$ is conserved on superhorizon scales for adiabatic perturbations:
  patches with the same history differ only by an offset in the advance, and an offset stays an offset.
- **Where the Gauss law sits.** Proposition 42.1's $(-\Delta - 3)\zeta = 4\pi Ga^2\delta\rho$ holds on
  the reflection leaf and on small scales, which is canon's scope for the dent law, and there
  $\mathcal R$ and the Newtonian potential agree (a static lump's lift is $Gm/r$). On superhorizon
  scales in the matter era they differ by the familiar factor $5/3$.
- **The primordial lift stays inside the ceiling (lead, ledger row 56).** On the round leaf its slope is
  $(a/\lambda)\mathcal R$: for the smallest allowed leaf (Remark 5.6, $1.7\times10^{62}\,\ell_p$) about
  $0.04$ at 100 Mpc, reaching 1 only near $\lambda = a\mathcal R \approx 4$ Mpc. That is where lumps'
  funnels take over: a Milky-Way-mass lump's static radius is about 1.3 Mpc (Remark 28.4, with the
  observed $\Lambda$). The check with the transfer function and the seam completes the lead (ledger row 56).

**Proposition 63.1 (the lift adds no non-Gaussianity of its own).** [E4 → OS]
1. *The lift's nonlinear term is a displacement along the advance. The radial graph $r = ae^\zeta$, with metric
   $a^2e^{2\zeta}(\gamma + d\zeta^2)$, turns into the slice $t = \tau + \zeta/H$ of de Sitter, with metric
   $a^2e^{2\zeta}\big(\delta - e^{-2\zeta}d\zeta^2/(aH)^2\big)$. In exact de Sitter every slice is equivalent, so the lift
   carries no interaction there, and its bispectrum starts at slow-roll order.*
2. *With the hosted inflaton and the measure's one vacuum (Bunch–Davies, Proposition 4a.2, ledger row 183), the bispectrum is
   Maldacena's. The in-in integrals of the three cubic vertices with the Bunch–Davies modes give*
   $$B = \frac{H^4}{32\varepsilon}\prod_ik_i^{-3}\Big[-\sum_ik_i^3 + \sum_{i\ne j}k_ik_j^2 + \frac8K\sum_{i<j}k_i^2k_j^2\Big] + \frac{\eta_H}2\sum_{i<j}P_iP_j,$$
   *with $K = k_1 + k_2 + k_3$. So $f_{\rm NL} = \tfrac5{12}(1 - n_s)$ in the squeezed limit (the consistency relation),
   $\tfrac{25}{36}\varepsilon$ more at the equilateral point and $\tfrac1{12}\varepsilon$ more in the folded one. At
   $n_s = 0.9649$ that is $0.0146$, inside Planck 2018's $-0.9 \pm 5.1$ (local) and $-26 \pm 47$ (equilateral).*
3. *There is no folded, non-Bunch–Davies shape. Any admixture would add terms that grow without bound as
   $k_1 + k_2 - k_3 \to 0$, and
   the measure allows none (Proposition 4a.2, ledger row 183).*
4. *KS's own corrections, the tension's Born–Infeld form and the wall's $R/\Lambda^2$ terms (Theorem 34k.10), enter at
   $(H/\Lambda)^2 < 4\times10^{-10}$ (§45.3).*

(`test_681`; Gemini's `test_3063`.)

So the lift, KS's carrier, writes the hosted inflaton's bispectrum and adds nothing of its own. The squeezed value is
the consistency relation, which a local observer does not see (Pajer, Schmidt and Zaldarriaga 2013). With one hosted
inflaton, then, no local $f_{\rm NL}$ is observable: a detected $|f_{\rm NL}^{\rm local}| \gtrsim 1$ would mean more than
one hosted field. A folded non-Bunch–Davies signal would kill KS (§37).

**Names:** Starobinsky, Sasaki–Stewart, Lyth–Malik–Sasaki, Maldacena, Pajer–Schmidt–Zaldarriaga.

---

## §64. The microwave background, dark energy, and seven problems — Holds (`test_307`)
*Two questions: does the stack give the microwave background without an inflaton, or does the inflaton fit exactly?
Does it change the dark-energy equation of state? And seven problems from physics at large, #1–#7 in §64.3.*

### §64.1 The microwave background: the inflaton is the source, the leaf is the carrier — Holds
- **[E4] What the leaf does on its own.** A lift with no built-in scale is flat,
  $\Delta^2 = n^2/(n^2 - 1)$; $S^3$ tilts it by less than $10^{-7}$; births at the wall do not tilt it;
  and the corrugations' own lift is blue, $n_s = 3$ (Remark 31.3, `test_263`). The leaf alone gives a
  flat or blue spectrum, not the observed $n_s \approx 0.965$–$0.974$ (Planck; ACT DR6).
- **[OS] What writes the observed spectrum.** The hosted inflaton, in its home, the depth-2 well
  on the reflection leaf (Prop 4a.2d; §45.3, $n_s - 1 = 2(1 - s)$, `test_297`). Where its fluctuation
  delays the end of inflation, the leaf advances further, and $\delta N$ writes
  $\mathcal R = -H\,\delta\phi/\dot\phi$ onto the leaf as a lift (§63). **So the stack has the microwave
  background with the inflaton, and the inflaton fits exactly.** It
  supplies the amplitude and the tilt; the lift is the variable that carries them and is measured;
  $\mathcal R \approx 4.6\times10^{-5}$ is a pattern of dents in $E^4$.
- **[M] The tensors are GR's.** The stretch quantum's vacuum fluctuation gives $r = 16\varepsilon$ at first order, as
  the graviton's does in GR (Remark 37.2; row 11), so KS and GR agree with the same inflaton. Starobinsky's $R^2$
  inflation gives $r = 12/N^2 \approx 0.003$–$0.004$ for $N = 55$–$60$; $r < 0.034$ (Balkenhol et al. 2025; BICEP/Keck
  alone, $r < 0.036$); LiteBIRD aims at $\sigma(r) \approx 10^{-3}$, and a detection measures the inflaton's $\varepsilon$.
- **[OS]** Conservation on superhorizon scales, the scalar-only sky and the slope numbers are §63's.

### §64.2 Dark energy: $w = -1$, unchanged — Holds; the data are the live test
- **[E4]** The tension does not gravitate: its sweep counts $E^4$ volume, a boundary term in the leaf's history, and
  drops out of the field equations (Proposition 34k.7). The observed cosmological term is the reflection leaf's well,
  $\Lambda_{\rm obs} = 3/\ell^2$ with $\rho_\Lambda = \sigma/(\Lambda\ell)^2$ (§50, §70.1): a four-dimensionally isotropic
  vacuum stress with no degree of freedom to evolve it, so $w = -1$ exactly, and renormalization cannot move a term
  between rungs (Prop 34d.1). The lift changes nothing here: the lift perturbs the leaf's conformal factor and carries
  no pressure of its own on the background, and every rung set by the leaf's size dilutes (Remark 5.6, $w = -1 + k/3$).
- **[M] $w = -1$ stands**, and with no field beyond the base it is the prediction (Corollary 5.3). A confirmed
  evolving $w$ would be a hosted field on top of the cosmological term.
- **The data now.** DESI DR2's BAO with the CMB and supernovae prefer $w_0 > -1$, $w_a < 0$ over
  $\Lambda$CDM at 2.8σ, 3.8σ and 4.2σ with Pantheon+, Union3 and DES-Y5 (arXiv 2503.14738); DES Y6
  finds 2.3–3.2σ (arXiv 2605.27221). None is a confirmation, and the size moves with the supernova
  sample. Closed curvature absorbs none of it (§85); if it hardens, it is a hosted field on top
  of the cosmological term.
- **The curvature refit.** KS's leaf is closed, $\Omega_k = -(c/aH_0)^2 < 0$, and closed curvature and evolving $w$
  are partly degenerate in BAO and CMB fits. With $w = -1$ fixed and $\Omega_k$ free in KS's window $(-0.0045, 0)$
  (`test_307` P7), against the $w_0w_a$ fit (§85, `test_322`): the window's best fit is its flat edge in every
  combination, so closed curvature absorbs none of the $w_0w_a$ preference; $\Omega_k = -0.0045$ is excluded at
  $\Delta\chi^2 \ge 14$; and $\lvert\Omega_k\rvert < 0.0023$ at $\Delta\chi^2 = 4$.

### §64.3 Seven problems
**#1. The Riemannian Penrose inequality — Holds for graph leaves (`test_307` P1) and on the closed leaf.**
[E4] Canon already has the structure: in a flat ambient all gravitational action is boundary
(Prop 34b.1a). For a graph leaf $w = f(x)$ the same holds for $R$ itself:
$$R = \partial_iV_i, \qquad V_i = \frac{f_{jj}f_i - f_{ij}f_j}{1 + \lvert\nabla f\rvert^2}$$
(Lam 2010), checked here against the Gauss equation $R = (\mathrm{tr}K)^2 - \lvert K\rvert^2$. The
flux of $V$ at infinity is $16\pi M_{\rm ADM}$; the bulk term is $\int R\,dx \ge 0$ where
$R = 16\pi\rho \ge 0$; and at a horizon, where the graph turns vertical ($\theta = 90°$, §46), $V\cdot\nu$
is the horizon's mean curvature in its hyperplane. So
$M \ge \frac1{16\pi}\oint H\,dA \ge \sqrt{A/16\pi}$, the last step being Minkowski's inequality for
convex surfaces in Euclidean space (Guan–Li's for mean-convex, star-shaped ones). The convexity
needed is the horizon's, a 2-surface, not the leaf's. Flamm saturates both: $V = (4M/r^2)\hat r$
gives flux $16\pi M$ through every sphere, and on the round throat $V\cdot\nu = 1/M = 2/r$, so
$M = \sqrt{A/16\pi}$ exactly. No Minkowski-space inequality enters: the argument is $E^4$ geometry,
and positive mass is the positivity of a boundary term. Ge–Wang–Wu's graph mass is the same route.
**A third route, pointwise at infinity: negative mass is not realizable.** On an asymptotically Schwarzschild end,
$g = (1 + M/2r)^4\delta + O(r^{-2})$, the realizability matrix $\mathbb M = -G$ has eigenvalues
$(2M, -M, -M)/r^3 + O(r^{-4})$, so $\det\mathbb M = 2M^3/r^9 + O(r^{-10})$, with the sign of $M$. A realizable leaf has
$\det\mathbb M = (\det K)^2 \ge 0$ (Corollary 11.5), so an end with $M < 0$ fits no neighbourhood of infinity in $E^4$. No
energy condition and no global graph is used. (`test_623` P1)
**The closed leaf: Holds.** The closed leaf has no infinity, and Proposition 39.5's
Alexandrov–Fenchel bound $W_2 \ge \sqrt{3W_1W_3} = \sqrt{6\pi^2W_1}$ with the energy rung $E = W_2/4\pi G$
gives, on every convex realizable leaf,
$$E_{\rm leaf} \;\ge\; \sqrt{\tfrac38}\,\frac{\sqrt{W_1}}{G},$$
equality on the round leaf: an energy–area inequality with no infinity (matrix rows 9, 29). The form with the throat's
area in place of the leaf's holds for a non-overhanging region with a convex or mean-convex star-shaped throat
(Theorem 105.1, row 154); on general closed leaves it is ledger row 57.

**#2. Why $C^{1,1/2}$ is the threshold — Holds: ½ is the only place it can be.**
[E4] The chiral form $F(A^\pm) = \mathcal G \pm \mathcal C = 0$ (Theorem 38.1, Prop 38.5, `test_295`)
has one nonlinearity: $K \wedge K$ in $\mathcal G$, the $2\times2$ minors of $K = d\nu$, which is the
Jacobian of the Gauss map. $\mathcal C = d_\Gamma K$ is linear and passes to weak limits at every
$\alpha > 0$ (Prop 38.5). For $X \in C^{1,\alpha}$ the normal is $C^{0,\alpha}$ and $d\nu$ is
$C^{\alpha-1}$, and a $2\times2$ minor $d\nu^a \wedge d\nu^b = d(\nu^a\,d\nu^b)$ is defined, and
continuous in $C^{0,\alpha}$, exactly when $\alpha + (\alpha - 1) > 0$, that is $\alpha > \tfrac12$
(Brezis–Nguyen, sharp). So the realizability equations in chiral form can break at ½ and nowhere
else: above it every term passes to the limit, below it the one product has room for a defect.
Conti–De Lellis–Székelyhidi's ⅔ is where their estimate on the metric form closes (three factors in
the Christoffels), not a threshold of the equations; Cao–Hirsch–Inauen's $1/7$ is flexibility from
below (Remark 17.5a). The estimate itself at ½, Bony's paraproduct on $K \wedge K$ with $\mathcal C = 0$ as the
div–curl input, is ledger row 58. Burnett's high-frequency limit sits exactly at this threshold, and the defect there
is the gravitational wave's energy (Proposition 38.7, ledger row 70).

**#3. Spin–statistics — Holds as an $E^4$ statement (`test_148`, Theorem 4b.3; `test_307` P3).**
- [E4] $\mathrm{Spin}(4) = SU(2)_+ \times SU(2)_-$: the rotation by $2\pi$ is $-1$ on spinors and
  $+1$ on vectors.
- [E4] **Jost's complex boost is real here.** The textbook proof needs the complex Lorentz group
  because PCT is a boost of rapidity $i\pi$. In $E^4$ that is a real rotation by $\pi$ in the plane of
  the advance (§46): $-1$ on $(t, x)$; and $\pi$-rotations in the $(4,1)$ and $(2,3)$ planes give
  $x \to -x$ on vectors and $\pm\gamma_5$ on spinors. The complaint that a fact about exchange on a
  slice should not need complexified time is answered: the rotation that ties spin to exchange lies
  in §46's plane, which contains the advance.
- [E4] **Positivity fixes the statistics.** Theorem 4b.3's forward form is
  $\{0, 0, 2\omega, 2\omega\} \ge 0$ (`test_148`: forward always, backward never, at six random
  $(p, m)$; recomputed in `test_307` P3). It is the spinor's OS form with Fermi reordering; with Bose
  reordering of the same spinor its sign reverses and positivity fails. The orientation that bounds
  $H$ below, the one that makes the reconstruction positive, and the statistics are one condition:
  Remark 4b.3a's one $\mathbb Z_2$.
- [OS] Then the Slater determinant is the Vandermonde at $\beta = 2$ (§58.6, `test_305`), with Pauli
  and Thomas–Fermi's $\rho^{5/3}$ (`test_296` P4).
- The particle is a thick bundle (Theorem 43.1) carrying the spinor's frame (§4b), so exchanging two bundles is a
  $2\pi$ twist of one relative to the other (Finkelstein–Rubinstein; cell 23.4, §67.6): the extended-object proof
  applies.

**#4. The Past Hypothesis and Penrose's Weyl curvature hypothesis — Holds (`test_307` P2, `test_616` P1, P6;
Corollary 3.3).**
[E4] A leaf's shape is one number per point, its normal displacement, so its shape modes are the
scalar harmonics, $\lambda_\ell = \ell(\ell + 2)$, each born when it fits under the wall,
$\Lambda a = \sqrt{\lambda_\ell}$ (Remark 31.3, `test_265`). Below $\Lambda a = \sqrt8$ at most five
are born (the monopole alone below $\sqrt3$, the four $\ell = 1$ modes from $\sqrt3$), and none is shape:
$\ell = 0$ is $E^4$'s dilation, the advance itself, and the four $\ell = 1$ modes are $E^4$'s four
translations, exactly so on the support function, where a sphere of radius $a$ centred at $b$ is
$h = a + b\cdot n$ at every amplitude (the six rotations move the sphere within itself). **The first leaves have no physical shape degree of freedom: no lift, no
corrugation; round because nothing else fits.** The first physical mode, $\ell = 2$, is born at
$\Lambda a = \sqrt8$, $a \approx 0.65\,\ell_p$; from there the count grows as $(\Lambda a)^3/3$
(§58.4; ratio $1.005$ at $\Lambda a = 300$).
[OS] The round stack is closed FRW, whose Weyl tensor vanishes identically, for any $a(t)$
(`test_307` P2, symbolic). So $C = 0$ at the start is not an initial condition someone chose: there
is no other state to start in. The gravitational entropy starts at zero because the gravitational
configuration space starts at dimension zero, while matter can be thermal at the same time. That is
Penrose's split exactly: matter near its maximum, gravity at its minimum. From there $W_1$ grows
(monotone Hadwiger, §34h), lumps form, Flamm throats open, and the Weyl curvature grows: the second
law gets its low start from the same wall that fixes $G$. So the low-entropy start needs no hypothesis: Remark
31.3's birth rule forces it (Corollary 3.3).

**#5. The swampland conjectures — cobordism built in; no global symmetries and weak gravity follow
from no remnants (`test_307` P5).**
- [E4] **Cobordism.** Every leaf bounds a body in $E^4$: the closed leaf is $S^3 = \partial B^4$
  (§§14–16, 26a; $\chi(M^4) = \deg\nu = 1$, §34f). Every allowed background is null-cobordant by
  construction, and $W_3 = 2\pi^2\deg\nu$ is topological, so there is no topology change and no baby
  universe (§35a). McNamara–Vafa's conjecture is a property of the arena.
- [OS] **No global symmetries.** A global charge thrown into a hole is not seen outside, and the
  hole ends in a final burst with no remnant (Prop 41.5), so the charge cannot be conserved: Banks
  and Dixon's argument (Banks–Seiberg's form), with Prop 41.5 as its input instead of an assumption.
  Gauge charge is different: on a closed leaf its total is zero by the Gauss law (Remark 40.2a). The
  hosted $B + L$ is already broken by the instanton sectors the leaf admits (Prop 40.2).
- [E4/OS] **Weak gravity.** The Reissner–Nordström slice is a graph in $E^4$ outside $r_+$, and its
  vertex curvature is its surface gravity, $(r_+ - r_-)/2r_+^2$: Proposition 30.1 with charge
  (`test_307` P5). It goes to zero at extremality, where the throat becomes infinitely deep, growing
  as $M\ln(1/(r - M))$. So a hole near extremality cools toward $T = 0$ and never reaches
  Proposition 41.5's ending at the ceiling unless it sheds charge. With no remnants, a charged state
  with $q/(m\sqrt G) > 1$ must exist: the weak gravity conjecture, by Arkani-Hamed, Motl, Nicolis and
  Vafa's argument, with KS's theorem in place of their assumption. The hosted electron has
  $\sqrt\alpha\,m_P/m_e = 2.0\times10^{21}$, and Remark 40.2a guarantees the opposite charge is on
  the same leaf.

**#6. The firewall — Dissolved; read across the row (matrix rows 13 and 25; `test_307` P6).**
- [E4] **Geometry.** The leaf at $r = 2M$ is smooth, with vertex curvature $1/4M$ (Prop 30.1):
  $6\times10^{-40}\,\Lambda$ for a solar mass.
- [E4] **The horizon is a relative angle.** It is where the static leaf's normal is at $90°$ to the
  distant observer's (§46). The infalling leaf threads $r = 2M$ with its own normal (§29): there is
  nothing there for the infaller to hit.
- [OS] **The ceiling.** A firewall at the ceiling density, one cutoff length thick on the horizon,
  would weigh $6\Lambda M$ times the hole: $3/2$ even at $M_{\rm end}$, $2.4\times10^{39}$ for a solar
  mass. The horizon of hole plus layer lies outside the layer for every $M > (2/\sqrt3)M_{\rm end}$,
  which covers every hole that still has quanta to emit ($M > 2\sqrt3\,M_{\rm end}$, Prop 41.5). A
  firewall layer would turn the leaf edge-on outside itself: Ceiling–Flamm (Remark 34j.10) applied to the horizon
  itself.
- [OS] **ER=EPR.** AMPS's contradiction is monogamy: the late quantum entangled with both the early
  radiation and its partner across the horizon. On one leaf with two sheets joined at the throat (Prop 41.1),
  after the Page turnover (Prop 41.3) that partner and the early radiation are the same
  degrees of freedom across the throat (Maldacena–Susskind), and the thermofield double (§41.4) is the
  state.
- [OS] **Bohm.** The bundle's worldlines run through $r = 2M$ on the infalling matter's own leaves like any other
  surface; the guidance field is regular there (§29, §59).
- **Shannon.** The information leaves through the Page curve, and the burst carries the last
  bit (§58.5): nothing is stored at the horizon.
- **Liouville.** The throat's $Z \to -Z$ is a spatial isometry, the thermofield double (§41.4), not Liouville's
  $\alpha \to Q - \alpha$, which acts on the lift's exponents along $\ln a$ (§67.6).

**#7. Yang–Mills — Holds on the leaf: the curvature does the work.**
[E4] On the leaf: $b_1(S^3) = 0$, so no zero modes, and the gauge gap is $2/a$ (Prop 40.1); every
field is capped (Prop 40.3); the anomaly stiffens the kernel, $\sigma \to \sigma + dF^2$ with
$d = b_0/128\pi^2 > 0$ (Prop 40.4, `test_285`), the bag constant's sign; instantons stop at
$\rho_{\min} \approx 0.6$–$0.8\,\ell_p$ (Prop 40.4). $\mathbb R^4$ is flat and non-compact: its zero
modes and its infrared are exactly what the leaf's curvature removes. Every leaf is curved, and the
curvature does the work: on the walled leaf the interacting measure is built, finite, reflection positive and gapped
(§74, row 132).

**Names:** Lam, Minkowski, Guan–Li, Ge–Wang–Wu, Brezis–Nguyen, Bony, Borisov,
Conti–De Lellis–Székelyhidi, Cao–Hirsch–Inauen, Jost, Finkelstein–Rubinstein, Penrose, Starobinsky,
McNamara–Vafa, Banks–Dixon, Banks–Seiberg, Arkani-Hamed–Motl–Nicolis–Vafa,
Almheiri–Marolf–Polchinski–Sully, Maldacena–Susskind; DESI, DES, BICEP/Keck, LiteBIRD.

---

## §70. The $\Lambda$ route and the collapse smearing length — the $\Lambda$ route Holds as a reduction; no smearing length is needed
*Checked against canon and the current literature.*

### §70.1 The cosmological constant — Holds as a reduction
- **The arithmetic holds; it is §50's number** (`test_303` P4). On a de Sitter stack the reflection
  leaf's well carries $\Delta\rho = \Lambda^2/16\pi^2\ell^2 = 3/8\pi G\ell^2$, which is exactly the vacuum
  energy a de Sitter of radius $\ell$ needs, with coefficient one. It is a four-dimensionally
  isotropic vacuum stress, so it has $w = -1$ when $\ell$ is fixed (§50). Its ratio to the tension is $1/(\Lambda\ell)^2$, the number of Planck cells on the throat:
  Cohen–Kaplan–Nelson's holographic form, here with the coefficient derived rather than guessed.
- **What it does.** The $10^{-122}$ is a ratio, not a cancellation: the multipole sum on de Sitter's throat, the
  reflection leaf of Proposition 4a.2c, against the tension, $1/(\Lambda\ell)^2$. The one number is $\ell$, about
  $10^{61}\,\ell_p$, measured as $H_0$ is. The throat is not today's leaf: today's leaf is larger, $a = \ell\cosh(t/\ell)$, which
  is why $\lvert\Omega_k\rvert$ is small.
- **What sets $\ell$'s value** is ledger row 24. With $\ell$ from observation, the
  $5\times10^{-124}$ is $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$.
- **Why the Planck-scale $\sigma$ does not gravitate** (ledger row 59) is derived (Proposition 34k.7). The bare
  tension and the induced zero-point energy are one quantity (§34m, §71.3). It is the kernel's baseline, and its
  sweep counts $E^4$ distance, which is a boundary term in the history, so the $W_0$ rung is not a source.

### §70.2 The collapse smearing length — Not needed
- **The bound is 2.54 Å.** The Majorana Demonstrator (arXiv 2202.01343, with its erratum) gives $R_0 > 2.54$ Å at
  95% CL for Diósi–Penrose. A KS smearing set by the phonon cutoff, $k_D^{-1}$ to $\pi/k_D$ = 0.72–2.27 Å for
  germanium, sits below it.
- **Sampling and smearing.** The sampling theorem (§58.4) says a band-limited field can be
  rebuilt from samples at its Nyquist spacing. It does not say that the density of point nuclei is
  band-limited at their spacing: $\sum_I\delta(x - x_I)$ has every wavenumber. KS's own lift resolves a
  point mass as $Gm/r$ down to the bundle's width (Proposition 42.1, Theorem 43.1), and the only
  band limit on the lift is the wall at $\Lambda$. In a crystal a nucleus's displacement is the phonon
  field up to $k_D$, but its mass is still concentrated within the nucleus's own zero-point spread,
  about 0.06 Å.
- **Where it stands.** KS has no fundamental collapse and no localising noise: a measurement's outcome is the
  conditional wavefunction given the leaf's one configuration (§43.3, ledger row 26). The experiments exclude
  Penrose's rate with nuclear-scale smearing, and they constrain models with a noise term; the leaf's dynamics has
  none, so it predicts no spontaneous radiation at any sensitivity, and no smearing length is needed.

---

## §85. The refit: KS's late universe against DESI DR2, the CMB and three supernova samples — the closed leaf absorbs none of the evolving-$w$ preference, and curvature bounds the leaf — Holds (`test_322`)
*`test_322` (6 checks, all pass) runs the DESI + CMB part with the data embedded; the supernova combinations come
from the pipeline in `working docs/current/refit_24oct26/` (README, scripts and logs there).*

### §85.1 What was fitted
- **Models.** Flat ΛCDM; the KS window, $w = -1$ and $-0.0045 < \Omega_k < 0$ (§64.2); ΛCDM with $\Omega_k$
  free; flat $w_0w_a$CDM, DESI's alternative. Free: $\omega_b$, $\omega_{cb}$, $h$, and $\Omega_k$ or
  $(w_0, w_a)$; $\Sigma m_\nu = 0.06$ eV, $N_{\rm eff} = 3.044$.
- **Data.** DESI DR2 BAO, thirteen measurements with their covariance. The CMB as Planck 2018's
  distance priors $(R, \ell_A, \omega_b)$ (Chen, Huang and Wang 2019), in both the set derived for flat
  ΛCDM and the set derived with free curvature. Supernovae: Pantheon+ ($z > 0.01$), DES-SN5YR (the sample
  DESI DR2 used) and DES-Dovekie, DES's recalibrated sample (Popovic et al. 2026), each with the absolute
  magnitude marginalised. Union3 is not included.
- Profile likelihood; $\Delta\chi^2$ to $\sigma$ as DESI does.

### §85.2 The pipeline against the published numbers
| combination | published preference for $w_0w_a$ | here, flat priors | here, free-curvature priors | $(w_0, w_a)$ here, flat priors | published $(w_0, w_a)$ |
|---|---|---|---|---|---|
| DESI + CMB | 3.1σ | 2.2σ | 1.2σ | $(-0.46, -1.61)$ | |
| + Pantheon+ | 2.8σ | 2.1σ | 1.7σ | $(-0.86, -0.51)$ | |
| + DES-SN5YR | 4.2σ | 3.6σ | 3.4σ | $(-0.77, -0.77)$ | |
| + DES-Dovekie | 3.2σ (Popovic et al.) | 2.7σ | 2.3σ | $(-0.83, -0.63)$ | $(-0.803 \pm 0.054, -0.72 \pm 0.21)$ |

The quadrant and the central values match; the significance here is 0.5–0.9σ lower throughout with
the flat priors (the set derived for flat models), and lower again with the free-curvature set, which
marginalises over curvature and so constrains less. The cause is the CMB: Planck 2018's compressed distances here, where DESI used Planck PR4 with ACT lensing. So
for the size of the tension the published numbers are the reference, and the numbers here are a lower
bound on it.

### §85.3 What the data say about KS
- **$w = -1$.** In every combination the KS window's best fit sits on its flat edge, $\Omega_k \to 0^-$, and
  its $\chi^2$ is flat ΛCDM's (P3). The closed leaf absorbs none of the preference for evolving dark
  energy: with $w = -1$ the data lean flat to slightly open, not closed. Closed curvature and evolving $w$ are
  partly degenerate in principle; tested, the degeneracy runs the other way. So KS stands
  where ΛCDM stands: 3.1σ for DESI with the CMB, and 2.8σ, 3.8σ and 4.2σ with Pantheon+, Union3 and
  DES-SN5YR. DES's recalibration brings its number to 3.2σ (odds about 5 : 1), and DES Y6 gives
  2.3–3.2σ (§64.2). None of these is a confirmation. If one becomes one, it is a hosted field on top
  of the cosmological term, whose $w = -1$ is fixed (Corollary 5.3).
- **The leaf's size.** The window's edge, $\Omega_k = -0.0045$, is excluded: $\Delta\chi^2 = 14$–$17$
  with the free-curvature priors (3.7–4.1σ) and $25$–$27$ with the flat ones, against the window's best
  (P4). The $\Delta\chi^2 = 4$ floor sits at $\lvert\Omega_k\rvert < 0.0023$ (free-curvature priors) or
  $0.0012$ (flat priors) for DESI with the CMB, so the leaf's radius today is above $1.7\times10^{62}\,\ell_p$
  ($2.4\times10^{62}\,\ell_p$ with the flat priors), and Remark 5.6's $(\Lambda a)^2/2$ is about $2.9\times10^{125}$ or more (P5).
- **The open side.** With $\Omega_k$ free the best fit is flat to slightly open: $+0.002$ with the flat
  priors, where flat costs $\Delta\chi^2 = 2.4$–$3.2$, and $+0.0004$ to $+0.0008$ with the free-curvature priors,
  where flat costs at most $0.4$. A confirmed open universe is KS's cosmological kill condition (Corollary
  14.2). It is below 2σ today in every combination, and it is the number to watch.
- **$H_0$.** The KS window's $H_0$ is flat ΛCDM's, 68.5–69.0 km/s/Mpc here, and about 0.5 lower at
  $\Omega_k = -0.0045$ (P6). KS neither eases nor worsens the Hubble tension.

### §85.4 Where this leaves KS
- KS's late universe is ΛCDM on a closed leaf at least $1.7\times10^{62}\,\ell_p$ in radius, about 21 Hubble
  radii or more. Its cosmological kill condition, a confirmed open universe, is below 2σ in every
  combination. The evolving-$w$ preference, at 2–4σ, tests the field content: $w = -1$ is
  fixed, and a confirmed evolving $w$ would be a hosted field on top of the cosmological term (Corollary 5.3). Neither is
  confirmed. DESI's later releases, Union3's successors and the Rubin and Roman supernovae decide them.
- **Curvature and $w$ are separate tests.** Curvature inside KS's window absorbs none of the evolving-$w$ signal,
  so if it hardens it is the hosted field's.

| object | the jobs it does |
|---|---|
| **the leaf's radius today** | $\ge 1.7\times10^{62}\,\ell_p$ from DESI DR2 with the CMB at $\Delta\chi^2 = 4$ (§85.3, Remark 5.6), $\ge 2.8\times10^{62}\,\ell_p$ with the Lyman-$\alpha$ full shape; sets $(\Lambda a)^2/2$ at about $2.9\times10^{125}$ or more, the ladder's spacing |

---

## §110. Neutrino masses and the closed window — Holds for the background distances (`test_3027`); with CMB lensing, ledger row 76
*Checked here: Gemini's solver reproduces §85's refit ($\Delta\chi^2(\Omega_k = -0.002) = 3.25$ against the logged 3.22).*

Closed curvature shrinks the distance to last scattering $D_M(z_*)$ as extra neutrino mass does, so the closed window
cannot absorb a larger $\sum m_\nu$: it tightens it. On §85's data (DESI DR2 BAO with Planck 2018's distance priors, a
Fermi–Dirac transition for the neutrinos), with §85's free-curvature distance priors and a flat prior on $\sum m_\nu \ge 0$, the 95% bound falls from $0.111$ eV at $\Omega_k = 0$ to $0.079$ eV at
$\Omega_k = -0.0015$. The normal ordering ($\sum m_\nu \ge 0.059$ eV) is favoured over the inverted ($\ge 0.099$ eV), and an
inverted ordering would tighten the window to $\lvert\Omega_k\rvert < 0.0019$, $a_0 > 1.91\times10^{62}\,\ell_p$. Ledger row 74; with the lensing and the full
likelihood, rows 74 and 76.

---

# Part 22 — General relativity checked

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 41 | PPN $\beta = \gamma = 1$, light deflection $4M/b$; Nordström's $\gamma = -1$ | derived | the Flamm leaf and its tilt reconstruct Schwarzschild exactly |
| 135 | the uniform star is GR's exactly; inside matter the lapse is the tilt times the focusing of radial light by $\rho + p$ | derived | Jacobson's equation of state |
| 136 | every sector of the Einstein tensor checked: radiation, rotation (Gravity Probe B, LARES 2), the cosmological stack | derived | the induced field equations (§34e, §34k, §34l); Isaacson's flux and the quadrupole formula; Hartle's frame dragging; Friedmann on the stack |
| 75 | gravitational-wave memory and black-hole ringdown from the classical sector, which is GR's | derived | the classical sector is GR's (§84): the Bondi balance and Christodoulou's memory with §84.1's flux; Regge–Wheeler–Zerilli isospectrality, Leaver's spectrum, the greybody factors |
| 181 | BMS from placement: the four translations are the $\ell \le 1$ placement modes (gauge, §25a), Bondi's memory operator is §19's shell operator, the closed leaf's parent is Obata's operator with kernel the five placement modes; the soft limit finite on the closed leaf | derived | the BMS algebra; §19's traceless Hessian; Obata's operator; Weinberg's soft factor as Braginsky–Thorne memory |
| 203 | the corrugation's scalar quantum: even in $f$, so matter couples only in pairs, $\frac1{2\sigma}T^{\mu\nu}\partial_\mu\hat f\,\partial_\nu\hat f$; a binary's pairs carry $\sim(\hbar\Omega/M_{\rm Pl}c^2)^6$ of its quadrupole power; the bath never thermalizes it under the density cap, so $\Delta N_{\rm eff} < 10^{-4}$ from it | derived (a prediction) | §34ca's normal field; Proposition 34k.1's kernel; Gondolo–Gelmini's rate; Proposition 40.3's cap; conformal coupling on the stack (`test_262`) |

## §82. The uniform star: GR's exactly, leaf and lapse; the tilt is the whole lapse only where $\rho + p = 0$ — Holds (`test_317`)
*Mass sources the lift; this checks that the leaf gives GR inside matter after OS. `test_317`, 8 checks, all pass.
The field equations are induced (§34k), so the star's lapse is GR's, pressure and all. Inside matter the lapse is the
tilt times the focusing of radial light (§83.3), and the tilt alone is its vacuum case (P3, P5; §83.2).*

### §82.1 The leaf is GR's, exactly [E4]
- A uniform star of density $\rho$, mass $M$ and radius $R$ has as its leaf the round $S^3$ cap of
  radius $\mathcal A = \sqrt{3/8\pi G\rho}$ inside, Schwarzschild's own 1916 description, glued to the
  Flamm funnel outside. The slopes match at $R$, and the scalar curvature is $6/\mathcal A^2 = 16\pi G\rho$
  inside and $0$ outside: GR's spatial geometry, realized in $E^4$. (P1)
- At the ceiling density the cap radius is exactly $1/\Lambda$: Ceiling–Flamm again. (P1)

### §82.2 The rigid stack's lapse is the whole lapse for vacuum and vacuum energy; inside matter the field equations add the focusing [OS]

- Translate the whole leaf along the advance, a static stack. Its lapse is the advance–normal
  overlap, $(1 + w'^2)^{-1/2} = \sqrt{1 - 2Gm(r)/r}$, Proposition 25.7's rule.
- Outside, that is Schwarzschild exactly. Inside the uniform cap the reconstructed metric is
  de Sitter's static patch, with $p = -\rho$ in every direction (P2). The rigid stack reads any uniform
  region as vacuum energy, $w = -1$: the tension's own equation of state (§5, §70).
- Ordinary matter's lapse is Schwarzschild's interior, $N = \tfrac12(3\cos\chi_R - \cos\chi)$ on the cap.
  At the centre of a star with $2GM/R = 4/15$ it is $0.78$, where the rigid stack gives $1$. (P4)
- An exact GR identity: $(\ln N^2g_{rr})' = 8\pi G\,r\,g_{rr}(\rho + p)$, so
  $$N = N_{\rm tilt}\,\exp\Big(-4\pi G\int_r^R r'g_{rr}(\rho + p)\,dr'\Big).$$
  The lapse leaves the rigid stack's by exactly $\rho + p$, the combination row 17.8 already singles
  out: vacuum energy rescales, $\rho + p$ deforms. (P3, P4)
- Buchdahl's bound, $2GM/R < 8/9$, is $\cos\chi_R > 1/3$ on the cap. (P4)

### §82.3 Newtonian order: the dent law inside matter, the tilt in vacuum [E4 → OS]
- The dent law (Proposition 42.1), locally $-\nabla^2\zeta = 4\pi G\rho$, gives $1 - \zeta$ = GR's interior
  lapse to first order in $GM/R$. (P5)
- The tilt's $-\tfrac12\lvert\nabla w\rvert^2 = -Gm(r)/r$ gives a central potential of $0$ instead of
  $-3GM/2R$, and inside matter a force twice Newton's and outward: de Sitter's repulsion, as §82.2 says.
  (P5)
- So Remark 25.8's $\Phi_N = -\tfrac12\lvert\nabla w\rvert^2$ and §47's "the lift's slope" are the whole potential in
  vacuum. Inside matter the potential is the dent law's $\zeta$: the tilt is the potential of the mass inside $r$, and
  the shells outside $r$ add theirs, putting no slope in the leaf (§83.3).

### §82.4 What gives matter its lapse [M]
- No rigid motion of $E^4$ moves a round cap with a constant normal speed: its normal speed is
  $u\cdot x/\mathcal A$. GR's interior lapse has a constant part. It is the normal speed of a dilation,
  $\tfrac32\cos\chi_R$ (growth, $\ell = 0$), plus the translation $-\tfrac12e_4$ (restacking, $\ell = 1$):
  the advance's two motions (P6), in the ratio $3\cos\chi_R : -1$. A static star's leaves must stay isometric, so
  this is a reading, not a stack. On the round leaf every static lapse is a growth plus a restacking, and the growth
  is $\rho + p$ (§83.4).
- The field equations are Einstein's (§34e) and KS's own (§34k), so the interior lapse is the static lapse
  equation's, and the dent law gives its Newtonian limit. Their part along radial light is the focusing that takes
  the tilt to the lapse (§83.2–§83.3).

| object | the jobs it does |
|---|---|
| **$\rho + p$** | what deforms the native measure while vacuum energy only rescales it (row 17.8); exactly what moves the lapse off the rigid stack's (§82.2); the null energy that focuses radial light, Jacobson's equation (§83.2); on a round leaf the growth part of the lapse, $(\rho + p)N$ constant (§83.4); the second-order medium shift of $G$, $-(\rho + p)^2/8\sigma^2$ (Corollary 34k.2); zero for the tension, $w = -1$ |

---

## §83. The lapse inside matter: the tilt times the focusing of radial light, Jacobson's null equation; on the round leaf, growth plus restacking — Holds (`test_318`)
*The field equations are induced, so whatever pressure does to clocks in GR it does in KS. `test_318`, 8 checks, all
pass.*

### §83.1 The field equations hold inside matter
- The field equations are KS's own: Einstein's unchanged (§34e), induced (§34k), with the area law from the
  same cutoff (§34l), and that area law is the input from which Jacobson derives Einstein's equations
  as an equation of state (gr-qc/9504004). They hold inside matter with the hosted stress tensor,
  pressure included, so a star's lapse in KS is GR's. §82's checks show it: the leaf is
  Schwarzschild's, the lapse the field equations give is Schwarzschild's interior, and Buchdahl's
  bound holds.
- Inside matter the lapse is the tilt times the focusing (§83.3), the tilt alone being its vacuum case. Canon's only departures from GR
  inside matter are at the Planck scale: the kernel's caps (Proposition 40.3) and the medium effects of
  §34k. The shift in $G$, $-(\rho + p)^2/8\sigma^2$ (Corollary 34k.2), is about $10^{-189}$ in the Sun and
  $10^{-159}$ in a neutron star.

### §83.2 Why the lapse inside matter needs the focusing [E4 → OS]
- A leaf's shape knows the density and nothing else. The constraint fixes it from $\rho$
  ($R = 16\pi G\rho$), and at radius $r$ its slope, $w'^2 = 2Gm/(r - 2Gm)$, is set by the mass inside
  $r$. Pressure is in no leaf's shape, so no rule read off one leaf can give the clocks inside matter.
  GR's lapse needs one more equation, the one along radial light.
- Along radial light, with $k^t = E/N^2$ and $k^r = E/N\sqrt{g_{rr}}$,
  $$\frac{d^2r}{d\lambda^2} = -\frac{E^2}{N^2g_{rr}}\,(\ln N\sqrt{g_{rr}})', \qquad
  R_{ab}k^ak^b = \frac{2E^2}{rN^2g_{rr}}\,(\ln N\sqrt{g_{rr}})'. \qquad\text{(P1)}$$
  The tilt's lapse is $N\sqrt{g_{rr}} = 1$. Where radial light is unfocused, so that the areal radius is
  light's affine parameter, $N\sqrt{g_{rr}}$ is constant; the tilt is the whole lapse where light is unfocused
  all the way out to where the clocks are normalised. Inside a hollow shell light is unfocused and the leaf
  is flat, yet the clocks run slow by a constant, the shell's own focusing (R2's `test_600` P7). The null–null
  component of Einstein's equation, $R_{ab}k^ak^b = 8\pi G\,T_{ab}k^ak^b$, the form from which Jacobson derives
  it (§83.1), sets the focusing by the null energy, here $8\pi G(\rho + p_r)E^2/N^2$ (P1). So `test_317`'s identity is that equation along radial light,
  and the rigid stack is that equation with nothing on the right.
- Every case the tilt had been checked on has nothing on the right: Schwarzschild and
  Reissner–Nordström (§28, §30; a radial electric field's tension equals its energy density),
  de Sitter (§4a.2c) and Kottler (Remark 28.4). A star is the first case with $\rho + p_r > 0$: there radial light focuses, and the clocks slow with it.

### §83.3 The rule [OS]
- For every static spherical star, exactly,
  $$N = N_{\rm tilt}\,F, \qquad F = \exp\Big(-4\pi G\int_r^R r'g_{rr}(\rho + p)\,dr'\Big),$$
  the tilt times the focusing of radial light between $r$ and the surface. It holds on
  Schwarzschild's interior (§82.2), and on a star with no closed form, the Tolman VII density
  $\rho_c(1 - r^2/R^2)$ at $2GM/R = 0.3$ with TOV integrated numerically, to $5\times10^{-13}$. There the
  centre's clock runs at $0.69$ of the far rate, where the tilt alone gives $1$ (P8).
- Newtonian order (P2). $\ln N_{\rm tilt} \to -Gm(r)/r$, the potential of the mass inside $r$, and
  $\ln F \to -4\pi G\int_r^R\rho\,r'\,dr'$, the potential of the shells outside $r$. Their sum is
  Newton's potential, exactly, for any profile. The outer shells pull equally all round, so they exert
  no force at $r$ (Newton's shell theorem) and put no slope in the leaf there, but they still deepen
  the potential and slow the clock. A slope rule sees only the inner mass. That is why §82.3's tilt
  potential is $0$ at the centre and its force twice Newton's and outward. Outside a body there are no
  outer shells, which is why the tilt was exact in vacuum.
- So Proposition 42.1's dent law is this rule's Newtonian limit, and Remark 25.8's
  $\Phi_N = -\tfrac12\lvert\nabla w\rvert^2$ is its vacuum case.

### §83.4 On the round leaf: growth plus restacking [E4]
- On a round leaf the trace-free part of the static equation forces $\nabla_i\nabla_jN \propto h_{ij}$,
  so every static lapse is affine, $N = A - B\cos\chi$ (P3). The affine functions on a round $S^3$ are
  exactly the normal speeds of the conformal motions of $E^4$: a dilation about the leaf's centre gives
  a constant, translations and special conformal maps give $\ell = 1$, rotations give nothing (P3). In
  Remark 25.8's terms the lapse is a growth ($\ell = 0$) plus a restacking ($\ell = 1$).
- The growth is set by the matter: $(\rho + p)N = A/4\pi G\mathcal A^2$ throughout, which for uniform
  $\rho$ is hydrostatic equilibrium (P4). Vacuum energy has no growth: $A = 0$ is de Sitter, the rigid
  stack. Pure growth, $B = 0$, is the Einstein static universe's geometry, with $p = -\rho/3$.
  Schwarzschild's interior has $A = \tfrac32\cos\chi_R$ and $B = \tfrac12$: $B$ matches the outside's
  field at the surface, and $A$ its clock rate.
- On the round leaf the focusing is the growth: $d\ln F/d\chi = (A/N)\tan\chi$ (P4). Tilt times
  focusing and restacking plus growth are one rule read two ways.

### §83.5 Conformal flatness, and Buchdahl as growth beating restacking [M → OS]
- For any static perfect-fluid star the tidal field is the leaf's departure from roundness in $E^4$:
  $C_{\hat t\hat r\hat t\hat r} = \tfrac23(P - Q) = \tfrac{8\pi G}{3}(\rho - \bar\rho)$, with Remark 28.4's
  $Q = \kappa_{\rm sph}^2$ and $P = \kappa_{\rm mer}\kappa_{\rm sph}$ (P7). Schwarzschild's $-2GM/r^3$ is the
  Flamm leaf's. The Weyl tensor vanishes iff the leaf is umbilic, iff the density is uniform, and a
  uniform star's interior is conformally flat for every $(A, B)$ (P5).
- Its optical leaf $h/N^2$ is round, with curvature $K = (A^2 - B^2)/\mathcal A^2$ (P5). For $K > 0$ a
  Möbius chart makes $Kh/N^2$ the unit sphere, and the Euclidean interior is $(N^2/K\tilde r^2)\,\delta$
  on $E^4$ with $\ln\tilde r = \sqrt K\,\tau$. In that flat conformal frame the star's static direction
  is a dilation with concentric leaves: the advance itself, as for the closed FRW (§4a.2c), with the
  conformal factor on the leaf instead of along the advance.
- For Schwarzschild's interior $K\mathcal A^2 = \tfrac14(9\cos^2\chi_R - 1)$ (P6). Three cases:
  - growth beats restacking, $A > B$: $K > 0$, the static direction a dilation, and $2GM/R < 8/9$,
    Buchdahl's bound;
  - $A = B$: $K = 0$, the static direction a translation, and the centre's lapse zero;
  - $A < B$: $K < 0$, the static direction a rotation, the Euclidean form of a horizon (row 25.3), and
    the lapse zero on a sphere inside the matter. De Sitter, $A = 0$, is this case, its zero the
    cosmological horizon.
- [OS] So a static star exists while its growth beats its restacking. At the bound its centre stops
  advancing, where GR's central pressure diverges. Past it the lapse would vanish on a sphere inside the
  matter, a horizon, where no static matter can sit (Theorem 28.2). Such a star collapses, and collapse
  in KS ends at the kernel's density cap with no singularity (Corollary 29.2, §76).
- The round-leaf reading is for uniform density. The rule of §83.3 holds for every static star.

| object | the jobs it does |
|---|---|
| **the focusing of radial light** | what takes the tilt to the lapse inside matter (§83.3); Jacobson's $R_{kk} = 8\pi G\,T_{kk}$ along radial light (§83.2); at Newtonian order the potential of the shells outside $r$; on the round leaf, the growth part of the lapse (§83.4) |
| **Buchdahl's bound** | $\cos\chi_R > 1/3$ on the cap (§82.2); growth beats restacking, the optical leaf positively curved, the static direction a dilation (§83.5) |

---

## §84. The Einstein tensor, sector by sector: radiation, rotation and the cosmological stack — Holds (`test_319`–`test_321`)
*Every sector of the Einstein tensor has a check: `test_319` (radiation, 7 checks), `test_320` (rotation, 6) and
`test_321` (the cosmological stack, 4), 17 checks, all pass.*

### §84.0 The Einstein tensor, sector by sector

| sector | components | the KS object | checks | data |
|---|---|---|---|---|
| static | $G_{tt}$; radial null $G_{kk}$; angular | leaf shape from $\rho$; the tilt times the focusing by $\rho + p$ | §28, §30, Remark 28.4, §82, §83 (`test_317`–`test_318`) | Newton inside matter; Buchdahl |
| rotating | $G_{t\phi}$, the momentum constraint | the slip, and its curl | §84.2 (`test_320`) | Gravity Probe B; LAGEOS + LARES 2 |
| radiative | $G^{TT}_{ij}$, with the constraints $G_{00}$, $G_{0i}$ | the corrugation stretch; lift, leaf scalar and slip constrained | §84.1 (`test_319`) | PSR B1913+16, PSR J0737−3039, GW170817 |
| cosmological | $G_{\eta\eta}$, $G_{\chi\chi}$ | the concentric stack, the advance as conformal time | §25a; §84.3 (`test_321`) | none here |

Each passes because the field equations are induced Einstein (§34e, §34k, §34l; §83.1). What the
checks add is the KS reading of every component and the comparison with data.

### §84.1 Radiation [OS]
- *What can radiate (P1).* Plane waves $e^{i(kz - \omega t)}$ of the linearized field equations: off
  the light cone the only solutions are the four gauge modes; on it, $\omega = k$, there are exactly two
  more, $h_{xx} = -h_{yy}$ and $h_{xy}$, transverse and traceless. No other speed, no other polarization.
- *In the leaf's variables (P2).* Write the perturbation with the lift as the lapse $\Phi$, the leaf's
  scalar shape as $\Psi$, the slip as the transverse shift $S$, and the corrugation's coarse-grained
  stretch as $h^{TT}$. Then
  $$G_{00} = -2k^2\Psi, \qquad G_{0x} = \tfrac12k^2S_x, \qquad G_{zz} - \tfrac12(G_{xx} + G_{yy}) = k^2(\Phi - \Psi),$$
  none with a time derivative. The first is the dent law (Proposition 42.1) in Fourier form. The lift,
  the leaf's scalar shape and the slip follow the source instant by instant and carry nothing away:
  no monopole, dipole or breathing radiation. The only wave operator is on the corrugation,
  $G^{TT} = \tfrac12(k^2 - \omega^2)h$, and one $8\pi G\,T$ sources all four: one $G$.
- *Helicity (P3).* A rotation by $\theta$ about $k$ turns the radiating pair by $2\theta$. They are
  `test_192`'s two corrugation polarizations (§34ca), here shown to be the only radiation.
- *Energy (P4).* The averaged second-order Einstein tensor of a wave gives Isaacson's
  $t_{00} = \langle\dot h_{ij}\dot h_{ij}\rangle/32\pi G$, with the flux outgoing. On the leaf it is the weak-limit defect of
  $K\wedge K$, half from the leaf and half from the advance (Proposition 38.7).
- *The quadrupole formula (P5).* With $h^{TT} = (2G/r)\Lambda(n)\ddot I$ the flux integrates over the
  sphere to $P = \tfrac G5\langle\dddot I^{TF}_{ij}\dddot I^{TF}_{ij}\rangle$ (angular factor $8\pi/5$); a
  circular binary radiates $\tfrac{32}5G^4\mu^2M^3/a^5$, and the Kepler average reproduces
  Peters–Mathews' $f(e) = (1 + \tfrac{73}{24}e^2 + \tfrac{37}{96}e^4)/(1 - e^2)^{7/2}$ to $10^{-15}$.
- *The binary pulsars (P6).* PSR B1913+16 (Weisberg and Huang 2016): GR's $\dot P_b = -2.4021\times10^{-12}$
  from the published masses, against their $-2.40263\times10^{-12}$ (the $2\times10^{-4}$ gap is the
  masses' rounding), and the intrinsic $-2.398(4)\times10^{-12}$: $0.9983 \pm 0.0016$. PSR J0737−3039
  (Kramer et al. 2021): GR's $-1.24781\times10^{-12}$ against the observed $-1.247920(78)\times10^{-12}$,
  agreement to $9\times10^{-5}$ before the paper's small distance-dependent corrections, inside its
  quoted $1.3\times10^{-4}$.
- *Speed (P7).* Corrugations move at $c$ exactly (Remark 34j.7), inside GW170817's
  $-3\times10^{-15} \le \Delta v/c \le +7\times10^{-16}$.
- *Scope.* This is the classical wave. Its quantum is the stretch quantum, a corrugation pair bound through the leaf's
  own metric, with the free pairs' continuum above it (Remarks 34k.4–34k.5).

### §84.2 Rotation [OS; E4 → OS]
- *The momentum constraint (P1).* A stationary body's far field is
  $g_{0i} = -2G(\mathbf J\times\mathbf x)_i/r^3$, harmonic and transverse, Kerr's $g_{t\phi} = -2GJ\sin^2\theta/r$
  at first order in $a$, with Kerr's frame-dragging rate tending to $2GJ/r^3$. The exact Kerr leaf is §32's
  (Theorems 32.3–32.4, `test_621`).
- *Frame dragging is the curl of the slip (P2).* Matter held at rest has vorticity
  $\tfrac12\nabla\times g_{0i} = -\Omega_{LT}$. A gyroscope precesses against the distant stars at
  $\Omega_{LT} = G\big(3(\mathbf J\cdot\hat n)\hat n - \mathbf J\big)/r^3$, minus that vorticity:
  §42.4's $\mathbf B$, half the curl of the slip.
- *Inside matter (P3).* The $t\phi$ field equation at first order in the rotation is Hartle's,
  $(r^4j\bar\omega')'/r^4 + 4j'\bar\omega/r = 0$ with $\bar\omega = \Omega - \omega$, and
  $j = e^{-(\nu + \lambda)/2} = 1/N\sqrt{g_{rr}}$ is the reciprocal of §83's focusing $F$. The momentum that
  drags frames is $(\rho + p)(\Omega - \omega)$: the same $\rho + p$.
- *The uniform star (P4).* $I/MR^2 \to 2/5$ in the Newtonian limit; at $2GM/R = 0.3$,
  $I/MR^2 = 0.463$ and the centre is dragged at $0.31\,\Omega$.
- *Gravity Probe B (P5).* Polar orbit at 642 km, guide star IM Pegasi at declination $16.84°$: the
  geodetic rate $\tfrac32(GM)^{3/2}/c^2a^{5/2}$ and the frame-dragging rate $(GJ/2c^2a^3)\cos\delta$ on a
  circular orbit give $6621.0$ and $39.17$ mas/yr, GR's published $6606.1$ and $39.2$ to $0.2\%$, the difference
  being the idealized orbit ($a = R_\oplus + 642$ km, no oblateness). So the comparison with data is made with GR's
  own numbers, which lie within $1\sigma$ of the measured $6601.8 \pm 18.3$ and $37.2 \pm 7.2$ (Everitt et al. 2011).
- *LAGEOS and LARES 2 (P6).* The summed Lense–Thirring nodal drift,
  $2GJ/c^2a^3(1 - e^2)^{3/2}$ for each, is $30.66 + 30.66 = 61.32$ mas/yr, against the $61.3$ mas/yr with
  $0.2\%$ uncertainty of the LARES 2 measurement (Ciufolini et al., *Nature* 655, 332 (2026)).

### §84.3 The cosmological stack [OS; M]
- *Friedmann and acceleration (P1).* On $a(\eta)^2(-d\eta^2 + d\Omega_3^2)$ the field equations give
  $H^2 + 1/a^2 = 8\pi G\rho/3$ and an isotropic pressure, with $\dot H - 1/a^2 = -4\pi G(\rho + p)$ and
  $\ddot a/a = -\tfrac{4\pi G}3(\rho + 3p)$.
- *Solutions (P2).* Dust $a = A(1 - \cos\eta)$, radiation $a = A\sin\eta$ and the tension's de Sitter
  $a = 1/H_0\cos\eta$, with $\rho a^3$, $\rho a^4$ and $\rho$ constant.
- *The stack is $E^4$ up to $a^2/r^2$ (P3).* The Weyl tensor vanishes for every $a(\eta)$, and the
  Euclidean stack $a(s)^2(ds^2 + d\Omega_3^2)$ is $(a(\ln r)^2/r^2)\,\delta$ on $E^4$ with $s = \ln r$: the
  advance is the dilation and the leaves are concentric spheres. The conformal factor sits along the
  advance; in a uniform star it sits on the leaf (§83.5).
- *Light and $H$ (P4).* For radial light $R_{ab}k^ak^b = 8\pi G(\rho + p)(u\cdot k)^2$: the same $\rho + p$
  focuses light here as in a star, and it is what makes $H$ fall. For the tension, $\rho + p = 0$, neither
  happens.

### §84.4 Coverage
- Every sector of the Einstein tensor has a check, with the KS reading of each part: $G_{tt}$, the
  leaf's shape from $\rho$; the radial null part, the focusing by $\rho + p$, Jacobson's equation; $G_{ti}$,
  the slip, whose curl is frame dragging; $G^{TT}_{ij}$, the corrugation's stretch and the only
  radiation; the stack's two equations, Friedmann's.
- Two things beyond the field equations, and canon's answers. *The classical
  wave's carrier:* a corrugation is rough extrinsically and smooth intrinsically, because its rough
  second fundamental form cancels in the Gauss equation (Theorem 17.3, Proposition 17.4). So a
  classical wave is the coarse-grained stretch of corrugations (§34ca), and its dynamics are the induced
  action, which the finer corrugations produce for any metric (§34k). Remark 34k.4's continuum is the
  quantum two-point function of the composite, consistent with this (Remark 34k.5). *The wall:* there the
  continued tension stops being real (Remark 5.5), so a leaf tilted further would have no reading after
  OS, and Condition 18.1 excludes it. What canon says at the wall is the caps (Proposition 40.3),
  collapse ending below the ceiling (§76) and evaporation ending with no remnant (Proposition 41.5).
- *PPN, against Nordström.* [E4 → OS] The static vacuum leaf is the Flamm graph, whose induced metric is the
  Schwarzschild slice, and its tilt $\sqrt{1 - 2M/r}$ is the lapse (Proposition 25.7): the reconstruction is
  Schwarzschild exactly. In isotropic radius $g_{tt} = -(1 - 2M/\rho + 2M^2/\rho^2)$ and $g_{ij} = (1 + 2M/\rho)\delta_{ij}$ to the
  orders that matter, so $\beta = \gamma = 1$, and light is deflected by $(1 + \gamma)2M/b = 4M/b$. Nordström's scalar theory,
  $g = e^{2\phi}\eta$, has $\gamma = -1$ and bends no light, because null rays ignore a 4-dimensional conformal factor. In KS the
  one scalar lift stretches the leaf while the tilt slows the clock, with opposite signs, and that gives GR's $\gamma$
  (`test_631` P5). Cassini's $\gamma - 1 = (2.1 \pm 2.3)\times10^{-5}$ (Bertotti, Iess and Tortora 2003) is met.

### §84.5 The corrugation's scalar quantum: no scalar radiation and no relic [OS]
- *Even in $f$ (P1).* The leaf's one normal field is the lift at first order and the corrugation at second (§34ca): the
  swept area depends on $\lvert\nabla f\rvert^2$, and matter sees the corrugation through $df\otimes df$. So the action
  is even under $f \to -f$, and matter couples to the corrugation only in pairs. With $\hat f = \sqrt\sigma f$ and
  Proposition 34k.1's kernel the coupling is $\mathcal L_{\rm int} = \frac1{2\sigma}T^{\mu\nu}\partial_\mu\hat f\,\partial_\nu\hat f$,
  of dimension eight.
- *No scalar radiation from a binary (P8).* No source emits a single corrugation quantum, so a binary's scalar channel
  is pair emission, $P_{\rm pair} \sim M^2v^4\Omega^8/\sigma^2$, against the quadrupole formula's $GM^2v^4\Omega^2$: a
  ratio $\sim(\hbar\Omega/M_{\rm Pl}c^2)^6$, $10^{-282}$ for PSR B1913+16 and $10^{-242}$ at $\Omega = 10^3$ rad/s. A horizon
  radiates the same quantum thermally all the same (Proposition 41.3), because Hawking emission is set by the throat's
  Euclidean period, not by a coupling.
- *No relic (P2–P7).* For a bath scalar, $\phi\phi \to \hat f\hat f$ has $\mathcal M = -tu/2\sigma = -s^2\sin^2\theta/8\sigma$,
  vanishing forward and backward, and $\sigma_{\rm tot} = s^3/3840\pi\sigma^2$, so the rate density is
  $\gamma = 12T^{12}/\pi^5\sigma^2$ per species (by Gondolo–Gelmini's integral and by the direct phase-space integral)
  and $\Gamma/H \simeq (N/135)(T/M_{\rm Pl})^7$ for $N$ species. Equilibrium needs $T \simeq (0.85$–$1.05)M_{\rm Pl}$
  for $N = 100$–$400$. The density cap (Proposition 40.3), $\frac{\pi^2}{30}g_*T^4 < \sigma$, stops the bath first, at
  $T_{\max} = 0.503\,M_{\rm Pl}$ for $g_* = 106.75$, where $\Gamma/H \le 0.025$. The stack makes no corrugation quanta
  itself (conformal coupling, `test_262`), so whatever is present the bath made: at most $(\Gamma/H)(T_{\max})/7$ of
  equilibrium, and $\Delta N_{\rm eff} < 10^{-4}$ from this channel for every history under the cap. A thermal
  population would have given $\frac47(10.75/106.75)^{4/3} = 0.027$, half the two helicities' $0.054$; the
  cap forbids it. **The corrugon adds no dark radiation.** The stretch quantum couples with $G$, as GR's graviton does,
  so its thermal relic is GR's, at most $0.054$ at full equilibrium; a larger measured excess in $N_{\rm eff}$ is a
  hosted field's.

(`test_704`, ledger row 203. From AI Studio's audit of 24 December, Seam B and Exploration 1,
`working docs/current/ai_studio_audit_24dec26/`.)

| object | the jobs it does |
|---|---|
| **$\rho + p$** *(continued from §82)* | the momentum that drags frames inside a rotating star, with Hartle's $j = 1/F$ (§84.2); what makes $H$ fall, $\dot H - 1/a^2 = -4\pi G(\rho + p)$ (§84.3) |
| **the corrugation's stretch** | the only radiating part of the field equations: two helicity-2 modes at $c$ (§84.1); Isaacson's energy $\langle\dot h\dot h\rangle/32\pi G$; the quadrupole formula and the binary pulsars |

---

## §106. Memory and ringdown are GR's, from the classical sector; BMS from placement — Holds (`test_3026`, `test_3029`)
*Checked here: the numbers against Leaver's, Page's and Wiseman–Will's.*

The classical sector is GR's (§84), so memory and ringdown are GR's, and they are computed:
- **Memory.** The Bondi balance law with §84.1's Isaacson flux gives the linear memory and Christodoulou's nonlinear
  memory, $\Delta h_+ = \frac{G\,\Delta E_{\rm rad}}{24r}\sin^2\iota\,(17 + \cos^2\iota)$ (Wiseman–Will); its source, the corrugation's
  $K\wedge K$ stress, decays with $p = 1$ and passes Theorem 18.2.
- **Ringdown.** The axial (Regge–Wheeler) and polar (Zerilli) potentials are Darboux partners, $V = W^2 \mp W' - \beta^2$, so the
  two polarizations have the same spectrum; Leaver's continued fraction gives the quasinormal modes, which tend to the
  photon sphere's eikonal values $\Omega_c = \lambda_{\rm Lyap} = 1/3\sqrt3M$; the greybody factors give Page's fluxes, and
  with the corrugation as the gravitational channel the Page turnover (Proposition 41.3, `test_654`).
- **BMS from placement.** [E4/OS] The classical sector's asymptotic symmetries are BMS's, and KS's placement supplies
  their split into translations and proper supertranslations (`test_3026`):
  - *The algebra.* $SO(3,1)$ acts on the supertranslations $T(f)$; the $\ell \le 1$ functions are an ideal, the four
    translations ($[K_i, T(1)] = T(x_i)$, $[K_i, T(x_j)] = \delta_{ij}T(1)$), and the boosts ladder the $\ell \ge 2$ ones,
    $[K_z, T(P_2)] = \tfrac85P_1 - \tfrac35P_3$, with ten Jacobi triples exact (P1).
  - *The shear is §19's operator.* A supertranslation's physical shear on a shell is §19's traceless Hessian
    $T_{AB}[f]$, and $D^AD^BT_{AB}[Y_\ell] = \tfrac12\ell(\ell+1)(\ell-1)(\ell+2)Y_\ell$ is Bondi's memory operator, with
    $\lVert T[Y_\ell]\rVert^2 = \tfrac12\ell(\ell+1)(\ell-1)(\ell+2)\lVert Y_\ell\rVert^2$ and zero curl: it vanishes exactly at
    $\ell \le 1$, the translations, which are Theorem 19.1's kernel (P2). Its Green function $(1 - x)\ln((1 - x)/2)$ has
    Legendre coefficients $2(2\ell+1)/\ell(\ell+1)(\ell-1)(\ell+2)$ (P4).
  - *On the closed leaf* the parent is Obata's operator, the trace-free Hessian of §79.1, with
    $\lVert\mathring L_{Y_n}\rVert^2 = \tfrac23(n^2 - 1)(n^2 - 4)\lVert Y_n\rVert^2$: zero exactly on the five placement
    modes $n = 1, 2$, the dilation and the four translations of $E^4$ (matrix row 24) (P3).
  - *Restacking is gauge, shear is memory.* The restacked round leaf $X = (a\sin\chi\,\hat n, -a\cos\chi + V)$ has
    $g_{00} = N^2 + g_{\chi\chi}(N^\chi)^2$ and $g_{0\chi} = g_{\chi\chi}N^\chi$, an ADM lapse and shift, with kinetic integral
    $2\pi^2a^3(\dot a^2 + \dot V^2)$ least at $\dot V = 0$ (§25a); an $\ell = 2$ shear has $T_{\theta\theta}[P_2] = \tfrac32$ and
    changes the shell's lengths at first order, where $\ell = 0, 1$ give $T = 0$ (P9).
  - *Massive and massless memory* come from one Bondi equation, $D^AD^BT_{AB}[(1 - v\cdot n)\ln(1 - v\cdot n)] =
    (1 - v^2)^2/(1 - v\cdot n)^3 - 1 - 3v\cdot n$, and the memory's $p = 1$ decay passes Theorem 18.2's ball average (P6).
    On the de Sitter stack the retarded modes solve $(\partial_\eta^2 + n^2 - 2\sec^2\eta)g_n = 0$, Proposition 4a.2d's
    well, and sum to the tail $\tfrac1{4\pi}\theta(\Delta\eta - \chi)$ inside the light cone, the strain scaling as $1 + z$ (P7).
  - *The soft limit.* Weinberg's soft factor is the Braginsky–Thorne memory, gauge-invariant because $G$ is universal;
    on the closed leaf the infrared gap $\omega_{\min} = \sqrt6/a$ makes the soft integral finite, growing as
    $\ln(\omega_{\max}a)$ (P8).

  The split BMS needs, four translations and the rest, is the split KS already has: placement at $\ell \le 1$, gauge,
  and shear at $\ell \ge 2$, memory.
- **Ledger rows 75 and 181** are derived.

---

# Part 23 — The octality matrix and what two leaves share

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 23 | $\zeta_{TT}(0) = 10$; scalar shape modes $\zeta(0) = -5$ | derived (theorem) | (i) Hurwitz continuation of the TT spectrum, even-power class; (ii) Gilkey's odd-dimension lemma with the Lichnerowicz intertwining $(-\Delta + 2)\mathcal K = \mathcal K(\Delta_H - 4)$: trace-free 0, $\mathrm{im}\,\mathcal K$ $-10$, TT $+10$; (iii) sector by sector, exact $-5$, coexact $-5$; scalar $-5$ via Obata's operator |
| 33 | at the round sphere $DF_\gamma = DC_\gamma$ (the linearised Cotton operator), pointwise on all of $\mathrm{Sym}^2$ | derived | vary $\tilde K$ and the Schouten tensor at $\gamma$ |
| 35 | $2{\star}DF_\gamma$ is Branson's third-order intertwiner on $\mathrm{Sym}^2_0$: eigenvalues $\pm n(n^2 - 1)$ on the chiral summands of TT, $DY_\gamma(\Omega^{-2}\Phi^*H) = \Omega\Phi^*DY_\gamma(H)$, the exact sequence $0 \to \mathfrak{so}(4,1) \to \mathfrak X \to \mathrm{Sym}^2_0 \to TT \to 0$ | derived | $DF = DC$; Cotton–York; curl spectrum by Peter–Weyl |
| 40 | $\mathrm{Tr}_\zeta(\delta^2J\vert_{TT}) = 0$; $\zeta_{TT}(0) + 2\zeta_{\rm scal}(0) = 0$ (its reading as two scalar towers is a lead); GR's constraint and realizability act on complementary sectors (conformal versus TT); level by level $\mathrm{Tr}_{TT,n}(\delta^2J) = -\tfrac18\mathrm{Tr}_{{\rm scal},n}((B^2-1)(B^2-4))$ | derived | Hurwitz/Riemann sums; MA Prop 6.2 and Thm E |
| 62 | the full shape derivative of a moving, non-round wall | open | — |
| 63 | a wall-adapted displaced stack (cell 35.7 uses fixed observations of the free kernel) | open | — |
| 64 | whether the advance's angular transfer (the four-ball's Poisson kernel) carries material density | open | — |
| 65 | whole-leaf branch weights for absolute curvature (row 36) | open | — |
| 72 | the slip's helicity $\int A\cdot B$ as a Chern–Simons level (Moffatt; the Hopf rotation as a Beltrami field) | lead | the homogeneous Hopf slip: helicity $4\pi^2\Omega^2$, its leaf Berger with $\lambda^2 = 1 + \Omega^2$, realizable only at $\Omega = 0$, so no leaf carries it (§40a.8, `test_3025` P7) |
| 130 | the conformal Fisher coefficient $d^2/(d+1)$ is $\sigma$'s 9/4 only in $E^4$; one leaf, one number | derived | the conformal Fisher ladder $d^2/(d+1)$ (§69.3); Route 2 in every dimension and the bathtub principle (§71.2–§71.3); the tilt's information read two ways (§71.4); the $d$-leg star's length less its effective resistance, crossing the complete-graph tensor ladder $d^2/4$ only at $d = 3$ (§69.3, `test_651`, `test_688`, `test_3093`) |
| 131 | the octality matrix: thirty-seven objects in thirteen fields; every cell of rows 1–30 in fields 1–8 read; four cells of rows 31–37 there have no reading; fields 9–13 (twistors, optimal transport, contact geometry, quantum information, elasticity): 114 cells checked by name, 3 proved, 32 stated, 21 leads, 15 without a reading | derived | the stage operator $\sqrt{D_0}$ under every row (§78.1); the cells rederived from KS's own objects (§65–§67); the matrix as a graph (§86); fields 9–13 by `test_3071`, `test_3072`, `test_3073`, `test_685` |
| 164 | cell 35.8 at the self-dual point: $E_4(i)$'s lemniscatic values, $\sum\sigma_3(m)(1/m + 1/2\pi m^2)e^{-2\pi m} = \pi/1440$, and $\pi^{-s}\mathcal M[\mathcal E](s) = \tfrac18(s^2 - 1)\Lambda(2 + s)\Lambda(2 - s)$ | derived | Ramanujan's self-dual identity; $\sum\sigma_3(m)m^{-w} = \zeta(w)\zeta(w - 3)$; duplication and the functional equation |
| 167 | the stack is Markov along the advance | derived | cell 35.3; §78.3 |
| 171 | Pólya's kernel is the one positive direction of the pairs-and-ignitions form | derived | §69.4; the leaf's form $4 - n^2$ |
| 184 | the price of a shared bit is the ladder energy: OpenAI's tensor price of one bit shared across a convex leaf, the first intrinsic volume of its hull, is $E = \int T\,dS = \tfrac1{4\pi}\int\sigma_2\,dV$ with coefficient one; it sees only the $\ell = 0$ part of the support function, $E = \tfrac{3\pi}2\bar h$; $dE = T\,dS$ along the advance and $TE = \tfrac34$; on a time-symmetric leaf it is $2GM$. At $d = 3$ their exponent $9/4$ is $\sigma$ and the conformal Fisher coefficient, and the tripod rate is the star's length less its effective resistance | derived | Hadwiger's degree-one valuation; Minkowski's formula; Gauss; Proposition 34f.1; the tripod principle (OpenAI 2026); the conformal Fisher ladder (§69.3); on $d$ legs Zhou's quadratic mass, ratio $d^2/4$, crossing it only at $d = 3$ (`test_688`, `test_3093`) |

## §77. Poincaré, the leaf in $E^4$, and the Möbius group — Holds (`test_632`)
*Each statement is classical mathematics or a reading of canon, and the joining is KS's. §77.6 (a)–(c) are checked in
`test_632`.*

### §77.1 What simple connectivity says, exactly [M/OS]
- [OS] Any spacetime with a time function splits as $\mathbb R\times\Sigma$ (Geroch 1970; smoothly,
  Bernal and Sánchez 2003), so $\pi_1$ of spacetime is $\pi_1(\Sigma)$ whatever the matter does. §75
  is therefore not a statement about FRW slices. In KS the time function is the advance, and §75
  holds wherever the advance holds, around black holes included.
- It is not causal connectedness: closed FRW is simply connected and still has particle horizons.
- It is not chronology protection on its own: Gödel's universe is $\mathbb R^4$, simply connected,
  with closed timelike curves through every point (§27). The time function protects; simple
  connectivity removes the handle route (§75.3).
- It does not forbid repeated images. Lensing makes them, and on $S^3$ light can go round, but all
  of them lie in one homotopy class. §75 forbids images from different classes, which is what the
  matched-circle searches test.
- The stronger link is Geroch's topology-change theorem (1967): a compact, time-oriented region of
  spacetime joining two slices of different topology contains closed timelike curves. Tipler (1977)
  adds that under energy conditions it is singular. [OS] While the advance is a time function the
  leaf cannot change topology: one leaf, protected by the advance. At the ceiling the kernel governs the
  leaf (§76.3).

### §77.2 The leaf's topology from the embedding [M]
- **Hadamard's argument is a Poincaré argument.** On a closed leaf $\det\mathbb M = (\det S)^2$. If
  $\det\mathbb M > 0$ everywhere, the Gauss map from the leaf to $S^3$ is a local diffeomorphism, so
  a covering. $S^3$ has no nontrivial coverings, so the leaf is $S^3$, and convex. The leaf takes
  its simple connectivity from the sphere of directions its normal can point in. This is Theorem C's
  route (Hadamard, Sacksteder, do Carmo and Lima), and no Perelman is needed on the convex branch.
- **The fence.** A closed leaf has a point where every principal curvature is positive. A principal
  curvature that changes sign along a path passes through zero, so any region where the leaf bends
  the other way (a Flamm-like region, as in §20's reach note) is separated from the convex part by
  the set $\det\mathbb M = 0$. Every such region is fenced off by the degenerate branch (§39). This
  bears on §26c.
- **Smoothness excludes Poincaré's own counterexample.** His 1904 homology sphere, the dodecahedral
  space $S^3/I^*$, is not a smooth hypersurface of $E^4$: it would bound a smooth spin homology ball on
  each side, which forces its Rokhlin invariant to vanish, and the invariant is 1. It does embed
  topologically (Freedman). So the $C^2$ that realizability needs is what excludes it.
- **The spin group, not the rotation group.** $\mathbb{RP}^3$, which is $SO(3)$ as a manifold, and
  every lens space fail Hantzsche's condition (1938): if a closed 3-manifold embeds in $S^4$, the
  torsion of its $H_1$ is a direct double $G\oplus G$, and theirs is cyclic. The double cover
  $SU(2) = S^3$ embeds as the equator. A leaf can be the spin group and never the rotation group,
  which is §75.4's spin structure seen from topology.
- **Realizability finishes what topology starts.** $S^3/Q_8$ embeds smoothly, as the boundary of a tube around
  $\mathbb{RP}^2 \subset S^4$, and so does $T^3$. Realizability excludes them: a flat $T^3$ has
  $\det\mathbb M \equiv 0$ and so no elliptic point; a round space form would make its Gauss map a
  covering of $S^3$ by a manifold that is not simply connected; hyperbolic spaces have
  $\det\mathbb M < 0$.
- **The observation.** Luminet et al. (2003) proposed that space is Poincaré's dodecahedral space, to
  account for the weak lowest multipoles of the microwave background; the matched-circle searches
  found nothing (§75.2). KS excludes it before the data, on two independent grounds: Rokhlin, and the
  Gauss map.

### §77.3 Inside the leaf [M]
Whether every smooth $S^3$ in $E^4$ bounds a standard smooth 4-ball is the smooth four-dimensional
Schoenflies problem, unsolved in mathematics and tied to the smooth four-dimensional Poincaré conjecture. KS's leaves
settle it for themselves: they are level sets of the advance, which has one
critical point, the centre, and flowing along the advance identifies the inside of a leaf with a
round ball. An exotic inside would need extra critical points, a leaf that changes topology as it
grows, which §77.1 ties to closed timelike curves after OS.

### §77.4 Complexification, compactification, and the quarter turn [M]
- **One involution, read three ways.** Proposition 4a.2c has the $E^4$ and OS halves: with the
  stack's weight, $E^4$ is the round $S^4$ of radius $\ell$, the reflection leaf is its equator, and
  inversion through that leaf is the reflection (Proposition 44.1). In complex form, the quadric
  $z_0^2 + \dots + z_4^2 = \ell^2$ in $\mathbb C^5$ has two real slices: everything real gives $S^4$,
  and $z_0$ imaginary gives de Sitter. Each is the fixed set of an antiholomorphic involution,
  $c_E(z) = \bar z$ and $c_L(z) = (-\bar z_0, \bar z_1, \dots, \bar z_4)$. Their product $c_E c_L$ is
  $z_0 \mapsto -z_0$, the OS reflection, and the only points the two slices share are those with
  $z_0 = 0$: the leaf $S^3(\ell)$. So the leaf is where the two signatures are one space. With
  $\sigma = \ln(r/\ell)$ the same stack is the cylinder $\mathbb R\times S^3$ (radial quantization,
  Fubini, Hanson and Jackiw 1973).
- **The quarter turn as a textbook construction.** The reflection splits the symmetries into the part
  it keeps, $\mathfrak h$ (rotations of the leaf), and the part it flips, $\mathfrak q$ (moving the
  normal). The c-dual is $\mathfrak h + i\,\mathfrak q$ (Neeb and Ólafsson): the $i$ goes on the
  normal direction and nowhere else, which is §46's quarter turn. The same duality takes the sphere of
  normal directions, $S^3 = SO(4)/SO(3)$, to velocity space, $H^3 = SO(3,1)/SO(3)$: [E4] tilts of the
  normal, [OS] boosts.
- **Liouville selects the round leaf.** In dimension 3 and above every conformal map is Möbius
  (Liouville), so the hypersurfaces a conformal reflection fixes pointwise are round spheres and
  hyperplanes, and nothing else. An exact OS reflection through a leaf, for a conformally invariant
  measure, therefore forces the leaf to be round. The reflection leaf's roundness is not a choice.
- **Poincaré's ball.** The conformal group of the leaf, $SO(4,1)$, is the isometry group of the
  hyperbolic ball the leaf bounds in Poincaré's model, and the same group is de Sitter's
  (Proposition 4a.2c). §77.6 (c) finds that ball in canon's own measure.
- Penrose's twistor picture (Euclidean $S^4$ and compactified Minkowski space as real slices of one
  complex quadric) and the Gibbons–Hawking and Hartle–Hawking gluing at the waist hold the
  complexified picture. The KS reading is that the leaf is the common fixed set.

### §77.5 Möbius is forced
- The shell constructions are built from round spheres: Szekeres's shells (§21), the stack, and the
  restacked foliations (§25a, Proposition 4a.2c). By Liouville the maps that carry round spheres to
  round spheres are exactly the Möbius maps, so every such construction carries the Möbius group.
  §21's chart is that group acting on each shell's $S^2$.
- The Frobenius integrals (§7) are the level sets that make the shells and the leaves. The level-set
  function is regular exactly where the lapse, the gap to the next shell or leaf, is positive in every
  direction, and §77.6 (a) and (b) turn that condition into a light cone.
- **The $\ell = 1$ row is the Möbius row.** On a round $S^n$ the conformal vector fields are the
  Killing fields plus the gradients of the first harmonics, and the conformal factor of $\nabla f$ is
  $f$ itself (Obata's $\nabla\nabla f = -f\gamma$). So the Möbius generators that are not rotations
  are pure $\ell = 1$, which is why §21's chart flow is purely $\ell = 1$ (Corollary 21.4). The row's
  entries are this group acting: Obata's diffeomorphism, restacking, the four tilts (de Sitter's four
  boosts after OS), the Möbius chart and the canal drift.

### §77.6 Equivalences (`test_632`)
**(a) Szekeres shell crossing is a light cone.** Write the quasi-spherical data of Definition 21.1 as
$V = (A, B_1, B_2, C)$ with $A = 1/2S$, $B_1 = -P/2S$, $B_2 = -Q/2S$, $C = (P^2+Q^2+S^2)/2S$, and give
$\mathbb R^4$ the form $\mathcal Q(V) = 4(AC - B_1^2 - B_2^2)$, of signature $(1,3)$, with
polarisation $\mathcal B$. Then:

1. $\mathcal Q(V) = 1$. Szekeres's normalisation $4(AC - B_1^2 - B_2^2) = \varepsilon$ says $V$ is a
   unit vector, and the classes $\varepsilon = +1, 0, -1$ are $V$ timelike, null and spacelike.
2. $-\mathcal Q(dV) = (dP^2 + dQ^2 + dS^2)/S^2$. So $(P, Q, S)$ is the point $V$ on the unit
   hyperboloid $H^3$ in Poincaré's upper half-space, and canon's chart drift dipole has
   $|\vec W| = |V'|$.
3. $E = \tfrac12\,\mathcal B(V, N)$ with $N = (1, -p, -q, p^2 + q^2)$ null. Szekeres's $E$ pairs the
   shell's vector with the null direction of the point $(p, q)$ of its sphere, and Theorem 21.3's
   $E'/E = -\vec W\cdot\hat n$ is the log-derivative of that pairing.
4. For $Y = \Phi V$, $\mathcal Q(Y') = \Phi'^2 - \Phi^2|\vec W|^2$.

So the lapse $H = \Phi' + \Phi\,\vec W\cdot\hat n$ (Corollary 21.6) is positive in every direction
exactly when $\Phi' > \Phi|\vec W|$. That is Hellaby and Krasiński's no-shell-crossing condition (2002,
their eq. 92), and it holds exactly when $r \mapsto \Phi V(r)$ is a timelike curve in
$\mathbb R^{1,3}$. Shells first touch where the tangent is null, in the one direction
$\hat n = -\hat W$, and cross where it is spacelike. The Möbius chart freedom is $SO^+(1,3)$ acting on
$V$. [M] This $\mathbb R^{1,3}$ is the light-cone model of each shell's $S^2$, an auxiliary space and
not spacetime; after OS it is Penrose's celestial-sphere picture, in which the Möbius group of the
sky is the Lorentz group. *Proof:* items 1–4 are direct computation, and the lapse statement is
Theorem 21.3 with $\min_{\hat n}\vec W\cdot\hat n = -|\vec W|$. The Szekeres papers checked (Hellaby
and Krasiński 2002; Georg and Hellaby 2017; Buckley and Schlegel 2019) state the condition as bounds
on $P', Q', S'$; none writes it as a timelike condition. With row 34.7's Fisher metric on the same $(P, Q, S)$,
$\tfrac43(dP^2 + dQ^2 + dS^2)/S^2$, the condition reads: shells first touch where the chart's Fisher speed reaches
$\tfrac2{\sqrt3}\,\Phi'/\Phi$ (§78; `test_314` P3). (`test_632` P1–P3.)

**(b) Round leaves never cross exactly when their curve is timelike.** A round 3-sphere of centre $c$
and radius $R$ is the unit spacelike vector
$\mathsf S = \big(c,\ \tfrac12(1 - |c|^2 + R^2),\ \tfrac12(1 + |c|^2 - R^2)\big)/R$ in $\mathbb R^{5,1}$,
so the space of round leaves is de Sitter $dS_5$, with
$\langle d\mathsf S, d\mathsf S\rangle = (|dc|^2 - dR^2)/R^2$. Hence a one-parameter family of round
leaves is nested, never crossing, exactly when its curve is timelike; consecutive leaves touch where
it is null and cross where it is spacelike, and then the family has an envelope, a canal
hypersurface. For two leaves $\langle\mathsf S_1, \mathsf S_2\rangle = (R_1^2 + R_2^2 - |c_1 - c_2|^2)/2R_1R_2$,
the inversive distance. It is $\cos\theta$ for leaves crossing at angle $\theta$ and
$\cosh\Delta\sigma$ for concentric ones, so crossing continues to nesting by $\theta = i\,\Delta\sigma$.
The concentric stack is a timelike geodesic of unit speed in $\sigma = \ln(r/\ell)$: **the advance is
its proper time.** The two limit points $r = 0$ and $r = \infty$, the poles of Proposition 4a.2c, are
its null ends, and inversion through the reflection leaf is
$\mathsf X \mapsto \mathsf X - 2\langle\mathsf X, \mathsf S_0\rangle\mathsf S_0$, which takes the leaf at
$\sigma$ to the leaf at $-\sigma$. That the space of spheres is de Sitter is classical Möbius geometry
(Lie, Darboux; Hertrich-Jeromin), and that nesting is timelike separation is the causal structure of
holography's kinematic space (de Boer, Haehl, Heller and Myers 2016). The KS reading, the advance as
proper time and the reflection as time reflection, is new. [M] This de Sitter is the space of
leaves, not spacetime; OS remains the bridge to spacetime. (`test_632` P4–P5.)

**(c) Canon's conformal family is Poincaré's ball, and the quarter turn separates it from the sphere
space.** The family of `test_311` P3, $s^3/(|x - X|^2 + s^2)^3$ on the leaf in a stereographic chart,
is the Poisson kernel of the hyperbolic ball $H^4$ that the leaf bounds, at the point $(X, s)$. Each
point inside Poincaré's ball is one measure on the leaf, and canon's Fisher metric
$\tfrac94(dX^2 + ds^2)/s^2$ is $\tfrac94$ times the hyperbolic metric (the ladder $d^2/(d+1)$ gives $\tfrac12$
at $d = 1$, the known Fisher metric of the Cauchy family). The round 2-spheres on the leaf, with centre
$X$ and radius $s$ in the same chart, form $dS_4$ with metric $(dX^2 - ds^2)/s^2$. Both are spaces of
the leaf's conformal group, $H^4 = SO(4,1)/SO(4)$ and $dS_4 = SO(4,1)/SO(3,1)$, and on the chart they
differ only by $ds \to i\,ds$: the quarter turn on the size direction alone. After OS, $SO(4,1)$ is de
Sitter's group (Proposition 4a.2c). On the chart the two match by the quarter turn; as spaces they
are $H^4$ and $dS_4$. The density is the hyperbolic Poisson kernel studied by Itoh and Shishido (`test_632` P6; §78.2).

**(d) Liouville's selection (§77.4).** A hypersurface of $E^4$ is fixed pointwise by a conformal
involution exactly when it is a round sphere or a hyperplane.

**(e) The Higgs at the wall (ledger row 61).** In the continuum, $\phi^4$ in four dimensions is trivial
(Aizenman and Duminil-Copin 2021). With the wall there is no continuum limit to take, so the Higgs
quartic is a finite datum at the wall, by the same move as §74. The measured Higgs mass puts the
quartic and its running near zero close to the Planck scale (Buttazzo et al. 2013), and Shaposhnikov
and Wetterich (2009) predicted 126 GeV from a vanishing quartic there. §97 gives it: the quartic at the wall
is measured, $\lambda(\Lambda) = -0.0099 \pm 0.0036$ (`test_636`). The wall's maximum-entropy law governs the
corrugation, whose height is a displacement of the leaf, and leaves a matter scalar's potential to measurement.

*Status:* (a) is new, not found written down; (b)–(d) are classical pieces with a KS reading; (e) is answered in §97.

**References:** Geroch, J. Math. Phys. 8, 782 (1967) and 11, 437 (1970); Bernal and Sánchez, Commun.
Math. Phys. 243, 461 (2003); Tipler (1977); Hantzsche, Math. Z. 43 (1938); Rokhlin (1952); Freedman,
J. Diff. Geom. 17, 357 (1982); Hillman, arXiv 2408.10535; Budney and Burton, arXiv 0810.2346; Luminet
et al., Nature 425, 593 (2003), astro-ph/0310253; Fubini, Hanson and Jackiw, PRD 7, 1732 (1973); Neeb
and Ólafsson, *Reflection Positivity* (2018), arXiv 1802.09037; Hertrich-Jeromin, *Introduction to
Möbius Differential Geometry* (2003); de Boer, Haehl, Heller and Myers, JHEP 08 (2016) 162, arXiv
1606.03307; Hellaby and Krasiński, PRD 66, 084011 (2002), gr-qc/0206052; Georg and Hellaby, arXiv
1702.05347; Buckley and Schlegel, arXiv 1908.02697; Aizenman and Duminil-Copin, Ann. Math. 194 (2021),
arXiv 1912.07973; Buttazzo et al., arXiv 1307.3536; Shaposhnikov and Wetterich, arXiv 0912.0208.

---

## §78. Rows 31–37 of the matrix, and one stage operator under every row — Holds (`test_314`)
*`test_314` checks every result independently, 29 checks, all pass.*

### §78.1 One stage operator under every row [M]
Write $B = \sqrt{D_0} = \sqrt{-\Delta + 1}$ on the unit leaf, so $B = n$ on level $n$ (row 26). Every
operator in rows 31–37, and in the older rows they meet, is a function of it:

| object | as a function of $B$ | rows |
|---|---|---|
| the leaf Laplacian | $-\Delta = B^2 - 1$ | 26 |
| the native one-leaf precision | $2\sigma a^2B$; $B$ is Branson's $P_1$ (§66) | 15, 20, 26 |
| the dent operator | $-\Delta - 3 = B^2 - 4 = (B - 2)(B + 2)$ | 4, 12, 28, 33 |
| the leaf Paneitz covariance | $(A_P/4)P_3^{-1}$ with $P_3 = B(B^2 - 1)$, Branson's order-three operator | 7 |
| the Paneitz-pushed density covariance | $A_Pc^2(B^2 - 4)^2/4B(B^2 - 1)$ | 7.4 |
| the dent-to-$Q$ response | $(B^2 - 1)(B^2 - 4)$ | 7.4, 28.7, 33.4 |
| the support-area Fisher metric | $(B^2 - 4)^2/a^2$ | 33.7 |
| the advance's oscillators | $d\Gamma(B)$ | 8.3, 20, 22 |
| the advance's angular transfer | $e^{-u(B - 1)}$, the four-ball's Poisson kernel | 2.7, 22 |
| the stage heat trace | $\mathrm{Tr}\,e^{-tB^2}$ | 26.6 |
| the sharp-Sobolev and critical-Liouville second variations at the round profile | $2(B - 2)$; $P_3 - 6 = (B - 2)(B^2 + 2B + 3)$ | 12 |

So rows that meet in the same integers meet in the same operator. The dent, the sharp-Sobolev and
the critical-Liouville second variations share one kernel, $B = 2$, which is $\ell = 1$: the Möbius
row (row 12, §77.5). (`test_314` P1)

### §78.2 The conformal family is Poincaré's ball, and its 9/4 is the native precision's operator [M]
- The family $p = u^3$, $u = (\alpha - \beta\cdot y)^{-1}$ with $\alpha^2 - \lvert\beta\rvert^2 = 1$ (12.7,
  §69) is the Poisson kernel of the hyperbolic ball $H^4$ that the leaf bounds. Each point inside the
  ball is one measure on the leaf.
- $u$ is the equality case of Beckner's sharp Sobolev inequality, $P_1u = u^2$, and $\omega = \ln u$
  solves the leaf's critical Liouville equation, $P_3\omega + 2 = 2e^{3\omega}$, the equality case of
  Beckner–Onofri.
- Its Fisher metric is the pullback of $P_1$: $g_F = \tfrac92\int u_aP_1u_b\,d\mu = \tfrac94g_H$. So
  §71's 9/4 is one number: the precision operator of the native measure,
  $\sqrt{D_0}$, read on the leaf's conformal family; with the step, $g_F = \sigma G^2g_H$ over the
  whole family. (`test_314` P2)
- $\sigma\ell_p^4 \ge 9/4$ over walls, equality only for the step (§71).

### §78.3 The advance, quantized [E4 → OS]
- [E4] On a fixed common band $3 \le n \le N$, with $q = a\xi$ and $u = \ln(a/a_0)$, Route 2's
  covariance $e^{-n\lvert u - v\rvert}/2\sigma n$ makes each coefficient an Ornstein–Uhlenbeck process
  with rate $n$ (row 22.7, Nelson).
- [OS] The ground-state transform gives
  $H = \sum_i\big[-\tfrac1{2\sigma}\partial_i^2 + \tfrac{\sigma n_i^2}2q_i^2 - \tfrac{n_i}2\big] = d\Gamma(\sqrt{D_0})$:
  one oscillator per harmonic, at frequency $n$, with Mehler's kernel as the transfer and the native
  Gaussian as the vacuum, $\lvert\psi_0\rvert^2 = \mu$. This is the OS reconstruction carried out
  explicitly on the stack, and it is radial quantization (§77.4). The vacuum energy it subtracts is
  row 8.3's conformal zero-point sum, $\tfrac12\sum n^3$. (`test_314` P4)
- [E4] The information two leaves share is half the log Bose partition function of these
  oscillators: $I_N(u) = -\tfrac12\sum n^2\ln(1 - e^{-2nu}) = \tfrac12\ln Z_N(2u)$, with
  $-I_N' = \langle H\rangle_{2u}$. Without the wall it tends to $\pi^4/720u^3$ at small separation,
  Stefan–Boltzmann's $\zeta(4)$ (row 8.6); with the wall it grows as $\tfrac{d_N}2\ln(1/2u)$, one
  logarithm per shape mode, with row 24.8's $d_N$.
- [E4] Relative entropy falls along the advance at the relative Fisher rate,
  $\frac{d}{du}D = -\frac1{2\sigma}\int f\lvert\nabla\ln f\rvert^2d\mu$, and below $e^{-6u}$ on the shape
  band (log-Sobolev, $n_{\min} = 3$).
- [E4] The advance's angular transfer of a normalised density is $e^{-u(\sqrt{D_0} - 1)}$, the
  four-ball's Poisson kernel at $r = e^{-u}$ (`test_314` P12). Shannon entropy rises along it exactly,
  $dH/du = \int\ln p\,(\sqrt{D_0} - 1)p\,d\mu \ge 0$, and Bochner's subordination writes it as an
  average of heat flows (row 2.7). Whether it carries material density is ledger row 64.

### §78.4 The seven rows
The rows are added to the matrix (§61) below row 30. *(thin)* marks a cell that is true but says
little; it is kept so that the cell is not blank.
- **31, the realizability operator.** Canon restated in the matrix's columns: the adjugate, Codazzi,
  chiral flatness, the round kernel. It ties rows 10, 12 and 14 together.
- **32, the exact radial graph.** The exact metric, volume and Laplacian, and Bohm's $Q$ with its
  Fisher identity on them. The volume to second order carries the slope stiffness
  $\tfrac12\lvert\nabla f\rvert^2$ of row 15, which makes 32.6 a real cell; 32.3 is thin.
- **33, support coordinates.** The strongest row. The dent operator $-\Delta - 3$ is at once the
  area Jacobian's linearisation, the sphere's Jacobi operator and the mean-curvature-flow rate, so
  $\delta\ln\det(\nabla^2h + h\gamma) = -4\pi Ga^2\,\delta\rho$: area density and matter density move
  together (`test_314` P5). The determinant $0.7686\ldots$ is Theorem 42.2's (P6). The nine-mode Fisher
  information $6$ is row 4.7's $\tfrac23n^2$ at $n = 3$.
- **34, the shells.** Each shell solves the two-dimensional Liouville equation, and the leaf's
  conformal family solves the three-dimensional one: the same equation one dimension up. The shell's
  Fisher metric is $\tfrac43$ times the hyperbolic metric on $(P, Q, S)$, the $d = 2$ rung of
  $d^2/(d+1)$ beside the leaf's $\tfrac94$ and the instanton's $\tfrac{16}5$. With §77.6(a), on the same
  point of $H^3$: shells first touch where the chart's Fisher speed reaches
  $\tfrac2{\sqrt3}\,\Phi'/\Phi$ (`test_314` P3).
- **35, placement.** Invisible to one leaf (§25), visible to two (P8). Concentric placement is where
  three things happen at once: least slip (Remark 25.8), a geodesic of the space of leaves with
  $\lvert\dot V\rvert < \dot a$ as its timelike condition (§77.6(b)), and the least information shared
  between leaves (the placement Fisher metric is positive). One principle lies behind the three, the measure's
  conformal invariance (§80).
- **36, absolute curvature.** $J_{\rm abs} - 2\pi^2 = 2\int N_-\,d\Omega$ counts the folds exactly, so
  canon's certificate (row 21, §27a) and its measured $15.29\times2\pi^2$ at
  $\min\kappa_{\rm mer} = -23$ (§35.4) read as an average of $15.3$ preimages per normal direction, $7.1$ of them folded. The
  branch entropy per normal is at most $\ln N(\nu)$, and the fold pair's $\ln 2$ is row 14.7's bit.
- **37, restricted parallel spinors.** The boundary action and the entropy rung as spinor bilinears
  (rows 29, 9.7); the collar's two zero modes are the restricted spinors' lowest level (19.8). 37.7 is
  a real cell: the entropy rung is $(W_0/4G)$ times the first variation of a uniform density's entropy.
  37.4 is thin.

### §78.5 Row 18.7 [OS]
Route 2's covariance between leaves decays at rate $n$: the native measure is the four-dimensional Green function, and
$1/\lvert x - y\rvert^2 = (r_<r_>)^{-1}\sum_\ell e^{-(\ell+1)\lvert\ln r_> - \ln r_<\rvert}U_\ell$ (`test_314` P11). So the
corrugations are the conformal scalar along the advance, with frequencies $n/a$, evenly spaced like the photon's $m/a$.
$\sqrt{n^2 - 1}/a$ is their wavenumber on the leaf, which is where the wall sits. Against the leaf's own wavenumber
$k$, the photon has $\omega = k$ and the corrugation $\omega^2 = k^2 + 1/a^2$, the curvature term.

### §78.6 Cross-links in rows 1–30
Each sits in the cell named:
- **1.1** crossing leaves continue to nested ones by $\theta = i\,\Delta\sigma$ (§77.6(b)).
- **2.7** the advance's own transfer is Poisson's, with entropy rising exactly (§78.3).
- **4.7** the joint shape information across levels, $I_N = \tfrac23\sum n^2 + \tfrac43\sum(n+1)^2$ (P7).
- **6.2** $\lvert\dot V\rvert < \dot a$ is the timelike condition in the space of leaves; concentric
  placement shares the least information (row 35).
- **7.1** the leaf Paneitz covariance is $(A_P/4)P_3^{-1}$; **7.5** $P_3$'s critical Liouville equation.
- **8.3** the zero-point sum is the advance's oscillator vacuum; **8.6** the interleaf information and
  Stefan–Boltzmann.
- **9.1** the ladder in support form; **9.7** the entropy rung as a variation of entropy (37.7).
- **12.5** the chart point is a point of $H^3$ (row 34); **12.7** Poincaré's ball and the
  $P_1$ pullback (§78.2); **12.8** the shared kernel $n = 2$ (§78.1).
- **14.7** the branch bound $\ln N(\nu)$ (row 36).
- **15.7** the 9/4 is $\sqrt{D_0}$ pulled back (§78.2).
- **16.4** the identity on the exact graph metric (32.4).
- **19.7** the $d^2/(d+1)$ ladder: $\tfrac43$, $\tfrac94$, $\tfrac{16}5$; **19.8** the collar's zero modes as
  restricted spinors (37.3).
- **20.6** the band between leaves as a gas of oscillators (§78.3).
- **21.1** and **21.7** $J_{\rm abs} - 2\pi^2$ counts the folds; the branch term is at most
  $\ln N(\nu)$ (row 36).
- **22.7** the OU rates are the levels, Mehler's kernel, the relative-entropy decay (§78.3).
- **24.8** at small separation two leaves share $\tfrac{d_N}2\ln(1/2u)$ (§78.3).
- **26.1** every operator of rows 4, 7, 12, 22, 28 and 33 is a function of $\sqrt{D_0}$; **26.6** the
  heat trace's generator is $D_0$, the Bose trace's is $d\Gamma(\sqrt{D_0})$.
- **28.1** the same operator as the area Jacobian (row 33); **28.8** the determinant $0.7686\ldots$.
- **29.1** the boundary action as a spinor bilinear (row 37).

### §78.7 Register rows

| object | the jobs it does |
|---|---|
| **the stage operator $\sqrt{D_0}$** | the native one-leaf precision (§66); Branson's $P_1$, and $P_3 = \sqrt{D_0}(D_0 - 1)$ for the leaf Paneitz covariance; the dent operator $D_0 - 4$; the advance's oscillators $d\Gamma(\sqrt{D_0})$ and their Bose partition function as the interleaf information; the angular transfer $\sqrt{D_0} - 1$, the four-ball's Poisson kernel; the sharp-Sobolev equation $\sqrt{D_0}\,u = u^2$ of the conformal family, whose Fisher metric is its pullback, the 9/4 (§78.1–§78.3) |
| **$\ell = 1$**, added | the shared kernel of the dent, sharp-Sobolev and critical-Liouville second variations (§78.1) |
| **heat flow**, added | the advance's angular transfer is a subordinated heat flow, Poisson's, with entropy rising exactly (§78.3) |
| **Liouville's equation**, new | each shell's chart in two dimensions; the leaf's conformal family in three, $P_3\omega + 2 = 2e^{3\omega}$ (34.5, §78.2) |
| **the hyperbolic space of a sphere's round metrics** | Szekeres's chart point $(P, Q, S)$ in $H^3$, with Fisher metric $\tfrac43g_H$ (34.7) and shell crossing as its light cone (§77.6(a)); the leaf's conformal family in $H^4$, the Poisson kernel of Poincaré's ball, with Fisher metric $\tfrac94g_H$ (§78.2); the instanton's $\tfrac{16}5g_H$ (19.7) |

### §78.8 The blanks and the ledger rows
- **Blanks.** Of the eighteen blanks of rows 31–37, fourteen are filled (§79, §81, §86, §87). 31.6, 31.7, 36.3 and
  36.5 have no reading, for the reasons in §87.6.
- **Ledger rows:** the full shape derivative of a moving, non-round wall (ledger row 62); a wall-adapted displaced stack,
  where 35.7 uses fixed observations of the free kernel (ledger row 63); whether the advance's angular transfer
  carries material density (ledger row 64); whole-leaf branch weights for row 36 (ledger row 65); the quantum
  Liouville comparison (ledger row 52).

**References:** Beckner, Ann. Math. 138, 213 (1993); Branson (spherical intertwiners); Chang and
González, arXiv 1003.0398; Itoh and Shishido, Diff. Geom. Appl. 26, 347 (2008); Hall, PRA 62, 012107
(2000), quant-ph/9912055; Hall and Reginatto, quant-ph/0102069; Blau, Narain and Thompson,
hep-th/0108122; Kato and McCullagh, arXiv 1510.07679; Bär, Gauduchon and Moroianu, math/0303095;
Schröfl and Floerchinger, arXiv 2307.15548; Mehler's formula (Ledoux's notes); Nelson (1973).

---

## §79. Five cells of rows 31–37: the TT sector speaks $P_3$, the count of ten, placement in the field and in holography, each shell a frame — Holds (`test_315`)
*`test_315`, 13 checks, all pass.*

### §79.1 The TT sector speaks $P_3$: cells 31.8 and 36.8 [M]
- **The obstruction.** On TT tensors at level $n$ the rough Laplacian has $\mu = n^2 - 3$, and the
  commutator on the unit leaf gives $\nabla^i\nabla_jh_{ik} = 3h_{jk}$ for divergence-free traceless
  $h$, so $\mathrm{Cod}^*\mathrm{Cod} = 2(\mu + 3) = 2n^2$. With $DF = \mathrm{Cod}\circ\tfrac12(-\Delta + 2)$
  (§13, MA Theorem E),
  $$DF^*DF\big\vert_{TT} = \Big(\frac{\mu + 2}2\Big)^2\,2(\mu + 3) = \frac{n^2(n^2 - 1)^2}2 = \frac{P_3^2}2 .$$
  The realizability obstruction's singular values on TT are Branson's $P_3/\sqrt2$, the operator
  whose inverse is the leaf Paneitz covariance (row 7). The match is an identity of operators: at $\gamma$,
  $DF_\gamma = DC_\gamma = \mathrm{Cod}_\gamma(\dot{\mathrm{Ric}} - \tfrac14\dot R\gamma - 2H)$ pointwise on every symmetric $H$, where $C$
  is the Cotton tensor, so $DF_\gamma$ is the linearised Cotton operator, conformally covariant at the conformally
  flat $\gamma$ (MA Remark 6.1; `test_625`). Dualised, ${\star} DF_\gamma = DY_\gamma$, the linearised Cotton–York operator, maps
  all of $\mathrm{Sym}^2$ into TT. On TT it is $\tfrac12\mathrm{curl}\circ(-\Delta + 2)$, the curl has eigenvalues $\pm n$ on the two
  chiral summands (each of dimension $n^2 - 4$) with $\mathrm{curl}^2 = \nabla^*\nabla + 3$, so $2{\star} DF_\gamma$ has eigenvalues
  $\pm n(n^2 - 1)$: Branson's third-order intertwiner, $DY_\gamma(\Omega^{-2}\Phi^*H) = \Omega\,\Phi^*DY_\gamma(H)$ for every Möbius $\Phi$,
  closing $0 \to \mathfrak{so}(4,1) \to \mathfrak X \xrightarrow{\mathcal K} \mathrm{Sym}^2_0 \xrightarrow{2{\star} DF_\gamma} TT \to 0$ (`test_629`). (`test_315` P1–P2: a level-3 TT tensor
  checked pointwise, $\lvert\nabla h\rvert^2 = 6\lvert h\rvert^2$ and $\lvert\mathrm{Cod}\,h\rvert^2 = 18\lvert h\rvert^2$.)
- **The certificate.** Maths paper 2's TT Hessian of $J$, $-(\mu + 2)(\mu + 3)/16$, is
  $-n^2(n^2 - 1)/16 = -P_1P_3/16$: the native precision operator times the obstruction's. (P3) All four rungs' TT
  Hessians, and the Alexandrov–Fenchel deficits' $\tfrac34(n^2 - 1)^2$, are in §104.
- **The count of ten.** Continued in Hurwitz zetas, the regularized number of TT modes is
  $\zeta(0) = 10$, for either operator. Ten is $\dim SO(4,1)$: the leaf's conformal Killing fields,
  de Sitter's isometries after OS (Proposition 4a.2c). It is a theorem (MA Remark 6.1; `test_627`):
  - On a closed odd-dimensional leaf the heat expansion of a Laplace-type operator has no $t^0$ term
    (Gilkey 1995), so the regularised count of all its modes is zero, whatever constant shift.
  - The trace-free tensors split as $\mathrm{TT} \oplus \mathrm{im}\,\mathcal K$, with $\mathcal K$ the conformal Killing operator.
  - On the Einstein leaf the Lichnerowicz Laplacian intertwines the Lie derivative, so
    $(-\Delta + 2)\mathcal K = \mathcal K(\Delta_H - 4)$. The split is preserved, and on $\mathrm{im}\,\mathcal K$ the operator is
    $\Delta_H - 4$ on 1-forms less the ten conformal Killing fields.
  - So the trace-free tensors count 0, $\mathrm{im}\,\mathcal K$ counts $-10$, and TT counts $+10$. Sector by sector the
    exact part of $\mathrm{im}\,\mathcal K$ (levels $n \geq 3$, eigenvalue $n^2 - 5$) counts $-5$ and the coexact part (levels
    $m \geq 3$, eigenvalue $m^2 - 4$) counts $-5$.
  - The scalar shape sector counts $-5$ by the same theorem for Obata's operator, the trace-free Hessian, whose
    kernel is row 24's five first-leaf modes (the dilation and the four translations). The full stage operator
    counts $\zeta(-2) = 0$. Both sectors are fixed by the Möbius content. (P4)
  - Two identities follow. $\zeta_{TT}(0) + 2\zeta_{\rm scal}(0) = 10 - 10 = 0$. And the $\zeta$-trace of $J$'s TT Hessian
    (eigenvalue $-n^2(n^2 - 1)/16$, multiplicity $2(n^2 - 4)$) vanishes: $-\tfrac18[\zeta(-6) - 5\zeta(-4) + 4\zeta(-2)] = 0$,
    since the polynomial vanishes at $n = 1, 2$ and $\zeta(-2k) = 0$ (`test_631` P4). Reading the first as two physical
    scalar towers balancing the TT tower is a lead (ledger row 40).
  - Level by level the same Hessian has a scalar operator's trace,
    $\mathrm{Tr}_{TT,n}(\delta^2J) = -\tfrac18\mathrm{Tr}_{{\rm scal},n}\big((B^2 - 1)(B^2 - 4)\big)$ for every $n$: the TT
    multiplicity's $n^2 - 4$ becomes $B^2 - 4$, and the eigenvalue's $n^2$ becomes the scalar multiplicity
    (`test_3017` P4, $n = 1$ to $24$). The identification of the towers themselves stays row 40's lead.
- **The complementary split.** [M] Of the six components of a metric perturbation, York's decomposition puts two in
  TT, three in the Lie directions and one in the conformal factor. At the round leaf, GR's linearised constraint
  $\delta R$ vanishes on TT and on the Lie directions and is $-4(\Delta + 3)u$ on $2u\gamma$ (MA Proposition 6.2), so it fixes
  the conformal factor and leaves the two TT modes free. Realizability does the opposite: $DF_\gamma$ vanishes on
  conformal plus Lie and is injective on TT (MA Theorem E), so it kills the two TT modes and leaves the conformal
  factor, the radial lift, free. The two constraints act on complementary sectors.
- **Determinants.** $\ln\det_\zeta P_3\vert_{TT} = -14.0371968\ldots$ and
  $\ln\det_\zeta(P_1P_3/16)\vert_{TT} = -49.0536954\ldots$; the dent's $0.7686154466\ldots$ is
  reproduced by the same method. (P4)

### §79.2 Placement in the field and in holography: cells 35.3 and 35.5
- **35.3 [E4 → OS].** The native measure correlates leaves. One mode's correlation between leaves $a$
  and $a'$ is $(a_</a_>)^n$, $\tfrac18$ at $n = 3$ and $a' = 2a$ (`test_315` P5): the propagator
  $e^{-n\lvert\Delta u\rvert}/2\sigma n$ of the advance's oscillators (§78.3). A displaced centre enters
  only by translating it, coupling level $n$ on the inner leaf to $n + 1$ on the outer at first order
  (35.7).
- **35.5 [M].** The space of round leaves is de Sitter, $dS_5 \subset \mathbb R^{5,1}$. Nesting is
  timelike separation, the advance is proper time, and the concentric stack is a geodesic: between
  two concentric leaves it has the most advance, and a displaced stack has less (P6). Holography's
  kinematic space is the same construction (de Boer, Haehl, Heller and Myers 2016), where nested
  regions are timelike separated. This de Sitter is the space of leaves, not spacetime.

### §79.3 Each shell is a frame: cell 34.3
[M] Each quasi-spherical shell is a unit vector $V$ of $\mathbb R^{1,3}$, Szekeres's normalisation
being its norm, and $E = \tfrac12\mathcal B(V, N)$ pairs it with the null direction $N$ of the point
$(p, q)$ (§77.6(a); `test_315` P7). [OS] This is Penrose's celestial sphere: the shell's Möbius group
is the Lorentz group of the sky, $E$ is the Doppler factor seen by $V$, and $E'/E = -\vec W\cdot\hat n$
is the Doppler dipole of the change of frame from one shell to the next.

### §79.4 Cross-links and register
- **7.1** $P_3/\sqrt2$ is the obstruction's singular value on TT, and $-P_1P_3/16$ is $J$'s Hessian.
- **12.5** the Möbius chart group is the Lorentz group of each shell's sky (34.3); **12.8** its
  dimension, ten, is the TT sector's regularized count (31.8).
- **20.3** one mode's correlation between leaves is $(a_</a_>)^n$ (35.3).
- **24.8** regularized, the shape sector counts $-5$ and the TT sector $+10$ (31.8).
- **33.8** the dent on $n \ge 3$ counts $\zeta(0) = -5$ (31.8).

| object | the jobs it does |
|---|---|
| **ten** | $\dim SO(4,1)$: the leaf's conformal Killing fields and Möbius maps (§77.5), de Sitter's isometries after OS (Proposition 4a.2c), the TT sector's regularized mode count (§79.1) |
| **five** | row 24's first-leaf modes, the dilation and four translations; minus the scalar shape sector's regularized count (§79.1) |
| **$P_3 = \sqrt{D_0}(D_0 - 1)$** | the inverse of the leaf Paneitz covariance (row 7); $\sqrt2$ times the realizability obstruction's singular value on TT; $-16/P_1$ times $J$'s TT Hessian; the operator of the leaf's critical Liouville equation (§78.2) |

**References:** maths papers 1 and 2; de Boer, Haehl, Heller and Myers, JHEP 08 (2016) 162, arXiv
1606.03307; Penrose and Rindler, *Spinors and Space-Time* I (the celestial sphere).

---

## §80. What two leaves share depends only on their distance in the space of leaves: most advance, least shared information and least slip are one placement; the stack is Markov along the advance — Holds (`test_316` P1–P4, `test_660` P5–P7)
*The question: is the advance maximised or minimised by information or entropy? `test_316` P1–P4.*

### §80.1 What two leaves share depends only on their distance in the space of leaves [M]
- The native measure is the free massless field on $E^4$, with covariance $1/4\pi^2\sigma\lvert x - y\rvert^2$,
  conformally invariant with weight one (`test_312`). A Möbius map $\varphi$ with
  $\lvert\varphi(x) - \varphi(y)\rvert^2 = \Omega(x)\Omega(y)\lvert x - y\rvert^2$ carries the field $\xi$ to
  $\Omega\,\xi\circ\varphi$ with the same law.
- Two nested round leaves are sent by a Möbius map (inversion about a limit point of their pencil)
  to a concentric pair with radius ratio $e^{\Delta\tau}$, where
  $\cosh\Delta\tau = (a^2 + b^2 - d^2)/2ab$ is their inversive distance and $\Delta\tau$ their
  separation in the space of leaves (§77.6(b)). (P1)
- Mutual information is unchanged by invertible maps applied to each side. So the information the
  full field shares between two leaves depends on $\Delta\tau$ alone:
  $$I = -\tfrac12\sum_{n\ge1}n^2\ln\big(1 - e^{-2n\Delta\tau}\big),$$
  §78.3's formula with every level. Checked directly at finite displacement, in every $SO(3)$ sector,
  by translating solid harmonics exactly: agreement to $10^{-12}$ up to $d = 1.2$ (P2). Its quadratic
  coefficient is row 35's placement sum carried to every level (P3).

### §80.2 One placement, three readings [M]
- At fixed radii $a < b$, moving the centre off lowers $\Delta\tau$ below $\ln(b/a)$, so the two leaves
  share more. Concentric placement is therefore at once the most advance between the two leaves
  (the leaf-space proper time), the least information shared between them, and, since each leaf's
  own marginal is blind to placement, the largest joint entropy. (P4)
- Along a stack, the leaf-space proper time $\int\sqrt{\dot a^2 - \dot V^2}\,d\tau/a$ is largest at
  $\dot V = 0$ at every leaf (P4). That is the stack least slip picks (Theorem 25.4, Remark 25.8).
- So least slip, the most advance and the least shared information are one principle, and the
  reason is the measure's conformal invariance. The advance between two leaves is largest exactly
  where what they share is least and their joint entropy greatest.

### §80.3 Scope
- Exact for the full field, every level $n \ge 1$. On the physical shape band ($n \ge 3$) concentric placement is
  still the minimum (P3); there the Möbius maps mix in the restacking and background modes the band leaves out, so
  the quadratic coefficient differs by 7–22% for $b/a$ from 1.5 to 2.5.
- [M] The space of leaves is not spacetime. [OS] Concentric placement is the homogeneous stack, the
  closed FRW of the reconstruction; this selects the symmetry, and the rate equation still comes
  from the induced Einstein–Hilbert action (§25a).

### §80.4 The stack is Markov along the advance [M] (`test_660` P5–P7)
- Per mode the correlation between two leaves is $e^{-n\lvert\Delta u\rvert}$ (cell 35.3, §79). It multiplies along
  the advance, $r_{13} = r_{12}r_{23}$, so for any three leaves the outer two are independent given the middle one:
  $I(A; C\mid B) = 0$. What two leaves share passes through every leaf between them.
- The middle leaf given both outer ones is a forward factor times a backward factor, the advance's two directions
  meeting at that leaf, with variance $2\sinh(nd_1)\sinh(nd_2)/\sinh(n(d_1 + d_2))$ per mode: zero at either end,
  largest midway. That variance is exactly $2n$ times the Green function of $-d^2/du^2 + n^2$ with both ends held,
  $G_n = \sinh(nd_1)\sinh(nd_2)/\big(n\sinh(n(d_1 + d_2))\big)$: the two-leg resistance of Proposition 34f.8's star,
  $d_1d_2/(d_1 + d_2)$ for two arms in parallel, given a mass $n$, to which $G_n$ tends as $n \to 0$ (`test_684` P5).
- So the measure is a Markov chain along the advance, mode by mode, the Ornstein–Uhlenbeck reading of §78.3 made
  explicit: the present leaf screens the past from the future, which is the reconstruction's transfer operator
  $e^{-uH}$ (§4).

---

## §81. The ladder along the advance: the leaf cools as $1/a$ and gains entropy like a horizon, while a bath of evenly spaced modes cools by dilution in step — Holds (`test_316` P5–P7)
*The questions: is the cooling inside a Szekeres shell purely adiabatic, and what do the ladder's temperature and
entropy say along the advance? `test_316` P5–P7.*

### §81.1 The ladder along the advance [E4]
- §34f's quantities on the round leaf: $T = 3\int\sigma_3/(2\pi\int\sigma_2) = 1/2\pi a$,
  $S = \int\sigma_1/4G = 3\pi^2a^2/2G$, $E = \int\sigma_2/4\pi G = 3\pi a/2G$, $F = E - TS = E/2$, and
  $dE = T\,dS$. (P5)
- For any convex parallel family the Steiner chain gives the same first law, with
  $T = \frac1{2\pi}\,d\ln W_2/d\delta$: the temperature is the growth rate of the Einstein–Hilbert rung,
  over $2\pi$. (P5)
- In advance units $aT = 1/2\pi$, fixed. That is the de Sitter temperature of the unit-radius space of
  leaves, along which the stack is a geodesic with the advance as its proper time (§80.1), and
  the $2\pi$ is row 25.3's period of the turning in §46's plane.

### §81.2 Two coolings: the leaf's and the bath's [OS]
- The leaf's $T$ falls as $1/a$, but the leaf does not cool adiabatically. Its $S$ grows as $a^2$ and
  every increment of $E$ is heat, $dE = T\,dS$ with no work term: the ladder behaves like a horizon,
  gaining entropy as it grows (§34h's second law).
- A bath inside cools by pure dilution. Its modes are evenly spaced, the photon's $m/a$ and the
  corrugations' $n/a$ (§78.5), so when $a \to \lambda a$ every frequency scales by $1/\lambda$ together:
  a thermal spectrum stays exactly thermal, with $T \to T/\lambda$, and its entropy stays fixed. Nothing
  is shed outward; the temperature is diluted. (P6)
- The two fall together, so their ratio is a constant of the advance. For photons filling the leaf,
  $S_{\rm bath} = (\pi/45)(T_{\rm bath}/T_{\rm ladder})^3$: the bath's temperature in the leaf's units is
  the cube root of its entropy, set at the start and kept by the advance. A bath in equilibrium with
  the leaf would stay in equilibrium, and no heat crosses between them. (P6)
- *Illustration at the radius bound of Remark 5.6* ($a \approx 1.7\times10^{62}\ell_p$): $T_{\rm ladder}
  \approx 1.3\times10^{-31}$ K, the microwave background's 2.725 K is $2.1\times10^{31}$ times it, and
  $(\pi/45)(2.1\times10^{31})^3 \approx 6\times10^{92}$ is the background's entropy in the whole leaf at that
  radius, as the blackbody count gives.

### §81.3 The shells: cell 34.6 [E4]
- Under a normal displacement $\phi$ of a closed leaf, $\delta W_k = (k + 1)\int\sigma_{k+1}\phi\,dV$
  (Reilly). Szekeres's chart drift is $\ell = 1$ on every shell (Corollary 21.4). Wherever $\sigma_{k+1}$
  is constant on each shell, on the round leaf or any $SO(3)$-symmetric LTB leaf, the integral vanishes
  shell by shell.
- So to first order the dipole moves no energy, entropy or temperature: a Szekeres leaf's ladder is
  its LTB background's, and its shells cool with it. Checked on the round leaf and on a non-round
  $SO(3)$-symmetric one, with the dipole's axis turning from shell to shell; a shell monopole does move
  the rungs (P7). The shell antipodal map removes the dipole's odd orders at every amplitude.
- So inside a shell the bath cools by dilution alone. The leaf's own
  temperature falls in step, but it gains entropy like a horizon. The temperature of what a shell
  encloses is the bath's, a fixed multiple of the ladder's, the multiple set by the bath's entropy.

### §81.4 Register rows

| object | the jobs it does |
|---|---|
| **concentric placement** | least slip (Theorem 25.4); the most advance between leaves, a geodesic of the space of leaves (§77.6(b)); the least shared information and the largest joint entropy (§80); after OS, the homogeneous closed FRW |
| **$1/2\pi$** | the ladder temperature per unit advance (§81.1); the de Sitter temperature of the unit space of leaves; the period of the turning in §46's plane, $T = \kappa/2\pi$ (row 25.3) |

---

## §86. What two leaves share, exactly: three terms, three cells — Holds (`test_323`); cell 35.8
*The matrix read as a graph (`scripts/graph/`, published as the Octality Atlas) gives a route into cell 35.8,
placement read in number theory: the Mellin transform and the stage operator's zeta. `test_323` P1–P9, all pass.*

### §86.1 The result [M]
- Write $u = \Delta\tau$ for the separation of two leaves in the space of leaves. The full field's
  shared information (§80) is a Lambert series,
  $$I(u) = -\tfrac12\sum_{n\ge1}n^2\ln\big(1 - e^{-2nu}\big) = \tfrac12\sum_{m\ge1}\frac{\sigma_3(m)}{m}\,e^{-2mu},$$
  and its Mellin transform is $\tfrac12\Gamma(s)\,2^{-s}\zeta(s+1)\zeta(s-2)$ (P1).
- The poles give the whole small-separation expansion, and it stops after three terms:
  $$I(u) = \frac{\pi^4}{720\,u^3} - \frac{\zeta(3)}{8\pi^2} + \frac{u}{240} + R(u),$$
  $$R(u) = -\Big(\frac{\pi^2}{2u^2} + \frac{1}{2u} + \frac{1}{4\pi^2}\Big)e^{-2\pi^2/u}\big(1 + O(e^{-2\pi^2/u})\big).$$
  Every further pole has zero residue: at $s = -2, -3, \ldots$ one of $\zeta(s-2)$, $\zeta(s+1)$ sits on a
  trivial zero (P2). At $u = 0.1$ the three terms match $I$ to beyond 35 digits. The remainder carries a polynomial
  prefactor, so its strict bound is $O(u^{-2}e^{-2\pi^2/u})$: $R\,e^{2\pi^2/u}u^2 = 5.19, 5.46, 5.74$ at $u = 0.5, 1, 1.5$,
  which is $\pi^2/2 + u/2 + u^2/4\pi^2$ (P6; every order in §86.4).

### §86.2 Three terms, three cells [M]
- $\pi^4/720 = \tfrac12\Gamma(3)2^{-3}\zeta(4)$ is Stefan–Boltzmann's coefficient, cell 8.6's
  $\pi^4/720u^3$.
- $-\zeta(3)/8\pi^2 = \tfrac12\zeta'(-2)$ is the native measure's one-leaf entropy finite part, cell 26.7.
  The constant in the information two leaves share is the constant in one leaf's entropy.
- $1/240 = \tfrac12\zeta(-3)$ is the conformal zero-point energy of the advance's oscillators, cells 8.3
  and 27.3. Including that Casimir term, $\tfrac12\ln Z(2u) = I(u) - u/240$ has no linear term at all: the
  zero-point energy is exactly what completes it, as $q^{1/24}$ completes Dedekind's $\eta$ (P3).
- So the information two leaves share carries thermodynamics, one-leaf entropy and vacuum energy as its
  three terms, joined through number theory. The matrix had all three cells; the graph gives the map between them.

### §86.3 Scope [M]
- The three-term form is exact for the full, Möbius-invariant field. On the shape band ($n \ge 3$) the
  missing $n = 1, 2$ modes add $\tfrac12\ln(1 - e^{-2u}) + 2\ln(1 - e^{-4u})$, one logarithm per mode at small
  $u$ (cell 24.8), and the expansion does not stop (P4).
- The stopping is modular, as the heat trace's is (26.6): $\sum_m\sigma_3(m)m^{-1}q^m$ is an integral of the
  Eisenstein series $E_4$, so near and far leaves are related exactly by $u \leftrightarrow \pi^2/u$ (§86.4).

### §86.4 Near and far leaves: the duality [M]
*`test_323` P5–P9.*

- The slope of the shared information is an Eisenstein series,
  $I'(u) = -\sum_n n^3/(e^{2nu} - 1) = \big(1 - E_4(iu/\pi)\big)/240$, and $E_4$'s weight-four
  transformation gives, exactly,
  $$I'(u) - \frac1{240} = \Big(\frac{\pi}{u}\Big)^4\Big[I'\Big(\frac{\pi^2}{u}\Big) - \frac1{240}\Big]$$
  (P5, to 40 digits). Separations $u$ and $\pi^2/u$ are paired, and $u = \pi$ is paired with itself.
- Integrated from $u = 0$, it gives the remainder as the far side's slope carried back,
  $R(u) = \int_0^u (\pi/t)^4\,I'(\pi^2/t)\,dt$ (P5), and term by term in closed form, to every order:
  $$R(u) = -\sum_{m\ge1}\sigma_3(m)\Big(\frac{\pi^2}{2m\,u^2} + \frac{1}{2m^2u} + \frac{1}{4m^3\pi^2}\Big)e^{-2m\pi^2/u}$$
  (P7). Its $m = 1$ term is §86.1's prefactor (P6). Its first part is $-(\pi^2/u^2)\,I(\pi^2/u)$, and the
  other two are smaller by $u/\pi^2$ and $u^2/2\pi^4$: near leaves share Stefan–Boltzmann, the one-leaf
  constant and the Casimir term, and beyond those, to leading order, minus what leaves at the paired
  separation $\pi^2/u$ share, scaled by $\pi^2/u^2$.
- Integrated twice more, the same transformation is Ramanujan's formula for $\zeta(3)$ (Notebooks,
  Part II, Entry 21(i), $n = 1$). With $S(a) = \sum_k k^{-3}/(e^{2ak} - 1)$ and $ab = \pi^2$,
  $$\frac{\tfrac12\zeta(3) + S(a)}{a} + \frac{\tfrac12\zeta(3) + S(b)}{b} = \frac{a^2}{180} + \frac{\pi^2}{36} + \frac{b^2}{180},$$
  and $I = S''/8$, so differentiating it twice in $a$ returns §86.1's three terms exactly, with
  $R(u) = -\tfrac18\,\tfrac{d^2}{du^2}\big[(u^2/\pi^2)\,S(\pi^2/u)\big]$ (P8). The $\zeta(3)$ in 26.7's
  constant is Ramanujan's. At the self-paired separation $u = \pi$ the formula is the classical
  $\zeta(3) = 7\pi^3/180 - 2\sum_k k^{-3}/(e^{2\pi k} - 1)$.
- The heat trace (26.6) stops by Jacobi's theta inversion, $t \leftrightarrow \pi^2/t$; the shared
  information stops by $E_4$'s, $u \leftrightarrow \pi^2/u$. The two cells stop for one reason, a modular
  transformation, at different weights. 26.6's remainder carries a prefactor too: $\sum_{n\ge1}n^2e^{-n^2t} = (\sqrt\pi/4)\,t^{-3/2}\big[1 + 2\sum_{k\ge1}(1 - 2\pi^2k^2/t)\,e^{-\pi^2k^2/t}\big]$
  exactly, so the remainder after the Weyl term is $-\pi^{5/2}t^{-5/2}(1 - t/2\pi^2)\,e^{-\pi^2/t}$ to
  leading order, strictly $O(t^{-5/2}e^{-\pi^2/t})$ (P9). `test_307` P4's check of the ratio at $t \le 0.3$ to
  $10^{-12}$ agrees: with its prefactor the remainder there is $6.7\times10^{-13}$.
- The transformations are standard (the weight-four Eisenstein series; Ramanujan's formula). What is new is where
  they land: P7 and P8 follow from P5 by integration, and they place 26.7's constant and 26.6's stopping on the same
  map as 35.8.

### §86.5 The self-dual point and the completed zeta [M]
*Checked at three values of $s$ to 30 digits.*

- $\mathcal E(u) := u^2\big(\tfrac1{240} - I'(u)\big) = \tfrac{u^2}{240}E_4(iu/\pi)$ is invariant under $u \to \pi^2/u$ and
  stationary at the self-dual separation $u = \pi$.
- There $\tau = i$ and $E_4(i) = 3\Gamma(\tfrac14)^8/64\pi^6$, so
  $I'(\pi) = \tfrac1{240} - \Gamma(\tfrac14)^8/5120\pi^6$ and $I''(\pi) = \Gamma(\tfrac14)^8/2560\pi^7$.
- Ramanujan's self-dual identity $\sum_m\sigma_3(m)m^{-3}e^{-2\pi m} = 7\pi^3/360 - \tfrac12\zeta(3)$ cancels the one-leaf
  constant $-\zeta(3)/8\pi^2$:
  $$\sum_{m\ge1}\sigma_3(m)\Big(\frac1m + \frac1{2\pi m^2}\Big)e^{-2\pi m} = \frac{\pi}{1440}.$$
- With $\sum_m\sigma_3(m)m^{-w} = \zeta(w)\zeta(w - 3)$, the Mellin transform of $\mathcal E - u^2/240$ is
  $2^{-(s+2)}\Gamma(s+2)\zeta(s+2)\zeta(s-1)$, and with the completed zeta $\Lambda(w) = \pi^{-w/2}\Gamma(w/2)\zeta(w)$ the
  duplication formula and $\Lambda(w) = \Lambda(1 - w)$ give
  $$\pi^{-s}\,\mathcal M[\mathcal E](s) = \tfrac18\,(s^2 - 1)\,\Lambda(2 + s)\,\Lambda(2 - s),$$
  even in $s$, the Mellin image of the duality; $s^2 - 1$ removes the poles at $s = \pm1$. (`test_3019`; `test_3017` P6
  checks the inversion, the stationary point, $I'(\pi)$, $I''(\pi)$ and the $\pi/1440$ rule independently)

---

## §87. Seven cells of rows 31–37: the temperature as a spectral residue, the shells, a folded family, the critical spinor — Holds (`test_324`); four cells without a reading
*Every computation in `test_324` is independent: the folded family is integrated over the leaf, and 32.8 is checked
on a computed non-round spectrum. 8 checks, all pass.*

### §87.1 Cell 32.8: the temperature is a spectral residue [M]
- On a smooth closed leaf, the primed zeta function of the bare Laplacian, $Z_g(s) = \mathrm{Tr}'(-\Delta_g)^{-s}$,
  has its first two poles at $s = \tfrac32$ and $s = \tfrac12$, with residues read off the heat expansion
  $(4\pi t)^{-3/2}[V + \tfrac t6\int R\,dV + \cdots]$:
  $$\mathrm{Res}_{3/2}Z_g = \frac{V}{4\pi^2}, \qquad \mathrm{Res}_{1/2}Z_g = \frac{\int R\,dV}{48\pi^2} = \frac{\int\sigma_2\,dV}{24\pi^2},$$
  the second by Gauss, $R = 2\sigma_2$ (29.8). With §34g's definitions off the round leaf,
  $E = \int\sigma_2/4\pi G$ and $T = 3\int\sigma_3/(2\pi\int\sigma_2)$ with $\int\sigma_3 = 2\pi^2$ at degree one,
  $$E = \frac{6\pi}{G}\,\mathrm{Res}_{1/2}Z_g, \qquad T = \frac{1}{8\pi\,\mathrm{Res}_{1/2}Z_g}.$$
  So the ladder's temperature and energy are spectral invariants: two leaves with the same Laplacian
  spectrum have the same $T$ and $E$. The round unit leaf has residues $\tfrac12$ and $\tfrac14$, and
  $T = 1/2\pi$.
- *Checked on a computed spectrum.* For the non-round graph $r = 1 + 0.1\cos2\chi$ the spectrum was
  computed sector by sector and the heat trace fitted at small $t$: the leading coefficient is the volume
  to $4\times10^{-13}$, the next is $\int R/6$ to $2\times10^{-10}$, and $1/(8\pi\,\mathrm{Res}_{1/2}) = 0.1655839$ is
  the ladder's $T$ (P1).
- *Where it holds.* The operator is the bare $-\Delta_g$, not the stage operator. On the round leaf the
  stage operator's $+1$ is $R/6$ and cancels exactly this residue, which is why 26.6's trace stops at the
  Weyl term (`test_307` P4): the coefficient whose absence makes the stage trace stop is, for the bare
  Laplacian, the temperature's denominator. The first residue carries the whole nonlinear volume, whose
  expansion on the graph is 32.6's volume rung.

### §87.2 Cells 34.4 and 34.8: one shell is round, the shells together are not [M]
- *34.4.* On the shell metric (Definition 21.1), an amplitude constant on each shell has
  $$\Delta_gA = \frac{\sqrt{1-k}\,E^2}{H\Phi^2}\,\partial_r\Big(\frac{\Phi^2\sqrt{1-k}}{HE^2}A'\Big)$$
  at fixed chart labels, and $H$ and $E$ depend on the angle wherever the chart drifts (34.1). So a
  density uniform on every shell still has an angular quantum potential. With $\Phi = r$, $k = 0$,
  $S = e^{wr}$ and $A = r$, $E'/E = -wz$ and $Q = -\hbar^2/mr^2 + 3\hbar^2wz/2mr + O(w^2)$ (P2).
- *34.8.* Each shell is intrinsically a round sphere of radius $\Phi$, whatever $P$, $Q$, $S$ (P3). Its
  spectrum is $l(l+1)/\Phi^2$, so $Z_{\rm shell}(s) = \Phi^{2s}\sum_{l\ge1}(2l+1)[l(l+1)]^{-s}$, with residue $\Phi^2$
  at $s = 1$ and $Z_{\rm shell}(0) = \tfrac13 - 1 = -\tfrac23$, and $\ln\det'$ shifts by $\tfrac43\ln\Phi$.
- So one shell's spectrum cannot see the drift that the leaf's $Q$ sees through the radial derivatives.
  Row 35 has the same split: one leaf's functionals cannot select placement, and two leaves' shared
  information can (§80).

### §87.3 Cell 36.6: a folded family, temperature and entropy together [M]
- The family is the fixed-volume radial graphs $r = c_\varepsilon(1 + \varepsilon\cos2\chi)$, volume $2\pi^2$. The meridian
  curvature at the equator is proportional to $(1 - \varepsilon)(1 - 5\varepsilon)$, so the first fold is at
  $\varepsilon = 1/5$. The signed degree stays one. After the fold there is a belt of normals with three
  preimages, two of one orientation and one of the other.
- The probability is the uniform leaf measure, which 37.4's restricted spinor supplies. At a normal with
  several preimages the branches weigh $p_j \propto 1/\lvert\det K(x_j)\rvert$, and the branch entropy is the
  conditional entropy of the branch given the normal:

  | $\varepsilon$ | $J_{\rm abs}/2\pi^2$ | ladder $T$ | branch entropy (nats) |
  |---:|---:|---:|---:|
  | 0 | 1 | 0.159155 | 0 |
  | 0.1 | 1 | 0.158333 | 0 |
  | 0.2 | 1 | 0.155378 | 0 |
  | 0.25 | 1.123731 | 0.153006 | 0.400199 |
  | 0.3 | 1.313753 | 0.150085 | 0.543536 |
  | 0.4 | 1.726191 | 0.142970 | 0.684765 |

  reproduced to $10^{-6}$ by integrating over the leaf, where the source integrated over normals (P4).
- The temperature moves before any fold: folds do not set it. And the entropy does not come in units of $\ln 2$.
- *The fold's birth.* With $\delta = \varepsilon - \tfrac15$ and $x = \chi - \tfrac\pi2$, the Gauss map is locally
  $\beta - \tfrac\pi2 = -\tfrac{25}4\delta x + \tfrac32x^3$, a cubic normal form. Exactly,
  $J_{\rm abs} - 2\pi^2 = 8\pi[G(\beta(a)) - G(\beta(\pi - a))]$ with $G(b) = b/2 - \sin2b/4$ at the fold points, and
  $$\frac{J_{\rm abs}}{2\pi^2} - 1 \simeq \frac{500}{9\sqrt2\,\pi}\,\delta^{3/2}, \qquad H \simeq C_H\,\delta^{1/2},$$
  so near its birth the entropy goes as the cube root of the excess absolute curvature (P5). The folded
  strip on the leaf has width $\propto\delta^{1/2}$, and its image among the normals $\propto\delta^{3/2}$.
- *The constant.* All three preimages of a belt normal lie within the strip, so in the
  scaling limit the weights are $1/\lvert\xi_j^2 - 1\rvert$ over the three roots of $\xi^3 - 3\xi = c$, $\lvert c\rvert < 2$,
  and $C_H = [V^{-1}dV/d\chi]_{\pi/2}\,(5/\sqrt{18})\,I_h$ with $I_h = \int_{-2}^{2}h(\xi)\,d\xi = 3.81909$. That gives
  $C_H = 1.8481$, against $1.8478$ computed directly at $\delta = 2.5\times10^{-4}$ (P5). At the belt's edge two branches merge with equal weight and the third drops out, so the local
  entropy there is $\ln 2$: 36.7's bit is the edge value of a quantity that, integrated, starts continuously.
- *Scope.* This is one family's law. The branch entropy is a conditional information quantity. It is not
  identified with the ladder's entropy $\int\sigma_1/4G$. Off the round leaf, $T$ is §34g's definition.

### §87.4 Cell 37.5: the conformal family is a critical spinor's density [M]
- Carry a unit restricted Killing spinor of the round leaf (37.1: $D\psi = \tfrac32\psi$) by a Möbius map
  $F$, $F^*\gamma = u^2\gamma$. Dirac's conformal covariance in three dimensions gives
  $D_\gamma(u\psi_F) = u^2D_{u^2\gamma}\psi_F = \tfrac32u^2\psi_F$, so $\phi = u\psi_F$ solves the critical Dirac equation
  $$D\phi = \tfrac32\lvert\phi\rvert\,\phi, \qquad \lvert\phi\rvert^3 = u^3,$$
  and $u^3$ is the conformal family's density (12.7), whose logarithm solves 34.5's
  $P_3\omega + 2 = 2e^{3\omega}$. Checked exactly on the stereographic image
  $\phi = 2(1 + \lvert x\rvert^2)^{-3/2}(1 + i\sigma\cdot x)(1, 0)$, with $\lvert\phi\rvert = 2/(1 + \lvert x\rvert^2)$ (P6).
- So the leaf's conformal family has three descriptions: Liouville's (34.5), the Fisher family with
  metric $\tfrac94$ hyperbolic (12.7), and the critical spinor's. The density is the critical norm
  $\lvert\phi\rvert^3$, conformally invariant; the Born density would be $\lvert\phi\rvert^2$. The construction is known
  (Borrelli, Malchiodi and Wu, arXiv:2003.03949); what is new here is where it lands. It adds no fermion
  interaction to KS.

### §87.5 Two structural entries [M]
- *31.4.* A density mode $\delta\rho_n = (n^2 - 4)\zeta_n/4\pi Ga^2$ (the dent law) and its quantum potential
  $\delta Q_n = \hbar^2(n^2-1)\delta\rho_n/4m\rho_0a^2$ come with the graph's first variation $h = 2\zeta\gamma$, which is
  in the round kernel (31.2). So the density and quantum-potential response needs no forbidden TT
  deformation; the exact graph adds $d\zeta\otimes d\zeta$ at second order (P7).
- *36.4.* Pushed through a fold $y = x^2$, a smooth density becomes $f(0)/\sqrt y$, and the flat quantum
  potential of its square root is $-5\hbar^2/32my^2$. On the leaf, with the branch metric
  $dx^2 = dy^2/4y$, a uniform density keeps $Q = 0$ (37.4) (P8). A fold of the Gauss observation is not a
  node of the leaf's state: what it loses is the branch label, and that is 36.6's entropy.

### §87.6 Four cells without a reading, and why [M]
- *31.6 and 31.7.* Reading the obstruction as a Gaussian penalty would give it the Fisher metric of its precision,
  $P_3^2/2$. But the native measure lives on the admitted scalar lifts. TT
  is the obstructed direction, and $F$ vanishes identically on admitted leaves, so observing $F$ carries
  no information about them. A TT ensemble would be a new measure, not KS's. 31.6 needs the same
  ensemble.
- *36.3.* $J$'s TT Hessian is not a field's precision. It is negative
  (36.2), so the reading needs a sign flip and a kinetic term that KS does not supply. 36.8's
  determinant stands as mathematics; it is not a field's one-loop term.
- *36.5.* $P_3$'s multipliers match between the scalar and TT sectors, but matching spectra is not a map
  between the representations, and no Liouville identification follows.
- Both readings stop at the same step: each crosses from TT to the scalar native measure with no map between them. The
  Atlas's domain flags (`scripts/graph/`) mark exactly those steps as crossing domains.

### §87.7 The connections, typed [M]

| from → to | operation | domain |
|---|---|---|
| 32.1 → 32.8 | heat coefficients, Mellin residues | smooth closed leaf; bare Laplacian, zero mode omitted |
| 32.8 → 21.6, 9.6 | Gauss $R = 2\sigma_2$, then the ladder's ratio | degree one; $\int\sigma_2 \ne 0$ |
| 32.8 → 26.6 | the stage operator's $+1 = R/6$ cancels the $s = \tfrac12$ residue | round leaf |
| 34.1 → 34.4 | the full leaf's Laplace–Beltrami at fixed chart labels | $H > 0$, $1 - k > 0$ |
| 34.5 → 34.8 | the round shell's spectrum and heat constant | one shell, zero mode omitted |
| 37.1 → 37.5 → 12.7, 34.5 | conformal transport of the Killing spinor; its cubic norm | round leaf, Möbius family |
| 37.4 → 36.7 → 36.6 | uniform leaf measure, coarea, conditional entropy | smooth leaf; regular values, integrable fold edges |
| 36.1 → 36.6 | the Gauss map's cubic normal form at the fold | the one-parameter family above |
| 31.2 → 31.4 | the graph's first variation is pure trace | first order about the round leaf, $n \ge 3$ |
| 37.4 → 36.4 → 36.7 | push-forward through a fold against the intrinsic density | coarse-grained density vs the leaf's own |

---

## §65. The forty-one cells of rows 1–30, rederived from KS's own objects — Holds (`test_308`)
*Each of the 41 cells of rows 1–30 that §61 left without a reading is rederived from KS's own objects and checked
line by line, analytically; `test_308` checks the same results by independent routes, 41 checks, all pass. Notation
in this section: $B$ for the shape operator (elsewhere $K$), $\mathsf K$ for the stiffness kernel.*

**18.7.** The stage (conformal) scalar's spectrum is linear in $n$, and so is the corrugations' along the advance:
Route 2's covariance between leaves decays at rate $n$, so their frequencies are $n/a$, evenly spaced like the
photon's $m/a$ (§78.5, `test_314` P11). $\sqrt{n^2-1}/a$ is their wavenumber on the leaf, where the wall sits.
Against the leaf's own wavenumber $k$, the photon has $\omega = k$ and the corrugation $\omega^2 = k^2 + 1/a^2$, the
curvature term (`test_308` P11).

**Nodal bounds.** General nodal-domain and loop-winding bounds of the form 8.4 fail on $S^3$ itself: 52 nodal domains
at degree six against $N^2 = 49$, and any winding on a simple loop at degree one.

### §65.1 What is new, and what it sharpens
- **Proposition 4b.6's boundary bias is exact (19.8).** [E4] The operator is canon's
  $\slashed D_{S^3} + 3/(2a)$. Its towers are $+n/a$ with multiplicity $(n-2)(n-1)$ and $-n/a$ with
  $(n+1)(n+2)$, plus two zero modes, so
  $$\eta(s) = -6a^s\zeta(s-1), \qquad \eta(0) = -6\zeta(-1) = \tfrac12, \qquad -\tfrac12\eta(0) = 3\zeta(-1) = -\tfrac14,$$
  and the reduced eta is $5/4 \equiv \tfrac14 \pmod{\mathbb Z}$. `test_308` P2 gets $\tfrac12$ again from
  an exponential regulator, without the zeta continuation. The two zero modes are exactly Remark
  4b.7's "first spectral-flow crossing": they move the integer and leave the quarter. So Remark 4b.7's quarter is
  exactly $\tfrac14$ mod $\mathbb Z$, and **it is $\zeta(-1)$ again**: the same number
  as the end of evaporation (§62).
- **The charged ceiling family (30.8).** [OS] On the family whose throat curvature sits at the
  ceiling, $\kappa = \Lambda$, the entropy is $S = \delta^2/24 = -\zeta(-1)\delta^2/2$ with
  $\delta = (r_+ - r_-)/r_+$, $T = \Lambda/2\pi$ throughout, and $\delta = 1$ is Proposition 41.5's
  endpoint. Mass and charge both vary along it, so it is not the fixed-charge path of 30.7. At fixed
  charge, $T \to 0$ while $S \to \pi GM^2$, the extremal area over $4G$ ($= \pi q^2$ in Gaussian units, $q_e^2 = \alpha$) (30.7): the area entropy survives the cooling, which is why
  §64.3 #5's weak-gravity route needs discharge.
- **The seam (14.8, 14.5).** [E4] The Gaussian seam is the one positive root of
  $\gamma(5/2, x^2) = \gamma(3/2, x^2)$, Proposition 39.6's $1.51122$ widths, and the seam condition $\rho = \bar\rho/3$
  is exactly $(M/r)' = 0$: the seam is where the enclosed mass over radius is stationary.
- **Information forms (15.7, 17.7, 19.7, 21.7, 28.7, 23.7).** [E4]
  - The tension is the Fisher precision of the native measure: a mean shift costs
    $D_{\rm KL} = \tfrac\sigma2\int\lvert\nabla h\rvert^2\,d^4x$ over the four-dimensional history (Route 2's measure), and
    $\sigma = 9/4$ sets that coefficient; on one leaf the precision is $2\sigma a^2\sqrt{D_0}$ per harmonic (§66.6).
  - With the stiffness kernel, $D_{\rm KL} = \tfrac12\int\sqrt g\,g^{ij}\partial_ih\,\partial_jh$: the
    induced metric's Dirichlet form is a relative entropy, through Proposition 34k.1's
    $\mathsf K^{ij} = \sqrt g\,g^{ij}$. The caps must keep $\mathsf K$ positive definite; $\det > 0$
    alone allows two negative eigenvalues.
  - A covariance-changing family, such as an instanton background through Proposition 40.4's stress, has Fisher
    metric $\tfrac12\mathrm{Tr}(\mathcal A^{-1}\partial\mathcal A\,\mathcal A^{-1}\partial\mathcal A)$.
  - The Gauss map moves entropy by the mean log Gauss curvature,
    $H(\nu X) = H(X) + \mathbb E\ln\lvert\det B\rvert$, less a branch term where normals repeat (the
    seam's fold).
  - The density's Fisher information pulled back to the lift is
    $J^{(2)} = \frac{c^2}{\rho_0a^2}\sum\lambda(\lambda-3)^2\lvert\zeta_{\ell\mu}\rvert^2$.
  - Pauli caps each fermion mode at $\ln 2$.
- **The Bohm column (16.4, 17.4, 18.4, 26.4, 30.4).** [OS] On a closed leaf, normalisation cannot
  leak and $\int\rho Q = \frac{\hbar^2}{8m}\int\lvert\nabla\rho\rvert^2/\rho$ has no boundary term;
  guidance and $Q$ live on the induced metric; charged bundles are guided by
  $\mathbf v = (\nabla S - q\mathcal A)/m$; and the zonal potential is $Q = -\frac{\hbar^2}{2ma^2}(u''/u + 1)$
  with $u = \sin\chi\sqrt\rho$. The constant there, $-\hbar^2R/12m$, is part of the stage operator's
  conjugation, cancelling for uniform density, not a separate potential.
- **Geometry (14.3, 19.2, 29.3, 29.5, 29.7, 29.8).**
  - [E4] The chiral connections $\Gamma \pm B$ are flat and smooth through the seam; only the
    algebraic branch $\tilde B = \mathrm{sgn}(\det B)B$ swaps their labels. The seam is a fold of the
    Gauss map.
  - [E4] The ambient frame is flat, so its characteristic forms vanish; the hosted Yang–Mills
    field is a different connection and carries the instantons.
  - [E4] A minimal scalar's heat coefficient carries $\int R + 2\oint K$, exactly the
    Einstein–Hilbert–GHY ratio (Jacobson–Satz). In flat $E^4$ only the boundary rung is left:
    Proposition 34b.1a from the heat kernel.
  - [E4] For the conformal lift, $\int R\,dV_h = a\int e^\zeta(6 + 2\lvert\nabla\zeta\rvert^2)\,dV_\gamma$.
  - [E4] $\sigma_2(B) = \tfrac12R = \tfrac12\partial_iV_i$: Newton's identity, Gauss and Lam's flux
    in one line.
  - **Precision:** Lam's $\int R\,dx$ is in the base measure, not $\int R\,dV_h$ (§64.3 #1).
- **Scoped zeros (15.4, 27.4, 19.5).** A uniform energy is a phase, so it exerts no direct force on
  guidance; the tension and the Casimir terms act through the measure and the geometry instead.
  Self-dual fields carry no classical stress, so they couple to the lift only through the anomaly.
- **The first leaves (24.3, 24.5, 24.8).** [E4] The shape sector is one vacuum and nothing else, the
  lift has only its homogeneous background, and nine lift modes enter at $\ell = 2$. The shape
  dimension is exactly $N(N+1)(2N+1)/6 - 5$ with $N = \lfloor\sqrt{1 + (\Lambda a)^2}\rfloor$
  (0, 0, 9, 25, 50, 86). This is §64.3 #4 counted exactly, scoped to the shape sector: matter is
  separate.
- **Precision for rows 12 and 28.** In $(-\Delta - 3)$ the true kernel is $n = 2$ ($\ell = 1$, the
  restacking), removed by projection; $n = 1$ has eigenvalue $-3$ and is removed by fixing the
  homogeneous background. Cells 12.8 and 28.1 are consistent with this.

### §65.2 How the matrix reads
The 41 cells hold results (including the three scoped zeros) and six cross-references (→ 15.8, 19.4, 25.5, 25.8,
29.4, 30.5), which point to the rows doing the work rather than count it twice. The routes at 7.4, 14.7, 19.7 and
19.8 are worked in §66, and 17.8 and the remaining specifications in §67. Coverage is not a theorem count: the
matrix's point is the dependencies it exposes.

**Names:** Jacobson–Satz, Gilkey, Atiyah–Patodi–Singer, Courant, Bérard–Helffer, Stanley (hyperplane
arrangements), Kullback–Leibler, Fisher, Duhamel, Newton (symmetric functions), Whitney (folds).

---

## §66. Paneitz to $Q$, the seam's fold, the instanton's information metric, the collar, and where the Higgs mass sits — Holds (`test_309`)
*Checked line by line, analytically. `test_309` checks the same results by independent routes, 39 checks, all pass:
- a finite-difference Sturm–Liouville solve reproduces the BPST numbers to $2\times10^{-6}$;
- the eta polynomial comes from a closed-form regulated sum, with no zeta or Bernoulli tables;
- the branch entropies are integrated over the source rather than the target;
- the angular sums come from the addition theorem.
Notation as in §65: $B$ is the shape operator (elsewhere $K$), $k$ the scalar stiffness.*

A Fisher trace over the whole continuous advance is not finite; the natural observable is one leaf (§66.3, §66.6).

### §66.1 Cell 7.4: the Paneitz lift pushed through to $Q$ — Holds
[E4] On the physical lift sector $n \ge 3$ ($n = 2$ is the restacking kernel, $n = 1$ the fixed
background), the Gauss map $\delta\rho_n = c(n^2 - 4)\zeta_n$, $c = 1/4\pi Ga^2$, carries canon's
Paneitz Green function $G_P = 1/4n(n^2-1)$ (Proposition 4a.2d) to
$$C_{\rho,n} = A_Pc^2\frac{(n^2-4)^2}{4n(n^2-1)}.$$
The node-density Fisher functional $E_F = \frac{\hbar^2}{8m}\int\lvert\nabla\rho\rvert^2/\rho$ has
$\delta E_F/\delta\rho = Q$ exactly. So, on the round leaf,
$$Q[\zeta] = -\frac{\hbar^2c}{4ma^2}\frac{\Delta_\gamma L\zeta}{\rho_0 + cL\zeta}
+ \frac{\hbar^2c^2}{8ma^2}\frac{\lvert\nabla_\gamma L\zeta\rvert^2}{(\rho_0 + cL\zeta)^2},
\qquad C_{Q^{(1)},n} = \frac{A_P\hbar^4c^2}{64m^2\rho_0^2a^4}\frac{(n^2-1)(n^2-4)^2}{n}.$$
The chain is explicit end to end. Its amplitude $A_P$ belongs to the source, which is the inflaton
in its regime (§45.3, §63). An unconditioned Gaussian does not keep $\rho_0 + \delta\rho$ positive, so the
nonlinear formula applies to positive configurations. Dyson's $\beta = 2$ is a separate fermionic
representation (the Slater determinant of equally spaced labels), not a step in this chain.

### §66.2 Cell 14.7: the seam is a fold, and it carries one bit — Holds
[E4] For the static leaf $ds^2 = dr^2/(1-u) + r^2d\Omega^2$, $u = 2GM(r)/r$, the normal's angle has
$\sin^2\theta = u$, and the principal curvatures give
$$\lvert\det B\rvert = \frac{\sqrt u\,\lvert u'\rvert}{2r^2}.$$
The seam is the maximum of $u$, which is §65's $(M/r)' = 0$. For the Gaussian it is nondegenerate,
$h''(x_*) = 2(1 - x_*^2)e^{-x_*^2} < 0$ with $h = F/x$, and the density there is positive. So the Gauss map
has a genuine fold at the seam. Its two branches tend to equal weight, and **the branch entropy tends
to $\ln 2$: one bit of which-side information, lost exactly at the seam**. Away from it, the weights
are $w_< \propto r^2\rho/\lvert u'\rvert$ at the two roots. Integrated over the isolated Gaussian lump,
the branch entropy is $0.39851$, $0.41925$ and $0.48103$ nats at compactness $0.1$, $0.5$ and $0.9$.
Those totals belong to the isolated chart; the local $\ln 2$ does not need it. The whole-leaf entropy
is §67.7's. A rank drop alone is not a fold; §39.5's $\varepsilon = 1/5$ is one, with a cubic normal
form (§87.3).

### §66.3 Cell 19.7: the instanton's information metric on one leaf — Holds
- [E4] **The native one-leaf covariance.** Route 2's two-point function between leaves at equal
  radius is $1/(2\sigma na^2)$ per harmonic. That is the sum of the interior and exterior
  Dirichlet-to-Neumann eigenvalues, $(\ell + (\ell + 2))/a = 2n/a$. **So the one-leaf marginal of the
  native measure has precision $2\sigma a^2\sqrt{D_0}$, the square root of the stage operator**:
  Branson's order-one conformally covariant operator on $S^3$. This is the standard fact that a
  free field restricted to a hypersurface has the two-sided Dirichlet-to-Neumann map as its
  precision, here on the leaf. It ties row 20 to row 26 (`test_309` P3). On every closed leaf, round or not, the square
  of the half-sum has the conformal Laplacian's first heat coefficient, and the leaf's shape enters nowhere
  (Theorem 112.7).
- [E4] **With the BPST stiffness** $k = \sigma + dI$, $I = 192s^4/(r^2+s^2)^4$ and Proposition 40.4's
  $d = b_0/128\pi^2$, the equal-leaf covariance is $C_\ell = 1/(k(a)a^2[w_- - w_+])$, with $w_\pm$ from a
  Riccati equation that reduces to Route 2 at $d = 0$.
  - The size metric is $\tfrac12\sum(\ell+1)^2(C_{\ell,s}/C_\ell)^2$.
  - The centre metric is $\delta_{ij}\sum\frac{(\ell+1)(\ell+2)}8T_{\ell,\ell+1}^2/(C_\ell C_{\ell+1})$, with
    the translation coupling $\ell \to \ell \pm 1$ and the angular sum $(\ell+1)(\ell+2)/8$.
  - At $a = 1$ with $n = 3, 4$ observed, an SU(2) benchmark: $I_{ss} = 0.0290, 0.00171, 0.00249$ and
    $I_{XX} = 0.0315, 0.0195, 0.00046$ at $s = 0.6, 1, 2$.
- [E4] **The action density's own metric.** The normalised action density gives
  $\frac{16}5(ds^2 + dX^2)/s^2$, hyperbolic five-space: the known instanton information metric
  (Blau–Narain–Thompson). It is a different probability model from the corrugation one, and it has
  no minimum size. Proposition 40.4's floor stays the fluctuation-energy and kernel-cap argument.

### §66.4 Cell 19.8: the collar, completed for the round leaf — Holds

*In §66.4 $B$ is the shifted boundary Dirac operator; elsewhere in §§65–66 it is the shape operator.*

[E4] On the collar, $D = \gamma^r(\partial_r + 3/2r + D_{S^3}/r)$, and the half-density rescaling
$U = r^{3/2}$ removes the $3/2r$. So two operators live on the leaf:
- the intrinsic $D_Y$, whose eta is zero and which has no kernel;
- canon's $B = D_Y + 3/2a$, with $\eta(0) = \tfrac12$ and two zero modes (§65).

The interpolation $B_t = D_Y + t/a$ has
$$\eta_{B_t}(0) = \frac t2 - \frac{2t^3}3, \qquad \bar\eta_{B_t} = \frac t4 - \frac{t^3}3 \qquad (0 \le t < \tfrac32).$$
Its left limit at $t = \tfrac32$ is $-\tfrac32$. Removing the two modes that reach zero gives $\tfrac12$,
and the reduced eta jumps by 2, from $-\tfrac34$ to $\tfrac54$. With APS's convention that kills the
non-negative modes, the relative index changes by $-2$; if the zero modes are allowed, it is
unchanged. Both cases close exactly with the local term $t/4 - t^3/3$. So the quarter is the shifted
operator's eta-only bias, $3\zeta(-1)$, and the full index needs the projector and the kernel as
tabulated. This is Remark 4b.7's crossing, accounted for to the integer, for the round untwisted
collar. The absolute index, with the interior bundle, is §67.7's.

### §66.5 Where the Higgs mass sits — Holds
[E4] With the hosted mass $M$ acting on the internal factor, $\gamma^n(D + M) = \partial_n + B + \gamma^nM$.
$\gamma^n$ anticommutes with $\gamma_5$ and $\gamma^n\gamma^a$ commutes with it, so **the mass is exactly
the chirality-swapping term of the normal-factored operator**, while the tangential kinetic term and
the mean-curvature term keep chirality. It is Theorem 4b.3's kernel,
$2\omega R = \omega - i\gamma^n\gamma^ap_a + m\gamma^n$. A Higgs fluctuation enters the same way. The
advance chooses which $\gamma^n$ carries the mass.

**The internal bundle is unsoldered.** Suppose the mass placement fixed a map $n = F(H)$ from the
custodial orbit to the normals. Internal transformations move $H$ and leave $n$ fixed, so
$F(gH) = F(H)$. They act transitively on the fixed-norm orbit, so $F$ is constant: the Higgs orbit and
the normals are tied by no map. This is §40.6's obstruction, by algebra: the fibre is an unsoldered internal bundle
(§40.6; ledger row 42), and no Yukawa coefficient intertwines the internal and frame groups.

### §66.6 The tension's Fisher precision is four-dimensional
Eigenmodes of the slope operator on one leaf would give a covariance $1/(\sigma\lambda)$, which is not canon's measure.
Route 2's measure is the two-point function between leaves, and on one leaf it gives $1/(2\sigma na^2)$. So $\sigma$ is
the precision coefficient of the four-dimensional measure, $D_{\rm KL} = \tfrac\sigma2\int\lvert\nabla h\rvert^2\,d^4x$
over the history, as 17.7 has it; on one leaf the precision is $2\sigma a^2\sqrt{D_0}$ (§66.3).

### §66.7 The remaining specifications
7.4's amplitude $A_P$, 14.7's whole-leaf entropy and 19.8's absolute index are closed in §67.7, 29.3 in §67.2, and
the Liouville comparison shared by 13.5, 25.5 and 30.5 in §67.6.

**Names:** Branson, Caffarelli–Silvestre (the half-Laplacian as a Dirichlet-to-Neumann map),
Blau–Narain–Thompson, Hitchin, Braverman–Maschler, Atiyah–Patodi–Singer, Whitney.

---

## §67. Closing the matrix: cell 17.8, the leads and the remaining specifications, from parts KS already has — Holds (`test_310`)
*Everything below closes from canon and the write-up. `test_310`, 25 checks, all pass.*

### §67.1 Cell 17.8: matter moves the spectral zeta only through the leaf-mean pressure — Holds
[E4] On the round leaf the level-$n$ harmonics satisfy, at every point,
$$\sum_\mu\partial_aY_{n\mu}\,\partial_bY_{n\mu} = \frac{\lambda_nn^2}{6\pi^2}\,h_{ab}$$
(rotation invariance plus the addition theorem; `test_310` P1, with explicit bases at $n = 2, 3, 4$).
So for the leaf's operator with matter, $D = -\nabla\cdot((\sigma h + \delta T)\nabla)$, the trace of
the perturbation over a whole level is $\lambda_nn^2\langle\mathrm{tr}\,\delta T\rangle/3$, whatever the
profile. To first order,
$$\delta\zeta_D(s) = -s\,\frac{\langle\mathrm{tr}\,\delta T\rangle}{3\sigma}\,\zeta_D(s) = -s\,\frac{\langle p\rangle}\sigma\,\zeta_D(s).$$
**Only the leaf-mean pressure moves the spectral zeta.** Every inhomogeneous or anisotropic part of
the matter splits levels without moving their traces, and the energy density does not enter the
leaf operator at all. Dust leaves it untouched at first order. Pressure rescales it, which
changes no zero of $\zeta$. For the stage operator the response is
$-s\varepsilon\,\sigma^{-s}[\zeta(2s-2) - \zeta(2s)]$ with $\varepsilon = \langle p\rangle/\sigma$, and the
log-determinant moves by exactly $\varepsilon/2$, since $\zeta(-2) = 0$ and $\zeta(0) = -\tfrac12$. This
is Proposition 34k.1 (the kernel is the metric) and Corollary 34k.2 (matter does not move $G$) seen
in the spectrum.

### §67.2 Cell 29.3: nothing is left to match — Holds
The item was to match the native wall to the covariant spectral construction. Three things already
in hand close it:
- in flat $E^4$ the bulk coefficient multiplies $R = 0$, so only the boundary rung exists
  (Proposition 34b.1a);
- Route 2 computes that rung's coefficient natively;
- Remark 34j.7 shows that no $SO(4)$-invariant regulator keeps reflection positivity and cuts off
  the ultraviolet, so there is no admissible covariant calculation to match against.

Jacobson–Satz supply the regulator-independent bulk-to-boundary ratio, and the native wall supplies
the number.

### §67.3 Cell 26.7: the native measure's one-leaf entropy is $-\zeta(3)/8\pi^2$ — Holds
[E4] By §66.3 the one-leaf marginal has precision $2\sigma a^2n$ per harmonic, multiplicity $n^2$. Its
spectral zeta is $\zeta_P(s) = (2\sigma a^2)^{-s}\zeta(s-2)$, and $\zeta_P(0) = \zeta(-2) = 0$. So the
regularised Gaussian entropy, $\tfrac12[\zeta_P(0)\ln 2\pi e + \zeta_P'(0)]$, is
$$H_{\rm leaf} = \tfrac12\zeta'(-2) = -\frac{\zeta(3)}{8\pi^2}$$
for every leaf radius, every $\sigma$ and every normalisation of the field. The vanishing of
$\zeta(-2)$ is exactly what makes the number independent of units. With the sharp wall it is the
constant term of the walled sum (Glaisher's $A_2$, $\ln A_2 = -\zeta'(-2)$; `test_310` P2). Apéry's
constant joins the table, from the measure's own entropy.

### §67.4 Cell 21.3: the Gauss map's degree is a difference of Chern–Simons levels — Holds
[E4] Lift the leaf's adapted frame to $\mathrm{Spin}(4) = SU(2)\times SU(2)$, $F = (p, q)$, acting by
$y \mapsto py\bar q$. Then:
- the normal is $\nu = F(1) = p\bar q$;
- Theorem 38.1's flat chiral connections are the two Maurer–Cartan forms, $A^+ = p^{-1}dp$ and
  $A^- = q^{-1}dq$;
- a pure gauge field's Chern–Simons level is the degree of its gauge map.

Hence
$$\deg\nu = CS(A^+) - CS(A^-), \qquad W_3 = 2\pi^2\,[CS(A^+) - CS(A^-)].$$
This is frame independent: a frame rotation $h$ shifts both levels by $\deg h$. The terminal Steiner
rung (§34f), the chiral split (§38) and the levels between leaves (§40.2) are one integer
(`test_310` P3: degrees 1, 2, 3 by the Jacobian integral, $\lvert CS\rvert = 1, 2$ for $g = x, x^2$,
and a frame twisted by $x^2$ still giving $\deg\nu = 1$).

### §67.5 Cell 7.6: the leaf's Hopf fibration carries the Landau levels — Holds
[E4] The leaf $S^3$ is the Hopf bundle over $S^2$, Haldane's monopole bundle:
- Its level-$n$ harmonics split as $(j, j)$, $j = (n-1)/2$, under the two $SU(2)$s.
- The holomorphic ones, $u^av^{N_\phi - a}$ with $N_\phi = n - 1$, are the lowest Landau level on the
  base, $n$ states.
- Filling it gives the Slater determinant $\prod_{i<j}(u_jv_i - u_iv_j)$, and
  $\lvert u_iv_j - u_jv_i\rvert^2 = (1 - n_i\cdot n_j)/2$: **the $\beta = 2$ log-gas on the sphere**
  (Caillol; Haldane).
- The Paneitz kernel restricted to a great $S^2$ is that sphere's two-dimensional Coulomb kernel, so
  its $\beta = 2$ gas is this filled level.
- The magnetic field is the Hopf connection's curvature. On the leaf that is the vorticity of a
  rigid Clifford rotation along the fibres: $\alpha\wedge d\alpha = 2\,\mathrm{vol}$, so curl $\xi = 2\xi$,
  a Beltrami field. That is row 6's gravitomagnetic $\mathbf B$, and §45.1's rigid rotation that never
  decays.

So the Coulomb gas has a magnetic reading: **the field is a Clifford rotation of the leaf, and the chirality that
picks the Landau level is the leaf's own $SU(2)_\pm$ split.** `test_310` P4.

### §67.6 The other leads, finalised
- **7.7** [E4] On a great circle the Paneitz energy is minus Voiculescu's free entropy of a unitary,
  $\iint\ln\lvert e^{is} - e^{it}\rvert\,d\mu\,d\mu$, which is zero for the uniform measure and negative
  otherwise (Hiai–Petz; P5). Identity.
- **28.5** [E4] On the closed leaf $-\Delta G = \delta - 1/2\pi^2$: the uniform background is forced. It is
  the one-component plasma's jellium and Remark 40.2a's neutrality (P6). Identity.
- **22.4** [OS] For the scalar sector the transfer operator $e^{-tH}$ is positivity-improving
  (Feynman–Kac), so the ground state is strictly positive (Perron–Frobenius; Reed–Simon XIII.44), hence
  real, and Bohm's particle is at rest in it. Standard theorem.
- **22.5** Liouville's reflection is unitary on $\alpha = Q/2 + iP$ (Zamolodchikov–Zamolodchikov),
  states that are pure turning (1.5). Known.
- **23.4** Exchanging two framed extended objects is a $2\pi$ relative twist (Finkelstein–Rubinstein). The
  bundle of Theorem 43.1 carries the spinor's frame (§4b), so it applies. Known theorem.
- **3.4** No pointwise cap: near a simple node $\lvert\mathbf v\rvert = \hbar/mr$ for any smooth $\psi$ (P9).
  The wall keeps $\psi$ smooth and caps the circulation on great circles at $N - 1$ (8.4). Resolved,
  negative.
- **17.5** A parallel, not an identity: Born–Infeld caps the field strength, Proposition 40.3 caps the
  energy density. The identity is 3.5's, for the corrugation's own Lagrangian. Resolved.
- **21.5** Hopf's $\int\det K = 2\pi^2\chi$ is the same Gauss–Bonnet integral, but KS fixes the topology
  (§35a), so there is no sum over $\chi$ and no genus expansion. §42.2's Bernoulli coefficients come
  from the free-fermion spectral sum. Resolved, negative.
- **13.5, 25.5, 30.5** The sheet swap $Z \to -Z$ is a spatial isometry (the thermofield double, §41.4).
  Liouville's $\alpha \to Q - \alpha$ acts on the lift's exponents along $\ln a$ (2.5, §54.7), so the
  throat does not carry it. String theory's black-hole–Liouville duality (FZZ) concerns the Euclidean
  $(r, \tau)$ cigar with a dilaton, which KS does not have. Resolved, negative; Liouville's reflection
  stays on row 2.
- **14.5** The seam is a stationary point of $M/r$, not a support edge, so there is no log-gas edge to
  identify. Resolved, negative.
- **15.8** $G\Lambda^2 = 6\pi$ is $-\pi/2\zeta(-1)$: the same fact as $M_{\rm end}/T_{\rm end} = -\zeta(-1)$ (§62).
  $\sigma = 9/4$ follows from it through the ceiling. One route, the step's moments; no second one is
  needed.
- **27.4** The Casimir terms' shape dependence is Riegert's anomaly action (7.3), which acts on matter
  through the metric (→ 17.4).

### §67.7 The remaining specifications, closed
- **7.4's amplitude.** [E4/OS] With $\sum_\mu Y^2 = n^2/2\pi^2$, the flat Paneitz lift
  $C_n = A_P/4n(n^2-1)$ has $\Delta^2 \to A_P/8\pi^2$. Since the lift is $\mathcal R$ (§63),
  $A_P = 8\pi^2A_s = 1.7\times10^{-7}$, with the inflaton's tilt on top (§45.3) (P7). The source is the
  primordial perturbation.
- **14.7's whole-leaf entropy.** [E4] On the closed leaf, $u = \mu h(x)/h_* + x^2/A^2$ with $A = a/w$
  (the round leaf's own term is the de Sitter static slice's, Proposition 4a.2c). The lump's seam is
  still a fold. A second fold appears at the static radius, $x_R^3 \approx \mu\sqrt\pi A^2/8h_*$:
  Remark 28.4's $R_*^3 \propto Ma^2$. The material branch entropy converges to the isolated value,
  with the difference falling exactly as $28/A^2$ (P8). For any real lump $w/a$ is minute, so
  §66.2's numbers are the whole-leaf numbers.
- **19.8's absolute index.** [E4] The boundary connection of an interior bundle is flat on $S^3$, hence
  pure gauge ($\pi_1 = 0$), so the twisted boundary operator is unitarily equivalent to $d_R$ copies
  of the untwisted one. The index is the bundle's instanton charge (times the representation's
  index: the Chern–Simons level difference of §40.2) plus $d_R$ times the round collar's $0$ or $-2$
  (§66.4). Standard APS, with KS's data.

### §67.8 What the matrix is
- Every cell of rows 1–30 carries a result, a definite resolution, or a cross-reference.
- **RH targets:** three cells stand as the programme's targets, marked (target, RH): 5.8, 7.8 and 23.8, the zeros'
  heights as free-fermion nodes (ledger row 54). Cell 9.8, Weil's positivity as Alexandrov–Fenchel, is filled
  (§69.4–§69.5, ledger row 53); RH itself is proved (Alpöge, November 2026).
- **An RH lead (ledger row 52):** $\theta(\tau) = \sum e^{i\pi n^2\tau}$ is the stage operator's trace on
  §46's plane, with Euclidean $y$ and Lorentzian $x$. It is modular for the theta group:
  - $S$ is the OS inversion through $a = 1/\Lambda$ (§54.4, §62);
  - $T^2$ is the exact revival of the integer stage spectrum (Proposition 44.2).

  A reflection amplitude that does meet $\zeta$ is that group's cusp scattering, a ratio of completed
  zetas (Selberg; Faddeev–Pavlov). That is where §54.7's Zamolodchikov comparison sits, with the heat trace
  (§62).

**Names:** Haldane, Caillol, Hopf, Voiculescu, Hiai–Petz, Glaisher, Apéry, Reed–Simon,
Finkelstein–Rubinstein, Zamolodchikov–Zamolodchikov, Fateev–Zamolodchikov–Zamolodchikov (FZZ), Selberg,
Faddeev–Pavlov, Riegert.

---

## §69. 17.8 on the native measure, the shape-splitting Fisher law, the conformal Fisher ladder and Pólya's kernel on the stack, the one positive direction of the pairs-and-ignitions form, the count and the reconstruction — Holds (`test_311`, `test_664`, `test_693`)
*Checked line by line; `test_311`, 15 checks, all pass.*

### §69.1 Cell 17.8 on the native measure — Holds
[E4] §67.1 used the leaf's three-dimensional operator. This is the same question on canon's own
measure, Route 2's two-point function, with the one-leaf precision of §66.3. The addition theorems
kill every $\ell \ge 1$ multipole, every mixed component and every traceless shear in the
first-order trace, leaving the monopole stress along the advance, $A(r)$, and along the leaf,
$B(r)$. For radially constant stress the one-leaf covariance shifts by
$$\chi_n = \frac{A + B}{2\sigma} + \frac{A - B}{2\sigma n^2}$$
(`test_311` P1, from Route 2's radial Green function). With Proposition 40.3's dictionary,
$A = -\rho$ and $B = p$:
- vacuum energy ($\rho + p = 0$) only rescales the spectrum, at every level alike, which is
  Corollary 34k.2;
- the one term that changes the spectrum's shape is $-(\rho + p)/2\sigma n^2$, the null-energy
  combination, the same $\rho + p$ that moves $G$ at second order in Corollary 34k.2.

§67.1's three-dimensional statement (only $\langle p\rangle$ moves $\zeta_D$, log det by $\langle p\rangle/2\sigma$)
is the fixed-measure comparison operator's, and agrees exactly. At $z = -1$ the combination
$\zeta(-3) - \zeta(-1) = 11/120$ (`test_306` P7) holds only for $A = 0$; in general the pair is $\zeta(z-2)$ and
$\zeta(z)$, the same pair as the photon's
frequency-cutoff Casimir, with weights $(A + B)$ and $(A - B)$.

### §69.2 The shape-splitting Fisher law — Holds
[E4] A lift $\varepsilon f$ of the leaf, $r = ae^{\varepsilon f}$, changes the native covariance by
$\delta C = -\varepsilon(f + f')C$. That is exact to first order, because the four-dimensional Green
function is $1/\lvert X - X'\rvert^2$ (P2). For the unit $\ell = 2$ zonal lift $f = 4\cos^2\chi - 1$, each
level splits under $SO(3)$ into $j = 0, \dots, n - 1$ with
$$\eta_{n,j} = 1 - \frac{2j(j+1)}{n^2 - 1},$$
trace zero, and $\mathrm{Tr}(\Pi_nf\Pi_n)^2 = n^2/3$. **So the intra-level Fisher information is
$\tfrac23n^2$ at every level: $\tfrac23$ per shape mode**, with all the $(n^2 - 1)$ denominators
cancelling (explicit bases, $n = 2$ to $5$).

### §69.3 The conformal Fisher ladder — Holds (`test_312`)
[E4] The conformal density $\propto s^d/(\lvert x - X\rvert^2 + s^2)^d$ has Fisher metric
$\frac{d^2}{d+1}\,(ds^2 + dX^2)/s^2$ (P3):
- $\tfrac43$ at $d = 2$, the $S^2$ shell;
- $\tfrac94$ at $d = 3$, the leaf under its conformal maps, which become de Sitter's four boosts after OS
  (Proposition 4a.2c);
- $\tfrac{16}5$ at $d = 4$, the BPST action density (§66.3).

**The $d = 3$ value is $\sigma$'s 9/4.** Both are $(3/2)^2$: $d^2/(d+1) = (d/2)^2$ only when $d + 1 = 4$, that is in
$E^4$, and $\sigma = (G\Lambda^2/4\pi)^2 = (3/2)^2$, the same $3/2$ that is the unit leaf's half mean curvature in
Proposition 4b.6. **One leaf, one number** (§71): 9/4 is the tension's minimum over walls, reached only by the step,
and it is the leaf's conformal coefficient $d^2/(d+1)$, in $E^4$ only. The identity is the tilt's information
through the corrugation and through the leaf's measure (§71.4); on one leaf the native measure is conformally
invariant, as $E^4$ requires (`test_312`).

**The tripod route** (`test_651`, `test_688`, `test_3093`). The tripod principle behind the matrix-multiplication exponent (OpenAI
2026) gives three sites at pairwise distances $a_i + a_j$ the common-label rate
$D_*(a) = \sum a_i - (\sum a_i^{-1})^{-1}$. On $d$ sites at the tips of a star the sharp rate is Zhou's quadratic mass,
$Q_d^*(a) = \max_{p\in\Delta_d}4\sum_ia_ip_i(1 - p_i)$, attained by one compatible system on every real tree (Zhou 2026;
Grenfell 2026). Where every $a_i > (d - 2)R_{\rm eff}$ it is $L - (d - 2)^2R_{\rm eff}$, with $L = \sum a_i$ and
$R_{\rm eff} = (\sum a_i^{-1})^{-1}$, and a shorter arm drops out. It is $D_*$ at $d = 3$ and only there: at $d = 2$ it is
the wire, $L$, and for $d \ge 4$ it is below $L - R_{\rm eff}$. The reason is Thomson's principle on the star. With
$q_i = 1 - 2p_i$, Zhou's objective is $L - \sum_ia_iq_i^2$: the star's length less the power dissipated by currents $q_i$
in arms of resistance $a_i$, with the simplex fixing the net current at $\sum_iq_i = d - 2$. The least power for that
current is $(d - 2)^2R_{\rm eff}$, so $Q_d^* \le L - (d - 2)^2R_{\rm eff}$ on every arm vector, with equality exactly when
every $a_i \ge (d - 2)R_{\rm eff}$. At $d = 3$ the net current is one, and no arm drops out ($q_i = R_{\rm eff}/a_i < 1$),
so the quadratic mass is the star's length less its effective resistance on every arm vector; for $d \ge 4$ it falls
short of $L - R_{\rm eff}$ by at least $(d - 1)(d - 3)R_{\rm eff}$. With a wire between every pair of tips the wires total
$(d-1)\sum a_i$, and at equal arms their ratio to $Q_d^*$ is $d^2/4 = (d/2)^2$, the complete-graph tensor exponent (Zhou
2026; Pokutta 2026). Their ratio to $L - R_{\rm eff}$, the star's length less its effective resistance, is $d^2/(d+1)$ at
equal arms and below it at every other arm vector (AM–HM): the conformal Fisher ladder, $\tfrac43$, $\tfrac94$,
$\tfrac{16}5$ at $d = 2, 3, 4$, with the round configuration its one extremum, as in Alexandrov–Fenchel. The two ladders
cross only at $d = 3$, at $\tfrac94$: the identity $d^2/(d+1) = (d/2)^2$ that characterises $d = 3$ is this crossing, the
tensor ladder being the square of half the unit sphere's mean curvature. There $\omega = 9/4$ ($D_* = 8/3$ against six
units of wire), and $\tfrac43\cdot\tfrac94 = 3$, their $9/4 = 3/(4/3)$. At $d = 3$, the leaf's dimension, their exponent is
the leaf's $\sigma$ and its conformal Fisher coefficient, and the price of one bit shared across the leaf is its energy
(Proposition 34f.8). The tripod rate is itself a Fisher quantity: $D_* = L - R_{\rm eff}$, the star's total length less
the effective resistance from its centre to its tips, which is the conditional variance of a Gaussian free field's
centre given the tips, the Cramér–Rao bound for the centre (`test_683` P6). Ledger rows 184, 195.

### §69.4 Pólya's kernel on the stack — Holds
[E4] With $\tilde\psi(u) = e^{u/2}\sum_n\exp(-\pi n^2e^{2u})$, the stage operator's half-density heat trace
(§62):
- **The pole removal is the advance operator** $\mathcal K = -\partial_u^2 + \tfrac14$, with multiplier
  $s(1 - s)$ on the line.
- **Pólya's kernel** is
  $$\Phi(u) = \Big(\partial_u^2 - \tfrac14\Big)\tilde\psi(u) = \sum_n 2\pi n^2\big(2\pi n^2e^{2u} - 3\big)e^{5u/2}\exp(-\pi n^2e^{2u}) = \Phi(-u),$$
  with $\Xi(t) = 2\int_0^\infty\Phi(u)\cos tu\,du$, checked at $t = 0, 5, 20$ and at the first zero
  (P4).
- **The convolution split is exact:** $\Phi = \big(\sum n^{-1/2}\delta_{\ln n}\big) * \Phi_1$. Proposition 44.3's
  ignition comb is convolved with one mode's kernel, and transforms to
  $\tfrac12s(s-1)\pi^{-s/2}\Gamma(s/2)\cdot\zeta(s)$: the textbook factorisation of $\xi$, read as a
  convolution along the advance.
- The single-mode factor vanishes at $s = 1$, cancelling $\zeta$'s pole, and is zero-free in the strip.

**What this does for §54.8.** Every nontrivial zero lives in the ignition comb, the Euler product
over Proposition 44.3's steps. The stack supplies everything else: the $\Gamma$ factor, the pole
removal and the reflection. The positivity sits in one place, the comb, and the next paragraph gives its form.

**Pólya's kernel is the one positive direction of the pairs-and-ignitions form** (`test_664`). [M] Let $P$ be the
quadratic form on even lift profiles built from the pairs and the ignitions alone (§54.10), and
$A(f) = \int f(v)\cosh(v/2)\,dv$ the pairing with the continuum, so that Weil's form is $W(f, g) = 2A(f)A(g) - P(f, g)$.
Because $\Phi$'s transform $\Xi$ vanishes at every zero, $P(\Phi, f) = 2A(\Phi)A(f)$ for every $f$, and
$P(\Phi, \Phi) = 2A(\Phi)^2 = \tfrac12$, with $A(\Phi) = \xi(0) = \tfrac12$: computed from the comb and the pairs alone,
to $10^{-43}$ on nine profiles. So $P$ splits along $\Phi$: with $f = c\,\Phi + f_\perp$ and $A(f_\perp) = 0$,
$P(f, f) = 2A(f)^2 + P(f_\perp, f_\perp)$ and $W(f, f) = -P(f_\perp, f_\perp)$. On even profiles Weil's positivity is
the statement that $P$ has exactly one positive direction, $\Phi$. The leaf's Alexandrov–Fenchel form $4 - n^2$ has one
positive direction, the uniform lift, then a null level, then every shape mode negative (§34ca); the stack's $P$ has
one positive direction, $\Phi$, and null directions $\Phi * \psi$ with $A(\psi) = 0$. **$\Phi$ is the stack's round
leaf**, and $P$ is negative on the rest (§69.5; ledger row 53).

### §69.5 The count, the reconstruction and the ladder — Holds (`test_693`)
[M] Write the zeros as $\rho = \tfrac12 + i\omega$, $\Omega_+$ for those with $\mathrm{Re}\,\omega > 0$, and $\kappa$ for the
number of quartets $\{\pm\omega, \pm\bar\omega\}$ off the line.

- **The count (unconditional; Bombieri's).** On even profiles $W$ has exactly $\kappa$ negative squares, and on odd profiles exactly
  $\kappa$; on even profiles $P$ has exactly $1 + \kappa$ positive squares, and on odd profiles at most $\kappa$. On even
  profiles $W(f, f) = 2\sum_{\Omega_+}m_\omega\hat f(\omega)^2$. A negative subspace of dimension above $\kappa$ contains
  an $f \ne 0$ with $\hat f$ real at one $\omega$ of each quartet, hence at all of $\Omega_+$, and then $W(f, f) \ge 0$.
  For the lower bound take $\hat f(z) = x^3q(x)$, $x = 1/(1 + z^2)$, $q$ a real polynomial: the points $1/(1 + \omega^2)$
  are distinct, non-real exactly at the off-line zeros, and accumulate only at $0$, and Runge's theorem gives
  polynomials near $i/\sqrt{m_\omega}$ at each chosen off-line point and near zero on the rest, on whose span $W$ is
  negative. Odd profiles use $\hat f(z) = iz\,x^3q(x)$. For $P$, write $f = 2A(f)\Phi + f_\perp$: by §69.4 $P$ is one
  positive square plus $-W$ on $\{A = 0\}$, and on odd profiles $P = -2S^2 - W$ (`test_693` P5, P6: on eight odd
  Gaussian profiles, from pairs and ignitions alone, $P = -2BB^T - W$ to $3\times10^{-26}$, no positive eigenvalue).
  The total, $2\kappa$, half the number of zeros off the line, is Bombieri's count for finitely many such zeros, and
  he separates the even and odd cases too (Rend. Mat. Acc. Lincei 11 (2000) 183, Theorems 8 and 9). What is added here
  is the count for $P$, which makes Pólya's kernel the positive direction, and the count on the whole space of profiles
  for every $\kappa$, infinite included.
- **With RH.** $\kappa = 0$, so $W \ge 0$ and $P$ has positive index one, $\Phi$ positive and $P \le 0$ on the complement
  $P$-orthogonal to $\Phi$, which holds nonzero null vectors, on every profile:
  $$P(\Phi, f)^2 \;\ge\; P(\Phi, \Phi)\,P(f, f),$$
  with equality on even profiles exactly when $\hat f$ vanishes at every zero. A closed convex leaf obeys
  Alexandrov–Fenchel, and its second variation on the round $S^3$ is $4 - n^2$ on the levels: one positive direction,
  the uniform swelling; the translations null at $n = 2$; every change of shape negative (§34ca). The stack's form has
  the same signature, with $\Phi$, the heat trace of the levels with its continuum removed, as the swelling.
- **The turned form** (§54.8; ledger row 199). The reflection form of the turned correlator has exactly $\kappa$
  negative squares, by the same lemma with points $e^{-\omega\tau_0}$ (`test_693` P5), and with RH the reconstruction
  returns the zeros' heights.
- **The ladder and the circle** (ledger row 200). The Stieltjes continued fraction of $m$ has exactly $\kappa$ negative
  rungs of each parity when no Hankel determinant vanishes, and the Carathéodory–Li Toeplitz form has $2\kappa$
  negative squares: with $\kappa = 0, 1, 2, 3$ quartets planted among the first 60 zeros, exactly $\kappa$ even and
  $\kappa$ odd rungs of 52 turn negative, and a zero moved along the line by $0.01$ leaves every rung positive
  (`test_693` P1, P7, C1). The leaf's own ladder, from $\sinh(\pi k)/\pi k$, is $a_{2j} = 2(4j+3)/\pi^2$,
  $a_{2j+1} = (4j+5)/2$ exactly (P9).
- **Pólya's kernel is the heat trace with no Gaussian in log-scale:** $\Phi(u) = 2x^{3/4}\,\tfrac{d}{dx}\big(x^{3/2}\psi'(x)\big)$
  at $x = e^{4u}$, and $H_0(z) = \tfrac18\Xi(z/2)$, so the stack sits at de Bruijn–Newman time $0$ (P8), the apex
  Rodgers and Tao's $\Lambda \ge 0$ allows (§54.8, "No slack").
- **The levels matter** (`test_699`). The signature needs the ignitions at the conformal levels $\ln n$. Moved to the
  bare spectrum $\ln\sqrt{n^2 - 1}$, weights unchanged, the form on the nine even profiles of §69.4 has five positive
  directions in place of one (four on a second family), stable with the ignitions summed to $n = 16000$; moving every
  ignition by the same $0.144$ breaks it too. The bare spectrum is the one that fixes $G$ (Remark 34j.11) and the
  levels the ones that carry $\xi$ exactly (§54.5): gravity and RH read the leaf through its two spectra.

*Where it sits.* A known landing, by KS's route. The pole's term in Weil's form is rank one, so "one positive direction"
is Weil's criterion in signature form. What the stack supplies is which direction it is, Pólya's kernel, the heat trace of
the levels with its continuum removed and the stack's round leaf, and that the signature is Alexandrov–Fenchel's (§34g), the
convex form of the Hodge index theorem behind Weil's proof for curves. The count is Bombieri's (2000), by parity too, the count for $P$ added here, and
the reconstruction is Osterwalder and Schrader's. What comes out clean is that one form, built only from
the measure's pairs and ignitions, carries all three: its signature is RH, its index counts the zeros off the line, and
turned through §4 it is a correlator whose Hamiltonian has the zeros' heights as its spectrum. The input is RH itself, as
other derived rows take Perelman's or Rodgers and Tao's theorem.

---

## §71. The conformal Fisher 9/4 and the tension's 9/4: one leaf, one number — Holds (`test_312`)
*The native measure's information metric on the leaf's conformal family (§69.3), worked out. `test_312`, 15 checks,
all pass.*

**The answer.** One leaf, one number. The tension, $G$ and the leaf's metric are all readings of one
kernel of one measure on the one leaf (Proposition 34k.1, Corollary 34k.2), and the conformal Fisher
coefficient is that leaf's volume measure under its own conformal maps. The tension's 9/4 is the
smallest value $\sigma$ can take in Planck units, the step is the only wall that reaches it, and that
minimum is the leaf's conformal Fisher coefficient, in $E^4$ only. The identity is §71.4: one normal
displacement of the one leaf, whose information is $\sigma\ell_p^4$ per Planck four-cell through the
corrugation and $d^2/(d+1)$ through the leaf's measure. Both are proved (Theorem 34j.3, §69), so the identity is.

### §71.1 On one leaf the native measure is conformally invariant [E4]
- [E4] **The native measure is blind to the leaf's conformal group.** The one-leaf marginal (§66.3)
  is the four-dimensional Green function on the leaf, $1/(4\pi^2\sigma\lvert x - y\rvert^2)$, and a
  Möbius map of $E^4$ that keeps the leaf scales chordal distances as
  $\lvert\phi x - \phi y\rvert^2 = \Omega(x)\Omega(y)\lvert x - y\rvert^2$. The corrugation is a normal length, so it
  carries weight one, and with it the unwalled measure is exactly invariant: its information
  metric on the conformal family is zero (P4). This is Branson's covariance of $\sqrt{D_0}$ (§66.3),
  and it is the $E^4$ side of Proposition 4a.2c's "correlators come back invariant".
- [E4] **Information along a group orbit does not see $\sigma$.** For $C \to UCU^{\mathsf T}$ the Fisher
  metric $\tfrac12\mathrm{Tr}(C^{-1}\partial C)^2$ is unchanged by $C \to C/\sigma$. With the wall as a regulator,
  the divergence along a conformal map of the leaf is the same at $\sigma = 1$ and $\sigma = 9/4$; as the
  regulator is removed it tends to the coincident-point term alone, $\tfrac12\sum(\Omega^{-2} - 1 + 2\ln\Omega)$
  (P5). Only the wall carries information along the leaf's conformal maps, and it carries no $\sigma$. (In $E^4$
  these are conformal maps; boosts come after OS.)
- [E4/OS] **$\sigma$ depends on the wall's shape (§62); the conformal coefficient does not.** Route 2
  gives $\sigma G^2 = \tfrac92M_1/M_0^2$ with $M_p = \int u^p\varphi(u)\,du$ and $u = \lambda/(\Lambda a)^2$:
  $9/4$ for the step, $9/2$ for the Gaussian, $\tfrac92(\alpha+1)/(\alpha+2)$ for $(1-u)^\alpha$ (P2). The
  conformal Fisher coefficient $d^2/(d+1)$ belongs to the leaf's volume measure under its own
  conformal maps, with no wall in it.

So on one leaf the measure does what $E^4$ says it should: it is conformally invariant. The
information is in the corrugation changing between leaves, whose precision is $\sigma$, and that is
§71.4.

### §71.2 The step is the tension's minimum
[E4/OS] A wall's weight lies between 0 and 1: a mode is kept, suppressed or dropped, never counted
twice. For such weights $M_1 \ge M_0^2/2$, with equality only for the step. This is the bathtub
principle: at a fixed number of modes the energy moment is least when the modes kept are the lowest.
Hence
$$\sigma\,\ell_p^4 \;\ge\; \tfrac94, \qquad \text{with equality only for the step}$$
(P2, with 300 random admissible walls). The hard wall the ceiling forces (§62, Remark 5.5) is the
one wall that makes the tension as small as it can be, and Theorem 34j.3's 9/4 is that minimum. The
step is the minimiser in every dimension, by the same argument with the weight $u^{(d-3)/2}$.

### §71.3 The minimum is the conformal Fisher coefficient, in $E^4$ only
- [E4] **Route 2 in every dimension** (P1). On the $S^d$ stack the tension rung is
  $c_0 = M_{(d-1)/2}/\big(2(d-1)!\,S_d\big)$, the Einstein–Hilbert rung is
  $c_2 = M_{(d-3)/2}(2d-3)(d+1)/\big(24d(d-1)!\,S_d\big)$, and the ceiling saturates at $\sigma = c_0\Lambda^{d+1}$
  for every wall and every $d$: canon's "the cosmological rung's coefficient equals $\sigma$",
  generalised. At $d = 3$ with the step these are $1/16\pi^2$ and $1/24\pi^2$.
- **In Planck units, with the step, $\sigma$ is rational only at $d = 3$**, under either
  normalisation of $G$ ($8\pi G$, or Gauss's $S_{d-1}G$), and there it is 9/4 (P3). Elsewhere a $\pi$ or a
  surd survives: $128/3\pi$ at $d = 2$, $20\sqrt{105}/147$ at $d = 5$.
- **$d^2/(d+1) = (d/2)^2$ only at $d = 3$** (P3).

So $\sigma\ell_p^4 = d^2/(d+1)$ is an $E^4$ identity on both sides. Only in $E^4$ does the tension have a
rational Planck value, and only there is the conformal coefficient a perfect square, $(3/2)^2$.

### §71.4 The identity: one tilt of the leaf, its information read two ways
- [E4] **Through the corrugation.** The $\ell = 1$ tilt $\delta n = a\beta x_4$ is the normal part of the
  conformal maps that, after OS, are de Sitter's boosts (Proposition 4a.2c). It is a mean shift of the
  native measure, with Fisher
  information $\sigma S_da^{d+1}$: $\sigma$ times the four-volume per unit advance, in every dimension (P6).
- [E4] **Through the leaf's measure.** The tilted leaf, read along the advance, has density
  $1 + d\beta x_4$ to first order. That is the conformal dilation's score, so its Fisher information is
  $d^2\langle x_4^2\rangle = d^2/(d+1)$ (P6). Both scores are the first variation of the volume, $K\,\delta n$ with
  $K = d/a$ (Proposition 4b.6's $Ka = 3$).
- **So the tilt's information is the same both ways: per Planck four-cell through the corrugation,
  $\sigma\ell_p^4 = 9/4$, and through the leaf's measure, $d^2/(d+1) = 9/4$.** One leaf, one measure, one
  normal at each point, one displacement: Theorem 34j.3 proves the first, §69 the second. It holds
  only with the step and only in $E^4$ (§71.2–§71.3), an exclusion and so a prediction.
- [OS] The corrugation changing between leaves is what reconstruction turns into motion; the tilt
  becomes de Sitter's boost (Proposition 4a.2c).

### §71.5 What it gives
- **A second route to $\sigma$.** Read from the measure's side, the identity fixes $\sigma$ in Planck units
  by information alone. It selects the step without Condition 18.1 (the bathtub equality) and, with the
  ceiling, gives $G\Lambda^2 = 6\pi$: a second route to Theorem 34j.3's number.

---

## §55. One object, many jobs: the coherence register
Each line below is a known result, reached from an object KS
already had for something else, without adjustment. The register is also the cross-check: a
change to any object has to be checked against every line it carries.

| object | the jobs it does (canon, or this Part) |
|---|---|
| **the rotation in the plane of the advance** (§46) | the mass shell (§2); the lapse (Remark 28.4, Proposition 25.7); every horizon: Flamm, the slope wall, the ceiling ball, de Sitter's static horizon (§46); the Lorentzian minus sign ($i^2$); the Wick rotation $\tau = it$; observer equivalence and static-patch complementarity; the reversed Killing time past a bifurcation surface; $r$ timelike inside a black hole; the critical line as unit-length turning (§54.1); Lee–Yang zeros at purely perpendicular field (§54.6); the four-speed budget continued to the rapidity, with $\gamma$, Einstein's addition and one light cone (Proposition 2.1a); every stationary temperature as one over a circumference: Unruh, Gibbons–Hawking, Deser–Levin, the hovering observer (§46); every mass carried by the turn, as Liouville's wall (Propositions 4a.2e–f); CPT as $-I_4$ (§107); a round ball's modular flow (§41); the neutrino oscillation phase (§109.1) |
| **one orientation** (Proposition 38.3) | the OS semigroup; the forward fermion projector; the Gauss branch; the odd rungs; the Steiner arrow. So: unitarity, handedness, the branch, the sign of entropy, the arrow of time |
| **the reflection** | OS (§4); chirality conjugation, $\gamma_4P_L\gamma_4 = P_R$ (Proposition 4b.1); the branch $\mathbb Z_2$ (Remark 4b.3a); $A^+ \leftrightarrow A^-$ (Proposition 38.3); de Sitter's time reflection about its throat (Proposition 4a.2c); $s \leftrightarrow 1-s$ (Proposition 44.1); Riemann's theta inversion through the cutoff leaf (§54.4); Riemann's integral as one side plus its mirror (§54.6); Liouville's reflection $\alpha \to Q - \alpha$ (§54.7); Weil's involution (§54.8), the turned partner of reflection positivity; Bunch–Davies as the measure's only vacuum (Proposition 4a.2); site reflection on the Hurwitz lattice (§74.3) |
| **one wall** (Condition 18.1, §34j) | $G = 6\pi/\Lambda^2$; $\sigma = 9/4$; the $31/240$ Casimir term, proved (§51); the ceiling; Ceiling–Flamm; the gauge bosons leave $G$ alone (§49); every configuration smooth, no Nash–Kuiper (Remark 17.5a); the caps on every field (Proposition 40.3); the instanton floor (Proposition 40.4); as a step, the end of evaporation at $-\zeta(-1)$ (§62); counting the modes under it gives $G$ (Remark 34j.11); for interacting fields the Hurwitz lattice, with no anisotropic operator through mass dimension 6 (§109.4); the wall's vacuum energy and Veltman's combination (§97); horizon shear freezing at one nat (§105.4); 't Hooft's brick wall at $\Lambda/2\pi$ (Proposition 41.5); an accelerated detector's finite excitation (Remark 4.3a) |
| **$\sigma$** | the stress $-\sigma g_{ab}$, $w = -1$ (§5), the baseline that does not gravitate, its sweep a boundary term in the history (Proposition 34k.7); gravity as matter denting the leaf against it, $G = 3/2\sqrt\sigma$ (Remark 34k.8); the corrugation stiffness; the zero-point energy; the ceiling as the reality condition of the continued tension (Remark 5.5); the density cap $\rho < \sigma$ (Proposition 40.3); $9/4$ as the leaf's conformal Fisher coefficient, the $d = 3$ rung of the tripod's ladder (§69.3, §71) |
| **the cutoff leaf $a = 1/\Lambda$** | the measure's wall; the horizon condition (Paper IV); a ceiling-density ball already a horizon, the leaf turned edge-on around it; the Hubble radius of a ceiling-density source (Remark 34j.10); no finite-time singular flow carried by a leaf (Proposition 40.3); the leaf of Riemann's theta inversion (§54.4) |
| **$\ell = 1$** | Obata's diffeomorphism, GR's gauge mode; restacking; de Sitter's four boosts (Proposition 4a.2c); the tie's zero (§24.8); the missing mass and density dipoles (`test_271`); the bounce (`test_265`); Theorem E's canal drift, its amplitude free (§24, §90); Szekeres's whole angular budget (Corollary 21.5); the harmonic mass cannot source on a closed leaf, as $\ell = 0$ is for charge (Remark 40.2a); moving between observers' patches (§46); the ideal of BMS and the zero of Bondi's memory operator (§106) |
| **the Flamm leaf** | the horizon; the surface gravity (Proposition 30.1); ER=EPR as one leaf with two sheets (Proposition 41.1); the throat as the only closed minimal surface; the Page curve, turning at $\sqrt{\beta/(1+\beta)}\,M_0$ (Proposition 41.3); with a lump on the round leaf, GR's static radius in Kottler (Remark 28.4); least slip as Hamilton's principle, $\Phi_N = -\tfrac12\lvert\nabla w\rvert^2$ (Remark 25.8); Penrose on the closed leaf (§105.2); Wald's charge $TS = M/2$ (§105.3); no echoes (§105.5) |
| **Gauss and Codazzi** | realizability; chiral flatness of $A^\pm$ (Theorem 38.1); the scalar/tensor divide (Paper VI); the Standard Model fibre algebra (§40.6); generalized Killing spinors (Bär–Gauduchon–Moroianu, Remark 38.4); the coset parallel with the Higgs vacuum manifold (§48); Bianchi IX excluded by algebra alone (Theorem 15.1(a′)); one parallel spinor (§93.1); TT-ellipticity wherever $R \ge 0$ (§88.2); the rotation curve reading the static leaf (§39.4); the Gauss map as a Skyrme field (Remark 34g.7); the Kerr leaf's $\det\mathbb M < 0$ (Theorem 32.4a); $(df\otimes df)^{TT} = 0$ as a Codazzi condition (§100) |
| **the Steiner ladder** | gravity's terms as rungs (§34); only the even rungs in the measure (§34a); the four thermodynamic quantities and $E - TS - F = 0$ (§34f); the round leaf from Alexandrov–Fenchel equality (§34g); the arrow, $dW_k/da \ge 0$ (§34h); Alexandrov–Fenchel as the Hodge index theorem, the form of Weil's positivity on the stack (§54.8, §69.5, ledger row 53); the flat ambient forced (§94); Alexandrov–Fenchel as the Steiner quartic's Newton inequalities (Remark 34g.6); the deficits at every amplitude and Noether's two theorems (§104); the collapse's ladder (Proposition 29.4) |
| **the corrugation as one field** | $G$ (Route 2); both tensor polarizations (Remark 34j.8); the area law as entanglement, $S = A/4G$ (§34l, Proposition 41.2); the stretch quantum, massless because the tension is the zero-point energy (Remark 34k.4); Weinberg–Witten not applicable, Lorentz invariance being reconstructed below the wall (§109.4); corrugations at exactly $c$ (Remark 34j.7); Riemann's $\zeta$ in its spectrum (Proposition 44.2); the only radiation, two helicity-2 modes, with the quadrupole formula and the binary pulsars (§84); counting its modes gives $G$ (Remark 34j.11); one normal field with the lift, at second order (§34ca); evaporation's gravitational channel, which with the photons sets the Page turnover (Proposition 41.3); the induced action to Einstein's equations (Theorem 34k.10); BMV with no graviton pole (§108); memory and ringdown (§106) |
| **the lift** | Newton (Proposition 42.1); the gravitoelectric potential, the clock rate after OS (§42.4); the Liouville field (§42.1); Diósi–Penrose's energy as the Dirichlet energy of two lifts (§43.3); the field conjugate to $s$ (§54.7); the comoving curvature perturbation and $\delta N$ (§63); the dents' energy $E - 2TS$ (§104); spectral dimension 2 (§96); its Lévy measure, with the trivial zeros as the curvature shift (§54.10) |
| **the slip** | the gravitomagnetic potential, the velocity after OS (§42.4); the vorticity of the congruence (§42.4); the wavefunction's phase, $u_\flat = -dS$ (Theorem 43.1); frame dragging is half its curl, and it is constrained, so it never radiates (§84); a homogeneous Hopf slip has no leaf (§40a.8); around a star, the drift reading $Q - Q_{\rm Kerr}$ (Theorem 33.2) |
| **the node map's Jacobian** | the quantum pressure (Fisher information); the Fermi pressure and Pauli exclusion; Das–Jevicki's cubic term; Thomas–Fermi on the leaf (Theorem 42.2); with the crossing density, Schrödinger, Born and Madelung (Theorem 43.1); the node as the particle, forced by no signalling (§108.3); the conditional wavefunction (§43.3); Tsirelson's bound (§108) |
| **the closed leaf** | no net charge (Remark 40.2a); no monopoles, no NUT charge (Proposition 40.2); the gauge gap $2/a$ (Proposition 40.1); the dent law as GR's closed-FRW operator (Remark 31.3); the quantum Jeans threshold (`test_298`); one spin structure (§53); the charge sum $N_cy_Q + y_L = 0$ (§95); the closed window on $\sum m_\nu$ (§110); Weinberg's soft factor finite (§106); simple connectivity as causality (§75) |
| **de Sitter's weight and its reflection leaf** | Euclidean de Sitter as $S^4$ with the leaf as its equator (Proposition 4a.2c); Yang–Mills on the stack as Yang–Mills on $S^4$ (§40.1); the inflaton's home, the Pöschl–Teller well (Proposition 4a.2d); the static horizon at $\chi = \pi/2$ (§46); the scalar side of $G$'s field content (§50); Bunch–Davies the only vacuum (Proposition 4a.2); the inflaton's positivity with a mass (Proposition 4a.2g); the observed cosmological term, $\Lambda_{\rm obs} = 3/\ell^2$ (§70.1, Theorem 34k.10) |
| **$\zeta(-3)$** | the leaf's Casimir energy (Remark 34j.9); the $c = 1$ string's genus-two coefficient (§42.2); the leaf's spectral zeta function (Proposition 44.2); the Stefan–Boltzmann $\zeta(4)$ through the functional equation (Proposition 44.2) |
| **mass as reach along the advance** (§47) | $u_w = m/E$; Proposition 4b.2's $m\gamma_4$; $\Phi_N$ from the lift's slope (in vacuum; inside matter the tilt times the focusing by $\rho + p$, Newton's inner mass plus outer shells, §82–§83); massless means invisible to the advance (Corollary 2.5); Liouville's wall $\mu^2e^{2u}$ in the turn (Proposition 4a.2e); the neutrino oscillation phase (§109.1) |
| **the 4D 2-form's scale blindness** | the photon has no clock (Corollary 2.5); its two helicities are the leaf's two $SU(2)$s (`test_300`); its multiplicity is twice the leaf's slope eigenvalue, so it leaves $G$ alone (§49); Maxwell on the advancing leaf, electricity turning under OS and magnetism not (§40a); QED on the walled leaf (§109.2–109.3) |

**Names reached**, each as a known result from these objects:
- **Numbers:** Riemann, Weil, Landau, Lee–Yang, Lagarias, Pólya, de Bruijn–Newman, Rodgers–Tao,
  Connes, Berry–Keating, Hilbert–Pólya, Montgomery–Dyson (a remark), Euler–Maclaurin, Ramanujan,
  Jacobi.
- **Gravity and cosmology:** Einstein, Schwarzschild, Flamm, Kruskal, Kottler, Friedmann, de Sitter,
  Gibbons–Hawking, Hartle–Hawking, Allen, Starobinsky, Raychaudhuri, Kelvin, Ehlers, Obata, Milnor,
  Bianchi, Szekeres, Brown–York, Bondi, Christodoulou, Hartle–Thorne, Oppenheimer–Snyder, Laugwitz,
  Bunch–Davies, Wald, Komar.
- **Induced gravity and horizons:** Sakharov, Jacobson, Susskind–Uglum, Kabat, Weinberg–Witten,
  Einstein–Rosen, Maldacena–Susskind, Page, Chamseddine–Connes, Unruh, Deser–Levin, Casini–Huerta–Myers.
- **Fields:** Osterwalder–Schrader, Coleman (the $O(4)$ bounce: a nucleated $S^3$ in Euclidean
  space that grows after continuation, Theorem 3.1's nucleation route; and Coleman–Mandula),
  Yang–Mills, Maxwell, Proca, BPST, Chern–Simons, Vafa–Witten, Kobayashi–Maskawa, Jarlskog,
  Nesti–Percacci, Ashtekar, Bär–Gauduchon–Moroianu, Kaluza–Klein (the shape of §42.4's stack metric),
  Pöschl–Teller, Paneitz, Riegert, Hurwitz, Celmaster, Wilson, Veltman, Jost, Skyrme, Faddeev.
- **Liouville and the wavefunction:** Liouville, Zamolodchikov, Das–Jevicki, Jevicki–Sakita,
  Schrödinger, Madelung, Born, Hamilton–Jacobi, Fisher, Thomas–Fermi, Pauli, Diósi–Penrose,
  Schrödinger–Newton, Dürr–Goldstein–Zanghì, Gisin–Polchinski, Tsirelson, Bose–Marletto–Vedral.
- **Geometry:** Steiner, Hadwiger, Alexandrov–Fenchel, Khovanskii–Teissier, Hodge, Minkowski,
  Gauss, Codazzi, Frobenius, Heron, Nash–Kuiper, Conti–De Lellis–Székelyhidi, Stefan–Boltzmann, Ferus, Rivertz,
  Lawn–Roth.

**The pattern, stated plainly.** Five or six objects — one rotation, one orientation, one
reflection, one wall, one ladder, $\ell = 1$ — carry gravity, the arrow of time, horizons,
chirality, ER=EPR, the Page curve, the Casimir term, the wavefunction, and every part of Riemann's
explicit formula. A theory built by fitting needs a new part for each new job; this one keeps
reaching back for parts it already has, and none of them was adjusted to do the new job. That coherence across
separate areas is the evidence §37 says it is.

---

## §61. The octality matrix: thirty-seven objects in thirteen fields — Holds
*The matrix is §55's register laid out by field: reading across a row gives one object of the stack in the language
of thirteen fields that are kept separate outside KS. Every reading in a cell is an established result of that field.*

**How to read it.** A filled cell cites a canon or tested result. **(lead)** marks a reading not yet tested. **→**
marks a cross-reference: the reading lives in the rows named and is not counted twice. **(target, RH)** marks the
three cells whose reading is KS's route to the zeros' heights as nodes (ledger row 54). **—** marks a cell with no reading. Each blank is a place
where the object ought to have a reading in that field. The matrix is printed in two spreads, fields 1–8 and then
fields 9–13. Rows 1–30 carry a reading in every cell of the first; the cells of rows 31–37 without one are listed in
§87.6, and the second spread's fifteen below it.

| object | 1. $E^4$ geometry | 2. GR, cosmology, GEM | 3. QFT, gauge | 4. de Broglie–Bohm | 5. Liouville, strings, log-gas | 6. thermodynamics, stat. mech. | 7. Shannon, Fisher | 8. number theory |
|---|---|---|---|---|---|---|---|---|
| **1. the plane of the advance** (§2, §46) | the real plane of my normal and a leaf direction; $i$ is the quarter turn; leaves crossing at angle $\theta$ continue to nested leaves at advance $\Delta\sigma$ by $\theta = i\,\Delta\sigma$ (§77.6(b)) | lapse: the tilt $\cos\theta = \sqrt f$ times the focusing of radial light, which is 1 in vacuum (§83); the mass shell: the tilt continues to the rapidity, $\alpha = -i\eta$, giving $\gamma$, $u\cdot u = -1$, Einstein's addition and one light cone, the complex null cone of the one metric, so $c$ is units and universal (Prop 2.1a; `test_658`); every horizon at $\theta = 90°$, a relative angle (row 25); the reversed far side | $\tau = it$; $i^2 = -1$; unitarity; mass as reach along the advance (§47); Jost's complex boost of rapidity $i\pi$ is a real rotation by $\pi$ in this plane (row 23; `test_307` P3); in the turn every mass is Liouville's wall $\mu^2e^{2u}$ on the leaf, so the generator is advance-independent for every mass (Props 4a.2e–f; `test_652`); the neutrino oscillation phase is the advance's share of the budget, $-m\tau + Et = pL$ (§109.1; `test_3027`) | [OS] the leaf's history along the advance is Bohm's foliation (§59) | Liouville's normalizable states $\alpha = Q/2 + iP$: pure turning in the same plane (§54.7) | the Lee–Yang circle: ferromagnetic couplings put the zeros at imaginary field (§54.6; `test_305` P7); every stationary temperature is one over the circumference of the observer's Euclidean circle: Unruh's in flat $E^4$, Gibbons–Hawking's great circle, Deser–Levin's small circle, $T = \sqrt{T_U^2 + T_{GH}^2}$ (§46; `test_3021` P1, P3) | [OS] the quarter turn takes heat flow, which raises Shannon entropy (de Bruijn, §58.1), to Schrödinger evolution, which is unitary | the critical line, $s - \tfrac12 = i\gamma$: pure turning, no stretch (§54.1) |
| **2. one orientation, one reflection** (§4, Prop 38.3, Prop 44.1) | $n \to -n$, $K \to -K$; inversion $a \mapsto \ell^2/a$ | [OS] de Sitter's time reflection about its throat (Prop 4a.2c); Flamm's two sheets, $Z \to -Z$ (§41.4); Bunch–Davies is the measure's only vacuum: the covariance is the unique inverse of $-\Delta + M^2$ on the round $S^4$, and every $\alpha$-vacuum carries a second source at the antipode (Prop 4a.2; `test_670`) | the OS reflection $\Theta$ (row 22); $\gamma_4P_L\gamma_4 = P_R$; $A^+ \leftrightarrow A^-$; one $\mathbb Z_2$ for the branch and the chirality (Remark 4b.3a); the Higgs mass enters as $\gamma^nM$, the chirality-swapping term (§66) | crossings in one direction only: the advance has one orientation | Liouville's reflection $\alpha \to Q - \alpha$ (a parallel, §54.7) | the Steiner arrow $dW_k/da \ge 0$; the signs of the odd rungs (§§34f–h) | the heat semigroup runs one way, with entropy rising along it (§58.1), as the OS semigroup is positive only forward (Theorem 4b.3); the advance's own transfer of a normalised density is Poisson's, $e^{-u(\sqrt{D_0}-1)}$, the four-ball's harmonic measure, along which Shannon entropy rises exactly (§78.3) | $s \leftrightarrow 1 - s$; theta inversion; Weil's $g * \Theta g$ (§54.8) |
| **3. the wall** (Condition 18.1, §34j; $a = 1/\Lambda$) | $\lvert\nabla f\rvert < 1$; every configuration smooth (`test_301`); below $\Lambda a = \sqrt8$ only $E^4$'s dilation and translations fit under it, so the first leaves are round (row 24) | $G = 6\pi/\Lambda^2$ and $\sigma = 9/4$ for the step (§62); Ceiling–Flamm (Remark 34j.10); a firewall at the ceiling density would turn the leaf edge-on outside itself (row 25); horizon shear freezes at the wall, $\ell(\ell + 1) \le 6S$, so the quadrupole freezes at one nat (§105.4; `test_3028`) | reflection-positive cutoff (Remark 34j.7); the photon's $2\lambda_m$, no Einstein–Hilbert term (§49); the caps (Prop 40.3); for interacting fields the wall is the Hurwitz lattice at $1/\Lambda$ ($D_4$, $W(F_4)$): no anisotropic operator through mass dimension 6 (its lowest anisotropic invariant is totally symmetric of rank 6, entering first at mass dimension 8), the first Lorentz violation at $O((E/\Lambda)^4)$, gauge fields and scalars reflection positive by site reflection (§109.4, §74; `test_656`); a sharp cut gives the photon a mass of order $e\Lambda$, so QED takes the lattice too (§109.2); the wall's vacuum energy sees hosted masses through $\mathrm{Str}\,M^2$ and $\mathrm{Str}\,M^4$, Veltman's combination $-0.152$ there, and the Higgs quartic there is measured, $-0.0099 \pm 0.0036$ (§97; `test_636`, `test_665`); an accelerated detector clicks at Unruh's rate while its modes stay under the wall, so its total excitation is finite (Remark 4.3a; `test_3021` P7) | no pointwise cap: near a simple node $\lvert\mathbf v\rvert = \hbar/mr$ for any smooth $\psi$; the wall keeps $\psi$ smooth and caps circulation on great circles at $N - 1$ (8.4) (§67; `test_310` P9) | [OS] continued, the tension is $\sigma\sqrt{1 - \lvert\nabla f\rvert^2}$: a spacelike brane's area and Born–Infeld's electrostatic Lagrangian, real only below the wall, so Condition 18.1 is Born–Infeld's maximal field (Remark 5.5) *(§42.1's Liouville wall is the tension's volume term, row 15)* | the step is the maximum-entropy weighting under the hard bound (§62); the gravitational configuration space starts at dimension zero (row 24); the local temperature one cutoff length from every horizon is $\Lambda/2\pi$, 't Hooft's brick wall (Proposition 41.5; `test_3033` P6) | smooth and discrete at once (§58.4); the step as Shannon's maximum under a bound (§62) | with the step, the end of evaporation sits at $-\zeta(-1)$ (row 13, §62) |
| **4. the lift** $\zeta = \delta\ln a$ (§42.1, §42.4, §63) | the leaf's conformal factor $e^{2(\sigma+\zeta)}$; the radial dent; the leaf's one normal field is the lift at first order and the corrugation at second, and at fixed four-volume its second variation is the dent operator (§34ca; `test_662`) | Newton near each node (Prop 42.1); the gravitoelectric potential (§42.4); **the comoving curvature perturbation $\mathcal R$: the dent law is $\delta^{(3)}R = -(4/a^2)(\nabla^2 + 3K)\mathcal R$, and the lift is $\delta N$ (§63)**; the microwave sky's $\mathcal R \approx 4.6\times10^{-5}$ is a lift pattern (§64.1); inside matter too, where the Flamm tilt is the inner mass's potential and the outer shells add the rest (§82, §83) | [OS] the inflaton's fluctuation written on the leaf by $\delta N$, $\mathcal R = -H\,\delta\phi/\dot\phi$: the inflaton is the source and the lift the carrier (§63, §64.1) | the collective field of the node density; Bohm's $(\rho, S)$ tied to it through $\rho$ (§59) | the Liouville field (§42.1); Das–Jevicki's collective field (§42.3) | $\ln a$ is conjugate to $s$: $\xi'/\xi = \langle\ln a\rangle$ (§54.6) | a continuous field that encodes discrete node positions; a lift $\varepsilon f$ is read through the native measure with Fisher information $\tfrac23n^2$ per level, $\tfrac23$ per shape mode (§69; `test_311` P2); across the band, levels two apart add $\tfrac43(n+1)^2$ to the joint information, $I_N = \tfrac23\sum n^2 + \tfrac43\sum(n+1)^2$ (§78; `test_314` P7) | $a^s$ as exponentials of the lift on $\mathrm{Re}\,s = \tfrac12$ (§54.7); the counterterm $P(w)$ as the lift's response (Proposition 44.4) |
| **5. the nodes and the Jacobian** (§42.3, Thm 42.2, Thm 43.1) | worldline crossings, $\dim\Gamma + \dim\Sigma - 4 = 0$ | the source $\delta\rho$ of the closed-leaf Gauss law (row 28); the quantum Jeans threshold: with GR's local gravity the $\ell = 2$ mode is stable for $\rho_0 < 4\hbar^2/\pi Gm^2a^4$ (`test_298` P4) | $\psi = \sqrt\rho\,e^{iS}$; Pauli exclusion, with Fermi statistics fixed by forward positivity (row 23); Thomas–Fermi $\rho^{5/3}$; Thomas–Fermi on the leaf exact to $25/12K^2$, with the curvature correction $-\tfrac5{48}\int R\rho$ (§42.3; `test_609` P8) | the bundle's worldlines are Bohm's trajectories and the node moves along one; $Q$ is the Jacobian (§59); the node is the particle, forced by no signalling: a gravitating, collapsing bundle would signal by $\tfrac14(F_L - F_R)^2$ (§108.3); a measurement's outcome is the conditional wavefunction given the leaf's one configuration, with no rate and no noise (§43.3; `test_655`) | the $c = 1$ string's free fermions; Das–Jevicki's $\rho^3$ (Theorem 42.2) | quantum and Fermi pressure as Jacobians of the measure | $J = dH/dt$ (de Bruijn); Cramér–Rao gives Heisenberg (§58.1–2); several nodes: Fisher superadditivity on $(\Sigma^3)^N$, and Tsirelson's bound (§108; `test_3023`) | (target, RH) the Vandermonde at $\beta = 2$: Montgomery–Dyson, if the zeros' heights are the nodes (§58.6) |
| **6. Frobenius and the slip** $\mathbf A$ (§§7–9, Remark 25.8, §42.4) | $u_\flat \wedge du_\flat = 0$ with $u_\flat = -dS$; the tangential shift; a homogeneous Hopf slip $A = \Omega\alpha$ makes the leaf Berger with $\lambda^2 = 1 + \Omega^2$, realizable only at $\Omega = 0$, so no leaf carries it, as none rotates rigidly (§40a.8; Corollary 7.3) | $\omega = 0$ for dust and radiation (§53); $\mathbf B = \nabla\times\mathbf A$, the vorticity; least slip as Hamilton's principle; the microwave dipole, $\lvert\dot V\rvert < \dot a$ (Remark 25.8); $\lvert\dot V\rvert < \dot a$ is the timelike condition in the space of leaves (§77.6(b)), and concentric placement is also where two leaves share the least information (row 35); the three are one principle, the native measure's conformal invariance (§80); around a star the free-fall drift reads $Q - Q_{\rm Kerr}$, and in Kerr there is none (Theorem 33.2; `test_619`, `test_621`) | $\pi_1(S^3) = 0$: no Aharonov–Bohm phases; no NUT charge (Prop 40.2); the homogeneous slip's helicity is $\int A\wedge dA = 4\pi^2\Omega^2$ (`test_3025` P7); (lead) an inhomogeneous slip's helicity as a quantized Chern–Simons level (row 72) | the guidance velocity $\mathbf v = \nabla S/m$, and continuity (§59) | the velocity potential conjugate to the collective field, Das–Jevicki's $\tfrac12\rho(\partial\Pi)^2$ (§42.3) | rigid rotations never decay (§45.1) | the phase part of the momentum: $\lvert\nabla\psi\rvert^2 = \rho\lvert\nabla S\rvert^2 + \lvert\nabla\rho\rvert^2/4\rho$ (Theorem 43.1) | least slip keeps the reflection exact (§44.5) |
| **7. the Paneitz kernel and the well** (Prop 4a.2d, §50, §58.6) | $D(D+2)$ is the Paneitz operator; the depth-2 Pöschl–Teller well on the reflection leaf; on one leaf its covariance is $(A_P/4)P_3^{-1}$ with $P_3 = \sqrt{D_0}(D_0 - 1)$, Branson's order-three operator (§78.1); on TT tensors $P_3/\sqrt2$ is the realizability obstruction's singular value (31.8) and $-P_1P_3/16$ is $J$'s Hessian (36.8) (§79); the lift's fourth-order kernel has spectral dimension 2 at short scales, the 2 of the triangulations and asymptotic safety (§96; `test_635`) | the inflaton's home, $n_s - 1 = 2(1-s)$ (§45.3): the observed tilt is written through it (§64.1); a minimal scalar's Einstein–Hilbert-shaped term (§50); the observed cosmological term is this well, $\Lambda_{\rm obs} = 3/\ell^2$ with coefficient one and $w = -1$, the tension not gravitating (§70.1, Theorem 34k.10; `test_669` P3) | Riegert's anomaly action; $G_{\min} = G_{\rm conf} + 2G_P$; with de Sitter's weight the covariance is Bunch–Davies for every $m^2 + 12\xi > 0$ (Props 4a.2, 4a.2g; `test_670`) | the Paneitz lift pushed through the Gauss map: $C_{\rho,n} = A_Pc^2(n^2-4)^2/4n(n^2-1)$; $\delta E_F/\delta\rho = Q$, so $C_{Q,n} \propto (n^2-1)(n^2-4)^2/n$; the amplitude is the primordial one, $A_P = 8\pi^2A_s = 1.7\times10^{-7}$ (§45.3, §63) (§66, §67; `test_309` P1) | the four-dimensional Coulomb gas; Dyson's circular log-gas on a great circle (§58.6); $P_3$'s critical Liouville equation, $P_3\omega + 2 = 2e^{3\omega}$, is solved by the log of the leaf's conformal family (Beckner–Onofri; row 12, §78.2) | the leaf is Haldane's monopole bundle: its holomorphic level-$n$ harmonics are the lowest Landau level on the Hopf base, and filling it gives the $\beta = 2$ plasma, $\lvert u_iv_j - u_jv_i\rvert^2 = (1 - n_i\cdot n_j)/2$; the field is the vorticity of a Clifford rotation, curl $\xi = 2\xi$ (§67; `test_310` P4) | on a great circle the Paneitz energy is minus Voiculescu's free entropy of a unitary, $\iint\ln\lvert e^{is} - e^{it}\rvert$, zero (maximal) for the uniform measure (§67; `test_310` P5) | (target, RH) a log kernel among the zeros' heights, if they are nodes (§58.6) |
| **8. ignitions minus the continuum** (Remark 34j.9, Prop 44.3, §54.2–3) | harmonics igniting at $\Lambda a_n = n$, steps $\ln n$ | the $R^2$ rung's $1/(8a)$ lives below the lowest mode (§51) | the conformal zero-point sum, $\tfrac12\sum n^3 \to \zeta(-3)/2a$; $31/(240a)$ by Euler–Maclaurin (§51, row 27); it is the vacuum energy of the advance's oscillators $d\Gamma(\sqrt{D_0})$ (§78.3) | a band-limited $\psi$ winds at most $N - 1$ times on a great circle; there is no general nodal or loop bound: six hyperplanes give 52 nodal domains at degree six on $S^3$ (§65; `test_308` P10) | the $c = 1$ genus-two coefficient, $-1/240 = B_4/8$ (§42.2) | Stefan–Boltzmann's $\zeta(4)$ through the functional equation (Proposition 44.2); the information two leaves share is $\tfrac12\ln Z(2u)$ of those oscillators, and without the wall it is Stefan–Boltzmann's $\pi^4/720u^3$ at small separation (§78.3; `test_314` P4); with the full field the expansion stops after it, at $-\zeta(3)/8\pi^2 + u/240$ (35.8, §86) | each ignition adds $n^2$ degrees of freedom; the count to the wall is $\approx(\Lambda a)^3/3$ (§58.4) | $\zeta(w)$ as the discrete sum minus its continuum (§54.2); the zeros' Bragg peaks at $\ln p^m$: Dyson's quasicrystal (§54.3, §58.7); the lift's second variation is the pairs and the ignitions minus the continuum, a positive Lévy measure, and the trivial zeros' term is Proposition 44.3's curvature offset (§54.10; `test_663`) |
| **9. the Steiner ladder** (§34) | quermassintegrals; $dW_k/da = (k+1)W_{k+1}$; Alexandrov–Fenchel, equality at the round leaf (§34g); in support form $W_k = \int\sigma_{3-k}(\nabla^2h + h\gamma)\,d\Omega$ (row 33); only in $E^4$ is the advance a change of scale, the leaves similar, so the flat ambient is forced (§94; `test_633`); Alexandrov–Fenchel is the Steiner quartic's Newton inequalities, all equalities at the round leaf's fourfold zero (Remark 34g.6; `test_661`) | gravity's terms as rungs (§34); the round leaf selected (§34g); positive mass and Penrose as boundary terms, with Minkowski's inequality on the throat (row 29); at every amplitude $W_2^2 - 3W_1W_3 = 6\pi^2a^2\int\zeta(B^2 - 4)\zeta$, and every rung's gradient is conserved by Noether's second theorem (§104; `test_3017`, `test_3020`); collapsing dust on the closed leaf raises every rung but $W_3$ by one common factor (Prop 29.4; `test_3033` P12) | the bulk/boundary parity grading (§34a, §34i) | $W_3$ is topological: one leaf, no Many-Worlds (Prop 43.2) | the tension rung, $\propto e^{4\sigma}$, is the Liouville wall: Liouville's cosmological term (§42.1) | $E - TS - F = 0$; the second law as monotone Hadwiger, from a start with no shape (row 24); $T = 3\int\sigma_3/(2\pi\int\sigma_2)$ (§§34f–h); along the advance $T$ falls as $1/a$ while $S$ grows as $a^2$, all heat, and a bath of evenly spaced modes cools in step: $T_{\rm bath}/T$ is a constant of the advance (§81); the first law's temperature is geometric only in the flat ambient (§94) | the entropy rung $S = \int\sigma_1dV/4G$ (§34f) *(§34l's area law is entanglement across a 2-surface, a different object)*; it is $(W_0/4G)\,dH_{\rm uniform}/d\delta$, the leaf's volume times the first variation of a uniform density's entropy (37.7) | Alexandrov–Fenchel, the Hodge index theorem, as Weil's positivity: Weil's form is the deficit of the stack's form of pairs and ignitions, Pólya's kernel the round leaf (§69.4–§69.5, ledger row 53) |
| **10. $n = 3$ and the chiral split** (§11, §39.3, §38, §40.6) | six Gauss equations for six unknowns; $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$; $F(g) = \tfrac12(F(A^+) - F(A^-))$, with one nonlinearity, so $C^{1,1/2}$ is the only threshold (§64.3 #2); the 2-form star and $\Delta^2$ are scale-free only in $D = 4$; on $\det\mathbb M > 0$ realizability is one parallel spinor of one chirality (§93.1; Lawn–Roth) | the scalar/tensor divide; $H^3$, Bianchi IX and Sol³ excluded | the real graviweak split (Remark 38.6); the $\Gamma/K$ coset parallel (§48); the photon's helicities are the two $SU(2)$s (Corollary 2.5); $\bar\theta = 0$ (Prop 40.5); one spin structure (§53); the Standard Model fibre algebra on $(\Sigma^3\subset E^4)$, its identification a lead (§40.6, row 42); triality relates one generation, its mirror and the Higgs-like vector (§98; `test_637`); one generation as $\Lambda^\bullet(\mathbb C^3_{\rm leaf}\oplus\mathbb C_{\rm advance})$, with $Q = q - p/3$ and $B - L = 1 - 2p/3$ in leaf degree $p$ and advance degree $q$, charge in thirds because the leaf has three dimensions, and charge conjugation the Hodge map $(p, q) \mapsto (3 - p, 1 - q)$ (Baez and Huerta's exterior form of the $\mathbf{16}$; its identification a lead, row 42; `test_705` F3) | in $n = 3$ the bundle's vorticity is a vector, the gravitomagnetic $\mathbf B$ (§42.4, §39.3); an irrotational bundle satisfies Frobenius at every width (Theorem 43.1) | the Paneitz operator is conformal in $D = 4$ as the Laplacian is in $D = 2$ (§58.6) | the free energy above the Einstein–Hilbert rung, equal at the round leaf (§34g); the floor $864\pi^4$ (Proposition 39.5) | the born count $(\Lambda a)^3/3$ is the three-dimensional Weyl law: volume-like because $n = 3$ (§58.4; `test_307` P2) | the leaf's conformal levels are the integers, degeneracy $n^2$, so its spectral zeta is exactly $a^{2s}\zeta(2s-2)$ (Prop 44.2) |
| **11. smooth background and corrugations** (§§17–18, §34ca, Thm 32.4) | $C^2$ graph against $C^{1,\alpha}$ corrugation (Remark 17.5a); Gauss quadratic, Codazzi linear in the weak limit (Prop 38.5); the Kerr leaf has $\det\mathbb M < 0$ at every point for $a \ne 0$, so its content is corrugation (Theorem 32.4a) | gravitational waves as corrugations, two polarisations; the Kerr leaf's $\ell = 2$ tensor content (Theorems 32.3–32.4); $r = 16\varepsilon$ from the stretch quantum (Remark 37.2); $W_2$ blind to high-frequency corrugations at every amplitude (§39.5); the induced action varied gives $G_{\mu\nu} + \Lambda_{\rm obs}g_{\mu\nu} = 8\pi G\,T_{\mu\nu}$, its curvature-squared corrections $O(R/\Lambda^2)$ and zero on every vacuum (Theorem 34k.10; `test_669`); the far leaf reads a star's whole quadrupole, $\mathbb M = Q\,\mathbb M_{\rm closed}$ at $O(1/r^5)$ (Prop 33.4); memory and ringdown are GR's, from the classical sector (§106; `test_3026`, `test_3029`) | one field induces $G$; the stretch quantum, a corrugation pair bound through the leaf's own metric, gives $r = 16\varepsilon$ (Remark 34k.4); Dyson's graviton (§58.8); BMV entanglement positive (§108; `test_3023`) | not the decoherer: the lift carries nothing away (§84.1), so a measurement's branches separate in the apparatus's configuration, and the outcome is the conditional wavefunction given the leaf's configuration (§43.3) | the transverse fluctuations of the Nambu–Goto 3-brane (row 15): $\sigma\sqrt{1 + \lvert\nabla f\rvert^2}$ to second order is the slope measure (row 20) | content with $p > 0$ averages away (Theorem 18.2); the even dressing (Prop 38.5) | the background keeps one number per corrugation, its slope: $\langle f'^2\rangle = s^2/2$ at every frequency (`test_301`) | the explicit formula is a smooth background plus corrugations: each zero adds an oscillation of size $\sqrt x/\lvert\gamma\rvert$ to the prime count, and RH is that every one grows as $\sqrt x$ (Proposition 44.4) |
| **12. $\ell = 1$** (Obata, §25a, Prop 4a.2c) | Obata's diffeomorphism, in both the conformal and the Lie parts (Theorem 13.2); the normal part of $E^4$'s four translations (`test_307` P2) | restacking; de Sitter's four boosts; the canal drift, its amplitude free (§24, §90); no mass dipole; moving between observers' patches (§46); BMS from placement: the four translations are its ideal, and Bondi's memory operator, §19's double divergence $\tfrac12\ell(\ell + 1)(\ell - 1)(\ell + 2)$, vanishes exactly at $\ell \le 1$ (§106; `test_3026`) | GR's gauge mode in closed-FRW perturbations (`test_298`) | the leaf-wide restacking is gauge and costs nothing; displacing one body costs the standard Diósi–Penrose energy (§108.4) | the Möbius chart group (§§21, 23); its chart point $(P, Q, S)$ is a point of $H^3$, and the shells' Fisher speed is $\tfrac43\lvert\vec W\rvert^2$ (row 34); it is the Lorentz group of each shell's sky, with Szekeres's $E$ a Doppler factor (34.3) | the microwave sky's dipole is the observer's velocity against the leaf, a kinematic $\ell = 1$ (Remark 25.8) | the $\ell = 1$ part projected out of $\mathcal G$ (Prop 42.1); the leaf's conformal family (its conformal maps, de Sitter's four boosts after OS) has Fisher metric $\tfrac94(ds^2 + dX^2)/s^2$, $\sigma$'s number (§69; `test_311` P3), and it is one tilt's information read two ways (§71.4); the family is the Poisson kernel of the hyperbolic ball the leaf bounds, and its Fisher metric is $\tfrac92\int u_a\sqrt{D_0}\,u_b$, the native precision's own operator (§78.2; `test_314` P2) | the $\ell = 1$ zero mode is the pole $n = 2$ of $n/(n^2-4) = \tfrac12[1/(n-2) + 1/(n+2)]$, removed exactly (`test_303` P5); the same $n = 2$ is the shared kernel of the dent, sharp-Sobolev and critical-Liouville second variations, $(n-2)(n+2)$, $2(n-2)$ and $(n-2)(n^2+2n+3)$ (§78.1); the Möbius group's dimension, ten, is the TT sector's regularized mode count (31.8, §79) |
| **13. the Flamm throat** (§28, §30, §41) | $\rho(Z) = 2M + Z^2/8M$; vertex curvature $1/4M$; the only closed minimal surface, $A'' = 4\pi$; Penrose with equality, $M = \sqrt{A/16\pi}$ (`test_307` P1); on the closed leaf $\mathcal M_a(S_h) \ge \sqrt{A_h/16\pi}\,(1 - A_h/4\pi a^2)$ for a non-overhanging region with a convex or mean-convex star-shaped throat (§105.2; `test_3024`) | surface gravity is the vertex curvature (Prop 30.1); ER=EPR, two sheets on one leaf (Prop 41.1); no firewall: $1/4M \ll \Lambda$ (row 25); no echoes: the horizon reflects nothing (§105.5; `test_3029`) | $S = A/4G$ across the throat, no Kabat term (Prop 41.2); the final burst, no remnant (Prop 41.5), hence no global symmetries and weak gravity (§64.3 #5); a round ball's modular flow is the turn about its edge (Casini–Huerta–Myers; §41; `test_3021` P6) | the bundle's worldlines run through $r = 2M$ on the infalling matter's own leaves, and the guidance field is regular there (§29, §59; §64.3 #6) | not Liouville's reflection: the sheet swap $Z \to -Z$ is a spatial isometry (the TFD, §41.4), while $\alpha \to Q - \alpha$ acts on the lift's exponents along $\ln a$ (2.5); string theory's black-hole–Liouville duality (FZZ) needs a dilaton KS does not have (§67) | $\beta = 8\pi M$; the thermofield double (§41.4); the Page turnover at $\sqrt{\beta/(1+\beta)}\,M_0$, $0.796\,M_0$ with photons, the corrugon and the stretch quantum (Prop 41.3); evaporation takes $0.335$ of GR's time (`test_654`, `test_707`); Wald's charge on the horizon is $TS = M/2$ (§105.3); horizon shear freezes at one nat, $M = 2\sqrt6\,M_{\rm end}$ (§105.4) | the burst carries the last bit (§58.5) | $M_{\rm end}/T_{\rm end} = 1/12 = -\zeta(-1)$ and $S_{\rm end} = 1/24 = -\zeta(-1)/2$, exactly, with the step (§62) |
| **14. the degenerate seam** ($\det\mathbb M = 0$; §39.1, §39.4) | rank-2 $K$, rank-1 $\mathbb M$; the Codazzi block system (Theorem 39.2); $\tilde K$ flips sign across it while $K$ stays continuous (Remark 11.4f, Corollary 39.3); $\varepsilon = 1/5$ (§39.5) | GR's static radius in Kottler (Remark 28.4); dust rulings (Prop 39.1); the rotation curve reads the static leaf, $Q = 2v^2/c^2r^2$ and $P = (v^2)'/c^2r$: convex where it rises, a funnel where it falls, rank one where it turns, so every seam is its lump's rotation-curve peak (§39.4; `test_667`) | the flat chiral connections $\Gamma \pm K$ run smoothly through the seam; the algebraic branch $\tilde K$ swaps their labels where $\det K$ changes sign; the seam is a fold of the Gauss map (§65) | a Gaussian packet's seam at $1.51122$ widths (Proposition 39.6) | the seam is where $M(r)/r$ is stationary: $\rho = \bar\rho/3 \iff (M/r)' = 0$ (§65; `test_308` P1); it is not a support edge, so there is no log-gas edge (§67) | the balance $\rho = \bar\rho/3$ between local and mean interior density (Remark 28.4) | the Gaussian seam is a nondegenerate fold of the Gauss map with positive density: the two branches tend to equal weight, so the seam carries one bit, $\ln 2$, of which-side information (§66; `test_309` P2); on the closed leaf a second fold sits at the static radius, and the whole-leaf entropy is the isolated lump's up to $28(w/a)^2$ (§67; `test_310` P8); per normal, branch entropy is at most $\ln N(\nu)$, the fold pair's $\ln 2$ (row 36) | the Gaussian seam is the one positive root of $\gamma(5/2, x^2) = \gamma(3/2, x^2)$: $x = 1.5112185\ldots$ (§65; `test_308` P1) |
| **15. the tension $\sigma$** (§5, Remark 5.5, Route 2) | one functional, $\sigma\sqrt{1 + \lvert\nabla f\rvert^2}$: the swept $E^4$ volume and the corrugation stiffness (Remark 5.5) | the stress $-\sigma g_{ab}$, $w = -1$ (§5), with $\sigma = 9/4$ fixed by the ceiling and the step; it does not gravitate: a constant in $E^4$ only rescales the kernel, and its sweep counts $E^4$ distance, a boundary term in the history (Prop 34k.7; `test_653`); gravity is matter denting the leaf against it, $G = 3/2\sqrt\sigma$ (Remark 34k.8); the observed term is the reflection leaf's well, $w = -1$ (7.2, §70.1), and DESI and DES are the live test (§64.2); a ceiling-density source's Hubble rate is $\Lambda$ (Remark 34j.10); the 122 orders as $(\Lambda a)^2/2$ (Remark 5.6); a rigid static stack reads any uniform region as de Sitter: pure restacking, no growth (§82, §83) | the zero-point energy at saturation (§34m, Route 2) | a uniform energy is a phase only, so no direct force on guidance; the tension acts through the measure and the geometry (§65) | the Liouville wall (§42.1); the functional $\sigma\int\sqrt{1 + \lvert\nabla f\rvert^2}$ is the Dirac–Nambu–Goto action of a 3-brane in $E^4$ | the volume rung of the ladder's thermodynamics (§34f) | the tension is the Fisher precision of the native measure: a four-dimensional mean shift costs $\tfrac\sigma2\int\lvert\nabla h\rvert^2d^4x$; on one leaf the precision is $2\sigma a^2\sqrt{D_0}$ per harmonic (§65, scoped in §66.6); $\sigma\ell_p^4 \ge 9/4$ over walls, equality only for the step, and the minimum is the leaf's conformal Fisher coefficient, in $E^4$ only (§71); that coefficient is the native precision operator $\sqrt{D_0}$ pulled back to the conformal family (§78.2); the resistor / conformal-Fisher ladder $d^2/(d+1)$ meets the $d$-star complete-graph tensor ladder $d^2/4$ uniquely at $d = 3$ (value $9/4$, where OpenAI's tripod rate $D_* = L - R_{\rm eff}$ gives $\omega = 9/4$; Zhou, Pokutta, Grenfell, §69.3; `test_651`, `test_688`); the price of one bit shared across the leaf is its energy, and $D_* = L - R_{\rm eff}$ (Proposition 34f.8, §69.3; row 184) | → 13.8, §62: $G\Lambda^2 = 6\pi$ is $-\pi/2\zeta(-1)$, the same fact as $M_{\rm end}/T_{\rm end} = -\zeta(-1)$, and $\sigma = 9/4$ follows through the ceiling: one route, the step's moments (§67) |
| **16. the closed leaf** ($S^3$; §§14–16, §26a) | compact and simply connected; $\pi_1 = H^1 = H^2 = 0$; $\pi_3(SU(2)) = \mathbb Z$; it bounds $B^4$, so it is null-cobordant (§64.3 #5); simple connectivity is the causal statement after OS, topological censorship with no energy condition (§75) | closed FRW, $\Omega_k < 0$ (`test_307` P7); against DESI DR2 with the CMB the window's best fit is its flat edge and $\lvert\Omega_k\rvert < 0.0023$, so the radius today is at least $1.7\times10^{62}\,\ell_p$ (§85); the dent law's $(\nabla^2 + 3K)$ (Remark 31.3); no mass dipole (`test_271`); on the background distances the closed window tightens $\sum m_\nu$ (95%: 0.111 eV at $\Omega_k = 0$, 0.079 eV at $\Omega_k = -0.0015$) and favours the normal ordering (§110; `test_3027`) | no net charge (Remark 40.2a), so a charged hole's discharge always has somewhere to go (§64.3 #5); no monopoles (Prop 40.2); the gauge gap $2/a$ (Prop 40.1); one spin structure (§53); every instanton sector admitted; the charge sum $N_cy_Q + y_L = 0$ from its neutrality and the admitted sectors, the same equation as $\mathrm{tr}(B - L) = 0$ (§95; `test_634`); Weinberg's soft factor finite, with the TT gap $\sqrt6/a$ (§106) | on a closed leaf the bundle's normalisation cannot leak, and $\int\rho Q\,dV = \frac{\hbar^2}{8m}\int\lvert\nabla\rho\rvert^2/\rho\,dV$ with no boundary term (§65; `test_308` P4); the same on the exact graph metric (32.4), where it is Hall's amplitude kinetic energy (§78) | the radial reduction $-(d^2/d\chi^2 + 4)$ carries the $c = 1$ relation onto the leaf (Prop 42.1) | the quantum Jeans threshold, $\rho_0 < 4\hbar^2/\pi Gm^2a^4$ at $\ell = 2$ (`test_298` P4) | a finite mode count below the wall (§58.4) | integer conformal levels, so $\zeta$ is in the spectrum (Prop 44.2) |
| **17. the stiffness kernel** $K = \sigma\delta + T$ (Prop 34k.1, Prop 40.3) | a positive kernel on the leaf, whose metric is $g = (\det K)^{1/2}K^{-1}$ | matter defines the metric rather than sourcing it; one metric, not bimetric (§34k); $G$ unmoved by matter (Corollary 34k.2); a stress constant in $E^4$ only rescales the kernel and the metric it defines, so the tension does not gravitate (Prop 34k.7; `test_653` P1); the induced action varied is Einstein's equations (Theorem 34k.10) | caps on every field, $(E^2 + B^2)/2 < \sigma$ (Prop 40.3); light speed as a medium effect (Remark 34k.6); the anomaly stiffens it (Proposition 40.4, `test_285`) | guidance on the effective metric: $v^a = h^{ab}\partial_bS/m$, and $Q_h$ with the Laplace–Beltrami operator of the leaf's induced $h$ (§65) | a parallel, not an identity: Born–Infeld caps the field strength, Proposition 40.3 caps the energy density; the identity is 3.5's, for the corrugation (§67) | the viscous cap; no finite-time singular flow carried by a leaf (Prop 40.3) | the relative entropy of a mean shift is the induced metric's Dirichlet form, $D_{\rm KL} = \tfrac12\int\sqrt g\,g^{ij}\partial_ih\,\partial_jh$; the caps keep the kernel positive definite, not just $\det > 0$ (§65; `test_308` P6) | to first order on the round leaf $\delta\zeta_D(s) = -s(\langle p\rangle/\sigma)\zeta_D(s)$: only the leaf-mean pressure moves the spectral zeta, every other part of the matter only splits levels, and no zero moves; for the stage operator $\delta\ln\det = \langle p\rangle/2\sigma$ exactly (§67; `test_310` P1); on the native measure the shift is $(A+B)/2\sigma + (A-B)/2\sigma n^2$: vacuum energy rescales, $\rho + p$ deforms (§69; `test_311` P1); the lapse leaves the rigid static stack's by exactly $\rho + p$ (§82; `test_317` P3), the focusing of radial light, Jacobson's null equation (§83; `test_318` P1); and in rotation and cosmology the momentum that drags frames and what makes $H$ fall (§84; `test_320` P3, `test_321` P1) |
| **18. the four-dimensional 2-form** (Corollary 2.5, §49) | the Hodge star on 2-forms is scale-free only in $D = 4$ (`test_300`) | the gravitoelectric/gravitomagnetic split, $E_a$ and $\mathbf B$ (§42.4); Maxwell on the advancing leaf: $F = d\sigma\wedge E + B$, electricity turns under OS and magnetism does not, and monopole and NUT charge are excluded together (§40a; `test_630`) | the photon has no clock, $u_w = 0$; its helicities are the leaf's two $SU(2)$s; its multiplicity $2\lambda_m$ leaves $G$ alone (§49); Bateman–Cunningham; QED on the walled leaf: tree amplitudes, the optical theorem, $g - 2$ and the Lamb shift unchanged to $O(m^2/\Lambda^2)$ (§109.2–109.3; `test_3030`) | charged bundles are guided by $\mathbf v = (\nabla S - q\mathcal A)/m$, gauge invariant; the photon guides them without being a bundle itself (§65) | the middle-form star is conformal in $D = 2k$: in $D = 2$ it splits the worldsheet's currents into holomorphic and antiholomorphic halves, as in $D = 4$ it splits $F$ into the two $SU(2)$ halves | Stefan–Boltzmann's two polarisations (Proposition 44.2); filling the leaf they carry $S = (\pi/45)(T/T_{\rm ladder})^3$, a constant of the advance (§81) | between leaves the photon and the corrugations are both evenly spaced, $\omega = m/a$ and $n/a$ (Route 2's rate is $n$); against the leaf's own wavenumber the photon has $\omega = k$ and the corrugation $\omega^2 = k^2 + 1/a^2$ (§78.5; `test_314` P11); a capacity needs a noise model | its Casimir with a frequency cutoff is $\zeta(-3) - \zeta(-1) = 11/120$, with $-19/120$ under the one wall (§49; `test_306` P7) |
| **19. instantons and Chern–Simons levels** (§40.2, Props 40.4–40.5) | levels between leaves, $\Delta k = CS(\sigma_2) - CS(\sigma_1)$; $\pi_3(SU(2)) = \mathbb Z$, the group of the leaf's Gauss-map degree (row 21); a non-round left-invariant metric in $\mathcal U$ has normalized Chern–Simons invariant strictly between $-2$ and $-1$, so none is conformally immersible in $E^4$ (§102.2; `test_3025`) | the ambient frame is flat, so its characteristic forms vanish; the anomaly's isotropic stress gives the conformal metric $g = (\sigma + dI)\delta$ (§65) | the BPST instanton; $\bar\theta = 0$ from the positive measure, with no axion (Prop 40.5); weak CP survives (Jarlskog); the hosted $B + L$ is broken by the admitted sectors, so it is not an exact global symmetry (§64.3 #5) | → 19.2, 17.4: the anomaly's stress changes the metric that guidance sees; an instanton is not a trajectory (§65) | self-dual fields carry no classical stress, so no tree-level coupling to the lift; the anomaly couples them (Proposition 40.4; §65) | the anomaly stress stiffens the kernel; the instanton floor $\rho_{\min} \approx 0.6$–$0.8\,\ell_p$ (Prop 40.4) | the instanton family's one-leaf Fisher metric from radial Green sums, computed for size and centre (§66; `test_309` P3); the action density's own metric is hyperbolic, $\frac{16}5(ds^2 + dX^2)/s^2$ (Blau–Narain–Thompson); it is the $d = 4$ rung of $d^2/(d+1)$, whose $d = 2$ rung is the shell's $\tfrac43$ (34.7) and $d = 3$ the leaf's $\tfrac94$ (12.7) | Prop 4b.6's boundary operator: $\eta(s) = -6a^s\zeta(s-1)$, $\eta(0) = \tfrac12$, so the eta-only bias is $3\zeta(-1) = -\tfrac14$ exactly; reduced eta $5/4$ (§65; `test_308` P2); the interpolation $B_t$ has $\eta = t/2 - 2t^3/3$, with a rank-two crossing at $t = 3/2$ and relative index $-2$ or $0$ by convention (§66); with an interior bundle, the index is its instanton charge plus $d_R$ times the collar's $0$ or $-2$ (§67); the collar's two zero modes are the restricted parallel spinors' level $-3/2a$, shifted (37.3) |
| **20. the measure** (§34j Route 2) | the Gaussian $\exp[-(\sigma/2)\int\lvert\nabla f\rvert^2]$ leaf by leaf, with the advance exact *(the integral is $d^4x$: Route 2's two-point function between leaves)*; its one-leaf marginal has precision $2\sigma a^2\sqrt{D_0}$ (row 26; §66) | Sakharov's induced gravity: $G$ from the measure (Route 2); counting the modes under the step gives the same $G$, half Route 2's zero-point sum, the two agreeing only on a three-dimensional leaf (Remark 34j.11; `test_659`) | reflection positive mode by mode; the regulator is forced (Remark 34j.7); between leaves one mode's correlation is $(a_</a_>)^n$ (35.3) | the measure is quantum equilibrium: the node is distributed by $\lvert\psi\rvert^2$, and that is the outcome's randomness (§43.3) | the Gaussian free field; with the tension's volume term $e^{4\sigma}$ it is Liouville's action (§42.1) | the measure is the Gibbs state of the slope energy; between leaves its band is a gas of oscillators $d\Gamma(\sqrt{D_0})$, and the information two leaves share is half its log partition function at $\beta = 2u$ (§78.3); along the advance the measure is Markov: the outer two of three leaves are independent given the middle one (§80.4; `test_660` P5–P7) | maximum entropy at fixed mean slope (§58.3) | **Riemann's $\pi^{-s/2}\Gamma(s/2)$ is the Mellin transform of its heat trace on the stage operator (§62, row 26)** |
| **21. the Gauss map and its degree** (§34f, §35, Propositions 39.4–39.5) | $\nu: \Sigma \to S^3$, $\int\sigma_3\,dV = 2\pi^2\deg\nu$ with $\deg\nu = \chi(M^4) = 1$; $K = d\nu$; its Jacobian is the chiral form's one nonlinearity, so $C^{1,1/2}$ is the only threshold (§64.3 #2); the Chern–Lashof certificate $J < 2\pi^2$; above $2\pi^2$, $J_{\rm abs} - 2\pi^2$ counts the folds (row 36); $J$'s integrand is $\sqrt{\det(-G_{ab})}$, $J$ is stationary at every metric of $\mathcal U$ with $F = 0$, and on left-invariant metrics $J \le 2\pi^2$ with the round metric the only critical point (§102; `test_3001`, `test_3003`) | $W_3$ is topological: no topology change, no baby universes (§35a); every leaf bounds a body: the cobordism conjecture is built in (§64.3 #5) | the coset $SO(4)/SO(3) = S^3$, with $K = d\nu$ the axial part (§48); and $\deg\nu = CS(A^+) - CS(A^-)$, the difference of the chiral frame connections' Chern–Simons levels, so $W_3 = 2\pi^2[CS(A^+) - CS(A^-)]$ (§67; `test_310` P3); the Gauss map is a degree-one Skyrme field, its strain $K^2$ and its quartic term $\lvert G\rvert^2$, and Faddeev's bound through $J$ is saturated only by the round leaf (Remark 34g.7; `test_668`) | one leaf, no Many-Worlds (Prop 43.2) | Hopf's $\int\det K = 2\pi^2\chi$ is the same Gauss–Bonnet integral, but KS fixes the topology (§35a), so there is no genus sum; §42.2's Bernoulli coefficients come from the free-fermion spectral sum (§67) | the temperature's numerator, $3\int\sigma_3 = 6\pi^2\chi$, cannot vary (§34f) | the Gauss map moves entropy by the mean log curvature, $H(\nu X) = H(X) + \mathbb E\ln\lvert\det K\rvert$, less a branch term where normals repeat (§65; `test_308` P7); the branch term is at most $\ln N(\nu)$ per normal (row 36) | $W_3 = 2\pi^2\deg\nu$: an integer times $2\pi^2$, fixed under the advance (§34f; §65) |
| **22. reflection positivity** (§4, Theorem 4b.3, Remark 34j.7) | [E4] the reflection $\Theta$ through a leaf, $\langle\Theta F, F\rangle \ge 0$; the measure is positive mode by mode (Route 2) | [OS] Lorentzian spacetime is what the reconstruction returns: de Sitter from the reflection through its throat (Prop 4a.2c) | Osterwalder–Schrader: Wightman fields from Schwinger functions; the forward orientation bounds $H$ below and makes fermions positive, one condition (Theorem 4b.3, `test_148`); the regulator must be positive (Remark 34j.7); every mass is carried by the turn in the plane of the advance (Props 4a.2e–g; `test_652`); Yang–Mills on every walled leaf by site reflection on the Hurwitz lattice: finite, a unique vacuum and a gap (§74; `test_656` P5); no $W(F_4)$-symmetric Wilson-type fermion action is reflection positive, while Wilson's hypercubic one is (`test_657`); the overlap on the 24-unit Wilson kernel is, along a Hurwitz unit, for $0 < M_0 < 0.58852587$ (`test_700`; row 163) | the transfer operator is positivity-improving (Feynman–Kac), so the ground state is strictly positive (Perron–Frobenius), real, and Bohm's particle is at rest in it (§67) | Liouville's reflection is unitary on the normalizable states $\alpha = Q/2 + iP$ (Zamolodchikov–Zamolodchikov), which are pure turning (1.5) | the KMS condition is the reflection at half the period: the thermofield double (§41.4) | the transfer operator of a Gaussian measure is the Ornstein–Uhlenbeck semigroup (Nelson): heat flow with a restoring drift, along which relative entropy falls (§58.1); on the stack its rates are the levels $n$, the ground-state transform gives the oscillators $d\Gamma(\sqrt{D_0})$ with Mehler's kernel, and relative entropy falls at the relative Fisher rate, below $e^{-6u}$ on the shape band (§78.3; `test_314` P4) | Weil's criterion, $W(g * \Theta g) \ge 0$, is the positivity of a state, with a difference kernel $w(u - u')$: the turned partner of reflection positivity, whose kernel is a sum, $S(u + u')$ (§54.8) |
| **23. spin and statistics** (§4b, Theorem 4b.3, `test_148`) | $\mathrm{Spin}(4) = SU(2)_+ \times SU(2)_-$: the rotation by $2\pi$ is $-1$ on spinors; $\pi$-rotations in the $(4,1)$ and $(2,3)$ planes give $x \to -x$ and $\pm\gamma_5$ (`test_307` P3) | one spin structure on $S^3$ (§53) | Jost's PCT as the real rotation in §46's plane; Theorem 4b.3's forward form $\{0, 0, 2\omega, 2\omega\} \ge 0$ fixes Fermi statistics for spinors (§64.3 #3); CPT exact with the wall: $-I_4$ is a rotation of $E^4$, $U_+(\pi) = \gamma_5$, $U_+(\pi)U_-(\pi) = -I$, and the wall is invariant under $k \to -k$ (§107; `test_3022`) | the multi-node amplitude is antisymmetric: a Slater determinant of nodes (row 5); a framed bundle's exchange is a $2\pi$ twist (Finkelstein–Rubinstein), the frame being the spinor's (§4b) (§67) | the $c = 1$ string's free fermions (§42.2); Slater = Vandermonde at $\beta = 2$ (§58.6, `test_305`) | Fermi pressure, Thomas–Fermi's $\rho^{5/3}$, as a Jacobian (`test_296` P4) | Pauli caps each mode at one bit, $\ln 2$; at fixed number, $\ln\binom M{N_f}$ (§65) | (target, RH) Montgomery–Dyson's $\beta = 2$: the zeros as a fermionic (determinantal) process (row 5) |
| **24. the first leaves** ($\Lambda a < \sqrt8$; Remark 31.3, `test_265`) | only $\ell = 0$ (the dilation: the advance) and $\ell = 1$ (the four translations, exact on the support function $h = a + b\cdot n$) fit: one mode below $\sqrt3$, five from $\sqrt3$, no shape (`test_307` P2; `test_616` P1, P6) | Penrose's Weyl curvature hypothesis: closed FRW's Weyl tensor vanishes identically, and there is no other state to start in (`test_307` P2; Corollary 3.3, §64.3 #4) | the shape sector has no oscillator: one vacuum and nothing else; matter is a separate sector (§65) | shape absence is not matter absence; the nonrelativistic reading is outside its regime there (§65) | the lift has only its homogeneous background; nine lift modes enter at $\ell = 2$ (§65) | gravitational entropy starts at zero while matter can be thermal: Penrose's split; from there $W_1$ grows (§34h) | the gravitational configuration space has dimension zero below $\sqrt8$ and $(\Lambda a)^3/3$ above (§58.4) | the shape dimension is $N(N+1)(2N+1)/6 - 5$ with $N = \lfloor\sqrt{1 + (\Lambda a)^2}\rfloor$: $0, 0, 9, 25, 50, 86$ (§65; `test_308` P3); at small separation two leaves share $\tfrac{d_N}2\ln(1/2u)$ nats, one logarithm per shape mode (§78.3); regularized, the shape sector counts $-5$, minus these five modes, and the TT sector $+10$ (31.8, §79) |
| **25. horizons** ($\theta = 90°$; §46, Prop 30.1, Remark 34j.10) | where the leaf's normal is at $90°$ to mine: the Flamm turning point, the slope wall, the ceiling ball; a relative angle, not a curvature spike (§46) | Schwarzschild's $r = 2M$ and de Sitter's static horizon at $\chi = \pi/2$; surface gravity is the vertex curvature (Prop 30.1); Ceiling–Flamm, $R_{\rm crit} = 1/\Lambda$; no firewall (§64.3 #6) | [OS] the Euclidean angle about the horizon is the turning in §46's plane, and its period gives $T = \kappa/2\pi$ (§30); for the round leaf itself $aT = 1/2\pi$ in advance units, the de Sitter temperature of the space of leaves (§81); the observer hovering at a horizon sees $T_U/(T_H/N) \to 1$: one circumference for every stationary temperature (§46; `test_3021` P4) | the infalling leaf threads $r = 2M$ (§29); the guidance field is regular across it | → 13.5: not Liouville's reflection (§67) | $\beta = 8\pi M$; the Page turnover (Prop 41.3); a ceiling-density layer on the horizon outweighs the hole by $6\Lambda M$, so it would turn the leaf edge-on outside itself (`test_307` P6) | past my horizon is $E^4$ for me (§46): no channel from there; the Page curve returns the information (Prop 41.3) | → 13.8, 26, 27, 30.8 |
| **26. the stage operator and its heat trace** (Prop 4a.2d, Prop 42.1, Prop 44.2, §62) | $-\Delta + 1$ on the unit $S^3$: levels $n^2$, degeneracy $n^2$; conjugated by $\sin\chi$, $-d^2/d\chi^2$ (Prop 42.1); $\sqrt{D_0}$ is Branson's order-one conformal operator, and $2\sigma a^2\sqrt{D_0}$ is the native measure's one-leaf precision, the two-sided Dirichlet-to-Neumann map (§66; `test_309` P3); every operator of rows 4, 7, 12, 22, 28 and 33 is a function of it (§78.1) | the $+1$ is $R/6$: the heat kernel's first coefficient, and the curvature shift in $\lambda = n^2 - 1$ that makes $G$ (`test_307` P4); with it the wave equation on the Einstein static universe obeys Huygens' principle: $\partial_t^2 + D_0$ carries a flash as a sharp shell that refocuses at the antipode at $t = \pi$, where $-\Delta$ alone leaves a tail (`test_705` F2) | Schwinger's $\ln\det = -\int\frac{dt}t\,\mathrm{Tr}\,e^{-tD}$; four-dimensional conformal coupling is $R/6$; the zonal determinant is $2\pi$ (§62) | the zonal quantum potential is $Q = -\frac{\hbar^2}{2ma^2}(u''/u + 1)$ with $u = \sin\chi\sqrt\rho$: the stage operator's conjugation (§65; `test_308` P4); Fock's hydrogen (1935): in stereographic momentum space the Coulomb kernel is $E^4$'s Green function on $S^3$, which is $(2\sqrt{D_0})^{-1}$, eigenvalue $1/2n$ on level $n$, so $E_n = -1/2n^2$, with Laplace–Runge–Lenz's $SO(4)$ and the shells $2n^2$ (`test_705` F1) | the zonal reduction carries the $c = 1$ relation onto the leaf (Prop 42.1, row 16) | the trace $\sum n^2e^{-n^2t}$ is a partition function whose high-temperature series stops at the Weyl term, $(\sqrt\pi/4)t^{-3/2}$ up to terms of order $t^{-5/2}e^{-\pi^2/t}$ (`test_307` P4; the prefactor, §86.4 and `test_323` P9); the shared information stops for the same reason, a modular transformation, $E_4$'s rather than theta's (35.8); its generator is $D_0$, while the many-occupation trace of $d\Gamma(\sqrt{D_0})$ is row 20's Bose partition function (§78.3); the leaf's free energy in closed form, $F(\nu) = \zeta(3)/4\pi^2 - \pi\nu^3/6 - \pi\int_0^\nu t^2dt/(e^{2\pi t} - 1)$, a Bose integral at the ladder's temperature (§99; `test_638`), and what two leaves of the history share is a sum of one-leaf free energies over the harmonics of the doubled gap, $\sigma_3(m)$ counting harmonic times winding (§99; `test_660`) | the native measure's one-leaf entropy: $\zeta_P(s) = (2\sigma a^2)^{-s}\zeta(s-2)$ vanishes at $0$, so its finite part is $\tfrac12\zeta'(-2) = -\zeta(3)/8\pi^2$ for every leaf, $\sigma$ and normalisation, and the walled sum's constant (Glaisher) (§67; `test_310` P2); the same constant is the information two leaves share at small separation, less its leading term (35.8, §86), and the $\zeta(3)$ of Ramanujan's formula, whose twice-differentiated form that expansion is (§86.4; `test_323` P8) | the zonal trace's Mellin transform is $\Gamma(s)\zeta(2s)$: Riemann's $\Gamma$ (§62); the spectral zeta $a^{2s}\zeta(2s-2)$ (Prop 44.2); Pólya's kernel is $(\partial_u^2 - \tfrac14)$ of its half-density trace, and $\Phi$ is the ignition comb convolved with one mode's kernel, so every zero is the comb's (§69; `test_311` P4); $\Phi$ is the one positive direction of the pairs-and-ignitions form, $P(\Phi, f) = 2A(\Phi)A(f)$ and $P(\Phi, \Phi) = \tfrac12$ (§69.4; `test_664`) |
| **27. Bernoulli numbers** ($B_2 = 1/6$, $B_4 = -1/30$; §49, §51, §62) | Euler–Maclaurin on the mode sums: $31/(240a) = 1/(240a) + 1/(8a)$, the boundary term plus $[0, 1]$ (§51) | the curvature shift $R/6$, with $B_2 = 1/6$; the end of evaporation at $1/12 = -\zeta(-1)$ (§62) | $\zeta(-3) = 1/120 = -B_4/4$: the conformal Casimir $1/(240a)$; the photon's $11/120$ and $-19/120$ (§49) | uniform Casimir terms are phases only, so no direct force; their shape dependence is Riegert's anomaly action (7.3), acting through the metric (→ 17.4) (§67) | the $c = 1$ genus expansion's Bernoulli coefficients; genus two's $-1/240 = B_4/8$ (§42.2) | $S_{\rm end} = 1/24$ nat; Stefan–Boltzmann's $\zeta(4) = \pi^4/90$ (Proposition 44.2) | the hole's last entropy, $1/24$ nat $= -\zeta(-1)/2$ (§58.5, §62) | $\zeta(1 - 2k) = -B_{2k}/2k$; Euler–Maclaurin's constant in $\sum ne^{-\epsilon n}$ is $-1/12$ (`test_307` P4) |
| **28. the closed-leaf Gauss law** (Prop 42.1, Remark 31.3, §108.4) | $(-\Delta - 3)\zeta = 4\pi Ga^2\,\delta\rho$, with $\ell = 1$ projected out; $\mathcal G$ in closed form (Prop 42.1); in support coordinates the same operator is the leaf's area Jacobian, $\delta\ln\det(\nabla^2h + h\gamma) = -4\pi Ga^2\,\delta\rho$ (row 33); $E - 2TS = \int\zeta\,\delta\rho\,dV$, the dents' energy (§104) | Newton on small scales; the closed-universe operator $(\nabla^2 + 3K)$ (Remark 31.3); the closed-leaf Diósi–Penrose energy, $\tfrac12(E - 2TS)[\Delta\zeta] = (G/3\pi a)\,\mathcal C_2[\Delta\zeta]$ (§108.4) | no net charge on a closed leaf (Remark 40.2a) | displacing one body costs the standard Diósi–Penrose energy; restacking costs nothing (§108.4); $E_G$ is a cost, read in BMV's phases, not a rate (§108.4–108.5) | on the closed leaf $-\Delta G = \delta - 1/2\pi^2$: the uniform background is forced, the one-component plasma's jellium and Remark 40.2a's neutrality (§67; `test_310` P6) | the quantum Jeans threshold, $\rho_0 < 4\hbar^2/\pi Gm^2a^4$ at $\ell = 2$ (`test_298` P4) | the density's Fisher information pulled back to the lift, $J^{(2)} = \frac{c^2}{\rho_0a^2}\sum\lambda(\lambda-3)^2\lvert\zeta_{\ell\mu}\rvert^2$ with $c = 1/4\pi Ga^2$ (§65; `test_308` P5) | the two shifted harmonic sums' logarithms cancel, leaving $\mathcal G$ in closed form (`test_303` P5); $\ln\det_\zeta(-\Delta - 3)$ on $n \ge 3$ is $0.7686154466\ldots$ (Theorem 42.2; reproduced, `test_314` P6) |
| **29. curvature as a boundary term** (Prop 34b.1a, §34b.1) | in a flat ambient the action is the boundary term $\frac1{8\pi G}\int H\,dV$ (Prop 34b.1a); for a graph leaf $R = \partial_iV_i$ itself (Lam; `test_307` P1); with a restricted parallel spinor the boundary term is $(4\pi GC)^{-1}\int\mathrm{Re}\langle\psi, D\psi\rangle\,dV$ (row 37) | Gibbons–Hawking–York is the $k = 1$ rung (§34b.1); $M_{\rm ADM}$ is $V$'s flux over $16\pi$; positive mass and Penrose for graph leaves, Flamm saturating (§64.3 #1) | a minimal scalar's heat coefficient carries $\int R + 2\oint K$, the Einstein–Hilbert–GHY ratio (Jacobson–Satz); in flat $E^4$ only the boundary rung is left (§65); nothing is left to match: $R = 0$ in $E^4$, Route 2 is the native coefficient, and Remark 34j.7 rules out a covariant regulator (§67) | → 17.4: the boundary geometry fixes the induced $h$ that guidance uses (§65) | $\int R\,dV_h = a\int e^\zeta(6 + 2\lvert\nabla\zeta\rvert^2)\,dV_\gamma$ for the conformal lift (§65; `test_308` P9) | the boundary rungs carry the entropy and the temperature's numerator (§34f) | the boundary data fix the action and the mass exactly; $\int R\,dx$ is a flux in the base measure, not $\int R\,dV_h$ (§65) | $\sigma_2(K) = \tfrac12[(\mathrm{tr}K)^2 - \mathrm{tr}K^2] = \tfrac12R = \tfrac12\partial_iV_i$: Newton's identity, Gauss and the flux (§65) |
| **30. the charged throat** (Prop 30.1 with charge; `test_307` P5) | the Reissner–Nordström slice is a graph in $E^4$ outside $r_+$; vertex curvature $(r_+ - r_-)/2r_+^2$, zero at extremality, where the throat is infinitely deep | the vertex curvature is the surface gravity; $T \to 0$ at extremality | with no remnant (Prop 41.5), a state with $q/(m\sqrt G) > 1$ must exist: weak gravity; the electron has $2\times10^{21}$ (§64.3 #5) | guidance on the regular infalling leaf, with the charged metric and $\mathcal A$ (17.4, 18.4; §65) | → 13.5 with the charged profile: not Liouville's reflection (§67) | a near-extremal hole cools toward $T = 0$ and cannot reach the ceiling ending without shedding charge | at fixed charge $T \to 0$ while $S \to \pi GM^2$: the area entropy survives the cooling, so discharge is needed (§65; `test_308` P8) | on the ceiling family $\kappa = \Lambda$, $S = \delta^2/24 = -\zeta(-1)\delta^2/2$; $\delta = 1$ is Prop 41.5's end (§65; `test_308` P8) |
| **31. the realizability operator** $F(g) = \mathrm{Cod}(\tilde K)$ (§11, §13, §38; MA) | $\mathbb M = \mathrm{adj}\,K$; $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ solves Gauss and Codazzi decides, rigidly (Beez–Killing); the branch-free $P = \mathrm{adj}\,\mathbb M = (\det K)K$ (Remark 11.4c, Proposition 11.4d) loses only the degenerate locus (row 14); the support Hessian $\nabla^2h + h\gamma$ is a Codazzi tensor on the sphere (row 33; Ferus); $R \ge 0$ makes the first Newton tensor definite, so every time-symmetric leaf with $\rho \ge 0$ is TT-elliptic wherever $\det\mathbb M > 0$ (§88.2; `test_666`); $DF_\gamma(df\otimes df) = \mathrm{Cod}_\gamma(-\mathrm{adj}_\gamma L_f + \tfrac12\sigma_2(L_f)\gamma)$, so $(df\otimes df)^{TT} = 0$ is a Codazzi condition (§100; `test_639`), involutive locally with six functions of one variable (§102.3); Rivertz's six equalities span $W$ (§101; `test_640`) | at the round leaf $\ker DF = \{f\gamma\} + \{\mathcal L_V\gamma\}$, overlapping in Obata's first harmonics (row 12), and on TT tensors $DF = \mathrm{Cod}\circ\tfrac12(-\Delta + 2)$: the smooth TT obstruction (§13) | after Gauss, $F(A^+) = F(g) = -F(A^-)$: realizability is chiral flatness (§38, row 10) | the scalar density, dent and quantum-potential channel is first-order conformal: a mode $\delta\rho_n = (n^2-4)\zeta_n/4\pi Ga^2$ with $\delta Q_n = \hbar^2(n^2-1)\delta\rho_n/4m\rho_0a^2$ comes with $h = 2\zeta\gamma$, in the round kernel (31.2), so it needs no TT deformation; the exact graph adds $d\zeta\otimes d\zeta$ at second order (§87; `test_324` P7) | the conformal lift is admissible to first order: the round kernel holds every $f\gamma$, and the exact graph departs from the conformal ansatz only at second order (row 32) | — | — | on TT tensors $DF^*DF = P_3^2/2$, since $\mathrm{Cod}^*\mathrm{Cod} = 2(\mu + 3) = 2n^2$ there: the obstruction's singular values are Branson's $P_3/\sqrt2 = n(n^2-1)/\sqrt2$, the operator whose inverse is the leaf Paneitz covariance (row 7); the TT sector's regularized mode count is $\zeta(0) = 10 = \dim SO(4,1)$, the leaf's conformal Killing fields, as the scalar shape sector's is $-5$, minus row 24's five modes; $\ln\det_\zeta P_3\vert_{TT} = -14.0371968\ldots$ (§79; `test_315` P1, P2, P4) |
| **32. the exact radial graph** $r = ae^\zeta$ (§12; MB Theorems 3.5–3.6) | $g = r^2(\gamma + d\zeta\otimes d\zeta)$, $g^{-1} = r^{-2}[\gamma^{-1} - \nabla\zeta\otimes\nabla\zeta/(1+q)]$, $dV = r^3\sqrt{1+q}\,d\Omega$ with $q = \lvert\nabla\zeta\rvert^2$, and its exact Laplace–Beltrami operator | its first order is the lift of row 4; at second order $g = a^2[\gamma + 2\epsilon f\gamma + \epsilon^2(2f^2\gamma + df\otimes df)]$, so the conformal ansatz is the graph's first order only | → 17.3, 17.4: fields and guidance read the induced metric, and this is it exactly | $\int\rho Q_g\,dV_g = \frac{\hbar^2}{8m}\int g^{ij}\rho_i\rho_j/\rho\,dV_g$ on the exact graph: row 16.4 at every amplitude | the lift's carrier is $\ln r$; §42.1's Liouville field is the graph's first order, and the graph adds $d\zeta\otimes d\zeta$ at the second | the volume rung on the exact graph, $\sigma a^3\int[1 + 3\epsilon f + \epsilon^2(\tfrac92f^2 + \tfrac12\lvert\nabla f\rvert^2)]\,d\Omega$: its gradient term is the corrugation stiffness of 15.1 | the spatial Fisher functional on the exact metric, $F_g[\rho] = \int g^{ij}\rho_i\rho_j/\rho\,dV_g$; $\frac{\hbar^2}{8m}F_g$ is Hall's amplitude kinetic energy and the mean of $Q_g$ | the bare Laplacian's primed zeta has residues $V/4\pi^2$ at $s = \tfrac32$ and $\int R\,dV/48\pi^2 = \int\sigma_2/24\pi^2$ at $s = \tfrac12$ (Gauss, 29.8), so $E = (6\pi/G)\,\mathrm{Res}_{1/2}$ and, at degree one, $T = 1/(8\pi\,\mathrm{Res}_{1/2})$: the ladder's temperature and energy are spectral invariants; the stage operator's $+1$ cancels this residue on the round leaf, which is why 26.6 stops at the Weyl term (§87; `test_324` P1, on a computed non-round spectrum) |
| **33. support coordinates** $h(\nu) = X\cdot\nu$ (§26c; MB §7; convex leaves) | $X = h\nu + \nabla h$ and $dX = \nabla^2h + h\gamma$, the curvature radii: $K = (\nabla^2h + h\gamma)^{-1}$, $dV = \det(\nabla^2h + h\gamma)\,d\Omega$; convexity is linear in $h$, so the convex leaves form a convex set (MB Theorem 7.1); $-\Delta - 3$ is the sphere's Jacobi operator, and volume-preserving mean-curvature flow decays at $(\lambda - 3)/a^2$ (MB Proposition 7.2) | the dent law in support form: $h = a + \epsilon\phi$ gives $\delta\rho = (-\Delta - 3)\phi/4\pi Ga^3$ and $\delta\ln\det(\nabla^2h + h\gamma) = -4\pi Ga^2\,\delta\rho$: area density and matter density move together (rows 4, 28; `test_314` P5) | the native measure's response to a shape, $\delta C(u,v) = -[f(u) + f(v)]C_0(u,v)$ for fixed observations: an $\ell = 2$ deformation splits the nine $n = 3$ variances $1 + 3 + 5$, $\eta = 1, \tfrac12, -\tfrac12$, with Fisher information $6 = \tfrac23n^2$, row 4.7's number | $\delta Q_{\ell\mu} = \frac{\hbar^2\lambda(\lambda-3)}{16\pi Gm\rho_0a^5}\phi_{\ell\mu}$: the dent supplies $\lambda - 3$ and the quantum potential $\lambda$; $40$ at $\ell = 2$ (rows 7.4, 28.7) | the collective field's inverse is the support response's, with the sign fixed: $-(-\Delta - 3)^{-1}$ on $n \ge 3$ (row 28's $\mathcal G$; §42.3) | the Steiner chain in support form, $W_k = \int\sigma_{3-k}(\nabla^2h + h\gamma)\,d\Omega$, with parallel displacement $h \mapsto h + \delta$ giving $dW_k/d\delta = (k+1)W_{k+1}$ (row 9) | the Gauss map's area density $\det(\nabla^2h + h\gamma)/\mathcal A$ has Fisher metric $(n^2 - 4)^2/a^2$ per harmonic, translations and dilation scoreless: $25/a^2$ at $\ell = 2$, trace $225/a^2$ over its nine modes (`test_314` P5) | $\ln\det_\zeta(-\Delta - 3)$ on $n \ge 3$ is $0.7686154466\ldots$ (Theorem 42.2, reproduced); walled, $\sum_{n=3}^Nn^2\ln(n^2 - 4)$; the area Fisher trace is $a^{-2}[S_6 - 8S_4 + 16S_2 - 9]$: $225, 2529, 380043$ at $N = 3, 4, 8$ (`test_314` P6); regularized, the dent on $n \ge 3$ counts $\zeta(0) = -5$ (31.8, §79) |
| **34. the shell family** (§§21–24; MA Theorems F–G, 7.7) | the chart drift dipole $\vec W = (P'/S, Q'/S, S'/S)$, $E'/E = -\vec W\cdot\hat n$ (Theorem 21.3); the canal tie (Theorem 22.1's angular half; the $\ell = 1$ amplitude is free, §90) and $\mathfrak D$ (§24); shells never cross iff $\Phi' > \Phi\lvert\vec W\rvert$, iff $\Phi V$ is timelike in $\mathbb R^{1,3}$ (§77.6(a)); the shell's traceless Hessian has $\int\lvert T\rvert^2/\int Y^2 = \tfrac12\Lambda(\Lambda - 2)$, Corollary 19.2's factor (Bochner); intrinsically round shells are not extrinsically round in general, and are umbilic in the drifting Möbius chart exactly when they are swept spheres (§103; MA Theorems 7.8–7.9) | the silent universes, as scoped in §21; Szekeres embeds, swept by round 2-spheres (§90, MA Corollary 7.5), locally a radial graph (C3, `test_74`) | [M] each shell is a unit vector $V$ of $\mathbb R^{1,3}$, Szekeres's normalisation being its norm, and $E = \tfrac12\mathcal B(V, N)$ pairs it with the null direction of $(p, q)$ (§77.6(a)); [OS] Penrose's celestial sphere: the shell's Möbius group is the Lorentz group of the sky, $E$ the Doppler factor seen by $V$, and $E'/E = -\vec W\cdot\hat n$ the Doppler dipole of the change of frame from shell to shell (§79; `test_315` P7) | for an amplitude constant on each shell, $\Delta_gA = \sqrt{1-k}\,E^2/(H\Phi^2)\,\partial_r[\Phi^2\sqrt{1-k}\,A'/(HE^2)]$ at fixed chart labels, so where the chart drifts (34.1) a shellwise-uniform density has an angular $Q$: with $S = e^{wr}$, $Q = -\hbar^2/mr^2 + 3\hbar^2wz/2mr + O(w^2)$ (§87; `test_324` P2) | each shell's chart solves the two-dimensional Liouville equation, $\Delta\omega + e^{2\omega} = 0$ with $\omega = -\ln E$; the leaf's conformal family solves the three-dimensional critical one, $P_3\omega + 2 = 2e^{3\omega}$ (12.7): one equation in two dimensions, each a Möbius image of the round metric | to first order the chart drift moves no rung: $\delta W_k = (k+1)\int\sigma_{k+1}\phi\,dV$ vanishes shell by shell for an $\ell = 1$ dipole, so a Szekeres leaf's $T$, $S$ and $E$ are its LTB background's, and the bath inside its shells cools by dilution alone, in step with the ladder (§81; `test_316` P7) | the shell's area in fixed chart labels has Fisher metric $\tfrac43(dP^2 + dQ^2 + dS^2)/S^2$, hyperbolic: the $d = 2$ rung of $d^2/(d+1)$, with $\tfrac94$ (12.7) and $\tfrac{16}5$ (19.7); along the shells its speed is $\tfrac43\lvert\vec W\rvert^2$, so shells first touch where it reaches $\tfrac43(\Phi'/\Phi)^2$ (`test_314` P3) | each shell is intrinsically round, so $Z_{\rm shell}(s) = \Phi^{2s}\sum_{l\ge1}(2l+1)[l(l+1)]^{-s}$, residue $\Phi^2$ at $s = 1$, $Z_{\rm shell}(0) = -\tfrac23$, and $\ln\det'$ shifts by $\tfrac43\ln\Phi$ whatever $P, Q, S$: one shell's spectrum is blind to the drift that 34.4's $Q$ sees, as one leaf is blind to placement and two leaves are not (row 35) (§87; `test_324` P3) |
| **35. placement** $V(\tau)$ (§§25–25a, Remark 25.8) | per-leaf functionals cannot select $V$ (§25); lapse $\lvert\dot a - \dot V\cos\chi\rvert$, shift $\dot V\sin\chi/a$; the need-vector residual $(I - \Pi)\mathbf n$ is invariant under the placement orbit (§25a); $\lvert\dot V\rvert < \dot a$ is the timelike condition in the space of leaves (§77.6(b)) | the straightening dictionary (§25a); least slip as Hamilton's principle (Remark 25.8); stationary proper time is Newton's action at leading weak-field order | [E4 → OS] the native measure correlates leaves: one mode's correlation is $(a_</a_>)^n$, $\tfrac18$ at $n = 3$ and $a' = 2a$, the propagator $e^{-n\lvert\Delta u\rvert}/2\sigma n$ of the advance's oscillators (§78.3); a displaced centre only translates it, coupling level $n$ on the inner leaf to $n + 1$ on the outer at first order (35.7) (§79; `test_315` P5) | the Madelung action with its Fisher term, $\int[\rho(\partial_tS + \lvert\nabla S\rvert^2/2m + V) + \frac{\hbar^2}{8m}\lvert\nabla\rho\rvert^2/\rho]$, from the node density and phase (rows 5, 6, 16) | the space of round leaves is de Sitter, $dS_5 \subset \mathbb R^{5,1}$: nesting is timelike separation, the advance is proper time, and the concentric stack is a geodesic with the most advance between two concentric leaves, a displaced stack having less (§77.6(b)); it is holography's kinematic space (de Boer, Haehl, Heller and Myers 2016) (§79; `test_315` P6) | two leaves' joint entropy is $S_A + S_B - k_BI$, and for the full field $I$ depends only on their separation in the space of leaves: concentric placement has the largest joint entropy and the most advance at once (§80; `test_316` P2–P4) | one leaf cannot see placement and two can: for the zonal $\ell = 2, 3$ modes $I(d) - I(0) = -\tfrac12\ln[1 - 12(d/b)^2r^6/(1-r^6)(1-r^8)]$, exact in $d$, and over the whole band the placement Fisher metric is $\frac{\delta_{ij}}{b^2}\sum_{n=3}^{N-1}\frac{n^2(n+1)^2r^{2n}/2}{(1-r^{2n})(1-r^{2n+2})}$: concentric placement shares the least information, where least slip puts it (row 6; `test_314` P8); for the full field the shared information is exactly $-\tfrac12\sum_{n\ge1}n^2\ln(1 - e^{-2n\Delta\tau})$ with $\cosh\Delta\tau$ the pair's inversive distance, at every displacement, so 'where least slip puts it' is one principle (§80; `test_316` P2) | the shared information's Mellin transform is $\tfrac12\Gamma(s)2^{-s}\zeta(s+1)\zeta(s-2)$, so its small-separation expansion stops after three terms, $\pi^4/720\Delta\tau^3 - \zeta(3)/8\pi^2 + \Delta\tau/240$ up to terms of order $\Delta\tau^{-2}e^{-2\pi^2/\Delta\tau}$, which the paired separation $\pi^2/\Delta\tau$ fixes exactly (§86.4; $E_4$'s transformation): Stefan–Boltzmann (8.6), the one-leaf finite part $\tfrac12\zeta'(-2)$ (26.7) and the advance's Casimir energy $\tfrac12\zeta(-3)$ (8.3, 27.3) (§86; `test_323`) |
| **36. absolute curvature** $J_{\rm abs} = \int\lvert\det K\rvert\,dV$ (§27a, §35.4; MB §5) | $J_{\rm abs} = 2\pi^2 + 2\int(\det K)_-\,dV = \int(N_+ + N_-)\,d\Omega$ with $N_+ - N_- = 1$: above $2\pi^2$ it counts the folds, and below it excludes (the certificate, row 21); each fold sits behind a $\det\mathbb M = 0$ fence (§77.2) (`test_314` P9) | the TT Hessian at the round leaf, $\delta^2J/\lVert h\rVert^2 = -(\mu + 2)(\mu + 3)/16$: $-4.5, -15, -37.5, -78.75$ (MB Theorem 5.5) | — | pushed through a fold $y = x^2$ a smooth density becomes $f(0)/\sqrt y$, with flat quantum potential $-5\hbar^2/32my^2$, while on the leaf a uniform density keeps $Q = 0$ (37.4): a fold of the Gauss observation loses the branch label, not regularity (36.7) (§87; `test_324` P8) | — | on the fixed-volume family $r \propto 1 + \varepsilon\cos2\chi$ folds start at $\varepsilon = 1/5$; computed together, the ladder's $T$ moves before any fold, and the branch entropy (uniform leaf measure, 37.4) starts continuously, $H \simeq 1.848\,\delta^{1/2}$ against $J_{\rm abs}/2\pi^2 - 1 \simeq (500/9\sqrt2\pi)\,\delta^{3/2}$ with $\delta = \varepsilon - 1/5$, so $H \propto (J_{\rm abs} - 2\pi^2)^{1/3}$; the constant is the cubic normal form's (§87; `test_324` P4, P5) | per normal the branch entropy is at most $\ln N(\nu)$, equal at equal weights; the fold pair's $\ln 2$ is the seam's bit (rows 14, 21), and the value at the edge of the three-branch belt of a quantity that, integrated over the leaf, starts continuously (36.6, §87) | on TT, $\delta^2J = -P_1P_3/16 = -n^2(n^2-1)/16$, MB Theorem 5.5's $-4.5, -15, -37.5, -78.75$: the certificate's Hessian is the native precision operator times the obstruction's (31.8); the same count of $10$, and $\ln\det_\zeta(P_1P_3/16)\vert_{TT} = -49.0536954\ldots$ (§79; `test_315` P3, P4) |
| **37. restricted parallel spinors** (Remark 38.4, Proposition 4b.6; Bär–Gauduchon–Moroianu) | an ambient parallel spinor restricts with $\nabla_X\psi = -\tfrac12c(KX)\psi$ and constant norm, so $D\psi = \tfrac H2\psi$: all of $K$ in the Killing equation, only its trace in the Dirac contraction (`test_314` P10) | $K$ and $H$ read from intrinsic spinor derivatives; the boundary action as a spinor bilinear, $\frac1{8\pi G}\int H\,dV = (4\pi GC)^{-1}\int\mathrm{Re}\langle\psi, D\psi\rangle\,dV$ (row 29) | on the round leaf these are Killing spinors, the lowest Dirac levels $\pm3/2a$; the collar's shift $D + 3/2a$ makes the negative one a two-dimensional zero eigenspace: 19.8's rank-two crossing (§66) | the density is uniform, $1/\mathrm{Vol}$, so $Q = 0$, while $\lvert\nabla\psi\rvert^2 = \tfrac14\lvert K\rvert^2\lvert\psi\rvert^2$ | a restricted Killing spinor carried by a Möbius map solves the critical Dirac equation $D\phi = \tfrac32\lvert\phi\rvert\phi$ with $\lvert\phi\rvert^3 = u^3$, the conformal family's density (12.7), whose logarithm solves $P_3\omega + 2 = 2e^{3\omega}$ (34.5): its critical norm, where the Born density is $\lvert\phi\rvert^2$ (Borrelli–Malchiodi–Wu) (§87; `test_324` P6) | the entropy rung as a spinor bilinear, $W_1/4G = (2GC)^{-1}\int\mathrm{Re}\langle\psi, D\psi\rangle\,dV$ (row 9.7) | a uniform density has zero spatial Fisher information and entropy $\ln(W_0/V_{\rm ref})$, whose first variation under parallel displacement is $W_1/W_0$: the entropy rung is $(W_0/4G)\,dH/d\delta$ (row 9.7) | the round Dirac spectrum $\pm(k + \tfrac32)/a$, degeneracy $(k+1)(k+2)$, has $\zeta_{D^2}(z) = 2a^{2z}[(2^{2z-2} - 1)\zeta(2z - 2) - \tfrac14(2^{2z} - 1)\zeta(2z)]$ (`test_314` P10) |

**Fields 9–13.** The same thirty-seven objects in five more fields: Penrose's twistors and CR geometry, optimal
transport, contact geometry and Euler fluids, quantum information and kinematic space, and elasticity, soft matter
and topological phases. Each filled cell names the check that computes it (`test_3071`, `test_3072`, `test_3073`,
`test_685` and the main suite), or the canon result or established theorem it reads, or is marked **(lead)**. Of the
185 cells, 114 name their check, 3 cite a proposition, 32 cite canon or the literature, 21 are leads, and 15 have no
reading: 5.9, 15.9, 20.9; 8.10, 10.10, 18.10, 19.10, 23.10, 27.10; 8.11, 23.11, 24.11, 27.11; 23.12; 25.13.

The new fields hold the leaf together with its normal. In the twistor space $\mathbb{CP}^3$ of $E^4$ the fibres over
the leaf are §46's quarter-turn planes (1.9); in the unit cotangent bundle $E^4\times S^3$ the leaf with its normal is a
Legendrian and the advance is its Reeb flow (1.11); the support function is at once Brenier's potential (33.10) and
the Legendrian's generating function (33.11). Three involutions run through the spread. The inversion
$X \mapsto X/\lvert X\rvert^2$, fixed on the reflection leaf, is Penrose's conjugation (2.9) and a conformal
anti-contactomorphism (2.11). The Gauss map's exchange $K \leftrightarrow L_h = K^{-1}$, fixed on the unit round leaf,
carries the DeWitt form's energy to its entropy and the Skyrme couplings into each other (21.10, 21.12, 33.12). The
modular exchange $u \leftrightarrow \pi^2/u$, fixed at $u = \pi$, fixes the information two leaves share (35.8, §86.4)
for every helicity (26.12).

| object | 9. twistors, CR geometry | 10. optimal transport | 11. contact geometry, Euler fluids | 12. quantum information, kinematic space | 13. elasticity, soft matter, topological phases |
|---|---|---|---|---|---|
| **1. the plane of the advance** | the twistor lift $\mathcal M^5_\Sigma = \pi^{-1}(\Sigma^3) \subset \mathbb{CP}^3$ carries every quarter-turn plane of §46 at once: $(X + (\delta + it)N)\pi = (X + \delta N + tV(z))\pi$, with $V = J_+N$ sweeping the stereographic $S^2$; its Levi form has $\det\mathcal L = -\tfrac14$ at every point and Gudermannian angle $\tan(\mathrm{gd}\,\eta) = \tfrac14V^{\mathsf T}T_1(K)V$ (`test_3073` P3a, P3b) | parallel advance $X \mapsto X + \delta N$ on a convex leaf is Brenier's optimal map for the cost $\tfrac12\lvert x - y\rvert^2$, the gradient of a convex potential (Brenier 1991; McCann 1995) | in the unit cotangent bundle $S(T^*E^4) = E^4 \times S^3$ with $\alpha = N\cdot dX$ every leaf lifts to a Legendrian $\Lambda_\Sigma = \{(X, N)\}$, and parallel advance is the Reeb flow $R_\alpha = N\cdot\partial_X$ (`test_3072` WM4) | stepping along the advance by $u$ acts on harmonic $n$ as a Gaussian thermal attenuator with transmissivity $\eta_n = e^{-2nu}$ (§78.3; `test_3072` B3d; `test_660`) | the normal is a 3D elastic shell's thickness direction, its thickness the wall's $1/\Lambda$ (§34j) |
| **2. one orientation, one reflection** | Penrose's conjugation is the inversion: $\omega^\dagger(X/\lvert X\rvert^2) = \pi^\dagger$, and the $(2,2)$ norm $Z^\dagger HZ = (\lvert X\rvert^2 - 1)\lvert\pi\rvert^2$ vanishes exactly on the reflection leaf $\lvert X\rvert = 1$ (`test_3072` WM1) | Legendre–Fenchel duality $\phi \leftrightarrow \phi^*$, $\nabla\phi^* = (\nabla\phi)^{-1}$, exchanges the leaf's potential and its support potential, the transport form of the Gauss map's exchange $K \leftrightarrow K^{-1}$ (21.10; `test_3071` P4) | the normal flip sends $\alpha \mapsto -\alpha$; the inversion $X \mapsto X/\lvert X\rvert^2$ lifts to a conformal anti-contactomorphism, $\tilde N\cdot d\tilde X = -\lvert X\rvert^{-2}N\cdot dX$, reversing the Reeb flow, and an unreflected normal fails (`test_3072` B3c, C3) | (lead) the reflection leaf as the thermofield double's purification cut between ket and bra (→ 22.12) | reflection reverses the shell's orientation, $K \mapsto -K$: bending polarity and Skyrmion winding change sign (Prop 38.3) |
| **3. the wall** | the wall's degree cut $\deg \le N - 1$ in $H^1(\mathbb{CP}^3, \mathcal O(-2))$; the Born–Infeld Levi factor $(1 - s^2)^{-3/2}$ diverges at $\lvert\nabla f\rvert = 1$; the 24 Hurwitz units Hopf-project four to one onto the octahedron's six points $\{0, \infty, \pm1, \pm i\} \subset \mathbb{CP}^1$, the $D_4$ lattice's six crossing bonds at $45°$ (`test_3073` P4a, P7b) | (lead) the wall as a band-limited, entropically regularised transport cutoff at $1/\Lambda$ | the regularity threshold: embeddings rougher than $C^{1,1/2}$ carry a quadratic weak-limit defect, as Euler flows rougher than Onsager's $C^{0,1/3}$ do (Prop 38.7; §64.3) | a corrugated twistor point is a qubit whose von Neumann entropy at the wall, $\lvert\nabla f\rvert = 1$, is $0.60472$ nats ($0.87243$ bits), with $w_{\max} = 1 - 1/\sqrt2$ (`test_3072` M2) | the Hurwitz lattice is a $120°$ Plateau foam in 4D and in 3D: the 24-cell and its FCC rhombic-dodecahedron shadow, three cells to every ridge, 96 ridges; a sheet's bending $h^2\lvert K\rvert^2 \sim 1$ at $N \sim \Lambda$ (`test_3073` P7a) |
| **4. the lift** | the radial lift $r = a(1 + \varepsilon\zeta)$ shifts the Levi trace by $\delta\tau = -\tfrac{\varepsilon}{4a}V^{\mathsf T}T_1(L_\zeta)V$: its fibre mean is the dent law, $\tfrac{\varepsilon}{6a}(B^2 - 4)\zeta = \tfrac{2\pi Ga}3\delta\rho$, and its fibre variance $\tfrac{\varepsilon^2}{120a^2}\lvert\nabla_0^2\zeta\rvert^2$ is Obata's trace-free Hessian (`test_3072` B1a) | the lift's linearised Otto–$W_2$ potential (→ 28.10, 32.10; `test_3072` B1b) | the normal lift $\delta X = \varepsilon a\zeta N$ is generated by the contact Hamiltonian $H = \alpha(\delta X) = \varepsilon a\zeta$ (`test_3071` P6) | the lift moves the support area's Fisher–Rao (Hellinger) distance by $\varepsilon^2a^3g^{\rm area}_F(\zeta, \zeta)$ (→ 32.12), and the twistor qubit's purity through $\delta\tau$ (`test_3071` P9) | the dent law $(B^2 - 4)\zeta = 4\pi Ga^2\delta\rho$ is the Young–Laplace equation of a pressurised spherical membrane, $\sigma(-\Delta - 3)\zeta = a\,\delta p$ with load $\delta p = 9\pi Ga\,\delta\rho$; no mass dipole is no net force on a free bubble (`test_3072` B1e) |
| **5. the nodes and the Jacobian** | — | Madelung's equations are Hamiltonian mechanics on Wasserstein space $(\mathcal P_2(\Sigma^3), W_2)$, with Benamou–Brenier kinetic energy $\tfrac12\int\rho\lvert\nabla S\rvert^2$ and potential $\tfrac{\hbar^2}{8m}I[\rho]$ (von Renesse 2012) | the node density and phase are a barotropic Euler fluid with Bohm's quantum stress $Q$ (Madelung 1927) | several nodes: Fisher superadditivity on $(\Sigma^3)^N$ and Tsirelson's $2\sqrt2$ (§108; `test_3023`) | Thomas–Fermi's degenerate Fermi gas on the curved leaf, exact to $25/12K^2$, with the curvature correction $-\tfrac5{48}\int R\rho$ (§42.3; `test_623` P6) |
| **6. Frobenius and the slip** | a pure-gauge slip $A = d\phi$ is a flat holomorphic Ward line bundle on $\mathbb{CP}^3$, and a nonzero gravitomagnetic slip carries Ward curvature (`test_3071` P2) | continuity $\partial_t\rho + \mathrm{div}(\rho\nabla S/m) = 0$ is the Benamou–Brenier geodesic equation on $\mathcal P_2$ (Benamou–Brenier 2000) | $\omega = 0$ is irrotational flow and $\mathbf B = \nabla\times\mathbf A$ the vorticity; the homogeneous Hopf slip $e^3$ is a steady Beltrami–Euler flow, ${\star}de^3 = \pm2e^3$, with Moffatt helicity $4\pi^2\Omega^2$ (§40a.8; `test_3025` P7; `test_3071` P7) | (lead) the slip as a relative-phase gauge of the channel | the superfluid velocity $\mathbf v = \nabla S/m$, irrotational but for quantised circulation (Landau) |
| **7. the Paneitz kernel and the well** | the Fubini–Study weight is the reflection leaf's conformal factor, $2\lvert\pi\rvert^2/\lvert Z\rvert^2 = 2/(1 + \lvert X\rvert^2) = \Omega(X)$ (Prop 4a.2c), and $2\lvert\omega\rvert\lvert\pi\rvert/\lvert Z\rvert^2 = \mathrm{sech}\,\sigma$ gives the depth-2 Pöschl–Teller well, $-2\,\mathrm{sech}^2\sigma = -8\lvert\omega\rvert^2\lvert\pi\rvert^2/\lvert Z\rvert^4$ (`test_3072` B2a) | → 28.10: the Paneitz amplitude $C_{\rho,n}$ (7.4) is $\tfrac{A_P\rho_0}2G_{\rm conf}(n)$ times the mode's $W_2^2$ weight (`test_3072` B1b) | on a great $S^2$, $\Delta_{S^2}\ln(2\sin\tfrac\chi2) = -\tfrac12$, so $G_P = \tfrac1{4\pi}G_{\rm Kir}$: the Paneitz kernel is Kirchhoff's point-vortex Hamiltonian of 2D Euler flow on the sphere (`test_3072` B2c) | $\partial_{\theta_1}\partial_{\theta_2}\ln(2\sin\tfrac{\theta_2 - \theta_1}2) = 1/4\sin^2(\chi/2)$ is the kinematic-space $dS_2$ metric, $R = +2$ (Crofton); continued along the advance, $\chi = \pi + 2i\sigma$, it gives $-2\,\mathrm{sech}^2\sigma$, the Pöschl–Teller well (`test_3071` P8) | $G_P = -\tfrac1{8\pi^2}\ln r$ is the biharmonic Green function of $E^4$, $\Delta^2G_P = \delta^{(4)}$, a 4D plate's bending kernel; on a great $S^2$ it is Laughlin's $\nu = 1$ plasma (7.6; `test_3072` B3e) |
| **8. ignitions minus the continuum** | the Penrose transform's helicity-$s$ cohomology has dimension $n^2 - s^2$ per chirality on shell $n$, and the twistor Hilbert–Poincaré series is $\sum n^2q^n = q(1 + q)/(1 - q)^3$ (`test_3071` P1) | — | — | the oscillators' mutual information $I(u) = -\tfrac12\sum n^2\ln(1 - e^{-2nu})$ is $\pi^4/720u^3 - \zeta(3)/8\pi^2 + u/240$, to $4\times10^{-50}$ at $u = 0.05$ (§78.3, §86; `test_3071` P9) | the Casimir sum $\zeta(-3)/2a + 1/8a = 31/240a$ (Remark 34j.9) pushes the closed membrane outward with pressure $31/1440\pi^2a^4$ (→ 27.13; `test_3071` P10) |
| **9. the Steiner ladder** | the twistor fibre's mean Levi trace is $\tfrac16\sigma_1$, the entropy rung's integrand, and the Kubota flux $\fint s\langle KV, \mathrm{curl}\,V\rangle = \tfrac23\sigma_2$ the energy rung's (`test_3073` P3d) | displacement interpolation of convex bodies and the transport proofs of the higher isoperimetric inequalities (Chang–Wang, Qiu); the position–normal exchange swaps the energy rung $W_2$ and the entropy rung $W_1$ (Schneider 2014) | the Reeb sweep's collar $\Phi_\delta(\Lambda_\Sigma)$; inward, it ends on Arnold's Legendrian caustics (M10; §25) | Crofton–Kubota: the mean width is the price of a shared bit, $\bar w = W_2/3\pi^2 = \tfrac{4G}{3\pi}E$, and the mean shadow boundary area $\bar A = 2W_1/3\pi = \tfrac{8G}{3\pi}S$ (the mean 2-area of the 3D orthogonal projection's boundary, $4\pi a^2$ on a sphere of radius $a$); Alexandrov–Fenchel reads $W_2^2 - 3W_1W_3 = 9\pi^3(\pi\bar w^2 - \bar A) \ge 0$ (ledger row 184; `test_3072` M2; `test_683`) | a membrane's surface tension, mean-curvature, Gaussian-rigidity and genus terms are $W_0$ to $W_3$; the equal double bubble has $W_0 = 4V$ and $J_{\rm outer}/2\pi^2 = \tfrac53 + \sqrt3/\pi \approx 2.218$ (`test_3073` P2a, P2c) |
| **10. $n = 3$ and the chiral split** | $\mathrm{Spin}(4) = SU(2)_+\times SU(2)_-$ splits the twistor fibres into $\mathbb{CP}^1_+\sqcup\mathbb{CP}^1_-$; the quarter turn $\gamma_4\gamma_a = -I_a$ gives a one-line proof of the Hurwitz Wilson-fermion obstruction (ledger row 163; `test_3073` P7c) | — | the left and right coframes of $SU(2) = S^3$ split the curl into opposite-chirality Beltrami fields, ${\star}de^a = +2e^a$ and ${\star}d\tilde e^a = -2\tilde e^a$, the first a tight contact form, $de^3 = 2e^1\wedge e^2$ (`test_3071` P7) | in the Weyl basis a Dirac spinor is two commuting chiral qubit registers, $[J_+, J_-] = 0$, $P_\pm = \tfrac12(1 \pm \gamma_5)$ (`test_3071` P9) | (lead) the chiral split as a 3D topological insulator's two surface Weyl cones of opposite chirality (→ 37.13) |
| **11. smooth background and corrugations** | the flat $\mathbb{CP}^3$ is not deformed; a corrugation blurs the CR line into a mixed $2\times2$ density matrix, $w = 1 - 1/\sqrt{1 + a^2}$, $\det = w(1 - w)\sin^2\theta$, whose excess $V^{\mathsf T}T_1(S_{\rm eff})V$ carries both helicities, $h_Rz^2 + h_L\bar z^2$, with variance $\tfrac4{15}(h_+^2 + h_\times^2)$; Penrose's fields see $\delta^{ij} - S^{ij}_{\rm eff}$ and the clock $1 + \mathrm{tr}\,S_{\rm eff}$ (`test_3073` P4b) | $W_2(\Sigma_0, \Sigma_N) = O(a/N) \to 0$ while the area stays at $\tfrac2\pi\sqrt{1 + a^2}\,E(\tfrac{a^2}{1 + a^2}) = 1 + \tfrac{a^2}4 - \tfrac{3a^4}{64} + \cdots$, $1.21601$ at the wall: area is only lower semicontinuous, as in Nash–Kuiper (`test_3072` B2b) | convex integration on both sides: the corrugation's $K\wedge K$ defect at $C^{1,1/2}$ is gravitational-wave energy (ledger row 70, Prop 38.7), as Onsager's $v\otimes v$ defect at $C^{0,1/3}$ is turbulent Reynolds stress (`test_680`; `test_3062`) | each corrugated twistor point is a depolarising qubit channel $\Pi_H(0) \mapsto \bar\Pi_H(z)$ carrying both helicities: pure on Flamm's smooth leaf, mixed on Kerr's (`test_3073` P4b, P9b) | isometric wrinkling and crumpling of a compressed sheet (Cerda–Mahadevan; Bella–Kohn; ledger row 96) |
| **12. $\ell = 1$** | $Sp(1,1)/\{\pm1\} = SO^+(4,1)$, of dimension $10 = \zeta_{TT}(0)$, preserves $\mathbb{PN} = \pi^{-1}(S^3)$ (M4; ledger row 191) | McCann's map between spherical Cauchy densities is $\tan\tfrac\chi2 = \tfrac{1 - b}{1 + b}\tan\tfrac\theta2$; at the round leaf $g_{W_2} = \tfrac d{d+1}g_{\mathbb H^{d+1}} = \tfrac1dg_F$, $\tfrac34g_{\mathbb H^4}$ at $d = 3$, and $D_{\rm KL} = -3\ln(1 - \lvert b\rvert^2) + \tfrac32\lvert b\rvert^2$ on $S^3$ (`test_3072` M1; `test_3071` P4) | the conformal contactomorphisms of $\mathbb{PN}$, $Sp(1,1) = SO^+(4,1)$ (Penrose–Rindler) | the spherical Cauchy family saturates the sharp spherical Heisenberg–Cramér–Rao bound $d^2/4$ as $b \to 0$ in every dimension $d$, crossing the conformal Fisher / resistor ladder $d^2/(d+1)$ uniquely at $d = 3$ (value $\tfrac94 = \sigma$), rising to $\tfrac{81}{16}$ as $b \to 1$ (`test_3073` P6b) | the rigid, strain-free translations of a free shell (§25a) |
| **13. the Flamm throat** | Flamm's twistor lift has positive Levi trace $\tau = \tfrac{\sqrt{2M}}{8\rho^{3/2}}(1 + 3\cos^2\theta)$; at the horizon its radial value is $1/4M = \kappa = 2\pi T_H$, four times the tangential; the DeWitt balance $2\fint\lvert\mathrm{curl}\,V\rvert^2 = \fint\lvert\mathcal L_Vg\rvert^2 = 3/4M^2$ (`test_3073` P9a, C1) | on the Flamm slice $R_{ss} = -2M/r^3$, $R_{\theta\theta} = R_{\phi\phi} = M/r^3$, $R = 0$; the meridional Ricci curvature is $-1/4M^2 = -4\kappa^2$ at the horizon, so the neck is not $\mathrm{CD}(0, 3)$ (`test_3071` P3) | the Reeb flow's caustics on Flamm sit at $t_{\rm in} = -2M$ and $t_{\rm out} = 4M = 1/\kappa$; $V = J_+N$ solves the steady Euler equations on the throat, $z = 0$, with Bernoulli pressure $\tfrac34\cos^2\theta$, and off the throat a vorticity source $\propto z/4M$ appears (`test_3072` B1c, C1) | the sheet swap $Z \to -Z$ is a two-mode squeezed vacuum with $\tanh r_\omega = e^{-4\pi M\omega}$ at $\beta = 8\pi M$; Flamm's twistor qubit is pure (`test_614`; `test_685` P2) | the $p$-necks $\rho'^2 = 1 - (r_0/\rho)^p$ have $k_{\rm mer}/k_{\rm sph} = -p/2$ and $J = 2\pi^2$ for every $p > 0$: $p = 1$ is Flamm ($R = 0$) and $p = 4$ the 3D minimal catenoid ($H = 0$), whose height $Z_{\max}/r_0 = \Gamma(\tfrac14)^2/4\sqrt{2\pi}$ gives $E_4(i) = \tfrac{48}{\pi^4}(Z_{\max}/r_0)^4$, the self-dual value of §86.5 (`test_3072` B2e, C4) |
| **14. the degenerate seam** | the Levi form's first Newton tensor stays positive, $T_1(K) > 0$, across generic fold seams ($\varepsilon = \tfrac15$) and the DeWitt cone ($\varepsilon = \tfrac3{11}$), reaching the Levi-flat $\tau = 0$ only at the 2-convexity wall $\varepsilon = \tfrac13$ (`test_3042`; `test_3073` P3b) | the Brenier potential loses strict convexity, $\det L_h \to \infty$ with $L_h = K^{-1}$: Monge's map gives way to Kantorovich's plan (→ 36.10) | Arnold's $A_1$ folds and $A_{2m-1}$ cusps of the Legendrian front, with onsets $\delta^{2 + 1/2m}$ (M10, Theorem 5.1) | the fold edge is a one-bit erasure channel: the branch label is lost, $\ln 2$ (14.7; `test_3072` B2b) | (lead) the seam as a thin shell's buckling or snap-through |
| **15. the tension $\sigma$** | — | the spherical Cauchy family $\rho_b = u_b^d$ saturates both the sharp $\mathrm{CD}(d - 1, d)$ log-Sobolev inequality, $D_{\rm KL}/I \to 1/2d = \tfrac16$ (§34n), and Talagrand's, $W_2^2/D_{\rm KL} \to 2/d = \tfrac23$, with $I/W_2^2 \to d^2 = 9 = 4\sigma$ (`test_3072` B3b) | the surface tension of soap bubbles in $E^4$, $\Delta p = \sigma H$, the round sphere the only closed solution (Alexandrov; `test_3072` B1e) | the complete-graph tensor ladder $d^2/4$ meets the conformal Fisher ladder $d^2/(d + 1)$ only at $d = 3$, at $\tfrac94 = \sigma$, OpenAI's tripod exponent (ledger row 184; `test_651`; `test_683`; `test_688`) | the membrane's isotropic pre-tension is $\sigma = \tfrac94$ (`test_3072` B1e) |
| **16. the closed leaf** | $\pi^{-1}(S^3) = \mathbb{PN} \cong S^3\times S^2$, Penrose's null twistors (Penrose–Rindler) | the unit $S^3$ has $\mathrm{Ric} = 2\gamma$, so it is $\mathrm{CD}(2, 3)$ and carries the sharp log-Sobolev and Talagrand inequalities (Lott–Villani; Sturm 2006) | the Hopf form is a contact form on $S^3$, the standard tight one, unique up to isotopy (Eliashberg; `test_3071` P7) | each leaf has a finite-dimensional band-limited Hilbert space, with no cloning and no signalling on one closed leaf (§58; §108.3) | (lead) the closed leaf as the boundary of the 4D bulk $B^4$: a topological insulator's Callan–Harvey anomaly inflow |
| **17. the stiffness kernel** | the twistor space does not see a uniform rescaling of the stiffness: $g(cK) = c^{1/2}g(K)$, so a constant stress rescales the leaf and leaves $\mathbb{CP}^3$ alone (Prop 34k.7; `test_3071` P2) | $K > 0 \iff g(K) > 0$ keeps the Benamou–Brenier cost $\int g_{ij}v^iv^j\rho\,dV$ strictly convex and its $W_2$ geodesics unique (`test_3071` P4) | (lead) the cap $K = \sigma\delta + T > 0$ as the elliptic bound against finite-time singular flow on a leaf (Prop 40.3) | $K > 0$ keeps the induced relative-entropy form $D_{\rm KL} = \tfrac12\int\sqrt g\,g^{ij}\partial_ih\,\partial_jh$ positive (§65; `test_308` P6) | Maxwell's stress has eigenvalues in $[-u, u]$, reaching $-u$ for $\mathbf E\parallel\mathbf B$, so the Legendre–Hadamard condition $K = \sigma I + T^{\rm EM} > 0$ holds exactly when $u < \sigma$ (Prop 40.3; `test_3071` P11) |
| **18. the four-dimensional 2-form** | $V = J_sN$ on $S^3(a)$ builds the self-dual and anti-self-dual vacuum Maxwell fields $F_s = e^{-2\sigma}(d\sigma\wedge\alpha_V - s{\star}_3\alpha_V)$, ${\star}_4F_s = -sF_s$, at Prop 40.1's gap $\omega = 2/a$ (`test_3071` P11) | — | Arnold's bound $E_M \ge \lvert\mathcal H_M\rvert/a$ for a field on $S^3(a)$ is saturated by the lowest curl eigenfields, §40a.8's Hopf–Beltrami fields, $\nabla\times\mathbf B = \pm\tfrac2a\mathbf B$ (Woltjer; `test_3071` P7) | the photon adds $+\tfrac{11}{120}u$ to the information two leaves share, in the $(E_4, E_2)$ hierarchy (→ 26.12; `test_3073` P8a) | $F_s\wedge F_s = -2se^{-4\sigma}\,d\mathrm{Vol}_4$ (with $d\mathrm{Vol}_4 = d\sigma\wedge d\mathrm{Vol}_{S^3(1)}$ the unit-cylinder 4-form; the integral $\int_{\sigma\ge 0} F_s\wedge F_s = -s\pi^2$ is metric-independent): a 4D topological insulator's $\theta$-term, its magnetoelectric response (`test_3071` P11) |
| **19. instantons and Chern–Simons levels** | the Atiyah–Ward null-correlation bundle; the BPST density is $192/(1 + \lvert X\rvert^2)^4 = 12\,\Omega(X)^4$, charge one (`test_3072` B3a) | — | Moffatt's helicity is the abelian Chern–Simons invariant, $\int_{S^3}v\wedge dv = +4\pi^2$ for the left Hopf flow and $-4\pi^2$ for the right, and zero for gradient flows (`test_3071` P7) | (lead) the levels $Q = \Delta CS$ as superselection or code sectors, with the collar's quarter-turn phase $+i$ (→ 19.13) | the collar's reduced eta $\bar\eta = \tfrac54 \equiv \tfrac14$ gives the boundary phase $e^{2\pi i\bar\eta} = i$, a quarter turn, as on a topological insulator's surface (§66.4); the BPST charge is the second Chern number of Zhang–Hu's four-dimensional quantum Hall effect on $S^4$ (`test_3072` B3e) |
| **20. the measure** | — | Otto's calculus: heat flow is the $W_2$ gradient flow of Shannon entropy, and de Bruijn's identity is its dissipation rate (Jordan–Kinderlehrer–Otto 1998; §58.1) | (lead) a Gibbs ensemble on the contact phase space | along the advance the measure is a Markov Gaussian channel: $I(A; C\mid B) = 0$ and Petz recovery is exact (§80.4; `test_660`; `test_3072` B3d) | a tense membrane's thermal fluctuation spectrum, Helfrich's capillary waves (§34ca) |
| **21. the Gauss map and its degree** | $\omega(\delta) = (X + \delta\nu)\pi$ ties the advance to the Gauss map $\nu: \Sigma^3 \to SU(2)$; a soap film ($H = 0$) has zero fibre-averaged helicity, its Levi-flat cone the asymptotic cone (`test_3073` P3d) | the Gauss map pushes the leaf's measure forward to the area measure, $\nu_\#\mu_\Sigma = \mu_{\rm area}$; the Skyrme density exchange under $K \leftrightarrow L_h = K^{-1}$ up to the Jacobian factor $(\det L_h)^{-1}$ (exact on $\det K = 1$; $a \mapsto 1/a$ on $S^3(a)$) (`test_3072` WM3) | the Legendrian front map $\Lambda_\Sigma \to S^3$; a soap film's fibre-averaged Moffatt helicity is zero (`test_3073` P3d) | across the Gauss map the DeWitt form exchanges energy and entropy, and exchanges the quadratic and quartic Skyrme densities up to the Jacobian factor $(\det L_h)^{-1}$ (exact on $\det K = 1$; $a \mapsto 1/a$ on $S^3(a)$) (`test_3072` WM2, WM3) | a 3D Skyrmion or Hopfion of charge $\chi = 1$, held by $\lvert G\rvert^2$; a soap film's intrinsic Skyrme strain is $D = -\mathrm{Ric}$, and the equal double bubble sits $2.218$ times above the round floor (`test_3072` WM3; `test_3073` P1a, P2c) |
| **22. reflection positivity** | → 2.9: the $(2,2)$ Hermitian form $H$ on $\mathbb{CP}^3$ (`test_3072` WM1) | Nelson's Ornstein–Uhlenbeck semigroup contracts $W_2$ by $e^{-nu}$ on shell $n$, exactly on Gaussian lifts: $e^{-3u}$ in $W_2$ and $e^{-6u}$ in $W_2^2$ on $n \ge 3$ (§80.4) | → 2.11: the reflection lifts to a conformal anti-contactomorphism reversing the Reeb flow (`test_3072` B3c) | forward reflection positivity is the Choi–Jamiołkowski positivity of the channel: on its two-level (zero/one-excitation) truncation (qubit amplitude damping), the Choi eigenvalues $\{0, 0, 1 - \eta, 1 + \eta\}$ are nonnegative iff $0 \le \eta \le 1$, i.e. $u \ge 0$ (and the full Gaussian pure-loss channel is likewise CPTP iff $0 \le \eta \le 1$) (`test_3072` B3d, C2) | (lead) the bulk's reflection positivity as the unitarity of the boundary's Callan–Harvey phase (→ 16.13, 19.13) |
| **23. spin and statistics** | the CPT rotation $-I_4$ (§107) acts linearly on $\mathbb{CP}^3$ as $-H: (\omega, \pi) \mapsto (-\omega, \pi)$, $\gamma_5$ in $\mathrm{Spin}(4)$ (`test_3072` B2a) | — | — | — | the Finkelstein–Rubinstein phase $(-1)^B = -1$ of the charge-one Skyrmion (21.13): fermionic exchange from the leaf's topology (`test_3071` P11) |
| **24. the first leaves** | helicity-2 Penrose cohomology $H^1(\mathbb{CP}^3, \mathcal O(-6))$ has dimension $n^2 - 4$ on shell $n$: none at $n = 1, 2$, below $\Lambda a = \sqrt8$, and $10 = 5_+\oplus5_-$ at $n = 3$ (`test_3071` P1) | below $\Lambda a = \sqrt8$ the leaf's $W_2$ transport reduces to the four-parameter Möbius ball $\mathbb H^4$, with no shape cost (→ 24.1, 12.10) | — | below $\sqrt8$ the gravitational code space is one-dimensional, zero qubits: Penrose's Weyl hypothesis in information terms; at $N = 3$ nine modes ignite, sharing $I = -\tfrac92\ln(1 - e^{-6u}) \approx \tfrac92\ln\tfrac1{6u}$ (`test_3072` B2d; `test_685` P1) | the shell spectrum $E(n) = \tfrac\sigma2(n^2 - 4) + \tfrac{\kappa_b}{2a^2}(n^2 - 4)^2$ vanishes at the translations $n = 2$, so nothing buckles below $\sqrt8$, and nine quadrupolar buckling modes ignite at $n = 3$ (`test_3071` P10) |
| **25. horizons** | → 13.9, 30.9: the horizon Levi traces of Flamm and Reissner–Nordström (`test_3073` P9a; `test_3072` B3a) | the meridional Ricci curvature $R_{ss} = -f'/r$ rises outward from its minimum $-2\kappa/r_+$ at the neck, on Flamm and Reissner–Nordström (→ 13.10, 30.10; `test_3071` P3; `test_685` P4) | $\theta = 90°$, $N\cdot\hat w = 0$, is contact tangency, $\hat w \in \ker\alpha$, and the Kubota shadow boundary of M6 | (lead) the horizon's Kubota mean shadow boundary area $\bar A = \tfrac{8G}{3\pi}S$ (9.12) as a Ryu–Takayanagi cut bounding the leaf's code entropy | — |
| **26. the stage operator and its heat trace** | the twistor Hilbert–Poincaré trace $\sum n^2e^{-2nu}$ and the helicity-$s$ degeneracies $n^2 - s^2$ are the stage operator's spectrum (→ 8.9; `test_3071` P1) | with $\mathrm{Ric} = 2\gamma$ the heat semigroup contracts $W_2$ by $e^{-2t}$, and the advance's Poisson transfer $e^{-u(B - 1)}$ by $e^{-2u}$ on $n \ge 3$ (von Renesse–Sturm 2005) | the curl ${\star}d$ on the unit $S^3$ has eigenvalues $\pm(m + 1)$, multiplicity $m(m + 2)$ per chirality, the Hopf frames $3_+\oplus3_-$ at $\pm2$ (`test_3071` P7) | every helicity's shared information in the $(E_4, E_2)$ hierarchy: the photon's $+\tfrac{11}{120}u$; the graviton's $-5\ln u$ and $-\tfrac12\ln\det_\zeta(2P_1\vert_{TT})$, its $\ln u$ cancelled in total (ledger row 40); the clock's Fisher information $I^{(0)\prime\prime} - \sum n^4/(e^{2nu} - 1) \sim \tfrac34(2\zeta(4) - \zeta(5))/u^5$ (`test_3072` B1d; `test_3073` P8a, P8b) | the shell dispersion $\tfrac\sigma2(n^2 - 4) + \tfrac{\kappa_b}{2a^2}(n^2 - 4)^2$ fixes the membrane's fluctuation spectrum on $S^3(a)$ (`test_3071` P10) |
| **27. Bernoulli numbers** | the Todd class of $\mathbb{CP}^3$, $(x/(1 - e^{-x}))^4 = 1 + 2x + \tfrac{11}6x^2 + x^3 + \tfrac{251}{720}x^4 + \cdots$, built from $B_2$ and $B_4$, gives $\chi(\mathbb{CP}^3, \mathcal O(k)) = \binom{k+3}3$ (`test_3071` P1) | — | — | $B_4$ fixes the shared information's linear tail, $u/240 = -B_4u/8$ (→ 8.12; `test_3071` P9) | the closed membrane's outward Casimir pressure, $-dE_{\rm Cas}/dW_0 = 31/1440\pi^2a^4$ (`test_3072` B2e; `test_3071` P10) |
| **28. the closed-leaf Gauss law** | → 4.9: the fibre mean of the Levi shift is $\tfrac{2\pi Ga}3\delta\rho$ (`test_3072` B1a) | the linearised $W_2^2$ of $\delta\rho_n = c(n^2 - 4)\zeta_n$ is $\tfrac{c^2}{\rho_0}\sum\tfrac{(n^2 - 4)^2}{n^2 - 1}\lVert\zeta_n\rVert^2$, which carries 7.4's amplitude; the Diósi–Penrose energy is $W_2^2$'s up to $\tfrac{n^2 - 1}{n^2 - 4} \to 1$ (`test_3072` B1b) | the contact Hamiltonian $\varepsilon a\zeta$ (4.11) makes the Gauss law a surface-pressure balance with no net dipole force (→ 28.13; `test_3071` P6; `test_3072` B1e) | the Gauss law ties the matter's energy to the mean-width price $\bar w = \tfrac{4G}{3\pi}E$ (9.12) and to the $W_2^2$ self-energy (28.10; `test_683` P5; `test_3072` B1b) | → 4.13: the membrane's Young–Laplace load $9\pi Ga\,\delta\rho$ (`test_3072` B1e) |
| **29. curvature as a boundary term** | (lead) Penrose's quasi-local mass: with the bulk flat, the charge sits in the 2-surface twistor integral (→ 9.9, 13.9) | (lead) Kantorovich duality evaluates the transport cost on the boundary marginals, $\int\phi\,d\mu_0 + \int\phi^c\,d\mu_1$, as the action is a boundary term | Kelvin and Stokes: interior vorticity and curvature flux equal the boundary circulation of $\alpha = N\cdot dX$ | (lead) the flat bulk (Prop 34b.1a) and the Reilly–Newton flux (M6; §105.1) as a codimension-two holographic encoding of the leaf's energy on a 2-surface | (lead) the bulk–boundary correspondence of a 4D topological insulator: the flat bulk pushes charge and anomaly inflow to the boundary (→ 16.13, 19.13) |
| **30. the charged throat** | on the charged throat $\tau(r_+, 0) = 1/2r_+$ and $\tau(r_+, \tfrac\pi2) = (r_+ + r_-)/8r_+^2$, so $\tau_{\rm rad} - 2\tau_{\rm tan} = \tfrac12\kappa = \pi T$; the anisotropy $4r_+/(r_+ + r_-)$ goes from $4{:}1$ at Schwarzschild to $2{:}1$ at extremality (`test_3072` B3a) | the Reissner–Nordström slice has $R = 2q^2/r^4$ and meridional Ricci curvature $-2\kappa/r_+ = -4\pi T/r_+$ at the horizon, from $-1/4M^2$ at Flamm to $0$ at extremality, the $\mathrm{CD}(0, 3)$ cylinder $\mathbb R\times S^2(M)$ (`test_3071` P3) | the Reeb caustics sit at $t_{\rm in} = -r_+$ and $t_{\rm out} = 1/\kappa$, which runs off at extremality; $V = J_+N$ is a steady Euler flow on the throat with Bernoulli pressure $\tfrac12(1 + \kappa r_+)\cos^2\theta$, from $\tfrac34$ to $\tfrac12$, and not off it (`test_3071` P5) | the extremal hole keeps a quarter of Schwarzschild's entropy at $T \to 0$, $S(M, q = M)/S_{\rm Schw}(M) = \tfrac14$, so discharge is needed, the weak-gravity route (`test_3072` B3d) | the charged neck softens: $k_{\rm mer}/k_{\rm sph} = -(r_+ - r_-)/2r_+$ goes from $-\tfrac12$ to $0$ as $R(r_+) = 2q^2/r_+^4$ rises from $0$ to $2/M^2$ (`test_3071` P11) |
| **31. the realizability operator** | a Levi-flat twistor direction exists exactly when the TT symbol has a characteristic covector; $R \ge 0$ on $\mathcal U$ makes the Levi trace positive everywhere (`test_666`; `test_3073` P3b; `test_685` P3) | the Minkowski problem: Monge–Ampère compatibility of a metric with a Brenier hypersurface in $E^4$ | the TT-characteristic directions are where the twistor field $V = J_sN$ loses contactness, $\alpha_V\wedge d\alpha_V = 0$ (`test_3073` P3b; `test_325`; `test_685` P3) | (lead) realizability as zero-error isometric encoding, $\lVert F\rVert^2$ the distortion | the compatibility condition of non-Euclidean elasticity (Kupferman–Maor–Shachar), $\lVert F(g)\rVert^2$ the residual frustration (M8, Theorem 7.3); the top rung $J_{-1/\beta}$ is 3D Born–Infeld new massive gravity, $-\tfrac18\mathrm{Heron}(\mathbb M)$ (`test_3073` P5) |
| **32. the exact radial graph** | → 4.9 (`test_3072` B1a) | the radial graph's linearised $W_2^2$ is $9\varepsilon^2a^2\sum_{n\ge2}\lVert\zeta_n\rVert^2/(n^2 - 1)$, equal to 12.10's at $n = 2$: $W_2^2 = 3b^2$, $W_2^2/2D_{\rm KL} = \tfrac13$ (`test_3071` P4) | every radial graph $X = ae^\zeta\hat x$, with normal $N = (\hat x - \nabla\zeta)/\sqrt{1 + \lvert\nabla\zeta\rvert^2}$, lifts to a Legendrian, $N\cdot dX = 0$ identically, and the lift fails without $-\nabla\zeta$ (`test_3071` P6) | four times the squared Hellinger distance of the support area, $\varepsilon^2\sum_{n\ge3}(n^2 - 4)^2\lVert\zeta_n\rVert^2$, is the Helfrich bending energy (32.13; `test_3071` P9) | the Helfrich–Canham energy $\int(H - 3/a)^2dV = \varepsilon^2a\sum_{n\ge3}(n^2 - 4)^2\lVert\zeta_n\rVert^2$ is 33.7's support-area Fisher metric, $\varepsilon^2a^3g^{\rm area}_F$ (`test_3072` B1e) |
| **33. support coordinates** | the twistor support projection $(\pi^\dagger\nu^\dagger\omega + \omega^\dagger\nu\pi)/2\pi^\dagger\pi = X\cdot\nu = h(\nu)$; its skew part has determinant $\lvert\nabla h\rvert^2$ (`test_3071` P2) | $h$ is the spherical Brenier potential: $L_h = \nabla^2h + h\gamma > 0$, with $\det L_h$ the Monge–Ampère Jacobian (→ 33.1, 33.2) | $h(\nu)$ is the generating function of the Legendrian $\Lambda_\Sigma \subset E^4\times S^3$ | the DeWitt norm of $L_h$ is the entropy, $8GS$, dual to that of $K$, the energy $8\pi GE$ (`test_3072` WM2) | (lead) $h$ as the dual Airy stress potential of a convex shell |
| **34. the shell family** | each shell's $E = \tfrac12\mathcal B(V, N)$ lives on Penrose's celestial $\mathbb{CP}^1$ (34.3); Kerr's Doran leaf has horizon shear $\beta_{\max} = a/r_+$, an eigenvalue $\varphi^2$ at extremality, and embeds smoothly in $E^4$ (ledger row 80, Prop 32.7; `test_679`; `test_3061`; `test_3073` P9b) | Brenier's monotone rearrangement in one dimension holds exactly when shells do not cross, $H > 0$; crossing raises $W_2^2$ by $2(r_2 - r_1)(\Phi_2 - \Phi_1) > 0$ (`test_3071` P4) | (lead) the shell area form $\omega = (\Phi^2/E^2)\,dp\wedge dq$ obeys $\partial_r\omega = (2H/\Phi)\,\omega$: no crossing as monotone symplectic area | (lead) the nested shells as a Markov chain of attenuator channels with data-processing monotonicity (→ 20.12) | no shell crossing, $H > 0$, is finite elasticity's positive-Jacobian non-interpenetration condition (ledger row 99) |
| **35. placement** | the concentric advance acts by $D_\sigma = \mathrm{diag}(e^{\sigma/2}I_2, e^{-\sigma/2}I_2)$ and placement by the unipotent $T_V$, $X \mapsto X + V$, both in $SL(4, \mathbb C)$; $T_V$ breaks the $(2,2)$ norm (`test_3071` P2) | the Benamou–Brenier cost $\int\lvert\partial_\tau X\rvert^2dV$ is least at concentric placement, $\dot V = 0$ (§25, §25a; `test_178`) | (lead) the space of leaves $dS_5$ as a symplectic reduction | the space of leaves is holography's kinematic space $dS_5$ (§77.6(b)): concentric placement has the most proper time, the least shared information and the largest joint entropy (§80; `test_316`) | the rigid, strain-free motion of the centre of mass (§25a) |
| **36. absolute curvature** | the folded CR hypersurface keeps $T_1(K) > 0$ across generic Gauss folds ($\varepsilon = \tfrac15$) and reaches the Levi-flat $\tau = 0$ only at the 2-convexity wall $\varepsilon = \tfrac13$ (→ 14.9; `test_3042`) | the folded inverse Gauss map $\nu^{-1}: S^3 \rightrightarrows \Sigma^3$ is a Kantorovich plan with weights $p_j \propto 1/\lvert\det K(x_j)\rvert$, its disintegration entropy one bit at the fold edges and $1.5$ bits at the three-branch centre (`test_3072` B2b) | above $2\pi^2$ the Legendrian front over $S^3$ develops Arnold's caustics, folds and cusps, counted by $N_+ + N_-$ (→ 14.11; M10) | the fold belt's branch entropy $H(\nu) \le \ln N(\nu)$ (36.10) is erasure across the Gauss map, starting continuously as $(J_{\rm abs} - 2\pi^2)^{1/3}$ (§87; `test_324`) | $J_{\rm abs} - 2\pi^2 = 2\int(\det K)_-\,dV$ is a snapped shell's inverted overhang (M1) |
| **37. restricted parallel spinors** | Penrose's 3D twistor operator gives $\mathcal P_X\psi_s = \pm\tfrac12K^{\rm tf}(X)\cdot\psi_s$; the same-chirality field $V = J_sN$ has $\mathrm{curl}\,V = sT_1V$, fibre mean $\tfrac23\sigma_1$, variance $\tfrac2{15}\lvert K^{\rm tf}\rvert^2$, $\fint\lvert\mathcal L_Vg\rvert^2 = 2\lvert K^{\rm tf}\rvert^2$ and $R = \tfrac32\fint\lvert\mathrm{curl}\,V\rvert^2 - \tfrac34\fint\lvert\mathcal L_Vg\rvert^2$; the cross-chirality pair gives the height equations $\nabla u = -KW$, $\nabla W = uK$ (§105.1, M6; `test_3073` P3c, P3d) | the uniform density $\rho = 1/W_0$ is an equilibrium, $Q = 0$ (37.4; Q1) | $V = J_sN$ is a steady Beltrami–Euler flow on the round $S^3$, $\mathrm{curl}\,V = 2sV$ (`test_3073` P3d) | (lead) the chiral spinor pair as a qubit pair carrying the Reeb flow and the height functions | a 4D topological insulator's Weyl and Dirac surface states; on a minimal film ($H = 0$) the restricted parallel spinors are harmonic, $D\psi = 0$ (Bär–Gauduchon–Moroianu; M10) |

**What the table says.** Thirty-seven objects, thirteen fields, and no free parameter anywhere in it: $G$,
$\sigma$ and $\Lambda$ are fixed by the ceiling and the step (§34j, §62), and every number in the
cells — $6\pi$, $9/4$, $1/12$, $1/24$, $31/240$, $11/120$, $2\pi$, $\sqrt8$, $3/2$ — is computed,
not chosen. The cells are not numerical agreements that could be coincidences. Almost every one is
an identity, the same equation written in two fields' notation: the dent law and $\delta^{(3)}R$,
the Paneitz kernel and the four-dimensional Coulomb gas, the Vandermonde and the Slater
determinant, theta inversion and the OS reflection, a graph's curvature and Lam's divergence,
Jost's complex boost and the rotation in §46's plane, the heat kernel's $R/6$ and the shift that
makes $G$. An identity cannot be a coincidence. Whether nature is the leaf is what the kill conditions and
the live tests decide ($w$, $r$, birefringence; §37).
What is not an identity is the pattern: one wall, one orientation and one closed leaf doing every
one of these jobs at once, across fields that outside KS do not talk to each other, with nothing
tuned to make a row work and no row needing a new object. That pattern is the result. Rows 31–37 add one more:
their operators are all functions of the stage operator $\sqrt{D_0}$ (§78.1). Fields 9–13 add the same numbers in
new notation: the dent law as a Levi shift's fibre mean (4.9) and as Young–Laplace (4.13), $\tfrac94$ as the sharp
spherical Heisenberg bound (12.12) and the membrane's tension (15.13), the shared-bit price as a mean width (9.12),
the self-dual $E_4(i)$ as the height of the minimal catenoid (13.13).

Row 3's Born–Infeld reading (3.5) is an identity: Remark 5.5's continued tension is the maximal-surface Lagrangian,
so the wall is Born–Infeld's field bound.

**Names reached in the matrix:** de Broglie, Bohm, Valentini, Bateman–Cunningham, Sen, Barbero, Immirzi,
Sasaki–Stewart and Lyth–Malik–Sasaki ($\delta N$, §63), Lam, Minkowski, Guan–Li, Ge–Wang–Wu, Brezis–Nguyen, Bony,
Borisov, Conti–De Lellis–Székelyhidi, Jost, Finkelstein–Rubinstein, Osterwalder–Schrader, Nelson, Perron–Frobenius,
Gibbons–Hawking–York, Penrose (the Weyl curvature hypothesis), McNamara–Vafa, Banks–Dixon, Banks–Seiberg,
Arkani-Hamed–Motl–Nicolis–Vafa, Almheiri–Marolf–Polchinski–Sully, Maldacena–Susskind, Dirac, Nambu–Goto, Born–Infeld,
Schwinger, Bernoulli, Euler–Maclaurin, Voiculescu, Laugwitz, Unruh, Deser–Levin, Bunch–Davies, Mottola, Allen,
Hurwitz, Celmaster, Wilson, Veltman, Chamseddine–Connes, Skyrme, Faddeev, Ferus, Rivertz, Lawn–Roth,
Casini–Huerta–Myers, Wald, Komar, Bondi, Christodoulou, Dürr–Goldstein–Zanghì, Gisin–Polchinski, Tsirelson,
Bose–Marletto–Vedral; in fields 9–13, Penrose (twistors), Ward, Atiyah, Brenier, McCann, Otto, Benamou–Brenier,
Lott–Sturm–Villani, Talagrand, von Renesse, Arnold, Moffatt, Woltjer, Eliashberg, Kirchhoff, Choi–Jamiołkowski, Petz,
Helfrich–Canham, Plateau, Kupferman–Maor–Shachar, Cerda–Mahadevan, Zhang–Hu; as leads, Kähler–Dirac, Ryu–Takayanagi,
Callan–Harvey.

---

# Part 24 — Relation to existing work

*This Part collects the document's attributions and records what was checked and how.*

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 145 | the lift's fourth-order kernel has spectral dimension 2 | derived | Prop 4a.2d (§96) |
| 146 | the leaf's free energy in closed form | derived | prior art: ADLS eq. (50); KPS eqs (91), (99) (§99) |
| 166 | what two leaves share is a sum of one-leaf free energies over the gap's harmonics; $\sigma_3$ counts harmonic × winding | derived | §86, §99 (§99) |

## §36b. Read in full

| | bearing |
|---|---|
| **Thomas**, *Riemann spaces of class one and their characterization*, Acta Math. **67** (1936) 169–211 | **the closest antecedent.** The algebraic-characterization programme; the double adjugate (9.3); the $\pm\sqrt{\cdot}$ solution (9.4); the reality conditions; the **type number** $=\operatorname{rank}b$; continuity and differentiability of $b$ in $g$ (§9); the $\varphi^3$ clearing (§10); and **§11's necessary-and-sufficient conditions on a simply connected domain** — see Remark 11.4h |
| **Vilms**, J. Differential Geom. **12** (1977) 197–202 | the bivector method. **His curvature operator on $\Lambda^2$ is $\mathbb M$** at $n=3$, by Hodge duality, and **his Theorem 3(ii) — $\det R > 0$ for $n\equiv3\pmod4$ — is the gate of Corollary 11.5** |
| **Fodor**, arXiv:1908.11616 | the ceiling $g^{ab}h_{;a}h_{;b}<1$, the height-function structure, and the same $\pm$ — reached through the logarithm of the curvature operator rather than the adjugate |
| **Baştuğ**, arXiv:2604.09387 and 2604.11130 | quantitative rigidity for codimension-one immersions. **2604.11130 handles a COMPLETE target and is the one that applies to $E^4$; 2604.09387 requires the target compact** |
| **Alpern–Kupferman–Maor**, Forum Math. Sigma **12** (2024) e43 | stability of isometric immersions of hypersurfaces |
| **Dajczer–Jimenez–Vlachos**, arXiv:2005.05016 | conformal infinitesimal variations, completing Cartan 1917 — **for $n\ge5$; $n=4$ is unsettled there and $n=3$ not addressed** |
| **Hasanis–Vlachos**, math/0604237 | a **deformation** question — given one immersion, which other metrics are realizable — not the realizability question |
| **Ge–Wang–Wu**, arXiv:1211.3645, Adv. Math. **266** (2014) | the Gauss–Bonnet–Chern mass from the Lovelock densities, and Alexandrov–Fenchel used to prove Penrose inequalities. **Their object is a limit at infinity on an asymptotically flat manifold, built from intrinsic Lovelock densities; §34g's is a compact body in flat space, built from the second fundamental form — and they BOUND a mass from below where §34g uses the EQUALITY CASE to SELECT a geometry** |
| **Brendle–Hung–Wang**, arXiv:1209.0669 | a Minkowski-type inequality which, in this document's normalisation, reads $\int\sigma_1 \ge 3(\int\sigma_3)^{1/3}(\int\sigma_0)^{2/3}$ with equality on the sphere — see Remark 34g.3 |
| **Jacobson–Satz**, arXiv:1308.2746 | **"non-minimal couplings affect the bulk but not the boundary couplings"** — the grading of §34i seen from the renormalization side, and the reason in Remark 34l.1 |

---

## §36c. Standing on classical results

**Beez** (1876), **Killing** (1885), **Allendoerfer** (1939) — rigidity for
$\operatorname{rank}K\ge3$, and Remark 11.4b. **Sbrana** (1909) and **Cartan**
(1916) — its complement, §26b. **Segre** and **Levi-Civita** — the isoparametric
classification, Theorem 26b.1. **Huisken**, J. Reine Angew. Math. **382** (1987)
35–48 — §26c. **Chow–Hamilton**, Turkish J. Math. **28** (2004) — the cross
curvature flow. **Jacobson**, gr-qc/9404039 — §34l. **Hadwiger**, and monotone
Hadwiger — §34a and §34h. **Schneider**, *Convex Bodies*, CUP 2014. **Myers**, and
the Kounterterm literature — Lovelock boundary terms as polynomials in the
extrinsic curvature, **with an even/odd split**, which §34a must be positioned
against.

---

## §36d. Read but not in full, or not read

| | |
|---|---|
| **Rozenson**, Izv. Akad. Nauk SSSR **4** (1940), **5** (1941), **7** (1943) | a third independent solution of Gauss and Codazzi, cited by Vilms and apparently nowhere else. **Russian, three parts, not read.** *If it contains Remark 11.4c's reformulation, that attribution changes* |
| **Kupferman–Maor–Shachar**, arXiv:1701.08892 | *"if $\mathcal M$ cannot be immersed isometrically, the infimal elastic energy is positive"* — **the quantitative form of non-realizability**, quoted from Alpern–Kupferman–Maor, not from the source |
| **Cheeger–Colding** (1997) | intrinsic Ricci bounds and almost-rigidity. The control here is on $K$, not $\mathrm{Ric}$; *the technique is the natural tool for a quantitative version of §26a (ledger row 78)* |
| **Lu and Shao**, arXiv:2611.20084 | the overlap Weyl fermion is not reflection positive at finite spacing; the overlap Dirac fermion is. **Abstract read.** *§109.4: the Hurwitz-unit overlap Dirac fermion is reflection positive (row 163, `test_700`)* |
| **Kikukawa and Usui**, arXiv:1005.3751 | free overlap Dirac fermions are reflection positive under link reflection. **Abstract read.** *§109.4* |
| **Horváth**, hep-lat/9808002; **Bietenholz**, hep-lat/9901005 | no Ginsparg–Wilson operator on the hypercubic lattice is ultralocal (Horváth for the standard relation, Bietenholz for every Ginsparg–Wilson kernel): exponential decay at best. **Abstracts read.** *§109.4* |
| **Hernández, Jansen and Lüscher**, hep-lat/9808010 | Neuberger's operator is local, with exponentially decaying tails, for smooth gauge fields. **Abstract read.** *§109.4* |
| **Narayanan and Neuberger**, hep-lat/9307006; **Narayanan**, hep-lat/9802018 | the chiral determinant is the overlap of two Fock ground states of Hamiltonians with masses of opposite sign; a Ginsparg–Wilson determinant factorises into two complex-conjugate chiral factors, each such an overlap. **Abstracts read.** *§109.4* |
| **Suzuki**, arXiv:2608.19948 | de Sitter's one-particle product composed with the equatorial reflection is positive on the complementary series exactly at the scalar conformal unitarity bound (Neeb and Ólafsson), giving an AdS Hilbert space. **Abstract read.** *The same positivity with another reflection: §4a's is through a leaf, along the advance* |
| **Casasola**, Research Square (2026), doi:10.21203/rs.3.rs-10377336/v1 | a $\mathbb Z_2$ energy-parity subtraction makes induced gravity finite at one loop, $G$ the residue of the logarithmic term and $S = A/4G$ an identity between finite quantities. **Abstract read.** *On the walled leaf nothing diverges to subtract: $G = 6\pi/\Lambda^2$ by counting (Remark 34j.11) and the area law from the same cutoff (§34l)* |

**Convention.** *A source is listed in §36b only if it was read end to end. Items
cited from a secondary source are in §36d and marked as such.*

---

## §60. Positioning: what is classical and what is new — Holds
1. **Chiral connections and realizability (§38, `test_295`).**
   - *Classical.* Ashtekar's self-dual connection $A = \Gamma + \gamma K$ needs $\gamma = \pm i$ in
     Lorentzian signature, so it is complex (Sen, Ashtekar; Barbero and Immirzi's real $\gamma$).
     In Euclidean signature $\mathfrak{so}(4)$ splits into two real halves and the self-dual
     connection is real ($\gamma = \pm1$). Parallel spinors restrict to generalized Killing spinors
     (Bär, Gauduchon and Moroianu; Remark 38.4).
   - *New in KS.* The Gauss solve $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ is a function
     of the intrinsic metric alone. With $A^\pm = \Gamma \pm \tilde K$ the Gauss part vanishes
     identically for every metric on the branch, and the realizability operator is half the
     chiral curvature difference, $F(g) = \mathrm{Cod}(\tilde K) = \tfrac12\big(F(A^+) - F(A^-)\big)$
     (Corollary 38.2). [E4] Flatness of both is a selection condition that excludes the smooth TT
     sector, not a variable to evolve.
2. **Gravitoelectromagnetism and rotation (§§32–33, §42.4, Corollary 2.5, §49, §54.7).**
   - *Classical.* The gravitoelectric/gravitomagnetic split, with $\mathbf B = \nabla\times\mathbf A$
     the vorticity in $n = 3$; the conformal invariance of the four-dimensional 2-form
     (Bateman–Cunningham).
   - *New in KS:*
     - the leaf around a spinning hole is known exactly: no meridional drift at any order, scalar
       curvature $-4Ma^2rP_2(\cos\theta)/\Sigma^3$ and a nonzero Cotton tensor, so it carries $\ell = 2$
       tensor content at $O(a^2)$, the shape of the gravitomagnetic shear $B_rB_\theta \propto \partial_\theta P_2$,
       as admissible corrugation (Theorems 32.3–32.4, Corollary 32.6, §42.4); around a star the drift
       measures $Q - Q_{\rm Kerr}$ (Theorem 33.2);
     - the photon's scale-blindness on the stack gives $u_w = 0$ (Corollary 2.5), and its
       multiplicity $2(m^2-1) = 2\lambda_m$ leaves $G$ alone (§49);
     - $s - \tfrac12$ is the field conjugate to the gravitoelectric lift, the advance-index part that
       OS turns by $i$ (§54.7).
3. **Liouville, the Paneitz Coulomb gas and the collective wake (§4a.2d, §42, §54.7, §58.6).**
   - *Classical.* The $c = 1$ Liouville/free-fermion duality (Das–Jevicki 1990), the Riegert–Paneitz
     anomaly action, and two-dimensional Coulomb log-gases.
   - *New in KS:*
     - on de Sitter's reflection leaf, $P^{-1} = \tfrac12\big(D^{-1} - (D+2)^{-1}\big)$, so the
       Paneitz kernel $G_P = -(1/8\pi^2)\ln(2\sin\tfrac\chi2)$ is half the difference between the
       inflaton's and the corrugation's Green functions (Proposition 4a.2d), and on a great circle it
       is Dyson's circular log-gas (§58.6);
     - the closed-leaf Gauss law conjugated by $\sin\chi$ into $-(d^2/d\chi^2 + 4)$, which makes the
       lift the collective field of the nodes, with the Fisher term as its Jacobian (Proposition
       42.1, Theorem 42.2);
     - the parallel between Liouville's reflection $\alpha \to Q - \alpha$ and Proposition 44.1's
       $s \leftrightarrow 1 - s$ (§54.7), with the amplitude that meets $\zeta$ the theta group's cusp scattering
       (ledger row 52).

4. **Codimension one.**
   - *Classical.* Janet–Cartan: a generic analytic three-metric embeds locally in $E^6$, $n(n+1)/2 = 6$ dimensions.
   - *New in KS.* The leaf has one normal direction, three fewer, so realizability is a severe filter: five
     conditions per point on the three metric components left after diffeomorphisms, overdetermined by two (§88.3),
     with the zero set of $F$ nowhere dense (MA Theorem D).

---

## §68. Constraints from known physics, sorted — Holds
*An open problem that standard physics has not solved either is not a conflict. Sorted that way:*

- **The cosmological constant: the Planck-scale tension does not gravitate, and what is left is $\ell$.** KS derives
  the first (Proposition 34k.7, ledger row 59); what sets $\ell$ is a question standard physics shares. Canon has the
  magnitude: the tension rung over the energy rung is $(\Lambda a)^2/2$, at least
  $2.9\times10^{125}$ against the observed $2\times10^{123}$ (Remark 5.6), and at saturation the induced $a_0$ equals
  $\sigma$, one scale and not two (§34m). The $\Lambda$ route holds as a reduction (§70.1): the coefficient-one de
  Sitter density, $w = -1$, $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$. What sets $\ell$ is ledger row 24.
- **$G$'s field content is closed.** Every Standard Model field is matter on the leaf:
  it enters the kernel as stress, and Corollary 34k.2 (`test_259`) says $G$ is exactly unchanged
  for four-dimensionally isotropic stress and unchanged at first order for any matter, shifting only
  at $-(\rho+p)^2/8\sigma^2$. Only the corrugation induces $G$ (Remark 34j.8), and the caps cover every
  field without a second regulator (Proposition 40.3). So $G\Lambda^2 = 6\pi$, $\sigma = 9/4$ and the
  $1/12 = -\zeta(-1)$ endpoint stand.
- **The entropy bound is closed.** To hold more than $A/4G$, a region must exceed its Schwarzschild
  bound. Ceiling–Flamm turns the leaf edge-on around it (Remark 34j.10), a horizon, and the most a horizon holds
  is $A/4G$ (Proposition 41.2, with §34l's area law as entanglement). A firewall layer on a horizon would turn the
  leaf edge-on outside itself (`test_307` P6). In KS's terms the horizon is where the leaf turns
  $90°$ (§46), and the monotone advance cannot carry it past that. Cohen–Kaplan–Nelson's argument, with
  the collapse step as a theorem.
- **Collapse is the conditional wavefunction's** (§43.3, ledger row 26). The particle is the node, so there is no
  fundamental rate, no localising noise and no spontaneous radiation, and the underground bound of 2.54 Å (Majorana
  Demonstrator; §70.2) is met at every sensitivity with no smearing length.
- **The Higgs and the inflaton have geometric homes, which standard physics does not give them.**
  - Mass is reach along the advance, and the Higgs mass sits exactly as $\gamma^nM$, the
    chirality-swapping term along the normal (§47, §66.5).
  - The Higgs vacuum manifold has the shape of the space of normals, $SO(4)/SO(3) = S^3$ (§48).
  - The inflaton lives in the reflection leaf's Paneitz well (Proposition 4a.2d) and writes the
    microwave sky as a lift through $\delta N$ (§63).
  - The potentials are hosted, and the internal bundle is unsoldered: the internal group acts transitively on the
    orbit and fixes the normal, so the Higgs orbit and the normals are tied by no map (§66.5; ledger row 42).

---

## §73. References (arXiv and others)

- Antoniadis, Mazur, Mottola, conformal invariance and the CMB: astro-ph/9611208.
- Donadi et al., an underground test of gravity-related collapse: 2111.13490. Majorana Demonstrator,
  spontaneous radiation from wavefunction collapse, $R_{\rm DP} > 2.54$ Å (with erratum): 2202.01343.
- Nesti and Percacci, graviweak unification: 0706.3307; chirality in unified theories of
  gravity: 0909.4537.
- ACT DR6 spectral index: 2503.14452.
- ACT DR6 cosmic birefringence, $\beta = 0.215° \pm 0.074°$: 2509.13654.
- Rodgers and Tao, the de Bruijn–Newman constant is non-negative: 1801.05914.
- Kurasov and Sarnak, stable polynomials and crystalline measures: 2004.05678.
- Alon, Kummer, Kurasov and Vinzant, every real-rooted exponential polynomial is the restriction of
  a Lee–Yang polynomial: 2303.03201.
- Not on arXiv: Stam (1959), the inequalities of Fisher and Shannon information; Dyson (1962), the
  circular ensembles; Dyson (2009), "Birds and Frogs"; Dyson (2013), "Is a graviton detectable?";
  Laughlin (1983), the plasma analogy.
- Not on arXiv: Landau (1911), the sum over zeros at prime powers; Lee and Yang (1952), zeros of
  partition functions; Lagarias, *Acta Arith.* 89 (1999), the positivity of $\mathrm{Re}\,\xi'/\xi$;
  Weil's criterion in Bombieri's form (2000); Coleman (1977), the $O(4)$ bounce.
- Lam, the graph cases of the Riemannian positive mass and Penrose inequalities: 1010.4256.
- Maldacena, non-Gaussian features of primordial fluctuations in single field inflationary models: astro-ph/0210603.
  Pajer, Schmidt and Zaldarriaga, the observed squeezed limit of cosmological three-point functions: 1305.0824.
- Green and Wald, a new framework for analyzing the effects of small scale inhomogeneities in cosmology: 1011.4920.
  Isett, a proof of Onsager's conjecture: 1608.08301. Not on arXiv: Isaacson, *Phys. Rev.* 166 (1968) 1263 and 1272;
  Burnett, *J. Math. Phys.* 30 (1989) 90, the high-frequency limit in general relativity.
- Frolov, the Kerr–Newman horizon of a rapidly rotating hole embedded globally in $E^4$, *Phys. Rev. D* 73, 064021
  (2006): gr-qc/0601104. Not on arXiv: Smarr, *Phys. Rev. D* 7, 289 (1973), the surface geometry of charged rotating
  black holes.
- Conti, De Lellis and Székelyhidi, h-principle and rigidity for $C^{1,\alpha}$ isometric embeddings:
  0905.0370.
- DESI DR2, BAO and cosmological constraints: 2503.14738. DES Y6: 2605.27221. BICEP/Keck 2021,
  $r < 0.036$: 2110.00483. $r < 0.034$ (Balkenhol et al., *Inflation at the end of 2025*): 2512.10613. LiteBIRD: 2202.02773.
- Almheiri, Marolf, Polchinski and Sully, the firewall: 1207.3123. Maldacena and Susskind, ER=EPR:
  1306.0533.
- Arkani-Hamed, Motl, Nicolis and Vafa, the weak gravity conjecture: hep-th/0601001. McNamara and
  Vafa, cobordism: 1909.10355. Banks and Seiberg, symmetries in gravity: 1011.5120.
- Not on arXiv (§64): Minkowski (1903), the mixed-volume inequality; Guan and Li, *Adv. Math.* (2009);
  Brezis and Nguyen, *Invent. Math.* 185 (2011), the Jacobian of Hölder maps; Jost (1957), PCT from
  the complex Lorentz group; Finkelstein and Rubinstein (1968), the exchange of extended objects;
  Penrose (1979), the Weyl curvature hypothesis; Banks and Dixon (1988), no global symmetries.
- Not on arXiv (§67): Haldane (1983), the sphere's Landau levels; Caillol (1981), the $\beta = 2$ plasma
  on a sphere; Hiai and Petz, the free entropy of unitaries; Faddeev and Pavlov (1972), scattering and
  automorphic functions; Reed and Simon IV, Theorem XIII.44.
- Blau, Narain and Thompson, instantons and the information metric: hep-th/0108122. Braverman and
  Maschler, APS for non-product collars: 1702.08105.
- Jacobson and Satz, the renormalization of the Gibbons–Hawking term: 1308.2746. Bérard and Helffer,
  Courant's property for linear combinations of eigenfunctions: 1705.03731. Not on arXiv: Fialová,
  *Ann. Henri Poincaré* (2024), APS conventions; Stanley, *An Introduction to Hyperplane Arrangements*.
- Adjacent sphere-flow work: Cabezas-Rivas and Scheuer, 2211.17040.
- The Page turnover (§41): Page, the time dependence of Hawking radiation entropy, 1301.4995. Das, Gibbons and
  Mathur, the low-energy absorption cross-section is the horizon area: hep-th/9609052. Not on arXiv: Page, *Phys.
  Rev. D* 13 (1976) 198, the massless emission rates; Zurek, *Phys. Rev. Lett.* 49 (1982) 1683, the entropy
  evaporated by a black hole; Page, *Phys. Rev. Lett.* 50 (1983) 1013, its spin-by-spin values.
- Bunch–Davies as the only vacuum (Proposition 4a.2): Planck 2018 IX, primordial non-Gaussianity, the non-Bunch–Davies
  templates (§5.2.7): 1905.05697. Not on arXiv: Mottola, *Phys. Rev. D* 31 (1985) 754, and Allen, *Phys. Rev. D* 32
  (1985) 3136, the $\alpha$-vacua.
- The $d$-leg rate (§69.3): H. Zhou, *Asymptotic spectral geometry and the complexity of tensors*, arXiv:2611.38525 (2026);
  S. Pokutta, *Exact asymptotic rank of complete-graph tensors at every order*, Lemmata 2611.00022 (2026); M. Grenfell,
  *Shared-label prices in the asymptotic spectrum of tensors*, Hexagon 2612.03435 (2026).
- The tripod route (§69.3): OpenAI, *The matrix multiplication exponent is nine fourths* (2026),
  github.com/openai/math. The shared-bit price (Proposition 34f.8): OpenAI, *Euclidean geometry in the asymptotic
  spectrum of tensors* (2026), same repository.
- The overlap (§109.4): Lu and Shao, reflection positivity of lattice chiral fermions: 2611.20084. Kikukawa and Usui,
  reflection positivity of free overlap fermions: 1005.3751. Horváth, Ginsparg–Wilson relation and ultralocality,
  *Phys. Rev. Lett.* 81 (1998) 4063, hep-lat/9808002; Bietenholz, the absence of ultralocal Ginsparg–Wilson fermions,
  hep-lat/9901005; Hernández, Jansen and Lüscher, locality properties of Neuberger's lattice Dirac operator,
  *Nucl. Phys. B* 552 (1999) 363, hep-lat/9808010; Narayanan and Neuberger, chiral determinant as an overlap of two
  vacua, *Nucl. Phys. B* 412 (1994) 574, hep-lat/9307006; Narayanan, Ginsparg–Wilson relation and the overlap formula,
  *Phys. Rev. D* 58 (1998) 097501, hep-lat/9802018.
- The conditional wavefunction (§43.3): Dürr, Goldstein and Zanghì, quantum equilibrium and the origin of absolute
  uncertainty, *J. Stat. Phys.* 67 (1992) 843, quant-ph/0308039. Not on arXiv: Gisin, *Phys. Lett. A* 143 (1990) 1,
  and Polchinski, *Phys. Rev. Lett.* 66 (1991) 397, nonlinear collapse signals; Ghirardi, Rimini and Weber, *Phys.
  Rev. D* 34 (1986) 470, the localising noise and its heating.

---

## §96. The spectral dimension of the lift's kernel is 2 — Holds (`test_635`)

[E4]. The lift's own kernel on the stack is fourth order (Proposition 4a.2d: $(w^2 + (n-1)^2)(w^2 + (n+1)^2)$ at level
$n$, degeneracy $n^2$). Its return probability on the cylinder gives spectral dimension $2.00$ at short scales. The
second-order stage operator on one walled leaf gives $3$ above the wall's scale and $0$ below it, with no plateau.
So the 2 reported at short scales by causal dynamical triangulations, asymptotic safety and Hořava gravity is, in
this base, the conformal factor's fourth-order kernel (the Paneitz row); whether it shows as a plateau depends on
where the fourth-order term overtakes the second, at or near the wall.

---

## §99. The leaf's free energy in closed form, its prior art, and what two leaves share as a sum over the gap's harmonics — Holds (`test_638`, `test_660`)

[E4]/[M]. For a scalar of mass $\nu$ on the unit leaf (levels $n^2 + \nu^2$, degeneracy $n^2$),
$$F(\nu) = \frac{\zeta(3)}{4\pi^2} - \frac\pi6\,\nu^3 - \pi\int_0^\nu\frac{t^2\,dt}{e^{2\pi t} - 1},$$
a volume term and a Bose integral at $\beta = 2\pi$, the ladder's temperature. The whole Bose integral equals the
constant, so at large mass $F$ is the volume term alone, with remainder $e^{-2\pi\nu}$ per winding of a great circle.
For a Dirac field the integral is a Fermi integral, $-2\pi\int_0^\nu(t^2 + \tfrac14)\,dt/(e^{2\pi t} + 1)$, a factor $-1$ per
winding. At $\nu = i/2$ the closed form gives $\tfrac18\ln2 - 3\zeta(3)/16\pi^2$.

**Prior art.** The closed form is minus Anninos, Denef, Law and Sun's eq. (50) (arXiv:2009.12464), in polylogarithms;
the derivatives are Klebanov, Pufu and Safdi's eqs (91) and (99) (arXiv:1105.4598); the Mellin structure of what two
leaves share (§86) is Kutasov and Larsen's for the thermal sphere (hep-th/0009244), and its temperature inversion is
Gibbons, Perry and Pope's (hep-th/0606186). What this base adds is the reading: their circle is a temperature put in,
here it is the gap between two leaves, doubled by the reflection, with its harmonics acting on one leaf as masses
($\nu u = \pi$).

**What two leaves share is a sum over the gap's harmonics** (`test_660` P1–P4). [E4]/[M] With
$R_1(\nu) = F(\nu) + \tfrac\pi6\nu^3$, $F$'s part beyond the volume term,
$$I(u) - \frac u{240} = -\tfrac12F(0) + \frac{\pi^4}{720u^3} - \sum_{k\ge1}R_1\Big(\frac{\pi k}u\Big)$$
exactly (to 18 digits at $u = 0.7, 1, 2$). The gap between two leaves, doubled by the reflection, is a circle of length
$2u$, and its harmonics $\nu_k = \pi k/u$ act on one leaf as masses:
- $k = 0$ is the stage operator: $-\tfrac12F(0) = -\zeta(3)/8\pi^2$, cell 26.7's constant;
- the Stefan–Boltzmann term is the volume rung summed over the harmonics, $(\pi^4/6u^3)\,\zeta(-3) = \pi^4/720u^3$;
- §86.4's remainder is one $R_1$ per harmonic. $R_1$ is a sum over windings of a great circle, so
  $\sigma_3(m) = \sum_{k\mid m}k^3$ counts the pairs (harmonic $k$, winding $m/k$), with $k^3$ because the leaf is
  three-dimensional.

A mass on one leaf and a separation between two leaves are one variable, $\nu u = \pi$ at the first harmonic: cells
35.8, 26.7, 8.6, 8.3 and 27.3 joined, and row 1.3's mass as reach along the advance as an exact identity.

---

# Part 25 — What is open

**Results and their routes.** *The rows of `STATUS_LEDGER.md` this Part carries; the ledger decides their status.*

| row | result | status | routes |
|---|------------------------------|------------|--------------------------|
| 66 | how a flow approaches the kernel's density cap (Navier–Stokes near the cap) | open | — |
| 68 | §26a carried across the degenerate locus with Theorem 39.2 | open | — |
| 24 | what sets the cutoff length $\ell$ | open | — |
| 25 | the hoop conjecture in the base's form | open | — |
| 71 | a binary black hole as one leaf: a closed $S^3$ with two throats, of Brill–Lindquist type (Misner's data join the throats to each other, a handle, and the leaf is $S^3$, §75) | open | — |
| 74 | neutrino masses with the closed-curvature window (DESI's $\sum m_\nu$ against the oscillation minimum) | open with CMB lensing and the full likelihood; on the background distances derived: the closed window tightens $\sum m_\nu$ (95%: 0.111 eV at $\Omega_k = 0$, 0.079 eV at $\Omega_k = -0.0015$) and favours the normal ordering | §85's refit (DESI DR2, Planck 2018 distance priors) |
| 78 | quantitative almost-rigidity: a leaf within $\varepsilon$ of realizable is within $f(\varepsilon)$ of round | open | Kupferman–Maor–Shachar; Cheeger–Colding |

## §72. Open problems

*Each open problem and lead is a row of the status ledger (`STATUS_LEDGER.md`), with its routes, its checks and the
places it is stated. This section collects the ones that bear on the derivation. A problem standard physics shares is
not a gap in KS.*

### §72.1 Shared with standard physics
- **What sets the cutoff length $\ell$**, de Sitter's throat (Remark 5.4, §70.1; ledger row 24). The Planck-scale
  tension does not gravitate (Proposition 34k.7, ledger row 59), and KS reduces the $10^{-122}$ to $\ell$,
  $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$; standard cosmology has the same question.
- **The Yang–Mills gap on a large leaf** (Remark 4a.1a, §4a.2, §74; ledger row 60). §74 builds the interacting measure
  on every walled leaf: finite, reflection positive, with a unique vacuum and a gap. The wall and the finite leaf are
  physical ultraviolet and infrared cutoffs, so there is no continuum limit to take; whether the gap stays at
  $\Lambda_{\rm QCD}$ as the leaf grows, at the wall's measured coupling (row 50), is row 60.

### §72.2 Predictions under test
These are definite; the data decide them.
- $w = -1$ against DESI and DES (§64.2, §85; ledger rows 4–5). Closed curvature absorbs none of the evolving-$w$
  preference, so a confirmed evolving $w$ is a hosted scalar on top of the cosmological term; the refit with Union3 and
  the full CMB likelihood is ledger row 76.
- $\beta = 0$ against ACT DR6's birefringence at 2.9σ (§53; ledger row 10).
- A confirmed open universe would kill KS (Corollary 14.2, §85.3; ledger row 6).
- No spontaneous collapse radiation in the underground experiments, at any sensitivity (§43.3, §70.2; ledger row 26):
  collapse is the conditional wavefunction's, with no noise term.
- No gravitational-wave echoes after ringdown (§105.5; ledger row 157).
- BMV gravitational entanglement positive (§108; ledger row 160).
- CPT exact, with the wall (§107; ledger row 158).
- No species-dependent speed of light; the first Lorentz violation at $O((E/\Lambda)^4)$ (§109.4; ledger row 163).
- The primordial state is Bunch–Davies, with no $\alpha$-vacuum and no non-Bunch–Davies bispectrum (Proposition 4a.2;
  ledger row 183).

### §72.3 Open

**Major.**
1. **The zeros' heights as free-fermion nodes** (§58.6; ledger row 54), the matrix's RH cells 5.8, 7.8 and 23.8.
   Weil's positivity on the stack is settled (§69.4–§69.5; ledger row 53), and the heights as a spectrum are the
   reconstruction of §54.8 (ledger row 199).
2. **What sets $\ell$** (ledger row 24).
3. **Generations** (§48; ledger row 20; the triality route closed, §98).

**Cosmology and the early leaf.**
- the inflaton's potential from the geometry (§45.3; ledger row 46);
- the minimally coupled scalar's full action per unit advance on the de Sitter stack (§50; ledger row 48);
- neutrino masses with the closed-curvature window: on the background distances it tightens $\sum m_\nu$ and favours the
  normal ordering (§110); with CMB lensing and the full likelihood (ledger row 74);
- the refit with Union3 and the full CMB likelihood (§85; ledger row 76).

**Matter and fields.**
- the size of the baryon asymmetry, its sign derived (§53, Proposition 4b.6; ledger row 49);
- a reflection-positive fermion action on the Hurwitz lattice, the wall for interacting fields (§109.4; ledger row
  163), with Kähler–Dirac fermions on its cells as the lead and chirality from a wall as the other route.

**Gravity and black holes.**
- the Penrose inequality with the throat's area on general closed leaves (§64.3 #1; ledger row 57), derived for a
  non-overhanging region with a convex or mean-convex throat (Theorem 105.1, ledger row 154);
- censorship beyond spherical symmetry, the hoop form of §76.3 (ledger row 25), and how a flow approaches the
  kernel's cap (ledger row 66);
- the ceiling at a near-extremal Kerr horizon: at $O(a^2)$ the corrugation on the bridge carries
  $a^2M(8M - 3r)P_2/r^4$ of the radial metric, $a^2/8M^2$ at the throat (Proposition 32.7); whether it stays under
  Condition 18.1 beyond that order in the bridge's polar cap above $(\sqrt3/2)M$, up to $a = M$ (ledger row 80; on
  the infalling leaf it stays below $a/r_+$ at every spin, Proposition 32.8);
- a binary black hole as one leaf, a closed $S^3$ with two throats of Brill–Lindquist type (ledger row 71).

**Mathematics of the realizable set.**
- the $C^{1,1/2}$ estimate for the chiral realizability equations, ½ being the only possible threshold (§64.3 #2;
  ledger row 58);
- the conformal factors with $(df\otimes df)^{TT} = 0$ outside the $O(2)$-invariant sector on $S^3$, the Codazzi
  system of §100 (§89.2; ledger rows 22, 36); locally the rank-one families are not all the solutions (§102.3, ledger
  row 151); globally none is triaxial everywhere (§111.3, row 192), so what remains is a solution with a proper
  triaxial region;
- whether every indefinite realizable leaf connects to the convex branch (§26c; ledger row 67), the revolution class
  connected (MB Proposition 7.4), and §26a carried across the degenerate locus with Theorem 39.2 (ledger row 68);
- $J \le 2\pi^2$ on all of $\mathcal U(S^3)$ (MB open problem 2; ledger row 187), derived on the left-invariant metrics
  (row 149), the $O(2)\times O(2)$-invariant metrics and near every convex realizable metric (§111.1–§111.2, rows 186,
  193);
- quantitative almost-rigidity (ledger row 78), and the four Sbrana–Cartan classes through the operator (§26b; ledger
  row 79).

**The matrix's rows 31–37.** The shape derivative of a moving, non-round wall, a wall-adapted displaced stack, whether
the advance's angular transfer carries material density, and whole-leaf branch weights for row 36 (§78.8; ledger
rows 62–65).

**Leads.** The two scalar towers balancing the TT tower (§79.1; ledger row 40); the Standard Model fibre algebra's
identification (§40.6; ledger row 42); the reflection amplitude that meets $\zeta$, the theta group's cusp scattering
(§54.7, §67.8; ledger row 52); the step's half as Euler–Maclaurin's (§62; ledger row 55); the primordial lift inside
the ceiling (§63; ledger row 56); the slip's helicity as a Chern–Simons level (§40a.8, §67.5; ledger row 72); the inflaton as
the field that thaws today (Corollary 5.3, §85; ledger row 81).

---

# Appendix — the sources of §§45–110

*The working write-up `working docs/current/KS_extensions_writeup_oct26.md` labels each of §§45–93; labels such as B6, G5 or A6 in the text are that write-up's items, whose results are in §§38–44. The second column below gives each section's label; §§94–110 come from later sources, named in the last rows. `test_303` (24 checks) checks §§46–53 and `test_304` (16 checks) the explicit formula of §54; both pass. How each result was reached is in `derivation/CHANGELOG.md`.*

| § | write-up | subject |
|---|---|---|
| §45 | C4, H2, H5 | The decay floor, the drift's running, and the measured spectrum through OS |
| §46 | L1 | The plane of the advance: $i$ is the quarter turn |
| §47 | L2 | Mass is reach along the advance |
| §48 | L3 | The $\Gamma/K$ split and the electroweak coset; five gates for generations |
| §49 | L4 | The gauge bosons leave $G$ alone |
| §50 | L5 | A minimally coupled scalar on the de Sitter stack |
| §51 | L6 | Shorter proofs |
| §52 | L7 | Theorem 15.1(a′): the exceptional set is real |
| §53 | L8 | Vorticity, parity, one spin structure, baryogenesis, holography and running |
| §54 | L9 | The explicit formula on the stack |
| §55 | L10 | One object, many jobs: the coherence register |
| §56–§57 | L11–L12 | The master brief checked item by item, and the canon batch it fed; their results are in the sections that state them, and their text is in `derivation/CHANGELOG_part_XIII_record.md` |
| §58 | L13 | Shannon and Dyson on the stack |
| §59 | L14 | de Broglie–Bohm on the stack |
| §60 | L15 | Positioning: what is classical and what is new |
| §61 | L16 | The octality matrix: thirty-seven objects in thirteen fields |
| §62 | L17 | The wall is the step; Riemann's $\Gamma$ is the heat trace; the end of evaporation sits at $-\zeta(-1)$ |
| §63 | L18 | The lift is cosmology's curvature perturbation, and the lift is $\delta N$ |
| §64 | L19 | The microwave background, dark energy, and seven problems |
| §65 | L20 | The forty-one cells of rows 1–30, rederived from KS's own objects |
| §66 | L21 | Paneitz to $Q$, the seam's fold, the instanton's information metric, the collar, and where the Higgs mass sits |
| §67 | L22 | Closing the matrix: cell 17.8, the leads and the remaining specifications, from parts KS already has |
| §68 | L23 | Constraints from known physics, sorted |
| §69 | L24 | 17.8 on the native measure, the shape-splitting Fisher law, the conformal Fisher ladder and Pólya's kernel on the stack |
| §70 | L25 | The $\Lambda$ route and the collapse smearing length |
| §71 | L26 | The conformal Fisher 9/4 and the tension's 9/4: one leaf, one number |
| §72 | — | Open problems |
| §73 | — | References (arXiv and others) |
| §74 | L27 | Yang–Mills on the walled leaf: finite, reflection positive and gapped on every leaf |
| §75 | L28 | Simple connectivity is causal: one sentence in two signatures |
| §76 | L29 | Cosmic censorship in KS: no singularity, and the walled cap is reached only behind a horizon |
| §77 | L30 | Poincaré, the leaf in $E^4$, and the Möbius group |
| §78 | L31 | Rows 31–37 of the matrix, and one stage operator under every row |
| §79 | L32 | Five cells of rows 31–37: the TT sector speaks $P_3$, the count of ten, placement in the field and in holography, each shell a frame |
| §80 | L33 | What two leaves share depends only on their distance in the space of leaves: most advance, least shared information and least slip are one placement |
| §81 | L34 | The ladder along the advance: the leaf cools as $1/a$ and gains entropy like a horizon, while a bath of evenly spaced modes cools by dilution in step |
| §82 | L35 | The uniform star: GR's exactly, leaf and lapse; the tilt is the whole lapse only where $\rho + p = 0$ |
| §83 | L36 | The lapse inside matter: the tilt times the focusing of radial light, Jacobson's null equation; on the round leaf, growth plus restacking |
| §84 | L37 | The Einstein tensor, sector by sector: radiation, rotation and the cosmological stack |
| §85 | L38 | The refit: KS's late universe against DESI DR2, the CMB and three supernova samples |
| §86 | L39 | What two leaves share, exactly: three terms, three cells |
| §87 | L40 | Seven cells of rows 31–37: the temperature as a spectral residue, the shells, a folded family, the critical spinor |
| §88 | L41 | The realizability operator's symbol at every nondegenerate point: where $F$ is elliptic, five conditions, and Cartan's test |
| §89 | L42 | The round sphere with the full nonlinear operator: the straight conformal path leaves the realizable set at second order |
| §90 | L43 | Hypersurfaces swept by round 2-spheres: the radial coefficient is $H^2$ plus a free out-of-plane term, so the $\ell = 1$ amplitude is free |
| §91 | L44 | The polynomial form of realizability at the degenerate locus: silent on realizable metrics, a genuine condition where rank $\mathbb M = 2$ |
| §92 | L45 | The symbol's kernel is the immersions', five conditions at every $K$, Cartan's test in exact arithmetic, and a polynomial form of Rivertz's bidegree |
| §93 | L46 | The paper's verification bundle: realizability as one parallel spinor, the drift's double root on every base, and the symbol near the degenerate locus |
| §94–§99 | — | Fable's November exploration (`rh/`): the flat ambient forced, the charge sum, the lift kernel's spectral dimension, the Higgs quartic at the wall, triality closed, the leaf's free energy and its prior art |
| §100–§101 | — | Gemini's independent-route draft (17 November; `rh/gemini_nov26`), its two pure-mathematics results, checked: the closed form for $DF_\gamma(df\otimes df)$, and Rivertz's six span $W$ |
| §111 | — | The ten maths papers M1–M10 (9 December; `test_3034`–`test_3049` and the bundles' scripts): the realizable set near every convex leaf, floors on $J$, the global Codazzi equation, folds, the round odd spheres, the Steiner chain, the Fisher ladder, Kubota, the quermassintegral floors off convexity, the space forms |
| §102–§110 | — | Gemini's extensions (19 November; tests 3001–3033 in `scripts/gemini`): $J$ on closed three-manifolds, MA problem 2, the Steiner ladder at every amplitude, Penrose on the closed leaf, Wald and Komar, the freeze-out, no echoes, memory and ringdown, CPT, several nodes, the neutrino phase, QED and the Hurwitz lattice, $\sum m_\nu$ |
