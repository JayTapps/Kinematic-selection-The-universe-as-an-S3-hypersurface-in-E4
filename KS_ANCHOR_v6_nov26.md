# KS — key anchor reference, v6

*Read this before any working document, draft or register. The status of every result is in `STATUS_LEDGER.md`;
the proofs are in the master derivation, `derivation/KS_complete_mathematical_derivation_v4.md`. The earlier
anchors are in `working docs/superseded_working files/`.*

---

## 0. What KS is

Four things to hold before any of the machinery.

1. **One postulate.** Space is flat $E^4$ with no time in it; matter lies on its proper-time level sets, which are
   hypersurfaces of $E^4$ (the leaf); Osterwalder–Schrader (OS) reconstruction is the only bridge to physics, both
   ways. There is one leaf, and the stack is its history (Remark 2.6c). If a result does not trace back to this
   postulate, it is not part of KS.

2. **KS modifies no equation of general relativity or quantum field theory.** The reconstruction returns Einstein's
   equations unmodified (Theorem 34k.10, row 175); the free fields reconstruct with their standard propagators; the
   field content the base carries without deriving it (the inflaton, the Standard Model's particles, the running of the
   couplings) is hosted. KS adds no field, no force and no equation of motion.

3. **KS is a selection mechanism.** General relativity and quantum field theory propose configurations; KS asks which
   can be a leaf advancing through $E^4$, and what being one costs and permits. The filter, not new dynamics, is the
   content: the round $S^3$, the closed universe, no anisotropic homogeneous leaf, no non-trivial topology, no
   rotating dust cosmology, tensor modes carried by corrugation rather than by the smooth leaf.

4. **Nothing is invented.** Gauss–Codazzi, Euclidean field theory, OS reconstruction, the heat kernel, the
   quermassintegrals and the Friedmann equations are all standard. KS's contribution is what these known structures
   are, one frame for facts usually taken as separate inputs, and the selection itself. It can be challenged on
   internal consistency or against observation, which is where the burden belongs.

**What standard physics assumes and KS derives.** From this one postulate (P), the master derivation proves fifty-seven
standard assumptions across six groups (listed row by row at the top of `derivation/KS_complete_mathematical_derivation_v4.md`
and `PROGRAMME_SUMMARY_sep26.md`):
- *Spacetime and relativity:* Lorentzian signature, Lorentz invariance and universal $c$, the mass shell, time dilation
  and Einstein's velocity addition, the arrow of time, $i$ and Wick rotation, mass as reach along the advance, and the
  spectrum condition.
- *Gravity:* Einstein's equations and $G = 6\pi/\Lambda^2$ (both from one induced action and from counting the modes
  under the wall, uniquely at $d = 3$), the graviton as the stretch quantum (a corrugation pair bound through the
  leaf's own metric, massless because the tension is the zero-point energy, at $d = 3$ only), two polarizations of spin 2, gravitational waves at
  $c$, free fall along geodesics, PPN $\beta = \gamma = 1$, matter-independent $G$, non-gravitating Planck-scale
  tension, positive mass, and $p \le \rho$.
- *Cosmology:* a cosmological term that is required and positive (row 209), $w = -1$ from the reflection leaf's well (stable
  under renormalization), closed spatial sections, initial
  isotropy and low Weyl entropy, trivial $S^3$ topology, no rotating universe, vorticity-free flow, first leaf instead
  of Big Bang singularity, Bunch–Davies as the measure's only vacuum (every $\alpha$-vacuum excluded), and Casimir
  energy $31/240a$.
- *Black holes and thermodynamics:* the surface gravity as the leaf's curvature along the advance, for a leaf of any shape; Hawking, Unruh, Gibbons–Hawking, Deser–Levin and hovering temperatures from one
  circumference law, $S = A/4G$, the first and second laws, the Page curve on one leaf ($0.796\,M_0$) with no remnant or
  firewall, no singularities, censorship under the cap, and no gravitational-wave echoes.
- *Quantum theory:* positive-energy Hilbert space, Schrödinger's equation, the Born rule and one outcome, the
  conditional wavefunction with no collapse rate or noise, Heisenberg's bound, Bohm's quantum potential, Tsirelson's
  bound and no signalling, and BMV entanglement positive. The weight is a square because the leaf has two sides.
- *Fields and particles:* bosons and fermions and nothing else, exact CPT and spin–statistics at finite spacing, $\bar\theta = 0$ with no fundamental axion, the Standard Model
  fibre algebra, electric neutrality and $N_cy_Q + y_L = 0$, no net magnetic or NUT charge, one chirality, baryon-asymmetry
  sign, gauge gap $2/a$, the finite reflection-positive gapped Yang–Mills measure on every walled leaf, the forced wall
  and Hurwitz lattice (no anisotropic operator through dimension 6), the neutrino oscillation phase, and Thomas–Fermi
  with its curvature correction.

What the postulate forces (ledger rows 2, 113 and 143):

- **The advance.** The leaf advances along its normal, monotonically, from small leaves to large (Theorem 3.1), by
  seven routes: the reconstruction's forward semigroup, parallel hypersurfaces, nucleation, the soap bubble,
  monotone Hadwiger, Alexandrov–Fenchel consistency, and the observed expansion. They stand on four independent grounds: one
  matrix of determinant 1 moves the four rungs of any leaf, a shear in $E^4$ (Proposition 94.4). The advance becomes time under OS.
- **The cosmological term.** A closed leaf that only goes forward stops without it, so it is required and positive, and what the
  leaf holds caps $\ell$ (Proposition 5.8, row 209).
- **The tension.** $\sigma = 9/4$ and $G\Lambda^2 = 6\pi$, from the causal ceiling and the step (Theorem 34j.3), and
  again from the leaf's two ceilings, which agree only at $d = 3$ (Proposition 34j.13, row 210). Its
  stress is $-\sigma g_{ab}$ ($w = -1$, row 87), while its sweep counts $E^4$ distance (a boundary term in the history)
  and does not gravitate (Proposition 34k.7, row 59); the observed cosmological term is the reflection leaf's well,
  $\Lambda_{\rm obs} = 3/\ell^2$ with $w = -1$ exactly (rows 4, 129).
- **The flat ambient.** Only in flat $E^4$ is the advance a similarity and its action on the ladder a shear, with curvature times radius $= 1$, $W_3$
  constant, and the first law's temperature geometric.

The gravitational sector therefore has no free parameter.

## 1. The name

**Kinematic Selection.** "Kinematic" says there is no new dynamics, which heads off the modified-gravity misreading.
"Selection" says what the framework does: it filters configurations, and filtering has consequences that can fail.
The ontological reading, that the embedding is what spacetime is, belongs in the framing section of a paper, not on
its cover. "Selection" is earned because the exclusions are real and sharp, so a paper on the selection leads with
them.

## 2. How status is kept

- **The ledger decides.** `STATUS_LEDGER.md` gives every result one status: **postulate**, **forced** (follows from the
  postulate by a proof), **derived** (proved here), **hosted** (standard physics the base carries without deriving
  it), **forbidden**, **open** (a stated problem with no proof yet) or **lead** (an identification not yet derived). It
  lists each result's routes, its checks and every place it is stated. When a status changes, the ledger and every
  place it lists change in one commit.
- **The unsolved problems and the leads** are `OPEN_PROBLEMS.md`, each a ledger row;
  `python3 build/check_open_problems.py` checks that none is missing.
- **The ideas that failed** are `RETRACTIONS_sep26.md`: what each was, why it fails, what stands in its place, and the
  deposits that carry one. Corrections of results that hold are not failed ideas; they are in `CHANGELOG.md`,
  `derivation/CHANGELOG.md`, the session log and the script docstrings.
- **Documents state the current result only**, once, in its strongest proved form, with every route to it kept.
  `python3 build/stale_lint.py --gate` fails a commit if a clean file picks up a superseded wording, a provenance
  note or a stale hedge.

## 3. The results, in one view

The programme summary (`PROGRAMME_SUMMARY_sep26.md`) gives them by topic with their ledger rows. In brief:

- **Spacetime and gravity.** Under the quarter turn, a worldline's $E^4$ tilt $\alpha$ continues to the rapidity
  $\alpha = -i\eta$, giving signature $(-,+,+,+)$, $\gamma$, Einstein's velocity addition, the mass shell, universal
  $c$ from one complex null cone, and light with no clock (Proposition 2.1a, rows 3, 82); the matter kernel defines the
  metric, $G = 6\pi/\Lambda^2$ is induced by the corrugation alone and matched by counting modes under the wall uniquely
  at $d = 3$ (row 165); the tension does not gravitate (row 59), and varying the induced action directly gives
  $G_{\mu\nu} + \Lambda_{\rm obs}g_{\mu\nu} = 8\pi G\,T_{\mu\nu} + O(R/\Lambda^2)$ with vacuum exactness and
  $I_E = -iS_L$ (Theorem 34k.10, row 175); the quermassintegral ladder as the whole gravitational action and as
  thermodynamics, consistent iff the leaf is round, with exact deficit identities, $\mathcal C_3$ beside $\mathcal C_2$,
  $u_{\rm crit}$, Noether's sixteen translation laws, Noether II on every rung (row 177), the entropy as the first moment of the mass (row 212), and the Gauss map as a Skyrme
  field (row 174); PPN $\beta = \gamma = 1$, far-leaf quadrupole and $O(J^2)$ radial flatness (row 176), rotation curve
  reading the static leaf (row 173); gravitational-wave memory, BMS from placement (row 181), and ringdown from the
  classical sector; the stretch quantum, the TT pole $32\pi G/k^2$, massless at $d = 3$ only (row 44); the sign of the
  induced action as $i^2$, one $i$ for each bend (row 201); Maxwell and gravitoelectromagnetism on the advancing leaf, with a neutral
  universe.
- **Rotation and black holes.** Hypersurface-orthogonal matter, vorticity conserved at zero; the exact Kerr leaf with
  no drift and $\det\mathbb M < 0$ everywhere for $a \ne 0$; collapsing dust tracked on the ladder (row 182) and stopped
  by the density cap with no singularity, the cap again from the leaf's shape alone (row 134); censorship under the cap; the hoop
  conjecture for a leaf at rest (row 25); Penrose on the closed leaf for any number of holes with convex edges (row 154); every stationary temperature from one Euclidean circumference law (row 179); Wald's
  $TS = M/2$ and the static star's Komar charge; a binary black hole as one leaf, its binding energy the angle between the holes' normals (row 71);
  the Einstein–Rosen bridge as one smooth leaf, the Page curve turning at
  $\sqrt{\beta/(1+\beta)}\,M_0 = 0.796\,M_0$ (evaporation time $0.335\,\tau_{\rm GR}$ for a hole colder than
  every neutrino mass, $0.89$ for one ending today; the corrugon brings the information back and light alone never does), 't Hooft's brick wall at
  $\Lambda/2\pi$, evaporation ending at $M = 1/4\Lambda$ with no remnant, horizon shear freezing at $S = 1$ nat, and no
  echoes.
- **Cosmology.** A closed universe, $a_0/\ell \ge 17.3$, tightening $\sum m_\nu$ on the background distances and favouring
  the normal ordering; the three DESI–CMB hints as one number (row 206); the tension non-gravitating and the observed $w = -1$ cosmological term coming from the
  reflection leaf's well ($\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$); Bunch–Davies the measure's only vacuum on compact
  $S^4$, excluding every $\alpha$-vacuum (row 183); $r = 16\varepsilon$; the inflaton and any scalar rolling today hosted.
- **Matter, quantum and number theory.** Reflection positivity for every mass; fermions with chirality conjugation as
  the OS reflection; the neutrino oscillation phase from the four-speed budget; CPT exact with the wall and at finite
  spacing ($-I_4 \in W(F_4)$), spin and statistics from the quarter turn (row 158), and two statistics only (row 207); $\bar\theta = 0$ and a fundamental
  axion forbidden, KSVZ's and DFSZ's with it (bound-state pseudoscalars allowed), the Higgs boson CP-even, and heavy neutrinos with no
  CP violation of their own (row 211); for all interacting fields (Yang–Mills and QED) the wall is
  the 4D Hurwitz lattice at $1/\Lambda$ with no anisotropic operator through dimension 6 (first Lorentz violation
  $O((E/\Lambda)^4)$), leaving precision QED unchanged to $O(m^2/\Lambda^2)$, its overlap fermions reflection positive
  along a Hurwitz unit, and with the leaf in the sum for every quantum up to $\tfrac38\Lambda$ in every gauge field constant along the advance, the wrong-sign partner virtual (row 163); closed-leaf neutrality forcing $N_cy_Q + y_L = 0$; Schrödinger's equation, the Born rule, the
  particle as the node, measurement as the conditional wavefunction with no collapse rate and no spontaneous radiation
  (row 26), Markov screening along the advance (row 167), multi-node superadditivity, no signalling, closed-leaf
  Diósi–Penrose energy and positive BMV entanglement from the leaf's history; Weil's explicit formula, trivial zeros as
  the curvature shift (row 170), Pólya's kernel $\Phi$ as the one positive direction (row 171), and the self-dual
  $\pi/1440$ / completed-zeta identity. The Riemann hypothesis is proved (Alpöge, November 2026, through GRH); Weil's
  form is the Alexandrov–Fenchel deficit of the stack's form, with exactly one positive direction (row 53), and turned it
  is the reconstruction whose spectrum is the zeros' heights (row 199).
- **Mathematics.** Realizability as one operator on metrics, $F(g) = \mathrm{Cod}(\tilde K(g))$, analysed locally (MA)
  and globally (MB): $R \ge 0$ forces TT-ellipticity wherever $\det\mathbb M > 0$ (row 172); $J$'s integrand is
  $\sqrt{\det(-G_{ab})}\,d^3x$ and $J$ is stationary at every realizable metric on every closed orientable 3-manifold;
  only $S^3$ is realizable as a compact leaf; left-invariant metrics on $S^3$ have $J \le 2\pi^2$ with the round metric
  the unique critical point and no non-round conformal immersion in $E^4$; $(df\otimes df)^{TT} = 0$ is
  $\mathrm{Cod}_\gamma S_f = 0$ (locally admitting six functions of one variable outside rank-one Hessians);
  intrinsically round shells fail extrinsic roundness in general ($X_\omega$) and pass in the drifting Möbius chart iff
  swept spheres. M1–M10 (rows 185–198): the realizable set is a Banach submanifold near every convex realizable metric,
  with Ebin's chart modulo diffeomorphisms at the round one, and $J \le 2\pi^2$ there with $H^2$ stability; $J \ge
  2\pi^2(1 + g)$ by Heegaard genus; no global triaxial solution of $(df\otimes df)^{TT} = 0$; folds born generically at
  $\delta^{5/2}$; the linearised Cotton operator $DC_\gamma$ at every round odd sphere.

## 4. What KS does not claim

Each of these failed and is in `RETRACTIONS_sep26.md`; none is carried anywhere.

- That the Hubble tension or the cosmic dipole is a tilt of the advance (F26): the advance is uniform.
- That dark energy is a projection artefact (F27): the cosmological constant is kept, as the reflection leaf's well
  ($w = -1$; the tension's sweep does not gravitate, Proposition 34k.7).
- That an observational bound on $r$ follows from the wrinkle budget (F4): the budget is a capacity, not a ceiling;
  $r = 16\varepsilon$ comes from the stretch quantum and the hosted inflaton.
- That a dynamical brane action is forced (F2): the obstruction was an ansatz artefact; the framework is kinematic,
  and a curvature-squared action is an optional richer theory.
- That the algebraic reduction is new (N1): it is Beez–Killing's on the nondegenerate branch and Bryan, Ivaki and
  Scheuer's in Lorentzian signature. The analysis of the operator is new.

## 5. Scope of the selection result

- The radial-graph form, the conformal-plus-gauge decomposition and York's splitting are standard differential
  geometry, applied to KS's case. KS's results stand in an existing front: Nash–Kuiper flexibility in $C^1$, the
  Gauss–Codazzi obstruction in $C^2$, and the flexibility thresholds of Conti–De Lellis–Székelyhidi and
  Cao–Hirsch–Inauen ($1/7$ at $n = 3$).
- The selection result does not solve the general problem of isometrically embedding three-manifolds in $\mathbb R^4$.
  What MA and MB prove about the operator, and what the derivation proves about which physical leaves pass, is
  stated at exactly the scope proved; the global bound $J \le 2\pi^2$ on $\mathcal U_+(S^3)$ (ledger row 187) is proved for
  every metric with a tight filling and has one step left, that the tightest filling exists and is $C^2$, and quantitative almost-rigidity at the linear rate (row 78), the criterion across a fold's seam (row 68)
  and the manifold chart modulo diffeomorphisms near the round metric (rows 69, 185) are proved.
- The referee burden left is mostly physics: whether the physical leaf is what the postulate says it is, and what
  sets the cutoff length.

## 6. How the papers are cut

- **On dependency lines,** so that each load-bearing result lives in exactly one paper and the others cite it, and the
  dependency arrows run one way. The postulate and its forced consequences stand alone; the selection machinery
  depends on them only; horizons and boundaries depend on them only.
- **By audience.** Each paper holds the results one community can check with its own tools, and its KS-dependence is
  graded: grade 0 needs nothing from KS, grade 1 uses KS as motivation only, grade 2 needs KS's premises
  (`working docs/current/KS_physics_paper_plan_01nov26.md`).
- **Titles and abstracts state the result,** and each paper ships its own verification scripts. A paper opens with the
  postulate, then its forced consequences, then the observables, so that the falsifiable statements read as
  consequences and not as additions.

## 7. The files

| file | role |
|---|---|
| `STATUS_LEDGER.md` | the status of every result |
| `OPEN_PROBLEMS.md` | the unsolved problems and the leads |
| `RETRACTIONS_sep26.md` | the ideas that failed |
| `derivation/KS_complete_mathematical_derivation_v4.md` | every result with its proof |
| `derivation/KS_synthesis_sep26.md` | the framework stated, citing the derivation |
| `PROGRAMME_SUMMARY_sep26.md` | the results by topic |
| `KS_CHAIN_MAP_sep26.md` | the chains of results |
| `TEST_INDEX_sep26.md` | what each numbered test checks |
| `KS_supersession_manifest_sep26.md` | the live file for every role |
| `WORKING_METHODOLOGY.md` | the rules the work is run by |
| `working docs/current/KS_session_log_oct26.md` | the work, commit by commit |
| `working docs/current/KS_archive_repair_plan_12nov26.md` | the repair of the archive to its current state |
