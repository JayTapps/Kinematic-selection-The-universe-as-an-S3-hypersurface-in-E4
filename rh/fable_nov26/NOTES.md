# Running notes — November 2026 session (cloud)

*Started 10 November 2026. A working doc kept alongside the conversation: statements written up as we go, leads for
extensions, and a log of every script made here. Nothing in the archive has been changed. Archive read at commit
`800ba9b`. Scripts are in `scripts/`, named `x01`, `x02`, … so they cannot collide with the main suite's numbers.*

*Status words: **statement** (written from results already in canon, nothing new computed); **bookkeeping** (a cheap
identity, checked here); **lead** (a link to accepted physics or mathematics that looks right and has not been worked
through); **pattern** (a resemblance, weaker than a lead).*

---

## 1. Why this set-up and no other: three forcings — statement

**Bears on:** the postulate (P1, P2); Remarks 34.2a–b (the dimension count); §3 (the arrow); §4 (the reconstruction);
`ASSUMPTIONS_TO_GEOMETRY.md` (a possible opening row).

**The claim.** Once time is demoted, the only class of set-ups left is "a space with a leaf in it, time
reconstructed". Inside that class each choice KS makes is the only one that keeps a causal order **and** leaves
room for things to happen.

1. **Codimension one.** A leaf of codimension one has exactly one unit normal, up to sign. That gives one advance
   direction, one ordered parameter along it, and one orientation (the $\mathbb Z_2$ of Remark 4b.3a). It is also the
   only codimension in which a reflection fixes the leaf's tangent plane, which is what reflection positivity is
   stated about. In codimension two or more the normals form a sphere, a rotation group acts on them, and there is no
   single "next". There is also a normal connection, a third structure equation (Ricci's) and data the leaf does not
   fix.
2. **$n = 3$.** Riemann components less components of $K$ is $n(n-3)(n+1)(n+2)/12$: $-2, 0, 10, 35, 84$ for
   $n = 2, \ldots, 6$ (`x01` P1).
   - *$n = 2$, too loose.* Gauss is one equation for three unknowns, so the intrinsic geometry does not fix the
     extrinsic. There is also nothing for a tensor sector to be: a round $S^2$ carries no transverse-traceless
     tensors, which is the geometric face of the standard fact that 2+1 gravity has no local degrees of freedom.
   - *$n \ge 4$, too tight.* Gauss is overdetermined and is itself the obstruction, algebraically, point by point.
     Codazzi becomes redundant (Thomas), so there is no differential selection rule and no scalar/tensor split made by
     it.
   - *$n = 3$, exactly determined.* Gauss is square, $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ solves it for every
     metric, and the whole obstruction moves to Codazzi: one operator $F(g)$, whose kernel is the immersions. Only here
     does $\mathbb M = -G = \mathrm{adj}\,K$ (September note: $T_2 = T_{n-1}$ iff $n = 3$).
3. **Flat ambient.** The reconstruction turns the measure's symmetry group into the reconstructed one. The Euclidean
   group gives Poincaré exactly, translations included. A flat ambient also has no scale, so it adds no dial, and its
   bulk action vanishes, so the whole gravitational action of a region is its boundary term (§34b.1).
4. **Monotone advance.** It makes the advance a time function (no closed timelike curves, Corollary 3.3), and the
   positivity of its one generator is what gives reflection positivity and the directional arrow (§3, Prop 4a.1).

**In plain terms.** One dimension lower and shape is too loose to hold a causal structure, with nothing to carry
gravity. One higher and almost no geometry fits at all. More than one normal and there is no "next". Curved ambient
and there is a free length.

**What is and is not shown.**
- Items 1, 2 and 4 are assembled from results canon already has. The assembly as a single "why" statement is not in
  canon as far as I can find.
- **Item 3 is the weakest and should be sharpened before the statement is used.** The constant-curvature ambients
  ($S^4$, $H^4$) keep Gauss square (it shifts by the ambient curvature), so the dimension count does not exclude
  them. What excludes them is the dial, exact translations and the vanishing bulk action. A search of the derivation,
  the extensions write-up and MA found no place where space-form ambients are addressed as alternatives to (P1). That
  is worth one short section: either "they are a one-parameter family the no-dial rule removes", or something stronger.
- The claim is about this class of set-ups. It is not a theorem about all conceivable physics.

---

## 2. Leads for extensions (10 November)

*From Jay's question: do the interfaces we have lend themselves to natural extensions into well-accepted physics?
Each was first checked against the archive by search, so that nothing already done is proposed as new. Already in
the archive and so not listed: Smarr, Guan–Li, Lovelock, Lee–Yang and de Bruijn–Newman, the primon gas, Hartle–Hawking
gluing, kinematic space, Kelvin–Ehlers, the normal-flow note (July), and `KS_future_work_03nov26.md`'s five items
(gravitational-wave energy as a defect with Onsager–Isett, Kerr at $O(a^2)$, a binary as one leaf, what sets $\ell$,
helicity as a Chern–Simons level).*

### 2.0 Which side each lead lives on (added later on 10 November, from Jay's question on conflation)

*The setting: $S^3$ in $E^4$, no time anywhere in $E^4$; time comes from the monotone advance through the
reconstruction, which is where boosts come from. Canon's labels: [E4] in the space, [OS] read through the
reconstruction, [M] mathematics on the leaf that needs neither. A quick test for a statement's side: if it needs a
light cone, a null vector, a clock, unitary evolution or an observer's temperature, it is [OS].*

| lead | the known result lives on | the canon object lives on | crossing needed? |
|---|---|---|---|
| 2.1 Wick generator | a map between two canonical theories, each with its own time | [E4] ($W_1$, $A^\pm$) and the bridge itself (§46) | yes, and theirs is a **different bridge** from OS on correlators. A parallel to check, not to import |
| 2.2 unimodular | [OS] (null equation; Lorentzian four-volume) | [OS] (§83) for the integration constant; [E4] for $V_4$ | **yes, and I mixed sides.** The enclosed $E^4$ four-volume is not the reconstructed spacetime's four-volume unless $a(s) = r$. The integration-constant half stands on its own; the fifth-valuation half is a pattern until the two volumes are related |
| 2.3 optimal transport | NEC theorem: [OS]. de Bruijn/Otto: [M]. Minkowski problem: [E4] | §83: [OS]. Row 33: [E4] | no single crossing; each cell sits on its own side and must be placed there |
| 2.4 Brown–York / Newton tensor | identity of the embedding | [E4] | none. Navier–Stokes has a time, so that step is [OS] (canon already marks Prop 40.3's bullet so) |
| 2.4 Hamilton–Jacobi, Burgers, Cole–Hopf | [E4] with the advance as parameter; the heat equation is Euclidean | [E4] | none until Schrödinger, which is [OS] |
| 2.5 RG theorems | Euclidean, and their proofs use reflection positivity | [E4]/[M] (dilation, Hadwiger, $F$ on $S^3$) | none. The thermodynamic second law for matter is a separate, [OS] statement |
| 2.6 modular theory | [OS] entirely | the [OS] image of [E4] objects (rotation, reflection) | it is a statement **about** the bridge, and a theorem |
| 2.7 time–energy | Mandelstam–Tamm: [OS]. The $4\mathrm{Var}(H)$ identity also holds along the Euclidean semigroup $e^{-sH}$ | §69's law: to be placed | first job is to find which side §69's law is on |
| 2.8 Minkowski functionals | [OS], observational | [E4] (the leaf's $W_k$) | **yes, and my heading conflated them**; corrected below |

### 2.1 The quarter turn has a known generator, and it is the $k = 1$ rung — lead (strong)
- Ashtekar (gr-qc/9511083) and Thiemann (gr-qc/9511057): the map from Euclidean to Lorentzian canonical gravity is a
  "generalized Wick transform" generated by $T = \tfrac{i\pi}{2}\int K_a^iE^a_i\,d^3x$. It sends $E \to iE$,
  $K \to -iK$, the real connection $\Gamma + K$ to $\Gamma - iK$, and the Riemannian scalar constraint to the
  Lorentzian one. Gauss and vector constraints are untouched.
- $\int K_a^iE^a_i = \int\mathrm{tr}K\,dV = W_1$: the Gibbons–Hawking–York rung, which is also the ladder's entropy
  rung ($S = W_1/4G$). And $\int K\cdot E$ is the generator of dilations of the triad.
- So in the literature's own variables: the $i$ is $e^{i\pi/2}$, a quarter turn; its generator is the rung $W_1$; and
  the real $SU(2)$ connections it starts from are canon's $A^\pm = \Gamma \pm K$ (§38), which the archive already
  notes are Ashtekar's with real $\gamma$.
- **To work out:** (a) the normalisation, i.e. whether $T$ is $i\times$ a fixed multiple of $S$; (b) how the
  phase-space quarter turn $(E, K) \to (iE, -iK)$ sits against §46's quarter turn in the plane of the advance; they
  are not obviously the same rotation, and this should not be claimed until it is shown; (c) Thiemann's requirement
  that the transform be applied to states, against "only correlators cross" (§4a.2c).
- `x01` P4 checks only the bookkeeping (the dilation flow and the quarter turn).

### 2.2 Unimodular gravity and the fifth valuation — lead (bears on "what sets $\ell$")
- Canon's field equations come as Jacobson's null equation $R_{kk} = 8\pi G\,T_{kk}$ (§83). That equation fixes
  Einstein's equations only up to a term $\propto g$: the cosmological constant enters as an integration constant
  (Jacobson 1995 says so). That is unimodular gravity's statement.
- Row 17.8, "vacuum energy rescales, $\rho + p$ deforms", is the same statement on the measure: vacuum energy does not
  gravitate, only $\rho + p$ does.
- In unimodular gravity the variable conjugate to the cosmological constant is four-volume (Henneaux–Teitelboim 1989).
  Hadwiger's theorem in $E^4$ has **five** valuations. The ladder uses four ($W_0, \ldots, W_3$). The fifth is the
  enclosed four-volume, $V_4 = \pi^2a^4/2$ with $dV_4/da = W_0$ (`x01` P3): the rung below the ladder.
- **Reading to test:** the observed $3/\ell^2$ is an integration constant, a fact about the configuration and not
  about the law (as Remark 4.3a: symmetric law, asymmetric solution), with the unused fifth valuation as its
  conjugate. If so, "what sets $\ell$" is a question of the same kind as "what sets this bubble's radius".
- **Caution, checked by size.** Sorkin's fluctuation estimate $\Lambda_{cc} \sim 1/\sqrt{V_4}$ with the leaf's own
  $V_4$ gives $1/a^2$, the curvature rung's scale, at most $\Omega_k$-sized ($< 0.002$, §85), not $\Omega_\Lambda$. So
  that estimate does not give $\ell$ here, and should not be quoted as if it did.
- The same step is Young–Laplace: $dW_0/da = W_1$ is the first variation of area, and a tension balanced by a
  pressure difference sits at $\epsilon = \sigma H$, Coleman's $a = 3\sigma/\epsilon$ (`x01` P3). $E^4$ has no
  $\epsilon$, so this is the soap-bubble law's form, not a mechanism.

### 2.3 Einstein's equations as a statement about Shannon entropy: optimal transport — lead (a hub)
- McCann (2020): the strong energy condition is equivalent to convexity of Boltzmann–Shannon entropy along optimal
  transport on timelike geodesics. Mondino–Suhr (2022): Einstein's equations in that form. Cavalletti–Manini–Mondino
  (arXiv:2408.08986): the **null** energy condition is equivalent to entropy convexity along null transport, with a
  sharp Hawking area theorem.
- That last one is §83's object. Canon has "the focusing of radial light by $\rho + p$" as Jacobson's equation. The
  theorem says the same focusing is a convexity of Shannon entropy. It is a ready-made cell joining column 7 to
  column 2, at theorem level.
- The same toolkit already touches four more rows:
  - de Bruijn's identity (in canon) is Otto's statement that heat flow is the gradient flow of entropy, with Fisher
    information as the dissipation;
  - Madelung's equations are a Hamiltonian flow on the same space of densities, with the Fisher term as potential
    (von Renesse 2012);
  - the Gauss map of a convex leaf solves a Monge–Ampère equation in support coordinates (row 33), which is an
    optimal transport problem (Minkowski's problem);
  - Brenier's factorisation splits any map into a gradient part and a volume-preserving part, and Arnold's theorem
    says the volume-preserving part's geodesics are Euler's fluid equations.
- Astronomy already uses it: reconstruction of initial conditions by Monge–Ampère (Frisch et al. 2002).
- **To do first:** state §83.2–83.3 in the Cavalletti–Manini–Mondino form and see whether the tilt/focusing split is
  their split.

### 2.4 Fluids — leads
- **The first Newton tensor is the Brown–York stress.** $T_1 = \sigma_1g - K$ is $8\pi G$ times the Brown–York
  tensor (sign by convention). Its conservation is contracted Codazzi. MA's 2-convexity ($T_1$ definite, where the TT
  slice serves) says the boundary fluid's principal stresses, $k_i + k_j$, all have one sign. Canon has $\int\sigma_1$
  in the Brown–York mass (Remark 34f.7) but not the tensor. With $T_0 = g$ and $T_2 = \mathrm{adj}K = -G$ this gives
  each rung its conserved tensor: pressure, Brown–York, Einstein.
- **From there to Navier–Stokes** is published: Damour's horizon equation; Bredberg–Keeler–Lysov–Strominger (2011),
  where the constraint equations on a hypersurface become incompressible Navier–Stokes in a scaling limit; and the
  universal ratio $\eta/s = 1/4\pi$. **Check worth making:** whether the leaf's $T_1$ with the ladder's $S$ gives
  $1/4\pi$.
- **Normal advance is Hamilton–Jacobi.** A graph advancing along its normal obeys $\partial_wf = \sqrt{1 + |\nabla f|^2}$,
  whose small-slope form is the KPZ nonlinearity and whose gradient obeys Burgers' equation. Burgers' shocks are the
  caustics of the July normal-flow note. The Cole–Hopf substitution $f = 2\nu\ln Z$ turns it into the heat equation.
  With $\nu = \hbar/2m$ that substitution is Madelung's in Euclidean form, and the term that removes the caustics is
  the Fisher term. Cosmology uses exactly this: the adhesion model, and Widrow–Kaiser's Schrödinger method for
  collisionless matter. Scope: canon's lapse is not uniform (the July note's §2), so this is the uniform-speed
  skeleton, to be redone with the lapse.
- Already on the list in `KS_future_work_03nov26.md`: Onsager–Isett and the defect; helicity.

### 2.5 The second law along the advance and the renormalization-group theorems — lead
- On the stack the advance is the dilation ($s = \ln r$, §77.4, §84.3), and in radial quantization the dilation is the
  renormalization-group scale. So the monotonicity theorems of quantum field theory (Zamolodchikov's $c$, the
  $F$-theorem on $S^3$, Komargodski–Schwimmer's $a$) are statements about the advance. The $a$ anomaly multiplies the
  Euler density, which is the top rung.
- The $F$-theorem's quantity for the leaf's own conformal scalar is
  $F = \tfrac18\ln2 - \tfrac{3\zeta(3)}{16\pi^2} = \tfrac18\ln 2 + \tfrac32\big(-\tfrac{\zeta(3)}{8\pi^2}\big)$
  (`x01` P5): the seam's $\ln 2$ and cell 26.7's one-leaf constant, in one known number. The operator differs from the
  stage operator by the shift $n^2 \to n^2 - \tfrac14$ (the leaf's $\xi = \tfrac18$ against the stack's $\tfrac16$,
  the conflation T-07 flagged), so this is a relation between constants, not yet an identification.
- **To test:** whether monotone Hadwiger (the second law, §34h) and the $F$-theorem are one inequality on the stack.

### 2.6 Modular theory: the per-observer reconstruction as a theorem — lead
- Bisognano–Wichmann: for a wedge, the vacuum's modular flow is the boost, at $\beta = 2\pi$, and the modular
  conjugation is a reflection composed with a rotation by $\pi$. In canon's terms: the flow is the rotation in the
  plane of the advance, the period is the full turn, and the conjugation is the Osterwalder–Schrader reflection (and
  Jost's $\pi$, L19 #3).
- This is the accepted, theorem-level form of "your Lorentzian description lives inside your horizon": the observer's
  algebra is the wedge's, and what lies behind the horizon is its commutant.
- Connes–Rovelli's thermal time takes the modular flow as the definition of time. Canon's advance is a candidate for
  what that flow is geometrically.
- Paper 3 cites Bisognano–Wichmann; the derivation and the matrix do not use it.

### 2.7 Time–energy uncertainty from the same Fisher term — lead (small, sharp)
- Canon gets Heisenberg from Cramér–Rao (§43). The time–energy form is the Mandelstam–Tamm bound, and its geometric
  statement (Anandan–Aharonov; Braunstein–Caves) is that the Fisher information with respect to the evolution
  parameter is $4\,\mathrm{Var}(H)/\hbar^2$.
- **To test:** with the advance as the parameter and $H = d\Gamma(\sqrt{D_0})$ (§78), whether the shape-splitting
  Fisher law $\tfrac23n^2$ per level (§69) is this identity.

### 2.8 Minkowski functionals on the sky — pattern (observational)
*Heading corrected the same night. It read "The ladder is already measured on the sky". That conflated two bodies:
the ladder is the leaf's quermassintegrals in $E^4$; cosmology's Minkowski functionals are the same family of
functionals applied to excursion sets of an observed field on the sky. Same mathematics (Hadwiger), different body,
and the second is [OS]. For a Gaussian field they carry nothing beyond the spectrum, so on the Gaussian level this is
the Bunch–Davies check canon already has, in another language. It adds something only at the non-Gaussian level.*
- The quermassintegrals' family is cosmology's Minkowski functionals, a standard statistic for the CMB and large-scale
  structure, complete by Hadwiger's theorem. For a Gaussian field their expectations are closed forms (Tomita;
  Adler–Taylor), and the first non-Gaussian corrections are known (Matsubara 2003).
- This is the natural output format for the $f_{\rm NL}$ item in `KS_future_work_03nov26.md`: the leaf's nonlinear
  geometry, reported as shifts of its own ladder on excursion sets.

### 2.9 Weaker — patterns
- **The Gauss map as a chiral field.** $\nu : \Sigma \to S^3 \cong SU(2)$ has a winding number, which is $W_3/2\pi^2$,
  and on a constant-mean-curvature leaf it is a harmonic map (Ruh–Vilms). $A^\pm$ are its left and right currents'
  analogues. On the round leaf it is the identity map, the form of Skyrme's hedgehog on $S^3$. Canon already found
  that the custodial orbit cannot be identified with the normals (§65–§67), so this stays a pattern.
- **The chaos bound.** Horizons saturate $\lambda_L = 2\pi T$. In canon that is $\lambda_L = \kappa$, the profile's
  vertex curvature (Prop 30.1). Likely a one-line cell.
- **Inverse curvature flows.** Gerhardt and Urbas (1990): star-shaped hypersurfaces, which are canon's radial graphs,
  become round under expanding curvature flows. Guan–Li's proof of Alexandrov–Fenchel beyond convexity runs on these
  flows; G1 cites Guan–Li.

---

## 3. First exploration of the six leads (night of 10–11 November)

*Jay: "have a little explore of those 6 extensions and see what comes up." Each claim below was registered in its
script's header before the script ran. All gates passed on the first run; x02's gate F was added afterwards and
registered before its own run.*

### 3.1 Lead 2.5 (RG) — the lead's question is answered, and something else turned up (`x02`) [E4]/[M]
- **The object.** The free energy $F = -\ln Z$ of a scalar on the unit round leaf, operator $-\Delta + 1 + \nu^2$,
  levels $n^2 + \nu^2$ with degeneracy $n^2$. $\nu = 0$ is the stage operator; $\nu = i/2$ is the leaf's own conformal
  scalar ($\xi = \tfrac18$).
- **Result, exact:**
  $$F(\nu) = \frac{\zeta(3)}{4\pi^2} - \frac\pi6\,\nu^3 - \pi\int_0^\nu\frac{t^2\,dt}{e^{2\pi t} - 1}.$$
  Checked against direct zeta-regularised sums to 15–30 digits at five values of $\nu$, and at $\nu = i/2$ it returns
  Klebanov–Pufu–Safdi's $\tfrac18\ln2 - 3\zeta(3)/16\pi^2$.
- **Three readings.**
  1. *The constant* is the stage operator's own $F$: $\zeta(3)/4\pi^2 = -\zeta'(-2)$, minus twice cell 26.7's one-leaf
     constant.
  2. *The local part* is one term, on the volume rung: $-(\nu^3/12\pi)\,W_0$. Measured from the stage operator there
     is no $W_2$ term at all; the usual curvature term appears only when $\nu^3$ is re-expanded in the mass.
  3. *The rest* is a Bose integral at $\beta = 2\pi$, that is, at the ladder's $T = 1/2\pi a$.
- **The constant cancels exactly.** The whole Bose integral is $\zeta(3)/4\pi^2$, so at large mass $F$ is the volume
  term alone, with remainder
  $$F + \frac\pi6\nu^3 = \sum_{k\ge1}g(k,u)\,e^{-2k\pi^2/u},\qquad u = \frac\pi\nu,\qquad
  g(k,u) = \frac{\pi^2}{2ku^2} + \frac1{2k^2u} + \frac1{4\pi^2k^3}.$$
  **This is §86.4's remainder kernel, term by term**, with weight $1$ where the two-leaf shared information has
  $-\sigma_3(m)$. A field's mass on one leaf and two leaves' separation are paired by $\nu u = \pi$.
- **What it says about the lead.** By Hadwiger, every additive term of a leaf's free energy is on the ladder. The
  $F$-theorem's quantity is what is left when the additive terms are removed. So monotone Hadwiger and the
  $F$-theorem are not one inequality: they are complementary. The ladder is exactly what the $F$-theorem throws
  away, and $F$ is the part of the leaf's free energy the ladder cannot see.
- **In plain terms.** A heavy field on the leaf contributes only volume. What it contributes beyond volume dies
  off like $e^{-2\pi\nu}$, one factor for each time a path winds a great circle, and that tail has the same form as
  the tail of what two leaves share.
- **Scope and prior art.** $dF/d\nu^2 = -\tfrac\pi4\nu\coth\pi\nu$ and the value at $\nu = i/2$ are in
  Klebanov–Pufu–Safdi (2011). I have not searched for the closed form in the stage variable or the kernel match; both
  need a prior-art sweep before any claim. The weights $1$ against $\sigma_3(m)$ are not explained here.

### 3.2 Lead 2.1 (Wick generator) — survives, narrowed (`x03` C)
- On canon's own pair, the round $S^4$ and de Sitter (§4a.2c): latitude leaves have $K_E = -\tan\vartheta/\ell$,
  global slices $K_L = \tanh t/\ell$, and $K_E(\vartheta = it) = -iK_L$. That is Ashtekar's $W\circ K = -iK$. Gauss's
  $K$-quadratic term flips sign and the $K$-linear equation does not, which is their "scalar constraint changes,
  Gauss and vector constraints do not".
- **The narrowing.** Their $K$ is the leaf's extrinsic curvature in the **stack's** four-geometry. Canon's $K$ in
  $A^\pm = \Gamma \pm K$ is the leaf's in **flat $E^4$**. On the stack $a(s)^2(ds^2 + d\Omega^2)$,
  $\int\mathrm{tr}K\,dV = (d\ln a/ds)\,W_1$. So the generator is the ladder's $W_1$ only on the rigid stack $a = e^s$;
  otherwise it is $W_1$ weighted by the growth rate.
- So: the continuation canon makes is the one the canonical-gravity literature found. The identification "generator
  $= $ the $k = 1$ rung" is exact only on the rigid stack. The two $K$s must not be merged; $A^\pm$ are flat and
  Ashtekar's connections are not.

### 3.3 Lead 2.4 (fluids) — the Brown–York reading holds on the E⁴ side (`x03` A, B) [E4]
- $\mathrm{div}\,T_1 = 0$ on a non-umbilic graph hypersurface, exactly at a rational point; $\mathrm{div}\,K \ne 0$ there
  (control).
- Under unit normal advance $\partial_wh = 2K$, so $K$ is the leaf's rate of strain: expansion $\theta = \mathrm{tr}K$,
  shear $\sigma = K - \theta h/d$. Then $K - (\mathrm{tr}K)h = \sigma - \tfrac{d-1}d\theta h$, which is the viscous form
  with $\eta = 1/16\pi G$ in every dimension and $\zeta = -(d-1)/8\pi Gd$: $-1/16\pi G$ at $d = 2$, Damour's horizon
  value, and $-1/12\pi G$ on the leaf.
- With the ladder's entropy density $s = \theta/4G$ (§34f), $\eta\,\theta/s = 1/4\pi$ at every point of every leaf.
  It is the ratio of the Brown–York normalisation to the area-law normalisation, both set by one $G$ (§34l).
- **Scope.** These are rates per unit advance, an [E4] statement. "Viscosity" as transport in time is [OS] and is
  not claimed. Unit speed only: with a lapse the July normal-flow note's lapse Hessian enters, and Damour's pressure
  term $\kappa/8\pi G$ should come from it. That is the next step. Damour's values are quoted from memory.

### 3.4 Lead 2.7 (time–energy) — the lead as posed fails; its right form is small and clean (`x03` D) [E4]/[M]
- §69.2's $\tfrac23n^2$ is Fisher information about a **shape** parameter, not about the advance. So it is not the
  Mandelstam–Tamm identity.
- For the advance itself, §69.2's own formula $\delta C = -\varepsilon(f + f')C$ with $f = 1$ (a dilation) gives
  Fisher information $2$ per mode, $2n^2$ per level. That equals $4\,\mathrm{Var}(D)$ for the dilation generator in a
  Gaussian state, which is the identity the lead was after.
- So a unit $\ell = 2$ shape lift carries one third of a unit dilation's information at every level ($n^2/3$ against
  $n^2$ in the trace). And by Cramér–Rao the field on a leaf fixes which leaf it is to
  $\delta\ln a \ge 1/\sqrt{2N}$, with $N \approx (\Lambda a)^3/3$ modes under the wall.
- Scope: §69.2's formula is used at $f = 1$, not re-derived.

### 3.5 Lead 2.3 (optimal transport) — worked by hand, no script [OS]
- From §83.2's two formulas, $d^2r/d\lambda^2 = -\tfrac r2R_{kk}$ for radial light. A bundle of radial rays has
  Jacobian $\propto r^2$ and expansion $\theta = 2r'/r$, so $(-\ln J)'' = \tfrac12\theta^2 + R_{kk}$.
- So the entropy of radial light is convex with excess exactly $R_{kk} = 8\pi G\,T_{kk}$, and the tilt is the whole
  lapse exactly where that excess vanishes (the areal radius affine). Canon's "tilt times focusing" is "affine part
  times convexity excess" in the spherical case.
- To do: read Cavalletti–Manini–Mondino's statement and check it is this, not just compatible with it.

### 3.6 Lead 2.6 (modular theory) — a dictionary, no computation [OS]
| Bisognano–Wichmann | canon |
|---|---|
| the wedge algebra | an observer's patch: what the reconstruction returns inside their horizon (L1) |
| modular flow = boost, $\beta = 2\pi$ | turning in the plane of the advance; the full turn (§30, §46) |
| modular conjugation $J$ = reflection $\times$ rotation by $\pi$ | the reflection $\Theta$ (row 22) with Jost's $\pi$ (row 23) |
| the commutant, the opposite wedge | the far sheet (§41.4's thermofield double; row 13) |
| the bifurcation surface, fixed by the flow | the horizon as $\theta = 90°$ (row 25) |

Every right-hand entry is already in canon. What the theorem adds is that the left-hand column is forced once the
right-hand one holds. Paper 3 cites it; the matrix has no cell for it (22.6 has the KMS half).

---

## 4. Side flags for the matrix — draft proposal (11 November)

*Jay asked for this as a proposal to check. I read all 37 rows in full and flagged each of the 296 cells by hand.
`x04` is a keyword first pass; it was too crude to use (86 cells with no marker, and "leaf" pulls Bohm cells to E),
so the grid below is the hand reading. Nothing in canon was changed. A flag says which side a cell's statement
lives on. It does not say the cell is right or wrong.*

**Flags.**
- **E** in $E^4$: the leaf, the stack, the measure. **M** mathematics on the leaf that needs neither side.
- **O** read through the reconstruction. **X** the cell names an $E^4$ object and its reading after the
  reconstruction, and the cited section makes the crossing.
- **P** a parallel the cell itself declares is not an identity. **A** uses an *auxiliary* Lorentzian space (below).
- **\*** worth a look: a crossing or an [OS] word with nothing in the cell to say so.

| row | object | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | the plane of the advance | E | X\* | X | O | P | P | X | M |
| 2 | one orientation, one reflection | E | O | E | E | P | E | E | M |
| 3 | the wall | E | X | E | O\* | O | E | M | X |
| 4 | the lift | E | X | O | X | M | M | E | M |
| 5 | the nodes and the Jacobian | E | X | X | X | M | E | M | M |
| 6 | Frobenius and the slip | E | X | E | O\* | M | ? | M | E |
| 7 | the Paneitz kernel and the well | E | X | E | X | M | M | M | M |
| 8 | ignitions minus the continuum | E | E | E | M | M | E | M | M |
| 9 | the Steiner ladder | E | X | E | E | M | X\* | E | M |
| 10 | $n = 3$ and the chiral split | E | X | X | X | M | E | M | M |
| 11 | smooth background and corrugations | E | X | X | X\* | E | E | E | M |
| 12 | $\ell = 1$ | E | X | O | X | A | O | X | M |
| 13 | the Flamm throat | E | X | O | X | P | O | O | X |
| 14 | the degenerate seam | E | X | E | E | E | E | M | M |
| 15 | the tension | E | X | E | O | E | E | E | X |
| 16 | the closed leaf | E | O | E | E | M | O | M | M |
| 17 | the stiffness kernel | E | X | O | O\* | P | O\* | E | X |
| 18 | the four-dimensional 2-form | E | O | X | O\* | M | X\* | X | M |
| 19 | instantons and Chern–Simons levels | E | X | X | X | E | E | M | M |
| 20 | the measure | E | X | E | X\* | M | E | M | M |
| 21 | the Gauss map and its degree | E | X | E | E | M | E | M | M |
| 22 | reflection positivity | E | O | X | X | M | X | M | M |
| 23 | spin and statistics | E | E | X | E | M | E | M | M |
| 24 | the first leaves | E | X | E | E | E | X | E | M |
| 25 | horizons | E | X | X | X | P | O | X | M |
| 26 | the stage operator and its heat trace | E | E | E | E | M | M | M | M |
| 27 | Bernoulli numbers | E | X | E | O | M | O | O | M |
| 28 | the closed-leaf Gauss law | E | X | E | O | M | O | E | M |
| 29 | curvature as a boundary term | E | X | E | O | E | E | E | M |
| 30 | the charged throat | E | X | O | O | P | O | O | X |
| 31 | the realizability operator | E | M | E | E | E | – | – | M |
| 32 | the exact radial graph | E | E | O | E | E | E | M | M |
| 33 | support coordinates | E | E | E | E | M | E | M | M |
| 34 | the shell family | A | E | A | E | M | X\* | M | M |
| 35 | placement | A | X | X | O\* | A | E | E | M |
| 36 | absolute curvature | E | M | – | E | – | E | M | M |
| 37 | restricted parallel spinors | E | E | E | E | M | E | M | M |

**Counts.** E 112, M 75, X 53, O 27, P 7, A 5, starred 12 (six X\*, six O\*), one "?", four blanks. Canon's own
labels cover 10 of the 296.

**What the grid shows.**
- **The structure is sound.** Column 1 is $E^4$ in every row. Column 8 is mathematics in 31 of 37, and its five X
  cells each quote a number that belongs to an [OS] process (the end of evaporation). Column 5 is mathematics or a
  declared parallel. The mixing is where it should be: columns 2, 3, 4 and 6.
- **Column 2 is 23 crossings out of 37, and that is the column doing its job**: an $E^4$ object and its reading as
  gravity. In almost all of them the cited section makes the crossing properly. The cells just do not say they are
  crossings.
- **Several cells guard themselves well** and are the pattern to copy: 9.7 ("§34l's area law is entanglement across a
  2-surface, a different object"), 15.7 ("in $E^4$ only"), 19.4 ("an instanton is not a trajectory"), 24.4, 24.6,
  37.5, 13.5 and 17.5 ("a parallel, not an identity").

**Worth a look, most important first.**
1. **Three different Lorentzian spaces share one vocabulary.** (i) The reconstructed spacetime. (ii) The Möbius
   chart's $\mathbb R^{1,3}$, in which a shell is a unit vector (12.5, 34.1, 34.3). (iii) The space of round leaves,
   $dS_5 \subset \mathbb R^{5,1}$ (6.2, 35.1, 35.5, and 25.3's "de Sitter temperature of the space of leaves").
   "Timelike", "proper time", "Lorentz group", "Doppler" and "de Sitter temperature" are used in (ii) and (iii), which
   are not what observers measure. Cell 34.3 labels the celestial-sphere reading [OS]; R1's decision note
   (`STATUS.md`) calls that Minkowski space auxiliary. One of the two labels should give. A fourth label for auxiliary
   spaces would settle every cell in this group.
2. **The bath and the ladder's $T$** (9.6, 18.6, 34.6). These set a radiation bath's temperature, which is [OS],
   against the ladder's $T$, which is an $E^4$ curvature ratio, and call the ratio a constant of the advance. 25.3
   has the same number under an [OS] label "in advance units". The cells should say which $T$ is which.
3. **Cell 1.2, "lapse $\cos\theta = \sqrt f$".** This is §82's reading before §83 repaired it. Cells 4.2 and 17.8
   carry the repair (vacuum only; inside matter times the focusing). 1.2 does not.
4. **Bohm's velocity words with no label** (3.4, 6.4, 17.4, 18.4, 35.4). The guidance velocity and the Madelung
   action with $\partial_tS$ are [OS]; the body says so (§59: "[OS] its slip is the guidance velocity"). The cells
   do not.
5. **Process words on the Euclidean side** (11.4, 20.4: "the randomness that localises the bundle"; 17.6: "viscous
   cap", "finite-time"). W8 says there is no rate on the Euclidean stage, and the 15 October pass marked Prop 40.3's
   Navier–Stokes bullet [OS].
6. **Thermodynamic names on $E^4$ objects** (column 6 in rows 2, 9, 10, 15, 21, 29, 32, 36; also 8.6, 20.6, 26.6).
   Not errors: G1 defines $T$ by the first law along the normal flow and says the match with $\kappa/2\pi$ is a
   coincidence of the round case. But a reader of the matrix alone will take these as temperatures.

**Not a side issue, found on the way.** Cell 34.2 says "Szekeres embeds as a radial graph (C3)". `STATUS.md`'s
plan-pointer correction says the sources give an embedding by swept spheres and that "embeds as a radial graph" has
no source. Worth checking whether the cell carries the unsourced wording.

**Proposal.** Give each cell one of E, M, O, X, P, A as a prefix, as rows 22 and 34.3 already do, and add the same
field to the Atlas graph beside its TT/scalar domain flag. An edge of the graph that joins an E or M cell to an O
cell is then a crossing by construction and can be required to name its route.

---

## 5. Where $\sigma_3$ comes from, the Higgs, and collapse (11 November)

*Jay: the 1-against-$\sigma_3$ weights look informational; think deeper about the Higgs and about collapse; and what
else can be checked or have its assumptions removed. Statuses as in the header. Sides are marked.*

### 5.1 The $\sigma_3$ weights — resolved, exact (`x05` A) [E4]/[M]
- **Result.** With $F(\nu)$ the one-leaf free energy of §3.1 and $R_1(\nu) = F(\nu) + \tfrac\pi6\nu^3$ its non-volume part,
  $$I(u) - \frac u{240} = -\tfrac12F(0) + \frac{\pi^4}{720u^3} - \sum_{k\ge1}R_1\!\Big(\frac{\pi k}u\Big),$$
  checked to 18 digits at three separations, and the $\sigma_3$ series of §86.4 equals the last sum.
- **What it says.** What two leaves share is a sum of one-leaf free energies, one for each harmonic of the gap.
  The gap enters doubled, there and back, as a circle of length $2u$; its harmonics $\nu_k = \pi k/u$ act on a single
  leaf as masses.
  - $k = 0$ is the stage operator: $-\tfrac12F(0) = -\zeta(3)/8\pi^2$, cell 26.7's constant.
  - The Stefan–Boltzmann term is the volume rung summed over the harmonics: $(\pi^4/6u^3)\,\zeta(-3)$.
  - The remainder is one $R_1$ per harmonic.
- **So $\sigma_3(m) = \sum_{k\mid m}k^3$ counts** (harmonic $k$ of the gap) $\times$ ($m/k$ windings of a great circle),
  with $k^3$ because the leaf is three-dimensional. The one-leaf case has weight 1 because it is one harmonic.
- **Jay's guess was right in kind:** the link is the informational one. A mass on one leaf and a separation between
  two leaves are the same variable, $\nu u = \pi$ at the first harmonic.
- **Cells this joins:** 35.8 (shared information), 26.7 (one-leaf constant), 8.6 (Stefan–Boltzmann), 8.3 and 27.3 (the
  Casimir term $u/240$), and row 1.3's "mass as reach along the advance", now as an exact identity.
- Prior art: this is the standard decomposition of a field on a circle times a space into a tower of massive fields
  on the space. Its use here, and the reading of the gap as doubled by the reflection, is the placement. A sweep is
  still owed.

### 5.2 The Higgs
**What canon has** (§40.6, §56, §66.5, §68, §77(e)): mass is reach along the advance; the mass term is exactly the
chirality-swapping $\gamma^nM$; the coset parallel $SO(4)/SO(3) = S^3$; an obstruction to identifying the custodial
orbit with the normals (internal transformations move $H$ and not $n$); and a lead, the quartic as a finite datum at
the wall. The Higgs itself is taken over.

**New angles.**
- **H1. A mass is a mirror leaf — reading on a checked identity [E4].** Three canon facts and §5.1: the reflection
  through the leaf swaps chirality (row 2); the mass term is the chirality-swapping term (§66.5); so a mass couples a
  field to its own image through the leaf; and §5.1 says how much: a leaf with mass $\nu$ is the first harmonic of a
  massless leaf facing its mirror at separation $\pi/\nu$.
- **H2. (P2) only bites for massive matter — reading [OS].** The advance parameter is matter's proper time. Only
  massive matter has one (18.3: "the photon has no clock"). In the Standard Model every mass is the Higgs value times
  a coupling, or QCD's condensate. So in KS's terms the Higgs is what lets matter read the advance. Above the
  electroweak transition nothing in the Standard Model has a clock. Consistent with row 24 (24.4).
- **H3. Both of nature's mass sources sit on the same $S^3$ — pattern.** The Higgs's custodial orbit and QCD's chiral
  condensate are both order parameters on $SO(4)/SO(3)$ that couple left to right, as the normal does. In the
  Standard Model those two are locked together by the weak gauging. That names what canon's obstruction is missing:
  one group acting on both the internal and the frame side, which is the graviweak hypothesis. It would be an
  addition, and $A^+$ is flat while the weak field is not. So it stays a pattern, with the missing ingredient named.
- **H4. The embedding is the frame group's own Higgs field — lead [E4].** $X : \Sigma \to \mathbb R^4$ is four scalars
  on the leaf in the vector of $SO(4)$, which is the custodial representation. Its length $|X| = ae^\zeta$ is the lift:
  the radial mode. Its angular parts are the leaf's own coordinates: gauge, the vector sector. $A^\pm = \Gamma \pm d\nu$
  is the unitary-gauge form, and $\sigma_2(K)$ the quadratic term. So scalar, vector and tensor read as radial mode,
  absorbed modes and corrugation. This is gravity's own Higgs phase, not the electroweak one. The pattern in the
  literature is Stelle–West and MacDowell–Mansouri; neither is in the archive (searched), both cited from memory.
- **H5. The wall as the Higgs's boundary condition — check proposed.** Canon's lead (§77(e)), sharpened two ways.
  - *The scale is definite.* $G = 6\pi/\Lambda^2$ puts the wall at $\Lambda = \sqrt{6\pi}\,M_{\rm Pl} \approx 5.3\times10^{19}$ GeV.
  - *A candidate reason.* The wall's weighting is the maximum-entropy one and the measure is Gaussian in slopes
    (L13.3, L17). **If** that argument holds for every scalar at the wall, a scalar has no potential there: quartic
    and mass both zero at the wall. Whether it extends from the corrugation to matter scalars is not established and
    is the thing to settle first.
  - *The check.* Run the Standard Model's couplings to $\Lambda$ with a public three-loop code and report the quartic
    and its beta function there, with the top-mass and $\alpha_s$ errors. From memory (Buttazzo et al. 2013, to
    verify): the quartic at the Planck scale is about $-0.01$ with today's inputs, and zero needs a top pole mass
    near 171 GeV, a little under the direct average. Froggatt–Nielsen and Shaposhnikov–Wetterich used this boundary
    condition to predict the Higgs mass before it was found.
- **H6. A question for canon: the hierarchy.** The quadratic cutoff term in a scalar's mass and the induced
  Einstein–Hilbert term are the same heat-kernel coefficient. Canon fixes which fields feed that coefficient for
  $G$ (only the corrugation; gauge bosons zero, §34j, §68). Does the same rule fix the cutoff term in the Higgs mass?
  If it does, that is the statement the hierarchy problem asks for, at the wall. Not worked.

### 5.3 Collapse
**The side rule first.** Collapse is a process in time, so it is an [OS] word. $E^4$ has no process: it has the
bundle as a fixed shape, and one measure. The question on the $E^4$ side is what shape the bundle has and what a
reader of the stack, leaf by leaf, sees.

- **C1. A leaf screens — checked (`x05` B) [E4].** Canon's two-leaf correlation $(a_</a_>)^n$ multiplies along the
  advance, so three leaves form a Markov chain mode by mode: $I(A;C\mid B) = 0$. Everything leaf $A$ shares with leaf
  $C$ passes through the leaf between them.
- **C2. Born's product is the leaf seen from both sides — lead on a checked fact [E4].** For a Markov measure, the
  density on a leaf given what is behind it and what is ahead of it is a product: a forward factor times a backward
  factor (`x05` B2). Schrödinger found this in 1931 and remarked on its likeness to $\psi\psi^*$; it is now called a
  Schrödinger bridge. Under the quarter turn the two factors become $\psi$ and $\psi^*$. The map that swaps forward and
  backward is the reflection through the leaf, so the positivity of the product is reflection positivity (row 22).
  The bridge's fluid equations carry a Fisher term with the sign opposite to Madelung's, which is 1.7's statement.
  Bridges are entropic optimal transport, which ties this to lead 2.3. Not in the archive (searched for
  Schrödinger bridge, Zambrini, Bernstein). Cited from memory: Schrödinger 1931; Zambrini 1986; Léonard 2014.
- **C3. Jay's maximal-density point — fits, with one correction [E4].** A bundle pinned at both ends has, per mode,
  variance $2\sinh(nd_1)\sinh(nd_2)/\sinh(n(d_1+d_2))$: zero at either end, widest between. That is a spindle:
  point-like where it is emitted and where it is caught, spread in between. The zero-dimensional occurrence is the
  pinch. The correction: a rule "it collapses to the point of maximal density" would contradict the Born
  statistics, since outcomes are spread as the density and are not always at its peak. What works is: events are
  the pinches, and where a pinch lands is distributed as the product density.
- **C4. No process, so no rate [E4].** On this reading what an observer calls collapse is a reader who holds only
  the forward factor learning the backward one. That is W8's "the Euclidean stage has no rate", with a reason.
- **C5. A tension in canon to look at.** §43.3 and §59 have the lift and corrugation fields as "the leaf's own
  bath" and "an objective localisation (Diósi–Penrose)". Two later results cut against that.
  - §84.1 (24 October): the lift, the leaf scalar and the slip follow the source instant by instant and carry
    nothing away. A field with no freedom of its own cannot be a bath. That leaves the corrugations, which couple
    as a composite.
  - "One leaf cannot carry two dents" is true of one configuration, which is [E4]. A superposition is a statement
    about the reconstructed state, which is [OS], and a state can be spread over dents as over any field. So $E_G$ as
    a trigger rests on a crossing between sides.
  W8 has already moved to a conditional. This suggests the conditional's other branch may not be available.
- **C6. The fork, with an experiment.** What sources the dent?
  - The bundle's density $m|\psi|^2$: canon's Madelung ontology with the dent law. That is the Schrödinger–Newton
    equation, and W8's Jeans relation is of that kind.
  - Or the constraint holds after the reconstruction as an operator relation, the dent tied to the matter operator,
    as the Coulomb field is.
  They differ on gravitationally induced entanglement (Bose et al. 2017; Marletto and Vedral 2017): the second gives
  it, the first does not. Canon's own route (induced Einstein equations, constraint sectors in §84.1, "matter defines
  the metric" in §34k) reads to me as the second. Either way it is a prediction for an experiment now being built,
  and it should be decided from canon rather than left. My reading, to check against §34k and W8.

### 5.4 More that can be checked
1. **The fermion version of §3.1 and §5.1.** The round Dirac spectrum is in 37.8. Does its free energy carry a
   Fermi integral at $\beta = 2\pi$, with the gap's half-integer harmonics? If so, spin and statistics has a cell in this
   language.
2. **Markov with the wall.** Modes ignite at $\Lambda a_n = n$. What law does a newborn mode start in, and is the chain
   still Markov through an ignition?
3. **The bridge's Fisher sign.** Derive the Euclidean fluid equations from the native measure and confirm they are
   Madelung's with the Fisher term's sign reversed.
4. **Is the maximum-entropy argument universal at the wall?** (H5's first step.)
5. **The heat-kernel rule and the Higgs mass.** (H6.)
6. **The dent's source.** (C6.)
7. Still owed from §3: Damour's pressure term from the lapse; the prior-art sweeps for §3.1 and §5.1; reading
   Cavalletti–Manini–Mondino.

---

## 6. The dent fork, the Higgs at the wall, and the fermion version (11 November, afternoon)

### 6.1 The dent fork — decided from canon; the fork was already inside it
**Where the fork sits.** Canon uses "node" in two ways.
- *One node per particle, and the measure over node configurations.* §42.3: "A worldline crosses the leaf at a
  point … What it leaves on the leaf is its wake: the lift and the corrugations." Proposition 42.1: the lift is
  $\frac{4\pi G}a\sum_Im_I\mathcal G(\chi(\hat n, \hat n_I))$, a sum over particles $I$. Theorem 42.2: "$E^4$ has no dynamics;
  there is only the measure, and the node-to-lift map is a change of variables in it", with fermion nodes obeying
  Pauli.
- *One particle is a bundle of real worldlines.* Theorem 43.1: "A particle is a thick worldline whose width is the
  wavefunction's spread." §59's correction: "The particle is the whole bundle, not one node riding it", every
  worldline real. That correction rejected the relay's "the particle is the puncture node; the pilot wave is the
  wake", which is §42.3's own wording.

Put the second reading into Proposition 42.1 and the dent's source is the bundle's density $m|\psi|^2$: the
Schrödinger–Newton equation.

**What canon's other statements say.** All on the first side:
- Theorem 42.2, as quoted: inside the measure the lift is a function of the node configuration.
- Remark 34k.3: "'$\langle T\rangle$ sources $h$' is the semiclassical picture", and §36a: it "does not belong here".
  Proposition 34k.1: the stress itself, in the kernel, defines the metric.
- §84.1: the lift follows the source instant by instant. That is a constraint, as Coulomb's field is.
- Many particles: Theorem 42.2 already works on configurations $\{\hat n_I\}$. A real mass density in three-space
  cannot represent an entangled state, the classic objection to Schrödinger's own density reading.

**Decision.** The dent is tied to the node configuration, place by place. The bundle of Theorem 43.1 is then the
measure's spread over where the node is, not a mass density. None of Theorem 43.1's mathematics changes (continuity,
crossing density $= |\psi|^2$); what changes is what the density is a density of. It is also Jay's own phrase for the
node: "the 0D point-like particle occurrence".

**Consequences.**
1. **Gravity entangles two masses: a prediction.** And the entangling phase is W8's two-lift form between the two
   bodies, $(\phi_{LL} + \phi_{RR} - \phi_{LR} - \phi_{RL}) = (t/\hbar)\,B(\delta\rho_1, \delta\rho_2)$ with $E_G[\delta\rho] = \tfrac12B(\delta\rho, \delta\rho)$
   (`x06` A). With density-sourced dents it is zero (`x06` B). For the proposed experiment's numbers the relative
   phases are $+0.44$ and $-0.13$ rad (`x06` C).
2. **A positive result would not show a graviton.** The entanglement comes through the constrained sector, which
   carries nothing away (§84.1). The tensor quanta stay composite, with no pole (Remark 34k.4). That is a different
   reading of a positive result from the usual one, and it is specific to this base.
3. **No Schrödinger–Newton self-focusing for one particle.** W8's Jeans relation stands as the many-particle
   mean-field statement, which is what fuzzy dark matter is. It should say so.
4. **No spontaneous collapse and no spontaneous radiation.** W8's first branch, no longer conditional on a
   mechanism. "One leaf cannot carry two dents" stays true of one configuration; it is not a trigger.
5. **Still to make precise.** Proposition 43.2's "one leaf, one outcome" then needs the statement that what exists
   is one configuration of the measure (§5.3 C2–C4). One caution carried from §2.0: the measure's leaf-to-leaf
   correlations are Euclidean, and observers' are their continuation, so the one-configuration reading has to be
   stated for a single leaf's statistics.

**Places this touches, for Jay to decide (nothing changed):** Theorem 43.1's wording; §43.3; §59's correction; W8's
title, abstract and §§2–3; cells 5.4, 11.4, 12.4, 20.4, 28.4.

### 6.2 The Higgs at the wall — the reason fails, and the number is measured (`x07`) [OS]
- **The reason does not extend.** Canon's Gaussian in slopes is the maximum-entropy law "at fixed mean slope"
  (§62). The corrugation is constrained only through its slope because its height is a displacement of the leaf in
  $E^4$, and a displacement is a symmetry. A matter scalar has no such symmetry, so nothing in canon removes its
  potential at the wall. It would hold only for a scalar that is itself a displacement, which is H4 and runs into
  canon's obstruction. **So canon does not predict a vanishing quartic at the wall.** H5's "if" is answered: no.
- **The number.** Two-loop running from Buttazzo et al.'s matched values at the top mass, validated first against
  their three-loop values at the Planck scale (all five couplings agree, the quartic to $0.0008$):
  - $\lambda(\Lambda) = -0.0099 \pm 0.0036$ at $\Lambda = \sqrt{6\pi}\,M_{\rm Pl} = 5.30\times10^{19}$ GeV;
  - $\beta_\lambda(\Lambda) = +2.3\times10^{-4}$;
  - the quartic's minimum is $-0.0105$ at $3.6\times10^{17}$ GeV, two decades below the wall, where its beta function
    vanishes; it crosses zero at $5\times10^{10}$ GeV;
  - $\lambda(\Lambda) = 0$ needs a top mass of $171.0$ GeV.
- **Reading.** The Standard Model arrives at the wall with almost no quartic, slightly negative: $2.7\sigma$ from zero
  with the direct top-mass error of $0.29$ GeV. The pole-mass interpretation of that measurement is usually given a
  further half to one GeV, which would bring it under $2\sigma$. Inputs are from memory of the 2024 Review of Particle
  Physics and need verifying.
- **Status.** Not a prediction of the base and not a conflict with it. Near-criticality is a known fact about the
  Standard Model; the base adds a definite scale to quote it at and, so far, no reason for it.

### 6.3 The fermion version (`x08`) [E4]/[M]
- For a Dirac field of mass $\nu$ on the round leaf,
  $$F_D(\nu) = F_D(0) + \pi\Big(\frac{\nu^3}3 + \frac\nu4\Big) - 2\pi\int_0^\nu\frac{t^2 + \tfrac14}{e^{2\pi t} + 1}\,dt,
  \qquad F_D(0) = \frac{\ln2}4 + \frac{3\zeta(3)}{8\pi^2},$$
  checked to 15–25 digits. The whole Fermi integral equals $F_D(0)$, so the constant cancels exactly at large mass,
  as it does for the scalar.
- **Statistics is the sign in $e^{2\pi t} \pm 1$**, at the same $\beta = 2\pi$, the ladder's temperature. Expanded, the
  remainder is an alternating sum over windings of a great circle: a factor $-1$ per winding, which is a spinor
  carried once round. For bosons every winding counts $+1$ (`x02` F).
- **In the archive's constants:** $F_D(0) = \tfrac14\ln2 - 3\times$(cell 26.7's constant).
- **Bears on H1.** The mass enters the Dirac operator as the chirality-swapping term (§66.5), and here it is again
  the variable paired with a gap between leaves, now with half-integer harmonics.
- **Prior art, likely.** The weights $t^2$ and $t^2 + \tfrac14$ are the spectral densities of hyperbolic three-space
  for scalars and spinors, and a sphere's free energy as a thermal sum on hyperbolic space at $T = 1/2\pi$ is
  Casini–Huerta–Myers (2011). So the Planck and Fermi forms of §3.1 and here are very probably that result in
  another guise. What may be ours is the placement: the ladder's $T$, the gap's harmonics and $\sigma_3$ (§5.1). The
  sweep is still owed. Cited from memory.

---

## 7. The rest of the list in one pass, and what the exploration adds up to (11 November, evening)

*Jay: the Standard Model and quantum field theory are inherited, not derived; the point is how they sit in the base
and what that restricts or links. A known result reached here is someone else's answer got by another route, for a
geometric reason, usually replacing an assumption of theirs. Do the whole list at once. This section does that.*

### 7.1 What it adds up to
Everything found on 10–11 November is the work of two objects canon already has: **the full turn** (row 1) and
**the reflection** (rows 2 and 22). Wherever physics carries a $2\pi$ it is the turn, and wherever it carries a
square or a doubling it is the reflection.

| the known result | what its authors had to put in | what it is on the leaf | where |
|---|---|---|---|
| Born's $\psi^*\psi$ | a postulate | the leaf's density seen from both sides, forward factor times backward factor; positive by reflection positivity | §5.3, `x05` |
| a sphere's free energy as a thermal gas (Casini–Huerta–Myers; Anninos et al.) | a conformal map to hyperbolic space and an imposed thermal circle | the leaf's own free energy; the temperature is the full turn, $1/2\pi a$. They sit on the other side of the axis | §3.1, §6.3 |
| Bose and Fermi distributions' $\mp1$ | periodic or antiperiodic conditions, imposed | $+1$ or $-1$ per winding of a great circle: a spinor carried once round | `x02`, `x08` |
| the tower of thermal frequencies | periodic imaginary time, imposed | the gap between two leaves, doubled by the reflection; its harmonics are masses on one leaf | §5.1, `x05` |
| a mass term | a coupling and a field value, given | a field's coupling to its own image through the leaf; mass and separation are one variable, $\nu u = \pi$ | §5.2 H1 |
| gravity entangling two masses | a quantised mediator, usually | the two-lift form between the bodies, through the constrained sector; no graviton | §6.1, `x06` |
| gravity-induced collapse | a trigger, postulated | not needed: no process on the Euclidean side, only one measure | §5.3, §6.1 |
| the Wick transform of canonical gravity (Ashtekar, Thiemann) | found by construction | a quarter turn generated by the $k = 1$ rung, on the rigid stack | §3.2, `x03` |
| the horizon's viscosity and $\eta/s = 1/4\pi$ | a fictitious stretched horizon | any leaf's first Newton tensor, with the ladder's entropy density | §3.3, `x03` |
| the null energy condition as entropy convexity | optimal transport on null surfaces | canon's split of the lapse into tilt and focusing | §3.5 |
| the wedge's modular flow and conjugation (Bisognano–Wichmann) | the axioms | the per-observer reconstruction: turn, full turn, reflection | §3.6 |
| the $F$-theorem's quantity | local terms subtracted by hand | Hadwiger: the local terms are exactly the ladder; $F$ is what the ladder cannot see | §3.1 |
| the cosmological constant as an integration constant | $\det g$ fixed by hand | the reflection leaf's radius (§70): a fact about the configuration | §7.2 (f) |

### 7.2 The remaining items
- **(a) The bridge's Fisher sign — checked (`x09` A) [E4].** With a forward and a backward heat solution, the leaf's
  density and its flow obey continuity and a Hamilton–Jacobi equation with $Q_E = +2D^2(\sqrt\rho)''/\sqrt\rho$. Bohm's
  potential has the opposite sign, and fails the check. So the quarter turn reverses exactly the Fisher term, which
  is cell 1.7.
- **(b) The Higgs mass's cutoff term — measured (`x09` B) [OS], inherited.** Veltman's combination is $-0.15$ at the
  wall and vanishes at $8\times10^{22}$ GeV, about 1500 times the wall. So at the wall the cutoff term in the Higgs
  mass squared is about $-0.001\,\Lambda^2$. What the base adds: the wall is physical, so this is a finite number and not
  a divergence. It gives no reason for the number.
- **(c) Markov through an ignition — statement [E4].** A mode that ignites at $\Lambda a_n = n$ and starts in its own
  one-leaf law, independent of what is already there, leaves the chain Markov. Each ignition then adds $n^2$ modes'
  worth of entropy to the leaf and nothing to what earlier leaves share with later ones. Whether a newborn mode does
  start in that law is canon's to say (§73 has the oscillators).
- **(d) Damour's pressure term — there is none on a leaf [E4].** $\mathrm{div}\,T_1 = 0$ is Codazzi and does not involve the
  lapse. With a lapse $\alpha$ the rate of strain is $2\alpha K$, so the viscous coefficients become
  $1/16\pi G\alpha$ and $-1/12\pi G\alpha$, and no pressure term appears. Damour's comes from the null generators of a
  horizon, which a leaf does not have.
- **(e) "One leaf, one outcome" for a single leaf — proposal.** Everything an observer can check is a record, and a
  record is a configuration of the observer's own leaf. So the whole empirical content is the measure's law on one
  leaf, which is the product of §5.3 C2. Correlations between two leaves are never observed; only their records on
  one leaf are. So the Euclidean character of leaf-to-leaf correlations does not touch what is seen, and "one
  outcome" is one configuration of one leaf.
- **(f) Lead 2.2's surviving half closes onto §70.** Jacobson's null equation leaves the cosmological constant as an
  integration constant; §70 says the reflection leaf's well carries $3/8\pi G\ell^2$ with coefficient one. Same
  statement: $\ell$ is where the reflection leaf sits.
- **(g) The chaos bound — a cell.** Near a horizon separations grow as $e^{\kappa t}$, the hyperbolic image of turning by
  the angle $\kappa t$. Nothing grows faster than the turn. So $\lambda_L = 2\pi T$ is $\lambda_L = \kappa$, Prop 30.1's vertex curvature.
- **(h) The two temperatures in cells 9.6, 18.6, 34.6.** §3.1 and §6.3 are the crossing those cells lacked: the leaf's
  free energy on the Euclidean side is a thermal gas at the ladder's $T$ on the other. That is why a curvature ratio
  is a temperature after the reconstruction.

### 7.3 What did not work, for the record
- Two of the eight leads were conflations of sides, caught the same night (§2.0).
- Time–energy as posed: §69's law is about shape, not the advance (§3.4).
- The maximum-entropy reason for a vanishing quartic does not reach the Higgs (§6.2).
- No identification of the electroweak Higgs with anything geometric; canon's obstruction stands. *(12 November: see §13.1 and §13.3. The obstruction is to an identification; a placement exists.)*

### 7.4 Stepping back once more: landings not yet in the archive (11 November, 17:30)
*Jay asked whether anything else stands out, and whether any field is being left out. Each item below was searched
for in the derivation and the current working docs and not found (except where noted). All are from memory of the
literature; none is computed. Statuses: lead or pattern.*

**The large ones.**
1. **Connes's spectral action and the two-sheet Higgs — lead.** Chamseddine–Connes: gravity plus the Standard
   Model's bosons as $\mathrm{Tr}\,f(D/\Lambda)$, whose expansion is $\Lambda^4\times$volume, $\Lambda^2\times$Einstein–Hilbert, and scale-free
   terms, with coefficients the moments of the cutoff function $f$. They put in: Euclidean signature (their
   framework is Riemannian; Lorentzian is their open problem), a compact space, an arbitrary $f$, and $\Lambda$. Canon
   supplies each: $E^4$ with the reconstruction, the closed leaf, $f$ forced to be the step (§62, where
   $G\Lambda^2 = 6\pi\sqrt{m_3}/m_1$ is already a ratio of cutoff moments), and $\Lambda$ fixed. Route 2's action has the same three
   terms. And in Connes–Lott the Higgs is the connection between a left sheet and a right sheet, with fermion mass
   the inverse distance between them: §5.2 H1's "a mass is a mirror leaf, $\nu u = \pi$" from the other side.
   Caution: their two sheets are an internal finite space, so canon's obstruction (internal against frame) is still
   the question; it now has a precise framework to be put against. **Check:** the spectral action's coefficients
   with $f$ a step, against Route 2's $\Lambda^4/16\pi^2$, $\Lambda^2/24\pi^2$ and $6\pi$.
2. **Causal dynamical triangulations — lead.** The lattice path integral for gravity gives a four-dimensional
   geometry only when three things are imposed: a foliation, slices that are $S^3$, and no topology change. What then
   emerges is a round $S^4$. Those three are (P2) and the pinned Gauss-map degree, and the $S^4$ is §4a.2c's weighted
   stack. Without the foliation the lattice models fail. Hořava–Lifshitz gravity imposes a foliation too.
   **Checks:** their measured slice-volume profile against the stack's weight; and the short-scale spectral dimension,
   reported as 2 across several approaches, against canon's composite kernel with its branch cut.
3. **Mach's principle — lead.** On a closed leaf the slip is a constraint solved from the matter currents with no
   free part beyond the rigid motions (C4 treats those as gauge). So inertial frames are fixed by matter. This is
   Einstein's and Wheeler's argument for a closed universe, and Lynden-Bell, Katz and Bičák's result for frame
   dragging in closed universes. Not in the archive under any name.
4. **Two classic statements about time — leads.** *Page–Wootters:* time as conditional probabilities relative to a
   clock inside a timeless whole; that is §7.2 (e) with §5.2 H2 (only massive matter is a clock). *Pauli's theorem:*
   no time operator because the energy is bounded below; that is the advance's one generator being positive.
5. **State–operator correspondence — pattern.** In radial quantization, which canon names, a state on the leaf is an
   operator at the centre. The Past Hypothesis is then "nothing at the centre but the identity", the no-boundary
   state, and the first leaves' count is what the wall leaves room for.

**Smaller.**
6. **Pair creation and antiparticles.** A worldline that turns back in the advance is tangent to the leaf where it
   turns: the same $90°$ as a horizon. Schwinger's instanton is a full circle in the plane of the advance.
7. **Complexity equals volume** (Susskind) and Lloyd's bound, against the volume rung and Steiner's step.
8. **Crooks's fluctuation theorem:** the ratio of a path's weight to its reflection's is the entropy produced; the
   fluctuation form of the second law, in the reflection's language.
9. **The leaf as a three-dimensional Euclidean field theory on $S^3$:** the home of the $F$-theorem, the parity
   anomaly and the localization literature's exact $S^3$ partition functions.
10. **Asymptotic safety's fixed number** $Gk^2$ against $G\Lambda^2 = 6\pi$; causal sets.

**Fields with no statement yet that need one.**
- **Antiparticles on the Euclidean side.** Cell 2.4 says crossings go one way. Canon has baryogenesis as a lead
  (IV.4) but nothing on what an antiparticle is before the reconstruction.
- **The infrared.** Soft theorems, memory and asymptotic symmetries assume a massless graviton pole and an
  infinity. Canon has neither (composite, closed). What replaces them should be said.
- **Non-equilibrium statistical mechanics** (item 8 is its entry point).
- Flavour and generations: parked by canon, and inherited.

---

## 8. Starting on §7.4's list (night of 11 November)

*One script, `x10`, for everything on the list that can be computed; statements for the rest. All of `x10`'s gates
passed on its first complete run. An earlier attempt hung on one symbolic integral and was stopped before any gate
ran; the integral was substituted ($n = X\sin\theta$) and nothing else changed.*

### 8.1 The spectral action with a step cutoff is the ladder's $F$, and counting alone gives $6\pi$ (`x10` A) [E4]
- **Set-up.** Chamseddine and Connes's principle with $f$ a step is a count: the number of modes of the operator
  below $\Lambda$. Take the stack in the frame where the advance is a length (the cylinder $\mathbb R\times S^3(a)$), the
  leaf's stage operator (levels $n^2$, degeneracy $n^2$), and $X^2 = (\Lambda a)^2 + 1$.
- **Result.** Per unit advance,
  $$\text{count} = \frac{X^4}{16a} = \frac{\Lambda^4a^3}{16} + \frac{\Lambda^2a}8 + \frac1{16a},
  \qquad \text{Route 2's zero-point sum} = \frac{X^4}{8a} = 2\times\text{count}.$$
  - Each is **one term** in $X$, because the stage operator's heat trace stops at its first term. The
    Einstein–Hilbert rung and the $R^2$ term both come from the $+1$ in $X^2$, the curvature shift.
  - Route 2's local part, $(\Lambda^4/16\pi^2)W_0 + (\Lambda^2/24\pi^2)W_2 + 1/8a$, is twice the count term by term.
  - Read as an Einstein–Hilbert action, the count's $\Lambda^2$ term gives $G = 6\pi/\Lambda^2$. **Counting modes below the
    wall, with nothing else, gives Route 2's $G$.**
  - **The factor two is the ladder's $E = 2F$.** The count is the Einstein–Hilbert action per unit advance, the
    ladder's $F$; Route 2's zero-point sum is the energy rung $E$.
    *(Corrected 12 November, §12.2: the two ratios are both 2 on a three-dimensional leaf and differ in every
    other dimension. Read this line as a coincidence at $d = 3$, not an explanation.)*
  - The count is the standard step-cutoff heat-kernel expansion on the cylinder, and twice its $R^2$ term is
    canon's $(1/576\pi^2)\int R^2 = 1/8a$ (Remark 34j.9). Discreteness does not move the local terms.
- **What Chamseddine and Connes put in, and what canon supplies.** Euclidean signature: $E^4$ and the
  reconstruction. A compact space: the closed leaf. An arbitrary cutoff function: the step (§62). $\Lambda$: fixed.
  Their own exact computations on $S^3\times S^1$ and $S^4$ found the expansion stops after two terms with an
  exponentially small remainder ("the uncanny precision of the spectral action", 2010, from memory). Those are
  canon's geometries, and that is §44's and §86's "the heat trace stops".
- **Scope.** One scalar field on the round stack. Their spectral action uses the Dirac operator of the full
  particle content; canon's statement is that only the corrugation feeds $G$ (§68). Canon's Remark 34j.7 says the
  wall must sit on the leaf's modes to keep reflection positivity; here the count was taken with a joint cutoff on
  the leaf's modes and the frequency along the advance, and Route 2 with the cutoff on the leaf's modes only. That
  they agree up to exactly $E = 2F$ is the result; why they do is not yet shown beyond the one-term structure.
- **Bears on:** §34j (Routes 1 and 2), §34f ($E$, $F$), §62, Remark 34j.9; §5.2 H1 (Connes–Lott's two sheets).

### 8.2 Spectral dimension — does not land (`x10` B) [E4]
*(Withdrawn 12 November, §13.7: the right operator is the lift's fourth-order kernel, and it gives 2.)*
The walled leaf's return probability gives spectral dimension 3 above the wall's scale and 0 below it, with no
plateau at 2. The value 2 reported by several approaches comes from a kinetic term that turns quartic at short
scales; canon's kernel stays quadratic up to the wall and then stops. So this is a difference, not a landing.

### 8.3 Mach's principle as three kernels (`x10` C) [E4]
On a closed leaf three totals must vanish, each because an operator has a kernel:
- **charge**: the Laplacian kills $\ell = 0$ (canon's closed-leaf Gauss law, row 28);
- **mass dipole**: the dent operator $-\Delta - 3$ has $\ell(\ell+2) - 3 = (\ell-1)(\ell+3)$, zero at $\ell = 1$ (12.2);
- **angular momentum**: the vector constraint on coexact 1-forms has $(n+1)^2 - 4 = (n-1)(n+3)$, zero at $n = 1$, the
  Killing fields. The source must have no component along them.
The dent's and the slip's operators have the same factorisation. The third is the Machian statement in the
literature (a closed universe has no net angular momentum); canon has it as the exclusion of rotating dust and as
"rigid rotations never decay" (§45.1). The vector constraint's form is quoted from memory (Bardeen) and should be
checked against §84.2's own operator.

### 8.4 The slices of the triangulations (`x10` D)
A round $S^4$'s slices have volume $2\pi^2\ell^3\cos^3\theta$, the profile the lattice simulations report. Given §4a.2c this
is immediate. The content is in what they had to impose to get it (§7.4 item 2).

### 8.5 Antiparticles before the reconstruction — proposal [E4]
- A worldline is an oriented curve in $E^4$. Its crossings of a leaf are signed by direction against the advance.
- **Charge on a leaf is the signed number of crossings**, the intersection number of the worldlines with the leaf.
  The leaf is closed and worldlines have no ends, so the number is the same on every leaf. Charge is conserved
  for a topological reason, before any equation of motion.
- **An antiparticle is a backward crossing** (Stueckelberg, Feynman). A worldline that turns back is a pair: two
  crossings of opposite sign on leaves before the turn, none after.
- Where it turns it is tangent to the leaf, the same $90°$ as a horizon, and Schwinger's exponent $\pi m^2/eE$ is
  $m/2T$ at the turn's own acceleration temperature (`x10` D).
- The reflection reverses the crossing direction, so charge conjugation is part of the reflection; with Jost's
  $\pi$ that is the CPT theorem's content in this language.
- The closed-leaf Gauss law makes the signed count of every *gauged* charge zero on each leaf. Baryon number is not
  gauged, so its count need not vanish; canon's lead IV.4 (the leaf bias fixes a sign) is where that goes.
- **For Jay:** cell 2.4's "crossings in one direction only" needs its scope stated. It is true of the forward
  pole, not of every worldline.

### 8.6 The infrared — statement [OS]
- Gravitational memory is classical general relativity, which canon keeps for radiation (§84.1). It stands.
- Weinberg's soft factor is the Fourier transform of memory. It is classical and needs no pole in a quantum
  graviton's propagator.
- Asymptotic symmetries need a null infinity. A closed leaf has none; they are the description of a system small
  against $a$, good to that order.
- What has no subject here is the soft graviton as a quantum, for the same reason Weinberg–Witten has none
  (Remark 34k.4), and an S-matrix for the whole leaf.

### 8.7 Time — two statements
- **Pauli's theorem.** A time operator conjugate to an energy bounded below cannot exist. In canon the advance has
  one positive generator and the semigroup runs one way (§3). The advance is a parameter, never an operator, for the
  reason Pauli gave.
- **Page–Wootters.** Time as the conditional probabilities of the rest of the world given a clock's reading, inside
  a whole that has no time. That is §7.2 (e) (everything observed is a record on one leaf) with §5.2 H2 (only massive
  matter is a clock). $E^4$ is their timeless whole, with a geometry.

### 8.8 The second law's fluctuation form — lead [E4]
Per mode the leaf-to-leaf chain is a stationary Gaussian one in $\ln a$ and so reversible: a stretch of the stack and
its reflection have equal weight (Crooks's ratio is one). So the conformal content carries no arrow of its own. The
arrow enters where the reflection is broken: at the wall, where modes ignite and never go out, and through masses,
which do not scale with $a$. That would put the thermodynamic arrow on the ignitions and on mass. To check against
§34h and §81.

### 8.9 Patterns left as stated
State–operator correspondence (§7.4 item 5); complexity equals volume, where Steiner's first step is
$dW_0/da = 8\pi Ga\,TS$, the growth-proportional-to-$TS$ form (`x10` D); asymptotic safety, where the fixed number is
scheme-dependent and near one, against $6\pi$: alike in kind only; the leaf as a three-dimensional theory on $S^3$.

---

## 9. The Dirac count, the Compton circle, and Riemann's zeros (12 November)

*Script `x11`. Part 1 passed on the first run. In Part 2, B1–B3 passed on the first run and both B4 gates failed;
the cause was my quadrature, not the claim (below). The first-run log is kept beside the script.*

### 9.1 The spectral action with the Dirac operator (`x11` Part 1) [E4]
- **Two terms, exactly.** The heat trace of $D^2$ on the round leaf is
  $\tfrac{\sqrt\pi}2t^{-3/2} - \tfrac{\sqrt\pi}4t^{-1/2}$ with remainder below $10^{-38}$. So the step count per unit advance
  for a four-component spinor is
  $$\frac{Y^4 - Y^2}{4a} = \frac{\Lambda^4}{8\pi^2}W_0 - \frac{\Lambda^2}{24\pi^2}W_2,\qquad Y = \Lambda a,$$
  with no further local term. This is Chamseddine and Connes's own object, and their "uncanny precision".
- **$G$.** As an Einstein–Hilbert term the magnitude gives $G = 3\pi/\Lambda^2$ for four components and
  $G = 6\pi/\Lambda^2$ for two, that is, for one chirality, which is what the advance's orientation leaves the leaf
  (rows 2 and 37). So counting the corrugation's modes and counting the one-chirality spinor's modes give the same
  $G$. The arithmetic behind it is known: a spinor component carries $R/12$ where a minimal scalar carries $R/6$.
- **Sign.** The spinor's curvature term has the opposite sign to the scalar's. The signs of cutoff power terms
  depend on how the sum is normalised, so I read nothing into that yet.
- **A mass lowers the wall.** With a mass $M$ in the chirality-swapping direction the count is the same polynomial
  in $\Lambda^2 - M^2$: per unit four-volume, $\tfrac1{8\pi^2}(\Lambda^2 - M^2)^2 - \tfrac R{48\pi^2}(\Lambda^2 - M^2)$. Its $M$-dependent part
  is a quartic, a mass term of order $\Lambda^2$, and a curvature coupling: the three terms of Chamseddine and Connes's
  Higgs potential. Normalisations not matched. The mass term of order $\Lambda^2$ is the hierarchy, as in their work and
  in §7.2 (b).
- **The mirror sits at half a Compton wavelength.** For a mass $M$, §5.1's first harmonic is a circle along the
  advance of proper circumference $2\pi/M$: the Compton wavelength. The mirror leaf is at $\pi/M$. Connes–Lott's two
  sheets are at distance $1/M$. So "a mass is a mirror leaf" (§5.2 H1), de Broglie's internal clock, and their
  two-sheet picture are one statement, with the advance as the direction between the sheets.

### 9.2 The count and Riemann's zeros (`x11` Part 2) [M]
*The mathematics here is classical (Mellin transforms, the explicit formula, Mertens). What is done is to place
it on the leaf. It does not advance the proof of anything.*

Leaf levels $n$, degeneracy $n^2$, wall at $X = \Lambda a$, smooth wall $f(x) = e^{-x^2}$.

- **The count hears no zeros, and that is why gravity's rungs are exact.**
  $\sum n^2f(n/X) = \tfrac{\sqrt\pi}4X^3$ with nothing else, to 40 digits. As a contour integral it is
  $\tfrac1{2\pi i}\int\tfrac12\Gamma(\tfrac s2)\,\zeta(s-2)\,X^s\,ds$, and every pole of the wall's factor sits exactly on a trivial zero of
  $\zeta(s-2)$. The only pole left is the volume term. So the spectral action's "uncanny precision", canon's "the
  heat trace stops" (§44, §62), and the trivial zeros of the zeta function are one fact.
- **Put the exclusion sign on the count and it becomes a sum over the nontrivial zeros.** Weight each level by
  $\mu(n)$: $+1$ or $-1$ by the parity of the number of primes in $n$, zero if a prime repeats. Then
  $$\sum\mu(n)\,n^2f(n/X) = \sum_\rho\frac{\Gamma(1+\rho/2)}{2\,\zeta'(\rho)}\,X^{2+\rho} + (\text{terms in }\ln X\text{ from the trivial zeros}),$$
  checked against a direct sum at $X = 30, 60, 120$ with 30 zeros, agreeing to $10^{-19}$ or better. There is **no
  volume term at all**. The first tone has amplitude $2.07\times10^{-4}\,X^{5/2}$ and frequency $14.1347$ in $\ln X$.
- **The Riemann hypothesis in this language:** no tone is louder than $X^{5/2}$. Equivalently the sharp signed count
  $\sum_{n\le X}\mu(n)n^2$ grows no faster than $X^{5/2+\varepsilon}$, against $X^3$ for the plain count. Up to $2\times10^6$ its
  ratio to $X^{5/2}$ never exceeds $0.49$.
- **What the sign is.** On the ignition comb a level $n$ is a product of prime steps. $\mu$ forbids a repeated prime
  and signs by parity: Pauli's rule on the comb. (Spector's and Julia's reading of $1/\zeta$ as the fermionic version
  of the gas whose partition function is $\zeta$; from memory.) This is a different sign from §6.3's, which is per
  winding of a great circle. They should not be merged without an argument.
- **What two leaves share has both zeta factors.** For $0 < \mathrm{Re}\,s < 3$,
  $$\int_0^\infty\Big[I(u) - \frac{\pi^4}{720u^3}\Big]u^{s-1}\,du = \Gamma(s)\,2^{-s-1}\,\zeta(s+1)\,\zeta(s-2):$$
  one factor from the gap's windings and one from the leaf's levels. It vanishes at $s = \tfrac52 + i\gamma$ for each
  Riemann zero (checked at the first: $10^{-30}$, against $10^{-9}$ one unit away). The duality $u \leftrightarrow \pi^2/u$ of §86 is the
  functional equation, and it exchanges the two factors: levels with windings, which by §5.1 is mass with
  separation. The product $\zeta(w)\zeta(w-3)$ is the classical $L$-function of the weight-four Eisenstein series; canon's
  §86 already has the duality and the trivial-zero termination.
- **B4's first-run failure.** I cut the integral at $u = 30$, but the subtracted term decays only as a power; the
  tail left out was $2.4\times10^{-4}$, the size of the miss. The tail is now done analytically and both gates pass. The
  claim was not changed.

**In plain terms.** Count the leaf's modes under the wall and you get gravity's action, exactly, because the only
zeros the count meets are the trivial ones. Count them with the exclusion sign and the volume term cancels
completely; what is left is a set of tones, one for each nontrivial zero. The Riemann hypothesis says how loud the
tones may be.

**Bears on:** §44, §62, §70 (the comb, and the open positivity), §86; cells 8.8, 9.8, 23.8, 26.8, 35.8. It gives
the (target, RH) cells a common form. It does not close them: the open step is still the positivity.

---

## 10. Looking for the positivity (12 November)

*Jay: check the positivity, be open-minded, and look around the matrix and the construction even if the first idea
fails. **Status up front: the positivity was not found.** The first idea fails. Three things were found on the way.
The mathematics is classical; what is done is to place it on the stack. Scripts `x12`, `x12b`. Read from canon and
not re-derived: §44, §54.6, §54.8 (the target, "no slack", and that reflection positivity cannot act on the theta
object).*

### 10.1 The first idea fails: there is no positivity on the signed count (`x12` Idea 1)
The Möbius-signed count of §9.2 changes sign. The zeros enter it as poles of $1/\zeta$, and every criterion on that
side is a bound on growth, not a positivity. So the object carrying the zeros as tones is not the object a
positivity can act on.

### 10.2 Which object it does act on, and on which side (`x12` Idea 2)
With $k = s - \tfrac12$ the tilt conjugate to the advance (§54.6),
$$h(k) = \frac{\xi'}\xi\big(\tfrac12 + k\big) = \sum_\gamma\frac{2k}{k^2 + \gamma^2}$$
(checked against 120 zeros and a tail estimate, to $3\times10^{-5}$). The same positivity then has two forms, one on
each side of the axis.
- **[OS] Weil's form is Bochner's.** The kernel is $D(u - v)$ with $D(u) = 2\sum_\gamma\cos\gamma u$, which the explicit formula
  writes as continuum minus comb minus wall. It is positive exactly when $D$ is the trace of a unitary group along the
  advance.
- **[E4] The Euclidean form is Källén–Lehmann's.** $h(k)/2k = \sum_\gamma1/(k^2 + \gamma^2)$ is a sum of free propagators in the
  tilt, with the heights of the zeros as masses. Its transform along the advance is
  $C(u) = \sum_\gamma e^{-\gamma|u|}/2\gamma$, a positive mixture of decaying exponentials: a reflection-positive correlator, with mass
  gap $14.1347$. This is Lagarias's criterion (§54.6) read as a correlator.
- **So §54.8 is right that reflection positivity cannot act on the theta kernel, and the object it acts on is the
  response $\xi'/\xi$, not $\xi$.** The quarter turn carries one form into the other.
- In radial quantization, masses along $\ln a$ are scaling dimensions. The Riemann hypothesis is then the statement
  that a spectrum of dimensions is real with positive weights: unitarity. (An amplitude with the zeros as its
  resonances is in the literature: Remmen 2021, from memory.)
- **What is still missing, in this form:** an observable on the stack whose correlator along the advance is $C(u)$.
  The stack's own correlator (Route 2) has the integers as its masses, not the heights.

### 10.3 The leaf's own version is a theorem, and it shows where the difficulty is (`x12` Idea 2a)
- For the leaf, the response is $h_{\rm leaf}(k) = \pi k\coth\pi k - 1 = \sum_n2k^2/(k^2 + n^2)$ (§3.1). Its poles are at $k = \pm in$,
  on the line, because the stage operator is self-adjoint. The leaf's determinant satisfies its own Riemann
  hypothesis.
- Its explicit formula is §3.1's closed form: a volume term plus a sum over windings of great circles, **each with
  a plus sign**.
- Riemann's has continuum plus wall **minus** the comb. This is the known sign problem (Berry–Keating; Connes's
  "absorption spectrum"), and on the stack it reads: the leaf's windings add, the advance's ignitions subtract.
- **A reading, and a lead.** "Continuum minus what has ignited" is what the wall excludes. On that reading the
  zeros belong to the modes above the wall, and each ignition removes one from that set. In canon the wall is a
  projection on each leaf's modes, and it grows along the advance. A form $\langle g, (1 - P)g\rangle$ built from a projection is
  positive automatically. **So the open step in a sharper form: is Weil's functional exactly the trace against the
  wall's complement, with the half-density and the wall's own term coming out right?** Connes's difficulty is that
  his cutoff is a product of two projections that do not commute; Connes and Consani (2021, from memory) obtained
  Weil positivity for test functions of small support with exactly such a two-sided cutoff. I have not attempted
  the computation. Canon's "no slack" (§54.8, Rodgers–Tao) still applies: anything that works has to be exact.

### 10.4 A positive measure for $\xi$ that the construction already has: the width of a pinned path (`x12` Idea 3, `x12b`)
- **Theorem (Biane, Pitman and Yor 2001; Chung, Kennedy 1976).** For a Brownian bridge $b$ on $[0, 1]$ with relief
  $R = \max b - \min b$,
  $$E\Big[\big(\sqrt{2/\pi}\,R\big)^s\Big] = 2\,\xi(s)\qquad\text{for every complex }s.$$
  Checked here by exact quadrature of the relief's law at three values of $s$ to 14 digits; it vanishes at the first
  zero ($2\times10^{-28}$); the functional equation is the symmetry $E[Y^s] = E[Y^{1-s}]$ of the width's law; and a simulation
  gives $E[R] = 1.2538$ against $\sqrt{\pi/2} = 1.2533$ and $E[R^2] = 1.6452$ against $\pi^2/6$.
- **Where the bridge is in the construction.** Twice.
  - The zonal sector of the stage operator is $-d^2/d\chi^2$ on $[0, \pi]$ with both ends pinned (cell 26.1, Prop 42.1). A
    Gaussian profile with that precision is a Brownian bridge in the polar angle, pinned at the node and its
    antipode. (That precision is the gap's zeroth harmonic, §5.1; the one-leaf marginal of the four-dimensional
    field has $\sqrt{D_0}$ instead and is rougher.)
  - A free particle's pinned worldline between two leaves is a Brownian bridge in the Euclidean measure: §5.3 C3's
    spindle. Its width in one direction is $R$.
- **So Riemann's $\xi$ is the moment function of the spindle's width**, the object Jay proposed for collapse. The
  relief is also the mean width of the path's convex hull, a rung of the ladder for a one-dimensional body.
- **The Riemann hypothesis in this language:** the logarithm of the width has Newman's Lee–Yang property (§54.6).
  This gives canon's Lee–Yang statement a concrete random variable. It does not prove the property.

### 10.5 What failed and what was not tried
- Idea 1, as registered.
- Two sets of gates failed on their first runs for numerical reasons of mine, with the claims unchanged: Idea 3's
  quadrature (a cancelling series used where its dual form was needed; first-run log kept), and the simulation's
  gate 3c (grid bias; re-posed in `x12b` with the bias extrapolated away; the failing line is left in `x12`'s log).
- Not tried: the computation in §10.3's lead; a mixed-volume (Alexandrov–Fenchel) realisation of Weil's form,
  canon's own candidate; the Paneitz and Dyson-gas rows.

---

## 11. Three attempts at the positivity: the wall's complement, Alexandrov–Fenchel, the Dyson gas (12 November)

*Jay asked for all three. **Status up front: none of them proves the positivity.** Each sharpens what would. Script
`x13`. Parts A and C passed on the first run. In Part B three gates failed together on the first run from one
quadrature error of mine (an integral whose breakpoints did not resolve a narrow peak, error $2\times10^{-6}$); a second run
crashed on a typing slip in the repair; the third passes everything. Claims and formula unchanged; the first-run
log is kept.*

### 11.1 The wall's complement (`x13` A) [E4]
- **What the lead turned out to be.** "Weil's functional is the trace against the complement of a true projection"
  is Connes's 1998 criterion: he proved the trace formula with a cutoff that is a product of two non-commuting
  projections, and showed that the formula with a genuine projection is equivalent to the Riemann hypothesis. So
  the lead is not a shortcut. It is the known open statement. (From memory.)
- **What the construction supplies for it.** Connes needs three things: a scaling flow, the multiplicative action
  of the integers, and a projection. On the stack:
  - *the flow* is the advance;
  - *the integers act by winding.* In the zonal sector (canon's $\psi = \sin\chi\times$ profile) the map $\chi \mapsto n\chi$ sends level
    $m$ to level $nm$. It is the $n$-th power map $g \mapsto g^n$ of the leaf $S^3 = SU(2)$, a map of degree $n$, and
    $(g^n)^m = g^{nm}$;
  - *the projection* is the wall, and in the variable "age" $v = u - \ln m$ (advance since the mode ignited) it is
    simply $v \ge 0$.
- **A symmetry of the walled stack.** "Wind $n$ times **and** advance by $\ln n$" sends $(u, m)$ to $(u + \ln n, nm)$ and
  leaves every mode's age unchanged. It commutes with the wall. The advance alone does not. This is Proposition
  44.3's "the steps compose", as an operator, and it is the natural analogue of Frobenius in canon's §44 plan.
- **Also from this language:** the count $\sum n^2f(n/X)$ of §9.2 is Connes's sum-over-integers map applied to the wall's
  shape. Its transform is $\tilde f(s)\zeta(s-2)$, which vanishes at the zeros whatever $f$ is. So the zeros are the tones that
  **no wall shape can put into the count**: his "absorption spectrum", exactly, and §9.2's two counts are its two
  faces.

### 11.2 Alexandrov–Fenchel (`x13` B) [M]
- **Weil's form has the shape of a mixed-volume form, exactly.** Write Weil's functional as (pole part) minus $W$.
  - The pole part is $2\,\mathrm{Re}\,\hat g(0)\overline{\hat g(1)}$: a hyperbolic plane, one positive and one negative direction (checked).
    In Weil's proof for curves these are the two fibre classes, which meet each other once and themselves not at
    all.
  - So the Riemann hypothesis is the statement that **the comb-plus-wall form $P$ = (pole part) $-\,W$ has exactly one
    positive direction**: Lorentzian signature. That is the signature Alexandrov–Fenchel gives every mixed-volume
    form, and the Hodge index theorem gives every intersection form.
- **Computed from the primes and the wall alone, with no zeros:** on twelve test functions (Gaussians in $\ln x$ of
  width $0.1$, centres $0$ to $2.75$), Bombieri's explicit formula reproduces the sum over zeros to $10^{-18}$; $W$ is
  positive with smallest eigenvalue $2.2\times10^{-8}$; and $P$ has **one positive eigenvalue ($1.82$) and eleven negative**.
- **The leaf's own Alexandrov–Fenchel form** at the round $S^3$ is $4 - n^2$ on level $n$: one positive direction (the
  dilation), a four-dimensional kernel (the translations), the rest negative. Same signature type. It is minus the
  dent operator $B^2 - 4$.
- **No identity was found, and the round leaf's form cannot be it.** It is diagonal in the leaf's levels with
  integer weights, so it cannot see the heights of the zeros. What canon's plan needs is a mixed volume on the
  stack paired with itself, in which a test function is a body and the comb is its intersection with the graphs of
  §11.1's "wind and advance" maps. That object is now named precisely. It is not built.
- **Bears on:** §44's open step and §54.8's target. It gives them a concrete computable form: the matrix $P$.

### 11.3 The Dyson gas and Paneitz (`x13` C) [M]
- **The wall on a stretch of the advance is Dyson's gas.** The wall is a band limit. Compress it to a stretch of
  the advance of length $T$: the operator is the sine kernel, the kernel of the $\beta = 2$ gas, the statistics the
  zeros are observed to follow.
  - $0 \le K \le 1$, so the wall's complement on a stretch, $1 - K$, is positive (checked).
  - $\mathrm{tr}\,K$ is the Weyl count **exactly** ($20.0000000000$, $40.0000000000$): the "uncanny precision" a third time.
  - $\mathrm{tr}\,K(1 - K)$, the gas's number variance, is $(\ln 2\pi L + \gamma + 1)/\pi^2$: $0.64955$ and $0.71978$ against the formula's
    $0.64955$ and $0.71978$. It is logarithmic, the growth of a free fermion on a line (canon's $c = 1$, row 5.5).
- **So §11.1 and this are one object.** The operator the three languages point at is the wall compressed to a
  stretch of the advance: the prolate operator. Connes and Consani's partial positivity uses it, and Connes and
  Moscovici (2022) report that its spectrum matches the zeros at large height. (Both from memory.)
- **Paneitz, as the electric reading.** $\xi'/\xi(\tfrac12 + k)$ is the field at the tilt $k$ of unit charges at the zeros
  (§54.7's electric half). Lagarias's criterion says the field points away from the line everywhere to its right.
  The de Bruijn–Newman flow, which canon reads as widening the wall's Gaussian (§54.8), moves the zeros as a
  repelling logarithmic gas, Dyson's dynamics without noise; "no slack" says the gas has only just reached the
  line. In four dimensions the logarithmic kernel is Paneitz's (row 7). This is a language for the statement. I
  found no positivity in it.

### 11.4 Where this leaves the open step
One object, said three ways: a true projection whose complement carries Weil's form (Connes); a mixed-volume
form of Lorentzian signature (canon's plan); the gap operator of a free-fermion gas (Dyson). The construction now
has a named candidate for each piece: the wall as the projection, "wind and advance" as the correspondence, the
matrix $P$ as the form. What is not done is the identification itself, and by "no slack" it has to be exact.

---

## 12. The rest of the list (12 November, morning)

*Jay: do the whole list before returning to the Riemann layer. One script, `x14`, for everything that can be
computed (28 gates). First run: 23 passed; `B1` and `B3` failed on form (sympy left a Beta function unevaluated)
and `J2` crashed on a typing slip. Both repaired without touching a claim; second run all pass. First-run log kept.
The Standard Model and field theory are inherited throughout; what is recorded is how they sit on the base.*

### 12.1 Flat ambient, sharpened (`x14` A) [E4]
The weakest of the three forcings (§1). Three statements now, in rising strength.
- **The ladder couples downward in a curved ambient.** In a space form of curvature $c$ the Steiner chain is
  $$\frac{dW_k}{dr} = (k+1)W_{k+1} - c\,(4-k)\,W_{k-1},$$
  pointwise, for any principal curvatures. With $c = 0$ each rung feeds only the one above, and the top rung is a
  constant (the degree). With $c \ne 0$ every rung also feeds the one below, $W_3$ moves, and nothing is topological.
- **The thermodynamics does not close.** With canon's $E = W_2/4\pi G$ and $S = W_1/4G$, the temperature the first
  law needs is $\kappa/2\pi = 1/2\pi a$ in $E^4$. On geodesic spheres of $S^4$ it is
  $(3\cos^2r - 2)/\pi(\tfrac32\sin 2r - \tan r)$: neither the curvature over $2\pi$ nor the intrinsic radius's, and it
  changes sign at $\tan^2r = \tfrac12$. In $H^4$ it tends to the constant $1/\pi$. Only the flat ambient has a
  geometric temperature that satisfies the first law on every leaf.
- **The advance is a similarity only in flat space.** Curvature times intrinsic radius is $1$ in $E^4$, $\cos r$
  in $S^4$, $\cosh r$ in $H^4$. So only in $E^4$ are the leaves copies of one another at different scales, which is
  what $s = \ln a$, the ignition steps $\ln n$, and the two-leaf correlator $e^{-n|\Delta\ln a|}$ all use. And a complete
  Riemannian manifold with a similarity that is not an isometry is flat (Laugwitz, Thm 13.6.1; Kobayashi–Nomizu
  p. 242 Lemma 2 for the local statement). **So "the advance is a change of scale and nothing else" forces $E^4$.**
- **What this does not say.** $E^4$, $S^4$ and $H^4$ are conformal to one another, and the conformal sector cannot
  tell them apart (canon uses the $S^4$ frame, `test_272`). The forcing is for the ladder and the wall, which are
  not conformal.
- **Bears on:** §1; §34f; §4a.2c.

### 12.2 Correction to §8.1: the factor two (`x14` B) [E4]
§8.1 said the factor two between Route 2's zero-point sum and the step count "is the ladder's $E = 2F$". That was
too quick.
- For a leaf of dimension $d$ the ratio of zero-point sum to count is $\pi/((d+1)\,\mathrm B(d/2, 3/2))$:
  $1,\ \pi/2,\ 2,\ 3\pi/4$ at $d = 1, 2, 3, 4$.
- A $d$-dimensional ladder (my extrapolation: $E \propto a^{d-2}$, $S \propto a^{d-1}$, $T \propto 1/a$, first law) has
  $E/F = d - 1$.
- They agree at $d = 3$ and at no other $d$ up to 12.
- **So:** on the three-dimensional leaf the two ratios are both 2, and the term-by-term agreement follows because
  each side is a single power of $X$. I have no argument that one causes the other. It joins canon's list of
  things true only at $n = 3$ (the Gauss count; `test_248`'s Legendre factor), as a fact, not yet a reason.

### 12.3 The second law and the ignitions (`x14` C; against §34h, §81) [E4]
- §34h: the second law is monotone Hadwiger (`test_252`). §81.2: a conformal bath's entropy is constant under the
  advance; the leaf's own entropy grows as a horizon's does. §8.8's lead is consistent with both.
- **An exact piece of arithmetic.** With $G = 6\pi/\Lambda^2$ and $N = \Lambda a$:
  $$S = \frac\pi4N^2 = \frac\pi2\sum_{n\le N}n, \qquad E = \frac{\Lambda^2a}4 = \frac1{2a}\sum_{n\le N}n,$$
  each to relative $1/N$. Level $n$ has $n^2$ modes of frequency $n/a$, so $\sum n = \mathrm{Tr}\,B^{-1}$ under the wall.
- **Read:** the ladder's energy is one half-quantum per ignited *level* (not per mode), and each ignition adds
  $\tfrac\pi2n$ to the entropy, $\pi/2n$ per new mode. So the leaf's entropy grows in steps, at the ignitions, and
  between ignitions nothing changes. That is §8.8 with a number on it. Status: observation; the "per level" reading
  is arithmetic until a reason is given for why a level counts once.
- Not covered: massive baths. §81 treats conformal content only.

### 12.4 Mach: the vector constraint (`x14` F; against §84.2) [E4]
- §84.2 has Hartle's equation and the far field. It has no closed-leaf vector constraint, so §8.3's third kernel is
  an addition, consistent with canon.
- The constraint, read from Durrer's review (eq. 2.53): $-\tfrac12(\Delta + 2K)\sigma = 8\pi G(\rho + p)a^2\Omega$. On the
  transverse vector harmonics of $S^3$ the multiplier is $(\ell-1)(\ell+3)$, `x10` C's operator, zero on the Killing
  fields. Its source is $\rho + p$, the same combination as §84.2's P3.
- So the three kernels stand: charge ($\ell = 0$), mass dipole ($\ell = 1$ of the dent), angular momentum ($\ell = 1$
  of the slip). The rigid rotations are the kernel, which is `test_286`'s "never decay".

### 12.5 The Wick generator's quarter turn is §46's — statement
- §46 continues the advance, $\tau = it$. The extrinsic curvature is half the normal derivative of the leaf's
  metric, so the same substitution gives $K \to -iK$: `x03` C's check on $S^4$ and de Sitter.
- $\int K\cdot E$ counts normal derivatives (`x01` P4: under dilation it scales as the degree). So the generator
  $(i\pi/2)\int K\cdot E$ multiplies by $e^{i\pi/2}$ once per normal derivative. One quarter turn, the same one.
- What stays different: Thiemann applies the transform to states. Canon lets only correlators cross (the
  reconstruction). Same turn, different bridge.

### 12.6 The scalar in the count (`x14` I) [E4], inherited content
- For $D^2 + M^2$ the step count's local density is $(1/8\pi^2)[(\Lambda^2 - M^2)^2 - \tfrac R6(\Lambda^2 - M^2)]$. So a scalar
  that enters as a mass term appears with $M^4 + \tfrac R6M^2 - 2\Lambda^2M^2$, and with its kinetic term the curvature
  coupling is $\xi = 1/6$.
- **The link:** $\xi = 1/6$ is the value canon's Prop 4a.1 requires for reflection positivity on an expanding leaf
  (`test_189`). Chamseddine and Connes get the conformal coupling from the heat coefficient; canon gets it from
  positivity under the advance. Same number, two reasons. (Their text confirms a curvature–Higgs term; its
  coefficient I derived, I did not read it from their paper.)
- **A limit.** Their relation $g^2f_0/2\pi^2 = \tfrac14$ (eq. 4.10, read) with the step's $f_0 = 1$ gives $g^2 = 4.9$.
  The measured $g_2^2$ is below $0.43$ at every scale, and where the three couplings come nearest one another
  they are near $0.3$. So the step cannot be the cutoff function for their full
  model's gauge sector. That agrees with canon: the gauge content is inherited, and only the corrugation feeds $G$
  (§68). The spectral action lands for gravity and the scalar's curvature coupling, and not for the gauge couplings.
  *(Taken further in §13.5: the induced part is equal for the three groups and is 3% of the measured stiffness.)*

### 12.7 Hamilton–Jacobi with a lapse (`x14` D) [E4]; Schrödinger is [OS]
- $f = 2\nu\ln Z$ turns $\partial_wf = \alpha(x) + \tfrac12|\nabla f|^2 + \nu\nabla^2f$ into $\partial_wZ = \nu\nabla^2Z + (\alpha/2\nu)Z$.
  **The lapse is the potential.** Nothing else changes.
- With $\nu = \hbar/2m$ and the worldline weight $e^{-mc^2\int N\,dw/\hbar}$: $V = mc^2N$. For $N = 1 + \Phi/c^2$ that is the
  rest energy plus $m\Phi$. So Newton's potential enters the heat equation because the lapse is the local rate of
  proper time per unit advance, which is (P2).
- This closes §3.3's "to be redone with the lapse". Scope: slopes small (the $\sqrt{1 + |\nabla f|^2}$ expanded once).

### 12.8 "One leaf, one outcome" as a proposition [E4] → [OS] at the last step
- **Hypotheses.** (i) The measure on the stack is Markov from leaf to leaf (`x05` B; Gaussian sector).
  (ii) A record is a function of one leaf's configuration.
- **Statement.** For any event $A$ on a leaf, given data on a leaf behind and a leaf ahead,
  $P(A) = \int_A\varphi\,\hat\varphi$, with $\varphi$ carried forward from behind and $\hat\varphi$ carried back from ahead. All
  that can be checked is of this form. Correlations between two leaves enter only through their records on one.
- **Consequences.** Outcomes are configurations, one per leaf; the weight is a product of two factors, which
  the reconstruction reads as $\psi^*\psi$; nothing happens to the measure when a record forms.
- **What it needs from canon:** hypothesis (i) beyond the Gaussian sector, and through an ignition (§7.2 c).

### 12.9 The patterns, worked
- **State–operator (`x14` E) [M].** A level-$\ell$ mode on the leaf is the restriction of a harmonic polynomial of
  degree $\ell$ on $E^4$; there are $(\ell+1)^2 = n^2$ of them. So:
  - the stage operator's $n$ is (number of derivatives at the centre) $+ 1$, the scaling dimension of the free
    field's $\ell$-th derivative; $B = \sqrt{D_0}$ is the dilation generator, and $e^{-n|\Delta\ln a|}$ is $r^{-\Delta}$;
  - $\sum n^2q^n = q(1 - q^2)/(1 - q)^4$: four directions to differentiate in, minus the field equation;
  - **the wall is a cutoff on scaling dimension**: a leaf of radius $a$ carries the field's Taylor expansion at the
    centre to order $\Lambda a - 1$, and an ignition admits one more order. The first leaf carries the value only.
  - Radial quantization is standard and canon has the cylinder map (`test_262`). The reading of the wall and
    ignitions is the new part.
- **The leaf as a three-dimensional theory [M].** Canon's leaf bias $\eta(0) = \tfrac12$ (Prop 4b.6) is the parity
  anomaly's half-integer level, its sign fixed by the direction of the advance. Pattern only.
- **The Gauss map's energy (`x14` G) [E4].** $E(a) = 3\pi a/2G + 31/240a$ balances at $\Lambda a = \sqrt{31/60} = 0.72$,
  below the first ignition. So on every leaf that carries a mode the energy increases with $a$; the Casimir term
  never stabilises anything. No Skyrme-like leaf.
- **Inverse curvature flows [E4].** Under unit-speed advance the radii of curvature all grow by the same amount,
  so a convex leaf's departure from round falls as $1/a$. Canon has this (`test_222`, `test_265`). Gerhardt's
  and Urbas's flows round faster; they are different speeds, not canon's.
- **The fifth valuation (`x14` H) [E4].** Integrated along the advance, the tension rung is
  $(\Lambda^4/16\pi^2)\,V_4$, the enclosed four-volume, and the energy rung is $S/2\pi$. So the total action to leaf $a$ is
  $$\frac{\Lambda^4}{16\pi^2}V_4 + \frac S{2\pi} + \frac{31}{240}\ln a,$$
  and all five of Hadwiger's valuations of the enclosed ball appear: $V_4$ here, $W_0$ to $W_3$ on the ladder.

### 12.10 Non-equilibrium statistical mechanics — statements
- **Fluctuation–dissipation.** `x02`'s $dF/d\nu^2 = -\tfrac\pi4\nu\coth\pi\nu$ is the leaf's $\langle\varphi^2\rangle$: the flat value times
  $\coth(\beta\nu/2)$ at $\beta = 2\pi$. That factor, zero-point plus thermal, is the fluctuation–dissipation theorem's. [M]
- **Detailed balance** is the KMS condition at the full turn. [OS]
- **Onsager reciprocity** is the symmetry of the two-leaf kernel under exchange of the leaves. [E4]
- **Crooks:** §8.8, with §12.3 saying where the entropy is produced.
- Nothing here is new physics; it is the same full turn read in a fourth vocabulary.

### 12.11 Prior art for the closed forms (`x14` J)
- **$F(\nu)$ on the round leaf is known.** Anninos, Denef, Law and Sun (2020), eq. (50), in polylogarithms; `x02`'s
  Planck-integral form equals it to 20 digits. The derivative is Klebanov–Pufu–Safdi's eq. (91), and the Dirac
  derivative their eq. (99) (`x08`'s form matches).
- **The shared information's structure is known for the thermal sphere.** Kutasov and Larsen (2000): the same
  Mellin kernel (a Gamma function times two zeta functions) and corrections of order $e^{-4\pi^2RT}$. Gibbons, Perry
  and Pope (2006): the temperature inversion of the energy by Ramanujan's formula, Casimir term $1/240$. The
  archive's own `test_323` and `test_289` have the Lambert series and the $-1/240$.
- **Not found in those:** the remainder written as a sum of one-leaf free energies over the gap's harmonics
  (§5.1). The mechanism is the textbook reduction over a circle, so I expect it is written somewhere; I did not
  find it in the papers opened.
- **What is canon's own** is the reading: their circle is a temperature, put in; canon's is the gap between two
  leaves, and the "mass" is the mirror leaf at $\nu u = \pi$. Their sphere is a de Sitter horizon or a conformal
  boundary; canon's is the leaf.

### 12.12 The null energy condition theorem, read
Cavalletti, Manini and Mondino, Theorem 1.6: the null energy condition holds iff the entropy power
$\exp(-\mathrm{Ent}/(n-1))$, taken against the rigged volume of a null hypersurface, is concave along null-geodesic
transport. The engine is their Prop. 4.3: with $W = \ln\det J$ the Jacobian of the null flow,
$W'' + W'^2/(n-2) \le -\mathrm{Ric}(L, L)$. That is the focusing equation, so §3.5's identification holds: canon's
"focusing" factor is their entropy convexity. The "tilt" factor is canon's and has no counterpart there.

### 12.13 Sources: verified, and three corrections
- **Verified this session:** top mass $172.57 \pm 0.29$ (2024 summary table; the 2025 review quotes $172.52 \pm 0.33$,
  which moves $\lambda$ at the wall by $+0.0003$); Higgs mass $125.20 \pm 0.11$; $\alpha_s = 0.1180 \pm 0.0009$. `x07` stands.
  Also: Biane–Pitman–Yor (Bull. AMS 38, 2001); Lagarias (Acta Arith. 89, 1999); Connes–Consani (Selecta 2021);
  Connes–Moscovici (PNAS 2022); McCann 2020; Mondino–Suhr (JEMS); Chamseddine–Connes 2010 (two terms "up to an
  astronomically small correction" on $S^3\times S^1$); Chamseddine–Connes–Marcolli eq. (4.10); Parikh–Wilczek for
  Damour's $\eta = 1/16\pi G$, $\zeta = -1/16\pi G$ and the stress $(Kh - K)/8\pi G$ with a flat interior.
- **Correction 1, Bose et al.** Their parameters are as `x06` has them. Their printed phases are $\sim0.7$ and
  $\sim-0.2$; the direct evaluation with those parameters, which `x06` gates, gives $+0.44$ and $-0.13$. `x06` C's
  header attributed its numbers to the paper. It now says they are my evaluation. I do not know the reason for
  the difference.
- **Correction 2, the similarity theorem.** I had it as Kobayashi–Nomizu's. The global statement is Laugwitz's.
- **Correction 3, the vector constraint.** Read from Durrer's review, not from Bardeen's paper.
- **Still from memory:** the list in §25 not named above.

### 12.14 The test index, read in full
`TEST_INDEX_sep26.md` runs to `test_355`. Where this session's work meets tests already in the archive:
- `test_248`, `test_249`, `test_252`: the Legendre factor two, thermodynamic consistency as Alexandrov–Fenchel, the
  second law as monotone Hadwiger. §12.2, §11 and §12.3 lean on these and re-ran none.
- `test_304` to `test_306`, `test_311`: the explicit formula on the stack, which positivity the hypothesis needs,
  the wall as the step, Pólya's kernel. §9–§11 start from these; what they add is the signed count as a sum over
  zeros, the bridge-relief law, and the comb-plus-wall form's signature.
- `test_323`, `test_289`, `test_316`: the shared information and its Mellin transform. §5.1 adds the harmonic sum.
- `test_189`: the conformal coupling from reflection positivity (§12.6). `test_286`: rigid rotations (§12.4).
- I found no test that contradicts anything in these notes.

### 12.15 What the pass adds, in three lines
1. **Flatness now has a reason of its own:** the advance is a change of scale, and only flat space has one.
2. **The wall is a cutoff on scaling dimension**, an ignition is one more derivative at the centre, and the leaf's
   entropy and energy count ignited levels.
3. **Two inherited numbers get a second reason on the base:** $\xi = 1/6$ (heat coefficient there, positivity
   here) and Newton's potential in the heat equation (the lapse).

**Waiting on Jay** (unchanged, to discuss next): the matrix flags and cells 1.2, 2.4, 34.2 (§4, §8.5); the wording
of Theorem 43.1, §59 and W8 now the node is the particle (§6.1); what law a newborn mode starts in (§7.2 c, which
§12.3 and §12.8 now both depend on).

---

## 13. The gauge system on the leaf, read backwards (12 November, midday)

*Jay: "inherited" is not a place to stop. Put the gauge system on the leaf and the advance, see what the mathematics
says, and work back to which object of canon it is. This section does that for the electroweak sector, the gauge
couplings and the Higgs, and re-opens three things earlier sections had closed as "does not land" or "waiting".
One script, `x15`, 24 gates, all pass on the first run. Nothing here derives the Standard Model. Each item says
what an inherited piece* is *on the leaf.*

### 13.1 The three connections of a leaf, and what an internal index is [E4]
- A leaf carries three $SU(2)$ connections: the two flat chiral halves $A^\pm = \Gamma \pm K$ (Theorem 38.1) and
  the Levi-Civita connection $\Gamma$ halfway between them.
- **Spin uses $\Gamma$.** An index carried by a flat half is different in kind: because that half is flat and the
  leaf simply connected, it has a global parallel frame (Remark 38.4's parallel spinors), and a rigid rotation of
  that frame moves no point. **An index referred to a flat chiral half is an internal index.**
- Canon already uses this. The operator along the advance is $B = D_Y + 3/2a$ (§66.4). The Dirac operator of the
  flat half is $D_Y \pm 3/2a$: the two zero modes of $B$ are that half's parallel spinors. So an $E^4$ spinor of
  one chirality, restricted to a leaf, is a leaf spinor transported by one flat half, and the other chirality by
  the other. The two transports differ by $2K$, and the mass term $\gamma^nM$ is what joins them (§66.5).
- **This is the Standard Model's electroweak skeleton**: one chirality coupled to an $SU(2)$ connection, the other
  not, and a term joining them that must transform under both, i.e. as a vector $(\tfrac12, \tfrac12)$. In the frame
  where one half is zero, the other is $\nu^{-1}d\nu$ and the joining term carries the normal $\nu$.
- **G6's obstruction (§66.5), reshaped.** It asked for an intertwiner between the internal and frame groups and
  found none among Yukawa coefficients. The intertwiner is §67.4's lifted Gauss map $(p, q)$, $\nu = p\bar q$: it
  converts flat-half indices into leaf-frame indices, and it exists because the ambient is flat (P1). The Higgs
  and the normal need not be identified. They are two fields valued in the same space, the vectors of $E^4$.
- **§40.6's "both halves are flat, so neither is the $W$ field", reshaped.** Flatness is what makes a half usable as
  an internal parallelism. The $W$ field is the departure of that connection from flat. That departure is the
  inherited part; where it lives is not.
- **Elsewhere:** Nesti–Percacci (canon cites them) and Woit's *Euclidean twistor unification* (2021, abstract read):
  take Euclidean $\mathrm{Spin}(4)$ as fundamental, gauge one $SU(2)$ as the chiral spin connection and the other as
  the weak field, and let the degree of freedom that picks the imaginary-time direction be the Higgs. They put in
  the Euclidean primacy and the distinguished direction. Canon has both for a reason: $E^4$, and the normal.

### 13.2 The weak field's symmetric sector on the stack (`x15` A) [E4]
On the round stack take the $SU(2)$ field that respects the leaf's symmetry, $A = \Gamma + \phi(a)\,K$.
- **Its vacua are the two chiral halves**, $\phi = \pm1$, with Chern–Simons levels 0 and 1. That difference is
  $W_3/2\pi^2$ (§67.4): the ladder's top rung is the spacing of the weak vacua.
- **The top of the barrier is the Levi-Civita connection**, $\phi = 0$, level $\tfrac12$, energy $3\pi^2/g^2a$. On a
  leaf the sphaleron is the configuration in which the gauge field equals the spin connection.
- **The instanton is the path between them along the advance**:
  $$A(a) = \Gamma + \tanh\!\big(\ln(a/\rho)\big)\,K,$$
  action $8\pi^2/g^2$, level change 1. It is centred on the leaf of radius $\rho$.
- **Its action density is canon's weight to the fourth power**: $I = 12\,\Omega^4/\rho^4$ with §4a.2c's
  $\Omega = 2\rho^2/(\rho^2 + r^2)$, so $I\,r^4 = 12\,\mathrm{sech}^4$. The weight that makes the stack a round $S^4$ is the unit
  instanton of size $\ell$, and the reflection leaf is its centre leaf. A leaf (centre, radius) and a unit instanton
  (centre, size) are the same five numbers; canon has the two metrics on them (§77 (b)–(c), cell 19.7).
- **Cell 19.8's polynomial is the Chern–Simons level.** Canon's $\eta(B_t) = t/2 - 2t^3/3$ equals
  $\tfrac13[CS(\tfrac12 + t) - \tfrac12]$ identically, down to the left limit $-\tfrac32$ at $t = \tfrac32$. The factor
  three in the argument is the known one for Dirac operators with torsion (Bismut; from memory). So cells 19.8
  and 21.3 are one cubic.
- The double well and the level are standard (Gibbons and Steif use the homogeneous field on $S^3$; abstract read).
  What canon adds is that the family is $\Gamma + \phi K$, so every point of it is already named.

### 13.3 Where the electroweak group sits (`x15` E) [M]
- The rotations of $E^4$ that commute with a complex structure $J$ are $U(2)$: the whole of one chiral half, and
  the $U(1)$ generated by $J$ in the other. Fixing a unit vector as well leaves a single $U(1)$.
- Under that $U(2)$ the spinors of $E^4$ are two singlets with $T_3^J = \pm\tfrac12$ and one doublet, and a vector is a
  doublet with $T_3^J = \pm\tfrac12$. With $Y = T_3^J + (B - L)/2$ and $Q = T_3 + Y$:
  - $B - L = -1$: hypercharges $0, -1$ and $-\tfrac12$; charges $0, -1$. The leptons, with a right-handed neutrino.
  - $B - L = \tfrac13$: hypercharges $\tfrac23, -\tfrac13$ and $\tfrac16$; charges $\tfrac23, -\tfrac13$. The quarks.
  - $B - L = 0$, the vector: the Higgs doublet, $Y = \tfrac12$, one neutral component.
- So with §13.1's placement: the weak group is one flat half; hypercharge is the turn generated by $J$ in the
  other half, plus $B - L$; the Higgs is a vector of $E^4$; **electric charge is the rotation that fixes the
  normal**; and the unbroken group is what survives choosing a normal. The Standard Model gauges only a $U(1)$ of
  the second half because only $J$ is chosen there.
- **What $J$ is in canon.** A complex structure on $E^4$ is a field of 2-planes containing the normal: at each leaf
  point, the normal and one tangent direction $J\nu$. That is a Hopf fibration of the leaf (cell 7.6), and the
  2-plane is the plane of the advance, whose quarter turn is canon's $i$. So hypercharge's turn and the $i$ of
  the reconstruction are the same turn. Status: the group theory is checked; "the same turn" is a statement.
- **Not supplied:** $B - L$ and colour. One family is four copies of this content (a lepton and three colours),
  which is Pati–Salam's count. Woit takes colour from twistor space, where the stabiliser of a point (a leaf
  point together with a $J$) is $U(3)$. Canon's space of leaves is the space on which twistors are the spinors.
  Pattern only; nothing computed.
- **Generations.** §48's four tests stand. The only label canon has that no rotation mixes is the harmonic number
  of a gap (§5.1), and its masses go as $1 : 2 : 3$. Not that, as it stands.

### 13.4 Neutrality and the admitted sectors force the charge sum (`x15` D) [E4] + inherited charges
- A unit step of the weak level creates one of each left-handed doublet, so it creates electric charge
  $2N_{\rm gen}(N_cy_Q + y_L)$.
- A closed leaf has zero net charge on every leaf (Remark 40.2a), and every sector is admitted (Prop 40.2).
- **Together: $N_cy_Q + y_L = 0$.** With the measured hypercharges that is $N_c = 3$, and it is the statement that
  the proton's charge is minus the electron's. Row 19 and row 28 of the matrix already hold the two halves; the
  matrix had not multiplied them.
- This is anomaly cancellation, reached from the leaf's $\ell = 0$ kernel. The usual route calls an anomalous
  gauge theory inconsistent; here the inconsistency is a named one, a leaf with net charge.

### 13.5 The gauge stiffness (`x15` B, C) [OS], inherited numbers
- **Running is ageing.** A mode ignites at $\Lambda a_n = n$ with the wall's coupling. Afterwards the coupling it sees
  depends only on its age $\ln(a/a_n)$: $1/g^2 = 1/g^2_\Lambda \mp (b/8\pi^2)\times$age. The beta coefficient is the gauge
  field's term on the ladder's scale-free rung, per e-fold, as $31/240$ is the corrugation's.
- **At the wall** (two-loop run of `x07`): $1/g^2 = 2.57,\ 3.97,\ 4.34$. Instanton actions $203,\ 314,\ 343$.
- **Colour confines at age 49.0 e-folds** (one loop). The proton's scale is $\Lambda e^{-S_{\rm inst}/b_0}$ (§74.5): the
  hierarchy between the proton and the wall is one instanton's action at the wall divided by $b_0$.
- **Measured and unexplained:** hypercharge's pole sits $49.4$ e-folds on the other side of the wall. The two
  ages agree to $0.9\%$; they are equal at $1.24$ times the wall. Equivalently $b_1g_1^2 = b_3g_3^2$ there: the
  trace anomaly's hypercharge and colour coefficients are equal and opposite at the wall. One coincidence among
  several combinations looked at, one-loop ages from two-loop couplings. Recorded, not claimed.
- **The count is species-blind.** The step count's $F^2$ term weights each group by $\sum T(R)$ over the fermions
  under the wall, and three complete generations give 6 for each of the three groups. So the part of the
  stiffness the wall induces is equal for the three forces.
- **But it is small:** $1/2\pi^2 = 0.051$, under 3% of each measured value. So §12.6's "the step cannot be their
  cutoff" is better said this way: **$G$ is induced and the gauge stiffness is not.** That matches canon from the
  other side (only the corrugation induces; §49, Corollary 34k.2). The three numbers at the wall are data. What
  canon says about them is their form: three ages.

### 13.6 The Higgs length and the wall (`x15` F) [OS], inherited numbers
- **The count cannot see a mass.** Canon's wall sits on the leaf's level (§49). The number of modes under it is
  then the same whatever the field's mass. The zero-point sum does depend on it:
  $\tfrac12\sum n^2\sqrt{n^2 + \mu^2} = N^4/8 + \mu^2N^2/8 - (\mu^4/16)\ln N + \dots$
- So the wall's vacuum energy depends on the Higgs length through two combinations: $\mathrm{Str}\,M^2$ (Veltman's)
  and, in its running, $\mathrm{Str}\,M^4$ (the quartic's beta function at zero quartic).
- **Near-criticality, in canon's terms: the one tension is nearly blind to the Higgs length.** At the wall the
  quartic combination's gauge and top parts are $0.068$ and $0.058$, cancelling to 15%; Veltman's are $0.68$
  and $0.83$, to 18%; and the quartic itself is $-0.010 \pm 0.004$ (§6.2).
- Canon's §77 (e) lead is "a boundary condition at the wall". This gives it a content to test: *the tension does
  not depend on the Higgs length*. "The tension is the corrugation's own zero-point energy, counted once" (§34k)
  is the sentence it would follow from if matter's zero-point sums are not added to it. Nature has the quartic
  consistent with that at $2.7\sigma$ and Veltman's combination off by 18%.
- Elsewhere: Froggatt and Nielsen (1995) predicted the top and Higgs masses from two degenerate vacua, one at
  the Planck scale; Shaposhnikov and Wetterich from a fixed point. Both put the condition in.
- With §12.6: the same count gives the scalar $\xi = 1/6$, canon's positivity value.

### 13.7 Three things re-opened
- **Spectral dimension lands after all (`x15` G) [E4].** §8.2 used the second-order stage operator. The lift's
  own kernel on the stack is fourth order (Prop 4a.2d), and its return probability gives dimension $2.00$. The
  2 that the triangulations, asymptotic safety and Hořava report is the conformal factor's fourth-order kernel:
  in canon, the Paneitz row. Whether it shows as a plateau depends on where the fourth-order term overtakes the
  second-order one, which is at or near the wall. §8.2's "does not land" is withdrawn.
- **Why a level counts once (`x15` H) [E4].** §12.3's sum $\sum n$ is the trace of the one-leaf covariance
  (§66.3): $E = \sigma a\,\mathrm{Tr}\,C$ and $S = \pi\sigma a^2\,\mathrm{Tr}\,C$. The ladder's energy and entropy are the
  corrugation's total variance on the leaf. Each mode counts by its variance, $1/n$, and there are $n^2$ of them.
- **What law a newborn mode starts in.** `test_222` P4: the construction's state is the conformal image of the
  flat vacuum. The walled measure is that state restricted to the modes under the wall, and in the Gaussian
  sector the modes are independent. So a newborn mode has its own stationary law and the chain stays Markov
  through an ignition. §7.2 (c) and §12.8's hypothesis (i) hold in the conformal Gaussian sector from canon; I
  had listed this as waiting on Jay and it was already answered.
- **Massive baths (§12.3's gap).** `x02`'s remainder is $e^{-2\pi\nu}$ per winding with $\nu = Ma$: the Boltzmann
  factor at the ladder's $T = 1/2\pi a$. A massive field leaves the leaf's thermal content once the leaf outgrows
  its Compton length over $2\pi$. §81's statement extends: the bath's species count falls as the leaf grows.

### 13.8 The Gauss map as a chiral field, properly [E4]
*(15 November: the identity, the bound and its saturation are now gated, `x18` E3.1; see §16.3.)*
- The Gauss map is a map $S^3 \to S^3$ of degree one, pinned. In the Skyrme model that is a unit of baryon number,
  and the energy is built from the eigenvalues of the map's strain tensor (Manton). The strain tensor of the
  Gauss map is the third fundamental form, $K^2$. So $K$ is the square root of Manton's strain, and the Steiner
  ladder is the list of symmetric functions of that root: $W_1, W_2, W_3$ against Skyrme's $\mathrm{tr}K^2$,
  $\sigma_2(K^2)$ and the degree. The odd rungs exist because the advance fixes the sign of the root.
- $E(a) = 3\pi a/2G + 31/240a$ has the form of the Skyrmion's energy on a three-sphere (Manton and Ruback: a term
  growing with the radius and one falling), and §12.9's balance point is where that energy is least. It is below
  the first ignition. From memory; pattern.

### 13.9 The dictionary
| inherited piece | what it is on the leaf | where in canon | status |
|---|---|---|---|
| a weak-isospin index | a spinor index referred to a flat chiral half | Thm 38.1, Remark 38.4, §66.4 | statement |
| the $W$ field | that half's departure from flat | §40.6 | inherited |
| the weak vacua | the two chiral halves; spacing $W_3/2\pi^2$ | §67.4 | checked |
| the sphaleron | the Levi-Civita connection | — | checked |
| the instanton | $\Gamma + \tanh(\ln a/\rho)K$; density = weight$^4$ | §4a.2c, §40.2 | checked |
| the Higgs doublet | a vector of $E^4$; mass term $\gamma^nM$ | §66.5, §48 | statement |
| unitary gauge | the leaf-adapted frame | §38 | statement |
| hypercharge | the turn in the plane of the advance, plus $B-L$ | cell 7.6, §46 | group theory checked |
| electric charge | the rotation fixing the normal | — | group theory checked |
| charge sum $N_cy_Q + y_L = 0$ | neutrality × admitted sectors | Remark 40.2a, Prop 40.2 | checked |
| running | a mode's age | §74.5 | statement |
| $g(\Lambda)$ | not induced; three ages | §53, §74.6 | data |
| near-criticality | the tension blind to the Higgs length | §77 (e), §34k | measured: 15%, 18% |
| spectral dimension 2 | the lift's fourth-order kernel | Prop 4a.2d | checked |
| colour, $B - L$ | three leaf directions and one advance direction; algebra locked (§14.1) | — | algebra checked; why internal is open |
| generations | — | §48, §14.2 | not found; five gates, two routes closed |

**For Jay.** §13.1 changes how §40.6 and §66.5 read: both say "obstruction" where the same facts give a placement.
That is canon's wording, so it joins the list to discuss.

---

## 14. Gemini's extensions note checked, and the turn for the zeta function (12 November, evening)

*Jay attached `extensions_gemini_carbon.txt` and asked whether there is really nothing for colour and generations;
and said the step missing from the Riemann layer is the reconstruction's Euclidean-to-Lorentzian turn applied to
the spectral zeta function. One script, `x16`: 19 gates. First run: 13 passed, 5 failed, 1 not yet posed. Four of the
five were my slips (a number type, three quadratures) and pass after repair with no claim changed. The fifth
was a wrong claim of mine; it is left failing and re-posed as II-6b. First-run log kept.*

### 14.1 Gemini's note, claim by claim (`x16` I)
| claim | verdict |
|---|---|
| Prop 1.1: $\rho_\Lambda W_0(\ell) = F(\ell)$; $\sigma W_0/F = (\Lambda a)^2$; $\rho_\Lambda/\sigma = (\Lambda\ell)^{-2}$ | **Holds.** The third is canon's (§34k, "Counting"). The first is the closed Friedmann equation at the throat written on the ladder: the vacuum energy in the throat leaf is that leaf's free energy. |
| §1.2: $a_0/\ell = \sqrt{\Omega_\Lambda/\lvert\Omega_k\rvert}$ | Holds; a definition rearranged. |
| Prop 2.1: $U(2)$ is the centraliser of the Hopf complex structure; charge is $T_{3L} + T_{3R}$ | **Holds**, and is §13.3 found independently. |
| §2.2: $U(3)$ from the $3 + 1$ split, and from $O(6)\cap Sp(6)$ on a node's phase space; $B - L = (\tfrac13, \tfrac13, \tfrac13, -1)$ | **The algebra holds.** In both routes the $U(3)$ contains the leaf's rotations (gate I-D), so a spatial rotation would turn the colour index. Gemini's scope note says the bundle must be unsoldered; this is why. |
| Prop 2.2: sixteen states, one generation; $\mathbb Z_6$; one Higgs doublet from the quaternions | **Holds.** Charges, all four anomaly sums, and exactly six trivial central elements checked. It is the left-right, Pati–Salam embedding, built on the leaf's numbers. |
| Prop 3.1: no fundamental axion-like boson coupled to $F\tilde F$ | **Follows, given Prop 40.5's premise** as the note states it (a real positive bosonic measure). The steps are standard: the coupling is odd under the reflection, so it carries an $i$. Read, not gated; I did not re-read Prop 40.5. |
| Prop 4.1: bound states along the advance cannot multiply species | **Holds** (gate I-E: two bound states, reflected kernel of rank one to $10^{-16}$). A real fifth gate. It also closes §13.3's "harmonics of a gap" idea, which lives on the same axis. |
| §4.2: triality on $T \oplus T^*$ gives three generations | **Does not, as posed.** See §14.2. |

### 14.2 What this changes in §13
- **Colour and $B - L$: I undersold it.** §13.9 said "pattern". The fibre algebra is locked: the leaf's three
  directions and the advance's one give $B - L = (\tfrac13, \tfrac13, \tfrac13, -1)$, and with §13.3's $U(2)$ the group is
  the Standard Model's, quotient included.
- **Two routes meet.** Gemini's $\mathrm{tr}(B - L) = 0$ on three leaf slots and one advance slot is the same equation as
  §13.4's $N_cy_Q + y_L = 0$ from neutrality and the admitted sectors (gate I-C). One comes from the algebra and one
  from the closed leaf. $N_c = 3$ is the leaf's dimension in the first and the charge balance in the second.
- **What is still open for colour** is the reason the triplet index is internal. §13.1's criterion offers one: refer
  the four complex directions to the ambient frame, which is flat, and let the normal pick the lepton slot. The
  collision to resolve: the $U(2)$ of §13.3 acts on the same four directions and does not commute with that $U(3)$,
  whereas in the Standard Model they commute. The fermion needs two ambient indices, or the two groups need
  different homes. Not settled.
- **Generations: one gate gained, one lead tested and failed.** Gemini checked triality against the leaf's
  $SO(4)$ inside $G_2$. The test that matters is the Standard Model group and spin together:
  - Under space $\times$ internal, $\mathrm{Spin}(4)\times\mathrm{Spin}(4)$, the three eights are a vector of each factor;
    bispinors of like chirality; bispinors of unlike chirality (gate F1). Three different things. The third is
    §13.1's matter content, the second is mirror matter, the first is a position vector and a Higgs-like
    internal vector.
  - A group acting alike on all three has rank at most 2 (gate F2). The Standard Model group has rank 4.
  - $B - L$ acts as $\pm1, \pm\tfrac13$ on two of them and $0, \pm\tfrac23$ on the third (gate F3).
  - So triality on the node's phase space relates matter, mirror matter and the vector. That is the relation
    supersymmetry uses in ten dimensions, not a family symmetry. Colour alone ($SU(3)\subset G_2$) does act alike
    on all three, which is why the idea keeps returning (Boyle 2020 and others; titles found, not read).
- **Standing:** generations are not found. Five gates now, and two candidate routes closed.

### 14.3 The turn for the zeta function (`x16` II) [M]; the reading is a statement
*(15 November: canon's §54.6–§54.8 already has the Lee–Yang reading, Lagarias's form and the de Bruijn–Newman remark. See §17.0 for what this section adds to them.)*
Jay: the missing step is Euclidean to Lorentzian. Worked through, that is right, and I had the sides the wrong
way round for the zeros.
- **The leaf's levels are the Matsubara frequencies of the full turn.** Sums over $n$ are Euclidean sums at
  $\beta = 2\pi$. Turning the spectral variable a quarter turn gives a Planck integral at the ladder's temperature:
  $$\zeta(s) = 2\sin\tfrac{\pi s}2\int_0^\infty\frac{\omega^{-s}}{e^{2\pi\omega} - 1}\,d\omega, \qquad
  \mathrm{Tr}\,B^{-s} = \zeta(s - 2) = -2\sin\tfrac{\pi s}2\int_0^\infty\frac{\omega^{2-s}}{e^{2\pi\omega} - 1}\,d\omega.$$
  **That equality is Riemann's functional equation** (it is his first proof). So the reconstruction's step, applied
  to the spectral zeta function, is the functional equation, and the leaf's spectral zeta is a moment of
  black-body radiation at $T = 1/2\pi$.
- **Hermite's formula is row 8.** $\zeta(s) = \frac1{s-1} + \frac12 + 2\int_0^\infty\frac{\sin(s\arctan t)}{(1+t^2)^{s/2}(e^{2\pi t}-1)}dt$:
  the continuum, half a level at the wall, and a Planck-weighted integral along the turned axis. "Ignitions minus
  the continuum" is the third term. At the first zero the three cancel to $10^{-26}$.
- **The same split is in the leaf's response** (§10): $\sum 2k^2/(k^2 + n^2) = (\pi k - 1) + 2\pi k/(e^{2\pi k} - 1)$.
- **The turn's dictionary.** $\Gamma(w)\zeta(w-2)$ is the Mellin transform of $\mathrm{Tr}\,e^{-\theta B}$ over the angle
  $\theta$ of the turn. The strip is where neither the level sum nor the Planck integral converges. The functional
  equation is the reflection. Moving up the critical line is the boost, $B^{-it}$.
- **Which side the primes are on.** Weil's criterion is positivity of $w(u - u')$ with $w(u) = \sum_\gamma e^{i\gamma u}$:
  a Wightman function. Its Schwinger partner is $\sum_\gamma 1/(k^2 + \gamma^2) = \xi'/\xi(\tfrac12 + k)/2k$, Lagarias's
  form (same measure, gate II-6). The variable $u$ is where the primes sit, at $u = \ln n$, and that is canon's
  advance, $\ln a$. **So for the zeros, canon's Euclidean advance is the real-time axis**, and the Euclidean axis is
  $k$, the distance from the critical line. §10 and §11 looked for a Euclidean positivity of the comb on the
  advance. There is none to find there; the comb is the oscillating side.
- **The step that remains, in this language.** On the Euclidean axis everything is smooth and positive:
  $\xi(\tfrac12 + k) = \int\Phi(u)\cosh(ku)\,du$ with $\Phi > 0$. That is a partition function in which $k$ is a field
  coupled to the advance variable, and its zeros in imaginary field are the Riemann zeros. The hypothesis is the
  **Lee–Yang property** for that measure. $\Phi$ is the law of the log of §10's bridge relief. Lee–Yang theorems
  are proved for ferromagnets, so the question is whether canon's measure makes the relief ferromagnetic in that
  sense. I have not tested it.
- **A number from the failed gate (II-6b).** Moving one zero off the line by $\delta$ does not break the Wightman
  matrix on a short window. With forty zeros and $\delta = 0.2$, a window of 3 in $\ln a$ sees nothing (minimum
  eigenvalue $+20.7$ both ways) and a window of 50 sees it ($-2.3\times10^4$). The window has to exceed about
  $(1/\delta)\ln(\text{number of zeros})$. **Positivity between nearby leaves cannot decide the hypothesis; it
  needs the whole stack.** That is consistent with what is proved elsewhere for short supports (Connes–Consani).
- **Elsewhere (titles found, content from memory):** Faddeev–Pavlov and Lax–Phillips have the Lorentzian form:
  the zeros are resonances of the wave equation on the modular surface, and the hypothesis is a decay rate.
  Bost–Connes have the thermal form: a system with Hamiltonian $\ln N$, partition function $\zeta(\beta)$, and KMS
  states. Canon's version of each: §9's signed count already reads the zeros as tones in $\ln a$; and $\ln B$ is the
  ignition time.

### 14.4 For Jay to sort: eight places where canon's wording says two things
*None needs new mathematics. Each is a choice of wording or label that only Jay can make. Nothing has been changed.*

1. **Three different "spacetimes" share one set of words.** The matrix uses "timelike", "proper time", "Lorentz
   group", "Doppler" and "de Sitter temperature" for the reconstructed spacetime, which observers measure, and
   also for two bookkeeping spaces which nobody measures: the Möbius chart (cells 12.5, 34.1, 34.3) and the space
   of leaves (6.2, 35.1, 35.5, 25.3). Cell 34.3 labels its reading [OS]; R1's decision note in `STATUS.md` calls
   that space auxiliary. *To decide:* which label is right, and whether to add a fourth label, "auxiliary".
   (Detail: §4, item 1.)
2. **Two different temperatures share one letter.** Cells 9.6, 18.6 and 34.6 set a radiation bath's temperature,
   which exists only after the reconstruction, against the ladder's $T$, which is a curvature ratio in $E^4$, and
   25.3 has the same number under an [OS] label. *To decide:* say in each cell which $T$ it is. (§4, item 2.)
3. **Cell 1.2 is out of date.** It has "lapse $\cos\theta = \sqrt f$", §82's reading from before §83 repaired
   it. Cells 4.2 and 17.8 carry the repair (vacuum only; inside matter, times the focusing). *To do:* bring 1.2
   into line. (§4, item 3.)
4. **Bohm's velocity has no side label.** Cells 3.4, 6.4, 17.4, 18.4 and 35.4 use the guidance velocity and the
   action's time derivative. The body says these are [OS] (§59). The cells do not. *To do:* label them. Related:
   cells 11.4, 20.4 and 17.6 use process words ("localises", "viscous", "finite-time") on the Euclidean side,
   where W8 says there is no rate. (§4, items 4–5.)
5. **Cell 34.2: "Szekeres embeds as a radial graph".** `STATUS.md`'s plan-pointer correction says the sources give
   an embedding by swept spheres and that this phrase has no source. *To check:* whether the cell still carries
   the unsourced wording. (§4, "found on the way".)
6. **Cell 2.4: "crossings in one direction only".** True of the forward pole. Not true of every worldline: a
   worldline that turns back crosses in the other direction, and that is how an antiparticle appears before the
   reconstruction. *To decide:* state the cell's scope. (§8.5.)
7. **Is the particle the node or the bundle?** The largest of the eight. §42.3, Proposition 42.1 and Theorem 42.2
   tie the gravitational dent to where the particle is, place by place. Theorem 43.1 and §59's correction say the
   particle is the whole bundle, which would make the dent's source the density $m|\psi|^2$. Remark 34k.3, §36a
   and §84.1 side with the first. The first reading has consequences: gravity entangles two masses, a positive
   result would not show a graviton, one particle does not self-focus, and nothing collapses spontaneously.
   *To decide:* if the first reading is canon's, Theorem 43.1, §43.3, §59, W8's title, abstract and §§2–3, and
   cells 5.4, 11.4, 12.4, 20.4 and 28.4 need rewording. (§6.1.)
8. **§40.6 and §66.5 say "obstruction".** The same facts give a placement for the electroweak sector: an internal
   index is an index referred to a flat chiral half, and the intertwiner §66.5 asked for is §67.4's lifted Gauss
   map. *To decide:* whether to reword the two sections from "obstruction to an identification" to "placement,
   with the field strength inherited". (§13.1.)

9. *(added 15 November)* **Cell 22.8 and §54.8 call Weil's criterion a reflection positivity.** Weil's form has a
   difference kernel, $w(u - u')$; a reflection-positive form has a sum kernel, $S(u + u')$. They are the two sides
   of the turn, not the same form. *To decide:* whether to say "positivity of a state" there and keep "reflection
   positivity" for the sum form. (§17.0.)

*Came off the list:* "what law a newborn mode starts in" is answered by `test_222` P4 for the conformal Gaussian
sector (§13.7).

---

## 15. The Lee–Yang check (12–14 November)

*Jay: go straight to the Lee–Yang check. Three scripts: `x17` (10 gates), `x17b` (4), `x17c` (2). Three of my
registered claims were wrong and are left failing in the logs: `x17` C1, `x17b` C3b, `x17c` T1. Each is explained
in §15.5–§15.6. Everything else passed on its first run.*

### 15.1 What can be tested
- §14.3: on the Euclidean axis $\xi(\tfrac12 + k) = \int\Phi(u)e^{ku}du$ is a partition function with a field $k$
  coupled to the advance variable $u$, and the hypothesis is that its zeros are all at imaginary field.
- Schoenberg's theorem turns that into something computable from the Euclidean axis alone. Put
  $$\Lambda(u) = \frac1{2\pi}\int e^{iyu}\,\frac{\xi(\tfrac12)}{\xi(\tfrac12 + y)}\,dy .$$
  **The hypothesis holds iff $\Lambda$ is a Pólya frequency function**: every matrix $[\Lambda(x_i - y_j)]$ with both
  lists increasing has all its minors non-negative. (Gröchenig 2020, Theorem 4; abstract and statement read.)
- A finite matrix is strictly totally positive iff its minors on consecutive rows and columns are positive, so
  a grid can be tested completely. $\Lambda$ is a function on the advance, $u = \ln a$.
- Gröchenig remarks that even $\Lambda \ge 0$ is not known. So what follows is numerical evidence and a set of
  identifications. It is not a proof of anything about zeta.

### 15.2 The leaf is an exact Lee–Yang system (`x17` A) [M]
- Take an angle $\theta$ uniform on a full turn, $[-\pi, \pi]$. Its partition function in a field $k$ is
  $$E[e^{k\theta}] = \frac{\sinh\pi k}{\pi k} = \prod_n\Big(1 + \frac{k^2}{n^2}\Big).$$
  **Its zeros in imaginary field are the leaf's levels, $k = in$.** The leaf's own "hypothesis" is true, and the
  reason is that $B$ is self-adjoint.
- **The leaf's Schoenberg function is a $\mathrm{sech}^2$:** $\Lambda_{\rm leaf}(u) = \tfrac14\mathrm{sech}^2(u/2)$, with
  $u = \ln a$. It is strictly totally positive (11-point grid, every consecutive minor). It is the profile of
  canon's weight (§4a.2c is $\mathrm{sech}^2$ in $\ln(r/\ell)$), at half the argument.
- So the dictionary has an exact row: for the leaf, measure = the full turn, zeros = levels, Schoenberg function
  = the weight. For zeta: measure = $\Phi$ on the advance, zeros = $\gamma$, Schoenberg function = $\Lambda$.

### 15.3 The bridge relief is a sum over the leaf's levels (`x17` B, `x17b` B2) [M]
- Biane–Pitman–Yor's relief $R$ (§10) has $2\xi(s) = E[(\sqrt{2/\pi}R)^s]$. Its square is
  $$R^2 \overset{d}{=} \sum_n\frac{e_n + e_n'}{2n^2},$$
  two independent exponential clocks per level at rate $2n^2$ (moments of order 2, 4, 6 checked exactly). So
  $E[e^{-\lambda R^2}] = (\pi k/\sinh\pi k)^2$ at $k^2 = \lambda/2$: the leaf's product, squared.
- **In the additive variable $R^2$ the Lee–Yang property is a theorem**, and its zeros are the leaf's levels.
- **One clock per level is not enough.** With a single clock the same transform is
  $(2^{1-s} - 1)\,2\xi(s)/(1 - s)$ (checked at $s = 2, 4, 6$). It has extra zeros on $\mathrm{Re}\,s = 1$, off the
  critical line, and no reflection symmetry. Two clocks restore the symmetry and remove them.
  *Statement:* the two clocks are the forward and backward factors of §5's bridge. The reflection needs both.

### 15.4 The test on zeta (`x17` C2, D; `x17b` C2b) [M]
- $\Lambda$ was computed from $\xi$ on the real axis only (no zeros used) to about 130 digits.
- **$[\Lambda((i - j)h)]$ is strictly totally positive on 11-point grids of spacing 0.15, 0.4 and 1.2** (windows
  1.5, 4 and 12 in $\ln a$): every consecutive minor of every order up to 11 is positive. A negative one would
  have been a zero off the line.
- **Newman's necessary conditions hold:** the cumulants of the advance variable under $\Phi$ alternate in sign to
  order 16, and the sixth equals $2\cdot5!\sum\gamma^{-6}$ over the first hundred zeros.

### 15.5 How far the test can see (`x17` C3, `x17b` C3b, `x17c`) — two claims of mine wrong
- Counterfactual: replace the first two zero pairs by a quartet at their mean height, a distance $\delta$ off
  the line, and run the same test.
- **What happened.** $\delta = 5$: fails on windows 1.5 and 4. $\delta = 2$: fails on window 4, passes on 1.5.
  $\delta = 0.2$: passes on windows 1.5, 4 and 12. Every failure was at order 1: $\Lambda$ itself goes negative.
  No minor of order 2 to 11 saw the quartet before that.
- **`x17b` C3b was wrong.** I claimed window 12 would catch $\delta = 0.2$, putting the sign change at $\pi/2\delta$.
  The quartet's term is $Ce^{-\gamma u}\sin(\delta u)$ for small $\delta$, a sine, so the scale is $\pi/\delta$.
- **`x17c` T1 was wrong too**, in its tolerance: $\pi/\delta$ is the small-$\delta$ limit only. The exact first sign
  changes are $16.3$, $2.18$ and at most $0.59$ for $\delta = 0.2, 2, 5$. With the exact values, "a grid sees the
  quartet iff it reaches past the first sign change" matches all seven logged outcomes (`x17c` T2).
- **So:** to see a zero $\delta$ off the line the window in $\ln a$ must reach about $\pi/\delta$, and there
  $\Lambda \sim e^{-14u}$. For $\delta = 0.2$ that is a value near $10^{-100}$. This test cannot exclude a zero close
  to the line by computation, however many digits. Same conclusion as §14.3's window, by a different route:
  **the property lives on the whole stack, not between nearby leaves.**

### 15.6 The sum over zeros and an eighth of a turn (`x17` C1, `x17b` C1b) — one claim of mine wrong
- `x17` C1 claimed the residue sum over zeros reproduces $\Lambda$ at $u = 0.3$. It does not converge there.
- The coefficients $1/\Xi'(\gamma)$ grow like $e^{\pi\gamma/4}$ (measured slope 0.71 against $\pi/4 = 0.785$ between
  the fifth and eighth zeros). So the sum over zeros represents $\Lambda$ only for $|u| > \pi/4$, and matches to
  12 digits at $u = 2$ and 3.
- *Statement:* inside an eighth of a turn of the reflection leaf, $\Lambda$ is not a sum over zeros. Only the
  Euclidean-axis integral gives it there.

### 15.7 Where this leaves the hypothesis
- **What canon supplies, exactly:** the additive side. Levels, two clocks per level, the reflection: with these
  the relief is Lee–Yang in $R^2$, as a theorem, and its zeros are the levels.
- **What the hypothesis asks:** the same for $\ln R$. Additive in $n^2$ is proved; additive in $\ln n$ is the
  hypothesis. It is the same gap as §10's "windings add, ignitions subtract", now with both sides named.
- **What is missing** is a Lee–Yang theorem in a logarithmic variable. I know of none.
- **The next handle.** A Pólya frequency function of this kind is the exit law of a one-dimensional diffusion
  (clocks at rates $\gamma_j$; Krein's strings, from memory). So the hypothesis says: $\Lambda$ is the exit law of
  some diffusion in the advance variable. Canon has a one-dimensional Markov chain in the advance (§5.3). The
  test to run next is whether $\Lambda$ is an exit law of that chain for the signed count of §9. Not done.

---

## 16. Gemini's long draft, closing section checked (15 November)

*Jay attached `gemini_independent_route_full_paper_draft1.txt` (254 KB): some of it is not right, the best is at the
bottom, and it may hold a hint for the Riemann layer. **Read in full:** the closing section ("Verified Extensions,
Independent Convergent Routes, Scoped Open Leads"), Extensions II and III, and §1.4, §5.5, §8.2, §8.4, §9.2–9.3 of
the body. **Not read:** the rest of Instalments 1–3 and Extension I, beyond their headings. Two scripts: `x18`
(14 gates; first run 13 pass, one failed on my own slow series, repaired, claim unchanged) and `x19` (2 gates,
pass). Item numbers below are the draft's.*

### 16.1 Part I, "ready for the ledger"
| item | what it says | verdict |
|---|---|---|
| I.1 | off-shell gradient of $J$ on all of $\mathcal U$ | **Structure right.** The Chern–Simons step cancels $\delta\tilde K$ as stated, and the $\epsilon\epsilon$ contraction identity holds for Codazzi-type tensors (gated). The overall $-\tfrac18$ and the frame-variation formula are read, not gated. The corollary (conformally stationary iff contracted Codazzi) follows. |
| I.2 | support-function proof of $W_2^2 \ge 3W_1W_3$; Steiner invariants | **Holds, exactly.** $W_2 = 6\pi^2R_0$, $W_1 = \int(3h^2 - \lvert\nabla h\rvert^2)$, deficit $= 6\pi^2\sum(\ell(\ell+2)-3)\lVert h_\ell\rVert^2$ (gated on two zonal families). The form is §11's $n^2 - 4$. The quartic's invariants $I$, $J$ and the deficit are constants of the advance (gated). If Remark 34g.2 is as quoted, this closes it. |
| I.3 | $\tilde K(e^{2tf}\gamma) = \mathrm{Schouten} + \tfrac12g + t^2(\mathrm{adj}_\gamma L_f - \tfrac12\sigma_2(L_f)\gamma)$ | **Holds.** Checked with exact rationals at a generic 2-jet of $f$: orders $t^0$, $t^1$, $t^2$ all vanish identically. The most substantial item in the list. The closed form for $DF_\gamma(df\otimes df)$ follows from it. The Schur's-lemma reduction leans on a 2022 paper I have not read. |
| I.4 | $R \ge 0$ on $\det\mathbb M > 0$ forces the first Newton tensor definite | **Holds.** Elementary; no counterexample in $2\times10^5$ draws. |
| I.5 | Wallstrom's objection resolved | **Conditional.** The winding is automatic *if* the primitive object is a smooth real pair $(\psi_T, \psi_N)$. That is the assumption Wallstrom says the hydrodynamic variables lack. Canon's primitive is the worldline measure and its two factors (§5.3), so this needs a line showing the pair is primitive there. The core cancellation is standard and right. |
| I.6 | Callan–Harvey inflow and seam fermions | **A lead, not a result.** The boundary variation of a Chern–Simons form is standard. That it *requires* edge modes needs the frame rotations to be gauged with that term in the action, and the zero mode needs the mass to change sign across the seam. Neither is shown. |
| I.7 | $1/\sqrt{x^2+y^2+(z-ia)^2} = 1/(r - ia\cos\theta)$; double copy | **Identity holds** (gated). It is the Newman–Janis shift. Reading its $i$ as §46's quarter turn is a statement. |
| I.8 | flat rotation curve $\iff P = 0$ | **Arithmetic holds:** $P = \tfrac{4\pi G}{c^2}(\rho - \tfrac13\bar\rho)$. So a flat curve sits exactly on the seam $\det\mathbb M = 0$, given Remark 28.4's $P$ and $Q$ as quoted. The scope note on §39.6 against §90, and the Brill–Lindquist topology, read correctly. |

### 16.2 Part II, alternative routes
- II.1 ($\zeta_{TT}(0) = 10$ from $2\zeta(s-2) - 8\zeta(s) + 6$), II.3 (the $n = 3$, $p = 2$ lock: coefficient
  $(n-1)p[2 - (n-2)p]$) and II.4 ($W_1 = \int\sigma_2\,s\,dV$) are gated and hold. II.2 is arithmetic. II.5 is a list
  of statements, consistent with §8 and §13 here.

### 16.3 Part III and the extensions behind it
- **III.1, colour (Extension II).** Two things worth having.
  - *Why the triplet is internal.* A complex triad $\Theta$ has 18 components: metric 6, a two-form 3, and
    $U(3)$'s 9. Once the two-form is frozen, a unitary identification of a rank-3 bundle with the complexified
    tangent bundle is a choice of gauge and nothing more (E2.1 gated). So the only things the leaf fixes are the
    rank, $N_c = 3$, and $B - L$. That answers §14.2's open point, in a deflationary way: the bundle is internal
    because the soldering is pure gauge.
  - *The commuting problem.* §14.2 worried that the $U(2)$ and the $U(3)$ act on the same four directions. The
    draft's fibre is (vector of $E^4$) $\otimes$ (spinor of $E^4$), $4\times4 = 16$: colour on the vector factor, the
    electroweak group on the spinor factor. They commute because $E^4$ is used twice. That is consistent as
    algebra. It means two bundles modelled on $E^4$, and the Higgs is the vector of the second, not the first.
  - *One correction.* $\sin^2\theta_W = \tfrac38$ at the wall is the count's species-blindness (§13.5). The
    measured couplings run up to the wall give $0.48$ (`x15`). The draft's "runs cleanly to 0.231" needs the
    intermediate scale it mentions; with the Standard Model alone it does not.
  - The draft quotes $\alpha_s$ at the wall as $1/45$ in one place and $1/54$ in another. `x15` has $1/54.5$.
- **III.2, the Skyrme–Einstein identity (Extension III).** $\lvert\Lambda^2d\nu\rvert^2 = \lvert\mathrm{adj}K\rvert^2 = \lvert G\rvert^2$:
  the Skyrme term of the Gauss map is the squared Einstein tensor. The completed square and the bound
  $\mathcal E \ge 6\pi^2\sqrt{\kappa_2\kappa_4}\,\lvert B\rvert$, saturated only by the round leaf of radius
  $\sqrt{\kappa_4/\kappa_2}$, are gated. **This is §13.8 done properly; §13.8's "pattern, from memory" is upgraded.**
  - With canon's own two round-leaf coefficients, $\kappa_2 = 1/2\pi G$ and $\kappa_4 = 31/720\pi^2$, and the
    saturating radius is §12.9's balance point, $\sqrt{31G/360\pi}$.
  - Caution: off the round leaf canon's energy is the ladder's $\sigma_2$, not $\lvert K\rvert^2$. The two agree on round
    leaves only. So the bound is about a neighbouring functional.
  - The baryon part is the standard Skyrme model, hosted. "$e = 2\pi$ derived" is a known estimate with known
    caveats (other fourth-order terms come with it); it is 15% from the fitted value.
- **III.3, generations.** The Koide arithmetic is right (the $45^\circ$ cone, three $30^\circ$ windows, and the
  two mass ratios at $\delta = 2/9$, gated). $\delta = 2/9$ is Brannen's observation; nothing here derives it.
  The triality half is §14.2's: the three eights are not three copies once $B - L$ and the electroweak group
  act. **Standing unchanged: not found.**
- **III.4, III.5.** Fair leads, stated with their open step.

### 16.4 In the body, beyond what the draft itself purged
- **Generations from the three principal curvatures and three chambers (§8.4).** Fails canon's gates 1 and 2.
  The closing section drops it, correctly.
- **"Navier–Stokes regularity" (§8.6).** Two cutoffs that are not in the Navier–Stokes equations. Not a result
  about those equations.
- **"Absolute proton stability" (§8.2, §9.2).** The leptoquark bosons are absent because they are not put in.
  Nothing shows they cannot be.
- **The prediction list (§9.2)** still carries the purged rotation law ($\mu(x)$, $a_0 = cH_0/2\pi$) and the
  tensor suppression from the purged tilt argument.

### 16.5 The hint for the Riemann layer: the leaf has its own Lee–Yang polynomial (`x19`) [E4]
- I.2 says: $\mathrm{Vol}(\Omega + \delta B)$ is a binary quartic in the advance, the advance shifts it, and its
  invariants are constants of the advance.
- **So the stack has a polynomial in the advance whose zeros can be asked about.** For a round ball it is
  $(R + \delta)^4$: one fourfold zero, at the centre.
- **Alexandrov–Fenchel is Newton's inequalities for this polynomial**, the second-order shadow of real zeros,
  exactly as Turán's inequalities are for $\xi$. In two dimensions "real zeros" *is* the isoperimetric inequality.
- **Computed:** for convex zonal deformations ($\ell = 2, 3$, three sizes) the fourfold zero splits into two real
  zeros and a complex pair, linearly in the deformation. I registered this as an expectation and it held.
  **Only the round leaf has all four zeros real.** The zeros move by the shift alone under the advance.
- **What it says for §15.** Here is a small exact model, inside canon, of the Lee–Yang question in the advance
  variable. In it the Newton-type inequalities hold for every convex leaf, and real zeros hold only at the
  point of full symmetry. So the second-order positivity §11 found (the form with one positive direction) is
  not enough by itself, and the thing to look for on the zeta side is the analogue of roundness, not a stronger
  inequality. I do not know what that analogue is.
- *Corrected 3 December (Claude, cleanup item 7; `test_661` P5).* "Only the round leaf has all four zeros real"
  holds near the round leaf for the smooth zonal deformations computed above, not in general: the unit 4-cube's
  quartic $1 + 8\delta + 6\pi\delta^2 + \tfrac{16\pi}3\delta^3 + \tfrac{\pi^2}2\delta^4$ has four real zeros, and so has
  each of its parallel bodies ($C^{1,1}$). The round leaf's mark is the fourfold zero, the equality in every Newton
  inequality (derivation Remark 34g.6). §23.3's "$\Phi$ is the stack's round leaf", which is about the form's one
  positive direction, is the parallel that carries (derivation §69.4).

---

## 17. The Riemann layer through all eight fields (15 November, evening)

*Jay: keep looking, use the whole matrix, interlink; the answer is likely an amalgam of other people's "RH if X",
with X supplied by geometry in one of the eight fields. Method here: take the matrix's eight columns in turn; for
each, name the theorem of that field that is equivalent to the hypothesis or would imply it, say X in canon's
objects, and say what is missing. One script, `x20` (8 gates; first run 7 pass, one failed on my own slowly
converging series again, repaired, claim unchanged). The archive was read at its current head (derivation v4);
nothing in it was changed.*

### 17.0 What canon already has, and a credit I owe it
- Canon's §54 already states: $\xi'/\xi$ is the mean advance; **the hypothesis is a Lee–Yang statement** (§54.6);
  Lagarias's form; Weil's criterion with $\Theta$; that the positivity cannot act on theta directly; the de
  Bruijn–Newman reading; Alexandrov–Fenchel as the candidate (§54.8). The matrix marks four cells as the target:
  5.8, 7.8, 9.8, 23.8.
- **So §14.3's "the hypothesis is the Lee–Yang property" was canon's §54.6, not mine.** I had read it earlier in
  the session and lost it. What §14–§16 added to §54: the functional equation as levels against a Planck integral
  and Hermite's formula as row 8; the Schoenberg test computed, with its reach $\pi/\delta$; the leaf's own
  $\mathrm{sech}^2$; two clocks per level; the Steiner zeros.
- **One wording point for Jay (added to §14.4 as item 9).** Cell 22.8 and §54.8 call Weil's criterion a reflection
  positivity. Weil's form has a *difference* kernel, $w(u - u')$; an Osterwalder–Schrader form has a *sum* kernel,
  $S(u + u')$. §54.8's remark that one-sided $g$ suffices is true, but the kernel is still of difference type.
  This is the same distinction as §14.3's "for the zeros the advance is the real-time axis".

### 17.1 The eight fields
| field | who has "RH iff/if X" | X, in canon's objects | what canon supplies | what is missing |
|---|---|---|---|---|
| 1. $E^4$ geometry | Weil; Connes–Consani (scaling site); tropical Hodge theory (Amini–Piquerez) | a Hodge index theorem on "the stack paired with itself", for the graphs of the $\ln p$ advance | Alexandrov–Fenchel as a theorem (row 9); support functions (row 33); the form $4 - n^2$ | a surface of finite type carrying those graphs. New here: under the turn the form becomes $4 + p^2 > 0$ (`x20` G1); the Steiner zeros (§16.5) |
| 2. GR, horizons | Faddeev–Pavlov, Lax–Phillips; Sierra (Rindler) | the zeros are resonances, or boost energies, with one common decay rate | the plane of the advance (row 1); horizons (row 25); the wall (row 3) | canon's own scattering of a boost mode off the ignition leaves |
| 3. QFT | Hilbert–Pólya; Connes; Meyer; Bost–Connes | a positive inner product on "functions of the advance modulo wall counts" | reflection positivity (row 22); the wall count (§54.4) | that inner product. Meyer has the spectrum without it, unconditionally |
| 4. de Broglie–Bohm | Montgomery–Dyson (a consequence, not a criterion); Karlin–McGregor | the zeros' heights are nodes of non-crossing paths | nodes and the Jacobian (row 5); one-dimensional Markov chain in the advance | the identification (cells 5.8, 23.8) |
| 5. Liouville, log-gas | Pólya 1926; de Bruijn–Newman; Lagarias (Morse potential) | a self-adjoint Liouville-type operator on the advance whose spectrum is the zeros | the lift as Liouville's field (row 4); the wall | the potential. For Pólya's one-term kernel it is the Liouville wall (`x20` L1) |
| 6. thermodynamics | Lee–Yang; Newman; Lagarias; Balazard–Saias–Yor | the mean advance is a positive-real function of the tilt | $\xi'/\xi = \langle\ln a\rangle$ (§54.6) | a ferromagnetic representation of $\Phi$ |
| 7. Shannon, Fisher | Nyman–Beurling; Báez-Duarte; Burnol; Schoenberg–Gröchenig | the ignition sawtooth, wound, spans the continuum; equivalently its filter is minimum-phase | ignitions minus the continuum (row 8); sampling (§58.4); maximum entropy (§58.3) | that the sawtooth is the innovations filter of a process on the stack |
| 8. number theory | Weil; Li; Pólya–Jensen; Turán | the explicit formula's form is positive | every term of the formula (§54) | the positivity |

### 17.2 New links, gated (`x20`)
- **Field 7: the Nyman–Beurling criterion is about row 8.** With $x = \Lambda a$ the sawtooth $\{x\}$ is "the continuum
  minus the ignitions", its dilates are windings, and its Mellin transform is $-\zeta(s)/s$. The hypothesis holds
  iff the wound sawtooths span the indicator of the first leaf interval.
  - **The criterion's constant is canon's mean advance.** The squared distance behaves as $C/\ln N$ with
    $C = 2 + \gamma - \ln4\pi = 0.04619 = 2\,\xi'/\xi(1)$: twice §54.6's mean advance at tilt 1, which is the zeros'
    Schwinger function $\sum2/(k^2 + \gamma^2)$ at $k = \tfrac12$, the distance from the line to where the free
    positivity ends.
  - **Computed:** $d_N^2\ln N = 0.0547,\ 0.0494,\ 0.0470,\ 0.0466$ at $N = 10, 30, 60, 120$, against $0.0462$. The
    error in rebuilding the continuum from $N$ windings falls as one over the advance, $1/\ln N$, with canon's
    constant. *(Later, §18.6: at $N = 400$ and $1200$ the product is $0.04618$ and $0.04526$. It passes through
    the constant; "heading for" was an overreading.)* (The autocorrelation formula used is quoted from memory and checked against direct integration.)
- **Field 5: Pólya's theorem is a Hilbert–Pólya theorem.** The zeros in $\omega$ of $K_{i\omega}(x)$ are the spectrum
  of $-\partial_u^2 + e^{2u}$ on $[\ln x, \infty)$ with a hard wall: a self-adjoint operator in the advance variable,
  Liouville's wall on one side and canon's wall on the other (first three eigenvalues to four digits). Pólya's
  "false zeta" has real zeros for that reason.
- **Field 2: what a zero's mode is.** Around the full turn $z^\rho$ picks up $-e^{-2\pi\gamma}$: a sign from the
  half-density and the Boltzmann factor of energy $\gamma$ at $\beta = 2\pi$. A level's mode $z^n$ returns to
  itself. So levels are the exponents that are single-valued around the turn, and zeros are boost modes.
- **Field 3: canon's total two-leaf correlator** is $1/8\sinh^2(\tau/2)$, the two-point function of a
  dimension-one field on the cylinder (§12.9's state–operator reading again).
- **Field 1:** the Alexandrov–Fenchel form is $4 - n^2$ on the sphere's levels (one positive, one null, the rest
  negative) and $4 + p^2$ on the hyperboloid's. The Hodge-index signature on the leaf is plain positivity on the
  turned leaf.

### 17.3 Three structural statements
- **Zeta's two kinds of zero are the turn's two kinds of exponent** (`x20b` W5, `x20` H1). In §14.3's formula
  the factor $\sin(\pi s/2)$ vanishes exactly where the half turn $e^{i\pi s}$ is trivial: the even exponents.
  Those are the trivial zeros, and they are the exponents of modes that return to themselves, as the levels'
  modes do. The other zeros are turning rates: their modes come back multiplied by $-e^{-2\pi\gamma}$. The
  hypothesis says the second kind is as clean as the first. *(My first draft of this bullet said the trivial
  zeros "are the leaf's levels, real because $B$ is self-adjoint". That was more than I had checked: the Gamma
  factor's poles come from the heat trace at small time, not from $B$'s eigenvalues. Withdrawn.)*
- **On the leaf, Weil's shape is manifest.** $\pi k/\sinh\pi k = \lvert\Gamma(1 + ik)\rvert^2$. So §15.2's
  $\mathrm{sech}^2$ is a profile convolved with its own reflection, $g * \Theta g$, with $g(u) = e^{u - e^u}$ the
  law of $\ln e$ for one exponential clock: $\tfrac14\mathrm{sech}^2(u/2)$ is the law of $\ln(e/e')$, and level by
  level it is one pair of clocks at rate $n$ (`x20b` W1, W2, W4). The one-clock factor $\Gamma(1 + k)$ has no
  zeros. *(My first draft called $g$ one-sided and the factor minimum-phase. $g$ has mass $1 - 1/e$ on $u < 0$
  (`x20b` W3), so it is not causal in the advance. Zero-free is what holds.)*
- **Fields 2 and 7 are one statement** (Beurling–Lax; from memory). The wound sawtooths span a subspace that the
  stretch maps into itself. Its complement carries the stretch compressed, and that compressed semigroup's
  spectrum is exactly the zeros to the right of the line, each with decay rate $\mathrm{Re}\,\rho - \tfrac12$.
  So "the sawtooths are complete" (field 7) and "there are no resonances" (field 2, Lax–Phillips) are the same
  sentence. In canon's words: an off-line zero is a mode of the advance that no wall count sees and that
  stretches as well as turns. Zeros on the line are not spectrum there; they set the $1/\ln N$ rate (§17.2).
- **Sum kernels and difference kernels have different classical theorems.** A positive sum (Hankel) form gives
  orthogonal polynomials with real zeros: a self-adjoint Jacobi matrix. A positive difference (Toeplitz) form
  gives zeros inside a disc. Total positivity comes from non-crossing paths (Karlin–McGregor), which is Pauli
  exclusion: cells 5.8 and 23.8. Canon's own positivity is of the first kind.

### 17.4 Four amalgams, each with its missing lemma
- **A. Fields 6 and 7 (innovations).** Others: the hypothesis holds iff $\zeta(s)/s$ has no inner factor
  (Beurling; Nyman; Báez-Duarte). Geometry would supply: a Markov process on the stack whose forward innovations
  filter is the ignition sawtooth. For the leaf's own process this is true (§17.3). *Missing lemma:* the
  sawtooth is a canonical kernel in Lévy's sense for the walled stack.
- **B. Fields 4 and 5 (non-crossing).** Others: the hypothesis holds iff $\Lambda$'s translates are totally
  positive (Schoenberg; Gröchenig), equivalently convolution with $\Lambda$ never creates a node. Geometry would
  supply: $\Lambda$ as a transition or resolvent kernel of non-crossing nodes. *Missing lemma:* that
  identification. §15 found it true to order 11 and not decidable by computation.
- **C. Fields 1 and 8 (Hodge index).** Canon's stated target. *Missing:* the surface.
- **D. Fields 2, 3 and 5 (a boost generator with walls).** Others: Pólya (one term, proved); Lagarias (Morse
  potential); Sierra (a massless fermion in Rindler space with delta potentials on the square-free integers, the boundary
  condition tuned by hand to zeta's phase; abstract read). Geometry would supply the potentials' places: the
  ignition leaves, $\Lambda a = n$. By the Beurling–Lax bullet, D and A are one amalgam seen from two fields. *Missing lemma:* what an ignition does to a boost mode, computed from the walled measure.
- **My judgement.** A and D (one amalgam, by §17.3) are the two in which every object is already canon's and the missing lemma is a
  computation inside canon, not a new theory. C needs a new space. B is a restatement until the kernel is
  identified. None is closed.

---

## 18. The lemma: what an ignition does to a boost mode (15 November, night)

*Jay: give the lemma a go; is there a classical theorem about discontinuous functions and the sawtooth; and a
screenshot of the introduction to Sierra's review (arXiv:1601.01797, pp. 2–3). Scripts `x21` (15 gates) and
`x21b` (3 gates). `x21` first run: 10 pass; S2, S3 and P2 failed on my tolerances (repaired, claims unchanged,
first-run log kept); **T1 and T2 were wrong claims and stay failing**. `x21b` re-posed them: U1 also failed, U2
and U3 pass. Nothing in the archive was changed.*

### 18.1 The model, and what is canon's in it
- $u = \ln(\Lambda a)$. A boost mode is a wave $e^{\pm iEu}$ along the advance. Canon's §54.3 gives ignition $n$
  the step $\ln n$ and the half-density amplitude $1/\sqrt n$.
- **The model (mine, registered as a model):** each ignition is a lossless beam splitter that reflects the
  newborn level's equal share of the count, $\lvert r_n\rvert^2 = 1/n$. That is §54.3's amplitude, read as a
  reflection amplitude. Nothing is tuned.

### 18.2 What came out (`x21` S) [the chain is OS side: it has waves]
- **Equal shares give the half-density exactly.** The intensity transmitted past ignitions $2..N$ is exactly
  $1/N$: one over the count. With multiplicity $n^2$ it is exactly $1/\sum k^2$, about $3/N^3$: one over the
  leaf's volume. So the weight that puts everything on the critical line is "each newborn level takes an equal
  share". And $n = 1$ reflects everything: the first leaf is a perfect mirror.
- **The whole chain is one line:** $a_n = a_{n-1} - n^{-s}\,\overline{a_{n-1}}$, with $s = \tfrac12 + 2iE$.
- **Its smooth part is the Liouville–Morse wall.** Replacing the ignitions by their continuum gives a Dirac
  particle in the advance with mass $e^{u/2}$; squared, the potentials are $e^u \mp \tfrac12e^{u/2}$, and the
  solutions are $K_{\frac12 + 2iE}(2e^{u/2})$. This is Pólya's and Lagarias's kind of operator (§17.2), now
  derived from the mirrors instead of assumed. **Field 5 is field 2's continuum.**
- **Its first-order term is zeta,** with canon's counterterm: $\sum_{n\le N}n^{-s} - N^{1-s}/(1-s) - N^{-s}/2$
  ($4\times10^{-8}$ at the first zero). Sierra's model is this limit: mirrors made transparent, and one
  parameter tuned per zero. His own introduction says he has no single Hamiltonian for all the zeros.
- **At full strength the chain is not zeta.** Its spectrum is discrete, real (the chain is lossless) and
  stable, but wrong: nine levels below $E = 8$ ($2.498, 3.420, 4.188, 4.751, 5.266, 5.924, 6.616, 7.303,
  7.977$), where zeta's first zero would sit alone at $7.07$. The smooth wall alone gives nine as well
  ($2.396, \dots, 7.961$); the ignitions move each level by up to $0.27$.

### 18.3 The shape of the miss
- **Ignitions sample; they do not scatter.** Mirrors in series scatter many times, and every order mixes all
  the integers. Zeta is the first order only, exactly. The count map $f \mapsto \sum_n f(n/X)$ is linear: it
  is a measurement. So the scattering reading of amalgam D is closed at full strength, and the sampling
  reading (field 7) stands.
- **Series against parallel** (analysis, not gated). To first order the chain's level shifts follow $\zeta$, a
  sum over all integers. The zeros' follow $\ln\zeta$, a sum over prime powers with weight $1/(k\,p^{k/2})$,
  which is §54.3's $\Lambda(n)/(\ln n\sqrt n)$. The Euler product is one independent cavity per prime (round
  trip $\ln p$, amplitude $p^{-1/2}$), multiplied together, not placed in a row.
- **Canon has the parallel object:** the ignition advance $\ln B$. Its spectrum is $\ln n$, additive over the
  primes, and $\mathrm{Tr}\,e^{-s\ln B} = \zeta(s)$. One oscillator per prime with step $\ln p$ (Bost–Connes;
  the "primon gas"; from memory). The zeros are then zeros of a partition function in complex inverse
  temperature, which is §54.6's Lee–Yang statement reached from field 2.
- **The right wall for zeta is canon's heat trace, not the equal-share wall** (not gated). The Riemann–Siegel
  formula uses ignitions only up to $\pi n^2 = E/2$: the level at which §54.4's heat-trace exponent equals the
  one-way energy. My chain's wall sits at $n = E^2$.

### 18.4 The sawtooth's classical theorems (`x21` R, `x21b` U2)
- **Riemann, 1854** (the paper on trigonometric series). $\sum_n ((nx))/n^2$, built from the sawtooth, jumps
  by $-\pi^2/8q^2$ at every $p/2q$: discontinuous on a dense set, and still integrable (checked at
  $\tfrac12, \tfrac14, \tfrac16$). The same paper proves that a trigonometric series with coefficients tending
  to zero is the second symmetric derivative of a continuous function. That is probably what Jay remembered.
  Its modern form: every distribution is locally a derivative of a continuous function (Schwartz).
- **Davenport, 1937:** $\sum_n \mu(n)\{nx\}/n = -\sin(2\pi x)/\pi$. The Möbius-weighted wound sawtooths sum to
  one pure sine ($-0.30276$ against $-0.30273$ at $x = 0.3$, $10^6$ terms).
- **Unwinding the count:** $\sum_{n\le x}\mu(n)\lfloor x/n\rfloor = 1$ for every $x \ge 1$ (exact to 2000). The
  wall count, unwound with Möbius signs, is the single first ignition. This is the identity behind the
  Nyman–Beurling criterion.
- **The optimal weights are Möbius's** (`x21b` U2). At $N = 120$ the best weights have the sign of $-\mu(n)$ at
  every squarefree $n \le 15$, and are near zero at $4, 8, 9, 12, 16$ ($0.083, 0.002, 0.013, -0.085, -0.005$).
  Squarefree is "no prime used twice", and $\mu = (-1)^{\#\text{primes}}$: exclusion on the prime oscillators
  (rows 5 and 23). Sierra puts his potentials on the squarefree integers by hand.

### 18.5 Jay's screenshot (`x21` P)
- **Eq. (2.2)'s $7/8$ needs no semiclassics.** The smooth count is the phase of canon's Gamma factor (§54.4's
  heat trace). $7/8 = 1 - 1/8$, and the $1/8$ is that phase's constant, $-\pi/8$, which comes from the
  $\tfrac14$ in $\Gamma(\tfrac14 + iE/2)$: half the half-density. ($0.875003$ at $E = 2000$.)
- **Planck minus Rayleigh–Jeans.** On the critical strip $\zeta(s) = 2\sin(\pi s/2)\int_0^\infty\omega^{-s}
  \big[\tfrac1{e^{2\pi\omega}-1} - \tfrac1{2\pi\omega}\big]d\omega$ (12 digits at $\tfrac12 + 3i$). This is
  §14.3's formula with the continuum subtracted, valid where the zeros are. A zero is a scale-frequency
  missing from the quantum part of the turn's thermal spectrum. [OS]
- **"An array of mirrors at the logarithms of the primes"** is the parallel picture of §18.3.

### 18.6 What I got wrong this pass
- **T1 and U1.** I predicted the Gram–Schmidt shares would separate squarefree from non-squarefree, then primes
  from composites. Neither does (medians $3.1\times10^{-3}$ against $2.1\times10^{-3}$; $2.2\times10^{-3}$
  against $3.0\times10^{-3}$). The arithmetic shows in the weights (§18.4), not in the shares.
- **T2.** The Möbius weights with a ramp linear in the advance (Bettin–Conrey–Farmer, from memory) are not near
  the optimum at these sizes: $d^2\ln N = 0.785, 0.640, 0.545$ at $N = 120, 400, 1200$, falling slowly.
- **§17.2's "heading for 0.0462" overread four numbers.** The optimum's $d_N^2\ln N$ is $0.04618$ at $N = 400$
  and $0.04526$ at $N = 1200$: it passes through the constant. Burnol's bound is on the limit, so this is not
  a contradiction, but I do not know how the product approaches its limit.

---

## 19. The lift, the two clocks, and the positivity as "one time direction" (15 November, late night)

*Jay: the working order is mass → lift → OS → leaf, and that is where the Euclidean side's additivity becomes
the Lorentzian side's multiplicativity; landing on what physical models had to assume is not trivial; and a
note from Gemini proposing to take the OS inner product of the wall-deficit states. Script `x22` (7 gates, all
pass on the first run). Nothing in the archive was changed.*

### 19.0 Two things Jay was right about
- **I was not working in canon's order.** §17–§18 used the Euclidean $L^2$ norm of the sawtooth and a row of
  mirrors. Canon's own sentence (§44) is that the hypothesis is about **the lift's response**, and §54.7 says
  $s$ is the field conjugate to the lift, "the clock rate after OS". This section starts there.
- **"Landing" is not nothing.** What Sierra, Pólya, Lagarias and Berry–Keating each put in by hand (the
  half-density amplitude, the wall, the Planck factor at $2\pi$, the $7/8$) came out of the stack untuned. That
  is a fact about the framework's reach. It is separate from the one step that is open.

### 19.1 Is it only the positivity? Yes
Every term of the explicit formula has a home on the stack (§54.9, and `x22` E0 below confirms the constants to
$10^{-64}$). One statement is open: that Weil's form is non-negative. §44 and §54.8 already say this.

### 19.2 Gemini's note (`x22` A, B)
- **Right: the quarter turn of "ignitions minus continuum" is exact.** It is the Abel–Plana formula:
  $\sum_{n\ge0}f(n) - \int_0^\infty f - \tfrac12f(0) = i\int_0^\infty\frac{f(it) - f(-it)}{e^{2\pi t} - 1}dt$.
  The sawtooth side is on the radius; the Planck side is on the two quarter-turned axes, at the full turn's
  temperature. §14.3's Hermite formula is the case $f = (x+1)^{-s}$. (Checked for two functions.)
- **Right: the wall and the advance shift are a conjugate pair.** A cut in $a$ and a shift in $\ln a$ are
  position and momentum for the dilation generator.
- **Not right: two generators are run together.** $B = \sqrt{D_0}$ has eigenvalues $n$ and gives $e^{-itn}$.
  The phases $n^{-it}$ belong to $\ln B$. They are different clocks (§19.3).
- **The proposed test cannot decide anything.** In the advance clock the OS inner product evaluates a function
  at the levels: for the wall deficit $\{x/k\}$ it gives $F_k(n) = \frac{1}{k(n-1)} - \frac{\zeta(n)}{n}k^{-n}$,
  with $\zeta$ at integer arguments. The Gram matrix $\sum_nF_j(n)F_k(n)/2n$ is positive by construction, and
  stays positive with $\zeta(n)$ replaced by $1$ or by $-3$. Winding by $k$ acts as $k^{-n}$: a contraction,
  not a phase. This Hilbert space holds the levels, not the zeros.

### 19.3 Two clocks (analysis; the pieces are canon's)
| | clock I | clock II |
|---|---|---|
| Euclidean time | the advance, $u = \ln a$ | the tilt, $\mathrm{Re}\,s - \tfrac12$ |
| generator | $B$, levels $n$ | $\ln B$, steps $\ln n$, additive over primes |
| real time after OS | the turn angle, period $2\pi$ | $\mathrm{Im}\,s$ |
| what composes | harmonics do not | steps add; on the real-time side $n^{-it}$ multiply |
| reflection | inversion through the reflection leaf | $s \leftrightarrow 1 - s$ (the same map, Prop. 44.1) |
| time-zero slice | the reflection leaf | **the critical line** |
| what it sees | the levels (and the trivial zeros) | the lift's response, $-\zeta'/\zeta$ |
- **Jay's sentence is clock II.** Lifts add ($\ln n$); after the turn they are unitary phases that multiply
  ($n^{-it}$). Proposition 44.3 already says "the steps compose while the harmonics do not".
- In clock II the free positivity ($\Lambda(n) \ge 0$) is reflection positivity of the lift's response, and it
  holds only at separations beyond the pole at $s = 1$ (§54.8's "only reaches $\mathrm{Re}\,s = 1$").

### 19.4 The positivity as a signature (`x22` E0, L1, L2) [M for the form; the reading is a statement]
- **The explicit formula, derived** (so the constants are mine to answer for). With $H(s) = \int g(v)
  e^{(s-\frac12)v}dv$, $g$ even, integrate $H\,\xi'/\xi$ round the strip and use the reflection:
  $$\sum_\gamma h(\gamma) = h(\tfrac i2) + h(-\tfrac i2) - g(0)\ln\pi + \frac1{2\pi}\int h(r)\,\mathrm{Re}\,\psi(\tfrac14 + \tfrac{ir}2)\,dr - 2\sum_n\frac{\Lambda(n)}{\sqrt n}g(\ln n).$$
  The first two terms are the pole (the continuum); the next two are the heat trace's Gamma factor; the last is
  the ignitions.
- **Weil's criterion in Hodge-index form.** Take lift profiles $f_j(v)$. Let $P$ be the form built from the
  ignitions and the heat trace **alone**, and $d_1, d_2$ the profiles' pairings with the two real exponentials
  $e^{\pm v/2}$ (the pole). Then $W = (d_1d_2^T + d_2d_1^T) - P$, and $W \ge 0$ is the same statement as:
  **the form $I$ on (two null rays) $\oplus$ (lift profiles) has exactly one positive direction.** This is
  Castelnuovo–Severi's inequality, the shape of Weil's proof for curves (from memory).
- **Computed without using the zeros.** Nine Gaussian profiles of width $0.15$ at lifts $0, 0.375, \dots, 3$;
  ignitions to $n = 2000$; 80 digits.
  - The geometric side equals pole minus zeros to $1.3\times10^{-64}$ (30 zeros; this only checks constants).
  - **The $11\times11$ form has exactly one positive eigenvalue,** $5.04$. The others run from $-2.48$ to
    $-5\times10^{-12}$.
  - Weil's form on the nine profiles: eigenvalues from $0.0152$ down to $1.6\times10^{-11}$. *(Withdrawn 16 November,
    §23.6: I called this "no slack, measured". The number is set by the family of profiles, not by zeta.)*
- **The counterfactual canon itself names** (Proposition 44.3's condition). Move the ignitions from
  $\Lambda a = n$ to the wall's spectrum $\sqrt{n^2 - 1}$, same weights: **six positive directions**, and the
  Weil-type form goes negative by $0.09$, about $10^{10}$ times the true margin. The signature holds for the
  conformal spectrum and not for the shifted one.
- **The reading.** The leaf's own Alexandrov–Fenchel form is $4 - n^2$ (`x20` G1): one positive direction, the
  uniform lift; translations null; every shape mode negative. That is a Lorentzian signature on the space of
  lifts, with the advance as the time-like direction (the conformal mode's opposite sign in the DeWitt metric;
  from memory). Weil's criterion asks for the same signature on the stack's form: **the hypothesis says the
  ignition-plus-heat-trace form on lifts has one time direction, the advance.** "Euclid to Lorentz" in a
  second sense, and it is canon's cell 9.8 said in one line.

### 19.5 What is still missing, exactly
- **The identification.** Show that $P$ is one of the KS measure's own forms: the second variation of the
  stack's measure under a lift profile, or a mixed volume. Then Alexandrov–Fenchel gives the signature as a
  theorem. §44's "positivity applied to the graph of the $\ln p$ advance" is this.
- **One structural match** (not gated; the standard series for $\psi$). In the lift variable the heat-trace
  part of $P$ is $\sum_{m\ge0}e^{-(2m+\frac12)\lvert v\rvert}$, regularised at $v = 0$: a sum of two-leaf
  correlators over the even levels with the half-density. So that part is already of canon's two-leaf kind.
  The ignition part is the positive comb $\Lambda(n)/\sqrt n$ at $\pm\ln n$.
- **The next computation:** the second variation of canon's walled measure under a lift profile $f(v)$ along
  the stack, compared term by term with $P$.

---

## 20. Lift and corrugation together (15 November, late night)

*Jay: the second variation of the walled measure would be corrugations too; does mass induce corrugations as
well as lift, given spin and the chiral halves; do the measure with both, and use the Fisher, Madelung and Bohm
rows, which measure the same thing. Script `x23` (7 gates; first run 6 pass, H2 failed on my evaluation of a
geometric series, repaired, claim unchanged). Nothing in the archive was changed.*

### 20.1 One field, two orders (`x23` C1) [E4]
- Codimension one gives one function: the normal displacement $h$. For $r = a(1 + h)$ the induced metric is
  $a^2[(1+h)^2\gamma + dh\otimes dh]$.
- **First order is the lift:** a conformal factor. **Second order is $dh\otimes dh$:** the stretch, which is the
  corrugation (§34ca's "coarse-grained stretch of one corrugation field").
- The volume element is $1 + 3h + 3h^2 + \tfrac12\lvert\nabla h\rvert^2$. At fixed enclosed four-volume its second
  variation is $\tfrac12(\lvert\nabla h\rvert^2 - 3h^2)$: the dent operator $B^2 - 4$.
- **So Jay's reading is right: the second variation under a lift is the corrugation term.** They are not two
  calculations.

### 20.2 What mass induces [the first two lines are canon's and GR's; the count is `x23` C2]
- **At rest:** the lift at first order, by the dent law $\zeta_\ell = 4\pi Ga^2\delta\rho_\ell/(\lambda_\ell - 3)$.
  The stretch $d\zeta\otimes d\zeta$ follows at second order, quadratic in the dent's slope. (Follows from
  §20.1; its transverse part is not separately gated here.)
- **Spinning or moving:** the vector sector at first order, the gravitomagnetic one, split between the two
  chiral halves.
- **The count.** Level $n$ carries $n^2 - s^2$ helicity-$s$ modes of each chirality: the representation
  $\big(\tfrac{n-1+s}2, \tfrac{n-1-s}2\big)$ and its mirror. That number is the eigenvalue of $D_0 - s^2$ on the
  level: $D_0$ for the scalar, $-\Delta$ for the vector, **the dent operator for the tensor.** Canon's "levels
  $n^2$, degeneracy $n^2$" is the case $s = 0$.
- **Only the scalar ladder keeps the primes** (`x23` C3). $n^2$ is multiplicative; $n^2 - 1$ and $n^2 - 4$ are
  not (first failures at $2\times3$ and $3\times4$). A spin ladder's own mode count has no Euler product. With
  §19.4's counterfactual (the shifted spectrum breaks the signature), this says: the prime structure sits on
  the one displacement field with the conformal spectrum, and spin content rides on it at second order.

### 20.3 Where the second variation sits in §19's form (`x23` H) [M]
- **The heat-trace part is a pair term.** By Gauss's formula for $\psi$, the Gamma-factor part of the form is
  $$2\int_0^\infty\Big[g(v)\,K(v) - g(0)\frac{e^{-2v}}{2v}\Big]dv,\qquad K(v) = \frac{e^{-v/2}}{1 - e^{-2v}} = e^{-v/2}\sum_{\ell\ge0}\big(e^{-\ell v}\big)^2$$
  (18 digits against the digamma integral at two separations).
- **$e^{-\ell v}$ is canon's angular transfer** $e^{-u(B-1)}$ (row 22, the four-ball's Poisson kernel). So
  $K$ is the half-density times the trace of the transfer **squared**, one term per level: two quanta of the
  one field carried between the two leaves. That is the second-variation term of §20.1.
- **A second reading gives the same series:** the transfer's trace over the modes even under the half turn,
  $\tfrac12\sum_\ell(1 + (-1)^\ell)e^{-\ell v}$. The half turn is canon's reflection. The function cannot tell
  the two readings apart.
- **So the whole form is one line:**
  $$p(v) = e^{-\lvert v\rvert/2}\Big[\sum_{\ell\ge0}e^{-2\ell\lvert v\rvert} + \sum_n\Lambda(n)\,\delta(\lvert v\rvert - \ln n)\Big],$$
  pairs plus ignitions, both positive, both with the same half-density; Weil's form is the pole's form minus
  this. (The local factors are the classical ones; the reading of the first as canon's squared transfer is
  what is added here.)
- **Where the sign comes from.** The pair kernel blows up as $1/2\lvert v\rvert$ at zero separation, and the
  subtraction there makes the form negative at high turning rates (it grows as $-\ln\lvert E\rvert$). The
  positivity is in how that subtraction and the comb balance against the pole.

### 20.4 Fisher and Bohm (`x23` F) [M]
- **The second variation of a measure is its Fisher metric, and that is positive for free.** For the tilt
  family along the advance it is $(\ln\xi)'' = \mathrm{Var}(u)$: $0.0462, 0.0414, 0.0206, 0.0114$ at tilts
  $k = 0, 5, 20, 40$. It stays positive past $k = \gamma_1$, where the first zero's own term is negative. This is
  §54.8's free positivity in Fisher's words: real tilts only.
- **On the turned axis the same positivity is Laguerre's inequality,** $\Xi'^2 - \Xi\Xi'' > 0$. In the Bohm
  row: the osmotic velocity $\Xi'/\Xi$ falls between nodes. It holds on $0 \le E \le 60$. It is necessary for
  the hypothesis and not sufficient.
- **So the Fisher row gives the free positivity and one necessary condition.** It does not close the step.

### 20.5 Where this leaves the open step
- Three pieces of the form now have canon objects: the pole is the continuum, the comb is the ignitions, the
  heat-trace part is the squared angular transfer (the second variation).
- **Still missing:** a derivation of this one-line kernel from the walled measure as a whole, so that its
  signature is the measure's own. The candidates in canon are Alexandrov–Fenchel (§34g) and the Fisher metric
  of the support area, $(B^2 - 4)^2/a^2$ (row 33.7), which is the dent operator squared.
- **Next computation:** the walled measure's second variation under a lift profile $f(v)$, done as a one-loop
  term of the one field $h$ between two leaves, with the wall's ignitions included, and compared with $p(v)$.

---

## 21. The measure's second variation under a lift (15 November, night)

*Jay: draft the note and put it in the folder (done: `NOTE_DRAFT_one_positivity_many_readings.md`), then do the
measure's second variation under a lift. Script `x24` (4 gates, all pass on the first run). Nothing in the
archive was changed.*

### 21.1 What "second variation under a lift" is in canon's terms
§54.6: $\xi$ is a sum over leaves weighted by $a^s$; $\ln\xi$ is that tilt family's free energy; the tilt $s$ is
the field conjugate to the lift. So the measure's second variation under a lift is $(\ln\xi)''$: the Fisher
metric of §20.4. The calculation is to write it as a transform along the advance and read the kernel.

### 21.2 The result (`x24` V1, V2) [M]
- Write $\xi(s) = (s-1)\,\pi^{-s/2}\,\Gamma(\tfrac s2 + 1)\,\zeta(s)$ and, on $v > 0$,
  $$\mu(dv) = \frac{dv}{e^{2v} - 1} + \sum_n\Lambda(n)\,\delta(v - \ln n)\qquad\text{(pairs + ignitions).}$$
- **The second variation is the transform of $v\,\mu$, minus the continuum:**
  $$(\ln\xi)''(s) = -\frac1{(s-1)^2} + \int_0^\infty v\,e^{-sv}\,\mu(dv).$$
  At tilt $k = 5$: $-0.04938$ (continuum) $+\,0.07633$ (pairs) $+\,0.01446$ (ignitions) $= 0.04141$, which is the
  Fisher value of §20.4, to 14 digits. Same at $k = 20$.
- **So the kernel of §19–§20 is derived from the measure, in this sense:** $\mu(dv)/v$ is the Lévy measure of
  the lift. Pairs plus ignitions make the lift an infinitely divisible quantity with a positive Lévy measure;
  the continuum enters with the opposite sign ($-e^v\,dv/v$). That is row 8, "ignitions minus the continuum",
  as a statement about cumulants. Positive Lévy measure is why nothing vanishes to the right of $s = 1$; it is
  §54.8's free positivity again, and it stops at the continuum's pole.
- **A tidying of §20.3.** There the pair series started at $\ell = 0$. The factor $s$ in $\xi$ absorbs that
  term ($s\,\Gamma(\tfrac s2) = 2\Gamma(\tfrac s2 + 1)$), leaving $\sum_{m\ge1}e^{-2mv} = 1/(e^{2v} - 1)$. Both
  forms are right; this one needs no shift of the level.

### 21.3 The pair kernel is canon's two-leaf formula at level one (`x24` V3) [M; the reading is a statement]
- §78.3: two leaves at separation $u$ share information $I(u) = -\tfrac12\sum n^2\ln(1 - e^{-2nu})$, and
  $-I' = \langle H\rangle_{2u}$, the oscillators' Bose energy at inverse temperature $2u$.
- **At $n = 1$, multiplicity one, $-I_1'(v) = 1/(e^{2v} - 1)$: the pair kernel exactly.** Level one is the
  uniform mode, the lift itself. So the heat-trace part of the explicit formula is the lift's own oscillator
  seen from two leaves. This is "second variation and lift together".
- *Caution, withdrawn 16 November (§23.1).* Canon's §80.1 carries the formula over every level, and §86.3
  writes the $n = 1$ term out. Level one is canon's.

### 21.4 Integrated, the pair term is the offset between canon's two operators (`x24` V4) [M]
$$-I_1(\ln x) = \tfrac12\ln(1 - x^{-2}) = \ln\sqrt{x^2 - 1} - \ln x = \tfrac12\ln\frac{B^2 - 1}{B^2}\Big|_{B = x} = -\sum_{k\ge1}\frac{x^{-2k}}{2k}.$$
- The last sum is the trivial zeros' term of the explicit formula for the prime count (classical).
- The middle is **Proposition 44.3's offset**: the wall's step $\ln\sqrt{n^2 - 1}$ minus the conformal step
  $\ln n$. Canon lists it there as a defect of the wall's spectrum.
- **So it is not a defect of the count; it is the count's third term.** The conformal levels carry the primes;
  the curvature shift (the $-1$ in $-\Delta = D_0 - 1$, which §54.5 says "makes $G$") carries the trivial zeros.
  §54.5's two operators are both in the one formula.
- This also reads §19.4's counterfactual: moving the ignitions to the wall's spectrum applies the shift to
  the comb, where it does not belong, and the signature breaks.

### 21.5 Where this leaves the open step
- Every piece of the kernel is now a canon object with a derivation from the tilt family: continuum (row 8),
  ignitions (Prop. 44.3), pairs (the lift's oscillator, §78.3 at $n = 1$; the slope's shift, §54.5).
- The Fisher metric is positive at real tilt for free. The hypothesis is that it stays a positive metric on
  the turned axis, which in §19's form is the one-time-direction signature. That step is not closed.
- **What the tilt family adds to the search:** the object is a difference of two infinitely divisible lifts,
  (pairs + ignitions) minus continuum. A positivity for the hypothesis has to be a statement about that
  difference; no statement about either part alone can do it.

---

## 22. The turned axis, boosts, and the group behind the turn (15 November, night)

*Jay: the Euclidean turned axis becomes the boosts through OS; is the zeros' turned axis the same thing? And
if the system is written as a measure with its group and then put through OS into Lorentz, is that what is
needed? Script `x25` (4 gates; first run 3 pass, Q3 failed on my quadrature at $10^{-10}$ against a $10^{-12}$
gate, repaired, claim unchanged). Nothing in the archive was changed.*

### 22.1 Is the zeros' turned axis the boost axis? Yes [E4 for the plane; OS for "boost"]
- §46's plane of the advance is a real plane in $E^4$: the normal and a leaf direction. Its angle is the polar
  angle $\chi$ along a great circle. With $u = \ln a$, the plane has one complex coordinate $w = u + i\chi$.
- A mode with exponent $s$ is $e^{-sw}$. **It cannot tell advancing by $i\chi$ from turning by $\chi$.** One
  number is both its rate along the advance and its weight under the turn.
- **Level ($s$ an integer):** the turn is a rotation, a phase. **Zero ($s = \tfrac12 + i\gamma$):** the turn
  acts as $e^{\gamma\chi}\,e^{-i\chi/2}$; after OS ($\chi \to i\eta$) that is a boost. **The zero's height is
  its boost energy.** (`x20` H1: the full turn gives $-e^{-2\pi\gamma}$.)
- The $\tfrac12$ reads as spin one-half in that plane, which is why Sierra and Berry–Keating use a Dirac
  fermion in Rindler space.
- **A route I tried and closed.** In two dimensions spin is free, but §46's plane sits in $E^4$, where spin is
  quantised. Could that force the real part to $\tfrac12$? No, for two reasons. The line's position is a
  normalisation (Prop. 44.1 says so: $\tfrac12$ for the half-density, $2$ for $a^3da$). And the argument does
  not use anything about zeta, so it would "prove" the same for functions that have zeros off the line.

### 22.2 The group formulation exists, and canon's pieces are its pieces (`x25`) [M]
With the level variable $x = n/\Lambda a$ and its conjugate $p$, the group is the one that moves the $(x, p)$
plane (Weil's representation, Tate's thesis; classical, from memory):
| group element | what it is | canon |
|---|---|---|
| quarter turn of the $(x,p)$ plane | the Fourier transform: $Fh_n = (-i)^nh_n$ (Q1) | "$i$ is the quarter turn" (§46) |
| half turn | parity, $x \to -x$ | the reflection of the normal (§46) |
| the same quarter turn, on Gaussians | the inversion $\tau \to -1/\tau$, fixed point $\tau = i$ (Q4) | the OS reflection through the reflection leaf (Prop. 44.1) |
| the vector the turn fixes | the Gaussian | the heat trace on a level (§54.4) |
| the vector fixed by the quarter turn and by unit shifts | the comb at the integers (Q2, Poisson) | the ignitions; theta inversion (§54.4) |
| the stretch of the plane ($x \to \lambda x$, $p \to p/\lambda$) | the dilation, "$xp$" | the advance |
| quarter turn, then stretch | the stretch reversed: $s \to 1 - s$ with the Gamma ratio (Q3) | Prop. 44.1 |
- **So §46 and Proposition 44.1 are one group element** seen two ways, and the reflection leaf is its fixed
  point.
- **Jay's additive-to-multiplicative sentence, at the group's level:** unit shifts are additive and give the
  comb; the stretch is multiplicative and gives the advance. $\xi$ is the comb paired with the Gaussian, read
  in the stretch's own modes.

### 22.3 What the OS pipeline buys, and where it stops (the second half from memory)
- **It buys:** a Hilbert space on which the turned generators are self-adjoint. Everything that is spectrum
  there is real. For the stretch, the spectrum is every real $\gamma$.
- **It does not locate the zeros by itself.** The zeros are not that generator's eigenvalues. They are the
  turning rates the comb does not contain (the Gaussian contains all of them: its transform is the Gamma
  factor, which has no zeros on the line). A unitary setting shows only the zeros that are on the line; one
  off the line would be a mode outside the Hilbert space that the comb also misses (Connes 1999; from memory).
- **So the missing statement is completeness:** nothing outside. That is the one-time-direction signature of
  §19 again.
- **The form it takes here** (Connes's and Meyer's statement in canon's words; not gated). Weil's functional
  is the trace of the advance on the continuum, minus its trace on the ignitions and the pairs. If the
  ignition-and-pair sector sits inside the continuum sector as a part of one unitary representation of the
  advance, the difference is the trace on what is left over, and that is positive. **The hypothesis says:
  what the wall counts is a sub-system of the continuum.** §21.5's "difference of two lifts" is the same
  statement about cumulants.

### 22.4 Next computation
Write the walled measure as a positive functional on the advance's group algebra, and test on a finite family
whether the count map from the ignition sector into the continuum sector is a contraction. A contraction is
what "sub-system" means; a failure on any family would be a zero off the line.

---

## 23. Gemini's two notes checked, and the finite family (16 November)

*Jay: Gemini says I missed things already done and not linked; check, do not take its word; and check the
finite family. Script `x26` (11 gates). Its record: first run crashed before any gate (I evaluated $\xi(0)$
through Gamma's pole); second run, K1 missed at $3\times10^{-25}$ and K3 failed, both from my truncating the
ignition sum at $n = 200$ where separations up to 6 need about 8000; third run, 11 pass. Both early logs are
kept. No claim was changed. Nothing in the archive was changed.*

### 23.1 Gemini's canon citations: all four are there, and two are credits I owe
| Gemini's citation | what canon says | consequence |
|---|---|---|
| §80.1 | $I = -\tfrac12\sum_{n\ge1}n^2\ln(1 - e^{-2n\Delta\tau})$, "§78.3's formula with every level" | **level one is canon's.** §21.3's caution is withdrawn |
| §86.3 | the $n = 1$ mode's term is written out: $\tfrac12\ln(1 - e^{-2u})$ | that is `x24` V3–V4's function, already in canon |
| §67.8 | $\theta(\tau)$ is the stage operator's trace on §46's plane; "$S$ is the OS inversion through $a = 1/\Lambda$" | **§22.2's "§46 and Prop. 44.1 are one element" is canon's (ledger row 52), not mine.** What `x25` adds is the gates |
| §69.4 | Pólya's kernel $\Phi$ on the stack, $\Xi(t) = 2\int_0^\infty\Phi\cos tu\,du$; "a positivity for the comb" | used in §23.3 |
- Gemini's refinement of §22.2 is right: as maps of $E^4$ the turn and the inversion are different; they are
  one element in the group acting on mode profiles.
- I had read to §78 and stopped. §79–§87 are in the derivation and I had not opened them.

### 23.2 What Gemini has right, checked
- **The warning about §22.4.** The pole's form alone is $2\lvert A\rvert^2 - 2\lvert B\rvert^2$, signature $(1,1)$, and
  $P$ has at most one positive direction. "A contraction between two positive norms" was ill-posed as I wrote
  it. §23.3 and §23.4 are the two well-posed versions.
- **The two lines for the Schur complement** (Haynsworth): $n_+(I) = n_+(H) + n_+(-W) = 1 + n_+(-W)$.
- **The short proof that a similarity forces flatness.** $\lvert\mathrm{Riem}\rvert(p) = \lambda^{2k}
  \lvert\mathrm{Riem}\rvert(\varphi^kp) \to 0$; I checked the scaling. It gives flat. For "$= E^n$" add one line:
  the injectivity radius at the fixed point satisfies $r = \lambda r$, so it is infinite.
- **Cell 22.8's name.** Agreed with §14.4 item 9: Bochner positivity, not reflection positivity.

### 23.3 Pólya's kernel is the form's one positive direction (`x26` K1–K4) [M] — Gemini's result, checked
- **Unconditional.** $\Phi$'s transform vanishes at every zero, so $W(\Phi, f) = 0$ for every $f$. On even
  profiles the pole's form is $2A(f)A(g)$ with $A(f) = \int f\cosh(v/2)\,dv$, so
  $$P(\Phi, f) = 2A(\Phi)A(f),\qquad P(\Phi, \Phi) = 2A(\Phi)^2 = \tfrac12 .$$
  From pairs and ignitions alone: $1.6\times10^{-43}$ on nine profiles, and $0.5$ (K1, K2). In canon's
  normalisation $A(\Phi) = \xi(0) = \tfrac12$; Gemini's first note uses $1$, its second $\tfrac12$.
- **So $P$ splits.** Write $f = c\,\Phi + f_\perp$ with $A(f_\perp) = 0$. Then $P(\Phi, f_\perp) = 0$ and
  $P(f,f) = 2A(f)^2 + P(f_\perp, f_\perp)$, while $W(f,f) = -P(f_\perp, f_\perp)$.
- **Statement.** Weil's positivity on even profiles holds if and only if **$P$ alone, pairs plus ignitions,
  has exactly one positive direction, and that direction is $\Phi$.** No null rays are needed; §19.4's
  $11\times11$ form was more than necessary.
- **Computed.** $P$ on nine even profiles: eigenvalues $23.6$, then eight negative, $-0.053$ down to
  $-2.4\times10^{-19}$ (K3). With the ignitions on the wall's spectrum: five positive (K4).
- **The parallel with the leaf.** The leaf's form $4 - n^2$: one positive direction, the round leaf; then a
  null level; then all negative, by Bochner's identity in three lines. The stack's form $P$: one positive
  direction, $\Phi$; a null space, $\{\Phi * \psi\}$ with $A = 0$; the rest negative if the hypothesis holds.
  **$\Phi$ is the stack's round leaf.** That answers §16.5's question, and it corrects §21.5's last bullet:
  a statement about pairs plus ignitions alone does suffice, because $\Phi$ carries the continuum into $P$.
- *Caveat.* That Weil's positivity on **even** profiles alone is equivalent to the hypothesis is Gemini's
  assertion. I think it is right and have not seen a source. **[Mem]**

### 23.4 The contraction, well posed (`x26` L1–L2) [M]
- With $F = \xi'/\xi$, Lagarias's criterion says $S = (1 - F)/(1 + F)$ is a contraction on the half-plane to
  the right of the line. By Pick's theorem that is: every matrix
  $C_{jk} = \big(F(s_j) + \overline{F(s_k)}\big)/(s_j + \bar s_k - 1)$ is positive semidefinite. On the line's
  zeros each term is a Gram matrix, which is why.
- **On 18 points** (three distances from the line, six heights to 30): smallest eigenvalue
  $+1.65\times10^{-29}$, largest $14.6$. Positive.
- **Counterfactual** (a quartet $0.2$ off the line): smallest eigenvalue $-38$. The six points farthest from
  the line, alone, still see it: $-0.0012$ against a largest of $1.44$.
- As with every finite test here, a pass says nothing beyond the zeros it can feel.

### 23.5 What in Gemini's notes does not hold
- **"A famous theorem: the second coefficient of $d_N^2$ is negative, the product dips to 0.041 and returns
  from below."** Not supported by what I could read. Landreau and Richard (2002) compute to $N = 20{,}000$,
  conjecture the leading term only, and state no second term. Their least-squares fit gives $0.2138^2 =
  0.0457$ against $0.0462$: below, as `x21b` found at 1200. The lower bound with that constant is conditional
  on the hypothesis. So: the product sitting below the constant is real and seen by others; a theorem about
  how it returns, I could not find.
- **A sign.** For $E = \Xi - i\Xi'$ the boundary slope is $-4y(\Xi'^2 - \Xi\Xi'')$ (M1). The function with the
  positive slope is $\Xi + i\Xi'$.
- **The mechanism for $1.6\times10^{-11}$.** Not "the nine Gaussians approximate $\Phi$ to 5.5 digits": their
  best approximation of $\Phi$ is off by 22% (M3). The right mechanism is in §23.6.

### 23.6 A correction to my own §19.4
I wrote that Weil's form's smallest eigenvalue, $1.6\times10^{-11}$, was "no slack, measured". It is not. Weil's
form always has a large null space (everything whose transform vanishes at the zeros), so small eigenvalues
are expected and say nothing about slack. The number is set by the family: nine real coefficients can cancel
four zeros, and in the lowest eigenvector the fourth and fifth zeros carry 74% and 26% of the eigenvalue, the
first three under $10^{-5}$ (M2). Gemini was right that my reading was wrong.

### 23.7 Where the open step now stands
One line: **show that pairs plus ignitions, as a form on even lift profiles, has signature $(1, \infty)$ with
$\Phi$ as the positive direction.** The leaf's version is three lines because of Bochner's identity. The
stack's version needs the corresponding identity for the comb, which §69.4 already names as the one place the
step sits.

---

## 24. Script log

| script | date | what it checks | result |
|---|---|---|---|
| `scripts/x02_free_energy_on_the_leaf.py` | 10–11 Nov | lead 2.5: $F(\nu)$ on the round leaf; A the stage value; B its derivative; C the closed form; D the exact cancellation and the remainder's size; E the continuation to $\nu = i/2$; F the remainder as §86.4's kernel | 14 gates, all pass; A–E first run, F added after and registered before its run |
| `scripts/x03_stress_wick_fisher.py` | 11 Nov | A $\mathrm{div}\,T_1 = 0$ on a graph hypersurface, with a control; B the viscous form and $\eta\theta/s = 1/4\pi$; C $K \to -iK$ on $S^4$/de Sitter, Gauss's sign, and $\int\mathrm{tr}K$ on the stack; D Fisher information about scale against $4\mathrm{Var}(D)$ | 17 gates, all pass, first run |
| `scripts/x05_matsubara_and_markov.py` | 11 Nov | A the shared information as a sum of one-leaf free energies over the gap's harmonics, and §86.4's $\sigma_3$ series as that sum; B the leaf-to-leaf Markov property, the forward-times-backward product, and the pinned variance | 16 gates, all pass, first run |
| `scripts/x06_dent_fork.py` | 11 Nov | A the entangling phase as W8's two-lift form between two bodies; B zero for density-sourced dents; C the proposed experiment's phases | 3 gates, all pass, first run. Header sign corrected after the run (recorded in the script) |
| `scripts/x07_higgs_quartic_at_the_wall.py` | 11 Nov | a measurement, not a test: the Standard Model quartic at the wall by two-loop running; V1–V2 validate the run against Buttazzo et al. at the Planck scale | validation passes first run; numbers in §6.2 |
| `scripts/x08_fermion_free_energy.py` | 11 Nov | the Dirac field on the round leaf: A the massless value; B the derivative; C the closed form with a Fermi integral; D the exact cancellation; E the alternating winding sum | 11 gates, all pass, first run |
| `scripts/x09_bridge_sign_and_veltman.py` | 11 Nov | A the bridge's continuity and Hamilton–Jacobi equations with the Fisher sign reversed, with a control; B a measurement: Veltman's combination at the wall | 9 gates, all pass, first run; numbers in §7.2 (b) |
| `scripts/x10_spectral_action_and_landings.py` | 11 Nov | A the step-cutoff spectral action on the stack against Route 2, $G = 6\pi/\Lambda^2$ from the count, and $E = 2F$; B the walled leaf's spectral dimension; C three kernels; D Schwinger's exponent, Steiner's step as a growth law, the $S^4$ slice profile | 21 gates, all pass on the first complete run (one earlier attempt hung on a symbolic integral and was stopped) |
| `scripts/x11_dirac_count_and_riemann.py` | 12 Nov | Part 1: the Dirac heat trace and count on the stack, $G$ for two and four components, the count with a mass, the Compton circle. Part 2: the count as one term (trivial zeros); the Möbius-signed count as a sum over Riemann's zeros; the sharp signed count to $2\times10^6$; the Mellin transform of the shared information | Part 1 and B1–B3: all pass, first run. B4: both gates failed on the first run from a truncated quadrature (tail $2.4\times10^{-4}$); repaired, claim unchanged, all pass. First-run log kept |
| `scripts/x12_positivity.py` | 12 Nov | Idea 1: the signed count changes sign. Idea 2: the leaf's response as a sum of propagators; $\xi'/\xi$ as a sum over zeros; Lagarias at eight points. Idea 3: the bridge-relief law's moments against $2\xi$, the first zero, the functional equation; a simulation | Ideas 1–2 pass first run. Idea 3: all gates failed on the first run (cancelling series at small argument; first-run log kept); with the dual form 3, 3a, 3b, 3d pass. 3c fails (grid bias) and is left failing in the log |
| `scripts/x12b_bridge_relief_mc.py` | 12 Nov | gate 3c re-posed: exact bridges on two grids, extrapolated in $\sqrt{dt}$ | passes, first run |
| `scripts/x13_three_languages.py` | 12 Nov | A: the power maps on levels; "wind and advance" preserves a mode's age. B: Bombieri's explicit formula against 80 zeros at 12 separations; Weil's matrix from primes and wall alone; the pole part as a hyperbolic plane; the signature of the comb-plus-wall form; the leaf's Alexandrov–Fenchel form. C: the wall compressed to a stretch as the sine kernel: bounds, exact trace, number variance | A, C: pass, first run. B1, B2, B4 failed on the first run (one quadrature error, $2\times10^{-6}$; first-run log kept); second run crashed on a typing slip; third run: 17 gates, all pass |
| `scripts/x14_the_rest_of_the_list.py` | 12 Nov | A the Steiner chain in a curved ambient, the first-law temperature on $S^4$ and $H^4$, similarity of leaves; B the count ratio against dimension; C entropy and energy as sums over ignited levels; D Cole–Hopf with a lapse; E harmonic polynomials and the character; F the vector constraint's multiplier; G the energy's balance point; H the fifth valuation; I the scalar in the count, $\xi = 1/6$, the gauge relation; J the closed forms against Anninos–Denef–Law–Sun and Klebanov–Pufu–Safdi | first run: 23 pass, B1 and B3 fail on form (unevaluated Beta), J2 crashes on a typing slip; repaired, claims unchanged; second run: 28 gates, all pass. First-run log kept |
| `scripts/x15_gauge_on_the_leaf.py` | 12 Nov | A the isotropic $SU(2)$ sector on the stack: level, double well, instanton as $\tanh$, barrier, density as the weight's fourth power, canon's eta polynomial as the level; B ages from `x07`'s couplings at the wall; C the count's gauge term; D the charge created by a weak step; E the commutant of $J$ and the charges of spinors and vectors; F the mass term of the zero-point sum and the two cancellations at the wall; G the fourth-order kernel's spectral dimension; H energy and entropy as the covariance's trace | 24 gates, all pass, first run. B2's 2% and F2's 15% and 30% were set from hand arithmetic before the run; the run gave 0.9%, 14.6% and 18.3% |
| `scripts/x16_gemini_check_and_the_turn.py` | 12 Nov | I Gemini's note: the throat identity, the sixteen states and $\mathbb Z_6$, the trace of $B-L$ against `x15` D, rotations inside both $U(3)$s, the rank-one reflected kernel, triality's three eights under space $\times$ internal; II the functional equation as levels against a Planck integral, Hermite's formula, the response's split, the Mellin transform over the angle, Wightman against Schwinger | first run: 13 pass; I-B, II-1, II-2, II-6a fail on a number type and three quadratures (repaired, claims unchanged); II-6 second gate fails because the claim was wrong for a short window. It is left failing and re-posed as II-6b. Second run: 18 pass, 1 left failing on purpose. First-run log kept |
| `scripts/x17_lee_yang.py` | 12 Nov | A the leaf as a Lee–Yang system (the full turn, the levels, the $\mathrm{sech}^2$ function, total positivity); B the relief as two clocks per level; C $\Lambda$ from the Euclidean axis, total positivity on two grids, the off-line counterfactual; D Newman's cumulant signs | first and only run: 9 pass; **C1 fails and is left failing** (the sum over zeros does not converge at $u = 0.3$; my claim was wrong). Log kept as `.firstrun.log` too |
| `scripts/x17b_lee_yang_reposed.py` | 12–14 Nov | B2 one clock per level; C1b the residue sum beyond $\pi/4$ and its growth rate; C2b total positivity on a window of 12; C3b the quartet 0.2 off the line on that window | one run: 3 pass; **C3b fails and is left failing** (window 12 does not see $\delta = 0.2$; I had the phase wrong) |
| `scripts/x17c_offline_tail.py` | 14 Nov | T1 the first sign change of the off-line term against $\pi/\delta$; T2 the rule against all seven logged outcomes | one run: T2 passes; **T1 fails and is left failing** ($\pi/\delta$ is the small-$\delta$ limit; 5% was too tight for $\delta = 2, 5$) |
| `scripts/x18_gemini_draft_bottom_section.py` | 15 Nov | the closing section of Gemini's long draft: I.1's contraction identity, I.2's support-function forms and Steiner invariants, I.3's second-order expansion of $\tilde K$ at a generic jet, I.4, I.7, I.8, II.1, II.3, II.4, E2.1's Hermitian determinant, E3.1's completed square with canon's coefficients, E3.4's Koide numbers | first run: 13 pass; II.1 failed on my slowly converging series at $s = 4.3$ (9e-6); evaluated at $s = 7.5$, claim unchanged; second run: 14 pass. First-run log kept |
| `scripts/x19_steiner_zeros.py` | 15 Nov | the zeros of the leaf's Steiner quartic in the advance: round ball, zonal $\ell = 2, 3$ deformations, invariance under the advance | 2 gates, pass, first run. Z2 was registered as an expectation that might fail |
| `scripts/x20_eight_fields.py` | 15 Nov | N the Nyman–Beurling criterion on the stack: the sawtooth's Mellin transform, the constant as the mean advance, the autocorrelation formula against direct integration, $d_N^2$ to $N = 120$; G the Alexandrov–Fenchel form turned; Q the total two-leaf correlator; H a zero's mode around the turn; L Pólya's zeros as the Liouville wall's spectrum | first run: 7 pass; N1 failed on my slowly converging series (4e-3); summed directly with its tail, claim unchanged; second run: 8 pass. First-run log kept |
| `scripts/x26_finite_family.py` | 16 Nov | K Pólya's kernel inside the form: $P(\Phi, f) = 2A(\Phi)A(f)$, $P(\Phi,\Phi) = \tfrac12$, $P$ alone has one positive eigenvalue on nine even profiles, five with the wall's spectrum; L the Pick matrix of $\xi'/\xi$ on 18 points and its counterfactual; M three corrections (a sign in Gemini's note; my "no slack"; Gemini's mechanism) | first run: crashed before any gate ($\xi(0)$ through Gamma's pole). Second run: K1 missed at $3\times10^{-25}$, K3 failed; my ignition sum stopped at $n = 200$. Third run, ignitions to 8000: 11 pass. Both early logs kept; no claim changed |
| `scripts/x25_quarter_turn_group.py` | 15 Nov | Q1 the Fourier transform as the quarter turn; Q2 the comb fixed by it (Poisson); Q3 the quarter turn reverses the stretch, $s \to 1 - s$; Q4 the quarter turn as the inversion $\tau \to -1/\tau$ | first run: 3 pass; Q3 failed on my quadrature near zero; integrated in $\ln x$, claim unchanged; second run: 4 pass. First-run log kept |
| `scripts/x24_second_variation_under_a_lift.py` | 15 Nov | V1 $(\ln\xi)''$ = transform of $v\times$(pairs + ignitions) minus the continuum; V2 the first variation with the pair kernel integrated numerically; V3 the pair kernel as §78.3's formula at level one; V4 its integral as the offset between the wall's step and the conformal step, and the trivial zeros' sum | first run: 4 pass |
| `scripts/x23_lift_and_corrugation.py` | 15 Nov | C the graph metric at two orders, helicity counts $n^2 - s^2$, multiplicativity; H the heat-trace part of §19's form as the pair kernel, by Gauss's formula; F the Fisher metric at real tilt, Laguerre's inequality on the turned axis | first run: 6 pass; H2 failed on my evaluation of a geometric series; summed explicitly, claim unchanged; second run: 7 pass. First-run log kept |
| `scripts/x22_one_time_direction.py` | 15 Nov | A Abel–Plana; B the OS inner product of the wall deficits (levels, $\zeta(n)$; positive whatever replaces $\zeta$); E0 the explicit formula's constants; L1 the form on two null rays plus nine lift profiles, from ignitions and heat trace alone, has exactly one positive eigenvalue; L2 the wall's spectrum in place of $n$ gives six | first run: 7 pass (six minutes at 80 digits) |
| `scripts/x21_the_lemma.py` | 15 Nov | R Riemann's sawtooth series, Davenport's identity, unwinding the count; S equal-share mirrors: intensity = 1/count, the one-line recurrence, first order = zeta with the counterterm, the smooth part as a Dirac particle with mass $e^{u/2}$, the full chain's levels; T Gram–Schmidt shares and the ramp; P the $7/8$, Planck minus Rayleigh–Jeans | first run: 10 pass. S2, S3 (absolute tolerances on a growing solution) and P2 (gate tested the integral times the turn factor) repaired, claims unchanged. **T1 and T2 were wrong and stay failing.** Second run: 13 pass, 2 fail. First-run log kept |
| `scripts/x21b_reposed.py` | 15 Nov | U1 shares by arithmetic type; U2 the optimal weights against Möbius; U3 the ramp to $N = 1200$ | first run: U2, U3 pass; **U1 was wrong and stays failing** |
| `scripts/x20b_two_clocks_and_the_turn.py` | 15 Nov | W the leaf's $\mathrm{sech}^2$ as the law of $\ln(e/e')$; the one-clock profile is two-sided; one pair of clocks per level at rate $n$; the trivial zeros as the exponents the half turn fixes | first run: 5 pass. Written to check two sentences of §17.3's first draft; both were corrected |
| `scripts/x04_matrix_side_flags.py` | 11 Nov | not a test: a keyword first pass over the matrix's 296 cells, superseded by the hand grid in §4 (`x04_hand_flags_grid.txt`) | ran; too crude to use |
| `scripts/x01_first_checks.py` | 10 Nov | P1 the Gauss count and its sign pattern; P2 first law, $E = 2TS$ and $S = \pi Ea$ on the round leaf; P3 $dW_0/da = W_1$, $dV_4/da = W_0$ and the Young–Laplace radius; P4 the dilation flow of $\int K\cdot E$ and the quarter turn; P5 $F$ of the conformal scalar on $S^3$ against Klebanov–Pufu–Safdi's value and in the archive's constants | 15 gates, all pass, first run (log beside it) |

*`x01` is bookkeeping: it confirms the identities the notes lean on and tests none of the leads. `x02` and `x03` are the first tests of leads.*

## 25. Sources checked this session
- Ashtekar, *A generalized Wick transform for gravity*, gr-qc/9511083 (generator and action read from the paper).
- Thiemann, *Reality conditions inducing transforms for quantum gauge field theory and quantum gravity*,
  gr-qc/9511057 (abstract and §1 read; the generator's formula taken from Ashtekar's paper).
- Cavalletti, Manini and Mondino, *Optimal transport on null hypersurfaces and the null energy condition*,
  arXiv:2408.08986 (abstract read; DOI 10.1007/s00220-025-05345-y).
- **Cited from memory, not opened this session, to verify before any use in a paper:** McCann 2020; Mondino–Suhr 2022;
  von Renesse 2012; Henneaux–Teitelboim 1989; Jacobson 1995 on the integration constant; Bredberg–Keeler–Lysov–Strominger
  2011; Klebanov–Pufu–Safdi 2011 (value reproduced numerically in `x01`); Frisch et al. 2002; Widrow–Kaiser 1993;
  Matsubara 2003; Ruh–Vilms 1970; Gerhardt 1990; Urbas 1990; Anandan–Aharonov 1990; Braunstein–Caves 1994;
  Bisognano–Wichmann 1975–76; Connes–Rovelli 1994.
- Buttazzo, Degrassi, Giardino, Giudice, Sala, Salvio and Strumia, *Investigating the near-criticality of the Higgs boson*, arXiv:1307.3536: eqs (55)–(61), (64)–(67) read from the paper on 11 November and used in `x07`.
- **From memory, to verify:** the 2024 top mass, Higgs mass and $\alpha_s$ used in `x07`; Bose et al. 2017 and Marletto–Vedral 2017 (the numbers in `x06` C); Casini–Huerta–Myers 2011; Schrödinger 1931, Zambrini 1986, Léonard 2014; Stelle–West 1979, MacDowell–Mansouri 1977; Damour's horizon viscosities.
- **From memory, to verify (added 11 November, night):** Chamseddine–Connes 1996 and their 2010 paper on $S^3\times S^1$ and $S^4$; Connes–Lott 1991; Ambjørn–Jurkiewicz–Loll; Hořava 2009; Lynden-Bell, Katz and Bičák; Bardeen's vector constraint; Page–Wootters 1983; Pauli's theorem; Strominger–Zhiboedov on memory; Crooks 1999; Susskind on complexity.
- **From memory, to verify (12 November):** Spector 1990 and Julia on the fermionic gas and $1/\zeta$; the equivalence of the Riemann hypothesis with Mertens-type bounds (standard; here with the weight $n^2$ by partial summation).
- **From memory, to verify (12 November, later):** Biane–Pitman–Yor 2001 (the identity itself is reproduced numerically in `x12`); Lagarias 1999; Newman on the Lee–Yang property; Connes 1998 (absorption spectrum); Connes–Consani 2021 (Weil positivity at the archimedean place, prolate cutoff); Berry–Keating on the sign; Remmen 2021.
- **From memory, to verify (12 November, 01:00):** Bombieri 2000 (the explicit formula's form is validated numerically in `x13` B1); Connes 1998 on the trace formula and the projection; Connes–Consani 2021; Connes–Moscovici 2022; Csordas–Smith–Varga and Rodgers–Tao on the zeros' dynamics; the degree of the power map on $SU(2)$.
- **Opened 12 November (morning), see §12.11–§12.13:** Anninos–Denef–Law–Sun, arXiv:2009.12464 (eq. 50);
  Klebanov–Pufu–Safdi, arXiv:1105.4598 (eqs 91, 99–101); Kutasov–Larsen, hep-th/0009244; Gibbons–Perry–Pope,
  hep-th/0606186; Cavalletti–Manini–Mondino, arXiv:2408.08986 (Thm 1.6, Prop. 4.3); Durrer, astro-ph/9311041
  (eq. 2.53); Parikh–Wilczek, hep-th/9907002 (eqs 2.34, 2.41); Chamseddine–Connes–Marcolli, hep-th/0610241
  (eq. 4.10 only); Chamseddine–Connes, arXiv:0812.0165 (abstract); Bose et al., PRL 119, 240401 (parameters and
  printed phases); arXiv:0904.3228, a paper on similarities of Finsler manifolds (for the attribution to Laugwitz); the Particle Data Group's
  2024 and 2025 tables for the top mass, the Higgs mass and $\alpha_s$.
- **Opened 12 November (midday), §13:** Woit, *Euclidean twistor unification*, arXiv:2104.05099 (abstract);
  Froggatt and Nielsen, hep-ph/9511371 (abstract); Gibbons and Steif, hep-th/9311098 (abstract; the double well in
  `x15` A is computed here, not read from them). **From memory:** Manton and Ruback on Skyrmions on $S^3$; Manton's
  *Geometry of Skyrmions*; Bismut's factor three for Dirac operators with torsion; Antoniadis–Mazur–Mottola on the
  conformal factor; Pati–Salam.
- **12 November (evening), §14:** `extensions_gemini_carbon.txt` (Jay's attachment, read in full). Titles found by
  search and not opened: Lax–Phillips and Faddeev–Pavlov on scattering for automorphic functions; Bost–Connes;
  Boyle, arXiv:2006.16265. **From memory:** Hermite's formula; Riemann's first proof; Lee–Yang and Newman; Lagarias.
- **14 November, §15:** Gröchenig, *Schoenberg's theory of totally positive functions and the Riemann zeta
  function*, arXiv:2007.12889 (abstract and Theorem 4's statement read). Katkova, math/0505174 (abstract only).
  **From memory:** Schoenberg 1951; Fekete's criterion; Newman's cumulant inequalities; Krein's strings and exit
  laws; Biane–Pitman–Yor's table (two of its rows are checked by moments in `x17` B1 and `x17b` B2).
- **15 November, §16:** `gemini_independent_route_full_paper_draft1.txt` (Jay's attachment; closing section,
  Extensions II and III and five body sections read in full, the rest by headings only). **From memory:** the
  Newman–Janis shift; Manton's geometric Skyrme energy and the Faddeev–Bogomolny bound; Atiyah–Manton; Brannen's
  $\delta = 2/9$; results on roots of Steiner polynomials in low dimension.
- **15 November (evening), §17:** the archive at its current head, derivation v4: §44, §54, §58.6–58.7 and the
  matrix's column 8 re-read in full. **Titles found by search, not opened:** Meyer, math/0412277; Sierra,
  arXiv:1601.01797 and 1404.4252; Bettin–Conrey–Farmer, arXiv:1211.5191; Lagarias, arXiv:0712.3238;
  Amini–Piquerez, arXiv:2007.07826; Connes–Consani, arXiv:1507.05818; Suzuki, arXiv:1606.05726. **Abstract read:**
  Sierra, arXiv:1601.01797 (and pp. 2–3 of its introduction, from Jay's screenshot). **§23:** Gemini's two notes of 16 November (Jay's attachments, read in full); canon's §80.1, §86, §67.8, §69.4 read. Landreau and Richard, Experimental Mathematics 11 (2002), read through a summary of its text. **From memory:** Haynsworth's inertia formula; Pick's theorem; Lagarias's de Branges function. Not opened: Báez-Duarte–Balazard–Landreau–Saias 2000; Bettin–Conrey–Farmer. **§22:** canon's §46 read in full. **From memory:** Weil's representation and Tate's thesis; Lüscher–Mack; Connes 1999 on which zeros a unitary setting shows; Meyer. **§21:** canon's §78.3 and Remark 34j.8 read. **From memory:** the Lévy–Khintchine form; the trivial zeros' term of von Mangoldt's formula. **§20:** canon's §17, §34ca, §4a.2c's Green functions, §78.1 and the lift passages of §31 read (not re-derived). **From memory:** Gauss's formula for $\psi$; the counts of vector and tensor harmonics on $S^3$; Laguerre's inequality; the fixed-point form of the local factors (Connes). **§19:** Gemini's bridge note (Jay's attachment, read in full); canon §44 and §54.7–54.9 re-read. **From memory:** Abel–Plana; Castelnuovo–Severi and Weil's proof for curves; the DeWitt metric's signature; the series for $\psi$. The explicit formula is derived in §19.4 and checked in `x22` E0. **§18, from memory:**
  Riemann 1854; Davenport 1937; Schwartz's structure theorem; Bettin–Conrey–Farmer's weights; the
  Riemann–Siegel formula; Bost–Connes and the primon gas. **Also from memory:** Beurling–Lax; Burnol's lower bound. **From memory:**
  Nyman, Beurling, Báez-Duarte, Burnol; Balazard–Saias–Yor; the sawtooth autocorrelation formula (checked
  numerically in `x20` N3); Pólya 1926; Karlin–McGregor; Lévy's canonical kernels; Lax–Phillips, Faddeev–Pavlov.
- OpenAI's reported Yang–Mills result: seen as headlines only (search of 12 November), not read.
