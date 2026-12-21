# Kinematic Selection I — The Postulate and Its Forced Consequences

### A three-dimensional hypersurface advancing through flat Euclidean four-space

**J. Thrussell**
*Independent researcher. Version 3 — July 2026.*
*Zenodo, concept DOI (all versions): [10.5281/zenodo.20946486](https://doi.org/10.5281/zenodo.20946486).*

*This is the first of the companion papers in this series. It states the postulate and the consequences forced directly by it. The selection results it points to — which configurations of the universe can and cannot be realised — are derived in Paper II ([10.5281/zenodo.20946777](https://doi.org/10.5281/zenodo.20946777)); the horizon and boundary results are in Paper III ([10.5281/zenodo.20947189](https://doi.org/10.5281/zenodo.20947189)). No equation of general relativity, special relativity, or quantum field theory is modified anywhere in the set.*

*Version note (v2, July 2026). This version corrects citations and sharpens scope; no result of v1 is withdrawn except as noted here. Changes from v1: the §3.2 parenthetical on velocity composition is reworded, so it claims only the dilation the single-worldline geometry actually gives, with the group mismatch treated in §3.4 where it belongs; the second-order corrugation calculation is attributed to Paper IV, where it is carried out, with the closed-background pinning attributed to Paper V; the appendix summary is aligned with the reworded §3.2, deferring the composition question to §3.4 there as well; the Osterwalder–Schrader invocation is qualified to the flat homogeneous idealization; and the series DOIs are inserted. One substantive scope note: the possible bound on the tensor-to-scalar ratio r floated in §7 here (and in Appendix A.6 of Paper II) is retired in Paper IV §5 — the wrinkle budget is a capacity of the C¹ realization, not a regularity ceiling, so it places no bound on r; Paper V pins the underlying transfer. The exclusions and the w = −1 result are unchanged.*

*Version note (v3, July 2026). Four small repairs from the adversarial red/blue review (archived with the programme): a scope sentence on the thermodynamic arrow is added at the end of §4; §6's title is softened to "as the leaf's tension" to match its own body; one sentence at the end of §5 states the axiom trade the Osterwalder–Schrader bridge effects; and Paper II is cited under its actual title in the references. No result changes.*

---

## Abstract

We read the existing physics through two changes. Time is one more ordinary Euclidean direction rather than a special one, so the universe is a three-dimensional surface — a leaf — in flat Euclidean four-space, E⁴. And the leaf advances one way through the fourth direction, with that one-wayness coming from the positive-energy condition. What a leaf-bound observer calls time is this advance; the Lorentzian spacetime we measure is the leaf-bound view of a Euclidean surface moving through E⁴.

General relativity and quantum field theory are kept exactly as they are. The framework adds no field, no force, no equation of motion, and no action — and it is not dynamical, because at codimension one in a flat bulk there is nothing left to be dynamical. What it does is select: of the configurations of the universe that GR and QFT allow, it asks which can be realised as a leaf of this kind, and rules out the rest.

From the two changes a chain follows. The Euclidean speed-of-light budget gives velocity time dilation, the spacetime interval, and the Lorentzian signature, by Pythagoras alone — proper time is the distance a worldline is carried in the fourth direction. The rest of special relativity, the invariance of c and the velocity-addition law, is the Lorentz invariance of the inherited fields, and we set out how it arrives: Osterwalder–Schrader reconstruction needs a distinguished axis and a one-way reflection condition, and the framework supplies both — the advance is the axis, the arrow is the positivity. The leaf's tension is its one constant; in inherited GR it gravitates as vacuum energy, fixing the cosmological constant's sign and form and forcing the dark-energy equation of state to w = −1.

The framework forbids things, and that is its observational content. It needs a closed, round-S³ universe and rules out an open one, the anisotropic homogeneous geometries, and any universe with non-trivial compact topology; and the leaf's native deformations are scalar, so gravitational-wave (tensor) modes are not part of the native geometry — they are inherited from GR and ride on the leaf as small corrugations. These are stated here and derived in Paper II, where the embedding is worked out. One number is left open: the amplitude of that small-scale corrugation on the closed background. Everything else here follows from the postulate.

---

## 1. Where this begins

The framework starts from one question: what if time is not a special dimension, but one more ordinary direction of space? Take that seriously, and the four-dimensional spacetime of physics becomes a three-dimensional surface — a leaf — in a flat, fully Euclidean four-space, E⁴. What we experience as the passage of time is the leaf's steady movement through the fourth direction, and the Lorentzian spacetime of relativity is the view of that movement from on board the leaf.

One more move makes the picture physical: the leaf moves one way through the fourth direction — there is a forward — and that one-wayness is not stipulated but tied to the positive-energy condition that ordinary physics already obeys. From these two moves, and nothing else added, the rest of the paper follows.

Four points fix what the framework is and is not.

The framework does not change general relativity and does not change quantum field theory. Both are inherited as they stand. There is no new field, no new force, and no new equation of motion, and nothing in a regime where GR or QFT is already tested comes out differently.

It is a selection mechanism. GR and QFT, between them, propose configurations of the universe. The framework asks which of those can be realised as a three-dimensional surface advancing one way through E⁴, and the ones that cannot be are ruled out. Some geometries pass and some do not, and the ones that do not are statements about what the universe is not.

From those two moves, and nothing added, come the recovery of special-relativistic clocks, the Lorentzian signature, the cosmological constant as tension, the value w = −1, the round-sphere shape of space, and the filter on structure. If a result does not trace back to the two moves, it is not part of the framework.

Every piece is standard. The four-speed constraint, the Gauss–Codazzi equations, Bonnet's theorem, the Osterwalder–Schrader reconstruction, the Friedmann equations — none of it is new here. What the framework does is read these known structures, bring facts that are usually separate inputs into one frame, and select among configurations. It does not re-derive physics we already have; it keeps general relativity and works alongside it.

All of it can be put in one line: general relativity and quantum field theory, untouched, together with a time axis and its arrow, a reflection axis for the Euclidean–Lorentzian bridge, the single requirement that the leaf be a surface of E⁴, and one constant — its tension. Everything in these papers is one of those, or a consequence of them.

---

## 2. The postulate

The observable universe is a three-dimensional surface (a leaf) in flat Euclidean four-space E⁴. The leaf advances monotonically in the fourth coordinate, w. Mass couples to the advance; massless degrees of freedom do not. What a leaf-bound observer experiences as time is the advance.

Two things go with the statement.

**Time is a definition, not a rate through some prior time.** We set t ≡ w/c: time is displacement in w, in conventional units. The framework never says the leaf moves "at speed c through w," which would be circular, since a speed needs a time to be measured against. The content is in ratios of displacements — a clock's w-displacement against a reference, a moving body's sideways displacement against its w-displacement. "Advance" means the leaf's progress in w.

**The advance is uniform across the homogeneous leaf.**

**Mass is the coupling to the advance.** A massive system is carried by the advance; a massless one is not, which is why a photon accumulates no proper time and why c is a ceiling.

---

## 3. What the Euclidean geometry gives

This section takes only the postulate — no embedding, no curvature, no general relativity — and shows how much of special relativity's clock behaviour comes straight out of it.

The setting is flat E⁴ with coordinates (x, y, z, w). One assumption carries the section: over a given amount of the leaf's advance, every worldline covers the same total distance in E⁴. Call that distance, per reference advance, c·dt. And one definition — a worldline's proper time is its own displacement in w, in time units:

$$d\tau = \frac{dw}{c}.$$

That is the physical picture in one line: your proper time is how far the advance has carried you in w.

![The leaf advancing through E⁴, shown edge-on, with the four-speed budget and worldlines for a rest clock, moving clocks, and a photon.](fig_ks1_leaf.png)

*Figure 1. The universe as a three-dimensional leaf in flat Euclidean four-space, shown edge-on in the plane of one visible direction x and the fourth direction w₄. Every worldline spends the same total four-speed c, split between motion across the leaf and advance in w₄ (the quarter-circle, |v|² + u² = c²). A clock at rest advances fully in w₄ (dτ = dt); a moving clock spends part of its budget on sideways motion and advances less — this is velocity time dilation; a photon does not advance at all (dτ = 0). The region below the leaf is excluded by the positive-energy condition, which fixes the forward direction of the advance.*

### 3.1 A clock at rest

A worldline with no sideways motion spends its whole budget on the advance. Over a stretch where the leaf advances c·dt, it moves dw = c·dt, so dτ = dt. A clock at rest reads its w-displacement directly.

### 3.2 A moving clock

A worldline moving with 3-speed v spends part of the budget moving sideways, so less of it is left for w. The budget is Pythagoras on the four-space step,

$$dx^2 + dw^2 = (c\,dt)^2, \qquad v = \frac{dx}{dt}.$$

Solving for the w-part,

$$dw = \sqrt{c^2 dt^2 - v^2 dt^2} = c\,dt\,\sqrt{1 - v^2/c^2},
\qquad d\tau = \frac{dw}{c} = \frac{dt}{\gamma}.$$

This is velocity time dilation, with the right sign, and it is nothing more than Pythagoras. The moving clock runs slow because it has not been carried as far in w: some of its motion went sideways, so it lags the leading edge of the advance by exactly the amount the dilation needs. Nothing has been borrowed from gravity to get this. (Tests 1, 2. The four-speed form of the budget is v² + u² = c², with u = dw/dt the advance speed. The composition of velocities is not fixed at this single-worldline level — the Euclidean rotation of four directions and the Lorentz group are different groups — and is taken up in §3.4.)

![The four-speed step as a right triangle: total step c·dt, sideways leg v·dt, advance leg c·dτ.](fig_ks1_triangle.png)

*Figure 2. Velocity time dilation as the Pythagorean split of a single four-space step. Over a step the worldline covers a total E⁴ length c·dt, divided between motion across the leaf (v·dt) and advance in the fourth direction (c·dτ). The proper time elapsed is the advance alone, giving dτ = dt·√(1 − v²/c²).*

### 3.3 The interval and the signature

The same budget, written for the full step and rearranged, is the spacetime interval. Starting from the four-space step length and putting in dw = c·dτ,

$$c^2 dt^2 = dx^2 + dy^2 + dz^2 + dw^2 \quad\Longrightarrow\quad c^2 d\tau^2 = c^2 dt^2 - dx^2 - dy^2 - dz^2.$$

The right-hand side is the Minkowski interval, and the Lorentzian signature comes with it (test 25). The minus signs are not inserted and are not borrowed from a Wick rotation. They are what is left over: a worldline's own time is the remainder of the Euclidean budget after sideways motion has taken its share, and moving one term across the equals sign turns a sum into a subtraction. The light cone is the locus where the whole budget has gone sideways and none is left for w, so dτ = 0.

### 3.4 What the single-worldline geometry does not give

The geometry above gives the clock-rate part of special relativity. Two things it does not give.

**The arrow is not here.** The budget dx² + dw² = (c·dt)² is symmetric in ±w; nothing in it says which way along w is forward. That comes from the positive-energy condition — §4.

**Boosts are not here.** The accounting above used the leaf's rest frame as its reference, which is why it gives the dilation number in a one-frame way. The single worldline's four-speed constraint is a sphere in momentum space — a constraint surface, with Euclidean straight lines for dynamics and no boosts on it. No real function on that sphere reproduces the Lorentz composition law, because the rotation group of four Euclidean directions and the Lorentz group are different groups (tests 5, 39). So the particle-level geometry gives dilation, not the invariance of c or the velocity-addition law. Where that invariance comes from is §5; it lives at the level of the fields.

### 3.5 Two dilations, kept apart

There are two kinds of time dilation, and they come from two different places. Velocity dilation — the slowing of a moving clock — is the Pythagoras of §3.2; it is the geometry's, and needs nothing from general relativity. Gravitational dilation — the slowing of a clock deep in a potential — is general relativity's, present in the inherited metric, unchanged, and the framework neither re-derives it nor adds to it.

---

## 4. The arrow of time

The advance has a direction — which way along w counts as forward — and the postulate takes that direction from the positive-energy condition rather than leaving it as a bare choice or a fact about initial conditions.

It shows up two ways, which are the same condition seen from two sides. In general relativity, the structures that would let time run backwards in a region — closed timelike curves, traversable wormholes — already require negative energy density. The positive-energy condition rules those out, and a single forward direction is what remains. At the level of the fields, the same positivity is the reflection positivity of the advance kernel: the propagator $e^{-\omega|w|}/2\omega$ is reflection-positive about the advance axis (test 40), which is the statement that the advance runs one way. Section 5 uses this directly.

It is worth keeping the arrow apart from two things it is easy to merge with. The constraint the postulate puts in momentum space is the Euclidean sphere, not the relativistic mass shell (test 39); the positive-energy condition does not turn that sphere into a hyperboloid. What it does is fix the orientation along the advance. The arrow is an orientation and nothing more. One neighbouring arrow is inherited rather than addressed: the thermodynamic arrow — entropy increase — belongs to the inherited matter physics and its initial conditions, and the framework adds nothing to it. The advance supplies orientation, not entropy.

---

## 5. From Euclidean to Lorentzian: the part Osterwalder–Schrader plays

Sections 3 and 4 are about a single worldline and its forward direction. The full Lorentz invariance of physics — every observer measuring the same c, boosts in any plane, no preferred frame — lives at the level of the fields, and this is where it comes from. The framework does real work here, though it does not produce Lorentz invariance by a fresh derivation.

Osterwalder–Schrader reconstruction takes a Euclidean field theory — correlation functions on flat ℝ⁴ — and returns a Lorentzian quantum field theory. It needs two things from the Euclidean side: that the correlators are invariant under the rotations of the four Euclidean directions, SO(4); and that they are reflection-positive about some chosen hyperplane. The first is the ingredient that *becomes* Lorentz invariance — the Euclidean rotations that mix the chosen axis with the other three continue analytically into Lorentz boosts. The second is what makes the reconstructed theory a real quantum theory, with a positive set of states and energy bounded below.

Line that recipe up against the postulate.

**The chosen axis is not a free choice for us.** Bare OS works for any hyperplane, and the choice is arbitrary. The framework has a distinguished one already — the advance. So it supplies the axis OS otherwise leaves open, and supplies it for a reason.

**Reflection positivity is the arrow.** For the two-point function, reflection positivity about the advance axis is exactly the statement that the propagator is completely monotone in w — a positive sum of decaying exponentials $e^{-\omega|w|}$. By Bernstein's theorem that is the same as a positive spectral measure, which is the same as energy bounded below, which is the same as the advance running one way as a decaying semigroup. Reflection positivity, complete monotonicity, positive energy, and the arrow of time are one condition in four forms. Test 40 is this condition for the free field: the kernel factorises, so it is positive.

**The SO(4) invariance of the matter is inherited.** We do not derive it. It is the statement that the matter on the leaf is ordinary stuff that respects the symmetry of the flat space it lives in, and that is part of the quantum field theory we inherit.

Put together: the framework supplies the two ingredients OS needs that plain QFT does not already hand it — a distinguished axis (the advance) and reflection positivity (the arrow). The matter's SO(4) invariance is inherited. OS, itself part of the standard apparatus, then converts that SO(4) invariance into Lorentz invariance. So Lorentz invariance is not a separate postulate sitting alongside everything else; it follows once OS is applied to inherited SO(4)-invariant matter on the structure the postulate provides. We are not claiming a new derivation — the conversion is the standard OS theorem — but the framework is the groundwork that lets it run, and the positivity it needs is the framework's own arrow. The net effect is a trade of axioms: the symmetry taken as input is the mundane one — the Euclidean isotropy of matter on flat E⁴ — and the exotic one, the non-compact Lorentz group with its boosts and cones, arrives as the theorem's output, with the two inputs the theorem otherwise leaves unexplained given physical referents — the axis is the advance, the positivity is the arrow.

Three clarifications follow.

First, OS reconstructs the **matter** quantum field theory. The gravitational sector is inherited general relativity directly, not reconstructed, so there is no separate "reflection positivity of the metric" to consider — the question does not arise for the inherited metric.

Second, the SO(4) here is not the SO(4) of §3.4. The single worldline's four-speed constraint is a sphere in momentum space, a constraint surface with no boosts on it. The SO(4) that OS continues is the rotation invariance of the *field correlators*, a different and richer object, and it is that one that continues to boosts. The particle kinematics give dilation; the field theory gives Lorentz invariance; they are not the same SO(4), and there is no contradiction.

Third, the advance is a cosmological background direction — a cosmic rest frame, of the kind the microwave background already picks out — not a locally preferred frame. OS applied to matter that is SO(4)-invariant locally returns boosts in every plane, so local Lorentz invariance is exact and there is no locally preferred frame, which is what is observed. The rest frame the dilation accounting of §3.4 used is this cosmic background frame, not a break of local Lorentz invariance. Test 40 establishes the positivity half — the arrow — for the free field; the continuation of the field-theory SO(4) into the full Lorentz group is the standard OS result, and we claim no more for it than that. The reconstruction is invoked on the flat E⁴ of the homogeneous idealization, with curvature corrections inherited as curved-space quantum field theory, exactly as the gravitational sector is inherited.

---

## 6. The cosmological constant as the leaf's tension, and w = −1

The leaf is a physical surface, so it has a tension: an energy density σ that is the cost of the surface existing at all. At codimension one in a flat bulk this is the only constant the embedding carries — there are no other embedding parameters, and no dynamics to evolve it. (That the embedding is non-dynamical, and that this is *forced* by codimension one rather than assumed, is shown in Paper II; here we use only the conclusion.) There is no action: the tension is not a term we add, it is what a surface has.

In inherited general relativity a uniform tension gravitates as a vacuum energy, with pressure equal to minus its energy density:

$$p = -\sigma c^2 \;\Longrightarrow\; w = \frac{p}{\sigma c^2} = -1, \qquad \Lambda_f = \frac{8\pi G\,\sigma}{c^4}.$$

The sign is fixed: Λ_f > 0 exactly when σ > 0, by the same positivity that fixes the arrow. The form is the form of a cosmological constant.

What the framework does **not** do is fix the value. The size of σ, and so the size of Λ, is measured, not derived — general relativity always carries a Λ slot and quantum field theory forces a vacuum energy, and the observed value is their sum, Λ_obs = Λ_f + Λ_vac. The cosmological constant problem is inherited, not dissolved.

What *is* forced is the equation of state. σ is a constant, because the embedding is non-dynamical and there is nothing to evolve it; a constant energy density has w = −1 exactly, and a running w would need σ promoted to a field with its own kinetic term, which the framework does not have (test 29). So

$$w = -1, \qquad \frac{dw}{d\ln a} = 0, \qquad (w_0, w_a) = (-1, 0),$$

with no free dark-energy parameter. This is fixed in advance; §7 returns to it.

---

## 7. What the framework forbids

The framework forbids the following. Each is a statement standard cosmology does not make, and each could be refuted by observation. The first is forced by §6; the rest follow from the requirement that the spatial geometry of the universe be realisable as a surface of E⁴ — not every three-geometry is one. That requirement, and the criterion that makes it precise, is the subject of Paper II; here we state what it forbids and what would falsify each claim.

**The dark-energy equation of state is exactly w = −1**, with no free parameter (§6). If a model-independent preference for evolving dark energy (w₀ > −1 with w_a < 0) firms up in the DESI data and its successors, the constant-tension reading is ruled out; if it relaxes with better supernova calibration and systematics, the prediction stands. We take no view here on the current significance of the evolving-w fits — that is a question for the data releases — but the framework's position is fixed and cannot be tuned (test 29).

**The universe is closed, with round-S³ spatial sections; an open one is excluded.** A hyperbolic (open, k < 0) geometry has no surface realisation in E⁴ even on a small patch — this is Cartan's theorem — so the framework rules out an open universe, with flat as the marginal case and the round three-sphere as the closed realisation (test 15, derived in Paper II). ΛCDM accommodates an open universe; the framework does not. A robust measurement of negative spatial curvature would refute it.

**Anisotropic (Bianchi) homogeneous geometries are excluded.** A homogeneous but anisotropic leaf carries order-one shear, which is not a small deformation of a round sphere and cannot be realised as one (test 47, derived in Paper II). The homogeneous shape is isotropic, and the framework cannot hold a persistent large-scale shear.

**No three-torus universe — spatial topology is simply connected.** Among compact spatial geometries, only the simply-connected round S³ can be realised as a surface of E⁴: a three-torus and the other compact flat spaces have no compact hypersurface in E⁴ at all, and the quotients of the sphere are excluded by a rigidity theorem that allows only the round one (test 55, derived in Paper II). So the framework rules out non-trivial compact spatial topology of the forms it can decide — nothing that is a torus or a lens space, at all scales — with the remaining compact quotients resting on the same round-sphere rigidity (Paper II). A confirmed detection of cosmic topology would refute it.

**Gravitational waves are inherited, not native.** The leaf's own deformations are scalar — set by breathing in and out rather than by independent shear — so an independent tensor mode (a gravitational wave) is not part of the native geometry. This does not remove gravitational waves: they are real, inherited from GR unchanged, and they ride on the leaf as small corrugations rather than smooth deformations, with the two polarisations GR gives (tests 60, 61, 62, derived in Paper II). The leaf's *native* gravitational degrees of freedom are scalar; the tensor sector is inherited.

**A small-scale residual corrugation, amplitude not yet settled.** Because the tensor content rides as a corrugation, the leaf is not perfectly smooth at the smallest scales — it is a smooth scalar shape carrying tiny wrinkles, with corrugation slope set by the square root of the strain. For laboratory-band waves this is far too small to matter. The part that could matter is primordial, scaling with the tensor-to-scalar ratio r. The amplitude is an order-of-magnitude estimate here (test 59); the full second-order calculation is carried out in Paper IV and pinned on the closed background in Paper V. Paper IV finds no finite regularity ceiling — the corrugation is a capacity of the C¹ realization, not a wall — so the possible bound on r floated in earlier versions of this section is retired there (see the version note above). What remains is a definite, small predicted corrugation, not a constraint on r.

---

## 8. What is inherited

The things the framework takes unchanged and does not touch.

General relativity in full. Gravitational time dilation, light bending, the equivalence principle, and the rest of the tested gravitational phenomenology are general relativity's, present in the inherited metric, and the framework does not re-derive or alter them. The leaf's intrinsic geometry is GR's metric; the framework adds only the requirement that it be realisable as a surface of E⁴ (Paper II).

Quantum field theory in full, including the SO(4)-invariance of the matter on the leaf. That invariance is the inherited ingredient that becomes Lorentz invariance once Osterwalder–Schrader reconstruction is applied on the axis and the positivity the framework provides (§5).

The classical embedding and rigidity theory the exclusions rest on (Gauss–Codazzi; Bonnet; Cartan; do Carmo–Lima; Hartman–Nirenberg; Nash–Kuiper), the Osterwalder–Schrader reconstruction itself, and the horizon-temperature results, which Paper III reads through Euclidean periodicity in w rather than re-deriving.

The framework selects among configurations that GR and QFT already get right, so it leans on them throughout.

---

## 9. Relation to prior work

The clock-rate recovery belongs to the Euclidean Relativity line of work — Newburgh and Phipps; Montanus; Almeida; Gersten; van Linden; and Niemz's recent preprints — and we credit it in full. The recovery of γ from the four-speed budget is theirs, not ours. What is added here is the insistence on a single extra dimension (the leaf is a surface of E⁴, not a projection from a larger bulk), the grounding of the arrow in the positive-energy condition, the reading of Osterwalder–Schrader as the framework's own Euclidean-to-Lorentzian bridge with the advance as its axis, and the reading of the embedding as a selection rule with consequences. Niemz's work shares the starting picture, and we claim no priority on that; we differ in keeping every equation of GR and QFT intact, in the grounding of the arrow, and in what we take the framework to be for.

The embedding side (Paper II) uses classical differential geometry — Gauss–Codazzi and Bonnet's rigidity; Cartan on hyperbolic non-immersion; do Carmo–Lima and Hartman–Nirenberg on global rigidity of compact hypersurfaces; Nash–Kuiper on the C¹ flexibility that lets the corrugations work — applied as a condition on cosmology. The non-dynamical, codimension-one embedding overlaps the Regge–Teitelboim and embedding-gravity tradition in setup while differing in claim: ours is a selection rule on configurations, not a new dynamical theory of the embedding. The Euclidean–Lorentzian interface uses Osterwalder–Schrader, from constructive quantum field theory. The horizon work (Paper III) parallels the GEMS embedding programme of Deser and Levin in its results while differing in setup. Where novelty is claimed, it is where a literature search has found none, and pointers to prior work we have missed are welcome.

---

## Appendix A — Summary of the argument

1. **Postulate** — a 3-leaf in flat E⁴ advancing monotonically in w; mass couples to the advance, massless degrees of freedom do not; t ≡ w/c by definition.
2. **The four-speed budget** v² + u² = c² → velocity time dilation (§3; tests 1, 2). The composition of velocities is not fixed at this single-worldline level and is taken up in §3.4 (tests 5, 39). The budget is the Euclidean Relativity result, credited.
3. **The same budget, rearranged** → the Lorentzian interval and signature, as leftover bookkeeping (§3.3; test 25).
4. **The positive-energy condition** → a fixed orientation of the advance = the arrow of time (§4; tests 39, 40).
5. **Osterwalder–Schrader, with the advance as its axis and the arrow as its reflection-positivity condition**, applied to the inherited SO(4)-invariant matter → the Lorentz invariance of physics, as part of standard QFT (§5; test 40). The framework supplies the axis and the positivity; the SO(4) invariance is inherited; the conversion is the standard theorem.
6. **The leaf's tension σ** (its one constant; no action) → in inherited GR it gravitates as vacuum energy, p = −σc², Λ_f = 8πGσ/c⁴, sign fixed by σ > 0; value inherited, constancy forced by the non-dynamical embedding → w = −1 (§6; test 29).
7. **The requirement that the spatial geometry be a surface of E⁴** → a closed, round-S³ universe; open, anisotropic, and topologically non-trivial geometries excluded; gravitational waves inherited rather than native, carried as small corrugations (§7; tests 15, 47, 55, 60, 61, 62, 59 — all derived in Paper II).
8. **Inherited and untouched** — GR in full (including gravitational dilation), QFT in full (including the SO(4)-invariance of the matter), classical embedding theory, Osterwalder–Schrader, the horizon results (§8).

---

## Appendix B — Reproducibility and claim-to-test map

The quantitative claims are supported by self-contained computational checks (NumPy/SymPy) archived with the manuscript. The table maps each claim to the relevant check; those *stated* here but *derived* in Paper II are marked.

| Claim (section) | Supporting check |
|---|---|
| Velocity time dilation (§3.1–3.2) | tests 1, 2 |
| Lorentzian interval and signature from the budget (§3.3) | test 25 |
| Particle four-speed surface is SO(4), not the Lorentz group: dilation yes, boosts no (§3.4) | tests 4, 5, 39 |
| OS bridge — advance as axis, arrow as reflection positivity; inherited SO(4) matter to Lorentz invariance (§5) | test 40 |
| Arrow as orientation; the constraint surface is the Euclidean sphere (§4) | tests 39, 40 |
| Constant tension forces w = −1 (§6) | test 29 |
| Closed, round-S³ shape; open universe excluded (§7) | test 15 *(derived in Paper II)* |
| Anisotropic (Bianchi) homogeneous shapes excluded (§7) | test 47 *(Paper II)* |
| No non-trivial compact spatial topology (§7) | test 55 *(Paper II)* |
| No native tensor modes; gravitational waves inherited, ride as corrugations (§7) | tests 60, 61, 62 *(Paper II)* |
| Residual corrugation, slope ~ √(strain), amplitude open (§7) | test 59 *(Paper II)* |

---

## References

- Gauss–Codazzi–Bonnet (fundamental theorem of surfaces); do Carmo, M. P. (1976/1992). *Differential Geometry of Curves and Surfaces* / *Riemannian Geometry*.
- Cartan, É. (1919–1920). "Sur les variétés de courbure constante d'un espace euclidien ou non euclidien." *Bull. Soc. Math. France* 47, 125–160; 48, 132–208. *(Hyperbolic non-immersion in E⁴.)*
- do Carmo, M. P. & Lima, E. (1969–1972). Rigidity and non-existence theorems for complete hypersurfaces of Euclidean space. *(Global rigidity, §7.)*
- Hartman, P. & Nirenberg, L. (1959). "On spherical image maps whose Jacobians do not change sign." *Amer. J. Math.* 81, 901–920. *(Complete flat hypersurfaces are cylinders — excludes compact flat topology.)*
- Nash, J. (1954). "C¹ isometric imbeddings." *Ann. Math.* 60, 383–396. Kuiper, N. H. (1955). "On C¹-isometric imbeddings I, II." *Indag. Math.* 58, 545–556; 683–689. *(C¹ flexibility — the corrugations.)*
- Osterwalder, K. & Schrader, R. (1973, 1975). "Axioms for Euclidean Green's functions I, II." *Comm. Math. Phys.* 31, 83–112; 42, 281–305.
- Newburgh, R. G. & Phipps, T. E. (1969); Montanus, J. M. C. (2001), *Found. Phys.* 31, 1357; Almeida, J. B. (2001), arXiv:gr-qc/0104029; Gersten, A. (2003), *Found. Phys.* 33, 1237; van Linden, R. (2007), online programme; Niemz, M. (2024–2025), preprint series. *(Euclidean Relativity lineage.)*
- Regge, T. & Teitelboim, C. (1975). "General relativity à la string." *Proc. First Marcel Grossmann Meeting*, 77–88. *(Embedding-gravity tradition.)*
- Deser, S. & Levin, O. (1998, 1999). GEMS embeddings and horizon temperatures. *Class. Quantum Grav.* 15, L85; *Phys. Rev. D* 59, 064004.
- Morris, M. & Thorne, K. (1988), *Am. J. Phys.* 56, 395; Hawking, S. W. (1992), *Phys. Rev. D* 46, 603. *(Negative energy density and time-reversal-permitting structures — the arrow, §4.)*
- Weinberg, S. (2008). *Cosmology*. Oxford University Press. *(Friedmann background and continuity equation.)*
- Thrussell, J. (2026). Kinematic Selection II — *What Can Be a Leaf.* Zenodo, [10.5281/zenodo.20946777](https://doi.org/10.5281/zenodo.20946777). Kinematic Selection III — *Horizons and Boundaries.* Zenodo, [10.5281/zenodo.20947189](https://doi.org/10.5281/zenodo.20947189).
- Thrussell, J. (2026). Earlier preprints in this programme. Zenodo, DOIs [10.5281/zenodo.20669680](https://doi.org/10.5281/zenodo.20669680); [10.5281/zenodo.20778375](https://doi.org/10.5281/zenodo.20778375).

---

*Version 3 (July 2026). Paper II derives the selection results stated in §7; Paper III covers horizons and boundaries. Comments, rebuttals, and pointers to prior work are welcome.*
