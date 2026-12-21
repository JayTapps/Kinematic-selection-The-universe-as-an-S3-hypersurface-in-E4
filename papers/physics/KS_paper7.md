# Kinematic Selection VII: Rotation, inhomogeneity, and the mathematical closure of the selection criterion

**J. Thrussell**

**Draft 1, August 2026.**

*Companion to the mathematics paper, "The Einstein adjugate and the Codazzi obstruction:
realizability of Riemannian three-manifolds as hypersurfaces of Euclidean four-space",
[10.5281/zenodo.21978286](https://doi.org/10.5281/zenodo.21978286), cited throughout as
**MP**. Every derivation appealed to here is carried out there; every quantitative claim
carries a test number, and the numbered suite, its index and the audit record are deposited
at [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).*

---

## Abstract

This paper completes the selection criterion of Papers I–VI in two directions. First, several
results previously stated as conditional or as computed on a restricted background are now
theorems on a general background, and one asserted mechanism is replaced by an exact
identity; these are recorded against the published claims they upgrade. Second, the criterion
is applied to configurations the earlier papers did not reach: rotating matter, where the
existence of the leaf is threatened by vorticity rather than by curvature, and inhomogeneous
Szekeres slices at finite dipole amplitude. The rotational results are that for geodesic dust
an irrotational congruence exists and is unique, that frame dragging enters the leaf as a
registration slip rather than a deformation, that the leaf geometry is affected only at
second order in the angular momentum, and that rigidly rotating dust is excluded outright at
full strength. Nothing here modifies general relativity or quantum field theory, and no
prediction of the published set is withdrawn.

---

## 1. Scope and standing

Kinematic Selection is a selection mechanism, not a modification of established physics.
General relativity and quantum field theory propose configurations; the framework selects
those realisable as a codimension-one hypersurface advancing monotonically through flat
Euclidean four-space. Everything follows from two moves: time is treated as one more
Euclidean direction, and the advance of the leaf is one-way. The dynamics are inherited
unchanged, and this paper adds no new law and no new apparatus.

This paper is the record of what has changed since Paper VI, and the application of the
criterion to rotation and inhomogeneity. It contains no new mathematics: the derivations are
in MP, and §2 records which results in the published set they upgrade.

Three conventions are fixed here and used throughout. On the unit two-sphere, $\Lambda =
\ell(\ell+1)$; on the unit three-sphere, $\lambda_\ell = \ell(\ell+2)$. The first governs
shell harmonics and the second the sphere's own harmonics; they are distinct and are written
with distinct symbols. The negative Einstein endomorphism is $\mathbb M = -G$.

---

## 2. Record for the published set

### 2.1 Erratum

**Paper VI, kernel statement.** The direct-sum symbol in "conformal $\oplus$ Lie" is
incorrect: the summands intersect, since a conformal Killing field $\xi$ on $S^3$ satisfies
$\mathcal L_\xi\gamma \in \{f\gamma\}$. The correct statement is "conformal + Lie", a sum
that is not direct. The kernel identification, $\ker DF_\gamma = TT^\perp$, is unaffected,
and no downstream result changes. The intersection is not a technicality: it is exactly the
ambient translations, and §2.2.4 uses that fact. Corrected in Paper VI v2
([10.5281/zenodo.21325680](https://doi.org/10.5281/zenodo.21325680)).

A scan of Papers I–V for this notation and for the retracted statements listed in the
archive's retraction register returns nothing further.

### 2.2 Results upgraded

Each entry states the published claim, its current status, and where the derivation now
sits.

**2.2.1 The transverse-traceless multiplier.** Papers II and VI carry the eigenmode form
$DF(h_n) = -\tfrac12(\lambda_n+2)\,\mathrm{Cod}(h_n)$, obtained by fitting measured
constants. It is the eigenmode shadow of an operator identity,
$$
DF_\gamma\big|_{TT} = \mathrm{Cod}\circ\frac{-\Delta+2}{2},
$$
derived from $\delta G = -\tfrac12\Delta h$ on transverse-traceless tensors and valid off
eigenmodes (MP Theorem B; test 98). The multiplier follows with no measurement.

**2.2.2 The Codazzi symbol constant.** The constant $\sqrt2$ recorded in Paper VI's appendix
as a measured minimum singular value is exact: on symbol-transverse-traceless tensors
$\|\sigma(\mathrm{Cod})(\xi)H\|^2 = 2|\xi|^2\|H\|^2$ with equality. The kernel on the full
symmetric space is one-dimensional, $\mathrm{span}\{\xi\otimes\xi\}$, and since its trace is
$|\xi|^2 \neq 0$, either trace-freeness or transversality removes it alone; transversality is
what upgrades injectivity to the isometry (MP Theorem B(4)).

**2.2.3 The canal tie, on a general base.** Papers V and VI state the tie for spherical
shells and record the general-base case as open. It is closed. On any spherically symmetric
base of the positive branch the linearised residual has exactly three families, all in closed
form, and the kernel is exactly $\ell \in \{0,1\}$: the exclusion of $\ell \ge 2$ follows
from the first family alone, whose prefactor is strictly positive on the branch, and the
vanishing at $\ell = 1$ from $\Lambda - 2 = 0$ in the first two families and from Obata's
identity $T_{ab}[Y_1] = 0$ in the third, independently of the third family's prefactor (MP
Theorem D; tests 88, 99). The tie is a theorem rather than a proposition.

**2.2.4 The $\ell = 1$ kernel, resolved invariantly.** Membership of the kernel asserts
realisability, not triviality, and at $\ell = 1$ the distinction is decidable. On conformal
directions $h = 2u\gamma$ the linearised scalar curvature is $\delta R = -4(\Delta + 3)u$, a
diffeomorphism-invariant functional at this background. It annihilates exactly the
first-harmonic profiles, which are the ambient translations of the leaf in $E^4$ — the
concrete content of the intersection in §2.1 — and is nonzero on the flat-profile shell
dipole. The kernel therefore splits into ambient translations carrying no intrinsic content,
irreducible deformation moduli, and gauge (MP Proposition F; test 103).

**2.2.5 Second order at $\ell = 1$.** The dipole is a first-order kernel direction, not a
symmetry, and the constraint surface curves. The second-order response is pure $\ell = 2$,
and is removable either by an $\ell = 2$ lapse correction with no drift or by a first-order
shell-centre drift, the latter at $\beta = -\Phi A^2\lambda/\Phi'$ — the value the exact
drifting-centre canal surface carries. The residual is exactly quadratic in the drift scale,
and the three families vanish simultaneously at the predicted amplitude and nowhere else (MP
Theorem E; tests 100, 105, 107a–107e).

Multiplicity is family-dependent. The two $(\Lambda-2)$ families vanish there to second
order and the third to first, so on a general base the zero is transversal; on the round base
the third family is absent and every component acquires a double root, which is a degeneracy
of maximal symmetry rather than the general case.

**2.2.6 The horizon cap.** Paper III asserts that the leaf caps at the horizon and that a cap
in $E^4$ must close smoothly. The mechanism is withdrawn. Embedding the spatial Schwarzschild
slice as a surface of revolution gives $r(Z) = 2M + Z^2/8M$, a parabola whose vertex is a
smooth minimum for every mass; the throat is a two-sphere of radius $2M$, not a point.
Nothing closes, and no smoothness condition applies to the leaf.

What replaces it is exact. For any horizon function with a simple zero at $r_+$, the
curvature of the leaf's profile curve at its vertex equals the surface gravity $\kappa =
f'(r_+)/2$ — verified for Schwarzschild, where it is $1/4M$ with osculating circumference
$8\pi M$, and for Reissner–Nordström, where it is $(r_+-r_-)/2r_+^2$ (test 104). The
periodicity itself remains inherited: it follows from regularity of the Euclidean section at
the origin of its polar plane, which is standard, and the framework's contribution is to
locate the plane and to supply $\kappa$ as a flat-space profile curvature. The radial axis of
that plane is an exact leaf quantity, being both the proper radial distance within the leaf
and the arc length of the profile curve.

This removes the tension recorded in Paper III between the one-sided horizon boundary and the
cap: the leaf does not close, so the boundary statement stands unmodified.

**2.2.7 Priority.** That the metric determines the second fundamental form on the
nondegenerate branch is the classical Beez–Killing rigidity theorem (Beez 1876; Killing 1885;
see Chen 2013). Statements in the published set suggesting the algebraic reduction is new
should be read as qualified accordingly. What is not classical is the complementary
direction: the determining formula $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ is
defined for every metric on $\{\det\mathbb M > 0\}$ and satisfies the Gauss equation there
whether or not the metric is realisable. Rigidity gives uniqueness for an immersion assumed
to exist; this gives a canonical candidate for every metric, and that is what makes
realisability an operator on metrics (MP §3).

---

## 3. Rotation

The leaf is the matter proper-time level set. Such a level set exists only if the matter
congruence is hypersurface-orthogonal, and rotation is what threatens that condition. This
section establishes what rotation does and does not cost.

### 3.1 The criterion and the threading theorem

A leaf exists if and only if the defining congruence is hypersurface-orthogonal. For geodesic
dust the vorticity propagation law is linear and homogeneous in $\omega$, so $\omega = 0$ is
an exact invariant: a congruence set up irrotational remains irrotational at all times,
without approximation (test 85).

This is a statement about an evolution equation and does not by itself establish that a
foliation survives in a spacetime containing a rotating source.

### 3.2 Frame dragging costs slip, not shape

In a Lense–Thirring field the natural stationary candidate fails: static observers have
$\omega \neq 0$ (test 86, P2), with the frame-dragging rate computed by two independent
routes (P1). What rotation costs is an **azimuthal slip** — circulating matter tilts the
registration of proper time against the advance direction — and this is a registration effect
rather than a deformation of the leaf (P6). Rotation reaches the leaf's geometry only at
$O(J^2)$ (P7).

### 3.3 The congruence exists and is unique

Solving the Hamilton–Jacobi equation in the Lense–Thirring field produces a geodesic dust
congruence that is exactly irrotational, component by component and at all orders rather than
to the working order (test 87, P3). The driftless congruence is not closed (P4), so the
result is not an artefact of the ansatz.

The construction left an integration constant free. That constant is genuinely unconstrained
at $O(J^2)$, and the congruence is unique (test 92, P1). This matters because the leaf is the
congruence's level set: a non-unique congruence would give a non-unique leaf.

### 3.4 What the leaves carry

The leaves constructed in §3.3, rather than the $t = \mathrm{const}$ slices of the same
spacetime, are the objects the framework selects; the latter are the ZAMO slicing, whose
congruence is not geodesic and whose slices are therefore not proper-time level sets.

At $O(J^0)$ the leaf regresses to Painlevé–Gullstrand (test 95, P1). At $O(J)$ frame dragging
is present in the leaf but is curvature-free — vector content, hence gauge (P2). Curvature
appears at $O(J^2)$ (P3), and the induced metric is then of rank two, with the departure from
a pure graph isolated to a single component (P5). The rotating-leaf coefficients fall as
$r^{-4}$, so the ball average scales as $L^{-3}$ and vanishes: no homogeneous shear, and no
contact with the exclusion of §4 (test 97).

### 3.5 An exact exclusion

Sections 3.1–3.4 treat vorticity perturbatively. Van Stockum's rigidly rotating dust is an
exact solution with rotation at full strength and no expansion parameter. Its vorticity is
exact and nonzero everywhere (test 90, P2), and the exclusion is uniform: no region
approaches admissibility (P5). The exclusion criteria were checked for redundancy and are
independent, one being strictly stronger (P4).

Rotation is therefore neither free nor fatal. Configurations whose matter can be threaded by
an irrotational geodesic congruence are admitted, and the framework's own machinery
identifies which those are.

---

## 4. Inhomogeneity

**The Szekeres threshold.** Paper VI established that one closed quasi-spherical Szekeres
model is star-shaped about an interior point, hence a radial graph, hence admissible
non-perturbatively. The openness of that property is now quantitative: a dipole-amplitude
threshold $\delta_0$ is computed below which the slice remains a radial graph, with
grid-refinement and Lemaître–Tolman–Bondi-limit guards (test 89).

That computation was first carried out on a family of bases inherited from Paper VI in which
$g_{rr}$ degenerates at the equator, so the parametrisation fails there. The threshold was
recomputed on a regular closed base without the defect (test 91), and that is the value to
quote.

**The tie on general chart data.** The canal tie was originally established on the Szekeres
shell family along one axis of the chart dial, with the flow axisymmetric and $\ell \ge 2$
untested. It extends to general Möbius data, with the axisymmetric case recovered as
regression, the per-$\ell$ linear response and its multiplier computed, and the kernel
dimension at $\ell = 1$ scanned across the parameter plane (test 88). This is now the
Szekeres-specific instance of the general-base theorem of §2.2.3.

**Coarse graining.** Admitted tensor content leaves the coarse-grained background round. The
averaging lemma is verified as a scaling law with measured exponents, and the worked case
vanishes as $L^{-3}$ (test 94). Two controls establish that the test could have failed: a
homogeneous Bianchi mode does not average away, and an oscillating mode averages by
cancellation.

**The advance-rate gate.** The placement principle carried an obligation to reproduce the
known advance structure beyond the Oppenheimer–Snyder case. The lapse $\sqrt f$ of the static
family is verified by three independent routes, and the two candidate structures are found
incompatible in range: no constant reproduces the required behaviour (test 93, P1, P3). What
fixes $\sqrt f$ is the identification of the advance with proper time (P4).

---

## 5. Scope and kill conditions

The framework's prohibitions are stated in Paper I §7 and are unchanged. They are restated
here because §§3–4 extend the domain in which they apply.

**The dark-energy equation of state is exactly $w = -1$, with no free parameter.** The
tension $\sigma$ is constant because the embedding is non-dynamical and there is nothing to
evolve it; a constant energy density has $w = -1$ exactly, and a running $w$ would require
$\sigma$ promoted to a field with its own kinetic term, which the framework does not have
(test 29). The condition is stated model-independently, and that wording is load-bearing.

The present observational situation is genuinely contested. DESI DR2 baryon acoustic
oscillations combined with cosmic microwave background and supernova data give approximately
a $3\sigma$ preference for an evolving equation of state under the $w_0w_a$ parametrisation,
with $w_0 > -1$ and $w_a < 0$ (Abdul Karim et al. 2025); a Nature Astronomy analysis of DR1
and DR2 finds the preference does not diminish with DR2's larger statistical power and wider
redshift coverage; and the full Dark Energy Survey multi-probe analysis, combining growth and
geometric probes within a single survey, finds a deviation from a cosmological constant in
the range $2.3$–$3.2\sigma$ depending on which probe is omitted (Abbott et al. 2026).

Against this, the preference is not robust to reasonable variations of method. Replacing the
low-redshift DESI points with SDSS baryon acoustic oscillation measurements gives $w_0 =
-0.891 \pm 0.062$ and $w_a = -0.39^{+0.27}_{-0.23}$, consistent with $w = -1$ at $1.8\sigma$,
with $\Delta\chi^2 = -3.0$ for two additional parameters and hence no significant evidence
for evolution. Pre-recombination early dark energy, introduced independently as a candidate
resolution of the Hubble tension, suppresses the DESI evidence from $\gtrsim 3\sigma$ to
$\lesssim 2\sigma$ once the latest ACT DR6 and SPT-3G constraints are included, leaving a
quintessence-like component consistent at $1\sigma$ (Wang and Piao 2025). And the
parametrisation itself is under scrutiny: Nesseris, Akrami and Starkman (2025) argue directly
that the $w_0w_a$ form does not license conclusions about the equation of state's actual
behaviour.

The framework takes no position on which way this resolves, and its prediction cannot be
tuned either way. A model-independent determination that $w \neq -1$ refutes it. A
parametrisation-dependent preference, however significant within that parametrisation, does
not.

**The universe is closed, with round-$S^3$ spatial sections.** A hyperbolic geometry has no
surface realisation in $E^4$ even on a patch, by Cartan's theorem, so an open universe is
excluded, with flat as the marginal case (test 15). A robust measurement of negative spatial
curvature refutes the framework.

**Anisotropic homogeneous geometries are excluded.** A homogeneous but anisotropic leaf
carries order-one shear, which is not a small deformation of a round sphere and cannot be
realised as one (test 47). The rotating-leaf falloff of §3.4 was checked against this
condition and does not approach it.

**Spatial topology is simply connected.** Among compact spatial geometries only the round
$S^3$ is realisable in $E^4$: the three-torus and the other compact flat spaces have no
compact hypersurface there at all, and the spherical quotients are excluded by rigidity (test
55). A confirmed detection of cosmic topology refutes the framework.

**Gravitational waves are inherited, not native.** The leaf's own deformations are scalar, so
an independent tensor mode is not part of the native geometry. Gravitational waves are real
and unmodified, with the two polarisations general relativity gives; they ride on the leaf as
corrugations rather than smooth deformations (tests 60–62). MP Theorem B(3) is the
corresponding mathematical statement: there are no transverse-traceless Codazzi tensors on
$S^3$.

**A small-scale residual corrugation.** Corrugation slope is set by the square root of the
strain, which is negligible in the laboratory band and set by the tensor-to-scalar ratio
primordially. Paper IV finds no finite regularity ceiling, so the corrugation is a capacity
of the realisation rather than a wall, and the bound on $r$ floated in earlier versions is
retired there. What remains is a definite small corrugation, not a constraint on $r$.

One regularity remark bears on this. The flexible regime of isometric embedding, in which
every metric is realisable and no criterion has content, requires an unbounded multi-scale
cascade; physical tensor spectra are band-limited, so the leaf sits far above the flexibility
threshold (MP §9).

---

## 6. What is inherited

General relativity in full, including gravitational time dilation, light bending and the
equivalence principle, present in the inherited metric and not re-derived. Quantum field
theory in full. The Euclidean-section periodicity of §2.2.6. Reflection positivity for
interacting theories in four dimensions remains open, as it is for everyone.

---

## 7. Open

The vanishing locus of the third residual family's prefactor is closed by the curvature
identity of MP Proposition 6.4; a closed form for the second root of that family at second
order is not known, and is not a function of the base's principal-curvature invariants alone.
The amplitude half of the canal tie remains open as a class-independent statement: second
order rigidifies the extension without selecting it across classes. The equivariant
implicit-function bookkeeping for the full small-amplitude theorem has its elliptic half
settled and the composition-map obstruction cited rather than treated.

On rotation, angularly structured slip in a vortical configuration is not computed; the
isotropy result of Paper VI is a consequence of spherical symmetry rather than a general
claim. The Szekeres threshold is measured, not derived. The suite is perturbative in angular
momentum apart from van Stockum, so there is at present an exact rotating solution that is
excluded and none that is admitted.

---

## References

Abbott, T. M. C. et al. (2026). Constraints on dynamical dark energy from multiple probes in
the full Dark Energy Survey. *Mon. Not. R. Astron. Soc.* **548**, stag632.

Abdul Karim, M. et al. (DESI Collaboration) (2025). DESI DR2 results II: measurements of
baryon acoustic oscillations and cosmological constraints. arXiv:2503.14738.

Beez, R. (1876). Zur Theorie des Krümmungsmaasses von Mannigfaltigkeiten höherer Ordnung.
*Z. Math. Phys.* **21**, 373–401.

Chen, B.-Y. (2013). Riemannian submanifolds: a survey. arXiv:1307.1875.

Killing, W. (1885). *Die nicht-euklidischen Raumformen in analytischer Behandlung.* Teubner,
Leipzig.

Nesseris, S., Akrami, Y. and Starkman, G. D. (2025). To CPL, or not to CPL? What we have not
learned about the dark energy equation of state. arXiv:2503.22529.

Thrussell, J. (2026). The Einstein adjugate and the Codazzi obstruction: realizability of
Riemannian three-manifolds as hypersurfaces of Euclidean four-space.
[10.5281/zenodo.21978286](https://doi.org/10.5281/zenodo.21978286).

Wang, H. and Piao, Y.-S. (2025). Dark energy after pre-recombination early dark energy in
light of DESI DR2 and the latest ACT and SPT data. arXiv:2511.16606.

*Papers I–VI of this series, the numbered test suite, its index and the audit record are
deposited at [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118).*
