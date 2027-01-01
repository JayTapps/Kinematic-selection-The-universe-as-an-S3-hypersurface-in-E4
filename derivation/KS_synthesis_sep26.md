# Kinematic Selection

**The complete account.**

*Every result here is proved in the complete mathematical derivation, cited by
section. The derivation cites the tests, and `STATUS_LEDGER.md` gives each result's status. This document is
the story.*

---

# I. The postulate

**Spacetime is not fundamental.**

Space is flat Euclidean four-space with no time in it, and matter lies on its
proper-time level sets, three-dimensional hypersurfaces of it: the leaf. There is
one leaf, and the stack is its history *(Remark 2.6c)*. Lorentzian spacetime is
what Osterwalder–Schrader reconstruction returns from the Euclidean measure the
leaf carries. *§1.*

That is the whole postulate. From it, the derivation proves fifty-seven assumptions
standard physics takes as separate inputs across six groups — spacetime and
relativity, gravity, cosmology, black holes and thermodynamics, quantum theory,
and fields and particles (tabulated at the top of `KS_complete_mathematical_derivation_v4.md`
and `PROGRAMME_SUMMARY_sep26.md`). Everything below is forced by it, the advance first.

## The four-speed budget

In $E^4$ the unit norm is arc length, so a worldline's single datum is its tilt
$\alpha$ against the advance. Under the reconstruction's quarter turn in the plane
of the advance ($w = ic\,t$, $ds = ic\,d\tau$), the tilt continues to the rapidity
$\alpha = -i\eta$, turning Pythagoras $ds^2 = dw^2 + dx^2$ directly into
$c^2d\tau^2 = c^2dt^2 - dx^2$: $\cos\alpha = \cosh\eta = \gamma$,
$v = c\tanh\eta < c$, $u\cdot u = -1$, Einstein's velocity addition, the mass shell
$(m/E)^2 + (p/E)^2 = 1$ with $u_w = m/E$, and one complex null cone of $E^4$'s one
metric. **$c$ is units and universal**, and **light spends all of its budget in the
leaf and none on the advance** — $u_w = 0$, proper time frozen. $S^3$ and $H^3$ are
real forms of one complex quadric. *Proposition 2.1a, Remark 2.6a, §2.*

**Special relativity is not assumed. It is the budget under the quarter turn.**

## The arrow

The leaf advances along its normal, monotonically, from small leaves to large, and
none of that is assumed (Theorem 3.1). The reconstruction's evolution runs forward
only. Parallel copies of a convex leaf exist outward at every distance and focus
inward at a finite one, so the history has one end, on the small side. A nucleated
round leaf, continued through its equator, is at rest at nucleation and grows ever
after. Every rung of the ladder, the entropy among them, grows exactly when the
advance is outward. *§3.*

**And the arrow is not put in by hand.** Reflection positivity of the fermion
measure holds on the forward pole and fails on the backward one: forward gives
eigenvalues $(0,0,2w,2w)$, positive semi-definite; backward gives
$(0,0,-2w,-2w)$, never. **If the orientation were gauge, both would work.** *§4b.*

There is a second arrow, from a different direction, in §V. They point the same
way.

## What reconstruction gives back

The Euclidean measure on the leaf is reflection-positive for scalars of every mass,
spinors and photons. OS reconstruction returns a Hilbert space, a positive
Hamiltonian, and the Poincaré group. **Lorentz invariance is an output, not an
input** — the postulate supplies a flat ambient and the leaf, the leaf's advance is
forced, and the group comes out. *§4, §4a.*

# II. The two conditions

A leaf family exists only if two things hold, and neither is negotiable.

## Condition (A) — the advance must be irrotational

A congruence admits orthogonal hypersurfaces if and only if its vorticity
vanishes. That is Frobenius. **Rotating cosmologies are excluded outright** — not
by dynamics, but because there is no leaf family for them to be a history of.
*§7.*

Van Stockum and Gödel both fail it, at every point. *§26, §27.*

Irrotational congruences can be constructed where they exist, by
Hamilton–Jacobi. *§9.*

## Condition (B) — the leaf must embed

**Not every Riemannian three-metric is a hypersurface of $E^4$.** This is where
the content is.

*The two conditions are stated together in §6, and each is closed off in a summary
— Condition (A) at §10, Condition (B) at §20.*

## The threading theorem

**A congruence that threads the leaf does not rotate it.** That is what makes
frame dragging compatible with Condition (A), and it is proved before any
particular spacetime is examined. *§8.*

# III. Realizability

## The criterion

Write $\mathbb M$ for the Einstein-tensor form of the curvature. The Gauss
equation of a hypersurface immersion is
$R_{abcd} = K_{ac}K_{bd} - K_{ad}K_{bc}$, and in three dimensions it **solves**:

$$\mathbb M = \operatorname{adj}K, \qquad K = \pm\sqrt{\det\mathbb M}\;\mathbb M^{-1}.$$

The second fundamental form is determined by the metric, up to one sign. **So
Codazzi becomes a condition on $g$ alone**, and it
is overdetermined: Codazzi has nine components, four of them identities, so it imposes five
genuine conditions per point; its symbol has rank 2, an excess of three per point (`test_325`).
*§11.*

## Why three dimensions

A Riemannian $n$-manifold has $n^2(n^2-1)/12$ curvature components against
$n(n+1)/2$ components of $K$. The difference is $n(n-3)(n+1)(n+2)/12$, **zero if
and only if $n = 3$.**

| $n$ | curvature | $K$ | Gauss is |
|---|---|---|---|
| **3** | **6** | **6** | **square** |
| 4 | 20 | 10 | overdetermined |
| 5 | 50 | 15 | heavily so |

**Three dimensions is the unique case in which Gauss is square, and that is why
it can be solved at all.** *Remark 34.2a.*

**And it is why the classical literature stops above it.** Thomas needs
$\operatorname{rank}b \ge 4$ for Codazzi to follow from Gauss — impossible at
$n=3$, where the rank is at most three. Vilms and Chow need $n \ge 5$. Cartan and
Dajczer–Jimenez–Vlachos need $n \ge 5$. And $\dim\Lambda^2V = n$ only at three,
which is why the bivector methods degenerate there.

> **Above three dimensions Gauss obstructs and Codazzi is redundant. At three,
> Gauss does not obstruct and the obstruction moves to Codazzi. The criterion has
> content exactly where the classical machinery does not reach.** *Remark 34.2b.*

**And three in four is where the leaf's shape drops out of the ambient field.** The trace of a free field of
$E^{n+1}$ on a closed hypersurface has precision twice the half-sum of its two Dirichlet-to-Neumann maps, and the first
heat coefficient of that half-sum's square carries the factor $n - 3$. So on every closed leaf of $E^4$ it is the
conformal Laplacian's coefficient, and the leaf's extrinsic shape enters nowhere. *Theorem 112.7.*

**The root of these facts is one count.** A hypersurface of $E^{n+1}$ turns within itself in $\binom n2$ ways and tilts
its normal in $n$, and the two are equal only at $n = 3$; the facts above are that equality read in different places
*(paper S7)*. The reason behind Theorem 112.7 holds in every dimension: the half-sum's inverse is twice the ambient Green
function, which has no logarithm on the diagonal, so the heat trace of its square has no $t^{-1/2}$ term for any shape
in any dimension; for odd $n$ that term is the curvature term of order $(n - 1)/2$, the first one only at $n = 3$,
which is why the leaf's shape drops out exactly there. On a hypersurface of a curved four-manifold with $-\Delta + V$
the $t^{-1/2}$ coefficient is $(1/8\pi^{3/2})\int_\Sigma(\bar R/6 - V)\,dV$. *Theorem 112.7a.* **Gravity counts the same
way.** Run the stack in $E^{d+1}$ with every rule kept, and $G$ from the action over $G$ from the energy is
$\frac{(d-2)(2d-3)}{2d}\,r(d)$: turns against tilts, one nat per mode, Archimedes' sphere and the leaf as a group, each
factor one only at $d = 3$, so **there is one Newton constant only in three dimensions** *(Remark 34j.12, row 202,
`test_695`, `test_696`)*; and the bathtub value of $\sigma$ is rational only at $d = 3$, for every $d$ *(row 195)*. **The leaf's two
ceilings**, its measure's and its shape's, have the ratio $(2d-3)(d+1)^2/48$, one only at $d = 3$; there, setting them equal
gives $G\Lambda^2 = 6\pi$ and $\sigma = \tfrac94$ *(Proposition 34j.13, row 210, `test_722`)*. The stretch quantum is massless only at
$d = 3$ *(row 44, `test_717`)*. Five quantities that can be computed in every dimension are one there and nowhere else *(§71.5)*.

## The branch

The sign is a real ambiguity and it is avoidable. Set
$P = \operatorname{adj}\mathbb M = (\det K)K$: **polynomial in the curvature, even
under $K \to -K$, regular where $\det\mathbb M = 0$, positive definite exactly
when $K$ is definite.** The criterion becomes

$$2(\det\mathbb M)\,\mathrm{Cod}(P)_{abc} = (\nabla_a\det\mathbb M)P_{bc} - (\nabla_b\det\mathbb M)P_{ac},$$

**equivalent to Codazzi wherever $\det\mathbb M > 0$** — which includes the
indefinite branch, since $\mathrm{Sol}^3$ has signature $(+,-,-)$ and
$\det\mathbb M = +1$. *Remarks 11.4c–f.*

**The double adjugate and this clearing of the root are Thomas's, 1936.** What is
added is the tensor form — and the reason it matters is that **you cannot take
the principal symbol of a resultant system**, which is what Thomas leaves it as.
*Remark 11.4g.*

**And the sign field is globally orientable.** Thomas §9: the signs can be chosen
continuously on a simply connected domain, fixed by one choice at one point. His
§11 gives conditions **necessary and sufficient** for type $\ge 3$ over a simply
connected space. **$S^3$ is simply connected**, so the criterion certifies
**global** realizability, not merely local immersion. *Remark 11.4h.*

## The operator

$F$ is third order, and its principal symbol composes the Codazzi symbol, the
inverse of $D(\operatorname{adj})$, and the linearised curvature symbol. The
middle factor is invertible exactly when $\det\mathbb M \neq 0$ —
$\det D(\operatorname{adj})_K = -2(k_1k_2k_3)^2$, **signs irrelevant**, so the
whole analysis extends to indefinite $K$.

**Rank exactly 2 at every non-degenerate $K$ and every covector, and the kernel is the linearised
immersions':** the diffeomorphism directions plus the normal direction $K$, on both branches (MA Theorem C). At a
given covector the kernel is the conformal direction iff $P_\perp KP_\perp$ is a multiple of $P_\perp$, and at every
covector iff $K \propto g$. *§13, §88.*

**And the split is York's:** $6 = 2 + 3 + 1$. **The kernel is $3+1$ and the image sees transverse-traceless only.**
Rank and kernel are not two computations — they are one decomposition.

**The symbol is injective on TT at $\xi$ iff $\xi^{\mathsf T}(\sigma_1g - K)\xi \ne 0$**, so the transverse-traceless
slice serves exactly where the first Newton tensor $\sigma_1g - K$ is definite: everywhere on the convex branch, and
on the indefinite branch iff $k_1 + k_2$ and $k_2 + k_3$ share a sign. $F$ is injective modulo the linearised immersions
everywhere and elliptic modulo diffeomorphisms alone nowhere (§92, `test_332`). The realizable set is **meagre**,
with empty interior in $C^{k,\alpha}$, $k \ge 4$, because meagreness needs only $DF_g \ne 0$, which the rank-2 symbol
gives everywhere. *§26a, §88.*

**The Baire step needs no exhaustion** — a relatively closed set with empty relative interior is nowhere-dense
automatically. An exhaustion bounds the ellipticity ratio, which is a different job.

**Meagre, and near every convex leaf a manifold.** Near the round metric and near every strictly convex realizable
metric the realizable set is a smooth Banach submanifold, with Ebin's slice a chart modulo diffeomorphisms; there
$J \le 2\pi^2$ with quantitative $H^2$ stability, equality exactly on the realizable metrics, and $DF$ is coercive off
umbilics. On every closed hypersurface $J \ge 2\pi^2(1 + g)$ in the Heegaard genus, so $J < 4\pi^2$ only for $S^3$.

**$J$ measures how flat the filling is.** Fill a convex-branch metric in along its fourth direction with a cone of curvature
at least zero. Gauss–Bonnet–Chern gives the filling $2\pi^2$ less its curvature, and where the filling is pressed flat against
the leaf its boundary term is at least $J$'s own. So $J \le 2\pi^2$ for every metric with a tight filling, reached only when the
filling is flat $E^4$ and the leaf fits. On the indefinite branch, which holds no closed leaf, $J$ has no upper bound.
*§111, §111.9.*

**And the $P$-equation has the same symbol up to a nonzero factor**: rank 2, the same kernel, TT-injective exactly
where $F$ is, so meagreness carries across unchanged. **What it does not fix is the degeneracy**: on realizable
metrics both sides carry $\det\mathbb M$ or its gradient, so both vanish identically at $\det\mathbb M = 0$ and the
equation says nothing there. Where $\mathrm{rank}\,\mathbb M = 2$, which no realizable metric reaches, it is a genuine
first-order condition. *§91.*

## The radial graph

**The scalar sector has an exact description.** A leaf written as a radial graph
over $S^3$ satisfies an exact identity relating its profile to the induced metric,
and **the identification "scalar sector = radial-graph class" is proved**, not
assumed. *§12.* **This is what makes the scalar side of the mode taxonomy
computable at all.** *The class also contains embedded indefinite leaves:
$r = 1+\varepsilon\cos2\chi$ is indefinite on an equatorial band for $\varepsilon > 1/5$
(`test_255`).*

## Corrugations

Codimension one cannot carry tensor content smoothly — the symbol excludes TT from
the kernel, so a smooth leaf has no gravitational waves. **They ride as
corrugations**: normal displacements $f$, with induced perturbation
$h = \nabla f\otimes\nabla f$. *§17.*

**Two conditions on them.** The **causal ceiling** $\lvert\nabla f\rvert < 1$,
which is not a postulate but the spacelike condition — beyond it the reconstructed
metric is not Lorentzian. And **tensor content requires $\ell \ge 2$**. *§18, §19.*

**The rough object is the embedding; the smooth object is the metric.** That is
Nash–Kuiper, and **meagreness is what forces it**: if smooth embeddings were
generic, no corrugation would be needed. **Two halves of one statement.**

**And the ceiling bounds the flexibility rather than removing it.** With
$h = s^2/2$ and $s < 1$, maximum strain $1/2$. Standard Nash–Kuiper lets the
gradient grow without bound; this does not.

# IV. What is selected

**The round three-sphere. By three routes, from three fields, with no shared
premise.**

## The exclusion atlas

| geometry | sectional curvatures | fails on |
|---|---|---|
| $S^3$ | $(\tfrac14,\tfrac14,\tfrac14)$ | **realizable** |
| $\mathrm{Nil}$ | $(-\tfrac34,\tfrac14,\tfrac14)$ | the criterion |
| $\mathrm{Sol}$ | $(-1,-1,1)$ | **Codazzi** — $\det\mathbb M = +1 > 0$, not degenerate |
| $\widetilde E(2)$, $\mathbb R^3$ | $(0,0,0)$ | degeneracy |
| $H^3$ | negative | §14 |
| $T^3$ | — | §16 |

**$\mathrm{Sol}$ is the instructive one:** non-degenerate, and excluded by the
criterion itself. *§27a.*

**And no compact leaf can be everywhere degenerate** — at the point farthest from
the origin the body is supported by a sphere, so $\det\mathbb M > 0$ somewhere.
*§26a.* **Non-unimodular Bianchi is excluded by proof**, not by sampling.

**Homogeneous anisotropy is excluded separately**, and it is the exclusion that
carries the strongest observational weight: an order-one homogeneous shear would
break the framework. *§15 — and §34g gives a second, independent reason.*

## The isoparametric classification

If any ambient-harmonic function is constant on the leaves, $C = F(a)$, then
$F'' + F'\Delta a = 0$, so $\Delta a = B(a)$ — **which with
$\lvert\nabla a\rvert = 1$ is the isoparametric condition.**

**Segre and Levi-Civita classified those:** hyperplanes, spherical cylinders,
round spheres. **Only the last has $\det K \neq 0$.**

**And the hypothesis is weaker than umbilicity.** Umbilic implies CMC — Codazzi
contracts to give it — but isoparametric needs only CMC. **The classification does
more work than the umbilic filter, and covers geometries the atlas never
enumerated.** *§26b.*

## The shape of the realizable set

**Meagre and connected.** Huisken's volume-preserving mean curvature flow
contracts the convex realizable set to the round metric, constructively.
Linearising, $\dot\varepsilon = -[\ell(\ell+2)-3]\varepsilon/R^2$: **every
$\ell\ge2$ mode decays, $\ell=1$ is neutral and those are the translations,
$\ell=0$ is the volume constraint.** *§26c.*

**Meagre and connected are compatible.** A line in the plane is both.

**The cross curvature flow is not an equal alternative** — it needs definite
sectional curvature, which on Bianchi IX fails at $e = 0.2071$, a basin of about
21% anisotropy. **Connectivity rests on Huisken.**

**Neither flow reaches the indefinite branch.** *The branch is populated by embedded
leaves: the peanut and dumbbell profiles, §26a's non-convex profile, and the radial graph
$r = 1+\varepsilon\cos2\chi$ for $\varepsilon > 1/5$ (`test_255`, `test_267`). On a closed
leaf an indefinite region always sits behind a degenerate locus, and one explicit
realizable path from the round sphere crosses it. Every embedded leaf joins the round one through
leaves, and every KS leaf does so along its own history (§26c, row 67).*

**Two windings sort the leaves.** Each chiral half of a leaf winds a whole number of times against $S^3$'s own frame. The
difference is the Gauss map's degree, and the sum is read from the metric alone, because $K$ cancels from it. Leaves join exactly
when both agree, and realizable metrics on $S^3$ exactly when the sums do. Cartan's leaf, $(9, 1)$, joins the round one by no path. *§26c, `test_761`.*

**The criterion crosses the seam.** On an ordinary seam $\det\mathbb M$ is a perfect square, so its root passes straight through zero and
changes sign, and the leaf goes with it: $F = 0$ off the seam and $\mathrm{rank}\,\mathbb M \le 1$ on it are enough, with no matching
condition. *§26d, row 68, `test_760`.*

**Nearly a leaf is near a leaf.** $F$ is the whole curvature of the tangent and normal taken together, so small $F$ is a nearly flat frame, and
the distance to a leaf is at most a constant times $F$; a convex leaf with nearly even density is nearly round. *§113.5, row 78, `test_764`.*

**The machinery reaches the indefinite branch — the symbol, $P$, meagreness and
Thomas's type-3 theorem all work there — and so do the examples. The flows do not.**

## The classical trichotomy

**Beez–Killing:** rank $\ge 3$ is locally rigid. **Sbrana and Cartan** classified
the complement: the deformable nowhere-flat hypersurfaces at $n \ge 3$ have **rank
exactly two**, in four classes.

| rank | classical status | our locus |
|---|---|---|
| 3 | **rigid** | the non-degenerate branch |
| 2 | **Sbrana–Cartan**, deformable | **the degenerate locus** |
| $\le1$ | flat | excluded for compact leaves |

> **The deformable hypersurfaces are exactly those on the degenerate locus. The
> classical trichotomy and the branch structure are the same trichotomy.** *§26b.*

**A closed leaf has none of the four.** A rank-two region is ruled by straight lines of $E^4$, and an endless straight line does not fit in a
closed leaf, so every ruling ends off the degenerate locus and brings $K$ in with it. A closed leaf cannot bend; the one freedom is a mirror
flip across a flat region that cuts it in two. *Theorem 39.3a, row 79, `test_762`.*

# V. The gravitational action, and its thermodynamics

## The ladder

The four quermassintegrals $\int\sigma_k(K)\,dV$ of the enclosed body **are** the
four terms of the four-dimensional Lovelock series.

| $k$ | rung on $S^3(a)$ | term | parity |
|---|---|---|---|
| 0 | $2\pi^2a^3$ | cosmological | even, bulk |
| 1 | $6\pi^2a^2$ | **Gibbons–Hawking–York** | **odd, boundary** |
| 2 | $6\pi^2a$ | **Einstein–Hilbert** | even, bulk |
| 3 | $2\pi^2$ | **Gauss–Bonnet** $= 2\pi^2\chi$ | **odd, boundary** |

**The ambient is flat, so the bulk vanishes and the entire gravitational action of
the enclosed region sits on its boundary.** *§34a.*

**And they are not four coincidences.** They are the coefficients of the Steiner
polynomial of the normal displacement:

$$\frac{d}{da}\int\sigma_k\,dV = (k+1)\int\sigma_{k+1}\,dV,$$

**pointwise in the principal radii, so true for any convex body.** *§34b.*

## Why exactly four

**Hadwiger** classifies the continuous rigid-motion-invariant valuations on convex
bodies as the intrinsic volumes — **there is no fifth valuation available to be a
rung.** **Lovelock** terminates at Gauss–Bonnet in four dimensions. **And odd
boundary dimension admits no logarithmic conformal anomaly.**

**Three fields, three arguments, no common premise.**

## The parity grading has a mechanism

Two asymptotic expansions carry a domain's geometry: the **heat-kernel trace**, in
integer powers of $t$ with **bulk** coefficients, and the **heat content**, in
powers of $\sqrt t$ with **boundary** coefficients. Under the diffusion bridge
$\delta \sim \sqrt t$, the Steiner exponents map as $\delta^k \to t^{k/2}$:

**even rungs → integer powers → bulk; odd rungs → half-integer → boundary.**

> **The parity grading is that split.** *§34i.*

**And it separates two ladders that are easy to conflate.** The heat-kernel
coefficients $a_0, a_1, a_2$ give the **couplings** — a cosmological term, $G$, the
conformal anomaly. The quermassintegrals give the **action terms**. **They meet at
the boundary, which is why in a flat ambient the whole action is a boundary term.**

## The first law is the chain rule

With the area law and the surface-gravity temperature,

$$E = \int T\,dS = \frac{3\pi a}{2} = \frac{1}{4\pi}\int\sigma_2\,dV .$$

**The energy lands on the Einstein–Hilbert rung.** Nothing required the integral to
produce a ladder element.

$$F = E - TS = \frac{1}{8\pi G}\int\sigma_2\,dV,$$

**the intrinsic Einstein–Hilbert action.** And $TS = F$ here, so $E = 2F$ — **the
Legendre transform**, and the standard Euclidean relation: Gibbons–Hawking gives
$I_E = \beta F$, and for Schwarzschild $I_E = \beta M/2$ so $E = 2F = M$. **The
ladder produces that structure with no black hole present.** *§34f.*

**And the temperature is not an input.** From the chain rule,

$$T = \frac{dE/da}{dS/da} = \frac{3\int\sigma_3}{2\pi\int\sigma_2} = \frac{1}{2\pi a} = \frac{\kappa}{2\pi}.$$

**The topological rung over the Einstein–Hilbert rung, equalling the surface
gravity by an entirely different route.** And $\int\sigma_3 = 2\pi^2\chi$ always,
so **the numerator of the temperature is topological and cannot vary.**

| rung | role |
|---|---|
| $\int\sigma_0$ | volume |
| $\int\sigma_1$ | **entropy** |
| $\int\sigma_2$ | **free energy**, and $E = 2F$ |
| $\int\sigma_3$ | sets **temperature** |

**The parity grading maps onto the thermodynamic roles** — and it was derived from
the behaviour of $\sigma_k$ under $K \to -K$, long before any thermodynamics.

**The scalings are dimensionally automatic.** What is not: that $E$ lands on a
rung, that $T$ is independently reproduced, and that the role assignment is
forced.

**And the last chain-rule step reads $dE/da = 3\pi\chi/2$: the energy grows linearly
at a rate fixed by the Euler characteristic.**

**The energy is the price of a shared bit.** In OpenAI's Euclidean tensor geometry a
label shared among sites costs the first intrinsic volume $V_1$ of their convex hull,
and for every convex leaf $V_1 = \frac1{4\pi}\int\sigma_2\,dV = E$, with coefficient
one. Shape is free, $E = \tfrac{3\pi}2\bar h$; $TE = \tfrac34$ for every convex leaf;
on a time-symmetric leaf the price is $2GM$; and the price is heard, being the leaf's
first heat-trace coefficient, $\mathrm{Res}_{s=1/2}\,\zeta_\Delta = \text{price}/6\pi$.
*Proposition 34f.8, row 184, `test_683`, `test_684`; paper G2.*

## The second law

**Monotone Hadwiger** classifies the monotone invariant valuations as the
nonnegative combinations of intrinsic volumes. Outward displacement grows the
body, so **every rung is non-decreasing.**

> **The second law is a classification theorem of convex geometry.** *§34h.*

**Huisken decreasing the area is not a violation.** That flow preserves volume and
is **not time evolution** — the advance is. **The flows that converge to the sphere
are proof devices; the physical evolution grows.**

**And this is the second arrow**, independent of §I's. They point the same way.

## Selection, thermodynamically

$$F = \frac{1}{8\pi G}\int\sigma_2 \iff \Big(\int\sigma_2\Big)^2 = 3\int\sigma_1\int\sigma_3,$$

**the Alexandrov–Fenchel equality case, which holds only for the ball.** On the
Minkowski sum of a ball of radius $r$ with a segment of half-length $t$, the
deficit is $64\pi^2t^2$, **zero exactly at $t=0$.** *§34g.* The first
Alexandrov–Fenchel inequality $W_2^2 \ge 3W_1W_3$ is proved at every amplitude in
canon (*§104*, `test_3017`, `test_3019`, `test_3020`), where every rung's gradient is
conserved by Noether's second theorem (row 177), both deficits have TT Hessian
$\tfrac34(n^2-1)^2$ (row 178), Alexandrov–Fenchel is the Steiner quartic's Newton
inequalities with the round leaf its fourfold zero (*Remark 34g.6*, row 168), and
the Gauss map is a degree-one Skyrme field whose bound is saturated only on the
round leaf (*Remark 34g.7*, row 174).

> **The free energy exceeds the Einstein–Hilbert rung on every non-round convex
> body. The round leaf is the unique one where they agree.**

**And the ladder's inequalities are the classical ones:** the classical Minkowski
inequality reads
$\int\sigma_1 \ge 3(\int\sigma_3)^{1/3}(\int\sigma_0)^{2/3}$ here, with equality on
the sphere.

## The cosmological constant, and the equation of state

**The tension does not gravitate.** The tension's stress is $-\sigma g_{ab}$ with
$w = -1$, but its sweep counts $E^4$ distance — a boundary term in the leaf's
history — and drops out of the field equations *(Proposition 34k.7, row 59,
`test_653`)*. Gravity is matter denting the leaf against the tension
($G = 3/2\sqrt\sigma$), with mass setting the volume element through $\mathrm{tr}\,T$
while light does not *(Remarks 34k.8–34k.9)*. **The observed cosmological term is
the reflection leaf's well**, $\Lambda_{\rm obs} = 3/\ell^2$ with $w = -1$ exactly
and $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$ *(§50, §70.1, rows 4, 129)*; what sets
$\ell$ is the problem standard physics shares *(row 24, §X)*.

**The term is required.** A closed leaf that only goes forward would stop without
it, so it has to be there and to be positive, and what the leaf holds caps $\ell$:
$\ell < 3\sqrt3\,GM$ for matter *(Proposition 5.8, row 209, `test_724`)*. In general
relativity its presence and its sign are both choices.

$$w = -\frac{3\int\sigma_3\int\sigma_0}{\int\sigma_1\int\sigma_2} = -\tfrac13 ,$$

**a ratio of rungs, and the curvature contribution of a closed universe** —
$\rho \sim a^{-2}$. *It should be: $E$ and $V$ are pure geometry of a round
$S^3$.* **A consistency check, not a prediction, and not a dark-energy claim** —
dark energy is $w = -1$ and comes from the reflection leaf's well.

**The per-rung ladder $w_k = -1 + k/3$ gives $-1, -\tfrac23, -\tfrac13, 0$**, with
$k=2$ the entry above. **The rungs cannot mix under rescaling, which is what
protects $w$ against renormalization.** *§34c, §34d.*

# VI. The measure

## The ceiling is derived, and it forces the tension

The corrugation is a **four-dimensional** field. Integrating out the frequency
gives the equal-time correlator $1/2\sigma\lvert\mathbf k\rvert$, hence

$$\big\langle\lvert\nabla f\rvert^2\big\rangle = \frac{\Lambda^4}{16\pi^2\sigma},
\qquad
\Lambda_{\rm ceiling} = \big(16\pi^2\sigma\big)^{1/4}.$$

**The heat-kernel cutoff at which the induced Newton constant is right is
$\sqrt{6\pi}$. At $\sigma = 9/4$ the ceiling gives exactly that number.** Read
backwards, $16\pi^2\sigma = 36\pi^2$:

$$\boxed{\sigma = \tfrac94 .}$$

> **Two independent conditions, one number, nothing tuned, a clean rational.**
> *§34j.*

**Counting the modes under the step wall gives the exact same $G$** *(Remark 34j.11,
row 165, `test_659`)*. Chamseddine–Connes's mode count $N = X^4/16a$ gives
$G = 6\pi/\Lambda^2$ — half Route 2's zero-point sum, matching the ladder ratio
$E/F = d - 1$ uniquely at leaf dimension $d = 3$ and strictly mass-blind.

**And the identity is purely Euclidean** — both sides computed before any
continuation, so no translation across the OS axis is involved.

**The leaf size cancels identically**, not asymptotically: the $S^3$ eigenvalue
cancels against the propagator, and $K = \Lambda a$ against
$\mathrm{Vol} = 2\pi^2a^3$ leaves nothing.

## Gravity is induced

With matter present the corrugation operator is
$-\partial_i\big((\sigma\delta^{ij} - T^{ij})\partial_j\big)$, the sign the action gives — **which is
Laplace–Beltrami for a metric.** $T$ does not add a term; **it defines the
metric**, $g_{ij} \simeq (\delta_{ij} + T_{ij}/\sigma)/\sigma$. Matter stiffens the advance and slackens the leaf, as for any string
or brane carrying matter *(Proposition 34k.1, `test_794`)*.

**The heat kernel of Laplace–Beltrami for any metric gives
$(c_1\Lambda^2)\int\sqrt g\,R_g$ with $c_1$ universal**, so $1/16\pi G$ is the same
with or without matter.

**Varying the induced action directly yields Einstein's equations** *(Theorem 34k.10,
row 175, `test_669`)*. Integrating out $f$ gives
$$I_E[g, \Phi] = \sigma\,\mathrm{Vol}_{E^4} - \frac1{16\pi G}\int\sqrt g\,R - \frac1{8\pi G}\oint\sqrt h\,K
+ \int\sqrt g\,\mathcal L_{R^2} + I_E^{\rm matter}, \qquad G = \frac{6\pi}{\Lambda^2},$$
and stationarity in $g$ returns
$$G_{\mu\nu} + \Lambda_{\rm obs}\,g_{\mu\nu} = 8\pi G\,T_{\mu\nu} + O(R/\Lambda^2),$$
with $\sigma\,\mathrm{Vol}_{E^4}$ dropping out as an $E^4$ boundary term *(Proposition
34k.7)*, $\Lambda_{\rm obs} = 3/\ell^2$ from the reflection leaf's well, the
curvature-squared terms $O(R/\Lambda^2)$ ($6\times 10^{-80}$ at nuclear density)
vanishing identically on every vacuum solution, and continuation giving $I_E = -iS_L$.

**The sign is $i^2$.** A bend is one derivative along the advance, $K = \tfrac12\partial_sg$, and the quarter turn puts one $i$ on each. The
action's slope per unit advance, $\sigma W_0 - W_2/4\pi G$, is Route 2's zero-point sum with those two $i$'s, for a leaf of any shape
and only at $G\Lambda^2 = 6\pi$, so one sum gives the volume term and the curvature term. **The entropy gives the same:** each mode
under the step wall carries one nat in the curvature term on average, and the induced action is $-S_{\rm modes}$, attractive. On a
closed leaf the action per unit advance is $0 - TS = -F$. *Theorem 34k.10's proof, Remark 34j.11, row 201, `test_723`,
`test_694`.*

> **One metric. Matter does not source it; matter is in it. The theory is not
> bimetric and the self-consistency question closes by construction.** *§34k.*

**"$\langle T\rangle$ sources $h$" is the semiclassical picture and does not
belong here.** In an induced theory the dynamics come from varying the effective
action.

**The stretch has a quantum.** The leaf's area is a square root, and written out it is the stationary value of the
Polyakov form over the leaf's own metric $\gamma$, so the measure already integrates $\gamma$ and nothing is added. The
corrugation pairs give $\gamma$ the Einstein–Hilbert term, and its transverse-traceless mass, the tension's pinning minus
the pairs' zero-point energy, vanishes because they are one quantity (W1 Corollary 5.3). The TT propagator is
$32\pi G/k^2$: the stretch quantum, a corrugation pair bound into one packet, which OS reconstructs as general
relativity's graviton. Free pairs are a branch cut above it, the two-corrugon continuum (`test_262`), and they alone
could not carry the binary pulsars' power, GW170817's speed or Newton's $1/r$ (`test_707`, `test_708`; Remark 34k.4).

**Classical radiation is its coherent state.** It follows the induced action's Euler–Lagrange equation: general
relativity, the quadrupole formula, the same $G$. The analogue is exact: the pole is the corrugated leaf's
quasiparticle, as the phonon is a crystal's.

**Weinberg–Witten does not apply.** Its theorem needs exact Lorentz invariance; here Lorentz invariance is
reconstructed below the wall and broken at order $(E/\Lambda)^4$ by the Hurwitz lattice (§109.4).

## The light cone, and what matter does to it

Continuing the kernel, $\tau \to it$, gives the dispersion
$(\sigma-T^{\tau\tau})\omega^2 = (\sigma\delta^{ab}-T^{ab})k_ak_b$, hence

$$c^2 = 1 - \frac{T_{kk}}{\sigma} + \frac{T^{\tau\tau}}{\sigma} = \frac{\sigma - p}{\sigma + \rho} \le 1 \ \text{for static matter}.$$

**A direction-dependent speed set by the local stress, never above light's** (Carter's $T/U$) — a **medium**
effect, not Lorentz violation: no preferred frame, and the frame is set by whatever
matter is present. **The vacuum analogue of birefringence**, of order $10^{-79}$ at
nuclear density. *§34k.*

## The area law is a consequence

Free-field entanglement entropy across a surface is $\kappa A\Lambda^2$; induced
gravity gives $1/16\pi G = c_1\Lambda^2$. **The ratio is $\Lambda$-independent —
the same cutoff does both jobs.** *§34l.*

**The usual obstruction is absent for a reason that is the parity grading again.**
In induced-gravity models non-minimal coupling is needed to kill divergences in
$G$, and then the entropy is $S - Q$. **Jacobson and Satz: non-minimal couplings
affect the bulk but not the boundary couplings.** $\xi$ shifts $G$, a **bulk**
coupling; the entropy is a **boundary** quantity. **Here the cutoff is physical and
finite, so the divergence never arises.**

**Volume against area matters.** A thermal mode count gives volume — the $k=0$
rung; an entanglement count across a surface gives area — $k=1$. **The ceiling
regulates the entanglement sum; it is not a phase-space cell.**

## Field classes, vacuum uniqueness, and topology

| case | reflection positivity |
|---|---|
| static leaf, any mass, any coupling | **derived** (§4a.1) |
| expanding leaf, conformal coupling, massless; photons ($b_1 = 0$) | **derived** (dilation, §4a.2) |
| expanding leaf, any mass $m$ | **derived** (the turn in the advance plane, Liouville's wall $\mu^2e^{2u}$, Props 4a.2e–f, `test_652`) |
| de Sitter's weight on $S^4(\ell)$, any $m^2 + 12\xi > 0$ (massive inflaton) | **derived**, and **Bunch–Davies is the measure's only vacuum** (Prop 4a.2, Prop 4a.2g, `test_670`) |

**The corrugation is conformally coupled on the $S^3$ stack**: flat $E^4$ in $u = \ln a$ is $a^2$ times the cylinder,
and the $+1$ that gives the Einstein–Hilbert rung is the conformal term *(Remark 34l.3, `test_262`)*. On an expanding
leaf, massive fields are carried by the turn in the plane of the advance at every point, with the mass sitting in
Liouville's wall on the leaf *(Propositions 4a.2e–f, `test_652`, row 84)*. With de Sitter's weight on compact $S^4(\ell)$,
$-\Delta + M^2$ ($M^2\ell^2 = m^2\ell^2 + 12\xi > 0$) has no zero mode, so the measure's covariance is its unique
inverse — **Bunch–Davies** — and every $\alpha$-vacuum is excluded because it requires a second source at the antipode
*(Proposition 4a.2, `test_670`, row 183)*.

**And topology enters through $b_1$.** Harmonic one-forms number $b_1(\Sigma)$; on
$S^3$ that is zero, and the one-form spectrum $\omega^2 = (k+1)^2$ has a gap at
$\omega = 2$. **A zero mode would make the propagator diverge — an existence
failure for the measure, not a monotonicity failure.** *The gap is sharp:
Lichnerowicz gives $\lambda_1 \ge 3$ on the unit $S^3$ and the spectrum saturates
it, so by Obata there is no room to weaken the hypothesis.*

## Parameter counting

$a_0$, $a_1$, $a_2$ come from **one** heat-kernel expansion. **The cutoff is the
ceiling and the tension is forced.**

| | free parameters in the gravity sector |
|---|---|
| GR $+\Lambda+R^2$ | **three** |
| here | **zero** |

*A statement about counting in the gravitational sector.*
*§34m.*

## Orientation, and the shared $\mathbb Z_2$

**The branch flip $K\to-K$ is an orientation reversal of the leaf.
$\gamma_4P_L\gamma_4 = P_R$ is an orientation reversal of the spinor. They are the
same $\mathbb Z_2$**, and both are broken the same way: the branch by
$\det\mathbb M > 0$, the chirality by forward reflection positivity.

> **One orientation choice, surfacing as both the embedding branch and the fermion
> handedness.** *Remark 4b.3a.*

**This predicts no handedness.** Left and right are labels; no experiment
establishes an absolute one. **The content is the correlation** — the leaf and the
spinors cannot be oriented oppositely — and it is a consistency requirement.
*Remark 4b.3b.*

# VII. Horizons, collapse, rotation, placement

## Horizons and thermality

The static leaf caps at the horizon *(Theorem 28.2)*, and the cap is the Flamm profile's vertex, a smooth minimum.
**The leaf's curvature along the advance at its horizon is the surface gravity**, for a leaf of any shape *(Proposition 30.3,
`test_719`)*, and **every stationary
temperature is one over the circumference of the observer's Euclidean circle in the plane of the advance** — Hawking,
Unruh, Gibbons–Hawking, Deser–Levin ($T = \sqrt{T_U^2 + T_{GH}^2}$) and the hovering limit alike *(Proposition 30.1,
Corollary 30.2, §46, row 179, `test_3021`)*. An observer is warm exactly when the path closes. **The leaf and its horizon obey
one law, one dimension apart** *(Proposition 30.5)*, and the leaf's entropy, energy and temperature are averages of its observers'
horizons *(Proposition 34f.12, row 111, `test_720`)*. Under the leaf-frame wall an accelerated detector's total excitation is
finite, $a\tau_{\rm eff} \approx 2\ln(2\Lambda/a)$ *(Remark 4.3a, row 180)*. **Nothing closes**: the vertex is a smooth
minimum, the throat a two-sphere, and $Z$ the Euclidean cigar radius. *§28, §30, §46.*

## Collapse and the Big Bang

**Collapsing dust threads the horizon and is held by the density cap, with no
singularity**. **On the fall the wall caps the density by the fall's slope**, $\rho \le \sigma\sup\lvert V\rvert^2$, the leaf-shape proof run on the
fall's potential *(Proposition 40.3b, `test_795`, `test_796`; found by Opus 5.6)*. In spherical symmetry $2m/R = \lvert V\rvert^2$, so the density
stays below $\sigma$ until a horizon forms; at an untrapped sphere two of the fall's three rates are $V/R$, so outside a horizon that
holds the mass it is below $0.54\,\sigma$ and **the density passes $\sigma$ only behind the horizon** *(Proposition 40.3c, `test_798`)*; the
first horizon weighs at least $\pi M_{\rm end}$, and the density stays below $1.17\,M\Lambda\sigma$ at every advance, on every leaf
*(§76, row 134; paper W6)*. The kernel, $\sigma\delta - T$, caps every stress, not the density *(Proposition 40.3)*. **The cap follows again from the leaf's shape alone**, for matter of any shape *(Proposition 40.3a,
`test_721`)*, and for a leaf at rest Thorne's hoop conjecture is a theorem *(Proposition 76.6, row 25)*. *§29, §76.* **For stars at rest the ladder keeps the books**: the smaller a star of given mass, the higher $W_0, W_1, W_2$ at pinned
$W_3 = 2\pi^2$, and the heat of the leaf's first law is the binding energy *(Proposition 29.4, row 182, `test_709`)*. **The Big Bang is where the leaf's history begins, its first position**: a time, not a place,
with nothing singular about the surrounding geometry. Built from the bottom up, the first leaf is nucleated at rest (Theorem 3.1)
with a vacuum density $\rho_v < \sigma$, so $\Lambda a = \sqrt{\sigma/\rho_v} > 1$, and it is exactly round when it nucleates at the wall's own scale,
$\rho_v > \sigma/8$ (`test_757`); and a horizon is the edge of a leaf. *Proposition 31.1, Corollary
31.2.*

## The leaf in a rotating field

**The exact Kerr leaf has no drift**: its three-metric is a sum of three squares, it carries $\ell = 2$ tensor content,
and it is not conformally flat *(§32, Theorems 32.3–32.4a)*. Around a rotating star, freely falling dust drifts in
proportion to $Q - Q_{\rm Kerr}$ and to nothing else *(Theorem 33.2)*, while the far leaf reads the full quadrupole $Q$
at $O(1/r^5)$ identically for Hartle–Thorne and Kerr's Doran leaf and stays radially flat ($h_{rr} = 1$) at $O(J^2)$
*(Proposition 33.4, row 176, `test_3016`)*. **Frame dragging threads the leaf; it does not rotate it** — by the
threading theorem of §8, so Condition (A) still holds.

**Kerr's two leaves are Schwarzschild's two smooth leaves plus spin.** The infalling (Doran) leaf crosses every
horizon and is outside the Gauss gate at every spin, so all of its spin is corrugation. The bridge, the Boyer–Lindquist
leaf, has Smarr's horizon as a totally geodesic throat, with $\det\mathbb M = K_S^3/4$ at its poles: **Smarr's spin
$(\sqrt3/2)M$ is where the bridge's throat leaves the $E^4$ Gauss gate.** At $O(a^2)$ about Flamm one function is left
for the corrugation, $a^2M(8M - 3r)P_2/r^4$. *Proposition 32.7, row 80, `test_679`.* **On the infalling leaf the corrugation stays under the ceiling at every spin
below $a = M$:** over a flat base pulled back by a radial map and the pure-gauge twist its slope is at most $a/r_+$, the
shear bound of Proposition 112.1, reaching 1 only at the extremal horizon's equator *(Proposition 32.8, rows 12 and 80,
`test_3064`, `test_689`)*. **The bridge obeys the same bound**, polar cap included: on both leaves the slope is at most the
free-fall speed times $a/r$ *(Proposition 32.10, row 80, `test_3116`, `test_729`)*. Every multipole reaches the
free-fall leaf, the mass multipoles through the slip with $R = 6\ell(\ell - 1)M_\ell P_\ell/(2\ell - 1)r^{\ell + 3}$ and
the spin multipoles beyond the dipole as a scalar-flat twist-shear *(Proposition 33.5, row 176, `test_690`)*.

## The shell family and the canal tie

**The inhomogeneous case is the quasi-spherical Szekeres family**, and it embeds
through a Möbius chart. *§21.* **The constraint that ties the shells together —
the canal tie — is derived twice, independently:** once by decomposing the Möbius
map in the axisymmetric case *(§23)*, and once by per-multipole response in the
general case *(§24)*. **Two derivations, the same tie.** *§22.* The tie is angular: the lapse's angular part is $\ell \le 1$ at first order
on every base *(Theorem 22.1)*. The $\ell = 1$ amplitude is free, because a sphere in $E^4$ can tilt its 3-plane as
well as translate *(§24, §90)*.

*That the inhomogeneous family embeds at all is what stops the framework being a
statement about exactly one metric.*

## Placement

The placement freedom is **ADM gauge**, and its $\ell \le 1$ modes are the translation ideal of the BMS algebra (with
Bondi's memory operator $\tfrac12\ell(\ell+1)(\ell-1)(\ell+2)$ coming from §19's traceless Hessian and Obata's
closed-leaf operator, which restricts to Bondi's on every shell, leaving Weinberg's soft factor finite with gap $\sqrt6/a$). *§25, §25a, §106 (row 181,
`test_3026`).*

# VIIa. Fields, the quantum, and number

## Gauge fields and matter

**Maxwell lives on the advancing leaf.** $F = d\sigma\wedge E + B$: electricity turns under OS and magnetism does not.
Light has no clock, the two helicities are real and in balance with the lowest at $2/a$, a net magnetic charge and a NUT
charge are excluded together, and a closed leaf carries no net charge (forcing $N_cy_Q + y_L = 0$, §95). Lift and slip are the
gravitational potentials, and the gravitomagnetic field is the vorticity exactly. One count decides what turns, a
quarter turn per step along the advance (§46): the lift has two steps and stays the real clock rate, the slip has one and
frame dragging turns with it (`test_777`). *§40a.*

**The closed leaf's gauge gap is $2/a$**, with no flat connections; the kernel's positivity caps every stress below
$\sigma$; the anomaly softens the kernel, so an instanton's kernel stays positive only above $(24b)^{1/4}/\Lambda$, and the wall's
lattice counts no winding below about $0.68/\Lambda$ (`test_776`, `test_794`); and **Yang–Mills on every walled leaf is finite and reflection positive,
with a unique vacuum and a gap.** For all interacting hosted fields — Yang–Mills and QED alike — **the wall is the 4D
Hurwitz lattice** ($\mathbb H$'s integers, $D_4$, $W(F_4)$) at $1/\Lambda$ (while the corrugation keeps its continuous
wall): no anisotropic operator exists through dimension 6, so the first Lorentz violation is $O((E/\Lambda)^4)$,
scalars and gauge fields are reflection positive by site reflection with Celmaster's triangle action, and precision QED
stays unchanged to $O(m^2/\Lambda^2)$ *(§74, §109.2–109.4, rows 132, 162, 163, `test_656`, `test_3030`, `test_3031`)*.
Its fermions are the overlap Dirac fermion with the advance along a Hurwitz unit, reflection positive for
$0 < M_0 < 0.58852587$, free at every leaf momentum and in every symmetric SU(2) background tried, though its Wilson kernel is not. With
the leaf in the sum, at one bare $M_0$ for every particle, every quantum up to $\tfrac38\Lambda$ has positive weight in every gauge
field constant along the advance, and at the wall's couplings every light quantum keeps its weight after the gauge average, at one
loop; the overlap's hidden partner, which carries the wrong sign, stays virtual, and a real one comes only in a pair inside its
own horizon (row 163, `test_657`, `test_700`, `test_735`–`test_738`, `test_781`–`test_783`, `test_806`–`test_808`, `test_3132`). **CPT is exact with the wall and at
finite spacing**: $-I_4 \in W(F_4)$ is a rotation of $E^4$, and with the reflection it is an exact antiunitary symmetry of the
transfer matrix. **One rotation has three outputs**: the quarter turn is $i$, the half turn CPT and the full turn the exchange
sign, so spin and statistics come with it *(§107, row 158, `test_3022`, `test_710`)*. That there are two kinds of particle and no
more is the leaf's simple connectivity *(§108.6, row 207, `test_718`)*.

**CP.** $E^4$ is space and its configurations are what there is, so their weights are probabilities. The positive measure gives $\bar\theta = 0$, and **a fundamental axion is forbidden**: its coupling is odd
under the reflection, and KSVZ's and DFSZ's are forbidden with it *(row 8, `test_725`)*. Heavy neutrinos, if they exist, leave no net CP
asymmetry: summed over flavours their decays make no matter *(row 211, `test_728`, `test_775`)*. A pseudoscalar that is a bound state is
allowed, and
isotropic birefringence is $\beta = 0$. *Proposition 40.5.* The fermion's OS reflection is chirality conjugation, and
mass is the unique chirality coupling. *§4b.*

**$i$ is the quarter turn in the advance–leaf plane**, and mass is reach along the advance *(§46, §47)*; the neutrino
oscillation phase is the advance's share of the four-speed budget *(§109.1, row 161)*. The Standard Model's fibre
algebra comes out of the leaf's quaternionic structure — $U(2)$ from the Hopf fibration, $U(3)$ two ways, the 16-plet
with its anomalies cancelling, one Higgs doublet — and its identification with the Standard Model is a lead *(§40.6)*.
**$B - L$ is the winding**: $3(B - L) = 3 - 2p$ for $p$ filled leaf directions, odd on exactly the spin-½ fields because the
leaf has three directions, so matter parity holds on every field and a full beat of $U(3)$'s centre gives a full turn's
sign *(§40.6, `test_802`, `test_803`)*. **A particle's two halves overlap by a flux**, zero on a closed leaf and the same for
every particle on a patch, so three copies the leaf cannot tell apart give each charge one heavy and two at zero, as
measured *(§48, row 20, `test_804`)*.
The charges and their ratios are the leaf's; the gauge couplings' size at the wall is measured,
$1/g_i^2(\Lambda) = (2.566, 3.974, 4.344)$, as the hosted masses are, and the Hurwitz lattice's one-loop matching moves
the Higgs quartic at the wall by $6.8\times10^{-4}$ *(§97, rows 50 and 61, `test_682`)*.

## Black holes

**The Einstein–Rosen bridge is one smooth leaf**; area over $4G$ is entanglement (matching round-ball modular flow);
the Page curve turns at $\sqrt{\beta/(1+\beta)}\,M_0$ — **$0.796\,M_0$** on the leaf with photons, the $s = 0$
corrugon and the stretch quantum ($t_{\rm Page} = 0.4955\,\tau$, evaporation time $0.335$ of GR's for a hole colder than every
neutrino mass; *Proposition 41.3, `test_654`, `test_707`*). The corrugon brings the information back, from $0.651\,M_0$, and light
alone never does *(`test_716`)*; 't Hooft's brick wall sits at $\Lambda/2\pi = T_{\rm end}$ *(Proposition 41.5)*; evaporation ends at
$M = 1/4\Lambda$ with $M/T = -\zeta(-1)$, from the ladder's $\sum n$ directly (Proposition 114.1), leaving no remnant, **in a final burst with probability one**, since no throat
is lighter than $M_{\rm end}$ and the top band of the spectrum ends the hole *(Proposition 41.5, row 122, `test_702`;
paper W3)*; horizon shear freezes at $S = 1$ nat *(§105.4)*; and
there are no gravitational-wave echoes *(§105.5)*. Closed-leaf Penrose holds for any number of holes with convex or mean-convex
star-shaped edges *(§105.2, row 154)*, with Wald $TS = M/2$ and Komar charges *(§105.3)*. *§41, §62, §105.*

**A binary black hole is one leaf.** Add three round leaves and the sum is one closed $S^3$ at rest: our sheet and a far room behind each hole, two throats, no handle. Over a
leaf's ends mass times normal balances, a line of Codazzi's equation, so the three sheets' masses close into a triangle and **the binding energy is an angle**: the holes lean
apart by $\theta$ with $\tan^2(\theta/2) = M/2d + m_1m_2/4d^2$. Far apart that is the speed of a free fall from infinity; for a small partner it is the slope of Flamm's leaf
where the partner sits; and the base closest to the binary's metric finds it unprompted. Over a base with both throats the corrugation's slope is at most $0.71$ at 23 shapes, and
the leaf is unchanged by the merger. *§41.5, row 71, `test_778`.*

## The quantum

**Schrödinger's equation comes from the leaf's history.** The Born rule is the bundle's crossing density, a square because the
leaf has two sides, each with the amplitude $\psi$ *(Theorem 43.4, `test_718`)*, the particle
is the node (the measure sources the lift by configuration; a collapsing density would signal, §108.3, and a mean one does not follow the outcome, §43.3), and one leaf has one outcome *(Theorem 43.1, row 124)*. **Measurement is
the conditional wavefunction** given the leaf's configuration: there is no fundamental collapse rate, no localising
noise, no smearing length, and no spontaneous collapse radiation at any sensitivity *(§43.3, row 26, `test_655`)*.
Several nodes on one leaf give Fisher superadditivity, Tsirelson's bound, closed-leaf Diósi–Penrose energy, and
positive BMV gravitational entanglement *(§108, rows 159–160, `test_3023`)*. The history is
Markov along the advance *(§80.4, row 167)*. The node-to-lift Jacobian is the Fisher term, which after OS is Madelung's
quantum pressure for bosons and the Fermi pressure for fermions (with curvature correction $-\tfrac5{48}\int R\rho$,
row 51). *§42, §43.* **The wall is the step**: maximum entropy under the hard bound. *§62.*

## Number

**The stack carries $\zeta$.** The OS reflection is $s \leftrightarrow 1 - s$; $\zeta$ is in the leaf's spectrum; the
primes come from the ignition steps; the trivial zeros are the leaf's curvature shift *(§54.10, row 170, `test_663`)*;
Pólya's kernel $\Phi$ is the one positive direction of the pairs-and-ignitions form *(§69.4, row 171, `test_664`)*; the
counterterm carries the zeros; and every part of Weil's explicit formula has a home, Riemann's $\Gamma$ factor being
the stage operator's heat trace *(§44, §54)*. Cell 35.8 at the self-dual point gives Ramanujan's $\pi/1440$ identity
and the completed-zeta Mellin image *(§86.5, row 164)*, linked to massive leaf free energy by the harmonic-sum bridge
pairing harmonic and winding *(§99, row 166)*. **And Weil's positivity is the stack's own signature.** Weil's form is
the Alexandrov–Fenchel deficit of the pairs-and-ignitions form with $\Phi$ as the round leaf; its negative squares
number the quartets of zeros off the line (Bombieri's count, split here by parity), and with the Riemann hypothesis,
proved by Alpöge, the form has exactly one positive direction *(§69.5, row 53, `test_693`)*. Turned, the same form is
reflection positive, and the reconstruction's Hamiltonian has the zeros' heights as its spectrum, the first,
$14.13472514$, read from $\xi$ alone *(row 199)*; the Stieltjes ladder has as many negative rungs as quartets off the
line *(row 200)*. *Paper N1.*

## The checks against general relativity

**PPN $\beta = \gamma = 1$**, light deflection $4M/b$; the uniform star is general relativity's exactly; the rotation
curve reads the static leaf's convex/funnel zones and rank-one peak *(§39.4, row 173, `test_667`)*; $R \ge 0$
forces TT-ellipticity wherever $\det\mathbb M > 0$ *(§88.2, row 172, `test_666`)*; every sector of the Einstein tensor
is checked, radiation, rotation (Gravity Probe B, LARES 2), memory/ringdown *(§106)* and the cosmological history
*(§82–§84)*. **A gravitational wave's energy is the weak-limit defect of $K\wedge K$**: Burnett's limit sits exactly at
the $C^{1,1/2}$ threshold, the leaf and the advance give half of Isaacson's $t_{00}$ each, and the trace-reversed defect
is his stress *(Proposition 38.7, row 70, `test_680`)*; above ½ nothing is lost, and at ½ at most one share per octave under the wall *(Proposition 38.8, row 58, `test_789`)*. **KS's late universe is a closed leaf with $w = -1$**: the closed curvature absorbs none of the evolving-$w$
preference, tightens $\sum m_\nu$ on background distances *(§110)*, and curvature data bound today's leaf at
$a_0/\ell \ge 17.3$. *§85.*

## The coherence register and the octality matrix

**Six core objects** — the rotation in the plane of the advance, one orientation, one reflection, one wall, the
Steiner ladder, $\ell = 1$ — carry every sector from one postulate without adjustment *(§55, coherence register)*.
**Thirty-seven objects in thirteen fields** form the octality matrix: all 481 of its cells have a reading,
and all seventeen December sections (§§94–110) fit inside the existing thirty-seven objects with no new row. Fields 9–13 read the same
objects in twistor space, optimal transport, contact geometry and Euler flow, quantum information and elasticity: 148 of their 185 cells name
the check that computes them, 35 cite canon, a proposition or the literature, and 2 are leads
(`test_3071`–`test_3073`, `test_685`, `test_745`–`test_754`, `test_799`–`test_801`). The last cell, 36.5, reads absolute curvature as a log-gas: for the vacuum's
Gaussian leaf the shape is a GOE matrix and $\lvert\det K\rvert$ the repulsion of a fourth charge at the leaf's own curvature. *§55, §61, §§65–67, §§78–79, §§86–87, §114.*

**What the last eighteen cells say** *(§114)*. The ignitions and their continuum differ by one unit cell, whose cumulants are Bernoulli's numbers. An
instanton's action moves no further than its $L^2$ length, because a self-dual field has no stress, and that identity, turned, is light's
four-speed budget. The certificate $J$ and the obstruction $F$ are observables of the stretch quantum: its vacuum takes $J$ to
$2\pi^2[1 - (N-2)\cdots(N+3)/(\Lambda a)^2]$, and failing to be a smooth shape costs energy. Every cheapest way to carry the leaf to its antipode has one hand
throughout. An ignition's $n^2$ harmonics are $n$ left-handed streamline states times $n$ right-handed ones, on the leaf alone among odd spheres. A
horizon is neutral wetting. The measure sits at the edge of what positivity allows, and in $E^4$ a tension is the one stress every complex structure sees alike.

# VIII. Dimension-generality

**The boundary is not an artefact of three dimensions.** The first-order boundary
generalises to $S^n$, $n \ge 3$, and **the exclusion sharpens with dimension** —
which is the same fact as Gauss becoming overdetermined. *§34, Remarks 34.2a–b.*

# IX. What would falsify it

| observation | excluded by |
|---|---|
| confirmed open universe ($\Omega_k > 0$, Planck's sign) | Theorem 14.1 |
| an expansion that will end: a cosmological constant that is zero or negative | Proposition 5.8 (`test_724`; row 209) |
| order-one homogeneous shear | Theorem 15.1 — **and §34g** |
| detected non-trivial topology | Theorems 16.1, 16.3 |
| rotating dust cosmology | Corollary 7.3; Theorem 26.3, Proposition 27.1 |
| confirmed net electric charge of the universe | Theorem 14.1 with the Gauss constraint (Remark 40.2a) |
| a non-Bunch–Davies primordial state (an $\alpha$-vacuum, or Planck's non-Bunch–Davies bispectrum) | Proposition 4a.2 (`test_670`; row 183) |
| any CPT violation | §107 (`test_3022`; row 158) |
| gravitational-wave echoes after ringdown | §105.5 (`test_3029`; row 157) |
| no gravitational entanglement between two masses in a BMV experiment | §108 (`test_3023`; row 160) |
| $\bar\theta \ne 0$: a neutron electric dipole moment above $10^{-31}\,e$ cm from strong CP | Proposition 40.5 (row 7) |
| an elementary axion, a CP-odd Higgs particle that couples to quarks, or a CP-odd coupling of the Higgs boson | Proposition 40.5 (`test_725`; row 8) |
| $w < -1$, with neither the dark matter's mass nor $G$ changing | Corollary 5.3 (`test_712`; row 5) |
| spontaneous collapse radiation in underground experiments | §43.3 (`test_655`; row 26) |
| a species-dependent speed of light, or any Lorentz violation before $O((E/\Lambda)^4)$ | §109.4 (`test_656`; row 163) |

**None is exotic; each is actively searched.** *§37.*

**And zero free parameters makes every row harder.** A framework with three
adjustable couplings can absorb a discrepancy. **This one has nothing to turn.**

**The tensors are the stretch quantum's.** It is minimally coupled, so its vacuum fluctuation freezes out at horizon
exit: $r = 16\varepsilon$ and $n_t = -2\varepsilon$ with the hosted inflaton's $\varepsilon$, as in single-field inflation;
the corrugon itself is conformal on the stack and adds nothing at CMB scales (`test_262`). *Remark 37.2.*

**The bispectrum is Maldacena's.** The lift is gauge in exact de Sitter and adds no non-Gaussianity of its own; with
the hosted inflaton in its Bunch–Davies state, $f_{\rm NL}^{\rm local} = \tfrac5{12}(1 - n_s) = 0.0146$, with no folded
shape and KS's corrections below $4\times10^{-10}$ *(Proposition 63.1, row 73, `test_681`)*. The reconstruction's step
runs on a drifting throat to first order in the drift, exactly for a drift even about the reflection leaf, where it
gives $n_s - 1 = -2\delta$ *(Proposition 4a.2h, row 47, `test_678`)*.

**On $w$.** The tension's sweep does not gravitate *(Proposition 34k.7, row 59)*; the observed cosmological term is the
reflection leaf's well, $w = -1$ exactly, and renormalization cannot move it *(Proposition 34d.1)*. An evolving total
$w$ would be a hosted scalar rolling on top of the cosmological term; DESI and DES test whether one rolls today. The three
DESI–CMB hints, open space, $w < -1$ in the past and light neutrinos, are one 2.2% offset in the CMB's matter density, and KS
predicts that they go together *(row 206, `test_712`)*.
*§5, §37, §70.1, §85.*

# X. What is unsolved

The full list, each item a ledger row, is `OPEN_PROBLEMS.md`. The major ones:

| | |
|---|---|
| **the zeros as free-fermion nodes** | the Riemann hypothesis is proved (Alpöge, November 2026), and on the stack Weil's positivity is the form's signature (§69.5, row 53) with the zeros' heights as the reconstruction's spectrum (row 199); reading the heights as free-fermion nodes is row 54 |
| **what sets the cutoff length $\ell$** | the tension does not gravitate (row 59), and the observed term reduces to $\ell$, $\rho_\Lambda/\sigma = 1/(\Lambda\ell)^2$ (§70.1, row 24; shared with standard physics); what is left to set is a count, 142 e-folds of advance (Remark 5.9) |
| **the number of generations** | five gates any route must pass (§48, row 20); three copies alike give one heavy and two at zero (the overlap is a flux); the route left is winding three round the Hopf circles, whose zero modes are exactly $1, z, z^2$; triality and the lattice's three at the top closed (§98, RETRACTIONS F41) |
| **the size of the Yang–Mills gap on a large leaf** | the interacting measure is built, finite, reflection positive, with a unique vacuum and a gap, on every walled leaf at every coupling (§74); that the gap stays at $\Lambda_{\rm QCD}$ as the leaf grows is shared with standard physics (row 60) |
| **the inflaton** | its potential from the geometry (row 46); the minimally coupled scalar's full action, $3/8\pi G\ell^2$ on every leaf (row 48), the OS step on a drifting throat (row 47) and $f_{\rm NL}$ (row 73) are derived |
| **the realizable set** | $J \le 2\pi^2$ on all of $\mathcal U_+(S^3)$: proved for every metric with a tight filling and near every convex realizable metric; left, that the tightest filling exists and is $C^2$ (§111.9; rows 186, 187); a solution of $(df\otimes df)^{TT} = 0$ on $S^3$ with a proper triaxial region, none being triaxial everywhere (rows 36, 192) |

# XI. Terminology, and two things routinely confused

**Two distinct normalities** — the normal to the leaf, and normality in the
measure-theoretic sense — are different objects and the document keeps them apart.
*§36.*

**The two halves of the framework are coupled through the geometry.** Selection
fixes the leaf; the measure lives on that leaf's one metric, which matter defines;
the causal ceiling is both the selection condition and the measure's cutoff; and
gravity and the area law come from the measure. There is no equation between a
quantum side and a classical side to formulate. *§36a.*

**Unitarity is geometrically unobstructed.** *§35a.*

**And §35 lists the quantities routinely confused** — the ones where two different
objects share a name and an argument slides between them. *The
$\mathrm{Sol}^3$ Codazzi norm was one such: a sum of squares of coordinate
components is not a tensor norm, and the invariant value is $16$, not
$16\cosh 4z$.*

## What this is not

**It is not embedding gravity** in the Regge–Teitelboim sense, where the embedding
functions are the dynamical variables of a modified action. **Here the embedding is
a selection condition, not a field equation**, and no action is varied with respect
to it. *§34e.*

**And claims are graded by severity**, so a computational check and a structural
result are not presented as the same kind of thing. *§37a.*

# XII. Relation to existing work

**The prior art is listed in three tiers and the tiers matter.** *§36b: read end
to end. §36c: the classical results the framework stands on. §36d: cited at second
hand or not read in full — Rozenson's 1940–43 series among them, a third
independent solution of Gauss and Codazzi that may bear on the attribution in
§III.* **A citation list that does not say which is which is not a citation
list.**

**Most individual pieces are known.** The reduction itself is Beez–Killing's on the nondegenerate branch and Bryan,
Ivaki and Scheuer's in Lorentzian signature, whose cross curvature tensor is $\mathrm{adj}\,\mathbb M$; the chiral form is
the connection form of Lawn and Roth's spinor theorem. Thomas's algebraic-characterization
programme and his §§9–11; Vilms's bivector method, whose curvature operator on
$\Lambda^2$ **is** $\mathbb M$ at $n=3$ and whose Theorem 3(ii) is the
non-degeneracy gate; Fodor's ceiling and height function; Beez–Killing and its
Sbrana–Cartan complement; Segre and Levi-Civita; Huisken; Hadwiger; Jacobson's
induced-gravity entropy; Jacobson and Satz's bulk–boundary renormalization;
Ge, Wang and Wu's Gauss–Bonnet–Chern mass, which uses Alexandrov–Fenchel to
**bound a mass from below** where §34g uses its **equality case to select a
geometry**; Myers's Lovelock boundary terms. **§§36b–36d list them, and separate
what was read in full from what was cited at second hand.**

**What is not known is the arrangement, and the arrangement does the work.** These
pieces live in convex geometry, geometric analysis and gravitation — three
communities with little traffic — and the case they would have to meet in, a
compact hypersurface in a flat ambient, is too elementary for the analysts and the
wrong signature for the relativists.

---

## On method

**Every numerical claim is scripted, and every script states what it expects
before it computes.** Every idea that failed is listed in `RETRACTIONS_sep26.md`, with why it fails and what stands in
its place, and the derivation's record of corrections is `derivation/CHANGELOG.md`.

**The derivation carries a severity grading** *(§37a)*, so a computational check and a structural result are not
presented as the same kind of thing.

**A corpus that reports no errors over this volume of work is not being checked.**
