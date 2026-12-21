# The atlas completed: exclusions, the ladder, and three routes to the round sphere

**Maths paper 5. Draft 1, September 2026.**

---

## Abstract

We complete the classification of which closed homogeneous three-geometries
arise as hypersurfaces of flat Euclidean four-space, and then give three
independent proofs that the round sphere is the selected geometry. The first is
the exclusion atlas itself, geometry by geometry. The second is a classification
argument: a harmonic function constant on the leaves of a parallel family forces
the distance function to be isoparametric, and the Euclidean isoparametric
hypersurfaces are classified — hyperplanes, spherical cylinders, and round
spheres — of which only the last is non-degenerate. **This needs only constant
mean curvature, which is strictly weaker than umbilicity.** The third is
convex-geometric: the quermassintegrals of the enclosed body satisfy an identity
on the round sphere which fails on every other convex body, and the failure is
exactly the Alexandrov–Fenchel deficit. We also locate the degenerate branch
against the classical rigidity theory, where it coincides with the Sbrana–Cartan
class.

---

## 1. Setting

We work with the realizability criterion of the companion paper: a closed
Riemannian three-manifold $(\Sigma,g)$ immerses isometrically in $E^4$ on the
non-degenerate branch if and only if $F(g) = 0$, where the Gauss equation fixes
the second fundamental form $K$ up to sign through $\mathbb M = \operatorname{adj}K$
and Codazzi is imposed on $g$ alone.

Two invariants organise everything below:

$$\det\mathbb M = (\det K)^2, \qquad J \;=\; \int_\Sigma \det K\,dV \;=\; 2\pi^2\chi,$$

the second by Gauss–Bonnet–Chern and the degree of the Gauss map. **$J$ is an
integer multiple of $2\pi^2$ and cannot vary continuously.**

## 2. The exclusion atlas

For each closed homogeneous geometry we compute the sectional curvatures in a
Milnor frame and test the criterion.

| geometry | structure constants | sectional curvatures | definite? | status |
|---|---|---|---|---|
| $S^3$ | $(1,1,1)$ | $(\tfrac14,\tfrac14,\tfrac14)$ | **yes** | **realizable** |
| $\mathrm{Nil}$ | $(1,0,0)$ | $(-\tfrac34,\tfrac14,\tfrac14)$ | no | excluded |
| $\mathrm{Sol}$ | $(1,-1,0)$ | $(-1,-1,1)$ | no | excluded |
| $\widetilde{E}(2)$ | $(1,1,0)$ | $(0,0,0)$ | **degenerate** | excluded |
| $\mathbb R^3$ | $(0,0,0)$ | $(0,0,0)$ | **degenerate** | excluded |

**$\mathrm{Sol}$ is the instructive case.** Its curvature signature is
$(-,-,+)$, so $\mathbb M$ has signature $(+,-,-)$ and

$$\det\mathbb M = +1 > 0.$$

> **$\mathrm{Sol}$ is non-degenerate. It is excluded by the Codazzi condition, not
> by degeneracy** — a distinction that matters in §6.

The flat cases $\widetilde{E}(2)$ and $\mathbb R^3$ are excluded for a different
reason: they are **degenerate**, $\det\mathbb M = 0$, and a closed hypersurface of
$E^4$ must have $\det\mathbb M > 0$ somewhere — at the point farthest from the
origin, where the body is locally supported by a sphere. *So no compact
Riemannian three-manifold with $\det\mathbb M \equiv 0$ is realizable.*

## 3. Second route: isoparametric classification

The atlas is a case check. The following is a classification theorem and needs no
enumeration.

Let $\{\Sigma_a\}$ be a parallel family with signed distance $a$, so
$\lvert\nabla a\rvert = 1$. Suppose some function harmonic on the ambient is
constant on each leaf, $C = F(a)$. Then

$$\Delta C = F''\lvert\nabla a\rvert^2 + F'\Delta a = F'' + F'\Delta a = 0
\quad\Longrightarrow\quad \Delta a = -F''/F' =: B(a).$$

$$\boxed{\lvert\nabla a\rvert = 1 \ \text{ and } \ \Delta a = B(a) \ \text{ is exactly the ISOPARAMETRIC condition.}}$$

**Theorem 3.1 (Segre; Levi-Civita).** *The isoparametric hypersurfaces of
Euclidean space are pieces of hyperplanes, spherical cylinders
$S^k\times\mathbb R^{n-k}$, and round spheres.*

| hypersurface | principal curvatures | $\det K$ |
|---|---|---|
| hyperplane | $(0,0,0)$ | $0$ |
| $S^1\times\mathbb R^2$ | $(1/r,0,0)$ | $0$ |
| $S^2\times\mathbb R$ | $(1/r,1/r,0)$ | $0$ |
| **$S^3$** | $(1/r,1/r,1/r)$ | $1/r^3 \neq 0$ |

### Corollary 3.2

$$\text{isoparametric} \;+\; \det\mathbb M \neq 0 \;\Longrightarrow\; \text{round } S^3.$$

**And the harmonic label it forces is $C \sim 1/a^2$, the $E^4$ Green function.**
*Check: the sphere has $\Delta a = 3/a$, so $F''/F' = -3/a$, $F' \sim a^{-3}$,
$F \sim a^{-2}$.*

### 3.1 The hypothesis is weaker than umbilicity

**Umbilicity implies constant mean curvature.** If $K = \lambda g$, Codazzi gives

$$\nabla_a\lambda\,g_{bc} = \nabla_b\lambda\,g_{ac};$$

contracting yields $3\nabla\lambda = \nabla\lambda$, hence $\nabla\lambda = 0$.

**But the isoparametric condition requires only $\Delta a = B(a)$, which is
constancy of the mean curvature on each leaf.** *CMC is strictly weaker than
umbilic.*

> ### CMC parallel leaves $+\;\det\mathbb M \neq 0 \Longrightarrow$ round $S^3$.
> **No umbilicity, no atlas, no enumeration.**

*The classification does more work than the umbilic filter does, and it covers
geometries the atlas never enumerated.*

## 4. Third route: the Alexandrov–Fenchel equality case

The third argument is convex-geometric and comes from the quermassintegral
ladder.

For a closed hypersurface bounding a convex body, write
$W_k = \int_\Sigma\sigma_k(K)\,dV$. On the round sphere of radius $a$ these are
$2\pi^2a^3$, $6\pi^2a^2$, $6\pi^2a$, $2\pi^2$, and they satisfy

$$W_2^2 \;=\; 3\,W_1W_3. \qquad (\star)$$

**Theorem 4.1.** *$(\star)$ holds if and only if the body is a ball.*

This is the equality case of the Alexandrov–Fenchel inequality in the labelling
$W_k = \int\sigma_k$. **The direction and the equality case are checked on an explicit non-round
convex body** *(`test_249`).* Take the Minkowski sum of a ball of radius $r$
with a segment of half-length $t$; its outer parallel body is the same
construction with $r \to r+\delta$, so

$$\mathrm{Vol}(\delta) = \tfrac{\pi^2}{2}(r+\delta)^4 + \tfrac{8\pi t}{3}(r+\delta)^3,$$

and the rungs come off the Steiner derivatives. Then

$$\boxed{W_2^2 - 3W_1W_3 \;=\; 64\pi^2t^2 \;\ge\; 0,}$$

**strictly positive for $t>0$ and zero exactly at $t=0$ — the ball.** *And the top
rung stays at $2\pi^2$ throughout, as it must, since $\chi = 1$.*

### 4.1 Why this is a selection statement

$(\star)$ is the condition under which the free energy of the ladder coincides
with its Einstein–Hilbert rung. **The round leaf is the unique convex body for
which the two agree**, and on every other convex body the discrepancy is
$(W_2^2 - 3W_1W_3)/8\pi W_2 > 0$.

*The physical reading is developed elsewhere. The geometric content is
Theorem 4.1.*

**Two cautions.** *Alexandrov–Fenchel is cited, not proved here — the explicit
body verifies the direction and the equality case, not the general statement. And
the factor $3$ in $(\star)$ is our labelling; the published inequality absorbs
binomial factors, so any quoted form must be converted first.*

### 4.2 An inequality already in the literature, in our labels

Brendle, Hung and Wang's Minkowski-type inequality,
$\int_\Sigma H \ge (n-1)\lvert S^{n-1}\rvert^{1/(n-1)}\lvert\Sigma\rvert^{(n-2)/(n-1)}$,
reads at $n=4$ as

$$W_1 \;\ge\; 3\,W_3^{1/3}W_0^{2/3},$$

**with equality on the sphere — verified.** *A different inequality from
$(\star)$, in the same family, with the same equality case. The ladder's
inequalities are the classical ones.*

## 5. Connectivity of the realizable set

**Huisken's volume-preserving mean curvature flow** in flat space: from any
strictly convex hypersurface it exists for all time, preserves the enclosed
volume, decreases the area, and converges to the round sphere.

> **Pushing forward along the flow, every induced metric on the path is realizable
> by construction. So the convex realizable set is path-connected and contracts to
> the round metric.**

Linearising in support-function form about the round sphere, a perturbation
$h = R + \varepsilon Y_\ell$ obeys

$$\dot\varepsilon \;=\; -\big[\ell(\ell+2)-3\big]\,\varepsilon/R^2,$$

so **every $\ell \ge 2$ mode decays, $\ell = 1$ is neutral — and those are exactly
the translations — and $\ell = 0$ is removed by the volume constraint.** *The
$\ell=1$ zero is a check, not an accident: translating the body must cost
nothing.*

**The cross curvature flow is not an equal alternative.** It requires
**definite** sectional curvature; on Bianchi IX metrics
$\operatorname{diag}(1+e,1,1-e)$ definiteness fails at $e = 0.2071$, so its basin
is a neighbourhood of roughly $21\%$ anisotropy. **Connectivity rests on
Huisken.**

**And meagreness is compatible with this.** *A line in the plane has empty
interior and is connected and contractible. The realizable set is thin and
connected, and the two statements are about different things.*

## 6. The two branches

### 6.1 The indefinite branch is not excluded by the machinery

$\mathrm{Sol}$ has $\mathbb M$ of signature $(+,-,-)$ and $\det\mathbb M = +1 > 0$.
**The symbol analysis, the ellipticity and the meagreness argument of the
companion paper all require only $\det\mathbb M \neq 0$**, and the branch-free
reformulation requires only $\det\mathbb M > 0$. *All of them hold on the
indefinite branch.*

> **What does not reach there is the FLOWS.** *Both Huisken and the cross curvature
> flow require a sign condition. So §5's connectivity statement is restricted to
> the convex branch, and whether the indefinite realizable metrics connect to it is
> open.*

## 6.1b No indefinite example in the radial-graph class

**The natural place to look for an explicit indefinite realizable leaf is the
radial-graph class of §12 of the derivation, since that is where the scalar sector
is computable. The class contains none, and the reason is an identity.**

**Proposition.** *For a radial graph over $S^3$ with profile $\psi$, the meridional
curvature is the profile's derivative:*

$$k_{\rm mer} = \psi'(s).$$

**Corollary.** $\mathbb M = \mathrm{adj}(K)$ *is indefinite exactly where
$k_{\rm mer} < 0$, hence exactly where $\psi' < 0$ — and $\psi' < 0$ means the
profile turns back, so $s \mapsto \psi$ is not injective.* **Indefiniteness and
non-injectivity are the same condition, so an indefinite radial graph is immersed,
not embedded.**

**And no amplitude evades it.** For $\psi(s) = s + A\sin(2ks)$, injectivity
requires $\psi' > 0$ throughout, which requires $2kA < 1$ — and that same condition
forces $k_{\rm mer} > 0$ throughout. **Every embedded radial graph in this family
is meridionally convex, hence not indefinite.** *At $A = 0.3$, $k = 8$ the profile
has 16 fold points and $\psi$ ranges over $[-0.012, 3.154]$;* `test_251` *counts
the folds from sign changes of $\psi'$ independently of the curvature algebra.*

> ### So the machinery reaches the indefinite branch and the examples do not.
>
> **No example of an embedded indefinite realizable leaf is currently known** — in
> this class, provably none. *That is a larger gap than "the flows do not reach
> there": §6.1's connectivity question has nothing yet to connect to.*

*Erratum, October 2026: the Proposition and Corollary above do not hold. For a radial graph
$r(\chi)$ over $S^3$ the meridional curvature is $(r^2+2r'^2-rr'')/(r^2+r'^2)^{3/2}$, which
differs from $\psi'(s) = 1/\sqrt{r^2+r'^2}$ by $-(\ln r)''\,r^2/(r^2+r'^2)^{3/2}$ and equals it
only on the round leaf. Read with $\psi$ as the tangent angle, the identity holds by
definition, but a profile whose tangent turns back need not fold (`test_267`). The class does
contain embedded indefinite realizable leaves: $r = 1+\varepsilon\cos2\chi$ is embedded for
every $\varepsilon < 1$ and indefinite on an equatorial band for $\varepsilon > 1/5$
(`test_255`), as are the peanut and dumbbell profiles and the derivation's §26a profile. On a
closed leaf such a band always sits behind a degenerate locus, and the homotopy
$u_t = t\varepsilon\cos2\chi$ is a realizable path to it from the round sphere (`test_255`).
The 16-sphere construction stays withdrawn.*


### 6.2 The degenerate branch is the Sbrana–Cartan class

Beez–Killing gives local rigidity for $\operatorname{rank}K \ge 3$. **Its
complement is classical.** Sbrana (1909) and Cartan (1916) classified the
nowhere-flat locally deformable Euclidean hypersurfaces at $n \ge 3$: **they have
rank exactly two**, and fall into four classes — surface-like, ruled, continuous,
discrete.

| $\operatorname{rank}K$ | classical status | our locus |
|---|---|---|
| $3$ | **rigid** | non-degenerate branch |
| $2$ | **Sbrana–Cartan**, deformable, four classes | **the degenerate locus** |
| $\le 1$ | flat, highly deformable | excluded for compact leaves (§2) |

> **The deformable hypersurfaces are exactly those on the degenerate locus. The
> classical trichotomy and the branch structure are the same trichotomy.**

*And the surface-like class — products with Euclidean factors of surfaces in
$\mathbb R^3$, and cones over surfaces in $S^3$ — is already excluded for compact
leaves by the farthest-point argument of §2.*

### 6.3 The degenerate locus is an interface

Numerically, the degenerate locus is approached from the convex side by umbilic
configurations and from the indefinite side by sub-Riemannian ones. **It is not a
one-sided boundary of the convex branch but an interface between the two**, and
neither flow, nor the branch-free equation, nor Thomas's type-$\ge3$ theorem is
defined on it. *It is a separate problem, and §6.2 identifies whose.*

## 7. Summary

**Three independent routes to the round sphere:**

| | mechanism | needs |
|---|---|---|
| **exclusion atlas** | case by case, Milnor frames | enumeration |
| **isoparametric** | Segre / Levi-Civita classification | **CMC only** — weaker than umbilic |
| **Alexandrov–Fenchel** | the equality case of $(\star)$ | convexity |

*Three different fields — Thurston geometry, geometric classification, and convex
geometry — with no common premise, and the same answer.*

## 8. Open

| | |
|---|---|
| **connectivity on the indefinite branch** | **no embedded indefinite realizable leaf is known.** *The machinery reaches that branch — symbol, $P$, meagreness, Thomas's type-3 theorem — and neither flow does. But the prior gap is the absence of any example to connect to* *Erratum, October 2026: embedded indefinite realizable leaves exist; see §6.1b's erratum (`test_255`, `test_267`). What is open is whether every indefinite realizable leaf connects to the convex branch: one explicit realizable path does, through the degenerate locus (`test_255` P7), and neither flow reaches the branch.* |
| **the degenerate interface** | **not a gap in the selection** — Huisken preserves convexity so a convex leaf never reaches it, and every closed leaf has $\det\mathbb M > 0$ somewhere (Theorem 26a.2). *Erratum, October 2026: the conjecture recorded here, that a horizon sits on it, does not hold. The Flamm profile's vertical tangent at $r = 2M$ is a turning point, where $\det\mathbb M = 1/(256M^6) > 0$; the degenerate locus is the profile's inflection (`test_261`).* |
| **quantitative almost-rigidity** | *"if $\mathcal M$ cannot be immersed isometrically, the infimal elastic energy is positive"* (Kupferman–Maor–Shachar). **The quantitative counterpart exists and is not connected to the atlas** |
| **Alexandrov–Fenchel in our normalisation** | §4 verifies the equality case on one body; the general inequality is cited |

---

## References to assemble

Milnor, curvatures of left-invariant metrics · Thurston, the eight geometries ·
**Segre**; **Levi-Civita**, isoparametric hypersurfaces · **Schneider**, *Convex
Bodies: The Brunn–Minkowski Theory*, CUP 2014 · Alexandrov; Fenchel ·
**Brendle–Hung–Wang**, arXiv:1209.0669 · **Huisken**, J. Reine Angew. Math. **382**
(1987) 35–48 · Chow–Hamilton, Turkish J. Math. **28** (2004) · Beez (1876);
Killing (1885); Allendoerfer (1939) · **Sbrana** (1909); **Cartan** (1916), via
**Dajczer–Florit–Tojeiro** (1998) and **Dajczer–Jimenez**, arXiv:2210.07813 ·
**Kupferman–Maor–Shachar**, arXiv:1701.08892 · Gauss–Bonnet–Chern.

---
---

# DRAFTING NOTES

## Self-consistency check

*Re-verified before writing: the five Thurston sectional-curvature signatures in a
Milnor frame; the isoparametric table; umbilic $\Rightarrow$ CMC by contraction;
the capsule deficit $64\pi^2t^2$ and its vanishing on the sphere; the
16-sphere values of §6.1b, with $\det\mathbb M = +14.44$ and $43\%$ of the leaf
having $k_{\rm mer} < 0$ — ⚠ **noting that this $43\%$ IS the folded fraction,
since $k_{\rm mer} = \psi'$**; Brendle–Hung–Wang's inequality in our labels with
equality on the sphere.*

**Three points where the earlier internal account was wrong are now stated
correctly:**

0. **§6.1b** — the 16-sphere construction is **immersed, not embedded**. *Claimed
   earlier as an explicit indefinite realizable leaf; **retracted** 19 September,
   and `test_251` P3 went on asserting it until 4 October.* **Entry in
   `RETRACTIONS`.** *What replaced it is stronger than the retraction: in the
   radial-graph class, indefiniteness and non-injectivity are provably the same
   condition, so the class contains no example.* *Erratum, October 2026: that
   replacement proposition is itself false; see §6.1b's erratum (`test_267`).*

1. **§2** — $\mathrm{Sol}$ is excluded by **Codazzi**, not by degeneracy. Its
   $\det\mathbb M = +1 > 0$. *Earlier notes sometimes grouped it with the flat
   cases.*
2. **§5** — the two flows are not equals. *Earlier notes cited them as
   interchangeable routes to the round sphere.*

## Three things to settle before submission

**§4's Alexandrov–Fenchel normalisation.** *We verify the equality case on one
body and cite the general inequality. Either convert to the published
normalisation and cite precisely, or state explicitly that $(\star)$ is our
labelling of a known result.*

**§6.3's interface claim** is numerical. *It describes what the computations show;
it is not a theorem, and it should not read as one.*

**The overlap with the companion paper.** *§5 and §6.1 restate material that
appears there. That is deliberate — the two papers have different readers — but
the statements must be identical, not merely compatible.*


---

# Tests

| test | what it establishes here |
|---|---|
| `test_199_nonunimodular_bianchi` | the non-unimodular exclusion, numerically |
| `test_215_nonunimodular_proof` | **the same exclusion, proved.** Supersedes the numerics of `test_199` |
| `test_207_neckpinch_obstruction` | a neckpinch route to meagreness. **Insufficient**, kept as a failed route |
| `test_208_regge_wheeler_parity_refuted` | a parity argument that **does not hold**. Refuted, kept |
| `test_213_lemma21_refuted` | Lemma 2.1, **refuted** |
| `test_214_contractibility` | contractibility by support functions — §5 |
| `test_216_xcf_route_to_W3` | the cross curvature flow's route to the top rung |
| `test_219_nothing_closes_and_horizon` | what closes at a horizon, and what does not |
| `test_226_support_function_structure` | $L = \nabla^2h + h\gamma$, and the convexity of the realizable convex family |
| `test_233_degenerate_boundary_symbol` | the degenerate locus. **P3 RETRACTED**; the ellipticity-ratio result stands |
| `test_237_degenerate_interface` | the interface between branches — §6.3 |
| `test_244_two_flows` | **XCF's basin fails at $e = 0.2071$; Huisken's does not** — §5 |
| `test_246_P_variable_and_symbol` | $P$ covers the indefinite branch — §6.1 |
| `test_249_thermodynamic_selection` | **Alexandrov–Fenchel selection**; deficit $64\pi^2t^2$ — §4 |
| `test_251_three_items` | indefinite $\mathbb M$ with $\det\mathbb M > 0$ is **algebraically permitted**; the radial graph realizing it is **immersed, not embedded** — 16 folds, and $2kA \ge 1$, so no amplitude repairs it — §6.1. *Erratum, October 2026: the general corollary drawn from it fails (`test_267`)* |
| `test_255_closed_leaf_indefinite` | *Erratum, October 2026:* an **embedded** indefinite radial graph, $r = 1+\varepsilon\cos2\chi$ for $\varepsilon > 1/5$; on a closed leaf an indefinite region sits behind a degenerate locus, and one realizable path reaches it from the round sphere — §6.1b |
| `test_267_radial_graph_meridional_curvature` | *Erratum, October 2026:* $k_{\rm mer} \ne \psi'$ for a radial graph except on the round leaf, so §6.1b's corollary does not hold — §6.1b |

---

# Open, and not settled here

| | |
|---|---|
| **connectivity on the indefinite branch** | **no embedded indefinite realizable leaf is known**, and neither flow reaches that branch. *In the radial-graph class the question is closed negatively: $k_{\rm mer} = \psi'$, so indefiniteness and non-injectivity are the same condition* *Erratum, October 2026: both statements are withdrawn. Embedded indefinite realizable leaves exist, in the radial-graph class too (`test_255`, `test_267`); see §6.1b's erratum. Neither flow reaches the branch; one explicit realizable path does, through the degenerate locus (`test_255` P7).* |
| **the degenerate interface** | §6.3 describes what the computations show. **It is not a theorem** |
| **Alexandrov–Fenchel** | §4 verifies the equality case on one body. The general inequality is **cited, not proved**, and the factor 3 is this paper's normalisation |
| **quantitative almost-rigidity** | Kupferman–Maor–Shachar's positive infimal elastic energy is the tool. Not connected to the atlas here |
| **the Sbrana–Cartan classes against the criterion** | §6.2 identifies the correspondence. **The four classes have not been worked through the operator** |
