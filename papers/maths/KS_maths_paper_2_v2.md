# Meagerness of the realizable set for hypersurfaces of Euclidean four-space

**J. Thrussell.** September 2026. Correspondence: jaythrussell@gmail.com.

**Abstract.** Let $\mathcal U$ be the set of $C^{k,\alpha}$ Riemannian metrics on $S^3$ with $\det\mathbb M > 0$, where $\mathbb M = -G$ is the negative Einstein endomorphism, and let $F(g) = \mathrm{Cod}(\tilde K(g))$ with $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$, so that $\mathcal R = F^{-1}(0)$ is the set of metrics realizable as isometrically immersed hypersurfaces of $E^4$. We prove that $\mathcal R$ is nowhere dense, hence meager, in a neighbourhood of the round metric. The proof is unconditional: it uses neither a slice theorem nor pseudodifferential machinery, only a uniform lower bound for $DF$ on a fixed transverse-traceless subspace. Separately, we show by an elementary argument that a closed hypersurface of $E^4$ satisfies $\det\mathbb M > 0$ somewhere, so that no compact three-manifold with $\det\mathbb M \equiv 0$ is realizable; this excludes six homogeneous geometries at once, among them the flat three-torus. We also compute the second variation of the total absolute curvature at the round sphere and determine its sign in each sector of the York decomposition.

**MSC 2020.** 53C24 (primary); 53C42, 53A07, 58D17.

**Keywords.** isometric embedding, hypersurfaces, Codazzi equation, Baire category, total absolute curvature.

---

## 1. Introduction

A Riemannian three-manifold need not embed isometrically in $E^4$. The obstruction is classical in outline: the Gauss equation determines the second fundamental form algebraically on the nondegenerate branch, and realizability then reduces to the Codazzi equation for that determined tensor. In Lorentzian signature this reduction is due to Bryan, Ivaki and Scheuer [BIS], whose Theorem 3.4 shows that $O = \sqrt{\det\mathcal E}\,E^{-1}$ is Codazzi if and only if the universal cover of a negatively curved closed three-manifold embeds in $\mathbb R^{3,1}$ as a locally convex spacelike hypersurface; the driving tensor is the adjugate of the Einstein endomorphism, which is the cross curvature tensor of Chow and Hamilton [CH]. The Riemannian case, together with the analysis of the resulting operator, is developed in [T1], whose Theorems A–F we use.

This paper asks how large the realizable set is. The answer is that it is small in the sense of Baire.

**Theorem 1.1.** *There is a neighbourhood $\mathcal V$ of the round metric $\gamma$ in $\mathcal U$ such that $\mathcal R \cap \mathcal V$ is nowhere dense in $\mathcal V$. In particular $\mathcal R$ is meager near $\gamma$.*

The mechanism is a single uniform estimate. At $\gamma$ the linearisation $DF_\gamma$ is bounded below on transverse-traceless tensors; since $g \mapsto DF_g$ is continuous in operator norm on $\mathcal U$, the bound persists on a neighbourhood, and one may push a straight ray out of $\mathcal R$ from every point of it in a *fixed* direction. The fixed direction is what makes the argument work: the transverse-traceless condition is $g$-dependent, but the ray never needs to respect it.

Section 4 gives an unrelated and elementary obstruction on the degenerate branch.

**Theorem 1.2.** *A closed hypersurface of $E^4$ satisfies $\det\mathbb M \ge R^{-6}$ at any point of maximal distance $R$ from the origin. Consequently no compact Riemannian three-manifold with $\det\mathbb M \equiv 0$ is realizable.*

The hypothesis of compactness is not removable: $S^2(r)\times\mathbb R$ has $\det\mathbb M \equiv 0$ and is realizable as a round cylinder in $E^3\times\mathbb R$.

Section 5 computes the second variation of total absolute curvature at $\gamma$ and identifies its kernel. The functional $J[g] = \int\sqrt{\det\mathbb M}\,dV_g$, its constancy on $\mathcal R$, and its stationarity there are known in Lorentzian signature [BIS, Thm 4.15]; the second variation and the identification of its kernel are not, and neither is the degree identity of Proposition 5.1, which has no hyperbolic analogue.

---

## 2. Notation and standing hypotheses

$\Sigma$ is a closed oriented **simply connected** three-manifold, $k \ge 4$, $\alpha \in (0,1)$; the reader may take $\Sigma = S^3$ throughout, which is the only case used. For a metric $g$ write $\mathrm{Ric}$, $R$ for its Ricci and scalar curvature, $G = \mathrm{Ric} - \tfrac R2 g$ for the Einstein tensor, and $\mathbb M = -G$ for the corresponding endomorphism, $\mathbb M^a{}_b = -g^{ac}G_{cb}$.

Set
$$\mathcal U = \{\, g \in \mathcal M^{k,\alpha}(\Sigma) : \det\mathbb M(g) > 0 \,\},$$
an open subset of the Banach manifold of $C^{k,\alpha}$ metrics. On $\mathcal U$ define
$$\tilde K(g) = \sqrt{\det\mathbb M}\;\mathbb M^{-1}, \qquad F(g) = \mathrm{Cod}\big(\tilde K(g)\big),$$
where $\mathrm{Cod}(A)_{abc} = \nabla_a A_{bc} - \nabla_b A_{ac}$. By [T1, Thm A], $\tilde K$ solves the Gauss equation identically on $\mathcal U$, so
$$\mathcal R = F^{-1}(0) \subset \mathcal U$$
is exactly the set of metrics realizable as isometrically **immersed** hypersurfaces of $E^4$ on the nondegenerate branch. *(Gauss and Codazzi give an immersion; embeddedness is a further condition, imposed where needed in §5.)* *Simple connectivity is used here and only here: Gauss and Codazzi give a local immersion, and the passage to a global one, unique up to a rigid motion, is the fundamental theorem of hypersurfaces on a simply connected domain. For general $\Sigma$, $F^{-1}(0)$ is the locally realizable set and a holonomy condition is required in addition.*

$\gamma$ denotes the round metric of curvature $1$. $TT_\gamma$ denotes the space of $\gamma$-transverse-traceless symmetric $2$-tensors.

**Lemma 2.1.** *$F : \mathcal U \to C^{k-3,\alpha}$ is $C^2$.*

*Proof.* $\mathbb M$ is a polynomial in $g^{-1}$ and the second derivatives of $g$; $\det\mathbb M$ is a polynomial in $\mathbb M$; $\sqrt{\;\cdot\;}$ is smooth on $(0,\infty)$ and $\det\mathbb M > 0$ on $\mathcal U$; $\mathbb M^{-1}$ is smooth where $\det\mathbb M \ne 0$; and $\mathrm{Cod}$ is one further derivative and is linear. Composition of smooth algebraic operations with differentiation. $\square$

---

## 3. Nowhere density

**Proposition 3.1 (the bound at $\gamma$).** *There is $c_1 > 0$ with $\|DF_\gamma h\| \ge c_1\|h\|$ for all $h \in TT_\gamma$.*

*Proof.* This is [T1, Thm B(5)]: $DF_\gamma$ has closed range, and its kernel is the sum of the conformal and Lie directions, which meets $TT_\gamma$ trivially. Closed range gives $\|DF_\gamma h\| \ge c\,\mathrm{dist}(h,\ker DF_\gamma)$. Since $\ker DF_\gamma$ is the conformal-plus-Lie summand and the York decomposition is a topological direct sum, the angle between $TT_\gamma$ and $\ker DF_\gamma$ is bounded away from zero, so $\mathrm{dist}(h,\ker DF_\gamma) \ge c'\|h\|$ on $TT_\gamma$; combining gives the bound.

*Why the constant is uniform, as motivation rather than proof.* By [T1, Thm B(2)], $DF_\gamma|_{TT} = \mathrm{Cod}\circ\big((-\Delta+2)/2\big)$; on the transverse-traceless tower of $S^3$ the rough Laplacian has eigenvalues $\mu_n = -\big(n(n+2)-2\big)$, $n\ge2$, so the multiplier is $n(n+2)/2 \ge 4$, increasing in $n$. The principal symbol satisfies $\|\sigma(\mathrm{Cod})(\xi)H\|^2 = 2|\xi|^2\|H\|^2$ on symbol-transverse-traceless tensors [T1, Thm B(4)]. Neither statement is by itself a Hölder-norm estimate; the estimate is B(5). $\square$

**Proposition 3.2 (uniformity).** *There are a neighbourhood $\mathcal V \ni \gamma$ in $\mathcal U$ and $c_2 > 0$ with*
$$\|DF_g h\| \ge c_2\|h\| \qquad \text{for all } g \in \mathcal V \text{ and all } h \in TT_\gamma .$$

*Proof.* By Lemma 2.1 the map $g \mapsto DF_g$ is continuous into the bounded operators, so there is $\mathcal V$ with $\|DF_g - DF_\gamma\| < c_1/2$ on $\mathcal V$. For $h \in TT_\gamma$,
$$\|DF_g h\| \ge \|DF_\gamma h\| - \|DF_g - DF_\gamma\|\,\|h\| \ge \tfrac{c_1}{2}\|h\| . \qquad\square$$

The subspace $TT_\gamma$ is fixed throughout. It is *not* claimed that $h$ is transverse-traceless with respect to $g$; the estimate does not require it.

**Proof of Theorem 1.1.** Shrinking $\mathcal V$, assume also that $\|D^2F\| \le C$ on $\mathcal V$ (Lemma 2.1) and that $\mathcal V$ is convex.

$\mathcal R \cap \mathcal V$ is closed in $\mathcal V$, being the preimage of the closed set $\{0\}$ under a continuous map.

Fix $h \in TT_\gamma$ with $\|h\| = 1$; such $h$ exists, the transverse-traceless tower of $S^3$ being nontrivial. Let $g \in \mathcal R\cap\mathcal V$ and $t > 0$ small enough that $g + th \in \mathcal V$. Taylor's theorem with $F(g) = 0$ gives
$$\|F(g+th)\| \;\ge\; t\,\|DF_g h\| - \tfrac{C}{2}t^2 \;\ge\; t\big(c_2 - \tfrac{C}{2}t\big),$$
which is strictly positive for $0 < t < 2c_2/C$. Hence $g + th \notin \mathcal R$ for all such $t$.

So no point of $\mathcal R\cap\mathcal V$ is interior to it: every ball about $g$ contains points $g+th$ of $\mathcal V\setminus\mathcal R$. A closed set with empty interior is nowhere dense, and a nowhere dense set is meager. $\square$

**Remark 3.3.** The estimate is what carries the argument past a familiar difficulty. A single ray through $\gamma$ shows only that $\gamma$ is not interior to $\mathcal R$. Proposition 3.2 gives the same conclusion at *every* point of $\mathcal R$ near $\gamma$, which is what nowhere density requires.

**Remark 3.4.** Meagerness is a statement of Baire category and not of measure. No claim is made that $\mathcal R$ is null for any measure on $\mathcal M^{k,\alpha}$, and the two notions are independent in infinite dimensions.

**Remark 3.5.** The result is local to $\gamma$. A global statement would need Proposition 3.2 uniformly away from the round metric, which the present argument does not supply.

---

## 4. The degenerate branch

$\mathcal U$ excludes $\det\mathbb M = 0$. On that branch [T1, Thm A(3)] is silent, and the question of which metrics with $\det\mathbb M \equiv 0$ are realizable is not addressed by the operator $F$ at all. For compact $\Sigma$ it is settled elementarily.

**Lemma 4.1.** *Let $\Sigma \subset E^4$ be a closed hypersurface and $p \in \Sigma$ a point of maximal distance $R$ from the origin. With respect to the outward normal, every principal curvature at $p$ satisfies $\kappa_i \ge 1/R$.*

*Proof.* $\Sigma$ lies in the closed ball $B_R$, and $\partial B_R$ is tangent to $\Sigma$ at $p$. A hypersurface lying inside a sphere and touching it has principal curvatures at the contact point at least those of the sphere, with the common outward orientation; in the convention of [T1], $K_{ab} = -N\cdot\partial_a\partial_b x$, the outward normal on a sphere of radius $R$ gives $K = R^{-1}g$. With the inward normal both signs reverse and $\kappa_i \le -1/R$; the conclusion below is unaffected, $\det\mathbb M$ being a square. $\square$

**Proof of Theorem 1.2.** By Lemma 4.1, $\det K \ge R^{-3}$ at $p$. By [T1, Thm A(1)], $\det\mathbb M = (\det K)^2$, so $\det\mathbb M \ge R^{-6} > 0$ at $p$. A metric with $\det\mathbb M \equiv 0$ therefore admits no realization as a closed hypersurface. $\square$

**Corollary 4.2.** *The following compact geometries are not realizable: $S^2\times S^1$ with the product metric; the flat three-torus and all compact flat quotients; compact quotients of $H^2\times\mathbb R$; and compact quotients of Bianchi I. *(Bianchi I is the flat model $\mathbb R^3$ and is not itself compact; the statement concerns its compact quotients.)**

*Proof.* Each has $\det\mathbb M \equiv 0$. For $S^2(r)\times S^1$: $\mathrm{Ric} = \mathrm{diag}(r^{-2},r^{-2},0)$, $R = 2r^{-2}$, $\mathbb M = \mathrm{diag}(0,0,r^{-2})$. For the flat cases $\mathbb M \equiv 0$. $\square$

**Remark 4.3.** Compactness is essential, not technical. $S^2(r)\times\mathbb R$ has the same $\mathbb M$ pointwise and *is* realizable: the round cylinder $S^2(r)\times\mathbb R \subset E^3\times\mathbb R = E^4$ has $K = \mathrm{diag}(r^{-1},r^{-1},0)$, $\operatorname{adj}K = \mathbb M$, and $\nabla K = 0$, so Codazzi holds. It has no farthest point.

**Remark 4.4.** Theorem 1.2 says nothing when $\det\mathbb M$ vanishes on a proper subset of a compact $\Sigma$. There the operator is undefined on the zero set and Lemma 4.1 yields no contradiction.

**Remark 4.5.** Corollary 4.2 excludes the flat three-torus by elementary geometry. Arguments in the literature reaching the same conclusion through the $C^1$/$C^2$ regularity divide and the $h$-principle are not needed for this case.

---

## 5. The second variation of total absolute curvature

For $g \in \mathcal U$ set
$$J[g] = \int_\Sigma \sqrt{\det\mathbb M}\;dV_g .$$

**Proposition 5.1 (degree identity).** *If $g \in \mathcal R$ is realized by an embedding onto the boundary of a compact region, then $\sqrt{\det\mathbb M} = |\det K|$ pointwise and $\int \det K\,dV = \deg(\nu)\,|S^3| = \pm2\pi^2$, the sign being that of the chosen normal.*

*Proof.* Immediate from $\det\mathbb M = (\det K)^2$ and the degree formula for the Gauss map of a closed hypersurface. $\square$

*Orientation.* For an arbitrary choice of unit normal $\deg(\nu) = \pm1$, so the invariant statement is $\big|\int\det K\,dV\big| = 2\pi^2$; with the outward normal, $\deg\nu = +1$.

By Chern–Lashof, $\int|\det K|\,dV \ge |S^3|$ with equality iff the immersion is convex, so $J[g] < 2\pi^2$ certifies non-realizability. The implication is one-directional: $J \ge 2\pi^2$ carries no information. The equality clause requires $\mathbb M$ positive definite, not merely $\det\mathbb M > 0$.

*The signed and unsigned integrals must be distinguished. The first is topological and is unchanged by corrugation of arbitrary amplitude; the second is the Chern–Lashof quantity and departs from $2\pi^2$ as soon as $\det K$ changes sign. They coincide while $\det K$ keeps one sign.*

**Theorem 5.2.** *At the round metric, $\delta J = 0$ in every direction, $\delta^2 J = 0$ on conformal and Lie directions, and*
$$\delta^2 J(h,h) \;=\; -\tfrac{1}{16}\big\langle h,\;(\Delta-2)(\Delta-3)h \big\rangle \qquad (h \in TT_\gamma).$$
*In particular the second variation is strictly negative on transverse-traceless directions and vanishes on conformal and Lie directions.*

*Proof.* **The expansion.** At $\gamma$ we have $\mathbb M = \mathbb I$, so along $g_t = \gamma + th$ write $\mathbb M(g_t) = \mathbb I + A(t)$ with $A(0) = 0$. For a $3\times3$ matrix,
$$\sqrt{\det(\mathbb I + A)} \;=\; 1 + \tfrac12\operatorname{tr}A + \tfrac18(\operatorname{tr}A)^2 - \tfrac14\operatorname{tr}(A^2) + O(A^3),$$
so the entire second-order coefficient is determined by $\operatorname{tr}A$ and $\operatorname{tr}(A^2)$. These are supplied by two exact pointwise identities, valid for every metric:
$$\operatorname{tr}\mathbb M = \tfrac R2, \qquad \operatorname{tr}(\mathbb M^2) = |G|^2_g,$$
the second immediate from $\mathbb M = -G$ as an endomorphism. Hence
$$\operatorname{tr}A = \tfrac12\big(R(g_t) - R(\gamma)\big), \qquad \operatorname{tr}(A^2) = |G(g_t)|^2 - 2\operatorname{tr}A - 3 ,$$
and the expansion of $J$ to second order requires only $R$ and $|G|^2$ to second order along $g_t$, together with $dV_{g_t} = \big(1 + \tfrac12\operatorname{tr}_\gamma h\,t + O(t^2)\big)dV_\gamma$.

**Reduction on $TT_\gamma$.** Let $h \in TT_\gamma$. The linearised scalar curvature is
$$R^{(1)} = -\Delta(\operatorname{tr}h) + \operatorname{div}\operatorname{div}h - \langle h,\mathrm{Ric}\rangle ,$$
and all three terms vanish: the first and third because $\operatorname{tr}_\gamma h = 0$ (with $\mathrm{Ric} = 2\gamma$), the second by transversality. Hence
$$\operatorname{tr}A \;=\; \tfrac12\big(R(g_t) - 6\big) \;=\; \tfrac12 R^{(2)}t^2 + O(t^3)$$
**begins at second order**, so $(\operatorname{tr}A)^2 = O(t^4)$ and the quadratic term of the matrix expansion drops out entirely. Only two contributions survive at order $t^2$:
$$\tfrac12\big[\operatorname{tr}A\big]_{t^2} - \tfrac14\big[\operatorname{tr}(A^2)\big]_{t^2} \;=\; \tfrac14 R^{(2)} - \tfrac14\big|\mathbb M^{(1)}\big|^2 .$$
For the volume element, $\operatorname{tr}_\gamma h = 0$ gives $dV_{g_t} = \exp\big(-\tfrac14t^2|h|^2\big)dV_\gamma + O(t^3)$. Multiplying,
$$\Big[\sqrt{\det\mathbb M}\;dV_{g_t}\Big]_{t^2} \;=\; \tfrac14\Big(R^{(2)} - \big|\mathbb M^{(1)}\big|^2 - |h|^2\Big)\,dV_\gamma .$$
So the entire second variation on $TT_\gamma$ is governed by two objects: the second variation of the scalar curvature and the first variation of the Einstein endomorphism. Both are standard on an Einstein background: with $\mathbb M^{(1)} = -G^{(1)} - h$ as endomorphisms and $\mathrm{Ric}^{(1)} = -\tfrac12\Delta_L h$ for transverse-traceless $h$, where $\Delta_L$ is the Lichnerowicz Laplacian, evaluating on the eigenmodes of $\Delta$ and collecting gives the stated form.

**The kernel directions.** Vanishing along $\ker DF_\gamma$ is structural: $J \equiv 2\pi^2$ on $\mathcal R$ by Proposition 5.1, and $J$ is diffeomorphism invariant, so all derivatives vanish along directions tangent to $\mathcal R$. Conformal directions are radial graphs and hence realizable; Lie directions are diffeomorphisms. This gives $\ker\delta^2 J \supseteq \ker DF_\gamma$.

**The sign on $TT_\gamma$.** On the transverse-traceless tower $\Delta$ has eigenvalues $\le -6$, so $(\Delta-2)(\Delta-3) > 0$ there and $\delta^2 J < 0$ strictly. $\square$

**Remark 5.3.** Two stronger statements are *not* claimed. First, that $\ker\delta^2J$ as a bilinear form equals $\ker DF_\gamma$: that would require the mixed terms between the three sectors, which are not computed here. Second, that $\gamma$ is a strict local maximum of $J$ transverse to $\mathcal R$: that would require a local manifold structure for $\mathcal R$, and the equivariant implicit-function construction is not carried out in [T1]. What is established is the sign of the quadratic form in each of the three decomposed directions.

The coefficients so obtained, $\delta^2J/\|h\|^2$ at the transverse-traceless levels $n = 2,3,4,5$, are
$$-\tfrac92, \quad -15, \quad -\tfrac{75}{2}, \quad -\tfrac{315}{4},$$
which are $-\tfrac1{16}(\Delta-2)(\Delta-3)$ evaluated at $\Delta = -6,-13,-22,-33$. These were also obtained independently by direct numerical evaluation of $J$ along $g_t = \gamma + th$, agreeing to the extraction precision; the scripts are deposited with the archive.

**Proposition 5.4 (a negative).** *$J$ is not a second-order selector on the conformal sector. For $g = e^{2u}\gamma$ the conformal factors cancel between $\sqrt{\det\mathbb M}$ and the volume element, giving*
$$J[e^{2u}\gamma] = \int_{S^3}\sqrt{\det\big[(1-\Delta u)\mathbb I + \nabla^2u - du\otimes du\big]}\,dV_\gamma$$
*to all orders. The second-order term vanishes identically by Bochner, the third vanishes, and the onset is quartic.*

*Proof.* **The cancellation.** Under $g = e^{2u}\gamma$ in three dimensions the Einstein endomorphism transforms so that
$$\mathbb M(e^{2u}\gamma) = e^{-2u}\Big[(1-\Delta u)\mathbb I + \nabla^2u - du\otimes du\Big],$$
all derivatives taken with respect to $\gamma$. Taking determinants, $\det\mathbb M$ acquires a factor $e^{-6u}$, hence $\sqrt{\det\mathbb M}$ a factor $e^{-3u}$; and $dV_g = e^{3u}dV_\gamma$. The two factors cancel exactly and to all orders, giving the displayed formula.

**Second order.** Writing $A = -(\Delta u)\mathbb I + \nabla^2 u$ and using the expansion of $\sqrt{\det(\mathbb I+A)}$ above, with $\operatorname{tr}A = -3\Delta u + \Delta u = -2\Delta u$ and, since $\operatorname{tr}\big((\Delta u)^2\mathbb I\big) = 3(\Delta u)^2$ in three dimensions,
$$\operatorname{tr}(A^2) = 3(\Delta u)^2 - 2(\Delta u)^2 + |\nabla^2u|^2 = (\Delta u)^2 + |\nabla^2u|^2 ,$$
so that $\tfrac18(\operatorname{tr}A)^2 - \tfrac14\operatorname{tr}(A^2) = \tfrac14(\Delta u)^2 - \tfrac14|\nabla^2u|^2$. With the $du\otimes du$ term the second-order integrand contributes $\tfrac14(\Delta u)^2 - \tfrac14|\nabla^2u|^2 - \tfrac12|\nabla u|^2$, and Bochner's identity on the unit $S^3$, $\int|\nabla^2u|^2 = \int(\Delta u)^2 - 2\int|\nabla u|^2$, annihilates it. $\square$

**Remark 5.5.** $J$ is blind on the rotationally symmetric class: for a surface of revolution the integrand reduces to $4\pi\sin^2\psi\,|d\psi|$, whose value depends only on the sweep of the profile angle. Any monotone sweep gives $2\pi^2$.

---

## 6. Open problems

1. A global version of Theorem 1.1, requiring Proposition 3.2 uniformly away from $\gamma$.
2. Compact $\Sigma$ with $\det\mathbb M$ vanishing on a proper subset (Remark 4.4).
3. A second-order selector on the conformal sector, which by Proposition 5.4 is not $J$.
4. Whether $\mathcal R$ is null as well as meager, for a natural measure on $\mathcal M^{k,\alpha}$.

---

## References

[BIS] P. Bryan, M. N. Ivaki and J. Scheuer, *Negatively curved three-manifolds, hyperbolic metrics, isometric embeddings in Minkowski space and the cross curvature flow*, arXiv:1906.02381.

[CH] B. Chow and R. S. Hamilton, *The cross curvature flow of 3-manifolds with negative sectional curvature*, Turkish J. Math. **28** (2004), 1–10.

[CL] S.-S. Chern and R. K. Lashof, *On the total curvature of immersed manifolds*, Amer. J. Math. **79** (1957), 306–318.

[T1] J. Thrussell, *The Einstein adjugate and the Codazzi obstruction: realizability of Riemannian three-manifolds as hypersurfaces of Euclidean four-space*, Zenodo, DOI 10.5281/zenodo.21978286.

*Verification scripts for the computations reported in §5 are deposited with the archive, DOI 10.5281/zenodo.21264118.*
