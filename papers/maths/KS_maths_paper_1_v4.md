# The Einstein adjugate and the Codazzi obstruction: realizability of Riemannian three-manifolds as hypersurfaces of Euclidean four-space

**Jay Thrussell**

**Version 4, September 2026.** Independent researcher. Correspondence: jaythrussell@gmail.com.

*Changes from version 3: the Chern–Lashof normalisation convention is stated in §5; Theorem C's scope is made explicit; `inputenc` is loaded so that accented names typeset correctly; and the prefatory discussion of prior art is shortened, its substance now sitting in §1 and §2 where it belongs. (15 October 2026: Theorem D(2) now names the family it excludes.) Changes from version 2: the reduction of §3 was identified as prior art in Lorentzian signature and the claim of novelty narrowed accordingly. From version 1: §10 restated as an odd-$n$ statement; the §9 flexibility threshold updated; several proofs given in full.*

*Verification scripts, the numbered test suite and the supporting programme documents are deposited at Zenodo, concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118), which resolves to the current version. Appendix V indexes every displayed result against the script that reproduces it in exact arithmetic, and discloses the use of large-language-model systems in derivation-checking and computation.*

---

## Abstract

For a Riemannian three-manifold $(\Sigma, g)$, the Gauss equation of a hypersurface immersion into Euclidean four-space $E^4$ determines the second fundamental form algebraically: if $M := -G$ denotes the negative Einstein endomorphism of $g$, the Gauss equation reads $M = \operatorname{adj}(K)$, and wherever $\det M > 0$ the tensor $\tilde K := \sqrt{\det M}\,M^{-1}$ satisfies $\operatorname{adj}(\tilde K) = M$ *identically*, for every metric, whether or not it is realizable. That such a $K$ is unique when it exists is the classical rigidity theorem of Beez and Killing, and the complementary observation — that the determining formula is defined on all of $\{\det M>0\}$ and solves the Gauss equation by construction there — is known in Lorentzian signature, where Bryan, Ivaki and Scheuer (2019) prove that the corresponding tensor is Codazzi if and only if the universal cover embeds in $\mathbb R^{3,1}$ as a locally convex spacelike hypersurface. **The novelty claimed here is not that reduction but the analysis of the operator it defines.** Realizability of $g$ as a hypersurface of $E^4$ on the nondegenerate branch is therefore governed by a single first-order condition, the Codazzi equation $\mathrm{Cod}(\tilde K) = 0$, applied to a tensor built pointwise from the curvature of $g$. We study the resulting *realizability operator* $F(g) = \mathrm{Cod}(\tilde K(g))$. Main results: (A) the algebraic reduction, with a pointwise existence gate $\det M \geq 0$ and the dichotomy that positive-definiteness of $M$ is exactly local convexity; (B) at the round sphere the linearisation factorises as $DF_\gamma|_{TT} = \mathrm{Cod}\circ\frac{-\Delta+2}{2}$, its kernel is precisely the (non-direct) sum of conformal and Lie-derivative directions, the transverse-traceless sector is rigidly excluded, and $DF_\gamma|_{TT}$ has closed range; (C) on the convex cone $\{M>0\}$, solutions of $F(g)=0$ are realized at finite amplitude as boundaries of convex bodies, star-shaped, hence radial graphs over $S^3$, unique up to rigid motion; (D) on doubly warped ("shell") metrics the first-order deformation problem for the radial coefficient is solved completely: the linearised residual is computed in closed form on a general base, including a term $\mathfrak D(r)\,T_{ab}[Y]$ absent on the round base, and its kernel is exactly the shell harmonics $\ell \in \{0,1\}$; (E) the $\ell=1$ tangent directions, though annihilated at first order, meet a second-order obstruction that is pure $\ell = 2$, and within the natural drift class the second-order extension is removed at an explicitly predicted amplitude, confirmed on three disjoint non-round bases, at which the three families of the residual vanish simultaneously and nowhere else. A separate proposition decomposes the $\ell=1$ kernel invariantly into ambient translations and irreducible deformation moduli by means of the linearised scalar curvature. Three fully independent derivations of the shell classification are given — foliation identities, direct linearisation of the algebraic chain, and explicit embeddings — and every displayed formula is reproduced in exact arithmetic in the appendix.

---

## 1. Introduction

The isometric embedding of Riemannian manifolds into Euclidean spaces has two classical regimes. In high codimension the problem is flexible (Nash); in the rigid regime — hypersurfaces, high regularity — the second fundamental form is strongly constrained by the intrinsic curvature. This paper concerns the sharpest such case for three-manifolds: hypersurfaces of $E^4$, where the codimension is one and the Gauss equation determines the *entire* candidate second fundamental form pointwise and algebraically from the curvature.

That the metric determines the second fundamental form in this situation is classical. The Beez–Killing rigidity theorem states that a hypersurface of $E^{n+1}$ whose second fundamental form has rank $\geq 3$ everywhere is locally rigid: the first fundamental form determines the second, and the immersion is unique up to an ambient isometry (Beez 1876; Killing 1885; see Chen 2013 for the modern statement and Dajczer–Gromoll 1985 for the deformable rank-$\leq2$ complement of Sbrana and Cartan). For $n=3$ the hypothesis is exactly $\det K \neq 0$, and the classical determination is the branch statement of Theorem A(3) below.

The reduction this paper starts from is the complementary reading of that determination, the identity of §3 — **classical in substance, and recorded in the literature in the opposite signature; see the discussion of Bryan, Ivaki and Scheuer (2019) below**: writing $M$ for the negative Einstein endomorphism of the metric, the Gauss equation of any hypersurface of flat space is exactly $M = \operatorname{adj}(K)$, and on $\{\det M > 0\}$ the candidate
$$
\tilde K \;=\; \sqrt{\det M}\; M^{-1}
$$
satisfies the Gauss equation *by construction*. The classical theorem presupposes an immersion and concludes that $K$ is unique; the formula above presupposes only a metric, and is defined whether or not any immersion exists. On the nondegenerate branch the one remaining integrability condition is Codazzi's, so realizability of a metric as a hypersurface of $E^4$ collapses to the vanishing of a single first-order, overdetermined operator
$$
F(g) \;=\; \mathrm{Cod}\big(\tilde K(g)\big),
$$
which we call the **realizability operator**. Rigidity thereby becomes a statement about an operator on metrics rather than about a given immersion, and the subject of the paper is the structure of $\{F = 0\}$.

**What is new here, stated plainly.** The reduction above, and the tensor that effects it, are not new. In Lorentzian signature Bryan, Ivaki and Scheuer (2019) prove that $O = \sqrt{\det\mathcal E}\,E^{-1}$ is Codazzi if and only if the Riemannian universal cover of a negatively curved closed three-manifold embeds isometrically into $\mathbb R^{3,1}$ as a locally convex, co-compact, spacelike hypersurface; their equation (3.7) is the tensor, their (3.6) is $\mathcal E = \operatorname{adj}(\mathcal W)$, and their Remark 3.3 is the statement that extrinsic geometry is determined by intrinsic. Their Theorem 4.15 further shows that the Einstein volume $\int\sqrt{\det\mathcal E}\,d\mu$ is monotone along the cross curvature flow, with derivative vanishing exactly when $O$ is Codazzi. The difference from what follows is **signature alone**: their $E>0$ corresponds to negative sectional curvature with a Minkowski ambient, while $M>0$ here corresponds to positive curvature with a Euclidean ambient. Chow and Hamilton (2004), who introduced the flow, note explicitly that the positive-curvature case exists and that they will not treat it.

That literature uses the Codazzi condition as a **hypothesis** and then studies a flow. It does not treat $F(g) = \mathrm{Cod}(\tilde K(g))$ as an operator on the space of metrics: there is no linearisation, no computation of the kernel, no closed-range statement, no transverse-traceless exclusion, no classification on warped classes and no second-order analysis. **Theorems B through F are what this paper claims**, together with the Euclidean-specific consequences of §5 — in particular that on the convex cone the degree of the Gauss map forces a finite-amplitude realization, which has no hyperbolic analogue.

**Main results.**

- **Theorem A (§3).** The algebraic reduction; the pointwise existence gate $\det M = (\det K)^2 \geq 0$, which excludes, e.g., hyperbolic space pointwise; the branch structure $\tilde K = \mathrm{sign}(\det K)\,K$ (the explicit form of the Beez–Killing determination); and the dichotomy $M > 0 \iff K$ definite $\iff$ local convexity, strictly stronger than $\det M > 0$, which permits signature $(+,-,-)$ — realized by an explicit complete hypersurface of revolution.
- **Theorem B (§4).** At the round metric $\gamma$ on $S^3$, $DF_\gamma$ vanishes on conformal and Lie-derivative directions and factorises on the transverse-traceless (TT) complement as $\mathrm{Cod}\circ\frac{-\Delta+2}{2}$; the kernel is exactly $\mathrm{conformal} + \mathrm{Lie}$ (the sum is not direct); no TT Codazzi tensors exist on $S^3$; the principal symbol of $\mathrm{Cod}$ satisfies the exact identity $\Vert \sigma(\mathrm{Cod})(\xi)H\Vert^2 = 2|\xi|^2\Vert H\Vert^2$ on symbol-TT tensors; and $DF_\gamma|_{TT}$ is bounded below with closed range.
- **Theorem C (§5).** On $\{M > 0\}$, every solution of $F(g) = 0$ on $S^3$ is realized by an embedding onto the boundary of a convex body in $E^4$, star-shaped about every interior point, hence a radial graph over the unit sphere; the realization is unique up to rigid motion, and the statement is at finite amplitude.
- **Theorem D (§6).** On shell metrics $g_0 = A(r)^2dr^2 + \Phi(r)^2\hat\gamma_{S^2}$, the deformation $A \to A(1+\varepsilon Y(\theta,\varphi))$ has linearised residual computed in closed form for a general base: with $\Lambda = \ell(\ell+1)$ the $S^2$ spectrum,
$$
C_{rar} = -\tfrac{\Lambda-2}{2}\,\frac{A^3}{\Phi\sqrt{A^2-\Phi'^2}}\;\partial_a Y,\qquad
C_{abc} = -\tfrac{\Lambda-2}{2}\,\frac{\sqrt{A^2-\Phi'^2}}{A\,\Phi\,P}\big(\hat\gamma_{bc}\partial_aY - \hat\gamma_{ac}\partial_bY\big),\qquad
C_{rab} = \mathfrak D(r)\; T_{ab}[Y],
$$
with $T_{ab}[Y]$ the traceless Hessian on the unit $S^2$; the kernel of the full residual is exactly $\ell \in \{0,1\}$, and every multipole $\ell \geq 2$ is excluded. Three independent derivations are given in full.
- **Theorem E (§7).** The $\ell=1$ tangent's second-order obstruction is pure $\ell=2$, computed exactly; it is removable by two inequivalent routes; and within the drift class the removal occurs at the analytically predicted amplitude $\beta = -\Phi A^2\lambda/\Phi'$, confirmed on three disjoint non-round bases. The residual is exactly quadratic in the drift scale and the three families vanish simultaneously there and nowhere else; the $(\Lambda-2)$ families vanish to second order and the $\mathfrak D$ family to first, so on a general base the zero is transversal, the round base being the degenerate tangential case.
- **Proposition F (§8).** The $\ell = 1$ kernel decomposes invariantly, under the linearised-scalar-curvature functional $\delta R[2u\gamma] = -4(\Delta+3)u$, into the four ambient translations of $E^4$ (the $S^3$ first harmonics, simultaneously conformal and Lie — the concrete non-directness of the sum in Theorem B) and irreducible deformation moduli with $\delta R \neq 0$.

Sections 9 and 10 are not load-bearing for the above: §9 places the results against the $C^1$/$C^2$ regularity divide (Nash–Kuiper flexibility below $\alpha<\tfrac17$ at $n=3$, the current codimension-one threshold; rigidity and the elliptic-point obstruction above), and §10 records the dimension-general form of the algebraic reduction.

**Related work.** Four bodies of literature adjoin this one, and the first contains the reduction itself.

*The cross curvature flow, and the Lorentzian form of the reduction.* Chow and Hamilton (2004) introduced the cross curvature flow, whose driving tensor $\operatorname{adj}E$ is the adjugate of the Einstein endomorphism. Bryan, Ivaki and Scheuer (2019) prove the embeddability characterisation quoted above and establish the monotonicity of the Einstein volume, with the Devil tensor of Chow–Hamilton identified as the squared Codazzi residual (their Lemma 4.8). This is the same algebraic reduction and the same integral functional as §§3 and 5 below, in the opposite signature. See also Buckland (2006) for short-time existence and Knopf–Young (2009) for stability.

*Embedding class one in general relativity.* The reduction of codimension-one realizability to Gauss-then-Codazzi is also classical in the relativity literature, going back to Eiesland (1925), where the necessary and sufficient condition is the existence of a symmetric tensor satisfying both equations; Karmarkar (1948) gives the eliminant for spherically symmetric four-metrics, later shown by Pandey and Sharma (1982) to be necessary but not sufficient without an auxiliary nondegeneracy hypothesis — the analogue of the branch condition $\det M>0$ used here.

*Classical hypersurface rigidity.* Beez (1876) and Killing (1885) give the determination discussed above; Allendoerfer (1939) extends it to higher codimension under a genericity hypothesis, and Berger–Bryant–Griffiths (1983) sharpen the generic picture. Sbrana (1909) and Cartan (1916) classify the deformable rank-$\leq2$ hypersurfaces, described through the Gauss parametrisation by Dajczer–Gromoll (1985). This literature studies immersions that are given; the operator $F$ is a condition on metrics that are not.

*Codazzi tensors on space forms.* Ferus (1981) proved that every Codazzi tensor in a space of constant curvature $K$ is locally of the Hessian-type form $b = \nabla^2 f + Kf g$; see Derdziński–Shen (1983) and the survey of Derdziński in Besse's *Einstein Manifolds*, with Merton (2013) correcting the two-eigenvalue statement there. Lemma B.3 below is an instance of that classification and is presented as such.

*Isometric-embedding formulations of gravity.* The Regge–Teitelboim programme (Regge–Teitelboim 1977; Paston–Franke 2007; Paston–Sheykin 2013; Sheykin–Paston 2014) treats spacetime as a surface in a flat ambient space with the embedding function as dynamical variable. It is disjoint from this work in three respects: Lorentzian, dynamical, and — decisively — in codimension $\geq 2$, the minimal global embedding of Schwarzschild requiring six ambient dimensions. In codimension $\geq 2$ the Gauss equation does not determine the second fundamental form algebraically; that programme therefore supplies a dynamical principle, and the reduction of §3 has no analogue there.

Against that background: the closed-range and factorisation structure of $F$, the shell classification of Theorem D, the second-order analysis of Theorem E and the splitting of Proposition F appear to be new, as does the Euclidean finite-amplitude statement of Theorem C. The algebraic reduction of §3 is **not** claimed as new. The finite-amplitude realization of Theorem C is an assembly of classical results and is labelled as such in §5. The rigidity/flexibility threshold literature is Borisov and Conti–De Lellis–Székelyhidi; the fundamental theorem of hypersurfaces at low regularity is due to S. Mardare.

**Conventions (fixed once, used throughout).** $[\nabla_a,\nabla_b]V^c = R^c{}_{dab}V^d$; $R_{ab} = R^c{}_{acb}$; for a $(0,2)$-tensor $[\nabla_a,\nabla_b]h_{cd} = -R^e{}_{cab}h_{ed} - R^e{}_{dab}h_{ce}$. Unit $S^3$: $R_{abcd} = \gamma_{ac}\gamma_{bd}-\gamma_{ad}\gamma_{bc}$, $\mathrm{Ric} = 2\gamma$, $R = 6$, $G = -\gamma$. Codazzi operator $\mathrm{Cod}(K)_{abc} = \nabla_aK_{bc} - \nabla_bK_{ac}$. **Two Laplace spectra occur and carry distinct glyphs:** on the unit $S^2$, $-\hat\Delta Y_\ell = \Lambda Y_\ell$ with $\Lambda = \ell(\ell+1)$; on the unit $S^3$, $-\Delta Y_\ell = \lambda_\ell Y_\ell$ with $\lambda_\ell = \ell(\ell+2)$. The first governs shell harmonics (§6–§7), the second the sphere's own harmonics (§4, §8).

---

## 2. Hypersurface preliminaries

Let $x : \Sigma^3 \to E^4$ be an immersion with unit normal $N$, induced metric $g$, second fundamental form $K_{ab} = -N\cdot\partial_a\partial_b x$ (sign fixed so the unit sphere with outward normal has $K = \gamma$). The structure equations of flat ambient space are

$$
\text{(Gauss)}\quad R_{abcd} = K_{ac}K_{bd} - K_{ad}K_{bc}, \qquad\qquad \text{(Codazzi)}\quad \nabla_aK_{bc} = \nabla_bK_{ac},
$$

and conversely (fundamental theorem of hypersurfaces; simply connected $\Sigma$) any pair $(g,K)$ satisfying both is realized by an immersion, unique up to rigid motion. In dimension three the Gauss equation contracts to a statement about the Einstein tensor alone. Writing $\mathbb M^a{}_b := -G^a{}_b$ (the *negative Einstein endomorphism*) and using an orthonormal frame in which $K = \mathrm{diag}(k_1,k_2,k_3)$: the sectional curvatures are $K_{ij} = k_ik_j$, and $G_{11} = R_{11} - \tfrac12 R = (K_{12}+K_{13}) - (K_{12}+K_{13}+K_{23}) = -K_{23}$, so

$$
\mathbb M = \mathrm{diag}(k_2k_3,\; k_1k_3,\; k_1k_2) = \operatorname{adj}(K). \tag{2.1}
$$

Equation (2.1) *is* the Gauss equation in dimension three: for a hypersurface of $E^4$, the negative Einstein endomorphism equals the adjugate of the shape operator. Equivalently, it is the polarised form of the classical fact that the even-order elementary symmetric functions of the principal curvatures are intrinsic for hypersurfaces of flat space (Labbi 2007).

---

## 3. Theorem A — the algebraic reduction

**Theorem A.** *Let $(\Sigma^3, g)$ be Riemannian, $\mathbb M = -G$ its negative Einstein endomorphism.*

1. *(Existence gate.) If $g$ is realized as a hypersurface of $E^4$ then $\det\mathbb M = (\det K)^2 \geq 0$ pointwise. In particular any metric with $\det\mathbb M < 0$ somewhere admits no realization; for constant curvature $\kappa$, $\mathbb M = \kappa\,\mathrm{Id}$ and $\det\mathbb M = \kappa^3$, so hyperbolic space is excluded pointwise.*
2. *(Gauss by construction.) On $\{\det\mathbb M > 0\}$ define $\tilde K := \sqrt{\det\mathbb M}\;\mathbb M^{-1}$. Then $\operatorname{adj}(\tilde K) = \mathbb M$ identically, i.e. $(g,\tilde K)$ satisfies the Gauss equation wherever it is defined, for every metric.*
3. *(Branch.) If $(g,K)$ satisfies Gauss with $\det K \neq 0$, then $\tilde K = \mathrm{sign}(\det K)\,K$; since Gauss is quadratic in $K$, realizability on the nondegenerate branch is equivalent to the single condition*
$$
F(g) := \mathrm{Cod}\big(\tilde K(g)\big) = 0.
$$
4. *(Convexity dichotomy.) $\mathbb M$ is positive definite iff $K$ is definite iff the hypersurface is locally convex. $\mathbb M$ cannot be negative definite ($\prod m_i = (\det K)^2 > 0$), and $\det\mathbb M > 0$ alone permits signature $(+,-,-)$.*

*Proof.* (1) is (2.1) plus $\det\operatorname{adj}(K) = (\det K)^2$ in dimension three. (2): let $\mathbb M$ have eigenvalues $m_1,m_2,m_3 > 0$; then $\tilde K$ has eigenvalues $\kappa_i = \sqrt{\det\mathbb M}/m_i$, and $\operatorname{adj}(\tilde K)$ has eigenvalues $\kappa_j\kappa_k = \det\mathbb M/(m_jm_k) = m_i$. (3): if $\mathbb M = \operatorname{adj}(K)$ with eigenvalues $k_i \neq 0$ then $m_i = k_jk_k$, $\det \mathbb M = (\det K)^2$, and $\kappa_i = |\det K|\,k_i/\det K$. (4): $m_i = k_jk_k > 0$ for all $i$ iff all $k_i$ share a sign; definiteness of $K$ is local convexity; and if exactly one principal curvature has the opposite sign — say $k_1<0<k_2,k_3$ — then $m_1 = k_2k_3>0$ while $m_2 = k_1k_3<0$ and $m_3 = k_1k_2<0$, giving signature $(+,-,-)$ with $\det\mathbb M = m_1m_2m_3>0$. $\square$

**Remark (relation to Beez–Killing rigidity).** Part (3) is the classical determination in explicit form: for $n=3$, Beez–Killing rigidity is the assertion that the system $k_jk_k = m_i$ has at most the two solutions $\pm K$, and what is added here is the closed formula $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ realising it. Part (2) is a different statement, and is not a rigidity result: $\tilde K$ is defined for *every* metric on $\{\det\mathbb M>0\}$ and satisfies the Gauss equation there whether or not the metric is realizable. Rigidity says that a solution, if one exists, is unique; part (2) says that a canonical candidate always exists. It is the latter that converts realizability into the single equation $F(g)=0$ and makes the operator-theoretic analysis of §§4–8 available.

**Example (a realizable metric with $\mathbb M$ indefinite).** On $\Sigma = (2m,\infty)\times S^2$ take $g = \big(1-\tfrac{2m}{\rho}\big)^{-1}d\rho^2 + \rho^2\hat\gamma$. The profile $z(\rho)$ with $z'^2 = \tfrac{2m}{\rho-2m}$, i.e. $z^2 = 8m(\rho-2m)$, realizes $g$ as a complete hypersurface of revolution in $E^4$. Its principal curvatures are $\kappa_{\mathrm{mer}} = -\tfrac{\sqrt{2m}}{2\rho^{3/2}}$, $\kappa_{\mathrm{sph}} = +\tfrac{\sqrt{2m}}{\rho^{3/2}}$ (twice), so $\mathbb M = \operatorname{adj}(K)$ has eigenvalues $\big(\tfrac{2m}{\rho^3}, -\tfrac{m}{\rho^3}, -\tfrac{m}{\rho^3}\big)$: $\det\mathbb M = 2m^3/\rho^9 > 0$ while $\mathbb M \not> 0$. Thus the convex cone of Theorem C is a proper subset of the realizable class, and the gate of part (1) is necessary, not sufficient.

**Remark (degenerate branch).** Where $\det\mathbb M = 0$ the correspondence between $F=0$ and realizability fails: the Gauss equation with $\det K = 0$ has a large solution family (flat metrics are the extreme case, cf. Hartman–Nirenberg 1959), and (3) is silent there. This is the rank-$\leq2$ regime of Sbrana and Cartan, where the classical rigidity also fails.

---

## 4. Theorem B — first-order rigidity at the round sphere

Let $\gamma$ be the unit round metric on $S^3$, where $\mathbb M(\gamma) = \gamma$ (as endomorphism, $\mathrm{Id}$), $\det\mathbb M = 1$, $\tilde K(\gamma) = \gamma$: the unit sphere itself, umbilic. Decompose symmetric 2-tensors as $h = h^{TT} + \big(\text{conformal} + \text{Lie}\big)$, where $h^{TT}$ is transverse-traceless.

**Theorem B.** *At $\gamma$:*
1. $DF_\gamma(2u\gamma) = 0$ *for all functions $u$, and $DF_\gamma(\mathcal L_\xi\gamma) = 0$ for all vector fields $\xi$.*
2. *On TT tensors,* $\;DF_\gamma\big|_{TT} = \mathrm{Cod}\circ\dfrac{-\Delta+2}{2}$, *an operator identity; on an eigenmode $-\Delta h = \lambda h$ the multiplier is $\tfrac{\lambda+2}{2} \geq 4$ (the TT spectrum on $S^3$ begins at $\lambda = 6$).*
3. *There are no nonzero TT Codazzi tensors on $S^3$: $\mathrm{Cod}(h) = 0$ with $h \in TT$ forces $-\Delta h = -3h$, off the spectrum. Hence $DF_\gamma|_{TT}$ is injective and*
$$
\ker DF_\gamma = \{\text{conformal}\} + \{\text{Lie}\} = TT^\perp,
$$
*where the sum is not direct: a conformal Killing field $\xi$ has $\mathcal L_\xi\gamma = \tfrac23(\mathrm{div}\,\xi)\gamma$, lying in both summands.*
4. *(Symbol.) For $\xi \neq 0$ and $H$ symmetric with $\mathrm{tr}\,H = 0$ and $\xi^aH_{ab}=0$ ("symbol-TT"),*
$$
\big\Vert \sigma(\mathrm{Cod})(\xi)H\big\Vert^2 = 2\,|\xi|^2\,\Vert H\Vert^2 \quad\text{exactly};
$$
*on the full symmetric space $\ker\sigma(\mathrm{Cod})(\xi) = \mathrm{span}\{\xi\otimes\xi\}$, one dimension; since $\mathrm{tr}(\xi\otimes\xi) = |\xi|^2 \neq 0$, either the trace-free condition or transversality alone removes it and yields injectivity, while transversality is what upgrades injectivity to the isometric identity above.*
5. *(Closed range.) $DF_\gamma|_{TT} : C^{k,\alpha} \to C^{k-3,\alpha}$ is bounded below with closed complemented range. The Hölder exponent is restricted to $\alpha\in(0,1)$ and the standard bundle form of the semi-Fredholm theorem does not apply, because $TT$ is not a subbundle; the proof gives two routes around this, one of which uses no pseudodifferential machinery.*

*Proof of (1).* The radial graphs $x = (1+u)\,\hat n : S^3 \to E^4$ have induced metric $g[u] = (1+u)^2\gamma + du\otimes du$ exactly (since $\hat n\cdot d\hat n = 0$), hence $F(g[u]) \equiv 0$ for all small $u$; differentiating at $u = \varepsilon v$ gives $DF_\gamma(2v\gamma) = 0$ because the $du\otimes du$ term is $O(\varepsilon^2)$. Naturality $F(\phi^*g) = \phi^*F(g)$ gives the Lie statement. $\square$

*Proof of (2).* Three ingredients, each on TT $h$ over the unit $S^3$.

*(i) The commutator constant.* From the maximally symmetric curvature, $R^e{}_{bda} = \delta^e{}_d\gamma_{ba} - \delta^e{}_a\gamma_{bd}$ and $\gamma^{cd}R^e{}_{cda} = -2\delta^e{}_a$ (note the sign: this contraction is *not* the Ricci contraction). Hence for traceless $h$,
$$
\gamma^{cd}[\nabla_d,\nabla_a]h_{bc} = -\gamma^{cd}R^e{}_{bda}h_{ec} - \gamma^{cd}R^e{}_{cda}h_{be} = h_{ab} + 2h_{ab} = 3h_{ab},
$$
so with $\nabla^ch_{bc}=0$, $\;\nabla^c\nabla_ah_{bc} = 3h_{ab}$.

*(ii) Curvature variations.* $\delta R_{ab} = \tfrac12(\nabla^c\nabla_ah_{bc} + \nabla^c\nabla_bh_{ac} - \Delta h_{ab} - \nabla_a\nabla_b\,\mathrm{tr}h) = 3h_{ab} - \tfrac12\Delta h_{ab}$; $\delta R = \gamma^{ab}\delta R_{ab} - h^{ab}R_{ab} = 0$; hence $\delta G_{ab} = -\tfrac12\Delta h_{ab}$, an operator identity on TT. (Cross-check: the Lichnerowicz Laplacian on $S^3$ TT is $\Delta_L = -\Delta + 6$, and $\tfrac12\Delta_L h = 3h - \tfrac12\Delta h$.) As endomorphisms, $\delta\mathbb M = -h + \tfrac12\Delta h$ (the term $-h$ from raising an index with $g = \gamma + h$), which is traceless, so at $\mathbb M = \mathrm{Id}$,
$$
\delta\tilde{\mathbb K} = \tfrac12(\mathrm{tr}\,\delta\mathbb M)\,\mathrm{Id} - \delta\mathbb M = h - \tfrac12\Delta h \quad(\text{endomorphism});\qquad \delta K_{ab} = h_{ac}\tilde{\mathbb K}^c{}_b + \gamma_{ac}\,\delta\tilde{\mathbb K}^c{}_b = \tfrac{-\Delta+4}{2}h_{ab}
$$
(the index positions are not interchangeable here: $\delta\tilde{\mathbb K}$ is a variation of an endomorphism and $\delta K_{ab}$ of the lowered $(0,2)$-tensor, and lowering with the perturbed metric contributes exactly one further $+h$).

*(iii) The connection variation.* Varying $\mathrm{Cod}$ at the umbilic background $K_0=\gamma$, the Christoffel terms contribute $\delta\Gamma_{ajk} - \delta\Gamma_{jak} = \nabla_jh_{ak} - \nabla_ah_{jk} = -\mathrm{Cod}(h)_{ajk}$. Assembling,
$$
DF_\gamma(h) = \mathrm{Cod}(\delta K) - \mathrm{Cod}(h) = \mathrm{Cod}\Big(\tfrac{-\Delta+2}{2}\,h\Big). \qquad\square
$$

*Proof of (3).* Two routes. By Ferus's classification a Codazzi tensor on the constant-curvature $S^3$ is locally $h = \nabla^2f + f\gamma$. Taking the trace, $\mathrm{tr}\,h = \Delta f + 3f$, so $h$ is trace-free iff $-\Delta f = 3f$, i.e. iff $f$ is a first harmonic. Obata's identity then gives $\nabla^2f = -f\gamma$, whence $h = -f\gamma + f\gamma = 0$: the only trace-free Codazzi tensor of this form is zero, and a fortiori the only $TT$ one is. Directly, and self-contained: $\mathrm{Cod}(h)=0$ gives $\nabla_ah_{jk} = \nabla_jh_{ak}$; applying $\nabla^a$ and (i), $\Delta h_{jk} = \nabla^a\nabla_jh_{ka} = 3h_{jk}$, i.e. $-\Delta h = -3h$. The TT spectrum on $S^3$ is $\{6, 13, 22, \dots\}$; no eigenvalue $-3$. Both factors in (2) are then injective on TT (the multiplier has eigenvalues $\geq 4$; $\Delta$ preserves TT on $S^3$), and $DF_\gamma$ vanishes on the generating sets of $TT^\perp$ by (1). The overlap statement is Obata's identity: for $f$ an $S^3$ first harmonic ($\lambda = 3$), $\nabla\nabla f = -f\gamma$, so $\mathcal L_{\nabla f}\gamma = -2f\gamma$. $\square$

*Proof of (4).* $\sigma(\mathrm{Cod})(\xi)H_{ajk} = \xi_aH_{jk} - \xi_jH_{ak}$. Squaring, the two cross terms carry $\xi^jH_{jk} = 0$, leaving $2|\xi|^2\Vert H\Vert^2$. For the kernel on the full space: $\xi_aH_{jk} = \xi_jH_{ak}$ for all indices; contracting with $\xi^a$, $|\xi|^2H_{jk} = \xi_jw_k$ with $w_k = \xi^aH_{ak}$; symmetry forces $w \parallel \xi$, so $H \propto \xi\otimes\xi$, which is indeed annihilated. Injectivity from either condition is now immediate; the failure of the identity off the transverse condition is exhibited in Appendix V. $\square$

*Proof of (5).* TT is not a subbundle, so the semi-Fredholm theorem for injective-symbol operators does not apply verbatim; two standard repairs both close it. Either augment: $\mathcal A := (\mathrm{Cod}, \mathrm{div}, d\circ\mathrm{tr})$ is a first-order operator on the full symmetric bundle with injective symbol (the trace symbol kills $\mathrm{tr}H$; the divergence symbol kills $\xi^aH_{ab}$; then (4) leaves nothing) and kernel $\ker\mathcal A = \mathbb R\gamma$ (a divergence-free, constant-trace, Codazzi field has TT part Codazzi, hence zero by (3)); the elliptic estimate for $\mathcal A$ plus compactness delivers the lower bound on TT. This route uses no pseudodifferential machinery. Or retain the projection: $\Pi_{TT}$ is a zeroth-order pseudodifferential operator, bounded on $C^{k,\alpha}$ for $\alpha\in(0,1)$ and not on $C^k$, which fixes the exponent strictly between $0$ and $1$ throughout, and $P = (DF|_{TT})^*(DF|_{TT})$ is elliptic in the $\Psi$DO sense with the same conclusion. Complementation is by the order-zero projector $DF|_{TT}\,P^{-1}(DF|_{TT})^*$. $\square$

**Remark (local structure).** Part (5) is what an implicit-function argument would require as input: bounded below with closed range, $DF_\gamma$ is of the type for which the realizable set admits a local manifold description near $\gamma$, once the diffeomorphism action is quotiented in the standard equivariant way. We do not carry out that construction, because for the class treated in §5 a stronger conclusion is available by other means: Theorem C describes the convex cone globally and at finite amplitude, where an implicit-function theorem would give only a neighbourhood of $\gamma$. Part (5) is therefore stated for its own sake and used in open problem 5.

---

## 5. Theorem C — finite amplitude on the convex cone

**Theorem C.** *Let $g$ be a $C^{k,\alpha}$ metric on $S^3$ ($k\geq 4$, $\alpha\in(0,1)$) with $\mathbb M(g) > 0$ and $F(g) = 0$. Then $g$ is realized by an embedding $x : S^3 \to E^4$ onto the boundary of a convex body, star-shaped about every interior point; equivalently $g = \psi^*\big(\rho^2\gamma + d\rho\otimes d\rho\big)$ is a radial graph over the unit sphere. The realization is unique up to rigid motion.*

*Proof.* By Theorem A(2), $(g, \tilde K)$ satisfies Gauss identically on $\{\det\mathbb M>0\}\supseteq\{\mathbb M>0\}$, and $F(g)=0$ is Codazzi; $\mathbb M > 0$ makes $\tilde K$ definite (Theorem A(4)), and we orient the normal so $\tilde K > 0$. $S^3$ is simply connected, so the fundamental theorem of hypersurfaces (classical for smooth data; Mardare for Hölder regularity $\tilde K \in C^{k-2,\alpha}$) yields an isometric immersion with second fundamental form $\tilde K$, unique up to rigid motion. A compact immersed hypersurface of $E^{4}$ with positive definite second fundamental form has Gauss map a local diffeomorphism onto $S^3$; simple connectivity makes it a covering, hence a diffeomorphism, and the immersion is an embedding bounding a convex body (Hadamard-type theorem: van Heijenoort 1952; Chern–Lashof 1957–58; Sacksteder 1960; do Carmo–Lima 1969). The boundary of a convex body is star-shaped about every interior point; taking such a point as origin, the surface is a radial graph, and the graph function inherits $C^{k,\alpha}$ regularity because strict convexity makes the radial direction transverse to the surface at every point, so the implicit function theorem applies with the regularity of the embedding. $\square$

**What is classical here, and what is not.** Every step after the first sentence of the proof is classical: the fundamental theorem of hypersurfaces supplies the immersion, and the Hadamard–van Heijenoort–Sacksteder–do Carmo–Lima circle converts a compact locally convex immersion into an embedded convex boundary. The theorem claims no new realization machinery. Its content is the first sentence. The classical statements take a pair $(g,K)$ satisfying Gauss and Codazzi as their input; by Theorem A those hypotheses become conditions on $g$ alone, checkable without exhibiting a candidate second fundamental form. That reduction is what makes the convex cone an intrinsically characterised class of metrics, and is why a finite-amplitude statement is available at all.

**Sharpness.** The hypothesis $\mathbb M > 0$ cannot be dropped: the revolution hypersurface of §3 satisfies $F = 0$ with $\mathbb M$ indefinite and is not convex. The theorem describes the convex cone exactly, not the realizable class.

*A normalisation, stated because the factor of two otherwise reads as an error.* Chern and Lashof integrate total absolute curvature over the **unit normal bundle**, which double-covers a two-sided hypersurface, so their bound reads $\tau \ge \sum b_i = 2$ for $S^3$. The one-sided integral used here has corresponding value $|S^3| = 2\pi^2$. The two statements agree.

*Scope, since the cone is smaller than it looks.* $\mathbb M > 0$ is the condition that all three principal curvatures share a sign. A metric with a region of negative meridional curvature — which includes any hypersurface containing a Schwarzschild exterior — is not in the cone, and Theorem C does not reach it. Such metrics lie where $\det\mathbb M > 0$ but $\mathbb M$ is indefinite: on the nondegenerate branch, so $\tilde K$ is defined and Gauss holds by construction, but not convex, so the finite-amplitude argument is unavailable. There realizability is decided by $F(g) = 0$ directly.

---

## 6. Theorem D — the shell classification, three ways

**The three routes.** Theorem D is derived three times below, by the following methods.

| § | route | method | inputs |
|---|---|---|---|
| 6.1 | foliation identities | the Hamiltonian, momentum and radial Riccati identities of the shell foliation, closed against the trace | the foliation lapse and the unperturbed shell metric |
| 6.2 | direct linearisation | term-by-term variation of $g \mapsto \mathbb M \mapsto \tilde K \mapsto \mathrm{Cod}$ | the Christoffel symbols and curvature of the deformed metric |
| 6.3 | explicit embeddings | surfaces constructed in $E^4$, with the induced metric read off | the embedding functions $\Phi$, $Z$ and the drift profile |

Routes 6.1 and 6.2 both determine the linearised curvature $\mathbb M_1$. Their inputs are disjoint: 6.1 holds the shell metric fixed and never differentiates the deformed connection, while 6.2 uses that connection throughout and makes no reference to a foliation. Route 6.3 determines no residual. It exhibits surfaces whose Codazzi residual vanishes identically by construction, and obtains the kernel from their induced metrics.

Route 6.3 also supplies the geometric content of the algebraic factors. The vanishing at $\ell = 1$ appears in 6.1 and 6.2 through the coincidence $\Lambda = 2$ together with Obata’s identity on $S^2$; in 6.3 it appears as the observation that the deformation is itself a surface, the canal surface of 6.3(c).

**Setting.** A *shell metric* is $g_0 = A(r)^2dr^2 + \Phi(r)^2\hat\gamma$, $\hat\gamma$ the unit $S^2$; foliate by the shells $r = \mathrm{const}$. Two curvatures control everything:
$$
Q := \frac{A^2-\Phi'^2}{A^2\Phi^2}\;(\text{tangential sectional}),\qquad P := \frac{A'\Phi' - A\Phi''}{A^3\Phi}\;(\text{radial sectional}),
$$
and by the frame identity $G_{11} = -K_{23}$ of §2, $\mathbb M_0 = \mathrm{diag}(Q, P, P)$. We take the branch $Q > 0$, $P > 0$ (else results carry $\mathrm{sign}\,P$), on which the background is realizable: $\tilde K_0 = \mathrm{diag}(P/\sqrt Q, \sqrt Q, \sqrt Q)$, Codazzi by symmetry. The deformation class is the radial-coefficient family
$$
A \;\longrightarrow\; A\,(1+\varepsilon\,Y),\qquad Y = Y_\ell(\theta,\varphi)\ \text{a shell harmonic},\ \ -\hat\Delta Y = \Lambda Y,\ \Lambda = \ell(\ell+1),
$$
i.e. $h = 2A^2Y\,dr^2$. Since $Y$ is defined on the shells, the statement is local on $\{\Phi > 0\}$ (at a pole of the foliation the shells degenerate and $Y$ is not smooth unless constant).

**Theorem D.** *The linearised residual $C = DF_{g_0}(h)$ has, for every base $(A,\Phi)$ on the positive branch, exactly the components*
$$
C_{rar} = -\frac{\Lambda-2}{2}\cdot\frac{A^3}{\Phi\sqrt{A^2-\Phi'^2}}\,\partial_aY,\qquad
C_{abc} = -\frac{\Lambda-2}{2}\cdot\frac{\sqrt{A^2-\Phi'^2}}{A\Phi P}\,\big(\hat\gamma_{bc}\partial_aY - \hat\gamma_{ac}\partial_bY\big),
$$
$$
C_{rab} = \mathfrak D(r)\,T_{ab}[Y],\qquad T_{ab}[Y] := \big(\hat\nabla_a\hat\nabla_b - \tfrac12\hat\gamma_{ab}\hat\Delta\big)Y,
$$
*(indices $a,b,c$ angular), all other components vanishing. Here $\mathfrak D$ is a radial function of the base with $\mathfrak D \equiv 0$ on the round base $A=1, \Phi = \sin r$; the factorisation $C_{rab} = \mathfrak D\,T_{ab}[Y]$ holds with $\mathfrak D$ independent of $\ell$. Consequently:*
1. *(Kernel.) The full residual vanishes iff $\ell \in \{0,1\}$: at $\ell=0$ all three families vanish through $\partial_aY = 0$ and $T[\mathrm{const}]=0$; at $\ell=1$ the first two vanish through $\Lambda - 2 = 0$ and the third through Obata's identity on $S^2$, $T_{ab}[Y_1] = 0$. Quantitatively $\Vert T[Y_\ell]\Vert^2/\Vert Y_\ell\Vert^2 = \Lambda(\Lambda-2)/2$, zero exactly at $\ell\in\{0,1\}$.*
2. *(Exclusion.) For $\ell \geq 2$ the residual is nonzero wherever $\partial_aY \neq 0$, by the first family alone: its prefactor $A^3/(\Phi\sqrt{A^2-\Phi'^2})$ is strictly positive on the branch. No deformation of this family (round $S^2$ shells, $A \mapsto A(1+\varepsilon Y)$) with multipole content above $\ell=1$ is realizable at first order, on any base, independently of $\mathfrak D$. Shapes with $\ell \geq 2$ outside the family are not barred: radial graphs are realizable for every $\ell$, and their first-order directions lie in $\ker DF_\gamma$ (Theorem B).*

The three derivations follow.

### 6.1 First derivation — foliation identities

Write the lapse of the $r$-foliation as $\mathcal N = A(1+\varepsilon Y)$; the shell metric $q = \Phi^2\hat\gamma$ is *unperturbed*, and the shells' extrinsic curvature is pure trace, $\kappa_{ij} = \tilde\theta\,q_{ij}$ with $\tilde\theta = \Phi'/(\mathcal N\Phi)$. Write $\tilde\theta_0 = \Phi'/(A\Phi)$. Four identities of the foliation deliver the five components of $\mathbb M_1 := \delta\mathbb M$:

*(a) The Gauss (Hamiltonian) identity* $2\mathbb M^r{}_r = R_\Sigma - (\kappa^2 - \kappa_{ij}\kappa^{ij}) = \tfrac2{\Phi^2} - 2\tilde\theta^2$. Since $R_\Sigma$ and $q$ do not vary, only $\tilde\theta = \tilde\theta_0/(1+\varepsilon Y)$ does:
$$
\mathbb M_1{}^r{}_r = 2Y\tilde\theta_0^2 = \frac{2Y\Phi'^2}{A^2\Phi^2},
$$
and — because the only $Y$-dependence is algebraic — this component carries no angular derivatives.

*(b) The momentum identity* $G_{ab}n^ae^b{}_i = -D_i\tilde\theta$ (umbilic shells). With $D_\theta\tilde\theta = -\varepsilon\,\Phi'\partial_\theta Y/(\Phi A)$ and $n^a = \mathcal N^{-1}\delta^a{}_r$,
$$
\mathbb M_{1\,r\theta} = -\frac{\Phi'\,\partial_\theta Y}{\Phi},\qquad\text{equivalently}\quad \mathbb M_1{}^r{}_\theta = -\frac{\Phi'\partial_\theta Y}{A^2\Phi},\quad \mathbb M_1{}^\theta{}_r = -\frac{\Phi'\partial_\theta Y}{\Phi^3},
$$
mutually consistent as a symmetric $(0,2)$-tensor since $h$ has no $r\theta$ part.

*(c) The radial Riccati identity* $R_{ninj} = -\mathcal N^{-1}D_iD_j\mathcal N - \mathcal N^{-1}\partial_r\kappa_{ij} + \kappa_{ik}\kappa^k{}_j$. Its trace over the shell reproduces, on the background, the identity
$$
P = -\tilde\theta_0^2 - \frac{\partial_r\tilde\theta_0}{A}, \tag{6.1}
$$
and its variation gives the shared diagonal piece $-2YP$ in both angular slots, while the Hessian of $\mathcal N$ supplies the angular derivatives. By the frame identity of §2 the $\theta\theta$ slot of $\mathbb M$ carries the $r\varphi$ curvature and vice versa, whence the transposition:
$$
\mathbb M_1{}^\theta{}_\theta = -\frac{\cot\theta\,\partial_\theta Y}{\Phi^2} - 2YP,\qquad \mathbb M_1{}^\varphi{}_\varphi = -\frac{\partial_\theta^2Y}{\Phi^2} - 2YP.
$$

*(d) Closure.* $\mathrm{tr}\,\mathbb M = \tfrac12 R$, computed independently from the foliation form of the scalar curvature, agrees with (a)–(c) *iff* (6.1) holds — which it does by direct differentiation. The two routes close on each other.

From $\mathbb M_1$, the residual. At the umbilic-in-the-relevant-sense background the variation of $\mathrm{Cod}$ through the connection cancels the index-carrying part of $\delta K$ (the same cancellation as §4(iii); see 6.2), leaving $C = \mathrm{Cod}_{g_0}(\tilde h)$ with $\tilde h = \delta\tilde K$ lowered by $g_0$. For the single component $C_{r\theta r}$ this assembles, using
$$
A^3\Phi''-A^2A'\Phi'-A\Phi'^2\Phi''+A'\Phi'^3 = (A^2-\Phi'^2)(A\Phi''-A'\Phi') = -QP\,A^5\Phi^3
$$
and $\sqrt{\det\mathbb M_0}\;$-variation carrying $\sqrt{(A\Phi''-A'\Phi')^2(A^2-\Phi'^2)} = |P|\sqrt Q\,A^4\Phi^2$, into the boxed first family
$$
C_{r\theta r} = -\frac{\Lambda-2}{2}\cdot\frac{A^3}{\Phi\sqrt{A^2-\Phi'^2}}\;\partial_\theta Y.
$$
### 6.1.1 The remaining families on a general base

The same $\tilde h$ delivers the other two families; we write the derivation out, since the general base is where the classification is used.

*The variation of $\tilde K$.* Since $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ is not a spectral function of $\mathbb M$ alone (the scalar $\sqrt{\det\mathbb M}$ enters separately), differentiate the two factors:
$$
\delta\tilde{\mathbb K} \;=\; \sqrt{\det\mathbb M}\,\Big[\tfrac12\,\mathrm{tr}\big(\mathbb M^{-1}\mathbb M_1\big)\,\mathbb M^{-1} \;-\; \mathbb M^{-1}\mathbb M_1\mathbb M^{-1}\Big]. \tag{6.2}
$$
On the diagonal background $\mathbb M_0 = \mathrm{diag}(Q,P,P)$ with $\sqrt{\det\mathbb M_0} = \sqrt Q\,P$, write
$$
S \;:=\; \tfrac12\,\mathrm{tr}\big(\mathbb M_0^{-1}\mathbb M_1\big) \;=\; \tfrac12\Big[\frac{\mathbb M_1{}^r{}_r}{Q} + \frac{\mathbb M_1{}^\theta{}_\theta + \mathbb M_1{}^\varphi{}_\varphi}{P}\Big].
$$
Substituting (a)–(c) and using $\mathbb M_1{}^\theta{}_\theta + \mathbb M_1{}^\varphi{}_\varphi = \Lambda Y/\Phi^2 - 4YP$ (the shell eigenrelation $\hat\Delta Y = -\Lambda Y$ collapses the two Hessian slots to the Laplacian) together with $Q^{-1} = A^2\Phi^2/(A^2-\Phi'^2)$,
$$
S \;=\; \frac{Y\Phi'^2}{A^2-\Phi'^2} \;+\; \frac{\Lambda Y}{2\Phi^2P} \;-\; 2Y. \tag{6.3}
$$

*The components of $\tilde h$.* Lowering (6.2) with $g_0$ gives, for the off-diagonal slot,
$$
\tilde h_{r\theta} \;=\; g_{rr}\,\delta\tilde{\mathbb K}^r{}_\theta \;=\; -\,\frac{A^2\sqrt{\det\mathbb M_0}}{QP}\,\mathbb M_1{}^r{}_\theta \;=\; \frac{A\,\Phi'}{\sqrt{A^2-\Phi'^2}}\;\partial_\theta Y,
$$
where the trace term $S$ drops out because $\delta^r{}_\theta = 0$; and for the diagonal slots
$$
\tilde h_{rr} = \frac{A^2P}{\sqrt Q}\Big[S - \frac{\mathbb M_1{}^r{}_r}{Q}\Big],\qquad
\tilde h_{\theta\theta} = \Phi^2\sqrt Q\Big[S - \frac{\mathbb M_1{}^\theta{}_\theta}{P}\Big],\qquad
\tilde h_{\varphi\varphi} = \sin^2\!\theta\;\Phi^2\sqrt Q\Big[S - \frac{\mathbb M_1{}^\varphi{}_\varphi}{P}\Big].
$$
On the round base these reduce to the four expressions of 6.2 (check: $A=1$, $\Phi=\sin r$ gives $\tilde h_{r\theta} = \cot r\,\partial_\theta Y$).

*The third family.* The two angular diagonal slots differ only through $\mathbb M_1{}^\theta{}_\theta - \mathbb M_1{}^\varphi{}_\varphi = (\partial_\theta^2 - \cot\theta\,\partial_\theta)Y/\Phi^2$, which is $2/\Phi^2$ times the traceless Hessian component $T_{\theta\theta}[Y]$. Hence the trace-free part of $\tilde h$ on the shell is $-\,(\sqrt Q/P)\,T_{ab}[Y]$, and the mixed Codazzi component is
Writing the $SO(3)$-covariant form of $\tilde h$ on the shell as $\tilde h_{ra} = j(r)\partial_aY$ and $\tilde h_{ab} = f(r)T_{ab}[Y] + (\text{trace})$, the two terms of $C_{rab}$ unpack as follows. In $\nabla_r\tilde h_{ab}$ the two $\Gamma^c{}_{ra} = (\Phi'/\Phi)\delta^c{}_a$ contractions give $f' - 2(\Phi'/\Phi)f$. In $\nabla_a\tilde h_{rb}$ there is a **third** such contraction, $-(\Phi'/\Phi)f$, which is subtracted and therefore returns with the opposite sign; the $\Gamma^r{}_{ab}$ term is pure trace and drops; and $\partial_a\tilde h_{rb} - \hat\Gamma^c{}_{ab}\tilde h_{rc} = j\,\hat\nabla_a\hat\nabla_bY$ contributes $j\,T_{ab}$. Collecting the trace-free part,
$$
C_{rab} \;=\; \Big[f' - \frac{\Phi'}{\Phi}f - j\Big]T_{ab}[Y] \;=\; \mathfrak D(r)\,T_{ab}[Y],
$$
and with $f = -\sqrt Q/P$ and $j = A\Phi'/\sqrt{A^2-\Phi'^2}$ read off the components above,
$$
\mathfrak D \;=\; -\,\partial_r\!\Big(\frac{\sqrt Q}{P}\Big) \;+\; \frac{\Phi'}{\Phi}\cdot\frac{\sqrt Q}{P} \;-\; \frac{A\Phi'}{\sqrt{A^2-\Phi'^2}}.
$$
Three features are forced by this derivation rather than observed: $\mathfrak D$ carries no $\ell$-dependence, because $Y$ enters only through $T_{ab}[Y]$; no angular dependence, because every coefficient is a function of $r$; and no dependence on the trace parts of $\tilde h$, which never enter. The expression is homogeneous under a uniform dilation $(A,\Phi)\mapsto(cA,c\Phi)$, all three terms scaling as $c$, and on the round base $\sqrt Q/P = 1$ and $\Phi'/\Phi = \cot r$ give $0 + \cot r - \cot r = 0$ identically, matching the explicit round-base computation of 6.2. The residual $C_{rab}$ has no trace part, so the displayed factorisation is literal and not merely a statement about its trace-free part.

*The second family.* For $C_{abc}$ take $a=\theta$, $b=c=\varphi$. With $\tilde h_{\theta\varphi} = 0$,
$$
C_{\theta\varphi\varphi} = \partial_\theta\tilde h_{\varphi\varphi} - \cot\theta\,\tilde h_{\varphi\varphi} - \sin\theta\cos\theta\,\tilde h_{\theta\theta} - \frac{\Phi\Phi'\sin^2\!\theta}{A^2}\,\tilde h_{r\theta},
$$
the four terms being the derivative and the $\Gamma^\varphi{}_{\theta\varphi}$, $\Gamma^\theta{}_{\varphi\varphi}$, $\Gamma^r{}_{\varphi\varphi}$ contractions. Substituting the displayed $\tilde h$, the $S$-dependence cancels between the first three terms (it is a pure trace and $\mathrm{Cod}$ annihilates $fg_0$ up to $\partial f$ terms which cancel against the fourth), the eigenrelation removes $\partial_\theta^3Y$, and what survives is
$$
C_{\theta\varphi\varphi} \;=\; -\frac{\Lambda-2}{2}\cdot\frac{\sqrt{A^2-\Phi'^2}}{A\,\Phi\,P}\,\sin^2\!\theta\;\partial_\theta Y,
$$
which is the covariant form quoted in Theorem D since $\hat\gamma_{\varphi\varphi}\partial_\theta Y = \sin^2\theta\,\partial_\theta Y$ and $\hat\gamma_{\theta\varphi} = 0$. The factor $(\Lambda-2)$ arrives here from the same source as in the first family: the $\Lambda Y/(2\Phi^2P)$ term of $S$ against the $-2Y$ term, the two coinciding exactly at $\Lambda = 2$.

Reflection symmetry $\varphi\to-\varphi$ annihilates every component with an odd number of $\varphi$ indices, so the three families above are the complete list. The closed forms are reproduced in exact arithmetic in Appendix V; their round-base specialisation is derived independently, line-by-line, in 6.2.

### 6.2 Second derivation — linearising the algebraic chain

This route never mentions the foliation: it varies $g \mapsto \mathbb M \mapsto \tilde K \mapsto \mathrm{Cod}$ directly.

*The cancellation.* $\mathrm{Cod}_g(g) \equiv 0$ for every metric; linearising at $(g_0, K_0)$ with $K_0 = c\,g_0$-type structure in each slot shows the $h$-part of $\delta K$ (from index-lowering) cancels the connection variation exactly, so
$$
C = \mathrm{Cod}_{g_0}(\tilde h),\qquad \tilde h := (\delta\tilde K)_{\text{lowered with }g_0} = T\,g_0 - \mathbb M_1\ \big(\text{at }\mathbb M_0 = \mathrm{Id}\big),\quad T := \tfrac12\mathrm{tr}\,\mathbb M_1.
$$
On the round base ($A=1$, $\Phi = \sin r$, $Q=P=1$, $\mathbb M_0 = \mathrm{Id}$ globally) this is exact as written, and $\mathbb M_1$ is obtained from the linearised Einstein tensor — a computation independent of 6.1's identities. With $s = \sin r$, $c = \cos r$:
$$
\tilde h_{rr} = -\frac{Yc^2}{s^2} + \frac{\Lambda Y}{2s^2} - 2Y,\qquad \tilde h_{r\theta} = \frac{c}{s}\partial_\theta Y,\qquad \tilde h_{\theta\theta} = W + \cot\theta\,\partial_\theta Y,\qquad \tilde h_{\varphi\varphi} = \sin^2\theta\,(W + \partial_\theta^2Y),
$$
with $W := Yc^2 + \tfrac{\Lambda Y}{2}$. Taking covariant curls with the round Christoffels:

- $C_{r\theta r} = \nabla_r\tilde h_{\theta r} - \nabla_\theta\tilde h_{rr}$: the derivative of $\tfrac{c}{s}$ contributes $-\tfrac1{s^2}\partial_\theta Y$; collecting, every term proportional to $\tfrac{c^2}{s^2}$ cancels against the $\partial_\theta T$ terms, leaving $\big(\tfrac1{s^2} - \tfrac{\Lambda}{2s^2}\big)\partial_\theta Y = -\tfrac{\Lambda-2}{2}\tfrac{\partial_\theta Y}{\sin^2r}$.
- $C_{r\theta\theta}$ and $C_{r\varphi\varphi}$: substituting the eigenrelation $\partial_\theta^2Y = -\Lambda Y - \cot\theta\,\partial_\theta Y$, the $\Lambda Y c/s$ blocks cancel in pairs and both components vanish *identically, for every $\Lambda$* — on the round base only, and 6.1/Appendix V show this is a degeneracy of maximal symmetry: off the round base these slots carry $\mathfrak D\,T_{ab}[Y]$.
- $C_{\theta\varphi\varphi}$: after the same substitution and its $\theta$-derivative, everything collapses to $\big(1 - \tfrac{\Lambda}{2}\big)\sin^2\theta\,\partial_\theta Y = -\tfrac{\Lambda-2}{2}\sin^2\theta\,\partial_\theta Y$.

Reflection symmetry $\varphi \to -\varphi$ annihilates every component with an odd number of $\varphi$ indices, so the list is exhaustive; the covariant forms in Theorem D follow (check: $\hat\gamma_{\varphi\varphi}\partial_\theta Y = \sin^2\theta\,\partial_\theta Y$). The general-base assembly of the first family through the two factorisations displayed in 6.1 completes the route; the general-base second and third families are the same computation with $(A,\Phi)$ symbolic and are certified in V.4.

### 6.3 Third derivation — explicit embeddings

The third route builds surfaces and differentiates the embedding; it supplies the geometric meaning of every factor above.

*(a) The background and the box factor.* A shell metric on the positive branch is realized by the revolution hypersurface $x = (\Phi(r)\,\hat n(\theta,\varphi),\, Z(r)) \in E^4$ with
$$
Z'(r) = \sqrt{A^2 - \Phi'^2}:
$$
the induced metric is $(\Phi'^2 + Z'^2)dr^2 + \Phi^2\hat\gamma = g_0$. The prefactor of the first family is $A^3/(\Phi\,Z')$: the multiplier diverges precisely where the profile turns vertical ($Z' \to 0$, i.e. $Q \to 0$), the boundary of the branch — the criterion degenerates exactly where it is being tested.

*(b) The conformal kernel members are graphs.* As in §4(1), radial graphs realize every conformal direction exactly; on the shell family the $\ell = 0$ member is a spherically symmetric rescaling, Codazzi by symmetry at all orders.

*(c) The $\ell=1$ drift member is a canal surface.* Let the shell centres drift: $x = (c(r)\hat z + \Phi\hat n,\, Z)$. This is an embedded surface for every profile $c(r)$, hence has *zero Codazzi residual at every order by construction*. Its induced metric carries, at first order, exactly an $\ell = 1$ radial-coefficient modulation $\delta(A^2) = 2\varepsilon\,\hat c'\Phi'\cos\theta$ together with the off-diagonal companion $g_{r\theta} = -\varepsilon\,\Phi\,\hat c'\sin\theta$. So the $\ell=1$ sector of the kernel is *populated by actual surfaces*, which forces $\Lambda = 2$ to annihilate the residual's first two families and forces $T_{ab}[Y_1] = 0$ in the third — Obata's identity on $S^2$ arrives here as a geometric necessity rather than a computation.
*(d) Normal deformations and the sphere's own dipole.* For $x = (1+\varepsilon\xi)\hat n$ on the unit $S^3$, differentiating the embedding gives $\delta g = 2\xi K$ and $\delta K = -\nabla\nabla\xi + \xi\,g$; the traceless part of $\delta K$ is the traceless Hessian, vanishing exactly for $\xi$ in the $\ell = 0,1$ $S^3$-harmonics, and the scalar invariant is $\delta(\mathrm{tr}K) = (\lambda_\ell - 3)\xi$, vanishing only at $\lambda_1 = 3$: the shape operator is unchanged precisely at the sphere's first harmonics — which subsection 8 identifies as the ambient translations.

The three routes meet on the same closed forms; their independence is the content of the verification appendix.

**Proposition 6.4 (the prefactor is a curvature invariant, and its zero set).** Realize the base in $E^4$ as the revolution hypersurface of 6.3(a) and let $\kappa_{\mathrm{sph}}$, $\kappa_{\mathrm{mer}}$ be its spherical and meridional principal curvatures. Then $\sqrt Q = \kappa_{\mathrm{sph}}$ and $P = \kappa_{\mathrm{mer}}\kappa_{\mathrm{sph}}$, so $\sqrt Q/P = 1/\kappa_{\mathrm{mer}}$, and using the Codazzi equation of the base, $\partial_\sigma\kappa_{\mathrm{sph}} = (\Phi_\sigma/\Phi)(\kappa_{\mathrm{mer}} - \kappa_{\mathrm{sph}})$ in arc length, the expression above collapses to
$$
\mathfrak D \;=\; \frac{1}{\kappa_{\mathrm{mer}}}\;\partial_r \ln\!\frac{\kappa_{\mathrm{mer}}}{\kappa_{\mathrm{sph}}}.
$$
Consequently $\mathfrak D(r_0) = 0$ **iff the principal-curvature ratio is stationary at $r_0$**, and $\mathfrak D \equiv 0$ **iff that ratio is constant** — the two-parameter family $\Phi'^2 = A^2(1 - C^2\Phi^{2c})$, on which the ratio equals $c$, with the round base at $C = c = 1$. The prefactor is therefore not an incidental radial function but the logarithmic rate at which the base departs from umbilicity, measured in units of its own meridional curvature. Simple proportionality to $Q-P$ is excluded by the data of V.6. Nothing in Theorem D depends on $\mathfrak D$ beyond its existence.

---

## 7. Theorem E — second order at $\ell = 1$

The $\ell=1$ direction of Theorem D is a first-order kernel, not a symmetry, and the constraint surface curves.

**Theorem E.** *On the round base, hold the deformation $A \to A(1+\varepsilon\cos\theta)$ pure to second order. Then the residual first appears at $O(\varepsilon^2)$, with*
$$
C^{(2)}_{r\theta r} = -\frac{2\sin\theta\cos\theta\,\cos^2r}{\sin^4r},\qquad
C^{(2)}_{r\theta\theta} = -\frac{\sin^2\theta\cos r}{\sin^3r},\qquad
C^{(2)}_{r\varphi\varphi} = +\frac{\sin^4\theta\cos r}{\sin^3r},\qquad
C^{(2)}_{\theta\varphi\varphi} = -\frac{2\sin^3\theta\cos\theta}{\tan^2r},
$$
*and the angular content is pure $\ell = 2$: the mechanism is $(\ell{=}1)\times(\ell{=}1) \to \ell{=}0 \oplus \ell{=}2$ with the $\ell=0$ part annihilated by the gradient prefactor. The obstruction is removable by two inequivalent routes:*
1. *a second-order $\ell=2$ correction to the radial coefficient, $\delta A/A = \varepsilon\cos\theta + \varepsilon^2\,\tfrac{1}{3\tan^2r}P_2(\cos\theta)$, with no off-diagonal term — one function satisfying all components;*
2. *a first-order shell-centre drift: parametrising the drift by $\beta(r)$, the $O(\varepsilon^2)$ obstruction is quadratic in $\beta$ with a double root at $\beta = -\tan r$ — the value the exact canal surface of 6.3(c) carries.*

*On a general base the drift-class removal occurs at*
$$
\beta_{\mathrm{pred}} = -\,\frac{\Phi A^2\lambda}{\Phi'},
$$
*obtained by matching the drift's induced radial-coefficient modulation to the lapse amplitude $\lambda$; quadratic dependence on $\beta$ is forced by order-counting (the drift is first-order data entering a second-order residual), so three sample evaluations determine the discriminant, and the double root is thereby established, not fitted. The prediction reduces to $-\tan r$ on the round base and is confirmed on a non-round base ($A = \tfrac{1+r^2}{2}$, $\Phi = \tfrac r2 - \tfrac{r^3}6$); it is analytic and base-independent in form, and is confirmed on three disjoint non-round bases at every radius on the positive branch.*

*The multiplicity is family-dependent. Writing $\beta = s\,\beta_{\mathrm{pred}}$, every component of the second-order residual is exactly quadratic in $s$ with a root at $s = 1$, and:*
- *the two $(\Lambda-2)$ families vanish there to **second** order, the quadratic being $a(s-1)^2$ exactly;*
- *the $\mathfrak D\,T_{ab}$ family vanishes to **first** order only, so on a general base the zero is **transversal** rather than tangential.*

*The three families vanish simultaneously at $s = 1$ and nowhere else: the second root of the $\mathfrak D$ family is not a root of the others, and is base-dependent, being a function of neither $Q/P$ nor $\Phi'/A$ alone. On the round base $\mathfrak D \equiv 0$, the third family is absent and every component acquires a double root; the tangential behaviour is therefore a degeneracy of maximal symmetry, matching the vanishing of the third family in Theorem D.*

*Scope.* Second-order terms depending on $r$ alone never obstruct, being spherically symmetric and hence Codazzi at all orders; this is confirmed directly, the entire quadratic being unchanged when the $O(\varepsilon^2)$ lapse companion is rescaled or set to zero. The drift matching degenerates at $\Phi' = 0$; the two removal routes show the second-order extension is rigid but not unique across classes — unique within the drift class, bypassed entirely with $\ell=2$ second-order freedom. The general-base confirmation is on three bases and eight base—radius pairs, for the one harmonic at issue, $\ell = 1$. The angular structure is sampled, not inferred: evaluating at three rational points on the circle reproduces the factors $\sin\theta\cos\theta$, $\sin^2\!\theta$ and $\sin^3\!\theta\cos\theta$ of the displayed components exactly, and the roots in $s$ are identical at every angle, as they must be if each component factorises into a radial function of $s$ times an angular function of $\theta$.

---

## 8. Proposition F — translations versus moduli in the $\ell=1$ kernel

Both $\ell=1$ objects above — the shell dipole of Theorem D and the sphere's own first harmonics — sit in $\ker DF_\gamma$; they are not the same thing, and the following separates them invariantly.

**Proposition F.** *On the unit $S^3$:*
1. *Translating the sphere by $\varepsilon$ along an axis of $E^4$ produces, as a radial graph, $u = \varepsilon f$ with $f$ the corresponding first harmonic ($\lambda_1 = 3$; e.g. $f = \sin r\cos\theta$ for an equatorial axis), and the induced first-order perturbation is $h = 2u\gamma$ exactly. Conversely every first-harmonic conformal direction is such a translation. These directions are simultaneously Lie: $\mathcal L_{\nabla f}\gamma = -2f\gamma$ by Obata's identity — the concrete non-directness of Theorem B's sum.*
2. *The shell dipole $h = 2\lambda\cos\theta\,dr^2$ decomposes as $h = 2\sigma\gamma + \mathcal L_\xi\gamma$ with conformal profile*
$$
\sigma(r) = \big(\lambda + C\sin r\big)\cos\theta,\qquad C \text{ free};
$$
*the $C\sin r$ member is the translation of (1), removable; the constant-$\lambda$ member is irreducible.*
3. *(The detector.) On conformal directions $h = 2u\gamma$, the linearised scalar curvature is*
$$
\delta R = -4(\Delta + 3)\,u,
$$
*a diffeomorphism-invariant functional at this background (where $R$ is constant), annihilating exactly the first-harmonic (translation) profiles. On the irreducible member $u = \lambda\cos\theta$: $\delta R = 4\lambda(2\cot^2r - 1)\cos\theta \neq 0$.*

*Consequently the $\ell=1$ kernel splits invariantly as (four ambient translations) $\oplus$ (irreducible deformation moduli) $\oplus$ (Lie), with membership decided by $\delta R$: the translations carry no intrinsic content; the flat-profile shell dipoles are genuine deformations of the geometry which remain realizable — kernel membership asserts realizability, not triviality.*

*Proof.* (1): $|\hat n + \varepsilon e| = 1 + \varepsilon\,(e\cdot\hat n) + O(\varepsilon^2)$ and $e\cdot\hat n$ is the first harmonic for the axis $e$; the graph metric $(1+u)^2\gamma + du\otimes du$ is $\gamma + 2u\gamma$ at first order; Obata gives $\nabla\nabla f = -f\gamma$ hence the Lie identity. (2): write the axisymmetric $\ell=1$ generator as $\xi_r = q(r)\cos\theta$, $\xi_\theta = k(r)\sin\theta$ and $\sigma = s(r)\cos\theta$. With $\Gamma^r{}_{\theta\theta} = -\sin r\cos r$ and $\Gamma^\theta{}_{r\theta} = \cot r$,
$$(\mathcal L_\xi\gamma)_{rr} = 2q'\cos\theta,\qquad (\mathcal L_\xi\gamma)_{\theta\theta} = 2\big(k+\sin r\cos r\,q\big)\cos\theta,\qquad (\mathcal L_\xi\gamma)_{r\theta} = \big(k'-2\cot r\,k-q\big)\sin\theta,$$
while the conformal part contributes $2s$, $2s\sin^2r$ and $0$ to the same three slots. Matching against $h = 2\lambda\cos\theta\,dr^2$: the $\theta\theta$ slot gives $k = -s\sin^2r-\sin r\cos r\,q$, and the $rr$ slot gives $s+q' = \lambda$. Substituting both into the $r\theta$ slot, the $q$ terms cancel identically — the coefficient is $2\cos^2r-\cos 2r-1 = 0$ — leaving
$$-\sigma'\sin r + (\sigma-\lambda)\cos r = 0,$$
a linear first-order equation with general solution $\sigma = \lambda + C\sin r$. (3): for $h = 2u\gamma$, $\delta R = -\Delta\,\mathrm{tr}h + \mathrm{div}\,\mathrm{div}\,h - h\cdot\mathrm{Ric} = -6\Delta u + 2\Delta u - 12u$; on $\lambda_1$-eigenfunctions this vanishes, and $-\Delta(\cos\theta) = 2\cos\theta/\sin^2r$ gives the displayed value. Invariance: $\delta_\xi R = \mathcal L_\xi R = 0$ at constant $R$. $\square$

---

## 9. The regularity divide (not load-bearing)

Theorem C and the exclusions above live in the $C^2$ category, where curvature is classical. Two classical facts frame them. Above: a compact hypersurface of $E^4$ has a point where all principal curvatures share a sign (the farthest point from any interior origin), hence a point of strictly positive sectional curvature — so no compact flat or nonpositively curved three-manifold is realizable in the $C^2$ class, consistently with Theorem A's pointwise gate. Below: in the $C^1$ category Nash–Kuiper flexibility produces isometric embeddings of, e.g., the flat three-torus into $E^4$; the refined threshold for three-manifolds is $C^{1,\alpha}$ with
$$
\alpha < \frac{1}{1+n(n+1)} = \frac{1}{13}\quad(n=3)
$$
(Borisov 1965, 2004; Conti–De Lellis–Székelyhidi 2012). This has since been improved in codimension one by Cao–Hirsch–Inauen (2025), who obtain flexibility for
$$
\alpha < \frac{1}{1+n^2-n} = \frac{1}{7}\quad(n=3),
$$
by a corrugation ansatz with an integration-by-parts cancellation of the leading-order error terms; at $n=2$ their threshold is $1/3$, coinciding with the Onsager exponent for the incompressible Euler equations. Above the threshold rigidity returns, Borisov's own rigidity result covering $\alpha>2/3$. Both sides are **sufficient** conditions rather than sharp ones: Gromov's conjectured critical exponent in codimension one is $1/2$, and the interval between $1/7$ and $2/3$ remains open in this dimension.

A word on which Nash theorem is in play, since the two point in opposite directions. The smooth embedding theorem (Nash 1956, with Günther's 1989 improvement to $N = \max\{n(n+5)/2,\, n(n+3)/2+5\}$, hence $N = 12$ at $n = 3$) requires high codimension and has no bearing on the present question, which is codimension one throughout. That is not a limitation but the reason the subject has content: were every three-manifold realizable in $E^4$, the condition $F(g) = 0$ would select nothing. The same codimension restriction is why the Gauss equation determines $K$ algebraically here (§3) and does not in higher codimension. What does bear on the question is the $C^1$ theorem of Nash (1954) and Kuiper (1955), which *is* codimension one and which produces isometric embeddings by corrugation; the thresholds above are the sharpened form of that flexibility, and the operator $F$ is defined only above them. The dichotomies of this paper are statements of the rigid regime; the operator $F$ is not defined below it, since $\mathbb M$ requires two derivatives.

## 10. Higher dimensions (not load-bearing)

The algebraic reduction is dimension-general. For a hypersurface $\Sigma^n \subset E^{n+1}$, the Gauss equation contracts to $\mathbb M = \operatorname{adj}(K)$ with $\mathbb M$ the appropriate curvature endomorphism (for $n = 3$, the negative Einstein endomorphism; in general this is the intrinsic character of the even-order elementary symmetric functions, Labbi 2007), and on $\{\det\mathbb M > 0\}$ the candidate
$$
\tilde K := (\det\mathbb M)^{1/(n-1)}\,\mathbb M^{-1}
$$
satisfies $\operatorname{adj}(\tilde K) = \mathbb M$ identically, by the same eigenvalue computation. Two dimension restrictions apply, and both are sharp.

**Intrinsic-ness requires $n$ odd.** The Gauss equation determines $K$ only up to an overall sign, the Riemann tensor being quadratic in $K$ and so unchanged under $K\mapsto-K$. Since $\operatorname{adj}(-K) = (-1)^{n-1}\operatorname{adj}(K)$, the adjugate is well defined by the intrinsic geometry precisely when $n-1$ is even. At even $n$ it is not: the metric determines $\operatorname{adj}(K)$ only up to sign, and no candidate $\mathbb M$ exists for the formula to invert. Equivalently, in the language of Gauss–Bonnet curvatures, $\operatorname{adj}(K)$ has entries of degree $n-1$ and it is the even-order elementary symmetric functions that are intrinsic (Labbi 2007).

**The endomorphism is the Einstein one only at $n=3$.** Writing $T_m$ for the $m$-th Newton transformation of the shape operator, $T_m = \sum_{j=0}^m(-1)^j\sigma_{m-j}K^j$, so that $(T_m)_{ii} = \sigma_m(k\text{ omitting }k_i)$, one has
$$\operatorname{adj}(K) = T_{n-1}, \qquad \mathbb M = -G = T_2,$$
the second directly from $\mathrm{Ric}_{ab} = HK_{ab}-(K^2)_{ab}$ and $R = H^2-|K|^2$; both hold in every dimension, and they coincide iff $n-1=2$. So at $n=5$, where the parity condition is met, the formula inverts $T_4$ — an order-four Newton transformation, a Gauss–Bonnet–Lovelock tensor — rather than the Einstein endomorphism. The reduction generalises; the object it reduces does not. We do not develop the odd $n\ge5$ case here. The linear analysis at the round $S^n$ proceeds as in §4 with $n$-dependent constants; the transverse-traceless exclusion persists and sharpens with dimension. We do not develop this here.

## 11. Open problems

1. ~~The vanishing locus of $\mathfrak D$.~~ **Closed** by Proposition 6.4: $\mathfrak D$ vanishes exactly where the principal-curvature ratio is stationary, and identically exactly on the constant-ratio family $\Phi'^2 = A^2(1-C^2\Phi^{2c})$.
2. A closed form for the second root of the $\mathfrak D$ family in Theorem E, or a proof that none exists in the base invariants. It is intrinsic — unchanged under rescaling of the second-order lapse companion — but is a function of neither $Q/P$ nor $\Phi'/A$ alone.
3. The classification of $\{F = 0\}$ off the convex cone at finite amplitude — the revolution example of §3 shows the territory is nonempty and nonconvex. Sacksteder's theorem covers the semi-definite case; the indefinite-$\mathbb M$ realizable class has no comparable structure theory.
4. The sharp Hölder exponent at which the specific obstruction $F$ (as opposed to isometric embedding generally) loses meaning or rigidity.
5. A manifold-structure statement for $\{F=0\}$ near $\gamma$ (the equivariant implicit-function refinement of Theorem B(5)).
6. The behaviour of $F$ on the degenerate branch $\det\mathbb M = 0$, where Theorem A(3) is silent: whether the Sbrana–Cartan deformable classes are visible to it, and in what sense.
7. The odd $n\ge5$ analogue of §10: the realizability operator built on $T_{n-1}$ rather than on the Einstein endomorphism, and whether its linearisation at the round $S^n$ retains the factorisation of Theorem B.
7. ~~A closed-form characterisation of $\mathfrak D$.~~ **Closed** by Proposition 6.4; this and open problem 1 were the same question stated twice.

---

## Appendix N — notation and recurring constants

The conventions are fixed in §1. This appendix records where each recurring quantity appears and what it controls.

**The two Laplace spectra.** Both are written $\Lambda$ in much of the literature. Throughout this paper they carry distinct glyphs.

| symbol | sphere | spectrum | values | governs |
|---|---|---|---|---|
| $\Lambda$ | unit $S^2$ | $\ell(\ell+1)$ | $0, 2, 6, 12, \dots$ | shell harmonics, §§6–7 |
| $\lambda_\ell$ | unit $S^3$ | $\ell(\ell+2)$ | $0, 3, 8, 15, \dots$ | the sphere’s own harmonics, §§4 and 8 |

**Recurring constants.**

| value | where | meaning |
|---|---|---|
| $\sqrt 2$ | §4(4) | the constant in the symbol identity $\Vert \sigma(\mathrm{Cod})(\xi)H\Vert^2 = 2\Vert \xi\Vert^2\Vert H\Vert^2$, which holds with equality on symbol-TT tensors. It gives the lower bound and closed range of §4(5) |
| $R = 6$ | §1, §4 | scalar curvature of the unit $S^3$; the background value asserted before any perturbative quantity is used |
| $-2$ | §4(2)(i) | the contraction $\gamma^{cd}R^e{}_{cda} = -2\delta^e{}_a$ on the unit $S^3$. It differs from the Ricci contraction $R_{ab} = 2\gamma_{ab}$ in sign and in the indices traced |
| $3$ | §4(2)(i) | the commutator constant $\nabla^c\nabla_ah_{bc} = 3h_{ab}$ on transverse-traceless $h$; also $\lambda_1 = 3$, the eigenvalue of the ambient translations of §8 |
| $-3$ | §4(3) | the eigenvalue a nonzero TT Codazzi tensor on $S^3$ would require. $-\Delta \geq 0$ on TT, so none exists |
| $(\lambda+2)/2 \geq 4$ | §4(2) | the multiplier of $DF_\gamma$ on the TT eigenmode of eigenvalue $\lambda$. The TT spectrum on $S^3$ begins at $\lambda = 6$, so the multiplier never vanishes and the linearisation is injective there |
| $\Lambda - 2$ | §6 | the prefactor of the first two residual families. It vanishes exactly at $\ell = 1$, admitting the shell dipole |
| $\Lambda(\Lambda-2)/2$ | §6(1) | $\Vert T[Y_\ell]\Vert^2/\Vert Y_\ell\Vert^2$ for the traceless Hessian on $S^2$. Zero at $\ell = 0$ and at $\ell = 1$, by two different mechanisms: the gradient at $\ell=0$, Obata’s identity at $\ell=1$ |
| $\mathfrak D$ | §6.1.1 | the radial prefactor of the third residual family. It vanishes identically on the round base, where that family is therefore absent. Its zero set on a general base is open problem 7 |
| $1/7$ | §9 | $1/(1+n^2-n)$ at $n=3$: the current codimension-one Hölder exponent below which the $h$-principle gives flexibility and every metric is realizable (Cao–Hirsch–Inauen 2025, improving Borisov’s $1/13$). A sufficient condition for flexibility; the sharp value is conjectured at $1/2$ |
| $Q, P$ | §6 | the tangential and radial sectional curvatures of a shell metric; $\mathbb M_0 = \mathrm{diag}(Q,P,P)$, and the positive branch is $Q, P > 0$ |

**The second root of the $\mathfrak D$ family.** On the base $A = 1+r^2/4$, $\Phi = r - r^3/12$ at $r = 1/2$ its value is $9615/25508$. The quantity is intrinsic: it is unchanged under rescaling of the second-order lapse companion, and independent of the angular point at which the residual is sampled. It varies across the eight base–radius pairs tested with no pattern, and is a function of neither $Q/P$ nor $\Phi'/A$ alone; no closed form in the base invariants is known (open problem 2). The root $s = 1$ is common to all three families and constant across every base, radius and angular point tested.

## Appendix V — machine verification index and disclosure

Every displayed formula in this paper is reproduced by at least one script in exact (rational or high-precision) arithmetic. The scripts are archived with the paper at Zenodo, concept DOI [10.5281/zenodo.21264118](https://doi.org/10.5281/zenodo.21264118); the labels below identify them within that deposit, together with the numbered test suite and its index. Method note: several verifications carry the full nonlinear chain $g \to \mathbb M \to \tilde K \to \mathrm{Cod}$ as first-order dual numbers or as explicit $\varepsilon$-polynomials truncated order-by-order, so that the linearisation is performed by the arithmetic rather than by any formula under test. Where a truncation is used, the truncation operator is self-tested at import against a known series, and the background values ($R = 6$, $\mathbb M_0 = \mathrm{Id}$, $\tilde K_0 = \gamma$ at the round sphere) are asserted before any derived quantity is used.

| result | verification |
|---|---|
| Theorem A: $\operatorname{adj}(\tilde K)=\mathbb M$; gate; convexity; revolution example | audit A.10/C.7; batch A (test 96) — the example's eigenvalues and $\det\mathbb M>0$, $\mathbb M\not>0$ |
| Theorem B(2,3): commutator $3h$; $\delta G = -\tfrac12\Delta h$; factorisation; $\lambda=-3$ kernel | audit A.1–A.6; independent hand re-derivation (audit 2, batch 2); eigenmode tests 79/80; test 98 (floor + flat principal part) |
| Theorem B(4): symbol identity as an equality; $\ker\sigma = \xi\otimes\xi$; either-condition injectivity | audit A.7–A.8; audit-2 b2 (200 draws, $4\times10^{-16}$; kernel dimensions measured separately per condition) |
| Theorem D closed forms, round base, all components, kernel $\ell\in\{0,1\}$ to $5\times10^{-166}$ | audit B.9 (hand, line-by-line); audit-2 b1 round (dual numbers); independent symbolic + numeric session check |
| Theorem D general base: five $\mathbb M_1$ components; first family exact at $\ell=2,3,4$; full three-family structure; kernel | audit-2 b1 generic (base $A=1{+}r^2$, $\Phi=r{+}r^3/10$, disjoint from every base used in derivation); test 99 (P1–P5 + mutation) |
| $\Vert T[Y_\ell]\Vert^2 = \tfrac{\Lambda(\Lambda-2)}2\Vert Y_\ell\Vert^2$; Obata $T[Y_1]=0$ | Bochner (symbolic, ratios 12 and 60 exact); direct component check |
| $\mathfrak D\,T_{ab}[Y]$ structure exact; $\mathfrak D$ not $\propto (Q{-}P)$ | session script (two bases, $\ell=2,3$; component/angle spread $0.0$; ratio varies $-4.4$ to $-30$) |
| Theorem E components; pure $\ell=2$; both removals; general-base $\beta_{\mathrm{pred}}$ on three bases; family-dependent multiplicity; angular factors sampled at three rational points on the circle; independence of the second-order lapse companion | tests 100/103/105; audit-2 b5 secondorder2 (third implementation); gauge scripts (unique equivalence profile $\neq$ admissible drift) |
| Proposition F: translation $\Rightarrow h=2u\gamma$; $\sigma = \lambda + C\sin r$; $\delta R$ detector values | audit-2 b5 translation; session script (ODE solved symbolically; $\delta R$ exact) |
| Foliation identities (6.1), incl. $P = -\tilde\theta_0^2 - \partial_r\tilde\theta_0/A$ and trace closure | audit B.4–B.7 |
| Embedding facts (6.3): $Z' = \sqrt{A^2-\Phi'^2}$; canal-surface admissibility at all orders; normal-deformation formulas and $(\lambda_\ell - 3)$ | dipole findings scripts; audit-2 b1 obata (explicit $E^4$ embedding) |

**Disclosure.** Large-language-model systems (Anthropic Claude) were used throughout for derivation, derivation-checking, drafting, and the writing and execution of verification scripts, under the author's direction and with every load-bearing claim gated by the exact-arithmetic tests above; two independent full audits of the mathematics, each itself machine-assisted and each with its own recorded corrections, precede this draft. All errors remain the author's.

## References

Allendoerfer, C. B. (1939). Rigidity for spaces of class greater than one. *Amer. J. Math.* **61**, 633–644.

Beez, R. (1876). Zur Theorie des Krümmungsmaasses von Mannigfaltigkeiten höherer Ordnung. *Zeitschrift für Mathematik und Physik* **21**, 373–401.

Berger, E., Bryant, R. and Griffiths, P. (1983). The Gauss equations and rigidity of isometric embeddings. *Duke Math. J.* **50**, 803–892.

Besse, A. L. (1987). *Einstein Manifolds*. Ergebnisse der Mathematik (3) **10**, Springer, Berlin. [Ch. 16 appendix on Codazzi tensors, by A. Derdziński.]

Borisov, Yu. F. (1959, 1960). On parallel displacement on a smooth surface. *Vestnik Leningrad. Univ.* **14** (13), 20–26; **15** (19), 127–129. [Rigidity for $C^{1,\alpha}$, $\alpha > 2/3$.]

Borisov, Yu. F. (1965). $C^{1,\alpha}$-isometric immersions of Riemannian spaces. *Dokl. Akad. Nauk SSSR* **163**, 11–13.

Borisov, Yu. F. (2004). Irregular surfaces of the class $C^{1,\beta}$ with an analytic metric. *Sibirsk. Mat. Zh.* **45** (1), 25–61; English translation, *Siberian Math. J.* **45** (1), 19–52.

Cartan, É. (1916). La déformation des hypersurfaces dans l'espace euclidien réel à $n$ dimensions. *Bull. Soc. Math. France* **44**, 65–99.

Bryan, P., Ivaki, M. N. and Scheuer, J. (2019). Negatively curved three-manifolds, hyperbolic metrics, isometric embeddings in Minkowski space and the cross curvature flow. arXiv:1906.02381 [math.DG].

Buckland, J. A. (2006). Short-time existence of solutions to the cross curvature flow on 3-manifolds. *Proc. Amer. Math. Soc.* **134**, 1803–1807.

Cao, W., Hirsch, J. and Inauen, D. (2025). A Nash–Kuiper theorem for isometric immersions beyond Borisov’s exponent. arXiv:2503.13867 [math.AP].

Chen, B.-Y. (2013). Riemannian submanifolds: a survey. arXiv:1307.1875 [math.DG].

Chow, B. and Hamilton, R. S. (2004). The cross curvature flow of 3-manifolds with negative sectional curvature. *Turkish J. Math.* **28**, 1–10.

Eiesland, J. (1925). The group of motions of an Einstein space. *Trans. Amer. Math. Soc.* **27**, 213–245.

Karmarkar, K. R. (1948). Gravitational metrics of spherical symmetry and class one. *Proc. Indian Acad. Sci.* **A27**, 56–60.

Knopf, D. and Young, A. (2009). Asymptotic stability of the cross curvature flow at a hyperbolic metric. *Proc. Amer. Math. Soc.* **137**, 699–709.

Pandey, S. N. and Sharma, S. P. (1982). Insufficiency of Karmarkar’s condition. *Gen. Relativity Gravitation* **14**, 113–115.

Chern, S.-S. and Lashof, R. K. (1957, 1958). On the total curvature of immersed manifolds. *Amer. J. Math.* **79**, 306–318; II, *Michigan Math. J.* **5**, 5–12.

Conti, S., De Lellis, C. and Székelyhidi, L., Jr. (2012). $h$-principle and rigidity for $C^{1,\alpha}$ isometric embeddings. In *Nonlinear Partial Differential Equations* (Abel Symposia **7**), Springer, 83–116. [See also the authors' 2020 errata.]

Dajczer, M. and Gromoll, D. (1985). Gauss parametrizations and rigidity aspects of submanifolds. *J. Differential Geom.* **22**, 1–12.

Derdziński, A. and Shen, C.-L. (1983). Codazzi tensor fields, curvature and Pontryagin forms. *Proc. London Math. Soc.* (3) **47**, 15–26.

do Carmo, M. P. and Lima, E. (1969). Isometric immersions with semi-definite second quadratic forms. *Arch. Math.* **20**, 173–175.

Ferus, D. (1981). A remark on Codazzi tensors in constant curvature spaces. In D. Ferus, W. Kühnel, U. Simon and B. Wegner (eds.), *Global Differential Geometry and Global Analysis*, Lecture Notes in Mathematics **838**, Springer, Berlin, p. 257.

Hartman, P. and Nirenberg, L. (1959). On spherical image maps whose Jacobians do not change sign. *Amer. J. Math.* **81**, 901–920.

Killing, W. (1885). *Die nicht-euklidischen Raumformen in analytischer Behandlung*. Teubner, Leipzig.

Kuiper, N. H. (1955). On $C^1$-isometric imbeddings, I, II. *Nederl. Akad. Wetensch. Proc.* A **58**, 545–556, 683–689.

Labbi, M.-L. (2007). On $(2k)$-minimal submanifolds. arXiv:0706.3092 [math.DG].

Mardare, S. (2003). On isometric immersions of a Riemannian space with little regularity. *Anal. Appl.* **1**, 433–453.

Mardare, S. (2005). On Pfaff systems with $L^p$ coefficients and their applications in differential geometry. *J. Math. Pures Appl.* **84**, 1659–1692.

Merton, G. (2013). Codazzi tensors with two eigenvalue functions. *Proc. Amer. Math. Soc.* **141**, 3265–3273.

Nash, J. (1954). $C^1$ isometric imbeddings. *Ann. of Math.* **60**, 383–396.

Nash, J. (1956). The imbedding problem for Riemannian manifolds. *Ann. of Math.* **63**, 20–63.

Günther, M. (1989). On the perturbation problem associated to isometric embeddings of Riemannian manifolds. *Ann. Global Anal. Geom.* **7**, 69–77.

Obata, M. (1962). Certain conditions for a Riemannian manifold to be isometric with a sphere. *J. Math. Soc. Japan* **14**, 333–340.

Paston, S. A. and Franke, V. A. (2007). Canonical formulation of the embedded theory of gravity equivalent to Einstein's general relativity. *Theor. Math. Phys.* **153**, 1582–1596.

Paston, S. A. and Sheykin, A. A. (2013). Embeddings for solutions of Einstein equations. *Theor. Math. Phys.* **175**, 806–815.

Regge, T. and Teitelboim, C. (1977). General relativity à la string: a progress report. In *Proc. First Marcel Grossmann Meeting*, North-Holland, Amsterdam, 77–88.

Sacksteder, R. (1960). On hypersurfaces with no negative sectional curvatures. *Amer. J. Math.* **82**, 609–630.

Sbrana, U. (1909). Sulla varietà ad $n-1$ dimensioni deformabili nello spazio euclideo ad $n$ dimensioni. *Rend. Circ. Mat. Palermo* **27**, 1–45.

Sheykin, A. A. and Paston, S. A. (2014). The approach to gravity as a theory of embedded surface. *AIP Conf. Proc.* **1606**, 400–406.

van Heijenoort, J. (1952). On locally convex manifolds. *Comm. Pure Appl. Math.* **5**, 223–242.
