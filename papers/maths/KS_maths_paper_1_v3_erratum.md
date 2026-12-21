# Erratum to "The Einstein adjugate and the Codazzi obstruction: realizability of Riemannian three-manifolds as hypersurfaces of Euclidean four-space" (version 3)

**Jay Thrussell**

*29 October 2026. Independent researcher. Correspondence: jaythrussell@gmail.com.*

This note corrects version 3 of the paper (Zenodo, doi:10.5281/zenodo.21978286), cited below as [T1]. The deposited text is not changed. Each item quotes the passage, states the correction, and names where
the correction is established. For local questions [T1] is superseded by [MA] (Zenodo, doi:10.5281/zenodo.23765515), whose
verification scripts are deposited with it. Section, result and test numbers
in brackets refer to [MA].

**In summary.**

- One correction makes a result stronger. On a general base, the second-order zero of Theorem E is a **double**
  root in every family, as on the round base, and not a transversal one (item 5).
- The others narrow statements or repair proofs:
  - Theorem A(2)'s proof (item 1);
  - the global form of Theorem A(3) (item 2);
  - the completeness claimed for the Example of §3 (item 3);
  - the scope of Theorem D(2) (item 4);
  - the splitting in Proposition F (item 6);
  - §9 and §10 (items 7 and 8);
  - the appendices (items 9 and 10).
- Theorems B and C, Theorem D(1) and Proposition 6.4 are unaffected.

---

## 1. Theorem A(2): the proof assumed positive eigenvalues

> "(2): let $\mathbb M$ have eigenvalues $m_1,m_2,m_3 > 0$; then $\tilde K$ has eigenvalues $\kappa_i = \sqrt{\det\mathbb M}/m_i$, and
> $\operatorname{adj}(\tilde K)$ has eigenvalues $\kappa_j\kappa_k = \det\mathbb M/(m_jm_k) = m_i$."

**Correction.**

- The statement concerns all of $\{\det\mathbb M > 0\}$. That set contains points where $\mathbb M$ has signature
  $(+,-,-)$: Theorem A(4) and the Example of §3 are such points.
- The proof needs only nonzero eigenvalues with $m_1m_2m_3 > 0$. Then $\sqrt{\det\mathbb M}$ is real,
  $\kappa_i = \sqrt{\det\mathbb M}/m_i$ is defined, and $\kappa_j\kappa_k = m_i$ as before.
- The statement is unchanged. [Theorem A(2); `test_330` P2 on the indefinite branch.]

## 2. Theorem A(3): the equivalence is local unless $\Sigma$ is simply connected

> "(Branch.) If $(g,K)$ satisfies Gauss with $\det K \neq 0$, then $\tilde K = \mathrm{sign}(\det K)\,K$; since Gauss is
> quadratic in $K$, realizability on the nondegenerate branch is equivalent to the single condition
> $F(g) := \mathrm{Cod}\big(\tilde K(g)\big) = 0$."

**Correction.**

- The equivalence holds near any point of $\{\det\mathbb M > 0\}$.
- It holds globally when $\Sigma$ is connected and simply connected with $\det\mathbb M > 0$ everywhere.
- For general $\Sigma$, $F(g) = 0$ gives an immersion of the universal cover. That immersion is equivariant under a
  homomorphism $\rho : \pi_1(\Sigma) \to \mathrm{Isom}(E^4)$, and $g$ is realizable iff $\rho$ is trivial.
- The round $\mathbb{RP}^3$ satisfies $F = 0$ and is not realizable: the deck transformation acts on the unit sphere
  by $-\mathrm{Id}$. [Theorem A(3)–(4), Remark 3.2.]

## 3. The Example of §3 is not complete as stated

> "On $\Sigma = (2m,\infty)\times S^2$ take $g = \big(1-\tfrac{2m}{\rho}\big)^{-1}d\rho^2 + \rho^2\hat\gamma$. The profile $z(\rho)$ with
> $z'^2 = \tfrac{2m}{\rho-2m}$, i.e. $z^2 = 8m(\rho-2m)$, realizes $g$ as a complete hypersurface of revolution in $E^4$."

**Correction.**

- $(2m, \infty)\times S^2$ with this metric is not complete: the distance to $\rho = 2m$ is finite. It is one sheet.
- The complete hypersurface is the two-ended surface of revolution with profile $\rho = 2m + z^2/8m$, $z \in \mathbb R$.
  It joins the two sheets smoothly at the throat $\rho = 2m$, where $\det\mathbb M = 1/(256m^6) > 0$.
- The principal curvatures, the eigenvalues of $\mathbb M$, and the conclusion that $\mathbb M$ can be indefinite with
  $\det\mathbb M > 0$ are unchanged.
- Wherever [T1] summarises this example, the same correction applies. [Example 3.3; `test_330` P3.]

## 4. Theorem D(2) excludes only its own family

> "2. *(Exclusion.)* For $\ell \geq 2$ the residual is nonzero wherever $\partial_aY \neq 0$, by the first family alone: its
> prefactor $A^3/(\Phi\sqrt{A^2-\Phi'^2})$ is strictly positive on the branch. No deformation with any multipole content
> above $\ell=1$ is realizable at first order, on any base, independently of $\mathfrak D$."

**Correction.**

- The exclusion concerns the family treated: round $S^2$ shells with $A \mapsto A(1 + \varepsilon Y)$.
- Shapes with $\ell \geq 2$ outside the family are not barred. Radial graphs are realizable for every $\ell$, and
  their first-order directions lie in $\ker DF_\gamma$ (Theorem B).
- Wherever [T1] summarises Theorem D, the same correction applies. [Theorem F(2); `test_337`.]

## 5. Theorem E on a general base: the zero is a double root

> "... it is analytic and base-independent in form, and is confirmed on three disjoint non-round bases at every
> radius on the positive branch."

> "The multiplicity is family-dependent. Writing $\beta = s\,\beta_{\mathrm{pred}}$, every component of the second-order
> residual is exactly quadratic in $s$ with a root at $s = 1$, and:
>
> - the two $(\Lambda-2)$ families vanish there to **second** order, the quadratic being $a(s-1)^2$ exactly;
> - the $\mathfrak D\,T_{ab}$ family vanishes to **first** order only, so on a general base the zero is **transversal**
>   rather than tangential.
>
> The three families vanish simultaneously at $s = 1$ and nowhere else: the second root of the $\mathfrak D$ family is not
> a root of the others, and is base-dependent, being a function of neither $Q/P$ nor $\Phi'/A$ alone. On the round
> base $\mathfrak D \equiv 0$, the third family is absent and every component acquires a double root; the tangential
> behaviour is therefore a degeneracy of maximal symmetry, matching the vanishing of the third family in Theorem D."

**Correction.**

- *What the original runs did.* They held the drift's coefficient $\beta$ and the radial companion $\mu$ (the
  $O(\varepsilon^2)$ part of the radial coefficient) fixed at their values at the evaluation point.
- *The drift's own functions.* For the drift of the shell centres they are
  $\beta(r) = s\,\beta_{\rm pred}(r)$ with $\beta_{\rm pred} = -\Phi A^2\lambda/\Phi'$, and $\mu(r) = \lambda^2A^4/\Phi'^2$.
- *With those functions, every family has a double root.* Every component of the $O(\varepsilon^2)$ residual is
  quadratic in $s$ with a **double** root at $s = 1$, the $\mathfrak D$ family included.
- *Where this was checked.* In exact arithmetic, on three non-round bases at eight base–radius pairs, at three
  angular points, and on two bases with $\mathfrak D \equiv 0$.
- *Why freezing changed the answer.* Freezing $\beta$ drops $\beta'$, which enters only the $\mathfrak D$ family. That
  is the source of the simple root, and of the base-dependent second root. For example, the second root
  $9615/25508$ at $A = 1 + r^2/4$, $\Phi = r - r^3/12$, $r = 1/2$ is reproduced when the coefficients are frozen.
- *Consequences.*
  - The round base is not a degenerate case.
  - The "second root" belongs to the frozen parametrisation, not to the drift.
  - The closing sentence of the quoted paragraph is withdrawn.
  - Wherever [T1] summarises Theorem E on a general base, the same correction applies.
- *Scope.*
  - The general-base statements are exact checks on the bases listed, not a theorem for every base. "At every
    radius" should read "at the eight base–radius pairs tested".
  - The round-base statements hold on interior shells, $0 < r < \pi$, since $\cos\theta$ and $\cot^2r$ are singular at
    the poles.
- [Theorem G, Observation 7.7; `test_339`, `test_340`.]

## 6. Proposition F: the splitting is not direct, and the shell dipole is local

> "2. The shell dipole $h = 2\lambda\cos\theta\,dr^2$ decomposes as $h = 2\sigma\gamma + \mathcal L_\xi\gamma$ with conformal profile
> $\sigma(r) = (\lambda + C\sin r)\cos\theta$, $C$ free; the $C\sin r$ member is the translation of (1), removable; the
> constant-$\lambda$ member is irreducible."

> "Consequently the $\ell=1$ kernel splits invariantly as (four ambient translations) $\oplus$ (irreducible deformation
> moduli) $\oplus$ (Lie), with membership decided by $\delta R$: the translations carry no intrinsic content; the
> flat-profile shell dipoles are genuine deformations of the geometry which remain realizable — kernel
> membership asserts realizability, not triviality."

**Correction.**

- *The dipole lives only on punctured shells.* On the constant-$\lambda$ member,
  $\delta R = 4\lambda(2\cot^2r - 1)\cos\theta$, which grows like $8\lambda\cos\theta/r^2$ at the poles. So the decomposition holds
  on the punctured region $0 < r < \pi$, and $h$ does not extend to a smooth tensor on $S^3$.
- *What it is.* A local deformation: annihilated by $DF_\gamma$ on punctured shells, and not in the Lie orbit there.
- *What it is not.* An element of the global kernel, or a global smooth modulus.
- *The classes overlap.* Translations are both conformal and Lie, as part (1) states, so the "$\oplus$" decomposition is
  not direct.
- *Kernel membership is first-order.* It does not by itself assert realizability.
- *Unaffected.* Parts (1) and (3), the decomposition formula on punctured shells, and the global kernel of Theorem B.
- Wherever [T1] summarises Proposition F, the same correction applies. [Proposition 6.2; `test_336` P5,
  `test_327` P4.]

## 7. §9: how many derivatives $F$ needs, and an attribution

> "... the thresholds above are the sharpened form of that flexibility, and the operator $F$ is defined only above
> them. The dichotomies of this paper are statements of the rigid regime; the operator $F$ is not defined below
> it, since $\mathbb M$ requires two derivatives."

**Correction.**

- $F$ needs three derivatives of the metric: two for $\mathbb M$ and one for $\mathrm{Cod}$.
- The Hölder thresholds concern $C^{1,\alpha}$ immersions, whose induced metrics are only $C^{0,\alpha}$. Where $F$ is
  defined and where flexibility holds are separate questions. The thresholds do not describe the domain of $F$.
- The sentence "Gromov's conjectured critical exponent in codimension one is $1/2$" is corrected as follows. The
  exponent $1/2$ is conjectured for surfaces in $\mathbb R^3$, and no source was found for attributing that conjecture
  to Gromov. [§11.]

## 8. §10: in higher dimensions the reduction gives a contracted identity

> "The reduction generalises; the object it reduces does not."

> "The linear analysis at the round $S^n$ proceeds as in §4 with $n$-dependent constants; the transverse-traceless
> exclusion persists and sharpens with dimension."

**Correction.**

- For odd $n \geq 5$, $\tilde K = (\det T_{n-1})^{1/(n-1)}\,T_{n-1}^{-1}$ satisfies $\mathrm{adj}\,\tilde K = T_{n-1}$. This is a **contracted**
  identity, not the Gauss equation: equality of the contracted quantities does not give $R = \tilde K\wedge\tilde K$.
- Full Gauss is a further algebraic condition on the metric. So the reduction of realizability to one Codazzi
  condition is special to $n = 3$, where the Riemann tensor is determined by the Einstein tensor.
- The second quoted statement was not established in [T1] and is withdrawn. Whether the linearisation at the
  round $S^n$ factorises as in Theorem B is open. [§12; §13, problem 7.]

## 9. §11 and Appendix N: the zero set of $\mathfrak D$, and the open problems

> "$\mathfrak D$ | §6.1.1 | the radial prefactor of the third residual family. It vanishes identically on the round base,
> where that family is therefore absent. Its zero set on a general base is open problem 7"

**Correction.**

- The zero set is given by Proposition 6.4: $\mathfrak D(r_0) = 0$ iff the ratio of principal curvatures is stationary at
  $r_0$, and $\mathfrak D \equiv 0$ iff that ratio is constant. §11 already marks that question closed.
- Its list numbers two items "7"; the second is a duplicate of item 1.
- Open problem 2 (a closed form for the second root of the $\mathfrak D$ family) and the paragraph "The second root of
  the $\mathfrak D$ family" of Appendix N are withdrawn by item 5.
- [Proposition 7.1; `test_337` P8–P9.]

## 10. Appendix V: the verification of Theorem E on general bases

**Correction.**

- *What the general-base checks were.* The scripts behind Theorem E on general bases printed their results
  without pass or fail verdicts. They froze $\beta$ and $\mu$ as described in item 5.
- *Three did not run as archived.* t107h, t109 and t110 call a function that the archived version of their
  shared library had lost. It was restored on 29 October 2026.
- *Gated replacements.* They are deposited with [MA]: `test_337` (Theorem D), `test_339` (Theorem E on the round
  base) and `test_340` (general bases).
- *Rounding.* Several of the older scripts pass values through sympy's `nsimplify`, which can return a different
  algebraic number agreeing to about fifteen digits. The replacements do not use it.

---

## References

[T1] Thrussell, J. (2026). The Einstein adjugate and the Codazzi obstruction: realizability of Riemannian
three-manifolds as hypersurfaces of Euclidean four-space (mathematics paper 1), version 3. Zenodo.
doi:10.5281/zenodo.21978286.

[MA] Thrussell, J. (2026). Riemannian three-manifolds as hypersurfaces of Euclidean four-space: the realizability
operator, its symbol, and its linearisation at the round sphere. Zenodo. doi:10.5281/zenodo.23765515.

*Disclosure.* Large-language-model systems (Anthropic's Claude) were used, under the author's direction, to find
and check these corrections, and to draft this note. Each correction is gated by a script deposited with [MA].
