# An exclusion atlas for the Thurston geometries as hypersurfaces of Euclidean four-space

**J. Thrussell.** September 2026. Correspondence: jaythrussell@gmail.com.

**Abstract.** For a Riemannian three-manifold let $\mathbb M = -G$ be the negative Einstein endomorphism. On $\{\det\mathbb M > 0\}$ the Gauss equation is solved algebraically by $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$, and realizability as a hypersurface of $E^4$ reduces to the Codazzi condition $\mathrm{Cod}(\tilde K) = 0$. We settle each of the eight Thurston model geometries against this criterion. Three fall to the sign of $\det\mathbb M$; three fall, **in their compact quotients only**, to a farthest-point argument on the degenerate branch, and are realizable non-compactly; and $\mathrm{Sol}^3$, on which every cheap test is silent, is excluded by direct evaluation of the criterion, with Codazzi residual of squared norm $16\cosh 4z$. We also record two remarks on the quermassintegrals $\int\sigma_k\,dV$: that the parity of the chain in $k$ is the parity of intrinsic-ness, and that the rung $k=2$ is exactly invariant under corrugation of the round profile.

**MSC 2020.** 53C24 (primary); 53C42, 53C30, 53A07.

**Keywords.** Thurston geometries, isometric embedding, Codazzi equation, quermassintegrals.

---

## 1. Introduction

Which homogeneous three-geometries arise as hypersurfaces of $E^4$? The question is decidable geometry by geometry, and this paper decides it for Thurston's eight.

The tool is the realizability operator of [T1]. On the open set $\{\det\mathbb M > 0\}$ the tensor $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$ satisfies the Gauss equation identically, so a metric there is realizable if and only if $\tilde K$ is Codazzi. The corresponding statement in Lorentzian signature is due to Bryan, Ivaki and Scheuer [BIS], the driving tensor being the cross curvature tensor of Chow and Hamilton [CH].

Three tests are available and they cost different amounts.

**Tier 0 (compactness).** If $\Sigma$ is compact and $\det\mathbb M \equiv 0$, then $\Sigma$ is not realizable [T2, Thm 1.2]. One line, no curvature computation.

**Tier 1 (screens).** If $\det\mathbb M < 0$ somewhere, the metric is off the nondegenerate branch and no realization exists there. If the total absolute curvature $\int|\det K|\,dV$ falls below $2\pi^2$, Chern–Lashof forbids a closed realization. *(Convention: Chern and Lashof integrate over the unit normal bundle, which double-covers a two-sided hypersurface, so their bound reads $\tau \ge \sum b_i = 2$ for $S^3$; the quantity used here is the one-sided integral, for which the corresponding value is $|S^3| = 2\pi^2$. The two statements agree.)* Both are necessary conditions and both are eigenvalue computations.

**Tier 2 (the criterion).** Where the screens are silent, evaluate $\mathrm{Cod}(\tilde K)$ directly. This costs one symbolic computation per geometry and it decides.

The point of the tiering is that $\mathrm{Sol}^3$ requires tier 2 and nothing less. Its $\det\mathbb M$ is positive, so the branch gate passes; its $\mathbb M$ is indefinite, so the leaf would be non-convex and the Alexandrov–Fenchel inequality is unavailable; and Chern–Lashof is one-directional. Every screen is silent, and the geometry is nonetheless excluded (Theorem 4.1).

Section 5 records the quermassintegral derivative relation specialised to the round family. The relation itself is classical convex geometry [S, §5.1]; we record it for its termination, which is the degree formula, and for the two remarks that follow it.

---

## 2. Setup

$\Sigma$ is a three-manifold with metric $g$. Write $\mathrm{Ric}$, $R$ for the Ricci and scalar curvature, $G = \mathrm{Ric} - \tfrac R2g$, and $\mathbb M = -G$ as an endomorphism. For a hypersurface of $E^4$ with shape operator $K$ the Gauss equation gives $\mathbb M = \operatorname{adj}K$, whence $\det\mathbb M = (\det K)^2$ [T1, Thm A].

For a unimodular three-dimensional Lie group with Milnor structure constants $(\lambda_1,\lambda_2,\lambda_3)$ in an orthonormal frame of eigenvectors, put $\mu_i = \tfrac12(-\lambda_i + \lambda_j + \lambda_k)$ for $\{i,j,k\} = \{1,2,3\}$. Then $\mathrm{Ric}_i = 2\mu_j\mu_k$ [M].

**Lemma 2.1.** *The sign of $\det\mathbb M$ is scale invariant.*

*Proof.* Under $g \mapsto c^2g$ the Ricci tensor is unchanged as a $(0,2)$-tensor, so the mixed $\mathbb M^a{}_b$ scales as $c^{-2}$ and $\det\mathbb M$ as $c^{-6} > 0$. $\square$

Hence a single Milnor frame decides the tier-1 gate for a whole scaling family, and the normalisation of the structure constants is immaterial.

---

## 3. The atlas

**Theorem 3.1.** *Among the eight Thurston geometries, $S^3$ is the only one realizable as a closed hypersurface of $E^4$. The exclusions are as follows.*

| geometry | Milnor $(\lambda_i)$ | $\det\mathbb M$ | excluded by |
|---|---|---|---|
| $S^3$ | $(1,1,1)$ | $> 0$ | — *realizable* |
| $E^3$ | $(0,0,0)$ | $0$ | tier 0 (compact quotients) |
| $H^3$ | — | $-a^{-6}$ | tier 1, gate |
| $S^2\times\mathbb R$ | — | $0$ | tier 0 (compact quotients); see Remark 3.3 |
| $H^2\times\mathbb R$ | — | $0$ | tier 0 (compact quotients) |
| $\widetilde{SL}_2(\mathbb R)$ | $(1,1,-1)$ | $-7/64$ | tier 1, gate |
| $\mathrm{Nil}^3$ | $(1,0,0)$ | $-3/64$ | tier 1, gate |
| $\mathrm{Sol}^3$ | $(1,-1,0)$ | $+1$ | **tier 2** (Theorem 4.1) |

*Proof for the tier-1 rows.* For $S^3$ with $(1,1,1)$: $\mu = (\tfrac12,\tfrac12,\tfrac12)$, $\mathrm{Ric} = \tfrac12\,\mathrm{id}$, $R = \tfrac32$, and $\mathbb M = \tfrac14\,\mathrm{id} > 0$; the radius is $a = \sqrt{6/R} = 2$.

For $\widetilde{SL}_2(\mathbb R)$ with $(1,1,-1)$: $\mu = (-\tfrac12,-\tfrac12,\tfrac32)$, $\mathrm{Ric} = \mathrm{diag}(-\tfrac32,-\tfrac32,\tfrac12)$, $R = -\tfrac52$, $G = \mathrm{diag}(-\tfrac14,-\tfrac14,\tfrac74)$, so $\mathbb M = \mathrm{diag}(\tfrac14,\tfrac14,-\tfrac74)$ and $\det\mathbb M = -7/64 < 0$.

For $\mathrm{Nil}^3$ with $(1,0,0)$: $\mathbb M$ has eigenvalues $(-\tfrac34,\tfrac14,\tfrac14)$, $\det\mathbb M = -3/64 < 0$.

For $H^3$ of curvature $-a^{-2}$: $\mathbb M = -a^{-2}\,\mathrm{id}$ and $\det\mathbb M = -a^{-6} < 0$.

By Lemma 2.1 these signs are independent of normalisation. $\square$

*Proof for the tier-0 rows.* Each has $\det\mathbb M \equiv 0$: for $E^3$ and its quotients $\mathbb M \equiv 0$; for $S^2(r)\times\mathbb R$, $\mathrm{Ric} = \mathrm{diag}(r^{-2},r^{-2},0)$ gives $\mathbb M = \mathrm{diag}(0,0,r^{-2})$; for $H^2\times\mathbb R$ likewise with a sign change. Apply [T2, Thm 1.2] to a compact quotient. $\square$

**Remark 3.2.** $\tilde E(2)$, Bianchi $\mathrm{VII}_0$, has $(\lambda_i) = (\lambda_1,\lambda_2,0)$. **With $\lambda_1 = \lambda_2$** the Ricci tensor vanishes and the geometry is $E^3$ in another presentation, falling at tier 0. For $\lambda_1 \ne \lambda_2$ the metric is not flat — $R = -(\lambda_1-\lambda_2)^2/2$ — and $\det\mathbb M \ne 0$ in general; such metrics are not covered by tier 0 and are not among Thurston's model geometries.

**Remark 3.3.** $S^2\times\mathbb R$ *is* realizable as a non-compact hypersurface: the round cylinder $S^2(r)\times\mathbb R \subset E^3\times\mathbb R = E^4$ has $K = \mathrm{diag}(r^{-1},r^{-1},0)$ and $\operatorname{adj}K = \mathbb M$ with $\nabla K = 0$, so Codazzi holds. The exclusion at tier 0 is of the compact quotients, and compactness is essential to it.

**Remark 3.4.** Nothing in tier 1 requires convexity, and this matters: the Alexandrov–Fenchel inequality, which underlies bounds on $\int R\,dV$, does require it, so those bounds certify non-*convex*-realizability only. The gate does not.

---

## 4. $\mathrm{Sol}^3$

$\mathrm{Sol}^3 = \mathbb R^2\rtimes\mathbb R$ with $\mathbb R$ acting by $\mathrm{diag}(e^t,e^{-t})$ is unimodular, the trace of the adjoint action being $1 + (-1) = 0$; in Milnor's classification it is $E(1,1)$ with structure constants $(1,-1,0)$. With the standard left-invariant metric
$$ds^2 = e^{2z}dx^2 + e^{-2z}dy^2 + dz^2,$$
one computes $\mathrm{Ric} = \mathrm{diag}(0,0,-2)$, $R = -2$, $G = \mathrm{diag}(1,1,-1)$, and
$$\mathbb M = \mathrm{diag}(-1,-1,+1), \qquad \det\mathbb M = +1 > 0 .$$

So $\mathrm{Sol}^3$ lies on the nondegenerate branch, $\tilde K$ is defined, and $\operatorname{adj}\tilde K = \mathbb M$ identically, with principal curvatures $(-1,-1,+1)$: the Gauss equation holds. But $\mathbb M$ is indefinite, so a realization would be non-convex, and no screen applies.

**Theorem 4.1.** *$\mathrm{Sol}^3$ is not realizable as a hypersurface of $E^4$.*

*Proof.* In the coordinate frame the nonvanishing Christoffel symbols are
$$\Gamma^x{}_{xz} = 1, \quad \Gamma^y{}_{yz} = -1, \quad \Gamma^z{}_{xx} = -e^{2z}, \quad \Gamma^z{}_{yy} = e^{-2z},$$
and lowering $\tilde K$ gives $\tilde K_{ab} = \mathrm{diag}(-e^{2z},\,-e^{-2z},\,1)$. For the component $C_{xzx}$,
$$\nabla_x\tilde K_{zx} = -\Gamma^x{}_{xz}\tilde K_{xx} - \Gamma^z{}_{xx}\tilde K_{zz} = e^{2z} + e^{2z} = 2e^{2z},$$
$$\nabla_z\tilde K_{xx} = \partial_z(-e^{2z}) - 2\Gamma^x{}_{zx}\tilde K_{xx} = -2e^{2z} + 2e^{2z} = 0,$$
so $C_{xzx} = 2e^{2z}$. The remaining components follow in the same way, giving in total
$$C_{xzx} = 2e^{2z}, \quad C_{yzy} = -2e^{-2z}, \quad C_{zxx} = -2e^{2z}, \quad C_{zyy} = 2e^{-2z},$$
with
$$\sum C^2 = 16\cosh 4z \;\ge\; 16 ,$$
nowhere zero. $\square$

**Remark 4.2.** The computation requires care: on the round $S^3$ the same pipeline returns a spurious nonvanishing component, $(\sin2\chi\tan\chi + \cos2\chi - 1)/(2\tan\chi)$, which standard simplification does not reduce but trigonometric expansion annihilates. A positive control is therefore essential, and was used.

**Remark 4.3.** The indefinite region $\{\det\mathbb M > 0,\ \mathbb M \not> 0\}$ carries no information. It contains realizable metrics — [T1, §3] exhibits one — and non-realizable ones, of which $\mathrm{Sol}^3$ is now an example. It is where the screens are exhausted, not where the answer is undetermined.

---

## 5. The quermassintegral chain

Let $\sigma_k$ be the $k$-th elementary symmetric function of the principal curvatures of a closed hypersurface of $E^4$. On the round sphere of radius $a$,
$$\int\sigma_k\,dV = \binom{3}{k}\,2\pi^2\,a^{\,3-k}, \qquad k = 0,1,2,3,$$
giving $2\pi^2a^3$, $6\pi^2a^2$, $6\pi^2a$, $2\pi^2$. These are the quermassintegrals of classical convex geometry, and the Alexandrov–Fenchel inequalities are the inequality system relating them [S].

**Proposition 5.1.** *On the round family,*
$$\frac{d}{da}\int\sigma_k\,dV \;=\; (k+1)\int\sigma_{k+1}\,dV, \qquad k = 0,1,2,$$
*and the chain terminates, $\int\sigma_3\,dV = 2\pi^2$ being constant.*

*Proof.* Differentiate the displayed formula and use $(3-k)\binom3k = (k+1)\binom{3}{k+1}$. $\square$

*This is the Steiner-formula relation $\tfrac{d}{dt}W_i = (n-i)W_{i+1}$ for convex bodies [S, §5.1], specialised to the round family, and is stated here only for what follows.*

The termination is a statement about the dimension. In $E^{n+1}$ the top elementary symmetric function is the Gauss–Kronecker curvature, whose integral is $\deg(\nu)|S^n|$ by the degree formula and is therefore constant along any deformation through embeddings; the chain has length $n+1$ and stops there. At $n = 3$ the constant rung is the fourth.

**Remark 5.2.** The parity of the chain is the parity of intrinsic-ness. $\sigma_0$ and $\sigma_2 = R/2$ are intrinsic outright, being even in $K$. $\sigma_1$ and $\sigma_3$ are odd; on the nondegenerate branch the Gauss equation determines $K$ up to a global sign, so $|\sigma_1|$ and $|\sigma_3| = \sqrt{\det\mathbb M}$ are intrinsic while their signs are not. This is the same parity that makes $\operatorname{adj}K$ intrinsic only in odd dimensions [T1, §10].

**Remark 5.3.** Under a corrugation of the round profile, $\psi = \sigma + A\sin2k\sigma$, the rung $k=2$ is *exactly* invariant: integration by parts reduces $\int\sigma_2\,dV$ to $4\pi\int(1+\cos^2\psi)\,d\sigma$ plus a boundary term killed by closure, and $\int_0^\pi\cos^2(\sigma + A\sin2k\sigma)\,d\sigma = \pi/2$ exactly for every integer $k > 1$, no Bessel harmonic of the Jacobi–Anger expansion resonating with $\cos2\sigma$. The rung $k=1$ has excess of order $A^2$, and $\int|K|^2dV$, which is not a $\sigma_k$, has excess of order $(kA)^2$.

---

## 6. Open problems

1. Compact $\Sigma$ with $\det\mathbb M$ vanishing on a proper subset. Neither tier applies: the criterion is undefined on the zero set and the farthest-point argument gives no contradiction.
2. Homogeneous geometries beyond Thurston's eight, in particular the non-unimodular Bianchi types, for which the Milnor frame of §2 is unavailable.
3. Whether $\int|K|^3dV$, which is scale invariant and minimised uniquely at the round sphere by the arithmetic–geometric mean inequality applied to $|K|^2 \ge 3(\det K)^{2/3}$ together with Chern–Lashof, is recorded in the literature. We have not located it; the family $\int|A|^p$ is well studied and a reference would be welcome.

---

## References

[BIS] P. Bryan, M. N. Ivaki and J. Scheuer, *Negatively curved three-manifolds, hyperbolic metrics, isometric embeddings in Minkowski space and the cross curvature flow*, arXiv:1906.02381.

[CH] B. Chow and R. S. Hamilton, *The cross curvature flow of 3-manifolds with negative sectional curvature*, Turkish J. Math. **28** (2004), 1–10.

[CL] S.-S. Chern and R. K. Lashof, *On the total curvature of immersed manifolds*, Amer. J. Math. **79** (1957), 306–318.

[M] J. Milnor, *Curvatures of left invariant metrics on Lie groups*, Advances in Math. **21** (1976), 293–329.

[S] R. Schneider, *Convex Bodies: the Brunn–Minkowski Theory*, 2nd ed., Cambridge, 2014.

[Th] W. P. Thurston, *Three-dimensional geometry and topology*, Vol. 1, Princeton, 1997.

[T1] J. Thrussell, *The Einstein adjugate and the Codazzi obstruction: realizability of Riemannian three-manifolds as hypersurfaces of Euclidean four-space*, Zenodo, DOI 10.5281/zenodo.21978286.

[T2] J. Thrussell, *Meagerness of the realizable set for hypersurfaces of Euclidean four-space*, companion paper, 2026.

*Verification scripts are deposited with the archive, DOI 10.5281/zenodo.21264118.*

*Correction, 22 October 2026. The table and the proof of the tier-1 rows gave $\det\mathbb M = -3/16$ for $\mathrm{Nil}^3$. The eigenvalues stated there, $(-\tfrac34, \tfrac14, \tfrac14)$, give $-3/64$, and the Milnor-frame computation and the left-invariant metric $dx^2 + dy^2 + (dz - x\,dy)^2$ agree (`leafgeom` test suite). The sign, and with it the exclusion of $\mathrm{Nil}^3$, is unchanged.*
