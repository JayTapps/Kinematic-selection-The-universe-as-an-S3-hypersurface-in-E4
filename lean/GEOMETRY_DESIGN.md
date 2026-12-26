# Design Note: `KS/Geometry/` for MB's Global Theorems

**Card:** G-41 (Step 5, design note only — no Lean code)  
**Target:** Global differential-geometric theorems of MB (v5.2) beyond the pointwise / explicit-family layer (`KS/Defs/MB.lean`, `KS/MB/*`).  
**Toolchain baseline:** `leanprover/lean4:v4.36.0` with Physlib's pinned Mathlib (`fc4f59e5`).

---

## 1. What Mathlib Already Has vs. What Is Missing

**Present in Mathlib (`v4.36.0`):**
- Smooth manifolds (`ChartedSpace`, `IsManifold`, `MDifferentiable`, `ContMDiff`, `TangentBundle`, `mfderiv`) and compact sets / extreme value theorem (`IsCompact.exists_isMaxOn`);
- Euclidean inner product spaces (`EuclideanSpace ℝ (Fin 4)`), unit spheres (`Metric.sphere`), `HasFDerivAt` / `HasDerivAt`, and finite-dimensional linear algebra (`Matrix.adjugate`, `Matrix.IsHermitian.spectral_theorem`, `Matrix.PosDef`);
- Measure theory and integration on manifolds/Euclidean space, Brouwer degree foundations on spheres (partial: homotopy/homology in `AlgebraicTopology`, plus smooth local diffeomorphisms via `HasStrictFDerivAt.toOpenPartialHomeomorph` / inverse function theorem);
- Basic Riemannian bundles and Levi-Civita connection stubs (`Geometry/Manifold/Riemannian` noted in `LEAN_PLAN.md`, though without a full curvature-tensor / submanifold library).

**Not yet present in Mathlib:**
1. **Hypersurface geometry in $E^4$:** oriented $C^2$/$C^3$ immersions $x : \Sigma^3 \to \mathbb R^4$, Gauss map $\nu : \Sigma \to S^3$, induced Riemannian metric $g = x^*\langle\cdot,\cdot\rangle$, and shape operator / second fundamental form $K_{ab} = -\langle N, D_a dx_b\rangle$ (or $K = d\nu$ as an endomorphism of $T\Sigma$).
2. **Intrinsic curvature & Gauss–Codazzi theorems:** Riemann tensor $R(X, Y)Z$ of the Levi-Civita connection, Einstein tensor $G = \mathrm{Ric} - \frac12 R\,g$, $\mathbb M = -G$, and the **theorems** $\mathbb M = \mathrm{adj}\,K$ (Gauss) and $\nabla_a K_{bc} = \nabla_b K_{ac}$ (Codazzi).
3. **Global topology of closed hypersurfaces:** mapping degree $\deg(\nu) \in \mathbb Z$ of the Gauss map $\nu : \Sigma^3 \to S^3$, the change-of-variables / area formula $\int_\Sigma \det K\,dV = 2\pi^2 \deg(\nu)$ (MB (2.1)), and Hadamard's global diffeomorphism theorem (a local diffeomorphism from a closed connected manifold to a simply connected manifold $S^3$ is a global diffeomorphism).
4. **Convex bodies & geometric flows:** Minkowski–Hsiung integral formulas (MB Lemma 4.1), support functions $h : S^3 \to \mathbb R$ with $L_h = \nabla^2 h + h\gamma > 0$, mixed volumes / Alexandrov–Fenchel, and parabolic PDE / Huisken's flow (MB Proposition 7.2).

---

## 2. Minimal Layered Architecture for `KS/Geometry/`

Build `KS/Geometry/` bottom-up in four small, independently auditable layers (keeping each file's Mathlib imports targeted so `leanchecker` stays fast):

### Layer 1: `KS/Geometry/Hypersurface.lean` (Build FIRST)
- Define a bundled structure `ImmersedHypersurface (Σ : Type*)` over a compact/smooth 3-manifold (initially chart-local $C^2$ immersions $x : \Sigma \to \mathbb R^4$ with a smooth unit normal field $N : \Sigma \to \mathbb R^4$, $\|N(p)\| = 1$, $N(p) \perp \operatorname{im}(dx_p)$).
- Define the induced first fundamental form $g_p(u, v) := \langle dx_p(u), dx_p(v)\rangle$ and second fundamental form / shape operator $K_p : T_p\Sigma \to T_p\Sigma$ via the Weingarten map $dx_p(K_p u) = dN_p(u)$ (using `mfderiv` in $\mathbb R^4$, avoiding Christoffel symbols entirely for Layer 1!).
- **Immediate payoff:** Because $K_p$ is defined directly from $dN_p$ in ambient $\mathbb R^4$, **Lemma 3.1 (the farthest-point inequality)** needs **ZERO** intrinsic Riemann curvature! At a maximizer $p \in \Sigma$ of $f(q) = \frac12\|x(q) - o\|^2$, the first and second derivatives along any smooth curve $\gamma(t)$ on $\Sigma$ with $\gamma(0) = p$ immediately give:
  1. $0 = (f \circ \gamma)'(0) = \langle x(p) - o, dx_p(\dot\gamma)\rangle \implies N(p) = \pm (x(p) - o)/R$;
  2. $0 \ge (f \circ \gamma)''(0) = \|\dot x\|^2 + \langle x(p) - o, \ddot x\rangle = g_p(v, v) - R\,g_p(K_p v, v)$ (using $\langle N, \ddot x\rangle = -\langle \dot N, \dot x\rangle = -g_p(K_p v, v)$!).
  That feeds directly into our already-proved `KS.Challenge.mb_theorem32_farthest_point_core`!

### Layer 2: `KS/Geometry/GaussCodazzi.lean` (Build SECOND)
- Define the intrinsic Levi-Civita connection $\nabla$ of a chart-local metric $g$ on $\mathbb R^3$ via Koszul's formula in coordinates, its Riemann tensor $R^l{}_{ijk}$, $\mathrm{Ric}_{ij}$, $R$, and $\mathbb M = \frac12 R I - g^{-1}\mathrm{Ric}$.
- Prove **Gauss's equation as a theorem** in coordinates: for a $C^3$ immersion $x : U \subset \mathbb R^3 \to \mathbb R^4$, differentiating $\langle \partial_i x, \partial_j x\rangle = g_{ij}$ and $\langle \partial_i x, N\rangle = 0$ yields the Gauss–Weingarten equations $\partial_i\partial_j x = \Gamma^k_{ij}\partial_k x - K_{ij} N$ and $\partial_i N = K_i^k \partial_k x$; equating mixed third partials $\partial_k\partial_j\partial_i x = \partial_j\partial_k\partial_i x$ proves BOTH:
  - tangential part $\implies R_{ijkl} = K_{ik} K_{jl} - K_{il} K_{jk} \implies \mathbb M = \mathrm{adj}\,K$ (and $\det\mathbb M = (\det K)^2$);
  - normal part $\implies \nabla_k K_{ij} = \nabla_j K_{ik}$ (Codazzi's equation).
- This is purely local calculus on open sets $U \subset \mathbb R^3$ (`HasFDerivAt`, `ContDiffOn`, symmetry of second/third derivatives `fderiv_symmetric`) — zero manifold bundle boilerplate needed for the local theorem!

### Layer 3: `KS/Geometry/CoveringAndDegree.lean` (Build THIRD)
- Prove the **global Hadamard covering lemma**: a local diffeomorphism $\nu : \Sigma \to S^3$ from a compact connected manifold $\Sigma$ is a proper local homeomorphism, hence a finite-sheeted covering map; since $S^3$ is simply connected (`SimplyConnectedSpace`), $\nu$ is a **diffeomorphism** ($\Sigma \cong S^3$).
- Define the smooth Brouwer degree $\deg(\nu) \in \mathbb Z$ (via regular values / Sard's theorem or cohomology) and prove the Jacobian integral formula $\int_\Sigma \det K\,dV = 2\pi^2 \deg(\nu)$ (MB (2.1)) and Chern–Lashof's lower bound $J(g) \ge 2\pi^2$ (MB Proposition 5.1(2)).

### Layer 4: `KS/Geometry/ConvexityAndFlows.lean` (Later)
- Support functions $h : S^3 \to \mathbb R$ with $L_h > 0$, contractibility of $\mathcal C/O(4)$ (Theorem 7.1), Minkowski–Hsiung identities (Lemma 4.1), and Segre's theorem (Theorem 4.5).

---

## 3. Which Three MB Global Theorems This Reaches First (in Exact Order)

1. **Theorem 3.2 & Corollary 3.3 (Farthest-point bound & exclusion of flat / product closed 3-manifolds):**
   Needs ONLY **Layer 1 + Layer 2** (compactness gives a maximizer $p$ of $\|x - o\|$, Layer 1 gives $K_p \ge R^{-1} g_p$, Layer 2 gives $\det\mathbb M = (\det K)^2$, and G-41's already-proved `mb_theorem32_farthest_point_core` + `mb_cor33_jung_bound` close the proof immediately!). No mapping degree, no Sard's theorem, no simple connectivity needed.
2. **Theorem 3.5(1)–(2) & Corollary 3.7 (Closed realizable $(\Sigma, g) \in \mathcal U \implies$ definite $K$, Gauss map is a diffeomorphism, $\Sigma \cong S^3$):**
   Needs **Layers 1–3**: Layer 1 gives a farthest point $p$ where $K_p > 0$; connectedness of $\Sigma$ plus $\det K \ne 0$ everywhere ($\det\mathbb M > 0$) keeps $K$ positive definite everywhere (by continuity of eigenvalues); hence $d\nu = K$ is invertible everywhere, so $\nu : \Sigma \to S^3$ is a local diffeomorphism, and Layer 3's Hadamard covering lemma forces $\nu$ to be a diffeomorphism ($\Sigma \cong S^3$).
3. **Theorem 3.5(3) / Proposition 5.1(3) & Corollary 5.2 (Global strict convexity and $J(g) = 2\pi^2$ on closed realizable $g \in \mathcal U$):**
   Immediate once Theorem 3.5(1)–(2) and Layer 3's Jacobian integral (2.1) are in place: $\nu : \Sigma \to S^3$ is a diffeomorphism so $\deg(\nu) = \pm 1$ and $\det K$ has constant sign, giving $J(g) = \int_\Sigma |\det K|\,dV = |\int_\Sigma \det K\,dV| = 2\pi^2 |\deg\nu| = 2\pi^2$, turning Corollary 5.2 into a machine-checked global obstruction (combining directly with G-41's proved `mb_example54_berger_J_max` and `mb_theorem520_J_le_two_pi_sq`!).
