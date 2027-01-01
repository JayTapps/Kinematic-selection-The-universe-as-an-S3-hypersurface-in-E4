# Kinematic Selection: index of papers

Every paper of the archive, with its folder in this repository, its Zenodo concept DOI and its abstract. The framework they belong to is set out in `PROGRAMME_SUMMARY_sep26.md`, `STATUS_LEDGER.md` and `derivation/KS_complete_mathematical_derivation_v4.md`.

## MA: Riemannian three-manifolds as hypersurfaces of Euclidean four-space: the realizability operator, its symbol, and its linearisation at the round sphere

Folder: `papers/maths/MA/`. Paper: `papers/maths/MA/paper/MA.md`. Concept DOI: 10.5281/zenodo.23765514 (https://doi.org/10.5281/zenodo.23765514). Also on aiXiv 2612.03510 (https://aixiv.online/abs/2612.03510); Hexagon hexagon:2610.00658 (https://hexagonmath.org/abs/2610.00658); alphaXiv (https://www.alphaxiv.org/abs/2611.riemannian-hypersurface-realizability-operator).

For a Riemannian three-manifold $(\Sigma, g)$ with negative Einstein endomorphism $\mathbb M = -G$, the Gauss
equation of a hypersurface of $E^4$ reads $\mathbb M = \mathrm{adj}\,K$. On $\{\det\mathbb M > 0\}$ it is solved identically by
$\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$. Realizability with nondegenerate second fundamental form is therefore one
equation, $F(g) = \mathrm{Cod}(\tilde K(g)) = 0$. This reduction is classical (Beez, Killing, Thomas), and the zero set
of $F$ has been characterized intrinsically (Rivertz; Agaoka and Hashinaga). We study $F$ as a nonlinear operator
on metrics.

- **The symbol.** At every nondegenerate point the principal symbol of $F$ has rank two. Its kernel is the
  diffeomorphism directions plus the normal direction $K$: exactly the symbol of the linearised
  immersions, at every covector and on both branches. So $F$ is injective modulo the linearised
  immersions everywhere, and is nowhere elliptic modulo diffeomorphisms alone.
- **Transverse-traceless tensors.** The symbol is injective on transverse-traceless tensors at $\xi$ iff
  $\xi^{\mathsf T}(\sigma_1g - K)\xi \neq 0$. So the transverse-traceless slice serves exactly where the first Newton
  tensor is definite, and a slice adapted to $K$ serves everywhere.
- **The count.** The nine Codazzi components satisfy four identities, which leaves five conditions per
  point, at every nondegenerate shape operator. Cartan's test holds there with equality at order three,
  and the formal solutions of the symbol are exactly the linearised immersions.
- **Meagreness.** On a closed three-manifold the zero set of $F$, which contains the realizable metrics, is
  nowhere dense in the nondegenerate domain.
- **The round sphere.** On transverse-traceless tensors the linearisation is $\mathrm{Cod}\circ\tfrac12(-\Delta + 2)$, with
  singular values $n(n^2-1)/\sqrt2$ at level $n$, and the bound $\lVert DF\,h\rVert^2 \geq 288\lVert h\rVert^2$. At the round
  sphere $DF$ is the linearised Cotton operator, and its dual on TT, with eigenvalues $\pm n(n^2 - 1)$, is Branson's
  third-order conformal intertwiner. The regularised count of transverse-traceless modes is $10 = \dim SO(4,1)$. The straight path along a kernel direction leaves the realizable set at
  second order, while the radial lift stays in it.
- **Shells.** For metrics foliated by round 2-spheres we solve in closed form the first-order problem for
  deformations of the radial coefficient by a shell harmonic. We write down the metrics of all
  hypersurfaces swept by round 2-spheres: the radial coefficient is $H^2 + (\alpha + \Phi\,b\cdot\hat n)^2$, with $b$ a free
  tilt of the spheres' 3-planes. So the $\ell = 1$ first-order direction is realized exactly by a tilt, with no
  in-plane drift of the centres. An in-plane drift realizes it together with a shear of the shell labels.
  An intrinsically round shell need not be extrinsically round: an explicit rigid hypersurface on the convex branch
  has intrinsically round shells that lie in no 3-plane. Written with the drifting Möbius chart, the shells are umbilic
  exactly for the swept spheres.
- **The rest.** We treat the degenerate locus through two polynomial forms of the equation. One of them is
  Rivertz's six equalities in tensor form: its six components span the same space of polynomials. We give Gauss–Codazzi as the flatness of two real $\mathfrak{su}(2)$
  connections, the connection form of Lawn and Roth's two-spinor characterization; on the nondegenerate
  domain, realizability is equivalent to a single parallel spinor.

Every displayed result is reproduced by a script; Appendix V indexes them.

## MB: Closed three-manifolds as hypersurfaces of Euclidean four-space: compactness, the homogeneous geometries, and total absolute curvature

Folder: `papers/maths/MB/`. Paper: `papers/maths/MB/paper/MB.md`. Concept DOI: 10.5281/zenodo.23805266 (https://doi.org/10.5281/zenodo.23805266). Also on aiXiv 2612.03511 (https://aixiv.online/abs/2612.03511); Hexagon hexagon:2610.00680 (https://hexagonmath.org/abs/2610.00680); alphaXiv (https://www.alphaxiv.org/abs/2611.closed-three-manifolds-hypersurfaces-euclidean-four-space).

Let $(\Sigma, g)$ be a closed Riemannian three-manifold, and let $\mathbb M = -G$ be its negative Einstein endomorphism.
Where $\det\mathbb M > 0$, the companion paper [MA] reduces realizability as a hypersurface of $E^4$ to one equation,
$F(g) = 0$, and studies it locally. Here we treat the global questions.

- **Compactness.** A closed realization has $\det\mathbb M \geq R^{-6}$ at a point farthest from any centre, where $R$ is that
  distance, and so $\max\det\mathbb M \geq 125/(8\,\mathrm{diam}^6)$ by Jung's theorem. If $\det\mathbb M > 0$ everywhere, the realization is a strictly
  convex embedded sphere, unique up to rigid motion. So a closed connected metric with $\det\mathbb M > 0$ is realizable iff
  $\Sigma$ is simply connected and $F(g) = 0$. No closed three-manifold other than $S^3$ carries such a realizable metric.
- **The homogeneous geometries.** A realizable closed metric with $\det\mathbb M > 0$ and constant scalar curvature is round,
  and so is every compact locally homogeneous realization. Locally, constant $\mathbb M$-eigenvalues with $\det\mathbb M > 0$ force
  constant curvature, a case of Tsukada's classification. This recovers Agaoka and Hashinaga's list of the
  left-invariant metrics that embed locally. The eight Thurston geometries are worked as checks.
- **Total absolute curvature.** $J(g) = \int\sqrt{\det\mathbb M}\,dV$ equals $2\pi^2$ on every closed realizable metric with $\det\mathbb M > 0$, so
  any other value excludes realizability. At the round sphere $J$ is stationary. Its second variation on
  transverse-traceless tensors of level $n$ is $-(\mu_n + 2)(\mu_n + 3)/16$ times the squared norm, $\mu_n = n^2 - 3$, and its
  radical is exactly the conformal and Lie directions. $J$ is stationary at every realizable metric in $\mathcal U$. On
  conformal rays $J$ is flat to third order, and its quartic coefficient is never positive. Along the
  conformal path of [MA], $J = 2\pi^2 - \pi^2t^4/12 + O(t^6)$. On every closed orientable three-manifold $J$ is stationary at
  every metric in $\mathcal U$ with $F(g) = 0$. On the left-invariant metrics of $S^3$, $J \le 2\pi^2$ with equality only at the
  round metric, its only critical point there, and a non-round one is not even conformally immersible in $E^4$. Whether a
  conformal factor $f$ leaves $J$ flat to fourth order is a Codazzi condition on a tensor built from $\nabla^2f + f\gamma$;
  locally it has solutions beyond the known families, depending on six functions of one variable.
- **Non-convex realizations.** Embedded hypersurfaces of revolution are non-convex exactly around their necks. For
  the radial graphs $r = 1 + \varepsilon\cos2\chi$, convexity is lost at $\varepsilon = 1/5$ in a Whitney cusp of the Gauss map. With
  $\delta = \varepsilon - 1/5$, the relative excess $J/2\pi^2 - 1$ then grows as $500\,\delta^{3/2}/(9\sqrt2\,\pi)$.
- **Connectivity, and the round sphere.** Modulo isometry, the closed realizable metrics with $\det\mathbb M > 0$ form a
  contractible family, contracted by an explicit equivariant path. The embedded hypersurfaces of revolution join
  the round sphere through the degenerate locus. We collect the characterisations of the round sphere, with their
  hypotheses.

Every displayed result is reproduced by a script; Appendix V indexes them.

## M1: The Einstein volume of three-manifolds: topological floors, global variational bounds, chiral helicity, and the Gauss-map Skyrme bound

Folder: `papers/maths/M1/`. Paper: `papers/maths/M1/paper/M1.md`. Concept DOI: 10.5281/zenodo.25017108 (https://doi.org/10.5281/zenodo.25017108). Also on aiXiv 2612.03500 (https://aixiv.online/abs/2612.03500); Hexagon hexagon:2612.01108 (https://hexagonmath.org/abs/2612.01108); alphaXiv (https://www.alphaxiv.org/abs/2612.einstein-volume-gauss-map-skyrme-bound).

Let $(\Sigma, g)$ be a closed oriented Riemannian three-manifold with Einstein tensor $G_{ab} = R_{ab} - \tfrac{1}{2} R g_{ab}$, curvature operator $M^a{}_b := -g^{ac} G_{cb}$, and Einstein volume
$$J(g) := \int_\Sigma \sqrt{\det(-G_{ab})}\,d^3x = \int_\Sigma \sqrt{\det M}\,dV_g$$
on the open set $\mathcal U(\Sigma) = \{g : \det M > 0\}$. On a hypersurface $\Sigma \subset E^4$ with shape operator $K$ and Gauss map $\nu : \Sigma \to S^3$, the Gauss equation $\operatorname{adj} K = M$ identifies $J(g)$ with the total absolute Gauss–Kronecker curvature $\int_\Sigma |\det K|\,dV_g$ and with the unsigned area swept by $\nu$. Companion papers [MA] and [MB] established the local realizability operator $F = \operatorname{Cod}_g(\tilde K)$, the stationarity of $J$ at every realizable metric, the variational maximum $J \le 2\pi^2$ on left-invariant metrics on $S^3$, and the chiral Chern–Simons difference law.

This paper develops four global pillars of $J(g)$ and its Gauss-map realization. First, we complete the off-shell fourth-order variational calculus of $J$ on $\mathcal U(\Sigma)$: an exact curved double-curl identity for $\delta G_{ab}(h)$ with a bilinear remainder $\Delta^{cd}(M, h)$ orthogonal to $\tilde K := \sqrt{\det M}\,M^{-1}$, the explicit fourth-order Euler–Lagrange gradient $\nabla J(g) = -\tfrac{1}{4}\operatorname{Sym}(\operatorname{curl}_g\,{\star}F)$, its trace law $\operatorname{tr}_g(\nabla J) = -\tfrac{1}{4}\operatorname{div}_g(\nabla\tilde H - \operatorname{div}_g\tilde K)$, and the off-shell Noether–Bianchi identity $\operatorname{div}_g(\nabla J) \equiv 0$. Second, for closed oriented hypersurfaces $\Sigma^3 = \partial B^4 \subset E^4$, we prove separated sharp topological floors $P(\Sigma) \ge \pi^2(1 + g(\Sigma) + \chi(B))$ and $N_-(\Sigma) \ge \pi^2(1 + g(\Sigma) - \chi(B))$ on the positive and negative curvature totals, the topological sphere gap $J(\Sigma) < 4\pi^2 \implies \Sigma \cong S^3$, exact formulas for three fundamental tubular hypersurfaces, saturation of all three floors by the tubes $F_h \times S^1$ around tight surfaces $F_h \subset E^3$, via Boileau–Zieschang's Heegaard genus $g(F_h \times S^1) = 2h + 1$, torsion-cancelling space-curve tubes linking Fenchel and Fáry–Milnor (the bound $J > 8\pi^2$ for tubes around curves in $E^3\times\{0\}$ of nontrivial knot type), pointwise invariance of $(\det K)_\pm dV$ under parallel normal motion, and two-sided finite-time focal termination for every $\Sigma \not\cong S^3$. Third, we prove the global sharp upper bound $J(g) \le 2\pi^2$ with an exact square-deficit identity on all smooth $O(2)\times O(2)$-invariant metrics in $\mathcal U(S^3)$ (equality holding precisely on the convex realizable ones), and rule out the indefinite branch $\mathcal U_-$ globally in the round conformal class $[\gamma]$ and in the $SO(3)$-symmetric class on $S^3$. Fourth, we prove the chiral Chern–Simons sum identity defining the parity-odd chiral helicity $H(g) = -\tfrac{1}{2}\int_\Sigma \langle \tilde K, Y\rangle_g\,dV$ (exact on Berger spheres), relate gravitational Chern–Simons and Atiyah–Patodi–Singer spectral asymmetry to $J$ on Milnor metrics and Hopf Beltrami threading metrics, and show that the Gauss map $\nu : \Sigma^3 \to S^3$ is a Skyrme field of degree $\chi(B)$ whose quartic Skyrme energy density is the squared intrinsic Einstein norm $|G|_g^2$ and whose Manton–Faddeev energy bound $\mathcal E_{\kappa_2,\kappa_4}(\nu) \ge 3\sqrt{\kappa_2\kappa_4}\,J(\Sigma) \ge 6\pi^2\sqrt{\kappa_2\kappa_4}\,(1 + g(\Sigma))$ is saturated exclusively by the round sphere of radius $\sqrt{\kappa_4/\kappa_2}$.

## M2: The conformal Codazzi equation on three-dimensional space forms: Ferus potentials, triply orthogonal systems, and global rigidity

Folder: `papers/maths/M2/`. Paper: `papers/maths/M2/paper/M2.md`. Concept DOI: 10.5281/zenodo.25017110 (https://doi.org/10.5281/zenodo.25017110). Also on aiXiv 2612.03501 (https://aixiv.online/abs/2612.03501); Hexagon hexagon:2612.01109 (https://hexagonmath.org/abs/2612.01109); alphaXiv (https://www.alphaxiv.org/abs/2612.conformal-codazzi-ferus-potentials-global-rigidity).

Along a conformal ray $c(t) = e^{2tf}\gamma$ through the unit round three-sphere $(S^3, \gamma)$, the realizability operator satisfies $F(c(t)) = -t^2 DF_\gamma(df\otimes df) + O(t^3)$ and the Einstein volume satisfies $J(c(t)) = 2\pi^2 + t^4 Q(df\otimes df) + O(t^5)$, vanishing iff $(df\otimes df)^{TT} = 0$. By [MB, Proposition 5.14], fourth derivatives cancel identically and $DF_\gamma(df\otimes df) = \mathrm{Cod}_\gamma S_f$, where $L_f = \nabla^2 f + f\gamma$ and $S_f = -\mathrm{adj}_\gamma L_f + \tfrac12\sigma_2(L_f)\gamma$. By [MB, Propositions 5.12 and 5.15], every restriction $f = F|_{S^3}$ with $\mathrm{rank}\,D^2 F \le 1$ on a convex neighbourhood of $S^3 \subset \mathbb R^4$ solves $\mathrm{Cod}_\gamma S_f = 0$ with a double eigenvalue of $L_f$, whereas locally where $L_f$ has three distinct eigenvalues, Cartan–Kähler involutivity produces real-analytic triaxial solutions depending on six functions of one variable ([MB, Theorem 5.17]). Whether every *global* smooth solution on $S^3$ must have a double eigenvalue everywhere is [MB, Open Problem 7]. We develop the structural, local, and global theory of $\mathrm{Cod}_g S(L) = 0$ across three-dimensional space forms.

- **Ambient Ferus potentials, cubic pairing, and explicit jet prolongations.** For $F$ on $U \subset \mathbb R^4$ with $\psi := F - x\cdot DF$, the ambient overdetermined system $D^2\Phi = \psi D^2 F$, $\Phi - x\cdot D\Phi = \tfrac12\psi^2$ has Schwarz obstruction $-x^m(F_{mi}F_{jk} - F_{mj}F_{ik})$, which vanishes when $\mathrm{rank}\,D^2 F \le 1$ (and whose vanishing on an open neighbourhood of $S^3$ forces every $2\times 2$ minor of $D^2 F$ contracted with $x$ to vanish, Proposition 2.1), yielding explicit closed-form spherical Ferus potentials ($S_f = L_\varphi$) for all three rank-one families — parallel, conical, and a universal explicit formula for tangent developables. For every smooth solution on $S^3$ with $S_f = L_\varphi$, integration by parts yields the exact cubic pairing $\int_{S^3}\det L_f\,dV_\gamma = \tfrac23\int_{S^3}\varphi(\Delta_\gamma + 3)f\,dV_\gamma$. On the triaxial locus, we exhibit the jet-prolongation matrices $M_3$–$M_6$ (ranks $4, 9, 15, 22$; kernel dimension $6 = s_1$ throughout) and show that all $18$ four-jet cokernel obstructions vanish identically by even parity.
- **Complete cubic classification and universal rank-one infinitesimal rigidity.** Every homogeneous cubic polynomial on $S^3$ solving $\mathrm{Cod}_\gamma S_f = 0$ is strictly zonal up to a linear function in $\ker L$ ($f = c(a\cdot x)^3 + b\cdot x$), proved exhaustively via the shift identity $S(cI + B) = \tfrac12 c^2 I + cB + S(B)$ and $0$/$1$/$2$-jet analysis at a critical point. Moreover, for *every* nondegenerate ruled rank-one solution $f_0 = F_0|_{S^3}$ (zonal, conical, or tangent developable), a $2$-dimensional Bochner / holomorphic-quadratic-differential argument on each ruling $2$-sphere $\Sigma_t = H_t \cap S^3$, a global linearised Saint-Venant argument, and an explicit extension of affine-on-rulings data across the two tangent rulings (Whitney's even-function theorem) prove that $\ker(\mathrm{Cod}_\gamma\circ DS_{f_0})$ is exactly the restriction to $S^3$ of the first-order tangent space to $\{\mathrm{rank}\,D^2 F \le 1\}$ at $F_0$; thus no smooth non-rank-one branch can bifurcate transversely from any such rank-one solution.
- **Triply orthogonal systems, closed Lamé $1$-forms, and the global double-eigenvalue theorem.** On any Riemannian three-manifold $(M^3, g)$, on the distinct-eigenvalue locus $U = \{\lambda_1 < \lambda_2 < \lambda_3\}$ of a Codazzi pair $(L, S(L))$, all six off-diagonal connection coefficients vanish ($\Gamma_{123} = \Gamma_{231} = \Gamma_{312} = 0$), defining a triply orthogonal system, and the three gap-weighted eigen-coframes $\eta^i = H_i\theta^i$ are closed ($d\eta^i = 0$). Crucially, $\eta^3$ extends smoothly across the double-eigenvalue locus to all of $V_3 = \{\lambda_3 > \lambda_2\}$ as a nowhere-vanishing closed $1$-form defined up to sign (the sign of the unit eigenvector $e_3$; a genuine closed $1$-form wherever the eigen-line bundle $\mathbb R e_3$ is trivial, for instance on any simply connected open subset), and $\eta^1$ likewise to all of $V_1 = \{\lambda_1 < \lambda_2\}$. On $S^3$ (and on every closed three-manifold with finite $\pi_1$), **both** $\{\lambda_3 = \lambda_2\} \neq \emptyset$ and $\{\lambda_1 = \lambda_2\} \neq \emptyset$ are nonempty: no smooth global solution on $S^3$ can have three distinct eigenvalues everywhere (nor even a globally simple top or bottom eigenvalue). On a general closed three-manifold, an everywhere-distinct solution forces a finite cover (degree $\le 8$) diffeomorphic to $T^3$ by Tischler's theorem.
- **The flat Lorentzian metric $P(L)$, Pythagorean coordinates, and the $O(2)\times O(2)$ sector.** Globally on $M^3$, the smooth tensor $P(L) := 3L^2 - 2\sigma_1(L)L + \sigma_2(L)g = L^2 - 2S(L)$ satisfies $\mathrm{tr}_g P(L) = \tfrac32|L^{\rm tf}|_g^2$, $\det_g P(L) = -\Delta_{\rm eig}(L)$, and on $U$ is a flat Lorentzian metric, equal to $du_1^2 - du_2^2 + du_3^2$ in the canonical coordinates of every simply connected open subset of $U$. A simply connected open set $U$ carries a distinct-eigenvalue solution iff $g$ admits a Ricci-diagonal Pythagorean orthogonal coordinate system $g = h_1^2 du_1^2 + (h_1^2 + h_3^2)du_2^2 + h_3^2 du_3^2$, in which all six circular-section characteristics straighten simultaneously to $du_1 \pm du_3 = 0$, $du_1 \pm i\,du_2 = 0$, $du_3 \pm i\,du_2 = 0$. In the $O(2)\times O(2)$-invariant sector on $S^3$, every local solution solves $(f'(\theta))^2 = c_1\cos^2\theta + c_2\sin^2\theta$ with $\varphi = \tfrac12(f^2 + (f')^2 - c_1 - c_2)$ — giving explicit closed-form local triaxial solutions (including $f(\theta) = a\theta + b$) — while globally on $S^3$ only constants survive.
- **Flat-surface distances on $S^3$ and a global everywhere-distinct two-parameter family on $H^3$.** In polar-conformal coordinates $g = R^{-2}(\cos^2 a\,du_1^2 + du_2^2 + \sin^2 a\,du_3^2)$ ($R = H_2$), constant sectional curvature $\kappa$ reduces to one Schouten PDE. At $R \equiv 1$ on $S^3$, $a = u_2 + F(u_1 + u_3) + G(u_1 - u_3)$ realizes the two real characteristics explicitly: the signed distance $f(x) = \mathrm{dist}_{S^3}(x, \Sigma)$ to *any* intrinsically flat surface $\Sigma \subset S^3$ solves $\mathrm{Cod}_\gamma S_f = 0$ with $\varphi = \tfrac12 f^2 - \tfrac12$ on every regular normal-distance patch of $\Sigma$, where $f$ is smooth (off the focal and cut loci of $\Sigma$). Classifying all $1$-dimensional ($u_2$-only) solutions across $S^3$, $\mathbb R^3$, and $H^3$ reveals that on upper half-space $H^3 = \{(x, y, z) : z > 0\}$ ($g = z^{-2}(dx^2 + dy^2 + dz^2)$), the two-parameter rational family $f_{A,B}(x, y, z) = (Ax^2 + By^2)/(2z)$ ($A, B \in \mathbb R$) is **globally smooth on all of $H^3$** with $L_{f_{A,B}} = \mathrm{diag}(Az, Bz, 0)$ (three distinct eigenvalues everywhere for distinct nonzero $A, B$) and $S_{f_{A,B}} = (-AB)L_{z^2/6}$. So global rigidity fails on the non-compact $H^3$. On closed three-manifolds an everywhere-distinct pair forces a finite cover $T^3$ (Theorem 4.2(4)), so no closed hyperbolic three-manifold carries one, while flat $T^3$ carries constant ones (§8, Open problem 3): compactness is essential for rigidity, and positive curvature is not needed for it.
- **Global gauge structure, maximum bound, Combescure pairs, and degree $\le 4$ numerical evidence.** Every global smooth solution on $S^3$ satisfies the conformal-potential lock $w = \tfrac12 f^2 - \varphi$, the Killing-image obstruction $\mathcal L_V\gamma = T_f$ for $V = \tfrac12\mathrm{curl}_\gamma X$, the interior maximum bound $|e_2(a)(p_*)| \ge 1$ at every maximum of $R = H_2$ on $U \subset S^3$, and an equivalence to strictly convex $4$-dimensional Combescure pairs $(M_c, \widetilde M_c)$, in which, on the regular region where the double eigenvalue has multiplicity exactly two, the double-eigenvalue (rank-one) solutions are precisely the channel hypersurfaces swept by round $2$-spheres. Reverse-mode BFGS searches across $\mathcal H_2\oplus\mathcal H_3\oplus\mathcal H_4$ ($\dim 50$) provide strong numerical evidence (not a formal proof) that no distinct-eigenvalue polynomial solutions exist through degree $4$.

Every displayed result is reproduced by a script; Appendix V indexes them.

## M3: The quermassintegral ladder of convex hypersurfaces in Euclidean four-space: exact Alexandrov–Fenchel deficits, the depressed Steiner cubic, and Noether conservation laws

Folder: `papers/maths/M3/`. Paper: `papers/maths/M3/paper/M3.md`. Concept DOI: 10.5281/zenodo.25017112 (https://doi.org/10.5281/zenodo.25017112). Also on aiXiv 2612.03502 (https://aixiv.online/abs/2612.03502); Hexagon hexagon:2612.01110 (https://hexagonmath.org/abs/2612.01110); alphaXiv (https://www.alphaxiv.org/abs/2612.quermassintegrals-alexandrov-fenchel-steiner-cubic).

Let $\Omega \subset E^4$ be a smooth strictly convex body with boundary $\Sigma = \partial\Omega$, support function $h : S^3 \to \mathbb R$, reverse Weingarten operator $L_h = \nabla^2 h + h\gamma > 0$ on the unit $3$-sphere $(S^3, \gamma)$, and surface quermassintegrals $W_k(\Sigma) = \int_\Sigma \sigma_k(K)\,dV_g = \int_{S^3}\sigma_{3-k}(L_h)\,d\nu$ ($k = 0, 1, 2, 3$). Because $W_2 = 3\int_{S^3} h\,d\nu$ is *linear* in $h$ in ambient dimension four while $W_3 \equiv 2\pi^2$ is constant, the quermassintegral ladder acquires a rigid algebraic and spectral structure at every finite amplitude.

We establish five main results. First, writing $h = a(1 + \zeta)$ with mean support $a = \bar h$ and $\int_{S^3}\zeta\,d\nu = 0$, we prove in three lines — without invoking Brunn–Minkowski — the exact all-amplitude spectral identity $W_2^2 - 3W_1W_3 = 6\pi^2 a^2\int_{S^3}\zeta\,(-\Delta_\gamma - 3)\zeta\,d\nu = 6\pi^2 a^2\sum_{\ell\ge 2}(\ell - 1)(\ell + 3)\|\zeta_\ell\|_{L^2(S^3)}^2 \ge 0$, with equality if and only if $\Sigma$ is a round sphere, and identify $(-\Delta_\gamma - 3)$ with the fixed-$4$-volume second variation of area; using Reilly's divergence-free adjugate identity $\operatorname{div}_\gamma(\operatorname{adj}_\gamma L_\zeta) = 0$, we obtain the exact all-amplitude cubic-plus-quartic identity for the second deficit $W_1^2 - 3W_0W_2$. Second, reparametrising parallel bodies $\Omega + \delta B^4$ by $u = \bar h + \delta$ puts the ladder into depressed cubic form $W_0(u) = 2\pi^2 u^3 - I_2 u + \mathcal C_3$, governed by two complete shift invariants $(I_2, \mathcal C_3 = \int_{S^3}\det L_{\tilde f}\,d\nu)$ ($\tilde f = h - \bar h$); on conformal Codazzi support functions ($S_{\tilde f} = L_{\tilde\varphi}$) of companion [M2], $\mathcal C_3$ pairs linearly with $\tilde\varphi$ via $\mathcal C_3 = -\tfrac{2}{3}\int_{S^3}\tilde\varphi\,(-\Delta_\gamma - 3)\tilde f\,d\nu$. Third, for the four-volume Steiner quartic $V(\Omega + \delta B^4) = V + W_0\delta + \tfrac{1}{2}W_1\delta^2 + \tfrac{1}{3}W_2\delta^3 + \tfrac{1}{4}W_3\delta^4$, Newton's inequalities are identically Brunn–Minkowski ($3W_0^2 \ge 4VW_1$) and the two surface Alexandrov–Fenchel inequalities, all three holding with equality iff a fourfold zero (uniquely the round sphere), whereas smooth zonal deformations of harmonic degree $2$ and $3$ open a complex conjugate pair linearly; the unit $4$-cube, whose Steiner polynomial is known to be real-rooted (Katsnelson 2008), together with the elongated boxes, its $C^{1,1}$ parallel bodies and, by approximation, $C^\infty$ strictly convex bodies near it (Corollary 3.3), shows that four real zeros alone do not select roundness. Fourth, Noether's first theorem yields sixteen exact translation laws $\int_{S^3}\nu\,\sigma_m(L_h)\,d\nu = 0$ and the three Minkowski–Hsiung scaling identities, parallel motion realizes a geometric Costa–Stam entropy-power concavity $(\ln W_0)'' \le -\tfrac{1}{3}((\ln W_0)')^2$, and the space-form Riccati–Steiner chain isolates flat $E^4$ ($c = 0$) as the unique ambient geometry keeping $W_3$ constant and free of downward rung mixing. Fifth, extending $(W_0, W_1, W_2, W_3)$ intrinsically off-shell to Riemannian three-manifolds in $\mathcal U(S^3) = \{g : \det(-G) > 0\}$, we derive the fourth-order divergence-free Euler–Lagrange gradient $\nabla W_1(g)$ (satisfying Noether's second theorem on every rung and $(\nabla W_1)\cdot K = R/2$ on realizable hypersurfaces), compute the exact transverse-traceless second-variation ladder $\lambda_0, \dots, \lambda_3$ at the round sphere (showing that both Alexandrov–Fenchel deficits share the strictly positive TT Hessian $\tfrac{3}{4}(n^2 - 1)^2$ and $\zeta$-regularised trace $+3$), and record the global off-shell Milnor deficit square.

## M4: The linearised realizability operator on round odd spheres is the linearised Cotton operator, and on $S^3$ Branson's spin-2 intertwiner: $\zeta_{TT}(0) = \dim SO(n+1, 1)$, exact functional determinants, and spin-2/spin-0 trace duality

Folder: `papers/maths/M4/`. Paper: `papers/maths/M4/paper/M4.md`. Concept DOI: 10.5281/zenodo.25017114 (https://doi.org/10.5281/zenodo.25017114). Also on aiXiv 2612.03503 (https://aixiv.online/abs/2612.03503); Hexagon hexagon:2612.01111 (https://hexagonmath.org/abs/2612.01111); alphaXiv (https://www.alphaxiv.org/abs/2612.branson-intertwiner-cotton-york-spectral-geometry).

Let $(S^n, \gamma)$ be the unit round sphere of odd dimension $n = 2m + 1 \ge 3$, and let $F^{(n)}(g) = \operatorname{Cod}_g(\tilde K^{(n)}(g))$ be the third-order Riemannian realizability operator defined on $\{\det\mathbb M^{(n)} > 0\}$ by the degree-$m$ Lovelock adjugate $\mathbb M^{(n)}$ and $\tilde K^{(n)} = (\det\mathbb M^{(n)})^{1/(n-1)}(\mathbb M^{(n)})^{-1}$ (for $n = 3$, $\mathbb M^{(3)} = -G$, the negative Einstein tensor). We establish five theorems governing the spectral geometry of $DF^{(n)}_\gamma$ and the transverse-traceless ($TT$) second variation of total absolute curvature $J(g) = \int_{S^3}\sqrt{\det(-G)}\,dV_g$.

First, on $(S^3, \gamma)$, we give a standalone proof that $DF_\gamma = DC_\gamma$ pointwise on all of $\operatorname{Sym}^2 T^*S^3$ (where $C(g) = \operatorname{Cod}_g(\operatorname{Ric}_g - \tfrac{1}{4}R_g g)$ is the three-dimensional Cotton tensor). Hodge dualisation yields $2{\star}DF_\gamma = 2DY_\gamma : \operatorname{Sym}^2_0[0] \to TT[3]$, which restricts on $TT(S^3)$ to $\operatorname{curl}_\gamma\circ(-\Delta_\gamma + 2)$ with chiral eigenvalues $\pm n(n^2 - 1)$ on the $SO(4)$ summands $(j, j+2)\oplus(j+2, j)$ of dimension $n^2 - 4$ each ($n = 2j + 3 \ge 3$, the $s = 2$ case of the helicity-$s$ count $n^2 - s^2$ per chirality), transforms with Möbius conformal weights $0 \to 3$ as Branson's third-order spin-2 intertwiner, and closes the exact conformal BGG deformation sequence $0 \to \mathfrak{so}(4,1) \to \mathfrak X(S^3) \xrightarrow{\mathcal K} \operatorname{Sym}^2_0 \xrightarrow{2{\star}DF_\gamma} TT \to 0$.

Second, we prove $\zeta_{TT}(0) = 10 = \dim\mathfrak{so}(4,1)$ by two independent routes: direct Hurwitz continuation across the entire even-power multiplier class $\lambda_n = c\,n^p(1 + \sum_{k\ge 1}a_k n^{-2k})$ — together with explicit odd-power counterexamples shifting the count to $10 + 8a/3 - 2a^3/9$ and $10 - 2a/3$ — and a conceptual Gilkey–Lichnerowicz proof yielding the complete Hodge–York sector table ($\operatorname{Sym}^2_0 : 0$, exact $\operatorname{im}\mathcal K : -5$, coexact $\operatorname{im}\mathcal K : -5$, $TT : +10$, Obata scalar shape modes $n \ge 3 : -5$).

Third, we prove a general cancellation theorem on odd-dimensional spheres: for any even polynomial multiplicity $d(N)$ and commuting positive multipliers in even powers of $1/N$, the Kontsevich–Vishik multiplicative anomaly vanishes identically ($\ln\det_\zeta(AB) = \ln\det_\zeta A + \ln\det_\zeta B$), and every symmetric factor pair $(N^2 - a^2)$ cancels all odd powers of $m$ in $d(m - a) + d(m + a)$, eliminating Glaisher–Kinkelin constants. Unifying $DF_\gamma^* DF_\gamma|_{TT} = \tfrac{1}{2}P_3^2$ and the $TT$ Hessian $\mathcal Q_{TT} = -\tfrac{1}{16}P_1 P_3$ of $J$ ($P_1 = B = \sqrt{-\Delta_\gamma + 1}$, $P_3 = B(B^2 - 1)$), we derive exact elementary closed forms in $\zeta(3)/\pi^2$, $\ln 2$, $\ln 3$, and $\ln\pi$ for $\ln\det_\zeta(P_1|_{TT})$, $\ln\det_\zeta(P_3|_{TT})$, $\ln\det_\zeta(\tfrac{1}{2}P_3^2|_{TT})$, $\ln\det_\zeta(\tfrac{1}{16}P_1P_3|_{TT})$, and the scalar Jacobi operator $(B^2 - 4)|_{\mathrm{scal}, n\ge 3}$.

Fourth, on York's splitting $\operatorname{Sym}^2 T^*S^3 = TT \oplus \operatorname{im}\mathcal K \oplus C^\infty\gamma$, linearised scalar curvature $\delta R$ and $DF_\gamma$ act on complementary gauge-invariant sectors; $\zeta_{TT}(0) + 2\zeta_{\mathrm{scal}, n\ge 3}(0) = 0$ and $\operatorname{Tr}_\zeta(\mathcal Q_{TT}) = 0$; and at *every* harmonic shell $n \ge 1$ the spin-2 and spin-0 traces satisfy the exact multiplicity–eigenvalue swap $\operatorname{Tr}_{TT, n}(\mathcal Q_{TT}) = -\tfrac{1}{8}\operatorname{Tr}_{\mathrm{scal}, n}((B^2 - 1)(B^2 - 4)) = -\tfrac{1}{8}n^2(n^2 - 1)(n^2 - 4)$, together with a four-way shell identity of common value $n(n^2 - 4)$ and closed-form partial sum $\tfrac{1}{4}(N - 2)(N - 1)(N + 2)(N + 3)$.

Fifth, answering the linearisation question of [MA, Open Problem 5] at every round odd sphere $S^{2m+1}$ ($n = 2m + 1 \ge 3$), we prove $\delta\mathbb M^{(n)} = \tfrac{1}{n-2}\delta(-G)$, $DF^{(n)}_\gamma = DC_\gamma$ identically on $\operatorname{Sym}^2 T^*S^n$, exact $TT$ singular values $\lambda_N^2 = \frac{1}{2(n-2)^2}(N^2 - (\frac{n-3}{2})^2)(N^2 - (\frac{n-1}{2})^2)^2$, universal mode count $\zeta_{TT}^{(n)}(0) = \binom{n+2}{2} = \dim SO(n+1, 1)$ ($10, 21, 36, 55, 78$ for $n = 3, 5, 7, 9, 11$), the exact closed-form $S^5$ determinant $\ln\det_\zeta(DF^{(5)*}_\gamma DF^{(5)}_\gamma|_{TT}) = -\frac{27\zeta(5)}{8\pi^4} + \frac{81\zeta(3)}{8\pi^2} + 9\ln 2 - 15\ln 3 - 36\ln\pi$, and three structural obstructions showing why $n = 3$ is unique. Off the round sphere, at every strictly convex hypersurface $S^3 \subset E^4$, the curved Calabi–BGG complex is exact, and the regularised mode count of the gauge slice is $\zeta_{\mathcal S(g_0)}(0) = \dim\ker G = 10$, the number of rigid motions of $E^4$, obtained from Kontsevich and Vishik's canonical trace with no spectral data (Theorem 5.2).

## M5: The conformal Fisher ladder $d^2/(d+1)$: spherical Cauchy families, $d$-leg tripod extrema, spectral bathtub inequalities, and characterisations of dimension three

Folder: `papers/maths/M5/`. Paper: `papers/maths/M5/paper/M5.md`. Concept DOI: 10.5281/zenodo.25017116 (https://doi.org/10.5281/zenodo.25017116). Also on aiXiv 2612.03504 (https://aixiv.online/abs/2612.03504); Hexagon hexagon:2612.01112 (https://hexagonmath.org/abs/2612.01112); alphaXiv (https://www.alphaxiv.org/abs/2612.conformal-fisher-ladder-spherical-cauchy).

The rational sequence $\operatorname{rung}(d) := \frac{d^2}{d+1}$ ($d = 1, 2, 3, 4, \dots \mapsto \tfrac{1}{2}, \tfrac{4}{3}, \tfrac{9}{4}, \tfrac{16}{5}, \dots$) arises independently in three distinct mathematical domains: the information geometry of Möbius-invariant spherical Cauchy families on $S^d \subset E^{d+1}$, extremal harmonic-defect ratios on complete $d$-vertex graphs, and spectral-cutoff variational problems on round spheres and cylinders. We unify these appearances in a standalone pure-mathematics framework and isolate the exact algebraic and analytic mechanisms that single out dimension $d = 3$.

First, on the unit sphere $S^d \subset E^{d+1}$ ($d \ge 2$), we pair the Möbius Jacobian (spherical Cauchy) Fisher metric $g_F = \frac{d^2}{d+1}g_{\mathbb H^{d+1}}$ on the Poincaré ball $B^{d+1}$ (McCullagh 1996; Kato and McCullagh 2020) with the two-sided ambient Dirichlet-to-Neumann half-sum $B_d = \tfrac{1}{2}(\Lambda_{\rm in} + \Lambda_{\rm out}) = \sqrt{-\Delta_{S^d} + (\frac{d-1}{2})^2}$. At the origin $b = 0$, the pullback $\int_{S^d}(\partial_i u_0)\,B_d\,(\partial_j u_0)\,d\mu = 2\delta_{ij}$ is independent of $d$, yielding $g_F(0)_{ij} = \frac{2d^2}{d+1}\int_{S^d}(\partial_i u_0)B_d(\partial_j u_0)\,d\mu$; on $S^3$, we record the exact intra-shell quadrupole Fisher law $\tfrac{2}{3}n^2$ and the conformal invariance and diagonal KL concentration of the restricted $4$D harmonic Green kernel $(4\pi^2|x - y|^2)^{-1}$.

Second, on a $d$-star ($d \ge 2$) with positive arm lengths $a = (a_1, \dots, a_d) \in \mathbb R_{>0}^d$, pairwise tip distances $a_i + a_j$, complete-graph pairwise wire length $W(a) = \sum_{i < j}(a_i + a_j) = (d - 1)\sum_{i=1}^d a_i$, and resistor / harmonic-defect functional $D_*(a) = L - R_{\rm eff} = \sum_{i=1}^d a_i - (\sum_{i=1}^d a_i^{-1})^{-1}$ (extending the $d = 3$ tripod functional of OpenAI Math 2026), we prove by the arithmetic–harmonic mean inequality that
$$\frac{W(a)}{D_*(a)} \;\le\; \frac{d^2}{d + 1} \qquad \forall\,a \in \mathbb R_{>0}^d,$$
with equality if and only if $a_1 = \cdots = a_d$ (reproducing the entire conformal Fisher ladder). In the asymptotic spectrum of tensors, however, the sharp $d$-site shared-label lower bound on the $d$-star is Zhou's quadratic mass $Q_d^*(a) = \max_{p \in \Delta_d} 4\sum_{i=1}^d a_i p_i(1 - p_i)$, which equals $L - (d - 2)^2 R_{\rm eff}$ when every $a_i > (d - 2)R_{\rm eff}$ (short arms drop out otherwise) and has equal-arm complete-graph exponent $\tau(K_d) = d^2/4$ (Zhou 2026; Pokutta 2026; Grenfell 2026). Thus $Q_d^*(a) = L - R_{\rm eff}$ identically at $d = 3$ only: by Thomson's principle on the star, Zhou's objective is the star's length less the power dissipated by arm currents whose net value the simplex fixes at $d - 2$, and only one unit of current costs exactly $R_{\rm eff}$. Among all $d > 0$, $d = 3$ is the unique crossing of the conformal Fisher / resistor ladder $\operatorname{rung}(d) = \frac{d^2}{d+1}$ with the complete-graph tensor and half-mean-curvature-squared ladder $(d/2)^2$, as well as the unique solution of the consecutive-rung product law $\operatorname{rung}(d - 1)\,\operatorname{rung}(d) = d$ ($\tfrac{4}{3}\cdot\tfrac{9}{4} = 3$).

Third, for spectral cutoff traces on $S^d(a)$ weighted by profiles $0 \le \varphi \le 1$ (smooth for the pointwise expansion, measurable for the moment functionals), we derive the two-term Weyl–Seeley moment coefficients $c_0(d), c_2(d)$ and prove via the bathtub principle that the dimensionless ratio $\mathcal I_d[\varphi] = c_0(N_d c_2)^{-(d+1)/(d-1)}$ is uniquely minimised in every dimension $d \ge 2$ by the indicator cutoff $\varphi = \mathbf 1_{[0, 1]}$ (satisfying $2M_1/M_0 = 1$ at $d = 3$). Under the sphere-area normalisation $N_d = S_{d-1}$, $\mathcal I_d[\mathbf 1_{[0,1]}]$ is provably transcendental for every integer $d \ge 2$ except $d = 3$ (where it equals $\tfrac{9}{4} = \operatorname{rung}(3)$); under $N_d = 4\pi$, it is transcendental for every even $d$ and rational uniquely at $d = 3$ across all $2 \le d \le 25$. On the cylinder $\mathbb R \times S^d(a)$, the sharp-cutoff ratio between the half-trace sum and the Weyl mode count simplifies identically to $\rho_{\rm spec}(d) = \sqrt{\pi}\,\Gamma(\frac{d+1}{2})/\Gamma(\frac{d}{2})$, and Cauchy–Schwarz on the Gamma integral proves $\rho_{\rm spec}(d) < \sqrt{\pi d/2} < d - 1$ for all $d \ge 4$, showing unconditionally that $\rho_{\rm spec}(d)$ coincides with the Euler–Legendre scaling ratio $d - 1$ if and only if $d = 3$. Finally, we pair the two Fisher readings of an $\ell = 1$ normal displacement of $S^d(a) \subset E^{d+1}$ and record the $E^4$ identification of the shared-bit mean-width price $V_1(\Omega)$ with $W_2(\partial\Omega)/(4\pi) = \tfrac{1}{8\pi}\int_{\partial\Omega} R\,dV$ (companion [G2]).

## M6: Kubota's integral-geometric formulas on hypersurfaces of Euclidean four-space: exact projection constants, the signed non-convex extension, fold excesses, and intrinsic branch signs

Folder: `papers/maths/M6/`. Paper: `papers/maths/M6/paper/M6.md`. Concept DOI: 10.5281/zenodo.25017118 (https://doi.org/10.5281/zenodo.25017118). Also on aiXiv 2612.03505 (https://aixiv.online/abs/2612.03505); Hexagon hexagon:2612.01174 (https://hexagonmath.org/abs/2612.01174); alphaXiv (https://www.alphaxiv.org/abs/2612.kubota-projection-hypersurfaces-euclidean-four-space).

Let $\Sigma = \partial\Omega \subset E^4$ be a smooth ($C^3$) closed embedded hypersurface bounding a compact domain $\Omega \subset E^4$, oriented by its outward unit normal $\nu : \Sigma \to S^3$ with shape operator $K = d\nu$ and unnormalized quermassintegrals $W_k(\Sigma) := \int_\Sigma \sigma_k(K)\,dV_g$ ($k = 0, 1, 2, 3$). In ambient dimension four, $W_0 = \mathrm{Vol}_3(\Sigma)$, $W_1 = \int_\Sigma \mathrm{tr}(K)\,dV_g$, $W_2 = \tfrac{1}{2}\int_\Sigma R_g\,dV_g$, and $W_3 = \int_\Sigma \det(K)\,dV_g = 2\pi^2\chi(\Omega)$. We give a self-contained differential-geometric treatment of Kubota's projection formulas on $\Sigma$ without convexity assumptions.

- **Exact convex projection constants.** Instantiating classical Kubota theory in the unnormalized convention $W_k = \int_\Sigma \sigma_k(K)\,dV_g$ yields all seven exact formulas across hyperplane ($q = 3$), two-plane ($q = 2$), and one-line ($q = 1$) projections, including $W_0 = \frac{3\pi}{2}\fint_{S^3}\mathrm{Vol}_3(\pi_{\hat w}\Omega)\,d\bar\mu$, $W_1 = \frac{3\pi}{2}\fint_{S^3}\mathrm{Area}_2(\partial\pi_{\hat w}\Omega)\,d\bar\mu$, $W_2 = \frac{3\pi}{4}\fint_{S^3}(\int_{\partial\pi_{\hat w}\Omega} H_2\,dA)\,d\bar\mu = 3\pi^2\fint_{S^3}\mathrm{width}_{\hat w}(\Omega)\,d\bar\mu$, and $W_3 = \frac{\pi}{2}\fint_{S^3}(\int_{\partial\pi_{\hat w}\Omega} K_2\,dA)\,d\bar\mu$.
- **Pointwise Schur-complement and Reilly–Newton Stokes bridge.** For any smooth closed embedded hypersurface $\Sigma \subset E^4$ and any regular direction $\hat w \in S^3$ of $\varphi_{\hat w} := \langle\nu, \hat w\rangle$, let $\Omega_+(\hat w) := \{\varphi_{\hat w} > 0\}$, $S(\Sigma, \hat w) := \{\varphi_{\hat w} = 0\}$, $\kappa_{\hat w} := \langle K\hat w, \hat w\rangle$, and $\Gamma_{\hat w} := \pi_{\hat w}(S(\Sigma, \hat w)) \subset \hat w^\perp \cong E^3$. On the immersed locus $S_{\rm reg} = \{\kappa_{\hat w} \neq 0\}$, the projected two-dimensional shape operator $K_{\rm proj}$ is the exact $2\times 2$ Schur complement of $\kappa_{\hat w}$ in $K$, and the divergence-free Newton tensors $T_r(K)$ ($r = 0, 1, 2$) satisfy $\langle T_r(K)\hat w, K\hat w\rangle = \kappa_{\hat w}\,\sigma_r(K_{\rm proj})$ identically. Integrating $\mathrm{div}_\Sigma(-T_r(K)\nabla_\Sigma u_{\hat w}) = (r + 1)\sigma_{r+1}(K)\langle\nu, \hat w\rangle$ over $\Omega_+(\hat w)$ yields, for every regular $\hat w$ (and with the second equality for $\bar\mu$-a.e. $\hat w \in S^3$), the pointwise identity
  $$\int_{\Omega_+(\hat w)} (r + 1)\,\sigma_{r+1}(K)\,\langle\nu, \hat w\rangle\,dV_g \;=\; \int_{S(\Sigma, \hat w)} \frac{\langle T_r(K)\hat w, K\hat w\rangle}{|K\hat w|}\,dA_S \;=\; \int_{\Gamma_{\hat w}^{\rm reg}} \operatorname{sgn}(\kappa_{\hat w})\,\sigma_r(K_{\rm proj})\,dA_{\Gamma_{\hat w}},$$
  extending smoothly across generic Whitney cusp edges $\{\kappa_{\hat w} = 0\}$.
- **Signed non-convex Kubota theorem.** Averaging over $\hat w \in S^3$ — confirmed independently by incidence-manifold coarea without Stokes's theorem — recovers all four rungs $W_0, W_1, W_2, W_3$ on *every* smooth closed embedded hypersurface $\Sigma \subset E^4$ with the exact convex constants: $W_0$ via fiber Euler characteristic $N_{\hat w}(y) = \chi(\pi_{\hat w}^{-1}(y)\cap\Omega)$; $W_1, W_2, W_3$ via the signed shadow-boundary integrals $\int_{\Gamma_{\hat w}^{\rm reg}}\operatorname{sgn}(\kappa_{\hat w})\sigma_r(K_{\rm proj})\,dA_{\Gamma_{\hat w}}$; and $W_2$ via the one-dimensional signed slice breadth $w_{\rm signed}(\hat w) = \int_{-\infty}^\infty \chi(\Omega\cap\{x\cdot\hat w = t\})\,dt = \hat u(\hat w) + \hat u(-\hat w)$, where $\hat u(\hat w) = \sum_{x\in\nu^{-1}(\hat w)}\operatorname{sgn}(\det K_x)\langle X(x), \hat w\rangle$ is the signed support function. For $W_1$ the averaged signed and unsigned projected-contour formulas, with the constant $\frac{3\pi}{2}$, are Dutertre's (2008), in the polar-variety integral geometry of Langevin and Shifrin (1982); what this paper adds is their pointwise, direction-by-direction form and the Newton-tensor route to every rung.
- **Exact fold excesses and convexity rigidity.** Replacing signed weights by unsigned ones produces strictly nonnegative fold excesses: $\mathcal E_{\rm fold}^{(1)} := W_1^{\rm abs} - W_1 = \frac{3}{2\pi}\int_\Sigma\int_{S^2_x}(\kappa_{\hat w})_-\,dA\,dV_g \ge 0$ (vanishing iff $\Omega$ is convex), $\mathcal E_{\rm fold}^{(3)} := W_3^{\rm abs} - W_3 = 2 N_-(\Sigma) = J(\Sigma) - 2\pi^2\chi(\Omega) \ge 0$ (identically equalling the Chern–Lashof excess of [MB]), and $\mathcal E_{\rm fold}^{(0)} := W_0 - W_0^{\rm outer} \ge 0$ (vanishing iff $\Omega$ is convex); the convexity characterisations are for connected $\Sigma$.
- **Intrinsic branch-sign separation on $\mathcal U$.** Passing from smooth $K$ to the intrinsic algebraic shape proxy $\tilde K = \sqrt{\det\mathbb M}\,\mathbb M^{-1} = \varepsilon K$ ($\varepsilon = \operatorname{sgn}(\det K)$) on $\mathcal U = \{\det\mathbb M > 0\}$ leaves the $W_2$ Newton-flux density strictly branch-independent ($\varepsilon^2 = +1$) across rank-two seams $\{\det\mathbb M = 0\}$, whereas $W_1$ and $W_3$ carry the single branch sign $\varepsilon$.
- **Every dimension.** The Newton–Schur identity, the lit-region Stokes identity, the signed Kubota formulas with the constants $n|S^n|/((r + 1)|S^{n-1}|)$, and the $W_1$ and top-rung fold excesses hold for every smooth closed embedded hypersurface $\Sigma^n \subset E^{n+1}$ (Theorem 6.3).

The symbolic identities, test bodies, fold excesses and controls are checked by `test_3047`, `test_3056` and `test_730`; the theorems are proved in the text, and Appendix V indexes the checks.

## M7: The total scalar curvature quermassintegral inequalities on non-convex hypersurfaces of Euclidean four-space

Folder: `papers/maths/M7/`. Paper: `papers/maths/M7/paper/M7.md`. Concept DOI: 10.5281/zenodo.25017120 (https://doi.org/10.5281/zenodo.25017120). Also on aiXiv 2612.03506 (https://aixiv.online/abs/2612.03506); Hexagon hexagon:2612.01175 (https://hexagonmath.org/abs/2612.01175); alphaXiv (https://www.alphaxiv.org/abs/2612.scalar-curvature-quermassintegral-inequalities).

Let $\Sigma = \partial\Omega \subset E^4$ be a smooth closed embedded hypersurface bounding a compact domain $\Omega \subset E^4$, oriented by its outward unit normal $\nu$, with shape operator $K = d\nu$, elementary symmetric curvatures $\sigma_1 = \operatorname{tr}(K)$, $\sigma_2 = \tfrac{1}{2}R_g$, and $\sigma_3 = \det(K)$, hypersurface three-volume $W_0(\Sigma) = \operatorname{Vol}_3(\Sigma)$, total scalar curvature $W_2(\Sigma) = \int_\Sigma \sigma_2(K)\,dV_g = \tfrac{1}{2}\int_\Sigma R_g\,dV_g$, and enclosed four-volume $V(\Omega) = \operatorname{Vol}_4(\Omega)$. We investigate the two scale-free quermassintegral inequalities normalized to $1$ on round three-spheres $S^3(a)$:
$$Q_B(\Sigma) \;:=\; \frac{W_2(\Sigma)^3}{108\,\pi^4\,W_0(\Sigma)} \;\ge\; 1 \qquad (\text{Formulation B}), \qquad\qquad Q_A(\Sigma) \;:=\; \frac{W_2(\Sigma)^4}{2592\,\pi^6\,V(\Omega)} \;\ge\; 1 \qquad (\text{Formulation A}),$$
which satisfy $Q_A(\Sigma) \ge Q_B(\Sigma)^{4/3}$ on every closed embedded hypersurface by the four-dimensional isoperimetric inequality, and are known to hold on all smooth star-shaped $2$-convex ($\sigma_1 > 0, \sigma_2 > 0$) domains by Guan and Li (2009). We establish the exact landscape once $2$-convexity is relaxed:

- **Unconditional $SO(3)$-symmetric rigidity.** On *every* smooth closed embedded $SO(3)$-symmetric topological three-sphere $\Sigma \subset E^4$ — with no convexity, mean-convexity, $2$-convexity, or star-shapedness assumption — an elementary six-line integration-by-parts, one-dimensional Dirichlet Poincaré, and AM–GM argument proves $W_2(\Sigma) = 4\pi\int_0^L (1 + \dot\rho^2)\,ds > 0$ and both $Q_B(\Sigma) \ge 1$ and $Q_A(\Sigma) \ge 1$, with equality if and only if $\Sigma$ is a round sphere (providing an elementary independent route to the $n = 3, k = 2$ case of Sheng and Wang 2026). This explains why zonal radial-graph searches cannot detect violations.
- **Regime I (unconstrained star-shaped spheres): both A and B fail, and $W_2 < 0$ is attained.** Using an exact $SO(2)\times SO(2)$ Hopf integration-by-parts identity, we prove analytically that real-analytic star-shaped Clifford-plateau spheres attain strictly negative total scalar curvature $W_2(\Sigma) < 0$, with $W_2/W_0^{1/3} \to -(2\pi^2)^{2/3} < 0$ ($Q_B \to -\tfrac{1}{27}$) and $W_2/V^{1/4} \to -2^{5/4}\pi^{3/2} < 0$.
- **Regime IIa (star-shaped, strictly mean-convex, non-$2$-convex spheres): Formulation B fails; Formulation A remains open.** Smoothing the intersection of an explicit rational $SO(2)\times SO(2)$-symmetric hyperboloid $\rho_2^2 = h(\rho_1^2)$ (certified strictly mean-convex for all $\rho_1 \ge 1$ by exact Sturm real-root isolation) and a large ball $B^4(R)$ via $e^{-p F_1} + e^{-p F_2} = 1$ yields real-analytic, strictly star-shaped, strictly mean-convex ($\sigma_1 > 0$), non-$2$-convex closed embedded spheres $\Sigma_{R, p}$ with $Q_B(\Sigma_{R, p}) \to \frac{1680914269}{2058352785} \approx 0.816631 < 1$ while $Q_A(\Sigma_{R, p}) \to \frac{1998607065841}{1623574305225} \approx 1.230992 > 1$, cleanly separating Formulation B from Formulation A inside Regime IIa.
- **Non-star-shaped strictly mean-convex spheres: both A and B fail.** Dropping star-shapedness in the same real-analytic family allows slopes arbitrarily close to the minimal Clifford cone $\{\rho_1 = \rho_2\}$ (Simons 1968), yielding strictly mean-convex embedded three-spheres with $Q_B \to \frac{25}{36} < 1$ and $Q_A \to \frac{625}{648} < 1$ — demonstrating that the $\Gamma_2$ hypothesis of Li and Li (2026) cannot be weakened to $\Gamma_1$ in $E^4$.
- **Regime IIb (nonnegative scalar curvature $R_g = 2\sigma_2 \ge 0$): closed completely.** Strict $\sigma_2 > 0$ forces $\sigma_1 > 0$ automatically (placing $\Sigma$ in $\Gamma_2$), so both A and B hold with unique round-sphere equality for star-shaped (Guan and Li 2009) and spiral-star-shaped (J. Li 2026) domains, and $W_2^2 \ge 6\pi^2 W_1$ holds for *every* smooth embedded three-sphere with no star-shapedness assumption (Li and Li 2026). Weak $\sigma_2 \ge 0$ is closed by Huang and Wu (2013, Theorem 1: $\sigma_2 \ge 0$ forces $\sigma_1 \ge 0$) together with the $k = 2$ cone-preservation argument of Huisken and Sinestrari (1999): short-time mean curvature flow immediately enters strict $\Gamma_2$ while preserving star-shapedness, establishing $Q_B \ge 1$, $Q_A \ge 1$, and $W_2^2 \ge 6\pi^2 W_1$ in the limit $t \to 0^+$.
- **The pair cone ($\kappa_i + \kappa_j > 0$, between $\Gamma_2$ and $\Gamma_1$): Formulation B holds with torus symmetry, and for every star-shaped sphere whose inverse mean curvature flow keeps the cone.** Regime IIa's counterexamples lie outside this cone. On every $SO(2)\times SO(2)$-symmetric sphere in it, $\sigma_2$ may be negative, yet a trap on the tangent angle, Lemma 3.1 and an increasing rearrangement give $Q_B(\Sigma) \ge Q_B(\Sigma^*) \ge 1$, with equality only for round spheres (Theorem 5.4). For a general star-shaped sphere, $W_2W_0^{-1/3}$ does not increase under inverse mean curvature flow while $\int(\sigma_1\sigma_2 - 9\sigma_3)/\sigma_1 \ge 0$, and $\sigma_1\sigma_2 - 9\sigma_3$ is Schur's polynomial in the pair sums, nonnegative on the cone (Lemma 5.5, Theorem 5.6).

Every exact algebraic identity, Sturm certificate, rational asymptote, and numerical benchmark is reproduced by `test_3048`, `test_3049`, `test_3130` and `test_3131`; Appendix V indexes them.

## M8: Local geometry of the realizable set, variational stability of the Einstein volume, and the DeWitt cone on three-manifolds

Folder: `papers/maths/M8/`. Paper: `papers/maths/M8/paper/M8.md`. Concept DOI: 10.5281/zenodo.25017122 (https://doi.org/10.5281/zenodo.25017122). Also on aiXiv 2612.03507 (https://aixiv.online/abs/2612.03507); Hexagon hexagon:2612.01176 (https://hexagonmath.org/abs/2612.01176); alphaXiv (https://www.alphaxiv.org/abs/2612.realizable-set-einstein-volume-dewitt-cone).

Let $(\Sigma, g)$ be a closed orientable Riemannian three-manifold with negative Einstein endomorphism $\mathbb M = -G$, nondegenerate domain $\mathcal U = \{\det\mathbb M > 0\} = \mathcal U_+ \cup \mathcal U_-$ (with convex branch $\mathcal U_+ = \{\mathbb M > 0\}$ and indefinite branch $\mathcal U_-$), algebraic Gauss solution $\tilde K(g) = \sqrt{\det\mathbb M}\,\mathbb M^{-1}$, realizability operator $F(g) = \mathrm{Cod}_g(\tilde K(g))$, dual tensor $Y_{dc}(g) = \tfrac12\epsilon_d{}^{ab}F_{abc}(g)$, and Einstein volume $J(g) = \int_\Sigma\sqrt{\det(-G_{ab})}\,d^3x$. We establish six groups of results.

- **Banach chart and local $H^2$-stability near the round sphere.** On $\mathcal U$, the dual tensor $Y(g)$ satisfies three exact nonlinear identities: $\mathrm{tr}_g Y = 0$, $(\tilde K Y)^{\rm anti} = 0$, and $\mathrm{div}_{g,1} Y = 0$. A contraction bootstrap shows that near the round metric $\gamma$ on $S^3$, vanishing of the $TT(\gamma)$-projection $\Pi_{TT}^\gamma(Y^{\rm sym}) = 0$ is equivalent to $F(g) = 0$. Inverting Branson's third-order conformal intertwiner $2DY_\gamma|_{TT}$ yields, for every $k \ge 3$ and $\alpha \in (0, 1)$, a smooth Banach-submanifold chart for $\mathcal Z = \{g \in \mathcal U^{k,\alpha} : F(g) = 0\}$ near $\gamma$ whose transverse intersection with the $O(4)$-invariant divergence-free slice is modelled on $C^{k,\alpha}(S^3) \cap \mathcal H_1^\perp$ (resolving [MA, Open Problem 1] together with Ebin's slice theorem). Because $J$ is a second-order Lagrangian matching the $H^2$-coercivity of $-J''_\gamma$ on $TT$ without norm mismatch, Taylor expansion gives $J(g) \le 2\pi^2 - c\|w - \Psi(v)\|_{H^2(\gamma)}^2$ on a $C^{k,\alpha}$-neighbourhood of $\gamma$, with equality iff $g$ is realizable (resolving [MB, Open Problem 2] locally at $\gamma$).
- **Exact kernel, $H^2$-coercivity, and local $J \le 2\pi^2$ near every convex realizable metric.** For every $g \in \mathcal U$ on a closed orientable three-manifold, $J'_g(h) = -\tfrac14\int_\Sigma\mathrm{tr}_g((\mathrm{curl}_g h)\,Y(g))\,dV_g$, and at any realizable $g_0 \in \mathcal U$, $J''_{g_0}(h_1, h_2) = -\tfrac14\int_\Sigma\mathrm{tr}_{g_0}((\mathrm{curl}_{g_0} h_1)\,DY_{g_0}(h_2))\,dV_{g_0}$. The fourth-order principal symbol $\sigma_4(J''_{g_0})(\xi)$ is negative semi-definite with kernel $\ker\sigma(F)(\xi)$ on $\mathcal U_+$, and, on $\mathcal U_-$, hyperbolic of signature $(1, 1)$ on the transverse plane for every covector with $\xi^{\mathsf T}\mathbb M\xi < 0$ (Proposition 3.1(2); so indefinite realizations are infinite-index saddle points). At every smooth closed strictly convex realizable $g_0 \in \mathcal U_+$, rewriting the kernel equation on the Gauss-map sphere $(S^3, III)$ and applying an Alexandrov–Reilly integral identity proves $\ker J''_{g_0} = \ker DF_{g_0} = \{\mathcal L_X g_0 - 2\varphi K\}$. A smooth block-diagonal fourth-order elliptic homotopy along the convex cone of [MB, Theorem 7.1] then proves strict coercivity $J''_{g_0}(h, h) \le -c(g_0)\|h\|_{H^2(g_0)}^2$ on the $K$-adapted slice $\mathcal S(g_0) = \{\mathrm{div}_{g_0} h = 0,\ \langle h, K\rangle_{g_0} = 0\}$. Combined with a contraction bootstrap on $\Pi_{g_0}(\nabla J(g)) = 0$, this yields a smooth Banach-submanifold chart for $\mathcal Z$ ($k \ge 4$) and the quantitative bound $J(g) \le 2\pi^2 - c(g_0)\|w - \Psi(v)\|_{H^2(g_0)}^2$ near every smooth convex realizable metric.
- **Global criticality converse on $\mathcal U_+$.** For every metric $g \in \mathcal U_+$ (realizable or not) and every $\varphi \in C^\infty(\Sigma)$, symmetry of $\tilde K Y$ annihilates $\nabla\varphi$ in $\mathrm{curl}_g(\varphi\tilde K)$, yielding the exact normal-variation identity
  $$J'_g(\varphi\tilde K(g)) = -\tfrac14\int_\Sigma\varphi\,\mathrm{tr}_g(Y(g)^2)\,dV_g = -\tfrac14\int_\Sigma\varphi\,\big|\tilde K(g)^{1/2}Y(g)\tilde K(g)^{-1/2}\big|_g^2\,dV_g.$$
  Consequently, a metric $g \in \mathcal U_+$ is a critical point of $J$ if and only if $F(g) = 0$ (providing the global converse to [MB, Theorem 5.19] on the convex branch).
- **Coercive Douglis–Nirenberg estimates on both branches ([MA, Open Problem 4]).** On the $K$-adapted slice $S_\xi = \{h\xi = 0,\ \langle h, K\rangle = 0\}$, the third-order symbol $\sigma(\xi)$ of $F$ satisfies an exact four-term sum-of-squares identity that stays strictly positive everywhere on $\mathcal U_+ \cup \mathcal U_-$, including past the TT-characteristic wall and on the $\mathbb M$-null cone. The augmented operator $\mathcal P_{g_0}(h) = (DF_{g_0}(h),\, \mathrm{div}_{g_0} h,\, \langle h, \tilde K\rangle_{g_0})$ of Douglis–Nirenberg weights $(3, 1, 0)$ therefore has full column rank $6$ and satisfies uniform interior and closed-manifold Agmon–Douglis–Nirenberg estimates in $H^s$ and $C^{k,\alpha}$ across both branches.
- **Power-weighted cross-curvature flows, the degenerate parabolic threshold $\alpha = \tfrac12$, and Yang–Mills equivalence.** Along the one-parameter family $\partial_t g = -(\det\mathbb M)^\alpha\,\mathbb M^{-1}$ on $\mathcal U_+$, the tangential second-order Fourier symbol has exact eigenvalues $\lambda_1 = \lambda_2 = -\tfrac12(\det\mathbb M)^{\alpha-1}(\xi^{\mathsf T}\mathbb M\xi)$ on the plane spanned by $\mathrm{diag}(a, -b)$ and the off-diagonal tensor, in a frame where $K_\perp = \mathrm{diag}(a, b)$ (this plane is the $K$-adapted slice $S_\xi$ only where $a = b$), and $\lambda_3 = -(\alpha - \tfrac12)(\det\mathbb M)^{\alpha-1}(\xi^{\mathsf T}\mathbb M\xi)$ on $K_\perp$. At $\alpha = 1$ (Chow and Hamilton's positive-curvature cross-curvature flow, strictly parabolic modulo diffeomorphisms by Buckland 2006), all three eigenvalues coalesce; on convex realizable metrics it is induced by inward Gauss curvature flow. At $\alpha = \tfrac12$, the flow $\partial_t g = -\tilde K(g)$ sits at the exact boundary of parabolicity: negative definite on $S_\xi$ and neutral ($\lambda_3 = 0$) on the non-gauge linearised-immersion direction $K_\perp$, hence degenerate parabolic on $\mathcal U_+$ (on realizable metrics it is the inward parallel-hypersurface evolution at normal speed $\tfrac12$, preserving $C^k$ without smoothing; short-time existence off $\mathcal Z$ is open). For every $\alpha \in \mathbb R$, the normal-variation identity implies $\frac{d}{dt}J(g) = \tfrac14\int_\Sigma(\det\mathbb M)^{\alpha-1/2}|\tilde K^{1/2}Y\tilde K^{-1/2}|_g^2\,dV_g \ge 0$ (equality iff $F(g) = 0$), and at $\alpha = \tfrac12$ this dissipation rate is sharply sandwiched by the chiral Yang–Mills energy $\mathcal E(g) = \int_\Sigma|F(g)|_g^2\,dV_g$ via the pointwise condition number $\kappa_{\rm cond}$ of $\tilde K$.
- **The DeWitt supermetric and causal cones of normal deformations.** In the Lorentzian DeWitt supermetric $G_{\rm DW}(h, k) = \mathrm{tr}_g(hk) - (\mathrm{tr}_g h)(\mathrm{tr}_g k)$ on $\mathrm{Met}(\Sigma)$, Gauss's trace identity $R_g = 2\sigma_2(K)$ yields $G_{\rm DW}(K, K) = -R_g$ and $\mathcal G_{\rm DW}(2\varphi K, 2\varphi K) = -4\int_\Sigma \varphi^2 R_g\,dV_g$ on all of $\mathcal U$. Normal deformations of convex hypersurfaces lie strictly inside the timelike DeWitt cone, while along the non-convex radial graphs $r(\chi) = 1 + \varepsilon\cos 2\chi$ of [MB, Example 6.2] the equator crosses a sharp three-threshold ladder: convexity fails at $\varepsilon = \tfrac15$, the DeWitt null cone is crossed transversely at $\varepsilon = \tfrac{3}{11}$, and $2$-convexity fails at $\varepsilon = \tfrac13$.

Every computational identity is checked by a script; Appendix V indexes the proofs and the checks.

## M9: Three-manifolds as hypersurfaces of four-dimensional space forms: the shifted Einstein adjugate, unimodular Lie groups, and the eight Thurston geometries

Folder: `papers/maths/M9/`. Paper: `papers/maths/M9/paper/M9.md`. Concept DOI: 10.5281/zenodo.25017124 (https://doi.org/10.5281/zenodo.25017124). Also on aiXiv 2612.03508 (https://aixiv.online/abs/2612.03508); Hexagon hexagon:2612.01177 (https://hexagonmath.org/abs/2612.01177); alphaXiv (https://www.alphaxiv.org/abs/2612.shifted-einstein-adjugate-thurston-geometries).

Let $(\Sigma, g)$ be a Riemannian three-manifold with negative Einstein endomorphism $\mathbb M = -G$. For a hypersurface
of a four-dimensional space form $M^4(\kappa)$ of constant sectional curvature $\kappa \in \mathbb R$, the Gauss equation
contracts without loss to $\mathrm{adj}\,K = \mathbb M_\kappa := \mathbb M - \kappa\,\mathrm{Id}$. On the shifted
nondegenerate domain $\mathcal U_\kappa := \{\det\mathbb M_\kappa > 0\}$, the algebraic solution
$\tilde K_\kappa = \sqrt{\det\mathbb M_\kappa}\,\mathbb M_\kappa^{-1}$ reduces realizability to one third-order
equation, $F_\kappa(g) := \mathrm{Cod}_g(\tilde K_\kappa) = 0$. We extend the intrinsic machinery of [MA] and [MB] to
all $\kappa \in \mathbb R$ and settle the homogeneous classification across unimodular Lie groups and the eight Thurston
geometries.

- **The shifted operator and Einstein volume.** The dual Codazzi tensor $Y_\kappa = {\star}\mathrm{Cod}_g(\tilde K_\kappa)$
  satisfies $\mathrm{tr}_g Y_\kappa = 0$, $(\tilde K_\kappa Y_\kappa)^{\rm anti} = 0$ and $\mathrm{div}_{g,1} Y_\kappa = 0$
  identically for every $\kappa \in \mathbb R$. Unlike the Euclidean Einstein volume $J = J_0$, the shifted functional
  $J_\kappa(g) = \int_\Sigma\sqrt{\det\mathbb M_\kappa}\,dV_g$ acquires an explicit curvature term in its first variation:
  $J'_\kappa(g)[h] = -\tfrac14\int_\Sigma\mathrm{tr}_g((\mathrm{curl}_g h)\,Y_\kappa)\,dV_g - \tfrac{\kappa}{4}\int_\Sigma\langle T_1(\tilde K_\kappa), h\rangle_g\,dV_g$.
  Along normal deformations $h = \varphi\tilde K_\kappa$ on the definite branch $\mathcal U_\kappa^+ = \{\mathbb M_\kappa > 0\}$,
  $J'_\kappa(g)[\varphi\tilde K_\kappa] = -\tfrac14\int_\Sigma\varphi\,\mathrm{tr}_g(Y_\kappa^2)\,dV_g - \tfrac{\kappa}{4}\int_\Sigma\varphi(R_g - 6\kappa)\,dV_g$,
  where $\mathrm{tr}_g(Y_\kappa^2) = \lvert\tilde K_\kappa^{1/2}Y_\kappa\tilde K_\kappa^{-1/2}\rvert_g^2 \ge 0$. Thus
  $J_\kappa$ has no critical points in $\mathcal U_\kappa^+$ when $\kappa > 0$, and realizable metrics are never stationary
  for $J_\kappa$ when $\kappa \neq 0$; the topological invariant is instead Chern's four-dimensional Chern–Gauss–Bonnet
  identity $2\pi^2\chi(\Omega) = \tfrac32\kappa^2\mathrm{Vol}_{M^4(\kappa)}(\Omega) + \int_\Sigma(\det K + \tfrac{\kappa}{2}\mathrm{tr}_g K)\,dV_g$.
- **Left-invariant metrics on $SU(2)$ and Cartan's family.** Allowing arbitrary degenerate and position-dependent shape
  operators, a left-invariant metric on $SU(2)$ with Milnor constants $\lambda = (\lambda_1, \lambda_2, \lambda_3)$ admits a
  local isometric immersion into $M^4(\kappa)$ iff either $\lambda_1 = \lambda_2 = \lambda_3 = \lambda$ with
  $\kappa \le \lambda^2/4$ (round spheres), or its Heron invariant $H(\lambda) = -2R_g$ vanishes:
  $\lambda = (p^2, q^2, (p+q)^2)$ at the unique positive ambient curvature $\kappa = 3p^2q^2(p+q)^2/(p^2 + pq + q^2) > 0$.
  The $H = 0$ locus, excluded in $E^4$ only by $\det\mathbb M < 0$, lifts across the shifted gate to become Cartan's
  scalar-flat $q = 3$ isoparametric family, realized globally by adjoint $SO(3)$-orbits in $S^4(\kappa)$ whose collinear
  axis identity $a_1 + a_3 = a_2$ geometrically enforces $H(\lambda) = 0$. Their Chern–Simons invariant is
  $-20$ along the whole family. Among Berger spheres $\lambda = (2/r, 2/r, 2r)$, only $r = 1$ ($\kappa \le 1$) and $r = 2$
  ($\kappa = 4$, Cartan's minimal hypersurface) immerse in any $M^4(\kappa)$.
- **All six unimodular three-dimensional Lie groups.** Combining the Heron obstruction on $\det\mathbb M_\kappa > 0$ with
  the universal eigenvalue-difference factorization $m_i - m_j = -(\lambda_i - \lambda_j)(\lambda_i + \lambda_j - \lambda_k)$
  and full position-dependent Codazzi analysis on every rank-one shift classifies every left-invariant metric on
  $\mathbb R^3$, $SU(2)$, $\widetilde E(2)$, $E(1,1)$, $\mathrm{Nil}$ and $\widetilde{SL}_2(\mathbb R)$ in every
  $M^4(\kappa)$. Exactly four families occur: flat metrics ($\kappa \le 0$), round $S^3$ ($\kappa \le \lambda^2/4$),
  Cartan's $q = 3$ family ($\kappa > 0$), and standard $\mathrm{Sol}$ ($\kappa = -a^2 < 0$). Neither $\mathrm{Nil}$ nor
  $\widetilde{SL}_2(\mathbb R)$ (isotropic or anisotropic), nor any non-flat $\widetilde E(2)$, nor any anisotropic
  $E(1,1)$ immerses locally in any $M^4(\kappa)$. Left-invariant metrics are curvature homogeneous, so the list is also
  contained in Bryant, Florit and Ziller's classification (2025) with Cartan's; the proof here is independent and
  elementary.
- **The eight Thurston geometries and $\mathrm{Sol} \hookrightarrow H^4(-1)$.** We give the complete realization atlas for
  all eight Thurston geometries and their compact quotients across $S^4(\kappa)$, $E^4$ and $H^4(\kappa)$. Unlike in $E^4$,
  $H^2(-c)\times\mathbb R$ immerses completely in $H^4(\kappa)$ for every $\kappa < -c$, onto an equidistant tube (the
  immersion is periodic along the line, so its image is an embedded $H^2\times S^1$), and
  $\mathrm{Sol}$ admits an explicit five-component complete rank-two immersion $X : \mathrm{Sol} \to H^4(-1) \subset \mathbb R^{4,1}$
  with shape operator $K_{\sqrt2} = \mathrm{diag}(\sqrt2\,e^{-z}, \sqrt2\,e^z, 0)$. We prove directly from Gauss–Codazzi
  that $X(\mathrm{Sol})$ is rigid and unique up to ambient isometry, intrinsically homogeneous yet only two-dimensionally
  extrinsically symmetric because $\lvert\mathrm{tr}\,K\rvert = 2\sqrt2\cosh z$ has a unique minimum at $z = 0$; hence no
  compact quotient of $\mathrm{Sol}$ immerses in any $M^4(\kappa)$. An explicit isometry in $O^+(4,1)$ identifies $X$ with
  the universal cover of Bryant, Florit and Ziller's (2025) complete example $f_{-1}$, whose induced metric is therefore
  Sol's: Ricci eigenvalues $\{0, 0, -2\}$ and nonzero principal curvatures $\sqrt2\,e^{\pm t}$.

Every displayed result is reproduced by a script; Appendix V indexes them.

## M10: Degenerate and folded realizations in Euclidean four-space: nonnegative scalar curvature and 2-convexity, the chiral spinor Weitzenböck identity, 1-jet fold-seam recovery, and the $A_{2m-1}$ fold-birth hierarchy

Folder: `papers/maths/M10/`. Paper: `papers/maths/M10/paper/M10.md`. Concept DOI: 10.5281/zenodo.25017126 (https://doi.org/10.5281/zenodo.25017126). Also on aiXiv 2612.03509 (https://aixiv.online/abs/2612.03509); Hexagon hexagon:2612.01178 (https://hexagonmath.org/abs/2612.01178); alphaXiv (https://www.alphaxiv.org/abs/2612.folded-realizations-four-space-fold-seams).

Let $(\Sigma^3, g)$ be an oriented Riemannian three-manifold in the non-degenerate open set $\mathcal U(\Sigma) = \{g : \det(-G_g) > 0\}$, which splits into the definite convex cone $\mathcal U_+$ (signature $(+,+,+)$ for $\mathbb M = -g^{-1}G_g$) and the indefinite branch $\mathcal U_-$ (signature $(+,-,-)$), separated by the degenerate hypersurface $\{\det\mathbb M = 0\}$. While companion paper [M8] develops the local Banach chart and variational stability on $\mathcal U_+$ and constructs the uniformly elliptic $K$-adapted slice on $\mathcal U_+ \cup \mathcal U_-$, this paper investigates the geometry *across* and *beyond* the convex cone: nonnegative scalar curvature on $\mathcal U_-$, chiral spinors on arbitrary metrics in $\mathcal U$, smooth fold seams where $\det\mathbb M$ vanishes, and the singularity theory of fold birth exiting $\mathcal U_+$.

We establish four main theorems. First, we prove that every metric $g \in \mathcal U$ with nonnegative scalar curvature $R_g \ge 0$ (on either branch $\mathcal U_+$ or $\mathcal U_-$, realizable or not, compact or complete, including every scalar-flat $R_g = 0$ metric) has strictly definite first Newton tensor $T_1 = (\operatorname{tr} K)g - K$, making it strictly **$2$-convex** (for one orientation) and everywhere **$TT$-elliptic** for the realizability operator $F(g) = \operatorname{Cod}_g(\tilde K(g))$: by the Gauss identity $R_g = 2\sigma_2(\tilde K)$ this is the Gårding-cone property of $\sigma_2$ (Gårding 1959; Caffarelli, Nirenberg and Spruck 1985) applied to $\tilde K$, holding pointwise and intrinsically on $\mathcal U$. We identify the exact weaker boundary $c < \min(a, b)$ separating the $TT$-elliptic region from the characteristic wall on $\mathcal U_-$, verify automatic $T_1$-definiteness on spherically symmetric $R \ge 0$ families (funnels included), and evaluate the total absolute curvature of the complete two-ended scalar-flat Flamm paraboloid as $J(\mathrm{Flamm}_{\rm complete}) = 2\pi^2$, independent of its mass parameter $m > 0$.

Second, on any spin Riemannian three-manifold $(\Sigma^3, g)$ in $\mathcal U$ (without assuming realizability), we prove the exact off-shell chiral spinor Weitzenböck identity
$$(D^\pm)^2\psi - (\nabla^\pm)^*\nabla^\pm\psi \;=\; \pm\frac{1}{2}\big(d(\operatorname{tr}\tilde K) - \operatorname{div}\tilde K\big)\cdot\psi \;\pm\; \sum_{i=1}^{3}\big(T_1(\tilde K)\,e_i\big)\cdot\nabla^\pm_{e_i}\psi,$$
in which the scalar curvature $R$ cancels identically by Gauss, the $0$-th-order Clifford term isolates the exact contracted Codazzi obstruction $(\operatorname{Cod}\tilde K)_{ba}{}^a$ (vanishing whenever $F(g) = 0$), and the first-order coupling is governed by the identical Newton tensor $T_1(\tilde K)$ that controls $TT$-ellipticity.

Third, across a generic fold surface $\Sigma_{\rm deg} = \{\kappa_1 = 0,\ \kappa_2, \kappa_3 > 0,\ d\kappa_1 \neq 0\}$ separating $\mathcal U_+$ from $\mathcal U_-$, we prove that the canonical restriction $(\nabla_{\partial_s}\mathbb M)|_{E_0}$ to $E_0 = \ker\mathbb M|_{\Sigma_{\rm deg}}$ is frame-independent (even at umbilic seam points $\kappa_2 = \kappa_3$), that $\det\mathbb M$ vanishes to exact order $2$ with rank-$1$ Hessian, and that the intrinsic $1$-jet of $\mathbb M$ uniquely recovers $(\kappa_2, \kappa_3, \partial_s\kappa_1)$ without $0/0$ indeterminacy; we illustrate this on the smooth embedded $S^2\times S^1$ circle tube in $E^4$, recovering its $1$-jet along the fold torus $\Sigma_{\rm deg} \cong T^2$ and proving that $J(S^2\times S^1) = 4\pi^2$ saturates the Chern–Lashof tight bound independently of the tube radii $(R, r)$.

Fourth, settling the genericity question of Open Problem 4 of companion [MB], we prove via exact Codazzi-constrained jet counting ($10$ independent equations in $4$ variables, codimension $6$) and Thom transversality that the Morse-nondegenerate simple isolated crossing of [MB, Proposition 6.6] — with relative excess $J - 2\pi^2 \sim C\,\delta^{5/2}$ — is generic (codimension $1$) in smooth $1$-parameter families exiting $\mathcal U_+$, and, for a family that exits $\mathcal U_+$ at a single onset point through a corank-one $A_{2m-1}$ onset with transverse crossing ($m \ge 1$), we derive the exact asymptotic excess law (with several isolated onset points, the excess is the sum of their local contributions):
$$J - 2\pi^2 \;=\; \frac{32\pi\,m^2}{(2m + 1)(4m + 1)}\,\frac{\kappa_2(p)\kappa_3(p)\,a^{2 + \frac{1}{2m}}}{c_{\rm eff}^{\frac{1}{2m}}\sqrt{\lambda_2\lambda_3}}\,\delta^{2 + \frac{1}{2m}} + o\!\big(\delta^{2 + \frac{1}{2m}}\big),$$
recovering $\delta^{5/2}$ ($m = 1$), the quartic pitchfork $\delta^{9/4}$ ($m = 2$), sextic $\delta^{13/6}$ ($m = 3$), and approaching the circle-seam exponent $\delta^2$ as $m \to \infty$.

## R1: Szekeres's dipole function is a Doppler factor: the shells of a quasi-spherical Szekeres slice as observers in velocity space

Folder: `papers/physics/R1/`. Paper: `papers/physics/R1/paper/R1.md`. Concept DOI: 10.5281/zenodo.24322815 (https://doi.org/10.5281/zenodo.24322815). Also on aiXiv 2611.01895 (https://aixiv.online/abs/2611.01895); Hexagon hexagon:2611.01407 (https://hexagonmath.org/abs/2611.01407); alphaXiv (https://www.alphaxiv.org/abs/2612.szekeres-dipole-doppler-factor).

In the quasi-spherical Szekeres models each shell of a constant-time slice carries Möbius data $(P, Q, S)$, and the
function $E = [(p - P)^2 + (q - Q)^2 + S^2]/2S$ sets both its angular metric and the dipole that displaces it from its
neighbours. We show that $E$ is a Doppler factor. Each shell is an observer, a unit timelike vector of an auxiliary
Minkowski space, and the labels $(p, q)$ are the stereographic coordinates of a fixed reference sky. Then $E$ divided by
its value for the reference observer is the factor $\gamma(1 - \mathbf v\cdot\hat k)$ by which the shell's observer sees a
light ray travelling along $\hat k$ shifted in frequency. Szekeres's direction cosines are the aberrated position of that
ray on the observer's sky, and the shell's angular metric is the observer's own celestial sphere. The dipole
$E'/E = -\vec W\cdot\hat n$ is the Doppler dipole of the infinitesimal boost from one shell to the next, whose
rapidity per unit $r$ is $\lvert\vec W\rvert$. In these terms the slice is free of shell crossings exactly when the
shells' relative rapidity per e-fold of areal radius is less than one, and the relabelling freedom of the Szekeres
functions is a change of reference observer.

## R2: Clocks inside a star: the tilt of the Flamm embedding times the focusing of radial light

Folder: `papers/physics/R2/`. Paper: `papers/physics/R2/paper/R2.md`. Concept DOI: 10.5281/zenodo.24322811 (https://doi.org/10.5281/zenodo.24322811). Also on aiXiv 2611.01891 (https://aixiv.online/abs/2611.01891); Hexagon hexagon:2612.00015 (https://hexagonmath.org/abs/2612.00015); alphaXiv (https://www.alphaxiv.org/abs/2612.flamm-embedding-stellar-clocks).

In a static, spherically symmetric star the rate of a clock at radius $r$ is the lapse $N(r)$. Writing $N$ as
$\sqrt{1 - 2Gm(r)/r}$ times a redshift factor is standard; we show that each of the two factors can be read from a
picture. The first is the tilt of Flamm's embedding of
the spatial slice: the cosine of the angle between the embedded slice's normal and the axis of the embedding,
$\sqrt{1 - 2Gm(r)/r}$. It depends only on the mass inside $r$. The second is the focusing of radial light between
$r$ and the surface, $F = \exp\big(-4\pi G\int_r^R r'g_{rr}(\rho + p_r)\,dr'\big)$, which is the null–null component of
Einstein's equation integrated along a radial ray. The tilt alone is the lapse where $\rho + p_r = 0$ throughout, as
in the Schwarzschild, Reissner–Nordström, de Sitter and Kottler solutions; where it vanishes only locally, as inside a
hollow shell, the two differ by a constant factor. Inside ordinary matter clocks run slower
than the tilt says, and at the centre of any regular star the whole redshift is focusing. At Newtonian order the tilt
is the potential of the inner mass and the focusing is that of the outer shells, which put no slope in the embedding
but still slow the clocks. The embedding's departure from a round sphere is the tidal field. For the uniform star
everything is in closed form, and Buchdahl's bound $2GM/R < 8/9$ is the condition that its optical geometry, a space
of constant curvature $(9\cos^2\chi_R - 1)/4\mathcal A^2$, be positively curved. Tolman's solution VII, also in closed
form, is worked as a non-uniform example.

## R3: Free fall around a slowly rotating star: the meridional drift at second order measures the departure from Kerr, and the frame-dragging weight is the inverse focusing of radial light

Folder: `papers/physics/R3/`. Paper: `papers/physics/R3/paper/R3.md`. Concept DOI: 10.5281/zenodo.24322819 (https://doi.org/10.5281/zenodo.24322819). Also on aiXiv 2611.01897 (https://aixiv.online/abs/2611.01897); Hexagon hexagon:2611.01412 (https://hexagonmath.org/abs/2611.01412); alphaXiv (https://www.alphaxiv.org/abs/2612.rotating-star-meridional-drift-kerr).

Take dust falling freely from rest at infinity with zero angular momentum and zero asymptotic covariant meridional
momentum around a rotating body. We ask when its congruence acquires a meridional component, $u_\theta \ne 0$, at second
order in the angular momentum $J$. The component is taken in one chart: Boyer–Lindquist coordinates for Kerr's part and
Regge–Wheeler gauge for the quadrupole.
- **Kerr.** It never does, at any order: with energy $E = 1$ and $L = 0$ the Hamilton–Jacobi equation separates with
  a $\theta$-free radial part, and Carter's constant is zero. The proper-time slice is known exactly: a sum of three
  squares, smooth through the horizon, with the volume element of flat oblate spheroidal coordinates and scalar curvature
  $R = -4Ma^2r\,P_2(\cos\theta)/(r^2 + a^2\cos^2\theta)^3$ at every spin. It is not conformally flat, so it carries
  genuine tensor content, with no drift.
- **The truncated metric.** The usual slow-rotation metric, Schwarzschild plus the frame-dragging term
  $-4J\sin^2\theta\,dt\,d\phi/r$, does produce an $O(J^2)$ drift. That drift is spurious: that metric is not Kerr's at
  $O(J^2)$, and restoring Kerr's diagonal $O(a^2)$ terms cancels it.
- **A slowly rotating star.** Its exterior to $O(J^2)$ is Hartle and Thorne's: Kerr's, plus a static quadrupole
  perturbation of amplitude $c = -\tfrac54(Q - Q_{\rm Kerr})/M^3$, where $Q$ is the mass quadrupole and
  $Q_{\rm Kerr} = -J^2/M$. In that chart the drift is $u_\theta = \tfrac32c\,w(r)\sin2\theta$, with $w' = -A(2 - f)/2f\sqrt{1 - f}$ and
  $A = Q_2^2(r/M - 1)$. It vanishes identically exactly when the exterior is Kerr's. Far out it is the Newtonian quadrupole's tangential pull on infalling
  dust with the same radial profile $A$, times $(1 + 2M/r)/(1 - 2M/r)$.

So free fall around a star measures the star's no-hair deficit. Inside the star, Hartle's frame-dragging equation has
weight $j = e^{-(\nu + \lambda)/2}$, and we show $j = 1/F$, where $F$ is the focusing of radial light by $\rho + p$ that
slows static clocks. The momentum $(\rho + p)(\Omega - \omega)$ that drags frames is weighted by the same factor that
slows the clocks.

## G1: Thermodynamics of a convex hypersurface in flat four-space: Steiner's chain as a first law, and Smarr's relation as the Alexandrov–Fenchel equality

Folder: `papers/physics/G1/`. Paper: `papers/physics/G1/paper/G1.md`. Concept DOI: 10.5281/zenodo.24322813 (https://doi.org/10.5281/zenodo.24322813). Also on aiXiv 2611.01894 (https://aixiv.online/abs/2611.01894); Hexagon hexagon:2611.01398 (https://hexagonmath.org/abs/2611.01398); alphaXiv (https://www.alphaxiv.org/abs/2612.convex-hypersurface-thermodynamics-steiner-smarr).

A closed convex hypersurface $\Sigma$ in $\mathbb R^4$ has four curvature integrals $W_k = \int_\Sigma\sigma_k\,dV$,
$k = 0, \ldots, 3$, the coefficients of Steiner's polynomial. We show that one such hypersurface carries both a
gravitational action and a thermodynamics, and that the two are the same four numbers. The even integrals are
intrinsic: $W_0$ is the volume of the induced metric and $W_2 = \tfrac12\int R\,dV$ its Einstein–Hilbert action. The odd
ones are boundary terms of the enclosed flat region: $W_1$ is the Gibbons–Hawking–York term and
$W_3 = \tfrac14\int_\Sigma\mathcal Q\,dV = 2\pi^2\chi(\Omega)$ is a quarter of Myers's Gauss–Bonnet boundary term, whose density in a
flat ambient we show is exactly $\mathcal Q = 4\sigma_3$, with $\chi(\Omega) = 1$ the Euler characteristic of the enclosed body. Take
$S = W_1/4G$ and $E = W_2/4\pi G$, and let the hypersurface move along its normal. Steiner's chain
$dW_k/d\delta = (k+1)W_{k+1}$ is then a first law whose temperature is $T = 3W_3/2\pi W_2 = 1/2\pi\bar h$, with $\bar h$
the mean of the support function. So $\beta = 2\pi\bar h$ is the Euclidean period with the sphere's radius replaced
by half the mean width, and $\beta$ grows by exactly $2\pi\delta$. On a round sphere of radius $a$, $T = 1/2\pi a$ is the
curvature of the hypersurface over $2\pi$, much as the surface gravity of a static metric is the vertex curvature of
its spatial slice's embedding in flat four-space. The product $ET = 3\chi/4G$ is topological. Smarr's four-dimensional
relation $E = 2TS$ holds if and only if $\Sigma$ is a round sphere: its defect is the Alexandrov–Fenchel deficit,
$E - 2TS = (W_2^2 - 3W_1W_3)/4\pi GW_2$. The same inequality bounds the entropy at fixed energy, $S \le \tfrac23GE^2$, a
four-dimensional analogue of Gibbons's reading of Minkowski's inequality as a Penrose inequality, and the quantity
$E^2 - 3S/2G$ is conserved along the flow. Off the round sphere, $T$ and $E$ are spectral invariants: both are fixed by
the $s = \tfrac12$ residue of the Laplacian's zeta function, the residue that the four-dimensional conformal coupling
removes.

## S1: The round three-sphere in flat four-space: one operator fixes its Jacobi operator, Branson's conformal powers, the trace of the ambient free field and the Fisher metric of its conformal family

Folder: `papers/physics/S1/`. Paper: `papers/physics/S1/paper/S1.md`. Concept DOI: 10.5281/zenodo.24322817 (https://doi.org/10.5281/zenodo.24322817). Also on aiXiv 2611.01896 (https://aixiv.online/abs/2611.01896); Hexagon hexagon:2611.01397 (https://hexagonmath.org/abs/2611.01397); alphaXiv (https://www.alphaxiv.org/abs/2612.round-sphere-conformal-operators-fisher-metric).

On the unit three-sphere $S^3 \subset \mathbb R^4$ let $B = \sqrt{-\Delta + 1}$, with eigenvalue $\ell + 1$ on harmonics
of degree $\ell$. We show that $B$ is set by the sphere's position in flat four-space, and that it then fixes several
objects usually studied apart. $B$ is the half-sum of the sphere's interior and exterior Dirichlet-to-Neumann maps for
the flat Laplacian of $\mathbb R^4$. The ambient Green functions of $\Delta$ and $\Delta^2$, $1/4\pi^2|x - y|^2$ and
$-\tfrac1{8\pi^2}\ln|x - y|$, restrict to the sphere as $(2P_1)^{-1}$ and, on nonconstant modes, $(4P_3)^{-1}$, where $P_1 = B$ and
$P_3 = B(B^2 - 1)$ are Branson's conformally covariant operators. So the trace of the ambient free field has precision
$2B$. Three second variations at the round sphere are functions of $B$: the Jacobi operator of the embedding,
$B^2 - 4$; the sharp Sobolev problem for $P_1$, $P_1 - 2$; and the critical Liouville problem for $P_3$,
$P_3 - 6 = (B - 2)(B^2 + 2B + 3)$. All three vanish on degree one and nowhere else. Degree one is the normal component
of a translation of the sphere in $\mathbb R^4$, and also the first-order conformal factor of a Möbius map: the shared
kernel is the embedding's own translations. The conformal family of densities $u_b^3$ has Fisher metric $\tfrac94$
times the hyperbolic metric, equal at its centre to $\tfrac92\int\partial u\,P_1\,\partial u$. On $S^d$ the constant
is $d^2/(d + 1)$.

## S2: What two round spheres share: the free field of flat four-space gives half a thermal partition function, whose three terms are Stefan–Boltzmann, the entropy of one sphere and the Casimir energy

Folder: `papers/physics/S2/`. Paper: `papers/physics/S2/paper/S2.md`. Concept DOI: 10.5281/zenodo.24322823 (https://doi.org/10.5281/zenodo.24322823). Also on aiXiv 2611.01898 (https://aixiv.online/abs/2611.01898); Hexagon hexagon:2611.01401 (https://hexagonmath.org/abs/2611.01401); alphaXiv (https://www.alphaxiv.org/abs/2612.sphere-mutual-information-thermal-partition).

Take the Euclidean free massless scalar on $\mathbb R^4$ and two nested round three-spheres — geometrically a nested
pair in $\mathbb R^4$, and physically two positions of one advancing hypersurface (leaf) in its history. We compute the
mutual information between the field's values at the two positions. It depends only on their inversive distance $\tau$,
with $\cosh\tau = (a^2 + b^2 - d^2)/2ab$: the canonical correlations are $e^{-n\tau}$ with multiplicity $n^2$, and
$$I(\tau) = -\tfrac12\sum_{n\ge1}n^2\ln\big(1 - e^{-2n\tau}\big).$$
Concentric placement shares the least. This is exactly half the logarithm of the thermal partition function of the
conformally coupled scalar on $S^1_\beta\times S^3$ at $\beta = 2\tau$, less its Casimir term. Two positions of the
leaf in flat space, with no time and no heat bath, therefore carry a thermal partition function. Its small-$\tau$
expansion stops after three terms, $\pi^4/720\tau^3 - \zeta(3)/8\pi^2 + \tau/240$, plus a remainder of order
$\tau^{-2}e^{-2\pi^2/\tau}$, which we give in closed form. The three terms are the Stefan–Boltzmann term; the
zeta-regularised entropy of the field on a single sphere, $\tfrac12\zeta'(-2)$, which is independent of normalisation;
and the Casimir energy $\tfrac12\zeta(-3)$. Equivalently, $I(u) - u/240$ is the sum of one-sphere free energies over the
harmonics $\nu_k = \pi k/u$ of the doubled gap, with the Stefan–Boltzmann term as the summed volume rung and each
divisor coefficient $\sigma_3(m)$ in the remainder collecting harmonic $k$ times great-circle winding $w$ with $kw = m$
at weight $k^3$. The slope is an Eisenstein series, $I' = (1 - E_4)/240$. Its weight-four transformation pairs near and
far separations, $\tau \leftrightarrow \pi^2/\tau$, and integrated twice it is Ramanujan's formula for $\zeta(3)$.

## S4: One logarithm in flat four-space: the biharmonic propagator on a round three-sphere is a log-correlated field, Dyson's circular ensemble, free fermions, Voiculescu's free entropy and Haldane's lowest Landau level

Folder: `papers/physics/S4/`. Paper: `papers/physics/S4/paper/S4.md`. Concept DOI: 10.5281/zenodo.24322825 (https://doi.org/10.5281/zenodo.24322825). Also on aiXiv 2611.01899 (https://aixiv.online/abs/2611.01899); Hexagon hexagon:2611.01399 (https://hexagonmath.org/abs/2611.01399); alphaXiv (https://www.alphaxiv.org/abs/2612.biharmonic-propagator-log-correlations).

In four dimensions $\Delta^2$ plays the part that $\Delta$ plays in two: it is conformally covariant, and its
fundamental solution is a logarithm, $G = -\tfrac1{8\pi^2}\ln|x|$. We follow this one kernel from flat $\mathbb R^4$
onto a round three-sphere and its great spheres and circles, and read it in five sets of variables. As a field it is
log-correlated at every step. On $S^3$ its precision is $4P_3$, with $P_3$ Branson's critical operator. On a great
two-sphere it is $1/4\pi$ times the sphere's Coulomb Green function, and on a great circle it is the trace of the planar
free field. As point charges on a great circle it is Dyson's circular log-gas. At $\beta = 2$ its Boltzmann weight is
the squared Slater determinant of free fermions, which is Pauli exclusion, and the gas is the eigenvalue law of Haar
unitaries. As a density on the circle its energy is minus Voiculescu's free entropy, largest for the uniform
density. Through the Hopf fibration of the three-sphere, the filled level of its holomorphic harmonics is Haldane's
lowest Landau level and the $\beta = 2$ Coulomb gas on the base two-sphere. The magnetic field there is the vorticity
of the rigid rotation along the Hopf fibres, a Beltrami field with $\mathrm{curl}\,\xi = 2\xi$. Together they are one kernel in five sets of variables: field, charges, fermions, densities and electrons
in a magnetic field.

## S5: Nodes, density and potential on a closed three-sphere: the Poisson equation of a closed universe as a collective field

Folder: `papers/physics/S5/`. Paper: `papers/physics/S5/paper/S5.md`. Concept DOI: 10.5281/zenodo.24322827 (https://doi.org/10.5281/zenodo.24322827). Also on aiXiv 2611.01900 (https://aixiv.online/abs/2611.01900); Hexagon hexagon:2612.00017 (https://hexagonmath.org/abs/2612.00017); alphaXiv (https://www.alphaxiv.org/abs/2612.closed-sphere-poisson-collective-field).

On a closed spatial three-sphere of radius $a$ the Newtonian potential obeys the closed-universe Poisson equation
$(-\Delta - 3)\zeta = 4\pi Ga^2\,\delta\rho$. Its multiplier on degree-$\ell$ harmonics is $(\ell - 1)(\ell + 3)$, so the
dipole is gauge and a closed universe carries no net dipole. We describe one configuration of matter on the sphere in
three ways: as point masses (nodes), as a density, and as the potential. Two changes of variables join them. The
Green function with $\ell = 0, 1$ removed is given in closed form; near each node it is Newton's $Gm/r$ exactly. Density to potential is linear, so its Jacobian is a constant, independent of the
configuration: on the unit sphere $\ln\det_\zeta(-\Delta - 3)|_{\ell\ge2} = 0.7686154466\ldots$. It changes no dynamics. Nodes to density is the Jevicki–Sakita collective-field change of variables, and it carries
all the content: for bosons the Fisher information $\tfrac{\hbar^2}{8m}\int|\nabla\rho|^2/\rho$, which is the quantum
pressure; for fermions the Fermi pressure, $(\pi^2/6)\rho^3$ in one dimension (Das and Jevicki's cubic term) and
$\tfrac3{10}(6\pi^2)^{2/3}\rho^{5/3}$ on the three-sphere. Conjugating by $\sin\chi$ turns the three-dimensional Poisson
operator into the one-dimensional $-(d^2/d\chi^2 + 4)$, with multiplier $n^2 - 4$. This reduces the zonal sector to a line: the $c = 1$ matrix model's three descriptions (free fermions, collective
field, string) stand to one configuration as nodes, density and potential do here, with the content, as there, in the
change of variables from particles to density. Particle, density and potential are not rival models. They are coordinates on one configuration.

## Q1: Bohm's quantum potential on an embedded hypersurface: one Jacobian, three consequences, and why a fold is not a node

Folder: `papers/physics/Q1/`. Paper: `papers/physics/Q1/paper/Q1.md`. Concept DOI: 10.5281/zenodo.24322829 (https://doi.org/10.5281/zenodo.24322829). Also on aiXiv 2611.01901 (https://aixiv.online/abs/2611.01901); Hexagon hexagon:2611.01408 (https://hexagonmath.org/abs/2611.01408); alphaXiv (https://www.alphaxiv.org/abs/2612.bohm-quantum-potential-hypersurface).

Bohm's quantum potential $Q = -\tfrac{\hbar^2}{2m}\Delta\sqrt\rho/\sqrt\rho$ is usually read off Schrödinger's equation. It
also arises without one, as the Jacobian of the change of variables from particle positions to their density, the
collective-field term $\tfrac{\hbar^2}{8m}\mathcal I[\rho]$, with $\mathcal I[\rho] = \int|\nabla\rho|^2/\rho$ the Fisher information. We
collect four facts that follow from that single term. It is Madelung's quantum pressure. It is the rate at which heat
flow raises the density's Shannon entropy (de Bruijn's identity). Through the Cramér–Rao bound it gives
$\Delta x\,\Delta p \ge \hbar/2$ (Stam). And on the three-sphere it is the Einstein–Hilbert action of the conformal metric $\rho^2\gamma$ less
$3\int\rho$, which holds only in three dimensions, with the sharp logarithmic Sobolev bound $\int\rho\ln\rho \le \mathcal I/6$. We then put $Q$ on
an embedded hypersurface, where it is a property of the induced metric. The identity $\int\rho Q = \tfrac{\hbar^2}{8m}\mathcal I$
holds on a finite-amplitude graph over the three-sphere. On a slice foliated by shifted round spheres, a density uniform
on every shell still has an angular quantum potential, $-\hbar^2/mr^2 + (3\hbar^2/2m)(w/r)z + O(w^2)$. It is set by the
shells' dipole $E'/E = -wz$, which is a Doppler dipole. A fold of a projection turns a smooth density into
$f(0)/\sqrt y$, whose flat quantum potential $-5\hbar^2/32my^2$ diverges like a node's. In the hypersurface's own metric the same density is smooth
and $Q$ is finite, zero for a locally uniform input: a fold is not a node. On the round sphere a density dent of degree
$n - 1$ produces $\delta Q = \hbar^2(n^2 - 1)\delta\rho/4m\rho_0a^2$. It rides on the conformal first variation of the
embedding, with no transverse-traceless deformation.

## W1: Induced gravity from one field and one wall: Newton's constant, the tension and the least stiffness on a stack of round three-spheres

Folder: `papers/physics/W1/`. Paper: `papers/physics/W1/paper/W1.md`. Concept DOI: 10.5281/zenodo.24322831 (https://doi.org/10.5281/zenodo.24322831). Also on aiXiv 2611.01902 (https://aixiv.online/abs/2611.01902); Hexagon hexagon:2611.01410 (https://hexagonmath.org/abs/2611.01410); alphaXiv (https://www.alphaxiv.org/abs/2612.induced-gravity-least-stiffness).

Sakharov's induced gravity obtains Newton's constant from the vacuum fluctuations of matter, but the answer depends
on the regulator, and the regulator is usually a free choice. We work in a setting where it is not. Flat Euclidean
four-space contains one advancing round three-sphere (the leaf, whose history is the stack). One scalar field, the
normal corrugation of the leaf, carries the measure. A causal ceiling bounds the field's mean square slope,
$\langle|\nabla f|^2\rangle \le 1$, and one hard wall acts on each harmonic's slope on the sphere. The wall is fixed in two steps. Reflection positivity, which
the Osterwalder–Schrader reconstruction needs, excludes every covariant regulator and ties the cutoff to the sphere's modes,
where every profile is positive; it does not choose among them. The profile is chosen by the other two: the wall is a hard
bound on the admitted levels, under which maximum entropy picks the step, and the step is the wall of least stiffness. Taken as the limit of smooth walls, the field's zero-point energy along the radial advance is, for
large $\Lambda a$,
$$\frac{\Lambda^4}{16\pi^2}\,W_0 + \frac{\Lambda^2}{24\pi^2}\,W_2 + \frac{31}{240\,a},$$
with $W_0$ the sphere's volume and $W_2 = \tfrac12\int R$ its Einstein–Hilbert integral. On an exactly round sphere a
literal sharp cut gives a staircase, on which $G$ would follow the deceleration parameter. A bumped leaf spreads each
level into the band of its great-circle averages, the leading order of the sphere's cluster asymptotics, and with the
cut's exact phase the sharp cut then has the smooth limit's coefficients. The Einstein–Hilbert term
exists only because the sphere's curvature shifts its slope spectrum to $n^2 - 1$. The $31/240a$ is the conformal
Casimir energy $1/240a$ plus $\int R^2/576\pi^2$. Identifying this energy with the sphere's thermodynamic energy
$W_2/4\pi G$ gives $G = 6\pi/\Lambda^2$. Counting the modes under the step wall (the step-cutoff spectral action) gives
the exact same $G = 6\pi/\Lambda^2$. Its wall acts on the cylinder's four-dimensional modes rather than on the leaf's
slopes, and its local terms are half the zero-point sum's, $30/240a$ against the local part of $31/240a$ (the conformal
Casimir $1/240a$ is not local). That ratio agrees with the thermodynamic ratio $E/F = d - 1$ uniquely on a
three-dimensional leaf, and the count is strictly mass-blind. Saturating the ceiling then
fixes the stiffness. For any wall profile $\sigma G^2 = \tfrac92M_1/M_0^2$, and by the bathtub principle this is at
least $\tfrac94$, with equality only for the hard wall. In Planck units $\Lambda = \sqrt{6\pi}$ and $\sigma = \tfrac94$,
the least stiffness any wall allows. At saturation the cosmological coefficient equals $\sigma$ for every wall: the
tension is the corrugation's own zero-point energy. That identity also takes the graviton's mass to zero: the area's
square root, written out, integrates the leaf's own metric, and read at a solution the area holds that metric with strength
$\sigma(d - 3)/(d - 1)$ on a leaf of $d$ dimensions. The mass, $16\pi G$ times that strength, goes to zero on a
three-dimensional leaf and on no other, continuously, to a transverse-traceless pole $32\pi G/k^2$ with general relativity's
residue, a corrugation pair bound through the leaf's metric (the stretch quantum). Gauge bosons add nothing to $G$, because their multiplicity
$2(m^2 - 1)$ cancels the curvature shift in the wall. The gravity sector has no free parameters.

## W2: The Weyl curvature hypothesis from a wall: the first leaves of the universe have no shape to have

Folder: `papers/physics/W2/`. Paper: `papers/physics/W2/paper/W2.md`. Concept DOI: 10.5281/zenodo.24322841 (https://doi.org/10.5281/zenodo.24322841). Also on aiXiv 2611.01907 (https://aixiv.online/abs/2611.01907); Hexagon hexagon:2612.00018 (https://hexagonmath.org/abs/2612.00018); alphaXiv (https://www.alphaxiv.org/abs/2612.weyl-curvature-hypothesis-wall).

Penrose proposed that the initial singularity has zero Weyl curvature, and that this low gravitational entropy is the
origin of the second law. We show that in a flat four-space base the condition is not imposed but forced. In the base
the universe's matter occupies one advancing round three-sphere (the leaf, whose history is the stack), with one
ultraviolet wall on each harmonic's slope, $\lambda_\ell = \ell(\ell + 2) \le (\Lambda a)^2$. A leaf's shape is its
normal displacement, one number per point, so its shape modes are the scalar harmonics. Below $\Lambda a = \sqrt8$ no
mode with $\ell \ge 2$ fits under the wall, and below $\sqrt3$ only the monopole does. Neither is shape. Written on the
support function, $h = a + b\cdot n$ is exactly a sphere of radius $a$ centred at $b$: $\ell = 0$ is the dilation of
$E^4$, the advance itself, and $\ell = 1$ is a translation, at every amplitude. Built from the bottom up, the history starts
with a leaf nucleated at rest at the wall's own scale, and its earliest positions are exactly round because nothing else fits. The round history reconstructs to closed
Friedmann–Robertson–Walker, whose Weyl tensor vanishes for every scale factor. So the gravitational configuration space
starts at dimension zero, while matter can be thermal: Penrose's split, with gravity at its minimum and matter near its
maximum. The first shape mode, $\ell = 2$, is born at $\Lambda a = \sqrt8$, a radius of $0.65$ Planck lengths. After that
the count of shape modes grows as $(\Lambda a)^3/3$, and with it the room for Weyl curvature.

## W3: No remnants: the end of evaporation at a causal ceiling, and what follows for cobordism, global symmetries and weak gravity

Folder: `papers/physics/W3/`. Paper: `papers/physics/W3/paper/W3.md`. Concept DOI: 10.5281/zenodo.24322843 (https://doi.org/10.5281/zenodo.24322843). Also on aiXiv 2611.01908 (https://aixiv.online/abs/2611.01908); Hexagon hexagon:2612.00019 (https://hexagonmath.org/abs/2612.00019); alphaXiv (https://www.alphaxiv.org/abs/2612.evaporation-causal-ceiling-weak-gravity).

In a flat four-space base with induced gravity, $G\Lambda^2 = 6\pi$, a black hole's spatial slice is one smooth
embedded leaf, and the surface gravity is the curvature of the leaf's profile at its throat, $1/4GM$. As the hole
evaporates that curvature grows, and the base's ceiling sets the end. The throat's curvature reaches $\Lambda$ at
$M_{\rm end} = 1/4G\Lambda \approx 0.058\,m_P$, where $T = \Lambda/2\pi$, the entropy is $S = 1/24$ nat, and
$M_{\rm end}/T_{\rm end} = 1/12 = -\zeta(-1)$. $\Lambda$ cancels from both numbers. No throat lighter than $M_{\rm end}$
exists on the leaf: Birkhoff's theorem fixes a vacuum exterior as Schwarzschild's, the leaf at rest in it is Flamm's paraboloid, and the leaf of
dust falling from rest is flat, with no throat. At smaller mass Flamm's
throat would be sharper than the ceiling. (A ball of matter wider than $2Gm$ has the same exterior and no throat; it is
matter, not a hole.) So an emission that would leave less than $M_{\rm end}$ leaves no throat at all: the whole
remaining mass is in quanta of the hosted fields, matter and radiation with no horizon, and by then the Page curve has
brought the information back. That ending channel exists at every mass, its rate has a positive minimum, and at
$M_{\rm end}$ it is the only channel. So, for an isolated hole with no charge and no spin emitting with energy conserved at positive rates, with probability one evaporation ends in a final burst, and nothing remains to be a remnant. The
burst comes when the hole is light: at $M = T$, $2\sqrt3\,M_{\rm end}$, where $S = \tfrac12$ nat and the throat's curvature
is $0.29\Lambda$, the ending channel is already 61% of the spectrum. Three swampland statements follow:
- cobordism is built in, since every leaf bounds a ball in $E^4$, with its unique spin structure and any gauge bundle,
  and the top curvature integral is topological;
- with no remnants, Banks and Dixon's argument excludes continuous global symmetries and finite ones of large order.
  A finite group of small order, whose charge the burst can carry, is outside it, and cobordism does not settle that
  case: McNamara and Vafa's argument runs from a non-trivial cobordism class to a global symmetry, not back;
- the Reissner–Nordström leaf's vertex curvature, its surface gravity, vanishes at extremality, where the throat
  becomes infinitely deep, so an exactly extremal hole cannot sit on the closed leaf. A near-extremal hole cools toward
  $T = 0$ and reaches the ceiling's ending only by shedding charge. The ending above is proved for neutral holes; with
  Arkani-Hamed et al.'s assumption that charged holes leave no remnants either, shedding the charge requires a state
  with $q/m\sqrt G > 1$, the weak gravity conjecture. The electron has $\sqrt\alpha\,m_P/m_e = 2.0\times10^{21}$.

## W4: Time from reconstruction: a timeless flat four-space, one advancing hypersurface, and the Lorentzian world it reconstructs

Folder: `papers/physics/W4/`. Paper: `papers/physics/W4/paper/W4.md`. Concept DOI: 10.5281/zenodo.24322833 (https://doi.org/10.5281/zenodo.24322833). Also on aiXiv 2611.01903 (https://aixiv.online/abs/2611.01903); Hexagon hexagon:2611.01400 (https://hexagonmath.org/abs/2611.01400); alphaXiv (https://www.alphaxiv.org/abs/2612.euclidean-four-space-lorentzian-reconstruction).

We take space to be flat Euclidean four-space with no time in it, and matter to lie on its own proper-time level sets,
which are hypersurfaces of it. There is one leaf, and the stack is its history. We show that this one statement supplies
the hypotheses of the Osterwalder–Schrader reconstruction below the ultraviolet wall, so that the Lorentzian signature,
the light cone and the Lorentz group are outputs rather than inputs, and that the leaf's advance along its normal is
forced rather than assumed:
- the reflection axis is the leaf's normal, a physical direction rather than a choice;
- reflection positivity follows from a single positive generator along it, and with it the Hilbert space and a positive
  Hamiltonian, exactly;
- the rotation group is that of the Euclidean measure on every mode below the wall. The wall is a cut on the leaf's
  modes and breaks it there: after the reconstruction the commutator at spacelike separation is an oscillation at the
  wall's wavelength, and for fields smeared over scales $L$ above the wall's length it falls faster than any power of
  $1/\Lambda L$;
- the advance is monotone, by the positive semigroup along it, and it runs from small radii to large, because the soap
  bubble's radius, the leaf's entropy and the Alexandrov–Fenchel equality all grow along it; inward the history has one
  end, at the first leaf.

Positivity holds for scalars of every mass — carried by Liouville's wall in the turn of the plane of the advance at
every point, the reflection through the leaf's tangent hyperplane (inversion through a round leaf is positive only at
zero mass), and by de Sitter's weight on the expanding leaf, where Bunch–Davies is the measure's only vacuum and every
$\alpha$-vacuum is excluded — for Dirac fields, and on the walled leaf for Yang–Mills and fermions via the Hurwitz
lattice, which admits no anisotropic operator through dimension 6 (first Lorentz violation $O((E/\Lambda)^4)$). Its gauge
fields are reflection positive, finite and gapped at every radius; its overlap Dirac fermion, with the advance along a
Hurwitz unit, is reflection positive free and, with the leaf in the sum, for every quantum up to $\tfrac38$ of the cutoff in
every gauge field, at one bare mass for every particle; its hidden partner, which carries the wrong sign, stays virtual
and is made real only in a pair inside its own horizon, and positivity at every energy is not claimed. Complete monotonicity of each observable's correlator along the advance
(Bernstein) gives the directional arrow, and $-I_4 \in SO(4)$ makes CPT exact at and above the wall. Pointwise, a
worldline's $E^4$ tilt $\alpha$ continues under the quarter turn to the rapidity $\alpha = -i\eta$, giving $\gamma$,
$u\cdot u = -1$, $v = c\tanh\eta < c$, Einstein's velocity addition and the universal light cone as the complex null cone
of the one metric; the budget's ratio circle $(d\tau/dt)^2 + (v/c)^2 = 1$ carries the real ratio angle
$\theta = \mathrm{gd}(\eta)$. One rotation in the plane of the advance gives the mass shell, the lapse, every horizon
(at the quarter turn), the Lorentzian minus sign ($i^2$) and de Sitter's static lapse
$\cos\chi = \sqrt{1 - R^2/\ell^2}$. Mass is reach along the advance, $u_w = m/E$. The photon has no clock because
Maxwell's measure is blind to scale in four dimensions, so its modes continue to $E = |\mathbf p|$. The number of
boosts the reconstruction returns is a coset count: three for parallel hyperplanes, which gives Poincaré, exact in the continuum and broken at the
wall at $O((E/\Lambda)^4)$, and none for concentric spheres, which gives the six-dimensional symmetry of closed Friedmann–Robertson–Walker.

## W5: A closed universe with a tension: what a flat four-space base excludes in cosmology, and where the data stand in November 2026

Folder: `papers/physics/W5/`. Paper: `papers/physics/W5/paper/W5.md`. Concept DOI: 10.5281/zenodo.24322835 (https://doi.org/10.5281/zenodo.24322835). Also on aiXiv 2611.01904 (https://aixiv.online/abs/2611.01904); Hexagon hexagon:2612.00020 (https://hexagonmath.org/abs/2612.00020); alphaXiv (https://www.alphaxiv.org/abs/2612.closed-universe-flat-four-space-cosmology).

In a picture where space is flat Euclidean four-space and the universe's matter occupies one advancing round
three-sphere (whose history is the stack), cosmology is not fitted but restricted. The restrictions are:
- spatial sections are closed;
- the leaf's Planck-scale tension has stress $-\sigma g_{ab}$ ($w = -1$) as a kernel baseline, but its sweep counts
  $E^4$ distance — a boundary term along the leaf's history — and does not gravitate; the observed vacuum term
  $\Lambda_{\rm obs} = 3/\ell^2$ is the reflection leaf's well, with $w = -1$ exactly and no dynamical degree of freedom;
- the curvature perturbation is the sphere's radial lift, so the $\delta N$ formalism is native;
- the inflaton's state on the expanding leaf is the Bunch–Davies vacuum, the unique vacuum the measure allows on de
  Sitter's stack (every $\alpha$-vacuum is excluded), and so at leading order in slow roll;
- the primordial tensors are the vacuum fluctuation of the stretch quantum, the transverse-traceless pole of the
  leaf's own metric, massless with general relativity's residue, so at leading order in slow roll $r = 16\varepsilon$
  and $n_t = -2\varepsilon$ with the inflaton's $\varepsilon$, and $n_t \le 0$ whatever the inflaton;
- the base's own fields are parity-even, and its positive Euclidean measure forbids an elementary axion coupling to
  photons, and its exact CPT forbids the Carroll–Field–Jackiw term, so the isotropic birefringence angle is $\beta = 0$.

The observed vacuum density is $1/(\Lambda\ell)^2$ of the tension, with $\ell$ the de Sitter radius. That is an
identity, and what sets $\ell$ is open. The base does not replace the Standard Model or quantum field theory. Fields
it does not produce itself (the inflaton, any quintessence) are taken over from standard physics,
and each must then be placed in the embedding picture, as the inflaton is.

We set each restriction against current data:
- **Curvature.** DESI DR2 BAO with the CMB gives $\Omega_k = 0.0023 \pm 0.0011$, which puts flatness 2.1σ from the
  central value, on the open side. A refit of the closed window puts its best fit at the flat edge, with the leaf's
  radius at least $1.7\times10^{62}$ Planck lengths.
- **Evolving dark energy.** The preference stands at 2–3σ in most combinations (up to 4.2σ in one). The well's
  $w = -1$ is fixed. If the preference is confirmed, it is a field taken over from standard physics, rolling on top of
  the cosmological term.
- **Tensors.** $r < 0.034$ bounds the inflaton's $\varepsilon$ below $0.0021$; LiteBIRD's $\delta r \sim 10^{-3}$ measures
  it, Starobinsky's $r = 12/N^2 \approx 0.003$ included, and the base excludes a tensor spectrum rising with
  frequency.
- **Birefringence.** A joint ACT–Planck analysis reports $\beta = 0.277° \pm 0.057°$. If that is confirmed it requires
  a pseudoscalar coupled to photons through a chiral fermion sector's anomaly, the only coupling the base allows up to
  dimension five.

Nothing in current data is significant against the base. Its sharpest tests are a confirmed open universe, a primordial
tensor spectrum rising with frequency or off $n_t = -r/8$ by more than slow-roll and curvature corrections allow, and a
non-Bunch–Davies primordial state at leading order in slow roll.

## W6: Censorship from a causal ceiling: no singularity forms, and the maximal density is never visible

Folder: `papers/physics/W6/`. Paper: `papers/physics/W6/paper/W6.md`. Concept DOI: 10.5281/zenodo.24322839 (https://doi.org/10.5281/zenodo.24322839). Also on aiXiv 2611.01906 (https://aixiv.online/abs/2611.01906); Hexagon hexagon:2612.00164 (https://hexagonmath.org/abs/2612.00164); alphaXiv (https://www.alphaxiv.org/abs/2612.causal-ceiling-singularity-censorship).

In a base where gravity is induced by one field with stiffness $\sigma$ and a wall on its slope, matter enters the
field's kernel as $K = \sigma\delta - T$: the sign the action gives. Matter of density $\rho$ stiffens the leaf along its
advance, to $\sigma + \rho$, and slackens it along itself, to $\sigma - p$, as for any brane carrying matter. So the kernel
caps every stress below $\sigma$, and dust never strains it: the measure exists through any collapse. The density is
capped by the wall itself. A leaf of falling dust is flat, with its fall $V = \nabla\psi$, and its density is
$2\sigma_2(\partial\partial\psi)/16\pi G$. With no wavenumber above $\Lambda$ in $\psi$, Bernstein's inequality gives
$$\rho \le \sigma\,\sup\lvert V\rvert^2,$$
sharp, for any shape of matter: the same proof that caps the density of a leaf at rest, run on the fall. In spherical
symmetry $2m/R = \lvert V\rvert^2$, so a sphere is trapped exactly where the fall reaches light's speed, and the density passes
$\sigma$ only behind a horizon. The wall gives more: the first horizon has radius at least $\tfrac\pi2$ cutoff lengths and
mass at least $\pi M_{\rm end} = 0.18\,m_P$; the density never exceeds $1.17\,M\Lambda\sigma$, so nothing diverges; and outside a
horizon of radius $r_h$ it is at most $\sigma(1 + O(\ell/r_h))$, with $\ell = 1/\Lambda$. With $\sigma = 9/4$ and $\Lambda^2 = 6\pi$ in
Planck units the ceiling density is the wall's curvature, $8\pi\sigma/3 = \Lambda^2$.

We run general relativity's textbook counterexample to censorship, the marginally bound dust cloud of Eardley, Smarr
and Christodoulou, in the base. In general relativity the small cloud's central density diverges and its singularity
is globally naked. Its whole mass is $0.0132\,m_P$, below $\pi M_{\rm end}$, so in the base it never makes a horizon and its
density stays below $0.07\,\sigma$ at every step of the advance; general relativity's solution passes $\sigma$ only because its
fall develops structure finer than $\ell$. Run as walled dust, every shell passes the centre and the cloud re-expands. A
heavier cloud, naked in general relativity too, makes a horizon first and passes $\sigma$ only inside it, and that hole ends
in a thermal burst [W3]. Penrose's conjecture permits singularities if they are clothed; the base has none, and in
spherical symmetry the wall clothes its cap.

## W7: The Einstein–Rosen bridge as one smooth leaf: one entropy, two saddles, and no pinch-off in a flat four-space base

Folder: `papers/physics/W7/`. Paper: `papers/physics/W7/paper/W7.md`. Concept DOI: 10.5281/zenodo.24322837 (https://doi.org/10.5281/zenodo.24322837). Also on aiXiv 2611.01905 (https://aixiv.online/abs/2611.01905); Hexagon hexagon:2611.01411 (https://hexagonmath.org/abs/2611.01411); alphaXiv (https://www.alphaxiv.org/abs/2612.einstein-rosen-bridge-smooth-leaf).

In a base where space is flat Euclidean four-space and matter occupies one advancing hypersurface (a leaf), with
gravity induced by one field's fluctuations and Lorentzian physics only through Osterwalder–Schrader reconstruction,
the eternal Schwarzschild geometry has a simple form.
- **One leaf.** Its spatial slice is a single smooth embedded leaf, Flamm's paraboloid
  $\rho(Z) = 2M + Z^2/8M$ through both sheets. It is real-analytic, and its throat is the bridge's only closed minimal surface:
  each side is foliated by mean-convex spheres. (The closed leaf as a whole has infinitely many others, far from the
  bridge, as every closed three-manifold does: Song 2023.)
- **One entropy.** Because gravity is induced by one field, the area term $A/4G$ is that field's entanglement entropy
  across the throat. No field taken over from standard physics adds a contact term, because no other field induces $G$.
- **Two saddles.** With the radiation carrying entropy $\beta$ per unit of area entropy lost ($\beta > 1$ strictly
  mode by mode for free evaporation into empty space), the empty cut and the throat exchange at
  $A = \beta A_0/(1 + \beta)$: the Page point is $M_{\rm Page} = \sqrt{\beta/(1 + \beta)}\,M_0$, peaking at
  $\beta A_0/4G(1 + \beta)$. Gravity is induced by one corrugation field, which radiates in two ways: its single
  quanta, a massless $s = 0$ channel, and the stretch quantum, a corrugation pair bound through the leaf's own metric,
  a massless helicity-2 channel. A hole radiating photons and both has $\beta = 1.7305$,
  $M_{\rm Page} = 0.7961\,M_0$, $t_{\rm Page} = 0.4955\,\tau$, and evaporation time $0.335$ of general relativity's.
- **The thermofield double.** It is prepared by the reconstruction around the throat, at the inverse temperature
  $8\pi M$ set by the leaf's own vertex curvature. $Z \mapsto -Z$ exchanges the sheets, and with complex conjugation it
  is the modular conjugation.
- **No pinch-off.** The base has no sum over metrics or topologies, and a history is a stack: by the postulate its
  leaves are the level sets of matter's proper time, each a smooth embedded hypersurface, and the proper time grows
  along the advance at least as fast as distance. The flow along the advance then carries the first leaf, a nucleated
  round three-sphere, onto every later one. So along every history each leaf is an embedded three-sphere, no two of
  its parts meet, and its top curvature integral stays $\int\sigma_3 = 2\pi^2\deg\nu = 2\pi^2$, convex or not, where
  splitting would need $4\pi^2$; a singular pinch at a waist would need curvature above the ceiling as well. Along
  every history, nothing is lost to a baby universe while $M > 0$, and the arguments that make a closed universe's
  Hilbert space one-dimensional do not apply.

## W8: Collapse without spontaneous radiation: the conditional wavefunction on one leaf, the Diósi–Penrose energy as two lifts, and the quantum Jeans scale on a closed universe

Folder: `papers/physics/W8/`. Paper: `papers/physics/W8/paper/W8.md`. Concept DOI: 10.5281/zenodo.25023874 (https://doi.org/10.5281/zenodo.25023874). Also on aiXiv 2612.03222 (https://aixiv.online/abs/2612.03222); Hexagon hexagon:2612.00962 (https://hexagonmath.org/abs/2612.00962); alphaXiv (https://www.alphaxiv.org/abs/2612.conditional-wavefunction-diosi-penrose-quantum-jeans).

Gravity-related collapse models assign the Diósi–Penrose energy $E_G = \frac1{8\pi G}\int|\nabla(\Phi_A - \Phi_B)|^2\,dV$
a dynamical role: it sets the decay rate of a superposition of distinct mass distributions. In their spontaneous form,
localising noise acts on all matter at all times, heating charged particles and producing spontaneous X-ray radiation;
underground germanium experiments bound the required smearing length at $R_{\rm DP} > 2.54$ Å, excluding nuclear-scale
smearing.

In a base where space is flat Euclidean four-space and matter occupies one advancing hypersurface (a leaf), with
gravity induced by one field's fluctuations and Lorentzian physics only through Osterwalder–Schrader reconstruction,
collapse takes a definite form. One leaf carries one configuration of nodes and cannot split, because the degree of its
Gauss map is topological ($W_3 = 2\pi^2\deg\nu$). The measure integrates the leaf with each configuration of the hosted fields, so the lift is sourced configuration by configuration: integrating the lift out leaves the Newtonian pair potential acting on every joint configuration. The two rules in which the wavefunction's density sources the lift instead each fail on their own terms: if
$|\psi|^2$ gravitated and collapsed, a distant observer's field variance would depend on the remote measurement basis by
$\tfrac14(F_L - F_R)^2$, which is signalling; and if the reduced state's mean density gravitated without collapse, the
field would not depend on the outcome, which Page and Geilker's experiment excludes, and nothing would entangle. The particle is the node, moving deterministically along the phase-guided worldline
bundle with equivariant crossing density $|\psi|^2$, and sourcing the leaf's gravitational lift configuration by
configuration. A measurement outcome is the conditional wavefunction $\psi_Y(x) = \Psi(x, Y)$ given the actual
configuration $Y$ of the rest of the leaf. For a Gaussian pointer, at the centre of the occupied packet, the branch-separation
time $t_c = (w/\lambda)\sqrt{\ln(|c_-/c_+|/\epsilon)}$ is set solely by the measuring interaction and contains no $G$, no mass
and no $E_G$. There is no fundamental collapse rate, no localising noise, no collapse-induced heating or radiation, and no
smearing length needed: the framework predicts a null result
in underground collapse-radiation searches at every sensitivity. The Diósi–Penrose energy $E_G$ is the Dirichlet cost of
the difference $u$ of two lifts. On the closed leaf the cost is taken in the leaf's own operator, $\int(|\nabla u|^2 - 3u^2)$,
which is half the Alexandrov–Fenchel Smarr deficit; it is a cost, never negative, and not a decay rate. The
entangling phase of two superposed masses is set by the mixed energy of their two density differences, which the pair
potential gives, so the base predicts positive gravitationally induced entanglement.

On the closed leaf the dipole ($\ell = 1$) is a diffeomorphism (Obata), not a density mode. With the quantum pressure
from the node-to-density Jacobian and local gravity, a self-gravitating quantum fluid has
$\omega_\ell^2 = \hbar^2\lambda_\ell^2/4m^2a^4 - 4\pi G\rho_0$, and the lowest physical mode, $\ell = 2$, is stable if
and only if $\rho_0 < 4\hbar^2/\pi Gm^2a^4$.

## N1: One positivity on a stack of three-spheres: the Riemann hypothesis read in flat four-space

Folder: `papers/maths/N1/`. Paper: `papers/maths/N1/paper/N1.md`. Concept DOI: 10.5281/zenodo.25570491 (https://doi.org/10.5281/zenodo.25570491). Also on aiXiv 2612.09658 (https://aixiv.online/abs/2612.09658); Hexagon hexagon:2612.06612 (https://hexagonmath.org/abs/2612.06612); alphaXiv (https://www.alphaxiv.org/abs/2612.one-positivity-stack-three-spheres-riemann-hypothesis).

The Riemann hypothesis is proved (Alpöge, with Claude, November 2026, certified in Lean). This paper is an
exploration of what the theorem looks like from one geometric object: the stack of concentric round three-spheres in
flat four-space, with its conformal operator $B = \sqrt{-\Delta + 1}$, its levels $n$, its inversion, and the
logarithm of the radius as the direction of advance. Every part of Riemann's and Weil's explicit formula has a place on
the stack. The primes are the steps between the radii at which the levels light up, the Gamma factor is what two spheres
share through their lowest level, the functional equation is the inversion, and the trivial zeros are the sphere's
curvature.

The form built from the Gamma factor and the primes alone has positive index one, with Pólya's kernel as its positive
vector: it is positive at Pólya's kernel and non-positive on the complement orthogonal to it. This is the Alexandrov–Fenchel inequality with Pólya's kernel as the round sphere, and it
is Weil's positivity. Turned through a right angle it is reflection positivity, so the Osterwalder–Schrader
reconstruction runs, and the energies it returns are the heights of the zeros. Computed from $\xi$ to the right of the
line, with no zero supplied, the first comes out as $14.13472514\ldots$, correct to $7\times10^{-19}$. One count lies
under every version, Bombieri's for Weil's form: in Weil's form, the reflection form and the Stieltjes ladder, the
number of wrong signs is exactly the number of quartets of zeros off the line. For $\zeta$ that number is zero.

We work out the same positivity as a ladder, on a circle, as a curve in Hilbert space and on a finite window. We show
what one zero off the line would do, using the Davenport–Heilbronn function as a real case, and how far the geometry and
a few primes go numerically: 41 prime powers give the first 250 zeros. We also separate what the spheres hold from what
the two proofs take from global arithmetic.

## F1: The turn, the edge and the two sides of a leaf: time's arrow, heat, horizons, gravity, a black hole's life and Born's rule in flat four-space

Folder: `papers/physics/F1/`. Paper: `papers/physics/F1/paper/F1.md`. Concept DOI: 10.5281/zenodo.25722577 (https://doi.org/10.5281/zenodo.25722577). Also on aiXiv 2612.11831 (https://aixiv.online/abs/2612.11831); Hexagon hexagon:2612.10678 (https://hexagonmath.org/abs/2612.10678); alphaXiv (https://www.alphaxiv.org/abs/2612.turn-edge-two-sides-of-a-leaf).

Take space to be flat Euclidean four-space with no time in it, and matter on one closed hypersurface, the leaf, whose
advance along its normal becomes time under Osterwalder–Schrader reconstruction. Three things the leaf does organise
this paper: it advances, it turns in the plane of its advance, and it has an edge for each observer and two sides.

The four curvature integrals of a leaf of any shape are moved by one $2\times2$ matrix of determinant one. It is a shear
only in flat space, and only there is the advance one-way, topological and the same at every size. An observer is warm
exactly when the path closes, and a horizon's temperature follows from its shape with no symmetry assumed: an empty
horizon is round, no convex black-hole horizon is warmer than $1/\sqrt{4\pi A}$, and a horizon and the whole leaf obey one
temperature law. The energy an observer sees is written on the edges of the leaf's shadow. This gives Thorne's hoop
conjecture for a leaf at rest, for any matter, with Tod's constants, for a surface of constant height with a convex shadow inside which the leaf is one layer apart from holes, the hoops being its shadows' outlines; and a leaf at rest for every observer is round.
One sum of zero-point energies gives both terms of the metric's action, the quarter turn gives its sign, and the
area's hold on the metric is cancelled by the fluctuations exactly when the leaf has three dimensions: there the
graviton's mass goes to zero, continuously and with nothing jumping on the way. A black hole's life is one number, the throat's curvature over the wall. With both of gravity's
quanta counted, the radiation turns at $0.796$ of the first mass, the light alone never turns, and the logarithm in the
entropy has the coefficient $\frac{71}{30}$. The two sides give Born's rule as a theorem for the reconstruction's states, no other pairing, two
statistics on a closed leaf, and a bound between gravity's collapse energy and its entangling rate that no experiment
can evade, with a $45°$ rule for when gravity's noise forbids entanglement.

## F6: No singularity anywhere on the leaf: one wall, and the four places where general relativity breaks down

Folder: `papers/physics/F6/`. Paper: `papers/physics/F6/paper/F6.md`. Concept DOI: 10.5281/zenodo.25722581 (https://doi.org/10.5281/zenodo.25722581). Also on aiXiv 2612.11835 (https://aixiv.online/abs/2612.11835); Hexagon hexagon:2612.10684 (https://hexagonmath.org/abs/2612.10684); alphaXiv (https://www.alphaxiv.org/abs/2612.no-singularity-anywhere-one-wall).

General relativity breaks down in four places: at the Big Bang, at the centre of a collapsing star, at the naked centre of some dust clouds, and at the last moment of an evaporating black hole. In each a density, a curvature or a temperature becomes infinite.

In kinematic selection matter lies on one three-dimensional leaf in flat Euclidean four-space, and the leaf has no wavenumber above a wall $\Lambda$. The wall is what gives Newton's constant, $G\Lambda^2 = 6\pi$. We follow the leaf through all four places and find that the same wall stops each one.

It caps the density at $\sigma = \Lambda^4/16\pi^2$ through the leaf's shape. We show that on a leaf at rest, a graph with slope below one, the density is below $\sigma$, and on a falling leaf the same proof gives $\sigma$ times the fall's speed squared [W6]. Then nothing small can close. On a leaf at rest a convex horizon, in a single layer of the leaf, has a mass above $1/2G\Lambda$, about 2.5 micrograms, whatever its shape, and so does every trapped sphere of marginally bound spherical dust; the bound is strict, approached by the ball. No closed universe is smaller than a round one of radius $1/\Lambda$.

So the universe has a smallest size. Built from the bottom up, from a leaf nucleated at rest at the wall's own scale, it is born round because no other shape fits. A falling star crosses its horizon with a first law and a growing entropy, and general relativity's crushed centre is excluded. The naked cloud of [W6] is lighter than any horizon the wall allows, passes its own centre and comes out again, and for spherical dust the density passes the cap only behind a horizon. A hole ends in a final burst, never hotter than $\Lambda/2\pi$, which is also the temperature of the smallest universe.

## F7: The nine fourths: one number in four fields, and why it belongs to three dimensions

Folder: `papers/physics/F7/`. Paper: `papers/physics/F7/paper/F7.md`. Concept DOI: 10.5281/zenodo.25722583 (https://doi.org/10.5281/zenodo.25722583). Also on aiXiv 2612.11838 (https://aixiv.online/abs/2612.11838); Hexagon hexagon:2612.10685 (https://hexagonmath.org/abs/2612.10685); alphaXiv (https://www.alphaxiv.org/abs/2612.nine-fourths-one-number-four-fields).

The number $\frac94$ turns up in four places that have nothing to do with each other. It is the least stiffness that a three-dimensional leaf in flat four-space can have if its ripples are to make gravity, in Planck units. It is the scale of the information metric on the ways to place that leaf. It is where counting the leaf's modes and adding up their energies agree about Newton's constant. And it is the exponent of matrix multiplication, proved this autumn.

In each place the calculation can be done in any dimension, and in each it is only at three that the pieces fit. We put the four together and ask why.

We find two reasons. First, the leaf has two ceilings on its density. One is where its measure fails, for matter as stiff as causality allows, and the other is how sharply its shape can bend. Their ratio in $d$ dimensions is $(2d - 3)(d + 1)^2/48$, which is one at $d = 3$ and nowhere else. Setting the two equal gives Newton's constant and $\frac94$ in one line.

Second, the ladders $d^2/(d + 1)$ and $d^2/4$, which cross at $\frac94$, belong to one space. The first is the scale of the space of placements and the second is its lowest note. Measured in its own metric, the lowest note is $(d + 1)/4$, which is one only at $d = 3$.

Three more quantities behave in the same way: one from the count, one from the energy of a shared bit, and one from the current through a star of wires. Each of the five is one in three dimensions and in no other.

## G2: The price of a shared bit is the energy of a hypersurface: Euclidean tensor prices and the Steiner ladder in four dimensions

Folder: `papers/physics/G2/`. Paper: `papers/physics/G2/paper/G2.md`. Concept DOI: 10.5281/zenodo.25300589 (https://doi.org/10.5281/zenodo.25300589). Also on aiXiv 2612.06085 (https://aixiv.online/abs/2612.06085); Hexagon hexagon:2612.03025 (https://hexagonmath.org/abs/2612.03025); alphaXiv (https://www.alphaxiv.org/abs/2612.shared-bit-price-hypersurface-energy).

A recent construction in Strassen's asymptotic spectrum of tensors assigns prices to tensors whose indices are placed
at points of a Euclidean space (OpenAI 2026a). A wire between two points costs their distance, and a label with $q$
values shared among a finite set $S$ of points costs $W(S)\log_2 q$, where $W(S) = \sqrt{2\pi}\,\mathbb E\max_{s\in S}
\langle g, s\rangle$ is the first intrinsic volume of the convex hull of $S$. Separately, a closed convex hypersurface
$\Sigma$ in flat four-space carries a thermodynamics along its normal flow [G1]. With entropy $S = W_1/4G$ and energy
$E = W_2/4\pi G$, where $W_k = \int_\Sigma\sigma_k\,dV$ are its curvature integrals, Steiner's chain is a first law whose
temperature is $T = 1/2\pi\bar h$, with $\bar h$ the mean support function.

We show that the two meet exactly. The price of one bit shared among the points of $\Sigma$ is $GE$, with coefficient
one, because Steiner's formula gives $W_2 = 4\pi V_1$. In ambient dimension $n \ge 3$, $GE/V_1 = (n-2)(n-1)\kappa_{n-1}/8\pi$
equals $1$ and $W_{n-2}$ equals $\frac12\int_\Sigma R\,dV$ only at $n = 4$. The price therefore depends on $\Sigma$ only through $\bar h$,
grows at the rate $3\pi/2$ along the normal flow, obeys $d(GE) = G\,T\,dS$, and satisfies
$T\times\text{price} = 3/4$, so the energy is a function of the temperature alone, $E = 3/4GT$, with negative heat
capacity for every convex $\Sigma$. If $\Sigma$ is a spatial slice of a solution of Einstein's equations at a moment of time
symmetry, Gauss's equation and the Hamiltonian constraint turn the price into $2GM$, with $M$ the proper mass: one bit
shared across the slice costs the Schwarzschild radius $2GM$ associated to its proper mass $M$. Gauss's equation makes the price intrinsic,
$\frac1{8\pi}\int_\Sigma R\,dV$, so it can be heard: it is $6\sqrt\pi$ times the $t^{-1/2}$ coefficient of the heat
trace of $\Sigma$'s Laplacian, and convex hypersurfaces with the same spectrum have the same price. Convexity is needed:
on the equal double bubble the price, which sees only the convex hull, falls below $GE$. In the same tensor geometry, a
tripod's shared-label rate $D_* = \sum a_i - (\sum a_i^{-1})^{-1}$ gives the exponent $9/4$ of matrix multiplication
(OpenAI 2026b). We note that $D_*$ is the tripod's length less its effective resistance from centre to tips, which is
the conditional variance of a Gaussian free field's centre given the tips, and that the pairwise wire lengths are the
tip-to-tip resistances of the same network. On $d$ arms, two ladders part: the resistor formula $L - R_{\rm eff}$
yields the ratio $d^2/(d+1)$, which is the Fisher information in scale of the conformal family on $\mathbb R^d$ [M5],
while the sharp $d$-star shared-label rate is Zhou's quadratic mass $Q_d^*(a) = \max_{p\in\Delta_d} 4\sum_i a_i p_i(1-p_i)$
($= L - (d-2)^2 R_{\rm eff}$ when all arms are active), yielding the complete-graph tensor ratio $d^2/4$ (Zhou 2026;
Pokutta 2026; Grenfell 2026). The two ladders intersect uniquely at $d = 3$, at $9/4$, and Thomson's principle on the
star says why: Zhou's objective is the star's length less the power dissipated by arm currents whose total the simplex
fixes at $d - 2$, so it is the length less the effective resistance only when that total is one. The identities are checked
numerically on non-round hypersurfaces from their fundamental forms and intrinsic metrics alone.

## P11: A logarithm for every rigid motion: what two positions of a closed universe share in light and in gravity, and a near–far duality that only three dimensions allow

Folder: `papers/physics/P11/`. Paper: `papers/physics/P11/paper/P11.md`. Concept DOI: 10.5281/zenodo.25716953 (https://doi.org/10.5281/zenodo.25716953). Also on aiXiv 2612.11826 (https://aixiv.online/abs/2612.11826); Hexagon hexagon:2612.10673 (https://hexagonmath.org/abs/2612.10673); alphaXiv (https://www.alphaxiv.org/abs/2612.logarithm-every-rigid-motion).

Take a closed universe as one round three-sphere, the leaf, advancing through flat Euclidean four-space. The free scalar field of that four-space takes values on the leaf at each position, and an earlier paper computed the information two
positions share. Its short-distance expansion stops after three terms, and near and far separations are paired exactly.

We ask the same of light and of gravitational waves. One number decides the answer: the number of modes on the leaf, counted with zeta regularisation. We prove that it is the coefficient of a logarithm in what two positions share, and also decides whether the entropy of a single position depends on a choice of units.
The count is 0 for the scalar, 1 for light and 10 for gravitational waves. It is the number of symmetry transformations that do nothing to the field. For light that is the constant gauge
transformation. For gravity it is the ten rigid motions of flat four-space, which appear on the leaf as its ten conformal motions.

The near–far pairing holds for the scalar only, and only on a three-sphere: we prove that among the spheres in flat space of every dimension it needs $d = 3$. Its fixed point is the separation at which the temperature set by the gap equals the leaf's own temperature
$1/2\pi a$. The scale-free slope has its single minimum there, with a value given by $\Gamma(\tfrac14)$, and its Mellin transform is a symmetric product of two completed Riemann zeta functions.

## P12: Three hints, one number: DESI DR2 and the CMB against a closed universe with a fixed cosmological constant

Folder: `papers/physics/P12/`. Paper: `papers/physics/P12/paper/P12.md`. Concept DOI: 10.5281/zenodo.25716955 (https://doi.org/10.5281/zenodo.25716955). Also on aiXiv 2612.11828 (https://aixiv.online/abs/2612.11828); Hexagon hexagon:2612.10674 (https://hexagonmath.org/abs/2612.10674); alphaXiv (https://www.alphaxiv.org/abs/2612.three-hints-one-number-desi-cmb).

In kinematic selection the universe is one round three-sphere, the leaf, advancing through flat Euclidean four-space. Its cosmology has little freedom: space is closed, a positive cosmological term is required and has $w = -1$ exactly, and dark energy can evolve only through an ordinary field, whose $w$ never falls below $-1$. The DESI DR2 distances with the cosmic microwave background (CMB) lean the wrong way on every count: slightly open space, a $w$ that was below $-1$, and a neutrino mass below the floor set by oscillations.

We show that the three hints are one number. The two data sets disagree about the density of matter, by 2.2 standard deviations. To the approximation of Proposition 2 (flat space, $w = -1$, neutrinos relativistic until last scattering and non-relativistic at the BAO's redshifts, radiation's share of the distance to last scattering and changes of $r_*/r_d$ neglected), the neutrino hint is this disagreement. Lower the CMB's density of baryons and cold dark matter by 2.6 of its errors, 2.2 per cent, and the curvature hint vanishes, the neutrino mass returns to 0.06 eV, and the evolving-$w$ preference falls to noise. What is left fits as well as the DESI distances alone. So this cosmology predicts that the three hints go together; our refits lie on a line, equation (6), which the prediction says later fits should follow.

The supernovae are separate. With the offset removed, a rolling field with $w \ge -1$ supplies 72 to 90 per cent of what they gain from evolving dark energy.

The leaf's radius today is above $2.7\times10^{62}$ Planck lengths, or $1.7\times10^{62}$ with the offset removed, and the neutrino bound moves from 0.098 to 0.196 eV. Gravitational waves from inflation have $r = 16\varepsilon$, as large as the inflaton makes them. Whatever the inflaton, on every scale well inside the curvature radius their spectrum cannot rise with frequency, because that would need the same $w < -1$ that is excluded today.

## P13: What would show it wrong: fifteen tests of one leaf in flat four-space, and a new one from the first black holes

Folder: `papers/physics/P13/`. Paper: `papers/physics/P13/paper/P13.md`. Concept DOI: 10.5281/zenodo.25722579 (https://doi.org/10.5281/zenodo.25722579). Also on aiXiv 2612.11833 (https://aixiv.online/abs/2612.11833); Hexagon hexagon:2612.10682 (https://hexagonmath.org/abs/2612.10682); alphaXiv (https://www.alphaxiv.org/abs/2612.what-would-show-it-wrong-fifteen-tests).

Kinematic selection has one postulate: matter lies on its own proper-time level sets in a flat Euclidean four-space with no time in it. Its gravity has no free parameter. This paper collects what would show it wrong.

We list fifteen observations that it excludes, with the present limit on each and the experiment that comes next. They range from an open universe, or one that will fall back on itself, to a neutron electric dipole moment. We then ask what each would take down. The programme derives 57 things that standard physics assumes, and all of them rest on five parts of one stage: the closed leaf, its advance, a quarter turn, one field under one wall, and a positive measure. Section 2 traces each test to the part it would break and the other derivations that rest on that part; some have a second route as well. A neutron moment from the strong force, for example, would break the positive measure, on which the origin of the Born rule also rests.

One test is new. Here the metric is made by one scalar field, and a black hole radiates that field beside the two graviton polarisations. For a hole hot enough to emit every known particle, gravity's part comes to 1.8 per cent of theirs, twenty times what general relativity has. If non-spinning, uncharged black holes dominated the universe before the light elements formed, and the bath they left came from their evaporation alone at one reheating temperature, they left dark radiation $\Delta N_{\rm eff} = 0.053$ to $0.113$, with no new particle and nothing to adjust. General relativity with the same holes gives at most $0.006$; spinning holes could raise it to $0.01$ to $0.03$, and KS's by about the same. The present limit is $0.107$, so in KS holes heavier than about $1.3\times10^8$ g are already disfavoured.

We also correct a number that is easily misread: a hole of this kind evaporates in 0.34 of the usual time only if it is colder than every neutrino mass. For one ending today the factor is 0.89.

## P14: One light cone in four places: an expanding leaf, crossing shells, Buchdahl's bound and the translations of null infinity

Folder: `papers/physics/P14/`. Paper: `papers/physics/P14/paper/P14.md`. Concept DOI: 10.5281/zenodo.25716965 (https://doi.org/10.5281/zenodo.25716965). Also on aiXiv 2612.11829 (https://aixiv.online/abs/2612.11829); Hexagon hexagon:2612.10676 (https://hexagonmath.org/abs/2612.10676); alphaXiv (https://www.alphaxiv.org/abs/2612.one-light-cone-four-places).

In kinematic selection the universe is one round three-sphere, the leaf, advancing through flat Euclidean four-space. No measurement made on one position of the leaf can say where the next one sits. This freedom of placement is five numbers: a growth $A$ and a shift $b$ of the centre, combined in the advance $N = A - b\cdot x$ of each point.

These five numbers form a Minkowski space, although nothing in four-space is Lorentzian. We show that its light cone does the work in four places usually treated apart. A leaf advances outward at every point, as the forced advance requires, exactly when $(A, b)$ is future timelike, and then it never crosses its own past. Szekeres shells do not cross on the same condition. A uniform star exists exactly when its pair is timelike, and Buchdahl's bound is the light cone itself. At null infinity the pair is a translation, and its length is the spacetime interval. In every case the squared length is a curvature: that of the sphere rescaled by its own advance.

In a star the two parts have a meaning. Growth is the inertial density $\rho + p$ and shift is the gravitating density $\rho + 3p$. The star's speed in this space is $\beta = (1 + 3w)/3(1 + w)$ at its centre, where $w = p/\rho$: $\tfrac13$ for dust, $\tfrac12$ for radiation, $\tfrac23$ for the stiffest causal matter, $1$ at Buchdahl's bound. A universe filled with the same matter expands as $t^{1-\beta}$ while its curvature is negligible.

On a smooth round leaf, four separate principles pick the same history: the centre at rest. Mass tilts the leaf and forces matter to slip along it, and for dust around one mass, the case computed, no placement removes all the slip: with lumps the leaf is the matter's rest frame as nearly as they allow.

## P1: Charge on a closed leaf: Maxwell and gravitoelectromagnetism as one split, no net monopole or NUT charge, and why a neutral universe has three colours

Folder: `papers/physics/P1/`. Paper: `papers/physics/P1/paper/P1.md`. Concept DOI: 10.5281/zenodo.25716887 (https://doi.org/10.5281/zenodo.25716887). Also on aiXiv 2612.11813 (https://aixiv.online/abs/2612.11813); Hexagon hexagon:2612.10665 (https://hexagonmath.org/abs/2612.10665); alphaXiv (https://www.alphaxiv.org/abs/2612.charge-closed-leaf-maxwell-gem-three-colours).

Take space to be one closed three-sphere, the leaf, advancing through flat Euclidean four-space, with time obtained by
Osterwalder–Schrader reconstruction. We work out what this fixes about charge. Every two-form splits into a part with an
index along the advance and a part inside the leaf. For electromagnetism the two parts are the electric and magnetic
fields, and the reconstruction turns only the first. For the leaf's own motion they are the gravitoelectric field and
frame dragging, and the same rule, one quarter turn per step along the advance, decides which turns: the pull sits on two
steps and stays the real clock rate, and frame dragging sits on one and turns with the slip. Because the leaf is closed, Gauss's law leaves it no net electric charge, and its topology leaves it no
net magnetic monopole charge and no gravitomagnetic (NUT) charge, by one argument. A weak instanton between two
positions of the leaf creates $N_c$ quarks and one lepton per generation, with charge $N_cy_Q + y_L$. Both positions
are neutral, so $N_cy_Q + y_L = 0$: with the measured hypercharges there are three colours, and the proton's charge
cancels the electron's exactly. The same number is the trace of $B - L$ over three leaf directions and the advance. We
also give the exact vorticity identity behind frame dragging, checked against Gravity Probe B and LARES-2; the ladder
by which a closed leaf forbids charge in electromagnetism and a mass dipole in gravity; a ceiling on the energy density
of any field; and how a uniform Hopf slip can sit on a leaf. A confirmed net charge of the universe would refute the closed
leaf.

## P2: One lattice for the wall: Hurwitz quaternions, reflection-positive gauge fields and fermions on a closed leaf, and the couplings measured at the cutoff

Folder: `papers/physics/P2/`. Paper: `papers/physics/P2/paper/P2.md`. Concept DOI: 10.5281/zenodo.25716893 (https://doi.org/10.5281/zenodo.25716893). Also on aiXiv 2612.11815 (https://aixiv.online/abs/2612.11815); Hexagon hexagon:2612.10667 (https://hexagonmath.org/abs/2612.10667); alphaXiv (https://www.alphaxiv.org/abs/2612.one-lattice-wall-hurwitz-quaternions).

A physical cutoff has to do three things at once for interacting fields: keep gauge invariance, keep the positivity that
lets a Euclidean theory be reconstructed in time, and keep one speed of light for every species through loops. A sharp
momentum cut gives the photon a mass, and a lattice on space alone shifts the speed of light species by species. Among
four-dimensional lattices we prove that exactly one, the lattice of Hurwitz quaternions, has no invariant tensor through
rank four beyond those of full rotation symmetry. Its one extra tensor at rank six is totally symmetric, with or without
parity, so no operator that singles out a direction exists through dimension six, at any loop order, with nothing tuned.
The first Lorentz violation is of order $(E/\Lambda)^4$, about $10^{-35}$ at the highest cosmic-ray energies. We work on
a closed three-sphere advancing through flat Euclidean four-space, with the cutoff at
$\Lambda = \sqrt{6\pi}\,M_{\rm Pl}$. The lattice closes up on the sphere with the advance along a quaternion unit, and
$SU(N)$ gauge theory on it is reflection positive, with a unique vacuum and a gap at every radius. The overlap Dirac
fermion on the same lattice is reflection positive for $0 < M_0 < 0.58852587$: the threshold is exact at zero momentum,
and positivity holds at every momentum checked across the zone and in $SU(2)$ backgrounds. With the leaf in the sum, at
one bare mass for every particle, every quantum up to $\tfrac38$ of the cutoff, 1.6 Planck masses, has positive weight in
every gauge field, for every gauge group and representation. The wrong sign belongs to the overlap's hidden partner,
which stays virtual: a real one comes only in a pair, made inside its own horizon. Positivity at every energy is not
claimed; it is known for no Ginsparg–Wilson operator in a gauge field. Precision electrodynamics is unchanged at
any measurable level. The gauge couplings and the Higgs quartic at the cutoff are measured inputs, and we give their
values. The size of the Yang–Mills gap on a large leaf is left open.

## P4: Strong CP without an axion: $\bar\theta = 0$ from a positive Euclidean measure, no elementary pseudoscalar, and the smallest instanton

Folder: `papers/physics/P4/`. Paper: `papers/physics/P4/paper/P4.md`. Concept DOI: 10.5281/zenodo.25716897 (https://doi.org/10.5281/zenodo.25716897). Also on aiXiv 2612.11817 (https://aixiv.online/abs/2612.11817); Hexagon hexagon:2612.10668 (https://hexagonmath.org/abs/2612.10668); alphaXiv (https://www.alphaxiv.org/abs/2612.strong-cp-without-axion-positive-measure).

The strong force could violate CP through an angle $\bar\theta$, and the neutron's electric dipole moment says that it does
not, to one part in $10^{10}$. Quantum field theory allows any value. We work where space is flat Euclidean four-space, matter
sits on a closed three-sphere advancing through it, and time is obtained by Osterwalder–Schrader reconstruction. Field
configurations of the four-space are then the physical objects and their weights are probabilities. Reflection positivity,
which reconstruction needs, holds at every $\bar\theta$. Positivity of the weights does not: with the weak force switched off
it holds only at $\bar\theta = 0$. We prove this at a finite cutoff, for overlap quarks on the Hurwitz lattice, in every
gauge field and for every positive Higgs profile. The Kobayashi–Maskawa phase survives, since it enters only through the
weak force. The same condition removes every elementary pseudoscalar that couples to $F\tilde F$ or whose value turns the phase of the
quarks' determinant: the Peccei–Quinn field of the KSVZ and DFSZ axions, and the CP-odd Higgs particle of a second doublet.
A field whose turns cancel between quarks is allowed, and does nothing for strong CP. Composite ones such as
the neutral pion are untouched, and the cosmic microwave background's isotropic polarisation rotation is zero. Weak
interactions feed back $\bar\theta \approx 10^{-16}$, so the neutron's moment should be near $10^{-32}$ to
$10^{-31}\,e$ cm. For induced gravity, a self-dual instanton carries no classical stress and its trace anomaly softens the
gravitational kernel, which stays positive at the instanton's centre only if its size exceeds $(24b)^{1/4}/\Lambda$, about four
lattice spacings ($0.93$ Planck lengths for pure $SU(3)$). The wall's lattice sets a second, lower floor: an instanton smaller
than about two thirds of a spacing, $0.16$ Planck lengths, has no zero mode and carries no winding, at every value of the
overlap's mass parameter that the wall allows; that floor is higher towards the bottom of the range.

## P5: Neutrinos on a closed leaf: one length for every oscillation phase, no net CP asymmetry from heavy partners, and the mass sum in a closed universe

Folder: `papers/physics/P5/`. Paper: `papers/physics/P5/paper/P5.md`. Concept DOI: 10.5281/zenodo.25716902 (https://doi.org/10.5281/zenodo.25716902). Also on aiXiv 2612.11819 (https://aixiv.online/abs/2612.11819); Hexagon hexagon:2612.10669 (https://hexagonmath.org/abs/2612.10669); alphaXiv (https://www.alphaxiv.org/abs/2612.neutrinos-closed-leaf-one-length).

We ask what a geometric base fixes about neutrinos when their masses and mixings are measured inputs. Space is a closed
three-sphere advancing through flat Euclidean four-space, and time is obtained by Osterwalder–Schrader reconstruction.

First, the oscillation phase. The four-space kernel of a massive field between two static lines is $e^{-\kappa L}/4\pi L$, with
$\kappa$ the hypotenuse of frequency and mass, and it turns into $e^{ipL}/4\pi L$. No trajectories enter, so the old factor of two
cannot arise. In any gravitational field the phase difference is $-\tfrac12\Delta m^2$ times one length, the affine length of the
light ray: $L/E$ in flat space, an integral of the light-focusing factor in a star, and a finite length to the edge of the
observable universe.

Second, CP. The base's premise, that field configurations carry real positive weights once the weak force is switched off,
already sets the strong angle to zero. Applied to a seesaw, the premise holds when $Y^\dagger Y$,
the one combination of the couplings that the weight sees, is real. Every CP-odd part of the weight vanishes when the
couplings are real up to CP parities, and outside that class it does not vanish at any coupling computed. Heavy-neutrino
decay, summed over flavours, then leaves no matter excess. Flavour by flavour it can, so flavoured leptogenesis stays open.

Third, the masses. Closed curvature and neutrino mass shorten the distance to the microwave background together, so a
closed universe tightens the bound on the mass sum. DESI DR2 with Planck's distance priors gives 0.195 eV when flat and
0.167 eV averaged over closed ones. A large leaf looks flat, and there the base shares flat $\Lambda$CDM's limits.

## P8: The entropy of a leaf is the charge of its dilation: an area law from the first moment of the mass, the sign of clumping, and a first law for stars at rest

Folder: `papers/physics/P8/`. Paper: `papers/physics/P8/paper/P8.md`. Concept DOI: 10.5281/zenodo.25716926 (https://doi.org/10.5281/zenodo.25716926). Also on aiXiv 2612.11822 (https://aixiv.online/abs/2612.11822); Hexagon hexagon:2612.10670 (https://hexagonmath.org/abs/2612.10670); alphaXiv (https://www.alphaxiv.org/abs/2612.entropy-leaf-charge-of-advance).

Take space to be one closed three-dimensional hypersurface, the leaf, advancing along its normal through flat Euclidean
four-space. Its curvature integrals carry an entropy $S$, given by the area law, an energy $E$ and a temperature $T$. We ask what matter does
to them.

On a leaf at rest, of any shape, $S = 2\pi\int h\rho\,dV$, where $\rho$ is the energy density and $h = X\cdot\nu$ the signed distance from the origin to
the tangent hyperplane. The integral is the charge of the dilation, the matter's energy carried along the dilation's normal speed $h$, and on the round leaf
the dilation is the advance; read this way the law has Wald's form, with a change of scale in place of a horizon's boost.
Moving the leaf by $\varphi$ along its normal costs $\delta S = 4\pi\int\varphi\rho\,dV$, and empty space costs nothing.

For a small dent, clumping matter changes the entropy by its gravitational self-energy over the temperature, $E_G/T$, times a number that depends only
on what is held fixed: $-1$ at fixed energy, $+1$ at fixed volume, $+2$ at fixed enclosed four-volume, and in every case $\Delta E = T\Delta S + E_G$, to
leading order. At fixed energy the result is exact at every size for a convex leaf, with $E_G = \tfrac12(E - 2TS)$. That settles an old puzzle about the sign.
The number $E_G/T$ stays the same as the leaf advances, so a leaf never forgets a dent.

For uniform stars of one mass at rest, compared at different radii, $dE = T\,dS$ exactly, with $T$ the temperature of the star's own cap of the leaf,
and $E$ rises by twice the binding energy. Dust in free fall is different: its leaf's energy barely changes, and the entropy of the leaf around it falls
slightly, while the whole leaf's advance gains far more. The entropy of the stars at rest is there once the matter is brought to rest and its binding
energy has left; how it arrives, through shocks or radiation, is not computed here.

## P9: CPT and spin–statistics from the turns of a square: two theorems at finite lattice spacing, and exact CPT at an ultraviolet wall

Folder: `papers/physics/P9/`. Paper: `papers/physics/P9/paper/P9.md`. Concept DOI: 10.5281/zenodo.25716947 (https://doi.org/10.5281/zenodo.25716947). Also on aiXiv 2612.11824 (https://aixiv.online/abs/2612.11824); Hexagon hexagon:2612.10672 (https://hexagonmath.org/abs/2612.10672); alphaXiv (https://www.alphaxiv.org/abs/2612.cpt-spin-statistics-turns-of-square).

CPT symmetry and the link between spin and statistics are proved in relativistic field theory from Lorentz boosts, continued to complex values. A
physical short-distance cutoff breaks the boosts. What happens to the two theorems there?

In flat Euclidean four-space, with time obtained by reflection-positive reconstruction, neither needs a boost. Each needs one turn in a plane that contains the
direction to be continued to time. If the measure is invariant under a half turn, the half turn followed by the reflection is an antiunitary symmetry of the
reconstructed theory. It commutes with the transfer matrix, keeps momentum and reverses charge. That is CPT. If the measure is invariant under a quarter turn, a field
that changes sign under the full turn must be a fermion, and one that does not must be a boson. The proofs take a few lines and hold at finite lattice spacing,
with interactions, for every spin.

We apply them to a programme in which space is a closed three-sphere advancing through flat four-space, with a physical cutoff. On its lattice, the Hurwitz quaternions, both
turns are exact. So CPT holds at the cutoff itself although boosts do not, every CPT-odd term is absent at every dimension, and every correlator of a particle
equals its antiparticle's by the lattice's symmetry alone, so their masses are equal wherever the reconstruction gives states. With the leaf in the sum every fermion quantum up to $\tfrac38$ of the cutoff has positive weight in every gauge field. A known way for chiral gauge theories to lose CPT needs a loop in space that cannot be shrunk, and a
three-sphere has none.

A particle and an antiparticle that differ in mass, at any precision, would refute the programme.

## S6: One sphere in thirteen fields: Branson's operators, three involutions, and the coincidences of three dimensions in four

Folder: `papers/physics/S6/`. Paper: `papers/physics/S6/paper/S6.md`. Concept DOI: 10.5281/zenodo.25304500 (https://doi.org/10.5281/zenodo.25304500). Also on aiXiv 2612.06100 (https://aixiv.online/abs/2612.06100); Hexagon hexagon:2612.03137 (https://hexagonmath.org/abs/2612.03137); alphaXiv (https://www.alphaxiv.org/abs/2612.one-sphere-thirteen-fields-branson-operators).

A closed hypersurface in flat four-space, and above all the round three-sphere, can be read in many fields at once:
Riemannian geometry and general relativity, quantum field theory, Bohmian mechanics, Liouville theory and log-gases,
thermodynamics, information theory, number theory, twistors, optimal transport, contact geometry and fluids, quantum
channels and kinematic space, and elasticity and topological phases. A programme built on such a hypersurface records
these readings in a matrix of 37 objects by 13 fields, 481 cells, every one with a reading; each cites the check that computes it or
the result it reads, or is marked as a lead. This note explains why the matrix holds together. Three reasons carry most of it. First, one operator: on
the unit three-sphere every rotation-invariant operator is a function of $B = \sqrt{-\Delta + 1}$, whose spectrum is
the integers $n$ with multiplicity $n^2$, and the flat ambient fixes which functions appear, because its Green functions
of $\Delta$ and $\Delta^2$ restrict to Branson's $(2P_1)^{-1}$ and $(4P_3)^{-1}$, with $P_1 = B$ and
$P_3 = B(B^2 - 1)$. So the regularised spectral sums of the rows are values of Riemann's zeta function and its
derivatives, and the translations of four-space are the one kernel shared by the sphere's three classical second
variations. Second, three involutions, each with a fixed locus
the matrix keeps returning to: the inversion through the unit sphere, which is Penrose's twistor conjugation and an
anti-contactomorphism; the Gauss map's exchange of the shape operator and the radii of curvature, which exchanges the
hypersurface's energy and entropy; and the modular exchange $\tau \leftrightarrow \pi^2/\tau$ of what two spheres share.
Third, the dimension: a three-dimensional hypersurface in four dimensions is where Gauss's equation has as many
equations as unknowns, where the Einstein tensor is the adjugate of the shape operator, where total scalar curvature is
linear in the support function, where $\mathfrak{so}(4)$ splits into two copies of $\mathfrak{so}(3)$, where $\Delta^2$
has a logarithmic kernel and the 2-form star is scale-free, where the conformal Fisher coefficient $d^2/(d+1)$ meets
three $(d/2)^2$ ladders — the square of the sphere's half mean curvature, the sharp spherical Heisenberg–Cramér–Rao
bound and the complete-graph tensor exponent — where the Dirichlet-to-Neumann half-sum's first heat coefficient vanishes
for every shape, and where the Hurwitz lattice lives. We check each coincidence, and say which facts the matrix uses
that hold in every dimension.

## S7: As many ways to tilt as to turn: what only three dimensions in four can do

Folder: `papers/physics/S7/`. Paper: `papers/physics/S7/paper/S7.md`. Concept DOI: 10.5281/zenodo.25583135 (https://doi.org/10.5281/zenodo.25583135). Also on aiXiv 2612.09692 (https://aixiv.online/abs/2612.09692); Hexagon hexagon:2612.06804 (https://hexagonmath.org/abs/2612.06804); alphaXiv (https://www.alphaxiv.org/abs/2612.tilt-turn-three-dimensions-in-four).

A hypersurface of dimension $n$ in flat $E^{n+1}$ has two kinds of rotation at each point: turns within it, $\binom n2$ of them, and tilts of
its normal, $n$ of them. The two numbers are equal only at $n = 3$. We show that many facts known separately to be special to three dimensions
in four are this equality, read in three ways. A direction has one plane across it, so the Einstein tensor is minus the adjugate of the shape
operator and Gauss's equation has as many equations as unknowns. A plane leaves one direction over, so total scalar curvature is linear in the
support function, and Einstein's action for a conformally round metric is its mass plus the Fisher information of its scale factor. And four is
two and two, so $\mathfrak{so}(4)$ splits, the three-sphere is a group, and light has two helicities. We add a theorem that holds in every
dimension: for a closed hypersurface of $E^{n+1}$, the mean of the interior and exterior Dirichlet-to-Neumann maps has no $t^{-1/2}$ term in the
heat trace of its square, whatever the shape, because the flat Green function has no logarithm. At $n = 3$ the missing term is the first
curvature term. In a curved four-manifold, with operator $-\Delta + V$, that term is the integral of $\bar R/6 - V$ over the hypersurface: it does not see
how the hypersurface is bent, and it vanishes for the conformal Laplacian. Finally we run one theory of induced gravity on a round leaf in $E^{d+1}$, for every $d$, and find that its action and its
energy give the same Newton constant at $d = 3$ and at no other $d$. In the same theory the tension's potential on the leaf's history, $\sqrt{\det\gamma}\,\mathrm{tr}\,\gamma^{-1}$, equals
$\mathrm{tr}\,\gamma$ to second order about the flat metric exactly when the history has four dimensions.

