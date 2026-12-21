# Kinematic Selection II — Mathematical Appendix

### Explicit derivations for the embedding rule

**J. Thrussell**
*Independent researcher. Version 2 — July 2026.*
*Zenodo: shares the DOI of Paper II, [10.5281/zenodo.20946777](https://doi.org/10.5281/zenodo.20946777).*

*This appendix is not freestanding: it accompanies Paper II and gives the explicit calculations underwriting its §3–§11 — the induced metric of a radial graph and its expansion, the two traceless tensors, the first-order embedding boundary, the resolution of the scalar Codazzi obstruction, and the gravitational-wave corrugation. Everything is standard differential geometry applied to the leaf; no new mathematics is claimed. Notation matches Paper II. Version note (v2): test citations added at A.2 (the Bianchi exclusion and the radial-graph embedding); the possible bound on the tensor-to-scalar ratio at A.6 is retired, following Paper IV §5.*

---

## A.1 Conventions

The leaf is a three-manifold. The unit round three-sphere $S^3$ is the homogeneous reference, with intrinsic metric $\gamma_{ij}$, embedded in flat $\mathbf{E}^4$ as the unit hypersurface with position vector $\hat n$ and unit (radial) normal $\hat n$. The tangent basis is $e_a = \partial_a \hat n$, so that

$$e_a \cdot e_b = \gamma_{ab}, \qquad e_a \cdot \hat n = 0, \qquad \hat n \cdot \hat n = 1, \qquad \partial_j \hat n = e_j .$$

$\nabla$ is the Levi-Civita connection of $\gamma$. Throughout, *conformal* means proportional to $\gamma$, and *gauge* means a Lie derivative of $\gamma$ along a tangential vector field — an intrinsic diffeomorphism, which changes coordinates but not geometry.

---

## A.2 The radial-graph induced metric

Push the sphere out along its normal by a function $f$ over $S^3$:

$$X(\theta) = (1+f)\,\hat n, \qquad f : S^3 \to \mathbb{R}, \quad 1+f > 0 .$$

Differentiating, $\partial_i X = (\partial_i f)\,\hat n + (1+f)\,e_i$. Contracting two such tangent vectors and using $e_i\cdot e_j = \gamma_{ij}$, $e_i\cdot\hat n = 0$, the induced metric is exact, to all orders in $f$:

$$\boxed{\,g_{ij} = (1+f)^2\,\gamma_{ij} + \partial_i f\,\partial_j f\,}\tag{A1}$$

**Criterion.** A three-metric is realisable in $\mathbf{E}^4$ as a radial graph over $S^3$ if and only if it has the form (A1). Any such surface is an immersion wherever (A1) is non-degenerate, and it satisfies the Gauss and Codazzi equations automatically, being a genuine surface. The cosmological cases that matter are all radial graphs: the round sphere ($f=0$); the Schwarzschild, Lemaître–Tolman–Bondi, and axisymmetric slices (spherical or axisymmetric $f$); and any small scalar perturbation. The anisotropic homogeneous (Bianchi) geometries are *not* of the form (A1) — they carry order-one shear rather than a radial push — and are excluded (test 47), leaving the round $S^3$ as the homogeneous shape (test 58).

**Expansion.** Expanding (A1) in powers of $f$,

$$g_{ij} = \gamma_{ij} + 2f\,\gamma_{ij} + \big(f^2\,\gamma_{ij} + \partial_i f\,\partial_j f\big) + \cdots$$

- First order in $f$: $\;2f\,\gamma_{ij}$ — pure conformal.
- Second order in $f$: a trace part $\big(f^2 + \tfrac13|\partial f|^2\big)\gamma_{ij}$ (fixed by the trace), and a traceless part

$$\text{traceless part of } g^{(2)} = \operatorname{tracefree}(\partial_i f\,\partial_j f).\tag{A2}$$

Equation (A2) is the load-bearing line for the scalar sector: the second-order traceless part of a genuine radial graph is exactly $\operatorname{tracefree}(\partial f\,\partial f)$, not zero.

---

## A.3 The two traceless tensors

Two symmetric traceless tensors appear, and they must not be conflated.

**(A) Scalar-locked shear, $\operatorname{tracefree}(\partial_i f\,\partial_j f)$.** When the leaf breathes in and out by the scalar $f$, the surface tilts and a traceless piece appears in the metric — but it is completely determined by $f$, being quadratic in $\partial f$. It is not an independent degree of freedom, and it embeds: it is part of the radial-graph metric, the second-order term (A2).

**(B) Genuine tensor mode, $h^{TT}_{ij}$ (transverse-traceless).** An independent shear — one transverse direction stretched, another squeezed, produced by no normal push. This is a gravitational wave. It is not in the radial-graph family and is excluded from the native sector (A.4).

Both are traceless. Merging them is what makes a non-obstruction look fatal and a real boundary look like a paradox: (A) is allowed and is a by-product of a scalar; (B) is excluded and is an independent wave.

---

## A.4 The first-order embedding boundary

Take the most general first-order codimension-one deformation of $S^3$, $X = \hat n + \varepsilon V$, with $V$ an arbitrary $\mathbf{E}^4$ vector field. Decompose it into normal and tangential parts, $V = v_N\,\hat n + c^a e_a$. The induced-metric perturbation is, exactly,

$$\delta g_{ij} = e_i\cdot\partial_j V + e_j\cdot\partial_i V = 2\,v_N\,\gamma_{ij} + (\nabla_i c_j + \nabla_j c_i).\tag{A3}$$

*Derivation.* For the normal part, $e_i\cdot\partial_j(v_N \hat n) = (\partial_j v_N)(e_i\cdot\hat n) + v_N(e_i\cdot\partial_j\hat n) = v_N\,\gamma_{ij}$, since $e_i\cdot\hat n = 0$ and $\partial_j\hat n = e_j$. Symmetrising in $i,j$ gives the conformal term $2v_N\gamma_{ij}$. For the tangential part, $e_i\cdot\partial_j(c^a e_a) = \nabla_j c_i$, using the connection identity $\Gamma_{i,ja} + \Gamma_{a,ji} = \partial_j\gamma_{ia}$; symmetrising gives the gauge term $\nabla_i c_j + \nabla_j c_i$.

So the achievable first-order perturbations are exactly a conformal piece plus a gauge piece, and nothing else. Fitting a general first-order perturbation to the two-parameter form (A3) leaves a residual, after removal of the conformal and gauge parts, of order $10^{-124}$ (test 60). In the language of the York decomposition, the space of realisable first-order intrinsic perturbations is

$$\{\text{conformal}\} \oplus \{\text{gauge}\} = \{\text{all trace}\} \oplus \{\text{all longitudinal}\}.$$

The orthogonal complement of trace-plus-longitudinal is precisely the transverse-traceless sector. Therefore

$$\boxed{\,h^{TT}\ \text{is not realisable as a first-order codimension-one deformation of } S^3.\,}\tag{$\bigstar$}$$

The boundary is on the mode *type*, not the mode number: every scalar (conformal) mode embeds, at any multipole $\ell$; no tensor mode does. This is the geometric origin of the native/inherited split — scalar native, tensor and vector inherited — and it is the same rule as the homogeneous Bianchi exclusion (non-conformal shear cannot embed), now stated at first order in amplitude. One selection rule holds at all amplitudes: the intrinsic geometry of the leaf is conformal, shear-free, relative to the round $S^3$.

*Flat-background sharpening.* For a locally flat background the background second fundamental form vanishes, so the normal push contributes nothing at first order and the achievable set is gauge-only: a flat leaf cannot even breathe at first order, because breathing is a curvature effect of the sphere.

---

## A.5 The scalar Codazzi obstruction is an ansatz artefact

A purely conformal second-order metric, $g = (1 + 2f)\,\gamma$ — that is, the traceless part of $g^{(2)}$ set to zero — is not the induced metric of any surface in $\mathbf{E}^4$. By (A2) a real radial graph has traceless part $\operatorname{tracefree}(\partial f\,\partial f)$, not zero. Fed the conformal stand-in, the Codazzi equations do not close: eight components fail to vanish (test 57). Restoring the correct traceless part,

$$\text{traceless part of } g^{(2)} = \operatorname{tracefree}(\partial_i f\,\partial_j f),$$

cancels every Codazzi component (test 57). There was never a scalar obstruction; the apparent one came from a metric that no embedding has. Embedding tests must use the genuine induced-metric form (A1)–(A2), not a convenient conformal substitute.

---

## A.6 The gravitational-wave corrugation

A gravitational wave is a genuine tensor mode, case (B), so by ($\bigstar$) it is not a smooth first-order intrinsic deformation of the leaf. Where it appears in the metric is gauge-dependent, with two extremes — the same physical wave, related by an explicit coordinate transformation (test 62).

**Brinkmann (pp-wave) gauge,** adapted to the null propagation direction:

$$ds^2 = H(u,x,y)\,du^2 - 2\,du\,dv + dx^2 + dy^2 .$$

The transverse three-metric is flat; all curvature sits in the lean $g_{uu}$, with $R_{uiuj} = -\tfrac12\,\partial_i\partial_j H$ and the vacuum condition $(\partial_{xx}+\partial_{yy})H = 0$, solved by

$$H = A_+(u)\,(x^2 - y^2) + A_\times(u)\,(2xy),$$

two harmonic modes, free functions of the retarded time $u$ (propagation at $c$). The polarisation count, two, is inherited from general relativity and accommodated geometrically (test 61).

**Rosen / transverse-traceless gauge,** comoving with free test masses (fixed $X,Y$, with $g_{tt}=-1$ so that coordinate time equals proper time): the transverse three-metric is $(1+2\alpha)\,dX^2 + (1+2\beta)\,dY^2$, transverse-traceless when $\beta = -\alpha$, with zero lean — the entire wave lives in the intrinsic three-metric (test 62).

**Which one is the leaf.** The leaf is the matter proper-time slice. A mass at fixed comoving coordinates sits at fixed Rosen $(X,Y)$, but at moving Brinkmann $x = a(u)X$; the proper-time slice is therefore the Rosen/TT one. So the leaf carries the tensor part of the wave in its intrinsic three-metric — it does not stay flat. (Brinkmann's flat-transverse picture is a valid description of the same wave in a non-comoving slicing; it is simply not the slice the framework uses.)

**Why the embedding does not break.** A transverse-traceless three-metric has no smooth small-deformation codimension-one embedding, by ($\bigstar$). But by the Nash–Kuiper theorem it embeds at $C^1$ regularity as a finite-bending corrugation, and convex-integration scaling gives

$$\text{corrugation slope} \;\sim\; \sqrt{\text{strain}}.\tag{A4}$$

Numerically, a LIGO-band strain $h\sim 10^{-21}$ gives a slope of order $3\times10^{-11}$, negligible; primordial tensors at $r\sim 0.06$, with $h\sim\sqrt{r A_s}\sim 10^{-5}$, give a slope of order $3\times10^{-3}$, the rough size of the wrinkle budget. So the leaf is $C^{1,\alpha}$: a smooth scalar (radial-graph) shape carrying tiny tensor corrugations, the scalar shape being the smooth $C^2$ content and the gravitational wave the $C^1$ corrugation content, the two on opposite sides of the Nash–Kuiper threshold.

**Consequence.** The wrinkle budget has two contributors, and the tensor one dominates: the scalar second-order residual gives a slope of order $5\times10^{-5}$, while primordial tensors give of order $3\times10^{-3}$, scaling with the tensor-to-scalar ratio $r$. Earlier versions read a finite budget as a possible upper bound on $r$; Paper IV §5 retires that reading — a Nash–Kuiper corrugation realizes any strain at $C^1$, so there is no finite regularity ceiling to bound against, and an imposed slope ceiling going as $r^{1/4}$ is in any case too flat to compete with the direct measurement of $r$. What remains (test 59) is a definite, small predicted second-order corrugation, not a constraint; the transfer that fixes its amplitude is pinned in Paper V.

---

## A.7 Summary and check map

The selection rule, at all amplitudes: the leaf's intrinsic geometry is conformal, shear-free, relative to the round $S^3$. Scalar (density) structure is native and embeds as a smooth radial graph, carrying its locked second-order shear $\operatorname{tracefree}(\partial f\,\partial f)$; independent shear — Bianchi at order one, gravitational waves at first order — is excluded from the native sector. The excluded tensor content is inherited from general relativity and, for waves, accommodated as tiny $C^1$ corrugations of slope $\sqrt{\text{strain}}$, within the $C^{1,\alpha}$ regularity the framework already accepts.

| Result | Equation | Check |
|---|---|---|
| Radial-graph induced metric, exact; second-order traceless part | (A1), (A2) | test 58 |
| Two traceless tensors (scalar-locked vs genuine TT) | A.3 | tests 57, 60, 62 |
| First-order boundary: conformal + gauge only; TT excluded | (A3), ($\bigstar$) | test 60 |
| Scalar Codazzi obstruction is an ansatz artefact | A.5 | test 57 |
| Gravitational wave in Brinkmann gauge: flat transverse, two polarisations in the lean | A.6 | test 61 |
| Proper-time leaf is Rosen/TT: carries the tensor part | A.6 | test 62 |
| Corrugation slope $\sim\sqrt{\text{strain}}$; budget tensor-dominated | (A4) | tests 59, 62 |

---

*Mathematical appendix to Paper II. The body of Paper II states these results in context; this appendix gives the explicit steps. Comments and corrections are welcome.*
