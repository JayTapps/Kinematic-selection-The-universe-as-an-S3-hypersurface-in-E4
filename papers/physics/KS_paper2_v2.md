# Kinematic Selection II — What Can Be a Leaf

### The embedding rule for the spatial universe, and the geometries it forbids

**J. Thrussell**
*Independent researcher. Version 2 — July 2026.*
*Zenodo, concept DOI (all versions): [10.5281/zenodo.20946777](https://doi.org/10.5281/zenodo.20946777). The mathematical appendix shares this DOI.*

*Companion to Paper I ([10.5281/zenodo.20946486](https://doi.org/10.5281/zenodo.20946486)), which states the postulate and the consequences forced directly by it. This paper works out the one constraint the postulate places on the shape of the universe — that the spatial geometry be realisable as a surface of flat Euclidean four-space — and derives what that constraint allows and forbids. Paper III ([10.5281/zenodo.20947189](https://doi.org/10.5281/zenodo.20947189)) covers horizons and boundaries. No equation of general relativity, special relativity, or quantum field theory is modified.*

*Version note (v2, July 2026). Citation and phrasing repairs; no result of v1 is withdrawn. The homogeneous classification is stated through the det M condition it uses; the hyperbolic exclusion is given as the pointwise algebraic impossibility already implicit in that condition, with Cartan as the classical reference rather than the proof; the do Carmo–Lima hypotheses are stated explicitly where the topology exclusion leans on them; "no free degrees of freedom" is sharpened to "no physical degrees of freedom," matching Paper IV §3 (the C¹ realization multiplicity is unobservable, not absent); and the flat-patch statement of §9 is tightened so it cannot be read as a claim about the leaf's global shape. The realization and regularity of the corrugation, and the second-order calculation, are carried out in Paper IV; the transfer and the residual-shear numbers are pinned in Paper V. The possible bound on the tensor-to-scalar ratio noted in Appendix A.6 is retired in Paper IV §5.*

---

## Abstract

The postulate of Paper I makes the observable universe a three-dimensional surface — a leaf — advancing through flat Euclidean four-space, E⁴. That is a condition on the shape of space, because not every three-geometry can be a surface of E⁴. This paper works the condition out. It is the framework's selection rule: some geometries can be a leaf and some cannot, and the ones that cannot are statements about what the universe is not.

The machinery is classical. A surface in E⁴ carries a second fundamental form — its extrinsic curvature — and at codimension one the Gauss equation fixes that curvature algebraically from the leaf's own intrinsic geometry, K = cof(M)/√det M with M the curvature operator, subject to det M ≥ 0. Codazzi is then an integrability condition and Bonnet's theorem fixes the surface up to a rigid motion. One consequence matters throughout: the embedding has no physical degrees of freedom, so it is non-dynamical — and this is forced by codimension one in a flat bulk, not assumed.

From this the exclusions follow. The homogeneous universe must be closed, with round-S³ spatial sections; an open (hyperbolic) universe has no surface realisation in E⁴ even on a patch, and the anisotropic (Bianchi) homogeneous geometries carry order-one shear that is not of the embeddable form. Spatial topology is simply connected — no three-torus, no lens space at all scales. At the level of small structure the rule sharpens: the most general first-order deformation of the sphere is conformal plus a gauge change, and nothing else, so the leaf's native deformations are scalar and the transverse-traceless (tensor) sector is excluded. This is the geometric origin of the split between a native scalar sector and an inherited tensor sector. A gravitational wave is therefore not a smooth deformation of the leaf; it is inherited from general relativity and rides on the leaf as a finite-bending C¹ corrugation, a wrinkle whose slope goes as the square root of the strain. The leaf is a smooth scalar shape carrying tiny tensor wrinkles. One number is left open — the amplitude of the primordial corrugation on the closed background — and if a finite corrugation budget is real it would bound the tensor-to-scalar ratio; settling it needs a full second-order calculation, which is ongoing.

---

## 1. The question

Paper I took two changes to the existing physics — time as an ordinary Euclidean direction, and a one-way advance through the fourth direction — and followed the consequences forced directly by them. One of those consequences was held back for this paper because it needs real machinery: the postulate asks that the spatial geometry of the universe actually *be* a three-dimensional surface of E⁴.

The question "can this three-geometry sit inside flat four-space as a hypersurface?" has a definite answer, and for many geometries the answer is no. A round sphere can. A saddle-shaped hyperbolic space cannot, not even on a small patch. A flat three-torus cannot, as a whole. The condition sorts geometries into those that can be a leaf and those that cannot, and that sorting is the framework's selection rule. Where standard cosmology takes the shape and topology of space as things to be measured and put in by hand, the framework forbids some of them.

The exclusions are stated in §2 and derived in §3–§11; §10–§11 work out where gravitational waves go. The mathematics is standard differential geometry; its use as a condition on cosmology is the new element.

---

## 2. What is forbidden

The rule forbids the following. Each is a statement standard cosmology does not make, and each could be refuted by observation. The rest of the paper derives them.

1. **An open universe.** Hyperbolic (k < 0) spatial geometry has no isometric realisation as a surface of E⁴, even locally. The homogeneous universe is closed, with round-S³ sections; flat is the marginal boundary case.
2. **An anisotropic homogeneous universe.** The Bianchi geometries carry order-one shear, which is not of the embeddable form. The homogeneous shape is isotropic; the framework cannot hold a persistent large-scale shear.
3. **Non-trivial compact spatial topology.** Among compact spatial geometries only the simply-connected round S³ can be a surface of E⁴. No three-torus, no lens space, at any scale.
4. **Native tensor modes.** The leaf's own deformations are scalar (conformal); an independent transverse-traceless mode is not realisable as a deformation of the leaf. The leaf's native gravitational degrees of freedom are scalar; the tensor sector — gravitational waves — is inherited from GR and carried as corrugations, not as smooth shape.

And one open quantitative item, stated as such:

5. **A residual corrugation amplitude.** Because the tensor sector rides as a corrugation, the leaf carries small-scale wrinkles whose slope goes as the square root of the strain. If the corrugation budget is finite and real, it bounds the primordial tensor-to-scalar ratio. The amplitude is not yet pinned down.

---

## 3. The embedding machinery: the second fundamental form, and why the embedding is non-dynamical

A leaf with structure on it is curved, and a curved surface in E⁴ has a **second fundamental form** K — its extrinsic curvature, the second derivative of the embedding map, the rate at which the surface bends away from its tangent plane in the one direction normal to it. At codimension one there is exactly one normal direction, so K is a single symmetric tensor and there is no normal bundle to carry anything else: the entire extrinsic geometry of the leaf is this one object.

K is not independent of the leaf's intrinsic geometry. The **Gauss equation** ties them. In three dimensions the intrinsic curvature is carried by the symmetric operator M (the matrix of sectional curvatures in an orthonormal frame), which is built from the Einstein tensor as M = −G, and Gauss reads

$$M = \mathrm{cof}(K), \qquad \det M = (\det K)^2 \ge 0, \qquad K = \frac{\mathrm{cof}(M)}{\sqrt{\det M}}.$$

So the second fundamental form is fixed, algebraically, by the leaf's own intrinsic geometry — up to the overall sign that says which way the normal points. The condition det M ≥ 0 is the requirement that a real K exists at all: it is the **Gauss existence condition**, and where it fails, no surface of E⁴ has that intrinsic geometry. The **Codazzi** equations are then the integrability condition that lets the local solutions for K patch into one consistent surface, and **Bonnet's theorem** (the fundamental theorem of surfaces) says that once K is fixed and Gauss and Codazzi hold, the surface is determined up to a rigid motion of E⁴.

The recipe holds against direct checks. For an arbitrary surface-of-revolution profile with free bending, the Gauss and Codazzi residuals vanish identically and cof(M)/√det M returns K to machine precision (test 44). On the Einstein tensors of real anisotropic cosmological models, the round trip G → M = −G → K = cof(M)/√det M → G′ = Gauss(K) returns the original to a residual of order 10⁻¹⁵, independent of the sign branch, and where det M < 0 there is no real K, so the criterion does not manufacture an embedding that is not there (test 51). Against closed-form anchors the constant-curvature ladder and the Schwarzschild (Flamm) slice come back exactly (test 52).

This is what it means to say the embedding is non-dynamical, and that this is forced. There is no action to write down and nothing to vary, because at codimension one in a flat bulk the embedding has no physical degrees of freedom: the intrinsic geometry is inherited from general relativity, Gauss fixes the second fundamental form from it, and Codazzi and Bonnet fix the rest. (Paper IV §3 sharpens this: beneath the smooth shape there is a C¹ realization multiplicity from the corrugation construction, but it is unobservable — no measurement of the spacetime metric sees it — so it is no physical freedom, not an absence of freedom.) The on-leaf dynamics — general relativity and quantum field theory — live in the intrinsic metric and its own evolution, which are inherited; the embedding adds the requirement that this geometry be a surface of E⁴, and reads its extrinsic curvature off it, but introduces no new propagating thing. It is what codimension one in a flat bulk leaves, and it is why the framework has exactly one constant of its own (the tension, Paper I §6) and no equation of motion.

The leaf does carry its full extrinsic curvature — its second fundamental form — wherever it is curved, and where it has to bend sharply (the gravitational-wave sector, §10) that curvature becomes large. What is fixed is that this curvature is determined by the intrinsic geometry, rather than being an independent field with its own dynamics.

---

## 4. The radial-graph form, and the homogeneous shape

For the homogeneous universe and for structure on it, the useful description is a **radial graph** over the sphere. Push a unit round S³ out along its normal by a function f defined over the sphere, X = (1 + f) n̂. The induced metric is then exact, to all orders in f,

$$g_{ij} = (1+f)^2 \gamma_{ij} + \partial_i f\,\partial_j f, \tag{1}$$

with γ the round metric (test 58). A three-geometry can be realised as a radial graph over S³ exactly when its metric takes this form. This is the working criterion for the rest of the paper.

For the **homogeneous** universe the classification is immediate. Each maximally symmetric geometry has curvature operator M proportional to the identity, M = (k/a²)·I, so its determinant carries the sign of the spatial curvature k, and the Gauss existence condition det M ≥ 0 sorts them:

$$\text{closed } S^3:\ \det M = +\tfrac{1}{a^6} > 0\ \text{(embeds)} \qquad \text{flat } \mathbb{E}^3:\ \det M = 0\ \text{(marginal)} \qquad \text{open } \mathbb{H}^3:\ \det M = -\tfrac{1}{a^6} < 0\ \text{(forbidden)}.$$

The closed case is the round sphere, which embeds as the umbilic surface with K proportional to the identity. The flat case sits exactly on the boundary, det M = 0. The open case fails the Gauss existence condition **pointwise, by algebra**: at constant curvature −1 the Gauss equation would need cof(M) = (det M)·K with det M = −1 < 0 at every point, and no real symmetric K solves this — a positive-definite cofactor cannot equal a negative multiple of a real symmetric matrix. The exclusion is therefore an algebraic impossibility at each point, not a global obstruction to be argued case by case; **Cartan's theorem** — that hyperbolic three-space has no local isometric immersion in E⁴ even on a patch — is the classical statement of the same fact, and we cite it as the reference rather than lean on it as the proof (tests 15, 52). The framework therefore requires a closed, round-S³ universe and forbids an open one, with flat as the marginal case. A robust measurement of negative spatial curvature would refute the framework.

![The det M ≥ 0 ladder: S³ embeds, flat is marginal, H³ is forbidden, Schwarzschild embeds; and the Flamm paraboloid recovered from the criterion.](fig_ks2_rigidity.png)

*Figure 1. The Gauss existence condition det M ≥ 0 sorts the homogeneous geometries (left): the closed sphere embeds, flat space is marginal, hyperbolic space is forbidden, and the Schwarzschild slice embeds. The same condition reproduces the explicit Flamm embedding of the Schwarzschild slice (right) from the intrinsic geometry alone.*

---

## 5. The selection rule for structure: scalar deformations embed, tensor modes do not

Now allow small structure on the sphere and ask which deformations can be realised. Take the most general first-order deformation, X = n̂ + εV, with V an arbitrary vector field in E⁴. Split V into its part along the normal and its part in the surface, V = v_N n̂ + cᵃ eₐ. The change in the induced metric is, exactly,

$$\delta g_{ij} = 2\,v_N\,\gamma_{ij} + (\nabla_i c_j + \nabla_j c_i), \tag{2}$$

a conformal piece (from the normal push, v_N) plus a gauge piece (a diffeomorphism along the surface, from the tangential part c), and nothing else. The two pieces together *span* the achievable first-order perturbations; they are not an independent direct sum, since they overlap on the conformal Killing fields of the round sphere, so "nothing else" is a statement about the span, not about a unique decomposition. Fitting a general first-order metric perturbation to this two-parameter form leaves a residual, after removing the conformal and gauge parts, of order 10⁻¹²⁴ (test 60) — a figure obtained from exact symbolic algebra evaluated at extended precision, not floating-point arithmetic, so the smallness is a property of the identity and not of the method.

![A scalar conformal deformation embeds smoothly (C²); a transverse-traceless mode rides as a C¹ corrugation of slope ~√strain.](fig_ks2_boundary.png)

*Figure 2. The selection boundary on structure. A scalar (conformal) deformation of the sphere is a radial graph and embeds smoothly as a C² surface (left) — the native sector. A transverse-traceless mode (a gravitational wave) has no smooth codimension-one embedding and is instead carried as a finite-bending C¹ corrugation, with slope of order the square root of the strain (right) — the inherited sector (§10).*

By the **York decomposition**, a symmetric two-tensor splits uniquely into a trace part, a longitudinal (gauge) part, and a transverse-traceless remainder. Equation (2) is exactly trace plus longitudinal, with no remainder. So

$$h^{TT} \text{ is not realisable as a first-order deformation of } S^3.$$

The boundary is on the *type* of mode, not its size. Every scalar (conformal) deformation embeds, at any wavelength; no tensor mode does. This is the geometric origin of the framework's split into a **native scalar sector** and an **inherited tensor sector** — and, as §7 shows, it is the same rule that excludes the anisotropic homogeneous geometries, stated now for small perturbations. One rule at all amplitudes: the leaf's intrinsic geometry is conformal, shear-free, relative to the round sphere.

---

## 6. Two traceless tensors, and a resolved obstruction

Two symmetric traceless tensors appear here, and they have different embedding status, so they must be kept apart.

The first is the **scalar-locked shear**, tracefree(∂ᵢf ∂ⱼf). When the leaf breathes in and out by a scalar f, the surface tilts and a traceless piece appears in the metric — but it is completely determined by f, a quadratic in its gradient, not an independent thing. It embeds: it is part of the radial-graph metric (1). Expanding (1), the trace carries the breathing and the only traceless part is

$$\text{traceless part of } g = \text{tracefree}(\partial_i f\,\partial_j f). \tag{3}$$

The second is a **genuine tensor mode**, h^TT: an independent shear, one transverse direction stretched and another squeezed, produced by no normal push. This is a gravitational wave, and by §5 it is not a smooth deformation of the leaf.

The distinction resolves an apparent obstruction. A purely conformal second-order metric, g = (1 + 2εf)γ, is not the induced metric of any surface, and testing embeddability against it produces a spurious Codazzi obstruction — eight non-vanishing components, which read as an obstruction to embedding scalar structure if the metric is taken at face value. The actual radial-graph metric carries the locked traceless part (3); with it in place, every Codazzi component cancels (test 57). So scalar structure embeds. Spherical, Schwarzschild, Lemaître–Tolman–Bondi, and axisymmetric geometries are all radial graphs and embed exactly.

---

## 7. Anisotropy: why the homogeneous shape is round

The exclusion of the anisotropic (Bianchi) homogeneous geometries is the same rule as §5, now at order one rather than at first order. An anisotropic homogeneous leaf carries shear of order one — directions expanding at genuinely different rates — and order-one shear is not a small radial push on a sphere, so it is not of the radial-graph form (1). It is the conformal-versus-tensor boundary again: a non-conformal, shear-carrying intrinsic geometry is not embeddable, whether the shear is infinitesimal (the TT mode of §5) or order one (a Bianchi type). The homogeneous shape is therefore isotropic — the round S³ — and the framework cannot hold a persistent large-scale shear.

Two supporting computations sit under this. Computing det M for all Bianchi types from their Lie-algebra structure constants, the anisotropic types fail the Gauss existence condition beyond a small anisotropy threshold, with the closed (type IX) case admitting only a tight neighbourhood of isotropy (test 47); and the boundary of that neighbourhood is carried by a single eigenvalue of the curvature operator crossing zero (test 50). The det M computation is the Gauss existence condition — necessary, and not by itself sensitive to Codazzi for these anisotropic profiles; the controlling argument is the radial-graph one above, of which the det M results are a consistent special case.

---

## 8. Topology: simple connectivity

The shape condition also filters topology, through global rather than local geometry. Among compact spatial geometries, only the simply-connected round S³ can be realised as a surface of E⁴:

- A **three-torus** and the other compact flat spaces have no compact hypersurface in E⁴ at all. A compact surface in E⁴ must have a point where it curves the same way in every direction — a point of positive curvature — and a flat space has no such point (Hartman–Nirenberg; the elliptic-point argument).
- The **quotients of the sphere**, S³/Γ (lens spaces and the like), are excluded by a rigidity theorem that allows only the round sphere among constant-positive-curvature compact hypersurfaces (do Carmo–Lima, in the Liebmann–Hadamard–Cohn-Vossen lineage for convex hypersurfaces). The operative statement is that a compact, connected hypersurface immersed in E⁴ with constant positive sectional curvature is, up to a rigid motion, the round sphere; the hypotheses it needs — compactness and constant positive curvature — are exactly what the homogeneous leaf and its quotients have, so any non-trivial Γ is excluded.
- The **product topologies** such as S² × S¹ fall the same way.

So the framework rules out non-trivial compact spatial topology — nothing that is a torus, or a lens space, at all scales (test 55). The local Gauss conditions here are computed; the global exclusions rest on the cited rigidity theorems, which we use rather than re-prove. A confirmed detection of non-trivial cosmic topology would refute the framework.

---

## 9. Structure and voids

Real structure is not maximally symmetric, so the question is whether the leaf can carry it. Two facts make the picture well defined, and one is left open.

First, on a patch small compared with the curvature radius, the **coarse-grained** perturbation is flat on average. The curvature operator of any zero-mean perturbation averages to zero exactly, because the homogeneous part of any second derivative vanishes, so on such a patch the coarse-grained perturbation embeds as a graph over the flat tangent space, for which Gauss and Codazzi hold automatically. This is a statement about the perturbation field on a patch, not about the leaf's global geometry, which remains the closed round S³ of §4: the large-scale leaf is a gently curved sphere, and its mean shape is not in question.

Second, **spherically symmetric** structure embeds exactly. A spherically symmetric underdensity — an LTB void — is a radial graph (1), and for radial graphs Codazzi is automatically satisfied, so it embeds at the C² level with no obstruction. The same holds for the Schwarzschild slice and for axisymmetric profiles. The standard cosmological picture of voids and overdensities as departures from the mean, treated in inherited GR, sits on the leaf at this level.

Open is the systematic survey of realistic, non-spherical structure: which profiles embed at C² and which require the C¹ corrugations of §10, and where the threshold sits. The criterion is in hand — the radial-graph form, and the conformal-versus-tensor boundary — and the symmetric cases are settled; the general survey is ongoing.

---

## 10. Gravitational waves as corrugations

A gravitational wave is a transverse-traceless mode, and §5 says no such mode is a smooth deformation of the leaf. This does not remove gravitational waves — they are real and inherited from general relativity unchanged. It places them: they ride on the leaf as **corrugations**, finite-bending wrinkles rather than smooth shape. The same wave looks different in different coordinates, which matters here.

Write a plane gravitational wave two ways. In **Brinkmann** (pp-wave) coordinates the transverse three-metric is flat and the wave sits in a single metric component along the propagation direction — the "lean" of the surface, not its intrinsic three-geometry; both polarisations live there (test 61). In **Rosen / transverse-traceless** coordinates — which are the matter proper-time slice, since free test masses sit at fixed Rosen coordinates with coordinate time equal to proper time — the wave appears as the transverse-traceless part of the *intrinsic* three-metric, with no lean.

The leaf is the matter proper-time slice. So it is the Rosen/TT description that applies to it: the leaf carries the tensor part of the wave in its intrinsic three-metric — it does not stay flat. And a transverse-traceless three-metric, by §5, has no smooth small-deformation embedding. But by the **Nash–Kuiper theorem** it embeds at C¹ regularity as a finite-bending corrugation, with

$$\text{corrugation slope} \sim \sqrt{\text{strain}}.$$

The two-gauge picture, and that the proper-time slice carries the tensor part in its intrinsic metric, are confirmed in test 62. So the leaf is a smooth scalar shape — the C² radial graph of §4–§6 — carrying tiny transverse-traceless wrinkles, the two sitting on opposite sides of the Nash–Kuiper threshold (C² for the scalar shape, C¹ for the tensor corrugation). The trace — the expansion, the advance — is untouched by a wrinkle; a gravitational wave is a traceless transverse ripple. The two polarisations are general relativity's, carried geometrically rather than re-derived. Where the leaf bends to hold the wrinkle, the second fundamental form of §3 is locally large; it is the same extrinsic curvature, now in the C¹ regime.

---

## 11. The residual corrugation, and a possible bound on r

The size of the wrinkles is the one open number, and it could yield a bound on primordial tensors.

Because the slope goes as the square root of the strain, laboratory-band gravitational waves give a negligible wrinkle: a LIGO-band strain of order 10⁻²¹ gives a slope of order 10⁻¹¹. The contribution that could matter is primordial, scaling with the tensor-to-scalar ratio r. At r ~ 0.06 the slope is of order 10⁻³, which is the rough size of the wrinkle budget the leaf can carry while remaining within the regularity already accepted; the scalar (large-scale) residual, by contrast, gives a slope of order 10⁻⁵, two orders smaller (test 59). So the corrugation budget is tensor-dominated, and if that budget is real and finite it translates into an upper bound on r.

This is open rather than claimed. The amplitude is currently an order-of-magnitude estimate; converting it into a defensible bound needs a full second-order cosmological perturbation calculation on the closed background, which is ongoing. If the budget survives that calculation, the framework gains a handle on primordial gravitational waves; if it does not, the corrugation picture stands but the bound does not.

---

## 12. The exclusions as falsifiable predictions

Collecting the observational content of the rule, each with what would refute it:

- **No open universe.** A robust measurement of negative spatial curvature refutes the framework (§4).
- **A closed, round-S³ homogeneous universe**, with flat as the marginal case (§4).
- **No persistent large-scale anisotropy** of Bianchi type (§7).
- **No non-trivial compact spatial topology** — no three-torus or lens space at any scale. A confirmed detection of cosmic topology refutes the framework (§8).
- **No native tensor modes**: the leaf's own gravitational degrees of freedom are scalar; gravitational waves are inherited and ride as corrugations (§5, §10).
- **A possible bound on the primordial tensor-to-scalar ratio r**, from the corrugation budget, pending the second-order calculation (§11).

These are statements ΛCDM permits but does not predict; the framework forbids them.

---

## 13. What is inherited, and scope

The framework selects among the configurations general relativity and quantum field theory already supply, so it leans on them throughout. The intrinsic geometry of the leaf is general relativity's metric, inherited unchanged; the framework adds only the requirement that this metric be realisable as a surface of E⁴, and reads the extrinsic curvature off it by Gauss. The matter and its dynamics are quantum field theory's, inherited unchanged. The embedding and rigidity results — Gauss–Codazzi and Bonnet; Cartan; do Carmo–Lima; Hartman–Nirenberg; Nash–Kuiper — are classical differential geometry, used here as a condition on cosmology rather than proved anew.

What the framework contributes is the selection rule itself: the codimension-one, non-dynamical embedding, and the exclusions that follow from it. The one open quantitative item is the corrugation amplitude (§11). The one unfinished piece of analysis is the case-by-case embeddability of realistic non-spherical structure (§9); the criterion is fixed and the symmetric cases are done, but the general survey is ongoing.

---

## 14. Relation to prior work

The embedding side is classical differential geometry throughout. The Gauss existence condition and the recipe K = cof(M)/√det M are the standard solvability statement for the Gauss equation of a hypersurface; Bonnet's theorem is the fundamental theorem of surfaces; Cartan's theorem gives the non-immersion of hyperbolic space; do Carmo–Lima and Hartman–Nirenberg give the global rigidity used for topology; Nash–Kuiper gives the C¹ flexibility that the corrugation picture rests on. The non-dynamical, codimension-one embedding overlaps the Regge–Teitelboim and embedding-gravity tradition in its setup, and we cite that lineage; the difference is in the claim, which is a selection rule on configurations rather than a new dynamical theory of the embedding. The use of these classical results together as a cosmological selection principle is, as far as a literature search shows, the new element, and pointers to prior work we have missed are welcome.

---

## Appendix — Reproducibility and claim-to-test map

The quantitative claims are supported by self-contained computational checks (NumPy/SymPy) archived with the manuscript. The table maps each claim to the relevant check.

| Claim (section) | Supporting check |
|---|---|
| Embedding recipe K = cof(M)/√det M; Gauss/Codazzi residuals zero (§3) | test 44 |
| Round-trip on real cosmological operators (~10⁻¹⁵, branch-independent); forbidden geometries refused (§3) | test 51 |
| Exact benchmarks: S³/E³/H³ ladder and Flamm slice (§3–§4) | test 52 |
| Radial-graph metric g = (1+f)²γ + ∂f∂f; homogeneous ladder (§4) | tests 15, 58 |
| First-order boundary: conformal + gauge only, TT excluded (~10⁻¹²⁴) (§5) | test 60 |
| Conformal-ansatz Codazzi obstruction resolved; locked traceless part tracefree(∂f∂f); scalars embed (§6) | tests 57, 58 |
| Anisotropic (Bianchi) shapes excluded; det M threshold; single eigenvalue crossing (§7) | tests 47, 50 |
| No non-trivial compact spatial topology (§8) | test 55 |
| Spherical / LTB / Schwarzschild structure embeds; coarse-grained leaf flat on average (§9) | test 51 (with the §4 criterion) |
| Gravitational waves: Brinkmann polarisations; proper-time slice carries TT in intrinsic metric; C¹ corrugation (§10) | tests 60, 61, 62 |
| Residual corrugation slope ~√(strain); tensor-dominated budget; possible r bound (§11) | test 59 |

---

## References

- Gauss–Codazzi–Bonnet (fundamental theorem of surfaces); do Carmo, M. P. (1976/1992). *Differential Geometry of Curves and Surfaces* / *Riemannian Geometry*. *(Hypersurface theory; the Gauss existence condition; rigidity.)*
- Cartan, É. (1919–1920). "Sur les variétés de courbure constante d'un espace euclidien ou non euclidien." *Bull. Soc. Math. France* 47, 125–160; 48, 132–208. *(Hyperbolic non-immersion in E⁴.)*
- do Carmo, M. P. & Lima, E. (1969–1972). Rigidity and non-existence theorems for complete hypersurfaces of Euclidean space. *(Global rigidity, §8.)*
- Hartman, P. & Nirenberg, L. (1959). "On spherical image maps whose Jacobians do not change sign." *Amer. J. Math.* 81, 901–920. *(Complete flat hypersurfaces are cylinders.)*
- Nash, J. (1954). "C¹ isometric imbeddings." *Ann. Math.* 60, 383–396. Kuiper, N. H. (1955). "On C¹-isometric imbeddings I, II." *Indag. Math.* 58, 545–556; 683–689. *(C¹ flexibility — the corrugations.)*
- York, J. W. (1973). "Conformally invariant tensors and the trace / transverse-traceless decomposition." *J. Math. Phys.* 14, 456. *(The decomposition used in §5.)*
- Regge, T. & Teitelboim, C. (1975). "General relativity à la string." *Proc. First Marcel Grossmann Meeting*, 77–88; and the later embedding-gravity literature. *(Embedding-gravity tradition.)*
- Lemaître (1933); Tolman (1934); Bondi (1947). *(LTB inhomogeneous solutions, inherited, §9.)*
- Misner, C. W. (1969). "Mixmaster universe." *Phys. Rev. Lett.* 22, 1071. *(Bianchi shape space, §7.)*
- Weinberg, S. (2008). *Cosmology*. Oxford University Press. *(Cosmological-perturbation background.)*
- Thrussell, J. (2026). Kinematic Selection I — *The Postulate and Its Forced Consequences.* Zenodo, [10.5281/zenodo.20946486](https://doi.org/10.5281/zenodo.20946486). Kinematic Selection III — *Horizons and Boundaries.* Zenodo, [10.5281/zenodo.20947189](https://doi.org/10.5281/zenodo.20947189). Kinematic Selection IV — *Realization, Regularity, and the Corrugation Sector* (in preparation). Earlier preprints in this programme: Zenodo [10.5281/zenodo.20669680](https://doi.org/10.5281/zenodo.20669680); [10.5281/zenodo.20778375](https://doi.org/10.5281/zenodo.20778375).

---

*Version 2 (July 2026). Paper I states the postulate; Paper III covers horizons and boundaries; Paper IV carries the realization, regularity, and second-order results. Comments, rebuttals, and pointers to prior work are welcome.*
