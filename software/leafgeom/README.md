# leafgeom

**Hypersurfaces of Euclidean four-space, intrinsically and extrinsically, in one call.**

Give it a hypersurface (a parametrisation, a graph or a radial graph) or just a Riemannian
3-metric, and it returns what usually takes several separate calculations:

- **Realizability from the metric alone.** For a 3-metric, the Gauss equation inverts in closed
  form: with M = −G − c·Id (G the Einstein endomorphism, c the ambient curvature), a
  hypersurface has M = adj(S), so det M = (det S)², and where det M > 0 the shape operator is
  S = ±adj(M)/√det M. leafgeom reports the branch:
  - **det M < 0:** excluded (the Gauss equation has no real solution);
  - **det M > 0:** one candidate S up to sign and rigid (Beez–Killing). The Codazzi equation
    decides, and its residual is returned as a tensor field so you can see where it fails. M
    positive definite means the realization is locally convex;
  - **det M = 0:** the degenerate branch (rank S ≤ 2, the Sbrana–Cartan regime), where one
    metric can have many realizations. A compact metric with det M ≡ 0 is never realizable,
    since every compact hypersurface has an elliptic point.
- **Curvatures.** Principal curvatures, σ₁, σ₂, σ₃, and the normalised H_k.
- **Integral geometry of closed hypersurfaces.**
  - the curvature integrals ∫σ_k dA, the enclosed volume and the quermassintegrals (Schneider's normalisation);
  - the Steiner polynomial and the inner focal distance;
  - the Gauss-map degree (Gauss–Bonnet–Hopf);
  - the Alexandrov–Fenchel deficits;
  - the Minkowski integral formulas as a built-in correctness check;
  - Reilly's bound on λ₁.
- **Classification.** Umbilic, minimal, CMC, isoparametric, convex, flat, scalar-flat,
  Gauss–Kronecker-flat.
- **Intrinsic invariants.** Ricci, scalar and Einstein curvature, the Cotton tensor and a
  conformal-flatness test, and the heat-kernel coefficients a₀, a₁, a₂.

Everything here is local and C². By Nash–Kuiper every metric is realizable at C¹, so
realizability is a C² question.

## Install

```
pip install .          # from this folder; needs sympy, numpy
```

## The point-and-click version

```
pip install .[gui]        # adds Streamlit and matplotlib
python -m leafgeom        # opens in your browser
```

On the left, choose **a hypersurface** (a built-in example, or type your own parametrisation,
graph or radial graph) or **a metric** (a built-in example, or type the six components g_ij).
Pick a point. The page shows the curvatures, a classification and a picture; for closed
hypersurfaces it adds the integral geometry, and for metrics the realizability verdict with
det M, convexity, the Codazzi components and conformal flatness. Tick "physics layer" to read a
closed hypersurface as a KS leaf.

## Quick start (Python)

```python
from leafgeom import examples as ex, realizability, integrals, report, print_report

# Is Sol realizable in R^4?  det M = +1, so the Gauss gate passes, but Codazzi fails:
R = realizability(ex.sol_metric())
print(R.detM)                                      # 1
print(R.verdict([(0.1, 0.2, 0.3)])[0])             # not realizable: ... Codazzi fails
print(R.codazzi[0][2][0])                          # 2*exp(2*z)

# The Schwarzschild spatial slice: det M = 2M³/r⁹, realizable, on the indefinite branch.
print(realizability(ex.schwarzschild_slice_metric(1)).verdict([(2.5, 1.0, 0.5)])[0])

# A closed hypersurface: everything at once.
print_report(report(ex.ellipsoid(1, 1.3, 1.6, 2.0)))
```

Your own hypersurface:

```python
import sympy as sp
from leafgeom import Hypersurface, Metric, realizability
x, y, z = sp.symbols("x y z", real=True)
hs = Hypersurface.graph(x**2 + 2*y**2 + 3*z**2 + x*y*z, (x, y, z))
print(hs.principal_curvatures(0.1, 0.2, 0.3))

g = Metric(sp.diag(1, sp.exp(2*x), 1 + y**2), (x, y, z))   # any metric
print(realizability(g).verdict([(0.3, 0.4, 0.5)])[0])
```

## Built-in examples

| hypersurfaces | metrics |
|---|---|
| round S³(a), ellipsoid, tube S¹×S² (degree 0), convex paraboloid graph, Flamm leaf | round S³, H³, Sol, Nil, S²×ℝ, H²×ℝ, flat, Berger spheres, Schwarzschild slice, warped products |

Gates for the unimodular Lie groups in Milnor's frame: `milnor(λ1, λ2, λ3)`.

## Conventions

- h_ij = −X_ij · ν with the outward normal, so S³(a) has principal curvatures +1/a.
- R^a_{bcd} with R_{bd} = R^a_{bad}, so spheres have positive scalar curvature.
- Codazzi residual: C_ijk = ∇_i h_jk − ∇_j h_ik.
- σ_k are the elementary symmetric functions of the eigenvalues of S = g⁻¹h; H_k = σ_k / C(n, k).

## The physics layer (optional)

`leafgeom.physics` reads a closed hypersurface as a leaf of the Kinematic Selection framework.
It gives the ladder of curvature integrals, the induced G = 6π/Λ² and σ = Λ⁴/16π² (so
σG² = 9/4), the energy rung and the tension-to-energy ratio. It is off by default, and the
mathematics does not depend on it: `report(hs, physics=True, Lambda=...)`.

## Tests

```
python -m pytest tests
```

Every test checks a closed form or a published value. That includes the four Codazzi
components of Sol, det M for the Thurston geometries, Berger spheres, the Flamm leaf's
σ₃² = 2M³/r⁹ and its throat value 1/(256M⁶), exact volumes, the Gauss-map degrees, and the
heat-kernel coefficients of S³.

## References

- J. Thrussell, the Einstein adjugate and the Codazzi obstruction; meagerness of the realizable
  set; an exclusion atlas for the Thurston geometries. Zenodo records 22777241, 22777315,
  22777302.
- The Kinematic Selection framework: Zenodo record 22850867.

## Licence

MIT.
