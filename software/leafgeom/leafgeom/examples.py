"""Ready-made hypersurfaces of E^4 and Riemannian 3-metrics to try the tools on."""
import sympy as sp

from .hypersurface import Hypersurface
from .metric import Metric

chi, theta, phi = sp.symbols("chi theta phi", real=True)
x, y, z = sp.symbols("x y z", real=True)
r = sp.symbols("r", positive=True)


# ---- hypersurfaces (extrinsic) ---------------------------------------------------------
def round_sphere(a=1):
    """S^3(a), radius a, as a radial graph."""
    hs = Hypersurface.radial(sp.sympify(a), (chi, theta, phi), name=f"round S^3({a})")
    return hs.orient_outward()


def ellipsoid(a=1, b=1.3, c=1.6, d=2.0):
    """x1²/a² + x2²/b² + x3²/c² + x4²/d² = 1."""
    s = sp.sin
    X = [a * sp.cos(chi), b * s(chi) * sp.cos(theta), c * s(chi) * s(theta) * sp.cos(phi), d * s(chi) * s(theta) * s(phi)]
    hs = Hypersurface(X, (chi, theta, phi), name=f"ellipsoid ({a}, {b}, {c}, {d})")
    hs.domain = [(0, sp.pi), (0, sp.pi), (0, 2 * sp.pi)]
    return hs.orient_outward()


def tube(R=2, rho=sp.Rational(1, 2)):
    """S^1 × S^2: the boundary of a tube of radius rho around a circle of radius R.
    Not convex; its Gauss map has degree 0."""
    v, u, w = sp.symbols("v u w", real=True)
    X = [(R + rho * sp.cos(u)) * sp.cos(v), (R + rho * sp.cos(u)) * sp.sin(v),
         rho * sp.sin(u) * sp.cos(w), rho * sp.sin(u) * sp.sin(w)]
    hs = Hypersurface(X, (v, u, w), name=f"tube S^1 x S^2 (R={R}, rho={rho})")
    hs.domain = [(0, 2 * sp.pi), (0, sp.pi), (0, 2 * sp.pi)]
    return hs.orient_outward(point=[0.3, 0.7, 1.1])


def paraboloid(p=1, q=2, s=3):
    """The graph w = p x² + q y² + s z²: a convex, non-symmetric test case."""
    return Hypersurface.graph(p * x ** 2 + q * y ** 2 + s * z ** 2, (x, y, z), name="paraboloid graph")


def flamm(M=1):
    """The Schwarzschild spatial slice (Flamm's paraboloid in E^4): w = sqrt(8M(r - 2M)), r > 2M."""
    s = sp.sin
    X = [r * s(theta) * sp.cos(phi), r * s(theta) * s(phi), r * sp.cos(theta), sp.sqrt(8 * M * (r - 2 * M))]
    return Hypersurface(X, (r, theta, phi), name=f"Flamm leaf (M={M})")


# ---- intrinsic metrics ---------------------------------------------------------------------
def round_S3_metric(a=1):
    return Metric(sp.diag(a ** 2, a ** 2 * sp.sin(chi) ** 2, a ** 2 * sp.sin(chi) ** 2 * sp.sin(theta) ** 2), (chi, theta, phi))


def hyperbolic_metric(a=1):
    """H^3 of curvature -1/a² in the upper half-space chart."""
    return Metric(sp.diag(a ** 2 / z ** 2, a ** 2 / z ** 2, a ** 2 / z ** 2), (x, y, z))


def schwarzschild_slice_metric(M=1):
    return Metric(sp.diag(1 / (1 - 2 * M / r), r ** 2, r ** 2 * sp.sin(theta) ** 2), (r, theta, phi))


def S2xR_metric(rad=1):
    return Metric(sp.diag(rad ** 2, rad ** 2 * sp.sin(theta) ** 2, 1), (theta, phi, z))


def H2xR_metric():
    return Metric(sp.diag(1 / y ** 2, 1 / y ** 2, 1), (x, y, z))


def flat_metric():
    return Metric(sp.eye(3), (x, y, z))


def nil_metric():
    """Heisenberg group: dx² + dy² + (dz - x dy)²."""
    g = sp.Matrix([[1, 0, 0], [0, 1 + x ** 2, -x], [0, -x, 1]])
    return Metric(g, (x, y, z))


def sol_metric():
    """Sol: e^{2z} dx² + e^{-2z} dy² + dz²."""
    return Metric(sp.diag(sp.exp(2 * z), sp.exp(-2 * z), 1), (x, y, z))


def berger_metric(eps=sp.Rational(1, 2)):
    """Berger sphere σ1² + σ2² + ε²σ3² in Euler angles (θ, φ, ψ); ε = 1 is the round S^3 of radius 2."""
    th, ph, ps = sp.symbols("theta phi psi", real=True)
    s1 = [sp.sin(ps), -sp.cos(ps) * sp.sin(th), 0]
    s2 = [sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]
    s3 = [0, sp.cos(th), 1]
    g = sp.Matrix(3, 3, lambda i, j: s1[i] * s1[j] + s2[i] * s2[j] + eps ** 2 * s3[i] * s3[j])
    return Metric(sp.simplify(g), (th, ph, ps))


def warped_metric(f, coord=r):
    """dr² + f(r)² dΩ²: the general rotationally symmetric 3-metric."""
    return Metric(sp.diag(1, f ** 2, f ** 2 * sp.sin(theta) ** 2), (coord, theta, phi))
