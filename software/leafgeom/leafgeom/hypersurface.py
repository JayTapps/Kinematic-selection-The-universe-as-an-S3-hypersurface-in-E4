"""Extrinsic geometry of a hypersurface X: U ⊂ R^n -> R^(n+1).

The first and second derivatives of X are taken exactly (sympy); everything after that
(normal, second fundamental form, shape operator, σ_k) is evaluated numerically at points,
which keeps the package fast on any parametrisation.

Conventions: the unit normal is the generalised cross product of the coordinate tangents,
oriented outward on request; h_ij = -X_ij · ν, so the round sphere with outward normal has
every principal curvature +1/a; S = g^{-1} h; σ_k are the elementary symmetric functions of
its eigenvalues (σ_0 = 1).
"""
from functools import cached_property

import numpy as np
import sympy as sp

from ._util import simp
from .metric import Metric


class Hypersurface:
    def __init__(self, X, coords, name=None):
        self.X = sp.Matrix(X)
        self.x = list(coords)
        self.n = len(self.x)
        self.name = name or "hypersurface"
        self._orient = 1
        if self.X.shape[0] != self.n + 1:
            raise ValueError("X needs n+1 components for n coordinates")
        n = self.n
        self._fX = sp.lambdify(self.x, list(self.X), "numpy")
        self._fT = sp.lambdify(self.x, [[sp.diff(self.X[a], xi) for a in range(n + 1)] for xi in self.x], "numpy")
        self._fH = sp.lambdify(self.x, [[[sp.diff(self.X[a], xi, xj) for a in range(n + 1)] for xj in self.x] for xi in self.x], "numpy")

    # ---- constructors -------------------------------------------------------------------
    @classmethod
    def graph(cls, f, coords, **kw):
        """w = f(x_1, ..., x_n)."""
        return cls(list(coords) + [f], coords, **kw)

    @classmethod
    def radial(cls, R, angles=None, **kw):
        """r = R(angles) over the unit S^n in hyperspherical angles (chi_1, ..., chi_n)."""
        if angles is None:
            angles = sp.symbols("chi theta phi", real=True)
        n = len(angles)
        unit, s = [], sp.Integer(1)
        for k in range(n):
            unit.append(s * sp.cos(angles[k]))
            s = s * sp.sin(angles[k])
        unit.append(s)
        hs = cls([R * u for u in unit], angles, **kw)
        hs.domain = [(0, sp.pi)] * (n - 1) + [(0, 2 * sp.pi)]
        return hs

    # ---- numerical core ---------------------------------------------------------------
    @staticmethod
    def _arr(f, pts, shape):
        out = f(*pts)
        bshape = np.broadcast(*pts).shape

        def fix(v):
            return np.broadcast_to(np.asarray(v, float), bshape)

        if len(shape) == 1:
            return np.stack([fix(v) for v in out], -1)
        if len(shape) == 2:
            return np.stack([np.stack([fix(v) for v in row], -1) for row in out], -2)
        return np.stack([np.stack([np.stack([fix(v) for v in col], -1) for col in row], -2) for row in out], -3)

    def frame(self, *point):
        """All first- and second-order data at points: dict of arrays with leading point axes."""
        pts = [np.asarray(p, float) for p in point]
        n = self.n
        X = self._arr(self._fX, pts, (n + 1,))
        T = self._arr(self._fT, pts, (n, n + 1))
        Xij = self._arr(self._fH, pts, (n, n, n + 1))
        g = np.einsum("...ia,...ja->...ij", T, T)
        # generalised cross product: ν_a = (-1)^a det(T without column a)
        nu = np.stack([(-1) ** a * np.linalg.det(np.delete(T, a, axis=-1)) for a in range(n + 1)], -1)
        nu = self._orient * nu / np.linalg.norm(nu, axis=-1, keepdims=True)
        h = -np.einsum("...ija,...a->...ij", Xij, nu)
        S = np.linalg.solve(g, h)
        # σ_k by Newton's identities from the power sums p_k = tr S^k
        P, Sk = [], np.broadcast_to(np.eye(n), S.shape).copy()
        for k in range(n):
            Sk = Sk @ S
            P.append(np.trace(Sk, axis1=-2, axis2=-1))
        e = [np.ones(S.shape[:-2])]
        for k in range(1, n + 1):
            e.append(sum((-1) ** (i - 1) * e[k - i] * P[i - 1] for i in range(1, k + 1)) / k)
        sig = np.stack(e, -1)
        return {"X": X, "T": T, "g": g, "normal": nu, "h": h, "S": S, "sigma": sig,
                "support": np.einsum("...a,...a->...", X, nu), "dA": np.sqrt(np.linalg.det(g))}

    def orient_outward(self, point=None):
        """Flip the normal so that the support function X·ν is positive at `point`."""
        if point is None:
            point = [0.37 + 0.11 * k for k in range(self.n)]
        if self.frame(*point)["support"] < 0:
            self._orient *= -1
        return self

    def principal_curvatures(self, *point):
        S = self.frame(*point)["S"]
        return np.sort(np.real(np.linalg.eigvals(S)), axis=-1)

    def sigma(self, k, *point):
        return self.frame(*point)["sigma"][..., k]

    # ---- symbolic access ----------------------------------------------------------------
    @cached_property
    def g(self):
        T = sp.Matrix(self.n, self.n + 1, lambda i, a: sp.diff(self.X[a], self.x[i]))
        return T * T.T

    def metric(self, simplify="simplify"):
        """The induced metric as an intrinsic Metric object (symbolic)."""
        return Metric(simp(self.g, simplify), self.x, simplify=simplify)
