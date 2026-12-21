"""Intrinsic Riemannian geometry of a metric given in coordinates.

Conventions: Christoffel symbols Gamma[a][b][c] = Γ^a_{bc}; Riemann R^a_{bcd} with
R_{bd} = R^a_{bad}, so the round sphere has positive scalar curvature.
"""
from functools import cached_property

import sympy as sp

from ._util import simp, is_zero


class Metric:
    """A Riemannian metric g_ij(x) on an n-dimensional coordinate chart."""

    def __init__(self, g, coords, simplify="simplify"):
        self.g = sp.Matrix(g)
        self.x = list(coords)
        self.n = len(self.x)
        self._how = simplify
        if self.g.shape != (self.n, self.n):
            raise ValueError("metric must be n x n for n coordinates")

    def _s(self, e):
        return simp(e, self._how)

    @cached_property
    def ginv(self):
        return self._s(self.g.inv())

    @cached_property
    def christoffel(self):
        n, g, gi, x = self.n, self.g, self.ginv, self.x
        dg = [[[sp.diff(g[a, b], x[c]) for c in range(n)] for b in range(n)] for a in range(n)]
        return [[[self._s(sum(gi[a, d] * (dg[d][b][c] + dg[d][c][b] - dg[b][c][d]) for d in range(n)) / 2)
                  for c in range(n)] for b in range(n)] for a in range(n)]

    @cached_property
    def riemann(self):
        """R^a_{bcd}."""
        n, G, x = self.n, self.christoffel, self.x
        R = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for b in range(n):
                for c in range(n):
                    for d in range(c + 1, n):
                        v = (sp.diff(G[a][d][b], x[c]) - sp.diff(G[a][c][b], x[d])
                             + sum(G[a][c][e] * G[e][d][b] - G[a][d][e] * G[e][c][b] for e in range(n)))
                        v = self._s(v)
                        R[a][b][c][d] = v
                        R[a][b][d][c] = -v
        return R

    @cached_property
    def riemann_lower(self):
        """R_{abcd} = g_{ae} R^e_{bcd}."""
        n, g, R = self.n, self.g, self.riemann
        return [[[[self._s(sum(g[a, e] * R[e][b][c][d] for e in range(n))) for d in range(n)]
                  for c in range(n)] for b in range(n)] for a in range(n)]

    @cached_property
    def ricci(self):
        n, R = self.n, self.riemann
        return sp.Matrix(n, n, lambda b, d: self._s(sum(R[a][b][a][d] for a in range(n))))

    @cached_property
    def scalar(self):
        return self._s((self.ginv * self.ricci).trace())

    @cached_property
    def einstein(self):
        """G_ij = Ric_ij - R g_ij / 2 (lower indices)."""
        return self._s(self.ricci - self.scalar * self.g / 2)

    def mixed(self, T):
        """Raise the first index of a (0,2) tensor: T^i_j = g^{ik} T_kj."""
        return self._s(self.ginv * sp.Matrix(T))

    def covariant_derivative_02(self, T):
        """∇_c T_ab as nested list D[c][a][b]."""
        n, G, x = self.n, self.christoffel, self.x
        T = sp.Matrix(T)
        return [[[self._s(sp.diff(T[a, b], x[c])
                          - sum(G[d][c][a] * T[d, b] + G[d][c][b] * T[a, d] for d in range(n)))
                  for b in range(n)] for a in range(n)] for c in range(n)]

    @cached_property
    def cotton(self):
        """Cotton tensor C_abc = ∇_c P_ab - ∇_b P_ac with P = Ric - R g /(2(n-1)) (Schouten up to a factor).

        In three dimensions the metric is locally conformally flat exactly when C = 0.
        """
        n = self.n
        P = self.ricci - self.scalar * self.g / (2 * (n - 1))
        D = self.covariant_derivative_02(P)
        return [[[self._s(D[c][a][b] - D[b][a][c]) for c in range(n)] for b in range(n)] for a in range(n)]

    def is_conformally_flat(self):
        if self.n != 3:
            raise NotImplementedError("the Cotton test is for n = 3")
        return all(is_zero(v, self.x) for A in self.cotton for B in A for v in B)

    @cached_property
    def sqrt_det(self):
        return self._s(sp.sqrt(self.g.det()))

    def laplacian(self, f):
        x, gi, sg = self.x, self.ginv, self.sqrt_det
        return self._s(sum(sp.diff(sg * gi[i, j] * sp.diff(f, x[j]), x[i]) for i in range(self.n) for j in range(self.n)) / sg)

    @cached_property
    def heat_kernel(self):
        """Local heat-kernel coefficients of the scalar Laplacian: a0 = 1, a1 = R/6,
        a2 = (12 ΔR + 5R² - 2|Ric|² + 2|Riem|²)/360 (Gilkey; Vassilevich's review, eq. 4.28 with E = 0)."""
        n, gi, Rl = self.n, self.ginv, self.riemann_lower
        Ric, R = self.ricci, self.scalar
        ric2 = sum(gi[a, c] * gi[b, d] * Ric[a, b] * Ric[c, d] for a in range(n) for b in range(n) for c in range(n) for d in range(n))
        riem2 = sum(gi[a, e] * gi[b, f] * gi[c, g] * gi[d, h] * Rl[a][b][c][d] * Rl[e][f][g][h]
                    for a in range(n) for b in range(n) for c in range(n) for d in range(n)
                    for e in range(n) for f in range(n) for g in range(n) for h in range(n)
                    if Rl[a][b][c][d] != 0 and Rl[e][f][g][h] != 0)
        a2 = (12 * self.laplacian(R) + 5 * R ** 2 - 2 * ric2 + 2 * riem2) / 360
        return {"a0": sp.Integer(1), "a1": self._s(R / 6), "a2": self._s(a2),
                "|Ric|^2": self._s(ric2), "|Riem|^2": self._s(riem2)}
