"""Realizability of a Riemannian 3-metric as a hypersurface of a space form of curvature c.

The Gauss equation inverts in closed form in three dimensions. With
    M = -G - c·Id      (G the Einstein endomorphism),
a hypersurface with shape operator S has M = adj(S), so det M = (det S)² and, where
det M > 0,
    S = ± adj(M) / sqrt(det M).
Then realizability is the Codazzi equation for that S, and on det M > 0 the realization is
rigid (Beez–Killing). M positive definite means the realization is locally convex.

    det M < 0      no realization (the Gauss equation has no real solution);
    det M > 0      one candidate S up to sign; Codazzi decides; rigid;
    det M = 0      degenerate branch: the Gauss equation leaves S undetermined (rank S ≤ 2,
                   the Sbrana–Cartan regime); a compact hypersurface always has an elliptic
                   point, so a compact metric with det M ≡ 0 is never realizable.

All statements are local and C²: by Nash–Kuiper every metric is realizable at C¹.
References: J. Thrussell, "The Einstein adjugate and the Codazzi obstruction" (Zenodo);
the atlas of the Thurston geometries in the companion paper.
"""
from functools import cached_property

import numpy as np
import sympy as sp

from ._util import simp, lam, lam_matrix, is_zero
from .metric import Metric


class Realizability:
    def __init__(self, metric, c=0, sign=1, simplify="simplify"):
        if metric.n != 3:
            raise NotImplementedError("the closed-form Gauss inversion is three-dimensional")
        self.metric = metric
        self.c = sp.sympify(c)
        self.sign = sign
        self._how = simplify

    def _s(self, e):
        return simp(e, self._how)

    @cached_property
    def M(self):
        """M = -G - c·Id as a (1,1) tensor."""
        m = self.metric
        return self._s(-m.mixed(m.einstein) - self.c * sp.eye(3))

    @cached_property
    def detM(self):
        return self._s(self.M.det())

    @cached_property
    def shape(self):
        """Candidate shape operator S = sign · adj(M)/sqrt(det M), valid where det M > 0."""
        return self._s(self.sign * self.M.adjugate() / sp.sqrt(self.detM))

    @cached_property
    def h(self):
        """Candidate second fundamental form h_ij = g_ik S^k_j."""
        return self._s(self.metric.g * self.shape)

    @cached_property
    def codazzi(self):
        """C_ijk = ∇_i h_jk - ∇_j h_ik (zero exactly when the candidate is realizable)."""
        D = self.metric.covariant_derivative_02(self.h)
        return [[[self._s(D[i][j][k] - D[j][i][k]) for k in range(3)] for j in range(3)] for i in range(3)]

    def codazzi_is_zero(self):
        return all(is_zero(v, self.metric.x) for A in self.codazzi for B in A for v in B)

    # ---- pointwise diagnostics ----------------------------------------------------------
    def at(self, *point):
        """Branch, convexity and the Codazzi residual at a point."""
        x = self.metric.x
        pt = [float(p) for p in point]
        d = float(np.real(lam(x, self.detM)(*pt)))
        Mv = np.real(lam_matrix(x, self.M)(*pt))
        gv = np.real(lam_matrix(x, self.metric.g)(*pt))
        # eigenvalues of the g-self-adjoint endomorphism M
        ev = np.sort(np.real(np.linalg.eigvals(Mv)))
        out = {"det M": d, "eigenvalues of M": ev}
        if abs(d) < 1e-12:
            out["branch"] = "degenerate (det M = 0): Gauss leaves S undetermined; Sbrana–Cartan regime"
            out["rank M"] = int(np.sum(np.abs(ev) > 1e-9))
            return out
        if d < 0:
            out["branch"] = "excluded: det M < 0, the Gauss equation has no real solution"
            return out
        out["branch"] = "nondegenerate (det M > 0): one candidate S up to sign; rigid"
        out["convex"] = bool(np.all(ev > 0))
        S = np.real(lam_matrix(x, self.shape)(*pt))
        out["principal curvatures (candidate)"] = np.sort(np.real(np.linalg.eigvals(S)))
        C = np.array([[[np.real(lam(x, self.codazzi[i][j][k])(*pt)) for k in range(3)] for j in range(3)] for i in range(3)])
        scale = max(1.0, float(np.max(np.abs(Mv))) * float(np.max(np.abs(gv))))
        out["max |Codazzi|"] = float(np.max(np.abs(C)))
        out["Codazzi holds"] = bool(out["max |Codazzi|"] < 1e-8 * scale)
        return out

    def verdict(self, points):
        """Combine pointwise diagnostics over sample points into a local verdict."""
        res = [self.at(*p) for p in points]
        dets = [r["det M"] for r in res]
        if all(abs(d) < 1e-12 for d in dets):
            return "degenerate branch everywhere sampled (det M ≡ 0): undetermined by Gauss; not realizable if compact", res
        if any(d < -1e-12 for d in dets):
            return "not realizable: det M < 0 at a sampled point", res
        if all(r.get("Codazzi holds", False) for r in res if r["det M"] > 1e-12):
            conv = all(r.get("convex", False) for r in res if r["det M"] > 1e-12)
            return ("locally realizable and rigid" + (", locally convex" if conv else ", not convex (indefinite branch)")), res
        return "not realizable: det M > 0 but the Codazzi equation fails", res


def realizability(metric, c=0, sign=1, simplify="simplify"):
    return Realizability(metric, c=c, sign=sign, simplify=simplify)


def milnor(l1, l2, l3):
    """Algebraic gate for a unimodular Lie group with Milnor constants (λ1, λ2, λ3):
    Ric_i = 2 μ_j μ_k with μ_i = (-λ_i + λ_j + λ_k)/2. Returns Ric, R, M and det M (flat ambient)."""
    lams = [sp.nsimplify(l) for l in (l1, l2, l3)]
    mu = [(-lams[i] + lams[(i + 1) % 3] + lams[(i + 2) % 3]) / 2 for i in range(3)]
    ric = [2 * mu[(i + 1) % 3] * mu[(i + 2) % 3] for i in range(3)]
    R = sum(ric)
    M = [-(r - R / 2) for r in ric]
    return {"Ric": ric, "R": R, "M": M, "det M": sp.simplify(M[0] * M[1] * M[2])}
