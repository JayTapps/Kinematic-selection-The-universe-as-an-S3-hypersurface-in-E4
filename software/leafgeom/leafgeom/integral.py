"""Integral geometry of a closed hypersurface given over a coordinate box.

Curvature integrals    M_k = ∫ σ_k dA                 (k = 0..n)
Enclosed volume        V   = (1/(n+1)) ∫ (X·ν) dA
Quermassintegrals      W_0 = V,  W_k = (1/(n+1)) ∫ H_{k-1} dA   (Schneider's normalisation)
Minkowski formulas     ∫ (H_{k-1} - (X·ν) H_k) dA = 0,  k = 1..n   (a built-in correctness check)
Steiner polynomial     V(t) = V + Σ_k M_k t^{k+1}/(k+1)
Gauss–Bonnet–Hopf      M_n = vol(S^n) · deg(ν)
Alexandrov–Fenchel     W_k² ≥ W_{k-1} W_{k+1} for convex bodies; for n = 3 in curvature-integral
                       form, M_1² ≥ 3 M_0 M_2 and M_2² ≥ 3 M_1 M_3, equality on round spheres.
Reilly                 λ_1 ≤ (n/|M|) ∫ H_1² dA, equality only on round spheres.
"""
from math import comb, gamma, pi

import numpy as np

from ._util import gauss_grid


def sphere_volume(n):
    """Volume of the unit n-sphere."""
    return 2 * pi ** ((n + 1) / 2) / gamma((n + 1) / 2)


def integrals(hs, domain=None, npts=None):
    n = hs.n
    if domain is None:
        domain = getattr(hs, "domain", None)
        if domain is None:
            raise ValueError("give the coordinate box as domain=[(lo, hi), ...]")
    dom = [(float(lo), float(hi)) for lo, hi in domain]
    npts = npts or [40] * n
    mesh, W = gauss_grid(dom, npts)
    F = hs.frame(*mesh)
    dA, sig, p = F["dA"], F["sigma"], F["support"]
    I = lambda f: float(np.sum(W * f * dA))
    M = [I(sig[..., k]) for k in range(n + 1)]
    Hk = [sig[..., k] / comb(n, k) for k in range(n + 1)]
    V = I(p) / (n + 1)
    Wq = [V] + [I(Hk[k - 1]) / (n + 1) for k in range(1, n + 2)]
    area = M[0]
    out = {
        "M_k = ∫σ_k dA": M,
        "enclosed volume": V,
        "quermassintegrals W_k (Schneider)": Wq,
        "Minkowski residuals (should be 0)": [I(Hk[k - 1] - p * Hk[k]) / area for k in range(1, n + 1)],
        "Gauss map degree": M[n] / sphere_volume(n),
        "Steiner coefficients of V(t)": [V] + [M[k] / (k + 1) for k in range(n + 1)],
        "Reilly bound on λ1": n / area * I(Hk[1] ** 2),
        "AF deficits W_k² - W_{k-1}W_{k+1}": [Wq[k] ** 2 - Wq[k - 1] * Wq[k + 1] for k in range(1, n + 1)],
    }
    if n == 3:
        out["AF deficits, curvature form: M1²-3M0M2, M2²-3M1M3"] = [M[1] ** 2 - 3 * M[0] * M[2], M[2] ** 2 - 3 * M[1] * M[3]]
    k = np.real(np.linalg.eigvals(F["S"].reshape(-1, n, n)))
    kmax = float(np.max(k))
    out["principal curvature range"] = (float(np.min(k)), kmax)
    out["inner focal distance 1/max k"] = (1.0 / kmax) if kmax > 0 else float("inf")
    return out
