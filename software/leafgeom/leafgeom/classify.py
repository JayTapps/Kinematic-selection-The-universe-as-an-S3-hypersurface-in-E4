"""Which classical classes a hypersurface belongs to, tested at sample points."""
import numpy as np


def classify(hs, points, tol=1e-8):
    pts = np.asarray(points, float)
    F = hs.frame(*[pts[:, i] for i in range(hs.n)])
    sig = F["sigma"]
    kap = np.sort(np.real(np.linalg.eigvals(F["S"])), axis=-1)
    sc = max(1.0, float(np.max(np.abs(kap))))
    const = lambda v, p: float(np.ptp(v)) < tol * sc ** p
    small = lambda v, p: bool(np.all(np.abs(v) < tol * sc ** p))
    n = hs.n
    out = {
        "umbilic everywhere (pieces of spheres or hyperplanes)": bool(np.all(np.ptp(kap, axis=-1) < tol * sc)),
        "minimal (σ1 = 0)": small(sig[..., 1], 1),
        "constant mean curvature": const(sig[..., 1], 1),
        "isoparametric (all σ_k constant)": all(const(sig[..., k], k) for k in range(1, n + 1)),
        "locally convex (principal curvatures of one sign)": bool(np.all(kap > 0) or np.all(kap < 0)),
        "flat (rank S ≤ 1)": all(small(sig[..., k], k) for k in range(2, n + 1)),
    }
    if n == 3:
        out["scalar-flat (σ2 = 0: the induced metric has R = 0)"] = small(sig[..., 2], 2)
        out["Gauss–Kronecker flat (σ3 = 0: the degenerate branch)"] = small(sig[..., 3], 3)
    return out
