"""x12b -- gate 3c of x12, re-posed after it failed.

What happened. x12's 3c simulated the bridge as 800 sine modes on a 1500-point grid and compared the relief's
first two moments with sqrt(pi/2) and pi^2/6 at 1.5%. It came out 3.5% and 6.5% low. The maximum of a path
sampled on a grid falls short of the true maximum by about 0.58 * sqrt(dt) at each end (a known bias), and
cutting the modes lowers it further. So the miss is the discretisation, not the law: x12's 3a-3b-3d confirm the
law itself by exact quadrature. The claim is unchanged; the test is re-posed so the bias is removed.

Registered before this run: exact bridges on grids of N = 1000 and N = 4000 steps (same paths, the coarse
grid read off the fine one), Richardson-extrapolated in sqrt(dt): E_inf = 2 E_4000 - E_1000.
Gate: E[R] = sqrt(pi/2) and E[R^2] = pi^2/6, each to 1%.
"""
import math
import numpy as np

rng = np.random.default_rng(20261112)
NF, NS, CH = 4000, 24000, 2000
r_f, r_c = [], []
t = np.arange(1, NF + 1)/NF
for _ in range(NS//CH):
    w = np.cumsum(rng.standard_normal((CH, NF)), axis=1)/math.sqrt(NF)
    b = w - w[:, -1:]*t                      # Brownian bridge on the fine grid (b(0) = b(1) = 0)
    r_f.append(np.maximum(b.max(axis=1), 0) - np.minimum(b.min(axis=1), 0))
    bc = b[:, 3::4]                          # the same paths on the coarse grid
    r_c.append(np.maximum(bc.max(axis=1), 0) - np.minimum(bc.min(axis=1), 0))
r_f, r_c = np.concatenate(r_f), np.concatenate(r_c)
m1 = 2*r_f.mean() - r_c.mean()
m2 = 2*(r_f**2).mean() - (r_c**2).mean()
print(f"E[R]:   coarse {r_c.mean():.4f}  fine {r_f.mean():.4f}  extrapolated {m1:.4f}   sqrt(pi/2) = {math.sqrt(math.pi/2):.4f}")
print(f"E[R^2]: coarse {(r_c**2).mean():.4f}  fine {(r_f**2).mean():.4f}  extrapolated {m2:.4f}   pi^2/6 = {math.pi**2/6:.4f}")
ok = abs(m1/math.sqrt(math.pi/2) - 1) < 0.01 and abs(m2/(math.pi**2/6) - 1) < 0.01
print(("PASS  " if ok else "FAIL  ") + "3c' the bridge's relief has E[R] = sqrt(pi/2) and E[R^2] = pi^2/6 (to 1%, bias removed)")
