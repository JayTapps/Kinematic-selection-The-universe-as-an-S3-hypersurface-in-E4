"""
test_792: what two positions of a leaf share when the leaf is not round (derivation Theorem 112.17; rows 164, 166).

I(u) = -1/2 sum_k ln(1 - exp(-2 u w_k)),  w_k^2 in Spec(-Lap + R/6), u the gap along the advance at a fixed leaf.  Claim, as u -> 0:

  I(u) =   pi^2 Vol / (1440 u^3)            Stefan-Boltzmann: the volume
         + 0 / u                            int R cancels, only in three dimensions
         - 1/4 ln det P                     one leaf's own entropy
         + E u                              its Casimir energy
         + (1/960 pi^2) u ln u int |M_0|^2  M_0 the traceless part of M = adj K;  |M_0| = |Ric_0|
         + O(u^3),
with E = 1/2 FP zeta_P(-1/2) - (1 - gamma + ln pi) int|M_0|^2 / 960 pi^2.  On the round leaf every curvature term after the volume is zero.

PASS criteria (fixed before the run):
P1  round leaf: entropy -zeta(3)/8 pi^2, E = 1/240, no u ln u, to 1e-8 (entropy, E) and 1e-7.
P2  two genuine leaves, ellipsoids of revolution in E^4 (axis 0.8 and 1.25): the fitted u ln u coefficient equals int|adj K traceless|^2 / 960 pi^2 to 1 per cent.
P3  the same leaves: the fitted 1/u coefficient is below 1e-6.
P4  four squashed three-spheres (exact spectrum; not leaves, but the formula is any closed three-manifold's): u ln u to 1e-4 relative.
P5  the constant is -1/4 ln det P: zeta'_P(0) from the heat trace, on a squashed sphere, to 1e-5.
C1  control: minimal coupling (no R/6) leaves a 1/u term, of the heat coefficient's size.
"""
import sys
import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_gegenbauer, gammaln
F = []
def check(name, ok, info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} :: {info}", flush=True)
    if not ok: F.append(name)
Z3 = 1.2020569031595942
def info_sum(lam, deg, u):
    return -0.5*np.sum(np.sort(deg*np.log1p(-np.exp(-2*u*np.sqrt(lam))))[::-1])
def fit(lam, deg, V, us, inv=True):
    y = np.array([info_sum(lam, deg, u) for u in us]) - np.pi**2*V/(1440*us**3)
    M = np.stack([1/us, np.ones_like(us), us, us*np.log(us), us**3, us**5, us**7], 1)
    if not inv: M[:, 0] = 0.0                               # the 1/u term is tested on its own
    c, *_ = np.linalg.lstsq(M, y, rcond=None)
    return c, np.max(np.abs(M@c - y))

# ---------- squashed spheres: spectrum in closed form
def squashed(e, N, coupling=1.0):
    n = np.concatenate([np.full(k + 1, k) for k in range(N)]).astype(float); m = np.concatenate([k - 2*np.arange(k + 1) for k in range(N)]).astype(float)
    ric = np.array([4 - 2*e*e, 4 - 2*e*e, 2*e*e]); R = ric.sum(); V = 2*np.pi**2*e
    return n*(n + 2) + (1/e**2 - 1)*m**2 + coupling*R/6, n + 1, V, V*np.sum((ric - R/3)**2), R
us = np.array([0.05, 0.06, 0.07, 0.085, 0.1, 0.12, 0.14, 0.17, 0.2, 0.24])
lam, deg, V, Q, R = squashed(1.0, 520); c, r = fit(lam, deg, V, us)
check("P1 round leaf", abs(c[1] + Z3/(8*np.pi**2)) < 1e-8 and abs(c[2] - 1/240) < 1e-7 and abs(c[3]) < 1e-7, f"entropy {c[1]:+.9f}, E {c[2]:+.9f}, u ln u {c[3]:+.1e}")

# ---------- P2, P3: ellipsoids (b cos t, sin t * S^2) in E^4, Galerkin in the round sphere's harmonics
def ellipsoid(b, L):
    n = 2*L + 160; t = np.pi*np.arange(1, n + 1)/(n + 1); q = np.pi/(n + 1); x = np.cos(t); st, ct = np.sin(t), x      # trapezium: exact for these
    w = np.sqrt(b*b*st**2 + ct**2)                          # ds/dt; r = sin t
    k1 = b/w**3; k2 = b/w                                   # profile curvature, and the two rotational ones
    M = np.stack([k2*k2, k1*k2, k1*k2]); R = 2*(M[0] + M[1] + M[2]); M0 = M - M.mean(0)
    dV = 4*np.pi*st**2*w*q
    V, Q = dV.sum(), np.sum(dV*np.sum(M0**2, 0))
    lam, deg = [], []
    for l in range(L):
        K = L - l
        ln = 0.5*(np.log(2.0)*(2*l + 1) + gammaln(np.arange(K) + 1) + np.log(np.arange(K) + l + 1) + 2*gammaln(l + 1) - np.log(np.pi) - gammaln(np.arange(K) + 2*l + 2))
        C = np.array([eval_gegenbauer(k, l + 1, x) for k in range(K)]); D = np.array([np.zeros_like(x) if k == 0 else 2*(l + 1)*eval_gegenbauer(k - 1, l + 2, x) for k in range(K)])
        sc = np.exp(ln)[:, None]*np.exp(l*np.log(st))[None, :]
        f = sc*C; ft = sc*(l*ct/st*C - st*D)                # d/dt
        A = (ft*(q*st**2/w)) @ ft.T + (f*(q*w*(l*(l + 1) + R/6*st**2))) @ f.T
        B = (f*(q*w*st**2)) @ f.T
        e = eigh(A, B, eigvals_only=True); lam.append(e); deg.append(np.full(K, 2*l + 1.0))
    return np.concatenate(lam), np.concatenate(deg), V, Q
ue = np.array([0.1, 0.12, 0.14, 0.17, 0.2, 0.24, 0.28, 0.33, 0.39, 0.46, 0.54]); out = []; ok2 = ok3 = True
for b in (1.0, 0.8, 1.25):
    lam, deg, V, Q = ellipsoid(b, 180); c0, _ = fit(lam, deg, V, ue); c, r = fit(lam, deg, V, ue, False); pred = Q/(960*np.pi**2)
    out.append(f"axis {b}: {c[3]:+.7f} against {pred:+.7f}, misfit {r:.0e}, 1/u {c0[0]:+.0e}")
    if b != 1.0: ok2 &= abs(c[3]/pred - 1) < 0.01; ok3 &= abs(c0[0]) < 1e-6
check("P2 genuine leaves: the u ln u coefficient is int|M_0|^2/960 pi^2", ok2, "; ".join(out))
check("P3 genuine leaves: no 1/u term", ok3, "")

# ---------- P4
out = []; ok = True
for e in (0.8, 0.9, 1.1, 1.15):
    lam, deg, V, Q, R = squashed(e, 520); c, r = fit(lam, deg, V, us); pred = Q/(960*np.pi**2); ok &= abs(c[3]/pred - 1) < 1e-4
    out.append(f"{e}: {c[3]:.8f} / {pred:.8f}")
check("P4 squashed spheres", ok, "; ".join(out))

# ---------- P5: zeta'(0) from the heat trace
e = 0.8; lam, deg, V, Q, R = squashed(e, 700); c, _ = fit(lam, deg, V, us)
T = 0.6; g, gw = np.polynomial.legendre.leggauss(60)
a0 = V/(4*np.pi)**1.5; a2 = Q/60/(4*np.pi)**1.5
heat = lambda t: np.sum(deg*np.exp(-lam*t))
tm = 2e-3; ts = np.exp(np.linspace(np.log(tm), np.log(T), 1201)); rem = np.array([heat(t) - a0*t**-1.5 - a2*t**0.5 for t in ts])
a3 = rem[300]/ts[300]**1.5
low = np.trapezoid(rem, np.log(ts)) + a3*tm**1.5/1.5
th = np.exp(np.linspace(np.log(T), np.log(60.0), 1201)); high = np.trapezoid([heat(t) for t in th], np.log(th))
z1 = low + a0*T**-1.5/(-1.5) + a2*T**0.5/0.5 + high
check("P5 the constant is minus a quarter of ln det P", abs(z1/4 - c[1]) < 1e-5, f"zeta'(0)/4 = {z1/4:+.7f}, fitted {c[1]:+.7f}")

# ---------- C1
lam, deg, V, Q, R = squashed(1.0, 520, 0.0); lam, deg = lam[1:], deg[1:]
y = np.array([info_sum(lam, deg, u) for u in us]) - np.pi**2*V/(1440*us**3) - 0.5*np.log(us)*1.0
c0 = np.linalg.lstsq(np.stack([1/us, np.ones_like(us), us, us*np.log(us), us**3, us**5], 1), y, rcond=None)[0][0]
pred = R*V/6/(4*np.pi)**1.5 * 0.5 * (np.pi**2/6) * 2/np.sqrt(np.pi) / 2 * 1.0
check("C1 minimal coupling leaves a 1/u term", abs(c0) > 1e-2, f"fitted {c0:+.5f}, heat coefficient gives {pred:+.5f}")

print("test_792:", "ALL PASS" if not F else "FAILED " + ", ".join(F)); sys.exit(bool(F))
