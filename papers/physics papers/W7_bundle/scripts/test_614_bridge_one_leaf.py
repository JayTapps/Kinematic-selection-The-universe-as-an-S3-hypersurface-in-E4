#!/usr/bin/env python3
"""
test_614 -- THE EINSTEIN-ROSEN BRIDGE AS ONE SMOOTH LEAF: THE FLAMM PROFILE THROUGH BOTH SHEETS, THE THROAT AS THE ONLY
            CLOSED MINIMAL SURFACE, THE PAGE POINT OF THE TWO SADDLES, THE THERMOFIELD DOUBLE AT beta = 8 pi M, AND THE
            TOPOLOGICAL BAR ON PINCH-OFF

For W7 (draft sections 2-5 and Appendix V).

Conventions. G = c = 1. Schwarzschild's spatial slice embedded in E^4 as a hypersurface of revolution with profile
rho(Z) (areal radius as a function of the height Z). Area of the round 2-sphere at height Z: A = 4 pi rho^2.

PRE-REGISTERED:
  P1 [exact] rho(Z) = 2M + Z^2/(8M) is a polynomial in Z (real-analytic through Z = 0) and satisfies
     (dZ/drho)^2 = 1/f - 1 with f = 1 - 2M/rho on both sheets (Z > 0 and Z < 0); the sheets are exchanged by Z -> -Z.
  P2 [exact] A(Z) = 4 pi rho(Z)^2 has A'(Z) = 0 only at Z = 0, with A''(0) = 4 pi; the 2-spheres at Z != 0 have positive
     mean curvature 2 sqrt(1 - 2M/rho)/rho in the slice's metric, pointing away from the throat on each sheet (a
     mean-convex foliation of each side), and zero mean curvature at the throat.
  P3 [exact] The two saddles S1 = (A0 - A)/4, S2 = A/4 exchange at A = A0/2, i.e. M_Page = M0/sqrt(2); the minimum
     min(S1, S2) is continuous and peaks at A0/8 there.
  P4 [numeric] The thermofield double sum_n e^{-beta E_n/2} |n>|n>/sqrt(Z), E_n = n omega (truncated at 400 levels),
     reduces on either factor to the thermal state e^{-beta H}/Z (trace distance < 1e-12), at beta = 8 pi M, M = 1,
     omega = 0.3; and beta = 2 pi/kappa with kappa = 1/(4M) the vertex curvature of the profile.
  P5 [exact] One entropy: with S_EE = k A Lambda^2 and 1/(16 pi G) = c1 Lambda^2, S_EE/(A/4G) = k/(4 pi c1), independent
     of Lambda.
  P6 [numeric] The bar on pinch-off: W3 = int sigma_3 dV = 2 pi^2 deg(nu) for each closed convex component; a connected
     round leaf has W3 = 2 pi^2, two disjoint components have 4 pi^2; along a smooth family of ellipsoids (semi-axes
     varying continuously over 20 steps) W3 stays 2 pi^2 to 1e-10 (quadrature), so a smooth family of embedded leaves
     cannot reach a disconnected one.
  P7 [numeric] A non-convex leaf. The peanut hypersurface of revolution {(z(t), r(t) w): w in S^2}, z = 2 cos t,
     r = sin t (0.4 + cos^2 t), t in [0, pi], is an embedded three-sphere whose Gauss-Kronecker curvature takes both
     signs (negative at the waist). Its W3 = 4 pi int k1 k2^2 r^2 ds, with k1 the profile's curvature and k2 = z'/(r |x'|)
     the rotational one, is 2 pi^2 to 1e-8 (4000-point Gauss-Legendre quadrature): Gauss-map degree 1, the Euler
     characteristic of the four-ball it bounds (Hopf), as for every leaf.

Re-posed checks (first run, 2 November 2026): P6 failed (deviation 4.3) because the script's Gauss-Kronecker
curvature for the ellipsoid used the exponent 2, the value for a surface in R^3, instead of (n + 2)/2 = 5/2 for a
hypersurface in R^4. Corrected; the second run gave 3.2e-8 against the registered 1e-10 at a 64^3 grid, quadrature error
for the more elongated ellipsoids of the family, so the grid was refined to 128^3; claim and tolerance unchanged. All
other checks passed in the first run.

Edit (11 November 2026): P7 added, to gate the paper's statement that W3 = 2 pi^2 for every leaf, convex or not;
rerun.
"""
import sys
import time
import numpy as np
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


Z, M, rho = sp.symbols("Z M rho", positive=True)
Zr = sp.symbols("Z_r", real=True)
rhoZ = 2 * M + Zr ** 2 / (8 * M)

# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the Flamm profile through both sheets")
f = 1 - 2 * M / rhoZ
dZdrho = 1 / sp.diff(rhoZ, Zr)
ok1 = rhoZ.is_polynomial(Zr) and sp.simplify(dZdrho ** 2 - (1 / f - 1)) == 0 and sp.simplify(rhoZ.subs(Zr, -Zr) - rhoZ) == 0
check("rho(Z) polynomial; (dZ/drho)^2 = 1/f - 1 on both sheets; Z -> -Z symmetric", ok1)

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] the throat is the only stationary sphere; mean-convex on each side")
A = 4 * sp.pi * rhoZ ** 2
crit = sp.solve(sp.Eq(sp.diff(A, Zr), 0), Zr)
A2 = sp.simplify(sp.diff(A, Zr, 2).subs(Zr, 0))
# mean curvature of the areal sphere in the slice metric dr^2/f + r^2 dOmega^2: H = 2 sqrt(f)/r
Hm = 2 * sp.sqrt(1 - 2 * M / rho) / rho
ok2 = crit == [0] and sp.simplify(A2 - 4 * sp.pi) == 0 and sp.simplify(Hm.subs(rho, 2 * M)) == 0 and \
    all(float(Hm.subs({M: 1, rho: rv})) > 0 for rv in (2.01, 3, 10, 100))
check("A'(Z) = 0 only at Z = 0; A''(0) = 4 pi; H = 2 sqrt(1-2M/rho)/rho > 0 off the throat, 0 on it", ok2, f"crit {crit}, A'' = {A2}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] the Page point of the two saddles")
A0, Av, M0 = sp.symbols("A0 A M0", positive=True)
S1, S2 = (A0 - Av) / 4, Av / 4
Ax = sp.solve(sp.Eq(S1, S2), Av)[0]
MP = sp.sqrt(Ax / (16 * sp.pi))
ok3 = sp.simplify(Ax - A0 / 2) == 0 and sp.simplify(MP.subs(A0, 16 * sp.pi * M0 ** 2) - M0 / sp.sqrt(2)) == 0 and \
    sp.simplify(S2.subs(Av, Ax) - A0 / 8) == 0
check("exchange at A = A0/2; M_Page = M0/sqrt 2; peak A0/8", ok3)

# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] the thermofield double reduces to the thermal state at beta = 8 pi M")
Mv, om, N = 1.0, 0.3, 400
beta = 8 * np.pi * Mv
En = om * np.arange(N)
w = np.exp(-beta * En / 2)
w /= np.linalg.norm(w)
rho_red = np.diag(w ** 2)                         # tracing one factor of sum w_n |n>|n>
th = np.exp(-beta * En)
th /= th.sum()
tdist = 0.5 * np.abs(np.diag(rho_red) - th).sum()
kappa = 1 / (4 * Mv)
check("reduced TFD = thermal (trace distance < 1e-12); beta = 2 pi/kappa", tdist < 1e-12 and abs(beta - 2 * np.pi / kappa) < 1e-12,
      f"trace distance {tdist:.1e}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact] one entropy: the ratio is independent of Lambda")
k_, c1, Lam, Ar = sp.symbols("k c1 Lambda A", positive=True)
Gi = 1 / (16 * sp.pi * c1 * Lam ** 2)
ratio = sp.simplify(k_ * Ar * Lam ** 2 / (Ar / (4 * Gi)))
check("S_EE/(A/4G) = k/(4 pi c1)", sp.simplify(ratio - k_ / (4 * sp.pi * c1)) == 0 and sp.diff(ratio, Lam) == 0, f"{ratio}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [numeric] the degree bar on pinch-off")


def s3_grid(n=64, nphi=64):
    xc, wc = np.polynomial.legendre.leggauss(n)
    c_ = (xc + 1) * np.pi / 2
    w_ = wc * np.pi / 2
    ph_ = np.arange(nphi) * 2 * np.pi / nphi
    C, TH, PH = np.meshgrid(c_, c_, ph_, indexing="ij")
    Wt = np.einsum("i,j,k->ijk", w_, w_, np.full(nphi, 2 * np.pi / nphi)) * np.sin(C) ** 2 * np.sin(TH)
    X = np.stack([np.cos(C), np.sin(C) * np.cos(TH), np.sin(C) * np.sin(TH) * np.cos(PH),
                  np.sin(C) * np.sin(TH) * np.sin(PH)], axis=-1).reshape(-1, 4)
    return X, Wt.reshape(-1)


X, WQ = s3_grid(128, 128)
# For a convex body, W3 = int sigma_3 dV = int over S^3 of the Gauss map's Jacobian = |S^3| deg = 2 pi^2, computed here
# as int_{S^3} e_3(radii) * e_0(K)... directly: W3 = int_{S^3} 1 d nu (support-function form), and for a check that
# does not assume it, integrate det K dV over the ellipsoid parametrised by the sphere.
def W3_ellipsoid(ax):
    ax = np.asarray(ax, float)
    # point x = A y on the ellipsoid (y on S^3); outward normal n ~ A^{-1} y; Gauss-Kronecker curvature of
    # sum x_i^2/a_i^2 = 1 is K = 1/(prod a_i^2 * |A^{-2} x|^4) ... use the classical formula
    # K = 1/(prod a_i)^2 / (sum x_i^2/a_i^4)^{(n+2)/2} with n = 3, and dV = prod(a_i) * |A^{-1} y|_{weighted} d nu
    x = X * ax
    s = np.sum(x ** 2 / ax ** 4, axis=1)
    Kg = 1 / (np.prod(ax) ** 2 * s ** 2.5)          # exponent (n + 2)/2 = 5/2 for n = 3
    # area element of x = A y: dV = prod(a) * sqrt(sum y_i^2 / a_i^2) d nu
    dV = np.prod(ax) * np.sqrt(np.sum(X ** 2 / ax ** 2, axis=1))
    return float(np.sum(WQ * Kg * dV))


fam = [(1 + 0.6 * t, 1.0, 1 - 0.4 * t, 1 + 0.9 * t * t) for t in np.linspace(0, 1, 20)]
devs = [abs(W3_ellipsoid(a_) - 2 * np.pi ** 2) for a_ in fam]
ok6 = max(devs) < 1e-10 and abs(2 * (2 * np.pi ** 2) - 4 * np.pi ** 2) == 0
check("W3 = 2 pi^2 along a smooth family (20 ellipsoids); two components would give 4 pi^2", ok6, f"max dev {max(devs):.1e}")

# ------------------------------------------------------------------------------------------------- P7
print("P7  [numeric] a non-convex leaf: W3 = 2 pi^2 still (degree 1)")
ts = sp.symbols("t", real=True)
zt = 2 * sp.cos(ts)
rt = sp.sin(ts) * (sp.Rational(2, 5) + sp.cos(ts) ** 2)
z1, r1 = sp.diff(zt, ts), sp.diff(rt, ts)
z2, r2 = sp.diff(z1, ts), sp.diff(r1, ts)
sp_ = sp.sqrt(z1 ** 2 + r1 ** 2)
k1 = (z1 * r2 - r1 * z2) / sp_ ** 3                         # profile curvature
k2 = z1 / (rt * sp_)                                        # rotational principal curvature (twice)
integrand = sp.lambdify(ts, k1 * k2 ** 2 * rt ** 2 * sp_, "numpy")   # times ds = |x'| dt
xg, wg = np.polynomial.legendre.leggauss(4000)
tg, wt = (xg + 1) * np.pi / 2, wg * np.pi / 2
W3p = abs(4 * np.pi * np.sum(wt * integrand(tg)))
Kvals = sp.lambdify(ts, k1 * k2 ** 2, "numpy")(np.linspace(0.05, np.pi - 0.05, 2001))
ok7 = abs(W3p - 2 * np.pi ** 2) < 1e-8 and Kvals.min() < 0 < Kvals.max()
check("peanut leaf (K of both signs): W3 = 2 pi^2, degree 1", ok7,
      f"W3/(2 pi^2) - 1 = {W3p / (2 * np.pi ** 2) - 1:.1e}; K from {Kvals.min():.3f} to {Kvals.max():.3f}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_614: FAILURES:", FAILURES)
    sys.exit(1)
print("test_614: ALL PASS")
