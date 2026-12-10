#!/usr/bin/env python3
"""
test_607 -- WHAT TWO NESTED ROUND SPHERES IN FLAT R^4 SHARE UNDER THE FREE MASSLESS FIELD: CANONICAL CORRELATIONS
            e^{-n tau} (MULTIPLICITY n^2) WITH tau THE INVERSIVE DISTANCE; HALF A THERMAL PARTITION FUNCTION AT
            beta = 2 tau; THREE TERMS (STEFAN-BOLTZMANN, THE ONE-SPHERE ENTROPY, THE CASIMIR ENERGY); E_4 DUALITY

For S2 (draft sections 2-5 and Appendix V).

Conventions. The Euclidean free massless scalar on R^4 with covariance K(x, y) = 1/(4 pi^2 |x - y|^2). Spheres
S_a = {|x| = a} and S_b = {|x - d e_1| = b}, nested (d < b - a). Inversive distance tau: cosh tau = (a^2 + b^2 - d^2)/(2ab).
Normalised measure d mu on the unit S^3. Zonal functions of x_1 on S^3 have measure (2/pi) sqrt(1 - t^2) dt, and the
Chebyshev polynomials of the second kind U_l are orthonormal for it. I(u) = -(1/2) sum_n n^2 ln(1 - e^{-2nu}).

PRE-REGISTERED:
  P1 [numeric] Concentric spheres (a, b) = (1, 1.7): the degree-l correlation coefficient of the field's components on
     the two spheres, lambda_l(a, b)/sqrt(lambda_l(a, a) lambda_l(b, b)) from Funk-Hecke, equals (a/b)^(l+1), l = 0..6,
     to 1e-20.
  P2 [numeric] A Gaussian pair with correlation c shares -(1/2) ln(1 - c^2) (from the 2 x 2 determinant formula,
     c = 0.37, to 1e-14); so concentric spheres share I(ln(b/a)).
  P3 [numeric] Non-concentric nested spheres (a, b, d) = (1, 2.2, 0.6): (a) the Moebius identity
     |phi(x) - phi(y)|^2 = Omega(x) Omega(y) |x - y|^2 for an inversion phi(x) = c + rho^2 (x - c)/|x - c|^2, with
     Omega = rho^2/|x - c|^2 (random points, 1e-12); (b) inversion about a limit point of the pair's pencil sends them to a
     concentric pair of radius ratio e^tau (1e-12); (c) the canonical correlations of the field's zonal components on the
     two spheres, computed directly from the cross-covariance (Chebyshev basis to degree 30, 2D quadrature), are
     e^{-n tau}, n = 1..5, to 1e-8; (d) at fixed radii tau is largest, so I least, at d = 0.
  P4 [numeric, mpmath 50 digits] (a) the Mellin transform of I at s = 5 and s = 6.5 (re-posed: s = 8) equals
     (1/2) Gamma(s) 2^{-s} zeta(s+1) zeta(s-2) to 1e-30; (b) I(u) = pi^4/(720 u^3) - zeta(3)/(8 pi^2) + u/240 + R(u) with
     R(u) = -sum_m sigma_3(m) (pi^2/(2 m u^2) + 1/(2 m^2 u) + 1/(4 m^3 pi^2)) e^{-2 m pi^2/u}, at u = 0.1, 0.5, 1.3, 2.5,
     to 1e-40 relative.
  P5 [exact + numeric] The constant is the one-sphere entropy: -zeta(3)/(8 pi^2) = (1/2) zeta'(-2) (1e-45), and the
     zeta-regularised Gaussian entropy of the trace on one sphere, -(1/2) ln det_zeta(c B), with zeta_{cB}(s) =
     c^{-s} zeta(s - 2), is (1/2) zeta'(-2) for every c > 0 (c = 1, 2, 7.3; 1e-45), because zeta(-2) = 0.
  P6 [exact + numeric] The Casimir term: (1/2) zeta(-3) = 1/240, and with the zero-point energy E_0 = (1/2) sum n^3 :=
     (1/2) zeta(-3), (1/2) ln Z(2u) = -u/240 + I(u), so I(u) - u/240 - pi^4/(720 u^3) + zeta(3)/(8 pi^2) = R(u) - u/120
     ... i.e. (1/2) ln Z(2u) has no linear term: its small-u expansion is pi^4/(720 u^3) - zeta(3)/(8 pi^2) + R(u)
     (u = 0.2, 1e-40).
  P7 [numeric] I'(u) = (1 - E_4(i u/pi))/240 with E_4 = 1 + 240 sum sigma_3(m) e^{-2mu} (u = 0.7, 1e-40); the duality
     I'(u) - 1/240 = (pi/u)^4 [I'(pi^2/u) - 1/240] (u = 0.7, 1.9; 1e-40); Ramanujan's formula with a b = pi^2,
     (zeta(3)/2 + S(a))/a + (zeta(3)/2 + S(b))/b = a^2/180 + pi^2/36 + b^2/180, S(a) = sum k^{-3}/(e^{2ak} - 1)
     (a = 1.1, 1e-40).

Re-posed checks (first run, 2 November 2026). P4(a) failed: the Mellin transform was evaluated as the Dirichlet series
sum sigma_3(m) m^{-1} (2m)^{-s}, whose arithmetic coefficients defeat mpmath's nsum extrapolation. It is now evaluated as
the equal double series sum_{n,k} n^2 k^{-1} (2nk)^{-s} (the termwise Mellin transform of the defining sum), compared with
the same closed form at the same tolerance. P4(b) failed at 1.04e-40 against 1e-40 at 50-digit working precision; the
working precision for P4 was raised to 60 digits, tolerance unchanged. Second run: both still failed. (a) At s = 5 the
double series matched to 1.7e-61; at s = 6.5 mpmath's nsum is itself inaccurate (5.7e-17) on the non-integer power tail
n^{-4.5}, as the product of two one-dimensional nsums shows. The check is now made at s = 5 and s = 8 (integer powers),
same tolerance. (b) The remainder R(u) was truncated at m = 12, which at u = 2.5 leaves about 1e-40 relative; it is
now summed to m = 30, tolerance unchanged. The claims are unchanged. P4 was registered in the docstring as s = 5 and
6.5; it now reads s = 5 and 8.
"""
import sys
import time
import numpy as np
import mpmath as mp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [numeric] concentric spheres: correlation (a/b)^(l+1) per degree")
mp.mp.dps = 30


def fh_ab(a, b, ll):
    # Funk-Hecke eigenvalue (w.r.t. d nu on the unit S^3) of K(a x, b y) = 1/(4 pi^2 (a^2 + b^2 - 2ab cos th))
    if a == b:
        k = lambda th: 1 / (4 * mp.pi ** 2 * a ** 2 * (2 * mp.sin(th / 2)) ** 2)
    else:
        k = lambda th: 1 / (4 * mp.pi ** 2 * (a ** 2 + b ** 2 - 2 * a * b * mp.cos(th)))
    f = lambda th: k(th) * mp.sin((ll + 1) * th) / ((ll + 1) * mp.sin(th)) * mp.sin(th) ** 2
    return 4 * mp.pi * mp.quad(f, [0, mp.pi / 4, mp.pi / 2, mp.pi])


a1, b1 = mp.mpf(1), mp.mpf("1.7")
dev1 = max(abs(fh_ab(a1, b1, ll) / mp.sqrt(fh_ab(a1, a1, ll) * fh_ab(b1, b1, ll)) - (a1 / b1) ** (ll + 1)) for ll in range(7))
check("correlation = (a/b)^(l+1), l = 0..6", dev1 < mp.mpf("1e-20"), f"max dev {mp.nstr(dev1, 3)}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [numeric] Gaussian pair: I = -(1/2) ln(1 - c^2)")
c = 0.37
S = np.array([[1.0, c], [c, 1.0]]) * 2.5
Ipair = 0.5 * np.log(S[0, 0] * S[1, 1] / np.linalg.det(S))
check("(1/2) ln(det S_a det S_b / det S) = -(1/2) ln(1 - c^2)", abs(Ipair + 0.5 * np.log(1 - c ** 2)) < 1e-14,
      f"{Ipair:.15f}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] non-concentric spheres: Moebius invariance and canonical correlations e^{-n tau}")
rng = np.random.default_rng(605)
cc = rng.normal(size=4) * 3
rho = 1.7
inv = lambda x: cc + rho ** 2 * (x - cc) / np.sum((x - cc) ** 2)
Om = lambda x: rho ** 2 / np.sum((x - cc) ** 2)
devm = 0.0
for _ in range(20):
    x, y = rng.normal(size=4), rng.normal(size=4)
    lhs = np.sum((inv(x) - inv(y)) ** 2)
    rhs = Om(x) * Om(y) * np.sum((x - y) ** 2)
    devm = max(devm, abs(lhs - rhs) / rhs)
check("(a) |phi(x) - phi(y)|^2 = Omega(x) Omega(y) |x - y|^2 for an inversion", devm < 1e-12, f"max rel dev {devm:.1e}")

a, b, d = 1.0, 2.2, 0.6
tau = np.arccosh((a * a + b * b - d * d) / (2 * a * b))
# limit points of the coaxal pencil on the e1 axis: points p with equal power w.r.t. both circles in the
# inversive sense: p^2 - a^2 = lambda ... solve (p^2 - a^2) and ((p - d)^2 - b^2) proportional with p real: the limit
# points are the two real points p with p q = a^2 and (p - d)(q - d) = b^2 for the inverse pair (p, q).
# Solve: q = a^2/p; (p - d)(a^2/p - d) = b^2  ->  -d p^2 + (a^2 + d^2 - b^2) p - d a^2 = 0
A_, B_, C_ = -d, a * a + d * d - b * b, -d * a * a
p_lim = [(-B_ + sg * np.sqrt(B_ * B_ - 4 * A_ * C_)) / (2 * A_) for sg in (1, -1)]
p0 = [p for p in p_lim if abs(p) < a][0]          # the limit point inside the inner sphere


def image_sphere(center, radius, cpt):
    # image of the sphere |x - center| = radius (center on the e1 axis) under inversion about cpt*e1 with rho = 1:
    # intersections with the axis go to cpt + 1/(x - cpt)
    xs = [center - radius, center + radius]
    ys = [cpt + 1.0 / (xx - cpt) for xx in xs]
    return (ys[0] + ys[1]) / 2, abs(ys[0] - ys[1]) / 2


ca, ra = image_sphere(0.0, a, p0)
cb, rb = image_sphere(d, b, p0)
ok_conc = abs(ca - cb) < 1e-12 and abs(np.log(max(ra, rb) / min(ra, rb)) - tau) < 1e-12
check("(b) inversion about a limit point gives a concentric pair with ratio e^tau", ok_conc,
      f"centres {ca:.12f}, {cb:.12f}; ln ratio {np.log(max(ra, rb) / min(ra, rb)):.12f}, tau {tau:.12f}")

# (c) canonical correlations in the zonal sector, computed directly
L = 30
nq = 120
xg, wg = np.polynomial.legendre.leggauss(nq)
th = (xg + 1) * np.pi / 2
wth = wg * np.pi / 2
t = np.cos(th)
wt = (2 / np.pi) * np.sin(th) ** 2 * wth          # zonal measure (2/pi) sqrt(1 - t^2) dt in the angle variable
U = np.array([np.sin((l + 1) * th) / np.sin(th) for l in range(L + 1)])   # U_l(cos th)
T1, T2 = np.meshgrid(t, t, indexing="ij")
S1, S2_ = np.sqrt(1 - T1 ** 2), np.sqrt(1 - T2 ** 2)
# |a x - (d e1 + b y)|^2 = a^2 + b^2 + d^2 - 2 a d t1 + 2 b d t2 - 2 a b (t1 t2 + s1 s2 s), s uniform on [-1, 1]
Aq = a * a + b * b + d * d - 2 * a * d * T1 + 2 * b * d * T2 - 2 * a * b * T1 * T2
Bq = 2 * a * b * S1 * S2_
# average over s of 1/(A - B s) = (1/(2B)) ln((A + B)/(A - B)); limit 1/A when B -> 0
with np.errstate(divide="ignore", invalid="ignore"):
    avg = np.where(Bq > 1e-14, np.log((Aq + Bq) / (Aq - Bq)) / (2 * Bq), 1 / Aq)
Kab = avg / (4 * np.pi ** 2)
C = (U * wt) @ Kab @ (U * wt).T
# auto-covariances in the zonal basis (d mu-normalised): diagonal, lambda_l(r, r)/(2 pi^2) = 1/(2 (l+1) r^2)/(2 pi^2)
Da = np.array([1 / (2 * (l + 1) * a * a) / (2 * np.pi ** 2) for l in range(L + 1)])
Db = np.array([1 / (2 * (l + 1) * b * b) / (2 * np.pi ** 2) for l in range(L + 1)])
M = C / np.sqrt(np.outer(Da, Db))
sv = np.linalg.svd(M, compute_uv=False)
target = np.exp(-tau * np.arange(1, 6))
devc = float(np.max(np.abs(sv[:5] - target)))
check("(c) zonal canonical correlations = e^{-n tau}, n = 1..5", devc < 1e-8,
      f"sv {np.array2string(sv[:5], precision=10)}, target {np.array2string(target, precision=10)}, dev {devc:.1e}")
taus = [np.arccosh((a * a + b * b - dd * dd) / (2 * a * b)) for dd in np.linspace(0, 1.1, 12)]
check("(d) at fixed radii tau decreases as the centres separate (concentric shares least)",
      all(taus[i] > taus[i + 1] for i in range(len(taus) - 1)) and abs(taus[0] - np.log(b / a)) < 1e-14)

# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] Mellin transform and the three-term expansion")
mp.mp.dps = 60


def Iu(u):
    return -mp.mpf(1) / 2 * mp.nsum(lambda n: n ** 2 * mp.log(1 - mp.exp(-2 * n * u)), [1, mp.inf])


def sigma3(m):
    return sum(k ** 3 for k in range(1, m + 1) if m % k == 0)


def Rm(u, M=30):
    return -sum(sigma3(m) * (mp.pi ** 2 / (2 * m * u ** 2) + 1 / (2 * m ** 2 * u) + 1 / (4 * m ** 3 * mp.pi ** 2))
                * mp.exp(-2 * m * mp.pi ** 2 / u) for m in range(1, M + 1))


def mellin_I(s):
    # I(u) = (1/2) sum_n sum_k n^2 k^{-1} e^{-2nku}; termwise Mellin: (1/2) Gamma(s) sum_{n,k} n^2 k^{-1} (2nk)^{-s},
    # summed as a double series (each index smooth, so nsum's extrapolation applies)
    return mp.mpf(1) / 2 * mp.gamma(s) * mp.nsum(lambda n, k: n ** 2 / k * (2 * n * k) ** (-s), [1, mp.inf], [1, mp.inf])


okm = all(abs(mellin_I(s) - mp.mpf(1) / 2 * mp.gamma(s) * 2 ** (-s) * mp.zeta(s + 1) * mp.zeta(s - 2)) <
          mp.mpf("1e-30") * abs(mellin_I(s)) for s in (mp.mpf(5), mp.mpf(8)))
check("(a) Mellin transform = (1/2) Gamma(s) 2^{-s} zeta(s+1) zeta(s-2) at s = 5, 8", okm)
dev4 = mp.mpf(0)
for u in (mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("1.3"), mp.mpf("2.5")):
    three = mp.pi ** 4 / (720 * u ** 3) - mp.zeta(3) / (8 * mp.pi ** 2) + u / 240
    dev4 = max(dev4, abs(Iu(u) - three - Rm(u)) / abs(Iu(u)))
check("(b) I = pi^4/720u^3 - zeta(3)/8pi^2 + u/240 + R(u), u = 0.1, 0.5, 1.3, 2.5", dev4 < mp.mpf("1e-40"),
      f"max rel dev {mp.nstr(dev4, 3)}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric] the constant is the one-sphere entropy (1/2) zeta'(-2), for any normalisation")
okc = abs(-mp.zeta(3) / (8 * mp.pi ** 2) - mp.zeta(-2, derivative=1) / 2) < mp.mpf("1e-45")
ent = []
for cval in (mp.mpf(1), mp.mpf(2), mp.mpf("7.3")):
    zcb = lambda s, cv=cval: cv ** (-s) * mp.zeta(s - 2)
    lndet = -mp.diff(zcb, 0)
    ent.append(-lndet / 2)
oke = all(abs(e - mp.zeta(-2, derivative=1) / 2) < mp.mpf("1e-45") for e in ent)
check("-zeta(3)/8pi^2 = zeta'(-2)/2; -(1/2) ln det_zeta(cB) = zeta'(-2)/2 for c = 1, 2, 7.3", okc and oke,
      f"zeta'(-2)/2 = {mp.nstr(mp.zeta(-2, derivative=1) / 2, 15)}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [numeric] the Casimir term completes the partition function")
okz = abs(mp.zeta(-3) / 2 - mp.mpf(1) / 240) < mp.mpf("1e-45")
u = mp.mpf("0.2")
E0 = mp.zeta(-3) / 2
half_lnZ = (-2 * u * E0 - mp.nsum(lambda n: n ** 2 * mp.log(1 - mp.exp(-2 * n * u)), [1, mp.inf])) / 2
ok6 = abs(half_lnZ - (Iu(u) - u / 240)) < mp.mpf("1e-45") and \
    abs(half_lnZ - (mp.pi ** 4 / (720 * u ** 3) - mp.zeta(3) / (8 * mp.pi ** 2) + Rm(u))) < mp.mpf("1e-40") * abs(half_lnZ)
check("zeta(-3)/2 = 1/240; (1/2) ln Z(2u) = I - u/240 = pi^4/720u^3 - zeta(3)/8pi^2 + R(u)", okz and ok6)

# ------------------------------------------------------------------------------------------------- P7
print("P7  [numeric] E_4 slope, the u <-> pi^2/u duality, Ramanujan's zeta(3) formula")


def dI(u):
    return -mp.nsum(lambda n: n ** 3 / (mp.exp(2 * n * u) - 1), [1, mp.inf])


def E4(u):
    return 1 + 240 * mp.nsum(lambda m: sigma3(int(m)) * mp.exp(-2 * m * u), [1, mp.inf])


u = mp.mpf("0.7")
ok7a = abs(dI(u) - (1 - E4(u)) / 240) < mp.mpf("1e-40")
ok7b = all(abs((dI(v) - mp.mpf(1) / 240) - (mp.pi / v) ** 4 * (dI(mp.pi ** 2 / v) - mp.mpf(1) / 240)) < mp.mpf("1e-40")
           for v in (mp.mpf("0.7"), mp.mpf("1.9")))
Sr = lambda x: mp.nsum(lambda k: k ** -3 / (mp.exp(2 * x * k) - 1), [1, mp.inf])
aa = mp.mpf("1.1")
bb = mp.pi ** 2 / aa
lhs = (mp.zeta(3) / 2 + Sr(aa)) / aa + (mp.zeta(3) / 2 + Sr(bb)) / bb
rhs = aa ** 2 / 180 + mp.pi ** 2 / 36 + bb ** 2 / 180
ok7c = abs(lhs - rhs) < mp.mpf("1e-40")
check("I' = (1 - E_4)/240; duality at u = 0.7, 1.9; Ramanujan at a = 1.1", ok7a and ok7b and ok7c,
      f"Ramanujan lhs - rhs = {mp.nstr(lhs - rhs, 3)}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_607: FAILURES:", FAILURES)
    sys.exit(1)
print("test_607: ALL PASS")
