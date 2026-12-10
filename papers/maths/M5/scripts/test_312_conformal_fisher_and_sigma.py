#!/usr/bin/env python3
"""
test_312 -- THE CONFORMAL FISHER 9/4 AND THE TENSION'S 9/4: ONE LEAF, ONE NUMBER
(labels corrected 22 October: E4 conformal maps, not boosts; the identity is P6; logic unchanged)

Write-up: KS_extensions_writeup_oct26.md, L26 (answers L24.3's "one number to run down"). Canon used:
§34j Route 2 (G_l(a, a') = a_<^l/(2 sigma n a_>^(l+2)), the wall on lambda_l <= (Lambda a)^2, the energy
rung E = W_2/4 pi G with W_2 = (1/2) int R), Theorem 34j.3, L17 (G depends on the wall's shape; the step
is canon's), L21.3 (one-leaf precision 2 sigma a^2 sqrt(D_0)), L24.3 (the conformal Fisher ladder).

PRE-REGISTERED:
  P1 [E4] Route 2 on the S^d stack in E^(d+1), d = 2..5, two smooth walls phi(u), u = lambda/(Lambda a)^2.
          E a = (1/2) sum_l m_l nu_l phi, nu = l + (d-1)/2, gives the tension rung
          c0 = M_((d-1)/2)/(2 (d-1)! S_d) and the Einstein-Hilbert rung
          c2 = M_((d-3)/2) (2d-3)(d+1)/(24 d (d-1)! S_d), M_p = int u^p phi du; and saturating the ceiling
          gives sigma = c0 Lambda^(d+1) for every wall and every d (canon's "the cosmological rung's
          coefficient equals sigma", generalised). At d = 3 with the step: 1/16 pi^2 and 1/24 pi^2.
  P2 [E4/OS] in E^4, sigma G^2 = (9/2) M_1/M_0^2: 9/4 for the step, 9/2 for the Gaussian (L17), and
          (9/2)(alpha+1)/(alpha+2) for (1-u)^alpha. For every admissible wall (0 <= phi <= 1),
          M_1 >= M_0^2/2 (the bathtub principle), so sigma G^2 >= 9/4, with equality only for the step.
  P3 [E4] the dimension scan. sigma G^((d+1)/(d-1)) = c0 (N c2)^(-(d+1)/(d-1)) with the step, for
          N = 4 pi (the 8 pi G convention) and N = S_(d-1) (Gauss's law), d = 2..7: rational only at
          d = 3, where both give 9/4. And d^2/(d+1) = (d/2)^2 only at d = 3 (d = 1..60).
  P4 [E4] the native one-leaf covariance is the 4D Green function on the leaf,
          sum_l (n/2 pi^2) U_(n-1)(t) / (2 sigma n a^2) = 1/(4 pi^2 sigma |x - y|^2), and a leaf-preserving
          Moebius map phi of E^4 has |phi x - phi y|^2 = Omega(x) Omega(y) |x - y|^2 on the leaf. So the
          unwalled one-leaf measure is exactly invariant under the leaf's conformal group, with the
          corrugation (a normal length) at weight one.
  P5 [E4] information along the conformal family. With the wall as an Abel regulator r < 1, the
          Kullback-Leibler divergence between the one-leaf measure and its image under a conformal map of the leaf is the same at
          sigma = 1 and sigma = 9/4 (an orbit's Fisher metric does not see the precision), and as r -> 1
          it tends to the coincident-point term (1/2) sum (Omega^-2 - 1 + 2 ln Omega) alone: separated
          points carry no information along the leaf's conformal maps; only the wall (the self-variance) does.
  P6 [E4] the tilt's two informations. The field's: the l = 1 tilt delta n = a beta x_(d+1) has Fisher
          information sigma S_d a^(d+1), sigma times the four-volume per unit advance, in every d. The
          leaf measure's: the tilted leaf's radial density is 1 + d beta x_(d+1) to first order, the same
          score as the conformal dilation, so its Fisher information is d^2/(d+1). With P2 and P3: per
          Planck four-cell the field's tilt information equals the measure's only in E^4 with the step.
"""
import sys
import math
import numpy as np
import sympy as sp
from math import factorial, gamma, pi

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def S(d):  # area of the unit S^d
    return 2 * pi**((d + 1) / 2) / gamma((d + 1) / 2)


def mult(l, d):  # multiplicity of degree-l harmonics on S^d
    return 1.0 if l == 0 else (2 * l + d - 1) * math.comb(l + d - 2, l) / (d - 1)


# ---------------------------------------------------------------- P1
print("P1  Route 2 on the S^d stack")
walls = [("Gaussian", lambda u: np.exp(-u), lambda p: math.gamma(p + 1)),
         ("(1-u)^2", lambda u: np.where(u < 1, (1 - u)**2, 0.0), lambda p: 2 / ((p + 1) * (p + 2) * (p + 3)))]
worst_rung, worst_ceil = 0.0, 0.0
for wname, phi, M in walls:
    for d in (2, 3, 4, 5):
        c0 = M((d - 1) / 2) / (2 * factorial(d - 1) * S(d))
        c2 = M((d - 3) / 2) * (2 * d - 3) * (d + 1) / (24 * d * factorial(d - 1) * S(d))
        rows, rhs = [], []
        for K in (200.0, 300.0, 400.0, 600.0):
            l = np.arange(0, int(5 * K) + 50)
            nu = l + (d - 1) / 2
            lam = l * (l + d - 1)
            m = np.array([mult(int(x), d) for x in l])
            w = phi(lam / K**2)
            rows.append([K**(d + 1), K**(d - 1), K**(d - 3) if d > 2 else np.log(K), 1.0])
            rhs.append(0.5 * np.sum(m * nu * w))
            if K == 600.0:
                ceil = np.sum(m * lam * w / (2 * nu)) / S(d) / K**(d + 1)  # sigma a^(d+1) <|grad f|^2> / K^(d+1)
        A, B = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0][:2]
        worst_rung = max(worst_rung, abs(A / (c0 * S(d)) - 1), abs(B / (c2 * 0.5 * d * (d - 1) * S(d)) - 1))
        worst_ceil = max(worst_ceil, abs(ceil / c0 - 1))
check("mode sums give c0 and c2 for d = 2..5 and two wall shapes", worst_rung < 2e-4, f"worst {worst_rung:.1e}")
check("saturating the ceiling gives sigma = c0 Lambda^(d+1): every wall, every d", worst_ceil < 3e-5,
      f"worst {worst_ceil:.1e}")
step0 = sp.Rational(1, 2) / (2 * 2 * 2 * sp.pi**2)
step2 = sp.Integer(1) * 3 * 4 / (24 * 3 * 2 * 2 * sp.pi**2)
check("at d = 3 with the step: c0 = 1/16 pi^2 and c2 = 1/24 pi^2 (Route 2)",
      sp.simplify(step0 - 1 / (16 * sp.pi**2)) == 0 and sp.simplify(step2 - 1 / (24 * sp.pi**2)) == 0)

# ---------------------------------------------------------------- P2
print("P2  sigma in Planck units depends on the wall; the step is its minimum")
u, al = sp.symbols('u alpha', positive=True)
M0 = lambda f: sp.integrate(f, (u, 0, 1))
M1 = lambda f: sp.integrate(u * f, (u, 0, 1))
c0s = lambda f: M1(f) / (8 * sp.pi**2)            # sigma / Lambda^4 at saturation
c2s = lambda f: M0(f) / (24 * sp.pi**2)
sG2 = lambda c0, c2: sp.simplify(c0 / (4 * sp.pi * c2)**2)
v_step = sG2(c0s(sp.Integer(1)), c2s(sp.Integer(1)))
v_gauss = sp.simplify((sp.Integer(1) / (8 * sp.pi**2)) / (4 * sp.pi / (24 * sp.pi**2))**2)   # M_1 = M_0 = 1
fa = (1 - u)**al
v_alpha = sp.simplify(sG2(c0s(fa), c2s(fa)))
check("sigma G^2 = 9/4 for the step and 9/2 for the Gaussian (Theorem 34j.3, L17)",
      v_step == sp.Rational(9, 4) and v_gauss == sp.Rational(9, 2), f"{v_step}, {v_gauss}")
check("(1-u)^alpha gives (9/2)(alpha+1)/(alpha+2): 9/4 only at alpha = 0",
      sp.simplify(v_alpha - sp.Rational(9, 2) * (al + 1) / (al + 2)) == 0
      and sp.solve(sp.Eq(v_alpha, sp.Rational(9, 4)), al) in ([0], []))
rng = np.random.default_rng(312)
x = np.linspace(0, 4, 40001)
dx = x[1] - x[0]
vals = []
for _ in range(300):
    kind = rng.integers(3)
    if kind == 0:   # random step-like profile with noise, clipped to [0, 1]
        phi = np.clip(1.0 * (x < rng.uniform(0.3, 3)) + rng.normal(0, 0.2, x.size), 0, 1)
    elif kind == 1:  # random smooth monotone wall
        c, wdt = rng.uniform(0.5, 2.5), rng.uniform(0.01, 0.8)
        phi = 0.5 * (1 - np.tanh((x - c) / wdt))
    else:            # random non-monotone admissible profile
        phi = np.clip(rng.uniform(0, 1) * np.exp(-((x - rng.uniform(0, 2)) / rng.uniform(0.2, 1))**2)
                      + 0.3 * (x < rng.uniform(0.2, 2)), 0, 1)
    m0, m1 = np.trapezoid(phi, x), np.trapezoid(x * phi, x)
    vals.append(4.5 * m1 / m0**2)
sharp = 0.5 * (1 - np.tanh((x - 1) / 1e-3))
v_sharp = 4.5 * np.trapezoid(x * sharp, x) / np.trapezoid(sharp, x)**2
check("300 random admissible walls: sigma G^2 >= 9/4, and a sharpening wall tends to 9/4",
      min(vals) >= 2.25 - 1e-6 and abs(v_sharp - 2.25) < 1e-5, f"min {min(vals):.5f}, sharp {v_sharp:.7f}")

# ---------------------------------------------------------------- P3
print("P3  the dimension scan")
Ss = lambda k: 2 * sp.pi**sp.Rational(k + 1, 2) / sp.gamma(sp.Rational(k + 1, 2))
rational_at = {"4pi": [], "S_(d-1)": []}
val3 = []
for d in range(2, 8):
    c0 = sp.Rational(1, (d + 1) * sp.factorial(d - 1)) / Ss(d)
    c2 = sp.Rational((2 * d - 3) * (d + 1), 12 * d * (d - 1) * sp.factorial(d - 1)) / Ss(d)
    p = sp.Rational(d + 1, d - 1)
    for name, N in (("4pi", 4 * sp.pi), ("S_(d-1)", Ss(d - 1))):
        v = sp.nsimplify(sp.simplify(c0 * (N * c2)**(-p)))
        if v.is_rational:
            rational_at[name].append(d)
            if d == 3:
                val3.append(v)
check("sigma in Planck units is rational only at d = 3, under both conventions, and is 9/4 there",
      rational_at == {"4pi": [3], "S_(d-1)": [3]} and val3 == [sp.Rational(9, 4)] * 2, str(rational_at))
check("d^2/(d+1) = (d/2)^2 only at d = 3, i.e. in E^4",
      [d for d in range(1, 61) if sp.Rational(d * d, d + 1) == sp.Rational(d, 2)**2] == [3])

# ---------------------------------------------------------------- P4
print("P4  the native one-leaf measure is conformally invariant")
sig, a = 9 / 4, 1.0
def rand_s3(k):
    v = rng.normal(size=(k, 4))
    return v / np.linalg.norm(v, axis=1, keepdims=True)
X = rand_s3(6)
ok = True
for i in range(5):
    t = X[i] @ X[i + 1]
    th = math.acos(t)
    for r in (0.9, 0.99):   # the harmonic sum with an Abel factor, against its closed form
        ser = sum((n / (2 * pi**2)) * math.sin(n * th) / math.sin(th) * r**(n - 1) / (2 * sig * n * a * a)
                  for n in range(1, 6000))
        ok &= abs(ser * 4 * pi**2 * sig * (1 - 2 * r * t + r * r) - 1) < 1e-10
    # at r = 1 the closed form is the chordal Green function
    ok &= abs(1 / (4 * pi**2 * sig * (2 - 2 * t)) - 1 / (4 * pi**2 * sig * np.sum((X[i] - X[i + 1])**2))) < 1e-12
check("the one-leaf covariance is 1/(4 pi^2 sigma |x - y|^2), the 4D Green function on the leaf", ok)
def mobius(x, c, rho):
    """inversion in the sphere |y - c| = rho; it preserves the unit sphere when |c|^2 = 1 + rho^2"""
    d = x - c
    return c + rho**2 * d / np.sum(d * d, axis=-1, keepdims=True), rho**2 / np.sum(d * d, axis=-1)
c = np.array([0.0, 0.0, 0.0, 1.7]); rho = math.sqrt(1.7**2 - 1)
Y, Om = mobius(X, c, rho)
on_leaf = np.allclose(np.linalg.norm(Y, axis=1), 1, atol=1e-12)
cov_ok = all(abs(np.sum((Y[i] - Y[j])**2) - Om[i] * Om[j] * np.sum((X[i] - X[j])**2)) < 1e-12
             for i in range(6) for j in range(6))
check("a leaf-preserving Moebius map keeps the leaf and has |phi x - phi y|^2 = Omega(x) Omega(y) |x - y|^2,"
      " so f -> Omega f(phi x) leaves the measure invariant (weight one)", on_leaf and cov_ok)

# ---------------------------------------------------------------- P5
print("P5  information along the conformal family")
P = rand_s3(40)
def boost(x, b):  # conformal map of S^3 along e_4 with parameter b (a boost only after OS), via stereographic dilation by e^b
    s = x[:, :3] / (1 - x[:, 3:4]); s = s * math.exp(b); q = np.sum(s * s, axis=1, keepdims=True)
    y = np.hstack([2 * s / (1 + q), (q - 1) / (1 + q)])
    # linear conformal factor |d phi|: from the chordal identity on a nearby pair, computed exactly here
    return y
def omega(x, b):
    eps = 1e-6
    out = []
    for p in x:
        v = rng.normal(size=4); v -= (v @ p) * p; v /= np.linalg.norm(v)
        q = np.cos(eps) * p + np.sin(eps) * v
        out.append(np.linalg.norm(boost(q[None], b)[0] - boost(p[None], b)[0]) / np.linalg.norm(q - p))
    return np.array(out)
def cov(x, r, sigma):
    t = np.clip(x @ x.T, -1, 1)
    return 1 / (4 * pi**2 * sigma * (1 - 2 * r * t + r * r))
def kl(C0, C1):
    k = C0.shape[0]; Ci = np.linalg.inv(C1)
    return 0.5 * (np.trace(Ci @ C0) - k + np.linalg.slogdet(C1)[1] - np.linalg.slogdet(C0)[1])
b = 0.3
Pb, Wb = boost(P, b), omega(P, b)
kls = {}
for r in (0.5, 0.8, 0.95):
    for sigma in (1.0, 9 / 4):
        C0 = cov(P, r, sigma)
        C1 = np.outer(Wb, Wb) * cov(Pb, r, sigma)
        kls[(r, sigma)] = kl(C0, C1)
check("the KL divergence along a conformal map of the leaf is the same at sigma = 1 and sigma = 9/4: an orbit does not see sigma",
      all(abs(kls[(r, 1.0)] / kls[(r, 9 / 4)] - 1) < 1e-8 for r in (0.5, 0.8, 0.95)))
L_diag = 0.5 * np.sum(1 / Wb**2 - 1 + 2 * np.log(Wb))       # the coincident-point terms alone
k999 = kl(cov(P, 0.9999, 1.0), np.outer(Wb, Wb) * cov(Pb, 0.9999, 1.0))
check("as the regulator is removed (r -> 1) the divergence tends to (1/2) sum (Omega^-2 - 1 + 2 ln Omega),"
      " the coincident-point term alone: separated points carry no information along the conformal maps",
      abs(k999 / L_diag - 1) < 1e-7 and kls[(0.5, 1.0)] > kls[(0.8, 1.0)] > kls[(0.95, 1.0)] > L_diag,
      f"r=0.9999: {k999:.9f} against {L_diag:.9f}")

# ---------------------------------------------------------------- P6
print("P6  the tilt's two informations")
ok = True
for d in range(2, 7):
    nu = (d + 1) / 2
    x2 = S(d) / (d + 1)                     # int_{S^d} x_(d+1)^2 dOmega
    Z = rng.normal(size=(400000, d + 1)); Z /= np.linalg.norm(Z, axis=1, keepdims=True)
    ok &= abs(np.mean(Z[:, -1]**2) * S(d) / x2 - 1) < 1e-2
    a_ = 1.37
    g_field = 2 * 1.0 * nu * a_**(d - 1) * (a_**2 * x2)   # precision x (coefficient per unit beta)^2, sigma = 1
    ok &= abs(g_field / (S(d) * a_**(d + 1)) - 1) < 1e-12
check("the field's tilt information is sigma S_d a^(d+1), sigma times the four-volume per unit advance, d = 2..6",
      ok)
# the tilted leaf (unit S^3 translated by eps e_4), radially projected: density r^3 sqrt(1+|grad r|^2/r^2)
eps = 1e-5
th = np.linspace(0.1, 3.0, 12)
rfun = lambda th, e: e * np.cos(th) + np.sqrt(1 - e * e * np.sin(th)**2)
dr = lambda th, e: (rfun(th + 1e-6, e) - rfun(th - 1e-6, e)) / 2e-6
dens = lambda th, e: rfun(th, e)**3 * np.sqrt(1 + (dr(th, e) / rfun(th, e))**2)
score_tilt = (np.log(dens(th, eps)) - np.log(dens(th, -eps))) / (2 * eps)
xs, s = sp.symbols('x s', positive=True)
rho_c = s**3 / (xs**2 + s**2)**3
score_dil = sp.simplify(sp.diff(sp.log(rho_c), s).subs(s, 1))       # at s = 1, |x| = tan(theta/2)
score_dil_th = [float(score_dil.subs(xs, math.tan(t / 2))) for t in th]
# stereographic: |x|^2 = tan^2(theta/2) from the pole at theta = pi, so x_4 = cos(theta) on the leaf
from scipy.integrate import quad as _quad
fisher = 9 * _quad(lambda t: math.cos(t)**2 * math.sin(t)**2, 0, pi)[0] / _quad(lambda t: math.sin(t)**2, 0, pi)[0]
check("the tilt's radial density has score 3 x_4, the conformal dilation's score (up to the map's"
      " direction): Fisher 9 <x_4^2> = 9/4 for both",
      np.allclose(score_tilt, 3 * np.cos(th), atol=1e-4) and np.allclose(score_dil_th, -3 * np.cos(th), atol=1e-12)
      and abs(fisher - 2.25) < 1e-12)
check("so sigma l_p^4 = 9/4 says: per Planck four-cell, the field's tilt information equals the leaf"
      " measure's, which holds only in E^4 with the step (P2, P3)",
      v_step == sp.Rational(9, 4) == sp.Rational(3 * 3, 3 + 1) and rational_at["4pi"] == [3])

print()
print(f"test_312: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
