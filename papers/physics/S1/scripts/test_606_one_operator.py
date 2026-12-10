#!/usr/bin/env python3
"""
test_606 -- THE ROUND THREE-SPHERE IN FLAT R^4: B = sqrt(-Delta + 1) IS THE HALF-SUM OF ITS TWO DIRICHLET-TO-NEUMANN
            MAPS; THE AMBIENT GREEN FUNCTIONS OF DELTA AND DELTA^2 RESTRICT TO (2 P_1)^-1 AND (4 P_3)^-1; THE JACOBI
            OPERATOR, BRANSON'S P_1, P_3 AND THE CONFORMAL FAMILY'S FISHER METRIC ARE FUNCTIONS OF B WITH ONE SHARED
            KERNEL, THE TRANSLATIONS

For S1 (draft sections 2-5 and Appendix V).

Conventions. Unit S^3 in R^4, normalised measure d mu = d nu/(2 pi^2). Spherical harmonics of degree l have -Delta
eigenvalue l(l+2); B = sqrt(-Delta + 1) has eigenvalue n = l + 1. Chordal distance |x - y|, with |x - y|^2 = 2(1 - t),
t = x.y. Funk-Hecke on S^3: an integral operator with kernel k(t) acts on degree-l harmonics by
lambda_l = 4 pi int_0^pi k(cos th) [sin((l+1) th)/((l+1) sin th)] sin^2 th d th.

PRE-REGISTERED:
  P1 [exact] r^l Y_l and r^(-l-2) Y_l are harmonic in R^4 (radial operator f'' + 3f'/r - l(l+2) f/r^2). The interior
     Dirichlet-to-Neumann map at r = 1 is l, the exterior one (outward from the outside, i.e. -d/dr of the decaying
     solution) is l + 2, and their half-sum is l + 1 = B, for every l.
  P2 [numeric, mpmath 30 digits] Funk-Hecke on S^3:
       (a) the restriction of R^4's Laplace Green function, 1/(4 pi^2 |x - y|^2), has eigenvalues 1/(2(l+1)) = (2B)^-1,
           l = 0..8, to 1e-20;
       (b) the restriction of R^4's biharmonic Green function, -(1/8 pi^2) ln|x - y|, has eigenvalues
           1/(4 (l+1)((l+1)^2 - 1)) = (4 P_3)^-1 with P_3 = B(B^2 - 1), l = 1..8, to 1e-20.
  P3 [exact] The scattering/intertwining formula P_{2 gamma} = Gamma(B + 1/2 + gamma)/Gamma(B + 1/2 - gamma) on S^3
     gives P_1 = B, P_2 = B^2 - 1/4 = -Delta + R/8 (R = 6), and P_3 = B(B^2 - 1).
  P4 [exact] The linearisations at the round solution: the Jacobi operator of the unit S^3 in R^4, -Delta - |K|^2 = B^2 - 4;
     the critical P_1 equation P_1 v = v^2 at v = 1 gives P_1 - 2; the critical P_3 equation P_3 w + 2 = 2 e^(3w) at
     w = 0 gives P_3 - 6 = (B - 2)(B^2 + 2B + 3). On the spectrum B in {1, 2, 3, ...} each of the three vanishes at
     B = 2 (l = 1) and nowhere else.
  P5 [exact + numeric] The l = 1 kernel is the translations: the normal component of a translation b of the embedded
     sphere is x.b (degree one); and the conformal factor of the Moebius map with centre b, u_b = (1 - |b|^2)/|x - b|^2,
     is 1 + 2 x.b + O(|b|^2) (exact), with int u_b^3 d mu = 1 at b = (0.3, 0.2, 0, 0) (numeric, 1e-10).
  P6 [exact + numeric] The conformal family rho_b = u_b^3 (density w.r.t. d mu) has Fisher metric (9/4) g_H, with
     g_H = 4|db|^2/(1 - |b|^2)^2 the Poincare-ball metric: exactly at b = 0, where it also equals
     (9/2) int (d_a u) P_1 (d_b u) d mu; and numerically at b = (0.3, 0.2, 0, 0) (all ten components, 1e-9). On S^d the
     base-point constant is d^2/(d+1) (exact, d = 1..5), equal to (d/2)^2 only at d = 3.

Re-posed checks: none. (The first run stopped before any check with a division by zero in P2: the kernels were
evaluated as functions of t = cos th, and 1 - t underflowed at the quadrature's smallest nodes. They are now written
with the chord 2 sin(th/2). No check was changed.) P3 failed on its first complete run in sympy's simplification only:
gammasimp left Gamma(B + 3/2)/Gamma(B - 1/2) unreduced. The ratio is now taken as the rising factorial (B - 1/2)_2, with
a numeric check at B = 2.7 that the two agree for each gamma; the claim is unchanged. All other checks passed in both
runs.
"""
import sys
import time
import numpy as np
import sympy as sp
import mpmath as mp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] two-sided Dirichlet-to-Neumann map of the unit S^3 in R^4")
r = sp.symbols("r", positive=True)
l = sp.symbols("l", nonnegative=True, integer=True)
rad = lambda f: sp.diff(f, r, 2) + 3 * sp.diff(f, r) / r - l * (l + 2) * f / r ** 2
fin, fout = r ** l, r ** (-l - 2)
ok_h = sp.simplify(rad(fin)) == 0 and sp.simplify(rad(fout)) == 0
dtn_in = sp.simplify(sp.diff(fin, r).subs(r, 1))
dtn_out = sp.simplify(-sp.diff(fout, r).subs(r, 1))
check("harmonic; DtN_in = l, DtN_out = l + 2, half-sum = l + 1 = B", ok_h and dtn_in == l and sp.simplify(dtn_out - (l + 2)) == 0
      and sp.simplify((dtn_in + dtn_out) / 2 - (l + 1)) == 0, f"in {dtn_in}, out {dtn_out}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [numeric] restrictions of R^4's Green functions of Delta and Delta^2")
mp.mp.dps = 30


def fh(kfun, ll):
    f = lambda th: kfun(th) * mp.sin((ll + 1) * th) / ((ll + 1) * mp.sin(th)) * mp.sin(th) ** 2
    return 4 * mp.pi * mp.quad(f, [0, mp.pi / 4, mp.pi / 2, mp.pi])


# kernels as functions of the angle th, with the chord |x - y| = 2 sin(th/2) (no cancellation near th = 0)
kL = lambda th: 1 / (4 * mp.pi ** 2 * (2 * mp.sin(th / 2)) ** 2)
kB = lambda th: -mp.log(2 * mp.sin(th / 2)) / (8 * mp.pi ** 2)
devL = max(abs(fh(kL, ll) - mp.mpf(1) / (2 * (ll + 1))) for ll in range(0, 9))
devB = max(abs(fh(kB, ll) - mp.mpf(1) / (4 * (ll + 1) * ((ll + 1) ** 2 - 1))) for ll in range(1, 9))
check("(a) 1/(4 pi^2 |x-y|^2) -> 1/(2(l+1)) = (2B)^-1, l = 0..8", devL < mp.mpf("1e-20"), f"max dev {mp.nstr(devL, 3)}")
check("(b) -(1/8pi^2) ln|x-y| -> 1/(4(l+1)((l+1)^2-1)) = (4P_3)^-1, l = 1..8", devB < mp.mpf("1e-20"), f"max dev {mp.nstr(devB, 3)}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] P_{2gamma} = Gamma(B + 1/2 + gamma)/Gamma(B + 1/2 - gamma)")
Bs = sp.symbols("B", positive=True)
# Gamma(x + 2 gamma)/Gamma(x) = rising factorial (x)_{2 gamma} for 2 gamma = 1, 2, 3, with x = B + 1/2 - gamma
P = lambda g: sp.expand(sp.rf(Bs + sp.Rational(1, 2) - g, int(2 * g)).rewrite(sp.Mul).expand(func=True))
P1, P2, P3 = P(sp.Rational(1, 2)), P(1), P(sp.Rational(3, 2))
ok_rf = all(abs(float(sp.gamma(sp.Float(2.7) + sp.Rational(1, 2) + g) / sp.gamma(sp.Float(2.7) + sp.Rational(1, 2) - g))
                - float(P(g).subs(Bs, 2.7))) < 1e-12 for g in (sp.Rational(1, 2), 1, sp.Rational(3, 2)))
lap = Bs ** 2 - 1  # -Delta in terms of B
ok3 = ok_rf and (sp.simplify(P1 - Bs) == 0 and sp.simplify(P2 - (lap + sp.Rational(6, 8))) == 0
       and sp.simplify(P3 - Bs * (Bs ** 2 - 1)) == 0)
check("P_1 = B, P_2 = -Delta + R/8, P_3 = B(B^2 - 1)", ok3, f"P_2 = {sp.expand(P2)}, P_3 = {sp.factor(P3)}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] linearisations at the round solution and their one kernel")
eps, phi = sp.symbols("epsilon phi")
jac = lap - 3                                   # -Delta - |K|^2, |K|^2 = 3 on the unit S^3
# P_1 v = v^2 at v = 1 + eps phi: P_1(eps phi) - (1 + eps phi)^2 + 1, linear part (P_1 acting as multiplier B on phi)
lin1 = sp.diff(Bs * eps * phi - (1 + eps * phi) ** 2 + 1, eps).subs(eps, 0) / phi
# P_3 w + 2 = 2 e^{3w} at w = eps phi
lin3 = sp.diff(P3 * eps * phi + 2 - 2 * sp.exp(3 * eps * phi), eps).subs(eps, 0) / phi
ok4 = (sp.simplify(jac - (Bs ** 2 - 4)) == 0 and sp.simplify(lin1 - (Bs - 2)) == 0
       and sp.simplify(lin3 - (Bs - 2) * (Bs ** 2 + 2 * Bs + 3)) == 0)
zeros = [[int(n) for n in range(1, 40) if sp.simplify(e.subs(Bs, n)) == 0] for e in (jac, lin1, lin3)]
check("B^2 - 4, P_1 - 2, P_3 - 6 = (B-2)(B^2+2B+3); zero on B in {1..39} only at B = 2", ok4 and zeros == [[2], [2], [2]],
      f"zeros {zeros}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact + numeric] the l = 1 kernel: translations and infinitesimal Moebius maps")
x = sp.symbols("x1:5", real=True)
b = sp.symbols("b1:5", real=True)
s_ = sp.symbols("s")
xb = sum(x[i] * b[i] for i in range(4))
deg1 = all(sp.diff(xb, x[i], 2) == 0 for i in range(4))
ub = (1 - sum(bi ** 2 for bi in b)) / sum((x[i] - b[i]) ** 2 for i in range(4))
ub_s = ub.subs({b[i]: s_ * b[i] for i in range(4)})
ser = sp.series(ub_s, s_, 0, 2).removeO()
ser = sp.simplify(ser.subs(x[3], sp.sqrt(1 - x[0] ** 2 - x[1] ** 2 - x[2] ** 2)))
target = sp.simplify((1 + 2 * s_ * xb).subs(x[3], sp.sqrt(1 - x[0] ** 2 - x[1] ** 2 - x[2] ** 2)))
ok_ser = sp.simplify(ser - target) == 0


def s3_grid(n=80, nphi=80):
    xc, wc = np.polynomial.legendre.leggauss(n)
    c_ = (xc + 1) * np.pi / 2
    w_ = wc * np.pi / 2
    ph_ = np.arange(nphi) * 2 * np.pi / nphi
    C, TH, PH = np.meshgrid(c_, c_, ph_, indexing="ij")
    Wt = np.einsum("i,j,k->ijk", w_, w_, np.full(nphi, 2 * np.pi / nphi)) * np.sin(C) ** 2 * np.sin(TH)
    X = np.stack([np.cos(C), np.sin(C) * np.cos(TH), np.sin(C) * np.sin(TH) * np.cos(PH),
                  np.sin(C) * np.sin(TH) * np.sin(PH)], axis=-1).reshape(-1, 4)
    return X, Wt.reshape(-1) / (2 * np.pi ** 2)


X, MU = s3_grid()
bv = np.array([0.3, 0.2, 0.0, 0.0])
d2 = np.sum((X - bv) ** 2, axis=1)
u = (1 - bv @ bv) / d2
mass = float(np.sum(MU * u ** 3))
check("x.b has degree one; u_b = 1 + 2 x.b + O(b^2); int u_b^3 d mu = 1", deg1 and ok_ser and abs(mass - 1) < 1e-10,
      f"int u^3 = {mass:.14f}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact + numeric] Fisher metric of the conformal family: (9/4) g_H; d^2/(d+1) on S^d")
# exact at b = 0: d_a log rho = 3 d_a log u = 6 x_a; int x_a x_b d mu = delta/4
gF0 = 36 * sp.Rational(1, 4)
gH0 = 4
du0 = 2                                          # d_a u at b = 0 is 2 x_a; P_1 = 2 on degree one
form = sp.Rational(9, 2) * du0 * 2 * du0 * sp.Rational(1, 4)
ok0 = sp.simplify(gF0 - sp.Rational(9, 4) * gH0) == 0 and form == gF0
# numeric at b = bv: d_b log rho = 3 d_b log u, d_b log u = -2 b/(1 - |b|^2) + 2 (x - b)/|x - b|^2
dlog = 3 * (-2 * bv[None, :] / (1 - bv @ bv) + 2 * (X - bv) / d2[:, None])
gF = np.einsum("n,ni,nj->ij", MU * u ** 3, dlog, dlog)
gH = 4 * np.eye(4) / (1 - bv @ bv) ** 2
devF = float(np.max(np.abs(gF - 9 / 4 * gH)))
dd = sp.symbols("d", positive=True, integer=True)
# on S^d: d_a log rho = d * 2 x_a at b = 0, int x_a x_b d mu = delta/(d+1), g_H(0) = 4
const = [sp.simplify((dd * 2) ** 2 / (dd + 1) / 4).subs(dd, k) for k in range(1, 6)]
ok_d = const == [sp.Rational(k * k, k + 1) for k in range(1, 6)]
only3 = [k for k in range(1, 6) if sp.Rational(k * k, k + 1) == sp.Rational(k, 2) ** 2]
check("b = 0: g_F = 9 delta = (9/4) g_H = (9/2) int du P_1 du d mu (exact)", ok0)
check("b = (0.3, 0.2, 0, 0): g_F = (9/4) g_H, all components", devF < 1e-9, f"max dev {devF:.2e}")
check("S^d base-point constant d^2/(d+1), d = 1..5; equals (d/2)^2 only at d = 3", ok_d and only3 == [3],
      f"constants {const}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_606: FAILURES:", FAILURES)
    sys.exit(1)
print("test_606: ALL PASS")
