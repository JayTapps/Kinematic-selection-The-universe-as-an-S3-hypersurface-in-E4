#!/usr/bin/env python3
"""
test_613 -- A CLOSED LEAF'S LATE UNIVERSE: w = -1 FROM THE TENSION, THE LIFT AS THE CLOSED-SLICE CURVATURE PERTURBATION,
            THE TENSOR COMPOSITE ABOVE THE ONE-GRAVITON LEVEL (r ~ 0), THE LADDER RATIO, THE 10^-122 AS 1/(Lambda l)^2,
            AND THE LEAF'S SIZE FROM CURRENT CURVATURE DATA

For W5 (draft sections 2-6 and Appendix V). Observational inputs are typed in from the published values cited in the
draft (searched 2 November 2026); this script does not fit data.

Conventions. Planck units (G = c = hbar = 1) unless stated. sigma = 9/4, Lambda^2 = 6 pi (companion paper W1). The leaf
is the round S^3 of radius a; rungs W0 = 2 pi^2 a^3, W2 = 6 pi^2 a.

PRE-REGISTERED:
  P1 [exact] The tension: T_ab = -sigma g_ab gives p = -rho, w = -1, for any metric; the Euclidean swept tension
     S_E = sigma int sqrt(g3) d^3x d tau continues with tau = i t to -S_E = i S_L, S_L = -sigma int sqrt(-g) d^4x.
  P2 [exact] The lift: the radial graph r = a e^{eps zeta(chi)} over S^3 has induced metric a^2 e^{2 eps zeta}(gamma +
     eps^2 dzeta^2), and its scalar curvature is R = 6/a^2 - (4/a^2)(Delta + 3) eps zeta + O(eps^2) (zonal zeta,
     symbolic): the closed-slice relation delta R = -(4/a^2)(Delta + 3K) R_c with the lift as the comoving curvature
     perturbation; on a degree-l harmonic the multiplier is 4(lambda - 3)/a^2.
  P3 [exact] The tensor composite: two corrugons of frequencies n1 + n2 >= L + 4 lie above the one-graviton level
     sqrt(L(L+2)) for every L >= 2 (checked symbolically and for L = 2..10^4).
  P4 [exact] The ladder ratio: sigma W0/(W2/(4 pi G)) = (Lambda a)^2/2 = 3 pi a^2 at sigma = 9/4, G = 1, Lambda^2 = 6 pi.
  P5 [exact + numeric] The cosmological term: with rho_Lambda = 3/(8 pi l^2) (de Sitter radius l), rho_Lambda/sigma =
     1/(Lambda l)^2 identically; with H0 = 68.5 km/s/Mpc and Omega_Lambda = 0.69, sigma/rho_Lambda = 1.9e123 (within 10%)
     and Lambda l = 2.5e61 (within 10%). [Re-posed: 4.4e61; see below.]
  P6 [numeric] The leaf's size from curvature. With the published DESI DR2 BAO + CMB value Omega_k = 0.0023 +- 0.0011
     (Gaussian approximation): Omega_k = 0 is 2.1 sigma from the central value; the closed side reaches Delta chi^2 = 4
     above the window's best fit (its flat edge) at |Omega_k| = 0.00088 (to 2%); the leaf radius a = R_H/sqrt|Omega_k|
     is then above 2.8e62 l_p (to 5%), with R_H = c/H0 at H0 = 68.5; and the ladder ratio there is above 7e125. With
     the earlier |Omega_k| < 0.0023: a > 1.74e62 l_p, ratio > 2.8e125 (to 5%).
  P7 [exact] r: Starobinsky's r = 12/N^2 is 0.0048, 0.0040, 0.0033 at N = 50, 55, 60; all are below the current bound
     r < 0.034 and above 3 times a target sigma(r) = 0.001.
  P8 [exact] The selection rule behind P3. On S^3 = SU(2), a scalar harmonic of degree l carries (l/2, l/2) of
     SU(2) x SU(2), and a transverse-traceless tensor harmonic at level L carries (L/2 + 1, L/2 - 1) + (L/2 - 1, L/2 + 1)
     (the standard labelling, in which its one-graviton frequency on the unit stack is sqrt(L(L + 2))). The product
     (l1/2, l1/2) x (l2/2, l2/2) contains (j, j') only for |l1 - l2|/2 <= j, j' <= (l1 + l2)/2 in integer steps. For
     every L = 2..60 the smallest l1 + l2 reaching level L is L + 2, so n1 + n2 >= L + 4 with n = l + 1.
  P9 [exact] No elementary axion. (a) Under the reflection theta: x4 -> -x4 the pullback of a general 2-form F has
     eps_{mu nu rho sigma} F F -> -eps F F (the factor is det theta = -1): the density is odd. (b) A real bosonic
     field odd under the reflection would give <Theta F, F> = -int int f(x) f(y) G(x - theta y) < 0 for the positive
     free propagator G = 1/(4 pi^2 |x - y|^2) and positive f at x4 > 0 (checked on a grid of points). (c) Wick
     rotation of the Lorentzian density c E.B (t = -i tau, d t = -i d tau, E_L = i E_E) gives the phase i in the
     exponent: i * (-i) * i = i.

Re-posed checks (first run, 2 November 2026): P5 failed on its registered number, Lambda l = 2.5e61. That number
was this script's own arithmetic error: l = sqrt(3/(8 pi rho_Lambda)) = 1.0e61 and Lambda = sqrt(6 pi) = 4.34 give
Lambda l = 4.4e61, and the identity (Lambda l)^2 = sigma/rho_Lambda = 1.9e123 holds in the run. The check is re-posed at
4.4e61 and now also tests the identity numerically. All other checks passed in the first run.

Edit (11 November 2026): P8 added, to gate the paper's statement of the selection rule in Proposition 5.1 (written
into the paper, which had cited the archive's test_262 for it); rerun.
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


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the tension's stress (w = -1; sweep counts E^4 distance and does not gravitate, see test_653)")
sig, rho, p, t, tau, V = sp.symbols("sigma rho p t tau V", real=True)
g = sp.diag(-1, 1, 1, 1)
T = -sig * g
rho_ = T[0, 0]                     # T_00 = sigma = rho (with g_00 = -1)
p_ = T[1, 1]                       # T_11 = -sigma = p
SE = sig * V * tau
SL = -sig * V * t
ok1 = sp.simplify(p_ + rho_) == 0 and sp.simplify(p_ / rho_ + 1) == 0 and sp.simplify(-SE.subs(tau, sp.I * t) - sp.I * SL) == 0
check("T = -sigma g: p = -rho, w = -1; proper-time sweep -S_E(tau = it) = i S_L", ok1)

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] the lift is the closed-slice curvature perturbation")
chi, th, ph, a, eps = sp.symbols("chi theta phi a epsilon", positive=True)
zeta = sp.Function("zeta")(chi)
r_ = a * sp.exp(eps * zeta)
gm = sp.diag(r_ ** 2 + sp.diff(r_, chi) ** 2, r_ ** 2 * sp.sin(chi) ** 2, r_ ** 2 * sp.sin(chi) ** 2 * sp.sin(th) ** 2)
X = (chi, th, ph)


def ricci_scalar(gm, X):
    gi = gm.inv()
    n = len(X)
    Gam = [[[sum(gi[i, l] * (sp.diff(gm[l, j], X[k]) + sp.diff(gm[l, k], X[j]) - sp.diff(gm[j, k], X[l])) for l in range(n)) / 2
             for k in range(n)] for j in range(n)] for i in range(n)]
    Ric = sp.zeros(n)
    for j in range(n):
        for k in range(n):
            Ric[j, k] = sum(sp.diff(Gam[i][j][k], X[i]) for i in range(n)) - sum(sp.diff(Gam[i][j][i], X[k]) for i in range(n)) \
                + sum(Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i] for i in range(n) for l in range(n))
    return sum(gi[j, k] * Ric[j, k] for j in range(n) for k in range(n))


Rs = ricci_scalar(gm, X)
R1 = sp.simplify(sp.diff(Rs, eps).subs(eps, 0))
R0 = sp.simplify(Rs.subs(eps, 0))
lapz = sp.diff(sp.sin(chi) ** 2 * sp.diff(zeta, chi), chi) / sp.sin(chi) ** 2
ok2 = sp.simplify(R0 - 6 / a ** 2) == 0 and sp.simplify(R1 + 4 * (lapz + 3 * zeta) / a ** 2) == 0
check("R = 6/a^2 - (4/a^2)(Delta + 3) eps zeta + O(eps^2)", ok2, f"R0 = {R0}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] the tensor composite lies above the one-graviton level")
L = sp.symbols("L", positive=True)
ok3 = sp.simplify((L + 4) ** 2 - L * (L + 2)) == 6 * L + 16 and all((Lv + 4) > np.sqrt(Lv * (Lv + 2)) for Lv in range(2, 10001))
check("(L+4)^2 - L(L+2) = 6L + 16 > 0; L = 2..10^4", ok3)

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] the ladder ratio sigma W0/(W2/4piG) = (Lambda a)^2/2")
Gs = 1
sigv = sp.Rational(9, 4)
Lam2 = 6 * sp.pi
ratio = sigv * 2 * sp.pi ** 2 * a ** 3 / (6 * sp.pi ** 2 * a / (4 * sp.pi * Gs))
check("= (Lambda a)^2/2 = 3 pi a^2", sp.simplify(ratio - Lam2 * a ** 2 / 2) == 0 and sp.simplify(ratio - 3 * sp.pi * a ** 2) == 0)

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact + numeric] rho_Lambda/sigma = 1/(Lambda l)^2; today's numbers")
l = sp.symbols("l", positive=True)
ok5a = sp.simplify((3 / (8 * sp.pi * l ** 2)) / sigv - 1 / (Lam2 * l ** 2)) == 0
Mpc = 3.0856775814913673e22
c = 2.99792458e8
tP = 5.391247e-44
lP = 1.616255e-35
H0 = 68.5e3 / Mpc
H0P = H0 * tP
rhoL = 0.69 * 3 * H0P ** 2 / (8 * np.pi)
lds = np.sqrt(3 / (8 * np.pi * rhoL))
ok5b = abs(9 / 4 / rhoL / 1.9e123 - 1) < 0.1 and abs(np.sqrt(6 * np.pi) * lds / 4.4e61 - 1) < 0.1 and abs((np.sqrt(6 * np.pi) * lds) ** 2 * rhoL / (9 / 4) - 1) < 1e-12
check("identity; sigma/rho_Lambda ~ 1.9e123; Lambda l ~ 4.4e61 (re-posed from 2.5e61)", ok5a and ok5b,
      f"sigma/rho_L = {9 / 4 / rhoL:.3e}, Lambda l = {np.sqrt(6 * np.pi) * lds:.3e}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [numeric] the leaf's size from the curvature data")
mu, sd = 0.0023, 0.0011
z0 = mu / sd
x = np.sqrt(mu ** 2 + 4 * sd ** 2) - mu            # closed-side |Omega_k| at Delta chi^2 = 4 above the edge
RH_lp = c / H0 / lP
a_new = RH_lp / np.sqrt(x)
rat_new = 3 * np.pi * a_new ** 2
a_old = RH_lp / np.sqrt(0.0023)
rat_old = 3 * np.pi * a_old ** 2
ok6 = abs(z0 - 2.1) < 0.05 and abs(x / 0.00088 - 1) < 0.02 and abs(a_new / 2.8e62 - 1) < 0.05 and rat_new > 7e125 \
    and abs(a_old / 1.74e62 - 1) < 0.05 and abs(rat_old / 2.8e125 - 1) < 0.05
check("flat at 2.1 sigma; |Omega_k| < 0.00088; a > 2.8e62 l_p; ratio > 7e125 (earlier: 1.74e62, 2.8e125)", ok6,
      f"z = {z0:.2f}, |Ok| = {x:.5f}, a = {a_new:.3e}, ratio = {rat_new:.2e}; earlier a = {a_old:.3e}, ratio = {rat_old:.2e}")

# ------------------------------------------------------------------------------------------------- P7
print("P7  [exact] Starobinsky's r against the bound and a 0.001 target")
rs = {N: sp.Rational(12, N ** 2) for N in (50, 55, 60)}
ok7 = all(v < sp.Rational(34, 1000) and v > sp.Rational(3, 1000) for v in rs.values()) and \
    [round(float(v), 4) for v in rs.values()] == [0.0048, 0.004, 0.0033]
check("r = 12/N^2 = 0.0048, 0.0040, 0.0033: below 0.034, above 3 x 0.001", ok7, f"{[float(v) for v in rs.values()]}")

# ------------------------------------------------------------------------------------------------- P8
print("P8  [exact] the selection rule: two corrugations reach TT level L only from l1 + l2 >= L + 2")


def contains(l1, l2, tj, tjp):
    """(l1/2, l1/2) x (l2/2, l2/2) contains (tj/2, tjp/2)? Spins doubled to stay in integers."""
    allowed = set(range(abs(l1 - l2), l1 + l2 + 1, 2))
    return tj in allowed and tjp in allowed


ok8, mins = True, {}
for Lv in range(2, 61):
    tj, tjp = Lv + 2, Lv - 2                        # doubled spins of (L/2 + 1, L/2 - 1)
    best = min((l1 + l2 for l1 in range(0, 2 * Lv + 6) for l2 in range(0, 2 * Lv + 6)
                if contains(l1, l2, tj, tjp) and contains(l1, l2, tjp, tj)), default=None)
    mins[Lv] = best
    ok8 = ok8 and best == Lv + 2 and (best + 2) ** 2 > Lv * (Lv + 2)
check("min l1 + l2 = L + 2 for L = 2..60, so n1 + n2 >= L + 4 > sqrt(L(L + 2))", ok8,
      f"L = 2, 3, 10, 60: {mins[2]}, {mins[3]}, {mins[10]}, {mins[60]}")

# ------------------------------------------------------------------------------------------------- P9
print("P9  [exact] no elementary axion: eps F F is odd under the reflection, and the coupling is a phase")
idx = range(4)
Fs = sp.Matrix(4, 4, lambda i, j: 0)
syms = {}
for i in idx:
    for j in idx:
        if i < j:
            syms[(i, j)] = sp.Symbol(f"F{i}{j}")
for (i, j), v in syms.items():
    Fs[i, j] = v; Fs[j, i] = -v
Lam = sp.diag(1, 1, 1, -1)
Ft = Lam.T * Fs * Lam
eFF = sum(sp.LeviCivita(a, b, c, d) * Fs[a, b] * Fs[c, d] for a in idx for b in idx for c in idx for d in idx)
eFFt = sum(sp.LeviCivita(a, b, c, d) * Ft[a, b] * Ft[c, d] for a in idx for b in idx for c in idx for d in idx)
ok9a = sp.expand(eFFt + eFF) == 0 and sp.expand(eFF) != 0
rng = np.random.default_rng(613)
pts = rng.uniform(0.1, 2.0, size=(200, 4))
Gp = [1.0 / (4 * np.pi ** 2 * np.sum((x - y * np.array([1, 1, 1, -1])) ** 2)) for x in pts for y in pts]
ok9b = min(Gp) > 0
ok9c = sp.I * (-sp.I) * sp.I == sp.I
check("eps F F odd under x4 -> -x4; the reflected two-point kernel is positive; the coupling is the phase i",
      ok9a and ok9b and ok9c, f"eps F F = {sp.factor(eFF)}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_613: FAILURES:", FAILURES)
    sys.exit(1)
print("test_613: ALL PASS")
