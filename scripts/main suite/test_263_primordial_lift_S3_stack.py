#!/usr/bin/env python3
"""
test_263 -- THE PRIMORDIAL LIFT ON THE S^3 STACK: WHAT THE PHASE CHANGE HAS TO SUPPLY

THE QUESTION. TODO 1.1's scalar side, quoted verbatim: "the scalar spectrum, which must come
from a non-conformal field". The corpus borrows Starobinsky; test_221, verbatim: "The de
Sitter attractor, the numbers n_s = 1 - 2/N and r = 12/N^2, and the anomaly coefficients
themselves are Starobinsky 1980 and standard. The framework does not derive them". Jay's
hunch (5 October): the seed is tied to the phase change from no leaf to leaf 1, and since n_s
is close to 1 it acts like a lift everywhere -- "you almost couldnt tell it was just a larger
bubble" -- with the S^3 spectrum and the cutoffs setting the departure from 1. This test sets
the lift up natively and finds what the phase change has to supply. It does not compute the
seed.

THE SETTING, [E4]. Round S^3 leaves nested by radius a in flat E^4. The lift of a leaf is
zeta = delta ln a = f/a, f the displacement along the advance. On the unit S^3, with
n = l + 1, degeneracy n^2 and per-mode variance P(n), the spectrum per log level is
Delta^2(n) = n^3 P(n) / (2 pi^2). The slope wall lambda_l <= (Lambda a)^2 switches mode l on
at Lambda a_l = sqrt(lambda_l). LABELS: [E4] Euclidean side; [M] Lorentzian reading, with the
expansion history inherited.

PRE-REGISTERED:
  P0 [E4] background (ks_speclib): Vol(S^3) = 2 pi^2; Rayleigh quotients 3, 8, 15.
  P1 [E4] THE UNIFORM LIFT IS THE STACK'S DILATATION. r = a(1 + zeta0) has induced metric
          a^2 (1 + zeta0)^2 gamma exactly, the leaf at radius a(1 + zeta0): a uniform lift is a
          move along the stack, Jay's "larger bubble". Under x -> s x, a -> s a and f -> s f,
          so zeta has dimension zero. The l = 1 lift is a translation: its first-order metric
          change 2 a^2 zeta1 x_k gamma equals -a^2 zeta1 times the Lie derivative of gamma along
          grad x_k. So the observable lift starts at l = 2 (closed-universe scalar modes n >= 3).
  P2 [E4] THE CORRUGATION'S OWN LIFT IS BLUE. From test_258, P(n) = 1/(2 sigma n a^4), so
          Delta^2 grows as n^2: n_s = 3.
  P3 [E4] A LIFT WITH NO BUILT-IN SCALE IS FLAT. A dimension-zero (logarithmic) field on E^4
          restricted to a leaf carries ln a only in its l = 0 part, and -ln|x - y| on S^3 has
          zonal coefficients 1/(l(l+2)). So P(n) = 2 pi^2/(n(n^2 - 1)) and
          Delta^2(n) = n^2/(n^2 - 1): flat, with tilt -2/(n^2 - 1) from S^3 alone -- about -0.02
          at n = 10, -2e-4 at n = 100, below 1e-7 at CMB scales.
  P4 [E4] THE WALL DOES NOT TILT IT. Every mode meets the wall at the same physical wavenumber
          Lambda, so a dimension-zero lift whose birth amplitude does not see the leaf radius
          stays flat. A tilt needs the birth amplitude F to drift with the birth radius:
          n_s - 1 = d ln F / d ln a at a_l. For 0.965 at the CMB pivot (L ~ 5000, born at
          a ~ 1e3 l_p) the drift must be -0.035 per e-fold of leaf radius.
  P5 [M]  THE HORIZON AT BIRTH. A mode born at the wall has physical wavenumber Lambda, so it
          starts outside the Hubble radius only if H > Lambda at its birth. In a Planckian start,
          H = M_p (l_p/a)^2, every mode with l >= 2 is born inside, the pivot with
          H/Lambda ~ 2e-7.
"""
import os
import sys
import math
import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'libraries'))
import ks_speclib as LB                                  # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P0 background
LB.set_grid(30)
vol = LB.I(np.ones(LB.CC.shape))
cz = sp.cos(LB.chi)
harm = [(1, LB.x4), (2, LB.x1 * LB.x2), (3, 8 * cz**3 - 4 * cz)]
rq = [LB.I(LB.grad2(Y)) / LB.I(LB.ev(Y)**2) for _, Y in harm]
ok0 = abs(vol - 2 * math.pi**2) < 1e-8 and all(abs(r - l * (l + 2)) < 1e-8 for (l, _), r in zip(harm, rq))
print(f"  [E4] Vol(S^3) = {vol:.10f};  Rayleigh quotients l=1,2,3: {', '.join(f'{r:.8f}' for r in rq)}")
check("P0 [E4] round-S^3 background (ks_speclib)", ok0)

# ---------------------------------------------------------------- P1 the uniform lift is a dilatation
chi, th, ph = LB.chi, LB.th, LB.ph
X = [chi, th, ph]
xs = [LB.x1, LB.x2, LB.x3, LB.x4]
gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2 * sp.sin(th)**2)
gi = gam.inv()
Gam = [[[sum(gi[i, m] * (sp.diff(gam[m, j], X[k]) + sp.diff(gam[m, k], X[j]) - sp.diff(gam[j, k], X[m]))
             for m in range(3)) / 2 for k in range(3)] for j in range(3)] for i in range(3)]
hess = lambda u: sp.Matrix(3, 3, lambda j, k: sp.diff(u, X[j], X[k])
                           - sum(Gam[i][j][k] * sp.diff(u, X[i]) for i in range(3)))
rng = np.random.default_rng(263)
pts = [(rng.uniform(0.3, 2.8), rng.uniform(0.3, 2.8), rng.uniform(0, 6.2)) for _ in range(6)]
num = lambda M: max(abs(complex(M[j, k].subs({chi: p[0], th: p[1], ph: p[2]}).evalf())) for p in pts
                    for j in range(3) for k in range(3))

a, z0, z1, s = sp.symbols('a zeta0 zeta1 s', positive=True)
Xemb = [a * (1 + z0) * xv for xv in xs]                               # uniform lift r = a(1 + zeta0)
g_ind = sp.Matrix(3, 3, lambda j, k: sum(sp.diff(Xc, X[j]) * sp.diff(Xc, X[k]) for Xc in Xemb))
ok1a = num((g_ind - a**2 * (1 + z0)**2 * gam).subs({a: sp.Rational(3, 2), z0: sp.Rational(1, 7)})) < 1e-12
fsym = sp.symbols('f', positive=True)
ok1b = sp.simplify((s * fsym) / (s * a) - fsym / a) == 0              # zeta = f/a has dimension zero
ok1c = all(num(hess(xk) + xk * gam) < 1e-12 for xk in xs)            # L_{grad x_k} gamma = 2 Hess x_k = -2 x_k gamma
dg1 = sp.expand(((a + a * z1 * LB.x4)**2 - a**2) / z1).subs(z1, 0)    # first-order metric change, coefficient of gamma
ok1c &= sp.simplify(dg1 - 2 * a**2 * LB.x4) == 0
print("  [E4] r = a(1 + zeta0): g = a^2 (1 + zeta0)^2 gamma (the next leaf);  zeta = f/a invariant under x -> s x")
print("  [E4] l = 1: delta g = 2 a^2 zeta1 x_k gamma = -a^2 zeta1 L_{grad x_k} gamma  (a translation)")
check("P1 [E4] the uniform lift is the stack's dilatation and l = 1 is a translation; observable lift from l = 2",
      ok1a and ok1b and ok1c)

# ---------------------------------------------------------------- P2 the corrugation's own lift
nn = sp.symbols('n', positive=True)
sig = sp.symbols('sigma', positive=True)
P_corr = 1 / (2 * sig * nn * a**4)                                     # G_l(a,a)/a^2 from test_258
D_corr = nn**3 * P_corr / (2 * sp.pi**2)
tilt_corr = sp.simplify(nn * sp.diff(sp.log(D_corr), nn))
ok2 = tilt_corr == 2
print(f"  [E4] corrugation lift: Delta^2 = {sp.simplify(D_corr)};  n_s - 1 = {tilt_corr}")
check("P2 [E4] the corrugation's own lift is blue, n_s = 3", ok2)

# ---------------------------------------------------------------- P3 a lift with no built-in scale
mp.mp.dps = 20
logk = lambda t: -mp.log(2 * mp.sin(t / 2))                           # -ln|xhat - yhat| on the unit S^3
UW = lambda l, t: mp.sin((l + 1) * t) * mp.sin(t)                      # U_l(cos t) sin^2 t, U_l the S^3 zonal harmonic
coef = [(2 / mp.pi) * mp.quad(lambda t: logk(t) * UW(l, t), [0, mp.pi / 2, mp.pi]) for l in range(1, 9)]
ok3 = all(abs(cv - mp.mpf(1) / (l * (l + 2))) < mp.mpf('1e-12') for l, cv in zip(range(1, 9), coef))
x_, y_ = sp.symbols('x y', positive=True)
ok3 &= sp.simplify(sp.expand_log(-sp.log(a * x_), force=True) - (-sp.log(a) - sp.log(x_))) == 0  # ln a only in l = 0
P_flat = 2 * sp.pi**2 / (nn * (nn**2 - 1))
D_flat = sp.simplify(nn**3 * P_flat / (2 * sp.pi**2))
tilt_flat = sp.simplify(nn * sp.diff(sp.log(D_flat), nn))
ok3 &= sp.simplify(D_flat - nn**2 / (nn**2 - 1)) == 0 and sp.simplify(tilt_flat + 2 / (nn**2 - 1)) == 0
tv = {n_: float(tilt_flat.subs(nn, n_)) for n_ in (10, 100, 5000)}
ok3 &= abs(tv[5000]) < 1e-7
print(f"  [E4] zonal coefficients of -ln|x - y| on S^3, l = 1..8: "
      + ", ".join(mp.nstr(cv * l * (l + 2), 12) for l, cv in zip(range(1, 9), coef)) + "  (x l(l+2))")
print(f"  [E4] Delta^2(n) = {D_flat};  S^3 tilt -2/(n^2-1): n=10 {tv[10]:.4f}, n=100 {tv[100]:.2e}, n=5000 {tv[5000]:.1e}")
check("P3 [E4] a dimension-zero lift is flat on S^3; S^3 alone tilts it by -2/(n^2 - 1)", ok3,
      "far too small to give 0.035 at CMB scales")

# ---------------------------------------------------------------- P4 births at the wall
Lam = math.sqrt(6 * math.pi)                                           # wall scale in 1/l_p, from G = 6 pi/Lambda^2
ls = np.arange(2, 200001)
nv = ls + 1.0
a_birth = np.sqrt(ls * (ls + 2.0)) / Lam                               # Lambda a_l = sqrt(lambda_l)
P0v = 2 * np.pi**2 / (nv * (nv**2 - 1))


def tilt_at(Pv, n_star):
    D = np.log(nv**3 * Pv / (2 * np.pi**2))
    i = int(np.argmin(np.abs(nv - n_star)))
    return (D[i + 1] - D[i - 1]) / (np.log(nv[i + 1]) - np.log(nv[i - 1]))


eps = -0.035
t_none = tilt_at(P0v, 5000)
t_pow = tilt_at(P0v * (Lam * a_birth)**eps, 5000)
ok4 = abs(t_none - float(tilt_flat.subs(nn, 5000))) < 1e-6 and abs(t_pow - eps) < 1e-4
piv = int(np.argmin(np.abs(ls - 5000)))
print(f"  [E4] births: l = 2 at a = {a_birth[0]:.2f} l_p;  pivot l ~ 5000 at a = {a_birth[piv]:.0f} l_p;"
      f"  l = 2e5 at a = {a_birth[-1]:.2e} l_p")
print(f"  [E4] no drift: tilt at the pivot {t_none:.1e};  birth amplitude ~ (Lambda a)^-0.035: tilt {t_pow:.4f}")
pl = 0.035 * math.log(Lam * a_birth[piv])
print(f"  [E4] illustration only: a log drift (ln Lambda a)^-p gives 0.965 at the pivot for p = {pl:.2f},"
      f" with running {-(0.035**2) / pl:.4f}  (p not derived)")
check("P4 [E4] the wall does not tilt a dimension-zero lift; the tilt is the drift of the birth amplitude", ok4,
      "-0.035 per e-fold of leaf radius at a ~ 1e3 l_p")

# ---------------------------------------------------------------- P5 the horizon at birth
H_planck = (1 / a_birth)**2                                            # Planckian start, units of M_p
ratio = H_planck / Lam
ok5 = bool(np.all(ratio < 1)) and ratio[piv] < 1e-5
print(f"  [M]  born outside the Hubble radius iff H > Lambda at birth.  Planckian start H = M_p (l_p/a)^2:"
      f" H/Lambda = {ratio[0]:.2f} at l = 2, {ratio[piv]:.1e} at the pivot")
check("P5 [M] below the wall scale, every mode is born inside the Hubble radius", ok5)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. Jay's larger bubble is exact: a uniform lift is a dilatation of the stack, a move to
the next leaf, and l = 1 is a translation, so the observable lift starts at l = 2. A lift with
no built-in scale -- a dimension-zero field, which is what area-law energy fluctuations would
give -- is flat on S^3, Delta^2 = n^2/(n^2 - 1). S^3 alone tilts it by -2/(n^2 - 1), red but
below 1e-7 at CMB scales, so the 0.035 cannot come from S^3. Births at the wall do not tilt it
either, because every mode meets the wall at the same physical wavenumber. The tilt has to be
a drift of the birth amplitude with the leaf radius, -0.035 per e-fold near a ~ 1e3 l_p, where
the CMB pivot is born. The corrugation's own lift is blue, n_s = 3.

And a mode born at the wall starts inside the Hubble radius unless the expansion is faster
than the wall scale at its birth. So the phase change has to supply three things: a lift with
no built-in scale, a drift of about -0.035 per e-fold near a ~ 1e3 l_p, and a way for modes
born inside the Hubble radius to carry super-horizon initial conditions -- a later accelerated
stage, or the Euclidean leaf-wide correlation doing that job.
""")
sys.exit(1 if FAILURES else 0)
