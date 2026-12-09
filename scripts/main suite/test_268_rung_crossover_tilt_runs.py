#!/usr/bin/env python3
"""
test_268 -- A TILT MADE BY TWO RUNGS CROSSING OVER RUNS AT TWICE ITS SIZE

THE QUESTION. Jay (5 October), verbatim: "but what if its a combo of both systems, the tension
w=-1 rung 0 on the leaf and the fourth order at w=-1/3? or doesnt make sense?" Read as a measure
for the lift, the combination is automatic if a Lap^2 term exists: the lift then feels both the
tension's stiffness, test_258 verbatim "G_l(a, a') = a_<^l / (2 sigma n a_>^(l+2))", and test_266
C4's term, verbatim: "With action (b/2) Int zeta Lap^2 zeta, Delta^2 -> 1/(8 pi^2 b) on every
leaf, so A_s = 2.1e-9 needs b ~ 6.0e6." The alternative is test_266 C5, verbatim: "a tilt -eps
is the chord power -|x-y|^eps/eps: 0.965 is scaling dimension -0.0175". This test asks what tilt
and running the combination gives. A back-of-envelope in conversation (6 October), which added
the two stiffnesses on the leaf, gave a tilt of -0.026 and a running of -0.05 at the pivot. The
exact operator below supersedes those two numbers; the ratio of about 2 is unchanged.

THE SETTING, [E4]. The lift zeta, with f = r zeta, on level l (n = l + 1, lambda = l(l+2)),
u = ln r. Up to a boundary term,
    (sigma/2) Int |grad f|^2 d^4x  = (sigma/2) Int e^(4u) [zeta_u^2 + (n^2 - 4) zeta^2] du,
    (b/2) Int zeta Lap^2 zeta d^4x = (b/2) Int [zeta_uu^2 + (l^2 + (l+2)^2) zeta_u^2
                                                 + l^2 (l+2)^2 zeta^2] du.
The one-leaf variance V(n, a) is the coincident Green function of the sum at u = ln a, and
Delta^2 = n^3 V/(2 pi^2). Planck units: Lambda = sqrt(6 pi), sigma = Lambda^4/(16 pi^2).
[M] Planck 2018 at k* = 0.05/Mpc: A_s = 2.1e-9, n_s = 0.9649 +- 0.0042,
dn_s/dln k = -0.0045 +- 0.0067.

PRE-REGISTERED:
  P0 [E4] the stiffness term's reduction: its Euler-Lagrange operator on e^(pu) is
          -((p+2)^2 - n^2) e^((p+4)u), which equals r^5 (-Lap)(r^(p+1) Y) (Cartesian check, l = 2).
  P1 [E4] ONE LEAF, EXACT. The full variable-coefficient problem, discretised in u, gives V.
          With b = 0 it reproduces test_258's 1/(2 sigma n a^4), and with sigma = 0 test_266's
          1/(4 b n lambda), both to 1e-4. It matches the frozen-coefficient closed form
          1/(2 b m1 m2 (m1 + m2)) to 2e-3 at n = 50 and 5e-4 at n >= 200.
  P2 [E4] THE COMPETITION. The stiffness's share is y = sigma a^4/(b n^2). On one fixed leaf it
          dominates the low n, which gives a blue spectrum. Read on each mode's birth leaf,
          Lambda a = sqrt(lambda), y grows as n^2: red, with running/tilt -> 2. Read at
          Lambda a = c n^q (q >= 1, so the mode exists), running/tilt -> 4q - 2 >= 2 wherever
          the amplitude is still near A_s.
  P3 [M]  AGAINST PLANCK. With b = 1/(8 pi^2 A_s), at the birth leaf the pivot (n ~ 3300 to
          10000 as |Omega_k| falls from 0.0045) gives tilt -0.017 to -0.14 with running about
          twice that. Where the tilt is -0.0351 the running is about -0.069, about 9.6 sigma
          from Planck's -0.0045 +- 0.0067. Excluded.
  P4 [E4] CONTROL: test_266 C5's chord power, a fixed scaling dimension, has running below
          1e-6 at the pivot. The tilt Planck sees has to be a near-constant scaling dimension,
          not a crossover between rungs.
"""
import math
import numpy as np
import sympy as sp
import mpmath as mp
import scipy.sparse as sps
import scipy.sparse.linalg as spl

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P0 the stiffness term on the stack
u, p = sp.symbols('u p', real=True)
nS = sp.symbols('n', positive=True)
z = sp.exp(p * u)
EL = -sp.diff(sp.exp(4 * u) * sp.diff(z, u), u) + (nS**2 - 4) * sp.exp(4 * u) * z
ok0 = sp.simplify(EL + ((p + 2)**2 - nS**2) * sp.exp((p + 4) * u)) == 0
x = sp.symbols('x1:5', real=True)
q = sp.symbols('q')
r2 = sum(xi**2 for xi in x)
lap = lambda f: sum(sp.diff(f, xi, 2) for xi in x)
H = x[0] * x[1]                                                          # l = 2, n = 3
f = r2**((q + 1 - 2) / 2) * H                                            # r^(p+1) Y with p = q
pt = {x[0]: 1, x[1]: 2, x[2]: 3, x[3]: 4}
val = sp.simplify((r2**sp.Rational(5, 2) * (-lap(f)) / (r2**((q + 4) / 2) * H / r2)).subs(pt))
ok0 &= sp.expand(val + ((q + 2)**2 - 9)) == 0
print(f"  [E4] stiffness EL on e^(pu): -((p+2)^2 - n^2) e^((p+4)u);  Cartesian r^5(-Lap)(r^(p+1) Y)/(r^(p+4) Y) at l = 2: {sp.factor(val)}")
check("P0 [E4] the tension's stiffness on the stack is e^(4u)[zeta_u^2 + (n^2 - 4) zeta^2]", ok0)


# ---------------------------------------------------------------- P1 one leaf, exact
def V_frozen(n, A, b):
    """Coincident Green function with coefficients frozen at the reading leaf; A = sigma a^4."""
    l = n - 1
    if b == 0:
        return 1 / (2 * A * math.sqrt(n * n - 4))
    s = (l * l + (l + 2)**2) + A / b
    m12 = math.sqrt(l * l * (l + 2)**2 + (A / b) * (n * n - 4))
    return 1 / (b * 2 * m12 * math.sqrt(s + 2 * m12))


def V_ode(n, A, b, N=3001, Wn=30.0):
    """The full variable-coefficient problem on [-Wn/n, Wn/n] around the reading leaf (a = 1)."""
    l = n - 1
    W = Wn / n
    v = np.linspace(-W, W, N)
    h = v[1] - v[0]
    e = np.ones(N)
    D1 = sps.diags([-e[:-1], e[:-1]], [0, 1], shape=(N - 1, N)) / h
    D2 = sps.diags([e[:-2], -2 * e[:-2], e[:-2]], [0, 1, 2], shape=(N - 2, N)) / h**2
    vm = 0.5 * (v[1:] + v[:-1])
    M = A * (h * D1.T @ sps.diags(np.exp(4 * vm)) @ D1 + h * sps.diags(np.exp(4 * v) * (n * n - 4)))
    if b:
        M = M + b * (h * D2.T @ D2 + (l * l + (l + 2)**2) * h * D1.T @ D1
                     + (l * l * (l + 2)**2) * h * sps.identity(N))
    rhs = np.zeros(N)
    rhs[N // 2] = 1.0
    return spl.spsolve(M.tocsc(), rhs)[N // 2]


ok1 = True
print("     n    sigma-only/exact - 1    b-only/exact - 1    exact/frozen - 1 at y = 0.1, 1, 10")
for n in (50, 200, 800):
    l = n - 1
    lam = l * (l + 2)
    e_s = V_ode(n, 1.0, 0) * 2 * n - 1
    e_b = V_ode(n, 0.0, 1.0) * 4 * n * lam - 1
    e_f = [V_ode(n, 1.0, 1 / (y * n * n)) / V_frozen(n, 1.0, 1 / (y * n * n)) - 1 for y in (0.1, 1.0, 10.0)]
    print(f"  {n:5d}    {e_s:+.2e}              {e_b:+.2e}           " + "  ".join(f"{d:+.1e}" for d in e_f))
    ok1 &= abs(e_s) < 1e-4 and abs(e_b) < 1e-4
    ok1 &= max(abs(d) for d in e_f) < (2e-3 if n == 50 else 5e-4)
check("P1 [E4] the exact one-leaf variance reproduces both measures and the frozen closed form", ok1,
      "the closed form is used at the pivot, where n ~ 5000")

# ---------------------------------------------------------------- P2 the competition
As = 2.1e-9
b_pl = 1 / (8 * math.pi**2 * As)
LAM = math.sqrt(6 * math.pi)


def Delta2(n, La):
    A = La**4 / (16 * math.pi**2)                                       # sigma a^4 = (Lambda a)^4/(16 pi^2)
    return n**3 * V_frozen(n, A, b_pl) / (2 * math.pi**2)


def tilt_run(F, n, d=0.02):
    L = lambda xx: math.log(F(math.exp(xx)))
    x0 = math.log(n)
    return (L(x0 + d) - L(x0 - d)) / (2 * d), (L(x0 + d) - 2 * L(x0) + L(x0 - d)) / d**2


birth = lambda n: Delta2(n, math.sqrt(n * n - 1.0))
fixed = lambda La: (lambda n: Delta2(n, La))
t_fix, _ = tilt_run(fixed(2e4), 3000)
t_b, r_b = tilt_run(birth, 3300)
ok2 = t_fix > 0.5 and t_b < 0 and abs(r_b / t_b - 2) < 0.05


def c_for(q, target=-0.0351, n0=5000):
    lo, hi = 1e-8, 10.0
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        if tilt_run(lambda n: Delta2(n, mid * n**q), n0)[0] > target:
            lo = mid
        else:
            hi = mid
    return lo


ratios = {}
for qq in (1.0, 1.5, 2.0):
    cq = c_for(qq)
    t, rr = tilt_run(lambda n: Delta2(n, cq * n**qq), 5000)
    ratios[qq] = (t, rr, rr / t, Delta2(5000, cq * 5000**qq) / As)
    ok2 &= abs(t + 0.0351) < 1e-4 and abs(rr / t - (4 * qq - 2)) < 0.15 * (4 * qq - 2)
print(f"  [E4] one fixed leaf (Lambda a = 2e4), n = 3000: tilt {t_fix:+.3f} (blue);  birth leaf, n = 3300: tilt {t_b:+.4f},"
      f" running {r_b:+.4f}, ratio {r_b / t_b:.2f}")
print("  [E4] reading at Lambda a = c n^q, tuned to tilt -0.0351 at n = 5000: "
      + ";  ".join(f"q={k}: running {v[1]:+.4f}, ratio {v[2]:.2f} (4q-2 = {4 * k - 2:.0f}), Delta^2/A_s {v[3]:.3f}"
                   for k, v in ratios.items()))
check("P2 [E4] the stiffness's share grows with n wherever the mode exists: red, running/tilt -> 4q - 2 >= 2", ok2,
      "on one fixed leaf it is blue")

# ---------------------------------------------------------------- P3 against Planck
rows = [(n,) + tilt_run(birth, n) + (birth(n) / As,) for n in (3300, 5000, 10000)]
lo, hi = 2000.0, 20000.0
for _ in range(80):
    mid = math.sqrt(lo * hi)
    if tilt_run(birth, mid)[0] > -0.0351:
        lo = mid
    else:
        hi = mid
t_star, r_star = tilt_run(birth, lo)
nsig = (r_star - (-0.0045)) / 0.0067
ok3 = all(-0.2 < t < -0.01 and 1.7 < r / t < 2.1 for _, t, r, _ in rows)
ok3 &= abs(t_star + 0.0351) < 1e-4 and -0.08 < r_star < -0.06 and nsig < -8
print("   n_pivot    tilt      running    ratio    Delta^2/A_s")
for n, t, r, a in rows:
    print(f"   {n:6d}    {t:+.4f}   {r:+.4f}    {r / t:.2f}     {a:.4f}")
print(f"  [M]  tilt -0.0351 at n = {lo:.0f}: running {r_star:+.4f}, {abs(nsig):.1f} sigma from Planck's -0.0045 +- 0.0067")
check("P3 [M] the birth-leaf crossover gives the right tilt only with about twice that running: excluded", ok3)

# ---------------------------------------------------------------- P4 control: a scaling dimension does not run
mp.mp.dps = 30
eps_c = mp.mpf('0.035')
al = -eps_c / 2
Dc = lambda l: (l + 1)**3 * mp.gamma(l + al) / mp.gamma(l + 3 - al)
lnD = lambda xx: mp.log(Dc(mp.exp(xx) - 1))
x0, d = mp.log(5001), mp.mpf('0.02')
t_c = (lnD(x0 + d) - lnD(x0 - d)) / (2 * d)
r_c = (lnD(x0 + d) - 2 * lnD(x0) + lnD(x0 - d)) / d**2
ok4 = abs(t_c + eps_c) < 1e-5 and abs(r_c) < 1e-6
print(f"  [E4] chord power at the pivot: tilt {float(t_c):+.6f}, running {float(r_c):+.1e}")
check("P4 [E4] control: a fixed scaling dimension gives the tilt with no running", ok4)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. If the lift carries a Lap^2 term, it also feels the tension's stiffness, and the two
compete: the stiffness's share is y = sigma a^4/(b n^2). On one leaf it suppresses the low n
(blue). Read where each mode is born, y grows as n^2 and the spectrum tilts red: about -0.04 at
n = 5000, with b fixed by A_s and nothing else tuned. But a tilt made by a crossover runs at
(4q - 2) times its own size, at least twice. Where it matches Planck's -0.035 the running is
-0.069, about 9.6 sigma from the measured -0.0045 +- 0.0067. So the observed tilt is not a
crossover between rungs; it has to be a near-constant scaling dimension (test_266 C5).
""")
import sys                                                               # noqa: E402
sys.exit(1 if FAILURES else 0)
