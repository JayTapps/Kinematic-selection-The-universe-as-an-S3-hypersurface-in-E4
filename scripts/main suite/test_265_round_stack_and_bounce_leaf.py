#!/usr/bin/env python3
"""
test_265 -- HOW ROUND THE STACK GETS, AND THE RIPPLES ON A BOUNCE LEAF

THE QUESTION. TODO 1.1's scalar side, quoted verbatim: "the scalar seed -- what sets the area
law below the wall scale at the phase change, the tilt (the log correction), and the
amplitude 2.1x10^-9 with no free parameters". Jay (5 October): does the leaf's size matter
for corrugations -- can they make the first leaf actually non-spherical -- and what do
perturbations leave in the round stack? The two checks agreed that day: how round the stack
gets and when; and the ripple spectrum on a first leaf at the peak of a Coleman-type action,
with its -3/a^2 Jacobi operator against the stage's +1.

THE SETTING, [E4]. Round S^3 leaves nested by radius a in flat E^4; s = Lambda a. The measure
is test_258's, verbatim: "G_l(a, a') = a_<^l / (2 sigma n a_>^(l+2))
= exp(-n |ln a - ln a'|) / (2 sigma n a a'). Along the advance each harmonic falls off with
rate n per unit ln a." So each normalized mode has variance 1/(2 sigma n a^2) on its leaf, with
sigma = Lambda^4/(16 pi^2). The smooth wall is test_258's, w(x) = erfc((x - 1)/0.05)/2,
x = lambda_l/s^2. The lift is zeta = f/a; l = 0, 1 are gauge (test_263 P1), so a leaf's shape
is its l >= 2 content. In Planck units (G = 1) Lambda = sqrt(6 pi), so a = s/4.34 l_p.

PRE-REGISTERED:
  P0 [E4] background (ks_speclib): Vol(S^3) = 2 pi^2; Rayleigh quotients 3, 8, 15.
  A1 [E4] HOW ROUND, AND WHEN. Below s = sqrt 8 the wall admits no shape mode, so the first
          leaves are round (exactly with the hard wall, to 1e-8 with the smooth one). l = 2
          switches on at s = sqrt 8, the lumpiness peaks just after (zeta_rms ~ 0.4), then
          falls as zeta_rms -> sqrt(2)/s: 10% by s ~ 14, 1% by s ~ 140. The slope variance
          settles at test_258's ceiling, 1, once a few levels are in.
  A2 [E4] WHAT THE STACK KEEPS. Two leaves' lifts in mode l correlate as (a'/a)^(l+1), so a
          lump from the first leaves is forgotten as a power: an l = 2 lump from s = 3 keeps
          1e-3 of its correlation by s = 30. Each leaf carries its own fresh lift, with
          Delta^2 = 4 n^2 w/s^4 on one leaf (n_s = 3) and 2 n^2/(n^2 - 1)^2 along the births
          (n_s = -1). Neither is flat, and the amplitude falls as (Lambda a)^-4.
  B1 [E4] A BOUNCE LEAF -- conditional: it needs a volume term eps, and eps != 0 against the
          leaf as reflection surface is the open crux of 5 October. B(a) = sigma W0 - eps V4 is
          stationary at a_c = 3 sigma/eps, and its second variation along a level-l harmonic is
          sigma a_c (lambda_l - 3) Int Y^2: l = 0 negative (the one growth direction), l = 1
          zero (translations), l = 2, 3 positive (5 and 12). Computed directly from the
          radial-graph area and the enclosed 4-volume.
  B2 [E4] ITS RIPPLES. With weight exp(-B) each ripple has <zeta^2> = 1/(sigma a_c^3 (lambda - 3)):
          every l >= 2 survives, with weight 1/((l - 1)(l + 3)), and
          Delta^2 = n^3/(2 pi^2 sigma a_c^3 (n^2 - 4)) -> n/(4 B_c): blue (n_s = 2). Against a
          leaf field with the stage's +1 (eigenvalue lambda + 1) the low l are boosted by
          (lambda + 1)/(lambda - 3): 1.8 at l = 2.
"""
import os
import sys
import math
import numpy as np
import sympy as sp
from scipy.special import erfc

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

# ---------------------------------------------------------------- A1 how round, and when
wall = lambda x: 0.5 * erfc((x - 1) / 0.05)
LAM_P = math.sqrt(6 * math.pi)                                          # Lambda in Planck units (G = 1)


def shape_and_slope(s):
    l = np.arange(2, int(2 * s) + 40)
    lam = l * (l + 2.0)
    z2 = np.sum(4 * (l + 1) * wall(lam / s**2)) / s**4                 # <zeta^2>, shape modes l >= 2
    l1 = np.arange(1, int(2 * s) + 40)
    lam1 = l1 * (l1 + 2.0)
    sl = np.sum(4 * (l1 + 1) * lam1 * wall(lam1 / s**2)) / s**4        # <|grad f|^2> on the leaf
    return math.sqrt(z2), sl


svals = [1.5, 2.5, math.sqrt(8) + 1e-9, 3.5, 5, 10, 30, 100, 300, 1000]
rows = [(s,) + shape_and_slope(s) for s in svals]
okA1 = shape_and_slope(2.5)[0] < 1e-6
okA1 &= all(abs(z * s / math.sqrt(2) - 1) < 0.03 for s, z, _ in rows if s >= 100)
okA1 &= all(abs(sl - 1) < 0.03 for s, _, sl in rows if s >= 30)
grid = np.linspace(2.85, 8, 400)
peak_s = grid[int(np.argmax([shape_and_slope(s)[0] for s in grid]))]
peak_z = shape_and_slope(peak_s)[0]
okA1 &= 0.3 < peak_z < 0.5
print("   Lambda a    a / l_p    zeta_rms (shape)    sqrt2/(Lambda a)    slope variance")
for s, z, sl in rows:
    print(f"   {s:8.2f}   {s / LAM_P:8.2f}    {z:14.4e}    {math.sqrt(2) / s:14.4e}    {sl:12.5f}")
print(f"  [E4] lumpiness peaks at Lambda a = {peak_s:.2f} (a = {peak_s / LAM_P:.2f} l_p) with zeta_rms = {peak_z:.2f};"
      f" 10% by Lambda a ~ {math.sqrt(2) / 0.1:.0f} ({math.sqrt(2) / 0.1 / LAM_P:.1f} l_p),"
      f" 1% by ~ {math.sqrt(2) / 0.01:.0f} ({math.sqrt(2) / 0.01 / LAM_P:.0f} l_p)")
check("A1 [E4] the first leaves are round; lumpiness switches on at sqrt 8, peaks near 0.4, then fades as sqrt2/(Lambda a)",
      okA1, "the slope variance settles at the ceiling, 1")

# ---------------------------------------------------------------- A2 what the stack keeps
aa, ap, sg = sp.symbols('a a_p sigma', positive=True)
lsym = sp.symbols('l', positive=True, integer=True)
nsym = lsym + 1
G = lambda lo, hi: lo**lsym / (2 * sg * nsym * hi**(lsym + 2))         # test_258, a_< = lo, a_> = hi
corr = sp.simplify(G(ap, aa) / sp.sqrt(G(ap, ap) * G(aa, aa)))
okA2 = sp.simplify(corr - (ap / aa)**nsym) == 0
s_today = LAM_P * 1.3e62                                               # [M] today's leaf, order of magnitude
kept = [(s2, (3.0 / s2)**3) for s2 in (30.0, 300.0, s_today)]
nn = np.arange(20, 4001, dtype=float)
lam_n = nn**2 - 1
s_fix = 2e4
tilt = lambda D: np.polyfit(np.log(nn[-200:]), np.log(D[-200:]), 1)[0]
t_leaf = tilt(4 * nn**2 * wall(lam_n / s_fix**2) / s_fix**4)
t_birth = tilt(4 * nn**2 * 0.5 / lam_n**2)
okA2 &= abs(t_leaf - 2) < 1e-3 and abs(t_birth + 2) < 1e-3
print(f"  [E4] correlation of two leaves' lifts in mode l: {corr}")
print("  [E4] an l = 2 lump from Lambda a = 3 keeps " + ";  ".join(f"{k:.0e} by Lambda a = {s2:.0e}" for s2, k in kept))
print(f"  [E4] lift spectrum n_s - 1: one leaf {t_leaf:+.4f};  each mode on its birth leaf {t_birth:+.4f}")
check("A2 [E4] the stack forgets its first lumps as (a'/a)^(l+1); each leaf's own lift is blue", okA2,
      "the births are red; neither is flat")

# ---------------------------------------------------------------- B1 a bounce leaf
sig_b, eps_b = 1.0, 1.0
a_c = 3 * sig_b / eps_b


def B_of(Yexpr, t):
    Y = LB.ev(Yexpr)
    g2 = LB.grad2(Yexpr) if Yexpr != 1 else np.zeros(LB.CC.shape)
    r = a_c + t * Y
    return sig_b * LB.I(r**2 * np.sqrt(r**2 + t**2 * g2)) - eps_b * LB.I(r**4 / 4)


one = sp.Integer(1)
D1 = lambda h: (B_of(one, h) - B_of(one, -h)) / (2 * h)
slope_c = (4 * D1(5e-4) - D1(1e-3)) / 3                                 # Richardson: B is quartic along l = 0
okB1 = abs(slope_c) < 1e-6
h = 1e-3
modes = [(0, one), (1, LB.x4), (2, LB.x1 * LB.x2), (3, 8 * cz**3 - 4 * cz)]
print(f"  [E4] dB/da at a_c = 3 sigma/eps: {slope_c:.2e}")
print("   l    d2B/dt2 (direct)    sigma a_c (lambda - 3) Int Y^2")
for l, Y in modes:
    d2 = (B_of(Y, h) - 2 * B_of(Y, 0) + B_of(Y, -h)) / h**2
    pred = sig_b * a_c * (l * (l + 2) - 3) * LB.I(LB.ev(Y)**2)
    print(f"   {l}    {d2:16.6f}    {pred:16.6f}")
    okB1 &= abs(d2 - pred) < 1e-4 * max(1.0, abs(pred))
check("B1 [E4] a bounce leaf's shape operator is -Laplacian - 3/a^2: l=0 negative, l=1 zero, l>=2 positive", okB1,
      "conditional on a volume term eps")

# ---------------------------------------------------------------- B2 its ripples
nb = np.arange(3, 4001, dtype=float)                                   # l >= 2
Bc = 27 * math.pi**2 * sig_b**4 / (2 * eps_b**3)
D_b = nb**3 / (2 * math.pi**2 * sig_b * a_c**3 * (nb**2 - 4))
t_b = np.polyfit(np.log(nb[-200:]), np.log(D_b[-200:]), 1)[0]
weights = [(l, 1 / ((l - 1) * (l + 3))) for l in (2, 3, 4, 10)]
boost = [(l, (l * (l + 2) + 1) / (l * (l + 2) - 3)) for l in (2, 3, 4, 10)]
okB2 = abs(t_b - 1) < 1e-3 and abs(D_b[-1] / (nb[-1] / (4 * Bc)) - 1) < 1e-3 and abs(boost[0][1] - 1.8) < 1e-12
okB2 &= abs(sig_b * a_c**3 - 2 * Bc / math.pi**2) < 1e-9
print("  [E4] ripple weights 1/((l-1)(l+3)): " + ", ".join(f"l={l} {w:.4f}" for l, w in weights))
print(f"  [E4] bounce ripples: n_s - 1 = {t_b:+.4f};  Delta^2 -> n/(4 B_c);  boost over the stage's +1: "
      + ", ".join(f"l={l} x{b:.2f}" for l, b in boost))
check("B2 [E4] every l >= 2 survives on a bounce leaf; the ripples are blue, the largest scales boosted", okB2)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. The first leaves are round: below Lambda a = sqrt 8 (a < 0.65 l_p) only the gauge
modes l = 0, 1 fit under the wall. Lumpiness switches on with l = 2, peaks near zeta_rms = 0.4
just after, and fades as sqrt2/(Lambda a): 10% by about 3 l_p, 1% by about 30 l_p. The slope
stays at the ceiling, so the leaf is Planck-rough but round in shape. The stack forgets its
first lumps as (a'/a)^(l+1); each leaf carries only its own fresh lift, blue on the leaf (n_s = 3)
and red along the births (n_s = -1), with amplitude falling as (Lambda a)^-4. A bounce leaf,
if eps is allowed, keeps every l >= 2 with weight 1/((l - 1)(l + 3)) -- l = 2 boosted 1.8x over
the stage's +1 -- and its ripples are blue (n_s = 2). Nothing here is flat.
""")
sys.exit(1 if FAILURES else 0)
