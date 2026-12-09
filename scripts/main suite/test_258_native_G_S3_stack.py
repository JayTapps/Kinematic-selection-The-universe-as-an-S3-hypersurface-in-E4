#!/usr/bin/env python3
"""
test_258 -- G FROM THE MEASURE ON THE S^3 STACK: ONE FIELD, THE SLOPE WALL, THE ENERGY RUNG

SUPERSEDES the value reported in test_257 D1, and restores test_245's sigma = 9/4
by the native route. QUOTED VERBATIM:
  test_257 D1: "With one field, 9 and 27/4. Both use a proper-time G, which B2
    excludes."
  test_257 RESULT D: "9/4 rested on N = 2 and a proper-time G; with one field the
    corpus pairing gives 9."
  derivation Theorem 34j.3: "The heat-kernel cutoff at which the induced Newton
    constant equals the measured one is fixed by G_4 = 6 pi/Lambda^2; with G = 1
    that is Lambda = sqrt(6 pi). At sigma = 9/4 the ceiling gives exactly the
    same number"
  Paper 10, §3: "E = W_2/4 pi" (G = 1); §5.1: "free energy F = W_2/8 pi G; E = 2F"
  derivation Condition 18.1: "This is the one hard wall"

THE SETTING, NATIVE, ALL [E4]. Flat E^4. Round S^3 leaves nested by radius a; the
advance is the radial direction, a space direction. One corrugation field f. The
measure is the positive two-point function between leaves, harmonic by harmonic
(lambda_l = l(l+2), multiplicity (l+1)^2, n = l + 1):
        G_l(a, a') = a_<^l / (2 sigma n a_>^(l+2))
              = exp(-n |ln a - ln a'|) / (2 sigma n a a').
Along the advance each harmonic falls off with rate n per unit ln a.

THE REGULATOR, READ OFF THE CEILING. The ceiling bounds the leaf slope, so the wall
sits on each harmonic's slope on the leaf: lambda_l <= K^2, K = Lambda a, i.e.
n^2 - 1 <= K^2. It is a hard wall, taken as the limit of smooth walls w(.)
whose width is many levels: an exactly sharp cut on a discrete spectrum leaves an
Einstein-Hilbert-sized term even when the cutoff cannot see curvature (P5), which
is an artefact of the level spacing, not geometry.

G, READ OFF THE LADDER. [OS] the measure's action per unit advance becomes energy;
the energy rung is E = W_2/(4 pi G). So 1/(4 pi G) is the W_2 coefficient.

PRE-REGISTERED (each gate reads a computed value):
  P0 [E4] background, with ks_speclib: Vol(S^3) = 2 pi^2; Rayleigh quotients 3, 8,
          15 for l = 1, 2, 3 (U_3 = 8c^3 - 4c); quermassintegrals of S^3(a):
          W0 = 2 pi^2 a^3, W1 = 6 pi^2 a^2, W2 = 6 pi^2 a, W3 = 2 pi^2.
  P1 [E4] G_l solves the radial equation of each harmonic; its harmonic sum is the
          stage propagator 1/(4 pi^2 sigma |x - x'|^2); it is the decaying
          exponential above (positivity along the advance).
  P2 [E4] smooth-wall sums (Euler-Maclaurin, checked by direct summation):
            S_slope = Sum n^3 w((n^2-1)/K^2) = K^4 M3 + K^2 M1 + O(1)
            S_conf  = Sum n^3 w(n^2/K^2)     = K^4 M3 + O(1)
            C_slope = Sum (n^3-n) w((n^2-1)/K^2) = K^4 M3 + O(1)
          with M_j = Int_0^oo x^j w(x^2) dx; hard wall: M3 = 1/4, M1 = 1/2.
  P3 [E4] ceiling on the stack: <|grad f|^2> = C_slope/(4 pi^2 sigma a^4)
          = Lambda^4/(16 pi^2 sigma) for the hard wall -- §34j.1 exactly.
  P4 [E4] action per unit advance: Gamma'(a) = S_slope/(2a) =
          (Lambda^4/16 pi^2) W0 + (Lambda^2/24 pi^2) W2 + O(1/a): even rungs only,
          no W1, no W3 (the parity grading).
  P5 [E4] control: the wall on n (which the leaf curvature does not shift) gives no
          W2 term, so the Einstein-Hilbert rung comes from the leaf's own curvature,
          lambda = n^2 - 1. An exactly sharp cut would instead leave -X^2/4 here.
  P6 [OS] energy rung: Lambda^2/(24 pi^2) = 1/(4 pi G)  =>  G = 6 pi/Lambda^2, one field.
  P7 [E4] ceiling saturated, G = 1: sigma = 9/4.
  P8 [E4] at saturation the W0 coefficient equals sigma, for every wall shape: the
          tension is the corrugation's own zero-point energy.
"""
import os
import sys
import math
import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'libraries'))
import ks_speclib as L                                   # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P0 background
L.set_grid(30)
vol = L.I(np.ones(L.CC.shape))
c = sp.cos(L.chi)
harm = [(1, L.x4), (2, L.x1 * L.x2), (3, 8 * c**3 - 4 * c)]
rq = [L.I(L.grad2(Y)) / L.I(L.ev(Y)**2) for _, Y in harm]
a = sp.symbols('a', positive=True)
kap = 1 / a                                               # all principal curvatures of S^3(a)
W = [sp.binomial(3, k) * kap**k * 2 * sp.pi**2 * a**3 for k in range(4)]
okW = [sp.simplify(W[k] - v) == 0 for k, v in
       enumerate([2 * sp.pi**2 * a**3, 6 * sp.pi**2 * a**2, 6 * sp.pi**2 * a, 2 * sp.pi**2])]
ok0 = abs(vol - 2 * math.pi**2) < 1e-8 and all(abs(r - l * (l + 2)) < 1e-8 for (l, _), r in zip(harm, rq)) \
    and all(okW)
print(f"  [E4] Vol(S^3) = {vol:.10f};  Rayleigh quotients l=1,2,3: {', '.join(f'{r:.8f}' for r in rq)}")
print(f"  [E4] W0..W3 of S^3(a): {', '.join(str(w) for w in W)}")
check("P0 [E4] round-S^3 background (ks_speclib) and its quermassintegrals", ok0)

# ---------------------------------------------------------------- P1 two-point function
r, rp, sig = sp.symbols('r rp sigma', positive=True)
lsym = sp.symbols('l', nonnegative=True, integer=True)
radial = lambda R: sp.simplify(sp.diff(R, r, 2) + 3 / r * sp.diff(R, r) - lsym * (lsym + 2) / r**2 * R)
ok_ode = radial(r**lsym) == 0 and radial(r**(-lsym - 2)) == 0
tv, cv = mp.mpf('0.6'), mp.mpf('0.3')
gen = mp.nsum(lambda l: tv**l * mp.chebyu(int(l), cv), [0, mp.inf])
ok_gen = abs(gen - 1 / (1 - 2 * tv * cv + tv**2)) < mp.mpf('1e-20')
s1, s2, n = sp.symbols('s1 s2 n', positive=True)
Gl_low = sp.exp(s1)**(n - 1) / (2 * sig * n * sp.exp(s2)**(n + 1))          # a = e^s1 < a' = e^s2
ok_exp = sp.simplify(Gl_low - sp.exp(-n * (s2 - s1)) / (2 * sig * n * sp.exp(s1) * sp.exp(s2))) == 0
print(f"  [E4] radial equation solved by a^l and a^-(l+2): {ok_ode};  "
      f"Sum t^l U_l(c) = 1/(1-2tc+t^2): {ok_gen};  exponential form: {ok_exp}")
check("P1 [E4] the leaf-to-leaf two-point function: radial solution, stage propagator, positive decay",
      ok_ode and ok_gen and ok_exp)

# ---------------------------------------------------------------- P2 smooth-wall sums
mp.mp.dps = 30
delta = mp.mpf('0.05')
w = lambda y: mp.erfc((y - 1) / delta) / 2                 # near-hard wall, width ~ delta K/2 levels
M3 = mp.quad(lambda x: x**3 * w(x**2), [0, 0.9, 1, 1.1, 3])
M1 = mp.quad(lambda x: x * w(x**2), [0, 0.9, 1, 1.1, 3])
K = mp.mpf(400)
nmax = int(1.6 * K)
S_slope = mp.fsum(mp.mpf(k)**3 * w((k * k - 1) / K**2) for k in range(1, nmax))
S_conf = mp.fsum(mp.mpf(k)**3 * w((k * k) / K**2) for k in range(1, nmax))
C_slope = mp.fsum((mp.mpf(k)**3 - k) * w((k * k - 1) / K**2) for k in range(1, nmax))
e1 = abs((S_slope - S_conf) - K**2 * M1) / (K**2 * M1)
e2 = abs(S_conf - K**4 * M3) / (K**2)
e3 = abs(C_slope - K**4 * M3) / (K**2)
print(f"  [E4] wall width ~ {mp.nstr(delta * K / 2, 3)} levels; M3 = {mp.nstr(M3, 8)}, M1 = {mp.nstr(M1, 8)}")
print(f"       (S_slope - S_conf)/(K^2 M1) - 1 = {mp.nstr(e1, 3)};  "
      f"(S_conf - K^4 M3)/K^2 = {mp.nstr(e2, 3)};  (C_slope - K^4 M3)/K^2 = {mp.nstr(e3, 3)}")
yv = sp.symbols('y', positive=True)
M3_hard = sp.integrate(sp.Symbol('x')**3, (sp.Symbol('x'), 0, 1))
M1_hard = sp.integrate(sp.Symbol('x'), (sp.Symbol('x'), 0, 1))
check("P2 [E4] smooth-wall sums: K^2 M1 from the slope wall, nothing at K^2 from the conformal wall or the ceiling",
      e1 < 1e-4 and e2 < 1e-4 and e3 < 1e-4 and M3_hard == sp.Rational(1, 4) and M1_hard == sp.Rational(1, 2),
      f"hard wall: M3 = {M3_hard}, M1 = {M1_hard}")

# ---------------------------------------------------------------- P3 ceiling
Lam = sp.symbols('Lambda', positive=True)
Ks = Lam * a
m3, m1 = sp.symbols('M3 M1', positive=True)
ceiling = (Ks**4 * m3) / (4 * sp.pi**2 * sig * a**4)
ok3 = sp.simplify(ceiling.subs(m3, M3_hard) - Lam**4 / (16 * sp.pi**2 * sig)) == 0
print(f"  [E4] <|grad f|^2> = {sp.simplify(ceiling)}  ->  hard wall: {sp.simplify(ceiling.subs(m3, M3_hard))}")
check("P3 [E4] the ceiling on the S^3 stack reproduces §34j.1 exactly", ok3)

# ---------------------------------------------------------------- P4 rungs
Gp = sp.expand((Ks**4 * m3 + Ks**2 * m1) / (2 * a))
c0 = sp.simplify(Gp.coeff(a, 3) / (W[0] / a**3))
c2 = sp.simplify(Gp.coeff(a, 1) / (W[2] / a))
no_odd = Gp.coeff(a, 2) == 0 and Gp.coeff(a, 0) == 0
ok4 = no_odd and sp.simplify(c0.subs(m3, M3_hard) - Lam**4 / (16 * sp.pi**2)) == 0 \
    and sp.simplify(c2.subs(m1, M1_hard) - Lam**2 / (24 * sp.pi**2)) == 0
print(f"  [E4] Gamma'(a) = {Gp}")
print(f"       = ({sp.simplify(c0)}) W0 + ({sp.simplify(c2)}) W2;  W1, W3 coefficients zero: {no_odd}")
check("P4 [E4] action per unit advance: even rungs only, (Lambda^4/16pi^2) W0 + (Lambda^2/24pi^2) W2 at the hard wall",
      ok4)

# ---------------------------------------------------------------- P5 control
X, Mi = sp.symbols('X M', positive=True)
F = Mi**2 * (Mi + 1)**2 / 4                                # Sum_{n<=M} n^3, exact
sX = X**4 / 4 - X**2 / 4 + sp.Rational(1, 30)
ok_sharp = sp.simplify(sp.integrate(sX, (X, Mi, Mi + 1)) - F) == 0
ok5 = e2 < 1e-4 and ok_sharp
print(f"  [E4] conformal wall, smooth limit: no K^2 term (see P2).  Exactly sharp cut: the per-level mean of")
print(f"       Sum_(n<=X) n^3 is X^4/4 - X^2/4 + 1/30 (verified: {ok_sharp}) -- a K^2 term with no curvature behind it")
check("P5 [E4] no Einstein-Hilbert rung without the leaf's curvature (smooth-limit wall); the exact sharp cut fails this",
      ok5)

# ---------------------------------------------------------------- P6 G
Gs = sp.symbols('G', positive=True)
G_val = sp.solve(sp.Eq(c2.subs(m1, M1_hard), 1 / (4 * sp.pi * Gs)), Gs)[0]
ok6 = sp.simplify(G_val - 6 * sp.pi / Lam**2) == 0
print(f"  [OS] W2 coefficient = 1/(4 pi G):  G = {G_val}")
check("P6 [OS] one field, hard slope wall, energy rung: G = 6 pi/Lambda^2", ok6)

# ---------------------------------------------------------------- P7 sigma
L4 = sp.solve(sp.Eq(G_val.subs(Lam, sp.Symbol('Lsq', positive=True)**sp.Rational(1, 2)), 1),
              sp.Symbol('Lsq', positive=True))[0]**2
sigma_val = sp.solve(sp.Eq(sp.simplify(ceiling.subs(m3, M3_hard)).subs(Lam**4, L4), 1), sig)[0]
ok7 = sigma_val == sp.Rational(9, 4)
print(f"  [E4] ceiling saturated with G = 1:  sigma = {sigma_val}")
check("P7 [E4] sigma = 9/4", ok7)

# ---------------------------------------------------------------- P8 tension = zero-point energy
sig_sat = sp.solve(sp.Eq(ceiling, 1), sig)[0]
ok8 = sp.simplify(c0 - sig_sat) == 0
print(f"  [E4] saturation sigma = {sig_sat};  W0 coefficient = {sp.simplify(c0)};  equal for every wall shape: {ok8}")
check("P8 [E4] at saturation the cosmological rung's coefficient equals the tension", ok8)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. On the S^3 stack, with one corrugation field, the hard wall on the leaf
slope (Condition 18.1), and G read off the energy rung of the ladder:
    the ceiling is Lambda^4/(16 pi^2 sigma)            (§34j.1, natively),
    the action per unit advance is (Lambda^4/16pi^2) W0 + (Lambda^2/24pi^2) W2,
    so G = 6 pi/Lambda^2 and sigma = 9/4.
The Einstein-Hilbert rung comes from the leaf's own curvature (lambda = n^2 - 1):
a wall the curvature does not shift gives none. The odd rungs are absent, as the
parity grading requires. At saturation the cosmological rung equals sigma.

test_205's N = 2 is not needed: with one field the native regulator gives the
value it reached. test_257 D1's "9" used a proper-time G and is superseded here.
""")
sys.exit(1 if FAILURES else 0)
