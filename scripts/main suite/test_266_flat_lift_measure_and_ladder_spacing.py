#!/usr/bin/env python3
"""
test_266 -- THE MEASURE THAT MAKES THE LIFT FLAT, AND THE 122 ORDERS AS A LADDER SPACING

THE QUESTION. Jay (5 October), verbatim: "see what perturbations leave in the round stack and
if we can match a measure function or something, i suspect there is one". test_263 P3 found
the flat target, verbatim: "A LIFT WITH NO BUILT-IN SCALE IS FLAT. A dimension-zero
(logarithmic) field on E^4 restricted to a leaf carries ln a only in its l = 0 part, and
-ln|x - y| on S^3 has zonal coefficients 1/(l(l+2)). So P(n) = 2 pi^2/(n(n^2 - 1)) and
Delta^2(n) = n^2/(n^2 - 1): flat". This test asks which stage operator has that field as its
measure. And Jay's quick idea, verbatim: "the principle of the 120 orders of magnitude being a
measure of the e4 space itself, and not the leaf itself. so the leaf may only posses a small
amount of the expected energy because its smaller than the bulk, and maybe we can work out
just how much because of that?"

THE SETTING, [E4]. Flat E^4 = e^(2u)(du^2 + gamma) with u = ln r: the stack is the cylinder
R x S^3 in its conformal frame (test_262 P1). The lift zeta = delta ln a is a shift of u, and
the leaf r = a e^zeta has induced metric a^2 e^(2 zeta)(gamma + dzeta^2) (test_262 P4): to first
order the lift is a conformal factor of the leaf. Per-mode variance P(n),
Delta^2 = n^3 P(n)/(2 pi^2) (test_263).

PRE-REGISTERED:
  C1 [E4] ON THE STACK r^4 Lap^2 = (-d_u^2 + l^2)(-d_u^2 + (l+2)^2) on level l (checked in
          Cartesian coordinates at l = 2, 3), and d^4x = r^4 du dOmega, so Int zeta Lap^2 zeta d^4x
          has no factor of a: a dimension-zero lift governed by Lap^2 is the same on every leaf.
          The stage field's own operator is the second-order r^3 Lap r^-1 = d_u^2 - n^2
          (test_262 P1).
  C2 [E4] ONE LEAF. Int dk/2pi 1/((k^2 + l^2)(k^2 + (l+2)^2)) = 1/(4 n lambda), against
          Int dk/2pi 1/(k^2 + n^2) = 1/(2n). Lap^2 gives P proportional to 1/(n lambda), which is
          test_263 P3's flat spectrum with n^2/(n^2 - 1) included; Lap gives 1/n, test_263 P2's
          n_s = 3.
  C3 [E4] POSITION SPACE. Funk-Hecke on the leaf: 1/|x - y|^2 has coefficients 2 pi^2/n and
          -ln|x - y| has 2 pi^2/(n lambda). These are the leaf restrictions of E^4's Green
          functions of -Lap (1/(4 pi^2 r^2), unit flux) and Lap^2 (-ln r/(8 pi^2), since
          Lap ln r = 2/r^2), and they equal C2's 1/(2n) and 1/(4 n lambda) exactly.
  C4 [E4] MEMORY AND AMPLITUDE. The Lap^2 Green function on the stack is
          [e^(-l|u|)/(2l) - e^(-(l+2)|u|)/(2(l+2))]/(4(l+1)): between leaves it decays as (a'/a)^l,
          one power slower than the stage's (a'/a)^(l+1), so neither freezes. With action
          (b/2) Int zeta Lap^2 zeta, Delta^2 -> 1/(8 pi^2 b) on every leaf, so
          A_s = 2.1e-9 needs b ~ 6.0e6.
  C5 [E4] THE TILT IS A SCALING DIMENSION. The chord power -|x - y|^eps/eps has Funk-Hecke
          coefficients proportional to Gamma(l - eps/2)/Gamma(l + 3 + eps/2) (checked by
          projection), so n_s - 1 = -eps at the pivot: Planck's 0.965 is a lift of scaling
          dimension -0.0175.
  D1 [E4] THE 122 ORDERS AS A LADDER SPACING. sigma W0 / (W2/4 pi G) = (Lambda a)^2/2. The
          energy rung's density (W2/4 pi G)/W0 = 3/(4 pi G a^2), twice 3/(8 pi G a^2), which
          the [M] reading calls a closed universe's curvature term.
  D2 [E4] SIZE DILUTES. W_k/W0 goes as a^-k, so the rungs read as w = -1, -2/3, -1/3, 0. Only
          the tension rung is w = -1: a share of a w = -1 energy set by the leaf's size cannot
          stay w = -1.
  D3 [M]  NUMBERS. Planck 2018 + BAO gives |Omega_k| < 0.0045 (95%), so today's leaf radius is
          at least ~1.3e62 l_p. There the ladder ratio is at least ~1.5e125, against the
          observed sigma/rho_Lambda ~ 2.0e123: the energy rung holds at most ~1/76 of
          rho_Lambda. The ratio would match at a* ~ 1.5e61 l_p ~ 1.7 c/H0; a fixed a* is the
          coincidence problem again.

KNOWN PHYSICS. Lap^2 is the flat-space Paneitz operator, the critical conformal operator in
four dimensions, and on the leaf it restricts to the critical operator with eigenvalues
l(l+1)(l+2) (Beckner 1993). The trace anomaly induces it for a conformal factor, with the
Euler (a-anomaly) coefficient in front (Riegert 1984; Antoniadis and Mottola 1992).
Antoniadis, Mazur and Mottola (PRL 79, 14, 1997) used this for a conformally invariant CMB and
found n_s > 1 from the anomaly. That is blue, against Planck's 0.965, so C5's sign is the test
for any mechanism. Whether KS's lift carries a Lap^2 measure, and with what coefficient, is
open. D is the holographic-dark-energy coincidence (Cohen, Kaplan and Nelson 1999), here with
the leaf radius as the cutoff.
"""
import math
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


mp.mp.dps = 20

# ---------------------------------------------------------------- C1 the fourth-order operator on the stack
x = sp.symbols('x1:5', real=True)
q = sp.symbols('q')
r2 = sum(xi**2 for xi in x)
lap = lambda f: sum(sp.diff(f, xi, 2) for xi in x)
pt = {x[0]: 1, x[1]: 2, x[2]: 3, x[3]: 4}
okC1 = True
for l, H in [(2, x[0] * x[1]), (3, x[0] * x[1] * x[2])]:
    f = r2**(q / 2) * H                                                 # r^p Y_l with p = q + l
    ratio = sp.simplify((lap(lap(f)) * r2**2 / f).subs(pt))
    p = q + l
    res = sp.expand(ratio - (p**2 - l**2) * (p**2 - (l + 2)**2))
    print(f"  [E4] l = {l}: r^4 Lap^2 (r^p Y) / (r^p Y) - (p^2 - l^2)(p^2 - (l+2)^2) = {res}")
    okC1 &= res == 0
check("C1 [E4] on the stack r^4 Lap^2 = (-d_u^2 + l^2)(-d_u^2 + (l+2)^2): no factor of a", okC1,
      "d^4x = r^4 du dOmega")

# ---------------------------------------------------------------- C2 one leaf
okC2 = True
print("   l    2n * Int 1/(k^2+n^2)    4 n lambda * Int 1/((k^2+l^2)(k^2+(l+2)^2))")
for l in (1, 2, 3, 10, 50):
    n, lam = l + 1, l * (l + 2)
    gs = mp.quad(lambda k: 1 / (k**2 + n**2), [-mp.inf, 0, mp.inf]) / (2 * mp.pi)
    gp = mp.quad(lambda k: 1 / ((k**2 + l**2) * (k**2 + (l + 2)**2)), [-mp.inf, 0, mp.inf]) / (2 * mp.pi)
    print(f"   {l:2d}    {float(gs * 2 * n):.12f}            {float(gp * 4 * n * lam):.12f}")
    okC2 &= abs(gs * 2 * n - 1) < 1e-12 and abs(gp * 4 * n * lam - 1) < 1e-12
nn = sp.symbols('n', positive=True)
D_paneitz = sp.simplify(nn**3 / (2 * sp.pi**2) * 1 / (4 * nn * (nn**2 - 1)))
D_stage = sp.simplify(nn**3 / (2 * sp.pi**2) * 1 / (2 * nn))
tilt = lambda D: sp.limit(nn * sp.diff(sp.log(D), nn), nn, sp.oo)
okC2 &= tilt(D_paneitz) == 0 and tilt(D_stage) == 2
okC2 &= sp.simplify(D_paneitz / (nn**2 / (nn**2 - 1)) - 1 / (8 * sp.pi**2)) == 0
print(f"  [E4] Delta^2 from Lap^2: {D_paneitz}  (n_s - 1 -> {tilt(D_paneitz)});  from Lap: {D_stage}"
      f"  (n_s - 1 = {tilt(D_stage)})")
check("C2 [E4] one leaf: Lap^2 gives 1/(4 n lambda), test_263 P3's flat spectrum; Lap gives 1/(2n), n_s = 3", okC2)

# ---------------------------------------------------------------- C3 position space
def coef(K, l):                                                          # Funk-Hecke coefficient on the unit S^3
    n = l + 1
    return 4 * mp.pi / n * mp.quad(lambda t: K(t) * mp.sin(n * t) * mp.sin(t), mp.linspace(0, mp.pi, 2 * n + 2))


inv2 = lambda t: 1 / (2 * mp.sin(t / 2))**2
logk = lambda t: -mp.log(2 * mp.sin(t / 2))
okC3 = True
print("   l    [1/|x-y|^2] / (2 pi^2/n)    [-ln|x-y|] / (2 pi^2/(n lambda))")
for l in (1, 2, 3, 7, 15):
    n, lam = l + 1, l * (l + 2)
    c1, c2 = coef(inv2, l) / (2 * mp.pi**2 / n), coef(logk, l) / (2 * mp.pi**2 / (n * lam))
    print(f"   {l:2d}    {float(c1):.12f}             {float(c2):.12f}")
    okC3 &= abs(c1 - 1) < 1e-10 and abs(c2 - 1) < 1e-10
rr = sp.sqrt(r2)
lap_log = sp.simplify(lap(sp.log(rr)) - 2 / r2)
rad = sp.symbols('r', positive=True)
flux = sp.simplify(-sp.diff(1 / (4 * sp.pi**2 * rad**2), rad) * rad**3 * 2 * sp.pi**2)
okC3 &= lap_log == 0 and flux == 1 and sp.simplify(lap(1 / r2)) == 0
okC3 &= sp.simplify((2 * sp.pi**2 / nn) / (4 * sp.pi**2) - 1 / (2 * nn)) == 0
okC3 &= sp.simplify((2 * sp.pi**2 / (nn * (nn**2 - 1))) / (8 * sp.pi**2) - 1 / (4 * nn * (nn**2 - 1))) == 0
print(f"  [E4] Lap ln r - 2/r^2 = {lap_log};  flux of 1/(4 pi^2 r^2) = {flux}")
check("C3 [E4] the leaf restrictions of E^4's Green functions of Lap and Lap^2 are C2's, exactly", okC3)

# ---------------------------------------------------------------- C4 memory and amplitude
u = sp.symbols('u', positive=True)
okC4 = True
for l in (1, 2, 3, 7):
    A, B = l, l + 2
    Gu = (sp.exp(-A * u) / (2 * A) - sp.exp(-B * u) / (2 * B)) / (B**2 - A**2)
    ode = sp.simplify(sp.diff(Gu, u, 4) - (A**2 + B**2) * sp.diff(Gu, u, 2) + A**2 * B**2 * Gu)
    d1, d3 = sp.diff(Gu, u).subs(u, 0), sp.diff(Gu, u, 3).subs(u, 0)
    okC4 &= ode == 0 and sp.simplify(d1) == 0 and sp.simplify(2 * d3 - 1) == 0
    okC4 &= sp.simplify(Gu.subs(u, 0) - sp.Rational(1, 4 * (l + 1) * l * (l + 2))) == 0
    rate = sp.limit(-sp.diff(sp.log(Gu), u), u, sp.oo)
    okC4 &= rate == l
A_s = 2.1e-9
b_need = 1 / (8 * math.pi**2 * A_s)
okC4 &= 5.5e6 < b_need < 6.5e6
kept = [(l, (0.1)**l * (l + 2) / 2, (0.1)**(l + 1)) for l in (2, 3)]
print("  [E4] Lap^2 Green function on the stack: even, third-derivative jump 1, G(0) = 1/(4 n lambda),"
      " decay rate l per unit ln a")
print("  [E4] correlation kept across a factor 10 in radius: "
      + ";  ".join(f"l={l} Lap^2 {k1:.1e} vs Lap {k2:.0e}" for l, k1, k2 in kept))
print(f"  [E4] amplitude 1/(8 pi^2 b) is the same on every leaf; A_s = 2.1e-9 needs b = {b_need:.2e}")
check("C4 [E4] the Lap^2 lift decays between leaves as (a'/a)^l and keeps one amplitude on every leaf", okC4)

# ---------------------------------------------------------------- C5 the tilt as a scaling dimension
eps = mp.mpf('0.035')
al = -eps / 2
FH = lambda l: (2**(3 - 2 * al) * mp.pi**1.5 * mp.gamma(1.5 - al) * mp.gamma(l + al)
                / (mp.gamma(al) * mp.gamma(l + 3 - al)))
pw = lambda t: (2 * mp.sin(t / 2))**eps
okC5 = True
for l in (1, 2, 5):
    rto = coef(pw, l) / FH(l)
    okC5 &= abs(rto - 1) < 1e-10 and FH(l) < 0                          # so -|x-y|^eps/eps is positive
Dt = lambda l: (l + 1)**3 * mp.gamma(l + al) / mp.gamma(l + 3 - al)
L0 = 5000
ns1 = (mp.log(Dt(L0 + 50)) - mp.log(Dt(L0 - 50))) / (mp.log(L0 + 51) - mp.log(L0 - 49))
okC5 &= abs(ns1 + eps) < 1e-5
print(f"  [E4] chord power |x-y|^0.035: Funk-Hecke confirmed at l = 1, 2, 5;  n_s - 1 at l = 5000: {float(ns1):+.6f}")
check("C5 [E4] a tilt -eps is the chord power -|x-y|^eps/eps: 0.965 is scaling dimension -0.0175", okC5)

# ---------------------------------------------------------------- D1 the 122 orders as a ladder spacing
La, a, Gs = sp.symbols('Lambda a G', positive=True)
sigma_s = La**4 / (16 * sp.pi**2)
G_s = 6 * sp.pi / La**2
W = [2 * sp.pi**2 * a**3, 6 * sp.pi**2 * a**2, 6 * sp.pi**2 * a, 2 * sp.pi**2]
ratio = sp.simplify(sigma_s * W[0] / (W[2] / (4 * sp.pi * G_s)))
rho2 = sp.simplify((W[2] / (4 * sp.pi * Gs)) / W[0])
okD1 = sp.simplify(ratio - (La * a)**2 / 2) == 0 and sp.simplify(rho2 / (3 / (8 * sp.pi * Gs * a**2)) - 2) == 0
print(f"  [E4] sigma W0 / (W2 / 4 pi G) = {ratio};  energy-rung density = {rho2} = 2 x 3/(8 pi G a^2)")
check("D1 [E4] the tension and energy rungs differ by (Lambda a)^2/2; the energy rung's density is twice the curvature term",
      okD1)

# ---------------------------------------------------------------- D2 size dilutes
wk = [sp.simplify(-1 - sp.diff(sp.log(Wk / W[0]), a) * a / 3) for Wk in W]
okD2 = wk == [-1, sp.Rational(-2, 3), sp.Rational(-1, 3), 0]
print(f"  [E4] rung densities W_k/W0 ~ a^-k read as w = {', '.join(str(v) for v in wk)}")
check("D2 [E4] only the tension rung is w = -1; any share set by the leaf's size dilutes", okD2)

# ---------------------------------------------------------------- D3 numbers
lp, tp, Mpc, cl = 1.616255e-35, 5.391247e-44, 3.0857e22, 2.99792458e8
H0 = 67.4e3 / Mpc
OmL, Omk = 0.685, 0.0045
a0 = (cl / H0) / math.sqrt(Omk) / lp
rho_L = OmL * 3 * (H0 * tp)**2 / (8 * math.pi)
lad = 6 * math.pi * a0**2 / 2
obs = 2.25 / rho_L
a_star = math.sqrt(obs / (3 * math.pi))
okD3 = 1e62 < a0 < 2e62 and 1e125 < lad < 3e125 and 1.5e123 < obs < 2.5e123 and 50 < lad / obs < 120
okD3 &= 1.4 < a_star * lp / (cl / H0) < 2.0
print(f"  [M]  today's leaf radius >= {a0:.2e} l_p;  ladder ratio >= {lad:.2e};  observed sigma/rho_Lambda = {obs:.2e}")
print(f"  [M]  the energy rung holds at most 1/{lad / obs:.0f} of rho_Lambda;  the ratio would match at"
      f" a* = {a_star:.2e} l_p = {a_star * lp / (cl / H0):.2f} c/H0")
check("D3 [M] the 122 orders is the ladder spacing at today's radius; what it leaves on the leaf is the curvature term",
      okD3, "not the dark energy")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. The measure that makes the lift flat is the stage's fourth-order operator, Lap^2. On
the stack it is (-d_u^2 + l^2)(-d_u^2 + (l+2)^2) with no factor of a, so its lift has one
amplitude on every leaf, and on the leaf it gives 1/(4 n lambda) -- test_263 P3's log field
exactly. The stage field's own second-order Lap gives 1/(2n) and n_s = 3. Lap^2 is the flat
Paneitz operator, the one the trace anomaly induces for a conformal factor, with the Euler
coefficient in front. A tilt -eps is a scaling dimension -eps/2 for the lift, and the known
anomaly calculation (AMM 1997) has the opposite sign. The amplitude needs b ~ 6e6. The 122
orders is the ladder's own spacing, (Lambda a)^2/2, at today's radius; what that leaves on the
leaf dilutes as a^-2, which is the curvature term, at most 1/76 of the dark energy.
""")
import sys                                                               # noqa: E402
sys.exit(1 if FAILURES else 0)
