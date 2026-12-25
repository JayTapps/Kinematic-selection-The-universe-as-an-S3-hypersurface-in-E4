#!/usr/bin/env python3
r"""test_716 -- filed from F1_P7's f1_checks, whose result numbers it uses.


f1_checks -- THE LIFE OF A BLACK HOLE ON ONE LEAF: ONE NUMBER, ITS CHANNELS, WHICH OF THEM TURNS OVER, AND THE LOGARITHM

For draft F1_P7. Units hbar = c = k_B = 1, G Lambda^2 = 6 pi. The checks were written before this script's first run; the
values in P3 to P5 were known from tests 654 and 707, and those in P7 and P11 from a scratch calculation.

  P1 [exact] One number. With x = kappa/Lambda = M_end/M, kappa = 1/4GM: S = 4 pi G M^2 = 1/24x^2, M/T = 1/12x^2 = 2S,
     T = x Lambda/2pi, (r_h Lambda)^2 = 1/4x^2 = 6S. So M = T at x = 1/2sqrt3, S = 1 nat at x = 1/2sqrt6 where l(l+1) = 6S
     gives the quadrupole, and x = 1 is the end with S = 1/24, M/T = 1/12.
  P2 [exact] The leaf at rest: rho = 2M + Z^2/8M. Its area A(Z) is stationary only at Z = 0, A'' = 4 pi, curvature 1/4M.
  P3 [numeric, test_654's greybody code] M^2 P and beta of each kind (corrugon s = 0, photon, stretch quantum s = 2, one
     two-component neutrino); photon and graviton powers equal Page's 3.3638e-5 and 3.836e-6 (Page 2013) to 0.1%.
  P4 [numeric] The totals: beta 1.7305, M_Page 0.7961 M0, t_Page 0.4955 tau, M^2P 1.119e-4, lifetime 0.335 of GR's; with one
     and three massless flavours beta 1.6918 and 1.6676, lifetime ratios 0.616 and 0.792; GR 1.4847, 0.7730, 0.5381.
  P5 [numeric] The shares of the entropy, cold hole: corrugon 0.713, light 0.261, stretch quantum 0.027. GR: light 0.907.
  P6 [exact + exhaustive] Part of the radiation. A kind with share f of the entropy, collected from the start until the hole's
     entropy is S: over EVERY set of time intervals a cut may enclose (Hollowood et al. 2021: each end at horizon entropy s
     costs s), the least entropy is min{f b (S0 - S), S + (1 - f) b (S0 - S)}, b = beta. All 4096 sets of 12 steps, for 9
     values of f, 3 of beta and 4 of S. For f <= 1/2 the first is least at every S; for f > 1/2 they cross at
     S/S0 = q/(1 + q), q = (2f - 1) b.
  P7 [numeric] The turnovers. Leaf: the corrugon at 0.651 M0 (0.724 tau); corrugon and stretch quantum together at 0.673 M0;
     light never, and at the end it holds 0.451 S0. GR: light at 0.740 M0 (0.595 tau), and ends at 0.138 S0. Light's share is
     below 1/2 on the leaf with 0, 1 and 3 massless flavours.
  P8 [numeric] The same rule from Page's average entropy: one random pure state of 28 qubits split in the shares of P5
     (7 light, 1 stretch, 20 corrugon): the light is 7 ln 2 to 1e-3, its largest value; so is the corrugon's entropy 8 ln 2,
     12 ln 2 below its largest. A direct random state of 14 qubits agrees with Page's formula to 1%.
  P9 [exact] The heat kernel's third coefficient for a conformal scalar, read from three exact spectra (S^4, S^2 x S^2,
     S^3 x S^1): (Riem^2 - Ric^2)/180, with no R^2 term.
  P10 [exact] On Schwarzschild's curvature, by explicit traces: symmetric tensors minus two vectors 212/180 Riem^2 (graviton),
     vector minus two scalars -13/180 (light), scalar 1/180, two-component neutrino +7/720. Int Riem^2 = 64 pi^2.
     Coefficients of ln(A/4G) at fixed mass (Sen 2012): graviton 106/45, corrugon 1/90, light -13/90, neutrino 7/360.
     Leaf: gravity 71/30, with light 20/9. GR: 106/45 and 199/90.
  P11 [numeric] A hole of one solar mass: x = 6.3e-40, S = 1.05e77, lifetime 3.9e66 years (GR 1.16e67), logarithm 394 nats.
     At 1e24 g, T = 0.011 eV; a hole of three solar masses gives out all but 1e-19 of its entropy above 1e24 g.
  P12 [numeric] The loss of spin at small a: d ln(a/M)/d ln M = g/f - 2 with the rates f, g of each kind (Page 1976b; spin 0: Taylor, Chambers
     and Hiscock 1998). The number of spin-0 fields that would hold the spin is 32 with light, gravitons and three neutrinos (their published
     count, which tests the inputs), and 9 with light and gravitons alone. The leaf has one: g/f - 2 = 4.0 > 0. (Second pass.)

  C1 [control] If a cut cost nothing at the horizon, the corrugon's entropy would turn over at once: the horizon's own
     entropy is what delays it. (Re-posed: first written for the light. That was wrong, since with f < 1/2 no cut helps, free or not.)
  C2 [control] Without the corrugon (GR's kinds) light's share is above 1/2 and light turns over; one massless flavour stops it.
  C3 [control] A field with R^2 coupling off its conformal value fails P9's fit (xi = 0 on S^4 gives 29/90, not -1/90).

Run: python3 -I f1_checks.py   (needs test_654_the_page_turnover.py beside it; about a minute)
"""
import importlib.util
import itertools
import math
import os
import sys

import mpmath as mp
import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("t654", os.path.join(here, "test_654_the_page_turnover.py"))
t654 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t654)
near = lambda a, b, tol: abs(a / b - 1) < tol

# ------------------------------------------------------------------ P1
G, L, x = sp.symbols("G Lambda x", positive=True)
wall = {G: 6 * sp.pi / L**2}
M = 1 / (4 * G * L * x)
S = (4 * sp.pi * G * M**2).subs(wall)
T = L * x / (2 * sp.pi)
MT = (M / T).subs(wall)
rL2 = ((2 * G * M * L) ** 2).subs(wall)
sols = [sp.solve(sp.Eq(MT, 1), x)[0], sp.solve(sp.Eq(S, 1), x)[0], sp.solve(sp.Eq(rL2, 6), x)[0]]
check("P1 one number x = kappa/Lambda",
      sp.simplify(S - 1 / (24 * x**2)) == 0 and sp.simplify(MT - 2 * S) == 0 and sp.simplify(rL2 - 6 * S) == 0
      and sp.simplify(T - 1 / (8 * sp.pi * G * M)) == 0
      and sp.simplify(sols[0] - 1 / (2 * sp.sqrt(3))) == 0 and sp.simplify(sols[1] - 1 / (2 * sp.sqrt(6))) == 0
      and sp.simplify(sols[2] - sols[1]) == 0 and S.subs(x, 1) == sp.Rational(1, 24) and MT.subs(x, 1) == sp.Rational(1, 12),
      f"M = T at x = {float(sols[0]):.4f}, one nat and the quadrupole at x = {float(sols[1]):.4f}, end at x = 1")

# ------------------------------------------------------------------ P2
Z, m = sp.symbols("Z m", real=True, positive=True)
Zr = sp.symbols("Z_r", real=True)
rho = 2 * m + Zr**2 / (8 * m)
A = 4 * sp.pi * rho**2
r = sp.symbols("r", positive=True)
flamm = sp.simplify(sp.diff(2 * sp.sqrt(2 * m * (r - 2 * m)), r) ** 2 - (1 / (1 - 2 * m / r) - 1))
check("P2 the leaf at rest is one paraboloid with one minimal sphere",
      sp.solve(sp.diff(A, Zr), Zr) == [0] and sp.diff(A, Zr, 2).subs(Zr, 0) == 4 * sp.pi
      and sp.diff(rho, Zr, 2) == 1 / (4 * m) and flamm == 0, "A'' = 4 pi, vertex curvature 1/4M")

# ------------------------------------------------------------------ P3-P5
TH = t654.T_H
ch = {k: t654.spectrum(v) for k, v in (("corrugon", 0), ("light", 1), ("stretch", 2), ("nu", 0.5))}
beta1 = {k: s * TH / p for k, (p, s) in ch.items()}
check("P3 each kind of quantum; Page's powers",
      near(ch["light"][0], 3.3638e-5, 1e-3) and near(ch["stretch"][0], 3.836e-6, 1e-3)
      and near(ch["corrugon"][0], 7.44e-5, 2e-3) and near(beta1["corrugon"], 1.854, 1e-3) and near(beta1["light"], 1.5003, 1e-3)
      and near(beta1["stretch"], 1.348, 1e-3) and near(beta1["nu"], 1.6390, 1e-3),
      "; ".join(f"{k} {p:.4e}, beta {beta1[k]:.4f}" for k, (p, s) in ch.items()))


def mix(kinds):
    P = sum(n * ch[k][0] for k, n in kinds.items())
    Sd = sum(n * ch[k][1] for k, n in kinds.items())
    b = Sd * TH / P
    return dict(P=P, beta=b, M=math.sqrt(b / (1 + b)), t=1 - (b / (1 + b)) ** 1.5,
                p={k: n * ch[k][0] / P for k, n in kinds.items()}, f={k: n * ch[k][1] / Sd for k, n in kinds.items()})


leaf = {n: mix({"corrugon": 1, "light": 1, "stretch": 1, **({"nu": 2 * n} if n else {})}) for n in (0, 1, 3)}
gr = {n: mix({"light": 1, "stretch": 1, **({"nu": 2 * n} if n else {})}) for n in (0, 1, 3)}
l0, g0 = leaf[0], gr[0]
life = {n: gr[n]["P"] / leaf[n]["P"] for n in (0, 1, 3)}
check("P4 the whole radiation", near(l0["beta"], 1.7305, 3e-4) and near(l0["M"], 0.7961, 3e-4) and near(l0["t"], 0.4955, 5e-4)
      and near(l0["P"], 1.119e-4, 1e-3) and near(life[0], 0.335, 2e-3) and near(life[1], 0.616, 2e-3) and near(life[3], 0.792, 2e-3)
      and near(leaf[1]["beta"], 1.6918, 3e-4) and near(leaf[3]["beta"], 1.6676, 3e-4)
      and near(g0["beta"], 1.4847, 3e-4) and near(g0["M"], 0.7730, 3e-4) and near(g0["t"], 0.5381, 5e-4),
      f"leaf beta {l0['beta']:.4f}, M {l0['M']:.4f}, t {l0['t']:.4f}, M^2P {l0['P']:.4e}; life/GR " +
      ", ".join(f"{life[n]:.4f} ({n} flavours)" for n in life))
for n in (0, 1, 3):
    for nm, d in (("leaf", leaf[n]), ("GR", gr[n])):
        print(f"     {nm}, {n} massless flavours: power " + ", ".join(f"{k} {v:.4f}" for k, v in d["p"].items()) +
              " | entropy " + ", ".join(f"{k} {v:.4f}" for k, v in d["f"].items()) + f" | beta {d['beta']:.4f} M {d['M']:.4f}")
check("P5 shares of the entropy", near(l0["f"]["corrugon"], 0.713, 2e-3) and near(l0["f"]["light"], 0.261, 2e-3)
      and near(l0["f"]["stretch"], 0.0267, 5e-3) and near(g0["f"]["light"], 0.907, 1e-3),
      ", ".join(f"{k} {v:.4f}" for k, v in l0["f"].items()) + f"; GR light {g0['f']['light']:.4f}")

# ------------------------------------------------------------------ P6
def least(f, b, Se, N=12, horizon=True):
    """Exhaustive least entropy over all unions of the N steps between horizon entropies 1 and Se."""
    s = np.linspace(1.0, Se, N + 1)
    d = (1 - Se) / N
    best = 1e9
    for mask in itertools.product((0, 1), repeat=N):
        cost = b * d * sum((1 - f) if e else f for e in mask)
        if horizon:
            prev = 1 if mask[0] else 0            # a cut that starts with the hole costs nothing there
            for j in range(1, N):
                if mask[j] != prev:
                    cost += s[j]
                    prev = mask[j]
            if prev:
                cost += Se
        best = min(best, cost)
    return best


def rule(f, b, Se):
    return min(f * b * (1 - Se), Se + (1 - f) * b * (1 - Se))


worst = max(abs(least(f, b, Se) - rule(f, b, Se)) for f in (0.0, .1, .2607, .4, .5, .6, .7126, .907, 1.0)
            for b in (1.05, 1.7305, 1.95) for Se in (0.0, .2, .5, .85))
f, b, s_ = sp.symbols("f b s", positive=True)
cross = sp.solve(sp.Eq(f * b * (1 - s_), s_ + (1 - f) * b * (1 - s_)), s_)[0]
q = (2 * f - 1) * b
gap = sp.expand((s_ + (1 - f) * b * (1 - s_)) - f * b * (1 - s_) - (s_ - q * (1 - s_)))
check("P6 the rule for part of the radiation, against every set of intervals",
      worst < 1e-12 and sp.simplify(cross - q / (1 + q)) == 0 and gap == 0,
      f"largest difference over 108 cases x 4096 cuts: {worst:.1e}; crossing at S/S0 = q/(1+q), q = (2f-1) beta")

# ------------------------------------------------------------------ P7
def turn(fr, be):
    qq = (2 * fr - 1) * be
    return None if qq <= 0 else (math.sqrt(qq / (1 + qq)), 1 - (qq / (1 + qq)) ** 1.5)


fc, fl, fs = (l0["f"][k] for k in ("corrugon", "light", "stretch"))
c, cs, gl = turn(fc, l0["beta"]), turn(fc + fs, l0["beta"]), turn(g0["f"]["light"], g0["beta"])
endl, endg, endc = fl * l0["beta"], (1 - g0["f"]["light"]) * g0["beta"], (1 - fc) * l0["beta"]
check("P7 which part turns over",
      near(c[0], .651, 2e-3) and near(c[1], .724, 2e-3) and near(cs[0], .673, 2e-3) and turn(fl, l0["beta"]) is None
      and near(gl[0], .740, 2e-3) and near(gl[1], .595, 2e-3) and near(endl, .451, 3e-3) and near(endg, .138, 5e-3)
      and all(leaf[n]["f"]["light"] < .5 for n in leaf),
      f"leaf: corrugon {c[0]:.4f} M0, {c[1]:.4f} tau, ends at {endc:.4f} S0; both gravity kinds {cs[0]:.4f} M0, {cs[1]:.4f} tau; "
      f"light never, ends at {endl:.4f} S0; GR light {gl[0]:.4f} M0, {gl[1]:.4f} tau, ends at {endg:.4f} S0; leaf light shares "
      + ", ".join(f"{leaf[n]['f']['light']:.4f}" for n in leaf))

# ------------------------------------------------------------------ P8
def page_average(a, tot):
    mm, nn = 2 ** min(a, tot - a), 2 ** max(a, tot - a)
    return float(mp.digamma(mp.mpf(mm) * nn + 1) - mp.digamma(nn + 1) - mp.mpf(mm - 1) / (2 * nn))


rng = np.random.default_rng(24)
psi = rng.normal(size=2**14) + 1j * rng.normal(size=2**14)
psi /= np.linalg.norm(psi)
sim = {}
for a in (4, 10):
    sv = np.linalg.svd(psi.reshape(2**a, -1), compute_uv=False) ** 2
    sv = sv[sv > 1e-300]
    sim[a] = float(-(sv * np.log(sv)).sum())
ln2 = math.log(2)
check("P8 Page's average entropy gives the same rule",
      abs(page_average(7, 28) - 7 * ln2) < 1e-3 and abs(page_average(20, 28) - 8 * ln2) < 1e-3
      and all(near(sim[a], page_average(a, 14), .01) for a in sim),
      f"light {page_average(7, 28)/ln2:.4f} of 7 bits, corrugon {page_average(20, 28)/ln2:.4f} of 20 bits; direct state "
      + ", ".join(f"{a}/14: {sim[a]:.4f} vs {page_average(a, 14):.4f}" for a in sim))

# ------------------------------------------------------------------ P9
t = sp.symbols("t", positive=True)
hz = lambda n: sp.nsimplify(-sp.bernoulli(n + 1, sp.Rational(1, 2)) / (n + 1))   # zeta(-n, 1/2)
# S^2: sum (2l+1) e^{-t(l+1/2)^2} = 1/t + 2 zeta(-1,1/2) - 2 zeta(-3,1/2) t + ...
s2 = 1 / t + 2 * hz(1) - 2 * hz(3) * t
s2c = sp.series(sp.exp(t * (sp.Rational(1, 4) - sp.Rational(1, 3))) * s2, t, 0, 2).removeO()   # shift R/6 = 2/3, half each
b_s2s2 = sp.expand(s2c**2).coeff(t, 0)
# S^4: degeneracy m(m^2-1/4)/3, eigenvalue m^2 - 1/4 + (xi R - 2), m = l + 3/2; R = 12
def b_s4(xi):
    I3, I1 = sp.Rational(1, 2) / t**2, sp.Rational(1, 2) / t                      # integrals of m^3, m times e^{-t m^2}
    m3 = I3 + sum((-t) ** k / sp.factorial(k) * hz(2 * k + 3) for k in range(3))
    m1 = I1 + sum((-t) ** k / sp.factorial(k) * hz(2 * k + 1) for k in range(3))
    tr = (m3 - m1 / 4) / 3 * sp.exp(t * (sp.Rational(1, 4) + 2 - 12 * xi))
    return sp.series(sp.expand(tr), t, 0, 1).removeO().coeff(t, 0)
bs4 = b_s4(sp.Rational(1, 6))
aa, bb, cc = sp.symbols("a b c")
vol = lambda V: V / (16 * sp.pi**2)
sol = sp.solve([vol(8 * sp.pi**2 / 3) * (24 * aa + 36 * bb + 144 * cc) - bs4,
                vol(16 * sp.pi**2) * (8 * aa + 4 * bb + 16 * cc) - b_s2s2,
                12 * aa + 12 * bb + 36 * cc], [aa, bb, cc])                       # S^3 x S^1: k^2 e^{-t k^2} has no constant
num = mp.nsum(lambda n: (2 * n + 1) * mp.e ** (-mp.mpf("0.02") * (n + 0.5) ** 2), [0, mp.inf])
check("P9 the scalar's coefficient from three spectra",
      sol[aa] == sp.Rational(1, 180) and sol[bb] == -sp.Rational(1, 180) and sol[cc] == 0
      and bs4 == -sp.Rational(1, 90) and b_s2s2 == sp.Rational(1, 45)
      and abs(num - (50 + mp.mpf(1) / 12 + mp.mpf(7) / 480 * 0.02)) < 1e-5,
      f"S^4 {bs4}, S^2xS^2 {b_s2s2}; coefficients {sol[aa]}, {sol[bb]}, {sol[cc]}")

# ------------------------------------------------------------------ P10
K = [[0, 2, -1, -1], [2, 0, -1, -1], [-1, -1, 0, 2], [-1, -1, 2, 0]]              # sectional curvatures in units M/r^3
d4 = lambda i, j: 1 if i == j else 0
R4 = lambda a, b_, c_, d_: K[a][b_] * (d4(a, c_) * d4(b_, d_) - d4(a, d_) * d4(b_, c_))
rg = range(4)
ric = [[sum(R4(e, i, e, j) for e in rg) for j in rg] for i in rg]
riem2 = sum(R4(a, b_, c_, d_) ** 2 for a in rg for b_ in rg for c_ in rg for d_ in rg)
Om = {(a, b_): sp.Matrix(4, 4, lambda i, j: R4(i, j, a, b_)) for a in rg for b_ in rg}
tr_vec = sum((Om[k] * Om[k]).trace() for k in Om)
pairs = [(i, j) for i in rg for j in range(i, 4)]
norm = lambda i, j: sp.Integer(1) if i == j else 1 / sp.sqrt(2)
basis = [sp.Matrix(4, 4, lambda a, b_: norm(i, j) if (a, b_) in ((i, j), (j, i)) else 0) for i, j in pairs]
ip = lambda X, Y: sum(X[a, b_] * Y[a, b_] for a in rg for b_ in rg)
def rep(op):
    return sp.Matrix(10, 10, lambda p, q_: ip(basis[p], op(basis[q_])))
E = rep(lambda h: sp.Matrix(4, 4, lambda a, b_: 2 * sum(R4(a, c_, b_, d_) * h[c_, d_] for c_ in rg for d_ in rg)))
tr_sym = sum((lambda W: (W * W).trace())(rep(lambda h, w=Om[k]: w * h + h * w.T)) for k in Om if k[0] < k[1]) * 2
rat = lambda v: sp.nsimplify(sp.Rational(1) * v / riem2)
c_s = sp.Rational(1, 180)
c_v = 4 * c_s + rat(tr_vec) / 12
c_h = 10 * c_s + rat(tr_sym) / 12 + rat((E * E).trace()) / 2
c_grav, c_ph = c_h - 2 * c_v, c_v - 2 * c_s
c_weyl = -(4 * c_s + sp.Rational(-1, 2) / 12) / 2                                 # half a Dirac field, fermion sign, D^2's root
mm = sp.symbols("mm", positive=True)
I = sp.integrate(48 * mm**2 / r**6 * 4 * sp.pi * r**2, (r, 2 * mm, sp.oo)) * 8 * sp.pi * mm
lnA = lambda c_: c_ * I / (16 * sp.pi**2) / 2                                      # ln r_h carries c I/16pi^2; ln A half of it
co = {k: sp.simplify(lnA(v)) for k, v in (("graviton", c_grav), ("corrugon", c_s), ("light", c_ph), ("neutrino", c_weyl))}
leafc, grc = co["graviton"] + co["corrugon"], co["graviton"]
Rt = sp.Rational
check("P10 the logarithm's coefficients",
      all(v == 0 for row in ric for v in row) and riem2 == 48 and I == 64 * sp.pi**2 and c_grav == Rt(212, 180)
      and c_ph == -Rt(13, 180) and c_weyl == Rt(7, 720)
      and co == {"graviton": Rt(106, 45), "corrugon": Rt(1, 90), "light": -Rt(13, 90), "neutrino": Rt(7, 360)}
      and leafc == Rt(71, 30) and leafc + co["light"] == Rt(20, 9) and grc + co["light"] == Rt(199, 90),
      ", ".join(f"{k} {v}" for k, v in co.items()) + f"; leaf {leafc}, with light {leafc + co['light']}; GR {grc}, with light {grc + co['light']}")

# ------------------------------------------------------------------ P11
mP, tP, yr, Msun, GeV = 2.176434e-5, 5.391247e-44, 3.15576e7, 1.98841e33, 1.220890e19
mu = Msun / mP
xs, Ss = 1 / (4 * math.sqrt(6 * math.pi)) / mu, 4 * math.pi * mu**2
tau = {k: mu**3 / (3 * v["P"]) * tP / yr for k, v in (("leaf", l0), ("GR", g0))}
Tc = GeV * 1e9 / (8 * math.pi * 1e24 / mP)
check("P11 a hole of one solar mass", near(xs, 6.3e-40, .01) and near(Ss, 1.05e77, .01) and near(tau["leaf"], 3.9e66, .02)
      and near(tau["GR"], 1.16e67, .01) and near(20 / 9 * math.log(Ss), 394, .002) and near(Tc, .0106, .01)
      and (1e24 / (3 * Msun)) ** 2 < 1e-19,
      f"x {xs:.2e}, S {Ss:.3e}, life {tau['leaf']:.2e} yr (GR {tau['GR']:.2e}), log {20/9*math.log(Ss):.1f}; T(1e24 g) = {Tc:.4f} eV; "
      f"entropy given out below 1e24 g: {(1e24/(3*Msun))**2:.1e}")

# ------------------------------------------------------------------ P12
ff = {"0": 7.429e-5, "1/2": 8.185e-5, "1": 3.366e-5, "2": 3.845e-6}
gg = {"0": 8.867e-5, "1/2": 6.161e-4, "1": 4.795e-4, "2": 1.064e-4}
hold = lambda nu: (gg["1"] + gg["2"] + nu * gg["1/2"] - 2 * (ff["1"] + ff["2"] + nu * ff["1/2"])) / (2 * ff["0"] - gg["0"])
h_leaf = (gg["0"] + gg["1"] + gg["2"]) / (ff["0"] + ff["1"] + ff["2"]) - 2
check("P12 one kind of spin-0 quantum does not hold the spin", math.ceil(hold(3)) == 32 and math.ceil(hold(0)) == 9 and 3.9 < h_leaf < 4.1 and gg["0"] / ff["0"] < 2,
      f"needed: {hold(3):.1f} with three neutrinos, {hold(0):.1f} without; leaf g/f - 2 = {h_leaf:.2f}, corrugon alone {gg['0'] / ff['0'] - 2:.2f}")

# ------------------------------------------------------------------ controls
free, held = least(fc, l0["beta"], .9, horizon=False), rule(fc, l0["beta"], .9)
free_l = least(fl, l0["beta"], .9, horizon=False)
check("C1 [control] with no cost at the horizon the corrugon turns over at once, and the light still never does",
      free < held - .05 and abs(free_l - fl * l0["beta"] * .1) < 1e-12,
      f"at S = 0.9 S0 the corrugon holds {free:.4f} with a free cut, {held:.4f} with the rule; light {free_l:.4f} either way")
check("C2 [control] in GR light carries more than half, until one flavour is massless",
      g0["f"]["light"] > .5 and gr[1]["f"]["light"] < .5, f"{g0['f']['light']:.4f}, then {gr[1]['f']['light']:.4f}")
check("C3 [control] off the conformal coupling the fit fails", b_s4(0) == sp.Rational(29, 90) and b_s4(0) != bs4, f"S^4, xi = 0: {b_s4(0)}")

bad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - bad} pass, {bad} fail")
sys.exit(1 if bad else 0)
