#!/usr/bin/env python3
r"""
f2_checks -- WHY GRAVITY REACHES FAR: HOW HARD THE LEAF'S AREA HOLDS THE LEAF'S METRIC, IN EVERY DIMENSION

For draft F2. A leaf of dimension d, history of dimension n = d + 1. The area sigma sqrt(det g), g = delta + df df, is the
stationary value over gamma of (sigma/2) sqrt(gamma) [gamma^{mn} g_mn - (n - 2)]. Integrating f on gamma adds c sqrt(gamma)
(the zero-point energy) and -(1/16 pi G) sqrt(gamma) R. Checks written before the first run.

  P1 [exact] The stationary value in n = 3, ..., 7: gamma = g, value sigma sqrt(det g).
  P2 [exact] For every symmetric h, not only TT: the second-order part of sqrt(gamma) gamma^{mn} delta_mn at gamma = delta + h is
     (1 - n/4)(h.h - h^2/2), and of sqrt(gamma) it is -(1/4)(h.h - h^2/2), n = 3, 4, 5.
  P3 [exact, n symbolic] With c included, flat gamma = lam delta is stationary at lam = sigma/mu, mu = sigma - 2c/(n - 2). There
     the potential's second-order part is (sigma/4) lam^{n/2-1} (h.h - h^2/2) in every n, so against the curvature term's
     (1/64 pi G) lam^{n/2-1} (dh)^2 every component has mass^2 = 16 pi G mu in gamma's own units.
  P4 [exact, n symbolic] In gamma's own units the whole potential is the same form with sigma replaced by mu.
  P5 [exact + random] At the flat state the TT mass does not depend on how the fluctuation is written (gamma = lam(1 + h) or
     lam e^h, and random second-order rewritings). Away from it, at gamma = delta with c = sigma and n = 4, it does: 0 or sigma/4.
  P6 [exact + random] The ceiling <|grad f|^2> = 1 gives sigma = the zero-point energy per volume for every wall profile and
     every d (step for d = 2..7; 200 random profiles).
  P7 [exact] So mu/sigma = (d - 3)/(d - 1): -1, 0, 1/3, 1/2, 3/5 for d = 2..6; zero only at d = 3; no flat state at d = 2.
  P8 [random, n = 4, 5, 6] In harmonic gauge the Einstein-Hilbert term's second-order part is (k^2/64 pi G)(h.h - h^2/2), the same
     tensor as the potential's. Its inverse is T.T' - T T'/(n - 2): general relativity's, at any mu.
  P9 [exact] n = 4, mu = 0: the propagator 32 pi G/k^2 and two static masses give -G m m'/r.
  P10 [numeric] The bound m_g <= 1.92e-23 eV (GWTC-4.0) is |mu|/sigma < 2.2e-104. Without the cancellation m_g = 10.6 m_P.
  P11 [exact] S7's second condition, one Newton constant from energy and action: (d-2)(2d-3)/2d r(d) = 1 only at d = 3.

  P12 [exact, n symbolic] A vacuum energy c' sqrt(gamma) of any other field, added to the form before f is integrated, gives the
     same form back after a change of scale, with sigma' = sigma (sigma/mu')^{n/2-1}, mu' = sigma - 2c'/(n-2): only the tension
     changes. (Added after the first run.)
  P13 [exact + numeric] Proposition 2. Any leaf of flat E^4: the slope of the volume term with the Gibbons-Hawking-York term is
     c W0 - W2/4 pi G, which is the zero-point sum with i for each bend, only at G Lambda^2 = 6 pi. Gauss's equation needs no
     source in E^4 and needs the zero-point curvature energy after the turn. The sum's curvature coefficient is computed on the
     round leaf and on S^2 x line. (Added 24 December.)

  P14 [exact, n symbolic] At mu = 0, c = (n - 2) sigma/2, the integrand on gamma = lam delta is (sigma/2) n lam^(n/2 - 1), whose
     derivative is positive for every lam > 0 and n >= 3: no flat stationary metric, and the solution sigma/mu of P3 runs off
     as mu -> 0+. (Added 30 December, after Hexagon's note on Section 5.)

  C1 [control] c = sigma/2, c = -sigma/8 (ln Z, isotropic wall) and c = -3 sigma/8 (the entropy) leave a Planck-size mass at d = 3.
  C2 [control] A Fierz-Pauli mass has a different tensor and a jump: T T' enters with 1/3, not 1/2, however small the mass.
  C3 [control] Without the turn the curvature term has the repulsive sign, and no positive G fits.

Run: python3 -I f2_checks.py
"""
import math
import sys

import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""), flush=True)


sg, c, lam, e, G = sp.symbols("sigma c lambda epsilon G", positive=True)
n = sp.symbols("n", positive=True)
rng = np.random.default_rng(202)

# ---------------------------------------------------------------- P1 (in the eigenbasis of g^{-1/2} gamma g^{-1/2} = e^X)
ok = True
for N in range(3, 8):
    X = sp.symbols(f"x0:{N}", real=True)
    F = sg / 2 * sp.exp(sum(X) / 2) * (sum(sp.exp(-v) for v in X) - (N - 2))
    zero = {v: 0 for v in X}
    ok &= F.subs(zero) == sg and all(sp.simplify(sp.diff(F, v).subs(zero)) == 0 for v in X)
check("P1 the area is the stationary value of the form, n = 3..7", ok)

# ---------------------------------------------------------------- P2
def second(N):
    h = sp.Matrix(N, N, lambda i, j: sp.Symbol(f"h{min(i, j)}{max(i, j)}"))
    hh, tr = (h * h).trace(), h.trace()
    # det and inverse to second order
    root = 1 + e * tr / 2 + e**2 * (tr**2 / 8 - hh / 4)
    inv = N - e * tr + e**2 * hh
    pin = sp.expand(root * inv).coeff(e, 2)
    # exact check of the two expansions on a random rational matrix
    sub = {s: sp.Rational(int(rng.integers(-9, 10)), 10) for s in h.free_symbols}
    H = h.subs(sub)
    d = (sp.eye(N) + e * H).det()
    ex_root = sp.series(sp.sqrt(d), e, 0, 3).removeO()
    adj = sp.series((sp.eye(N) + e * H).adjugate().trace() / d, e, 0, 3).removeO()
    good = sp.simplify(ex_root - root.subs(sub)) == 0 and sp.expand(adj - inv.subs(sub)) == 0
    form = hh - tr**2 / 2
    return good and sp.expand(pin - (1 - sp.Rational(N, 4)) * form) == 0 and sp.expand(root.coeff(e, 2) + form / 4) == 0


check("P2 second order for every component, n = 3, 4, 5", all(second(N) for N in (3, 4, 5)))

# ---------------------------------------------------------------- P3, P4
C = c - (n - 2) * sg / 2
V = sg / 2 * n * lam ** (n / 2 - 1) + C * lam ** (n / 2)
mu = sg - 2 * c / (n - 2)
ls = sg / mu
pw = lambda E: sp.simplify(sp.powsimp(sp.expand(E), force=True))                    # cancel the common power of lam first
stat = sp.simplify(pw(sp.diff(V, lam) / lam ** (n / 2 - 2)).subs(lam, ls))
quad = sg / 2 * lam ** (n / 2 - 1) * (1 - n / 4) - C * lam ** (n / 2) / 4          # coefficient of (h.h - h^2/2)
q_at = sp.simplify(pw(quad / lam ** (n / 2 - 1)).subs(lam, ls))
m2 = sp.simplify(q_at * 64 * sp.pi * G / ls)                                        # divide by lam: gamma's own length
check("P3 the flat state and one mass for every component", stat == 0 and sp.simplify(q_at - sg / 4) == 0
      and sp.simplify(m2 - 16 * sp.pi * G * mu) == 0, "lam = sigma/mu, mass^2 = 16 pi G mu, mu = sigma - 2c/(n-2)")
check("P4 in gamma's own units the form returns with sigma -> mu", sp.simplify(sg / ls - mu) == 0
      and sp.simplify(C + (n - 2) * mu / 2) == 0, "(mu/2) sqrt(g)[g^{mn} delta_mn - (n - 2)]")

# ---------------------------------------------------------------- P5
def tt_coeff(N, lamv, cv, write):
    """coefficient of tr h^2 for a TT fluctuation h = diag(1, -1, 0, ...) written as gamma = lam * write(eps h)."""
    hv = [1, -1] + [0] * (N - 2)
    gam = [lamv * write(e * v) for v in hv]
    root = sp.sqrt(sp.prod(gam))
    F = sp.Rational(1, 2) * root * sum(1 / g for g in gam) + (cv - sp.Rational(N - 2, 2)) * root   # sigma = 1
    return sp.nsimplify(sp.simplify(sp.diff(F, e, 2).subs(e, 0) / 2 / 2))


lin, ex = (lambda v: 1 + v), (lambda v: sp.exp(v))
same = True
for N, cv in ((4, sp.Rational(1, 3)), (4, sp.Rational(9, 10)), (5, 1), (6, 1)):
    lv = 1 / (1 - sp.Rational(2, N - 2) * cv)
    base = tt_coeff(N, lv, cv, lin)
    same &= sp.simplify(base - tt_coeff(N, lv, cv, ex)) == 0
    for _ in range(3):
        a = sp.Rational(int(rng.integers(-20, 21)), 7)
        same &= sp.simplify(base - tt_coeff(N, lv, cv, lambda v, a=a: 1 + v + a * v**2)) == 0
off = (tt_coeff(4, 1, 1, lin), tt_coeff(4, 1, 1, ex))
check("P5 at the flat state the mass does not depend on how h is written; at gamma = delta, c = sigma it does",
      same and off == (0, sp.Rational(1, 4)), f"off the flat state, n = 4: {off[0]} sigma (delta + h), {off[1]} sigma (e^h)")

# ---------------------------------------------------------------- P6
k, K = sp.symbols("k Lambda", positive=True)
ok = True
for d in range(2, 8):
    dens = 2 * sp.pi ** sp.Rational(d, 2) / sp.gamma(sp.Rational(d, 2)) / (2 * sp.pi) ** d
    slope = sp.integrate(dens * k ** (d - 1) * k**2 / (2 * sg * k), (k, 0, K))       # <|grad f|^2>, equal-time 1/(2 sigma k)
    zero_pt = sp.integrate(dens * k ** (d - 1) * k / 2, (k, 0, K))
    ok &= sp.simplify(slope * sg - zero_pt) == 0
sig4 = sp.integrate(4 * sp.pi * k**2 / (2 * sp.pi) ** 3 * k / 2, (k, 0, K))
kk = np.linspace(1e-4, 1, 4000)
gap = 0.0
for _ in range(200):
    d = int(rng.integers(2, 8))
    phi = np.sort(rng.random(4000))[::-1]
    num = np.trapezoid(kk ** (d - 1) * phi * kk**2 / (2 * kk), kk)                   # sigma <|grad f|^2>
    en = np.trapezoid(kk ** (d - 1) * phi * kk / 2, kk)
    gap = max(gap, abs(num / en - 1))
check("P6 at the ceiling the tension is the zero-point energy, in every dimension and for every wall",
      ok and gap < 1e-12 and sp.simplify(sig4 - K**4 / (16 * sp.pi**2)) == 0, f"d = 3: sigma = Lambda^4/16 pi^2; random walls {gap:.0e}")

# ---------------------------------------------------------------- P7
dd = sp.symbols("d", positive=True)
r_d = sp.simplify((mu / sg).subs(c, sg).subs(n, dd + 1))
vals = [r_d.subs(dd, v) for v in range(2, 7)]
check("P7 mu/sigma = (d - 3)/(d - 1)", sp.simplify(r_d - (dd - 3) / (dd - 1)) == 0 and sp.solve(r_d, dd) == [3]
      and vals == [-1, 0, sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(3, 5)],
      "d = 2..6: " + ", ".join(map(str, vals)) + "; flat state at lam = " + ", ".join(str(1 / v) if v != 0 else "none finite" for v in vals))

# ---------------------------------------------------------------- P8
def g1(kv, h):
    """linearised Einstein tensor of g = delta + h e^{ikx}, Euclidean."""
    N = len(kv); k2 = kv @ kv; tr = np.trace(h); kh = kv @ h
    ric = 0.5 * (k2 * h - np.outer(kv, kh) - np.outer(kh, kv) + np.outer(kv, kv) * tr)
    return ric - 0.5 * np.eye(N) * np.trace(ric)


w1 = w2 = w3 = 0.0
for N in (4, 5, 6):
    for _ in range(60):
        kv = rng.normal(size=N); k2 = kv @ kv
        h = rng.normal(size=(N, N)); h = h + h.T
        # remove the gauge part: find xi with k^m (hbar_mn) = 0 after h -> h - k xi - xi k
        hbar = h - 0.5 * np.eye(N) * np.trace(h)
        xi = (kv @ hbar) / k2
        hg = h - np.outer(kv, xi) - np.outer(xi, kv)
        w1 = max(w1, np.abs(kv @ (hg - 0.5 * np.eye(N) * np.trace(hg))).max())
        w2 = max(w2, abs(0.5 * np.sum(hg * g1(kv, hg)) - 0.25 * k2 * (np.sum(hg * hg) - 0.5 * np.trace(hg) ** 2)))
        w2 = max(w2, abs(np.sum(h * g1(kv, h)) - np.sum(hg * g1(kv, hg))))           # gauge invariance
        T = rng.normal(size=(N, N)); T = T + T.T
        inv = T - np.eye(N) * np.trace(T) / (N - 2)
        w3 = max(w3, np.abs(inv - 0.5 * np.eye(N) * np.trace(inv) - T).max())
check("P8 the curvature term and the potential share one tensor; its inverse is general relativity's",
      max(w1, w2, w3) < 1e-9, f"gauge {w1:.0e}, quadratic form {w2:.0e}, inverse {w3:.0e}")

# ---------------------------------------------------------------- P9
kq, r, m, mp_ = sp.symbols("k r m m'", positive=True)
prop = 32 * sp.pi * G / kq**2                                                       # inverse of 2 x (k^2/64 pi G)
amp = -sp.Rational(1, 4) * prop * (m * mp_ - m * mp_ / 2)                             # sources (1/2) h T each
pot = sp.simplify(amp * kq**2 / (4 * sp.pi)) / r                                    # int d^3k/(2 pi)^3 e^{ikr}/k^2 = 1/4 pi r
check("P9 two static masses", sp.simplify(1 / (2 * kq**2 / (64 * sp.pi * G)) - prop) == 0 and sp.simplify(pot + G * m * mp_ / r) == 0
      and sp.simplify(4 * sp.pi * (amp * kq**2 / (4 * sp.pi)) + 4 * sp.pi * G * m * mp_) == 0, "-G m m'/r")

# ---------------------------------------------------------------- P10
mg, mP = 1.92e-23, 1.220890e28
bare = math.sqrt(16 * math.pi * 9 / 4)
check("P10 the graviton's mass", abs(bare - 10.63) < .01 and abs((mg / mP) ** 2 / bare**2 / 2.2e-104 - 1) < .02,
      f"|mu|/sigma < {(mg/mP)**2/bare**2:.2e}; with no cancellation {bare:.2f} m_P")

# ---------------------------------------------------------------- P11
ratio = lambda D: sp.simplify(sp.Rational((D - 2) * (2 * D - 3), 2 * D) * sp.sqrt(sp.pi) * sp.gamma(sp.Rational(D + 1, 2)) / sp.gamma(sp.Rational(D, 2)))
rv = [ratio(D) for D in range(2, 12)]
check("P11 one Newton constant only at d = 3", rv[1] == 1 and all(sp.N(b) > sp.N(a) for a, b in zip(rv, rv[1:])),
      "d = 2..6: " + ", ".join(f"{float(v):.3f}" for v in rv[:5]))

# ---------------------------------------------------------------- P12
cp = sp.symbols("c'", real=True)
mup = sg - 2 * cp / (n - 2)
Lz = sp.symbols("L", positive=True)                                                 # gamma = L ghat; L = sigma/mu'
kin, const = sg / 2 * Lz ** (n / 2 - 1), (cp - (n - 2) * sg / 2) * Lz ** (n / 2)     # of sqrt(ghat) ghat^{mn} g_mn and sqrt(ghat)
cp_of_L = sp.solve(sp.Eq(Lz, sg / mup), cp)[0]
check("P12 another field's vacuum energy only changes the tension",
      sp.simplify(pw((const + (n - 2) * kin) / Lz ** (n / 2 - 1)).subs(cp, cp_of_L)) == 0,
      "the constant is -(n - 2) times the kinetic coefficient again")

# ---------------------------------------------------------------- P13 (Proposition 2)
k_ = sp.symbols("k1:4", real=True); s_ = sp.symbols("s", real=True); L_, G_ = sp.symbols("Lambda G_N", positive=True)
s1 = sum(k_); s2 = k_[0] * k_[1] + k_[0] * k_[2] + k_[1] * k_[2]
vol = sp.prod([1 + s_ * q for q in k_])
rate0 = sp.expand(sp.diff(vol, s_).subs(s_, 0) - s1)                                        # volume -> sum of the bends
rate1 = sp.expand(sp.diff(sp.expand(sum(q * vol / (1 + s_ * q) for q in k_).simplify()), s_).subs(s_, 0) - 2 * s2)
turned = sp.expand((L_**2 / (24 * sp.pi**2)) * s2.subs({q: sp.I * q for q in k_}, simultaneous=True))
g_sol = sp.solve(sp.Eq(-(1 / (4 * sp.pi * G_)) * s2, turned), G_)
gauss_R = 2 * s2; kk = s1**2 - sum(q**2 for q in k_)
need = (gauss_R + kk) / (16 * sp.pi * (6 * sp.pi / L_**2))
def cylinder(lam):                                                                           # S^2 (unit) x line: bends 1, 1, 0
    top, m2 = lam**2 + 0.25, 1 / 12
    f = lambda q: (2 / 3) * ((top + m2)**1.5 - (q * q + m2)**1.5) + np.sqrt(q * q + m2) / 12
    x, w = np.polynomial.legendre.leggauss(400); K_ = np.sqrt(top); q = K_ * (x + 1) / 2
    return (K_ / 2 * (w * f(q)).sum()) / np.pi / 2 / (4 * np.pi) - lam**4 / (16 * np.pi**2)
round_c = lambda lam: ((lam**2 + 1)**2 / 8 - lam**4 / 8) / (6 * np.pi**2)                    # round leaf: s2 = 3, volume 2 pi^2
c_round, c_cyl = (f(300.) / (300.**2 / (24 * np.pi**2)) for f in (round_c, cylinder))
check("P13 one sum gives both terms, with i for each bend, only at G Lambda^2 = 6 pi",
      rate0 == 0 and rate1 == 0 and g_sol == [6 * sp.pi / L_**2] and sp.expand(gauss_R - kk) == 0
      and sp.simplify(need - (L_**2 / (24 * sp.pi**2)) * s2) == 0 and abs(c_round - 1) < 1e-4 and abs(c_cyl - 1) < 1e-4,
      f"curvature coefficient over Lambda^2/24 pi^2: {c_round:.6f} round, {c_cyl:.6f} on S^2 x line")

nn, lm, sg = sp.symbols('n lambda sigma', positive=True)
cc = (nn - 2) * sg / 2
integ = sg / 2 * nn * lm**(nn / 2 - 1) + (cc - (nn - 2) / 2 * sg) * lm**(nn / 2)
dint = sp.simplify(sp.diff(integ, lm))
mu_ = sp.symbols('mu', positive=True)
ok14 = sp.simplify(integ - sg / 2 * nn * lm**(nn / 2 - 1)) == 0 and all(sp.simplify(dint.subs(nn, k)) .is_positive for k in (3, 4, 5, 6, 7))
check("P14 at mu = 0 no flat metric is stationary",
      ok14 and sp.limit(sg / mu_, mu_, 0, '+') == sp.oo,
      f"integrand (sigma/2) n lam^(n/2-1), derivative {dint}; sigma/mu -> oo as mu -> 0+")

# ---------------------------------------------------------------- controls
cm = {str(q): float(sp.sqrt(16 * sp.pi * sp.Rational(9, 4) * (1 - q))) for q in (sp.Rational(1, 2), -sp.Rational(1, 8), -sp.Rational(3, 8))}
check("C1 [control] any other zero-point term leaves a Planck-size mass", all(v > 5 for v in cm.values()),
      ", ".join(f"c = {q} sigma: {v:.1f} m_P" for q, v in cm.items()))
I4 = np.eye(4)
kv = np.array([0., 0, 0, 1.0]); T = np.diag([1.0, 0, 0, 0]); eps = 1e-7                # static source, momentum k, conserved
basis = [(i, j) for i in range(4) for j in range(i, 4)]
def solve(mass2, a):
    """h for (1/2)*[G1 + (mass2/2)(h - a delta tr h)] = T/2, solved over symmetric h."""
    M_ = np.zeros((10, 10)); b_ = np.zeros(10)
    for q, (i, j) in enumerate(basis):
        h = np.zeros((4, 4)); h[i, j] = h[j, i] = 1
        out = g1(kv, h) + 0.5 * mass2 * (h - a * I4 * np.trace(h))
        M_[:, q] = [out[p] for p in basis]
    b_[:] = [T[p] for p in basis]
    s = np.linalg.solve(M_, b_); h = np.zeros((4, 4))
    for q, (i, j) in enumerate(basis):
        h[i, j] = h[j, i] = s[q]
    return h[0, 0]
ours, fierz = solve(eps, 0.5), solve(eps, 1.0)
check("C2 [control] the Fierz-Pauli tensor jumps by 4/3 as the mass goes to zero, this one does not",
      abs(ours - 1) < 1e-4 and abs(fierz / ours - 4 / 3) < 1e-4, f"static response: {ours:.5f} here, {fierz:.5f} with Fierz-Pauli")

check("C3 [control] without the turn the curvature term repels, and no positive G fits",
      sp.solve(sp.Eq(-(1 / (4 * sp.pi * G_)) * s2, (L_**2 / (24 * sp.pi**2)) * s2), G_) == [])

bad = RESULTS.count(False)
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - bad} pass, {bad} fail")
sys.exit(1 if bad else 0)
