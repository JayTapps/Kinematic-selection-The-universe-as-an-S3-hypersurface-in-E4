#!/usr/bin/env python3
"""
test_316 -- WHAT TWO LEAVES SHARE DEPENDS ONLY ON THEIR DISTANCE IN THE SPACE OF LEAVES; THE LADDER
            ALONG THE ADVANCE: COOLING, HEAT AND A BATH THAT STAYS IN STEP

Write-up: KS_extensions_writeup_oct26.md, L33 and L34 (derivation §80, §81). Canon used: Route 2
(the native measure is the free massless field, covariance 1/4 pi^2 sigma |x-y|^2, conformally
invariant with weight one: test_312), §77.6(b) (the space of leaves), Remark 25.8 and Theorem 25.4
(least slip), §34f (the ladder's T, S, E, F), L31.5 (even spacing m/a, n/a), row 35 (GPT's placement
formulas). Units G = hbar = c = k_B = 1 where stated.

PRE-REGISTERED:
  P1 [M] Two nested disjoint round 3-spheres are Moebius-equivalent to a concentric pair with radius
         ratio e^{dtau}, cosh dtau = (a^2 + b^2 - d^2)/2ab (their inversive distance): checked by an
         explicit inversion that sends both to concentric spheres.
  P2 [M] The full native field's interleaf information depends only on dtau. Computed directly for
         displaced pairs, every SO(3) sector, by translating solid harmonics exactly
         (d/dz [r^L C_L^{(j+1)}(z/r)] = (L+2j+1) r^{L-1} C_{L-1}^{(j+1)}(z/r)), it equals the concentric
         I(dtau) = -1/2 sum_{n>=1} n^2 ln(1 - e^{-2 n dtau}) at finite d, all orders.
  P3 [M] Its quadratic coefficient is GPT's placement sum extended to every level (n >= 1), at three
         radius ratios; on the shape band (n >= 3) alone the match breaks by 7-22% and concentric is
         still the minimum.
  P4 [M] Concentric placement is the most advance and the least shared information at once: at fixed
         radii, displacing the centre lowers dtau below ln(b/a) and raises I; the leaf-space proper time
         int sqrt(adot^2 - Vdot^2)/a is largest at Vdot = 0 pointwise, the stack least slip picks.
  P5 [E4] The ladder on the round leaf (§34f): T = 3 int s3 / 2 pi int s2 = 1/2 pi a, S = int s1/4G
         = 3 pi^2 a^2/2G, E = int s2/4 pi G = 3 pi a/2G, dE = T dS, F = E - TS = E/2; for any convex
         parallel family the Steiner chain gives dE = T dS with T = (1/2 pi) d ln W2/d delta; in advance
         units a T = 1/2 pi, the de Sitter temperature of the unit-radius space of leaves.
  P6 [OS] A bath of evenly spaced modes (photon m/a, corrugation n/a; L31.5) stays exactly thermal as
         a grows, with T_bath a fixed and its entropy fixed (pure dilution); for photons in the closed
         leaf S_bath = (pi/45)(T_bath/T_ladder)^3, so T_bath/T_ladder is a constant of the advance.
  P7 [E4] A Szekeres-type dipole (l = 1 on every shell, its axis turning from shell to shell) leaves
         every rung W_0..W_3 unchanged at first order, on the round leaf and on an SO(3)-symmetric non-round one (leafgeom); a shell monopole
         does change them. The chart drift carries no heat, entropy or energy at first order.
"""
import sys
from pathlib import Path
from math import factorial
import numpy as np
import sympy as sp
from scipy.special import gammaln, gamma, eval_gegenbauer
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "software" / "leafgeom"))
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def I_conc(u, nmax=6000):
    ns = np.arange(1, nmax)
    return -0.5 * np.sum(ns ** 2 * np.log1p(-np.exp(-2 * ns * u)))


# ---------------------------------------------------------------- P1
print("P1  any nested pair is a concentric pair with ratio e^{dtau}")


def invert(x, c, k2):
    v = x - c
    return c + k2 * v / np.dot(v, v)


ok, det = True, []
rng = np.random.default_rng(316)
for a, b, d in ((1.0, 2.5, 0.6), (1.0, 2.0, 0.5), (1.0, 3.0, 1.2)):
    # spheres: inner centre d e4 radius a, outer centre 0 radius b; limit points on the e4 axis
    c1, c2 = d, 0.0
    # limit points p solve |p - c1|^2 - a^2 = |p - c2|^2 - b^2 and power equal ... use the pencil formula
    # radical axis coordinate t0 and radius of the orthogonal circle give limit points t0 +- rho
    t0 = (d * d + b * b - a * a) / (2 * d) if d else 0.0
    rho = np.sqrt(max(t0 * t0 - b * b, 0.0)) if d else 0.0
    if d:
        L = np.array([0, 0, 0, t0 - rho if abs(t0 - rho) < b else t0 + rho])
        # inversion about the limit point inside both spheres sends both to concentric spheres
        pts_in = [np.array([0, 0, 0, d]) + a * u / np.linalg.norm(u) for u in rng.normal(size=(40, 4))]
        pts_out = [b * u / np.linalg.norm(u) for u in rng.normal(size=(40, 4))]
        im_in = np.array([invert(p, L, 1.0) for p in pts_in]); im_out = np.array([invert(p, L, 1.0) for p in pts_out])
        # fit a sphere to each image: centre and radius by least squares
        def fit(P):
            A = np.c_[2 * P, np.ones(len(P))]; y = (P ** 2).sum(1)
            s = np.linalg.lstsq(A, y, rcond=None)[0]; cen = s[:4]; r = np.sqrt(s[4] + cen @ cen)
            return cen, r, np.max(np.abs(np.linalg.norm(P - cen, axis=1) - r))
        ci, ri, ei = fit(im_in); co, ro, eo = fit(im_out)
        ratio = max(ri, ro) / min(ri, ro)
        dtau = np.arccosh((a * a + b * b - d * d) / (2 * a * b))
        ok &= np.linalg.norm(ci - co) < 1e-9 and ei < 1e-9 and eo < 1e-9 and abs(np.log(ratio) - dtau) < 1e-9
        det.append(f"d={d}: ln(ratio) = {np.log(ratio):.12f}, dtau = {dtau:.12f}")
check("inversion about a limit point makes the pair concentric, with ln(ratio) = arccosh(inversive distance)", ok,
      "; ".join(det))

# ---------------------------------------------------------------- P2
print("P2  the full field's interleaf information is a function of dtau alone, at finite displacement")
# Gegenbauer z-derivative identity, checked numerically
ok = True
for L, j in ((3, 0), (4, 2), (6, 1)):
    lam = j + 1
    f = lambda z, s: (z * z + s * s) ** (L / 2) * eval_gegenbauer(L, lam, z / np.sqrt(z * z + s * s))
    g = lambda z, s: (z * z + s * s) ** ((L - 1) / 2) * eval_gegenbauer(L - 1, lam, z / np.sqrt(z * z + s * s))
    for z, s in ((0.3, 0.7), (-0.5, 0.4)):
        h = 1e-6
        ok &= abs((f(z + h, s) - f(z - h, s)) / (2 * h) - (L + 2 * lam - 1) * g(z, s)) < 1e-6
check("d/dz [r^L C_L^{(j+1)}(z/r)] = (L+2j+1) r^{L-1} C_{L-1}^{(j+1)}(z/r)", ok)


def hL(L, j):
    lam = j + 1
    return np.pi * 2 ** (1 - 2 * lam) * np.exp(gammaln(L + 2 * lam) - gammaln(L + 1)) / ((L + lam) * gamma(lam) ** 2)


def MI_displaced(a, b, d, lmax=50, sig=9 / 4):
    tot = 0.0
    for j in range(lmax + 1):
        ls = list(range(j, lmax + 1))
        N = {l: hL(l - j, j) ** -0.5 for l in ls}
        c = {l: (N[l] / N[l - 1]) * (l + j + 1) for l in ls if l - 1 >= j}
        R = np.zeros((len(ls), len(ls)))
        for ii, lp in enumerate(ls):
            for jj, l in enumerate(ls):
                if lp > l:
                    continue
                k = l - lp; prod = 1.0
                for i in range(k):
                    prod *= c[l - i]
                cov = (d ** k / factorial(k)) * prod * a ** lp / (2 * sig * (l + 1) * b ** (l + 2))
                R[ii, jj] = cov / np.sqrt(1 / (2 * sig * (lp + 1) * a * a) / (2 * sig * (l + 1) * b * b))
        tot += (2 * j + 1) * (-0.5 * np.linalg.slogdet(np.eye(len(ls)) - R @ R.T)[1])
    return tot


ok, det = True, []
for a, b, d in ((1.0, 2.5, 0.0), (1.0, 2.5, 0.6), (1.0, 2.0, 0.5), (1.0, 3.0, 1.2)):
    dt = np.arccosh((a * a + b * b - d * d) / (2 * a * b))
    direct, mob = MI_displaced(a, b, d), I_conc(dt)
    ok &= abs(direct - mob) < 1e-10
    det.append(f"(a,b,d)=({a},{b},{d}): {direct:.12f} vs {mob:.12f}")
check("direct sum over every sector = I_concentric(dtau), d up to 1.2", ok, "; ".join(det))

# ---------------------------------------------------------------- P3
print("P3  the quadratic coefficient is GPT's placement sum over every level")
ns = np.arange(1, 200)
ok, det = True, []
np.seterr(over="ignore")
for a, b in ((1.0, 2.0), (1.0, 1.5), (2.0, 5.0)):
    u, r = np.log(b / a), a / b
    pred = np.sum(ns ** 3 / np.expm1(2 * ns * u)) / (2 * a * b * np.sinh(u))
    gpt = np.sum(0.5 * ns ** 2 * (ns + 1) ** 2 * r ** (2 * ns) / ((1 - r ** (2 * ns)) * (1 - r ** (2 * ns + 2)))) / (2 * b * b)
    nb = ns[ns >= 3]
    pred3 = np.sum(nb ** 3 / np.expm1(2 * nb * u)) / (2 * a * b * np.sinh(u))
    gpt3 = np.sum(0.5 * nb ** 2 * (nb + 1) ** 2 * r ** (2 * nb) / ((1 - r ** (2 * nb)) * (1 - r ** (2 * nb + 2)))) / (2 * b * b)
    ok &= abs(pred / gpt - 1) < 1e-12 and gpt3 > 0 and abs(gpt3 / pred3 - 1) > 0.05
    det.append(f"b/a={b/a}: all levels {gpt/pred:.13f}; shape band {gpt3/pred3:.4f}")
check("all levels: exact; shape band n >= 3: off by 7-22%, still positive (concentric a minimum)", ok, "; ".join(det))

# ---------------------------------------------------------------- P4
print("P4  most advance = least shared information = the stack least slip picks")
ok = True
for a, b in ((1.0, 2.0), (1.0, 3.0)):
    prev_I, prev_dt = I_conc(np.log(b / a)), np.log(b / a)
    for d in (0.2, 0.5, 0.9):
        dt = np.arccosh((a * a + b * b - d * d) / (2 * a * b))
        ok &= dt < prev_dt and I_conc(dt) > prev_I
        prev_I, prev_dt = I_conc(dt), dt
ad, Vd, aa = sp.symbols("adot Vdot a", positive=True)
lag = sp.sqrt(ad ** 2 - Vd ** 2) / aa
ok &= sp.simplify(sp.diff(lag, Vd).subs(Vd, 0)) == 0 and sp.simplify(sp.diff(lag, Vd, 2).subs(Vd, 0)) < 0
check("displacing the centre lowers dtau and raises I; sqrt(adot^2 - Vdot^2)/a is largest at Vdot = 0", ok)

# ---------------------------------------------------------------- P5
print("P5  the ladder along the advance")
a, G, dl = sp.symbols("a G delta", positive=True)
W0, W1, W2, W3 = 2 * sp.pi ** 2 * a ** 3, 6 * sp.pi ** 2 * a ** 2, 6 * sp.pi ** 2 * a, 2 * sp.pi ** 2
T = 3 * W3 / (2 * sp.pi * W2); S = W1 / (4 * G); E = W2 / (4 * sp.pi * G); F = E - T * S
ok = (sp.simplify(T - 1 / (2 * sp.pi * a)) == 0 and sp.simplify(S - 3 * sp.pi ** 2 * a ** 2 / (2 * G)) == 0 and
      sp.simplify(E - 3 * sp.pi * a / (2 * G)) == 0 and sp.simplify(sp.diff(E, a) - T * sp.diff(S, a)) == 0 and
      sp.simplify(F - E / 2) == 0 and sp.simplify(a * T - 1 / (2 * sp.pi)) == 0)
check("round leaf: T = 1/2 pi a, S = 3 pi^2 a^2/2G, E = 3 pi a/2G, dE = T dS, F = E/2, a T = 1/2 pi", ok)
m0, m1, m2, m3 = sp.symbols("M0:4", positive=True)
Wd = [m0 + m1 * dl + m2 * dl ** 2 + m3 * dl ** 3 / 3, m1 + 2 * m2 * dl + m3 * dl ** 2, m2 + m3 * dl, m3 / 3]
chain = all(sp.simplify(sp.diff(Wd[k], dl) - (k + 1) * Wd[k + 1]) == 0 for k in range(3))
Td = 3 * Wd[3] / (2 * sp.pi * Wd[2])
ok = chain and sp.simplify(sp.diff(Wd[2] / (4 * sp.pi * G), dl) - Td * sp.diff(Wd[1] / (4 * G), dl)) == 0 and \
     sp.simplify(Td - sp.diff(sp.log(Wd[2]), dl) / (2 * sp.pi)) == 0
check("any convex parallel family: dE = T dS with T = (1/2 pi) d ln W2/d delta (the Steiner chain)", ok)

# ---------------------------------------------------------------- P6
print("P6  a bath of evenly spaced modes cools by pure dilution and stays in step with the ladder")
ok = True
for lam in (1.7, 4.0):
    for T0 in (0.3, 2.0):
        for m in range(2, 40):
            w0, w1 = m / 1.0, m / lam                      # a: 1 -> lam
            ok &= abs(1 / np.expm1(w0 / T0) - 1 / np.expm1(w1 / (T0 / lam))) < 1e-15 * max(1, 1 / np.expm1(w0 / T0))
x = sp.symbols("x", positive=True)
Tb, TL = sp.symbols("T_b T_L", positive=True)
s_dens = sp.Rational(4, 45) * sp.pi ** 2 * Tb ** 3          # photons, two polarisations
Sb = s_dens * 2 * sp.pi ** 2 * (1 / (2 * sp.pi * TL)) ** 3
ok &= sp.simplify(Sb - sp.pi / 45 * (Tb / TL) ** 3) == 0
check("occupations unchanged when a -> lam a and T -> T/lam; S_bath = (pi/45)(T_bath/T_ladder)^3", ok)

# ---------------------------------------------------------------- P7
print("P7  the shell dipole is thermally silent at first order (leafgeom)")
from leafgeom import Hypersurface
from leafgeom._util import gauss_grid
ch, th, ph = sp.symbols("chi theta phi", real=True)


def rungs(R):
    hs = Hypersurface.radial(R, (ch, th, ph)).orient_outward()
    mesh, Wq = gauss_grid([(0, np.pi), (0, np.pi), (0, 2 * np.pi)], [120, 60, 12])
    Fr = hs.frame(*mesh)
    return np.array([float(np.sum(Wq * Fr["sigma"][..., k] * Fr["dA"])) for k in range(4)])


eps = 1e-3
ok, det = True, []
for base, name in ((sp.Integer(1), "round"), (1 + sp.Rational(1, 5) * sp.cos(2 * ch), "SO(3) non-round")):
    for pert, kind in ((sp.sin(ch) * (1 + sp.cos(ch)) ** 2 * sp.cos(th) + sp.sin(ch) ** 3 * (2 - sp.cos(ch)) * sp.sin(th) * sp.cos(ph), "dipole"), (sp.sin(ch) ** 2, "monopole")):
        Wp, Wm, W0_ = rungs(base + eps * pert), rungs(base - eps * pert), rungs(base)
        first = (Wp - Wm) / (2 * eps)
        rel = np.max(np.abs(first[:3]) / np.abs(W0_[:3]))
        det.append(f"{name} {kind}: max |dW_k/eps|/W_k = {rel:.1e}")
        ok &= (rel < 1e-5) if kind == "dipole" else (rel > 1e-2)
        ok &= abs(first[3]) < 1e-6
check("dipole on every shell: dW_0..dW_2 = 0 at first order (W_3 topological); monopole: nonzero", ok, "; ".join(det))

print()
print(f"test_316: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
