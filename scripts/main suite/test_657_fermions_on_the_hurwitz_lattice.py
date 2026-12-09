#!/usr/bin/env python3
"""
test_657 -- FERMIONS ON THE HURWITZ LATTICE: THE WILSON TERM GIVES EVERY DOUBLER A MASS AT THE WALL,
BUT NO W(F4)-SYMMETRIC WILSON-TYPE ACTION TRIED IS REFLECTION POSITIVE THROUGH A LAYER, WHILE WILSON'S
HYPERCUBIC ACTION IS, EXACTLY.

Ledger row 163 (its open part); derivation §109.4; cleanup list item 4; Jay, 2 December.

Free Euclidean Dirac fermions, hermitian gammas, gamma_0 along the advance. A Wilson-type action on a
lattice with bond set E: D psi(x) = (m + r|E|/lam) psi(x) + (1/lam) sum_e (gamma.e - r) psi(x + e),
with lam defined by sum_e e_mu e_nu = lam delta_mu nu. With E the 24 roots of D4 (or the 24 Hurwitz units),
every bond carries the same form, so the action is W(F4)-symmetric. Leaf momentum k is conserved, so each
k gives a chain along the advance, x_1 in [-N, N] with open ends; the reflection is x_1 -> -x_1 through a
layer, and the reflected one-particle form on the half x_1 >= 1 is
    M_(x a),(y b) = [S(y, theta x) gamma_0]_(b a),   S = D^-1,
with the sign of the reflection fixed by Wilson's hypercubic action at r = 1 under link reflection, which is
reflection positive (Luscher 1977; Osterwalder and Seiler 1978). Reflection positivity of the quasi-free
measure needs M >= 0 at every k.

The scans behind P4 were run first, exploring (2 December); the checks below were then registered to
reproduce them, at fixed points and grids.

Pre-registered checks:

  P1 [numeric] Calibration. Wilson's hypercubic action, r = 1, m = 0.3: the reflected form is positive
     semidefinite to 1e-12 for the link reflection x_1 -> 1 - x_1 (half x_1 >= 1) and for the site reflection
     x_1 -> -x_1 on the open half x_1 >= 1, at 10 leaf momenta.

  P2 [numeric] Doublers on the Hurwitz lattice (D4 roots). The naive operator's zeros in the Brillouin zone
     (momenta modulo 2 pi D4*) are found on the grid (pi/6) Z^4 and confirmed as zeros to 1e-12; their
     indices sign det(dV/dp) sum to zero (Nielsen-Ninomiya); the physical zero p = 0 is the only one where the
     Wilson term vanishes, and at r = 1 every doubler's Wilson mass is >= 1/3 in lattice units (at the wall).

  P3 [exact] Isotropy of the Wilson-Dirac operator near p = 0 on the Hurwitz lattice: the naive part is
     gamma.p - c3 a^2 gamma.p p^2 + O(a^4) and the Wilson part (r a/2) p^2 + O(a^3 (p^2)^2), both O(4)-
     covariant through these orders (the 24 roots a 5-design); on Wilson's hypercubic lattice the naive
     part's a^2 term is -(a^2/6) sum_mu gamma_mu p_mu^3, which is not.

  P4 [numeric] Not reflection positive, W(F4)-symmetric Wilson-type actions:
       (a) one shell, advance along a D4 axis: violation (most negative eigenvalue) > 1e-3 at every
           r in {0.5, 1, sqrt2, 2} and m in {0, 0.3, 1};
       (b) one shell, advance along a Hurwitz unit (the real quaternion axis; half-integer layers): violation
           > 5e-4 at the same grid;
       (c) two shells (the roots and the second 24-cell, weights 1 and w2, Wilson parameters r1 and r2), at
           the point that minimises the violation over 10 leaf momenta (reached from four starts),
           (w2, r1, r2) = (0.074335, 0.96509, 1.853865): over 24 leaf momenta the violation is > 1e-5 at
           m = 0.3 and > 1e-4 at m = 0.

  Controls (must fail):
  [Re-posed after the first run, 2 December 2026. Three registered checks failed as first written.
   P1: the positivity held (violations 6.5e-16 and 4.8e-16), but the hermiticity tolerance 1e-10 was below the
   chain inversion's precision (2e-9); now 1e-8. P2: the grid (pi/2) Z^4 missed zeros: V_i = (1/3) sin p_i
   sum_(j != i) cos p_j also vanishes where one p_i is 0 or pi and the other three have cos = -+1/2, e.g.
   (0, 2pi/3, 2pi/3, 2pi/3), so the index sum came out -32; now the grid (pi/6) Z^4. P4(c): the exploration's
   two-shell point was not a converged minimum (a neighbour 0.01 away was lower, 9.9e-7 against 1.4e-6);
   converged properly from four starts the minimum over the 10 momenta is 4.8e-7, and at that point the
   violation over 24 momenta is 6.6e-5 (4.8e-4 at m = 0): fitting the parameters to a few momenta only
   moves the violation to others. The claims are unchanged.]

  C1 The opposite reflection sign makes Wilson's hypercubic link-reflection form negative: the test
     discriminates.
  C2 Wilson's hypercubic action at r = 0.5 is not reflection positive under link reflection (violation or
     non-hermiticity > 1e-6): positivity needs r = 1, as Luscher's transfer matrix does.

Exits 0 if every check passes, 1 otherwise.
"""

import itertools
import math
import sys

import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], complex)
I2, Z2 = np.eye(2), np.zeros((2, 2))
GAM = [np.block([[Z2, I2], [I2, Z2]])] + [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)]


def gdot(e):
    return sum(e[m] * GAM[m] for m in range(4))


CUBIC = [s * np.eye(4)[mu] for mu in range(4) for s in (1, -1)]
ROOTS = [np.array(v, float) for v in itertools.product((-1, 0, 1), repeat=4) if sum(abs(x) for x in v) == 2]
SHELL2 = [2 * np.eye(4)[mu] * s for mu in range(4) for s in (1, -1)] + \
         [np.array(v, float) for v in itertools.product((-1, 1), repeat=4)]
HURW = [s * np.eye(4)[mu] for mu in range(4) for s in (1, -1)] + \
       [np.array(v) / 2 for v in itertools.product((-1, 1), repeat=4)]


def lam_of(E):
    return sum(np.outer(e, e) for e in E)[0, 0]


def chain_D(shells, k, m, N, layer_scale=1):
    """shells: list of (E, weight, r). Chain along x_1 in [-N, N]; layer index = layer_scale * e_1."""
    lam = sum(w * lam_of(E) for E, w, r in shells)
    n = 2 * N + 1
    D = np.zeros((4 * n, 4 * n), complex)
    on = m + sum(w * r * len(E) for E, w, r in shells) / lam
    for a in range(n):
        D[4 * a:4 * a + 4, 4 * a:4 * a + 4] += on * np.eye(4)
    for E, w, r in shells:
        for e in E:
            hop = w * (gdot(e) - r * np.eye(4)) / lam * np.exp(1j * np.dot(k, e[1:]))
            s = int(round(layer_scale * e[0]))
            for a in range(n):
                b = a + s
                if 0 <= b < n:
                    D[4 * a:4 * a + 4, 4 * b:4 * b + 4] += hop
    return D


def violation(shells, m, ks, refl="site", N=10, layer_scale=1, sign=1):
    worst, herm = -1e9, 0.0
    for k in ks:
        S = np.linalg.inv(chain_D(shells, k, m, N, layer_scale))
        idx = lambda x: x + N
        th = (lambda x: 1 - x) if refl == "link" else (lambda x: -x)
        plus = list(range(1, N + 1))
        P = len(plus)
        M = np.zeros((4 * P, 4 * P), complex)
        for i, x in enumerate(plus):
            for j, y in enumerate(plus):
                blk = S[4 * idx(y):4 * idx(y) + 4, 4 * idx(th(x)):4 * idx(th(x)) + 4] @ GAM[0]
                M[4 * i:4 * i + 4, 4 * j:4 * j + 4] = sign * blk.T
        herm = max(herm, np.abs(M - M.conj().T).max())
        worst = max(worst, -np.linalg.eigvalsh(0.5 * (M + M.conj().T)).min())
    return worst, herm


def leaf_momenta(seed, n, span=math.pi):
    rng = np.random.default_rng(seed)
    base = [np.zeros(3), np.array([math.pi, 0, 0]), np.array([math.pi / 2, math.pi / 2, 0]),
            np.array([math.pi, math.pi, math.pi])]
    return base + [rng.uniform(-span, span, 3) for _ in range(n)]


def p1_c1_c2():
    ks = leaf_momenta(657, 6)
    v_link, h_link = violation([(CUBIC, 1.0, 1.0)], 0.3, ks, "link")
    v_site, h_site = violation([(CUBIC, 1.0, 1.0)], 0.3, ks, "site")
    check("P1 calibration: Wilson's hypercubic action at r = 1 is reflection positive, link and open-site",
          v_link < 1e-12 and v_site < 1e-12 and h_link < 1e-8 and h_site < 1e-8,
          f"link violation {v_link:.1e}, site {v_site:.1e}")
    v_neg, _ = violation([(CUBIC, 1.0, 1.0)], 0.3, ks, "link", sign=-1)
    check("C1 [control] the opposite reflection sign makes the calibrated form negative", v_neg > 0.1,
          f"violation {v_neg:.2f}")
    v_r, h_r = violation([(CUBIC, 1.0, 0.5)], 0.3, ks, "link")
    check("C2 [control] Wilson's hypercubic action at r = 0.5 is not reflection positive",
          v_r > 1e-6 or h_r > 1e-6, f"violation {v_r:.1e}, non-hermiticity {h_r:.1e}")


def p2():
    E = ROOTS
    def V(p):
        return sum(e * math.sin(e @ p) for e in E) / 12.0
    def Wt(p, r=1.0):
        return r * sum(1 - math.cos(e @ p) for e in E) / 12.0
    def J(p):
        return sum(np.outer(e, e) * math.cos(e @ p) for e in E) / 12.0
    grid = [np.array(v) * math.pi / 6 for v in itertools.product(range(12), repeat=4)]
    zeros = [p for p in grid if np.abs(V(p)).max() < 1e-12]
    # reduce modulo 2 pi D4*: p ~ p + 2 pi n, p ~ p + pi (1,1,1,1)
    def key(p):
        q = np.mod(np.round(p / (math.pi / 6)).astype(int), 12)
        alt = np.mod(q + 6, 12)
        return min(tuple(q), tuple(alt))
    reps = {}
    for p in zeros:
        reps.setdefault(key(p), p)
    idxs = []
    masses = []
    for kq, p in reps.items():
        d = np.linalg.det(J(p))
        idxs.append(0 if abs(d) < 1e-12 else int(np.sign(d)))
        masses.append(Wt(p))
    phys = [i for i, kq in enumerate(reps) if kq == (0, 0, 0, 0)]
    others = [mm for i, mm in enumerate(masses) if i not in phys]
    ok = (len(phys) == 1 and masses[phys[0]] < 1e-12 and all(mm >= 1 / 3 - 1e-12 for mm in others)
          and sum(idxs) == 0 and 0 not in idxs)
    check("P2 doublers on the Hurwitz lattice: indices sum to zero; the Wilson term gives every doubler a "
          "mass at the wall", ok,
          f"{len(reps)} zeros in the zone, indices {sorted(idxs)}, sum {sum(idxs)}; "
          f"doubler Wilson masses {sorted(set(round(x, 4) for x in others))}")


def p3():
    a = sp.symbols("a", positive=True)
    p = sp.symbols("p0:4", real=True)
    psq = sum(x**2 for x in p)
    def naive_coeffs(E, lam):
        comps = []
        for mu in range(4):
            expr = sum(sp.Rational(int(e[mu])) * sp.sin(a * sum(sp.Rational(int(e[nu])) * p[nu] for nu in range(4)))
                       for e in E) / (lam * a)
            ser = sp.expand(sp.series(expr, a, 0, 4).removeO())
            comps.append((sp.expand(ser.coeff(a, 0)), sp.expand(ser.coeff(a, 2))))
        return comps
    ok_iso = True
    cR = naive_coeffs(ROOTS, 12)
    ratios = set()
    for mu in range(4):
        if sp.simplify(cR[mu][0] - p[mu]) != 0:
            ok_iso = False
        q = sp.simplify(cR[mu][1] / (p[mu] * psq))
        if q.free_symbols:
            ok_iso = False
        ratios.add(q)
    wil = sum(1 - sp.cos(a * sum(sp.Rational(int(e[nu])) * p[nu] for nu in range(4))) for e in ROOTS) / (12 * a)
    wser = sp.expand(sp.series(wil, a, 0, 4).removeO())
    w1 = sp.simplify(wser.coeff(a, 1) / psq)
    w3 = sp.simplify(wser.coeff(a, 3) / psq**2)
    ok_w = not w1.free_symbols and not w3.free_symbols
    cC = naive_coeffs(CUBIC, 2)
    hyp = [sp.simplify(cC[mu][1] + p[mu] ** 3 / 6) == 0 for mu in range(4)]
    check("P3 the Hurwitz Wilson-Dirac operator is O(4)-covariant through its a^2 and a^3 terms; the "
          "hypercubic naive part's a^2 term is -(1/6) sum gamma_mu p_mu^3",
          ok_iso and len(ratios) == 1 and ok_w and all(hyp),
          f"naive a^2 term = {ratios.pop()} * gamma.p p^2; Wilson a, a^3 terms = {w1} p^2, {w3} (p^2)^2")


def p4():
    ks = leaf_momenta(6570, 6)
    worst_a = min(violation([(ROOTS, 1.0, r)], m, ks)[0]
                  for r in (0.5, 1.0, math.sqrt(2), 2.0) for m in (0.0, 0.3, 1.0))
    ksH = leaf_momenta(6571, 6, span=2 * math.pi)
    worst_b = min(violation([(HURW, 1.0, r)], m, ksH, N=12, layer_scale=2)[0]
                  for r in (0.5, 1.0, math.sqrt(2), 2.0) for m in (0.0, 0.3, 1.0))
    ks10 = [np.zeros(3), np.array([math.pi, 0, 0]), np.array([math.pi / 2, math.pi / 2, 0]),
            np.array([math.pi, math.pi, math.pi])] + [np.random.default_rng(4).uniform(-math.pi, math.pi, 3)
                                                      for _ in range(6)]
    rng99 = np.random.default_rng(99)
    ks24 = ks10 + [rng99.uniform(-math.pi, math.pi, 3) for _ in range(14)]
    x0 = (0.074335, 0.96509, 1.853865)
    def v2(m, ks):
        return violation([(ROOTS, 1.0, x0[1]), (SHELL2, x0[0], x0[2])], m, ks)[0]
    v10, v24, v24m0 = v2(0.3, ks10), v2(0.3, ks24), v2(0.0, ks24)
    check("P4 no W(F4)-symmetric Wilson-type action tried is reflection positive through a layer",
          worst_a > 1e-3 and worst_b > 5e-4 and v24 > 1e-5 and v24m0 > 1e-4,
          f"(a) D4-axis advance, smallest violation {worst_a:.1e}; (b) Hurwitz-unit advance {worst_b:.1e}; "
          f"(c) two shells at the 10-momentum minimum: {v10:.1e} there, {v24:.1e} over 24 momenta, "
          f"{v24m0:.1e} at m = 0")


def main():
    print("=== test_657: fermions on the Hurwitz lattice ===")
    p1_c1_c2()
    p2()
    p3()
    p4()
    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - n_fail} pass, {n_fail} fail")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
