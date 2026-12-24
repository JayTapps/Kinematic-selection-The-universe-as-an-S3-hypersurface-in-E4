#!/usr/bin/env python3
"""
test_708 -- THE STRETCH QUANTUM: THE LEAF'S AREA ALREADY INTEGRATES ITS INTRINSIC METRIC
(24 December 2026; Jay: "isn't the quantum just a minimal two-sided corrugon pair?" -- build the check.)

The leaf's action is an area, sigma * sqrt(det g) with g = delta + grad f (x) grad f. A square root of a determinant is
the minimum over an auxiliary metric gamma of the Polyakov form (Brink, Di Vecchia and Howe 1976; Polyakov 1981):

    sigma sqrt(det g) = min_gamma (sigma/2) sqrt(gamma) [ gamma^{mn} g_mn - (n - 2) ]      (n = dimension)

so the corrugation measure, written out, already integrates an intrinsic metric gamma, and f enters only through the
Gaussian term (sigma/2) sqrt(gamma) gamma^{mn} d_m f d_n f: the corrugation propagates on gamma, whose kernel
sigma sqrt(gamma) gamma^{-1} is Proposition 34k.1's. Nothing is added to the measure. Integrating the corrugation gives
gamma the pair loop's induced action (Einstein-Hilbert with G Lambda^2 = 6 pi, and a vacuum term c_v sqrt(gamma)),
so gamma's transverse-traceless fluctuation is a corrugation pair bound into one packet through the area's own metric:
the stretch quantum. Its mass comes from two k^0 terms, the tension's pinning and the pairs' zero-point energy.

Pre-registered checks (written before the first run):

  P1 [exact + random] gamma = g is a stationary point of the Polyakov form with value sigma sqrt(det g), for random
     positive g in n = 3 and n = 4: zero gradient, a minimum along every traceless direction, a maximum along the
     scale (numeric Hessian; symbolic first variation).
  P2 [exact] For the leaf, g = delta + grad f grad f has det g = 1 + |grad f|^2, so the minimum is the leaf action
     sigma sqrt(1 + |grad f|^2), and the f-dependence of the Polyakov form is the Gaussian kernel term.
  P3 [exact, sympy] About gamma = delta, for traceless h: the pinning (sigma/2) sqrt(gamma)(gamma^{mn} delta_mn - (n-2))
     has TT quadratic part +(sigma/4) tr h^2 (n = 3 and n = 4); a vacuum term c_v sqrt(gamma) has -(c_v/4) tr h^2.
  P4 [exact] The TT mass term is (sigma - c_v)/4 tr h^2: it vanishes when the pairs' zero-point energy equals the
     tension, c_v = sigma, which is canon's statement that the tension is the corrugation's zero-point energy
     (Proposition 34k.7's proof, Section 34m, W1's saturation). In n = 4 the remainder (sigma/2) sqrt(gamma) gamma^{mn}
     delta_mn has zero TT second variation at every scale: n (-1/4) + 1 = 0 only at n = 4.
  P5 [exact] With the pair loop's Einstein-Hilbert term (test_707 P6: +(1/64 pi G) Sum (d h)^2), gamma's TT propagator
     is 32 pi G/k^2 at c_v = sigma, and m^2 = 16 pi G (sigma - c_v) otherwise: 36 pi m_P^2 (10.6 m_P) at c_v = 0.
  P6 [exact] The trace sector: at c_v = sigma the scale lambda of gamma = lambda delta has potential 2 sigma lambda in
     n = 4, with no stationary point; gamma's conformal factor is not the stretch quantum's, and in canon it is the
     advance and the lift (Proposition 34k.7: the sweep is a boundary term; the leaf's scale is its label). Recorded.

Controls:
  C1 Moving gamma off g along a traceless direction raises the form; along the scale it lowers it (n = 3, 4).
  C2 c_v = sigma/2 (ln Z's half reading) leaves m^2 = 8 pi G sigma > 0: the cancellation needs the full zero-point.
  C3 n = 3 at c_v = sigma: the remainder's TT coefficient is nonzero away from lambda = 1, so the scale-free
     cancellation is four-dimensional.

Run: python3 -I test_708_the_stretch_quantum.py
"""
import math
import sys

import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


def polyakov(gam, g, n, sigma=1.0):
    return 0.5 * sigma * math.sqrt(np.linalg.det(gam)) * (np.trace(np.linalg.solve(gam, g)) - (n - 2))


def spd_from(v, n):
    L = np.zeros((n, n))
    L[np.tril_indices(n)] = v
    d = np.diag_indices(n)
    L[d] = np.exp(L[d])
    return L @ L.T


def p1_c1():
    rng = np.random.default_rng(708)
    worst_val, worst_grad, shape_min, scale_max = 0.0, 0.0, np.inf, -np.inf
    for n in (3, 4):
        for _ in range(12):
            A = rng.normal(size=(n, n))
            g = A @ A.T + 0.5 * np.eye(n)
            target = math.sqrt(np.linalg.det(g))
            worst_val = max(worst_val, abs(polyakov(g, g, n) / target - 1))
            # gradient by central differences along random symmetric directions (truncation error ~ e^2 f''')
            for _ in range(4):
                D = rng.normal(size=(n, n)); D = D + D.T
                e = 1e-5
                gr = (polyakov(g + e * D, g, n) - polyakov(g - e * D, g, n)) / (2 * e)
                worst_grad = max(worst_grad, abs(gr) / target)
            # shape: gamma = g^(1/2)(1 + e T)g^(1/2) with T traceless; scale: gamma = (1 + e) g
            w, U = np.linalg.eigh(g)
            gh = U @ np.diag(np.sqrt(w)) @ U.T
            T = rng.normal(size=(n, n)); T = T + T.T; T -= np.trace(T) / n * np.eye(n)
            e = 1e-3
            d2_shape = (polyakov(gh @ (np.eye(n) + e * T) @ gh, g, n) + polyakov(gh @ (np.eye(n) - e * T) @ gh, g, n)
                        - 2 * polyakov(g, g, n)) / e ** 2
            d2_scale = (polyakov((1 + e) * g, g, n) + polyakov((1 - e) * g, g, n) - 2 * polyakov(g, g, n)) / e ** 2
            shape_min = min(shape_min, d2_shape / target)
            scale_max = max(scale_max, d2_scale / target)
    eps = sp.symbols("eps")
    n = 3
    gs = sp.Matrix(3, 3, lambda i, j: sp.Rational(1 + i + j, 1) if i == j else sp.Rational(1, 3 + i + j))
    d = sp.Matrix(3, 3, lambda i, j: sp.Rational(1, 1 + i + j))
    gam = gs + eps * d
    F = sp.Rational(1, 2) * sp.sqrt(gam.det()) * ((gam.inv() * gs).trace() - (n - 2))
    first = sp.simplify(sp.diff(F, eps).subs(eps, 0))
    check("P1 gamma = g is stationary with value sigma sqrt(det g) (n = 3, 4)",
          worst_val < 1e-12 and worst_grad < 1e-6 and first == 0,
          f"value gap {worst_val:.1e}, gradient {worst_grad:.1e} over 24 random g; symbolic first variation {first}")
    check("C1 [control] off g the form rises along traceless directions and falls along the scale",
          shape_min > 0 and scale_max < 0, f"min shape curvature {shape_min:.3f}, max scale curvature {scale_max:.3f}")


def p2():
    a, b, c = sp.symbols("a b c", real=True)
    v = sp.Matrix([a, b, c])
    g = sp.eye(3) + v * v.T
    ok = sp.simplify(g.det() - (1 + a ** 2 + b ** 2 + c ** 2)) == 0
    check("P2 the leaf: det(delta + grad f grad f) = 1 + |grad f|^2, so the stationary value is sigma sqrt(1 + |grad f|^2); "
          "f enters only through (sigma/2) sqrt(gamma) gamma^{mn} d_m f d_n f", ok)


def tt_quadratic(expr_fn, n):
    eps = sp.symbols("eps")
    # a symbolic traceless symmetric h with independent entries
    syms = sp.symbols(f"h0:{n * (n + 1) // 2}")
    H = sp.zeros(n, n)
    k = 0
    for i in range(n):
        for j in range(i, n):
            H[i, j] = H[j, i] = syms[k]
            k += 1
    H[n - 1, n - 1] = -sum(H[i, i] for i in range(n - 1))
    gam = sp.eye(n) + eps * H
    val = sp.series(expr_fn(gam, n), eps, 0, 3).removeO().coeff(eps, 2)
    trh2 = (H * H).trace()
    return sp.simplify(val / trh2)


def p3_p4(sigma=sp.Symbol("sigma", positive=True), cv=sp.Symbol("c_v", positive=True)):
    out = {}
    for n in (3, 4):
        pin = tt_quadratic(lambda G, n: sigma / 2 * sp.sqrt(G.det()) * (G.inv().trace() - (n - 2)), n)
        vac = tt_quadratic(lambda G, n: cv * sp.sqrt(G.det()), n)
        rem = tt_quadratic(lambda G, n: sigma / 2 * sp.sqrt(G.det()) * G.inv().trace(), n)
        out[n] = (pin, vac, rem)
    ok3 = all(sp.simplify(out[n][0] - sigma / 4) == 0 and sp.simplify(out[n][1] + cv / 4) == 0 for n in (3, 4))
    check("P3 TT quadratic parts: pinning +(sigma/4) tr h^2, vacuum term -(c_v/4) tr h^2 (n = 3, 4)", ok3,
          f"n=3: {out[3][0]}, {out[3][1]}; n=4: {out[4][0]}, {out[4][1]}")
    total = sp.simplify(out[4][0] + out[4][1])
    ok4 = sp.simplify(total.subs(cv, sigma)) == 0 and sp.simplify(out[4][2]) == 0 and sp.simplify(out[3][2]) != 0
    check("P4 TT mass (sigma - c_v)/4: zero at c_v = sigma (the tension is the pairs' zero-point energy); "
          "in n = 4 the remainder (sigma/2) sqrt(gamma) gamma^{mn} delta_mn has no TT quadratic part",
          ok4, f"total {total}; n=4 remainder {out[4][2]}; n=3 remainder {out[3][2]}")
    return out


def p5_c2():
    G, sig, cv = sp.symbols("G sigma c_v", positive=True)
    kin = sp.Rational(1, 64) / (sp.pi * G)            # coefficient of k^2 tr h^2 / ... (test_707 P6 normalisation)
    m2 = sp.simplify(((sig - cv) / 4) / kin)
    m2_0 = float(m2.subs({G: 1, sig: sp.Rational(9, 4), cv: 0}))
    m2_half = sp.simplify(m2.subs(cv, sig / 2))
    ok = sp.simplify(m2 - 16 * sp.pi * G * (sig - cv)) == 0 and m2.subs(cv, sig) == 0
    check("P5 gamma's TT propagator 32 pi G/k^2 at c_v = sigma; m^2 = 16 pi G (sigma - c_v) otherwise",
          ok and abs(m2_0 - 36 * math.pi) < 1e-9,
          f"m^2 = {m2}; at c_v = 0: {m2_0:.1f} m_P^2 = ({math.sqrt(m2_0):.2f} m_P)^2")
    check("C2 [control] c_v = sigma/2 leaves m^2 = 8 pi G sigma > 0", sp.simplify(m2_half - 8 * sp.pi * G * sig) == 0,
          f"{m2_half}")


def p6_c3():
    lam, sig = sp.symbols("lambda sigma", positive=True)
    n = 4
    V = sig / 2 * lam ** 2 * (n / lam - (n - 2)) + sig * lam ** 2       # gamma = lambda delta, c_v = sigma
    V = sp.simplify(V)
    stat = sp.solve(sp.diff(V, lam), lam)
    check("P6 [recorded] trace sector at c_v = sigma in n = 4: V(lambda) = 2 sigma lambda, no stationary point; "
          "the conformal factor is the advance and the lift, not the stretch quantum", V == 2 * sig * lam and stat == [],
          f"V = {V}")
    # n = 3: TT coefficient of the remainder at scale lambda
    eps = sp.symbols("eps")
    h0, h1 = sp.symbols("h0 h1")
    H = sp.Matrix([[h0, h1, 0], [h1, -h0, 0], [0, 0, 0]])
    G3 = lam * (sp.eye(3) + eps * H)
    rem = sig / 2 * sp.sqrt(G3.det()) * G3.inv().trace() + (sig - sig / 2) * sp.sqrt(G3.det()) * 0
    pin = sig / 2 * sp.sqrt(G3.det()) * (G3.inv().trace() - 1) + sig * sp.sqrt(G3.det())
    coef = sp.simplify(sp.series(pin, eps, 0, 3).removeO().coeff(eps, 2) / (H * H).trace())
    check("C3 [control] n = 3 at c_v = sigma: the TT coefficient depends on the scale (zero only at lambda = 1)",
          sp.simplify(coef.subs(lam, 1)) == 0 and sp.simplify(coef.subs(lam, 4)) != 0, f"coefficient {coef}")


def main():
    print("=== test_708: the stretch quantum ===")
    p1_c1()
    p2()
    p3_p4()
    p5_c2()
    p6_c3()
    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - n_fail} pass, {n_fail} fail")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
