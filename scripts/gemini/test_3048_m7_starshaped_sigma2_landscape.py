#!/usr/bin/env python3
"""
test_3048_m7_starshaped_sigma2_landscape.py

M7 verification script: Three-regime resolution of the star-shaped sigma_2
quermassintegral inequalities in R^4 without 2-convexity:
  Formulation A (enclosed 4-volume V):    Q_A := W_2^4 / (2592 pi^6 V)  >= 1
  Formulation B (hypersurface 3-vol W_0): Q_B := W_2^3 / (108 pi^4 W_0) >= 1

Pre-registered claims (all checked against independent analytic / numerical
computations with exact Gauss-Bonnet W_3 = 2 pi^2 cross-checks):
  P1a: Exact symbolic SO(3)-symmetric IBP identity
       W_2 = 4 pi int_0^pi r [sqrt(1+u'^2) + (sin(chi) u' + cos(chi))^2 / sqrt(1+u'^2)] d chi
           = 4 pi int_0^L (1 + (d rho/ds)^2) ds  (vanishing boundary term G(0) = G(pi) = 0),
       exact 1D Dirichlet Poincare + AM-GM constant 16 pi^2 * pi^2 * (27/4) = 108 pi^4,
       and exact 4D Euclidean isoperimetric implication (108 pi^4)^4 * (128 pi^2) = (2592 pi^6)^3
       proving Formulation B => Formulation A on every closed embedded hypersurface in R^4.
  P1b: Exact symbolic SO(2) x SO(2) Hopf IBP identity
       W_2 = 4 pi^2 (r(0) + r(pi/2)) + 2 pi^2 int_0^{pi/2} r [sin(2a)(u'^2-1) + 2 cos(2a) u'] / sqrt(1+u'^2) da
           = 4 pi^2 (r(0) + r(pi/2) - int_0^L sin(psi) cos(psi) ds),
       and exact rational hyperboloid mean-curvature identity
       sigma_1 D^3 = t h'^2 (h' - 2) + h (2 h' - 1) + 2 t h'' h
       giving vertex positivity h'(1) > 2 and asymptotic cone positivity t c^2 (c^4 - 1) > 0 for c > 1.
  P2:  SO(3)-symmetric hidden rigidity wall: across six extreme non-convex and
       non-mean-convex zonal radial graphs in R^4 (min sigma_1 < -100, min sigma_2 < -1000),
       W_2 matches the exact IBP formula to < 1e-11, |W_3 - 2 pi^2| < 1e-11, and
       EVERY graph satisfies Q_B > 1 and Q_A > 1 unconditionally.
  P3a: Regime I (unconstrained real-analytic star-shaped spheres) — single-harmonic
       Hopf family u(alpha) = -A cos(4 alpha):
         - at A = 0.40: strictly star-shaped, |W_3 - 2 pi^2| < 1e-11, Q_B < 0.91 < 1 while Q_A > 1.26 > 1
           (explicitly separating Formulations B and A);
         - at A = 0.80: Q_B < 0.55 < 1 AND Q_A < 0.86 < 1 (refuting both Formulations A and B).
  P3b: Regime I (strictly negative total scalar curvature W_2 < 0) — real-analytic
       broad Clifford plateau u(alpha) = A (1 - exp(-sin^2(2 alpha) / w^2)) at
       (A, w) = (3.5, 0.15): strictly star-shaped, |W_3 - 2 pi^2| < 1e-9,
       |W_2 - W_2^IBP| < 1e-9, and W_2 < -60 < 0 (int R_g dV < 0!).
  P4:  Regime IIa REFUTATION of Formulation B (strictly star-shaped, strictly
       mean-convex sigma_1 > 0 everywhere, non-2-convex min sigma_2 < 0):
       real-analytic closed embedded sphere G(rho_1, rho_2) = exp(-p F_1) + exp(-p F_2) - 1 = 0
       smoothing the intersection of the rational hyperboloid rho_2^2 >= h(rho_1^2)
       (c = 1.15, L^2 = 0.40, K_frac = 0.90) and ball rho_1^2 + rho_2^2 <= R^2,
       checked at BOTH (R, p) = (10, 30) and (R, p) = (40, 120):
         - strictly star-shaped everywhere including both axes (min <X, nu> > 0.002);
         - strictly mean-convex everywhere including both axes (min sigma_1 > 0.003);
         - strictly non-2-convex (min sigma_2 < -0.70);
         - |W_3 - 2 pi^2| < 1e-11 and |W_2 - W_2^IBP|/W_2 < 1e-12;
         - STRICT VIOLATION of Formulation B: Q_B < 0.91 at R = 10 and Q_B < 0.84 at R = 40
           (approaching the exact cone+cap asymptote Q_B(1.15) = 0.816631 < 1),
           while Q_A > 1.25 > 1 (separating Formulation B from Formulation A inside Regime IIa).
  P5:  Non-star-shaped strictly mean-convex sphere REFUTING BOTH Formulations A and B:
       real-analytic closed embedded sphere G(rho_1, rho_2) = 0 with c = 1.005, L^2 = 5.0,
       K_frac = 12.0, R = 120, p = 300:
         - strictly mean-convex everywhere including both axes (min sigma_1 > 5e-5 > 0);
         - non-star-shaped (min <X, nu> < -0.5) and non-2-convex (min sigma_2 < -0.5);
         - |W_3 - 2 pi^2| < 1e-11 and |W_2 - W_2^IBP|/W_2 < 1e-12;
         - STRICT VIOLATION of BOTH Formulation B (Q_B < 0.71 < 1) AND Formulation A (Q_A < 0.985 < 1),
           approaching the minimal Clifford cone + cap limit (Q_B = 25/36 = 0.694444, Q_A = 625/648 = 0.964506).
  P6:  Regime IIb verification (R = 2 sigma_2 > 0 everywhere across rank-two seams):
       folded radial graph r(chi) = 1 + 0.25 cos(2 chi) crosses two rank-two seams
       det K = 0 into an indefinite funnel U_- (exact waist values k_chi = -4/9, k_perp = 4/3,
       sigma_1 = 20/9, sigma_2 = 16/27 > 0), yet sigma_2 > 0 forces strict 2-convexity of the
       smooth outward normal K (min sigma_1(K) = 20/9 > 0, T_1(K) > 0 everywhere), placing the
       hypersurface inside Guan-Li (2009) with Q_B > 1 and Q_A > 1.
  P7:  Local quadratic stability around S^3(1) (small amplitude A = 0.03 in zonal, Hopf,
       and non-symmetric 4D modes all give Q_B > 1 and Q_A > 1), plus 4D non-symmetric
       Regime IIa benchmark (cubic x0 x1 x2 at A = 1.0: min sigma_1 > 0, min sigma_2 < 0,
       |W_3 - 2 pi^2| < 1e-4, Q_B > 1 and Q_A > 1).

Pre-registered failing controls:
  C1 [control]: Restricting to SO(3)-symmetric graphs fails to produce ANY violation
      even at extreme non-convexity (min sigma_1 < -100, min sigma_2 < -1000 => min Q_B > 1, min Q_A > 1).
  C2 [control]: Using the discontinuous sign-flipped intrinsic operator tilde_K = sgn(det K) K
      on the R > 0 folded funnel (P6) gives sigma_1(tilde_K) = -20/9 at the waist and values
      < -2.6 < 0 inside the seam (false apparent non-2-convexity), whereas smooth outward K
      has min sigma_1(K) = +20/9 > 0 everywhere.
  C3 [control]: Testing Formulation B on the strictly star-shaped, strictly mean-convex sphere (P4, R=40)
      fails by > 15% (Q_B = 0.8385 < 1), and testing W_2 >= 0 on the star-shaped Clifford plateau (P3b)
      fails catastrophically (W_2 < -60 < 0).
"""

import math
import sys
import numpy as np
import sympy as sp


PASS_COUNT = 0
FAIL_COUNT = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS_COUNT, FAIL_COUNT
    tag = "[PASS]" if cond else "[FAIL]"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    suffix = f"  ({detail})" if detail else ""
    print(f"{tag} {name}{suffix}", flush=True)


# ---------------------------------------------------------------------------
# P1: Exact symbolic identities (SO(3) IBP + Poincare + isoperimetric; Hopf IBP + hyperboloid)
# ---------------------------------------------------------------------------
def run_p1_symbolic() -> None:
    # P1a: SO(3)-symmetric radial graph r(chi) = exp(u(chi)) on S^3
    chi = sp.Symbol("chi", positive=True)
    u = sp.Function("u")(chi)
    up = sp.diff(u, chi)
    upp = sp.diff(u, chi, 2)
    r = sp.exp(u)
    v = sp.sqrt(1 + up**2)

    kc = (1 + up**2 - upp) / (r * v**3)
    kp = (1 - up * sp.cot(chi)) / (r * v)
    dV_over_4pi = r**3 * sp.sin(chi) ** 2 * v
    s2_int = sp.simplify((2 * kc * kp + kp**2) * dV_over_4pi)

    # Exact antiderivative of the u'' coefficient:
    G_so3 = (
        (-sp.sin(2 * chi) + (sp.cos(2 * chi) - 1) * up) * r / v
    )
    target_so3 = r * (v + (sp.sin(chi) * up + sp.cos(chi)) ** 2 / v)
    diff_so3 = sp.simplify(s2_int - sp.diff(G_so3, chi) - target_so3)

    # Check boundary term G_so3 vanishes at chi = 0 and chi = pi (for any finite u')
    p_sym = sp.Symbol("p", real=True)
    G0 = sp.simplify(G_so3.subs({up: p_sym, chi: 0}))
    Gpi = sp.simplify(G_so3.subs({up: p_sym, chi: sp.pi}))

    # Check exact Poincare + AM-GM constant and 4D Euclidean isoperimetric implication:
    #   (4 pi)^3 / (4 pi) * pi^2 * (27/4) == 108 pi^4
    #   (108 pi^4)^4 * (128 pi^2) == (2592 pi^6)^3
    c_poincare = sp.simplify((4 * sp.pi) ** 3 / (4 * sp.pi) * sp.pi**2 * sp.Rational(27, 4))
    iso_lhs = (108 * sp.pi**4) ** 4 * (128 * sp.pi**2)
    iso_rhs = (2592 * sp.pi**6) ** 3
    ok_p1a = (
        diff_so3 == 0
        and G0 == 0
        and Gpi == 0
        and sp.simplify(c_poincare - 108 * sp.pi**4) == 0
        and sp.simplify(iso_lhs - iso_rhs) == 0
    )
    check(
        "P1a: Exact SO(3) IBP identity, vanishing boundary term, Poincare+AM-GM 108 pi^4, and iso B=>A",
        ok_p1a,
        "all 5 symbolic identities identically 0",
    )

    # P1b: SO(2) x SO(2) Hopf radial graph r(a) = exp(u(a)) on [0, pi/2]
    a = sp.Symbol("a", positive=True)
    uh = sp.Function("uh")(a)
    uhp = sp.diff(uh, a)
    uhpp = sp.diff(uh, a, 2)
    rh = sp.exp(uh)
    vh = sp.sqrt(1 + uhp**2)

    ka = (1 + uhp**2 - uhpp) / (rh * vh**3)
    k1 = (1 + uhp * sp.tan(a)) / (rh * vh)
    k2 = (1 - uhp * sp.cot(a)) / (rh * vh)
    dVh_over_4pi2 = rh**3 * sp.sin(a) * sp.cos(a) * vh
    s2h_int = sp.simplify((ka * k1 + ka * k2 + k1 * k2) * dVh_over_4pi2)

    G_hopf = -(sp.sin(2 * a) * uhp + sp.cos(2 * a)) * rh / vh
    target_hopf = rh * (sp.sin(2 * a) * (uhp**2 - 1) + 2 * sp.cos(2 * a) * uhp) / (2 * vh)
    diff_hopf = sp.simplify(s2h_int - sp.diff(G_hopf, a) - target_hopf)
    Gh0 = sp.simplify(G_hopf.subs({uhp: 0, a: 0}))  # = -exp(uh(0))
    Gh90 = sp.simplify(G_hopf.subs({uhp: 0, a: sp.pi / 2}))  # = +exp(uh(pi/2))

    # Also verify exact algebraic hyperboloid mean-curvature identity:
    #   F(r1, r2) = h(r1^2) - r2^2 = 0, t = r1^2, h = r2^2, D = sqrt(t hp^2 + h)
    t = sp.Symbol("t", positive=True)
    h_s, hp_s, hpp_s, c_s = sp.symbols("h hp hpp c", positive=True)
    D2 = t * hp_s**2 + h_s
    # sigma_1 * D^3 = (hp - 1) * D^2 + (hp*h + 2*t*hpp*h - t*hp^2)
    s1_D3 = sp.expand((hp_s - 1) * D2 + (hp_s * h_s + 2 * t * hpp_s * h_s - t * hp_s**2))
    s1_D3_expected = sp.expand(t * hp_s**2 * (hp_s - 2) + h_s * (2 * hp_s - 1) + 2 * t * hpp_s * h_s)
    # Asymptotic cone h = c^2 t, hp = c^2, hpp = 0 => t * c^2 * (c^4 - 1)
    s1_cone = sp.simplify(s1_D3_expected.subs({h_s: c_s**2 * t, hp_s: c_s**2, hpp_s: 0}))
    ok_p1b = (
        diff_hopf == 0
        and sp.simplify(Gh0 + sp.exp(uh.subs(a, 0))) == 0
        and sp.simplify(Gh90 - sp.exp(uh.subs(a, sp.pi / 2))) == 0
        and sp.expand(s1_D3 - s1_D3_expected) == 0
        and sp.simplify(s1_cone - t * c_s**2 * (c_s**4 - 1)) == 0
    )
    check(
        "P1b: Exact Hopf IBP identity, boundary r(0)+r(pi/2), and hyperboloid sigma_1 D^3 identity",
        ok_p1b,
        "all 5 symbolic identities identically 0",
    )


# ---------------------------------------------------------------------------
# P2 & C1: SO(3)-symmetric hidden rigidity wall
# ---------------------------------------------------------------------------
def eval_so3_zonal(u_fn, up_fn, upp_fn, n_quad: int = 800):
    x, w = np.polynomial.legendre.leggauss(n_quad)
    chi = 0.5 * math.pi * (x + 1.0)
    wc = 0.5 * math.pi * w
    u = u_fn(chi)
    up = up_fn(chi)
    upp = upp_fn(chi)
    r = np.exp(u)
    v = np.sqrt(1.0 + up**2)
    sc, cc = np.sin(chi), np.cos(chi)
    kc = (1.0 + up**2 - upp) / (r * v**3)
    kp = (1.0 - up * (cc / sc)) / (r * v)
    dV = 4.0 * math.pi * (r**3) * (sc**2) * v
    V = math.pi * float(np.sum(wc * (r**4) * (sc**2)))
    W0 = float(np.sum(wc * dV))
    W2 = float(np.sum(wc * (2.0 * kc * kp + kp**2) * dV))
    W2_ibp = 4.0 * math.pi * float(np.sum(wc * r * (v + (sc * up + cc) ** 2 / v)))
    W3 = float(np.sum(wc * (kc * kp**2) * dV))
    s1 = kc + 2.0 * kp
    s2 = 2.0 * kc * kp + kp**2
    QA = (W2**4) / (2592.0 * (math.pi**6) * V)
    QB = (W2**3) / (108.0 * (math.pi**4) * W0)
    return {
        "V": V,
        "W0": W0,
        "W2": W2,
        "W2_ibp": W2_ibp,
        "W3": W3,
        "QA": QA,
        "QB": QB,
        "min_s1": float(np.min(s1)),
        "min_s2": float(np.min(s2)),
        "min_kc": float(np.min(kc)),
    }


def run_p2_so3_wall() -> None:
    # Six extreme non-convex / non-mean-convex SO(3)-symmetric radial graphs (exact analytic derivatives)
    def cos_mode(A, m):
        return (
            lambda c: A * np.cos(m * c),
            lambda c: -A * m * np.sin(m * c),
            lambda c: -A * (m**2) * np.cos(m * c),
        )

    def peanut(eps):
        def u_f(c):
            return np.log(1.0 + eps * np.cos(2.0 * c))

        def up_f(c):
            r = 1.0 + eps * np.cos(2.0 * c)
            return (-2.0 * eps * np.sin(2.0 * c)) / r

        def upp_f(c):
            r = 1.0 + eps * np.cos(2.0 * c)
            rp = -2.0 * eps * np.sin(2.0 * c)
            rpp = -4.0 * eps * np.cos(2.0 * c)
            return (rpp * r - rp**2) / (r**2)

        return u_f, up_f, upp_f

    def eq_bump(A, w_):
        # Smooth C^infty on S^3: u(chi) = A * exp(-cos^2(chi) / w^2) -> u'(0) = u'(pi) = 0!
        def u_f(c):
            return A * np.exp(-(np.cos(c) ** 2) / (w_**2))

        def up_f(c):
            e = np.exp(-(np.cos(c) ** 2) / (w_**2))
            return A * (np.sin(2.0 * c) / (w_**2)) * e

        def upp_f(c):
            e = np.exp(-(np.cos(c) ** 2) / (w_**2))
            return A * ((2.0 * np.cos(2.0 * c) / (w_**2)) + (np.sin(2.0 * c) / (w_**2)) ** 2) * e

        return u_f, up_f, upp_f

    families = [
        ("folded_peanut_0.40", peanut(0.40)),
        ("oblate_-3cos2c", cos_mode(-3.0, 2)),
        ("prolate_+3cos2c", cos_mode(3.0, 2)),
        ("ripple_0.5cos6c", cos_mode(0.5, 6)),
        ("eq_dimple_A=-2.5_w=0.35", eq_bump(-2.5, 0.35)),
        ("eq_bulge_A=+2.5_w=0.35", eq_bump(+2.5, 0.35)),
    ]

    max_ibp_err = 0.0
    max_w3_err = 0.0
    min_QB = 1e9
    min_QA = 1e9
    worst_s1 = 1e9
    worst_s2 = 1e9
    for _, fns in families:
        res = eval_so3_zonal(*fns, n_quad=1200)
        max_ibp_err = max(max_ibp_err, abs(res["W2"] - res["W2_ibp"]) / res["W2"])
        max_w3_err = max(max_w3_err, abs(res["W3"] - 2.0 * math.pi**2))
        min_QB = min(min_QB, res["QB"])
        min_QA = min(min_QA, res["QA"])
        worst_s1 = min(worst_s1, res["min_s1"])
        worst_s2 = min(worst_s2, res["min_s2"])

    check(
        "P2: SO(3) hidden rigidity wall: 6 extreme non-convex graphs match IBP/W3 < 1e-11 & all have QB,QA > 1",
        max_ibp_err < 1e-11 and max_w3_err < 1e-11 and min_QB > 1.0 and min_QA > 1.0,
        f"min_QB={min_QB:.5f}, min_QA={min_QA:.5f}, ibp_err={max_ibp_err:.1e}, w3_err={max_w3_err:.1e}",
    )
    check(
        "C1 [control]: Extreme SO(3) non-convexity (min_s1 < -100, min_s2 < -1000) still fails to violate QB,QA >= 1",
        worst_s1 < -100.0 and worst_s2 < -1000.0 and min_QB > 1.0 and min_QA > 1.0,
        f"worst_s1={worst_s1:.1f}, worst_s2={worst_s2:.1f}, min_QB={min_QB:.5f}",
    )


# ---------------------------------------------------------------------------
# P3: Regime I refutation via SO(2) x SO(2) Hopf star-shaped spheres
# ---------------------------------------------------------------------------
def eval_hopf_radial(u_fn, up_fn, upp_fn, n_quad: int = 2000):
    x, w = np.polynomial.legendre.leggauss(n_quad)
    al = 0.25 * math.pi * (x + 1.0)
    wa = 0.25 * math.pi * w
    u = u_fn(al)
    up = up_fn(al)
    upp = upp_fn(al)
    r = np.exp(u)
    v = np.sqrt(1.0 + up**2)
    sa, ca = np.sin(al), np.cos(al)
    ka = (1.0 + up**2 - upp) / (r * v**3)
    k1 = (1.0 + up * (sa / ca)) / (r * v)
    k2 = (1.0 - up * (ca / sa)) / (r * v)
    dV = 4.0 * (math.pi**2) * (r**3) * sa * ca * v
    V = (math.pi**2) * float(np.sum(wa * (r**4) * sa * ca))
    W0 = float(np.sum(wa * dV))
    W2 = float(np.sum(wa * (ka * k1 + ka * k2 + k1 * k2) * dV))
    W3 = float(np.sum(wa * (ka * k1 * k2) * dV))

    r0 = float(np.exp(u_fn(np.array([0.0]))[0]))
    r90 = float(np.exp(u_fn(np.array([0.5 * math.pi]))[0]))
    W2_ibp = 4.0 * (math.pi**2) * (r0 + r90) + 2.0 * (math.pi**2) * float(
        np.sum(wa * r * (np.sin(2.0 * al) * (up**2 - 1.0) + 2.0 * np.cos(2.0 * al) * up) / v)
    )
    # Support function <X, nu> = r / v > 0 strictly everywhere on any smooth radial graph!
    min_sup = float(np.min(r / v))
    QA = (W2**4) / (2592.0 * (math.pi**6) * V) if W2 >= 0.0 else -(W2**4) / (2592.0 * (math.pi**6) * V)
    QB = (W2**3) / (108.0 * (math.pi**4) * W0)
    return {
        "V": V,
        "W0": W0,
        "W2": W2,
        "W2_ibp": W2_ibp,
        "W3": W3,
        "QA": QA,
        "QB": QB,
        "min_sup": min_sup,
        "min_s1": float(np.min(ka + k1 + k2)),
        "min_s2": float(np.min(ka * k1 + ka * k2 + k1 * k2)),
    }


def run_p3_regime_I() -> dict:
    # P3a: Single-harmonic u(a) = -A cos(4 a) at A = 0.40 (separates B from A) and A = 0.80 (refutes both)
    res_04 = eval_hopf_radial(
        lambda a: -0.40 * np.cos(4.0 * a),
        lambda a: 1.60 * np.sin(4.0 * a),
        lambda a: 6.40 * np.cos(4.0 * a),
        n_quad=1200,
    )
    res_08 = eval_hopf_radial(
        lambda a: -0.80 * np.cos(4.0 * a),
        lambda a: 3.20 * np.sin(4.0 * a),
        lambda a: 12.80 * np.cos(4.0 * a),
        n_quad=1200,
    )
    ok_p3a = (
        res_04["min_sup"] > 0.0
        and abs(res_04["W3"] - 2.0 * math.pi**2) < 1e-11
        and abs(res_04["W2"] - res_04["W2_ibp"]) < 1e-11
        and res_04["QB"] < 0.91
        and res_04["QA"] > 1.26
        and res_08["min_sup"] > 0.0
        and abs(res_08["W3"] - 2.0 * math.pi**2) < 1e-11
        and abs(res_08["W2"] - res_08["W2_ibp"]) < 1e-11
        and res_08["QB"] < 0.55
        and res_08["QA"] < 0.86
    )
    check(
        "P3a: Regime I single-harmonic -A cos(4a): A=0.40 separates B<1 from A>1; A=0.80 refutes both",
        ok_p3a,
        f"A=0.40:(QB={res_04['QB']:.5f}, QA={res_04['QA']:.5f}); A=0.80:(QB={res_08['QB']:.5f}, QA={res_08['QA']:.5f})",
    )

    # P3b: Broad Clifford plateau u(a) = A * (1 - exp(-sin^2(2a) / w^2)) at A = 3.5, w = 0.15 => W_2 < 0!
    A_p, w_p = 3.5, 0.15

    def u_pl(a):
        return A_p * (1.0 - np.exp(-((np.sin(2.0 * a) / w_p) ** 2)))

    def up_pl(a):
        z = np.sin(2.0 * a) / w_p
        dz = 2.0 * np.cos(2.0 * a) / w_p
        return A_p * (2.0 * z * dz) * np.exp(-(z**2))

    def upp_pl(a):
        z = np.sin(2.0 * a) / w_p
        dz = 2.0 * np.cos(2.0 * a) / w_p
        d2z = -4.0 * np.sin(2.0 * a) / w_p
        return A_p * (2.0 * (dz**2 + z * d2z) - 4.0 * (z**2) * (dz**2)) * np.exp(-(z**2))

    res_pl = eval_hopf_radial(u_pl, up_pl, upp_pl, n_quad=2400)
    ok_p3b = (
        res_pl["min_sup"] > 0.0
        and abs(res_pl["W3"] - 2.0 * math.pi**2) < 1e-9
        and abs(res_pl["W2"] - res_pl["W2_ibp"]) < 1e-9
        and res_pl["W2"] < -60.0
    )
    check(
        "P3b: Regime I broad Clifford plateau (A=3.5, w=0.15): real-analytic star-shaped sphere with W_2 < 0",
        ok_p3b,
        f"W_2={res_pl['W2']:.4f}, |W2-ibp|={abs(res_pl['W2']-res_pl['W2_ibp']):.1e}, |W3-2pi^2|={abs(res_pl['W3']-2*math.pi**2):.1e}",
    )
    return res_pl


# ---------------------------------------------------------------------------
# P4 & P5: Real-analytic closed smoothed hyperboloid+sphere G(r1, r2) = exp(-p F1) + exp(-p F2) - 1 = 0
# ---------------------------------------------------------------------------
def eval_smoothed_hyperboloid_sphere(c: float, L2: float, K_frac: float, R: float, p: float) -> dict:
    """
    Exact evaluation of the real-analytic closed embedded sphere
      G(r1, r2) = exp(-p F_1(r1, r2)) + exp(-p F_2(r1, r2)) - 1 = 0
    in Hopf coordinates (r1, r2) = (sqrt(x1^2+x2^2), sqrt(x3^2+x4^2)), where:
      h(t) = c^2 t - C_inf - K / (1 + t / L2),  h(1) = 0,
      F_1(r1, r2) = (r2^2 - h(r1^2)) / R^2,
      F_2(r1, r2) = 1 - (r1^2 + r2^2) / R^2.
    Integrates via monotonic r2 = r2_max sin(theta) with multi-panel Gauss-Legendre
    split cleanly around the exact corner theta_pk, and also checks exact endpoint
    (r2 = 0 and r1 = 0) values of support and sigma_1!
    """
    K = K_frac * (c**2) * (1.0 + 1.0 / L2)
    C_inf = (c**2) - K / (1.0 + 1.0 / L2)

    def eval_F12(r1, r2):
        t = r1 * r1
        q = 1.0 + t / L2
        h = (c**2) * t - C_inf - K / q
        hp = (c**2) + (K / L2) / (q * q)
        hpp = -2.0 * (K / (L2 * L2)) / (q * q * q)
        invR2 = 1.0 / (R * R)
        F1 = (r2 * r2 - h) * invR2
        F1x = (-2.0 * r1 * hp) * invR2
        F1y = (2.0 * r2) * invR2
        F1xx = (-2.0 * hp - 4.0 * t * hpp) * invR2
        F1xy = np.zeros_like(r1)
        F1yy = 2.0 * invR2 * np.ones_like(r1)
        F2 = 1.0 - (t + r2 * r2) * invR2
        F2x = (-2.0 * r1) * invR2
        F2y = (-2.0 * r2) * invR2
        F2xx = -2.0 * invR2 * np.ones_like(r1)
        F2xy = np.zeros_like(r1)
        F2yy = -2.0 * invR2 * np.ones_like(r1)
        return (F1, F1x, F1y, F1xx, F1xy, F1yy), (F2, F2x, F2y, F2xx, F2xy, F2yy)

    def G_lse(r1, r2):
        (F1, *_), (F2, *_) = eval_F12(r1, r2)
        a1 = -p * F1
        a2 = -p * F2
        m = np.maximum(a1, a2)
        return m + np.log(np.exp(a1 - m) + np.exp(a2 - m))

    # Exact top axis r2_max (at r1 = 0)
    lo, hi = 0.5 * R, R
    for _ in range(85):
        mid = 0.5 * (lo + hi)
        if G_lse(np.array([0.0]), np.array([mid]))[0] < 0.0:
            lo = mid
        else:
            hi = mid
    r2_max = 0.5 * (lo + hi)

    # Exact bottom axis r1_0 (at r2 = 0)
    lo, hi = 0.5, 2.0
    for _ in range(85):
        mid = 0.5 * (lo + hi)
        if G_lse(np.array([mid]), np.array([0.0]))[0] < 0.0:
            lo = mid
        else:
            hi = mid
    r1_0 = 0.5 * (lo + hi)

    # Exact endpoint checks via l'Hopital on G(r1, r2) = 0:
    # At (r1_0, 0): Gy = 0, Gx > 0, nu = (1, 0), sup = r1_0, k1 = 1/r1_0, ka = k2 = Gyy / Gx!
    # Check on circle G = x^2+y^2-R^2 at (R, 0): Gx = 2R, Gyy = 2 => ka = k2 = 1/R! Exact!
    (F1, F1x, F1y, F1xx, F1xy, F1yy), (F2, F2x, F2y, F2xx, F2xy, F2yy) = eval_F12(
        np.array([r1_0, 0.0]), np.array([0.0, r2_max])
    )
    e1_ep = np.exp(-p * F1)
    e2_ep = np.exp(-p * F2)
    Gx_ep = -p * (e1_ep * F1x + e2_ep * F2x)
    Gy_ep = -p * (e1_ep * F1y + e2_ep * F2y)
    Gxx_ep = p * p * (e1_ep * F1x * F1x + e2_ep * F2x * F2x) - p * (e1_ep * F1xx + e2_ep * F2xx)
    Gyy_ep = p * p * (e1_ep * F1y * F1y + e2_ep * F2y * F2y) - p * (e1_ep * F1yy + e2_ep * F2yy)

    # Bottom axis (r1_0, 0):
    ka_bot = float(Gyy_ep[0] / Gx_ep[0])
    s1_bot = float(1.0 / r1_0 + 2.0 * ka_bot)
    sup_bot = r1_0
    # Top axis (0, r2_max): Gx = 0, Gy > 0, nu = (0, 1), sup = r2_max, k2 = 1/r2_max, ka = k1 = Gxx / Gy!
    ka_top = float(Gxx_ep[1] / Gy_ep[1])
    s1_top = float(1.0 / r2_max + 2.0 * ka_top)
    sup_top = r2_max

    # Locate exact corner (F1 = F2 = log(2)/p)
    d_lvl = math.log(2.0) / p
    lo_t, hi_t = 1.0, R * R * (1.0 - 2.0 * d_lvl)
    for _ in range(85):
        mt = 0.5 * (lo_t + hi_t)
        hm = (c**2) * mt - C_inf - K / (1.0 + mt / L2)
        if R * R * (1.0 - 2.0 * d_lvl) - mt - hm > 0.0:
            lo_t = mt
        else:
            hi_t = mt
    r2_pk = math.sqrt(R * R * (1.0 - d_lvl) - 0.5 * (lo_t + hi_t))
    th_pk = math.asin(r2_pk / r2_max)
    w_c = min(0.1, 8.0 / p)
    breaks = sorted(
        set(
            [
                0.0,
                0.05,
                max(0.06, th_pk - 5.0 * w_c),
                max(0.07, th_pk - w_c),
                th_pk,
                min(0.5 * math.pi - 0.02, th_pk + w_c),
                min(0.5 * math.pi - 0.01, th_pk + 5.0 * w_c),
                0.5 * math.pi,
            ]
        )
    )

    th_list, wth_list = [], []
    for k in range(len(breaks) - 1):
        a0, b0 = breaks[k], breaks[k + 1]
        if b0 - a0 < 1e-12:
            continue
        x, w = np.polynomial.legendre.leggauss(80)
        th_list.append(0.5 * (a0 + b0) + 0.5 * (b0 - a0) * x)
        wth_list.append(0.5 * (b0 - a0) * w)
    th = np.concatenate(th_list)
    wth = np.concatenate(wth_list)
    r2 = r2_max * np.sin(th)
    dr2_dth = r2_max * np.cos(th)

    # Solve unique r1(r2) in (0, R) via bisection to 1e-15
    lo_r = np.zeros_like(r2)
    hi_r = np.full_like(r2, R)
    for _ in range(85):
        mid = 0.5 * (lo_r + hi_r)
        val = G_lse(mid, r2)
        lo_r = np.where(val < 0.0, mid, lo_r)
        hi_r = np.where(val >= 0.0, mid, hi_r)
    r1 = 0.5 * (lo_r + hi_r)

    (F1, F1x, F1y, F1xx, F1xy, F1yy), (F2, F2x, F2y, F2xx, F2xy, F2yy) = eval_F12(r1, r2)
    e1 = np.exp(-p * F1)
    e2 = np.exp(-p * F2)
    Gx = -p * (e1 * F1x + e2 * F2x)
    Gy = -p * (e1 * F1y + e2 * F2y)
    Gxx = p * p * (e1 * F1x * F1x + e2 * F2x * F2x) - p * (e1 * F1xx + e2 * F2xx)
    Gxy = p * p * (e1 * F1x * F1y + e2 * F2x * F2y) - p * (e1 * F1xy + e2 * F2xy)
    Gyy = p * p * (e1 * F1y * F1y + e2 * F2y * F2y) - p * (e1 * F1yy + e2 * F2yy)

    gnorm = np.hypot(Gx, Gy)
    nu1 = Gx / gnorm
    nu2 = Gy / gnorm
    sup = r1 * nu1 + r2 * nu2
    ka = (Gxx * (Gy**2) - 2.0 * Gxy * Gx * Gy + Gyy * (Gx**2)) / (gnorm**3)
    k1 = nu1 / r1
    k2 = nu2 / r2
    s1 = ka + k1 + k2
    s2 = ka * (k1 + k2) + k1 * k2
    s3 = ka * k1 * k2

    ds_dth = dr2_dth / nu1
    dV_dth = 4.0 * (math.pi**2) * r1 * r2 * ds_dth

    V = (math.pi**2) * float(np.sum(wth * r1 * r2 * sup * ds_dth))
    W0 = float(np.sum(wth * dV_dth))
    W1 = float(np.sum(wth * s1 * dV_dth))
    W2 = float(np.sum(wth * s2 * dV_dth))
    W3 = float(np.sum(wth * s3 * dV_dth))
    W2_ibp = 4.0 * (math.pi**2) * (r1_0 + r2_max - float(np.sum(wth * nu1 * nu2 * ds_dth)))
    QA = (W2**4) / (2592.0 * (math.pi**6) * V)
    QB = (W2**3) / (108.0 * (math.pi**4) * W0)

    return {
        "V": V,
        "W0": W0,
        "W1": W1,
        "W2": W2,
        "W2_ibp": W2_ibp,
        "W3": W3,
        "QA": QA,
        "QB": QB,
        "min_sup": min(float(np.min(sup)), sup_bot, sup_top),
        "min_s1": min(float(np.min(s1)), s1_bot, s1_top),
        "min_s2": float(np.min(s2)),
        "s1_axes": (s1_bot, s1_top),
    }


def run_p4_p5_mean_convex() -> dict:
    # P4: Regime IIa — strictly star-shaped, strictly mean-convex, non-2-convex refuting Formulation B!
    r10 = eval_smoothed_hyperboloid_sphere(c=1.15, L2=0.40, K_frac=0.90, R=10.0, p=30.0)
    r40 = eval_smoothed_hyperboloid_sphere(c=1.15, L2=0.40, K_frac=0.90, R=40.0, p=120.0)

    def ok_p4_single(res, qb_cap):
        return (
            res["min_sup"] > 0.002
            and res["min_s1"] > 0.003
            and res["min_s2"] < -0.70
            and abs(res["W3"] - 2.0 * math.pi**2) < 1e-11
            and abs(res["W2"] - res["W2_ibp"]) / res["W2"] < 1e-12
            and res["QB"] < qb_cap
            and res["QA"] > 1.25
        )

    check(
        "P4: Regime IIa REFUTATION of Formulation B: real-analytic star-shaped mean-convex sphere (R=10 & R=40)",
        ok_p4_single(r10, 0.91) and ok_p4_single(r40, 0.84) and r40["QB"] < r10["QB"],
        f"R=10:(QB={r10['QB']:.6f}, QA={r10['QA']:.4f}, min_sup={r10['min_sup']:.4f}, min_s1={r10['min_s1']:.5f}); "
        f"R=40:(QB={r40['QB']:.6f}, QA={r40['QA']:.4f}, |W3-2pi^2|={abs(r40['W3']-2*math.pi**2):.1e})",
    )

    # P5: Non-star-shaped strictly mean-convex sphere refuting BOTH Formulations A and B!
    r_ns = eval_smoothed_hyperboloid_sphere(c=1.005, L2=5.0, K_frac=12.0, R=120.0, p=300.0)
    ok_p5 = (
        r_ns["min_s1"] > 5e-5
        and r_ns["min_sup"] < -0.5
        and r_ns["min_s2"] < -0.5
        and abs(r_ns["W3"] - 2.0 * math.pi**2) < 1e-11
        and abs(r_ns["W2"] - r_ns["W2_ibp"]) / r_ns["W2"] < 1e-12
        and r_ns["QB"] < 0.71
        and r_ns["QA"] < 0.985
    )
    check(
        "P5: Non-star-shaped strictly mean-convex sphere refutes BOTH Formulation B and Formulation A",
        ok_p5,
        f"QB={r_ns['QB']:.6f}, QA={r_ns['QA']:.6f}, min_s1={r_ns['min_s1']:.6f}, min_sup={r_ns['min_sup']:.4f}, "
        f"|W2-ibp|/W2={abs(r_ns['W2']-r_ns['W2_ibp'])/r_ns['W2']:.1e}, |W3-2pi^2|={abs(r_ns['W3']-2*math.pi**2):.1e}",
    )
    return r40


# ---------------------------------------------------------------------------
# P6 & C2: Regime IIb verification (R = 2 sigma_2 > 0 across rank-two seams => automatic 2-convexity)
# ---------------------------------------------------------------------------
def run_p6_regime_IIb() -> None:
    eps = 0.25  # exact waist values: r=3/4, k_chi = -4/9, k_perp = 4/3, sigma_1 = 20/9, sigma_2 = 16/27 > 0!
    x, w = np.polynomial.legendre.leggauss(601)  # odd order => chi = pi/2 (x = 0) is an exact node
    chi = 0.5 * math.pi * (x + 1.0)
    wc = 0.5 * math.pi * w
    r = 1.0 + eps * np.cos(2.0 * chi)
    rp = -2.0 * eps * np.sin(2.0 * chi)
    rpp = -4.0 * eps * np.cos(2.0 * chi)
    s2_sp = r**2 + rp**2
    s = np.sqrt(s2_sp)
    psi = chi - np.arctan2(rp, r)
    dpsi = (r**2 + 2.0 * rp**2 - r * rpp) / s2_sp
    kc = dpsi / s
    kp = np.sin(psi) / (r * np.sin(chi))
    dV = 4.0 * math.pi * (r**2) * (np.sin(chi) ** 2) * s

    s1 = kc + 2.0 * kp
    sig2 = 2.0 * kc * kp + kp**2
    detK = kc * (kp**2)

    # Check exact algebraic identity sigma_1^2 - |K|^2 - 2 sigma_2 == 0 and T_1(K) > 0 everywhere!
    K_norm2 = kc**2 + 2.0 * (kp**2)
    alg_err = float(np.max(np.abs(s1**2 - K_norm2 - 2.0 * sig2)))
    # Eigenvalues of T_1(K) = sigma_1 I - K are (2 kp, kc + kp, kc + kp):
    min_T1 = float(min(np.min(2.0 * kp), np.min(kc + kp)))

    # Compute functionals
    V = math.pi * float(np.sum(wc * (r**4) * (np.sin(chi) ** 2)))
    W0 = float(np.sum(wc * dV))
    W2 = float(np.sum(wc * sig2 * dV))
    W3 = float(np.sum(wc * detK * dV))
    QA = (W2**4) / (2592.0 * (math.pi**6) * V)
    QB = (W2**3) / (108.0 * (math.pi**4) * W0)

    # Discontinuous sign-flipped operator tilde_K = sgn(det K) K:
    s1_tilde = np.sign(detK) * s1
    waist_idx = len(chi) // 2

    # Check waist values at chi = pi/2 against exact rationals (-4/9, 4/3, 20/9, 16/27) to 1e-12
    waist_ok = (
        abs(float(np.min(kc)) - (-4.0 / 9.0)) < 1e-12
        and abs(float(np.min(s1)) - (20.0 / 9.0)) < 1e-12
        and abs(float(np.min(sig2)) - (16.0 / 27.0)) < 1e-12
    )
    ok_p6 = (
        float(np.min(kc)) < -0.4
        and float(np.min(sig2)) > 0.5
        and float(np.min(s1)) > 2.0
        and min_T1 > 0.8
        and alg_err < 1e-13
        and waist_ok
        and abs(W3 - 2.0 * math.pi**2) < 1e-11
        and QB > 1.0
        and QA > 1.0
    )
    check(
        "P6: Regime IIb R > 0 folded funnel (eps=0.25): crosses seam (min_kc=-4/9) yet smooth K is strictly 2-convex",
        ok_p6,
        f"min_kc={np.min(kc):.6f}, min_s2={np.min(sig2):.6f}, min_s1(K)={np.min(s1):.6f}, min_T1={min_T1:.6f}, QB={QB:.5f}",
    )
    check(
        "C2 [control]: Sign-flipped tilde_K = sgn(det K) K gives false sigma_1(tilde_K) < 0 on U_- funnel (-20/9 at waist)",
        abs(float(s1_tilde[waist_idx]) - (-20.0 / 9.0)) < 1e-12
        and float(np.min(s1_tilde)) < -2.6
        and float(np.min(s1)) > 2.2,
        f"waist_s1(tilde_K)={s1_tilde[waist_idx]:.6f}, min_s1(tilde_K)={np.min(s1_tilde):.4f} vs min_s1(K)={np.min(s1):.6f}",
    )


# ---------------------------------------------------------------------------
# P7: Local quadratic stability & 4D non-symmetric Regime IIa benchmark
# ---------------------------------------------------------------------------
def run_p7_local_and_nonsym() -> None:
    # Local stability around S^3(1) at A = 0.03 in zonal (cos 2chi) and Hopf (-cos 4a) modes
    r_z = eval_so3_zonal(
        lambda c: 0.03 * np.cos(2.0 * c),
        lambda c: -0.06 * np.sin(2.0 * c),
        lambda c: -0.12 * np.cos(2.0 * c),
        n_quad=400,
    )
    r_h = eval_hopf_radial(
        lambda a: -0.03 * np.cos(4.0 * a),
        lambda a: 0.12 * np.sin(4.0 * a),
        lambda a: 0.48 * np.cos(4.0 * a),
        n_quad=400,
    )

    # Full 3D non-symmetric radial graph U(x) = A * x0 * x1 * x2 on S^3 (A = 0.03 local & A = 1.0 Regime IIa)
    nc, nt, np_ = 18, 16, 32
    xc, wc = np.polynomial.legendre.leggauss(nc)
    chi = 0.5 * math.pi * (xc + 1.0)
    w_chi = 0.5 * math.pi * wc * (np.sin(chi) ** 2)
    xt, wt = np.polynomial.legendre.leggauss(nt)
    th = 0.5 * math.pi * (xt + 1.0)
    w_th = 0.5 * math.pi * wt * np.sin(th)
    phi = np.linspace(0.0, 2.0 * math.pi, np_, endpoint=False)
    w_ph = (2.0 * math.pi / np_) * np.ones(np_)
    W = np.empty((nc, nt, np_, 4))
    sc, cc = np.sin(chi), np.cos(chi)
    st, ct = np.sin(th), np.cos(th)
    sp_, cp = np.sin(phi), np.cos(phi)
    W[..., 0] = sc[:, None, None] * st[None, :, None] * cp[None, None, :]
    W[..., 1] = sc[:, None, None] * st[None, :, None] * sp_[None, None, :]
    W[..., 2] = sc[:, None, None] * ct[None, :, None]
    W[..., 3] = cc[:, None, None]
    W = W.reshape(-1, 4)
    WT = (w_chi[:, None, None] * w_th[None, :, None] * w_ph[None, None, :]).reshape(-1)
    I4 = np.eye(4)[None, :, :]
    P = I4 - W[:, :, None] * W[:, None, :]

    def eval_cubic(A_c):
        x0, x1, x2 = W[:, 0], W[:, 1], W[:, 2]
        N = len(W)
        U = A_c * x0 * x1 * x2
        G = A_c * np.stack([x1 * x2, x0 * x2, x0 * x1, np.zeros(N)], axis=1)
        H = np.zeros((N, 4, 4))
        H[:, 0, 1] = H[:, 1, 0] = A_c * x2
        H[:, 0, 2] = H[:, 2, 0] = A_c * x1
        H[:, 1, 2] = H[:, 2, 1] = A_c * x0
        r = np.exp(U)
        wG = np.sum(W * G, axis=1)
        gu = G - wG[:, None] * W
        v = np.sqrt(1.0 + np.sum(gu * gu, axis=1))
        Hess = np.einsum("nij,njk,nkl->nil", P, H - wG[:, None, None] * I4, P)
        Ginv = P - (gu[:, :, None] * gu[:, None, :]) / (v**2)[:, None, None]
        K4 = (P - np.einsum("nij,njk->nik", Ginv, Hess)) / (r * v)[:, None, None]
        p1 = np.einsum("nii->n", K4)
        K4_2 = np.einsum("nij,njk->nik", K4, K4)
        p2 = np.einsum("nii->n", K4_2)
        p3 = np.einsum("nij,nji->n", K4_2, K4)
        s1 = p1
        s2 = 0.5 * (p1**2 - p2)
        s3 = (p1**3 - 3.0 * p1 * p2 + 2.0 * p3) / 6.0
        dV = (r**3) * v * WT
        V = 0.25 * float(np.sum((r**4) * WT))
        W0 = float(np.sum(dV))
        W2 = float(np.sum(s2 * dV))
        W3 = float(np.sum(s3 * dV))
        return {
            "QA": (W2**4) / (2592.0 * (math.pi**6) * V),
            "QB": (W2**3) / (108.0 * (math.pi**4) * W0),
            "W3": W3,
            "min_s1": float(np.min(s1)),
            "min_s2": float(np.min(s2)),
        }

    r_c03 = eval_cubic(0.03)
    r_c10 = eval_cubic(1.00)
    ok_p7 = (
        r_z["QB"] > 1.0
        and r_z["QA"] > 1.0
        and r_h["QB"] > 1.0
        and r_h["QA"] > 1.0
        and r_c03["QB"] > 1.0
        and r_c03["QA"] > 1.0
        and abs(r_c10["W3"] - 2.0 * math.pi**2) < 1e-4
        and r_c10["min_s1"] > 0.2
        and r_c10["min_s2"] < -0.1
        and r_c10["QB"] > 1.0
        and r_c10["QA"] > 1.0
    )
    check(
        "P7: Local quadratic stability (zonal, Hopf, cubic at A=0.03) & non-symmetric 4D Regime IIa benchmark (A=1.0)",
        ok_p7,
        f"local_QBs=({r_z['QB']:.6f}, {r_h['QB']:.6f}, {r_c03['QB']:.6f}); "
        f"cubic_1.0:(min_s1={r_c10['min_s1']:.3f}, min_s2={r_c10['min_s2']:.3f}, QB={r_c10['QB']:.5f}, QA={r_c10['QA']:.5f})",
    )


def main() -> int:
    print("=== test_3048_m7_starshaped_sigma2_landscape.py ===")
    run_p1_symbolic()
    run_p2_so3_wall()
    res_pl = run_p3_regime_I()
    res_r40 = run_p4_p5_mean_convex()
    run_p6_regime_IIb()
    run_p7_local_and_nonsym()

    # C3 [control]: Direct refutation failure summary
    qb_deficit = 1.0 - res_r40["QB"]
    check(
        "C3 [control]: Formulation B fails by >15% in Regime IIa (star-shaped mean-convex) & W_2 < -60 in Regime I",
        qb_deficit > 0.15 and res_pl["W2"] < -60.0,
        f"Regime_IIa_QB={res_r40['QB']:.6f} (deficit={100*qb_deficit:.2f}%), Regime_I_W2={res_pl['W2']:.2f}",
    )

    print(f"\nSUMMARY: {PASS_COUNT} PASS, {FAIL_COUNT} FAIL")
    return 0 if FAIL_COUNT == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
