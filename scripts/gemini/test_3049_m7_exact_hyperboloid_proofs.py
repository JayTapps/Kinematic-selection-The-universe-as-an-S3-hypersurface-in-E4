#!/usr/bin/env python3
"""
test_3049_m7_exact_hyperboloid_proofs.py

Exact symbolic and algebraic certificates for M7 (The total scalar curvature
quermassintegral inequalities on non-convex hypersurfaces of Euclidean four-space):
eliminates all numerical dependence from the proofs of Theorems 4.1, 4.3, and 5.1.

Pre-registered claims (all verified in exact symbolic / rational arithmetic in SymPy,
with zero nsimplify):
  P1: Regime IIa rational hyperboloid (c, L^2, K_frac) = (23/20, 2/5, 9/10):
        - h(1) = 0, h(0) < 0, C_inf = 529/4000 > 0, and h'(t) > 0 for all t >= 0;
        - exact star-shapedness numerator t h'(t) - h(t) = C_inf + K(1+2t/L^2)/(1+t/L^2)^2 > 0
          for all t >= 1;
        - exact integer polynomial numerator P_IIa(s) of sigma_1(H) D^3 in s = t - 1 >= 0
          satisfies P_IIa(0) > 0, leading coeff > 0, and Sturm real-root count on [0, oo) == 0,
          proving sigma_1(H)(t) > 0 strictly for ALL t >= 1;
        - exact vertex scalar curvature sigma_2(H)(t=1) is strictly negative (non-2-convex).
  P2: Non-star-shaped mean-convex rational hyperboloid (c, L^2, K_frac) = (201/200, 5, 12):
        - h(1) = 0, h(0) < 0, C_inf < 0 (strictly non-star-shaped for large t), h'(t) > 0 on [0, oo);
        - exact integer polynomial numerator P_ns(s) of sigma_1(H) D^3 in s = t - 1 >= 0
          satisfies P_ns(0) > 0, leading coeff > 0, and Sturm real-root count on [0, oo) == 0,
          proving sigma_1(H)(t) > 0 strictly for ALL t >= 1;
        - exact vertex scalar curvature sigma_2(H)(t=1) < 0.
  P3: Coordinate-free R^4 log-sum-exp smoothing mean-curvature identity & corner-jump bridge:
        - for G = exp(-p F_1) + exp(-p F_2) - 1 = 0 (u_1 + u_2 = 1) with arbitrary gradients
          N_i = -grad F_i in R^4 and symmetric 4x4 Hessians H_i = Hess(-F_i),
          div(grad G / |grad G|) == p * u_1 u_2 |N_1 ^ N_2|^2 / |N|^3
                                    + (u_1/|N|) tr((I - nu nu^T) H_1)
                                    + (u_2/|N|) tr((I - nu nu^T) H_2)
          identically (with |N_1 ^ N_2|^2 = |N_1|^2 |N_2|^2 - (N_1 . N_2)^2);
        - exact Hopf cone + spherical cap + corner-ridge sum matches Lemma 3.1's limit
          4 pi^2 R (1 + sin(a0) cos(a0) - (1/2) cos^2(a0)) identically.
  P4: Exact rational asymptotic cone+cap quotients Q_B^asymp(c) and Q_A^asymp(c):
        - at c = 1 (minimal Clifford cone limit): Q_B^asymp(1) == 25/36 < 1, Q_A^asymp(1) == 625/648 < 1;
        - at c = 23/20 (Theorem 4.1): exact rationals satisfy Q_B^asymp(23/20) < 1 < Q_A^asymp(23/20);
        - at c = 201/200 (Theorem 4.3): exact rationals satisfy Q_B^asymp(201/200) < 1 and Q_A^asymp(201/200) < 1.
  P5: Exact algebraic certificates for Regime IIb (Theorem 5.1 & Remark 5.2):
        - for any 3x3 diagonal K = diag(k1, k2, k3), sigma_1^2 - |K|^2 - 2 sigma_2 == 0;
        - on the subspace {nabla_m sigma_2 = 0} with sigma_1 > 0 and sigma_2 >= 0, the diagonal-derivative
          quadratic form Q = sum a_i^2 - (sum a_i)^2 (eliminating a_3 via w_3 = k1+k2 > 0) has matrix M
          satisfying M_00 = 2 w_1 / w_3 >= 0, M_11 = 2 w_2 / w_3 >= 0, and det(M) = 4 sigma_2 / w_3^2 >= 0,
          proving |nabla K|^2 - |nabla sigma_1|^2 >= 0 at any critical point of sigma_2 with sigma_1 > 0, sigma_2 >= 0;
        - exact waist curvatures of r(chi) = 1 + (1/4) cos(2 chi) at chi = pi/2:
          k_chi = -4/9, k_perp = 4/3, sigma_1 = 20/9, sigma_2 = 16/27 > 0, det K = -64/81 < 0.
  P6 (added at Claude's merge, 9 December 2026): the two slopes quoted in Remark 4.2 and Open Problem 1.
        - c_A, where Q_A^asymp(c) = (16/81)(c^2+c+1/2)^4/(1+c^2)^3 crosses 1, is the unique real root
          > 1 of 81(1+c^2)^3 - 16(c^2+c+1/2)^4, isolated exactly in (1.0203, 1.0205);
        - c_min [numerical]: the minimal (sigma_1 = 0) SO(2)xSO(2) profile through the vertex (1, 0)
          stops being star-shaped where its tangent turns radial, at slope rho_2/rho_1 in
          (1.0886, 1.0889); there Q_B^asymp < 1 < Q_A^asymp, and c_min > c_A.

Pre-registered failing controls:
  C1 [control]: Sub-minimal cone c = 19/20 < 1 with mean-convex vertex (L^2 = 5, K_frac = 12,
      so h'(1) = 1083/400 > 2 and P(0) > 0) FAILS global mean-convexity on (0, oo) (P has a
      unique positive real root and LC < 0).
      First-run note: the initial C1 parameter choice (19/20, 2/5, 9/10) already had h'(1) < 2
      (so P(s) < 0 for all s >= 0 with 0 positive roots, overlapping C2); re-posed to (19/20, 5, 12)
      so C1 cleanly isolates the asymptotic cone barrier c > 1 with P(0) > 0.
  C2 [control]: Insufficient vertex slope K_frac = 1/2 (c = 23/20, L^2 = 2/5) has h'(1) < 2 and
      FAILS mean-convexity at the vertex (P(0) < 0).
  C3 [control]: Steep cone c = 2 FAILS to refute Formulation B (exact rational Q_B^asymp(2) > 1).
"""

import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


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


def build_hyperboloid_poly(c_val: sp.Rational, L2_val: sp.Rational, Kfrac_val: sp.Rational):
    """Return exact symbolic objects for h(t) = c^2 t - C_inf - K/(1 + t/L^2) and P(s) (s = t - 1)."""
    t, s = sp.symbols("t s", real=True)
    K_val = Kfrac_val * c_val**2 * (1 + 1 / L2_val)
    C_inf = (1 - Kfrac_val) * c_val**2
    q = 1 + t / L2_val
    h = c_val**2 * t - C_inf - K_val / q
    hp = sp.diff(h, t)
    hpp = sp.diff(h, t, 2)

    # Exact sigma_1(H) * D^3 = t hp^2 (hp - 2) + h (2 hp - 1) + 2 t hpp h
    s1_D3 = sp.together(t * hp**2 * (hp - 2) + h * (2 * hp - 1) + 2 * t * hpp * h)
    num_t, den_t = sp.fraction(s1_D3)
    # Substitute t = 1 + s and scale to a primitive integer polynomial with positive denominator at s >= 0
    num_s_rat = sp.expand(num_t.subs(t, 1 + s))
    den_s_rat = sp.expand(den_t.subs(t, 1 + s))
    # Verify denominator is strictly positive for all s >= 0 (it is a positive constant times (L2 + 1 + s)^6)
    den_at_0 = den_s_rat.subs(s, 0)
    if den_at_0 < 0:
        num_s_rat = -num_s_rat
        den_s_rat = -den_s_rat
    poly_num = sp.Poly(num_s_rat, s)
    # Clear rational denominators to obtain an exact integer polynomial
    lcm_den = sp.ilcm(*[sp.fraction(sp.Rational(cf))[1] for cf in poly_num.all_coeffs()])
    P_int = sp.Poly(sp.expand(num_s_rat * lcm_den), s, domain="ZZ")

    # Exact vertex scalar curvature sigma_2(H)(t = 1):
    # On rho_2^2 = h(rho_1^2), outward normal is N_1 = (2 r1 h', -2 r2), |N_1| = 2 D.
    # At vertex (r1, r2) = (1, 0): D = h'(1), nu = (1, 0), k_1 = 1/r1 = 1,
    # and by l'Hopital k_alpha = k_2 = -1/h'(1) (wait: verify exact sign from F_1 = r2^2 - h(r1^2)!).
    # Let's compute k_1, k_2, k_alpha at (r1, r2) = (1, 0) directly from F_1 = r2^2 - h(r1^2) = 0
    # with outward normal N_1 = -grad F_1 = (2 r1 h', -2 r2):
    # At r1 = 1, r2 = 0: N_1 = (2 h'(1), 0), |N_1| = 2 h'(1) > 0, nu = (1, 0),
    # Hess(-F_1) = diag(2 h' + 4 t h'', -2) in (r1, r2), and in the r2-plane (dim 2) each
    # principal curvature is (-2) / (2 h'(1)) = -1 / h'(1)!
    # Check: sigma_1(1, 0) = k_1 + k_2 + k_alpha = 1 - 2/h'(1) = (h'(1) - 2)/h'(1)!!
    # Matches s1_D3 / D^3 at t = 1 (h = 0, D = h'(1)): (h'(1)^2 (h'(1) - 2)) / h'(1)^3 = (h'(1) - 2)/h'(1)!!
    hp1 = sp.simplify(hp.subs(t, 1))
    k1_v = sp.Rational(1)
    k2_v = -1 / hp1
    ka_v = -1 / hp1
    s1_v = sp.simplify(k1_v + k2_v + ka_v)
    s2_v = sp.simplify(k1_v * k2_v + k1_v * ka_v + k2_v * ka_v)

    # Verify star-shapedness identity t h'(t) - h(t) == C_inf + K (1 + 2 t / L^2) / (1 + t / L^2)^2
    sup_num = sp.simplify((t * hp - h) - (C_inf + K_val * (1 + 2 * t / L2_val) / q**2))

    return {
        "t": t,
        "s": s,
        "K": K_val,
        "C_inf": C_inf,
        "h": h,
        "hp": hp,
        "hpp": hpp,
        "h0": sp.simplify(h.subs(t, 0)),
        "h1": sp.simplify(h.subs(t, 1)),
        "hp1": hp1,
        "s1_v": s1_v,
        "s2_v": s2_v,
        "sup_diff": sup_num,
        "P_int": P_int,
        "den_s": den_s_rat,
    }


def run_p1_p2_controls() -> None:
    # P1: Regime IIa (c = 23/20, L^2 = 2/5, K_frac = 9/10)
    d1 = build_hyperboloid_poly(sp.Rational(23, 20), sp.Rational(2, 5), sp.Rational(9, 10))
    P1 = d1["P_int"]
    roots_1 = P1.count_roots(0, sp.oo)
    # Check denominator has no roots on [0, oo) and is positive at s = 0
    den1_poly = sp.Poly(d1["den_s"], d1["s"])
    den1_roots = den1_poly.count_roots(0, sp.oo)
    ok_p1 = (
        d1["h1"] == 0
        and d1["h0"] < 0
        and d1["C_inf"] == sp.Rational(529, 4000)
        and d1["C_inf"] > 0
        and d1["K"] > 0
        and d1["sup_diff"] == 0
        and d1["hp1"] > 2
        and P1.eval(0) > 0
        and P1.LC() > 0
        and roots_1 == 0
        and den1_poly.eval(0) > 0
        and den1_roots == 0
        and d1["s2_v"] < 0
    )
    check(
        "P1 [symbolic/Sturm]: Regime IIa hyperboloid (23/20, 2/5, 9/10) has sigma_1 > 0 for ALL t >= 1, <X,nu> > 0, sigma_2(1) < 0",
        ok_p1,
        f"deg(P)={P1.degree()}, roots_on_[0,oo)={roots_1}, h'(1)={d1['hp1']}={float(d1['hp1']):.4f}, "
        f"sigma_2(1)={d1['s2_v']}={float(d1['s2_v']):.4f}",
    )

    # P2: Non-star-shaped mean-convex (c = 201/200, L^2 = 5, K_frac = 12)
    d2 = build_hyperboloid_poly(sp.Rational(201, 200), sp.Rational(5), sp.Rational(12))
    P2 = d2["P_int"]
    roots_2 = P2.count_roots(0, sp.oo)
    den2_poly = sp.Poly(d2["den_s"], d2["s"])
    den2_roots = den2_poly.count_roots(0, sp.oo)
    ok_p2 = (
        d2["h1"] == 0
        and d2["h0"] < 0
        and d2["C_inf"] < 0
        and d2["K"] > 0
        and d2["sup_diff"] == 0
        and d2["hp1"] > 2
        and P2.eval(0) > 0
        and P2.LC() > 0
        and roots_2 == 0
        and den2_poly.eval(0) > 0
        and den2_roots == 0
        and d2["s2_v"] < 0
    )
    check(
        "P2 [symbolic/Sturm]: Non-star-shaped hyperboloid (201/200, 5, 12) has sigma_1 > 0 for ALL t >= 1, C_inf < 0, sigma_2(1) < 0",
        ok_p2,
        f"deg(P)={P2.degree()}, roots_on_[0,oo)={roots_2}, C_inf={d2['C_inf']}={float(d2['C_inf']):.4f}, "
        f"h'(1)={d2['hp1']}={float(d2['hp1']):.4f}, sigma_2(1)={d2['s2_v']}={float(d2['s2_v']):.4f}",
    )

    # C1 [control]: Sub-minimal cone c = 19/20 < 1 with positive vertex slope fails global mean-convexity
    dc1 = build_hyperboloid_poly(sp.Rational(19, 20), sp.Rational(5), sp.Rational(12))
    roots_c1 = dc1["P_int"].count_roots(0, sp.oo)
    check(
        "C1 [control]: Sub-minimal cone c = 19/20 < 1 (with P(0) > 0) FAILS global mean-convexity on (0, oo)",
        dc1["hp1"] > 2 and dc1["P_int"].eval(0) > 0 and roots_c1 >= 1 and dc1["P_int"].LC() < 0,
        f"h'(1)={dc1['hp1']}, P(0)>0, roots_on_[0,oo)={roots_c1}, LC={dc1['P_int'].LC()}",
    )

    # C2 [control]: Insufficient vertex slope K_frac = 1/2 fails mean-convexity at vertex t = 1
    dc2 = build_hyperboloid_poly(sp.Rational(23, 20), sp.Rational(2, 5), sp.Rational(1, 2))
    check(
        "C2 [control]: Vertex slope h'(1) < 2 (K_frac = 1/2) FAILS mean-convexity at vertex (P(0) < 0)",
        dc2["hp1"] < 2 and dc2["P_int"].eval(0) < 0,
        f"h'(1)={dc2['hp1']}={float(dc2['hp1']):.4f} < 2, P(0)={dc2['P_int'].eval(0)}",
    )


def run_p3_lse_and_corner() -> None:
    # Coordinate-free R^4 identity for G = exp(-p F_1) + exp(-p F_2) - 1 = 0 (u_1 + u_2 = 1):
    # grad G = p N, N = u_1 N_1 + u_2 N_2, nu = N / |N|,
    # Hess G = p^2 (u_1 N_1 N_1^T + u_2 N_2 N_2^T) + p (u_1 H_1 + u_2 H_2).
    # div(grad G / |grad G|) = (1/|grad G|) tr((I - nu nu^T) Hess G).
    p, u1 = sp.symbols("p u1", positive=True)
    u2 = 1 - u1
    N1 = sp.Matrix(sp.symbols("a1:5", real=True))
    N2 = sp.Matrix(sp.symbols("b1:5", real=True))
    # Generic symmetric 4x4 Hessians H1, H2
    h1_vars = sp.symbols("h0:10", real=True)
    h2_vars = sp.symbols("k0:10", real=True)
    H1 = sp.zeros(4, 4)
    H2 = sp.zeros(4, 4)
    idx = 0
    for i in range(4):
        for j in range(i, 4):
            H1[i, j] = H1[j, i] = h1_vars[idx]
            H2[i, j] = H2[j, i] = h2_vars[idx]
            idx += 1

    N = u1 * N1 + u2 * N2
    N_norm2 = (N.T * N)[0]
    I4 = sp.eye(4)
    # Multiply through by |N|^3 to keep everything pure polynomial arithmetic:
    # |N|^3 * (1 / (p |N|)) * tr((I - N N^T / |N|^2) * Hess G)
    #   = (1/p) * tr((|N|^2 I - N N^T) * Hess G)
    P_proj_scaled = N_norm2 * I4 - N * N.T
    Hess_G = p**2 * (u1 * (N1 * N1.T) + u2 * (N2 * N2.T)) + p * (u1 * H1 + u2 * H2)
    lhs_scaled = sp.expand((P_proj_scaled * Hess_G).trace() / p)

    wedge2 = (N1.T * N1)[0] * (N2.T * N2)[0] - (N1.T * N2)[0] ** 2
    rhs_scaled = sp.expand(
        p * u1 * u2 * wedge2
        + u1 * (P_proj_scaled * H1).trace()
        + u2 * (P_proj_scaled * H2).trace()
    )
    diff_lse = sp.expand(lhs_scaled - rhs_scaled)

    # Also verify exact Hopf cone + spherical cap + corner-ridge sum matches Lemma 3.1's limit:
    a0, R = sp.symbols("a0 R", positive=True)
    W2_cone = -4 * sp.pi**2 * R * sp.sin(a0) * sp.cos(a0)
    W2_cap = 6 * sp.pi**2 * R * sp.cos(a0) ** 2
    # Corner ridge: psi turns from psi_1 = a0 - pi/2 (sin = -cos a0, cos = sin a0) to psi_2 = a0
    r1_star = R * sp.cos(a0)
    r2_star = R * sp.sin(a0)
    dW2_corner = 4 * sp.pi**2 * (
        r2_star * (sp.sin(a0) - (-sp.cos(a0))) - r1_star * (sp.cos(a0) - sp.sin(a0))
    )
    W2_ibp_lim = 4 * sp.pi**2 * R * (1 + sp.sin(a0) * sp.cos(a0) - sp.Rational(1, 2) * sp.cos(a0) ** 2)
    diff_corner = sp.trigsimp(W2_cone + W2_cap + dW2_corner - W2_ibp_lim)

    check(
        "P3 [symbolic]: Coordinate-free R^4 log-sum-exp mean-curvature identity & Hopf corner-ridge sum",
        diff_lse == 0 and diff_corner == 0,
        f"lse_diff={diff_lse}, corner_diff={diff_corner}",
    )


def run_p4_asymptotic_rationals() -> None:
    c = sp.Symbol("c", positive=True)
    # sin(a0) = c / sqrt(1+c^2), cos(a0) = 1 / sqrt(1+c^2)
    # W2 / (4 pi^2 R) = 1 + sin(a0) cos(a0) - (1/2) cos^2(a0) = 1 + (c - 1/2)/(1 + c^2)
    # W0 / (pi^2 R^3) = (4/3) sin(a0) cos(a0) + 2 cos^2(a0)   = ((4/3) c + 2)/(1 + c^2)
    # V  / ((pi^2/2) R^4) = cos^2(a0)                         = 1/(1 + c^2)
    # Verify W0_cone + W0_cap and V_cone_region explicitly by exact integration:
    R = sp.Symbol("R", positive=True)
    s, al = sp.symbols("s al", positive=True)
    sin_a0 = c / sp.sqrt(1 + c**2)
    cos_a0 = 1 / sp.sqrt(1 + c**2)
    W0_cone = sp.integrate(4 * sp.pi**2 * (s * cos_a0) * (s * sin_a0), (s, 0, R))
    W0_cap = sp.integrate(4 * sp.pi**2 * R**3 * sp.sin(al) * sp.cos(al), (al, sp.atan(c), sp.pi / 2))
    V_region = sp.integrate(sp.pi**2 * R**4 * sp.sin(al) * sp.cos(al), (al, sp.atan(c), sp.pi / 2))

    W2_expr = 4 * sp.pi**2 * R * (1 + (c - sp.Rational(1, 2)) / (1 + c**2))
    W0_expr = sp.simplify(W0_cone + W0_cap)
    V_expr = sp.simplify(V_region)

    W0_expected = sp.pi**2 * R**3 * (sp.Rational(4, 3) * c + 2) / (1 + c**2)
    V_expected = sp.Rational(1, 2) * sp.pi**2 * R**4 / (1 + c**2)

    QB_c = sp.simplify(W2_expr**3 / (108 * sp.pi**4 * W0_expr))
    QA_c = sp.simplify(W2_expr**4 / (2592 * sp.pi**6 * V_expr))

    QB_1 = sp.simplify(QB_c.subs(c, 1))
    QA_1 = sp.simplify(QA_c.subs(c, 1))
    QB_iia = sp.simplify(QB_c.subs(c, sp.Rational(23, 20)))
    QA_iia = sp.simplify(QA_c.subs(c, sp.Rational(23, 20)))
    QB_ns = sp.simplify(QB_c.subs(c, sp.Rational(201, 200)))
    QA_ns = sp.simplify(QA_c.subs(c, sp.Rational(201, 200)))
    QB_steep = sp.simplify(QB_c.subs(c, 2))

    ok_p4 = (
        sp.simplify(W0_expr - W0_expected) == 0
        and sp.simplify(V_expr - V_expected) == 0
        and QB_1 == sp.Rational(25, 36)
        and QA_1 == sp.Rational(625, 648)
        and QB_iia < 1
        and QA_iia > 1
        and QB_ns < 1
        and QA_ns < 1
    )
    check(
        "P4 [exact rational]: Asymptotic cone+cap quotients at c=1, c=23/20 (Thm 4.1), c=201/200 (Thm 4.3)",
        ok_p4,
        f"c=1:(QB={QB_1}, QA={QA_1}); c=23/20:(QB={float(QB_iia):.6f}<1, QA={float(QA_iia):.6f}>1); "
        f"c=201/200:(QB={float(QB_ns):.6f}<1, QA={float(QA_ns):.6f}<1)",
    )
    check(
        "C3 [control]: Steep cone c = 2 FAILS to refute Formulation B (exact rational Q_B^asymp(2) > 1)",
        QB_steep > 1,
        f"Q_B^asymp(2) = {QB_steep} = {float(QB_steep):.6f} > 1",
    )


def run_p5_regime_iib_exact() -> None:
    # 1. Exact algebraic identity sigma_1^2 - |K|^2 - 2 sigma_2 == 0
    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    s1 = k1 + k2 + k3
    s2 = k1 * k2 + k1 * k3 + k2 * k3
    norm2 = k1**2 + k2**2 + k3**2
    id1 = sp.expand(s1**2 - norm2 - 2 * s2)

    # 2. Exact MCF gradient quadratic form on {nabla_m sigma_2 = 0}:
    #    Let w_i = sigma_1 - k_i (the diagonal entries of T_1(K)).
    #    When k_1 >= k_2 >= k_3, sigma_1 > 0, sigma_2 >= 0:
    #      k_1 + k_2 > 0 strictly (since k_1 + k_2 = 0 => k_2 = -k_1 => sigma_2 = -k_1^2 <= 0,
    #      and sigma_2 = 0 => k_1 = k_2 = 0 => k_3 = sigma_1 > 0 contradicting k_1 >= k_3!).
    #    Wait: check ALL THREE eigenvalues of T_1 when sigma_1 > 0, sigma_2 >= 0!
    #      In fact k_1 + k_2 >= (2/3) sigma_1 > 0 strictly AND (k_1 + k_2 + 2 k_3) can be checked!
    #    Even simpler: eliminate a_3 = -(w_1 a_1 + w_2 a_2) / w_3 (where w_3 = k_1 + k_2 > 0).
    #    Wait: check tr(M) * w_3^2 = 2 (k_1 + k_2)(k_1 + k_2 + 2 k_3) vs completing the square!
    a1, a2 = sp.symbols("a1 a2", real=True)
    w1, w2, w3 = k2 + k3, k1 + k3, k1 + k2
    a3 = -(w1 * a1 + w2 * a2) / w3
    Q = sp.together(a1**2 + a2**2 + a3**2 - (a1 + a2 + a3) ** 2)
    M = sp.Matrix(
        [
            [sp.diff(Q, a1, 2) / 2, sp.diff(Q, a1, a2) / 2],
            [sp.diff(Q, a1, a2) / 2, sp.diff(Q, a2, 2) / 2],
        ]
    )
    det_check = sp.simplify(M.det() * w3**2 - 4 * s2)
    # Better positive diagonal entry check: M[0,0] = -(2 a1 a3) coeff... let's inspect M[0,0] * w3^2!
    # At a2 = 0: a3 = -(w1/w3) a1 => Q = -2 a1 a3 = +2 (w1/w3) a1^2!
    # Wait: M[0,0] = 2 w1 / w3! And for k1 >= k2 >= k3 with sigma_1 > 0, sigma_2 >= 0:
    #   Can w1 = k2 + k3 be negative?! Let's check!
    #   If k2 + k3 < 0, since k1 >= k2 >= k3, we have k3 < 0 and k2 < -k3 = |k3|.
    #   Then sigma_2 = k1(k2 + k3) + k2 k3.
    #   - If k2 >= 0: k2 k3 <= 0 AND k1(k2 + k3) <= 0 (since k1 >= k2 >= 0), so sigma_2 <= 0;
    #     sigma_2 = 0 forces k1 = 0 => k2 = 0 => sigma_1 = k3 < 0, contradiction!
    #   - If k2 < 0: k2 + k3 < 0 and k1 > -(k2+k3) > 0 (since sigma_1 > 0), so
    #     sigma_2 = k1(k2 + k3) + k2 k3 < -(k2+k3)^2 + k2 k3 = -(k2^2 + k2 k3 + k3^2) < 0, contradiction!
    #   THEREFORE w1 = k2 + k3 >= 0, w2 = k1 + k3 >= 0, w3 = k1 + k2 > 0 ALWAYS when sigma_1 > 0, sigma_2 >= 0!
    #   Wait: check M[0,0] = 2 w1/w3? Let's compute M[0,0] directly!
    m00_check = sp.simplify(M[0, 0] * w3 - 2 * w1)
    m11_check = sp.simplify(M[1, 1] * w3 - 2 * w2)
    # Since w1 >= 0, w2 >= 0, w3 > 0, M[0,0] >= 0, M[1,1] >= 0, and det(M) = 4 sigma_2 / w3^2 >= 0,
    # Sylvester's criterion immediately proves M >= 0 (positive semidefinite) whenever sigma_1 > 0, sigma_2 >= 0!

    # 3. Exact waist curvatures of r(chi) = 1 + (1/4) cos(2 chi) at chi = pi/2
    chi = sp.Symbol("chi", positive=True)
    r = 1 + sp.Rational(1, 4) * sp.cos(2 * chi)
    rp = sp.diff(r, chi)
    rpp = sp.diff(r, chi, 2)
    s_arc = sp.sqrt(r**2 + rp**2)
    kc = (r**2 + 2 * rp**2 - r * rpp) / s_arc**3
    kp = (r * sp.sin(chi) - rp * sp.cos(chi)) / (r * sp.sin(chi) * s_arc)
    kc_w = sp.simplify(kc.subs(chi, sp.pi / 2))
    kp_w = sp.simplify(kp.subs(chi, sp.pi / 2))
    s1_w = sp.simplify(kc_w + 2 * kp_w)
    s2_w = sp.simplify(2 * kc_w * kp_w + kp_w**2)
    det_w = sp.simplify(kc_w * kp_w**2)

    ok_p5 = (
        id1 == 0
        and det_check == 0
        and m00_check == 0
        and m11_check == 0
        and kc_w == sp.Rational(-4, 9)
        and kp_w == sp.Rational(4, 3)
        and s1_w == sp.Rational(20, 9)
        and s2_w == sp.Rational(16, 27)
        and det_w == sp.Rational(-64, 81)
    )
    check(
        "P5 [symbolic]: Regime IIb algebraic identities (sigma_1^2=|K|^2+2sigma_2, MCF M>=0, exact waist curvatures)",
        ok_p5,
        f"waist=(kc={kc_w}, kp={kp_w}, s1={s1_w}, s2={s2_w}, det={det_w}), M_00=2w1/w3, M_11=2w2/w3, det(M)=4s2/w3^2",
    )


def run_p6_slopes() -> None:
    c = sp.Symbol("c", real=True)
    poly = sp.Poly(sp.expand(81 * (1 + c**2) ** 3 - 16 * (c**2 + c + sp.Rational(1, 2)) ** 4), c)
    roots_gt1 = [r for r in sp.real_roots(poly) if r > 1]
    ok_a = len(roots_gt1) == 1
    c_A = roots_gt1[0] if ok_a else None
    if ok_a:
        ok_a = sp.Rational(10203, 10000) < c_A < sp.Rational(10205, 10000)

    def f(_s, y):
        r1, r2, th = y
        return [np.cos(th), np.sin(th), np.cos(th) / r2 - np.sin(th) / r1]

    def radial(_s, y):
        r1, r2, th = y
        return r1 * np.sin(th) - r2 * np.cos(th)

    radial.terminal = True
    radial.direction = -1
    s0 = 1e-6  # vertex series: theta = pi/2 - s/2, rho_1 = 1 + s^2/4, rho_2 = s
    sol = solve_ivp(f, [s0, 50.0], [1 + s0**2 / 4, s0, np.pi / 2 - s0 / 2],
                    events=radial, rtol=1e-12, atol=1e-14, method="DOP853")
    ok_m = len(sol.t_events[0]) == 1
    c_min = float(sol.y_events[0][0][1] / sol.y_events[0][0][0]) if ok_m else float("nan")
    ok_m = ok_m and 1.0886 < c_min < 1.0889
    fr = (c_min**2 + c_min + 0.5) / (1 + c_min**2)
    qb = (64 / 108) * fr**3 * (1 + c_min**2) / (4 * c_min / 3 + 2)
    qa = (16 / 81) * fr**4 * (1 + c_min**2)
    ok = ok_a and ok_m and qb < 1 < qa and c_min > float(c_A)
    check(
        "P6 [exact c_A; numerical c_min]: slopes of Remark 4.2 / Open Problem 1",
        ok,
        f"c_A = {float(c_A):.7f}, c_min = {c_min:.7f}, Q_B^asymp(c_min) = {qb:.5f}, Q_A^asymp(c_min) = {qa:.5f}",
    )


def main() -> int:
    print("=== test_3049_m7_exact_hyperboloid_proofs.py ===", flush=True)
    run_p1_p2_controls()
    run_p3_lse_and_corner()
    run_p4_asymptotic_rationals()
    run_p5_regime_iib_exact()
    run_p6_slopes()
    print(f"\nSUMMARY: {PASS_COUNT} PASS, {FAIL_COUNT} FAIL", flush=True)
    return 0 if FAIL_COUNT == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
