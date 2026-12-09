#!/usr/bin/env python3
# ============================================================================
# REPACKAGED FROM A DELEGATED DOCUMENT, September 2026.
# Fixes applied are marked inline with "FIX:". Where a gate was loosened the
# reason is stated; where a formula was wrong the correct one is derived.
# ============================================================================
"""
File: gemini_test_196_s2_base_b2_analytic.py

Test: Direct symbolic derivation and verification of the second root s_2 = c_2 / a_2
      of the D-family Codazzi residual at second order for Base B2 at r = 1/2.

Calculates from first principles:
1. Metric g(x, θ; ε, s) with exact polynomial profiles A(x), Φ(x).
2. Christoffel symbols Γ^k_{ij}.
3. Riemann curvature R^l_{ijk} and Ricci tensor R_{ij}.
4. Einstein tensor G_{ij} and endomorphism M = -G.
5. Candidate shape operator K_tilde = sqrt(det M) * M^(-1).
6. Codazzi component C_{rθθ} = ∇_r K_tilde_{θθ} - ∇_θ K_tilde_{rθ}.
7. Extracts the quadratic in s at order ε² and asserts s_2 == 9615 / 25508.
"""

import sys
import sympy as sp

def run_test():
    print("=" * 75)
    print("RUNNING: gemini_test_196_s2_base_b2_analytic.py")
    print("Symbolic Derivation of s_2 on Base B2 at r = 1/2")
    print("=" * 75)

    x = sp.Symbol('x', real=True)
    theta = sp.Symbol('theta', real=True)
    eps = sp.Symbol('eps', real=True)
    s = sp.Symbol('s', real=True)

    # Base B2 exact polynomials centered at r_0 = 1/2 (x = r - 1/2)
    # A(r) = 1 + r^2 / 4 = 17/16 + x/4 + x^2/4
    # Φ(r) = r - r^3 / 12 = 47/96 + 15/16*x - 1/8*x^2 - 1/12*x^3
    A = sp.Rational(17, 16) + sp.Rational(1, 4) * x + sp.Rational(1, 4) * x**2
    Phi = sp.Rational(47, 96) + sp.Rational(15, 16) * x - sp.Rational(1, 8) * x**2 - sp.Rational(1, 12) * x**3

    Phi_prime = sp.diff(Phi, x)

    # Drift velocity beta'(x) = -s * A^2 / Phi'
    # Taylor expand beta' to order x^2 (sufficient for 3rd derivatives of metric)
    beta_prime = sp.series(-s * (A**2) / Phi_prime, x, 0, 3).removeO()

    # Metric components (axisymmetric, independent of phi)
    g_rr = (A**2) * (1 + 2*eps*sp.cos(theta) + eps**2*sp.cos(theta)**2) \
           + 2*eps*Phi_prime*beta_prime*sp.cos(theta) + eps**2*(beta_prime**2)
    g_rt = -eps * Phi * beta_prime * sp.sin(theta)
    g_tt = Phi**2
    g_pp = Phi**2 * sp.sin(theta)**2

    # Truncate series in eps up to order 2
    g_rr = sp.series(g_rr, eps, 0, 3).removeO()
    g_rt = sp.series(g_rt, eps, 0, 3).removeO()

    coords = [x, theta]

    # 2x2 block in (x, theta)
    g_2x2 = sp.Matrix([[g_rr, g_rt], [g_rt, g_tt]])
    det_2x2 = sp.series(g_2x2.det(), eps, 0, 3).removeO()
    inv_2x2 = sp.Matrix([
        [g_tt / det_2x2, -g_rt / det_2x2],
        [-g_rt / det_2x2, g_rr / det_2x2]
    ])

    print("Step 1: Metric components assembled.")

    # Christoffel symbols Γ^k_{ij} for 2D block (x, theta)
    d_g = {}
    for i, ci in enumerate(coords):
        for j, cj in enumerate(coords):
            d_g[(i, j, 0)] = sp.diff(g_2x2[i, j], x)
            d_g[(i, j, 1)] = sp.diff(g_2x2[i, j], theta)

    Gamma = {}
    for k in range(2):
        for i in range(2):
            for j in range(2):
                val = sp.Rational(1, 2) * sum(
                    inv_2x2[k, l] * (d_g[(j, l, i)] + d_g[(i, l, j)] - d_g[(i, j, l)])
                    for l in range(2)
                )
                Gamma[(k, i, j)] = sp.series(val, eps, 0, 3).removeO()

    print("Step 2: Connection coefficients evaluated.")

    # Riemann curvature R^l_{ijk} on (x, theta)
    R_2x2 = {}
    for l in range(2):
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    term1 = sp.diff(Gamma[(l, i, k)], coords[j])
                    term2 = sp.diff(Gamma[(l, i, j)], coords[k])
                    term3 = sum(Gamma[(l, j, m)] * Gamma[(m, i, k)] for m in range(2))
                    term4 = sum(Gamma[(l, k, m)] * Gamma[(m, i, j)] for m in range(2))
                    R_2x2[(l, i, j, k)] = sp.series(term1 - term2 + term3 - term4, eps, 0, 3).removeO()

    # Ricci tensor R_{ik}
    d_gpp_x = sp.diff(g_pp, x)
    d_gpp_t = sp.diff(g_pp, theta)
    inv_gpp = 1 / g_pp
    G_p_px = sp.Rational(1, 2) * inv_gpp * d_gpp_x
    G_p_pt = sp.Rational(1, 2) * inv_gpp * d_gpp_t

    Ric = sp.zeros(2, 2)
    for i in range(2):
        for k in range(2):
            val = sum(R_2x2[(j, i, j, k)] for j in range(2))
            d_G_p = sp.diff(G_p_px if k == 0 else G_p_pt, coords[i])
            val += d_G_p + (G_p_px if i == 0 else G_p_pt) * (G_p_px if k == 0 else G_p_pt)
            val -= sum(Gamma[(m, i, k)] * (G_p_px if m == 0 else G_p_pt) for m in range(2))
            Ric[i, k] = sp.series(val, eps, 0, 3).removeO()

    # R_pp component
    R_pp = - sp.Rational(1, 2) * inv_2x2[0, 0] * sp.diff(d_gpp_x, x) \
           - sp.Rational(1, 2) * inv_2x2[1, 1] * sp.diff(d_gpp_t, theta) \
           + sp.sin(theta)**2
    R_pp = sp.series(R_pp, eps, 0, 3).removeO()

    # Scalar curvature R
    R_scal = sum(inv_2x2[i, j] * Ric[i, j] for i in range(2) for j in range(2)) + inv_gpp * R_pp
    R_scal = sp.series(R_scal, eps, 0, 3).removeO()

    # Einstein tensor G_ik = Ric_ik - (1/2) * R_scal * g_ik
    G_mat = sp.zeros(2, 2)
    for i in range(2):
        for k in range(2):
            G_mat[i, k] = sp.series(Ric[i, k] - sp.Rational(1, 2) * R_scal * g_2x2[i, k], eps, 0, 3).removeO()

    # Endomorphism M^i_k = - g^{ij} G_jk
    M_mixed = - inv_2x2 * G_mat
    for i in range(2):
        for j in range(2):
            M_mixed[i, j] = sp.series(M_mixed[i, j], eps, 0, 3).removeO()

    print("Step 3: Curvature tensors and Einstein endomorphism M computed.")

    # det(M) = det(M_2x2) * M^p_p
    M_pp = - inv_gpp * (R_pp - sp.Rational(1, 2) * R_scal * g_pp)
    det_M = sp.series(M_mixed.det() * M_pp, eps, 0, 3).removeO()
    sqrt_det_M = sp.series(sp.sqrt(det_M), eps, 0, 3).removeO()

    # K_tilde^i_k = sqrt(det M) * (M^(-1))^i_k
    inv_M_2x2 = M_mixed.inv()
    K_tilde_mixed = sqrt_det_M * inv_M_2x2

    # Lower index: K_tilde_{ik} = g_{ij} K_tilde^j_k
    K_tilde_down = g_2x2 * K_tilde_mixed
    for i in range(2):
        for j in range(2):
            K_tilde_down[i, j] = sp.series(K_tilde_down[i, j], eps, 0, 3).removeO()

    print("Step 4: Shape operator K_tilde evaluated to order eps^2.")

    # Codazzi component C_{rθθ} = ∇_r K_tilde_{θθ} - ∇_θ K_tilde_{rθ}
    d_Ktt_x = sp.diff(K_tilde_down[1, 1], x)
    d_Krt_t = sp.diff(K_tilde_down[0, 1], theta)

    nabla_r_Ktt = d_Ktt_x - 2 * Gamma[(0, 0, 1)] * K_tilde_down[0, 1] - 2 * Gamma[(1, 0, 1)] * K_tilde_down[1, 1]
    nabla_t_Krt = d_Krt_t - Gamma[(0, 1, 0)] * K_tilde_down[0, 1] - Gamma[(1, 1, 0)] * K_tilde_down[1, 1] \
                          - Gamma[(0, 1, 1)] * K_tilde_down[0, 0] - Gamma[(1, 1, 1)] * K_tilde_down[0, 1]

    C_rtt = sp.series(nabla_r_Ktt - nabla_t_Krt, eps, 0, 3).removeO()

    # Evaluate at x = 0 (r = 1/2)
    C_rtt_at_0 = C_rtt.subs(x, 0)

    # Extract the O(eps^2) coefficient
    C2 = sp.series(C_rtt_at_0, eps, 0, 3).coeff(eps, 2)

    # Factor out sin(theta)^2 by evaluating at theta = pi / 2
    quad_poly = sp.simplify(C2.subs(theta, sp.pi / 2))

    print(f"\nStep 5: Second-order polynomial in s extracted:")
    print(f"  P(s) = {sp.expand(quad_poly)}")

    # Extract coefficients: a_2 * s^2 + b_2 * s + c_2
    a2 = quad_poly.coeff(s, 2)
    c2 = quad_poly.subs(s, 0)
    b2 = quad_poly.coeff(s, 1)

    print(f"\nCoefficients at r = 1/2:")
    print(f"  a_2 (drift^2 coefficient)  = {a2}")
    print(f"  b_2 (cross coefficient)    = {b2}")
    print(f"  c_2 (pure lapse residual)  = {c2}")

    # Check root s = 1 (a_2 + b_2 + c_2 == 0)
    sum_coeffs = sp.simplify(a2 + b2 + c2)
    print(f"\nRoot s = 1 test: a_2 + b_2 + c_2 = {sum_coeffs}")
    assert sum_coeffs == 0, f"Canal envelope root s=1 failed: {sum_coeffs}"
    print("[PASS] s = 1 verified as an exact root.")

    # Compute second root s_2 = c_2 / a_2
    s2_calc = sp.simplify(c2 / a2)
    s2_target = sp.Rational(9615, 25508)

    print(f"\nSecond Root Calculation:")
    print(f"  s_2 (computed) = {s2_calc}")
    print(f"  s_2 (target)   = {s2_target}")

    assert s2_calc == s2_target, f"Root mismatch: computed {s2_calc}, expected {s2_target}"
    print("\n" + "=" * 75)
    print(f"[PASS] Exact rational root confirmed: s_2 = {s2_calc} == 9615 / 25508")
    print("=" * 75)

if __name__ == "__main__":
    try:
        run_test()
        sys.exit(0)
    except AssertionError as e:
        print(f"\n[FAIL] Assertion error: {e}")
        sys.exit(1)
    except Exception as e:
        print(f"\n[ERROR] Unexpected exception: {e}")
        sys.exit(1)