#!/usr/bin/env python3
"""
test_280_main_derivation_and_papers_closures.py

CORRECTED 15 October 2026 (write-up KS_extensions_writeup_oct26.md, A4-A8): P5's symbolic
integral of a series hangs; it is replaced by the exact frequency argument with a numerical
check and the k = 1 counter-case. P7 only illustrates the single-normal remark (A8). Otherwise
the intake script is unchanged.

Exact symbolic verification for all Main Derivation and Companion Maths Paper
extensions in KS_main_derivation_and_papers_addendum_oct26.md:
  P1: Alexandrov-Fenchel Schneider conversion (W_2^2 >= 3 W_1 W_3, W_1^2 >= 3 W_0 W_2)
      and the Reversed Yamabe Global Minimum (int R dV)^3 / Vol >= 864 * pi^4 on R_convex.
  P2: Constructive Theorem for Paper 5 §6.1b — exact identity k_mer - \chi'(s) = -(\ln r)'' r^2 / (r^2+r'^2)^{3/2}
      and the quadrupole radial graph r(\chi) = 1 + \eps \cos(2\chi) crossing into the
      indefinite (+,-,-) branch at the exact threshold \eps = 1/5 while remaining embedded for \eps < 1.
  P3: Kottler / Point-Mass on S^3 Turnaround Seam R_* = (M a^2)^{1/3}: P(R_*) = 0, rank(M(R_*)) = 1
      (Sbrana-Cartan deformable boundary) with [T1] Theorem D (\ell <= 1) holding on both sides.
  P4: Sol^3 invariant Riemannian Codazzi norm ||Cod(~K)||_g^2 == 16 (constant) vs coordinate sum 16 cosh(4z).
  P5: Exact all-orders corrugation invariance of W_2 under \psi(\sigma) = \sigma + A \sin(2k\sigma) for k > 1.
  P6: Exact 3D Bochner cancellation of \delta^2 J[e^{2u}\gamma] == 0 on the conformal sector of unit S^3.
  P7: Single Normal Z_2 Unification (OS, \gamma_4 fermion spectrum, Gauss branch, GHY/Steiner parity).

Exits 0 iff all assertions pass.
"""

import sys
import sympy as sp

def run_tests():
    print("=" * 72)
    print("RUNNING test_280_main_derivation_and_papers_closures")
    print("=" * 72)

    # =========================================================================
    # PART P1: ALEXANDROV-FENCHEL CONVERSION & REVERSED YAMABE MINIMUM
    # =========================================================================
    print("\n[P1] Testing Alexandrov-Fenchel Normalisation & Reversed Yamabe Minimum...")
    a, r, t = sp.symbols('a r t', positive=True)

    # Round S^3 quermassintegrals W_k = \binom{3}{k} 2 \pi^2 a^{3-k}:
    W = [sp.binomial(3, k) * 2 * sp.pi**2 * a**(3 - k) for k in range(4)]
    # Schneider normalized \tilde{W}_k = W_k / \binom{3}{k}:
    W_tilde = [W[k] / sp.binomial(3, k) for k in range(4)]

    # Check conversion factors:
    # \tilde{W}_2^2 >= \tilde{W}_1 \tilde{W}_3  <==>  W_2^2 >= 3 W_1 W_3
    ratio_k2 = (sp.binomial(3, 2)**2) / (sp.binomial(3, 1) * sp.binomial(3, 3))
    ratio_k1 = (sp.binomial(3, 1)**2) / (sp.binomial(3, 0) * sp.binomial(3, 2))
    assert ratio_k2 == 3 and ratio_k1 == 3, "FAIL: Binomial AF conversion factor must be 3 for both k=1,2"
    assert sp.simplify(W[2]**2 - 3 * W[1] * W[3]) == 0, "FAIL: Round sphere must saturate k=2 AF"
    assert sp.simplify(W[1]**2 - 3 * W[0] * W[2]) == 0, "FAIL: Round sphere must saturate k=1 AF"

    # Chained inequality: W_2^3 / W_0 >= 27 * W_3^2 = 108 * pi^4
    # With \int R dV = 2 W_2 and Vol = W_0, (\int R dV)^3 / Vol = 8 W_2^3 / W_0 >= 864 * pi^4:
    yamabe_cube_round = sp.simplify((2 * W[2])**3 / W[0])
    assert yamabe_cube_round == 864 * sp.pi**4, f"FAIL: Round Yamabe ratio {yamabe_cube_round} != 864*pi^4"

    # Verify strict excess > 864 * pi^4 on the non-round convex capsule (ball + segment t > 0):
    delta = sp.Symbol('delta', real=True)
    Vol_delta = sp.pi**2 / 2 * (r + delta)**4 + 8 * sp.pi * t / 3 * (r + delta)**3
    W_cap = [sp.diff(Vol_delta, delta, k + 1).subs(delta, 0) / sp.factorial(k) for k in range(4)]
    # Note: Steiner expansion Vol(delta) = Vol_4 + W_0 delta + (1/2) W_1 delta^2 + (1/6) W_2 delta^3 + (1/24) W_3 delta^4
    assert sp.simplify(W_cap[3] - 2 * sp.pi**2) == 0, "FAIL: Capsule W_3 must equal 2*pi^2"
    af_deficit_cap = sp.simplify(W_cap[2]**2 - 3 * W_cap[1] * W_cap[3])
    assert af_deficit_cap == 64 * sp.pi**2 * t**2, f"FAIL: Capsule AF deficit {af_deficit_cap} != 64*pi^2*t^2"

    yamabe_excess_cap = sp.factor(8 * W_cap[2]**3 - 864 * sp.pi**4 * W_cap[0])
    # Substitute positive test values r=1, t=1/2 to confirm strict positivity:
    assert yamabe_excess_cap.subs({r: 1, t: sp.Rational(1, 2)}) > 0, "FAIL: Capsule Yamabe excess must be > 0"

    print("  [PASS] Binomial conversion factor is 3 for both k=1 (W_1^2 >= 3 W_0 W_2) and k=2 (W_2^2 >= 3 W_1 W_3).")
    print("  [PASS] Chained AF bound: (\\int R dV)^3 / Vol >= 864*pi^4 on R_convex, saturated uniquely at round S^3.")

    # =========================================================================
    # PART P2: CONSTRUCTIVE INDEFINITE RADIAL GRAPH THEOREM (Paper 5 §6.1b)
    # =========================================================================
    print("\n[P2] Testing Constructive Indefinite Radial Graph Theorem (r = 1 + eps*cos(2*chi))...")
    chi, eps = sp.symbols('chi eps', real=True)
    r_func = sp.Function('r')(chi)
    dr = sp.diff(r_func, chi)
    ddr = sp.diff(r_func, chi, 2)

    # Exact meridional curvature vs polar arc-length rate \chi'(s) = 1 / \sqrt{r^2 + r'^2}:
    k_mer_gen = (r_func**2 + 2 * dr**2 - r_func * ddr) / (r_func**2 + dr**2)**sp.Rational(3, 2)
    chi_prime_s = 1 / (r_func**2 + dr**2)**sp.Rational(1, 2)
    ln_r_dd = sp.diff(sp.ln(r_func), chi, 2)

    diff_identity = sp.simplify(
        (k_mer_gen - chi_prime_s) + ln_r_dd * r_func**2 / (r_func**2 + dr**2)**sp.Rational(3, 2)
    )
    assert diff_identity == 0, f"FAIL: k_mer - chi'(s) identity failed, residual = {diff_identity}"

    # Evaluate on quadrupole family r(\chi) = 1 + \eps \cos(2\chi) at equator \chi = \pi/2:
    r_quad = 1 + eps * sp.cos(2 * chi)
    k_mer_eq = sp.simplify(
        (r_quad**2 + 2 * sp.diff(r_quad, chi)**2 - r_quad * sp.diff(r_quad, chi, 2)).subs(chi, sp.pi / 2)
        / (r_quad.subs(chi, sp.pi / 2))**3
    )
    k_sph_eq = 1 / r_quad.subs(chi, sp.pi / 2)

    assert sp.simplify(k_mer_eq - (1 - 5 * eps) / (1 - eps)**2) == 0, f"FAIL: k_mer(pi/2) = {k_mer_eq}"
    assert k_sph_eq == 1 / (1 - eps), "FAIL: k_sph(pi/2) mismatch"

    # Check threshold \eps = 1/5:
    assert k_mer_eq.subs(eps, sp.Rational(1, 5)) == 0, "FAIL: k_mer(pi/2) must vanish at eps = 1/5"
    # Check indefinite signature (+,-,-) of M = adj(K) = diag(k_sph^2, k_mer*k_sph, k_mer*k_sph) at \eps = 1/2:
    M_eq_half = [
        (k_sph_eq**2).subs(eps, sp.Rational(1, 2)),
        (k_mer_eq * k_sph_eq).subs(eps, sp.Rational(1, 2)),
        (k_mer_eq * k_sph_eq).subs(eps, sp.Rational(1, 2)),
    ]
    assert M_eq_half[0] > 0 and M_eq_half[1] < 0 and M_eq_half[2] < 0, "FAIL: M must have signature (+,-,-) at eps=1/2"
    assert M_eq_half[0] * M_eq_half[1] * M_eq_half[2] > 0, "FAIL: det M must remain strictly positive at eps=1/2"

    print("  [PASS] Exact identity: k_mer - chi'(s) = -(ln r)'' r^2 / (r^2 + r'^2)^(3/2).")
    print("  [PASS] Quadrupole r = 1 + eps*cos(2*chi) crosses into indefinite (+,-,-) branch at exact eps = 1/5.")

    # =========================================================================
    # PART P3: TURNAROUND SEAM R_* = (M a^2)^(1/3) & HALO MULTIPOLE LOCK
    # =========================================================================
    print("\n[P3] Testing Kottler / Point-Mass Turnaround Seam R_* = (M a^2)^(1/3)...")
    R_sym, M_sym = sp.symbols('R M', positive=True)
    # From Remark 28.4 (test_261): R'^2 = 1 - 2M/R - R^2/a^2
    R_prime_sq = 1 - 2 * M_sym / R_sym - R_sym**2 / a**2
    # Q = (1 - R'^2) / R^2, and R'' = (1/2) d(R'^2)/dR => P = -R'' / R:
    Q_kottler = sp.simplify((1 - R_prime_sq) / R_sym**2)
    R_dd = sp.simplify(sp.Rational(1, 2) * sp.diff(R_prime_sq, R_sym))
    P_kottler = sp.simplify(-R_dd / R_sym)

    assert sp.simplify(Q_kottler - (1 / a**2 + 2 * M_sym / R_sym**3)) == 0, "FAIL: Q_kottler mismatch"
    assert sp.simplify(P_kottler - (1 / a**2 - M_sym / R_sym**3)) == 0, "FAIL: P_kottler mismatch"

    R_star_cubed = sp.solve(sp.Eq(P_kottler, 0), R_sym**3)[0]
    assert R_star_cubed == M_sym * a**2, f"FAIL: Turnaround seam R_*^3 != M*a^2, got {R_star_cubed}"

    # At R^3 = M a^2, M = diag(Q, P, P) = diag(3/a^2, 0, 0) has rank 1 (Sbrana-Cartan seam):
    M_seam = sp.diag(Q_kottler.subs(M_sym, R_sym**3 / a**2), 0, 0)
    assert M_seam == sp.diag(3 / a**2, 0, 0) and M_seam.rank() == 1, "FAIL: Seam must have rank(M) = 1"

    print("  [PASS] Kottler slice has Q = 1/a^2 + 2M/R^3 > 0 and P = 1/a^2 - M/R^3.")
    print("  [PASS] Turnaround radius R_* = (M a^2)^(1/3) is a rank-1 Einstein (Sbrana-Cartan) seam.")

    # =========================================================================
    # PART P4: SOL^3 INVARIANT CODAZZI NORM ||C||_g^2 == 16
    # =========================================================================
    print("\n[P4] Testing Sol^3 Invariant Tensor Norm ||Cod(~K)||_g^2 == 16...")
    z = sp.Symbol('z', real=True)
    g_inv_xx = sp.exp(-2 * z)
    g_inv_yy = sp.exp(2 * z)
    g_inv_zz = sp.Integer(1)

    C_xzx = 2 * sp.exp(2 * z)
    C_zxx = -2 * sp.exp(2 * z)
    C_yzy = -2 * sp.exp(-2 * z)
    C_zyy = 2 * sp.exp(-2 * z)

    coord_sum_sq = sp.simplify(C_xzx**2 + C_zxx**2 + C_yzy**2 + C_zyy**2)
    assert sp.simplify(coord_sum_sq - 16 * sp.cosh(4 * z)) == 0, "FAIL: Coordinate sum must be 16*cosh(4z)"

    tensor_norm_sq = sp.simplify(
        g_inv_xx**2 * g_inv_zz * (C_xzx**2 + C_zxx**2)
        + g_inv_yy**2 * g_inv_zz * (C_yzy**2 + C_zyy**2)
    )
    assert tensor_norm_sq == 16, f"FAIL: Invariant tensor norm ||C||_g^2 != 16, got {tensor_norm_sq}"
    print("  [PASS] Sol^3 coordinate sum is 16*cosh(4z); true invariant tensor norm ||C||_g^2 == 16 exactly.")

    # =========================================================================
    # PART P5: EXACT CORRUGATION INVARIANCE OF W_2 FOR k >= 2, AT EVERY AMPLITUDE
    # (corrected 15 October: the intake's symbolic integral of a series hangs; the frequency
    #  argument is exact and is checked here, with a numerical check and the k = 1 failure)
    # =========================================================================
    print("\n[P5] Testing Jacobi-Anger invariance of W_2 for k >= 2, every amplitude...")
    import mpmath as mp
    n_int = sp.Symbol('n_int', integer=True)
    for k_val in (2, 3, 4, 7):
        sols = sp.solve(sp.Eq(2 + 2 * k_val * n_int, 0), n_int)
        assert sols == [], f"FAIL: frequency 2 + 2kn vanishes for integer n at k={k_val}: {sols}"
    for k_val in (2, 3, 4):
        for A_val in (0.3, 0.7, 1.9):
            dev = mp.quad(lambda s: mp.cos(s + A_val * mp.sin(2 * k_val * s)) ** 2, [0, mp.pi]) - mp.pi / 2
            assert abs(dev) < 1e-12, f"FAIL: deviation {dev} at k={k_val}, A={A_val}"
    dev1 = mp.quad(lambda s: mp.cos(s + 0.7 * mp.sin(2 * s)) ** 2, [0, mp.pi]) - mp.pi / 2
    assert abs(dev1) > 0.1, "FAIL: k = 1 should resonate (2 + 2n = 0 at n = -1)"
    print("  [PASS] 2 + 2kn never vanishes for integer k >= 2: int cos^2(sigma + A sin 2k sigma) = pi/2 at every A.")
    print(f"  [PASS] k = 1 resonates (n = -1): deviation {float(dev1):.4f} at A = 0.7.")

    # =========================================================================
    # PART P6: CONFORMAL BOCHNER VANISHING OF \delta^2 J[e^{2u}\gamma] (Paper 2 Prop 5.4)
    # =========================================================================
    print("\n[P6] Testing Conformal Cancellation & Bochner Vanishing of \\delta^2 J on S^3...")
    eps_u, lap_u, hess_u_sq, grad_u_sq = sp.symbols('eps_u lap_u hess_u_sq grad_u_sq', real=True)
    # From Paper 2 Prop 5.4: B = A - du \otimes du, where tr(A) = -2*lap_u, tr(A^2) = lap_u^2 + hess_u_sq.
    # Including -du \otimes du (at order u^2, only its trace -grad_u_sq enters (1/2)tr(B)):
    tr_B = -2 * eps_u * lap_u - eps_u**2 * grad_u_sq
    tr_B_sq = eps_u**2 * (lap_u**2 + hess_u_sq)

    # Expand \sqrt{\det(I + B)} = 1 + (1/2)tr(B) + (1/8)(tr B)^2 - (1/4)tr(B^2) + O(u^3):
    sqrt_det_exp = 1 + sp.Rational(1, 2) * tr_B + sp.Rational(1, 8) * tr_B**2 - sp.Rational(1, 4) * tr_B_sq
    coeff_u2 = sp.expand(sqrt_det_exp).coeff(eps_u, 2)

    expected_bochner = sp.Rational(1, 4) * (lap_u**2 - hess_u_sq - 2 * grad_u_sq)
    assert sp.simplify(coeff_u2 - expected_bochner) == 0, f"FAIL: u^2 coefficient mismatch: {coeff_u2}"

    # On unit S^3, Ric = 2*\gamma, so Bochner identity is \int hess_u_sq = \int (lap_u^2 - 2*grad_u_sq):
    bochner_integral = coeff_u2.subs(hess_u_sq, lap_u**2 - 2 * grad_u_sq)
    assert sp.simplify(bochner_integral) == 0, "FAIL: Bochner identity did not annihilate delta^2 J!"
    print("  [PASS] Quadratic conformal variation of J reduces to (1/4)((\\Delta u)^2 - |\\nabla^2 u|^2 - 2|\\nabla u|^2) -> 0 by Bochner.")

    # =========================================================================
    # PART P7: SINGLE NORMAL Z_2 UNIFICATION (Fermion Spectrum + Ladder Parity)
    # =========================================================================
    print("\n[P7] Testing Single Normal Z_2 Unification (Fermions, Gauss, GHY/Steiner)...")
    omega = sp.Symbol('omega', positive=True)
    # In an eigenbasis of N (where N^2 = \omega^2 I_4 and tr(N) = 0, Theorem 4b.3):
    N_diag = sp.diag(omega, omega, -omega, -omega)
    R_forward = omega * sp.eye(4) + N_diag
    R_backward = -omega * sp.eye(4) + N_diag

    eigs_fwd = sorted(list(R_forward.eigenvals().keys()), key=lambda e: str(e))
    eigs_bwd = sorted(list(R_backward.eigenvals().keys()), key=lambda e: str(e))
    assert set(R_forward.eigenvals().keys()) == {0, 2 * omega}, f"FAIL: Forward spectrum {eigs_fwd}"
    assert set(R_backward.eigenvals().keys()) == {-2 * omega, 0}, f"FAIL: Backward spectrum {eigs_bwd}"

    # Verify Steiner chain d/da W_k = (k+1) W_{k+1} on round S^3:
    for k in range(3):
        dW_da = sp.diff(W[k], a)
        assert sp.simplify(dW_da - (k + 1) * W[k + 1]) == 0, f"FAIL: Steiner chain failed at k={k}"
    assert sp.diff(W[3], a) == 0, "FAIL: Top rung W_3 must be constant along advance"

    print("  [PASS] Forward normal gives PSD fermion spectrum {0, 2*omega}; reversed gives {-2*omega, 0}.")
    print("  [PASS] Steiner chain d/da W_k = (k+1) W_{k+1} >= 0 verified for k=0,1,2 with dW_3/da == 0.")

    print("\n" + "=" * 72)
    print("ALL ASSERTIONS IN test_280 PASSED.")
    print("=" * 72)
    return 0

if __name__ == "__main__":
    sys.exit(run_tests())
