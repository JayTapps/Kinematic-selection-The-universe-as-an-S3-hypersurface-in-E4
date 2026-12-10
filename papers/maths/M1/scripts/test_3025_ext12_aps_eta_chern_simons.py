#!/usr/bin/env python3
r"""test_3025_ext12_aps_eta_chern_simons — APS eta-invariants, gravitational Chern-Simons on Milnor and Berger metrics, and slip helicity.

Serves:
  - Canon §102.2 (STATUS_LEDGER row 150)
  - Cross-checks: Theorem 38.1, §67.4 Cell 21.3, §1.1(E), Prop. 40.1, §49,
    MB Theorem 5.5 (§3.1), §40a.6, STATUS_LEDGER rows 10 & 72
  - Gemini notes Extension 12.

Conventions:
  - Oriented Riemannian 3-spheres (S^3, g) with left-invariant coframe
    d theta^i = -2 theta^j ^ theta^k (cyclic), unit volume Vol(S^3) = 2 pi^2.
  - Gravitational Chern-Simons in Pontryagin normalization:
      CS_Pont(A) = -(1/(8 pi^2)) \int_{S^3} tr_{SO(3)}(A ^ dA + (2/3) A ^ A ^ A),
      CS_SU2(A)  = (1/4) CS_Pont(A),   CS_tilde(g) = (1/2) CS_Pont(omega).
  - Exact arithmetic via fractions.Fraction where marked [exact]; spectral
    eta-invariants via heat-kernel erfc regularization + 3-level Richardson
    extrapolation.

Pre-registered claims:
  P1 [exact] Round S^3 chiral split A^+/- = omega +/- b: explicit 3x3 SO(3)
     curvature F(A^+/-) = 0; CS_Pont(A^+) = 0, CS_Pont(A^-) = -4,
     CS_Pont(omega) = -2; difference CS_SU2(A^+) - CS_SU2(A^-) = +1 = W_3/(2 pi^2)
     and sum (1/2)(CS_Pont(A^+) + CS_Pont(A^-)) = CS_Pont(omega).
  P2 [exact] Generic anisotropic SO(3) chiral sum identity with off-shell
     Codazzi defect: for arbitrary asymmetric rational (omega_i, d omega_i, b_i, d b_i),
     (1/2)(L_CS(omega + b) + L_CS(omega - b)) - L_CS(omega) = tr_{SO(3)}(b ^ d_omega b) != 0
     (residual 0).
  P3 [exact + numeric, tol 1e-13] Exact 3-parameter Milnor SU(2) gravitational
     Chern-Simons & Schur obstruction: on 6 rational triples (a, b, c) with
     (A, B, C) = (a^2, b^2, c^2), direct connection-form CS_Pont equals
     -4 + 2 X Y Z / (A B C) and -2 - 2 S_3(A, B, C) / (A B C) (diff 0);
     S_3 = 0 iff round, S_3 > 0 otherwise; on all tested points in U_Milnor \ {round}
     (P_1, P_2, P_3 > 0), -2 < CS_tilde < -1; at KS degenerate seam
     (A, B, C) = (1, 1, 4/3), Delta CS_Pont = -2/9, eta_sig = -2/27, eta_D = -1/54
     (matched by direct float connection-form evaluation at lam = 2/sqrt(3), tol 1e-13).
  P4 [numeric, tol 1e-5] Direct SU(2) spectral verification of APS eta_sig and
     Hitchin eta_D on Berger S^3_lam: at lam = 1, co-closed 1-form curl
     multiplicity equals 2(m^2 - 1) for m = 2..6; heat-kernel + Richardson
     spectral sums match eta_sig(lam) = -(2/3)(lam^2 - 1)^2 and
     eta_D(lam) = -(1/6)(lam^2 - 1)^2 at lam in {0.6, 1.0, 2/sqrt(3), 1.5}
     (tol 1e-5; ratio eta_sig / eta_D = 4 for lam != 1, tol 1e-4).
  P5 [numeric, tol 0.05] Hitchin harmonic spinor zero-mode crossing at lam = 4:
     Dirac eigenvalue (j=1/2, k=1, mult 2) vanishes at lam = 4, and at lam = 4.2
     spectral eta_D matches -(1/6)(lam^2 - 1)^2 + 4 (jump +4, tol 0.05).
  P6 [exact] Quadratic n = 3 chiral TT pairing (g_eps = diag(1 + eps h_i) with
     h_1 + h_2 + h_3 = 0): exact rational truncated polynomial O(eps^2) extraction
     gives Delta CS_Pont = -3 ||h||^2 eps^2 and Delta J = -9 pi^2 ||h||^2 eps^2,
     with duality ratio (Delta J / pi^2) / Delta CS_Pont = +3 = +n.
  P7 [exact + numeric, tol 1e-13] Hopf Beltrami slip 1-form & §40a.6 threading
     Berger metric (Row 72): in exact rational 4D exterior algebra at
     x = (1/5, 2/5, 2/5, 4/5) on unit S^3 subset R^4, unit Hopf 1-form
     alpha = x_1 dx_2 - x_2 dx_1 + x_3 dx_4 - x_4 dx_3 satisfies *d alpha = +2 alpha
     and alpha ^ d alpha = 2 vol_{S^3} (so H_slip(alpha)/(4 pi^2) = +1); the
     induced constant-sigma slice g_slip = gamma_{S^3} + A (x) A (A = Omega alpha)
     of the 4D threading metric has curvature tensor M = -G = diag(P_1, P_2, P_3)/(A B C)
     computed directly from R = dW + W ^ W with P_3 = (1 + Omega^2)(1 - 3 Omega^2) = 0
     at Omega^2 = 1/3, and direct connection CS_Pont satisfies Delta CS_Pont = -2 Omega^4
     (exact on Pythagorean rationals Omega in {0, 3/4, 5/12} and float direct check
     at Omega^2 in {1/12, 1/6, 1/3}, tol 1e-13).

Controls (must violate the claimed identity/bound):
  C1 [control] Off-shell Codazzi defect (d_omega b != 0) violates
     (1/2)(L_CS(A^+) + L_CS(A^-)) = L_CS(omega), and perturbed A^+_bad = omega + 2 b
     on round S^3 has nonzero curvature F(A^+_bad) != 0.
  C2 [control] Orientation flip (c_i -> -c_i) reverses the sign of CS_Pont
     (violating CS_Pont = -2 - 2 S_3/(A B C)), and highly prolate Milnor metric
     (a, b, c) = (1, 1, 2) outside U_Milnor (P_3 < 0) violates -2 < CS_tilde < -1.
  C3 [control] Past Hitchin's crossing (lam = 4.2), smooth -(1/6)(lam^2 - 1)^2
     without the +4 jump disagrees with spectral eta_D by ~4.0, and the wrong-sign
     formula +(2/3)(lam^2 - 1)^2 fails at lam = 1.5.
  C4 [control] Pure conformal trace perturbation h = (1/2, 1/2, 1/2)
     (h_1 + h_2 + h_3 != 0) gives Delta CS_Pont = 0 and Delta J = 0, violating
     the traceless TT quadratic laws -3 ||h||^2 and -9 pi^2 ||h||^2.
  C5 [control] Supercritical slip Omega^2 = 9/16 > 1/3 drives M_{33} < 0 across
     KS's degenerate seam det(M) = 0, and exact tangent gradient 1-form
     A = d(x_1 x_2 + x_3^2)|_{S^3} has nonzero ambient dA in R^4 but zero
     pullback helicity A ^ dA = 0 on T_x S^3.
"""

from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def zero3():
    return [[Fr(0)] * 3 for _ in range(3)]


def matmul3(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def add3(X, Y, s=Fr(1)):
    return [[X[i][j] + s * Y[i][j] for j in range(3)] for i in range(3)]


def tr3(X):
    return X[0][0] + X[1][1] + X[2][2]


def skew3(v):
    """Map 3-vector v = (v1, v2, v3) to so(3) matrix with M_{23}=v1, M_{31}=v2, M_{12}=v3."""
    return [
        [Fr(0), v[2], -v[1]],
        [-v[2], Fr(0), v[0]],
        [v[1], -v[0], Fr(0)],
    ]


def cs_density_so3(M_list, dM_list):
    """Exact coefficient of e^1 ^ e^2 ^ e^3 in tr_{SO(3)}(A ^ dA + (2/3) A ^ A ^ A)."""
    t1 = zero3()
    for i in range(3):
        t1 = add3(t1, matmul3(M_list[i], dM_list[i]))
    perms = [
        ((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
        ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1),
    ]
    t2 = zero3()
    for (i, j, k), sgn in perms:
        t2 = add3(t2, matmul3(matmul3(M_list[i], M_list[j]), M_list[k]), Fr(2 * sgn, 3))
    return tr3(add3(t1, t2))


def cs_density_so3_float(M_list, dM_list):
    """Float counterpart of cs_density_so3 for irrational Milnor semi-axes."""
    def mm(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    t1 = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        p = mm(M_list[i], dM_list[i])
        for r in range(3):
            for c in range(3):
                t1[r][c] += p[r][c]
    perms = [
        ((0, 1, 2), 1.0), ((1, 2, 0), 1.0), ((2, 0, 1), 1.0),
        ((0, 2, 1), -1.0), ((2, 1, 0), -1.0), ((1, 0, 2), -1.0),
    ]
    t2 = [[0.0] * 3 for _ in range(3)]
    for (i, j, k), sgn in perms:
        p = mm(mm(M_list[i], M_list[j]), M_list[k])
        for r in range(3):
            for c in range(3):
                t2[r][c] += (2.0 * sgn / 3.0) * p[r][c]
    return sum(t1[i][i] + t2[i][i] for i in range(3))


def milnor_connection_and_curvature(a, b, c, orient=1):
    """Exact rational Milnor Levi-Civita connection W, dW, CS_Pont, and M = -G = diag(K23, K31, K12)."""
    A, B, C = a * a, b * b, c * c
    abc = a * b * c
    cs = [Fr(orient) * 2 * A / abc, Fr(orient) * 2 * B / abc, Fr(orient) * 2 * C / abc]
    als = [
        Fr(orient) * (A - B - C) / abc,
        Fr(orient) * (B - C - A) / abc,
        Fr(orient) * (C - A - B) / abc,
    ]
    W = [skew3((als[0], Fr(0), Fr(0))), skew3((Fr(0), als[1], Fr(0))), skew3((Fr(0), Fr(0), als[2]))]
    dW = [add3(zero3(), W[i], -cs[i]) for i in range(3)]
    cs_pont = -(abc / Fr(4)) * cs_density_so3(W, dW)
    # Curvature 2-form R_{jk} = dW_i + [W_j, W_k] (cyclic): M_{ii} = -G_{ii} = K_{jk}
    M_diag = []
    for idx, (j, k) in enumerate([(1, 2), (2, 0), (0, 1)]):
        comm = add3(matmul3(W[j], W[k]), matmul3(W[k], W[j]), Fr(-1))
        R_jk = add3(dW[idx], comm)
        # Extract component along e_i in skew3 basis: M[1][2] (idx=0), M[2][0] (idx=1), M[0][1] (idx=2)
        if idx == 0:
            M_diag.append(R_jk[1][2])
        elif idx == 1:
            M_diag.append(R_jk[2][0])
        else:
            M_diag.append(R_jk[0][1])
    return cs_pont, M_diag


def milnor_CS_float(a, b, c):
    """Float direct connection-form CS_Pont for irrational semi-axes."""
    A, B, C = a * a, b * b, c * c
    abc = a * b * c
    cs = [2.0 * A / abc, 2.0 * B / abc, 2.0 * C / abc]
    als = [(A - B - C) / abc, (B - C - A) / abc, (C - A - B) / abc]

    def sk(v):
        return [[0.0, v[2], -v[1]], [-v[2], 0.0, v[0]], [v[1], -v[0], 0.0]]

    W = [sk((als[0], 0.0, 0.0)), sk((0.0, als[1], 0.0)), sk((0.0, 0.0, als[2]))]
    dW = [[[-cs[i] * W[i][r][s] for s in range(3)] for r in range(3)] for i in range(3)]
    return -(abc / 4.0) * cs_density_so3_float(W, dW)


def part1_chiral_CS_sum_difference():
    print("=== Part 1: Exact Rational Chiral Chern-Simons Sum/Difference Identity ===")
    omega_r = [skew3((Fr(-1), Fr(0), Fr(0))), skew3((Fr(0), Fr(-1), Fr(0))), skew3((Fr(0), Fr(0), Fr(-1)))]
    d_omega_r = [add3(zero3(), omega_r[i], Fr(-2)) for i in range(3)]
    b_r = [skew3((Fr(1), Fr(0), Fr(0))), skew3((Fr(0), Fr(1), Fr(0))), skew3((Fr(0), Fr(0), Fr(1)))]
    db_r = [add3(zero3(), b_r[i], Fr(-2)) for i in range(3)]

    Ap = [add3(omega_r[i], b_r[i], Fr(1)) for i in range(3)]
    dAp = [add3(d_omega_r[i], db_r[i], Fr(1)) for i in range(3)]
    Am = [add3(omega_r[i], b_r[i], Fr(-1)) for i in range(3)]
    dAm = [add3(d_omega_r[i], db_r[i], Fr(-1)) for i in range(3)]

    def is_flat(A_arr, dA_arr):
        for idx, (j, k) in enumerate([(1, 2), (2, 0), (0, 1)]):
            comm = add3(matmul3(A_arr[j], A_arr[k]), matmul3(A_arr[k], A_arr[j]), Fr(-1))
            F_jk = add3(dA_arr[idx], comm)
            if any(F_jk[r][s] != 0 for r in range(3) for s in range(3)):
                return False
        return True

    flat_p = is_flat(Ap, dAp)
    flat_m = is_flat(Am, dAm)
    CS_p_pont = -Fr(1, 4) * cs_density_so3(Ap, dAp)
    CS_m_pont = -Fr(1, 4) * cs_density_so3(Am, dAm)
    CS_w_pont = -Fr(1, 4) * cs_density_so3(omega_r, d_omega_r)
    diff_su2 = Fr(1, 4) * (CS_p_pont - CS_m_pont)
    sum_pont = Fr(1, 2) * (CS_p_pont + CS_m_pont)

    p1_ok = (
        flat_p
        and flat_m
        and CS_p_pont == Fr(0)
        and CS_m_pont == Fr(-4)
        and CS_w_pont == Fr(-2)
        and diff_su2 == Fr(1)
        and sum_pont == CS_w_pont
    )
    check(
        "P1 Round S^3 chiral split: F(A^+/-)=0, CS_SU2(A^+)-CS_SU2(A^-)=1, avg=CS(omega)",
        p1_ok,
        f"CS_Pont(A^+)={CS_p_pont}, CS_Pont(A^-)={CS_m_pont}, CS_Pont(omega)={CS_w_pont}, diff_SU2={diff_su2}",
    )

    # P2: Generic anisotropic exact rational sum identity with off-shell Codazzi defect
    w_gen = [
        skew3((Fr(2, 3), Fr(-1, 5), Fr(3, 7))),
        skew3((Fr(-4, 5), Fr(1, 2), Fr(-2, 9))),
        skew3((Fr(5, 6), Fr(7, 8), Fr(-1, 3))),
    ]
    dw_gen = [
        skew3((Fr(-3, 4), Fr(2, 7), Fr(5, 9))),
        skew3((Fr(1, 6), Fr(-5, 8), Fr(3, 5))),
        skew3((Fr(4, 7), Fr(1, 3), Fr(-2, 5))),
    ]
    b_gen = [
        skew3((Fr(3, 5), Fr(1, 4), Fr(-2, 3))),
        skew3((Fr(1, 4), Fr(-5, 7), Fr(3, 8))),
        skew3((Fr(-2, 3), Fr(3, 8), Fr(4, 9))),
    ]
    db_gen = [
        skew3((Fr(2, 9), Fr(-3, 5), Fr(1, 7))),
        skew3((Fr(-1, 3), Fr(4, 5), Fr(-5, 6))),
        skew3((Fr(7, 8), Fr(-2, 7), Fr(1, 2))),
    ]
    Ap_g = [add3(w_gen[i], b_gen[i], Fr(1)) for i in range(3)]
    dAp_g = [add3(dw_gen[i], db_gen[i], Fr(1)) for i in range(3)]
    Am_g = [add3(w_gen[i], b_gen[i], Fr(-1)) for i in range(3)]
    dAm_g = [add3(dw_gen[i], db_gen[i], Fr(-1)) for i in range(3)]

    L_p = cs_density_so3(Ap_g, dAp_g)
    L_m = cs_density_so3(Am_g, dAm_g)
    L_w = cs_density_so3(w_gen, dw_gen)

    dwb = []
    for idx, (j, k) in enumerate([(1, 2), (2, 0), (0, 1)]):
        c1 = add3(matmul3(w_gen[j], b_gen[k]), matmul3(b_gen[k], w_gen[j]), Fr(-1))
        c2 = add3(matmul3(w_gen[k], b_gen[j]), matmul3(b_gen[j], w_gen[k]), Fr(-1))
        dwb.append(add3(db_gen[idx], add3(c1, c2, Fr(-1))))
    codazzi_defect = sum(tr3(matmul3(b_gen[i], dwb[i])) for i in range(3))
    sum_discrep = Fr(1, 2) * (L_p + L_m) - L_w
    sum_residual = sum_discrep - codazzi_defect
    check(
        "P2 Generic anisotropic chiral sum identity with off-shell Codazzi defect",
        sum_residual == Fr(0) and codazzi_defect != Fr(0),
        f"tr(b ^ d_omega b)={codazzi_defect}, residual={sum_residual}",
    )

    # C1 [control]: Off-shell Codazzi defect breaks on-shell sum equality; perturbed A^+ = omega + 2b breaks flatness
    Ap_bad = [add3(omega_r[i], b_r[i], Fr(2)) for i in range(3)]
    dAp_bad = [add3(d_omega_r[i], db_r[i], Fr(2)) for i in range(3)]
    flat_bad = is_flat(Ap_bad, dAp_bad)
    check(
        "C1 [control] Off-shell Codazzi breaks sum equality; A^+_bad = omega + 2 b is non-flat",
        (sum_discrep != Fr(0)) and (not flat_bad),
        f"off-shell sum_discrep={sum_discrep} != 0, is_flat(omega+2b)={flat_bad}",
    )


def part2_milnor_CS_schur_obstruction():
    print("\n=== Part 2: Exact 3-Parameter Milnor SU(2) Gravitational Chern-Simons & Schur Obstruction ===")
    test_triples = [
        (Fr(1), Fr(1), Fr(1)),
        (Fr(1), Fr(1), Fr(2, 3)),
        (Fr(1), Fr(1), Fr(4, 3)),
        (Fr(3, 2), Fr(4, 5), Fr(7, 3)),
        (Fr(5, 4), Fr(6, 5), Fr(7, 6)),
        (Fr(11, 10), Fr(12, 10), Fr(13, 10)),
    ]
    all_match = True
    schur_ok = True
    u_milnor_count = 0
    u_milnor_obstructed = True
    for (a, b, c) in test_triples:
        A, B, C = a * a, b * b, c * c
        X, Y, Z = B + C - A, C + A - B, A + B - C
        S3 = A * (A - B) * (A - C) + B * (B - C) * (B - A) + C * (C - A) * (C - B)
        cs_dir, M_diag = milnor_connection_and_curvature(a, b, c, orient=1)
        cs_xyz = Fr(-4) + Fr(2) * X * Y * Z / (A * B * C)
        cs_schur = Fr(-2) - Fr(2) * S3 / (A * B * C)
        all_match = all_match and (cs_dir == cs_xyz == cs_schur)
        if A == B == C:
            schur_ok = schur_ok and (S3 == 0 and cs_dir == Fr(-2))
        else:
            schur_ok = schur_ok and (S3 > 0 and cs_dir < Fr(-2))
            P1 = 2 * A * (B + C) + (B - C) ** 2 - 3 * A * A
            P2 = 2 * B * (C + A) + (C - A) ** 2 - 3 * B * B
            P3 = 2 * C * (A + B) + (A - B) ** 2 - 3 * C * C
            all_match = all_match and (M_diag == [P1 / (A * B * C), P2 / (A * B * C), P3 / (A * B * C)])
            if P1 > 0 and P2 > 0 and P3 > 0:
                u_milnor_count += 1
                cs_tilde = cs_dir / Fr(2)
                u_milnor_obstructed = u_milnor_obstructed and (Fr(-2) < cs_tilde < Fr(-1))

    # KS degenerate seam C = lam^2 = 4/3 (A = B = 1): exact rational + float direct connection cross-check
    A_s, B_s, C_s = Fr(1), Fr(1), Fr(4, 3)
    X_s, Y_s, Z_s = B_s + C_s - A_s, C_s + A_s - B_s, A_s + B_s - C_s
    dCS_seam = (Fr(-4) + Fr(2) * X_s * Y_s * Z_s / (A_s * B_s * C_s)) - Fr(-2)
    dCS_seam_float = milnor_CS_float(1.0, 1.0, 2.0 / math.sqrt(3.0)) - (-2.0)
    seam_float_err = abs(dCS_seam_float - float(dCS_seam))

    p3_ok = (
        all_match
        and schur_ok
        and u_milnor_count >= 3
        and u_milnor_obstructed
        and dCS_seam == Fr(-2, 9)
        and seam_float_err < 1e-13
    )
    check(
        "P3 Milnor 3-parameter CS_Pont, Schur S_3 >= 0, U_Milnor -2 < CS_tilde < -1, & KS seam",
        p3_ok,
        f"6/6 exact triples matched, U_Milnor non-round tested={u_milnor_count}, "
        f"seam Delta CS_Pont={dCS_seam}, eta_sig={dCS_seam / 3}, eta_D={dCS_seam / 12}, float_err={seam_float_err:.2e}",
    )

    # C2 [control]: Orientation flip reverses CS_Pont; prolate (1, 1, 2) outside U_Milnor exits (-2, -1)
    cs_flip, _ = milnor_connection_and_curvature(Fr(5, 4), Fr(6, 5), Fr(7, 6), orient=-1)
    cs_std, _ = milnor_connection_and_curvature(Fr(5, 4), Fr(6, 5), Fr(7, 6), orient=1)
    cs_out, M_out = milnor_connection_and_curvature(Fr(1), Fr(1), Fr(2), orient=1)
    cs_tilde_out = cs_out / Fr(2)
    c2_ok = (cs_flip == -cs_std) and (cs_flip > Fr(2)) and (M_out[2] < Fr(0)) and (cs_tilde_out <= Fr(-2))
    check(
        "C2 [control] Orientation flip reverses CS_Pont; outside-U_Milnor (1,1,2) exits (-2, -1)",
        c2_ok,
        f"CS_flip={cs_flip} = -CS_std ({cs_std}); (1,1,2): M_33={M_out[2]} < 0, CS_tilde={cs_tilde_out} <= -2",
    )


def part3_berger_spectral_eta_invariants():
    print("\n=== Part 3: Direct SU(2) Spectral Verification of APS eta_sig & Hitchin eta_D on Berger S^3_lam ===")

    def eta_sig_reg(lam, t, j_max_twice):
        sqt = math.sqrt(t)
        acc = 0.0
        for two_j in range(0, j_max_twice + 1):
            j = 0.5 * two_j
            mult = two_j + 1
            if two_j == 0:
                for mu in (-2.0 / lam, -2.0 / lam, -2.0 * lam):
                    acc += mult * math.copysign(1.0, mu) * math.erfc(abs(mu) * sqt)
                continue
            mu_edge = -2.0 * (j + 1.0) / lam
            acc += mult * 2.0 * math.copysign(1.0, mu_edge) * math.erfc(abs(mu_edge) * sqt)
            mu_near = -2.0 * lam - 2.0 * j / lam
            acc += mult * 2.0 * math.copysign(1.0, mu_near) * math.erfc(abs(mu_near) * sqt)
            for idx in range(1, two_j):
                m = -j + idx
                disc = lam * lam + 4.0 * j * (j + 1.0) + 4.0 * m * m * (1.0 / (lam * lam) - 1.0)
                rad = math.sqrt(disc)
                for mu in (-lam + rad, -lam - rad):
                    acc += mult * math.copysign(1.0, mu) * math.erfc(abs(mu) * sqt)
        return acc

    def eta_D_reg(lam, t, j_max_twice):
        sqt = math.sqrt(t)
        acc = 0.0
        for two_j in range(0, j_max_twice + 1):
            j = 0.5 * two_j
            mult = two_j + 1
            mu_unc = (lam * lam + 2.0) / (2.0 * lam) + (2.0 * j) / lam
            acc += mult * 2.0 * math.copysign(1.0, mu_unc) * math.erfc(abs(mu_unc) * sqt)
            for k in range(1, two_j + 1):
                m_half = (two_j - 2 * k + 1) / lam
                rad = math.sqrt(m_half * m_half + 4.0 * k * (two_j + 1 - k))
                for mu in (0.5 * lam + rad, 0.5 * lam - rad):
                    if abs(mu) < 1e-12:
                        continue
                    acc += mult * math.copysign(1.0, mu) * math.erfc(abs(mu) * sqt)
        return acc

    def richardson_eta(fn, lam):
        e1 = fn(lam, 0.012, 240)
        e2 = fn(lam, 0.006, 300)
        e3 = fn(lam, 0.003, 380)
        r12 = 2.0 * e2 - e1
        r23 = 2.0 * e3 - e2
        return (4.0 * r23 - r12) / 3.0

    # Verify Prop. 40.1 co-closed 1-form curl multiplicity 2(m^2 - 1) at lam = 1 for m = 2..6:
    mult_by_abs_m = {}
    for two_j in range(0, 14):
        j = 0.5 * two_j
        mult = two_j + 1
        if two_j == 0:
            for mu in (-2, -2, -2):
                mult_by_abs_m[abs(mu)] = mult_by_abs_m.get(abs(mu), 0) + mult
            continue
        for mu_val, cnt in [(-2 * (j + 1), 2), (-2 - 2 * j, 2)]:
            key = int(round(abs(mu_val)))
            mult_by_abs_m[key] = mult_by_abs_m.get(key, 0) + mult * cnt
        for idx in range(1, two_j):
            rad = 2 * j + 1
            for mu_val in (-1 + rad, -1 - rad):
                key = int(round(abs(mu_val)))
                mult_by_abs_m[key] = mult_by_abs_m.get(key, 0) + mult
    # Note: at round S^3, each eigenvalue +/- m occurs with multiplicity m^2 - 1 (total |mu|=m is 2(m^2-1)
    # except left-invariant m=2 has +2 and -2 split across j=0 and j=1 -> check total for m=2..6):
    # Wait: total count of |mu| = m in the full co-closed 1-form spectrum equals 2(m^2 - 1):
    mult_ok = all(mult_by_abs_m.get(m, 0) == 2 * (m * m - 1) for m in range(2, 7))

    # P4: Spectral eta_sig and eta_D at lam in {0.6, 1.0, 2/sqrt(3), 1.5}
    max_sig_err = 0.0
    max_dir_err = 0.0
    max_ratio_err = 0.0
    esig_15 = 0.0
    details = []
    for label, lam in [("0.6", 0.6), ("1.0", 1.0), ("2/sqrt3", 2.0 / math.sqrt(3.0)), ("1.5", 1.5)]:
        esig = richardson_eta(eta_sig_reg, lam)
        edir = richardson_eta(eta_D_reg, lam)
        want_sig = -(2.0 / 3.0) * ((lam * lam - 1.0) ** 2)
        want_dir = -(1.0 / 6.0) * ((lam * lam - 1.0) ** 2)
        max_sig_err = max(max_sig_err, abs(esig - want_sig))
        max_dir_err = max(max_dir_err, abs(edir - want_dir))
        if abs(lam - 1.0) > 1e-6:
            max_ratio_err = max(max_ratio_err, abs(esig / edir - 4.0))
        if abs(lam - 1.5) < 1e-12:
            esig_15 = esig
        details.append(f"lam={label}: sig={esig:+.6f}, D={edir:+.6f}")

    check(
        "P4 Berger spectral eta_sig, eta_D (4 lambdas), ratio=4, & round 2(m^2-1) mult",
        mult_ok and max_sig_err < 1e-5 and max_dir_err < 1e-5 and max_ratio_err < 1e-4,
        f"mult_2(m^2-1)_ok={mult_ok}, max_sig_err={max_sig_err:.2e}, max_dir_err={max_dir_err:.2e}, "
        f"ratio_err={max_ratio_err:.2e}; " + "; ".join(details),
    )

    # P5: Hitchin harmonic spinor zero-mode crossing at lam = 4 (j=1/2, k=1, mult=2) -> jump +4 at lam = 4.2
    two_j_h, k_h = 1, 1
    lam_zero = 4.0
    m_half_z = (two_j_h - 2 * k_h + 1) / lam_zero
    rad_z = math.sqrt(m_half_z * m_half_z + 4.0 * k_h * (two_j_h + 1 - k_h))
    eig_at_4 = 0.5 * lam_zero - rad_z

    lam_past = 4.2
    e1 = eta_D_reg(lam_past, 0.012, 340)
    e2 = eta_D_reg(lam_past, 0.006, 440)
    e3 = eta_D_reg(lam_past, 0.003, 560)
    edir_past = (4.0 * (2.0 * e3 - e2) - (2.0 * e2 - e1)) / 3.0
    smooth_past = -(1.0 / 6.0) * ((lam_past * lam_past - 1.0) ** 2)
    want_past = smooth_past + 4.0
    past_err = abs(edir_past - want_past)
    check(
        "P5 Hitchin zero mode at lam=4 (mult 2) & spectral-flow jump +4 at lam=4.2",
        abs(eig_at_4) < 1e-15 and past_err < 0.05,
        f"eig(lam=4)={eig_at_4:.2e}, eta_D(4.2)={edir_past:.5f}, target={want_past:.5f}, err={past_err:.4f}",
    )

    # C3 [control]: Smooth polynomial without +4 jump fails at lam=4.2; wrong-sign +(2/3)(lam^2-1)^2 fails at lam=1.5
    no_jump_err = abs(edir_past - smooth_past)
    wrong_sign_err = abs(esig_15 - (+(2.0 / 3.0) * ((1.5 * 1.5 - 1.0) ** 2)))
    check(
        "C3 [control] Omitting +4 spectral jump at lam=4.2 and wrong-sign eta_sig at lam=1.5 both fail",
        no_jump_err > 3.9 and wrong_sign_err > 2.0,
        f"|eta_D(4.2) - smooth|={no_jump_err:.4f} (~4), |eta_sig(1.5) - (+2/3)(lam^2-1)^2|={wrong_sign_err:.4f}",
    )


def part4_quadratic_TT_duality_and_row10():
    print("\n=== Part 4: Quadratic n=3 Chiral TT Pairing (Delta CS_Pont vs MB Thm 5.5 Delta J) ===")

    def p_add(x, y):
        return (x[0] + y[0], x[1] + y[1], x[2] + y[2])

    def p_sub(x, y):
        return (x[0] - y[0], x[1] - y[1], x[2] - y[2])

    def p_mul(x, y):
        return (x[0] * y[0], x[0] * y[1] + x[1] * y[0], x[0] * y[2] + x[1] * y[1] + x[2] * y[0])

    def p_div(x, y):
        c0 = x[0] / y[0]
        c1 = (x[1] - c0 * y[1]) / y[0]
        c2 = (x[2] - c0 * y[2] - c1 * y[1]) / y[0]
        return (c0, c1, c2)

    def P_of(U, V, W):
        t1 = p_mul((Fr(2) * U[0], Fr(2) * U[1], Fr(2) * U[2]), p_add(V, W))
        t2 = p_mul(p_sub(V, W), p_sub(V, W))
        t3 = p_mul((Fr(3) * U[0], Fr(3) * U[1], Fr(3) * U[2]), U)
        return p_sub(p_add(t1, t2), t3)

    def quadratic_variation(h1, h2, h3):
        A = (Fr(1), h1, Fr(0))
        B = (Fr(1), h2, Fr(0))
        C = (Fr(1), h3, Fr(0))
        S3 = p_add(
            p_add(p_mul(A, p_mul(p_sub(A, B), p_sub(A, C))), p_mul(B, p_mul(p_sub(B, C), p_sub(B, A)))),
            p_mul(C, p_mul(p_sub(C, A), p_sub(C, B))),
        )
        ABC = p_mul(A, p_mul(B, C))
        dCS_poly = p_div((Fr(-2) * S3[0], Fr(-2) * S3[1], Fr(-2) * S3[2]), ABC)

        P1, P2, P3 = P_of(A, B, C), P_of(B, C, A), P_of(C, A, B)
        S_sum = p_add(p_add(P1, P2), P3)
        num = p_mul(p_mul(P1, p_mul(P2, P3)), p_mul(p_add(P1, P2), p_mul(p_add(P2, P3), p_add(P3, P1))))
        num = (Fr(512) * num[0], Fr(512) * num[1], Fr(512) * num[2])
        den = p_mul(
            p_mul(p_add(S_sum, P1), p_add(S_sum, P1)),
            p_mul(p_mul(p_add(S_sum, P2), p_add(S_sum, P2)), p_mul(p_add(S_sum, P3), p_add(S_sum, P3))),
        )
        FJ_poly = p_div(num, den)
        return dCS_poly, FJ_poly

    # P6: Traceless n = 3 chiral TT mode (h1 + h2 + h3 == 0)
    h1, h2, h3 = Fr(2, 5), Fr(-3, 7), Fr(1, 35)
    h_sq = h1 * h1 + h2 * h2 + h3 * h3
    dCS_poly, FJ_poly = quadratic_variation(h1, h2, h3)
    dJ_div_pi2 = FJ_poly[2]
    ratio_div_pi2 = dJ_div_pi2 / dCS_poly[2]
    p6_ok = (
        (h1 + h2 + h3 == Fr(0))
        and dCS_poly[0] == Fr(0)
        and dCS_poly[1] == Fr(0)
        and dCS_poly[2] == Fr(-3) * h_sq
        and FJ_poly[0] == Fr(1)
        and FJ_poly[1] == Fr(0)
        and dJ_div_pi2 == Fr(-9) * h_sq
        and ratio_div_pi2 == Fr(3)
    )
    check(
        "P6 Exact O(eps^2) n=3 chiral TT variation: Delta CS_Pont = -3||h||^2, Delta J = -9pi^2||h||^2",
        p6_ok,
        f"dCS/||h||^2={dCS_poly[2] / h_sq}, dJ/(pi^2 ||h||^2)={dJ_div_pi2 / h_sq}, ratio/pi^2={ratio_div_pi2}",
    )

    # C4 [control]: Pure conformal trace mode h = (1/2, 1/2, 1/2) gives 0 != -3||h||^2 and 0 != -9||h||^2
    ht = Fr(1, 2)
    h_sq_tr = Fr(3) * ht * ht
    dCS_tr, FJ_tr = quadratic_variation(ht, ht, ht)
    c4_ok = (dCS_tr[2] == Fr(0) != Fr(-3) * h_sq_tr) and (FJ_tr[2] == Fr(0) != Fr(-9) * h_sq_tr)
    check(
        "C4 [control] Pure conformal trace mode h=(1/2,1/2,1/2) gives Delta CS_Pont=0, Delta J=0 (not TT law)",
        c4_ok,
        f"dCS_trace={dCS_tr[2]} (TT law would give {Fr(-3) * h_sq_tr}), dJ_trace/pi^2={FJ_tr[2]}",
    )


def part5_row72_slip_helicity_hopf_berger():
    print("\n=== Part 5: Slip Helicity (Row 72) & Hopf Beltrami -> §40a.6 Threading Berger Squashing ===")
    # P7a: Exact rational 4D exterior algebra at rational point x = (1/5, 2/5, 2/5, 4/5) on unit S^3 subset R^4
    x = (Fr(1, 5), Fr(2, 5), Fr(2, 5), Fr(4, 5))
    norm2_x = sum(xi * xi for xi in x)
    # Unit Hopf 1-form alpha = x_1 dx_2 - x_2 dx_1 + x_3 dx_4 - x_4 dx_3 = (-x2, x1, -x4, x3)
    alpha = (-x[1], x[0], -x[3], x[2])
    # Quaternionic orthonormal tangent frame of T_x S^3 (right-handed with outward normal n = x):
    e1 = (-x[1], x[0], -x[3], x[2])   # == alpha^sharp
    e2 = (-x[2], x[3], x[0], -x[1])
    e3 = (-x[3], -x[2], x[1], x[0])
    frame = (x, e1, e2, e3)

    def dot4(u, v):
        return sum(u[i] * v[i] for i in range(4))

    def det4(M):
        # Exact Fraction 4x4 determinant via Bareiss / Gaussian elimination
        A = [list(row) for row in M]
        det = Fr(1)
        for col in range(4):
            piv = next(r for r in range(col, 4) if A[r][col] != 0)
            if piv != col:
                A[col], A[piv] = A[piv], A[col]
                det = -det
            d = A[col][col]
            det *= d
            for r in range(col + 1, 4):
                f = A[r][col] / d
                for c in range(col, 4):
                    A[r][c] -= f * A[col][c]
        return det

    # Verify orthonormality & positive orientation det([x, e1, e2, e3]) == +1:
    gram_ok = all(dot4(frame[i], frame[j]) == Fr(1 if i == j else 0) for i in range(4) for j in range(4))
    orient_det = det4(frame)

    # Exterior derivative d alpha = 2 (dx_1 ^ dx_2 + dx_3 ^ dx_4): antisymmetric 4x4 matrix D[i][j] = d alpha(d_i, d_j)
    d_alpha = [
        [Fr(0), Fr(2), Fr(0), Fr(0)],
        [Fr(-2), Fr(0), Fr(0), Fr(0)],
        [Fr(0), Fr(0), Fr(0), Fr(2)],
        [Fr(0), Fr(0), Fr(-2), Fr(0)],
    ]

    def eval_2form(F, u, v):
        return sum(F[i][j] * u[i] * v[j] for i in range(4) for j in range(4))

    # Hodge dual *_{S^3}(d alpha) in orthonormal frame (e1, e2, e3):
    # (*d alpha)(e_a) = d alpha(e_b, e_c) for cyclic (a, b, c)
    star_da = (eval_2form(d_alpha, e2, e3), eval_2form(d_alpha, e3, e1), eval_2form(d_alpha, e1, e2))
    alpha_in_frame = (dot4(alpha, e1), dot4(alpha, e2), dot4(alpha, e3))
    # 3-form density (alpha ^ d alpha)(e1, e2, e3) = sum_cyc alpha(e_a) * d alpha(e_b, e_c):
    helicity_density = sum(alpha_in_frame[i] * star_da[i] for i in range(3))
    # Normalized Abelian CS / Hopf linking number k_CS(alpha) = (1/(4 pi^2)) * (helicity_density * 2 pi^2) = helicity_density / 2:
    k_cs_hopf = helicity_density / Fr(2)

    # P7b: §40a.6 threading metric ds^2 = (d sigma + Omega alpha)^2 + gamma_{S^3} => constant-sigma slice
    # g_slip = diag(1, 1, 1 + Omega^2) = Berger g_lam with lam^2 = 1 + Omega^2.
    # Compute curvature M = -G and CS_Pont directly from Milnor connection on exact Pythagorean rationals
    # (Omega = 0 -> lam = 1; Omega = 3/4 -> lam = 5/4; Omega = 5/12 -> lam = 13/12) + float at seam Omega^2 = 1/3:
    pyth_ok = True
    for Omega, lam in [(Fr(0), Fr(1)), (Fr(3, 4), Fr(5, 4)), (Fr(5, 12), Fr(13, 12))]:
        Omega2 = Omega * Omega
        lam2 = lam * lam
        # Induced constant-sigma 3-metric entry g_{33} from 4D threading metric:
        g33 = Fr(1) + Omega2
        cs_dir, M_diag = milnor_connection_and_curvature(Fr(1), Fr(1), lam, orient=1)
        dCS = cs_dir - Fr(-2)
        P1_from_M = lam2 * M_diag[0]
        P3_from_M = lam2 * M_diag[2]
        pyth_ok = (
            pyth_ok
            and (g33 == lam2)
            and (dCS == Fr(-2) * Omega2 * Omega2)
            and (P1_from_M == (Fr(1) + Omega2) ** 2)
            and (P3_from_M == (Fr(1) + Omega2) * (Fr(1) - Fr(3) * Omega2))
        )

    # Direct float connection check at Omega^2 in {1/12, 1/6, 1/3} (including KS seam det(M) = 0 at Omega^2 = 1/3):
    max_float_err = 0.0
    seam_ok = True
    for Omega2 in [Fr(1, 12), Fr(1, 6), Fr(1, 3)]:
        lam = math.sqrt(float(Fr(1) + Omega2))
        dCS_num = milnor_CS_float(1.0, 1.0, lam) - (-2.0)
        dCS_ex = Fr(-2) * Omega2 * Omega2
        max_float_err = max(max_float_err, abs(dCS_num - float(dCS_ex)))
        if Omega2 == Fr(1, 3):
            P3_seam = (Fr(1) + Omega2) * (Fr(1) - Fr(3) * Omega2)
            seam_ok = (P3_seam == Fr(0)) and (dCS_ex == Fr(-2, 9)) and (dCS_ex / Fr(3) == Fr(-2, 27)) and (dCS_ex / Fr(12) == Fr(-1, 54))

    p7_ok = (
        norm2_x == Fr(1)
        and gram_ok
        and orient_det == Fr(1)
        and star_da == tuple(Fr(2) * a_i for a_i in alpha_in_frame)
        and helicity_density == Fr(2)
        and k_cs_hopf == Fr(1)
        and pyth_ok
        and max_float_err < 1e-13
        and seam_ok
    )
    check(
        "P7 Hopf Beltrami (*d alpha = 2 alpha, k_CS = +1) & threading Berger CS/curvature up to Omega^2 = 1/3",
        p7_ok,
        f"*d alpha={star_da}, 2*alpha={tuple(Fr(2) * v for v in alpha_in_frame)}, k_CS={k_cs_hopf}, "
        f"float_err={max_float_err:.2e}, seam(Omega^2=1/3): dCS=-2/9, eta_sig=-2/27, eta_D=-1/54",
    )

    # C5 [control]: Supercritical slip Omega^2 = 9/16 > 1/3 (Omega = 3/4, lam = 5/4) gives M_33 < 0;
    # exact tangent gradient 1-form A_grad = d(psi) - (x . grad psi)(x . dx) for psi = x_1 x_2 + x_3^2
    # has nonzero ambient exterior derivative dA_{ij} = (d_j g) x_i - (d_i g) x_j (g = 2 psi) in R^4,
    # whose pullback to T_x S^3 vanishes identically -> zero helicity:
    _, M_super = milnor_connection_and_curvature(Fr(1), Fr(1), Fr(5, 4), orient=1)
    grad_psi = (x[1], x[0], Fr(2) * x[2], Fr(0))
    g_val = dot4(x, grad_psi)  # == 2 * (x_1 x_2 + x_3^2)
    grad_g = (Fr(2) * x[1], Fr(2) * x[0], Fr(4) * x[2], Fr(0))
    A_grad = tuple(grad_psi[i] - g_val * x[i] for i in range(4))
    F_grad = [[grad_g[j] * x[i] - grad_g[i] * x[j] for j in range(4)] for i in range(4)]
    ambient_nonzero = any(F_grad[i][j] != Fr(0) for i in range(4) for j in range(4))
    star_d_grad = (eval_2form(F_grad, e2, e3), eval_2form(F_grad, e3, e1), eval_2form(F_grad, e1, e2))
    grad_helicity = sum(dot4(A_grad, frame[i + 1]) * star_d_grad[i] for i in range(3))
    c5_ok = (M_super[2] < Fr(0)) and ambient_nonzero and (grad_helicity == Fr(0))
    check(
        "C5 [control] Supercritical slip Omega^2=9/16 > 1/3 gives M_33 < 0; gradient 1-form has 0 helicity",
        c5_ok,
        f"Omega=3/4: M_33={M_super[2]} < 0; ambient dA!=0 ({ambient_nonzero}), pullback helicity={grad_helicity}",
    )


if __name__ == "__main__":
    part1_chiral_CS_sum_difference()
    part2_milnor_CS_schur_obstruction()
    part3_berger_spectral_eta_invariants()
    part4_quadratic_TT_duality_and_row10()
    part5_row72_slip_helicity_hopf_berger()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
