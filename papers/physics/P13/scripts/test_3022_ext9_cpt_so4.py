#!/usr/bin/env python3
r"""test_3022_ext9_cpt_so4 — CPT as connected SO(4)/Spin(4) rotation, spin-statistics, sector audit, SO(5) conformal CPT, and hard wall.

Serves: derivation §107 (row 158), §4b (Prop. 4b.1, Prop. 4b.6), §40.5, §4a.2, §46, Remark 4.3a, Row 23.

Conventions:
  - Euclidean E^4 coordinates (x_1, x_2, x_3, x_4 = w) with signature (+, +, +, +).
  - Hermitian 4x4 Euclidean gamma matrices gamma_1..gamma_4 ({gamma_mu, gamma_nu} = 2 delta_{mu nu} I_4),
    gamma_5 = gamma_1 gamma_2 gamma_3 gamma_4 = diag(I_2, -I_2), P_L = (I_4 + gamma_5)/2, P_R = (I_4 - gamma_5)/2,
    charge conjugation matrix C = gamma_2 gamma_4 (C gamma_mu^T C^{-1} = -gamma_mu).
  - Pure Python stdlib float64 / complex128 arithmetic; tolerances stated per claim.

Pre-registered claims:
  P1 [numeric, tol 1e-14] Connected Spin(4) paths U_pm(phi) = exp((phi/2) g1 g4) exp(+- (phi/2) g2 g3):
     Hermitian Clifford algebra, g4 P_L g4 == P_R, U_pm(phi) unitary with det = 1 and vector rotation
     R(phi) in SO(4) along phi in {0, 0.7, 1.9, pi}, U_+(pi) == +gamma_5, U_-(pi) == -gamma_5,
     U_+(pi) U_-(pi) == -I_4 (2 pi spin-statistics sign), U_+(pi) g_mu U_+(pi)^{-1} == -g_mu, and
     O(4) determinants det(P) = -1, det(theta) = -1, det(P * theta) = det(-I_4) = +1.
  P2 [numeric, tol 1e-15] Lone chiral Weyl propagator S_L(x): P (g4 S_L(P x) g4) and C (C S_L(-x)^T C^{-1})
     each map S_L into the orthogonal R-L block (||P_L S_P|| < 1e-15, ||P_L S_C|| < 1e-15, 100% breaking),
     while CP and CPT (U_cpt S_L(-x) U_cpt^{-1}) each preserve S_L(x) identically.
  P3 [numeric, tol 1e-12] 3-generation Jarlskog-CP-violating CKM Yukawa sector (12x12 D_CKM(p)):
     explicit complex 3x3 M_u, M_d satisfy |Re J| < 1e-12, |Im J| > 1, CP flips J -> -J, while CPT
     preserves D_CKM(p) (U_cpt_12 D_CKM(-p) U_cpt_12^{-1} == D_CKM(p), tol 1e-15) and locks particle and
     antiparticle squared-mass traces Tr((M M^dag)^k) == Tr((M* M^T)^k) for k = 1, 2, 3 (tol 1e-13).
  P4 [numeric, tol 1e-14] QCD topological charge density Q = eps_{mnrs} F_{mn} F_{rs} (|Q_0| > 1):
     P and theta flip Q -> -Q, C preserves Q -> +Q (so CP flips Q -> -Q), and CPT (-I_4) preserves Q -> +Q;
     closed-leaf collar Dirac operator D(k, K) = i sum_{j=1}^3 k_j g_j + (i k_4 + K/2) g_4 is invariant
     under full CPT (k -> -k, K -> -K, conjugation by gamma_5, tol 1e-15).
  P5 [numeric, tol 1e-8] Closed-leaf S^3(ell)/S^4(ell) conformal CPT (ell = 2.4):
     finite-difference 3x3 tangent-space differentials in right-handed orthonormal frames on S^3(ell)
     at a generic point give det(dA|_{TS^3}) == +1 and det(dP_0|_{TS^3}) == -1 (tol 1e-11);
     Psi_CPT = Theta_inv o P_0 lifts stereographically to diag(+1,-1,-1,-1,-1) in SO(5) (tol 1e-14),
     preserves S^4 chord distance (tol 1e-14), and has 4D Jacobian det(J) == (ell^2/|X_0|^2)^4 > 0 (tol 1e-8).
  P6 [numeric, tol 1e-15] Leaf-frame hard step wall |k| <= Lam (Lam = 3.0, m = 0.7): continuous (x_1, w)
     boost rotation (phi = 0.6) breaks walled scalar propagator G_Lam^{(m)} by relative defect > 0.05,
     while CPT inversion (-I_4) has residual < 1e-15 on radial walled scalar and Dirac propagators and
     on an explicit 3D Cartesian lattice ball |k| <= Lam Dirac propagator.
  C1 [control] U_+(pi/2) fails vector inversion U g_mu U^{-1} == -g_mu (err > 1.0), and in 3D total
     inversion -I_3 has det(-I_3) = -1 (outside SO(3)).
  C2 [control] Reversing advance alone (k_4 -> -k_4, K -> -K without spatial inversion and spinor conjugation)
     breaks invariance of the collar Dirac operator D(k, K) (err > 1.0).
  C3 [control] Shifting the 3D momentum cutoff ball to |k - k_0| <= Lam (k_0 = (0.7, -0.4, 0.5), breaking
     k -> -k symmetry) breaks CPT invariance of the 3D lattice walled Dirac propagator (rel defect > 0.05).
"""
import cmath
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def matmul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def matT(A):
    n = len(A)
    return [[A[j][i] for j in range(n)] for i in range(n)]


def matdag(A):
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]


def matadd(A, B, s=1.0):
    n = len(A)
    return [[A[i][j] + s * B[i][j] for j in range(n)] for i in range(n)]


def scale(c, A):
    return [[c * x for x in row] for row in A]


def matnorm(A):
    return max(abs(x) for row in A for x in row)


def det3c(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def det4c(A):
    tot = 0j
    for c in range(4):
        sub = [[A[r][k] for k in range(4) if k != c] for r in range(1, 4)]
        tot += (1 if c % 2 == 0 else -1) * A[0][c] * det3c(sub)
    return tot


def kron(A, B):
    na, nb = len(A), len(B)
    out = [[0j] * (na * nb) for _ in range(na * nb)]
    for i in range(na):
        for j in range(na):
            for p in range(nb):
                for q in range(nb):
                    out[i * nb + p][j * nb + q] = A[i][j] * B[p][q]
    return out


def build_gammas():
    s1 = [[0, 1], [1, 0]]
    s2 = [[0, -1j], [1j, 0]]
    s3 = [[1, 0], [0, -1]]
    I2 = [[1, 0], [0, 1]]
    Z2 = [[0, 0], [0, 0]]

    def blk(A, B, C, D):
        return [A[0] + B[0], A[1] + B[1], C[0] + D[0], C[1] + D[1]]

    g1 = blk(Z2, scale(-1j, s1), scale(1j, s1), Z2)
    g2 = blk(Z2, scale(-1j, s2), scale(1j, s2), Z2)
    g3 = blk(Z2, scale(-1j, s3), scale(1j, s3), Z2)
    g4 = blk(Z2, I2, I2, Z2)
    gs = [g1, g2, g3, g4]
    g5 = matmul(matmul(g1, g2), matmul(g3, g4))
    I4 = blk(I2, Z2, Z2, I2)
    PL = scale(0.5, matadd(I4, g5, 1.0))
    PR = scale(0.5, matadd(I4, g5, -1.0))
    return gs, g5, I4, PL, PR


def verify_part1_spin4_path_and_tomita():
    gs, g5, I4, PL, PR = build_gammas()
    g1, g2, g3, g4 = gs

    cliff_err = 0.0
    for mu in range(4):
        cliff_err = max(cliff_err, matnorm(matadd(matdag(gs[mu]), gs[mu], -1.0)))
        for nu in range(4):
            ac = matadd(matmul(gs[mu], gs[nu]), matmul(gs[nu], gs[mu]), 1.0)
            want = scale(2.0 if mu == nu else 0.0, I4)
            cliff_err = max(cliff_err, matnorm(matadd(ac, want, -1.0)))
    chiral_swap_err = matnorm(matadd(matmul(matmul(g4, PL), g4), PR, -1.0))

    g14 = matmul(g1, g4)
    g23 = matmul(g2, g3)
    gen_err = max(
        matnorm(matadd(matmul(g14, g14), scale(-1.0, I4), -1.0)),
        matnorm(matadd(matmul(g23, g23), scale(-1.0, I4), -1.0)),
        matnorm(matadd(matmul(g14, g23), matmul(g23, g14), -1.0)),
    )

    def U_path(phi, sign=1.0):
        A = matadd(scale(math.cos(0.5 * phi), I4), scale(math.sin(0.5 * phi), g14), 1.0)
        B = matadd(scale(math.cos(0.5 * phi), I4), scale(sign * math.sin(0.5 * phi), g23), 1.0)
        return matmul(A, B)

    max_so4_err = 0.0
    max_u_err = 0.0
    for phi in [0.0, 0.7, 1.9, math.pi]:
        for sgn in (1.0, -1.0):
            U = U_path(phi, sgn)
            Uinv = matdag(U)
            max_u_err = max(max_u_err, matnorm(matadd(matmul(U, Uinv), I4, -1.0)), abs(det4c(U) - 1.0))
            R = [[0.0] * 4 for _ in range(4)]
            for mu in range(4):
                rot_g = matmul(matmul(U, gs[mu]), Uinv)
                for nu in range(4):
                    prod = matmul(rot_g, gs[nu])
                    tr = sum(prod[i][i] for i in range(4)) / 4.0
                    max_so4_err = max(max_so4_err, abs(tr.imag))
                    R[mu][nu] = tr.real
            RtR = matmul(matT(R), R)
            max_so4_err = max(max_so4_err, matnorm(matadd(RtR, I4, -1.0)), abs(det4c(R) - 1.0))

    U_plus_pi = U_path(math.pi, +1.0)
    U_minus_pi = U_path(math.pi, -1.0)
    end_err = max(
        matnorm(matadd(U_plus_pi, g5, -1.0)),
        matnorm(matadd(U_minus_pi, scale(-1.0, g5), -1.0)),
        matnorm(matadd(matmul(U_plus_pi, U_minus_pi), scale(-1.0, I4), -1.0)),
    )
    inv_g_err = max(
        matnorm(matadd(matmul(matmul(U_plus_pi, gs[mu]), matdag(U_plus_pi)), scale(-1.0, gs[mu]), -1.0))
        for mu in range(4)
    )

    P_vec = [[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1]]
    th_vec = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]]
    inv_vec = matmul(P_vec, th_vec)
    det_ok = (
        abs(det4c(P_vec) - (-1.0)) < 1e-15
        and abs(det4c(th_vec) - (-1.0)) < 1e-15
        and abs(det4c(inv_vec) - 1.0) < 1e-15
    )

    check(
        "P1 Connected Spin(4) paths U_pm(phi), U_+(pi)=+g5, U_+(pi)U_-(pi)=-I_4, -I_4 in SO(4), O(4) dets",
        max(cliff_err, chiral_swap_err, gen_err, max_u_err, max_so4_err, end_err, inv_g_err) < 1e-14 and det_ok,
        f"max_so4_err={max_so4_err:.2e}, end_err={end_err:.2e}, inv_g_err={inv_g_err:.2e}",
    )

    # C1 [control]: U_+(pi/2) fails vector inversion; 3D total inversion -I_3 has det = -1 (not in SO(3))
    U_half = U_path(0.5 * math.pi, +1.0)
    half_inv_err = max(
        matnorm(matadd(matmul(matmul(U_half, gs[mu]), matdag(U_half)), scale(-1.0, gs[mu]), -1.0))
        for mu in range(4)
    )
    det_mI3 = det3c([[-1, 0, 0], [0, -1, 0], [0, 0, -1]])
    check(
        "C1 [control] U_+(pi/2) fails gamma_mu -> -gamma_mu and 3D inversion -I_3 has det = -1 (outside SO(3))",
        half_inv_err > 1.0 and det_mI3 == -1,
        f"max||U(pi/2) g_mu U(pi/2)^-1 + g_mu||={half_inv_err:.3f}, det(-I_3)={det_mI3}",
    )


def verify_part2_five_sm_ks_sectors():
    gs, g5, I4, PL, PR = build_gammas()
    g1, g2, g3, g4 = gs
    C = matmul(g2, g4)
    Cinv = matdag(C)
    U_cpt = g5

    # P2: Lone chiral Weyl propagator S_L(x) under P, C, CP, and CPT
    x_vec = [0.7, -1.1, 0.4, 1.3]

    def S_weyl_L(xv):
        slashed = [[sum(xv[mu] * gs[mu][i][j] for mu in range(4)) for j in range(4)] for i in range(4)]
        c_fac = -1j / (2.0 * math.pi**2 * (sum(v * v for v in xv) ** 2))
        return scale(c_fac, matmul(matmul(PL, slashed), PR))

    SL_x = S_weyl_L(x_vec)
    SL_mx = S_weyl_L([-v for v in x_vec])
    SL_Px = S_weyl_L([-x_vec[0], -x_vec[1], -x_vec[2], x_vec[3]])
    SL_mPx = S_weyl_L([x_vec[0], x_vec[1], x_vec[2], -x_vec[3]])

    # P: g4 S_L(P x) g4
    S_P = matmul(matmul(g4, SL_Px), g4)
    # C: C S_L(-x)^T C^{-1}
    S_C = matmul(matmul(C, matT(SL_mx)), Cinv)
    # CP: C (g4 S_L(-P x) g4)^T C^{-1}
    S_P_mx = matmul(matmul(g4, SL_mPx), g4)
    S_CP = matmul(matmul(C, matT(S_P_mx)), Cinv)
    # CPT: U_cpt S_L(-x) U_cpt^{-1}
    S_CPT = matmul(matmul(U_cpt, SL_mx), matdag(U_cpt))

    p_break_rel = matnorm(matadd(S_P, SL_x, -1.0)) / matnorm(SL_x)
    p_orth = matnorm(matmul(PL, S_P))
    c_break_rel = matnorm(matadd(S_C, SL_x, -1.0)) / matnorm(SL_x)
    c_orth = matnorm(matmul(PL, S_C))
    cp_err = matnorm(matadd(S_CP, SL_x, -1.0))
    cpt_err = matnorm(matadd(S_CPT, SL_x, -1.0))
    check(
        "P2 Chiral Weyl propagator S_L(x): P and C map into orthogonal R-L block (100% broken); CP and CPT exact",
        abs(p_break_rel - 1.0) < 1e-15
        and p_orth < 1e-15
        and abs(c_break_rel - 1.0) < 1e-15
        and c_orth < 1e-15
        and cp_err < 1e-15
        and cpt_err < 1e-15,
        f"P_orth={p_orth:.2e}, C_orth={c_orth:.2e}, CP_err={cp_err:.2e}, CPT_err={cpt_err:.2e}",
    )

    # P3: 3-Generation Jarlskog-CP-Violating CKM Yukawa Sector (12x12 D_CKM(p))
    Mu = [
        [1.0 + 0.0j, 0.2 + 0.3j, -0.1 + 0.4j],
        [0.1 - 0.2j, 2.3 + 0.1j, 0.5 - 0.2j],
        [0.3 + 0.1j, -0.4 + 0.3j, 4.1 + 0.0j],
    ]
    Md = [
        [0.8 + 0.0j, -0.3 + 0.5j, 0.2 - 0.1j],
        [0.4 + 0.1j, 1.7 - 0.2j, -0.3 + 0.6j],
        [-0.2 + 0.4j, 0.1 + 0.2j, 3.2 + 0.0j],
    ]

    def jarlskog(A, B):
        Ha = matmul(A, matdag(A))
        Hb = matmul(B, matdag(B))
        comm = matadd(matmul(Ha, Hb), matmul(Hb, Ha), -1.0)
        return det3c(comm)

    J_orig = jarlskog(Mu, Md)
    Mu_conj = [[z.conjugate() for z in row] for row in Mu]
    Md_conj = [[z.conjugate() for z in row] for row in Md]
    J_cp = jarlskog(Mu_conj, Md_conj)

    I3 = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    p_vec = [0.6, -0.9, 1.2, 0.5]

    def D_ckm(pv, M):
        slashed = [[sum(pv[mu] * gs[mu][i][j] for mu in range(4)) for j in range(4)] for i in range(4)]
        kin = kron(scale(1j, slashed), I3)
        mass = matadd(kron(PR, M), kron(PL, matdag(M)), 1.0)
        return matadd(kin, mass, 1.0)

    U_cpt_12 = kron(U_cpt, I3)
    D_p = D_ckm(p_vec, Mu)
    D_mp = D_ckm([-v for v in p_vec], Mu)
    cpt_diff = matnorm(matadd(matmul(matmul(U_cpt_12, D_mp), matdag(U_cpt_12)), D_p, -1.0))

    Hu = matmul(Mu, matdag(Mu))
    Hu_anti = matmul(Mu_conj, matT(Mu))
    Hu2, Hu2a = matmul(Hu, Hu), matmul(Hu_anti, Hu_anti)
    Hu3, Hu3a = matmul(Hu2, Hu), matmul(Hu2a, Hu_anti)
    max_tr_diff = max(
        abs(sum(A[i][i] for i in range(3)) - sum(B[i][i] for i in range(3)))
        for A, B in [(Hu, Hu_anti), (Hu2, Hu2a), (Hu3, Hu3a)]
    )

    check(
        "P3 3-gen CKM Yukawa (12x12 D_CKM): Jarlskog J_CP=-J (CP broken), CPT D_CKM invariant, m_q==m_qbar traces",
        abs(J_orig.real) < 1e-12
        and abs(J_orig.imag) > 1.0
        and abs(J_cp + J_orig) < 1e-12
        and cpt_diff < 1e-15
        and max_tr_diff < 1e-13,
        f"Im(J)={J_orig.imag:+.4f}, Im(J_CP)={J_cp.imag:+.4f}, cpt_diff={cpt_diff:.2e}, tr_diff={max_tr_diff:.2e}",
    )

    # P4: QCD topological charge density Q and 4x4 collar Dirac operator D(k, K)
    F = [[0.0] * 4 for _ in range(4)]
    vals = {(0, 1): 1.3, (0, 2): -0.7, (0, 3): 2.1, (1, 2): 0.9, (1, 3): -1.5, (2, 3): 0.8}
    for (i, j), v in vals.items():
        F[i][j] = v
        F[j][i] = -v

    def eps4(a, b, c, d):
        if len({a, b, c, d}) < 4:
            return 0
        arr = [a, b, c, d]
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if arr[i] > arr[j])
        return -1 if inv % 2 else 1

    def Q_density(Fmat):
        return sum(
            eps4(m, n, r, s) * Fmat[m][n] * Fmat[r][s]
            for m in range(4)
            for n in range(4)
            for r in range(4)
            for s in range(4)
        )

    def transform_F(O, Fmat):
        return matmul(matmul(O, Fmat), matT(O))

    P_vec = [[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1]]
    th_vec = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]]
    inv_vec = [[-1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]

    Q0 = Q_density(F)
    QP = Q_density(transform_F(P_vec, F))
    Qth = Q_density(transform_F(th_vec, F))
    Q_C = Q_density(scale(-1.0, F))
    Q_CPT = Q_density(transform_F(inv_vec, F))
    qcd_ok = (
        abs(Q0) > 1.0
        and abs(QP + Q0) < 1e-14
        and abs(Qth + Q0) < 1e-14
        and abs(Q_C - Q0) < 1e-14
        and abs(Q_CPT - Q0) < 1e-14
    )

    # 4x4 collar Dirac operator D(k, K) = i sum_{j=1}^3 k_j g_j + (i k_4 + K/2) g_4
    def D_collar_op(k1, k2, k3, k4, K_val):
        M = scale(1j * k1, g1)
        M = matadd(M, scale(1j * k2, g2), 1.0)
        M = matadd(M, scale(1j * k3, g3), 1.0)
        M = matadd(M, scale(1j * k4 + 0.5 * K_val, g4), 1.0)
        return M

    k1, k2, k3, k4, K_val = 0.8, -1.1, 0.5, 1.7, 3.0
    D_col = D_collar_op(k1, k2, k3, k4, K_val)
    D_col_cpt = matmul(matmul(U_cpt, D_collar_op(-k1, -k2, -k3, -k4, -K_val)), matdag(U_cpt))
    collar_cpt_err = matnorm(matadd(D_col_cpt, D_col, -1.0))

    check(
        "P4 QCD topological charge Q (P/T/CP-odd, C/CPT-even) and 4x4 collar Dirac operator CPT invariance",
        qcd_ok and collar_cpt_err < 1e-15,
        f"Q0={Q0:.4f}, QP={QP:.4f}, Qth={Qth:.4f}, Q_C={Q_C:.4f}, Q_CPT={Q_CPT:.4f}, collar_cpt_err={collar_cpt_err:.2e}",
    )

    # C2 [control]: Advance reversal alone (k_4 -> -k_4, K -> -K) breaks collar Dirac operator invariance
    D_col_adv_only = D_collar_op(k1, k2, k3, -k4, -K_val)
    adv_only_err = matnorm(matadd(D_col_adv_only, D_col, -1.0))
    check(
        "C2 [control] Advance reversal alone (k_4->-k_4, K->-K) breaks collar Dirac operator invariance",
        adv_only_err > 1.0,
        f"||D(adv_flip) - D||={adv_only_err:.4f} > 1.0",
    )


def verify_part3_closed_leaf_so5_conformal_cpt():
    ell = 2.4

    # Right-handed orthonormal quaternion frame (nu, e1(nu), e2(nu), e3(nu)) at any unit vector nu in S^3:
    def s3_frame(nu):
        n0, n1, n2, n3 = nu
        e1 = (-n1, n0, n3, -n2)
        e2 = (-n2, -n3, n0, n1)
        e3 = (-n3, n2, -n1, n0)
        return [e1, e2, e3]

    def antipodal(X):
        return [-v for v in X]

    def P_0(X):
        return [X[0], -X[1], -X[2], -X[3]]

    # Generic point p on S^3(ell)
    nu_p = (0.5, -0.3, 0.7, math.sqrt(1.0 - 0.25 - 0.09 - 0.49))
    frame_p = s3_frame(nu_p)
    # Verify det([nu_p, e1, e2, e3]) == +1
    det_frame_p = det4c([list(nu_p)] + [list(e) for e in frame_p]).real

    def tangent_diff_det(map_fn):
        p = [ell * c for c in nu_p]
        fp = map_fn(p)
        nu_fp = tuple(c / ell for c in fp)
        frame_fp = s3_frame(nu_fp)
        det_frame_fp = det4c([list(nu_fp)] + [list(e) for e in frame_fp]).real
        eps = 1e-6
        M = [[0.0] * 3 for _ in range(3)]
        for b in range(3):
            eb = frame_p[b]
            gp = [ell * (math.cos(eps) * nu_p[i] + math.sin(eps) * eb[i]) for i in range(4)]
            gm = [ell * (math.cos(eps) * nu_p[i] - math.sin(eps) * eb[i]) for i in range(4)]
            df_eb = [(map_fn(gp)[i] - map_fn(gm)[i]) / (2.0 * ell * eps) for i in range(4)]
            for a in range(3):
                M[a][b] = sum(frame_fp[a][i] * df_eb[i] for i in range(4))
        return det3c(M).real, det_frame_fp

    det_dA, det_fA = tangent_diff_det(antipodal)
    det_dP0, det_fP0 = tangent_diff_det(P_0)
    orient_ok = (
        abs(det_frame_p - 1.0) < 1e-14
        and abs(det_fA - 1.0) < 1e-14
        and abs(det_fP0 - 1.0) < 1e-14
        and abs(det_dA - 1.0) < 1e-11
        and abs(det_dP0 - (-1.0)) < 1e-11
    )

    def lift_S4(X):
        r2 = sum(v * v for v in X)
        den = ell * ell + r2
        return [2.0 * ell * ell * v / den for v in X] + [ell * (r2 - ell * ell) / den]

    def Theta_inv(X):
        r2 = sum(v * v for v in X)
        return [(ell * ell / r2) * v for v in X]

    def Psi_CPT(X):
        return Theta_inv(P_0(X))

    max_s4_norm_err = 0.0
    max_so5_err = 0.0
    pts = [(1.3, 0.7, -0.5, 0.9), (0.4, -1.8, 1.1, -0.6), (ell, 0.0, 0.0, 0.0)]
    for X in pts:
        Y = lift_S4(X)
        max_s4_norm_err = max(max_s4_norm_err, abs(sum(v * v for v in Y) - ell * ell))
        Y_cpt = lift_S4(Psi_CPT(X))
        want = [Y[0], -Y[1], -Y[2], -Y[3], -Y[4]]
        max_so5_err = max(max_so5_err, max(abs(a - b) for a, b in zip(Y_cpt, want)))

    X1, X2 = pts[0], pts[1]
    Y1, Y2 = lift_S4(X1), lift_S4(X2)
    Y1c, Y2c = lift_S4(Psi_CPT(X1)), lift_S4(Psi_CPT(X2))
    chord_err = abs(sum((a - b) ** 2 for a, b in zip(Y1, Y2)) - sum((a - b) ** 2 for a, b in zip(Y1c, Y2c)))

    eps = 1e-6
    X0 = pts[0]
    J_mat = [[0.0] * 4 for _ in range(4)]
    for j in range(4):
        Xp = list(X0)
        Xp[j] += eps
        Xm = list(X0)
        Xm[j] -= eps
        fp, fm = Psi_CPT(Xp), Psi_CPT(Xm)
        for i in range(4):
            J_mat[i][j] = (fp[i] - fm[i]) / (2.0 * eps)
    det_J = det4c(J_mat).real
    det_J_exact = (ell * ell / sum(v * v for v in X0)) ** 4
    jac_err = abs(det_J - det_J_exact)

    check(
        "P5 Closed-leaf S^3/S^4 conformal CPT: det(dA)=+1, det(dP_0)=-1, SO(5) lift, chord invariance, det(J)>0",
        orient_ok and max_s4_norm_err < 1e-13 and max_so5_err < 1e-14 and chord_err < 1e-14 and det_J > 0.0 and jac_err < 1e-8,
        f"det(dA)={det_dA:+.6f}, det(dP_0)={det_dP0:+.6f}, so5_err={max_so5_err:.2e}, chord_err={chord_err:.2e}, "
        f"det(J)={det_J:.6f} (err={jac_err:.2e})",
    )


def verify_part4_hard_wall_cpt_survival():
    gs, g5, I4, PL, PR = build_gammas()
    U_cpt = g5
    Lam = 3.0
    m = 0.7

    def G_wall_m(w, r, nsteps=800):
        dk = Lam / nsteps
        acc = 0.0
        for j in range(nsteps + 1):
            k = j * dk
            wt = 1.0 if j in (0, nsteps) else (4.0 if j % 2 == 1 else 2.0)
            om = math.hypot(k, m)
            sinc_k = k * math.sin(k * r) / r if r > 1e-12 else k * k
            acc += wt * (sinc_k / om) * math.exp(-om * abs(w))
        return acc * (dk / 3.0) / (4.0 * math.pi**2)

    def S_wall_dirac(xv, nsteps=600):
        x1, x2, x3, w = xv
        r = math.sqrt(x1 * x1 + x2 * x2 + x3 * x3)
        dk = Lam / nsteps
        sgn_w = 1.0 if w >= 0 else -1.0
        acc_m = 0.0
        acc_w = 0.0
        acc_r = 0.0
        for j in range(nsteps + 1):
            k = j * dk
            wt = 1.0 if j in (0, nsteps) else (4.0 if j % 2 == 1 else 2.0)
            om = math.hypot(k, m)
            e = math.exp(-om * abs(w))
            s = math.sin(k * r)
            c = math.cos(k * r)
            acc_m += wt * (k * s / (r * om)) * e
            acc_w += wt * (k * s / r) * e
            acc_r += wt * (k / om) * (s - k * r * c) * e
        fac = (dk / 3.0) / (4.0 * math.pi**2)
        c_m = m * acc_m * fac
        c_4 = sgn_w * acc_w * fac
        c_rad = (acc_r * fac) / (r**3)
        M = scale(c_m, I4)
        M = matadd(M, scale(c_4, gs[3]), 1.0)
        for idx, comp in enumerate((x1, x2, x3)):
            M = matadd(M, scale(comp * c_rad, gs[idx]), 1.0)
        return M

    # Explicit 3D Cartesian lattice ball Dirac propagator S_B(w, x) over |k - k_shift| <= Lam:
    def S_wall_3d_lattice(xv, k_shift=(0.0, 0.0, 0.0), dk=0.6):
        x1, x2, x3, w = xv
        sgn_w = 1.0 if w >= 0 else -1.0
        nmax = int(math.ceil((Lam + max(abs(c) for c in k_shift)) / dk))
        c_m = 0j
        c_4 = 0j
        c_k = [0j, 0j, 0j]
        for ix in range(-nmax, nmax + 1):
            kx = ix * dk
            dx = kx - k_shift[0]
            if dx * dx > Lam * Lam:
                continue
            for iy in range(-nmax, nmax + 1):
                ky = iy * dk
                dy = ky - k_shift[1]
                if dx * dx + dy * dy > Lam * Lam:
                    continue
                for iz in range(-nmax, nmax + 1):
                    kz = iz * dk
                    dz = kz - k_shift[2]
                    if dx * dx + dy * dy + dz * dz > Lam * Lam:
                        continue
                    om = math.sqrt(kx * kx + ky * ky + kz * kz + m * m)
                    phase = cmath.exp(-om * abs(w) + 1j * (kx * x1 + ky * x2 + kz * x3)) / (2.0 * om)
                    c_m += m * phase
                    c_4 += sgn_w * om * phase
                    c_k[0] += -1j * kx * phase
                    c_k[1] += -1j * ky * phase
                    c_k[2] += -1j * kz * phase
        vol = (dk**3) / ((2.0 * math.pi) ** 3)
        M = scale(c_m * vol, I4)
        M = matadd(M, scale(c_4 * vol, gs[3]), 1.0)
        for idx in range(3):
            M = matadd(M, scale(c_k[idx] * vol, gs[idx]), 1.0)
        return M

    X0 = [0.9, 0.3, -0.4, 0.6]
    r0 = math.sqrt(X0[0] ** 2 + X0[1] ** 2 + X0[2] ** 2)
    G0 = G_wall_m(X0[3], r0)

    phi = 0.6
    X_rot = [X0[0] * math.cos(phi) - X0[3] * math.sin(phi), X0[1], X0[2], X0[0] * math.sin(phi) + X0[3] * math.cos(phi)]
    r_rot = math.sqrt(X_rot[0] ** 2 + X_rot[1] ** 2 + X_rot[2] ** 2)
    G_rot = G_wall_m(X_rot[3], r_rot)
    boost_defect = abs(G_rot - G0) / abs(G0)

    X_inv = [-v for v in X0]
    G_inv = G_wall_m(X_inv[3], math.sqrt(X_inv[0] ** 2 + X_inv[1] ** 2 + X_inv[2] ** 2))
    cpt_scalar_err = abs(G_inv - G0)

    S0 = S_wall_dirac(X0)
    S_inv = S_wall_dirac(X_inv)
    cpt_dirac_err = matnorm(matadd(matmul(matmul(U_cpt, S_inv), matdag(U_cpt)), S0, -1.0))

    S3d_0 = S_wall_3d_lattice(X0, k_shift=(0.0, 0.0, 0.0))
    S3d_inv = S_wall_3d_lattice(X_inv, k_shift=(0.0, 0.0, 0.0))
    cpt_3d_err = matnorm(matadd(matmul(matmul(U_cpt, S3d_inv), matdag(U_cpt)), S3d_0, -1.0))

    check(
        "P6 Leaf-frame hard step wall (|k|<=3.0): boost rotation broken (>0.05), CPT exact on radial & 3D lattice propagators",
        boost_defect > 0.05 and cpt_scalar_err < 1e-15 and cpt_dirac_err < 1e-15 and cpt_3d_err < 1e-15,
        f"boost_defect={boost_defect:.4f}, scalar_cpt={cpt_scalar_err:.2e}, dirac_cpt={cpt_dirac_err:.2e}, 3d_lattice_cpt={cpt_3d_err:.2e}",
    )

    # C3 [control]: Shifted momentum ball |k - k_0| <= Lam breaks k -> -k symmetry and breaks CPT on 3D lattice Dirac propagator
    S3d_sh_0 = S_wall_3d_lattice(X0, k_shift=(0.7, -0.4, 0.5))
    S3d_sh_inv = S_wall_3d_lattice(X_inv, k_shift=(0.7, -0.4, 0.5))
    shifted_cpt_rel = matnorm(matadd(matmul(matmul(U_cpt, S3d_sh_inv), matdag(U_cpt)), S3d_sh_0, -1.0)) / matnorm(S3d_sh_0)
    check(
        "C3 [control] Shifted momentum cutoff |k - k_0| <= Lam breaks CPT invariance of 3D lattice Dirac propagator",
        shifted_cpt_rel > 0.05,
        f"shifted_cpt_rel_defect={shifted_cpt_rel:.4f} > 0.05",
    )


if __name__ == "__main__":
    verify_part1_spin4_path_and_tomita()
    verify_part2_five_sm_ks_sectors()
    verify_part3_closed_leaf_so5_conformal_cpt()
    verify_part4_hard_wall_cpt_survival()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
