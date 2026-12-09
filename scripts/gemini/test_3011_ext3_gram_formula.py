#!/usr/bin/env python3
r"""test_3011_ext3_gram_formula — Closed-form SO(3)-invariant formula and coercive lower bound for det Gram_ortho(A_K).

Serves:
  Cross-checks: MA Open Problem 4 (exact SO(3)-invariant closed-form formula for
  det Gram_ortho(sigma(A_K)(xi_hat)) and uniform coercive lower bound on U^+ and U_{2,1}).

Conventions:
  - Riemannian signature (+, +, +) on R^3 with Euclidean inner product at a point p.
  - Exact rational arithmetic (fractions.Fraction); zero floating-point tolerances.
  - Orthonormal Frobenius basis of Sym^2(R^3): Gram determinant in SYM_BASIS divided by 2^3 = 8.
  - For non-degenerate symmetric 3x3 matrix K (det K != 0), M = adj(K), unit covector
    xi_hat = xi / |xi|, P_xi = I - xi_hat xi_hat^T, and Q_xi = P_xi K P_xi.

Pre-registered claims:
  P1 [exact]  Exact SO(3)-invariant closed-form formula
                det Gram_ortho(sigma(A_K)(xi_hat))
                  = [||Q_xi||_F^4 / (512 (det K)^4)] *
                    { ||Q_xi||_F^2 (||M xi_hat||^2 + (xi_hat^T M xi_hat)^2)
                      + 2 (xi_hat^T M xi_hat)^2 ||P_xi K xi_hat||^2
                      + [(xi_hat^T K xi_hat)(xi_hat^T M xi_hat) - det K]^2 }
              matches gram_det_ortho(K, xi, mode="K") with difference 0 across all 25 (K, xi) pairs
              (5 shape operators x 5 covectors).
  P2 [exact]  Across all 25 (K, xi) pairs, ||M xi_hat||^2 / (det K)^2 == ||K^{-1} xi_hat||^2 and
              det Gram_ortho(sigma(A_K)(xi_hat)) >= ||Q_xi||_F^6 ||K^{-1} xi_hat||^2 / (512 (det K)^2) > 0.
  P3 [exact]  Explicit SO(3) invariance: under the rational rotation R = (1/3)[[2,-1,2],[2,2,-1],[-1,2,2]]
              (R^T R = I, det R = 1), gram_det_ortho(R K R^T, R xi) == gram_det_ortho(K, xi) on
              both anisotropic definite and anisotropic indefinite K at xi = (1, 2, 2).
  P4 [exact]  On MA §8.2 near-seam family K_t = diag(-1, 1, -t) at TT-characteristic xi = e_3 for
              t in {1/10, 1/100, 1/1000}, det Gram_ortho(A_K) = 1 / (32 t^4) (625/2, 3125000, 31250000000).
  C1 [control] On K_t = diag(-1, 1, -t) at xi = e_3 for t in {1/10, 1/100, 1/1000},
              det Gram_ortho(A_TT) = 0 identically (3 / 3 degenerate).
  C2 [control] Perturbing the closed-form formula on anisotropic indefinite K at xi = (1, 2, 2)
              (changing coefficient 2 -> 1 in the second term, or flipping -det K -> +det K in the
              third term) yields nonzero exact discrepancies against gram_det_ortho(K, xi, mode="K").
"""
from fractions import Fraction as Fr
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


SYM_BASIS = []
for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
    M = [[Fr(0)] * 3 for _ in range(3)]
    M[i][j] = Fr(1)
    M[j][i] = Fr(1)
    SYM_BASIS.append(M)


def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def mat_tr(A):
    return A[0][0] + A[1][1] + A[2][2]


def frob_dot(A, B):
    return sum(A[i][j] * B[i][j] for i in range(3) for j in range(3))


def det3(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def adj3(A):
    cof = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            cof[i][j] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (i + j) % 2 == 0 else -1)
    return [[cof[j][i] for j in range(3)] for i in range(3)]


def inv3_Q(A):
    d = det3(A)
    ad = adj3(A)
    return [[ad[i][j] / d for j in range(3)] for i in range(3)]


def det_nxn(M):
    n = len(M)
    A = [list(r) for r in M]
    det = Fr(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, n):
            f = A[r][col] / pv
            for c2 in range(col, n):
                A[r][c2] -= f * A[col][c2]
    return det


def inv_nxn(M):
    n = len(M)
    A = [list(M[r]) + [Fr(1 if r == c else 0) for c in range(n)] for r in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        for c2 in range(2 * n):
            A[col][c2] /= pv
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                for c2 in range(2 * n):
                    A[r][c2] -= f * A[col][c2]
    return [row[n:] for row in A]


def sym_to_vec(Y):
    return [Y[0][0], Y[1][1], Y[2][2], Y[0][1], Y[0][2], Y[1][2]]


def vec_to_sym(v):
    return [[v[0], v[3], v[4]], [v[3], v[1], v[5]], [v[4], v[5], v[2]]]


def D_adj_K_inv(K):
    s1 = mat_tr(K)
    I3 = [[Fr(1 if i == j else 0) for j in range(3)] for i in range(3)]
    cols = []
    for X in SYM_BASIS:
        trX = mat_tr(X)
        KX = mat_mul(K, X)
        XK = mat_mul(X, K)
        trKX = mat_tr(KX)
        Y = [
            [
                KX[i][j] + XK[i][j] - s1 * X[i][j] - trX * K[i][j] + (s1 * trX - trKX) * I3[i][j]
                for j in range(3)
            ]
            for i in range(3)
        ]
        cols.append(sym_to_vec(Y))
    return inv_nxn([[cols[c][r] for c in range(6)] for r in range(6)])


def gram_det_ortho(K, xi, mode="K"):
    xi2 = sum(x * x for x in xi)
    Dinv = D_adj_K_inv(K)
    cols = []
    for h in SYM_BASIS:
        hxi = [sum(h[i][j] * xi[j] for j in range(3)) for i in range(3)]
        hxixi = sum(xi[i] * hxi[i] for i in range(3))
        trh = mat_tr(h)
        DM = [
            [
                -(
                    Fr(1, 2) * (xi[i] * hxi[j] + hxi[i] * xi[j] - xi2 * h[i][j] - trh * xi[i] * xi[j])
                    - Fr(1, 2) * (hxixi - xi2 * trh) * (Fr(1 if i == j else 0))
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
        v_L = [sum(Dinv[r][c] * sym_to_vec(DM)[c] for c in range(6)) for r in range(6)]
        L = vec_to_sym(v_L)
        c_df = [xi[a] * L[b][c] - xi[b] * L[a][c] for a in range(3) for b in range(a + 1, 3) for c in range(3)]
        cols.append((c_df, hxi, [frob_dot(h, K)] if mode == "K" else [trh]))

    G = [
        [
            (
                sum(cols[i][0][r] * cols[j][0][r] for r in range(9)) / (xi2 ** 3)
                + sum(cols[i][1][r] * cols[j][1][r] for r in range(3)) / xi2
                + cols[i][2][0] * cols[j][2][0]
            )
            for j in range(6)
        ]
        for i in range(6)
    ]
    return det_nxn(G) / Fr(8)


def closed_form_gram_det(K, xi, coeff_mid=Fr(2), det_sign=Fr(-1)):
    """Evaluate SO(3)-invariant closed form (with optional perturbation hooks for controls)."""
    dK_det = det3(K)
    M = adj3(K)
    Kinv = inv3_Q(K)
    xi2 = sum(x * x for x in xi)
    P = [[(Fr(1 if i == j else 0) - xi[i] * xi[j] / xi2) for j in range(3)] for i in range(3)]
    Q = mat_mul(mat_mul(P, K), P)
    nQ2 = frob_dot(Q, Q)

    Kxi = [sum(K[i][j] * xi[j] for j in range(3)) for i in range(3)]
    Mxi = [sum(M[i][j] * xi[j] for j in range(3)) for i in range(3)]
    Kinv_xi = [sum(Kinv[i][j] * xi[j] for j in range(3)) for i in range(3)]
    xiKxi = sum(xi[i] * Kxi[i] for i in range(3)) / xi2
    xiMxi = sum(xi[i] * Mxi[i] for i in range(3)) / xi2
    normMxi2 = sum(v * v for v in Mxi) / xi2
    normKinv_xi2 = sum(v * v for v in Kinv_xi) / xi2
    PKxi = [Kxi[i] - xiKxi * xi[i] for i in range(3)]
    normPKxi2 = sum(v * v for v in PKxi) / xi2

    formula = (nQ2 ** 2 / (512 * dK_det ** 4)) * (
        nQ2 * (normMxi2 + xiMxi ** 2)
        + coeff_mid * (xiMxi ** 2) * normPKxi2
        + (xiKxi * xiMxi + det_sign * dK_det) ** 2
    )
    lower = (nQ2 ** 3) * normKinv_xi2 / (512 * dK_det ** 2)
    return formula, lower, normMxi2 / (dK_det ** 2), normKinv_xi2


if __name__ == "__main__":
    K_list = [
        ("diag(1, 2, 3)", [[Fr(1), Fr(0), Fr(0)], [Fr(0), Fr(2), Fr(0)], [Fr(0), Fr(0), Fr(3)]]),
        ("diag(2, 3, -3)", [[Fr(2), Fr(0), Fr(0)], [Fr(0), Fr(3), Fr(0)], [Fr(0), Fr(0), Fr(-3)]]),
        ("diag(-1, 1, -1/100)", [[Fr(-1), Fr(0), Fr(0)], [Fr(0), Fr(1), Fr(0)], [Fr(0), Fr(0), Fr(-1, 100)]]),
        (
            "aniso definite",
            [[Fr(2), Fr(1, 2), Fr(0)], [Fr(1, 2), Fr(3), Fr(-1, 3)], [Fr(0), Fr(-1, 3), Fr(5)]],
        ),
        (
            "aniso indefinite",
            [[Fr(2), Fr(1), Fr(-1, 2)], [Fr(1), Fr(3), Fr(1, 2)], [Fr(-1, 2), Fr(1, 2), Fr(-3)]],
        ),
    ]
    xis = [
        [Fr(1), Fr(0), Fr(0)],
        [Fr(0), Fr(0), Fr(1)],
        [Fr(1), Fr(2), Fr(2)],
        [Fr(3), Fr(-4), Fr(12)],
        [Fr(2), Fr(3), Fr(-6)],
    ]

    exact_matches = 0
    lower_ok_count = 0
    kinv_id_count = 0
    for label, K in K_list:
        for xi in xis:
            dK = gram_det_ortho(K, xi, mode="K")
            exact_formula, lower, m_over_det2, norm_kinv2 = closed_form_gram_det(K, xi)
            if dK == exact_formula:
                exact_matches += 1
            if dK >= lower > 0:
                lower_ok_count += 1
            if m_over_det2 == norm_kinv2:
                kinv_id_count += 1

    check(
        "P1: Exact SO(3)-invariant closed-form formula matches det Gram_ortho(A_K) on all 25 (K, xi) pairs",
        exact_matches == 25,
        f"matched={exact_matches}/25",
    )
    check(
        "P2: Identity ||M xi_hat||^2/(det K)^2 = ||K^{-1} xi_hat||^2 and coercive lower bound hold on all 25 pairs",
        kinv_id_count == 25 and lower_ok_count == 25,
        f"kinv_id={kinv_id_count}/25, bound_ok={lower_ok_count}/25",
    )

    # P3: Explicit SO(3) rotation invariance check
    R = [
        [Fr(2, 3), Fr(-1, 3), Fr(2, 3)],
        [Fr(2, 3), Fr(2, 3), Fr(-1, 3)],
        [Fr(-1, 3), Fr(2, 3), Fr(2, 3)],
    ]
    Rt = [[R[j][i] for j in range(3)] for i in range(3)]
    R_ortho = mat_mul(Rt, R) == [[Fr(1 if i == j else 0) for j in range(3)] for i in range(3)] and det3(R) == Fr(1)
    xi_rot_base = [Fr(1), Fr(2), Fr(2)]
    xi_rot = [sum(R[i][j] * xi_rot_base[j] for j in range(3)) for i in range(3)]
    so3_matches = 0
    for _, K in K_list[3:]:
        K_rot = mat_mul(mat_mul(R, K), Rt)
        if gram_det_ortho(K_rot, xi_rot, mode="K") == gram_det_ortho(K, xi_rot_base, mode="K"):
            so3_matches += 1
    check(
        "P3: SO(3) invariance gram_det_ortho(R K R^T, R xi) = gram_det_ortho(K, xi) on anisotropic definite & indefinite K",
        R_ortho and so3_matches == 2,
        f"R_in_SO3={R_ortho}, matched={so3_matches}/2",
    )

    # P4 & C1: Near-seam MA §8.2 family K_t = diag(-1, 1, -t) at xi = e_3
    t_vals = [Fr(1, 10), Fr(1, 100), Fr(1, 1000)]
    seam_K_ok = 0
    seam_TT_zero = 0
    seam_vals = []
    for t_val in t_vals:
        Kt = [[Fr(-1), Fr(0), Fr(0)], [Fr(0), Fr(1), Fr(0)], [Fr(0), Fr(0), -t_val]]
        dK = gram_det_ortho(Kt, [Fr(0), Fr(0), Fr(1)], mode="K")
        dTT = gram_det_ortho(Kt, [Fr(0), Fr(0), Fr(1)], mode="TT")
        want = Fr(1, 32) / (t_val ** 4)
        seam_vals.append(f"t={t_val}:{dK}")
        if dK == want:
            seam_K_ok += 1
        if dTT == Fr(0):
            seam_TT_zero += 1

    check(
        "P4: Near-seam family K=diag(-1,1,-t) at xi=e_3 gives det Gram_ortho(A_K) = 1/(32 t^4)",
        seam_K_ok == 3,
        ", ".join(seam_vals),
    )
    check(
        "C1 [control]: Near-seam family K=diag(-1,1,-t) at xi=e_3 gives det Gram_ortho(A_TT) = 0",
        seam_TT_zero == 3,
        f"degenerate_A_TT={seam_TT_zero}/3",
    )

    # C2 [control]: Perturbing formula terms breaks exact equality on anisotropic indefinite K
    K_ctrl = K_list[4][1]
    xi_ctrl = [Fr(1), Fr(2), Fr(2)]
    dK_ctrl = gram_det_ortho(K_ctrl, xi_ctrl, mode="K")
    f_bad_mid, _, _, _ = closed_form_gram_det(K_ctrl, xi_ctrl, coeff_mid=Fr(1), det_sign=Fr(-1))
    f_bad_sgn, _, _, _ = closed_form_gram_det(K_ctrl, xi_ctrl, coeff_mid=Fr(2), det_sign=Fr(1))
    check(
        "C2 [control]: Perturbing closed-form coefficient (2->1) or sign (-det K->+det K) yields nonzero discrepancy",
        dK_ctrl != f_bad_mid and dK_ctrl != f_bad_sgn,
        f"diff_mid={float(dK_ctrl - f_bad_mid):.4e}, diff_sign={float(dK_ctrl - f_bad_sgn):.4e}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
