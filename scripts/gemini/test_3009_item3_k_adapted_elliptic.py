#!/usr/bin/env python3
r"""test_3009_item3_k_adapted_elliptic — K-adapted augmented symbol ellipticity for non-degenerate shape operators.

Serves:
  Cross-checks: MA Open Problem 4 (K-adapted augmented symbol ellipticity on definite and
  indefinite branches U^+ and U_{2,1}; imported by test_3010_check_gram_formula.py).

Conventions:
  - Riemannian signature (+, +, +) on R^3 with Euclidean inner product at a point p.
  - Exact rational arithmetic (fractions.Fraction); zero floating-point tolerances.
  - Basis of Sym^2(R^3): E_00, E_11, E_22, E_01, E_02, E_12 (where E_ij has 1 in (i,j) and (j,i)).
  - Principal symbol sigma(DF_g)(xi)(h) = xi ^ L with L = (D adj_K)^{-1}(sigma_2(DM)(xi) h)
    (9 components, 0 <= a < b <= 2, c in {0, 1, 2}).
  - Augmented 13x6 symbols:
      sigma(A_TT)(xi)(h) = (sigma(DF_g)(xi)h, h xi, tr(h))
      sigma(A_K)(xi)(h)  = (sigma(DF_g)(xi)h, h xi, <h, K>)
    tested via the 6x6 Gram determinant det(M^T M).

Pre-registered claims:
  P1 [exact]  D_adj_K_matrix(K) matches the direct first variation of adj(K + eps X) from 2x2
              cofactors on all 6 basis tensors X in SYM_BASIS for K_indef, K_aniso_def, K_aniso_indef.
  P2 [exact]  On MA's TT-characteristic example K_indef = diag(2, 3, -3) at xi = e_1 = (1, 0, 0),
              det Gram(sigma(A_K)(e_1)) = 9/64 > 0 (full rank 6), and <h_TT, K_indef> = 6 != 0
              for h_TT = diag(0, 1, -1).
  P3 [exact]  det Gram(sigma(A_K)(xi)) > 0 across all 6 test covectors for all 3 shape operators
              K_indef, K_aniso_def, and K_aniso_indef (18 / 18 strictly positive).
  P4 [exact]  On K_indef = diag(2, 3, -3) (middle eigenvalue k_2 = 2), the Cauchy-interlacing bound
              ||Q_xi||_F^2 >= k_2^2 = 4 holds for Q_xi = P_xi K P_xi across all 6 test covectors.
  C1 [control] On K_indef = diag(2, 3, -3) at xi = e_1, det Gram(sigma(A_TT)(e_1)) = 0, and
              h_TT = diag(0, 1, -1) is an explicit nonzero kernel vector of sigma(A_TT)(e_1).
  C2 [control] Pairing sigma_DF(K_indef, e_1, h) with a mismatched scalar gauge <h, K_bad> for
              K_bad = diag(2, 3, 3) (<h_TT, K_bad> = 0) drops det Gram to 0.
  C3 [control] A degenerate shape operator K_deg = diag(2, 3, 0) (det K_deg = 0) yields a singular
              D_adj_K_matrix (det = 0), verifying det K != 0 is necessary.
"""
from fractions import Fraction as Fr
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# Basis of Sym^2(R^3): E_00, E_11, E_22, E_01, E_02, E_12
SYM_BASIS = []
for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
    M = [[Fr(0)] * 3 for _ in range(3)]
    M[i][j] = Fr(1)
    M[j][i] = Fr(1)
    SYM_BASIS.append(M)


def mat_add(A, B, c=Fr(1)):
    return [[A[i][j] + c * B[i][j] for j in range(3)] for i in range(3)]


def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def mat_tr(A):
    return A[0][0] + A[1][1] + A[2][2]


def frob_dot(A, B):
    return sum(A[i][j] * B[i][j] for i in range(3) for j in range(3))


def det_nxn(M):
    """Exact Gaussian elimination determinant over Q for an n x n matrix."""
    n = len(M)
    A = [list(row) for row in M]
    det = Fr(1)
    for col in range(n):
        piv = None
        for row in range(col, n):
            if A[row][col] != 0:
                piv = row
                break
        if piv is None:
            return Fr(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for row in range(col + 1, n):
            factor = A[row][col] / pv
            for c2 in range(col, n):
                A[row][c2] -= factor * A[col][c2]
    return det


def D_adj_K_matrix(K):
    """
    6x6 matrix of D adj_K : Sym^2 -> Sym^2 from MA Lemma 4.1(2):
    D adj_K(X) = K X + X K - s1 X - (tr X) K + (s1 tr X - tr(K X)) I
    """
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
        vec = [Y[0][0], Y[1][1], Y[2][2], Y[0][1], Y[0][2], Y[1][2]]
        cols.append(vec)
    return [[cols[c][r] for c in range(6)] for r in range(6)]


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


def vec_to_sym(v):
    return [
        [v[0], v[3], v[4]],
        [v[3], v[1], v[5]],
        [v[4], v[5], v[2]],
    ]


def sym_to_vec(Y):
    return [Y[0][0], Y[1][1], Y[2][2], Y[0][1], Y[0][2], Y[1][2]]


def sigma_DF(K, xi, h):
    """Exact principal symbol sigma(DF_g)(xi)(h) from MA (4.1) and Lemma 4.1."""
    xi2 = sum(x * x for x in xi)
    hxi = [sum(h[i][j] * xi[j] for j in range(3)) for i in range(3)]
    hxixi = sum(xi[i] * hxi[i] for i in range(3))
    trh = mat_tr(h)
    DG = [
        [
            Fr(1, 2) * (xi[i] * hxi[j] + hxi[i] * xi[j] - xi2 * h[i][j] - trh * xi[i] * xi[j])
            - Fr(1, 2) * (hxixi - xi2 * trh) * (Fr(1 if i == j else 0))
            for j in range(3)
        ]
        for i in range(3)
    ]
    DM = [[-DG[i][j] for j in range(3)] for i in range(3)]
    Dadj_inv = inv_nxn(D_adj_K_matrix(K))
    v_DM = sym_to_vec(DM)
    v_L = [sum(Dadj_inv[r][c] * v_DM[c] for c in range(6)) for r in range(6)]
    L = vec_to_sym(v_L)
    out = []
    for a in range(3):
        for b in range(a + 1, 3):
            for c in range(3):
                out.append(xi[a] * L[b][c] - xi[b] * L[a][c])
    return out


def gram_det_augmented(K, xi, mode="K"):
    """
    Compute the 6x6 Gram determinant det(M^T M) where M is the 13x6 matrix of
      h |--> (sigma(DF)(xi)h [9 comps],  h xi [3 comps],  <h, K> or tr(h) [1 comp]).
    """
    cols = []
    for h in SYM_BASIS:
        c_df = sigma_DF(K, xi, h)
        c_div = [sum(h[i][j] * xi[j] for j in range(3)) for i in range(3)]
        c_tr = [frob_dot(h, K)] if mode == "K" else [mat_tr(h)]
        cols.append(c_df + c_div + c_tr)
    G = [[sum(cols[i][r] * cols[j][r] for r in range(len(cols[0]))) for j in range(6)] for i in range(6)]
    return det_nxn(G)


K_indef = [
    [Fr(2), Fr(0), Fr(0)],
    [Fr(0), Fr(3), Fr(0)],
    [Fr(0), Fr(0), Fr(-3)],
]
covectors = [
    [Fr(1), Fr(0), Fr(0)],
    [Fr(0), Fr(1), Fr(0)],
    [Fr(0), Fr(0), Fr(1)],
    [Fr(1), Fr(2), Fr(2)],
    [Fr(3), Fr(-4), Fr(12)],
    [Fr(2), Fr(3), Fr(-6)],
]
K_aniso_def = [
    [Fr(2), Fr(1, 2), Fr(0)],
    [Fr(1, 2), Fr(3), Fr(-1, 3)],
    [Fr(0), Fr(-1, 3), Fr(5)],
]
K_aniso_indef = [
    [Fr(2), Fr(1), Fr(-1, 2)],
    [Fr(1), Fr(3), Fr(1, 2)],
    [Fr(-1, 2), Fr(1, 2), Fr(-3)],
]


def _direct_d_adj(K, X):
    """Direct first variation of adj(K + eps X) from 2x2 cofactors."""
    cof = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        rows = [r for r in range(3) if r != i]
        for j in range(3):
            cols = [c for c in range(3) if c != j]
            sgn = Fr(1 if (i + j) % 2 == 0 else -1)
            cof[i][j] = sgn * (
                K[rows[0]][cols[0]] * X[rows[1]][cols[1]]
                + X[rows[0]][cols[0]] * K[rows[1]][cols[1]]
                - K[rows[0]][cols[1]] * X[rows[1]][cols[0]]
                - X[rows[0]][cols[1]] * K[rows[1]][cols[0]]
            )
    return [[cof[j][i] for j in range(3)] for i in range(3)]


if __name__ == "__main__":
    # P1: Verify D_adj_K_matrix against direct 2x2 cofactor linearization
    dadj_matches = 0
    for K_mat in (K_indef, K_aniso_def, K_aniso_indef):
        M_dadj = D_adj_K_matrix(K_mat)
        for col_idx, X in enumerate(SYM_BASIS):
            direct_vec = sym_to_vec(_direct_d_adj(K_mat, X))
            col_vec = [M_dadj[r][col_idx] for r in range(6)]
            if col_vec == direct_vec:
                dadj_matches += 1
    check(
        "P1: D_adj_K_matrix matches direct 2x2-cofactor variation of adj(K)",
        dadj_matches == 18,
        f"matched={dadj_matches}/18 basis columns across 3 K matrices",
    )

    # P2: K-adapted ellipticity on K_indef = diag(2, 3, -3) at xi = e_1
    xi_char = [Fr(1), Fr(0), Fr(0)]
    h_TT = [[Fr(0), Fr(0), Fr(0)], [Fr(0), Fr(1), Fr(0)], [Fr(0), Fr(0), Fr(-1)]]
    det_K_char = gram_det_augmented(K_indef, xi_char, mode="K")
    hTT_dot_K = frob_dot(h_TT, K_indef)
    check(
        "P2: At TT-characteristic xi=e_1 for K=diag(2,3,-3), det Gram(A_K) = 9/64 > 0 and <h_TT, K> = 6",
        det_K_char == Fr(9, 64) and hTT_dot_K == Fr(6),
        f"det_Gram_A_K={det_K_char}, <h_TT, K>={hTT_dot_K}",
    )

    # P3: K-adapted ellipticity across all 6 covectors on definite and indefinite K
    all_pos = True
    mins = {}
    for label, K_mat in (
        ("K_indef", K_indef),
        ("K_aniso_def", K_aniso_def),
        ("K_aniso_indef", K_aniso_indef),
    ):
        dets = [gram_det_augmented(K_mat, xi, mode="K") for xi in covectors]
        mins[label] = min(dets)
        if not all(d > 0 for d in dets):
            all_pos = False
    check(
        "P3: det Gram(sigma(A_K)(xi)) > 0 across all 6 covectors for all 3 shape operators",
        all_pos,
        "mins=(" + ", ".join(f"{k}:{float(v):.4e}" for k, v in mins.items()) + ")",
    )

    # P4: Cauchy interlacing bound ||Q_xi||_F^2 >= k_2^2 = 4 on K_indef = diag(2, 3, -3)
    normQ2_vals = []
    for xi in covectors:
        xi2 = sum(x * x for x in xi)
        P = [[(Fr(1 if i == j else 0) - xi[i] * xi[j] / xi2) for j in range(3)] for i in range(3)]
        Q = mat_mul(mat_mul(P, K_indef), P)
        normQ2_vals.append(frob_dot(Q, Q))
    min_nQ2 = min(normQ2_vals)
    check(
        "P4: Cauchy interlacing bound ||Q_xi||_F^2 >= k_2^2 = 4 holds for K=diag(2,3,-3) across 6 covectors",
        all(v >= Fr(4) for v in normQ2_vals),
        f"min_||Q_xi||_F^2={min_nQ2} ({float(min_nQ2):.4f})",
    )

    # C1 [control]: TT-augmented symbol drops rank on K_indef at xi = e_1 with explicit kernel h_TT
    det_TT_char = gram_det_augmented(K_indef, xi_char, mode="TT")
    ker_df = sigma_DF(K_indef, xi_char, h_TT)
    ker_div = [sum(h_TT[i][j] * xi_char[j] for j in range(3)) for i in range(3)]
    ker_tr = mat_tr(h_TT)
    is_TT_ker = all(v == 0 for v in ker_df) and all(v == 0 for v in ker_div) and ker_tr == 0
    check(
        "C1 [control]: TT-augmented symbol sigma(A_TT)(e_1) degenerates on K=diag(2,3,-3) with kernel h_TT",
        det_TT_char == Fr(0) and is_TT_ker,
        f"det_Gram_A_TT={det_TT_char}, h_TT_in_ker={is_TT_ker}",
    )

    # C2 [control]: Mismatched scalar gauge <h, K_bad> with K_bad = diag(2, 3, 3) fails ellipticity
    K_bad = [[Fr(2), Fr(0), Fr(0)], [Fr(0), Fr(3), Fr(0)], [Fr(0), Fr(0), Fr(3)]]
    cols_bad = []
    for h in SYM_BASIS:
        c_df = sigma_DF(K_indef, xi_char, h)
        c_div = [sum(h[i][j] * xi_char[j] for j in range(3)) for i in range(3)]
        cols_bad.append(c_df + c_div + [frob_dot(h, K_bad)])
    G_bad = [[sum(cols_bad[i][r] * cols_bad[j][r] for r in range(13)) for j in range(6)] for i in range(6)]
    det_bad_gauge = det_nxn(G_bad)
    check(
        "C2 [control]: Mismatched scalar gauge <h, diag(2,3,3)> drops det Gram at (K_indef, e_1) to 0",
        det_bad_gauge == Fr(0) and frob_dot(h_TT, K_bad) == Fr(0),
        f"det_Gram_bad={det_bad_gauge}, <h_TT, K_bad>={frob_dot(h_TT, K_bad)}",
    )

    # C3 [control]: Degenerate shape operator K_deg = diag(2, 3, 0) makes D_adj_K singular
    K_deg = [[Fr(2), Fr(0), Fr(0)], [Fr(0), Fr(3), Fr(0)], [Fr(0), Fr(0), Fr(0)]]
    det_Dadj_deg = det_nxn(D_adj_K_matrix(K_deg))
    check(
        "C3 [control]: Degenerate K_deg = diag(2, 3, 0) has singular D_adj_K_matrix (det = 0)",
        det_Dadj_deg == Fr(0),
        f"det(D_adj_K_deg)={det_Dadj_deg}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
