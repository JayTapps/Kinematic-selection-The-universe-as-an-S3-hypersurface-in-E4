#!/usr/bin/env python3
r"""test_3010_check_gram_formula — Universal Gram determinant ratio between A_K and A_TT symbols.

Serves:
  Cross-checks: MA Open Problem 4 (universal ratio det Gram(sigma(A_K)(xi)) / det Gram(sigma(A_TT)(xi))
  = ||Q_xi||_F^4 / (tr Q_xi)^2; imports test_3009_item3_k_adapted_elliptic.py).

Conventions:
  - Riemannian signature (+, +, +) on R^3 with Euclidean inner product at a point p.
  - Exact rational arithmetic (fractions.Fraction); zero floating-point tolerances.
  - For covector xi != 0, P_xi = I - (xi (x) xi) / |xi|^2, Q_xi = P_xi K P_xi, and
    T_1(K) = (tr K) I - K (Newton tensor).
  - Test suite from test_3009: 3 shape operators (K_indef, K_aniso_def, K_aniso_indef) x
    6 rational covectors = 18 pairs (16 non-TT-characteristic, 2 TT-characteristic:
    (K_indef, e_1) and (K_aniso_indef, e_1)).

Pre-registered claims:
  P1 [exact]  Across all 18 (K, xi) pairs, tr(Q_xi) equals (xi^T T_1(K) xi) / |xi|^2 identically.
  P2 [exact]  Across all 16 pairs with tr(Q_xi) != 0,
              det Gram(sigma(A_K)(xi)) / det Gram(sigma(A_TT)(xi)) == ||Q_xi||_F^4 / (tr Q_xi)^2
              with exact difference 0.
  P3 [exact]  At both TT-characteristic pairs (K_indef, e_1) and (K_aniso_indef, e_1),
              tr(Q_xi) = 0 and det Gram(sigma(A_TT)(e_1)) = 0, while ||Q_xi||_F^2 > 0
              (18 and 37/2) and det Gram(sigma(A_K)(e_1)) > 0 (9/64 and 78781843/322417936).
  C1 [control] Wrong norm exponent ||Q_xi||_F^2 / (tr Q_xi)^2 disagrees with dK / dTT on all
              16 non-characteristic pairs (16 / 16 mismatches).
  C2 [control] Unprojected trace denominator ||Q_xi||_F^4 / (tr K)^2 disagrees with dK / dTT
              on all 16 non-characteristic pairs (16 / 16 mismatches).
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3009_item3_k_adapted_elliptic import (
    Fr, mat_tr, mat_mul, frob_dot, gram_det_augmented, K_indef, K_aniso_def, K_aniso_indef, covectors
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def P_xi_K_P_xi(K, xi):
    """Compute |xi|^4 Q_xi = (|xi|^2 I - xi xi^T) K (|xi|^2 I - xi xi^T)."""
    xi2 = sum(x * x for x in xi)
    P_scaled = [[(xi2 if i == j else Fr(0)) - xi[i] * xi[j] for j in range(3)] for i in range(3)]
    return mat_mul(mat_mul(P_scaled, K), P_scaled), xi2


if __name__ == "__main__":
    cases = [
        ("Indefinite diag(2,3,-3)", K_indef),
        ("Anisotropic definite", K_aniso_def),
        ("Anisotropic indefinite", K_aniso_indef),
    ]

    tr_id_matches = 0
    nonchar_total = 0
    ratio_matches = 0
    char_records = []
    bad_exp_mismatches = 0
    bad_tr_mismatches = 0

    for label, K_mat in cases:
        trK = mat_tr(K_mat)
        T1 = [[(trK if i == j else Fr(0)) - K_mat[i][j] for j in range(3)] for i in range(3)]
        for xi in covectors:
            Q_scaled, xi2 = P_xi_K_P_xi(K_mat, xi)
            trQ_scaled = mat_tr(Q_scaled)           # = |xi|^4 tr(Q_xi)
            trQ = trQ_scaled / (xi2 * xi2)
            xi_T1_xi = sum(xi[i] * T1[i][j] * xi[j] for i in range(3) for j in range(3)) / xi2
            if trQ == xi_T1_xi:
                tr_id_matches += 1

            normQ2_scaled = frob_dot(Q_scaled, Q_scaled)   # = |xi|^8 ||Q_xi||_F^2
            normQ2 = normQ2_scaled / (xi2 ** 4)
            dK = gram_det_augmented(K_mat, xi, mode="K")
            dTT = gram_det_augmented(K_mat, xi, mode="TT")

            if trQ_scaled == 0:
                char_records.append((label, dTT, dK, normQ2))
                continue

            nonchar_total += 1
            ratio_gram = dK / dTT
            ratio_formula = (normQ2_scaled ** 2) / (xi2 ** 4 * trQ_scaled ** 2)
            if ratio_gram == ratio_formula:
                ratio_matches += 1

            wrong_exp_formula = normQ2 / (trQ * trQ)
            if ratio_gram != wrong_exp_formula:
                bad_exp_mismatches += 1

            wrong_tr_formula = (normQ2 * normQ2) / (trK * trK)
            if ratio_gram != wrong_tr_formula:
                bad_tr_mismatches += 1

    char_ok = (
        len(char_records) == 2
        and all(dTT == Fr(0) and dK > 0 and nQ2 > 0 for _, dTT, dK, nQ2 in char_records)
        and char_records[0][2] == Fr(9, 64)
        and char_records[0][3] == Fr(18)
        and char_records[1][2] == Fr(78781843, 322417936)
        and char_records[1][3] == Fr(37, 2)
    )

    check(
        "P1: tr(Q_xi) = (xi^T T_1(K) xi) / |xi|^2 across all 18 (K, xi) pairs",
        tr_id_matches == 18,
        f"matched={tr_id_matches}/18",
    )
    check(
        "P2: det Gram(A_K) / det Gram(A_TT) = ||Q_xi||_F^4 / (tr Q_xi)^2 across all 16 non-characteristic pairs",
        nonchar_total == 16 and ratio_matches == 16,
        f"matched={ratio_matches}/{nonchar_total}",
    )
    check(
        "P3: At both TT-characteristic pairs, tr(Q_xi)=0 and det Gram(A_TT)=0 while det Gram(A_K) > 0",
        char_ok,
        f"char_pairs={len(char_records)}, dK=({char_records[0][2]}, {char_records[1][2]}), ||Q||_F^2=({char_records[0][3]}, {char_records[1][3]})",
    )
    check(
        "C1 [control]: Wrong exponent ||Q_xi||_F^2 / (tr Q_xi)^2 fails to match dK / dTT",
        bad_exp_mismatches == nonchar_total and nonchar_total == 16,
        f"mismatches={bad_exp_mismatches}/{nonchar_total}",
    )
    check(
        "C2 [control]: Unprojected trace ||Q_xi||_F^4 / (tr K)^2 fails to match dK / dTT",
        bad_tr_mismatches == nonchar_total and nonchar_total == 16,
        f"mismatches={bad_tr_mismatches}/{nonchar_total}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
