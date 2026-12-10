#!/usr/bin/env python3
r"""
test_3002_check_delta_G.py — Exact Jet Verification of the 3D Curved Double-Curl
Bilinear Remainder, K~-Orthogonality, and the Trace Law for nabla J(g).

Serves:
  - Cross-checks list (`working docs/current/KS_cross_checks.md`, §4):
    double-curl remainder Delta^{cd}(M, h), K~_{cd} Delta^{cd} == 0, trace of nabla J(g)
  - Gemini running notes §1.1C-D

Conventions:
  - Pure Python stdlib only; imports exact rational 4-jet fixtures from test_3001.
  - G_{ij} = R_{ij} - (1/2) R g_{ij}, M^a_b = -g^{ac} G_{cb}, K~^a_b = sqrt(det M) (M^{-1})^a_b.
  - Momentum-constraint defect covector v_a = nabla_a H~ - nabla^b K~_{ba}.

Pre-registered claims:
  P1 [exact]   Bilinear curvature remainder identity holds to jet degree D-2 on generic curved g_arb:
               g^{cm} g^{dn} delta G_{mn}(h) - (1/2) eps^{abc} eps^{pid} nabla_p nabla_a h_{bi}
                 == (1/2)(tr_g h) M^{cd} - M^{ca} h_a^d - (1/2) h^{ca} M_a^d.
  P2 [exact]   Exact orthogonality K~_{cd} Delta^{cd}(M, h) == 0 holds to jet degree D-2 on g_aniso.
  P3 [exact]   Trace law on g_aniso at y=0:
               g_{bi} (nabla J(g))^{bi} == (1/4)(nabla^a nabla^b K~_{ab} - Delta_g H~)
                                        == -(1/4) div_g(nabla H~ - div K~).

Controls (must fail the claimed condition):
  C1 [control] Perturbing the 1/2 coefficient on (tr_g h) M^{cd} to 1 breaks P1.
  C2 [control] Contracting Delta^{cd}(M, h) on g_aniso with a generic symmetric tensor
               B_{cd} = diag(1, 2, 3) (not proportional to M^{-1}) gives nonzero contraction.
  C3 [control] Flipping the sign in the trace law RHS gives tr_g(nabla J) - (1/4) div_g(v) != 0.

Changes from initial version (card G-06, 25 Nov 2026):
  - Converted to ks-scripts standard with check() printing [PASS]/[FAIL] and exit 1 on failure.
  - Fixed docstring sign typo on P3 (code verified -(1/4) div(v) = (1/4)(nabla^a nabla^b K~_{ab} - Delta_g H~)).
  - Added explicit check P2 (K~_{cd} Delta^{cd} == 0, previously only stated in docstring) and controls C1-C3.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3001_item1_J_gradient import (
    Jet, Fr, D, ricci, lc_eps, is_zero_to_deg, build_fixtures
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


if __name__ == "__main__":
    fx = build_fixtures()
    gi_a0, Gm_a0, dGcov_a = fx["gi_a0"], fx["Gm_a0"], fx["dGcov_a"]
    detg_a0_inv, nab2_h_a, g_arb, h_arb = fx["detg_a0_inv"], fx["nab2_h_a"], fx["g_arb"], fx["h_arb"]
    g0, gi0, Gm0, M_t, Kcov, Kmix, gradJ_up = (
        fx["g0"], fx["gi0"], fx["Gm0"], fx["M_t"], fx["Kcov"], fx["Kmix"], fx["gradJ_up"]
    )

    # P1: Exact bilinear curvature remainder on generic curved g_arb
    Rc_a0 = ricci(Gm_a0)
    Rs_a0 = sum((gi_a0[j][k] * Rc_a0[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov_a0 = [[Rc_a0[i][j] - Rs_a0 * g_arb[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M_up_a0 = [
        [-sum((gi_a0[c][m] * gi_a0[d][n] * Gcov_a0[m][n] for m in range(3) for n in range(3)), Jet()) for d in range(3)]
        for c in range(3)
    ]
    M_mix_a0 = [[-sum((gi_a0[c][m] * Gcov_a0[m][d] for m in range(3)), Jet()) for d in range(3)] for c in range(3)]
    h_up_a0 = [
        [sum((gi_a0[c][m] * gi_a0[d][n] * h_arb[m][n] for m in range(3) for n in range(3)), Jet()) for d in range(3)]
        for c in range(3)
    ]
    h_mix_a0 = [[sum((gi_a0[c][m] * h_arb[m][d] for m in range(3)), Jet()) for d in range(3)] for c in range(3)]
    tr_h_a0 = h_mix_a0[0][0] + h_mix_a0[1][1] + h_mix_a0[2][2]

    ok_bilinear = True
    bad_bilinear_diff = Fr(0)
    for c in range(3):
        for d in range(3):
            lhs = sum((gi_a0[c][m] * gi_a0[d][n] * dGcov_a[m][n] for m in range(3) for n in range(3)), Jet())
            dc = (
                sum(
                    (
                        lc_eps(a, b, c) * lc_eps(p, i, d) * nab2_h_a[p][a][b][i]
                        for a in range(3)
                        for b in range(3)
                        for p in range(3)
                        for i in range(3)
                    ),
                    Jet(),
                )
                * detg_a0_inv
                * Fr(1, 2)
            )
            rem_formula = (
                tr_h_a0 * M_up_a0[c][d] * Fr(1, 2)
                - sum((M_up_a0[c][a] * h_mix_a0[d][a] for a in range(3)), Jet())
                - sum((h_up_a0[c][a] * M_mix_a0[d][a] for a in range(3)), Jet()) * Fr(1, 2)
            )
            ok_bilinear &= is_zero_to_deg(lhs - (dc + rem_formula), D - 2)
            rem_bad = (
                tr_h_a0 * M_up_a0[c][d]
                - sum((M_up_a0[c][a] * h_mix_a0[d][a] for a in range(3)), Jet())
                - sum((h_up_a0[c][a] * M_mix_a0[d][a] for a in range(3)), Jet()) * Fr(1, 2)
            )
            if c == 0 and d == 0:
                bad_bilinear_diff = (lhs - (dc + rem_bad)).at(0)

    check(
        "P1 [exact]: 3D curved double-curl + bilinear curvature remainder holds to jet degree D-2 on g_arb",
        ok_bilinear,
        f"all 9 components zero to deg {D - 2}",
    )
    check(
        "C1 [control]: perturbing (1/2)(tr_g h) M^{cd} coefficient to 1 breaks bilinear identity",
        bad_bilinear_diff != 0,
        f"err_00(0)={bad_bilinear_diff}",
    )

    # P2: Exact K~_{cd} Delta^{cd}(M, h) == 0 on g_aniso (and C2 generic B_{cd} control)
    M0 = [[M_t[i][j].tpart(0) for j in range(3)] for i in range(3)]
    M0_up = [[sum((M0[c][m] * gi0[m][d] for m in range(3)), Jet()) for d in range(3)] for c in range(3)]
    h0_up = [
        [sum((gi0[c][m] * gi0[d][n] * h_arb[m][n] for m in range(3) for n in range(3)), Jet()) for d in range(3)]
        for c in range(3)
    ]
    h0_mix = [[sum((gi0[c][m] * h_arb[m][d] for m in range(3)), Jet()) for d in range(3)] for c in range(3)]
    tr_h0 = h0_mix[0][0] + h0_mix[1][1] + h0_mix[2][2]
    Delta0 = [
        [
            tr_h0 * M0_up[c][d] * Fr(1, 2)
            - sum((M0_up[c][a] * h0_mix[d][a] for a in range(3)), Jet())
            - sum((h0_up[c][a] * M0[d][a] for a in range(3)), Jet()) * Fr(1, 2)
            for d in range(3)
        ]
        for c in range(3)
    ]
    K_dot_Delta = sum((Kcov[c][d] * Delta0[c][d] for c in range(3) for d in range(3)), Jet())
    check(
        "P2 [exact]: K~_{cd} Delta^{cd}(M, h) == 0 to jet degree D-2 on g_aniso",
        is_zero_to_deg(K_dot_Delta, D - 2),
        f"val(0)={K_dot_Delta.at(0)}",
    )

    B_ctrl = [Fr(1), Fr(2), Fr(3)]
    B_dot_Delta = sum((B_ctrl[c] * Delta0[c][c].at(0) for c in range(3)), Fr(0))
    check(
        "C2 [control]: contracting Delta^{cd}(M, h) with generic diag(1,2,3) != K~ is nonzero at y=0",
        B_dot_Delta != 0,
        f"B_cd Delta^cd(0)={B_dot_Delta}",
    )

    # P3: Trace identity g_{bi} (nabla J)^{bi} == (1/4)(nabla^a nabla^b K~_{ab} - Delta_g H~) at y=0
    tr_gradJ = sum((g0[b][i] * gradJ_up[b][i] for b in range(3) for i in range(3)), Jet())
    H_tilde = Kmix[0][0] + Kmix[1][1] + Kmix[2][2]
    nabK = [
        [
            [
                Kcov[m][c].d(p)
                - sum((Gm0[d][p][m] * Kcov[d][c] + Gm0[d][p][c] * Kcov[m][d] for d in range(3)), Jet())
                for c in range(3)
            ]
            for m in range(3)
        ]
        for p in range(3)
    ]
    v_cov = [H_tilde.d(a) - sum((gi0[b][m] * nabK[b][m][a] for b in range(3) for m in range(3)), Jet()) for a in range(3)]
    nab_v = [
        [v_cov[c].d(a) - sum((Gm0[d][a][c] * v_cov[d] for d in range(3)), Jet()) for c in range(3)]
        for a in range(3)
    ]
    div_v = sum((gi0[a][c] * nab_v[a][c] for a in range(3) for c in range(3)), Jet())

    diff_tr = (tr_gradJ + div_v * Fr(1, 4)).at(0)
    bad_tr = (tr_gradJ - div_v * Fr(1, 4)).at(0)
    check(
        "P3 [exact]: tr_g(nabla J)(0) == -(1/4) div_g(nabla H~ - div K~)(0) on g_aniso",
        diff_tr == 0 and tr_gradJ.at(0) != 0,
        f"tr_gradJ(0)={tr_gradJ.at(0)}, rhs={(-div_v * Fr(1, 4)).at(0)}, diff={diff_tr}",
    )
    check(
        "C3 [control]: flipping the sign in the trace identity gives nonzero residual at y=0",
        bad_tr != 0,
        f"wrong_sign_diff={bad_tr}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
