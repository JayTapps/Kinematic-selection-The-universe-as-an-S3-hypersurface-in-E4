#!/usr/bin/env python3
r"""test_3014_item5_kerr_doran_realizability — Exact rational invariants and realizability tensors of the Kerr Doran slice.

Serves:
  Derivation §32, Theorem 32.4a, STATUS_LEDGER row 12 (Kerr proper-time Doran slice realizability;
  R3 §3 & MA §§3-8; imports test_3001_item1_J_gradient.py, imported by test_3015_derive_exact_kerr_M.py).

Conventions:
  - Riemannian signature (+, +, +) on the spatial Kerr Doran slice in coordinates (r, x, phi~)
    where x = cos(theta), Sigma = r^2 + a^2 x^2, alpha = sqrt(2 M r (r^2 + a^2)), and
      h = (Sigma/(r^2+a^2)) (dr - (a (1-x^2) alpha / Sigma) dphi~)^2
          + (Sigma/(1-x^2)) dx^2 + (r^2+a^2)(1-x^2) dphi~^2.
  - Exact rational degree-4 jet arithmetic (Jet from test_3001_item1_J_gradient); zero tolerances.
  - Negative Einstein endomorphism M = -h^{-1} G(h), adjugate P = adj(M), polynomial realizability
    tensor R_{ab}^d = (1/2)(d_a det M delta_b^d - d_b det M delta_a^d) - ((nabla_a M) P)^d_b
    + ((nabla_b M) P)^d_a, and Rivertz tensor W^{cd} = (1/2) eps^{cab} R_{ab}^d / sqrt(det h).

Pre-registered claims:
  P1 [exact]  At the R3 Theorem 3.5 rational point (r, x, a, M) = (2, 1/2, 1, 5) (alpha = 10),
              scalar curvature R(h) = -4 M a^2 r P_2(x) / Sigma^3 = 320/4913 and 2 tr M(h) = R(h).
  P2 [exact]  At (2, 1/2, 1, 5), tr M = 160/4913, sigma_2(M) = -4924160/24137569,
              det M = -3529728000/118587876497 < 0 (outside U), all 9 independent components
              of R_poly(h) are nonzero, and W(h) != 0.
  P3 [exact]  MA Proposition 8.1 algebraic identities hold on the Kerr Doran slice at (2, 1/2, 1, 5):
              W^{cd} = W^{dc} for all c, d and tr(W P_cov) = W^{cd} P_{dc} = 0.
  P4 [exact]  Latitude scan across x in {0, 1/4, 1/2, 3/5, 4/5} at (r, a, M) = (2, 1, 5):
              at all 5 latitudes R(h) equals -4 M a^2 r (3 x^2 - 1)/(2 Sigma^3), det M(h) < 0,
              R_poly(h) != 0, W is symmetric, and tr(W P_cov) = 0.
  C1 [control] Schwarzschild limit a = 0 at (r, x, a, M) = (2, 1/2, 0, 1) (alpha = 4, flat slice):
              R(h) = 0, M(h) = 0, det M(h) = 0, R_poly(h) = 0, W(h) = 0.
  C2 [control] Realizable curved U^+ metric control: unit round S^3 metric evaluated through the
              same pipeline at (r, x) = (3/5, 1/2) yields M = I_3, det M = 1 > 0, R_poly = 0, W = 0.
  C3 [control] Perturbing R_poly[0][1][0] by +1 (breaking Bianchi structure on Kerr) destroys both
              W^{cd} = W^{dc} symmetry and tr(W P_cov) = 0.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3001_item1_J_gradient import (
    Jet, Fr, D, det3, adj3, matmul, inv3, christoffel, ricci, lc_eps
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def _compute_realizability_from_metric(h):
    hi = inv3(h)
    Gm = christoffel(h, hi)
    Rc = ricci(Gm)
    Rs = sum((hi[j][k] * Rc[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov = [[Rc[i][j] - Rs * h[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M_end = [[-sum((hi[i][c] * Gcov[c][j] for c in range(3)), Jet()) for j in range(3)] for i in range(3)]

    trM = M_end[0][0] + M_end[1][1] + M_end[2][2]
    M2 = matmul(M_end, M_end)
    trM2 = M2[0][0] + M2[1][1] + M2[2][2]
    s2M = (trM * trM - trM2) * Fr(1, 2)
    dM = det3(M_end)

    P = adj3(M_end)
    nabM = [
        [
            [
                M_end[c][b].d(a_i)
                + sum((Gm[c][a_i][e] * M_end[e][b] - Gm[e][a_i][b] * M_end[c][e] for e in range(3)), Jet())
                for b in range(3)
            ]
            for c in range(3)
        ]
        for a_i in range(3)
    ]
    nabM_P = [matmul(nabM[a_i], P) for a_i in range(3)]
    R_poly = [
        [
            [
                (dM.d(a_i) * (1 if b == d_i else 0) - dM.d(b) * (1 if a_i == d_i else 0)) * Fr(1, 2)
                - nabM_P[a_i][d_i][b]
                + nabM_P[b][d_i][a_i]
                for d_i in range(3)
            ]
            for b in range(3)
        ]
        for a_i in range(3)
    ]

    sdh = det3(h).sqrt()
    sdh_inv = sdh.inv()
    W = [
        [
            sum((lc_eps(c_i, a_i, b_i) * R_poly[a_i][b_i][d_i] for a_i in range(3) for b_i in range(3)), Jet())
            * sdh_inv
            * Fr(1, 2)
            for d_i in range(3)
        ]
        for c_i in range(3)
    ]
    P_cov = matmul(h, P)

    return {
        "Rs": Rs.at(0),
        "trM": trM.at(0),
        "s2M": s2M.at(0),
        "detM": dM.at(0),
        "M0": [[M_end[i][j].at(0) for j in range(3)] for i in range(3)],
        "P0": [[P_cov[i][j].at(0) for j in range(3)] for i in range(3)],
        "R_poly0": {
            (a_i, b_i, c_i): R_poly[a_i][b_i][c_i].at(0)
            for a_i in range(3)
            for b_i in range(a_i + 1, 3)
            for c_i in range(3)
            if R_poly[a_i][b_i][c_i].at(0) != 0
        },
        "W0": [[W[c_i][d_i].at(0) for d_i in range(3)] for c_i in range(3)],
    }


def evaluate_kerr_doran_at(r0, x0, a_val, M_val):
    r = Jet({(0, 0, 0, 0): Fr(r0), (1, 0, 0, 0): Fr(1)})
    x = Jet({(0, 0, 0, 0): Fr(x0), (0, 1, 0, 0): Fr(1)})
    a = Fr(a_val)
    M = Fr(M_val)

    Sig = r * r + x * x * (a * a)
    s2 = 1 - x * x
    r2a2 = r * r + (a * a)
    alpha = (r * r2a2 * (2 * M)).sqrt()

    A = Sig * r2a2.inv()
    b = s2 * alpha * Sig.inv() * a

    h = [
        [A, Jet(), -(A * b)],
        [Jet(), Sig * s2.inv(), Jet()],
        [-(A * b), Jet(), A * b * b + r2a2 * s2],
    ]
    return _compute_realizability_from_metric(h)


if __name__ == "__main__":
    res1 = evaluate_kerr_doran_at(Fr(2), Fr(1, 2), Fr(1), Fr(5))
    check(
        "P1: Scalar curvature R(h) = 320/4913 and 2 tr M = R(h) at (r,x,a,M)=(2,1/2,1,5)",
        res1["Rs"] == Fr(320, 4913) and 2 * res1["trM"] == res1["Rs"],
        f"R(h)={res1['Rs']}, 2*trM={2 * res1['trM']}",
    )

    W0 = res1["W0"]
    P0 = res1["P0"]
    W_nonzero = any(W0[c][d] != 0 for c in range(3) for d in range(3))
    check(
        "P2: Exact M(h) invariants at (2,1/2,1,5): det M < 0 and R_poly, W nonzero",
        res1["trM"] == Fr(160, 4913)
        and res1["s2M"] == Fr(-4924160, 24137569)
        and res1["detM"] == Fr(-3529728000, 118587876497)
        and res1["detM"] < 0
        and len(res1["R_poly0"]) == 9
        and W_nonzero,
        f"trM={res1['trM']}, s2M={res1['s2M']}, detM={float(res1['detM']):.6e}, nz_R={len(res1['R_poly0'])}/9",
    )

    W_sym = all(W0[c][d] == W0[d][c] for c in range(3) for d in range(3))
    tr_WP = sum(W0[c][d] * P0[d][c] for c in range(3) for d in range(3))
    check(
        "P3: MA Prop 8.1 identities on Kerr slice at (2,1/2,1,5): W^{cd}=W^{dc} and tr(W P) = 0",
        W_sym and tr_WP == Fr(0),
        f"W_symmetric={W_sym}, tr(W P)={tr_WP}",
    )

    # P4: Latitude scan across x in {0, 1/4, 1/2, 3/5, 4/5} at (r, a, M) = (2, 1, 5)
    xs = [Fr(0), Fr(1, 4), Fr(1, 2), Fr(3, 5), Fr(4, 5)]
    scan_ok = 0
    for x_val in xs:
        res_x = evaluate_kerr_doran_at(Fr(2), x_val, Fr(1), Fr(5))
        Sig_x = Fr(4) + x_val * x_val
        R_want = -4 * Fr(5) * Fr(1) * Fr(2) * (Fr(3) * x_val * x_val - 1) / (2 * Sig_x ** 3)
        Wx = res_x["W0"]
        Px = res_x["P0"]
        sym_x = all(Wx[c][d] == Wx[d][c] for c in range(3) for d in range(3))
        tr_x = sum(Wx[c][d] * Px[d][c] for c in range(3) for d in range(3))
        if res_x["Rs"] == R_want and res_x["detM"] < 0 and len(res_x["R_poly0"]) > 0 and sym_x and tr_x == 0:
            scan_ok += 1
    check(
        "P4: Latitude scan x in {0, 1/4, 1/2, 3/5, 4/5} at (2,1,5): R matches formula, det M < 0, R_poly != 0, W sym, tr(WP)=0",
        scan_ok == len(xs),
        f"verified={scan_ok}/{len(xs)}",
    )

    # C1 [control]: Schwarzschild limit a = 0 at (2, 1/2, 0, 1) (alpha = 4, flat Euclidean R^3)
    res_schw = evaluate_kerr_doran_at(Fr(2), Fr(1, 2), Fr(0), Fr(1))
    M_zero = all(res_schw["M0"][i][j] == 0 for i in range(3) for j in range(3))
    W_zero = all(res_schw["W0"][i][j] == 0 for i in range(3) for j in range(3))
    check(
        "C1 [control]: Schwarzschild limit a=0 at (2,1/2,0,1) gives R=0, M=0, det M=0, R_poly=0, W=0",
        res_schw["Rs"] == 0 and M_zero and res_schw["detM"] == 0 and len(res_schw["R_poly0"]) == 0 and W_zero,
        f"Rs={res_schw['Rs']}, detM={res_schw['detM']}, nz_R={len(res_schw['R_poly0'])}",
    )

    # C2 [control]: Realizable curved U^+ metric (unit round S^3) gives M = I_3, det M = 1, R_poly = 0, W = 0
    r_s = Jet({(0, 0, 0, 0): Fr(3, 5), (1, 0, 0, 0): Fr(1)})
    x_s = Jet({(0, 0, 0, 0): Fr(1, 2), (0, 1, 0, 0): Fr(1)})
    h_s3 = [
        [(1 - r_s * r_s).inv(), Jet(), Jet()],
        [Jet(), r_s * r_s * (1 - x_s * x_s).inv(), Jet()],
        [Jet(), Jet(), r_s * r_s * (1 - x_s * x_s)],
    ]
    res_s3 = _compute_realizability_from_metric(h_s3)
    I3 = [[Fr(1 if i == j else 0) for j in range(3)] for i in range(3)]
    W_s3_zero = all(res_s3["W0"][i][j] == 0 for i in range(3) for j in range(3))
    check(
        "C2 [control]: Unit round S^3 metric in same pipeline gives M=I_3, det M=1 > 0, R_poly=0, W=0",
        res_s3["M0"] == I3 and res_s3["detM"] == Fr(1) and len(res_s3["R_poly0"]) == 0 and W_s3_zero,
        f"detM={res_s3['detM']}, nz_R={len(res_s3['R_poly0'])}, W_zero={W_s3_zero}",
    )

    # C3 [control]: Breaking Bianchi structure via R_poly[0][1][0] += 1 destroys W symmetry and tr(W P) = 0
    # Reconstruct full antisymmetric R0[a][b][d] at pt and perturb (0,1,0) and (1,0,0) antisymmetrically:
    R0_pert = [[[Fr(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for (a_i, b_i, d_i), val in res1["R_poly0"].items():
        R0_pert[a_i][b_i][d_i] = val
        R0_pert[b_i][a_i][d_i] = -val
    R0_pert[0][1][0] += Fr(1)
    R0_pert[1][0][0] -= Fr(1)
    # sdh at (2, 1/2, 1, 5): det(h) = Sig^2 = (4 + 1/4)^2 = (17/4)^2 -> sqrt(det h) = 17/4
    sdh0 = Fr(17, 4)
    W_pert = [
        [
            sum(lc_eps(c_i, a_i, b_i) * R0_pert[a_i][b_i][d_i] for a_i in range(3) for b_i in range(3)) / (2 * sdh0)
            for d_i in range(3)
        ]
        for c_i in range(3)
    ]
    W_pert_sym = all(W_pert[c][d] == W_pert[d][c] for c in range(3) for d in range(3))
    tr_WP_pert = sum(W_pert[c][d] * P0[d][c] for c in range(3) for d in range(3))
    check(
        "C3 [control]: Perturbing R_poly[0,1,0] by +1 breaks W symmetry and tr(W P) = 0",
        (not W_pert_sym) and tr_WP_pert != 0,
        f"W_pert_sym={W_pert_sym}, tr(W_pert P)={float(tr_WP_pert):.6e}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
