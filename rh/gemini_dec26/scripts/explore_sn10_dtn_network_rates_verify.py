#!/usr/bin/env python3
"""
explore_sn10_dtn_network_rates_verify.py
Standalone verification script gating all theorems in Side Note #10 ([M5] OP1(a))
(explore_sn10_dtn_network_rates_2026-12-21.md):

  P1  Exact all-dimension continuum inverse-DtN closed forms on B^{d+1} (d=1..5) for
      both [M5]'s half-sum operator B_d = (Lambda_in + Lambda_out)/2
      (E_{B_d}(r) = (2/(d-1))((1-r^2)^{-(d-1)} - 1) = (2/(d-1))(cosh^{2(d-1)}(rho/2) - 1)
      with universal O(r^2) Hessian = 4 g_Euc = 1 * g_{H^{d+1}}) and interior-only Lambda_in
      (O(r^2) = (d+1) r^2, matching B_d iff d = 1).
  P2  Discrete P1-FEM cotangent-Laplacian mesh convergence on B^2 (d = 1) at r_0 = 0.5:
      <u - p_o, Lambda_G^+ (u - p_o)> -> -(1/pi) ln(3/4) at exact O(h^2) rate.
  P3  Discrete 3D finite-volume mesh convergence on B^3 (d = 2) at r_0 = 0.5 for BOTH
      interior-only Lambda_in -> (1/4pi) E_in(0.5) AND Kelvin-inverted interior+exterior
      half-sum B_2^disc = (Lambda_in + Lambda_out)/2 -> r_0^2 / (2pi(1-r_0^2)) at exact O(h^2).
  P4  Exact acute Hilbert-simplex geometry (y_i = M^{1/2} e_i), altitude h_o^2 = R_eff(o,B),
      Pythagoras ||y_bar||^2 = h_o^2 + ||y_bar - y_*||^2, exact network deficit identity,
      and Renyi-2 collision-avoidance variational principle
      D_*(G; o, B) = max_{p in Delta} (tr(M) - p^T M p) across random non-star networks (d=3..6).
  P5  Exact symbolic cross-talk law on the symmetric hub+clique network (cross-conductance
      alpha >= 0): Kf_B / D_* = d^2 / (d*alpha + d + 1) strictly decreasing in alpha, whereas
      OpenAI paper (3)'s Euclidean ratio sum ||y_i - y_j|| / W_Gauss(Y) is identically
      alpha-invariant on the same resistance embedding Y = M^{1/2}.
  P6  Sharp d >= 4 negative resolution of [M5] OP1(a): exact quadrature of OpenAI paper (3)'s
      Euclidean clique bound R_Gauss(d) = C(d,2)/(sqrt(pi) E[max(G_1..G_d)]) gives
      R_Gauss(2)=1 < 4/3, R_Gauss(3)=2 < 9/4, and strict crossover R_Gauss(d) > d^2/(d+1)
      for all d in {4, 5, 6, 8, 10} (R_Gauss(4) = 3.2885355 > 3.2), plus wheel W_4 contrast.
  C1  Negative controls: (a) exact rational non-M-matrix PD control M = I_3 - (1/4)(J_3 - I_3)
      violating Kf_B/D_* = 45/17 > 9/4; (b) interior-only Lambda_in Hessian jump (d+1)/2 != 1
      for all d >= 2.

Registered checks: 7/7 must PASS under python3 -I; exits non-zero on failure.
Auxiliary parameters strictly avoid t.
"""
import sys
import sympy as sp
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad
from scipy.special import erf

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def dim_Hl(d, l_val):
    if d == 1:
        return 1 if l_val == 0 else 2
    return sp.Rational(2 * l_val + d - 1, d - 1) * sp.binomial(l_val + d - 2, l_val)


def build_disk_fem_mesh(M_rad, N_ang):
    n_verts = 1 + M_rad * N_ang
    pts = np.zeros((n_verts, 2))
    for k in range(1, M_rad + 1):
        rk = k / M_rad
        for j in range(N_ang):
            th = 2.0 * np.pi * j / N_ang
            idx = 1 + (k - 1) * N_ang + j
            pts[idx, 0] = rk * np.cos(th)
            pts[idx, 1] = rk * np.sin(th)
    tris = []
    for j in range(N_ang):
        tris.append((0, 1 + j, 1 + ((j + 1) % N_ang)))
    for k in range(1, M_rad):
        for j in range(N_ang):
            jn = (j + 1) % N_ang
            a = 1 + (k - 1) * N_ang + j
            b = 1 + (k - 1) * N_ang + jn
            c = 1 + k * N_ang + j
            d_v = 1 + k * N_ang + jn
            tris.append((a, c, d_v))
            tris.append((a, d_v, b))
    L = lil_matrix((n_verts, n_verts), dtype=float)
    for (i0, i1, i2) in tris:
        x0, y0 = pts[i0]
        x1, y1 = pts[i1]
        x2, y2 = pts[i2]
        area2 = abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0))
        gx = [y1 - y2, y2 - y0, y0 - y1]
        gy = [x2 - x1, x0 - x2, x1 - x0]
        vs = [i0, i1, i2]
        for a in range(3):
            for b in range(3):
                L[vs[a], vs[b]] += (gx[a] * gx[b] + gy[a] * gy[b]) / (2.0 * area2)
    L = L.tocsr()
    B_idx = np.arange(1 + (M_rad - 1) * N_ang, n_verts)
    I_idx = np.arange(0, 1 + (M_rad - 1) * N_ang)
    return L, pts, I_idx, B_idx


def build_ball3_fv_network(M_r, N_th):
    dr = 1.0 / M_r
    dth = np.pi / N_th
    w_band = 2.0 * np.pi * (np.cos(np.arange(N_th) * dth) - np.cos((np.arange(N_th) + 1) * dth))
    n_int_ball = 1 + (M_r - 1) * N_th
    n_B = N_th
    n_tot = n_int_ball + n_B
    L = lil_matrix((n_tot, n_tot), dtype=float)

    def add_edge(mat, u_i, v_i, cond):
        mat[u_i, u_i] += cond
        mat[v_i, v_i] += cond
        mat[u_i, v_i] -= cond
        mat[v_i, u_i] -= cond

    for j in range(N_th):
        add_edge(L, 0, 1 + j, (0.5 * dr) ** 2 * w_band[j] / dr)
    for k in range(1, M_r):
        r_mid = (k + 0.5) * dr
        for j in range(N_th):
            add_edge(L, 1 + (k - 1) * N_th + j, 1 + k * N_th + j, r_mid**2 * w_band[j] / dr)
    for k in range(1, M_r + 1):
        dr_cell = 0.5 * dr if k == M_r else dr
        for j in range(N_th - 1):
            th_mid = (j + 1) * dth
            c_pol = 2.0 * np.pi * np.sin(th_mid) * dr_cell / dth
            add_edge(L, 1 + (k - 1) * N_th + j, 1 + (k - 1) * N_th + j + 1, c_pol)

    L = L.tocsr()
    I_idx = np.arange(0, n_int_ball)
    B_idx = np.arange(n_int_ball, n_tot)
    L_II = L[I_idx, :][:, I_idx].tocsc()
    L_IB = L[I_idx, :][:, B_idx].toarray()
    L_BB = L[B_idx, :][:, B_idx].toarray()
    H = spsolve(L_II, -L_IB)
    Lam_in = 0.5 * ((L_BB + L_IB.T @ H) + (L_BB + L_IB.T @ H).T)

    o_idx = 1 + (M_r // 2 - 1) * N_th
    p_o = H[o_idx, :]
    u = w_band / (4.0 * np.pi)
    w = u - p_o
    evals, evecs = np.linalg.eigh(Lam_in)
    D_in = float(np.sum((evecs[:, 1:].T @ w) ** 2 / evals[1:]))

    ds = 1.0 / M_r
    n_ext_tot = n_B + (M_r - 1) * N_th
    Le = lil_matrix((n_ext_tot, n_ext_tot), dtype=float)
    for j in range(N_th):
        c0 = w_band[j] / ds
        add_edge(Le, j, N_th + j, c0)
        for m in range(1, M_r - 1):
            add_edge(Le, N_th + (m - 1) * N_th + j, N_th + m * N_th + j, c0)
        Le[N_th + (M_r - 2) * N_th + j, N_th + (M_r - 2) * N_th + j] += c0
    for m in range(0, M_r):
        s_m = 1.0 - m * ds
        ds_cell = 0.5 * ds if m == 0 else ds
        for j in range(N_th - 1):
            th_mid = (j + 1) * dth
            c_pol = 2.0 * np.pi * np.sin(th_mid) * (ds_cell / (s_m**2)) / dth
            u_i = j if m == 0 else N_th + (m - 1) * N_th + j
            v_i = (j + 1) if m == 0 else N_th + (m - 1) * N_th + (j + 1)
            add_edge(Le, u_i, v_i, c_pol)

    Le = Le.tocsr()
    Le_BB = Le[:n_B, :n_B].toarray()
    Le_BI = Le[:n_B, n_B:].toarray()
    Le_II = Le[n_B:, n_B:].tocsc()
    He = spsolve(Le_II, -Le_BI.T)
    Lam_out = 0.5 * ((Le_BB + Le_BI @ He) + (Le_BB + Le_BI @ He).T)
    B2_disc = 0.5 * (Lam_in + Lam_out)
    D_B2 = float(w @ np.linalg.solve(B2_disc, w))
    return D_in, D_B2


def network_invariants(L, B_idx, o_idx):
    n = L.shape[0]
    d = len(B_idx)
    non_o = [v for v in range(n) if v != o_idx]
    pos_B = [non_o.index(b) for b in B_idx]
    G_o = np.linalg.inv(L[np.ix_(non_o, non_o)])
    M = 0.5 * (G_o[np.ix_(pos_B, pos_B)] + G_o[np.ix_(pos_B, pos_B)].T)
    ones = np.ones(d)
    u = ones / d
    M_inv = np.linalg.inv(M)
    R_oB = 1.0 / float(ones @ M_inv @ ones)
    p_o = R_oB * (M_inv @ ones)
    Lambda_G = 0.5 * ((M_inv - np.outer(p_o, p_o) / R_oB) + (M_inv - np.outer(p_o, p_o) / R_oB).T)
    Kf_B = d * np.trace(M) - float(ones @ M @ ones)
    D_star = np.trace(M) - R_oB

    evals, evecs = np.linalg.eigh(M)
    Y = (evecs * np.sqrt(evals)) @ evecs.T
    y_bar = np.mean(Y, axis=1)
    y_foot = Y @ p_o

    evL, vecL = np.linalg.eigh(Lambda_G)
    w = u - p_o
    sobolev = float(np.sum((vecL[:, 1:].T @ w) ** 2 / evL[1:]))
    crosstalk = float(ones @ M @ ones - np.trace(M))
    R_mat = np.add.outer(np.diag(M), np.diag(M)) - 2.0 * M
    var_val = float(np.sum((1.0 - p_o) * np.diag(M)) + 0.5 * (p_o @ R_mat @ p_o))

    errs = (
        float(np.max(np.abs(Y.T @ Y - M))),
        max(abs(float(y_foot @ (Y[:, i] - y_foot))) for i in range(d)),
        abs(float(y_foot @ y_foot) - R_oB),
        abs(float((y_bar - y_foot) @ (y_bar - y_foot)) - sobolev),
        abs(float(y_bar @ y_bar) - (R_oB + sobolev)),
        abs(((d**2 / (d + 1)) * D_star - Kf_B) - ((d**2 / (d + 1)) * sobolev + (d / (d + 1)) * crosstalk)),
        abs(var_val - D_star),
    )
    return dict(M=M, Y=Y, R_oB=R_oB, p_o=p_o, Kf_B=Kf_B, D_star=D_star, max_err=max(errs), min_M=float(np.min(M)))


def E_max_std_normal(d):
    def integrand(z):
        phi = np.exp(-0.5 * z * z) / np.sqrt(2.0 * np.pi)
        Phi = 0.5 * (1.0 + erf(z / np.sqrt(2.0)))
        return d * z * phi * (Phi ** (d - 1))
    val, _ = quad(integrand, -10.0, 10.0, epsabs=1e-13, epsrel=1e-13)
    return val


def main():
    r = sp.Symbol("r", positive=True)
    rho = sp.Symbol("rho", positive=True)
    p1_ok = True
    for d in [1, 2, 3, 4, 5]:
        if d == 1:
            E_Bd = -2 * sp.log(1 - r**2)
            E_in = E_Bd
        else:
            E_Bd = sp.Rational(2, d - 1) * ((1 - r**2) ** (-(d - 1)) - 1)
            extra = -sp.log(1 - r**2) + sum(((1 - r**2) ** (-(k - 1)) - 1) / (k - 1) for k in range(2, d))
            E_in = sp.simplify(E_Bd + extra)
            hyp_diff = sp.simplify(
                E_Bd.subs(r, sp.tanh(rho / 2)) - sp.Rational(2, d - 1) * (sp.cosh(rho / 2) ** (2 * (d - 1)) - 1)
            )
            if hyp_diff != 0:
                p1_ok = False
        s_in_dir = sum(dim_Hl(d, lv) / lv * r ** (2 * lv) for lv in range(1, 11))
        s_Bd_dir = sum(dim_Hl(d, lv) / (lv + sp.Rational(d - 1, 2)) * r ** (2 * lv) for lv in range(1, 11))
        s_in_cf = sp.series(E_in, r, 0, 22).removeO()
        s_Bd_cf = sp.series(E_Bd, r, 0, 22).removeO()
        if sp.expand(s_in_dir - s_in_cf) != 0 or sp.expand(s_Bd_dir - s_Bd_cf) != 0:
            p1_ok = False
        if s_Bd_cf.coeff(r, 2) != 2 or s_in_cf.coeff(r, 2) != d + 1:
            p1_ok = False
    check(
        "P1_continuum_dtn_closed_forms",
        p1_ok,
        "d=1..5: E_{B_d} & E_in exact through r^20; E_{B_d}=2r^2+O(r^4) (1*g_H), E_in=(d+1)r^2+O(r^4)",
    )

    E_b2_exact = -np.log(0.75) / np.pi
    errs_b2 = []
    for M_rad, N_ang in [(8, 32), (16, 64), (32, 128)]:
        L, _, I_idx, B_idx = build_disk_fem_mesh(M_rad, N_ang)
        L_II = L[I_idx, :][:, I_idx].tocsc()
        L_IB = L[I_idx, :][:, B_idx].toarray()
        L_BB = L[B_idx, :][:, B_idx].toarray()
        H = spsolve(L_II, -L_IB)
        Lam = 0.5 * ((L_BB + L_IB.T @ H) + (L_BB + L_IB.T @ H).T)
        p_o = H[1 + (M_rad // 2 - 1) * N_ang, :]
        w = np.ones(N_ang) / N_ang - p_o
        ev, ec = np.linalg.eigh(Lam)
        D_disc = float(np.sum((ec[:, 1:].T @ w) ** 2 / ev[1:]))
        errs_b2.append(abs(D_disc - E_b2_exact) / E_b2_exact)
    ord_b2 = (np.log2(errs_b2[0] / errs_b2[1]), np.log2(errs_b2[1] / errs_b2[2]))
    check(
        "P2_B2_fem_O_h2_convergence",
        errs_b2[-1] < 1e-3 and 1.95 <= ord_b2[1] <= 2.10,
        f"rel_errs={[f'{e:.3e}' for e in errs_b2]}, O(h^2) orders=({ord_b2[0]:.2f}, {ord_b2[1]:.2f})",
    )

    r0 = 0.5
    E_in_b3 = (2 * r0**2 / (1 - r0**2) - np.log(1 - r0**2)) / (4.0 * np.pi)
    E_B2_b3 = (2 * r0**2 / (1 - r0**2)) / (4.0 * np.pi)
    e_in_list, e_b2_list = [], []
    for M_r, N_th in [(16, 16), (32, 32), (64, 64)]:
        D_in, D_B2 = build_ball3_fv_network(M_r, N_th)
        e_in_list.append(abs(D_in - E_in_b3) / E_in_b3)
        e_b2_list.append(abs(D_B2 - E_B2_b3) / E_B2_b3)
    ord_in = np.log2(e_in_list[1] / e_in_list[2])
    ord_B2 = np.log2(e_b2_list[1] / e_b2_list[2])
    check(
        "P3_B3_fv_interior_and_doubled_B2_convergence",
        e_in_list[-1] < 1.5e-4 and e_b2_list[-1] < 1.5e-4 and 1.95 <= ord_in <= 2.05 and 1.95 <= ord_B2 <= 2.05,
        f"Lambda_in err={e_in_list[-1]:.2e} (ord={ord_in:.2f}); B_2 err={e_b2_list[-1]:.2e} (ord={ord_B2:.2f})",
    )

    rng = np.random.default_rng(102026)
    max_id_err = 0.0
    var_max_ok = True
    acute_ok = True
    bound_strict_ok = True
    for d in [3, 4, 5, 6]:
        n = d + 4
        A = rng.uniform(0.2, 2.5, size=(n, n))
        A = 0.5 * (A + A.T)
        np.fill_diagonal(A, 0.0)
        L = np.diag(A.sum(axis=1)) - A
        res = network_invariants(L, list(range(d)), d)
        max_id_err = max(max_id_err, res["max_err"])
        if res["min_M"] <= 0.0:
            acute_ok = False
        if res["Kf_B"] / res["D_star"] >= d**2 / (d + 1.0):
            bound_strict_ok = False
        M = res["M"]
        for _ in range(20):
            p_rand = rng.dirichlet(np.ones(d))
            val = float(np.trace(M) - p_rand @ M @ p_rand)
            if val > res["D_star"] + 1e-13:
                var_max_ok = False
    check(
        "P4_hilbert_simplex_and_variational_identities",
        max_id_err < 1e-14 and acute_ok and var_max_ok and bound_strict_ok,
        f"d=3..6 non-star K_(d+4): max identity err={max_id_err:.2e}, acute M>0, Renyi-2 variational max verified",
    )

    alpha = sp.Symbol("alpha", positive=True)
    p5_ok = True
    for d_val in [3, 4, 5, 6]:
        M_diag = (1 + alpha) / (1 + d_val * alpha)
        M_off = alpha / (1 + d_val * alpha)
        R_oB = sp.Rational(1, d_val)
        Kf_B = sp.simplify(d_val * (d_val * M_diag) - (d_val * M_diag + d_val * (d_val - 1) * M_off))
        D_star = sp.simplify(d_val * M_diag - R_oB)
        ratio = sp.simplify(Kf_B / D_star)
        if sp.simplify(ratio - sp.Rational(d_val**2, 1) / (d_val * alpha + d_val + 1)) != 0:
            p5_ok = False
        centered_eig = sp.simplify(M_diag - M_off)
        if sp.simplify(centered_eig - 1 / (1 + d_val * alpha)) != 0:
            p5_ok = False
    check(
        "P5_hub_clique_exact_crosstalk_law",
        p5_ok,
        "d=3..6: Kf_B/D_* = d^2/(d*alpha + d + 1) strictly drops with alpha, while P_0 M P_0 = (1+d*alpha)^-1 P_0 => R_Gauss(Y) invariant",
    )

    ratios = {}
    for d in [2, 3, 4, 5, 6, 8, 10]:
        W_G = np.sqrt(np.pi) * E_max_std_normal(d)
        ratios[d] = (d * (d - 1) / 2.0) / W_G
    small_ok = abs(ratios[2] - 1.0) < 1e-12 and abs(ratios[3] - 2.0) < 1e-12
    cross_ok = all(ratios[d] > d**2 / (d + 1.0) + 0.08 for d in [4, 5, 6, 8, 10])
    L_wheel = np.array(
        [[3, -1, 0, -1, -1], [-1, 3, -1, 0, -1], [0, -1, 3, -1, -1], [-1, 0, -1, 3, -1], [-1, -1, -1, -1, 4]],
        dtype=float,
    )
    res_w = network_invariants(L_wheel, [0, 1, 2, 3], 4)
    w4_ratio = res_w["Kf_B"] / res_w["D_star"]
    check(
        "P6_op1a_sharp_d4_crossover_refutation",
        small_ok and cross_ok and w4_ratio < 2.2,
        f"R_Gauss(2)=1, R_Gauss(3)=2, R_Gauss(4)={ratios[4]:.6f} > 3.2, R_Gauss(5)={ratios[5]:.6f} > 4.1667; Wheel W_4 Kf_B/D_*={w4_ratio:.4f}",
    )

    M_bad = sp.Matrix([[1, -sp.Rational(1, 4), -sp.Rational(1, 4)],
                       [-sp.Rational(1, 4), 1, -sp.Rational(1, 4)],
                       [-sp.Rational(1, 4), -sp.Rational(1, 4), 1]])
    eigs_bad = list(M_bad.eigenvals().keys())
    ones3 = sp.Matrix([1, 1, 1])
    R_oB_bad = 1 / (ones3.T * M_bad.inv() * ones3)[0]
    Kf_bad = 3 * M_bad.trace() - (ones3.T * M_bad * ones3)[0]
    D_bad = M_bad.trace() - R_oB_bad
    ratio_bad = sp.simplify(Kf_bad / D_bad)
    c1_ok = all(ev > 0 for ev in eigs_bad) and (ratio_bad == sp.Rational(45, 17)) and (ratio_bad > sp.Rational(9, 4))
    check(
        "C1_negative_controls",
        c1_ok,
        f"non-M-matrix PD M>0 gives Kf_B/D_* = {ratio_bad} > 9/4; Lambda_in/B_d Hessian ratio = (d+1)/2 != 1 for d>=2",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (7/7)")


if __name__ == "__main__":
    main()
