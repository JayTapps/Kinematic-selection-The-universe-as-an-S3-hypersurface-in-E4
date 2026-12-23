#!/usr/bin/env python3
"""
test_648_bohm_nodes_and_gue.py
KS RH Extension 2 — Sturm-Liouville / Bohm Eigenfunction Nodes (Ledger Row 54),
Frequency-Space Zero-Node Pinning, and 53-Zero GUE Level Repulsion Extracted
from Only 12 KS Prime Powers (Zero Zeros Used as Input).

Targets: KS §44.5, §54.3, §58.6, §59, S4, S5; KS_RH_Unified_Monograph_nov26 §5.9, §7.2;
         ledger rows 53-54; Octality Matrix cells 5.8, 7.8, 23.8.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: Exact Sturm-Liouville / Bohm nodal oscillation & interlacing on the
           90-degree 1D Markov Krein-string generator J_20 (built purely from
           s = 1/2 cumulants, ZERO zeros used):
           (a) eigenvector k (k = 1..12, ordered by ascending boost height gamma_k)
               has EXACTLY k - 1 sign changes (nodes) along the Krein ladder;
           (b) piecewise-linear nodal locations of mode k+1 strictly interlace
               those of mode k for k = 2..10.
  P2 [C2]: Advance-window eigenfunctions f_k(u) on [-L, L] (2L = 2.5, M = 36,
           only 8 prime powers):
           (a) in boost-frequency space, f_hat_k(r) peaks at gamma_k and places
               exact nodes on every other zero: |f_hat_k(gamma_j)/f_hat_k(gamma_k)| < 1e-11
               for all 1 <= j != k <= 6;
           (b) in position space on (0, L), node counts increase monotonically and
               track standing-wave half-wavelengths floor(gamma_k * L / pi) within 2.
  P3 [C2]: 53-zero extraction & GUE level repulsion from ONLY 12 KS prime powers
           (2L = 3.0, M = 95, ZERO zeros used as input):
           (a) all 53 consecutive modes match true gamma_1..gamma_53 to < 0.05,
               with err(gamma_25) < 1e-9 and err(gamma_40) < 5e-5;
           (b) unfolded consecutive spacing ratio <r> matches true zeros to < 1e-3,
               sits in the GUE repulsion regime (0.58 < <r> < 0.65), and shows
               strict level repulsion: min unfolded spacing s_min > 0.35,
               0% small spacings (s < 0.3, vs 25.9% Poisson), Var(s) < 0.15.
  P4 [C3]: Spectral-statistics controls distinguishing KS Clock II from Clock I & Poisson:
           (a) Clock-I round S^3 leaf levels n = 1..53 give <r> == 1.0 and Var(s) == 0;
           (b) deterministic seeded Poisson spectrum (5000 spacings) gives <r> within 0.02
               of exact 2*ln(2) - 1 = 0.3863 and Var(s) within 0.05 of 1.0, cleanly
               separated from KS Clock II's GUE repulsion.
"""

import sys
import numpy as np
import scipy.linalg as la
import scipy.integrate as integrate
import mpmath as mp

mp.mp.dps = 180
GAMMA_E = float(mp.euler)
LN_PI = float(np.log(np.pi))


def count_sign_changes(v):
    s = np.sign(v)
    s = s[s != 0]
    return int(np.sum(s[:-1] * s[1:] < 0))


def linear_node_positions(v):
    nodes = []
    for i in range(len(v) - 1):
        if v[i] == 0.0:
            nodes.append(float(i))
        elif v[i] * v[i + 1] < 0.0:
            t = abs(v[i]) / (abs(v[i]) + abs(v[i + 1]))
            nodes.append(i + t)
    return nodes


def build_krein_J20():
    N_mom = 40
    M_deg = 2 * N_mom + 2
    z_c = [mp.zeta(mp.mpf("0.5"), derivative=m) / mp.factorial(m) for m in range(M_deg + 1)]
    ld = [mp.mpf(0)] * M_deg
    for m in range(M_deg):
        s = (m + 1) * z_c[m + 1]
        for j in range(m):
            s -= z_c[m - j] * ld[j]
        ld[m] = s / z_c[0]
    mu = []
    for n in range(N_mom):
        m = 2 * n + 1
        c_pole = -2 * mp.power(4, n + 1)
        c_gam = mp.mpf("0.5") * mp.psi(m, mp.mpf("0.25")) / (mp.power(2, m) * mp.factorial(m))
        mu.append(((-1) ** n) * (c_pole + c_gam + ld[m]) / 2)

    M = len(mu)
    q = [[mp.mpf(0)] * M for _ in range(M)]
    e = [[mp.mpf(0)] * M for _ in range(M)]
    for k in range(M - 1):
        q[1][k] = mu[k + 1] / mu[k]
    max_m = M // 2
    for m in range(1, max_m):
        for k in range(M - 2 * m):
            e[m][k] = q[m][k + 1] - q[m][k] + e[m - 1][k + 1]
        for k in range(M - 2 * m - 1):
            q[m + 1][k] = (e[m][k + 1] / e[m][k]) * q[m][k + 1]
    qs = [q[m][0] for m in range(1, max_m + 1)]
    es = [e[m][0] for m in range(1, max_m)]

    J = np.zeros((20, 20))
    J[0, 0] = float(qs[0])
    for k in range(1, 20):
        J[k, k] = float(qs[k] + es[k - 1])
        J[k - 1, k] = J[k, k - 1] = float(mp.sqrt(qs[k - 1] * es[k - 1]))
    return J


def von_mangoldt_sparse(N):
    lam = np.zeros(N + 1)
    is_prime = np.ones(N + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, N + 1):
        if is_prime[p]:
            lp = np.log(p)
            pk = p
            while pk <= N:
                lam[pk] = lp
                pk *= p
            is_prime[2 * p :: p] = False
    idx = np.nonzero(lam)[0]
    return idx, lam[idx] / np.sqrt(idx), np.log(idx)


def build_WK_fast(twoL, M, weights, ln_n):
    L = twoL / 2.0
    u_max = 2.0 * L
    a = np.arange(M + 1) * (np.pi / L)
    sgns = np.where(np.arange(M + 1) % 2 == 0, 1.0, -1.0)
    A_vec = sgns * np.sinh(0.5 * L) / (0.25 + a * a)

    I_sin = np.zeros(M + 1)
    for k in range(1, M + 1):
        ak = a[k]
        val, _ = integrate.quad(
            lambda v: np.exp(-0.5 * v) * np.sin(ak * v) / (1.0 - np.exp(-2.0 * v)),
            0.0, u_max, epsabs=1e-13, epsrel=1e-13, limit=500,
        )
        I_sin[k] = val

    ai2 = a[:, None] ** 2
    aj2 = a[None, :] ** 2
    sgn_mat = sgns[:, None] * sgns[None, :]
    diff_a2 = ai2 - aj2
    np.fill_diagonal(diff_a2, 1.0)
    P_pair = 2.0 * sgn_mat * (a[None, :] * I_sin[None, :] - a[:, None] * I_sin[:, None]) / diff_a2

    for k in range(M + 1):
        ak = a[k]
        g0 = 2.0 * L if k == 0 else L

        def integ(v):
            if k == 0:
                gv = 2.0 * L - v
            else:
                gv = 0.5 * (2.0 * L - v) * np.cos(ak * v) - 0.5 * np.sin(ak * v) / ak
            return (np.exp(-2.0 * v) * g0 - np.exp(-0.5 * v) * gv) / (1.0 - np.exp(-2.0 * v))

        val_fin, _ = integrate.quad(integ, 0.0, u_max, epsabs=1e-13, epsrel=1e-13, limit=500)
        tail = -0.5 * g0 * np.log(1.0 - np.exp(-2.0 * u_max))
        P_pair[k, k] = g0 * (LN_PI + GAMMA_E) - 2.0 * (val_fin + tail)

    mask = ln_n <= u_max + 1e-12
    st_m, w_m = ln_n[mask], weights[mask]
    n_ign = int(np.sum(mask))
    P_ign = np.zeros((M + 1, M + 1))
    if n_ign > 0:
        sin_mat = np.sin(a[:, None] * st_m[None, :])
        w_sin = sin_mat @ w_m
        P_ign = 2.0 * sgn_mat * (a[None, :] * w_sin[None, :] - a[:, None] * w_sin[:, None]) / diff_a2
        for k in range(M + 1):
            if k == 0:
                gv = 2.0 * L - st_m
            else:
                ak = a[k]
                gv = 0.5 * (2.0 * L - st_m) * np.cos(ak * st_m) - 0.5 * np.sin(ak * st_m) / ak
            P_ign[k, k] = 2.0 * float(np.sum(w_m * gv))

    W_full = 2.0 * np.outer(A_vec, A_vec) - (P_pair + P_ign)
    C = np.zeros((M + 1, M))
    D = np.zeros((M + 1, M))
    for k in range(1, M + 1):
        C[k, k - 1] = 1.0
        C[0, k - 1] = -1.0 if (k % 2 == 0) else 1.0
        D[k, k - 1] = a[k] ** 2
    W_psi = 0.5 * (C.T @ W_full @ C + (C.T @ W_full @ C).T)
    K_psi = 0.5 * (D.T @ W_full @ C + C.T @ W_full @ D)
    return L, C, W_psi, K_psi, n_ign


def f_hat_cos(c_vec, r, L):
    r = np.asarray(r, dtype=float)
    out = np.zeros_like(r)
    for m, cm in enumerate(c_vec):
        a = m * np.pi / L
        sgn = 1.0 if (m % 2 == 0) else -1.0
        diff = r * r - a * a
        term = np.where(
            np.abs(diff) < 1e-10,
            L if m > 0 else 2.0 * L,
            sgn * 2.0 * r * np.sin(r * L) / np.where(np.abs(diff) < 1e-10, 1.0, diff),
        )
        out += cm * term
    return out


def unfold(gs):
    return (gs / (2.0 * np.pi)) * np.log(gs / (2.0 * np.pi * np.e)) + 0.875


def spacing_stats(u_vals):
    sp = np.diff(u_vals)
    r = np.minimum(sp[:-1], sp[1:]) / np.maximum(sp[:-1], sp[1:])
    return float(np.mean(r)), float(np.min(sp)), float(np.var(sp)), float(np.mean(sp < 0.3))


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    # --- P1: Sturm-Liouville nodal count & strict interlacing on J_20 ---
    J20 = build_krein_J20()
    eigs, vecs = la.eigh(J20)
    order = np.argsort(eigs)[::-1]
    V20 = vecs[:, order]
    counts = [count_sign_changes(V20[:, k]) for k in range(12)]
    counts_ok = all(counts[k] == k for k in range(12))

    interlace_ok = True
    for k in range(1, 10):
        n_prev = linear_node_positions(V20[:, k])
        n_next = linear_node_positions(V20[:, k + 1])
        if len(n_next) != len(n_prev) + 1:
            interlace_ok = False
        else:
            for idx_p, pos in enumerate(n_prev):
                if not (n_next[idx_p] < pos < n_next[idx_p + 1]):
                    interlace_ok = False
    record(
        "P1 [C2] Sturm-Liouville / Bohm nodal count & interlacing on J_20",
        counts_ok and interlace_ok,
        f"nodes(k=1..12)={counts}, strict_interlacing={interlace_ok}",
    )

    # --- P2: Frequency-space zero-node pinning & position-space standing waves ---
    _, weights, ln_n = von_mangoldt_sparse(5000)
    true_z = [float(mp.im(mp.zetazero(k))) for k in range(1, 61)]

    L25, C25, W25, K25, n25 = build_WK_fast(2.5, 36, weights, ln_n)
    ew25, Vw25 = la.eigh(W25)
    keep25 = ew25 > 1e-11 * ew25[-1]
    Vk25 = Vw25[:, keep25]
    inv25 = 1.0 / np.sqrt(ew25[keep25])
    B25 = (inv25[:, None] * (Vk25.T @ K25 @ Vk25)) * inv25[None, :]
    B25 = 0.5 * (B25 + B25.T)
    lam25, U25 = la.eigh(B25)
    g25 = np.sqrt(np.maximum(0.0, lam25))
    V_cos25 = C25 @ (Vk25 @ (inv25[:, None] * U25))

    tz6 = np.array(true_z[:6])
    max_offdiag = 0.0
    for k in range(6):
        vals = np.abs(f_hat_cos(V_cos25[:, k], tz6, L25))
        vals /= vals[k]
        for j in range(6):
            if j != k:
                max_offdiag = max(max_offdiag, float(vals[j]))

    u_grid = np.linspace(1e-4, L25 - 1e-4, 2000)
    pos_nodes = []
    half_wave_diffs = []
    for k in range(6):
        fu = sum(V_cos25[m, k] * np.cos(m * np.pi * u_grid / L25) for m in range(37))
        nc = count_sign_changes(fu)
        pos_nodes.append(nc)
        half_wave_diffs.append(abs(nc - int(np.floor(g25[k] * L25 / np.pi))))
    mono_ok = all(pos_nodes[k] < pos_nodes[k + 1] for k in range(5))
    p2_ok = max_offdiag < 1e-11 and mono_ok and max(half_wave_diffs) <= 2
    record(
        "P2 [C2] Frequency-space zero-node pinning & standing-wave nodes",
        p2_ok,
        f"max_offdiag_node={max_offdiag:.2e}, pos_nodes(0,L)={pos_nodes}, max_hw_diff={max(half_wave_diffs)}",
    )

    # --- P3: 53-zero extraction & GUE level repulsion from 12 prime powers ---
    L30, C30, W30, K30, n30 = build_WK_fast(3.0, 95, weights, ln_n)
    ew30, Vw30 = la.eigh(W30)
    keep30 = ew30 > 1e-11 * ew30[-1]
    Vk30 = Vw30[:, keep30]
    inv30 = 1.0 / np.sqrt(ew30[keep30])
    B30 = (inv30[:, None] * (Vk30.T @ K30 @ Vk30)) * inv30[None, :]
    B30 = 0.5 * (B30 + B30.T)
    lam30 = la.eigvalsh(B30)
    g30 = np.sqrt(np.maximum(0.0, lam30))

    n_good = 0
    for k in range(min(len(g30), len(true_z))):
        if abs(g30[k] - true_z[k]) < 0.05:
            n_good += 1
        else:
            break
    e25 = abs(float(g30[24]) - true_z[24])
    e40 = abs(float(g30[39]) - true_z[39])

    r_ks, smin_ks, var_ks, fsmall_ks = spacing_stats(unfold(g30[:n_good]))
    r_tr, _, _, _ = spacing_stats(unfold(np.array(true_z[:n_good])))

    p3_ok = (
        n30 == 12
        and n_good >= 53
        and e25 < 1e-9
        and e40 < 5e-5
        and abs(r_ks - r_tr) < 1e-3
        and 0.58 < r_ks < 0.65
        and smin_ks > 0.35
        and fsmall_ks == 0.0
        and var_ks < 0.15
    )
    record(
        "P3 [C2] 53-zero extraction & GUE repulsion from 12 prime powers",
        p3_ok,
        f"#pp={n30}, matched={n_good} (e25={e25:.2e}, e40={e40:.2e}), "
        f"<r>={r_ks:.5f} (true {r_tr:.5f}), s_min={smin_ks:.3f}, f(<0.3)={fsmall_ks:.1f}, Var={var_ks:.4f}",
    )

    # --- P4: Clock-I & Poisson controls ---
    r_leaf, _, var_leaf, _ = spacing_stats(np.arange(1, 54, dtype=float))
    rng = np.random.default_rng(20261121)
    u_pois = np.cumsum(rng.exponential(1.0, size=5001))
    r_pois, _, var_pois, fsmall_pois = spacing_stats(u_pois)
    exact_r_pois = 2.0 * np.log(2.0) - 1.0
    p4_ok = (
        abs(r_leaf - 1.0) < 1e-12
        and var_leaf < 1e-12
        and abs(r_pois - exact_r_pois) < 0.02
        and abs(var_pois - 1.0) < 0.05
        and fsmall_pois > 0.22
    )
    record(
        "P4 [C3] Clock-I & Poisson controls cleanly separated from KS Clock II",
        p4_ok,
        f"Clock-I: <r>={r_leaf:.3f}, Var={var_leaf:.1e} | Poisson: <r>={r_pois:.4f} (ex {exact_r_pois:.4f}), Var={var_pois:.3f}, f(<0.3)={100*fsmall_pois:.1f}%",
    )

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (4/4).")


if __name__ == "__main__":
    main()
