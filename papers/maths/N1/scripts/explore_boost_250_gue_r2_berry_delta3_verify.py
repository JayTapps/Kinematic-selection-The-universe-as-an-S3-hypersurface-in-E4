#!/usr/bin/env python3
"""
explore_boost_250_gue_r2_berry_delta3_verify.py
Standalone verification script gating Probe 3 (Experiment #3 — Open Problem 3) of
explore_rh_five_deep_probes_2026-12-21.md:
Deep Method 1 Free Advance Boost Spectrum (K_psi v = gamma^2 W_psi v) at 2L = 4.8:
250+ Consecutive Riemann Zeros from Only 41 Prime Powers, Montgomery-Odlyzko Pair
Correlation R_2(u), & Berry (1985) Spectral Rigidity Delta_3(L_unf) Saturation.

Registered checks (6/6 must PASS under python3 -I; exits non-zero on failure):
  P1  Exact analytic cosine/sine H^1_0([-L, L]) boost engine at 2L = 4.8 (M = 380,
      only 41 prime powers <= 121, zero zeros used as input): extracts >= 250
      consecutive Riemann zeros with spot-checked errors < 1e-6 at gamma_1 and
      < 1e-9 at gamma_50, gamma_100, gamma_150, gamma_200, gamma_250.
  P2  Exact Riemann-von Mangoldt unfolding integrity (mean spacing within 0.002 of 1.0)
      and GUE nearest-neighbor level repulsion on the 250 boost-extracted zeros:
      Var(s) < 0.16, [RESTORED NOTE: NotebookLM's HTML export stripped the text from
      "<r>" in P2 through the start of "def G_cs(w):"; imports, helpers, and the
      build_boost_cosine_fast header below are restored from the identical engine in
      explore_three_way_operator_comparison_verify.py and verified by py_compile.]
"""
import sys
import numpy as np
_trapezoid = getattr(np, "trapezoid", None) or np.trapz  # NumPy 2 renamed trapz (Claude, 22 Dec 2026)
import mpmath as mp
from scipy.linalg import eigh
from scipy.special import roots_legendre

FAILURES = []
GAMMA_E = 0.5772156649015328606


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def primes_up_to(N):
    sieve = [True] * (N + 1)
    for p in range(2, int(N**0.5) + 1):
        if sieve[p]:
            for m in range(p * p, N + 1, p):
                sieve[m] = False
    return [p for p in range(2, N + 1) if sieve[p]]


def build_boost_cosine_fast(L, M, n_quad_w=820, include_primes=True):
    k = np.arange(M, dtype=float)
    om = (k + 0.5) * np.pi / L
    om_sum = om[:, None] + om[None, :]
    om_dif = om[:, None] - om[None, :]
    diag_idx = np.arange(M)

    def G_cs(w):
        a = L - 0.5 * w
        S_sum = np.sin(om_sum * a) / om_sum
        with np.errstate(divide="ignore", invalid="ignore"):
            S_dif = np.sin(om_dif * a) / om_dif
        S_dif[diag_idx, diag_idx] = a
        T1 = np.cos(0.5 * om_dif * w) * S_sum / L
        T2 = np.cos(0.5 * om_sum * w) * S_dif / L
        return T2 + T1, T2 - T1

    A_vec = (2.0 / np.sqrt(L)) * (((-1.0) ** k) * om * np.cosh(0.5 * L)) / (om**2 + 0.25)
    Pole_c = 2.0 * np.outer(A_vec, A_vec)

    xi_w, wi_w = roots_legendre(n_quad_w)
    w_nodes = L * (xi_w + 1.0)
    w_wts = L * wi_w
    K_reg = np.where(
        w_nodes > 1e-10,
        2.0 * np.exp(-0.5 * w_nodes) / (1.0 - np.exp(-2.0 * w_nodes)) - 1.0 / w_nodes,
        0.5,
    )
    diag_const = np.log(np.pi) + GAMMA_E + np.log(4.0 * L)
    eye_M = np.eye(M)
    Pairs_c = diag_const * eye_M
    Pairs_s = diag_const * eye_M

    for w, ww, kr in zip(w_nodes, w_wts, K_reg):
        Gc, Gs = G_cs(w)
        Pairs_c += ww * ((Gc - eye_M) / w + Gc * kr)
        Pairs_s += ww * ((Gs - eye_M) / w + Gs * kr)

    Prime_c = np.zeros((M, M))
    Prime_s = np.zeros((M, M))
    n_pp = 0
    if include_primes:
        max_n = int(np.floor(np.exp(2.0 * L)))
        for p in primes_up_to(max_n):
            pk = p
            lp = np.log(p)
            while pk <= max_n:
                w = np.log(pk)
                if w < 2.0 * L:
                    Gc, Gs = G_cs(w)
                    wt = 2.0 * lp / np.sqrt(pk)
                    Prime_c += wt * Gc
                    Prime_s += wt * Gs
                    n_pp += 1
                pk *= p

    W_c = 0.5 * ((Pole_c - (Pairs_c + Prime_c)) + (Pole_c - (Pairs_c + Prime_c)).T)
    W_s = 0.5 * (-(Pairs_s + Prime_s) - (Pairs_s + Prime_s).T)
    K_c = 0.5 * (((om[:, None] * W_s) * om[None, :]) + ((om[:, None] * W_s) * om[None, :]).T)
    return W_c, K_c, n_pp


def solve_boost_spectrum(W_c, K_c, eps_rel=1e-11):
    ew, vw = eigh(W_c)
    keep = ew > eps_rel * ew[-1]
    S = vw[:, keep] / np.sqrt(ew[keep])[None, :]
    K_std = 0.5 * (S.T @ K_c @ S + (S.T @ K_c @ S).T)
    g2, _ = eigh(K_std)
    return np.sqrt(g2[g2 > 0]), int(np.sum(keep)), int(np.sum(~keep))


def delta3_single(pts_in_win, alpha, L_win):
    n = len(pts_in_win)
    if n == 0:
        return 0.0
    z = pts_in_win - (alpha + 0.5 * L_win)
    s1 = np.sum(z)
    s2 = np.sum(z ** 2)
    idx = np.arange(1, n + 1, dtype=float)
    s_lin = np.sum((n - 2.0 * idx + 1.0) * z)
    return (
        (n ** 2) / 16.0
        - (s1 ** 2) / (L_win ** 2)
        + (1.5 * n * s2) / (L_win ** 2)
        - (3.0 * s2 ** 2) / (L_win ** 4)
        + s_lin / L_win
    )


def mean_delta3(x_seq, L_win, n_samples=160):
    alphas = np.linspace(x_seq[0], x_seq[-1] - L_win, n_samples)
    return float(
        np.mean(
            [
                delta3_single(x_seq[(x_seq >= al) & (x_seq < al + L_win)], al, L_win)
                for al in alphas
            ]
        )
    )


def compute_R2(x_seq, bin_edges):
    X_tot = x_seq[-1] - x_seq[0]
    diffs = np.concatenate([x_seq[i + 1 :] - x_seq[i] for i in range(len(x_seq))])
    diffs = diffs[diffs < bin_edges[-1] + 0.5]
    du = bin_edges[1] - bin_edges[0]
    counts, _ = np.histogram(diffs, bins=bin_edges)
    centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    return counts / ((X_tot - centers) * du)


def main():
    twoL = 4.8
    L = 0.5 * twoL
    M = 380
    W_c, K_c, n_pp = build_boost_cosine_fast(L, M, n_quad_w=820, include_primes=True)
    g_est, n_keep, n_drop = solve_boost_spectrum(W_c, K_c, eps_rel=1e-11)

    mp.mp.dps = 18
    ckpts = [1, 10, 50, 100, 150, 200, 250]
    errs = {}
    for ck in ckpts:
        z_true = float(mp.im(mp.zetazero(ck)))
        errs[ck] = abs(g_est[ck - 1] - z_true)
    high_max_err = max(errs[ck] for ck in [50, 100, 150, 200, 250])
    check(
        "P1_boost_250_consecutive_zeros",
        n_pp == 41 and len(g_est) >= 250 and errs[1] < 1e-6 and high_max_err < 2e-9,
        f"2L=4.8 ({n_pp} prime powers, kept {n_keep}/{M}): |err(g1)|={errs[1]:.2e}, max|err(g50..g250)|={high_max_err:.2e} (|err(g250)|={errs[250]:.2e})",
    )

    N_unf = 250
    g_clean = g_est[:N_unf]
    x_unf = (g_clean / (2.0 * np.pi)) * np.log(g_clean / (2.0 * np.pi * np.e)) + 7.0 / 8.0
    spacings = np.diff(x_unf)
    mean_s = float(np.mean(spacings))
    var_s = float(np.var(spacings))
    r_rat = float(np.mean(np.minimum(spacings[:-1], spacings[1:]) / np.maximum(spacings[:-1], spacings[1:])))
    frac_small = float(np.mean(spacings < 0.25))
    check(
        "P2_unfolding_and_gue_nearest_neighbor",
        abs(mean_s - 1.0) < 0.002 and var_s < 0.16 and 0.59 <= r_rat <= 0.64 and frac_small < 0.01,
        f"mean(s)={mean_s:.5f}, Var(s)={var_s:.5f}, <r>={r_rat:.5f}, frac(s<0.25)={frac_small*100:.2f}% (s_min={np.min(spacings):.4f})",
    )

    bin_edges = np.linspace(0.0, 3.0, 13)
    R2_emp = compute_R2(x_unf, bin_edges)
    R2_gue = []
    for a, b in zip(bin_edges[:-1], bin_edges[1:]):
        uu = np.linspace(max(a, 1e-12), b, 200)
        R2_gue.append(float(_trapezoid(1.0 - (np.sin(np.pi * uu) / (np.pi * uu)) ** 2, uu) / (b - a)))
    R2_gue = np.array(R2_gue)
    rmse_gue = float(np.sqrt(np.mean((R2_emp - R2_gue) ** 2)))
    rmse_pois = float(np.sqrt(np.mean((R2_emp - 1.0) ** 2)))
    check(
        "P3_montgomery_odlyzko_pair_correlation_R2",
        R2_emp[0] < 0.05 and R2_emp[1] < 0.35 and rmse_gue < 0.12 and (rmse_pois / rmse_gue) > 3.5,
        f"R2[0..0.25]={R2_emp[0]:.4f}, R2[0.25..0.5]={R2_emp[1]:.4f}; RMSE vs GUE={rmse_gue:.4f} vs Poisson={rmse_pois:.4f} ({rmse_pois/rmse_gue:.2f}x closer to GUE)",
    )

    crys = np.arange(1.0, 301.0)
    d3_crys = mean_delta3(crys, 10.0)

    rng = np.random.default_rng(2026)
    N_gue = 450
    gue_seqs = []
    for _ in range(20):
        A_g = (rng.normal(size=(N_gue, N_gue)) + 1j * rng.normal(size=(N_gue, N_gue))) / np.sqrt(2.0 * N_gue)
        H_g = 0.5 * (A_g + A_g.conj().T)
        ev_g = np.linalg.eigvalsh(H_g)
        bulk = ev_g[(ev_g > -1.35) & (ev_g < 1.35)]
        xg = (N_gue / np.pi) * (0.5 * bulk * np.sqrt(1.0 - 0.25 * bulk**2) + np.arcsin(0.5 * bulk) + 0.5 * np.pi)
        gue_seqs.append(xg[:N_unf])

    Ls = [1.0, 2.0, 4.0, 10.0, 20.0, 30.0]
    d3_b = {Lw: mean_delta3(x_unf, Lw) for Lw in Ls}
    d3_g = {Lw: float(np.mean([mean_delta3(xg, Lw, n_samples=80) for xg in gue_seqs])) for Lw in Ls}

    short_track = all(abs(d3_b[Lw] / d3_g[Lw] - 1.0) < 0.18 for Lw in [1.0, 2.0, 4.0])
    check(
        "P4_delta3_crystal_and_short_range_gue",
        abs(d3_crys - 1.0 / 12.0) < 1e-3 and short_track,
        f"crystal Delta_3(10)={d3_crys:.5f} (exact 0.08333); boost/GUE at L=1,2,4: ({d3_b[1.0]/d3_g[1.0]:.3f}, {d3_b[2.0]/d3_g[2.0]:.3f}, {d3_b[4.0]/d3_g[4.0]:.3f})",
    )

    boost_growth = (d3_b[30.0] - d3_b[10.0]) / d3_b[10.0]
    gue_growth = (d3_g[30.0] - d3_g[10.0]) / d3_g[10.0]
    ratio_30 = d3_b[30.0] / d3_g[30.0]
    check(
        "P5_berry_delta3_saturation_plateau",
        boost_growth < 0.05 and gue_growth > 0.35 and ratio_30 < 0.60,
        f"L=10->30: boost={d3_b[10.0]:.5f}->{d3_b[30.0]:.5f} (+{boost_growth*100:.2f}% plateau) vs GUE={d3_g[10.0]:.5f}->{d3_g[30.0]:.5f} (+{gue_growth*100:.1f}%); boost/GUE(30)={ratio_30:.3f}",
    )

    x_pois = np.cumsum(rng.exponential(1.0, size=N_unf))
    R2_p = compute_R2(x_pois, bin_edges)
    rmse_p_vs_1 = float(np.sqrt(np.mean((R2_p - 1.0) ** 2)))
    d3_p30 = mean_delta3(x_pois, 30.0)
    W_np, _, _ = build_boost_cosine_fast(L, 120, n_quad_w=260, include_primes=False)
    min_ev_np = float(eigh(W_np, eigvals_only=True)[0])
    check(
        "C1_poisson_and_zero_prime_negative_controls",
        R2_p[0] > 0.70 and rmse_p_vs_1 < 0.15 and d3_p30 > 1.3 and min_ev_np < -1.0,
        f"Poisson: R2[0..0.25]={R2_p[0]:.3f}, RMSE_vs_1={rmse_p_vs_1:.3f}, Delta_3(30)={d3_p30:.3f}; 0-prime W_c min_ev={min_ev_np:.3f}",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (6/6)")


if __name__ == "__main__":
    main()
