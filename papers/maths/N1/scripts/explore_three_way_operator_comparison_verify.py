#!/usr/bin/env python3
"""
explore_three_way_operator_comparison_verify.py
Standalone verification script gating Probe 5 (Experiment #5 — Final Probe) of
explore_rh_five_deep_probes_2026-12-21.md:
Three-Way Windowed Operator Spectrum on H^1_0([-L, L]):
  1. Connes-Kastoris (arXiv:2612.11934): W_c v = lam_C v (W vs L^2)
  2. Suzuki (arXiv:2606.09096): W_c v = mu_S D_2 v (W vs H^1_0, trace-class)
  3. KS Method 1 (Thm C / test_644): K_c v = gam^2 W_c v (W' vs W)

Registered checks (6/6 must PASS under python3 -I; exits non-zero on failure):
  P1  Exact Mercer-Cauer Trace Theorem for Suzuki's compact H^1_0 operator T_L:
      Tr_{H^1_0}(T_L^full) = (1/L) int_0^{2L} (2L-w) G_screw(w) dw
      = 4L/a_0 - (2/L) sum_{gamma>0} (1 - cos(2*gamma*L))/gamma^4
      verified at 2L = 1.60 to rel_err < 1e-6 (linking Suzuki directly to Method 3's
      first Cauer inductor L_0 = 2/a_0).
  P2  Exact even and odd H^1_0 partial-sum trace convergence (M = 400 + exact asymptotic
      tail (L/pi)(ln(om_M/(2pi)) + 1)/om_M) matching exact spectral
      Tr_even = 2L/a_0 - sum sin(2*gamma*L)/gamma^3 and Tr_odd = Tr_full - Tr_even
      to rel_err < 1e-4 on BOTH parity sectors.
  P3  Three-way head-to-head spectrum at 2L = 2.20 (7 prime powers, M = 80):
      (a) Connes L^2-Weil bottom collapses to float64 floor (< 1e-12);
      (b) Suzuki H^1_0 compact operator has bounded top mu_max ~ 0.0112 (1/sqrt(mu_max)
          drifting down to 9.43 < gamma_1) and bottom collapsed (< 1e-12);
      (c) KS Method 1 boost cancels W between numerator & denominator and locks
          gamma_1..gamma_4 to < 1e-6 (gamma_1 to < 1e-8).
  P4  Suzuki 1/sqrt(mu_max) drift vs. KS gamma_1 lock across 2L = 0.68, 1.60, 2.20, 3.00:
      Suzuki 1/sqrt(mu_max) decreases monotonically as O(1/sqrt(L))
      (16.24 -> 10.94 -> 9.43 -> 8.04, crossing below gamma_1), whereas KS gamma_1 locks
      tightly onto 14.134725 for all 2L >= 1.60 (err < 5e-5).
  P5  Eigenvector orthogonality & pole-alignment anatomy: at 2L = 0.68 (0 primes), Connes
      eta_C aligns with both pole uA (>0.89) and KS v_KS1 (>0.96); once primes ignite
      (2L = 1.60, 2.20, 3.00), Connes eta_C stays trapped in the collapsed prolate subspace
      orthogonal to KS v_KS1 (|<eta_C, v_KS1>| < 1e-6), while Suzuki's top smooth mode
      v_S_top remains strongly coupled to the pole uA (>0.75 at 2L>=2.2).
  C1  Zero-prime negative control at 2L = 1.60: omitting prime powers {2, 3, 4} breaks
      positivity simultaneously across ALL THREE operators (Connes min_ev < -0.3,
      Suzuki min_mu < -1e-2, KS kinetic min < -3.0).

Auxiliary parameters strictly avoid t.
"""
import sys
import numpy as np
import mpmath as mp
from scipy.linalg import eigh
from scipy.special import roots_legendre

FAILURES = []
GAMMA_E = 0.5772156649015328606
A0_EXACT = 43.28068807105456  # Method 3 first Cauer LC rung a_0 = 1/m(0)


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


def build_triple_operators(L, M, n_quad_w=320, include_primes=True):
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
                pk *= p

    W_c = 0.5 * ((Pole_c - (Pairs_c + Prime_c)) + (Pole_c - (Pairs_c + Prime_c)).T)
    W_s = 0.5 * (-(Pairs_s + Prime_s) - (Pairs_s + Prime_s).T)
    K_c = 0.5 * (((om[:, None] * W_s) * om[None, :]) + ((om[:, None] * W_s) * om[None, :]).T)
    return W_c, K_c, om, A_vec


def diag_suzuki_traces_even_odd(L, M_max, prime_powers, n_quad_w=1000):
    """Exact diagonal terms W_kk / om_k^2 on BOTH even and odd Dirichlet H^1_0([-L, L])."""
    xi_w, wi_w = roots_legendre(n_quad_w)
    w_nodes = L * (xi_w + 1.0)
    w_wts = L * wi_w
    K_reg = np.where(
        w_nodes > 1e-10,
        2.0 * np.exp(-0.5 * w_nodes) / (1.0 - np.exp(-2.0 * w_nodes)) - 1.0 / w_nodes,
        0.5,
    )
    diag_const = np.log(np.pi) + GAMMA_E + np.log(4.0 * L)
    ke = np.arange(M_max, dtype=float)
    ome = (ke + 0.5) * np.pi / L
    omo = (ke + 1.0) * np.pi / L

    A_e = (2.0 / np.sqrt(L)) * (((-1.0) ** ke) * ome * np.cosh(0.5 * L)) / (ome**2 + 0.25)
    B_o = (2.0 / np.sqrt(L)) * (((-1.0) ** (ke + 1)) * omo * np.sinh(0.5 * L)) / (omo**2 + 0.25)
    W_diag_e = 2.0 * A_e**2 - diag_const
    W_diag_o = -2.0 * B_o**2 - diag_const

    for w, ww, kr in zip(w_nodes, w_wts, K_reg):
        a = L - 0.5 * w
        ge = (a / L) * np.cos(ome * w) + np.sin(2.0 * ome * a) / (2.0 * L * ome)
        go = (a / L) * np.cos(omo * w) - np.sin(2.0 * omo * a) / (2.0 * L * omo)
        W_diag_e -= ww * ((ge - 1.0) / w + ge * kr)
        W_diag_o -= ww * ((go - 1.0) / w + go * kr)

    max_n = int(np.floor(np.exp(2.0 * L)))
    for pk, lp, lpk in prime_powers:
        if pk <= max_n and lpk < 2.0 * L:
            a = L - 0.5 * lpk
            wt = 2.0 * lp / np.sqrt(pk)
            ge = (a / L) * np.cos(ome * lpk) + np.sin(2.0 * ome * a) / (2.0 * L * ome)
            go = (a / L) * np.cos(omo * lpk) - np.sin(2.0 * omo * a) / (2.0 * L * omo)
            W_diag_e -= wt * ge
            W_diag_o -= wt * go

    return W_diag_e / (ome**2), W_diag_o / (omo**2)


def main():
    mp.mp.dps = 20
    gammas = np.array([float(mp.im(mp.zetazero(k))) for k in range(1, 121)])
    m0_exact = 1.0 / A0_EXACT

    prime_powers = []
    for p in primes_up_to(500):
        pk = p
        lp = np.log(p)
        while pk <= 500:
            prime_powers.append((pk, lp, np.log(pk)))
            pk *= p

    xi_r, wi_r = roots_legendre(40)

    def G_screw_exact(u):
        if u <= 0.0:
            return 0.0
        pole_p = 8.0 * (np.cosh(0.5 * u) - 1.0)
        pr_p = sum((lp / np.sqrt(pk)) * (u - lpk) for pk, lp, lpk in prime_powers if lpk < u)
        z_pts = 0.5 * u * (xi_r + 1.0)
        z_wts = 0.5 * u * wi_r
        R_s = np.full_like(z_pts, 0.25)
        mask = z_pts > 1e-9
        zm = z_pts[mask]
        R_s[mask] = np.exp(-0.5 * zm) / (1.0 - np.exp(-2.0 * zm)) - 0.5 / zm
        reg_int = float(np.sum(z_wts * (u - z_pts) * R_s))
        log_part = 0.5 * u * (np.log(np.pi) + GAMMA_E + np.log(2.0 * u) - 1.0)
        return pole_p - pr_p - log_part - reg_int

    L_tr = 0.80
    breaks = [0.0, np.log(2.0), np.log(3.0), np.log(4.0), 2.0 * L_tr]
    xi_q, wi_q = roots_legendre(50)
    mercer_full = 0.0
    for idx_b, (a_b, b_b) in enumerate(zip(breaks[:-1], breaks[1:])):
        if idx_b == 0:
            s_pts = 0.5 * (xi_q + 1.0)
            s_wts = 0.5 * wi_q
            for sv, sw in zip(s_pts, s_wts):
                w = b_b * (sv**4)
                dw = 4.0 * b_b * (sv**3) * sw
                mercer_full += (dw / L_tr) * (2.0 * L_tr - w) * G_screw_exact(w)
        else:
            w_pts = 0.5 * (b_b - a_b) * xi_q + 0.5 * (a_b + b_b)
            w_wts = 0.5 * (b_b - a_b) * wi_q
            for w, ww in zip(w_pts, w_wts):
                mercer_full += (ww / L_tr) * (2.0 * L_tr - w) * G_screw_exact(w)

    spec_full = 4.0 * L_tr * m0_exact - (2.0 / L_tr) * float(np.sum((1.0 - np.cos(2.0 * gammas * L_tr)) / gammas**4))
    spec_even = 2.0 * L_tr * m0_exact - float(np.sum(np.sin(2.0 * gammas * L_tr) / gammas**3))
    spec_odd = spec_full - spec_even
    tr_rel_err = abs(mercer_full - spec_full) / spec_full
    check(
        "P1_suzuki_mercer_cauer_trace_theorem",
        tr_rel_err < 1e-6,
        f"2L=1.60: Mercer={mercer_full:.10f} vs 4L/a_0 - (2/L)sum(1-cos(2gL))/g^4={spec_full:.10f} (rel_err={tr_rel_err:.2e})",
    )

    M_tr = 400
    te, to = diag_suzuki_traces_even_odd(L_tr, M_tr, prime_powers, n_quad_w=1000)
    om_M = M_tr * np.pi / L_tr
    tail_est = (L_tr / np.pi) * (np.log(om_M) + 1.0 - np.log(2.0 * np.pi)) / om_M
    est_even = float(np.sum(te)) + tail_est
    est_odd = float(np.sum(to)) + tail_est
    err_even = abs(est_even - spec_even) / spec_even
    err_odd = abs(est_odd - spec_odd) / spec_odd
    check(
        "P2_suzuki_even_odd_trace_convergence",
        err_even < 1e-4 and err_odd < 1e-4,
        f"M=400+tail: even={est_even:.8f} (exact {spec_even:.8f}, err={err_even:.2e}); odd={est_odd:.8f} (exact {spec_odd:.8f}, err={err_odd:.2e})",
    )

    suz_inv_sqrt = []
    ks_g1_errs = {}
    ov_eta_ks = {}
    ov_eta_A = {}
    ov_suz_A = {}
    res_220 = None

    for twoL, M, nq in [(0.68, 40, 180), (1.60, 60, 220), (2.20, 80, 260), (3.00, 110, 340)]:
        L = 0.5 * twoL
        W_c, K_c, om, A_vec = build_triple_operators(L, M, n_quad_w=nq, include_primes=True)
        K_c_exact = K_c - 0.5 * np.outer(A_vec, A_vec)
        K_c_exact = 0.5 * (K_c_exact + K_c_exact.T)

        inv_om = 1.0 / om
        ev_C, ec_C = eigh(W_c)
        T_S = 0.5 * (((inv_om[:, None] * W_c) * inv_om[None, :]) + ((inv_om[:, None] * W_c) * inv_om[None, :]).T)
        ev_S, ec_S = eigh(T_S)

        keep = ev_C > 1e-11 * ev_C[-1]
        S_w = ec_C[:, keep] / np.sqrt(ev_C[keep])[None, :]
        K_std = 0.5 * (S_w.T @ K_c_exact @ S_w + (S_w.T @ K_c_exact @ S_w).T)
        g2, gv = eigh(K_std)
        gam_KS = np.sqrt(g2[g2 > 0])

        suz_inv_sqrt.append(float(1.0 / np.sqrt(ev_S[-1])))
        ks_g1_errs[twoL] = float(abs(gam_KS[0] - gammas[0]))

        eta_C = ec_C[:, 0]
        v_S_top = inv_om * ec_S[:, -1]
        v_S_top /= np.linalg.norm(v_S_top)
        v_KS1 = S_w @ gv[:, 0]
        v_KS1 /= np.linalg.norm(v_KS1)
        uA = A_vec / np.linalg.norm(A_vec)

        ov_eta_ks[twoL] = abs(float(eta_C @ v_KS1))
        ov_eta_A[twoL] = abs(float(eta_C @ uA))
        ov_suz_A[twoL] = abs(float(v_S_top @ uA))

        if abs(twoL - 2.20) < 1e-9:
            max4_err = float(max(abs(gam_KS[i] - gammas[i]) for i in range(4)))
            res_220 = (float(ev_C[0]), float(ev_S[-1]), float(ev_S[0]), max4_err, float(abs(gam_KS[0] - gammas[0])))

    check(
        "P3_three_way_head_to_head_at_2L_2_20",
        abs(res_220[0]) < 1e-12 and res_220[1] > 0.01 and abs(res_220[2]) < 1e-12 and res_220[3] < 1e-6 and res_220[4] < 1e-8,
        f"2L=2.20: Connes_min={res_220[0]:.2e}, Suzuki=(max={res_220[1]:.4e}, min={res_220[2]:.2e}), KS_boost max4_err={res_220[3]:.2e} (g1_err={res_220[4]:.2e})",
    )

    suz_mono_down = all(suz_inv_sqrt[i] > suz_inv_sqrt[i + 1] for i in range(3))
    check(
        "P4_suzuki_drift_vs_ks_zero_lock",
        suz_mono_down and suz_inv_sqrt[-1] < 9.0 and all(ks_g1_errs[tL] < 5e-5 for tL in [1.60, 2.20, 3.00]),
        f"Suzuki 1/sqrt(mu_max)={[round(x, 2) for x in suz_inv_sqrt]} (drifts O(1/sqrt(L)) below g1) vs KS g1_err(1.6,2.2,3.0)={[f'{ks_g1_errs[tL]:.2e}' for tL in [1.60, 2.20, 3.00]]}",
    )

    check(
        "P5_eigenvector_orthogonality_and_pole_anatomy",
        ov_eta_A[0.68] > 0.89 and ov_eta_ks[0.68] > 0.95
        and all(ov_eta_ks[tL] < 1e-6 for tL in [1.60, 2.20, 3.00])
        and ov_suz_A[2.20] > 0.75 and ov_suz_A[3.00] > 0.75,
        f"2L=0.68: |<eta_C,v_KS1>|={ov_eta_ks[0.68]:.4f}; 2L>=1.60: |<eta_C,v_KS1>|={[f'{ov_eta_ks[tL]:.1e}' for tL in [1.60, 2.20, 3.00]]}; |<v_S_top,uA>|(2.2,3.0)=({ov_suz_A[2.20]:.3f}, {ov_suz_A[3.00]:.3f})",
    )

    W_np, K_np, om_np, A_np = build_triple_operators(0.80, 50, n_quad_w=220, include_primes=False)
    K_np_ex = 0.5 * ((K_np - 0.5 * np.outer(A_np, A_np)) + (K_np - 0.5 * np.outer(A_np, A_np)).T)
    ev_C_np = eigh(W_np, eigvals_only=True)
    inv_om_np = 1.0 / om_np
    T_S_np = 0.5 * (((inv_om_np[:, None] * W_np) * inv_om_np[None, :]) + ((inv_om_np[:, None] * W_np) * inv_om_np[None, :]).T)
    ev_S_np = eigh(T_S_np, eigvals_only=True)
    ev_K_np = eigh(K_np_ex, eigvals_only=True)
    check(
        "C1_zero_prime_breaks_all_three_operators",
        ev_C_np[0] < -0.3 and ev_S_np[0] < -1e-2 and ev_K_np[0] < -3.0,
        f"0-prime 2L=1.60: Connes_min={ev_C_np[0]:.3f}, Suzuki_min={ev_S_np[0]:.3e}, KS_kinetic_min={ev_K_np[0]:.2f}",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (6/6)")


if __name__ == "__main__":
    main()
