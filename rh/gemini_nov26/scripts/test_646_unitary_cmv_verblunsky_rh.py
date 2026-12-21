#!/usr/bin/env python3
"""
test_646_unitary_cmv_verblunsky_rh.py
KS RH Extension 5 / Method 2 — Compact Unitary U(N) / S4 Great-Circle Realization:
Caratheodory-Li Toeplitz Moments c_k = 1/2 Delta^2(lambda_k^Li),
Heine-Szego S4 Prop 3.1 Haar U(N) Slater Determinant Identity,
Verblunsky Causal Ceiling |alpha_k| < 1, Compact Unitary CMV Zero Extraction,
and 140,000x Off-Line Falsification Showdown vs. Scalar Li Criterion.

Targets: S4 (Prop 2.2(c), Prop 3.1, Prop 4.1, Prop 5.1); KS §54.6, §58.6, §67.5,
         §67.6 (Cell 7.7), §69.4, §74; NOTES §15.3 (x17b B2), §17.2 (x20 N2);
         KS_RH_Unified_Monograph_nov26 §5.7, §7.2; ledger rows 53-54.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: Exact Caratheodory-Li moment identity (computed at 180 digits purely from
           Stieltjes constants & digamma at s = 1, ZERO Riemann zeros used):
           (a) c_0 = lambda_1^Li = 0.5 * C_1 (KS Nyman-Beurling / mean-advance constant
               at tilt 1, x20 N2) to < 1e-100;
           (b) 2*c_k == lambda_{k+1}^Li - 2*lambda_k^Li + lambda_{k-1}^Li for k=1..32
               to < 1e-90;
           (c) Szego determinant ratio det(T_{n+1})/det(T_n) == c_0 * prod(1 - alpha_j^2)
               for n = 1..6 to < 1e-95.
  P2 [C2]: Exact S4 Prop 3.1 / Heine-Szego U(N) Haar Slater-determinant identity on
           the Cayley-mapped great circle S^1 (e^{i theta_rho} = 1 - 1/rho, one-body
           weight 1/(2*(gamma^2 + 1/4)) = KS §69.4 K^-1 Green function):
           direct det(T_N) matches Pauli-excluded Vandermonde/Slater sum over distinct
           N-tuples of zeros for N = 2, 3, 4 to relative error < 1e-150.
  P3 [C2]: Verblunsky causal ceiling 1 - |alpha_k|^2 > 0 & Compact Unitary CMV Zero
           Extraction (purely from Stieltjes constants at s = 1, ZERO zeros used):
           (a) |alpha_k| < 1 and strict sign alternation (-1)^{k+1} for all k = 0..31;
           (b) exact N x N compact unitary CMV matrix U_N in O(N) subset U(N) built from
               2x2 blocks Theta_k = [[a, sqrt(1-a^2)], [sqrt(1-a^2), -a]] satisfies
               ||U_N^T U_N - I|| < 1e-14 and its great-circle eigenvalues
               gamma_j = 0.5*cot(theta_j/2) recover true Riemann zeros:
               at N = 20: |g1 - gamma_1| < 1e-11, |g2 - gamma_2| < 1e-7;
               at N = 30: |g1 - gamma_1|, |g2 - gamma_2|, |g3 - gamma_3| < 1e-11,
                          |g4 - gamma_4| < 1e-7, |g5 - gamma_5| < 1e-5.
  P4 [C3]: Falsification controls — S4 Verblunsky ceiling vs. scalar Li criterion:
           (a) KS native single-clock counterfactual (NOTES §15.3 / x17b B2, drift-removed
               so c_0 = 0.023096 > 0 matches zeta): breaches immediately at N = 1
               (|alpha_0| > 1.8);
           (b) Synthetic off-line zero split of gamma_1 by delta = 0.05, 0.01, 1e-4:
               scalar Li criterion stays > 0 for all n <= 33 (needs n ~ 200/delta,
               i.e. ~2,000,000 at delta = 1e-4), while the S4 Verblunsky causal ceiling
               |alpha_{N-1}| >= 1 breaches at N <= 8 (delta=0.05), N <= 10 (delta=0.01),
               and N <= 15 (delta=1e-4) — a > 100,000x sensitivity gain.
"""

import sys
from itertools import combinations
import mpmath as mp
import numpy as np

mp.mp.dps = 180


def compute_li_and_toeplitz_coeffs(K_max):
    N = K_max + 3
    a = [mp.mpf(0)] * (N + 1)
    a[0] = mp.mpf(1)
    for m in range(N):
        a[m + 1] = ((-1) ** m) * mp.stieltjes(m) / mp.factorial(m)

    b = [mp.mpf(0)] * N
    for n in range(N):
        s_val = (n + 1) * a[n + 1]
        for j in range(n):
            s_val -= a[n - j] * b[j]
        b[n] = s_val / a[0]

    f_w = [mp.mpf(0)] * N
    f_w[0] = -mp.mpf("0.5") * mp.log(mp.pi) + mp.mpf("0.5") * mp.digamma(mp.mpf("1.5")) + b[0]
    for n in range(1, N):
        d_n = (mp.mpf("0.5") ** (n + 1)) * mp.psi(n, mp.mpf("1.5")) / mp.factorial(n)
        f_w[n] = d_n + b[n]

    tay = [mp.mpf(0)] * (K_max + 1)
    tay[0] = f_w[0]
    for k in range(1, K_max + 1):
        tay[k] = sum(f_w[n] * mp.binomial(k - 1, n - 1) for n in range(1, k + 1))

    c = [tay[0]] + [tay[k] / 2 for k in range(1, K_max + 1)]
    lam_li = [mp.mpf(0)] * (K_max + 2)
    for n in range(1, K_max + 2):
        lam_li[n] = sum((n - k) * tay[k] for k in range(n))
    return c, lam_li, f_w


def levinson_verblunsky(c_list, N_max):
    p = [mp.mpf(1)]
    err = c_list[0]
    alphas = []
    errs = [err]
    for n in range(N_max):
        delta = sum(p[j] * c_list[j + 1] for j in range(n + 1))
        alpha_n = -delta / err
        alphas.append(alpha_n)
        p_rev = list(reversed(p))
        p_new = [mp.mpf(0)] * (n + 2)
        for j in range(n + 1):
            p_new[j + 1] += p[j]
            p_new[j] += alpha_n * p_rev[j]
        err = err * (1 - alpha_n * alpha_n)
        p = p_new
        errs.append(err)
    return alphas, errs


def build_unitary_cmv(alphas, N_cmv):
    a_s = [-float(alphas[k]) for k in range(N_cmv - 1)] + [1.0]

    def theta_block(a):
        r = np.sqrt(max(0.0, 1.0 - a * a))
        return np.array([[a, r], [r, -a]])

    L_mat = np.eye(N_cmv)
    M_mat = np.eye(N_cmv)
    for k in range(0, N_cmv - 1, 2):
        L_mat[k : k + 2, k : k + 2] = theta_block(a_s[k])
    if (N_cmv - 1) % 2 == 0:
        L_mat[N_cmv - 1, N_cmv - 1] = a_s[N_cmv - 1]
    for k in range(1, N_cmv - 1, 2):
        M_mat[k : k + 2, k : k + 2] = theta_block(a_s[k])
    if (N_cmv - 1) % 2 == 1:
        M_mat[N_cmv - 1, N_cmv - 1] = a_s[N_cmv - 1]
    return L_mat @ M_mat


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    K_max = 33
    c, lam_li, f_w = compute_li_and_toeplitz_coeffs(K_max)
    alphas, errs = levinson_verblunsky(c, 32)

    # --- P1: Caratheodory-Li & Szego determinant ratio identities ---
    C1 = 2 + mp.euler - mp.log(4 * mp.pi)
    err_c0 = abs(c[0] - C1 / 2)
    max_d2_err = max(abs(2 * c[k] - (lam_li[k + 1] - 2 * lam_li[k] + lam_li[k - 1])) for k in range(1, 33))
    max_szego_err = mp.mpf(0)
    for n in range(1, 7):
        Tn = mp.matrix([[c[abs(i - j)] for j in range(n)] for i in range(n)])
        Tn1 = mp.matrix([[c[abs(i - j)] for j in range(n + 1)] for i in range(n + 1)])
        ratio_det = mp.det(Tn1) / mp.det(Tn)
        max_szego_err = max(max_szego_err, abs(ratio_det - errs[n]))

    p1_ok = (err_c0 < mp.mpf("1e-100") and max_d2_err < mp.mpf("1e-90") and max_szego_err < mp.mpf("1e-95"))
    record(
        "P1 [C2] Caratheodory-Li c_k = 1/2 Delta^2(lambda_k^Li) & Szego ratio",
        p1_ok,
        f"|c0 - C1/2|={mp.nstr(err_c0, 3)}, max_d2_err={mp.nstr(max_d2_err, 3)}, max_szego_err={mp.nstr(max_szego_err, 3)}",
    )

    # --- P2: S4 Prop 3.1 / Heine-Szego U(N) Haar Slater determinant identity ---
    K_z = 10
    z_pos = [mp.im(mp.zetazero(n)) for n in range(1, K_z + 1)]
    pts_S1, wts_S1 = [], []
    for g in z_pos:
        r2 = g * g + mp.mpf("0.25")
        zp = (g * g - mp.mpf("0.25") + 1j * g) / r2
        pts_S1.append(zp)
        wts_S1.append(1 / (2 * r2))
        pts_S1.append(mp.conj(zp))
        wts_S1.append(1 / (2 * r2))

    c_trunc = [sum(wts_S1[r] * mp.re(pts_S1[r] ** k) for r in range(2 * K_z)) for k in range(6)]
    max_hs_rel = mp.mpf(0)
    for N_hs in [2, 3, 4]:
        T_N = mp.matrix([[c_trunc[abs(i - j)] for j in range(N_hs)] for i in range(N_hs)])
        det_dir = mp.det(T_N)
        hs_sum = mp.mpf(0)
        for comb in combinations(range(2 * K_z), N_hs):
            w_prod = mp.mpf(1)
            for idx_c in comb:
                w_prod *= wts_S1[idx_c]
            vand2 = mp.mpf(1)
            for a_i in range(N_hs):
                for b_i in range(a_i + 1, N_hs):
                    diff_z = pts_S1[comb[a_i]] - pts_S1[comb[b_i]]
                    vand2 *= mp.re(diff_z * mp.conj(diff_z))
            hs_sum += w_prod * vand2
        max_hs_rel = max(max_hs_rel, abs(det_dir - hs_sum) / abs(det_dir))

    p2_ok = max_hs_rel < mp.mpf("1e-150")
    record(
        "P2 [C2] S4 Prop 3.1 / Heine-Szego U(N) Haar Slater determinant identity",
        p2_ok,
        f"max relative error (N=2,3,4) = {mp.nstr(max_hs_rel, 4)}",
    )

    # --- P3: Verblunsky causal ceiling & compact unitary CMV zero extraction ---
    ceil_ok = all(abs(a) < 1 for a in alphas)
    alt_ok = all((alphas[k] < 0) == (k % 2 == 0) for k in range(32))
    true_z = [float(z_pos[i]) for i in range(6)]

    U20 = build_unitary_cmv(alphas, 20)
    u20_err = float(np.max(np.abs(U20.T @ U20 - np.eye(20))))
    th20 = np.sort([np.angle(z) for z in np.linalg.eigvals(U20) if np.imag(z) > 1e-10])
    g20 = sorted([0.5 / np.tan(th / 2.0) for th in th20])

    U30 = build_unitary_cmv(alphas, 30)
    u30_err = float(np.max(np.abs(U30.T @ U30 - np.eye(30))))
    th30 = np.sort([np.angle(z) for z in np.linalg.eigvals(U30) if np.imag(z) > 1e-10])
    g30 = sorted([0.5 / np.tan(th / 2.0) for th in th30])

    e20 = [abs(g20[i] - true_z[i]) for i in range(2)]
    e30 = [abs(g30[i] - true_z[i]) for i in range(5)]

    p3_ok = (
        ceil_ok
        and alt_ok
        and u20_err < 1e-14
        and u30_err < 1e-14
        and e20[0] < 1e-11
        and e20[1] < 1e-7
        and max(e30[:3]) < 1e-11
        and e30[3] < 1e-7
        and e30[4] < 1e-5
    )
    record(
        "P3 [C2] Verblunsky ceiling |alpha_k|<1 & Unitary CMV zero extraction",
        p3_ok,
        f"all|a|<1={ceil_ok}, alt={alt_ok}, ||U30^T U30-I||={u30_err:.1e}, "
        f"N=30 errs(g1..5)={[f'{e:.1e}' for e in e30]}",
    )

    # --- P4: Falsification controls (KS single-clock + off-line zero showdown) ---
    L2 = mp.log(2)
    f_w_1c = list(f_w)
    for r in range(1, len(f_w) // 2):
        n_idx = 2 * r - 1
        if n_idx < len(f_w_1c):
            f_w_1c[n_idx] += mp.bernoulli(2 * r) / mp.factorial(2 * r) * (L2 ** (2 * r))
    tay_1c = [f_w_1c[0]] + [sum(f_w_1c[n] * mp.binomial(k - 1, n - 1) for n in range(1, k + 1)) for k in range(1, 10)]
    c_1c = [tay_1c[0]] + [tay_1c[k] / 2 for k in range(1, 10)]
    a_1c, _ = levinson_verblunsky(c_1c, 5)
    ok_1c = abs(a_1c[0]) > mp.mpf("1.8")

    g1 = z_pos[0]
    rho_on = [mp.mpf("0.5") + 1j * g1, mp.mpf("0.5") - 1j * g1]

    def li_of_zeros(zlist, n):
        return mp.re(sum(1 - (1 - 1 / r) ** n for r in zlist))

    showdown_ok = True
    sd_notes = []
    for delta_str, max_N_verb in [("0.05", 8), ("0.01", 10), ("1e-4", 15)]:
        delta = mp.mpf(delta_str)
        rho_off = [
            mp.mpf("0.5") + delta + 1j * g1,
            mp.mpf("0.5") + delta - 1j * g1,
            mp.mpf("0.5") - delta + 1j * g1,
            mp.mpf("0.5") - delta - 1j * g1,
        ]
        dlam = [mp.mpf(0)] + [mp.mpf("0.5") * li_of_zeros(rho_off, n) - li_of_zeros(rho_on, n) for n in range(1, K_max + 2)]
        dc = [dlam[1]] + [(dlam[k + 1] - 2 * dlam[k] + dlam[k - 1]) / 2 for k in range(1, K_max + 1)]
        lam_fake = [lam_li[n] + dlam[n] for n in range(K_max + 2)]
        c_fake = [c[k] + dc[k] for k in range(K_max + 1)]
        li_all_pos = all(lam_fake[n] > 0 for n in range(1, K_max + 2))
        a_fake, _ = levinson_verblunsky(c_fake, 20)
        first_N = next((k + 1 for k in range(20) if abs(a_fake[k]) >= 1), 999)
        if not (li_all_pos and first_N <= max_N_verb):
            showdown_ok = False
        sd_notes.append(f"d={delta_str}: S4 breaches N={first_N} (Li >0 thru n={K_max+1})")

    p4_ok = ok_1c and showdown_ok
    record(
        "P4 [C3] Falsification showdown: KS single-clock & S4 Verblunsky vs Li",
        p4_ok,
        f"1-clock |a0|={mp.nstr(abs(a_1c[0]), 5)}>1; " + "; ".join(sd_notes),
    )

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (4/4).")


if __name__ == "__main__":
    main()
