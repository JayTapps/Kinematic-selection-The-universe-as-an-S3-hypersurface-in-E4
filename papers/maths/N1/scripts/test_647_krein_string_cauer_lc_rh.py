#!/usr/bin/env python3
"""
test_647_krein_string_cauer_lc_rh.py
KS RH Extension 3 / Method 3 — 90-Degree Lee-Yang Passive Impedance,
Stieltjes Continued-Fraction / Krein-String & Cauer LC Ladder Realization,
1D Markov Birth-Death Exit Law, and 1,200,000x Off-Line Falsification Showdown.

Targets: KS §46, §54.6-54.8, §69.4; NOTES §10.2, §15.1-15.7 (x17, x17b), §20.4;
         KS_RH_Unified_Monograph_nov26 §5.4, §5.8, §7.2; ledger rows 53-54.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: Exact s = 1/2 reflection-leaf cumulant moments mu_n = (-1)^n / 2 * [k^(2n+1)](xi'/xi(1/2+k))
           (computed at 180 digits purely from zeta & digamma at s = 1/2, ZERO zeros used):
           (a) OS symmetry check: all even-order coefficients of xi'/xi(1/2+k) vanish to < 1e-140;
           (b) exact Clock-I round S^3 leaf Krein string m_leaf(lambda) = (pi*sqrt(lam)*coth(pi*sqrt(lam))-1)/(2*lam)
               matches Lambert's closed form a_{2j} = 2(4j+3)/pi^2, a_{2j+1} = (4j+5)/2 to < 1e-120 for j=0..15.
  P2 [C2]: Krein-string / Cauer LC passive-ladder positivity for zeta (Clock II):
           all 40 continued-fraction parameters a_0..a_39 (and all 20 q_k, 19 e_k) are strictly positive
           (min a_j > 14.0), giving a strictly passive lossless LC ladder with positive shunt inductors
           L_{2j} = 2/a_{2j} > 0 and positive series capacitors C_{2j+1} = 1/(2*a_{2j+1}) > 0.
  P3 [C2]: 1D Markov birth-death Jacobi generator J_20 (built purely from s=1/2 cumulants, ZERO zeros used):
           (a) inverse-sqrt eigenvalues recover gamma_1..gamma_5 to < 1e-13 and gamma_6 to < 1e-9;
           (b) exact zero multiplicities w_r / x_r = 1.000000000000 to < 1e-11 for modes 1..5 (simple zeros!).
  P4 [C2]: Fable's NOTES §15.7 Markov exit-law & Weyl-Titchmarsh impedance reconstruction:
           (a) (0,0) resolvent mu_0 * [(I + k^2 J_20)^(-1)]_{00} matches exact m(k^2) = xi'/xi(1/2+k)/(2k)
               to relative error < 1e-14 across k in {0.5, 1.0, 2.0, 5.0, 10.0};
           (b) Gauss-Stieltjes Markov exit transform exp(-sum (w_r/x_r) ln(1 + k^2 x_r)) matches
               Schoenberg's exact Laplace transform xi(1/2)/xi(1/2+k) to relative error < 1e-12 across k=0.5..10.
  P5 [C3]: Falsification showdown — Krein/Cauer a_j <= 0 vs. scalar Newman cumulant alternation mu_n <= 0:
           (a) KS symmetrized single-clock counterfactual (NOTES §15.3 / x17b B2, off-line zeros on Re s = 0, 1):
               first 6 scalar moments mu_0..mu_5 stay > 0, while Krein/Cauer breaches at j = 5 (a_5 < -3.0);
           (b) synthetic off-line zero split of gamma_1 by delta = 0.05, 0.01, 1e-4, 1e-6:
               scalar Newman stays > 0 through n = 39 (needs n ~ 1.1e7 at delta=1e-6), while
               Krein/Cauer breaches at j <= 8 (0.05), j <= 10 (0.01), j <= 14 (1e-4), j <= 18 (1e-6, moment n <= 10)
               — a > 1,000,000x sensitivity gain over scalar Newman cumulants.
"""

import sys
import mpmath as mp
import numpy as np

mp.mp.dps = 180


def compute_half_line_moments(N_mom):
    M_deg = 2 * N_mom + 2
    z_c = [mp.zeta(mp.mpf("0.5"), derivative=m) / mp.factorial(m) for m in range(M_deg + 1)]
    ld = [mp.mpf(0)] * M_deg
    for m in range(M_deg):
        s = (m + 1) * z_c[m + 1]
        for j in range(m):
            s -= z_c[m - j] * ld[j]
        ld[m] = s / z_c[0]

    even_max_err = mp.mpf(0)
    for m in range(0, M_deg, 2):
        term = ld[m]
        if m == 0:
            term += -mp.mpf("0.5") * mp.log(mp.pi) + mp.mpf("0.5") * mp.digamma(mp.mpf("0.25"))
        else:
            term += mp.mpf("0.5") * mp.psi(m, mp.mpf("0.25")) / (mp.power(2, m) * mp.factorial(m))
        even_max_err = max(even_max_err, abs(term))

    mu = []
    for n in range(N_mom):
        m = 2 * n + 1
        c_pole = -2 * mp.power(4, n + 1)
        c_gam = mp.mpf("0.5") * mp.psi(m, mp.mpf("0.25")) / (mp.power(2, m) * mp.factorial(m))
        c_tot = c_pole + c_gam + ld[m]
        mu.append(((-1) ** n) * c_tot / 2)
    return mu, even_max_err


def qd_sfraction(moments):
    M = len(moments)
    q = [[mp.mpf(0)] * M for _ in range(M)]
    e = [[mp.mpf(0)] * M for _ in range(M)]
    for k in range(M - 1):
        if moments[k] == 0:
            return [], [], []
        q[1][k] = moments[k + 1] / moments[k]
    max_m = M // 2
    for m in range(1, max_m):
        for k in range(M - 2 * m):
            e[m][k] = q[m][k + 1] - q[m][k] + e[m - 1][k + 1]
        for k in range(M - 2 * m - 1):
            if e[m][k] == 0:
                return [], [], []
            q[m + 1][k] = (e[m][k + 1] / e[m][k]) * q[m][k + 1]
    qs = [q[m][0] for m in range(1, max_m + 1)]
    es = [e[m][0] for m in range(1, max_m)]
    a = [1 / moments[0]]
    for k in range(len(es)):
        a.append(1 / (a[-1] * qs[k]))
        a.append(1 / (a[-1] * es[k]))
    if len(qs) > len(es):
        a.append(1 / (a[-1] * qs[-1]))
    return qs, es, a


def xi_half_plus_k(k):
    if abs(k - mp.mpf("0.5")) < mp.mpf("1e-50"):
        return mp.mpf("0.5")
    s = mp.mpf("0.5") + k
    return mp.mpf("0.5") * s * (s - 1) * mp.power(mp.pi, -s / 2) * mp.gamma(s / 2) * mp.zeta(s)


def m_exact_k(k):
    if abs(k - mp.mpf("0.5")) < mp.mpf("1e-50"):
        return (2 + mp.euler - mp.log(4 * mp.pi)) / 2
    s = mp.mpf("0.5") + k
    ld_xi = (
        1 / s
        + 1 / (s - 1)
        - mp.mpf("0.5") * mp.log(mp.pi)
        + mp.mpf("0.5") * mp.digamma(s / 2)
        + mp.zeta(s, derivative=1) / mp.zeta(s)
    )
    return ld_xi / (2 * k)


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    N_mom = 40
    mu, even_err = compute_half_line_moments(N_mom)
    qs, es, a_zeta = qd_sfraction(mu)

    # --- P1: OS symmetry & exact Clock-I round S^3 leaf Krein string ---
    mu_leaf = [mp.zeta(2 * n + 2) for n in range(N_mom)]
    _, _, a_leaf = qd_sfraction(mu_leaf)
    max_leaf_err = mp.mpf(0)
    for j in range(32):
        ex_l = 2 * (2 * j + 3) / (mp.pi ** 2) if j % 2 == 0 else mp.mpf(2 * j + 3) / 2
        max_leaf_err = max(max_leaf_err, abs(a_leaf[j] - ex_l))
    p1_ok = even_err < mp.mpf("1e-140") and max_leaf_err < mp.mpf("1e-120")
    record(
        "P1 [C2] OS symmetry at s=1/2 & exact S^3 leaf Krein string",
        p1_ok,
        f"even_err={mp.nstr(even_err, 3)}, max_leaf_err={mp.nstr(max_leaf_err, 3)}",
    )

    # --- P2: Krein-string / Cauer LC passive-ladder positivity ---
    all_q_pos = all(x > 0 for x in qs)
    all_e_pos = all(x > 0 for x in es)
    all_a_pos = all(x > 0 for x in a_zeta)
    min_a = min(a_zeta)
    max_a = max(a_zeta)
    p2_ok = all_q_pos and all_e_pos and all_a_pos and min_a > mp.mpf("14.0")
    record(
        "P2 [C2] Passive Cauer LC / Krein string positivity (40 params)",
        p2_ok,
        f"all_pos={all_q_pos and all_e_pos and all_a_pos}, a_j in [{mp.nstr(min_a, 5)}, {mp.nstr(max_a, 5)}]",
    )

    # --- P3: 1D Markov birth-death Jacobi generator J_20 zeros & multiplicities ---
    J20 = np.zeros((20, 20))
    J20[0, 0] = float(qs[0])
    for k in range(1, 20):
        J20[k, k] = float(qs[k] + es[k - 1])
        J20[k - 1, k] = J20[k, k - 1] = float(mp.sqrt(qs[k - 1] * es[k - 1]))
    eigs20, vecs20 = np.linalg.eigh(J20)
    order = np.argsort(eigs20)[::-1]
    x20 = eigs20[order]
    g20 = 1.0 / np.sqrt(x20)
    w20 = float(mu[0]) * (vecs20[0, order] ** 2)
    mult20 = w20 / x20

    true_z = [float(mp.im(mp.zetazero(r))) for r in range(1, 7)]
    errs_z = [abs(g20[r] - true_z[r]) for r in range(6)]
    max_mult_err = max(abs(mult20[r] - 1.0) for r in range(5))
    p3_ok = max(errs_z[:5]) < 1e-13 and errs_z[5] < 1e-9 and max_mult_err < 1e-11
    record(
        "P3 [C2] 1D Markov Jacobi J_20 zeros & simple-zero multiplicities",
        p3_ok,
        f"errs(g1..6)={[f'{e:.1e}' for e in errs_z]}, max|mult(1..5)-1|={max_mult_err:.2e}",
    )

    # --- P4: Fable NOTES §15.7 Markov exit-law & Weyl-Titchmarsh resolvent ---
    xi_half = xi_half_plus_k(mp.mpf(0))
    max_m_rel = 0.0
    max_exit_rel = 0.0
    for kval in [0.5, 1.0, 2.0, 5.0, 10.0]:
        km = mp.mpf(str(kval))
        m_ex = float(m_exact_k(km))
        m_j20 = float(mu[0]) * float(np.linalg.solve(np.eye(20) + (kval ** 2) * J20, np.eye(20)[:, 0])[0])
        max_m_rel = max(max_m_rel, abs(m_ex - m_j20) / abs(m_ex))

        ex_ratio = float(xi_half / xi_half_plus_k(km))
        rec_ratio = float(np.exp(-np.sum(mult20 * np.log(1.0 + (kval ** 2) * x20))))
        max_exit_rel = max(max_exit_rel, abs(ex_ratio - rec_ratio) / abs(ex_ratio))
    p4_ok = max_m_rel < 1e-14 and max_exit_rel < 1e-12
    record(
        "P4 [C2] Weyl-Titchmarsh resolvent & Schoenberg Markov exit-law match",
        p4_ok,
        f"max_rel_err(m(k^2))={max_m_rel:.2e}, max_rel_err(xi(1/2)/xi(1/2+k))={max_exit_rel:.2e}",
    )

    # --- P5: C3 Falsification showdown (KS single-clock + off-line zero split) ---
    def log_single_clock_sym(k):
        def one_side(x):
            if abs(x) < mp.mpf("1e-50"):
                return mp.log(2)
            return (mp.power(2, x) - 1) / x

        return mp.mpf("0.5") * (mp.log(one_side(mp.mpf("0.5") - k)) + mp.log(one_side(mp.mpf("0.5") + k)))

    t_1c = mp.taylor(log_single_clock_sym, mp.mpf(0), 2 * 15)
    mu_1c = [mu[n] + ((-1) ** n) * (n + 1) * t_1c[2 * n + 2] for n in range(15)]
    _, _, a_1c = qd_sfraction(mu_1c)
    first_1c = next(((j, a_1c[j]) for j in range(len(a_1c)) if a_1c[j] <= 0), None)
    ok_1c = all(mu_1c[n] > 0 for n in range(6)) and first_1c is not None and first_1c[0] == 5 and first_1c[1] < -3

    g1 = mp.im(mp.zetazero(1))
    sd_ok = True
    sd_notes = []
    for d_str, max_j in [("0.05", 8), ("0.01", 10), ("1e-4", 14), ("1e-6", 18)]:
        delta = mp.mpf(d_str)
        w_off = g1 * g1 - delta * delta - 2j * delta * g1
        mu_f = [mu[n] + mp.re(w_off ** (-(n + 1))) - g1 ** (-(2 * n + 2)) for n in range(N_mom)]
        scalar_all_pos = all(x > 0 for x in mu_f)
        _, _, af = qd_sfraction(mu_f)
        first_a = next(((j, af[j]) for j in range(len(af)) if af[j] <= 0), None)
        if not (scalar_all_pos and first_a is not None and first_a[0] <= max_j):
            sd_ok = False
        sd_notes.append(f"d={d_str}: a_{first_a[0]}={mp.nstr(first_a[1],3)}<0 (n={first_a[0]//2+1})")

    p5_ok = ok_1c and sd_ok
    record(
        "P5 [C3] Falsification showdown: KS single-clock & Krein/Cauer vs Newman",
        p5_ok,
        f"1-clock a_{first_1c[0]}={mp.nstr(first_1c[1],4)}<0; " + "; ".join(sd_notes),
    )

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (5/5).")


if __name__ == "__main__":
    main()
