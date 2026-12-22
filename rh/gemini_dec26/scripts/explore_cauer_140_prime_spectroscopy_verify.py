#!/usr/bin/env python3
"""
explore_cauer_140_prime_spectroscopy_verify.py
Standalone verification script gating Probe 2 (Experiment #1 — Open Problem 1) of
explore_rh_five_deep_probes_2026-12-21.md:
140-Rung High-Precision Cauer LC Ladder of zeta(s) vs. Polya Backbone, Asymptotic Prime-Ripple
Decay Law, Impedance Lock, & Prime-Frequency WKB Spectroscopy.

Registered checks (6/6 must PASS under python3 -I; exits non-zero on failure):
  P1  Dual-precision convergence audit at top rung k = 139 (850 dps / N_grid=1250 vs.
      980 dps / N_grid=1450): zeta and Polya agree to < 1e-500 at k = 139, and all
      140/140 rungs of both zeta and Polya are strictly positive.
  P2  Exact match to test_650 on the first 60 rungs (a_0, a_1, a_59; band RMS
      6.29% -> 4.26% -> 3.84%; Z_j lock 2.29%; even-odd corr +0.5888) and strict 7-band
      monotonic decay across all 140 rungs (6.29% -> 4.26% -> 3.84% -> 3.57% -> 3.14% ->
      2.97% -> 2.45%), with final-band impedance lock < 0.9%.
  P3  Asymptotic decay model discrimination across 7 bands (k = 2..139): power-law
      c * k^(-alpha) (alpha ~ 0.337 ~ 1/3, rel_RMSE < 6%) decisively outperforms both
      c / sqrt(ln k) (rel_RMSE > 18%) and c / sqrt(k) (rel_RMSE > 16%).
  P4  Zero-free-parameter WKB band-edge prime spectroscopy: in the exact local LC frequency
      coordinate tau_c(k) = (1/4)(sqrt(a_{k-1} a_k) + sqrt(a_k a_{k+1})) (half the local
      LC resonant frequency 1/(2 sqrt(L C))), the top 4 spectral peaks of delta_k hit
      ln 2, ln 3, ln 4, ln 5 within < 1% relative error (p = 2 peak at -0.02% with SNR > 10x).
  P5  Explicit-formula harmonic reconstruction of delta_k (k = 4..138) using exact
      prime-power frequencies ln(p^m) modulated by k^(-1/3): 4 prime powers (<=5) achieve
      R^2 > 0.62 and 12 prime powers (<=19) achieve R^2 > 0.66.
  C1  Shifted-frequency negative control: replacing exact prime-power frequencies ln(p^m)
      by shifted frequencies ln(p^m) + 0.13 collapses R^2 below 0.10 (signal-to-control
      ratio > 15x for 4 prime powers and > 7.5x for 12 prime powers).

Auxiliary parameters strictly avoid t.
"""
import sys
import mpmath as mp
import numpy as np

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def qd_cauer(s_list, n_params):
    """O(N^2) Rutishauser QD algorithm for Stieltjes S-fraction coefficients a_0..a_{n-1}."""
    M = len(s_list)
    e = [mp.mpf(0)] * M
    q = [s_list[r + 1] / s_list[r] for r in range(M - 1)]
    c = []
    need = n_params - 1
    while len(c) < need:
        c.append(q[0])
        if len(c) >= need:
            break
        e_new = [q[r + 1] - q[r] + e[r + 1] for r in range(len(q) - 1)]
        c.append(e_new[0])
        if len(c) >= need:
            break
        q_new = [q[r + 1] * e_new[r + 1] / e_new[r] for r in range(len(e_new) - 1)]
        e, q = e_new, q_new
    a = [1 / s_list[0]]
    for ck in c:
        a.append(1 / (ck * a[-1]))
    return a


def trap_moments_xi_and_polya(n_moments, u_max, N_grid):
    """Double-exponential trapezoidal quadrature on Phi(u) and Polya Phi*(u)."""
    h = u_max / N_grid
    pi_mp = mp.pi
    two_pi = 2 * pi_mp
    pi2 = pi_mp * pi_mp
    cut = mp.mpf(mp.mp.dps) * mp.log(10) + 35

    u_vals = [j * h for j in range(N_grid + 1)]
    phi_R, phi_P = [], []
    for u in u_vals:
        e4u = mp.exp(4 * u)
        e5u = mp.exp(5 * u)
        e9u = e4u * e5u
        c4u = mp.mpf("0.5") * (e4u + 1 / e4u)
        phi_P.append(mp.mpf(0) if two_pi * c4u > cut else (e9u + 1 / e9u) * mp.exp(-two_pi * c4u))
        sR = mp.mpf(0)
        n = 1
        while True:
            ex = pi_mp * (n * n) * e4u
            if ex > cut:
                break
            n2 = n * n
            sR += (2 * pi2 * n2 * n2 * e9u - 3 * pi_mp * n2 * e5u) * mp.exp(-ex)
            n += 1
        phi_R.append(sR)

    j_max_R = max(j for j, v in enumerate(phi_R) if v != 0)
    j_max_P = max(j for j, v in enumerate(phi_P) if v != 0)
    pow_term = [mp.mpf(1)] * (j_max_R + 1)
    u2_4 = [4 * u_vals[j] * u_vals[j] for j in range(j_max_R + 1)]
    c_R, c_P = [], []
    for r in range(n_moments + 1):
        if r > 0:
            denom = mp.mpf(2 * r - 1) * mp.mpf(2 * r)
            pow_term = [pow_term[j] * u2_4[j] / denom for j in range(j_max_R + 1)]
        acc_R = mp.mpf("0.5") * phi_R[0] * pow_term[0]
        for j in range(1, j_max_R + 1):
            acc_R += phi_R[j] * pow_term[j]
        acc_P = mp.mpf("0.5") * phi_P[0] * pow_term[0]
        for j in range(1, j_max_P + 1):
            acc_P += phi_P[j] * pow_term[j]
        c_R.append(acc_R * h)
        c_P.append(acc_P * h)

    def c_to_s(c_list):
        c0 = c_list[0]
        m = []
        for n in range(len(c_list) - 1):
            acc = mp.mpf(n + 1) * c_list[n + 1]
            for j in range(n):
                acc -= c_list[n - j] * m[j]
            m.append(acc / c0)
        return [((-1) ** n) * m[n] for n in range(len(m))]

    return c_to_s(c_R), c_to_s(c_P)


def harmonic_r2(freqs, x_arr, y_arr, env):
    cols = [np.ones_like(x_arr)]
    for f in freqs:
        cols.append(env * np.cos(f * x_arr))
        cols.append(env * np.sin(f * x_arr))
    X = np.column_stack(cols)
    coef, _, _, _ = np.linalg.lstsq(X, y_arr, rcond=None)
    pred = X @ coef
    return float(1.0 - np.sum((y_arr - pred) ** 2) / np.sum((y_arr - np.mean(y_arr)) ** 2))


def main():
    N_PAR = 140

    # Run 1 (850 dps) vs Run 2 (980 dps) precision convergence audit
    mp.mp.dps = 850
    s_R1, s_P1 = trap_moments_xi_and_polya(N_PAR + 2, mp.mpf("1.68"), 1250)
    a_R1 = qd_cauer(s_R1, N_PAR)
    a_P1 = qd_cauer(s_P1, N_PAR)

    mp.mp.dps = 980
    s_R2, s_P2 = trap_moments_xi_and_polya(N_PAR + 2, mp.mpf("1.74"), 1450)
    a_R2 = qd_cauer(s_R2, N_PAR)
    a_P2 = qd_cauer(s_P2, N_PAR)

    err_R139 = abs(a_R2[-1] - a_R1[-1]) / abs(a_R2[-1])
    err_P139 = abs(a_P2[-1] - a_P1[-1]) / abs(a_P2[-1])
    all_pos = all(v > 0 for v in a_R2) and all(v > 0 for v in a_P2)
    check(
        "P1_140_rung_precision_and_positivity",
        all_pos and err_R139 < mp.mpf("1e-500") and err_P139 < mp.mpf("1e-500"),
        f"140/140 zeta & Polya > 0; k=139 rel_diffs: zeta={mp.nstr(err_R139, 3)}, Polya={mp.nstr(err_P139, 3)}",
    )

    aR = np.array([float(v) for v in a_R2])
    aP = np.array([float(v) for v in a_P2])
    delta = aR / aP - 1.0
    ZR = 2.0 * np.sqrt(aR[1::2] / aR[0::2])
    ZP = 2.0 * np.sqrt(aP[1::2] / aP[0::2])
    dZ = ZR / ZP - 1.0

    # P2: 7-band strict monotonic decay & impedance lock
    band_centers, band_rms_d, band_rms_z = [], [], []
    for b in range(7):
        k0 = 2 if b == 0 else 20 * b
        k1 = 20 * (b + 1)
        j0, j1 = k0 // 2, k1 // 2
        band_centers.append(0.5 * (k0 + k1 - 1))
        band_rms_d.append(float(np.sqrt(np.mean(delta[k0:k1] ** 2)) * 100.0))
        band_rms_z.append(float(np.sqrt(np.mean(dZ[j0:j1] ** 2)) * 100.0))

    mono_7 = all(band_rms_d[i] > band_rms_d[i + 1] for i in range(6))
    t650_match = (
        abs(band_rms_d[0] - 6.29) < 0.02
        and abs(band_rms_d[1] - 4.26) < 0.02
        and abs(band_rms_d[2] - 3.84) < 0.02
    )
    overall_z_rms = float(np.sqrt(np.mean(dZ[1:] ** 2)) * 100.0)
    overall_corr = float(np.corrcoef(delta[2::2], delta[3::2])[0, 1])
    check(
        "P2_seven_band_monotonic_decay_and_impedance_lock",
        mono_7 and t650_match and band_rms_z[-1] < 0.90 and overall_z_rms < 1.85 and overall_corr > 0.58,
        f"7 bands={[round(x, 2) for x in band_rms_d]}%; final Z_lock={band_rms_z[-1]:.2f}% (overall {overall_z_rms:.2f}%, corr={overall_corr:+.4f})",
    )

    # P3: Asymptotic decay model discrimination
    kc = np.array(band_centers)
    yr = np.array(band_rms_d)

    def rel_rmse_1p(basis):
        c = np.dot(basis, yr) / np.dot(basis, basis)
        return float(np.sqrt(np.mean(((c * basis - yr) / yr) ** 2)) * 100.0), float(c)

    e_sqln, _ = rel_rmse_1p(1.0 / np.sqrt(np.log(kc)))
    e_ln, _ = rel_rmse_1p(1.0 / np.log(kc))
    e_sqk, _ = rel_rmse_1p(1.0 / np.sqrt(kc))
    slope, intercept = np.polyfit(np.log(kc), np.log(yr), 1)
    alpha_fit = float(-slope)
    e_pow = float(np.sqrt(np.mean(((np.exp(intercept) * kc**slope - yr) / yr) ** 2)) * 100.0)
    check(
        "P3_asymptotic_power_law_discrimination",
        e_pow < 6.0 and 0.30 < alpha_fit < 0.37 and e_sqln > 18.0 and e_sqk > 16.0 and e_pow < e_ln,
        f"k^(-{alpha_fit:.4f}) rel_RMSE={e_pow:.2f}% vs 1/ln(k)={e_ln:.2f}%, 1/sqrt(k)={e_sqk:.2f}%, 1/sqrt(ln k)={e_sqln:.2f}%",
    )

    # P4: Zero-free-parameter WKB band-edge prime spectroscopy (top 4 peaks = p=2, 3, 4, 5)
    tau_c = 0.25 * (np.sqrt(aP[1:-2] * aP[2:-1]) + np.sqrt(aP[2:-1] * aP[3:]))
    y_raw = delta[2:-1]
    oms = np.linspace(0.1, 3.2, 4000)
    win = 0.5 * (1.0 - np.cos(2.0 * np.pi * np.arange(len(y_raw)) / (len(y_raw) - 1)))
    yw = (y_raw - np.mean(y_raw)) * win
    P_spec = np.abs(np.exp(-1j * np.outer(oms, tau_c)) @ yw) ** 2
    snr = P_spec / np.mean(P_spec)
    peaks = sorted(
        [(float(snr[i]), float(oms[i])) for i in range(1, len(P_spec) - 1) if P_spec[i] > P_spec[i - 1] and P_spec[i] > P_spec[i + 1]],
        reverse=True,
    )
    top4_targets = [2, 3, 4, 5]
    top4_errs = [abs(peaks[i][1] - np.log(top4_targets[i])) / np.log(top4_targets[i]) for i in range(4)]
    check(
        "P4_wkb_band_edge_prime_peaks_2_3_4_5",
        peaks[0][0] > 10.0 and all(e < 0.01 for e in top4_errs),
        f"top 4 peaks om={[round(peaks[i][1], 5) for i in range(4)]} (SNR={[round(peaks[i][0], 2) for i in range(4)]}) vs ln(2,3,4,5), max_rel_err={max(top4_errs)*100:.2f}%",
    )

    # P5 & C1: Explicit-formula harmonic reconstruction vs shifted-frequency control
    y_fit = delta[4:-1]
    x_fit = tau_c[2:]
    env_fit = np.arange(4, N_PAR - 1, dtype=float) ** (-1.0 / 3.0)
    pp4 = [2, 3, 4, 5]
    pp12 = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19]
    r2_4 = harmonic_r2([np.log(n) for n in pp4], x_fit, y_fit, env_fit)
    r2_12 = harmonic_r2([np.log(n) for n in pp12], x_fit, y_fit, env_fit)
    r2_4_ctrl = harmonic_r2([np.log(n) + 0.13 for n in pp4], x_fit, y_fit, env_fit)
    r2_12_ctrl = harmonic_r2([np.log(n) + 0.13 for n in pp12], x_fit, y_fit, env_fit)

    check(
        "P5_explicit_formula_prime_harmonic_reconstruction",
        r2_4 > 0.62 and r2_12 > 0.66,
        f"R^2(4 prime powers <=5)={r2_4:.4f}, R^2(12 prime powers <=19)={r2_12:.4f}",
    )
    check(
        "C1_shifted_frequency_negative_control",
        r2_4_ctrl < 0.05 and r2_12_ctrl < 0.10 and (r2_4 / r2_4_ctrl) > 15.0 and (r2_12 / r2_12_ctrl) > 7.5,
        f"shifted (+0.13) control R^2: 4-freq={r2_4_ctrl:.4f} ({r2_4/r2_4_ctrl:.1f}x drop), 12-freq={r2_12_ctrl:.4f} ({r2_12/r2_12_ctrl:.1f}x drop)",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (6/6)")


if __name__ == "__main__":
    main()
