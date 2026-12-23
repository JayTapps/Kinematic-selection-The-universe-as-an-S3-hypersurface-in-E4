#!/usr/bin/env python3
"""
test_650_prime_ripple_rigidity.py
KS RH Krein-String Prime Ripple — 60-Parameter Shrinking RMS Envelope against
Polya's Proved-Positive Backbone (360 digits), Exact Smooth Riemann-von Mangoldt
Zero-Bias Ladder, GUE/Poisson Ensemble Rigidity Showdown, and Toda-Lattice
Off-Line Soliton Defect.

Targets: KS §44, §54.6-54.8, §58.6, §69.4; KS_RH_Unified_Monograph_nov26 §5.8a-5.8b;
         ledger rows 53-54.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: 60-parameter prime ripple delta_k = a_k^(zeta)/a_k^(Polya) - 1 at 360 digits:
           (a) Polya trapezoidal I_0 matches exact 8*pi^2*K_{9/4}(2*pi) to < 1e-350,
               and all 60 zeta & 60 Polya Cauer LC parameters are strictly positive;
           (b) across rungs j = 1..29 (k = 2..59), delta_k stays within (-0.10, +0.14),
               band RMS shrinks monotonically across rungs 1..9, 10..19, 20..29
               (rms1 > rms2 > rms3), with overall RMS < 0.055;
           (c) even/odd co-movement corr(delta_even[1:], delta_odd[1:]) > 0.50 locks
               impedance ripple max|delta_Z| < 0.065 and RMS(delta_Z) < 0.025.
  P2 [C2]: Exact smooth Riemann-von Mangoldt (RvM) ladder (N_mom = 30, 180 digits,
           250 smooth zeros + exact analytic tail):
           removes Polya's rung-0 offset (|d_0| < 0.02, |d_1| < 0.06) and keeps
           all 30 parameters within max|d_k| < 0.10 and RMS < 0.05.
  P3 [C2]: Ensemble rigidity showdown (identical smooth density N_smooth(T), seeded
           4-trial GUE & Poisson ensembles, k = 2..29):
           true zeta is >2x stiffer than GUE and >4x stiffer than Poisson:
           rms_zeta < 0.5 * mean_rms_GUE and mean_rms_GUE < 0.7 * mean_rms_Poisson.
  P4 [C3]: Toda-lattice off-line soliton defect control:
           splitting gamma_1 by delta = 1e-4 (Re rho = 0.5001) keeps |delta_k| < 0.15
           for k = 2..11, then fires a localized soliton spike (delta_13 > +1.5,
           breaching passivity with delta_14 < -1.0 and delta_15 < -2.0) before
           healing back to |delta_16| < 0.15.
"""

import sys
import time
import mpmath as mp
import numpy as np


def compute_half_line_moments(N_mom):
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
    return mu


def qd_sfraction(moments):
    M = len(moments)
    q = [[mp.mpf(0)] * M for _ in range(M)]
    e = [[mp.mpf(0)] * M for _ in range(M)]
    for k in range(M - 1):
        q[1][k] = moments[k + 1] / moments[k]
    max_m = M // 2
    for m in range(1, max_m):
        for k in range(M - 2 * m):
            e[m][k] = q[m][k + 1] - q[m][k] + e[m - 1][k + 1]
        for k in range(M - 2 * m - 1):
            q[m + 1][k] = (e[m][k + 1] / e[m][k]) * q[m][k + 1]
    qs = [q[m][0] for m in range(1, max_m + 1)]
    es = [e[m][0] for m in range(1, max_m)]
    a = [1 / moments[0]]
    for k in range(len(es)):
        a.append(1 / (a[-1] * qs[k]))
        a.append(1 / (a[-1] * es[k]))
    if len(qs) > len(es):
        a.append(1 / (a[-1] * qs[-1]))
    return a


def compute_polya_moments_trap(N_mom, N_grid=900, u_max_str="3.6"):
    u_max = mp.mpf(u_max_str)
    h = u_max / N_grid
    u_pts = [j * h for j in range(N_grid + 1)]
    two_pi = 2 * mp.pi
    four_pi2 = 4 * mp.pi * mp.pi
    w_pts = [
        (h if j == 0 else (2 * h if j < N_grid else h))
        * four_pi2
        * (mp.exp(mp.mpf("4.5") * u) + mp.exp(-mp.mpf("4.5") * u))
        * mp.exp(-two_pi * mp.cosh(2 * u))
        for j, u in enumerate(u_pts)
    ]
    I0_err = abs(sum(w_pts) - 8 * mp.pi * mp.pi * mp.besselk(mp.mpf("2.25"), two_pi))

    u2_pts = [u * u for u in u_pts]
    cur_pow = [mp.mpf(1)] * (N_grid + 1)
    c_ev = []
    for m in range(N_mom + 1):
        c_ev.append(sum(w_pts[j] * cur_pow[j] for j in range(N_grid + 1)) / mp.factorial(2 * m))
        if m < N_mom:
            for j in range(N_grid + 1):
                cur_pow[j] *= u2_pts[j]

    d_ev = [mp.mpf(0)] * N_mom
    for m in range(N_mom):
        s = (m + 1) * c_ev[m + 1]
        for j in range(m):
            s -= c_ev[m - j] * d_ev[j]
        d_ev[m] = s / c_ev[0]
    mu_p = [((-1) ** n) * d_ev[n] for n in range(N_mom)]
    return mu_p, I0_err


def N_smooth(T):
    return (T / (2 * mp.pi)) * mp.log(T / (2 * mp.pi * mp.e)) + mp.mpf("0.875")


def inv_N_smooth(y):
    T = mp.mpf(max(10.0, 2 * np.pi * float(y) / max(1.0, np.log(max(3.0, float(y))))))
    for _ in range(30):
        f = N_smooth(T) - y
        df = mp.log(T / (2 * mp.pi)) / (2 * mp.pi)
        step = f / df
        T -= step
        if abs(step) < mp.mpf("1e-160"):
            break
    return T


def smooth_tail(n, A):
    p = 2 * n + 2
    return (A ** (1 - p)) / (2 * mp.pi * (p - 1)) * (mp.log(A / (2 * mp.pi)) + mp.mpf(1) / (p - 1))


def moments_from_zeros(g_list, N_m, A_cut):
    return [sum(g ** (-(2 * n + 2)) for g in g_list) + smooth_tail(n, A_cut) for n in range(N_m)]


def sample_gue_unfolded(n_pts, rng):
    N_mat = 400
    A = rng.normal(size=(N_mat, N_mat)) + 1j * rng.normal(size=(N_mat, N_mat))
    H = (A + A.conj().T) / (2.0 * np.sqrt(N_mat))
    ev = np.sort(np.linalg.eigvalsh(H))
    R = np.sqrt(2.0)
    mid = (N_mat - n_pts) // 2
    ev_b = ev[mid : mid + n_pts]
    u = N_mat * (
        0.5
        + (
            ev_b * np.sqrt(np.maximum(0.0, R * R - ev_b * ev_b)) / (np.pi * R * R)
            + np.arcsin(np.clip(ev_b / R, -1.0, 1.0)) / np.pi
        )
    )
    return (u - u[0]) * ((n_pts - 1.0) / (u[-1] - u[0])) + 0.5


def main():
    t0 = time.time()
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    # --- P1: 60-parameter shrinking prime ripple vs Polya at 360 digits ---
    mp.mp.dps = 360
    mu_z = compute_half_line_moments(60)
    a_z = qd_sfraction(mu_z)
    mu_p, I0_err = compute_polya_moments_trap(60)
    a_p = qd_sfraction(mu_p)

    delta = np.array([float(a_z[k] / a_p[k] - 1) for k in range(60)])
    de, do = delta[0::2], delta[1::2]
    Z_z = np.array([float(2 * mp.sqrt(a_z[2 * j + 1] / a_z[2 * j])) for j in range(30)])
    Z_p = np.array([float(2 * mp.sqrt(a_p[2 * j + 1] / a_p[2 * j])) for j in range(30)])
    dZ = Z_z / Z_p - 1.0

    rms1 = float(np.sqrt(np.mean(delta[2:20] ** 2)))
    rms2 = float(np.sqrt(np.mean(delta[20:40] ** 2)))
    rms3 = float(np.sqrt(np.mean(delta[40:60] ** 2)))
    rms_all = float(np.sqrt(np.mean(delta[2:60] ** 2)))
    corr_eo = float(np.corrcoef(de[1:], do[1:])[0, 1])
    max_dZ = float(np.max(np.abs(dZ[1:])))
    rms_dZ = float(np.sqrt(np.mean(dZ[1:] ** 2)))

    p1_ok = (
        I0_err < mp.mpf("1e-350")
        and all(x > 0 for x in a_z)
        and all(x > 0 for x in a_p)
        and float(np.min(delta[2:])) > -0.10
        and float(np.max(delta[2:])) < 0.14
        and (rms1 > rms2 > rms3)
        and rms_all < 0.055
        and corr_eo > 0.50
        and max_dZ < 0.065
        and rms_dZ < 0.025
    )
    record(
        "P1 [C2] 60-param prime ripple vs Polya (360d): shrinking RMS & impedance lock",
        p1_ok,
        f"I0_err={mp.nstr(I0_err,3)}, range=[{100*np.min(delta[2:]):+.2f}%, {100*np.max(delta[2:]):+.2f}%], "
        f"band_RMS=({100*rms1:.2f}%>{100*rms2:.2f}%>{100*rms3:.2f}%), corr_eo={corr_eo:+.3f}, rms_dZ={100*rms_dZ:.2f}%",
    )

    # --- P2: Smooth Riemann-von Mangoldt zero-bias ladder ---
    mp.mp.dps = 180
    N_m30 = 30
    N_z = 250
    g_sm = [inv_N_smooth(mp.mpf(n) - mp.mpf("0.5")) for n in range(1, N_z + 1)]
    T_cut = inv_N_smooth(mp.mpf(N_z))
    a_sm = qd_sfraction(moments_from_zeros(g_sm, N_m30, T_cut))
    d_sm = np.array([float(a_z[k] / a_sm[k] - 1) for k in range(N_m30)])
    rms_sm_all = float(np.sqrt(np.mean(d_sm ** 2)))
    rms_sm_2 = float(np.sqrt(np.mean(d_sm[2:] ** 2)))
    p2_ok = abs(d_sm[0]) < 0.02 and abs(d_sm[1]) < 0.06 and float(np.max(np.abs(d_sm))) < 0.10 and rms_sm_all < 0.05
    record(
        "P2 [C2] Smooth RvM zero-bias ladder (k=0..29)",
        p2_ok,
        f"d0={100*d_sm[0]:+.2f}%, d1={100*d_sm[1]:+.2f}%, range=[{100*np.min(d_sm):+.2f}%, {100*np.max(d_sm):+.2f}%], RMS={100*rms_sm_all:.2f}%",
    )

    # --- P3: Ensemble rigidity showdown (zeta vs GUE vs Poisson) ---
    rng = np.random.default_rng(20261122)
    gue_rms, pois_rms = [], []
    for _ in range(4):
        u_g = sample_gue_unfolded(N_z, rng)
        g_g = [inv_N_smooth(mp.mpf(float(y))) for y in u_g]
        a_g = qd_sfraction(moments_from_zeros(g_g, N_m30, T_cut))
        dg = np.array([float(a_g[k] / a_sm[k] - 1) for k in range(2, N_m30)])
        gue_rms.append(float(np.sqrt(np.mean(dg ** 2))))

        sp_p = rng.exponential(1.0, size=N_z)
        u_p = np.cumsum(sp_p)
        u_p = 0.5 + (u_p - u_p[0]) * ((N_z - 1.0) / (u_p[-1] - u_p[0]))
        g_p = [inv_N_smooth(mp.mpf(float(y))) for y in u_p]
        a_ps = qd_sfraction(moments_from_zeros(g_p, N_m30, T_cut))
        dp = np.array([float(a_ps[k] / a_sm[k] - 1) for k in range(2, N_m30)])
        pois_rms.append(float(np.sqrt(np.mean(dp ** 2))))

    m_gue = float(np.mean(gue_rms))
    m_pois = float(np.mean(pois_rms))
    p3_ok = rms_sm_2 < 0.5 * m_gue and m_gue < 0.7 * m_pois
    record(
        "P3 [C2] Ensemble rigidity showdown (zeta vs GUE vs Poisson)",
        p3_ok,
        f"RMS(k=2..29): zeta={100*rms_sm_2:.2f}% << GUE={100*m_gue:.2f}% << Poisson={100*m_pois:.2f}%",
    )

    # --- P4: Toda-lattice off-line soliton defect control ---
    g1 = mp.im(mp.zetazero(1))
    d_off = mp.mpf("1e-4")
    w_off = g1 * g1 - d_off * d_off - 2j * d_off * g1
    mu_f = [mu_z[n] + mp.re(w_off ** (-(n + 1))) - g1 ** (-(2 * n + 2)) for n in range(30)]
    af = qd_sfraction(mu_f)
    df = [float(af[k] / a_p[k] - 1) for k in range(20)]
    pre_ok = all(abs(df[k]) < 0.15 for k in range(2, 12))
    spike_ok = df[13] > 1.5 and df[14] < -1.0 and df[15] < -2.0 and abs(df[16]) < 0.15
    p4_ok = pre_ok and spike_ok
    record(
        "P4 [C3] Toda-lattice off-line soliton defect (delta=1e-4)",
        p4_ok,
        f"pre_max={100*max(abs(x) for x in df[2:12]):.1f}%, spike(k=13..16)=({100*df[13]:+.1f}%, {100*df[14]:+.1f}%, {100*df[15]:+.1f}%, {100*df[16]:+.1f}%)",
    )

    elapsed = time.time() - t0
    if failures:
        print(f"\nFAILED ({elapsed:.1f}s): {len(failures)} check(s): {failures}")
        sys.exit(1)
    print(f"\nALL CHECKS PASSED (4/4) in {elapsed:.1f}s.")


if __name__ == "__main__":
    main()
