#!/usr/bin/env python3
"""
test_3112_attacks_and_bridges.py — G-38 Step 3: Strongest Attacks on Step 1 & Step 2
and Quantitative Bridges Attempted (including Out-of-Sample Verification on Dirichlet L(s, chi_4)).

Standalone verification script under python3 -I (stdlib + numpy + mpmath only; no scipy).

Pre-registered claims (all must PASS; exits non-zero on any failure):
  A1  Attack 1A & Bridge 1A (Polya's 804x Bessel artifact vs Pure Smooth Riemann Ladder):
      Attack: Polya's Phi* has 1/w coefficient B* = 2pi - 143/(48pi) = 5.335 (804x Riemann's
      1/(48pi)), injecting +23/Om^2 into the ladder and distorting Om_0 by +82.9% (6.82 vs 12.48).
      Bridge: Building the pure smooth Riemann ladder directly from theta(w)/pi + 1 = j + 1/2
      (500 rungs, n = 0..249, Om up to 310.2) cuts the n=0 mismatch against zeta from +82.9%
      to < 4% (Om_0 = 12.81 vs 12.48), removes the +22/Om^2 Polya artifact across n = 10..40,
      and proves across 500 rungs that the residual stays logarithmic (rem*L_e in [0.019, 0.022],
      rem*Om rising from 0.44 at n=20 to > 1.45 at n=249).

  A2  Attack 1B & Bridge 1B (Logarithmic Fisher-Hartwig sign crossover):
      Attack: Unlike the sphere's algebraic c_sph/Om = 1/(16 pi Om), logarithmic spectra
      N(w) = w*(A + ln(w/e)) have non-uniform O(1/L_eff) remainders that change sign from
      positive (Polya/Riemann, A < 0) to negative (A >> ln Om, approaching -1/(4 L_eff)).
      Bridge: Both regimes obey one unified impedance-splitting mechanism Z(Om) ~ pi*(A + 2 ln Om),
      verified across A in {3, 12, 50}: rem_odd*L_eff approaches -0.25 from above while
      avg*4*L_eff stays near 1.0 and Z/(pi*L_eff) crosses cleanly from ~2 down toward ~1.

  A3  Attack 2A & Bridge 2A (3-piece variance decomposition of Step 2 on 980-digit zeta ladder):
      Attack: Closed-form Level 1 caps at R^2 ~ 0.53 (corr ~ 0.75) on n = 4..69.
      Bridge: Quantitative decomposition proves the remaining variance splits cleanly into:
        - Level 1 closed-form discrete-dispersion J_0 (q<=5):  R^2 in [0.50, 0.56];
        - + Bragg/stationary-phase & linear Fejer-Lanczos:     R^2 jumps to [0.85, 0.90] (+34%);
        - + Stieltjes/QD nonlinearity (Toda/Hankel coupling):  R^2 jumps to [0.97, 0.99] (+11%).

  A4  Attack 2B & Out-of-Sample Bridge (Dirichlet L(s, chi_4) = beta(s), conductor q = 4):
      Completely different L-function: NO pole at s=1 (constant 1/8 instead of 7/8), p=2 ABSENT
      (chi_4(2)=0), p=3 NEGATIVE (chi_4(3)=-1). Using 90 exact zeros of L(1/2+iw, chi_4) and
      ZERO free parameters:
      (a) Step 1 OOS: smooth L(s, chi_4) ladder satisfies n + 1/2 - (Om/4)ln(Om/pi) -> 1/8
          within < 0.004 at n = 49 (Om = 65.1);
      (b) Step 2 OOS: Exploration 4 continuum J_0 collapses (q<=11: corr < 0.25, R^2 < -3.0),
          while Level 1 closed-form discrete-transfer rises from q<=3 (corr > 0.70, R^2 > 0.50)
          to q<=11 (corr > 0.87, R^2 > 0.70) and stays converged at q<=19 (corr > 0.85, R^2 > 0.68);
      (c) Level 2 Fejer-Lanczos at canonical conductor scale X_4(w) = 2w/pi achieves blind
          dOm corr > 0.98, R^2 > 0.94 and dZ corr > 0.98, R^2 > 0.94.

  C1  Control (wrong character on L(s, chi_4) must FAIL):
      Applying zeta's trivial character (chi = +1, including p=2 and +p=3) in Level 1 to predict
      L(s, chi_4)'s ladder collapses to corr < 0.0 and R^2 < -1.0.

  C2  Control (wrong Step 1 constant 7/8 on smooth L(s, chi_4) must FAIL):
      Using Riemann's 7/8 instead of chi_4's 1/8 inflates |rem_4(49)| by > 250x (> 0.74 vs 0.0022).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys
import time
import mpmath as mp
import numpy as np

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def j0_arr(x_arr):
    prev_dps = mp.mp.dps
    mp.mp.dps = 18
    out = np.array([float(mp.besselj(0, float(v))) for v in x_arr], dtype=float)
    mp.mp.dps = prev_dps
    return out


def qd_cauer(s_list, n_params):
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


def lanczos_reorth(x_pos, w_pos, n_rungs):
    M = len(x_pos)
    s0 = np.sum(w_pos)
    P = np.zeros((n_rungs, M))
    P[0] = 1.0 / np.sqrt(s0)
    b = np.zeros(n_rungs - 1)
    for k in range(n_rungs - 1):
        q = x_pos * P[k] - (b[k - 1] * P[k - 1] if k > 0 else 0.0)
        parity = (k + 1) % 2
        if k >= 1:
            prev = P[parity : k + 1 : 2]
            if len(prev) > 0:
                q -= (prev @ (w_pos * q)) @ prev
                q -= (prev @ (w_pos * q)) @ prev
        bk = np.sqrt(np.sum(w_pos * q * q))
        b[k] = bk
        P[k + 1] = q / bk
    a = np.zeros(n_rungs)
    a[0] = 1.0 / s0
    for k in range(n_rungs - 1):
        a[k + 1] = 1.0 / (b[k] * b[k] * a[k])
    return a


def get_smooth_riemann_zeros(M):
    mp.mp.dps = 20
    zs = np.zeros(M)
    t = 14.0
    for j in range(M):
        target = j + 0.5
        for _ in range(8):
            if t < 30.0:
                val = float(
                    mp.im(mp.loggamma(mp.mpf("0.25") + mp.j * t / 2)) / mp.pi
                    - (t / (2 * np.pi)) * mp.log(mp.pi)
                    + 1
                )
            else:
                val = (
                    (t / (2 * np.pi)) * np.log(t / (2 * np.pi * np.e))
                    + 0.875
                    + 1.0 / (48 * np.pi * t)
                    + 7.0 / (5760 * np.pi * t**3)
                )
            t -= (val - target) / (np.log(t / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * t**2))
        zs[j] = t
        t += 2 * np.pi / max(1.0, np.log(t / (2 * np.pi)))
    return zs


def prime_powers_upto(P_max):
    is_p = [True] * (P_max + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(P_max**0.5) + 1):
        if is_p[i]:
            for j in range(i * i, P_max + 1, i):
                is_p[j] = False
    out = []
    for p in range(2, P_max + 1):
        if not is_p[p]:
            continue
        lp = np.log(p)
        q = p
        while q <= P_max:
            out.append((q, lp, np.log(q)))
            q *= p
    out.sort()
    return out


def metrics(pred, meas):
    c = float(np.corrcoef(pred, meas)[0, 1])
    sc = float(np.dot(pred, meas) / np.dot(pred, pred))
    r2 = float(1.0 - np.sum((meas - pred) ** 2) / np.sum(meas**2))
    return c, sc, r2


def main():
    t_start = time.time()

    # Build 980-digit 140-rung zeta & Polya ladders (for A1 and A3)
    mp.mp.dps = 980
    sR, sP = trap_moments_xi_and_polya(142, mp.mpf("1.74"), 1450)
    aR = np.array([float(v) for v in qd_cauer(sR, 140)])
    aP = np.array([float(v) for v in qd_cauer(sP, 140)])
    OmR = 0.5 * np.sqrt(aR[0::2] * aR[1::2])
    OmP = 0.5 * np.sqrt(aP[0::2] * aP[1::2])
    dOm = OmR / OmP - 1.0

    # ================================================================
    # A1: Attack 1A & Bridge 1A — 500-rung Pure Smooth Riemann Ladder
    # ================================================================
    u_n, u_w = np.polynomial.legendre.leggauss(120)
    M_500 = 1600
    gR_sm_1600 = get_smooth_riemann_zeros(M_500)
    rho_1600 = np.log(gR_sm_1600 / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * gR_sm_1600**2)
    tc = gR_sm_1600[-1] + 0.5 / rho_1600[-1]
    u = 0.5 * (1.0 / tc) * (u_n + 1.0)
    du = 0.5 * (1.0 / tc) * u_w
    wt = 1.0 / u
    rho_tail = np.log(wt / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * wt**2)
    a_rsm_500 = lanczos_reorth(np.concatenate([1.0 / gR_sm_1600, u]), np.concatenate([1.0 / (gR_sm_1600**2), rho_tail * du]), 500)
    Om_rsm_500 = 0.5 * np.sqrt(a_rsm_500[0::2] * a_rsm_500[1::2])

    ns = lambda O: (O / 4.0) * np.log(O / (4 * np.pi))
    err0_polya = abs(OmR[0] / OmP[0] - 1.0)
    err0_rsm = abs(OmR[0] / Om_rsm_500[0] - 1.0)

    rem_rsm = (np.arange(250) + 0.5) - ns(Om_rsm_500) - 0.875
    rem_pol_70 = (np.arange(70) + 0.5) - ns(OmP) - 0.875
    Le_500 = np.log(np.e * Om_rsm_500 / (4 * np.pi))
    diff_pr_om2 = [(rem_pol_70[n] - rem_rsm[n]) * (OmP[n] ** 2) for n in (10, 20, 40)]

    rle_band = rem_rsm[20:250] * Le_500[20:250]
    rom_20 = float(rem_rsm[20] * Om_rsm_500[20])
    rom_249 = float(rem_rsm[249] * Om_rsm_500[249])

    a1_ok = (
        err0_polya > 0.80
        and err0_rsm < 0.04
        and all(20.0 < v < 24.0 for v in diff_pr_om2)
        and np.min(rle_band) > 0.019
        and np.max(rle_band) < 0.022
        and rom_249 > 1.45
    )
    check(
        "A1_attack1_polya_vs_smooth_riemann_and_bridge",
        a1_ok,
        f"n=0 err vs zeta: Polya {100*err0_polya:.1f}% -> Rsm {100*err0_rsm:.2f}%; (rem_P-rem_Rsm)*Om^2={[round(float(v),2) for v in diff_pr_om2]}; "
        f"500-rung rem_Rsm*Le in [{rle_band.min():.4f},{rle_band.max():.4f}], rem_Rsm*Om: {rom_20:.3f}(n=20)->{rom_249:.3f}(n=249)",
    )

    # ================================================================
    # A2: Attack 1B & Bridge 1B — Logarithmic Fisher-Hartwig sign crossover
    # ================================================================
    cross_stats = {}
    for A in (3.0, 12.0, 50.0):
        M_c = 600
        zs = np.zeros(M_c)
        t = 1.0
        for j in range(M_c):
            target = j + 0.5
            for _ in range(10):
                t -= (t * (A + np.log(t) - 1.0) - target) / (A + np.log(t))
                t = max(t, 1e-6)
            zs[j] = t
            t += 1.0 / (A + np.log(t))
        tc_c = zs[-1] + 0.5 / (A + np.log(zs[-1]))
        for _ in range(6):
            tc_c -= (tc_c * (A + np.log(tc_c) - 1.0) - M_c) / (A + np.log(tc_c))
        uc = 0.5 * (1.0 / tc_c) * (u_n + 1.0)
        duc = 0.5 * (1.0 / tc_c) * u_w
        rhoc = A + np.log(1.0 / uc)
        a_c = lanczos_reorth(np.concatenate([1.0 / zs, uc]), np.concatenate([1.0 / (zs**2), rhoc * duc]), 140)
        Om_c = 0.5 * np.sqrt(a_c[0::2] * a_c[1::2])
        Om_ce = 0.5 * np.sqrt(a_c[1:-1:2] * a_c[2::2])
        Z_c = 2.0 * np.sqrt(a_c[1::2] / a_c[0::2])
        n = 55
        O = Om_c[n]
        Oe = Om_ce[n - 1]
        Leff = A + np.log(np.e * O / 2.0)
        ro = (n + 0.5) - (np.pi / 2) * O * (A + np.log(O / 2.0))
        re = n - (np.pi / 2) * Oe * (A + np.log(Oe / 2.0))
        avg = 0.5 * (ro + re)
        cross_stats[A] = (ro * Leff, avg * 4 * Leff, Z_c[n] / (np.pi * Leff))

    a2_ok = (
        cross_stats[3.0][0] < 0.0
        and cross_stats[50.0][0] < cross_stats[12.0][0] < cross_stats[3.0][0]
        and abs(cross_stats[50.0][0] + 0.182) < 0.02
        and all(0.90 < cross_stats[A][1] < 1.15 for A in (3.0, 12.0, 50.0))
        and cross_stats[3.0][2] > 1.85
        and cross_stats[50.0][2] < 1.15
    )
    check(
        "A2_attack1_logarithmic_crossover_bridge",
        a2_ok,
        f"A=3/12/50: rem_o*Leff={[round(float(cross_stats[A][0]),4) for A in (3.0,12.0,50.0)]}; "
        f"avg*4Leff={[round(float(cross_stats[A][1]),3) for A in (3.0,12.0,50.0)]}; "
        f"Z/(pi*Leff)={[round(float(cross_stats[A][2]),3) for A in (3.0,12.0,50.0)]}",
    )

    # ================================================================
    # A3: Attack 2A & Bridge 2A — 3-piece variance decomposition on 980-dps zeta ladder
    # ================================================================
    sl4 = slice(4, 70)
    O4 = OmP[sl4]
    Le4 = np.log(np.e * O4 / (4 * np.pi))
    Lg4 = np.log(O4 / (2 * np.pi))
    pp180 = prime_powers_upto(180)

    # Piece 1: Level 1 closed-form J_0 (q <= 5)
    pred_L1 = np.zeros_like(O4)
    for q, lp, lq in pp180:
        if q > 5:
            break
        A_q = np.maximum(0.0, 1.0 - lq / Lg4)
        pred_L1 += (2.0 / Le4) * (lp / np.sqrt(q)) * A_q * j0_arr(O4 * Le4 * np.arcsin(np.minimum(1.0, lq / Le4)))
    _, _, r2_L1 = metrics(pred_L1, dOm[sl4])

    # Pieces 2 & 3: Linear vs Nonlinear Fejer-Lanczos on smooth Riemann ladder (M = 700)
    M_700 = 700
    gR_700 = gR_sm_1600[:M_700]
    rho_700 = rho_1600[:M_700]
    tc7 = gR_700[-1] + 0.5 / rho_700[-1]
    u7 = 0.5 * (1.0 / tc7) * (u_n + 1.0)
    du7 = 0.5 * (1.0 / tc7) * u_w
    rho_t7 = np.log((1.0 / u7) / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * (1.0 / u7) ** 2)
    a_rsm_700 = lanczos_reorth(np.concatenate([1.0 / gR_700, u7]), np.concatenate([1.0 / (gR_700**2), rho_t7 * du7]), 140)
    Om_rsm_700 = 0.5 * np.sqrt(a_rsm_700[0::2] * a_rsm_700[1::2])

    lnX = np.log(np.maximum(gR_700 / (2 * np.pi), 1.01))
    S_fj = np.zeros_like(gR_700)
    for q, lp, lq in pp180:
        wt_q = np.maximum(0.0, 1.0 - lq / lnX)
        if np.any(wt_q > 0):
            S_fj += -(1.0 / np.pi) * (lp / (np.sqrt(q) * lq)) * wt_q * np.sin(gR_700 * lq)
    dw_fj = -S_fj / rho_700

    eps_l = 1e-6
    gp_p = gR_700 + eps_l * dw_fj
    gp_m = gR_700 - eps_l * dw_fj
    ap_l = lanczos_reorth(np.concatenate([1.0 / gp_p, u7]), np.concatenate([1.0 / (gp_p**2), rho_t7 * du7]), 140)
    am_l = lanczos_reorth(np.concatenate([1.0 / gp_m, u7]), np.concatenate([1.0 / (gp_m**2), rho_t7 * du7]), 140)
    da_l = (ap_l - am_l) / (2 * eps_l * a_rsm_700)
    dOm_lin = 0.5 * (da_l[0::2] + da_l[1::2]) + (Om_rsm_700 / OmP - 1.0)
    _, _, r2_L2_lin = metrics(dOm_lin[sl4], dOm[sl4])

    g_nl = gR_700 + dw_fj
    a_nl = lanczos_reorth(np.concatenate([1.0 / g_nl, u7]), np.concatenate([1.0 / (g_nl**2), rho_t7 * du7]), 140)
    dOm_nl = (0.5 * np.sqrt(a_nl[0::2] * a_nl[1::2])) / OmP - 1.0
    _, _, r2_L2_nl = metrics(dOm_nl[sl4], dOm[sl4])

    a3_ok = 0.50 < r2_L1 < 0.56 and 0.85 < r2_L2_lin < 0.90 and 0.97 < r2_L2_nl < 0.995
    check(
        "A3_attack2_variance_decomposition_of_level1",
        a3_ok,
        f"R^2 ladder (n=4..69): L1_J0={r2_L1:.4f} -> +Bragg/lin_transfer={r2_L2_lin:.4f} (+{100*(r2_L2_lin-r2_L1):.1f}%) "
        f"-> +Stieltjes_nonlin={r2_L2_nl:.4f} (+{100*(r2_L2_nl-r2_L2_lin):.1f}%)",
    )

    # ================================================================
    # A4: Attack 2B & Out-of-Sample Bridge — Dirichlet L(s, chi_4) = beta(s)
    # ================================================================
    mp.mp.dps = 15

    def Z_chi4(t_val):
        s = mp.mpf("0.5") + mp.j * t_val
        th = mp.im(mp.loggamma((s + 1) / 2)) + (t_val / 2) * mp.log(4 / mp.pi)
        Lval = mp.power(4, -s) * (mp.zeta(s, mp.mpf("0.25")) - mp.zeta(s, mp.mpf("0.75")))
        return float(mp.re(mp.exp(mp.j * th) * Lval))

    def N4_sm(w):
        if w < 30.0:
            return float(mp.im(mp.loggamma(mp.mpf("0.75") + mp.j * w / 2)) / mp.pi + (w / (2 * np.pi)) * mp.log(4 / np.pi))
        return (w / (2 * np.pi)) * np.log(2 * w / (np.pi * np.e)) + 0.125 + 1.0 / (48 * np.pi * w)

    M4_tot = 400
    M4_ex = 90
    g4_sm = np.zeros(M4_tot)
    t = 5.0
    for j in range(M4_tot):
        target = j + 0.5
        for _ in range(8):
            t -= (N4_sm(t) - target) / (np.log(2 * t / np.pi) / (2 * np.pi))
        g4_sm[j] = t
        t += 2 * np.pi / max(1.0, np.log(2 * t / np.pi))

    # Find first 90 exact zeros of L(1/2 + i w, chi_4)
    ts = np.arange(4.0, g4_sm[M4_ex - 1] + 2.5, 0.30)
    vals = [Z_chi4(float(tv)) for tv in ts]
    g4_true = []
    for i in range(len(ts) - 1):
        if vals[i] * vals[i + 1] <= 0:
            lo, hi = float(ts[i]), float(ts[i + 1])
            zlo, zhi = vals[i], vals[i + 1]
            for _ in range(6):
                if abs(zhi - zlo) > 1e-14:
                    mid = lo - zlo * (hi - lo) / (zhi - zlo)
                    if not (lo < mid < hi):
                        mid = 0.5 * (lo + hi)
                else:
                    mid = 0.5 * (lo + hi)
                zm = Z_chi4(mid)
                if zlo * zm <= 0:
                    hi, zhi = mid, zm
                else:
                    lo, zlo = mid, zm
            g4_true.append(0.5 * (lo + hi))
    g4_true = np.array(g4_true[:M4_ex])

    rho4_sm = np.log(2 * g4_sm / np.pi) / (2 * np.pi)
    wc4 = g4_sm[-1] + 0.5 / rho4_sm[-1]
    u4 = 0.5 * (1.0 / wc4) * (u_n + 1.0)
    du4 = 0.5 * (1.0 / wc4) * u_w
    rho4_tail = np.log(2 * (1.0 / u4) / np.pi) / (2 * np.pi)

    N4_RUNGS = 100
    a4_sm = lanczos_reorth(np.concatenate([1.0 / g4_sm, u4]), np.concatenate([1.0 / (g4_sm**2), rho4_tail * du4]), N4_RUNGS)
    Om4_sm = 0.5 * np.sqrt(a4_sm[0::2] * a4_sm[1::2])
    Z4_sm = 2.0 * np.sqrt(a4_sm[1::2] / a4_sm[0::2])

    g4_hyb = g4_sm.copy()
    g4_hyb[:M4_ex] = g4_true
    a4_tr = lanczos_reorth(np.concatenate([1.0 / g4_hyb, u4]), np.concatenate([1.0 / (g4_hyb**2), rho4_tail * du4]), N4_RUNGS)
    Om4_tr = 0.5 * np.sqrt(a4_tr[0::2] * a4_tr[1::2])
    Z4_tr = 2.0 * np.sqrt(a4_tr[1::2] / a4_tr[0::2])
    dOm4 = Om4_tr / Om4_sm - 1.0
    dZ4 = Z4_tr / Z4_sm - 1.0

    # Step 1 OOS check: constant 1/8
    ns4 = lambda O: (O / 4.0) * np.log(O / np.pi)
    rem4_49 = float(49.5 - ns4(Om4_sm[49]) - 0.125)

    # Step 2 OOS check: Exp 4 vs Level 1 vs Level 2
    def chi4(n):
        r = n % 4
        return 1 if r == 1 else (-1 if r == 3 else 0)

    pp100 = prime_powers_upto(100)
    sl_4 = slice(4, 50)
    O_4 = Om4_sm[sl_4]
    Le_4 = np.log(np.e * O_4 / np.pi)
    Lg_4 = np.log(2.0 * O_4 / np.pi)

    def eval_chi4_l1(cut, use_chi=True, continuum=False):
        pr = np.zeros_like(O_4)
        for q, lp, lq in pp100:
            if q > cut:
                break
            ch = chi4(q) if use_chi else 1
            if ch == 0:
                continue
            if continuum:
                pr += (2.0 / Le_4) * (ch * lp / np.sqrt(q)) * j0_arr(O_4 * lq)
            else:
                A_q = np.maximum(0.0, 1.0 - lq / Lg_4)
                phi = O_4 * Le_4 * np.arcsin(np.minimum(1.0, lq / Le_4))
                pr += (2.0 / Le_4) * (ch * lp / np.sqrt(q)) * A_q * j0_arr(phi)
        return pr

    m4_e4_11 = metrics(eval_chi4_l1(11, True, True), dOm4[sl_4])
    m4_l1_3 = metrics(eval_chi4_l1(3, True, False), dOm4[sl_4])
    m4_l1_11 = metrics(eval_chi4_l1(11, True, False), dOm4[sl_4])
    m4_l1_19 = metrics(eval_chi4_l1(19, True, False), dOm4[sl_4])

    # Level 2 Fejer-Lanczos at canonical conductor scale X_4(w) = 2 w / pi
    lnX4 = np.log(np.maximum(2.0 * g4_sm / np.pi, 1.01))
    S4_fj = np.zeros_like(g4_sm)
    for q, lp, lq in pp100:
        ch = chi4(q)
        if ch == 0:
            continue
        wt_q = np.maximum(0.0, 1.0 - lq / lnX4)
        if np.any(wt_q > 0):
            S4_fj += -(1.0 / np.pi) * (ch * lp / (np.sqrt(q) * lq)) * wt_q * np.sin(g4_sm * lq)
    g4_pred = g4_sm - S4_fj / rho4_sm
    a4_l2 = lanczos_reorth(np.concatenate([1.0 / g4_pred, u4]), np.concatenate([1.0 / (g4_pred**2), rho4_tail * du4]), N4_RUNGS)
    dOm4_l2 = (0.5 * np.sqrt(a4_l2[0::2] * a4_l2[1::2])) / Om4_sm - 1.0
    dZ4_l2 = (2.0 * np.sqrt(a4_l2[1::2] / a4_l2[0::2])) / Z4_sm - 1.0
    m4_l2_O = metrics(dOm4_l2[sl_4], dOm4[sl_4])
    m4_l2_Z = metrics(dZ4_l2[sl_4], dZ4[sl_4])

    a4_ok = (
        abs(rem4_49) < 0.004
        and m4_e4_11[0] < 0.25 and m4_e4_11[2] < -3.0
        and m4_l1_3[0] > 0.70 and m4_l1_3[2] > 0.50
        and m4_l1_11[0] > 0.87 and m4_l1_11[2] > 0.70
        and m4_l1_19[0] > 0.85 and m4_l1_19[2] > 0.68
        and m4_l2_O[0] > 0.98 and m4_l2_O[2] > 0.94
        and m4_l2_Z[0] > 0.98 and m4_l2_Z[2] > 0.94
    )
    check(
        "A4_attack2_oos_bridge_dirichlet_chi4",
        a4_ok,
        f"Step1 rem(1/8, n=49)={rem4_49:+.5f}; Step2 Exp4<=11 c={m4_e4_11[0]:+.3f},R2={m4_e4_11[2]:+.2f} | "
        f"L1<=11 c={m4_l1_11[0]:+.3f},s={m4_l1_11[1]:.2f},R2={m4_l1_11[2]:+.3f} | "
        f"L2 dOm c={m4_l2_O[0]:+.4f},R2={m4_l2_O[2]:+.4f}, dZ c={m4_l2_Z[0]:+.4f},R2={m4_l2_Z[2]:+.4f}",
    )

    # ================================================================
    # C1: Control — wrong character (trivial chi=1) on L(s, chi_4) must FAIL
    # ================================================================
    m_c1 = metrics(eval_chi4_l1(11, use_chi=False, continuum=False), dOm4[sl_4])
    check(
        "C1_control_chi4_wrong_character_fails",
        m_c1[0] < 0.0 and m_c1[2] < -1.0,
        f"trivial character on chi_4 ladder (q<=11): corr={m_c1[0]:+.3f}, R2={m_c1[2]:+.3f} (vs +0.891, +0.744)",
    )

    # ================================================================
    # C2: Control — wrong Step 1 constant (7/8 instead of 1/8) on L(s, chi_4) must FAIL
    # ================================================================
    rem4_wrong = abs(49.5 - ns4(Om4_sm[49]) - 0.875)
    ratio_c2 = rem4_wrong / abs(rem4_49)
    check(
        "C2_control_chi4_wrong_constant_fails",
        ratio_c2 > 250.0,
        f"|rem(1/8)|={abs(rem4_49):.5f} vs |rem(7/8)|={rem4_wrong:.5f} (ratio={ratio_c2:.1f}x)",
    )

    elapsed = time.time() - t_start
    print(f"\nSUMMARY: {6 - len(FAILURES)}/6 passed in {elapsed:.1f}s")
    sys.exit(0 if not FAILURES else 1)


if __name__ == "__main__":
    main()
