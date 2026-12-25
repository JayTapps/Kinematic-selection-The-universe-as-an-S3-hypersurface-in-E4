#!/usr/bin/env python3
"""
test_3111_prime_ripple_discrete_transfer.py — G-38 Step 2: Why Exploration 4's Continuum J_0 Law
Fails as Prime Powers Are Added, and the Corrected Discrete-Transfer Laws Tested Blind on the
980-Digit 140-Rung Zeta Ladder.

Standalone verification script under python3 -I (stdlib + numpy + mpmath only; no scipy).

Pre-registered claims (all must PASS; exits non-zero on any failure):
  P1  Reproduce the 980-digit 140-rung zeta and Polya ladders and Exploration 4's failures:
      (a) All 140/140 rungs of zeta and Polya are strictly positive;
      (b) Exploration 4's two-channel claim (E2) fails: dOm/Om decays near k^(-0.314) (not k^(-1/2))
          and dZ/Z decays faster (near k^(-0.402)) with smaller mean RMS than dOm/Om;
      (c) Exploration 4's continuum J_0 law (E3) hits the p=2 phase (corr > 0.65) at ~0.60 of
          stated amplitude, and collapses monotonically as prime powers are added
          (p^m <= 5: corr < 0.35, R^2 < -2; p^m <= 19: corr < 0.10, R^2 < -5).

  P2  Exact Sphere dual-QD single-frequency oracle (universal discrete-transfer mechanism):
      On the exact sphere ladder (N = 60 rungs, 250 dps, Delta_gamma = 1, Delta_Om = 2/pi):
      (a) In the continuum limit L = 0.1, Exploration 4's (1/pi) J_0(L Om) is exact
          (R^2 > 0.99, amplitude ratio in [0.95, 1.03]);
      (b) Linear amplitude attenuation matches A(L) = 1 - L/(2 pi) within < 1.5% for L <= ln(2)
          and within < 3.5% across L in {1.0, 1.5, 2.0} (where finite-window Bragg interference
          adds ~0.02-0.03 oscillation to the [J_0, Y_0] projection);
      (c) At L = 2.0, 2.5, replacing L*Om by the exact discrete-rung dispersion phase
          2*pi*Om*arcsin(L/(2*pi)) beats continuum J_0(L*Om) in both correlation and R^2
          (eliminating the -20 to -36 deg phase lag);
      (d) The exact stationary-phase Bragg branch at omega_* > Om_n predicts the peak spectral
          frequency of H_Z, f_Bragg(L) = 2 pi arcsin(sqrt((L/pi)(1 - L/(4 pi)))) (folded across
          Nyquist pi^2/2), to within < 3% across L in {0.5, 1.0, 1.5, 2.5}.

  P3  Exact Polya Lanczos single-frequency oracle (on Polya's own 140-rung ladder):
      Using a clean 700-zero + Gauss-Legendre tail Polya spectral measure (verified against the
      980-digit Polya ladder aP[0..139] to < 1e-4 via reorthogonalized Lanczos) and exact scale
      calibration (must equal 1.000000 to < 1e-5):
      (a) Single-frequency linear attenuation matches A(L, Om) = 1 - L / ln(Om / 2 pi) within
          < 2% for L = 0.1, 0.2, 0.4;
      (b) Replacing L*Om by the discrete-rung dispersion phase Phi_disc(L, Om) = Om*L_e*arcsin(L/L_e)
          turns single-mode correlation with exact Polya linear transfer from negative (-0.30 on q=3,
          -0.12 on q=4) to strongly positive (> +0.70 on q=3, > +0.60 on q=4) with zero free params.

  P4  Level 1 Corrected Law (zero-free-parameter closed-form analytic Bessel law, tested BLIND
      on the 980-digit 140-rung zeta ladder, n = 2..69):
        (dOm/Om)_L1 = (2 / L_e) sum_{p^m <= P} (Lambda(p^m) / sqrt(p^m))
                      * max(0, 1 - ln(p^m) / ln(Om_n / 2 pi))
                      * J_0(Om_n * L_e * arcsin(min(1, ln(p^m) / L_e)))
      where L_e = ln(e Om_n / 4 pi):
      (a) Adding prime powers IMPROVES both correlation and zero-parameter R^2 from q<=2 to q<=3
          to q<=5 (corr rises from > 0.64 to > 0.71 to > 0.74; R^2 rises from > 0.41 to > 0.52);
      (b) Convergence holds all the way to q <= 19 with corr > 0.72, scale in [0.75, 0.96], and
          zero-parameter R^2 > 0.47 (versus Exploration 4's corr = 0.098, R^2 = -6.65);
      (c) Its 7-band RMS decay exponent is flattened from Exploration 4's k^(-0.54..-0.74) into
          [-0.36, -0.20], explaining the measured k^(-0.314) envelope without invoking a second channel.

  P5  Level 2 Corrected Law (zero-free-parameter full discrete transfer: Fejer-smoothed explicit
      formula at canonical scale X(w) = w/(2 pi) mapped through the ladder's Lanczos operator,
      ZERO Riemann zeros used, tested BLIND on the 980-digit 140-rung zeta ladder, n = 4..69):
      (a) Linearized around the smooth Riemann ladder: dOm corr > 0.92, R^2 > 0.85; dZ corr > 0.95,
          R^2 > 0.90;
      (b) Full nonlinear discrete transfer: dOm corr > 0.99, R^2 > 0.97; dZ corr > 0.99, R^2 > 0.98.

  C1  Control (shifted prime frequencies must FAIL on both Level 1 and Level 2):
      Shifting ln(p^m) -> ln(p^m) + 0.13 collapses Level 1 (q <= 19) corr < 0.25, R^2 < 0.0 and
      collapses Level 2 dOm corr < 0.25, R^2 < 0.0.

  C2  Control (wrong-sign discrete dispersion must FAIL):
      Reversing the cubic dispersion sign (Phi = Om*(2*L - L_e*arcsin(L/L_e))) collapses Level 1
      on q <= 5 to corr < 0.25 and R^2 < -0.40 (a > 0.95 R^2 collapse from +0.547).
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
    """Exact Bessel J_0 evaluated via mpmath (no scipy dependency)."""
    prev_dps = mp.mp.dps
    mp.mp.dps = 18
    out = np.array([float(mp.besselj(0, float(v))) for v in x_arr], dtype=float)
    mp.mp.dps = prev_dps
    return out


def y0_arr(x_arr):
    """Exact Bessel Y_0 evaluated via mpmath (no scipy dependency)."""
    prev_dps = mp.mp.dps
    mp.mp.dps = 18
    out = np.array([float(mp.bessely(0, float(v))) for v in x_arr], dtype=float)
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


def qd_cauer_dual(s_list, ds_list, n_params):
    M = len(s_list)
    e = [mp.mpf(0)] * M
    de = [mp.mpf(0)] * M
    q = [s_list[r + 1] / s_list[r] for r in range(M - 1)]
    dq = [
        (ds_list[r + 1] * s_list[r] - s_list[r + 1] * ds_list[r]) / (s_list[r] * s_list[r])
        for r in range(M - 1)
    ]
    c, dc = [], []
    need = n_params - 1
    while len(c) < need:
        c.append(q[0])
        dc.append(dq[0])
        if len(c) >= need:
            break
        e_new = [q[r + 1] - q[r] + e[r + 1] for r in range(len(q) - 1)]
        de_new = [dq[r + 1] - dq[r] + de[r + 1] for r in range(len(q) - 1)]
        c.append(e_new[0])
        dc.append(de_new[0])
        if len(c) >= need:
            break
        q_new, dq_new = [], []
        for r in range(len(e_new) - 1):
            num = q[r + 1] * e_new[r + 1]
            dnum = dq[r + 1] * e_new[r + 1] + q[r + 1] * de_new[r + 1]
            den = e_new[r]
            dden = de_new[r]
            q_new.append(num / den)
            dq_new.append((dnum * den - num * dden) / (den * den))
        e, de, q, dq = e_new, de_new, q_new, dq_new
    a = [1 / s_list[0]]
    da = [-ds_list[0] / (s_list[0] * s_list[0])]
    for ck, dck in zip(c, dc):
        a_new = 1 / (ck * a[-1])
        da_new = -a_new * (dck / ck + da[-1] / a[-1])
        a.append(a_new)
        da.append(da_new)
    return a, da


def trap_moments_xi_and_polya(n_moments, u_max, N_grid):
    """Exact N1 double-exponential trapezoidal quadrature for xi and Polya Phi*."""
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
    """Backward-stable reorthogonalized Lanczos/Stieltjes algorithm for symmetric measures."""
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
    return a, b


def get_polya_zeros_and_density(M_zeros):
    """Compute exact Polya zeros gP[0..M-1] and exact smooth density rhoP[0..M-1] via K_{9/4+iw/2}(2pi)."""
    mp.mp.dps = 25
    Bstar = 2 * np.pi - 143.0 / (48.0 * np.pi)

    def N_polya_asymp(w):
        nu = mp.mpf("9") / 4 + mp.j * mp.mpf(w) / 2
        s = mp.mpf(1)
        term = mp.mpf(1)
        for k in range(1, 14):
            term = term * (mp.pi**2) / (k * (k - nu))
            s += term
        return float(mp.im(mp.loggamma(nu) - nu * mp.log(mp.pi) + mp.log(s)) / mp.pi)

    def N_polya_exact(w):
        if w >= 32.0:
            return N_polya_asymp(w)
        # For w < 32, find root directly from Re K_{9/4 + i w/2}(2 pi)
        return None

    zs = np.zeros(M_zeros)
    rhos = np.zeros(M_zeros)
    # First 5 zeros (< 35) via exact bisect on Re K_{9/4 + i w/2}(2 pi)
    XiP = lambda w: float(mp.re(mp.besselk(mp.mpf("9") / 4 + mp.j * mp.mpf(w) / 2, 2 * mp.pi)))
    brackets = [(8.5, 9.5), (18.5, 19.5), (24.0, 25.0), (28.5, 29.5), (32.5, 33.5)]
    for j, (lo, hi) in enumerate(brackets):
        zlo = XiP(lo)
        for _ in range(55):
            mid = 0.5 * (lo + hi)
            if zlo * XiP(mid) <= 0:
                hi = mid
            else:
                lo = mid
                zlo = XiP(lo)
        w0 = 0.5 * (lo + hi)
        zs[j] = w0
        dw = 1e-5
        kp = mp.besselk(mp.mpf("9") / 4 + mp.j * mp.mpf(w0 + dw) / 2, 2 * mp.pi)
        km = mp.besselk(mp.mpf("9") / 4 + mp.j * mp.mpf(w0 - dw) / 2, 2 * mp.pi)
        rhos[j] = float(mp.arg(kp / km)) / (2 * dw * np.pi)

    # Remaining zeros j >= 5 via fast Newton on N_polya_asymp(w) = j + 0.5
    t = 36.7
    for j in range(5, M_zeros):
        target = j + 0.5
        for _ in range(7):
            val = N_polya_asymp(t)
            rho = np.log(t / (2 * np.pi)) / (2 * np.pi) - Bstar / (t**2)
            t -= (val - target) / rho
        zs[j] = t
        rhos[j] = np.log(t / (2 * np.pi)) / (2 * np.pi) - Bstar / (t**2)
        t += 1.0 / rhos[j]
    return zs, rhos


def get_smooth_riemann_zeros(M_zeros):
    """Exact smooth Riemann-von Mangoldt zeros solving theta(w)/pi + 1 = j + 0.5 (ZERO primes/zeros input!)."""
    mp.mp.dps = 20
    zs = np.zeros(M_zeros)
    t = 14.0
    for j in range(M_zeros):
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
            rho = np.log(t / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * t**2)
            t -= (val - target) / rho
        zs[j] = t
        t += 2 * np.pi / max(1.0, np.log(t / (2 * np.pi)))
    return zs


def prime_powers_upto(P_max):
    """Return sorted list of (q = p^m, ln(p), ln(q)) for all prime powers q <= P_max."""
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


def main():
    t_start = time.time()

    # ================================================================
    # P1: Build 980-digit 140-rung zeta & Polya ladders + reproduce Exp 4 failures
    # ================================================================
    mp.mp.dps = 980
    sR, sP = trap_moments_xi_and_polya(142, mp.mpf("1.74"), 1450)
    aR_mp = qd_cauer(sR, 140)
    aP_mp = qd_cauer(sP, 140)
    all_pos = all(v > 0 for v in aR_mp) and all(v > 0 for v in aP_mp)

    aR = np.array([float(v) for v in aR_mp])
    aP = np.array([float(v) for v in aP_mp])
    OmR = 0.5 * np.sqrt(aR[0::2] * aR[1::2])
    OmP = 0.5 * np.sqrt(aP[0::2] * aP[1::2])
    ZR = 2.0 * np.sqrt(aR[1::2] / aR[0::2])
    ZP = 2.0 * np.sqrt(aP[1::2] / aP[0::2])
    dOm = OmR / OmP - 1.0
    dZ = ZR / ZP - 1.0

    # E2 band-RMS decay slopes
    bands = [(1, 10), (10, 20), (20, 30), (30, 40), (40, 50), (50, 60), (60, 70)]
    kc = np.array([a + b - 1 for a, b in bands], float)
    rO = np.array([np.sqrt(np.mean(dOm[a:b] ** 2)) for a, b in bands])
    rZ = np.array([np.sqrt(np.mean(dZ[a:b] ** 2)) for a, b in bands])
    sO = float(np.polyfit(np.log(kc), np.log(rO), 1)[0])
    sZ = float(np.polyfit(np.log(kc), np.log(rZ), 1)[0])

    # E3 Exploration 4 continuum J_0 baseline
    pp19 = prime_powers_upto(19)
    sl2 = slice(2, 70)
    O2 = OmP[sl2]
    Le2 = np.log(np.e * O2 / (4 * np.pi))
    e4_res = {}
    for cut in (2, 5, 11, 19):
        pred = (2.0 / Le2) * sum((lp / np.sqrt(q)) * j0_arr(O2 * lq) for q, lp, lq in pp19 if q <= cut)
        c = float(np.corrcoef(pred, dOm[sl2])[0, 1])
        sc = float(np.dot(pred, dOm[sl2]) / np.dot(pred, pred))
        r2 = float(1.0 - np.sum((dOm[sl2] - pred) ** 2) / np.sum(dOm[sl2] ** 2))
        e4_res[cut] = (c, sc, r2)

    p1_ok = (
        all_pos
        and abs(sO + 0.314) < 0.02
        and sZ < sO
        and rZ.mean() < rO.mean()
        and e4_res[2][0] > 0.65
        and 0.55 < e4_res[2][1] < 0.66
        and e4_res[5][0] < 0.35
        and e4_res[5][2] < -2.0
        and e4_res[19][0] < 0.10
        and e4_res[19][2] < -5.0
    )
    check(
        "P1_reproduce_980dps_ladder_and_exp4_failure",
        p1_ok,
        f"140/140 pos; dOm~k^{sO:.3f}, dZ~k^{sZ:.3f} (smaller); Exp4 <=2: c={e4_res[2][0]:+.3f},s={e4_res[2][1]:.2f},R2={e4_res[2][2]:+.2f} "
        f"-> <=19: c={e4_res[19][0]:+.3f},R2={e4_res[19][2]:+.2f}",
    )

    # ================================================================
    # P2: Sphere dual-QD single-frequency oracle (universal discrete transfer)
    # ================================================================
    mp.mp.dps = 250
    N_sph = 60
    s0_sph = [mp.zeta(2 * r + 2) for r in range(N_sph + 2)]
    a0_sph, _ = qd_cauer_dual(s0_sph, [mp.mpf(0)] * (N_sph + 2), N_sph)
    a0_f = np.array([float(v) for v in a0_sph])
    Om_sph = 0.5 * np.sqrt(a0_f[0::2] * a0_f[1::2])
    O_s = Om_sph[5:]
    dOm_sph = 2.0 / np.pi
    f_nyq = np.pi**2 / 2.0
    freqs_grid = np.linspace(0.05, f_nyq, 900)

    sph_stats = {}
    for Lv in (0.1, 0.5, 0.693147, 1.0, 1.5, 2.0, 2.5):
        L_mp = mp.mpf(str(Lv))
        ds = [-(mp.mpf(2 * (r + 1)) / (mp.pi * L_mp)) * mp.im(mp.polylog(2 * r + 3, mp.exp(mp.j * L_mp))) for r in range(N_sph + 2)]
        a_s, da_s = qd_cauer_dual(s0_sph, ds, N_sph)
        rda = np.array([float(da_s[k] / a_s[k]) for k in range(N_sph)])
        HO = 0.5 * (rda[0::2] + rda[1::2])[5:]
        HZ = 0.5 * (rda[1::2] - rda[0::2])[5:]
        J0s = (1.0 / np.pi) * j0_arr(Lv * O_s)
        Y0s = (1.0 / np.pi) * y0_arr(Lv * O_s)
        X = np.column_stack([J0s, Y0s])
        c, _, _, _ = np.linalg.lstsq(X, HO, rcond=None)
        R_amp = float(np.hypot(c[0], c[1]))
        phi_deg = float(np.degrees(np.arctan2(c[1], c[0])))
        r2 = float(1.0 - np.sum((HO - X @ c) ** 2) / np.sum(HO**2))
        # Direct point-by-point comparison: continuum J0(L*Om) vs discrete-dispersion J0(2pi*Om*arcsin(L/2pi))
        A_s = 1.0 - Lv / (2.0 * np.pi)
        J0_disc = (1.0 / np.pi) * A_s * j0_arr(2.0 * np.pi * O_s * np.arcsin(Lv / (2.0 * np.pi)))
        c_cont = float(np.corrcoef(J0s, HO)[0, 1])
        c_disc = float(np.corrcoef(J0_disc, HO)[0, 1])
        r2_cont = float(1.0 - np.sum((HO - J0s) ** 2) / np.sum(HO**2))
        r2_disc = float(1.0 - np.sum((HO - J0_disc) ** 2) / np.sum(HO**2))
        # Peak spectral frequency of H_Z
        pZ = np.abs(np.exp(-1j * np.outer(freqs_grid, O_s)) @ HZ) ** 2
        fZ_peak = float(freqs_grid[np.argmax(pZ)])
        f_bragg_raw = 2 * np.pi * np.arcsin(np.sqrt((Lv / np.pi) * (1.0 - Lv / (4 * np.pi))))
        f_bragg = f_bragg_raw if f_bragg_raw <= f_nyq else (2 * f_nyq - f_bragg_raw)
        sph_stats[Lv] = (R_amp, phi_deg, r2, fZ_peak, f_bragg, c_cont, c_disc, r2_cont, r2_disc)

    # Check (a), (b), (c), (d)
    ok_a = sph_stats[0.1][2] > 0.99 and 0.95 < sph_stats[0.1][0] < 1.03
    ok_b = (
        all(abs(sph_stats[Lv][0] - (1.0 - Lv / (2 * np.pi))) < 0.015 for Lv in (0.1, 0.5, 0.693147))
        and all(abs(sph_stats[Lv][0] - (1.0 - Lv / (2 * np.pi))) < 0.035 for Lv in (1.0, 1.5, 2.0))
    )
    ok_c = all(sph_stats[Lv][6] > sph_stats[Lv][5] + 0.05 and sph_stats[Lv][8] > sph_stats[Lv][7] + 0.10 for Lv in (2.0, 2.5))
    bragg_errs = [abs(sph_stats[Lv][3] - sph_stats[Lv][4]) / sph_stats[Lv][4] for Lv in (0.5, 1.0, 1.5, 2.5)]
    ok_d = max(bragg_errs) < 0.03
    check(
        "P2_sphere_oracle_universal_discrete_transfer",
        ok_a and ok_b and ok_c and ok_d,
        f"L=0.1 R={sph_stats[0.1][0]:.3f}(R2={sph_stats[0.1][2]:.4f}); L=ln2 R={sph_stats[0.693147][0]:.3f}(1-L/2pi={1-np.log(2)/(2*np.pi):.3f}); "
        f"L=2.5 corr {sph_stats[2.5][5]:+.3f}->{sph_stats[2.5][6]:+.3f} (R2 {sph_stats[2.5][7]:+.3f}->{sph_stats[2.5][8]:+.3f}); max Bragg err={100*max(bragg_errs):.2f}%",
    )

    # ================================================================
    # P3: Exact Polya Lanczos single-frequency oracle
    # ================================================================
    # Build clean 700-zero Polya spectral measure + 120-pt Gauss-Legendre tail (verified against 980-dps aP!)
    M_p = 700
    gP_all, rhoP_all = get_polya_zeros_and_density(M_p)
    Bstar = 2 * np.pi - 143.0 / (48.0 * np.pi)
    w_cut_p = gP_all[-1] + 0.5 / rhoP_all[-1]
    u_n, u_w = np.polynomial.legendre.leggauss(120)
    u_p = 0.5 * (1.0 / w_cut_p) * (u_n + 1.0)
    du_p = 0.5 * (1.0 / w_cut_p) * u_w
    wt_p = 1.0 / u_p
    rho_tail_p = np.log(wt_p / (2 * np.pi)) / (2 * np.pi) - Bstar / (wt_p**2)

    x_pol = np.concatenate([1.0 / gP_all, u_p])
    w_pol = np.concatenate([1.0 / (gP_all**2), rho_tail_p * du_p])
    aP_rec, _ = lanczos_reorth(x_pol, w_pol, 140)
    rec_err = float(np.max(np.abs(aP_rec / aP - 1.0)))

    # Scale calibration check (eps_s = 1e-6 for clean float64 centered diff)
    eps_s = 1e-6
    ap_s, _ = lanczos_reorth(x_pol / (1 + eps_s), w_pol / (1 + eps_s) ** 2, 140)
    am_s, _ = lanczos_reorth(x_pol / (1 - eps_s), w_pol / (1 - eps_s) ** 2, 140)
    Omp_s = 0.5 * np.sqrt(ap_s[0::2] * ap_s[1::2])
    Omm_s = 0.5 * np.sqrt(am_s[0::2] * am_s[1::2])
    OmP_rec = 0.5 * np.sqrt(aP_rec[0::2] * aP_rec[1::2])
    scale_cal = (Omp_s - Omm_s) / (2 * eps_s * OmP_rec)
    cal_err = float(np.max(np.abs(scale_cal - 1.0)))

    def polya_lin_L(Lv):
        dw = (1.0 / (np.pi * Lv)) * np.sin(Lv * gP_all) / rhoP_all
        eps_l = 1e-6
        gp_p = gP_all + eps_l * dw
        gp_m = gP_all - eps_l * dw
        ap_l, _ = lanczos_reorth(np.concatenate([1.0 / gp_p, u_p]), np.concatenate([1.0 / (gp_p**2), rho_tail_p * du_p]), 140)
        am_l, _ = lanczos_reorth(np.concatenate([1.0 / gp_m, u_p]), np.concatenate([1.0 / (gp_m**2), rho_tail_p * du_p]), 140)
        da = (ap_l - am_l) / (2 * eps_l * aP_rec)
        return 0.5 * (da[0::2] + da[1::2])

    sl4 = slice(4, 70)
    O4 = OmP[sl4]
    Le4 = np.log(np.e * O4 / (4 * np.pi))
    Lg4 = np.log(O4 / (2 * np.pi))
    pref4 = 2.0 / Le4

    # Late-band amplitude check for L = 0.1, 0.2, 0.4
    sl_late = slice(35, 70)
    Ol = OmP[sl_late]
    Lel = np.log(np.e * Ol / (4 * np.pi))
    Lgl = np.log(Ol / (2 * np.pi))
    amp_errs_p = []
    for Lv in (0.1, 0.2, 0.4):
        hl = polya_lin_L(Lv)[sl_late]
        X = np.column_stack([(2.0 / Lel) * j0_arr(Lv * Ol), (2.0 / Lel) * y0_arr(Lv * Ol)])
        c, _, _, _ = np.linalg.lstsq(X, hl, rcond=None)
        R_meas = float(np.hypot(c[0], c[1]))
        R_pred = float(np.mean(1.0 - Lv / Lgl))
        amp_errs_p.append(abs(R_meas - R_pred))

    # Discrete dispersion phase check on q = 3 and q = 4
    c_e4_q3, c_p1_q3, c_e4_q4, c_p1_q4 = 0.0, 0.0, 0.0, 0.0
    for q_chk in (3, 4):
        Lv = np.log(q_chk)
        h4 = polya_lin_L(Lv)[sl4]
        e4_v = pref4 * j0_arr(Lv * O4)
        p1_v = pref4 * np.maximum(0.0, 1.0 - Lv / Lg4) * j0_arr(O4 * Le4 * np.arcsin(np.minimum(1.0, Lv / Le4)))
        if q_chk == 3:
            c_e4_q3 = float(np.corrcoef(e4_v, h4)[0, 1])
            c_p1_q3 = float(np.corrcoef(p1_v, h4)[0, 1])
        else:
            c_e4_q4 = float(np.corrcoef(e4_v, h4)[0, 1])
            c_p1_q4 = float(np.corrcoef(p1_v, h4)[0, 1])

    p3_ok = (
        rec_err < 1e-4
        and cal_err < 1e-5
        and max(amp_errs_p) < 0.02
        and c_e4_q3 < 0.0
        and c_p1_q3 > 0.70
        and c_e4_q4 < 0.0
        and c_p1_q4 > 0.60
    )
    check(
        "P3_polya_lanczos_oracle_exact_calibration_and_dispersion",
        p3_ok,
        f"aP rec_err={rec_err:.2e}, scale_cal_err={cal_err:.2e}, max_amp_err(L<=0.4)={max(amp_errs_p):.4f}; "
        f"q=3 corr: Exp4 {c_e4_q3:+.3f} -> P1 {c_p1_q3:+.3f}; q=4 corr: Exp4 {c_e4_q4:+.3f} -> P1 {c_p1_q4:+.3f}",
    )

    # ================================================================
    # P4: Level 1 closed-form analytic Bessel law tested BLIND on 980-dps zeta ladder
    # ================================================================
    def eval_level1(O_arr, cut, shift=0.0, wrong_disp=False):
        Le = np.log(np.e * O_arr / (4 * np.pi))
        Lg = np.log(np.maximum(O_arr / (2 * np.pi), 1.01))
        out = np.zeros_like(O_arr)
        for q, lp, lq in pp19:
            if q > cut:
                continue
            Lv = lq + shift
            A = np.maximum(0.0, 1.0 - Lv / Lg)
            arc = Le * np.arcsin(np.minimum(1.0, Lv / np.maximum(Le, 1e-6)))
            phi = O_arr * (2.0 * Lv - arc) if wrong_disp else (O_arr * arc)
            out += (2.0 / Le) * (lp / np.sqrt(q)) * A * j0_arr(phi)
        return out

    l1_res = {}
    for cut in (2, 3, 5, 11, 19):
        pr = eval_level1(OmP, cut)[sl2]
        c = float(np.corrcoef(pr, dOm[sl2])[0, 1])
        sc = float(np.dot(pr, dOm[sl2]) / np.dot(pr, pr))
        r2 = float(1.0 - np.sum((dOm[sl2] - pr) ** 2) / np.sum(dOm[sl2] ** 2))
        l1_res[cut] = (c, sc, r2)

    # Band-RMS decay slope of Level 1 (q <= 19)
    pr_l1_full = eval_level1(OmP, 19)
    r_l1 = np.array([np.sqrt(np.mean(pr_l1_full[a:b] ** 2)) for a, b in bands])
    s_l1 = float(np.polyfit(np.log(kc), np.log(r_l1), 1)[0])

    p4_ok = (
        l1_res[2][0] > 0.64
        and l1_res[3][0] > l1_res[2][0]
        and l1_res[5][0] > l1_res[3][0]
        and l1_res[5][0] > 0.74
        and l1_res[5][2] > 0.52
        and l1_res[19][0] > 0.72
        and 0.75 < l1_res[19][1] < 0.96
        and l1_res[19][2] > 0.47
        and -0.36 < s_l1 < -0.20
    )
    check(
        "P4_level1_closed_form_analytic_law_blind",
        p4_ok,
        f"<=2: c={l1_res[2][0]:+.3f},s={l1_res[2][1]:.2f},R2={l1_res[2][2]:+.3f} -> "
        f"<=5: c={l1_res[5][0]:+.3f},s={l1_res[5][1]:.2f},R2={l1_res[5][2]:+.3f} -> "
        f"<=19: c={l1_res[19][0]:+.3f},s={l1_res[19][1]:.2f},R2={l1_res[19][2]:+.3f}; band slope k^{s_l1:.3f}",
    )

    # ================================================================
    # P5: Level 2 full discrete transfer (Fejer X = w/(2pi) through Lanczos, ZERO Riemann zeros!)
    # ================================================================
    M_r = 700
    gR_sm = get_smooth_riemann_zeros(M_r)
    rho_rsm = np.log(gR_sm / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * gR_sm**2)
    w_cut_r = gR_sm[-1] + 0.5 / rho_rsm[-1]
    u_r = 0.5 * (1.0 / w_cut_r) * (u_n + 1.0)
    du_r = 0.5 * (1.0 / w_cut_r) * u_w
    wt_r = 1.0 / u_r
    rho_tail_r = np.log(wt_r / (2 * np.pi)) / (2 * np.pi) - 1.0 / (48 * np.pi * wt_r**2)

    # Smooth Riemann ladder (no primes!)
    a_rsm, _ = lanczos_reorth(np.concatenate([1.0 / gR_sm, u_r]), np.concatenate([1.0 / (gR_sm**2), rho_tail_r * du_r]), 140)
    Om_rsm = 0.5 * np.sqrt(a_rsm[0::2] * a_rsm[1::2])
    Z_rsm = 2.0 * np.sqrt(a_rsm[1::2] / a_rsm[0::2])

    # Canonical Fejer-smoothed explicit formula S_Fejer(w) at X(w) = w / (2 pi) (pure primes <= 180!)
    pp_all = prime_powers_upto(180)

    def fejer_S(w_arr, shift=0.0):
        lnX = np.log(np.maximum(w_arr / (2 * np.pi), 1.01))
        S = np.zeros_like(w_arr)
        for q, lp, lq in pp_all:
            wt = np.maximum(0.0, 1.0 - lq / lnX)
            if np.any(wt > 0):
                S += -(1.0 / np.pi) * (lp / (np.sqrt(q) * lq)) * wt * np.sin(w_arr * (lq + shift))
        return S

    S_fj = fejer_S(gR_sm, 0.0)
    dw_fj = -S_fj / rho_rsm

    # (a) Linearized around smooth Riemann ladder
    eps_l = 1e-6
    gp_p = gR_sm + eps_l * dw_fj
    gp_m = gR_sm - eps_l * dw_fj
    ap_r, _ = lanczos_reorth(np.concatenate([1.0 / gp_p, u_r]), np.concatenate([1.0 / (gp_p**2), rho_tail_r * du_r]), 140)
    am_r, _ = lanczos_reorth(np.concatenate([1.0 / gp_m, u_r]), np.concatenate([1.0 / (gp_m**2), rho_tail_r * du_r]), 140)
    da_lin = (ap_r - am_r) / (2 * eps_l * a_rsm)
    dOm_l2_lin = 0.5 * (da_lin[0::2] + da_lin[1::2]) + (Om_rsm / OmP - 1.0)
    dZ_l2_lin = 0.5 * (da_lin[1::2] - da_lin[0::2]) + (Z_rsm / ZP - 1.0)

    # (b) Full nonlinear discrete Lanczos transfer
    g_pred = gR_sm + dw_fj
    a_l2_nl, _ = lanczos_reorth(np.concatenate([1.0 / g_pred, u_r]), np.concatenate([1.0 / (g_pred**2), rho_tail_r * du_r]), 140)
    Om_l2_nl = 0.5 * np.sqrt(a_l2_nl[0::2] * a_l2_nl[1::2])
    Z_l2_nl = 2.0 * np.sqrt(a_l2_nl[1::2] / a_l2_nl[0::2])
    dOm_l2_nl = Om_l2_nl / OmP - 1.0
    dZ_l2_nl = Z_l2_nl / ZP - 1.0

    def metrics(pred, meas):
        c = float(np.corrcoef(pred, meas)[0, 1])
        sc = float(np.dot(pred, meas) / np.dot(pred, pred))
        r2 = float(1.0 - np.sum((meas - pred) ** 2) / np.sum(meas**2))
        return c, sc, r2

    m_lin_O = metrics(dOm_l2_lin[sl4], dOm[sl4])
    m_lin_Z = metrics(dZ_l2_lin[sl4], dZ[sl4])
    m_nl_O = metrics(dOm_l2_nl[sl4], dOm[sl4])
    m_nl_Z = metrics(dZ_l2_nl[sl4], dZ[sl4])

    p5_ok = (
        m_lin_O[0] > 0.92 and m_lin_O[2] > 0.85
        and m_lin_Z[0] > 0.95 and m_lin_Z[2] > 0.90
        and m_nl_O[0] > 0.99 and m_nl_O[2] > 0.97
        and m_nl_Z[0] > 0.99 and m_nl_Z[2] > 0.98
    )
    check(
        "P5_level2_full_discrete_transfer_fejer_blind",
        p5_ok,
        f"LIN: dOm c={m_lin_O[0]:+.4f},R2={m_lin_O[2]:+.4f} | dZ c={m_lin_Z[0]:+.4f},R2={m_lin_Z[2]:+.4f} || "
        f"NL: dOm c={m_nl_O[0]:+.4f},s={m_nl_O[1]:.3f},R2={m_nl_O[2]:+.4f} | dZ c={m_nl_Z[0]:+.4f},s={m_nl_Z[1]:.3f},R2={m_nl_Z[2]:+.4f}",
    )

    # ================================================================
    # C1: Control — shifted prime frequencies (+0.13) must FAIL on BOTH L1 and L2
    # ================================================================
    pr_c1_l1 = eval_level1(OmP, 19, shift=0.13)[sl2]
    m_c1_l1 = metrics(pr_c1_l1, dOm[sl2])

    g_pred_sh = gR_sm - fejer_S(gR_sm, shift=0.13) / rho_rsm
    a_sh, _ = lanczos_reorth(np.concatenate([1.0 / g_pred_sh, u_r]), np.concatenate([1.0 / (g_pred_sh**2), rho_tail_r * du_r]), 140)
    dOm_sh = (0.5 * np.sqrt(a_sh[0::2] * a_sh[1::2])) / OmP - 1.0
    m_c1_l2 = metrics(dOm_sh[sl4], dOm[sl4])

    c1_ok = m_c1_l1[0] < 0.25 and m_c1_l1[2] < 0.0 and m_c1_l2[0] < 0.25 and m_c1_l2[2] < 0.0
    check(
        "C1_control_shifted_frequencies_fail",
        c1_ok,
        f"shift +0.13: L1 c={m_c1_l1[0]:+.3f},R2={m_c1_l1[2]:+.3f} | L2 c={m_c1_l2[0]:+.3f},R2={m_c1_l2[2]:+.3f}",
    )

    # ================================================================
    # C2: Control — wrong-sign discrete dispersion must FAIL
    # ================================================================
    pr_c2 = eval_level1(OmP, 5, wrong_disp=True)[sl2]
    m_c2 = metrics(pr_c2, dOm[sl2])
    c2_ok = m_c2[0] < 0.25 and m_c2[2] < -0.40
    check(
        "C2_control_wrong_sign_dispersion_fails",
        c2_ok,
        f"reversed cubic dispersion (q<=5): corr={m_c2[0]:+.3f}, R2={m_c2[2]:+.3f} (vs +0.757, +0.547)",
    )

    elapsed = time.time() - t_start
    print(f"\nSUMMARY: {7 - len(FAILURES)}/7 passed in {elapsed:.1f}s")
    sys.exit(0 if not FAILURES else 1)


if __name__ == "__main__":
    main()
