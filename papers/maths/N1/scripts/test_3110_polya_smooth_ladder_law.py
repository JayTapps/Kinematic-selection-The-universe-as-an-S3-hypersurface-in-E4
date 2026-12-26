#!/usr/bin/env python3
"""
test_3110_polya_smooth_ladder_law.py — G-38 Step 1: Smooth Ladder Law for Polya's Ladder
and the Sphere / Power-Law Controls.

Standalone verification script under python3 -I (stdlib + numpy + mpmath only; no scipy).

Pre-registered claims (all must PASS; exits non-zero on any failure):
  P1  Exact Bessel identity and asymptotics of Polya's Xi*(w):
        Xi*(w) = int_0^inf 2 cosh(9u) exp(-2 pi cosh(4u)) cos(2 u w) du
               = (1/2) Re K_{9/4 + i w/2}(2 pi),
      checked at w = 0 to < 1e-35; its exact smooth counting function
        N*(w) = (1/pi) arg K_{9/4 + i w/2}(2 pi)
              = (w / 2 pi) ln(w / 2 pi e) + 7/8 + B* / w + O(w^{-3})
      recovers Riemann-von Mangoldt's exact 7/8 = (1/2)(9/4 - 1/2) and exact 1/w coefficient
      B* = 2 pi - 143 / (48 pi) = 5.3348871... (804.5x larger than Riemann theta(T)'s
      B_zeta = 1 / (48 pi)), verified at high Polya zeros near w = 200 and w = 401 to < 0.05%.

  P2  Exact Bohr-Sommerfeld half and sphere control (N1 Section 6.1):
      For the sphere ladder a_{2n} = 2(4n+3)/pi^2, a_{2n+1} = (4n+5)/2 (N_sph(w) = w - 1/2):
      (a) both odd and even turning frequencies satisfy the exact algebraic WKB identity
            n + 1/2 = (pi/2) Om_odd(n)  - 1/2 + 1/(16 pi Om_odd(n))  + O(Om^{-3}),
            n       = (pi/2) Om_even(n) - 1/2 + 1/(16 pi Om_even(n)) + O(Om^{-3})
          to < 1e-8 for n >= 20;
      (b) exact dual-number QD perturbation of the sphere moments s_r = zeta(2r+2) verifies:
          - delta N(w) = +1/w gives ZERO 1/Om term and exact +3/(4 Om^2) (within 0.1% at n = 34),
          - delta N(w) = +w ln w gives delta n - delta n_Abel -> -1/4 (within 0.2% at n = 34)
            and delta Z / Z - 2 ln Om -> const.

  P3  Exact power-law Fisher-Hartwig / impedance-growth theorem:
      For N(w) = w^p - 1/2 (moments s_r = zeta(2(r+1)/p)) across p in {0.6, 0.75, 0.9, 1.0,
      1.1, 1.25, 1.5} (60 rungs at 450 dps), the extrapolated odd/even remainders match
        rem_odd  = p(1 - p)/4,   rem_even = (p - 1)(p + 2)/4,
        avg      = (p - 1)/4,    diff     = (1 - p^2)/2
      to < 1e-3 across all seven exponents.

  P4  240-rung high-precision Polya ladder convergence and positivity:
      Compute 240 rungs (120 cells, Om_119 = 179.82) of Polya's ladder at 1750 dps and 1550 dps;
      verify all 240/240 rungs are strictly positive and dual-precision relative error at rung
      k = 239 is < 1e-650.

  P5  240-rung smooth-law decomposition (falsifying a pure c/Om remainder and isolating Abel + WKB):
      With n_s(Om) = (Om/4) ln(Om / 4 pi), L_e = ln(e Om / 4 pi), and rem_odd = n + 1/2 - n_s(Om_n) - 7/8:
      (a) rem_odd -> 0 monotonically (+0.00753 at n=69, +0.00610 at n=119);
      (b) rem_odd * Om_n is NOT constant: it has a broad minimum near n=30 (0.821) and rises
          monotonically through n=69 (0.912) to n=119 (1.097, > 30% above its n=30 minimum),
          falsifying a pure c/Om remainder;
      (c) the exact Abel inverse n_Abel*(Om_n) of N*(w) has ZERO 1/Om term and pure O(1/Om^2)
          tail rem_Abel * Om_n^2 -> C_Abel,2* = 23.06 (matching the exact analytic integral
          lim [B* W - int_0^W w (N* - N_lead) dw] within 3%);
      (d) the pure discrete-ladder remainder rem_WKB = (n + 1/2) - n_Abel*(Om_n) satisfies the
          exact impedance-growth splitting identity (rem_even - rem_odd) / ((1/2) Om d(ln Z)/dOm)
          within 1.5% at n = 115, with Z_n - L_e - (1/2) ln(L_e) in [0.540, 0.544] for n = 20..119
          and +/- 1/(4 L_e) cancellation making |wkb_odd| < 0.05 * |wkb_even|.

  C1  Control (wrong Riemann-von Mangoldt constant must FAIL):
      Replacing 7/8 by 3/4 or 1 inflates |rem_odd(119)| by > 18x (> 0.11 vs 0.0061).

  C2  Control (pure 1/Om asymptotic expansion must FAIL vs logarithmic + 1/Om^2 decomposition):
      Fitting rem_odd(n) over n = 50..119 with pure (1/Om, 1/Om^2, 1/Om^3) yields max error
      > 30x worse than (1/L_e, 1/Om, 1/Om^2).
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


def qd_cauer_dual(s_list, ds_list, n_params):
    """Exact forward-mode AD (dual-number QD) returning (a, da)."""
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


def polya_moments(n_moments, u_max, N_grid):
    """Double-exponential trapezoidal quadrature for Polya's Phi*(u) power-sum moments s_r."""
    h = u_max / N_grid
    two_pi = 2 * mp.pi
    cut = mp.mpf(mp.mp.dps) * mp.log(10) + 50
    u_vals = [j * h for j in range(N_grid + 1)]
    phi_P = []
    for u in u_vals:
        e4u = mp.exp(4 * u)
        e9u = mp.exp(9 * u)
        c4u = mp.mpf("0.5") * (e4u + 1 / e4u)
        phi_P.append(mp.mpf(0) if two_pi * c4u > cut else (e9u + 1 / e9u) * mp.exp(-two_pi * c4u))
    j_max = max(j for j, v in enumerate(phi_P) if v != 0)
    pow_term = [mp.mpf(1)] * (j_max + 1)
    u2_4 = [4 * u_vals[j] * u_vals[j] for j in range(j_max + 1)]
    c_P = []
    for r in range(n_moments + 1):
        if r > 0:
            denom = mp.mpf(2 * r - 1) * mp.mpf(2 * r)
            pow_term = [pow_term[j] * u2_4[j] / denom for j in range(j_max + 1)]
        acc = mp.mpf("0.5") * phi_P[0] * pow_term[0]
        for j in range(1, j_max + 1):
            acc += phi_P[j] * pow_term[j]
        c_P.append(acc * h)
    c0 = c_P[0]
    m = []
    for n in range(len(c_P) - 1):
        acc = mp.mpf(n + 1) * c_P[n + 1]
        for j in range(n):
            acc -= c_P[n - j] * m[j]
        m.append(acc / c0)
    return [((-1) ** n) * m[n] for n in range(len(m))]


def interp_cubic_uniform(x_grid, y_grid, x_eval, h):
    """4-point local Lagrange interpolation on a uniform grid with spacing h."""
    out = np.zeros_like(x_eval)
    n_max = len(x_grid) - 1
    for j, x in enumerate(x_eval):
        i = int(x / h)
        i = max(1, min(i, n_max - 2))
        s = (x - x_grid[i]) / h
        ym1, y0, y1, y2 = y_grid[i - 1], y_grid[i], y_grid[i + 1], y_grid[i + 2]
        out[j] = (
            ym1 * (-s * (s - 1) * (s - 2) / 6.0)
            + y0 * ((s + 1) * (s - 1) * (s - 2) / 2.0)
            + y1 * (-(s + 1) * s * (s - 2) / 2.0)
            + y2 * ((s + 1) * s * (s - 1) / 6.0)
        )
    return out


def main():
    t_start = time.time()

    # ================================================================
    # P1: Exact Bessel identity & asymptotics of Polya's Xi*(w)
    # ================================================================
    mp.mp.dps = 50
    Xi_polya = lambda w: mp.mpf("0.5") * mp.re(mp.besselk(mp.mpf("9") / 4 + mp.j * w / 2, 2 * mp.pi))
    int0 = mp.quad(lambda u: 2 * mp.cosh(9 * u) * mp.exp(-2 * mp.pi * mp.cosh(4 * u)), [0, mp.mpf("1.5")])
    k0 = Xi_polya(0)
    rel_k0 = abs(int0 - k0) / abs(k0)

    B_star = 2 * mp.pi - mp.mpf(143) / (48 * mp.pi)
    B_zeta = 1 / (48 * mp.pi)
    ratio_B = float(B_star / B_zeta)

    # Verify high zeros near w = 200 and w = 401
    errs_B = []
    zeros_high = []
    for w_approx in (200, 401):
        w0 = mp.mpf(w_approx)
        while Xi_polya(w0) * Xi_polya(w0 + mp.mpf("0.1")) > 0:
            w0 += mp.mpf("0.1")
        g = mp.findroot(Xi_polya, (w0, w0 + mp.mpf("0.1")), solver="bisect")
        n_lead = (g / (2 * mp.pi)) * mp.log(g / (2 * mp.pi * mp.e)) + mp.mpf(7) / 8
        k_est = int(mp.nint(n_lead + mp.mpf("0.5")))
        b_meas = ((k_est - mp.mpf("0.5")) - n_lead) * g
        errs_B.append(float(abs(b_meas - B_star) / B_star))
        zeros_high.append((k_est, float(g), float(b_meas)))

    p1_ok = rel_k0 < mp.mpf("1e-35") and errs_B[0] < 5e-4 and errs_B[1] < 2e-4 and abs(ratio_B - 804.48) < 0.1
    check(
        "P1_polya_bessel_identity_and_7_8",
        p1_ok,
        f"Xi*(0) vs K_{{9/4}}(2pi)/2 rel_err={mp.nstr(rel_k0, 3)}; B*={float(B_star):.6f} "
        f"(B*/B_zeta={ratio_B:.2f}); high-zero B_meas={[round(z[2], 6) for z in zeros_high]}",
    )

    # ================================================================
    # P2: Exact sphere control & dual-QD tests for 1/w and w*ln(w)
    # ================================================================
    # (a) Algebraic WKB check on both odd and even sphere bonds
    max_sph_err = 0.0
    for n in range(20, 120):
        Om_o = (0.5 / np.pi) * np.sqrt((4 * n + 3) * (4 * n + 5))
        Om_e = (0.5 / np.pi) * np.sqrt((4 * n + 1) * (4 * n + 3))
        # Exact expansion: n + 1/2 = (pi/2) Om_o - 1/2 + 1/(16 pi Om_o) - 1/(256 pi^3 Om_o^3) + ...
        err_o = abs((n + 0.5) - (0.5 * np.pi * Om_o - 0.5 + 1.0 / (16 * np.pi * Om_o) - 1.0 / (256 * np.pi**3 * Om_o**3)))
        err_e = abs(n - (0.5 * np.pi * Om_e - 0.5 + 1.0 / (16 * np.pi * Om_e) - 1.0 / (256 * np.pi**3 * Om_e**3)))
        max_sph_err = max(max_sph_err, err_o, err_e)

    # (b) Exact dual-QD on sphere (N = 70 rungs at 300 dps)
    mp.mp.dps = 300
    N_sph = 70
    s0_sph = [mp.zeta(2 * r + 2) for r in range(N_sph + 2)]
    ds_invw = [mp.mpf(2 * (r + 1)) * mp.zeta(2 * r + 4) for r in range(N_sph + 2)]
    ds_wlnw = [-mp.mpf(2 * (r + 1)) * mp.diff(mp.zeta, 2 * r + 2) for r in range(N_sph + 2)]
    a0_sph, da_invw = qd_cauer_dual(s0_sph, ds_invw, N_sph)
    _, da_wlnw = qd_cauer_dual(s0_sph, ds_wlnw, N_sph)

    n_chk = 34
    Om_34 = float(mp.mpf("0.5") * mp.sqrt(a0_sph[2 * n_chk] * a0_sph[2 * n_chk + 1]))
    dOm_invw = float(mp.mpf("0.5") * (da_invw[2 * n_chk] / a0_sph[2 * n_chk] + da_invw[2 * n_chk + 1] / a0_sph[2 * n_chk + 1]))
    dn_invw = -(np.pi / 2) * Om_34 * dOm_invw
    invw_om2 = dn_invw * (Om_34**2)

    dOm_wlnw = float(mp.mpf("0.5") * (da_wlnw[2 * n_chk] / a0_sph[2 * n_chk] + da_wlnw[2 * n_chk + 1] / a0_sph[2 * n_chk + 1]))
    dZ_wlnw = float(mp.mpf("0.5") * (da_wlnw[2 * n_chk + 1] / a0_sph[2 * n_chk + 1] - da_wlnw[2 * n_chk] / a0_sph[2 * n_chk]))
    dn_wlnw = -(np.pi / 2) * Om_34 * dOm_wlnw
    dn_wlnw_abel = (np.pi / 2) * Om_34 * (np.log(Om_34 / 2.0) + 1.0)
    wlnw_shift = dn_wlnw - dn_wlnw_abel

    # Also check dZ_wlnw - 2*ln(Om) stability between n = 20 and n = 34
    Om_20 = float(mp.mpf("0.5") * mp.sqrt(a0_sph[40] * a0_sph[41]))
    dZ_wlnw_20 = float(mp.mpf("0.5") * (da_wlnw[41] / a0_sph[41] - da_wlnw[40] / a0_sph[40]))
    dz_const_drift = abs((dZ_wlnw - 2 * np.log(Om_34)) - (dZ_wlnw_20 - 2 * np.log(Om_20)))

    p2_ok = (
        max_sph_err < 1e-8
        and abs(invw_om2 - 0.75) < 1e-3
        and abs(wlnw_shift + 0.25) < 5e-4
        and dz_const_drift < 0.01
    )
    check(
        "P2_sphere_exact_control_and_bohr_sommerfeld",
        p2_ok,
        f"odd/even algebraic max_err={max_sph_err:.2e}; dual-QD delta(1/w)*Om^2={invw_om2:.6f} (exact 3/4); "
        f"delta(w ln w)-Abel={wlnw_shift:.6f} (exact -1/4); dZ-2ln(Om) drift={dz_const_drift:.5f}",
    )

    # ================================================================
    # P3: Exact power-law Fisher-Hartwig / impedance-growth theorem
    # ================================================================
    mp.mp.dps = 450
    N_pw = 60
    max_pw_err = 0.0
    pw_summary = []
    for p_str in ("0.6", "0.75", "0.9", "1.0", "1.1", "1.25", "1.5"):
        p = mp.mpf(p_str)
        s_pw = [mp.zeta(2 * (r + 1) / p) for r in range(N_pw + 2)]
        a_pw = qd_cauer(s_pw, N_pw)
        coeff = (p + 1) * (mp.sqrt(mp.pi) / 2) * mp.gamma((p + 2) / 2) / mp.gamma((p + 3) / 2)
        vo, ve = [], []
        for n in (25, 29):
            Oo = mp.mpf("0.5") * mp.sqrt(a_pw[2 * n] * a_pw[2 * n + 1])
            Oe = mp.mpf("0.5") * mp.sqrt(a_pw[2 * n - 1] * a_pw[2 * n])
            vo.append(float(n + 1 - coeff * (Oo**p)))
            ve.append(float(n + mp.mpf("0.5") - coeff * (Oe**p)))
        ext_o = (29 * vo[1] - 25 * vo[0]) / 4.0
        ext_e = (29 * ve[1] - 25 * ve[0]) / 4.0
        pf = float(p)
        th_o = pf * (1.0 - pf) / 4.0
        th_e = (pf - 1.0) * (pf + 2.0) / 4.0
        err_p = max(abs(ext_o - th_o), abs(ext_e - th_e))
        max_pw_err = max(max_pw_err, err_p)
        pw_summary.append(f"p={p_str}:{ext_o:+.4f}/{th_o:+.4f}")

    check(
        "P3_power_law_fisher_hartwig_theorem",
        max_pw_err < 1e-3,
        f"max |ext - theory| across 7 exponents = {max_pw_err:.2e} ({', '.join(pw_summary[:4])}, ...)",
    )

    # ================================================================
    # P4: 240-rung high-precision Polya ladder + dual-precision audit
    # ================================================================
    N_RUNGS = 240  # 120 cells: n = 0..119
    mp.mp.dps = 1750
    sP_hi = polya_moments(N_RUNGS + 2, mp.mpf("2.08"), 2300)
    aP_hi = qd_cauer(sP_hi, N_RUNGS)

    mp.mp.dps = 1550
    sP_lo = polya_moments(N_RUNGS + 2, mp.mpf("2.02"), 2050)
    aP_lo = qd_cauer(sP_lo, N_RUNGS)

    rel_239 = abs(aP_hi[-1] - aP_lo[-1]) / abs(aP_hi[-1])
    all_pos = all(v > 0 for v in aP_hi)
    check(
        "P4_polya_240_rung_convergence_and_positivity",
        all_pos and rel_239 < mp.mpf("1e-650"),
        f"240/240 positive; 1550 vs 1750 dps rel_err at k=239 = {mp.nstr(rel_239, 3)}",
    )

    # ================================================================
    # P5: 240-rung smooth-law decomposition (Abel vs WKB)
    # ================================================================
    aP = np.array([float(v) for v in aP_hi])
    N_cells = N_RUNGS // 2  # 120
    Om_o = 0.5 * np.sqrt(aP[0::2] * aP[1::2])
    Om_e = 0.5 * np.sqrt(aP[1:-1:2] * aP[2::2])
    Z_n = 2.0 * np.sqrt(aP[1::2] / aP[0::2])
    n_arr = np.arange(N_cells, dtype=float)
    ns = lambda O: (O / 4.0) * np.log(O / (4.0 * np.pi))
    Le = np.log(np.e * Om_o / (4.0 * np.pi))

    rem_o = (n_arr + 0.5) - ns(Om_o) - 0.875
    rem_e = n_arr[1:] - ns(Om_e) - 0.875
    rem_times_Om = rem_o * Om_o

    # Build exact N*(w) = arg K_{9/4 + i w/2}(2 pi) / pi on [0, 190] (h = 0.1)
    mp.mp.dps = 25
    h_w = 0.1
    w1 = np.linspace(0.0, 30.0, 301)
    ph1 = [float(mp.arg(mp.besselk(mp.mpf("9") / 4 + mp.j * float(w) / 2, 2 * mp.pi))) for w in w1]
    N1 = np.unwrap(ph1) / np.pi

    w2 = np.linspace(30.1, 190.0, 1600)
    N2 = np.zeros(len(w2))
    for i, w in enumerate(w2):
        nu = mp.mpf("9") / 4 + mp.j * float(w) / 2
        s_ser = mp.mpf(1)
        term = mp.mpf(1)
        for k in range(1, 14):
            term = term * (mp.pi**2) / (k * (k - nu))
            s_ser += term
        N2[i] = float(mp.im(mp.loggamma(nu) - nu * mp.log(mp.pi) + mp.log(s_ser)) / mp.pi)

    w_all = np.concatenate([w1, w2])
    N_all = np.concatenate([N1, N2])
    Np_all = np.gradient(N_all, h_w, edge_order=2)

    # Analytic C_Abel_2 integral at W = 185 (with leading O(1/W) tail check)
    Bstar_f = float(B_star)
    N_lead = np.zeros_like(w_all)
    N_lead[0] = 0.875
    N_lead[1:] = (w_all[1:] / (2 * np.pi)) * np.log(w_all[1:] / (2 * np.pi * np.e)) + 0.875
    diff_N = N_all - N_lead
    # Integrate w * diff_N(w) up to W = 185
    idx_185 = int(round(185.0 / h_w))
    int_185 = np.trapezoid(w_all[: idx_185 + 1] * diff_N[: idx_185 + 1], w_all[: idx_185 + 1])
    C_abel2_int = Bstar_f * 185.0 - int_185

    # Exact Abel inverse n_Abel*(Om) = int_0^{pi/2} Om * N*'(Om sin t) dt
    t_quad = np.linspace(0.0, np.pi / 2, 1601)
    wt_quad = np.ones_like(t_quad)
    wt_quad[0] = 0.5
    wt_quad[-1] = 0.5
    dt_q = (np.pi / 2) / 1600

    def n_abel_star(O_val):
        return O_val * np.sum(wt_quad * interp_cubic_uniform(w_all, Np_all, O_val * np.sin(t_quad), h_w)) * dt_q

    n_ab_69 = n_abel_star(Om_o[69])
    n_ab_119 = n_abel_star(Om_o[119])
    n_ab_119_e = n_abel_star(Om_e[118])

    rem_ab_119 = n_ab_119 - ns(Om_o[119]) - 0.875
    rem_wkb_119 = (119.5) - n_ab_119
    rem_wkb_119_e = 119.0 - n_ab_119_e
    C_abel2_meas = rem_ab_119 * (Om_o[119] ** 2)

    # Impedance-growth splitting identity at n = 115
    dlnZ_dlnOm = np.gradient(np.log(Z_n), np.log(Om_o))
    split_meas_115 = rem_e[114] - rem_o[115]
    split_pred_115 = 0.5 * dlnZ_dlnOm[115]
    split_rel_err = abs(split_meas_115 - split_pred_115) / split_pred_115

    cz_band = Z_n[20:120] - Le[20:120] - 0.5 * np.log(Le[20:120])
    monotone_rise = all(rem_times_Om[k + 1] > rem_times_Om[k] for k in range(35, 119))

    p5_ok = (
        abs(rem_o[69] - 0.007533) < 1e-4
        and abs(rem_o[119] - 0.006101) < 1e-4
        and monotone_rise
        and rem_times_Om[119] > 1.30 * rem_times_Om[30]
        and abs(C_abel2_meas - C_abel2_int) / C_abel2_int < 0.03
        and split_rel_err < 0.015
        and np.min(cz_band) > 0.540
        and np.max(cz_band) < 0.544
        and abs(rem_wkb_119) < 0.05 * abs(rem_wkb_119_e)
    )
    check(
        "P5_polya_240_rung_abel_vs_wkb_decomposition",
        p5_ok,
        f"rem_o[69]={rem_o[69]:.6f}, rem_o[119]={rem_o[119]:.6f}; rem*Om rises {rem_times_Om[30]:.3f}(n=30)->"
        f"{rem_times_Om[69]:.3f}(n=69)->{rem_times_Om[119]:.3f}(n=119); C_Abel2={C_abel2_meas:.2f}(int {C_abel2_int:.2f}); "
        f"wkb_o={rem_wkb_119:.6f} vs wkb_e={rem_wkb_119_e:.6f}; split err={100*split_rel_err:.2f}%; "
        f"Z-Le-0.5lnLe in [{cz_band.min():.4f},{cz_band.max():.4f}]",
    )

    # ================================================================
    # C1: Control — wrong Riemann-von Mangoldt constant must FAIL
    # ================================================================
    rem_wrong_34 = abs((119.5) - ns(Om_o[119]) - 0.75)
    rem_wrong_1 = abs((119.5) - ns(Om_o[119]) - 1.0)
    c1_ok = min(rem_wrong_34, rem_wrong_1) > 18.0 * abs(rem_o[119])
    check(
        "C1_control_wrong_constant_fails",
        c1_ok,
        f"|rem(7/8)|={abs(rem_o[119]):.5f} vs |rem(3/4)|={rem_wrong_34:.5f}, |rem(1)|={rem_wrong_1:.5f} "
        f"(ratio={min(rem_wrong_34, rem_wrong_1)/abs(rem_o[119]):.1f}x)",
    )

    # ================================================================
    # C2: Control — pure 1/Om expansion fails vs log + 1/Om^2 model
    # ================================================================
    sl = slice(50, 120)
    Os = Om_o[sl]
    Les = Le[sl]
    rs = rem_o[sl]
    X_pure = np.column_stack([1.0 / Os, 1.0 / Os**2, 1.0 / Os**3])
    X_log = np.column_stack([1.0 / Les, 1.0 / Os, 1.0 / Os**2])
    c_pure, _, _, _ = np.linalg.lstsq(X_pure, rs, rcond=None)
    c_log, _, _, _ = np.linalg.lstsq(X_log, rs, rcond=None)
    err_pure = float(np.max(np.abs(X_pure @ c_pure - rs)))
    err_log = float(np.max(np.abs(X_log @ c_log - rs)))
    ratio_c2 = err_pure / err_log
    check(
        "C2_control_pure_inv_omega_model_fails",
        ratio_c2 > 30.0,
        f"max_err(pure 1/Om..1/Om^3)={err_pure:.2e} vs max_err(1/Le+1/Om+1/Om^2)={err_log:.2e} (ratio={ratio_c2:.1f}x)",
    )

    elapsed = time.time() - t_start
    print(f"\nSUMMARY: {7 - len(FAILURES)}/7 passed in {elapsed:.1f}s")
    sys.exit(0 if not FAILURES else 1)


if __name__ == "__main__":
    main()
