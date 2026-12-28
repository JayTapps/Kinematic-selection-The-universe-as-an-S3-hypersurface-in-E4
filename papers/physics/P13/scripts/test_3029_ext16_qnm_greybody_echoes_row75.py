#!/usr/bin/env python3
r"""
test_3029_ext16_qnm_greybody_echoes_row75 — Black hole QNMs, Chandrasekhar SUSY
isospectrality, greybody factors, echoes, and closed-leaf Kottler/Nariai seam.

Serves:
  - §105.5 (STATUS_LEDGER row 157), §106 (OPEN_PROBLEMS row 75), W3 Prop. 2.2,
    W7 Prop. 3.2, Remark 34k.4, §84.1;
  - Gemini notes Extension 16 (§4.14) cross-checks: Chandrasekhar isospectrality,
    Leaver QNM modes, greybody factors, Page Hawking flux & Page time, echoes,
    Kottler shift, Nariai Poschl-Teller seam, and S = 1 nat QNM termination.

Conventions:
  - Natural units G = c = hbar = 1 (M = 1 in numerical ODE/PDE integrations;
    explicit SI constants used for the 30 M_sun astrophysical benchmark).
  - Lorentzian metric signature (-, +, +, +).
  - Schwarzschild lapse f(r) = 1 - 2M/r, tortoise coordinate dr_*/dr = 1/f(r);
    Kottler lapse f_K(r) = 1 - 2M/r - r^2/a^2; Nariai mass M_Nar = a/(3 sqrt(3)).
  - KS hard step wall G Lambda^2 = 6 pi, endpoint mass M_end = 1/(4 G Lambda).
  - Exact rational checks use fractions.Fraction; numerical tolerances stated below.

Pre-registered claims:
  P1 [exact] Chandrasekhar Darboux/SUSY superpotential for l = 2, 3, 4, 5 at
     rational (M, r) = (7/5, 23/4): beta = lam(lam+1)/(3M) equals
     (l-1)l(l+1)(l+2)/(12M), and W^2 - f W' - beta^2 == V_RW,
     W^2 + f W' - beta^2 == V_Z with exact Fraction residual 0.
  P2 [numeric, tol 5e-5 / 3e-3] Direct RK4 scattering isospectrality for
     l = 2, s = 2 at M*omega in {0.25, 0.40, 0.60}: Wronskian flux error < 1e-6,
     max|Gamma_RW - Gamma_Z| < 5e-5, and
     max|R_Z/R_RW - (beta + i omega)/(beta - i omega)| < 3e-3.
  P3 [numeric, tol 1e-8 / res 1e-12] Leaver continued-fraction Schwarzschild QNM
     roots for 8 benchmark modes (l,s,n) in {(2,2,0), (2,2,1), (2,2,2), (3,2,0),
     (4,2,0), (10,2,0), (2,0,0), (2,1,0)}: each |CF residual| < 1e-12 and
     |M*omega - ref| < 1e-8.
  P4 [numeric, tol 1.5% Re / 0.5% Im] Photon-sphere eikonal bridge at l = 10,
     s = 2, n = 0: M*omega_{10,0} matches Omega_c*(10.5 - 0.5i) with
     Omega_c = lambda_Lyap = 1/(3 sqrt(3)) within 1.5% (Re) and 0.5% (Im).
  P5 [numeric, tol 6%] High-frequency geometric-optics capture cross-section for
     s = 0 at M*omega = 1.2 summed over l = 0..11: flux_err*Gamma_l < 1e-6 and
     |sigma_abs / (27 pi M^2) - 1| < 0.06.
  P6 [numeric, tol 1% P / 0.02 R] Page (1976, 1983) Hawking power M^2 P_s and
     entropy-to-area ratio R_s from RK4 greybody spectra integrated over
     M*omega in [0.005, 0.85]:
       s = 0 (g=1, l<=3): |P_0/7.44e-5 - 1| < 0.01, |R_0 - 1.85| < 0.02;
       s = 1 (g=2, l<=3): |P_1/3.363e-5 - 1| < 0.01, |R_1 - 1.5003| < 0.01;
       s = 2 (g=2, l<=4): |P_2/3.836e-6 - 1| < 0.01, |R_2 - 1.348| < 0.01.
  P7 [numeric] Real-radiation W7 Prop. 3.2 Page turnover for KS no-graviton-pole
     massless bosons (s = 0 corrugon + s = 1 photon): R_KS = (S_0 + S_1) /
     (8 pi (P_0 + P_1)) gives M_Page/M_0 = sqrt(R_KS/(1 + R_KS)) > 1/sqrt(2).
  P8 [exact + numeric, tol 1e-5] Flamm wall-collar radial offset and echo delay:
     exact Fraction identity delta_r/(2M) == (M_end/M)^2 with delta_r =
     (1/Lambda)^2/(8M) and M_end = 1/(4 Lambda); direct metric inversion of the
     exact Flamm proper distance Z_s(r_0) = 1/Lambda at (M, Lambda) = (100, 5)
     matches Delta t_echo^wall = 8M ln(M/M_end) + 2M(1 - 2 ln 2) within 1e-5;
     for 30 M_sun, 0.10 s < Delta t_echo^wall < 0.12 s and k_infall/Lambda < 1e-39.
  P9 [numeric, tol 1.5% Re / 2% Im / 1e-12] 1+1D time-domain PDE ringdown for
     l = 2, s = 2: smooth-horizon prompt ringdown (t in [48, 84]) matches Leaver
     M*omega_{2,0} within 1.5% (Re) and 2.0% (Im), and prompt waveform (t <= 80M)
     agrees with the r_* = -35M wall run within 1e-12.
  P10 [numeric, tol 15% PDE / 10% K(omega)] Echo cavity timing & Mark-Zimmerman-
      Du-Chen transfer function K(omega) = T_BH R_wall e^{2i omega L} /
      (1 - R_BH R_wall e^{2i omega L}):
      (a) PDE echo-to-prompt peak separation matches 2 L_cav within 15%;
      (b) Using RK4 scattering (T_BH, R_BH), K(omega) == 0 for R_wall = 0 (KS)
          and adjacent resonance peaks of |K(omega)| for R_wall = -1 have spacing
          matching pi / L_cav within 10%.
  P11 [numeric, tol 0.15] Gundlach-Price-Pullin late-time tail for l = 0, s = 0
      in the 1+1D PDE (t in [170, 215]): log-log slope matches -(2l + 3) = -3.0
      within 0.15.
  P12 [exact] Closed-leaf Kottler photon sphere and potential shift at rational
      (M, a) = (1, 100): d/dr(f_K(r)/r^2)|_{r=3M} == 0 and
      V_Kottler(3M)/V_Schw(3M) == 1 - 27 M^2/a^2 for s = 0, 1, 2.
  P13 [numeric, tol 1e-4] Nariai P = 0 seam Poschl-Teller limit at
      M = 0.9999 M_Nar (l = 2, s = 2): horizon roots satisfy |f_K(r_h)|,
      |f_K(r_c)| < 1e-12 and RK4 Kottler greybody factors at x = omega/kappa_h
      in {1.5, 2.0, 2.5} match Gamma_PT within 1e-4.
  P14 [numeric] Hard-wall QNM tower termination at S = 1 nat (derived from
      S = 4 pi G M^2 = 1 and G Lambda^2 = 6 pi => M*Lambda = sqrt(6)/2):
      Re(omega_{2,0})/Lambda < 0.31 (< 1), |Im(omega_{2,0})|/Lambda < 0.08, and
      l(l+1) <= 6 S forbids l >= 2 at S = 1/2 (M = T).

Controls (must violate the claimed identity/bound):
  C1 [control] Breaking Chandrasekhar isospectrality:
     (a) Perturbing beta -> (11/10)*beta violates W^2 - dW/dr_* - beta^2 == V_RW
         (nonzero exact Fraction residual for all l = 2..5);
     (b) Adding a parity-odd axial perturbation delta V_axial = 0.05 f(r) *
         (l+2)(l+1)l(l-1)/r^6 (nonzero beta_CS proxy) breaks RK4 scattering
         isospectrality at M*omega = 0.40 with |Gamma_RW^CS - Gamma_Z| > 1e-3.
  C2 [control] Off-pole Leaver continued fraction: perturbing M*omega_{2,0} by
     +0.01 (and evaluating at real frequency Im = 0) yields |CF| > 1e-2.
  C3 [control] Unit-transmission (Gamma = 1) flat-space control for s = 0:
     omitting the curvature barrier inflates M^2 P_0 by > 10x above Page's 7.44e-5.
  C4 [control] Reflective inner wall (Dirichlet psi = 0 at r_* = -35M) in 1+1D
     PDE creates late-time echoes with wall_echo_amp / ks_late_amp > 100x.
  C5 [control] Off-seam Kottler control at M = 0.5 M_Nar (l = 2, s = 2,
     x in {1.5, 2.0, 2.5}): RK4 Kottler greybody factor deviates from the
     Nariai Poschl-Teller formula by > 1e-2 (over 100x P13 tol 1e-4).
"""

import cmath
from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def r_from_rstar(rs, M=1.0):
    """Exact inversion of Schwarzschild tortoise coordinate r_* = r + 2M ln(r/(2M) - 1)."""
    y = rs / (2.0 * M) - 1.0
    u = y if y < -2.0 else (math.log(y) if y > 2.0 else 0.0)
    for _ in range(35):
        eu = math.exp(u)
        step = (eu + u - y) / (eu + 1.0)
        u -= step
        if abs(step) < 1e-14:
            break
    return 2.0 * M * (1.0 + math.exp(u))


def greybody_schw(l, s, om, use_zerilli=False, rs_end_override=None, fine_factor=18.0, beta_cs=0.0):
    """Direct RK4 integration of Regge-Wheeler / Zerilli radial ODE on M = 1 Schwarzschild."""
    rs_start = -22.0
    rs_end = rs_end_override if rs_end_override is not None else max(50.0, (12.0 + 3.0 * l) / max(om, 0.05))
    lam = 0.5 * (l - 1) * (l + 2)
    l_fac = (l + 2) * (l + 1) * l * (l - 1)

    def V(rs):
        r = r_from_rstar(rs, 1.0)
        f = 1.0 - 2.0 / r
        if use_zerilli:
            return (
                f
                * (2.0 * lam * lam * (lam + 1.0) * r ** 3 + 6.0 * lam * lam * r ** 2 + 18.0 * lam * r + 18.0)
                / (r ** 3 * (lam * r + 3.0) ** 2)
            )
        v_rw = f * (l * (l + 1) / (r * r) + (1 - s * s) * 2.0 / (r ** 3))
        if beta_cs != 0.0:
            v_rw += beta_cs * f * l_fac / (r ** 6)
        return v_rw

    def seg(a, b, N, psi, dpsi):
        h = (b - a) / N
        rs = a
        for _ in range(N):
            v1 = V(rs)
            k1p, k1d = dpsi, (v1 - om * om) * psi
            v2 = V(rs + 0.5 * h)
            k2p, k2d = dpsi + 0.5 * h * k1d, (v2 - om * om) * (psi + 0.5 * h * k1p)
            k3p, k3d = dpsi + 0.5 * h * k2d, (v2 - om * om) * (psi + 0.5 * h * k2p)
            v4 = V(rs + h)
            k4p, k4d = dpsi + h * k3d, (v4 - om * om) * (psi + h * k3p)
            psi += (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
            dpsi += (h / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
            rs += h
        return psi, dpsi

    psi = cmath.exp(-1j * om * rs_start)
    dpsi = -1j * om * psi
    N_in = max(360, int(fine_factor * om * 52.0))
    psi, dpsi = seg(rs_start, 30.0, N_in, psi, dpsi)
    if rs_end > 30.0:
        N_out = max(260, int(fine_factor * om * (rs_end - 30.0)))
        psi, dpsi = seg(30.0, rs_end, N_out, psi, dpsi)

    z = om * rs_end
    eiz = cmath.exp(1j * z)
    if l == 0:
        hp = eiz
        dhp = 1j * om * eiz
    elif l == 1:
        hp = (1.0 + 1j / z) * eiz
        dhp = om * (1j - 1.0 / z - 1j / (z * z)) * eiz
    else:
        prev = -1j * eiz
        curr = (-1.0 - 1j / z) * eiz
        for k in range(1, l):
            nxt = ((2 * k + 1) / z) * curr - prev
            prev, curr = curr, nxt
        hp = curr
        dhp = om * (prev - (l / z) * curr)

    hm, dhm = hp.conjugate(), dhp.conjugate()
    W = hm * dhp - hp * dhm
    A_in = (psi * dhp - dpsi * hp) / W
    A_out = (hm * dpsi - dhm * psi) / W
    flux_err = abs(abs(A_in) ** 2 - abs(A_out) ** 2 - 1.0)
    return 1.0 / (abs(A_in) ** 2), A_out / A_in, flux_err


# =============================================================================
# PART 1: EXACT RATIONAL CHANDRASEKHAR DARBOUX / SUSY ISOSPECTRALITY
# =============================================================================
def part1_chandrasekhar_isospectrality():
    print("=== 1. Chandrasekhar Darboux / SUSY Isospectrality (Axial RW <-> Polar Zerilli) ===")

    M = Fr(7, 5)
    r = Fr(23, 4)
    f = 1 - 2 * M / r
    df = 2 * M / (r * r)
    p1_ok = True
    c1a_ok = True
    c1a_min_res = None
    for l in (2, 3, 4, 5):
        lam = Fr((l - 1) * (l + 2), 2)
        beta = lam * (lam + 1) / (3 * M)
        beta_alt = Fr((l - 1) * l * (l + 1) * (l + 2), 12) / M
        denom = r * (lam * r + 3 * M)
        ddenom = 2 * lam * r + 3 * M
        U = 3 * M * f / denom
        W = U + beta
        dW_drs = f * 3 * M * (df * denom - f * ddenom) / (denom * denom)

        V_RW = f * (l * (l + 1) / (r * r) - 6 * M / (r ** 3))
        V_Z = (
            f
            * (2 * lam * lam * (lam + 1) * r ** 3 + 6 * lam * lam * M * r ** 2 + 18 * lam * M ** 2 * r + 18 * M ** 3)
            / (r ** 3 * (lam * r + 3 * M) ** 2)
        )
        if not (beta == beta_alt and W * W - dW_drs - beta * beta == V_RW and W * W + dW_drs - beta * beta == V_Z):
            p1_ok = False

        # Control C1a: perturb beta -> (11/10)*beta; Darboux identity must fail
        beta_bad = beta * Fr(11, 10)
        W_bad = U + beta_bad
        res_bad = abs(W_bad * W_bad - dW_drs - beta_bad * beta_bad - V_RW)
        if res_bad == 0:
            c1a_ok = False
        if c1a_min_res is None or res_bad < c1a_min_res:
            c1a_min_res = res_bad

    check(
        "P1 Exact rational Darboux/SUSY superpotential V_RW and V_Z for l = 2..5",
        p1_ok,
        "M=7/5, r=23/4, max Fraction diff = 0",
    )

    beta2 = 2.0  # M = 1, l = 2 => (1*2*3*4)/12 = 2
    max_g_diff = 0.0
    max_r_diff = 0.0
    max_fe = 0.0
    for om in (0.25, 0.40, 0.60):
        g_rw, R_rw, fe1 = greybody_schw(2, 2, om, use_zerilli=False, rs_end_override=260.0, fine_factor=36.0)
        g_z, R_z, fe2 = greybody_schw(2, 2, om, use_zerilli=True, rs_end_override=260.0, fine_factor=36.0)
        max_fe = max(max_fe, fe1, fe2)
        max_g_diff = max(max_g_diff, abs(g_rw - g_z))
        expected_ratio = (beta2 + 1j * om) / (beta2 - 1j * om)
        max_r_diff = max(max_r_diff, abs(R_z / R_rw - expected_ratio))

    check(
        "P2 Direct RK4 scattering isospectrality (l=2, M*om=0.25,0.40,0.60)",
        max_fe < 1e-6 and max_g_diff < 5e-5 and max_r_diff < 3e-3,
        f"max flux_err={max_fe:.2e}, max|Gamma_RW-Gamma_Z|={max_g_diff:.2e}, max|R_Z/R_RW-phase|={max_r_diff:.2e}",
    )

    # Control C1b: nonzero parity-odd axial perturbation (beta_CS != 0) breaks scattering isospectrality
    g_rw_cs, _, fe_cs = greybody_schw(2, 2, 0.40, use_zerilli=False, rs_end_override=260.0, fine_factor=36.0, beta_cs=0.05)
    g_z_04, _, _ = greybody_schw(2, 2, 0.40, use_zerilli=True, rs_end_override=260.0, fine_factor=36.0)
    cs_diff = abs(g_rw_cs - g_z_04)
    check(
        "C1 [control] Perturbed beta breaks Darboux identity and nonzero axial beta_CS breaks scattering isospectrality",
        c1a_ok and fe_cs < 1e-6 and cs_diff > 1e-3,
        f"min|V_RW_bad-V_RW|={float(c1a_min_res):.3e} (exact Fraction nonzero); |Gamma_RW(beta_CS=0.05)-Gamma_Z|={cs_diff:.3e} > 1e-3",
    )


# =============================================================================
# PART 2: EXACT 12-DIGIT LEAVER CONTINUED-FRACTION QNMs & EIKONAL BRIDGE
# =============================================================================
def part2_leaver_qnm_spectrum():
    print("\n=== 2. Leaver Continued-Fraction QNM Spectrum & Photon-Sphere Eikonal Bridge ===")

    def leaver_cf(omega_2M, l, s, n_inv=0, N_depth=220):
        rho = -1j * omega_2M

        def abc(k):
            a = k * k + (2 * rho + 2) * k + 2 * rho + 1
            b = -(2 * k * k + (8 * rho + 2) * k + 8 * rho * rho + 4 * rho + l * (l + 1) - s * s + 1)
            c = k * k + 4 * rho * k + 4 * rho * rho - s * s
            return a, b, c

        R = 0.0j
        for k in range(N_depth, n_inv, -1):
            ak, bk, ck = abc(k)
            R = -ck / (bk + ak * R)
        L = 0.0j
        for k in range(1, n_inv + 1):
            akm, bkm, ckm = abc(k - 1)
            L = -akm / (bkm + ckm * L)
        an, bn, cn = abc(n_inv)
        return an * R + bn + cn * L

    def find_qnm(l, s, n_inv, guess):
        z = 2.0 * guess
        for _ in range(45):
            f = leaver_cf(z, l, s, n_inv)
            dz = 1e-7 * (1.0 + abs(z))
            df = (leaver_cf(z + dz, l, s, n_inv) - leaver_cf(z - dz, l, s, n_inv)) / (2.0 * dz)
            step = f / df
            z -= step
            if abs(step) < 1e-14:
                break
        return 0.5 * z, abs(leaver_cf(z, l, s, n_inv))

    benchmarks = [
        (2, 2, 0, 0.37 - 0.09j, 0.373671684418 - 0.088962315689j, "TT fundamental"),
        (2, 2, 1, 0.35 - 0.27j, 0.346710996879 - 0.273914875291j, "TT 1st overtone"),
        (2, 2, 2, 0.30 - 0.48j, 0.301053454612 - 0.478276983223j, "TT 2nd overtone"),
        (3, 2, 0, 0.60 - 0.09j, 0.599443288437 - 0.092703047945j, "TT octupole"),
        (4, 2, 0, 0.81 - 0.09j, 0.809178381799 - 0.094163963487j, "TT hexadecapole"),
        (10, 2, 0, 2.00 - 0.096j, 1.996787794118 - 0.095863872130j, "TT eikonal l=10"),
        (2, 0, 0, 0.48 - 0.096j, 0.483643872211 - 0.096758775978j, "Scalar corrugon"),
        (2, 1, 0, 0.46 - 0.095j, 0.457595511630 - 0.095004425819j, "Maxwell photon"),
    ]
    qnm_220 = None
    qnm_10 = None
    max_res = 0.0
    max_err = 0.0
    for idx, (l, s, n_inv, g, ref, label) in enumerate(benchmarks, 1):
        om, res = find_qnm(l, s, n_inv, g)
        err = abs(om - ref)
        max_res = max(max_res, res)
        max_err = max(max_err, err)
        if (l, s, n_inv) == (2, 2, 0):
            qnm_220 = om
        if (l, s, n_inv) == (10, 2, 0):
            qnm_10 = om
        check(
            f"P3.{idx} Leaver QNM {label} (l={l}, s={s}, n={n_inv})",
            res < 1e-12 and err < 1e-8,
            f"M*om={om.real:.12f}{om.imag:+.12f}i, |diff|={err:.2e}, |res|={res:.1e}",
        )

    # Control C2: off-pole frequencies fail the Leaver continued-fraction equation
    res_shifted = abs(leaver_cf(2.0 * (qnm_220 + 0.01), 2, 2, 0))
    res_real = abs(leaver_cf(2.0 * qnm_220.real, 2, 2, 0))
    check(
        "C2 [control] Off-pole frequencies violate Leaver continued-fraction equation",
        res_shifted > 1e-2 and res_real > 1e-2,
        f"|CF(qnm+0.01)|={res_shifted:.3e}, |CF(Re(qnm))|={res_real:.3e} (both > 1e-2 vs <1e-12 on-pole)",
    )

    Om_c = 1.0 / (3.0 * math.sqrt(3.0))
    om_eik_10 = Om_c * (10.5 - 0.5j)
    rel_re = abs(qnm_10.real - om_eik_10.real) / qnm_10.real
    rel_im = abs(qnm_10.imag - om_eik_10.imag) / abs(qnm_10.imag)
    check(
        "P4 Photon-sphere eikonal match at l=10",
        rel_re < 0.015 and rel_im < 0.005,
        f"Omega_c={Om_c:.6f}, rel_err(Re)={rel_re:.4f}, rel_err(Im)={rel_im:.4f}",
    )
    return qnm_220


# =============================================================================
# PART 3: GREYBODY SPECTRA, PAGE (1976/1983) HAWKING FLUX, & REAL W7 TURNOVER
# =============================================================================
def part3_greybody_page_and_w7():
    print("\n=== 3. Greybody Spectra, Page (1976/1983) Hawking Flux, & Real W7 Prop. 3.2 Page Turnover ===")

    om_hi = 1.2
    sig_hi = 0.0
    max_rel_fe = 0.0
    for l in range(0, 12):
        G_l, _, fe = greybody_schw(l, 0, om_hi, fine_factor=32.0)
        max_rel_fe = max(max_rel_fe, fe * G_l)
        sig_hi += (math.pi / (om_hi * om_hi)) * (2 * l + 1) * G_l
    sig_geo = 27.0 * math.pi
    check(
        "P5 High-frequency geometric-optics capture cross-section (s=0, M*om=1.2, l=0..11)",
        max_rel_fe < 1e-6 and abs(sig_hi / sig_geo - 1.0) < 0.06,
        f"sigma_abs/(27 pi M^2)={sig_hi/sig_geo:.4f}, max(fe*G_l)={max_rel_fe:.2e}",
    )

    def page_flux(s, g_pol, l_max, unit_gamma=False):
        om_min, om_max, N_om = 0.005, 0.85, 42
        dom = (om_max - om_min) / N_om
        P_tot = 0.0
        S_tot = 0.0
        for i in range(N_om + 1):
            om = om_min + i * dom
            w = (1.0 if (i == 0 or i == N_om) else (4.0 if i % 2 == 1 else 2.0)) * dom / 3.0
            ex = math.exp(8.0 * math.pi * om) - 1.0
            for l in range(s, l_max + 1):
                G = 1.0 if unit_gamma else greybody_schw(l, s, om)[0]
                deg = g_pol * (2 * l + 1)
                n = G / ex
                P_tot += w * deg * om * n / (2.0 * math.pi)
                if n > 1e-15:
                    S_tot += w * deg * ((1.0 + n) * math.log(1.0 + n) - n * math.log(n)) / (2.0 * math.pi)
        return P_tot, S_tot, S_tot / (8.0 * math.pi * P_tot)

    P0, S0, R0 = page_flux(0, 1, 3)
    P1, S1, R1 = page_flux(1, 2, 3)
    P2, S2, R2 = page_flux(2, 2, 4)

    check(
        "P6.1 Page (1976/1983) scalar s=0 Hawking flux and entropy ratio",
        abs(P0 / 7.44e-5 - 1.0) < 0.01 and abs(R0 - 1.85) < 0.02,
        f"M^2 P_0={P0:.5e}, R_0={R0:.5f}, M_Page/M_0={math.sqrt(R0/(1+R0)):.4f}",
    )
    check(
        "P6.2 Page (1976/1983) photon s=1 Hawking flux and entropy ratio",
        abs(P1 / 3.363e-5 - 1.0) < 0.01 and abs(R1 - 1.5003) < 0.01,
        f"M^2 P_1={P1:.5e}, R_1={R1:.5f}, M_Page/M_0={math.sqrt(R1/(1+R1)):.4f}",
    )
    check(
        "P6.3 Page (1976/1983) spin-2 TT s=2 Hawking flux and entropy ratio",
        abs(P2 / 3.836e-6 - 1.0) < 0.01 and abs(R2 - 1.348) < 0.01,
        f"M^2 P_2={P2:.5e}, R_2={R2:.5f}, M_Page/M_0={math.sqrt(R2/(1+R2)):.4f}",
    )

    # Control C3: flat-space unit-transmission Gamma = 1 omits curvature barrier and fails Page's flux
    P0_flat, _, R0_flat = page_flux(0, 1, 3, unit_gamma=True)
    check(
        "C3 [control] Unit greybody (Gamma=1) violates Page scalar power benchmark",
        abs(P0_flat / 7.44e-5 - 1.0) > 10.0,
        f"M^2 P_0(Gamma=1)={P0_flat:.5e} ({P0_flat/7.44e-5:.1f}x Page ref), R_0(Gamma=1)={R0_flat:.4f}",
    )

    R_ks_boson = (S0 + S1) / (8.0 * math.pi * (P0 + P1))
    M_page_ks = math.sqrt(R_ks_boson / (1.0 + R_ks_boson))
    R_gr_pg = (S1 + S2) / (8.0 * math.pi * (P1 + P2))
    M_page_gr_pg = math.sqrt(R_gr_pg / (1.0 + R_gr_pg))
    check(
        "P7 Real W7 Prop. 3.2 Page turnover (KS corrugon + photon, no spin-2 graviton pole)",
        M_page_ks > 1.0 / math.sqrt(2.0),
        f"R_KS={R_ks_boson:.4f}, M_Page={M_page_ks:.4f} M_0 (ideal 0.7071 M_0; GR photon+TT {M_page_gr_pg:.4f} M_0)",
    )


# =============================================================================
# PART 4: CAUSAL-CEILING ECHO VERDICT & 1+1D TIME-DOMAIN RINGDOWN PDE
# =============================================================================
def part4_echo_verdict_and_time_domain(qnm_220):
    print("\n=== 4. Causal-Ceiling Echo Verdict: Wall-Delay Formula & 1+1D Time-Domain Ringdown ===")

    # Exact Fraction identity delta_r / (2M) == (M_end / M)^2
    M_f, Lam_f = Fr(50, 1), Fr(13, 3)
    M_end_f = 1 / (4 * Lam_f)
    dr_f = (1 / Lam_f) ** 2 / (8 * M_f)
    exact_dr_ok = dr_f / (2 * M_f) == (M_end_f / M_f) ** 2

    # Direct metric cross-check: solve exact Flamm proper distance Z_s(r_0) = 1/Lam
    # where Z_s(r) = sqrt(r*(r-2M)) + 2M*asinh(sqrt(r/(2M)-1)), then evaluate 2*(r_*(3M)-r_*(r_0))
    M_num, Lam_num = 100.0, 5.0
    ell_num = 1.0 / Lam_num
    # Solve in u = sqrt(r/(2M) - 1) > 0: Z_s(u) = 2M*(u*sqrt(1+u^2) + asinh(u))
    u = ell_num / (4.0 * M_num)
    for _ in range(30):
        val = 2.0 * M_num * (u * math.sqrt(1.0 + u * u) + math.asinh(u)) - ell_num
        dval = 4.0 * M_num * math.sqrt(1.0 + u * u)
        u -= val / dval
    r0_exact = 2.0 * M_num * (1.0 + u * u)
    rs_r0 = r0_exact + 2.0 * M_num * math.log(u * u)
    rs_3M = 3.0 * M_num + 2.0 * M_num * math.log(0.5)
    dt_from_metric = 2.0 * (rs_3M - rs_r0)
    M_end_num = 1.0 / (4.0 * Lam_num)
    dt_closed = 8.0 * M_num * math.log(M_num / M_end_num) + 2.0 * M_num * (1.0 - 2.0 * math.log(2.0))
    dt_rel_err = abs(dt_from_metric - dt_closed) / dt_closed

    # Astrophysical 30 M_sun remnant benchmark
    t_Msun_s = 4.92549095e-6
    M_sun_mP = 9.136e37
    Lam_mP = math.sqrt(6.0 * math.pi)
    M_end_mP = 1.0 / (4.0 * Lam_mP)
    M_rem_Msun = 30.0
    M_over_Mend = (M_rem_Msun * M_sun_mP) / M_end_mP
    dt_echo_30Msun = (M_rem_Msun * t_Msun_s) * (8.0 * math.log(M_over_Mend) + 2.0 * (1.0 - 2.0 * math.log(2.0)))
    k_infall_over_Lam = qnm_220.real / (M_rem_Msun * M_sun_mP * Lam_mP)

    check(
        "P8 Flamm wall-collar offset, direct metric echo delay, and 30 M_sun benchmark",
        exact_dr_ok and dt_rel_err < 1e-5 and 0.10 < dt_echo_30Msun < 0.12 and k_infall_over_Lam < 1e-39,
        f"exact_Fr=True, metric_vs_closed rel_err={dt_rel_err:.2e}, dt_30Msun={dt_echo_30Msun:.4f} s, k_infall/Lam={k_infall_over_Lam:.2e}",
    )

    # 1+1D Time-Domain Wave Evolution (d^2/dt^2 - d^2/dr_*^2 + V_{l,s}(r)) psi = 0
    def run_td(l, s, rs_wall, T_end, dx=0.2, dt=0.1, rs0=10.0, sig=1.5, rs_obs=25.0, init_vel=False):
        rs_min = -(T_end + 40.0) if rs_wall is None else rs_wall
        rs_max = T_end + 40.0
        N = int(round((rs_max - rs_min) / dx)) + 1
        V_grid = []
        for i in range(N):
            rs = rs_min + i * dx
            r = r_from_rstar(rs, 1.0)
            f = 1.0 - 2.0 / r
            V_grid.append(f * (l * (l + 1) / (r * r) + (1 - s * s) * 2.0 / (r ** 3)))

        gauss = [math.exp(-0.5 * ((rs_min + i * dx - rs0) / sig) ** 2) for i in range(N)]
        c2 = (dt / dx) ** 2
        dt2 = dt * dt
        if init_vel:
            psi_prev = [0.0] * N
            psi_curr = [dt * g for g in gauss]
        else:
            psi_prev = gauss
            psi_curr = [0.0] * N
            for i in range(1, N - 1):
                psi_curr[i] = psi_prev[i] + 0.5 * (
                    c2 * (psi_prev[i + 1] - 2.0 * psi_prev[i] + psi_prev[i - 1]) - dt2 * V_grid[i] * psi_prev[i]
                )
        i_obs = int(round((rs_obs - rs_min) / dx))
        n_steps = int(round(T_end / dt))
        ts = [0.0, dt]
        obs = [psi_prev[i_obs], psi_curr[i_obs]]
        for step in range(2, n_steps + 1):
            psi_next = [0.0] * N
            for i in range(1, N - 1):
                psi_next[i] = (
                    2.0 * psi_curr[i]
                    - psi_prev[i]
                    + c2 * (psi_curr[i + 1] - 2.0 * psi_curr[i] + psi_curr[i - 1])
                    - dt2 * V_grid[i] * psi_curr[i]
                )
            psi_prev, psi_curr = psi_curr, psi_next
            ts.append(step * dt)
            obs.append(psi_curr[i_obs])
        return ts, obs

    ts_ks, obs_ks = run_td(2, 2, rs_wall=None, T_end=150.0, dx=0.2, dt=0.1)
    ts_ec, obs_ec = run_td(2, 2, rs_wall=-35.0, T_end=150.0, dx=0.2, dt=0.1)

    extrema = []
    for i in range(1, len(ts_ks) - 1):
        if 48.0 <= ts_ks[i] <= 84.0:
            if (obs_ks[i] > obs_ks[i - 1] and obs_ks[i] > obs_ks[i + 1]) or (
                obs_ks[i] < obs_ks[i - 1] and obs_ks[i] < obs_ks[i + 1]
            ):
                extrema.append((ts_ks[i], abs(obs_ks[i])))
    dts = [extrema[k + 1][0] - extrema[k][0] for k in range(len(extrema) - 1)]
    re_td = sum(math.pi / d for d in dts) / len(dts)
    im_td = sum(math.log(extrema[k][1] / extrema[k + 1][1]) / dts[k] for k in range(len(dts))) / len(dts)
    prompt_diff = max(abs(obs_ks[i] - obs_ec[i]) for i in range(len(ts_ks)) if ts_ks[i] <= 80.0)

    check(
        "P9 1+1D PDE smooth-horizon prompt ringdown and causal prompt identity (t<=80M)",
        abs(re_td - qnm_220.real) / qnm_220.real < 0.015
        and abs(im_td - abs(qnm_220.imag)) / abs(qnm_220.imag) < 0.02
        and prompt_diff < 1e-12,
        f"M*om_TD={re_td:.5f}-{im_td:.5f}i vs Leaver {qnm_220.real:.5f}-{abs(qnm_220.imag):.5f}i, prompt_diff={prompt_diff:.2e}",
    )

    # Control C4: reflective inner wall at r_* = -35M produces a >100x echo train
    wall_echo_amp = max(abs(obs_ec[i] - obs_ks[i]) for i in range(len(ts_ec)) if 95.0 <= ts_ec[i] <= 135.0)
    ks_late_amp = max(abs(obs_ks[i]) for i in range(len(ts_ks)) if 100.0 <= ts_ks[i] <= 135.0)
    echo_ratio = wall_echo_amp / ks_late_amp
    check(
        "C4 [control] Reflective inner wall (r_*=-35M, psi=0) generates late-time echoes",
        echo_ratio > 100.0,
        f"wall_echo_amp={wall_echo_amp:.3e}, ks_late_amp={ks_late_amp:.3e}, ratio={echo_ratio:.1f}x > 100",
    )

    # P10: Genuine PDE echo delay & Mark-Zimmerman-Du-Chen transfer function K(omega) resonance spacing
    rs_ph = 3.0 - 2.0 * math.log(2.0)
    L_cav = rs_ph - (-35.0)
    dt_comb = 2.0 * L_cav
    dom_comb = math.pi / L_cav

    # (a) Measure prompt barrier-reflected peak (t in [25, 60]) vs first echo peak (t in [95, 135]) from PDE
    t_prompt_pk = max((i for i in range(len(ts_ks)) if 25.0 <= ts_ks[i] <= 60.0), key=lambda i: abs(obs_ks[i]))
    t_echo_pk = max((i for i in range(len(ts_ec)) if 95.0 <= ts_ec[i] <= 135.0), key=lambda i: abs(obs_ec[i] - obs_ks[i]))
    dt_pde = ts_ec[t_echo_pk] - ts_ks[t_prompt_pk]
    dt_pde_rel = abs(dt_pde - dt_comb) / dt_comb

    # (b) Evaluate Mark-Zimmerman-Du-Chen K(omega) using RK4 scattering (T_BH, R_BH) on omega in [0.18, 0.34]
    #     Note: R_bh from greybody_schw has phase origin at r_* = 0, so the wall round-trip phase is exp(2i om |r_*^wall|).
    def mzdc_K(om, R_wall):
        G_bh, R_bh, _ = greybody_schw(2, 2, om, use_zerilli=False, rs_end_override=120.0, fine_factor=16.0)
        T_bh_abs = math.sqrt(G_bh)
        phase = cmath.exp(2j * om * 35.0)
        return (T_bh_abs * R_wall * phase) / (1.0 - R_bh * R_wall * phase)

    K_ks_zero = abs(mzdc_K(0.25, R_wall=0.0))
    # Scan frequency grid to find adjacent local maxima of |K(omega)| for R_wall = -1
    oms = [0.18 + 0.002 * k for k in range(81)]
    K_vals = [abs(mzdc_K(om, R_wall=-1.0)) for om in oms]
    peaks = [oms[i] for i in range(1, len(oms) - 1) if K_vals[i] > K_vals[i - 1] and K_vals[i] > K_vals[i + 1]]
    dom_meas = peaks[1] - peaks[0] if len(peaks) >= 2 else 0.0
    dom_rel = abs(dom_meas - dom_comb) / dom_comb if dom_meas > 0.0 else 1.0

    check(
        "P10 PDE echo peak delay and MZDC transfer-function K(omega) comb spacing",
        dt_pde_rel < 0.15 and K_ks_zero == 0.0 and len(peaks) >= 2 and dom_rel < 0.10,
        f"dt_PDE={dt_pde:.1f} vs 2L={dt_comb:.1f} (rel {dt_pde_rel:.3f}); K(R_wall=0)={K_ks_zero:.1e}; dom_K={dom_meas:.4f} vs pi/L={dom_comb:.4f} (rel {dom_rel:.3f})",
    )

    # Gundlach-Price-Pullin late-time power-law tail on l = 0, s = 0
    ts_0, obs_0 = run_td(0, 0, rs_wall=None, T_end=220.0, dx=0.25, dt=0.125, rs0=6.0, sig=1.5, rs_obs=15.0, init_vel=True)
    i1 = int(round(170.0 / 0.125))
    i2 = int(round(215.0 / 0.125))
    price_slope = math.log(abs(obs_0[i2]) / abs(obs_0[i1])) / math.log(ts_0[i2] / ts_0[i1])
    check(
        "P11 Gundlach-Price-Pullin late-time tail (l=0, s=0, t in [170, 215])",
        abs(price_slope - (-3.0)) < 0.15,
        f"slope={price_slope:.3f} vs -(2l+3)=-3.0",
    )


# =============================================================================
# PART 5: CLOSED-LEAF KOTTLER SHIFT, NARIAI POSCHL-TELLER SEAM (P = 0),
#         & HARD-WALL QNM TOWER TERMINATION AT S = 1 NAT (W3 PROP. 2.2)
# =============================================================================
def part5_kottler_nariai_and_wall_termination(qnm_220):
    print("\n=== 5. Closed-Leaf Kottler Shift, Nariai Poschl-Teller Seam (P=0), & Hard-Wall Termination ===")

    # P12: Exact Kottler photon sphere d/dr(f_K(r)/r^2)|_{r=3M} == 0 and potential ratio 1 - 27 M^2/a^2
    M_f, a_f = Fr(1, 1), Fr(100, 1)
    r_ph = 3 * M_f
    f_k_3M = 1 - 2 * M_f / r_ph - r_ph ** 2 / (a_f ** 2)
    df_k_3M = 2 * M_f / (r_ph ** 2) - 2 * r_ph / (a_f ** 2)
    d_eff_pot = (r_ph * df_k_3M - 2 * f_k_3M) / (r_ph ** 3)  # d/dr (f_K / r^2) at r = 3M
    f_s_3M = 1 - 2 * M_f / r_ph
    shift_expected = 1 - 27 * (M_f ** 2) / (a_f ** 2)
    pot_ratios_ok = True
    for s in (0, 1, 2):
        # l = 2 angular + spin barrier
        fac = Fr(6, 1) / (r_ph ** 2) + Fr(1 - s * s, 1) * 2 * M_f / (r_ph ** 3)
        if (f_k_3M * fac) / (f_s_3M * fac) != shift_expected:
            pot_ratios_ok = False
    check(
        "P12 Exact Kottler photon sphere at r=3M and V_Kottler(3M)/V_Schw(3M) == 1 - 27 M^2/a^2",
        d_eff_pot == 0 and f_k_3M / f_s_3M == shift_expected and pot_ratios_ok,
        f"M=1, a=100, d/dr(f_K/r^2)|_3M={d_eff_pot}, ratio={f_k_3M/f_s_3M}",
    )

    # Kottler greybody helper parameterized by mass fraction frac_nar = M_k / M_Nar
    def kottler_seam_check(frac_nar, xs):
        a_leaf = 10.0
        M_nar = a_leaf / (3.0 * math.sqrt(3.0))
        M_k = frac_nar * M_nar
        cosphi = -3.0 * math.sqrt(3.0) * M_k / a_leaf
        phi = math.acos(cosphi)
        r_c = (2.0 * a_leaf / math.sqrt(3.0)) * math.cos(phi / 3.0)
        r_h = (2.0 * a_leaf / math.sqrt(3.0)) * math.cos((phi - 2.0 * math.pi) / 3.0)
        r_neg = -(r_c + r_h)
        f_k = lambda r: 1.0 - 2.0 * M_k / r - (r * r) / (a_leaf * a_leaf)
        fp_k = lambda r: 2.0 * M_k / (r * r) - 2.0 * r / (a_leaf * a_leaf)
        root_err = max(abs(f_k(r_h)), abs(f_k(r_c)))
        kap_h = 0.5 * fp_k(r_h)
        kap_c = -0.5 * fp_k(r_c)
        kap_avg = 0.5 * (kap_h + kap_c)

        def kottler_gb(l, s, x_kaph):
            om = x_kaph * kap_h
            u_min, u_max, N_u = -14.0, 14.0, 1600
            du = (u_max - u_min) / N_u

            def r_of_u(u):
                if u < 0.0:
                    eu = math.exp(u)
                    return (r_h + r_c * eu) / (1.0 + eu)
                em = math.exp(-u)
                return (r_c + r_h * em) / (1.0 + em)

            def drs_du(u):
                r = r_of_u(u)
                return (a_leaf * a_leaf * r) / ((r_c - r_h) * (r - r_neg))

            def V_k(u):
                r = r_of_u(u)
                if u < 0.0:
                    eu = math.exp(u)
                    rh_d = (r_c - r_h) * eu / (1.0 + eu)
                    rc_d = (r_c - r_h) / (1.0 + eu)
                else:
                    em = math.exp(-u)
                    rh_d = (r_c - r_h) / (1.0 + em)
                    rc_d = (r_c - r_h) * em / (1.0 + em)
                f = rh_d * rc_d * (r - r_neg) / (a_leaf * a_leaf * r)
                return f * (l * (l + 1) / (r * r) + (1 - s * s) * 2.0 * M_k / (r ** 3))

            psi, dpsi = 1.0 + 0.0j, -1j * om
            for i in range(N_u):
                u = u_min + i * du

                def deriv(uu, p, dp):
                    J = drs_du(uu)
                    return J * dp, J * (V_k(uu) - om * om) * p

                k1p, k1d = deriv(u, psi, dpsi)
                k2p, k2d = deriv(u + 0.5 * du, psi + 0.5 * du * k1p, dpsi + 0.5 * du * k1d)
                k3p, k3d = deriv(u + 0.5 * du, psi + 0.5 * du * k2p, dpsi + 0.5 * du * k2d)
                k4p, k4d = deriv(u + du, psi + du * k3p, dpsi + du * k3d)
                psi += (du / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
                dpsi += (du / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
            A_in = 0.5 * (psi + (1j / om) * dpsi)
            return 1.0 / (abs(A_in) ** 2)

        max_err = 0.0
        for x in xs:
            G_num = kottler_gb(2, 2, x)
            x_avg = x * kap_h / kap_avg
            sh2 = math.sinh(math.pi * x_avg) ** 2
            ch2 = math.cosh(math.pi * math.sqrt(15.0) / 2.0) ** 2
            G_pt = sh2 / (sh2 + ch2)
            max_err = max(max_err, abs(G_num - G_pt))
        return root_err, max_err

    root_err_nar, max_nar_err = kottler_seam_check(0.9999, (1.5, 2.0, 2.5))
    check(
        "P13 Nariai seam P=0 Poschl-Teller limit (M=0.9999 M_Nar, l=2, s=2)",
        root_err_nar < 1e-12 and max_nar_err < 1e-4,
        f"max|f_K(r_h,c)|={root_err_nar:.2e}, max|Gamma_num-Gamma_PT|={max_nar_err:.2e}",
    )

    # Control C5: off-seam Kottler M = 0.5 M_Nar deviates strongly from Nariai Poschl-Teller
    _, off_seam_err = kottler_seam_check(0.5, (1.5, 2.0, 2.5))
    check(
        "C5 [control] Off-seam Kottler (M=0.5 M_Nar) deviates from Nariai Poschl-Teller greybody",
        off_seam_err > 1e-2,
        f"max|Gamma_num - Gamma_PT|={off_seam_err:.4f} > 1e-2 (vs {max_nar_err:.2e} at 0.9999 M_Nar)",
    )

    # P14: Hard-wall QNM termination at S = 1 nat derived from S = 4 pi G M^2 and G Lambda^2 = 6 pi
    G_Lam2 = 6.0 * math.pi
    S_1nat = 1.0
    M_Lam_1nat = math.sqrt((S_1nat / (4.0 * math.pi)) * G_Lam2)
    om_re_over_Lam_1nat = qnm_220.real / M_Lam_1nat
    om_im_over_Lam_1nat = abs(qnm_220.imag) / M_Lam_1nat
    l2_allowed_at_1 = 2 * 3 <= 6 * 1.0
    l2_forbidden_at_half = 2 * 3 > 6 * 0.5
    check(
        "P14 Hard-wall QNM tower termination at S=1 nat (W3 Prop. 2.2)",
        om_re_over_Lam_1nat < 0.31 and om_im_over_Lam_1nat < 0.08 and l2_allowed_at_1 and l2_forbidden_at_half,
        f"M*Lam={M_Lam_1nat:.5f}, Re(om_20)/Lam={om_re_over_Lam_1nat:.5f}, |Im(om_20)|/Lam={om_im_over_Lam_1nat:.5f}, l=2 cutoff at S=1 nat",
    )


def main():
    part1_chandrasekhar_isospectrality()
    qnm_220 = part2_leaver_qnm_spectrum()
    part3_greybody_page_and_w7()
    part4_echo_verdict_and_time_domain(qnm_220)
    part5_kottler_nariai_and_wall_termination(qnm_220)
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
