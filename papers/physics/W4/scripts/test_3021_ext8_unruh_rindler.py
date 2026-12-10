#!/usr/bin/env python3
r"""test_3021_ext8_unruh_rindler — Unruh effect, Deser-Levin closed-leaf thermality, Bisognano-Wichmann, CHM Mobius, and KS hard wall.

Serves: cross-checks for flat-E^4 Rindler circle thermality and §2 budget catenary (Thm. 28.2, Remark 2.6a),
  closed-leaf S^3(ell) Deser-Levin Unruh + Gibbons-Hawking thermality and all three §4a.2 detector spectra
  (§4a.2, §46, G1, S2), Bisognano-Wichmann modular flow (Kontorovich-Lebedev), Casini-Huerta-Myers SO(4,1)
  Mobius map, and KS hard step-wall Unruh cutoff (Remark 4.3a).

Conventions:
  - Euclidean E^4 coordinates (w, x, y, z) or polar (r, theta) in advance-space plane; natural units hbar = c = k_B = 1.
  - Conformal de Sitter weight Omega_dS(r) = 2 ell^2 / (ell^2 + r^2), H = 1/ell, T_GH = H/(2 pi).
  - Unruh-DeWitt detector response F(omega) = int_{-inf}^{inf} exp(-i omega s) W(s - i eps) ds.
  - Pure Python stdlib float64 / complex128 arithmetic with Simpson quadrature; tolerances stated per claim.

Pre-registered claims:
  P1 [numeric, tol 1e-11] Flat-E^4 circle x^2 + w^2 = a^{-2} (a = 1.7, beta_U = 2 pi/a): chord identity
     |X_1 - X_2|^2 == (4/a^2) sin^2((theta_1 - theta_2)/2) (tol 1e-15) and KMS Mittag-Leffler sum
     (pi/beta_U)^2 / sinh^2(pi z / beta_U) == sum_{k in Z} (z + i k beta_U)^{-2} (tol 1e-11).
  P2 [numeric, tol 1e-9] Tilted flat half-hyperplane Rindler lapse N(r) = a r (vanishing at r = 0) and
     §2 budget catenary x(w) = cosh(a w)/a: Simpson arc length s(w) matches sinh(a w)/a, finite-difference
     arc-length tangent (dw/ds, dx/ds) satisfies u_w^2 + u_x^2 == 1 and x(w(s))^2 - s^2 == a^{-2}, and
     finite-difference curvature kappa_cat(w) matches a / cosh^2(a w) (with kappa_cat(0) == a).
  P3 [numeric, tol 1e-10] Closed-leaf S^3(ell) Deser-Levin relation (ell = 2.5, sigma_0 in {0, 0.35, 0.9, 1.8})
     and Schwarzschild near-horizon limit (M = 3, r = 2 M (1 + 1e-8)): geodesic curvature
     a_geo = (1/Omega_dS) d/dr ln(r Omega_dS) and stereographic angle chi = atan2(-Y_4, Y_perp) satisfy
     a_geo == sinh(sigma_0)/ell == tan(chi)/ell, kappa_eff == 1/(Omega_dS r_0) == sqrt(a_geo^2 + H^2),
     T_eff == sqrt(T_U^2 + T_GH^2) == T_GH / cos(chi); and Schwarzschild hovering T_U(a_hover)/(T_H/N) -> 1.
  P4 [numeric, tol 1e-8] §4a.2 detector spectra at a = 1.5, H = 0.4, omega in {0.6, 1.4, 2.5}: S^3 mode sum
     for G_P(theta) matches -(1/(8 pi^2)) ln(2 sin(theta/2)) + 1/(32 pi^2) (tol 1e-8); Simpson quadrature on
     Im(s) = -beta/2 matches Planckian F_conf (tol 1e-13), F_{2 G_P} (tol 1e-8), and F_min (tol 1e-9);
     independent complex Simpson quadrature on asymmetric contour Im(s) = -beta/3 matches F_conf(+omega)
     and satisfies detailed balance F_conf(-omega)/F_conf(+omega) == exp(omega / T_eff) (tol 1e-12).
  P5 [numeric, tol 1e-14] Bisognano-Wichmann Kontorovich-Lebedev thermal propagator identity
     (1/pi^2) int_0^inf cosh(Om (pi - dtheta)) K_{i Om}(mu r_1) K_{i Om}(mu r_2) dOm == (1/(2 pi)) K_0(mu |X_1 - X_2|)
     at 3 configurations including dtheta = pi.
  P6 [numeric, tol 1e-10] Casini-Huerta-Myers SO(4,1) Mobius map phi: B^3(R) -> {x' > 0} (R = 2.3): conformal
     covariance Omega(X_1) Omega(X_2)/|Y_1 - Y_2|^2 == 1/|X_1 - X_2|^2 (tol 1e-15), center line (w,0,0,0) maps
     to circle x'^2 + w'^2 == R^2 (tol 1e-14), B^3(R) maps to x' > 0, and modular pullback of x' d_{w'} - w' d_{x'}
     at w = 0 equals ((R^2 - |x|^2)/(2 R)) d_w (tol 1e-10).
  P7 [numeric, tol 1e-11] KS hard step wall (Remark 4.3a): closed-form leaf-frame cutoff Wightman function
     W_Lam(t, r) matches momentum quadrature (tol 1e-11); Weber-Schafheitlin hard-wall suppression Phi(nu=1.2, Z)
     gives 1 - Phi(25) < 1e-9, 1 - Phi(10) < 1e-7, 0.45 < Phi(1) < 0.60, Phi(0.3) < 0.05; and finite lifetime
     excitation at Lam/a = 20 satisfies 0 < P_total^wall < 1 and 2 < a * tau_eff < 10.
  C1 [control] Wrong temperature beta_wrong = 1.5 beta_U breaks Mittag-Leffler agreement (> 0.1 rel err),
     and evaluating the Planckian spectrum at T_U alone (omitting T_GH) breaks the Deser-Levin detector match (> 0.05).
  C2 [control] Replacing cosh(Om (pi - dtheta)) with cosh(Om dtheta) breaks the Bisognano-Wichmann identity (> 0.1).
  C3 [control] Evaluating the Casini-Huerta-Myers Mobius map at an exterior point |x| > R maps to x' < 0
     (left Rindler wedge, violating x' > 0).
"""
import cmath
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def K_inu(nu, z, nsteps=500):
    """Exact integral representation K_{i nu}(z) = int_0^inf exp(-z cosh t) cos(nu t) dt via Simpson's rule."""
    tm = math.acosh(max(44.0 / max(z, 1e-6), 1.5)) + 0.5
    dt = tm / nsteps
    acc = 0.0
    for j in range(nsteps + 1):
        t = j * dt
        w = 1.0 if j in (0, nsteps) else (4.0 if j % 2 == 1 else 2.0)
        arg = z * math.cosh(t)
        if arg < 700.0:
            acc += w * math.exp(-arg) * math.cos(nu * t)
    return acc * (dt / 3.0)


def verify_part1_rindler_circle_and_budget():
    a = 1.7
    beta_U = 2.0 * math.pi / a
    max_chord_err = 0.0
    for th1, th2 in [(0.2, 1.3), (-0.5, 2.1), (1.0, 4.7)]:
        x1, w1 = math.cos(th1) / a, math.sin(th1) / a
        x2, w2 = math.cos(th2) / a, math.sin(th2) / a
        chord2 = (x1 - x2) ** 2 + (w1 - w2) ** 2
        want = (4.0 / (a * a)) * (math.sin(0.5 * (th1 - th2)) ** 2)
        max_chord_err = max(max_chord_err, abs(chord2 - want))

    def ml_sum(z, beta, K_cut=4000):
        rhs = 1.0 / (z * z)
        for k in range(1, K_cut + 1):
            rhs += 1.0 / ((z + 1j * k * beta) ** 2) + 1.0 / ((z - 1j * k * beta) ** 2)
        rhs += -2.0 / (beta * beta * (K_cut + 0.5))
        return rhs

    max_ml_err = 0.0
    for z in [0.7 - 0.3j, 1.4 - 0.9j, -0.5 - 1.2j]:
        lhs = ((math.pi / beta_U) / cmath.sinh(math.pi * z / beta_U)) ** 2
        rhs = ml_sum(z, beta_U)
        max_ml_err = max(max_ml_err, abs(lhs - rhs) / abs(lhs))

    check(
        "P1 Flat-E^4 Rindler circle chord identity and KMS Mittag-Leffler image sum (a=1.7)",
        max_chord_err < 1e-15 and max_ml_err < 1e-11,
        f"max_chord_err={max_chord_err:.2e}, max_ml_rel_err={max_ml_err:.2e}",
    )

    # P2: Tilted half-hyperplane lapse N(r) = a*r and §2 budget catenary x(w) = cosh(a w)/a from curve definition
    dtau = 1e-4
    max_lapse_err = 0.0
    for r_val in [0.0, 0.5, 1.8]:
        th0 = 0.6
        # 4th-order central derivative of (r cos(th(tau)), r sin(th(tau))) at tau=0
        p_m2 = (r_val * math.cos(th0 - 2.0 * a * dtau), r_val * math.sin(th0 - 2.0 * a * dtau))
        p_m1 = (r_val * math.cos(th0 - a * dtau), r_val * math.sin(th0 - a * dtau))
        p_p1 = (r_val * math.cos(th0 + a * dtau), r_val * math.sin(th0 + a * dtau))
        p_p2 = (r_val * math.cos(th0 + 2.0 * a * dtau), r_val * math.sin(th0 + 2.0 * a * dtau))
        vx = (p_m2[0] - 8.0 * p_m1[0] + 8.0 * p_p1[0] - p_p2[0]) / (12.0 * dtau)
        vw = (p_m2[1] - 8.0 * p_m1[1] + 8.0 * p_p1[1] - p_p2[1]) / (12.0 * dtau)
        N_num = math.hypot(vx, vw)
        max_lapse_err = max(max_lapse_err, abs(N_num - a * r_val))

    def x_cat(w):
        return math.cosh(a * w) / a

    def fd1_4(fn, u, h):
        return (-fn(u + 2.0 * h) + 8.0 * fn(u + h) - 8.0 * fn(u - h) + fn(u - 2.0 * h)) / (12.0 * h)

    def fd2_4(fn, u, h):
        return (-fn(u + 2.0 * h) + 16.0 * fn(u + h) - 30.0 * fn(u) + 16.0 * fn(u - h) - fn(u - 2.0 * h)) / (12.0 * h * h)

    dw = 1e-3
    max_arc_err = 0.0
    max_u_err = 0.0
    max_hyp_err = 0.0
    max_kap_err = 0.0
    for w_val in [0.0, 0.4, 1.1, 2.3]:
        # Arc length s(w) via direct Simpson quadrature of sqrt(1 + x'(u)^2) on [0, w]
        if w_val == 0.0:
            s_num = 0.0
        else:
            N_s = 2000
            du = w_val / N_s
            acc = 0.0
            for j in range(N_s + 1):
                u = j * du
                wt = 1.0 if j in (0, N_s) else (4.0 if j % 2 == 1 else 2.0)
                xp_u = fd1_4(x_cat, u, dw)
                acc += wt * math.hypot(1.0, xp_u)
            s_num = acc * (du / 3.0)
        s_exact = math.sinh(a * w_val) / a
        max_arc_err = max(max_arc_err, abs(s_num - s_exact))

        # 4th-order finite-difference curvature kappa = x'' / (1 + x'^2)^{3/2} from x_cat(w) alone
        xp = fd1_4(x_cat, w_val, dw)
        xpp = fd2_4(x_cat, w_val, 2.0 * dw)
        kap_num = xpp / ((1.0 + xp * xp) ** 1.5)
        kap_want = a / (math.cosh(a * w_val) ** 2)
        max_kap_err = max(max_kap_err, abs(kap_num - kap_want))

        # Arc-length parameterization (w(s), x(w(s))) with w(s) = asinh(a s)/a:
        ds = 1e-3
        s0 = s_exact
        w_of_s = lambda ss: math.asinh(a * ss) / a
        x_of_s = lambda ss: x_cat(w_of_s(ss))
        u_w_fd = fd1_4(w_of_s, s0, ds)
        u_x_fd = fd1_4(x_of_s, s0, ds)
        max_u_err = max(max_u_err, abs(u_w_fd * u_w_fd + u_x_fd * u_x_fd - 1.0))
        max_hyp_err = max(max_hyp_err, abs(x_cat(w_val) ** 2 - s_num * s_num - 1.0 / (a * a)))

    check(
        "P2 Rindler lapse N(r)=a*r and §2 budget catenary x(w)=cosh(a w)/a: arc length, u_w^2+u_x^2=1, hyperbola, kappa",
        max_lapse_err < 1e-9 and max_arc_err < 1e-9 and max_u_err < 1e-9 and max_hyp_err < 1e-9 and max_kap_err < 1e-7,
        f"lapse={max_lapse_err:.2e}, arc={max_arc_err:.2e}, u^2-1={max_u_err:.2e}, hyp={max_hyp_err:.2e}, kap={max_kap_err:.2e}",
    )

    # Return wrong-temperature ML error for C1 (beta_wrong = 1.5 beta_U at z = 1.4 - 0.9j)
    z_ctrl = 1.4 - 0.9j
    lhs_true = ((math.pi / beta_U) / cmath.sinh(math.pi * z_ctrl / beta_U)) ** 2
    rhs_wrong = ml_sum(z_ctrl, 1.5 * beta_U)
    return abs(lhs_true - rhs_wrong) / abs(lhs_true)


def verify_part2_deser_levin_and_4a2_fields(ml_wrong_beta_err):
    ell = 2.5
    H = 1.0 / ell
    T_GH = H / (2.0 * math.pi)

    def Om_dS(r):
        return (2.0 * ell * ell) / (ell * ell + r * r)

    max_dl_err = 0.0
    dr = 1e-3
    ln_rOm = lambda r: math.log(r * Om_dS(r))
    for sigma_0 in [0.0, 0.35, 0.9, 1.8]:
        r0 = ell * math.exp(-sigma_0)
        Om0 = Om_dS(r0)
        R_eff = Om0 * r0
        kappa_eff = 1.0 / R_eff
        # 4th-order central derivative for geodesic curvature a_geo = (1/Om(r0)) d/dr[ln(r Om(r))]|_{r0}
        dlnR_dr = (-ln_rOm(r0 + 2.0 * dr) + 8.0 * ln_rOm(r0 + dr) - 8.0 * ln_rOm(r0 - dr) + ln_rOm(r0 - 2.0 * dr)) / (12.0 * dr)
        a_geo = dlnR_dr / Om0
        # Stereographic lift onto S^4(ell): (Y_perp, Y_4)
        Y_perp = Om0 * r0
        Y_4 = ell * (r0 * r0 - ell * ell) / (ell * ell + r0 * r0)
        chi = math.atan2(-Y_4, Y_perp)
        T_eff = kappa_eff / (2.0 * math.pi)
        T_U = a_geo / (2.0 * math.pi)
        max_dl_err = max(
            max_dl_err,
            abs(a_geo - math.sinh(sigma_0) / ell),
            abs(a_geo - math.tan(chi) / ell),
            abs(kappa_eff - math.cosh(sigma_0) / ell),
            abs(kappa_eff - math.hypot(a_geo, H)),
            abs(T_eff - T_GH / math.cos(chi)),
            abs(T_eff - math.hypot(T_U, T_GH)),
        )

    # Schwarzschild Flamm near-horizon Unruh limit: a_hover = f'(r)/(2 sqrt(f(r)))
    M_bh = 3.0
    kappa_flamm = 1.0 / (4.0 * M_bh)
    T_H = kappa_flamm / (2.0 * math.pi)
    eps = 1e-8
    r_near = 2.0 * M_bh * (1.0 + eps)
    N_near = math.sqrt(1.0 - 2.0 * M_bh / r_near)
    a_hover = M_bh / (r_near * r_near * N_near)
    ratio_schw = (a_hover / (2.0 * math.pi)) / (T_H / N_near)

    check(
        "P3 Closed-leaf S^3(ell) Deser-Levin from conformal geodesic curvature & Schwarzschild near-horizon limit",
        max_dl_err < 1e-10 and abs(ratio_schw - 1.0) < 3.0 * eps,
        f"max_dl_err={max_dl_err:.2e}, Schwarzschild T_U/(T_H/N)={ratio_schw:.10f}",
    )

    # P4: All three §4a.2 detector spectra + asymmetric contour detailed balance
    theta_test = 1.1
    chord_test = 2.0 * math.sin(0.5 * theta_test)
    gp_modes = sum((1.0 / (4.0 * (n * n - 1))) * math.sin(n * theta_test) / math.sin(theta_test) for n in range(2, 30001)) / (2.0 * math.pi**2)
    gp_exact = -math.log(chord_test) / (8.0 * math.pi**2) + 1.0 / (32.0 * math.pi**2)
    gp_mode_err = abs(gp_modes - gp_exact)

    a_acc = 1.5
    kappa = math.hypot(a_acc, H)
    beta = 2.0 * math.pi / kappa
    T_eff = 1.0 / beta
    T_U_only = a_acc / (2.0 * math.pi)
    max_conf_err = 0.0
    max_gp_err = 0.0
    max_min_err = 0.0
    max_asym_contour_err = 0.0
    max_db_err = 0.0
    min_wrong_T_err = float("inf")
    for omega in [0.6, 1.4, 2.5]:
        xmax = 40.0 / kappa
        N = 6000
        dx = xmax / N
        acc_conf = 0.0
        acc_gp_tail = 0.0
        for j in range(N + 1):
            x = j * dx
            w = 1.0 if j in (0, N) else (4.0 if j % 2 == 1 else 2.0)
            c = math.cos(omega * x)
            acc_conf += w * c * (kappa * kappa) / (16.0 * math.pi**2 * (math.cosh(0.5 * kappa * x) ** 2))
            acc_gp_tail += w * c * (-(1.0 / (4.0 * math.pi**2)) * math.log(1.0 + math.exp(-kappa * x)))
        f_conf_num = math.exp(-0.5 * omega * beta) * 2.0 * acc_conf * (dx / 3.0)
        f_2gp_num = math.exp(-0.5 * omega * beta) * (kappa / (4.0 * math.pi**2 * omega**2) + 2.0 * acc_gp_tail * (dx / 3.0))
        f_min_num = f_conf_num + (H * H) * f_2gp_num

        f_conf_exact = omega / (2.0 * math.pi * (math.exp(omega / T_eff) - 1.0))
        f_2gp_exact = 1.0 / (2.0 * math.pi * omega * (math.exp(omega / T_eff) - 1.0))
        f_min_exact = (omega * omega + H * H) / (2.0 * math.pi * omega * (math.exp(omega / T_eff) - 1.0))

        # Independent complex Simpson quadrature along asymmetric contour Im(s) = -beta/3
        # where G_conf(x - i beta/3) is genuinely complex and non-even in x:
        c_shift = 1.0 / 3.0
        N_a = 4000
        dx_a = (2.0 * xmax) / N_a
        acc_abs = 0j
        acc_emi = 0j
        for j in range(N_a + 1):
            x = -xmax + j * dx_a
            w = 1.0 if j in (0, N_a) else (4.0 if j % 2 == 1 else 2.0)
            s_val = complex(x, -c_shift * beta)
            sh = cmath.sinh(0.5 * kappa * s_val)
            G_val = -(kappa * kappa) / (16.0 * math.pi**2 * sh * sh)
            acc_abs += w * cmath.exp(-1j * omega * s_val) * G_val
            acc_emi += w * cmath.exp(+1j * omega * s_val) * G_val
        f_abs_asym = acc_abs * (dx_a / 3.0)
        f_emi_asym = acc_emi * (dx_a / 3.0)
        max_asym_contour_err = max(max_asym_contour_err, abs(f_abs_asym - f_conf_exact) / f_conf_exact)
        db_ratio = f_emi_asym / f_abs_asym
        max_db_err = max(max_db_err, abs(db_ratio - math.exp(omega / T_eff)) / math.exp(omega / T_eff))

        max_conf_err = max(max_conf_err, abs(f_conf_num - f_conf_exact) / f_conf_exact)
        max_gp_err = max(max_gp_err, abs(f_2gp_num - f_2gp_exact) / f_2gp_exact)
        max_min_err = max(max_min_err, abs(f_min_num - f_min_exact) / f_min_exact)

        f_wrong_TU = omega / (2.0 * math.pi * (math.exp(omega / T_U_only) - 1.0))
        min_wrong_T_err = min(min_wrong_T_err, abs(f_conf_num - f_wrong_TU) / f_conf_num)

    check(
        "P4 §4a.2 detector spectra (G_conf, 2 G_P, G_min), G_P mode sum, and asymmetric-contour detailed balance",
        gp_mode_err < 1e-8
        and max_conf_err < 1e-13
        and max_gp_err < 1e-8
        and max_min_err < 1e-9
        and max_asym_contour_err < 1e-12
        and max_db_err < 1e-12,
        f"gp_mode={gp_mode_err:.2e}, conf={max_conf_err:.2e}, 2GP={max_gp_err:.2e}, min={max_min_err:.2e}, "
        f"asym_contour={max_asym_contour_err:.2e}, db_err={max_db_err:.2e}",
    )

    # C1 [control]: Wrong temperature in Mittag-Leffler sum and omitting T_GH in Deser-Levin Planckian formula
    check(
        "C1 [control] Wrong temperature beta=1.5 beta_U breaks Mittag-Leffler sum; T_U alone breaks Deser-Levin spectrum",
        ml_wrong_beta_err > 0.1 and min_wrong_T_err > 0.05,
        f"ml_wrong_beta_rel_err={ml_wrong_beta_err:.3f}, min_rel_err(T_U only)={min_wrong_T_err:.3f}",
    )


def verify_part3_bisognano_wichmann_and_mobius():
    max_bw_err = 0.0
    bw_wrong_err = 0.0
    for idx, (mu, r1, r2, dth) in enumerate([(0.8, 1.5, 1.5, 1.7), (1.5, 1.1, 0.7, 2.3), (1.1, 0.9, 1.3, math.pi)]):
        om_max = 36.0 / dth
        N = 300
        dom = om_max / N
        acc = 0.0
        acc_wrong = 0.0
        for j in range(N + 1):
            om = j * dom
            w = 1.0 if j in (0, N) else (4.0 if j % 2 == 1 else 2.0)
            k1 = K_inu(om, mu * r1, nsteps=380)
            k2 = K_inu(om, mu * r2, nsteps=380)
            acc += w * math.cosh(om * (math.pi - dth)) * k1 * k2
            if idx == 0:
                acc_wrong += w * math.cosh(om * dth) * k1 * k2
        lhs = acc * (dom / 3.0) / (math.pi**2)
        dist = math.sqrt(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * math.cos(dth))
        rhs = K_inu(0.0, mu * dist, nsteps=500) / (2.0 * math.pi)
        max_bw_err = max(max_bw_err, abs(lhs - rhs) / rhs)
        if idx == 0:
            lhs_wrong = acc_wrong * (dom / 3.0) / (math.pi**2)
            bw_wrong_err = abs(lhs_wrong - rhs) / rhs

    check(
        "P5 Bisognano-Wichmann Kontorovich-Lebedev thermal propagator identity (incl. dtheta=pi)",
        max_bw_err < 1e-14,
        f"max_rel_err={max_bw_err:.2e}",
    )

    # C2 [control]: Wrong KMS periodicity cosh(Om * dtheta) breaks Bisognano-Wichmann identity
    check(
        "C2 [control] Replacing cosh(Om(pi - dtheta)) with cosh(Om dtheta) breaks Bisognano-Wichmann identity",
        bw_wrong_err > 0.1,
        f"rel_err_wrong={bw_wrong_err:.3e}",
    )

    # P6: Casini-Huerta-Myers SO(4,1) Mobius map B^3(R) -> right Rindler half-leaf {x' > 0}
    R = 2.3

    def phi(X):
        w, x, y, z = X
        den = w * w + (x + R) ** 2 + y * y + z * z
        Om = 2.0 * R * R / den
        return (Om * w, Om * (x + R) - R, Om * y, Om * z), Om

    X1 = (0.3, 0.5, -0.7, 0.4)
    X2 = (-0.6, -0.2, 0.8, 0.9)
    Y1, Om1 = phi(X1)
    Y2, Om2 = phi(X2)
    d2_X = sum((a - b) ** 2 for a, b in zip(X1, X2))
    d2_Y = sum((a - b) ** 2 for a, b in zip(Y1, Y2))
    cov_err = abs((Om1 * Om2 / d2_Y) - (1.0 / d2_X))

    max_circ_err = 0.0
    for w_val in [-3.1, -0.5, 0.0, 1.4, 5.2]:
        Yw, _ = phi((w_val, 0.0, 0.0, 0.0))
        max_circ_err = max(max_circ_err, abs(Yw[0] ** 2 + Yw[1] ** 2 - R * R), abs(Yw[2]), abs(Yw[3]))

    eps = 1e-7
    max_chm_err = 0.0
    in_wedge = True
    for x, y, z in [(0.0, 0.0, 0.0), (0.6, -0.4, 0.5), (-1.1, 0.7, -0.3)]:
        Y0, _ = phi((0.0, x, y, z))
        if not (x * x + y * y + z * z < R * R and Y0[1] > 0.0):
            in_wedge = False
        Yp, _ = phi((eps, x, y, z))
        Ym, _ = phi((-eps, x, y, z))
        dw_prime_dw = (Yp[0] - Ym[0]) / (2.0 * eps)
        pullback_coeff = Y0[1] / dw_prime_dw
        want_coeff = (R * R - (x * x + y * y + z * z)) / (2.0 * R)
        max_chm_err = max(max_chm_err, abs(pullback_coeff - want_coeff))

    check(
        "P6 Casini-Huerta-Myers SO(4,1) Mobius map B^3(R)->{x'>0}: covariance, center circle, modular pullback",
        cov_err < 1e-15 and max_circ_err < 1e-14 and in_wedge and max_chm_err < 1e-10,
        f"cov_err={cov_err:.2e}, circ_err={max_circ_err:.2e}, pullback_err={max_chm_err:.2e}",
    )

    # C3 [control]: Exterior point |x| > R maps to x' < 0 (left Rindler wedge)
    Y_ext, _ = phi((0.0, 3.0, 0.5, -0.4))
    check(
        "C3 [control] Exterior point |x| > R maps into left Rindler wedge (x' < 0)",
        Y_ext[1] < 0.0,
        f"x'={Y_ext[1]:+.6f} < 0",
    )


def verify_part4_hard_wall_unruh():
    max_w_err = 0.0
    for t, r, Lam in [(0.7, 1.3, 12.0), (1.8, 0.4, 25.0), (0.5, 0.5, 10.0)]:
        N = 4000
        dk = Lam / N
        acc = 0j
        for j in range(N + 1):
            k = j * dk
            w = 1.0 if j in (0, N) else (4.0 if j % 2 == 1 else 2.0)
            acc += w * (math.sin(k * r) / r) * cmath.exp(-1j * k * t)
        num = acc * (dk / 3.0) / (4.0 * math.pi**2)
        t1 = -1j * Lam if abs(r - t) < 1e-12 else (1.0 - cmath.exp(1j * Lam * (r - t))) / (r - t)
        t2 = (1.0 - cmath.exp(-1j * Lam * (r + t))) / (r + t)
        ana = (t1 + t2) / (8.0 * math.pi**2 * r)
        max_w_err = max(max_w_err, abs(num - ana))

    nu = 1.2

    def Phi_wall(nu_val, Zmax):
        u_min = -10.0
        u_max = math.log(Zmax)
        N = 200
        du = (u_max - u_min) / N
        acc = 0.0
        for j in range(N + 1):
            u = u_min + j * du
            z = math.exp(u)
            w = 1.0 if j in (0, N) else (4.0 if j % 2 == 1 else 2.0)
            kv = K_inu(nu_val, z, nsteps=320)
            acc += w * (z * z) * (kv * kv)
        return (acc * (du / 3.0)) / (math.pi * nu_val / (2.0 * math.sinh(math.pi * nu_val)))

    phi_25 = Phi_wall(nu, 25.0)
    phi_10 = Phi_wall(nu, 10.0)
    phi_4 = Phi_wall(nu, 4.0)
    phi_1 = Phi_wall(nu, 1.0)
    phi_03 = Phi_wall(nu, 0.3)

    Z_lam = 20.0
    u_min, u_max, N = -10.0, math.log(Z_lam), 240
    du = (u_max - u_min) / N
    acc_P = 0.0
    for j in range(N):
        u = u_min + j * du
        z = math.exp(u)
        w = 1.0 if j == 0 else (4.0 if j % 2 == 1 else 2.0)
        kv = K_inu(nu, z, nsteps=320)
        acc_P += w * (z * z) * (kv * kv) * math.acosh(Z_lam / z)
    P_tot = (math.exp(-math.pi * nu) / (math.pi**2)) * acc_P * (du / 3.0)
    F_planck_a1 = nu / (2.0 * math.pi * (math.exp(2.0 * math.pi * nu) - 1.0))
    tau_eff = P_tot / F_planck_a1

    p7_ok = (
        max_w_err < 1e-11
        and abs(1.0 - phi_25) < 1e-9
        and abs(1.0 - phi_10) < 1e-7
        and 0.45 < phi_1 < 0.60
        and phi_03 < 0.05
        and 0.0 < P_tot < 1.0
        and 2.0 < tau_eff < 10.0
    )
    check(
        "P7 KS hard step wall: W_Lam(t,r) closed form, Phi(nu=1.2, Z) profile, and finite P_total^wall at Lam/a=20",
        p7_ok,
        f"W_err={max_w_err:.2e}, Phi(25,10,4,1,0.3)=({phi_25:.8f},{phi_10:.7f},{phi_4:.5f},{phi_1:.5f},{phi_03:.5f}), "
        f"P_tot={P_tot:.4e}, a*tau_eff={tau_eff:.4f}",
    )


if __name__ == "__main__":
    ml_wrong_err = verify_part1_rindler_circle_and_budget()
    verify_part2_deser_levin_and_4a2_fields(ml_wrong_err)
    verify_part3_bisognano_wichmann_and_mobius()
    verify_part4_hard_wall_unruh()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
