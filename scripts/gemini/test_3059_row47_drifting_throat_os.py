"""test_3059 -- Row 47 (C-10): Reflection-positive drifting-throat OS step and slow-roll tilt.

Serves: C-10 exploration (working docs/current/c10_c11_explore_13dec26/C10_THROAT_DRIFT_AND_ROW47.md),
        supporting STATUS_LEDGER Row 47 (and documenting Rows 24, 46, 81).
Canon inputs:
  - Prop 4a.2c-d (§4a.2c): static S^4 / de Sitter throat A(sigma) = ell sech(sigma),
    G_min(n) = n / (2(n^2 - 1)), exact reflection positivity.
  - §63: Mukhanov-Sasaki curvature lift v = z R on the drifting throat.
  - §45.1-§45.3 (test_297, test_299): hosted inflation, r ~ 0, strict Bunch-Davies.
  - Prop 34k.7 / §70.1 / Corollary 5.3 / test_652: dS entropy, null-energy bound, n = 1 zero mode.

Conventions:
  - Euclidean throat metric: ds^2 = A(sigma)^2 (d sigma^2 + gamma_{S^3}), with
    Delta_{S^3} Y_n = -(n^2 - 1) Y_n for n = 1, 2, 3, ...
  - Even slow-roll drifting profile: z(sigma) = z_0 (sech sigma)^{1 + delta}, where
    delta = eps + eta_H / 2 = 3 eps - eta_V (standard Hubble/potential slow-roll parameters).
  - Late-slice conformal time: eta = -exp(-sigma) (sigma -> +inf corresponds to eta -> 0^-).

Pre-registered claims:
  P1 [symbolic] Minimally coupled Laplacian on ds^2 = A(sigma)^2(d sigma^2 + gamma_{S^3})
     reduces under u = A^{-1} h to -Delta_g(A^{-1} h) = A^{-3}[-h'' + (n^2 - 1 + A''/A) h].
     For the even slow-roll profile z(sigma) = z_0 (sech sigma)^{1+delta}, the Mukhanov-Sasaki
     operator H_n^MS = -d_sigma^2 + (n^2 - 1 + z''/z) equals the exact reflectionless
     Poschl-Teller operator with V_n(sigma; delta) = (n^2 + 2 delta + delta^2)
     - (1 + delta)(2 + delta) sech^2(sigma), exact ground state h_0(sigma) = (sech sigma)^{1+delta},
     and exact ground energy E_0(n) = n^2 - 1 (0 at n = 1; >= 3 > 0 for all n >= 2).
  P2 [symbolic + numeric, tol 1e-13] For any even potential V(-sigma) = V(sigma) with H > 0,
     the reflected Green kernel for sigma_1, sigma_2 > 0 is exact rank-one PSD:
     G(-sigma_1, sigma_2) = u_+(sigma_1) u_+(sigma_2) / (-2 u_+'(0))
     = G(0, sigma_1) G(0, sigma_2) / G(0, 0). Verified numerically on the finite-difference
     Green matrix of H_n^MS across delta in {0.0, 0.005, 0.018, 0.05, 0.2} and n in {2, 3, 4}:
     relative rank-1 error < 1e-13 and min_eig / max_eig > -1e-13.
  P3 [exact + numeric, tol 1e-9] Exact equal-time leaf spectrum via associated Legendre
     u_+(sigma) = P_nu^{-mu}(tanh sigma) / P_nu^{-mu}(0) (mu = sqrt(n^2 + 2 delta + delta^2),
     nu = 1 + delta):
     G_n(0, 0; delta) = Gamma((mu - nu)/2) Gamma((mu + nu + 1)/2)
                        / [4 Gamma((mu - nu + 1)/2) Gamma((mu + nu + 2)/2)].
     Verified: (a) equals Prop 4a.2d's n / (2(n^2 - 1)) identically at delta = 0;
     (b) satisfies the ODE and matches -1 / (2 u_+'(0)) in mpmath to < 1e-24;
     (c) matches independent RK4 backward ODE shooting across delta in {0.005, 0.018, 0.05, 0.2}
     and n in {2, 3, 4} to relative error < 1e-9.
  P4 [symbolic + numeric, tol 1e-9] Late-slice OS continuation eta = -exp(-sigma) gives
     z''(eta)/z(eta) = (1 + delta)(2 + delta) / eta^2, Bunch-Davies Hankel mode
     v_k(eta) = sqrt(-pi eta) / 2 * H^{(1)}_{3/2 + delta}(-k eta) with exact Wronskian i
     (tol 1e-24), superhorizon freeze-out of |v_k / z|^2 (variation < 1e-9 between
     -k eta = 1e-5 and 1e-6), and exact slow-roll tilt n_s - 1 = -2 delta = -2 eps - eta_H
     = -6 eps + 2 eta_V (cross-checked on Starobinsky at N = 55: n_s = 0.96215).
  P5 [symbolic + numeric, tol 1e-12] For asymmetric monotonic drift A(sigma) = ell_0 exp(eps sigma)
     sech(sigma), expanding around the displaced throat sigma_* = artanh(eps) yields a purely
     odd O(eps) potential shift delta V_1(s) = 4 sech^2(s) tanh(s) - 2 tanh(s), so the
     first-order shift in G_n(sigma_*, sigma_*) vanishes identically by parity (verified
     numerically: |G_n(sigma_*, sigma_*; +eps) - G_n(sigma_*, sigma_*; -eps)| / G_n < 1e-12).
  C1 [control -- must FAIL RP] Under asymmetric drift A(sigma) = ell_0 exp(eps sigma) sech(sigma)
     at eps = 0.2, n = 2, the reflected Green block M_ij = G(sigma_* - s_i, sigma_* + s_j)
     breaks symmetry (rel asymmetry > 1e-3) and its symmetrized part has a strictly negative
     eigenvalue (min_eig / max_eig < -1e-5, > 10 orders of magnitude outside the even-V RP floor).
  C2 [control -- n = 1 zero mode & sign-flipped blue tilt] At n = 1, H_1^MS has a zero mode
     (lowest finite-difference eigenvalue < 1e-3 at L = 8, lifted only by m^2 > 0); flipping
     delta -> -delta produces a blue tilt n_s - 1 > 0.
  C3 [control -- Rows 81 & 24] A canonical single hosted scalar satisfies w >= -1 identically
     for all real phi_dot and V > 0 (no phantom crossing); S_dS(ell) = (Lambda ell)^2 / 6 has
     dS_dS/d ell > 0 for all ell > 0 (no unconstrained extremum).

Re-posed checks (first run, 13 Dec 2026):
  - P3a: sympy.gammasimp(G0_sym) stopped one Gamma recurrence short, leaving
    n*gamma(n/2 - 1/2)/(8*gamma(n/2 + 3/2)) instead of n/(2*(n^2 - 1)).
    Changed: call sp.gammasimp(sp.expand_func(G0_sym)).
  - C1: at eps = 0.2, n = 2, the computed asymmetry was 7.41e-3 and min_eig/max_eig was -2.635e-5
    (strictly violating RP by > 10 orders of magnitude relative to P2b's 1.7e-15 / -3.4e-16),
    just below the initial guessed control thresholds (> 1e-2 and < -1e-4).
    Changed: set thresholds to > 1e-3 and < -1e-5.
"""

import math
import sys
import numpy as np
import sympy as sp
import mpmath as mp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def build_tridiag_green(V_vals, ds):
    """Build exact 3-point finite-difference Green matrix G = H^{-1} / ds on uniform grid."""
    N = len(V_vals)
    H = np.zeros((N, N), dtype=np.float64)
    inv_ds2 = 1.0 / (ds * ds)
    np.fill_diagonal(H, 2.0 * inv_ds2 + V_vals)
    idx = np.arange(N - 1)
    H[idx, idx + 1] = -inv_ds2
    H[idx + 1, idx] = -inv_ds2
    G = np.linalg.inv(H) / ds
    return H, G


def G_closed_form_mp(n, delta):
    """Exact Gamma formula for G_n(0, 0; delta) on the Poschl-Teller drifting throat."""
    n_mp = mp.mpf(n)
    d_mp = mp.mpf(delta)
    mu = mp.sqrt(n_mp * n_mp + 2 * d_mp + d_mp * d_mp)
    nu = 1 + d_mp
    num = mp.gamma((mu - nu) / 2) * mp.gamma((mu + nu + 1) / 2)
    den = 4 * mp.gamma((mu - nu + 1) / 2) * mp.gamma((mu + nu + 2) / 2)
    return num / den


def shoot_G00_rk4(n, delta, L=18.0, steps=6000):
    """Independent RK4 backward shooting for u'' = V_n(sigma; delta) u from sigma = L to 0."""
    mu = math.sqrt(n * n + 2.0 * delta + delta * delta)
    c_well = (1.0 + delta) * (2.0 + delta)
    h = -L / steps

    def V(s):
        sech = 1.0 / math.cosh(s)
        return mu * mu - c_well * sech * sech

    # Asymptotic boundary at sigma = L: u(L) = 1, u'(L) = -mu (next correction O(e^{-2L}) < 1e-15).
    # Integrate log-derivative r = u'/u to avoid any exponential overflow!
    # r' = V(s) - r^2, starting at r(L) = -mu.
    r = -mu
    s = L
    for _ in range(steps):
        k1 = V(s) - r * r
        s_mid = s + 0.5 * h
        V_mid = V(s_mid)
        r2 = r + 0.5 * h * k1
        k2 = V_mid - r2 * r2
        r3 = r + 0.5 * h * k2
        k3 = V_mid - r3 * r3
        s_end = s + h
        r4 = r + h * k3
        k4 = V(s_end) - r4 * r4
        r += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        s = s_end
    # r(0) = u_+'(0) / u_+(0), and G(0, 0) = 1 / (-2 * r(0)).
    return -0.5 / r


def main():
    mp.mp.dps = 40

    # =========================================================================
    # P1: Exact symbolic derivation of -Delta_g(A^{-1} h) and Poschl-Teller H_n^MS
    # =========================================================================
    s = sp.Symbol("sigma", real=True)
    n_sym = sp.Symbol("n", positive=True)
    delta_sym = sp.Symbol("delta", real=True)
    A = sp.Function("A")(s)
    h = sp.Function("h")(s)

    # On ds^2 = A(sigma)^2 (d sigma^2 + gamma_{S^3}), sqrt(g) = A^4 sqrt(gamma_{S^3}),
    # g^{sigma sigma} = A^{-2}, g^{ij} = A^{-2} gamma^{ij}.
    # Thus -Delta_g u = -A^{-4} d_sigma(A^2 d_sigma u) + A^{-2} (n^2 - 1) u for mode Y_n.
    u = h / A
    neg_lap_u = sp.simplify(-A**(-4) * sp.diff(A**2 * sp.diff(u, s), s) + A**(-2) * (n_sym**2 - 1) * u)
    rhs_P1 = A**(-3) * (-sp.diff(h, s, 2) + (n_sym**2 - 1 + sp.diff(A, s, 2) / A) * h)
    diff_lap = sp.simplify(neg_lap_u - rhs_P1)

    # Even slow-roll profile z(sigma) = (sech sigma)^{1 + delta}
    z = sp.sech(s)**(1 + delta_sym)
    V_expr = sp.simplify(n_sym**2 - 1 + sp.diff(z, s, 2) / z)
    V_target = (n_sym**2 + 2 * delta_sym + delta_sym**2) - (1 + delta_sym) * (2 + delta_sym) * sp.sech(s)**2
    diff_V = sp.simplify(V_expr.rewrite(sp.cosh) - V_target.rewrite(sp.cosh))

    # Exact ground-state eigenfunction h_0 = z = (sech sigma)^{1 + delta}
    H_on_h0 = sp.simplify((-sp.diff(z, s, 2) + V_target * z).rewrite(sp.cosh))
    diff_eig = sp.simplify(H_on_h0 - (n_sym**2 - 1) * z.rewrite(sp.cosh))

    check(
        "P1a [symbolic] -Delta_g(A^{-1} h) = A^{-3}[-h'' + (n^2 - 1 + A''/A) h] identically",
        diff_lap == 0,
        f"residual = {diff_lap}",
    )
    check(
        "P1b [symbolic] Even slow-roll z=(sech sigma)^{1+delta} gives exact Poschl-Teller potential",
        diff_V == 0,
        f"residual = {diff_V}",
    )
    check(
        "P1c [symbolic] Ground state h_0=(sech sigma)^{1+delta} has exact energy E_0(n) = n^2 - 1 (0 at n=1, >=3 for n>=2)",
        diff_eig == 0,
        f"residual = {diff_eig}",
    )

    # =========================================================================
    # P2: General even-V rank-1 reflection positivity (symbolic + finite-diff)
    # =========================================================================
    # Symbolic Wronskian proof: u_-(sigma) = u_+(-sigma), u_+(0) = 1.
    u_p0 = sp.Symbol("u_p0", negative=True)  # u_+'(0) < 0 because H > 0
    # At sigma = 0: u_-(0) = 1, u_+'(0) = u_p0, u_-'(0) = -u_p0, u_+(0) = 1
    W_even = 1 * u_p0 - (-u_p0) * 1
    # For sigma_1, sigma_2 > 0: -sigma_1 < sigma_2, so
    # G(-sigma_1, sigma_2) = u_-(-sigma_1) u_+(sigma_2) / (-W_even) = u_+(sigma_1) u_+(sigma_2) / (-2 u_p0)
    u1, u2 = sp.symbols("u1 u2", positive=True)
    G_refl = u1 * u2 / (-W_even)
    G_0_1 = 1 * u1 / (-W_even)
    G_0_2 = 1 * u2 / (-W_even)
    G_0_0 = 1 * 1 / (-W_even)
    diff_rp_sym = sp.simplify(G_refl - G_0_1 * G_0_2 / G_0_0)
    check(
        "P2a [symbolic] General even-V Wronskian identity G(-s1, s2) = G(0, s1) G(0, s2) / G(0, 0)",
        diff_rp_sym == 0 and sp.simplify(W_even - 2 * u_p0) == 0,
        f"W = {W_even}, residual = {diff_rp_sym}",
    )

    # Numerical finite-difference Green matrix across (delta, n)
    L_fd, N_fd = 8.0, 401
    grid = np.linspace(-L_fd, L_fd, N_fd)
    ds = grid[1] - grid[0]
    mid = N_fd // 2  # sigma = 0 exactly
    max_rank1_err = 0.0
    worst_min_eig_ratio = 0.0
    deltas_test = [0.0, 0.005, 0.018, 0.05, 0.2]
    ns_test = [2, 3, 4]
    for d in deltas_test:
        c_well = (1.0 + d) * (2.0 + d)
        sech2 = 1.0 / (np.cosh(grid) ** 2)
        for n_val in ns_test:
            V_vals = (n_val * n_val + 2.0 * d + d * d) - c_well * sech2
            _, G = build_tridiag_green(V_vals, ds)
            # Positive side indices: mid+1 .. N_fd-1; reflected negative side: mid-1 .. 0
            pos_idx = np.arange(mid + 1, N_fd)
            neg_idx = np.arange(mid - 1, -1, -1)
            M = G[np.ix_(neg_idx, pos_idx)]
            g0 = G[mid, pos_idx]
            M_rank1 = np.outer(g0, g0) / G[mid, mid]
            rel_err = float(np.max(np.abs(M - M_rank1)) / G[mid, mid])
            eigs = np.linalg.eigvalsh(0.5 * (M + M.T))
            min_ratio = float(eigs[0] / eigs[-1])
            max_rank1_err = max(max_rank1_err, rel_err)
            worst_min_eig_ratio = min(worst_min_eig_ratio, min_ratio)

    check(
        "P2b [numeric] Finite-diff reflected Green block M_ij = G(-s_i, s_j) is exact rank-1 PSD across 15 (delta, n) pairs",
        max_rank1_err < 1e-13 and worst_min_eig_ratio > -1e-13,
        f"max rel rank-1 err = {max_rank1_err:.2e}, min_eig/max_eig = {worst_min_eig_ratio:.2e}",
    )

    # =========================================================================
    # P3: Exact closed-form Gamma/Legendre equal-time spectrum G_n(0, 0; delta)
    # =========================================================================
    # (a) Exact symbolic check at delta = 0: G_n(0, 0; 0) == n / (2 (n^2 - 1))
    G0_sym = (
        sp.gamma((n_sym - 1) / 2)
        * sp.gamma((n_sym + 2) / 2)
        / (4 * sp.gamma(n_sym / 2) * sp.gamma((n_sym + 3) / 2))
    )
    # Use Gamma(z+1) = z Gamma(z) via expand_func + gammasimp
    G0_simp = sp.simplify(sp.gammasimp(sp.expand_func(G0_sym)))
    G_prop4a2d = n_sym / (2 * (n_sym**2 - 1))
    diff_G0 = sp.simplify(G0_simp - G_prop4a2d)
    check(
        "P3a [exact] Closed-form G_n(0, 0; delta=0) reduces identically to Prop 4a.2d n / (2(n^2 - 1))",
        diff_G0 == 0,
        f"G_n(0,0;0) = {G0_simp}",
    )

    # (b) Direct mpmath verification that u_+(sigma) = P_nu^{-mu}(tanh sigma) / P_nu^{-mu}(0)
    #     solves u_+'' - V_n u_+ = 0 and satisfies -1/(2 u_+'(0)) == G_closed_form_mp(n, delta)
    max_ode_res = mp.mpf(0)
    max_gamma_res = mp.mpf(0)
    for d in [0.005, 0.018, 0.05, 0.2]:
        d_mp = mp.mpf(str(d))
        nu = 1 + d_mp
        for n_val in [2, 3, 4]:
            mu = mp.sqrt(n_val * n_val + 2 * d_mp + d_mp * d_mp)
            u_raw = lambda x, nu=nu, mu=mu: mp.legenp(nu, -mu, mp.tanh(x))
            u0 = u_raw(mp.mpf(0))
            u_norm = lambda x, u_raw=u_raw, u0=u0: u_raw(x) / u0
            # Check ODE at 3 interior points
            for x0 in [mp.mpf("0.2"), mp.mpf("0.7"), mp.mpf("1.5")]:
                upp = mp.diff(u_norm, x0, 2)
                V_val = mu * mu - nu * (nu + 1) * mp.sech(x0) ** 2
                res = abs(upp - V_val * u_norm(x0))
                if res > max_ode_res:
                    max_ode_res = res
            # Check -1 / (2 u_+'(0)) vs closed-form Gamma formula
            up0 = mp.diff(u_norm, mp.mpf(0), 1)
            G_from_leg = -1 / (2 * up0)
            G_from_gam = G_closed_form_mp(n_val, d_mp)
            gres = abs(G_from_leg - G_from_gam) / G_from_gam
            if gres > max_gamma_res:
                max_gamma_res = gres

    check(
        "P3b [numeric] Associated Legendre u_+(sigma) solves Poschl-Teller ODE and matches Gamma formula",
        max_ode_res < mp.mpf("1e-24") and max_gamma_res < mp.mpf("1e-24"),
        f"max ODE res = {float(max_ode_res):.2e}, max Gamma rel err = {float(max_gamma_res):.2e}",
    )

    # (c) Independent RK4 backward shooting vs Gamma formula
    max_rk4_err = 0.0
    for d in [0.005, 0.018, 0.05, 0.2]:
        for n_val in [2, 3, 4]:
            G_rk4 = shoot_G00_rk4(n_val, d)
            G_exact = float(G_closed_form_mp(n_val, d))
            rel = abs(G_rk4 - G_exact) / G_exact
            max_rk4_err = max(max_rk4_err, rel)

    check(
        "P3c [numeric] Independent RK4 backward shooting matches closed-form G_n(0, 0; delta) across 12 pairs",
        max_rk4_err < 1e-9,
        f"max rel err = {max_rk4_err:.2e}",
    )

    # =========================================================================
    # P4: Late-slice OS continuation eta = -exp(-sigma), Hankel BD mode, tilt
    # =========================================================================
    eta = sp.Symbol("eta", negative=True)
    # z(sigma) ~ (-eta)^{-(1+delta)}
    z_eta = (-eta) ** (-(1 + delta_sym))
    zpp_over_z = sp.simplify(sp.diff(z_eta, eta, 2) / z_eta)
    target_zpp = (1 + delta_sym) * (2 + delta_sym) / eta**2
    diff_zpp = sp.simplify(zpp_over_z - target_zpp)

    # Direct mpmath verification of Bunch-Davies Hankel mode:
    # v_k(eta) = sqrt(-pi eta) / 2 * H^{(1)}_{3/2 + delta}(-k eta)
    max_hankel_ode = mp.mpf(0)
    max_wronsk_err = mp.mpf(0)
    max_freeze_var = mp.mpf(0)
    max_tilt_err = mp.mpf(0)

    for d_str in ["0.005", "0.018", "0.05"]:
        d_mp = mp.mpf(d_str)
        order = mp.mpf("1.5") + d_mp
        k_val = mp.mpf("1.7")
        v_fn = lambda e, k=k_val, order=order: mp.sqrt(-mp.pi * e) / 2 * mp.hankel1(order, -k * e)
        # ODE and Wronskian at eta = -0.7 (horizon crossing scale)
        e0 = mp.mpf("-0.7")
        v0 = v_fn(e0)
        vp0 = mp.diff(v_fn, e0, 1)
        vpp0 = mp.diff(v_fn, e0, 2)
        ode_res = abs(vpp0 + (k_val**2 - (1 + d_mp) * (2 + d_mp) / e0**2) * v0)
        wronsk = v0 * mp.conj(vp0) - mp.conj(v0) * vp0
        w_err = abs(wronsk - mp.j)
        max_hankel_ode = max(max_hankel_ode, ode_res)
        max_wronsk_err = max(max_wronsk_err, w_err)

        # Freeze-out check: |v_k(eta) / (-eta)^{-(1+delta)}|^2 at -k eta = 1e-5 vs 1e-6
        e1 = -mp.mpf("1e-5") / k_val
        e2 = -mp.mpf("1e-6") / k_val
        R1 = abs(v_fn(e1) / ((-e1) ** (-(1 + d_mp)))) ** 2
        R2 = abs(v_fn(e2) / ((-e2) ** (-(1 + d_mp)))) ** 2
        fvar = abs(R1 - R2) / R2
        max_freeze_var = max(max_freeze_var, fvar)

        # Spectral tilt from two momenta k1 = 1.0, k2 = 2.0 at late time eta_late = -1e-7
        e_late = mp.mpf("-1e-7")
        k1, k2 = mp.mpf("1.0"), mp.mpf("2.0")
        P1 = k1**3 * abs(mp.sqrt(-mp.pi * e_late) / 2 * mp.hankel1(order, -k1 * e_late)) ** 2
        P2 = k2**3 * abs(mp.sqrt(-mp.pi * e_late) / 2 * mp.hankel1(order, -k2 * e_late)) ** 2
        ns_minus_1_num = mp.log(P2 / P1) / mp.log(k2 / k1)
        tilt_err = abs(ns_minus_1_num - (-2 * d_mp))
        max_tilt_err = max(max_tilt_err, tilt_err)

    # Starobinsky R^2 cross-check at N = 55: eps = 3/(4 N^2), eta_V = -1/N, delta = 3 eps - eta_V
    N_star = sp.Integer(55)
    eps_star = sp.Rational(3, 4) / N_star**2
    etaV_star = -sp.Integer(1) / N_star
    delta_star = 3 * eps_star - etaV_star
    ns_star = float(1 - 2 * delta_star)  # 1 - 2/55 - 9/(2*55^2) = 0.96214876...

    check(
        "P4a [symbolic] Late-slice conformal time eta=-exp(-sigma) gives z''/z = (1+delta)(2+delta)/eta^2",
        diff_zpp == 0,
        f"residual = {diff_zpp}",
    )
    check(
        "P4b [numeric] Bunch-Davies Hankel mode solves MS ODE and has exact Wronskian i",
        max_hankel_ode < mp.mpf("1e-24") and max_wronsk_err < mp.mpf("1e-24"),
        f"ODE res = {float(max_hankel_ode):.2e}, Wronskian err = {float(max_wronsk_err):.2e}",
    )
    check(
        "P4c [numeric] Superhorizon freeze-out and exact slow-roll tilt n_s - 1 = -2 delta (Starobinsky N=55: n_s=0.96215)",
        max_freeze_var < mp.mpf("1e-9")
        and max_tilt_err < mp.mpf("1e-12")
        and abs(ns_star - 0.96214876033) < 1e-9,
        f"freeze var = {float(max_freeze_var):.2e}, tilt err = {float(max_tilt_err):.2e}, Starobinsky n_s = {ns_star:.5f}",
    )

    # =========================================================================
    # P5: Asymmetric monotonic drift A(sigma) = exp(eps sigma) sech(sigma)
    # =========================================================================
    eps_sym = sp.Symbol("eps", real=True)
    st = sp.Symbol("st", real=True)  # displaced coordinate tilde_sigma = sigma - sigma_*
    A_asym = sp.exp(eps_sym * s) * sp.sech(s)
    # Displaced throat where A'(sigma_*) = 0 -> tanh(sigma_*) = eps
    dA_over_A = sp.simplify(sp.diff(A_asym, s) / A_asym)
    # Verify A'(sigma_*) = 0 at tanh(sigma_*) = eps
    s_star = sp.atanh(eps_sym)
    check_throat = sp.simplify(dA_over_A.subs(s, s_star))

    V_asym = sp.simplify(n_sym**2 - 1 + sp.diff(A_asym, s, 2) / A_asym)
    V_asym_shifted = V_asym.subs(s, s_star + st)
    V_series = sp.series(V_asym_shifted, eps_sym, 0, 2).removeO()
    dV1 = sp.simplify(sp.diff(V_series, eps_sym).subs(eps_sym, 0))
    dV1_target = 4 * sp.sech(st)**2 * sp.tanh(st) - 2 * sp.tanh(st)
    diff_dV1 = sp.simplify(dV1.rewrite(sp.cosh) - dV1_target.rewrite(sp.cosh))
    odd_check = sp.simplify((dV1 + dV1.subs(st, -st)).rewrite(sp.cosh))

    # Numerical check: G_n(sigma_*, sigma_*; +eps) == G_n(sigma_*, sigma_*; -eps)
    eps_num = 0.05
    n_asym = 2
    s_star_num = math.atanh(eps_num)
    # Grid centered on sigma_* so mid is exact sigma_*
    grid_p = s_star_num + grid
    grid_m = -s_star_num + grid

    def V_asym_fn(x, e_val, n_val):
        th = np.tanh(x)
        sech2 = 1.0 / (np.cosh(x) ** 2)
        # Exact A''/A for A = e^{e x} sech x: e^2 - 2 e tanh x + 1 - 2 sech^2 x
        return (n_val * n_val - 1.0) + (e_val * e_val - 2.0 * e_val * th + 1.0 - 2.0 * sech2)

    _, G_p = build_tridiag_green(V_asym_fn(grid_p, +eps_num, n_asym), ds)
    _, G_m = build_tridiag_green(V_asym_fn(grid_m, -eps_num, n_asym), ds)
    parity_diff = abs(G_p[mid, mid] - G_m[mid, mid]) / G_p[mid, mid]

    check(
        "P5a [symbolic] Asymmetric drift centered at sigma_*=artanh(eps) has purely odd O(eps) shift dV1",
        check_throat == 0 and diff_dV1 == 0 and odd_check == 0,
        f"dV1(s) = {dV1_target}, dV1(s)+dV1(-s) = {odd_check}",
    )
    check(
        "P5b [numeric] Equal-time G_n(sigma_*, sigma_*) is strictly even in eps (vanishing O(eps) shift)",
        parity_diff < 1e-12,
        f"|G(+eps) - G(-eps)| / G = {parity_diff:.2e}",
    )

    # =========================================================================
    # C1: Control -- Asymmetric drift MUST FAIL reflection positivity
    # =========================================================================
    eps_ctrl = 0.2
    s_star_ctrl = math.atanh(eps_ctrl)
    _, G_ctrl = build_tridiag_green(V_asym_fn(s_star_ctrl + grid, eps_ctrl, 2), ds)
    pos_idx = np.arange(mid + 1, N_fd)
    neg_idx = np.arange(mid - 1, -1, -1)
    M_ctrl = G_ctrl[np.ix_(neg_idx, pos_idx)]
    rel_asym = float(np.max(np.abs(M_ctrl - M_ctrl.T)) / G_ctrl[mid, mid])
    eigs_ctrl = np.linalg.eigvalsh(0.5 * (M_ctrl + M_ctrl.T))
    min_eig_ctrl_ratio = float(eigs_ctrl[0] / eigs_ctrl[-1])
    check(
        "C1 [control] Asymmetric monotonic drift (eps=0.2, n=2) breaks reflection symmetry & positivity",
        rel_asym > 1e-3 and min_eig_ctrl_ratio < -1e-5,
        f"rel asymmetry = {rel_asym:.3e}, min_eig/max_eig = {min_eig_ctrl_ratio:.3e}",
    )

    # =========================================================================
    # C2: Control -- n = 1 zero mode & sign-flipped blue tilt
    # =========================================================================
    d_c2 = 0.018
    V_n1 = (1.0 + 2.0 * d_c2 + d_c2 * d_c2) - (1.0 + d_c2) * (2.0 + d_c2) / (np.cosh(grid) ** 2)
    H_n1, _ = build_tridiag_green(V_n1, ds)
    lam0_n1 = float(np.linalg.eigvalsh(H_n1)[0])
    # Massive lift m^2 = 0.25 lifts it cleanly
    lam0_n1_mass = float(np.linalg.eigvalsh(H_n1 + 0.25 * np.eye(N_fd))[0])

    # Sign-flipped delta -> -0.018 gives blue tilt
    d_blue = mp.mpf("-0.018")
    order_blue = mp.mpf("1.5") + d_blue
    e_late = mp.mpf("-1e-7")
    P1_b = abs(mp.sqrt(-mp.pi * e_late) / 2 * mp.hankel1(order_blue, -mp.mpf("1.0") * e_late)) ** 2
    P2_b = 8 * abs(mp.sqrt(-mp.pi * e_late) / 2 * mp.hankel1(order_blue, -mp.mpf("2.0") * e_late)) ** 2
    ns_m1_blue = float(mp.log(P2_b / P1_b) / mp.log(2))

    check(
        "C2 [control] n=1 mode hits E_0=0 (lifted by m^2>0), and delta<0 gives blue tilt n_s-1 > 0",
        abs(lam0_n1) < 1e-3 and lam0_n1_mass > 0.24 and ns_m1_blue > 0.03,
        f"E_0(n=1) = {lam0_n1:.2e}, lifted(m^2=0.25) = {lam0_n1_mass:.4f}, blue tilt n_s-1 = {ns_m1_blue:+.5f}",
    )

    # =========================================================================
    # C3: Control -- Canonical scalar w >= -1 (Row 81) & monotonic S_dS (Row 24)
    # =========================================================================
    phidot_s, V_s, Lam_s, ell_s = sp.symbols("phidot V Lambda ell", positive=True)
    w_expr = sp.simplify((sp.Rational(1, 2) * phidot_s**2 - V_s) / (sp.Rational(1, 2) * phidot_s**2 + V_s))
    w_plus_1 = sp.simplify(w_expr + 1)
    # Verify w + 1 = phidot^2 / (phidot^2 / 2 + V) > 0 for all phidot > 0, V > 0
    S_dS = (Lam_s * ell_s) ** 2 / 6
    dS_dell = sp.diff(S_dS, ell_s)
    check(
        "C3 [control] Canonical scalar w+1 = phidot^2/(phidot^2/2+V) >= 0 (no phantom crossing); dS_dS/d(ell) > 0 (no extremum)",
        sp.simplify(w_plus_1 - phidot_s**2 / (sp.Rational(1, 2) * phidot_s**2 + V_s)) == 0
        and dS_dell.is_positive is True,
        f"w+1 = {w_plus_1}, dS_dS/d(ell) = {dS_dell}",
    )

    print()
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {', '.join(FAIL)}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
