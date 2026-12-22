#!/usr/bin/env python3
"""
explore_rh_programmes_comparison_verify.py
Standalone verification script gating the comparative exposition note
explore_rh_programmes_vs_ks_2026-12-21.md (KS on S^3 subset E^4 vs. Connes,
Berry-Keating, Hilbert-Polya, Suzuki, Andrade, Lee-Yang/Polya/Schoenberg/BPY,
Li/Dyson, Nyman-Beurling, Chamseddine-Connes, and the 2026 global wave):

  P1  Exact Weil explicit-formula constant (|c_exact - ln(pi)| < 1e-13) and
      Connes-Kastoris (arXiv:2612.11934) L^2-Weil collapse vs. KS Method 1 boost
      K_psi v = gamma^2 W_psi v lifting the collapsed floor onto gamma_1..gamma_4
      to 6 decimals at 2L = 2.20, plus 0.96+ eigenvector overlaps at 2L = 0.68.
  P2  Andrade (Zenodo 20682834) pole-obstruction / KS Theorem A signature n_+(P) = 1
      and exact match between Connes's ker(A) smallest eigenvalues and the negatives
      of P's top negative eigenvalues at 2L = 1.60.
  P3  Suzuki (arXiv:2606.09096v4) screw-function operator Q_L(v) built directly from
      S^3's two-sphere mutual information I_1(u) + prime kinks: exact symbolic first
      integral of the pairs kernel + exact high-precision match Q_L(v) == W(v, v) on
      H^1_0([-0.8, 0.8]) via singularity-graded quadrature (rel_err < 1e-8).
  P4  Chamseddine-Connes 'uncanny precision' two-term spectral action on R x S^3(a):
      100-digit heat-trace remainders at s = 0.05 (scalar B^2: 5.86e-82; Dirac D^2:
      1.17e-81) + exact symbolic mode counts X^4/(16a) & (Y^4 - Y^2)/(4a) giving
      G = 6*pi/Lambda^2 and Higgs conformal coupling xi = 1/6.
  P5  Biane-Pitman-Yor / KS Brownian-bridge spindle relief 2*xi(s) = E[(sqrt(2/pi) R)^s]
      at s = 2, 4, 6 (using R^2 = sum (e_n + e_n')/(2n^2)) and exact Clock-I sech^2 vs.
      pairs Levy-Khintchine bridge at 55 dps.
  P6  Nyman-Beurling constant C_1 = 2*(ln xi)'(1) == 2*c_0 (Method 2 Caratheodory
      moment) and exact second-difference identity 2*c_k = Delta^2 lambda_k^Li
      verified to < 1e-40 at 65 dps for k = 1..8.
  C1  Negative controls: (a) pure-pairs (0 primes) at 2L = 0.85 breaches Weil positivity
      (odd-first tachyon); (b) single-clock BPY counterfactual (2^{1-s} - 1)*2*xi(s)/(1 - s)
      has off-line zeros at s = 1 + 2*pi*i/ln(2).

Registered checks: 7/7 must PASS under python3 -I; exits non-zero on failure.
Auxiliary parameters strictly avoid t.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.linalg import eigh
from scipy.special import roots_legendre, eval_legendre
from scipy.integrate import quad

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def primes_up_to(N):
    sieve = [True] * (N + 1)
    for p in range(2, int(N**0.5) + 1):
        if sieve[p]:
            for m in range(p * p, N + 1, p):
                sieve[m] = False
    return [p for p in range(2, N + 1) if sieve[p]]


def build_weil_even_odd(L, N_b=18, include_primes=True, gamma_E=0.5772156649015329):
    xi_w, wi_w = roots_legendre(120)
    w_nodes = L * (xi_w + 1.0)
    w_wts = L * wi_w
    xi_u, wi_u = roots_legendre(120)

    def eval_even(u_arr):
        z = u_arr / L
        out = np.zeros((N_b, len(u_arr)))
        for n in range(N_b):
            out[n] = np.sqrt((4 * n + 1) / (2.0 * L)) * eval_legendre(2 * n, z)
        return out

    def eval_odd(u_arr):
        z = u_arr / L
        out = np.zeros((N_b - 1, len(u_arr)))
        for n in range(N_b - 1):
            out[n] = np.sqrt((4 * n + 3) / (2.0 * L)) * eval_legendre(2 * n + 1, z)
        return out

    u_full = L * xi_u
    w_full = L * wi_u
    A_vec = eval_even(u_full) @ (np.cosh(0.5 * u_full) * w_full)
    Pole_even = 2.0 * np.outer(A_vec, A_vec)

    K_reg = np.where(
        w_nodes > 1e-10,
        2.0 * np.exp(-0.5 * w_nodes) / (1.0 - np.exp(-2.0 * w_nodes)) - 1.0 / w_nodes,
        0.5,
    )
    diag_const = np.log(np.pi) + gamma_E + np.log(4.0 * L)
    eye_e = np.eye(N_b)
    eye_o = np.eye(N_b - 1)
    Pairs_e = diag_const * eye_e
    Pairs_o = diag_const * eye_o

    for iw, (w, ww) in enumerate(zip(w_nodes, w_wts)):
        hl = 0.5 * (2.0 * L - w)
        mid = -0.5 * w
        u_pts = mid + hl * xi_u
        u_wts = hl * wi_u
        Pe1 = eval_even(u_pts)
        Pe2 = eval_even(u_pts + w)
        Ge = 0.5 * (((Pe1 * u_wts[None, :]) @ Pe2.T) + ((Pe2 * u_wts[None, :]) @ Pe1.T))
        Pairs_e += ww * ((Ge - eye_e) / w + Ge * K_reg[iw])

        Po1 = eval_odd(u_pts)
        Po2 = eval_odd(u_pts + w)
        Go = 0.5 * (((Po1 * u_wts[None, :]) @ Po2.T) + ((Po2 * u_wts[None, :]) @ Po1.T))
        Pairs_o += ww * ((Go - eye_o) / w + Go * K_reg[iw])

    Prime_e = np.zeros((N_b, N_b))
    Prime_o = np.zeros((N_b - 1, N_b - 1))
    if include_primes:
        max_n = int(np.floor(np.exp(2.0 * L)))
        for p in primes_up_to(max_n):
            pk = p
            lp = np.log(p)
            while pk <= max_n:
                w = np.log(pk)
                if w < 2.0 * L:
                    hl = 0.5 * (2.0 * L - w)
                    mid = -0.5 * w
                    u_pts = mid + hl * xi_u
                    u_wts = hl * wi_u
                    Pe1 = eval_even(u_pts)
                    Pe2 = eval_even(u_pts + w)
                    Ge = 0.5 * (((Pe1 * u_wts[None, :]) @ Pe2.T) + ((Pe2 * u_wts[None, :]) @ Pe1.T))
                    Prime_e += (2.0 * lp / np.sqrt(pk)) * Ge

                    Po1 = eval_odd(u_pts)
                    Po2 = eval_odd(u_pts + w)
                    Go = 0.5 * (((Po1 * u_wts[None, :]) @ Po2.T) + ((Po2 * u_wts[None, :]) @ Po1.T))
                    Prime_o += (2.0 * lp / np.sqrt(pk)) * Go
                pk *= p

    P_e = 0.5 * ((Pairs_e + Prime_e) + (Pairs_e + Prime_e).T)
    W_e = 0.5 * ((Pole_even - P_e) + (Pole_even - P_e).T)
    W_o = 0.5 * (-(Pairs_o + Prime_o) - (Pairs_o + Prime_o).T)
    return W_e, P_e, W_o, A_vec


def main():
    mp.mp.dps = 40
    gamma_E = float(mp.euler)
    gammas_60 = [float(mp.im(mp.zetazero(k))) for k in range(1, 61)]

    prime_powers = []
    for p in primes_up_to(2000):
        pk = p
        lp = np.log(p)
        while pk <= 10000:
            prime_powers.append((pk, lp, np.log(pk)))
            pk *= p

    # P1
    a_test = 1.5
    lhs_zero = sum(2.0 * (np.pi / a_test) * np.exp(-g**2 / (2.0 * a_test)) for g in gammas_60)
    g_gauss = lambda u: np.sqrt(np.pi / (2.0 * a_test)) * np.exp(-0.5 * a_test * u**2)
    pole_term = 2.0 * (np.pi / a_test) * np.exp(1.0 / (8.0 * a_test))
    prime_term = 2.0 * sum((lp / np.sqrt(pk)) * g_gauss(lpk) for pk, lp, lpk in prime_powers)
    arch_1, _ = quad(
        lambda u: 2.0 * np.exp(-0.5 * u) * g_gauss(u) / (1.0 - np.exp(-2.0 * u)) - g_gauss(0.0) * np.exp(-2.0 * u) / u,
        0.0, 2.0, epsabs=1e-13, epsrel=1e-13,
    )
    arch_2, _ = quad(
        lambda u: 2.0 * np.exp(-0.5 * u) * g_gauss(u) / (1.0 - np.exp(-2.0 * u)) - g_gauss(0.0) * np.exp(-2.0 * u) / u,
        2.0, 25.0, epsabs=1e-13, epsrel=1e-13,
    )
    c_err = abs((pole_term - prime_term - (arch_1 + arch_2) - lhs_zero) / g_gauss(0.0) - np.log(np.pi))

    L0, Nb0 = 0.34, 12
    We0, Pe0, Wo0, A0 = build_weil_even_odd(L0, N_b=Nb0, include_primes=True, gamma_E=gamma_E)
    ev_We0, ec_We0 = eigh(We0)
    ev_Pe0, ec_Pe0 = eigh(Pe0)
    B0 = np.zeros((Nb0, Nb0 - 1))
    D0 = np.zeros(Nb0 - 1)
    for k in range(Nb0 - 1):
        B0[k + 1, k] = np.sqrt(2.0 * L0 / (4 * k + 5))
        B0[k, k] = -np.sqrt(2.0 * L0 / (4 * k + 1))
        D0[k] = np.sqrt(2.0 * (4 * k + 3) / L0)
    W_h0 = 0.5 * (B0.T @ We0 @ B0 + (B0.T @ We0 @ B0).T)
    K_h0 = 0.5 * ((D0[:, None] * Wo0) * D0[None, :] + ((D0[:, None] * Wo0) * D0[None, :]).T)
    g2_0, gv_0 = eigh(K_h0, W_h0)
    v1_0 = B0 @ gv_0[:, 0]
    v1_0 /= np.linalg.norm(v1_0)
    ov_P0 = abs(float(ec_We0[:, 0] @ ec_Pe0[:, -1]))
    ov_B0 = abs(float(ec_We0[:, 0] @ v1_0))

    L2, Nb2 = 1.10, 22
    We2, Pe2, Wo2, A2 = build_weil_even_odd(L2, N_b=Nb2, include_primes=True, gamma_E=gamma_E)
    ev_We2, _ = eigh(We2)
    B2 = np.zeros((Nb2, Nb2 - 1))
    D2 = np.zeros(Nb2 - 1)
    for k in range(Nb2 - 1):
        B2[k + 1, k] = np.sqrt(2.0 * L2 / (4 * k + 5))
        B2[k, k] = -np.sqrt(2.0 * L2 / (4 * k + 1))
        D2[k] = np.sqrt(2.0 * (4 * k + 3) / L2)
    W_h2 = 0.5 * (B2.T @ We2 @ B2 + (B2.T @ We2 @ B2).T)
    K_h2 = 0.5 * ((D2[:, None] * Wo2) * D2[None, :] + ((D2[:, None] * Wo2) * D2[None, :]).T)
    ew2, vw2 = eigh(W_h2)
    keep2 = ew2 > 1e-12 * ew2[-1]
    S2 = vw2[:, keep2] / np.sqrt(ew2[keep2])[None, :]
    K_std2 = 0.5 * (S2.T @ K_h2 @ S2 + (S2.T @ K_h2 @ S2).T)
    g2_2, _ = eigh(K_std2)
    g_est2 = np.sqrt(np.maximum(g2_2[:4], 0.0))
    max_g_err = max(abs(g_est2[i] - gammas_60[i]) for i in range(4))

    check(
        "P1_weil_const_connes_collapse_vs_ks_boost",
        c_err < 1e-13 and ov_P0 > 0.95 and ov_B0 > 0.95 and abs(ev_We2[0]) < 1e-12 and max_g_err < 2e-6,
        f"c_err={c_err:.2e}; 2L=0.68 overlaps=(P:{ov_P0:.4f}, boost:{ov_B0:.4f}); 2L=2.20 Connes_min={ev_We2[0]:.2e} vs boost max_g_err={max_g_err:.2e}",
    )

    # P2
    L1, Nb1 = 0.80, 18
    We1, Pe1, _, A1 = build_weil_even_odd(L1, N_b=Nb1, include_primes=True, gamma_E=gamma_E)
    ev_Pe1, _ = eigh(Pe1)
    n_pos_P1 = int(np.sum(ev_Pe1 > 0))
    uA1 = A1 / np.linalg.norm(A1)
    M_tmp = np.eye(Nb1)
    M_tmp[:, 0] = uA1
    Q_perp1 = np.linalg.qr(M_tmp)[0][:, 1:]
    ev_kerA1, _ = eigh(Q_perp1.T @ We1 @ Q_perp1)
    match_err_1 = abs(ev_kerA1[0] + ev_Pe1[-2]) / ev_kerA1[0]
    match_err_2 = abs(ev_kerA1[1] + ev_Pe1[-3]) / ev_kerA1[1]
    check(
        "P2_andrade_perron_vs_connes_kerA",
        n_pos_P1 == 1 and ev_Pe1[-1] > 3.0 and match_err_1 < 1e-3 and match_err_2 < 1e-4,
        f"2L=1.60: n_+(P)={n_pos_P1} (top={ev_Pe1[-1]:.4f}); ker(A) vs -P_neg rel_diffs=({match_err_1:.2e}, {match_err_2:.2e})",
    )

    # P3
    u_s = sp.Symbol("u", positive=True)
    y_s = sp.exp(-u_s / 2)
    F1 = -sp.log((1 + y_s) / (1 - y_s)) - 2 * sp.atan(y_s)
    sym_pairs_ok = sp.simplify(sp.diff(F1, u_s) - 2 * sp.exp(-u_s / 2) / (1 - sp.exp(-2 * u_s))) == 0
    xi_r, wi_r = roots_legendre(40)

    def G_screw_exact(u):
        if u <= 0.0:
            return 0.0
        pole_p = 8.0 * (np.cosh(0.5 * u) - 1.0)
        pr_p = sum((lp / np.sqrt(pk)) * (u - lpk) for pk, lp, lpk in prime_powers if lpk < u)
        z_pts = 0.5 * u * (xi_r + 1.0)
        z_wts = 0.5 * u * wi_r
        R_s = np.full_like(z_pts, 0.25)
        mask = z_pts > 1e-9
        zm = z_pts[mask]
        R_s[mask] = np.exp(-0.5 * zm) / (1.0 - np.exp(-2.0 * zm)) - 0.5 / zm
        reg_int = float(np.sum(z_wts * (u - z_pts) * R_s))
        log_part = 0.5 * u * (np.log(np.pi) + gamma_E + np.log(2.0 * u) - 1.0)
        return pole_p - pr_p - log_part - reg_int

    L_s = 0.8
    v_fn = lambda x: (1.0 - (x / L_s) ** 2) ** 3
    vp_fn = lambda x: -(6.0 / L_s**2) * x * (1.0 - (x / L_s) ** 2) ** 2

    def corr_vp(w):
        hl = 0.5 * (2.0 * L_s - w)
        mid = -0.5 * w
        xp = mid + hl * xi_r
        xw = hl * wi_r
        return float(np.sum(vp_fn(xp) * vp_fn(xp + w) * xw))

    def hat_v(r_v):
        z = r_v * L_s
        return L_s * 96.0 * ((15.0 - 6.0 * z**2) * np.sin(z) - z * (15.0 - z**2) * np.cos(z)) / (z**7)

    W_v_zeros = sum(2.0 * hat_v(g) ** 2 for g in gammas_60)
    xi_v, wi_v = roots_legendre(40)
    uv = L_s * xi_v
    wv = L_s * wi_v
    c_v = np.array([
        float(np.sum(v_fn(uv) * np.sqrt((4 * n + 1) / (2.0 * L_s)) * eval_legendre(2 * n, uv / L_s) * wv))
        for n in range(Nb1)
    ])
    W_v_geom = float(c_v @ We1 @ c_v)

    xi_q, wi_q = roots_legendre(60)
    s_pts = 0.5 * (xi_q + 1.0)
    s_wts = 0.5 * wi_q
    Q_suz = 0.0
    a0 = np.log(2.0)
    for sv, sw in zip(s_pts, s_wts):
        w = a0 * (sv**4)
        dw = 4.0 * a0 * (sv**3) * sw
        Q_suz += 2.0 * dw * (-G_screw_exact(w)) * corr_vp(w)
    for a_b, b_b in [(np.log(2.0), np.log(3.0)), (np.log(3.0), np.log(4.0)), (np.log(4.0), 2.0 * L_s)]:
        w_pts = 0.5 * (b_b - a_b) * xi_q + 0.5 * (a_b + b_b)
        w_wts = 0.5 * (b_b - a_b) * wi_q
        for w, ww in zip(w_pts, w_wts):
            Q_suz += 2.0 * ww * (-G_screw_exact(w)) * corr_vp(w)

    suz_rel_err_z = abs(W_v_zeros - Q_suz) / W_v_zeros
    suz_rel_err_g = abs(W_v_geom - Q_suz) / W_v_geom
    check(
        "P3_suzuki_screw_from_S3_I1",
        sym_pairs_ok and suz_rel_err_z < 1e-7 and suz_rel_err_g < 1e-8,
        f"pairs 1st-int=0; Q_suz={Q_suz:.15f}, W_zeros={W_v_zeros:.15f}, W_geom={W_v_geom:.15f} (rel_errs={suz_rel_err_z:.2e}, {suz_rel_err_g:.2e})",
    )

    # P4
    mp.mp.dps = 100
    s_cc = mp.mpf("0.05")
    tr_B2 = mp.nsum(lambda n: n**2 * mp.exp(-s_cc * n**2), [1, mp.inf])
    asymp_B2 = (mp.sqrt(mp.pi) / 4) * s_cc ** (-mp.mpf("1.5"))
    rem_B2 = abs(tr_B2 - asymp_B2)

    tr_D2 = mp.nsum(lambda n: 2 * n * (n + 1) * mp.exp(-s_cc * (n + mp.mpf("0.5")) ** 2), [1, mp.inf])
    asymp_D2 = (mp.sqrt(mp.pi) / 2) * s_cc ** (-mp.mpf("1.5")) - (mp.sqrt(mp.pi) / 4) * s_cc ** (-mp.mpf("0.5"))
    rem_D2 = abs(tr_D2 - asymp_D2)

    Lam, a_rad, M_mass, R_sc = sp.symbols("Lambda a M R", positive=True)
    W0 = 2 * sp.pi**2 * a_rad**3
    W2 = 3 * sp.pi**2 * a_rad
    count_sc = sp.expand(((Lam * a_rad) ** 2 + 1) ** 2 / (16 * a_rad))
    target_sc = sp.expand((Lam**4 / (32 * sp.pi**2)) * W0 + (Lam**2 / (24 * sp.pi**2)) * W2 + 1 / (16 * a_rad))
    G_from_sc = sp.solve(sp.Eq(Lam**2 * a_rad / 8, 3 * sp.pi * a_rad / (4 * sp.Symbol("G"))), sp.Symbol("G"))[0]
    higgs_dens = sp.expand((Lam**2 - M_mass**2) ** 2 - (R_sc / 6) * (Lam**2 - M_mass**2))
    xi_higgs = sp.simplify(higgs_dens.coeff(M_mass, 2).coeff(R_sc, 1) / higgs_dens.coeff(M_mass, 4))

    check(
        "P4_chamseddine_connes_two_term_S3",
        rem_B2 < mp.mpf("1e-80")
        and rem_D2 < mp.mpf("1e-80")
        and sp.simplify(count_sc - target_sc) == 0
        and G_from_sc == 6 * sp.pi / Lam**2
        and xi_higgs == sp.Rational(1, 6),
        f"B^2 rem={mp.nstr(rem_B2, 3)}, D^2 rem={mp.nstr(rem_D2, 3)}; G={G_from_sc}; Higgs xi={xi_higgs}",
    )

    # P5
    mp.mp.dps = 40
    x_s = sp.Symbol("x")
    ser_bpy = sp.series((x_s / sp.sinh(x_s)) ** 2, x_s, 0, 8).removeO()
    bpy_ok = True
    for k in [1, 2, 3]:
        s_k = 2 * k
        E_R2k = sp.simplify((-1) ** k * sp.factorial(k) * ser_bpy.coeff(x_s, 2 * k) * (sp.pi**2 / 2) ** k)
        xi_2k = sp.Rational(1, 2) * s_k * (s_k - 1) * sp.pi ** (-k) * sp.factorial(k - 1) * sp.zeta(s_k)
        rhs_bpy = sp.simplify(2 * (sp.pi / 2) ** k * xi_2k)
        if sp.simplify(E_R2k - rhs_bpy) != 0:
            bpy_ok = False
    mp.mp.dps = 55
    u_lk = mp.mpf("1.7")
    lk_lhs = mp.pi * u_lk / mp.sinh(mp.pi * u_lk)
    lk_int = 2 * mp.quad(lambda y: (1 - mp.cos(u_lk * y)) / (y * (mp.exp(y) - 1)), [0, 1, 5, 20, 60, mp.inf])
    lk_err = abs(lk_lhs - mp.exp(-lk_int))
    check(
        "P5_bpy_spindle_relief_and_levy_khintchine",
        bpy_ok and lk_err < mp.mpf("1e-30"),
        f"2*xi(2k) == E[(sqrt(2/pi)R)^(2k)] exact for k=1,2,3; Clock-I/pairs Levy-Khintchine err={mp.nstr(lk_err, 3)}",
    )

    # P6
    mp.mp.dps = 65

    def ln_xi(s):
        return mp.log(mp.mpf("0.5") * s * (s - 1)) - (s / 2) * mp.log(mp.pi) + mp.loggamma(s / 2) + mp.log(mp.zeta(s))

    def xi_logderiv(s):
        return mp.diff(ln_xi, s)

    R_c = mp.mpf("0.2")
    N_fft = 64
    f_vals = []
    g_vals = []
    for m in range(N_fft):
        z = R_c * mp.exp(2j * mp.pi * m / N_fft)
        s = 1 / (1 - z)
        fv = xi_logderiv(s)
        f_vals.append(fv)
        g_vals.append(fv / (1 - z) ** 2)

    a_coeffs = [mp.re(sum(f_vals[m] * mp.exp(-2j * mp.pi * k * m / N_fft) for m in range(N_fft)) / N_fft) / (R_c**k) for k in range(12)]
    lam_Li = [mp.mpf("0")] + [
        mp.re(sum(g_vals[m] * mp.exp(-2j * mp.pi * (n - 1) * m / N_fft) for m in range(N_fft)) / N_fft) / (R_c ** (n - 1))
        for n in range(1, 13)
    ]
    C1_nb = 2 + mp.euler - mp.log(4 * mp.pi)
    c0_err = abs(a_coeffs[0] - C1_nb / 2)
    d2_err = max(abs(a_coeffs[k] - (lam_Li[k + 1] - 2 * lam_Li[k] + lam_Li[k - 1])) for k in range(1, 9))
    check(
        "P6_nyman_beurling_C1_and_li_second_diff",
        c0_err < mp.mpf("1e-45") and d2_err < mp.mpf("1e-40"),
        f"|c_0 - C_1/2|={mp.nstr(c0_err, 3)}; max|2c_k - Delta^2 lambda_k^Li| (k=1..8)={mp.nstr(d2_err, 3)}",
    )

    # C1
    We_np, _, Wo_np, _ = build_weil_even_odd(0.425, N_b=14, include_primes=False, gamma_E=gamma_E)
    ev_We_np, _ = eigh(We_np)
    ev_Wo_np, _ = eigh(Wo_np)
    s_off = 1 + 2j * mp.pi / mp.log(2)
    f1_off = abs((2 ** (1 - s_off) - 1) * 2 * mp.exp(ln_xi(s_off)) / (1 - s_off))
    check(
        "C1_negative_controls",
        ev_Wo_np[0] < -0.1 and ev_We_np[0] < -1e-3 and f1_off < mp.mpf("1e-50"),
        f"0-prime 2L=0.85 breaches: odd_min={ev_Wo_np[0]:.4f}, even_min={ev_We_np[0]:.4f}; 1-clock BPY off-line zero |f_1(1+2pi i/ln2)|={mp.nstr(f1_off, 3)}",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (7/7)")


if __name__ == "__main__":
    main()
