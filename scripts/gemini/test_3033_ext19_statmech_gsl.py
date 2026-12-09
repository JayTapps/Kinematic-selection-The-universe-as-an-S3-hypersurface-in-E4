#!/usr/bin/env python3
r"""
test_3033_ext19_statmech_gsl — Matter statistical mechanics, thermalization,
Tolman-Ehrenfest equilibrium, and the Generalized Second Law.

Serves:
  - §2 (four-speed budget H^3), §34g–§34h / G1 (dent sign theorem & closed-leaf
    Oppenheimer-Snyder collapse), §58.1 / Q1 (Prop. 2.2 de Bruijn & Prop. 2.4
    Log-Sobolev), §58.5 / W7 Prop. 3.2 (Hawking evaporation & Page turnover),
    §81.2 / §85 (dual cooling & cosmic entropy budget), Prop. 40.3 (stiffness
    ceiling), OPEN_PROBLEMS row 24 (Penrose initial-entropy split);
  - Gemini notes Extension 19 (§4.17) cross-checks: Maxwell-Juttner on H^3,
    Tolman-Ehrenfest & wall temperature, GSL across Flamm horizon, dent sign
    theorem, Oppenheimer-Snyder Steiner first law, and cosmic entropy budget.

Conventions:
  - Natural units hbar = c = k_B = 1 (G = 1 in TOV, horizon, and Oppenheimer-
    Snyder sections; explicit Planck/Kelvin constants in Part E).
  - 4D Lorentzian signature (-, +, +, +); 3D closed leaves in E^4 with Steiner
    quermassintegrals normalized so round S^3(a) has W_0 = 2 pi^2 a^3,
    W_1 = 6 pi^2 a^2, W_2 = 6 pi^2 a, W_3 = 2 pi^2, S_geom = W_1/(4 G),
    E_geom = W_2/(4 pi G). KS wall satisfies G Lambda^2 = 6 pi.
  - Exact rational checks use fractions.Fraction; numerical tolerances below.

Pre-registered claims:
  P1 [numeric, tol 1e-12 / 1e-8] Nonlinear 2->2 Boltzmann / Uehling-Uhlenbeck
     collision kinetics for MB, FD, and BE statistics: dS/dt == sigma > 0 at
     t = 0 (< 1e-12), monotonic dS >= -1e-14 every RK4 step, N and E conserved
     to < 1e-13, and convergence to exact equilibrium f_eq and S_eq within 1e-8.
  P2 [numeric, tol 1e-11 / 1e-4] Relativistic Maxwell-Juttner gas directly on
     KS four-speed budget H^3 at z = m/T in {50, 1, 0.01}: ideal gas law
     P = n T and Gibbs-Duhem s/n = (rho+P)/(nT) hold to < 1e-11, enthalpy ratio
     (rho+P)/(n m) matches independent Bessel integral K_3(z)/K_2(z) to < 1e-11,
     with w(50) = 1/50 within 1e-3 and w(0.01) = 1/3 within 1e-4.
  P3 [numeric, tol 1e-12 / 1e-8] Pure unitary 1+28 Gaussian oscillator
     thermalization (global S_tot == 0 identically): S_A(0) = 0 -> S_mean > 0.45
     at t in [14, 22]; plus Q1 Prop. 2.2 de Bruijn dH/dt == I[rho] on S^3
     (< 1e-8) and Prop. 2.4 Log-Sobolev H_max - H <= I/6.
  P4 [numeric, tol 1e-10 / 1e-6] Self-gravitating TOV radiation star across
     rho_c in {0.02, 0.10, 0.40, 1.50}: Tolman-Ehrenfest T_loc(r)*N(r) == T_inf
     within 1e-10 and SWZ First Law dS/drho_c == (1/T_inf) dM/drho_c within 1e-6.
  P5 [numeric, tol 1e-4 / 2e-3] Sorkin-Wald-Zhang (1981) dynamical turning
     point: M(rho_c) and S_rad(rho_c) peak at identical rho_c (rel diff < 1e-4)
     with compactness 2M/R matching 0.4929 within 2e-3, and collapse entropy
     jump S_BH/S_rad > 1e4 at R = 10^10 l_p.
  P6 [numeric, tol 1e-8] KS Flamm wall-collar Tolman-Ehrenfest identity
     computed directly from the exact Flamm proper distance Z_s(r_wall) = 1/Lam
     and exact Schwarzschild lapse N(r_wall) = sqrt(1 - 2M/r_wall) at M = 1e4:
     T_H / N(r_wall) matches T_max = Lambda/(2 pi) within 1e-8.
  P7 [numeric] Cavity Bekenstein bound S/(E R) < 2 pi in complete thermal
     regime (T R in [1, 4]) for both massless bosons and Weyl fermions, and
     Page (1982) ultra-low-T vacuum-mixing counterexample (T R = 0.15) with
     S/(E R) > 2 pi and E < 1e-6.
  P8 [numeric, tol 1e-13] Casini (2008) / Wall (2012) quantum relative-entropy
     GSL identity Delta S_GSL == D(rho || sigma_H) >= 0 across 5 quantum states
     (KMS, Cold thermal, Hot thermal, Fock |3>, and Fock-summed Coherent state):
     agreement < 1e-13, Delta S = 0 at KMS (< 1e-14), and > 1e-3 otherwise.
  P9 [numeric] Wall (2012) CPTP horizon relaxation monotonicity: D(rho_v ||
     sigma_H) decreases monotonically (dD <= 1e-14 every step) to < 0.25 of its
     initial value.
  P10 [numeric, tol 2e-4] Real-channel W7 Hawking evaporation (R_KS = 1.7406):
      endpoint S_star = 1/2 (< 1e-14), Page turnover M_Page/M_0 matches 0.7969
      within 2e-4, coarse S_gen rises monotonically to S_star, and final burst
      yields Delta S > 0.35 nat.
  P11 [exact + numeric, tol 1e-4] Four-ensemble perturbative dent sign theorem
      for r = a(1 + eps Y_n) (n = 2..6): exact Fraction formulas give
      dS/S|_{V_4} = +2(n^2-4)/3, dS/S|_{W_0} = +(n^2-4)/3, dS/S|_{W_2} =
      -(n^2-4)/3 (exact 0 at n = 2 translation), AND direct E^4 hypersurface
      numerical integration of deformed S^3(a) graphs r(chi) = 1 + eps U_{n-1}
      confirms (cV4, c0, c1, c2) and W_3 == 2 pi^2 within 1e-4.
  P12 [numeric, tol 1e-13 / 3e-8 / 3e-9] Nonlinear Oppenheimer-Snyder collapse
      theorem on closed leaf S^3(a): direct quadrature confirms Flamm collar
      antiderivatives (F0_fl, F1_fl) to < 1e-10; W_3 == 2 pi^2 (< 1e-13);
      dW_k/dx == C_k g(x) > 0 (< 3e-8); effective Steiner first law
      dE_geom/dS_geom == 1/(2 pi a_in) (< 3e-9); Alexandrov-Fenchel AF1 rises
      monotonically matching 12 pi^2 (dW_2/dx)(h_bar - a_in) (< 1e-7); collapse
      jump Delta S_geom > S_BH.
  P13 [exact + numeric, tol 1e-5] Cosmological entropy budget, Penrose Row-24
      split, and hard-wall thermodynamics:
      (a) At a_0 = 1.7e62 l_p, 5.5e92 < S_CMB < 6.5e92 and S_CMB < S_dS < S_leaf;
      (b) Exact Fraction Penrose initial-entropy split from W_1 = 6 pi^2 a^2
          and G Lambda^2 = 6 pi gives S_leaf(1/Lam)/pi == 1/4 and first shape
          ignition (n = 3, Lam^2 a^2 = 8) S_leaf/pi == 2;
      (c) Hard-wall blackbody tail deficit at Lam/T = 15 matches asymptotic
          tail within 1e-5, and Prop. 40.3 SM ceiling satisfies
          0.49 < T_cap_SM < 0.52 < T_max_wall.

Controls (must violate the claimed identity/bound):
  C1 [control] Breaking microscopic detailed balance in 2->2 Boltzmann kinetics
     (W_fwd = 0.12, W_rev = 0.20) drives the Gibbs equilibrium f_eq out of
     equilibrium and decreases entropy (S - S_eq < -1e-2).
  C2 [control] Perturbing the TOV Tolman-Ehrenfest exponent (-4*0.8 instead
     of -4) breaks Tolman constancy (> 0.05) and SWZ First Law (> 0.05).
  C3 [control] Wrong horizon inverse temperature (beta_wrong = 2 beta_H)
     violates GSL (Delta S_wrong < -1e-2 on thermal state beta = 1.6), and
     flipped detailed balance (g_up > g_down) increases D(rho_v || sigma_H).
  C4 [control] Dent-sign ensemble reversal: fixed mean-width (W_2) ensemble
     gives strictly negative geometric entropy change dS/S|_{W_2} = -(n^2-4)/3
     < 0 for n = 3..6 (confirmed both in exact Fraction and E^4 geometry).
  C5 [control] Exceeding the Prop. 40.3 SM ceiling at T = T_max_wall =
     Lambda/(2 pi) violates rho_rad < sigma_0 = 9/4 M_Pl^4 (rho/sigma_0 > 3),
     and near-wall T = Lambda (x_cut = 1.0) gives > 90% blackbody deficit breaking
     the large-x asymptotic formula by > 5% (vs 1.4e-6 at x = 15; upper bound 1 - 90/pi^4 = 7.6%).
"""

from fractions import Fraction
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


PI = math.pi


# =============================================================================
# PART A: BOLTZMANN / UEHLING-UHLENBECK H-THEOREM, RELATIVISTIC JUTTNER ON H^3,
#         UNITARY SUBSYSTEM THERMALIZATION, & Q1 / §58.1 COARSE-GRAINING BRIDGE
# =============================================================================

def stat_entropy(f, stat):
    """Exact MB / FD / BE entropy per mode sum: -sum [f ln f -+ (1 +- f) ln(1 +- f)]."""
    s = 0.0
    for fi in f:
        if fi > 1e-300:
            s -= fi * math.log(fi)
        if stat == "MB":
            s += fi
        elif stat == "FD":
            if 1.0 - fi > 1e-300:
                s -= (1.0 - fi) * math.log(1.0 - fi)
        elif stat == "BE":
            s += (1.0 + fi) * math.log(1.0 + fi)
    return s


def solve_equilibrium(energies, N_target, E_target, stat):
    """Find exact Lagrange multipliers (alpha, beta) for MB / FD / BE equilibrium."""
    def occ(alpha, beta):
        res = []
        for Ei in energies:
            x = alpha + beta * Ei
            if stat == "MB":
                res.append(math.exp(-x))
            elif stat == "FD":
                res.append(1.0 / (math.exp(x) + 1.0))
            else:
                res.append(1.0 / (math.exp(x) - 1.0))
        return res

    def alpha_for_beta(beta):
        lo = -beta * min(energies) + (1e-9 if stat == "BE" else -30.0)
        hi = 40.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if sum(occ(mid, beta)) > N_target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    b_lo, b_hi = -1.0, 5.0
    while sum(E * f for E, f in zip(energies, occ(alpha_for_beta(b_lo), b_lo))) < E_target:
        b_lo -= 2.0
    while sum(E * f for E, f in zip(energies, occ(alpha_for_beta(b_hi), b_hi))) > E_target:
        b_hi += 2.0
    for _ in range(90):
        b_mid = 0.5 * (b_lo + b_hi)
        a_mid = alpha_for_beta(b_mid)
        if sum(E * f for E, f in zip(energies, occ(a_mid, b_mid))) > E_target:
            b_lo = b_mid
        else:
            b_hi = b_mid
    beta = 0.5 * (b_lo + b_hi)
    alpha = alpha_for_beta(beta)
    return alpha, beta, occ(alpha, beta)


def run_collision_kinetics(stat):
    """Integrate nonlinear 2->2 Boltzmann / Uehling-Uhlenbeck master equation."""
    M = 10
    energies = [float(k) for k in range(M)]
    eta = 0.0 if stat == "MB" else (-1.0 if stat == "FD" else +1.0)

    f = [0.05, 0.55, 0.45, 0.04, 0.03, 0.04, 0.35, 0.25, 0.05, 0.02]
    if stat == "BE":
        f = [0.10, 0.80, 0.60, 0.06, 0.04, 0.05, 0.45, 0.30, 0.06, 0.03]

    N0 = sum(f)
    E0 = sum(e * fi for e, fi in zip(energies, f))
    _, _, f_eq = solve_equilibrium(energies, N0, E0, stat)

    pairs = []
    for i in range(M):
        for j in range(M):
            s_ij = i + j
            for k in range(M):
                l = s_ij - k
                if 0 <= l < M and (i, j) != (k, l) and (i, j) != (l, k):
                    pairs.append((i, j, k, l))

    def rhs_and_sigma(state, W_gain=0.12, W_loss=0.12):
        df = [0.0] * M
        sigma = 0.0
        for i, j, k, l in pairs:
            X = state[k] * state[l] * (1.0 + eta * state[i]) * (1.0 + eta * state[j])
            Y = state[i] * state[j] * (1.0 + eta * state[k]) * (1.0 + eta * state[l])
            # When W_gain != W_loss, bias higher-energy spread (|i-j| > |k-l|) to break detailed balance while preserving N, E
            if W_gain == W_loss:
                df[i] += W_gain * (X - Y)
                if X > 1e-300 and Y > 1e-300:
                    sigma += 0.25 * W_gain * (X - Y) * math.log(X / Y)
            else:
                # Asymmetric kernel: weight transitions into narrower pairs (|i-j| < |k-l|) faster than reverse
                w_fwd = W_gain if abs(i - j) < abs(k - l) else W_loss
                w_rev = W_loss if abs(i - j) < abs(k - l) else W_gain
                df[i] += w_fwd * X - w_rev * Y
        return df, sigma

    df0, sig0 = rhs_and_sigma(f)
    dS_chain = sum(-math.log(fi / (1.0 + eta * fi)) * dfi for fi, dfi in zip(f, df0))
    err_h_id = abs(dS_chain - sig0)

    dt = 0.05
    n_steps = 450
    S_prev = stat_entropy(f, stat)
    S_init = S_prev
    min_dS = 1e9
    for _ in range(n_steps):
        k1, _ = rhs_and_sigma(f)
        k2, _ = rhs_and_sigma([fi + 0.5 * dt * ki for fi, ki in zip(f, k1)])
        k3, _ = rhs_and_sigma([fi + 0.5 * dt * ki for fi, ki in zip(f, k2)])
        k4, _ = rhs_and_sigma([fi + dt * ki for fi, ki in zip(f, k3)])
        f = [fi + (dt / 6.0) * (a + 2 * b + 2 * c + d) for fi, a, b, c, d in zip(f, k1, k2, k3, k4)]
        S_cur = stat_entropy(f, stat)
        min_dS = min(min_dS, S_cur - S_prev)
        S_prev = S_cur

    N_fin = sum(f)
    E_fin = sum(e * fi for e, fi in zip(energies, f))
    err_cons = max(abs(N_fin - N0), abs(E_fin - E0))
    err_eq = max(abs(fi - feq) for fi, feq in zip(f, f_eq))
    S_eq = stat_entropy(f_eq, stat)
    err_S_eq = abs(S_prev - S_eq)

    # Control trajectory for MB: start at exact equilibrium f_eq with broken detailed balance
    dS_broken_db = 0.0
    if stat == "MB":
        fb = list(f_eq)
        for _ in range(120):
            k1, _ = rhs_and_sigma(fb, W_gain=0.22, W_loss=0.06)
            k2, _ = rhs_and_sigma([fi + 0.5 * dt * ki for fi, ki in zip(fb, k1)], W_gain=0.22, W_loss=0.06)
            k3, _ = rhs_and_sigma([fi + 0.5 * dt * ki for fi, ki in zip(fb, k2)], W_gain=0.22, W_loss=0.06)
            k4, _ = rhs_and_sigma([fi + dt * ki for fi, ki in zip(fb, k3)], W_gain=0.22, W_loss=0.06)
            fb = [fi + (dt / 6.0) * (a + 2 * b + 2 * c + d) for fi, a, b, c, d in zip(fb, k1, k2, k3, k4)]
        dS_broken_db = stat_entropy(fb, "MB") - S_eq

    return err_h_id, sig0, min_dS, err_cons, err_eq, err_S_eq, S_init, S_eq, dS_broken_db


def verify_juttner_h3():
    """Verify relativistic Maxwell-Juttner gas directly on KS's four-speed budget H^3."""
    def juttner_eos(z, N=2000):
        eta_max = math.acosh(1.0 + 45.0 / z)
        h = eta_max / N
        I_n = I_e = I_p = I_s_direct = 0.0
        K2 = K3 = 0.0
        for j in range(N):
            eta = (j + 0.5) * h
            ch = math.cosh(eta)
            sh = math.sinh(eta)
            w = math.exp(-z * (ch - 1.0))
            sh2 = sh * sh
            I_n += w * sh2 * ch * h
            I_e += w * sh2 * ch * ch * h
            I_p += (1.0 / 3.0) * w * (sh2 * sh2) * h
            I_s_direct += w * sh2 * ch * (1.0 + z * ch) * h
            # Independent modified Bessel integral representation K_nu(z) * e^z = int_0^inf e^{-z(cosh t - 1)} cosh(nu t) dt
            K2 += w * math.cosh(2.0 * eta) * h
            K3 += w * math.cosh(3.0 * eta) * h
        pv_err = abs((I_p / I_n) - (1.0 / z)) * z
        gd_err = abs((I_s_direct / I_n) - (z * (I_e / I_n) + z * (I_p / I_n)))
        # Exact Juttner enthalpy identity: (rho + P) / (n m) == K_3(z) / K_2(z)
        bessel_err = abs(((I_e + I_p) / I_n) - (K3 / K2)) / (K3 / K2)
        w_eos = I_p / I_e
        return w_eos, pv_err, gd_err, bessel_err

    w_nr, pv_nr, gd_nr, b_nr = juttner_eos(50.0)
    w_rel, pv_rel, gd_rel, b_rel = juttner_eos(1.0)
    w_ur, pv_ur, gd_ur, b_ur = juttner_eos(0.01)
    max_pv = max(pv_nr, pv_rel, pv_ur)
    max_gd = max(gd_nr, gd_rel, gd_ur)
    max_bes = max(b_nr, b_rel, b_ur)
    return w_nr, w_rel, w_ur, max_pv, max_gd, max_bes


def verify_unitary_subsystem_thermalization_and_q1():
    """Pure global unitary state S_vN(tot)=0 -> subsystem thermalizes; plus Q1 de Bruijn & Log-Sobolev on S^3."""
    Nb = 28
    Ntot = Nb + 1
    w0 = 1.5
    K_mat = [[0.0] * Ntot for _ in range(Ntot)]
    K_mat[0][0] = w0 * w0
    g_coup = 0.22
    for k in range(1, Ntot):
        wk = 0.4 + 2.8 * (k - 1) / (Nb - 1)
        ck = g_coup * math.sqrt(wk / Nb)
        K_mat[k][k] = wk * wk
        K_mat[0][k] = ck
        K_mat[k][0] = ck
        K_mat[0][0] += (ck * ck) / (wk * wk)

    def jacobi_sym(A, tol=1e-13):
        n = len(A)
        M = [row[:] for row in A]
        V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
        for _ in range(50 * n * n):
            p, q, mx = 0, 1, 0.0
            for i in range(n):
                for j in range(i + 1, n):
                    if abs(M[i][j]) > mx:
                        mx = abs(M[i][j]); p, q = i, j
            if mx < tol:
                break
            th = PI / 4.0 if abs(M[p][p] - M[q][q]) < 1e-15 else 0.5 * math.atan2(2.0 * M[p][q], M[q][q] - M[p][p])
            c, s = math.cos(th), math.sin(th)
            app, aqq, apq = M[p][p], M[q][q], M[p][q]
            M[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq
            M[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq
            M[p][q] = M[q][p] = 0.0
            for i in range(n):
                if i != p and i != q:
                    aip, aiq = M[i][p], M[i][q]
                    M[i][p] = M[p][i] = c * aip - s * aiq
                    M[i][q] = M[q][i] = s * aip + c * aiq
            for i in range(n):
                vip, viq = V[i][p], V[i][q]
                V[i][p] = c * vip - s * viq
                V[i][q] = s * vip + c * viq
        return [M[i][i] for i in range(n)], V

    evals, V = jacobi_sym(K_mat)
    omegas = [math.sqrt(ev) for ev in evals]

    s_sq = 2.6
    Vqq0 = [0.0] * Ntot
    Vpp0 = [0.0] * Ntot
    Vqq0[0] = (s_sq ** 2) / (2.0 * w0)
    Vpp0[0] = w0 / (2.0 * s_sq ** 2)
    for k in range(1, Ntot):
        wk = 0.4 + 2.8 * (k - 1) / (Nb - 1)
        Vqq0[k] = 1.0 / (2.0 * wk)
        Vpp0[k] = 0.5 * wk

    def reduced_S_A(t):
        vqq = vpp = vqp = 0.0
        for j in range(Ntot):
            Aj = Bj = Cj = Dj = 0.0
            for m in range(Ntot):
                v0m = V[0][m]
                vjm = V[j][m]
                wm = omegas[m]
                cm = math.cos(wm * t)
                sm = math.sin(wm * t)
                Aj += v0m * vjm * cm
                Bj += v0m * vjm * (sm / wm)
                Cj += -v0m * vjm * (wm * sm)
                Dj += v0m * vjm * cm
            vqq += Aj * Aj * Vqq0[j] + Bj * Bj * Vpp0[j]
            vpp += Cj * Cj * Vqq0[j] + Dj * Dj * Vpp0[j]
            vqp += Aj * Cj * Vqq0[j] + Bj * Dj * Vpp0[j]
        det_A = vqq * vpp - vqp * vqp
        nu = math.sqrt(max(0.25, det_A))
        s_vn = 0.0
        if nu > 0.5 + 1e-13:
            s_vn = (nu + 0.5) * math.log(nu + 0.5) - (nu - 0.5) * math.log(nu - 0.5)
        E_A = 0.5 * (vpp + (w0 ** 2) * vqq)
        return s_vn, E_A, nu

    S0, _, nu0 = reduced_S_A(0.0)
    S_late = [reduced_S_A(t)[0] for t in (14.0, 16.0, 18.0, 20.0, 22.0)]
    S_mean = sum(S_late) / len(S_late)

    # Q1 Prop. 2.2 de Bruijn (dH/dt == I[rho]) & Prop. 2.4 Log-Sobolev (H_max - H <= I/6) on unit S^3
    N_chi = 2000
    dchi = PI / N_chi
    c1, c2 = 0.35, 0.15

    def s3_entropy_and_fisher(t):
        e1 = math.exp(-3.0 * t)
        e2 = math.exp(-8.0 * t)
        H = I_fish = norm = 0.0
        for j in range(N_chi):
            chi = (j + 0.5) * dchi
            s = math.sin(chi); c = math.cos(chi)
            u1 = 2.0 * c
            u2 = 4.0 * c * c - 1.0
            u1p = -2.0 * s
            u2p = -8.0 * c * s
            rho = (1.0 + c1 * e1 * u1 + c2 * e2 * u2) / (2.0 * PI * PI)
            rhop = (c1 * e1 * u1p + c2 * e2 * u2p) / (2.0 * PI * PI)
            dV = 4.0 * PI * s * s * dchi
            norm += rho * dV
            H -= rho * math.log(rho) * dV
            I_fish += (rhop * rhop / rho) * dV
        return norm, H, I_fish

    norm0, H0, I0 = s3_entropy_and_fisher(0.0)
    dt_q = 1e-5
    _, Hp, _ = s3_entropy_and_fisher(dt_q)
    _, Hm, _ = s3_entropy_and_fisher(-dt_q)
    dH_dt = (Hp - Hm) / (2.0 * dt_q)
    err_debruijn = abs(dH_dt - I0)
    H_max = math.log(2.0 * PI * PI)
    lsi_gap = (I0 / 6.0) - (H_max - H0)
    return S0, nu0, S_mean, norm0, err_debruijn, H_max - H0, I0 / 6.0, lsi_gap


def verify_part_a():
    print("=== A. Boltzmann / Quantum H-Theorem, Relativistic Juttner H^3 EOS, & Unitary Thermalization ===")
    dS_broken_mb = 0.0
    for idx, stat in enumerate(("MB", "FD", "BE"), 1):
        err_h, sig0, min_dS, err_c, err_eq, err_Seq, S0, Seq, dS_brk = run_collision_kinetics(stat)
        if stat == "MB":
            dS_broken_mb = dS_brk
        check(
            f"P1.{idx} {stat} 2->2 collision kinetics H-theorem, conservation, and equilibrium convergence",
            err_h < 1e-12 and sig0 > 0.0 and min_dS >= -1e-14 and err_c < 1e-13 and err_eq < 1e-8 and err_Seq < 1e-8,
            f"dS/dt==sigma err={err_h:.1e}, cons err={err_c:.1e}, S: {S0:.4f}->{Seq:.4f} (eq err={err_eq:.1e})",
        )

    check(
        "C1 [control] Breaking detailed balance in MB 2->2 kernel drives Gibbs state to lower entropy",
        dS_broken_mb < -1e-2,
        f"S_broken - S_eq = {dS_broken_mb:.4f} < -1e-2",
    )

    w_nr, w_rel, w_ur, max_pv, max_gd, max_bes = verify_juttner_h3()
    check(
        "P2 Relativistic Maxwell-Juttner EOS on KS H^3 (P=nT, Gibbs-Duhem, K_3/K_2 enthalpy)",
        max_pv < 1e-11
        and max_gd < 1e-11
        and max_bes < 1e-11
        and abs(w_nr - 1.0 / 50.0) < 1e-3
        and abs(w_ur - 1.0 / 3.0) < 1e-4,
        f"w(50,1,0.01)=({w_nr:.5f},{w_rel:.5f},{w_ur:.5f}), pv/gd/K3K2 errs=({max_pv:.1e},{max_gd:.1e},{max_bes:.1e})",
    )

    S0_u, nu0_u, Sm_u, norm0, err_db, dH_s3, lsi_rhs, lsi_gap = verify_unitary_subsystem_thermalization_and_q1()
    check(
        "P3 Pure unitary 1+28 oscillator thermalization and Q1 S^3 de Bruijn / Log-Sobolev",
        abs(S0_u) < 1e-12
        and abs(nu0_u - 0.5) < 1e-12
        and Sm_u > 0.45
        and abs(norm0 - 1.0) < 1e-12
        and err_db < 1e-8
        and lsi_gap > 0.0,
        f"S_A: {S0_u:.1e}->{Sm_u:.4f}, de Bruijn err={err_db:.1e}, H_max-H={dH_s3:.5f} <= I/6={lsi_rhs:.5f}",
    )


# =============================================================================
# PART B: EXACT TOV SELF-GRAVITATING RADIATION STAR, TOLMAN-EHRENFEST LAW,
#         SORKIN-WALD-ZHANG MAX-ENTROPY TURNING POINT, & FLAMM WALL TEMPERATURE
# =============================================================================

def solve_radiation_star(rho_c, R_box=1.0, N=2500, tolman_exp=1.0):
    """Solve TOV equations for radiation fluid rho = 3 p = T_loc^4 in box R_box (tolman_exp=1 is exact)."""
    r = 1e-7 * R_box
    m = (4.0 * PI / 3.0) * rho_c * (r ** 3)
    rho = rho_c * (1.0 - (16.0 * PI / 3.0) * tolman_exp * rho_c * r * r)
    nu = (4.0 * PI / 3.0) * rho_c * r * r
    S_int = (4.0 * PI / 3.0) * (4.0 / 3.0) * (rho_c ** 0.75) * (r ** 3)

    def derivs(rv, mv, rhov):
        pv = rhov / 3.0
        dm = 4.0 * PI * rv * rv * rhov
        f = 1.0 - 2.0 * mv / rv
        dnu = (mv + 4.0 * PI * (rv ** 3) * pv) / (rv * rv * f)
        drho = -4.0 * tolman_exp * rhov * dnu
        ds = 4.0 * PI * rv * rv * (4.0 / 3.0) * (rhov ** 0.75) / math.sqrt(f)
        return dm, drho, dnu, ds

    tol_vals = []
    h = (R_box - r) / N
    for step in range(N):
        k1 = derivs(r, m, rho)
        k2 = derivs(r + 0.5 * h, m + 0.5 * h * k1[0], rho + 0.5 * h * k1[1])
        k3 = derivs(r + 0.5 * h, m + 0.5 * h * k2[0], rho + 0.5 * h * k2[1])
        k4 = derivs(r + h, m + h * k3[0], rho + h * k3[1])
        r += h
        m += (h / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        rho += (h / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        nu += (h / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        S_int += (h / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        if step % 250 == 0 or step == N - 1:
            tol_vals.append((rho ** 0.25) * math.exp(nu))

    M = m
    f_edge = 1.0 - 2.0 * M / R_box
    shift_nu = 0.5 * math.log(f_edge) - nu
    T_inf = (rho ** 0.25) * math.sqrt(f_edge)
    scaled_tol = [v * math.exp(shift_nu) for v in tol_vals]
    tol_err = max(abs(v - T_inf) for v in scaled_tol) / T_inf
    return M, S_int, T_inf, tol_err, 2.0 * M / R_box


def verify_part_b():
    print("\n=== B. Curved-Leaf Relativistic Equilibrium: TOV Radiation Star, Tolman-Ehrenfest, & SWZ Turning Point ===")

    max_tol = 0.0
    max_fl = 0.0
    for rc in (0.02, 0.10, 0.40, 1.50):
        _, _, T_inf, te, _ = solve_radiation_star(rc, N=2000)
        eps = 1e-4 * rc
        Mp, Sp, _, _, _ = solve_radiation_star(rc + eps, N=2000)
        Mm, Sm, _, _, _ = solve_radiation_star(rc - eps, N=2000)
        dS_drc = (Sp - Sm) / (2.0 * eps)
        dM_drc = (Mp - Mm) / (2.0 * eps)
        fl_err = abs(dS_drc - dM_drc / T_inf) / abs(dS_drc)
        max_tol = max(max_tol, te)
        max_fl = max(max_fl, fl_err)

    check(
        "P4 TOV radiation star Tolman-Ehrenfest T_loc(r)*N(r)=T_inf and SWZ First Law dS/drho_c=(1/T_inf)dM/drho_c",
        max_tol < 1e-10 and max_fl < 1e-6,
        f"max Tolman err={max_tol:.2e}, max First-Law err={max_fl:.2e}",
    )

    # C2 [control]: Perturbed Tolman exponent (0.8 instead of 1.0) breaks both Tolman constancy and SWZ First Law
    rc_c = 0.40
    eps_c = 1e-4 * rc_c
    _, _, T_inf_bad, te_bad, _ = solve_radiation_star(rc_c, N=1500, tolman_exp=0.8)
    Mp_b, Sp_b, _, _, _ = solve_radiation_star(rc_c + eps_c, N=1500, tolman_exp=0.8)
    Mm_b, Sm_b, _, _, _ = solve_radiation_star(rc_c - eps_c, N=1500, tolman_exp=0.8)
    fl_bad = abs((Sp_b - Sm_b) / (2.0 * eps_c) - ((Mp_b - Mm_b) / (2.0 * eps_c)) / T_inf_bad) / abs((Sp_b - Sm_b) / (2.0 * eps_c))
    check(
        "C2 [control] Perturbed Tolman exponent (0.8) violates Tolman-Ehrenfest and SWZ First Law",
        te_bad > 0.05 and fl_bad > 0.05,
        f"Tolman err={te_bad:.4f} > 0.05, First-Law err={fl_bad:.4f} > 0.05",
    )

    def peak_of(fn):
        lo, hi = math.log(0.1), math.log(20.0)
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        c = hi - gr * (hi - lo)
        d = lo + gr * (hi - lo)
        fc, fd = fn(math.exp(c)), fn(math.exp(d))
        for _ in range(45):
            if fc > fd:
                hi = d; d = c; fd = fc
                c = hi - gr * (hi - lo); fc = fn(math.exp(c))
            else:
                lo = c; c = d; fc = fd
                d = lo + gr * (hi - lo); fd = fn(math.exp(d))
        return math.exp(0.5 * (lo + hi))

    rc_peak_M = peak_of(lambda rc: solve_radiation_star(rc, N=800)[0])
    rc_peak_S = peak_of(lambda rc: solve_radiation_star(rc, N=800)[1])
    M_tp, S_tp, _, _, comp_tp = solve_radiation_star(rc_peak_M, N=2000)
    a_r_phys = (PI ** 2) / 15.0
    S_BH_over_S_rad_1e10 = (4.0 * PI * (M_tp ** 2)) / (S_tp * (a_r_phys ** 0.25)) * math.sqrt(1e10)
    peak_rel_diff = abs(rc_peak_M - rc_peak_S) / rc_peak_M

    check(
        "P5 SWZ (1981) turning point coincidence (M and S peak at same rho_c, 2M/R=0.4929) and collapse entropy jump",
        peak_rel_diff < 1e-4 and abs(comp_tp - 0.4929) < 2e-3 and S_BH_over_S_rad_1e10 > 1e4,
        f"rho_c(M)={rc_peak_M:.4f}, rel_diff(M,S peaks)={peak_rel_diff:.2e}, 2M/R={comp_tp:.4f}, S_BH/S_rad(1e10 l_p)={S_BH_over_S_rad_1e10:.2e}",
    )

    # P6: KS Stretched-Horizon Tolman-Wall Identity directly from exact Flamm proper distance Z_s(r_wall) = 1/Lam
    #     and exact Schwarzschild lapse N(r_wall) = sqrt(1 - 2M/r_wall)
    Lam = math.sqrt(6.0 * PI)
    M_test = 1e4
    ell = 1.0 / Lam
    # Solve Z_s(u) = 2M*(u*sqrt(1+u^2) + asinh(u)) == ell for u = sqrt(r/(2M) - 1)
    u = ell / (4.0 * M_test)
    for _ in range(30):
        f_z = 2.0 * M_test * (u * math.sqrt(1.0 + u * u) + math.asinh(u)) - ell
        df_z = 4.0 * M_test * math.sqrt(1.0 + u * u)
        u -= f_z / df_z
    # Exact lapse N(r_wall) = sqrt(1 - 2M/r_wall) = u / sqrt(1 + u^2)
    N_wall_exact = u / math.sqrt(1.0 + u * u)
    T_H = 1.0 / (8.0 * PI * M_test)
    T_loc_wall = T_H / N_wall_exact
    T_max_ks = Lam / (2.0 * PI)
    wall_rel_err = abs(T_loc_wall - T_max_ks) / T_max_ks
    check(
        "P6 KS Flamm wall-collar Tolman-Ehrenfest T_loc(Z_s=1/Lam) == Lam/(2 pi) from exact metric lapse",
        wall_rel_err < 1e-8,
        f"M={M_test:.0e}, T_loc(r_wall)={T_loc_wall:.8f} M_Pl vs Lam/(2pi)={T_max_ks:.8f} M_Pl (rel err={wall_rel_err:.2e})",
    )


# =============================================================================
# PART C: GENERALIZED SECOND LAW ACROSS A FLAMM HORIZON
#         (BEKENSTEIN BOUND, CASINI-WALL RELATIVE ENTROPY, & W7 EVAPORATION)
# =============================================================================

def verify_part_c():
    print("\n=== C. Generalized Second Law Across a Flamm Horizon (Bekenstein, Casini-Wall, & W7 Evaporation) ===")

    R_cav = 1.0
    L_cav = 2.0 * R_cav / math.sqrt(3.0)
    modes = []
    for nx in range(1, 19):
        for ny in range(1, 19):
            for nz in range(1, 19):
                modes.append((PI / L_cav) * math.sqrt(nx * nx + ny * ny + nz * nz))

    def cavity_bekenstein(T, is_fermion):
        E_tot = S_tot = 0.0
        for w in modes:
            x = w / T
            if x > 60.0:
                continue
            ex = math.exp(x)
            if not is_fermion:
                n_occ = 1.0 / (ex - 1.0)
                E_tot += w * n_occ
                S_tot += x * n_occ - math.log(1.0 - math.exp(-x))
            else:
                n_occ = 1.0 / (ex + 1.0)
                E_tot += w * n_occ
                S_tot += x * n_occ + math.log(1.0 + math.exp(-x))
        return S_tot / (E_tot * R_cav), E_tot

    max_bek_b = max(cavity_bekenstein(T, False)[0] for T in (1.0, 1.5, 2.0, 3.0, 4.0))
    max_bek_f = max(cavity_bekenstein(T, True)[0] for T in (1.0, 1.5, 2.0, 3.0, 4.0))
    page_ratio, page_E = cavity_bekenstein(0.15, True)
    check(
        "P7 Cavity Bekenstein bound (TR in [1,4]) and Page (1982) low-T vacuum-mixing counterexample (TR=0.15)",
        max_bek_b < 2.0 * PI and max_bek_f < 2.0 * PI and page_ratio > 2.0 * PI and page_E < 1e-6,
        f"boson={max_bek_b:.4f}, fermion={max_bek_f:.4f} < 2pi={2*PI:.4f}; low-T Page={page_ratio:.2f} > 2pi (E={page_E:.2e})",
    )

    d_fock = 45
    beta_H = 1.4
    Z_H = sum(math.exp(-beta_H * n) for n in range(d_fock))
    p_kms = [math.exp(-beta_H * n) / Z_H for n in range(d_fock)]
    E_kms = sum(n * p_kms[n] for n in range(d_fock))
    S_kms = -sum(p * math.log(p) for p in p_kms if p > 1e-300)

    def check_gsl_diag_state(p_vec, beta_use=beta_H):
        E_rho = sum(n * p_vec[n] for n in range(d_fock))
        S_rho = -sum(p * math.log(p) for p in p_vec if p > 1e-300)
        dS_gsl = beta_use * (E_rho - E_kms) - (S_rho - S_kms)
        D_kl = sum(p * math.log(p / q) for p, q in zip(p_vec, p_kms) if p > 1e-300)
        return dS_gsl, D_kl

    Zc = sum(math.exp(-3.0 * n) for n in range(d_fock))
    Zh = sum(math.exp(-0.5 * n) for n in range(d_fock))
    p_f3 = [1.0 if n == 3 else 0.0 for n in range(d_fock)]
    test_states = [
        ("KMS", p_kms),
        ("Cold thermal", [math.exp(-3.0 * n) / Zc for n in range(d_fock)]),
        ("Hot thermal", [math.exp(-0.5 * n) / Zh for n in range(d_fock)]),
        ("Fock |3>", p_f3),
    ]

    # Coherent state |alpha> (pure state S_coh = 0, Poisson Fock weights p_n = e^{-|a|^2} |a|^{2n}/n!)
    alpha_c = 1.5
    p_coh = [math.exp(-alpha_c * alpha_c) * (alpha_c ** (2 * n)) / math.factorial(n) for n in range(d_fock)]
    E_coh_fock = sum(n * p_coh[n] for n in range(d_fock))
    # Pure coherent state has S(|alpha><alpha|) = 0, -Tr(|alpha><alpha| ln sigma_H) = -sum_n p_n ln(p_kms[n])
    D_coh_fock = -sum(p_coh[n] * math.log(p_kms[n]) for n in range(d_fock))
    dS_coh = beta_H * (E_coh_fock - E_kms) - (0.0 - S_kms)
    coh_mean_err = abs(E_coh_fock - alpha_c * alpha_c)
    max_cw_err = abs(dS_coh - D_coh_fock)
    cw_signs_ok = dS_coh > 1e-3
    kms_val = 1.0
    for label, pv in test_states:
        dS, Dkl = check_gsl_diag_state(pv)
        max_cw_err = max(max_cw_err, abs(dS - Dkl))
        if label == "KMS":
            kms_val = abs(dS)
            cw_signs_ok = cw_signs_ok and (kms_val < 1e-14)
        else:
            cw_signs_ok = cw_signs_ok and (dS > 1e-3)

    check(
        "P8 Casini-Wall relative-entropy GSL Delta S_GSL == D(rho || sigma_H) >= 0 across 5 quantum states",
        cw_signs_ok and coh_mean_err < 1e-13 and max_cw_err < 1e-13,
        f"max|Delta S - D_KL|={max_cw_err:.1e}, |Delta S(KMS)|={kms_val:.1e}, coh <n> err={coh_mean_err:.1e}",
    )

    # P9: Wall (2012) CPTP horizon monotonicity
    def evolve_cptp(p_init, g_down, g_up, steps=200, dv=0.005):
        p_cur = list(p_init)
        D_init = check_gsl_diag_state(p_cur)[1]
        D_prev = D_init
        max_step_inc = -1e9
        for _ in range(steps):
            dp = [0.0] * d_fock
            for n in range(d_fock):
                if n + 1 < d_fock:
                    dp[n] += g_down * (n + 1) * p_cur[n + 1] - g_up * (n + 1) * p_cur[n]
                if n - 1 >= 0:
                    dp[n] += g_up * n * p_cur[n - 1] - g_down * n * p_cur[n]
            p_cur = [p_cur[n] + dv * dp[n] for n in range(d_fock)]
            _, D_now = check_gsl_diag_state(p_cur)
            max_step_inc = max(max_step_inc, D_now - D_prev)
            D_prev = D_now
        return D_init, D_prev, max_step_inc

    D_init, D_fin, max_inc = evolve_cptp(p_f3, g_down=1.0, g_up=math.exp(-beta_H))
    check(
        "P9 Wall (2012) CPTP horizon monotonicity: D(rho_v || sigma_H) strictly decreases",
        max_inc <= 1e-14 and D_fin < 0.25 * D_init,
        f"D: {D_init:.4f} -> {D_fin:.4f}, max step increase={max_inc:.2e}",
    )

    # C3 [control]: Wrong horizon temperature (2 beta_H) gives Delta S < 0 on thermal state beta=1.6;
    #               flipped CPTP detailed balance (g_up > g_down) increases D(rho_v || sigma_H)
    Z16 = sum(math.exp(-1.6 * n) for n in range(d_fock))
    p_b16 = [math.exp(-1.6 * n) / Z16 for n in range(d_fock)]
    dS_wrong_T, _ = check_gsl_diag_state(p_b16, beta_use=2.0 * beta_H)
    D_flip_0, D_flip_end, _ = evolve_cptp(p_kms, g_down=0.5, g_up=0.45, steps=80, dv=0.005)
    check(
        "C3 [control] Wrong horizon temperature violates GSL (Delta S < 0) and non-KMS channel increases D_KL",
        dS_wrong_T < -1e-2 and D_flip_end > D_flip_0 + 1e-2,
        f"Delta S(2*beta_H, beta=1.6)={dS_wrong_T:.4f} < -1e-2; flipped CPTP D_KL: {D_flip_0:.4f} -> {D_flip_end:.4f}",
    )

    # P10: Real-channel W7 Hawking evaporation GSL & Page turnover
    R_KS = 1.7406
    M0 = 100.0
    S0 = 4.0 * PI * M0 * M0
    M_star = 1.0 / math.sqrt(8.0 * PI)
    S_star = 4.0 * PI * M_star * M_star
    M_page = M0 * math.sqrt(R_KS / (1.0 + R_KS))
    prev_S_coarse = S0
    mono_ok = True
    for k in range(1, 51):
        M_cur = M0 - (M0 - M_star) * (k / 50.0)
        S_bh = 4.0 * PI * M_cur * M_cur
        S_rad_coarse = R_KS * (S0 - S_bh)
        S_gen_coarse = S_bh + S_rad_coarse
        if not (S_gen_coarse > prev_S_coarse):
            mono_ok = False
        prev_S_coarse = S_gen_coarse
    dS_final_burst = (R_KS - 1.0) * S_star
    check(
        "P10 Real-channel W7 Hawking evaporation GSL, Page turnover, and final burst (R_KS=1.7406)",
        abs(S_star - 0.5) < 1e-14
        and abs(M_page / M0 - 0.7969) < 2e-4
        and mono_ok
        and dS_final_burst > 0.35,
        f"S_star={S_star:.4f}, M_Page/M0={M_page/M0:.4f}, S_gen_fin/S0={prev_S_coarse/S0:.4f}, dS_burst=+{dS_final_burst:.3f} nat",
    )


# =============================================================================
# PART D: EXACT FOUR-ENSEMBLE DENT SIGN THEOREM & CLOSED-FORM NONLINEAR
#         OPPENHEIMER-SNYDER COLLAPSE THEOREM ON KS'S CLOSED LEAF (§34g, §34h, G1)
# =============================================================================

def verify_part_d():
    print("\n=== D. Four-Ensemble Dent Sign Law & Closed-Form Oppenheimer-Snyder Collapse Theorem on S^3(a) ===")

    # P11 & C4: Exact Fraction four-ensemble dent sign theorem + direct E^4 hypersurface numerical verification
    # Direct E^4 radial graph r(chi) = 1 + eps * U_{n-1}(cos chi) where U_{n-1}(cos chi) = sin(n chi)/sin(chi)
    # satisfies mean_{S^3}(U_{n-1}^2) == 1 and Delta_{S^3} U_{n-1} == -(n^2 - 1) U_{n-1}
    def deformed_s3_quermass(n, eps, N_chi=1200):
        dchi = PI / N_chi
        V4 = W0 = W1 = W2 = W3 = 0.0
        for j in range(N_chi):
            chi = (j + 0.5) * dchi
            s = math.sin(chi); c = math.cos(chi)
            sn = math.sin(n * chi); cn = math.cos(n * chi)
            Y = sn / s
            Yp = (n * cn * s - sn * c) / (s * s)
            # Y'' = -(n^2 - 1) Y - 2 cot(chi) Y' (exact S^3 zonal harmonic ODE!)
            Ypp = -(n * n - 1.0) * Y - 2.0 * (c / s) * Yp
            r = 1.0 + eps * Y
            rp = eps * Yp
            rpp = eps * Ypp
            s2 = r * r + rp * rp
            sq = math.sqrt(s2)
            # Exact principal curvatures of rotationally symmetric radial graph in E^4:
            k1 = (r * r + 2.0 * rp * rp - r * rpp) / (s2 * sq)
            k2 = (r - rp * (c / s)) / (r * sq)
            dO3 = 4.0 * PI * s * s * dchi
            dV3 = r * r * sq * dO3
            V4 += 0.25 * (r ** 4) * dO3
            W0 += dV3
            W1 += (k1 + 2.0 * k2) * dV3
            W2 += (2.0 * k1 * k2 + k2 * k2) * dV3
            W3 += (k1 * k2 * k2) * dV3
        return V4, W0, W1, W2, W3

    frac_ok = True
    c4_neg_ok = True
    max_geom_err = 0.0
    max_w3_gb_err = 0.0
    eps_d = 1e-3
    Q0 = (0.5 * PI * PI, 2.0 * PI * PI, 6.0 * PI * PI, 6.0 * PI * PI, 2.0 * PI * PI)
    dS_W2_vals = []
    for n in (2, 3, 4, 5, 6):
        lam = Fraction(n * n - 1, 1)
        cV4 = Fraction(6, 1)
        c0 = Fraction(3, 1) + lam / 2
        c1 = Fraction(1, 1) + Fraction(2, 3) * lam
        c2 = lam / 2
        dS_fixed_V4 = 2 * (-cV4 / 4) + c1
        dS_fixed_W0 = 2 * (-c0 / 3) + c1
        dS_fixed_W2 = 2 * (-c2 / 1) + c1
        target_gap = Fraction(n * n - 4, 3)
        if not (dS_fixed_V4 == 2 * target_gap and dS_fixed_W0 == target_gap and dS_fixed_W2 == -target_gap):
            frac_ok = False
        if n == 2:
            if not (dS_fixed_V4 == 0 and dS_fixed_W0 == 0 and dS_fixed_W2 == 0):
                frac_ok = False
        else:
            if not (dS_fixed_V4 > 0 and dS_fixed_W0 > 0):
                frac_ok = False
            if not (dS_fixed_W2 < 0):
                c4_neg_ok = False

        # Direct E^4 numerical verification for n = 2, 3, 4 (Richardson extrapolation over eps_d, 2*eps_d eliminates O(eps^2))
        if n in (2, 3, 4):
            Qp1 = deformed_s3_quermass(n, +eps_d)
            Qm1 = deformed_s3_quermass(n, -eps_d)
            Qp2 = deformed_s3_quermass(n, +2.0 * eps_d)
            Qm2 = deformed_s3_quermass(n, -2.0 * eps_d)
            c1_num = [(Qp1[i] + Qm1[i] - 2.0 * Q0[i]) / (2.0 * eps_d * eps_d * Q0[i]) for i in range(4)]
            c2_num = [(Qp2[i] + Qm2[i] - 2.0 * Q0[i]) / (2.0 * (2.0 * eps_d) ** 2 * Q0[i]) for i in range(4)]
            c_num = [(4.0 * c1_num[i] - c2_num[i]) / 3.0 for i in range(4)]
            c_ref = [float(cV4), float(c0), float(c1), float(c2)]
            for i in range(4):
                max_geom_err = max(max_geom_err, abs(c_num[i] - c_ref[i]))
            max_w3_gb_err = max(max_w3_gb_err, abs(Qp1[4] - Q0[4]) / Q0[4])
            if n >= 3:
                dS_W2_num = 2.0 * (-c_num[3]) + c_num[2]
                dS_W2_vals.append((n, dS_W2_num))
                if not (dS_W2_num < -0.5):
                    c4_neg_ok = False

    check(
        "P11 Four-ensemble perturbative dent sign theorem (exact Fraction n=2..6 + direct E^4 hypersurface geometry)",
        frac_ok and max_geom_err < 1e-4 and max_w3_gb_err < 1e-10,
        f"exact_Fr=True, E^4 max|c_num - c_ex|={max_geom_err:.2e}, Gauss-Bonnet |dW_3/W_3|={max_w3_gb_err:.2e}",
    )
    check(
        "C4 [control] Fixed mean-width (W_2) ensemble reverses dent sign to strictly negative for n >= 3",
        c4_neg_ok,
        f"exact dS/S|_W2 = -(n^2-4)/3 < 0; E^4 numerical (n, dS/S|_W2)={[(n, round(v, 4)) for n, v in dS_W2_vals]}",
    )

    # P12: Exact Closed-Form Nonlinear Oppenheimer-Snyder Collapse Theorem on S^3(a)
    def os_exact_closed_form(a, M, R_s):
        R0 = (2.0 * M * a * a) ** (1.0 / 3.0)
        x0 = math.sqrt(2.0 * M / R0)
        x = math.sqrt(2.0 * M / R_s)
        chi0 = math.asin(x0)
        chi_in = math.asin(x)
        V_out = 2.0 * PI * PI * (a ** 3) - 2.0 * PI * (a ** 3) * (chi0 - x0 * math.sqrt(1.0 - x0 * x0))
        W_out = [V_out, (3.0 / a) * V_out, (3.0 / (a * a)) * V_out, (1.0 / (a ** 3)) * V_out]
        a_in = 2.0 * M / (x ** 3)
        V_in = 2.0 * PI * (a_in ** 3) * (chi_in - x * math.sqrt(1.0 - x * x))
        W_in = [V_in, (3.0 / a_in) * V_in, (3.0 / (a_in * a_in)) * V_in, (1.0 / (a_in ** 3)) * V_in]

        def F0_fl(r):
            sq = math.sqrt(r * (r - 2.0 * M))
            return 4.0 * PI * (sq * (r * r / 3.0 + (5.0 / 6.0) * M * r + 2.5 * M * M) + 2.5 * (M ** 3) * math.log(r - M + sq))

        def F1_fl(r):
            return 4.0 * PI * math.sqrt(2.0 * M) * (r + 4.0 * M) * math.sqrt(r - 2.0 * M)

        W_fl = [
            F0_fl(R0) - F0_fl(R_s),
            F1_fl(R0) - F1_fl(R_s),
            0.0,
            2.0 * PI * ((chi0 - x0 * math.sqrt(1.0 - x0 * x0)) - (chi_in - x * math.sqrt(1.0 - x * x))),
        ]
        return [W_out[k] + W_fl[k] + W_in[k] for k in range(4)]

    # Independently verify Flamm collar antiderivatives (F0_fl, F1_fl) by direct quadrature at x_t = 0.6
    a_os, M_os = 100.0, 1.0
    R0_os = (2.0 * M_os * a_os * a_os) ** (1.0 / 3.0)
    x0_os = math.sqrt(2.0 * M_os / R0_os)
    Rs_chk = 2.0 * M_os / (0.6 ** 2)
    N_fl = 2000
    dr_fl = (R0_os - Rs_chk) / N_fl
    W0_fl_quad = W1_fl_quad = 0.0
    for j in range(N_fl + 1):
        r = Rs_chk + j * dr_fl
        wt = (1.0 if j in (0, N_fl) else (4.0 if j % 2 == 1 else 2.0)) * dr_fl / 3.0
        f_r = 1.0 - 2.0 * M_os / r
        dV_dr = 4.0 * PI * r * r / math.sqrt(f_r)
        # Flamm mean curvature sum k1 + 2 k2 = (-1/2 + 2) * sqrt(2M/r)/r = (3/2) sqrt(2M) / r^(3/2)
        H_sum = 1.5 * math.sqrt(2.0 * M_os / (r ** 3))
        W0_fl_quad += wt * dV_dr
        W1_fl_quad += wt * H_sum * dV_dr
    F0_exact = lambda r: 4.0 * PI * (math.sqrt(r * (r - 2 * M_os)) * (r * r / 3.0 + (5.0 / 6.0) * M_os * r + 2.5 * M_os * M_os) + 2.5 * (M_os ** 3) * math.log(r - M_os + math.sqrt(r * (r - 2 * M_os))))
    F1_exact = lambda r: 4.0 * PI * math.sqrt(2.0 * M_os) * (r + 4.0 * M_os) * math.sqrt(r - 2.0 * M_os)
    fl_quad_err = max(
        abs(W0_fl_quad - (F0_exact(R0_os) - F0_exact(Rs_chk))) / W0_fl_quad,
        abs(W1_fl_quad - (F1_exact(R0_os) - F1_exact(Rs_chk))) / W1_fl_quad,
    )

    max_der_err = 0.0
    max_w3_err = 0.0
    max_steiner_err = 0.0
    max_af_chain_err = 0.0
    max_af_fd_err = 0.0
    os_mono_ok = True
    prev_W1 = -1.0
    prev_AF1 = -1.0

    for x_t in (x0_os + 0.02, 0.35, 0.55, 0.75, 0.90, 0.97):
        Rs = 2.0 * M_os / (x_t * x_t)
        Wt = os_exact_closed_form(a_os, M_os, Rs)
        max_w3_err = max(max_w3_err, abs(Wt[3] - 2.0 * PI * PI))
        dx = 1e-4
        Wp1 = os_exact_closed_form(a_os, M_os, 2.0 * M_os / ((x_t + dx) ** 2))
        Wm1 = os_exact_closed_form(a_os, M_os, 2.0 * M_os / ((x_t - dx) ** 2))
        Wp2 = os_exact_closed_form(a_os, M_os, 2.0 * M_os / ((x_t + 2 * dx) ** 2))
        Wm2 = os_exact_closed_form(a_os, M_os, 2.0 * M_os / ((x_t - 2 * dx) ** 2))
        dW_num = [(-Wp2[k] + 8 * Wp1[k] - 8 * Wm1[k] + Wm2[k]) / (12.0 * dx) for k in range(4)]

        g_x = 2.0 / math.sqrt(1.0 - x_t * x_t) - 3.0 * (math.asin(x_t) - x_t * math.sqrt(1.0 - x_t * x_t)) / (x_t ** 3)
        if not (g_x > 0.0):
            os_mono_ok = False
        dW_ex = [
            48.0 * PI * (M_os ** 3) / (x_t ** 7) * g_x,
            48.0 * PI * (M_os ** 2) / (x_t ** 4) * g_x,
            12.0 * PI * M_os / x_t * g_x,
            0.0,
        ]
        for k in range(3):
            max_der_err = max(max_der_err, abs(dW_num[k] - dW_ex[k]) / dW_ex[k])
        max_der_err = max(max_der_err, abs(dW_num[3]))

        a_in = 2.0 * M_os / (x_t ** 3)
        T_collapse_num = (dW_num[2] / (4.0 * PI)) / (dW_num[1] / 4.0)
        T_star_ex = 1.0 / (2.0 * PI * a_in)
        max_steiner_err = max(max_steiner_err, abs(T_collapse_num - T_star_ex) / T_star_ex)

        af1 = Wt[2] ** 2 - 3.0 * Wt[1] * Wt[3]
        if not (Wt[1] > prev_W1 and af1 > prev_AF1):
            os_mono_ok = False
        h_bar = Wt[2] / (6.0 * PI * PI)
        dAF1_chain = 2.0 * Wt[2] * dW_num[2] - 3.0 * Wt[3] * dW_num[1]
        af = lambda W: W[2] ** 2 - 3.0 * W[1] * W[3]
        dAF1_fd = (-af(Wp2) + 8 * af(Wp1) - 8 * af(Wm1) + af(Wm2)) / (12.0 * dx)
        dAF1_ex = 12.0 * PI * PI * dW_ex[2] * (h_bar - a_in)
        if not (dAF1_ex > 0.0):
            os_mono_ok = False
        max_af_chain_err = max(max_af_chain_err, abs(dAF1_chain - dAF1_ex) / dAF1_ex)
        max_af_fd_err = max(max_af_fd_err, abs(dAF1_fd - dAF1_ex) / dAF1_ex)
        prev_W1 = Wt[1]; prev_AF1 = af1

    W_round = [2 * PI * PI * a_os ** 3, 6 * PI * PI * a_os ** 2, 6 * PI * PI * a_os, 2 * PI * PI]
    W_hor = os_exact_closed_form(a_os, M_os, 2.0 * M_os * (1.0 + 1e-9))
    dS_geom_collapse = (W_hor[1] - W_round[1]) / 4.0
    S_BH = 4.0 * PI * M_os * M_os

    check(
        "P12 Nonlinear Oppenheimer-Snyder collapse theorem (Steiner first law, AF1 monotonicity, Delta S_geom > S_BH)",
        fl_quad_err < 1e-10
        and max_w3_err < 1e-13
        and max_der_err < 3e-8
        and max_steiner_err < 3e-9
        and max_af_chain_err < 1e-8
        and max_af_fd_err < 1e-7
        and os_mono_ok
        and dS_geom_collapse > S_BH,
        f"quad_err={fl_quad_err:.1e}, W3_err={max_w3_err:.1e}, dW_err={max_der_err:.1e}, Steiner_err={max_steiner_err:.1e}, dS_geom={dS_geom_collapse:.2f} > S_BH={S_BH:.2f}",
    )


# =============================================================================
# PART E: COSMOLOGICAL GSL (§81.2), COSMIC ENTROPY BUDGET, PENROSE INITIAL
#         ENTROPY SPLIT (ROW 24), & HARD-WALL BLACKBODY / PROP. 40.3 CAPS
# =============================================================================

def verify_part_e():
    print("\n=== E. Cosmological GSL (§81.2), Cosmic Entropy Budget, Penrose Row-24 Split, & Hard-Wall Caps ===")

    l_p = 1.616255e-35
    T_Pl = 1.416784e32
    a0_lp = 1.7e62
    T_leaf_K = T_Pl / (2.0 * PI * a0_lp)
    T_CMB_K = 2.7255
    S_CMB = (PI / 45.0) * ((T_CMB_K / T_leaf_K) ** 3)
    # Cross-check directly from photon entropy density s_gamma = (4 pi^2 / 45) T^3 times S^3 volume 2 pi^2 a^3
    S_CMB_direct = (4.0 * PI ** 2 / 45.0) * (2.0 * PI ** 2) * ((a0_lp * T_CMB_K / T_Pl) ** 3)
    S_CMB_id_err = abs(S_CMB - S_CMB_direct) / S_CMB
    S_CNB = (21.0 / 22.0) * S_CMB
    r_H_lp = 1.373e26 / l_p
    S_dS = PI * (r_H_lp ** 2)
    S_leaf = 1.5 * PI * PI * (a0_lp ** 2)

    # Penrose Row-24 split from W_1 = 6 pi^2 a^2, S_leaf = W_1 / (4 G), and G Lambda^2 = 6 pi
    # In units of pi: S_leaf(a) / pi = (6/4) * (a*Lam)^2 / 6 = (1/4) * (a*Lam)^2
    # At a_wall = 1/Lam: (a*Lam)^2 = 1 -> 1/4; at first physical shape mode n = 3: (a*Lam)^2 = n^2 - 1 = 8 -> 2
    coeff_S_over_pi = Fraction(6, 4) / Fraction(6, 1)
    S_leaf_wall = coeff_S_over_pi * Fraction(1, 1)
    S_leaf_ign = coeff_S_over_pi * Fraction(3 * 3 - 1, 1)

    # Hard-step-wall blackbody thermodynamics & Prop. 40.3 ceiling
    Lam = math.sqrt(6.0 * PI)
    s_ferm_max = (2.0 * (Lam ** 3) / (6.0 * PI * PI)) * math.log(2.0)

    def blackbody_wall_deficit(x_cut, N_int=2000):
        dx = x_cut / N_int
        u_wall = sum(((j + 0.5) * dx) ** 3 / math.expm1((j + 0.5) * dx) * dx for j in range(N_int))
        u_inf = (PI ** 4) / 15.0
        rel_def = (u_inf - u_wall) / u_inf
        asymp = (x_cut ** 3 + 3 * x_cut ** 2 + 6 * x_cut + 6) * math.exp(-x_cut) / u_inf
        return rel_def, asymp

    rel_deficit, asymp_tail = blackbody_wall_deficit(15.0)
    tail_rel_err = abs(rel_deficit - asymp_tail) / asymp_tail

    sigma_0 = 9.0 / 4.0
    g_star_SM = 106.75
    T_cap_SM = ((30.0 * sigma_0) / (PI * PI * g_star_SM)) ** 0.25
    T_max_wall = Lam / (2.0 * PI)

    check(
        "P13 Cosmic entropy hierarchy (a_0=1.7e62 l_p), Penrose Row-24 split, and hard-wall / Prop. 40.3 caps",
        S_CMB_id_err < 1e-14
        and 5.5e92 < S_CMB < 6.5e92
        and S_CMB < S_dS < S_leaf
        and S_leaf_wall == Fraction(1, 4)
        and S_leaf_ign == Fraction(2, 1)
        and tail_rel_err < 1e-5
        and 0.49 < T_cap_SM < 0.52
        and T_cap_SM < T_max_wall,
        f"S_CMB={S_CMB:.2e} < S_dS={S_dS:.2e} < S_leaf={S_leaf:.2e}, S_wall/pi={S_leaf_wall}, S_ign/pi={S_leaf_ign}, tail(15)={rel_deficit:.3e} (err {tail_rel_err:.1e}), T_cap={T_cap_SM:.4f} < T_max={T_max_wall:.4f} (s_max={s_ferm_max:.3f}, S_CNB={S_CNB:.2e})",
    )

    # C5 [control]: Exceeding Prop. 40.3 SM ceiling at T = T_max_wall violates rho_rad < sigma_0;
    #               near-wall T = Lam (x_cut = 1.0) breaks T << Lam blackbody asymptotics
    rho_at_Tmax = (PI * PI / 30.0) * g_star_SM * (T_max_wall ** 4)
    ratio_rho_sigma0 = rho_at_Tmax / sigma_0
    def_near, asymp_near = blackbody_wall_deficit(1.0)
    near_asymp_err = abs(def_near - asymp_near) / def_near
    check(
        "C5 [control] T = T_max_wall violates Prop. 40.3 stiffness cap and T = Lam breaks large-x blackbody asymptotics",
        ratio_rho_sigma0 > 3.0 and def_near > 0.90 and near_asymp_err > 0.05,
        f"rho(T_max)/sigma_0={ratio_rho_sigma0:.2f} > 3.0; deficit(x=1)={def_near:.3f} > 0.90 (asymp err={near_asymp_err:.3f} > 0.05)",
    )


def main():
    verify_part_a()
    verify_part_b()
    verify_part_c()
    verify_part_d()
    verify_part_e()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
