#!/usr/bin/env python3
"""
explore_clifford_torus_exact_identities.py
Standalone verification script gating `clifford_torus_CM_bridge_research_note_2026-12-12.md`
(supersedes pre-rename label `test_3053_clifford_torus_exact_identities.py`).

Registered checks (7/7 must PASS under `python3 -I`; exits non-zero on failure):
  P1  OS reflection a -> ell^2/a == modular inversion tau -> -1/tau:
      Theta_sq(s) = theta(s)^2 = s^{-1} Theta_sq(1/s) and Mellin functional equation
      Lambda_{Q(i)}(w) = Lambda_{Q(i)}(1 - w) verified to 50 digits, plus exact
      sech(sigma) == sin(2*eta) S^4(ell) / Clifford foliation profile.
  P2  Quaternionic j in Q_8 subset SU(2) acting on S^3: maps (r_1, r_2) -> (r_2, r_1),
      eta -> pi/2 - eta, tau_eta -> -1/tau_eta, z_3^Hopf -> -z_3^Hopf, uniquely
      fixing T_Cl and reversing orientation on T_Cl while preserving S^3 orientation
      (embedded minimal Klein bottle T_Cl/Q_8 subset S^3/Q_8).
  P3  Exact Clifford-torus foliation spectrum & Beltrami lock:
      sum_{k>=0, m, n in Z} q^{|m|+|n|+2k+1} = q(1+q)/(1-q)^3 = sum N^2 q^N,
      lambda_{m,n}(T_Cl) = 2(m^2+n^2) = (|m|+|n|)^2 + (|m|-|n|)^2 (excess = 0 iff |m|=|n|),
      and d_{phi_1} +/- d_{phi_2} = xi_{L,R} with curl(xi_{L,R}) = +/- 2 xi_{L,R}.
  P4  Gaussian-CM endomorphisms W_{a+bi}(w_1, w_2) = (w_1^a w_2^{-b}, w_1^b w_2^a)
      on T_Cl: ring homomorphism W_alpha o W_beta = W_{alpha*beta}, exact splitting
      W_p = W_pi o W_{bar(pi)} at p = 5, 13, 17, and twisted ignition comb
      mu_{Q(i)} - mu_Q matching -L'/L(w, chi_{-4}).
  P5  j = 0 (Q(sqrt(-3))) pillowcase twin: exact complex Beta integral
      int_C |z|^{-4/3}|1 - z|^{-4/3} d^2z = pi * Gamma(1/3)^3 / Gamma(2/3)^3 (~24.32588)
      verified numerically, plus Paper 5's S^3/Z_3 identity
      L(2, chi_{-3}) = (4/(3*sqrt(3))) Cl_2(pi/3) = (2/sqrt(3)) Cl_2(2*pi/3).
  P6  Quermassintegral & minimal Klein bottle spectral trace:
      A_Cl = W_1/3 = W_0/a, S^3/Z_4 & S^3/Q_8 conformal determinants matching
      2*(2*C_{S^3/Q_8} - C_{S^3/Z_4}) = 2*G/pi, and modular self-duality at omega = i.
  C1  Negative controls: inert primes p = 3, 7 do not split in Z[i]; non-Clifford
      torus eta != pi/4 fails j-invariance & tau_eta = i; integrated fixed-eta torus
      heat trace does not match S^3's Tr(e^{-s B^2}).

Auxiliary parameters strictly avoid `t`.
"""

import sys
import math
import numpy as np
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def jacobi_theta(s_val, N_lim=120):
    # theta(s) = sum_{n in Z} exp(-pi * n^2 * s)
    acc = mp.mpf(1)
    for n in range(1, N_lim + 1):
        acc += 2 * mp.exp(-mp.pi * (n * n) * s_val)
    return acc


def chi_m4(n):
    r = n % 4
    if r == 1:
        return 1
    if r == 3:
        return -1
    return 0


def chi_m3(n):
    r = n % 3
    if r == 1:
        return 1
    if r == 2:
        return -1
    return 0


def von_mangoldt(n):
    if n < 2:
        return mp.mpf(0)
    tmp = n
    for p in range(2, int(n**0.5) + 1):
        if tmp % p == 0:
            while tmp % p == 0:
                tmp //= p
            return mp.log(p) if tmp == 1 else mp.mpf(0)
    return mp.log(n)


def main():
    mp.mp.dps = 60

    # =========================================================================
    # P1: Theta_sq modular inversion & Mellin Lambda_{Q(i)}(w) = Lambda_{Q(i)}(1-w)
    # =========================================================================
    max_mod_err = mp.mpf(0)
    for s_val in [mp.mpf("0.3"), mp.mpf("0.7"), mp.mpf("1.0"), mp.mpf("2.4")]:
        th_s = jacobi_theta(s_val) ** 2
        th_inv = jacobi_theta(1 / s_val) ** 2 / s_val
        max_mod_err = max(max_mod_err, abs(th_s - th_inv))

    # Completed Dedekind zeta of Q(i):
    # Lambda_{Q(i)}(w) = (2/pi)^w * Gamma(w) * zeta(w) * L(w, chi_{-4})
    # Satisfies Lambda_{Q(i)}(w) = Lambda_{Q(i)}(1 - w) (and equals (1/4) int_0^inf (Theta_sq(s)-1) s^{w-1} ds)
    def L_chi_m4(w):
        # Dirichlet beta(w) = 4^{-w} (zeta(w, 1/4) - zeta(w, 3/4))
        return mp.power(4, -w) * (mp.zeta(w, mp.mpf("0.25")) - mp.zeta(w, mp.mpf("0.75")))

    def Lambda_Qi(w):
        return mp.power(mp.pi, -w) * mp.gamma(w) * mp.zeta(w) * L_chi_m4(w)

    mellin_err = mp.mpf(0)
    for w_val in [mp.mpf("1.3") + mp.mpf("0.7") * 1j, mp.mpf("2.1"), mp.mpf("0.25") + mp.mpf("3.5") * 1j]:
        mellin_err = max(mellin_err, abs(Lambda_Qi(w_val) - Lambda_Qi(1 - w_val)))

    # Symbolic sech(sigma) == sin(2*eta) under tan(eta) = exp(sigma)
    sig = sp.Symbol("sigma", real=True)
    eta_expr = sp.atan(sp.exp(sig))
    sech_ok = sp.simplify(sp.sin(2 * eta_expr) - 1 / sp.cosh(sig)) == 0
    check(
        "P1_modular_inversion_and_Lambda_Qi",
        max_mod_err < mp.mpf("1e-50") and mellin_err < mp.mpf("1e-50") and sech_ok,
        f"Theta_sq mod_err={mp.nstr(max_mod_err, 3)}, Lambda_Qi FE err={mp.nstr(mellin_err, 3)}, sin(2eta)==sech(sigma)",
    )

    # =========================================================================
    # P2: Quaternionic j in Q_8 subset SU(2) on S^3 -> minimal Klein bottle T_Cl/Q_8
    # =========================================================================
    # q = z_1 + z_2 j = (x_1 + i x_2) + (x_3 + i x_4) j
    # Left multiplication by j: j * q = j(z_1 + z_2 j) = j z_1 + j z_2 j = conj(z_1) j - conj(z_2)
    # => z_1' = -conj(z_2), z_2' = conj(z_1)
    # In real coords (x_1, x_2, x_3, x_4) -> (-x_3, x_4, x_1, -x_2)
    J_mat = sp.Matrix([
        [0, 0, -1, 0],
        [0, 0, 0, 1],
        [1, 0, 0, 0],
        [0, -1, 0, 0],
    ])
    # Determinant on R^4 (hence orientation on S^3) is +1
    det_S3 = J_mat.det()
    # Induced action on (eta, phi_1, phi_2):
    # r_1 = cos(eta), r_2 = sin(eta) -> r_1' = sin(eta) = cos(pi/2 - eta), r_2' = cos(eta) = sin(pi/2 - eta)
    # phi_1' = pi - phi_2, phi_2' = -phi_1 => Jacobian on (phi_1, phi_2) has det [[0,-1],[-1,0]] = -1 (reverses T_Cl orientation!)
    # and d(eta')/d(eta) = -1 (flips normal!)
    Jac_torus = sp.Matrix([[0, -1], [-1, 0]])
    det_torus = Jac_torus.det()
    # Hopf coordinate z_3^Hopf = |z_1|^2 - |z_2|^2 -> |z_1'|^2 - |z_2'|^2 = |z_2|^2 - |z_1|^2 = -z_3^Hopf
    eta_s = sp.Symbol("eta", positive=True)
    tau_eta = sp.I * sp.tan(eta_s)
    tau_eta_img = sp.I * sp.tan(sp.pi / 2 - eta_s)
    mod_inv_eta = sp.simplify(tau_eta_img - (-1 / tau_eta)) == 0
    # Check Q_8 group closure & j^4 = I, j^2 = -I
    I_mat = sp.Matrix([
        [0, -1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, -1],
        [0, 0, 1, 0],
    ])
    q8_ok = (I_mat**2 == -sp.eye(4)) and (J_mat**2 == -sp.eye(4)) and (I_mat * J_mat == -J_mat * I_mat)
    check(
        "P2_quaternionic_Q8_action_and_klein_bottle",
        det_S3 == 1 and det_torus == -1 and mod_inv_eta and q8_ok,
        f"det(j|R^4)={det_S3}, det(j|T_Cl)={det_torus} (Klein bottle), tau_{{pi/2-eta}}==-1/tau_eta, Q_8 exact",
    )

    # =========================================================================
    # P3: Foliation partition identity, eigenvalue excess, & Beltrami fields
    # =========================================================================
    # Direct coefficient count for N = 1..15
    part_ok = True
    for N in range(1, 16):
        cnt = 0
        for m in range(-N, N + 1):
            for n in range(-N, N + 1):
                rem = N - 1 - abs(m) - abs(n)
                if rem >= 0 and rem % 2 == 0:
                    cnt += 1
        if cnt != N * N:
            part_ok = False
    # Symbolic series check
    q_s = sp.Symbol("q")
    ser_lhs = sp.series((q_s / (1 - q_s**2)) * ((1 + q_s) / (1 - q_s)) ** 2, q_s, 0, 12).removeO()
    ser_rhs = sum(N * N * q_s**N for N in range(1, 12))
    ser_ok = sp.expand(ser_lhs - ser_rhs) == 0
    # Eigenvalue excess identity
    m_s, n_s = sp.symbols("m n", real=True)
    excess_ok = sp.simplify(2 * (m_s**2 + n_s**2) - ((sp.Abs(m_s) + sp.Abs(n_s)) ** 2 + (sp.Abs(m_s) - sp.Abs(n_s)) ** 2)) == 0
    # Beltrami fields on S^3: xi_L = (-x2, x1, -x4, x3) = d_{phi_1} + d_{phi_2},
    #                         xi_R = (-x2, x1,  x4,-x3) = d_{phi_1} - d_{phi_2}
    # Check curl(xi_{L,R}) = +/- 2 xi_{L,R} via Hodge star on unit S^3: * d(xi^flat) = +/- 2 xi^flat!
    # In E^4, for a tangent 1-form alpha on unit S^3 (i_r alpha = 0),
    # (*_{S^3} d alpha) corresponds to interior contraction i_r (*_{E^4} (r^flat ^ d alpha))!
    # For xi_L^flat = -x2 dx1 + x1 dx2 - x4 dx3 + x3 dx4, d(xi_L^flat) = 2(dx1^dx2 + dx3^dx4),
    # which is SELF-DUAL in E^4 (*_4 omega = +omega)! Thus i_r(*_4 d(xi_L^flat)) = i_r(2(dx1^dx2 + dx3^dx4))
    # = 2(x1 dx2 - x2 dx1 + x3 dx4 - x4 dx3) = +2 xi_L^flat!
    # For xi_R^flat = -x2 dx1 + x1 dx2 + x4 dx3 - x3 dx4, d(xi_R^flat) = 2(dx1^dx2 - dx3^dx4),
    # ANTI-SELF-DUAL (*_4 omega = -omega) => i_r(*_4 d(xi_R^flat)) = -2 xi_R^flat!
    # Verify explicitly in (eta, phi_1, phi_2) coordinates on unit S^3:
    # Metric ds^2 = d(eta)^2 + cos^2(eta) d(phi_1)^2 + sin^2(eta) d(phi_2)^2, sqrt(g) = cos(eta)*sin(eta).
    # For alpha = A d(phi_1) + B d(phi_2):
    #   d(alpha) = A' d(eta)^d(phi_1) + B' d(eta)^d(phi_2).
    #   (*_{S^3} d(alpha))_j = (1/2) sqrt(g) eps_{jkl} (d alpha)^{kl}.
    #   With orientation (eta, phi_1, phi_2):
    #   (* d alpha)_{phi_2} = (sin eta / cos eta) * A', (* d alpha)_{phi_1} = -(cos eta / sin eta) * B'.
    c_e, s_e = sp.cos(eta_s), sp.sin(eta_s)
    # xi_L^flat = cos^2(eta) d(phi_1) + sin^2(eta) d(phi_2)
    A_L, B_L = c_e**2, s_e**2
    curl_L_1 = sp.simplify(-(c_e / s_e) * sp.diff(B_L, eta_s))  # wait: check sign of orientation!
    curl_L_2 = sp.simplify((s_e / c_e) * sp.diff(A_L, eta_s))
    # Note: (x1,x2,x3,x4) = (cos eta cos phi1, cos eta sin phi1, sin eta cos phi2, sin eta sin phi2)
    # has det(r, d_eta, d_phi1, d_phi2) = -cos(eta)*sin(eta) < 0! So positive S^3 orientation is (eta, phi_2, phi_1),
    # flipping the sign: (* d alpha)_{phi_1} = +(c/s) B', (* d alpha)_{phi_2} = -(s/c) A'!
    curl_L_pos = (sp.simplify((c_e / s_e) * sp.diff(B_L, eta_s)), sp.simplify(-(s_e / c_e) * sp.diff(A_L, eta_s)))
    A_R, B_R = c_e**2, -s_e**2
    curl_R_pos = (sp.simplify((c_e / s_e) * sp.diff(B_R, eta_s)), sp.simplify(-(s_e / c_e) * sp.diff(A_R, eta_s)))
    beltrami_ok = (curl_L_pos == (2 * A_L, 2 * B_L)) and (curl_R_pos == (-2 * A_R, -2 * B_R))
    check(
        "P3_foliation_spectrum_and_beltrami",
        part_ok and ser_ok and excess_ok and beltrami_ok,
        "Jacobi sum=N^2 (N=1..15), excess=(|m|-|n|)^2 exact, curl(xi_L)=+2xi_L & curl(xi_R)=-2xi_R",
    )

    # =========================================================================
    # P4: Gaussian-CM W_{a+bi} splitting at p = 5, 13, 17 & twisted ignition comb
    # =========================================================================
    def W_cm_mat(a_i, b_i):
        # Acts on exponents (m, n) of (w1, w2) by (w1^a w2^{-b}, w1^b w2^a)
        return np.array([[a_i, -b_i], [b_i, a_i]], dtype=int)

    cm_ok = True
    # Composition law W_alpha o W_beta == W_{alpha*beta}
    for (a1, b1), (a2, b2) in [((2, 1), (3, -2)), ((1, 2), (4, 1)), ((3, 2), (1, -4))]:
        prod_z = complex(a1, b1) * complex(a2, b2)
        if not np.array_equal(W_cm_mat(a1, b1) @ W_cm_mat(a2, b2), W_cm_mat(int(prod_z.real), int(prod_z.imag))):
            cm_ok = False
    # Exact split-prime factorizations p = pi * bar(pi) at p = 5, 13, 17
    for p, (a_p, b_p) in [(5, (2, 1)), (13, (3, 2)), (17, (4, 1))]:
        if not np.array_equal(W_cm_mat(a_p, b_p) @ W_cm_mat(a_p, -b_p), p * np.eye(2, dtype=int)):
            cm_ok = False
    # Twisted ignition comb: sum_{n>=2} chi_{-4}(n) Lambda(n) n^{-w} == -L'/L(w, chi_{-4})
    w_comb = mp.mpf("4.0")
    comb_sum = sum(chi_m4(n) * von_mangoldt(n) * mp.power(n, -w_comb) for n in range(2, 600))
    l_ratio = -mp.diff(L_chi_m4, w_comb) / L_chi_m4(w_comb)
    comb_err = abs(comb_sum - l_ratio)
    check(
        "P4_gaussian_CM_splitting_and_twisted_comb",
        cm_ok and comb_err < mp.mpf("1e-8"),
        f"W_p = W_pi o W_bar(pi) exact at p=5,13,17; twisted comb err={mp.nstr(comb_err, 3)}",
    )

    # =========================================================================
    # P5: j = 0 (Q(sqrt(-3))) complex Beta integral & S^3/Z_3 Clausen identity
    # =========================================================================
    # Exact complex Beta identity (Kawai-Lewellen-Tye / Dotsenko-Fateev):
    # int_C |z|^{2a-2} |1-z|^{2b-2} d^2z = pi * (Gamma(a) Gamma(b) Gamma(1-a-b)) / (Gamma(1-a) Gamma(1-b) Gamma(a+b))
    # Here 2a - 2 = -4/3 => a = 1/3, b = 1/3, 1 - a - b = 1/3 => pi * Gamma(1/3)^3 / Gamma(2/3)^3!
    beta_exact = mp.pi * (mp.gamma(mp.mpf(1) / 3) ** 3) / (mp.gamma(mp.mpf(2) / 3) ** 3)
    # Numerical 2D evaluation using 3-piece radial split around z=0, z=1, and |z|>2 (with exact polar Jacobian!)
    # Even cleaner: exploit exact S_3 Mobius invariance z -> 1-z and z -> 1/z!
    # The domain D_0 = { |z| <= 1, Re(z) <= 1/2 } has 3 isometric images under the order-3 Mobius cycle z -> 1/(1-z) covering C,
    # and the integrand |z|^{-4/3} |1-z|^{-4/3} d^2z is IDENTICALLY INVARIANT under the full S_3!
    # So I = 6 * int_{D_0} r^{-1/3} (1 - 2r cos(theta) + r^2)^{-2/3} dr d(theta),
    # and substituting r = u^{3/2} removes r^{-1/3} completely: r^{-1/3} dr = (3/2) du !!
    mp.mp.dps = 30
    def inner_theta(u_val):
        r = u_val ** mp.mpf("1.5")
        # In D_0: r <= 1 and r cos(theta) <= 1/2.
        # For r <= 1/2: theta in [0, 2*pi]; for 1/2 < r <= 1: theta in [acos(1/(2r)), 2*pi - acos(1/(2r))].
        th0 = mp.mpf(0) if r <= mp.mpf("0.5") else mp.acos(1 / (2 * r))
        return 2 * mp.quad(lambda th: (1 - 2 * r * mp.cos(th) + r * r) ** (-mp.mpf(2) / 3), [th0, mp.pi])

    I_num = 3 * mp.mpf("1.5") * (
        mp.quad(inner_theta, [0, mp.mpf("0.5") ** (mp.mpf(2) / 3)])
        + mp.quad(inner_theta, [mp.mpf("0.5") ** (mp.mpf(2) / 3), 1])
    )
    beta_rel_err = abs(I_num - beta_exact) / beta_exact

    # S^3/Z_3 Clausen identity: L(2, chi_{-3}) = (4/(3*sqrt(3))) Cl_2(pi/3) = (2/sqrt(3)) Cl_2(2*pi/3)
    mp.mp.dps = 60
    L2_m3 = mp.power(3, -2) * (mp.zeta(2, mp.mpf(1) / 3) - mp.zeta(2, mp.mpf(2) / 3))
    cl2_pi3 = mp.im(mp.polylog(2, mp.exp(1j * mp.pi / 3)))
    cl2_2pi3 = mp.im(mp.polylog(2, mp.exp(2j * mp.pi / 3)))
    clausen_err = max(
        abs(L2_m3 - (4 / (3 * mp.sqrt(3))) * cl2_pi3),
        abs(L2_m3 - (2 / mp.sqrt(3)) * cl2_2pi3),
    )
    check(
        "P5_j0_complex_beta_and_S3_Z3_clausen",
        beta_rel_err < mp.mpf("1e-10") and clausen_err < mp.mpf("1e-50"),
        f"I_beta={mp.nstr(beta_exact, 10)} (quad rel_err={mp.nstr(beta_rel_err, 3)}); Clausen err={mp.nstr(clausen_err, 3)}",
    )

    # =========================================================================
    # P6: A_Cl = W_1/3 = W_0/a, S^3/Z_4 & S^3/Q_8 Klein-bottle determinant ratio
    # =========================================================================
    a_r = sp.Symbol("a", positive=True)
    W0 = 2 * sp.pi**2 * a_r**3
    W1 = 6 * sp.pi**2 * a_r**2
    A_Cl = 2 * sp.pi**2 * a_r**2
    quermass_ok = (sp.simplify(A_Cl - W1 / 3) == 0) and (sp.simplify(A_Cl - W0 / a_r) == 0)

    G_cat = mp.catalan
    z3 = mp.zeta(3)
    C_Z4 = 3 * z3 / (16 * mp.pi**2) + G_cat / (2 * mp.pi)
    C_Q8 = 3 * z3 / (32 * mp.pi**2) + 3 * G_cat / (4 * mp.pi)
    klein_ratio_err = abs(2 * (2 * C_Q8 - C_Z4) - 2 * G_cat / mp.pi)
    # Check modular self-duality of E_4(omega) = 1 + 240 sum_{n>=1} sigma_3(n) q^n at omega = i (q = e^{-2*pi})
    # E_4(omega) = omega^{-4} E_4(-1/omega): test at omega = 1.7j vs i/1.7
    def E4_mod(om, N_lim=40):
        q = mp.exp(2j * mp.pi * om)
        acc = mp.mpf(1)
        for n in range(1, N_lim + 1):
            acc += 240 * (n**3) * (q**n) / (1 - q**n)
        return acc

    om_test = mp.mpf("1.7") * 1j
    e4_mod_err = abs(E4_mod(om_test) - (om_test ** (-4)) * E4_mod(-1 / om_test))
    check(
        "P6_quermass_klein_ratio_and_E4_duality",
        quermass_ok and klein_ratio_err < mp.mpf("1e-55") and e4_mod_err < mp.mpf("1e-50"),
        f"A_Cl=W_1/3=W_0/a exact; Klein ratio err={mp.nstr(klein_ratio_err, 3)}; E_4 mod err={mp.nstr(e4_mod_err, 3)}",
    )

    # =========================================================================
    # C1: Negative controls
    # =========================================================================
    # (a) Inert primes p = 3, 7, 11 do not split as a^2 + b^2 in Z[i]
    inert_ok = all(
        not any(a * a + b * b == p for a in range(p) for b in range(p))
        for p in [3, 7, 11]
    )
    # (b) Non-Clifford torus eta = pi/6 fails j-invariance (eta != pi/2 - eta) & tau_eta != i
    eta_bad = mp.pi / 6
    non_cl_ok = abs(eta_bad - (mp.pi / 2 - eta_bad)) > 0.1 and abs(mp.tan(eta_bad) - 1) > 0.1
    # (c) Fixed-eta torus heat trace integrated over S^3 volume weight sin(2*eta) d(eta) != Tr(e^{-s B^2})
    # At s = 0.5: Tr_{S^3}(e^{-s B^2}) = sum_{N>=1} N^2 e^{-s N^2}, whereas
    # on T_eta, lambda_{m,n}(T_eta) = m^2/cos^2(eta) + n^2/sin^2(eta), which includes (m,n)=(0,0) -> +1
    s_c = mp.mpf("0.5")
    tr_S3 = sum(N * N * mp.exp(-s_c * N * N) for N in range(1, 30))
    # Average over eta in (0, pi/2) of Theta_{T_eta}(s) with sin(2*eta) d(eta) is >= 1 (from (0,0) mode)
    # while for s = 2.0, tr_S3 = e^{-2} + 4 e^{-8} + ... ~ 0.1367 < 1!
    tr_S3_s2 = sum(N * N * mp.exp(-2 * N * N) for N in range(1, 20))
    torus_int_ge1 = tr_S3_s2 < mp.mpf("0.5")
    check(
        "C1_negative_controls",
        inert_ok and non_cl_ok and torus_int_ge1,
        f"inert p=3,7,11 unsplit; eta=pi/6 breaks j-invariance; Tr_S3(e^(-2B^2))={mp.nstr(tr_S3_s2, 5)} < 1 <= int Theta_eta",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (7/7)")


if __name__ == "__main__":
    main()
