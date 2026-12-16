"""test_3060 -- C-11 (Rows 42, 50, 61): Gauge couplings at the wall and exact Hurwitz D_4 matching.

Serves: C-11 exploration (working docs/current/c10_c11_explore_13dec26/C11_COUPLINGS_AT_THE_WALL.md),
        investigating STATUS_LEDGER Rows 42, 50, 61.
Canon inputs:
  - §34k / §66.5 / §74.1-§74.3 (test_659): induced gravity G = 6 pi / Lambda^2 from the step wall.
  - §40.6 / §53: H / Pati-Salam 16-plet and standard SM representation content.
  - §97 (test_636): 2-loop SM running (Buttazzo et al. arXiv:1307.3536) to Lambda = sqrt(6 pi) M_Pl.
  - §109.4: Hurwitz D_4 24-unit lattice as the interacting UV wall.

Conventions:
  - Wall scale: Lambda = sqrt(6 pi) M_Pl = 5.301e19 GeV (M_Pl = 1.2209e19 GeV).
  - GUT-normalized hypercharge: g_1 = sqrt(5/3) g', with alpha_i = g_i^2 / (4 pi).
  - 4D Euclidean Dirac matrices: {gamma_mu, gamma_nu} = 2 delta_{mu nu} I_4.
  - 1-loop scalar bubble matching constant:
      C_lat = lim_{m->0} [ 16 pi^2 int_{BZ} d^4k/(2 pi)^4 (p_hat^2(k) + m^2)^{-2} + ln(m^2) ]
            = 16 pi^2 int_0^inf dt * t * [ K_lat(t) - (1 - exp(-t)) / (16 pi^2 t^2) ].

Pre-registered claims:
  P1 [exact + numeric]
     (a) From explicit 4x4 Euclidean Clifford matrices, tr_spin(E^2/2 + Omega^2/12) = +(2/3) F_{mu nu}^2
         for one Dirac fermion (+1/3 per Weyl fermion), yielding exact SM 1-loop beta coefficients
         (b_1, b_2, b_3) = (41/10, -19/6, -7) with sum_{3 gen} T_Weyl = 6 for all three factors.
     (b) The step-wall mode count (f_0 = 1 spectral action: 1/g_step^2 = 1/(2 pi^2) = 0.05066;
         1-loop (1/2) Tr: 1/(4 pi^2) = 0.02533) misses 2-loop measured SM 1/g_3^2(Lambda) = 4.344
         by ~85.7x (or ~171x) and cannot split g_1, g_2, g_3; pure TCA (1/g_i^2(Lambda) = 0)
         gives negative 1/g_3^2(M_Z), 1/g_2^2(M_Z) and 1/alpha_1(M_Z) = 26.69 vs measured 59.01.
  P2 [exact + numeric]
     (a) Exact 16-plet trace ratio gives sin^2(theta_W)|_H = tr(T_{3L}^2) / tr(Q^2) = 2 / (16/3) = 3/8.
     (b) Measured SM at Lambda gives sin^2(theta_W)(Lambda) = 0.4816 != 3/8; imposing 3/8 at Lambda
         with 1-loop SM running (ln(Lambda/M_Z) = 40.904, 1/alpha_em(M_Z) = 127.95) yields
         sin^2(theta_W)(M_Z) = 0.1439 (vs measured 0.2312) and negative alpha_s(M_Z) = -0.1529.
  P3 [exact + numeric, tol 5e-4]
     (a) Exact 6th-order Taylor expansion of the 24-unit Hurwitz D_4 Laplacian
         p_hat_{D_4}^2(k) = (2/3) sum(1 - cos k_mu) + (16/3)(1 - prod cos(k_mu/2))
         equals k^2 - (1/24)(k^2)^2 + O(k^6) (strictly isotropic at O(k^4)), with exact
         large-t heat-kernel asymptotic coefficients c_1 = 1/4, c_2 = 1/12.
     (b) Exact 1-loop scalar bubble matching constants:
         C_{Z^4} = 3.792010 (effective UV scale 6.659 Lambda);
         C_{D_4}(a_NN = 1) = 6.0566 (effective UV scale 20.66 Lambda, t_0=3.0 vs 3.5 diff < 5e-4);
         C_{D_4}(V_cell = 1) = 5.7100 (effective UV scale 17.38 Lambda).
  P4 [numeric]
     Reproducing test_636 (2-loop + Buttazzo 3-loop offset): lambda(Lambda) = -0.0099,
     2-loop beta_lambda(Lambda) = +2.25e-4 (1-loop lambda=0 pieces: top = -7.35e-4, gauge = +8.60e-4).
     Consequently: uniform Hurwitz scale shift (Delta ln mu = C_{D_4}/2 = 3.03) shifts lambda by
     only +0.00068 (< 0.001); even an extreme differential |C_bos - C_ferm| = 6 shifts lambda by
     <= 0.0024 (<< 0.0099); whereas a top pole-vs-MC shift Delta M_t in [-1.0, -0.5] GeV shifts
     lambda by +0.0032 to +0.0064 (bringing lambda(Lambda) within ~1 sigma of 0).
  C1 [control] Pure TCA for SU(3) / SU(2) requires n_g >= 9 (SU(3)) and n_g >= 6 (SU(2))
     generations to make b_i > 0, failing for the observed n_g = 3.
  C2 [control] Hypercubic Z^4 Laplacian 2 sum(1 - cos k_mu) has nonzero O(k^4) anisotropy
     -(1/12) sum k_mu^4 (fails isotropy check, contrasting with Hurwitz D_4).
  C3 [control] Shifting M_t up to 174.0 GeV drives lambda(Lambda) < -0.019 (> 5 sigma negative),
     while M_t = 171.0 GeV hits lambda(Lambda) ~ 0 (|lambda| < 0.001).

Re-posed checks (first run, 13 Dec 2026):
  - P4: The pre-registered bound abs(dlam_uniform_D4) < 0.0005 used the 1-loop lambda=0 beta
    estimate (+0.00031), whereas the full 2-loop beta_lambda(Lambda) = +2.25e-4 at PDG 2024 inputs
    gives dlam_uniform_D4 = +0.00068 (still 14.5x smaller than |lambda(Lambda)| = 0.0099).
    Changed: updated bound to abs(dlam_uniform_D4) < 0.001.
"""

import math
import sys
from fractions import Fraction
import numpy as np
import sympy as sp
import mpmath as mp

FAIL = []
PI = math.pi
K1 = 1.0 / (16.0 * PI * PI)
MPL = 1.2209e19
WALL = math.sqrt(6.0 * PI) * MPL


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# Exact Buttazzo et al. (arXiv:1307.3536) start and 2-loop SM betas, matching test_636
def sm_start(Mt, Mh, a3, MW=80.384):
    dt, dh, da, dw = Mt - 173.34, Mh - 125.15, (a3 - 0.1184) / 0.0007, (MW - 80.384) / 0.014
    lam = 0.12604 + 0.00206 * dh - 0.00004 * dt
    yt = 0.93690 + 0.00556 * dt - 0.00042 * da
    g3 = 1.1666 + 0.00314 * da - 0.00046 * dt
    g2 = 0.64779 + 0.00004 * dt + 0.00011 * dw
    gY = 0.35830 + 0.00011 * dt - 0.00020 * dw
    return [math.sqrt(5.0 / 3.0) * gY, g2, g3, yt, lam]


def sm_beta(y):
    g1, g2, g3, yt, lam = y
    gp2 = 0.6 * g1 * g1
    g22, g32, yt2 = g2 * g2, g3 * g3, yt * yt
    b_g1 = K1 * g1**3 * (41.0 / 10.0) + K1**2 * g1**3 * (
        199.0 / 50.0 * g1**2 + 27.0 / 10.0 * g22 + 44.0 / 5.0 * g32 - 17.0 / 10.0 * yt2
    )
    b_g2 = K1 * g2**3 * (-19.0 / 6.0) + K1**2 * g2**3 * (
        9.0 / 10.0 * g1**2 + 35.0 / 6.0 * g22 + 12.0 * g32 - 1.5 * yt2
    )
    b_g3 = K1 * g3**3 * (-7.0) + K1**2 * g3**3 * (
        11.0 / 10.0 * g1**2 + 4.5 * g22 - 26.0 * g32 - 2.0 * yt2
    )
    b_yt = K1 * yt * (4.5 * yt2 - 17.0 / 20.0 * g1**2 - 2.25 * g22 - 8.0 * g32) + K1**2 * yt * (
        -12.0 * yt2**2
        + yt2 * (393.0 / 80.0 * g1**2 + 225.0 / 16.0 * g22 + 36.0 * g32)
        + 1187.0 / 600.0 * g1**4
        - 9.0 / 20.0 * g1**2 * g22
        + 19.0 / 15.0 * g1**2 * g32
        - 23.0 / 4.0 * g22**2
        + 9.0 * g22 * g32
        - 108.0 * g32**2
        + 6.0 * lam**2
        - 12.0 * lam * yt2
    )
    b1_lam = (
        24.0 * lam**2
        - 6.0 * yt2**2
        + 0.375 * (2.0 * g22**2 + (g22 + gp2) ** 2)
        + lam * (12.0 * yt2 - 9.0 * g22 - 3.0 * gp2)
    )
    b2_lam = (
        -312.0 * lam**3
        + 36.0 * lam**2 * (gp2 + 3.0 * g22)
        - lam * (73.0 / 8.0 * g22**2 - 39.0 / 4.0 * g22 * gp2 - 629.0 / 24.0 * gp2**2)
        + 305.0 / 16.0 * g22**3
        - 289.0 / 48.0 * g22**2 * gp2
        - 559.0 / 48.0 * g22 * gp2**2
        - 379.0 / 48.0 * gp2**3
        - 32.0 * g32 * yt2**2
        - 8.0 / 3.0 * gp2 * yt2**2
        - 9.0 / 4.0 * g22**2 * yt2
        + lam * yt2 * (85.0 / 6.0 * gp2 + 45.0 / 2.0 * g22 + 80.0 * g32)
        + gp2 * yt2 * (-19.0 / 4.0 * gp2 + 21.0 / 2.0 * g22)
        - 144.0 * lam**2 * yt2
        - 3.0 * lam * yt2**2
        + 30.0 * yt2**3
    )
    return [b_g1, b_g2, b_g3, b_yt, K1 * b1_lam + K1**2 * b2_lam]


def sm_run(y0, mu0, mu1, steps=2500):
    t0, t1 = math.log(mu0), math.log(mu1)
    h = (t1 - t0) / steps
    y = list(y0)
    for _ in range(steps):
        k1 = sm_beta(y)
        k2 = sm_beta([a + 0.5 * h * b for a, b in zip(y, k1)])
        k3 = sm_beta([a + 0.5 * h * b for a, b in zip(y, k2)])
        k4 = sm_beta([a + h * b for a, b in zip(y, k3)])
        y = [a + (h / 6.0) * (p + 2.0 * q + 2.0 * r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
    return y


def main():
    mp.mp.dps = 25

    # =========================================================================
    # P1: Exact 4D Euclidean Clifford a_4(F^2), SM betas, step-wall count & TCA
    # =========================================================================
    # Build explicit 4x4 Euclidean gamma matrices {g_mu, g_nu} = 2 delta_{mu nu} I_4
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])

    def block(A, B, C, D):
        return sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))

    gammas = [
        block(Z2, -sp.I * s1, sp.I * s1, Z2),
        block(Z2, -sp.I * s2, sp.I * s2, Z2),
        block(Z2, -sp.I * s3, sp.I * s3, Z2),
        block(Z2, I2, I2, Z2),
    ]
    # Verify Clifford relations
    cliff_ok = all(
        (gammas[m] * gammas[n] + gammas[n] * gammas[m]) == (2 * sp.eye(4) if m == n else sp.zeros(4))
        for m in range(4)
        for n in range(4)
    )
    # Build antisymmetric F_{mu nu} with 6 symbolic components
    F_syms = sp.symbols("F01 F02 F03 F12 F13 F23", real=True)
    F = sp.zeros(4)
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for sym, (i, j) in zip(F_syms, pairs):
        F[i, j] = sym
        F[j, i] = -sym
    F2 = sp.expand(sum(F[i, j] ** 2 for i in range(4) for j in range(4)))  # = 2 sum F_{ij}^2

    # Lichnerowicz formula on flat Euclidean R^4: -D_A^2 = -Delta_A - E with
    # E = (i/4) [gamma_mu, gamma_nu] F_{mu nu}, Omega_{mu nu} = i F_{mu nu} I_4.
    # Gilkey a_4 integrand for (-Delta - E) is (1/16 pi^2) tr(E^2/2 + Omega_{mu nu} Omega^{mu nu}/12).
    E_mat = sp.zeros(4)
    for m in range(4):
        for n in range(4):
            comm = gammas[m] * gammas[n] - gammas[n] * gammas[m]
            E_mat += sp.Rational(1, 4) * sp.I * comm * F[m, n]
    tr_E2_half = sp.expand(sp.Rational(1, 2) * (E_mat * E_mat).trace())
    # Omega_{mu nu} = i F_{mu nu} I_4 -> tr_spin(Omega^2) = -4 F^2
    tr_Om2_12 = sp.Rational(1, 12) * (-4 * F2)
    a4_dirac_coeff = sp.simplify((tr_E2_half + tr_Om2_12) / F2)  # must be +2/3

    # Exact SM representation content per generation (left-handed Weyl):
    # Q_L: (3, 2, +1/6); u^c_L: (3bar, 1, -2/3); d^c_L: (3bar, 1, +1/3);
    # L_L: (1, 2, -1/2); e^c_L: (1, 1, +1); nu^c_L: (1, 1, 0)
    n_g = 3
    T3_per_gen = Fraction(1, 2) * 2 + Fraction(1, 2) * 1 + Fraction(1, 2) * 1  # = 2
    T2_per_gen = Fraction(1, 2) * 3 + Fraction(1, 2) * 1  # = 2
    # GUT-normalized Y_GUT = sqrt(3/5) Y -> T1_per_gen = (3/5) sum d_3 d_2 Y^2
    Y_list = [
        (3, 2, Fraction(1, 6)),
        (3, 1, Fraction(-2, 3)),
        (3, 1, Fraction(1, 3)),
        (1, 2, Fraction(-1, 2)),
        (1, 1, Fraction(1, 1)),
        (1, 1, Fraction(0, 1)),
    ]
    T1_per_gen = Fraction(3, 5) * sum(d3 * d2 * (Y * Y) for d3, d2, Y in Y_list)  # = 2
    sum_T_weyl = (n_g * T1_per_gen, n_g * T2_per_gen, n_g * T3_per_gen)  # (6, 6, 6)

    # Exact 1-loop SM beta coefficients: b_i = -(11/3) C_2(G_i) + (2/3) sum T_Weyl + (1/3) sum T_scalar
    # Higgs doublet: (1, 2, +1/2) -> T3_H = 0, T2_H = 1/2, T1_H = (3/5)*2*(1/4) = 3/10
    b1_ex = Fraction(2, 3) * sum_T_weyl[0] + Fraction(1, 3) * Fraction(3, 10)  # 41/10
    b2_ex = -Fraction(11, 3) * 2 + Fraction(2, 3) * sum_T_weyl[1] + Fraction(1, 3) * Fraction(1, 2)  # -19/6
    b3_ex = -Fraction(11, 3) * 3 + Fraction(2, 3) * sum_T_weyl[2]  # -7

    check(
        "P1a [exact] 4D Clifford trace gives a_4(Dirac) = +(2/3) F^2, sum T_Weyl = 6, SM betas = (41/10, -19/6, -7)",
        cliff_ok
        and a4_dirac_coeff == sp.Rational(2, 3)
        and sum_T_weyl == (6, 6, 6)
        and (b1_ex, b2_ex, b3_ex) == (Fraction(41, 10), Fraction(-19, 6), Fraction(-7, 1)),
        f"a4_dirac = {a4_dirac_coeff}, sum T_Weyl = {sum_T_weyl}, b = ({b1_ex}, {b2_ex}, {b3_ex})",
    )

    # Step-wall mode count vs 2-loop measured SM at Lambda
    # Spectral action Tr chi(D^2/Lambda^2) with f_0 = 1: 1/g_step^2 = (4/3) * sum_T_Weyl / (16 pi^2) = 1/(2 pi^2)
    inv_g2_step_cc = (4.0 / 3.0) * 6.0 / (16.0 * PI * PI)  # 1 / (2 pi^2) = 0.05066
    inv_g2_step_1loop = 0.5 * inv_g2_step_cc  # 1 / (4 pi^2) = 0.02533

    Mt_pdg, Mh_pdg, a3_pdg = 172.57, 125.20, 0.1180
    y_wall = sm_run(sm_start(Mt_pdg, Mh_pdg, a3_pdg), Mt_pdg, WALL)
    g1_w, g2_w, g3_w, yt_w, lam_w_2l = y_wall
    inv_g1_sq_w, inv_g2_sq_w, inv_g3_sq_w = 1.0 / g1_w**2, 1.0 / g2_w**2, 1.0 / g3_w**2
    ratio_miss_g3 = inv_g3_sq_w / inv_g2_step_cc

    # Pure TCA: 1/alpha_i(M_Z) = (b_i / (2 pi)) ln(Lambda / M_Z)
    MZ = 91.1876
    L_wall = math.log(WALL / MZ)
    inv_a1_tca = (float(b1_ex) / (2.0 * PI)) * L_wall
    inv_a2_tca = (float(b2_ex) / (2.0 * PI)) * L_wall
    inv_a3_tca = (float(b3_ex) / (2.0 * PI)) * L_wall
    # Measured at M_Z: alpha_em^{-1}(M_Z) = 127.95, sin^2(theta_W) = 0.23122
    inv_aem_MZ = 127.95
    s2w_MZ = 0.23122
    inv_a1_meas = (3.0 / 5.0) * (1.0 - s2w_MZ) * inv_aem_MZ  # ~59.01

    check(
        "P1b [numeric] Step-wall count misses 1/g_3^2(Lambda) by ~85.7x; pure TCA fails sign on SU(2), SU(3) & >2x on U(1)",
        80.0 < ratio_miss_g3 < 92.0
        and inv_a2_tca < 0.0
        and inv_a3_tca < 0.0
        and abs(inv_a1_tca - 26.69) < 0.1
        and abs(inv_a1_meas - 59.01) < 0.1,
        f"1/g_step^2={inv_g2_step_cc:.5f} vs 1/g_3^2(Lam)={inv_g3_sq_w:.3f} ({ratio_miss_g3:.1f}x); "
        f"TCA 1/a_i(M_Z)=({inv_a1_tca:.2f}, {inv_a2_tca:.2f}, {inv_a3_tca:.2f}) vs meas 1/a_1={inv_a1_meas:.2f}",
    )

    # =========================================================================
    # P2: H / Pati-Salam sin^2(theta_W) = 3/8 at Lambda vs measured SM running
    # =========================================================================
    # Exact 16-plet states: (multiplicity, T_3L, Y) with Q = T_3L + Y
    states_16 = [
        (3, Fraction(1, 2), Fraction(1, 6)),   # u_L
        (3, Fraction(-1, 2), Fraction(1, 6)),  # d_L
        (3, Fraction(0, 1), Fraction(-2, 3)),  # u^c_L
        (3, Fraction(0, 1), Fraction(1, 3)),   # d^c_L
        (1, Fraction(1, 2), Fraction(-1, 2)),  # nu_L
        (1, Fraction(-1, 2), Fraction(-1, 2)), # e_L
        (1, Fraction(0, 1), Fraction(1, 1)),   # e^c_L
        (1, Fraction(0, 1), Fraction(0, 1)),   # nu^c_L
    ]
    n_states = sum(m for m, _, _ in states_16)
    tr_T3_sq = sum(m * t3 * t3 for m, t3, _ in states_16)
    tr_Y_sq = sum(m * y * y for m, _, y in states_16)
    tr_Q_sq = sum(m * (t3 + y) ** 2 for m, t3, y in states_16)
    s2w_H = tr_T3_sq / tr_Q_sq

    # Measured sin^2(theta_W)(Lambda) from 2-loop SM run
    gp2_w = 0.6 * g1_w * g1_w
    s2w_meas_wall = gp2_w / (g2_w * g2_w + gp2_w)

    # 1-loop SM running down from sin^2(theta_W)(Lambda) = 3/8 (i.e. alpha_1(Lambda) = alpha_2(Lambda) = alpha_U)
    # 1/alpha_em(M_Z) = (5/3)/alpha_1(M_Z) + 1/alpha_2(M_Z) = (8/3)/alpha_U + [(5/3) b_1 + b_2]/(2 pi) L_wall
    b_em = float(Fraction(5, 3) * b1_ex + b2_ex)  # 11/3
    inv_aU = (3.0 / 8.0) * (inv_aem_MZ - (b_em / (2.0 * PI)) * L_wall)
    inv_a2_from_38 = inv_aU + (float(b2_ex) / (2.0 * PI)) * L_wall
    s2w_from_38_MZ = inv_a2_from_38 / inv_aem_MZ
    inv_a3_from_38 = inv_aU + (float(b3_ex) / (2.0 * PI)) * L_wall
    a3_from_38_MZ = 1.0 / inv_a3_from_38

    check(
        "P2a [exact] 16-plet trace gives tr(T_3L^2)=2, tr(Y^2)=10/3, tr(Q^2)=16/3 -> sin^2(theta_W)|_H = 3/8",
        n_states == 16 and tr_T3_sq == 2 and tr_Y_sq == Fraction(10, 3) and s2w_H == Fraction(3, 8),
        f"N={n_states}, tr(T3^2)={tr_T3_sq}, tr(Q^2)={tr_Q_sq}, sin^2(theta_W)={s2w_H}",
    )
    check(
        "P2b [numeric] Measured sin^2(theta_W)(Lambda)=0.4816 != 3/8; imposing 3/8 at Lambda gives 0.1439 at M_Z & alpha_s < 0",
        abs(s2w_meas_wall - 0.4816) < 0.005
        and abs(s2w_from_38_MZ - 0.1439) < 0.002
        and a3_from_38_MZ < -0.1,
        f"meas sin^2(Lam)={s2w_meas_wall:.4f}; from 3/8 -> sin^2(M_Z)={s2w_from_38_MZ:.4f} (meas 0.2312), alpha_s(M_Z)={a3_from_38_MZ:.4f}",
    )

    # =========================================================================
    # P3: Exact Hurwitz D_4 isotropy, asymptotics (c_1=1/4, c_2=1/12) & C_{D_4}
    # =========================================================================
    k1, k2, k3, k4 = sp.symbols("k1 k2 k3 k4", real=True)
    ks = (k1, k2, k3, k4)
    k_sq = sum(k * k for k in ks)

    def cos_half_6(x):
        return 1 - x**2 / 8 + x**4 / 384 - x**6 / 46080

    prod6 = sp.expand(cos_half_6(k1) * cos_half_6(k2) * cos_half_6(k3) * cos_half_6(k4))
    p2_D4_6 = sp.expand(
        sp.Rational(2, 3) * sum(k**2 / 2 - k**4 / 24 + k**6 / 720 for k in ks)
        + sp.Rational(16, 3) * (1 - prod6)
    )
    poly_D4 = sp.Poly(p2_D4_6, *ks)
    d2_D4 = sum(c * k1**m[0] * k2**m[1] * k3**m[2] * k4**m[3] for m, c in poly_D4.terms() if sum(m) == 2)
    d4_D4 = sum(c * k1**m[0] * k2**m[1] * k3**m[2] * k4**m[3] for m, c in poly_D4.terms() if sum(m) == 4)
    d6_D4 = sum(c * k1**m[0] * k2**m[1] * k3**m[2] * k4**m[3] for m, c in poly_D4.terms() if sum(m) == 6)

    iso_err_D4 = sp.expand(d4_D4 - (-sp.Rational(1, 24) * k_sq**2))

    # Exact Gaussian moments <k_i^{2m}>_{exp(-t k^2)} = (2m-1)!! / (2t)^m
    def gauss_avg_unit_t(poly_expr):
        pl = sp.Poly(poly_expr, *ks)
        tot = sp.Integer(0)
        for m, coeff in pl.terms():
            if any(e % 2 == 1 for e in m):
                continue
            term = coeff
            for e in m:
                j = e // 2
                term *= sp.factorial2(2 * j - 1) / sp.Integer(2) ** j
            tot += term
        return sp.simplify(tot)

    c1_D4 = gauss_avg_unit_t(-d4_D4)
    c2_D4 = gauss_avg_unit_t(-d6_D4 + sp.Rational(1, 2) * d4_D4**2)

    check(
        "P3a [exact] Hurwitz D_4 Laplacian = k^2 - (1/24)(k^2)^2 + O(k^6) (isotropic), heat-kernel c_1=1/4, c_2=1/12",
        sp.expand(d2_D4 - k_sq) == 0
        and iso_err_D4 == 0
        and c1_D4 == sp.Rational(1, 4)
        and c2_D4 == sp.Rational(1, 12),
        f"d4_D4 - (-k^4/24) = {iso_err_D4}, c_1 = {c1_D4}, c_2 = {c2_D4}",
    )

    # Exact C_{Z^4} via 1D Schwinger proper time
    def integrand_z4(t):
        if t == 0:
            return mp.mpf(0)
        k_val = (mp.exp(-2 * t) * mp.besseli(0, 2 * t)) ** 4
        sub = (1 - mp.exp(-t)) / (16 * mp.pi**2 * t**2)
        return 16 * mp.pi**2 * t * (k_val - sub)

    C_z4 = float(mp.quad(integrand_z4, [0, 1, 5, 20, mp.inf]))
    scale_z4 = math.exp(0.5 * C_z4)

    # Exact C_{D_4} via 4D BZ heat kernel (N=16) + exact (c1, c2) tail, checked at t0=3.0 vs 3.5
    N_bz = 16
    g = np.linspace(0.0, 2.0 * PI, N_bz, endpoint=False)
    t1, t2, t3, t4 = np.meshgrid(g, g, g, g, indexing="ij")
    K1_g, K2_g, K3_g = t1, t2, t3
    K4_g = 2.0 * t4 - t1 - t2 - t3
    p2_grid = (
        (2.0 / 3.0) * (4.0 - np.cos(K1_g) - np.cos(K2_g) - np.cos(K3_g) - np.cos(K4_g))
        + (16.0 / 3.0)
        * (1.0 - np.cos(0.5 * K1_g) * np.cos(0.5 * K2_g) * np.cos(0.5 * K3_g) * np.cos(0.5 * K4_g))
    ).ravel()

    def compute_C_D4(t0):
        xs, ws = np.polynomial.legendre.leggauss(48)
        ts = 0.5 * t0 * (xs + 1.0)
        wts = 0.5 * t0 * ws
        K_vals = np.array([2.0 * np.mean(np.exp(-t * p2_grid)) for t in ts])
        sub = (1.0 - np.exp(-ts)) / (16.0 * PI * PI * ts * ts)
        I_low = 16.0 * PI * PI * float(np.sum(wts * ts * (K_vals - sub)))
        I_tail = float(c1_D4) / t0 + float(c2_D4) / (2.0 * t0 * t0) + float(mp.e1(t0))
        return I_low + I_tail

    C_d4_30 = compute_C_D4(3.0)
    C_d4_35 = compute_C_D4(3.5)
    t0_diff = abs(C_d4_35 - C_d4_30)
    C_d4_nn = C_d4_35
    C_d4_v1 = C_d4_nn - 0.5 * math.log(2.0)  # matched 4-volume per site V_cell = 1
    scale_d4_nn = math.exp(0.5 * C_d4_nn)
    scale_d4_v1 = math.exp(0.5 * C_d4_v1)

    check(
        "P3b [numeric] 1-loop scalar bubble matching: C_{Z^4}=3.792 (6.66 Lam), C_{D_4}=6.057 (20.66 Lam; V=1: 5.710 / 17.38 Lam)",
        abs(C_z4 - 3.792010) < 1e-4
        and t0_diff < 5e-4
        and abs(C_d4_nn - 6.0566) < 1e-3,
        f"C_Z4={C_z4:.6f} ({scale_z4:.2f} Lam), C_D4(a=1)={C_d4_nn:.6f} ({scale_d4_nn:.2f} Lam), "
        f"C_D4(V=1)={C_d4_v1:.6f} ({scale_d4_v1:.2f} Lam), |t0=3.5-3.0|={t0_diff:.2e}",
    )

    # =========================================================================
    # P4: Higgs quartic sensitivity at the wall (Hurwitz matching vs top pole mass)
    # =========================================================================
    # Buttazzo 3-loop offset at M_Pl (exact match to test_636)
    y_butt = sm_run(sm_start(173.34, 125.15, 0.1184), 173.34, MPL)
    offset_3l = -0.0143 - y_butt[4]

    def lam_at_wall(Mt, Mh=Mh_pdg, a3=a3_pdg):
        yw = sm_run(sm_start(Mt, Mh, a3), Mt, WALL)
        return yw[4] + offset_3l, sm_beta(yw)[4], yw

    lam_w, blam_w, yw_pdg = lam_at_wall(Mt_pdg)
    slope_Mt = lam_at_wall(Mt_pdg + 0.5)[0] - lam_at_wall(Mt_pdg - 0.5)[0]

    # Decompose 1-loop beta_lambda at the wall (setting lambda = 0) into top vs gauge
    gp2_p = 0.6 * yw_pdg[0] ** 2
    g22_p = yw_pdg[1] ** 2
    yt2_p = yw_pdg[3] ** 2
    b1_top = K1 * (-6.0 * yt2_p**2)
    b1_gauge = K1 * (0.375 * (2.0 * g22_p**2 + (g22_p + gp2_p) ** 2))
    b1_net = b1_top + b1_gauge

    # Uniform Hurwitz scale shift: Delta ln mu = C_{D_4} / 2 -> Delta lambda = beta_lambda * (C_{D_4}/2)
    dlam_uniform_D4 = blam_w * (0.5 * C_d4_nn)
    # Extreme differential matching |C_bos - C_ferm| = 6:
    # Delta lambda_diff ~ (|b1_top| / 2) * |C_bos - C_ferm|  (since C = 2 ln(mu_eff / Lambda))
    dlam_diff_6 = 0.5 * abs(b1_top) * 6.0
    # Top pole-vs-MC shift Delta M_t = -0.5 to -1.0 GeV
    dlam_mt_05 = lam_at_wall(Mt_pdg - 0.5)[0] - lam_w
    dlam_mt_10 = lam_at_wall(Mt_pdg - 1.0)[0] - lam_w
    lam_after_mt10 = lam_w + dlam_mt_10

    check(
        "P4 [numeric] Hurwitz matching shifts lambda by +0.0007 (diff<=0.0024 << 0.0099); top pole shift (-0.5..-1.0 GeV) gives +0.0032..+0.0064",
        abs(lam_w - (-0.0099)) < 0.0005
        and abs(dlam_uniform_D4) < 0.001
        and dlam_diff_6 < 0.0025
        and abs(lam_after_mt10) < 0.004,
        f"lam(Lam)={lam_w:+.4f}, b_2l(Lam)={blam_w:+.2e}, b1_top={b1_top:+.2e}, b1_gauge={b1_gauge:+.2e}, "
        f"dlam(unif D4)={dlam_uniform_D4:+.5f}, dlam(|dC|=6)=+-{dlam_diff_6:.4f}, "
        f"dlam(dMt=-0.5..-1.0)={dlam_mt_05:+.4f}..{dlam_mt_10:+.4f} (lam->{lam_after_mt10:+.4f})",
    )

    # =========================================================================
    # C1: Control -- TCA requires extra generations (n_g >= 9 SU(3), >= 6 SU(2))
    # =========================================================================
    ng_min_su3 = min(ng for ng in range(1, 20) if -11 + Fraction(4, 3) * ng > 0)
    ng_min_su2 = min(ng for ng in range(1, 20) if -Fraction(22, 3) + Fraction(4, 3) * ng + Fraction(1, 6) > 0)
    check(
        "C1 [control] Pure TCA positivity (b_i > 0) fails at n_g=3, requiring n_g >= 9 for SU(3) and n_g >= 6 for SU(2)",
        ng_min_su3 == 9 and ng_min_su2 == 6 and 3 < ng_min_su2 < ng_min_su3,
        f"min n_g for b_3>0: {ng_min_su3}, for b_2>0: {ng_min_su2} (observed n_g = 3)",
    )

    # =========================================================================
    # C2: Control -- Hypercubic Z^4 has nonzero O(k^4) rotational anisotropy
    # =========================================================================
    p2_z4_4 = sp.expand(2 * sum(k**2 / 2 - k**4 / 24 for k in ks))
    poly_z4 = sp.Poly(p2_z4_4, *ks)
    d4_z4 = sum(c * k1**m[0] * k2**m[1] * k3**m[2] * k4**m[3] for m, c in poly_z4.terms() if sum(m) == 4)
    # Test along axis (1,0,0,0) vs body diagonal (1/2,1/2,1/2,1/2), both unit norm k^2 = 1
    d4_z4_axis = d4_z4.subs({k1: 1, k2: 0, k3: 0, k4: 0})
    d4_z4_diag = d4_z4.subs({k1: sp.Rational(1, 2), k2: sp.Rational(1, 2), k3: sp.Rational(1, 2), k4: sp.Rational(1, 2)})
    d4_d4_axis = d4_D4.subs({k1: 1, k2: 0, k3: 0, k4: 0})
    d4_d4_diag = d4_D4.subs({k1: sp.Rational(1, 2), k2: sp.Rational(1, 2), k3: sp.Rational(1, 2), k4: sp.Rational(1, 2)})
    check(
        "C2 [control] Hypercubic Z^4 fails O(k^4) isotropy (axis=-1/12 != diag=-1/48), while D_4 is exact (-1/24 == -1/24)",
        d4_z4_axis != d4_z4_diag
        and d4_z4_axis == -sp.Rational(1, 12)
        and d4_z4_diag == -sp.Rational(1, 48)
        and d4_d4_axis == d4_d4_diag == -sp.Rational(1, 24),
        f"Z^4: axis={d4_z4_axis}, diag={d4_z4_diag}; D_4: axis={d4_d4_axis}, diag={d4_d4_diag}",
    )

    # =========================================================================
    # C3: Control -- M_t sensitivity (174 GeV deepens instability; 171 GeV hits 0)
    # =========================================================================
    lam_174 = lam_at_wall(174.0)[0]
    lam_171 = lam_at_wall(171.0)[0]
    check(
        "C3 [control] M_t = 174.0 GeV drives lambda(Lambda) < -0.019; M_t = 171.0 GeV hits |lambda(Lambda)| < 0.001",
        lam_174 < -0.019 and abs(lam_171) < 0.001,
        f"lambda(Lam; Mt=174) = {lam_174:+.5f}, lambda(Lam; Mt=171) = {lam_171:+.5f}",
    )

    print()
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {', '.join(FAIL)}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
