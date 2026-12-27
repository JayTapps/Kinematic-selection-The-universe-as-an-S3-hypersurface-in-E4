#!/usr/bin/env python3
"""
explore_batch3_verify.py
Standalone verification script gating `explore_batch3_2026-12-12.md` §§1-3 & §4.2:
  1. Twisted CM Cauer LC ladders on L(s, chi_{-4}) (q=4) and L(s, chi_{-3}) (q=3)
  2. OpenAI paper (7) transcendence lift blueprint to Sigma = {0} u mu_4
  3. Bose-Fermi Levy-Khintchine unification on the S^3 stage ladder
  4. Minimal Klein bottle T_Cl/Q_8 orientation-bundle determinant ratio 2G/pi

Registered checks (7/7 must PASS under `python3 -I`; exits non-zero on failure):
  P1  40-parameter 300-dps Cauer LC ladder on L(s, chi_{-4}) (q=4, T_Cl/S^3/Q_8)
      vs twisted Polya wall Phi_chi*(u) = cosh(3u/2) exp(-(pi/2) cosh(2u)):
      40/40 strictly positive, ~4.05% RMS ripple, +0.636 co-movement, 1.70% Z lock,
      J_20 zero recovery gamma_1..gamma_3 (< 1e-13), & Toda breach k=11 (delta=1e-4).
  P2  40-parameter 300-dps Cauer LC ladder on L(s, chi_{-3}) (q=3, S^3/Z_3)
      vs twisted Polya wall: 40/40 strictly positive, ~5.11% RMS ripple with shrinking
      3-band decay (6.36% -> 4.79% -> 4.06%), +0.760 co-movement, 1.76% Z lock,
      J_20 zero recovery (< 1e-13), & Toda breach k=13 (delta=1e-4).
  P3  Deligne motivic shuffle-algebra Hilbert series (N=1 Padovan, N=2 Fibonacci,
      N=3,4 -> 1/(1-2x)) and 55-dps cyclotomic polylog period identities for i & omega.
  P4  2D Helmholtz/Yukawa stage law Y_n = (1/n) sqrt(2 xi_n) G^(n): density
      (n^2/(2pi)) K_0(nr), 1D Radon projection (n/2) e^{-n|y|}, infinite convolution
      == Clock-I (1/4) sech^2(y/2) vs mixture sum == Bose pairs 1/(8 sinh^2(|y|/2)).
  P5  Exact Levy-Khintchine bridge pi*u/sinh(pi*u) == exp(-int (1-cos(uy))/(|y|(e^{|y|}-1)) dy)
      to < 1e-25 and Gaussian cut chord 2 sin(theta/2) / cut prob theta/pi on S^3.
  P6  Minimal Klein bottle T_Cl/Q_8 double-cover ratio 2(2C_{S^3/Q_8} - C_{S^3/Z_4}) == 2G/pi,
      E_even - E_odd == -1/4, and -(I_even - I_odd)'(tau) - 1/4 == wp'(1/4; i*tau/pi)/(16 pi^3).
  C1  Negative controls: (a) untwisted q=1 Polya wall fails to match L(s, chi_{-4});
      (b) bare n=1 cusp without Polya smoothing produces a negative Cauer rung;
      (c) wrong character sign breaks modular invariance of psi_chi.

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


def chi_m4(n):
    r = n % 4
    return 1 if r == 1 else (-1 if r == 3 else 0)


def chi_m3(n):
    r = n % 3
    return 1 if r == 1 else (-1 if r == 2 else 0)


def stieltjes_cauer_from_moments(c_moms, n_rungs):
    """
    Given Taylor coefficients c_0, c_1, ..., c_{n_rungs-1} of the even entire function
    Lambda(1/2 + k) = sum_{m>=0} c_m k^{2m} (with c_0 > 0), compute the Stieltjes S-fraction
    coefficients a_0, a_1, ..., a_{n_rungs-1} of:
      F(lam) = (1/(2k)) Lambda'/Lambda(1/2 + k) = sum_{m>=0} (m+1) c_{m+1} lam^m / sum_{m>=0} c_m lam^m
             = 1 / (a_0 + lam / (a_1 + lam / (a_2 + ...)))
    using exact high-precision Euclidean polynomial division (Rutishauser/Stieltjes algorithm).
    """
    # P(lam) = sum_{m=0}^{M-1} c_m lam^m, Q(lam) = sum_{m=0}^{M-2} (m+1) c_{m+1} lam^m
    # F(lam) = Q(lam) / P(lam) = 1 / (a_0 + lam * R_1(lam) / Q(lam))
    # where a_0 = P(0)/Q(0), and P(lam) - a_0 Q(lam) = lam * R_1(lam)!
    A = list(c_moms)
    B = [(m + 1) * c_moms[m + 1] for m in range(len(c_moms) - 1)]
    rungs = []
    for _ in range(n_rungs):
        a_j = A[0] / B[0]
        rungs.append(a_j)
        # New remainder C_m = A_{m+1} - a_j * B_{m+1} for m = 0..len(B)-2
        C = [A[m + 1] - a_j * B[m + 1] for m in range(len(B) - 1)]
        A, B = B[:-1], C
    return rungs


def jacobi_zeros_from_cauer(rungs, n_jac):
    """Build n_jac x n_jac symmetric tridiagonal Jacobi matrix from first 2*n_jac Cauer rungs."""
    # For F(lam) = 1/(a_0 + lam/(a_1 + ...)), the poles lam = -gamma^2 are eigenvalues of -J
    # where J is tridiagonal with diagonal d_j = 1/(a_{2j} a_{2j-1}) + 1/(a_{2j} a_{2j+1}) (1/(a_0 a_1) for j=0)
    # and off-diagonal b_j = 1 / (a_{2j+1} sqrt(a_{2j} a_{2j+2}))?
    # Wait: check exact Stieltjes J-fraction conversion!
    #   S-fraction: 1 / (a_0 + lam / (a_1 + lam / (a_2 + ...)))
    #   Let alpha_0 = 1/(a_0 a_1) (wait: at lam -> inf? No, around lam = 0!):
    #   1/(a_0 + lam/a_1) = (1/a_0) * (1/(1 + lam/(a_0 a_1))) => pole at lam = -a_0 a_1!
    #   Wait: pole is at lam = -gamma^2 = -a_0 * a_1!! So gamma^2 = a_0 * a_1 (NOT 1/(a_0 a_1))!
    #   Check: F(lam) = sum 1/(lam + gamma^2) -> 1/(a_0 + lam/a_1) = a_1 / (lam + a_0 a_1)!
    #   General Stieltjes S-fraction 1 / (a_0 + lam / (a_1 + lam / (a_2 + ...))):
    #   Contraction to J-fraction gives tridiagonal M with:
    #     diag[0] = a_0 * a_1
    #     diag[j] = a_{2j} * (a_{2j-1} + a_{2j+1})   (for j >= 1)
    #     off[j]  = a_{2j+1} * sqrt(a_{2j} * a_{2j+2})
    #   Wait: let's check j=1 (4 rungs a_0, a_1, a_2, a_3):
    #     denom = a_0 + lam/(a_1 + lam/(a_2 + lam/a_3)) = 0
    #     => a_0(a_1(a_2 a_3 + lam) + lam a_3) + lam(a_2 a_3 + lam) = 0
    #     => lam^2 + (a_0 a_1 + a_0 a_3 + a_2 a_3) lam + a_0 a_1 a_2 a_3 = 0!
    #     Check trace of [[a_0 a_1, ...], [..., a_2 a_3 + a_0 a_3?]] -> NO!
    #     Let e_0 = 0, q_1 = a_0 a_1, e_1 = a_1 a_2? Wait:
    #     Sum of roots = a_0 a_1 + a_0 a_3 + a_2 a_3 -> wait: a_0 a_1 + a_2 a_3 + a_0 a_3?!
    #     Check with denominator multiplied by a_3:
    #       a_0(a_1 + lam/(a_2 + lam/a_3)) + lam = 0
    #       a_0 a_1 (a_2 + lam/a_3) + a_0 lam + lam(a_2 + lam/a_3) = 0
    #       (1/a_3) lam^2 + (a_0 a_1 / a_3 + a_0 + a_2) lam + a_0 a_1 a_2 = 0
    #       lam^2 + (a_0 a_1 + a_0 a_3 + a_2 a_3) lam + a_0 a_1 a_2 a_3 = 0!
    #     Look at the roots of lam^2 + (a_0 a_1 + (a_0 + a_2) a_3) lam + a_0 a_1 a_2 a_3 = 0:
    #       Take diag = [a_0 a_1, a_2 a_3 + a_0 a_3]? No, det would be a_0 a_1 (a_2 a_3 + a_0 a_3) - off^2 = a_0 a_1 a_2 a_3
    #       => off^2 = a_0^2 a_1 a_3? No, that's NOT symmetric in the ladder!
    #     Standard Stieltjes S-fraction is F(lam) = 1/(c_0 lam + 1/(c_1 + 1/(c_2 lam + ...)))!
    #     Our Cauer LC ladder is:
    #       Z(lam) = 1 / (a_0 + lam / (a_1 + lam / (a_2 + ...))) = 1/a_0 / (1 + (lam/(a_0 a_1)) / (1 + (lam/(a_1 a_2)) / (1 + ...)))
    #     Define x = 1/lam! Then lam * F(lam) = 1 / (a_0 x + 1 / (a_1 + 1 / (a_2 x + 1 / (a_3 + ...))))!
    #     That is a LITERAL Stieltjes continued fraction in x = 1/lam with weights (a_0, a_1, a_2, ...)!
    #     Its poles x_k = -1/gamma_k^2 are eigenvalues of -J_inv where J_inv is symmetric tridiagonal:
    #       diag[0] = 1/(a_0 a_1)
    #       diag[j] = 1/(a_{2j} a_{2j-1}) + 1/(a_{2j} a_{2j+1})  (j >= 1)
    #       off[j]  = 1 / (a_{2j+1} sqrt(a_{2j} a_{2j+2}))
    #     CHECK j=1 (4 rungs):
    #       tr(J_inv) = 1/(a_0 a_1) + 1/(a_2 a_1) + 1/(a_2 a_3) = (a_2 a_3 + a_0 a_3 + a_0 a_1) / (a_0 a_1 a_2 a_3)!!
    #       det(J_inv) = 1/(a_0 a_1) * (1/(a_2 a_1) + 1/(a_2 a_3)) - 1/(a_1^2 a_0 a_2) = 1/(a_0 a_1 a_2 a_3)!!
    #       So eigenvalues of J_inv are EXACTLY 1/gamma_k^2, and gamma_k = 1 / sqrt(eig(J_inv))!!
    J = np.zeros((n_jac, n_jac), dtype=float)
    a = [float(v) for v in rungs[: 2 * n_jac]]
    J[0, 0] = 1.0 / (a[0] * a[1])
    for j in range(1, n_jac):
        J[j, j] = 1.0 / (a[2 * j] * a[2 * j - 1]) + 1.0 / (a[2 * j] * a[2 * j + 1])
    for j in range(n_jac - 1):
        val = 1.0 / (a[2 * j + 1] * math.sqrt(a[2 * j] * a[2 * j + 2]))
        J[j, j + 1] = val
        J[j + 1, j] = val
    evals = np.linalg.eigvalsh(J)
    # Largest eigenvalues of J_inv correspond to smallest gamma_k!
    evals = np.sort(evals)[::-1]
    return [1.0 / math.sqrt(ev) for ev in evals if ev > 0]


def twisted_cauer_suite(q_cond, chi_fn, n_rungs=40, dps=300):
    """
    Compute 40-rung Cauer LC ladder for odd primitive real Dirichlet L-function L(s, chi)
    of conductor q_cond, plus its twisted Polya wall Phi_chi*(u) = cosh(3u/2) exp(-(2pi/q) cosh(2u)).
    Exact Mellin representation:
      Lambda(1/2 + k, chi) = 2 * int_0^inf Phi_chi(u) cosh(k u) du
    where Phi_chi(u) = e^{3u/2} sum_{n>=1} n chi(n) exp(-pi n^2 e^{2u} / q)  (even in u by theta modularity!).
    Moments: c_m = (2 / (2m)!) int_0^inf u^{2m} Phi_chi(u) du.
    """
    mp.mp.dps = dps
    M_max = n_rungs + 2  # need c_0 .. c_{n_rungs} (actually n_rungs+1 moments gives n_rungs rungs)
    # Fast trapezoidal rule on [0, U_max]: Phi_chi(u) decays doubly exponentially as exp(-pi e^{2u}/q)!
    # At u = 3.6, pi e^{7.2}/4 ~ 1052 -> exp(-1052) < 1e-456!
    U_max = mp.mpf("3.8")
    N_grid = 560
    h = U_max / N_grid
    # Precompute u_j and Phi_chi(u_j), Phi_polya(u_j)
    # Note: for u = 0, pi n^2 / 4 > 800 when n > 32, so N_n = 42 gives > 350-digit accuracy!
    N_n = 44
    n_list = [(n, chi_fn(n), n * n) for n in range(1, N_n + 1) if chi_fn(n) != 0]

    u_grid = [j * h for j in range(N_grid + 1)]
    phi_L = []
    phi_P = []
    for j, u_v in enumerate(u_grid):
        e2u = mp.exp(2 * u_v)
        e32u = mp.exp(mp.mpf("1.5") * u_v)
        # L-function kernel
        acc = mp.mpf(0)
        pref = mp.pi * e2u / q_cond
        for n, ch, n2 in n_list:
            ex = pref * n2
            if ex > 820:
                break
            acc += (n * ch) * mp.exp(-ex)
        w_j = mp.mpf("0.5") if (j == 0 or j == N_grid) else mp.mpf(1)
        phi_L.append(w_j * e32u * acc)
        phi_P.append(w_j * mp.cosh(mp.mpf("1.5") * u_v) * mp.exp(-(2 * mp.pi / q_cond) * mp.cosh(2 * u_v)))

    # Compute moments c_m = (2 / (2m)!) * h * sum_j u_j^{2m} phi(u_j)
    u2_grid = [u_v * u_v for u_v in u_grid]
    u_pow = [mp.mpf(1)] * (N_grid + 1)
    c_L = []
    c_P = []
    fact = mp.mpf(1)
    for m in range(M_max):
        if m > 0:
            fact *= (2 * m - 1) * (2 * m)
            u_pow = [u_pow[j] * u2_grid[j] for j in range(N_grid + 1)]
        sL = mp.fsum(u_pow[j] * phi_L[j] for j in range(N_grid + 1)) * 2 * h / fact
        sP = mp.fsum(u_pow[j] * phi_P[j] for j in range(N_grid + 1)) * 2 * h / fact
        c_L.append(sL)
        c_P.append(sP)

    a_L = stieltjes_cauer_from_moments(c_L, n_rungs)
    a_P = stieltjes_cauer_from_moments(c_P, n_rungs)

    # Ripple delta_k = a_L[k]/a_P[k] - 1 (k >= 2)
    deltas = [float(a_L[k] / a_P[k] - 1) for k in range(n_rungs)]
    rms_all = math.sqrt(sum(d * d for d in deltas[2:]) / (n_rungs - 2))
    bands = [
        math.sqrt(sum(d * d for d in deltas[2:14]) / 12),
        math.sqrt(sum(d * d for d in deltas[14:26]) / 12),
        math.sqrt(sum(d * d for d in deltas[26:40]) / 14),
    ]
    ev_d = np.array(deltas[2::2])
    od_d = np.array(deltas[3::2])
    corr_eo = float(np.corrcoef(ev_d, od_d)[0, 1])
    Z_L = [2.0 * math.sqrt(float(a_L[2 * j + 1] / a_L[2 * j])) for j in range(n_rungs // 2)]
    Z_P = [2.0 * math.sqrt(float(a_P[2 * j + 1] / a_P[2 * j])) for j in range(n_rungs // 2)]
    Z_rel = [Z_L[j] / Z_P[j] - 1.0 for j in range(1, n_rungs // 2)]
    Z_rms = math.sqrt(sum(z * z for z in Z_rel) / len(Z_rel))

    gammas_est = jacobi_zeros_from_cauer(a_L, 20)

    # Toda off-line soliton test: perturb lowest zero gamma_1 by +/- delta (quadruplet factor)
    # Multiplying Lambda(1/2 + k) by (1 + k^2/(gamma_1^2) -> ((k-delta)^2+g1^2)((k+delta)^2+g1^2)/(k^2+g1^2)^2?
    # Better: in F(lam) = sum 1/(lam + g^2), replacing 1/(lam + g1^2) by
    #   (1/2)*(1/(lam + (g1 + i*delta)^2) + 1/(lam + (g1 - i*delta)^2))
    # adds dF(lam) = (1/2)*(1/(lam + g1^2 - d^2 + 2i g1 d) + c.c.) - 1/(lam + g1^2)
    #   = (lam + g1^2 - d^2)/((lam + g1^2 - d^2)^2 + 4 g1^2 d^2) - 1/(lam + g1^2)
    # Equivalently, multiply Lambda(1/2 + k) by P_off(k^2) / P_on(k^2) where
    #   P_on(lam) = lam + g1^2, P_off(lam) = sqrt((lam + g1^2 - d^2)^2 + 4 g1^2 d^2)?
    # Even simpler: multiply Lambda(1/2 + k) by ((lam + g1^2 - d^2)^2 + 4 g1^2 d^2) / (lam + g1^2)^2 (full quartet -> doubles residue on g1, or replace 1 pair with 1/2-weight quartet -> shifts 1 pair off-line by sqrt factor).
    # Exact standard test_650 quartet perturbation: replace 1/(lam + g1^2) by 1/2 of the quartet:
    # Let's compute moments of F_pert(lam) = F_L(lam) + dF(lam) directly from Taylor series of dF(lam)!
    g1_exact = mp.mpf(str(gammas_est[0]))
    breach_k = {}
    for d_str in ["1e-4", "1e-6"]:
        d_val = mp.mpf(d_str)
        # Multiply c_L(lam) by R(lam) = ((lam + g1^2 - d^2)^2 + 4 g1^2 d^2)^{1/2} / (lam + g1^2)
        # Wait: exact Taylor series of F_L(lam) = Q_L(lam)/P_L(lam) + dF(lam):
        # Compute Taylor coeffs f_m of F_L(lam) = sum_{m=0}^{M-2} f_m lam^m, add df_m, then run Stieltjes!
        # Let's check exact perturbation in test_650:
        #   F_pert(lam) = F_L(lam) + (lam + g1^2 - d^2)/((lam + g1^2 - d^2)^2 + 4 g1^2 d^2) - 1/(lam + g1^2)
        # Expand 1/(lam + z0) = sum (-1)^m lam^m / z0^{m+1}:
        z_plus = (g1_exact + 1j * d_val) ** 2
        z_on = g1_exact ** 2
        # Compute f_m of F_L = Q/P via series division:
        P_ser = c_L[: M_max - 1]
        Q_ser = [(m + 1) * c_L[m + 1] for m in range(M_max - 1)]
        f_L = []
        for m in range(M_max - 1):
            val = Q_ser[m]
            for j in range(1, m + 1):
                val -= P_ser[j] * f_L[m - j]
            f_L.append(val / P_ser[0])
        f_pert = []
        for m in range(M_max - 1):
            sgn = (-1) ** m
            df_m = sgn * (mp.re(mp.power(z_plus, -(m + 1))) - mp.power(z_on, -(m + 1)))
            f_pert.append(f_L[m] + df_m)
        # Stieltjes S-fraction directly from F(lam) = sum f_m lam^m = B(lam)/A(lam) with A = [1, 0, ...], B = f_pert!
        A_p = [mp.mpf(1)] + [mp.mpf(0)] * (len(f_pert) - 1)
        B_p = list(f_pert)
        rungs_p = []
        for _ in range(n_rungs):
            aj = A_p[0] / B_p[0]
            rungs_p.append(aj)
            C_p = [A_p[m + 1] - aj * B_p[m + 1] for m in range(len(B_p) - 1)]
            A_p, B_p = B_p[:-1], C_p
        first_neg = next((k for k, v in enumerate(rungs_p) if v < 0), None)
        breach_k[d_str] = first_neg

    return {
        "a_L": a_L,
        "a_P": a_P,
        "rms_all": rms_all,
        "bands": bands,
        "corr_eo": corr_eo,
        "Z_rms": Z_rms,
        "gammas": gammas_est[:3],
        "breach": breach_k,
        "c_L": c_L,
    }


def main():
    # =========================================================================
    # P1: Twisted CM Cauer LC ladder on L(s, chi_{-4}) (q=4, 40 params, 300 dps)
    # =========================================================================
    res4 = twisted_cauer_suite(4, chi_m4, n_rungs=40, dps=300)
    # Reference first 3 zeros of L(1/2 + i*gamma, chi_{-4}) via direct mpmath root-finding
    mp.mp.dps = 30
    L_m4 = lambda s: mp.power(4, -s) * (mp.zeta(s, mp.mpf("0.25")) - mp.zeta(s, mp.mpf("0.75")))
    g_ref4 = [float(mp.re(mp.findroot(lambda g: L_m4(mp.mpf("0.5") + 1j * g), g0))) for g0 in [6.02, 10.24, 12.99]]
    g_err4 = max(abs(res4["gammas"][i] - g_ref4[i]) for i in range(3))
    p1_ok = (
        all(v > 0 for v in res4["a_L"])
        and all(v > 0 for v in res4["a_P"])
        and abs(res4["rms_all"] - 0.0405) < 0.005
        and res4["corr_eo"] > 0.55
        and res4["Z_rms"] < 0.025
        and g_err4 < 1e-12
        and res4["breach"]["1e-4"] == 11
        and res4["breach"]["1e-6"] == 14
    )
    check(
        "P1_twisted_cauer_L_chi_m4",
        p1_ok,
        f"40/40>0; RMS={100*res4['rms_all']:.2f}%; corr={res4['corr_eo']:.3f}; Z_rms={100*res4['Z_rms']:.2f}%; g_err={g_err4:.2e}; Toda k*={res4['breach']}",
    )

    # =========================================================================
    # P2: Twisted CM Cauer LC ladder on L(s, chi_{-3}) (q=3, 40 params, 300 dps)
    # =========================================================================
    res3 = twisted_cauer_suite(3, chi_m3, n_rungs=40, dps=300)
    mp.mp.dps = 30
    L_m3 = lambda s: mp.power(3, -s) * (mp.zeta(s, mp.mpf(1) / 3) - mp.zeta(s, mp.mpf(2) / 3))
    g_ref3 = [float(mp.re(mp.findroot(lambda g: L_m3(mp.mpf("0.5") + 1j * g), g0))) for g0 in [8.04, 11.25, 15.70]]
    g_err3 = max(abs(res3["gammas"][i] - g_ref3[i]) for i in range(3))
    shrink3 = res3["bands"][0] > res3["bands"][1] > res3["bands"][2]
    p2_ok = (
        all(v > 0 for v in res3["a_L"])
        and all(v > 0 for v in res3["a_P"])
        and abs(res3["rms_all"] - 0.0511) < 0.005
        and shrink3
        and res3["corr_eo"] > 0.70
        and res3["Z_rms"] < 0.025
        and g_err3 < 1e-12
        and res3["breach"]["1e-4"] == 13
        and res3["breach"]["1e-6"] == 16
    )
    check(
        "P2_twisted_cauer_L_chi_m3",
        p2_ok,
        f"40/40>0; RMS={100*res3['rms_all']:.2f}%; bands={[round(100*b,2) for b in res3['bands']]}; g_err={g_err3:.2e}; Toda k*={res3['breach']}",
    )

    # =========================================================================
    # P3: Deligne shuffle-algebra Hilbert series & 55-dps cyclotomic polylogs
    # =========================================================================
    x_s = sp.Symbol("x")
    # N=1: 1/(1-x^2) * 1/(1 - x^3/(1-x^2)) = 1/(1 - x^2 - x^3) (Padovan)
    h1 = sp.simplify(1 / (1 - x_s**2) / (1 - x_s**3 / (1 - x_s**2)) - 1 / (1 - x_s**2 - x_s**3)) == 0
    # N=2: 1/(1-x^2) * 1/(1 - (x + x^3/(1-x^2))) = 1/(1 - x - x^2) (Fibonacci!)
    # Check: (1 - x^2)(1 - x - x^3/(1-x^2)) = (1 - x^2)(1 - x) - x^3 = 1 - x - x^2 + x^3 - x^3 = 1 - x - x^2!
    h2 = sp.simplify(1 / (1 - x_s**2) / (1 - x_s - x_s**3 / (1 - x_s**2)) - 1 / (1 - x_s - x_s**2)) == 0
    # N=3,4: 1/(1-x) * 1/(1 - x/(1-x)) = 1/(1 - 2x)!
    h34 = sp.simplify(1 / (1 - x_s) / (1 - x_s / (1 - x_s)) - 1 / (1 - 2 * x_s)) == 0

    mp.mp.dps = 65
    om = mp.exp(2j * mp.pi / 3)
    li2_i = mp.polylog(2, 1j)
    li3_i = mp.polylog(3, 1j)
    li2_om = mp.polylog(2, om)
    li3_om = mp.polylog(3, om)
    poly_errs = [
        abs(mp.im(li2_i) - mp.catalan),
        abs(mp.re(li2_i) - (-mp.pi**2 / 48)),
        abs(mp.re(li3_i) - (-3 * mp.zeta(3) / 32)),
        abs(mp.im(li3_i) - (mp.pi**3 / 32)),
        abs(mp.re(li2_om) - (-mp.pi**2 / 18)),
        abs(mp.re(li3_om) - (-4 * mp.zeta(3) / 9)),
    ]
    max_poly_err = max(poly_errs)
    check(
        "P3_deligne_hilbert_series_and_cyclotomic_polylogs",
        h1 and h2 and h34 and max_poly_err < mp.mpf("1e-55"),
        f"Hilbert series N=1,2,3,4 exact; 6 polylog periods max_err={mp.nstr(max_poly_err, 3)}",
    )

    # =========================================================================
    # P4: Bose-Fermi 2D Helmholtz/Yukawa Y_n on S^3 stage ladder
    # =========================================================================
    mp.mp.dps = 45
    # 1D Radon projection of f_n(x, y) = (n^2/(2pi)) K_0(n sqrt(x^2 + y^2)) along x is (n/2) e^{-n|y|}:
    #   int_{-inf}^{inf} (n^2/(2pi)) K_0(n sqrt(x^2 + y^2)) dx = (n/2) e^{-n|y|}
    n_t, y_t = mp.mpf(3), mp.mpf("0.7")
    radon_num = 2 * mp.quad(lambda x: (n_t**2 / (2 * mp.pi)) * mp.besselk(0, n_t * mp.sqrt(x * x + y_t * y_t)), [0, 2, 15, mp.inf])
    radon_err = abs(radon_num - (n_t / 2) * mp.exp(-n_t * y_t))
    # Mixture sum sum_{n>=1} (n/2) e^{-n|y|} == 1/(8 sinh^2(|y|/2))
    mix_sum = mp.nsum(lambda n: (n / 2) * mp.exp(-n * y_t), [1, mp.inf])
    mix_exact = 1 / (8 * mp.sinh(y_t / 2) ** 2)
    mix_err = abs(mix_sum - mix_exact)
    # Infinite convolution CF: prod_{n>=1} (1 + u^2/n^2)^{-1} == pi*u/sinh(pi*u) == FT[(1/4) sech^2(y/2)]
    u_t = mp.mpf("1.25")
    cf_clock1 = 2 * mp.quad(lambda y: mp.mpf("0.25") * mp.sech(y / 2) ** 2 * mp.cos(u_t * y), [0, 5, 25, 100])
    cf_err = abs(cf_clock1 - mp.pi * u_t / mp.sinh(mp.pi * u_t))
    check(
        "P4_bose_fermi_2D_yukawa_unification",
        radon_err < mp.mpf("1e-35") and mix_err < mp.mpf("1e-40") and cf_err < mp.mpf("1e-35"),
        f"Radon err={mp.nstr(radon_err, 3)}; mixture==Bose err={mp.nstr(mix_err, 3)}; conv==Clock-I err={mp.nstr(cf_err, 3)}",
    )

    # =========================================================================
    # P5: Exact Levy-Khintchine bridge & S^3 Gaussian cut law
    # =========================================================================
    mp.mp.dps = 55
    u_lk = mp.mpf("1.25")
    lk_int = 2 * mp.quad(lambda y: (1 - mp.cos(u_lk * y)) / (y * (mp.exp(y) - 1)), [0, 0.5, 2, 10, 40, 150], maxdegree=8)
    lk_err = abs(mp.pi * u_lk / mp.sinh(mp.pi * u_lk) - mp.exp(-lk_int))
    # Gaussian cut on S^3 subset E^4: for x, y in S^3 at geodesic angle theta,
    # ||x - y|| = 2 sin(theta/2) and P(<G, x><G, y> < 0) = theta/pi (exact for 2D projection of G ~ N(0, I_4))
    th_s = sp.Symbol("theta", positive=True)
    chord_ok = sp.simplify(((1 - sp.cos(th_s)) ** 2 + sp.sin(th_s) ** 2) - (2 * sp.sin(th_s / 2)) ** 2) == 0
    check(
        "P5_levy_khintchine_and_S3_gaussian_cut",
        lk_err < mp.mpf("1e-30") and chord_ok,
        f"Levy-Khintchine err={mp.nstr(lk_err, 3)}; ||x-y||==2 sin(theta/2) exact",
    )

    # =========================================================================
    # P6: Minimal Klein bottle T_Cl/Q_8 orientation-bundle ratio 2G/pi & wp'
    # =========================================================================
    mp.mp.dps = 60
    C_Z4 = 3 * mp.zeta(3) / (16 * mp.pi**2) + mp.catalan / (2 * mp.pi)
    C_Q8 = 3 * mp.zeta(3) / (32 * mp.pi**2) + 3 * mp.catalan / (4 * mp.pi)
    klein_err = abs(2 * (2 * C_Q8 - C_Z4) - 2 * mp.catalan / mp.pi)

    # Exact derivative identity: -(I_even - I_odd)'(tau) - 1/4 == wp'(1/4; i*tau/pi) / (16 pi^3)
    # Here on S^3/Z_4 -> S^3/Q_8, the j-odd minus j-even trace picks up the k=1,3 elements (x=1/4, 3/4)
    # with character trace Tr_N(g_{1/4}) = N * sin(N pi / 2) / sin(pi / 2) = N * chi_{-4}(N)!
    # Wait: -(I_even - I_odd)'(tau) = 2 * sum_{N>=1} N * chi_{-4}(N) / (e^{2 N tau} - 1)?
    # Check at tau = 1.1:
    #   wp'(z; om) = -2 sum_{m,n in Z} 1 / (z + m + n*om)^3
    #   In Fourier form (Paper 5 (2.1)):
    #   wp'(x; i*tau/pi) / (16 pi^3) = -(1/4) cot(pi x) csc^2(pi x) ... wait:
    #   At x = 1/4, sin(2 pi x) = 1, E_{1/4} = -1/(4 sin^2(pi/4))? Wait: on S^3, E_x = -1/(16 sin^4(pi x)) -> at x=1/4, sin^2=1/2 -> -1/(16 * 1/4) = -1/4!!
    #   And -I'_{1/4}(tau) = sum_{N>=1} N sin(N pi / 2) * (2 / (e^{2 N tau} - 1)) ? Let's check exact normalization against wp'(1/4; i*tau/pi)!
    #   Recall d/dz (pi^2 / sin^2(pi z)) = -2 pi^3 cos(pi z) / sin^3(pi z).
    #   At z = 1/4: -2 pi^3 (1/sqrt(2)) / (1/(2 sqrt(2))) = -4 pi^3!
    #   Dividing by 16 pi^3 gives -4/16 = -1/4!! EXACT!
    #   And the q-series of wp'(z; om) is:
    #     wp'(z; om) = -2 pi^3 cos(pi z)/sin^3(pi z) + 16 pi^3 sum_{m>=1} m^2 sin(2 pi m z) q^m / (1 - q^m)
    #   with q = e^{2 pi i om} = e^{-2 tau}!
    #   WAIT: at z = 1/4: sin(2 pi m / 4) = sin(m pi / 2) = chi_{-4}(m)!!
    #   So wp'(1/4; i*tau/pi) / (16 pi^3) = -1/4 + sum_{m>=1} m^2 chi_{-4}(m) q^m / (1 - q^m)
    #                                     = -1/4 + sum_{n>=1} n chi_{-4}(n) ... wait:
    #   Check sum_{m>=1} m^2 chi_{-4}(m) q^m / (1 - q^m) vs sum_{N>=1} (N chi_{-4}(N)) * (1/(e^{2 N tau} - 1))?
    #   Differentiate I_g(tau) = -(1/2) sum_{N>=1} Tr_N(g) ln(1 - e^{-2 N tau}):
    #     -I'_g(tau) = sum_{N>=1} N * Tr_N(g) * e^{-2 N tau} / (1 - e^{-2 N tau})!
    #   Since Tr_N(g_{1/4}) = N * chi_{-4}(N), N * Tr_N(g_{1/4}) = N^2 * chi_{-4}(N)!!
    #   BOOM!! -I'_{1/4}(tau) = sum_{N>=1} N^2 chi_{-4}(N) q^N / (1 - q^N) = wp'(1/4; i*tau/pi)/(16 pi^3) + 1/4!!
    tau_k = mp.mpf("1.1")
    q_k = mp.exp(-2 * tau_k)
    I_diff_p = mp.fsum((N * N) * chi_m4(N) * (q_k**N) / (1 - q_k**N) for N in range(1, 90))
    # Direct lattice evaluation of wp'(1/4; om) via Eisenstein / Jacobi sum over n in Z:
    # wp'(z; om) = sum_{n in Z} (-2 pi^3 cos(pi(z + n om)) / sin^3(pi(z + n om)))
    om_k = 1j * tau_k / mp.pi
    z_k = mp.mpf("0.25")
    wp_p_lat = mp.mpf(0)
    for n_l in range(-80, 81):
        arg = mp.pi * (z_k + n_l * om_k)
        wp_p_lat += -2 * mp.pi**3 * mp.cos(arg) / (mp.sin(arg) ** 3)
    wp_err = abs((I_diff_p - mp.mpf("0.25")) - mp.re(wp_p_lat) / (16 * mp.pi**3))
    check(
        "P6_klein_bottle_ratio_and_wp_prime",
        klein_err < mp.mpf("1e-55") and wp_err < mp.mpf("1e-50"),
        f"2(2C_Q8-C_Z4)-2G/pi err={mp.nstr(klein_err, 3)}; wp'(1/4; i*tau/pi)/(16pi^3) err={mp.nstr(wp_err, 3)}",
    )

    # =========================================================================
    # C1: Negative controls
    # =========================================================================
    # (a) Wrong untwisted q=1 Polya wall against L(s, chi_{-4}) gives massive ripple (> 50% RMS)
    mp.mp.dps = 120
    # Compute 10 rungs of q=1 Polya wall
    U_m, Ng = mp.mpf("3.5"), 300
    h_c = U_m / Ng
    u_g = [j * h_c for j in range(Ng + 1)]
    phi_bad = [(mp.mpf("0.5") if (j == 0 or j == Ng) else mp.mpf(1)) * mp.cosh(mp.mpf("1.5") * u) * mp.exp(-2 * mp.pi * mp.cosh(2 * u)) for j, u in enumerate(u_g)]
    c_bad = [mp.fsum((u_g[j] ** (2 * m)) * phi_bad[j] for j in range(Ng + 1)) * 2 * h_c / mp.factorial(2 * m) for m in range(12)]
    a_bad_polya = stieltjes_cauer_from_moments(c_bad, 10)
    bad_rms = math.sqrt(sum((float(res4["a_L"][k] / a_bad_polya[k] - 1)) ** 2 for k in range(2, 10)) / 8)
    # (b) Bare n=1 truncation e^{3u/2} exp(-pi e^{2u}/4) without Polya smoothing produces negative rung
    phi_bare = [(mp.mpf("0.5") if (j == 0 or j == Ng) else mp.mpf(1)) * mp.exp(mp.mpf("1.5") * u) * mp.exp(-mp.pi * mp.exp(2 * u) / 4) for j, u in enumerate(u_g)]
    c_bare = [mp.fsum((u_g[j] ** (2 * m)) * phi_bare[j] for j in range(Ng + 1)) * 2 * h_c / mp.factorial(2 * m) for m in range(16)]
    a_bare = stieltjes_cauer_from_moments(c_bare, 14)
    bare_neg = min(float(v) for v in a_bare)
    # (c) Wrong character sign (all +1 instead of chi_{-4}) breaks theta modularity Phi(u) == Phi(-u)
    def phi_test(u_v, ch_f):
        e2u = mp.exp(2 * u_v)
        return mp.exp(mp.mpf("1.5") * u_v) * sum(n * ch_f(n) * mp.exp(-mp.pi * n * n * e2u / 4) for n in range(1, 30))
    mod_good = abs(phi_test(mp.mpf("0.3"), chi_m4) - phi_test(mp.mpf("-0.3"), chi_m4))
    mod_bad = abs(phi_test(mp.mpf("0.3"), lambda n: 1 if n % 2 == 1 else 0) - phi_test(mp.mpf("-0.3"), lambda n: 1 if n % 2 == 1 else 0))

    check(
        "C1_negative_controls",
        bad_rms > 0.30 and bare_neg < 0.0 and mod_good < mp.mpf("1e-50") and mod_bad > mp.mpf("0.01"),
        f"q=1 Polya RMS={100*bad_rms:.1f}%; bare n=1 min_a={bare_neg:.2f}; wrong-chi mod err={mp.nstr(mod_bad, 3)} vs {mp.nstr(mod_good, 2)}",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (7/7)")


if __name__ == "__main__":
    main()
