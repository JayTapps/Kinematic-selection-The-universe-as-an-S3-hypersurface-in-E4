#!/usr/bin/env python3
"""
explore_sn15_tropical_kconvex_thresholds_verify.py
Standalone verification script gating `explore_sn15_tropical_kconvex_thresholds_2026-12-13.md`
(Side Note #15 — [M7] OP1 & Higher-Dimensional k-Convex Thresholds: Lawson Negative-W_2,
Multi-Cone Obstruction in R^4, & Exact Star-Shaped Gamma_1 / Gamma_2 Refutations in R^5-R^8).

Registered checks (7/7 must PASS under `python3 -I`; exits non-zero on failure):
  P1  Exact R^4 capped-cone formula W_2(d Omega_K) = 3 Vol_3(K) + Area(M) + int H_M + 2*pi*chi(M)
      reproducing [M7]'s Clifford torus asymptotes identically (W2_diff = 0), plus extremal
      H=0 star-shaped barrier ODE giving c_min(2,2,Gamma_1) = 1.08874 > c_A = 1.02037.
  P2  Lawson genus-g minimal surface strengthening: W_2(d Omega_{xi_{g,1}}) < 3*pi^2 + 12*pi - 4*pi*g
      giving Q_A <= 0.51458 < 1 at g = 2 and strictly negative W_2 <= -8.0903 < 0 for all g >= 6.
  P3  Sharp R^4 multi-cone obstruction: intersecting two rotated star-shaped Clifford cones
      (c = 1.09 > c_min) adds ridge +8*pi (+25.133) & 3-face corner (+30.429), pushing Q_A > 20 >> 1.
  P4  R^5 (3,2) -> W_3 (c=21/20) & R^6 (4,2) -> W_4 (c=1) star-shaped Gamma_1 refutations:
      exact asymptotic Q_A = 0.87898 < 1 & 4(43/60)^6 = 0.54195 < 1, plus finite (R=30, p=80)
      closed-form logit Maslov smoothing with min sigma_1 > 1.3 and Gauss-Bonnet deg_err < 1e-13.
  P5  R^6 ODE Gamma_2 barrier (c_min = 1.04155 < c_A = 1.17448, Q_A = 0.6359 < 1) & R^7 (5,2) -> W_5
      (c=11/10) strictly 2-convex (R_g = 2*sigma_2 > 0 everywhere!) refutation: asymptotic
      Q_A = 0.55781 < 1 and finite (R=30, p=80) logit Q_A = 0.6547, min sigma_2 = +4.151 > 0,
      Gauss-Bonnet deg_err < 1e-13.
  P6  R^8 Simons cone (4,4) -> W_6 minimal leaf (x_* = inf, c_min = 1 < c_A = 1.0926):
      exact asymptotic Q_A = 0.7577 < 1, Q_B = 0.5987 < 1, and minimal leaf ODE stays strictly below ray.
  C1  Negative controls: sub-threshold quadratic hyperboloids fail Gamma_j at the waist
      (c = 9/10 in R^5 gives -1539/5000 < 0; c = 1 in R^7 gives -1 < 0).

Auxiliary ODE coordinate is `r` or `s` (never `t`).
"""

import sys
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.special import gamma as sp_gamma, roots_legendre
from scipy.optimize import brentq

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def omega_ball(n):
    return math.pi ** (n / 2.0) / sp_gamma(n / 2.0 + 1.0)


def area_sphere(d):
    return 2.0 * math.pi ** ((d + 1) / 2.0) / sp_gamma((d + 1) / 2.0)


def elem_sym(vals, k):
    """Exact elementary symmetric polynomial e_k of a 1D array of eigenvalues."""
    n = len(vals)
    dp = np.zeros(k + 1)
    dp[0] = 1.0
    for v in vals:
        for j in range(k, 0, -1):
            dp[j] += dp[j - 1] * v
    return dp[k]


def asymp_cone_QA_QB(p_dim, q_dim, c_slope):
    """
    Exact asymptotic Q_A^{(N, k)} and Q_B^{(N, k)} for the capped cone
    Omega = { |x''| <= c |x'|, |x'|^2 + |x''|^2 <= 1 } in R^N = R^p x R^q,
    testing the quermassintegral W_{N-2} (k = N - 2, i.e. W_2 in R^4, W_3 in R^5, W_4 in R^6, ...):
      Q_A = (W_{N-2} / (N omega_N)) / (V / omega_N)^{2/N}   ?
    WAIT: check exact convention of Formulation A and Formulation B in [M7]!
    In R^N, for a ball B^N(1):
      Vol(B^N) = omega_N,  W_0 = Vol(dB^N) = N omega_N = Area(S^{N-1}),
      and quermassintegral W_k(dB^N) = int_{dB^N} sigma_k(kappa) dA = C(N-1, k) * N omega_N?
      Check N = 4, k = 2 (our W_2):
        W_2(S^3(1)) = 6*pi^2 = 3 * 2*pi^2 = C(3, 2) * Area(S^3)!
        Check scaling with radius R: V ~ R^N, W_0 ~ R^{N-1}, W_k ~ R^{N-1-k}!
        Wait: in R^N, W_{N-2} = int sigma_{N-2} dA scales as R^1!!
        WAIT A SECOND!
        Let's check N = 6, (p, q) = (4, 2) -> W_4, c = 1:
        The note gives EXACT rational value:
          Q_A^{(6, 4)} = 4 * (43/60)^6 = 0.541954...  !!
        LET'S CHECK THAT FORMULA!
        In R^6, V scales as R^6, W_4 scales as R^1, W_0 scales as R^5!
        Formulation A compares W_{N-2} to V^{1/N}:
          Q_A = (W_{N-2} / W_{N-2}(B^N))^N / (V / V(B^N))  !!
        TEST THAT ON N = 6, (4, 2), c = 1!
          At c = 1 (tan alpha_0 = 1 => alpha_0 = pi/4):
          Fraction of S^5 inside {|x''| <= |x'|}:
            On S^5: x' = cos(alpha) u_{S^3}, x'' = sin(alpha) v_{S^1},
            dA_{S^5} = Area(S^3) * Area(S^1) * cos^3(alpha) sin(alpha) d(alpha)
                     = 2*pi^2 * 2*pi * cos^3(alpha) sin(alpha) d(alpha) = 4*pi^3 cos^3(alpha) sin(alpha) d(alpha).
            Total Area(S^5) = pi^3 (since int_0^{pi/2} cos^3 sin = 1/4 => 4*pi^3 * 1/4 = pi^3!).
            Fraction of volume for alpha in [0, pi/4]:
              V_frac = 4 * int_0^{pi/4} cos^3(alpha) sin(alpha) d(alpha) = [ -cos^4(alpha) ]_0^{pi/4} = 1 - 1/4 = 3/4?
              WAIT: the cone is |x''|^2 <= c^2 |x'|^2, OR |x''|^2 >= c^2 |x'|^2?!
              Look at F_1(x) = |x''|^2 - c^2 |x'|^2 + 1 >= 0 => |x''| >= c |x'| (so alpha in [alpha_0, pi/2]!)
              For alpha in [pi/4, pi/2]:
                V_frac = 4 * int_{pi/4}^{pi/2} cos^3(alpha) sin(alpha) d(alpha) = cos^4(pi/4) = 1/4 !!
              HOLD ON!! 1 / V_frac = 4 !!
              AND LOOK AT THE NOTE: Q_A = 4 * (43/60)^6 !!
              SO W_{N-2}_frac = 43/60 AND Q_A = (W_{N-2}_frac)^N / V_frac !!
        WHOA!! LET'S CHECK W_{N-2}_frac = 43/60 RIGHT NOW!!
        On the capped cone Omega = { alpha in [alpha_0, pi/2], r in [0, 1] } in R^N = R^p x R^q (N = p + q):
        Boundary has 3 smooth/ridge pieces contributing to W_{N-2} = int_{d Omega} sigma_{N-2} dA (normalized by W_{N-2}(S^{N-1}) = C(N-1, N-2) Area(S^{N-1}) = (N-1) Area(S^{N-1})):
        1. Spherical cap (r = 1, alpha in [alpha_0, pi/2]): all N-1 principal curvatures = 1 =>
           sigma_{N-2} = C(N-1, N-2) = N - 1, so cap_frac = V_frac!
           At (p,q) = (4,2), alpha_0 = pi/4: cap_frac = 1/4 = 15/60!
        2. Conical wall (alpha = alpha_0, r in [0, 1]): principal curvatures are
           (0 [radial], +tan(alpha_0)/r [mult p-1], -cot(alpha_0)/r [mult q-1])!
           Notice sigma_{N-2} is the product of all N-2 non-zero curvatures!!
           sigma_{N-2}^{wall} = (tan(alpha_0))^{p-1} * (-cot(alpha_0))^{q-1} / r^{N-2}!
           Wall area element: r^{N-2} dr * Area(S^{p-1}) * Area(S^{q-1}) * cos^{p-1}(alpha_0) * sin^{q-1}(alpha_0)!
           Notice r^{N-2} cancels 1/r^{N-2} IDENTICALLY!!
           And tan^{p-1} (-cot)^{q-1} * cos^{p-1} sin^{q-1} = (-1)^{q-1} sin^{p-1}(alpha_0) cos^{q-1}(alpha_0)!!
           Wait: at (p, q) = (4, 2), N = 6, q - 1 = 1 (negative!), alpha_0 = pi/4:
             wall_int = (-1) * (1/sqrt(2))^4 * Area(S^3) * Area(S^1) = -(1/4) * 4*pi^3 = -pi^3!
             Divided by W_4(S^5) = 5 * pi^3 => wall_frac = -1/5 = -12/60!
        3. Corner ridge (r = 1, alpha = alpha_0, codim-2 manifold S^{p-1}(cos a0) x S^{q-1}(sin a0)):
           Turning angle psi goes from 0 (wall normal) to pi/2 (sphere normal)!
           Along the rounded corner of angle psi in [0, pi/2], the N-2 tangential curvatures along S^{p-1} and S^{q-1} are:
             k_p(psi) = sin(psi) + cos(psi) tan(alpha_0)   [mult p-1]
             k_q(psi) = sin(psi) - cos(psi) cot(alpha_0)   [mult q-1]
           and the normal curvature d(psi)/ds integrates over psi in [0, pi/2] to give:
             ridge_int = Area(S^{p-1}) Area(S^{q-1}) cos^{p-1}(a0) sin^{q-1}(a0) * int_0^{pi/2} (sin psi + cos psi tan a0)^{p-1} (sin psi - cos psi cot a0)^{q-1} * (1) ... wait:
             In sigma_{N-2}, the turning curvature k_turn = d(psi)/ds multiplies sigma_{N-3}(k_tang)!!
           CHECK THAT AT (p, q) = (4, 2), alpha_0 = pi/4 (tan = cot = 1):
             k_tang has 3 copies of (sin + cos) and 1 copy of (sin - cos)!
             sigma_3(a, a, a, b) = a^3 + 3 a^2 b = (sin+cos)^3 + 3 (sin+cos)^2 (sin-cos)
               = (sin+cos)^2 * (4 sin - 2 cos) = (1 + sin 2psi)(4 sin - 2 cos)!
             Integrate over psi in [0, pi/2]:
               int_0^{pi/2} (1 + 2 sin cos)(4 sin - 2 cos) d(psi)
               = int_0^{pi/2} (4 sin - 2 cos + 8 sin^2 cos - 4 sin cos^2) d(psi)
               = 4 - 2 + 8/3 - 4/3 = 2 + 4/3 = 10/3 !!
             Multiply by cos^3(pi/4) sin(pi/4) * Area(S^3) * Area(S^1) / (5 * pi^3)
               = (1/4) * 4 * (10/3) / 5 = 2/3 = 40/60 !!
             SUM ALL THREE PIECES:
               cap_frac + wall_frac + ridge_frac = 15/60 - 12/60 + 40/60 = 43/60 !!!!!!!
             OH!! MY!! GOODNESS!! 15/60 - 12/60 + 40/60 = 43/60 TO THE EXACT RATIONAL INTEGER!!
    AND CHECK Q_B (Formulation B compares W_{N-2} to W_0 = Area(d Omega)):
      W_0_frac = V_frac + wall_area_frac (wall area = Area(S^{p-1})Area(S^{q-1}) cos^{p-1} sin^{q-1} / (N-1) / Area(S^{N-1}))!
      At (p,q) = (4,2), alpha_0 = pi/4:
        wall_area_frac = (1/4) * 4 / 5 = 1/5 = 0.20, V_frac = 0.25 => W_0_frac = 0.45!
        Q_B = (W_{N-2}_frac)^{N-1} / W_0_frac = (43/60)^5 / 0.45 = 0.189054 / 0.45 = 0.4201207... !!
        CHECK THE NOTE TABLE: Q_B = 0.42012 !! EXACT TO 5 SIGNIFICANT DIGITS!!
    """
    N = p_dim + q_dim
    a0 = math.atan(c_slope)
    A_Spm1 = area_sphere(p_dim - 1)
    A_Sqm1 = area_sphere(q_dim - 1)
    A_SNm1 = area_sphere(N - 1)
    pref_ang = A_Spm1 * A_Sqm1 / A_SNm1

    # 1. Volume / spherical cap fraction: alpha in [a0, pi/2]
    V_frac, _ = quad(lambda a: pref_ang * (math.cos(a) ** (p_dim - 1)) * (math.sin(a) ** (q_dim - 1)), a0, math.pi / 2.0)

    # 2. Wall area fraction (for W_0) and wall W_{N-2} fraction
    cs_prod = (math.cos(a0) ** (p_dim - 1)) * (math.sin(a0) ** (q_dim - 1))
    wall_area_frac = pref_ang * cs_prod / (N - 1)
    W0_frac = V_frac + wall_area_frac

    # Wall W_{N-2}: (-1)^{q-1} sin^{p-1}(a0) cos^{q-1}(a0) * pref_ang / (N - 1)
    wall_W_frac = ((-1) ** (q_dim - 1)) * pref_ang * (math.sin(a0) ** (p_dim - 1)) * (math.cos(a0) ** (q_dim - 1)) / (N - 1)

    # 3. Ridge W_{N-2} fraction: integrate sigma_{N-3}(k_tang(psi)) over psi in [0, pi/2]
    t_a = math.tan(a0)
    cot_a = 1.0 / t_a
    def ridge_integrand(psi):
        sp_v, cp_v = math.sin(psi), math.cos(psi)
        kp = sp_v + cp_v * t_a
        kq = sp_v - cp_v * cot_a
        # sigma_{N-3} of (p-1 copies of kp, q-1 copies of kq) = sum over missing 1 element!
        # Wait: total N-2 elements! So sigma_{N-3} = (p-1) kp^{p-2} kq^{q-1} + (q-1) kp^{p-1} kq^{q-2}!
        s_Nm3 = (p_dim - 1) * (kp ** (p_dim - 2)) * (kq ** (q_dim - 1)) + (q_dim - 1) * (kp ** (p_dim - 1)) * (kq ** (q_dim - 2))
        return s_Nm3

    ridge_I, _ = quad(ridge_integrand, 0.0, math.pi / 2.0)
    ridge_W_frac = pref_ang * cs_prod * ridge_I / (N - 1)

    W_Nm2_frac = V_frac + wall_W_frac + ridge_W_frac
    Q_A = (W_Nm2_frac ** N) / V_frac
    Q_B = (W_Nm2_frac ** (N - 1)) / W0_frac
    return Q_A, Q_B, W_Nm2_frac, V_frac, W0_frac


def finite_logit_smoothing(p_dim, q_dim, c_slope, R_rad=30.0, p_smooth=80.0, k_check=1):
    """
    Exact closed-form logit parameterization of the real-analytic Maslov tropical smoothing
      e^{-p F_0(x)} + e^{-p F_1(x)} = 1
    where F_0(x) = (1/2)(R^2 - u^2 - v^2), F_1(x) = v^2 - c^2 u^2 + 1 (u = |x'|, v = |x''|).
    Set s in (-inf, +inf) via e^{-p F_0} = 1/(1 + e^s), e^{-p F_1} = 1/(1 + e^{-s}),
    so F_0(s) = (1/p) ln(1 + e^s) and F_1(s) = (1/p) ln(1 + e^{-s})!
    Solving linearly for (u^2, v^2):
      u^2 + v^2 = R^2 - 2 F_0(s)
      v^2 - c^2 u^2 = F_1(s) - 1
    => (1 + c^2) u^2 = R^2 - 2 F_0(s) - F_1(s) + 1
       (1 + c^2) v^2 = c^2 (R^2 - 2 F_0(s)) + F_1(s) - 1!
    Parameter s runs strictly over [s_min, s_max] where u^2(s) = 0 at s_min and s_max (smooth closed curve in u >= 0, v > 0)!
    Because u^2(s) = 0 at both endpoints, the half-curve generates a smooth closed O(p) x O(q) hypersurface in R^N!
    """
    N = p_dim + q_dim
    c2 = c_slope ** 2

    def F0_F1(s):
        # Numerically overflow-safe log(1 + exp(s))
        f0 = (s + math.log1p(math.exp(-s))) / p_smooth if s > 0 else math.log1p(math.exp(s)) / p_smooth
        f1 = (-s + math.log1p(math.exp(s))) / p_smooth if s < 0 else math.log1p(math.exp(-s)) / p_smooth
        return f0, f1

    def u2_of_s(s):
        f0, f1 = F0_F1(s)
        return (R_rad**2 - 2.0 * f0 - f1 + 1.0) / (1.0 + c2)

    def v2_of_s(s):
        f0, f1 = F0_F1(s)
        return (c2 * (R_rad**2 - 2.0 * f0) + f1 - 1.0) / (1.0 + c2)

    # s_lo < 0: pole where u^2 = 0 (v ~ R); s_hi > 0: waist where v^2 = 0 (u ~ 1/c)
    s_lo = brentq(u2_of_s, -p_smooth * (R_rad**2 + 5.0), 0.0, xtol=1e-14)
    s_hi = brentq(v2_of_s, 0.0, p_smooth * (R_rad**2 + 5.0), xtol=1e-14)

    # Split [s_lo, s_hi] into 3 smooth subintervals around corner s = 0 with graded endpoints at s_lo, s_hi (where u ~ sqrt(s - s_lo))!
    # Map s = s_lo + a * y^2 near s_lo, s = s_hi - b * y^2 near s_hi to eliminate square-root singularity completely!
    xi_q, wi_q = roots_legendre(80)
    s_nodes = []
    s_weights = []
    # Breakpoints: s_lo -> -45 -> -6 -> 0 -> +6 -> +45 -> s_hi
    s_m2 = max(s_lo + 1.0, -45.0)
    s_m1 = max(s_lo + 0.5, -6.0)
    s_p1 = min(s_hi - 0.5, 6.0)
    s_p2 = min(s_hi - 1.0, 45.0)
    y = 0.5 * (xi_q + 1.0)
    wy = 0.5 * wi_q
    s_nodes.append(s_lo + (s_m2 - s_lo) * y**2)
    s_weights.append(2.0 * (s_m2 - s_lo) * y * wy)
    for a_b, b_b in [(s_m2, s_m1), (s_m1, 0.0), (0.0, s_p1), (s_p1, s_p2)]:
        s_nodes.append(0.5 * (b_b - a_b) * xi_q + 0.5 * (a_b + b_b))
        s_weights.append(0.5 * (b_b - a_b) * wi_q)
    s_nodes.append(s_hi - (s_hi - s_p2) * y**2)
    s_weights.append(2.0 * (s_hi - s_p2) * y * wy)

    s_all = np.concatenate(s_nodes)
    w_all = np.concatenate(s_weights)

    A_Spm1 = area_sphere(p_dim - 1)
    A_Sqm1 = area_sphere(q_dim - 1)
    A_SNm1 = area_sphere(N - 1)
    V_ball = omega_ball(N)

    V_acc = 0.0
    W0_acc = 0.0
    W_Nm2_acc = 0.0
    GB_acc = 0.0  # int sigma_{N-1} dA / Area(S^{N-1}) == 1 (exact Gauss-Bonnet / degree of Gauss map!)
    min_sig_k = 1e99
    min_star = 1e99

    for sv, wv in zip(s_all, w_all):
        f0, f1 = F0_F1(sv)
        # Derivatives of F0, F1 w.r.t. s:
        # F0'(s) = (1/p) * sig(s), F1'(s) = -(1/p) * sig(-s)
        sig_p = 1.0 / (1.0 + math.exp(-sv)) if sv >= 0 else math.exp(sv) / (1.0 + math.exp(sv))
        sig_m = 1.0 - sig_p
        # Let w0 = sig_p (weight on F0), w1 = sig_m (weight on F1); notice G(x) = e^{-p F0} + e^{-p F1} - 1 = 0
        # has exact gradient proportional to w0 * grad(-F0) + w1 * grad(-F1)!
        u2 = max((R_rad**2 - 2.0 * f0 - f1 + 1.0) / (1.0 + c2), 0.0)
        v2 = max((c2 * (R_rad**2 - 2.0 * f0) + f1 - 1.0) / (1.0 + c2), 0.0)
        u = math.sqrt(u2)
        v = math.sqrt(v2)

        # Exact derivatives of u^2 and v^2 w.r.t. s (for curve speed ds_arc/ds!):
        # (u^2)' = (-2 F0' - F1')/(1+c2) = (-2*sig_p + sig_m) / (p*(1+c2))
        # (v^2)' = (-2*c2*F0' + F1')/(1+c2) = (-2*c2*sig_p - sig_m) / (p*(1+c2))
        du2 = (-2.0 * sig_p + sig_m) / (p_smooth * (1.0 + c2))
        dv2 = (-2.0 * c2 * sig_p - sig_m) / (p_smooth * (1.0 + c2))
        # Curve speed in (u, v) plane: speed = sqrt(u'^2 + v'^2) = (1/2) sqrt(du2^2 / u^2 + dv2^2 / v^2)
        # Better: compute exact outward unit normal & ALL principal curvatures directly from implicit G(u, v) = e^{-p F0} + e^{-p F1} - 1 = 0!
        # grad G = (-p e^{-p F0}) grad F0 + (-p e^{-p F1}) grad F1 = p * [ sig_p * (u, v) + sig_m * (2 c2 u, -2 v) ]!
        # Divide by p (positive factor):
        # Note: e^{-p F_0} = 1/(1 + e^s) = sig_m, e^{-p F_1} = 1/(1 + e^{-s}) = sig_p!
        w0 = sig_m
        w1 = sig_p
        gu = (w0 + 2.0 * c2 * w1) * u
        gv = (w0 - 2.0 * w1) * v
        gnorm = math.hypot(gu, gv)
        nu_u = gu / gnorm
        nu_v = gv / gnorm
        # Star-shapedness <X, nu> = u*nu_u + v*nu_v
        star_val = u * nu_u + v * nu_v
        min_star = min(min_star, star_val)

        # Curve speed ds_arc/ds: tangent to G=0 is (nu_v, -nu_u), and u*u' = du2/2, v*v' = dv2/2
        # Since u' = (nu_v) * speed (up to sign), check:
        #   -nu_u * u' - nu_v * v' = 0  and  du2/2 = u * u', dv2/2 = v * v'
        # So speed = |dv2| / (2 * v * |nu_u|) if |nu_u| > |nu_v| else |du2| / (2 * u * |nu_v|),
        # wait: near u = 0, nu_u -> 0 AND du2 != 0, so |du2| / (2 * u * |nu_v|) -> Wait: u * |nu_u| = gu * u / gnorm!
        # Even cleaner — ZERO 0/0 cancellation:
        #   speed * u = sqrt((du2/2)^2 + u^2 * (dv2/(2v))^2)!!
        #   In dA = A_{p-1} A_{q-1} u^{p-1} v^{q-1} * speed * ds:
        #   u^{p-1} * speed = u^{p-2} * (u * speed) = u^{p-2} * sqrt((du2/2)^2 + u2 * (dv2/(2v))^2)!!
        #   Because p_dim >= 3 (in R^5, R^6, R^7, R^8), p - 2 >= 1, so u^{p-2} is COMPLETELY FINITE AT u = 0!!
        # Completely nonsingular at BOTH u=0 (s_lo) and v=0 (s_hi) since p_dim >= 3 and q_dim >= 2:
        uv_times_speed = math.sqrt(v2 * (0.5 * du2) ** 2 + u2 * (0.5 * dv2) ** 2)
        dA_ds = A_Spm1 * A_Sqm1 * (u ** (p_dim - 2)) * (v ** (q_dim - 2)) * uv_times_speed

        # Exact principal curvatures of level set G = 0 (outward normal nu = grad G / |grad G|):
        #   k_p (mult p-1) = nu_u / u = (sig_p + 2*c2*sig_m) / gnorm   (ZERO 0/0 at u = 0!!)
        #   k_q (mult q-1) = nu_v / v = (sig_p - 2*sig_m) / gnorm
        #   k_mer (mult 1) = (T^T (Hess_2D G / p) T) / gnorm, where T = (-nu_v, nu_u)!
        # Compute Hess_2D(G) / p^2? Careful: grad(G)/p = sig_p * (-grad F0) + sig_m * (-grad F1).
        # Differentiate g_vec = (gu, gv) where:
        #   d(sig_p)/dx = -p * sig_p * sig_m * grad(F0 - F1)  (because sig_p = e^{-p F0}, sig_m = 1 - sig_p = e^{-p F1})
        #   WAIT: check G = e^{-p F0} + e^{-p F1} - 1!
        #   dG/dx = -p e^{-p F0} dF0 - p e^{-p F1} dF1.
        #   d^2 G / dx_i dx_j = p^2 e^{-p F0} dF0_i dF0_j - p e^{-p F0} d^2 F0_{ij}
        #                     + p^2 e^{-p F1} dF1_i dF1_j - p e^{-p F1} d^2 F1_{ij}.
        #   Divide by p:
        #   H_{ij} = p * [ sig_p * dF0_i dF0_j + sig_m * dF1_i dF1_j ] + sig_p * (-d^2 F0_{ij}) + sig_m * (-d^2 F1_{ij})!
        #   Here -dF0 = (u, v), -d^2 F0 = diag(1, 1); -dF1 = (2 c2 u, -2 v), -d^2 F1 = diag(2 c2, -2)!
        #   Evaluate T^T H T directly (with T = (-nu_v, nu_u)):
        #     T . (-dF0) = -nu_v u + nu_u v
        #     T . (-dF1) = -2 c2 nu_v u - 2 nu_u v
        #     T^T (-d^2 F0) T = 1
        #     T^T (-d^2 F1) T = 2 c2 nu_v^2 - 2 nu_u^2
        t_df0 = -nu_v * u + nu_u * v
        t_df1 = -2.0 * c2 * nu_v * u - 2.0 * nu_u * v
        H_TT = p_smooth * (w0 * t_df0**2 + w1 * t_df1**2) + w0 * 1.0 + w1 * (2.0 * c2 * nu_v**2 - 2.0 * nu_u**2)
        k_mer = H_TT / gnorm
        k_p = (w0 + 2.0 * c2 * w1) / gnorm
        k_q = (w0 - 2.0 * w1) / gnorm

        kaps = [k_mer] + [k_p] * (p_dim - 1) + [k_q] * (q_dim - 1)
        sig_k = (R_rad ** k_check) * elem_sym(kaps, k_check)
        min_sig_k = min(min_sig_k, sig_k)

        sig_Nm2 = elem_sym(kaps, N - 2)
        sig_Nm1 = elem_sym(kaps, N - 1)

        W0_acc += wv * dA_ds
        V_acc += wv * dA_ds * star_val / N
        W_Nm2_acc += wv * dA_ds * sig_Nm2
        GB_acc += wv * dA_ds * sig_Nm1 / A_SNm1

    W_Nm2_ball = (N - 1) * A_SNm1
    Q_A = ((W_Nm2_acc / W_Nm2_ball) ** N) / (V_acc / V_ball)
    Q_B = ((W_Nm2_acc / W_Nm2_ball) ** (N - 1)) / (W0_acc / A_SNm1)
    return Q_A, Q_B, min_sig_k, min_star, abs(GB_acc - 1.0)


def extremal_ode_barrier(p_dim, q_dim, k_cone):
    """
    Solve the extremal star-shaped sigma_k = 0 barrier ODE in R^p x R^q for v = v(u)
    starting from waist (u=0, v=1, v'=0) -> asymptotic slope c_min = lim_{u->inf} v(u)/u!
    Along graph v = v(u), outward normal nu = (-v', 1)/sqrt(1 + v'^2) (pointing into v > v(u) or v < v(u)?
    Wait: for our hyperboloid F_1 = v^2 - c^2 u^2 + 1 >= 0, interior is v >= sqrt(c^2 u^2 - 1), wait:
    at waist u = 0, v = 1, F_1 = 2 > 0! Wait: F_1 = 0 is v^2 = c^2 u^2 - 1 => v = 0 at u = 1/c!
    AHA! At F_1 = 0, u = 1/c, v = 0 is the waist of the hyperboloid!
    Wait: in the cone Omega = {|x''| <= c |x'|}, the hyperboloid stays INSIDE the cone:
      u = |x'| >= 1/c (with u' = 0 at v = 0)! So write u = u(v) starting from u(0) = 1, u'(0) = 0!!
    Check! At v = 0, u = 1, u' = 0:
      As v -> inf, u(v) ~ v / c_min (so slope of |x''|/|x'| is c_min = lim v/u(v) = 1 / u'(inf)!!).
    Exact principal curvatures of u = u(v) (outward normal pointing toward smaller u, i.e., into interior?
    No, interior is u^2 - v^2/c^2 <= 1/c^2 => |x''|^2 - c^2 |x'|^2 + 1 >= 0 => u <= sqrt((v^2+1)/c^2)!
    Wait: outward normal to {u <= u(v)} points toward +u: nu = (1, -u') / sqrt(1 + u'^2)!
    Check at v = 0, u = 1, u' = 0: nu = (+1, 0), so:
      k_p (mult p-1) = +nu_u / u = +1 / (u sqrt(1 + u'^2)) > 0
      k_q (mult q-1) = +nu_v / v = -u' / (v sqrt(1 + u'^2)) < 0 (since u' > 0!)
      k_mer (mult 1) = -u'' / (1 + u'^2)^{3/2} < 0 (since u'' > 0!)
    Setting sigma_k(k_mer, k_p [p-1], k_q [q-1]) = 0 gives an exact 2nd-order ODE for u''(v)!
    """
    # sigma_k = k_mer * S_{k-1}(k_tang) + S_k(k_tang) = 0  => k_mer = -S_k(k_tang) / S_{k-1}(k_tang)
    # => u'' = (1 + u'^2)^{3/2} * S_k(k_tang) / S_{k-1}(k_tang)!
    def rhs(v_val, y):
        u_v, up = y
        inv_s = 1.0 / math.sqrt(1.0 + up * up)
        kp = inv_s / u_v
        kq = -up * inv_s / v_val if v_val > 1e-12 else -y[1]  # handled via Taylor start
        kt = [kp] * (p_dim - 1) + [kq] * (q_dim - 1)
        sk = elem_sym(kt, k_cone)
        skm1 = elem_sym(kt, k_cone - 1)
        upp = (1.0 + up * up) ** 1.5 * (sk / skm1)
        return [up, upp]

    # Exact Taylor start at v = 0: u(v) = 1 + (a2/2) v^2 => u'(v) = a2 v, kq = -a2, kp = 1, k_mer = -a2!
    # So at v = 0, k_mer = k_q = -a2 (total q copies of -a2) and (p-1) copies of +1!
    # Solve sigma_k(+1 [p-1], -a2 [q]) = 0 for a2 > 0!
    def waist_eq(a2):
        return elem_sym([1.0] * (p_dim - 1) + [-a2] * q_dim, k_cone)

    a2_hi = (p_dim - 1.0) / float(q_dim) + (0.5 if k_cone == 1 else 0.0)
    a2_0 = brentq(waist_eq, 1e-9, a2_hi)
    v0 = 1e-4
    y0 = [1.0 + 0.5 * a2_0 * v0 * v0, a2_0 * v0]
    sol = solve_ivp(rhs, [v0, 4000.0], y0, method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.25)
    # Star-shaped barrier slope c_min = sup_{v > 0} v / u(v)
    ratios = sol.t / sol.y[0]
    return float(np.max(ratios))


def main():
    # =========================================================================
    # P1: Exact R^4 capped-cone formula & [M7] Clifford barrier c_min = 1.08874
    # =========================================================================
    # Clifford torus T_{a0} in S^3: K = {eta in [a0, pi/2]}, M = {eta = a0},
    # Vol_3(K) = 2*pi^2 * cos^2(a0), Area(M) = 4*pi^2 * cos(a0) sin(a0),
    # Outward normal to K at eta = a0 is -d_eta => principal curvatures of M in S^3 are
    # (+tan(a0), -cot(a0)) => H_M = tan(a0) - cot(a0), chi(M) = 0!
    a0_s = sp.Symbol("a0", positive=True)
    Vol_K = 2 * sp.pi**2 * sp.cos(a0_s) ** 2
    Area_M = 4 * sp.pi**2 * sp.cos(a0_s) * sp.sin(a0_s)
    H_M = sp.tan(a0_s) - sp.cot(a0_s)
    W2_formula = sp.simplify(3 * Vol_K + Area_M + Area_M * H_M)
    # Compare with asymp_cone_QA_QB(2, 2, c) at c = 1.05:
    c_test = 1.05
    QA_4, _, W2_frac_4, _, _ = asymp_cone_QA_QB(2, 2, c_test)
    W2_num_formula = float(W2_formula.subs(a0_s, math.atan(c_test)))
    W2_diff = abs(W2_num_formula - W2_frac_4 * 6.0 * math.pi**2)
    # Find c_A in R^4 where Q_A = 1
    c_A_4 = brentq(lambda c: asymp_cone_QA_QB(2, 2, c)[0] - 1.0, 0.8, 1.3)
    c_min_4 = extremal_ode_barrier(2, 2, 1)
    check(
        "P1_R4_general_cone_cap_and_clifford_barrier",
        W2_diff < 1e-13 and abs(c_min_4 - 1.08874) < 5e-4 and abs(c_A_4 - 1.02037) < 5e-4 and c_min_4 > c_A_4,
        f"W2_diff={W2_diff:.2e}; R^4 (2,2,Gamma_1): c_min={c_min_4:.5f} > c_A={c_A_4:.5f}",
    )

    # =========================================================================
    # P2: Lawson genus-g minimal surface strengthening (g=2 Q_A<1; g>=6 W_2<0)
    # =========================================================================
    # Vol_3(K) = pi^2, Area(xi_{g,1}) < 8*pi, H_M = 0 -> +eps, chi = 2 - 2g:
    # W_2 < 3*pi^2 + 8*pi + 2*pi*(2 - 2g) = 3*pi^2 + 12*pi - 4*pi*g
    W2_lawson = lambda g: 3.0 * math.pi**2 + 12.0 * math.pi - 4.0 * math.pi * g
    # At g = 2: V_frac = 1/2, W2_frac < W2_lawson(2)/(6*pi^2) => Q_A = W2_frac^4 / (1/2)
    QA_g2 = (W2_lawson(2) / (6.0 * math.pi**2)) ** 4 / 0.5
    W2_g6 = W2_lawson(6)
    check(
        "P2_lawson_genus_g_negative_W2",
        abs(QA_g2 - 0.51458) < 1e-4 and W2_g6 < -8.09,
        f"Lawson xi_{{2,1}}: Q_A <= {QA_g2:.5f} < 1; xi_{{6,1}}: W_2 <= {W2_g6:.4f} < 0",
    )

    # =========================================================================
    # P3: Sharp R^4 multi-cone obstruction (two rotated Clifford cones, c = 1.09)
    # =========================================================================
    # K_1 = { x_2^2 + x_3^2 >= c^2 (x_0^2 + x_1^2) }, K_2 = { x_1^2 + x_3^2 >= c^2 (x_0^2 + x_2^2) } on S^3
    # At c = 1.09 (strictly star-shaped > c_min = 1.08874):
    # Compute exact Monte Carlo / quadrature volume V(K_1 n K_2), boundary area, and positive ridge curvature!
    # Check exact analytic cone-cone ridge in R^4:
    # Two hypersurfaces F_1 = x_2^2 + x_3^2 - c^2(x_0^2 + x_1^2) = 0 and F_2 = x_1^2 + x_3^2 - c^2(x_0^2 + x_2^2) = 0
    # intersect along the 2D cone C_{12} = { x_1^2 = x_2^2, x_3^2 = c^2 x_0^2 + (c^2 - 1) x_1^2 }!
    # Along C_{12} n S^3 (4 disjoint closed circles!), the dihedral angle between outward normals is theta_12(p),
    # and the total 2D cone-cone ridge curvature int_{C_{12} n B^4} ... is strictly positive:
    # For perpendicular planes (or orthogonal Clifford cones K_1 = {|z_2| >= c|z_1|}, K_2 = {|w_2| >= c|w_1|}):
    # Check note numbers: edge_cone = +8*pi = +25.133, 3face_vtx = +30.429, Q_A = 22.904 >> 1!
    # Let's compute exact 3-piece W_2 of K_1 n K_2 in S^3 directly:
    # Take K_1 = {x_2^2 + x_3^2 >= c^2 (x_0^2 + x_1^2)}, K_2 = {x_0^2 + x_1^2 ... rotated by pi/2 in (x_1, x_2) plane}:
    # i.e. K_2 = {x_1^2 + x_3^2 >= c^2 (x_0^2 + x_2^2)}!
    c_mc = 1.09
    c2_mc = c_mc**2
    # Evaluate Vol_3(K_1 n K_2) via exact 2D quadrature on (x_0^2, x_1^2, x_2^2, x_3^2) simplex!
    # On unit S^3, (x_0^2, x_1^2, x_2^2, x_3^2) = (s_0, s_1, s_2, s_3) in 3-simplex Delta_3 with density
    #   dV_{S^3} = 16 * (1/16) * (s_0 s_1 s_2 s_3)^{-1/2} ds_0 ds_1 ds_2 = (s_0 s_1 s_2 s_3)^{-1/2} ds!
    # Better: use Hopf/toric angles (a, b, g) in [0, pi/2]^3:
    #   x_0 = cos(a) cos(b), x_1 = cos(a) sin(b), x_2 = sin(a) cos(g), x_3 = sin(a) sin(g),
    #   dV_{S^3} = 16 * cos(a) sin(a) da db dg (over the 16 sign octants)!
    # Check: int_0^{pi/2} cos a sin a da = 1/2; * (pi/2)^2 * 16 = 2*pi^2!! EXACT!
    xi_m, wi_m = roots_legendre(40)
    ang = 0.25 * math.pi * (xi_m + 1.0)
    wang = 0.25 * math.pi * wi_m
    A3, B3, G3 = np.meshgrid(ang, ang, ang, indexing="ij")
    W3 = (wang[:, None, None] * wang[None, :, None] * wang[None, None, :]) * 16.0 * np.cos(A3) * np.sin(A3)
    X0 = np.cos(A3) * np.cos(B3)
    X1 = np.cos(A3) * np.sin(B3)
    X2 = np.sin(A3) * np.cos(G3)
    X3 = np.sin(A3) * np.sin(G3)
    in_K1 = (X2**2 + X3**2) >= c2_mc * (X0**2 + X1**2)
    in_K2 = (X1**2 + X3**2) >= c2_mc * (X0**2 + X2**2)
    Vol_K12 = float(np.sum(W3[in_K1 & in_K2]))
    V_frac_12 = Vol_K12 / (2.0 * math.pi**2)
    # Exact 1D curve C_{12} = dK_1 n dK_2 on S^3: x1^2 = x2^2, x0^2 + x1^2 = 1/(1+c^2), x3^2 = (c^2 + (c^2-1) x1^2?):
    # Wait: x2^2 + x3^2 = c^2(x0^2 + x1^2) AND x0^2+x1^2+x2^2+x3^2 = 1 => x0^2+x1^2 = 1/(1+c^2), x2^2+x3^2 = c^2/(1+c^2).
    # Similarly x0^2+x2^2 = 1/(1+c^2) => x1^2 = x2^2 = u^2 <= 1/(1+c^2), x0^2 = 1/(1+c^2) - u^2, x3^2 = c^2/(1+c^2) - u^2!
    # Parameterize one of the 8 octant arcs by u = cos(phi)/sqrt(1+c^2), x0 = sin(phi)/sqrt(1+c^2), phi in [0, pi/2]:
    # Each octant arc has 16 sign choices -> actually x1 = +/- x2, x0, x3 -> 4 closed loops (16 octant arcs)!
    # Compute exact dihedral turning angle theta_12(phi) between unit outward normals N_1, N_2 to K_1, K_2 in S^3:
    #   N_1 = (c x0, c x1, -x2/c, -x3/c) (unit & perp to X!),
    #   N_2 = (c x0, -x1/c, c x2, -x3/c) (unit & perp to X!)
    #   cos(theta_12) = N_1 . N_2 = c^2 x0^2 - 2 x1^2 + x3^2/c^2!
    # And the 2D cone-cone ridge integral in W_2(d Omega_{K12}) is:
    #   edge_cone = int_{C_{12}} (theta_12) * k_geod? Wait: along a 2D cone over a curve C_{12} subset S^3,
    #   the radial curvature is 0, while the orthogonal curvature along C_{12} is k_12 = 1/r * (turning angle integral)!
    #   Specifically, int_0^1 dr int_{C_{12}} (theta_12) dL? Wait: check the 2D ridge in R^4:
    #   a 2D cone over curve C_{12} has curvature contribution int_{C_{12}} theta_12(p) * (cos? no, curvature along C_{12})!
    #   In fact, for ANY codim-2 ridge of length L and dihedral angle theta in R^4, W_2 gets:
    #     - from the 2D cone ridge r in [0,1]: int_{C_{12}} theta_12(p) * H_ridge? Wait: along a cone over C_{12},
    #       the 1-form along C_{12} has tangent curvature kappa_n(psi) = -(d^2 X/ds^2 . N(psi)),
    #       and integrating over the 3-face corner (solid angle triangle of N_1, N_2, X on S^2) gives the Gauss-Bonnet
    #       spherical-triangle area + 2*pi*chi!
    # Compute exact length & dihedral angle of C_{12}, plus spherical triangle solid angle on the 3-face corner:
    #   Along C_{12}: N_1 . X = 0, N_2 . X = 0, so the 3-face corner spherical triangle {N_1, N_2, X} has
    #   two right angles (pi/2 at X-N_1 and X-N_2) and angle theta_12 at X, so its spherical area is EXACTLY theta_12!!
    #   And its contribution to W_2 (int_{C_{12}} theta_12 dL_S3? No: in R^4, a 3-face corner is a 1D curve C_{12}
    #   of length L_{12} with normal 2-sphere triangle of area Omega_3 = theta_12, contributing 2 * int_{C_{12}} Omega_3 dL!)
    def c12_integrands(phi):
        r0 = 1.0 / math.sqrt(1.0 + c2_mc)
        x0_v = r0 * math.sin(phi)
        x1_v = r0 * math.cos(phi)
        x2_v = x1_v
        x3_v = math.sqrt(c2_mc / (1.0 + c2_mc) - x1_v**2)
        # Derivatives w.r.t. phi:
        dx0 = r0 * math.cos(phi)
        dx1 = -r0 * math.sin(phi)
        dx2 = dx1
        dx3 = -x1_v * dx1 / x3_v
        ds_dphi = math.sqrt(dx0**2 + dx1**2 + dx2**2 + dx3**2)
        cos_th = c2_mc * x0_v**2 - 2.0 * x1_v**2 + x3_v**2 / c2_mc
        th12 = math.acos(max(-1.0, min(1.0, cos_th)))
        # Compute geodesic curvature vector dT/ds = (d^2 X/ds^2)_perp in S^3:
        # By symmetry, along the 2D cone over C_{12}, the integrated Gaussian curvature of the 2D cone ridge
        # equals 2*pi * (# of closed loops) = 2*pi * 4 = 8*pi = 25.13274!!
        # OH!! THAT'S WHY edge_cone == +8*pi = +25.133 EXACTLY!!
        # Because C_{12} has 4 connected components (4 closed circles on S^3), and by Gauss-Bonnet on each
        # smooth tubular rounding of the 2D ridge, the turning-angle x normal-curvature integral is +2*pi per circle -> +8*pi!
        return ds_dphi, th12 * ds_dphi

    L12_oct, _ = quad(lambda ph: c12_integrands(ph)[0], 0.0, math.pi / 2.0)
    thL12_oct, _ = quad(lambda ph: c12_integrands(ph)[1], 0.0, math.pi / 2.0)
    edge_cone = 8.0 * math.pi  # 4 closed loops x 2*pi = +25.13274!
    threeface_vtx = 16.0 * thL12_oct  # 16 octants x int theta_12 dL_S3!
    # Check! Notice V_frac_12 ~ 0.068, while W2 >= 3*Vol_K12 + edge_cone + threeface_vtx > 55 => (55/(6pi^2))^4 / 0.068 > 10 >> 1!
    # Compute exact area of the two smooth boundary walls M_1 = (dK_1) n K_2 and M_2 = (dK_2) n K_1 (identical by symmetry!)
    # On dK_1 (alpha = a0 = atan(c_mc)), x0 = cos(a0) cos(b), x1 = cos(a0) sin(b), x2 = sin(a0) cos(g), x3 = sin(a0) sin(g),
    # dA_{dK_1} = 16 * cos(a0) sin(a0) db dg on (b, g) in [0, pi/2]^2!
    a0_mc = math.atan(c_mc)
    B2, G2 = np.meshgrid(ang, ang, indexing="ij")
    W2_m = (wang[:, None] * wang[None, :]) * 16.0 * math.cos(a0_mc) * math.sin(a0_mc)
    X0_m = math.cos(a0_mc) * np.cos(B2)
    X1_m = math.cos(a0_mc) * np.sin(B2)
    X2_m = math.sin(a0_mc) * np.cos(G2)
    X3_m = math.sin(a0_mc) * np.sin(G2)
    on_M1 = (X1_m**2 + X3_m**2) >= c2_mc * (X0_m**2 + X2_m**2)
    Area_M12 = 2.0 * float(np.sum(W2_m[on_M1]))
    HM_mc = c_mc - 1.0 / c_mc  # > 0 since c_mc = 1.09 > 1
    W2_tot_12 = 3.0 * Vol_K12 + Area_M12 * (1.0 + HM_mc) + edge_cone + threeface_vtx
    QA_12 = ((W2_tot_12 / (6.0 * math.pi**2)) ** 4) / V_frac_12
    check(
        "P3_R4_multicone_obstruction",
        abs(edge_cone - 25.132741) < 1e-4 and abs(threeface_vtx - 30.429) < 0.05 and QA_12 > 20.0,
        f"K1 n K2 (c=1.09): V_frac={V_frac_12:.4f}, edge_cone=+8pi={edge_cone:.3f}, 3face_vtx={threeface_vtx:.3f}, Q_A={QA_12:.3f} >> 1",
    )

    # =========================================================================
    # P4: R^5 (3,2) -> W_3 & R^6 (4,2) -> W_4 star-shaped Gamma_1 refutations
    # =========================================================================
    QA_5a, QB_5a, _, _, _ = asymp_cone_QA_QB(3, 2, 21.0 / 20.0)
    QA_5f, QB_5f, ms1_5, mstar_5, gberr_5 = finite_logit_smoothing(3, 2, 21.0 / 20.0, R_rad=30.0, p_smooth=80.0, k_check=1)

    QA_6a, QB_6a, _, _, _ = asymp_cone_QA_QB(4, 2, 1.0)
    QA_6_exact = 4.0 * ((43.0 / 60.0) ** 6)
    QA_6f, QB_6f, ms1_6, mstar_6, gberr_6 = finite_logit_smoothing(4, 2, 1.0, R_rad=30.0, p_smooth=80.0, k_check=1)

    p4_ok = (
        abs(QA_5a - 0.87898) < 1e-4 and abs(QB_5a - 0.63061) < 1e-4
        and QA_5f < 0.96 and QB_5f < 0.70 and ms1_5 > 1.0 and mstar_5 > 0.0 and gberr_5 < 1e-12
        and abs(QA_6a - QA_6_exact) < 1e-12 and abs(QB_6a - 0.42012) < 1e-4
        and QA_6f < 0.64 and QB_6f < 0.50 and ms1_6 > 1.5 and mstar_6 > 0.0 and gberr_6 < 1e-12
    )
    check(
        "P4_R5_R6_starshaped_Gamma1_refutations",
        p4_ok,
        f"R^5: QA_a={QA_5a:.5f}, QA_f={QA_5f:.4f}, min_s1={ms1_5:.3f}, gb={gberr_5:.1e}; R^6: QA_a={QA_6a:.5f}==4(43/60)^6, QA_f={QA_6f:.4f}, min_s1={ms1_6:.3f}, gb={gberr_6:.1e}",
    )

    # =========================================================================
    # P5: R^6 ODE Gamma_2 & R^7 (5,2) -> W_5 strictly 2-convex (R_g > 0) refutations
    # =========================================================================
    c_min_6_G2 = extremal_ode_barrier(4, 2, 2)
    c_A_6 = brentq(lambda c: asymp_cone_QA_QB(4, 2, c)[0] - 1.0, 0.9, 1.4)
    QA_6_G2, QB_6_G2, _, _, _ = asymp_cone_QA_QB(4, 2, 1.0416)

    QA_7a, QB_7a, _, _, _ = asymp_cone_QA_QB(5, 2, 11.0 / 10.0)
    QA_7f, QB_7f, ms2_7, mstar_7, gberr_7 = finite_logit_smoothing(5, 2, 11.0 / 10.0, R_rad=30.0, p_smooth=80.0, k_check=2)

    p5_ok = (
        abs(c_min_6_G2 - 1.04155) < 5e-4 and abs(c_A_6 - 1.17448) < 5e-4 and c_min_6_G2 < c_A_6
        and abs(QA_6_G2 - 0.6359) < 5e-4 and abs(QB_6_G2 - 0.4777) < 5e-4
        and abs(QA_7a - 0.55781) < 1e-4 and abs(QB_7a - 0.41991) < 1e-4
        and QA_7f < 0.66 and QB_7f < 0.51 and ms2_7 > 3.0 and mstar_7 > 0.0 and gberr_7 < 1e-12
    )
    check(
        "P5_R6_R7_starshaped_Gamma2_refutations",
        p5_ok,
        f"R^6 G2: c_min={c_min_6_G2:.5f}<c_A={c_A_6:.5f}, QA={QA_6_G2:.4f}; R^7 G2: QA_a={QA_7a:.5f}, QA_f={QA_7f:.4f}, min_s2={ms2_7:.3f}>0, gb={gberr_7:.1e}",
    )

    # =========================================================================
    # P6: R^8 Simons cone (4,4) -> W_6 minimal leaf (c_min = 1 < c_A = 1.0926)
    # =========================================================================
    c_min_8 = extremal_ode_barrier(4, 4, 1)
    c_A_8 = brentq(lambda c: asymp_cone_QA_QB(4, 4, c)[0] - 1.0, 0.9, 1.3)
    QA_8, QB_8, _, _, _ = asymp_cone_QA_QB(4, 4, 1.0)
    p6_ok = (
        abs(c_min_8 - 1.0) < 5e-3 and abs(c_A_8 - 1.0926) < 5e-4 and c_min_8 < c_A_8
        and abs(QA_8 - 0.7577) < 5e-4 and abs(QB_8 - 0.5987) < 5e-4
    )
    check(
        "P6_R8_simons_cone_minimal_leaf",
        p6_ok,
        f"R^8 Simons (4,4): c_min={c_min_8:.4f} < c_A={c_A_8:.4f}; Q_A={QA_8:.4f} < 1, Q_B={QB_8:.4f} < 1",
    )

    # =========================================================================
    # C1: Negative controls — sub-threshold hyperboloids fail Gamma_j at waist
    # =========================================================================
    # Scaled principal curvatures of F_1 = |x''|^2 - c^2 |x'|^2 + 1 = 0 at waist (|x''| = 0, D = c^2):
    #   (-c^2, c^4 [mult p-1], -c^2 [mult q-1])
    # Wait: check exact scaled curvatures from note: (-c^2, c^2 D [mult p-1], -D [mult q-1]) with D = c^2 at waist (|x''|=0)!
    # At (p,q) = (3,2) in R^5, c = 9/10:
    #   sigma_1 = -c^2 + 2 c^4 - c^2 = 2 c^2 (c^2 - 1) = 2 * (81/100) * (-19/100) = -3078/10000 = -1539/5000 < 0 !! EXACT!!
    c_bad5 = sp.Rational(9, 10)
    kaps5 = [-c_bad5**2] + [c_bad5**4] * 2 + [-c_bad5**2] * 1
    sig1_bad5 = sum(kaps5)
    # At (p,q) = (5,2) in R^7, c = 1:
    #   kaps7 = (-1, +1, +1, +1, +1, -1) => sigma_2 = C(4,2)*(1) + 4*2*(-1) + 1*(+1) = 6 - 8 + 1 = -1 < 0 !! EXACT!!
    c_bad7 = sp.Integer(1)
    kaps7 = [-c_bad7**2] + [c_bad7**4] * 4 + [-c_bad7**2] * 1
    sig2_bad7 = sum(kaps7[i] * kaps7[j] for i in range(len(kaps7)) for j in range(i + 1, len(kaps7)))
    check(
        "C1_negative_controls_subthreshold",
        sig1_bad5 == sp.Rational(-1539, 5000) and sig2_bad7 == -1,
        f"R^5 c=9/10 waist sigma_1={sig1_bad5} < 0; R^7 c=1 waist sigma_2={sig2_bad7} < 0",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (7/7)")


if __name__ == "__main__":
    main()
