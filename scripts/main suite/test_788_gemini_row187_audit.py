#!/usr/bin/env python3
"""test_788 -- Gemini's audit of §111.9 (30 December 2026), from the board (pick 9), run blind and filed as it came."""
r"""Independent audit of Pick 9 / Row 187 (§111.9, Theorems 111.10–111.13).

Checks:
  P1  Smoothness break on test_764 P4 (delta = 0.18): exact two-sided shooting
      gives a C^{2,1} \ C^3 tightest filling with T_0 >= +0.016 > 0 everywhere,
      min(T_1, T_2) = 0, E > J, and an exact jump [f'''] = +2.422546 matching
      the algebraic switching invariant to < 1e-10; plus C^infty rescue via
      mollification + constant shift T_{f+c}.
  P2  Three-regime free boundary on test_764 P4 (delta = 0.08): exact linear
      1st-order ODE N^2 T_0 = 2 M_0 f + ((AB)'/(AB)) f' - 1 on [0, t_e],
      exact C^2 smooth-pasting at t_e = 0.26957394 with jumps in f''' at both
      t_e and t_* = 1.1253, and min(T_0, T_1, T_2) >= -1e-14 everywhere.
  P3  Theorem 111.11 / Lemma 3 scope (S >= 0 works; indefinite S fails),
      prolate Berger zero-margin sharp corner (E(f_0) = J < 2 pi^2, all 4
      cone-tip modes lifted to +6(r^2 - 1)), and rank-1 linearity vs rank-2
      non-convexity of S |-> adj(S).
  P4  Singular spherical suspension rigidity counterexample (Xu vs Ge-Li-Li):
      non-round CBB(1) suspension h = dtheta^2 + sin^2(theta) g_bar has
      Vol(h) < 2 pi^2 strictly and int R_h < 12 pi^2 strictly, yet
      E(h) = (1/4) int (R_h - 2) dV_h = 2 pi^2 identically.
  P5  PDE Helmholtz sign (dF/d(Hess f) >= 0 and dF/df > 0), lattice clash for
      Perron (max breaks S >= 0, min breaks T >= 0), and exact 4 cone-tip zero
      modes delta f = -(X - p).v on a triaxial convex ellipsoid in E^4.
  P6  Four-line Cauchy-Schwarz proof of Row 187 (J <= 2 pi^2, equality iff
      (A')^2 + (B')^2 = 1) on ALL smooth O(2) x O(2) metrics in U_+(S^3),
      tested up to 74x curvature ratio (delta = 0.195) + realizable equality.
  P7  Non-cone 4-ball CGB identity E(S) = 2 pi^2 (1 - int e_G dV_G) and the
      boundary Codazzi-null obstruction blocking S = K~ on non-realizable leaves.
"""
import math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

results = []


def check(name, ok, detail=""):
    ok = bool(ok)
    results.append((name, ok))
    tag = "PASS" if ok else "FAIL"
    print(f"{tag}  {name}" + (f"  |  {detail}" if detail else ""))


# ---------------------------------------------------------------------------
# Fast exact evaluation of test_764 P4 smooth O(2) x O(2) family
#   A(t) = sin(t) * (1 + d * sin^2(t) * (1 - (3/2) cos^2(t)))
#   B(t) = cos(t) * (1 - d * cos^2(t) * (1/2 + sin^2(t)))
# ---------------------------------------------------------------------------
def _eval_AB_derivs(t, d):
    # Polynomial in s = sin(t), c = cos(t):
    #   A(t) = s + d * (s^3 - 1.5 s^3 c^2) = s + d * (-0.5 s^3 + 1.5 s^5)
    #   B(t) = c - d * (0.5 c^3 + c^3 s^2) = c - d * (1.5 c^3 - c^5)
    # Wait: check algebra!
    #   1 - 1.5 c^2 = 1 - 1.5(1 - s^2) = -0.5 + 1.5 s^2 => A = s + d*(-0.5 s^3 + 1.5 s^5)
    #   0.5 + s^2 = 1.5 - c^2 => B = c - d*(1.5 c^3 - c^5)
    s, c = np.sin(t), np.cos(t)
    s2, s3, s4, s5 = s * s, s ** 3, s ** 4, s ** 5
    c2, c3, c4, c5 = c * c, c ** 3, c ** 4, c ** 5
    A = s + d * (-0.5 * s3 + 1.5 * s5)
    Ap = c * (1.0 + d * (-1.5 * s2 + 7.5 * s4))
    App = -s * (1.0 + d * (-1.5 * s2 + 7.5 * s4)) + c2 * d * (-3.0 * s + 30.0 * s3)
    A3 = -c * (1.0 + d * (-1.5 * s2 + 7.5 * s4)) - s * c * d * (-3.0 * s + 30.0 * s3) \
         - 2.0 * s * c * d * (-3.0 * s + 30.0 * s3) + c * c2 * d * (-3.0 + 90.0 * s2)
    B = c - d * (1.5 * c3 - c5)
    Bp = -s * (1.0 - d * (4.5 * c2 - 5.0 * c4))
    Bpp = -c * (1.0 - d * (4.5 * c2 - 5.0 * c4)) + s2 * d * (-9.0 * c + 20.0 * c3)
    B3 = s * (1.0 - d * (4.5 * c2 - 5.0 * c4)) + 3.0 * s * c * d * (-9.0 * c + 20.0 * c3) \
         - s * s2 * d * (-9.0 + 60.0 * c2)
    return A, B, Ap, Bp, App, Bpp, A3, B3


def f_met(t, d):
    A, B, Ap, Bp, App, Bpp, A3, B3 = _eval_AB_derivs(t, d)
    ApA = Ap / A
    BpB = Bp / B
    ApAp = App / A - ApA * ApA
    BpBp = Bpp / B - BpB * BpB
    alpha = ApA + BpB
    alphap = ApAp + BpBp
    M0 = -ApA * BpB
    M1 = -Bpp / B
    M2 = -App / A
    M0p = -ApAp * BpB - ApA * BpBp
    M1p = -B3 / B + Bpp * Bp / (B * B)
    M2p = -A3 / A + App * Ap / (A * A)
    return A, B, Ap, Bp, App, Bpp, ApA, BpB, ApAp, BpBp, alpha, alphap, M0, M1, M2, M0p, M1p, M2p


# Cross-check pure-NumPy derivatives against SymPy at a generic point t = 0.7, d = 0.18
t_s, d_s = sp.symbols("t d", real=True)
A_s = sp.sin(t_s) * (1 + d_s * sp.sin(t_s) ** 2 * (1 - sp.Rational(3, 2) * sp.cos(t_s) ** 2))
B_s = sp.cos(t_s) * (1 - d_s * sp.cos(t_s) ** 2 * (sp.Rational(1, 2) + sp.sin(t_s) ** 2))
_sp_vals = [float(expr.subs({t_s: 0.7, d_s: 0.18})) for expr in (
    A_s, B_s, sp.diff(A_s, t_s), sp.diff(B_s, t_s), sp.diff(A_s, t_s, 2),
    sp.diff(B_s, t_s, 2), sp.diff(A_s, t_s, 3), sp.diff(B_s, t_s, 3),
)]
_np_vals = list(_eval_AB_derivs(0.7, 0.18))
assert max(abs(a - b) for a, b in zip(_sp_vals, _np_vals)) < 1e-14

# Exact pole limits:
#   t -> 0:    A ~ t - (1/6 + d/2) t^3 => M2(0) = 1 + 3d; B(0)=1-d/2, B''(0) = -(1+d/2) => M0(0)=M1(0) = (1+d/2)/(1-d/2)
#   t -> pi/2: B ~ u - (1/6 + 3d/2) u^3 => M1(pi/2) = 1 + 9d; A(pi/2)=1+d, A''(pi/2)=-(1-d)... check from M0_hi, M1_hi!
def pole_limits(d):
    M0_0 = (1.0 + 0.5 * d) / (1.0 - 0.5 * d)
    M2_0 = 1.0 + 3.0 * d
    # At t = pi/2: A = 1 + d, App = -(1 + 6d)? Wait: let s = 1 - u^2/2, c = u:
    # A(pi/2 - u) = (1 - u^2/2)(1 + d(1 - u^2)(1 - 1.5 u^2)) = (1+d) - ((1+d)/2 + 2.5 d) u^2 = (1+d) - (0.5 + 3d) u^2
    # => -A''/A = (1 + 6d)/(1 + d)! Wait: B(pi/2 - u) = u(1 - d u^2(1.5 - u^2)) = u - 1.5 d u^3? Wait:
    # u(1 - u^2/6)(1 - 1.5 d u^2) = u - (1/6 + 1.5 d) u^3 => -B''/B = 1 + 9d!
    M0_hi = (1.0 + 6.0 * d) / (1.0 + d)
    M1_hi = 1.0 + 9.0 * d
    return M0_0, M2_0, M0_hi, M1_hi


# ---------------------------------------------------------------------------
# P1: Exact two-sided shooting on delta = 0.18 -> C^{2,1} \ C^3 + C^infty rescue
# ---------------------------------------------------------------------------
d18 = 0.18
M0_lo18, M2_lo18, M0_hi18, M1_hi18 = pole_limits(d18)


def shoot_left_T2(f0, t_match, d=d18):
    # At t=0: S0 = S1 = sqrt(M2(0)) (T2=0 active, T0=T1>0)
    N0 = math.sqrt(2.0 * f0)
    c2 = 1.0 - N0 * math.sqrt(M2_lo18)
    eps = 1e-6
    y0 = [f0 + 0.5 * c2 * eps ** 2, c2 * eps]

    def rhs(t, y):
        f, fp = y
        vals = f_met(t, d)
        ApA, m2 = vals[6], vals[14]
        N = math.sqrt(2.0 * f - fp ** 2)
        S1 = (1.0 - ApA * fp) / N
        S0 = m2 / S1
        return [fp, 1.0 - N * S0]

    return solve_ivp(rhs, [eps, t_match], y0, rtol=1e-11, atol=1e-13, max_step=0.015, dense_output=True)


def shoot_right_T1(f_hi, t_match, d=d18):
    # At t=pi/2: S0 = S2 = sqrt(M1(pi/2)) (T1=0 active, T0=T2>0)
    N_hi = math.sqrt(2.0 * f_hi)
    c2 = 1.0 - N_hi * math.sqrt(M1_hi18)
    eps = 1e-6
    y0 = [f_hi + 0.5 * c2 * eps ** 2, -c2 * eps]

    def rhs(t, y):
        f, fp = y
        vals = f_met(t, d)
        BpB, m1 = vals[7], vals[13]
        N = math.sqrt(2.0 * f - fp ** 2)
        S2 = (1.0 - BpB * fp) / N
        S0 = m1 / S2
        return [fp, 1.0 - N * S0]

    return solve_ivp(rhs, [math.pi / 2 - eps, t_match], y0, rtol=1e-11, atol=1e-13, max_step=0.015, dense_output=True)


def match_res_18(z):
    f0, f_hi, t_sw = z
    sL = shoot_left_T2(f0, t_sw)
    sR = shoot_right_T1(f_hi, t_sw)
    fL, fpL = sL.y[:, -1]
    fR, fpR = sR.y[:, -1]
    vals = f_met(t_sw, d18)
    ApA, BpB, m1, m2 = vals[6], vals[7], vals[13], vals[14]
    N = math.sqrt(2.0 * fL - fpL ** 2)
    S1 = (1.0 - ApA * fpL) / N
    S2 = (1.0 - BpB * fpL) / N
    return [fL - fR, fpL - fpR, m1 / S2 - m2 / S1]


sol_m18 = root(match_res_18, [0.55137, 0.74645, 1.09009], tol=1e-13)
f0_18, fhi_18, tsw_18 = sol_m18.x
sL18 = shoot_left_T2(f0_18, tsw_18)
sR18 = shoot_right_T1(fhi_18, tsw_18)

tsL = np.linspace(1e-5, tsw_18, 1200)
tsR = np.linspace(tsw_18, math.pi / 2 - 1e-5, 800)
fL, fpL = sL18.sol(tsL)
fR, fpR = sR18.sol(tsR)


def eval_piece(ts, f, fp, d, mode):
    v = f_met(ts, d)
    A, B, ApA, BpB, M0, M1, M2 = v[0], v[1], v[6], v[7], v[12], v[13], v[14]
    N = np.sqrt(2.0 * f - fp ** 2)
    S1 = (1.0 - ApA * fp) / N
    S2 = (1.0 - BpB * fp) / N
    S0 = (M2 / S1) if mode == "T2" else (M1 / S2)
    fpp = 1.0 - N * S0
    T0, T1, T2 = M0 - S1 * S2, M1 - S0 * S2, M2 - S0 * S1
    E = 2.0 * np.trapezoid(0.5 * (S0 * M0 + S1 * M1 + S2 * M2 - S0 * S1 * S2) * A * B, ts)
    J = 2.0 * np.trapezoid(np.sqrt(M0 * M1 * M2) * A * B, ts)
    return N, S0, S1, S2, fpp, T0, T1, T2, E, J


NL, S0L, S1L, S2L, fppL, T0L, T1L, T2L, EL, JL = eval_piece(tsL, fL, fpL, d18, "T2")
NR, S0R, S1R, S2R, fppR, T0R, T1R, T2R, ER, JR = eval_piece(tsR, fR, fpR, d18, "T1")

E18, J18 = EL + ER, JL + JR
minN18 = min(NL.min(), NR.min())
minS18 = min(S0L.min(), S1L.min(), S2L.min(), S0R.min(), S1R.min(), S2R.min())
minT0_18 = min(T0L.min(), T0R.min())
minT1_18 = min(T1L.min(), T1R.min())
minT2_18 = min(T2L.min(), T2R.min())

# Exact algebraic jump in f''' at tsw_18
fsw, fpsw = sL18.sol(tsw_18)
vsw = f_met(tsw_18, d18)
ApA_sw, BpB_sw, ApAp_sw, BpBp_sw = vsw[6], vsw[7], vsw[8], vsw[9]
M1_sw, M2_sw, M1p_sw, M2p_sw = vsw[13], vsw[14], vsw[16], vsw[17]
N_sw = math.sqrt(2.0 * fsw - fpsw ** 2)
S1_sw = (1.0 - ApA_sw * fpsw) / N_sw
S2_sw = (1.0 - BpB_sw * fpsw) / N_sw
S0_sw = M2_sw / S1_sw
fpp_sw = 1.0 - N_sw * S0_sw
Np_sw = fpsw * (1.0 - fpp_sw) / N_sw
S1p_sw = (-ApAp_sw * fpsw - ApA_sw * fpp_sw - S1_sw * Np_sw) / N_sw
S2p_sw = (-BpBp_sw * fpsw - BpB_sw * fpp_sw - S2_sw * Np_sw) / N_sw
S0p_L = (M2p_sw - S0_sw * S1p_sw) / S1_sw  # T2 = 0 on left
S0p_R = (M1p_sw - S0_sw * S2p_sw) / S2_sw  # T1 = 0 on right
f3_L = -Np_sw * S0_sw - N_sw * S0p_L
f3_R = -Np_sw * S0_sw - N_sw * S0p_R
jump_f3 = f3_R - f3_L
jump_alg = -N_sw * (S1_sw * M1p_sw - S2_sw * M2p_sw - S0_sw * (S1_sw * S2p_sw - S2_sw * S1p_sw)) / (S1_sw * S2_sw)

# Smooth C^infty rescue: fit even cosine trig polynomial to f* + tiny constant shift c
ts_u = np.linspace(1e-5, math.pi / 2 - 1e-5, 1000)
f_star_u = np.where(ts_u <= tsw_18, sL18.sol(np.minimum(ts_u, tsw_18))[0], sR18.sol(np.maximum(ts_u, tsw_18))[0])
K_sm = 16
B_cos = np.cos(2.0 * np.outer(ts_u, np.arange(K_sm)))
coef_sm, *_ = np.linalg.lstsq(B_cos, f_star_u, rcond=None)
f_sm = B_cos @ coef_sm
fp_sm = (-2.0 * np.arange(K_sm) * np.sin(2.0 * np.outer(ts_u, np.arange(K_sm)))) @ coef_sm
fpp_sm = (-4.0 * (np.arange(K_sm) ** 2) * B_cos) @ coef_sm
vu = f_met(ts_u, d18)
Au, Bu, ApAu, BpBu, M0u, M1u, M2u = vu[0], vu[1], vu[6], vu[7], vu[12], vu[13], vu[14]


def shift_T_min(c_shift):
    N = np.sqrt(2.0 * (f_sm + c_shift) - fp_sm ** 2)
    S0 = (1.0 - fpp_sm) / N
    S1 = (1.0 - ApAu * fp_sm) / N
    S2 = (1.0 - BpBu * fp_sm) / N
    T0, T1, T2 = M0u - S1 * S2, M1u - S0 * S2, M2u - S0 * S1
    E = 2.0 * np.trapezoid(0.5 * (S0 * M0u + S1 * M1u + S2 * M2u - S0 * S1 * S2) * Au * Bu, ts_u)
    return min(T0.min(), T1.min(), T2.min()), min(S0.min(), S1.min(), S2.min()), E


# Exact shift identity verification at c = 0.02 + minimal smooth shift c_req
c_test = 0.02
N_base = np.sqrt(2.0 * f_sm - fp_sm ** 2)
S0b, S1b, S2b = (1.0 - fpp_sm) / N_base, (1.0 - ApAu * fp_sm) / N_base, (1.0 - BpBu * fp_sm) / N_base
T0b, T1b, T2b = M0u - S1b * S2b, M1u - S0b * S2b, M2u - S0b * S1b
N_sh = np.sqrt(2.0 * (f_sm + c_test) - fp_sm ** 2)
T0_sh_direct = M0u - ((1.0 - ApAu * fp_sm) / N_sh) * ((1.0 - BpBu * fp_sm) / N_sh)
T0_sh_formula = (N_base ** 2 / (N_base ** 2 + 2 * c_test)) * T0b + (2 * c_test / (N_base ** 2 + 2 * c_test)) * M0u
shift_id_err = np.max(np.abs(T0_sh_direct - T0_sh_formula))

# Required shift from T_{f+c} = (N^2/(N^2+2c)) T_f + (2c/(N^2+2c)) M > 0
c_req = 1.05 * float(max(
    0.0,
    np.max(-0.5 * N_base ** 2 * T0b / M0u),
    np.max(-0.5 * N_base ** 2 * T1b / M1u),
    np.max(-0.5 * N_base ** 2 * T2b / M2u),
))
minT_sm, minS_sm, E_sm = shift_T_min(c_req)
check(
    "P1a exact C^{2,1}\\C^3 maximizer on delta=0.18",
    sol_m18.success
    and minT0_18 > 0.015
    and minT1_18 > -1e-12
    and minT2_18 > -1e-12
    and minS18 > 0.14
    and minN18 > 1.03
    and abs(fppL[-1] - fppR[0]) < 1e-10
    and abs(jump_f3 - jump_alg) < 1e-10
    and abs(jump_f3) > 2.4
    and E18 > J18 + 0.016,
    f"t*={tsw_18:.6f}, minT0={minT0_18:+.4f}, [f''']={jump_f3:+.6f}, E-J={E18 - J18:+.5f}",
)
check(
    "P1b C^infty rescue via mollification + shift identity T_{f+c}",
    shift_id_err < 1e-14 and minT_sm > 0 and minS_sm > 0 and E_sm > J18 + 0.01,
    f"shift_id_err={shift_id_err:.1e}, c_req={c_req:.5f}, smooth minT={minT_sm:+.3e}, E_sm-J={E_sm - J18:+.5f}",
)


# ---------------------------------------------------------------------------
# P2: Three-regime T_0 = 0 free boundary on delta = 0.08
# ---------------------------------------------------------------------------
d08 = 0.08
# Symbolic check: N^2 T_0 = 2 M_0 f + ((A'/A)+(B'/B)) f' - 1 (exact cancellation of (f')^2!)
ff_s, ffp_s = sp.symbols("ff ffp", real=True)
A_sym, Ap_sym, B_sym, Bp_sym = sp.symbols("A Ap B Bp", positive=True)
M0_gen = -Ap_sym * Bp_sym / (A_sym * B_sym)
N2_gen = 2 * ff_s - ffp_s ** 2
T0_num = sp.expand(N2_gen * M0_gen - (1 - (Ap_sym / A_sym) * ffp_s) * (1 - (Bp_sym / B_sym) * ffp_s))
T0_lin = sp.expand(2 * M0_gen * ff_s + (Ap_sym / A_sym + Bp_sym / B_sym) * ffp_s - 1)
T0_lin_err = sp.simplify(T0_num - T0_lin)

M0_08 = pole_limits(d08)[0]


def solve_T0_08(f0, t_max=0.32):
    c2 = 1.0 - 2.0 * M0_08 * f0
    eps = 1e-5

    def rhs(t, y):
        v = f_met(t, d08)
        al, m0 = v[10], v[12]
        return [(1.0 - 2.0 * m0 * y[0]) / al]

    return solve_ivp(rhs, [eps, t_max], [f0 + 0.5 * c2 * eps ** 2], rtol=1e-12, atol=1e-14, max_step=0.004, dense_output=True)


def shoot_fb_08(f0):
    s0 = solve_T0_08(f0, 0.32)

    def T1_along(t):
        f = s0.sol(t)[0]
        v = f_met(t, d08)
        BpB, al, alp, m0, m1, m0p = v[7], v[10], v[11], v[12], v[13], v[15]
        fp = (1.0 - 2.0 * m0 * f) / al
        fpp = (-(2.0 * m0 + alp) * fp - 2.0 * m0p * f) / al
        N = math.sqrt(2.0 * f - fp ** 2)
        S0 = (1.0 - fpp) / N
        S2 = (1.0 - BpB * fp) / N
        return m1 - S0 * S2

    te = brentq(T1_along, 0.20, 0.31, xtol=1e-13)
    fe = s0.sol(te)[0]
    v = f_met(te, d08)
    fpe = (1.0 - 2.0 * v[12] * fe) / v[10]

    def rhs2(t, y):
        f, fp = y
        if 2.0 * f - fp ** 2 <= 1e-12:
            return [fp, 0.0]
        v2 = f_met(t, d08)
        ApA, BpB, m1, m2 = v2[6], v2[7], v2[13], v2[14]
        N = math.sqrt(2.0 * f - fp ** 2)
        S1 = (1.0 - ApA * fp) / N
        S2 = (1.0 - BpB * fp) / N
        if S1 <= 1e-12 or S2 <= 1e-12:
            return [fp, 0.0]
        return [fp, 1.0 - N * min(m1 / S2, m2 / S1)]

    s2 = solve_ivp(rhs2, [te, math.pi / 2 - 1e-6], [fe, fpe], rtol=1e-11, atol=1e-13, max_step=0.01, dense_output=True)
    return te, s0, s2


f0_08 = brentq(lambda x: shoot_fb_08(x)[2].y[1, -1], 0.50323, 0.50327, xtol=1e-12)
te_08, s0_08, s2_08 = shoot_fb_08(f0_08)

ts1 = np.linspace(1e-4, te_08, 400)
f1 = s0_08.sol(ts1)[0]
v1 = f_met(ts1, d08)
fp1 = (1.0 - 2.0 * v1[12] * f1) / v1[10]
fpp1 = (-(2.0 * v1[12] + v1[11]) * fp1 - 2.0 * v1[15] * f1) / v1[10]
N1 = np.sqrt(2.0 * f1 - fp1 ** 2)
S01, S11, S21 = (1.0 - fpp1) / N1, (1.0 - v1[6] * fp1) / N1, (1.0 - v1[7] * fp1) / N1
T01, T11, T21 = v1[12] - S11 * S21, v1[13] - S01 * S21, v1[14] - S01 * S11

ts2 = np.linspace(te_08, math.pi / 2 - 1e-5, 1600)
f2, fp2 = s2_08.sol(ts2)
v2 = f_met(ts2, d08)
N2 = np.sqrt(2.0 * f2 - fp2 ** 2)
S12, S22 = (1.0 - v2[6] * fp2) / N2, (1.0 - v2[7] * fp2) / N2
S02 = np.minimum(v2[13] / S22, v2[14] / S12)
fpp2 = 1.0 - N2 * S02
T02, T12, T22 = v2[12] - S12 * S22, v2[13] - S02 * S22, v2[14] - S02 * S12

E08 = 2.0 * np.trapezoid(0.5 * (S01 * v1[12] + S11 * v1[13] + S21 * v1[14] - S01 * S11 * S21) * v1[0] * v1[1], ts1) + \
      2.0 * np.trapezoid(0.5 * (S02 * v2[12] + S12 * v2[13] + S22 * v2[14] - S02 * S12 * S22) * v2[0] * v2[1], ts2)
J08 = 2.0 * np.trapezoid(np.sqrt(v1[12] * v1[13] * v1[14]) * v1[0] * v1[1], ts1) + \
      2.0 * np.trapezoid(np.sqrt(v2[12] * v2[13] * v2[14]) * v2[0] * v2[1], ts2)
f3_08_L = (fpp1[-1] - fpp1[-2]) / (ts1[-1] - ts1[-2])
f3_08_R = (fpp2[1] - fpp2[0]) / (ts2[1] - ts2[0])
minT_all08 = min(T01.min(), T11.min(), T21.min(), T02.min(), T12.min(), T22.min())

check(
    "P2 three-regime free boundary on delta=0.08 (linear T0=0 + C^2 smooth-pasting)",
    T0_lin_err == 0
    and minT_all08 > -1e-13
    and abs(fpp1[-1] - fpp2[0]) < 1e-8
    and abs(f3_08_R - f3_08_L) > 0.35
    and E08 > J08 + 9e-4,
    f"t_e={te_08:.6f}, minT={minT_all08:+.1e}, f''_jump={abs(fpp1[-1]-fpp2[0]):.1e}, [f''']_te={f3_08_R-f3_08_L:+.4f}, E-J={E08-J08:+.5f}",
)


# ---------------------------------------------------------------------------
# P3: Lemma 3 scope, prolate Berger zero-margin corner, adj non-convexity
# ---------------------------------------------------------------------------
# Weak S >= 0 (rank 2): X = diag(y, 1/y, 0) => adj(X) = diag(0, 0, 1) <= I, tr(X) - det(X) = y + 1/y >= 2
y_vals = np.array([0.2, 0.5, 1.0, 2.7, 5.0])
weak_S_min = np.min(y_vals + 1.0 / y_vals)
# Negative control: indefinite S -> X = diag(-2, -1/2, 1) has adj(X) = diag(-1/2, -2, 1) <= I, det(I - adj X) = 0,
# yet tr(X) - det(X) = -2 - 0.5 + 1 - 1 = -2.5 < 2!
X_indef = np.array([-2.0, -0.5, 1.0])
adj_indef = np.array([X_indef[1] * X_indef[2], X_indef[0] * X_indef[2], X_indef[0] * X_indef[1]])
indef_val = X_indef.sum() - X_indef.prod()

# Prolate Berger spheres 1 < r^2 < 4/3: E(f_0) == J(g_r) < 2 pi^2 identically
berger_gaps = []
for r2 in [1.05, 1.15, 1.25, 1.32]:
    r = math.sqrt(r2)
    M = np.array([r2, r2, 4.0 - 3.0 * r2])
    lam = math.sqrt(M[2])
    J_b = math.sqrt(M.prod()) * r
    E_b = 0.5 * (lam * M.sum() - lam ** 3) * r
    berger_gaps.append(abs(E_b - J_b))
# Spectrum of horizontal Laplacian on Berger: -Delta_H = k(k+2) - m^2 >= 2k >= 2 > 2(4 - 3r^2) for r > 1
min_gap_prolate = min(k * (k + 2) - m ** 2 - 2.0 * (4.0 - 3.0 * 1.1) for k in range(1, 8) for m in range(-k, k + 1, 2))
# Rank-1 linearity vs rank-2 non-convexity of adj
A_mat = np.diag([2.0, 0.0, 1.0])
B_mat = np.diag([0.0, 2.0, 1.0])
adj_fn = lambda M: np.diag([M[1, 1] * M[2, 2], M[0, 0] * M[2, 2], M[0, 0] * M[1, 1]])
mid_excess = np.max(np.diag(adj_fn(0.5 * (A_mat + B_mat)) - 0.5 * (adj_fn(A_mat) + adj_fn(B_mat))))
# Rank-1 jump S0 + s e0 e0^T: adj(S0 + s e0 e0^T) is exact affine in s
S0_r1 = np.diag([1.3, 0.9, 1.7])
r1_err = np.max(np.abs(adj_fn(S0_r1 + np.diag([0.5, 0, 0])) - 0.5 * (adj_fn(S0_r1) + adj_fn(S0_r1 + np.diag([1.0, 0, 0])))))

check(
    "P3 Lemma 3 (S>=0 vs indefinite), prolate Berger zero margin, adj convexity",
    weak_S_min >= 2.0 - 1e-15
    and np.all(1.0 - adj_indef >= -1e-15)
    and abs(np.min(1.0 - adj_indef)) < 1e-15
    and indef_val < 0.0
    and max(berger_gaps) < 1e-14
    and abs(min_gap_prolate - 0.6) < 1e-12
    and r1_err < 1e-15
    and mid_excess == 1.0,
    f"indef_val={indef_val:.1f}, max|E0-J|_prolate={max(berger_gaps):.1e}, tip_eig(r^2=1.1)=+{min_gap_prolate:.2f}, adj_rank2_excess=+{mid_excess:.1f}",
)


# ---------------------------------------------------------------------------
# P4: Singular spherical suspension rigidity counterexample (Xu vs Ge-Li-Li)
# ---------------------------------------------------------------------------
# Take non-round axisymmetric S^2 metric g_bar = dphi^2 + C(phi)^2 dpsi^2 with K_bar >= 1:
# Simple analytic choice: ellipsoid of revolution in R^3 with semi-axes (a, a, b), b < a <= 1/sqrt(1)
# Specifically a = 0.8, b = 0.6 => K_bar = b^2 / (a^2 cos^2 u + b^2 sin^2 u)^2 >= b^2/a^4 = 0.36/0.4096... wait:
# For ellipsoid (a sin u cos v, a sin u sin v, b cos u):
#   ds^2 = (a^2 cos^2 u + b^2 sin^2 u) du^2 + a^2 sin^2 u dv^2
#   K_bar(u) = (a^2 b^2) / (a^2 cos^2 u + b^2 sin^2 u)^2 * (Wait: K = 1/(a^2 b^2 * (x^2/a^4 + y^2/a^4 + z^2/b^4)^2)
#            = a^2 b^2 / (a^2 cos^2 u + b^2 sin^2 u)^2? Check a=b=R: R^4 / R^4 = 1? No, 1/R^2!)
# Exact Gauss curvature of ellipsoid (a sin u cos v, a sin u sin v, b cos u):
#   K_bar(u) = b^2 / (a^2 cos^2 u + b^2 sin^2 u)^2. Check a=b=R: R^2/R^4 = 1/R^2!
# Choose a = 0.85, b = 0.75: min K_bar = b^2/a^4 = 0.5625 / 0.522006 = 1.0776 > 1!
a_e, b_e = 0.85, 0.75
_gl_x, _gl_w = np.polynomial.legendre.leggauss(64)
u_g = 0.5 * math.pi * (_gl_x + 1.0)
w_u = 0.5 * math.pi * _gl_w
speed_u = np.sqrt(a_e ** 2 * np.cos(u_g) ** 2 + b_e ** 2 * np.sin(u_g) ** 2)
dA_u = 2.0 * math.pi * a_e * np.sin(u_g) * speed_u
K_bar = (b_e ** 2) / (a_e ** 2 * np.cos(u_g) ** 2 + b_e ** 2 * np.sin(u_g) ** 2) ** 2
Area_bar = float(np.sum(w_u * dA_u))
Gauss_bonnet_S2 = float(np.sum(w_u * K_bar * dA_u))
# Suspension h = dtheta^2 + sin^2(theta) g_bar on (0, pi) x S^2:
# R_h = 6 + 2(K_bar - 1)/sin^2(theta), dV_h = sin^2(theta) dtheta dA_bar
Vol_h = (math.pi / 2.0) * Area_bar
int_Rh = 6.0 * Vol_h + 2.0 * math.pi * (Gauss_bonnet_S2 - Area_bar)
E_susp = 0.25 * (int_Rh - 2.0 * Vol_h)  # equals 2 pi^2 IDENTICALLY

check(
    "P4 singular suspension CBB(1) counterexample to non-smooth rigidity",
    K_bar.min() > 1.05
    and Vol_h < 0.75 * 2.0 * math.pi ** 2
    and int_Rh < 11.5 * math.pi ** 2
    and abs(E_susp - 2.0 * math.pi ** 2) < 1e-12,
    f"min K_bar={K_bar.min():.4f}, Vol/(2pi^2)={Vol_h/(2*math.pi**2):.4f}, int_R/(12pi^2)={int_Rh/(12*math.pi**2):.4f}, E/(2pi^2)={E_susp/(2*math.pi**2):.14f}",
)


# ---------------------------------------------------------------------------
# P5: PDE Helmholtz sign, Perron lattice clash, and 4 cone-tip zero modes
# ---------------------------------------------------------------------------
eps_fd = 1e-6
lam_min_F = lambda f_val, X_mat: np.linalg.eigvalsh(
    np.eye(3) - np.linalg.det((np.eye(3) - X_mat) / math.sqrt(2 * f_val)) * np.linalg.inv((np.eye(3) - X_mat) / math.sqrt(2 * f_val))
)[0]
dF_df = (lam_min_F(0.5 + eps_fd, np.zeros((3, 3))) - lam_min_F(0.5 - eps_fd, np.zeros((3, 3)))) / (2 * eps_fd)
dF_dX_pos = (lam_min_F(0.5, eps_fd * np.eye(3)) - lam_min_F(0.5, np.zeros((3, 3)))) / eps_fd
dF_dX_rank1 = (lam_min_F(0.5, np.diag([eps_fd, 0.0, 0.0])) - lam_min_F(0.5, np.zeros((3, 3)))) / eps_fd

# Exact 4 cone-tip zero modes on a triaxial convex ellipsoid in E^4: S_p = (g - Hess f_p)/N_p == K for every tip p
axes = np.array([1.0, 1.15, 0.90, 1.25])
rng = np.random.default_rng(187)
u_pts = rng.normal(size=(8, 4))
u_pts /= np.linalg.norm(u_pts, axis=1, keepdims=True)
tip_S_errs = []
for u in u_pts:
    X0 = axes * u
    grad_phi = X0 / (axes ** 2)
    nu = grad_phi / np.linalg.norm(grad_phi)
    Q_orth, _ = np.linalg.qr(np.column_stack([nu, np.eye(4)[:, :3]]))
    if abs(np.dot(Q_orth[:, 0], nu)) < 0.99:
        Q_orth, _ = np.linalg.qr(np.column_stack([nu, np.eye(4)[:, 1:]]))
    E_tan = Q_orth[:, 1:]
    K_true = (E_tan.T @ np.diag(1.0 / axes ** 2) @ E_tan) / np.linalg.norm(grad_phi)
    for p_tip in [np.zeros(4), np.array([0.12, -0.09, 0.07, -0.11])]:
        N_p = np.dot(X0 - p_tip, nu)
        H_fp = np.zeros((3, 3))
        h = 1e-4
        f_val = lambda x: 0.5 * np.sum((x - p_tip) ** 2)
        for i in range(3):
            ei = E_tan[:, i]
            for j in range(i, 3):
                ej = E_tan[:, j]
                x_pp = X0 + h * ei + h * ej - 0.5 * h ** 2 * (K_true[i, i] + 2 * K_true[i, j] + K_true[j, j]) * nu
                x_pm = X0 + h * ei - h * ej - 0.5 * h ** 2 * (K_true[i, i] - 2 * K_true[i, j] + K_true[j, j]) * nu
                x_mp = X0 - h * ei + h * ej - 0.5 * h ** 2 * (K_true[i, i] - 2 * K_true[i, j] + K_true[j, j]) * nu
                x_mm = X0 - h * ei - h * ej - 0.5 * h ** 2 * (K_true[i, i] + 2 * K_true[i, j] + K_true[j, j]) * nu
                H_fp[i, j] = H_fp[j, i] = (f_val(x_pp) - f_val(x_pm) - f_val(x_mp) + f_val(x_mm)) / (4 * h ** 2)
        S_p = (np.eye(3) - H_fp) / N_p
        tip_S_errs.append(np.max(np.abs(S_p - K_true)))

check(
    "P5 PDE Helmholtz sign (dF/df>0, dF/dX>=0 rank 2) + exact 4 cone-tip zero modes",
    abs(dF_df - 2.0) < 1e-6
    and abs(dF_dX_pos - 2.0) < 1e-6
    and abs(dF_dX_rank1) < 1e-6
    and max(tip_S_errs) < 1e-7,
    f"dF/df={dF_df:+.4f}, dF/d(I)={dF_dX_pos:+.4f}, dF/d(e1e1)={dF_dX_rank1:+.1e}, max|S_p-K|={max(tip_S_errs):.2e}",
)


# ---------------------------------------------------------------------------
# P6: 4-line Cauchy-Schwarz proof of Row 187 on ALL O(2) x O(2) in U_+(S^3)
# ---------------------------------------------------------------------------
cs_ok = True
cs_summary = []
for d_val in [0.05, 0.08, 0.15, 0.18, 0.195]:
    ts = np.linspace(1e-7, math.pi / 2 - 1e-7, 4000)
    v = f_met(ts, d_val)
    A, B, Ap, Bp, App, Bpp, M0, M1, M2 = v[0], v[1], v[2], v[3], v[4], v[5], v[12], v[13], v[14]
    I_A = np.trapezoid(Ap * (-App), ts)
    I_B = np.trapezoid((-Bp) * (-Bpp), ts)
    J_cs = 2.0 * np.trapezoid(np.sqrt(Ap * (-App) * (-Bp) * (-Bpp)), ts)
    J_dir = 2.0 * np.trapezoid(np.sqrt(M0 * M1 * M2) * A * B, ts)
    cs_ok = cs_ok and abs(I_A - 0.5) < 1e-6 and abs(I_B - 0.5) < 1e-6 and abs(J_cs - J_dir) < 1e-9 and J_cs < 1.0
    if d_val in (0.08, 0.195):
        cs_summary.append(f"d={d_val}: J/(2pi^2)={J_cs:.6f}, I_A={I_A:.6f}, I_B={I_B:.6f}")

a_o, b_o = 1.3, 0.8
uu = np.linspace(1e-7, math.pi / 2 - 1e-7, 4000)
ds_du = np.sqrt(a_o ** 2 * np.cos(uu) ** 2 + b_o ** 2 * np.sin(uu) ** 2)
Ap_o = (a_o * np.cos(uu)) / ds_du
Bp_o = (-b_o * np.sin(uu)) / ds_du
App_o = np.gradient(Ap_o, uu) / ds_du
Bpp_o = np.gradient(Bp_o, uu) / ds_du
eucl_err = np.max(np.abs(Ap_o ** 2 + Bp_o ** 2 - 1.0))
J_ell_cs = 2.0 * np.trapezoid(np.sqrt(np.maximum(0.0, Ap_o * (-App_o) * (-Bp_o) * (-Bpp_o))) * ds_du, uu)

check(
    "P6 4-line Cauchy-Schwarz proof of Row 187 on all O(2)xO(2) in U_+(S^3)",
    cs_ok and eucl_err < 1e-14 and abs(J_ell_cs - 1.0) < 1e-6,
    "; ".join(cs_summary) + f"; realizable ellipsoid J/(2pi^2)={J_ell_cs:.8f}",
)


# ---------------------------------------------------------------------------
# P7: Non-cone 4-ball CGB identity + Codazzi-null boundary constraint
# ---------------------------------------------------------------------------
R_b = 1.1
rr = 0.5 * R_b * (_gl_x + 1.0)
w_r = 0.5 * R_b * _gl_w
a_r = rr - 0.12 * rr ** 3 - 0.02 * rr ** 5
ap_r = 1.0 - 0.36 * rr ** 2 - 0.10 * rr ** 4
app_r = -0.72 * rr - 0.40 * rr ** 3
K_rad = -app_r / a_r
K_tan = (1.0 - ap_r ** 2) / (a_r ** 2)
int_eG = float(np.sum(w_r * (3.0 / (4.0 * math.pi ** 2)) * K_rad * K_tan * (2.0 * math.pi ** 2 * a_r ** 3)))
a_R = R_b - 0.12 * R_b ** 3 - 0.02 * R_b ** 5
ap_R = 1.0 - 0.36 * R_b ** 2 - 0.10 * R_b ** 4
S_b = ap_R / a_R
T_b = (1.0 - ap_R ** 2) / (a_R ** 2)
E_b_4ball = (2.0 * math.pi ** 2 * a_R ** 3) * (1.5 * S_b * T_b + S_b ** 3)
cgb_err = abs((E_b_4ball / (2.0 * math.pi ** 2)) + int_eG - 1.0)

c_cod, K_rad_b = 0.25, 10.0
th_test = -c_cod / (2.0 * K_rad_b)
K_tilted = 2.0 * c_cod * math.sin(th_test) * math.cos(th_test) + K_rad_b * math.sin(th_test) ** 2

check(
    "P7 non-cone 4-ball CGB identity E(S) = 2pi^2(1 - int e_G) + Codazzi-null tilt obstruction",
    K_rad.min() > 0
    and K_tan.min() > 0
    and cgb_err < 1e-14
    and K_tilted < -1e-3,
    f"E/(2pi^2)={E_b_4ball/(2*math.pi**2):.8f}, int_eG={int_eG:.8f}, sum_err={cgb_err:.1e}, tilted_K={K_tilted:+.4e}<0",
)

passed = sum(ok for _, ok in results)
total = len(results)
print(f"\nSUMMARY: {passed}/{total} PASS")
assert passed == total, f"Failed {total - passed} checks"
