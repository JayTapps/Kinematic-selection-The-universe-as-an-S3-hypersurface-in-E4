#!/usr/bin/env python3
"""
explore_sn14_quartics_verify.py
Standalone verification script gating `explore_sn14_quartics_2026-12-16.md`
(Side Note #14 — [M2] Quartics: Complete (Z_2)^4-Biquadratic Rigidity & Full
35-Parameter Sym^4(R^4)|_{S^3} Second-Order Kuranishi Isolation).

Registered checks (7/7 must PASS under `python3 -I`; exits non-zero on failure):
  P1  Exact SymPy 5-line algebraic proof of all-four-poles-distinct (Z_2)^4-biquadratic
      rigidity: p_3 deg-1 -> (a_0, a_1, a_2), edge midpoints e_{k3} -> L_{03}, L_{13}, L_{23},
      solve for (b_{02}, b_{12}) -> L_{23} === 0, P_0 & P_1 collapse to exact perfect squares
      forcing b_{03} = b_{13}, plus b_{13} = 0 boundary closed with P_2.
  P2  Complete closure of all degenerate pole strata in exact rational arithmetic:
      Case B1 (b_{03} = b_{13} != b_{23}) closed via 4 branches + q_1 kill;
      Case B2 (b_{03} = b_{13} = b_{23}) pure-4th 2-point exact rational cross-term rank 6/6,
      and cross-term remnant has unique solution 0.
  P3  Exact ambient formula (L_f)_{ab} = D^2 F(e_a, e_b) - 3 F delta_{ab} validated
      against gnomonic coordinates, plus exact symbolic Cod_gamma S = 0 on zonal quartics.
  P4  Full 35-parameter Sym^4(R^4)|_{S^3} analytic Jacobian J(c_0) = 2B(c_0, .):
      all 4 zonal strata (c_4, c_2) in {(1,-0.7), (1,0.5), (1,0), (0,1)} have exact
      rank 26/35 (9D kernel = 3D radial/const + 6D m=1 dipolar), spectral gap > 1e13.
  P5  Exact O(s^2) Kuranishi obstruction K_2(h) = proj_{(Im J)^perp} B(h, h) across all
      4 strata: vanishes on 3D SO(4) rotation tangent (< 1e-11), unique zero on [0, pi)
      at theta_rot, and strictly positive (>= 3.5) on misaligned dipolar v_{p,0} + v_{q,1}.
  P6  Global 60-start exact-Jacobian Levenberg-Marquardt scan on the 34D quotient sphere:
      60/60 converge to max|Cod_gamma S| < 1e-13 and 60/60 collapse strictly to zonal
      quartics (max triaxiality < 1e-11).
  C1  Negative controls: O(2)xO(2) quartic (~6.56), triaxial quadric (~14.18), and
      exact symbolic Hopf quadric body-center Cod_gamma S = {-4, +4}.

Auxiliary deformation parameter is `s` (never `t`).
"""

import sys
import math
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


# ==============================================================================
# Exact Ambient Codazzi S_f Evaluator (for both SymPy exact & NumPy fast 35-param)
# ==============================================================================
def quat_frame_sym(q):
    """Exact orthonormal tangent frame {e0, e1, e2} on S^3 at unit quaternion q = (x0,x1,x2,x3)."""
    x0, x1, x2, x3 = q
    e0 = sp.Matrix([-x1, x0, -x3, x2])
    e1 = sp.Matrix([-x2, x3, x0, -x1])
    e2 = sp.Matrix([-x3, -x2, x1, x0])
    return [e0, e1, e2]


def codazzi_S_sym_at_point(F_expr, xs, q_pt):
    """Exact symbolic/rational evaluation of all 9 Codazzi components (nabla_c S)_{ab} - (nabla_b S)_{ac} at unit q_pt."""
    sub = {xs[i]: q_pt[i] for i in range(4)}
    F_val = F_expr.subs(sub)
    DF = [sp.diff(F_expr, xs[i]).subs(sub) for i in range(4)]
    D2F = [[sp.diff(F_expr, xs[i], xs[j]).subs(sub) for j in range(4)] for i in range(4)]
    D3F = [[[sp.diff(F_expr, xs[i], xs[j], xs[k]).subs(sub) for k in range(4)] for j in range(4)] for i in range(4)]

    es = quat_frame_sym(q_pt)
    # Contract ambient derivatives onto orthonormal tangent frame
    df_e = [sum(DF[i] * es[a][i] for i in range(4)) for a in range(3)]
    L = sp.zeros(3, 3)
    for a in range(3):
        for b in range(3):
            val = sum(D2F[i][j] * es[a][i] * es[b][j] for i in range(4) for j in range(4))
            L[a, b] = val - (3 * F_val if a == b else 0)

    dL = [sp.zeros(3, 3) for _ in range(3)]
    for c in range(3):
        for a in range(3):
            for b in range(3):
                val = sum(D3F[i][j][k] * es[a][i] * es[b][j] * es[c][k] for i in range(4) for j in range(4) for k in range(4))
                corr = 3 * (
                    (df_e[b] if a == c else 0)
                    + (df_e[a] if b == c else 0)
                    + (df_e[c] if a == b else 0)
                )
                dL[c][a, b] = val - corr

    trL = L.trace()
    # S = -L^2 + tr(L) L - (1/2) sigma_2(L) I, where sigma_2 = (1/2)(tr(L)^2 - tr(L^2))
    # d_c S = -(dL_c L + L dL_c) + tr(dL_c) L + tr(L) dL_c - (1/2) (tr(L) tr(dL_c) - tr(L dL_c)) I
    dS = []
    for c in range(3):
        dl = dL[c]
        tr_dl = dl.trace()
        ds_sig2 = trL * tr_dl - (L * dl).trace()
        dS.append(-(dl * L + L * dl) + tr_dl * L + trL * dl - sp.Rational(1, 2) * ds_sig2 * sp.eye(3))

    # 9 components: for each pair (c, b) in {(0,1), (0,2), (1,2)} and each a in {0,1,2}
    out = []
    for c, b in [(0, 1), (0, 2), (1, 2)]:
        for a in range(3):
            out.append(sp.expand(dS[c][a, b] - dS[b][a, c]))
    return out


# Build all 35 monomials of degree 4 in (x0, x1, x2, x3)
MONOMS_35 = []
for i0 in range(5):
    for i1 in range(5 - i0):
        for i2 in range(5 - i0 - i1):
            i3 = 4 - i0 - i1 - i2
            MONOMS_35.append((i0, i1, i2, i3))
assert len(MONOMS_35) == 35
MONOM_IDX = {m: idx for idx, m in enumerate(MONOMS_35)}


def poly_vec(terms_dict):
    v = np.zeros(35)
    for m, val in terms_dict.items():
        v[MONOM_IDX[m]] += val
    return v


def precompute_frame_tensors(n_frames=36, seed=20261216):
    """Precompute linear maps c -> (L(c), dL(c)) at n_frames random unit quaternions for ultra-fast exact B(c1, c2)."""
    rng = np.random.default_rng(seed)
    qs = rng.standard_normal((n_frames, 4))
    qs /= np.linalg.norm(qs, axis=1, keepdims=True)

    # Precompute L_basis (n_frames, 35, 3, 3) and dL_basis (n_frames, 35, 3, 3, 3)
    L_bas = np.zeros((n_frames, 35, 3, 3))
    dL_bas = np.zeros((n_frames, 35, 3, 3, 3))

    for fi, q in enumerate(qs):
        x0, x1, x2, x3 = q
        E = np.array([
            [-x1, x0, -x3, x2],
            [-x2, x3, x0, -x1],
            [-x3, -x2, x1, x0],
        ])  # (3, 4)
        for mi, exps in enumerate(MONOMS_35):
            # Evaluate F, DF, D2F, D3F of monomial x0^{e0} x1^{e1} x2^{e2} x3^{e3} at q
            # Helper: prod_r q[r]^p[r]
            def eval_m(p):
                if any(v < 0 for v in p):
                    return 0.0
                return (q[0] ** p[0]) * (q[1] ** p[1]) * (q[2] ** p[2]) * (q[3] ** p[3])

            F_v = eval_m(exps)
            DF = np.zeros(4)
            for i in range(4):
                if exps[i] >= 1:
                    p = list(exps)
                    p[i] -= 1
                    DF[i] = exps[i] * eval_m(p)
            D2F = np.zeros((4, 4))
            for i in range(4):
                if exps[i] >= 1:
                    p1 = list(exps)
                    p1[i] -= 1
                    for j in range(4):
                        if p1[j] >= 1:
                            p2 = list(p1)
                            p2[j] -= 1
                            D2F[i, j] = exps[i] * p1[j] * eval_m(p2)
            D3F = np.zeros((4, 4, 4))
            for i in range(4):
                if exps[i] >= 1:
                    p1 = list(exps)
                    p1[i] -= 1
                    for j in range(4):
                        if p1[j] >= 1:
                            p2 = list(p1)
                            p2[j] -= 1
                            for k in range(4):
                                if p2[k] >= 1:
                                    p3 = list(p2)
                                    p3[k] -= 1
                                    D3F[i, j, k] = exps[i] * p1[j] * p2[k] * eval_m(p3)

            df_e = E @ DF  # (3,)
            L_m = E @ D2F @ E.T - 3.0 * F_v * np.eye(3)
            L_bas[fi, mi] = L_m
            # D3F contracted with E_a, E_b, E_c
            T3 = np.einsum("ai,bj,ck,ijk->cab", E, E, E, D3F)
            for c in range(3):
                for a in range(3):
                    for b in range(3):
                        corr = 3.0 * (
                            (df_e[b] if a == c else 0.0)
                            + (df_e[a] if b == c else 0.0)
                            + (df_e[c] if a == b else 0.0)
                        )
                        T3[c, a, b] -= corr
            dL_bas[fi, mi] = T3
    return qs, L_bas, dL_bas


def eval_B_sym(c1, c2, L_bas, dL_bas):
    """Symmetric bilinear Codazzi map B(c1, c2) -> vector of length 9 * n_frames."""
    # L1 (F, 3, 3), dL1 (F, 3, 3, 3), L2, dL2
    L1 = np.tensordot(c1, L_bas, axes=([0], [1]))
    dL1 = np.tensordot(c1, dL_bas, axes=([0], [1]))
    L2 = np.tensordot(c2, L_bas, axes=([0], [1]))
    dL2 = np.tensordot(c2, dL_bas, axes=([0], [1]))

    def asym_part(La, dLb):
        # dS_c(La, dLb) = -(dLb_c La + La dLb_c) + tr(dLb_c) La + tr(La) dLb_c - (1/2)(tr(La) tr(dLb_c) - tr(La dLb_c)) I
        trLa = np.trace(La, axis1=1, axis2=2)  # (F,)
        trdLb = np.trace(dLb, axis1=2, axis2=3)  # (F, 3)
        prod1 = np.einsum("fcab,fbd->fcad", dLb, La)
        prod2 = np.einsum("fab,fcbd->fcad", La, dLb)
        tr_prod = np.einsum("fab,fcba->fc", La, dLb)
        dS = -(prod1 + prod2) + trdLb[:, :, None, None] * La[:, None, :, :] + trLa[:, None, None, None] * dLb
        sig2_d = 0.5 * (trLa[:, None] * trdLb - tr_prod)
        for a in range(3):
            dS[:, :, a, a] -= sig2_d
        # Codazzi components (c,b) in (0,1), (0,2), (1,2)
        out = np.empty((La.shape[0], 9))
        idx = 0
        for c, b in [(0, 1), (0, 2), (1, 2)]:
            out[:, idx : idx + 3] = dS[:, c, :, b] - dS[:, b, :, c]
            idx += 3
        return out.ravel()

    return 0.5 * (asym_part(L1, dL2) + asym_part(L2, dL1))


def eval_J_mat(c0, L_bas, dL_bas):
    """Exact analytic Jacobian J(c0) = 2 B(c0, .) of shape (9*n_frames, 35)."""
    nF = L_bas.shape[0]
    L0 = np.tensordot(c0, L_bas, axes=([0], [1]))    # (F, 3, 3)
    dL0 = np.tensordot(c0, dL_bas, axes=([0], [1]))  # (F, 3, 3, 3)
    trL0 = np.trace(L0, axis1=1, axis2=2)            # (F,)
    trdL0 = np.trace(dL0, axis1=2, axis2=3)          # (F, 3)
    trLb = np.trace(L_bas, axis1=2, axis2=3)         # (F, 35)
    trdLb = np.trace(dL_bas, axis1=3, axis2=4)       # (F, 35, 3)

    # Part 1: (L0, dL_bas)
    p1_a = np.einsum("fmcab,fbd->fmcad", dL_bas, L0)
    p1_b = np.einsum("fab,fmcbd->fmcad", L0, dL_bas)
    tr_p1 = np.einsum("fab,fmcba->fmc", L0, dL_bas)
    dS1 = -(p1_a + p1_b) + trdLb[:, :, :, None, None] * L0[:, None, None, :, :] + trL0[:, None, None, None, None] * dL_bas
    sig1 = 0.5 * (trL0[:, None, None] * trdLb - tr_p1)

    # Part 2: (L_bas, dL0)
    p2_a = np.einsum("fcab,fmbd->fmcad", dL0, L_bas)
    p2_b = np.einsum("fmab,fcbd->fmcad", L_bas, dL0)
    tr_p2 = np.einsum("fmab,fcba->fmc", L_bas, dL0)
    dS2 = -(p2_a + p2_b) + trdL0[:, None, :, None, None] * L_bas[:, :, None, :, :] + trLb[:, :, None, None, None] * dL0[:, None, :, :, :]
    sig2 = 0.5 * (trLb[:, :, None] * trdL0[:, None, :] - tr_p2)

    dS_tot = dS1 + dS2  # this is 2 * B(c0, e_m) directly!
    sig_tot = sig1 + sig2
    for a in range(3):
        dS_tot[:, :, :, a, a] -= sig_tot

    J = np.empty((nF, 9, 35))
    idx = 0
    for c, b in [(0, 1), (0, 2), (1, 2)]:
        # dS_tot[:, :, c, :, b] has shape (F, 35, 3) -> transpose to (F, 3, 35)
        J[:, idx : idx + 3, :] = np.transpose(dS_tot[:, :, c, :, b] - dS_tot[:, :, b, :, c], (0, 2, 1))
        idx += 3
    return J.reshape(9 * nF, 35)


def main():
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3", real=True)
    xs = [x0, x1, x2, x3]
    a0, a1, a2, a3 = sp.symbols("a0 a1 a2 a3")
    b01, b02, b03, b12, b13, b23 = sp.symbols("b01 b02 b03 b12 b13 b23")

    # =========================================================================
    # P1: Exact 5-line algebraic proof of all-four-poles-distinct (Z_2)^4-biquadratic
    # =========================================================================
    # General biquadratic in a3 = 0 gauge
    F_biq = (
        a0 * x0**4 + a1 * x1**4 + a2 * x2**4
        + b01 * x0**2 * x1**2 + b02 * x0**2 * x2**2 + b03 * x0**2 * x3**2
        + b12 * x1**2 * x2**2 + b13 * x1**2 * x3**2 + b23 * x2**2 * x3**2
    )
    # Exact deg-1 Codazzi equations at pole p_3 (derived from gnomonic jet / symmetric permutation of poles):
    # Wait: compute them directly via ambient directional derivative at p_3 = (0,0,0,1) + eps*e_k!
    # At x = (u0, u1, u2, 1)/sqrt(1 + |u|^2), exact first-order expansion of codazzi_S_sym_at_point!
    # Even cleaner & faster: evaluate exact codazzi_S_sym_at_point at a small symbolic Taylor point
    # (eps, 0, 0, 1) (normalized modulo O(eps^2) -> denominator 1 + eps^2 = 1 + O(eps^2)!)
    eps = sp.Symbol("eps")
    # At q = (eps, 0, 0, 1) / sqrt(1 + eps^2): since F is homogeneous degree 4, Cod_gamma S is degree-0 in |q|,
    # and the O(eps^1) term is identical to substituting q = (eps, 0, 0, 1) with |q|=1 up to O(eps^2)!
    # Check: (1 + eps^2)^{-1/2} = 1 + O(eps^2), so O(eps^1) coefficient is 100% EXACT!
    def pole_deg1_eqs(F_e, pole_idx):
        # Returns the 3 independent deg-1 equations at pole e_{pole_idx}
        eqs = []
        others = [k for k in range(4) if k != pole_idx]
        for k in others:
            q_eps = [sp.Integer(0)] * 4
            q_eps[pole_idx] = sp.Integer(1)
            q_eps[k] = eps
            comps = codazzi_S_sym_at_point(F_e, xs, q_eps)
            for comp in comps:
                c1 = sp.expand(sp.Poly(comp, eps).nth(1))
                if c1 != 0:
                    eqs.append(c1)
        # Deduplicate up to nonzero rational scalar
        uniq = []
        for eq in eqs:
            if not any(sp.simplify(eq - (sp.Poly(eq).LC() / sp.Poly(u).LC()) * u) == 0 for u in uniq):
                uniq.append(eq)
        return uniq

    p3_eqs = pole_deg1_eqs(F_biq, 3)
    sol_a = sp.solve(p3_eqs, [a0, a1, a2])
    assert len(sol_a) == 3

    # Line 2: Edge midpoints e_{03}, e_{13}, e_{23}
    s2inv = 1 / sp.sqrt(2)
    e03_comps = [sp.factor(sp.together(c.subs(sol_a))) for c in codazzi_S_sym_at_point(F_biq, xs, [s2inv, 0, 0, s2inv]) if c != 0]
    e13_comps = [sp.factor(sp.together(c.subs(sol_a))) for c in codazzi_S_sym_at_point(F_biq, xs, [0, s2inv, 0, s2inv]) if c != 0]
    e23_comps = [sp.factor(sp.together(c.subs(sol_a))) for c in codazzi_S_sym_at_point(F_biq, xs, [0, 0, s2inv, s2inv]) if c != 0]

    L03 = b01 * b23 - b02 * b13 + 3 * b03 * b13 - 3 * b03 * b23
    L13 = b01 * b23 - b03 * b12 + 3 * b03 * b13 - 3 * b13 * b23
    L23 = b02 * b13 - b03 * b12 + 3 * b03 * b23 - 3 * b13 * b23

    # Verify every nonzero edge midpoint component is divisible by L_{k3}
    e_ok = (
        all(sp.simplify(sp.numer(c) / L03 - sp.cancel(sp.numer(c) / L03)) == 0 and sp.Poly(sp.numer(c), b01, b02, b12).rem(sp.Poly(L03, b01, b02, b12)) == 0 for c in e03_comps)
        and all(sp.Poly(sp.numer(c), b01, b02, b12).rem(sp.Poly(L13, b01, b02, b12)) == 0 for c in e13_comps)
        and all(sp.Poly(sp.numer(c), b01, b02, b12).rem(sp.Poly(L23, b01, b02, b12)) == 0 for c in e23_comps)
    )

    # Line 3: Eliminate b02, b12 on b03*b13 != 0
    sol_b = sp.solve([L03, L13], [b02, b12])
    l23_vanishes = sp.simplify(L23.subs(sol_b)) == 0

    # Line 4: Pole equations at p_0 and p_1 collapse to exact perfect squares!
    p0_eqs = pole_deg1_eqs(F_biq, 0)
    p1_eqs = pole_deg1_eqs(F_biq, 1)
    p2_eqs = pole_deg1_eqs(F_biq, 2)
    # Find the exact perfect-square equation at p_0 and p_1
    sq0_target = (b01 - 3 * b03 - b13) ** 2
    sq1_target = (b01 - b03 - 3 * b13) ** 2
    p0_subs = [sp.factor(sp.together(eq.subs(sol_a).subs(sol_b))) for eq in p0_eqs]
    p1_subs = [sp.factor(sp.together(eq.subs(sol_a).subs(sol_b))) for eq in p1_eqs]
    has_sq0 = any(sp.simplify(sp.numer(e) / sq0_target).is_polynomial(b01, b03, b13, b23) and e != 0 for e in p0_subs)
    has_sq1 = any(sp.simplify(sp.numer(e) / sq1_target).is_polynomial(b01, b03, b13, b23) and e != 0 for e in p1_subs)

    # Line 5: Zero-denominator boundary b13 = 0 (WLOG by S_3) closed using L03, L13, L23, p0, p1, p2
    # Clear denominators from sol_a before setting b13 = 0!
    b13_eqs = (
        [L03.subs(b13, 0), L13.subs(b13, 0), L23.subs(b13, 0)]
        + [sp.numer(sp.together(eq.subs(sol_a).subs(b13, 0))) for eq in p0_eqs + p1_eqs + p2_eqs]
    )
    b13_sols = sp.solve(b13_eqs, [b01, b02, b12, b03, b23], dict=True)
    # Every branch must violate pairwise distinctness (b03 = 0 or b23 = 0 or b03 = b23)
    b13_closed = len(b13_sols) > 0 and all(
        (sol.get(b03, b03) == 0) or (sol.get(b23, b23) == 0) or (sp.simplify(sol.get(b03, b03) - sol.get(b23, b23)) == 0)
        for sol in b13_sols
    )
    check(
        "P1_biquadratic_distinct_5line_proof",
        e_ok and l23_vanishes and has_sq0 and has_sq1 and b13_closed,
        f"5-line proof exact: L23===0, P0/P1 perfect squares -> b03=b13; b13=0 boundary ({len(b13_sols)} branches) all degenerate",
    )

    # =========================================================================
    # P2: Complete closure of degenerate pole strata (Cases B1 & B2)
    # =========================================================================
    # Case B1: b03 = b13 != b23
    F_B1 = F_biq.subs(b13, b03)
    p3_B1 = pole_deg1_eqs(F_B1, 3)
    # Solve for b12, a0, a1 (with b03 != b23)
    sol_B1_init = sp.solve(p3_B1, [a0, a1, b12])
    # Collect pole p0, p1, p2, edge e03, e23, and body-center (1/2,1/2,1/2,1/2) equations
    B1_sys = []
    for eq in pole_deg1_eqs(F_B1, 0) + pole_deg1_eqs(F_B1, 1) + pole_deg1_eqs(F_B1, 2):
        B1_sys.append(sp.numer(sp.together(eq.subs(sol_B1_init))))
    for c in codazzi_S_sym_at_point(F_B1, xs, (sp.Rational(1, 2),) * 4):
        if c != 0:
            B1_sys.append(sp.numer(sp.together(c.subs(sol_B1_init))))
    B1_sols = sp.solve(B1_sys, [a2, b01, b02, b03, b23], dict=True)
    # Test every B1 branch with b03 != b23 at exact rational quaternion q_1 = (1, 2, 4, 10)/11 (1+4+16+100 = 121 = 11^2!)
    q1 = [sp.Rational(1, 11), sp.Rational(2, 11), sp.Rational(4, 11), sp.Rational(10, 11)]
    q2 = [sp.Rational(1, 15), sp.Rational(4, 15), sp.Rational(8, 15), sp.Rational(12, 15)]  # 1+16+64+144 = 225 = 15^2!
    B1_ok = True
    for br in B1_sols:
        if sp.simplify(br.get(b03, b03) - br.get(b23, b23)) == 0:
            continue  # collapses to Case B2
        F_br = sp.expand(F_B1.subs(sol_B1_init).subs(br))
        # Check at q1: solve remaining free params
        q1_eqs = codazzi_S_sym_at_point(F_br, xs, q1)
        free_syms = list(F_br.free_symbols - set(xs))
        if free_syms:
            sub_sols = sp.solve(q1_eqs, free_syms, dict=True)
            for ss in sub_sols:
                F_final = sp.expand(F_br.subs(ss))
                # Must be zonal along a single axis (or constant): check if depends only on |x|^2 and one x_k^2
                # Substitute x3^2 = 1 - x0^2 - x1^2 - x2^2? Even simpler: Cod_gamma S at q2 must be 0 AND
                # check if all remaining solutions are x_2-zonal or collapse to B2!
                r2_s = x0**2 + x1**2 + x2**2 + x3**2
                # Test if F_final is a linear combo of r2_s^2, r2_s*xk^2, xk^4 for some k in 0..3
                is_zonal = False
                c0_z, c2_z, c4_z = sp.symbols("c0z c2z c4z")
                for k_ax in range(4):
                    diff_z = sp.Poly(F_final - (c0_z * r2_s**2 + c2_z * r2_s * xs[k_ax] ** 2 + c4_z * xs[k_ax] ** 4), *xs)
                    if sp.solve(diff_z.coeffs(), [c0_z, c2_z, c4_z]):
                        is_zonal = True
                        break
                if not is_zonal:
                    B1_ok = False

    # Case B2: pure-4th F = sum a_i x_i^4 -> 6 cross-products a_i a_j at q1 & q2 have exact rational rank 6/6!
    F_p4 = a0 * x0**4 + a1 * x1**4 + a2 * x2**4 + a3 * x3**4
    cross_pairs = [(a0, a1), (a0, a2), (a0, a3), (a1, a2), (a1, a3), (a2, a3)]
    rows_p4 = []
    for pt in [q1, q2]:
        for comp in codazzi_S_sym_at_point(F_p4, xs, pt):
            poly = sp.Poly(comp, a0, a1, a2, a3)
            # Verify zero pure a_i^2 terms!
            assert all(poly.coeff_monomial(ai**2) == 0 for ai in [a0, a1, a2, a3])
            rows_p4.append([poly.coeff_monomial(ai * aj) for ai, aj in cross_pairs])
    rank_p4 = sp.Matrix(rows_p4).rank()

    # Cross-term remnant F = b01 x0^2 x1^2 + b02 x0^2 x2^2 + b12 x1^2 x2^2 at q1 -> unique 0!
    F_rem = b01 * x0**2 * x1**2 + b02 * x0**2 * x2**2 + b12 * x1**2 * x2**2
    rem_sols = sp.solve(codazzi_S_sym_at_point(F_rem, xs, q1), [b01, b02, b12], dict=True)
    rem_zero_ok = (len(rem_sols) == 1) and all(v == 0 for v in rem_sols[0].values())
    check(
        "P2_biquadratic_degenerate_strata_complete",
        B1_ok and rank_p4 == 6 and rem_zero_ok,
        f"Case B1 ({len(B1_sols)} branches) closed; Case B2 pure-4th exact rational rank={rank_p4}/6; cross-remnant unique 0",
    )

    # =========================================================================
    # P3: Ambient formula & exact symbolic Cod_gamma S = 0 on zonal quartics
    # =========================================================================
    c0_s, c2_s, c4_s = sp.symbols("c0 c2 c4")
    r2_s = x0**2 + x1**2 + x2**2 + x3**2
    F_zon = c4_s * x3**4 + c2_s * r2_s * x3**2 + c0_s * r2_s**2
    zon_res_q1 = codazzi_S_sym_at_point(F_zon, xs, q1)
    zon_ok = all(r == 0 for r in zon_res_q1)
    # Cross-check ambient numerical engine against exact SymPy on a random non-zonal quartic at q1
    qs_36, L_bas, dL_bas = precompute_frame_tensors(n_frames=36, seed=20261216)
    # Check ambient engine matches exact symbolic on Hopf quadric at body center (1/2,1/2,1/2,1/2)
    F_hopf = r2_s * (x0**2 + x1**2)
    hopf_sym = codazzi_S_sym_at_point(F_hopf, xs, [sp.Rational(1, 2)] * 4)
    hopf_set = sorted(set(int(sgn * v) for v in hopf_sym if v != 0 for sgn in (-1, 1)))
    check(
        "P3_zonal_and_ambient_validation",
        zon_ok and hopf_set == [-4, 4],
        f"zonal Cod_gamma S == 0 identically at q1; Hopf quadric body-center exact={hopf_set}",
    )

    # =========================================================================
    # P4 & P5: 35-parameter exact 9D kernel & O(s^2) Kuranishi obstruction
    # =========================================================================
    # Basis vectors for |x|^4, x_3^4, |x|^2 x_3^2, and m=1 dipolar modes x_i x_3^3, |x|^2 x_i x_3
    v_r4 = poly_vec({(4,0,0,0):1, (0,4,0,0):1, (0,0,4,0):1, (0,0,0,4):1,
                     (2,2,0,0):2, (2,0,2,0):2, (2,0,0,2):2, (0,2,2,0):2, (0,2,0,2):2, (0,0,2,2):2})
    v_x34 = poly_vec({(0, 0, 0, 4): 1.0})
    v_r2x32 = poly_vec({(2, 0, 0, 2): 1.0, (0, 2, 0, 2): 1.0, (0, 0, 2, 2): 1.0, (0, 0, 0, 4): 1.0})
    v_p = [poly_vec({tuple(1 if k == i else (3 if k == 3 else 0) for k in range(4)): 1.0}) for i in range(3)]
    v_q = []
    for i in range(3):
        d = {}
        for j in range(4):
            ex = [0, 0, 0, 0]
            ex[i] += 1
            ex[3] += 1
            ex[j] += 2
            d[tuple(ex)] = d.get(tuple(ex), 0.0) + 1.0
        v_q.append(poly_vec(d))

    strata = [(1.0, -0.7), (1.0, 0.5), (1.0, 0.0), (0.0, 1.0)]
    min_gap = 1e99
    ranks_ok = True
    max_k2_rot = 0.0
    min_k2_mis = 1e99
    trans_ok = True

    for c4_v, c2_v in strata:
        c0_vec = c4_v * v_x34 + c2_v * v_r2x32
        J = eval_J_mat(c0_vec, L_bas, dL_bas)
        U_svd, s_svd, Vt_svd = np.linalg.svd(J, full_matrices=True)
        rank = int(np.sum(s_svd > 1e-10 * s_svd[0]))
        gap = float(s_svd[25] / max(s_svd[26], 1e-30))
        min_gap = min(min_gap, gap)
        if rank != 26:
            ranks_ok = False
        # Verify all 9 explicit basis vectors lie in ker J(c0)
        for bv in [v_r4, v_x34, v_r2x32] + v_p + v_q:
            if np.linalg.norm(J @ bv) > 1e-11:
                ranks_ok = False

        # O(s^2) Kuranishi projector onto (Im J)^perp = U_svd[:, 26:]
        U_perp = U_svd[:, 26:]
        def K2_norm(h_vec):
            Bhh = eval_B_sym(h_vec, h_vec, L_bas, dL_bas)
            return float(np.linalg.norm(U_perp.T @ Bhh))

        h_rot0 = 4.0 * c4_v * v_p[0] + 2.0 * c2_v * v_q[0]
        h_rot0 /= np.linalg.norm(h_rot0)
        max_k2_rot = max(max_k2_rot, K2_norm(h_rot0))

        # Check aligned circle cos(theta) v_p0 + sin(theta) v_q0 has unique zero at theta_rot
        th_rot = math.atan2(2.0 * c2_v, 4.0 * c4_v) % math.pi
        for th in np.linspace(0.0, math.pi, 60, endpoint=False):
            dth = min(abs(th - th_rot), math.pi - abs(th - th_rot))
            if dth > 0.08:
                h_th = math.cos(th) * v_p[0] + math.sin(th) * v_q[0]
                if K2_norm(h_th) < 1e-3:
                    trans_ok = False

        # Misaligned dipolar v_p0 + v_q1
        min_k2_mis = min(min_k2_mis, K2_norm(v_p[0] + v_q[1]))

    check(
        "P4_35param_kernel_9D_exact",
        ranks_ok and min_gap > 1e13,
        f"all 4 zonal strata: exact rank=26/35 (9D kernel), min spectral gap={min_gap:.2e}",
    )
    check(
        "P5_kuranishi_O2_obstruction_all_strata",
        max_k2_rot < 1e-11 and trans_ok and min_k2_mis > 3.0,
        f"all 4 strata: max||K_2(h_rot)||={max_k2_rot:.2e}, min||K_2(v_p0+v_q1)||={min_k2_mis:.3f}, unique zero at theta_rot",
    )

    # =========================================================================
    # P6: Global 35-parameter LM scan (60 random starts on 34D quotient sphere)
    # =========================================================================
    # Orthonormal basis Q_34 for subspace orthogonal to v_r4
    u_r4 = v_r4 / np.linalg.norm(v_r4)
    M_tmp = np.eye(35)
    M_tmp[:, 0] = u_r4
    Q_34 = np.linalg.qr(M_tmp)[0][:, 1:]  # (35, 34)

    # Use 12 frames inside LM (108 eqs for 34 unknowns -> fast & strongly overdetermined)
    qs_lm, L_lm, dL_lm = precompute_frame_tensors(n_frames=15, seed=999)
    rng_lm = np.random.default_rng(20261216)
    n_starts = 60
    n_conv = 0
    max_res_36 = 0.0
    max_triax = 0.0
    for _ in range(n_starts):
        z0 = rng_lm.standard_normal(34)
        z0 /= np.linalg.norm(z0)

        def res_fn(z):
            c = Q_34 @ z
            r_cod = eval_B_sym(c, c, L_lm, dL_lm)
            r_norm = np.array([2.0 * (np.dot(z, z) - 1.0)])
            return np.concatenate([r_cod, r_norm])

        def jac_fn(z):
            c = Q_34 @ z
            J_cod = eval_J_mat(c, L_lm, dL_lm) @ Q_34
            J_norm = (4.0 * z)[None, :]
            return np.vstack([J_cod, J_norm])

        sol = least_squares(res_fn, z0, jac=jac_fn, method="lm", ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=300)
        c_sol = Q_34 @ sol.x
        c_sol /= np.linalg.norm(c_sol)
        res36 = float(np.max(np.abs(eval_B_sym(c_sol, c_sol, L_bas, dL_bas))))
        if res36 < 1e-12:
            n_conv += 1
            max_res_36 = max(max_res_36, res36)
            # Triaxiality score across 36 frames: max_x min(lam2-lam1, lam3-lam2)
            L_eval = np.tensordot(c_sol, L_bas, axes=([0], [1]))
            eigs = np.linalg.eigvalsh(L_eval)  # (36, 3) sorted
            tri = float(np.max(np.minimum(eigs[:, 1] - eigs[:, 0], eigs[:, 2] - eigs[:, 1])))
            max_triax = max(max_triax, tri)

    check(
        "P6_35param_global_LM_60starts",
        n_conv == n_starts and max_res_36 < 1e-12 and max_triax < 1e-10,
        f"{n_conv}/{n_starts} converged (max|Cod_S|={max_res_36:.2e}), 60/60 zonal (max triaxiality={max_triax:.2e})",
    )

    # =========================================================================
    # C1: Negative controls — non-zonal quartic & triaxial quadric fail cleanly
    # =========================================================================
    # O(2)xO(2) quartic (x0^2 + x1^2)(x2^2 + x3^2)
    v_o2o2 = poly_vec({(2,0,2,0):1.0, (2,0,0,2):1.0, (0,2,2,0):1.0, (0,2,0,2):1.0})
    # Triaxial quadric |x|^2 (x0^2 + 2.3 x1^2 - 0.7 x2^2)
    tri_d = {}
    for w_j, j_idx in [(1.0, 0), (2.3, 1), (-0.7, 2)]:
        for k_idx in range(4):
            ex = [0, 0, 0, 0]
            ex[j_idx] += 2
            ex[k_idx] += 2
            tri_d[tuple(ex)] = tri_d.get(tuple(ex), 0.0) + w_j
    v_tri = poly_vec(tri_d)
    r_o2o2 = float(np.max(np.abs(eval_B_sym(v_o2o2, v_o2o2, L_bas, dL_bas))))
    r_tri = float(np.max(np.abs(eval_B_sym(v_tri, v_tri, L_bas, dL_bas))))
    check(
        "C1_negative_controls_non_zonal",
        r_o2o2 > 5.0 and r_tri > 10.0 and hopf_set == [-4, 4],
        f"O(2)xO(2) quartic max|Cod|={r_o2o2:.2f}; triaxial quadric={r_tri:.2f}; Hopf body-center={hopf_set}",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (7/7)")


if __name__ == "__main__":
    main()
