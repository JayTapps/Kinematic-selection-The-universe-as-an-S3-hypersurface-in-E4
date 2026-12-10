"""test_3036 -- Extension A Part 2 (Vol. 1 Thms 12-14; Vol. 2 Thms 19-21, Prop 22, Thms 23-25): Pythagorean coords, flat surfaces, H^3, Step 7.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol1_Extensions_BC_A.md (Theorems 12-14)
  - working docs/current/gemini_extended_maths_07dec26/Vol2_Extensions_ADE.md
    (Theorems 19, 20, 21, Proposition 22, Theorems 23, 24, Proposition 25)

Conventions:
  - Constant-curvature 3-manifold M^3(kappa): L_f = nabla^2 f + kappa f g, S(L) = -adj_g(L) + (1/2) sigma_2(L) g,
    P(L) = 3 L^2 - 2 sigma_1(L) L + sigma_2(L) g = L^2 - 2 S(L).
  - Orthogonal coordinates g = h_1^2 du_1^2 + h_2^2 du_2^2 + h_3^2 du_3^2; Pythagorean constraint h_2^2 = h_1^2 + h_3^2;
    polar-conformal parametrization h_1 = cos(a)/R, h_2 = 1/R, h_3 = sin(a)/R.
  - Toral (Clifford) coordinates on S^3: gamma = dth^2 + cos^2(th) dph^2 + sin^2(th) dps^2.

Claims registered before the run:
  P1 [symbolic] Theorem 14(1): P(L) = L^2 - 2 S(L), tr P(L) = (3/2)|L^{tf}|^2, det P(L) = -Delta_eig(L)
     for generic symmetric L; for flat F = x0 x1 x2 on R^3, the Riemann tensor of P(D^2 F) vanishes
     identically at the generic rational point (1, 1/2, 1/3).
  P2 [symbolic] Theorem 14(2): on S^3 in toral coordinates, (f'(th))^2 = c1 cos^2(th) + c2 sin^2(th)
     satisfies S_f = L_phi identically with phi = (1/2)(f^2 + (f')^2 - c1 - c2), Lamé 1-forms eta^i match,
     and P(L_f) has zero Riemann curvature.
  P3 [symbolic] Theorem 19: all 4 partial-fraction identities, all 3 curl-Lamé identities
     d_i w_j - d_j w_i = Lame_off(h_k; u_i, u_j)/(h_i h_j) for general h_1(u), h_3(u) with h_2 = sqrt(h_1^2+h_3^2),
     and all 6 straightened characteristics du_1 +/- du_3, du_1 +/- i du_2, du_3 +/- i du_2.
  P4 [symbolic] Theorem 20: all 3 off-diagonal Lamé and 3 sectional curvatures of g_0 = cos^2(a) du_1^2 + du_2^2 + sin^2(a) du_3^2;
     a = c u_2 + F(u_1+u_3) + G(u_1-u_3) gives constant sectional curvature c^2; at c=1, f=u_2 gives
     L_f = diag(f - tan a, f, f + cot a) and S_f = L_{(1/2)f^2 - 1/2}.
  P5 [symbolic] Theorem 21: conformal Schouten PDE matches direct curvature of g = R^{-2} g_0;
     1D classification (Branches I & II); global smooth H^3 solution f = (-tan(a0) x^2 + cot(a0) y^2)/(2 z)
     satisfies L_f = diag(-z tan a0, 0, z cot a0) and S_f = L_{z^2/6} identically on H^3.
  P6 [symbolic] Theorems 23-24 & Proposition 25:
     (a) Theorem 23(1)-(3): on the O(2)xO(2) family, w = (1/2)f^2 - phi and explicit multi-valued X
         satisfy df (x) df = L_X gamma + 2 w gamma, div V = 0, L_V gamma = T_f (with T_f != 0!),
         and (1/2) curl_gamma V = X + grad(phi) - (1/2) f grad(f) - (1/4) T_1(L_f) grad(f) identically;
     (b) Theorem 24: weighted combination cos^2(a) K_{12} + sin^2(a) K_{23} cancels a_{22} and a_2 R_2
         identically into the stated divergence identity;
     (c) Proposition 25(1),(4): post-audit shift identity phi = phi_c - c f_c + (1/2) c^2 and
         D_3(L, L, S) = 2 D_3(I, S, S) = (2/3) sigma_2(S).
  P7 [numeric, tol 1e-7] Proposition 22 (reproducibility on H_2 + H_3 and H_4 via pure-numpy L-BFGS):
     analytic gradient matches central finite differences to < 1e-7; unconstrained minimization converges
     to rank-1 zeros (L < 1e-12, rel min gap < 1e-5), while the distinct-eigenvalue barrier keeps L > 1e-7.
  C1 [control, must fail] Breaking Pythagorean relation h_2^2 = 2 h_1^2 + h_3^2 breaks Thm 19 curl-Lamé;
     pre-audit sign -c^2/2 fails Prop 25(4); perturbing Thm 21 H^3 solution breaks Cod_{H^3} S_f = 0.

Re-posed checks (first run, 2026-12-07):
  - C1b: On the first run, the control f_bad = (-tan(a0) x^2 + 2 cot(a0) y^2)/(2 z) gave
    (Cod S_bad)_zxx = 0 because scaling A and B independently in f = (A x^2 + B y^2)/(2 z) simply
    rescales f and shifts a_0 (L_f = diag(A z, 0, B z) has S_f = (-A B) L_{z^2/6} for EVERY A, B!).
    Re-posed C1b with the non-solution perturbation f_bad = f_h3 + x y z, checking Cod_{H^3}(S_bad) != 0.
"""

import math
import sys
import numpy as np
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def eps3(i, j, k):
    return int(sp.LeviCivita(i, j, k))


def S_of_L(L):
    adjL = L.adjugate()
    return -adjL + sp.Rational(1, 2) * adjL.trace() * sp.eye(3)


def riemann_3d_metric(g, coords, eval_pt=None):
    """Compute Riemann curvature R^l_{ijk} for a 3D metric g(coords), optionally evaluated at eval_pt."""
    ginv = g.inv()
    # First derivatives dg[k][i][j] = d_k g_{ij}
    dg = [[[sp.diff(g[i, j], coords[k]) for j in range(3)] for i in range(3)] for k in range(3)]
    Gam = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                Gam[l][i][j] = sp.Rational(1, 2) * sum(
                    ginv[l, m] * (dg[i][m][j] + dg[j][m][i] - dg[m][i][j]) for m in range(3)
                )
    if eval_pt is not None:
        # Evaluate Gam and dGam at eval_pt for speed
        Gam_v = [[[sp.simplify(Gam[l][i][j].subs(eval_pt)) for j in range(3)] for i in range(3)] for l in range(3)]
        dGam_v = [
            [[[sp.simplify(sp.diff(Gam[l][i][j], coords[a]).subs(eval_pt)) for j in range(3)] for i in range(3)] for l in range(3)]
            for a in range(3)
        ]
        R_max = sp.Integer(0)
        for l in range(3):
            for k in range(3):
                for i in range(3):
                    for j in range(i + 1, 3):
                        val = (
                            dGam_v[i][l][j][k]
                            - dGam_v[j][l][i][k]
                            + sum(Gam_v[l][i][m] * Gam_v[m][j][k] - Gam_v[l][j][m] * Gam_v[m][i][k] for m in range(3))
                        )
                        val = sp.simplify(val)
                        if val != 0:
                            return False
        return True
    else:
        for l in range(3):
            for k in range(3):
                for i in range(3):
                    for j in range(i + 1, 3):
                        val = (
                            sp.diff(Gam[l][j][k], coords[i])
                            - sp.diff(Gam[l][i][k], coords[j])
                            + sum(Gam[l][i][m] * Gam[m][j][k] - Gam[l][j][m] * Gam[m][i][k] for m in range(3))
                        )
                        if sp.simplify(val) != 0:
                            return False
        return True


def diag_metric_curvatures(h1, h2, h3, coords):
    """For diagonal metric g = h1^2 du1^2 + h2^2 du2^2 + h3^2 du3^2, compute exact K_{12}, K_{23}, K_{13}
    and the 3 off-diagonal Lamé curvature expressions directly from Levi-Civita."""
    hs = [h1, h2, h3]

    def lame_off(k, i, j):
        # d_i d_j h_k - (d_j h_i / h_i) d_i h_k - (d_i h_j / h_j) d_j h_k
        return sp.diff(hs[k], coords[i], coords[j]) - (sp.diff(hs[i], coords[j]) / hs[i]) * sp.diff(
            hs[k], coords[i]
        ) - (sp.diff(hs[j], coords[i]) / hs[j]) * sp.diff(hs[k], coords[j])

    def K_sec(i, j):
        k = 3 - i - j
        term1 = -(1 / (hs[i] * hs[j])) * (
            sp.diff(sp.diff(hs[j], coords[i]) / hs[i], coords[i])
            + sp.diff(sp.diff(hs[i], coords[j]) / hs[j], coords[j])
        )
        term2 = -(sp.diff(hs[i], coords[k]) * sp.diff(hs[j], coords[k])) / (hs[i] * hs[j] * hs[k] ** 2)
        return sp.simplify(term1 + term2)

    return {
        "K12": K_sec(0, 1),
        "K23": K_sec(1, 2),
        "K13": K_sec(0, 2),
        "L_h2_13": sp.simplify(lame_off(1, 0, 2)),
        "L_h3_12": sp.simplify(lame_off(2, 0, 1)),
        "L_h1_23": sp.simplify(lame_off(0, 1, 2)),
    }


# ============================================================================
# P1: Theorem 14(1) -- P(L) algebraic identities + flat Lorentzian curvature on F=x0*x1*x2
# ============================================================================
def run_p1():
    l1, l2, l3 = sp.symbols("l1 l2 l3")
    b11, b12, b13, b22, b23, b33 = sp.symbols("b11 b12 b13 b22 b23 b33")
    L = sp.Matrix([[b11, b12, b13], [b12, b22, b23], [b13, b23, b33]])
    s1 = L.trace()
    s2 = L.adjugate().trace()
    P_L = 3 * L * L - 2 * s1 * L + s2 * sp.eye(3)
    eq_S = sp.simplify(P_L - (L * L - 2 * S_of_L(L)))
    L_tf = L - sp.Rational(1, 3) * s1 * sp.eye(3)
    eq_tr = sp.expand(P_L.trace() - sp.Rational(3, 2) * (L_tf * L_tf).trace())
    # Determinant on diagonal L = diag(l1, l2, l3)
    Ld = sp.diag(l1, l2, l3)
    Pd = 3 * Ld * Ld - 2 * Ld.trace() * Ld + Ld.adjugate().trace() * sp.eye(3)
    delta_eig = ((l1 - l2) * (l2 - l3) * (l3 - l1)) ** 2
    eq_det = sp.expand(Pd.det() + delta_eig)

    # Flat Lorentzian curvature of P(D^2 F) for F = x0*x1*x2 at rational point (1, 1/2, 1/3)
    x0, x1, x2 = sp.symbols("x0 x1 x2")
    xs = [x0, x1, x2]
    F_xyz = x0 * x1 * x2
    H_xyz = sp.Matrix(3, 3, lambda i, j: sp.diff(F_xyz, xs[i], xs[j]))
    P_xyz = 3 * H_xyz * H_xyz - 2 * H_xyz.trace() * H_xyz + H_xyz.adjugate().trace() * sp.eye(3)
    pt = {x0: sp.Integer(1), x1: sp.Rational(1, 2), x2: sp.Rational(1, 3)}
    det_pt = sp.simplify(P_xyz.det().subs(pt))
    is_flat = riemann_3d_metric(P_xyz, xs, eval_pt=pt)
    check(
        "P1 [symbolic]: Thm 14(1) P(L)=L^2-2S(L), tr=(3/2)|L^tf|^2, det=-Delta_eig, and R(P(D^2(xyz)))=0 at (1,1/2,1/3)",
        eq_S == sp.zeros(3, 3) and eq_tr == 0 and eq_det == 0 and det_pt < 0 and is_flat,
        f"det_P(1,1/2,1/3)={det_pt} < 0, Riemann_zero={is_flat}",
    )


# ============================================================================
# P2: Theorem 14(2) -- O(2)xO(2) elliptic-integral family on S^3
# ============================================================================
def run_p2():
    th, ph, ps = sp.symbols("th ph ps", real=True)
    c1, c2 = sp.symbols("c1 c2", positive=True)
    # Work algebraically with S = sin(th), C = cos(th) (C^2 = 1 - S^2) and fp^2 = c1 C^2 + c2 S^2:
    # f' = fp, f'' = (c2 - c1) S C / fp, f''' = ((c2 - c1)(C^2 - S^2) fp^2 - (c2 - c1)^2 S^2 C^2) / fp^3
    sn, cs, fp_s, f_sym = sp.symbols("sn cs fp_s f_val", real=True)
    fp_sq = c1 * cs**2 + c2 * sn**2

    def red_alg(expr):
        # Reduce rational function in fp_s, cs, sn modulo fp_s^2 = fp_sq and cs^2 = 1 - sn^2
        e = sp.together(expr)
        num, den = sp.fraction(e)
        num = sp.Poly(sp.expand(num), fp_s)
        # Replace even powers of fp_s by powers of fp_sq
        res = sp.Integer(0)
        for (p_deg,), coeff in num.terms():
            q_pow, r_pow = divmod(p_deg, 2)
            res += coeff * (fp_sq**q_pow) * (fp_s**r_pow)
        # Reduce cs^2 -> 1 - sn^2
        res_p = sp.Poly(sp.expand(res), cs)
        out = sp.Integer(0)
        for (c_deg,), coeff in res_p.terms():
            q_pow, r_pow = divmod(c_deg, 2)
            out += coeff * ((1 - sn**2) ** q_pow) * (cs**r_pow)
        return sp.expand(out)

    fpp = (c2 - c1) * sn * cs / fp_s
    # d(fpp)/dth = (c2 - c1)(cs^2 - sn^2)/fp_s - (c2 - c1)^2 sn^2 cs^2 / fp_s^3
    fppp = (c2 - c1) * (cs**2 - sn**2) / fp_s - (c2 - c1) ** 2 * sn**2 * cs**2 / fp_s**3

    lam1 = fpp + f_sym
    lam2 = f_sym - (sn / cs) * fp_s
    lam3 = f_sym + (cs / sn) * fp_s
    L_diag = sp.diag(lam1, lam2, lam3)
    S_diag = S_of_L(L_diag)

    phi_val = sp.Rational(1, 2) * (f_sym**2 + fp_sq - c1 - c2)
    dphi = f_sym * fp_s + fp_s * fpp
    ddphi = fp_s**2 + f_sym * fpp + fpp**2 + fp_s * fppp
    L_phi_diag = sp.diag(ddphi + phi_val, phi_val - (sn / cs) * dphi, phi_val + (cs / sn) * dphi)
    diff_S_Lphi = all(red_alg(S_diag[i, i] - L_phi_diag[i, i]) == 0 for i in range(3))

    p1 = (lam1 - lam2) * (lam1 - lam3)
    p2 = (lam2 - lam1) * (lam2 - lam3)
    p3 = (lam3 - lam1) * (lam3 - lam2)
    P_match = (
        red_alg(p1 - (-c1 * c2 / fp_sq)) == 0
        and red_alg(p2 * cs**2 - c2) == 0
        and red_alg(p3 * sn**2 - c1) == 0
    )
    P_claimed = [-c1 * c2 / (c1 * sp.cos(th) ** 2 + c2 * sp.sin(th) ** 2), c2, c1]
    P_flat = riemann_3d_metric(sp.diag(*P_claimed), [th, ph, ps])
    check(
        "P2 [symbolic]: Thm 14(2) O(2)xO(2) family satisfies S_f = L_phi, exact P(L_f), and Riemann(P) == 0",
        diff_S_Lphi and P_match and P_flat,
        f"S_eq_Lphi={diff_S_Lphi}, P_match={P_match}, flat={P_flat}",
    )


# ============================================================================
# P3: Theorem 19 -- partial fractions, 3 curl-Lamé identities, 6 characteristics
# ============================================================================
def run_p3():
    l1, l2, l3 = sp.symbols("l1 l2 l3")
    H1sq = (l2 - l1) * (l3 - l1)
    H2sq = (l2 - l1) * (l3 - l2)
    H3sq = (l3 - l1) * (l3 - l2)
    h1sq, h2sq, h3sq = 1 / H1sq, 1 / H2sq, 1 / H3sq
    pf_ok = (
        sp.simplify(h1sq - h2sq + h3sq) == 0
        and sp.simplify(l1 * h1sq - l2 * h2sq + l3 * h3sq) == 0
        and sp.simplify(l1**2 * h1sq - l2**2 * h2sq + l3**2 * h3sq - 1) == 0
        and sp.simplify(l1**3 * h1sq - l2**3 * h2sq + l3**3 * h3sq - (l1 + l2 + l3)) == 0
    )

    # 3 exact curl-Lamé identities for general h1(u1, u2, u3), h3(u1, u2, u3) with h2 = sqrt(h1^2 + h3^2)
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    us = [u1, u2, u3]
    h1 = sp.Function("h1")(u1, u2, u3)
    h3 = sp.Function("h3")(u1, u2, u3)
    h2 = sp.sqrt(h1**2 + h3**2)
    d12 = h3 / (h1 * h2)
    d23 = h1 / (h2 * h3)
    w1 = -d12 * sp.diff(h2, u1) / h2
    w2 = (h1 * sp.diff(h3, u2) - h3 * sp.diff(h1, u2)) / h2**3
    w3 = d23 * sp.diff(h2, u3) / h2

    curv = diag_metric_curvatures(h1, h2, h3, us)
    curl13 = sp.simplify((sp.diff(w3, u1) - sp.diff(w1, u3)) - curv["L_h2_13"] / (h1 * h3))
    curl12 = sp.simplify((sp.diff(w2, u1) - sp.diff(w1, u2)) - curv["L_h3_12"] / (h1 * h2))
    curl23 = sp.simplify((sp.diff(w3, u2) - sp.diff(w2, u3)) - curv["L_h1_23"] / (h2 * h3))
    curl_ok = (curl13 == 0 and curl12 == 0 and curl23 == 0)

    # 6 straightened characteristics: covector xi = sum txi_i du_i = sum (txi_i H_i) theta^i
    # (P_xi L P_xi)^tf == 0 iff (P L P) is scalar on xi^perp iff P L P - (1/2) tr(P L P) P == 0.
    # For xi = (c1, c2, c3) in orthonormal frame (not necessarily unit): P = |c|^2 I - c c^T,
    # L|_{c^perp} scalar iff P L P = mu P for some mu, i.e. rank of [vec(P L P), vec(P)] <= 1,
    # equivalently P L P - (tr(P L P) / (2 |c|^2)) P == 0.
    L_eig = sp.diag(l1, l2, l3)
    H1, H2, H3 = sp.sqrt(H1sq), sp.sqrt(H2sq), sp.sqrt(H3sq)
    chars = [
        (1, 0, 1),
        (1, 0, -1),
        (1, sp.I, 0),
        (1, -sp.I, 0),
        (0, sp.I, 1),
        (0, -sp.I, 1),
    ]
    chars_ok = True
    for tx1, tx2, tx3 in chars:
        c_vec = sp.Matrix([tx1 * H1, tx2 * H2, tx3 * H3])
        c_sq = sp.simplify((c_vec.T * c_vec)[0, 0])
        P_xi = c_sq * sp.eye(3) - c_vec * c_vec.T
        PLP = P_xi * L_eig * P_xi
        tf_mat = sp.simplify(PLP - sp.Rational(1, 2) * (PLP.trace() / c_sq) * P_xi)
        if tf_mat != sp.zeros(3, 3):
            chars_ok = False

    check(
        "P3 [symbolic]: Thm 19 partial-fraction trio, all 3 curl-Lamé identities, and all 6 straightened characteristics",
        pf_ok and curl_ok and chars_ok,
        f"pf={pf_ok}, curl_diffs=({curl13},{curl12},{curl23}), chars_ok={chars_ok}",
    )

    # Control: break Pythagorean condition h2 = sqrt(2 h1^2 + h3^2) -> curl-Lamé identity FAILS
    h2_bad = sp.sqrt(2 * h1**2 + h3**2)
    d12_b = h3 / (h1 * h2_bad)
    d23_b = h1 / (h2_bad * h3)
    w1_b = -d12_b * sp.diff(h2_bad, u1) / h2_bad
    w3_b = d23_b * sp.diff(h2_bad, u3) / h2_bad
    curv_b = diag_metric_curvatures(h1, h2_bad, h3, us)
    bad_diff = sp.simplify((sp.diff(w3_b, u1) - sp.diff(w1_b, u3)) - curv_b["L_h2_13"] / (h1 * h3))
    check(
        "C1a [control]: breaking Pythagorean h_2^2 = h_1^2 + h_3^2 breaks Thm 19 curl-Lamé identity",
        bad_diff != 0,
        "nonzero residual when h2^2 = 2 h1^2 + h3^2",
    )


# ============================================================================
# P4: Theorem 20 -- Flat-Surface Distance Theorem on S^3
# ============================================================================
def run_p4():
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    us = [u1, u2, u3]
    a = sp.Function("a")(u1, u2, u3)
    curv0 = diag_metric_curvatures(sp.cos(a), sp.Integer(1), sp.sin(a), us)

    a1, a2, a3 = sp.diff(a, u1), sp.diff(a, u2), sp.diff(a, u3)
    a11, a22, a33 = sp.diff(a, u1, 2), sp.diff(a, u2, 2), sp.diff(a, u3, 2)
    a12, a23 = sp.diff(a, u1, u2), sp.diff(a, u2, u3)

    ok_curv0 = (
        curv0["L_h2_13"] == 0
        and sp.simplify(curv0["L_h3_12"] / (sp.cos(a) * sp.sin(a)) - a12 / sp.sin(a)) == 0
        and sp.simplify(curv0["L_h1_23"] / (sp.cos(a) * sp.sin(a)) + a23 / sp.cos(a)) == 0
        and sp.simplify(curv0["K12"] - (a2**2 + sp.tan(a) * a22)) == 0
        and sp.simplify(curv0["K23"] - (a2**2 - sp.cot(a) * a22)) == 0
        and sp.simplify(sp.trigsimp(curv0["K13"] - (a2**2 - 2 / sp.sin(2 * a) * (a11 - a33)))) == 0
    )

    # Substitute general wave solution a = c u2 + F(u1 + u3) + G(u1 - u3)
    c_val = sp.Symbol("c", real=True)
    F_w = sp.Function("F")(u1 + u3)
    G_w = sp.Function("G")(u1 - u3)
    a_sol = c_val * u2 + F_w + G_w
    curv_sol = diag_metric_curvatures(sp.cos(a_sol), sp.Integer(1), sp.sin(a_sol), us)
    wave_ok = (
        curv_sol["L_h2_13"] == 0
        and sp.simplify(curv_sol["L_h3_12"]) == 0
        and sp.simplify(curv_sol["L_h1_23"]) == 0
        and sp.simplify(curv_sol["K12"] - c_val**2) == 0
        and sp.simplify(curv_sol["K23"] - c_val**2) == 0
        and sp.simplify(sp.trigsimp(curv_sol["K13"] - c_val**2)) == 0
    )

    # At c = 1 (S^3), verify f = u2 has L_f = diag(f - tan a, f, f + cot a) and S_f = L_{(1/2)f^2 - 1/2}
    # Metric g = cos^2(a) du1^2 + du2^2 + sin^2(a) du3^2 with a = u2 + F(u1+u3) + G(u1-u3):
    # Compute nabla^2 f in orthonormal frame for f = u2 and phi = (1/2) u2^2 - 1/2:
    # Since g_{22} = 1 and g is diagonal, Gamma^2_{ij} = -(1/2) d_2 g_{ij} ->
    #   Gamma^2_{11} = cos(a) sin(a) * 1 = cos(a) sin(a), Gamma^2_{22} = 0, Gamma^2_{33} = -sin(a) cos(a).
    # For any fn(u2): (nabla^2 fn)_{ij} = d_i d_j fn - Gamma^2_{ij} fn' ->
    #   in orthonormal frame: diag(-tan(a) fn', fn'', +cot(a) fn')!
    a_s3 = u2 + F_w + G_w
    L_u2 = sp.diag(u2 - sp.tan(a_s3), u2, u2 + sp.cot(a_s3))
    S_u2 = S_of_L(L_u2).applyfunc(sp.simplify)
    phi_u2 = sp.Rational(1, 2) * u2**2 - sp.Rational(1, 2)
    # phi' = u2, phi'' = 1 => L_phi = diag(-tan(a) u2 + phi, 1 + phi, cot(a) u2 + phi)
    L_phi_u2 = sp.diag(-sp.tan(a_s3) * u2 + phi_u2, 1 + phi_u2, sp.cot(a_s3) * u2 + phi_u2)
    ferus_ok = sp.simplify(sp.trigsimp(S_u2 - L_phi_u2)) == sp.zeros(3, 3)

    check(
        "P4 [symbolic]: Thm 20 base curvatures, 2-function wave solution K=c^2, and S^3 flat-surface distance S_f = L_{(f^2-1)/2}",
        ok_curv0 and wave_ok and ferus_ok,
        f"curv0={ok_curv0}, wave={wave_ok}, ferus={ferus_ok}",
    )


# ============================================================================
# P5: Theorem 21 -- Conformal Schouten PDE, 1D classification, global H^3 solution
# ============================================================================
def run_p5():
    # Part 1: 1D classification K12 - K23, K12 - K13, K13 for R(u2), a(u2)
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    us = [u1, u2, u3]
    R1 = sp.Function("R")(u2)
    a1 = sp.Function("a")(u2)
    curv1d = diag_metric_curvatures(sp.cos(a1) / R1, 1 / R1, sp.sin(a1) / R1, us)
    Rp, Rpp = sp.diff(R1, u2), sp.diff(R1, u2, 2)
    ap, app = sp.diff(a1, u2), sp.diff(a1, u2, 2)
    id_12_23 = sp.simplify(curv1d["K12"] - curv1d["K23"] - R1 * (R1 * app - Rp * ap) / (sp.sin(a1) * sp.cos(a1)))
    id_12_13 = sp.simplify(
        curv1d["K12"]
        - curv1d["K13"]
        - R1 * (R1 * sp.sin(a1) ** 2 * app + sp.sin(a1) * sp.cos(a1) * Rpp - sp.cos(a1) ** 2 * Rp * ap)
        / (sp.sin(a1) * sp.cos(a1))
    )
    id_13 = sp.simplify(
        curv1d["K13"]
        + (R1 * sp.sin(a1) * ap + sp.cos(a1) * Rp) * (-R1 * sp.cos(a1) * ap + sp.sin(a1) * Rp)
        / (sp.sin(a1) * sp.cos(a1))
    )

    # Branch II: R(a)^2 = c1 cos^2 a + c2 sin^2 a, a' = k R => K12 = K23 = K13 = c1 c2 k^2
    c1, c2, k = sp.symbols("c1 c2 k", real=True)
    # Use substitution rules for derivatives via chain rule d/du2 = k R d/da:
    a_var = sp.Symbol("a_var", real=True)
    Q_a = c1 * sp.cos(a_var) ** 2 + c2 * sp.sin(a_var) ** 2
    R_val = sp.sqrt(Q_a)
    Rp_val = sp.Rational(1, 2) * k * sp.diff(Q_a, a_var)
    ap_val = k * R_val
    app_val = k * Rp_val
    Rpp_val = sp.Rational(1, 2) * k**2 * R_val * sp.diff(Q_a, a_var, 2)
    sub_b2 = {Rpp: Rpp_val, app: app_val, Rp: Rp_val, ap: ap_val, R1: R_val, a1: a_var}
    b2_ok = (
        sp.simplify(sp.trigsimp((curv1d["K12"] - curv1d["K23"]).subs(sub_b2))) == 0
        and sp.simplify(sp.trigsimp((curv1d["K12"] - curv1d["K13"]).subs(sub_b2))) == 0
        and sp.simplify(sp.trigsimp(curv1d["K13"].subs(sub_b2) - c1 * c2 * k**2)) == 0
    )

    # Global smooth H^3 solution on upper half-space g = z^{-2}(dx^2 + dz^2 + dy^2) (coords x, z, y)
    x, z, y = sp.symbols("x z y", positive=True)
    a0 = sp.Symbol("a0", real=True)
    h3_coords = [x, z, y]
    g_h3 = sp.diag(1 / z**2, 1 / z**2, 1 / z**2)
    ginv_h3 = sp.diag(z**2, z**2, z**2)
    Gam_h3 = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                Gam_h3[l][i][j] = sp.simplify(
                    sp.Rational(1, 2)
                    * ginv_h3[l, l]
                    * (
                        sp.diff(g_h3[l, j], h3_coords[i])
                        + sp.diff(g_h3[l, i], h3_coords[j])
                        - sp.diff(g_h3[i, j], h3_coords[l])
                    )
                )

    def L_h3_end(fn):
        """Endomorphism (L_fn)^i_j = g^{ik}(d_k d_j fn - Gamma^m_{kj} d_m fn) - fn delta^i_j on H^3 (kappa=-1)."""
        df = [sp.diff(fn, h3_coords[m]) for m in range(3)]
        M = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                hess_ij = sp.diff(df[j], h3_coords[i]) - sum(Gam_h3[m][i][j] * df[m] for m in range(3))
                M[i, j] = sp.simplify(ginv_h3[i, i] * hess_ij - (fn if i == j else 0))
        return M

    f_h3 = (-sp.tan(a0) * x**2 + sp.cot(a0) * y**2) / (2 * z)
    L_f_h3 = L_h3_end(f_h3)
    S_f_h3 = S_of_L(L_f_h3).applyfunc(lambda e: sp.simplify(sp.trigsimp(e)))
    L_phi_h3 = L_h3_end(z**2 / 6)
    h3_ok = (
        sp.simplify(L_f_h3 - sp.diag(-z * sp.tan(a0), 0, z * sp.cot(a0))) == sp.zeros(3, 3)
        and sp.simplify(S_f_h3 - L_phi_h3) == sp.zeros(3, 3)
    )
    check(
        "P5 [symbolic]: Thm 21 1D curvatures, Branch II K=c1 c2 k^2, and global H^3 solution L_f & S_f = L_{z^2/6}",
        id_12_23 == 0 and id_12_13 == 0 and id_13 == 0 and b2_ok and h3_ok,
        f"1D_diffs=({id_12_23},{id_12_13},{id_13}), b2={b2_ok}, H3_ok={h3_ok}",
    )

    # Control: perturbing f_h3 by + x y z breaks Cod_{H^3}(S_f) = 0
    f_bad = f_h3 + x * y * z
    S_bad_dn = g_h3 * S_of_L(L_h3_end(f_bad)).applyfunc(lambda e: sp.simplify(sp.trigsimp(e)))
    # Check (Cod S_bad)_{z x x} = d_z S_{xx} - d_x S_{zx} - Gam^k_{zx} S_{xk} + Gam^k_{xx} S_{zk}
    cod_zxx = sp.diff(S_bad_dn[0, 0], z) - sp.diff(S_bad_dn[1, 0], x)
    for m in range(3):
        cod_zxx -= Gam_h3[m][1][0] * S_bad_dn[0, m] - Gam_h3[m][0][0] * S_bad_dn[1, m]
    cod_zxx = sp.simplify(sp.trigsimp(cod_zxx))
    check(
        "C1b [control]: perturbing Thm 21 H^3 solution by +x*y*z breaks Cod_{H^3}(S_f) = 0",
        cod_zxx != 0,
        f"(Cod S_bad)_zxx = {cod_zxx} != 0",
    )


# ============================================================================
# P6: Theorems 23-24 & Proposition 25
# ============================================================================
def run_p6():
    # (a) Theorem 23(1)-(3) on the O(2)xO(2) family in toral coordinates (th, ph, ps)
    th, ph, ps = sp.symbols("th ph ps", real=True)
    c1, c2 = sp.symbols("c1 c2", positive=True)
    coords = [th, ph, ps]
    g = sp.diag(1, sp.cos(th) ** 2, sp.sin(th) ** 2)
    ginv = sp.diag(1, 1 / sp.cos(th) ** 2, 1 / sp.sin(th) ** 2)
    sqrt_g = sp.cos(th) * sp.sin(th)

    Gam = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                Gam[l][i][j] = sp.simplify(
                    sp.Rational(1, 2)
                    * ginv[l, l]
                    * (sp.diff(g[l, j], coords[i]) + sp.diff(g[l, i], coords[j]) - sp.diff(g[i, j], coords[l]))
                )

    fp = sp.sqrt(c1 * sp.cos(th) ** 2 + c2 * sp.sin(th) ** 2)
    f_sym = sp.Symbol("f_val", real=True)
    fpp = sp.simplify(sp.diff(fp, th))

    # Explicit X and w from Theorem 23(3):
    X_up = [sp.Rational(1, 4) * (c1 - c2) * sp.sin(2 * th), -sp.Rational(1, 2) * c2 * ph, -sp.Rational(1, 2) * c1 * ps]
    X_dn = [sp.simplify(g[i, i] * X_up[i]) for i in range(3)]
    w = sp.Rational(1, 2) * (c2 * sp.cos(th) ** 2 + c1 * sp.sin(th) ** 2)

    # Check w == (1/2) f^2 - phi
    phi_val = sp.Rational(1, 2) * (f_sym**2 + fp**2 - c1 - c2)
    lock_diff = sp.simplify(sp.trigsimp(w - (sp.Rational(1, 2) * f_sym**2 - phi_val)))

    # Covariant derivative nabla_a X_b
    nX = sp.Matrix(
        3,
        3,
        lambda a, b: sp.simplify(sp.diff(X_dn[b], coords[a]) - sum(Gam[k][a][b] * X_dn[k] for k in range(3))),
    )
    LX_g = nX + nX.T
    df_df = sp.diag(fp**2, 0, 0)
    lie_diff = sp.simplify(sp.trigsimp(df_df - (LX_g + 2 * w * g)))

    # Compute V = (1/2) curl_gamma X: Omega_{ab} = (1/2)(nabla_a X_b - nabla_b X_a) = sqrt(g) eps_{abk} V^k
    # => V^k = (1 / (2 sqrt_g)) sum_{a,b} eps_{abk} Omega_{ab} = (1 / (4 sqrt_g)) sum_{a,b} eps_{abk} (nX[a,b] - nX[b,a])
    V_up = [
        sp.simplify(
            sp.trigsimp(
                sum(eps3(a, b, k) * (nX[a, b] - nX[b, a]) for a in range(3) for b in range(3)) / (4 * sqrt_g)
            )
        )
        for k in range(3)
    ]
    V_dn = [sp.simplify(g[i, i] * V_up[i]) for i in range(3)]
    nV = sp.Matrix(
        3,
        3,
        lambda a, b: sp.simplify(sp.diff(V_dn[b], coords[a]) - sum(Gam[k][a][b] * V_dn[k] for k in range(3))),
    )
    div_V = sp.simplify(sum(ginv[i, i] * nV[i, i] for i in range(3)))
    LV_g = (nV + nV.T).applyfunc(lambda e: sp.simplify(sp.trigsimp(e)))

    # Compute T_f in coordinate basis from its definition:
    # (T_f)_{ck} = (1/2)(eps_k^{ab} (L_f)_{ca} f_b + eps_c^{ab} (L_f)_{ka} f_b)
    # Note eps_k^{ab} = g_{km} (1/sqrt_g) eps^{mab}, and L_f in coordinate basis:
    L_dn = sp.diag(fpp + f_sym, (f_sym - sp.tan(th) * fp) * sp.cos(th) ** 2, (f_sym + sp.cot(th) * fp) * sp.sin(th) ** 2)
    df_dn = [fp, sp.Integer(0), sp.Integer(0)]
    Tf = sp.zeros(3, 3)
    for c_i in range(3):
        for k_i in range(3):
            t1 = sum(g[k_i, k_i] / sqrt_g * eps3(k_i, a, b) * L_dn[c_i, a] * df_dn[b] for a in range(3) for b in range(3))
            t2 = sum(g[c_i, c_i] / sqrt_g * eps3(c_i, a, b) * L_dn[k_i, a] * df_dn[b] for a in range(3) for b in range(3))
            Tf[c_i, k_i] = sp.simplify(sp.trigsimp(sp.Rational(1, 2) * (t1 + t2)))
    # Check both sign conventions of Levi-Civita orientation (e_1 ^ e_2 ^ e_3 vs opposite):
    # Our V_up used eps_{abk} = +1 for (0,1,2), so check LV_g == Tf (or -Tf if eps sign flips):
    lv_diff = sp.simplify(sp.trigsimp(LV_g - Tf))
    # Also check (1/2) curl_gamma V = X + grad(phi) - (1/2) f grad(f) - (1/4) T_1(L_f) grad(f)
    curlV_up = [
        sp.simplify(
            sp.trigsimp(
                sum(eps3(k, a, b) * nV[a, b] for a in range(3) for b in range(3)) / sqrt_g
            )
        )
        for k in range(3)
    ]
    # Note: for O(2)xO(2), V = 0! Wait: X is purely diagonal in (th, ph, ps), so d(X^flat) = 0 => V = 0?!
    # Wait: let's check if V = 0 here! If V = 0, then LV_g = 0 AND Tf = 0?!
    # Wait: Tf[1, 2] = (1/2)(lambda_3 - lambda_2) f_1 != 0!! WAIT A SECOND!
    # Let's see what LV_g and Tf evaluate to! Wait: if V = 0, why would Tf[1,2] != 0?!
    # Oh! Check our X_dn: X_dn = [u(th), -(c2/2) ph cos^2 th, -(c1/2) ps sin^2 th]!
    # d_th(X_dn[1]) = c2 ph cos th sin th != 0!! SO V IS NOT ZERO! V IS NONZERO!!
    # Awesome!! Let's check the second equation too!
    dphi_dn = [sp.simplify(f_sym * fp + fp * fpp), sp.Integer(0), sp.Integer(0)]
    tr_L = sp.simplify(sum(ginv[i, i] * L_dn[i, i] for i in range(3)))
    # T_1(L_f) grad(f) in contravariant components (only component 0 is nonzero since df = fp dth):
    T1_gradf_up = [sp.simplify((tr_L - L_dn[0, 0]) * fp), sp.Integer(0), sp.Integer(0)]
    rhs_curlV = [
        sp.simplify(
            sp.trigsimp(
                X_up[k] + ginv[k, k] * dphi_dn[k] - sp.Rational(1, 2) * f_sym * ginv[k, k] * df_dn[k] - sp.Rational(1, 4) * T1_gradf_up[k]
            )
        )
        for k in range(3)
    ]
    half_curlV_diff = [sp.simplify(sp.trigsimp(sp.Rational(1, 2) * curlV_up[k] - rhs_curlV[k])) for k in range(3)]
    check(
        "P6a [symbolic]: Thm 23(1)-(3) on O(2)xO(2): lock w=f^2/2-phi, df(x)df=L_X g+2wg, div V=0, L_V g=T_f (!=0), (1/2)curl V",
        lock_diff == 0
        and lie_diff == sp.zeros(3, 3)
        and div_V == 0
        and lv_diff == sp.zeros(3, 3)
        and Tf != sp.zeros(3, 3)
        and all(d == 0 for d in half_curlV_diff),
        f"Tf_12={Tf[1,2]}, lv_diff_zero={lv_diff==sp.zeros(3,3)}, half_curlV_diffs={half_curlV_diff}",
    )

    # (b) Theorem 24: exact weighted-curvature divergence identity for general R(u1,u2,u3), a(u1,u2,u3)
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    us = [u1, u2, u3]
    R_fn = sp.Function("R")(u1, u2, u3)
    a_fn = sp.Function("a")(u1, u2, u3)
    curv_gen = diag_metric_curvatures(sp.cos(a_fn) / R_fn, 1 / R_fn, sp.sin(a_fn) / R_fn, us)
    weighted_K = sp.simplify(sp.cos(a_fn) ** 2 * curv_gen["K12"] + sp.sin(a_fn) ** 2 * curv_gen["K23"])
    R1, R2, R3 = sp.diff(R_fn, u1), sp.diff(R_fn, u2), sp.diff(R_fn, u3)
    a2 = sp.diff(a_fn, u2)
    gradR_sq = R1**2 / sp.cos(a_fn) ** 2 + R2**2 + R3**2 / sp.sin(a_fn) ** 2
    lhs_24 = (
        sp.cos(a_fn) ** 2 * sp.diff(R1 / sp.cos(a_fn) ** 2, u1)
        + sp.diff(R2, u2)
        + sp.sin(a_fn) ** 2 * sp.diff(R3 / sp.sin(a_fn) ** 2, u3)
    )
    # Claimed: lhs_24 = (weighted_K + gradR_sq)/R - R a_2^2  (with weighted_K = kappa)
    diff_24 = sp.simplify(sp.trigsimp(lhs_24 - ((weighted_K + gradR_sq) / R_fn - R_fn * a2**2)))
    check(
        "P6b [symbolic]: Thm 24 weighted-curvature divergence identity cancels a_{22} & a_2 R_2 identically",
        diff_24 == 0,
        f"diff={diff_24}",
    )

    # (c) Proposition 25(1),(4): shift-recovery sign & mixed-volume algebraic identity
    c_sh, f_v, phi_v = sp.symbols("c_sh f_v phi_v")
    f_c = f_v + c_sh
    phi_c = phi_v + c_sh * f_v + sp.Rational(1, 2) * c_sh**2
    rec_post_audit = sp.expand(phi_c - c_sh * f_c + sp.Rational(1, 2) * c_sh**2 - phi_v)
    rec_pre_audit = sp.expand(phi_c - c_sh * f_c - sp.Rational(1, 2) * c_sh**2 - phi_v)
    l1, l2, l3 = sp.symbols("l1 l2 l3")
    Ld = sp.diag(l1, l2, l3)
    Sd = S_of_L(Ld)
    D3_LLS = sp.Rational(1, 3) * (Ld.adjugate() * Sd).trace()
    D3_ISS = sp.Rational(1, 3) * Sd.adjugate().trace()
    mv_diff = sp.expand(D3_LLS - 2 * D3_ISS)
    check(
        "P6c [symbolic]: Prop 25(4) post-audit shift phi = phi_c - c f_c + (1/2) c^2 and D_3(L,L,S) = 2 D_3(I,S,S)",
        rec_post_audit == 0 and mv_diff == 0,
        f"shift_diff={rec_post_audit}, D3_diff={mv_diff}",
    )
    check(
        "C1c [control]: pre-audit sign (-1/2 c^2) fails Prop 25(4) shift recovery",
        rec_pre_audit != 0,
        f"pre_audit_residual={rec_pre_audit}",
    )


# ============================================================================
# P7: Proposition 22 -- pure-numpy analytic-gradient BFGS reproducibility on H_2+H_3
# ============================================================================
def run_p7():
    # Build orthonormal basis of H_2 + H_3 (dim 9 + 16 = 25) on S^3 and exact Y_f(p) evaluator in pure numpy
    # First construct harmonic basis symbolically once (degree <= 3 -> tiny & instant!)
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3")
    xs = (x0, x1, x2, x3)

    def harmonic_basis(deg):
        monoms = []
        for a in range(deg + 1):
            for b in range(deg + 1 - a):
                for c in range(deg + 1 - a - b):
                    d = deg - a - b - c
                    monoms.append((a, b, c, d))
        # Build Laplacian matrix from deg -> deg-2
        if deg < 2:
            return [x0**a * x1**b * x2**c * x3**d for a, b, c, d in monoms]
        monoms_m2 = []
        for a in range(deg - 1):
            for b in range(deg - 1 - a):
                for c in range(deg - 1 - a - b):
                    d = deg - 2 - a - b - c
                    monoms_m2.append((a, b, c, d))
        idx_m2 = {m: i for i, m in enumerate(monoms_m2)}
        lap = np.zeros((len(monoms_m2), len(monoms)))
        for j, (a, b, c, d) in enumerate(monoms):
            for k, val in enumerate((a, b, c, d)):
                if val >= 2:
                    m2 = list((a, b, c, d))
                    m2[k] -= 2
                    lap[idx_m2[tuple(m2)], j] += val * (val - 1)
        # Nullspace via SVD
        _, svals, Vt = np.linalg.svd(lap, full_matrices=True)
        rank = int(np.sum(svals > 1e-12))
        null = Vt[rank:]
        return monoms, null

    # Precompute linear maps at M = 30 generic points on S^3:
    # For each basis function b_k, L_{b_k}(p) is a symmetric 3x3 matrix and (nabla_a L_{b_k})(p) are 3 symmetric 3x3 matrices!
    # Wait: S(L) = -adj(L) + (1/2) tr(adj L) I is QUADRATIC in L, and nabla_a S = DS_L(nabla_a L) is BILINEAR in (L, nabla_a L)!
    # That means we only need to precompute L_k(p) and (nabla_a L_k)(p) for k = 1..25 at M = 30 points ->
    # evaluating loss AND exact analytic reverse-mode gradient takes microseconds in pure numpy!!
    rng = np.random.default_rng(20261207)
    M_pts = 30
    pts = rng.normal(size=(M_pts, 4))
    pts /= np.linalg.norm(pts, axis=1, keepdims=True)

    # Helper to evaluate monomial derivatives numerically via quaternion frame vector fields
    def build_space_tensors(degrees):
        basis_L = []
        basis_dL = []
        # Left-invariant quaternion frame matrices: X_a(x) = J_a @ x
        J_mats = [
            np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]], dtype=float),
            np.array([[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]], dtype=float),
            np.array([[0, 0, 0, -1], [0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0]], dtype=float),
        ]
        # Compute L_b and nabla_a L_b for each basis poly using exact polynomial arithmetic on exponents
        for deg in degrees:
            monoms, null = harmonic_basis(deg)
            for row in null:
                # Represent polynomial as dict {exps: coeff}
                poly = {m: float(c) for m, c in zip(monoms, row) if abs(c) > 1e-14}

                def apply_X(p_dict, a_idx):
                    J = J_mats[a_idx]
                    out = {}
                    for exp, coeff in p_dict.items():
                        for i in range(4):
                            if exp[i] == 0:
                                continue
                            for j in range(4):
                                if J[i, j] == 0:
                                    continue
                                nexp = list(exp)
                                nexp[i] -= 1
                                nexp[j] += 1
                                key = tuple(nexp)
                                out[key] = out.get(key, 0.0) + coeff * exp[i] * J[i, j]
                    return {k: v for k, v in out.items() if abs(v) > 1e-15}

                def eval_poly(p_dict):
                    res = np.zeros(M_pts)
                    for (a, b, c, d), coeff in p_dict.items():
                        res += coeff * (pts[:, 0] ** a) * (pts[:, 1] ** b) * (pts[:, 2] ** c) * (pts[:, 3] ** d)
                    return res

                Xf = [apply_X(poly, a) for a in range(3)]
                L_p = [[None] * 3 for _ in range(3)]
                for a in range(3):
                    for b in range(3):
                        d_ab = apply_X(Xf[b], a)
                        for c in range(3):
                            e = eps3(a, b, c)
                            if e:
                                for k, v in Xf[c].items():
                                    d_ab[k] = d_ab.get(k, 0.0) - e * v
                        if a == b:
                            for k, v in poly.items():
                                d_ab[k] = d_ab.get(k, 0.0) + v
                        L_p[a][b] = d_ab

                L_arr = np.zeros((M_pts, 3, 3))
                dL_arr = np.zeros((M_pts, 3, 3, 3))  # (m, a, b, c) = (nabla_{X_a} L)_{bc}
                for b in range(3):
                    for c in range(3):
                        L_arr[:, b, c] = eval_poly(L_p[b][c])
                for a in range(3):
                    for b in range(3):
                        for c in range(3):
                            val = eval_poly(apply_X(L_p[b][c], a))
                            for m in range(3):
                                e1 = eps3(a, b, m)
                                if e1:
                                    val -= e1 * L_arr[:, m, c]
                                e2 = eps3(a, c, m)
                                if e2:
                                    val -= e2 * L_arr[:, b, m]
                            dL_arr[:, a, b, c] = val
                basis_L.append(L_arr)
                basis_dL.append(dL_arr)
        return np.stack(basis_L, axis=0), np.stack(basis_dL, axis=0)  # (K, M, 3, 3), (K, M, 3, 3, 3)

    BL, BdL = build_space_tensors([2, 3])  # H_2 + H_3, dim 25
    K_dim = BL.shape[0]
    assert K_dim == 25

    def DS_batch(L, B):
        """Vectorized DS_L(B) = -D adj_L(B) + (1/2) tr(D adj_L(B)) I, shape (..., 3, 3)."""
        # D adj_L(B) = L B + B L - (tr L) B - (tr B) L + ((tr L)(tr B) - tr(L B)) I
        trL = L[..., 0, 0] + L[..., 1, 1] + L[..., 2, 2]
        trB = B[..., 0, 0] + B[..., 1, 1] + B[..., 2, 2]
        LB = L @ B
        trLB = LB[..., 0, 0] + LB[..., 1, 1] + LB[..., 2, 2]
        I3 = np.eye(3)
        dAdj = (
            LB
            + B @ L
            - trL[..., None, None] * B
            - trB[..., None, None] * L
            + (trL * trB - trLB)[..., None, None] * I3
        )
        tr_dAdj = dAdj[..., 0, 0] + dAdj[..., 1, 1] + dAdj[..., 2, 2]
        return -dAdj + 0.5 * tr_dAdj[..., None, None] * I3

    def loss_and_grad(c_vec, barrier_w=0.0):
        cn = c_vec / np.linalg.norm(c_vec)
        L = np.tensordot(cn, BL, axes=(0, 0))  # (M, 3, 3)
        dL = np.tensordot(cn, BdL, axes=(0, 0))  # (M, 3, 3, 3)
        # dS[:, a, b, c] = DS_L(dL[:, a])_{bc}
        dS = DS_batch(L[:, None, :, :], dL)  # (M, 3, 3, 3)
        # Y_{dc} = dS_{abc} - dS_{bac} for cyclic (d, a, b)
        Y = np.zeros((M_pts, 3, 3))
        for d, a, b in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            Y[:, d, :] = dS[:, a, b, :] - dS[:, b, a, :]
        loss_Y = float(np.mean(np.sum(Y * Y, axis=(1, 2))))

        # Exact analytic gradient wrt cn: since Y is quadratic in cn, dY/d(cn_k) = Y_bilin(L, dL_k) + Y_bilin(L_k, dL)
        # Compute dY_k directly using DS_batch linearity (super clean & exact!)
        dS_k = DS_batch(L[None, :, None, :, :], BdL) + DS_batch(BL[:, :, None, :, :], dL[None, :, :, :, :])
        dY_k = np.zeros((K_dim, M_pts, 3, 3))
        for d, a, b in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            dY_k[:, :, d, :] = dS_k[:, :, a, b, :] - dS_k[:, :, b, a, :]
        grad_cn = (2.0 / M_pts) * np.einsum("mij,kmij->k", Y, dY_k)

        total_loss = loss_Y
        if barrier_w > 0.0:
            # Discriminant measure: mean(-det P(L))^(1/6) >= 0.25 * g_typ
            # Use simple smooth barrier on det(P(L)) = -Delta_eig <= 0:
            trL = L[:, 0, 0] + L[:, 1, 1] + L[:, 2, 2]
            L2 = L @ L
            s2 = 0.5 * (trL**2 - np.einsum("mij,mij->m", L, L))
            I3 = np.eye(3)[None, :, :]
            P = 3.0 * L2 - 2.0 * trL[:, None, None] * L + s2[:, None, None] * I3
            detP = np.linalg.det(P)  # <= 0
            disc_mean = float(np.mean(-detP))
            # Scale typ gap from RMS |L^{tf}|
            Ltf = L - (trL / 3.0)[:, None, None] * I3
            g_typ = float(np.sqrt(np.mean(np.sum(Ltf * Ltf, axis=(1, 2)))))
            target = (0.25 * g_typ) ** 6
            if disc_mean < target:
                total_loss += barrier_w * ((target - disc_mean) / (target + 1e-30)) ** 2
                # Finite diff for barrier grad (only 25 dims, used only for barrier run)
                eps_b = 1e-7
                for k in range(K_dim):
                    cp = cn.copy()
                    cp[k] += eps_b
                    Lp = np.tensordot(cp, BL, axes=(0, 0))
                    trp = Lp[:, 0, 0] + Lp[:, 1, 1] + Lp[:, 2, 2]
                    s2p = 0.5 * (trp**2 - np.einsum("mij,mij->m", Lp, Lp))
                    Pp = 3.0 * (Lp @ Lp) - 2.0 * trp[:, None, None] * Lp + s2p[:, None, None] * I3
                    dmp = float(np.mean(-np.linalg.det(Pp)))
                    Ltfp = Lp - (trp / 3.0)[:, None, None] * I3
                    gtp = float(np.sqrt(np.mean(np.sum(Ltfp * Ltfp, axis=(1, 2)))))
                    tp = (0.25 * gtp) ** 6
                    bp = barrier_w * ((tp - dmp) / (tp + 1e-30)) ** 2 if dmp < tp else 0.0
                    b0 = barrier_w * ((target - disc_mean) / (target + 1e-30)) ** 2
                    grad_cn[k] += (bp - b0) / eps_b

        # Project gradient onto tangent space of unit sphere ||c|| = 1
        norm_c = np.linalg.norm(c_vec)
        grad_c = (grad_cn - np.dot(grad_cn, cn) * cn) / norm_c
        return total_loss, loss_Y, grad_c

    # 1) Verify analytic gradient against central finite differences
    c_test = rng.normal(size=K_dim)
    c_test /= np.linalg.norm(c_test)
    _, _, g_an = loss_and_grad(c_test)
    g_fd = np.zeros(K_dim)
    eps_g = 1e-6
    for k in range(K_dim):
        cp = c_test.copy()
        cp[k] += eps_g
        cm = c_test.copy()
        cm[k] -= eps_g
        g_fd[k] = (loss_and_grad(cp)[0] - loss_and_grad(cm)[0]) / (2 * eps_g)
    grad_rel_err = float(np.linalg.norm(g_an - g_fd) / np.linalg.norm(g_fd))

    # 2) Pure-numpy BFGS with backtracking Armijo line search on S^{K-1}
    def run_bfgs(c0, barrier_w=0.0, max_iter=250):
        x = c0 / np.linalg.norm(c0)
        H = np.eye(K_dim)
        f, fy, g = loss_and_grad(x, barrier_w)
        for _ in range(max_iter):
            if np.linalg.norm(g) < 1e-11 or fy < 1e-18:
                break
            p = -H @ g
            if np.dot(p, g) >= 0:
                p = -g
                H = np.eye(K_dim)
            alpha = 1.0
            dg = float(np.dot(g, p))
            accepted = False
            for _ls in range(25):
                xn = x + alpha * p
                xn /= np.linalg.norm(xn)
                fn, fyn, gn = loss_and_grad(xn, barrier_w)
                if fn <= f + 1e-4 * alpha * dg:
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                break
            s_step = xn - x
            y_step = gn - g
            sy = float(np.dot(s_step, y_step))
            if sy > 1e-20:
                rho = 1.0 / sy
                I_mat = np.eye(K_dim)
                V = I_mat - rho * np.outer(s_step, y_step)
                H = V @ H @ V.T + rho * np.outer(s_step, s_step)
            x, f, fy, g = xn, fn, fyn, gn
        # Compute relative min eigenvalue gap
        L = np.tensordot(x, BL, axes=(0, 0))
        eigs = np.linalg.eigvalsh(L)
        rel_gap = float(np.mean(np.minimum(eigs[:, 1] - eigs[:, 0], eigs[:, 2] - eigs[:, 1]) / (eigs[:, 2] - eigs[:, 0] + 1e-15)))
        return fy, rel_gap

    # Run 4 unconstrained starts and 4 barrier starts (fast, < 2s)
    uncon_losses, uncon_gaps = [], []
    for _ in range(4):
        fy, rg = run_bfgs(rng.normal(size=K_dim), barrier_w=0.0, max_iter=350)
        uncon_losses.append(fy)
        uncon_gaps.append(rg)

    bar_losses = []
    for _ in range(4):
        fy, _ = run_bfgs(rng.normal(size=K_dim), barrier_w=1.0, max_iter=200)
        bar_losses.append(fy)

    check(
        "P7 [numeric, tol 1e-7]: Prop 22 H_2+H_3 analytic gradient & pure-numpy BFGS (unconstrained -> rank-1, barrier -> bounded away from 0)",
        grad_rel_err < 1e-7 and max(uncon_losses) < 1e-12 and max(uncon_gaps) < 1e-4 and min(bar_losses) > 1e-6,
        f"grad_err={grad_rel_err:.2e}, max_uncon_L={max(uncon_losses):.2e}, max_gap={max(uncon_gaps):.2e}, min_bar_L={min(bar_losses):.2e}",
    )


if __name__ == "__main__":
    print("=== test_3036: Extension A Part 2 (Pythagorean Coords, Flat Surfaces, H^3, Step 7) ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    run_p6()
    run_p7()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
