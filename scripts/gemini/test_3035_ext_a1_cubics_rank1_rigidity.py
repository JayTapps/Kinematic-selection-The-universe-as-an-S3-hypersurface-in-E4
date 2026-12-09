"""test_3035 -- Extension A Part 1 (Vol. 1 Prop 10, Thm 11, Prop 15; Vol. 2 Thm 16 Rev., Thm 18): cubics and rank-1 rigidity.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol1_Extensions_BC_A.md
    (Proposition 10, Theorem 11, Proposition 15(2)-(4))
  - working docs/current/gemini_extended_maths_07dec26/Vol2_Extensions_ADE.md
    (Theorem 16 (Revised), Theorem 18)

Conventions:
  - On unit round S^3 subset R^4, L_f = nabla^2 f + f gamma, S_f = -adj_gamma(L_f) + (1/2) sigma_2(L_f) gamma,
    Y_f = * Cod_gamma(S_f), i.e. (Y_f)_{dc} = (1/2) eps_d^{ab} (Cod_gamma S_f)_{abc}.
  - Global left-invariant quaternion orthonormal frame on S^3:
      X_1 = (-x_1, x_0, x_3, -x_2),  X_2 = (-x_2, -x_3, x_0, x_1),  X_3 = (-x_3, x_2, -x_1, x_0),
    with [X_a, X_b] = 2 eps_{abc} X_c and nabla_{X_a} X_b = eps_{abc} X_c (constant-curvature +1).
    At p = (0, 0, 0, 1): X_1(p) = +d/dx_2, X_2(p) = -d/dx_1, X_3(p) = -d/dx_0.

Claims registered before the run:
  P1 [symbolic] Proposition 10: on flat R^3, F = x0 x1 x2 has S_F = D^2 phi_flat (so Cod_delta S_F = 0);
     on round S^3 in orthographic coordinates near (0,0,0,1), Y_f vanishes through order 2 and has exact
     leading order-3 jet (Y_f)^{(3)}_{12} = (Y_f)^{(3)}_{21} = 6 x0 (x2^2 - x1^2) (and cyclic),
     (Y_f)^{(3)}_{ii} = 0, symmetric, traceless, divergence-free, and tr(L_f^{(1)} Y_f^{(3)}) = 0.
  P2 [symbolic] Theorem 11: exact linearisation DS_{f_0}(u) around general zonal f_0(r) in hyperspherical
     coordinates; for shell harmonics u = a(r) Y_l on S^2, Cod_gamma(DS_{f_0}(u)) == 0 identically for
     l = 0, 1 and arbitrary a(r), while for l = 2, 3 the tangential S^2 component equals
     (1/2)(l-1)(l+2) alpha(r) a(r) (hat_nabla_A Y_l hat_gamma_{BC} - hat_nabla_B Y_l hat_gamma_{AC}).
  P3 [exact] Theorem 16 (Revised): on the non-zonal cone f_0 = x_0^2 / (1 + x_1/3) at the rational point
     p = (1/5, 2/5, 2/5, 4/5) on S^3, Cod_gamma(DS_{f_0}(u))(p) == 0 for all 7 affine-on-rulings
     perturbations {v s^3, s^2, s^3, x_1 s^2, x_2 s, x_2 s^2, x_3 s^2}; plus exact 2D Bochner identity
     |Cod_{S^2} M|^2 = 2 |div_{S^2} M|^2 on S^2 for general trace-free symmetric M.
  P4 [symbolic] Proposition 15(2): exact algebraic shift identity S(c I + B) = (1/2) c^2 I + c B + S(B)
     and quadratic invariant sigma_2(S(L)) = sigma_1(L) sigma_3(L) - (1/4) sigma_2(L)^2.
  P5 [symbolic] Theorem 18 (complete H_3(S^3) classification in quaternion frame):
     (a) Exact 0-jet Y_0 at p = (0,0,0,1) matches all 6 claimed formulas;
     (b) Case 1 (umbilic q0=q1=q2=-a): exact 2-jet curl formula forces C == 0;
     (c) Case 2 (distinct q0, q1, q2): exact 1-jet gives -4(q1-q2)(S+6q0), 4(q0-q2)(S+6q1),
         4(q0-q1)(S+6q2) with identical S, contradiction;
     (d) Case 3 (q0 = q1 != q2): exact 2-jet gives -12 c_{120}(3q0+2q2), 24 c_{120}(2q0+3q2),
         -12 c_{210}(3q0+2q2), 24 c_{210}(2q0+3q2), forcing c_{120}=c_{210}=0 and O(2)-invariance,
         with exact rotated zonal solution q2 = -4 q0, c_{201} = sqrt(5) q0 giving Y_f == 0 everywhere.
  C1 [control, must fail] Theorem 16 non-affine perturbations u = x_2^2 and u = x_2 x_3 give
     Cod_gamma(DS_{f_0}(u))(p) != 0; Theorem 18 Case 3 with wrong coefficient c_{201} = q0 (instead of
     sqrt(5) q0) gives Y_f != 0; Proposition 10 on S^3 has Y_f != 0 (unlike flat R^3).
"""

import sys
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
    """S(L) = -adj(L) + (1/2) sigma_2(L) I for a 3x3 matrix L."""
    adjL = L.adjugate()
    sig2 = adjL.trace()
    return -adjL + sp.Rational(1, 2) * sig2 * sp.eye(3)


# ============================================================================
# Quaternion frame helpers on S^3 subset R^4
# ============================================================================
X0, X1, X2, X3 = sp.symbols("x0 x1 x2 x3")
X_VARS = (X0, X1, X2, X3)


def quat_dir_deriv(a, expr):
    """Apply left-invariant orthonormal frame vector field X_a (a in {0,1,2}) to expr(x0,x1,x2,x3)."""
    x0, x1, x2, x3 = X_VARS
    if a == 0:  # X_1 = (-x1, x0, x3, -x2)
        vec = (-x1, x0, x3, -x2)
    elif a == 1:  # X_2 = (-x2, -x3, x0, x1)
        vec = (-x2, -x3, x0, x1)
    else:  # X_3 = (-x3, x2, -x1, x0)
        vec = (-x3, x2, -x1, x0)
    return sum(vec[i] * sp.diff(expr, X_VARS[i]) for i in range(4))


def quat_L_matrix(f_expr):
    """(L_f)_{ab} = X_a(X_b f) - sum_c eps_{abc} X_c f + f delta_{ab}."""
    Xf = [quat_dir_deriv(b, f_expr) for b in range(3)]
    L = sp.zeros(3, 3)
    for a in range(3):
        for b in range(3):
            val = quat_dir_deriv(a, Xf[b])
            for c in range(3):
                e = eps3(a, b, c)
                if e:
                    val -= e * Xf[c]
            if a == b:
                val += f_expr
            L[a, b] = val
    return L


def quat_cov_deriv_sym(T, a, b, c):
    """(nabla_{X_a} T)_{bc} = X_a(T_{bc}) - sum_m (eps_{abm} T_{mc} + eps_{acm} T_{bm})."""
    val = quat_dir_deriv(a, T[b, c])
    for m in range(3):
        e1 = eps3(a, b, m)
        if e1:
            val -= e1 * T[m, c]
        e2 = eps3(a, c, m)
        if e2:
            val -= e2 * T[b, m]
    return val


def quat_Y_from_S(S_mat):
    """Y_{dc} = (1/2) sum_{a,b} eps_{dab} ((nabla_a S)_{bc} - (nabla_b S)_{ac})."""
    Y = sp.zeros(3, 3)
    cyclic = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    for d, a, b in cyclic:
        for c in range(3):
            Y[d, c] = quat_cov_deriv_sym(S_mat, a, b, c) - quat_cov_deriv_sym(S_mat, b, a, c)
    return Y


# ============================================================================
# P1: Proposition 10 (flat x0 x1 x2 vs S^3 curvature obstruction 3-jet)
# ============================================================================
def run_p1():
    x0, x1, x2 = sp.symbols("x0 x1 x2")
    xs = [x0, x1, x2]
    F_flat = x0 * x1 * x2
    H_flat = sp.Matrix(3, 3, lambda i, j: sp.diff(F_flat, xs[i], xs[j]))
    S_flat = S_of_L(H_flat)
    phi_flat = (
        -sp.Rational(1, 4) * (x0**2 * x1**2 + x1**2 * x2**2 + x2**2 * x0**2)
        + sp.Rational(1, 24) * (x0**4 + x1**4 + x2**4)
    )
    H_phi = sp.Matrix(3, 3, lambda i, j: sp.diff(phi_flat, xs[i], xs[j]))
    flat_diff = sp.simplify(S_flat - H_phi)

    # On S^3 in orthographic coordinates: gamma_{ij} = delta_{ij} + x_i x_j / (1 - r^2),
    # gamma^{ij} = delta^{ij} - x_i x_j, Gamma^k_{ij} = x_k gamma_{ij}.
    # Compute exact Y_f up to degree 3 in (x0, x1, x2) via scaling x -> t x and series in t!
    t = sp.Symbol("t")
    r2 = x0**2 + x1**2 + x2**2
    gamma_dn = sp.Matrix(
        3, 3, lambda i, j: (1 if i == j else 0) + t**2 * xs[i] * xs[j] / (1 - t**2 * r2)
    )
    gamma_up = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) - t**2 * xs[i] * xs[j])

    # f = t^3 x0 x1 x2; (L_f)_{ij} = d_i d_j f + (f - x.df) gamma_{ij} (where d_i is w.r.t. t*x_i)
    # Better: work directly in unscaled xs and truncate Taylor polynomials by total degree <= 5.
    def trunc(expr, deg):
        poly = sp.Poly(sp.expand(expr), x0, x1, x2)
        res = sp.Integer(0)
        for monom, coeff in poly.terms():
            if sum(monom) <= deg:
                res += coeff * x0 ** monom[0] * x1 ** monom[1] * x2 ** monom[2]
        return res

    # gamma_dn up to deg 4: delta_{ij} + x_i x_j + r^2 x_i x_j
    g_dn = sp.Matrix(
        3, 3, lambda i, j: (1 if i == j else 0) + xs[i] * xs[j] + r2 * xs[i] * xs[j]
    )
    g_up = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) - xs[i] * xs[j])
    # Exact (L_f)_{ij} up to deg 5: f = x0 x1 x2, x.df = 3f => f - x.df = -2f
    L_dn = sp.Matrix(3, 3, lambda i, j: trunc(H_flat[i, j] - 2 * F_flat * g_dn[i, j], 5))
    # Endomorphism L^i_j = g^{ik} L_{kj} up to deg 5
    L_mix = sp.Matrix(3, 3, lambda i, j: trunc(sum(g_up[i, k] * L_dn[k, j] for k in range(3)), 5))
    # S^i_j = -adj(L_mix)^i_j + (1/2) sigma_2(L_mix) delta^i_j up to deg 4
    adj_L = L_mix.adjugate().applyfunc(lambda e: trunc(e, 4))
    sig2_L = trunc(adj_L.trace(), 4)
    S_mix = sp.Matrix(
        3, 3, lambda i, j: trunc(-adj_L[i, j] + (sp.Rational(1, 2) * sig2_L if i == j else 0), 4)
    )
    # Lower first index: S_{ij} = g_{ik} S^k_j up to deg 4
    S_dn = sp.Matrix(3, 3, lambda i, j: trunc(sum(g_dn[i, k] * S_mix[k, j] for k in range(3)), 4))

    # Christoffel Gamma^k_{ij} = x_k g_{ij} up to deg 3
    def Gam(k, i, j):
        return trunc(xs[k] * g_dn[i, j], 3)

    # Codazzi (Cod S)_{abc} = d_a S_{bc} - d_b S_{ac} - Gamma^k_{ac} S_{bk} + Gamma^k_{bc} S_{ak} up to deg 3
    def Cod_S(a, b, c):
        val = sp.diff(S_dn[b, c], xs[a]) - sp.diff(S_dn[a, c], xs[b])
        for k in range(3):
            val -= Gam(k, a, c) * S_dn[b, k] - Gam(k, b, c) * S_dn[a, k]
        return trunc(val, 3)

    # Dual Y_{dc} = (1/2) eps_{dab} (Cod S)_{abc} up to deg 3 (since det g = 1 + O(r^2) and Cod S = O(r^3),
    # the leading deg-3 jet of Y_{dc} uses flat eps_{dab}!)
    Y_jet3 = sp.Matrix(
        3,
        3,
        lambda d, c: sp.expand(
            sp.Rational(1, 2) * sum(eps3(d, a, b) * Cod_S(a, b, c) for a in range(3) for b in range(3))
        ),
    )
    expected_Y3 = sp.Matrix(
        [
            [0, 6 * x2 * (x1**2 - x0**2), 6 * x1 * (x0**2 - x2**2)],
            [6 * x2 * (x1**2 - x0**2), 0, 6 * x0 * (x2**2 - x1**2)],
            [6 * x1 * (x0**2 - x2**2), 6 * x0 * (x2**2 - x1**2), 0],
        ]
    )
    # Check signs on cyclic permutations: (0,1,2): Y_{12} = 6 x0 (x2^2 - x1^2),
    # cyclic shift 0->1->2->0 gives Y_{20} = 6 x1 (x0^2 - x2^2), Y_{01} = 6 x2 (x1^2 - x0^2).
    diff_Y3 = sp.simplify(Y_jet3 - expected_Y3)
    div_Y3 = [sp.simplify(sum(sp.diff(Y_jet3[a, c], xs[a]) for a in range(3))) for c in range(3)]
    tr_LY3 = sp.simplify((H_flat * Y_jet3).trace())

    check(
        "P1a [symbolic]: Prop 10 flat R^3 solution F=x0*x1*x2 satisfies S_F = D^2 phi_flat",
        flat_diff == sp.zeros(3, 3),
        "S_flat - D^2 phi_flat == 0",
    )
    check(
        "P1b [symbolic]: Prop 10 S^3 obstruction leading 3-jet Y_f^{(3)} matches exact formula + consistency identities",
        diff_Y3 == sp.zeros(3, 3)
        and Y_jet3.trace() == 0
        and Y_jet3 == Y_jet3.T
        and all(v == 0 for v in div_Y3)
        and tr_LY3 == 0,
        f"Y_12={Y_jet3[1,2]}, div={div_Y3}, tr(L1 Y3)={tr_LY3}",
    )
    check(
        "C1a [control]: Prop 10 flat cubic F=x0*x1*x2 fails Cod_gamma S_f = 0 on S^3 (Y_f^{(3)} != 0)",
        Y_jet3 != sp.zeros(3, 3),
        f"Y_12^{(3)}={Y_jet3[1,2]} != 0",
    )


# ============================================================================
# P2: Theorem 11 (exact linearisation around general zonal f_0(r) & l=0,1,2,3 modes)
# ============================================================================
def run_p2():
    # Part 1: pointwise algebraic linearisation DS_{f_0}(u) around L_0 = diag(psi + alpha, psi, psi)
    psi, alpha = sp.symbols("psi alpha")
    b11, b12, b13, b22, b23, b33, t = sp.symbols("b11 b12 b13 b22 b23 b33 t")
    L0 = sp.diag(psi + alpha, psi, psi)
    B = sp.Matrix([[b11, b12, b13], [b12, b22, b23], [b13, b23, b33]])
    DS_def = S_of_L(L0 + t * B).applyfunc(lambda e: sp.simplify(sp.diff(e, t).subs(t, 0)))
    DS_claimed = psi * B + alpha * sp.Matrix(
        [
            [sp.Rational(1, 2) * (b22 + b33), 0, 0],
            [0, sp.Rational(1, 2) * (b22 - b33), b23],
            [0, b23, sp.Rational(1, 2) * (b33 - b22)],
        ]
    )
    check(
        "P2a [symbolic]: Thm 11(1) closed-form linearisation DS_{f_0}(u) matches d/dt S(L_0 + t B)",
        sp.simplify(DS_def - DS_claimed) == sp.zeros(3, 3),
        "all 9 components match identically",
    )

    # Part 2: full coordinate computation on S^3 with metric dr^2 + sin^2(r) (dth^2 + sin^2(th) dph^2)
    r, th, ph = sp.symbols("r th ph", real=True)
    f0 = sp.Function("f0")(r)
    a_fn = sp.Function("a")(r)
    coords = [r, th, ph]
    g = sp.diag(1, sp.sin(r) ** 2, sp.sin(r) ** 2 * sp.sin(th) ** 2)
    ginv = sp.diag(1, 1 / sp.sin(r) ** 2, 1 / (sp.sin(r) ** 2 * sp.sin(th) ** 2))

    # Christoffel symbols Gamma^k_{ij}
    Gam = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                val = sp.Rational(1, 2) * ginv[k, k] * (
                    sp.diff(g[k, j], coords[i]) + sp.diff(g[k, i], coords[j]) - sp.diff(g[i, j], coords[k])
                )
                Gam[k][i][j] = sp.simplify(val)

    def hess_L(fn):
        """(L_fn)_{ij} = d_i d_j fn - Gamma^k_{ij} d_k fn + fn g_{ij}."""
        df = [sp.diff(fn, coords[i]) for i in range(3)]
        M = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                val = sp.diff(df[j], coords[i]) - sum(Gam[k][i][j] * df[k] for k in range(3)) + fn * g[i, j]
                M[i, j] = sp.simplify(val)
        return M

    def cod_tensor(T):
        """(Cod T)_{abc} = d_a T_{bc} - d_b T_{ac} - Gamma^k_{ac} T_{bk} + Gamma^k_{bc} T_{ak}."""
        res = {}
        for a in range(3):
            for b in range(a + 1, 3):
                for c in range(3):
                    val = sp.diff(T[b, c], coords[a]) - sp.diff(T[a, c], coords[b])
                    for k in range(3):
                        val -= Gam[k][a][c] * T[b, k] - Gam[k][b][c] * T[a, k]
                    res[(a, b, c)] = sp.simplify(val)
        return res

    psi_r = sp.cot(r) * sp.diff(f0, r) + f0
    alpha_r = sp.diff(f0, r, 2) - sp.cot(r) * sp.diff(f0, r)

    # Test l = 0, 1, 2, 3 zonal harmonics on S^2 (Legendre polynomials in cos(th))
    Y_harm = {
        0: sp.Integer(1),
        1: sp.cos(th),
        2: sp.Rational(1, 2) * (3 * sp.cos(th) ** 2 - 1),
        3: sp.Rational(1, 2) * (5 * sp.cos(th) ** 3 - 3 * sp.cos(th)),
    }
    hat_g = sp.diag(1, sp.sin(th) ** 2)  # S^2 metric in (th, ph)

    l01_ok = True
    l23_ok = True
    for ell, Yl in Y_harm.items():
        u = a_fn * Yl
        B_dn = hess_L(u)
        # Build DS_{f_0}(u)_{ij} in coordinate basis:
        # B_perp has components B_{AB} (A,B in {1,2}); tr_{S^2}(B_perp) = g^{11} B_{11} + g^{22} B_{22}
        tr_S2 = ginv[1, 1] * B_dn[1, 1] + ginv[2, 2] * B_dn[2, 2]
        W_dn = sp.zeros(3, 3)
        W_dn[0, 0] = sp.Rational(1, 2) * alpha_r * tr_S2
        for A in (1, 2):
            for B_idx in (1, 2):
                W_dn[A, B_idx] = alpha_r * (B_dn[A, B_idx] - sp.Rational(1, 2) * tr_S2 * g[A, B_idx])
        S1_dn = (psi_r * B_dn + W_dn).applyfunc(sp.simplify)
        cod = cod_tensor(S1_dn)
        if ell in (0, 1):
            for key, val in cod.items():
                if sp.simplify(sp.trigsimp(val)) != 0:
                    l01_ok = False
        else:
            # Check tangential S^2 component (A=1=th, B=2=ph, C=2=ph):
            # Claimed: (1/2)(l-1)(l+2) alpha(r) a(r) (d_th Y_l * hat_g_{ph,ph} - d_ph Y_l * hat_g_{th,ph})
            claimed_122 = sp.Rational(1, 2) * (ell - 1) * (ell + 2) * alpha_r * a_fn * (
                sp.diff(Yl, th) * hat_g[1, 1]
            )
            diff_122 = sp.simplify(sp.trigsimp(cod[(1, 2, 2)] - claimed_122))
            if diff_122 != 0 or sp.simplify(cod[(1, 2, 1)]) != 0:
                l23_ok = False

    check(
        "P2b [symbolic]: Thm 11(2) Cod_gamma(DS_{f_0}(a(r) Y_l)) == 0 identically for l=0, 1 and arbitrary f0(r), a(r)",
        l01_ok,
        "all 9 independent Codazzi components vanish identically for l=0 and l=1",
    )
    check(
        "P2c [symbolic]: Thm 11(2) tangential S^2 component for l=2, 3 matches (1/2)(l-1)(l+2) alpha a (dY ^ hat_gamma)",
        l23_ok,
        "exact symbolic match for l=2 and l=3",
    )


# ============================================================================
# P3: Theorem 16 (Revised) -- Non-zonal cone check + 2D Bochner identity on S^2
# ============================================================================
def run_p3():
    x0, x1, x2, x3 = X_VARS
    v = 1 + sp.Rational(1, 3) * x1
    s_var = x0 / v
    f0 = x0**2 / v
    pt = {x0: sp.Rational(1, 5), x1: sp.Rational(2, 5), x2: sp.Rational(2, 5), x3: sp.Rational(4, 5)}
    assert sum(val**2 for val in pt.values()) == 1

    # Helper: bilinear polarization DS_bilin(A, B) = S(A + B) - S(A) - S(B) (pure 3x3 arithmetic)
    def DS_bilin(A, B):
        return S_of_L(A + B) - S_of_L(A) - S_of_L(B)

    def eval_L_and_nablaL_at_pt(fn_expr):
        """Evaluate exact rational L_fn(pt) and (nabla_{X_a} L_fn)(pt) for a=0,1,2."""
        L_sym = quat_L_matrix(fn_expr)
        L_pt = L_sym.subs(pt).applyfunc(sp.simplify)
        dL_pt = []
        for a in range(3):
            M_a = sp.zeros(3, 3)
            for b in range(3):
                for c in range(3):
                    val = quat_dir_deriv(a, L_sym[b, c]).subs(pt)
                    for m in range(3):
                        e1 = eps3(a, b, m)
                        if e1:
                            val -= e1 * L_pt[m, c]
                        e2 = eps3(a, c, m)
                        if e2:
                            val -= e2 * L_pt[b, m]
                    M_a[b, c] = sp.simplify(val)
            dL_pt.append(M_a)
        return L_pt, dL_pt

    L0_pt, dL0_pt = eval_L_and_nablaL_at_pt(f0)
    # Check f0 itself solves Cod_gamma(S_{f0}) = 0 at pt: (nabla_a S0) = DS_bilin(L0, nabla_a L0)
    dS0_pt = [DS_bilin(L0_pt, dL0_pt[a]) for a in range(3)]
    Y0_pt = sp.zeros(3, 3)
    for d, a, b in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for c in range(3):
            Y0_pt[d, c] = sp.simplify(dS0_pt[a][b, c] - dS0_pt[b][a, c])

    def eval_Y1_at_pt(u_expr):
        Lu_pt, dLu_pt = eval_L_and_nablaL_at_pt(u_expr)
        # Since S_1 = DS_bilin(L0, Lu), nabla_a S_1 = DS_bilin(nabla_a L0, Lu) + DS_bilin(L0, nabla_a Lu)
        dS1 = [DS_bilin(dL0_pt[a], Lu_pt) + DS_bilin(L0_pt, dLu_pt[a]) for a in range(3)]
        Y1 = sp.zeros(3, 3)
        for d, a, b in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            for c in range(3):
                Y1[d, c] = sp.simplify(dS1[a][b, c] - dS1[b][a, c])
        return Y1

    affine_us = [
        ("v*s^3", v * s_var**3),
        ("s^2", s_var**2),
        ("s^3", s_var**3),
        ("x1*s^2", x1 * s_var**2),
        ("x2*s", x2 * s_var),
        ("x2*s^2", x2 * s_var**2),
        ("x3*s^2", x3 * s_var**2),
    ]
    all_zero = Y0_pt == sp.zeros(3, 3)
    for label, u_expr in affine_us:
        res = eval_Y1_at_pt(u_expr)
        if res != sp.zeros(3, 3):
            all_zero = False
    check(
        "P3a [exact]: Thm 16 (Rev.) non-zonal cone f0=x0^2/(1+x1/3) at p=(1/5,2/5,2/5,4/5): Y(f0)=0 and Y1(u)=0 for all 7 affine-on-rulings u",
        all_zero,
        "all 7 affine modes give exact rational 0",
    )

    # Controls: non-affine perturbations x2^2 and x2*x3 MUST give Y1 != 0
    ctrl_x2sq = eval_Y1_at_pt(x2**2)
    ctrl_x2x3 = eval_Y1_at_pt(x2 * x3)
    check(
        "C1b [control]: Thm 16 (Rev.) non-affine perturbations u=x2^2 and u=x2*x3 give Y1(u)(p) != 0",
        ctrl_x2sq != sp.zeros(3, 3) and ctrl_x2x3 != sp.zeros(3, 3),
        f"||Y1(x2^2)||_inf={max(abs(v) for v in ctrl_x2sq)}, ||Y1(x2*x3)||_inf={max(abs(v) for v in ctrl_x2x3)}",
    )

    # 2D Bochner identity check on S^2: |Cod_{S^2} M|^2 = 2 |div_{S^2} M|^2 for general trace-free symmetric M
    # in orthonormal frame e_1 = d_th, e_2 = (1/sin th) d_ph (connection omega^1_2 = -cos(th) d_ph = -cot(th) theta^2,
    # so Gamma^1_{22} = -cot(th), Gamma^2_{21} = +cot(th), wait: d(sin th dph) = cos th dth ^ dph = cot th th1 ^ th2
    # = -omega^2_1 ^ th1 => omega^2_1 = cot th th2, omega^1_2 = -cot th th2; nabla_{e_2} e_1 = cot th e_2, nabla_{e_2} e_2 = -cot th e_1.)
    th, ph = sp.symbols("th ph", real=True)
    p_fn = sp.Function("p")(th, ph)
    q_fn = sp.Function("q")(th, ph)
    # In orthonormal frame, M = [[p, q], [q, -p]]:
    # (nabla_{e_1} M)_{ab} = d_th M_{ab}  (since nabla_{e_1} e_a = 0)
    # (nabla_{e_2} M)_{11} = (1/sin th) d_ph p - 2 cot(th) q
    # (nabla_{e_2} M)_{12} = (1/sin th) d_ph q + 2 cot(th) p
    # (nabla_{e_2} M)_{22} = -(nabla_{e_2} M)_{11}
    n1M11 = sp.diff(p_fn, th)
    n1M12 = sp.diff(q_fn, th)
    n1M22 = -n1M11
    n2M11 = sp.diff(p_fn, ph) / sp.sin(th) - 2 * sp.cot(th) * q_fn
    n2M12 = sp.diff(q_fn, ph) / sp.sin(th) + 2 * sp.cot(th) * p_fn
    n2M22 = -n2M11

    div1 = n1M11 + n2M12
    div2 = n1M12 + n2M22
    cod121 = n1M12 - n2M11  # note n1M12 - n2M11 = n1M12 + n2M22 = div2!
    cod122 = n1M22 - n2M12  # = -(n1M11 + n2M12) = -div1!
    id_cod_div = sp.simplify(cod121 - div2) == 0 and sp.simplify(cod122 + div1) == 0

    # Also test integrated 2D Bochner on a concrete smooth nonzero trace-free symmetric tensor on S^2:
    # Take p = sin^2(th) cos(2 ph), q = sin^2(th) sin(2 ph) (smooth on S^2, vanishes to order 2 at poles!)
    sub_pq = {p_fn: sp.sin(th) ** 2 * sp.cos(2 * ph), q_fn: sp.sin(th) ** 2 * sp.sin(2 * ph)}
    div_sq = sp.simplify((div1**2 + div2**2).subs(sub_pq).doit())
    grad_sq = sp.simplify(
        (n1M11**2 + 2 * n1M12**2 + n1M22**2 + n2M11**2 + 2 * n2M12**2 + n2M22**2).subs(sub_pq).doit()
    )
    M_sq = sp.simplify((2 * (p_fn**2 + q_fn**2)).subs(sub_pq).doit())
    # Integrate over S^2: int_0^{2pi} int_0^pi (...) sin(th) dth dph
    lhs_boch = sp.integrate(sp.integrate(2 * div_sq * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
    rhs_boch = sp.integrate(sp.integrate((grad_sq + 2 * M_sq) * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
    check(
        "P3b [symbolic]: Thm 16 2D Bochner identity Cod_{121}=div_2, Cod_{122}=-div_1 and 2 int|div M|^2 = int(|nabla M|^2 + 2|M|^2)",
        id_cod_div and sp.simplify(lhs_boch - rhs_boch) == 0 and lhs_boch > 0,
        f"2*int|div M|^2 = {lhs_boch}, RHS = {rhs_boch}",
    )


# ============================================================================
# P4: Proposition 15(2) exact algebraic identities
# ============================================================================
def run_p4():
    c = sp.Symbol("c")
    b11, b12, b13, b22, b23, b33 = sp.symbols("b11 b12 b13 b22 b23 b33")
    B = sp.Matrix([[b11, b12, b13], [b12, b22, b23], [b13, b23, b33]])
    shift_diff = sp.simplify(S_of_L(c * sp.eye(3) + B) - (sp.Rational(1, 2) * c**2 * sp.eye(3) + c * B + S_of_L(B)))

    S_B = S_of_L(B)
    sig1_B = B.trace()
    sig2_B = B.adjugate().trace()
    sig3_B = B.det()
    sig2_SB = S_B.adjugate().trace()
    inv_diff = sp.expand(sig2_SB - (sig1_B * sig3_B - sp.Rational(1, 4) * sig2_B**2))
    check(
        "P4 [symbolic]: Prop 15(2) shift identity S(cI+B) and sigma_2(S(L)) = sigma_1 sigma_3 - (1/4) sigma_2^2",
        shift_diff == sp.zeros(3, 3) and inv_diff == 0,
        f"shift_diff=0, sig2_diff={inv_diff}",
    )


# ============================================================================
# P5: Theorem 18 -- complete classification of homogeneous cubics H_3(S^3)
# ============================================================================
def run_p5():
    x0, x1, x2, x3 = X_VARS
    q0, q1, q2 = sp.symbols("q0 q1 q2")
    c120, c102, c210, c012, c201, c021, c111 = sp.symbols("c120 c102 c210 c012 c201 c021 c111")
    a = -sp.Rational(1, 3) * (q0 + q1 + q2)
    C_poly = (
        -sp.Rational(1, 3) * (c120 + c102) * x0**3
        - sp.Rational(1, 3) * (c210 + c012) * x1**3
        - sp.Rational(1, 3) * (c201 + c021) * x2**3
        + c210 * x0**2 * x1
        + c201 * x0**2 * x2
        + c120 * x0 * x1**2
        + c021 * x1**2 * x2
        + c102 * x0 * x2**2
        + c012 * x1 * x2**2
        + c111 * x0 * x1 * x2
    )
    # Sanity check: C_poly is harmonic on R^3 and f is harmonic on R^4
    f_harm = a * x3**3 + x3 * (q0 * x0**2 + q1 * x1**2 + q2 * x2**2) + C_poly
    assert sp.simplify(sum(sp.diff(f_harm, v, 2) for v in X_VARS)) == 0

    # To compute 0-jet, 1-jet, 2-jet of Y_f at x3 = 1 fast and exact:
    # Build exact L_f in quaternion frame (degree 3 polynomials in x0,x1,x2,x3), set x3 = 1 ->
    # wait: quat_dir_deriv differentiates w.r.t. x3 too, so keep x3 symbolic until after Y_f!
    # Truncating degrees in (x0, x1, x2) while keeping x3 = 1 after differentiating:
    # Since each X_a changes (deg in x0,x1,x2) by at most +/- 1, to get Y_f up to degree d in (x0,x1,x2)
    # we can keep full homogeneous polynomial in (x0,x1,x2,x3) (actually degree 3 for L_f -> degree 6 for S_f and Y_f,
    # only 10 terms in L_f!). Even faster: evaluate on each Case separately!

    # (a) 0-jet at p = (0,0,0,1): only need terms of deg <= 1 in (x0,x1,x2) in S_f -> deg <= 1 in L_f!
    # Actually L_f is fast to compute in full for the general cubic:
    L_full = quat_L_matrix(f_harm).applyfunc(sp.expand)
    p_sub = {x0: 0, x1: 0, x2: 0, x3: 1}
    L_at_p = L_full.subs(p_sub).applyfunc(sp.simplify)
    assert L_at_p == 2 * sp.diag(q2 - a, q1 - a, q0 - a)

    # Helper: extract terms of degree <= max_deg in (x0, x1, x2) (keeping x3 symbolic)
    def trunc3(expr, max_deg):
        poly = sp.Poly(sp.expand(expr), x0, x1, x2)
        res = sp.Integer(0)
        for monom, coeff in poly.terms():
            if sum(monom) <= max_deg:
                res += coeff * x0 ** monom[0] * x1 ** monom[1] * x2 ** monom[2]
        return res

    # For 0-jet of Y_f at (0,0,0,1): need S_f up to deg 1 in (x0,x1,x2) -> L_f up to deg 1
    L_deg1 = L_full.applyfunc(lambda e: trunc3(e, 1))
    S_deg1 = S_of_L(L_deg1).applyfunc(lambda e: trunc3(e, 1))
    Y0 = quat_Y_from_S(S_deg1).subs(p_sub).applyfunc(sp.expand)

    expected_Y0 = sp.Matrix(
        [
            [-2 * c111 * (q0 - q1), -2 * (c102 * (q0 - q2) + c120 * (q1 - q0)), 2 * (c012 * (q1 - q2) + c210 * (q0 - q1))],
            [-2 * (c102 * (q0 - q2) + c120 * (q1 - q0)), 2 * c111 * (q0 - q2), -2 * (c021 * (q1 - q2) - c201 * (q0 - q2))],
            [2 * (c012 * (q1 - q2) + c210 * (q0 - q1)), -2 * (c021 * (q1 - q2) - c201 * (q0 - q2)), -2 * c111 * (q1 - q2)],
        ]
    )
    check(
        "P5a [symbolic]: Thm 18 exact 0-jet Y_0 at p=(0,0,0,1) matches all 6 symmetric entries",
        sp.simplify(Y0 - expected_Y0) == sp.zeros(3, 3),
        "Y0 - expected_Y0 == 0",
    )

    # (b) Case 1 (umbilic: q0 = q1 = q2 = -a_val): check Prop 15(3) 2-jet identity for W
    # Substitute q0 = q1 = q2 = q_u -> a = -q_u, compute Y_f up to deg 2 in (x0,x1,x2)
    q_u = sp.Symbol("q_u")
    L_c1 = L_full.subs({q0: q_u, q1: q_u, q2: q_u}).applyfunc(lambda e: trunc3(e, 3))
    S_c1 = S_of_L(L_c1).applyfunc(lambda e: trunc3(e, 3))
    Y_c1 = quat_Y_from_S(S_c1).subs(x3, 1).applyfunc(lambda e: trunc3(e, 2))
    # Solve Y_c1 == 0 (all monomials of deg <= 2 in x0,x1,x2) for the 7 C-coefficients
    c_syms = [c120, c102, c210, c012, c201, c021, c111]
    c1_eqs = []
    for i in range(3):
        for j in range(i, 3):
            poly = sp.Poly(Y_c1[i, j], x0, x1, x2)
            c1_eqs.extend(poly.coeffs())
    # Check linear system in c_syms has full rank 7 when q_u != 0 (meaning C == 0 is forced!)
    # Wait: Y_c1 may contain quadratic terms in C (from S(A_1)), while degree-2 terms in (x0,x1,x2) are
    # linear in C * q_u plus quadratic in C? Wait: S(A_1) has deg 2 in x, so Cod(S(A_1)) has deg 1 in x!
    # Let's check both deg-1 and deg-2: at deg 2, linear-in-q_u part comes strictly from 6 a Cod(W)!
    # Better: check directly the Prop 15(3) identity for W_{ij} = 3 r^2 d_i d_j C - 4 (x_i d_j C + x_j d_i C) + 6 C delta_{ij}
    r2_3 = x0**2 + x1**2 + x2**2
    xs3 = [x0, x1, x2]
    W_p15 = sp.Matrix(
        3,
        3,
        lambda i, j: 3 * r2_3 * sp.diff(C_poly, xs3[i], xs3[j])
        - 4 * (xs3[i] * sp.diff(C_poly, xs3[j]) + xs3[j] * sp.diff(C_poly, xs3[i]))
        + (6 * C_poly if i == j else 0),
    )
    codW_ok = True
    for k in range(3):
        for i in range(3):
            for j in range(3):
                lhs = sp.diff(W_p15[i, j], xs3[k]) - sp.diff(W_p15[k, j], xs3[i])
                rhs = 10 * (
                    xs3[k] * sp.diff(C_poly, xs3[i], xs3[j])
                    - xs3[i] * sp.diff(C_poly, xs3[k], xs3[j])
                    + ((1 if i == j else 0) * sp.diff(C_poly, xs3[k]) - (1 if k == j else 0) * sp.diff(C_poly, xs3[i]))
                )
                if sp.expand(lhs - rhs) != 0:
                    codW_ok = False
    # Also check that the q_u-linear part of Y_c1 at deg 2 has 7x7 rank 7 (kills all 7 C-coeffs)
    M_c1 = []
    for eq in c1_eqs:
        lin = sp.diff(eq, q_u).subs(q_u, 0)
        if lin != 0:
            M_c1.append([sp.diff(lin, cs) for cs in c_syms])
    rank_c1 = sp.Matrix(M_c1).rank() if M_c1 else 0
    check(
        "P5b [symbolic]: Thm 18 Case 1 / Prop 15(3) umbilic 2-jet identity for W & full rank 7 killing C",
        codW_ok and rank_c1 == 7,
        f"codW_ok={codW_ok}, linear_2jet_rank={rank_c1}/7",
    )

    # (c) Case 2 (distinct q0, q1, q2): substitute 0-jet solution and compute exact 1-jet of Y_f at x3 = 1
    u0, u1, u2 = sp.symbols("u0 u1 u2")
    sub_c2 = {
        c111: 0,
        c120: u0 * (q0 - q2),
        c102: u0 * (q0 - q1),
        c210: u1 * (q1 - q2),
        c012: u1 * (q1 - q0),
        c201: u2 * (q1 - q2),
        c021: u2 * (q0 - q2),
    }
    L_c2 = L_full.subs(sub_c2).applyfunc(lambda e: trunc3(e, 2))
    S_c2 = S_of_L(L_c2).applyfunc(lambda e: trunc3(e, 2))
    Y_c2_deg1 = quat_Y_from_S(S_c2).subs(x3, 1).applyfunc(lambda e: trunc3(e, 1))

    S_expr = (
        2 * (q0 + q1 + q2)
        + (2 * q0 - q1 - q2) * u0**2
        + (2 * q1 - q0 - q2) * u1**2
        + (2 * q2 - q0 - q1) * u2**2
    )
    c2_01_x0 = sp.simplify(sp.diff(Y_c2_deg1[0, 1], x0) - (-4 * (q1 - q2) * (S_expr + 6 * q0)))
    c2_02_x1 = sp.simplify(sp.diff(Y_c2_deg1[0, 2], x1) - (4 * (q0 - q2) * (S_expr + 6 * q1)))
    c2_12_x2 = sp.simplify(sp.diff(Y_c2_deg1[1, 2], x2) - (4 * (q0 - q1) * (S_expr + 6 * q2)))
    check(
        "P5c [symbolic]: Thm 18 Case 2 exact 1-jet equations -4(q1-q2)(S+6q0), 4(q0-q2)(S+6q1), 4(q0-q1)(S+6q2)",
        c2_01_x0 == 0 and c2_02_x1 == 0 and c2_12_x2 == 0,
        f"diffs=({c2_01_x0}, {c2_02_x1}, {c2_12_x2})",
    )

    # (d) Case 3 (q0 = q1 != q2): substitute 0-jet solution, check 2-jet equations and rotated zonal control
    sub_c3 = {q1: q0, c111: 0, c102: 0, c012: 0, c021: c201}
    L_c3 = L_full.subs(sub_c3).applyfunc(lambda e: trunc3(e, 3))
    S_c3 = S_of_L(L_c3).applyfunc(lambda e: trunc3(e, 3))
    Y_c3_deg2 = quat_Y_from_S(S_c3).subs(x3, 1).applyfunc(lambda e: trunc3(e, 2))

    # Extract exact 2-jet coefficients claimed in Theorem 18 Case 3
    def coeff_monom(expr, p0, p1, p2):
        return sp.Poly(expr, x0, x1, x2).coeff_monomial(x0**p0 * x1**p1 * x2**p2)

    e1 = sp.simplify(coeff_monom(Y_c3_deg2[0, 1], 2, 0, 0) - (-12 * c120 * (3 * q0 + 2 * q2)))
    e2 = sp.simplify(coeff_monom(Y_c3_deg2[1, 1], 0, 1, 1) - (24 * c120 * (2 * q0 + 3 * q2)))
    e3 = sp.simplify(coeff_monom(Y_c3_deg2[0, 2], 2, 0, 0) - (-12 * c210 * (3 * q0 + 2 * q2)))
    e4 = sp.simplify(coeff_monom(Y_c3_deg2[1, 1], 1, 0, 1) - (24 * c210 * (2 * q0 + 3 * q2)))
    # Also check audit clarification: 1-jet terms Y^(1)_{11}(x0,0,0), Y^(1)_{22}(x0,0,0), Y^(1)_{23}(0,x1,0) vanish
    # (note 0-indexed: indices (0,0), (1,1), (1,2) or 1-indexed (1,1), (2,2), (2,3) -> check ALL 1-jet terms of Y_c3!)
    # Let's check exact 1-jet of Y_c3_deg2 at c120 = c210 = 0 vs nonzero c120, c210
    # Wait: even better, check exact global vanishing of rotated zonal solution q2 = -4 q0, c201 = sqrt(5) q0!
    f_rot_zonal = f_harm.subs({**sub_c3, c120: 0, c210: 0, q2: -4 * q0, c201: sp.sqrt(5) * q0})
    L_rz = quat_L_matrix(f_rot_zonal).applyfunc(sp.expand)
    Y_rz = quat_Y_from_S(S_of_L(L_rz)).applyfunc(sp.expand)
    check(
        "P5d [symbolic]: Thm 18 Case 3 exact 2-jet coeffs match & rotated zonal solution (q2=-4q0, c201=sqrt(5)q0) gives Y_f == 0 globally",
        e1 == 0 and e2 == 0 and e3 == 0 and e4 == 0 and Y_rz == sp.zeros(3, 3),
        f"2jet_diffs=({e1},{e2},{e3},{e4}), rotated_zonal_Y_is_zero={Y_rz == sp.zeros(3,3)}",
    )

    # Control: wrong c201 = q0 (instead of sqrt(5) q0) in Case 3 gives Y_f != 0
    f_ctrl_c3 = f_harm.subs({**sub_c3, c120: 0, c210: 0, q2: -4 * q0, c201: q0}).subs(q0, 1)
    Y_ctrl_c3 = quat_Y_from_S(S_of_L(quat_L_matrix(f_ctrl_c3))).subs({x0: 1, x1: 0, x2: 1, x3: 1}).applyfunc(sp.simplify)
    check(
        "C1c [control]: Thm 18 Case 3 with wrong c201=q0 (off sqrt(5) q0) gives Y_f != 0",
        Y_ctrl_c3 != sp.zeros(3, 3),
        f"Y_ctrl_max={max(abs(v) for v in Y_ctrl_c3)}",
    )


if __name__ == "__main__":
    print("=== test_3035: Extension A Part 1 (Cubics and Rank-1 Rigidity) ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
