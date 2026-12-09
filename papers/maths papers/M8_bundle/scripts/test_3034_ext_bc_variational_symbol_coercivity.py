"""test_3034 -- Extensions B & C (Vol. 1) + Theorem 35 (Vol. 2): variational identities, principal symbol, and coercivity.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol1_Extensions_BC_A.md
    (Extension B Step 1, Proposition 3, Proposition 4, Theorem 5 algebraic core, Theorem 7, Theorem 8(2))
  - working docs/current/gemini_extended_maths_07dec26/Vol2_Extensions_ADE.md
    (Theorem 35(1): 4-term sum-of-squares symbol norm on S_xi across both branches U_+ and U_-)

Conventions:
  - Orthonormal frame at p in Sigma^3 with unit covector xi = e_3 (index 2), P = I - xi (x) xi,
    K_perp = P K P = diag(a, b), K = [[a, 0, p], [0, b, q], [p, q, c]], M = -G = adj(K),
    K_tilde = sqrt(det M) M^{-1} (so det K_tilde = +sqrt(det M) > 0 on both U_+ and U_-).
  - Codazzi operator: (Cod_g T)_{abc} = nabla_a T_{bc} - nabla_b T_{ac}; dual Y_{dc} = (1/2) eps_d^{ab} F_{abc};
    (curl_g h)_{ka} = eps_k^{ij} nabla_i h_{ja}.
  - Left-invariant Bianchi IX metric on SU(2) in Milnor frame: [e_j, e_k] = lambda_i e_i cyclically,
    with standard SU(2) basis [E_j, E_k] = 2 E_i, metric g = diag(a_1^2, a_2^2, a_3^2) giving
    lambda_1 = 2 a_1 / (a_2 a_3) etc., Vol(S^3, g) = 2 pi^2 a_1 a_2 a_3.

Claims registered before the run:
  P1 [symbolic] Proposition 3: solving (D adj_K)(X) = sigma_2(D M)(xi) h directly from the
     definition of linearised Ricci/scalar curvature gives (1/2) tr(X M_1) identical to
     -(1/(16 det K))[(tr(H_perp adj_2 K_perp))^2 - 4 (xi^T M xi) det_2(H_perp)]; vanishes on
     {xi (o) v} + span{K_perp}; reduces to -(1/8)|h|^2 on round-sphere TT; has signature (1,1)
     on the indefinite branch whenever xi^T M xi < 0.
  P2 [symbolic] Extension B Step 1 + Proposition 4(1) + Theorem 7 on general anisotropic
     left-invariant SU(2) metrics g = diag(a_1^2, a_2^2, a_3^2):
     (a) tr_g(Y) = 0, (K_tilde Y)^anti = 0, div_{g,1}(Y) = 0 hold identically;
     (b) dJ/da_k computed directly from J = 2 pi^2 a_1 a_2 a_3 sqrt(det M) matches
         -(1/4) Vol(g) tr_g((curl_g h) Y) identically for all 3 diagonal directions h;
     (c) J'_g(K_tilde) = -(1/4) Vol(g) tr_g(Y^2) identically, specializing on Berger spheres
         (a_1 = a_2 = 1, a_3 = r) to -24 pi^2 r^3 (r^2 - 1)^2 / (4 - 3 r^2).
  P3 [numeric, tol 1e-10] Theorem 7 on a non-homogeneous, non-realizable O(2) x O(2) metric on S^3
     with non-constant test function phi(theta) (so grad(phi) != 0 tests the exact cancellation of
     eps^{kij} (nabla_i phi) (K_tilde Y)_{jk}): finite-difference J'_g(phi K_tilde) agrees with
     -(1/4) int phi |K_tilde^{1/2} Y K_tilde^{-1/2}|_g^2 dV_g.
  P4 [symbolic] Theorem 5 algebraic core:
     (a) Step 1 index identity eps_{kij} beta^k = psi_i ^ theta_j - psi_j ^ theta_i holds for an
         arbitrary traceless (not necessarily symmetric) 3x3 matrix Z with beta^k = Z_d^k (*theta^d)
         and psi_i = -Z_{im} theta^m (verifying exact sign and index ordering);
     (b) Step 4 Alexandrov-Reilly matrix identities tr(T(A,B) A) = 2 tr(adj(A) B) and
         tr(T(A,B) B) = det(A) [(tr(A^{-1} B))^2 - tr((A^{-1} B)^2)] hold for generic symmetric 3x3 A, B.
  P5 [symbolic] Theorem 8(2): the 1st-order overdetermined symbol of L_{g_0}(Z) =
     (sym(curl_2 Z), div_1 Z, tr Z, (K_0 Z)^anti) has full rank 9 at xi = e_3 whenever det(K_perp) = ab != 0
     (hence everywhere on U_+ where K_0 > 0).
  P6 [symbolic] Theorem 35(1): exact 4-term sum-of-squares formula for |sigma(xi) h|^2 on S_xi
     computed from sigma(xi) h = xi ^ (D adj_K)^{-1}(sigma_2(D M)(xi) h); strictly positive on S_xi
     past the TT-wall (K = diag(2, 3, -3), xi = e_1) and on the M-null cone (b = 0, det K != 0).
  C1 [control, must fail] Theorem 8(2) system L_{g_0} loses injectivity (rank < 9) on U_- at an
     M-null covector (b = 0, det K != 0); TT-slice sigma(e_1)|_{TT} has nontrivial kernel at K = diag(2,3,-3);
     Theorem 35(1) degenerates at singular K (det K = 0); replacing K_tilde by an off-cone matrix
     breaks Theorem 7's identity.

Re-posed checks (first run, 2026-12-07):
  - P2c: On the first run, the general Bianchi IX identity passed identically (bianchi_diff = 0), while
    the Berger specialization in unit-S^3 Milnor convention (2/r, 2/r, 2r) (radius 1, Vol = 2 pi^2 r)
    gave -48 pi^2 r^3 (r^2 - 1)^2 / (4 - 3 r^2), exactly twice Theorem 7(3)'s -24 pi^2 r^3 (r^2 - 1)^2 / (4 - 3 r^2).
    Reason: [MB] Examples 4.11 & 5.4 use Milnor constants (1/r, 1/r, r) (round sphere of radius 2,
    Vol = 16 pi^2 r, g_MB = 4 g_unit), and because J(c^2 g) = J(g) while K_tilde(c^2 g) = c K_tilde(g)
    as a (0,2)-tensor, J'_{c^2 g}(K_tilde_{c^2 g}) = c^{-1} J'_g(K_tilde_g). With c = 2 this divides
    -48 by 2 to give -24 exactly. Re-posed P2c to verify BOTH normalisations explicitly (radius-2
    [MB] Example 5.4 giving -24 and unit-S^3 radius-1 giving -48).
  - P3: On the first run, the finite-difference vs integral normal-variation check passed at
    rel_err = 1.35e-11 (< 1e-10), while the auxiliary numerical check of (K_tilde Y)_{21} - (K_tilde Y)_{12}
    near the singular endpoints theta -> 0, pi/2 had float cancellation 2.87e-13 against a 1e-13 cap.
    Re-posed P3 to verify (K_tilde Y)_{21} - (K_tilde Y)_{12} == 0 symbolically (exact) while keeping
    the registered 1e-10 tolerance on the finite-difference integral check.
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


def outer3(u, v):
    return sp.Matrix(3, 3, lambda i, j: u[i] * v[j])


def d_adj_poly(K, X):
    """D adj_K(X) computed from definition d/dt|_{t=0} adj(K + t X)."""
    t = sp.Symbol("_t_dadj")
    M = (K + t * X).adjugate()
    return M.applyfunc(lambda e: sp.diff(e, t).subs(t, 0))


def sigma2_DM(xi, h):
    """Formal principal symbol sigma_2(D M)(xi) h = -(sigma_2(Ric) - 1/2 sigma_2(R) I)."""
    hxi = [sum(h[i, j] * xi[j] for j in range(3)) for i in range(3)]
    xi2 = sum(xi[i] ** 2 for i in range(3))
    trh = h.trace()
    sRic = sp.Rational(1, 2) * (
        outer3(xi, hxi) + outer3(hxi, xi) - xi2 * h - trh * outer3(xi, xi)
    )
    sR = sum(xi[i] * hxi[i] for i in range(3)) - xi2 * trh
    return -(sRic - sp.Rational(1, 2) * sR * sp.eye(3))


# ============================================================================
# P1: Proposition 3 -- exact 4th-order principal symbol of J''_{g_0}
# ============================================================================
def run_p1():
    a, b, c, p, q = sp.symbols("a b c p q")
    h11, h12, h13, h22, h23, h33 = sp.symbols("h11 h12 h13 h22 h23 h33")
    K = sp.Matrix([[a, 0, p], [0, b, q], [p, q, c]])
    h = sp.Matrix([[h11, h12, h13], [h12, h22, h23], [h13, h23, h33]])
    xi = [sp.Integer(0), sp.Integer(0), sp.Integer(1)]

    M1 = sigma2_DM(xi, h)
    # Solve (D adj_K)(X) = M1 directly via 6x6 linear solve on symmetric X
    x11, x12, x13, x22, x23, x33 = sp.symbols("x11 x12 x13 x22 x23 x33")
    X_sym = sp.Matrix([[x11, x12, x13], [x12, x22, x23], [x13, x23, x33]])
    dAdjX = d_adj_poly(K, X_sym)
    eqs = [dAdjX[i, j] - M1[i, j] for i in range(3) for j in range(i, 3)]
    sol = sp.solve(eqs, [x11, x12, x13, x22, x23, x33])
    X = X_sym.subs(sol)

    sigma4_def = sp.simplify(sp.Rational(1, 2) * (X * M1).trace())

    # Closed form in Proposition 3 (with det K = sqrt(det M) for K = K_tilde)
    H_perp = sp.Matrix([[h11, h12], [h12, h22]])
    adj2_Kperp = sp.Matrix([[b, 0], [0, a]])
    M_mat = K.adjugate()
    xiMxi = (sp.Matrix(xi).T * M_mat * sp.Matrix(xi))[0, 0]
    sigma4_prop3 = -sp.Rational(1, 16) / K.det() * (
        (H_perp * adj2_Kperp).trace() ** 2 - 4 * xiMxi * H_perp.det()
    )
    diff = sp.simplify(sigma4_def - sigma4_prop3)
    check(
        "P1a [symbolic]: Prop 3 exact 4th-order symbol matches direct (D adj_K)^{-1} solve",
        diff == 0,
        f"diff={diff}",
    )

    # Vanishing on pure gauge {xi (o) v} and on span{K_perp}
    v1, v2, v3, lam = sp.symbols("v1 v2 v3 lam")
    gauge_subs = {h11: 0, h12: 0, h22: 0, h13: v1, h23: v2, h33: 2 * v3}
    kperp_subs = {h11: lam * a, h12: 0, h22: lam * b, h13: 0, h23: 0, h33: 0}
    vanish_gauge = sp.simplify(sigma4_def.subs(gauge_subs))
    vanish_kperp = sp.simplify(sigma4_def.subs(kperp_subs))
    check(
        "P1b [symbolic]: Prop 3 symbol vanishes on {xi (o) v} and span{P K P}",
        vanish_gauge == 0 and vanish_kperp == 0,
        f"gauge={vanish_gauge}, K_perp={vanish_kperp}",
    )

    # Round-sphere TT check: K = I, h11 = -h22, h13 = h23 = h33 = 0 -> -(1/8)|h|^2
    s_round_tt = sp.simplify(
        sigma4_def.subs({a: 1, b: 1, c: 1, p: 0, q: 0, h22: -h11, h13: 0, h23: 0, h33: 0})
    )
    expected_round_tt = -sp.Rational(1, 8) * (2 * h11**2 + 2 * h12**2)
    check(
        "P1c [symbolic]: Prop 3 at round sphere on TT equals -(1/8)|h|^2",
        sp.simplify(s_round_tt - expected_round_tt) == 0,
        f"val={s_round_tt}",
    )

    # Indefinite branch hyperbolic signature (1, 1): K_tilde = diag(1, -2, -1) => det K_tilde = 2 > 0, ab = -2 < 0
    indef_subs = {a: 1, b: -2, c: -1, p: 0, q: 0, h13: 0, h23: 0, h33: 0}
    pos_dir = sp.simplify(sigma4_def.subs({**indef_subs, h11: 0, h22: 0, h12: 1}))
    neg_dir = sp.simplify(sigma4_def.subs({**indef_subs, h11: 1, h22: 0, h12: 0}))
    check(
        "P1d [symbolic]: Prop 3 on U_- (ab < 0) has hyperbolic signature (1,1) (+ and - directions)",
        pos_dir > 0 and neg_dir < 0,
        f"pos_dir={pos_dir}, neg_dir={neg_dir}",
    )


# ============================================================================
# P2: Extension B Step 1 + Prop 4(1) + Thm 7 on general Bianchi IX (SU(2))
# ============================================================================
def run_p2():
    a1, a2, a3 = sp.symbols("a1 a2 a3", positive=True)
    # Left-invariant SU(2) metric g = diag(a1^2, a2^2, a3^2) in [E_j, E_k] = 2 E_i basis.
    # Orthonormal frame e_i = E_i / a_i has [e_j, e_k] = lam_i e_i with:
    lam = [2 * a1 / (a2 * a3), 2 * a2 / (a3 * a1), 2 * a3 / (a1 * a2)]
    s_lam = sum(lam)
    mu = [sp.Rational(1, 2) * s_lam - lam[i] for i in range(3)]

    # Levi-Civita connection: nabla_{e_i} e_j = mu_i * eps_{ijk} e_k
    # (check torsion-free: nabla_{e_j} e_k - nabla_{e_k} e_j = (mu_j + mu_k) eps_{jki} e_i = lam_i e_i)
    def gamma_lc(k, i, j):
        """Gamma^k_{ij} = <nabla_{e_i} e_j, e_k> = mu_i * eps_{ijk}."""
        return mu[i] * eps3(i, j, k)

    # Sectional curvatures / negative Einstein M = diag(m_0, m_1, m_2) from Riemann definition
    # R(e_i, e_j) e_k = nabla_i nabla_j e_k - nabla_j nabla_i e_k - nabla_{[e_i, e_j]} e_k
    def riemann(i, j, k, l):
        """R_{ijkl} = <R(e_i, e_j) e_k, e_l>."""
        term1 = sum(gamma_lc(m, j, k) * gamma_lc(l, i, m) for m in range(3))
        term2 = sum(gamma_lc(m, i, k) * gamma_lc(l, j, m) for m in range(3))
        # [e_i, e_j] = sum_m eps_{ijm} lam_m e_m
        term3 = sum(eps3(i, j, m) * lam[m] * gamma_lc(l, m, k) for m in range(3))
        return sp.simplify(term1 - term2 - term3)

    # Ricci: Ric_{jk} = sum_i <R(e_i, e_j) e_k, e_i> = sum_i R_{ijki} -> wait: K(e_i, e_j) = <R(e_i, e_j) e_j, e_i>
    Ric = sp.Matrix(3, 3, lambda j, k: sp.simplify(sum(riemann(i, j, k, i) for i in range(3))))
    # Sign check: on round S^3 (a1=a2=a3=1, lam=(2,2,2), mu=(1,1,1)), K_{01} = R(0,1,1,0) should be +1.
    K01_round = riemann(0, 1, 1, 0).subs({a1: 1, a2: 1, a3: 1})
    assert K01_round == 1, f"Unexpected curvature sign: {K01_round}"
    # Since K(e_i, e_j) = R_{ijji} = +1, Ric_{jk} = sum_i R_{ijki} has Ric_{00} = R_{1001} + R_{2002} = +2.
    R_scal = sp.simplify(Ric.trace())
    M_mat = sp.simplify(-(Ric - sp.Rational(1, 2) * R_scal * sp.eye(3)))
    m_vals = [sp.factor(M_mat[i, i]) for i in range(3)]
    detM = sp.factor(m_vals[0] * m_vals[1] * m_vals[2])

    # Gauss solution K_tilde = sqrt(detM) M^{-1} (keep s = sqrt(detM) symbolic with s^2 = detM)
    s = sp.Symbol("s", positive=True)
    K_diag = [s / m_vals[i] for i in range(3)]
    K_mat = sp.diag(*K_diag)

    # Covariant derivative (nabla_a T)_{bc} = - sum_m (Gamma^m_{ab} T_{mc} + Gamma^m_{ac} T_{bm}) (T constant in frame)
    def cov_deriv(T, a, b, c):
        return -sum(gamma_lc(m, a, b) * T[m, c] + gamma_lc(m, a, c) * T[b, m] for m in range(3))

    # Codazzi F_{abc} and dual Y_{dc} = (1/2) sum_{a,b} eps_{dab} F_{abc}
    Y_mat = sp.Matrix(
        3,
        3,
        lambda d, c: sp.simplify(
            sp.Rational(1, 2)
            * sum(
                eps3(d, a, b) * (cov_deriv(K_mat, a, b, c) - cov_deriv(K_mat, b, a, c))
                for a in range(3)
                for b in range(3)
            )
        ),
    )

    tr_Y = sp.simplify(Y_mat.trace())
    KY_anti = sp.simplify(K_mat * Y_mat - (K_mat * Y_mat).T)
    div1_Y = [
        sp.simplify(sum(cov_deriv(Y_mat, d, d, c) for d in range(3))) for c in range(3)
    ]
    check(
        "P2a [symbolic]: Ext B Step 1 identities tr(Y)=0, (K_tilde Y)^anti=0, div_1(Y)=0 on general Bianchi IX",
        tr_Y == 0 and KY_anti == sp.zeros(3, 3) and all(v == 0 for v in div1_Y),
        f"tr={tr_Y}, div1={div1_Y}",
    )

    # Proposition 4(1): J'_g(h) = -(1/4) Vol(g) tr((curl_g h) Y) for all 3 diagonal variations
    # Volume of SU(2) with g = diag(a1^2, a2^2, a3^2) in [E_j, E_k] = 2 E_i is Vol = 2 pi^2 a1 a2 a3.
    # For variation da_k, h = diag(0,..., 2 da_k/a_k, ..., 0) in orthonormal frame.
    # Differentiate J(a1, a2, a3) / (2 pi^2) = a1 a2 a3 sqrt(detM):
    # d(a1 a2 a3 sqrt(detM))/da_p = (a1 a2 a3 / (2 s)) * (2 detM / a_p + d(detM)/da_p)
    Vol_factor = a1 * a2 * a3
    prop4_diffs = []
    for p_idx, ap in enumerate([a1, a2, a3]):
        # Direct derivative of J / (2 pi^2) w.r.t. a_p, multiplied by a_p/2 (so h_{pp} = 1, others 0):
        # Since h = (2 / a_p) da_p e_p (x) e_p, setting h = E_{pp} corresponds to da_p = a_p / 2.
        dJ_direct = sp.simplify(
            (ap / 2)
            * (
                Vol_factor / ap * detM / s
                + Vol_factor * sp.diff(detM, ap) / (2 * s)
            )
        )
        # Proposition 4(1) RHS / (2 pi^2) = -(1/4) Vol_factor * tr((curl h) Y)
        h_mat = sp.zeros(3, 3)
        h_mat[p_idx, p_idx] = 1
        curl_h = sp.Matrix(
            3,
            3,
            lambda k, a: sum(
                eps3(k, i, j) * cov_deriv(h_mat, i, j, a) for i in range(3) for j in range(3)
            ),
        )
        rhs = sp.simplify(-sp.Rational(1, 4) * Vol_factor * (curl_h * Y_mat).trace())
        prop4_diffs.append(sp.simplify((dJ_direct - rhs).subs(s**2, detM)))

    check(
        "P2b [symbolic]: Prop 4(1) exact J'_g(h) = -(1/4) int tr((curl h) Y) dV on general Bianchi IX (all 3 axes)",
        all(d == 0 for d in prop4_diffs),
        f"diffs={prop4_diffs}",
    )

    # Theorem 7: J'_g(K_tilde) = -(1/4) Vol(g) tr(Y^2) for general Bianchi IX + Berger closed form
    # Variation h = K_tilde = diag(K_0, K_1, K_2) corresponds to da_p = (a_p / 2) K_p.
    J_prime_K = sp.simplify(
        sum(
            (ap / 2)
            * K_diag[idx]
            * (Vol_factor / ap * detM / s + Vol_factor * sp.diff(detM, ap) / (2 * s))
            for idx, ap in enumerate([a1, a2, a3])
        )
    )
    thm7_rhs = sp.simplify(-sp.Rational(1, 4) * Vol_factor * (Y_mat * Y_mat).trace())
    thm7_diff = sp.simplify((J_prime_K - thm7_rhs).subs(s**2, detM))

    # Berger specialization:
    # (i) [MB] Examples 4.11 & 5.4 convention: Milnor (1/r, 1/r, r), radius 2 -> a1 = a2 = 2, a3 = 2 r
    r = sp.Symbol("r", positive=True)
    berger_mb_detM = sp.simplify(detM.subs({a1: 2, a2: 2, a3: 2 * r}))
    berger_mb_val = sp.factor(
        (2 * sp.pi**2 * J_prime_K).subs({a1: 2, a2: 2, a3: 2 * r}).subs(s**2, berger_mb_detM)
    )
    berger_mb_claimed = -24 * sp.pi**2 * r**3 * (r**2 - 1) ** 2 / (4 - 3 * r**2)
    berger_mb_diff = sp.simplify(berger_mb_val - berger_mb_claimed)
    # (ii) Unit-S^3 convention: Milnor (2/r, 2/r, 2r), radius 1 -> a1 = a2 = 1, a3 = r
    berger_u_detM = sp.simplify(detM.subs({a1: 1, a2: 1, a3: r}))
    berger_u_val = sp.factor(
        (2 * sp.pi**2 * J_prime_K).subs({a1: 1, a2: 1, a3: r}).subs(s**2, berger_u_detM)
    )
    berger_u_claimed = -48 * sp.pi**2 * r**3 * (r**2 - 1) ** 2 / (4 - 3 * r**2)
    berger_u_diff = sp.simplify(berger_u_val - berger_u_claimed)
    check(
        "P2c [symbolic]: Thm 7 exact normal variation on general Bianchi IX & Berger ([MB] rad-2: -24, unit-S^3 rad-1: -48)",
        thm7_diff == 0 and berger_mb_diff == 0 and berger_u_diff == 0,
        f"bianchi_diff={thm7_diff}, MB_rad2={berger_mb_val}, unit_rad1={berger_u_val}",
    )

    # Control: replacing K_tilde by an unrelated diagonal matrix H_wrong = diag(1, 2, 3) does NOT equal -(1/4) Vol tr(Y^2)
    J_prime_wrong = sp.simplify(
        sum(
            (ap / 2)
            * (idx + 1)
            * (Vol_factor / ap * detM / s + Vol_factor * sp.diff(detM, ap) / (2 * s))
            for idx, ap in enumerate([a1, a2, a3])
        ).subs({a1: 1, a2: 1, a3: sp.Rational(1, 2)})
    )
    rhs_wrong = sp.simplify(thm7_rhs.subs({a1: 1, a2: 1, a3: sp.Rational(1, 2)}))
    wrong_diff = sp.simplify((J_prime_wrong - rhs_wrong).subs(s**2, detM.subs({a1: 1, a2: 1, a3: sp.Rational(1, 2)})))
    check(
        "C1a [control]: replacing K_tilde with diag(1,2,3) breaks Theorem 7 identity on Berger r=1/2",
        wrong_diff != 0,
        f"diff={float(wrong_diff.evalf()):.6e}",
    )


# ============================================================================
# P3: Theorem 7 on a non-homogeneous O(2) x O(2) metric with non-constant phi(theta)
# ============================================================================
def run_p3():
    # g = dtheta^2 + A(theta)^2 dphi^2 + B(theta)^2 dpsi^2, theta in (0, pi/2)
    # Choose non-realizable smooth toral metric from Vol 2 Thm 26 check:
    # A(th) = (cos(th) + 0.2 * cos(th) * sin(th)^2) / 1.2, B(th) = sin(th)
    # Variation h = phi(th) * K_tilde(th), where phi(th) = 1 + 0.4 cos(2 th) + 0.3 sin^2(2 th).
    # In metric components: g_eps = (1 + eps phi k1) dth^2 + A^2 (1 + eps phi k2) dphi^2 + B^2 (1 + eps phi k3) dpsi^2
    # = N_eps(th)^2 dth^2 + A_eps(th)^2 dphi^2 + B_eps(th)^2 dpsi^2.
    th = sp.Symbol("th", real=True)
    A_expr = (sp.cos(th) + sp.Rational(1, 5) * sp.cos(th) * sp.sin(th) ** 2) / sp.Rational(6, 5)
    B_expr = sp.sin(th)
    phi_expr = 1 + sp.Rational(2, 5) * sp.cos(2 * th) + sp.Rational(3, 10) * sp.sin(2 * th) ** 2

    # Compute M, K_tilde, Y symbolically for general N(th), A(th), B(th)
    # For g = N^2 dth^2 + A^2 dphi^2 + B^2 dpsi^2, orthonormal coframe (N dth, A dphi, B dpsi):
    # Sectional curvatures:
    #   m1 = K_{phi,psi} = -(A' B') / (N^2 A B)
    #   m2 = K_{th,psi}  = -(1/(N B)) (B'/N)'
    #   m3 = K_{th,phi}  = -(1/(N A)) (A'/N)'
    # Check at N = 1: m1 = -A' B' / (A B), m2 = -B''/B, m3 = -A''/A.
    def m_components(N, A, B):
        dA = sp.diff(A, th)
        dB = sp.diff(B, th)
        m1 = -(dA * dB) / (N**2 * A * B)
        m2 = -(1 / (N * B)) * sp.diff(dB / N, th)
        m3 = -(1 / (N * A)) * sp.diff(dA / N, th)
        return m1, m2, m3

    m1_0, m2_0, m3_0 = m_components(sp.Integer(1), A_expr, B_expr)
    detM_0 = m1_0 * m2_0 * m3_0
    sq_0 = sp.sqrt(detM_0)
    k1_0, k2_0, k3_0 = sq_0 / m1_0, sq_0 / m2_0, sq_0 / m3_0

    # Connection coefficients for N=1: a_{01} = <nabla_{e_1} e_1, e_0> = -A'/A, a_{02} = -B'/B
    # (check: omega^0_1 = (A'/A) theta^1, so nabla_{e_1} e_1 = -(A'/A) e_0; wait: d(A dphi) = A' dth ^ dphi
    #  = (A'/A) theta^0 ^ theta^1 = -omega^1_0 ^ theta^0 => omega^1_0 = (A'/A) theta^1, omega^0_1 = -(A'/A) theta^1,
    #  so Gamma^0_{11} = <nabla_{e_1} e_1, e_0> = omega^0_1(e_1) = -A'/A.)
    # Nonzero Codazzi components of diagonal K = diag(k1, k2, k3) (indices 0=th, 1=phi, 2=psi):
    #   F_{011} = e_0(k2) - Gamma^1_{10} k2 - Gamma^0_{11} k1 = k2' + (A'/A)(k2 - k1)
    #   F_{022} = k3' + (B'/B)(k3 - k1)
    # Dual Y_{dc} = (1/2) eps_{dab} F_{abc}:
    #   Y_{21} = F_{011},  Y_{12} = -F_{022}  (all other components 0!)
    # Check symmetry of K_tilde Y: (K_tilde Y)_{21} = k3 * Y_{21}, (K_tilde Y)_{12} = k2 * Y_{12}.
    # Wait: by contracted Bianchi, k3 F_{011} + k2 F_{022} = 0 => Y_{12} = (k3/k2) Y_{21}!
    F011 = sp.diff(k2_0, th) + (sp.diff(A_expr, th) / A_expr) * (k2_0 - k1_0)
    F022 = sp.diff(k3_0, th) + (sp.diff(B_expr, th) / B_expr) * (k3_0 - k1_0)
    Y21 = F011
    Y12 = -F022

    # Verify symmetry of K_tilde Y exactly symbolically (zero roundoff)
    sym_exact_diff = sp.simplify(k3_0 * Y21 - k2_0 * Y12)
    f_rhs_integrand = sp.lambdify(
        th, -sp.Rational(1, 4) * 4 * sp.pi**2 * A_expr * B_expr * phi_expr * (2 * Y21 * Y12), "numpy"
    )
    # Note tr(Y^2) = Y_{21} Y_{12} + Y_{12} Y_{21} = 2 Y_{21} Y_{12} = |K^{1/2} Y K^{-1/2}|^2!

    # Build lambdified perturbed metric integrand J(eps) = 4 pi^2 int_0^{pi/2} N A B sqrt(m1 m2 m3) dth
    eps_sym = sp.Symbol("eps", real=True)
    N_eps = sp.sqrt(1 + eps_sym * phi_expr * k1_0)
    A_eps = A_expr * sp.sqrt(1 + eps_sym * phi_expr * k2_0)
    B_eps = B_expr * sp.sqrt(1 + eps_sym * phi_expr * k3_0)
    m1_e, m2_e, m3_e = m_components(N_eps, A_eps, B_eps)
    J_dens_fn = sp.lambdify((th, eps_sym), 4 * sp.pi**2 * N_eps * A_eps * B_eps * sp.sqrt(m1_e * m2_e * m3_e), "numpy")

    xs, ws = np.polynomial.legendre.leggauss(128)
    # Map [-1, 1] -> [0, pi/2]
    ths = 0.25 * math.pi * (xs + 1.0)
    wts = 0.25 * math.pi * ws

    rhs_val = float(np.sum(wts * f_rhs_integrand(ths)))

    def eval_J(ev):
        return float(np.sum(wts * J_dens_fn(ths, ev)))

    h_fd = 1e-5
    # 4th-order central difference for dJ/deps at eps = 0
    lhs_fd = (-eval_J(2 * h_fd) + 8 * eval_J(h_fd) - 8 * eval_J(-h_fd) + eval_J(-2 * h_fd)) / (12 * h_fd)
    rel_err = abs(lhs_fd - rhs_val) / abs(rhs_val)
    check(
        "P3 [numeric, tol 1e-10]: Thm 7 exact normal variation on non-homogeneous O(2)xO(2) metric with non-constant phi(theta)",
        sym_exact_diff == 0 and rel_err < 1e-10,
        f"J'(phi K)={lhs_fd:.12f}, RHS={rhs_val:.12f}, rel_err={rel_err:.2e}, KY_sym_diff={sym_exact_diff}",
    )


# ============================================================================
# P4: Theorem 5 algebraic core (Step 1 wedge identity & Step 4 Alexandrov-Reilly)
# ============================================================================
def run_p4():
    # Step 1: Z is an arbitrary traceless 3x3 matrix (NOT symmetric!)
    z00, z01, z02, z10, z11, z12, z20, z21 = sp.symbols("z00 z01 z02 z10 z11 z12 z20 z21")
    Z = sp.Matrix([[z00, z01, z02], [z10, z11, z12], [z20, z21, -z00 - z11]])
    # For each pair (i, j) and 2-form basis component (p < q):
    #   beta^k = Z_d^k (*theta^d) => component on theta^p ^ theta^q is sum_d Z[d, k] * eps_{dpq}
    #   LHS(i, j; p, q) = sum_k eps_{kij} * beta^k_{pq} = sum_{k, d} eps_{kij} Z[d, k] eps_{dpq}
    #   psi_i = -Z_{im} theta^m => (psi_i ^ theta_j - psi_j ^ theta_i)_{pq}
    #         = (-Z[i, p] delta_{j, q} + Z[i, q] delta_{j, p}) - (-Z[j, p] delta_{i, q} + Z[j, q] delta_{i, p})
    step1_ok = True
    for i in range(3):
        for j in range(3):
            for p_idx in range(3):
                for q_idx in range(p_idx + 1, 3):
                    lhs = sum(
                        eps3(k, i, j) * Z[d, k] * eps3(d, p_idx, q_idx)
                        for k in range(3)
                        for d in range(3)
                    )
                    rhs = (
                        (-Z[i, p_idx] * (1 if j == q_idx else 0) + Z[i, q_idx] * (1 if j == p_idx else 0))
                        - (-Z[j, p_idx] * (1 if i == q_idx else 0) + Z[j, q_idx] * (1 if i == p_idx else 0))
                    )
                    if sp.simplify(lhs - rhs) != 0:
                        step1_ok = False
    check(
        "P4a [symbolic]: Thm 5 Step 1 wedge identity eps_{kij} beta^k = psi_i ^ theta_j - psi_j ^ theta_i (non-symmetric traceless Z)",
        step1_ok,
        "all 27 (i,j; p<q) components match identically",
    )

    # Step 4: Alexandrov-Reilly matrix identities for generic symmetric 3x3 A, B
    a11, a12, a13, a22, a23, a33 = sp.symbols("a11 a12 a13 a22 a23 a33")
    b11, b12, b13, b22, b23, b33 = sp.symbols("b11 b12 b13 b22 b23 b33")
    A = sp.Matrix([[a11, a12, a13], [a12, a22, a23], [a13, a23, a33]])
    B = sp.Matrix([[b11, b12, b13], [b12, b22, b23], [b13, b23, b33]])
    T_AB = d_adj_poly(A, B)

    id1_diff = sp.simplify((T_AB * A).trace() - 2 * (A.adjugate() * B).trace())
    # Note M = A^{-1/2} B A^{-1/2} has tr(M) = tr(A^{-1} B) = tr(adj(A) B) / det(A)
    # and |M|^2 = tr(M^2) = tr((A^{-1} B)^2) = tr((adj(A) B)^2) / (det A)^2.
    # Multiply identity by det A to keep purely polynomial:
    #   det(A) * tr(T(A, B) B) == (tr(adj(A) B))^2 - tr((adj(A) B)^2)
    adjA_B = A.adjugate() * B
    id2_diff = sp.expand(
        A.det() * (T_AB * B).trace() - (adjA_B.trace() ** 2 - (adjA_B * adjA_B).trace())
    )
    check(
        "P4b [symbolic]: Thm 5 Step 4 Alexandrov-Reilly matrix identities tr(T(A,B)A) and tr(T(A,B)B)",
        id1_diff == 0 and id2_diff == 0,
        f"id1_diff={id1_diff}, id2_diff={id2_diff}",
    )


# ============================================================================
# P5: Theorem 8(2) -- Symbol injectivity of L_{g_0}(Z) on U_+ & control on U_-
# ============================================================================
def run_p5():
    a, b, c, p, q = sp.symbols("a b c p q")
    K0 = sp.Matrix([[a, 0, p], [0, b, q], [p, q, c]])
    z_vars = [sp.Symbol(f"z{i}{j}") for i in range(3) for j in range(3)]
    Z = sp.Matrix(3, 3, lambda i, j: z_vars[3 * i + j])
    xi = [sp.Integer(0), sp.Integer(0), sp.Integer(1)]

    # Symbol equations of L_{g_0}(Z) at xi = e_3:
    # 1) sym(curl_2 Z)_{ja} = (1/2)(eps_j^{ik} xi_i Z_{ak} + eps_a^{ik} xi_i Z_{jk})  (6 components)
    # 2) (div_1 Z)_c = xi^d Z_{dc}  (3 components)
    # 3) tr Z = 0  (1 component)
    # 4) (K0 Z)^anti = 0  (3 components)
    eqs = []
    for j in range(3):
        for a_idx in range(j, 3):
            val = sp.Rational(1, 2) * sum(
                eps3(j, i, k) * xi[i] * Z[a_idx, k] + eps3(a_idx, i, k) * xi[i] * Z[j, k]
                for i in range(3)
                for k in range(3)
            )
            eqs.append(val)
    for c_idx in range(3):
        eqs.append(sum(xi[d] * Z[d, c_idx] for d in range(3)))
    eqs.append(Z.trace())
    K0Z = K0 * Z
    for i in range(3):
        for j in range(i + 1, 3):
            eqs.append(K0Z[i, j] - K0Z[j, i])

    # Build 13x9 symbol matrix
    M_sys = sp.Matrix([[sp.diff(eq, zv) for zv in z_vars] for eq in eqs])
    # Check full column rank 9 generically (and compute exact 9x9 minor / Gram det)
    # Extract the exact kernel symbolically
    ker_generic = M_sys.nullspace()
    # Evaluate on a generic positive definite K0 (U_+)
    rank_posdef = M_sys.subs({a: 2, b: 3, c: 5, p: 1, q: 1}).rank()
    check(
        "P5 [symbolic]: Thm 8(2) 1st-order system L_{g_0}(Z) has full rank 9 (trivial kernel) on U_+",
        len(ker_generic) == 0 and rank_posdef == 9,
        f"generic_nullity={len(ker_generic)}, rank_on_U+={rank_posdef}",
    )

    # Control: on U_- at an M-null covector (b = 0, a = 1, q = 1, p = 0, c = 0 => det K0 = -1 != 0),
    # K_perp = diag(1, 0) is singular so L_{g_0} loses injectivity!
    M_null = M_sys.subs({a: 1, b: 0, c: 0, p: 0, q: 1})
    rank_null = M_null.rank()
    det_K_null = K0.subs({a: 1, b: 0, c: 0, p: 0, q: 1}).det()
    check(
        "C1b [control]: Thm 8(2) system L_{g_0} loses injectivity on U_- at M-null covector (ab = 0, det K != 0)",
        det_K_null != 0 and rank_null < 9,
        f"detK={det_K_null}, rank={rank_null}/9",
    )


# ============================================================================
# P6: Theorem 35(1) -- exact 4-term sum-of-squares symbol norm on S_xi (both branches)
# ============================================================================
def run_p6():
    a, b, c, p, q, t_s, u_s = sp.symbols("a b c p q t u")
    K = sp.Matrix([[a, 0, p], [0, b, q], [p, q, c]])
    h = sp.Matrix([[b * t_s, u_s, 0], [u_s, -a * t_s, 0], [0, 0, 0]])
    xi = [sp.Integer(0), sp.Integer(0), sp.Integer(1)]

    # Verify h in S_xi: h xi = 0 and <h, K> = 0
    assert (h * sp.Matrix(xi)) == sp.zeros(3, 1)
    assert sp.simplify((h * K).trace()) == 0

    M1 = sigma2_DM(xi, h)
    detK = K.det()
    # Explicit inverse (D adj_K)^{-1}(M1) = (1/det K)((1/2) tr(K M1) K - K M1 K)
    X = (sp.Rational(1, 2) * (K * M1).trace() * K - K * M1 * K) / detK
    # Cross-check X satisfies D adj_K(X) = M1
    assert sp.simplify(d_adj_poly(K, X) - M1) == sp.zeros(3, 3)

    # Compute |sigma(xi) h|^2 = sum_{i,j,k} (xi_i X_{jk} - xi_j X_{ik})^2
    norm2_def = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                comp = xi[i] * X[j, k] - xi[j] * X[i, k]
                norm2_def += comp**2
    norm2_def = sp.simplify(norm2_def)

    norm2_thm35 = (
        (a**2 + b**2) ** 3 * t_s**2
        + 8 * a**2 * b**2 * u_s**2
        + ((a**2 + b**2) * p * t_s + 2 * a * q * u_s) ** 2
        + (-(a**2 + b**2) * q * t_s + 2 * b * p * u_s) ** 2
    ) / (8 * detK**2)
    diff = sp.simplify(norm2_def - norm2_thm35)
    check(
        "P6a [symbolic]: Thm 35(1) exact 4-term sum-of-squares |sigma(xi) h|^2 on S_xi",
        diff == 0,
        f"diff={diff}",
    )

    # Check past the TT-characteristic wall: K = diag(2, 3, -3), xi = e_1 -> rotate to e_3: K = diag(3, -3, 2)
    # Wait: in Thm 35(1), K_perp = diag(3, -3), c = 2, p = q = 0 -> det K = -18, det M = 324.
    wall_subs = {a: 3, b: -3, c: 2, p: 0, q: 0}
    wall_norm2 = sp.simplify(norm2_def.subs(wall_subs))
    wall_claimed = sp.Rational(9, 4) * t_s**2 + sp.Rational(1, 4) * u_s**2
    # Also verify TT_xi HAS a nontrivial kernel at this same (K, xi):
    # For h_TT = diag(1, -1, 0) (tr = 0, h xi = 0), sigma(xi) h_TT should vanish!
    K_wall = K.subs(wall_subs)
    h_TT_ker = sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
    M1_tt = sigma2_DM(xi, h_TT_ker)
    X_tt = (sp.Rational(1, 2) * (K_wall * M1_tt).trace() * K_wall - K_wall * M1_tt * K_wall) / K_wall.det()
    sig_tt_norm2 = sum(
        (xi[i] * X_tt[j, k] - xi[j] * X_tt[i, k]) ** 2
        for i in range(3)
        for j in range(3)
        for k in range(3)
    )
    check(
        "P6b [symbolic]: Thm 35(1) past TT-wall (K=diag(2,3,-3), xi=e_1): S_xi gives (9/4)t^2+(1/4)u^2 > 0 while TT has kernel",
        sp.simplify(wall_norm2 - wall_claimed) == 0 and sig_tt_norm2 == 0,
        f"S_xi_norm2={wall_norm2}, TT_ker_norm2={sig_tt_norm2}",
    )

    # Check on M-null cone: b = 0, det K = -a q^2 != 0
    null_norm2 = sp.simplify(norm2_def.subs({b: 0}))
    null_claimed = (a**2 * (a**2 + q**2) * t_s**2 + (a * p * t_s + 2 * q * u_s) ** 2) / (8 * q**4)
    check(
        "P6c [symbolic]: Thm 35(1) on M-null cone (b=0, det K != 0) matches strictly positive formula",
        sp.simplify(null_norm2 - null_claimed) == 0,
        f"null_norm2={null_norm2}",
    )

    # Control: at singular K (b = 0, q = 0 => det K = 0), numerator of 4-term form vanishes at (t=0, u=1)
    num_sing = (
        (a**2 + b**2) ** 3 * t_s**2
        + 8 * a**2 * b**2 * u_s**2
        + ((a**2 + b**2) * p * t_s + 2 * a * q * u_s) ** 2
        + (-(a**2 + b**2) * q * t_s + 2 * b * p * u_s) ** 2
    ).subs({b: 0, q: 0, t_s: 0, u_s: 1})
    check(
        "C1c [control]: Thm 35(1) 4-term quadratic numerator degenerates at singular K (b=q=0)",
        num_sing == 0,
        f"numerator_at_(t=0,u=1)={num_sing}",
    )


if __name__ == "__main__":
    print("=== test_3034: Extensions B & C + Theorem 35 (Variational, Symbol, Coercivity) ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    run_p6()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
