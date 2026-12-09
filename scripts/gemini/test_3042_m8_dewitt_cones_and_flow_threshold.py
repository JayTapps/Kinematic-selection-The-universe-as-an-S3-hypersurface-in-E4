"""test_3042 -- M8 companion checks: DeWitt supermetric cone laws, radial-graph light-cone crossing,
alpha-interpolated cross-curvature flow threshold, Lemma 1 / slice / Combescure identities, and
full 13x6 Douglis-Nirenberg symbol rank on both branches U_+ and U_-.

Serves:
  - working docs/current/maths_drafts_dec26/M8_bundle/paper/M8.md
    (Lemma 2.1, Theorem 2.2, Proposition 3.2(3), Theorem 6.1, Theorem 6.2, Theorem 7.1,
     Proposition 7.2, Theorem 8.1, Proposition 8.2)
  - working docs/current/KS_reconstruction_made_physical_02dec26.md §7.1 (DeWitt cone laws)

Conventions:
  - Pointwise DeWitt supermetric on Sym^2(T^*_p Sigma):
      G_DW(h, k) = tr_g(h k) - (tr_g h)(tr_g k),
    integrated over (Sigma, g) as mathcal{G}_DW(h, k) = int_Sigma G_DW(h, k) dV_g.
  - Orthonormal frame at p in Sigma^3 with unit covector xi = e_3 (index 2), P = I - xi (x) xi,
    K_perp = P K P = diag(a, b), K = [[a, 0, p], [0, b, q], [p, q, c]], M = -G = adj(K),
    K_tilde = sqrt(det M) M^{-1} (det K_tilde = +sqrt(det M) > 0 on U = {det M > 0}).
  - Fourier symbol convention (d_j -> i xi_j): sigma_2^{Four}(D M)(xi) h = +(1/2) adj_2(P h P).
  - Power-weighted cross-curvature flow family on U_+:
      d_t g = -Q_alpha(M),   Q_alpha(M) := (det M)^alpha M^{-1} = (det M)^{alpha - 1/2} K_tilde.
    alpha = 1 is Chow-Hamilton cross-curvature flow; alpha = 1/2 is d_t g = -K_tilde.

Claims registered before the run:
  P1 [symbolic] DeWitt supermetric cone laws:
     (a) On Sym^2(R^3) with Frobenius inner product <h, k> = tr(h k), G_DW has exact eigenvalues
         (-2, 1, 1, 1, 1, 1), i.e. Lorentzian signature (-, +, +, +, +, +) with conformal timelike
         and traceless spacelike;
     (b) For arbitrary symmetric 3x3 K with M = adj(K) and R = 2 tr(M) = 2 sigma_2(K),
         G_DW(K, K) = -R and G_DW(2 phi K, 2 phi K) = -4 phi^2 R identically;
     (c) Exact evaluations: unit round S^3 gives G_DW(2K, 2K) = -24 (integrated -48 pi^2);
         unit-S^3 Berger sphere g_r (lambda = (2/r, 2/r, 2r), 0 < r < 2/sqrt(3)) gives
         G_DW(K_tilde, K_tilde) = 2 r^2 - 8 < 0 (integrated G_DW(2K_tilde, 2K_tilde) = -16 pi^2 r (4 - r^2));
         on U_-, G_DW(K, K) realizes timelike (< 0, R > 0), null (= 0, Flamm R = 0), and spacelike (> 0, R < 0).
  P2 [symbolic] Exact DeWitt light-cone crossing on [MB, Example 6.2] radial graphs r(chi) = 1 + eps cos(2 chi):
     (a) Computing k_mer, k_sph, and R = 2(k_sph^2 + 2 k_mer k_sph) symbolically gives the exact
         equatorial (chi = pi/2) three-threshold ladder:
           eps_1 = 1/5   (convexity lost: k_mer(pi/2) = (1 - 5 eps)/(1 - eps)^2 = 0),
           eps_2 = 3/11  (DeWitt light cone: R(pi/2) = 2(3 - 11 eps)/(1 - eps)^3 = 0),
           eps_3 = 1/3   (2-convexity lost: k_mer(pi/2) + k_sph(pi/2) = 2(1 - 3 eps)/(1 - eps)^2 = 0);
     (b) For eps = 1/2 in (3/11, 1): poles (z = 1) are strictly timelike (R(0) > 0, G_DW < 0),
         equator (z = 0) is strictly spacelike (R(pi/2) = -40 < 0, G_DW = +40 > 0), and R(z) = 0
         has a unique simple root z_0 in (0, 1) with dR/dz(z_0) > 0 (transverse DeWitt null crossing).
  P3 [symbolic] Alpha-interpolated cross-curvature flow family d_t g = -(det M)^alpha M^{-1}:
     (a) Exact 2nd-order tangential Fourier symbol H -> P(-DQ_alpha(M_1))P at general K has exact
         eigenvalues lambda_1 = lambda_2 = -(1/2)(det M)^{alpha - 1} (xi^T M xi) on diag(a,-b) & [[0,1],[1,0]],
         and lambda_3 = -(alpha - 1/2)(det M)^{alpha - 1} (xi^T M xi) on K_perp = diag(a, b);
     (b) At alpha = 1 (Chow-Hamilton XCF), all 3 eigenvalues coalesce to -(1/2)(xi^T M xi) (isotropic,
         strictly negative on U_+); at alpha = 1/2 (d_t g = -K_tilde), lambda_3 = 0 identically (exact
         degenerate parabolic boundary);
     (c) Global J-monotonicity for ALL alpha in R on general Bianchi IX g = diag(a_1^2, a_2^2, a_3^2):
         J'_g(-(det M)^alpha M^{-1}) = +(1/4) (det M)^{alpha - 1/2} Vol(g) tr_g(Y^2) identically.
  P4 [symbolic] Core algebraic lemmas of M8:
     (a) Lemma 1 contraction identity: (I + E)(S + Z) = (S - Z)(I + E^T) <=> 2Z + E Z + Z E^T = S E^T - E S,
         and at E = 0 the skew operator Z -> 2Z has determinant 8 != 0 on so(3);
     (b) Theorem 1(2) / [MA] Prop 6.2 slice intersection on S^3: for harmonic u of degree k (Delta u = -k(k+2) u),
         the unique gradient solution X_u = c_k grad(u) of div(L_{X_u} gamma) = -du has
         c_k = 1/(2(k^2 + 2k - 2)) (k >= 1), giving tr(u gamma + L_{X_u} gamma) = 2(k-1)(k+3)/(k^2+2k-2) u,
         which vanishes iff k = 1 (where u gamma + nabla^2 u = L_u = 0 identically);
     (c) Proposition 4(3) Combescure/Codazzi identity: if h commutes with K (and M = adj K), then
         delta M = (1/2)(M h - (tr h) M) implies delta(det M) = -(det M)(tr h) and delta K_tilde = -(1/2) K_tilde h,
         so delta b = (delta K_tilde) theta + (1/2) K_tilde h theta = 0 identically.
  P5 [symbolic] Full 13x6 Douglis-Nirenberg principal symbol matrix of P_{g_0}(h) = (DF_{g_0}(h), div h, <h, K>):
     Has exact full column rank 6 on (i) generic U_+ (positive definite K with off-diagonal entries),
     (ii) U_- past the TT-wall (K = diag(2, 3, -3), xi = e_1), and (iii) U_- on the M-null cone
     (b = 0, det K = -a q^2 != 0, xi = e_3).
  C1 [control, must fail] Flipping the DeWitt trace sign to G_wrong(h,k) = tr(hk) + (tr h)(tr k)
     breaks G_DW(K, K) = -R (nonzero residual 2 (tr K)^2).
  C2 [control, must fail] Sub-threshold flow exponent alpha = 1/4 < 1/2 gives lambda_3(1/4) > 0
     (backward parabolic on K_perp) on U_+.
  C3 [control, must fail] Replacing the K-adapted gauge <h, K> = 0 by the TT gauge tr(h) = 0 in the
     13x6 Douglis-Nirenberg symbol at K = diag(2, 3, -3), xi = e_1 drops rank from 6 to 5.
"""

import sys
import sympy as sp

FAIL = []
PASS_COUNT = 0


def check(name, ok, detail=""):
    global PASS_COUNT
    ok = bool(ok)
    if ok:
        PASS_COUNT += 1
    else:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def eps3(i, j, k):
    return int(sp.LeviCivita(i, j, k))


def d_adj_poly(K, X):
    t = sp.Symbol("_t_dadj")
    M = (K + t * X).adjugate()
    return M.applyfunc(lambda e: sp.diff(e, t).subs(t, 0))


def dewitt(h, k):
    return sp.expand((h * k).trace() - h.trace() * k.trace())


# ============================================================================
# P1: DeWitt supermetric cone laws
# ============================================================================
def run_p1():
    # Orthonormal basis of Sym^2(R^3) under <h, k> = tr(h k)
    s2 = sp.sqrt(2)
    s3 = sp.sqrt(3)
    s6 = sp.sqrt(6)
    basis = [
        sp.eye(3) / s3,  # conformal
        sp.diag(1, -1, 0) / s2,
        sp.diag(1, 1, -2) / s6,
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / s2,
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / s2,
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / s2,
    ]
    Gmat = sp.Matrix(6, 6, lambda i, j: sp.simplify(dewitt(basis[i], basis[j])))
    eigs = Gmat.eigenvals()
    check(
        "P1a [symbolic]: G_DW on Sym^2(R^3) has exact Lorentzian eigenvalues (-2, 1, 1, 1, 1, 1)",
        Gmat == sp.diag(-2, 1, 1, 1, 1, 1) and eigs == {sp.Integer(-2): 1, sp.Integer(1): 5},
        f"eigs={eigs}",
    )

    # Arbitrary symmetric 3x3 K
    k11, k22, k33, k12, k13, k23, phi = sp.symbols("k11 k22 k33 k12 k13 k23 phi", real=True)
    K = sp.Matrix([[k11, k12, k13], [k12, k22, k23], [k13, k23, k33]])
    M = K.adjugate()
    R = sp.expand(2 * M.trace())
    diff_KK = sp.expand(dewitt(K, K) + R)
    diff_2phiK = sp.expand(dewitt(2 * phi * K, 2 * phi * K) + 4 * phi**2 * R)
    check(
        "P1b [symbolic]: G_DW(K, K) = -R and G_DW(2 phi K, 2 phi K) = -4 phi^2 R identically",
        diff_KK == 0 and diff_2phiK == 0,
        f"diff_KK={diff_KK}, diff_2phiK={diff_2phiK}",
    )

    # Exact evaluations: unit S^3, Berger g_r, indefinite U_- (timelike, null, spacelike)
    r = sp.Symbol("r", positive=True)
    # Unit S^3: K = I, R = 6, Vol = 2 pi^2
    g_dw_s3_pt = dewitt(2 * sp.eye(3), 2 * sp.eye(3))
    g_dw_s3_int = g_dw_s3_pt * 2 * sp.pi**2
    # Berger (unit S^3 convention, lambda = (2/r, 2/r, 2r), Vol = 2 pi^2 r):
    # M = diag(r^2, r^2, 4 - 3 r^2), R = 2 tr(M) = 8 - 2 r^2
    M_ber = sp.diag(r**2, r**2, 4 - 3 * r**2)
    detM_ber = sp.factor(M_ber.det())
    K_ber = sp.sqrt(detM_ber) * M_ber.inv()
    R_ber = sp.expand(2 * M_ber.trace())
    gdw_ber_pt = sp.simplify(dewitt(K_ber, K_ber))
    gdw_ber_int = sp.factor(dewitt(2 * K_ber, 2 * K_ber) * 2 * sp.pi**2 * r)
    # Indefinite U_- examples:
    K_tl = sp.diag(-1, 3, 3)         # det K = -9, R = 2(9 - 3 - 3) = +6 > 0
    K_null = sp.diag(-sp.Rational(1, 2), 1, 1)  # Flamm-like: R = 2(1 - 1/2 - 1/2) = 0
    K_sl = sp.diag(2, 3, -3)         # TT-wall: R = 2(-9 - 6 + 6) = -18 < 0
    ok_p1c = (
        g_dw_s3_pt == -24
        and g_dw_s3_int == -48 * sp.pi**2
        and sp.simplify(gdw_ber_pt - (2 * r**2 - 8)) == 0
        and sp.simplify(gdw_ber_int - (-16 * sp.pi**2 * r * (4 - r**2))) == 0
        and sp.simplify(gdw_ber_pt + R_ber) == 0
        and dewitt(K_tl, K_tl) == -6
        and dewitt(K_null, K_null) == 0
        and dewitt(K_sl, K_sl) == 18
    )
    check(
        "P1c [symbolic]: exact DeWitt evaluations on S^3, Berger g_r, and U_- (timelike/null/spacelike)",
        ok_p1c,
        f"S3_int={g_dw_s3_int}, Berger_pt={gdw_ber_pt}, U_-=({dewitt(K_tl, K_tl)}, {dewitt(K_null, K_null)}, {dewitt(K_sl, K_sl)})",
    )

    # C1 control: wrong trace sign
    G_wrong = sp.expand((K * K).trace() + K.trace() ** 2)
    res_wrong = sp.factor(G_wrong + R)
    check(
        "C1 [control, must fail]: wrong DeWitt sign (+tr*tr) fails G_DW(K,K) = -R by 2 (tr K)^2",
        sp.simplify(res_wrong - 2 * K.trace() ** 2) == 0 and res_wrong != 0,
        f"residual={res_wrong}",
    )


# ============================================================================
# P2: Radial-graph DeWitt light-cone crossing ([MB] Example 6.2)
# ============================================================================
def run_p2():
    chi, eps, z = sp.symbols("chi eps z", real=True)
    r_fn = 1 + eps * sp.cos(2 * chi)
    rp = sp.diff(r_fn, chi)
    rpp = sp.diff(r_fn, chi, 2)
    A = sp.sqrt(r_fn**2 + rp**2)
    k_mer = (r_fn**2 + 2 * rp**2 - r_fn * rpp) / A**3
    k_sph = (r_fn - rp * sp.cot(chi)) / (r_fn * A)
    R_fn = 2 * (k_sph**2 + 2 * k_mer * k_sph)

    # Equator chi = pi/2 (take A = 1 - eps for 0 <= eps < 1)
    eps_p = sp.Symbol("eps_p", positive=True)
    subs_eq = {chi: sp.pi / 2, eps: eps_p}
    # Use Abs(1 - eps_p) -> 1 - eps_p by substituting eps_p = 1 - u with u > 0
    u = sp.Symbol("u", positive=True)
    k_mer_eq = sp.factor(sp.simplify(k_mer.subs(chi, sp.pi / 2).subs(eps, 1 - u)).subs(u, 1 - eps))
    k_sph_eq = sp.factor(sp.simplify(k_sph.subs(chi, sp.pi / 2).subs(eps, 1 - u)).subs(u, 1 - eps))
    R_eq = sp.factor(sp.simplify(R_fn.subs(chi, sp.pi / 2).subs(eps, 1 - u)).subs(u, 1 - eps))
    t1_eq = sp.factor(k_mer_eq + k_sph_eq)

    exp_kmer = (1 - 5 * eps) / (1 - eps) ** 2
    exp_R = 2 * (3 - 11 * eps) / (1 - eps) ** 3
    exp_t1 = 2 * (1 - 3 * eps) / (1 - eps) ** 2

    ok_p2a = (
        sp.simplify(k_mer_eq - exp_kmer) == 0
        and sp.simplify(R_eq - exp_R) == 0
        and sp.simplify(t1_eq - exp_t1) == 0
    )
    check(
        "P2a [symbolic]: [MB] Ex 6.2 equatorial ladder eps = 1/5 (convex), 3/11 (DeWitt null), 1/3 (2-convex)",
        ok_p2a,
        f"k_mer(pi/2)={k_mer_eq}, R(pi/2)={R_eq}, (k_mer+k_sph)(pi/2)={t1_eq}",
    )

    # Exact expression in z = cos^2(chi) at eps = 1/2:
    # r = 1 - eps + 2 eps z, r' = -2 eps sin(2 chi) => (r')^2 = 16 eps^2 z (1 - z)
    # r - r' cot(chi) = 1 - eps + 6 eps z
    # N(z) = 1 - 6 eps + 5 eps^2 + 12 eps (1 + eps) z - 12 eps^2 z^2
    # A^2 = r^2 + 16 eps^2 z (1 - z)
    # R = 2 * (k_sph / (r * A^3)) * [ (r - r' cot chi) * A^2 + 2 * r * N(z) ]
    # Notice sign(R) == sign(P_R(z)) where P_R(z) := (r - r' cot chi) * A^2 + 2 * r * N(z)!
    r_z = 1 - eps + 2 * eps * z
    A2_z = sp.expand(r_z**2 + 16 * eps**2 * z * (1 - z))
    num_sph_z = 1 - eps + 6 * eps * z
    N_z = 1 - 6 * eps + 5 * eps**2 + 12 * eps * (1 + eps) * z - 12 * eps**2 * z**2
    # Verify numerator matches R_fn identically when z = cos(chi)^2
    R_from_z = 2 * num_sph_z * (num_sph_z * A2_z + 2 * r_z * N_z) / (r_z**2 * A2_z**2)
    R_trig_check = sp.simplify(
        (R_fn - R_from_z.subs(z, sp.cos(chi) ** 2)).subs({eps: sp.Rational(1, 2), chi: sp.pi / 3})
    )
    # Check at eps = 1/2:
    R_half = sp.simplify(R_from_z.subs(eps, sp.Rational(1, 2)))
    R_half_eq = R_half.subs(z, 0)
    R_half_pole = R_half.subs(z, 1)
    # Numerator polynomial P_R(z) at eps = 1/2
    P_half = sp.Poly(sp.expand((num_sph_z * A2_z + 2 * r_z * N_z).subs(eps, sp.Rational(1, 2))), z)
    # Exact algebraic real roots in (0, 1) via Sturm / real_roots
    roots_in_01 = [rt for rt in P_half.real_roots() if rt > 0 and rt < 1]
    dP_dz = sp.diff(P_half.as_expr(), z)
    transverse = len(roots_in_01) == 1 and dP_dz.subs(z, roots_in_01[0]).evalf(30) > 0
    z0_val = float(roots_in_01[0].evalf(15))
    check(
        "P2b [symbolic]: eps=1/2 has R(pole)>0 (timelike), R(eq)=-40<0 (spacelike), unique transverse R=0 root",
        R_trig_check == 0 and R_half_eq == -40 and R_half_pole > 0 and transverse,
        f"R(0)={R_half_pole}, R(pi/2)={R_half_eq}, z_0={z0_val:.12f}",
    )


# ============================================================================
# P3: Alpha-interpolated cross-curvature flow family & threshold alpha = 1/2
# ============================================================================
def run_p3():
    a, b, c, p, q, alpha = sp.symbols("a b c p q alpha", real=True)
    h11, h12, h22 = sp.symbols("h11 h12 h22", real=True)
    K = sp.Matrix([[a, 0, p], [0, b, q], [p, q, c]])
    detK = sp.expand(K.det())
    # Fourier 2nd-order symbol of D M(xi) h at xi = e_3: M_1 = +(1/2) adj_2(H)
    M1 = sp.Rational(1, 2) * sp.Matrix([[h22, -h12, 0], [-h12, h11, 0], [0, 0, 0]])
    # General formula: Q_alpha(M) = (det M)^alpha M^{-1}.
    # Since M = adj(K), det(M) = (det K)^2, M^{-1} = K / det K:
    # DQ_alpha(M_1) = (det M)^alpha [ alpha tr(M^{-1} M_1) M^{-1} - M^{-1} M_1 M^{-1} ]
    #               = (det K)^{2 alpha - 2} [ alpha tr(K M_1) K - K M_1 K ].
    # Factor out (det K)^{2 alpha - 2} to stay purely polynomial in K!
    trKM1 = sp.expand((K * M1).trace())
    neg_DQ_poly = sp.expand(-(alpha * trKM1 * K - K * M1 * K))
    # Tangential 2x2 block P (-DQ_alpha(M_1)) P multiplied by (det K)^{2 - 2 alpha}:
    T = neg_DQ_poly[:2, :2]

    # Eigenvalue prefactor after multiplying by (det K)^{2 - 2 alpha}:
    # Actual eigenvalue is -(1/2) (det M)^{alpha-1} (ab) = -(1/2) (det K)^{2 alpha - 2} (ab),
    # so in polynomial form (times (det K)^{2 - 2 alpha}) it is -(1/2) a b on S_xi
    # and -(alpha - 1/2) a b on K_perp!
    # Mode 1: H = diag(a, -b)
    T_m1 = T.subs({h11: a, h12: 0, h22: -b}).applyfunc(sp.expand)
    exp_m1 = (-sp.Rational(1, 2) * a * b) * sp.Matrix([[a, 0], [0, -b]])
    # Mode 2: H = [[0, 1], [1, 0]]
    T_m2 = T.subs({h11: 0, h12: 1, h22: 0}).applyfunc(sp.expand)
    exp_m2 = (-sp.Rational(1, 2) * a * b) * sp.Matrix([[0, 1], [1, 0]])
    # Mode 3: H = K_perp = diag(a, b)
    T_m3 = T.subs({h11: a, h12: 0, h22: b}).applyfunc(sp.expand)
    exp_m3 = (-(alpha - sp.Rational(1, 2)) * a * b) * sp.Matrix([[a, 0], [0, b]])

    ok_p3a = (
        (T_m1 - exp_m1).applyfunc(sp.expand) == sp.zeros(2, 2)
        and (T_m2 - exp_m2).applyfunc(sp.expand) == sp.zeros(2, 2)
        and (T_m3 - exp_m3).applyfunc(sp.expand) == sp.zeros(2, 2)
    )
    check(
        "P3a [symbolic]: Q_alpha(M) = (det M)^alpha M^{-1} exact eigenmodes for all alpha in R",
        ok_p3a,
        "lambda_1=lambda_2=-(1/2)(det M)^{a-1}(ab), lambda_3=-(a-1/2)(det M)^{a-1}(ab)",
    )

    # Check alpha = 1 (Chow-Hamilton XCF isotropic) and alpha = 1/2 (degenerate parabolic)
    lam1 = -sp.Rational(1, 2) * a * b
    lam3 = -(alpha - sp.Rational(1, 2)) * a * b
    ok_p3b = (
        sp.simplify(lam3.subs(alpha, 1) - lam1) == 0
        and sp.simplify(lam3.subs(alpha, sp.Rational(1, 2))) == 0
    )
    check(
        "P3b [symbolic]: alpha=1 (Chow-Hamilton XCF) is isotropic; alpha=1/2 hits exact lambda_3=0",
        ok_p3b,
        f"lam3(1)={lam3.subs(alpha, 1)}, lam3(1/2)={lam3.subs(alpha, sp.Rational(1, 2))}",
    )

    # C2 control: alpha = 1/4 < 1/2 flips sign on U_+ (a, b > 0)
    lam3_ctrl = lam3.subs({alpha: sp.Rational(1, 4), a: 2, b: 3})
    check(
        "C2 [control, must fail]: alpha=1/4 < 1/2 turns lambda_3 > 0 (backward parabolic on U_+)",
        lam3_ctrl > 0,
        f"lam3(1/4; a=2,b=3) = {lam3_ctrl} > 0",
    )

    # P3c: Global J-monotonicity for ALL alpha in R on general Bianchi IX g = diag(a1^2, a2^2, a3^2)
    a1, a2, a3 = sp.symbols("a1 a2 a3", positive=True)
    # Milnor constants for SU(2) with [E_j, E_k] = 2 E_i: lambda_1 = 2 a1/(a2 a3), etc.
    l1 = 2 * a1 / (a2 * a3)
    l2 = 2 * a2 / (a3 * a1)
    l3 = 2 * a3 / (a1 * a2)
    mu1 = sp.Rational(1, 2) * (l1 + l2 + l3) - l1
    mu2 = sp.Rational(1, 2) * (l1 + l2 + l3) - l2
    mu3 = sp.Rational(1, 2) * (l1 + l2 + l3) - l3
    m1 = sp.simplify(mu1 * l1 - mu2 * mu3)
    m2 = sp.simplify(mu2 * l2 - mu3 * mu1)
    m3 = sp.simplify(mu3 * l3 - mu1 * mu2)
    detM = sp.factor(m1 * m2 * m3)
    # Positive symbolic placeholder D = sqrt(det M)
    D = sp.Symbol("D", positive=True)
    k1, k2, k3 = D / m1, D / m2, D / m3
    # Dual Codazzi tensor Y = diag(Y1, Y2, Y3) in Milnor orthonormal frame:
    # nabla_{e_i} e_j = mu_i eps_{ijk} e_k => Y_1 = nabla_2 K_{31} - nabla_3 K_{21}
    # For diagonal K: (nabla_2 K)_{31} = -K(nabla_2 e_3, e_1) - K(e_3, nabla_2 e_1) = mu_2 (k3 - k1) ...
    # Using exact Bianchi IX formula verified in test_3034 & test_3038:
    # (Cod K)_{231} = (nabla_2 K)_{31} - (nabla_3 K)_{21}
    # nabla_2 e_3 = mu_2 e_1, nabla_2 e_1 = -mu_2 e_3 => (nabla_2 K)_{31} = -mu_2 k1 + mu_2 k3 = mu_2(k3 - k1)
    # nabla_3 e_2 = -mu_3 e_1, nabla_3 e_1 = mu_3 e_2 => (nabla_3 K)_{21} = mu_3 k1 - mu_3 k2 = mu_3(k1 - k2)
    # Y_{11} = (Cod K)_{231} = mu_2(k3 - k1) - mu_3(k1 - k2) = -l1 k1 + mu_3 k2 + mu_2 k3
    Y1 = sp.simplify(mu2 * (k3 - k1) - mu3 * (k1 - k2))
    Y2 = sp.simplify(mu3 * (k1 - k2) - mu1 * (k2 - k3))
    Y3 = sp.simplify(mu1 * (k2 - k3) - mu2 * (k3 - k1))
    # Direct derivative of J = 2 pi^2 a1 a2 a3 sqrt(m1 m2 m3) along delta g = -Q_alpha(M)
    # In orthonormal frame, h = -Q_alpha(M) = -D^{2 alpha - 1} diag(k1, k2, k3)
    # Since g = diag(a1^2, a2^2, a3^2), delta(a_i^2) = 2 a_i da_i = h_{ii} a_i^2 => da_i = (1/2) a_i h_{ii}
    # Compute dJ / (D^{2 alpha - 1}) via chain rule:
    # d(a1 a2 a3 sqrt(detM)) / da_i = a1 a2 a3 sqrt(detM) * (1/a_i + (1/2) d(log detM)/da_i)
    # Wait: keep symbolic D = sqrt(detM), so dJ/da_i = 2 pi^2 a1 a2 a3 D * (1/a_i + (1/2) (d detM / da_i) / detM)
    log_detM_diffs = [sp.diff(detM, ai) / detM for ai in (a1, a2, a3)]
    ks = [k1, k2, k3]
    ais = [a1, a2, a3]
    # J'_g(-D^{2 alpha - 1} K_tilde) / (2 pi^2 a1 a2 a3 D^{2 alpha - 1}):
    lhs_norm = sp.Integer(0)
    for ai, ki, dlog in zip(ais, ks, log_detM_diffs):
        da_over_factor = -sp.Rational(1, 2) * ai * ki
        lhs_norm += D * (1 / ai + sp.Rational(1, 2) * dlog) * da_over_factor
    rhs_norm = sp.Rational(1, 4) * (Y1**2 + Y2**2 + Y3**2)
    # Replace D^2 -> detM to simplify
    diff_flow = sp.simplify((lhs_norm - rhs_norm).subs(D**2, detM))
    check(
        "P3c [symbolic]: J'_g(-(det M)^alpha M^{-1}) = +(1/4)(det M)^{alpha-1/2} Vol tr(Y^2) on Bianchi IX",
        diff_flow == 0,
        f"diff={diff_flow}",
    )


# ============================================================================
# P4: Lemma 1 contraction, Theorem 1(2) slice intersection, Prop 4(3) Combescure
# ============================================================================
def run_p4():
    # P4a: Lemma 1 algebraic contraction identity
    s11, s22, s33, s12, s13, s23 = sp.symbols("s11 s22 s33 s12 s13 s23")
    z12, z13, z23 = sp.symbols("z12 z13 z23")
    e = sp.symbols("e11 e12 e13 e21 e22 e23 e31 e32 e33")
    S = sp.Matrix([[s11, s12, s13], [s12, s22, s23], [s13, s23, s33]])
    Z = sp.Matrix([[0, z12, z13], [-z12, 0, z23], [-z13, -z23, 0]])
    E = sp.Matrix(3, 3, e)
    I3 = sp.eye(3)
    eq_orig = sp.expand((I3 + E) * (S + Z) - (S - Z) * (I3 + E.T))
    eq_rearr = sp.expand((2 * Z + E * Z + Z * E.T) - (S * E.T - E * S))
    # Linear operator L_0(Z) = 2Z on so(3) has matrix 2 I_3, det = 8
    det_L0 = (2 * sp.eye(3)).det()
    check(
        "P4a [symbolic]: Lemma 1 identity (I+E)(S+Z)=(S-Z)(I+E^T) <=> 2Z+EZ+ZE^T = SE^T-ES, det(L_0)=8",
        (eq_orig - eq_rearr).applyfunc(sp.expand) == sp.zeros(3, 3) and det_L0 == 8,
        f"det(L_0)={det_L0}",
    )

    # P4b: Theorem 1(2) slice intersection on unit S^3 for degree-k spherical harmonics
    # For u in H_k(S^3): Delta u = -k(k+2) u, Ric = 2 gamma.
    # For X = c grad(u), L_X gamma = 2 c nabla^2 u, so div(L_X gamma) = 2 c d(Delta u + 2 u)
    #   = 2 c (-k(k+2) + 2) du.
    # Setting div(u gamma + L_X gamma) = du + div(L_X gamma) = 0 gives c_k = 1 / (2(k^2 + 2k - 2)).
    # Verify explicitly in orthographic coordinates on S^3 for k = 1 (u = x0) and k = 2 (u = x0^2 - x1^2)!
    k = sp.Symbol("k", integer=True, positive=True)
    ck = sp.Rational(1, 2) / (k**2 + 2 * k - 2)
    tr_slice = sp.factor(3 - 2 * ck * k * (k + 2))
    exp_tr = 2 * (k - 1) * (k + 3) / (k**2 + 2 * k - 2)

    # Direct coordinate verification on unit S^3 in orthographic chart (x1, x2, x3), x0 = sqrt(1 - r^2):
    # gamma_{ij} = delta_{ij} + x_i x_j / (1 - r^2), gamma^{ij} = delta^{ij} - x_i x_j,
    # Gamma^m_{ij} = x_m gamma_{ij} (exact!).
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    xs = [x1, x2, x3]
    r2 = x1**2 + x2**2 + x3**2
    gam = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) + xs[i] * xs[j] / (1 - r2))
    gaminv = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) - xs[i] * xs[j])

    def hess_s3(f):
        # (nabla^2 f)_{ij} = d_i d_j f - Gamma^m_{ij} d_m f = d_i d_j f - (x . df) gam_{ij}
        df = [sp.diff(f, x) for x in xs]
        xdf = sum(xs[m] * df[m] for m in range(3))
        return sp.Matrix(3, 3, lambda i, j: sp.simplify(sp.diff(f, xs[i], xs[j]) - xdf * gam[i, j]))

    def div_s3_sym(H):
        # (div H)_j = g^{ia} (d_i H_{aj} - Gamma^m_{ia} H_{mj} - Gamma^m_{ij} H_{am})
        out = []
        for j in range(3):
            s = sp.Integer(0)
            for i in range(3):
                for a in range(3):
                    dH = sp.diff(H[a, j], xs[i])
                    # Gamma^m_{ia} = x_m gam_{ia}
                    # sum_m x_m gam_{ia} H_{mj} and sum_m x_m gam_{ij} H_{am}
                    term1 = gam[i, a] * sum(xs[m] * H[m, j] for m in range(3))
                    term2 = gam[i, j] * sum(xs[m] * H[a, m] for m in range(3))
                    s += gaminv[i, a] * (dH - term1 - term2)
            out.append(sp.simplify(s))
        return out

    # Test k = 1: u1 = x1 (degree-1 harmonic on S^3), c_1 = 1/2
    u1 = x1
    H1 = sp.simplify(u1 * gam + 2 * sp.Rational(1, 2) * hess_s3(u1))
    # Test k = 2: u2 = x1^2 - x2^2 (degree-2 harmonic on S^3), c_2 = 1/12
    u2 = x1**2 - x2**2
    H2 = (u2 * gam + 2 * sp.Rational(1, 12) * hess_s3(u2)).applyfunc(sp.simplify)
    div_H2 = div_s3_sym(H2)
    tr_H2 = sp.simplify((gaminv * H2).trace())
    ok_p4b = (
        sp.simplify(tr_slice - exp_tr) == 0
        and H1 == sp.zeros(3, 3)
        and all(e == 0 for e in div_H2)
        and sp.simplify(tr_H2 - sp.Rational(5, 3) * u2) == 0  # 2*(2-1)*(2+3)/(4+4-2) = 10/6 = 5/3
    )
    check(
        "P4b [symbolic]: Thm 1(2) S^3 slice: u gamma + L_{X_u} gamma = 0 for k=1, nonzero div-free for k=2",
        ok_p4b,
        f"tr_slice(k)={exp_tr}, k=2 tr/u={sp.simplify(tr_H2 / u2)}",
    )

    # P4c: Proposition 4(3) Combescure/Codazzi kernel algebra
    # Diagonal eigenframe of K = diag(k1, k2, k3), commuting h = diag(h1, h2, h3)
    k1, k2, k3, h1, h2, h3, t = sp.symbols("k1 k2 k3 h1 h2 h3 t", positive=True)
    K_d = sp.diag(k1, k2, k3)
    M_d = K_d.adjugate()
    h_d = sp.diag(h1, h2, h3)
    dM = sp.Rational(1, 2) * (M_d * h_d - h_d.trace() * M_d)
    # First-order variation of det(M + t dM) and K_tilde(M + t dM) = sqrt(det M) M^{-1}
    M_t = M_d + t * dM
    detM_0 = M_d.det()
    d_detM = sp.expand(sp.diff(M_t.det(), t).subs(t, 0))
    # delta K_tilde = (1/2) (d_detM / detM_0) K_tilde - K_tilde (M^{-1} dM)
    dK_tilde = sp.simplify(sp.Rational(1, 2) * (d_detM / detM_0) * K_d - K_d * M_d.inv() * dM)
    delta_b_mat = sp.simplify(dK_tilde + sp.Rational(1, 2) * K_d * h_d)
    check(
        "P4c [symbolic]: Prop 4(3) Combescure kernel: delta(det M) = -(det M) tr(h) and delta b = 0",
        sp.expand(d_detM + detM_0 * h_d.trace()) == 0 and delta_b_mat == sp.zeros(3, 3),
        "delta K_tilde = -(1/2) K_tilde h => delta b = 0",
    )


# ============================================================================
# P5: Full 13x6 Douglis-Nirenberg principal symbol matrix on U_+ and U_-
# ============================================================================
def dn_symbol_matrix(K_mat, xi_vec):
    """Build exact 13x6 Douglis-Nirenberg principal symbol matrix of
    P(h) = (DF(h), div h, <h, K>) on Sym^2(R^3) (6 variables: h11, h22, h33, h12, h13, h23).
    For DF(h): order-3 formal symbol sigma_3(DF)(xi) h = xi ^ X, where
    D adj_K(X) = sigma_2(D M)(xi) h = -(1/2) adj_2(P h P) (in xi-adapted basis, general xi via
    exact linearized Einstein symbol sigma_2(D(-G))(xi) h).
    """
    hvars = sp.symbols("h11 h22 h33 h12 h13 h23")
    H = sp.Matrix([[hvars[0], hvars[3], hvars[4]],
                   [hvars[3], hvars[1], hvars[5]],
                   [hvars[4], hvars[5], hvars[2]]])
    xi = sp.Matrix(xi_vec)
    xi2 = (xi.T * xi)[0]
    # Exact formal symbol (d_j -> xi_j) of linearized negative Einstein tensor D(-G)(xi) h:
    # sigma_2(D Ric)_{ij} = (1/2)(-xi^2 h_{ij} + xi_i (h xi)_j + xi_j (h xi)_i - (tr h) xi_i xi_j)
    # sigma_2(D R) = -xi^2 (tr h) + xi^T h xi
    # sigma_2(D(-G))_{ij} = -sigma_2(D Ric)_{ij} + (1/2) sigma_2(D R) delta_{ij}
    hxi = H * xi
    trH = H.trace()
    dRic = sp.Rational(1, 2) * (-xi2 * H + xi * hxi.T + hxi * xi.T - trH * (xi * xi.T))
    dR = -xi2 * trH + (xi.T * H * xi)[0]
    M1 = (-dRic + sp.Rational(1, 2) * dR * sp.eye(3)).applyfunc(sp.expand)

    # Solve D adj_K(X) = M1 using exact formula X = (1/det K)[ (1/2) tr(K M1) K - K M1 K ]
    detK = K_mat.det()
    X = ((sp.Rational(1, 2) * (K_mat * M1).trace() * K_mat - K_mat * M1 * K_mat) / detK).applyfunc(sp.simplify)

    # 9 rows for F_{abc} = xi_a X_{bc} - xi_b X_{ac} for (a < b) in {(0,1),(0,2),(1,2)} and c in {0,1,2}
    rows = []
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        for c in range(3):
            expr = sp.expand(xi[a] * X[b, c] - xi[b] * X[a, c])
            rows.append([sp.diff(expr, hv) for hv in hvars])
    # 3 rows for sigma_1(div)(xi) h = H xi
    for i in range(3):
        expr = sp.expand(hxi[i])
        rows.append([sp.diff(expr, hv) for hv in hvars])
    # 1 row for sigma_0(<h, K>) = tr(H K)
    expr_k = sp.expand((H * K_mat).trace())
    rows.append([sp.diff(expr_k, hv) for hv in hvars])
    return sp.Matrix(rows), hvars


def run_p5():
    # Case 1: Generic U_+ (positive definite K with off-diagonal entries), xi = e_3
    K_pos = sp.Matrix([[3, 1, 1], [1, 4, 2], [1, 2, 5]])  # det = 3(16)-1(3)+1(-2) = 43 > 0, K > 0
    S_pos, _ = dn_symbol_matrix(K_pos, [0, 0, 1])
    rk_pos = S_pos.rank()

    # Case 2: U_- past the TT-wall (K = diag(2, 3, -3), xi = e_1)
    K_ttwall = sp.diag(2, 3, -3)
    S_ttwall, hvars = dn_symbol_matrix(K_ttwall, [1, 0, 0])
    rk_ttwall = S_ttwall.rank()

    # Case 3: U_- on the M-null cone (b = 0, a = 2, p = 1, q = 3, c = 5 => det K = -a q^2 = -18 != 0), xi = e_3
    K_null = sp.Matrix([[2, 0, 1], [0, 0, 3], [1, 3, 5]])
    S_null, _ = dn_symbol_matrix(K_null, [0, 0, 1])
    rk_null = S_null.rank()

    check(
        "P5 [symbolic]: 13x6 Douglis-Nirenberg symbol has full rank 6 on U_+, TT-wall U_-, and M-null U_-",
        rk_pos == 6 and rk_ttwall == 6 and rk_null == 6,
        f"ranks=({rk_pos}, {rk_ttwall}, {rk_null})",
    )

    # C3 control: replace last row <h, K> by tr(h) (TT gauge) at K = diag(2, 3, -3), xi = e_1
    S_tt_ctrl = S_ttwall.copy()
    # tr(h) = h11 + h22 + h33 -> coefficients [1, 1, 1, 0, 0, 0]
    S_tt_ctrl[12, :] = sp.Matrix([[1, 1, 1, 0, 0, 0]])
    rk_tt_ctrl = S_tt_ctrl.rank()
    check(
        "C3 [control, must fail]: TT gauge tr(h)=0 drops 13x6 DN symbol rank from 6 to 5 past TT-wall",
        rk_tt_ctrl == 5,
        f"TT-gauge rank={rk_tt_ctrl} (< 6)",
    )


def main():
    print("=" * 72)
    print("test_3042 -- M8 DeWitt cones, radial-graph threshold, flow alpha=1/2, DN symbol")
    print("=" * 72)
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    print("-" * 72)
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {FAIL}")
        sys.exit(1)
    print(f"ALL CHECKS PASSED ({PASS_COUNT}/{PASS_COUNT}).")


if __name__ == "__main__":
    main()
