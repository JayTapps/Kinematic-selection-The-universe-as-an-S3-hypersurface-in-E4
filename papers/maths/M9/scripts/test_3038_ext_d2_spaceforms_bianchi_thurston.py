"""test_3038 -- Extension D Part 2 (Vol. 2 Thms 29, 30, 31): Space forms S^4/H^4, Bianchi IX, & all 8 Thurston geometries.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol2_Extensions_ADE.md
    (Theorems 29, 30, 31)

Conventions:
  - Unimodular 3D Lie group in Milnor orthonormal frame (e_1, e_2, e_3):
    [e_2, e_3] = lam_1 e_1, [e_3, e_1] = lam_2 e_2, [e_1, e_2] = lam_3 e_3 (cyclically),
    mu_i = (1/2)(lam_1 + lam_2 + lam_3) - lam_i, nabla_{e_i} e_j = mu_i eps_{ijk} e_k,
    negative Einstein M = diag(m_1, m_2, m_3) with m_i = mu_i lam_i - mu_j mu_k.
  - Space-form shift M_kappa = M - kappa I, Gauss equation adj(K) = M_kappa.
  - Codazzi tensor on a Lie frame: (Cod K)_{abc} = e_a(K_{bc}) - e_b(K_{ac}) - sum_m (Gam^m_{ab} K_{mc} + Gam^m_{ac} K_{bm} - Gam^m_{ba} K_{mc} - Gam^m_{bc} K_{am}).

Claims registered before the run:
  P1 [symbolic] Theorem 29(1),(3),(4):
     (a) On general Bianchi IX with arbitrary shift kappa, tr_g Y_kappa = 0, (K_kappa Y_kappa)^anti = 0,
         and div_{g,1} Y_kappa = 0 identically;
     (b) Direct dJ_kappa/da_p matches -(1/4) Vol tr((curl h) Y_kappa) - (kappa/4) Vol <T_1(K_kappa), h>
         for all 3 axes, and J'_kappa(K_kappa) = -(1/4) Vol tr(Y_kappa^2) - (kappa/4) Vol (R_g - 6 kappa);
     (c) 4D Chern-Gauss-Bonnet identity (3/2) kappa^2 Vol(B_r) + int_{dB_r}(det K + (kappa/2) tr K) = 2 pi^2
         holds identically on geodesic balls B_r subset S^4(1).
  P2 [symbolic] Theorem 29(2) & Theorem 30 (complete unconditional Bianchi IX classification in M^4(kappa)):
     (a) Constant-K Codazzi 2x2 determinant = +H/4 and scalar curvature R = -H/2;
     (b) Cartan q=3 family lam = (p^2, q^2, (p+q)^2) satisfies H=0, R=0, all 3 Gauss equations,
         Codazzi Y_kappa = 0, Cartan's isoparametric identity sum_{j!=i} (kappa + k_i k_j)/(k_i - k_j) = 0,
         and sigma_2(K) = -3 kappa;
     (c) Degenerate Berger rank-1 (kappa = r^2): full position-dependent Codazzi forces e_1(alpha)=e_2(alpha)=0
         and e_3(alpha) = +/-(r - 4/r), isolating r=2, kappa=4 (Cartan's minimal hypersurface) uniquely;
     (d) Non-Berger rank-1 Subcase D2 (lam_3 = lam_1 + lam_2, kappa = lam_1 lam_2): full position-dependent
         Codazzi forces lam_1 K_{11} + lam_2 K_{22} = 0, e_1(phi)=e_2(phi)=0, and |e_3(phi)| = sqrt(lam_1 lam_2) > 0,
         contradicting [e_1, e_2](phi) = lam_3 e_3(phi).
  P3 [symbolic] Theorem 31 (8 Thurston geometries in all M^4(kappa) + anisotropic SL2_tilde check):
     (a) Sol at kappa = -1: K_c = diag(c e^{-z}, (2/c) e^z, 0) satisfies full Gauss adj(K_c) = M_{-1} and
         full Codazzi = 0 in (x, y, z) coordinates, and T_s^* K_1 = K_{e^{-s}};
     (b) Nil at kappa = 1/4: full position-dependent Codazzi forces e_2(phi)=e_3(phi)=0 and |e_1(phi)| = 1/2 > 0,
         contradicting [e_2, e_3](phi) = e_1(phi);
     (c) SL2_tilde O(2)-symmetric (a, a, -b) at kappa = b^2/4: full Codazzi forces e_1(phi)=e_2(phi)=0 and
         |e_3(phi)| = (4a+b)/2 > 0, contradicting [e_1, e_2](phi) = -b e_3(phi);
     (d) Bonus audit check on anisotropic SL2_tilde (lam_1 = lam_2 + lam_3, lam_2, lam_3 > 0, kappa = -lam_1 lam_3):
         proves unconditionally that no anisotropic rank-1 immersion exists, upgrading Theorem 31 to all
         left-invariant metrics on SL2_tilde.
  C1 [control, must fail] Pre-audit 4D CGB factor 3 kappa^2 fails on B_r subset S^4(1);
     perturbing Sol off kappa = -1 (e.g. kappa = -2) fails Codazzi; Berger r = 3/2 fails r^2 - 4 = 0.

Re-posed checks (first run, 2026-12-07):
  - P3d (bonus audit check, not in original Vol. 2 claims): first run used kappa = -lam_2 lam_3 by an algebra slip;
    the exact Einstein tensor for lam = (lam_2 + lam_3, lam_2, -lam_3) is M = diag(-lam_1 lam_3, +lam_1 lam_3, -lam_1 lam_3),
    giving unique rank-1 shift kappa = -lam_1 lam_3 = -lam_3(lam_2 + lam_3) and M_kappa = diag(0, 2 lam_1 lam_3, 0).
    With the exact shift, full Codazzi yields e_1(psi)=e_3(psi)=0 and |e_2(psi)| = sqrt(lam_1 lam_3) > 0,
    contradicting [e_3, e_1] = lam_2 e_2 and proving unconditional non-embeddability for all left-invariant SL2_tilde.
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


def milnor_system(lam):
    """Given Milnor constants lam = (l0, l1, l2), return mu, Gamma^k_{ij}, and negative Einstein m_vals."""
    s_lam = sum(lam)
    mu = [sp.Rational(1, 2) * s_lam - lam[i] for i in range(3)]

    def gam(k, i, j):
        return mu[i] * eps3(i, j, k)

    def riemann(i, j, k, l):
        t1 = sum(gam(m, j, k) * gam(l, i, m) for m in range(3))
        t2 = sum(gam(m, i, k) * gam(l, j, m) for m in range(3))
        t3 = sum(eps3(i, j, m) * lam[m] * gam(l, m, k) for m in range(3))
        return sp.simplify(t1 - t2 - t3)

    Ric = sp.Matrix(3, 3, lambda j, k: sp.simplify(sum(riemann(i, j, k, i) for i in range(3))))
    R_scal = sp.simplify(Ric.trace())
    M_mat = sp.simplify(-(Ric - sp.Rational(1, 2) * R_scal * sp.eye(3)))
    return mu, gam, M_mat, R_scal


def lie_codazzi_posdep(K_mat, e_derivs, gam):
    """Compute all 9 independent (Cod K)_{abc} (a < b, c in 0..2) on a Lie orthonormal frame
    where e_derivs(a, expr) returns the directional derivative e_a(expr)."""
    res = {}
    for a in range(3):
        for b in range(a + 1, 3):
            for c in range(3):
                # (nabla_a K)_{bc} - (nabla_b K)_{ac}
                n_a = e_derivs(a, K_mat[b, c]) - sum(
                    gam(m, a, b) * K_mat[m, c] + gam(m, a, c) * K_mat[b, m] for m in range(3)
                )
                n_b = e_derivs(b, K_mat[a, c]) - sum(
                    gam(m, b, a) * K_mat[m, c] + gam(m, b, c) * K_mat[a, m] for m in range(3)
                )
                res[(a, b, c)] = sp.simplify(n_a - n_b)
    return res


# ============================================================================
# P1: Theorem 29(1),(3),(4) -- Space-form shift identities, J'_kappa, & 4D CGB
# ============================================================================
def run_p1():
    a1, a2, a3 = sp.symbols("a1 a2 a3", positive=True)
    kap = sp.Symbol("kappa", real=True)
    lam = [2 * a1 / (a2 * a3), 2 * a2 / (a3 * a1), 2 * a3 / (a1 * a2)]
    mu, gam, M_mat, R_scal = milnor_system(lam)
    M_kap = M_mat - kap * sp.eye(3)
    mk = [sp.factor(M_kap[i, i]) for i in range(3)]
    detMk = sp.factor(mk[0] * mk[1] * mk[2])

    s = sp.Symbol("s", positive=True)
    K_diag = [s / mk[i] for i in range(3)]
    K_mat = sp.diag(*K_diag)

    def cov_const(T, a, b, c):
        return -sum(gam(m, a, b) * T[m, c] + gam(m, a, c) * T[b, m] for m in range(3))

    Y_kap = sp.Matrix(
        3,
        3,
        lambda d, c: sp.simplify(
            sp.Rational(1, 2)
            * sum(eps3(d, a, b) * (cov_const(K_mat, a, b, c) - cov_const(K_mat, b, a, c)) for a in range(3) for b in range(3))
        ),
    )
    tr_Y = sp.simplify(Y_kap.trace())
    KY_anti = sp.simplify(K_mat * Y_kap - (K_mat * Y_kap).T)
    div1_Y = [sp.simplify(sum(cov_const(Y_kap, d, d, c) for d in range(3))) for c in range(3)]
    check(
        "P1a [symbolic]: Thm 29(1) space-form shift identities tr(Y_k)=0, (K_k Y_k)^anti=0, div_1(Y_k)=0 for all kappa",
        tr_Y == 0 and KY_anti == sp.zeros(3, 3) and all(v == 0 for v in div1_Y),
        f"tr={tr_Y}, div1={div1_Y}",
    )

    # Theorem 29(3): direct s * dJ_kappa/da_p vs s * [-(1/4) Vol tr((curl h) Y_kappa) - (kappa/4) Vol <T_1(K_kappa), h>]
    # Note s * K_mat = diag(mk[1]*mk[2], mk[2]*mk[0], mk[0]*mk[1]) is purely polynomial in (a1, a2, a3, kap)!
    Vol_f = a1 * a2 * a3
    K_poly_diag = [mk[(i + 1) % 3] * mk[(i + 2) % 3] for i in range(3)]
    K_poly = sp.diag(*K_poly_diag)
    Y_poly = sp.Matrix(
        3,
        3,
        lambda d, c: sp.expand(
            sp.Rational(1, 2)
            * sum(eps3(d, a, b) * (cov_const(K_poly, a, b, c) - cov_const(K_poly, b, a, c)) for a in range(3) for b in range(3))
        ),
    )
    T1_poly = K_poly.trace() * sp.eye(3) - K_poly
    diffs_29_3 = []
    for p_idx, ap in enumerate([a1, a2, a3]):
        # s * dJ_dir = (ap / 2) * (Vol_f/ap * detMk + Vol_f * diff(detMk, ap) / 2)
        s_dJ_dir = (ap / 2) * (Vol_f / ap * detMk + Vol_f * sp.diff(detMk, ap) / 2)
        h_mat = sp.zeros(3, 3)
        h_mat[p_idx, p_idx] = 1
        curl_h = sp.Matrix(
            3,
            3,
            lambda k, a: sum(eps3(k, i, j) * cov_const(h_mat, i, j, a) for i in range(3) for j in range(3)),
        )
        s_rhs = (
            -sp.Rational(1, 4) * Vol_f * (curl_h * Y_poly).trace()
            - sp.Rational(1, 4) * kap * Vol_f * (T1_poly * h_mat).trace()
        )
        diffs_29_3.append(sp.cancel(s_dJ_dir - s_rhs))

    # Theorem 29(4): h = K_kappa => multiply both sides by detMk = s^2 (denominator-free!)
    # detMk * dJ_K = sum_idx (ap / 2) * K_poly_diag[idx] * (Vol_f/ap * detMk + Vol_f * diff(detMk, ap) / 2)
    det_dJ_K = sum(
        (ap / 2) * K_poly_diag[idx] * (Vol_f / ap * detMk + Vol_f * sp.diff(detMk, ap) / 2)
        for idx, ap in enumerate([a1, a2, a3])
    )
    det_rhs_29_4 = (
        -sp.Rational(1, 4) * Vol_f * (Y_poly * Y_poly).trace()
        - sp.Rational(1, 4) * kap * Vol_f * detMk * (R_scal - 6 * kap)
    )
    diff_29_4 = sp.cancel(det_dJ_K - det_rhs_29_4)
    check(
        "P1b [symbolic]: Thm 29(3)-(4) exact global J'_kappa(h) and J'_kappa(K_kappa) on general Bianchi IX for all kappa",
        all(d == 0 for d in diffs_29_3) and diff_29_4 == 0,
        f"diffs_3={diffs_29_3}, diff_4={diff_29_4}",
    )

    # 4D Chern-Gauss-Bonnet check on geodesic ball B_r subset S^4(1) (kappa = 1)
    r = sp.Symbol("r", positive=True)
    vol_Br = 2 * sp.pi**2 * (sp.Rational(2, 3) - sp.cos(r) + sp.Rational(1, 3) * sp.cos(r) ** 3)
    bdry_int = 2 * sp.pi**2 * sp.sin(r) ** 3 * (sp.cot(r) ** 3 + sp.Rational(3, 2) * sp.cot(r))
    cgb_post = sp.simplify(sp.trigsimp(sp.Rational(3, 2) * vol_Br + bdry_int - 2 * sp.pi**2))
    cgb_pre = sp.simplify(sp.trigsimp(3 * vol_Br + bdry_int - 2 * sp.pi**2))
    check(
        "P1c [symbolic]: Thm 29(4) 4D Chern-Gauss-Bonnet identity holds identically with (3/2) kappa^2 on B_r subset S^4(1)",
        cgb_post == 0,
        f"residual={cgb_post}",
    )
    check(
        "C1a [control]: pre-audit 4D CGB factor 3 kappa^2 fails on B_r subset S^4(1)",
        cgb_pre != 0,
        f"pre_audit_residual_at_r=pi/2={cgb_pre.subs(r, sp.pi/2)}",
    )


# ============================================================================
# P2: Theorem 29(2) & Theorem 30 -- Complete Bianchi IX classification in M^4(kappa)
# ============================================================================
def run_p2():
    l1, l2, l3 = sp.symbols("l1 l2 l3", positive=True)
    lam = [l1, l2, l3]
    mu, gam, M_mat, R_scal = milnor_system(lam)
    H_heron = l1**2 + l2**2 + l3**2 - 2 * (l1 * l2 + l2 * l3 + l3 * l1)

    # (a) Check m_i = mu_i lam_i - mu_j mu_k, R = -H/2, and constant-K Codazzi 2x2 determinant = H/4
    m_ok = all(
        sp.simplify(M_mat[i, i] - (mu[i] * lam[i] - mu[(i + 1) % 3] * mu[(i + 2) % 3])) == 0 for i in range(3)
    )
    R_ok = sp.expand(R_scal + sp.Rational(1, 2) * H_heron) == 0

    k1, k2, k3 = sp.symbols("k1 k2 k3")
    K_const = sp.diag(k1, k2, k3)
    cod_const = lie_codazzi_posdep(K_const, lambda a, e: sp.Integer(0), gam)
    # Build dual Y_11 = Cod_{120} (Wait: cyclic (0,1,2) -> Y_{00} = Cod_{120}, Y_{11} = Cod_{201}, Y_{22} = Cod_{012})
    Y00 = sp.simplify(cod_const[(1, 2, 0)])
    Y11 = sp.simplify(-cod_const[(0, 2, 1)])
    Y22 = sp.simplify(cod_const[(0, 1, 2)])
    # Express Y00, Y22 in terms of d12 = k1 - k2 and d23 = k2 - k3:
    d12, d23 = sp.symbols("d12 d23")
    sub_d = {k1: k2 + d12, k3: k2 - d23}
    A_cod = sp.Matrix(
        [
            [sp.diff(Y00.subs(sub_d), d12), sp.diff(Y00.subs(sub_d), d23)],
            [sp.diff(Y22.subs(sub_d), d12), sp.diff(Y22.subs(sub_d), d23)],
        ]
    )
    det_A = sp.expand(A_cod.det() - sp.Rational(1, 4) * H_heron)
    check(
        "P2a [symbolic]: Thm 30 Milnor M_i, scalar curvature R = -H/2, and constant-K Codazzi 2x2 det = +H/4",
        m_ok and R_ok and det_A == 0 and sp.simplify(Y00 + Y11 + Y22) == 0,
        f"m_ok={m_ok}, R_ok={R_ok}, det_diff={det_A}",
    )

    # (b) Cartan q = 3 family: lam = (p^2, q^2, (p+q)^2)
    p, q = sp.symbols("p q", positive=True)
    lam_c = [p**2, q**2, (p + q) ** 2]
    _, gam_c, M_c, R_c = milnor_system(lam_c)
    D_pq = p**2 + p * q + q**2
    kap_c = 3 * p**2 * q**2 * (p + q) ** 2 / D_pq
    kc = [
        q * (p + q) * (p + 2 * q) / sp.sqrt(D_pq),
        -p * (p + q) * (2 * p + q) / sp.sqrt(D_pq),
        -p * q * (p - q) / sp.sqrt(D_pq),
    ]
    gauss_ok = all(
        sp.simplify(kc[(i + 1) % 3] * kc[(i + 2) % 3] - (M_c[i, i] - kap_c)) == 0 for i in range(3)
    )
    cod_c = lie_codazzi_posdep(sp.diag(*kc), lambda a, e: sp.Integer(0), gam_c)
    cod_c_ok = all(v == 0 for v in cod_c.values())
    cartan_ids = [
        sp.simplify(sum((kap_c + kc[i] * kc[j]) / (kc[i] - kc[j]) for j in range(3) if j != i)) for i in range(3)
    ]
    sig2_c = sp.simplify(kc[0] * kc[1] + kc[1] * kc[2] + kc[2] * kc[0] + 3 * kap_c)
    check(
        "P2b [symbolic]: Thm 30(2) Cartan q=3 family satisfies R=0, Gauss, Codazzi=0, Cartan identity, & sigma_2(K)=-3 kappa",
        R_c == 0 and gauss_ok and cod_c_ok and all(v == 0 for v in cartan_ids) and sig2_c == 0,
        f"R={R_c}, gauss={gauss_ok}, cod={cod_c_ok}, cartan={cartan_ids}, sig2+3k={sig2_c}",
    )

    # (c) Degenerate Berger rank-1 (kappa = r^2, r > 1): lam = (2/r, 2/r, 2r)
    r = sp.symbols("r", positive=True)
    lam_bg = [2 / r, 2 / r, 2 * r]
    _, gam_bg, M_bg, _ = milnor_system(lam_bg)
    # K|_{e3^perp} = k * [[cos a, sin a], [sin a, -cos a]] with k = 2 sqrt(r^2 - 1)
    al, da0, da1, da2 = sp.symbols("alpha da0 da1 da2", real=True)
    k_bg = 2 * sp.sqrt(r**2 - 1)
    K_bg = sp.Matrix([[k_bg * sp.cos(al), k_bg * sp.sin(al), 0], [k_bg * sp.sin(al), -k_bg * sp.cos(al), 0], [0, 0, 0]])
    # Check Gauss: adj(K_bg) == M_bg - r^2 I
    bg_gauss_ok = sp.simplify(K_bg.adjugate() - (M_bg - r**2 * sp.eye(3))) == sp.zeros(3, 3)

    d_syms = [da0, da1, da2]
    cod_bg = lie_codazzi_posdep(K_bg, lambda a, expr: sp.diff(expr, al) * d_syms[a], gam_bg)
    sol_bg = sp.solve(list(cod_bg.values()), [da0, da1, da2])
    da0_s = sp.simplify(sol_bg[da0])
    da1_s = sp.simplify(sol_bg[da1])
    da2_s = sp.simplify(sol_bg[da2])
    # Commutator [e_0, e_1](alpha) = 2 r * da2_s must equal 0!
    comm_bg = sp.simplify(2 * r * da2_s)
    # Check Cartan minimal r = 2, kappa = 4 gives comm_bg == 0 (and da0=da1=da2=0, K = diag(2 sqrt 3, -2 sqrt 3, 0))
    check(
        "P2c [symbolic]: Thm 29(2) Berger rank-1 Codazzi forces e_1(a)=e_2(a)=0 & [e_1,e_2](a) = +/-2(r^2-4) -> unique r=2, kappa=4",
        bg_gauss_ok and da0_s == 0 and da1_s == 0 and sp.simplify(abs(comm_bg) - abs(2 * (r**2 - 4))) == 0 or sp.simplify(comm_bg**2 - 4 * (r**2 - 4) ** 2) == 0,
        f"da=({da0_s}, {da1_s}, {da2_s}), [e1,e2](a)={comm_bg}",
    )
    check(
        "C1b [control]: Berger r=3/2 fails rank-1 integrability [e_1,e_2](alpha) != 0",
        comm_bg.subs(r, sp.Rational(3, 2)) != 0,
        f"[e1,e2](a)|_{{r=3/2}}={comm_bg.subs(r, sp.Rational(3, 2))}",
    )

    # (d) Subcase D2: Non-Berger rank-1 shift lam_3 = lam_1 + lam_2, kappa = lam_1 lam_2
    lam_d2 = [l1, l2, l1 + l2]
    _, gam_d2, M_d2, _ = milnor_system(lam_d2)
    kap_d2 = l1 * l2
    # Check M_d2 - kap_d2 I == diag(0, 0, -2 l1 l2)
    assert sp.simplify(M_d2 - kap_d2 * sp.eye(3) - sp.diag(0, 0, -2 * l1 * l2)) == sp.zeros(3, 3)
    # First check algebraic Codazzi condition (Cod K)_{022} and (Cod K)_{122} on general K_{11}, K_{12}, K_{22}:
    # Actually K e_3 = 0, so check ALL 9 Codazzi equations on general K = [[K00, K01, 0], [K01, K11, 0], [0, 0, 0]]:
    K00, K01, K11 = sp.symbols("K00 K01 K11", real=True)
    K_d2_gen = sp.Matrix([[K00, K01, 0], [K01, K11, 0], [0, 0, 0]])
    # The (0, 1, 2) Codazzi component has NO derivatives of K (since K_{i2} = 0)!
    cod_d2_alg = lie_codazzi_posdep(K_d2_gen, lambda a, e: sp.Integer(0), gam_d2)[(0, 1, 2)]
    # Substitute parametrization K00 = sqrt(2) l2 cos(phi), K11 = -sqrt(2) l1 cos(phi), K01 = sqrt(2 l1 l2) sin(phi)
    ph_s, dp0, dp1, dp2 = sp.symbols("phi dp0 dp1 dp2", real=True)
    K_d2 = sp.Matrix(
        [
            [sp.sqrt(2) * l2 * sp.cos(ph_s), sp.sqrt(2 * l1 * l2) * sp.sin(ph_s), 0],
            [sp.sqrt(2 * l1 * l2) * sp.sin(ph_s), -sp.sqrt(2) * l1 * sp.cos(ph_s), 0],
            [0, 0, 0],
        ]
    )
    d2_gauss_ok = sp.simplify(K_d2.adjugate() - (M_d2 - kap_d2 * sp.eye(3))) == sp.zeros(3, 3)
    dp_syms = [dp0, dp1, dp2]
    cod_d2 = lie_codazzi_posdep(K_d2, lambda a, expr: sp.diff(expr, ph_s) * dp_syms[a], gam_d2)
    sol_d2 = sp.solve(list(cod_d2.values()), [dp0, dp1, dp2])
    dp0_s = sp.simplify(sol_d2[dp0])
    dp1_s = sp.simplify(sol_d2[dp1])
    dp2_s = sp.simplify(sol_d2[dp2])
    check(
        "P2d [symbolic]: Thm 30 Subcase D2 (lam_3=lam_1+lam_2) forces l1 K00 + l2 K11 = 0, e_1(phi)=e_2(phi)=0, |e_3(phi)|=sqrt(l1 l2) > 0",
        d2_gauss_ok
        and sp.simplify(cod_d2_alg / (l1 * K00 + l2 * K11)).is_number
        and dp0_s == 0
        and dp1_s == 0
        and sp.simplify(dp2_s**2 - l1 * l2) == 0,
        f"alg_cond={cod_d2_alg}, dp=({dp0_s}, {dp1_s}, {dp2_s})",
    )


# ============================================================================
# P3: Theorem 31 -- Thurston geometries (Sol, Nil, SL2_tilde + anisotropic SL2_tilde)
# ============================================================================
def run_p3():
    # (a) Sol in H^4(-1): ds^2 = e^{2z} dx^2 + e^{-2z} dy^2 + dz^2, K_c = diag(c e^{-z}, (2/c) e^z, 0) in ortho frame
    x, y, z, c_s, s_tr = sp.symbols("x y z c s_tr", real=True)
    # Coordinate metric g = diag(e^{2z}, e^{-2z}, 1) => K_c in coordinate basis is diag(c e^z, (2/c) e^{-z}, 0)
    coords = [x, y, z]
    g_sol = sp.diag(sp.exp(2 * z), sp.exp(-2 * z), 1)
    ginv_sol = sp.diag(sp.exp(-2 * z), sp.exp(2 * z), 1)
    Gam_sol = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                Gam_sol[l][i][j] = sp.simplify(
                    sp.Rational(1, 2)
                    * ginv_sol[l, l]
                    * (sp.diff(g_sol[l, j], coords[i]) + sp.diff(g_sol[l, i], coords[j]) - sp.diff(g_sol[i, j], coords[l]))
                )
    K_sol_ortho = sp.diag(c_s * sp.exp(-z), (2 / c_s) * sp.exp(z), 0)
    K_sol_dn = g_sol * K_sol_ortho  # K_{ab} = g_{ac} K^c_b
    sol_gauss_ok = sp.simplify(K_sol_ortho.adjugate() - sp.diag(0, 0, 2)) == sp.zeros(3, 3)

    sol_cod_ok = True
    for a in range(3):
        for b in range(a + 1, 3):
            for c_i in range(3):
                val = sp.diff(K_sol_dn[b, c_i], coords[a]) - sp.diff(K_sol_dn[a, c_i], coords[b])
                for m in range(3):
                    val -= Gam_sol[m][a][c_i] * K_sol_dn[b, m] - Gam_sol[m][b][c_i] * K_sol_dn[a, m]
                if sp.simplify(val) != 0:
                    sol_cod_ok = False
    # Check sliding self-congruence T_s(x, y, z) = (e^{-s} x, e^s y, z + s):
    # Pullback of K_1 = diag(e^z dx^2, 2 e^{-z} dy^2, 0):
    # dx -> e^{-s} dx, dy -> e^s dy, z -> z + s => e^{z+s} e^{-2s} dx^2 = e^{-s} e^z dx^2, 2 e^{-z-s} e^{2s} dy^2 = 2 e^s e^{-z} dy^2
    # Matches K_{c = e^{-s}} identically!
    pull_ok = (
        sp.simplify(sp.exp(z + s_tr) * sp.exp(-2 * s_tr) - K_sol_dn[0, 0].subs(c_s, sp.exp(-s_tr))) == 0
        and sp.simplify(2 * sp.exp(-(z + s_tr)) * sp.exp(2 * s_tr) - K_sol_dn[1, 1].subs(c_s, sp.exp(-s_tr))) == 0
    )
    check(
        "P3a [symbolic]: Thm 31 Sol -> H^4(-1): K_c satisfies full Gauss & Codazzi in (x,y,z) and T_s^* K_1 = K_{e^{-s}}",
        sol_gauss_ok and sol_cod_ok and pull_ok,
        f"gauss={sol_gauss_ok}, codazzi={sol_cod_ok}, sliding={pull_ok}",
    )

    # Control: Sol at kappa = -2 (nondegenerate M_{-2} = diag(1, 1, 3) -> K_tilde = diag(sqrt 3, sqrt 3, 1/sqrt 3))
    # fails Codazzi!
    K_sol_k2_dn = g_sol * sp.diag(sp.sqrt(3), sp.sqrt(3), 1 / sp.sqrt(3))
    cod_k2_020 = sp.simplify(
        sp.diff(K_sol_k2_dn[2, 0], x)
        - sp.diff(K_sol_k2_dn[0, 0], z)
        - sum(Gam_sol[m][0][0] * K_sol_k2_dn[2, m] - Gam_sol[m][2][0] * K_sol_k2_dn[0, m] for m in range(3))
    )
    check(
        "C1c [control]: Sol shifted to kappa = -2 (nondegenerate) fails Codazzi",
        cod_k2_020 != 0,
        f"(Cod K)_{{xzx}} = {cod_k2_020} != 0",
    )

    # (b) Nil: lam = (1, 0, 0) -> M = diag(-3/4, 1/4, 1/4), unique rank-1 shift kappa = 1/4 (ker K = span{e_0})
    _, gam_nil, M_nil, _ = milnor_system([sp.Integer(1), sp.Integer(0), sp.Integer(0)])
    assert M_nil == sp.diag(-sp.Rational(3, 4), sp.Rational(1, 4), sp.Rational(1, 4))
    ph_s, dp0, dp1, dp2 = sp.symbols("phi dp0 dp1 dp2", real=True)
    # On ker K = span{e_0}, K_perp in (e_1, e_2) has det = -1, tr = 0 -> [[cos phi, sin phi], [sin phi, -cos phi]]
    K_nil = sp.Matrix([[0, 0, 0], [0, sp.cos(ph_s), sp.sin(ph_s)], [0, sp.sin(ph_s), -sp.cos(ph_s)]])
    assert sp.simplify(K_nil.adjugate() - (M_nil - sp.Rational(1, 4) * sp.eye(3))) == sp.zeros(3, 3)
    dp_syms = [dp0, dp1, dp2]
    cod_nil = lie_codazzi_posdep(K_nil, lambda a, expr: sp.diff(expr, ph_s) * dp_syms[a], gam_nil)
    sol_nil = sp.solve(list(cod_nil.values()), [dp0, dp1, dp2])
    check(
        "P3b [symbolic]: Thm 31 Nil rank-1 shift (kappa=1/4) Codazzi forces e_2(phi)=e_3(phi)=0 and |e_1(phi)|=1/2 (contradicts [e_2,e_3]=e_1)",
        sol_nil[dp1] == 0 and sol_nil[dp2] == 0 and sp.simplify(sol_nil[dp0] ** 2 - sp.Rational(1, 4)) == 0,
        f"dp=({sol_nil[dp0]}, {sol_nil[dp1]}, {sol_nil[dp2]})",
    )

    # (c) SL2_tilde O(2)-symmetric: lam = (a, a, -b), a, b > 0, unique rank-1 shift kappa = b^2/4
    a_sl, b_sl = sp.symbols("a_sl b_sl", positive=True)
    _, gam_sl, M_sl, _ = milnor_system([a_sl, a_sl, -b_sl])
    kap_sl = b_sl**2 / 4
    M_sl_shift = sp.simplify(M_sl - kap_sl * sp.eye(3))
    assert sp.simplify(M_sl_shift - sp.diag(0, 0, -b_sl * (a_sl + b_sl))) == sp.zeros(3, 3)
    k_sl = sp.sqrt(b_sl * (a_sl + b_sl))
    K_sl = sp.Matrix(
        [[k_sl * sp.cos(ph_s), k_sl * sp.sin(ph_s), 0], [k_sl * sp.sin(ph_s), -k_sl * sp.cos(ph_s), 0], [0, 0, 0]]
    )
    assert sp.simplify(K_sl.adjugate() - M_sl_shift) == sp.zeros(3, 3)
    cod_sl = lie_codazzi_posdep(K_sl, lambda a, expr: sp.diff(expr, ph_s) * dp_syms[a], gam_sl)
    sol_sl = sp.solve(list(cod_sl.values()), [dp0, dp1, dp2])
    dp2_sl = sp.simplify(sol_sl[dp2])
    check(
        "P3c [symbolic]: Thm 31 SL2_tilde O(2)-symmetric rank-1 (kappa=b^2/4) forces e_1(phi)=e_2(phi)=0, |e_3(phi)|=(4a+b)/2 > 0",
        sol_sl[dp0] == 0 and sol_sl[dp1] == 0 and sp.simplify(dp2_sl**2 - ((4 * a_sl + b_sl) / 2) ** 2) == 0,
        f"dp=({sol_sl[dp0]}, {sol_sl[dp1]}, {dp2_sl})",
    )

    # (d) BONUS AUDIT UPGRADE: Anisotropic SL2_tilde (lam = (l1, l2, -l3) with l1, l2, l3 > 0, l1 != l2)!
    # Pairwise differences m_i - m_j for lam = (l1, l2, -l3):
    #   m0 - m1 = -(l1 - l2)(l1 + l2 + l3) => 0 iff l1 = l2 (O(2)-symmetric, covered in P3c).
    #   m0 - m2 = (l1 + l3)(l2 - l1 + l3)  => 0 iff l1 = l2 + l3 (anisotropic rank-1 shift!).
    #   (m1 - m2 = 0 iff l2 = l1 + l3, identical by swapping e_0 <-> e_1.)
    # At l1 = l2 + l3: M = diag(-l1 l3, +l1 l3, -l1 l3), so the unique rank-1 shift is kappa = -l1 l3 = -l3(l2 + l3) < 0,
    # giving M_kappa = diag(0, 2 l1 l3, 0) with ker K = span{e_1}!
    l2_s, l3_s = sp.symbols("l2_s l3_s", positive=True)
    l1_s = l2_s + l3_s
    lam_an = [l1_s, l2_s, -l3_s]
    _, gam_an, M_an, _ = milnor_system(lam_an)
    kap_an = -l1_s * l3_s
    M_an_shift = sp.simplify(M_an - kap_an * sp.eye(3))
    # Algebraic Codazzi condition on general K_{00}, K_{02}, K_{22}:
    K00, K02, K22 = sp.symbols("K00 K02 K22", real=True)
    K_an_gen = sp.Matrix([[K00, 0, K02], [0, 0, 0], [K02, 0, K22]])
    cod_an_alg = sp.simplify(lie_codazzi_posdep(K_an_gen, lambda a, e: sp.Integer(0), gam_an)[(0, 2, 1)])
    # cod_an_alg = -l1 K00 + l3 K22 = 0 together with K00 K22 - K02^2 = +2 l1 l3 forces the unique
    # hyperbolic parametrization (up to overall sign +/- K):
    #   K00 = sqrt(2) l3 cosh(psi), K22 = sqrt(2) l1 cosh(psi), K02 = +/- sqrt(2 l1 l3) sinh(psi).
    psi_s = sp.Symbol("psi", real=True)
    K_an = sp.Matrix(
        [
            [sp.sqrt(2) * l3_s * sp.cosh(psi_s), 0, sp.sqrt(2 * l1_s * l3_s) * sp.sinh(psi_s)],
            [0, 0, 0],
            [sp.sqrt(2 * l1_s * l3_s) * sp.sinh(psi_s), 0, sp.sqrt(2) * l1_s * sp.cosh(psi_s)],
        ]
    )
    an_gauss_ok = sp.simplify(K_an.adjugate() - M_an_shift) == sp.zeros(3, 3)
    cod_an = lie_codazzi_posdep(K_an, lambda a, expr: sp.diff(expr, psi_s) * dp_syms[a], gam_an)
    sol_an = sp.solve(list(cod_an.values()), [dp0, dp1, dp2])
    dp0_an = sp.simplify(sol_an[dp0])
    dp1_an = sp.simplify(sol_an[dp1])
    dp2_an = sp.simplify(sol_an[dp2])
    # Lie bracket [e_2, e_0] = lam_1 e_1 = l2 e_1 applied to psi:
    # LHS = e_2(e_0(psi)) - e_0(e_2(psi)) = 0, RHS = l2 * e_1(psi) = +/- l2 sqrt(l3(l2+l3)) != 0 -> CONTRADICTION!
    an_obstructed = (
        sp.simplify(M_an_shift - sp.diag(0, 2 * l1_s * l3_s, 0)) == sp.zeros(3, 3)
        and an_gauss_ok
        and dp0_an == 0
        and dp2_an == 0
        and sp.simplify(dp1_an**2 - l1_s * l3_s) == 0
    )
    check(
        "P3d [symbolic]: BONUS anisotropic SL2_tilde rank-1 (l1=l2+l3, kappa=-l1 l3) ALSO obstructed: e_0(psi)=e_2(psi)=0, |e_1(psi)|=sqrt(l1 l3)>0",
        an_obstructed,
        f"M_shift={list(M_an_shift.diagonal())}, alg_cond={cod_an_alg}, dp=({dp0_an}, {dp1_an}, {dp2_an})",
    )


if __name__ == "__main__":
    print("=== test_3038: Extension D Part 2 (Space Forms, Bianchi IX, Thurston Atlas) ===")
    run_p1()
    run_p2()
    run_p3()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
