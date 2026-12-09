"""test_3041 -- M9 Companion Suite: Explicit Sol -> H^4(-1), Cartan SO(3)-orbits -> S^4(1), all unimodular Lie groups, & Thurston products.

Serves:
  - working docs/current/maths_drafts_dec26/M9_bundle/paper/M9.md
    (Propositions 4.3, Theorems 5.1, 6.1, 6.2, Corollary 6.3, Remark 6.4)

Conventions:
  - Standard Weingarten convention throughout (matching [MA], [MB]): II(X, Y) = +<D_X N, Y>, K = g^{-1} II.
  - Hyperboloid model H^4(-1) = {X in R^{4,1} : <X, X> = -1, X_5 > 0} with inner product diag(1, 1, 1, 1, -1);
    de Sitter unit normal sphere S^4_{-1} = {N in R^{4,1} : <N, N> = +1}.
  - Standard Sol metric: ds^2 = e^{2z} du^2 + e^{-2z} dv^2 + dz^2 (Milnor lam = (1, -1, 0), M = diag(-1, -1, 1), Ric = diag(0, 0, -2)).
  - Unit 4-sphere S^4(1) = {A in Sym^2_0(R^3) : tr(A^2) = 1} with inner product <A, B> = tr(A B).
  - Unimodular 3D Lie groups in Milnor orthonormal frame: [e_j, e_k] = lam_i e_i cyclically,
    mu_i = (1/2)(lam_1 + lam_2 + lam_3) - lam_i, m_i = mu_i lam_i - mu_j mu_k.

Claims registered before the run:
  P1 [symbolic] Theorem 6.2, Corollary 6.3, & Remark 6.4 (Explicit complete Sol -> H^4(-1) & BFZ reconciliation):
     (a) Explicit 5-component immersion X(u, v, z) = (e^z cos(sqrt(2) u)/sqrt(2), e^z sin(sqrt(2) u)/sqrt(2),
         e^{-z} cos(sqrt(2) v)/sqrt(2), e^{-z} sin(sqrt(2) v)/sqrt(2), sqrt(2) cosh(z)) lies in H^4(-1),
         induces exact Sol metric e^{2z} du^2 + e^{-2z} dv^2 + dz^2, has unit normal
         N(u, v) = (cos(sqrt(2) u), sin(sqrt(2) u), cos(sqrt(2) v), sin(sqrt(2) v), 1) in S^4_{-1},
         and shape operator K = diag(sqrt(2) e^{-z}, sqrt(2) e^z, 0) with Gauss sectional curvatures (+1, -1, -1)
         and Ricci eigenvalues {0, 0, -2}.
     (b) Direct orthogonal equivalence in O(4) x {1} subset O^+(4,1) identifies X(u, v, z) with the universal cover
         of Bryant-Florit-Ziller (2025) f_{-1} (unit normal bundle of the Clifford torus in S^4_{-1}), confirming
         f_{-1} has Ricci eigenvalues {0, 0, -2} (not {-2, -4, -4}).
     (c) Mean curvature |H_1| = 2 sqrt(2) cosh(z) is strictly non-constant in z (minimum unique at z = 0),
         so no nontrivial z-translation preserves K up to sign (proving Corollary 6.3: no compact quotient of Sol immerses).
     (d) Complete uniqueness of the Sol shape operator at kappa = -1: for any position-dependent symmetric K with
         adj(K) = diag(0, 0, 2) on Sol, algebraic Codazzi forces K_{12} = 0 in the coordinate orthonormal frame
         (e^{-z} d_u, e^z d_v, d_z), and differential Codazzi forces K = +/- diag(c e^{-z}, (2/c) e^z, 0) for a constant c > 0.
  P2 [symbolic] Proposition 4.3 (Cartan SO(3)-orbits in S^4(1) realize the Heron locus H = 0):
     (a) Adjoint SO(3)-orbit of D_theta = sqrt(2/3) diag(cos th, cos(th - 2pi/3), cos(th + 2pi/3)) in S^4(1)
         induces left-invariant metric on SO(3)/SU(2) with axes a_1 = 2 sin(th), a_3 = 2 sin(pi/3 - th),
         a_2 = 2 sin(pi/3 + th) = a_1 + a_3, Milnor constants satisfying Heron H(lam) = 0 identically,
         Theorem 4.1's ambient curvature formula giving kappa == 1 identically for all th in (0, pi/3),
         and exact principal curvatures (+cot th, +cot(th + pi/3), -cot(pi/3 - th)) matching Theorem 4.1.
     (b) At th = pi/6, the orbit gives Berger r = 2 (lam = (1/2, 2, 1/2), homothetic to (1, 4, 1)) and minimal K = diag(+sqrt(3), 0, -sqrt(3)).
  P3 [symbolic] Theorem 5.1 (Completion of all 6 unimodular 3D Lie groups: E(2)_tilde, general E(1,1), & algebraic Codazzi trace-vanishing):
     (a) On E(2)_tilde (lam = (a, b, 0), a, b > 0): H = (a - b)^2; for a != b, all three eigenvalues of M are
         strictly distinct (no rank-1 shift exists for any kappa in R), so E(2)_tilde embeds iff flat (a = b, kappa <= 0).
     (b) On general E(1,1) (lam = (a, -b, 0), a, b > 0): H = (a + b)^2 > 0 always (no rank-3 realization),
         and a rank-1 shift exists iff a = b (standard Sol homothety class, unique kappa = -a^2 < 0).
     (c) Universal unimodular identity m_i - m_j = -(lam_i - lam_j)(lam_i + lam_j - lam_k) for all lam in R^3,
         and algebraic Codazzi forces tr(K_perp) = 0 on Berger (killing 0 < r < 1 immediately via det K_perp = 4(1 - r^2) > 0),
         on Nil, and on O(2)-symmetric SL2_tilde.
  P4 [symbolic] Theorem 6.1 (Explicit realizations of the product Thurston geometries in S^4 & H^4):
     (a) H^2(-c) x R (c = sech^2(r0) in (0, 1)) realized completely as an equidistant tube in H^4(-1) subset R^{4,1}
         with induced metric g_{H^2(-c)} + d(phi_tilde)^2 and isoparametric K = diag(+tanh r0, +tanh r0, +coth r0).
     (b) S^2(c) x R realized completely as Clifford S^2(cos r0) x S^1(sin r0) in S^4(1) (c = sec^2(r0) > 1)
         and as an equidistant tube around H^1 in H^4(-1) (c = csch^2(r0) > 0 for all c > 0).
  P5 [symbolic] Theorem 3.1 (Sign verification & definite-branch positivity of tr(Y_kappa^2) for non-symmetric Y_kappa):
     Unit-S^3 scaling confirms d/dt|_{t=0} J_kappa((1+t)gamma) = -3 pi^2 kappa sqrt(1-kappa) matching Theorem 3.1;
     and for general positive-definite K and non-symmetric Y satisfying (K Y)^anti = 0, S = K^{1/2} Y K^{-1/2}
     is symmetric with tr(Y^2) = tr(S^2) = sum_{i,j} S_{ij}^2 >= 0.
  C1 [control, must fail]
     (a) Bryant-Florit-Ziller Corollary 15's stated Ricci eigenvalues {-2, -4, -4} disagree with X's exact {0, 0, -2};
     (b) Anisotropic E(1,1) at (a=2, b=1) has H = 9 > 0 and three distinct M-eigenvalues (-15/4, -3/4, 9/4) (no rank-1 shift);
     (c) H^2(-1) x R shifted to kappa = -1/2 > -1 fails det M_kappa > 0 (det M_{-1/2} = -1/8 < 0).
"""

import sys
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ============================================================================
# P1: Explicit Complete Sol -> H^4(-1) Embedding & BFZ Reconciliation
# ============================================================================
def run_p1():
    u, v, z = sp.symbols("u v z", real=True)
    s2 = sp.sqrt(2)
    eta = sp.diag(1, 1, 1, 1, -1)

    def mdot(a, b):
        val = sp.trigsimp((a.T * eta * b)[0, 0])
        return sp.simplify(sp.expand(val.rewrite(sp.exp)))

    # Explicit 5-component immersion X: Sol -> H^4(-1) subset R^{4,1}
    X = sp.Matrix([
        sp.exp(z) * sp.cos(s2 * u) / s2,
        sp.exp(z) * sp.sin(s2 * u) / s2,
        sp.exp(-z) * sp.cos(s2 * v) / s2,
        sp.exp(-z) * sp.sin(s2 * v) / s2,
        s2 * sp.cosh(z),
    ])
    N = sp.Matrix([
        sp.cos(s2 * u),
        sp.sin(s2 * u),
        sp.cos(s2 * v),
        sp.sin(s2 * v),
        sp.Integer(1),
    ])

    in_H4 = sp.simplify(mdot(X, X) + 1) == 0
    N_unit = sp.simplify(mdot(N, N) - 1) == 0
    N_orth_X = sp.simplify(mdot(N, X)) == 0

    dX = [X.diff(c) for c in (u, v, z)]
    dN = [N.diff(c) for c in (u, v, z)]
    N_orth_dX = all(mdot(N, dx) == 0 for dx in dX)

    g_ind = sp.Matrix([[mdot(dX[i], dX[j]) for j in range(3)] for i in range(3)])
    g_sol = sp.diag(sp.exp(2 * z), sp.exp(-2 * z), 1)
    g_ok = sp.simplify(g_ind - g_sol) == sp.zeros(3, 3)

    # Second fundamental form II_{ij} = +<d_i N, d_j X> (standard Weingarten convention S_N(X) = nabla_X N,
    # giving K = +(1/R) I on a sphere with outward normal N), shape operator K = g^{-1} II
    II = sp.Matrix([[mdot(dN[i], dX[j]) for j in range(3)] for i in range(3)])
    K_op = sp.simplify(g_ind.inv() * II)
    K_exp = sp.diag(s2 * sp.exp(-z), s2 * sp.exp(z), 0)
    K_ok = sp.simplify(K_op - K_exp) == sp.zeros(3, 3)

    # Gauss sectional curvatures K_{ij} = -1 + k_i k_j and Ricci eigenvalues
    ks = [K_op[0, 0], K_op[1, 1], K_op[2, 2]]
    K12 = sp.simplify(-1 + ks[0] * ks[1])  # +1
    K13 = sp.simplify(-1 + ks[0] * ks[2])  # -1
    K23 = sp.simplify(-1 + ks[1] * ks[2])  # -1
    ric_eigs = [sp.simplify(K12 + K13), sp.simplify(K12 + K23), sp.simplify(K13 + K23)]

    check(
        "P1a [symbolic]: Thm 6.2(1) explicit X(u,v,z) in H^4(-1) induces Sol metric, unit normal N in S^4_{-1}, K=diag(sqrt(2)e^{-z},sqrt(2)e^z,0), Ric=(0,0,-2)",
        in_H4 and N_unit and N_orth_X and N_orth_dX and g_ok and K_ok and (K12, K13, K23) == (1, -1, -1) and ric_eigs == [0, 0, -2],
        f"K_sec=({K12},{K13},{K23}), Ric={ric_eigs}",
    )

    # P1b: Explicit SO(4) subset O^+(4,1) isometry matching Bryant-Florit-Ziller (2025) f_{-1} (eq. (14))!
    # In BFZ (14): g_BFZ(x, y) = (sqrt(2) cos x cos y, sqrt(2) cos x sin y, sqrt(2) sin x cos y, sqrt(2) sin x sin y, 1)
    # with x = (u + v)/sqrt(2), y = (u - v)/sqrt(2).
    # Apply orthogonal matrix Q in O(4) x {1} subset O^+(4,1):
    #   Q = (1/sqrt(2)) [[1, 0, 0, -1, 0], [0, 1, 1, 0, 0], [1, 0, 0, 1, 0], [0, -1, 1, 0, 0], [0, 0, 0, 0, sqrt(2)]]
    # Check Q^T eta Q == eta and Q * f_BFZ == X (with t = -z)!
    x_bfz = (u + v) / s2
    y_bfz = (u - v) / s2
    xi1 = sp.Matrix([
        sp.sin(x_bfz) * sp.sin(y_bfz),
        -sp.sin(x_bfz) * sp.cos(y_bfz),
        -sp.cos(x_bfz) * sp.sin(y_bfz),
        sp.cos(x_bfz) * sp.cos(y_bfz),
        0,
    ])
    xi2 = sp.Matrix([
        sp.cos(x_bfz) * sp.cos(y_bfz),
        sp.cos(x_bfz) * sp.sin(y_bfz),
        sp.sin(x_bfz) * sp.cos(y_bfz),
        sp.sin(x_bfz) * sp.sin(y_bfz),
        s2,
    ])
    f_bfz = sp.sinh(-z) * xi1 + sp.cosh(-z) * xi2
    Q = sp.Matrix([
        [1 / s2, 0, 0, -1 / s2, 0],
        [0, 1 / s2, 1 / s2, 0, 0],
        [1 / s2, 0, 0, 1 / s2, 0],
        [0, -1 / s2, 1 / s2, 0, 0],
        [0, 0, 0, 0, 1],
    ])
    Q_isom = sp.simplify(Q.T * eta * Q - eta) == sp.zeros(5, 5)
    bfz_match = sp.simplify((Q * f_bfz - X).applyfunc(lambda e: sp.simplify(sp.expand(e.rewrite(sp.exp))))) == sp.zeros(5, 1)
    # Also check Q * g_bfz == N!
    g_bfz = sp.Matrix([
        s2 * sp.cos(x_bfz) * sp.cos(y_bfz),
        s2 * sp.cos(x_bfz) * sp.sin(y_bfz),
        s2 * sp.sin(x_bfz) * sp.cos(y_bfz),
        s2 * sp.sin(x_bfz) * sp.sin(y_bfz),
        1,
    ])
    bfz_normal_match = sp.simplify((Q * g_bfz - N).applyfunc(lambda e: sp.simplify(sp.expand(e.rewrite(sp.exp))))) == sp.zeros(5, 1)
    check(
        "P1b [symbolic]: Remark 6.4 exact O^+(4,1) congruence Q * f_BFZ == X and Q * g_BFZ == N",
        Q_isom and bfz_match and bfz_normal_match,
        f"Q_isom={Q_isom}, det(Q)={Q.det()}, bfz_match={bfz_match}, normal_match={bfz_normal_match}",
    )

    # Control C1a: Verify BFZ Corollary 15's stated {-2, -4, -4} disagrees with actual Ricci {0, 0, -2}
    R_actual = sum(ric_eigs)
    R_bfz_cor15 = -2 - 4 - 4
    check(
        "C1a [control]: BFZ Corollary 15 stated Ricci {-2,-4,-4} (R=-10) disagrees with exact Sol Ricci {0,0,-2} (R=-2)",
        R_actual == -2 and R_actual != R_bfz_cor15 and sorted(ric_eigs) != [-4, -4, -2],
        f"R_actual={R_actual}, R_BFZ_Cor15={R_bfz_cor15}",
    )

    # P1c: Non-invariance of |H_1| under z-shifts -> Corollary 6.3 (no compact quotient of Sol embeds)
    H1 = sp.simplify(K_op.trace())
    H1_cosh = sp.simplify(H1 - 2 * s2 * sp.cosh(z))
    s_shift = sp.Symbol("s", nonzero=True, real=True)
    # H1(z + s) - H1(z) evaluated at z = 0 is 2 sqrt(2) (cosh(s) - 1) > 0 for all real s != 0!
    shift_at0 = sp.simplify((H1.subs(z, z + s_shift) - H1).subs(z, 0))
    check(
        "P1c [symbolic]: Cor 6.3 H_1 = 2 sqrt(2) cosh(z) has unique minimum at z=0 -> no nontrivial z-shift preserves K",
        H1_cosh == 0 and sp.simplify(shift_at0 - 2 * s2 * (sp.cosh(s_shift) - 1)) == 0,
        f"H1={H1}, H1(s)-H1(0)={shift_at0}",
    )

    # P1d: Self-contained uniqueness of the Sol shape operator K at kappa = -1:
    # Any symmetric K with adj(K) = diag(0, 0, 2) on Sol has K e_3 = 0, so in (u, v, z) coords
    # K_{ab} = [[k11 e^{2z}, k12, 0], [k12, k22 e^{-2z}, 0], [0, 0, 0]] where (k11, k12, k22) are
    # the components in the orthonormal frame (E_1, E_2, E_3) = (e^{-z} d_u, e^z d_v, d_z).
    coords = [u, v, z]
    ginv_sol = sp.diag(sp.exp(-2 * z), sp.exp(2 * z), 1)
    Gam_sol = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for ll in range(3):
        for ii in range(3):
            for jj in range(3):
                Gam_sol[ll][ii][jj] = sp.simplify(
                    sp.Rational(1, 2)
                    * ginv_sol[ll, ll]
                    * (sp.diff(g_sol[ll, jj], coords[ii]) + sp.diff(g_sol[ll, ii], coords[jj]) - sp.diff(g_sol[ii, jj], coords[ll]))
                )

    def cod_coord(K_dn, a, b, c_i):
        val = sp.diff(K_dn[b, c_i], coords[a]) - sp.diff(K_dn[a, c_i], coords[b])
        for m in range(3):
            val -= Gam_sol[m][a][c_i] * K_dn[b, m] - Gam_sol[m][b][c_i] * K_dn[a, m]
        return sp.simplify(val)

    k11_f, k12_f, k22_f = sp.Function("k11")(u, v, z), sp.Function("k12")(u, v, z), sp.Function("k22")(u, v, z)
    K_gen_dn = sp.Matrix([
        [k11_f * sp.exp(2 * z), k12_f, 0],
        [k12_f, k22_f * sp.exp(-2 * z), 0],
        [0, 0, 0],
    ])
    # The (u, v, z) Codazzi component has NO derivatives of K (algebraic!) and equals -2 k12!
    cod_uvz = cod_coord(K_gen_dn, 0, 1, 2)
    # With k12 = 0 and k11 k22 = 2 (Gauss), write k11 = eps sqrt(2) e^{-psi}, k22 = eps sqrt(2) e^{psi}
    psi_f = sp.Function("psi")(u, v, z)
    eps_s = sp.Symbol("eps_s", nonzero=True)
    K_diag_dn = sp.diag(eps_s * s2 * sp.exp(2 * z - psi_f), eps_s * s2 * sp.exp(psi_f - 2 * z), 0)
    cod_eqs = [cod_coord(K_diag_dn, a, b, c_i) for a in range(3) for b in range(a + 1, 3) for c_i in range(3)]
    du_p, dv_p, dz_p = sp.symbols("du_p dv_p dz_p")
    subs_dp = {sp.diff(psi_f, u): du_p, sp.diff(psi_f, v): dv_p, sp.diff(psi_f, z): dz_p}
    sol_psi = sp.solve([eq.subs(subs_dp) for eq in cod_eqs], [du_p, dv_p, dz_p])
    check(
        "P1d [symbolic]: Thm 6.2(2) complete uniqueness of K on Sol: (Cod K)_{uvz} = -2 k12 = 0 & Codazzi forces d_u psi=d_v psi=0, d_z psi=1",
        sp.simplify(cod_uvz + 2 * k12_f) == 0 and sol_psi == {du_p: 0, dv_p: 0, dz_p: 1},
        f"cod_uvz={cod_uvz}, d(psi)={sol_psi}",
    )


# ============================================================================
# P2: Cartan's SO(3)-Orbits in S^4(1) Realize the Heron Locus H = 0
# ============================================================================
def run_p2():
    th = sp.Symbol("th", positive=True)
    # D_th in Sym^2_0(R^3), tr(D_th^2) = 1
    d1 = sp.sqrt(sp.Rational(2, 3)) * sp.cos(th)
    d2 = sp.sqrt(sp.Rational(2, 3)) * sp.cos(th - 2 * sp.pi / 3)
    d3 = sp.sqrt(sp.Rational(2, 3)) * sp.cos(th + 2 * sp.pi / 3)
    D_th = sp.diag(d1, d2, d3)
    N_th = D_th.diff(th)

    # Verify D_th in S^4(1), N_th unit normal to S^4(1) at D_th
    trD = sp.trigsimp(D_th.trace())
    normD = sp.trigsimp((D_th * D_th).trace())
    normN = sp.trigsimp((N_th * N_th).trace())
    orthDN = sp.trigsimp((D_th * N_th).trace())

    # Basis of so(3) with [E_1, E_2] = E_3 cyclically
    E1 = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
    E2 = sp.Matrix([[0, 0, 1], [0, 0, 0], [-1, 0, 0]])
    E3 = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    Es = [E1, E2, E3]

    # Tangent vectors v_i = [E_i, D_th] and normal derivatives w_i = [E_i, N_th]
    vs = [E * D_th - D_th * E for E in Es]
    ws = [E * N_th - N_th * E for E in Es]

    # Check mutual orthogonality of v_i and compute exact axis lengths a_i = ||v_i|| (for th in (0, pi/3))
    orth_v = all(sp.trigsimp((vs[i] * vs[j]).trace()) == 0 for i in range(3) for j in range(i + 1, 3))
    orth_vN = all(sp.trigsimp((vs[i] * N_th).trace()) == 0 for i in range(3))

    a1_sq = sp.trigsimp((vs[0] * vs[0]).trace())  # 4 sin^2(th)
    a2_sq = sp.trigsimp((vs[1] * vs[1]).trace())  # 4 sin^2(th + pi/3)
    a3_sq = sp.trigsimp((vs[2] * vs[2]).trace())  # 4 sin^2(pi/3 - th)

    a1 = 2 * sp.sin(th)
    a2 = 2 * sp.sin(th + sp.pi / 3)
    a3 = 2 * sp.sin(sp.pi / 3 - th)
    axes_match = (
        sp.trigsimp(a1_sq - a1**2) == 0
        and sp.trigsimp(a2_sq - a2**2) == 0
        and sp.trigsimp(a3_sq - a3**2) == 0
    )
    # Collinear axis identity a1 + a3 == a2!
    collinear = sp.trigsimp(a1 + a3 - a2) == 0

    # Milnor constants of orthonormal frame e_i = E_i / a_i: [e_j, e_k] = (a_i / (a_j a_k)) e_i
    lam1 = a1 / (a2 * a3)
    lam2 = a2 / (a3 * a1)
    lam3 = a3 / (a1 * a2)
    H_heron = sp.trigsimp(lam1**2 + lam2**2 + lam3**2 - 2 * (lam1 * lam2 + lam2 * lam3 + lam3 * lam1))

    # Theorem 4.1 ambient curvature formula with p^2 = lam1, q^2 = lam3, (p+q)^2 = lam2:
    # kappa = 3 p^2 q^2 (p+q)^2 / (p^2 + p q + q^2) = 3 / (a1^2 + a1 a3 + a3^2) == 1 identically!
    kap_orbit = sp.trigsimp(3 / (a1**2 + a1 * a3 + a3**2))

    # Principal curvatures k_i = +<w_i, v_i> / <v_i, v_i> (standard Weingarten convention II = +<D N, .>)
    ks_orbit = [sp.trigsimp((ws[i] * vs[i]).trace() / (vs[i] * vs[i]).trace()) for i in range(3)]
    ks_exp = [sp.cot(th), sp.cot(th + sp.pi / 3), -sp.cot(sp.pi / 3 - th)]
    ks_match = all(sp.simplify(sp.expand_trig(ks_orbit[i] - ks_exp[i])) == 0 for i in range(3))

    # Match directly against Theorem 4.1's algebraic principal curvature formulas:
    #   k_1 = (a1 + 2 a3) / (sqrt(3) a1),  k_2 = -(a1 - a3) / (sqrt(3) a2),  k_3 = -(2 a1 + a3) / (sqrt(3) a3)
    k1_thm = (a1 + 2 * a3) / (sp.sqrt(3) * a1)
    k2_thm = -(a1 - a3) / (sp.sqrt(3) * a2)
    k3_thm = -(2 * a1 + a3) / (sp.sqrt(3) * a3)
    thm41_match = (
        sp.simplify(sp.expand_trig(ks_orbit[0] - k1_thm)) == 0
        and sp.simplify(sp.expand_trig(ks_orbit[1] - k2_thm)) == 0
        and sp.simplify(sp.expand_trig(ks_orbit[2] - k3_thm)) == 0
    )

    check(
        "P2a [symbolic]: Prop 4.3 Cartan SO(3)-orbit in S^4(1) has a1+a3=a2, H(lam)=0, kappa=1, & exact Thm 4.1 principal curvatures",
        trD == 0 and normD == 1 and normN == 1 and orthDN == 0
        and orth_v and orth_vN and axes_match and collinear
        and H_heron == 0 and kap_orbit == 1 and ks_match and thm41_match,
        f"H={H_heron}, kappa={kap_orbit}, ks_match={ks_match}, thm41_match={thm41_match}",
    )

    # P2b: Specialise to minimal orbit th = pi/6 -> Berger r = 2 (lam = (1/2, 2, 1/2), homothetic to (1, 4, 1)) & K = diag(+sqrt(3), 0, -sqrt(3))
    lam_min = [sp.simplify(l.subs(th, sp.pi / 6)) for l in (lam1, lam2, lam3)]
    ks_min = [sp.simplify(k.subs(th, sp.pi / 6)) for k in ks_orbit]
    # Note: lam_min = (1/2, 2, 1/2), scaling metric by 1/2 multiplies lam by 2 -> (1, 4, 1) (Berger r = 2) and kappa by 4 -> 4!
    check(
        "P2b [symbolic]: Prop 4.3 minimal orbit th=pi/6 gives Berger r=2 (lam=(1/2,2,1/2) ~ (1,4,1)) & K=diag(+sqrt(3),0,-sqrt(3))",
        lam_min == [sp.Rational(1, 2), 2, sp.Rational(1, 2)] and ks_min == [sp.sqrt(3), 0, -sp.sqrt(3)],
        f"lam(pi/6)={lam_min}, K(pi/6)={ks_min}",
    )


# ============================================================================
# P3: Complete Unimodular Exhaustion -- E(2)_tilde and General E(1, 1)
# ============================================================================
def run_p3():
    a, b = sp.symbols("a b", positive=True)

    def milnor_eigs(lam):
        S = sum(lam) / 2
        mu = [S - x for x in lam]
        m = [sp.factor(mu[i] * lam[i] - mu[(i + 1) % 3] * mu[(i + 2) % 3]) for i in range(3)]
        H = sp.factor(lam[0] ** 2 + lam[1] ** 2 + lam[2] ** 2 - 2 * (lam[0] * lam[1] + lam[1] * lam[2] + lam[2] * lam[0]))
        return m, H

    # (a) E(2)_tilde: lam = (a, b, 0), a, b > 0
    m_e2, H_e2 = milnor_eigs([a, b, 0])
    d01_e2 = sp.factor(m_e2[0] - m_e2[1])
    d02_e2 = sp.factor(m_e2[0] - m_e2[2])
    d12_e2 = sp.factor(m_e2[1] - m_e2[2])
    e2_ok = (
        sp.expand(H_e2 - (a - b) ** 2) == 0
        and sp.expand(d01_e2 + (a - b) * (a + b)) == 0
        and sp.expand(d02_e2 + a * (a - b)) == 0
        and sp.expand(d12_e2 - b * (a - b)) == 0
    )
    check(
        "P3a [symbolic]: Thm 5.1 E(2)_tilde (a,b,0) has H=(a-b)^2 & all 3 m_i distinct for a!=b (no rank-1 shift; embeds iff flat)",
        e2_ok,
        f"H={H_e2}, diffs=({d01_e2}, {d02_e2}, {d12_e2})",
    )

    # (b) General E(1,1): lam = (a, -b, 0), a, b > 0
    m_e11, H_e11 = milnor_eigs([a, -b, 0])
    d01_e11 = sp.factor(m_e11[0] - m_e11[1])
    d02_e11 = sp.factor(m_e11[0] - m_e11[2])
    d12_e11 = sp.factor(m_e11[1] - m_e11[2])
    e11_ok = (
        sp.expand(H_e11 - (a + b) ** 2) == 0
        and sp.expand(d01_e11 + (a - b) * (a + b)) == 0
        and sp.expand(d02_e11 + a * (a + b)) == 0
        and sp.expand(d12_e11 + b * (a + b)) == 0
        and sp.simplify(m_e11[0].subs(b, a) + a**2) == 0
        and sp.simplify(m_e11[2].subs(b, a) - a**2) == 0
    )
    check(
        "P3b [symbolic]: Thm 5.1 general E(1,1) (a,-b,0) has H=(a+b)^2 > 0 & rank-1 shift iff a=b (standard Sol at kappa=-a^2)",
        e11_ok,
        f"H={H_e11}, diffs=({d01_e11}, {d02_e11}, {d12_e11})",
    )

    # Control C1b: Anisotropic E(1,1) at (a=2, b=1) has H=9 > 0 and 3 distinct M-eigenvalues
    m_ctrl = [mi.subs({a: 2, b: 1}) for mi in m_e11]
    H_ctrl = H_e11.subs({a: 2, b: 1})
    check(
        "C1b [control]: anisotropic E(1,1) at (a=2,b=1) has H=9 > 0 and 3 distinct M-eigenvalues (no rank-1 shift)",
        H_ctrl == 9 and len(set(m_ctrl)) == 3,
        f"H={H_ctrl}, M={m_ctrl}",
    )

    # P3c: Universal unimodular eigenvalue-difference identity + algebraic Codazzi trace-vanishing
    l1, l2, l3 = sp.symbols("l1 l2 l3", real=True)
    m_gen, _ = milnor_eigs([l1, l2, l3])
    diff_id_ok = (
        sp.expand(m_gen[0] - m_gen[1] + (l1 - l2) * (l1 + l2 - l3)) == 0
        and sp.expand(m_gen[1] - m_gen[2] + (l2 - l3) * (l2 + l3 - l1)) == 0
        and sp.expand(m_gen[2] - m_gen[0] + (l3 - l1) * (l3 + l1 - l2)) == 0
    )

    def alg_cod_zero_dir(lam, ker_idx):
        """Return the derivative-free Codazzi component (Cod K)_{a,b,ker_idx} for general symmetric K with K e_{ker_idx} = 0."""
        S = sum(lam) / 2
        mu = [S - x for x in lam]
        i1, i2 = [i for i in range(3) if i != ker_idx]
        K11, K12, K22 = sp.symbols("K11 K12 K22", real=True)
        K_mat = sp.zeros(3, 3)
        K_mat[i1, i1], K_mat[i1, i2], K_mat[i2, i1], K_mat[i2, i2] = K11, K12, K12, K22

        def gam(k, i, j):
            return mu[i] * int(sp.LeviCivita(i, j, k))

        # (nabla_{i1} K)_{i2, ker} - (nabla_{i2} K)_{i1, ker}; since K_{*, ker} = 0, derivative terms vanish!
        n1 = -sum(gam(m, i1, i2) * K_mat[m, ker_idx] + gam(m, i1, ker_idx) * K_mat[i2, m] for m in range(3))
        n2 = -sum(gam(m, i2, i1) * K_mat[m, ker_idx] + gam(m, i2, ker_idx) * K_mat[i1, m] for m in range(3))
        return sp.simplify(n1 - n2), (K11, K12, K22)

    r_s = sp.Symbol("r_s", positive=True)
    # Berger lam = (2/r, 2/r, 2r), ker_idx = 2: algebraic Codazzi = r (K11 + K22) = 0 -> tr(K_perp) = 0!
    # For 0 < r < 1, m_3 - r^2 = 4(1 - r^2) > 0, contradicting det(K_perp) = -(K11^2 + K12^2) <= 0!
    c_bg, (K11, K12, K22) = alg_cod_zero_dir([2 / r_s, 2 / r_s, 2 * r_s], 2)
    m_bg, _ = milnor_eigs([2 / r_s, 2 / r_s, 2 * r_s])
    bg_m3_shift = sp.factor(m_bg[2] - m_bg[0])
    # Nil lam = (1, 0, 0), ker_idx = 0: algebraic Codazzi = (1/2)(K11 + K22) = 0
    c_nil, _ = alg_cod_zero_dir([sp.Integer(1), sp.Integer(0), sp.Integer(0)], 0)
    # O(2)-symmetric SL2_tilde lam = (a, a, -b), ker_idx = 2: algebraic Codazzi = (-b/2)(K11 + K22) = 0
    c_sl, _ = alg_cod_zero_dir([a, a, -b], 2)

    alg_ok = (
        sp.simplify(c_bg / (K11 + K22) - r_s) == 0
        and sp.expand(bg_m3_shift - 4 * (1 - r_s**2)) == 0
        and sp.simplify(c_nil / (K11 + K22) - sp.Rational(1, 2)) == 0
        and sp.simplify(c_sl / (K11 + K22) + b / 2) == 0
    )
    check(
        "P3c [symbolic]: Thms 4.1 & 5.1 universal m_i-m_j factorization & algebraic Codazzi tr(K_perp)=0 on Berger (kills 0<r<1), Nil, & O(2)-SL2_tilde",
        diff_id_ok and alg_ok,
        f"c_bg={c_bg}, m3-m1_bg={bg_m3_shift}, c_nil={c_nil}, c_sl={c_sl}",
    )


# ============================================================================
# P4: Product Thurston Geometries H^2(-c) x R and S^2(c) x R in S^4 & H^4
# ============================================================================
def run_p4():
    r0 = sp.Symbol("r0", positive=True)
    rho, alp, phi = sp.symbols("rho alp phi", real=True)
    eta = sp.diag(1, 1, 1, 1, -1)

    def mdot(a, b):
        return sp.simplify(sp.trigsimp((a.T * eta * b)[0, 0]))

    # (a) Complete H^2(-c) x R (c = sech^2(r0) in (0, 1)) inside H^4(-1) subset R^{4,1}
    # Parameterize H^2(-1) by geodesic polar coords: y = (sinh(rho) cos(alp), sinh(rho) sin(alp), cosh(rho))
    Y_H2R = sp.Matrix([
        sp.cosh(r0) * sp.sinh(rho) * sp.cos(alp),
        sp.cosh(r0) * sp.sinh(rho) * sp.sin(alp),
        sp.sinh(r0) * sp.cos(phi),
        sp.sinh(r0) * sp.sin(phi),
        sp.cosh(r0) * sp.cosh(rho),
    ])
    N_H2R = sp.Matrix([
        sp.sinh(r0) * sp.sinh(rho) * sp.cos(alp),
        sp.sinh(r0) * sp.sinh(rho) * sp.sin(alp),
        sp.cosh(r0) * sp.cos(phi),
        sp.cosh(r0) * sp.sin(phi),
        sp.sinh(r0) * sp.cosh(rho),
    ])
    dY = [Y_H2R.diff(c) for c in (rho, alp, phi)]
    dN = [N_H2R.diff(c) for c in (rho, alp, phi)]
    g_H2R = sp.Matrix([[mdot(dY[i], dY[j]) for j in range(3)] for i in range(3)])
    g_H2R_exp = sp.diag(sp.cosh(r0) ** 2, sp.cosh(r0) ** 2 * sp.sinh(rho) ** 2, sp.sinh(r0) ** 2)
    II_H2R = sp.Matrix([[mdot(dN[i], dY[j]) for j in range(3)] for i in range(3)])
    K_H2R = sp.simplify(g_H2R.inv() * II_H2R)
    K_H2R_exp = sp.diag(sp.tanh(r0), sp.tanh(r0), sp.coth(r0))
    # Sectional curvatures in H^4(-1): K(rho, alp) = -1 + tanh^2(r0) = -sech^2(r0) = -c, K(rho, phi) = -1 + 1 = 0!
    K_sec_H2 = sp.simplify(-1 + K_H2R[0, 0] * K_H2R[1, 1])
    K_sec_mix = sp.simplify(-1 + K_H2R[0, 0] * K_H2R[2, 2])
    check(
        "P4a [symbolic]: Thm 6.1 complete H^2(-c) x R (c=sech^2 r0) equidistant tube in H^4(-1) with K=diag(+tanh r0,+tanh r0,+coth r0)",
        mdot(Y_H2R, Y_H2R) == -1
        and mdot(N_H2R, N_H2R) == 1
        and mdot(N_H2R, Y_H2R) == 0
        and sp.simplify(g_H2R - g_H2R_exp) == sp.zeros(3, 3)
        and sp.simplify(K_H2R - K_H2R_exp) == sp.zeros(3, 3)
        and sp.simplify(K_sec_H2 + 1 / sp.cosh(r0) ** 2) == 0
        and K_sec_mix == 0,
        f"K_H2={K_sec_H2}, K_mix={K_sec_mix}",
    )

    # (b) S^2(c) x R in S^4(1) (Clifford S^2(cos r0) x S^1(sin r0), c = sec^2(r0) > 1)
    # and in H^4(-1) (equidistant tube around H^1, c = csch^2(r0) > 0 for ALL c > 0!)
    # (i) S^4(1) subset R^5 (Euclidean dot)
    Y_S4 = sp.Matrix([
        sp.cos(r0) * sp.sin(rho) * sp.cos(alp),
        sp.cos(r0) * sp.sin(rho) * sp.sin(alp),
        sp.cos(r0) * sp.cos(rho),
        sp.sin(r0) * sp.cos(phi),
        sp.sin(r0) * sp.sin(phi),
    ])
    N_S4 = sp.Matrix([
        -sp.sin(r0) * sp.sin(rho) * sp.cos(alp),
        -sp.sin(r0) * sp.sin(rho) * sp.sin(alp),
        -sp.sin(r0) * sp.cos(rho),
        sp.cos(r0) * sp.cos(phi),
        sp.cos(r0) * sp.sin(phi),
    ])
    dYS = [Y_S4.diff(c) for c in (rho, alp, phi)]
    dNS = [N_S4.diff(c) for c in (rho, alp, phi)]
    g_S4 = sp.Matrix([[sp.trigsimp(dYS[i].dot(dYS[j])) for j in range(3)] for i in range(3)])
    II_S4 = sp.Matrix([[sp.trigsimp(dNS[i].dot(dYS[j])) for j in range(3)] for i in range(3)])
    K_S4 = sp.simplify(g_S4.inv() * II_S4)
    # K_S4 = diag(-tan r0, -tan r0, +cot r0) => K_sec(S^2) = 1 + tan^2 r0 = sec^2 r0, K_mix = 1 - 1 = 0!
    ks_S4_ok = (
        sp.trigsimp(Y_S4.dot(Y_S4)) == 1
        and sp.trigsimp(N_S4.dot(N_S4)) == 1
        and sp.trigsimp(N_S4.dot(Y_S4)) == 0
        and sp.simplify(K_S4 - sp.diag(-sp.tan(r0), -sp.tan(r0), sp.cot(r0))) == sp.zeros(3, 3)
        and sp.simplify(1 + K_S4[0, 0] * K_S4[1, 1] - 1 / sp.cos(r0) ** 2) == 0
        and sp.simplify(1 + K_S4[0, 0] * K_S4[2, 2]) == 0
    )

    # (ii) H^4(-1) subset R^{4,1}: equidistant tube around H^1
    Y_H4 = sp.Matrix([
        sp.sinh(r0) * sp.sin(rho) * sp.cos(alp),
        sp.sinh(r0) * sp.sin(rho) * sp.sin(alp),
        sp.sinh(r0) * sp.cos(rho),
        sp.cosh(r0) * sp.sinh(phi),
        sp.cosh(r0) * sp.cosh(phi),
    ])
    N_H4 = sp.Matrix([
        sp.cosh(r0) * sp.sin(rho) * sp.cos(alp),
        sp.cosh(r0) * sp.sin(rho) * sp.sin(alp),
        sp.cosh(r0) * sp.cos(rho),
        sp.sinh(r0) * sp.sinh(phi),
        sp.sinh(r0) * sp.cosh(phi),
    ])
    dYH = [Y_H4.diff(c) for c in (rho, alp, phi)]
    dNH = [N_H4.diff(c) for c in (rho, alp, phi)]
    g_H4 = sp.Matrix([[mdot(dYH[i], dYH[j]) for j in range(3)] for i in range(3)])
    II_H4 = sp.Matrix([[mdot(dNH[i], dYH[j]) for j in range(3)] for i in range(3)])
    K_H4 = sp.simplify(g_H4.inv() * II_H4)
    ks_H4_ok = (
        mdot(Y_H4, Y_H4) == -1
        and mdot(N_H4, N_H4) == 1
        and mdot(N_H4, Y_H4) == 0
        and sp.simplify(K_H4 - sp.diag(sp.coth(r0), sp.coth(r0), sp.tanh(r0))) == sp.zeros(3, 3)
        and sp.simplify(-1 + K_H4[0, 0] * K_H4[1, 1] - 1 / sp.sinh(r0) ** 2) == 0
        and sp.simplify(-1 + K_H4[0, 0] * K_H4[2, 2]) == 0
    )
    check(
        "P4b [symbolic]: Thm 6.1 complete S^2(c) x R realized in S^4(1) (c=sec^2 r0 > 1) and in H^4(-1) (c=csch^2 r0 > 0)",
        ks_S4_ok and ks_H4_ok,
        f"S^4_ok={ks_S4_ok}, H^4_ok={ks_H4_ok}",
    )

    # Control C1c: H^2(-1) x R shifted to kappa = -1/2 > -1 fails det M_kappa > 0 (gate fails!)
    M_H2R = sp.diag(0, 0, -1)
    M_ctrl = M_H2R - sp.Rational(-1, 2) * sp.eye(3)
    det_ctrl = M_ctrl.det()  # (1/2)(1/2)(-1/2) = -1/8 < 0
    check(
        "C1c [control]: H^2(-1) x R shifted to kappa=-1/2 > -1 fails space-form gate det M_kappa > 0",
        det_ctrl == sp.Rational(-1, 8) and det_ctrl < 0,
        f"det M_{{-1/2}}={det_ctrl} < 0",
    )


# ============================================================================
# P5: Theorem 3.1 Sign Check & Definite-Branch Positivity of tr(Y_kappa^2)
# ============================================================================
def run_p5():
    t = sp.Symbol("t", real=True)
    kap = sp.Symbol("kappa", real=True)
    # On unit S^3 (M = I, R = 6, Vol = 2 pi^2), scaling g_t = (1 + t) gamma gives
    # J_kappa(g_t) = 2 pi^2 (1 - kappa (1 + t))^(3/2) for kappa < 1.
    J_t = 2 * sp.pi**2 * (1 - kap * (1 + t)) ** sp.Rational(3, 2)
    dJ_direct = sp.simplify(sp.diff(J_t, t).subs(t, 0))
    # Theorem 3.1 with h = gamma = (1 / sqrt(1 - kappa)) K_kappa, Y_kappa = 0, R - 6 kappa = 6(1 - kappa):
    dJ_thm31 = sp.simplify(-sp.Rational(1, 4) * kap * (1 / sp.sqrt(1 - kap)) * 6 * (1 - kap) * 2 * sp.pi**2)
    sign_ok = sp.simplify(dJ_direct - dJ_thm31) == 0 and sp.simplify(dJ_direct + 3 * sp.pi**2 * kap * sp.sqrt(1 - kap)) == 0

    # General positive-definite K = diag(k1, k2, k3) (in K-eigenbasis) and general symmetric A = K Y
    # => Y = K^{-1} A is non-symmetric whenever k_i != k_j and a_{ij} != 0!
    k1, k2, k3 = sp.symbols("k1 k2 k3", positive=True)
    a11, a22, a33, a12, a13, a23 = sp.symbols("a11 a22 a33 a12 a13 a23", real=True)
    K_pd = sp.diag(k1, k2, k3)
    K_half = sp.diag(sp.sqrt(k1), sp.sqrt(k2), sp.sqrt(k3))
    A_sym = sp.Matrix([[a11, a12, a13], [a12, a22, a23], [a13, a23, a33]])
    Y_gen = K_pd.inv() * A_sym
    S_sim = K_half * Y_gen * K_half.inv()
    S_is_sym = sp.simplify(S_sim - S_sim.T) == sp.zeros(3, 3)
    Y_not_sym = sp.simplify(Y_gen[0, 1] - Y_gen[1, 0]) != 0
    tr_Y2 = sp.simplify((Y_gen * Y_gen).trace())
    sum_S2 = sp.simplify(sum(S_sim[i, j] ** 2 for i in range(3) for j in range(3)))
    pos_ok = S_is_sym and Y_not_sym and sp.simplify(tr_Y2 - sum_S2) == 0

    check(
        "P5 [symbolic]: Thm 3.1 unit-S^3 scaling dJ_kappa/dt = -3 pi^2 kappa sqrt(1-kappa) & non-symmetric Y positivity tr(Y^2) = |K^{1/2} Y K^{-1/2}|^2 >= 0",
        sign_ok and pos_ok,
        f"dJ_direct={dJ_direct}, S_sym={S_is_sym}, Y_nonsym={Y_not_sym}",
    )


if __name__ == "__main__":
    print("=== test_3041: M9 Companion (Explicit Sol -> H^4(-1), Cartan SO(3)-Orbits, Unimodular Groups, Thurston Products) ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
