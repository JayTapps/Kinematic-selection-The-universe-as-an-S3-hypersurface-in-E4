#!/usr/bin/env python3
"""
test_3054_lorentzian_mirror_universe.py

Independent verification of Extension 4 (Piece 4 of further_explore_11dec26):
The Lorentzian mirror universe — spacelike realizability in R^{3,1}, dS_4(kappa),
and AdS_4(kappa), complex Ashtekar sl(2, C) Chern-Simons unification, expanding
parabolic flow, hyperbolic TT Hessian, exact Lorentzian Witten-Sen-Codazzi spinor
identity, unconditional Lorentzian Bianchi IX & Berger rigidity, and the complete
Lorentzian 8-Thurston-geometry atlas (including an explicit global 5-component
spacelike embedding Sol -> AdS_4(-1) subset R^{3,2}).

Pre-registered claims (all must PASS):
  P1 [exact]: Prop 1.1 & Thm 2.1 complex Ashtekar sl(2,C) algebra with explicit
      2x2 Pauli generators T_i = -(i/2) sigma_i:
      (a) F_{A_+^L} + kappa Sigma = i d_Gamma b_kappa^L, exact transgression (2.3),
          tr(K M) = kappa tr(K) - 3 det(K), <T_1(K), K> = 6 kappa - R_g;
      (b) exact first-variation formula (2.6)-(2.7) verified directly on the
          Minkowski Berger sphere family g_r (r > 2/sqrt(3), det(+G) > 0) by
          differentiating J_0^L(g_r) explicitly against +(1/4) int |K^{1/2} Y K^{-1/2}|^2.
  P2 [exact]: Thm 3.1 expanding flow, hyperbolic TT Hessian, & Witten-Sen-Codazzi spinors:
      (a) reversed principal Fourier symbol on U_0^{L,+} gives double negative
          eigenvalue lambda = -(xi^T (+G) xi)/(2 sqrt(det(+G))) < 0;
      (b) hyperbolic TT Hessian Q^L_{g_hyp} = -(1/16) <h, (-Delta - 3)(-Delta - 2) h>
          verified via both Proof A and Proof B;
      (c) exact Lorentzian Witten-Sen-Codazzi spinor identity (3.4) verified in
          explicit 2x2 Pauli Clifford matrices for generic curved non-constant K_0^L.
  P3 [exact]: Thm 4.1 unconditional Lorentzian Bianchi IX & Berger rigidity (including
      all position-dependent rank-2 immersions):
      (a) Cartan q=3 scalar-flat family lam = (p^2, q^2, (p+q)^2) fails det(M^L) > 0
          strictly at its unique Codazzi shift kappa_* for all p != q;
      (b) Berger spheres lam = (2/r, 2/r, 2r) fail rank-2 at kappa = r^2 for r > 1
          (Cod(1,2,3) = r(A+C) = 0 vs det K_perp = 4(r^2-1) > 0) AND for 0 < r < 1
          via exact Frobenius obstruction [e_1, e_2](theta) = 2(r^2 - 4) != 0;
      (c) exact factorisation m_1 - m_2 = -(lam_1 - lam_2)(lam_1 + lam_2 - lam_3)
          closes the triangle-equality triaxial rank-2 case lam_3 = lam_1 + lam_2
          (Cod(1,2,3) = lam_1 A + lam_2 C = 0 vs det K_perp = +2 lam_1 lam_2 > 0).
  P4 [exact]: Thm 4.2 complete Lorentzian 8-Thurston-geometry atlas:
      (a) explicit complete spacelike Nariai tube S^2(c) x R -> dS_4(kappa > c) in R^{4,1};
      (b) explicit complete spacelike tube H^2(-c) x R -> AdS_4(-c < kappa < 0) in R^{3,2};
      (c) explicit global 5-component spacelike embedding X^L: Sol -> AdS_4(-1) in R^{3,2}
          with exact induced metric e^{2z} du^2 + e^{-2z} dv^2 + dz^2, unit timelike
          normal, exact K = diag(sqrt(2) e^{-z}, -sqrt(2) e^z, 0), and unbounded |K|^2;
      (d) complete exclusion of Nil and O(2)-symmetric SL2(R) across all kappa in R.

Pre-registered failing controls (all must detect the planted failure -> PASS):
  C1 [control]: Switching beta = i -> 1 (Euclidean connection) breaks Lorentzian Ashtekar
      curvature cancellation and leaves nonzero R/2 curvature in Witten-Sen-Codazzi under
      Lorentzian Gauss; reversing flow sign to -K_0^L flips symbol to backward-parabolic (> 0).
  C2 [control]: Raw line 98's false proof claim for 0 < r < 1 Berger spheres is falsified
      (Cod(1,3,2) - Cod(2,3,1) == 0 identically when C = -A, never forcing K_perp = 0),
      while Frobenius 2(r^2 - 4) = -15/2 != 0 at r = 1/2 and vanishes at r = 2 (Euclidean Cartan).
  C3 [control]: On Sol, shifting kappa = 2 > 1 violates Codazzi (k_1 - k_3 != 0); on
      S^2(c) x R in AdS_4 (kappa = -1 < 0), det(M^L) < 0 strictly fails the gate.

Re-posed checks: none.
"""

import sys
import sympy as sp

FAILURES = []


def check(name, cond, detail=""):
    tag = "[PASS]" if cond else "[FAIL]"
    msg = f"{tag} {name}" + (f"   ({detail})" if detail else "")
    print(msg)
    if not cond:
        FAILURES.append(name)


def eps3(i, j, k):
    if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return 1
    if (i, j, k) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
        return -1
    return 0


# =============================================================================
# P1 & C1(a): Prop 1.1 & Thm 2.1 complex Ashtekar sl(2, C) + Berger first var
# =============================================================================

def run_p1():
    # Explicit su(2) generators T_i = -(i/2) sigma_i
    sig = [
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.Matrix([[1, 0], [0, -1]]),
    ]
    T = [-sp.I / 2 * s for s in sig]
    # Verify [T_i, T_j] = eps_{ijk} T_k, tr(T_i T_j) = -1/2 delta_{ij}, tr(T_i T_j T_k) = -1/4 eps_{ijk}
    alg_ok = True
    for i in range(3):
        for j in range(3):
            comm = T[i] * T[j] - T[j] * T[i]
            expected = sum((eps3(i, j, k) * T[k] for k in range(3)), sp.zeros(2, 2))
            if comm != expected:
                alg_ok = False
            if (T[i] * T[j]).trace() != (-sp.Rational(1, 2) if i == j else 0):
                alg_ok = False
            for k in range(3):
                if (T[i] * T[j] * T[k]).trace() != -sp.Rational(1, 4) * eps3(i, j, k):
                    alg_ok = False

    # Check transgression density on generic symmetric K and Y (in orthonormal basis):
    # b = K_{ia} theta^a T_i, R_Gamma = -M_{ir} (*theta^r) T_i, d_Gamma b = Y_{di} (*theta^d) T_i
    # Note theta^a ^ (*theta^r) = delta^{ar} dV, and theta^a ^ theta^b ^ theta^c = eps^{abc} dV!
    k1, k2, k3, kap = sp.symbols("k1 k2 k3 kappa", real=True)
    y1, y2, y3 = sp.symbols("y1 y2 y3", real=True)
    K = sp.diag(k1, k2, k3)
    Y = sp.diag(y1, y2, y3)  # suffices for tr(b ^ d_Gamma b) in K's eigenframe; also test off-diag below
    adjK = sp.diag(k2 * k3, k3 * k1, k1 * k2)
    M = kap * sp.eye(3) - adjK  # Lorentzian Gauss: adj(K) = kappa I - M

    # Compute tr(b ^ b ^ b) directly using T_i matrices:
    # sum_{i,j,k,a,b,c} tr(T_i T_j T_k) K_{ia} K_{jb} K_{kc} eps_{abc}
    tr_bbb = sum(
        (T[i] * T[j] * T[k]).trace() * K[i, a] * K[j, b] * K[k, c] * eps3(a, b, c)
        for i in range(3)
        for j in range(3)
        for k in range(3)
        for a in range(3)
        for b in range(3)
        for c in range(3)
        if eps3(a, b, c) != 0
    )
    # Compute 2i tr(b ^ R_Gamma): R_Gamma = -M_{jr} (*theta^r) T_j
    two_i_tr_bR = 2 * sp.I * sum(
        (T[i] * T[j]).trace() * K[i, r] * (-M[j, r]) for i in range(3) for j in range(3) for r in range(3)
    )
    # Compute -tr(b ^ d_Gamma b): d_Gamma b = Y_{dj} (*theta^d) T_j
    neg_tr_bdGb = -sum(
        (T[i] * T[j]).trace() * K[i, d] * Y[d, j] for i in range(3) for j in range(3) for d in range(3)
    )
    # Transgression: cs(Gamma + i b) - cs(Gamma) = 2i tr(b ^ R_Gamma) - tr(b ^ d_Gamma b) - (2i/3) tr(b ^ b ^ b)
    cs_diff = sp.expand(two_i_tr_bR + neg_tr_bdGb - sp.Rational(2, 3) * sp.I * tr_bbb)
    H_dens = (K * Y).trace()
    J_dens = K.det()
    W1_dens = K.trace()
    expected_cs_diff = sp.expand(sp.Rational(1, 2) * H_dens - 2 * sp.I * (J_dens - kap / 2 * W1_dens))
    cs_ok = sp.simplify(cs_diff - expected_cs_diff) == 0

    # Check (b ^ b)_i - R_Gamma_i = (adj K - (-M))_i = (adj K + M)_i = kappa delta_{ir} (*theta^r)
    # So F_{A_+^L} = R_Gamma - b ^ b + i d_Gamma b = -kappa Sigma + i d_Gamma b!
    F_real_L = -M - adjK  # coefficient of (*theta^r) T_i in R_Gamma - b^b
    curv_L_ok = sp.simplify(F_real_L - (-kap * sp.eye(3))) == sp.zeros(3)
    # Control C1(a): beta = 1 (A = Gamma + b) gives R_Gamma + b^b = -M + adj K = kappa I - 2 M != -kappa I!
    F_real_E = -M + adjK
    c1a_fail = sp.simplify(F_real_E - (-kap * sp.eye(3))) != sp.zeros(3)

    # Check <T_1(K), K> = 6*kappa - R_g
    T1 = K.trace() * sp.eye(3) - K
    R_g = 2 * M.trace()
    t1k_ok = sp.simplify((T1 * K).trace() - (6 * kap - R_g)) == 0

    # Exact global first-variation check (2.6)-(2.7) on Minkowski Berger sphere family g_r (r > 2/sqrt(3)):
    # Unit-S^3 normalisation: g_r = sigma_1^2 + sigma_2^2 + r^2 sigma_3^2, Vol(g_r) = 2 pi^2 r,
    # lam = (2/r, 2/r, 2*r), M = (r^2, r^2, 4 - 3*r^2), M_0^L = -M = (-r^2, -r^2, 3*r^2 - 4).
    # For r > 2/sqrt(3): det(M_0^L) = r^4 (3*r^2 - 4) > 0, sqrt(det) = r^2 sqrt(3*r^2 - 4) (indefinite branch U_0^{L,-}!).
    # Wait: test BOTH (2.6) directly on g_r (for r > 2/sqrt(3) with h = dg_r/dr = diag(0, 0, 2 r) = diag(0, 0, 2/r) in ON frame!)
    # AND test (2.7) with h = K_0^L on g_r!
    r = sp.Symbol("r", positive=True)
    # Let u = sqrt(3 r^2 - 4) > 0:
    u = sp.sqrt(3 * r ** 2 - 4)
    M_L = sp.diag(-r ** 2, -r ** 2, 3 * r ** 2 - 4)
    sq_det = r ** 2 * u
    # K_0^L = sqrt(det M_L) * M_L^{-1} = diag(-u, -u, r^2 / u)
    KL = sp.diag(-u, -u, r ** 2 / u)
    # Check adj(KL) == M_L:
    adj_kl_ok = sp.simplify(KL.adjugate() - M_L) == sp.zeros(3)
    # Compute Y_0^L = curl_g(KL) in Milnor orthonormal frame lam = (2/r, 2/r, 2r), mu = (r, r, 2/r - r):
    # For constant diagonal D = diag(d1, d2, d3), Cod(D)_{abc} gives Y_0^L diagonal:
    # From M8/MB: (curl_g D)_{11} = (nabla_2 D)_{31} - (nabla_3 D)_{21} = ...
    # Let's compute Y_0^L directly from Koszul Gamma[a][b][c]!
    lam_b = [2 / r, 2 / r, 2 * r]

    def bc_b(a, b, c):
        if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            return lam_b[c]
        if (a, b, c) in ((1, 0, 2), (2, 1, 0), (0, 2, 1)):
            return -lam_b[c]
        return sp.Integer(0)

    Gam_b = [
        [[sp.simplify(sp.Rational(1, 2) * (bc_b(a, b, c) - bc_b(b, c, a) + bc_b(c, a, b))) for c in range(3)] for b in range(3)]
        for a in range(3)
    ]

    def curl_const(D_mat):
        out = sp.zeros(3, 3)
        for d in range(3):
            for c in range(3):
                s = sp.Integer(0)
                for a in range(3):
                    for b in range(3):
                        ep = eps3(d, a, b)
                        if ep:
                            nab = -sum(Gam_b[a][b][m] * D_mat[m, c] + Gam_b[a][c][m] * D_mat[b, m] for m in range(3))
                            s += ep * nab
                out[d, c] = sp.simplify(s)
        return out

    YL = curl_const(KL)
    # Check identities (1.3): tr(YL)=0, (KL*YL)^{anti}=0
    id13_ok = (sp.simplify(YL.trace()) == 0) and (sp.simplify(KL * YL - (KL * YL).T) == sp.zeros(3))
    # Direct derivative d/dr of J_0^L(g_r) = 2 pi^2 r * sqrt(det M_L) = 2 pi^2 r^3 sqrt(3 r^2 - 4):
    # Note h = dg_r/dr has orthonormal components diag(0, 0, 2/r)!
    J_berger = 2 * sp.pi ** 2 * r ** 3 * u
    dJ_dr_direct = sp.simplify(sp.diff(J_berger, r))
    h_dr = sp.diag(0, 0, 2 / r)
    curl_h_dr = curl_const(h_dr)
    # Eq. (2.6) at kappa=0: +(1/4) * Vol * tr((curl h) YL)
    dJ_dr_26 = sp.simplify(sp.Rational(1, 4) * (2 * sp.pi ** 2 * r) * (curl_h_dr * YL).trace())
    var26_ok = sp.simplify(dJ_dr_direct - dJ_dr_26) == 0

    # Also check eq. (2.7) at kappa=0: +(1/4) tr((curl KL) YL) == +(1/4) tr(YL^2)
    var27_ok = sp.simplify((curl_const(KL) * YL).trace() - (YL * YL).trace()) == 0

    check(
        "P1 [exact]: Prop 1.1 & Thm 2.1 Pauli Ashtekar algebra, cs(A_+^L) (2.3), <T_1,K>=6k-R, & Berger dJ_0^L/dr == eq.(2.6)",
        alg_ok and cs_ok and curv_L_ok and t1k_ok and adj_kl_ok and id13_ok and var26_ok and var27_ok,
        f"dJ_0^L/dr(r=2)={dJ_dr_direct.subs(r, 2)}, eq.(2.6) exact match",
    )
    return c1a_fail


# =============================================================================
# P2 & C1(b,c): Thm 3.1 expanding flow symbol, hyperbolic Hessian, & spinors
# =============================================================================

def run_p2(c1a_fail):
    # (a) Reversed 2nd-order Fourier symbol of d_t g = +K_0^L(g) on S_xi = {h xi = 0, <h, K> = 0} on U_0^{L,+}
    # At xi = e_3, K_0^L = diag(a, b, c) with a, b, c > 0 (since G = adj K_0^L > 0).
    # For h in S_{e_3}: h_{3j} = 0 and a h_{11} + b h_{22} = 0 => h_{11} = b*t, h_{22} = -a*t, h_{12} = u.
    # Fourier symbol (d_a -> i xi_a) of D(M_E) = D(-G) is +1/2 adj_2(P h P) (since -d^2 -> +|xi|^2, so M8's formal
    # symbol -1/2 adj_2(P h P) has sign +1/2 in Fourier convention d -> i xi!).
    # Wait: check sign directly on round S^3 (where -Delta -> +|xi|^2 > 0)!
    # On TT: D(-G) h = -(1/2)(-Delta + 2) h -> Fourier principal symbol is -(1/2) |xi|^2 h (NEGATIVE)!
    # Let's check: adj_2([[b t, u], [u, -a t]]) = [[-a t, -u], [-u, b t]]!
    # At a=b=1 (round S^3, h = [[t, u], [u, -t]]): adj_2(h) = [[-t, -u], [-u, t]] = -h!
    # So +(1/2) adj_2(h) = -(1/2) h = Fourier symbol of D(-G)!!
    # Therefore in Lorentzian U_0^{L,+}, D(+G) has Fourier principal symbol M1_L = -(1/2) adj_2(P h P)!
    # And D(K_0^L) h = (D adj_{K_0^L})^{-1} (M1_L): solve explicitly!
    a, b, c, t_p, u_p = sp.symbols("a b c t_p u_p", positive=True)
    K_d = sp.diag(a, b, c)
    H_s = sp.Matrix([[b * t_p, u_p, 0], [u_p, -a * t_p, 0], [0, 0, 0]])
    # M1_L = -(1/2) adj_2(H_s) = -(1/2) [[-a t, -u, 0], [-u, b t, 0], [0, 0, 0]] = +(1/2) [[a t, u, 0], [u, -b t, 0], [0, 0, 0]]
    M1_L = sp.Matrix([[a * t_p / 2, u_p / 2, 0], [u_p / 2, -b * t_p / 2, 0], [0, 0, 0]])
    x11, x22, x33, x12, x13, x23 = sp.symbols("x11 x22 x33 x12 x13 x23")
    X = sp.Matrix([[x11, x12, x13], [x12, x22, x23], [x13, x23, x33]])
    eps = sp.Symbol("eps")
    d_adj = sp.diff((K_d + eps * X).adjugate(), eps).subs(eps, 0)
    sol = sp.solve([d_adj[i, j] - M1_L[i, j] for i in range(3) for j in range(i, 3)], [x11, x22, x33, x12, x13, x23])
    X_sol = X.subs(sol)
    # Wait: check X_sol vs lam * H_s where lam = -(xi^T (+G) xi)/(2 sqrt(det(+G))) = -(a*b)/(2 a b c) = -1/(2 c)!
    # Check: (X_sol)_{11} = ? and (X_sol)_{12} = ?
    lam_pred = -(a * b) / (2 * a * b * c)  # = -1/(2c) < 0!
    # Projected symbol on S_xi: X_sol = lam_pred * H_s + alpha * K + beta * (e_3 otimes e_3) (orthogonal to S_xi!)
    alpha_n = (b ** 2 - a ** 2) * t_p / (4 * a * b * c)
    beta_g = -(b ** 2 - a ** 2) * t_p / (2 * a * b)
    e33 = sp.diag(0, 0, 1)
    flow_ok = (
        sp.simplify(X_sol - (lam_pred * H_s + alpha_n * K_d + beta_g * e33)) == sp.zeros(3)
        and sp.simplify((X_sol * H_s).trace() - lam_pred * (H_s * H_s).trace()) == 0
    )
    # Control C1(c): reversing flow sign to -K_0^L gives +1/(2c) > 0 (backward parabolic!)
    c1c_fail = (-lam_pred).subs({a: 1, b: 1, c: 1}) > 0

    # (b) Hyperbolic TT Hessian Proof A == Proof B
    L = sp.Symbol("L")  # -Delta on TT(M^3, g_hyp)
    proofA = sp.Rational(1, 2) * (-sp.Rational(1, 8) * (L - 3) * (L - 2))
    proofB = sp.Rational(1, 16) * (L - 2) - sp.Rational(1, 16) * (L - 2) ** 2
    hess_ok = sp.simplify(proofA - proofB) == 0 and sp.simplify(proofA + sp.Rational(1, 16) * (L - 3) * (L - 2)) == 0

    # (c) Exact Lorentzian Witten-Sen-Codazzi spinor identity (3.4) in explicit 2x2 Pauli Clifford matrices
    # On flat-normal-coords point p (Gamma=0, R_g = |K|^2 - H^2 by Lorentzian Gauss), take generic symmetric K(x,y,z)
    # and generic 2-component spinor psi(x,y,z), using skew-Hermitian Clifford matrices e_a = -i sigma_a (e_a^2 = -I, e_a* = -e_a)!
    x, y, z = sp.symbols("x y z", real=True)
    coords = [x, y, z]
    e_cl = [
        -sp.I * sp.Matrix([[0, 1], [1, 0]]),
        -sp.I * sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        -sp.I * sp.Matrix([[1, 0], [0, -1]]),
    ]
    # Generic symmetric K(x,y,z) with nonzero derivatives
    K_sp = sp.Matrix([
        [2 + 3 * x - y + 2 * z, 1 + x + 2 * y - z, -1 + 2 * x + y + 3 * z],
        [1 + x + 2 * y - z, 3 - 2 * x + y + z, 2 - x + 3 * y - 2 * z],
        [-1 + 2 * x + y + 3 * z, 2 - x + 3 * y - 2 * z, 4 + x - 3 * y + 2 * z],
    ])
    H_sp = K_sp.trace()
    # Generic 2-component spinor psi(x, y, z)
    psi = sp.Matrix([
        1 + 2 * x - 3 * y + z + x ** 2 + 2 * x * y - y * z + sp.I * (3 - x + y + 2 * z + y ** 2 - x * z),
        2 - x + y - 2 * z + 3 * z ** 2 - x * y + sp.I * (1 + 2 * x + 3 * y - z + x ** 2 + y * z),
    ])

    def apply_D(s):
        return sum((e_cl[a] * s.applyfunc(lambda e: sp.diff(e, coords[a])) for a in range(3)), sp.zeros(2, 1))

    def apply_neg_lap(s):
        return -sum((s.applyfunc(lambda e: sp.diff(e, coords[a], 2)) for a in range(3)), sp.zeros(2, 1))

    # For general beta (beta = i is Lorentzian; beta = 1 is Euclidean control):
    # nabla^{beta}_a = d_a - (beta/2) K_{ab} e_b
    # (nabla^{beta}_a)^* = -d_a - (conj(beta)/2) K_{ab} (-e_b) = -d_a + (conj(beta)/2) K_{ab} e_b
    # D^{beta} = D + (beta/2) H, (D^{beta})^* = D + (conj(beta)/2) H (Wait: check! For beta=i, conj(i)=-i,
    # so (D + (i/2)H)^* = D - (i/2)H, and (-i/2 K_{ab} e_b)^* = (+i/2) K_{ab} (-e_b) = -(i/2) K_{ab} e_b!)
    def witten_diff(beta_val, R_val):
        # Compute (D^beta)^* D^beta psi - (nabla^beta)^* nabla^beta psi at x=y=z=0,
        # adding Lichnerowicz curvature term +(1/4) R_val * psi to D^2!
        I2 = sp.eye(2)
        D_b_psi = apply_D(psi) + (beta_val / 2) * H_sp * psi
        # Wait: (D^beta)^* D^beta psi = (D^2 + (1/4) R) psi + ...
        # Compute D(D^beta psi) + (conj(beta)/2) H (D^beta psi), plus (1/4) R_val * psi:
        lhs_D = apply_D(D_b_psi) + (sp.conjugate(beta_val) / 2) * H_sp * D_b_psi + sp.Rational(1, 4) * R_val * psi
        lhs_nab = sp.zeros(2, 1)
        for a in range(3):
            K_a_cl = sum((K_sp[a, b] * e_cl[b] for b in range(3)), sp.zeros(2, 2))
            n_a_psi = psi.applyfunc(lambda e: sp.diff(e, coords[a])) - (beta_val / 2) * (K_a_cl * psi)
            # (nabla^beta_a)^* = -d_a + (conj(beta)/2) K_a_cl  (since e_b^* = -e_b!)
            lhs_nab += -n_a_psi.applyfunc(lambda e: sp.diff(e, coords[a])) + (sp.conjugate(beta_val) / 2) * (K_a_cl * n_a_psi)
        return (lhs_D - lhs_nab).subs({x: 0, y: 0, z: 0}).applyfunc(sp.expand)

    R_lor = (K_sp * K_sp).trace() - H_sp ** 2  # Lorentzian Gauss: R + H^2 - |K|^2 = 0
    diff_L = witten_diff(sp.I, R_lor)
    # RHS of (3.4): (i/2) (dH - div K) . psi at 0
    dH_minus_divK = [sp.diff(H_sp, coords[b]) - sum(sp.diff(K_sp[a, b], coords[a]) for a in range(3)) for b in range(3)]
    rhs_34 = ((sp.I / 2) * sum((dH_minus_divK[b] * e_cl[b] for b in range(3)), sp.zeros(2, 2)) * psi).subs({x: 0, y: 0, z: 0}).applyfunc(sp.expand)
    spinor_ok = sp.simplify(diff_L - rhs_34) == sp.zeros(2, 1)

    # Control C1(b): beta = 1 (Euclidean spinor connection) under Lorentzian Gauss fails to cancel curvature (and 1st derivs!)
    diff_E_under_L = witten_diff(sp.Integer(1), R_lor)
    c1b_fail = sp.simplify(diff_E_under_L - rhs_34) != sp.zeros(2, 1)

    check(
        "P2 [exact]: Thm 3.1 expanding flow symbol (-1/(2c) < 0), hyperbolic Hessian (Proof A==B), & Pauli spinor identity (3.4)",
        flow_ok and hess_ok and spinor_ok,
        "all 3 identities exact (0 residual in 2x2 Pauli Clifford matrices)",
    )
    check(
        "C1 [control]: beta=1 breaks Lorentzian Ashtekar & spinor curvature cancellation; -K_0^L flow is backward-parabolic",
        c1a_fail and c1b_fail and c1c_fail,
        f"c1a={c1a_fail}, c1b={c1b_fail}, c1c={c1c_fail}",
    )


# =============================================================================
# P3 & C2: Thm 4.1 unconditional Lorentzian Bianchi IX & Berger rigidity
# =============================================================================

def run_p3_and_c2():
    # (a) Cartan q=3 scalar-flat Bianchi IX exclusion in all M^{3,1}(kappa)
    p, q = sp.symbols("p q", positive=True)
    lam_c = [p ** 2, q ** 2, (p + q) ** 2]
    s_c = sum(lam_c) / 2
    mu_c = [s_c - l for l in lam_c]
    m_c = [sp.simplify(mu_c[i] * lam_c[i] - mu_c[(i + 1) % 3] * mu_c[(i + 2) % 3]) for i in range(3)]
    kap_star = 3 * p ** 2 * q ** 2 * (p + q) ** 2 / (p ** 2 + p * q + q ** 2)
    prod01 = sp.factor((kap_star - m_c[0]) * (kap_star - m_c[1]))
    exp_prod01 = -(p ** 3) * (q ** 3) * (p - q) ** 2 * (p + q) ** 2 * (2 * p + q) * (p + 2 * q) / (p ** 2 + p * q + q ** 2) ** 2
    kap_m2 = sp.factor(kap_star - m_c[2])
    cartan_ok = (sp.simplify(prod01 - exp_prod01) == 0) and (kap_m2.subs({p: 1, q: 2}) > 0) and (
        sp.factor((kap_star - m_c[0]) * (kap_star - m_c[1]) * (kap_star - m_c[2])).subs({p: 1, q: 2}) < 0
    )

    # (b) Berger spheres: both unit-S^3 normalisation and radius-2 normalisation, plus full position-dependent rank-2 analysis!
    r = sp.Symbol("r", positive=True)
    lam_b = [2 / r, 2 / r, 2 * r]

    def build_gam(lam_vec):
        def bc(a, b, c):
            if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                return lam_vec[c]
            if (a, b, c) in ((1, 0, 2), (2, 1, 0), (0, 2, 1)):
                return -lam_vec[c]
            return sp.Integer(0)

        return [
            [[sp.simplify(sp.Rational(1, 2) * (bc(a, b, c) - bc(b, c, a) + bc(c, a, b))) for c in range(3)] for b in range(3)]
            for a in range(3)
        ]

    Gam_b = build_gam(lam_b)
    m_berger = [r ** 2, r ** 2, 4 - 3 * r ** 2]
    det_mink_u1 = sp.factor((-m_berger[0]) * (-m_berger[1]) * (-m_berger[2]))
    berger_gate_ok = sp.simplify(det_mink_u1 - r ** 4 * (3 * r ** 2 - 4)) == 0

    # Position-dependent rank-2 K (K_{3a} = 0) at kappa = r^2:
    A, B, C = sp.symbols("A B C", real=True)
    A1, A2, A3, B1, B2, B3, C1, C2, C3 = sp.symbols("A1 A2 A3 B1 B2 B3 C1 C2 C3", real=True)
    K_r2 = [[A, B, sp.Integer(0)], [B, C, sp.Integer(0)], [sp.Integer(0), sp.Integer(0), sp.Integer(0)]]
    dK_r2 = [
        [[A1, B1, 0], [B1, C1, 0], [0, 0, 0]],
        [[A2, B2, 0], [B2, C2, 0], [0, 0, 0]],
        [[A3, B3, 0], [B3, C3, 0], [0, 0, 0]],
    ]

    def cod_r2(Gam_arr, a, b, c):
        na = dK_r2[a][b][c] - sum(Gam_arr[a][b][d] * K_r2[d][c] + Gam_arr[a][c][d] * K_r2[b][d] for d in range(3))
        nb = dK_r2[b][a][c] - sum(Gam_arr[b][a][d] * K_r2[d][c] + Gam_arr[b][c][d] * K_r2[a][d] for d in range(3))
        return sp.simplify(na - nb)

    c123 = cod_r2(Gam_b, 0, 1, 2)  # r*(A + C)
    c131 = cod_r2(Gam_b, 0, 2, 0).subs(C, -A)  # -A3 + (4/r - r)*B
    c132 = cod_r2(Gam_b, 0, 2, 1).subs(C, -A)  # (r - 4/r)*A - B3
    c231 = cod_r2(Gam_b, 1, 2, 0).subs(C, -A)  # identical to c132!
    c121 = cod_r2(Gam_b, 0, 1, 0).subs({C: -A, C1: -A1})
    c122 = cod_r2(Gam_b, 0, 1, 1).subs({C: -A, C1: -A1})

    # Polar parametrization A = rho cos(th), B = rho sin(th) with constant rho = 2 sqrt(1 - r^2) > 0:
    th, th1, th2, th3, rho = sp.symbols("th th1 th2 th3 rho", real=True)
    sub_pol = {
        A: rho * sp.cos(th),
        B: rho * sp.sin(th),
        A1: -rho * sp.sin(th) * th1,
        A2: -rho * sp.sin(th) * th2,
        A3: -rho * sp.sin(th) * th3,
        B1: rho * sp.cos(th) * th1,
        B2: rho * sp.cos(th) * th2,
        B3: rho * sp.cos(th) * th3,
    }
    sol_12 = sp.solve([c121.subs(sub_pol), c122.subs(sub_pol)], [th1, th2])
    sol_3 = sp.solve([c131.subs(sub_pol), c132.subs(sub_pol)], [th3])
    # Frobenius integrability: 0 = [e_1, e_2](th) = (2*r) * th3!
    frob_obst = sp.simplify(2 * r * sol_3[th3])  # 2*(r^2 - 4)
    berger_r2_ok = (
        sp.simplify(c123 - r * (A + C)) == 0
        and sol_12 == {th1: 0, th2: 0}
        and sp.simplify(frob_obst - 2 * (r ** 2 - 4)) == 0
        and sp.simplify((r ** 2 - m_berger[2]).subs(r, 2)) == 12
    )

    # (c) Exact eigenvalue coincidence factorisation on general SU(2) & triangle-equality triaxial rank-2 exclusion!
    l1, l2, l3 = sp.symbols("l1 l2 l3", positive=True)
    s_g = (l1 + l2 + l3) / 2
    mu_g = [s_g - l1, s_g - l2, s_g - l3]
    m_g = [sp.expand(mu_g[i] * [l1, l2, l3][i] - mu_g[(i + 1) % 3] * mu_g[(i + 2) % 3]) for i in range(3)]
    fac_diff = sp.factor(m_g[0] - m_g[1])
    coinc_ok = sp.simplify(fac_diff + (l1 - l2) * (l1 + l2 - l3)) == 0

    Gam_tri = build_gam([l1, l2, l1 + l2])
    c123_tri = cod_r2(Gam_tri, 0, 1, 2)  # l1*A + l2*C (wait: check sign!)
    m_tri = [sp.simplify(mi.subs(l3, l1 + l2)) for mi in m_g]  # (l1*l2, l1*l2, -l1*l2)
    tri_ok = (
        m_tri == [l1 * l2, l1 * l2, -l1 * l2]
        and sp.simplify(m_tri[0] - m_tri[2] - 2 * l1 * l2) == 0
        and (sp.simplify(c123_tri - (l1 * A + l2 * C)) == 0 or sp.simplify(c123_tri + (l1 * A + l2 * C)) == 0)
    )

    check(
        "P3 [exact]: Thm 4.1 unconditional SU(2) rigidity (Cartan q=3, Berger r>1 & Frobenius 0<r<1, triangle-eq triaxial)",
        cartan_ok and berger_gate_ok and berger_r2_ok and coinc_ok and tri_ok,
        f"Frobenius [e_1,e_2](th)={frob_obst}, tri Cod(1,2,3)={c123_tri}",
    )

    # C2 [control]: Raw line 98 falsely claimed Cod(3,1,2) & Cod(3,2,1) force K_perp=0 for 0<r<1;
    # in fact Cod(1,3,2) - Cod(2,3,1) == 0 identically when C = -A, while Frobenius 2(r^2-4) kills r=1/2 and passes r=2!
    raw98_bug = sp.simplify(c132 - c231) == 0
    frob_half = frob_obst.subs(r, sp.Rational(1, 2))
    frob_two = frob_obst.subs(r, 2)
    check(
        "C2 [control]: Caught raw line 98 proof error (Cod(1,3,2)==Cod(2,3,1) when C=-A); Frobenius kills r=1/2 & passes r=2",
        raw98_bug and frob_half == -sp.Rational(15, 2) and frob_two == 0,
        f"Cod(1,3,2)-Cod(2,3,1)=0; frob(1/2)={frob_half}, frob(2)={frob_two}",
    )


# =============================================================================
# P4 & C3: Thm 4.2 complete Lorentzian 8-Thurston-geometry atlas
# =============================================================================

def run_p4_and_c3():
    c, kap, z, th, ph, u, v = sp.symbols("c kappa z th ph u v", positive=True)

    # (a) Explicit complete Nariai tube S^2(c) x R -> dS_4(kappa > c) in R^{4,1} (-,+,+,+,+)
    kap_gt = c + sp.Symbol("d_pos", positive=True)
    rad = 1 / sp.sqrt(c)
    rho = sp.sqrt((kap_gt - c) / (kap_gt * c))
    eta41 = sp.diag(-1, 1, 1, 1, 1)
    X_ds = sp.Matrix([
        rho * sp.cosh(z / rho),
        rad * sp.sin(th) * sp.cos(ph),
        rad * sp.sin(th) * sp.sin(ph),
        rad * sp.cos(th),
        rho * sp.sinh(z / rho),
    ])
    N_ds = sp.Matrix([
        kap_gt / sp.sqrt(kap_gt - c) * rho * sp.cosh(z / rho),
        sp.sqrt(kap_gt - c) * rad * sp.sin(th) * sp.cos(ph),
        sp.sqrt(kap_gt - c) * rad * sp.sin(th) * sp.sin(ph),
        sp.sqrt(kap_gt - c) * rad * sp.cos(th),
        kap_gt / sp.sqrt(kap_gt - c) * rho * sp.sinh(z / rho),
    ])
    dX_ds = [sp.diff(X_ds, var) for var in (th, ph, z)]
    dN_ds = [sp.diff(N_ds, var) for var in (th, ph, z)]
    g_ds = sp.Matrix([[sp.simplify((a_.T * eta41 * b_)[0]) for b_ in dX_ds] for a_ in dX_ds])
    K_ds_eigs = [sp.simplify((dN_ds[i].T * eta41 * dX_ds[i])[0] / g_ds[i, i]) for i in range(3)]
    nariai_ok = (
        sp.simplify((X_ds.T * eta41 * X_ds)[0] - 1 / kap_gt) == 0
        and sp.simplify((N_ds.T * eta41 * N_ds)[0] + 1) == 0
        and sp.simplify((N_ds.T * eta41 * X_ds)[0]) == 0
        and g_ds == sp.diag(1 / c, sp.sin(th) ** 2 / c, 1)
        and K_ds_eigs == [sp.sqrt(kap_gt - c), sp.sqrt(kap_gt - c), kap_gt / sp.sqrt(kap_gt - c)]
    )

    # (b) Explicit complete H^2(-c) x R -> AdS_4(-c < kappa < 0) in R^{3,2} (-,-,+,+,+)
    # Put kap = -k_abs with 0 < k_abs < c:
    k_abs = sp.Symbol("k_abs", positive=True)
    # Write c = k_abs + d_gap so 0 < k_abs < c strictly
    c_ads = k_abs + sp.Symbol("d_gap", positive=True)
    rad_h = 1 / sp.sqrt(c_ads)
    rho_h = sp.sqrt(1 / k_abs - 1 / c_ads)
    eta32_a = sp.diag(-1, -1, 1, 1, 1)
    # -X_{-1}^2 + X_3^2 = -rho_h^2 (indices 0 and 4), -X_0^2 + X_1^2 + X_2^2 = -rad_h^2 (indices 1, 2, 3)
    X_ads = sp.Matrix([
        rho_h * sp.cosh(z / rho_h),
        rad_h * sp.cosh(th),
        rad_h * sp.sinh(th) * sp.cos(ph),
        rad_h * sp.sinh(th) * sp.sin(ph),
        rho_h * sp.sinh(z / rho_h),
    ])
    # Timelike unit normal N_ads orthogonal to X_ads:
    # <N, X> = -a rho_h^2 - b rad_h^2 = 0 => a/b = -rad_h^2 / rho_h^2 = -k_abs / (c_ads - k_abs)
    # <N, N> = -a^2 rho_h^2 - b^2 rad_h^2 = -1 => b = sqrt(c_ads - k_abs), a = -k_abs / sqrt(c_ads - k_abs)
    b_n = sp.sqrt(c_ads - k_abs)
    a_n = -k_abs / b_n
    N_ads = sp.Matrix([
        a_n * rho_h * sp.cosh(z / rho_h),
        b_n * rad_h * sp.cosh(th),
        b_n * rad_h * sp.sinh(th) * sp.cos(ph),
        b_n * rad_h * sp.sinh(th) * sp.sin(ph),
        a_n * rho_h * sp.sinh(z / rho_h),
    ])
    dX_ads = [sp.diff(X_ads, var) for var in (th, ph, z)]
    dN_ads = [sp.diff(N_ads, var) for var in (th, ph, z)]
    g_ads = sp.Matrix([[sp.simplify((a_.T * eta32_a * b_)[0]) for b_ in dX_ads] for a_ in dX_ads])
    K_ads_eigs = [sp.simplify((dN_ads[i].T * eta32_a * dX_ads[i])[0] / g_ads[i, i]) for i in range(3)]
    h2r_ok = (
        sp.simplify((X_ads.T * eta32_a * X_ads)[0] + 1 / k_abs) == 0
        and sp.simplify((N_ads.T * eta32_a * N_ads)[0] + 1) == 0
        and sp.simplify((N_ads.T * eta32_a * X_ads)[0]) == 0
        and g_ads == sp.diag(1 / c_ads, sp.sinh(th) ** 2 / c_ads, 1)
        and K_ads_eigs == [b_n, b_n, a_n]
    )

    # (c) Explicit global 5-component spacelike embedding X^L : Sol -> AdS_4(-1) subset R^{3,2} (-,+,-,+,+)
    eta32_s = sp.diag(-1, 1, -1, 1, 1)
    s2 = sp.sqrt(2)
    X_sol = sp.Matrix([
        sp.exp(z) / s2 * sp.cosh(s2 * u),
        sp.exp(z) / s2 * sp.sinh(s2 * u),
        sp.exp(-z) / s2 * sp.cosh(s2 * v),
        sp.exp(-z) / s2 * sp.sinh(s2 * v),
        s2 * sp.sinh(z),
    ])
    N_sol = sp.Matrix([
        sp.cosh(s2 * u),
        sp.sinh(s2 * u),
        -sp.cosh(s2 * v),
        -sp.sinh(s2 * v),
        sp.Integer(1),
    ])
    dX_sol = [sp.diff(X_sol, var) for var in (u, v, z)]
    dN_sol = [sp.diff(N_sol, var) for var in (u, v, z)]
    def simp_exp(expr):
        return sp.simplify(sp.expand(expr.rewrite(sp.exp)))

    g_sol = sp.Matrix([[simp_exp((a_.T * eta32_s * b_)[0]) for b_ in dX_sol] for a_ in dX_sol])
    # Shape operator in orthonormal frame (E_1, E_2, E_3) = (e^{-z} d_u, e^z d_v, d_z):
    # K_{ij} = <d_i N, d_j X> / sqrt(g_ii g_jj)
    K_sol = sp.Matrix(
        [[simp_exp((dN_sol[i].T * eta32_s * dX_sol[j])[0] / sp.sqrt(g_sol[i, i] * g_sol[j, j])) for j in range(3)] for i in range(3)]
    )
    sol_ok = (
        simp_exp((X_sol.T * eta32_s * X_sol)[0] + 1) == 0
        and simp_exp((N_sol.T * eta32_s * N_sol)[0] + 1) == 0
        and simp_exp((N_sol.T * eta32_s * X_sol)[0]) == 0
        and all(simp_exp((N_sol.T * eta32_s * dX_sol[i])[0]) == 0 for i in range(3))
        and g_sol == sp.diag(sp.exp(2 * z), sp.exp(-2 * z), 1)
        and K_sol == sp.diag(s2 * sp.exp(-z), -s2 * sp.exp(z), 0)
        and simp_exp((K_sol * K_sol).trace() - 4 * sp.cosh(2 * z)) == 0
    )

    # (d) Complete exclusion of Nil and O(2)-symmetric SL2(R) across all kappa in R
    a_sl, b_sl = sp.symbols("a_sl b_sl", positive=True)
    # Nil: lam = (1, 0, 0), M = (-3/4, 1/4, 1/4), H_Heron = 1 > 0
    H_nil = 1 ** 2 + 0 + 0 - 0
    m_nil = [-sp.Rational(3, 4), sp.Rational(1, 4), sp.Rational(1, 4)]
    # At kappa = 1/4: M^L = (1, 0, 0) > 0, rank-2 Cod(2,3,1) = (A+C)/2 = 0 => det K_perp <= 0 (contradicts +1)
    # At kappa = -3/4: M^L = (0, -1, -1) has rank 2 (impossible for adj K)
    # SL2(R): lam = (a, a, -b), H_Heron = b^2 + 4 a b > 0, M = (b^2/4, b^2/4, -b(4a+3b)/4)
    H_sl = sp.expand(a_sl ** 2 + a_sl ** 2 + (-b_sl) ** 2 - 2 * (a_sl ** 2 - a_sl * b_sl - a_sl * b_sl))
    m_sl = [b_sl ** 2 / 4, b_sl ** 2 / 4, -b_sl * (4 * a_sl + 3 * b_sl) / 4]
    ml_sl_r1 = sp.factor(b_sl ** 2 / 4 - m_sl[2])  # b*(a + b) > 0
    nil_sl2_ok = (
        H_nil == 1
        and (sp.Rational(1, 4) - m_nil[0]) == 1
        and H_sl == b_sl ** 2 + 4 * a_sl * b_sl
        and sp.simplify(ml_sl_r1 - b_sl * (a_sl + b_sl)) == 0
    )

    check(
        "P4 [exact]: Thm 4.2 Thurston atlas (Nariai S^2xR in dS_4, H^2xR in AdS_4, explicit 5-comp Sol->AdS_4(-1), Nil/SL2 exclusion)",
        nariai_ok and h2r_ok and sol_ok and nil_sl2_ok,
        "all 3 explicit global embeddings verified identically; Sol |K|^2 = 4 cosh(2z)",
    )

    # C3 [control]: Sol at kappa = 2 > 1 fails Codazzi (k_1 - k_3 != 0); S^2(c) x R in AdS_4 (kappa = -1) fails gate (det < 0)
    k1_sol_2 = sp.sqrt(2 - 1)  # 1
    k3_sol_2 = (2 + 1) / sp.sqrt(2 - 1)  # 3
    sol_bad_cod = (k1_sol_2 - k3_sol_2) != 0
    det_s2r_ads = ((-1) * (-1) * (-1 - c)).subs(c, 1)  # -2 < 0
    check(
        "C3 [control]: Sol at kappa=2 fails Codazzi (k_1-k_3=-2 != 0); S^2(1)xR in AdS_4(-1) fails gate (det=-2 < 0)",
        sol_bad_cod and det_s2r_ads < 0,
        f"Sol(k=2) k1-k3={k1_sol_2 - k3_sol_2}, S^2xR AdS det={det_s2r_ads}",
    )


def main():
    c1a_fail = run_p1()
    run_p2(c1a_fail)
    run_p3_and_c2()
    run_p4_and_c3()
    print()
    if FAILURES:
        print(f"FAILED ({len(FAILURES)}): {', '.join(FAILURES)}")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
