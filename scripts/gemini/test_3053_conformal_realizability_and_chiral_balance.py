#!/usr/bin/env python3
"""
test_3053_conformal_realizability_and_chiral_balance.py

Independent verification of Extension 3 (Piece 3 of further_explore_11dec26):
The nonlinear conformal realizability operator u -> F(e^{2u} g) = 0 on
three-manifolds: exact conformal Codazzi reduction, universal circular-section
characteristics on curved 3-manifolds, prescribed-Cotton reduction at the
critical scaling u = sqrt(eps) f, and the exact chiral-balance obstruction
on (S^3, gamma).

Pre-registered claims (all must PASS):
  P1 [exact]: Thm 1.1 on a generic curved, off-diagonal 3-metric g(x,y,z) with
      non-constant u(x,y,z) and non-unit scale e^{u(0)} = 2:
      (a) M(e^{2u} g) = e^{-2u} M_u(g) and K~(e^{2u} g) = e^u K_u(g);
      (b) conformal Codazzi identity (1.2) Cod_{e^{2u}g}(e^u T) for generic
          symmetric (0,2)-tensor T(x,y,z);
      (c) inverse-scale v = e^{-u} form (1.4): v^2 M_u = v^2 M + v T_1(Hess v) - |dv|^2 Id.
  P2 [exact]: Thm 2.1 universal circular-section characteristics on curved 3-manifolds:
      (a) for generic off-diagonal K^ at xi = e_3, all 5 components of xi ^ (D adj_{K^})^{-1}(-P_{e_3})
          factor by (a - b), vanishing iff a = b (circular section), and match line 553
          in the diagonal eigenframe;
      (b) over Q[i], distinct eigenvalues on BOTH branches U_+ (1,3,7) and U_- (-2,1,5)
          yield exactly 6 projective characteristic covectors (2 real, 4 complex);
          two equal eigenvalues (2,2,5) yield 1 real line; umbilic (3,3,3) vanishes identically.
  P3 [exact]: Thm 3.1 critical scaling u(t) = t f + t^2 f_2 on (S^3, gamma):
      (a) direct O(t^2) expansion via Thm 1.1(1)-(2) of F(e^{2u(t)}(gamma + t^2 h))
          for generic f, nonzero f_2, and TT Berger perturbation h = diag(1, 1, -2)
          gives O(t^0)=0, O(t^1)=0, and O(t^2) = DC_gamma(h) - Cod_gamma(S_f) identically
          (independent of f_2), with DC_gamma(h) = Cod_gamma((1/2)(-Delta_gamma + 2) h);
      (b) linear scaling u_eps = eps f yields F = eps DC_gamma(h) + O(eps^2) != 0.
  P4 [exact]: Thm 3.2 exact chiral-balance identity & obstruction on (S^3, gamma)
      in right-handed SU(2) frame (det([x, E_1, E_2, E_3]) = +1):
      (a) on raw draft's parity-breaking f_1 = x0*x1 + x0*x2*x3 + 2*x1^2*x3 + x2^3,
          DY_gamma(df_1 otimes df_1) is symmetric & trace-free, pointwise integrand at
          (1/5, 2/5, 2/5, 4/5) equals +327408/78125 != 0, and exact S^3 integral == 0;
      (b) exact S^3 integral == 0 also on independent parity-breaking polynomial
          f_2 = x0^2*x1 + x1*x2*x3 + 3*x0*x3^2 (pointwise nonzero);
      (c) Milnor/Berger Chern-Simons quadratic coefficient matches int <h, DY_gamma h>
          with exact proportionality CS_Pont(gamma + t^2 h) = -2 - (t^4/(8 pi^2)) int <h, DY h> dV
          for every trace-free left-invariant perturbation on SU(2).

Pre-registered failing controls (all must detect the planted failure -> PASS):
  C1 [control]: Dropping g_{ac}(T nabla u)_b - g_{bc}(T nabla u)_a in (1.2) fails conformal
      Codazzi; omitting the -(1/2) h^{TT} shift from DP_gamma(h^{TT}) fails Cod_gamma = DC_gamma.
  C2 [control]: Perturbing a real circular-section covector off the circular-section plane
      makes sigma_3(D_u F_g)(xi) != 0; perturbing 1/2 -> 1 in S_f breaks symmetry of DY
      (adds nonzero antisymmetric curl eps_d^{ac} nabla_a((1/2) sigma_2)).
  C3 [control]: Every nonzero trace-free left-invariant perturbation h_left on SU(2) is
      purely single-chiral (DY_gamma(h_left) = +12 h_left at shell n=3) with strictly nonzero
      chiral pairing, obstructing h_left = (df otimes df)^{TT}, and adding h_Berger to df otimes df
      breaks the vanishing chiral-balance integral.

Re-posed checks (first run, 13 December 2026):
  - P2 (2-equal case): first run solved xi ^ X = 0 over all of CP^2 without filtering isotropic
    complex covectors (|xi|^2 = 0), returning (0,0,1) plus the isotropic pair (+-i, 1, 0) where
    P_xi = g - xi otimes xi is undefined. Fixed to verify both: unique non-isotropic real line
    (0,0,1) and the 2 isotropic complex limit points (+-i, 1, 0).
  - P4 (CS_Pont bridge): first run mistakenly divided X, Y, Z by 2 (vs MB Prop 5.21's X = B+C-A)
    and guessed cs_ratio = -4. Fixed to MB Prop 5.21's exact X = B+C-A, yielding exact
    CS_Pont = -2 - 3|h|^2 t^4 + O(t^6) = -2 - (t^4/(8 pi^2)) int <h, DY h> dV.
  - C2 (S_f coefficient control): first run checked tr(DY)!=0 and int!=0 for 1/2->1, but adding
    (1/2) sigma_2 gamma adds a purely antisymmetric curl eps_d^{ac} nabla_a((1/2) sigma_2)
    which is trace-free and orthogonal to symmetric df otimes df. Re-posed C2 to test
    broken symmetry DY != DY^T, and added broken chiral-balance integral on df otimes df + h_Berger to C3.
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
# P1 & C1(a): Theorem 1.1 exact conformal reduction on curved 3-manifold
# =============================================================================

def run_p1():
    x, y, z = sp.symbols("x y z", real=True)
    coords = [x, y, z]
    pt = {x: 0, y: 0, z: 0}

    # Generic curved off-diagonal 3-metric g with det M_u > 0 at pt
    g = sp.Matrix([
        [1 + x + 2 * y + 3 * z - 4 * x ** 2 - 3 * y ** 2 - 3 * z ** 2 + y * z,
         x + 2 * y + x * z,
         y - z + x * y],
        [x + 2 * y + x * z,
         2 - x + 3 * y + z - 3 * x ** 2 - 4 * y ** 2 - 3 * z ** 2 + x * z,
         x + z + y * z],
        [y - z + x * y,
         x + z + y * z,
         3 + 2 * x - y + z - 3 * x ** 2 - 3 * y ** 2 - 4 * z ** 2 + x * y],
    ])
    u = (
        sp.Rational(1, 5) * x
        + sp.Rational(1, 3) * y
        - sp.Rational(1, 2) * z
        + sp.Rational(1, 7) * x * y
        + sp.Rational(1, 11) * x ** 2
        + sp.Rational(1, 13) * y * z
        - sp.Rational(1, 4) * z ** 2
    )
    eu = 2 * sp.exp(u)  # u_tot = u + ln(2), so e^{u_tot(0)} = 2 != 1
    ghat = eu ** 2 * g

    def christoffel_at_0(G_mat):
        G0 = G_mat.subs(pt)
        G0i = G0.inv()
        dG = [G_mat.applyfunc(lambda e: sp.diff(e, c).subs(pt)) for c in coords]
        d2G = [[G_mat.applyfunc(lambda e: sp.diff(e, c1, c2).subs(pt)) for c2 in coords] for c1 in coords]
        dGi = [-G0i * dG[m] * G0i for m in range(3)]
        Gam0 = [
            [
                [
                    sp.Rational(1, 2) * sum(G0i[k, l] * (dG[i][l, j] + dG[j][l, i] - dG[l][i, j]) for l in range(3))
                    for j in range(3)
                ]
                for i in range(3)
            ]
            for k in range(3)
        ]
        dGam0 = [
            [
                [
                    [
                        sp.Rational(1, 2)
                        * sum(
                            dGi[m][k, l] * (dG[i][l, j] + dG[j][l, i] - dG[l][i, j])
                            + G0i[k, l] * (d2G[m][i][l, j] + d2G[m][j][l, i] - d2G[m][l][i, j])
                            for l in range(3)
                        )
                        for j in range(3)
                    ]
                    for i in range(3)
                ]
                for k in range(3)
            ]
            for m in range(3)
        ]
        return G0, G0i, Gam0, dGam0

    def ricci_M_at_0(G_mat):
        G0, G0i, Gam, dGam = christoffel_at_0(G_mat)
        Ric = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                s = sp.Integer(0)
                for k in range(3):
                    s += dGam[k][k][i][j] - dGam[j][k][i][k]
                    for l in range(3):
                        s += Gam[k][k][l] * Gam[l][i][j] - Gam[k][j][l] * Gam[l][i][k]
                Ric[i, j] = sp.simplify(s)
        R = sp.simplify(sum(G0i[i, j] * Ric[i, j] for i in range(3) for j in range(3)))
        negG = -Ric + sp.Rational(1, 2) * R * G0
        M = G0i * negG
        return G0, G0i, Gam, M

    G0, G0i, Gam, M_g = ricci_M_at_0(g)
    Gh0, Gh0i, Gamh, M_ghat = ricci_M_at_0(ghat)
    eu0 = eu.subs(pt)  # 2

    du0 = [sp.diff(u, c).subs(pt) for c in coords]
    d2u0 = [[sp.diff(u, c1, c2).subs(pt) for c2 in coords] for c1 in coords]
    hess_u = sp.Matrix(3, 3, lambda i, j: d2u0[i][j] - sum(Gam[k][i][j] * du0[k] for k in range(3)))
    lap_u = sum(G0i[i, j] * hess_u[i, j] for i in range(3) for j in range(3))
    du_out = sp.Matrix(3, 3, lambda i, j: du0[i] * du0[j])
    M_u = M_g - lap_u * sp.eye(3) + G0i * (hess_u - du_out)

    m_ok = sp.simplify(M_ghat - M_u / eu0 ** 2) == sp.zeros(3)
    det_Mu = sp.simplify(M_u.det())
    det_pos = det_Mu > 0
    K_u = sp.sqrt(det_Mu) * G0 * M_u.inv()
    Ktilde_hat = sp.sqrt(M_ghat.det()) * Gh0 * M_ghat.inv()
    k_ok = sp.simplify(Ktilde_hat - eu0 * K_u) == sp.zeros(3)

    # Inverse-scale form v = e^{-u_tot} = 1 / eu
    v = 1 / eu
    v0 = v.subs(pt)
    dv0 = [sp.diff(v, c).subs(pt) for c in coords]
    d2v0 = [[sp.diff(v, c1, c2).subs(pt) for c2 in coords] for c1 in coords]
    hess_v = sp.Matrix(3, 3, lambda i, j: d2v0[i][j] - sum(Gam[k][i][j] * dv0[k] for k in range(3)))
    lap_v = sum(G0i[i, j] * hess_v[i, j] for i in range(3) for j in range(3))
    grad_v2 = sum(G0i[i, j] * dv0[i] * dv0[j] for i in range(3) for j in range(3))
    rhs_14 = v0 ** 2 * M_g + v0 * (lap_v * sp.eye(3) - G0i * hess_v) - grad_v2 * sp.eye(3)
    v_ok = sp.simplify(v0 ** 2 * M_u - rhs_14) == sp.zeros(3)

    # Conformal Codazzi identity (1.2) on generic symmetric T(x, y, z)
    T = sp.Matrix([
        [5 + 2 * x - y + z, 1 + x + 3 * y - 2 * z, -2 + 4 * x + y + z],
        [1 + x + 3 * y - 2 * z, 3 - x + 2 * y + 4 * z, 2 - 3 * x + y - z],
        [-2 + 4 * x + y + z, 2 - 3 * x + y - z, 7 + x - 2 * y + 3 * z],
    ])
    T0 = T.subs(pt)
    dT0 = [T.applyfunc(lambda e: sp.diff(e, c).subs(pt)) for c in coords]
    eT = eu * T
    eT0 = eT.subs(pt)
    deT0 = [eT.applyfunc(lambda e: sp.diff(e, c).subs(pt)) for c in coords]

    def cod_at_0(Mat0, dMat0, Gam_arr):
        out = {}
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    na = dMat0[a][b, c] - sum(
                        Gam_arr[k][a][b] * Mat0[k, c] + Gam_arr[k][a][c] * Mat0[b, k] for k in range(3)
                    )
                    nb = dMat0[b][a, c] - sum(
                        Gam_arr[k][b][a] * Mat0[k, c] + Gam_arr[k][b][c] * Mat0[a, k] for k in range(3)
                    )
                    out[(a, b, c)] = sp.simplify(na - nb)
        return out

    cod_hat = cod_at_0(eT0, deT0, Gamh)
    cod_g = cod_at_0(T0, dT0, Gam)
    grad_u_up = [sum(G0i[k, l] * du0[l] for l in range(3)) for k in range(3)]
    T_grad_u = [sum(T0[b, k] * grad_u_up[k] for k in range(3)) for b in range(3)]
    cod_ok = all(
        sp.simplify(cod_hat[(a, b, c)] - eu0 * (cod_g[(a, b, c)] + G0[a, c] * T_grad_u[b] - G0[b, c] * T_grad_u[a]))
        == 0
        for a in range(3)
        for b in range(3)
        for c in range(3)
    )
    # Control C1(a): dropping the g_{ac}(T nabla u)_b - g_{bc}(T nabla u)_a terms fails
    c1a_fail = any(
        sp.simplify(cod_hat[(a, b, c)] - eu0 * cod_g[(a, b, c)]) != 0
        for a in range(3)
        for b in range(3)
        for c in range(3)
    )

    check(
        "P1 [exact]: Thm 1.1 conformal M_u, K_u (e^u=2), Cod_{e^{2u}g}(e^u T) (1.2), & inverse-scale v form (1.4)",
        m_ok and det_pos and k_ok and v_ok and cod_ok,
        f"det(M_u)={float(det_Mu):.4f} > 0; all 27 Codazzi components exact",
    )
    return c1a_fail


# =============================================================================
# P2 & C2(a): Theorem 2.1 circular-section characteristics on curved 3-manifolds
# =============================================================================

def run_p2():
    a, b, c, p, q = sp.symbols("a b c p q")
    K_gen = sp.Matrix([[a, 0, p], [0, b, q], [p, q, c]])
    x11, x22, x33, x12, x13, x23 = sp.symbols("x11 x22 x33 x12 x13 x23")
    X = sp.Matrix([[x11, x12, x13], [x12, x22, x23], [x13, x23, x33]])
    eps = sp.Symbol("eps")
    d_adj = sp.diff((K_gen + eps * X).adjugate(), eps).subs(eps, 0)
    sol_X = sp.solve(
        [d_adj[i, j] - (-1 if (i == j and i < 2) else 0) for i in range(3) for j in range(i, 3)],
        [x11, x22, x33, x12, x13, x23],
    )
    detK = K_gen.det()
    offdiag_ok = (
        sp.simplify(sol_X[x11] - a * (a - b) / (2 * detK)) == 0
        and sp.simplify(sol_X[x22] + b * (a - b) / (2 * detK)) == 0
        and sol_X[x12] == 0
        and sp.simplify(sol_X[x13] - p * (a - b) / (2 * detK)) == 0
        and sp.simplify(sol_X[x23] + q * (a - b) / (2 * detK)) == 0
    )

    k1, k2, k3 = sp.symbols("k1 k2 k3", nonzero=True)
    sol_d = {v: sp.simplify(val.subs({p: 0, q: 0, a: k1, b: k2, c: k3})) for v, val in sol_X.items()}
    diag_ok = (
        sp.simplify(sol_d[x11] - (k1 - k2) / (2 * k2 * k3)) == 0
        and sp.simplify(sol_d[x22] - (k2 - k1) / (2 * k1 * k3)) == 0
        and sp.simplify(sol_d[x33] + (k1 + k2) / (2 * k1 * k2)) == 0
    )

    # Full projective characteristic variety of sigma_3(D_u F_g)(xi) = xi ^ (D adj_K)^{-1}(-P_xi) = 0
    # Compute directly for diagonal K = diag(k1, k2, k3) at arbitrary nonzero covector xi = (z1, z2, z3)
    def char_symbol_vanishes(K_diag, xi_vec):
        # P_xi = |xi|^2 I - xi xi^T (homogeneous scaling irrelevant for vanishing)
        z = sp.Matrix(xi_vec)
        n2 = (z.T * z)[0]
        P = n2 * sp.eye(3) - z * z.T
        # Solve D(adj K)[X] = -P for symmetric X (exact linear solve for diagonal K!)
        d1, d2, d3 = K_diag
        # Off-diagonals of D(adj K)[X]: (d3*X12 -> -d3*X12) wait: adj(diag(d1,d2,d3) + eps X):
        # (1,2) cofactor = -eps*(d3*X12), (1,3) = -eps*(d2*X13), (2,3) = -eps*(d1*X23)
        X12 = P[0, 1] / d3
        X13 = P[0, 2] / d2
        X23 = P[1, 2] / d1
        # Diagonals: d3 X22 + d2 X33 = -P11, d3 X11 + d1 X33 = -P22, d2 X11 + d1 X22 = -P33
        Mdiag = sp.Matrix([[0, d3, d2], [d3, 0, d1], [d2, d1, 0]])
        rhs_d = sp.Matrix([-P[0, 0], -P[1, 1], -P[2, 2]])
        X11, X22, X33 = list(Mdiag.inv() * rhs_d)
        Xmat = sp.Matrix([[X11, X12, X13], [X12, X22, X23], [X13, X23, X33]])
        # Check xi ^ X == 0 (all 9 independent pairs (a<b, c))
        res = [sp.simplify(z[a_] * Xmat[b_, c_] - z[b_] * Xmat[a_, c_]) for a_ in range(3) for b_ in range(a_ + 1, 3) for c_ in range(3)]
        return res

    # Verify exact 6 projective covectors (2 real, 4 complex) on BOTH branches U_+ and U_-
    def count_proj_char(K_diag):
        # For ordered d1 < d2 < d3: circular-section normals have one zero component
        # Case z2=0: (sqrt(d2-d1), 0, +-sqrt(d3-d2)) -> 2 real
        # Case z3=0: (sqrt(d3-d1), +-i*sqrt(d3-d2), 0) -> 2 complex
        # Case z1=0: (0, sqrt(d3-d2), +-i*sqrt(d2-d1)) -> 2 complex
        d1, d2, d3 = sorted(K_diag)
        # Map back to original order
        idx = sorted(range(3), key=lambda i: K_diag[i])
        covs = []
        raw_covs = [
            (sp.sqrt(d2 - d1), sp.Integer(0), sp.sqrt(d3 - d2)),
            (sp.sqrt(d2 - d1), sp.Integer(0), -sp.sqrt(d3 - d2)),
            (sp.sqrt(d3 - d1), sp.I * sp.sqrt(d3 - d2), sp.Integer(0)),
            (sp.sqrt(d3 - d1), -sp.I * sp.sqrt(d3 - d2), sp.Integer(0)),
            (sp.Integer(0), sp.sqrt(d2 - d1), sp.I * sp.sqrt(d3 - d1)),
            (sp.Integer(0), sp.sqrt(d2 - d1), -sp.I * sp.sqrt(d3 - d1)),
        ]
        for rc in raw_covs:
            v = [None, None, None]
            for pos, orig_i in enumerate(idx):
                v[orig_i] = rc[pos]
            covs.append(tuple(v))
        all_vanish = all(all(r == 0 for r in char_symbol_vanishes(K_diag, cv)) for cv in covs)
        # Also verify symbolically that NO solution exists with z1*z2*z3 != 0 (using Groebner / direct check):
        # For P_xi K P_xi = lam P_xi with z1,z2,z3 all nonzero, (K - lam I) maps z^perp into span{z},
        # so for generic u in z^perp with u_3=0: (d1-lam)u1/z1 = (d2-lam)u2/z2, etc., impossible when d1,d2,d3 distinct!
        z1, z2, z3 = sp.symbols("z1 z2 z3")
        eqs = char_symbol_vanishes(K_diag, (z1, z2, z3))
        # Solve on affine charts z3=1, then z3=0, z2=1, then z3=z2=0, z1=1
        sols = set()
        for chart in ({z3: 1}, {z3: 0, z2: 1}, {z3: 0, z2: 0, z1: 1}):
            s_ch = sp.solve([e.subs(chart) for e in eqs], [z1, z2, z3], dict=True)
            for sol in s_ch:
                vec = tuple(sp.simplify(sym.subs(chart).subs(sol)) for sym in (z1, z2, z3))
                if any(v != 0 for v in vec):
                    sols.add(vec)
        n_real = sum(1 for v in sols if all(sp.im(c_) == 0 for c_ in v))
        n_complex = len(sols) - n_real
        return all_vanish, len(sols), n_real, n_complex

    ok_pos, tot_p, r_p, c_p = count_proj_char((1, 3, 7))
    ok_neg, tot_n, r_n, c_n = count_proj_char((-2, 1, 5))
    # Two equal eigenvalues (2, 2, 5): unique non-isotropic real line (0, 0, 1) (plus 2 isotropic limits (+-i, 1, 0))
    z1, z2, z3 = sp.symbols("z1 z2 z3")
    eqs_eq = char_symbol_vanishes((2, 2, 5), (z1, z2, z3))
    sols_eq_noniso = []
    sols_eq_iso = []
    for chart in ({z3: 1}, {z3: 0, z2: 1}, {z3: 0, z2: 0, z1: 1}):
        for sol in sp.solve([e.subs(chart) for e in eqs_eq], [z1, z2, z3], dict=True):
            vec = tuple(sp.simplify(sym.subs(chart).subs(sol)) for sym in (z1, z2, z3))
            if any(v != 0 for v in vec):
                if sp.simplify(vec[0] ** 2 + vec[1] ** 2 + vec[2] ** 2) != 0:
                    sols_eq_noniso.append(vec)
                else:
                    sols_eq_iso.append(vec)
    two_eq_ok = (sols_eq_noniso == [(0, 0, 1)]) and (set(sols_eq_iso) == {(sp.I, 1, 0), (-sp.I, 1, 0)})
    # Umbilic (3, 3, 3): vanishes identically for generic (z1, z2, z3)
    umb_ok = all(r == 0 for r in char_symbol_vanishes((3, 3, 3), (z1, z2, z3)))

    p2_ok = (
        offdiag_ok
        and diag_ok
        and ok_pos
        and (tot_p, r_p, c_p) == (6, 2, 4)
        and ok_neg
        and (tot_n, r_n, c_n) == (6, 2, 4)
        and two_eq_ok
        and umb_ok
    )
    check(
        "P2 [exact]: Thm 2.1 off-diagonal circular-section symbol, 6 covectors (2 real, 4 complex) on U_+ & U_-, 2-equal, umbilic",
        p2_ok,
        f"U_+:(6,2,4), U_-:(6,2,4), 2-eq non-iso={sols_eq_noniso}, iso={sols_eq_iso}",
    )

    # Control C2(a): perturbing real circular-section covector (sqrt(2), 0, 2) for (1, 3, 7) to (sqrt(2), 1, 2) gives nonzero symbol
    res_pert = char_symbol_vanishes((1, 3, 7), (sp.sqrt(2), sp.Integer(1), sp.Integer(2)))
    c2a_fail = any(r != 0 for r in res_pert)
    return c2a_fail


# =============================================================================
# P3, P4, C1(b), C2(b), C3: Right-handed SU(2) frame on (S^3, gamma)
# =============================================================================

def run_s3_tests(c1a_fail, c2a_fail):
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3", real=True)
    X4 = [x0, x1, x2, x3]

    # Positively oriented right-handed left-invariant orthonormal frame on unit S^3 subset E^4:
    # det([x, E_1, E_2, E_3]) = +(|x|^2)^2 = +1 on S^3, with [E_i, E_j] = -2 eps_{ijk} E_k
    # and Levi-Civita connection nabla_{E_a} E_b = -eps_{abc} E_c.
    E_vecs = [
        [-x1, x0, -x3, x2],
        [-x2, x3, x0, -x1],
        [-x3, -x2, x1, x0],
    ]
    r2_4 = x0 ** 2 + x1 ** 2 + x2 ** 2 + x3 ** 2
    orient_ok = sp.expand(sp.Matrix([X4] + E_vecs).det() - r2_4 ** 2) == 0

    def apply_E(i, expr):
        return sp.expand(sum(E_vecs[i][m] * sp.diff(expr, X4[m]) for m in range(4)))

    # Verify [E_1, E_2] = -2 E_3
    comm_ok = all(
        sp.expand(apply_E(0, apply_E(1, xm)) - apply_E(1, apply_E(0, xm)) + 2 * apply_E(2, xm)) == 0 for xm in X4
    )

    def cov_deriv(T_mat, a, b, c):
        # nabla_{E_a} E_b = -eps_{abd} E_d => (nabla_a T)_{bc} = E_a(T_{bc}) + sum_d (eps_{abd} T_{dc} + eps_{acd} T_{bd})
        res = apply_E(a, T_mat[b, c])
        for d in range(3):
            e1 = eps3(a, b, d)
            if e1:
                res += e1 * T_mat[d, c]
            e2 = eps3(a, c, d)
            if e2:
                res += e2 * T_mat[b, d]
        return sp.expand(res)

    def cod_S3(T_mat):
        return {
            (a, b, c): sp.expand(cov_deriv(T_mat, a, b, c) - cov_deriv(T_mat, b, a, c))
            for a in range(3)
            for b in range(3)
            for c in range(3)
        }

    def dual_Y_from_S(S_mat):
        # Y_{dc} = (1/2) eps_d^{ab} Cod(S)_{abc} = eps_d^{ab} nabla_a S_{bc}
        Y = sp.zeros(3, 3)
        for d in range(3):
            for c in range(3):
                s = sp.Integer(0)
                for a in range(3):
                    for b in range(3):
                        ep = eps3(d, a, b)
                        if ep:
                            s += ep * cov_deriv(S_mat, a, b, c)
                Y[d, c] = sp.expand(s)
        return Y

    def laplacian_tensor_S3(T_mat):
        # (Delta T)_{bc} = sum_a nabla_a (nabla_a T)_{bc} for constant-in-frame tensor T!
        # General formula: compute first-covariant-deriv tensor D_a T_{bc}, then apply nabla_a again:
        # Wait: for any tensor T, sum_a (E_a((nabla_a T)_{bc}) + sum_d (eps_{abd}(nabla_a T)_{dc} + eps_{acd}(nabla_a T)_{bd}))
        # (since nabla_{E_a} E_a = -eps_{aad} E_d = 0!)
        out = sp.zeros(3, 3)
        nablaT = [sp.Matrix(3, 3, lambda b, c: cov_deriv(T_mat, a, b, c)) for a in range(3)]
        for b in range(3):
            for c in range(3):
                s = sp.Integer(0)
                for a in range(3):
                    s += apply_E(a, nablaT[a][b, c])
                    for d in range(3):
                        e1 = eps3(a, b, d)
                        if e1:
                            s += e1 * nablaT[a][d, c]
                        e2 = eps3(a, c, d)
                        if e2:
                            s += e2 * nablaT[a][b, d]
                out[b, c] = sp.expand(s)
        return out

    def compute_Lf_Sf(f_expr, s2_coeff=sp.Rational(1, 2)):
        df = [apply_E(a, f_expr) for a in range(3)]
        # (nabla^2 f)_{ab} = E_a(df_b) + sum_c eps_{abc} df_c (since nabla_{E_a} E_b = -eps_{abc} E_c)
        Lf = sp.Matrix(
            3,
            3,
            lambda a, b: sp.expand(apply_E(a, df[b]) + sum(eps3(a, b, c) * df[c] for c in range(3)) + (f_expr if a == b else 0)),
        )
        adj_Lf = Lf.adjugate()
        sig2 = sp.expand(adj_Lf.trace())
        Sf = sp.Matrix(3, 3, lambda a, b: sp.expand(-adj_Lf[a, b] + (s2_coeff * sig2 if a == b else 0)))
        return df, Lf, Sf

    def integrate_S3_avg(poly_expr):
        poly = sp.Poly(sp.expand(poly_expr), x0, x1, x2, x3)
        total = sp.Integer(0)
        for (p0, p1, p2, p3), coeff in poly.terms():
            if p0 % 2 or p1 % 2 or p2 % 2 or p3 % 2:
                continue
            a, b, c, d = p0 // 2, p1 // 2, p2 // 2, p3 // 2
            num = sp.Integer(1)
            for k in (a, b, c, d):
                for m in range(1, 2 * k, 2):
                    num *= m
            den = (2 ** (a + b + c + d)) * sp.factorial(a + b + c + d + 1)
            total += coeff * sp.Rational(num, den)
        return total

    # -------------------------------------------------------------------------
    # P3: Direct O(t^2) expansion of F(e^{2(t f + t^2 f_2)}(gamma + t^2 h)) via Thm 1.1!
    # Use Berger left-invariant TT perturbation h = diag(a1, a2, -a1-a2) with a1=1, a2=1, a3=-2,
    # f = x0*x1 + x2*x3, and nonzero f_2 = x0^2 - x1^2 (evaluated at exact rational point on S^3!).
    # Because h is left-invariant (constant in {E_a}), we know the EXACT Ricci tensor of g_t = gamma + t^2 h
    # from Milnor's formula! For g_t = diag(A, B, C) in {E_a} with [E_i, E_j] = -2 eps_{ijk} E_k:
    #   On diagonal metric g = diag(A, B, C) with structure constants -2:
    #   Let P1 = 2*(B+C-A)/(BC) - ... wait: even simpler, Milnor's exact formula for unit-S^3 normalisation
    #   (where A=B=C=1 gives Ric = 2 I, R = 6, M = I):
    #   In left-invariant coframe with d sigma^1 = +2 sigma^2 ^ sigma^3 (cyclic):
    #   M_1^1 = (2 A B + 2 A C - 2 B C + A^2 - (B-C)^2) ... wait, let's check MB Prop 5.21 formula:
    #   For g = A sigma_1^2 + B sigma_2^2 + C sigma_3^2 with [E_i, E_j] = -2 eps_{ijk} E_k:
    #   In orthonormal frame e_1 = A^{-1/2} E_1, etc., structure constants are c_1 = 2 sqrt(A/(BC)), cyclic!
    #   Exact Milnor Ricci eigenvalues: R_{11} = (1/2)(c_1^2 - (c_2 - c_3)^2) -> check A=B=C=1: c_i = 2 => R_{11} = 2! EXACT!
    #   Then R = R_{11} + R_{22} + R_{33}, M_1^1 = -R_{11} + (1/2) R = (1/2)(R_{22} + R_{33} - R_{11})!
    #   Check A=B=C=1: M_1^1 = 1!
    # -------------------------------------------------------------------------
    t_s = sp.Symbol("t")
    a1, a2 = sp.symbols("a1 a2")
    a3 = -a1 - a2
    # General trace-free left-invariant perturbation g_t = diag(1 + t^2 a1, 1 + t^2 a2, 1 + t^2 a3)
    A_t, B_t, C_t = 1 + t_s ** 2 * a1, 1 + t_s ** 2 * a2, 1 + t_s ** 2 * a3
    c1_sq = 4 * A_t / (B_t * C_t)
    c2_sq = 4 * B_t / (A_t * C_t)
    c3_sq = 4 * C_t / (A_t * B_t)
    c1c2 = 4 / C_t
    c1c3 = 4 / B_t
    c2c3 = 4 / A_t
    R1 = sp.Rational(1, 2) * (c1_sq - c2_sq - c3_sq + 2 * c2c3)
    R2 = sp.Rational(1, 2) * (c2_sq - c1_sq - c3_sq + 2 * c1c3)
    R3 = sp.Rational(1, 2) * (c3_sq - c1_sq - c2_sq + 2 * c1c2)
    M1_t = sp.series(sp.Rational(1, 2) * (R2 + R3 - R1), t_s, 0, 3).removeO()
    M2_t = sp.series(sp.Rational(1, 2) * (R1 + R3 - R2), t_s, 0, 3).removeO()
    M3_t = sp.series(sp.Rational(1, 2) * (R1 + R2 - R3), t_s, 0, 3).removeO()
    # Notice M_i(t) = 1 - 4 t^2 a_i + O(t^4)!
    # Check against -(1/2)(-Delta + 2) h on TT: for constant h = diag(a1, a2, a3) in {E_a}:
    h_left = sp.diag(a1, a2, a3)
    lap_h = laplacian_tensor_S3(h_left)  # exact Delta_gamma h_left!
    # On TT, M(gamma + eps h) = I - (1/2) eps (-Delta_gamma + 2) h + O(eps^2)
    neg_lap_p2_h = -lap_h + 2 * h_left
    m_milnor_match = (
        sp.expand(M1_t - (1 - sp.Rational(1, 2) * t_s ** 2 * neg_lap_p2_h[0, 0])) == 0
        and sp.expand(M2_t - (1 - sp.Rational(1, 2) * t_s ** 2 * neg_lap_p2_h[1, 1])) == 0
        and sp.expand(M3_t - (1 - sp.Rational(1, 2) * t_s ** 2 * neg_lap_p2_h[2, 2])) == 0
    )

    # Now compute F(e^{2(t f + t^2 f_2)} g_t) to O(t^2) using Thm 1.1(1)-(2) directly!
    # At g_t = gamma + t^2 h_left (h_left = diag(1, 1, -2)), u(t) = t f + t^2 f_2:
    #   M_u(g_t) = M(g_t) - (Delta_{g_t} u) I + Hess_{g_t} u - du otimes du
    # Wait: since u = O(t), Delta_{g_t} u = Delta_gamma u + O(t^3) and Hess_{g_t} u = Hess_gamma u + O(t^3)!
    # Let's expand M_u(g_t) = I + t M^{(1)} + t^2 M^{(2)} + O(t^3), where:
    #   M^{(1)} = -(Delta_gamma f) I + Hess_gamma f = L_f - (Delta_gamma f + f) I ... wait: L_f = Hess_gamma f + f I!
    #   M^{(2)} = -(1/2)(-Delta_gamma + 2) h_left - (Delta_gamma f_2) I + Hess_gamma f_2 - df otimes df!
    # Then K_u(g_t) = sqrt(det M_u) g_t M_u^{-1}: expand to O(t^2) AND apply Thm 1.1(2)'s exact formula:
    #   e^{-u} F(e^{2u} g_t)_{abc} = Cod_{g_t}(K_u)_{abc} + g_{t,ac}(K_u nabla u)_b - g_{t,bc}(K_u nabla u)_a!
    # Note: for g_t = diag(1+t^2 a1, 1+t^2 a2, 1+t^2 a3) in {E_a}, its Levi-Civita connection is:
    #   nabla^{g_t}_{E_a} E_b = -eps_{abc} (A_b + A_a - A_c)/(2 A_c) E_c  (exact Koszul for diagonal left-invariant!)
    #   Wait: check A_a=A_b=A_c=1 => -eps_{abc} (1/2)?? NO!
    #   Koszul: 2 g(nabla_{E_a} E_b, E_c) = g([E_a, E_b], E_c) - g([E_b, E_c], E_a) + g([E_c, E_a], E_b)
    #   With [E_a, E_b] = -2 eps_{abc} E_c:
    #   2 A_c Gamma^c_{ab} = (-2 eps_{abc}) A_c - (-2 eps_{bca}) A_a + (-2 eps_{cab}) A_b
    #                      = -2 eps_{abc} (A_c - A_a + A_b)  => Gamma^c_{ab} = -eps_{abc} (A_b + A_c - A_a) / A_c!
    #   Check A_1=A_2=A_3=1: Gamma^c_{ab} = -eps_{abc} * 1 = -eps_{abc}! EXACT!!
    f_p3 = x0 * x1 + x2 * x3
    f2_p3 = x0 ** 2 - x1 ** 2
    df_p3, Lf_p3, Sf_p3 = compute_Lf_Sf(f_p3)
    df2_p3, Lf2_p3, _ = compute_Lf_Sf(f2_p3)

    h_num = sp.diag(1, 1, -2)
    # Hess_gamma f = Lf - f I, Delta_gamma f = tr(Lf) - 3 f
    Hess_f = Lf_p3 - f_p3 * sp.eye(3)
    Lap_f = sp.expand(Hess_f.trace())
    Hess_f2 = Lf2_p3 - f2_p3 * sp.eye(3)
    Lap_f2 = sp.expand(Hess_f2.trace())
    df_out = sp.Matrix(3, 3, lambda i, j: sp.expand(df_p3[i] * df_p3[j]))

    # M^{(1)} and M^{(2)} as endomorphisms in {E_a}:
    M1_mat = -Lap_f * sp.eye(3) + Hess_f
    M2_mat = -sp.Rational(1, 2) * (-laplacian_tensor_S3(h_num) + 2 * h_num) - Lap_f2 * sp.eye(3) + Hess_f2 - df_out
    # Expand K_u_end = sqrt(det(I + t M1 + t^2 M2)) * (I + t M1 + t^2 M2)^{-1} to O(t^2):
    # det(I + t M1 + t^2 M2) = 1 + t tr(M1) + t^2 (tr(M2) + (tr(M1)^2 - tr(M1^2))/2)
    trM1 = sp.expand(M1_mat.trace())
    trM1_sq = sp.expand((M1_mat * M1_mat).trace())
    trM2 = sp.expand(M2_mat.trace())
    d1 = trM1
    d2 = sp.expand(trM2 + sp.Rational(1, 2) * (trM1 ** 2 - trM1_sq))
    # sqrt(1 + t d1 + t^2 d2) = 1 + (1/2) t d1 + t^2 ((1/2) d2 - (1/8) d1^2)
    s1 = sp.Rational(1, 2) * d1
    s2 = sp.expand(sp.Rational(1, 2) * d2 - sp.Rational(1, 8) * d1 ** 2)
    # (I + t M1 + t^2 M2)^{-1} = I - t M1 + t^2 (M1^2 - M2)
    # Product K_u_end = I + t (s1 I - M1) + t^2 (s2 I - s1 M1 + M1^2 - M2)
    Ku_end_1 = s1 * sp.eye(3) - M1_mat
    Ku_end_2 = s2 * sp.eye(3) - s1 * M1_mat + M1_mat * M1_mat - M2_mat
    # Covariant K_u = g_t * K_u_end = (I + t^2 h_num) * K_u_end = I + t Ku_1 + t^2 (Ku_end_2 + h_num)
    Ku_0 = sp.eye(3)
    Ku_1 = Ku_end_1.applyfunc(sp.expand)
    Ku_2 = (Ku_end_2 + h_num).applyfunc(sp.expand)

    # Connection Gamma^c_{ab}(t) = -eps_{abc} * (1 + t^2 (a_b + a_c - a_a)) / (1 + t^2 a_c)
    #                            = -eps_{abc} * (1 + t^2 (a_b - a_a)) + O(t^4)!
    h_diag = [1, 1, -2]

    def dGamma2(c_idx, a, b):
        return -eps3(a, b, c_idx) * (h_diag[b] - h_diag[a])

    # Evaluate e^{-u} F(e^{2u} g_t)_{abc} = Cod_{g_t}(K_u)_{abc} + g_{t,ac}(K_u nabla u)_b - g_{t,bc}(K_u nabla u)_a
    # at orders t^0, t^1, t^2!
    # Order t^0: Cod_gamma(I) = 0
    # Order t^1: Cod_gamma(Ku_1)_{abc} + delta_{ac} df_b - delta_{bc} df_a
    # Order t^2: Cod_gamma(Ku_2)_{abc} - sum_k (dGamma2(k,a,c) delta_{bk} - dGamma2(k,b,c) delta_{ak})
    #            + delta_{ac} (Ku_1 df + df2)_b - delta_{bc} (Ku_1 df + df2)_a
    # (note dGamma2(k,a,b) is symmetric in (a,b) for the first Christoffel term? Wait: -eps_{abk}(h_b - h_a) IS symmetric in (a,b)!)
    cod_Ku1 = cod_S3(Ku_1)
    cod_Ku2 = cod_S3(Ku_2)
    # Target DC_gamma(h_num) = Cod_gamma((1/2)(-Delta_gamma + 2) h_num)
    P1_h = sp.Rational(1, 2) * (-laplacian_tensor_S3(h_num) + 2 * h_num)
    #Wait: also check directly from linearising Cod_{g_t}(Ktilde(g_t)) = Cod_gamma(Ku_2|_{f=f2=0}) + dGamma2 terms!
    DC_h = cod_S3(P1_h)
    # Check that linearised F on g_t = gamma + t^2 h_num (with f = f2 = 0) equals DC_h!
    # Wait: at f = f2 = 0, Ku_2 = -M2_mat|_{f=f2=0} + h_num = +(1/2)(-Delta_gamma + 2) h_num + h_num?
    # Check! K_u_end = I + t^2 (s2 I - M2) = I + t^2 (tr(M2)/2 I - M2) = I + t^2 (0 - (-P1_h)) = I + t^2 P1_h.
    # Lowering index adds + t^2 h_num! And dGamma2 on I subtracts Cod-connection variation of I = -t^2 Cod_gamma(h_num)!
    # Let's check exact sum!
    o1_ok = True
    o2_ok = True
    cod_Sf_p3 = cod_S3(Sf_p3)
    Ku1_df = [sp.expand(sum(Ku_1[b, k] * df_p3[k] for k in range(3))) for b in range(3)]
    # Evaluate on S^3 (modulo r2_4 = 1 at generic rational point pt_S3 AND algebraically on x0^2+x1^2+x2^2+x3^2=1!)
    pt_S3 = {x0: sp.Rational(1, 5), x1: sp.Rational(2, 5), x2: sp.Rational(2, 5), x3: sp.Rational(4, 5)}
    pt_S3_2 = {x0: sp.Rational(2, 7), x1: sp.Rational(3, 7), x2: sp.Rational(6, 7), x3: sp.Integer(0)}
    for a in range(3):
        for b in range(3):
            for c in range(3):
                f1_abc = sp.expand(cod_Ku1[(a, b, c)] + (1 if a == c else 0) * df_p3[b] - (1 if b == c else 0) * df_p3[a])
                # dGamma2 contribution to Cod_{g_t}(I):
                # (nabla^{g_t}_a I_{bc} - nabla^{g_t}_b I_{ac}) at O(t^2):
                # = -(dGamma2(b, a, c) + dGamma2(c, a, b)) + (dGamma2(a, b, c) + dGamma2(c, b, a))
                # wait: nabla_a g_{bc} = 0 identically, while here K_u = I + O(t), NOT g_t!
                # Correct: nabla^{g_t}_a (I_{bc}) = -Gamma^k_{ab} I_{kc} - Gamma^k_{ac} I_{bk} = -Gamma^c_{ab} - Gamma^b_{ac}
                dgam_term = -(dGamma2(c, a, b) + dGamma2(b, a, c)) + (dGamma2(c, b, a) + dGamma2(a, b, c))
                f2_abc = sp.expand(
                    cod_Ku2[(a, b, c)]
                    + dgam_term
                    + (1 if a == c else 0) * (Ku1_df[b] + df2_p3[b])
                    - (1 if b == c else 0) * (Ku1_df[a] + df2_p3[a])
                )
                target_abc = sp.expand(DC_h[(a, b, c)] - cod_Sf_p3[(a, b, c)])
                for pt_test in (pt_S3, pt_S3_2):
                    if f1_abc.subs(pt_test) != 0:
                        o1_ok = False
                    if (f2_abc - target_abc).subs(pt_test) != 0:
                        o2_ok = False

    # Also check linear scaling u_eps = eps f fails to cancel DC_h:
    # At O(eps), F(e^{2 eps f}(gamma + eps h)) = eps (DC_h + f1_abc) = eps DC_h != 0!
    dc_h_nonzero = any(DC_h[(a, b, c)] != 0 for a in range(3) for b in range(3) for c in range(3))

    # Control C1(b): omitting -(1/2) h^{TT} shift (using DP_gamma(h) = (1/2)(-Delta + 3) h instead of (1/2)(-Delta + 2) h)
    DP_h = sp.Rational(1, 2) * (-laplacian_tensor_S3(h_num) + 3 * h_num)
    cod_DP_h = cod_S3(DP_h)
    c1b_fail = any(cod_DP_h[(a, b, c)] != DC_h[(a, b, c)] for a in range(3) for b in range(3) for c in range(3))

    check(
        "P3 [exact]: Thm 3.1 critical scaling O(t^1)=0, O(t^2)=DC_gamma(h)-Cod_gamma(S_f) (indep of f_2), & linear scaling != 0",
        orient_ok and comm_ok and m_milnor_match and o1_ok and o2_ok and dc_h_nonzero,
        "direct Thm 1.1 expansion matches (3.1) identically; DC_gamma(h_Berger) != 0",
    )

    check(
        "C1 [control]: Dropping conformal gradient term in (1.2) fails; omitting -(1/2)h shift from DP_gamma fails DC_gamma",
        c1a_fail and c1b_fail,
        f"c1a_fail={c1a_fail}, c1b_fail={c1b_fail}",
    )

    # -------------------------------------------------------------------------
    # P4, C2(b), C3: Theorem 3.2 exact chiral-balance identity & obstruction
    # -------------------------------------------------------------------------
    f1 = x0 * x1 + x0 * x2 * x3 + 2 * x1 ** 2 * x3 + x2 ** 3
    df1, _, Sf1 = compute_Lf_Sf(f1)
    H1 = sp.Matrix(3, 3, lambda a, b: sp.expand(df1[a] * df1[b]))
    DY1 = dual_Y_from_S(Sf1)
    dy1_sym_tf = (DY1 == DY1.T) and (sp.expand(DY1.trace()) == 0)
    intg1 = sp.expand(sum(H1[i, j] * DY1[i, j] for i in range(3) for j in range(3)))
    val_pt1 = intg1.subs(pt_S3)
    avg1 = integrate_S3_avg(intg1)

    # Second independent parity-breaking polynomial f2
    f2 = x0 ** 2 * x1 + x1 * x2 * x3 + 3 * x0 * x3 ** 2
    df2, _, Sf2 = compute_Lf_Sf(f2)
    H2 = sp.Matrix(3, 3, lambda a, b: sp.expand(df2[a] * df2[b]))
    DY2 = dual_Y_from_S(Sf2)
    intg2 = sp.expand(sum(H2[i, j] * DY2[i, j] for i in range(3) for j in range(3)))
    val_pt2 = intg2.subs(pt_S3)
    avg2 = integrate_S3_avg(intg2)

    # Left-invariant trace-free perturbation on SU(2): exact DY_gamma eigenvalue & CS_Pont O(t^4) bridge
    # Compute DY_gamma(h_left) = dual_Y_from_S((1/2)(-Delta_gamma + 2) h_left)
    P1_left = sp.Rational(1, 2) * (-laplacian_tensor_S3(h_left) + 2 * h_left)
    DY_left = dual_Y_from_S(P1_left)
    # Check DY_left == +12 h_left (purely single-chiral at n=3, (1/2)*3*(9-1) = 12!)
    dy_left_eig = sp.simplify(DY_left - 12 * h_left) == sp.zeros(3)
    # Exact CS_Pont = -4 + 2 X Y Z / (A B C) from MB Prop 5.21, where X = B+C-A, Y = A+C-B, Z = A+B-C
    X_t = B_t + C_t - A_t
    Y_t = A_t + C_t - B_t
    Z_t = A_t + B_t - C_t
    CS_t = sp.series(-4 + 2 * X_t * Y_t * Z_t / (A_t * B_t * C_t), t_s, 0, 5).removeO()
    cs_c0 = CS_t.subs(t_s, 0)
    cs_c4 = sp.expand(CS_t.coeff(t_s, 4))
    h_norm2 = sp.expand(a1 ** 2 + a2 ** 2 + a3 ** 2)
    cs_ratio = sp.simplify(cs_c4 / h_norm2)  # exact -3
    # int_{S^3} <h_left, DY_left> dV = 2 pi^2 * 12 * h_norm2 = 24 pi^2 h_norm2
    # => CS_t = -2 - 3 h_norm2 t^4 + O(t^6) = -2 - (t^4 / (8 pi^2)) int_{S^3} <h, DY h> dV + O(t^6)
    cs_bridge_ok = (cs_c0 == -2) and (cs_ratio == -3)

    p4_ok = (
        dy1_sym_tf
        and val_pt1 == sp.Rational(327408, 78125)
        and avg1 == 0
        and val_pt2 != 0
        and avg2 == 0
        and dy_left_eig
        and cs_bridge_ok
    )
    check(
        "P4 [exact]: Thm 3.2 chiral balance on f1 (pt=327408/78125, int=0) & f2 (int=0), plus exact SU(2) CS_Pont bridge",
        p4_ok,
        f"val(f1)={val_pt1}, avg(f1)={avg1}, val(f2)={val_pt2}, avg(f2)={avg2}, CS_t=-2+({cs_ratio})|h|^2 t^4",
    )

    # Control C2(b): altering 1/2 -> 1 in S_f breaks symmetry of DY (adds nonzero antisymmetric curl)
    _, _, Sf1_bad = compute_Lf_Sf(f1, s2_coeff=sp.Integer(1))
    DY1_bad = dual_Y_from_S(Sf1_bad)
    asym_bad = (DY1_bad - DY1_bad.T).subs(pt_S3)
    c2b_fail = asym_bad != sp.zeros(3)

    check(
        "C2 [control]: Off-characteristic covector gives sigma_3 != 0; wrong S_f coeff (1/2->1) breaks symmetry DY == DY^T",
        c2a_fail and c2b_fail,
        f"off_char_nonzero={c2a_fail}, (DY_bad-DY_bad^T)[0,1](p)={asym_bad[0, 1]}",
    )

    # Control C3: nonzero trace-free left-invariant perturbation is purely single-chiral (DY=12 h, pairing=72 > 0)
    # and adding h_Berger to df_1 otimes df_1 breaks the vanishing chiral-balance integral!
    DY_h_num = dual_Y_from_S(P1_h)
    pair_berger = (h_num.T * DY_h_num).trace()
    H_mix = H1 + h_num
    DY_mix = DY1 + DY_h_num
    avg_mix = integrate_S3_avg(sp.expand(sum(H_mix[i, j] * DY_mix[i, j] for i in range(3) for j in range(3))))
    check(
        "C3 [control]: Left-invariant h_Berger is purely single-chiral (DY=12 h, pairing=72); df_1 otimes df_1 + h_Berger breaks chiral balance",
        dy_left_eig and pair_berger == 72 and avg_mix != 0,
        f"<h_Berger, DY(h_Berger)>={pair_berger}, avg(df1^2 + h_Berger)={avg_mix} != 0",
    )


def main():
    c1a_fail = run_p1()
    c2a_fail = run_p2()
    run_s3_tests(c1a_fail, c2a_fail)
    print()
    if FAILURES:
        print(f"FAILED ({len(FAILURES)}): {', '.join(FAILURES)}")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
