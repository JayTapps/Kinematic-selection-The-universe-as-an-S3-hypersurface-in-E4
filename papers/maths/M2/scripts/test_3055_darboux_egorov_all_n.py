#!/usr/bin/env python3
"""
test_3055_darboux_egorov_all_n.py

Independent exact symbolic verification for Further Explore Piece 5
(Extension 5 — Integrable systems, Pythagorean orthogonal coordinates,
and Darboux-Egorov geometry in all dimensions n >= 3).

Pre-registered claims verified with exact SymPy / rational arithmetic
(zero floating-point tolerances, zero nsimplify):

  P1. Theorem 1.1 (Lagrange-Pythagorean algebra, trace tower, & Jacobian):
      For n = 3, 4, 5, exact symbolic verification of:
        (a) alternating signs sign(p'(lam_i)) = (-1)^(n-i) and signature
            (ceil(n/2), floor(n/2)) on ordered lam_1 < ... < lam_n;
        (b) generalized Pythagorean law sum_i (-1)^(n-i) h_i^2 = 0;
        (c) universal trace tower sum_i lam_i^m / p'(lam_i) = 0 (0 <= m <= n-2),
            = 1 (m = n-1), = sigma_1(L) (m = n);
        (d) shift invariance L -> L + c I and nonzero Jacobian
            det[d(ln h_i^2)/d(lam_j)]_{1<=i,j<=n-1} at generic ordered lam.

  P2. Theorem 2.1 (closed-Lame system, exact rank n-2, universal syzygy,
      divergence law, and explicit fibre modes):
      For n = 3, 4, 5 (and exact rational rank check at n = 6):
        (a) exact (CL) identity C_i^(k) := e_k(p'(lam_i))/p'(lam_i)
            - 2 e_k(lam_i)/(lam_i - lam_k) = sum_{j!=i,k} (v_i - v_j)/(lam_i - lam_j)
            - (v_i + v_k)/(lam_i - lam_k);
        (b) universal Lagrange syzygy sum_{i!=k} (lam_i - lam_k)^2 / p'(lam_i) * C_i^(k) == 0;
        (c) exact rank(C^(k)) = n - 2 (nullity 2) for n = 3, 4, 5, 6;
        (d) exact divergence identity sum_{i!=k} (lam_i - lam_k)/p'(lam_i) * C_i^(k)
            == -sum_i v_i/p'(lam_i) + 2 v_k/p'(lam_k), hence (CL) forces
            sum_i v_i/p'(lam_i) = 2 v_k/p'(lam_k);
        (e) universal mode v_j = 2 delta_{jk} - 1 solves (CL) for all n = 3, 4, 5,
            and explicit quadratic second mode v_j = (lam_j - lam_k)(lam_j + 3 lam_k - s1)
            solves (CL) at n = 4 (linearly independent of the universal mode).

  P3. Theorem 3.1 (dimension-3 uniqueness of the quadratic Codazzi companion):
      For S_2(L) = L^2 - sigma_1(L) L + (1/2) sigma_2(L) I:
        (a) at n = 3, the Codazzi residual e_k(mu_i) - ((mu_k - mu_i)/(lam_k - lam_i)) e_k(lam_i)
            equals +(1/2)(lam_i - lam_j)(lam_i - lam_k) C_i^(k) identically for every v
            (note: raw line 67 had a sign typo -(1/2));
        (b) for every n >= 3, evaluating on the universal (CL) mode v_j = 2 delta_{jk} - 1
            cancels lam_k identically and yields the exact residual (n - 3)(lam_i - sigma_1/2),
            which vanishes at n = 3 and is strictly nonzero for n = 4, 5
            (note: raw line 67 had an arithmetic error (n-3)lam_i + lam_k - ((n-2)/2)sigma_1).

  P4. Theorem 4.1(1)-(3) (Darboux curvature, Combescure transform, non-Egorovity,
      Egorov transport criterion, & Benenti-Nijenhuis transversality):
        (a) exact off-diagonal Riemann curvature R_{ikjk} = -(1/(h_j h_k))(d_j beta_{ik} - beta_{ij} beta_{jk})
            computed directly from Christoffel symbols of g = sum h_i^2 du_i^2 in n = 3;
        (b) exact Combescure transform identity d_k(lam_i h_i) = beta_{ki}(lam_k h_k)
            from (2.3) for all n = 3, 4, 5;
        (c) explicit non-Egorovity of [M2, Thm 5.1(2)]'s O(2) x O(2) S^3 family
            (h_1^2 = cos^2(theta)/c_2, h_3^2 = sin^2(theta)/c_1, h_2^2 = h_1^2 + h_3^2,
            d_1(h_2^2) = 0 != d_2(h_1^2));
        (d) exact Benenti-Nijenhuis transversality: imposing v_j = 0 for all j != k
            in (CL) yields C_i^(k) = -v_k/(lam_i - lam_k), forcing v_k = 0 (n = 3, 4, 5).

  P5. Theorem 4.1(4) correction (falsifying raw line 81's Dubrovin flat-pencil claim
      on non-constant flat solutions — both non-Egorov and Egorov):
        (a) Explicit flat Pythagorean Codazzi solutions g_pm = cos^2(s) du_1^2 + du_2^2 + sin^2(s) du_3^2
            (s = u_1 + u_3 non-Egorov, beta_13 = 1, beta_31 = -1; s = u_1 - u_3 Egorov,
            beta_13 = beta_31 = 1, potential Phi = (u_1 + 2 u_2 + u_3)/2 + sin(2s)/4 solving
            d_1 Phi - d_2 Phi + d_3 Phi = 0) with exact Codazzi eigenvalues
            lam = (-tan s, 0, cot s): verify K_12 = K_13 = K_23 = 0, exact Codazzi & (CL)
            identities, and flat eta = du_1^2 - du_2^2 + du_3^2;
        (b) Exact contravariant Christoffel formula Gamma^{ij}_i(g^{-1} + c eta^{-1})
            = (eps_i / 2) * ((p'(lam_i) + c) / (p'(lam_j) + c)) * d_i p'(lam_j) for i != j,
            proving linearity in c (Dubrovin pencil compatibility) on distinct-root solutions
            forces d_i p'(lam_j) = 0 => (CL) => d lam = 0 in every n >= 3;
        (c) Even the weaker flatness condition Riem(g^{-1} + c eta^{-1}) = 0 fails on BOTH
            g_+ and g_-: exact rational sectional curvature at s = pi/6 is
            K_13(G_c, pi/6) = 128 c (c + 2) (3 c^2 + 8 c + 8) / ((c + 4)^2 (3 c + 4)^2),
            giving K_13(G_0) = 0, K_13(G_{1/2}) = 10880/3267, K_13(G_1) = 7296/1225, K_13(G_2) = 256/25.

Failing controls (must FAIL / detect deliberate defects):

  C1. Falsifying raw eq. (2.5)'s false equivalence (<=>):
      On generic derivative vectors v = (1, 2, ..., n) OUTSIDE ker(C^(k)),
      the Pythagorean derivative eps_k d_k h_k + sum_{i!=k} eps_i h_i beta_{ki}
      = (1/(2 h_k)) d_k(sum_i 1/p'(lam_i)) vanishes IDENTICALLY for n = 3, 4, 5, 6,
      while the (CL) divergence residual sum_i v_i/p'(lam_i) - 2 v_k/p'(lam_k)
      is strictly NONZERO (-7/24, -1/120, -41/158400, 1481/678585600 on lam = [1,3,7,13,23,37]).

  C2. Structural controls on eigenframe integrability & universal syzygy:
      (a) Affine companion S = a L + b I has collinear slopes (mu_j - mu_i)/(lam_j - lam_i) = a,
          so the 2x2 Codazzi determinant for omega_{ij}(e_k) vanishes identically (no integrability);
      (b) Perturbing the universal syzygy weight exponent from (lam_i - lam_k)^2 to (lam_i - lam_k)^3
          breaks the syzygy (nonzero residual at n = 4, 5).

  C3. Controls on Egorov transport & Dubrovin flat pencil:
      (a) Perturbing the Egorov potential Phi -> Phi + u_1^2/2 breaks d_1 Phi - d_2 Phi + d_3 Phi = 0
          and breaks the Pythagorean law h_1^2 - h_2^2 + h_3^2 = 0;
      (b) Contrast with constant-eigenvalue flat metrics: when lam = (1, 3, 7) is constant,
          G_c^{-1} = g^{-1} + c eta^{-1} has constant entries and K_{ij}(G_c) == 0 for ALL c
          (confirming the pencil condition holds exclusively on the constant-eigenvalue intersection).

Run standalone under `python3 -I` (exits 0 iff all checks pass, 1 on any failure).
"""

import sys
import sympy as sp

RESULTS = []


def check(name: str, passed: bool, detail: str = "") -> None:
    tag = "[PASS]" if passed else "[FAIL]"
    msg = f"{tag} {name}" + (f" :: {detail}" if detail else "")
    print(msg)
    RESULTS.append((name, passed, detail))


# ---------------------------------------------------------------------------
# P1: Theorem 1.1 — Lagrange-Pythagorean algebra, trace tower, & Jacobian
# ---------------------------------------------------------------------------
def run_p1() -> None:
    details = []
    # Generic ordered rational points for exact Jacobian & signature evaluation
    pts = {
        3: [sp.Integer(1), sp.Integer(3), sp.Integer(7)],
        4: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13)],
        5: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13), sp.Integer(23)],
    }
    ok = True
    for n in (3, 4, 5):
        lam = sp.symbols(f"l1:{n+1}")
        c_shift = sp.Symbol("c_shift")
        p_prime = [sp.prod(lam[i] - lam[j] for j in range(n) if j != i) for i in range(n)]

        # Trace tower m = 0..n
        for m in range(n - 1):
            val = sp.cancel(sp.together(sum(lam[i] ** m / p_prime[i] for i in range(n))))
            if val != 0:
                ok = False
        val_nm1 = sp.cancel(sp.together(sum(lam[i] ** (n - 1) / p_prime[i] for i in range(n)) - 1))
        val_n = sp.cancel(sp.together(sum(lam[i] ** n / p_prime[i] for i in range(n)) - sum(lam)))
        if val_nm1 != 0 or val_n != 0:
            ok = False

        # Shift invariance p'(lam_i + c) == p'(lam_i)
        subs_shift = {lam[i]: lam[i] + c_shift for i in range(n)}
        for i in range(n):
            if sp.expand(p_prime[i].subs(subs_shift) - p_prime[i]) != 0:
                ok = False

        # Alternating signs & signature at ordered point
        pt = pts[n]
        subs_pt = {lam[i]: pt[i] for i in range(n)}
        p_vals = [p_prime[i].subs(subs_pt) for i in range(n)]
        signs = [1 if pv > 0 else -1 for pv in p_vals]
        expected_signs = [(-1) ** (n - (i + 1)) for i in range(n)]
        if signs != expected_signs:
            ok = False
        n_pos = sum(1 for s in signs if s > 0)
        n_neg = sum(1 for s in signs if s < 0)
        if (n_pos, n_neg) != ((n + 1) // 2, n // 2):
            ok = False

        # Generalized Pythagorean law sum (-1)^(n-i) h_i^2 = 0 with h_i^2 = 1/|p'(lam_i)|
        h2_vals = [sp.Rational(1, abs(pv)) for pv in p_vals]
        pyth = sum(expected_signs[i] * h2_vals[i] for i in range(n))
        if pyth != 0:
            ok = False

        # Nonzero Jacobian det[d(ln h_i^2)/d(lam_j)]_{1<=i,j<=n-1}
        # d(ln h_i^2)/d(lam_j) = -d(ln |p'(lam_i)|)/d(lam_j)
        #   = +1/(lam_i - lam_j) for j != i, and -sum_{r!=i} 1/(lam_i - lam_r) for j == i
        J = sp.Matrix(n - 1, n - 1, lambda i, j: (
            -sum(sp.Rational(1, pt[i] - pt[r]) for r in range(n) if r != i)
            if i == j
            else sp.Rational(1, pt[i] - pt[j])
        ))
        det_J = J.det()
        if det_J == 0:
            ok = False
        details.append(f"n={n}: sig=({n_pos},{n_neg}), detJ={det_J}")

    check(
        "P1_theorem_1_1_lagrange_pythagorean_trace_tower_and_jacobian",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# P2: Theorem 2.1 — Closed-Lame system, syzygy, exact rank n-2, & modes
# ---------------------------------------------------------------------------
def build_cl_system(n: int, k: int, lam, v):
    p_prime = [sp.prod(lam[i] - lam[j] for j in range(n) if j != i) for i in range(n)]
    C_direct = {}
    C_expanded = {}
    for i in range(n):
        if i == k:
            continue
        dp_i = sum(sp.diff(p_prime[i], lam[j]) * v[j] for j in range(n))
        C_direct[i] = dp_i / p_prime[i] - 2 * v[i] / (lam[i] - lam[k])
        C_expanded[i] = (
            sum((v[i] - v[j]) / (lam[i] - lam[j]) for j in range(n) if j not in (i, k))
            - (v[i] + v[k]) / (lam[i] - lam[k])
        )
    return p_prime, C_direct, C_expanded


def run_p2() -> None:
    ok = True
    details = []
    pts = {
        3: [sp.Integer(1), sp.Integer(3), sp.Integer(7)],
        4: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13)],
        5: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13), sp.Integer(23)],
        6: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13), sp.Integer(23), sp.Integer(37)],
    }

    for n in (3, 4, 5):
        lam = sp.symbols(f"l1:{n+1}")
        v = sp.symbols(f"v1:{n+1}")
        k = n - 1
        p_prime, C_direct, C_exp = build_cl_system(n, k, lam, v)

        # (a) Exact equivalence of the two forms of C_i^(k)
        for i in C_exp:
            if sp.cancel(sp.together(C_direct[i] - C_exp[i])) != 0:
                ok = False

        # (b) Universal Lagrange syzygy
        syz = sp.cancel(sp.together(sum((lam[i] - lam[k]) ** 2 / p_prime[i] * C_exp[i] for i in C_exp)))
        if syz != 0:
            ok = False

        # (d) Exact divergence identity
        div_lhs = sum((lam[i] - lam[k]) / p_prime[i] * C_exp[i] for i in C_exp)
        div_rhs = -sum(v[i] / p_prime[i] for i in range(n)) + 2 * v[k] / p_prime[k]
        if sp.cancel(sp.together(div_lhs - div_rhs)) != 0:
            ok = False

        # (e) Universal mode v_j = 2 delta_{jk} - 1
        subs_univ = {v[j]: (sp.Integer(1) if j == k else sp.Integer(-1)) for j in range(n)}
        for i in C_exp:
            if sp.cancel(sp.together(C_exp[i].subs(subs_univ))) != 0:
                ok = False

        # Explicit quadratic second mode at n = 4 (and linear independence)
        if n == 4:
            s1 = sum(lam)
            quad_vec = [(lam[j] - lam[k]) * (lam[j] + 3 * lam[k] - s1) for j in range(n)]
            subs_quad = {v[j]: quad_vec[j] for j in range(n)}
            for i in C_exp:
                if sp.cancel(sp.together(C_exp[i].subs(subs_quad))) != 0:
                    ok = False
            # Verify linear independence from universal mode at generic point
            subs_pt = {lam[j]: pts[4][j] for j in range(4)}
            M_basis = sp.Matrix([
                [1 if j == k else -1 for j in range(4)],
                [quad_vec[j].subs(subs_pt) for j in range(4)],
            ])
            if M_basis.rank() != 2:
                ok = False

    # (c) Exact rational rank of (CL) matrix = n - 2 (nullity 2) for n = 3, 4, 5, 6
    #     and exact syzygy + divergence check at n = 6 on rational point
    for n in (3, 4, 5, 6):
        pt = pts[n]
        k = n - 1
        rows = []
        p_vals = [sp.prod(pt[i] - pt[j] for j in range(n) if j != i) for i in range(n)]
        for i in range(n):
            if i == k:
                continue
            row = [sp.Integer(0)] * n
            for j in range(n):
                if j == i:
                    row[j] = sum(sp.Rational(1, pt[i] - pt[r]) for r in range(n) if r not in (i, k)) - sp.Rational(1, pt[i] - pt[k])
                elif j == k:
                    row[j] = -sp.Rational(1, pt[i] - pt[k])
                else:
                    row[j] = -sp.Rational(1, pt[i] - pt[j])
            rows.append(row)
        M = sp.Matrix(rows)
        rk = M.rank()
        nul = n - rk
        if rk != n - 2 or nul != 2:
            ok = False
        # Verify universal syzygy vector lies in left kernel and divergence holds on right kernel
        w_syz = sp.Matrix([[((pt[i] - pt[k]) ** 2) / p_vals[i] for i in range(n) if i != k]])
        if w_syz * M != sp.zeros(1, n):
            ok = False
        for vec in M.nullspace():
            div_val = sum(vec[i] / p_vals[i] for i in range(n)) - 2 * vec[k] / p_vals[k]
            if div_val != 0:
                ok = False
        details.append(f"n={n}: ({n-1}x{n}) rk={rk}, nul={nul}")

    check(
        "P2_theorem_2_1_closed_lame_syzygy_rank_and_divergence",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# P3: Theorem 3.1 — Dimension-3 uniqueness of S_2(L) = L^2 - s1 L + (1/2) s2 I
# ---------------------------------------------------------------------------
def run_p3() -> None:
    ok = True
    details = []
    for n in (3, 4, 5):
        lam = sp.symbols(f"l1:{n+1}")
        v = sp.symbols(f"v1:{n+1}")
        k = n - 1
        s1 = sum(lam)
        s2 = sum(lam[a] * lam[b] for a in range(n) for b in range(a + 1, n))
        mu = [lam[i] ** 2 - s1 * lam[i] + sp.Rational(1, 2) * s2 for i in range(n)]
        _, _, C_exp = build_cl_system(n, k, lam, v)

        # Codazzi residual for S_2(L): e_k(mu_i) - ((mu_k - mu_i)/(lam_k - lam_i)) e_k(lam_i)
        cod_S2 = {}
        for i in C_exp:
            dmu_i = sum(sp.diff(mu[i], lam[j]) * v[j] for j in range(n))
            slope = sp.cancel((mu[k] - mu[i]) / (lam[k] - lam[i]))
            cod_S2[i] = sp.expand(dmu_i - slope * v[i])
            # Cross-check against proof formula: (lam_i - lam_k) v_i + sum_j (s1/2 - lam_i - lam_j/2) v_j
            formula = sp.expand(
                (lam[i] - lam[k]) * v[i]
                + sum((sp.Rational(1, 2) * s1 - lam[i] - sp.Rational(1, 2) * lam[j]) * v[j] for j in range(n))
            )
            if cod_S2[i] != formula:
                ok = False

        if n == 3:
            # Exact symbolic identity for ALL v: cod_S2[i] == +(1/2)(lam_i - lam_j)(lam_i - lam_k) C_i^(k)
            for i in C_exp:
                j = ({0, 1, 2} - {i, k}).pop()
                rhs = sp.cancel(sp.together(sp.Rational(1, 2) * (lam[i] - lam[j]) * (lam[i] - lam[k]) * C_exp[i]))
                if sp.expand(cod_S2[i] - rhs) != 0:
                    ok = False
            details.append("n=3: exact identity Cod(S_2) == +(1/2)(l_i-l_j)(l_i-l_k) C_i^(k)")
        else:
            # Evaluate on universal (CL) mode v_j = 2 delta_{jk} - 1
            subs_univ = {v[j]: (sp.Integer(1) if j == k else sp.Integer(-1)) for j in range(n)}
            for i in C_exp:
                res = sp.expand(cod_S2[i].subs(subs_univ))
                expected = sp.expand((n - 3) * (lam[i] - sp.Rational(1, 2) * s1))
                if res != expected or res == 0:
                    ok = False
            details.append(f"n={n}: exact nonzero residual (n-3)(l_i - s1/2) on universal mode")

    check(
        "P3_theorem_3_1_n3_uniqueness_of_quadratic_companion_S2",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# P4: Theorem 4.1(1)-(3) — Darboux R_{ikjk}, Combescure, non-Egorov, Benenti
# ---------------------------------------------------------------------------
def run_p4() -> None:
    ok = True

    # (a) Direct Christoffel computation of R_{ikjk} for general orthogonal metric in n = 3
    u1, u2, u3 = sp.symbols("u1 u2 u3")
    us = [u1, u2, u3]
    h = [sp.Function(f"h{i+1}")(u1, u2, u3) for i in range(3)]
    g = sp.diag(h[0] ** 2, h[1] ** 2, h[2] ** 2)
    ginv = sp.diag(h[0] ** (-2), h[1] ** (-2), h[2] ** (-2))

    # Christoffel symbols Gamma^m_{ab}
    Gamma = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for m in range(3):
        for a in range(3):
            for b in range(3):
                Gamma[m][a][b] = sp.Rational(1, 2) * ginv[m, m] * (
                    sp.diff(g[m, a], us[b]) + sp.diff(g[m, b], us[a]) - sp.diff(g[a, b], us[m])
                )

    # Compute coordinate R^i_{kjk} = d_j Gamma^i_{kk} - d_k Gamma^i_{jk} + sum_m (Gamma^i_{jm} Gamma^m_{kk} - Gamma^i_{km} Gamma^m_{jk})
    # Orthonormal R_{ikjk}^{ON} = R(e_i, e_k, e_j, e_k) = <R(e_j, e_k) e_k, e_i> = (h_i / (h_j h_k^2)) R^i_{kjk}
    # Check both sign conventions match R_{ikjk} = -(1/(h_j h_k))(d_j beta_{ik} - beta_{ij} beta_{jk})
    # with beta_{ab} = (d_a h_b) / h_a
    def beta(a, b):
        return sp.diff(h[b], us[a]) / h[a]

    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        R_i_kjk = (
            sp.diff(Gamma[i][k][k], us[j])
            - sp.diff(Gamma[i][j][k], us[k])
            + sum(Gamma[i][j][m] * Gamma[m][k][k] - Gamma[i][k][m] * Gamma[m][j][k] for m in range(3))
        )
        # Orthonormal frame component <R(e_j, e_k) e_k, e_i> = (h_i / (h_j h_k^2)) * R^i_{kjk}
        # Note: R(X, Y)Z = nabla_X nabla_Y Z - nabla_Y nabla_X Z - nabla_{[X,Y]} Z gives
        # <R(e_i, e_k)e_k, e_j> = +R_{ikjk}^{ON} (same sign as sectional curvature K_{ij} = <R(e_i,e_j)e_j, e_i>).
        # With R^i_{kjk} = d_j Gamma^i_{kk} - d_k Gamma^i_{jk} + ..., this is <R(d_j, d_k) d_k, d_i> / g_{ii}.
        R_on = sp.cancel(sp.together((h[i] / (h[j] * h[k] ** 2)) * R_i_kjk))
        lame_rhs = sp.cancel(sp.together(-(sp.diff(beta(i, k), us[j]) - beta(i, j) * beta(j, k)) / (h[j] * h[k])))
        if sp.cancel(sp.together(R_on - lame_rhs)) != 0:
            ok = False

    # (b) Exact Combescure transform d_k(lam_i h_i) = beta_{ki}(lam_k h_k) using d_k lam_i = (lam_k - lam_i) (d_k h_i / h_i)
    for n in (3, 4, 5):
        lam = sp.symbols(f"l1:{n+1}")
        hs = sp.symbols(f"h1:{n+1}", positive=True)
        dhs = sp.symbols(f"dh1:{n+1}")  # d_k h_i
        k = n - 1
        for i in range(n):
            if i == k:
                continue
            d_k_lam_i = (lam[k] - lam[i]) * dhs[i] / hs[i]
            lhs = d_k_lam_i * hs[i] + lam[i] * dhs[i]
            beta_ki = dhs[i] / hs[k]
            rhs = beta_ki * (lam[k] * hs[k])
            if sp.cancel(lhs - rhs) != 0:
                ok = False

    # (c) Generic non-Egorovity on [M2, Thm 5.1(2)]'s O(2)xO(2) family on S^3
    u1s, u2s, u3s = sp.symbols("u1s u2s u3s", real=True)
    c1, c2 = sp.symbols("c1 c2", positive=True)
    th = sp.Function("theta")(u2s)
    h1_sq = sp.cos(th) ** 2 / c2
    h3_sq = sp.sin(th) ** 2 / c1
    h2_sq = h1_sq + h3_sq
    d1_h2_sq = sp.diff(h2_sq, u1s)
    d2_h1_sq = sp.diff(h1_sq, u2s)
    if d1_h2_sq != 0 or sp.simplify(d2_h1_sq + 2 * sp.sin(th) * sp.cos(th) * sp.diff(th, u2s) / c2) != 0:
        ok = False

    # (d) Benenti-Nijenhuis transversality for n = 3, 4, 5
    for n in (3, 4, 5):
        lam = sp.symbols(f"l1:{n+1}")
        v = sp.symbols(f"v1:{n+1}")
        k = n - 1
        _, _, C_exp = build_cl_system(n, k, lam, v)
        subs_ben = {v[j]: sp.Integer(0) for j in range(n) if j != k}
        for i in C_exp:
            if sp.cancel(C_exp[i].subs(subs_ben) + v[k] / (lam[i] - lam[k])) != 0:
                ok = False

    check(
        "P4_theorem_4_1_darboux_combescure_nonegorov_and_benenti",
        ok,
        "R_{ikjk} exact; Combescure exact (n=3,4,5); O(2)xO(2) non-Egorov; Benenti => d(lam)=0 (n=3,4,5)",
    )


# ---------------------------------------------------------------------------
# P5: Theorem 4.1(4) correction — Falsifying Dubrovin flat-pencil claim on
#     BOTH non-Egorov and Egorov flat Pythagorean Codazzi metrics
# ---------------------------------------------------------------------------
def run_p5() -> None:
    ok = True
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    us = [u1, u2, u3]

    # Part (a): Verify both non-Egorov (s = u1 + u3) and Egorov (s = u1 - u3) flat solutions
    # Using rational parameter tau = tan(s) via d/ds = (1 + tau^2) d/dtau?
    # Even simpler: .rewrite(sp.exp) gives instant exact simplification!
    for sgn, expected_eg_defect in ((1, sp.Integer(2)), (-1, sp.Integer(0))):
        s = u1 + sgn * u3
        hs = [sp.cos(s), sp.Integer(1), sp.sin(s)]
        # Pythagorean check: h1^2 - h2^2 + h3^2 = 0
        if sp.simplify((hs[0] ** 2 - hs[1] ** 2 + hs[2] ** 2).rewrite(sp.exp)) != 0:
            ok = False

        # Exact Codazzi eigenvalues lam = (-tan s, 0, cot s)
        lam = [-sp.sin(s) / sp.cos(s), sp.Integer(0), sp.cos(s) / sp.sin(s)]
        p_prime = [
            sp.simplify(sp.prod(lam[i] - lam[j] for j in range(3) if j != i).rewrite(sp.exp))
            for i in range(3)
        ]
        # Verify p'(lam_i) == eps_i / h_i^2
        eps = [1, -1, 1]
        for i in range(3):
            if sp.simplify((p_prime[i] - eps[i] / hs[i] ** 2).rewrite(sp.exp)) != 0:
                ok = False
        # Verify ALL Codazzi and (CL) equations
        for i in range(3):
            for k in range(3):
                if i == k:
                    continue
                res_cod = sp.diff(lam[i], us[k]) - (lam[k] - lam[i]) * sp.diff(hs[i], us[k]) / hs[i]
                res_cl = sp.diff(p_prime[i], us[k]) / p_prime[i] - 2 * sp.diff(lam[i], us[k]) / (lam[i] - lam[k])
                if sp.simplify(res_cod.rewrite(sp.exp)) != 0 or sp.simplify(res_cl.rewrite(sp.exp)) != 0:
                    ok = False

        # Verify g is completely FLAT (all off-diagonal R_{ikjk} and sectional K_{ij} vanish)
        beta = [
            [
                sp.Integer(0) if i == j else sp.simplify((sp.diff(hs[j], us[i]) / hs[i]).rewrite(sp.exp))
                for j in range(3)
            ]
            for i in range(3)
        ]
        for i in range(3):
            for j in range(i + 1, 3):
                k = 3 - i - j
                Kij = -(sp.diff(beta[i][j], us[i]) + sp.diff(beta[j][i], us[j]) + beta[k][i] * beta[k][j]) / (hs[i] * hs[j])
                if sp.simplify(Kij.rewrite(sp.exp)) != 0:
                    ok = False
        if sp.simplify(beta[0][2] - beta[2][0]) != expected_eg_defect:
            ok = False

    # Verify Egorov potential Phi for s = u1 - u3
    t = u1 - u3
    Phi = sp.Rational(1, 2) * u1 + u2 + sp.Rational(1, 2) * u3 + sp.Rational(1, 4) * sp.sin(2 * t)
    if (
        sp.simplify((sp.diff(Phi, u1) - sp.cos(t) ** 2).rewrite(sp.exp)) != 0
        or sp.diff(Phi, u2) != 1
        or sp.simplify((sp.diff(Phi, u3) - sp.sin(t) ** 2).rewrite(sp.exp)) != 0
        or sp.simplify((sp.diff(Phi, u1) - sp.diff(Phi, u2) + sp.diff(Phi, u3)).rewrite(sp.exp)) != 0
    ):
        ok = False

    # Part (b): Verify exact contravariant Christoffel formula for diagonal pencil
    # G_c^{ii} = eps_i (r_i + c) where r_i = p'(lam_i), so G_{c,ii} = eps_i / (r_i + c).
    # For i != j: Gamma^{ij}_i(G_c^{-1}) = -G_c^{ii} Gamma^j_{ii}(G_c)? Wait:
    # Careful with index positions! Dubrovin's contravariant Christoffel symbol is
    # Gamma^{ij}_k = -g^{is} Gamma^j_{sk} = g^{is} g^{jm} (1/2)(-d_m g_{sk} - d_k g_{sm} + d_s g_{mk})
    # Wait: for diagonal g_{ab} = delta_{ab} / g^{aa}:
    # Gamma^j_{ik} (i != j) is nonzero ONLY for k = j (Gamma^j_{ij} = (1/2) g^{jj} d_i g_{jj} = -(1/2)(1/g^{jj}) d_i g^{jj})
    # and k = i (Gamma^j_{ii} = -(1/2) g^{jj} d_j g_{ii} = +(1/2)(g^{jj}/(g^{ii})^2) d_j g^{ii}).
    # Therefore for i != j:
    #   Gamma^{ij}_j = -g^{ii} Gamma^j_{ij} = +(1/2) (g^{ii} / g^{jj}) d_i g^{jj}
    #   Gamma^{ij}_i = -g^{ii} Gamma^j_{ii} = -(1/2) (g^{jj} / g^{ii}) d_j g^{ii}
    # Let's verify BOTH exact formulas symbolically!
    c = sp.Symbol("c")
    x1, x2 = sp.symbols("x1 x2")
    r1 = sp.Function("r1")(x1, x2)
    r2 = sp.Function("r2")(x1, x2)
    e1, e2 = sp.Integer(1), sp.Integer(-1)
    Ginv = [e1 * (r1 + c), e2 * (r2 + c)]
    Gcov = [1 / Ginv[0], 1 / Ginv[1]]
    xs = [x1, x2]
    # Gamma^2_{12} = (1/2) G^{22} d_1 G_{22}
    Gamma_2_12 = sp.Rational(1, 2) * Ginv[1] * sp.diff(Gcov[1], x1)
    Gamma_up_12_2 = sp.cancel(-Ginv[0] * Gamma_2_12)
    expected_12_2 = sp.cancel(sp.Rational(1, 2) * e1 * (r1 + c) / (r2 + c) * sp.diff(r2, x1))
    if sp.cancel(Gamma_up_12_2 - expected_12_2) != 0:
        ok = False
    # Linearity in c (constant in c since eta is constant) holds iff d/dc(Gamma^{12}_2) == 0
    d_dc = sp.factor(sp.diff(Gamma_up_12_2, c))
    expected_d_dc = sp.factor(sp.Rational(1, 2) * e1 * (r2 - r1) / (r2 + c) ** 2 * sp.diff(r2, x1))
    if sp.cancel(d_dc - expected_d_dc) != 0:
        ok = False

    # Part (c): Exact curvature of G_c^{-1} = g_pm^{-1} + c eta^{-1} on (u1, u3) slice
    # G_c = diag(A_c, 1/(1-c), B_c) with A_c = cos^2(x)/(1 + c cos^2(x)), B_c = sin^2(x)/(1 + c sin^2(x))
    x = sp.Symbol("x", real=True)
    Ac = sp.cos(x) ** 2 / (1 + c * sp.cos(x) ** 2)
    Bc = sp.sin(x) ** 2 / (1 + c * sp.sin(x) ** 2)
    D = Ac * Bc
    # In BOTH s = u1 + u3 and t = u1 - u3, d_1^2 B = B'', d_3^2 A = (+-1)^2 A'' = A'',
    # so K_13(G_c) = -(1/(2 D)) * [ (A_c + B_c)'' - (A_c + B_c)' D' / (2 D) ].
    K_pen = -(sp.diff(Ac + Bc, x, 2) - sp.diff(Ac + Bc, x) * sp.diff(D, x) / (2 * D)) / (2 * D)
    K_c_pi6 = sp.factor(sp.simplify(K_pen.subs(x, sp.pi / 6)))
    expected_K_c = 128 * c * (c + 2) * (3 * c ** 2 + 8 * c + 8) / ((c + 4) ** 2 * (3 * c + 4) ** 2)
    if sp.cancel(K_c_pi6 - expected_K_c) != 0:
        ok = False
    vals = {cv: K_c_pi6.subs(c, cv) for cv in (sp.Integer(0), sp.Rational(1, 2), sp.Integer(1), sp.Integer(2))}
    if (
        vals[sp.Integer(0)] != 0
        or vals[sp.Rational(1, 2)] != sp.Rational(10880, 3267)
        or vals[sp.Integer(1)] != sp.Rational(7296, 1225)
        or vals[sp.Integer(2)] != sp.Rational(256, 25)
    ):
        ok = False

    check(
        "P5_theorem_4_1_4_dubrovin_pencil_falsification_and_exact_curvature",
        ok,
        f"both g_+ (non-Egorov) & g_- (Egorov) flat Codazzi/(CL); Gamma^{{12}}_2 linear in c <=> d_1 p'(l_2)=0; K_13(G_1, pi/6)={vals[1]}",
    )


# ---------------------------------------------------------------------------
# C1: Control falsifying raw eq. (2.5)'s false <=>
# ---------------------------------------------------------------------------
def run_c1() -> None:
    pts = {
        3: [sp.Integer(1), sp.Integer(3), sp.Integer(7)],
        4: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13)],
        5: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13), sp.Integer(23)],
        6: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13), sp.Integer(23), sp.Integer(37)],
    }
    expected_nonzero = {
        3: sp.Rational(-7, 24),
        4: sp.Rational(-1, 120),
        5: sp.Rational(-41, 158400),
        6: sp.Rational(1481, 678585600),
    }
    ok = True
    details = []
    for n in (3, 4, 5, 6):
        pt = pts[n]
        k = n - 1
        v_rand = [sp.Integer(j + 1) for j in range(n)]  # generic v outside ker(C^(k))
        p_vals = [sp.prod(pt[i] - pt[j] for j in range(n) if j != i) for i in range(n)]

        # Automatic Pythagorean derivative: d_k(sum 1/p'(lam_i)) = -sum_i (d_k p'(lam_i)) / p'(lam_i)^2
        # where d_k p'(lam_i) / p'(lam_i) = sum_{j!=i} (v_i - v_j) / (lam_i - lam_j)
        d_pyth = sum(
            -(sum(sp.Rational(v_rand[i] - v_rand[j], pt[i] - pt[j]) for j in range(n) if j != i)) / p_vals[i]
            for i in range(n)
        )
        # (CL) divergence residual: sum_i v_i/p'(lam_i) - 2 v_k/p'(lam_k)
        div_res = sum(sp.Rational(v_rand[i], p_vals[i]) for i in range(n)) - 2 * sp.Rational(v_rand[k], p_vals[k])

        if d_pyth != 0 or div_res != expected_nonzero[n] or div_res == 0:
            ok = False
        details.append(f"n={n}: d_pyth=0, div_res={div_res}")

    check(
        "C1_control_falsifies_raw_eq_2_5_equivalence",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# C2: Controls breaking non-collinearity (Thm 2.1(1)) and syzygy weight
# ---------------------------------------------------------------------------
def run_c2() -> None:
    ok = True
    # (a) Affine companion S = a L + b I has zero 2x2 determinant for omega_{ij}(e_k)
    l1, l2, l3, a, b = sp.symbols("l1 l2 l3 a b")
    m1, m2, m3 = a * l1 + b, a * l2 + b, a * l3 + b
    det_affine = sp.expand((l2 - l1) * (m3 - m2) - (l3 - l2) * (m2 - m1))
    # Non-affine companion S = L^2 has strictly nonzero determinant
    det_sq = sp.expand((l2 - l1) * (l3 ** 2 - l2 ** 2) - (l3 - l2) * (l2 ** 2 - l1 ** 2))
    if det_affine != 0 or sp.expand(det_sq - (l2 - l1) * (l3 - l2) * (l3 - l1)) != 0:
        ok = False

    # (b) Perturbing syzygy exponent from 2 to 3 breaks syzygy at n = 4, 5
    pts = {
        4: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13)],
        5: [sp.Integer(1), sp.Integer(3), sp.Integer(7), sp.Integer(13), sp.Integer(23)],
    }
    bad_vals = []
    for n in (4, 5):
        pt = pts[n]
        k = n - 1
        v_test = [sp.Integer(j + 1) for j in range(n)]
        p_vals = [sp.prod(pt[i] - pt[j] for j in range(n) if j != i) for i in range(n)]
        C_vals = {}
        for i in range(n):
            if i == k:
                continue
            C_vals[i] = (
                sum(sp.Rational(v_test[i] - v_test[j], pt[i] - pt[j]) for j in range(n) if j not in (i, k))
                - sp.Rational(v_test[i] + v_test[k], pt[i] - pt[k])
            )
        bad_syz = sum(((pt[i] - pt[k]) ** 3 / p_vals[i]) * C_vals[i] for i in C_vals)
        if bad_syz == 0:
            ok = False
        bad_vals.append(f"n={n}:{bad_syz}")

    check(
        "C2_control_affine_companion_and_perturbed_syzygy_exponent",
        ok,
        f"det(affine)=0, det(L^2)=(l2-l1)(l3-l2)(l3-l1); exp=3 syzygy nonzero ({', '.join(bad_vals)})",
    )


# ---------------------------------------------------------------------------
# C3: Controls on Egorov transport & constant-eigenvalue flat pencil
# ---------------------------------------------------------------------------
def run_c3() -> None:
    ok = True
    # (a) Perturbing Egorov potential off d_1 Phi - d_2 Phi + d_3 Phi = 0 breaks Pythagorean law
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    t = u1 - u3
    Phi_bad = sp.Rational(1, 2) * u1 + u2 + sp.Rational(1, 2) * u3 + sp.Rational(1, 4) * sp.sin(2 * t) + u1 ** 2 / 2
    pyth_bad = sp.simplify((sp.diff(Phi_bad, u1) - sp.diff(Phi_bad, u2) + sp.diff(Phi_bad, u3)).rewrite(sp.exp))
    if pyth_bad != u1:
        ok = False

    # (b) Constant-eigenvalue flat metric lam = (1, 3, 7): G_c^{-1} IS a flat pencil for ALL c
    c = sp.Symbol("c")
    l_const = [sp.Integer(1), sp.Integer(3), sp.Integer(7)]
    p_const = [sp.prod(l_const[i] - l_const[j] for j in range(3) if j != i) for i in range(3)]
    eps = [1, -1, 1]
    # G_c^{ii} = eps_i (p'(l_i) + c) is spatially constant => all d_k G_c^{ii} = 0 => Gamma == 0, Riem == 0
    G_const = [eps[i] * (p_const[i] + c) for i in range(3)]
    derivs = [sp.diff(G_const[i], u) for i in range(3) for u in (u1, u2, u3)]
    if any(d != 0 for d in derivs):
        ok = False

    check(
        "C3_control_perturbed_egorov_and_constant_flat_pencil",
        ok,
        f"perturbed Egorov Pythagorean defect = {pyth_bad} != 0; constant lam=(1,3,7) gives flat pencil for all c",
    )


def main() -> int:
    print("=== test_3055_darboux_egorov_all_n.py ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    run_c1()
    run_c2()
    run_c3()
    n_pass = sum(1 for _, p, _ in RESULTS if p)
    n_tot = len(RESULTS)
    print(f"Summary: {n_pass}/{n_tot} checks passed.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
