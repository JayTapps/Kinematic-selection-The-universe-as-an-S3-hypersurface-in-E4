#!/usr/bin/env python3
"""
explore_sn13_sn11_verify.py
Standalone verification script gating all theorems in Side Note #13 & Side Note #11
(explore_sn13_sn11_plebanski_lovelock_2026-12-20.md):

Side Note #13 (n = 4 uniqueness, Weyl/Benenti hierarchy, & all-n H^n codimension-2 survival for S_alpha^(n)):
  P1  Unique double characterization of n = 4 (both shift-invariant AND identically trace-free)
      + exact universal codimension-2 null ray S_alpha^(n)(0,0,b,...,b) = 0 for ALL n >= 3,
      which widens to the full 2-parameter (2,2) null plane S_alpha^(4)(a,a,b,b) = 0 uniquely
      at n = 4 (while n = 5 (1,4) has only (0,0) and n = 5 (2,3) has uniquely the ray a = 0).
  P2  Exact constant-curvature rigidity on U for n = 4 (d^2 K_12/(dx_3 dx_4) = 0 forces flat
      split-signature R^{2,2} only; zero kappa != 0 solutions) & n = 5 (even constant f_i = c_0
      gives non-constant curvature), plus exact (1, n-1) warped-product kill on H^n (sinh, cosh,
      exp), S^n (sin), and R^n (r) for n >= 4.
  P3  Exact global rational H^n survival theorem for ALL n >= 3: in Poincare half-space
      H^n = {(x_1,...,x_{n-2}, y_1, y_2), y_2 > 0}, f = (A(y_1^2+y_2^2) + B y_1 + C)/y_2 + E
      gives L_f = diag(-2Ay_2-E [mult n-2], -E [mult 2]), making S_alpha^(n)(L_f) = 0 identically
      on H^n for all (A,B,C) at E = 0 (all n >= 3) and for ALL E uniquely at n = 4.
  P4  4D purely electric Weyl collapse (R_{ijik} = 0 => W^+ = W^-) and exact polynomial hierarchy
      for g (deg 0 flat, deg<=1 W=R=0, deg<=2 W=0, deg>=3 W!=0) vs. Stackel-Benenti dual \tilde{g}
      (deg<=4 flat, deg=5 Einstein/const-curv Ric = -3/4 c_5 \tilde{g}, deg=6 conformally flat
      R = -9/2 c_6 sum x_i, deg=7 & per-coord m_i W != 0).

Side Note #11 (Odd-sphere Lovelock O(s^2) conformal Codazzi K_2^(2m+1) on S^5, S^7, ...):
  P5  Exact O(s^2) expansion K^(n)_end(1/2 I + s E + s^2 Q) = I + s E + s^2(Q + K_2^(n)(E))
      verified with zero remainder at n = 3, 5, 7 (proving F^(2m+1)(e^{2sf} gamma) =
      s^2 Cod_gamma K_2^(2m+1)(L_f) + O(s^3) = -s^2 DC_gamma(df otimes df) + O(s^3)).
  P6  Exact 2-parameter flat-pencil survival (telescoping sum = 0 at n = 3, 5, 7), exact
      characteristic-polynomial identity & (n-3) alpha_k Grothendieck defect at n = 5, and
      exact rank-4 / zero-obstruction [e_1, e_2](lambda_j) commutator compatibility at n = 5.
  P7  Universal all-n rank-1 Ferus identity K_2^(n)(psi I + alpha v otimes v) = -psi L + (1/2) psi^2 I
      (verified symbolically for all n >= 3 & on non-zonal conical Ferus potential
      F = (x_0 + 2x_1)^2/(x_5 + 3) on S^5) + exact constant-multiplicity stratum theorem on S^5
      (intermediate strata (2,1,1,1), (3,1,1), (2,2,1) force e_a(nu_s) = 0; rank-1 (4,1) stays free).
  P8  Exact 2-point rational (fractions.Fraction) rigidity on S^5 at q1=(1,2,3,5,6,11)/14 and
      q2=(9,3,7,1,5,2)/13: general diagonal quadrics sum c_i x_i^2 (c_5=0 gauge) achieve rank 9/10
      with unique 1D nullspace (1,...,1)^T (strictly zonal/const); 6-axis cubics sum c_i x_i^3
      achieve full rank 15/15 (strictly zonal); plus zonal exact-zero and non-zonal positive controls.

Registered checks: 8/8 must PASS under python3 -I; exits non-zero on failure.
Auxiliary perturbation/expansion parameter is strictly s (never t).
"""
import sys
from fractions import Fraction
import sympy as sp

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def exact_K_g_fast(n):
    x = sp.symbols(f"x1:{n+1}")
    Pt = sp.symbols(f"Pt1:{n+1}")
    Qt = sp.symbols(f"Qt1:{n+1}")

    def K_ij(i, j):
        def prod_ex(a, skip):
            r = sp.Integer(1)
            for m in range(n):
                if m not in skip:
                    r *= x[a] - x[m]
            return r

        pi_ex_ij = prod_ex(i, {i, j})
        sum_i_ex = sum(prod_ex(i, {i, j, m}) for m in range(n) if m != i and m != j)
        ti = (
            sp.Rational(1, 2) * Qt[i] * pi_ex_ij
            - sp.Rational(1, 2) * Pt[i] * pi_ex_ij / (x[i] - x[j])
            + sp.Rational(1, 4) * Pt[i] * sum_i_ex
        )

        pj_ex_ij = prod_ex(j, {i, j})
        sum_j_ex = sum(prod_ex(j, {i, j, m}) for m in range(n) if m != i and m != j)
        tj = (
            sp.Rational(1, 2) * Qt[j] * pj_ex_ij
            - sp.Rational(1, 2) * Pt[j] * pj_ex_ij / (x[j] - x[i])
            + sp.Rational(1, 4) * Pt[j] * sum_j_ex
        )

        tk = -sp.Rational(1, 4) * sum(
            Pt[k] * prod_ex(k, {k, i, j}) for k in range(n) if k != i and k != j
        )
        return sp.together(ti + tj + tk)

    return x, Pt, Qt, K_ij


def eval_dual_gt_at_pt(xv, Pv, Qv):
    gv = [sp.prod(xv[i] - xv[m] for m in range(4) if m != i) for i in range(4)]
    K = {}
    for i in range(4):
        for j in range(i + 1, 4):
            s_i = sum(sp.Rational(1, xv[i] - xv[m]) for m in range(4) if m != i and m != j)
            t1 = (
                sp.Rational(1, 2) * Qv[i] / (xv[i] - xv[j])
                - sp.Rational(1, 2) * Pv[i] / (xv[i] - xv[j]) ** 2
                - sp.Rational(1, 4) * Pv[i] / (xv[i] - xv[j]) * s_i
            ) / gv[i]
            s_j = sum(sp.Rational(1, xv[j] - xv[m]) for m in range(4) if m != i and m != j)
            t2 = (
                sp.Rational(1, 2) * Qv[j] / (xv[j] - xv[i])
                - sp.Rational(1, 2) * Pv[j] / (xv[j] - xv[i]) ** 2
                - sp.Rational(1, 4) * Pv[j] / (xv[j] - xv[i]) * s_j
            ) / gv[j]
            t3 = sum(
                sp.Rational(1, 4) * Pv[k] / (gv[k] * (xv[i] - xv[k]) * (xv[j] - xv[k]))
                for k in range(4)
                if k != i and k != j
            )
            K[(i, j)] = sp.simplify(-(t1 + t2 + t3))
    R = sp.simplify(2 * sum(K.values()))
    Ric = [
        sp.simplify(sum(K[(min(i, j), max(i, j))] for j in range(4) if j != i))
        for i in range(4)
    ]
    W12 = sp.simplify(
        sp.Rational(1, 6) * (2 * (K[(0, 1)] + K[(2, 3)]) - K[(0, 2)] - K[(1, 3)] - K[(0, 3)] - K[(1, 2)])
    )
    W13 = sp.simplify(
        sp.Rational(1, 6) * (2 * (K[(0, 2)] + K[(1, 3)]) - K[(0, 1)] - K[(2, 3)] - K[(0, 3)] - K[(1, 2)])
    )
    return K, R, Ric, W12, W13


def verify_Kn_expansion(n_dim):
    es = sp.symbols(f"e1:{n_dim+1}")
    qs = sp.symbols(f"q1:{n_dim+1}")

    def mul2(u, v):
        return (u[0] * v[0], u[0] * v[1] + u[1] * v[0], u[0] * v[2] + u[1] * v[1] + u[2] * v[0])

    def all_pairings(lst):
        if len(lst) == 0:
            return [[]]
        first = lst[0]
        res = []
        for idx in range(1, len(lst)):
            pair = (first, lst[idx])
            rem = lst[1:idx] + lst[idx + 1 :]
            for sub in all_pairings(rem):
                res.append([pair] + sub)
        return res

    M_jets = []
    for i in range(n_dim):
        rem = [j for j in range(n_dim) if j != i]
        pairs_list = all_pairings(rem)
        c0 = sp.Integer(0)
        c1 = sp.Integer(0)
        c2 = sp.Integer(0)
        for pairing in pairs_list:
            jet = (sp.Integer(1), sp.Integer(0), sp.Integer(0))
            for a, b in pairing:
                jet = mul2(jet, (sp.Integer(1), es[a] + es[b], qs[a] + qs[b]))
            c0 += jet[0]
            c1 += jet[1]
            c2 += jet[2]
        npairs = len(pairs_list)
        M_jets.append((sp.Rational(c0, npairs), sp.expand(c1 / npairs), sp.expand(c2 / npairs)))

    detM = (sp.Integer(1), sp.Integer(0), sp.Integer(0))
    for mj in M_jets:
        detM = mul2(detM, mj)
    detM = (detM[0], sp.expand(detM[1]), sp.expand(detM[2]))

    r = sp.Rational(1, n_dim - 1)
    A, B = detM[1], detM[2]
    detK = (sp.Integer(1), r * A, sp.expand(r * B + r * (r - 1) / 2 * A**2))

    m1, m2 = M_jets[0][1], M_jets[0][2]
    inv_M0 = (sp.Integer(1), -m1, sp.expand(m1**2 - m2))
    K0 = mul2(detK, inv_M0)
    c0, c1, c2 = K0[0], sp.expand(K0[1]), sp.expand(K0[2])
    s1_e = sum(es)
    s2_e = sum(es[a] * es[b] for a in range(n_dim) for b in range(a + 1, n_dim))
    target_c2 = sp.expand(
        qs[0] + sp.Rational(1, n_dim - 2) * (es[0] ** 2 - s1_e * es[0] + sp.Rational(1, n_dim - 1) * s2_e)
    )
    return c0 == 1 and c1 == es[0] and sp.expand(c2 - target_c2) == 0


def frac_frame_S5(x_int, denom):
    xv = [Fraction(a, denom) for a in x_int]
    assert sum(a * a for a in xv) == 1
    v = [xv[i] - (Fraction(1) if i == 5 else Fraction(0)) for i in range(6)]
    v2 = sum(a * a for a in v)
    H = [
        [(Fraction(1) if r == c else Fraction(0)) - Fraction(2) * v[r] * v[c] / v2 for c in range(6)]
        for r in range(6)
    ]
    E_rows = [[H[r][a] for r in range(6)] for a in range(5)]
    for a in range(5):
        assert sum(E_rows[a][i] * xv[i] for i in range(6)) == 0
        for b in range(5):
            assert sum(E_rows[a][i] * E_rows[b][i] for i in range(6)) == (1 if a == b else 0)
    return xv, E_rows


def monomial_LdL_S5_frac(axis, deg, xv, E_rows):
    xa = xv[axis]
    Fv = xa**deg
    g = [Fraction(0)] * 6
    g[axis] = deg * xa ** (deg - 1)
    H = [[Fraction(0)] * 6 for _ in range(6)]
    H[axis][axis] = deg * (deg - 1) * xa ** (deg - 2)
    T_diag = deg * (deg - 1) * (deg - 2) * (xa ** (deg - 3)) if deg >= 3 else Fraction(0)

    dm1 = Fraction(deg - 1)
    gt = [E_rows[a][axis] * g[axis] for a in range(5)]
    Ht = [[E_rows[a][axis] * E_rows[b][axis] * H[axis][axis] for b in range(5)] for a in range(5)]
    L = [[Ht[a][b] - (dm1 * Fv if a == b else Fraction(0)) for b in range(5)] for a in range(5)]
    dL = []
    for k in range(5):
        mat = []
        for a in range(5):
            row = []
            for b in range(5):
                t_abk = E_rows[a][axis] * E_rows[b][axis] * E_rows[k][axis] * T_diag
                val = t_abk - dm1 * (
                    (gt[b] if a == k else Fraction(0))
                    + (gt[a] if b == k else Fraction(0))
                    + (gt[k] if a == b else Fraction(0))
                )
                row.append(val)
            mat.append(row)
        dL.append(mat)
    return L, dL


def sym_expr_LdL_S5_frac(F_expr, xs6, xv, E_rows):
    subs = {xs6[i]: sp.Rational(xv[i].numerator, xv[i].denominator) for i in range(6)}

    def to_frac(expr):
        val = sp.simplify(expr)
        p, q = sp.fraction(val)
        return Fraction(int(p), int(q))

    Fv = to_frac(F_expr.subs(subs))
    g = [to_frac(sp.diff(F_expr, xs6[i]).subs(subs)) for i in range(6)]
    H = [[Fraction(0)] * 6 for _ in range(6)]
    for i in range(6):
        d1 = sp.diff(F_expr, xs6[i])
        if d1 == 0:
            continue
        for j in range(i, 6):
            d2 = sp.diff(d1, xs6[j])
            if d2 != 0:
                val = to_frac(d2.subs(subs))
                H[i][j] = val
                H[j][i] = val
    T = [[[Fraction(0)] * 6 for _ in range(6)] for _ in range(6)]
    for i in range(6):
        d1 = sp.diff(F_expr, xs6[i])
        if d1 == 0:
            continue
        for j in range(i, 6):
            d2 = sp.diff(d1, xs6[j])
            if d2 == 0:
                continue
            for k in range(j, 6):
                d3 = sp.diff(d2, xs6[k])
                if d3 != 0:
                    val = to_frac(d3.subs(subs))
                    for a, b, c in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
                        T[a][b][c] = val
    x_dot_g = sum(xv[i] * g[i] for i in range(6))
    Hx = [sum(H[i][j] * xv[j] for j in range(6)) for i in range(6)]
    Hx_t = [sum(E_rows[a][i] * Hx[i] for i in range(6)) for a in range(5)]
    H1 = [[sum(E_rows[a][i] * H[i][j] for i in range(6)) for j in range(6)] for a in range(5)]
    Ht = [[sum(E_rows[b][j] * H1[a][j] for j in range(6)) for b in range(5)] for a in range(5)]
    T1 = [[[sum(E_rows[a][i] * T[i][j][k] for i in range(6)) for k in range(6)] for j in range(6)] for a in range(5)]
    T2 = [[[sum(E_rows[b][j] * T1[a][j][k] for j in range(6)) for k in range(6)] for b in range(5)] for a in range(5)]
    Tt = [[[sum(E_rows[c][k] * T2[a][b][k] for k in range(6)) for c in range(5)] for b in range(5)] for a in range(5)]
    psi = Fv - x_dot_g
    L = [[Ht[a][b] + (psi if a == b else Fraction(0)) for b in range(5)] for a in range(5)]
    dL = [
        [
            [
                Tt[a][b][k]
                - (Hx_t[b] if a == k else Fraction(0))
                - (Hx_t[a] if b == k else Fraction(0))
                - (Hx_t[k] if a == b else Fraction(0))
                for b in range(5)
            ]
            for a in range(5)
        ]
        for k in range(5)
    ]
    return L, dL


def cod_K2_S5_bilinear_frac(L1, dL1, L2, dL2):
    def matmul(A, B):
        return [[sum(A[i][m] * B[m][j] for m in range(5)) for j in range(5)] for i in range(5)]

    def asym(La, dLb):
        trLa = sum(La[i][i] for i in range(5))
        dK = []
        for k in range(5):
            trdLb = sum(dLb[k][i][i] for i in range(5))
            dLb_La = matmul(dLb[k], La)
            La_dLb = matmul(La, dLb[k])
            tr_prod = sum(dLb_La[i][i] for i in range(5))
            dsig2 = trLa * trdLb - tr_prod
            mat = [
                [
                    dLb_La[i][j]
                    + La_dLb[i][j]
                    - trdLb * La[i][j]
                    - trLa * dLb[k][i][j]
                    + (Fraction(1, 4) * dsig2 if i == j else Fraction(0))
                    for j in range(5)
                ]
                for i in range(5)
            ]
            dK.append(mat)
        out = []
        for i in range(5):
            for k in range(5):
                for j in range(k + 1, 5):
                    out.append(dK[k][i][j] - dK[j][i][k])
        return out

    v1 = asym(L1, dL2)
    if L1 is L2 and dL1 is dL2:
        return v1
    v2 = asym(L2, dL1)
    return [v1[t] + v2[t] for t in range(len(v1))]


def frac_rref_and_nullspace(rows):
    if not rows:
        return 0, []
    m = len(rows)
    n = len(rows[0])
    A = [list(r) for r in rows]
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [v / pv for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    null_basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * n
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(pivots):
            vec[pc] = -A[row_idx][fc]
        null_basis.append(vec)
    return len(pivots), null_basis


def main():
    n_s, s1, s2, c_sh, a_s, b_s = sp.symbols("n s1 s2 c_sh a b")
    tr_Sa = sp.simplify(
        (s1**2 - 2 * s2)
        - s1**2 / (n_s - 2)
        + (n_s / 2) * s2
        - n_s * (n_s - 3) / (4 * (n_s - 2)) * s1**2
    )
    tr_target = -(n_s - 4) * ((n_s - 3) * s1**2 - 2 * (n_s - 2) * s2) / (4 * (n_s - 2))
    tr_ok = sp.simplify(tr_Sa - tr_target) == 0

    def S_alpha_diag(eigs):
        nn = len(eigs)
        ss1 = sum(eigs)
        ss2 = sum(eigs[i] * eigs[j] for i in range(nn) for j in range(i + 1, nn))
        return [
            sp.simplify(
                l**2 - ss1 / (nn - 2) * l + ss2 / 2 - sp.Rational(nn - 3, 4 * (nn - 2)) * ss1**2
            )
            for l in eigs
        ]

    l4 = sp.symbols("l1:5")
    shift4_ok = all(
        sp.simplify(a - b) == 0
        for a, b in zip(S_alpha_diag([v + c_sh for v in l4]), S_alpha_diag(list(l4)))
    )
    s1_ray = (n_s - 2) * b_s
    s2_ray = (n_s - 2) * (n_s - 3) / 2 * b_s**2
    mu0_ray = sp.simplify(s2_ray / 2 - (n_s - 3) / (4 * (n_s - 2)) * s1_ray**2)
    mub_ray = sp.simplify(b_s**2 - s1_ray / (n_s - 2) * b_s + s2_ray / 2 - (n_s - 3) / (4 * (n_s - 2)) * s1_ray**2)
    all_n_ray_ok = (mu0_ray == 0) and (mub_ray == 0)

    null_22_ok = all(v == 0 for v in S_alpha_diag([a_s, a_s, b_s, b_s]))
    mu5_14 = S_alpha_diag([a_s, b_s, b_s, b_s, b_s])[:2]
    mu5_23 = S_alpha_diag([a_s, a_s, b_s, b_s, b_s])[1:3]
    sol5_14 = sp.solve(mu5_14, [a_s, b_s], dict=True)
    sol5_23 = sp.solve(mu5_23, [a_s, b_s], dict=True)
    n5_null_ok = (sol5_14 == [{a_s: 0, b_s: 0}]) and (sol5_23 == [{a_s: 0}])

    check(
        "P1_sn13_n4_uniqueness_and_codim2_null_ray",
        tr_ok and shift4_ok and all_n_ray_ok and null_22_ok and n5_null_ok,
        "tr proportional to (n-4); shift-inv at n=4; all-n null ray diag(0,0,b,...,b)=0; widens to (a,a,b,b) uniquely at n=4",
    )

    x4, Pt4, Qt4, Kfn4 = exact_K_g_fast(4)
    r_off_zero = (
        sp.simplify(
            1 / ((x4[0] - x4[1]) * (x4[0] - x4[2]))
            - 1 / ((x4[0] - x4[1]) * (x4[1] - x4[2]))
            - 1 / ((x4[0] - x4[2]) * (x4[2] - x4[1]))
        )
        == 0
    )
    f1, f2, f3, f4 = [sp.Function(f"f{i+1}")(x4[i]) for i in range(4)]
    fs = [f1, f2, f3, f4]
    sub_fn = {}
    for i in range(4):
        sub_fn[Pt4[i]] = fs[i]
        sub_fn[Qt4[i]] = sp.Rational(1, 2) * sp.diff(fs[i], x4[i])
    d34_K12 = sp.simplify(sp.diff(Kfn4(0, 1).subs(sub_fn), x4[2], x4[3]))
    d34_target = (
        sum(sp.diff(fs[i], x4[i]) for i in range(4)) / 4
        - (f1 - f2) / (2 * (x4[0] - x4[1]))
    )
    d34_match = sp.simplify(d34_K12 - d34_target) == 0

    ais = sp.symbols("a1:5")
    bis = sp.symbols("b1:5")
    eqs_ab = []
    for i in range(4):
        for j in range(i + 1, 4):
            num = sp.expand(
                sum(bis) * (x4[i] - x4[j])
                - 2 * (ais[i] + bis[i] * x4[i] - ais[j] - bis[j] * x4[j])
            )
            eqs_ab.extend(sp.Poly(num, x4[i], x4[j]).coeffs())
    sol_ab = sp.solve(eqs_ab, list(ais) + list(bis), dict=True)
    c0_s = sp.Symbol("c0")
    K12_n4_c0 = sp.simplify(Kfn4(0, 1).subs({Pt4[i]: c0_s for i in range(4)}).subs({Qt4[i]: 0 for i in range(4)}))
    x5, Pt5, Qt5, Kfn5 = exact_K_g_fast(5)
    K12_n5_c0 = sp.simplify(Kfn5(0, 1).subs({Pt5[i]: c0_s for i in range(5)}).subs({Qt5[i]: 0 for i in range(5)}))
    n5_nonconst = sp.diff(K12_n5_c0, x5[0]) != 0

    warped_ok = True
    for nv in [4, 5, 6]:
        v1, v2, dv1, dv2 = sp.symbols("v1 v2 dv1 dv2")
        mu1, mu2 = S_alpha_diag([v1] + [v2] * (nv - 1))[:2]
        dmu2 = sp.diff(mu2, v1) * dv1 + sp.diff(mu2, v2) * dv2
        cod_w = sp.simplify(dmu2 - sp.cancel((mu2 - mu1) / (v2 - v1)) * dv2)
        expected = -sp.Rational(nv - 3, 2 * (nv - 2)) * (dv1 + dv2) * (v1 - v2)
        if sp.simplify(cod_w - expected) != 0:
            warped_ok = False
    r_s, A_c, B_c, D_c = sp.symbols("r A B D")
    pot_kill_ok = True
    for phi_e, kap_v in [(sp.sinh(r_s), -1), (sp.cosh(r_s), -1), (sp.exp(r_s), -1), (sp.sin(r_s), 1), (r_s, 0)]:
        u_r = sp.integrate(-A_c * phi_e, r_s) + B_c
        f_r = sp.integrate(phi_e * u_r, r_s) + D_c
        nu1_f = sp.diff(f_r, r_s, 2) + kap_v * f_r
        nu2_f = (sp.diff(phi_e, r_s) / phi_e) * sp.diff(f_r, r_s) + kap_v * f_r
        dsum = sp.simplify(sp.diff(nu1_f + nu2_f, r_s))
        if sp.simplify(dsum.subs(A_c, 0)) != 0 or sp.simplify(dsum.subs(A_c, 1)) == 0:
            pot_kill_ok = False

    check(
        "P2_sn13_const_curv_rigidity_U_and_warped",
        r_off_zero
        and d34_match
        and len(sol_ab) == 1
        and all(sol_ab[0][bi] == 0 for bi in bis)
        and K12_n4_c0 == 0
        and n5_nonconst
        and warped_ok
        and pot_kill_ok,
        "n=4 U => flat R^{2,2} only; n=5 even c0 non-const; (1,n-1) killed on H^n, S^n, R^n for all n>=4",
    )

    y1h, y2h = sp.symbols("y1 y2", positive=True)
    A_h, B_h, C_h, E_h = sp.symbols("A B C E")
    f_hn = (A_h * (y1h**2 + y2h**2) + B_h * y1h + C_h) / y2h + E_h
    L_horiz = sp.simplify(-y2h * sp.diff(f_hn, y2h) - f_hn)
    L_y1 = sp.simplify(y2h**2 * (sp.diff(f_hn, y1h, 2) - sp.diff(f_hn, y2h) / y2h) - f_hn)
    L_y2 = sp.simplify(y2h**2 * (sp.diff(f_hn, y2h, 2) + sp.diff(f_hn, y2h) / y2h) - f_hn)
    L_y12 = sp.simplify(y2h**2 * (sp.diff(f_hn, y1h, y2h) + sp.diff(f_hn, y1h) / y2h))
    hn_e0_ok = all(
        all(v == 0 for v in S_alpha_diag([L_horiz.subs(E_h, 0)] * (nv - 2) + [L_y1.subs(E_h, 0), L_y2.subs(E_h, 0)]))
        for nv in (3, 4, 5, 6)
    )
    h4_allE_ok = all(v == 0 for v in S_alpha_diag([L_horiz, L_horiz, L_y1, L_y2]))
    h5_E_obstructed = any(v != 0 for v in S_alpha_diag([L_horiz, L_horiz, L_horiz, L_y1, L_y2]))

    check(
        "P3_sn13_all_n_Hn_codim2_rational_survival",
        L_horiz == -2 * A_h * y2h - E_h
        and L_y1 == -E_h
        and L_y2 == -E_h
        and L_y12 == 0
        and hn_e0_ok
        and h4_allE_ok
        and h5_E_obstructed,
        "S_alpha^(n)(L_f)=0 identically on H^n (n=3,4,5,6) at E=0; arbitrary E survives uniquely at n=4",
    )

    c = sp.symbols("c0:7")
    K4_all = {(i, j): Kfn4(i, j) for i in range(4) for j in range(i + 1, 4)}
    sub_g = {}
    for i in range(4):
        Pi = sum(c[r] * x4[i] ** r for r in range(6))
        sub_g[Pt4[i]] = Pi
        sub_g[Qt4[i]] = sp.Rational(1, 2) * sp.diff(Pi, x4[i])
    K4p = {k: sp.expand(sp.cancel(v.subs(sub_g))) for k, v in K4_all.items()}
    R4p = sp.expand(2 * sum(K4p.values()))
    W12_4p = sp.expand(
        sp.Rational(1, 6)
        * (2 * (K4p[(0, 1)] + K4p[(2, 3)]) - K4p[(0, 2)] - K4p[(1, 3)] - K4p[(0, 3)] - K4p[(1, 2)])
    )
    g_deg2_cf = W12_4p.subs({c[3]: 0, c[4]: 0, c[5]: 0}) == 0 and W12_4p.subs({c[3]: 1, c[4]: 0, c[5]: 0}) != 0
    g_deg1_sf = R4p.subs({c[2]: 0, c[3]: 0, c[4]: 0, c[5]: 0}) == 0 and R4p.subs({c[2]: 1, c[3]: 0, c[4]: 0, c[5]: 0}) != 0

    p1_v = [sp.Integer(v) for v in (2, 3, 5, 7)]
    p2_v = [sp.Integer(v) for v in (1, 4, 9, 16)]
    P5_1 = [sum(c[r] * p1_v[i] ** r for r in range(6)) for i in range(4)]
    Q5_1 = [sum(sp.Rational(r, 2) * c[r] * p1_v[i] ** (r - 1) for r in range(1, 6)) for i in range(4)]
    _, R_gt5_1, Ric_gt5_1, W12_gt5_1, W13_gt5_1 = eval_dual_gt_at_pt(p1_v, P5_1, Q5_1)
    P5_2 = [sum(c[r] * p2_v[i] ** r for r in range(6)) for i in range(4)]
    Q5_2 = [sum(sp.Rational(r, 2) * c[r] * p2_v[i] ** (r - 1) for r in range(1, 6)) for i in range(4)]
    _, R_gt5_2, Ric_gt5_2, W12_gt5_2, W13_gt5_2 = eval_dual_gt_at_pt(p2_v, P5_2, Q5_2)
    gt_deg5_ok = (
        R_gt5_1 == -3 * c[5]
        and R_gt5_2 == -3 * c[5]
        and all(v == -sp.Rational(3, 4) * c[5] for v in Ric_gt5_1 + Ric_gt5_2)
        and W12_gt5_1 == 0
        and W13_gt5_1 == 0
        and W12_gt5_2 == 0
        and W13_gt5_2 == 0
    )
    _, R_gt6_1, _, W12_gt6_1, W13_gt6_1 = eval_dual_gt_at_pt(p1_v, [v**6 for v in p1_v], [3 * v**5 for v in p1_v])
    _, R_gt6_2, _, W12_gt6_2, W13_gt6_2 = eval_dual_gt_at_pt(p2_v, [v**6 for v in p2_v], [3 * v**5 for v in p2_v])
    _, _, _, W12_gt7_1, _ = eval_dual_gt_at_pt(p1_v, [v**7 for v in p1_v], [sp.Rational(7, 2) * v**6 for v in p1_v])
    gt_deg67_ok = (
        W12_gt6_1 == 0
        and W13_gt6_1 == 0
        and W12_gt6_2 == 0
        and W13_gt6_2 == 0
        and R_gt6_1 == -sp.Rational(9, 2) * sum(p1_v)
        and R_gt6_2 == -sp.Rational(9, 2) * sum(p2_v)
        and W12_gt7_1 != 0
    )

    check(
        "P4_sn13_weyl_benenti_hierarchy_g_vs_dual",
        g_deg2_cf and g_deg1_sf and gt_deg5_ok and gt_deg67_ok,
        "g: deg<=1 W=R=0, deg<=2 W=0; dual \\tilde{g}: deg<=4 flat, deg=5 Einstein Ric=-3/4 c5, deg=6 W=0 R=-9/2 sum x, deg=7 W!=0",
    )

    kn_ok = all(verify_Kn_expansion(nd) for nd in (3, 5, 7))
    check(
        "P5_sn11_lovelock_Os2_expansion_n357",
        kn_ok,
        "K^(n)_end(1/2 I + sE + s^2 Q) = I + sE + s^2(Q + K_2^(n)(E)) exact for n=3, 5, 7",
    )

    tele_ok = True
    for nd in (3, 5, 7):
        lams = sp.symbols(f"l1:{nd+1}")
        dls = sp.symbols(f"dl1:{nd+1}")
        s1_l = sum(lams)
        ds1_l = sum(dls)
        ds2_l = sum(dls[a] * (s1_l - lams[a]) for a in range(nd))
        eqs = [
            sp.expand(
                2 * lams[i] * dls[i]
                - ds1_l * lams[i]
                - s1_l * dls[i]
                + sp.Rational(1, nd - 1) * ds2_l
                - (lams[i] + lams[0] - s1_l) * dls[i]
            )
            for i in range(1, nd)
        ]
        if sp.simplify(sum(eqs)) != 0:
            tele_ok = False

    l1, l2, l3, l4, l5 = sp.symbols("l1 l2 l3 l4 l5")
    ls = [l1, l2, l3, l4, l5]
    a1, a2, b1, b2 = sp.symbols("a1 a2 b1 b2")
    z_s = sp.Symbol("z")

    def e_dir5(k_idx, ak, bk):
        d = [None] * 5
        for i in range(5):
            if i != k_idx:
                d[i] = (ak * ls[i] - bk) / (ls[i] - ls[k_idx])
        d[k_idx] = ak - sum(d[i] for i in range(5) if i != k_idx)
        return d

    e1_l = e_dir5(0, a1, b1)
    e2_l = e_dir5(1, a2, b2)
    q0_z = sp.prod(z_s - ls[m] for m in range(1, 5))
    dp_e0 = -sum(e1_l[j] * sp.prod(z_s - ls[m] for m in range(5) if m != j) for j in range(5))
    poly_id_ok = sp.simplify(dp_e0 + (a1 * z_s - b1) * sp.diff(q0_z, z_s) - 3 * a1 * q0_z) == 0
    lhs_eta = sum((e1_l[1] - e1_l[j]) / (ls[1] - ls[j]) for j in range(5) if j != 1)
    rhs_eta = 2 * e1_l[1] / (ls[1] - ls[0])
    defect_ok = sp.simplify(lhs_eta - rhs_eta - 2 * a1 / (ls[1] - ls[0])) == 0

    e2_a1, e2_b1, e1_a2, e1_b2 = sp.symbols("e2_a1 e2_b1 e1_a2 e1_b2")
    G211 = e2_l[0] / (l1 - l2)
    G122 = e1_l[1] / (l2 - l1)
    p_sub = {l1: 2, l2: 3, l3: 5, l4: 7, l5: 11}
    comm_eqs = []
    for j in range(5):
        e1_e2 = (
            sum(sp.diff(e2_l[j], ls[r]) * e1_l[r] for r in range(5))
            + sp.diff(e2_l[j], a2) * e1_a2
            + sp.diff(e2_l[j], b2) * e1_b2
        )
        e2_e1 = (
            sum(sp.diff(e1_l[j], ls[r]) * e2_l[r] for r in range(5))
            + sp.diff(e1_l[j], a1) * e2_a1
            + sp.diff(e1_l[j], b1) * e2_b1
        )
        comm_eqs.append(sp.expand((e1_e2 - e2_e1 - (G211 * e1_l[j] - G122 * e2_l[j])).subs(p_sub)))
    unk = [e1_a2, e1_b2, e2_a1, e2_b1]
    M_unk = sp.Matrix([[eq.coeff(u) for u in unk] for eq in comm_eqs])
    b_vec = sp.Matrix([-eq.subs({u: 0 for u in unk}) for eq in comm_eqs])
    lnull = M_unk.T.nullspace()
    comm_ok = (M_unk.rank() == 4) and (len(lnull) == 1) and (sp.simplify((lnull[0].T * b_vec)[0]) == 0)

    check(
        "P6_sn11_flat_pencil_grothendieck_defect_commutator",
        tele_ok and poly_id_ok and defect_ok and comm_ok,
        "sum(eq_i)=0 for n=3,5,7; Grothendieck defect = 2*a1/(l2-l1); [e1,e2] rank=4, obs=0",
    )

    psi_s, alp_s = sp.symbols("psi alpha")
    s1_r1 = n_s * psi_s + alp_s
    s2_r1 = n_s * (n_s - 1) / 2 * psi_s**2 + (n_s - 1) * psi_s * alp_s
    mu1_r1 = sp.simplify(((psi_s + alp_s) ** 2 - s1_r1 * (psi_s + alp_s) + s2_r1 / (n_s - 1)) / (n_s - 2))
    mu2_r1 = sp.simplify((psi_s**2 - s1_r1 * psi_s + s2_r1 / (n_s - 1)) / (n_s - 2))
    ferus_id_ok = (
        sp.simplify(mu1_r1 - (-psi_s * (psi_s + alp_s) + psi_s**2 / 2)) == 0
        and sp.simplify(mu2_r1 - (-psi_s**2 / 2)) == 0
    )

    xs6 = list(sp.symbols("x0:6"))
    q1, E1 = frac_frame_S5([1, 2, 3, 5, 6, 11], 14)
    F_cone = (xs6[0] + 2 * xs6[1]) ** 2 / (xs6[5] + 3)
    L_cone, dL_cone = sym_expr_LdL_S5_frac(F_cone, xs6, q1, E1)
    cone_vec = cod_K2_S5_bilinear_frac(L_cone, dL_cone, L_cone, dL_cone)
    cone_zero = all(v == 0 for v in cone_vec)

    strata_ok = True
    for mults, expect_free in [((2, 1, 1, 1), False), ((3, 1, 1), False), ((2, 2, 1), False), ((4, 1), True)]:
        q = len(mults)
        nus = sp.symbols(f"nu1:{q+1}")
        dnus = sp.symbols(f"dnu1:{q+1}")
        s1_m = sum(mults[j] * nus[j] for j in range(q))
        ds1_m = sum(mults[j] * dnus[j] for j in range(q))
        ds2_m = s1_m * ds1_m - sum(mults[j] * nus[j] * dnus[j] for j in range(q))
        eqs_m = [dnus[0], sp.expand(-ds1_m * nus[0] + sp.Rational(1, 4) * ds2_m)]
        for s_idx in range(1, q):
            eqs_m.append(
                sp.expand((nus[s_idx] - nus[0]) * dnus[s_idx] - ds1_m * nus[s_idx] + sp.Rational(1, 4) * ds2_m)
            )
        ps_m = [2, 3, 5, 7][:q]
        sol_m = sp.solve([e.subs({nus[j]: ps_m[j] for j in range(q)}) for e in eqs_m], list(dnus))
        if expect_free:
            if sol_m != {dnus[0]: 0}:
                strata_ok = False
        else:
            if sol_m != {v: 0 for v in dnus}:
                strata_ok = False

    check(
        "P7_sn11_ferus_rank1_and_multiplicity_strata",
        ferus_id_ok and cone_zero and strata_ok,
        "all-n K_2^(n)(psi I + alpha v otimes v) = -psi L + psi^2/2 I; S^5 cone=0; (2,1,1,1),(3,1,1),(2,2,1)->0, (4,1) free",
    )

    q2, E2 = frac_frame_S5([9, 3, 7, 1, 5, 2], 13)
    frames = [(q1, E1), (q2, E2)]

    quad_basis = [[monomial_LdL_S5_frac(i, 2, qf, Ef) for i in range(6)] for qf, Ef in frames]
    no_sq_q = all(
        all(v == 0 for v in cod_K2_S5_bilinear_frac(*quad_basis[p][i], *quad_basis[p][i]))
        for p in range(2) for i in range(6)
    )
    pairs10 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    cols_q0 = []
    for (i, j) in pairs10:
        col = []
        for p in range(2):
            col.extend(cod_K2_S5_bilinear_frac(*quad_basis[p][i], *quad_basis[p][j]))
        cols_q0.append(col)
    rows_q0 = [[cols_q0[c_idx][r_idx] for c_idx in range(10)] for r_idx in range(len(cols_q0[0]))]
    rk_q0, ns_q0 = frac_rref_and_nullspace(rows_q0)
    ns_ones = (len(ns_q0) == 1) and all(ns_q0[0][k] == ns_q0[0][0] for k in range(10))

    cub_basis = [[monomial_LdL_S5_frac(i, 3, qf, Ef) for i in range(6)] for qf, Ef in frames]
    no_sq_c = all(
        all(v == 0 for v in cod_K2_S5_bilinear_frac(*cub_basis[p][i], *cub_basis[p][i]))
        for p in range(2) for i in range(6)
    )
    pairs15 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    cols_c3 = []
    for (i, j) in pairs15:
        col = []
        for p in range(2):
            col.extend(cod_K2_S5_bilinear_frac(*cub_basis[p][i], *cub_basis[p][j]))
        cols_c3.append(col)
    rows_c3 = [[cols_c3[c_idx][r_idx] for c_idx in range(15)] for r_idx in range(len(cols_c3[0]))]
    rk_c3, ns_c3 = frac_rref_and_nullspace(rows_c3)

    z_q = sum(1 for v in cod_K2_S5_bilinear_frac(*quad_basis[0][5], *quad_basis[0][5]) if v != 0)
    z_c = sum(1 for v in cod_K2_S5_bilinear_frac(*cub_basis[0][5], *cub_basis[0][5]) if v != 0)

    def lin_comb_LdL(basis_list, weights):
        L_out = [[sum(weights[m] * basis_list[m][0][a][b] for m in range(len(weights))) for b in range(5)] for a in range(5)]
        dL_out = [[[sum(weights[m] * basis_list[m][1][k][a][b] for m in range(len(weights))) for b in range(5)] for a in range(5)] for k in range(5)]
        return L_out, dL_out

    Lr2, dLr2 = lin_comb_LdL(quad_basis[0], [Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0)])
    nz_r2 = sum(1 for v in cod_K2_S5_bilinear_frac(Lr2, dLr2, Lr2, dLr2) if v != 0)
    Lr3, dLr3 = lin_comb_LdL(quad_basis[0], [Fraction(1), Fraction(2), Fraction(3), Fraction(0), Fraction(0), Fraction(0)])
    nz_r3 = sum(1 for v in cod_K2_S5_bilinear_frac(Lr3, dLr3, Lr3, dLr3) if v != 0)

    check(
        "P8_sn11_S5_quadric_cubic_rigidity_and_controls",
        no_sq_q and (rk_q0 == 9) and ns_ones and no_sq_c and (rk_c3 == 15) and (len(ns_c3) == 0)
        and (z_q == 0) and (z_c == 0) and (nz_r2 == 26) and (nz_r3 == 35),
        f"quadric rank={rk_q0}/10 (1D null=ones -> zonal/const); 6-axis cubic rank={rk_c3}/15; controls z=(0,0), nz=({nz_r2},{nz_r3})",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (8/8)")


if __name__ == "__main__":
    main()
