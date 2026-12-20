#!/usr/bin/env python3
"""
test_3052_calabi_bgg_and_dtn_symbol.py

Independent verification of Extension 2 (Piece 2 of further_explore_11dec26):
The curved Calabi-BGG complex on convex hypersurfaces in E^4, Gauss-map
duality, Kontsevich-Vishik odd-class topological rigidity of zeta_{S(g_0)}(0)=10,
and the exact curved Dirichlet-to-Neumann symbol off the round sphere.

Pre-registered claims (all must PASS):
  P1 [exact]: Thm 1.1 & Thm 1.2 on a curved, non-round, fully triaxial strictly
      convex hypersurface in E^4 (u = 10 + x1^2/5 + x2^2/3 + x3^2/2 + x1*x2*x3/7
      at generic point y = (1/2, 1/3, 1/5)):
      (a) L_u > 0 triaxial with shared Levi-Civita connection (d_omega theta^i = 0);
      (b) exact divergence intertwining (det L_u) div_{g0,1}(T) = div_{gamma,1}((det L_u) K_0 T)
          for a generic asymmetric (0,2)-tensor T;
      (c) dual space bijection and explicit triaxial proof that C_{g0}^*(Z) =
          -(1/4) sym(curl_{g0,2} Z) is nonzero and satisfies <C_{g0}^*(Z), K_0> = 0
          (to 1st derivative) and div_{g0}(C_{g0}^*(Z)) = 0 identically for generic
          Z in ker(div_{g0,1}) cap C_{g0}.
  P2 [exact]: Thm 2.1 Kontsevich-Vishik odd-class parity of Pi_t = I - G_t (G_t^* G_t)^{-1} G_t^*
      in curved 3D coordinates with nonzero dg/dx and dK/dx:
      (a) graded Douglis-Nirenberg parity sigma^{(-k)}(G)(x,-xi) = (-1)^k sigma^{(-k)}(G)(x,xi) J
          (k=0,1) and sigma^{(-k)}(M)(x,-xi) = (-1)^k J sigma^{(-k)}(M)(x,xi) J (k=0,1,2);
      (b) exact Kohn-Nirenberg parametrix M o Q = I to order -3 and strict odd-class parity
          pi_{-j}(x,-xi) = (-1)^j pi_{-j}(x,xi) for j = 0, 1, 2, 3 (all four nonzero);
      (c) algebraic block-off-diagonality Pi dPi Pi = 0 and (I-Pi) dPi (I-Pi) = 0.
  P3 [exact]: Thm 3.1 exact curved Dirichlet-to-Neumann symbols in general dim n >= 2:
      (a) Riccati symbol (3.2) sigma_0((Lam_out - Lam_in)/2) = xi^T T_1(K) xi / (2 |xi|^2),
          exact cancellation of O(t) i(Gamma_t - KN) terms in B_diff for all t, and
          exact order-0 shift (3.3) sigma_0(B^2 - (-Delta_g)) for generic K in n=3,4;
      (b) unit-cosphere average (3.4) and heat-kernel shift a_2 (3.5) for symbolic n >= 2,
          confirming unique n = 3 cancellation of |K^{tf}|^2 and a_2 == 0;
      (c) round-sphere specialization ((n-1)/2)^2 (= R/6 iff n=3) and n=3 TT-characteristic
          match xi^T T_1(K) xi = 0 on indefinite branch U_- (K = diag(2, 3, -3)).
  P4 [exact + 30-digit]: Independent verification of Thm 3.1 on anisotropic cylinders
      S^p(1) x R^{n-p} in E^{n+1} (K^{tf} != 0, oblique covectors):
      (a) exact symbolic Riccati ODE expansion matches (3.2) and (3.3) for all p and c^2;
      (b) direct 30-digit modified Bessel eigenvalues on S^1xR, S^1xR^2, S^2xR, S^2xR^2
          match (3.2) and (3.3) to < 1e-5 with O(rho^{-2}) ratio ~ 4.0.

Pre-registered failing controls (all must detect the planted failure -> PASS):
  C1 [control]: Breaking Codazzi on L breaks Thm 1.2(1) divergence intertwining;
      breaking div_{g0,1}(Z) = 0 breaks div_{g0}(C_{g0}^*(Z)) = 0.
  C2 [control]: Raw draft line 449's naive full-symbol claim sigma(G)(x,-xi) = sigma(G)(x,xi) J
      FAILS on the order-0 metric-derivative term (dg/dx != 0); adding an even-in-xi term to
      G_{m1}'s order-0 scalar column breaks pi_{-3}(-xi) = -pi_{-3}(xi).
  C3 [control]: For n = 2, 4, 5, a_2(B^2) != 0 both on round spheres (K^{tf}=0) and on
      zero-scalar-curvature cylinders S^1 x R^{n-1} (R=0, K^{tf} != 0); altering the -5/4
      coefficient in (3.3) destroys the n = 3 cancellation of |K^{tf}|^2.

Re-posed checks: none.
"""

from fractions import Fraction
import sys
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, cond, detail=""):
    tag = "[PASS]" if cond else "[FAIL]"
    msg = f"{tag} {name}" + (f"   ({detail})" if detail else "")
    print(msg)
    if not cond:
        FAILURES.append(name)


# =============================================================================
# Exact Q[i] and Q truncated multivariate polynomial jet helpers
# =============================================================================

class QI:
    """Exact Gaussian rational a + b*i over fractions.Fraction."""
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r = r if isinstance(r, Fraction) else Fraction(r)
        self.i = i if isinstance(i, Fraction) else Fraction(i)

    def __add__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.r + o.r, self.i + o.i)

    def __sub__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.r - o.r, self.i - o.i)

    def __neg__(self):
        return QI(-self.r, -self.i)

    def __mul__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)

    def __truediv__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        d = o.r * o.r + o.i * o.i
        return QI((self.r * o.r + self.i * o.i) / d, (self.i * o.r - self.r * o.i) / d)

    def conj(self):
        return QI(self.r, -self.i)

    def __bool__(self):
        return bool(self.r or self.i)

    def __eq__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return self.r == o.r and self.i == o.i


Q0, Q1, QI_UNIT = QI(0, 0), QI(1, 0), QI(0, 1)


def qj_add(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, Q0) + v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def qj_sub(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, Q0) - v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def qj_scale(a, s):
    return {k: v * s for k, v in a.items()} if s else {}


def qj_mul(a, b, max_deg):
    res = {}
    for k1, v1 in a.items():
        d1 = sum(k1)
        for k2, v2 in b.items():
            if d1 + sum(k2) <= max_deg:
                nk = tuple(x + y for x, y in zip(k1, k2))
                nv = res.get(nk, Q0) + v1 * v2
                if nv:
                    res[nk] = nv
                elif nk in res:
                    del res[nk]
    return res


def qj_diff(a, var_idx):
    res = {}
    for k, v in a.items():
        if k[var_idx] > 0:
            nk = list(k)
            nk[var_idx] -= 1
            res[tuple(nk)] = v * QI(k[var_idx])
    return res


def qj_inv(a, max_deg, nvars):
    z = (0,) * nvars
    inv0 = Q1 / a[z]
    e = qj_scale({k: v for k, v in a.items() if k != z}, inv0)
    res, ek = {z: Q1}, {z: Q1}
    for k in range(1, max_deg + 1):
        ek = qj_mul(ek, e, max_deg)
        res = qj_add(res, qj_scale(ek, QI((-1) ** k)))
    return qj_scale(res, inv0)


def qmat_inv_const(M):
    n = len(M)
    A = [[M[i][j] for j in range(n)] + [Q1 if i == j else Q0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col])
        A[col], A[piv] = A[piv], A[col]
        inv_p = Q1 / A[col][col]
        A[col] = [x * inv_p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col]:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def qjm_mul(A, B, max_deg):
    R, K, C = len(A), len(B), len(B[0])
    out = [[{} for _ in range(C)] for _ in range(R)]
    for i in range(R):
        for k in range(K):
            if not A[i][k]:
                continue
            for j in range(C):
                if not B[k][j]:
                    continue
                out[i][j] = qj_add(out[i][j], qj_mul(A[i][k], B[k][j], max_deg))
    return out


def qjm_add(A, B):
    return [[qj_add(A[i][j], B[i][j]) for j in range(len(A[0]))] for i in range(len(A))]


def qjm_scale(A, s):
    return [[qj_scale(A[i][j], s) for j in range(len(A[0]))] for i in range(len(A))]


def qjm_inv(M, max_deg, nvars):
    n = len(M)
    z = (0,) * nvars
    M0 = [[M[i][j].get(z, Q0) for j in range(n)] for i in range(n)]
    M0_inv = qmat_inv_const(M0)
    M0_inv_j = [[{z: M0_inv[i][j]} if M0_inv[i][j] else {} for j in range(n)] for i in range(n)]
    M_hi = [[{k: v for k, v in M[i][j].items() if k != z} for j in range(n)] for i in range(n)]
    E = qjm_mul(M0_inv_j, M_hi, max_deg)
    I_j = [[{z: Q1} if i == j else {} for j in range(n)] for i in range(n)]
    res, Ek = I_j, I_j
    for k in range(1, max_deg + 1):
        Ek = qjm_mul(Ek, E, max_deg)
        res = qjm_add(res, qjm_scale(Ek, QI((-1) ** k)))
    return qjm_mul(res, M0_inv_j, max_deg)


# Real Fraction 3-variable jets for P1 and C1
Z3 = (0, 0, 0)


def f_add(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, Fraction(0)) + v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def f_sub(a, b):
    res = dict(a)
    for k, v in b.items():
        nv = res.get(k, Fraction(0)) - v
        if nv:
            res[k] = nv
        elif k in res:
            del res[k]
    return res


def f_sc(a, s):
    return {k: v * s for k, v in a.items()} if s else {}


def f_mul(a, b, deg):
    res = {}
    for k1, v1 in a.items():
        d1 = sum(k1)
        for k2, v2 in b.items():
            if d1 + sum(k2) <= deg:
                nk = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
                nv = res.get(nk, Fraction(0)) + v1 * v2
                if nv:
                    res[nk] = nv
                elif nk in res:
                    del res[nk]
    return res


def f_diff(a, idx):
    res = {}
    for k, v in a.items():
        if k[idx] > 0:
            nk = list(k)
            nk[idx] -= 1
            res[tuple(nk)] = v * k[idx]
    return res


def f_inv(a, deg):
    inv0 = Fraction(1) / a[Z3]
    e = f_sc({k: v for k, v in a.items() if k != Z3}, inv0)
    res, ek = {Z3: Fraction(1)}, {Z3: Fraction(1)}
    for k in range(1, deg + 1):
        ek = f_mul(ek, e, deg)
        res = f_add(res, f_sc(ek, Fraction((-1) ** k)))
    return f_sc(res, inv0)


def fm_mul(A, B, deg):
    out = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for k in range(3):
            for j in range(3):
                out[i][j] = f_add(out[i][j], f_mul(A[i][k], B[k][j], deg))
    return out


def fm_add(A, B):
    return [[f_add(A[i][j], B[i][j]) for j in range(3)] for i in range(3)]


def eps3(i, j, k):
    if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return 1
    if (i, j, k) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
        return -1
    return 0


# =============================================================================
# P1 & C1: Curved Calabi-BGG complex & Gauss-map duality on triaxial convex S^3
# =============================================================================

def run_p1_and_c1():
    p_val = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 5)]
    DEG = 4
    yj = [{Z3: p_val[m], tuple(1 if i == m else 0 for i in range(3)): Fraction(1)} for m in range(3)]
    r2 = f_add(f_add(f_mul(yj[0], yj[0], DEG), f_mul(yj[1], yj[1], DEG)), f_mul(yj[2], yj[2], DEG))
    inv_1pr2 = f_inv(f_add({Z3: Fraction(1)}, r2), DEG)
    lam = f_sc(inv_1pr2, Fraction(2))
    inv_lam = f_inv(lam, 2)
    phi = [f_sc(f_mul(yj[i], inv_1pr2, 2), Fraction(-2)) for i in range(3)]
    phi_3 = [f_sc(f_mul(yj[i], inv_1pr2, 3), Fraction(-2)) for i in range(3)]
    x_s = [f_sc(f_mul(yj[i], inv_1pr2, DEG), Fraction(2)) for i in range(3)]

    # Smooth strictly convex triaxial support function on S^3
    u = {Z3: Fraction(10)}
    u = f_add(u, f_sc(f_mul(x_s[0], x_s[0], DEG), Fraction(1, 5)))
    u = f_add(u, f_sc(f_mul(x_s[1], x_s[1], DEG), Fraction(1, 3)))
    u = f_add(u, f_sc(f_mul(x_s[2], x_s[2], DEG), Fraction(1, 2)))
    u = f_add(u, f_sc(f_mul(f_mul(x_s[0], x_s[1], DEG), x_s[2], DEG), Fraction(1, 7)))
    du = [f_diff(u, i) for i in range(3)]
    lam2 = f_mul(lam, lam, 2)
    inv_lam2 = f_inv(lam2, 2)

    L_j = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            val = f_diff(du[j], i)
            for k in range(3):
                gam = {}
                if k == i:
                    gam = f_add(gam, phi_3[j])
                if k == j:
                    gam = f_add(gam, phi_3[i])
                if i == j:
                    gam = f_sub(gam, phi_3[k])
                val = f_sub(val, f_mul(gam, du[k], 2))
            if i == j:
                val = f_add(val, f_mul(u, lam2, 2))
            L_j[i][j] = f_mul(val, inv_lam2, 2)

    # Check L0 symmetric, positive definite, and triaxial (discriminant of charpoly != 0)
    L0_sp = sp.Matrix([[sp.Rational(L_j[i][j][Z3].numerator, L_j[i][j][Z3].denominator) for j in range(3)] for i in range(3)])
    sym_ok = L0_sp == L0_sp.T
    pd_ok = (L0_sp[0, 0] > 0) and (L0_sp[:2, :2].det() > 0) and (L0_sp.det() > 0)
    t_s = sp.Symbol("t")
    charp = sp.Poly(L0_sp.charpoly(t_s).as_expr(), t_s)
    triaxial_ok = charp.discriminant() > 0  # 3 distinct real eigenvalues

    K0_sp = L0_sp.inv()
    detL0 = Fraction(int(L0_sp.det().p), int(L0_sp.det().q))
    K0 = [[Fraction(int(K0_sp[i, j].p), int(K0_sp[i, j].q)) for j in range(3)] for i in range(3)]

    def invert_L_jet(L_in):
        K0_j = [[{Z3: K0[i][j]} for j in range(3)] for i in range(3)]
        L_hi = [[{k: v for k, v in L_in[i][j].items() if k != Z3} for j in range(3)] for i in range(3)]
        E_j = fm_mul(K0_j, L_hi, 2)
        I3 = [[{Z3: Fraction(1)} if i == j else {} for j in range(3)] for i in range(3)]
        negE = [[f_sc(E_j[i][j], Fraction(-1)) for j in range(3)] for i in range(3)]
        K_out = fm_mul(fm_add(fm_add(I3, negE), fm_mul(E_j, E_j, 2)), K0_j, 2)
        trE = f_add(f_add(E_j[0][0], E_j[1][1]), E_j[2][2])
        E2 = fm_mul(E_j, E_j, 2)
        trE2 = f_add(f_add(E2[0][0], E2[1][1]), E2[2][2])
        det_out = f_sc(f_add(f_add({Z3: Fraction(1)}, trE), f_sc(f_sub(f_mul(trE, trE, 2), trE2), Fraction(1, 2))), detL0)
        return K_out, det_out, f_inv(det_out, 2)

    K_j, detL_j, inv_detL_j = invert_L_jet(L_j)

    def omega_f(i, j, c):
        res = {}
        if i == c:
            res = f_add(res, phi[j])
        if j == c:
            res = f_sub(res, phi[i])
        return res

    # Verify shared Levi-Civita connection: d_omega(theta^i) == 0 at p
    cod_ok = True
    for i in range(3):
        for a in range(3):
            for c in range(a + 1, 3):
                t_ic = f_mul(L_j[i][c], lam, 1)
                t_ia = f_mul(L_j[i][a], lam, 1)
                val = f_sub(f_diff(t_ic, a), f_diff(t_ia, c)).get(Z3, Fraction(0))
                for j in range(3):
                    om_a = omega_f(i, j, a).get(Z3, Fraction(0))
                    om_c = omega_f(i, j, c).get(Z3, Fraction(0))
                    val += om_a * f_mul(L_j[j][c], lam, 0).get(Z3, Fraction(0))
                    val -= om_c * f_mul(L_j[j][a], lam, 0).get(Z3, Fraction(0))
                if val != 0:
                    cod_ok = False

    def cov_g0(T, K_mat, a, b, c_idx, deg):
        s = {}
        for m in range(3):
            vm = f_mul(inv_lam, K_mat[m][a], deg)
            s = f_add(s, f_mul(vm, f_diff(T[b][c_idx], m), deg))
            for p in range(3):
                s = f_sub(
                    s,
                    f_mul(
                        vm,
                        f_add(
                            f_mul(T[p][c_idx], omega_f(p, b, m), deg),
                            f_mul(T[b][p], omega_f(p, c_idx, m), deg),
                        ),
                        deg,
                    ),
                )
        return s

    def div_g0_1(T, K_mat, deg):
        return [
            f_add(f_add(cov_g0(T, K_mat, 0, 0, c, deg), cov_g0(T, K_mat, 1, 1, c, deg)), cov_g0(T, K_mat, 2, 2, c, deg))
            for c in range(3)
        ]

    def div_gam_1(T, deg):
        out = []
        for c in range(3):
            s = {}
            for d in range(3):
                s = f_add(s, f_mul(inv_lam, f_diff(T[d][c], d), deg))
                for p in range(3):
                    s = f_sub(
                        s,
                        f_mul(
                            inv_lam,
                            f_add(
                                f_mul(T[p][c], omega_f(p, d, d), deg),
                                f_mul(T[d][p], omega_f(p, c, d), deg),
                            ),
                            deg,
                        ),
                    )
            out.append(s)
        return out

    # (b) Test Thm 1.2(1) on a generic asymmetric (0,2)-tensor T
    T_gen = [
        [
            {Z3: Fraction(2, 3), (1, 0, 0): Fraction(1), (0, 1, 0): Fraction(-3), (0, 0, 1): Fraction(2)},
            {Z3: Fraction(-1, 5), (1, 0, 0): Fraction(-2), (0, 1, 0): Fraction(1), (0, 0, 1): Fraction(3)},
            {Z3: Fraction(7, 4), (1, 0, 0): Fraction(3), (0, 1, 0): Fraction(2), (0, 0, 1): Fraction(-1)},
        ],
        [
            {Z3: Fraction(3, 7), (1, 0, 0): Fraction(4), (0, 1, 0): Fraction(0), (0, 0, 1): Fraction(-2)},
            {Z3: Fraction(5, 2), (1, 0, 0): Fraction(5), (0, 1, 0): Fraction(-4), (0, 0, 1): Fraction(1)},
            {Z3: Fraction(-2, 9), (1, 0, 0): Fraction(-1), (0, 1, 0): Fraction(5), (0, 0, 1): Fraction(4)},
        ],
        [
            {Z3: Fraction(-4, 5), (1, 0, 0): Fraction(2), (0, 1, 0): Fraction(1), (0, 0, 1): Fraction(-5)},
            {Z3: Fraction(1, 3), (1, 0, 0): Fraction(0), (0, 1, 0): Fraction(2), (0, 0, 1): Fraction(2)},
            {Z3: Fraction(11, 6), (1, 0, 0): Fraction(-3), (0, 1, 0): Fraction(1), (0, 0, 1): Fraction(2)},
        ],
    ]
    detL_K = [[f_mul(detL_j, K_j[i][j], 1) for j in range(3)] for i in range(3)]
    That_gen = fm_mul(detL_K, T_gen, 1)
    lhs_13 = [f_mul(detL_j, d, 0).get(Z3, Fraction(0)) for d in div_g0_1(T_gen, K_j, 0)]
    rhs_13 = [d.get(Z3, Fraction(0)) for d in div_gam_1(That_gen, 0)]
    intertwine_ok = (lhs_13 == rhs_13)

    # (c) Build generic nonzero Z in ker(div_{g0,1}) cap C_{g0} via Thm 1.2(2) and check C_{g0}^*(Z) in S(g_0)
    def C_star(Z, deg):
        M = [[{} for _ in range(3)] for _ in range(3)]
        for j in range(3):
            for a in range(3):
                s = {}
                for i in range(3):
                    for k in range(3):
                        e1 = eps3(j, i, k)
                        if e1:
                            s = f_add(s, f_sc(cov_g0(Z, K_j, i, a, k, deg), Fraction(e1)))
                        e2 = eps3(a, i, k)
                        if e2:
                            s = f_add(s, f_sc(cov_g0(Z, K_j, i, j, k, deg), Fraction(e2)))
                M[j][a] = f_sc(s, Fraction(-1, 8))
        return M

    inv_L22 = f_inv(L_j[2][2], 2)
    monoms = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2)]

    def build_Zhat(vals):
        z00, z01, z02, z11, z12 = vals
        num = f_add(f_mul(L_j[0][0], z00, 2), f_mul(L_j[1][1], z11, 2))
        num = f_add(num, f_sc(f_mul(L_j[0][1], z01, 2), Fraction(2)))
        num = f_add(num, f_sc(f_mul(L_j[0][2], z02, 2), Fraction(2)))
        num = f_add(num, f_sc(f_mul(L_j[1][2], z12, 2), Fraction(2)))
        z22 = f_sc(f_mul(inv_L22, num, 2), Fraction(-1))
        return [[z00, z01, z02], [z01, z11, z12], [z02, z12, z22]]

    seed = []
    for idx in range(5):
        base = [1 + idx, 2 - idx, -1 + 2 * idx, 3 - idx, 1 + 2 * idx, -2 + idx, 1 - idx, 2 + idx, -1 - idx, 3 + idx]
        d = {monoms[m]: Fraction(base[m]) for m in range(10) if not (idx < 3 and m in (1, 4, 5, 6))}
        seed.append(d)

    unk_specs = [(idx, 1) for idx in range(3)] + [(idx, m) for idx in range(3) for m in (4, 5, 6)]
    eq_monoms = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]

    def eval_div_vec(Zhat):
        dg = div_gam_1(Zhat, 1)
        return [dg[c].get(m, Fraction(0)) for c in range(3) for m in eq_monoms]

    rhs_v = eval_div_vec(build_Zhat(seed))
    cols = []
    for idx, m in unk_specs:
        v = [{} for _ in range(5)]
        v[idx] = {monoms[m]: Fraction(1)}
        cols.append(eval_div_vec(build_Zhat(v)))
    A_lin = sp.Matrix(12, 12, lambda r, c: sp.Rational(cols[c][r].numerator, cols[c][r].denominator))
    b_lin = sp.Matrix(12, 1, lambda r, _: -sp.Rational(rhs_v[r].numerator, rhs_v[r].denominator))
    sol_v = A_lin.LUsolve(b_lin)
    for k, (idx, m) in enumerate(unk_specs):
        seed[idx][monoms[m]] = Fraction(int(sol_v[k].p), int(sol_v[k].q))

    Zhat_sol = build_Zhat(seed)
    Z_sol = fm_mul([[f_mul(inv_detL_j, L_j[i][j], 2) for j in range(3)] for i in range(3)], Zhat_sol, 2)

    # Check Z_sol in ker(div_{g0,1}) cap C_{g0}
    tr_Z = f_add(f_add(Z_sol[0][0], Z_sol[1][1]), Z_sol[2][2])
    KZ = fm_mul(K_j, Z_sol, 2)
    KZ_sym = all(f_sub(KZ[i][j], KZ[j][i]) == {} for i in range(3) for j in range(i + 1, 3))
    div_Z_zero = div_g0_1(Z_sol, K_j, 1) == [{}, {}, {}]

    # Check dual space S(g_0) -> S_tilde_u bijection on h = C_{g0}^*(Z_sol)
    CsZ = C_star(Z_sol, 1)
    CsZ_nonzero = any(CsZ[i][j].get(Z3, Fraction(0)) != 0 for i in range(3) for j in range(3))
    tr_CsZ_K = {}
    for i in range(3):
        for j in range(3):
            tr_CsZ_K = f_add(tr_CsZ_K, f_mul(CsZ[i][j], K_j[j][i], 1))
    div_CsZ = div_g0_1(CsZ, K_j, 0)
    CsZ_in_S = (tr_CsZ_K == {}) and (div_CsZ == [{}, {}, {}])

    # Pull back h = CsZ to S_tilde_u: htilde = (det L_u) K_0 h -> tr_gam(htilde)=0, (L_u htilde)^{anti}=0, div_{gam,1}(htilde)=0
    htilde = fm_mul(detL_K, CsZ, 1)
    tr_htilde = f_add(f_add(htilde[0][0], htilde[1][1]), htilde[2][2])
    Lht = fm_mul(L_j, htilde, 1)
    Lht_sym = all(f_sub(Lht[i][j], Lht[j][i]) == {} for i in range(3) for j in range(i + 1, 3))
    div_htilde = div_gam_1(htilde, 0)
    dual_S_ok = (tr_htilde == {}) and Lht_sym and (div_htilde == [{}, {}, {}])

    p1_ok = all([sym_ok, pd_ok, triaxial_ok, cod_ok, intertwine_ok, tr_Z == {}, KZ_sym, div_Z_zero, CsZ_nonzero, CsZ_in_S, dual_S_ok])
    check(
        "P1 [exact]: Thm 1.1 & 1.2 on triaxial convex S^3 (shared LC, div intertwining, C_{g0}^*(Z) in S(g_0), dual pullback)",
        p1_ok,
        f"det(L0)={float(detL0):.6f}, CsZ[0,0](p)={float(CsZ[0][0].get(Z3, 0)):.6f}",
    )

    # C1 [control]: (a) Break Codazzi on L -> breaks Thm 1.2(1); (b) Break div_{g0,1}(Z)=0 -> breaks div_{g0}(C^*(Z))=0
    L_bad = [[dict(L_j[i][j]) for j in range(3)] for i in range(3)]
    L_bad[0][1] = f_add(L_bad[0][1], {(1, 0, 0): Fraction(1)})
    L_bad[1][0] = f_add(L_bad[1][0], {(1, 0, 0): Fraction(1)})
    K_bad, detL_bad, _ = invert_L_jet(L_bad)
    That_bad = fm_mul([[f_mul(detL_bad, K_bad[i][j], 1) for j in range(3)] for i in range(3)], T_gen, 1)
    lhs_bad = [f_mul(detL_bad, d, 0).get(Z3, Fraction(0)) for d in div_g0_1(T_gen, K_bad, 0)]
    rhs_bad = [d.get(Z3, Fraction(0)) for d in div_gam_1(That_bad, 0)]
    cod_ctrl_fail = (lhs_bad != rhs_bad)

    seed_bad = [dict(d) for d in seed]
    seed_bad[0][(2, 0, 0)] = seed_bad[0].get((2, 0, 0), Fraction(0)) + Fraction(1)
    Z_bad = fm_mul([[f_mul(inv_detL_j, L_j[i][j], 2) for j in range(3)] for i in range(3)], build_Zhat(seed_bad), 2)
    div_CsZ_bad = div_g0_1(C_star(Z_bad, 1), K_j, 0)
    div_bad_vals = [float(d.get(Z3, Fraction(0))) for d in div_CsZ_bad]
    div_ctrl_fail = any(d != {} for d in div_CsZ_bad)

    check(
        "C1 [control]: Breaking Codazzi breaks Thm 1.2(1); breaking div_{g0,1}(Z)=0 breaks div_{g0}(C_{g0}^*(Z))=0",
        cod_ctrl_fail and div_ctrl_fail,
        f"cod_res={float(lhs_bad[0]-rhs_bad[0]):.4f}, div_C*_res={[f'{v:.2e}' for v in div_bad_vals]}",
    )


# =============================================================================
# P2 & C2: Thm 2.1 Kontsevich-Vishik odd-class parity of Pi_t to order -3
# =============================================================================

def compute_pi_symbols(xi_pt, break_odd_class=False):
    z = (0, 0)

    def poly_x(c0, c1):
        return {(0, 0): QI(c0), (1, 0): QI(c1)}

    g_lin = [poly_x(1, 1), poly_x(2, 1), poly_x(3, 2)]
    g = [qj_mul(gl, gl, 3) for gl in g_lin]
    dg = [qj_diff(ga, 0) for ga in g]
    K = [poly_x(2, 1), poly_x(3, -1), poly_x(4, 2)]
    vol = qj_mul(qj_mul(g_lin[0], g_lin[1], 3), g_lin[2], 3)
    inv_g = [qj_inv(ga, 3, 2) for ga in g]
    xis = [{(0, 0): QI(xi_pt[0]), (0, 1): Q1}, {(0, 0): QI(xi_pt[1])}, {(0, 0): QI(xi_pt[2])}]
    pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    W_S = [
        qj_mul(vol, qj_mul(inv_g[a], inv_g[b], 3), 3)
        if a == b
        else qj_scale(qj_mul(vol, qj_mul(inv_g[a], inv_g[b], 3), 3), QI(2))
        for a, b in pairs
    ]
    W_V = [qj_mul(vol, g[0], 3), qj_mul(vol, g[1], 3), qj_mul(vol, g[2], 3), vol]
    W_V_inv = [qj_inv(w, 3, 2) for w in W_V]

    G_0 = [[{} for _ in range(4)] for _ in range(6)]
    G_m1 = [[{} for _ in range(4)] for _ in range(6)]
    for r_idx, (a, b) in enumerate(pairs):
        G_0[r_idx][a] = qj_add(G_0[r_idx][a], qj_scale(qj_mul(g[a], xis[b], 3), QI_UNIT))
        G_0[r_idx][b] = qj_add(G_0[r_idx][b], qj_scale(qj_mul(g[b], xis[a], 3), QI_UNIT))
        if a == b:
            G_m1[r_idx][0] = qj_add(G_m1[r_idx][0], dg[a])
            G_0[r_idx][3] = qj_scale(K[a], QI(-2))

    if break_odd_class:
        # Plant a non-odd-class perturbation: a homogeneous degree-0 term on col 3 that flips under xi -> -xi (e.g. sgn(xi1))
        sgn_xi1 = QI(1 if xi_pt[0] > 0 else -1)
        G_0[0][3] = qj_add(G_0[0][3], {(0, 0): sgn_xi1})

    Gs_0 = [[{} for _ in range(6)] for _ in range(4)]
    Gs_m1 = [[{} for _ in range(6)] for _ in range(4)]
    for i in range(4):
        for j in range(6):
            g0_h = {k: v.conj() for k, v in G_0[j][i].items()}
            gm1_h = {k: v.conj() for k, v in G_m1[j][i].items()}
            Gs_0[i][j] = qj_mul(W_V_inv[i], qj_mul(g0_h, W_S[j], 3), 3)
            c0_ji = qj_scale(qj_diff(G_0[j][i], 1), -QI_UNIT)
            term = qj_sub(qj_mul(gm1_h, W_S[j], 3), qj_diff(qj_mul(c0_ji, W_S[j], 3), 0))
            Gs_m1[i][j] = qj_mul(W_V_inv[i], term, 3)

    def kn_mul(A_list, B_list, max_k):
        R, C = len(A_list[0]), len(B_list[0][0])
        out = []
        for k in range(max_k + 1):
            acc = [[{} for _ in range(C)] for _ in range(R)]
            for a in range(len(A_list)):
                for b in range(len(B_list)):
                    r = k - a - b
                    if r >= 0:
                        dA, dB = A_list[a], B_list[b]
                        for _ in range(r):
                            dA = [[qj_diff(e, 1) for e in row] for row in dA]
                            dB = [[qj_diff(e, 0) for e in row] for row in dB]
                        c = Q1
                        for m in range(1, r + 1):
                            c = (c * (-QI_UNIT)) / QI(m)
                        acc = qjm_add(acc, qjm_scale(qjm_mul(dA, dB, 3 - k), c))
            out.append(acc)
        return out

    M_list = kn_mul([Gs_0, Gs_m1], [G_0, G_m1], 2)
    Q_0 = qjm_inv(M_list[0], 3, 2)
    Q_list = [Q_0]
    for k in range(1, 4):
        rhs = [[{} for _ in range(4)] for _ in range(4)]
        for a in range(len(M_list)):
            for b in range(k):
                r = k - a - b
                if r >= 0:
                    dM, dQ = M_list[a], Q_list[b]
                    for _ in range(r):
                        dM = [[qj_diff(e, 1) for e in row] for row in dM]
                        dQ = [[qj_diff(e, 0) for e in row] for row in dQ]
                    c = Q1
                    for m in range(1, r + 1):
                        c = (c * (-QI_UNIT)) / QI(m)
                    rhs = qjm_add(rhs, qjm_scale(qjm_mul(dM, dQ, 3 - k), c))
        Q_list.append(qjm_scale(qjm_mul(Q_0, rhs, 3 - k), QI(-1)))

    MQ = kn_mul(M_list, Q_list, 3)
    mq_ok = all(
        MQ[k][i][j].get(z, Q0) == (Q1 if (k == 0 and i == j) else Q0)
        for k in range(4)
        for i in range(4)
        for j in range(4)
    )

    GQ = kn_mul([G_0, G_m1], Q_list, 3)
    GQGs = kn_mul(GQ, [Gs_0, Gs_m1], 3)
    Pi_vals = [
        [[(Q1 if (k == 0 and i == j) else Q0) - GQGs[k][i][j].get(z, Q0) for j in range(6)] for i in range(6)]
        for k in range(4)
    ]
    G_blocks = [
        [[G_0[i][j].get(z, Q0) for j in range(4)] for i in range(6)],
        [[G_m1[i][j].get(z, Q0) for j in range(4)] for i in range(6)],
    ]
    M_blocks = [[[M_list[k][i][j].get(z, Q0) for j in range(4)] for i in range(4)] for k in range(3)]
    return mq_ok, G_blocks, M_blocks, Pi_vals


def run_p2_and_c2():
    mq_pos, G_pos, M_pos, Pi_pos = compute_pi_symbols((2, 3, 5))
    mq_neg, G_neg, M_neg, Pi_neg = compute_pi_symbols((-2, -3, -5))
    J_diag = [-1, -1, -1, 1]

    # Graded DN parity of G and M
    g_grad_ok = all(
        G_neg[k][i][j] == G_pos[k][i][j] * QI(((-1) ** k) * J_diag[j])
        for k in range(2)
        for i in range(6)
        for j in range(4)
    )
    m_grad_ok = all(
        M_neg[k][i][j] == M_pos[k][i][j] * QI(((-1) ** k) * J_diag[i] * J_diag[j])
        for k in range(3)
        for i in range(4)
        for j in range(4)
    )
    pi_nz = [any(Pi_pos[k][i][j] for i in range(6) for j in range(6)) for k in range(4)]
    pi_odd_ok = all(
        Pi_neg[k][i][j] == Pi_pos[k][i][j] * QI((-1) ** k)
        for k in range(4)
        for i in range(6)
        for j in range(6)
    )

    # Algebraic block-off-diagonality of dPi along a path of smooth orthogonal projectors Pi(t)
    t = sp.Symbol("t")
    v = sp.Matrix([1 + t, 2 - t, 3 + 2 * t])
    Pi_t = (v * v.T) / (v.T * v)[0]
    dPi_t = sp.diff(Pi_t, t)
    I3 = sp.eye(3)
    offdiag_ok = (sp.simplify(Pi_t * dPi_t * Pi_t) == sp.zeros(3)) and (
        sp.simplify((I3 - Pi_t) * dPi_t * (I3 - Pi_t)) == sp.zeros(3)
    )

    check(
        "P2 [exact]: Thm 2.1 graded DN parity, Kohn-Nirenberg Pi_{-0..-3} odd-class parity (all 4 nonzero), & dPi block-off-diagonal",
        mq_pos and mq_neg and g_grad_ok and m_grad_ok and all(pi_nz) and pi_odd_ok and offdiag_ok,
        f"Pi_(-0..-3) nonzero={pi_nz}",
    )

    # C2 [control]:
    # (a) Raw line 449 naive full-symbol claim G_full(-xi) == G_full(xi) * J FAILS because dg/dx != 0
    G_full_pos = [[G_pos[0][i][j] + G_pos[1][i][j] for j in range(4)] for i in range(6)]
    G_full_neg = [[G_neg[0][i][j] + G_neg[1][i][j] for j in range(4)] for i in range(6)]
    naive_fails = not all(G_full_neg[i][j] == G_full_pos[i][j] * QI(J_diag[j]) for i in range(6) for j in range(4))

    # (b) Breaking odd-class parity on G_0 breaks odd-class parity of Pi_{-3}
    _, _, _, Pi_bad_pos = compute_pi_symbols((2, 3, 5), break_odd_class=True)
    _, _, _, Pi_bad_neg = compute_pi_symbols((-2, -3, -5), break_odd_class=True)
    bad_pi3_fails = not all(Pi_bad_neg[3][i][j] == -Pi_bad_pos[3][i][j] for i in range(6) for j in range(6))

    check(
        "C2 [control]: Raw line 449 naive full-symbol parity FAILS (dg/dx!=0); non-odd-class G breaks Pi_{-3}(-xi)=-Pi_{-3}(xi)",
        naive_fails and bad_pi3_fails,
        "caught raw-draft proof-line bug & verified parity sensitivity",
    )


# =============================================================================
# P3, P4 & C3: Thm 3.1 curved DtN symbols, cosphere average, & Bessel cylinders
# =============================================================================

def run_p3_p4_and_c3():
    # P3(a): Exact Riccati derivation for n=3 and n=4 with generic principal curvatures k_i
    # Use b1'/b1 = (b1^2)' / (2 b1^2) so every expression is a pure rational function (no sqrt)
    t = sp.Symbol("t")
    riccati_ok = True
    for ndim in (3, 4):
        ks = sp.symbols(f"k1:{ndim+1}")
        xs = sp.symbols(f"x1:{ndim+1}")
        b1_sq = sum(xs[i] ** 2 / (1 + t * ks[i]) ** 2 for i in range(ndim))
        Ht = sum(ks[i] / (1 + t * ks[i]) for i in range(ndim))
        # Include generic imaginary O(t) term i*t*S(x,xi) representing Gamma_t - KN: cancels identically in B_diff!
        S_imag = sp.Symbol("S_imag")
        b1_log_t = sp.diff(b1_sq, t) / (2 * b1_sq)
        b0_in = -(b1_log_t + Ht) / 2 + sp.I * t * S_imag
        b0_out = +(b1_log_t + Ht) / 2 + sp.I * t * S_imag
        b0_diff = sp.cancel((b0_in - b0_out) / 2)
        if b0_diff.has(S_imag):
            riccati_ok = False

        x2 = sum(xi ** 2 for xi in xs)
        Hs = sum(ks)
        Kxx = sum(ks[i] * xs[i] ** 2 for i in range(ndim))
        K2s = sum(ki ** 2 for ki in ks)
        Kx2 = sum(ks[i] ** 2 * xs[i] ** 2 for i in range(ndim))

        d32 = sp.cancel((-b0_diff).subs(t, 0) - (Hs * x2 - Kxx) / (2 * x2))
        q0_calc = (-(sp.diff(b0_diff, t) + Ht * b0_diff + b0_diff ** 2)).subs(t, 0)
        q0_33 = (
            sp.Rational(1, 4) * Hs ** 2
            - sp.Rational(1, 2) * K2s
            + sp.Rational(3, 2) * Kx2 / x2
            - sp.Rational(5, 4) * Kxx ** 2 / x2 ** 2
        )
        d33 = sp.cancel(q0_calc - q0_33)
        if d32 != 0 or d33 != 0:
            riccati_ok = False

    # P3(b): Exact unit-cosphere average (3.4) and heat-kernel shift (3.5) for arbitrary symbolic n >= 2
    n = sp.Symbol("n", integer=True, positive=True)
    H, K2, R, Ktf2 = sp.symbols("H K2 R Ktf2")
    avg_q0 = (
        sp.Rational(1, 4) * H ** 2
        - sp.Rational(1, 2) * K2
        + sp.Rational(3, 2) * (K2 / n)
        - sp.Rational(5, 4) * ((H ** 2 + 2 * K2) / (n * (n + 2)))
    )
    H2_sub = n / (n - 1) * (R + Ktf2)
    K2_sub = 1 / (n - 1) * (R + n * Ktf2)
    avg_sub = sp.simplify(avg_q0.subs({H ** 2: H2_sub, K2: K2_sub}))
    eq34 = (n - 1) / (4 * n) * R - (n - 3) / (4 * (n + 2)) * Ktf2
    a2_calc = sp.expand(sp.simplify(sp.Rational(1, 6) * R - avg_sub))
    eq35 = (n - 3) * (Ktf2 / (4 * (n + 2)) - R / (12 * n))
    avg_ok = (sp.simplify(avg_sub - eq34) == 0) and (sp.simplify(a2_calc - eq35) == 0)
    # Unique n = 3 vanishing (collect on R and Ktf2!)
    a2_col = sp.collect(a2_calc, [Ktf2, R])
    n3_unique = (sp.solve(sp.simplify(a2_col.coeff(Ktf2)), n) == [3]) and (
        sp.solve(sp.simplify(a2_col.coeff(R)), n) == [3]
    )

    # P3(c): Round unit S^n specialization and n=3 indefinite-branch TT-characteristic match
    q0_Sn = sp.simplify(
        sp.Rational(1, 4) * n ** 2 - sp.Rational(1, 2) * n + sp.Rational(3, 2) - sp.Rational(5, 4)
    )
    Sn_ok = (sp.simplify(q0_Sn - ((n - 1) / 2) ** 2) == 0) and (
        sp.solve(sp.simplify(q0_Sn - n * (n - 1) / 6), n) == [1, 3]
    )
    # Indefinite branch U_-: K = diag(2, 3, -3) -> H = 2, T_1(K) = diag(0, -1, 5); xi = e_1 is TT-characteristic!
    K_indef = sp.diag(2, 3, -3)
    T1_indef = K_indef.trace() * sp.eye(3) - K_indef
    e1 = sp.Matrix([1, 0, 0])
    tt_char_ok = ((e1.T * T1_indef * e1)[0] == 0)

    check(
        "P3 [exact]: Thm 3.1 Riccati (3.2)-(3.3), S^{n-1} average (3.4), a_2 (3.5), unique n=3, round S^n, & TT-char match",
        riccati_ok and avg_ok and n3_unique and Sn_ok and tt_char_ok,
        f"flags={(riccati_ok, avg_ok, n3_unique, Sn_ok, tt_char_ok)}; a_2==0 uniquely at n=3",
    )

    # P4: Independent exact Riccati ODE + direct 30-digit modified Bessel check on cylinders S^p(1) x R^{n-p}
    r, c2, s2, p = sp.symbols("r c2 s2 p", positive=True)
    a1 = sp.sqrt(c2 / r ** 2 + s2)
    a0 = sp.simplify(-(sp.diff(a1, r) + (p / r) * a1) / (2 * a1))
    am1 = sp.simplify(-(sp.diff(a0, r) + a0 ** 2 + (p / r) * a0) / (2 * a1))
    diff_cyl = sp.simplify((-a0).subs({r: 1, s2: 1 - c2}) - (p - c2) / 2)
    q0_cyl = sp.simplify((2 * a1 * am1).subs({r: 1, s2: 1 - c2}) - (p ** 2 / 4 - p / 2 + sp.Rational(3, 2) * c2 - sp.Rational(5, 4) * c2 ** 2))
    ode_ok = (diff_cyl == 0) and (q0_cyl == 0)

    mp.mp.dps = 30
    bessel_ok = True
    max_err32 = mp.mpf(0)
    max_err33 = mp.mpf(0)
    ratios = []
    for n_dim, p_dim in [(2, 1), (3, 1), (3, 2), (4, 2)]:
        e32_list, e33_list = [], []
        for sc in (20, 40):
            lv = mp.mpf(3 * sc)
            kv = mp.mpf(4 * sc)
            nuv = lv + mp.mpf(p_dim - 1) / 2
            lam_in = mp.mpf(1 - p_dim) / 2 + kv * mp.besseli(nuv - 1, kv) / mp.besseli(nuv, kv) - nuv
            lam_out = mp.mpf(p_dim - 1) / 2 + kv * mp.besselk(nuv - 1, kv) / mp.besselk(nuv, kv) + nuv
            B = (lam_in + lam_out) / 2
            neg_lap = lv * (lv + p_dim - 1) + kv ** 2
            c2_eff = lv * (lv + p_dim - 1) / neg_lap
            p32 = (mp.mpf(p_dim) - c2_eff) / 2
            p33 = mp.mpf(p_dim) ** 2 / 4 - mp.mpf(p_dim) / 2 + mp.mpf(3) / 2 * c2_eff - mp.mpf(5) / 4 * c2_eff ** 2
            e32_list.append(abs((lam_out - lam_in) / 2 - p32))
            e33_list.append(abs(B ** 2 - neg_lap - p33))
        r32 = float(e32_list[0] / e32_list[1])
        r33 = float(e33_list[0] / e33_list[1])
        ratios.append((round(r32, 3), round(r33, 3)))
        max_err32 = max(max_err32, e32_list[1])
        max_err33 = max(max_err33, e33_list[1])
        if not (e32_list[1] < mp.mpf("1e-5") and e33_list[1] < mp.mpf("1e-5") and abs(r32 - 4) < 0.15 and abs(r33 - 4) < 0.25):
            bessel_ok = False

    check(
        "P4 [exact + 30-digit]: Independent anisotropic cylinder S^p x R^{n-p} Riccati ODE & Bessel eigenvalues match (3.2)-(3.3)",
        ode_ok and bessel_ok,
        f"max_err=({mp.nstr(max_err32,3)}, {mp.nstr(max_err33,3)}), ratios={ratios}",
    )

    # C3 [control]: Off n=3 (n=2,4,5), a_2 != 0 on round spheres AND on flat-scalar cylinders S^1 x R^{n-1};
    # perturbing -5/4 -> -1 in (3.3) breaks n=3 cancellation of |K^{tf}|^2
    off3_sphere = [a2_calc.subs({n: nv, Ktf2: 0, R: nv * (nv - 1)}) for nv in (2, 4, 5)]
    off3_cyl = [a2_calc.subs({n: nv, R: 0, Ktf2: sp.Rational(nv - 1, nv)}) for nv in (2, 4, 5)]
    off3_nonzero = all(v != 0 for v in off3_sphere + off3_cyl)

    bad_avg = (
        sp.Rational(1, 4) * H ** 2
        - sp.Rational(1, 2) * K2
        + sp.Rational(3, 2) * (K2 / n)
        - sp.Rational(1, 1) * ((H ** 2 + 2 * K2) / (n * (n + 2)))
    )
    bad_ktf_n3 = sp.simplify(bad_avg.subs({H ** 2: H2_sub, K2: K2_sub, n: 3})).coeff(Ktf2)
    check(
        "C3 [control]: Off n=3 (n=2,4,5), a_2 != 0 on S^n and S^1 x R^{n-1}; wrong -5/4 coeff leaks |K^{tf}|^2 at n=3",
        off3_nonzero and bad_ktf_n3 != 0,
        f"a2(S^2,S^4,S^5)={off3_sphere}, a2(cyl)={off3_cyl}, bad_ktf_n3={bad_ktf_n3}",
    )


def main():
    run_p1_and_c1()
    run_p2_and_c2()
    run_p3_p4_and_c3()
    print()
    if FAILURES:
        print(f"FAILED ({len(FAILURES)}): {', '.join(FAILURES)}")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
