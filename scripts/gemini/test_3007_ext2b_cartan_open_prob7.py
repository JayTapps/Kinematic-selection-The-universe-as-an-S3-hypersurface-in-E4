#!/usr/bin/env python3
r"""test_3007_ext2b_cartan_open_prob7 — Principal symbol, flat-R^3 triaxial counterexample, and 5/6-jet involutivity on S^3.

Serves:
  Derivation §102.3, STATUS_LEDGER row 151 (MB Open Problem 7 — local non-rank-1 solutions
  to Cod_gamma(S_f) = 0 via Cartan-Kahler involutivity).

Conventions:
  - Riemannian signature (+, +, +) on flat R^3 (delta_ij) and on unit round S^3 in stereographic
    coordinates gamma_ij = (1 + |y|^2/4)^{-2} delta_ij (sectional curvature +1).
  - Exact Gaussian-rational arithmetic Q[i] (pairs of fractions.Fraction) for the characteristic
    covectors and principal symbol sigma_k(Cod S_f), and exact degree-6 rational jet arithmetic
    (fractions.Fraction) on flat R^3 and S^3; zero floating-point tolerances.
  - Operator definition: S(L) = -adj(L) + (1/2) s_2(L) gamma; the linearized principal symbol
    dS(H) at L_0 = diag(lam1, lam2, lam3) is computed directly from the exact first variation
    of S(L_0 + eps H) = -adj(L_0 + eps H) + (1/2) s_2(L_0 + eps H) I.

Pre-registered claims:
  P1 [exact]  At L_0 = diag(1, 10, 26) (differences 9 = 3^2, 16 = 4^2, 25 = 5^2), all 6
              characteristic covectors in CP^2 — real (3, 0, +-4) and complex (0, 3, +-5i),
              (5, +-4i, 0) — satisfy xi . xi != 0 and (P_xi L_0 P_xi)^{tf} = 0 over Q[i].
  P2 [exact]  All 6 characteristic plane waves (xi_r . y)^k for k = 3, 4, 5, 6 (24 polynomials)
              lie in ker(sigma_k(Cod S_f)) at L_0 = diag(1, 10, 26) over Q[i].
  P3 [exact]  On flat R^3, f = (1/2)(y0^2 + 2 y1^2 + 5 y2^2) has rank(D^2 f) = 3 (det = 10),
              S_f = -adj(D^2 f) + (1/2) s_2(D^2 f) I = diag(-3/2, 7/2, 13/2) = D^2 w, and
              df (x) df = L_X delta - 2 w delta identically as degree-4 polynomials for
              w = (1/2) sum s_i y_i^2 and X_i = (1/6)(lam_i^2 - 2 s_i) y_i^3 + y_i w.
  P4 [exact]  On unit round S^3 at f2 = (1/2)(y0^2 + 2 y1^2 + 4 y2^2) (L(0) = diag(1, 2, 4)),
              M3 (9x10) has rank 4 (ker3 dim 6), M4 (27x15) has rank 9 (ker4 dim 6), and for
              a generic nonzero f3 in ker3 plus generic ker4 component the 4-jet system
              M4 q4 = -d1(Cod(S_{f2+f3})) is solvable with Cod(S_{f234}) = O(|y|^2).
  P5 [exact]  For that generic f234, the 5-jet linear map M5: Q5 -> d2(Cod(S_f))(0) (54x21)
              has rank 15, ker5 dim 6, and M5 q5 = -d2(Cod(S_{f234})) is solvable with exact
              residual 0 on all 54 degree-2 jet components of Cod(S_{f234 + f5}).
  P6 [exact]  For the even 4-jet f2 + f4 solving d1(Cod) = 0, the 6-jet linear map
              M6: Q6 -> d3(Cod(S_f))(0) (90x28) has rank 22, ker6 dim 6, and
              M6 q6 = -d3(Cod(S_{f2+f4})) is solvable with exact residual 0 on all 90 degree-3
              jet components of Cod(S_{f2+f4+f6}) (dim ker(M_k) = 6 for k = 3, 4, 5, 6).
  C1 [control] Non-characteristic covector xi = (1, 1, 1) at L_0 = diag(1, 10, 26) fails
              (P_xi L_0 P_xi)^{tf} = 0, and (y0 + y1 + y2)^3 is not killed by sigma_3(Cod S_f).
  C2 [control] Perturbing w -> w + (1/2) y0^2 in the flat-R^3 triaxial identity breaks
              df (x) df = L_X delta - 2 w delta (nonzero jet difference).
  C3 [control] On S^3, replacing f3 in ker3 with off-kernel f3_bad = y0 y1 y2 + y0^2 y1 + y0^3
              gives Cod(S_{f2+f3_bad})(0) != 0 and makes the 4-jet system M4 q4 = -d1(Cod(S_{f2+f3_bad}))
              inconsistent (no solution).
"""
from fractions import Fraction as Fr
import itertools
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


class QGauss:
    """Exact Gaussian rational a + b*i over Q."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Fr) else Fr(re)
        self.im = im if isinstance(im, Fr) else Fr(im)

    @staticmethod
    def coerce(x):
        return x if isinstance(x, QGauss) else QGauss(x, 0)

    def __bool__(self):
        return self.re != 0 or self.im != 0

    def __eq__(self, o):
        o = QGauss.coerce(o)
        return self.re == o.re and self.im == o.im

    def __neg__(self):
        return QGauss(-self.re, -self.im)

    def __add__(self, o):
        o = QGauss.coerce(o)
        return QGauss(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = QGauss.coerce(o)
        return QGauss(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        o = QGauss.coerce(o)
        return QGauss(o.re - self.re, o.im - self.im)

    def __mul__(self, o):
        o = QGauss.coerce(o)
        return QGauss(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = QGauss.coerce(o)
        den = o.re * o.re + o.im * o.im
        if den == 0:
            raise ZeroDivisionError("Division by zero in QGauss")
        return QGauss((self.re * o.re + self.im * o.im) / den, (self.im * o.re - self.re * o.im) / den)

    def __repr__(self):
        return f"({self.re}+{self.im}i)"


Q0 = QGauss(0, 0)
Q1 = QGauss(1, 0)


def check_char_covector(L_diag, xi):
    """Exact check over Q[i] that xi.xi != 0 and (P_xi L P_xi)^{tf} == 0."""
    xi2 = sum((x * x for x in xi), Q0)
    if not xi2:
        return False
    P = [[(xi2 if i == j else Q0) - xi[i] * xi[j] for j in range(3)] for i in range(3)]
    PL = [[P[i][j] * L_diag[j] for j in range(3)] for i in range(3)]
    Q = [[sum((PL[i][k] * P[k][j] for k in range(3)), Q0) for j in range(3)] for i in range(3)]
    trQ = Q[0][0] + Q[1][1] + Q[2][2]
    Q_tf = [[Q[i][j] * (xi2 * 2) - trQ * P[i][j] for j in range(3)] for i in range(3)]
    return all(Q_tf[i][j] == Q0 for i in range(3) for j in range(3))


# Exact 6 characteristic covectors in CP^2 for L_0 = diag(1, 10, 26):
# real: (3, 0, +-4); complex: (0, 3, +-5i), (5, +-4i, 0).
CHAR_VECS_PYTH = [
    (QGauss(3, 0), Q0, QGauss(4, 0)),
    (QGauss(3, 0), Q0, QGauss(-4, 0)),
    (Q0, QGauss(3, 0), QGauss(0, 5)),
    (Q0, QGauss(3, 0), QGauss(0, -5)),
    (QGauss(5, 0), QGauss(0, 4), Q0),
    (QGauss(5, 0), QGauss(0, -4), Q0),
]


def poly_mul_dict(A, B):
    out = {}
    for k1, v1 in A.items():
        for k2, v2 in B.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            out[k] = out.get(k, Q0) + v1 * v2
    return {k: v for k, v in out.items() if v}


def poly_pow_lin(coeffs, k):
    """Exact polynomial (c0 y0 + c1 y1 + c2 y2)^k as dict (a0,a1,a2) -> QGauss."""
    base = {}
    for i, c in enumerate(coeffs):
        if c:
            m = [0, 0, 0]
            m[i] = 1
            base[tuple(m)] = c
    res = {(0, 0, 0): Q1}
    for _ in range(k):
        res = poly_mul_dict(res, base)
    return res


def poly_d(P, i):
    out = {}
    for m, v in P.items():
        if m[i] > 0:
            ml = list(m)
            c = ml[i]
            ml[i] -= 1
            out[tuple(ml)] = v * c
    return out


def poly_add(A, B, s=Q1):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Q0) + v * s
        if not nv:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_scale(A, s):
    if not s:
        return {}
    return {k: v * s for k, v in A.items() if v * s}


def check_symbol_kills_poly(L_diag, P):
    """Exact Q[i] check of sigma(Cod S_f)(L_0)(P) == 0 via direct first variation of S(L) = -adj(L) + (1/2) s_2(L) I."""
    L0 = [[QGauss(L_diag[i], 0) if i == j else Q0 for j in range(3)] for i in range(3)]
    H = [[poly_d(poly_d(P, i), j) for j in range(3)] for i in range(3)]

    # Direct first variation of cofactor matrix cof(L_0 + eps H):
    # D cof_{ij} = sign(i+j) * (L0_{r0,c0} H_{r1,c1} + H_{r0,c0} L0_{r1,c1} - L0_{r0,c1} H_{r1,c0} - H_{r0,c1} L0_{r1,c0})
    d_cof = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        rows = [r for r in range(3) if r != i]
        for j in range(3):
            cols = [c for c in range(3) if c != j]
            sgn = Q1 if (i + j) % 2 == 0 else -Q1
            p = {}
            p = poly_add(p, H[rows[1]][cols[1]], L0[rows[0]][cols[0]] * sgn)
            p = poly_add(p, H[rows[0]][cols[0]], L0[rows[1]][cols[1]] * sgn)
            p = poly_add(p, H[rows[1]][cols[0]], -L0[rows[0]][cols[1]] * sgn)
            p = poly_add(p, H[rows[0]][cols[1]], -L0[rows[1]][cols[0]] * sgn)
            d_cof[i][j] = p

    # D adj(L) = (D cof)^T, and D s_2(L) = tr(D adj(L)) = sum_i D cof_{ii}
    d_adj = [[d_cof[j][i] for j in range(3)] for i in range(3)]
    d_s2 = {}
    for i in range(3):
        d_s2 = poly_add(d_s2, d_adj[i][i], Q1)

    half = QGauss(Fr(1, 2), 0)
    dS = [[poly_scale(d_adj[i][j], -Q1) for j in range(3)] for i in range(3)]
    for i in range(3):
        dS[i][i] = poly_add(dS[i][i], d_s2, half)

    for a in range(3):
        for b in range(a + 1, 3):
            for c in range(3):
                diff = poly_add(poly_d(dS[b][c], a), poly_d(dS[a][c], b), -Q1)
                if diff:
                    return False
    return True


D6 = 6


class Jet6:
    __slots__ = ("c",)

    def __init__(s, c=None):
        s.c = c if c is not None else {}

    @staticmethod
    def const(v):
        return Jet6({(0, 0, 0): Fr(v)} if v != 0 else {})

    def __add__(s, o):
        o = o if isinstance(o, Jet6) else Jet6.const(o)
        c = dict(s.c)
        for k, v in o.c.items():
            nv = c.get(k, Fr(0)) + v
            if nv == 0:
                c.pop(k, None)
            else:
                c[k] = nv
        return Jet6(c)

    __radd__ = __add__

    def __neg__(s):
        return Jet6({k: -v for k, v in s.c.items()})

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Jet6) else Jet6.const(o)))

    def __rsub__(s, o):
        return Jet6.const(o) - s

    def __mul__(s, o):
        if not isinstance(o, Jet6):
            o = Fr(o)
            return Jet6({k: v * o for k, v in s.c.items() if v * o != 0})
        c = {}
        for (a0, a1, a2), va in s.c.items():
            sa = a0 + a1 + a2
            for (b0, b1, b2), vb in o.c.items():
                if sa + b0 + b1 + b2 > D6:
                    continue
                k = (a0 + b0, a1 + b1, a2 + b2)
                c[k] = c.get(k, Fr(0)) + va * vb
        return Jet6({k: v for k, v in c.items() if v != 0})

    __rmul__ = __mul__

    def c0(s):
        return s.c.get((0, 0, 0), Fr(0))

    def inv(s):
        a = s.c0()
        u = (s - a) * (1 / a)
        out, p = Jet6.const(1), Jet6.const(1)
        for _ in range(D6):
            p = p * (-u)
            out = out + p
        return out * (1 / a)

    def d(s, i):
        c = {}
        for (a0, a1, a2), v in s.c.items():
            a = [a0, a1, a2]
            if a[i] == 0:
                continue
            m = a[i]
            a[i] -= 1
            c[(a[0], a[1], a[2])] = v * m
        return Jet6(c)

    def coeff(s, m):
        return s.c.get(m, Fr(0))


def adj3_6(A):
    cof = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            cof[i][j] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (i + j) % 2 == 0 else -1)
    return [[cof[j][i] for j in range(3)] for i in range(3)]


def matmul_6(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet6()) for j in range(3)] for i in range(3)]


def solve_rref_Q(M, rhs=None):
    """Exact RREF over Q for M x = rhs; returns (rank, sol_or_None, null_basis)."""
    m, n = len(M), len(M[0])
    A = [list(M[r]) + ([rhs[r]] if rhs is not None else []) for r in range(m)]
    pivots = []
    row = 0
    ncols = n + (1 if rhs is not None else 0)
    for col in range(n):
        piv = None
        for r in range(row, m):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        for c2 in range(col, ncols):
            A[row][c2] /= pv
        for r in range(m):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                for c2 in range(col, ncols):
                    A[r][c2] -= f * A[row][c2]
        pivots.append(col)
        row += 1
    rank = len(pivots)
    sol = None
    if rhs is not None and not any(A[r][n] != 0 for r in range(rank, m)):
        sol = [Fr(0)] * n
        for r_idx, pc in enumerate(pivots):
            sol[pc] = A[r_idx][n]
    free_cols = [c for c in range(n) if c not in pivots]
    null_basis = []
    for fc in free_cols:
        v = [Fr(0)] * n
        v[fc] = Fr(1)
        for r_idx, pc in enumerate(pivots):
            v[pc] = -A[r_idx][fc]
        null_basis.append(v)
    return rank, sol, null_basis


def build_s3_stereographic_jet6():
    y = [Jet6({(1, 0, 0): Fr(1)}), Jet6({(0, 1, 0): Fr(1)}), Jet6({(0, 0, 1): Fr(1)})]
    s = 1 + (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]) * Fr(1, 4)
    si = s.inv()
    gam_c = si * si
    gam = [[gam_c if i == j else Jet6() for j in range(3)] for i in range(3)]
    gami_c = s * s
    gami = [[gami_c if i == j else Jet6() for j in range(3)] for i in range(3)]
    dg = [[[gam[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm = [
        [
            [
                sum((gami[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet6()) * Fr(1, 2)
                for j in range(3)
            ]
            for i in range(3)
        ]
        for l in range(3)
    ]
    return y, gam, gami, Gm


def eval_cod_S6(f_jet, gam, gami, Gm):
    df = [f_jet.d(i) for i in range(3)]
    L = [
        [
            f_jet.d(i).d(j) - sum((Gm[k][i][j] * df[k] for k in range(3)), Jet6()) + f_jet * gam[i][j]
            for j in range(3)
        ]
        for i in range(3)
    ]
    A = matmul_6(gami, L)
    trA = A[0][0] + A[1][1] + A[2][2]
    A2 = matmul_6(A, A)
    s2 = (trA * trA - (A2[0][0] + A2[1][1] + A2[2][2])) * Fr(1, 2)
    adjL = matmul_6(gam, adj3_6(A))
    S = [[-adjL[i][j] + s2 * gam[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    out = []
    for a in range(3):
        for j in range(a + 1, 3):
            for k in range(3):
                t = S[j][k].d(a) - S[a][k].d(j)
                for m in range(3):
                    t = t - Gm[m][a][k] * S[j][m] + Gm[m][j][k] * S[a][m]
                out.append(t)
    return out


if __name__ == "__main__":
    L_pyth = [1, 10, 26]

    # P1: 6 exact characteristic covectors for L_0 = diag(1, 10, 26)
    char_hits = sum(1 for cv in CHAR_VECS_PYTH if check_char_covector(L_pyth, cv))
    check(
        "P1: All 6 characteristic covectors for L=diag(1,10,26) satisfy (P_xi L P_xi)^tf = 0 over Q[i]",
        char_hits == 6,
        f"verified={char_hits}/6",
    )

    # P2: 24 characteristic plane waves (xi_r . y)^k (k = 3, 4, 5, 6) in ker(sigma_k(Cod S_f))
    pw_hits = 0
    for deg_k in (3, 4, 5, 6):
        for cv in CHAR_VECS_PYTH:
            if check_symbol_kills_poly(L_pyth, poly_pow_lin(cv, deg_k)):
                pw_hits += 1
    check(
        "P2: All 6 characteristic plane waves (xi_r . y)^k lie in ker(sigma_k(Cod S_f)) for k=3..6",
        pw_hits == 24,
        f"verified={pw_hits}/24",
    )

    # P3: Exact flat-R^3 triaxial counterexample computed from S_f = -adj(D^2 f) + (1/2) s_2 I
    y, gam, gami, Gm = build_s3_stereographic_jet6()
    lam_r3 = [Fr(1), Fr(2), Fr(5)]
    f_r3 = (y[0] * y[0] * lam_r3[0] + y[1] * y[1] * lam_r3[1] + y[2] * y[2] * lam_r3[2]) * Fr(1, 2)
    D2f = [[f_r3.d(i).d(j) for j in range(3)] for i in range(3)]
    det_D2f = (
        D2f[0][0] * (D2f[1][1] * D2f[2][2] - D2f[1][2] * D2f[2][1])
        - D2f[0][1] * (D2f[1][0] * D2f[2][2] - D2f[1][2] * D2f[2][0])
        + D2f[0][2] * (D2f[1][0] * D2f[2][1] - D2f[1][1] * D2f[2][0])
    ).c0()
    adj_D2f = adj3_6(D2f)
    tr_D2f = D2f[0][0] + D2f[1][1] + D2f[2][2]
    D2f_sq = matmul_6(D2f, D2f)
    s2_D2f = (tr_D2f * tr_D2f - (D2f_sq[0][0] + D2f_sq[1][1] + D2f_sq[2][2])) * Fr(1, 2)
    S_r3 = [[-adj_D2f[i][j] + (s2_D2f * Fr(1, 2) if i == j else Jet6()) for j in range(3)] for i in range(3)]
    s_r3 = [S_r3[i][i].c0() for i in range(3)]
    w_r3 = (y[0] * y[0] * s_r3[0] + y[1] * y[1] * s_r3[1] + y[2] * y[2] * s_r3[2]) * Fr(1, 2)
    D2w_matches_S = all((w_r3.d(i).d(j) - S_r3[i][j]).c == {} for i in range(3) for j in range(3))
    X_r3 = [y[i] * y[i] * y[i] * ((lam_r3[i] ** 2 - 2 * s_r3[i]) * Fr(1, 6)) + y[i] * w_r3 for i in range(3)]
    df_r3 = [f_r3.d(i) for i in range(3)]
    flat_id_ok = all(
        (df_r3[i] * df_r3[j] - (X_r3[j].d(i) + X_r3[i].d(j) - (w_r3 * 2 if i == j else Jet6()))).c == {}
        for i in range(3)
        for j in range(3)
    )
    check(
        "P3: Flat-R^3 triaxial f=(1/2)(y0^2+2y1^2+5y2^2) satisfies D^2 w = S_f and df(x)df = L_X delta - 2 w delta",
        det_D2f == Fr(10) and s_r3 == [Fr(-3, 2), Fr(7, 2), Fr(13, 2)] and D2w_matches_S and flat_id_ok,
        f"det(D^2 f)={det_D2f}, S_f_diag={s_r3}, D2w_eq_S={D2w_matches_S}, gauge_id={flat_id_ok}",
    )

    # P4, P5, P6: 3/4/5/6-jet Cartan-Kahler compatibility on S^3 at L(0) = diag(1, 2, 4)
    MON1 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    MON2 = [m for m in itertools.product(range(3), repeat=3) if sum(m) == 2]
    MON3 = [m for m in itertools.product(range(4), repeat=3) if sum(m) == 3]
    MON4 = [m for m in itertools.product(range(5), repeat=3) if sum(m) == 4]
    MON5 = [m for m in itertools.product(range(6), repeat=3) if sum(m) == 5]
    MON6 = [m for m in itertools.product(range(7), repeat=3) if sum(m) == 6]

    f2 = y[0] * y[0] * Fr(1, 2) + y[1] * y[1] * Fr(1) + y[2] * y[2] * Fr(2)
    c_f2 = eval_cod_S6(f2, gam, gami, Gm)
    d1_f2 = [e.coeff(m1) for e in c_f2 for m1 in MON1]
    d2_f2 = [e.coeff(m2) for e in c_f2 for m2 in MON2]
    d3_f2 = [e.coeff(m3) for e in c_f2 for m3 in MON3]

    M3_cols = [[e.coeff((0, 0, 0)) for e in eval_cod_S6(f2 + Jet6({m3: Fr(1)}), gam, gami, Gm)] for m3 in MON3]
    M3 = [[M3_cols[c][r] for c in range(10)] for r in range(9)]
    rk3, _, null3 = solve_rref_Q(M3)

    weights3 = [Fr(1), Fr(-2), Fr(3), Fr(1, 2), Fr(-1, 3), Fr(2)]
    f3 = sum((Jet6({MON3[j]: sum(weights3[a] * null3[a][j] for a in range(len(null3)))}) for j in range(10)), Jet6())
    c_23 = eval_cod_S6(f2 + f3, gam, gami, Gm)
    cod0_23_ok = all(e.coeff((0, 0, 0)) == 0 for e in c_23)

    M4_cols = []
    for m4 in MON4:
        d1_m = [e.coeff(m1) for e in eval_cod_S6(f2 + Jet6({m4: Fr(1)}), gam, gami, Gm) for m1 in MON1]
        M4_cols.append([d1_m[r] - d1_f2[r] for r in range(27)])
    M4 = [[M4_cols[c][r] for c in range(15)] for r in range(27)]
    d1_23 = [e.coeff(m1) for e in c_23 for m1 in MON1]
    rk4, part4, null4 = solve_rref_Q(M4, rhs=[-v for v in d1_23])

    weights4 = [Fr(1, 2), Fr(-1), Fr(2), Fr(1, 3), Fr(-2), Fr(1)]
    f234 = f2 + f3
    c_234_ok = False
    if part4 is not None and len(null4) == 6:
        f4_gen = sum(
            (Jet6({MON4[j]: part4[j] + sum(weights4[a] * null4[a][j] for a in range(6))}) for j in range(15)),
            Jet6(),
        )
        f234 = f2 + f3 + f4_gen
        c_234 = eval_cod_S6(f234, gam, gami, Gm)
        c_234_ok = all(e.coeff((0, 0, 0)) == 0 for e in c_234) and all(
            e.coeff(m1) == 0 for e in c_234 for m1 in MON1
        )
    else:
        c_234 = eval_cod_S6(f234, gam, gami, Gm)

    check(
        "P4: S^3 3-jet/4-jet maps at L(0)=diag(1,2,4) have ranks (4, 9), ker dims (6, 6), and solvable generic f234",
        rk3 == 4 and len(null3) == 6 and cod0_23_ok and rk4 == 9 and len(null4) == 6 and part4 is not None and c_234_ok,
        f"rk3={rk3}, ker3={len(null3)}, rk4={rk4}, ker4={len(null4)}, f234_resid0={c_234_ok}",
    )

    M5_cols = []
    for m5 in MON5:
        d2_m = [e.coeff(m2) for e in eval_cod_S6(f2 + Jet6({m5: Fr(1)}), gam, gami, Gm) for m2 in MON2]
        M5_cols.append([d2_m[r] - d2_f2[r] for r in range(54)])
    M5 = [[M5_cols[c][r] for c in range(21)] for r in range(54)]
    d2_234 = [e.coeff(m2) for e in c_234 for m2 in MON2]
    rk5, sol5, null5 = solve_rref_Q(M5, rhs=[-v for v in d2_234])
    d2_2345_ok = False
    if sol5 is not None:
        f2345 = f234 + sum((Jet6({MON5[j]: sol5[j]}) for j in range(21) if sol5[j] != 0), Jet6())
        c_2345 = eval_cod_S6(f2345, gam, gami, Gm)
        d2_2345_ok = all(e.coeff(m2) == 0 for e in c_2345 for m2 in MON2)

    check(
        "P5: 5-jet map M5 (54x21) has rank 15, ker dim 6, and solvable d2(Cod(S_{f234+f5})) = 0",
        rk5 == 15 and len(null5) == 6 and sol5 is not None and d2_2345_ok,
        f"rk5={rk5}, ker5={len(null5)}, solvable={sol5 is not None}, d2_resid0={d2_2345_ok}",
    )

    rk4_e, sol4_e, _ = solve_rref_Q(M4, rhs=[-v for v in d1_f2])
    f24 = f2 + (sum((Jet6({MON4[j]: sol4_e[j]}) for j in range(15) if sol4_e[j] != 0), Jet6()) if sol4_e else Jet6())
    c_f24 = eval_cod_S6(f24, gam, gami, Gm)
    d1_f24_ok = sol4_e is not None and all(e.coeff(m1) == 0 for e in c_f24 for m1 in MON1)
    d3_f24 = [e.coeff(m3) for e in c_f24 for m3 in MON3]

    M6_cols = []
    for m6 in MON6:
        d3_m = [e.coeff(m3) for e in eval_cod_S6(f2 + Jet6({m6: Fr(1)}), gam, gami, Gm) for m3 in MON3]
        M6_cols.append([d3_m[r] - d3_f2[r] for r in range(90)])
    M6 = [[M6_cols[c][r] for c in range(28)] for r in range(90)]
    rk6, sol6, null6 = solve_rref_Q(M6, rhs=[-v for v in d3_f24])
    d3_246_ok = False
    if sol6 is not None:
        f246 = f24 + sum((Jet6({MON6[j]: sol6[j]}) for j in range(28) if sol6[j] != 0), Jet6())
        c_246 = eval_cod_S6(f246, gam, gami, Gm)
        d3_246_ok = all(e.coeff(m3) == 0 for e in c_246 for m3 in MON3)

    check(
        "P6: 6-jet map M6 (90x28) on even jet f2+f4 has rank 22, ker dim 6, and solvable d3(Cod) = 0",
        d1_f24_ok and rk6 == 22 and len(null6) == 6 and sol6 is not None and d3_246_ok,
        f"rk6={rk6}, ker6={len(null6)}, solvable={sol6 is not None}, d3_resid0={d3_246_ok}",
    )

    # C1 [control]: Non-characteristic covector xi = (1, 1, 1)
    xi_bad = (Q1, Q1, Q1)
    bad_char = check_char_covector(L_pyth, xi_bad)
    bad_sym = check_symbol_kills_poly(L_pyth, poly_pow_lin(xi_bad, 3))
    check(
        "C1 [control]: Non-characteristic covector (1,1,1) fails (P_xi L P_xi)^tf = 0 and sigma_3(Cod S_f) = 0",
        (not bad_char) and (not bad_sym),
        f"char_eq_zero={bad_char}, symbol_kills_cube={bad_sym}",
    )

    # C2 [control]: Perturbed w in flat-R^3 triaxial identity
    w_bad = w_r3 + y[0] * y[0] * Fr(1, 2)
    bad_nz = sum(
        1
        for i in range(3)
        for j in range(3)
        if (df_r3[i] * df_r3[j] - (X_r3[j].d(i) + X_r3[i].d(j) - (w_bad * 2 if i == j else Jet6()))).c
    )
    check(
        "C2 [control]: Perturbing w -> w + (1/2) y0^2 breaks flat-R^3 identity df(x)df = L_X delta - 2 w delta",
        bad_nz > 0,
        f"nonzero_components={bad_nz}/9",
    )

    # C3 [control]: Off-kernel f3_bad makes 4-jet system M4 q4 = -d1(Cod(S_{f2+f3_bad})) inconsistent
    f3_bad = Jet6({(1, 1, 1): Fr(1), (2, 1, 0): Fr(1), (3, 0, 0): Fr(1)})
    c_bad = eval_cod_S6(f2 + f3_bad, gam, gami, Gm)
    nz0_bad = sum(1 for e in c_bad if e.coeff((0, 0, 0)) != 0)
    d1_bad = [e.coeff(m1) for e in c_bad for m1 in MON1]
    _, sol4_bad, _ = solve_rref_Q(M4, rhs=[-v for v in d1_bad])
    check(
        "C3 [control]: Off-kernel f3_bad breaks Cod(S)(0) = 0 and renders 4-jet system M4 inconsistent",
        nz0_bad > 0 and sol4_bad is None,
        f"nonzero_Cod0={nz0_bad}/9, M4_solvable={sol4_bad is not None}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
