#!/usr/bin/env python3
r"""test_3008_ext2c_global_l3 — Global l = 3 cubic rigidity on S^3 and flat-R^3 triaxial Saint-Venant check.

Serves:
  Derivation §102.3, STATUS_LEDGER row 151 (MB Open Problem 7 — global l = 3 test on S^3
  versus local flat-R^3 triaxial counterexample).

Conventions:
  - Riemannian signature (+, +, +).
  - Unit round S^3 (sectional curvature +1) in stereographic coordinates y = (y0, y1, y2) with
    s = 1 + |y|^2, ambient coordinates x = ((2 - s)/s, 2 y0/s, 2 y1/s, 2 y2/s) in S^3 subset R^4,
    and metric gamma_ij = 4 s^{-2} delta_ij.
  - Exact degree-3 rational jet arithmetic (fractions.Fraction); zero floating-point tolerances.
  - S_f = -gamma adj(gamma^{-1} L_f) + (1/2) s_2(gamma^{-1} L_f) gamma with L_f = nabla^2 f + f gamma.
  - Flat R^3 Saint-Venant incompatibility tensor: inc(H)_{ab} = eps_{aij} eps_{bkl} d_i d_k H_{jl}.

Pre-registered claims:
  P1 [exact]  On unit round S^3, each pure-axis cubic f = x_i^3 (i = 0, 1, 2, 3) satisfies
              Cod_gamma(S_{x_i^3}) = 0 at both rational points pt1 = (1/2, 1/3, 1/5) and
              pt2 = (-2/3, 1/4, 3/7) (0 / 9 nonzero components for all 8 (i, pt) pairs).
  P2 [exact]  For the 4-axis cubic family f = sum c_i x_i^3 on S^3, the 18 x 6 rational matrix of
              the 6 cross-term Codazzi tensors C_{ij} = Cod_gamma(S_{x_i^3 + x_j^3}) (0 <= i < j <= 3)
              evaluated across pt1 and pt2 has exact rank 6 / 6.
  P3 [exact]  The non-zonal l = 3 spherical harmonics x0 x1 x2 and x0^2 x1 - x1 x2^2 on S^3
              both have nonzero Cod_gamma(S_f) at pt1.
  P4 [exact]  On flat R^3, the triaxial quadratic f = (1/2)(y0^2 + 2 y1^2 + 4 y2^2) has
              det(D^2 f) = 8 (rank 3), S_f = -adj(D^2 f) + (1/2) s_2(D^2 f) I = diag(-1, 3, 5),
              and H = df (x) df + 2 w delta with w = (1/2)(-y0^2 + 3 y1^2 + 5 y2^2) satisfies
              inc(H)_{ab} = 0 identically as polynomial jets for all 9 components (a, b).
  C1 [control] On S^3, the mixed 2-axis cubic f = x0^3 + x1^3 violates Cod_gamma(S_f) = 0 at pt1.
  C2 [control] On flat R^3, both H_no_w = df (x) df (w = 0) and H_bad = df (x) df + 2 (w + (1/2) y0^2) delta
              violate inc(H) = 0 (nonzero components of inc).
"""
from fractions import Fraction as Fr
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


D = 3


class Jet:
    __slots__ = ("c",)

    def __init__(s, c=None):
        s.c = c if c is not None else {}

    @staticmethod
    def const(v):
        return Jet({(0, 0, 0): Fr(v)} if v != 0 else {})

    def __add__(s, o):
        o = o if isinstance(o, Jet) else Jet.const(o)
        c = dict(s.c)
        for k, v in o.c.items():
            nv = c.get(k, Fr(0)) + v
            if nv == 0:
                c.pop(k, None)
            else:
                c[k] = nv
        return Jet(c)

    __radd__ = __add__

    def __neg__(s):
        return Jet({k: -v for k, v in s.c.items()})

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Jet) else Jet.const(o)))

    def __rsub__(s, o):
        return Jet.const(o) - s

    def __mul__(s, o):
        if not isinstance(o, Jet):
            o = Fr(o)
            return Jet({k: v * o for k, v in s.c.items() if v * o != 0})
        c = {}
        for (a0, a1, a2), va in s.c.items():
            sa = a0 + a1 + a2
            for (b0, b1, b2), vb in o.c.items():
                if sa + b0 + b1 + b2 > D:
                    continue
                k = (a0 + b0, a1 + b1, a2 + b2)
                c[k] = c.get(k, Fr(0)) + va * vb
        return Jet({k: v for k, v in c.items() if v != 0})

    __rmul__ = __mul__

    def c0(s):
        return s.c.get((0, 0, 0), Fr(0))

    def inv(s):
        a = s.c0()
        u = (s - a) * (1 / a)
        out, p = Jet.const(1), Jet.const(1)
        for _ in range(D):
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
        return Jet(c)

    def at0(s):
        return s.c.get((0, 0, 0), Fr(0))


def adj3(A):
    cof = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            cof[i][j] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (i + j) % 2 == 0 else -1)
    return [[cof[j][i] for j in range(3)] for i in range(3)]


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet()) for j in range(3)] for i in range(3)]


def rank_Q(M):
    m, n = len(M), len(M[0])
    A = [list(r) for r in M]
    row = 0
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
        for c2 in range(col, n):
            A[row][c2] /= pv
        for r in range(m):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                for c2 in range(col, n):
                    A[r][c2] -= f * A[row][c2]
        row += 1
    return row


def setup_point(pt):
    y = [Jet({(0, 0, 0): pt[i], tuple(1 if j == i else 0 for j in range(3)): Fr(1)}) for i in range(3)]
    s = 1 + y[0] * y[0] + y[1] * y[1] + y[2] * y[2]
    si = s.inv()
    x = [(2 - s) * si] + [y[i] * 2 * si for i in range(3)]
    gam_c = si * si * 4
    gami_c = s * s * Fr(1, 4)
    gam = [[gam_c if i == j else Jet() for j in range(3)] for i in range(3)]
    gami = [[gami_c if i == j else Jet() for j in range(3)] for i in range(3)]
    dg = [[[gam[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm = [
        [
            [
                sum((gami[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet()) * Fr(1, 2)
                for j in range(3)
            ]
            for i in range(3)
        ]
        for l in range(3)
    ]
    return x, gam, gami, Gm


def cod_S_at_pt(f, gam, gami, Gm):
    df = [f.d(i) for i in range(3)]
    L = [
        [
            f.d(i).d(j) - sum((Gm[k][i][j] * df[k] for k in range(3)), Jet()) + f * gam[i][j]
            for j in range(3)
        ]
        for i in range(3)
    ]
    A = matmul(gami, L)
    trA = A[0][0] + A[1][1] + A[2][2]
    A2 = matmul(A, A)
    s2 = (trA * trA - (A2[0][0] + A2[1][1] + A2[2][2])) * Fr(1, 2)
    adjL = matmul(gam, adj3(A))
    S = [[-adjL[i][j] + s2 * gam[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    out = []
    for a in range(3):
        for j in range(a + 1, 3):
            for k in range(3):
                t = S[j][k].d(a) - S[a][k].d(j)
                for m in range(3):
                    t = t - Gm[m][a][k] * S[j][m] + Gm[m][j][k] * S[a][m]
                out.append(t.at0())
    return out


def lc(i, j, k):
    return Fr(((i - j) * (j - k) * (k - i)) // 2)


def saint_venant_inc(H):
    return [
        [
            sum(
                (
                    lc(a, i, j) * lc(b, k, l) * H[j][l].d(i).d(k)
                    for i in range(3)
                    for j in range(3)
                    for k in range(3)
                    for l in range(3)
                ),
                Jet(),
            )
            for b in range(3)
        ]
        for a in range(3)
    ]


if __name__ == "__main__":
    PTS = [(Fr(1, 2), Fr(1, 3), Fr(1, 5)), (Fr(-2, 3), Fr(1, 4), Fr(3, 7))]
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    cols = [[] for _ in range(6)]
    pure_zero_count = 0
    pt1_data = None

    for idx_pt, pt in enumerate(PTS):
        x, gam, gami, Gm = setup_point(pt)
        if idx_pt == 0:
            pt1_data = (x, gam, gami, Gm)
        for i in range(4):
            c_pure = cod_S_at_pt(x[i] * x[i] * x[i], gam, gami, Gm)
            if all(v == 0 for v in c_pure):
                pure_zero_count += 1
        for p_idx, (i, j) in enumerate(pairs):
            cols[p_idx].extend(cod_S_at_pt(x[i] * x[i] * x[i] + x[j] * x[j] * x[j], gam, gami, Gm))

    check(
        "P1: Pure-axis cubics x_i^3 (i=0..3) satisfy Cod_gamma(S_f) = 0 at both S^3 test points",
        pure_zero_count == 8,
        f"zero_cases={pure_zero_count}/8",
    )

    M_cub = [[cols[c][r] for c in range(6)] for r in range(len(cols[0]))]
    rk_cub = rank_Q(M_cub)
    check(
        "P2: 6 cubic cross-term Codazzi tensors C_{ij} across 2 S^3 points have full rank 6",
        rk_cub == 6,
        f"rank={rk_cub}/6, matrix={len(M_cub)}x6",
    )

    x1, gam1, gami1, Gm1 = pt1_data
    c_harm_a = cod_S_at_pt(x1[0] * x1[1] * x1[2], gam1, gami1, Gm1)
    c_harm_b = cod_S_at_pt(x1[0] * x1[0] * x1[1] - x1[1] * x1[2] * x1[2], gam1, gami1, Gm1)
    nz_ha = sum(1 for v in c_harm_a if v != 0)
    nz_hb = sum(1 for v in c_harm_b if v != 0)
    check(
        "P3: Non-zonal l=3 spherical harmonics x0*x1*x2 and x0^2*x1 - x1*x2^2 have Cod_gamma(S_f) != 0",
        nz_ha > 0 and nz_hb > 0,
        f"nz(x0x1x2)={nz_ha}/9, nz(x0^2x1-x1x2^2)={nz_hb}/9",
    )

    # P4: Flat R^3 exact triaxial counterexample computed from S_f = -adj(D^2 f) + (1/2) s_2 I
    y = [Jet({(1, 0, 0): Fr(1)}), Jet({(0, 1, 0): Fr(1)}), Jet({(0, 0, 1): Fr(1)})]
    lam = [Fr(1), Fr(2), Fr(4)]
    f_flat = sum((y[i] * y[i] * (lam[i] / 2) for i in range(3)), Jet())
    D2f = [[f_flat.d(i).d(j) for j in range(3)] for i in range(3)]
    det_D2f = (
        D2f[0][0] * (D2f[1][1] * D2f[2][2] - D2f[1][2] * D2f[2][1])
        - D2f[0][1] * (D2f[1][0] * D2f[2][2] - D2f[1][2] * D2f[2][0])
        + D2f[0][2] * (D2f[1][0] * D2f[2][1] - D2f[1][1] * D2f[2][0])
    ).at0()
    adj_D2f = adj3(D2f)
    tr_D2f = D2f[0][0] + D2f[1][1] + D2f[2][2]
    D2f_sq = matmul(D2f, D2f)
    s2_D2f = (tr_D2f * tr_D2f - (D2f_sq[0][0] + D2f_sq[1][1] + D2f_sq[2][2])) * Fr(1, 2)
    S_flat = [[-adj_D2f[i][j] + (s2_D2f * Fr(1, 2) if i == j else Jet()) for j in range(3)] for i in range(3)]
    s_eigs = [S_flat[i][i].at0() for i in range(3)]
    w_flat = sum((y[i] * y[i] * (s_eigs[i] / 2) for i in range(3)), Jet())
    df_flat = [f_flat.d(i) for i in range(3)]
    H_flat = [[df_flat[i] * df_flat[j] + (w_flat * 2 if i == j else Jet()) for j in range(3)] for i in range(3)]
    inc_flat = saint_venant_inc(H_flat)
    inc_zero = all(inc_flat[a][b].c == {} for a in range(3) for b in range(3))
    check(
        "P4: Flat-R^3 triaxial f=(1/2)(y0^2+2y1^2+4y2^2) has S_f=diag(-1,3,5) and inc(df(x)df + 2 w delta) = 0",
        det_D2f == Fr(8) and s_eigs == [Fr(-1), Fr(3), Fr(5)] and inc_zero,
        f"det(D^2 f)={det_D2f}, S_f_diag={s_eigs}, inc_identically_zero={inc_zero}",
    )

    # C1 [control]: Mixed 2-axis cubic x0^3 + x1^3 on S^3 has Cod_gamma(S_f) != 0
    c_mix = cod_S_at_pt(x1[0] * x1[0] * x1[0] + x1[1] * x1[1] * x1[1], gam1, gami1, Gm1)
    nz_mix = sum(1 for v in c_mix if v != 0)
    check(
        "C1 [control]: Mixed 2-axis cubic x0^3 + x1^3 on S^3 violates Cod_gamma(S_f) = 0",
        nz_mix > 0,
        f"nonzero_components={nz_mix}/9",
    )

    # C2 [control]: Flat-R^3 Saint-Venant operator detects incompatible H (w=0 and perturbed w)
    H_now = [[df_flat[i] * df_flat[j] for j in range(3)] for i in range(3)]
    w_bad = w_flat + y[0] * y[0] * Fr(1, 2)
    H_bad = [[df_flat[i] * df_flat[j] + (w_bad * 2 if i == j else Jet()) for j in range(3)] for i in range(3)]
    inc_now = saint_venant_inc(H_now)
    inc_bad = saint_venant_inc(H_bad)
    nz_now = sum(1 for a in range(3) for b in range(3) if inc_now[a][b].c)
    nz_bad = sum(1 for a in range(3) for b in range(3) if inc_bad[a][b].c)
    check(
        "C2 [control]: Omitting or perturbing w breaks inc(H) = 0 on flat R^3",
        nz_now > 0 and nz_bad > 0,
        f"nonzero_inc(w=0)={nz_now}/9, nonzero_inc(w_bad)={nz_bad}/9",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
