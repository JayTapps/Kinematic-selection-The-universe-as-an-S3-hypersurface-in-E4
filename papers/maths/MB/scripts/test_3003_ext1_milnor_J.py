#!/usr/bin/env python3
r"""
test_3003_ext1_milnor_J.py — Left-Invariant Milnor Metrics on S^3 = SU(2) (Empty
Indefinite Branch, Global J <= 2 pi^2, Unique Round Critical Point) and Degree-5 Jet
Noether Bianchi Identity div_g(nabla J(g)) == 0.

Serves:
  - Derivation §102.1-§102.2, rows 148, 149 (MB §9 #1-2 on left-invariant metrics; Noether Bianchi)
  - Gemini running notes §1.1E, §1.1D (Extension 1)

Conventions:
  - Pure Python stdlib only; exact rational arithmetic via fractions.Fraction.
  - Left-invariant Milnor metric g = A (theta^1)^2 + B (theta^2)^2 + C (theta^3)^2
    with A = a^2, B = b^2, C = c^2 > 0; P_1 = 2 A(B+C) + (B-C)^2 - 3 A^2 (and cyclic);
    M_i = P_i / (A B C); F_J = (J / (2 pi^2))^2 = P_1 P_2 P_3 / (A B C)^2.
  - Degree-5 truncated 3D polynomial jets in (y^0, y^1, y^2) for div_g(nabla J).

Pre-registered claims:
  P1 [exact]   Across 500 random ordered triples A >= B >= C > 0 (seed 2026),
               P_2 == (C + u)^2 + 4 u v > 0 and P_3 == C(2A+2B-3C) + (A-B)^2 > 0
               (where u = A-B, v = B-C), so det M > 0 <=> P_1 > 0 <=> M > 0.
  P2 [exact]   For all triples in U_Milnor (P_1 > 0),
               F_J == 512 P_1 P_2 P_3 (P_1+P_2)(P_2+P_3)(P_3+P_1) / prod (S + P_i)^2 <= 1,
               with equality F_J == 1 iff A = B = C (and strictly < 1 otherwise).
  P3 [exact]   For every non-round triple in U_Milnor,
               d(ln F_J)/dP_min - d(ln F_J)/dP_max > (P_max - P_min) / (2 P_min P_max) > 0.
  P4 [exact]   Tensorial 4th-order gradient (1/4) Sym(curl_g *F) / sqrt(det M) is diagonal,
               traceless, and equals diag((A/2) d(ln F_J)/dA, ...) across round (1,1,1),
               Berger (1,1,1/2), and three triaxial triples (10,11,12), (11,12,13), (12,13,14).
  P5 [exact]   On a generic curved anisotropic non-realizable degree-5 jet in U,
               nabla J(0) != 0 while covariant divergence div_g(nabla J)(0) == (0, 0, 0).

Controls (must fail the claimed condition):
  C1 [control] Left-invariant metric outside U_Milnor with (A, B, C) = (5, 1, 1) has
               P_1 = -55 < 0, P_2 = P_3 = 25 > 0, det M < 0 (signature (-, +, +), never (+, -, -)).
  C2 [control] Non-round Berger (1,1,1/2) and triaxial (10,11,12) metrics have nabla J != 0
               (failing stationarity, unlike round (1,1,1) where nabla J == 0).
  C3 [control] Replacing the variational cofactor K~ = sqrt(det M) M^{-1} with a non-cofactor
               curvature tensor K_bad = -G_cov inside the same Sym(curl_g *Cod_g(K)) operator
               breaks divergence-freeness on the degree-5 jet (div != 0).

Changes from initial version (card G-06, 25 Nov 2026):
  - Converted to ks-scripts standard with check() printing [PASS]/[FAIL] and exit 1 on failure.
  - Replaced internal detM assert with ValueError check (zero bare asserts).
  - Added controls C1, C2, C3.

Re-posed checks (first run, 25 Nov 2026):
  - Initial C3 used asymmetric curl weights (1, 2) on Y(K~), which still gave div == 0 at y=0
    because both curl terms had vanishing divergence at y=0 for the variational K~. Replaced
    C3 with substituting K_bad = -G_cov into the exact same Sym(curl_g *Cod_g(.)) operator,
    directly testing that div_g(nabla J) == 0 requires K~ = sqrt(det M) M^{-1}.
"""
from fractions import Fraction as Fr
import math
import random
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def lc_eps(i, j, k):
    return Fr(((i - j) * (j - k) * (k - i)) // 2)


def milnor_geometry(a, b, c):
    lam = [2 * a / (b * c), 2 * b / (c * a), 2 * c / (a * b)]
    mu = [
        (lam[2] - lam[0] + lam[1]) / 2,
        (lam[0] - lam[1] + lam[2]) / 2,
        (lam[1] - lam[2] + lam[0]) / 2,
    ]
    Gam = [[[Fr(0)] * 3 for _ in range(3)] for _ in range(3)]
    c_str = [[[Fr(0)] * 3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        Gam[i][j][k] = mu[i]
        Gam[i][k][j] = -mu[i]
        c_str[i][j][k] = lam[k]
        c_str[j][i][k] = -lam[k]

    def R_comp(i, j, k, l):
        tot = Fr(0)
        for m in range(3):
            tot += Gam[j][k][m] * Gam[i][m][l] - Gam[i][k][m] * Gam[j][m][l] - c_str[i][j][m] * Gam[m][k][l]
        return tot

    Ric = [[sum(R_comp(m, i, j, m) for m in range(3)) for j in range(3)] for i in range(3)]
    Rs = Ric[0][0] + Ric[1][1] + Ric[2][2]
    M = [[(Rs / 2 if i == j else Fr(0)) - Ric[i][j] for j in range(3)] for i in range(3)]
    return lam, mu, Gam, M


def milnor_nabla_J(a, b, c):
    lam, mu, Gam, M = milnor_geometry(a, b, c)
    detM = M[0][0] * M[1][1] * M[2][2]
    if detM <= 0:
        raise ValueError(f"Milnor metric ({a}, {b}, {c}) is not in U_Milnor (detM={detM})")
    K_hat = [Fr(1) / M[i][i] for i in range(3)]
    nabK = [[[Gam[p][m][c_i] * (K_hat[m] - K_hat[c_i]) for c_i in range(3)] for m in range(3)] for p in range(3)]
    F_hat = [[[nabK[p][m][c_i] - nabK[m][p][c_i] for c_i in range(3)] for m in range(3)] for p in range(3)]
    Y_hat = [
        [sum(lc_eps(i, p, m) * F_hat[p][m][c_i] for p in range(3) for m in range(3)) * Fr(1, 2) for c_i in range(3)]
        for i in range(3)
    ]
    nabY = [
        [
            [sum(Gam[p][d][i] * Y_hat[d][c_i] - Gam[p][c_i][d] * Y_hat[i][d] for d in range(3)) for c_i in range(3)]
            for i in range(3)
        ]
        for p in range(3)
    ]
    gradJ_hat = [
        [
            sum(
                lc_eps(p, bi, c_i) * nabY[p][ii][c_i] + lc_eps(p, ii, c_i) * nabY[p][bi][c_i]
                for p in range(3)
                for c_i in range(3)
            )
            * Fr(1, 8)
            for ii in range(3)
        ]
        for bi in range(3)
    ]

    A, B, C = a * a, b * b, c * c
    P1 = 2 * A * (B + C) + (B - C) ** 2 - 3 * A ** 2
    P2 = 2 * B * (C + A) + (C - A) ** 2 - 3 * B ** 2
    P3 = 2 * C * (A + B) + (A - B) ** 2 - 3 * C ** 2
    dlnF_dA = (2 * (B + C) - 6 * A) / P1 + (2 * B + 2 * (A - C)) / P2 + (2 * C + 2 * (A - B)) / P3 - 2 / A
    dlnF_dB = (2 * A + 2 * (B - C)) / P1 + (2 * (C + A) - 6 * B) / P2 + (2 * C + 2 * (B - A)) / P3 - 2 / B
    dlnF_dC = (2 * A + 2 * (C - B)) / P1 + (2 * B + 2 * (C - A)) / P2 + (2 * (A + B) - 6 * C) / P3 - 2 / C
    expected_diag = [A * dlnF_dA / 2, B * dlnF_dB / 2, C * dlnF_dC / 2]
    return F_hat, Y_hat, gradJ_hat, expected_diag


if __name__ == "__main__":
    print("=== 1. Milnor Metrics on S^3 = SU(2): Empty Indefinite Branch, Global J <= 2 pi^2, Critical Points ===")
    random.seed(2026)
    n_in_U = 0
    ok_p1 = True
    ok_p2 = True
    ok_p3 = True
    n_nonround_U = 0
    for _ in range(500):
        A, B, C = sorted([Fr(random.randint(10, 40), random.randint(1, 8)) for _ in range(3)], reverse=True)
        u, v = A - B, B - C
        P1 = 2 * A * (B + C) + (B - C) ** 2 - 3 * A ** 2
        P2 = 2 * B * (C + A) + (C - A) ** 2 - 3 * B ** 2
        P3 = 2 * C * (A + B) + (A - B) ** 2 - 3 * C ** 2
        if not (P2 == (C + u) ** 2 + 4 * u * v and P2 > 0 and P3 == C * (2 * A + 2 * B - 3 * C) + (A - B) ** 2 and P3 > 0):
            ok_p1 = False
        if P1 > 0:
            n_in_U += 1
            S = P1 + P2 + P3
            FJ_abc = (P1 * P2 * P3) / (A * B * C) ** 2
            FJ_P = (512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1)) / (
                (S + P1) ** 2 * (S + P2) ** 2 * (S + P3) ** 2
            )
            if FJ_abc != FJ_P:
                ok_p2 = False
            if A == B == C:
                if FJ_P != 1:
                    ok_p2 = False
            else:
                n_nonround_U += 1
                if not (FJ_P < 1):
                    ok_p2 = False
                Ps = sorted([P1, P2, P3])
                p_min, p_mid, p_max = Ps
                diff_dlnF = (p_max - p_min) * (
                    Fr(1, p_min * p_max)
                    + Fr(1, (p_min + p_mid) * (p_max + p_mid))
                    - Fr(2, (S + p_min) * (S + p_max))
                )
                if not (diff_dlnF > (p_max - p_min) / (2 * p_min * p_max) > 0):
                    ok_p3 = False

    check(
        "P1 [exact]: P_2 > 0 and P_3 > 0 for all 500 random ordered Milnor triples A >= B >= C > 0",
        ok_p1 and n_in_U > 0,
        f"500 triples tested, {n_in_U} in U_Milnor",
    )
    check(
        "P2 [exact]: rational identity F_J == 512 P1 P2 P3 (P1+P2)(P2+P3)(P3+P1)/prod(S+Pi)^2 <= 1 (< 1 if non-round)",
        ok_p2,
        f"{n_in_U} triples in U_Milnor",
    )
    check(
        "P3 [exact]: strict derivative inequality d(ln F_J)/dP_min - d(ln F_J)/dP_max > (P_max-P_min)/(2 P_min P_max)",
        ok_p3 and n_nonround_U > 0,
        f"{n_nonround_U} non-round triples in U_Milnor",
    )

    # C1 [control]: Outside U_Milnor (A=5, B=1, C=1) -> P1 < 0, P2 > 0, P3 > 0, det M < 0
    A_o, B_o, C_o = Fr(5), Fr(1), Fr(1)
    P1_o = 2 * A_o * (B_o + C_o) + (B_o - C_o) ** 2 - 3 * A_o ** 2
    P2_o = 2 * B_o * (C_o + A_o) + (C_o - A_o) ** 2 - 3 * B_o ** 2
    P3_o = 2 * C_o * (A_o + B_o) + (A_o - B_o) ** 2 - 3 * C_o ** 2
    check(
        "C1 [control]: non-U Milnor metric (A,B,C)=(5,1,1) has P_1 < 0, P_2,P_3 > 0, det M < 0",
        P1_o == Fr(-55) and P2_o == Fr(25) and P3_o == Fr(25) and P1_o * P2_o * P3_o < 0,
        f"(P1,P2,P3)=({P1_o},{P2_o},{P3_o})",
    )

    print("\n=== 2. Tensorial 4th-Order Gradient (1/4) Sym(curl_g *F(g)) vs Analytic Variation on U_Milnor ===")
    triples = [
        (Fr(1), Fr(1), Fr(1)),
        (Fr(1), Fr(1), Fr(1, 2)),
        (Fr(10), Fr(11), Fr(12)),
        (Fr(11), Fr(12), Fr(13)),
        (Fr(12), Fr(13), Fr(14)),
    ]
    ok_p4 = True
    round_zero = False
    nonround_nz = True
    grad_summary = []
    for (a, b, c) in triples:
        F_hat, Y_hat, gradJ_hat, exp_diag = milnor_nabla_J(a, b, c)
        off_zero = all(gradJ_hat[i][j] == 0 for i in range(3) for j in range(3) if i != j)
        diag_match = all(gradJ_hat[i][i] == exp_diag[i] for i in range(3))
        tr_zero = sum(gradJ_hat[i][i] for i in range(3)) == 0
        ok_p4 &= off_zero and diag_match and tr_zero
        diag_vals = [gradJ_hat[i][i] for i in range(3)]
        if a == b == c:
            round_zero = all(v == 0 for v in diag_vals)
        else:
            nonround_nz &= any(v != 0 for v in diag_vals)
        grad_summary.append(f"({a},{b},{c})->{diag_vals[0]}")

    check(
        "P4 [exact]: tensorial nabla J / sqrt(det M) matches analytic diag((A/2) d(ln F_J)/dA, ...) with trace 0",
        ok_p4 and round_zero,
        "; ".join(grad_summary),
    )
    check(
        "C2 [control]: non-round Berger and triaxial metrics in U_Milnor fail stationarity (nabla J != 0)",
        nonround_nz,
        "all 4 non-round triples have nonzero nabla J",
    )

    print("\n=== 3. Exact Degree-5 Jet Verification of Noether Bianchi Identity div_g(nabla J(g)) == 0 ===")
    D5 = 5

    class Jet5:
        __slots__ = ("c",)

        def __init__(s, c=None):
            s.c = c if c is not None else {}

        @staticmethod
        def const(v):
            return Jet5({(0, 0, 0): Fr(v)} if v != 0 else {})

        def __add__(s, o):
            o = o if isinstance(o, Jet5) else Jet5.const(o)
            c = dict(s.c)
            for k, v in o.c.items():
                nv = c.get(k, Fr(0)) + v
                if nv == 0:
                    c.pop(k, None)
                else:
                    c[k] = nv
            return Jet5(c)
        __radd__ = __add__

        def __neg__(s):
            return Jet5({k: -v for k, v in s.c.items()})

        def __sub__(s, o):
            return s + (-(o if isinstance(o, Jet5) else Jet5.const(o)))

        def __rsub__(s, o):
            return Jet5.const(o) - s

        def __mul__(s, o):
            if not isinstance(o, Jet5):
                o = Fr(o)
                return Jet5({k: v * o for k, v in s.c.items() if v * o != 0})
            c = {}
            for (a0, a1, a2), va in s.c.items():
                sa = a0 + a1 + a2
                for (b0, b1, b2), vb in o.c.items():
                    if sa + b0 + b1 + b2 > D5:
                        continue
                    k = (a0 + b0, a1 + b1, a2 + b2)
                    c[k] = c.get(k, Fr(0)) + va * vb
            return Jet5({k: v for k, v in c.items() if v != 0})
        __rmul__ = __mul__

        def __pow__(s, n):
            out = Jet5.const(1)
            for _ in range(n):
                out = out * s
            return out

        def c0(s):
            return s.c.get((0, 0, 0), Fr(0))

        def inv(s):
            a = s.c0()
            u = (s - a) * (1 / a)
            out, p = Jet5.const(1), Jet5.const(1)
            for _ in range(D5):
                p = p * (-u)
                out = out + p
            return out * (1 / a)

        def sqrt(s):
            a = s.c0()
            r = Fr(math.isqrt(a.numerator), math.isqrt(a.denominator))
            u = (s - a) * (1 / a)
            out, p, coef = Jet5.const(1), Jet5.const(1), Fr(1)
            for k in range(1, D5 + 1):
                coef = coef * (Fr(1, 2) - (k - 1)) / k
                p = p * u
                out = out + p * coef
            return out * r

        def d(s, i):
            c = {}
            for (a0, a1, a2), v in s.c.items():
                a = [a0, a1, a2]
                if a[i] == 0:
                    continue
                m = a[i]
                a[i] -= 1
                c[(a[0], a[1], a[2])] = v * m
            return Jet5(c)

        def at0(s):
            return s.c.get((0, 0, 0), Fr(0))

    def det3(A):
        return (
            A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
        )

    def adj3(A):
        cof = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
                cof[i][j] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (i + j) % 2 == 0 else -1)
        return [[cof[j][i] for j in range(3)] for i in range(3)]

    def inv3(A):
        di = det3(A).inv()
        ad = adj3(A)
        return [[ad[i][j] * di for j in range(3)] for i in range(3)]

    def matmul(A, B):
        return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet5()) for j in range(3)] for i in range(3)]

    y = [Jet5({(1, 0, 0): Fr(1)}), Jet5({(0, 1, 0): Fr(1)}), Jet5({(0, 0, 1): Fr(1)})]
    g = [
        [1 - 5 * y[1] * y[1] - 2 * y[2] * y[2], Jet5(), Jet5()],
        [Jet5(), 1 - 4 * y[0] * y[0] - 2 * y[2] * y[2], Jet5()],
        [Jet5(), Jet5(), 1 - 2 * y[0] * y[0] + 1 * y[1] * y[1]],
    ]
    g[0][0] = g[0][0] + y[0] * y[1] * y[2] + Fr(1, 2) * y[0] ** 4 - Fr(1, 3) * y[1] ** 2 * y[2] ** 3
    g[1][1] = g[1][1] - Fr(1, 2) * y[0] ** 2 * y[2] + y[1] * y[2] ** 3 + Fr(1, 4) * y[0] ** 3 * y[1] ** 2
    g[2][2] = g[2][2] + Fr(2, 3) * y[0] * y[2] ** 2 - y[0] ** 2 * y[1] ** 2 + Fr(1, 5) * y[2] ** 5
    g[0][1] = g[1][0] = Fr(1, 3) * y[2] ** 3 + Fr(1, 2) * y[0] * y[1] ** 3 - Fr(1, 4) * y[0] * y[1] * y[2] ** 3
    g[0][2] = g[2][0] = -Fr(1, 2) * y[1] ** 3 + Fr(1, 3) * y[0] ** 3 * y[2] + Fr(1, 2) * y[0] ** 2 * y[1] ** 2 * y[2]
    g[1][2] = g[2][1] = Fr(1, 4) * y[0] ** 3 - Fr(1, 2) * y[1] ** 2 * y[2] ** 2 + Fr(1, 3) * y[0] * y[1] ** 4

    gi = inv3(g)
    dg = [[[g[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm = [
        [
            [
                sum((gi[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet5()) * Fr(1, 2)
                for j in range(3)
            ]
            for i in range(3)
        ]
        for l in range(3)
    ]
    Rc = [
        [
            sum(
                (
                    Gm[i][j][k].d(i)
                    - Gm[i][j][i].d(k)
                    + sum((Gm[i][i][l] * Gm[l][j][k] - Gm[i][k][l] * Gm[l][j][i] for l in range(3)), Jet5())
                    for i in range(3)
                ),
                Jet5(),
            )
            for k in range(3)
        ]
        for j in range(3)
    ]
    Rs = sum((gi[j][k] * Rc[j][k] for j in range(3) for k in range(3)), Jet5())
    Gcov = [[Rc[i][j] - Rs * g[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M = [[-sum((gi[a][c] * Gcov[c][b] for c in range(3)), Jet5()) for b in range(3)] for a in range(3)]
    sdM = det3(M).sqrt()
    sdg = det3(g).sqrt()
    sdg_inv = sdg.inv()
    Kmix = [[inv3(M)[a][b] * sdM for b in range(3)] for a in range(3)]
    Kcov = matmul(g, Kmix)
    def eval_sym_curl_cod(K_in):
        nabK_loc = [
            [
                [
                    K_in[m][c].d(p) - sum((Gm[d][p][m] * K_in[d][c] + Gm[d][p][c] * K_in[m][d] for d in range(3)), Jet5())
                    for c in range(3)
                ]
                for m in range(3)
            ]
            for p in range(3)
        ]
        F_loc = [[[nabK_loc[p][m][c] - nabK_loc[m][p][c] for c in range(3)] for m in range(3)] for p in range(3)]
        Y_loc = [
            [
                sum((lc_eps(i, p, m) * F_loc[p][m][c] for p in range(3) for m in range(3)), Jet5())
                * sdg_inv
                * Fr(1, 2)
                for c in range(3)
            ]
            for i in range(3)
        ]
        nabY_loc = [
            [
                [
                    Y_loc[i][c].d(a)
                    + sum((Gm[i][a][d] * Y_loc[d][c] - Gm[d][a][c] * Y_loc[i][d] for d in range(3)), Jet5())
                    for c in range(3)
                ]
                for i in range(3)
            ]
            for a in range(3)
        ]
        T_loc = [
            [
                sum(
                    (
                        lc_eps(a, b, c) * nabY_loc[a][i][c] + lc_eps(a, i, c) * nabY_loc[a][b][c]
                        for a in range(3)
                        for c in range(3)
                    ),
                    Jet5(),
                )
                * sdg_inv
                * Fr(1, 8)
                for i in range(3)
            ]
            for b in range(3)
        ]
        div_loc = [
            sum(
                (
                    T_loc[b][i].d(b)
                    + sum((Gm[b][b][d] * T_loc[d][i] + Gm[i][b][d] * T_loc[b][d] for d in range(3)), Jet5())
                    for b in range(3)
                ),
                Jet5(),
            ).at0()
            for i in range(3)
        ]
        return T_loc, div_loc

    gradJ, div_gradJ = eval_sym_curl_cod(Kcov)
    max_gJ = max(abs(gradJ[b][i].at0()) for b in range(3) for i in range(3))
    check(
        "P5 [exact]: degree-5 anisotropic 5-jet has nabla J(0) != 0 and exact div_g(nabla J)(0) == (0, 0, 0)",
        max_gJ > 0 and all(v == 0 for v in div_gradJ),
        f"max|nabla J(0)|={max_gJ}, div={div_gradJ}",
    )

    K_bad = [[-Gcov[i][j] for j in range(3)] for i in range(3)]
    T_bad, div_bad = eval_sym_curl_cod(K_bad)
    check(
        "C3 [control]: substituting non-cofactor K_bad = -G_cov into Sym(curl_g *Cod_g(.)) gives div != 0",
        any(v != 0 for v in div_bad),
        f"T_bad(0)_00={T_bad[0][0].at0()}, div_bad={div_bad}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
