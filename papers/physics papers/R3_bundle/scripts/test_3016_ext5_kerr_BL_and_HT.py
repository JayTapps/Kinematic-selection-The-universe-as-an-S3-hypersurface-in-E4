#!/usr/bin/env python3
r"""test_3016_ext5_kerr_BL_and_HT — Kerr Boyer-Lindquist slice, Smarr pole, and Hartle-Thorne O(1/r^5).

Serves: cross-checks for Kerr Boyer-Lindquist 3-slice realizability, exact Smarr horizon-pole sign flip
  at a = (sqrt(3)/2) M (OPEN_PROBLEMS.md Row 80), and asymptotic O(J^2) Hartle-Thorne vs Kerr Doran
  mass-quadrupole universality at O(1/r^5) (R3 §4, Prop. 3.3, Thm. 4.1; MA §2).

Conventions:
  - 3-metric signature (+, +, +) in coordinates (r, x = cos(theta), phi), units G = c = 1.
  - Negative Einstein endomorphism M^i_j = -G^i_j = (1/2) R delta^i_j - Ric^i_j (MA §2).
  - Codazzi polynomial R_poly(a, b, d) = (1/2)(d_a det M delta^d_b - d_b det M delta^d_a)
    - ((nabla_a M) adj(M))^d_b + ((nabla_b M) adj(M))^d_a, with 9 independent (a < b, d) components.
  - Exact rational truncated 3-variable jets (Jet, total degree D = 4) and exact 1-variable rational
    power series in Q[[u]]; floating-point checks state explicit tolerances below.

Pre-registered claims:
  P1 [exact] Flamm paraboloid control (a = 0, M = 1, r = 3, x = 1/2): R = 0, M = diag(2/27, -1/27, -1/27),
     det M = 2/3^9, and 0/9 nonzero components of R_poly.
  P2 [exact] Slow-spin Kerr Boyer-Lindquist 3-slice (a = 1/10, M = 1, r = 3, x = 1/2): det M > 0
     (inside U_{2,1}), while R_poly has 4/9 nonzero components.
  P3 [numeric, tol 1e-5] Horizon limit of M^r_r(h_BL) at Pythagorean spin a = 4/5 M (r_+ = 8/5 M),
     r = r_+ + 10^-6, x in {0, 1/2, 9/10}: matches Kerr horizon Gaussian curvature
     K_Gauss(H) = (r_+^2 + a^2)(r_+^2 - 3 a^2 x^2) / (r_+^2 + a^2 x^2)^3 within relative error 1e-5.
  P4 [exact] Near-pole sign flip across a = (sqrt(3)/2) M at (r = r_+ + 10^-5, x = 999/1000):
     M^r_r and det M have the same sign as K_Gauss(pole) = (r_+^2 - 3 a^2)/(r_+^2 + a^2)^2,
     positive for a = 4/5 M (r_+ = 8/5 M) and negative for a = 12/13 M (r_+ = 18/13 M) and
     a = 24/25 M (r_+ = 32/25 M).
  P5 [exact] Hartle-Thorne free-fall proper-time slice O(c) h_{rr} cancellation: solving the 4D eikonal
     equation g^{tt} + g^{rr} (d_r S)^2 = -1 directly as an exact 1-jet in c from g_{tt} = -f(1 + c A P_2),
     g_{rr} = f^{-1}(1 - c A P_2) at rational u_0 = sqrt(1 - f) in {1/5, 1/2, 3/5, 4/5} yields
     w' = -A(2 - f)/(2 f u_0) and induced component h_{rr} = g_{rr} + g_{tt} (d_r S)^2 = 1 + 0*c.
  P6 [exact + numeric, tol 1e-2] Large-r Laurent series in u = 1/x_r of Q_2^2(x_r), Q_2^1(x_r), and
     K(x_r) computed in Q[[u]] from their closed-form Legendre definitions: coefficients of u^-2..u^2
     vanish identically; leading terms are Q_2^2 = (8/5) u^3 + (64/35) u^5 + O(u^7),
     Q_2^1 = (2/5) u^3 + (13/35) u^5 + O(u^7), and K = -(8/5) u^3 + (4/5) u^4 - (64/35) u^5 + O(u^6);
     cross-checked numerically at x_r = 20 within 1e-2.
  P7 [numeric, tol 1e-18 HT / 1e-14 Kerr; exact closed-form invariants] Universal O(Q/r^5) negative
     Einstein endomorphism M^i_j / Q at (r, x) = (7, 2/5): all 9 components from the Hartle-Thorne
     asymptotic proper-time slice (central difference eps = 10^-12) and the even-in-a Kerr Doran slice
     (Pythagorean t = 10^-6) match M_closed; exact invariants satisfy R = 4 P_2 / r^5 and
     det M_closed = (1 + x^2)(9 + 7 x^2 - 4 x^4) / r^15, with numerator >= 9 > 0 on [-1, 1].
  C1 [control] Perturbing g_{rr} to f^{-1}(1 - (3/2) c A P_2) breaks the O(c) cancellation in h_{rr},
     yielding nonzero h_{rr}^{(1)} = -(1/2) A P_2.
  C2 [control] Flipping the sign of the Hartle-Thorne shift h_{rx} (from +2 to -2) breaks the O(1/r^5)
     match against M_closed (max discrepancy > 1e-4).
  C3 [control] Evaluating M^r_r(h_BL) away from the horizon (r = 3 M, a = 4/5 M, x = 0) fails to match
     K_Gauss(H) (relative error > 0.5).
"""
from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


D = 4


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
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet()) for j in range(3)] for i in range(3)]


def eval_kerr_BL(r0, x0, a_val, M_val, need_Rpoly=True):
    r = Jet({(0, 0, 0): Fr(r0), (1, 0, 0): Fr(1)})
    x = Jet({(0, 0, 0): Fr(x0), (0, 1, 0): Fr(1)})
    a = Fr(a_val)
    M = Fr(M_val)

    Sig = r * r + x * x * (a * a)
    Delta = r * r - r * (2 * M) + a * a
    s2 = 1 - x * x
    g_phph = (r * r + a * a + r * s2 * Sig.inv() * (2 * M * a * a)) * s2
    h = [
        [Sig * Delta.inv(), Jet(), Jet()],
        [Jet(), Sig * s2.inv(), Jet()],
        [Jet(), Jet(), g_phph],
    ]
    hi = inv3(h)
    dg = [[[h[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm = [
        [
            [
                sum((hi[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet()) * Fr(1, 2)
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
                    + sum((Gm[i][i][l] * Gm[l][j][k] - Gm[i][k][l] * Gm[l][j][i] for l in range(3)), Jet())
                    for i in range(3)
                ),
                Jet(),
            )
            for k in range(3)
        ]
        for j in range(3)
    ]
    Rs = sum((hi[j][k] * Rc[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov = [[Rc[i][j] - Rs * h[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M_end = [[-sum((hi[i][c] * Gcov[c][j] for c in range(3)), Jet()) for j in range(3)] for i in range(3)]
    dM = det3(M_end)

    R_nz = 0
    if need_Rpoly:
        P = adj3(M_end)
        nabM = [
            [
                [
                    M_end[c][b].d(a_i)
                    + sum((Gm[c][a_i][e] * M_end[e][b] - Gm[e][a_i][b] * M_end[c][e] for e in range(3)), Jet())
                    for b in range(3)
                ]
                for c in range(3)
            ]
            for a_i in range(3)
        ]
        nabM_P = [matmul(nabM[a_i], P) for a_i in range(3)]
        for a_i in range(3):
            for b in range(a_i + 1, 3):
                for d_i in range(3):
                    val = (
                        (dM.d(a_i) * (1 if b == d_i else 0) - dM.d(b) * (1 if a_i == d_i else 0)) * Fr(1, 2)
                        - nabM_P[a_i][d_i][b]
                        + nabM_P[b][d_i][a_i]
                    ).at0()
                    if val != 0:
                        R_nz += 1
    return {
        "Rs": Rs.at0(),
        "detM": dM.at0(),
        "Mrr": M_end[0][0].at0(),
        "Mxx": M_end[1][1].at0(),
        "Mpp": M_end[2][2].at0(),
        "R_nz": R_nz,
    }


# Exact 1-variable rational truncated power series in Q[[u]] through degree N_ser
def ser_add(a, b, s=Fr(1)):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Fr(0)) + s * (b[i] if i < len(b) else Fr(0)) for i in range(n)]


def ser_mul(a, b, deg):
    out = [Fr(0)] * (deg + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > deg:
            continue
        for j, bj in enumerate(b):
            if i + j <= deg and bj != 0:
                out[i + j] += ai * bj
    return out


def ser_scale(a, c):
    c = Fr(c)
    return [x * c for x in a]


def ht_eikonal_hrr_1jet(u0, A0, P20, alpha_grr=Fr(1)):
    """Solve 4D eikonal g^{tt} + g^{rr} (d_r S)^2 = -1 as exact 1-jet in c, return (w_prime, h_rr_0, h_rr_1)."""
    f = Fr(1) - u0 * u0
    # Represent 1-jet x0 + c * x1 as (x0, x1)
    def j1_mul(x, y):
        return (x[0] * y[0], x[0] * y[1] + x[1] * y[0])

    def j1_inv(x):
        return (Fr(1) / x[0], -x[1] / (x[0] * x[0]))

    def j1_sqrt(x, r0):
        # sqrt(x0 + c x1) = r0 + c * x1 / (2 r0)
        return (r0, x[1] / (2 * r0))

    eps = A0 * P20
    g_tt = (-f, -f * eps)
    g_rr = (Fr(1) / f, -alpha_grr * eps / f)
    gtt_up = j1_inv(g_tt)
    grr_up = j1_inv(g_rr)

    # (d_r S)^2 = (-1 - g^{tt}) / g^{rr}
    rhs_num = (Fr(-1) - gtt_up[0], -gtt_up[1])
    Sr2 = j1_mul(rhs_num, j1_inv(grr_up))
    Sr = j1_sqrt(Sr2, u0 / f)  # W_0' = sqrt(1 - f)/f = u0 / f
    w_prime = Sr[1] / P20

    # Pullback to S = const: dt = -(d_r S) dr + O(c) dtheta => h_{rr} = g_{rr} + g_{tt} (d_r S)^2 + O(c^2)
    h_rr = (g_rr[0] + j1_mul(g_tt, Sr2)[0], g_rr[1] + j1_mul(g_tt, Sr2)[1])
    return w_prime, h_rr[0], h_rr[1]


if __name__ == "__main__":
    # P1: Flamm paraboloid control (a = 0)
    res0 = eval_kerr_BL(Fr(3), Fr(1, 2), Fr(0), Fr(1))
    p1_ok = (
        res0["Rs"] == 0
        and res0["Mrr"] == Fr(2, 27)
        and res0["Mxx"] == Fr(-1, 27)
        and res0["Mpp"] == Fr(-1, 27)
        and res0["detM"] == Fr(2, 3**9)
        and res0["R_nz"] == 0
    )
    check(
        "P1 Flamm control (a=0, r=3, x=1/2, M=1): R=0, M=diag(2/27,-1/27,-1/27), det M=2/3^9, R_poly=0/9",
        p1_ok,
        f"Rs={res0['Rs']}, Mdiag=({res0['Mrr']},{res0['Mxx']},{res0['Mpp']}), detM={res0['detM']}, R_nz={res0['R_nz']}/9",
    )

    # P2: Slow-spin Kerr BL slice
    res_slow = eval_kerr_BL(Fr(3), Fr(1, 2), Fr(1, 10), Fr(1))
    check(
        "P2 Slow-spin Kerr BL (a=1/10, r=3, x=1/2, M=1): det M > 0 with 4/9 nonzero R_poly components",
        res_slow["detM"] > 0 and res_slow["R_nz"] == 4,
        f"detM={float(res_slow['detM']):+.6e}, R_nz={res_slow['R_nz']}/9",
    )

    # P3: Near-horizon limit M^r_r(h_BL) -> K_Gauss(H_Kerr) at a = 4/5 M (r_+ = 8/5 M)
    a_p = Fr(4, 5)
    M_p = Fr(1)
    rp = Fr(8, 5)
    max_hor_rel = 0.0
    for x_val in [Fr(0), Fr(1, 2), Fr(9, 10)]:
        Kg = (rp**2 + a_p**2) * (rp**2 - 3 * (a_p**2) * (x_val**2)) / (rp**2 + (a_p**2) * (x_val**2)) ** 3
        res_near = eval_kerr_BL(rp + Fr(1, 10**6), x_val, a_p, M_p, need_Rpoly=False)
        rel_err = abs(float(res_near["Mrr"] - Kg)) / abs(float(Kg))
        max_hor_rel = max(max_hor_rel, rel_err)
    check(
        "P3 Kerr BL horizon limit M^r_r -> K_Gauss(H) at a=4/5 M, r=r_+ + 1e-6, x in {0, 1/2, 9/10}",
        max_hor_rel < 1e-5,
        f"max rel err={max_hor_rel:.2e} < 1e-5",
    )

    # P4: Near-pole sign flip across a = (sqrt(3)/2) M
    pole_cases = [
        ("a=4/5", Fr(4, 5), Fr(8, 5), True),
        ("a=12/13", Fr(12, 13), Fr(18, 13), False),
        ("a=24/25", Fr(24, 25), Fr(32, 25), False),
    ]
    p4_ok = True
    p4_details = []
    for label, a_r, rp_r, expect_pos in pole_cases:
        Kg_pole = (rp_r**2 - 3 * a_r**2) / (rp_r**2 + a_r**2) ** 2
        res_po = eval_kerr_BL(rp_r + Fr(1, 10**5), Fr(999, 1000), a_r, Fr(1), need_Rpoly=False)
        ok_case = (
            (Kg_pole > 0) == expect_pos
            and (res_po["Mrr"] > 0) == expect_pos
            and (res_po["detM"] > 0) == expect_pos
        )
        p4_ok = p4_ok and ok_case
        p4_details.append(f"{label}: Kg={float(Kg_pole):+.4f}, Mrr={float(res_po['Mrr']):+.4f}, detM={float(res_po['detM']):+.2e}")
    check(
        "P4 Near-pole M^r_r and det M sign flip across Smarr bound a = (sqrt(3)/2) M",
        p4_ok,
        "; ".join(p4_details),
    )

    # P5: Hartle-Thorne O(c) h_{rr} cancellation derived from 4D eikonal equation + pullback
    A0_test, P20_test = Fr(7, 5), Fr(3, 11)
    p5_ok = True
    for u0 in [Fr(1, 5), Fr(1, 2), Fr(3, 5), Fr(4, 5)]:
        f_val = Fr(1) - u0 * u0
        w_prime, hrr0, hrr1 = ht_eikonal_hrr_1jet(u0, A0_test, P20_test, alpha_grr=Fr(1))
        w_prime_want = -A0_test * (2 - f_val) / (2 * f_val * u0)
        if not (w_prime == w_prime_want and hrr0 == Fr(1) and hrr1 == Fr(0)):
            p5_ok = False
    check(
        "P5 Hartle-Thorne O(c) h_{rr} cancellation from 4D eikonal equation at 4 rational u_0=sqrt(1-f)",
        p5_ok,
        "w' matches -A(2-f)/(2 f sqrt(1-f)) and h_rr = 1 + 0*c exactly",
    )

    # P6: Large-r Laurent series of Q_2^2(1/u), Q_2^1(1/u), K(1/u) from closed-form Legendre definitions
    N_ser = 9
    # L(u) = ln((1+u)/(1-u)) = 2 sum_{k>=0} u^{2k+1}/(2k+1)
    L_ser = [Fr(2, k) if k % 2 == 1 else Fr(0) for k in range(N_ser + 1)]
    # inv_1_u2 = (1 - u^2)^{-1} = sum_{k>=0} u^{2k}
    inv_1_u2 = [Fr(1) if k % 2 == 0 else Fr(0) for k in range(N_ser + 1)]
    # sqrt(1 - u^2) = sum_{k>=0} binom(1/2, k) (-u^2)^k
    sqrt_1_u2 = [Fr(0)] * (N_ser + 1)
    binom = Fr(1)
    for k in range(N_ser // 2 + 1):
        sqrt_1_u2[2 * k] = binom * ((-1) ** k)
        binom = binom * (Fr(1, 2) - k) / (k + 1)

    # u^2 Q_2^2(1/u) = (3/2)(1 - u^2) L(u) - (3 u - 5 u^3)(1 - u^2)^{-1}
    one_m_u2 = [Fr(1), Fr(0), Fr(-1)] + [Fr(0)] * (N_ser - 2)
    poly_3u_5u3 = [Fr(0), Fr(3), Fr(0), Fr(-5)] + [Fr(0)] * (N_ser - 3)
    u2_Q22 = ser_add(
        ser_scale(ser_mul(one_m_u2, L_ser, N_ser), Fr(3, 2)),
        ser_mul(poly_3u_5u3, inv_1_u2, N_ser),
        Fr(-1),
    )
    # u^2 Q_2^1(1/u) = sqrt(1 - u^2) * [ u(3 - 2 u^2)(1 - u^2)^{-1} - (3/2) L(u) ]
    poly_3u_2u3 = [Fr(0), Fr(3), Fr(0), Fr(-2)] + [Fr(0)] * (N_ser - 3)
    bracket_q21 = ser_add(ser_mul(poly_3u_2u3, inv_1_u2, N_ser), ser_scale(L_ser, Fr(3, 2)), Fr(-1))
    u2_Q21 = ser_mul(sqrt_1_u2, bracket_q21, N_ser)
    # u^2 K(1/u) = (2 u / sqrt(1 - u^2)) (u^2 Q_2^1) - u^2 Q_2^2 = 2 u * bracket_q21 - u^2 Q_2^2
    two_u = [Fr(0), Fr(2)] + [Fr(0)] * (N_ser - 1)
    u2_K = ser_add(ser_mul(two_u, bracket_q21, N_ser), u2_Q22, Fr(-1))

    # u^2 * F(u) indices 0..7 correspond to u^{-2}..u^{5} in F(u)
    p6_exact = (
        all(u2_Q22[j] == 0 for j in range(5))
        and u2_Q22[5] == Fr(8, 5)
        and u2_Q22[6] == Fr(0)
        and u2_Q22[7] == Fr(64, 35)
        and all(u2_Q21[j] == 0 for j in range(5))
        and u2_Q21[5] == Fr(2, 5)
        and u2_Q21[6] == Fr(0)
        and u2_Q21[7] == Fr(13, 35)
        and all(u2_K[j] == 0 for j in range(5))
        and u2_K[5] == Fr(-8, 5)
        and u2_K[6] == Fr(4, 5)
        and u2_K[7] == Fr(-64, 35)
    )
    xv = 20.0
    L_val = math.log((xv + 1.0) / (xv - 1.0))
    Q22_v = 1.5 * (xv**2 - 1.0) * L_val - (3.0 * xv**3 - 5.0 * xv) / (xv**2 - 1.0)
    Q21_v = math.sqrt(xv**2 - 1.0) * ((3.0 * xv**2 - 2.0) / (xv**2 - 1.0) - 1.5 * xv * L_val)
    K_v = (2.0 / math.sqrt(xv**2 - 1.0)) * Q21_v - Q22_v
    err_q22 = abs(xv**3 * Q22_v - 1.6)
    err_q21 = abs(xv**3 * Q21_v - 0.4)
    err_K = abs(xv**3 * K_v - (-1.6 + 0.8 / xv))
    p6_num = err_q22 < 0.01 and err_q21 < 0.01 and err_K < 0.01
    check(
        "P6 Legendre Laurent series Q_2^2, Q_2^1, K in Q[[u]] through u^5 and numeric check at x_r=20",
        p6_exact and p6_num,
        f"u^3..u^5: Q22=({u2_Q22[5]},{u2_Q22[6]},{u2_Q22[7]}), Q21=({u2_Q21[5]},{u2_Q21[6]},{u2_Q21[7]}), "
        f"K=({u2_K[5]},{u2_K[6]},{u2_K[7]}); x=20 errs=({err_q22:.2e},{err_q21:.2e},{err_K:.2e})",
    )

    # P7: Universal O(Q/r^5) negative Einstein endomorphism M^i_j / Q (Hartle-Thorne vs Kerr Doran)
    r0_v, x0_v = Fr(7), Fr(2, 5)

    def eval_M_ht_asym(eps_val, shift_coeff=Fr(2)):
        r = Jet({(0, 0, 0): r0_v, (1, 0, 0): Fr(1)})
        x = Jet({(0, 0, 0): x0_v, (0, 1, 0): Fr(1)})
        P2 = (x * x * 3 - 1) * Fr(1, 2)
        s2 = 1 - x * x
        r_inv = r.inv()
        r2_inv = r_inv * r_inv
        r3_inv = r2_inv * r_inv
        h = [
            [Jet.const(1), x * r2_inv * (shift_coeff * eps_val), Jet()],
            [x * r2_inv * (shift_coeff * eps_val), r * r * s2.inv() * (1 + P2 * r3_inv * (2 * eps_val)), Jet()],
            [Jet(), Jet(), r * r * s2 * (1 + P2 * r3_inv * (2 * eps_val))],
        ]
        hi = inv3(h)
        dg = [[[h[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
        Gm = [
            [
                [
                    sum((hi[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet()) * Fr(1, 2)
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
                        + sum((Gm[i][i][l] * Gm[l][j][k] - Gm[i][k][l] * Gm[l][j][i] for l in range(3)), Jet())
                        for i in range(3)
                    ),
                    Jet(),
                )
                for k in range(3)
            ]
            for j in range(3)
        ]
        Rmix = [[sum((hi[i][k] * Rc[k][j] for k in range(3)), Jet()).at0() for j in range(3)] for i in range(3)]
        Rs = Rmix[0][0] + Rmix[1][1] + Rmix[2][2]
        return [[(Rs * Fr(1, 2) if i == j else Fr(0)) - Rmix[i][j] for j in range(3)] for i in range(3)]

    eps_d = Fr(1, 10**12)
    Mp = eval_M_ht_asym(eps_d)
    Mm = eval_M_ht_asym(-eps_d)
    M_lin = [[(Mp[i][j] - Mm[i][j]) / (2 * eps_d) for j in range(3)] for i in range(3)]

    r4, r5, r6 = r0_v**4, r0_v**5, r0_v**6
    t_pyth = Fr(1, 10**6)
    a_pyth = 2 * t_pyth * r0_v / (1 - t_pyth**2)
    M_bh = Fr(2) * r0_v
    Q_kerr_pyth = -M_bh * a_pyth**2

    def jet_sqrt_local(j_val, sqrt0):
        y_j = Jet.const(sqrt0)
        for _ in range(4):
            y_j = (y_j + j_val * y_j.inv()) * Fr(1, 2)
        return y_j

    def eval_M_kerr_doran_exact(a_v, M_v, sqrt_r2a2_0):
        r = Jet({(0, 0, 0): r0_v, (1, 0, 0): Fr(1)})
        x = Jet({(0, 0, 0): x0_v, (0, 1, 0): Fr(1)})
        s2 = 1 - x * x
        a2 = a_v * a_v
        Sig = r * r + a2 * x * x
        r2a2 = r * r + a2
        alp = jet_sqrt_local(r * r2a2 * (2 * M_v), 2 * r0_v * sqrt_r2a2_0)
        h_rr = Sig * r2a2.inv()
        h_rp = -a_v * s2 * alp * r2a2.inv()
        h_xx = Sig * s2.inv()
        h_pp = r2a2 * s2 + a2 * s2 * s2 * alp * alp * (Sig * r2a2).inv()
        h = [
            [h_rr, Jet(), h_rp],
            [Jet(), h_xx, Jet()],
            [h_rp, Jet(), h_pp],
        ]
        hi = inv3(h)
        dg = [[[h[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
        Gm = [
            [
                [
                    sum((hi[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet()) * Fr(1, 2)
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
                        + sum((Gm[i][i][l] * Gm[l][j][k] - Gm[i][k][l] * Gm[l][j][i] for l in range(3)), Jet())
                        for i in range(3)
                    ),
                    Jet(),
                )
                for k in range(3)
            ]
            for j in range(3)
        ]
        Rmix = [[sum((hi[i][k] * Rc[k][j] for k in range(3)), Jet()).at0() for j in range(3)] for i in range(3)]
        Rs = Rmix[0][0] + Rmix[1][1] + Rmix[2][2]
        return [[(Rs * Fr(1, 2) if i == j else Fr(0)) - Rmix[i][j] for j in range(3)] for i in range(3)]

    sqrt_r2a2_0 = r0_v * (1 + t_pyth**2) / (1 - t_pyth**2)
    M_kerr_p = eval_M_kerr_doran_exact(a_pyth, M_bh, sqrt_r2a2_0)
    M_kerr_m = eval_M_kerr_doran_exact(-a_pyth, M_bh, sqrt_r2a2_0)
    M_kerr_per_Q = [[(M_kerr_p[i][j] + M_kerr_m[i][j]) / (2 * Q_kerr_pyth) for j in range(3)] for i in range(3)]

    M_closed = [
        [-3 * (1 - 3 * x0_v**2) / r5, -7 * x0_v / r4, Fr(0)],
        [-7 * x0_v * (1 - x0_v**2) / r6, (3 - 5 * x0_v**2) / r5, Fr(0)],
        [Fr(0), Fr(0), -(1 + x0_v**2) / r5],
    ]
    max_err_ht = max(abs(float(M_lin[i][j] - M_closed[i][j])) for i in range(3) for j in range(3))
    max_err_kerr = max(abs(float(M_kerr_per_Q[i][j] - M_closed[i][j])) for i in range(3) for j in range(3))

    tr_M_closed = M_closed[0][0] + M_closed[1][1] + M_closed[2][2]
    R_closed = 2 * tr_M_closed
    det_M_closed = (M_closed[0][0] * M_closed[1][1] - M_closed[0][1] * M_closed[1][0]) * M_closed[2][2]
    det_M_formula = (1 + x0_v**2) * (9 + 7 * x0_v**2 - 4 * x0_v**4) / (r5**3)
    min_num = min((1 + s) * (9 + 7 * s - 4 * s * s) for s in [Fr(k, 100) for k in range(101)])
    p7_ok = (
        max_err_ht < 1e-18
        and max_err_kerr < 1e-14
        and R_closed == 4 * ((3 * x0_v**2 - 1) * Fr(1, 2)) / r5
        and det_M_closed == det_M_formula
        and min_num == Fr(9)
    )
    check(
        "P7 Universal O(Q/r^5) M^i_j/Q: HT and Kerr Doran match M_closed across all 9 comps, R and det M verified",
        p7_ok,
        f"max_err_ht={max_err_ht:.2e}, max_err_kerr={max_err_kerr:.2e}, min_det_num={min_num}",
    )

    # C1 [control]: Perturbed g_{rr} coefficient breaks h_{rr}^{(1)} == 0
    _, _, hrr1_ctrl = ht_eikonal_hrr_1jet(Fr(1, 2), A0_test, P20_test, alpha_grr=Fr(3, 2))
    want_ctrl = Fr(-1, 2) * A0_test * P20_test
    check(
        "C1 [control] Perturbed g_{rr} coeff (alpha=3/2) breaks O(c) h_{rr} cancellation",
        hrr1_ctrl != 0 and hrr1_ctrl == want_ctrl,
        f"h_rr^(1)={hrr1_ctrl} (expected {want_ctrl}, nonzero)",
    )

    # C2 [control]: Flipped HT shift h_{rx} sign breaks universal O(1/r^5) match
    Mp_bad = eval_M_ht_asym(eps_d, shift_coeff=Fr(-2))
    Mm_bad = eval_M_ht_asym(-eps_d, shift_coeff=Fr(-2))
    M_lin_bad = [[(Mp_bad[i][j] - Mm_bad[i][j]) / (2 * eps_d) for j in range(3)] for i in range(3)]
    max_err_bad = max(abs(float(M_lin_bad[i][j] - M_closed[i][j])) for i in range(3) for j in range(3))
    check(
        "C2 [control] Flipped HT shift h_{rx} sign breaks match against M_closed",
        max_err_bad > 1e-4,
        f"max_err_bad={max_err_bad:.2e} > 1e-4",
    )

    # C3 [control]: Non-horizon radius r = 3 M fails M^r_r == K_Gauss(H)
    Kg_eq = (rp**2 + a_p**2) * (rp**2) / (rp**2) ** 3
    res_far = eval_kerr_BL(Fr(3), Fr(0), a_p, M_p, need_Rpoly=False)
    rel_far = abs(float(res_far["Mrr"] - Kg_eq)) / abs(float(Kg_eq))
    check(
        "C3 [control] Away from horizon (r=3 M, a=4/5 M, x=0), M^r_r differs from K_Gauss(H)",
        rel_far > 0.5,
        f"Mrr(r=3)={float(res_far['Mrr']):+.6f}, K_Gauss(H)={float(Kg_eq):+.6f}, rel_err={rel_far:.3f} > 0.5",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
