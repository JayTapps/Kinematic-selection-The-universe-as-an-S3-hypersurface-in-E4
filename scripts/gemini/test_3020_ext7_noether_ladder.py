#!/usr/bin/env python3
r"""test_3020_ext7_noether_ladder — Noether I & II across the quermassintegral ladder, nabla W_1, TT AF positivity, and Wald/Komar.

Serves: derivation §104 (row 153), derivation §105.3 (row 155), G1, R2 Thm. 3.2, R3 §5 Prop. 5.1.
  Imports exact polynomial helpers from test_3019_ext6_cubic_AF_and_mellin and degree-4 jet helpers
  from test_3001_item1_J_gradient.

Conventions:
  - 3-metric signature (+, +, +), units G = c = 1; negative Einstein endomorphism M^a_b = -G^a_b = (1/2) R delta^a_b - Ric^a_b.
  - Unit S^3 subset R^4 with left-invariant orthonormal quaternion frame {e_0, e_1, e_2} ([e_a, e_b] = 2 eps_{abc} e_c),
    L_h = nabla^2 h + h gamma, normalized quermassintegrals w_k = W_k / (2 pi^2).
  - Exact rational arithmetic (Fractions, Jet4, Jet5) for Parts 1-3 and Flamm horizon; float64 (tol 1e-14)
    for relativistic star profiles in Part 4.

Pre-registered claims:
  P1 [exact] Noether I on generic finite-amplitude non-zonal convex leaf h_0 (with l=1 shift) across
     parallel-advance shifts delta in {0, 1/2, 3, -1/3}: all 16 E^4 translation laws vanish, all 3
     Minkowski-Hsiung scaling laws hold, both advance charges I_2 = w_2^2 - 3 w_1 w_3 and
     I_3 = 27 w_0 w_3^2 - 9 w_1 w_2 w_3 + 2 w_2^3 == 27 avg(det L_{f~}) are invariant across delta,
     the depressed Steiner cubic holds identically, and u_crit^2 = I_2/9 > 0.
  P2 [exact + numeric] Skewness sign flip on zonal quadrupole +/- (x0^2 - 1/4): C_3/(2 pi^2) = +/- 5/64,
     I_2 = 15/16 (this script's I_2 = w_2^2 - 3 w_1 w_3 is 3 I_2/(2 pi^2) in M3's notation, where
     I_2/(2 pi^2) = 5/16), and at the W_1 = 0 radius u_crit = sqrt(5/48), w_0(u_crit) > 0 for (+) and < 0 for (-).
  P3 [exact] Noether II 4th-order entropy gradient nabla W_1(g) on generic anisotropic non-realizable
     metric in U (Jet4): Euler-Lagrange variation identity and scaling trace law hold identically.
  P4 [exact] Triaxial realizable leaf z = (y0^2 + 2 y1^2 + 4 y2^2)/2 + y0 y1 y2/3 (Jet4): Euler-Lagrange
     identity, scaling trace law, K-orthogonality D_B . K == 0, and (nabla W_1) . K == R/2 hold identically.
  P5 [exact] Degree-5 jet (Jet5) Noether II Bianchi law on generic anisotropic non-realizable 5-jet
     (seed 2027): max |nabla W_1(0)| > 0 and exact covariant divergence div_g(nabla W_1(g)) == [0, 0, 0].
  P6 [exact] Analytic S^3 TT eigentensors h^{(k)} (n = k + 3 = 3, 4, 5): traceless, divergence-free,
     delta M == -(1/2)(n^2 - 1) h, exact 4-rung Hessian eigenvalues lam_0 = -1/2, lam_1 = (n^4 - 3 n^2 - 6)/8,
     lam_2 = -(n^2 + 1)/4, lam_3 = -n^2(n^2 - 1)/8, and both Alexandrov-Fenchel TT Hessians equal (3/4)(n^2 - 1)^2.
  P7 [exact] Zeta-regularized TT traces computed directly from exact even polynomials 2(n^2 - 4) lam_k(n)
     via zeta(0) = -1/2, zeta(-2j) = 0 (j >= 1) with n = 1, 2 subtracted: Tr_zeta(lam_0..3) = [-5, -9, -4, 0]
     and both AF combinations equal Tr_zeta((3/4)(n^2 - 1)^2) == +3.
  P8 [exact] Global nonlinear Milnor Smarr/AF identity on U_Milnor: computing M = -G directly from the
     Koszul Levi-Civita connection of left-invariant g = diag(A, B, C) on SU(2) at 4 points gives
     M_i = P_i/(A B C) > 0 and w_2^2 - 3 w_1 w_3 == (3/2)(A B C)||M^{tf}||_F^2 >= 0 (0 iff A = B = C).
  P9 [numeric, tol 1e-14] Komar charge and Tolman integral in relativistic static stars:
     (a) uniform-density Schwarzschild interior star (2M/R = 0.4): Q_Komar(r) == F(r)(m + 4 pi r^3 p) == m(r)
         and dQ/dr == 4 pi r^2 F(rho + 3 p) across 0 < r <= R, with F(R) = 1, Q_Komar(R) = M;
     (b) non-uniform anisotropic star: Q_Komar(r) != m(r) for r < R, yet Q_Komar == F(m + 4 pi r^3 p_r) and
         dQ/dr == 4 pi r^2 F(rho + p_r + 2 p_t) hold within relative error 1e-14.
  P10 [exact] E^4 Flamm horizon Wald Noether charge (M = 5): vertex curvature kappa = 1/(4 M) derived from
      r(Z) = 2 M + Z^2/(8 M) matches surface gravity (1/2) f'(2 M), and Q_Wald[xi_E] = kappa A_H/(8 pi)
      == T_H S_H == M/2 == Q_Komar(r_+)/2.
  C1 [control] Perturbed combination w_2^2 - 2 w_1 w_3 (wrong coefficient 2 vs 3) fails parallel-advance
     invariance across delta in {0, 1/2, 3, -1/3}.
  C2 [control] Omitting the 4th-order double-curl term D_B from nabla W_1(g) (keeping only the ADM term)
     breaks both the off-shell Euler-Lagrange identity (Jet4) and the Bianchi law div_g(adm_part) != 0 (Jet5).
  C3 [control] Outside U_Milnor at (A, B, C) = (1, 1, 5), the Koszul Einstein endomorphism M has a negative
     eigenvalue; and perturbing af1_eig from 6 lam_2 - 3 lam_1 - 9 lam_3 to 6 lam_2 - 2 lam_1 - 9 lam_3
     breaks af1_eig == af2_eig at n = 3, 4, 5.
  C4 [control] Omitting the focusing factor F(r) from F(r)(m + 4 pi r^3 p_r) fails the Komar identity
     inside both the uniform and non-uniform stars (relative error > 0.05 at r = 0.4 R_s).
"""
from fractions import Fraction as Fr
import itertools
import math
import random
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I

from test_3019_ext6_cubic_AF_and_mellin import (
    poly_add, poly_mul, L_matrix_poly, det3_poly, s2_poly, sphere_avg, X_MON, e_op
)
from test_3001_item1_J_gradient import (
    Jet as Jet4, y as y4, tau_var, det3 as det3_4, inv3 as inv3_4,
    matmul as matmul_4, christoffel as christoffel_4, ricci as ricci_4,
    lc_eps, build_fixtures
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ==============================================================================
# Degree-5 jet engine for exact covariant divergence div_g(nabla W_1) == 0 check
# ==============================================================================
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
        nr, dr = math.isqrt(a.numerator), math.isqrt(a.denominator)
        if nr * nr != a.numerator or dr * dr != a.denominator:
            raise ValueError(f"Non-square rational leading term: {a}")
        r = Fr(nr, dr)
        u = (s - a) * (1 / a)
        out, p, cf = Jet5.const(1), Jet5.const(1), Fr(1)
        for k in range(1, D5 + 1):
            cf = cf * (Fr(1, 2) - (k - 1)) / k
            p = p * u
            out = out + p * cf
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


def det3_5(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def adj3_5(A):
    cof = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            cof[i][j] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (i + j) % 2 == 0 else -1)
    return [[cof[j][i] for j in range(3)] for i in range(3)]


def inv3_5(A):
    di = det3_5(A).inv()
    ad = adj3_5(A)
    return [[ad[i][j] * di for j in range(3)] for i in range(3)]


def matmul_5(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet5()) for j in range(3)] for i in range(3)]


def koszul_milnor_M(A, B, C):
    """Compute exact M^a_b = -G^a_b directly from Koszul connection of left-invariant g = diag(A,B,C) on SU(2)."""
    g = [[A if (i == 0 and j == 0) else (B if (i == 1 and j == 1) else (C if (i == 2 and j == 2) else Fr(0)))
          for j in range(3)] for i in range(3)]
    gi = [[Fr(1) / g[i][i] if i == j else Fr(0) for j in range(3)] for i in range(3)]
    # [e_i, e_j] = c^m_{ij} e_m with c^m_{ij} = 2 eps_{ijm}, constant metric => e_i(g_{jk}) = 0
    Gam_low = [[[Fr(0)] * 3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                val = Fr(0)
                for m in range(3):
                    c_ijm = 2 * lc_eps(i, j, m)
                    c_ikm = 2 * lc_eps(i, k, m)
                    c_jkm = 2 * lc_eps(j, k, m)
                    if c_ijm:
                        val += c_ijm * g[m][k]
                    if c_ikm:
                        val -= c_ikm * g[m][j]
                    if c_jkm:
                        val -= c_jkm * g[m][i]
                Gam_low[i][j][k] = val * Fr(1, 2)
    Gm = [[[sum(gi[l][k] * Gam_low[i][j][k] for k in range(3)) for j in range(3)] for i in range(3)] for l in range(3)]
    Rc = [[Fr(0)] * 3 for _ in range(3)]
    for k in range(3):
        for j in range(3):
            acc = Fr(0)
            for i in range(3):
                for m in range(3):
                    acc += Gm[i][i][m] * Gm[m][j][k] - Gm[i][j][m] * Gm[m][i][k]
                    c_ijm = 2 * lc_eps(i, j, m)
                    if c_ijm:
                        acc -= c_ijm * Gm[i][m][k]
            Rc[k][j] = acc
    Rmix = [[sum(gi[a][c] * Rc[c][b] for c in range(3)) for b in range(3)] for a in range(3)]
    Rs = Rmix[0][0] + Rmix[1][1] + Rmix[2][2]
    return [[(Rs * Fr(1, 2) if a == b else Fr(0)) - Rmix[a][b] for b in range(3)] for a in range(3)]


def zeta_reg_even_poly_n_ge_3(coeffs_even):
    """Exact sum_{n>=3} (sum_k coeffs_even[k] n^{2k}) n^{-s}|_{s=0} using zeta(0)=-1/2, zeta(-2k)=0 (k>=1)."""
    # sum_{n>=3} n^{2k-s} = zeta(s - 2k) - 1 - 2^{2k - s}; at s = 0:
    #   k = 0: -1/2 - 1 - 1 = -5/2
    #   k >= 1: 0 - 1 - 2^{2k}
    tot = Fr(0)
    for k, c in enumerate(coeffs_even):
        if k == 0:
            tot += c * (Fr(-1, 2) - Fr(1) - Fr(1))
        else:
            tot += c * (Fr(0) - Fr(1) - Fr(2 ** (2 * k)))
    return tot


def poly_mul_1d(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def verify_part1_noether1_and_advance_charges():
    h0 = poly_add(
        poly_add({(0, 0, 0, 0): Fr(2)}, poly_add({(2, 0, 0, 0): Fr(1, 3)}, {(0, 0, 0, 0): Fr(-1, 12)})),
        poly_add(poly_add({(1, 1, 0, 0): Fr(1, 4)}, {(1, 1, 1, 0): Fr(1, 5)}), {(0, 0, 1, 0): Fr(1, 6)}),
    )
    a_bar = sphere_avg(h0)
    f_tilde = poly_add(h0, {(0, 0, 0, 0): -a_bar})
    det_ftilde_avg = sphere_avg(det3_poly(L_matrix_poly(f_tilde)))

    I2_ref, I3_ref = None, None
    p1_ok = True
    bad_I2_vals = []
    for delta in [Fr(0), Fr(1, 2), Fr(3), Fr(-1, 3)]:
        hd = poly_add(h0, {(0, 0, 0, 0): delta})
        L = L_matrix_poly(hd)
        trL = poly_add(L[0][0], poly_add(L[1][1], L[2][2]))
        s2L = s2_poly(L)
        dL = det3_poly(L)
        w0, w1, w2, w3 = sphere_avg(dL), sphere_avg(s2L), sphere_avg(trL), Fr(1)

        for mu in range(4):
            for sig in (dL, s2L, trL, {(0, 0, 0, 0): Fr(1)}):
                if sphere_avg(poly_mul(X_MON[mu], sig)) != 0:
                    p1_ok = False

        if sphere_avg(poly_mul(hd, s2L)) != 3 * w0:
            p1_ok = False
        if sphere_avg(poly_mul(hd, trL)) != w1:
            p1_ok = False
        if 3 * sphere_avg(hd) != w2:
            p1_ok = False

        I2 = w2 * w2 - 3 * w1 * w3
        I3 = 27 * w0 * w3 * w3 - 9 * w1 * w2 * w3 + 2 * w2 * w2 * w2
        bad_I2_vals.append(w2 * w2 - 2 * w1 * w3)
        if I2_ref is None:
            I2_ref, I3_ref = I2, I3
        if I2 != I2_ref or I3 != I3_ref or I3 != 27 * det_ftilde_avg:
            p1_ok = False

        u = a_bar + delta
        if w2 != 3 * u or w1 != 3 * u * u - I2 * Fr(1, 3) or w0 != u * u * u - (I2 * Fr(1, 3)) * u + I3 * Fr(1, 27):
            p1_ok = False

    u_crit2 = I2_ref * Fr(1, 9)
    p1_ok = p1_ok and (u_crit2 > 0)
    check(
        "P1 Noether I: 16 translation laws, 3 scaling laws, invariant I_2 and I_3, depressed Steiner cubic, u_crit^2 > 0",
        p1_ok,
        f"I_2={I2_ref}, I_3/27={det_ftilde_avg}, u_crit^2={u_crit2} (u_crit={math.sqrt(float(u_crit2)):.6f})",
    )

    # P2: Skewness sign flip on +/- (x0^2 - 1/4)
    fz_plus = poly_add({(2, 0, 0, 0): Fr(1)}, {(0, 0, 0, 0): Fr(-1, 4)})
    fz_minus = {k: -v for k, v in fz_plus.items()}
    c3_plus = sphere_avg(det3_poly(L_matrix_poly(fz_plus)))
    c3_minus = sphere_avg(det3_poly(L_matrix_poly(fz_minus)))
    i2_z = -3 * sphere_avg(s2_poly(L_matrix_poly(fz_plus)))
    uc_z = math.sqrt(float(i2_z) / 9.0)
    w0_at_uc_plus = float(c3_plus) - (2.0 / 3.0) * (float(i2_z) / 3.0) * uc_z
    w0_at_uc_minus = float(c3_minus) - (2.0 / 3.0) * (float(i2_z) / 3.0) * uc_z
    p2_ok = (
        c3_plus == Fr(5, 64)
        and c3_minus == Fr(-5, 64)
        and i2_z == Fr(15, 16)
        and w0_at_uc_plus > 0.0
        and w0_at_uc_minus < 0.0
    )
    check(
        "P2 Zonal quadrupole +/- (x0^2 - 1/4): C_3/(2pi^2)=+/-5/64, I_2=15/16, w_0(u_crit) flips sign",
        p2_ok,
        f"c3=+/-{c3_plus}, i2={i2_z}, w0(u_crit)=({w0_at_uc_plus:+.6f}, {w0_at_uc_minus:+.6f})",
    )

    # C1 [control]: Perturbed functional w_2^2 - 2 w_1 w_3 is NOT invariant under parallel advance
    c1_ok = len(set(bad_I2_vals)) == len(bad_I2_vals)
    check(
        "C1 [control] Perturbed combination w_2^2 - 2 w_1 w_3 is not invariant across delta in {0, 1/2, 3, -1/3}",
        c1_ok,
        f"distinct values={len(set(bad_I2_vals))}/4: {bad_I2_vals[:2]}...",
    )


def verify_part2_noether2_entropy_gradient():
    def eval_W1_EL_and_trace(g0, h_test, is_realizable=False):
        tau = tau_var()
        gt = [[g0[i][j] + tau * h_test[i][j] for j in range(3)] for i in range(3)]
        git = inv3_4(gt)
        Gmt = christoffel_4(gt, git)
        Rct = ricci_4(Gmt)
        Rst = sum((git[j][k] * Rct[j][k] for j in range(3) for k in range(3)), Jet4())
        Gcovt = [[Rct[i][j] - Rst * gt[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
        Mt = [[-sum((git[a][c] * Gcovt[c][b] for c in range(3)), Jet4()) for b in range(3)] for a in range(3)]
        sdMt = det3_4(Mt).sqrt()
        Mt_inv = inv3_4(Mt)
        trKt = (Mt_inv[0][0] + Mt_inv[1][1] + Mt_inv[2][2]) * sdMt
        sdgt = det3_4(gt).sqrt()
        lhs_var = (trKt * sdgt).tpart(1)

        gi0 = [[git[i][j].tpart(0) for j in range(3)] for i in range(3)]
        Gm0 = [[[Gmt[l][i][j].tpart(0) for j in range(3)] for i in range(3)] for l in range(3)]
        M0 = [[Mt[i][j].tpart(0) for j in range(3)] for i in range(3)]
        sdM0 = sdMt.tpart(0)
        sdg0 = sdgt.tpart(0)
        sdg0_inv = sdg0.inv()
        M0i = inv3_4(M0)
        Kmix = [[M0i[a][b] * sdM0 for b in range(3)] for a in range(3)]
        Kcov = matmul_4(g0, Kmix)
        Kup = matmul_4(Kmix, gi0)
        H = Kmix[0][0] + Kmix[1][1] + Kmix[2][2]
        Kmix2 = matmul_4(Kmix, Kmix)
        sdM0_inv = sdM0.inv()
        Bmix = [[(H * Kmix[a][b] * Fr(1, 2) - Kmix2[a][b]) * sdM0_inv for b in range(3)] for a in range(3)]
        Bcov = matmul_4(g0, Bmix)

        nabB = [
            [
                [
                    Bcov[m][c].d(p)
                    - sum((Gm0[d][p][m] * Bcov[d][c] + Gm0[d][p][c] * Bcov[m][d] for d in range(3)), Jet4())
                    for c in range(3)
                ]
                for m in range(3)
            ]
            for p in range(3)
        ]
        CodB = [[[nabB[p][m][c] - nabB[m][p][c] for c in range(3)] for m in range(3)] for p in range(3)]
        Z = [
            [
                sum((lc_eps(i, p, m) * CodB[p][m][c] for p in range(3) for m in range(3)), Jet4())
                * sdg0_inv
                * Fr(1, 2)
                for c in range(3)
            ]
            for i in range(3)
        ]
        nabZ = [
            [
                [
                    Z[i][c].d(a)
                    + sum((Gm0[i][a][d] * Z[d][c] - Gm0[d][a][c] * Z[i][d] for d in range(3)), Jet4())
                    for c in range(3)
                ]
                for i in range(3)
            ]
            for a in range(3)
        ]
        dc_part = [
            [
                sum(
                    (lc_eps(a, b, c) * nabZ[a][i][c] + lc_eps(a, i, c) * nabZ[a][b][c] for a in range(3) for c in range(3)),
                    Jet4(),
                )
                * sdg0_inv
                * Fr(1, 4)
                for i in range(3)
            ]
            for b in range(3)
        ]
        adm_part = [[(H * gi0[b][i] - Kup[b][i]) * Fr(1, 2) for i in range(3)] for b in range(3)]
        gradW1 = [[adm_part[b][i] + dc_part[b][i] for i in range(3)] for b in range(3)]

        nab_h = [
            [
                [
                    h_test[b][i].d(a)
                    - sum((Gm0[d][a][b] * h_test[d][i] + Gm0[d][a][i] * h_test[b][d] for d in range(3)), Jet4())
                    for i in range(3)
                ]
                for b in range(3)
            ]
            for a in range(3)
        ]
        sdg_W = [
            sum(
                (
                    lc_eps(a, b, c) * lc_eps(p, i, m) * nab_h[a][b][i] * Bcov[c][m]
                    for a in range(3)
                    for b in range(3)
                    for c in range(3)
                    for i in range(3)
                    for m in range(3)
                ),
                Jet4(),
            )
            * sdg0_inv
            * Fr(-1, 2)
            + sum((lc_eps(p, b, c) * h_test[b][i] * Z[i][c] for b in range(3) for c in range(3) for i in range(3)), Jet4())
            * Fr(-1, 2)
            for p in range(3)
        ]
        div_sdg_W = sdg_W[0].d(0) + sdg_W[1].d(1) + sdg_W[2].d(2)
        pairing = sum((h_test[b][i] * gradW1[b][i] for b in range(3) for i in range(3)), Jet4()) * sdg0
        pairing_adm_only = sum((h_test[b][i] * adm_part[b][i] for b in range(3) for i in range(3)), Jet4()) * sdg0
        el_res = (lhs_var - (pairing + div_sdg_W)).at(0)
        el_adm_only_res = (lhs_var - (pairing_adm_only + div_sdg_W)).at(0)

        tr_gradW1 = sum((g0[b][i] * gradW1[b][i] for b in range(3) for i in range(3)), Jet4())
        trB = Bmix[0][0] + Bmix[1][1] + Bmix[2][2]
        v_cov = [sum((gi0[b][m] * nabB[b][m][a] for b in range(3) for m in range(3)), Jet4()) - trB.d(a) for a in range(3)]
        nab_v = [[v_cov[c].d(a) - sum((Gm0[d][a][c] * v_cov[d] for d in range(3)), Jet4()) for c in range(3)] for a in range(3)]
        div_v = sum((gi0[a][c] * nab_v[a][c] for a in range(3) for c in range(3)), Jet4())
        tr_res = (tr_gradW1 - (H + div_v * Fr(1, 2))).at(0)

        out = {
            "el_res": el_res,
            "el_adm_only_res": el_adm_only_res,
            "tr_res": tr_res,
            "diag_gradW1": [gradW1[i][i].at(0) for i in range(3)],
        }
        if is_realizable:
            out["dot_dc_K"] = sum((dc_part[b][i] * Kcov[b][i] for b in range(3) for i in range(3)), Jet4()).at(0)
            out["dot_grad_K"] = sum((gradW1[b][i] * Kcov[b][i] for b in range(3) for i in range(3)), Jet4()).at(0)
            out["half_Rs0"] = Rst.tpart(0).at(0) * Fr(1, 2)
        return out

    fx = build_fixtures()
    r_gen = eval_W1_EL_and_trace(fx["g0"], fx["h_arb"], is_realizable=False)
    check(
        "P3 Noether II 4th-order nabla W_1(g) on generic anisotropic non-realizable metric in U: EL and trace law",
        r_gen["el_res"] == 0 and r_gen["tr_res"] == 0,
        f"el_res={r_gen['el_res']}, tr_res={r_gen['tr_res']}, diag(nabla W_1)={r_gen['diag_gradW1']}",
    )

    z = (y4[0] * y4[0] * 1 + y4[1] * y4[1] * 2 + y4[2] * y4[2] * 4) * Fr(1, 2) + y4[0] * y4[1] * y4[2] * Fr(1, 3)
    dz = [z.d(i) for i in range(3)]
    g_real = [[(Jet4.const(1) if i == j else Jet4()) + dz[i] * dz[j] for j in range(3)] for i in range(3)]
    r_real = eval_W1_EL_and_trace(g_real, fx["h_arb"], is_realizable=True)
    check(
        "P4 Realizable triaxial leaf K(0)=diag(1,2,4)+cubic: EL=0, trace=0, D_B.K=0, (nabla W_1).K=R/2",
        r_real["el_res"] == 0
        and r_real["tr_res"] == 0
        and r_real["dot_dc_K"] == 0
        and r_real["dot_grad_K"] == r_real["half_Rs0"],
        f"D_B.K={r_real['dot_dc_K']}, (nabla W_1).K={r_real['dot_grad_K']}, R/2={r_real['half_Rs0']}",
    )

    # P5: Degree-5 jet Bianchi law div_g(nabla W_1(g)) == 0 on anisotropic non-realizable 5-jet
    y5 = [Jet5({(1, 0, 0): Fr(1)}), Jet5({(0, 1, 0): Fr(1)}), Jet5({(0, 0, 1): Fr(1)})]
    random.seed(2027)
    g5 = [
        [1 - 5 * y5[1] * y5[1] - 2 * y5[2] * y5[2], Jet5(), Jet5()],
        [Jet5(), 1 - 4 * y5[0] * y5[0] - 2 * y5[2] * y5[2], Jet5()],
        [Jet5(), Jet5(), 1 - 2 * y5[0] * y5[0] + 1 * y5[1] * y5[1]],
    ]
    for i in range(3):
        for j in range(i, 3):
            c = {}
            for m in itertools.product(range(D5 + 1), repeat=3):
                if 3 <= sum(m) <= D5:
                    v = random.randint(-2, 2)
                    if v != 0:
                        c[m] = Fr(v, random.randint(1, 3))
            g5[i][j] = g5[i][j] + Jet5(c)
            g5[j][i] = g5[i][j]

    gi5 = inv3_5(g5)
    dg5 = [[[g5[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm5 = [
        [
            [
                sum((gi5[l][m] * (dg5[m][i][j] + dg5[m][j][i] - dg5[i][j][m]) for m in range(3)), Jet5()) * Fr(1, 2)
                for j in range(3)
            ]
            for i in range(3)
        ]
        for l in range(3)
    ]
    Rc5 = [
        [
            sum(
                (
                    Gm5[i][j][k].d(i)
                    - Gm5[i][j][i].d(k)
                    + sum((Gm5[i][i][l] * Gm5[l][j][k] - Gm5[i][k][l] * Gm5[l][j][i] for l in range(3)), Jet5())
                    for i in range(3)
                ),
                Jet5(),
            )
            for k in range(3)
        ]
        for j in range(3)
    ]
    Rs5 = sum((gi5[j][k] * Rc5[j][k] for j in range(3) for k in range(3)), Jet5())
    Gcov5 = [[Rc5[i][j] - Rs5 * g5[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M5 = [[-sum((gi5[a][c] * Gcov5[c][b] for c in range(3)), Jet5()) for b in range(3)] for a in range(3)]
    sdM5 = det3_5(M5).sqrt()
    sdg5 = det3_5(g5).sqrt()
    sdg5_inv = sdg5.inv()
    M5i = inv3_5(M5)
    Kmix5 = [[M5i[a][b] * sdM5 for b in range(3)] for a in range(3)]
    Kup5 = matmul_5(Kmix5, gi5)
    H5 = Kmix5[0][0] + Kmix5[1][1] + Kmix5[2][2]
    Kmix5_2 = matmul_5(Kmix5, Kmix5)
    sdM5_inv = sdM5.inv()
    Bmix5 = [[(H5 * Kmix5[a][b] * Fr(1, 2) - Kmix5_2[a][b]) * sdM5_inv for b in range(3)] for a in range(3)]
    Bcov5 = matmul_5(g5, Bmix5)
    nabB5 = [
        [
            [
                Bcov5[m][c].d(p)
                - sum((Gm5[d][p][m] * Bcov5[d][c] + Gm5[d][p][c] * Bcov5[m][d] for d in range(3)), Jet5())
                for c in range(3)
            ]
            for m in range(3)
        ]
        for p in range(3)
    ]
    CodB5 = [[[nabB5[p][m][c] - nabB5[m][p][c] for c in range(3)] for m in range(3)] for p in range(3)]
    Z5 = [
        [
            sum((lc_eps(i, p, m) * CodB5[p][m][c] for p in range(3) for m in range(3)), Jet5()) * sdg5_inv * Fr(1, 2)
            for c in range(3)
        ]
        for i in range(3)
    ]
    nabZ5 = [
        [
            [
                Z5[i][c].d(a)
                + sum((Gm5[i][a][d] * Z5[d][c] - Gm5[d][a][c] * Z5[i][d] for d in range(3)), Jet5())
                for c in range(3)
            ]
            for i in range(3)
        ]
        for a in range(3)
    ]
    adm5 = [[(H5 * gi5[b][i] - Kup5[b][i]) * Fr(1, 2) for i in range(3)] for b in range(3)]
    gradW1_5 = [
        [
            adm5[b][i]
            + sum(
                (lc_eps(a, b, c) * nabZ5[a][i][c] + lc_eps(a, i, c) * nabZ5[a][b][c] for a in range(3) for c in range(3)),
                Jet5(),
            )
            * sdg5_inv
            * Fr(1, 4)
            for i in range(3)
        ]
        for b in range(3)
    ]

    def cov_div5(T):
        return [
            sum(
                (
                    T[b][i].d(b)
                    + sum((Gm5[b][b][d] * T[d][i] + Gm5[i][b][d] * T[b][d] for d in range(3)), Jet5())
                    for b in range(3)
                ),
                Jet5(),
            ).at0()
            for i in range(3)
        ]

    div_gradW1 = cov_div5(gradW1_5)
    div_adm5 = cov_div5(adm5)
    max_gW1 = max(abs(gradW1_5[b][i].at0()) for b in range(3) for i in range(3))
    check(
        "P5 Degree-5 jet Noether II Bianchi law div_g(nabla W_1(g)) == [0, 0, 0] on anisotropic 5-jet",
        max_gW1 > 0 and div_gradW1 == [Fr(0), Fr(0), Fr(0)],
        f"div={div_gradW1}, max|nabla W_1(0)|={max_gW1}",
    )

    # C2 [control]: Omitting 4th-order double-curl term D_B breaks EL (Jet4) and Bianchi law (Jet5)
    check(
        "C2 [control] Omitting 4th-order double-curl term D_B breaks off-shell EL and degree-5 Bianchi law",
        r_gen["el_adm_only_res"] != 0 and any(x != 0 for x in div_adm5),
        f"EL_adm_only_res={r_gen['el_adm_only_res']}, div_g(adm_part)={div_adm5}",
    )


def verify_part3_tt_hessians_and_milnor_smarr():
    def t_add(a, b, s=Fr(1)):
        return (poly_add(a[0], b[0], s), poly_add(a[1], b[1], s), poly_add(a[2], b[2], s))

    def t_mul(a, b):
        return (
            poly_mul(a[0], b[0]),
            poly_add(poly_mul(a[0], b[1]), poly_mul(a[1], b[0])),
            poly_add(poly_mul(a[0], b[2]), poly_add(poly_mul(a[1], b[1]), poly_mul(a[2], b[0]))),
        )

    def t_scale(a, c):
        return (
            {k: v * c for k, v in a[0].items()},
            {k: v * c for k, v in a[1].items()},
            {k: v * c for k, v in a[2].items()},
        )

    def t_e(idx, a):
        return (e_op(idx, a[0]), e_op(idx, a[1]), e_op(idx, a[2]))

    def t_inv_1(a):
        return ({(0, 0, 0, 0): Fr(1)}, {k: -v for k, v in a[1].items()}, poly_add(poly_mul(a[1], a[1]), a[2], Fr(-1)))

    def t_sqrt_1(a):
        return (
            {(0, 0, 0, 0): Fr(1)},
            {k: v * Fr(1, 2) for k, v in a[1].items()},
            poly_add({k: v * Fr(1, 2) for k, v in a[2].items()}, poly_mul(a[1], a[1]), Fr(-1, 8)),
        )

    Re_k, Im_k = {(0, 0, 0, 0): Fr(1)}, {}
    p6_ok = True
    c3_af_breaks = True
    mode_details = []
    for k_deg in range(3):
        n = k_deg + 3
        h_mat = [
            [Re_k, Im_k, {}],
            [Im_k, {k: -v for k, v in Re_k.items()}, {}],
            [{}, {}, {}],
        ]
        for b in range(3):
            div_b = poly_add(e_op(0, h_mat[0][b]), poly_add(e_op(1, h_mat[1][b]), e_op(2, h_mat[2][b])))
            if div_b != {}:
                p6_ok = False
        norm_h2 = Fr(0)
        for i in range(3):
            for j in range(3):
                norm_h2 += sphere_avg(poly_mul(h_mat[i][j], h_mat[i][j]))

        g = [[({(0, 0, 0, 0): Fr(1)} if i == j else {}, h_mat[i][j], {}) for j in range(3)] for i in range(3)]
        h2 = [[{} for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                for m in range(3):
                    h2[i][j] = poly_add(h2[i][j], poly_mul(h_mat[i][m], h_mat[m][j]))
        gi = [
            [({(0, 0, 0, 0): Fr(1)} if i == j else {}, {k: -v for k, v in h_mat[i][j].items()}, h2[i][j]) for j in range(3)]
            for i in range(3)
        ]
        trh2 = poly_add(h2[0][0], poly_add(h2[1][1], h2[2][2]))
        detg = ({(0, 0, 0, 0): Fr(1)}, {}, {k: v * Fr(-1, 2) for k, v in trh2.items()})
        sdg = t_sqrt_1(detg)

        Gam_low = [[[None] * 3 for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    val = t_add(t_e(i, g[j][k]), t_add(t_e(j, g[i][k]), t_e(k, g[i][j]), Fr(-1)))
                    for m in range(3):
                        c_ijm = 2 * lc_eps(i, j, m)
                        c_ikm = 2 * lc_eps(i, k, m)
                        c_jkm = 2 * lc_eps(j, k, m)
                        if c_ijm:
                            val = t_add(val, g[m][k], c_ijm)
                        if c_ikm:
                            val = t_add(val, g[m][j], -c_ikm)
                        if c_jkm:
                            val = t_add(val, g[m][i], -c_jkm)
                    Gam_low[i][j][k] = t_scale(val, Fr(1, 2))
        Gm = [[[({}, {}, {}) for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for l in range(3):
            for i in range(3):
                for j in range(3):
                    acc = ({}, {}, {})
                    for k in range(3):
                        acc = t_add(acc, t_mul(gi[l][k], Gam_low[i][j][k]))
                    Gm[l][i][j] = acc

        Rc = [[({}, {}, {}) for _ in range(3)] for _ in range(3)]
        for k in range(3):
            for j in range(3):
                acc = ({}, {}, {})
                for i in range(3):
                    acc = t_add(acc, t_add(t_e(i, Gm[i][j][k]), t_e(j, Gm[i][i][k]), Fr(-1)))
                    for m in range(3):
                        acc = t_add(acc, t_mul(Gm[i][i][m], Gm[m][j][k]))
                        acc = t_add(acc, t_mul(Gm[i][j][m], Gm[m][i][k]), Fr(-1))
                        c_ijm = 2 * lc_eps(i, j, m)
                        if c_ijm:
                            acc = t_add(acc, Gm[i][m][k], -c_ijm)
                Rc[k][j] = acc

        Rmix = [[({}, {}, {}) for _ in range(3)] for _ in range(3)]
        for a in range(3):
            for b in range(3):
                acc = ({}, {}, {})
                for c in range(3):
                    acc = t_add(acc, t_mul(gi[a][c], Rc[c][b]))
                Rmix[a][b] = acc
        Rs = t_add(Rmix[0][0], t_add(Rmix[1][1], Rmix[2][2]))
        M = [
            [t_add(t_scale(Rs, Fr(1, 2)) if a == b else ({}, {}, {}), Rmix[a][b], Fr(-1)) for b in range(3)]
            for a in range(3)
        ]

        for a in range(3):
            for b in range(3):
                want = {kk: vv * Fr(-(n * n - 1), 2) for kk, vv in h_mat[a][b].items() if vv != 0}
                if M[a][b][1] != want:
                    p6_ok = False

        M_tr = t_add(M[0][0], t_add(M[1][1], M[2][2]))
        M2_tr = ({}, {}, {})
        for a in range(3):
            for b in range(3):
                M2_tr = t_add(M2_tr, t_mul(M[a][b], M[b][a]))
        s2_M = t_scale(t_add(t_mul(M_tr, M_tr), M2_tr, Fr(-1)), Fr(1, 2))
        det_M = t_add(
            t_add(
                t_mul(M[0][0], t_add(t_mul(M[1][1], M[2][2]), t_mul(M[1][2], M[2][1]), Fr(-1))),
                t_mul(M[0][1], t_add(t_mul(M[1][0], M[2][2]), t_mul(M[1][2], M[2][0]), Fr(-1))),
                Fr(-1),
            ),
            t_mul(M[0][2], t_add(t_mul(M[1][0], M[2][1]), t_mul(M[1][1], M[2][0]), Fr(-1))),
        )
        sdM = t_sqrt_1(det_M)
        sdM_inv = t_inv_1(sdM)
        tr_K = t_mul(s2_M, sdM_inv)

        lam0 = 2 * sphere_avg(sdg[2]) / norm_h2
        lam1 = 2 * sphere_avg(t_mul(tr_K, sdg)[2]) / norm_h2
        lam2 = 2 * sphere_avg(t_mul(M_tr, sdg)[2]) / norm_h2
        lam3 = 2 * sphere_avg(t_mul(sdM, sdg)[2]) / norm_h2

        if (
            lam0 != Fr(-1, 2)
            or lam1 != Fr(n**4 - 3 * n**2 - 6, 8)
            or lam2 != Fr(-(n**2 + 1), 4)
            or lam3 != Fr(-n**2 * (n**2 - 1), 8)
        ):
            p6_ok = False

        af1_eig = 6 * lam2 - 3 * lam1 - 9 * lam3
        af2_eig = 6 * lam1 - 9 * lam0 - 3 * lam2
        want_af = Fr(3 * (n**2 - 1) ** 2, 4)
        if af1_eig != want_af or af2_eig != want_af:
            p6_ok = False
        if (6 * lam2 - 2 * lam1 - 9 * lam3) == af2_eig:
            c3_af_breaks = False
        mode_details.append(f"n={n}: AF={af1_eig}")

        Re_next = poly_add(poly_mul(Re_k, X_MON[0]), poly_mul(Im_k, X_MON[3]), Fr(-1))
        Im_next = poly_add(poly_mul(Re_k, X_MON[3]), poly_mul(Im_k, X_MON[0]))
        Re_k, Im_k = Re_next, Im_next

    check(
        "P6 Exact S^3 TT modes n=3,4,5: delta M=-(n^2-1)h/2, 4-rung lam_0..3, AF1_TT == AF2_TT == (3/4)(n^2-1)^2",
        p6_ok,
        ", ".join(mode_details),
    )

    # P7: Compute 4-rung TT zeta-traces directly from polynomials 2(n^2 - 4) * lam_k(n) in u = n^2
    mult_u = [Fr(-8), Fr(2)]  # 2(n^2 - 4) = -8 + 2 u
    lam_polys_u = [
        [Fr(-1, 2)],                           # lam_0(u) = -1/2
        [Fr(-6, 8), Fr(-3, 8), Fr(1, 8)],      # lam_1(u) = (u^2 - 3 u - 6)/8
        [Fr(-1, 4), Fr(-1, 4)],                # lam_2(u) = -(u + 1)/4
        [Fr(0), Fr(1, 8), Fr(-1, 8)],          # lam_3(u) = -u(u - 1)/8
    ]
    tr_z = [zeta_reg_even_poly_n_ge_3(poly_mul_1d(mult_u, lp)) for lp in lam_polys_u]
    af_poly_u = [Fr(3, 4), Fr(-6, 4), Fr(3, 4)]  # (3/4)(u - 1)^2
    tr_z_af_direct = zeta_reg_even_poly_n_ge_3(poly_mul_1d(mult_u, af_poly_u))
    tr_z_af1 = 6 * tr_z[2] - 3 * tr_z[1] - 9 * tr_z[3]
    tr_z_af2 = 6 * tr_z[1] - 9 * tr_z[0] - 3 * tr_z[2]
    check(
        "P7 4-rung TT zeta-regularized traces from polynomials 2(n^2-4) lam_k(n): [-5,-9,-4,0] and Tr_zeta(AF)=+3",
        tr_z == [Fr(-5), Fr(-9), Fr(-4), Fr(0)] and tr_z_af1 == Fr(3) and tr_z_af2 == Fr(3) and tr_z_af_direct == Fr(3),
        f"Tr_zeta(lam_0..3)={tr_z}, Tr_zeta(AF1)={tr_z_af1}, Tr_zeta(AF2)={tr_z_af2}, direct={tr_z_af_direct}",
    )

    # P8: Global nonlinear Milnor Smarr/AF identity computed directly from Koszul connection of g = diag(A,B,C)
    p8_ok = True
    for A, B, C in [(Fr(1), Fr(1), Fr(1)), (Fr(10), Fr(11), Fr(12)), (Fr(11), Fr(12), Fr(13)), (Fr(12), Fr(13), Fr(14))]:
        M_mat = koszul_milnor_M(A, B, C)
        # Verify M is diagonal and matches P_i/(A B C) > 0
        P1 = 2 * A * (B + C) + (B - C) ** 2 - 3 * A**2
        P2 = 2 * B * (C + A) + (C - A) ** 2 - 3 * B**2
        P3 = 2 * C * (A + B) + (A - B) ** 2 - 3 * C**2
        for i in range(3):
            for j in range(3):
                if i != j and M_mat[i][j] != 0:
                    p8_ok = False
        M_eigs = [M_mat[0][0], M_mat[1][1], M_mat[2][2]]
        if M_eigs != [P1 / (A * B * C), P2 / (A * B * C), P3 / (A * B * C)] or any(m <= 0 for m in M_eigs):
            p8_ok = False
        vol2 = A * B * C
        # w_2^2 = (tr M)^2 * vol^2, w_1 * w_3 = (sigma_2(M)/sqrt(det M) * vol) * (sqrt(det M) * vol) = sigma_2(M) * vol^2
        trM = sum(M_eigs)
        s2M = M_eigs[0] * M_eigs[1] + M_eigs[1] * M_eigs[2] + M_eigs[2] * M_eigs[0]
        lhs_mil = (trM * trM - 3 * s2M) * vol2
        M_avg = trM * Fr(1, 3)
        norm_Mtf2 = sum((m - M_avg) ** 2 for m in M_eigs)
        rhs_mil = Fr(3, 2) * vol2 * norm_Mtf2
        if lhs_mil != rhs_mil:
            p8_ok = False
        if (A == B == C) != (lhs_mil == 0):
            p8_ok = False
    check(
        "P8 Global Milnor Smarr/AF identity from Koszul connection: w_2^2-3w_1w_3 == (3/2) Vol^2 ||M^{tf}||_F^2 >= 0",
        p8_ok,
        "verified across 4 Milnor points (round S^3 gives 0, anisotropic points > 0)",
    )

    # C3 [control]: Outside U_Milnor (1, 1, 5) has negative M eigenvalue; perturbed AF coeff breaks AF1==AF2
    M_out = koszul_milnor_M(Fr(1), Fr(1), Fr(5))
    eigs_out = [M_out[0][0], M_out[1][1], M_out[2][2]]
    check(
        "C3 [control] Outside U_Milnor (1,1,5) has negative M eigenvalue; perturbed AF1 coeff breaks AF1==AF2",
        min(eigs_out) < 0 and c3_af_breaks,
        f"M_eigs(1,1,5)={eigs_out}, perturbed AF1!=AF2 at n=3,4,5: {c3_af_breaks}",
    )


def verify_part4_wald_komar_star_and_horizon():
    R_s = 10.0
    M = 2.0
    C_comp = 2.0 * M / R_s
    cos_R = math.sqrt(1.0 - C_comp)
    max_rel_err = 0.0
    max_tolman_err = 0.0
    max_unif_m_err = 0.0
    surf_ok = True
    unif_noF_err = 0.0
    for frac in [0.1, 0.3, 0.4, 0.5, 0.75, 0.95, 1.0]:
        r = frac * R_s
        m_r = M * (frac**3)
        cos_a = math.sqrt(1.0 - C_comp * frac * frac)
        N_r = 1.5 * cos_R - 0.5 * cos_a
        dcos_dr = -(2.0 * M * r / (R_s**3)) / cos_a
        dN_dr = -0.5 * dcos_dr
        Q_komar = (r * r) * dN_dr * cos_a
        F_r = N_r / cos_a
        four_pi_r3_p = 3.0 * m_r * (cos_a - cos_R) / (3.0 * cos_R - cos_a)
        rhs = F_r * (m_r + four_pi_r3_p)
        max_rel_err = max(max_rel_err, abs(Q_komar - rhs) / rhs)
        max_unif_m_err = max(max_unif_m_err, abs(Q_komar - m_r) / m_r)
        dQ_dr = 3.0 * M * r * r / (R_s**3)
        tolman_rhs = F_r * ((3.0 * m_r / r) + 3.0 * (four_pi_r3_p / r))
        max_tolman_err = max(max_tolman_err, abs(dQ_dr - tolman_rhs) / tolman_rhs)
        if frac == 0.4:
            unif_noF_err = abs(Q_komar - (m_r + four_pi_r3_p)) / abs(Q_komar)
        if frac == 1.0:
            surf_ok = abs(Q_komar - M) < 1e-14 and abs(F_r - 1.0) < 1e-14

    max_nu_err = 0.0
    max_nu_tol_err = 0.0
    min_nu_qm_diff = float("inf")
    nu_noF_err = 0.0
    for frac in [0.2, 0.4, 0.6, 0.8, 1.0]:
        r = frac * R_s
        x = frac
        m_r = M * (x**3) * (5.0 - 2.0 * x * x) / 3.0
        dm_dr = (M / R_s) * (5.0 * x * x - (10.0 / 3.0) * (x**4))
        d2m_dr2 = (M / (R_s**2)) * (10.0 * x - (40.0 / 3.0) * (x**3))
        cos2 = 1.0 - 2.0 * m_r / r
        cos_a = math.sqrt(cos2)
        dcos2_dr = -2.0 * (dm_dr * r - m_r) / (r * r)
        d2cos2_dr2 = -2.0 * (d2m_dr2 * r * r - 2.0 * dm_dr * r + 2.0 * m_r) / (r**3)
        F_r = math.exp(-0.25 * (1.0 - x * x) ** 2)
        dlnF_dr = (1.0 - x * x) * x / R_s
        d2lnF_dr2 = (1.0 - 3.0 * x * x) / (R_s**2)
        N_r = cos_a * F_r
        dlnN_dr = 0.5 * dcos2_dr / cos2 + dlnF_dr
        d2lnN_dr2 = 0.5 * (d2cos2_dr2 * cos2 - dcos2_dr**2) / (cos2**2) + d2lnF_dr2
        dN_dr = N_r * dlnN_dr
        four_pi_rho = dm_dr / (r * r)
        four_pi_pr = (cos2 / r) * dlnN_dr - m_r / (r**3)
        d2N_over_N = d2lnN_dr2 + dlnN_dr**2
        four_pi_pt = 0.5 * (cos2 * (d2N_over_N + dlnN_dr / r) + 0.5 * dcos2_dr * (dlnN_dr + 1.0 / r))
        Q_komar = (r * r) * dN_dr * cos_a
        if frac < 1.0:
            min_nu_qm_diff = min(min_nu_qm_diff, abs(Q_komar - m_r))
        rhs = F_r * (m_r + (r**3) * four_pi_pr)
        max_nu_err = max(max_nu_err, abs(Q_komar - rhs) / abs(rhs))
        if frac == 0.4:
            nu_noF_err = abs(Q_komar - (m_r + (r**3) * four_pi_pr)) / abs(Q_komar)
        dQ_dr = r * r * cos_a * N_r * (d2N_over_N + 2.0 * dlnN_dr / r + 0.5 * dlnN_dr * dcos2_dr / cos2)
        tol_rhs = r * r * F_r * (four_pi_rho + four_pi_pr + 2.0 * four_pi_pt)
        max_nu_tol_err = max(max_nu_tol_err, abs(dQ_dr - tol_rhs) / abs(tol_rhs))

    p9_ok = (
        max_rel_err < 1e-15
        and max_tolman_err < 1e-15
        and max_unif_m_err < 1e-15
        and surf_ok
        and min_nu_qm_diff > 1e-3
        and max_nu_err < 1e-14
        and max_nu_tol_err < 1e-14
    )
    check(
        "P9 Relativistic uniform and non-uniform anisotropic stars: Q_Komar=F(m+4pi r^3 p_r) and Tolman dQ/dr",
        p9_ok,
        f"unif_err={max_rel_err:.2e}, unif_m_err={max_unif_m_err:.2e}, nu_err={max_nu_err:.2e}, nu_tol={max_nu_tol_err:.2e}",
    )

    # P10: E^4 Flamm horizon Wald Noether charge derived from r(Z) = 2 M + Z^2/(8 M)
    M_bh = Fr(5)
    # Flamm profile r(Z) = c0 + c1 Z + c2 Z^2 with c0 = 2 M, c1 = 0, c2 = 1/(8 M)
    r_at_0 = 2 * M_bh
    dr_dZ_0 = Fr(0)
    d2r_dZ2_0 = 2 * Fr(1, 8) / M_bh
    # Vertex curvature kappa = r''(0) / (1 + r'(0)^2)^{3/2} (exact rational since r'(0) = 0)
    kappa_flamm = d2r_dZ2_0
    # Cross-check against Schwarzschild surface gravity (1/2) f'(r_+) for f(r) = 1 - 2 M / r => f'(r) = 2 M / r^2
    kappa_sg = Fr(1, 2) * (2 * M_bh / (r_at_0 * r_at_0))
    A_H_div_pi = 4 * r_at_0 * r_at_0
    T_H_times_pi = kappa_flamm / 2
    S_H_div_pi = A_H_div_pi / 4
    Q_wald = kappa_flamm * A_H_div_pi / 8
    check(
        "P10 E^4 Flamm horizon (M=5): vertex curvature kappa == (1/2)f'(2M) == 1/(4M) and Q_Wald == T_H S_H == M/2",
        kappa_flamm == kappa_sg == Fr(1, 4) / M_bh and Q_wald == T_H_times_pi * S_H_div_pi and 2 * Q_wald == M_bh,
        f"kappa={kappa_flamm}, A_H/pi={A_H_div_pi}, Q_Wald={Q_wald}, M/2={M_bh / 2}",
    )

    # C4 [control]: Omitting focusing factor F(r) fails Komar identity inside both stars
    check(
        "C4 [control] Omitting focusing factor F(r) breaks Q_Komar identity inside both stars at r=0.4 R_s",
        unif_noF_err > 0.05 and nu_noF_err > 0.05,
        f"unif_rel_err_noF={unif_noF_err:.3f}, nu_rel_err_noF={nu_noF_err:.3f}",
    )


if __name__ == "__main__":
    verify_part1_noether1_and_advance_charges()
    verify_part2_noether2_entropy_gradient()
    verify_part3_tt_hessians_and_milnor_smarr()
    verify_part4_wald_komar_star_and_horizon()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    _sys.exit(1 if FAIL else 0)
