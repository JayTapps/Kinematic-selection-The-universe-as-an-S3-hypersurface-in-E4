#!/usr/bin/env python3
r"""test_3006_ext2_open_prob7_jets_and_l3 — Local 3-jet and 4-jet compatibility of Cod_gamma(S_f) = 0 on S^3.

Serves:
  Derivation §102.3, STATUS_LEDGER row 151 (MB Open Problem 7 — local 3-jet and 4-jet
  compatibility of Cod_gamma(S_f) = 0 at a point with 3 distinct eigenvalues of L_f).

Conventions:
  - Riemannian signature (+, +, +) on unit round S^3 (sectional curvature +1) in stereographic
    coordinates y = (y0, y1, y2) with gamma_ij = (1 + |y|^2/4)^{-2} delta_ij, so gamma_ij(0) = delta_ij
    and d gamma(0) = 0.
  - Exact rational degree-4 jet arithmetic (fractions.Fraction); zero floating-point tolerances.
  - Operators: L_f = nabla^2 f + f gamma, A = gamma^{-1} L_f, s_2(A) = (1/2)[(tr A)^2 - tr(A^2)],
    S_f = -gamma adj(A) + (1/2) s_2(A) gamma, and Cod_gamma(S_f)_{aj,k} = nabla_a S_{jk} - nabla_j S_{ak}
    for 0 <= a < j <= 2 and k in {0, 1, 2} (9 components).
  - Base 2-jet: f2 = (1/2)(y0^2 + 2 y1^2 + 4 y2^2), so L_{f2}(0) = diag(1, 2, 4).

Pre-registered claims:
  P1 [exact]  At f2 = (1/2)(y0^2 + 2 y1^2 + 4 y2^2), Cod_gamma(S_{f2})(0) = 0 (reflection-parity
              sanity check), and the 9 x 10 rational linear map M3: T -> Cod_gamma(S_{f2 + T})(0)
              on homogeneous cubics MON3 has rank 4 and kernel dimension 6, with all 6 kernel
              basis elements verified to satisfy Cod_gamma(S_{f2 + T})(0) = 0.
  P2 [exact]  On homogeneous quartics MON4, the 27 x 15 linear map
              M4: Q -> d1(Cod_gamma(S_{f2 + Q}))(0) - d1(Cod_gamma(S_{f2}))(0)
              has rank 9, right-kernel dimension 6, and left-kernel (cokernel) dimension 18,
              with w^T M4 = 0 verified for all 18 cokernel basis vectors w.
  P3 [exact]  At T = 0, all 18 cokernel pairings w_i . d1(Cod_gamma(S_{f2}))(0) vanish (0 / 18 nonzero).
  P4 [exact]  For every basis element T_a (a = 0..5) of ker(M3), d1(Cod_gamma(S_{f2 + T_a}))(0)
              equals d1(Cod_gamma(S_{f2 - T_a}))(0) (even-parity sanity check), and all 18 exact
              quadratic compatibility forms Q_i(t) = c_i + t^T B_i t on ker(M3) vanish identically
              (c_i = 0 and B_i = 0 for all i = 0..17; 0 / 18 nontrivial equations).
  C1 [control] Off-kernel cubic f3_bad = y0 y1 y2 + y0^2 y1 + y0^3 (not in ker(M3)) breaks
              Cod_gamma(S_{f2 + f3_bad})(0) = 0 and produces nonzero 4-jet cokernel pairings
              w_i . d1(Cod_gamma(S_{f2 + f3_bad}))(0) != 0.
  C2 [control] Perturbing the trace weight in S_f from 1/2 to 1 (S_bad = -gamma adj(A) + s_2(A) gamma)
              breaks the 3-jet and 4-jet rank/kernel structure at f2 (rank(M3_bad) != 4,
              rank(M4_bad) != 9, ker4_bad dim != 6).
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

    def coeff(s, m):
        return s.c.get(m, Fr(0))


def adj3(A):
    cof = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            cof[i][j] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (i + j) % 2 == 0 else -1)
    return [[cof[j][i] for j in range(3)] for i in range(3)]


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet()) for j in range(3)] for i in range(3)]


def rref_and_nullspace(M):
    """Exact RREF over Q. Returns (rank, pivots, nullspace_basis, left_nullspace_basis)."""
    m = len(M)
    n = len(M[0]) if m > 0 else 0
    A = [list(M[r]) + [Fr(1 if r == i else 0) for i in range(m)] for r in range(m)]
    pivots = []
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
        for c2 in range(n + m):
            A[row][c2] /= pv
        for r in range(m):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                for c2 in range(n + m):
                    A[r][c2] -= f * A[row][c2]
        pivots.append(col)
        row += 1
    rank = len(pivots)
    free_cols = [c for c in range(n) if c not in pivots]
    null_basis = []
    for fc in free_cols:
        v = [Fr(0)] * n
        v[fc] = Fr(1)
        for r_idx, pc in enumerate(pivots):
            v[pc] = -A[r_idx][fc]
        null_basis.append(v)
    left_null = [A[r][n:] for r in range(rank, m)]
    return rank, pivots, null_basis, left_null


def build_s3_stereographic():
    y = [Jet({(1, 0, 0): Fr(1)}), Jet({(0, 1, 0): Fr(1)}), Jet({(0, 0, 1): Fr(1)})]
    s = 1 + (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]) * Fr(1, 4)
    si = s.inv()
    gam_c = si * si
    gam = [[gam_c if i == j else Jet() for j in range(3)] for i in range(3)]
    gami_c = s * s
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
    return y, gam, gami, Gm


def eval_cod_S_jet(f_jet, gam, gami, Gm, trace_weight=Fr(1, 2)):
    df = [f_jet.d(i) for i in range(3)]
    L = [
        [
            f_jet.d(i).d(j) - sum((Gm[k][i][j] * df[k] for k in range(3)), Jet()) + f_jet * gam[i][j]
            for j in range(3)
        ]
        for i in range(3)
    ]
    A = matmul(gami, L)
    trA = A[0][0] + A[1][1] + A[2][2]
    A2 = matmul(A, A)
    s2 = (trA * trA - (A2[0][0] + A2[1][1] + A2[2][2])) * Fr(1, 2)
    adjL = matmul(gam, adj3(A))
    S = [[-adjL[i][j] + s2 * gam[i][j] * trace_weight for j in range(3)] for i in range(3)]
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
    y, gam, gami, Gm = build_s3_stereographic()
    lam = [Fr(1), Fr(2), Fr(4)]
    f2 = y[0] * y[0] * (lam[0] / 2) + y[1] * y[1] * (lam[1] / 2) + y[2] * y[2] * (lam[2] / 2)

    MON1 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    MON3 = [m for m in itertools.product(range(4), repeat=3) if sum(m) == 3]
    MON4 = [m for m in itertools.product(range(5), repeat=3) if sum(m) == 4]

    # P1: 3-jet linear map M3 (9 x 10) at L_f(0) = diag(1, 2, 4)
    c_base = eval_cod_S_jet(f2, gam, gami, Gm)
    base_zero = all(e.coeff((0, 0, 0)) == 0 for e in c_base)

    M3_cols = []
    for m3 in MON3:
        cm = eval_cod_S_jet(f2 + Jet({m3: Fr(1)}), gam, gami, Gm)
        M3_cols.append([e.coeff((0, 0, 0)) for e in cm])
    M3 = [[M3_cols[c][r] for c in range(len(MON3))] for r in range(9)]
    rk3, piv3, null3, _ = rref_and_nullspace(M3)

    k3 = len(null3)
    ker3_jets = [
        sum((Jet({MON3[j]: null3[a][j]}) for j in range(len(MON3)) if null3[a][j] != 0), Jet())
        for a in range(k3)
    ]
    ker3_verified = all(
        all(e.coeff((0, 0, 0)) == 0 for e in eval_cod_S_jet(f2 + kj, gam, gami, Gm))
        for kj in ker3_jets
    )
    check(
        "P1: 3-jet map M3 at L(0)=diag(1,2,4) has rank 4, ker dim 6, and verified kernel",
        len(MON3) == 10 and base_zero and rk3 == 4 and k3 == 6 and ker3_verified,
        f"base_Cod0_zero={base_zero}, rank={rk3}, dim_ker3={k3}, ker3_verified={ker3_verified}",
    )

    # P2: 4-jet linear map M4 (27 x 15) and its 18-dim cokernel
    d1_f2 = [e.coeff(m1) for e in c_base for m1 in MON1]
    M4_cols = []
    for m4 in MON4:
        cm = eval_cod_S_jet(f2 + Jet({m4: Fr(1)}), gam, gami, Gm)
        d1_m = [e.coeff(m1) for e in cm for m1 in MON1]
        M4_cols.append([d1_m[r] - d1_f2[r] for r in range(27)])
    M4 = [[M4_cols[c][r] for c in range(len(MON4))] for r in range(27)]
    rk4, piv4, null4, left_null4 = rref_and_nullspace(M4)
    coker_ortho_ok = all(
        all(sum(w[r] * M4[r][c] for r in range(27)) == 0 for c in range(len(MON4)))
        for w in left_null4
    )
    check(
        "P2: 4-jet map M4 (27x15) has rank 9, ker dim 6, coker dim 18 with w^T M4 = 0",
        len(MON4) == 15 and rk4 == 9 and len(null4) == 6 and len(left_null4) == 18 and coker_ortho_ok,
        f"rank={rk4}, dim_ker4={len(null4)}, dim_coker4={len(left_null4)}, coker_ortho={coker_ortho_ok}",
    )

    # P3: Cokernel pairings at T = 0
    coker_at_T0 = [sum(w[r] * d1_f2[r] for r in range(27)) for w in left_null4]
    nz_T0 = sum(1 for v in coker_at_T0 if v != 0)
    check(
        "P3: All 18 cokernel pairings w_i . d1(Cod(S_{f2}))(0) vanish at T = 0",
        nz_T0 == 0,
        f"nonzero={nz_T0}/18",
    )

    # P4: Parity sanity check and exact quadratic compatibility forms Q_i(t) on ker3
    even_ok = True
    for a in range(k3):
        cp = eval_cod_S_jet(f2 + ker3_jets[a], gam, gami, Gm)
        cm = eval_cod_S_jet(f2 - ker3_jets[a], gam, gami, Gm)
        d1p = [e.coeff(m1) for e in cp for m1 in MON1]
        d1m = [e.coeff(m1) for e in cm for m1 in MON1]
        if d1p != d1m:
            even_ok = False

    d1_diag = []
    for a in range(k3):
        ca = eval_cod_S_jet(f2 + ker3_jets[a], gam, gami, Gm)
        d1a = [e.coeff(m1) for e in ca for m1 in MON1]
        d1_diag.append([d1a[r] - d1_f2[r] for r in range(27)])

    d1_pair = {}
    for a in range(k3):
        for b in range(a + 1, k3):
            cab = eval_cod_S_jet(f2 + ker3_jets[a] + ker3_jets[b], gam, gami, Gm)
            d1ab = [e.coeff(m1) for e in cab for m1 in MON1]
            d1_pair[(a, b)] = [(d1ab[r] - d1_f2[r] - d1_diag[a][r] - d1_diag[b][r]) / 2 for r in range(27)]

    active_eqs = 0
    for w in left_null4:
        c0 = sum(w[r] * d1_f2[r] for r in range(27))
        B = [[Fr(0)] * k3 for _ in range(k3)]
        for a in range(k3):
            B[a][a] = sum(w[r] * d1_diag[a][r] for r in range(27))
            for b in range(a + 1, k3):
                B[a][b] = B[b][a] = sum(w[r] * d1_pair[(a, b)][r] for r in range(27))
        if c0 != 0 or any(B[a][b] != 0 for a in range(k3) for b in range(k3)):
            active_eqs += 1

    check(
        "P4: d1(Cod(S_{f2+T})) is even in T and all 18 quadratic forms Q_i(t) on ker3 vanish",
        even_ok and active_eqs == 0,
        f"even_parity={even_ok}, nontrivial_eqs={active_eqs}/18",
    )

    # C1 [control]: Off-kernel cubic f3_bad = y0 y1 y2 + y0^2 y1 + y0^3
    f3_bad = Jet({(1, 1, 1): Fr(1), (2, 1, 0): Fr(1), (3, 0, 0): Fr(1)})
    c_bad = eval_cod_S_jet(f2 + f3_bad, gam, gami, Gm)
    nz0_bad = sum(1 for e in c_bad if e.coeff((0, 0, 0)) != 0)
    d1_bad = [e.coeff(m1) for e in c_bad for m1 in MON1]
    nz_coker_bad = sum(1 for w in left_null4 if sum(w[r] * d1_bad[r] for r in range(27)) != 0)
    check(
        "C1 [control]: Off-kernel cubic breaks Cod(S_f)(0) = 0 and triggers 4-jet cokernel obstructions",
        nz0_bad > 0 and nz_coker_bad > 0,
        f"nonzero_Cod0={nz0_bad}/9, nonzero_coker4={nz_coker_bad}/18",
    )

    # C2 [control]: Perturbed trace weight trace_weight = 1 instead of 1/2 in S_f
    c_w1_base = eval_cod_S_jet(f2, gam, gami, Gm, trace_weight=Fr(1))
    d1_w1_base = [e.coeff(m1) for e in c_w1_base for m1 in MON1]
    M3_w1 = [
        [eval_cod_S_jet(f2 + Jet({m3: Fr(1)}), gam, gami, Gm, trace_weight=Fr(1))[r].coeff((0, 0, 0)) for m3 in MON3]
        for r in range(9)
    ]
    rk3_w1, _, null3_w1, _ = rref_and_nullspace(M3_w1)
    M4_w1_cols = []
    for m4 in MON4:
        cm = eval_cod_S_jet(f2 + Jet({m4: Fr(1)}), gam, gami, Gm, trace_weight=Fr(1))
        d1_m = [e.coeff(m1) for e in cm for m1 in MON1]
        M4_w1_cols.append([d1_m[r] - d1_w1_base[r] for r in range(27)])
    M4_w1 = [[M4_w1_cols[c][r] for c in range(len(MON4))] for r in range(27)]
    rk4_w1, _, null4_w1, _ = rref_and_nullspace(M4_w1)
    check(
        "C2 [control]: Wrong trace weight 1 in S_f breaks rank/kernel structure of M3 and M4",
        rk3_w1 != 4 and rk4_w1 != 9 and len(null4_w1) != 6,
        f"rk3_bad={rk3_w1} (dim_ker3={len(null3_w1)}), rk4_bad={rk4_w1} (dim_ker4={len(null4_w1)})",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
