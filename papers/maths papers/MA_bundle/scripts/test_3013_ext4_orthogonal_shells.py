#!/usr/bin/env python3
r"""test_3013_ext4_orthogonal_shells — Exact nonlinear foliation identities and umbilicity for orthogonal round shells.

Serves:
  Derivation §103, STATUS_LEDGER row 152 (MA Open Problem 2 — exact nonlinear foliation
  Einstein identities and umbilicity equivalence on orthogonal-trajectory round 2-sphere shells).

Conventions:
  - Riemannian signature (+, +, +) in coordinates (r, p, q) around (1, 1/2, 1/3).
  - Orthogonal-trajectory round-shell metric g = N(r, p, q)^2 dr^2 + (Phi(r)^2 / E(r, p, q)^2) (dp^2 + dq^2)
    with drifting Mobius factor E = ((p - u1(r))^2 + (q - u2(r))^2 + u3(r)^2) / (2 u3(r)),
    n_hat = ((p - u1)/E, (q - u2)/E, 1 - u3/E), W = (u1'/u3, u2'/u3, u3'/u3),
    H = Phi' + Phi (W . n_hat), and N^2 = H^2 + Psi^2.
  - Exact rational degree-4 jet arithmetic (fractions.Fraction); zero floating-point tolerances.
    Note (1/N) T_{AB}[N] is evaluated purely rationally via
    (1/(2 N^2)) T_{AB}[N^2] - (1/(4 N^4)) ((d_A N^2)(d_B N^2))^{tf}.
  - T_{AB}[f] = (hat_nabla_A hat_nabla_B f)^{tf} is the traceless 2D Hessian on unit round S^2
    with metric hat_gamma_{AB} = E^{-2} delta_{AB}.

Pre-registered claims:
  P1 [exact]  Hamiltonian identity: M^r_r = Psi^2 / (N^2 Phi^2) at (1, 1/2, 1/3) with nonzero
              drift W and finite-amplitude non-swept Psi (l=2 content).
  P2 [exact]  Momentum identity: M_{rA} = N d_A (H / (N Phi)) for A in {1, 2}.
  P3 [exact]  Traceless shell Einstein identity: (M_{AB})^{tf} = (1/N) T_{AB}[N] on both (11)
              and (12) components.
  P4 [exact]  Obata identity: T_{AB}[H] = 0 on the drifting Mobius chart (both (11) and (12)
              vanish), while T_{AB}[Psi] != 0 on the non-swept Psi.
  P5 [exact]  Nonlinear Lagrange cancellation:
              (M_{AB})^{tf} - (M_{mA} M_{mB})^{tf} / M_{mm} = (Psi / N^2) T_{AB}[Psi]
              with exact values 700053995520/7092956717329 (11-comp) and
              2875524820992/7092956717329 (12-comp).
  P6 [exact]  Swept-sphere family Psi_swept = alpha(r) + Phi(r) (b(r) . n_hat) satisfies
              T_{AB}[Psi_swept] = 0 and polynomial realizability tensor R_poly = 0 (0 / 9 nonzero).
  C1 [control] Non-swept orthogonal metric (T_{AB}[Psi] != 0) fails realizability:
              R_poly != 0 (9 / 9 nonzero components).
  C2 [control] Dropping drift W (H_bad = Phi') and perturbing Psi_bad = Psi + 1 in the RHS
              identities against the same metric g breaks P1, P2, and P5 (exact nonzero residuals).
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

    def sqrt(s):
        a = s.c0()
        r = Fr(math.isqrt(a.numerator), math.isqrt(a.denominator))
        if r * r != a:
            raise ValueError(f"Not a rational square: {a}")
        u = (s - a) * (1 / a)
        out, p, coef = Jet.const(1), Jet.const(1), Fr(1)
        for k in range(1, D + 1):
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


def metric_einstein(g):
    gi = inv3(g)
    dg = [[[g[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm = [
        [
            [
                sum((gi[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet()) * Fr(1, 2)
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
    Rs = sum((gi[j][k] * Rc[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov = [[Rc[i][j] - Rs * g[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M_cov = [[-Gcov[i][j] for j in range(3)] for i in range(3)]
    M_mix = [[-sum((gi[a][c] * Gcov[c][b] for c in range(3)), Jet()) for b in range(3)] for a in range(3)]
    return Gm, M_cov, M_mix


def compute_R_poly(M_end, Gm_conn):
    P = adj3(M_end)
    dM = det3(M_end)
    nabM = [
        [
            [
                M_end[c][b].d(a_i)
                + sum((Gm_conn[c][a_i][e] * M_end[e][b] - Gm_conn[e][a_i][b] * M_end[c][e] for e in range(3)), Jet())
                for b in range(3)
            ]
            for c in range(3)
        ]
        for a_i in range(3)
    ]
    nabM_P = [matmul(nabM[a_i], P) for a_i in range(3)]
    return {
        (a_i, b, d_i): (
            (dM.d(a_i) * (1 if b == d_i else 0) - dM.d(b) * (1 if a_i == d_i else 0)) * Fr(1, 2)
            - nabM_P[a_i][d_i][b]
            + nabM_P[b][d_i][a_i]
        ).at0()
        for a_i in range(3)
        for b in range(a_i + 1, 3)
        for d_i in range(3)
    }


if __name__ == "__main__":
    r = Jet({(0, 0, 0): Fr(1), (1, 0, 0): Fr(1)})
    p = Jet({(0, 0, 0): Fr(1, 2), (0, 1, 0): Fr(1)})
    q = Jet({(0, 0, 0): Fr(1, 3), (0, 0, 1): Fr(1)})

    u1 = (r - 1) * Fr(1, 3) + (r - 1) * (r - 1) * Fr(1, 5)
    u2 = (r - 1) * Fr(-1, 4)
    u3 = 1 + (r - 1) * Fr(1, 2)
    Phi = 2 + (r - 1) * Fr(3, 2) - (r - 1) * (r - 1) * Fr(1, 4)

    E = ((p - u1) * (p - u1) + (q - u2) * (q - u2) + u3 * u3) * (u3 * 2).inv()
    Ei = E.inv()
    n1 = (p - u1) * Ei
    n2 = (q - u2) * Ei
    n3 = 1 - u3 * Ei
    W = [u1.d(0) * u3.inv(), u2.d(0) * u3.inv(), u3.d(0) * u3.inv()]
    H = Phi.d(0) + Phi * (W[0] * n1 + W[1] * n2 + W[2] * n3)

    Psi = 3 + n1 * Fr(1, 2) + (n1 * n2) * Fr(2, 3) + (n3 * n3 - Fr(1, 3)) * Fr(1, 2) + (r - 1) * (n1 * n1 - n2 * n2) * Fr(1, 3)
    N2 = H * H + Psi * Psi
    q_conf = Phi * Phi * Ei * Ei
    g = [[N2, Jet(), Jet()], [Jet(), q_conf, Jet()], [Jet(), Jet(), q_conf]]
    Gm, M_cov, M_mix = metric_einstein(g)

    def T_tf_S2(f):
        e1 = E.d(1) * Ei
        e2 = E.d(2) * Ei
        f1, f2 = f.d(1), f.d(2)
        t11 = (f1.d(1) - f2.d(2)) * Fr(1, 2) + e1 * f1 - e2 * f2
        t12 = f1.d(2) + e2 * f1 + e1 * f2
        return t11, t12

    # P1: Hamiltonian identity M^r_r = Psi^2 / (N^2 Phi^2)
    diff_a = (M_mix[0][0] - (Psi * Psi * N2.inv() * (Phi * Phi).inv())).at0()
    check(
        "P1: Nonlinear Hamiltonian identity M^r_r = Psi^2 / (N^2 Phi^2)",
        diff_a == Fr(0),
        f"diff={diff_a}, M^r_r={M_mix[0][0].at0()}",
    )

    # P2: Momentum identity M_{rA} = N d_A(H / (N Phi))
    diff_b = [
        (M_cov[0][A_idx] - (H.d(A_idx) - H * N2.d(A_idx) * (N2 * 2).inv()) * Phi.inv()).at0()
        for A_idx in (1, 2)
    ]
    check(
        "P2: Nonlinear momentum identity M_{rA} = N d_A(H / (N Phi)) for A=1,2",
        all(d == Fr(0) for d in diff_b),
        f"diffs={diff_b}",
    )

    # P3: Traceless shell Einstein identity (M_{AB})^{tf} = (1/N) T_{AB}[N]
    M_tf_11 = (M_cov[1][1] - M_cov[2][2]) * Fr(1, 2)
    M_tf_12 = M_cov[1][2]
    TN2_11, TN2_12 = T_tf_S2(N2)
    N2_1, N2_2 = N2.d(1), N2.d(2)
    invN2 = N2.inv()
    invN4 = invN2 * invN2
    invN_TN_11 = TN2_11 * invN2 * Fr(1, 2) - (N2_1 * N2_1 - N2_2 * N2_2) * Fr(1, 8) * invN4
    invN_TN_12 = TN2_12 * invN2 * Fr(1, 2) - (N2_1 * N2_2) * Fr(1, 4) * invN4
    diff_c11 = (M_tf_11 - invN_TN_11).at0()
    diff_c12 = (M_tf_12 - invN_TN_12).at0()
    check(
        "P3: Traceless shell Einstein identity (M_{AB})^tf = (1/N) T_{AB}[N] on (11) and (12)",
        diff_c11 == Fr(0) and diff_c12 == Fr(0),
        f"diff11={diff_c11}, diff12={diff_c12}",
    )

    # P4: Obata identity T_{AB}[H] = 0 while T_{AB}[Psi] != 0
    TH11, TH12 = T_tf_S2(H)
    TPsi11, TPsi12 = T_tf_S2(Psi)
    check(
        "P4: Obata identity T_{AB}[H] = 0 on drifting Mobius chart while T_{AB}[Psi] != 0",
        TH11.at0() == Fr(0) and TH12.at0() == Fr(0) and (TPsi11.at0() != 0 or TPsi12.at0() != 0),
        f"T[H]=({TH11.at0()}, {TH12.at0()}), T[Psi]=({float(TPsi11.at0()):.4f}, {float(TPsi12.at0()):.4f})",
    )

    # P5: Exact nonlinear Lagrange cancellation
    mom_tf_11 = (M_cov[0][1] * M_cov[0][1] - M_cov[0][2] * M_cov[0][2]) * Fr(1, 2) * (N2 * M_mix[0][0]).inv()
    mom_tf_12 = (M_cov[0][1] * M_cov[0][2]) * (N2 * M_mix[0][0]).inv()
    lhs_11 = (M_tf_11 - mom_tf_11).at0()
    lhs_12 = (M_tf_12 - mom_tf_12).at0()
    rhs_11 = (Psi * TPsi11 * invN2).at0()
    rhs_12 = (Psi * TPsi12 * invN2).at0()
    check(
        "P5: Nonlinear Lagrange cancellation (M_{AB})^tf - (M_{mA}M_{mB})^tf/M_{mm} = (Psi/N^2) T_{AB}[Psi]",
        lhs_11 == rhs_11 == Fr(700053995520, 7092956717329) and lhs_12 == rhs_12 == Fr(2875524820992, 7092956717329),
        f"comp11={lhs_11}, comp12={lhs_12}, diffs=({lhs_11 - rhs_11}, {lhs_12 - rhs_12})",
    )

    # P6: Swept-sphere family Psi_swept satisfies T_{AB}[Psi_swept] = 0 and R_poly = 0
    Psi_swept = (3 + (r - 1) * Fr(1, 2)) + Phi * (n1 * Fr(1, 5) - n2 * Fr(1, 7) + n3 * Fr(1, 3))
    TS11, TS12 = T_tf_S2(Psi_swept)
    N2_s = H * H + Psi_swept * Psi_swept
    g_s = [[N2_s, Jet(), Jet()], [Jet(), q_conf, Jet()], [Jet(), Jet(), q_conf]]
    Gm_s, _, M_mix_s = metric_einstein(g_s)
    R_swept = compute_R_poly(M_mix_s, Gm_s)
    nz_swept = sum(1 for v in R_swept.values() if v != 0)
    check(
        "P6: Swept-sphere Psi = alpha(r) + Phi(r) b(r).n_hat satisfies T_{AB}[Psi] = 0 and R_poly = 0",
        TS11.at0() == Fr(0) and TS12.at0() == Fr(0) and nz_swept == 0,
        f"T[Psi_swept]=({TS11.at0()}, {TS12.at0()}), nonzero_R_poly={nz_swept}/9",
    )

    # C1 [control]: Non-swept orthogonal metric fails realizability R_poly = 0
    R_nonswept = compute_R_poly(M_mix, Gm)
    nz_nonswept = sum(1 for v in R_nonswept.values() if v != 0)
    check(
        "C1 [control]: Non-swept orthogonal metric (T_{AB}[Psi] != 0) violates R_poly = 0",
        nz_nonswept == 9,
        f"nonzero_R_poly={nz_nonswept}/9",
    )

    # C2 [control]: Dropping drift W in H and perturbing Psi -> Psi + 1 breaks P1, P2, P5
    H_bad = Phi.d(0)
    Psi_bad = Psi + 1
    bad_a = (M_mix[0][0] - (Psi_bad * Psi_bad * invN2 * (Phi * Phi).inv())).at0()
    bad_b1 = (M_cov[0][1] - (H_bad.d(1) - H_bad * N2.d(1) * (N2 * 2).inv()) * Phi.inv()).at0()
    TPbad11, _ = T_tf_S2(Psi_bad)
    bad_d11 = lhs_11 - (Psi_bad * TPbad11 * invN2).at0()
    check(
        "C2 [control]: Dropping drift W (H_bad=Phi') and perturbing Psi->Psi+1 breaks P1, P2, P5",
        bad_a != 0 and bad_b1 != 0 and bad_d11 != 0,
        f"err_P1={float(bad_a):.4e}, err_P2={float(bad_b1):.4e}, err_P5={float(bad_d11):.4e}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
