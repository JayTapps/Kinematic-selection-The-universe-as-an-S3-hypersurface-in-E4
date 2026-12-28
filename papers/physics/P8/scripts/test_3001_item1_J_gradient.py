#!/usr/bin/env python3
r"""
test_3001_item1_J_gradient.py — Exact Rational 4-Jet Verification of the J-Functional
First Variation, 4th-Order Euler-Lagrange Gradient nabla J(g), and Shared Jet Library.

Serves:
  - Derivation §102.1, row 148 (J stationary on realizable metrics, Euler-Lagrange formula)
  - Gemini running notes §1.1A-B, D (Item 1 / MB Open Problem 2)
  - Shared exact rational jet library imported by tests 3002, 3004, 3012, 3014, 3020.

Conventions:
  - Pure Python stdlib only; exact rational arithmetic via fractions.Fraction.
  - Truncated 3D polynomial jets in (y^0, y^1, y^2) up to total degree D = 4 and
    first-order variational parameter tau (NT = 2: tau^0, tau^1).
  - 3D Einstein tensor G_{ij} = R_{ij} - (1/2) R g_{ij}, curvature matrix
    M^a_b = -g^{ac} G_{cb}, shape proxy K~^a_b = sqrt(det M) (M^{-1})^a_b.
  - Levi-Civita symbol eps_{ijk} = ((i-j)(j-k)(k-i)) // 2; tensorial density factor 1/sqrt(det g).

Pre-registered claims:
  P1 [exact]   3D determinant identity det(M) * det(g) == det(-G_{ab}) holds to jet order D-2
               on the generic curved 3-metric g_arb.
  P2 [exact]   Anisotropic non-realizable 3-metric g_aniso has M(0) = diag(1, 4, 9),
               det M(0) = 36, and nonzero 4th-order gradient nabla J(g_aniso)(0).
  P3 [exact]   First-variation density identity on g_aniso at y=0:
               d/dtau|_{tau=0} (sqrt(det M) sqrt(det g)) == -(1/2) K~^{ab} (delta G_{ab}(h)) sqrt(det g).
  P4 [exact]   4th-order Euler-Lagrange divergence identity on g_aniso at y=0:
               d/dtau (sqrt(det M) sqrt(det g)) == h_{bi} (nabla J)^{bi} sqrt(det g) + partial_p (sqrt(det g) W^p).
  P5 [exact]   On the generic curved metric g_arb, the raw double-curl difference
               g^{cm} g^{dn} delta G_{mn}(h) - (1/2) eps^{abc} eps^{pid} nabla_p nabla_a h_{bi}
               is nonzero at y=0 (curvature remainder verified in test_3002).

Controls (must fail the claimed condition):
  C1 [control] Flipping the sign of the divergence term (pairing - div_W) or doubling
               the 1/8 prefactor in nabla J breaks the Euler-Lagrange identity at y=0.
  C2 [control] On the flat metric g = I_3, the double-curl curvature remainder vanishes
               identically at y=0 (contrasting with curved g_arb in P5).

Changes from initial version (card G-06, 25 Nov 2026):
  - Converted to ks-scripts standard with check() printing [PASS]/[FAIL] and exit 1 on failure.
  - Replaced internal Jet.inv/Jet.sqrt assertions with ValueError checks (zero bare asserts).
  - Added explicit checks P1, P3, P5 and controls C1, C2 while keeping all exported library
    symbols and signatures unchanged for sibling scripts (3002, 3004, 3012, 3014, 3020).
"""
from fractions import Fraction as Fr
import itertools
import math
import random
import sys

D = 4          # y-degree kept
NT = 2         # tau-orders kept (tau^0, tau^1)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


class Jet:
    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = c if c is not None else {}

    @staticmethod
    def const(v, k=0):
        return Jet({(0, 0, 0, k): Fr(v)} if v != 0 else {})

    def __add__(s, o):
        o = o if isinstance(o, Jet) else Jet.const(o)
        c = dict(s.c)
        for k, v in o.c.items():
            c[k] = c.get(k, 0) + v
        return Jet({k: v for k, v in c.items() if v != 0})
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
        for (a0, a1, a2, ka), va in s.c.items():
            for (b0, b1, b2, kb), vb in o.c.items():
                if a0 + a1 + a2 + b0 + b1 + b2 > D or ka + kb >= NT:
                    continue
                key = (a0 + b0, a1 + b1, a2 + b2, ka + kb)
                c[key] = c.get(key, 0) + va * vb
        return Jet({k: v for k, v in c.items() if v != 0})
    __rmul__ = __mul__

    def c0(s):
        return s.c.get((0, 0, 0, 0), Fr(0))

    def inv(s):
        a = s.c0()
        if a == 0:
            raise ValueError("Cannot invert Jet with zero constant term")
        u = (s - a) * (1 / a)
        out, p = Jet.const(1), Jet.const(1)
        for _ in range(D + NT):
            p = p * (-u)
            out = out + p
        return out * (1 / a)

    def __truediv__(s, o):
        return s * (o.inv() if isinstance(o, Jet) else 1 / Fr(o))

    def sqrt(s):
        a = s.c0()
        if a <= 0:
            raise ValueError(f"Cannot take sqrt of Jet with non-positive constant term: {a}")
        num_r = math.isqrt(a.numerator)
        den_r = math.isqrt(a.denominator)
        if num_r * num_r != a.numerator or den_r * den_r != a.denominator:
            raise ValueError(f"Not a rational square: {a}")
        r = Fr(num_r, den_r)
        u = (s - a) * (1 / a)
        out, p, coef = Jet.const(1), Jet.const(1), Fr(1)
        for k in range(1, D + NT + 1):
            coef = coef * (Fr(1, 2) - (k - 1)) / k
            p = p * u
            out = out + p * coef
        return out * r

    def d(s, i):
        c = {}
        for (a0, a1, a2, k), v in s.c.items():
            a = [a0, a1, a2]
            if a[i] == 0:
                continue
            m = a[i]
            a[i] -= 1
            c[(a[0], a[1], a[2], k)] = v * m
        return Jet(c)

    def tpart(s, k):
        return Jet({(a0, a1, a2, 0): v for (a0, a1, a2, kk), v in s.c.items() if kk == k})

    def at(s, k=0):
        return s.c.get((0, 0, 0, k), Fr(0))


def tau_var():
    return Jet({(0, 0, 0, 1): Fr(1)})


def lc_eps(i, j, k):
    return Fr(((i - j) * (j - k) * (k - i)) // 2)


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


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Jet()) for j in range(3)] for i in range(3)]


def inv3(A):
    di = det3(A).inv()
    ad = adj3(A)
    return [[ad[i][j] * di for j in range(3)] for i in range(3)]


def christoffel(g, gi):
    dg = [[[g[i][j].d(k) for k in range(3)] for j in range(3)] for i in range(3)]
    return [
        [
            [
                sum((gi[l][m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m]) for m in range(3)), Jet()) * Fr(1, 2)
                for j in range(3)
            ]
            for i in range(3)
        ]
        for l in range(3)
    ]


def ricci(Gm):
    return [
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


def is_zero_to_deg(jet, max_deg):
    return all(v == 0 for (a0, a1, a2, _), v in jet.c.items() if a0 + a1 + a2 <= max_deg)


y = [
    Jet({(1, 0, 0, 0): Fr(1)}),
    Jet({(0, 1, 0, 0): Fr(1)}),
    Jet({(0, 0, 1, 0): Fr(1)}),
]


def rand_jet(min_deg=0, max_deg=4, scale=4):
    c = {}
    for m in itertools.product(range(max_deg + 1), repeat=3):
        if min_deg <= sum(m) <= max_deg:
            v = random.randint(-scale, scale)
            if v != 0:
                c[(m[0], m[1], m[2], 0)] = Fr(v, random.randint(1, 5))
    return Jet(c)


def build_fixtures(seed=2026):
    """Build deterministic arbitrary curved metric (g_arb, h_arb) and anisotropic U-metric (g_aniso)."""
    random.seed(seed)
    g_arb = [[None] * 3 for _ in range(3)]
    diag0 = [Fr(1), Fr(4), Fr(9)]
    for i in range(3):
        for j in range(i, 3):
            base = Jet.const(diag0[i] if i == j else 0)
            g_arb[i][j] = g_arb[j][i] = base + rand_jet(1, 4, scale=3)

    h_arb = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            h_arb[i][j] = h_arb[j][i] = rand_jet(0, 4, scale=3)

    tau = tau_var()
    g_arb_t = [[g_arb[i][j] + tau * h_arb[i][j] for j in range(3)] for i in range(3)]
    gi_arb_t = inv3(g_arb_t)
    Gm_arb_t = christoffel(g_arb_t, gi_arb_t)
    Rc_arb_t = ricci(Gm_arb_t)
    Rs_arb_t = sum((gi_arb_t[j][k] * Rc_arb_t[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov_arb_t = [[Rc_arb_t[i][j] - Rs_arb_t * g_arb_t[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]

    gi_a0 = [[gi_arb_t[i][j].tpart(0) for j in range(3)] for i in range(3)]
    Gm_a0 = [[[Gm_arb_t[l][i][j].tpart(0) for j in range(3)] for i in range(3)] for l in range(3)]
    dGcov_a = [[Gcov_arb_t[i][j].tpart(1) for j in range(3)] for i in range(3)]
    detg_a0 = det3(g_arb)
    detg_a0_inv = detg_a0.inv()

    nab_h_a = [
        [
            [
                h_arb[b][i].d(a)
                - sum((Gm_a0[l][a][b] * h_arb[l][i] + Gm_a0[l][a][i] * h_arb[b][l] for l in range(3)), Jet())
                for i in range(3)
            ]
            for b in range(3)
        ]
        for a in range(3)
    ]
    nab2_h_a = [
        [
            [
                [
                    nab_h_a[a][b][i].d(p)
                    - sum(
                        (
                            Gm_a0[l][p][a] * nab_h_a[l][b][i]
                            + Gm_a0[l][p][b] * nab_h_a[a][l][i]
                            + Gm_a0[l][p][i] * nab_h_a[a][b][l]
                            for l in range(3)
                        ),
                        Jet(),
                    )
                    for i in range(3)
                ]
                for b in range(3)
            ]
            for a in range(3)
        ]
        for p in range(3)
    ]

    g_aniso = [
        [1 - 5 * y[1] * y[1] - 2 * y[2] * y[2], Jet(), Jet()],
        [Jet(), 1 - 4 * y[0] * y[0] - 2 * y[2] * y[2], Jet()],
        [Jet(), Jet(), 1 - 2 * y[0] * y[0] + 1 * y[1] * y[1]],
    ]
    for i in range(3):
        for j in range(i, 3):
            pert = rand_jet(3, 4, scale=4)
            g_aniso[i][j] = g_aniso[i][j] + pert
            g_aniso[j][i] = g_aniso[i][j]

    g_tau = [[g_aniso[i][j] + tau * h_arb[i][j] for j in range(3)] for i in range(3)]
    gi_t = inv3(g_tau)
    Gm_t = christoffel(g_tau, gi_t)
    Rc_t = ricci(Gm_t)
    Rs_t = sum((gi_t[j][k] * Rc_t[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov_t = [[Rc_t[i][j] - Rs_t * g_tau[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M_t = [[-sum((gi_t[a][c] * Gcov_t[c][b] for c in range(3)), Jet()) for b in range(3)] for a in range(3)]

    L_J_t = det3(M_t).sqrt() * det3(g_tau).sqrt()
    lhs_var_density = L_J_t.tpart(1)

    g0 = g_aniso
    gi0 = [[gi_t[i][j].tpart(0) for j in range(3)] for i in range(3)]
    Gm0 = [[[Gm_t[l][i][j].tpart(0) for j in range(3)] for i in range(3)] for l in range(3)]
    M0 = [[M_t[i][j].tpart(0) for j in range(3)] for i in range(3)]
    sdM0 = det3(M_t).sqrt().tpart(0)
    sdg0 = det3(g_tau).sqrt().tpart(0)
    sdg0_inv = sdg0.inv()

    M0_inv = inv3(M0)
    Kmix = [[M0_inv[a][b] * sdM0 for b in range(3)] for a in range(3)]
    Kcov = matmul(g0, Kmix)

    nabK = [
        [
            [
                Kcov[m][c].d(p)
                - sum((Gm0[d][p][m] * Kcov[d][c] + Gm0[d][p][c] * Kcov[m][d] for d in range(3)), Jet())
                for c in range(3)
            ]
            for m in range(3)
        ]
        for p in range(3)
    ]
    F = [[[nabK[p][m][c] - nabK[m][p][c] for c in range(3)] for m in range(3)] for p in range(3)]
    Y = [
        [
            sum((lc_eps(i, p, m) * F[p][m][c] for p in range(3) for m in range(3)), Jet()) * sdg0_inv * Fr(1, 2)
            for c in range(3)
        ]
        for i in range(3)
    ]

    nabY = [
        [
            [
                Y[i][c].d(a) + sum((Gm0[i][a][d] * Y[d][c] - Gm0[d][a][c] * Y[i][d] for d in range(3)), Jet())
                for c in range(3)
            ]
            for i in range(3)
        ]
        for a in range(3)
    ]

    gradJ_up = [
        [
            sum(
                (lc_eps(a, b, c) * nabY[a][i][c] + lc_eps(a, i, c) * nabY[a][b][c] for a in range(3) for c in range(3)),
                Jet(),
            )
            * sdg0_inv
            * Fr(1, 8)
            for i in range(3)
        ]
        for b in range(3)
    ]

    nab_h = [
        [
            [
                h_arb[b][i].d(a)
                - sum((Gm0[d][a][b] * h_arb[d][i] + Gm0[d][a][i] * h_arb[b][d] for d in range(3)), Jet())
                for i in range(3)
            ]
            for b in range(3)
        ]
        for a in range(3)
    ]

    sdg_W = [
        sum(
            (
                lc_eps(a, b, c) * lc_eps(p, i, m) * nab_h[a][b][i] * Kcov[c][m]
                for a in range(3)
                for b in range(3)
                for c in range(3)
                for i in range(3)
                for m in range(3)
            ),
            Jet(),
        )
        * sdg0_inv
        * Fr(-1, 4)
        + sum((lc_eps(p, b, c) * h_arb[b][i] * Y[i][c] for b in range(3) for c in range(3) for i in range(3)), Jet())
        * Fr(-1, 4)
        for p in range(3)
    ]
    div_sdg_W = sdg_W[0].d(0) + sdg_W[1].d(1) + sdg_W[2].d(2)
    pairing_density = sum((h_arb[b][i] * gradJ_up[b][i] for b in range(3) for i in range(3)), Jet()) * sdg0

    return {
        "g_arb": g_arb, "h_arb": h_arb, "gi_a0": gi_a0, "Gm_a0": Gm_a0,
        "dGcov_a": dGcov_a, "detg_a0_inv": detg_a0_inv, "nab2_h_a": nab2_h_a,
        "g0": g0, "gi0": gi0, "Gm0": Gm0, "M_t": M_t, "Kcov": Kcov, "Kmix": Kmix,
        "gradJ_up": gradJ_up, "lhs_var_density": lhs_var_density,
        "pairing_density": pairing_density, "div_sdg_W": div_sdg_W,
    }


if __name__ == "__main__":
    fx = build_fixtures()
    g_arb, h_arb = fx["g_arb"], fx["h_arb"]
    gi_a0, Gm_a0, dGcov_a, nab2_h_a, detg_a0_inv = (
        fx["gi_a0"], fx["Gm_a0"], fx["dGcov_a"], fx["nab2_h_a"], fx["detg_a0_inv"]
    )
    g0, gi0, Gm0, M_t, Kmix, gradJ_up = fx["g0"], fx["gi0"], fx["Gm0"], fx["M_t"], fx["Kmix"], fx["gradJ_up"]
    lhs_var_density, pairing_density, div_sdg_W = fx["lhs_var_density"], fx["pairing_density"], fx["div_sdg_W"]

    # P1: det(M) * det(g) == det(-G_{ab}) on generic curved g_arb to jet degree D-2
    Rc_a0 = ricci(Gm_a0)
    Rs_a0 = sum((gi_a0[j][k] * Rc_a0[j][k] for j in range(3) for k in range(3)), Jet())
    negG_a0 = [[-(Rc_a0[i][j] - Rs_a0 * g_arb[i][j] * Fr(1, 2)) for j in range(3)] for i in range(3)]
    M_a0 = [[sum((gi_a0[a][c] * negG_a0[c][b] for c in range(3)), Jet()) for b in range(3)] for a in range(3)]
    det_diff = det3(M_a0) * det3(g_arb) - det3(negG_a0)
    check(
        "P1 [exact]: det(M) * det(g) == det(-G_{ab}) to jet degree D-2 on generic curved g_arb",
        is_zero_to_deg(det_diff, D - 2),
        f"det(-G)(0)={det3(negG_a0).at(0)}, diff(0)={det_diff.at(0)}",
    )

    # P2: Anisotropic non-realizable g_aniso has M(0) = diag(1, 4, 9), det M(0) = 36, nabla J(0) != 0
    M0_diag = [M_t[i][i].at(0) for i in range(3)]
    detM0 = det3(M_t).at(0)
    gradJ_nz = any(gradJ_up[b][i].at(0) != 0 for b in range(3) for i in range(3))
    check(
        "P2 [exact]: anisotropic metric g_aniso has M(0)=diag(1,4,9), det M(0)=36, and nabla J(0) != 0",
        M0_diag == [Fr(1), Fr(4), Fr(9)] and detM0 == Fr(36) and gradJ_nz,
        f"M_diag={M0_diag}, detM(0)={detM0}, gradJ_00={gradJ_up[0][0].at(0)}",
    )

    # P3: Direct first-variation density identity -(1/2) K~^{ab} delta G_{ab}(h) sqrt(det g) == d/dtau(sqrt(det M) sqrt(det g))
    tau = tau_var()
    g_tau = [[g0[i][j] + tau * h_arb[i][j] for j in range(3)] for i in range(3)]
    gi_t = inv3(g_tau)
    Rc_t = ricci(christoffel(g_tau, gi_t))
    Rs_t = sum((gi_t[j][k] * Rc_t[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov_t = [[Rc_t[i][j] - Rs_t * g_tau[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    dGcov_0 = [[Gcov_t[i][j].tpart(1) for j in range(3)] for i in range(3)]
    K_up = [[sum((gi0[a][c] * Kmix[b][c] for c in range(3)), Jet()) for b in range(3)] for a in range(3)]
    sdg0 = det3(g0).sqrt()
    rhs_var_K = sum((K_up[a][b] * dGcov_0[a][b] for a in range(3) for b in range(3)), Jet()) * sdg0 * Fr(-1, 2)
    diff_var_K = (lhs_var_density - rhs_var_K).at(0)
    check(
        "P3 [exact]: d/dtau(sqrt(det M) sqrt(det g)) == -(1/2) K~^{ab} delta G_{ab}(h) sqrt(det g) at y=0",
        diff_var_K == 0,
        f"lhs={lhs_var_density.at(0)}, rhs={rhs_var_K.at(0)}, diff={diff_var_K}",
    )

    # P4: Exact 4th-order Euler-Lagrange divergence identity at y=0
    diff_EL = (lhs_var_density - (pairing_density + div_sdg_W)).at(0)
    check(
        "P4 [exact]: Euler-Lagrange identity d/dtau(L_J) == h_{bi}(nabla J)^{bi} sqrt(g) + partial_p(sqrt(g) W^p) at y=0",
        diff_EL == 0,
        f"lhs={lhs_var_density.at(0)}, pairing={pairing_density.at(0)}, div_W={div_sdg_W.at(0)}, diff={diff_EL}",
    )

    # P5: Raw 3D curved double-curl difference on g_arb is nonzero at y=0
    raw_dc_diff = [
        [
            (
                sum((gi_a0[c_idx][m] * gi_a0[d_idx][n] * dGcov_a[m][n] for m in range(3) for n in range(3)), Jet())
                - sum(
                    (
                        lc_eps(a, b, c_idx) * lc_eps(p, i, d_idx) * nab2_h_a[p][a][b][i]
                        for a in range(3)
                        for b in range(3)
                        for p in range(3)
                        for i in range(3)
                    ),
                    Jet(),
                )
                * detg_a0_inv
                * Fr(1, 2)
            ).at(0)
            for d_idx in range(3)
        ]
        for c_idx in range(3)
    ]
    curved_rem_nz = any(raw_dc_diff[c][d] != 0 for c in range(3) for d in range(3))
    check(
        "P5 [exact]: curved g_arb has nonzero double-curl curvature remainder at y=0 (resolved in test_3002)",
        curved_rem_nz,
        f"rem_00={raw_dc_diff[0][0]}",
    )

    # C1 [control]: Wrong sign on divergence term and wrong prefactor (2x) in nabla J break EL identity
    diff_bad_sign = (lhs_var_density - (pairing_density - div_sdg_W)).at(0)
    diff_bad_pref = (lhs_var_density - (pairing_density * Fr(2) + div_sdg_W)).at(0)
    check(
        "C1 [control]: wrong divergence sign or wrong nabla J prefactor breaks Euler-Lagrange identity at y=0",
        diff_bad_sign != 0 and diff_bad_pref != 0,
        f"bad_sign_diff={diff_bad_sign}, bad_pref_diff={diff_bad_pref}",
    )

    # C2 [control]: Flat metric g = I_3 has zero double-curl curvature remainder at y=0
    g_flat = [[Jet.const(1 if i == j else 0) for j in range(3)] for i in range(3)]
    g_flat_t = [[g_flat[i][j] + tau * h_arb[i][j] for j in range(3)] for i in range(3)]
    gi_ft = inv3(g_flat_t)
    Rc_ft = ricci(christoffel(g_flat_t, gi_ft))
    Rs_ft = sum((gi_ft[j][k] * Rc_ft[j][k] for j in range(3) for k in range(3)), Jet())
    dG_flat = [[(Rc_ft[i][j] - Rs_ft * g_flat_t[i][j] * Fr(1, 2)).tpart(1) for j in range(3)] for i in range(3)]
    flat_dc_diff = [
        [
            (
                dG_flat[c_idx][d_idx]
                - sum(
                    (
                        lc_eps(a, b, c_idx) * lc_eps(p, i, d_idx) * h_arb[b][i].d(a).d(p)
                        for a in range(3)
                        for b in range(3)
                        for p in range(3)
                        for i in range(3)
                    ),
                    Jet(),
                )
                * Fr(1, 2)
            ).at(0)
            for d_idx in range(3)
        ]
        for c_idx in range(3)
    ]
    check(
        "C2 [control]: flat metric g=I_3 has zero double-curl curvature remainder at y=0",
        all(flat_dc_diff[c][d] == 0 for c in range(3) for d in range(3)),
        f"flat_rem_00={flat_dc_diff[0][0]}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
