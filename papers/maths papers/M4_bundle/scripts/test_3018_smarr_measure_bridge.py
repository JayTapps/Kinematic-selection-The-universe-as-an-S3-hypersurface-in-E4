#!/usr/bin/env python3
r"""test_3018_smarr_measure_bridge — Smarr-dent-measure bridge and walled sum n(n^2 - 4).

Serves: cross-checks for the Smarr-dent-measure bridge across harmonic shells (§104, G1, S5):
  1. Non-perturbative identity W_2^2 - 3 W_1 W_3 == 6 pi^2 a^2 int_{S^3} zeta (B^2 - 4) zeta dnu
     on finite-amplitude multi-mode zero-mean support functions h = a (1 + zeta) on S^3.
  2. Unit-coefficient thermodynamic-gravitational dent bridge E - 2 T S = a^3 int_{S^3} zeta delta_rho dnu
     and Smarr Gaussian Boltzmann weight beta (E - 2 T S)/2 = (a^2 / (4 G)) int_{S^3} zeta (B^2 - 4) zeta dnu.
  3. Triple Measure-Observable Duality at every shell n >= 3 and closed-form walled sum
     sum_{n=3}^N n (n^2 - 4) == (N - 2)(N - 1)(N + 2)(N + 3) / 4.

Conventions:
  - Unit S^3 subset R^4 with left-invariant orthonormal quaternion frame {e_0, e_1, e_2},
    Delta = e_0^2 + e_1^2 + e_2^2, B^2 = -Delta + 1, L_h = nabla^2 h + h gamma.
  - Surface quermassintegrals W_3 = int 1 dnu = 2 pi^2, W_2 = int tr(L_h) dnu, W_1 = int sigma_2(L_h) dnu,
    normalized w_k = W_k / (2 pi^2), so (W_2^2 - 3 W_1 W_3) / (2 pi^2)^2 = w_2^2 - 3 w_1 w_3.
  - Harmonic shell n >= 3: scalar multiplicity n^2, TT multiplicity 2(n^2 - 4), P_1 = n, P_3 = n(n^2 - 1),
    O_smarr = n^2 - 4, O_bohm = (n^2 - 1)(n^2 - 4), delta^2 J|_{TT} = -n^2(n^2 - 1)/16.
  - All computations use exact rational arithmetic (fractions.Fraction).

Pre-registered claims:
  P1 [exact] On h = a(1 + zeta_1 + zeta_2 + zeta_3) (a = 3/2) on S^3: avg(zeta) == 0,
     -Delta zeta_l == l(l + 2) zeta_l for l = 1, 2, 3 (eigenvalues 3, 8, 15), and direct polynomial
     integration w_2^2 - 3 w_1 w_3 equals both 3 a^2 avg(zeta (-Delta - 3) zeta) and the spectral sum
     3 a^2 (0 avg(zeta_1^2) + 5 avg(zeta_2^2) + 12 avg(zeta_3^2)).
  P2 [exact] Thermodynamic-gravitational dent bridge at a = 3/2, G = 2/5 with (B^2 - 4) zeta = 4 pi G a^2 delta_rho
     and beta = 2 pi a: (W_2^2 - 3 W_1 W_3)/(4 pi G W_2) == a^3 int_{S^3} zeta delta_rho dnu and
     (beta/2)(E - 2 T S) == (a^2 / (4 G)) int_{S^3} zeta (B^2 - 4) zeta dnu identically.
  P3 [exact] Triple Measure-Observable Duality at every shell 3 <= n <= 19:
     Tr_{scal,n}(P_3^{-1}(B^2-1)(B^2-4)) == Tr_{scal,n}(P_1^{-1}(B^2-4))
     == -8 Tr_{TT,n}(P_3^{-1} delta^2 J|_{TT}) == +(1/2) Tr_{TT,n}(P_1) == n(n^2 - 4).
  P4 [exact] Closed-form walled sum sum_{n=3}^N n(n^2 - 4) == (N - 2)(N - 1)(N + 2)(N + 3) / 4
     for all 3 <= N <= 19, matching sample values (N=3: 15, N=4: 63, N=5: 168, N=8: 1155).
  C1 [control] Violating the zero-mean condition (zeta -> zeta + 1/4) breaks the equality
     w_2^2 - 3 w_1 w_3 == 3 a^2 avg(zeta (B^2 - 4) zeta) by an exact nonzero constant-mode shift.
  C2 [control] Replacing (B^2 - 4) = -Delta - 3 with -Delta - 2 breaks the exact equality against
     w_2^2 - 3 w_1 w_3 on the finite-amplitude multi-mode dent.
  C3 [control] Substituting wrong TT multiplicity 2(n^2 - 1) or wrong Paneitz factor -4 (instead of -8)
     breaks the Triple Measure-Observable Duality at every shell 3 <= n <= 19.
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


def poly_add(P, Q, c=Fr(1)):
    out = dict(P)
    for k, v in Q.items():
        nv = out.get(k, Fr(0)) + c * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_mul(P, Q):
    out = {}
    for k1, v1 in P.items():
        for k2, v2 in Q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])
            nv = out.get(k, Fr(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_diff(P, idx):
    out = {}
    for k, v in P.items():
        if k[idx] > 0:
            kl = list(k)
            m = kl[idx]
            kl[idx] -= 1
            out[tuple(kl)] = v * m
    return out


X_MON = [{tuple(1 if j == i else 0 for j in range(4)): Fr(1)} for i in range(4)]
FR = [
    [(0, -1, 1), (1, 1, 0), (2, 1, 3), (3, -1, 2)],
    [(0, -1, 2), (1, -1, 3), (2, 1, 0), (3, 1, 1)],
    [(0, -1, 3), (1, 1, 2), (2, -1, 1), (3, 1, 0)],
]


def e_op(a, P):
    out = {}
    for diff_idx, sgn, mult_idx in FR[a]:
        dP = poly_diff(P, diff_idx)
        term = poly_mul(X_MON[mult_idx], dP)
        out = poly_add(out, term, Fr(sgn))
    return out


def lap_s3(P):
    return poly_add(e_op(0, e_op(0, P)), poly_add(e_op(1, e_op(1, P)), e_op(2, e_op(2, P))))


def lc_eps(i, j, k):
    return Fr(((i - j) * (j - k) * (k - i)) // 2)


def L_matrix_poly(h):
    L = [[None] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(3):
            res = e_op(a, e_op(b, h))
            for c in range(3):
                ep = lc_eps(a, b, c)
                if ep != 0:
                    res = poly_add(res, e_op(c, h), -ep)
            if a == b:
                res = poly_add(res, h, Fr(1))
            L[a][b] = res
    return L


def half_gamma_ratio(even_exps):
    """Exact rational value of [1 / (2 pi^2)] int_{S^3} x0^{a0} x1^{a1} x2^{a2} x3^{a3} dnu."""
    ms = [k // 2 for k in even_exps]
    M = sum(ms)
    num = 1
    den = math.factorial(M + 1)
    for m in ms:
        num *= math.factorial(2 * m)
        den *= (4**m) * math.factorial(m)
    return Fr(num, den)


def sphere_avg(P):
    """Exact rational value of (1 / (2 pi^2)) int_{S^3} P(x) dnu."""
    tot = Fr(0)
    for k, v in P.items():
        if any(e % 2 == 1 for e in k):
            continue
        tot += v * half_gamma_ratio(k)
    return tot


def eval_w123(h_poly):
    Lh = L_matrix_poly(h_poly)
    tr_Lh = poly_add(Lh[0][0], poly_add(Lh[1][1], Lh[2][2]))
    tr_Lh2 = {}
    for i in range(3):
        for j in range(3):
            tr_Lh2 = poly_add(tr_Lh2, poly_mul(Lh[i][j], Lh[j][i]))
    s2_Lh = poly_add(poly_mul(tr_Lh, tr_Lh), tr_Lh2, Fr(-1))
    s2_Lh = {k: v * Fr(1, 2) for k, v in s2_Lh.items()}
    return sphere_avg(s2_Lh), sphere_avg(tr_Lh), Fr(1)


if __name__ == "__main__":
    # P1: Non-perturbative Smarr-dent identity on finite-amplitude multi-mode support function
    a_rad = Fr(3, 2)
    P_1 = {(0, 0, 0, 0): a_rad}
    zeta_1 = poly_add({(1, 0, 0, 0): Fr(1, 5)}, {(0, 0, 1, 0): Fr(-1, 7)})
    zeta_2 = poly_add({(1, 1, 0, 0): Fr(1, 3)}, poly_add({(2, 0, 0, 0): Fr(1, 4)}, {(0, 2, 0, 0): Fr(-1, 4)}))
    zeta_3 = {(1, 1, 1, 0): Fr(1, 2)}
    zeta = poly_add(zeta_1, poly_add(zeta_2, zeta_3))
    h_poly = poly_add(P_1, zeta, a_rad)

    avg_zeta = sphere_avg(zeta)
    eig_ok = True
    for eig, zp in [(3, zeta_1), (8, zeta_2), (15, zeta_3)]:
        mLap = {k: -v for k, v in lap_s3(zp).items()}
        want = {k: v * eig for k, v in zp.items()}
        if mLap != want:
            eig_ok = False

    w1, w2, w3 = eval_w123(h_poly)
    deficit_exact = w2**2 - 3 * w1 * w3

    # Direct operator evaluation: (B^2 - 4) zeta = (-Delta - 3) zeta
    B2m4_zeta = poly_add({k: -v for k, v in lap_s3(zeta).items()}, zeta, Fr(-3))
    quad_B2m4 = sphere_avg(poly_mul(zeta, B2m4_zeta))
    rhs_operator = 3 * (a_rad**2) * quad_B2m4

    # Independent spectral sum using verified eigenvalues (3, 8, 15)
    avg_z1_sq = sphere_avg(poly_mul(zeta_1, zeta_1))
    avg_z2_sq = sphere_avg(poly_mul(zeta_2, zeta_2))
    avg_z3_sq = sphere_avg(poly_mul(zeta_3, zeta_3))
    rhs_spectral = 3 * (a_rad**2) * ((3 - 3) * avg_z1_sq + (8 - 3) * avg_z2_sq + (15 - 3) * avg_z3_sq)

    check(
        "P1 Exact S^3 polynomial integration: w_2^2 - 3 w_1 w_3 == 3 a^2 avg(zeta (B^2 - 4) zeta) == spectral sum",
        avg_zeta == 0 and eig_ok and deficit_exact == rhs_operator == rhs_spectral,
        f"avg(zeta)={avg_zeta}, deficit={deficit_exact}, op_rhs={rhs_operator}, spec_rhs={rhs_spectral}",
    )

    # P2: Unit-coefficient thermodynamic-gravitational dent bridge & Smarr Boltzmann weight
    # Tracking exact rational coefficients of powers of pi:
    #   W_k = 2 pi^2 w_k => W_2^2 - 3 W_1 W_3 = 4 pi^4 (w_2^2 - 3 w_1 w_3)
    #   E - 2 T S = (W_2^2 - 3 W_1 W_3) / (4 pi G W_2) = (4 pi^4 deficit) / (8 pi^3 G w_2) = (pi / (2 G)) * (deficit / w_2)
    #   delta_rho = (B^2 - 4) zeta / (4 pi G a^2) => a^3 int_{S^3} zeta delta_rho dnu
    #             = a^3 * (2 pi^2) * quad_B2m4 / (4 pi G a^2) = (pi a / (2 G)) * quad_B2m4
    #   beta = 2 pi a => (beta / 2)(E - 2 T S) = pi a * (pi / (2 G)) * (deficit / w_2) = pi^2 * (a / (2 G)) * (deficit / w_2)
    #   (a^2 / (4 G)) int_{S^3} zeta (B^2 - 4) zeta dnu = (a^2 / (4 G)) * (2 pi^2) * quad_B2m4 = pi^2 * (a^2 / (2 G)) * quad_B2m4
    G_val = Fr(2, 5)
    E_m_2TS_div_pi = deficit_exact / (2 * G_val * w2)
    dent_int_div_pi = a_rad * quad_B2m4 / (2 * G_val)
    boltz_lhs_div_pi2 = a_rad * E_m_2TS_div_pi
    boltz_rhs_div_pi2 = (a_rad**2) * quad_B2m4 / (2 * G_val)
    check(
        "P2 Thermodynamic-gravitational dent bridge E-2TS=int zeta delta_rho dV and Smarr Boltzmann weight",
        E_m_2TS_div_pi == dent_int_div_pi and boltz_lhs_div_pi2 == boltz_rhs_div_pi2,
        f"(E-2TS)/pi={E_m_2TS_div_pi}, (beta/2)(E-2TS)/pi^2={boltz_lhs_div_pi2}",
    )

    # P3: Triple Measure-Observable Duality at every shell 3 <= n <= 19
    duality_ok = True
    for n in range(3, 20):
        mult_scal = n**2
        mult_TT = 2 * (n**2 - 4)
        P1 = n
        P3 = n * (n**2 - 1)
        O_smarr = n**2 - 4
        O_bohm = (n**2 - 1) * (n**2 - 4)
        d2J_TT = -Fr(n**2 * (n**2 - 1), 16)

        t1 = Fr(mult_scal * O_bohm, P3)
        t2 = Fr(mult_scal * O_smarr, P1)
        t3 = -8 * (mult_TT * d2J_TT / P3)
        t4 = Fr(1, 2) * (mult_TT * P1)
        if not (t1 == t2 == t3 == t4 == n * (n**2 - 4)):
            duality_ok = False
    check(
        "P3 Triple Measure-Observable Duality across harmonic shells 3 <= n <= 19",
        duality_ok,
        "all 4 shell traces equal n(n^2 - 4) for n=3..19",
    )

    # P4: Closed-form walled sum sum_{n=3}^N n(n^2 - 4) == (N - 2)(N - 1)(N + 2)(N + 3) / 4
    sum_ok = True
    sample_vals = {}
    for N in range(3, 20):
        s_val = sum(Fr(n * (n**2 - 4)) for n in range(3, N + 1))
        closed = Fr((N - 2) * (N - 1) * (N + 2) * (N + 3), 4)
        if s_val != closed:
            sum_ok = False
        if N in (3, 4, 5, 8):
            sample_vals[N] = s_val
    samples_ok = sample_vals == {3: Fr(15), 4: Fr(63), 5: Fr(168), 8: Fr(1155)}
    check(
        "P4 Closed-form walled sum sum_{n=3}^N n(n^2 - 4) == (N-2)(N-1)(N+2)(N+3)/4 for N=3..19",
        sum_ok and samples_ok,
        f"samples N=3..8: { {k: int(v) for k, v in sample_vals.items()} }",
    )

    # C1 [control]: Nonzero mean zeta_0 = 1/4 breaks w_2^2 - 3 w_1 w_3 == 3 a^2 avg(zeta (B^2 - 4) zeta)
    zeta_nz = poly_add(zeta, {(0, 0, 0, 0): Fr(1, 4)})
    h_nz = poly_add(P_1, zeta_nz, a_rad)
    w1_nz, w2_nz, w3_nz = eval_w123(h_nz)
    def_nz = w2_nz**2 - 3 * w1_nz * w3_nz
    B2m4_nz = poly_add({k: -v for k, v in lap_s3(zeta_nz).items()}, zeta_nz, Fr(-3))
    rhs_nz = 3 * (a_rad**2) * sphere_avg(poly_mul(zeta_nz, B2m4_nz))
    check(
        "C1 [control] Nonzero mean mode zeta_0=1/4 breaks w_2^2 - 3 w_1 w_3 == 3 a^2 avg(zeta (B^2-4) zeta)",
        def_nz != rhs_nz and def_nz - rhs_nz == 9 * (a_rad**2) * Fr(1, 16),
        f"deficit={def_nz}, rhs_nz={rhs_nz}, diff={def_nz - rhs_nz}",
    )

    # C2 [control]: Perturbed operator (-Delta - 2) breaks exact Smarr-dent identity
    op_bad_zeta = poly_add({k: -v for k, v in lap_s3(zeta).items()}, zeta, Fr(-2))
    rhs_bad_op = 3 * (a_rad**2) * sphere_avg(poly_mul(zeta, op_bad_zeta))
    check(
        "C2 [control] Perturbed operator (-Delta - 2) breaks w_2^2 - 3 w_1 w_3 identity",
        deficit_exact != rhs_bad_op,
        f"deficit={deficit_exact} != rhs(-Delta-2)={rhs_bad_op}",
    )

    # C3 [control]: Wrong TT multiplicity 2(n^2 - 1) and wrong Paneitz factor -4 break shell duality
    c3_ok = True
    for n in range(3, 20):
        target = Fr(n * (n**2 - 4))
        bad_mult = Fr(1, 2) * (2 * (n**2 - 1) * n)
        bad_pref = -4 * (2 * (n**2 - 4) * (-Fr(n**2 * (n**2 - 1), 16)) / (n * (n**2 - 1)))
        if bad_mult == target or bad_pref == target:
            c3_ok = False
    check(
        "C3 [control] Wrong TT multiplicity 2(n^2-1) and wrong Paneitz factor -4 break duality for all n=3..19",
        c3_ok,
        "all 17 shells fail duality under either perturbation",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
