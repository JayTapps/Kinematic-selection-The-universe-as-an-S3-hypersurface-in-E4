#!/usr/bin/env python3
r"""
test_3004_item2_open_prob7.py — Double-Eigenvalue Theorem, Codazzi Form of DF_gamma(df (x) df),
Exact Closed-Form Ferus Potentials for Families 1 & 2, and Ambient R^4 Integrability.

Serves:
  - Derivation §102.3, row 151 (MB Open Problem 7: double-eigenvalue theorem & Cod_gamma S_f)
  - Cross-checks list (`working docs/current/KS_cross_checks.md`, §4): ambient Ferus integrability
  - Gemini running notes §1.2A-B
  - Shared helper library imported by test_3005.

Conventions:
  - Pure Python stdlib only; exact rational 4-jets via test_3001.
  - Stereographic coordinates y on unit S^3 subset R^4: x_0 = (2 - s)/s, x_i = 2 y_i / s
    with s = 1 + |y|^2, round metric gamma_{ij} = (4 / s^2) delta_{ij}.
  - L_f = nabla^2 f + f gamma, S_f = -adj_gamma(L_f) + (1/2) sigma_2(L_f) gamma.
  - Evaluated at two generic rational stereographic points PTS = [(1/2, 1/3, 1/5), (-2/3, 1/4, 3/7)].

Pre-registered claims:
  P1 [exact]   Cod_gamma(L_f) == 0 to jet degree D-3 for generic non-family function f_gen
               at both rational points in PTS.
  P2 [exact]   Double-eigenvalue identity S_f == psi L_f - (1/2) psi^2 gamma and exact Ferus
               potential S_f == L_phi hold to jet degree D-2 at both points for:
               (a) Family 2 quadratic f = x0^2/(1 + x1/3)      -> phi = -x0^4 / (6 (1 + x1/3)^3);
               (b) Family 2 cubic     f = x0^3/(1 + x1/3)^2    -> phi = -2 x0^6 / (5 (1 + x1/3)^5);
               (c) Family 1 non-zonal f = (x0 + 2 x2)^2 + 3x1 - x3 -> phi = -(x0 + 2 x2)^4 / 6.
  P3 [exact]   Ambient R^4 integrability identity for T_{jk} = (F - x.DF) D^2_{jk} F:
               partial_i T_{jk} - partial_j T_{ik} == -x^m (F_{mi} F_{jk} - F_{mj} F_{ik}),
               vanishing identically for rank-1 Hessian F(x) = x0^2 / (1 + x1/3).

Controls (must fail the claimed condition):
  C1 [control] Generic non-family function f_gen fails Cod_gamma(S_{f_gen}) == 0 at PTS[0].
  C2 [control] Perturbing the Ferus potential coefficient in phiA from -1/6 to -1/3 breaks
               S_f == L_phi at PTS[0].
  C3 [control] Rank-2 Hessian F(x) = x0^2 + 2 x1^2 on R^4 fails ambient Hessian integrability
               (partial_i T_{jk} - partial_j T_{ik} != 0 at x = (1, 1, 0, 0)).

Changes from initial version (card G-06, 25 Nov 2026):
  - Converted to ks-scripts standard with check() printing [PASS]/[FAIL] and exit 1 on failure.
  - Added executable verification P3 + control C3 for the ambient R^4 Hessian integrability
    theorem (previously printed only as prose) and controls C1, C2.
  - Preserved all exported symbols and signatures for test_3005.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3001_item1_J_gradient import (
    Jet, Fr, D, det3, adj3, matmul, inv3, christoffel, is_zero_to_deg
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def coords(pt):
    return [Jet({(0, 0, 0, 0): Fr(pt[i]), tuple(1 if j == i else 0 for j in range(3)) + (0,): Fr(1)}) for i in range(3)]


def embed(y):
    s = 1 + y[0] * y[0] + y[1] * y[1] + y[2] * y[2]
    si = s.inv()
    x0 = (2 - s) * si
    return [x0] + [y[i] * 2 * si for i in range(3)], si


def round_metric(si):
    c = si * si * 4
    return [[c if i == j else Jet() for j in range(3)] for i in range(3)]


def L_and_S(f, gam, Gm0):
    df = [f.d(i) for i in range(3)]
    L = [
        [f.d(i).d(j) - sum((Gm0[k][i][j] * df[k] for k in range(3)), Jet()) + f * gam[i][j] for j in range(3)]
        for i in range(3)
    ]
    A = matmul(inv3(gam), L)
    trA = A[0][0] + A[1][1] + A[2][2]
    A2 = matmul(A, A)
    s2 = (trA * trA - (A2[0][0] + A2[1][1] + A2[2][2])) * Fr(1, 2)
    adjL = matmul(gam, adj3(A))
    S = [[-adjL[i][j] + s2 * gam[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    return L, S, adjL, s2


def cod(T, Gm):
    out = {}
    for a in range(3):
        for j in range(a + 1, 3):
            for k in range(3):
                t = T[j][k].d(a) - T[a][k].d(j)
                for m in range(3):
                    t = t - Gm[m][a][k] * T[j][m] + Gm[m][j][k] * T[a][m]
                out[(a, j, k)] = t
    return out


PTS = [(Fr(1, 2), Fr(1, 3), Fr(1, 5)), (Fr(-2, 3), Fr(1, 4), Fr(3, 7))]

if __name__ == "__main__":
    print("=== 1. Cod_gamma(L_f) == 0 for Generic f and Non-Family Control ===")
    ok_codL = True
    f_gen_codS_nz = False
    for idx_pt, pt in enumerate(PTS):
        y = coords(pt)
        x, si = embed(y)
        gam = round_metric(si)
        Gm0 = christoffel(gam, inv3(gam))
        f_gen = x[0] * x[0] * x[1] * Fr(2) - x[1] * x[2] * x[3] * Fr(3) + x[0] * x[2] * (1 + x[1] * Fr(1, 3)).inv()
        L_gen, S_gen, _, _ = L_and_S(f_gen, gam, Gm0)
        codL = cod(L_gen, Gm0)
        ok_codL &= all(is_zero_to_deg(v, D - 3) for v in codL.values())
        if idx_pt == 0:
            codS_gen = cod(S_gen, Gm0)
            f_gen_codS_nz = any(v.at(0) != 0 for v in codS_gen.values())

    check(
        "P1 [exact]: Cod_gamma(L_f) == 0 to jet degree D-3 for generic f_gen at both points in PTS",
        ok_codL,
        f"2 rational points, degree {D - 3}",
    )
    check(
        "C1 [control]: generic non-family f_gen fails Cod_gamma(S_f) == 0 at PTS[0]",
        f_gen_codS_nz,
        "at least one component of Cod_gamma(S_{f_gen})(0) is nonzero",
    )

    print("\n=== 2. Double-Eigenvalue Identity & Exact Ferus Potentials (Families 1 & 2) ===")
    ok_A = ok_B = ok_C = True
    bad_phi_nz = False
    for idx_pt, pt in enumerate(PTS):
        y = coords(pt)
        x, si = embed(y)
        gam = round_metric(si)
        Gm0 = christoffel(gam, inv3(gam))
        x0, x1, x2, x3 = x
        b = Fr(1, 3)
        v = 1 + x1 * b
        vi = v.inv()

        # Case A: Family 2 quadratic f = x0^2 / (1 + x1/3)
        fA = x0 * x0 * vi
        psiA = -x0 * x0 * vi * vi
        phiA = -x0 * x0 * x0 * x0 * vi * vi * vi * Fr(1, 6)
        LA, SA, _, _ = L_and_S(fA, gam, Gm0)
        L_phiA, _, _, _ = L_and_S(phiA, gam, Gm0)
        for i in range(3):
            for j in range(3):
                ok_A &= is_zero_to_deg(SA[i][j] - (psiA * LA[i][j] - psiA * psiA * gam[i][j] * Fr(1, 2)), D - 2)
                ok_A &= is_zero_to_deg(SA[i][j] - L_phiA[i][j], D - 2)
        if idx_pt == 0:
            L_phiA_bad, _, _, _ = L_and_S(phiA * Fr(2), gam, Gm0)
            bad_phi_nz = any((SA[i][j] - L_phiA_bad[i][j]).at(0) != 0 for i in range(3) for j in range(3))

        # Case B: Family 2 cubic f = x0^3 / (1 + x1/3)^2
        fB = x0 * x0 * x0 * vi * vi
        psiB = -x0 * x0 * x0 * vi * vi * vi * Fr(2)
        phiB = -x0 * x0 * x0 * x0 * x0 * x0 * vi * vi * vi * vi * vi * Fr(2, 5)
        LB, SB, _, _ = L_and_S(fB, gam, Gm0)
        L_phiB, _, _, _ = L_and_S(phiB, gam, Gm0)
        for i in range(3):
            for j in range(3):
                ok_B &= is_zero_to_deg(SB[i][j] - (psiB * LB[i][j] - psiB * psiB * gam[i][j] * Fr(1, 2)), D - 2)
                ok_B &= is_zero_to_deg(SB[i][j] - L_phiB[i][j], D - 2)

        # Case C: Non-zonal Family 1 f = (x0 + 2 x2)^2 + 3 x1 - x3
        uC = x0 + x2 * Fr(2)
        fC = uC * uC + x1 * Fr(3) - x3
        psiC = -uC * uC
        phiC = -uC * uC * uC * uC * Fr(1, 6)
        LC, SC, _, _ = L_and_S(fC, gam, Gm0)
        L_phiC, _, _, _ = L_and_S(phiC, gam, Gm0)
        for i in range(3):
            for j in range(3):
                ok_C &= is_zero_to_deg(SC[i][j] - (psiC * LC[i][j] - psiC * psiC * gam[i][j] * Fr(1, 2)), D - 2)
                ok_C &= is_zero_to_deg(SC[i][j] - L_phiC[i][j], D - 2)

    check("P2a [exact]: Family 2 quadratic x0^2/(1+x1/3) satisfies S_f == psi L_f - (1/2) psi^2 gamma == L_phi", ok_A)
    check("P2b [exact]: Family 2 cubic x0^3/(1+x1/3)^2 satisfies S_f == psi L_f - (1/2) psi^2 gamma == L_phi", ok_B)
    check("P2c [exact]: Family 1 non-zonal (x0+2x2)^2 + 3x1 - x3 satisfies S_f == psi L_f - (1/2) psi^2 gamma == L_phi", ok_C)
    check("C2 [control]: perturbing phiA coefficient -1/6 -> -1/3 breaks S_f == L_phi at PTS[0]", bad_phi_nz)

    print("\n=== 3. Ambient R^4 Hessian Integrability of T_{jk} = (F - x.DF) D^2_{jk} F ===")
    # Evaluate exact rational derivatives on R^2 (x0, x1) slice (x2=x3=0) at x_pt = (1, 1) using 3-jets in (y0, y1):
    z0 = Jet({(0, 0, 0, 0): Fr(1), (1, 0, 0, 0): Fr(1)})
    z1 = Jet({(0, 0, 0, 0): Fr(1), (0, 1, 0, 0): Fr(1)})

    def check_ambient_integrability(F_jet):
        dF = [F_jet.d(0), F_jet.d(1)]
        ddF = [[dF[j].d(k) for k in range(2)] for j in range(2)]
        psi_amb = F_jet - (z0 * dF[0] + z1 * dF[1])
        T = [[psi_amb * ddF[j][k] for k in range(2)] for j in range(2)]
        lhs = [T[1][k].d(0) - T[0][k].d(1) for k in range(2)]
        rhs = [
            -(z0 * (ddF[0][0] * ddF[1][k] - ddF[0][1] * ddF[0][k]) + z1 * (ddF[1][0] * ddF[1][k] - ddF[1][1] * ddF[0][k]))
            for k in range(2)
        ]
        id_ok = all((lhs[k] - rhs[k]).at(0) == 0 for k in range(2))
        lhs_vals = [lhs[k].at(0) for k in range(2)]
        return id_ok, lhs_vals

    # Rank-1 Hessian F = x0^2 / (1 + x1/3) -> vanishes identically
    F_rk1 = z0 * z0 * (1 + z1 * Fr(1, 3)).inv()
    id_rk1, vals_rk1 = check_ambient_integrability(F_rk1)
    # Rank-2 Hessian F = x0^2 + 2 x1^2 -> satisfies identity with nonzero obstruction
    F_rk2 = z0 * z0 + Fr(2) * z1 * z1
    id_rk2, vals_rk2 = check_ambient_integrability(F_rk2)

    check(
        "P3 [exact]: ambient identity partial_i T_{jk} - partial_j T_{ik} == -x^m(F_{mi}F_{jk}-F_{mj}F_{ik}) vanishes for rank-1 F",
        id_rk1 and all(v == 0 for v in vals_rk1),
        f"rank1_obstruction={vals_rk1}",
    )
    check(
        "C3 [control]: rank-2 Hessian F = x0^2 + 2 x1^2 satisfies the identity with nonzero obstruction",
        id_rk2 and any(v != 0 for v in vals_rk2),
        f"rank2_obstruction={vals_rk2}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
