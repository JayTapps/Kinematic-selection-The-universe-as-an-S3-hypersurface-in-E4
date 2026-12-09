#!/usr/bin/env python3
r"""test_3012_item4_round_shells — Non-umbilic intrinsically round 2-sphere r-shells in a smooth U^+ hypersurface of E^4.

Serves:
  Derivation §103, STATUS_LEDGER row 152 (MA Open Problem 2 — explicit smooth E^4 hypersurface
  family X_om(r, u, phi) on the convex branch U^+ with intrinsically round r-shells that are
  neither orthogonal nor umbilical; imports test_3001_item1_J_gradient.py).

Conventions:
  - Riemannian signature (+, +, +) induced from flat E^4 with Euclidean inner product.
  - Exact rational degree-4 jet arithmetic (Jet, D=4 from test_3001_item1_J_gradient); zero tolerances.
  - Coordinates (r, u, v) around (r0, u0, v0) = (3/5, 3/5, 1/2) where u = cos(theta),
    v = tan(phi/2) (so sqrt(1 - u0^2) = 4/5 and sqrt(1 - r0^2) = 4/5 are rational).
  - Embedding X_om(r, u, v) = (r sqrt(1-u^2) cos phi, r sqrt(1-u^2) sin phi, r f(u), Z(r) + r g(u))
    with Z(r) = sqrt(1 - r^2) and Pythagorean curve f'(u) = (1 - om^2 u^2)/(1 + om^2 u^2),
    g'(u) = -2 om u/(1 + om^2 u^2). For the main om = 1/2 test, f(u) = int_{u0}^u f'(s) ds and
    g(u) = int_{u0}^u g'(s) ds (zero integration constants at u0 = 3/5); for the om = 0 round S^3
    baseline control, f(u) = u0 + int_{u0}^u 1 ds = u and g(u) = 0 so |X|^2 = 1.
  - Negative Einstein endomorphism M = -g^{-1} G; polynomial realizability tensor
    R_{ab}^c = (det M)(nabla_a P^c_b - nabla_b P^c_a) - (1/2)[(d_a det M) P^c_b - (d_b det M) P^c_a]
    with P = adj(M).

Pre-registered claims:
  P1 [exact]  At om = 1/2, f'(u)^2 + g'(u)^2 = 1 holds identically to jet degree D = 4.
  P2 [exact]  At om = 1/2, the induced 2-metric on every r-shell matches the round 2-sphere
              metric r^2 gamma_{S^2} (g_{uu} = r^2/(1-u^2), g_{uv} = 0,
              g_{vv} = 4 r^2 (1-u^2)/(1+v^2)^2) identically to jet degree D - 1 = 3.
  P3 [exact]  At om = 1/2, the shell-shift component g_{ru}(pt) = -306/2725 != 0 (non-orthogonal).
  P4 [exact]  At om = 1/2, M(pt) lies strictly in the convex branch U^+: tr M > 0, sigma_2(M) > 0,
              det M > 0 (~1.895141), and all 3 leading principal minors of M_cov = g M are > 0.
  P5 [exact]  At om = 1/2, the polynomial realizability tensor R_{ab}^c(g_om) vanishes identically
              at pt (0 / 27 nonzero components).
  P6 [exact]  At om = 1/2, M|_{TS^2_r} is not proportional to g|_{TS^2_r}:
              M_{uu}/g_{uu} != M_{vv}/g_{vv} at pt (non-umbilic / extrinsically non-round shells).
  C1 [control] Spherical baseline om = 0 with f(u) = u (unit round S^3 in E^4) restores
              orthogonality and umbilicity: g_{ru}(pt) = 0, M_{uu}/g_{uu} = M_{vv}/g_{vv} = 1,
              det M(pt) = 1, R_poly = 0.
  C2 [control] Adding a non-realizable cubic jet perturbation dr * du * dv + du^3 to g_{rr} of g_{1/2}
              produces nonzero components in R_{ab}^c at pt.
  C3 [control] Scaling g'(u) -> 2 g'(u) breaks both f'(u)^2 + g'(u)^2 = 1 and shell roundness
              g_{uu} = r^2/(1 - u^2).
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # merge note: sibling imports under python3 -I
import sys
from test_3001_item1_J_gradient import (
    Jet, Fr, D, det3, adj3, matmul, inv3, christoffel, ricci, is_zero_to_deg
)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def integrate_1d(jet, var_idx):
    """Integrate a 1D jet in variable var_idx (0=r, 1=u, 2=v) with zero constant term."""
    c = {}
    for (a0, a1, a2, k), val in jet.c.items():
        a = [a0, a1, a2]
        if a[var_idx] + 1 <= D:
            a[var_idx] += 1
            c[(a[0], a[1], a[2], k)] = val / Fr(a[var_idx])
    return Jet(c)


def evaluate_shell_metric(om, gp_scale=Fr(1), g00_pert=None, f_const=Fr(0)):
    r = Jet({(0, 0, 0, 0): Fr(3, 5), (1, 0, 0, 0): Fr(1)})
    u = Jet({(0, 0, 0, 0): Fr(3, 5), (0, 1, 0, 0): Fr(1)})
    v = Jet({(0, 0, 0, 0): Fr(1, 2), (0, 0, 1, 0): Fr(1)})

    denom_u = (1 + u * u * (om * om)).inv()
    fp = (1 - u * u * (om * om)) * denom_u
    gp = (u * (-2 * om * gp_scale)) * denom_u

    pyth_ok = is_zero_to_deg(fp * fp + gp * gp - 1, D)

    f_u = integrate_1d(fp, 1) + f_const
    g_u = integrate_1d(gp, 1)

    Z_r = (1 - r * r).sqrt()
    s_u = (1 - u * u).sqrt()
    denom_v = (1 + v * v).inv()
    cos_phi = (1 - v * v) * denom_v
    sin_phi = v * 2 * denom_v

    X = [
        r * s_u * cos_phi,
        r * s_u * sin_phi,
        r * f_u,
        Z_r + r * g_u,
    ]
    dX = [[X[alpha].d(i) for alpha in range(4)] for i in range(3)]
    g = [[sum((dX[i][alpha] * dX[j][alpha] for alpha in range(4)), Jet()) for j in range(3)] for i in range(3)]
    if g00_pert is not None:
        g[0][0] = g[0][0] + g00_pert

    g11_round = r * r * (1 - u * u).inv()
    g12_round = Jet()
    g22_round = r * r * (1 - u * u) * 4 * denom_v * denom_v
    shells_round = (
        is_zero_to_deg(g[1][1] - g11_round, D - 1)
        and is_zero_to_deg(g[1][2] - g12_round, D - 1)
        and is_zero_to_deg(g[2][2] - g22_round, D - 1)
    )

    gi = inv3(g)
    Gm = christoffel(g, gi)
    Rc = ricci(Gm)
    Rs = sum((gi[j][k] * Rc[j][k] for j in range(3) for k in range(3)), Jet())
    Gcov = [[Rc[i][j] - Rs * g[i][j] * Fr(1, 2) for j in range(3)] for i in range(3)]
    M = [[-sum((gi[a][c] * Gcov[c][b] for c in range(3)), Jet()) for b in range(3)] for a in range(3)]

    trM = M[0][0] + M[1][1] + M[2][2]
    M2 = matmul(M, M)
    s2M = (trM * trM - (M2[0][0] + M2[1][1] + M2[2][2])) * Fr(1, 2)
    dM = det3(M)

    P = adj3(M)
    nabP = [
        [
            [
                P[c][b].d(a) + sum((Gm[c][a][d] * P[d][b] - Gm[d][a][b] * P[c][d] for d in range(3)), Jet())
                for b in range(3)
            ]
            for c in range(3)
        ]
        for a in range(3)
    ]
    R_poly = [
        [
            [
                dM * (nabP[a][c][b] - nabP[b][c][a]) - (dM.d(a) * P[c][b] - dM.d(b) * P[c][a]) * Fr(1, 2)
                for c in range(3)
            ]
            for b in range(3)
        ]
        for a in range(3)
    ]
    nz_R = sum(1 for a in range(3) for b in range(3) for c in range(3) if R_poly[a][b][c].at(0) != 0)

    M_cov = matmul(g, M)
    Mc0 = [[M_cov[i][j].at(0) for j in range(3)] for i in range(3)]
    minor1 = Mc0[0][0]
    minor2 = Mc0[0][0] * Mc0[1][1] - Mc0[0][1] * Mc0[1][0]
    minor3 = (
        Mc0[0][0] * (Mc0[1][1] * Mc0[2][2] - Mc0[1][2] * Mc0[2][1])
        - Mc0[0][1] * (Mc0[1][0] * Mc0[2][2] - Mc0[1][2] * Mc0[2][0])
        + Mc0[0][2] * (Mc0[1][0] * Mc0[2][1] - Mc0[1][1] * Mc0[2][0])
    )

    return {
        "pyth_ok": pyth_ok,
        "shells_round": shells_round,
        "g_ru0": g[0][1].at(0),
        "trM0": trM.at(0),
        "s2M0": s2M.at(0),
        "detM0": dM.at(0),
        "minors_M_cov": (minor1, minor2, minor3),
        "nz_R": nz_R,
        "ratio_11": M_cov[1][1].at(0) / g[1][1].at(0),
        "ratio_22": M_cov[2][2].at(0) / g[2][2].at(0),
    }


if __name__ == "__main__":
    res = evaluate_shell_metric(Fr(1, 2))

    check(
        "P1: Pythagorean identity f'(u)^2 + g'(u)^2 = 1 holds to jet degree D=4 at om=1/2",
        res["pyth_ok"],
        f"zero_to_deg4={res['pyth_ok']}",
    )
    check(
        "P2: Induced r-shell 2-metric equals round 2-sphere metric r^2 gamma_{S^2} to jet degree 3",
        res["shells_round"],
        f"round_to_deg3={res['shells_round']}",
    )
    check(
        "P3: Shell-shift component g_{ru}(pt) is nonzero at om=1/2",
        res["g_ru0"] == Fr(-306, 2725),
        f"g_ru={res['g_ru0']}",
    )
    m1, m2, m3 = res["minors_M_cov"]
    in_Uplus = res["trM0"] > 0 and res["s2M0"] > 0 and res["detM0"] > 0 and m1 > 0 and m2 > 0 and m3 > 0
    check(
        "P4: M(pt) is strictly positive-definite (in U^+) at om=1/2",
        in_Uplus,
        f"trM={float(res['trM0']):.6f}, s2M={float(res['s2M0']):.6f}, detM={float(res['detM0']):.6f}, minors_pos={m1 > 0 and m2 > 0 and m3 > 0}",
    )
    check(
        "P5: Polynomial realizability tensor R_{ab}^c(g_{1/2}) vanishes at pt",
        res["nz_R"] == 0,
        f"nonzero_components={res['nz_R']}/27",
    )
    check(
        "P6: Shells are non-umbilic at om=1/2 (M_{uu}/g_{uu} != M_{vv}/g_{vv})",
        res["ratio_11"] != res["ratio_22"],
        f"M_uu/g_uu={float(res['ratio_11']):.6f}, M_vv/g_vv={float(res['ratio_22']):.6f}",
    )

    # C1 [control]: Round S^3 baseline om = 0 with f(u) = u (f_const = u0 = 3/5)
    res0 = evaluate_shell_metric(Fr(0), f_const=Fr(3, 5))
    check(
        "C1 [control]: Baseline om=0, f(u)=u (round S^3) gives g_{ru}=0, umbilical shells (ratio=1), det M=1, R_poly=0",
        res0["g_ru0"] == 0 and res0["ratio_11"] == Fr(1) and res0["ratio_22"] == Fr(1) and res0["detM0"] == Fr(1) and res0["nz_R"] == 0,
        f"g_ru={res0['g_ru0']}, ratios=({res0['ratio_11']}, {res0['ratio_22']}), detM={res0['detM0']}, nz_R={res0['nz_R']}/27",
    )

    # C2 [control]: Non-realizable cubic perturbation of g_{rr} produces nonzero R_poly at pt
    g_pert = Jet({(1, 1, 1, 0): Fr(1), (0, 3, 0, 0): Fr(1)})
    res_pert = evaluate_shell_metric(Fr(1, 2), g00_pert=g_pert)
    check(
        "C2 [control]: Cubic metric perturbation to g_{rr} breaks R_{ab}^c = 0 at pt",
        res_pert["nz_R"] > 0,
        f"nonzero_components={res_pert['nz_R']}/27",
    )

    # C3 [control]: Perturbed curve gp -> 2 gp breaks both Pythagorean identity and shell roundness
    res_bad_curve = evaluate_shell_metric(Fr(1, 2), gp_scale=Fr(2))
    check(
        "C3 [control]: Scaling g'(u) -> 2 g'(u) breaks f'^2 + g'^2 = 1 and shell roundness",
        (not res_bad_curve["pyth_ok"]) and (not res_bad_curve["shells_round"]),
        f"pyth_ok={res_bad_curve['pyth_ok']}, shells_round={res_bad_curve['shells_round']}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
