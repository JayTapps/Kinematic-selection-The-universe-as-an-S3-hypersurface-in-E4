#!/usr/bin/env python3
r"""test_3028_ext15_membrane_kss — Horizon membrane paradigm from W_1, KSS viscosity eta/s = 1/(4 pi), Flamm wall collar, Damour-Znajek 377 Ohm, and shear freeze-out at 1 nat.

Serves:
  - Canon §105.4 (STATUS_LEDGER row 156)
  - Cross-checks: W1, W3 Prop. 2.1–2.2 (STATUS_LEDGER row 113, §41.5), §84.1 P4
    (Isaacson TT corrugation flux), §40a / §47 / §49 (scale-blind 2-form Maxwell),
    §4.5B-C (closed-leaf TT viscoelasticity), Cor. 34k.2 & Rem. 34l.1, G1 Prop. 2.1c
  - Gemini notes Extension 15 (§4.13).

Conventions:
  - Lorentzian signature (-, +, +, +); Gaussian null coordinates (v, r, x, y)
    with 8 pi G = 1 in Part 1 jet algebra (restoring 8 pi G maps eta_n = 1/2,
    zeta_n = -1/2 to eta = +1/(16 pi G), zeta = -1/(16 pi G)).
  - Geometric units G = c = 1 in Parts 2–5 unless SI or G is written explicitly;
    KS wall relation G Lambda^2 = 6 pi, ell = 1/Lambda, M_end = 1/(4 G Lambda),
    T_max = Lambda/(2 pi).

Pre-registered claims:
  P1 [exact + numeric, tol 1e-8] Exact rational 4D Gaussian null 2-jet proof of
     Null Raychaudhuri and Damour-Navier-Stokes on a non-axisymmetric, time-
     dependent perturbed horizon (theta != 0, sig^2 > 0): solving the exact 2x2
     rational system from Raychaudhuri + DNS(x) yields eta_n = 1/2, zeta_n = -1/2,
     and overdetermined DNS(y) residual = 0; stretched-horizon Brown-York / W_1
     GHY limit at alpha_s = 1e-5 matches Sigma_H and t^A_B = (p_H - zeta theta) delta^A_B
     - 2 eta sig^A_B (tol 1e-8); derived eta/s = 1/(4 pi) and Isaacson TT flux
     coefficient 2 eta (1/2)^2 = 1/(32 pi G) (§84.1 P4).
  P2 [exact + numeric, tol 1e-6] Exact E^4 Flamm paraboloid stretched collar:
     exact rational tilt identity (dr/dZ)^2 / (1 + (dr/dZ)^2) = 1 - 2 M / r;
     at KS physical wall collar Z_s = ell = 1/Lambda (M_bh = 100), N_tilt = sqrt(f)
     (tol 1e-15), N_s/(M_end/M) = 1, T_loc/T_max = 1, and p_BY/p_H = 1 (tol 1e-6).
  P3 [numeric, tol 1e-9] Exact Kerr horizon membrane (a/M in {0.3, 0.7, 0.95}):
     4D finite-difference Christoffels of corotating Kerr metric match kappa and
     closed-form Hajicek slip 1-form Omega_phi(theta) (tol 1e-9); elementary
     antiderivative F(u) matches integrand (tol 1e-9); Simpson J_mem = M a
     (tol 2e-10) and Smarr relation 2 T_H S_H + 2 Omega_H J = M (tol 1e-15).
  P4 [numeric, tol 1e-10] Nonlinear teleological Raychaudhuri tidal heating
     (RK4 backward integration, sig0 = 0.15, tau_p = 2.0): theta(v) >= 0 globally
     with bulk/shear ratio |int zeta theta^2 A dv| / int 2 eta sig^2 A dv > 0.05,
     and T_H Delta S_H = int (2 eta sig^2 + zeta theta^2) A dv (rel tol 1e-10).
  P5 [numeric, tol 1e-7] Closed-leaf Kottler r_h & r_c horizon membranes up to
     Nariai seam P = 0 (M/M_Nar in {0.2, 0.8, 0.999}): roots satisfy f(r_h)=f(r_c)=0
     (tol 1e-13); finite-difference stretched-horizon Brown-York pressures
     p_BY(r_h + delta), p_BY(r_c - delta) (delta = 1e-8) match T_H s = kappa/(8 pi)
     (rel tol 1e-7); Simpson quadrature of W_1(S^3(a)) gives S_leaf/S_GH = 3 pi/2
     (tol 1e-13).
  P6 [numeric, tol 1e-7] Damour-Znajek EM membrane from scale-blind 2-form Maxwell
     & infalling-leaf regularity: at N = 1e-9, rel_err(E_par - n x B_par) < 1e-8,
     R_H = |E_par|/|J_H| = 4 pi (tol 1e-7; SI Z_0 = mu_0 c = 376.730313 Ohm,
     tol 1e-6), and Joule heating = S_Poynt^in = N^{-2} T_vv^EM (rel tol 1e-8).
  P7 [numeric, tol 1e-7] Iqbal-Liu Kubo TT viscosity, Schwarzschild absorption
     (l=0 & l=2), & horizonless closed-S^3 viscoelasticity: RK4 radial flow to
     r = 1e4 r_h yields eta_Kubo = 1/(16 pi G) and eta/s = 1/(4 pi) (tol 1e-7);
     Schwarzschild l=0 scalar gives sigma_abs/(A_H Sommerfeld) = 1 (tol 0.005,
     flux err < 1e-10) and l=2 RW TT gives |T_2|^2/[(4/225)(2Mw)^6 Sommerfeld] = 1
     (tol 0.05, flux err < 1e-6); horizonless closed S^3 TT modes (n=3,4,5) have
     lambda_1 = (n^4 - 3 n^2 - 6)/8 > 0, zero net Delta S/cycle (tol 1e-12), and
     |Im G_R(w)/w| < 1e-10 (eta_closed_leaf = 0).
  P8 [exact + numeric, tol 1e-3] KS hard-wall shear freeze-out at S = 1 nat
     (W3 Prop. 2.2) & Cor. 34k.2 KSS protection: directly from G Lambda^2 = 6 pi,
     k_ell = sqrt(ell(ell+1))/(2 G M) <= Lambda, M_end = 1/(4 G Lambda), and
     S = 4 pi G M^2: S_end = 1/24 nat, S_freeze(2) = 1 nat ((M/M_end)^2 = 24),
     M = T at S = 1/2 nat ((M/M_end)^2 = 12), S_freeze(1) = 1/3 nat ((M/M_end)^2 = 8);
     N_shear(0.5) = N_shear(0.999) = 0, N_shear(1.0) = 10, N_shear(1e6)/(12e6) -> 1
     (tol 1e-3); Knudsen number k_2/Lambda = 1 at S = 1 nat and < 1e-38 at S = 1e77;
     Cor. 34k.2 shift G_T/G = 1 - eps_rho^2/8 + O(eps_rho^3) (rel tol 1e-3) cancels
     identically in eta_T/s_T = 1/(4 pi) (tol 1e-15).

Controls (must violate the claimed identity/bound):
  C1 [control] Perturbing (eta_n, zeta_n) to (1/2, +1/2) or (3/5, -1/2) produces
     nonzero exact 4D jet Raychaudhuri and DNS residuals; evaluating Brown-York
     off-horizon (alpha_s = 0.5) breaks the near-horizon membrane relation (err > 0.1).
  C2 [control] Dropping bulk viscosity (zeta = 0) or flipping its sign
     (zeta = +1/(16 pi G)) in nonlinear teleological tidal heating violates
     T_H Delta S_H = int (2 eta sig^2 + zeta theta^2) A dv by > 5% and > 10%.
  C3 [control] Off-horizon EM membrane (N = 0.5) violates E_par = n x B_par and
     R_H = 4 pi; reversing to an outgoing wave A_A(u, r) gives E_par = -n x B_par
     and negative ingoing Poynting flux (S_Poynt^in < 0).
  C4 [control] Outgoing horizon BC in Iqbal-Liu (chi(r_h+) = -1/(16 pi G)) flows
     to eta_Kubo = -1/(16 pi G) < 0, and perturbed chi(r_h+) = 1.2/(16 pi G)
     excites a large 1/f pole in |d chi/dr| near r_h; adding damping gamma = 0.2
     to a closed-S^3 oscillator yields -Im G_R/w = 2 gamma/w_n^4 > 0.
  C5 [control] Below freeze-out (S = 0.5 nat), Kn = k_2/Lambda = sqrt(2) > 1 and
     N_shear = 0; 5D Gauss-Bonnet lambda_GB = 0.05 violates KSS (eta/s = 0.8/(4 pi)),
     and unequal G_kin != G_ent (10% mismatch) breaks eta_T/s_T = 1/(4 pi).
"""

import cmath
from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# =============================================================================
# PART 1: EXACT RATIONAL 4D JET PROOF OF DAMOUR-NAVIER-STOKES, RAYCHAUDHURI,
#         STRETCHED-HORIZON BROWN-YORK (W_1 GHY), & ISAACSON TT FLUX IDENTITY
# =============================================================================

def part1_exact_rational_dns_and_by():
    print("=== Part 1: Exact Rational 4D Jet Proof: DNS, Raychaudhuri, W_1 GHY, & Isaacson TT ===")

    def j_const(c):
        return (Fr(c), [Fr(0)] * 4, [[Fr(0)] * 4 for _ in range(4)])

    def j_add(a, b):
        return (
            a[0] + b[0],
            [a[1][i] + b[1][i] for i in range(4)],
            [[a[2][i][j] + b[2][i][j] for j in range(4)] for i in range(4)],
        )

    def j_mul(a, b):
        v = a[0] * b[0]
        d = [a[1][i] * b[0] + a[0] * b[1][i] for i in range(4)]
        dd = [
            [
                a[2][i][j] * b[0]
                + a[1][i] * b[1][j]
                + a[1][j] * b[1][i]
                + a[0] * b[2][i][j]
                for j in range(4)
            ]
            for i in range(4)
        ]
        return (v, d, dd)

    def j_scale(c, a):
        c = Fr(c)
        return (c * a[0], [c * x for x in a[1]], [[c * x for x in row] for row in a[2]])

    def j_coord(idx):
        d = [Fr(0)] * 4
        d[idx] = Fr(1)
        return (Fr(0), d, [[Fr(0)] * 4 for _ in range(4)])

    def j_poly(val, d, dd_upper=None):
        dd = [[Fr(0)] * 4 for _ in range(4)]
        if dd_upper:
            for (i, j), c in dd_upper.items():
                dd[i][j] = Fr(c)
                dd[j][i] = Fr(c)
        return (Fr(val), [Fr(x) for x in d], dd)

    def mat_inv_exact(M):
        n = len(M)
        A = [row[:] + [Fr(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
        for col in range(n):
            piv = next(r for r in range(col, n) if A[r][col] != 0)
            A[col], A[piv] = A[piv], A[col]
            f = A[col][col]
            A[col] = [x / f for x in A[col]]
            for r in range(n):
                if r != col and A[r][col] != 0:
                    c = A[r][col]
                    A[r] = [A[r][k] - c * A[col][k] for k in range(2 * n)]
        return [row[n:] for row in A]

    r_j = j_coord(1)
    r2_j = j_mul(r_j, r_j)

    kap = j_poly(Fr(3, 5), [Fr(2, 7), 0, Fr(-1, 3), Fr(4, 9)], {(0, 2): Fr(1, 2), (2, 3): Fr(-1, 4)})
    om2 = j_poly(Fr(5, 6), [Fr(-3, 4), 0, Fr(2, 5), Fr(1, 7)], {(0, 3): Fr(1, 3)})
    om3 = j_poly(Fr(-2, 3), [Fr(1, 5), 0, Fr(-4, 7), Fr(3, 8)], {(2, 2): Fr(1, 5)})
    g22 = j_poly(
        Fr(4, 3),
        [Fr(1, 2), 0, Fr(2, 5), Fr(-1, 4)],
        {(0, 0): Fr(3, 7), (0, 2): Fr(1, 6), (0, 3): Fr(-1, 5), (2, 2): Fr(1, 3), (2, 3): Fr(1, 4), (3, 3): Fr(-2, 5)},
    )
    g23 = j_poly(
        Fr(1, 5),
        [Fr(-2, 3), 0, Fr(1, 4), Fr(3, 7)],
        {(0, 0): Fr(-1, 4), (0, 2): Fr(2, 9), (0, 3): Fr(1, 8), (2, 2): Fr(-1, 6), (2, 3): Fr(2, 5), (3, 3): Fr(1, 7)},
    )
    g33 = j_poly(
        Fr(7, 4),
        [Fr(3, 5), 0, Fr(-1, 3), Fr(2, 9)],
        {(0, 0): Fr(2, 5), (0, 2): Fr(-1, 7), (0, 3): Fr(3, 10), (2, 2): Fr(2, 7), (2, 3): Fr(-1, 3), (3, 3): Fr(1, 2)},
    )
    q22 = j_poly(Fr(2, 5), [Fr(1, 3), 0, Fr(-1, 2), Fr(1, 4)])
    q23 = j_poly(Fr(-1, 4), [Fr(2, 7), 0, Fr(1, 5), Fr(-1, 3)])
    q33 = j_poly(Fr(3, 7), [Fr(-1, 6), 0, Fr(2, 3), Fr(1, 5)])
    s22, s23, s33 = j_const(Fr(5, 3)), j_const(Fr(-2, 7)), j_const(Fr(4, 5))
    alpha2, beta2_2, beta2_3 = j_const(Fr(7, 11)), j_const(Fr(-3, 5)), j_const(Fr(2, 9))

    z = j_const(0)
    g = [[z] * 4 for _ in range(4)]
    g[0][0] = j_add(j_scale(-2, j_mul(kap, r_j)), j_mul(alpha2, r2_j))
    g[0][1] = g[1][0] = j_const(1)
    g[0][2] = g[2][0] = j_add(j_scale(2, j_mul(om2, r_j)), j_scale(2, j_mul(beta2_2, r2_j)))
    g[0][3] = g[3][0] = j_add(j_scale(2, j_mul(om3, r_j)), j_scale(2, j_mul(beta2_3, r2_j)))
    g[2][2] = j_add(g22, j_add(j_mul(q22, r_j), j_scale(Fr(1, 2), j_mul(s22, r2_j))))
    g[2][3] = g[3][2] = j_add(g23, j_add(j_mul(q23, r_j), j_scale(Fr(1, 2), j_mul(s23, r2_j))))
    g[3][3] = j_add(g33, j_add(j_mul(q33, r_j), j_scale(Fr(1, 2), j_mul(s33, r2_j))))

    g0 = [[g[i][j][0] for j in range(4)] for i in range(4)]
    ginv0 = mat_inv_exact(g0)
    dg = [[[g[i][j][1][k] for j in range(4)] for i in range(4)] for k in range(4)]
    ddg = [[[[g[i][j][2][k][l] for j in range(4)] for i in range(4)] for l in range(4)] for k in range(4)]

    dginv = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(4)]
    for k in range(4):
        for a in range(4):
            for b in range(4):
                dginv[k][a][b] = -sum(ginv0[a][m] * dg[k][m][n] * ginv0[n][b] for m in range(4) for n in range(4))

    Gam = [[[Fr(0)] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                Gam[a][b][c] = sum(ginv0[a][m] * (dg[b][m][c] + dg[c][m][b] - dg[m][b][c]) for m in range(4)) / 2

    dGam = [[[[Fr(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for s_idx in range(4):
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    val = Fr(0)
                    for m in range(4):
                        val += dginv[s_idx][a][m] * (dg[b][m][c] + dg[c][m][b] - dg[m][b][c])
                        val += ginv0[a][m] * (ddg[s_idx][b][m][c] + ddg[s_idx][c][m][b] - ddg[s_idx][m][b][c])
                    dGam[s_idx][a][b][c] = val / 2

    Ric = [[Fr(0)] * 4 for _ in range(4)]
    for b in range(4):
        for d_idx in range(4):
            val = Fr(0)
            for a in range(4):
                val += dGam[a][a][b][d_idx] - dGam[d_idx][a][b][a]
                for e in range(4):
                    val += Gam[a][a][e] * Gam[e][b][d_idx] - Gam[a][d_idx][e] * Gam[e][b][a]
            Ric[b][d_idx] = val

    gam = [[g0[2][2], g0[2][3]], [g0[3][2], g0[3][3]]]
    det_gam = gam[0][0] * gam[1][1] - gam[0][1] * gam[1][0]
    gam_inv = [[gam[1][1] / det_gam, -gam[0][1] / det_gam], [-gam[1][0] / det_gam, gam[0][0] / det_gam]]
    dg2 = [[[dg[k][2 + a][2 + b] for b in range(2)] for a in range(2)] for k in range(4)]
    ddg2 = [[[[ddg[k][l][2 + a][2 + b] for b in range(2)] for a in range(2)] for l in range(4)] for k in range(4)]

    dgam_inv = [[[Fr(0)] * 2 for _ in range(2)] for _ in range(4)]
    for k in range(4):
        for a in range(2):
            for b in range(2):
                dgam_inv[k][a][b] = -sum(gam_inv[a][m] * dg2[k][m][n] * gam_inv[n][b] for m in range(2) for n in range(2))

    Gam2 = [[[Fr(0)] * 2 for _ in range(2)] for _ in range(2)]
    for c in range(2):
        for a in range(2):
            for b in range(2):
                Gam2[c][a][b] = sum(gam_inv[c][m] * (dg2[2 + a][m][b] + dg2[2 + b][m][a] - dg2[2 + m][a][b]) for m in range(2)) / 2

    K2 = [[dg2[0][a][b] / 2 for b in range(2)] for a in range(2)]
    dK2 = [[[ddg2[k][0][a][b] / 2 for b in range(2)] for a in range(2)] for k in range(4)]
    theta = sum(gam_inv[a][b] * K2[a][b] for a in range(2) for b in range(2))
    dtheta = [sum(dgam_inv[k][a][b] * K2[a][b] + gam_inv[a][b] * dK2[k][a][b] for a in range(2) for b in range(2)) for k in range(4)]
    sig = [[K2[a][b] - theta * gam[a][b] / 2 for b in range(2)] for a in range(2)]
    dsig = [[[dK2[k][a][b] - (dtheta[k] * gam[a][b] + theta * dg2[k][a][b]) / 2 for b in range(2)] for a in range(2)] for k in range(4)]
    sig2 = sum(
        gam_inv[a][c] * gam_inv[b][d] * sig[a][b] * sig[c][d]
        for a in range(2) for b in range(2) for c in range(2) for d in range(2)
    )

    div_sig = [Fr(0), Fr(0)]
    for a in range(2):
        val = Fr(0)
        for b in range(2):
            for c in range(2):
                cov = dsig[2 + c][a][b] - sum(Gam2[m][c][a] * sig[m][b] + Gam2[m][c][b] * sig[a][m] for m in range(2))
                val += gam_inv[b][c] * cov
        div_sig[a] = val

    Sigma_H = -theta
    dSigma_v = -dtheta[0]
    p_H = kap[0]
    dp_H = [kap[1][2], kap[1][3]]
    pi_A = [om2[0], om3[0]]
    dpi_v = [om2[1][0], om3[1][0]]

    # Solve the 2x2 exact rational system (Raychaudhuri + DNS_x) directly for (eta_n, zeta_n):
    #   (2 sig2) * eta_n + (theta^2) * zeta_n = (dSigma_v + theta*Sigma_H) + p_H*theta - Ric[0][0]
    #   (2 div_sig[0]) * eta_n + dtheta[2] * zeta_n = (dpi_v[0] + theta*pi_A[0]) + dp_H[0] + Ric[0][2]
    a11, a12 = Fr(2) * sig2, theta * theta
    b1 = (dSigma_v + theta * Sigma_H) + p_H * theta - Ric[0][0]
    a21, a22 = Fr(2) * div_sig[0], dtheta[2]
    b2 = (dpi_v[0] + theta * pi_A[0]) + dp_H[0] + Ric[0][2]
    det2 = a11 * a22 - a12 * a21
    eta_n = (b1 * a22 - b2 * a12) / det2
    zeta_n = (a11 * b2 - a21 * b1) / det2

    def ray_and_dns_res(en, zn):
        ray_r = (dSigma_v + theta * Sigma_H) + p_H * theta - 2 * en * sig2 - zn * theta * theta - Ric[0][0]
        dns_r = [
            (dpi_v[a] + theta * pi_A[a]) + dp_H[a] - 2 * en * div_sig[a] - zn * dtheta[2 + a] + Ric[0][2 + a]
            for a in range(2)
        ]
        return ray_r, dns_r

    ray_res, dns_res = ray_and_dns_res(eta_n, zeta_n)

    # Stretched-horizon Brown-York / KS W_1 GHY boundary stress tensor as alpha_s -> 0+
    def eval_gnc_at(eps):
        gv = [[0.0] * 4 for _ in range(4)]
        gv[0][0] = -2.0 * float(kap[0]) * eps + float(alpha2[0]) * eps * eps
        gv[0][1] = gv[1][0] = 1.0
        gv[0][2] = gv[2][0] = 2.0 * float(om2[0]) * eps + 2.0 * float(beta2_2[0]) * eps * eps
        gv[0][3] = gv[3][0] = 2.0 * float(om3[0]) * eps + 2.0 * float(beta2_3[0]) * eps * eps
        gv[2][2] = float(g22[0]) + float(q22[0]) * eps + 0.5 * float(s22[0]) * eps * eps
        gv[2][3] = gv[3][2] = float(g23[0]) + float(q23[0]) * eps + 0.5 * float(s23[0]) * eps * eps
        gv[3][3] = float(g33[0]) + float(q33[0]) * eps + 0.5 * float(s33[0]) * eps * eps
        dgv = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]
        for k in (0, 2, 3):
            dgv[k][0][0] = -2.0 * float(kap[1][k]) * eps
            dgv[k][0][2] = dgv[k][2][0] = 2.0 * float(om2[1][k]) * eps
            dgv[k][0][3] = dgv[k][3][0] = 2.0 * float(om3[1][k]) * eps
            dgv[k][2][2] = float(g22[1][k]) + float(q22[1][k]) * eps
            dgv[k][2][3] = dgv[k][3][2] = float(g23[1][k]) + float(q23[1][k]) * eps
            dgv[k][3][3] = float(g33[1][k]) + float(q33[1][k]) * eps
        dgv[1][0][0] = -2.0 * float(kap[0]) + 2.0 * float(alpha2[0]) * eps
        dgv[1][0][2] = dgv[1][2][0] = 2.0 * float(om2[0]) + 4.0 * float(beta2_2[0]) * eps
        dgv[1][0][3] = dgv[1][3][0] = 2.0 * float(om3[0]) + 4.0 * float(beta2_3[0]) * eps
        dgv[1][2][2] = float(q22[0]) + float(s22[0]) * eps
        dgv[1][2][3] = dgv[1][3][2] = float(q23[0]) + float(s23[0]) * eps
        dgv[1][3][3] = float(q33[0]) + float(s33[0]) * eps
        return gv, dgv

    def inv_f(M):
        n = len(M)
        A = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(M)]
        for col in range(n):
            piv = max(range(col, n), key=lambda r: abs(A[r][col]))
            A[col], A[piv] = A[piv], A[col]
            f = A[col][col]
            A[col] = [x / f for x in A[col]]
            for r in range(n):
                if r != col:
                    c = A[r][col]
                    A[r] = [A[r][k] - c * A[col][k] for k in range(2 * n)]
        return [row[n:] for row in A]

    sig_mix = [[float(sum(gam_inv[a][c] * sig[c][b] for c in range(2))) for b in range(2)] for a in range(2)]

    def brown_york_errors(alpha_s):
        eps = (alpha_s * alpha_s) / (2.0 * float(kap[0]))
        gv, dgv = eval_gnc_at(eps)
        ginv = inv_f(gv)
        idx3 = [0, 2, 3]
        Nr = 1.0 / math.sqrt(ginv[1][1])
        h3 = [[gv[i][j] for j in idx3] for i in idx3]
        h3_inv = inv_f(h3)
        K3 = [[0.0] * 3 for _ in range(3)]
        for ia, a in enumerate(idx3):
            for ib, b in enumerate(idx3):
                gam1_ab = 0.5 * sum(ginv[1][m] * (dgv[a][m][b] + dgv[b][m][a] - dgv[m][a][b]) for m in range(4))
                ddS_ab = -float(kap[1][0]) * eps if (a == 0 and b == 0) else 0.0
                K3[ia][ib] = (ddS_ab - gam1_ab) * Nr
        K_mix = [[sum(h3_inv[i][c] * K3[c][j] for c in range(3)) for j in range(3)] for i in range(3)]
        trK = sum(K_mix[i][i] for i in range(3))
        t_mix = [[alpha_s * ((trK if i == j else 0.0) - K_mix[i][j]) for j in range(3)] for i in range(3)]
        err_Sig = abs(-t_mix[0][0] - float(Sigma_H))
        err_tAB = 0.0
        for a in range(2):
            for b in range(2):
                target = (float(p_H) - float(zeta_n) * float(theta)) * (1.0 if a == b else 0.0) - 2.0 * float(eta_n) * sig_mix[a][b]
                err_tAB = max(err_tAB, abs(t_mix[1 + a][1 + b] - target))
        return err_Sig, err_tAB

    err_Sigma, max_err_tAB = brown_york_errors(1e-5)
    # Restore 8*pi*G: eta = eta_n / (8 pi G), s = 1/(4 G) => eta/s = (eta_n / 2) / pi; Isaacson: 2 * (eta_n / 8) * (1/2)^2
    eta_over_s_pi = eta_n / Fr(2)
    isaacson_piG = Fr(2) * (eta_n / Fr(8)) * (Fr(1, 2) ** 2)

    p1_ok = (
        theta != 0
        and sig2 > 0
        and eta_n == Fr(1, 2)
        and zeta_n == Fr(-1, 2)
        and ray_res == 0
        and dns_res == [0, 0]
        and err_Sigma < 1e-8
        and max_err_tAB < 1e-8
        and eta_over_s_pi == Fr(1, 4)
        and isaacson_piG == Fr(1, 32)
    )
    check(
        "P1 Exact 4D jet Raychaudhuri & DNS (eta_n=1/2, zeta_n=-1/2), W_1 BY limit, KSS 1/(4pi) & Isaacson",
        p1_ok,
        f"eta_n={eta_n}, zeta_n={zeta_n}, ray_res={ray_res}, dns_res={dns_res}, "
        f"BY_err=({err_Sigma:.2e}, {max_err_tAB:.2e}), eta/s=({eta_over_s_pi})/pi, Isaacson=({isaacson_piG})/(pi G)",
    )

    # C1 [control]: Perturbed (eta_n, zeta_n) break exact 4D jet Raychaudhuri/DNS; off-horizon alpha_s=0.5 breaks BY
    ray_bad_z, dns_bad_z = ray_and_dns_res(Fr(1, 2), Fr(1, 2))
    ray_bad_e, dns_bad_e = ray_and_dns_res(Fr(3, 5), Fr(-1, 2))
    off_sig_err, off_tAB_err = brown_york_errors(0.5)
    c1_ok = (
        ray_bad_z != 0
        and any(x != 0 for x in dns_bad_z)
        and ray_bad_e != 0
        and any(x != 0 for x in dns_bad_e)
        and max(off_sig_err, off_tAB_err) > 0.1
    )
    check(
        "C1 [control] Perturbed (eta, zeta) break 4D jet DNS/Raychaudhuri; off-horizon alpha_s=0.5 breaks BY",
        c1_ok,
        f"zeta=+1/2 ray_res={ray_bad_z}, eta=3/5 ray_res={ray_bad_e}, off-horizon BY max_err={max(off_sig_err, off_tAB_err):.4f}",
    )


# =============================================================================
# PART 2: FLAMM STRETCHED COLLAR, EXACT KERR MEMBRANE, TELEOLOGICAL HEATING,
#         & CLOSED-LEAF KOTTLER / COSMOLOGICAL HORIZON MEMBRANES
# =============================================================================

def part2_flamm_kerr_teleological_kottler():
    print("\n=== Part 2: Flamm Collar, Exact Kerr Membrane, Teleological Heating, & Kottler Seam ===")

    # P2: Flamm paraboloid exact rational tilt identity & physical wall collar Z_s = ell = 1/Lambda
    M_ex, Z_ex = Fr(7, 3), Fr(5, 11)
    r_ex = 2 * M_ex + Z_ex * Z_ex / (8 * M_ex)
    drdZ_ex = Z_ex / (4 * M_ex)
    flamm_exact_ok = (drdZ_ex * drdZ_ex) / (1 + drdZ_ex * drdZ_ex) == 1 - 2 * M_ex / r_ex

    Lam = math.sqrt(6.0 * math.pi)
    ell = 1.0 / Lam
    M_end = 1.0 / (4.0 * Lam)
    M_bh = 100.0
    kap = 1.0 / (4.0 * M_bh)
    T_H = kap / (2.0 * math.pi)
    T_max = Lam / (2.0 * math.pi)
    Z_s = ell
    dr_s_excess = Z_s * Z_s / (8.0 * M_bh)
    r_s = 2.0 * M_bh + dr_s_excess
    dr_dZ = Z_s / (4.0 * M_bh)
    N_tilt = dr_dZ / math.sqrt(1.0 + dr_dZ * dr_dZ)
    N_schw = math.sqrt(dr_s_excess / r_s)
    T_loc = T_H / N_tilt
    f_s = dr_s_excess / r_s
    p_by = (M_bh / (r_s * r_s) + f_s / r_s) / (8.0 * math.pi)
    p_H = kap / (8.0 * math.pi)
    p2_ok = (
        flamm_exact_ok
        and abs(N_tilt - N_schw) < 1e-15
        and abs(N_tilt / (M_end / M_bh) - 1.0) < 1e-6
        and abs(T_loc / T_max - 1.0) < 1e-6
        and abs(p_by / p_H - 1.0) < 1e-6
    )
    check(
        "P2 Flamm collar Z_s=1/Lambda: exact tilt identity, N_s=M_end/M, T_loc=T_max, p_BY=p_H",
        p2_ok,
        f"tilt_err={abs(N_tilt - N_schw):.2e}, N_s/(M_end/M)={N_tilt / (M_end / M_bh):.8f}, "
        f"T_loc/T_max={T_loc / T_max:.8f}, p_BY/p_H={p_by / p_H:.8f}",
    )

    # P3: Exact Kerr horizon membrane (a/M in {0.3, 0.7, 0.95})
    def kerr_corot_metric(r, th, M, a):
        rp = M + math.sqrt(M * M - a * a)
        OmH = a / (2.0 * M * rp)
        Sig = r * r + a * a * math.cos(th) ** 2
        Del = r * r - 2.0 * M * r + a * a
        s2 = math.sin(th) ** 2
        g_vv0 = -(1.0 - 2.0 * M * r / Sig)
        g_vr0 = 1.0
        g_vp0 = -2.0 * M * a * r * s2 / Sig
        g_rp0 = -a * s2
        g_tt0 = Sig
        g_pp0 = ((r * r + a * a) ** 2 - a * a * Del * s2) * s2 / Sig
        g = [[0.0] * 4 for _ in range(4)]
        g[0][0] = g_vv0 + 2.0 * OmH * g_vp0 + OmH * OmH * g_pp0
        g[0][1] = g[1][0] = g_vr0 + OmH * g_rp0
        g[0][3] = g[3][0] = g_vp0 + OmH * g_pp0
        g[1][3] = g[3][1] = g_rp0
        g[2][2] = g_tt0
        g[3][3] = g_pp0
        return g

    def inv4(Mat):
        A = [row[:] + [1.0 if i == j else 0.0 for j in range(4)] for i, row in enumerate(Mat)]
        for col in range(4):
            piv = max(range(col, 4), key=lambda r: abs(A[r][col]))
            A[col], A[piv] = A[piv], A[col]
            f = A[col][col]
            A[col] = [x / f for x in A[col]]
            for r in range(4):
                if r != col:
                    c = A[r][col]
                    A[r] = [A[r][k] - c * A[col][k] for k in range(8)]
        return [row[4:] for row in A]

    max_kap_err = max_om_err = max_ad_err = max_J_err = max_smarr_err = 0.0
    for spin in (0.3, 0.7, 0.95):
        M = 1.0
        a = spin * M
        rp = M + math.sqrt(M * M - a * a)
        kap_k = (rp - M) / (2.0 * M * rp)
        OmH = a / (2.0 * M * rp)
        S_H = 2.0 * math.pi * M * rp
        T_k = kap_k / (2.0 * math.pi)

        N_th = 400
        dth = math.pi / N_th
        J_num = 0.0
        for i in range(1, N_th):
            th = i * dth
            w = (4.0 if i % 2 == 1 else 2.0) * dth / 3.0
            g = kerr_corot_metric(rp, th, M, a)
            ginv = inv4(g)
            h = 1e-6
            dg_r = [[(kerr_corot_metric(rp + h, th, M, a)[p][q] - kerr_corot_metric(rp - h, th, M, a)[p][q]) / (2 * h) for q in range(4)] for p in range(4)]
            dg_t = [[(kerr_corot_metric(rp, th + h, M, a)[p][q] - kerr_corot_metric(rp, th - h, M, a)[p][q]) / (2 * h) for q in range(4)] for p in range(4)]
            dg = [[[0.0] * 4 for _ in range(4)], dg_r, dg_t, [[0.0] * 4 for _ in range(4)]]
            Gam0_00 = 0.5 * sum(ginv[0][m] * (2 * dg[0][m][0] - dg[m][0][0]) for m in range(4))
            Gam0_30 = 0.5 * sum(ginv[0][m] * (dg[3][m][0] + dg[0][m][3] - dg[m][3][0]) for m in range(4))
            Gam1_30 = 0.5 * sum(ginv[1][m] * (dg[3][m][0] + dg[0][m][3] - dg[m][3][0]) for m in range(4))
            max_kap_err = max(max_kap_err, abs(Gam0_00 - kap_k))
            n_cov = [-1.0, ginv[0][0] / (2.0 * ginv[0][1]), 0.0, 0.0]
            om_num = n_cov[0] * Gam0_30 + n_cov[1] * Gam1_30

            Sig = rp * rp + a * a * math.cos(th) ** 2
            om_exact = a * (math.sin(th) ** 2) * (M * (rp * rp - a * a * math.cos(th) ** 2) + rp * Sig) / (Sig * Sig)
            max_om_err = max(max_om_err, abs(om_num - om_exact))

            u = math.cos(th)
            du = 1e-6
            F_ad = lambda uu: uu / rp + M * uu * (1.0 - uu * uu) / (rp * rp + a * a * uu * uu)
            dF = (F_ad(u + du) - F_ad(u - du)) / (2.0 * du)
            integrand_u = (1.0 - u * u) * (M * (rp * rp - a * a * u * u) + rp * (rp * rp + a * a * u * u)) / ((rp * rp + a * a * u * u) ** 2)
            max_ad_err = max(max_ad_err, abs(dF - integrand_u))

            sqrt_gam = 2.0 * M * rp * math.sin(th)
            J_num += w * (2.0 * math.pi) * sqrt_gam * (om_exact / (8.0 * math.pi))

        J_exact = (2.0 * math.pi) * (2.0 * M * rp) * (a / (8.0 * math.pi)) * (2.0 / rp)
        max_J_err = max(max_J_err, abs(J_num - M * a), abs(J_exact - M * a))
        max_smarr_err = max(max_smarr_err, abs(2.0 * T_k * S_H + 2.0 * OmH * J_exact - M))

    p3_ok = max_kap_err < 1e-9 and max_om_err < 1e-9 and max_ad_err < 1e-9 and max_J_err < 2e-10 and max_smarr_err < 1e-15
    check(
        "P3 Kerr horizon membrane (a/M=0.3, 0.7, 0.95): kappa, Hajicek Omega_phi, J_mem=Ma, Smarr",
        p3_ok,
        f"kap_err={max_kap_err:.2e}, Om_err={max_om_err:.2e}, ad_err={max_ad_err:.2e}, "
        f"J_err={max_J_err:.2e}, Smarr_err={max_smarr_err:.2e}",
    )

    # P4: Nonlinear teleological Raychaudhuri tidal heating (isolating BOTH eta & zeta < 0)
    kap_t = 0.25
    T_t = kap_t / (2.0 * math.pi)
    eta_t = 1.0 / (16.0 * math.pi)
    zeta_t = -1.0 / (16.0 * math.pi)
    sig0 = 0.15
    tau_p = 2.0
    Vmax = 100.0
    N_v = 10000
    dv = (2.0 * Vmax) / N_v
    vs = [-Vmax + i * dv for i in range(N_v + 1)]
    sig2_fn = lambda v: (sig0 * math.exp(-0.5 * (v / tau_p) ** 2)) ** 2

    th_arr = [0.0] * (N_v + 1)
    lnA_arr = [0.0] * (N_v + 1)
    th_cur, lnA_cur = 0.0, 0.0
    rhs = lambda v, th: kap_t * th - 0.5 * th * th - sig2_fn(v)
    for i in range(N_v, 0, -1):
        v = vs[i]
        h = -dv
        k1_t, k1_a = rhs(v, th_cur), th_cur
        k2_t, k2_a = rhs(v + 0.5 * h, th_cur + 0.5 * h * k1_t), th_cur + 0.5 * h * k1_t
        k3_t, k3_a = rhs(v + 0.5 * h, th_cur + 0.5 * h * k2_t), th_cur + 0.5 * h * k2_t
        k4_t, k4_a = rhs(v + h, th_cur + h * k3_t), th_cur + h * k3_t
        th_cur += (h / 6.0) * (k1_t + 2 * k2_t + 2 * k3_t + k4_t)
        lnA_cur += (h / 6.0) * (k1_a + 2 * k2_a + 2 * k3_a + k4_a)
        th_arr[i - 1] = th_cur
        lnA_arr[i - 1] = lnA_cur

    A0 = 16.0 * math.pi
    lnA_shift = lnA_arr[0]
    A_arr = [A0 * math.exp(x - lnA_shift) for x in lnA_arr]
    dS_H = (A_arr[-1] - A_arr[0]) / 4.0
    lhs_heat = T_t * dS_H
    rhs_shear = rhs_bulk = 0.0
    for i in range(N_v + 1):
        w = (1.0 if (i == 0 or i == N_v) else (4.0 if i % 2 == 1 else 2.0)) * dv / 3.0
        rhs_shear += w * (2.0 * eta_t * sig2_fn(vs[i]) * A_arr[i])
        rhs_bulk += w * (zeta_t * (th_arr[i] ** 2) * A_arr[i])
    rhs_total = rhs_shear + rhs_bulk
    rel_err_heat = abs(lhs_heat - rhs_total) / lhs_heat
    bulk_ratio = abs(rhs_bulk) / rhs_shear

    p4_ok = min(th_arr) >= -1e-15 and max(th_arr) > 0.02 and bulk_ratio > 0.05 and rel_err_heat < 1e-10
    check(
        "P4 Nonlinear teleological tidal heating T_H Delta S_H = int(2 eta sig^2 + zeta theta^2) A dv",
        p4_ok,
        f"T_H dS={lhs_heat:.8f}, shear={rhs_shear:.8f}, bulk={rhs_bulk:.8f} ({100 * bulk_ratio:.2f}%), rel_err={rel_err_heat:.2e}",
    )

    # C2 [control]: Dropping zeta=0 or flipping zeta=+1/(16 pi G) violates teleological heating balance
    err_zeta0 = abs(lhs_heat - rhs_shear) / lhs_heat
    err_zetapos = abs(lhs_heat - (rhs_shear - rhs_bulk)) / lhs_heat
    check(
        "C2 [control] Setting zeta=0 or zeta=+1/(16 pi G) violates teleological tidal heating balance",
        err_zeta0 > 0.05 and err_zetapos > 0.10,
        f"rel_err(zeta=0)={100 * err_zeta0:.2f}% > 5%, rel_err(zeta=+1/16pi)={100 * err_zetapos:.2f}% > 10%",
    )

    # P5: Closed-leaf Kottler r_h & r_c stretched-horizon Brown-York pressures up to Nariai seam P=0 + S_leaf/S_GH
    a_leaf = 10.0
    M_nar = a_leaf / (3.0 * math.sqrt(3.0))
    max_root_err = 0.0
    max_pby_rel = 0.0
    kaps_ok = True
    kap_h = kap_c = 0.0
    for frac in (0.2, 0.8, 0.999):
        M_k = frac * M_nar
        cosphi = -3.0 * math.sqrt(3.0) * M_k / a_leaf
        phi = math.acos(max(-1.0, min(1.0, cosphi)))
        r_c = (2.0 * a_leaf / math.sqrt(3.0)) * math.cos(phi / 3.0)
        r_h = (2.0 * a_leaf / math.sqrt(3.0)) * math.cos((phi - 2.0 * math.pi) / 3.0)
        f_fn = lambda r: 1.0 - 2.0 * M_k / r - (r * r) / (a_leaf * a_leaf)
        fp_fn = lambda r: 2.0 * M_k / (r * r) - 2.0 * r / (a_leaf * a_leaf)
        max_root_err = max(max_root_err, abs(f_fn(r_h)), abs(f_fn(r_c)))
        kap_h = +0.5 * fp_fn(r_h)
        kap_c = -0.5 * fp_fn(r_c)
        kaps_ok = kaps_ok and (kap_h > 0.0 and kap_c > 0.0)
        # Stretched-horizon Brown-York pressure p_BY(r) = (1/(8 pi)) (|f'(r)|/2 + f(r)/r) at r_h + delta, r_c - delta:
        delta = 1e-9
        hd = 1e-4
        fp_h_fd = (-f_fn(r_h + delta + 2 * hd) + 8 * f_fn(r_h + delta + hd) - 8 * f_fn(r_h + delta - hd) + f_fn(r_h + delta - 2 * hd)) / (12.0 * hd)
        fp_c_fd = (-f_fn(r_c - delta + 2 * hd) + 8 * f_fn(r_c - delta + hd) - 8 * f_fn(r_c - delta - hd) + f_fn(r_c - delta - 2 * hd)) / (12.0 * hd)
        pby_h = (0.5 * abs(fp_h_fd) + f_fn(r_h + delta) / (r_h + delta)) / (8.0 * math.pi)
        pby_c = (0.5 * abs(fp_c_fd) + f_fn(r_c - delta) / (r_c - delta)) / (8.0 * math.pi)
        Ts_h = (kap_h / (2.0 * math.pi)) * 0.25
        Ts_c = (kap_c / (2.0 * math.pi)) * 0.25
        max_pby_rel = max(max_pby_rel, abs(pby_h - Ts_h) / Ts_h, abs(pby_c - Ts_c) / Ts_c)

    # Compute W_1(S^3(a)) = int_0^pi (3/a) * 4 pi a^3 sin^2(chi) dchi by Simpson quadrature:
    N_ch = 1000
    dch = math.pi / N_ch
    W1_s3 = sum(
        ((1.0 if i in (0, N_ch) else (4.0 if i % 2 == 1 else 2.0)) * dch / 3.0)
        * (3.0 / a_leaf) * 4.0 * math.pi * (a_leaf ** 3) * (math.sin(i * dch) ** 2)
        for i in range(N_ch + 1)
    )
    S_leaf_over_S_GH = (W1_s3 / 4.0) / (4.0 * math.pi * a_leaf * a_leaf / 4.0)
    ratio_err = abs(S_leaf_over_S_GH - 1.5 * math.pi)
    p5_ok = max_root_err < 1e-13 and kaps_ok and max_pby_rel < 1e-7 and ratio_err < 1e-13
    check(
        "P5 Kottler r_h & r_c stretched-horizon p_BY = T*s up to M=0.999 M_Nar & S_leaf/S_GH = 3 pi/2",
        p5_ok,
        f"root_err={max_root_err:.2e}, pby_rel={max_pby_rel:.2e}, kap_0.999=({kap_h:.5f},{kap_c:.5f}), "
        f"S_leaf/S_GH err={ratio_err:.2e}",
    )


# =============================================================================
# PART 3: EXACT DAMOUR-ZNAJEK EM MEMBRANE (R_H = 4 pi = 376.7303 OHM)
# =============================================================================

def part3_damour_znajek_em():
    print("\n=== Part 3: Damour-Znajek EM Membrane (R_H = 377 Ohm) From Scale-Blind 2-Form Maxwell ===")
    M = 2.5
    th0 = 1.1
    dv_Ath, dr_Ath = 1.37, -0.42
    dv_Aph, dr_Aph = -0.89, 0.65

    def eval_em_membrane(eps_N, ingoing=True):
        f = eps_N * eps_N
        r = 2.0 * M / (1.0 - f)
        N = eps_N
        h_th = r
        h_ph = r * math.sin(th0)
        sgn = +1.0 if ingoing else -1.0
        E_th = -(1.0 / (N * h_th)) * dv_Ath
        E_ph = -(1.0 / (N * h_ph)) * dv_Aph
        F_sth = (N / h_th) * (sgn * dv_Ath / f + dr_Ath)
        F_sph = (N / h_ph) * (sgn * dv_Aph / f + dr_Aph)
        B_ph = +F_sth
        B_th = -F_sph
        nxB_th = -B_ph
        nxB_ph = +B_th
        rel_bc = math.hypot(E_th - nxB_th, E_ph - nxB_ph) / math.hypot(E_th, E_ph)
        rel_bc_neg = math.hypot(E_th + nxB_th, E_ph + nxB_ph) / math.hypot(E_th, E_ph)
        J_th = nxB_th / (4.0 * math.pi)
        J_ph = nxB_ph / (4.0 * math.pi)
        R_H_num = math.hypot(E_th, E_ph) / math.hypot(J_th, J_ph)
        P_joule = J_th * E_th + J_ph * E_ph
        S_poynt_in = -(E_th * B_ph - E_ph * B_th) / (4.0 * math.pi)
        T_vv_over_N2 = (E_th * E_th + E_ph * E_ph) / (4.0 * math.pi)
        return rel_bc, rel_bc_neg, R_H_num, P_joule, S_poynt_in, T_vv_over_N2

    rel_bc_9, _, R_H_9, P_j9, S_in9, Tvv9 = eval_em_membrane(1e-9, ingoing=True)
    rel_joule = abs(P_j9 - S_in9) / P_j9
    rel_Tvv = abs(P_j9 - Tvv9) / P_j9
    Z0_Ohm = (4.0 * math.pi * 1e-7) * 299792458.0
    z0_err = abs(Z0_Ohm - 376.73031346177)

    p6_ok = (
        rel_bc_9 < 1e-8
        and abs(R_H_9 - 4.0 * math.pi) < 1e-7
        and rel_joule < 1e-8
        and rel_Tvv < 1e-8
        and z0_err < 1e-6
    )
    check(
        "P6 Damour-Znajek EM membrane (N=1e-9): E_par=n x B_par, R_H=4pi (376.7303 Ohm), Joule=Poynting",
        p6_ok,
        f"bc_err={rel_bc_9:.2e}, R_H={R_H_9:.10f} (Z_0={Z0_Ohm:.6f} Ohm), joule_err={rel_joule:.2e}, Tvv_err={rel_Tvv:.2e}",
    )

    # C3 [control]: Off-horizon N=0.5 breaks E_par = n x B_par & R_H = 4 pi; outgoing wave flips sign & S_Poynt^in < 0
    rel_bc_off, _, R_H_off, _, _, _ = eval_em_membrane(0.5, ingoing=True)
    _, rel_bc_out_neg, _, _, S_in_out, _ = eval_em_membrane(1e-9, ingoing=False)
    c3_ok = rel_bc_off > 0.1 and abs(R_H_off - 4.0 * math.pi) > 1.0 and rel_bc_out_neg < 1e-8 and S_in_out < 0.0
    check(
        "C3 [control] Off-horizon N=0.5 breaks Ohm's law; outgoing wave gives E_par=-n x B & S_in < 0",
        c3_ok,
        f"N=0.5: bc_err={rel_bc_off:.4f}, R_H={R_H_off:.4f} (vs 12.5664); outgoing: |E+nxB|/|E|={rel_bc_out_neg:.2e}, S_in={S_in_out:.2e} < 0",
    )


# =============================================================================
# PART 4: KUBO LINEAR RESPONSE (IQBAL-LIU), SCHWARZSCHILD ABSORPTION, & S^3 VISCOELASTICITY
# =============================================================================

def part4_kubo_scattering_and_closed_leaf():
    print("\n=== Part 4: Iqbal-Liu Kubo TT Flow, Schwarzschild Absorption (l=0,2), & Closed-S^3 Viscoelasticity ===")
    L_ads = 1.0
    r_h = 2.0
    G = 1.0
    omega_k = 1e-4
    chi_h = 1.0 / (16.0 * math.pi * G)
    C_area = (r_h / L_ads) ** 2

    def dchi_dr(r, chi):
        f = 1.0 - (r_h / r) ** 3
        A = ((r / L_ads) ** 4) * f
        B = 1.0 / f
        return 1j * omega_k * ((16.0 * math.pi * G * C_area / A) * chi * chi - B / (16.0 * math.pi * G * C_area))

    def integrate_iqbal_liu(chi_init, N_il=4000):
        u_start, u_end = 1e-6, 1.0 - 1e-4
        du = (u_end - u_start) / N_il
        chi = complex(chi_init, 0.0)
        for i in range(N_il):
            u = u_start + i * du

            def f_u(uu, cc):
                rr = r_h / (1.0 - uu)
                return (r_h / ((1.0 - uu) ** 2)) * dchi_dr(rr, cc)

            k1 = f_u(u, chi)
            k2 = f_u(u + 0.5 * du, chi + 0.5 * du * k1)
            k3 = f_u(u + 0.5 * du, chi + 0.5 * du * k2)
            k4 = f_u(u + du, chi + du * k3)
            chi += (du / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        return chi

    chi_in = integrate_iqbal_liu(chi_h)
    eta_kubo = chi_in.real
    s_dens = 1.0 / (4.0 * G)
    kubo_err = abs(eta_kubo - chi_h) / chi_h
    kss_err = abs(eta_kubo / s_dens - 1.0 / (4.0 * math.pi))

    # Schwarzschild l=0 scalar & l=2 Regge-Wheeler TT scattering
    def r_from_rstar(rs, M):
        y = rs / (2.0 * M) - 1.0
        u = y if y < -2.0 else (math.log(y) if y > 2.0 else 0.0)
        for _ in range(40):
            eu = math.exp(u)
            step = (eu + u - y) / (eu + 1.0)
            u -= step
            if abs(step) < 1e-14:
                break
        return 2.0 * M * (1.0 + math.exp(u))

    def solve_rw(l, s_spin, M, omega, r_max):
        rs_start, rs_mid, rs_end = -30.0 * M, min(40.0 * M, r_max), r_max
        psi = cmath.exp(-1j * omega * rs_start)
        dpsi = -1j * omega * psi

        def seg(rs0, rs1, N, psi, dpsi):
            h = (rs1 - rs0) / N
            rs = rs0
            for _ in range(N):
                def V(x):
                    r = r_from_rstar(x, M)
                    f = 1.0 - 2.0 * M / r
                    return f * (l * (l + 1) / (r * r) + (1 - s_spin * s_spin) * 2.0 * M / (r ** 3))

                v1 = V(rs)
                k1p, k1d = dpsi, (v1 - omega * omega) * psi
                v2 = V(rs + 0.5 * h)
                k2p, k2d = dpsi + 0.5 * h * k1d, (v2 - omega * omega) * (psi + 0.5 * h * k1p)
                k3p, k3d = dpsi + 0.5 * h * k2d, (v2 - omega * omega) * (psi + 0.5 * h * k2p)
                v4 = V(rs + h)
                k4p, k4d = dpsi + h * k3d, (v4 - omega * omega) * (psi + h * k3p)
                psi += (h / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
                dpsi += (h / 6.0) * (k1d + 2 * k2d + 2 * k3d + k4d)
                rs += h
            return psi, dpsi

        psi, dpsi = seg(rs_start, rs_mid, 3000, psi, dpsi)
        if rs_end > rs_mid:
            N_far = max(3000, int(50 * omega * (rs_end - rs_mid)))
            psi, dpsi = seg(rs_mid, rs_end, N_far, psi, dpsi)

        z = omega * rs_end
        if l == 0:
            hp = cmath.exp(1j * z)
            dhp = 1j * omega * hp
        else:
            hp = (-1.0 - 3j / z + 3.0 / (z * z)) * cmath.exp(1j * z)
            dhp = omega * (1j * (-1.0 - 3j / z + 3.0 / (z * z)) + (3j / (z * z) - 6.0 / (z ** 3))) * cmath.exp(1j * z)
        hm, dhm = hp.conjugate(), dhp.conjugate()
        W = hm * dhp - hp * dhm
        A_in = (psi * dhp - dpsi * hp) / W
        A_out = (hm * dpsi - dhm * psi) / W
        return 1.0 / (abs(A_in) ** 2), abs(abs(A_in) ** 2 - abs(A_out) ** 2 - 1.0)

    M_s = 1.0
    A_H = 16.0 * math.pi * M_s * M_s
    om0 = 0.005
    T2_0, ferr0 = solve_rw(0, 0, M_s, om0, r_max=20.0 / om0)
    sig_abs0 = (math.pi / (om0 * om0)) * T2_0
    sommerfeld0 = (4.0 * math.pi * M_s * om0) / (1.0 - math.exp(-4.0 * math.pi * M_s * om0))
    ratio_dgm = (sig_abs0 / A_H) / sommerfeld0

    om2 = 0.03
    T2_2, ferr2 = solve_rw(2, 2, M_s, om2, r_max=20.0 / om2)
    sommerfeld2 = (4.0 * math.pi * M_s * om2) / (1.0 - math.exp(-4.0 * math.pi * M_s * om2))
    sc_ratio = T2_2 / ((4.0 / 225.0) * ((2.0 * M_s * om2) ** 6) * sommerfeld2)

    # Horizonless closed-leaf S^3(a) TT viscoelasticity (n = 3, 4, 5)
    lam1_vals = []
    max_net_dS = 0.0
    max_im_GR = 0.0
    for n in (3, 4, 5):
        lam1 = Fr(n ** 4 - 3 * n ** 2 - 6, 8)
        lam1_vals.append(lam1)
        omega_n = math.sqrt(n * n - 3.0)
        T_per = 2.0 * math.pi / omega_n
        N_t = 400
        dt = T_per / N_t
        net_dS = sum(
            float(lam1) * (-2.0 * omega_n * math.cos(omega_n * (k + 0.5) * dt) * math.sin(omega_n * (k + 0.5) * dt)) * dt
            for k in range(N_t)
        )
        max_net_dS = max(max_net_dS, abs(net_dS))
        om_test = 1e-3
        G_R = 1.0 / (omega_n * omega_n - complex(om_test, 1e-12) ** 2)
        max_im_GR = max(max_im_GR, abs(G_R.imag / om_test))

    p7_ok = (
        kubo_err < 1e-7
        and kss_err < 1e-7
        and ferr0 < 1e-10
        and abs(ratio_dgm - 1.0) < 0.005
        and ferr2 < 1e-6
        and abs(sc_ratio - 1.0) < 0.05
        and lam1_vals == [Fr(6), Fr(101, 4), Fr(68)]
        and max_net_dS < 1e-12
        and max_im_GR < 1e-10
    )
    check(
        "P7 Iqbal-Liu Kubo eta/s=1/(4pi), Schwarzschild l=0,2 absorption, & closed-S^3 eta=0",
        p7_ok,
        f"kubo_rel={kubo_err:.2e}, dgm_l0={ratio_dgm:.5f}, sc_l2={sc_ratio:.4f}, "
        f"lam1={lam1_vals}, net_dS={max_net_dS:.2e}, |ImG_R/w|={max_im_GR:.2e}",
    )

    # C4 [control]: Outgoing BC flows to -1/(16 pi G); off-pole chi(r_h+) excites 1/f pole; damped oscillator gives >0
    chi_out = integrate_iqbal_liu(-chi_h)
    r_near = r_h * (1.0 + 1e-8)
    slope_reg = abs(dchi_dr(r_near, chi_h))
    slope_pert = abs(dchi_dr(r_near, 1.2 * chi_h))
    om3 = math.sqrt(6.0)
    gamma_d = 0.2
    G_R_damped = 1.0 / (om3 * om3 - complex(1e-4, gamma_d) ** 2)
    diss_damped = G_R_damped.imag / 1e-4  # +2 gamma / (om3^2 + gamma^2)^2 > 0
    c4_ok = (
        abs(chi_out.real - (-chi_h)) / chi_h < 1e-7
        and slope_pert > 1e5 * max(slope_reg, 1e-12)
        and diss_damped > 0.01
    )
    check(
        "C4 [control] Outgoing BC -> -eta_Kubo; perturbed horizon BC hits 1/f pole; damped mode gives ImG_R/w > 0",
        c4_ok,
        f"eta_out={chi_out.real:.6f} (<0), |dchi/dr| pert/reg={slope_pert:.2e}/{slope_reg:.2e}, damped ImG_R/w={diss_damped:.5f}",
    )


# =============================================================================
# PART 5: KS HARD-WALL SHEAR FREEZE-OUT AT S = 1 NAT (W3 PROP. 2.2) & KSS PROTECTION
# =============================================================================

def part5_ks_hard_wall_and_kss_protection():
    print("\n=== Part 5: KS Hard-Wall Shear Freeze-Out at S = 1 nat (W3 Prop. 2.2) & KSS Protection ===")
    # Derive S_end, S_freeze(ell), and (M/M_end)^2 directly from G Lambda^2 = 6 pi, M_end = 1/(4 G Lambda),
    # r_+ = 2 G M, k_ell = sqrt(ell(ell+1))/r_+ <= Lambda, and S = 4 pi G M^2 (in exact rational units of pi):
    # Set G = 1, Lambda^2 = 6 pi (track powers of pi symbolically via G_Lam2_over_pi = Fr(6)):
    G_Lam2_over_pi = Fr(6, 1)
    # M_end^2 = 1 / (16 G^2 Lambda^2) => S_end = 4 pi G M_end^2 = pi / (4 G Lambda^2) = 1 / (4 * G_Lam2_over_pi)
    S_end = Fr(1, 4) / G_Lam2_over_pi
    # Cutoff k_ell <= Lambda <=> ell(ell+1) <= (2 G M Lambda)^2 = 4 G M^2 (G Lambda^2) = (S / pi) * (G Lambda^2) = 6 S
    # => S_freeze(ell) = ell(ell+1) / G_Lam2_over_pi, and (M_freeze(ell) / M_end)^2 = S_freeze(ell) / S_end:
    S_freeze = lambda ell: Fr(ell * (ell + 1)) / G_Lam2_over_pi
    # Last quantum M = T = 1/(8 pi G M) => 8 pi G M^2 = 1 => S_{M=T} = 4 pi G M^2 = 1/2:
    S_MT = Fr(1, 2)
    M2_ratio_l2 = S_freeze(2) / S_end
    M2_ratio_MT = S_MT / S_end
    M2_ratio_l1 = S_freeze(1) / S_end

    def N_shear(S_val):
        if 6.0 * S_val < 6.0:
            return 0
        ell_max = int(math.floor(0.5 * (-1.0 + math.sqrt(1.0 + 24.0 * S_val))))
        return sum(2 * (2 * l + 1) for l in range(2, ell_max + 1))

    ratio_large = N_shear(1e6) / (12.0 * 1e6)

    # Knudsen number Kn(S) = k_{ell=2}(M(S)) / Lambda directly from M(S) = sqrt(S / (4 pi)) and Lambda = sqrt(6 pi):
    Lam = math.sqrt(6.0 * math.pi)

    def knudsen_l2(S_val):
        M_val = math.sqrt(S_val / (4.0 * math.pi))
        k2 = math.sqrt(6.0) / (2.0 * M_val)
        return k2 / Lam

    Kn_1nat = knudsen_l2(1.0)
    Kn_solar = knudsen_l2(1.0e77)

    # Corollary 34k.2 matter-stress cancellation: G_T/G = 2 sqrt(gamma)/(1 + gamma)
    max_kss_T_err = 0.0
    for x in (0.0, 1e-4, 0.1, 0.5):
        gamma_stiff = (1.0 + x) / (1.0 - 0.5 * x)
        G_ratio = 2.0 * math.sqrt(gamma_stiff) / (1.0 + gamma_stiff)
        eta_T = 1.0 / (16.0 * math.pi * G_ratio)
        s_T = 1.0 / (4.0 * G_ratio)
        max_kss_T_err = max(max_kss_T_err, abs(eta_T / s_T - 1.0 / (4.0 * math.pi)))

    eps_rho = 1e-3
    g_rat = 2.0 * math.sqrt(1.0 + eps_rho) / (2.0 + eps_rho)
    err_34k2 = abs((g_rat - 1.0) - (-eps_rho * eps_rho / 8.0)) / (eps_rho ** 2)

    p8_ok = (
        S_end == Fr(1, 24)
        and S_freeze(2) == Fr(1, 1)
        and S_freeze(1) == Fr(1, 3)
        and M2_ratio_l2 == Fr(24)
        and M2_ratio_MT == Fr(12)
        and M2_ratio_l1 == Fr(8)
        and N_shear(0.5) == 0
        and N_shear(0.999) == 0
        and N_shear(1.0) == 10
        and abs(ratio_large - 1.0) < 1e-3
        and abs(Kn_1nat - 1.0) < 1e-15
        and Kn_solar < 1e-38
        and max_kss_T_err < 1e-15
        and err_34k2 < 1e-3
    )
    check(
        "P8 Hard-wall shear freeze-out at S=1 nat (W3 Prop. 2.2), N_shear ~ 12 S, & Cor. 34k.2 KSS invariance",
        p8_ok,
        f"S_end={S_end}, S_l2={S_freeze(2)} ((M/M_end)^2={M2_ratio_l2}), N_shear(0.999/1.0)=0/10, "
        f"Kn(1)={Kn_1nat:.6f}, Kn(1e77)={Kn_solar:.2e}, Cor34k2_err={err_34k2:.2e}",
    )

    # C5 [control]: Sub-freezeout S=0.5 nat has Kn > 1 & N_shear=0; 5D GB lam_GB=0.05 & unequal G_kin!=G_ent violate KSS
    Kn_sub = knudsen_l2(0.5)
    lam_GB_5d = 0.05
    eta_s_gb = (1.0 - 4.0 * lam_GB_5d) / (4.0 * math.pi)
    eta_s_kss = 1.0 / (4.0 * math.pi)
    # Non-minimal coupling mismatch G_kin = 1.0, G_ent = 1.1:
    eta_nm = 1.0 / (16.0 * math.pi * 1.0)
    s_nm = 1.0 / (4.0 * 1.1)
    c5_ok = (
        Kn_sub > 1.4
        and N_shear(0.5) == 0
        and abs(eta_s_gb / eta_s_kss - 0.8) < 1e-15
        and abs((eta_nm / s_nm) / eta_s_kss - 1.1) < 1e-15
    )
    check(
        "C5 [control] Sub-freezeout Kn > 1 (N_shear=0); 5D GB lam_GB=0.05 & G_kin!=G_ent violate KSS",
        c5_ok,
        f"Kn(0.5)={Kn_sub:.4f} > 1, 5D GB (eta/s)/(1/4pi)={eta_s_gb / eta_s_kss:.2f}, mismatch G ratio={(eta_nm / s_nm) / eta_s_kss:.2f}",
    )


if __name__ == "__main__":
    part1_exact_rational_dns_and_by()
    part2_flamm_kerr_teleological_kottler()
    part3_damour_znajek_em()
    part4_kubo_scattering_and_closed_leaf()
    part5_ks_hard_wall_and_kss_protection()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
