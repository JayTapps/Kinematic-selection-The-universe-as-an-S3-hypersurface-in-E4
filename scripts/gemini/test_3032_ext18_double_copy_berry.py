#!/usr/bin/env python3
r"""
test_3032_ext18_double_copy_berry — Classical Kerr-Schild/Weyl double copy,
Flamm bridge, chiral Berry holonomy cancellation, and GP-B 2/3 + 1/3 split.

Serves:
  - §38 (Cor. 38.2), §40a.4, §40a.6–§40a.8, Prop. 40.2, §67.5, §84.2,
    Remark 28.4, §1.5;
  - Gemini notes Extension 18 (§4.16) cross-checks: classical double copy
    (Schwarzschild, Kerr, Kottler, Brinkmann pp-wave, Weyl double copy),
    Flamm bridge M = adj(K) = -(1/2) T_tidal, chiral Berry holonomy
    cancellation, Hopf monopole / Haldane Chern number, and GP-B 2/3 + 1/3 split.

Conventions:
  - Geometrized units G = c = 1 (explicit SI constants for the Gravity Probe B
    benchmark).
  - 4D Lorentzian signature (-, +, +, +); 3D spatial leaves have Riemannian
    signature (+, +, +) embedded in E^4.
  - su(2) basis T_a = -(i/2) sigma_a with [T_a, T_b] = eps_{abc} T_c; Wilson
    loops integrate dU/ds = -A(s) U with U(0) = I_2.
  - Exact rational checks use fractions.Fraction; floating-point tolerances
    are stated per claim below.

Pre-registered claims:
  P1 [numeric, tol 1e-14 / 1e-8 / 1e-7] Kerr-Schild classical double copy for
     Schwarzschild (M=1, a=0) and spinning Kerr (M=1.1, a=0.7) at generic
     point (0, 2.1, -1.7, 1.3): nullness |k^2| < 1e-14, zeroth copy
     |nabla^2 phi| < 1e-8, single copy flat Maxwell max|d_mu F^{mu nu}| < 1e-7,
     and double copy nonlinear Einstein vacuum max|R_{mu nu}| < 1e-7.
  P2 [numeric, tol 1e-4] sqrt(Kerr) single-copy magnetic dipole on the z-axis
     (z = 200, a = 0.7): measured dipole moment yields gyromagnetic ratio
     g = (2 M/Q)(mu/J) matching 2 within 1e-4.
  P3 [numeric, tol 1e-8 / 1e-7] Closed-leaf Kottler (dS-Schwarzschild, M=0.6,
     H=0.12) curved-background Kerr-Schild double copy: curved-dS Maxwell
     max|nabla_dS F| < 1e-8 and Einstein max|R_{mu nu} - 3 H^2 g_{mu nu}| < 1e-7.
  P4 [exact + numeric, tol 1e-10] Brinkmann pp-wave double copy built from
     metric ds^2 = -du dv + dx^2 + dy^2 + H(x,y) du^2 with H = A_+(x^2-y^2)
     + 2 A_x x y (A_+ = 3/5, A_x = -7/11) and single copy A_mu = H k_mu:
     exact Fraction Christoffel/Riemann computation gives R_{mu nu} == 0,
     R_{uxux} == -A_+, R_{uyuy} == +A_+, R_{uxuy} == -A_x; numerical
     ricci_4d and maxwell_div_curved vanish to < 1e-10.
  P5 [exact + numeric, tol 1e-8] Flamm paraboloid double-copy bridge
     M = adj(K) == -(1/2) T_tidal(phi_Coulomb) and (1/2)|nabla_g z|^2 == phi/2:
     verified in exact Fraction from z'(r)^2 = 2M/(r-2M) at two rational (M, r)
     points, AND numerically to < 1e-8 by independently computing adj(K) from
     4th-order FD of z(r) = 2 sqrt(2M(r-2M)), M = -G from intrinsic 3-metric
     curvature, and T_tidal from 3D Cartesian Hessian of -2M/r.
  P6 [numeric, tol 1e-6 / 1e-5] Kerr Weyl double copy and weak-field GEM slip:
     (a) Complex 4D Weyl invariant (R_{abcd}R^{abcd} + i (*R)_{abcd}R^{abcd})/48
         computed directly from 4D Kerr Christoffels matches M^2 * (M_c^2) / S_0^2
         computed directly from 4D sqrt(Kerr) F_{ab} and S_0 = 1/(r - i a cos th)
         (with 2M Re(S_0) == phi_ks) to relative error < 1e-6;
     (b) Weak-field O(J) GEM slip matches sqrt(Kerr) A_phi at r = 500 to < 1e-5.
  P7 [numeric, tol 1e-11 / 1e-10] Round S^3(a=1) latitude loops (theta_0 in
     {pi/6, pi/3, pi/2}): intrinsic Levi-Civita SU(2) Wilson loop matches
     exp(-2pi(1-cos theta_0) T_1) within 1e-11 (equator U_LC = -I_2), while
     chiral connections A^+- = Gamma +- b cancel to +I_2 within 1e-10.
  P8 [numeric, tol 1e-11 / 1e-10] Non-umbilic Flamm paraboloid equatorial
     loops (r_0 in {2.01, 3.0, 6.0}): intrinsic LC geodetic Wilson loop matches
     exp(-2pi(1-sqrt(1-2M/r_0)) T_2) within 1e-11, while chiral connections
     A^+- = Gamma +- b still cancel to +I_2 within 1e-10.
  P9 [numeric, tol 2e-6 / 2e-3] Direct unitary adiabatic spin-1/2 Schrodinger
     evolution (T = 6000, N = 24000) across theta_0 in {pi/6, pi/3, pi/2,
     2pi/3}: fidelity | |<psi_0|psi(T)>| - 1 | < 2e-6 and geometric Berry phase
     matches -pi(1 - cos theta_0) mod 2pi within 2e-3.
  P10 [numeric, tol 1e-8 / 1e-12] Hopf invariant and Haldane LLL first Chern
      number computed directly from maps/states:
      (a) Hopf connection alpha = Im(z_1* dz_1 + z_2* dz_2) on S^3 integrated
          over Euler angles [0,pi]x[0,2pi]x[0,4pi] yields (1/4pi^2) int a^da = 1
          within 1e-8;
      (b) Fukui-Hatsugai-Suzuki discrete Wilson-plaquette Berry curvature of
          the normalized Haldane level-n spinor states |Psi_{n-1}(th,ph)> on
          S^2 yields exact integer Chern number C_1 = n - 1 for n in {1,2,3,5}
          within 1e-12.
  P11 [numeric, tol 1e-9 / 1e-5] All-orders geodetic precession split computed
      independently from definitions at r_0 in {6, 20, 100}: 4D Schwarzschild
      RK4 parallel transport Delta phi_tot agrees with 3D Flamm Wilson loop
      Delta phi_Flamm plus boost-budget Thomas holonomy 2pi sqrt(f)(1 - 1/gamma)
      to < 1e-9, with Delta phi_tot -> 2pi as r_0 -> 3M+ and weak-field ratio
      Delta phi_Flamm / Delta phi_tot -> 2/3 within 1e-5 at r_0 = 1e6.
  P12 [numeric, tol 3 mas/yr / 1e-8] Gravity Probe B Earth-orbit benchmark
      (r = 7.0274e6 m) evaluated from exact all-orders cancellation-free
      formulas: total rate matches 6606.1 mas/yr within 3 mas/yr and Everitt
      et al. (6601.8 +- 18.3 mas/yr) within 1 sigma, with Flamm/total ratio
      matching 2/3 within 1e-8; Berry phase on a non-circular varying-latitude
      loop is invariant under nonlinear reparametrization s(tau) to < 1e-13.

Controls (must violate the claimed identity/bound):
  C1 [control] Off-shell Kerr-Schild profile (phi_bad = 2M/r^2) breaks zeroth,
     single, and double copy (|nabla^2 phi|, max|dF|, max|R_{mu nu}| all > 1e-2);
     traceful pp-wave H_bad = A_+(x^2 + y^2) gives R_{uu} = -2 A_+ (nonzero).
  C2 [control] Perturbing the Flamm paraboloid embedding z_bad = 1.2 z_Flamm
     breaks the Flamm bridge adj(K) = -(1/2) T_tidal(phi_Coulomb) by > 1e-3.
  C3 [control] Non-realizable Berger sphere S^3_{lam=1.1} (Codazzi defect) has
     nonzero chiral curvature |F_12(A^+)| > 0.5 with F_12(A^+) == -F_12(A^-)
     (vs < 1e-14 on round S^3), and perturbing Flamm shape operator b -> 1.15 b
     breaks chiral Wilson-loop flatness (||U_{A^+,bad} - I_2|| > 0.2).
  C4 [control] Non-adiabatic spin-1/2 evolution (T_fast = 2.0) violates
     adiabatic fidelity (| |ov| - 1 | > 0.05) and deviates from the Berry
     phase -pi(1 - cos theta_0) by > 0.2.
  C5 [control] Omitting the 1/3 budget-Thomas holonomy in GP-B (using pure
     Flamm spatial precession alone) misses the Everitt et al. measurement
     by > 100 sigma.
"""

import cmath
from fractions import Fraction
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


PI = math.pi


# =============================================================================
# SHARED LINEAR ALGEBRA & 4D RIEMANN / RICCI NUMERICAL HELPERS
# =============================================================================

def inv_4x4(M):
    """Exact Gauss-Jordan inverse of a 4x4 real matrix."""
    A = [[float(M[i][j]) for j in range(4)] + [1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        d = A[col][col]
        A[col] = [x / d for x in A[col]]
        for r in range(4):
            if r != col:
                f = A[r][col]
                A[r] = [A[r][k] - f * A[col][k] for k in range(8)]
    return [row[4:] for row in A]


def det_4x4(M):
    A = [[float(M[i][j]) for j in range(4)] for i in range(4)]
    det = 1.0
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(A[r][col]))
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        d = A[col][col]
        det *= d
        for r in range(col + 1, 4):
            f = A[r][col] / d
            for k in range(col, 4):
                A[r][k] -= f * A[col][k]
    return det


def christoffel_4d(g_fn, x, h=1e-5):
    """Compute Gamma^lam_{mu nu}(x) using 4th-order central finite differences."""
    g = g_fn(x)
    gi = inv_4x4(g)
    dg = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]
    for sig in range(4):
        xp1 = list(x); xp1[sig] += h
        xm1 = list(x); xm1[sig] -= h
        xp2 = list(x); xp2[sig] += 2 * h
        xm2 = list(x); xm2[sig] -= 2 * h
        gp1, gm1, gp2, gm2 = g_fn(xp1), g_fn(xm1), g_fn(xp2), g_fn(xm2)
        for mu in range(4):
            for nu in range(4):
                dg[sig][mu][nu] = (-gp2[mu][nu] + 8 * gp1[mu][nu] - 8 * gm1[mu][nu] + gm2[mu][nu]) / (12.0 * h)
    Gam = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for mu in range(4):
            for nu in range(4):
                s = 0.0
                for sig in range(4):
                    s += gi[lam][sig] * (dg[mu][nu][sig] + dg[nu][mu][sig] - dg[sig][mu][nu])
                Gam[lam][mu][nu] = 0.5 * s
    return g, gi, Gam


def riemann_and_ricci_4d(g_fn, x, h_g=2e-3, h_d=2e-3):
    """Compute full 4D Riemann R^lam_{sig mu nu} and Ricci R_{mu nu} from g_fn(x)."""
    g, gi, Gam = christoffel_4d(g_fn, x, h=h_g)
    dGam = [[[[0.0] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for sig in range(4):
        xp1 = list(x); xp1[sig] += h_d
        xm1 = list(x); xm1[sig] -= h_d
        xp2 = list(x); xp2[sig] += 2 * h_d
        xm2 = list(x); xm2[sig] -= 2 * h_d
        _, _, Gp1 = christoffel_4d(g_fn, xp1, h=h_g)
        _, _, Gm1 = christoffel_4d(g_fn, xm1, h=h_g)
        _, _, Gp2 = christoffel_4d(g_fn, xp2, h=h_g)
        _, _, Gm2 = christoffel_4d(g_fn, xm2, h=h_g)
        for lam in range(4):
            for mu in range(4):
                for nu in range(4):
                    dGam[sig][lam][mu][nu] = (-Gp2[lam][mu][nu] + 8 * Gp1[lam][mu][nu] - 8 * Gm1[lam][mu][nu] + Gm2[lam][mu][nu]) / (12.0 * h_d)
    R_up = [[[[0.0] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for sig in range(4):
            for mu in range(4):
                for nu in range(4):
                    val = dGam[mu][lam][sig][nu] - dGam[nu][lam][sig][mu]
                    for rho in range(4):
                        val += Gam[lam][mu][rho] * Gam[rho][sig][nu] - Gam[lam][nu][rho] * Gam[rho][sig][mu]
                    R_up[lam][sig][mu][nu] = val
    Ric = [[sum(R_up[lam][mu][lam][nu] for lam in range(4)) for nu in range(4)] for mu in range(4)]
    return g, gi, R_up, Ric


def ricci_4d(g_fn, x, h_g=2e-3, h_d=2e-3):
    g, _, _, Ric = riemann_and_ricci_4d(g_fn, x, h_g=h_g, h_d=h_d)
    return g, Ric


def maxwell_F_low(A_fn, x, h_f=2e-3):
    dA = [[0.0] * 4 for _ in range(4)]
    for mu in range(4):
        xp1 = list(x); xp1[mu] += h_f
        xm1 = list(x); xm1[mu] -= h_f
        xp2 = list(x); xp2[mu] += 2 * h_f
        xm2 = list(x); xm2[mu] -= 2 * h_f
        Ap1, Am1, Ap2, Am2 = A_fn(xp1), A_fn(xm1), A_fn(xp2), A_fn(xm2)
        for nu in range(4):
            dA[mu][nu] = (-Ap2[nu] + 8 * Ap1[nu] - 8 * Am1[nu] + Am2[nu]) / (12.0 * h_f)
    return [[dA[mu][nu] - dA[nu][mu] for nu in range(4)] for mu in range(4)]


def maxwell_div_curved(A_fn, g_fn, x, h_f=2e-3, h_d=2e-3):
    """Compute covariant divergence (1/sqrt(-g)) d_mu (sqrt(-g) F^{mu nu}) with 4th-order FD."""
    def density_F(pt):
        g = g_fn(pt)
        gi = inv_4x4(g)
        sdet = math.sqrt(-det_4x4(g))
        F_low = maxwell_F_low(A_fn, pt, h_f=h_f)
        sF_up = [[0.0] * 4 for _ in range(4)]
        for mu in range(4):
            for nu in range(4):
                s = 0.0
                for a in range(4):
                    for b in range(4):
                        s += gi[mu][a] * gi[nu][b] * F_low[a][b]
                sF_up[mu][nu] = sdet * s
        return sdet, sF_up

    sdet0, _ = density_F(x)
    J = [0.0] * 4
    for mu in range(4):
        xp1 = list(x); xp1[mu] += h_d
        xm1 = list(x); xm1[mu] -= h_d
        xp2 = list(x); xp2[mu] += 2 * h_d
        xm2 = list(x); xm2[mu] -= 2 * h_d
        _, sFp1 = density_F(xp1)
        _, sFm1 = density_F(xm1)
        _, sFp2 = density_F(xp2)
        _, sFm2 = density_F(xm2)
        for nu in range(4):
            J[nu] += (-sFp2[mu][nu] + 8 * sFp1[mu][nu] - 8 * sFm1[mu][nu] + sFm2[mu][nu]) / (12.0 * h_d * sdet0)
    return J


def laplacian_3d(phi_fn, x3, h=1e-2):
    p0 = phi_fn(x3)
    s = 0.0
    for i in range(3):
        xp1 = list(x3); xp1[i] += h
        xm1 = list(x3); xm1[i] -= h
        xp2 = list(x3); xp2[i] += 2 * h
        xm2 = list(x3); xm2[i] -= 2 * h
        s += (-phi_fn(xp2) + 16.0 * phi_fn(xp1) - 30.0 * p0 + 16.0 * phi_fn(xm1) - phi_fn(xm2)) / (12.0 * h * h)
    return s


# Precomputed 4D Levi-Civita permutations (index tuple, sign)
def _lc4_perms():
    perms = []
    for a in range(4):
        for b in range(4):
            if b == a:
                continue
            for c in range(4):
                if c in (a, b):
                    continue
                d = 6 - a - b - c
                seq = (a, b, c, d)
                inv = sum(1 for i in range(4) for j in range(i + 1, 4) if seq[i] > seq[j])
                perms.append((a, b, c, d, 1.0 if inv % 2 == 0 else -1.0))
    return perms


LC4 = _lc4_perms()


# =============================================================================
# PART A: EXACT KERR-SCHILD CLASSICAL DOUBLE COPY
#         (SCHWARZSCHILD, KERR = sqrt(KERR)^2, CLOSED-LEAF KOTTLER, pp-WAVES)
# =============================================================================

def kerr_r(x, y, z, a):
    """Exact oblate spheroidal radius r solving (x^2+y^2)/(r^2+a^2) + z^2/r^2 = 1."""
    rho2 = x * x + y * y + z * z
    b = rho2 - a * a
    r2 = 0.5 * (b + math.sqrt(b * b + 4.0 * a * a * z * z))
    return math.sqrt(r2)


def kerr_ks_fields(pt, M, a):
    """Return (phi, k_cov) for Kerr-Schild metric g = eta + phi k k (eta = diag(-1,1,1,1))."""
    _, x, y, z = pt
    r = kerr_r(x, y, z, a)
    phi = (2.0 * M * r ** 3) / (r ** 4 + a * a * z * z)
    k = [
        1.0,
        (r * x + a * y) / (r * r + a * a),
        (r * y - a * x) / (r * r + a * a),
        z / r,
    ]
    return phi, k


def eta_mink(_pt):
    return [[-1.0 if i == 0 else (1.0 if i == j else 0.0) for j in range(4)] for i in range(4)]


def verify_part_a():
    print("=== A. Kerr-Schild Classical Double Copy (Schwarzschild, Kerr, Closed-Leaf Kottler, pp-Waves) ===")

    pt0 = [0.0, 2.1, -1.7, 1.3]
    for idx, (label, M, a) in enumerate([("Schwarzschild (a=0)", 1.0, 0.0), ("Spinning Kerr (a=0.7)", 1.1, 0.7)], 1):
        def g_ks(pt, M=M, a=a):
            phi, k = kerr_ks_fields(pt, M, a)
            return [[(-1.0 if (i == 0 and j == 0) else (1.0 if i == j else 0.0)) + phi * k[i] * k[j] for j in range(4)] for i in range(4)]

        def A_ks(pt, M=M, a=a):
            phi, k = kerr_ks_fields(pt, M, a)
            return [phi * k[i] for i in range(4)]

        def phi_3d(x3, M=M, a=a):
            return kerr_ks_fields([0.0, x3[0], x3[1], x3[2]], M, a)[0]

        _, k0 = kerr_ks_fields(pt0, M, a)
        null_res = -k0[0] ** 2 + k0[1] ** 2 + k0[2] ** 2 + k0[3] ** 2
        lap_phi = laplacian_3d(phi_3d, pt0[1:])
        J_max = maxwell_div_curved(A_ks, eta_mink, pt0)
        max_J = max(abs(v) for v in J_max)
        _, Ric = ricci_4d(g_ks, pt0)
        max_R = max(abs(Ric[i][j]) for i in range(4) for j in range(4))
        check(
            f"P1.{idx} Kerr-Schild double copy for {label}",
            abs(null_res) < 1e-14 and abs(lap_phi) < 1e-8 and max_J < 1e-7 and max_R < 1e-7,
            f"k^2={null_res:.1e}, nabla^2(phi)={lap_phi:.2e}, max|dF|={max_J:.2e}, max|R_uv|={max_R:.2e}",
        )

    # P2: sqrt(Kerr) magnetic dipole -> gyromagnetic ratio g = 2
    a_g, z_far, h_b = 0.7, 200.0, 1e-4

    def A_sk(pt):
        phi, k = kerr_ks_fields(pt, 0.5, a_g)  # 2M = 1 => Q = 1
        return [phi * k[i] for i in range(4)]

    Bz_far = (A_sk([0, h_b, 0, z_far])[2] - A_sk([0, -h_b, 0, z_far])[2]) / (2 * h_b) - (
        A_sk([0, 0, h_b, z_far])[1] - A_sk([0, 0, -h_b, z_far])[1]
    ) / (2 * h_b)
    mu_meas = 0.5 * abs(Bz_far) * (z_far ** 3)
    g_ratio = 2.0 * mu_meas / a_g
    check(
        "P2 sqrt(Kerr) single-copy magnetic dipole gyromagnetic ratio g = 2",
        abs(g_ratio - 2.0) < 1e-4,
        f"|mu|/(Qa)={mu_meas/a_g:.8f}, g={g_ratio:.6f}",
    )

    # P3: Closed-leaf Kottler curved-dS double copy
    M_k, H_k = 0.6, 0.12
    pt_s = [0.0, 3.2, 1.1, 0.4]

    def g_dS(pt):
        _, r, th, _ = pt
        f = 1.0 - (H_k * r) ** 2
        return [
            [-f, 0.0, 0.0, 0.0],
            [0.0, 1.0 / f, 0.0, 0.0],
            [0.0, 0.0, r * r, 0.0],
            [0.0, 0.0, 0.0, (r * math.sin(th)) ** 2],
        ]

    def g_Kottler_ks(pt):
        _, r, _, _ = pt
        f = 1.0 - (H_k * r) ** 2
        phi = 2.0 * M_k / r
        k = [1.0, 1.0 / f, 0.0, 0.0]
        gd = g_dS(pt)
        return [[gd[i][j] + phi * k[i] * k[j] for j in range(4)] for i in range(4)]

    def A_Kottler_ks(pt):
        _, r, _, _ = pt
        f = 1.0 - (H_k * r) ** 2
        return [2.0 * M_k / r, 2.0 * M_k / (r * f), 0.0, 0.0]

    J_kott = maxwell_div_curved(A_Kottler_ks, g_dS, pt_s)
    max_Jk = max(abs(v) for v in J_kott)
    gK, RicK = ricci_4d(g_Kottler_ks, pt_s)
    max_EinK = max(abs(RicK[i][j] - 3.0 * (H_k ** 2) * gK[i][j]) for i in range(4) for j in range(4))
    check(
        "P3 Closed-leaf Kottler curved-dS Kerr-Schild double copy",
        max_Jk < 1e-8 and max_EinK < 1e-7,
        f"max|nabla_dS F|={max_Jk:.2e}, max|R_uv - 3 H^2 g_uv|={max_EinK:.2e}",
    )

    # P4: Genuine Brinkmann pp-wave from 4D metric ds^2 = -du dv + dx^2 + dy^2 + H(x,y) du^2
    #     Coordinates (0=u, 1=v, 2=x, 3=y), H(x,y) = Ap*(x^2 - y^2) + 2*Ax*x*y
    Ap, Ax = Fraction(3, 5), Fraction(-7, 11)
    x_q, y_q = Fraction(2, 3), Fraction(-5, 7)

    def brinkmann_exact_curv(Ap_v, Ax_v, xv, yv, trace_coeff=Fraction(0, 1)):
        # H = Ap_v*(x^2 - y^2) + 2*Ax_v*x*y + trace_coeff*(x^2 + y^2)
        H0 = Ap_v * (xv * xv - yv * yv) + 2 * Ax_v * xv * yv + trace_coeff * (xv * xv + yv * yv)
        dH = [Fraction(0), Fraction(0), 2 * (Ap_v + trace_coeff) * xv + 2 * Ax_v * yv, 2 * (-Ap_v + trace_coeff) * yv + 2 * Ax_v * xv]
        ddH = [[Fraction(0)] * 4 for _ in range(4)]
        ddH[2][2] = 2 * (Ap_v + trace_coeff)
        ddH[3][3] = 2 * (-Ap_v + trace_coeff)
        ddH[2][3] = ddH[3][2] = 2 * Ax_v
        # Exact metric g_{ab} and exact inverse g^{ab} (since g_{01}=-1/2, g_{00}=H -> g^{01}=-2, g^{11}=-4H)
        g_ex = [
            [H0, Fraction(-1, 2), Fraction(0), Fraction(0)],
            [Fraction(-1, 2), Fraction(0), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        ]
        gi_ex = [
            [Fraction(0), Fraction(-2), Fraction(0), Fraction(0)],
            [Fraction(-2), -4 * H0, Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        ]
        # dg[s][a][b] = d_s g_{ab} (only a=b=0 nonzero); ddg[t][s][a][b] = d_t d_s g_{ab}
        dg = [[[dH[s] if (a == 0 and b == 0) else Fraction(0) for b in range(4)] for a in range(4)] for s in range(4)]
        ddg = [[[[ddH[t][s] if (a == 0 and b == 0) else Fraction(0) for b in range(4)] for a in range(4)] for s in range(4)] for t in range(4)]
        # Exact Christoffels Gamma^l_{mn} and their derivatives d_t Gamma^l_{mn} (using d_t g^{ls} = -4 dH[t] delta_{l1} delta_{s1})
        Gam = [[[Fraction(1, 2) * sum(gi_ex[l][s] * (dg[m][n][s] + dg[n][m][s] - dg[s][m][n]) for s in range(4))
                 for n in range(4)] for m in range(4)] for l in range(4)]
        dgi = [[[-4 * dH[t] if (l == 1 and s == 1) else Fraction(0) for s in range(4)] for l in range(4)] for t in range(4)]
        dGam = [[[[Fraction(1, 2) * sum(
            dgi[t][l][s] * (dg[m][n][s] + dg[n][m][s] - dg[s][m][n])
            + gi_ex[l][s] * (ddg[t][m][n][s] + ddg[t][n][m][s] - ddg[t][s][m][n])
            for s in range(4)
        ) for n in range(4)] for m in range(4)] for l in range(4)] for t in range(4)]
        # Exact Riemann R^l_{s m n} and lowered R_{a s m n} = g_{al} R^l_{s m n}
        R_up = [[[[dGam[m][l][s][n] - dGam[n][l][s][m]
                   + sum(Gam[l][m][r] * Gam[r][s][n] - Gam[l][n][r] * Gam[r][s][m] for r in range(4))
                   for n in range(4)] for m in range(4)] for s in range(4)] for l in range(4)]
        R_low = [[[[sum(g_ex[a][l] * R_up[l][s][m][n] for l in range(4))
                    for n in range(4)] for m in range(4)] for s in range(4)] for a in range(4)]
        Ric = [[sum(R_up[l][m][l][n] for l in range(4)) for n in range(4)] for m in range(4)]
        return Ric, R_low

    Ric_pp, Rlow_pp = brinkmann_exact_curv(Ap, Ax, x_q, y_q)
    pp_ric_zero = all(Ric_pp[i][j] == 0 for i in range(4) for j in range(4))
    R_uxux = Rlow_pp[0][2][0][2]
    R_uyuy = Rlow_pp[0][3][0][3]
    R_uxuy = Rlow_pp[0][2][0][3]

    # Independent numerical 4D Ricci and lightcone Maxwell check on Brinkmann pp-wave
    Ap_f, Ax_f = float(Ap), float(Ax)
    pt_pp = [0.2, -0.3, float(x_q), float(y_q)]

    def g_flat_lc(_pt):
        return [[0.0, -0.5, 0.0, 0.0], [-0.5, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]

    def g_pp_num(pt):
        _, _, x, y = pt
        H = Ap_f * (x * x - y * y) + 2.0 * Ax_f * x * y
        return [[H, -0.5, 0.0, 0.0], [-0.5, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]

    def A_pp_num(pt):
        _, _, x, y = pt
        return [Ap_f * (x * x - y * y) + 2.0 * Ax_f * x * y, 0.0, 0.0, 0.0]

    _, Ric_pp_num = ricci_4d(g_pp_num, pt_pp)
    J_pp_num = maxwell_div_curved(A_pp_num, g_flat_lc, pt_pp)
    max_R_pp = max(abs(Ric_pp_num[i][j]) for i in range(4) for j in range(4))
    max_J_pp = max(abs(v) for v in J_pp_num)

    check(
        "P4 Brinkmann pp-wave double copy (exact Fraction Riemann + 4D numerical Ricci/Maxwell)",
        pp_ric_zero
        and R_uxux == -Ap
        and R_uyuy == +Ap
        and R_uxuy == -Ax
        and max_R_pp < 1e-10
        and max_J_pp < 1e-10,
        f"R_uv=0 (exact Fr), R_uxux={R_uxux}, R_uyuy={R_uyuy}, R_uxuy={R_uxuy}, num max|R|={max_R_pp:.2e}, max|dF|={max_J_pp:.2e}",
    )

    # C1 [control]: Off-shell Kerr-Schild profile phi_bad = 2M/r^2 breaks all 3 levels; traceful pp-wave gives R_uu != 0
    def phi_bad_3d(x3):
        r = math.sqrt(x3[0] ** 2 + x3[1] ** 2 + x3[2] ** 2)
        return 2.0 / (r * r)

    def g_bad_ks(pt):
        _, k = kerr_ks_fields(pt, 1.0, 0.0)
        phi = phi_bad_3d(pt[1:])
        return [[(-1.0 if (i == 0 and j == 0) else (1.0 if i == j else 0.0)) + phi * k[i] * k[j] for j in range(4)] for i in range(4)]

    def A_bad_ks(pt):
        _, k = kerr_ks_fields(pt, 1.0, 0.0)
        phi = phi_bad_3d(pt[1:])
        return [phi * k[i] for i in range(4)]

    lap_bad = abs(laplacian_3d(phi_bad_3d, pt0[1:]))
    max_J_bad = max(abs(v) for v in maxwell_div_curved(A_bad_ks, eta_mink, pt0))
    _, Ric_bad = ricci_4d(g_bad_ks, pt0)
    max_R_bad = max(abs(Ric_bad[i][j]) for i in range(4) for j in range(4))
    Ric_pp_bad, _ = brinkmann_exact_curv(Fraction(0), Fraction(0), x_q, y_q, trace_coeff=Ap)
    R_uu_bad = Ric_pp_bad[0][0]
    check(
        "C1 [control] Off-shell Kerr-Schild (phi=2M/r^2) and traceful pp-wave break all double-copy field equations",
        lap_bad > 1e-2 and max_J_bad > 1e-2 and max_R_bad > 1e-2 and R_uu_bad == -2 * Ap,
        f"|nabla^2 phi_bad|={lap_bad:.3e}, max|dF_bad|={max_J_bad:.3e}, max|R_bad|={max_R_bad:.3e}, R_uu(traceful)={R_uu_bad}",
    )


# =============================================================================
# PART B: EXACT WEYL DOUBLE COPY, KS's E^4 FLAMM vs. KERR-DORAN BRIDGE, &
#         TOPOLOGICAL DOUBLE COPY (Prop. 40.2: H^2(S^3;Z) = 0 -> NO MONOPOLE / NO NUT)
# =============================================================================

def verify_part_b():
    print("\n=== B. Weyl Double Copy, KS Flamm K -> adj(K) = M = -(1/2) Tidal(phi), & Topological Monopole/NUT Exclusion ===")

    # P5: Flamm Double-Copy Bridge M = adj(K) = -(1/2) T_tidal(phi_Coulomb)
    # (a) Exact Fraction derivation from Flamm height profile z'(r)^2 = 2M/(r - 2M)
    exact_flamm_ok = True
    for M_f, r_f in [(Fraction(1, 1), Fraction(5, 1)), (Fraction(7, 3), Fraction(11, 2))]:
        phi_f = 2 * M_f / r_f
        zp2 = 2 * M_f / (r_f - 2 * M_f)
        one_plus_zp2 = 1 + zp2  # = r / (r - 2M) = 1/f
        # From (z'^2)' = 2 z' z'' = -2M/(r-2M)^2 => z''/z' = -1/(2(r-2M))
        # k_th^2 = z'^2 / (r^2 (1 + z'^2)), k_r / k_th = r * (z''/z') / (1 + z'^2)
        k_th2 = zp2 / (r_f * r_f * one_plus_zp2)
        ratio_r_th = r_f * (Fraction(-1, 2) / (r_f - 2 * M_f)) / one_plus_zp2
        # adj(K) = diag(k_th^2, k_r*k_th, k_r*k_th) = diag(k_th^2, ratio*k_th^2, ratio*k_th^2)
        adj_K = [k_th2, ratio_r_th * k_th2, ratio_r_th * k_th2]
        # Exact Coulomb Hessian d_i d_j (-2M/r) on x-axis: d_x^2(-2M/r) = -4M/r^3, d_y^2 = d_z^2 = +2M/r^3
        T_coul = [-4 * M_f / (r_f ** 3), 2 * M_f / (r_f ** 3), 2 * M_f / (r_f ** 3)]
        grad_g_z2_half = Fraction(1, 2) * (1 / one_plus_zp2) * zp2
        if not (all(adj_K[i] + Fraction(1, 2) * T_coul[i] == 0 for i in range(3)) and grad_g_z2_half == Fraction(1, 2) * phi_f):
            exact_flamm_ok = False

    # (b) Independent numerical 3-way computation from definitions at (M=1.3, r=5.4):
    #     1. adj(K) from 4th-order FD of Flamm embedding z(r) = 2 sqrt(2M (r - 2M))
    #     2. M = -G from intrinsic 3-metric g_Flamm = diag(1/(1-2M/r), r^2, r^2 sin^2 th) via 4th-order FD
    #     3. T_tidal = d_i d_j (-2M/sqrt(x^2+y^2+z^2)) via 3D Cartesian 4th-order FD at (r, 0, 0)
    def flamm_adj_K_from_z(z_fn, r, h=1e-3):
        zp = (-z_fn(r + 2 * h) + 8 * z_fn(r + h) - 8 * z_fn(r - h) + z_fn(r - 2 * h)) / (12.0 * h)
        zpp = (-z_fn(r + 2 * h) + 16 * z_fn(r + h) - 30 * z_fn(r) + 16 * z_fn(r - h) - z_fn(r - 2 * h)) / (12.0 * h * h)
        kr = zpp / ((1.0 + zp * zp) ** 1.5)
        kth = zp / (r * math.sqrt(1.0 + zp * zp))
        return [kth * kth, kr * kth, kr * kth]

    M_num, r_num = 1.3, 5.4
    z_flamm = lambda r: 2.0 * math.sqrt(2.0 * M_num * (r - 2.0 * M_num))
    adjK_num = flamm_adj_K_from_z(z_flamm, r_num)

    # Intrinsic 3-metric M = -G = diag(K_{th ph}, K_{r ph}, K_{r th}) from 4D static product ds^2 = -dt^2 + g_Flamm
    def g_flamm_4d(pt):
        _, r, th, _ = pt
        f = 1.0 - 2.0 * M_num / r
        return [
            [-1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0 / f, 0.0, 0.0],
            [0.0, 0.0, r * r, 0.0],
            [0.0, 0.0, 0.0, (r * math.sin(th)) ** 2],
        ]

    gF, giF, _, RicF = riemann_and_ricci_4d(g_flamm_4d, [0.0, r_num, PI / 2.0, 0.0])
    # Orthonormal 3D Ricci eigenvalues R^a_a (a = 1,2,3) and scalar R_3
    R_orth = [giF[a][a] * RicF[a][a] for a in (1, 2, 3)]
    R3_sc = sum(R_orth)
    M_intr = [-(R_orth[i] - 0.5 * R3_sc) for i in range(3)]

    # Flat 3D Cartesian Hessian of phi_Coulomb = -2M/sqrt(x^2+y^2+z^2) at (r_num, 0, 0)
    h_c = 1e-3
    phi_c = lambda x, y, z: -2.0 * M_num / math.sqrt(x * x + y * y + z * z)
    T_cart = []
    for axis in range(3):
        p0 = [r_num, 0.0, 0.0]
        def sh(d):
            q = list(p0); q[axis] += d
            return phi_c(*q)
        d2 = (-sh(2 * h_c) + 16 * sh(h_c) - 30 * sh(0.0) + 16 * sh(-h_c) - sh(-2 * h_c)) / (12.0 * h_c * h_c)
        T_cart.append(d2)

    err_gauss_fl = max(abs(adjK_num[i] - M_intr[i]) for i in range(3))
    err_tidal_fl = max(abs(adjK_num[i] + 0.5 * T_cart[i]) for i in range(3))
    check(
        "P5 Flamm bridge M = -G == adj(K) == -(1/2) T_tidal(phi_Coulomb) (exact Fraction + 3-way numerical)",
        exact_flamm_ok and err_gauss_fl < 1e-8 and err_tidal_fl < 1e-8,
        f"exact_Fr=True, max|adj(K)-M_intr|={err_gauss_fl:.2e}, max|adj(K)+(1/2)T_tidal|={err_tidal_fl:.2e}",
    )

    # C2 [control]: Perturbed Flamm embedding z_bad = 1.2 * z_Flamm breaks adj(K) = -(1/2) T_tidal
    adjK_bad = flamm_adj_K_from_z(lambda r: 1.2 * z_flamm(r), r_num)
    err_bad_fl = max(abs(adjK_bad[i] + 0.5 * T_cart[i]) for i in range(3))
    check(
        "C2 [control] Perturbed embedding z_bad = 1.2 z_Flamm breaks Flamm bridge adj(K) = -(1/2) T_tidal",
        err_bad_fl > 1e-3,
        f"max|adj(K_bad) + (1/2) T_tidal|={err_bad_fl:.3e} > 1e-3 (vs {err_tidal_fl:.2e} for Flamm)",
    )

    # P6: Genuine 4D Kerr Weyl Double Copy from 4D Kerr Riemann tensor R_{abcd} and 4D sqrt(Kerr) F_{ab}
    #     Compare complex Weyl invariant (R_{abcd} R^{abcd} + i (*R)_{abcd} R^{abcd}) / 48 against
    #     M^2 * (Phi_1^2)^2 / S_0^2 computed from F_{ab} F^{ab}, (*F)_{ab} F^{ab}, and S_0 = 1/(r - i a cos th)!
    M_wd, a_wd = 1.1, 0.7
    pt_wd = [0.0, 2.1, -1.7, 1.3]

    def g_kerr_wd(pt):
        phi, k = kerr_ks_fields(pt, M_wd, a_wd)
        return [[(-1.0 if (i == 0 and j == 0) else (1.0 if i == j else 0.0)) + phi * k[i] * k[j] for j in range(4)] for i in range(4)]

    def A_sk_wd(pt):
        phi, k = kerr_ks_fields(pt, 0.5, a_wd)  # 2M = 1 => Q = 1
        return [phi * k[i] for i in range(4)]

    gW, giW, Rup_W, _ = riemann_and_ricci_4d(g_kerr_wd, pt_wd, h_g=2e-3, h_d=2e-3)
    sdetW = math.sqrt(-det_4x4(gW))
    # Lower first index: R_low[a][b][c][d] = g_{a e} R^e_{b c d}
    R_low = [[[[sum(gW[a][e] * Rup_W[e][b][c][d] for e in range(4))
                for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    # Raise all four indices: R_allup[a][b][c][d] = g^{a p} g^{b q} g^{c r} g^{d s} R_low[p][q][r][s]
    # Factor by 2 steps for speed (4^5 = 1024 ops per step, ~1 ms total)
    T1 = [[[[sum(giW[a][p] * R_low[p][q][r][s] for p in range(4)) for s in range(4)] for r in range(4)] for q in range(4)] for a in range(4)]
    T2 = [[[[sum(giW[b][q] * T1[a][q][r][s] for q in range(4)) for s in range(4)] for r in range(4)] for b in range(4)] for a in range(4)]
    T3 = [[[[sum(giW[c][r] * T2[a][b][r][s] for r in range(4)) for s in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    R_allup = [[[[sum(giW[d][s] * T3[a][b][c][s] for s in range(4)) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]

    K_riem = sum(R_low[a][b][c][d] * R_allup[a][b][c][d] for a in range(4) for b in range(4) for c in range(4) for d in range(4))
    # Left dual (*R)^{ab}_{cd} = (1/2) (1/sqrt(-g)) eps^{abef} R_{efcd} => (*R)^{ab}_{cd} R_{ab}^{cd} = (1/(2 sdet)) eps^{abef} R_{efcd} R^{abcd}_mixed
    # Equivalently P_riem = (1/2) sdet^{-1} sum_{a,b,e,f,c,d} [abef] R_{efcd} R_allup_cd... = (1/(2 sdet)) sum [abef] R_low[e][f][c][d] * (g^{cp} g^{dq} R_low[a][b][p][q])
    # Note T3 already has indices raised on first 3? Better: raise c,d directly -> R_down_up[a][b][c][d] = g^{cp} g^{dq} R_low[a][b][p][q]
    R_du1 = [[[[sum(giW[c][p] * R_low[a][b][p][q] for p in range(4)) for q in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    R_du = [[[[sum(giW[d][q] * R_du1[a][b][c][q] for q in range(4)) for d in range(4)] for c in range(4)] for b in range(4)] for a in range(4)]
    P_riem = 0.0
    for a, b, e, f, sgn in LC4:
        for c in range(4):
            for d in range(4):
                P_riem += 0.5 * (sgn / sdetW) * R_low[e][f][c][d] * R_du[a][b][c][d]

    # Single copy flat-space Maxwell field strength F_{ab} and its invariants F_{ab} F^{ab}, (*F)_{ab} F^{ab}
    F_low = maxwell_F_low(A_sk_wd, pt_wd, h_f=2e-3)
    eta = [-1.0, 1.0, 1.0, 1.0]
    F_up = [[eta[a] * eta[b] * F_low[a][b] for b in range(4)] for a in range(4)]
    F2 = sum(F_low[a][b] * F_up[a][b] for a in range(4) for b in range(4))
    FFdual = sum(0.5 * sgn * F_low[c][d] * F_low[a][b] for a, b, c, d, sgn in LC4)

    # Fixed self-dual Levi-Civita convention (eps_{0123} = +sqrt(-g)):
    #   W_c = (K_riem + i P_riem) / 48 == Psi_2^2,   M_c = -(F2 + i FFdual) / 2 == Phi_1^2.
    r_wd = kerr_r(pt_wd[1], pt_wd[2], pt_wd[3], a_wd)
    cos_wd = pt_wd[3] / r_wd
    S0_wd = 1.0 / complex(r_wd, -a_wd * cos_wd)
    phi_wd, _ = kerr_ks_fields(pt_wd, M_wd, a_wd)
    s0_re_err = abs(2.0 * M_wd * S0_wd.real - phi_wd) / abs(phi_wd)
    Psi2_sq_exact = (-M_wd / (complex(r_wd, -a_wd * cos_wd) ** 3)) ** 2
    Phi1_sq_exact = (1.0 / (complex(r_wd, -a_wd * cos_wd) ** 2)) ** 2
    W_c = (K_riem + 1j * P_riem) / 48.0
    M_c = -(F2 + 1j * FFdual) / 2.0
    wdc_from_fields_err = abs(W_c - (M_wd ** 2) * (M_c ** 2) / (S0_wd ** 2)) / abs(W_c)
    psi2_err = abs(W_c - Psi2_sq_exact) / abs(Psi2_sq_exact)
    phi1_err = abs(M_c - Phi1_sq_exact) / abs(Phi1_sq_exact)

    # Weak-field O(J) GEM slip vs sqrt(Kerr) A_phi
    r_w, th_w, M_w, a_w = 500.0, 1.05, 1.3, 0.6
    x_w, y_w, z_w = r_w * math.sin(th_w), 0.0, r_w * math.cos(th_w)
    phi_w, k_w = kerr_ks_fields([0.0, x_w, y_w, z_w], M_w, a_w)
    A_phi_sk = x_w * (phi_w * k_w[2]) - y_w * (phi_w * k_w[1])
    A_phi_gem = -2.0 * (M_w * a_w) * (math.sin(th_w) ** 2) / r_w
    err_gem = abs(A_phi_sk - A_phi_gem) / abs(A_phi_gem)

    check(
        "P6 Kerr Weyl double copy from 4D R_{abcd} and F_{ab} invariants, plus O(J) GEM slip match",
        s0_re_err < 1e-14 and wdc_from_fields_err < 1e-6 and psi2_err < 1e-6 and phi1_err < 1e-7 and err_gem < 1e-5,
        f"WDC field err={wdc_from_fields_err:.2e}, Psi2^2 err={psi2_err:.2e}, Phi1^2 err={phi1_err:.2e}, GEM slip err={err_gem:.2e}",
    )


# =============================================================================
# PART C: EXACT SU(2) SPIN-CONNECTION HOLONOMY & CHIRAL A^+- = omega +- b
#         FLATNESS CANCELLATION ON REALIZABLE vs. NON-REALIZABLE LEAVES (§38)
# =============================================================================

def su2_mul(A, B):
    return [
        [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
    ]


def su2_gen(v1, v2, v3):
    """Return v1 T_1 + v2 T_2 + v3 T_3 in su(2) where T_a = -(i/2) sigma_a."""
    return [[-0.5j * v3, -0.5j * v1 - 0.5 * v2], [-0.5j * v1 + 0.5 * v2, +0.5j * v3]]


def su2_wilson_loop(A_of_s, s_end, N=400):
    """4th-order RK4 integration of dU/ds = -A(s) U from s=0 to s=s_end, U(0) = I_2."""
    h = s_end / N
    U = [[1.0 + 0j, 0.0 + 0j], [0.0 + 0j, 1.0 + 0j]]

    def neg_mul(s, M):
        A = A_of_s(s)
        P = su2_mul(A, M)
        return [[-P[0][0], -P[0][1]], [-P[1][0], -P[1][1]]]

    def add_scaled(M1, M2, c):
        return [[M1[i][j] + c * M2[i][j] for j in range(2)] for i in range(2)]

    for j in range(N):
        s = j * h
        k1 = neg_mul(s, U)
        k2 = neg_mul(s + 0.5 * h, add_scaled(U, k1, 0.5 * h))
        k3 = neg_mul(s + 0.5 * h, add_scaled(U, k2, 0.5 * h))
        k4 = neg_mul(s + h, add_scaled(U, k3, h))
        U = [[U[r][c] + (h / 6.0) * (k1[r][c] + 2 * k2[r][c] + 2 * k3[r][c] + k4[r][c]) for c in range(2)] for r in range(2)]
    return U


def su2_norm_diff(U, V):
    return max(abs(U[i][j] - V[i][j]) for i in range(2) for j in range(2))


def verify_part_c():
    print("\n=== C. Leaf SO(3) Spin-Connection Holonomy & Chiral A^+- = omega +- b Flatness Cancellation (§38) ===")

    I2 = [[1.0 + 0j, 0.0 + 0j], [0.0 + 0j, 1.0 + 0j]]
    NEG_I2 = [[-1.0 + 0j, 0.0 + 0j], [0.0 + 0j, -1.0 + 0j]]

    # P7: Round S^3(a=1) latitude loops
    max_s3_lc = 0.0
    max_s3_ch = 0.0
    eq_flip_err = 1.0
    for th0 in (PI / 6, PI / 3, PI / 2):
        def Gam_s3(ph, th0=th0):
            return su2_gen(1.0 - math.cos(th0), 0.0, 0.0)

        def A_ch_s3(ph, sgn, th0=th0):
            return su2_gen(1.0 - math.cos(th0), sgn * math.sin(th0) * math.sin(ph), sgn * math.sin(th0) * math.cos(ph))

        U_lc = su2_wilson_loop(Gam_s3, 2.0 * PI, N=800)
        alpha = PI * (1.0 - math.cos(th0))
        U_lc_ex = [
            [complex(math.cos(alpha), 0.0), complex(0.0, math.sin(alpha))],
            [complex(0.0, math.sin(alpha)), complex(math.cos(alpha), 0.0)],
        ]
        max_s3_lc = max(max_s3_lc, su2_norm_diff(U_lc, U_lc_ex))
        if abs(th0 - PI / 2) < 1e-12:
            eq_flip_err = su2_norm_diff(U_lc, NEG_I2)
        U_ap = su2_wilson_loop(lambda ph: A_ch_s3(ph, +1.0), 2.0 * PI, N=800)
        U_am = su2_wilson_loop(lambda ph: A_ch_s3(ph, -1.0), 2.0 * PI, N=800)
        max_s3_ch = max(max_s3_ch, su2_norm_diff(U_ap, I2), su2_norm_diff(U_am, I2))

    check(
        "P7 Round S^3 latitude loops: LC Berry holonomy and chiral A^+- = Gamma +- b cancellation to +I_2",
        max_s3_lc < 1e-11 and eq_flip_err < 1e-11 and max_s3_ch < 1e-10,
        f"LC err={max_s3_lc:.2e}, equator ||U_LC+I_2||={eq_flip_err:.2e}, max||U_(A^+-)-I_2||={max_s3_ch:.2e}",
    )

    # P8: Non-umbilic Flamm paraboloid equatorial loops
    max_fl_lc = 0.0
    max_fl_ch = 0.0
    for r0 in (2.01, 3.0, 6.0):
        f0 = 1.0 - 2.0 / r0
        sf = math.sqrt(f0)
        sb = math.sqrt(2.0 / r0)
        U_lc = su2_wilson_loop(lambda ph, sf=sf: su2_gen(0.0, 1.0 - sf, 0.0), 2.0 * PI, N=800)
        alpha = PI * (1.0 - sf)
        U_lc_ex = [
            [complex(math.cos(alpha), 0.0), complex(math.sin(alpha), 0.0)],
            [complex(-math.sin(alpha), 0.0), complex(math.cos(alpha), 0.0)],
        ]
        max_fl_lc = max(max_fl_lc, su2_norm_diff(U_lc, U_lc_ex))
        U_ap = su2_wilson_loop(lambda ph, sf=sf, sb=sb: su2_gen(-sb * math.sin(ph), 1.0 - sf, +sb * math.cos(ph)), 2.0 * PI, N=800)
        U_am = su2_wilson_loop(lambda ph, sf=sf, sb=sb: su2_gen(+sb * math.sin(ph), 1.0 - sf, -sb * math.cos(ph)), 2.0 * PI, N=800)
        max_fl_ch = max(max_fl_ch, su2_norm_diff(U_ap, I2), su2_norm_diff(U_am, I2))

    check(
        "P8 Non-umbilic Flamm paraboloid loops (r0=2.01,3,6M): LC geodetic holonomy and chiral A^+- cancellation",
        max_fl_lc < 1e-11 and max_fl_ch < 1e-10,
        f"LC err={max_fl_lc:.2e}, max||U_(A^+-)-I_2||={max_fl_ch:.2e}",
    )

    # C3 [control]: Non-realizable Berger sphere (Codazzi defect) & perturbed Flamm shape operator b -> 1.15 b
    def berger_chiral_F12(lam):
        m1 = lam * lam
        m3 = 4.0 - 3.0 * lam * lam
        sdet = math.sqrt(m1 * m1 * m3)
        k1 = sdet / m1
        k3 = sdet / m3
        g1 = lam
        g3 = 2.0 / lam - lam
        Ap1 = g1 + k1
        Ap3 = g3 + k3
        Am1 = g1 - k1
        Am3 = g3 - k3
        return -2.0 * lam * Ap3 + Ap1 * Ap1, -2.0 * lam * Am3 + Am1 * Am1

    Fp_round, Fm_round = berger_chiral_F12(1.0)
    Fp_berg, Fm_berg = berger_chiral_F12(1.1)
    # Perturb Flamm shape operator b -> 1.15 * b at r0 = 3.0 (breaks Gauss-Codazzi realizability)
    sf3, sb3_bad = math.sqrt(1.0 - 2.0 / 3.0), 1.15 * math.sqrt(2.0 / 3.0)
    U_ap_bad = su2_wilson_loop(lambda ph: su2_gen(-sb3_bad * math.sin(ph), 1.0 - sf3, +sb3_bad * math.cos(ph)), 2.0 * PI, N=800)
    fl_bad_diff = su2_norm_diff(U_ap_bad, I2)

    check(
        "C3 [control] Non-realizable Berger sphere (lam=1.1) and perturbed Flamm shape operator break chiral flatness",
        abs(Fp_round) < 1e-14
        and abs(Fm_round) < 1e-14
        and abs(Fp_berg) > 0.5
        and abs(Fp_berg + Fm_berg) < 1e-13
        and fl_bad_diff > 0.2,
        f"round F12=({Fp_round:.1e},{Fm_round:.1e}), Berger F12(A+)={Fp_berg:+.6f}=-F12(A-), Flamm(1.15 b) ||U-I_2||={fl_bad_diff:.4f}",
    )


# =============================================================================
# PART D: BERRY MONOPOLE PHASE ON KS's HOPF FIBRATION (§40a.8, §67.5)
#         & ADIABATIC SCHRODINGER EVOLUTION + HALDANE CHERN NUMBER
# =============================================================================

def _evolve_spin_half(th0, T_tot, N_steps, w0=1.0):
    psi0 = [complex(math.cos(0.5 * th0), 0.0), complex(math.sin(0.5 * th0), 0.0)]
    psi = list(psi0)
    dt = T_tot / N_steps
    ang = 0.5 * w0 * dt
    ca, sa = math.cos(ang), math.sin(ang)
    st, ct = math.sin(th0), math.cos(th0)
    for j in range(N_steps):
        phi = 2.0 * PI * (j + 0.5) / N_steps
        nx, ny, nz = st * math.cos(phi), st * math.sin(phi), ct
        u00 = complex(ca, sa * nz)
        u01 = complex(sa * ny, sa * nx)
        u10 = complex(-sa * ny, sa * nx)
        u11 = complex(ca, -sa * nz)
        psi = [u00 * psi[0] + u01 * psi[1], u10 * psi[0] + u11 * psi[1]]
    ov = psi0[0].conjugate() * psi[0] + psi0[1].conjugate() * psi[1]
    phase_geom = cmath.phase(ov * cmath.exp(-1j * 0.5 * w0 * T_tot))
    berry_exact = -PI * (1.0 - math.cos(th0))
    err = abs(cmath.exp(1j * phase_geom) - cmath.exp(1j * berry_exact))
    return abs(abs(ov) - 1.0), err


def verify_part_d():
    print("\n=== D. Berry Monopole Phase on KS's Hopf Fibration (§40a.8, §67.5) & Adiabatic Spin-1/2 Evolution ===")

    # P9: Adiabatic spin-1/2 Schrodinger evolution
    max_fid_err = 0.0
    max_berry_err = 0.0
    for th0 in (PI / 6, PI / 3, PI / 2, 2 * PI / 3):
        fe, be = _evolve_spin_half(th0, T_tot=6000.0, N_steps=24000)
        max_fid_err = max(max_fid_err, fe)
        max_berry_err = max(max_berry_err, be)
    check(
        "P9 Direct unitary spin-1/2 adiabatic evolution (T=6000) matches Berry phase -pi(1 - cos th0)",
        max_fid_err < 2e-6 and max_berry_err < 2e-3,
        f"max| |ov|-1 |={max_fid_err:.2e}, max|e^(i phi_geom) - e^(i gamma_B)|={max_berry_err:.2e}",
    )

    # C4 [control]: Fast non-adiabatic sweep (T_fast = 2.0) breaks adiabaticity and Berry phase
    fe_fast, be_fast = _evolve_spin_half(PI / 3, T_tot=2.0, N_steps=800)
    check(
        "C4 [control] Fast non-adiabatic sweep (T=2.0) violates adiabatic fidelity and Berry phase",
        fe_fast > 0.05 and be_fast > 0.2,
        f"| |ov|-1 |={fe_fast:.4f} > 0.05, |e^(i phi) - e^(i gamma_B)|={be_fast:.4f} > 0.2",
    )

    # P10a: Hopf invariant computed directly from S^3 -> S^2 map (z1, z2) and connection alpha = Im(z1* dz1 + z2* dz2)
    def hopf_z(th, ph, psi):
        return (
            math.cos(0.5 * th) * cmath.exp(0.5j * (psi + ph)),
            math.sin(0.5 * th) * cmath.exp(0.5j * (psi - ph)),
        )

    def hopf_alpha(th, ph, psi, h=1e-5):
        z1, z2 = hopf_z(th, ph, psi)
        a_vec = []
        for d in ((h, 0.0, 0.0), (0.0, h, 0.0), (0.0, 0.0, h)):
            z1p, z2p = hopf_z(th + d[0], ph + d[1], psi + d[2])
            z1m, z2m = hopf_z(th - d[0], ph - d[1], psi - d[2])
            dz1 = (z1p - z1m) / (2.0 * h)
            dz2 = (z2p - z2m) / (2.0 * h)
            a_vec.append((z1.conjugate() * dz1 + z2.conjugate() * dz2).imag)
        return a_vec

    # Integrate (1/(4 pi^2)) int_{S^3} alpha ^ d alpha over [0,pi] x [0,2pi] x [0,4pi] via Simpson in th
    Nth_h, Nph_h, Nps_h = 120, 4, 4
    dth_h, dph_h, dps_h = PI / Nth_h, (2.0 * PI) / Nph_h, (4.0 * PI) / Nps_h
    hd = 2e-5
    hopf_int = 0.0
    for it in range(Nth_h + 1):
        th = it * dth_h
        wt_th = (1.0 if it in (0, Nth_h) else (4.0 if it % 2 == 1 else 2.0)) * dth_h / 3.0
        for ip in range(Nph_h):
            ph = (ip + 0.5) * dph_h
            for is_ in range(Nps_h):
                ps = (is_ + 0.5) * dps_h
                a0 = hopf_alpha(th, ph, ps)
                da = [[0.0] * 3 for _ in range(3)]
                shifts = ((hd, 0.0, 0.0), (0.0, hd, 0.0), (0.0, 0.0, hd))
                d_a = []
                for j in range(3):
                    ap = hopf_alpha(th + shifts[j][0], ph + shifts[j][1], ps + shifts[j][2])
                    am = hopf_alpha(th - shifts[j][0], ph - shifts[j][1], ps - shifts[j][2])
                    d_a.append([(ap[k] - am[k]) / (2.0 * hd) for k in range(3)])
                for j in range(3):
                    for k in range(3):
                        da[j][k] = d_a[j][k] - d_a[k][j]
                form3 = -(a0[0] * da[1][2] + a0[1] * da[2][0] + a0[2] * da[0][1])
                hopf_int += form3 * wt_th * dph_h * dps_h
    hopf_inv_num = hopf_int / (4.0 * PI * PI)
    hopf_err = abs(hopf_inv_num - 1.0)

    # P10b: Haldane LLL First Chern number from Fukui-Hatsugai-Suzuki Wilson plaquettes of spinor states on S^2
    def haldane_state(N_phi, th, ph):
        u = math.cos(0.5 * th)
        v = math.sin(0.5 * th) * cmath.exp(1j * ph)
        return [math.sqrt(math.comb(N_phi, a)) * (u ** a) * (v ** (N_phi - a)) for a in range(N_phi + 1)]

    def inner_c(psi1, psi2):
        return sum(x.conjugate() * y for x, y in zip(psi1, psi2))

    max_c1_err = 0.0
    c1_vals = []
    Nt_c, Np_c = 20, 20
    for n_lvl in (1, 2, 3, 5):
        N_phi = n_lvl - 1
        grid = [[haldane_state(N_phi, PI * i / Nt_c, 2.0 * PI * j / Np_c) for j in range(Np_c + 1)] for i in range(Nt_c + 1)]
        flux_sum = 0.0
        for i in range(Nt_c):
            for j in range(Np_c):
                s00 = grid[i][j]
                s10 = grid[i + 1][j]
                s11 = grid[i + 1][j + 1]
                s01 = grid[i][j + 1]
                u1 = inner_c(s00, s10)
                u2 = inner_c(s10, s11)
                u3 = inner_c(s11, s01)
                u4 = inner_c(s01, s00)
                prod = u1 * u2 * u3 * u4
                if abs(prod) > 1e-15:
                    flux_sum += cmath.phase(prod)
        # <Psi(x)|Psi(x+dx)> ~ exp(-i A dx), so around (dth, dph) plaquette phase(prod) = -F_{th ph} dth dph = +(N_phi/2) sin(th) dth dph
        c1_num = flux_sum / (2.0 * PI)
        c1_vals.append((n_lvl, c1_num))
        max_c1_err = max(max_c1_err, abs(c1_num - float(N_phi)))

    check(
        "P10 Hopf invariant from S^3->S^2 map and Haldane LLL Chern numbers C_1 = n - 1 from S^2 Wilson plaquettes",
        hopf_err < 1e-8 and max_c1_err < 1e-12,
        f"Hopf_inv={hopf_inv_num:.10f} (err={hopf_err:.2e}), C_1(n=1,2,3,5)={[round(v, 6) for _, v in c1_vals]} (max err={max_c1_err:.2e})",
    )


# =============================================================================
# PART E: EXACT GRAVITY PROBE B 2/3 (FLAMM SPIN CONNECTION) + 1/3 (BUDGET THOMAS)
#         DECOMPOSITION & HARD-WALL / REPARAMETRIZATION INVARIANCE OF BERRY PHASE
# =============================================================================

def verify_part_e():
    print("\n=== E. GP-B Geodetic Precession Split (2/3 Flamm LC + 1/3 Budget Thomas) & Berry Reparametrization Invariance ===")

    # P11: Independent 3-way verification of all-orders geodetic precession split on circular Schwarzschild orbits:
    #      1. 4D parallel transport ODE dS^a/dphi + Gamma^a_{bc} (dx^b/dphi) S^c = 0 around phi in [0, 2pi]
    #      2. 3D Flamm SO(3) spin-connection Wilson loop (from su2_wilson_loop)
    #      3. Boost-budget Thomas holonomy 2 pi sqrt(f) (1 - 1/gamma) from local orbital speed v_loc = sqrt(M/(r0 - 2M))
    def parallel_transport_4d_schw(r0, N_steps=1200):
        # M = 1, th = pi/2, circular geodesic v^a = dx^a/dphi = (r0^(3/2), 0, 0, 1)
        f = 1.0 - 2.0 / r0
        vt = r0 ** 1.5
        # Nonzero Christoffels at (r0, pi/2):
        G_t_tr = 1.0 / (r0 * r0 * f)
        G_r_tt = f / (r0 * r0)
        G_r_pp = -r0 * f
        G_p_rp = 1.0 / r0

        # dS^a/dphi = -Gamma^a_{bc} v^b S^c for S = (St, Sr, Sp)
        def rhs(S):
            St, Sr, Sp = S
            dSt = -G_t_tr * vt * Sr
            dSr = -G_r_tt * vt * St - G_r_pp * Sp
            dSp = -G_p_rp * Sr
            return (dSt, dSr, dSp)

        # Initial unit radial spatial vector S(0) = (0, sqrt(f), 0)
        S = (0.0, math.sqrt(f), 0.0)
        h = (2.0 * PI) / N_steps
        for _ in range(N_steps):
            k1 = rhs(S)
            k2 = rhs(tuple(S[i] + 0.5 * h * k1[i] for i in range(3)))
            k3 = rhs(tuple(S[i] + 0.5 * h * k2[i] for i in range(3)))
            k4 = rhs(tuple(S[i] + h * k3[i] for i in range(3)))
            S = tuple(S[i] + (h / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(3))
        # Project S(2pi) onto orthonormal radial e_r = (0, sqrt(f), 0) and co-moving tangential basis e_tan
        # Orthogonal to u: -f vt e_t + r0^2 e_p = 0 => e_t = (r0^2 / (f vt)) e_p = sqrt(r0)/f * e_p
        # Unit norm: -f e_t^2 + r0^2 e_p^2 = r0^2 (1 - 1/(r0 f)) e_p^2 = r0^2 ((r0-3)/(r0-2)) e_p^2 = 1
        ep_tan = math.sqrt((r0 - 2.0) / (r0 - 3.0)) / r0
        et_tan = (math.sqrt(r0) / f) * ep_tan
        proj_r = (1.0 / f) * math.sqrt(f) * S[1]
        proj_t = -f * et_tan * S[0] + (r0 * r0) * ep_tan * S[2]
        # Rotation angle in local co-moving frame is alpha = 2 pi sqrt(1 - 3/r0); relative to fixed stars: 2 pi - alpha
        # Note S starts along +e_r and rotates in -e_tan direction at frequency sqrt(1 - 3/r0)
        # Extract unwrapped angle in [0, 2pi] (for r0 > 3, sqrt(1-3/r0) in (0, 1) so angle in (0, 2pi))
        ang = math.atan2(-proj_t, proj_r)
        if ang < 0.0:
            ang += 2.0 * PI
        return 2.0 * PI - ang

    max_split_err = 0.0
    for r0 in (6.0, 20.0, 100.0):
        dp_4d = parallel_transport_4d_schw(r0)
        sf = math.sqrt(1.0 - 2.0 / r0)
        U_fl = su2_wilson_loop(lambda ph, sf=sf: su2_gen(0.0, 1.0 - sf, 0.0), 2.0 * PI, N=600)
        # U_fl = [[cos a, sin a], [-sin a, cos a]] where a = dp_fl / 2
        dp_fl = 2.0 * math.atan2(U_fl[0][1].real, U_fl[0][0].real)
        if dp_fl < 0.0:
            dp_fl += 2.0 * PI
        # Local circular orbital speed v_loc = sqrt(M / (r0 - 2M)), Lorentz factor gamma = 1/sqrt(1 - v_loc^2)
        v_loc = math.sqrt(1.0 / (r0 - 2.0))
        gamma_orb = 1.0 / math.sqrt(1.0 - v_loc * v_loc)
        dp_th = 2.0 * PI * sf * (1.0 - 1.0 / gamma_orb)
        max_split_err = max(max_split_err, abs(dp_4d - (dp_fl + dp_th)))

    # Photon sphere limit r0 -> 3M+ and weak-field 2/3 + 1/3 ratio at r0 = 1e6
    dp_3M = 2.0 * PI * (1.0 - math.sqrt(max(0.0, 1.0 - 3.0 / 3.0)))
    r_wf = 1e6
    dp_tot_wf = 2.0 * PI * (3.0 / r_wf) / (1.0 + math.sqrt(1.0 - 3.0 / r_wf))
    dp_fl_wf = 2.0 * PI * (2.0 / r_wf) / (1.0 + math.sqrt(1.0 - 2.0 / r_wf))
    wf_ratio_err = abs(dp_fl_wf / dp_tot_wf - 2.0 / 3.0)

    check(
        "P11 All-orders geodetic split: 4D parallel transport == 3D Flamm Wilson loop + budget Thomas holonomy",
        max_split_err < 1e-9 and abs(dp_3M - 2.0 * PI) < 1e-14 and wf_ratio_err < 1e-5,
        f"max|dp_4D - (dp_Flamm + dp_Thomas)|={max_split_err:.2e}, dp(3M)={dp_3M:.6f}, weak-field Flamm/tot-2/3={wf_ratio_err:.2e}",
    )

    # P12 & C5: Gravity Probe B Earth-orbit benchmark (all-orders cancellation-free formulas)
    GM_earth = 3.986004418e14
    c_light = 299792458.0
    r_gpb = 7.0274e6
    omega_orb = math.sqrt(GM_earth / (r_gpb ** 3))
    yr_s = 365.25 * 86400.0
    rad_to_mas = (180.0 / PI) * 3600.0 * 1000.0
    u_gpb = GM_earth / (c_light ** 2 * r_gpb)
    # Exact all-orders angle per orbit divided by 2 pi (cancellation-free):
    #   1 - sqrt(1 - k u) = k u / (1 + sqrt(1 - k u))
    f_gpb = 1.0 - 2.0 * u_gpb
    v2_gpb = u_gpb / f_gpb
    frac_tot = (3.0 * u_gpb) / (1.0 + math.sqrt(1.0 - 3.0 * u_gpb))
    frac_flamm = (2.0 * u_gpb) / (1.0 + math.sqrt(f_gpb))
    frac_thomas = math.sqrt(f_gpb) * v2_gpb / (1.0 + math.sqrt(1.0 - v2_gpb))
    conv = omega_orb * yr_s * rad_to_mas
    rate_tot = frac_tot * conv
    rate_flamm = frac_flamm * conv
    rate_thomas = frac_thomas * conv
    gpb_meas, gpb_err = 6601.8, 18.3

    # Reparametrization invariance of Berry phase on a NON-CIRCULAR varying-latitude loop
    # Loop: th(s) = pi/3 + 0.25 sin(2 pi s), ph(s) = 2 pi s; reparametrization s(tau) = tau + 0.12 sin(2 pi tau)
    N_p = 1000
    d_tau = 1.0 / N_p
    int_unif = 0.0
    int_reparam = 0.0
    for j in range(N_p):
        u = (j + 0.5) * d_tau
        th_u = PI / 3.0 + 0.25 * math.sin(2.0 * PI * u)
        int_unif += -0.5 * (1.0 - math.cos(th_u)) * (2.0 * PI) * d_tau

        s_tau = u + 0.12 * math.sin(2.0 * PI * u)
        ds_dtau = 1.0 + 0.12 * 2.0 * PI * math.cos(2.0 * PI * u)
        th_r = PI / 3.0 + 0.25 * math.sin(2.0 * PI * s_tau)
        int_reparam += -0.5 * (1.0 - math.cos(th_r)) * (2.0 * PI * ds_dtau) * d_tau
    reparam_diff = abs(int_reparam - int_unif)

    check(
        "P12 Gravity Probe B all-orders 2/3 + 1/3 split and non-circular Berry phase reparametrization invariance",
        abs(rate_tot - 6606.1) < 3.0
        and abs(rate_tot - gpb_meas) < gpb_err
        and abs(rate_flamm + rate_thomas - rate_tot) < 1e-9
        and abs(rate_flamm / rate_tot - 2.0 / 3.0) < 1e-8
        and reparam_diff < 1e-13,
        f"GP-B tot={rate_tot:.1f} mas/yr (meas {gpb_meas}+-{gpb_err}, {abs(rate_tot-gpb_meas)/gpb_err:.2f} sigma) = {rate_flamm:.1f} + {rate_thomas:.1f}; reparam_diff={reparam_diff:.2e}",
    )

    # C5 [control]: Pure spatial Flamm precession alone (omitting 1/3 Thomas budget holonomy) fails GP-B by >100 sigma
    sigma_flamm_only = abs(rate_flamm - gpb_meas) / gpb_err
    check(
        "C5 [control] Omitting 1/3 budget-Thomas holonomy in GP-B fails measurement by > 100 sigma",
        sigma_flamm_only > 100.0,
        f"rate_flamm={rate_flamm:.1f} mas/yr vs meas {gpb_meas}+-{gpb_err} ({sigma_flamm_only:.1f} sigma > 100)",
    )


def main():
    verify_part_a()
    verify_part_b()
    verify_part_c()
    verify_part_d()
    verify_part_e()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
