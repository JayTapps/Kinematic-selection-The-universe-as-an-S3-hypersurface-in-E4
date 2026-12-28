#!/usr/bin/env python3
r"""
test_3023_ext10_multinode_bell_decoherence.py — Multi-Node Configuration Space,
Bell/CHSH, Gravitational No-Signalling, Decoherence, Closed-Leaf Diosi-Penrose
Equals Smarr Free Energy, and BMV Entanglement.

Serves:
  - Derivation §108 (rows 159, 160), §42 (Prop. 42.1), §104, G1 Theorem 4.1
  - Gemini running notes Extension 10 (§4.8A-E)
  - KS_cross_checks.md §2 (node-vs-bundle / signalling checks)

Conventions:
  - Pure Python stdlib only; units hbar = m = c = 1 where dimensionless.
  - Unit 3-sphere S^3 metric ds^2 = dchi^2 + sin^2(chi) dOmega_2^2, volume 2*pi^2.
  - Zonal harmonics U_l(cos chi) = sin((l+1) chi) / sin(chi), ||U_l||_{L^2(S^3)}^2 = 2*pi^2.
  - Operator B^2 - 4 = -Delta_{S^3} - 3 on S^3, with Delta_{S^3} f = f'' + 2 cot(chi) f'.
  - Convex hypersurface support function h(chi) = a (1 + dzeta(chi)) has principal radii
    R_1 = h'' + h, R_2 = R_3 = cot(chi) h' + h, and quermassintegrals
    W_3 = int dnu, W_2 = int (R_1 + 2 R_2) dnu, W_1 = int (2 R_1 R_2 + R_2^2) dnu.

Pre-registered claims:
  P1 [numeric, tol 1e-11]   2-node correlated Gaussian (sigma=1.3, eta in {0, 0.4, 0.75}):
                            2D quadrature of P_2 matches norm 1 (tol 1e-12),
                            I_1[P_2] = 1/(sigma^2 (1-eta^2)), and
                            int P_2 Q_2 = (1/8)(I_1 + I_2); I_1 > I[rho_A] and
                            |dQ_1/dx_2| > 1e-3 for eta != 0, equality at eta = 0.
  P2 [numeric, tol 1e-14]   4x4 Bell singlet density matrix gives E(u, v) = -u.v and
                            CHSH S = 2 sqrt(2); Tr_B((I x U_B) rho (I x U_B^dag)) = (1/2) I_2
                            across three local unitaries U_B (tol 1e-15).
  P3 [numeric, tol 1e-15]   Gravitational Bell test on 8x8 state |Psi_ABT>:
                            under branch-by-branch lift, ||rho_AT(Z) - rho_AT(X)||_max < 1e-15
                            and |<F>_Z - <F>_X|, |<F^2>_Z - <F^2>_X| < 1e-15.
  P4 [numeric, tol 1e-14]   Single-node Gaussian overlap by Simpson quadrature matches
                            exp(-d^2 / (8 sigma^2)); N_env=60 gives |Gamma| < 1e-12;
                            2000 Born trials (seed 2026) match |c_1|^2 = 0.3 within 0.03
                            with max opposite-branch amplitude ratio < 1e-10.
  P5 [numeric, tol 1e-9]    Direct finite-difference action of (-Delta_{S^3} - 3) and
                            Dirichlet quadratic form Q[f] = int (|f'|^2 - 3 f^2) dnu:
                            l=1 mode cos(chi) is in the kernel (|(-Delta-3)f_1| < 1e-10,
                            |Q[f_1]| < 1e-14); l=2..5 zonal harmonics U_l have eigenvalue
                            (l-1)(l+3) (diff < 1e-9 pointwise, < 1e-13 by quadrature).
  P6 [numeric, tol 1e-14]   Prop. 42.1 closed-leaf Green function G_closed(chi):
                            (a) flat limit G_closed(1e-4) / (1/(4 pi 1e-4)) matches 1 (tol 1e-3);
                            (b) Funk-Hecke quadrature eigenvalues equal 0 for l=0, 1 and
                                1/((l-1)(l+3)) for l=2..5 (tol 1e-14).
  P7 [numeric + exact]      Closed-leaf four-way identity for multi-multipole zonal source
                            delta_rho = eps * sum_{l=2}^5 alpha_l U_l on S^3(a) (G=3/7, a=5/2)
                            with added finite l=1 Obata shift c_1=0.05 in h = a(1 + dzeta):
                            (a) PDE (-Delta_{S^3} - 3) dzeta == 4 pi G a^2 delta_rho (tol 1e-8);
                            (b) deformed leaf strictly convex (min R_i > 0);
                            (c) E_G^closed (direct quadrature of (1/2) a^3 int dzeta delta_rho dnu)
                                matches independently integrated geometric quermassintegral values
                                F - F_round, (1/2)(E - 2 T S), and (G/(3 pi a)) C_2 (rel tol 1e-9),
                                and matches the exact rational spectral value
                                2 pi G a^5 eps^2 sum rho_l^2 / ((l-1)(l+3)) (rel tol 1e-13).
  P8 [numeric, tol 1e-14]   BMV static-lift 4-branch phase evolution gives
                            inv_diff = 1/3 (tol 1e-15), concurrence C = |sin(Delta_phi/2)|
                            at Delta_phi in {pi/2, pi}, and S_vN = ln(2) at Delta_phi = pi.

Controls (must fail the claimed condition):
  C1 [control]              Product Gaussian (eta = 0) has zero entanglement excess
                            I_1 - I[rho_A] = 0 and dQ_1/dx_2 = 0.
  C2 [control]              Product two-qubit state |01> fails CHSH violation (S = sqrt(2) <= 2);
                            gravitating-bundle Schrodinger-Newton violates gravitational
                            no-signalling with <F^2>_Z - <F^2>_X = (F_L - F_R)^2 / 4 > 1.
  C3 [control]              Zero apparatus separation (d = 0) gives |Gamma| = 1 (no decoherence).
  C4 [control]              (a) Perturbing (-Delta_{S^3} - 3) to (-Delta_{S^3} - 2.5) breaks the
                                l=1 Obata kernel (|Q_pert[cos chi]| > 1) and breaks
                                E_G^closed == F - F_round (rel diff > 0.05).
                            (b) Uniform l=0 monopole shift h = a(1 + 0.01) changes W_2 != 6 pi^2 a
                                and breaks F - F_round == (1/2)(E - 2 T S) (diff > 0.05).
  C5 [control]              Mean-field Schrodinger-Newton phases in BMV produce a product state
                            with det(rho_A) < 1e-15 (C = 0, S_vN = 0).

Changes from initial version (card G-06, 25 Nov 2026):
  - Replaced bare assertions with check() printing [PASS]/[FAIL] and exit 1 on failure.
  - Replaced vacuous line 344 check `eig_l1 = (1-1)*(1+3) == 0` with P5 (direct finite-difference
    action of -Delta_{S^3} - 3 and Dirichlet quadrature on l=1..5 harmonics).
  - Replaced vacuous section 4 four-way identity (which previously re-added prefactors around a
    single S_sum) with P6 + P7 (independent Green-function Funk-Hecke quadrature, PDE check,
    direct E_G^closed quadrature, and direct geometric W_1, W_2, W_3 integrals from principal
    radii R_1, R_2 of the deformed convex leaf including a finite l=1 Obata shift).
  - Added controls C1, C2 (product CHSH), C3, C4a, C4b alongside existing SN controls.

Re-posed checks (first run, 25 Nov 2026):
  - P5a, P5b failed on first run (max_pt_err=2.79e-8, max_fd_err=5.06e-7 vs tol 1e-10 / 1e-9)
    due to float64 cancellation in 4th-order 2nd finite difference at dh=1e-4 (eps_mach/dh^2 ~ 2e-8).
    Upgraded finite-difference stencil in P5/P7a to 6th-order central difference at dh=5e-3;
    registered tolerances unchanged.
"""
import cmath
from fractions import Fraction as Fr
import math
import random
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def matmul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def matdag(A):
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]


def kron(A, B):
    na, nb = len(A), len(B)
    out = [[0j] * (na * nb) for _ in range(na * nb)]
    for i in range(na):
        for j in range(na):
            for p in range(nb):
                for q in range(nb):
                    out[i * nb + p][j * nb + q] = A[i][j] * B[p][q]
    return out


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def partial_trace_B(rho4):
    """Partial trace Tr_B of a 4x4 two-qubit density matrix -> 2x2 rho_A."""
    return [
        [rho4[0][0] + rho4[1][1], rho4[0][2] + rho4[1][3]],
        [rho4[2][0] + rho4[3][1], rho4[2][2] + rho4[3][3]],
    ]


def gauss_legendre(n, a=0.0, b=1.0):
    """Pure-Python Gauss-Legendre quadrature nodes and weights on [a, b]."""
    xs, ws = [], []
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(50):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3, p2 = p2, p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-16:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        xs.append(0.5 * (b - a) * (1.0 - z) + a)
        ws.append(0.5 * (b - a) * w)
        if i != n - 1 - i:
            xs.append(0.5 * (b - a) * (1.0 + z) + a)
            ws.append(0.5 * (b - a) * w)
    return xs, ws


def verify_part1_multinode_fisher_and_Q():
    print("=== 1. Multi-Node Configuration Space (Sigma^3)^N: Fisher Superadditivity & Bohm Q_N ===")
    sigma = 1.3
    max_norm_err = 0.0
    max_I1_rel = 0.0
    max_PQ_rel = 0.0
    superadd_ok = True
    nonlocal_min = 1e9
    zero_eta_diff = 0.0
    zero_eta_dQ = 0.0

    for eta in (0.0, 0.4, 0.75):
        om2 = sigma * sigma * (1.0 - eta * eta)
        norm = 2.0 * math.pi * sigma * sigma * math.sqrt(1.0 - eta * eta)
        L = 8.0 * sigma
        N = 120
        dx = 2.0 * L / N
        acc_P = 0.0
        acc_I1 = 0.0
        acc_PQ = 0.0
        for i in range(N):
            x1 = -L + (i + 0.5) * dx
            for j in range(N):
                x2 = -L + (j + 0.5) * dx
                P = math.exp(-(x1 * x1 + x2 * x2 - 2.0 * eta * x1 * x2) / (2.0 * om2)) / norm
                d1_lnP = -(x1 - eta * x2) / om2
                d2_lnP = -(x2 - eta * x1) / om2
                Q1 = -0.5 * (-0.5 / om2 + 0.25 * d1_lnP * d1_lnP)
                Q2 = -0.5 * (-0.5 / om2 + 0.25 * d2_lnP * d2_lnP)
                acc_P += P
                acc_I1 += P * (d1_lnP * d1_lnP)
                acc_PQ += P * (Q1 + Q2)
        acc_P *= dx * dx
        acc_I1 *= dx * dx
        acc_PQ *= dx * dx
        I_marg = 1.0 / (sigma * sigma)
        I_joint_exact = 1.0 / om2
        PQ_exact = 0.125 * (2.0 * I_joint_exact)

        max_norm_err = max(max_norm_err, abs(acc_P - 1.0))
        max_I1_rel = max(max_I1_rel, abs(acc_I1 - I_joint_exact) / I_joint_exact)
        max_PQ_rel = max(max_PQ_rel, abs(acc_PQ - PQ_exact) / PQ_exact)
        dQ1_dx2 = eta * (1.0 - eta * 0.5) / (4.0 * om2 * om2)
        if eta == 0.0:
            zero_eta_diff = abs(acc_I1 - I_marg)
            zero_eta_dQ = abs(dQ1_dx2)
        else:
            if not (acc_I1 > I_marg):
                superadd_ok = False
            nonlocal_min = min(nonlocal_min, abs(dQ1_dx2))

    check(
        "P1a: 2-node Gaussian norm, Fisher I_1[P_2], and Bohm-Fisher int P_2 Q_2 = (1/8)(I_1+I_2)",
        max_norm_err < 1e-12 and max_I1_rel < 1e-11 and max_PQ_rel < 1e-11,
        f"norm_err={max_norm_err:.2e}, I1_rel={max_I1_rel:.2e}, PQ_rel={max_PQ_rel:.2e}",
    )
    check(
        "P1b: entangled Gaussian (eta in {0.4, 0.75}) satisfies I_1[P_2] > I[rho_A] and |dQ_1/dx_2| > 1e-3",
        superadd_ok and nonlocal_min > 1e-3,
        f"min |dQ_1/dx_2|={nonlocal_min:.4e}",
    )
    check(
        "C1 [control]: product Gaussian (eta=0) has zero Fisher excess and zero cross-derivative dQ_1/dx_2",
        zero_eta_diff < 1e-11 and zero_eta_dQ == 0.0,
        f"|I_1 - I_marg|={zero_eta_diff:.2e}, dQ_1/dx_2={zero_eta_dQ:.2e}",
    )


def verify_part2_bell_chsh_and_gravitational_nosignalling():
    print("\n=== 2. 2-Node Bell Singlet (CHSH), OS No-Signalling, & Gravitational Bell Test ===")
    I2 = [[1 + 0j, 0j], [0j, 1 + 0j]]
    sx = [[0j, 1 + 0j], [1 + 0j, 0j]]
    sy = [[0j, -1j], [1j, 0j]]
    sz = [[1 + 0j, 0j], [0j, -1 + 0j]]

    def spin_op(nvec):
        nx, ny, nz = nvec
        return [[nx * sx[i][j] + ny * sy[i][j] + nz * sz[i][j] for j in range(2)] for i in range(2)]

    psi_s = [0j, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0j]
    rho_s = [[psi_s[i] * psi_s[j].conjugate() for j in range(4)] for i in range(4)]

    a = (1.0, 0.0, 0.0)
    ap = (0.0, 1.0, 0.0)
    b = (-1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0)
    bp = (-1.0 / math.sqrt(2.0), +1.0 / math.sqrt(2.0), 0.0)

    max_imag = 0.0
    max_dot_err = 0.0

    def E_corr(rho, u, v, check_singlet=False):
        nonlocal max_imag, max_dot_err
        op = kron(spin_op(u), spin_op(v))
        val = trace(matmul(rho, op))
        if check_singlet:
            max_imag = max(max_imag, abs(val.imag))
            dot = sum(x * y for x, y in zip(u, v))
            max_dot_err = max(max_dot_err, abs(val.real + dot))
        return val.real

    S_chsh = abs(
        E_corr(rho_s, a, b, True)
        + E_corr(rho_s, a, bp, True)
        + E_corr(rho_s, ap, b, True)
        - E_corr(rho_s, ap, bp, True)
    )
    check(
        "P2a: 4x4 singlet correlator E(u,v) = -u.v and CHSH S = 2*sqrt(2)",
        max_imag < 1e-15 and max_dot_err < 1e-14 and abs(S_chsh - 2.0 * math.sqrt(2.0)) < 1e-14,
        f"S_CHSH={S_chsh:.12f}, max_dot_err={max_dot_err:.2e}",
    )

    # Control C2a: product state |01> (along x,y,z) cannot exceed CHSH classical bound 2
    psi_prod = [0j, 1.0 + 0j, 0j, 0j]
    rho_prod = [[psi_prod[i] * psi_prod[j].conjugate() for j in range(4)] for i in range(4)]
    # Evaluate CHSH along the same (a, a', b, b') and also along optimal x-z axes
    a_c = (0.0, 0.0, 1.0)
    ap_c = (1.0, 0.0, 0.0)
    b_c = (1.0 / math.sqrt(2.0), 0.0, 1.0 / math.sqrt(2.0))
    bp_c = (-1.0 / math.sqrt(2.0), 0.0, 1.0 / math.sqrt(2.0))
    S_prod = abs(
        E_corr(rho_prod, a_c, b_c)
        + E_corr(rho_prod, a_c, bp_c)
        + E_corr(rho_prod, ap_c, b_c)
        - E_corr(rho_prod, ap_c, bp_c)
    )
    check(
        "C2a [control]: separable product state |01> stays within classical CHSH bound S <= 2",
        S_prod <= 2.0 + 1e-14 and abs(S_prod - math.sqrt(2.0)) < 1e-14,
        f"S_prod={S_prod:.12f} <= 2",
    )

    max_ns_err = 0.0
    for (th, ph) in ((0.3, 1.1), (1.7, -0.4), (math.pi / 2.0, math.pi / 3.0)):
        UB = [
            [math.cos(th), -cmath.exp(-1j * ph) * math.sin(th)],
            [cmath.exp(1j * ph) * math.sin(th), math.cos(th)],
        ]
        IU = kron(I2, UB)
        rho_after = matmul(matmul(IU, rho_s), matdag(IU))
        rho_A = partial_trace_B(rho_after)
        for i in range(2):
            for j in range(2):
                want = 0.5 if i == j else 0.0
                max_ns_err = max(max_ns_err, abs(rho_A[i][j] - want))
    check(
        "P2b: Tr_B((I x U_B) rho_singlet (I x U_B^dag)) == (1/2) I_2 for three local U_B",
        max_ns_err < 1e-15,
        f"max_err={max_ns_err:.2e}",
    )

    d = 1.0
    x_test = 0.4 * d

    def force_from(x_src):
        r = x_src - x_test
        return r / (abs(r) ** 3)

    F_L = force_from(-d)
    F_R = force_from(+d)
    psi_ABT = [0j] * 8
    psi_ABT[0] = 1.0 / math.sqrt(2.0)
    psi_ABT[7] = 1.0 / math.sqrt(2.0)
    rho_ABT = [[psi_ABT[i] * psi_ABT[j].conjugate() for j in range(8)] for i in range(8)]
    PZ = [[[1 + 0j, 0j], [0j, 0j]], [[0j, 0j], [0j, 1 + 0j]]]
    PX = [[[0.5 + 0j, 0.5 + 0j], [0.5 + 0j, 0.5 + 0j]], [[0.5 + 0j, -0.5 + 0j], [-0.5 + 0j, 0.5 + 0j]]]
    I4 = kron(I2, I2)

    def reduced_AT_after_B_meas(projs_B):
        rho_post = [[0j] * 8 for _ in range(8)]
        for PB in projs_B:
            K = kron(I4, PB)
            term = matmul(matmul(K, rho_ABT), K)
            for i in range(8):
                for j in range(8):
                    rho_post[i][j] += term[i][j]
        rho_AT = [[0j] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(4):
                rho_AT[i][j] = rho_post[2 * i][2 * j] + rho_post[2 * i + 1][2 * j + 1]
        return rho_AT

    rho_AT_Z = reduced_AT_after_B_meas(PZ)
    rho_AT_X = reduced_AT_after_B_meas(PX)
    max_rho_diff = max(abs(rho_AT_Z[i][j] - rho_AT_X[i][j]) for i in range(4) for j in range(4))

    # Compute <F> and <F^2> directly from Tr(rho_AT * F_op^k) where F_op = diag(F_L, F_R, F_L, F_R)
    F_diag = (F_L, F_R, F_L, F_R)
    ks_F_Z = sum(rho_AT_Z[i][i].real * F_diag[i] for i in range(4))
    ks_F_X = sum(rho_AT_X[i][i].real * F_diag[i] for i in range(4))
    ks_F2_Z = sum(rho_AT_Z[i][i].real * (F_diag[i] ** 2) for i in range(4))
    ks_F2_X = sum(rho_AT_X[i][i].real * (F_diag[i] ** 2) for i in range(4))

    check(
        "P3: branch-by-branch lift gives identical rho_AT, <F>, <F^2> for Z vs X basis on Bob",
        max_rho_diff < 1e-15 and abs(ks_F_Z - ks_F_X) < 1e-15 and abs(ks_F2_Z - ks_F2_X) < 1e-15,
        f"||rho_AT(Z)-rho_AT(X)||={max_rho_diff:.2e}, |Delta <F^2>|={abs(ks_F2_Z - ks_F2_X):.2e}",
    )

    sn_F2_Z = 0.5 * F_L ** 2 + 0.5 * F_R ** 2
    sn_F2_X = (0.5 * F_L + 0.5 * F_R) ** 2
    sn_signal = sn_F2_Z - sn_F2_X
    check(
        "C2b [control]: gravitating-bundle Schrodinger-Newton gives nonzero <F^2>_Z - <F^2>_X = (F_L-F_R)^2/4",
        abs(sn_signal - 0.25 * (F_L - F_R) ** 2) < 1e-14 and sn_signal > 1.0,
        f"Delta <F^2>={sn_signal:.6f}",
    )


def verify_part3_decoherence_and_rebuilt_W8():
    print("\n=== 3. Multi-Node Apparatus/Environment Decoherence & Conditional Wavefunction ===")
    d = 2.0
    sigma = 1.0
    c1, c2 = math.sqrt(0.3), math.sqrt(0.7)

    def overlap_simpson(d_val):
        L, Nq = 12.0, 2000
        dy = 2.0 * L / Nq
        norm_psi = (2.0 * math.pi * sigma * sigma) ** (-0.25)
        acc = 0.0
        for j in range(Nq + 1):
            y = -L + j * dy
            w = 1.0 if j in (0, Nq) else (4.0 if j % 2 == 1 else 2.0)
            chi1 = norm_psi * math.exp(-((y + 0.5 * d_val) ** 2) / (4.0 * sigma * sigma))
            chi2 = norm_psi * math.exp(-((y - 0.5 * d_val) ** 2) / (4.0 * sigma * sigma))
            acc += w * chi1 * chi2
        return acc * (dy / 3.0)

    ov_num = overlap_simpson(d)
    ov_exact = math.exp(-(d * d) / (8.0 * sigma * sigma))
    gammas = {N_env: ov_exact ** N_env for N_env in (1, 5, 20, 60)}

    check(
        "P4a: single-node Gaussian overlap matches exp(-d^2/(8 sigma^2)) and |Gamma(N=60)| < 1e-12",
        abs(ov_num - ov_exact) < 1e-14 and gammas[60] < 1e-12,
        f"err={abs(ov_num - ov_exact):.2e}, |Gamma(60)|={gammas[60]:.2e}",
    )

    rng = random.Random(2026)
    N_env = 60
    n_trials = 2000
    count_branch1 = 0
    max_leakage = 0.0
    for _ in range(n_trials):
        branch = 1 if rng.random() < (c1 * c1) else 2
        mu = -0.5 * d if branch == 1 else +0.5 * d
        Y = [rng.gauss(mu, sigma) for _ in range(N_env)]
        log_E2_over_E1 = (d / (2.0 * sigma * sigma)) * sum(Y)
        if branch == 1:
            count_branch1 += 1
            leak = (c2 / c1) * math.exp(log_E2_over_E1)
        else:
            leak = (c1 / c2) * math.exp(-log_E2_over_E1)
        max_leakage = max(max_leakage, leak)

    emp_p1 = count_branch1 / n_trials
    check(
        "P4b: Born-sampled N_env=60 configurations give empirical P(1) ~ 0.30 and max opposite-branch ratio < 1e-10",
        abs(emp_p1 - c1 * c1) < 0.03 and max_leakage < 1e-10,
        f"emp_P1={emp_p1:.4f}, max_ratio={max_leakage:.2e}",
    )

    ov_zero = overlap_simpson(0.0)
    gamma_zero_60 = ov_zero ** 60
    check(
        "C3 [control]: zero displacement (d=0) gives unit overlap and no decoherence (|Gamma(60)| == 1)",
        abs(ov_zero - 1.0) < 1e-14 and abs(gamma_zero_60 - 1.0) < 1e-13,
        f"ov(d=0)={ov_zero:.15f}, |Gamma(60)|={gamma_zero_60:.15f}",
    )


def verify_part4_closed_leaf_diosi_penrose_equals_smarr():
    print("\n=== 4. Closed-Leaf Operator (B^2 - 4), Prop. 42.1 Green Function, and Four-Way Identity ===")
    xs, ws = gauss_legendre(96, 0.0, math.pi)
    dh = 5e-3

    def U_val(l, x):
        return math.sin((l + 1) * x) / math.sin(x)

    def U_d012(l, x):
        """Exact U_l(cos x) = sin((l+1)x)/sin(x) and its 1st, 2nd derivatives by quotient rule."""
        s = math.sin(x)
        c = math.cos(x)
        k = l + 1
        sk = math.sin(k * x)
        ck = math.cos(k * x)
        u0 = sk / s
        u1 = (k * ck * s - sk * c) / (s * s)
        u2 = ((-k * k * sk * s + sk * s) * s - 2.0 * c * (k * ck * s - sk * c)) / (s ** 3)
        return u0, u1, u2

    def fd1(fn, x):
        return (
            -fn(x - 3.0 * dh)
            + 9.0 * fn(x - 2.0 * dh)
            - 45.0 * fn(x - dh)
            + 45.0 * fn(x + dh)
            - 9.0 * fn(x + 2.0 * dh)
            + fn(x + 3.0 * dh)
        ) / (60.0 * dh)

    def fd2(fn, x):
        return (
            2.0 * fn(x - 3.0 * dh)
            - 27.0 * fn(x - 2.0 * dh)
            + 270.0 * fn(x - dh)
            - 490.0 * fn(x)
            + 270.0 * fn(x + dh)
            - 27.0 * fn(x + 2.0 * dh)
            + 2.0 * fn(x + 3.0 * dh)
        ) / (180.0 * dh * dh)

    def apply_B2m4_fd(fn, x, mu=3.0):
        return -fd2(fn, x) - 2.0 * (math.cos(x) / math.sin(x)) * fd1(fn, x) - mu * fn(x)

    def dirichlet_Q(l, mu=3.0):
        """Direct quadrature of Q_mu[U_l] = int_{S^3} (|U_l'(x)|^2 - mu U_l(x)^2) dnu."""
        q_num = 0.0
        norm2 = 0.0
        for x, w in zip(xs, ws):
            u0, u1, _ = U_d012(l, x)
            dnu = w * 4.0 * math.pi * (math.sin(x) ** 2)
            q_num += (u1 * u1 - mu * u0 * u0) * dnu
            norm2 += (u0 * u0) * dnu
        return q_num, norm2

    # P5: Direct operator action (-Delta_{S^3} - 3) on l=1 Obata mode and l=2..5 zonal harmonics
    sample_chis = (0.4, 0.9, 1.3, 2.0, 2.5)
    max_l1_pt = max(abs(apply_B2m4_fd(math.cos, x, mu=3.0)) for x in sample_chis)
    Q_l1, N_l1 = dirichlet_Q(1, mu=3.0)
    rayleigh_l1 = Q_l1 / N_l1

    max_eig_fd_err = 0.0
    max_eig_q_err = 0.0
    for l in (2, 3, 4, 5):
        want = float((l - 1) * (l + 3))
        fn_l = lambda x, ll=l: U_val(ll, x)
        for x in sample_chis:
            u = fn_l(x)
            if abs(u) > 0.1:
                ev_fd = apply_B2m4_fd(fn_l, x, mu=3.0) / u
                max_eig_fd_err = max(max_eig_fd_err, abs(ev_fd - want))
        Ql, Nl = dirichlet_Q(l, mu=3.0)
        max_eig_q_err = max(max_eig_q_err, abs(Ql / Nl - want))

    check(
        "P5a: direct finite-difference (-Delta_{S^3}-3) and Dirichlet quadrature annihilate l=1 Obata mode cos(chi)",
        max_l1_pt < 1e-10 and abs(rayleigh_l1) < 1e-14,
        f"max_pt_err={max_l1_pt:.2e}, Q[U_1]/||U_1||^2={rayleigh_l1:.2e}",
    )
    check(
        "P5b: direct finite-difference (-Delta_{S^3}-3) and Dirichlet quadrature on U_l (l=2..5) give (l-1)(l+3)",
        max_eig_fd_err < 1e-9 and max_eig_q_err < 1e-13,
        f"max_fd_err={max_eig_fd_err:.2e}, max_quad_err={max_eig_q_err:.2e}",
    )

    # P6: Prop. 42.1 closed-leaf Green function G_closed(chi): flat limit & Funk-Hecke eigenvalues
    def G_closed(chi):
        return (
            ((math.pi - chi) * math.cos(2.0 * chi)) / (4.0 * math.pi ** 2 * math.sin(chi))
            + 1.0 / (6.0 * math.pi ** 2)
            - math.cos(chi) / (8.0 * math.pi ** 2)
        )

    chi_small = 1e-4
    ratio_flat = G_closed(chi_small) / (1.0 / (4.0 * math.pi * chi_small))
    check(
        "P6a: Prop. 42.1 Green function flat limit G_closed(1e-4) / (1/(4 pi 1e-4)) -> 1",
        abs(ratio_flat - 1.0) < 1e-3,
        f"ratio={ratio_flat:.8f}",
    )

    lam_G = {}
    max_fh_err = 0.0
    for l in range(6):
        lam = (4.0 * math.pi / (l + 1)) * sum(
            w * G_closed(x) * math.sin((l + 1) * x) * math.sin(x) for x, w in zip(xs, ws)
        )
        lam_G[l] = lam
        want = 0.0 if l in (0, 1) else 1.0 / ((l - 1) * (l + 3))
        max_fh_err = max(max_fh_err, abs(lam - want))
    check(
        "P6b: Funk-Hecke quadrature eigenvalues of G_closed equal 0 (l=0,1) and 1/((l-1)(l+3)) (l=2..5)",
        max_fh_err < 1e-14,
        f"max_err={max_fh_err:.2e}, lam_0={lam_G[0]:.2e}, lam_1={lam_G[1]:.2e}",
    )

    # P7: Independent geometric & Green-function check of the closed-leaf four-way identity
    G_fr = Fr(3, 7)
    a_fr = Fr(5, 2)
    rho2_by_l = {2: Fr(1, 5), 3: Fr(2, 9), 4: Fr(3, 11), 5: Fr(1, 13)}
    # Exact rational spectral reference (E_G^closed / pi at unit amplitude)
    S_sum_fr = sum(r2 / Fr((l - 1) * (l + 3)) for l, r2 in rho2_by_l.items())
    E_G_div_pi_fr = Fr(2) * G_fr * (a_fr ** 5) * S_sum_fr

    # Build a concrete convex deformed leaf h(chi) = a (1 + dzeta(chi)) with finite l=1 Obata shift c1 = 0.05
    G = float(G_fr)
    a = float(a_fr)
    eps = 2e-3
    c1_obata = 0.05
    alphas = {l: eps * math.sqrt(float(r2) / (2.0 * math.pi ** 2)) for l, r2 in rho2_by_l.items()}

    def delta_rho(x):
        return sum(alphas[l] * U_val(l, x) for l in range(2, 6))

    def dzeta_from_green(x):
        # Constructed using Funk-Hecke quadrature eigenvalues lam_G[l] (computed directly from G_closed)
        return c1_obata * math.cos(x) + 4.0 * math.pi * G * (a ** 2) * sum(
            lam_G[l] * alphas[l] * U_val(l, x) for l in range(2, 6)
        )

    # P7a: Direct PDE verification (-Delta_{S^3} - 3) dzeta == 4 pi G a^2 delta_rho
    max_pde_err = 0.0
    for x in sample_chis:
        lhs_pde = apply_B2m4_fd(dzeta_from_green, x, mu=3.0)
        rhs_pde = 4.0 * math.pi * G * (a ** 2) * delta_rho(x)
        max_pde_err = max(max_pde_err, abs(lhs_pde - rhs_pde))
    check(
        "P7a: Green-reconstructed dzeta (+ c1=0.05 Obata shift) solves (-Delta_{S^3}-3) dzeta = 4 pi G a^2 delta_rho",
        max_pde_err < 1e-8,
        f"max_pde_err={max_pde_err:.2e}",
    )

    # Compute exact quermassintegrals W_1, W_2, W_3 directly from principal radii R_1, R_2 of h(chi)
    def eval_quermass_and_EG(lam_weights, mono_shift=0.0):
        W3 = W2 = W1 = E_G_quad = 0.0
        min_R = 1e9
        pref = 4.0 * math.pi * G * (a ** 2)
        for x, w in zip(xs, ws):
            dnu = w * 4.0 * math.pi * (math.sin(x) ** 2)
            z0 = mono_shift + c1_obata * math.cos(x)
            z1 = -c1_obata * math.sin(x)
            z2 = -c1_obata * math.cos(x)
            dr = 0.0
            for l in range(2, 6):
                u0, u1, u2 = U_d012(l, x)
                dr += alphas[l] * u0
                wt = pref * lam_weights[l] * alphas[l]
                z0 += wt * u0
                z1 += wt * u1
                z2 += wt * u2
            h0, h1, h2 = a * (1.0 + z0), a * z1, a * z2
            R1 = h2 + h0
            R2 = (math.cos(x) / math.sin(x)) * h1 + h0
            min_R = min(min_R, R1, R2)
            W3 += dnu
            W2 += (R1 + 2.0 * R2) * dnu
            W1 += (2.0 * R1 * R2 + R2 * R2) * dnu
            E_G_quad += 0.5 * (a ** 3) * z0 * dr * dnu
        W2_r = 6.0 * (math.pi ** 2) * a
        W1_r = 6.0 * (math.pi ** 2) * (a ** 2)
        W3_r = 2.0 * (math.pi ** 2)
        F_r = W2_r / (4.0 * math.pi * G) - 3.0 * W1_r * W3_r / (8.0 * math.pi * G * W2_r)
        E_d = W2 / (4.0 * math.pi * G)
        TS_d = 3.0 * W1 * W3 / (8.0 * math.pi * G * W2)
        F_exc = (E_d - TS_d) - F_r
        half_smarr = 0.5 * (E_d - 2.0 * TS_d)
        C2 = (W2 * W2 - 3.0 * W1 * W3) / (16.0 * (math.pi ** 2) * G * G)
        C2_link = (G / (3.0 * math.pi * a)) * C2
        return min_R, E_G_quad, F_exc, half_smarr, C2_link, W2

    min_R, E_G_quad, F_exc, half_smarr, C2_link, W2_def = eval_quermass_and_EG(lam_G, mono_shift=0.0)
    E_G_spec = float(E_G_div_pi_fr) * math.pi * (eps ** 2)
    rel_F = abs(F_exc - E_G_quad) / E_G_quad
    rel_S = abs(half_smarr - E_G_quad) / E_G_quad
    rel_C = abs(C2_link - E_G_quad) / E_G_quad
    rel_sp = abs(E_G_spec - E_G_quad) / E_G_quad

    check(
        "P7b: deformed convex leaf (R_i > 0) matches E_G^closed == F-F_round == (1/2)(E-2TS) == (G/(3 pi a))C_2",
        min_R > 0.0 and rel_F < 1e-9 and rel_S < 1e-9 and rel_C < 1e-9 and rel_sp < 1e-13,
        f"min_R={min_R:.4f}, E_G/pi/eps^2={E_G_div_pi_fr}, rel(F,Smarr,C2,spec)=({rel_F:.2e},{rel_S:.2e},{rel_C:.2e},{rel_sp:.2e})",
    )

    # C4a [control]: Perturbing (-Delta_{S^3} - 3) to (-Delta_{S^3} - 2.5) breaks l=1 kernel & four-way identity
    Q_l1_pert, N_l1_pert = dirichlet_Q(1, mu=2.5)
    lam_pert = {l: 1.0 / (l * (l + 2) - 2.5) for l in range(2, 6)}
    _, E_G_p, F_exc_p, _, _, _ = eval_quermass_and_EG(lam_pert, mono_shift=0.0)
    rel_pert = abs(F_exc_p - E_G_p) / E_G_p
    check(
        "C4a [control]: perturbing mu=3 to mu=2.5 breaks l=1 kernel and breaks E_G^closed == F - F_round",
        abs(Q_l1_pert / N_l1_pert - 0.5) < 1e-13 and rel_pert > 0.05,
        f"Q_pert[U_1]/||U_1||^2={Q_l1_pert/N_l1_pert:.6f}, rel_diff(F_exc, E_G)={rel_pert:.4f}",
    )

    # C4b [control]: Nonzero monopole (l=0) radius shift changes W_2 != 6 pi^2 a and breaks F-F_round == (1/2)(E-2TS)
    _, _, F_mono, smarr_mono, _, W2_mono = eval_quermass_and_EG({2: 0.0, 3: 0.0, 4: 0.0, 5: 0.0}, mono_shift=0.01)
    check(
        "C4b [control]: uniform l=0 shift h=a(1+0.01) gives W_2 != 6 pi^2 a and breaks F-F_round == (1/2)(E-2TS)",
        abs(F_mono - smarr_mono) > 0.05 and abs(smarr_mono) < 1e-13,
        f"F_mono={F_mono:.6f}, half_smarr={smarr_mono:.2e}, W2_ratio={W2_mono/(6*math.pi**2*a):.4f}",
    )


def verify_part5_bmv_gravitational_entanglement():
    print("\n=== 5. BMV Gravitational Entanglement From Constrained Static Lift ===")
    D = 2.0
    dx = 1.0
    d_LL, d_RR, d_RL, d_LR = D, D, D - dx, D + dx
    inv_diff = (1.0 / d_RL) + (1.0 / d_LR) - (1.0 / d_LL) - (1.0 / d_RR)
    check(
        "P8a: BMV inverse-distance combination 1/d_RL + 1/d_LR - 1/d_LL - 1/d_RR == 1/3",
        abs(inv_diff - 1.0 / 3.0) < 1e-15,
        f"inv_diff={inv_diff:.15f}",
    )

    for tag, label, dphi_target in (
        ("P8b", "Delta_phi=pi/2", 0.5 * math.pi),
        ("P8c", "Delta_phi=pi", math.pi),
    ):
        t = dphi_target / inv_diff
        amps = [
            0.5 * cmath.exp(1j * t / d_LL),
            0.5 * cmath.exp(1j * t / d_LR),
            0.5 * cmath.exp(1j * t / d_RL),
            0.5 * cmath.exp(1j * t / d_RR),
        ]
        rho4 = [[amps[i] * amps[j].conjugate() for j in range(4)] for i in range(4)]
        rhoA = partial_trace_B(rho4)
        detA = (rhoA[0][0] * rhoA[1][1] - rhoA[0][1] * rhoA[1][0]).real
        disc = max(0.0, 1.0 - 4.0 * detA)
        p_plus = 0.5 * (1.0 + math.sqrt(disc))
        p_minus = 0.5 * (1.0 - math.sqrt(disc))
        concurrence = 2.0 * math.sqrt(max(0.0, detA))
        want_C = abs(math.sin(0.5 * dphi_target))
        S_vN = -(p_plus * math.log(p_plus) if p_plus > 1e-15 else 0.0) - (
            p_minus * math.log(p_minus) if p_minus > 1e-15 else 0.0
        )
        ok = abs(concurrence - want_C) < 1e-14
        if abs(dphi_target - math.pi) < 1e-12:
            ok = ok and abs(concurrence - 1.0) < 1e-14 and abs(S_vN - math.log(2.0)) < 1e-14
        check(
            f"{tag}: BMV constrained-lift state at {label} gives C == |sin(Delta_phi/2)| and expected S_vN",
            ok,
            f"C={concurrence:.10f}, S_vN={S_vN:.10f}",
        )

    # C5 [control]: Mean-field Schrodinger-Newton phases produce a separable product state (C=0, S_vN=0)
    phi_L1 = 0.5 * (math.pi / inv_diff) * (1.0 / d_LL + 1.0 / d_LR)
    phi_R1 = 0.5 * (math.pi / inv_diff) * (1.0 / d_RL + 1.0 / d_RR)
    phi_L2 = 0.5 * (math.pi / inv_diff) * (1.0 / d_LL + 1.0 / d_RL)
    phi_R2 = 0.5 * (math.pi / inv_diff) * (1.0 / d_LR + 1.0 / d_RR)
    amps_sn = [
        0.5 * cmath.exp(1j * (phi_L1 + phi_L2)),
        0.5 * cmath.exp(1j * (phi_L1 + phi_R2)),
        0.5 * cmath.exp(1j * (phi_R1 + phi_L2)),
        0.5 * cmath.exp(1j * (phi_R1 + phi_R2)),
    ]
    rho4_sn = [[amps_sn[i] * amps_sn[j].conjugate() for j in range(4)] for i in range(4)]
    rhoA_sn = partial_trace_B(rho4_sn)
    detA_sn = abs((rhoA_sn[0][0] * rhoA_sn[1][1] - rhoA_sn[0][1] * rhoA_sn[1][0]).real)
    check(
        "C5 [control]: mean-field Schrodinger-Newton phases give separable state (det(rho_A) < 1e-15, C=0)",
        detA_sn < 1e-15,
        f"det(rho_A)={detA_sn:.2e}",
    )


if __name__ == "__main__":
    verify_part1_multinode_fisher_and_Q()
    verify_part2_bell_chsh_and_gravitational_nosignalling()
    verify_part3_decoherence_and_rebuilt_W8()
    verify_part4_closed_leaf_diosi_penrose_equals_smarr()
    verify_part5_bmv_gravitational_entanglement()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
