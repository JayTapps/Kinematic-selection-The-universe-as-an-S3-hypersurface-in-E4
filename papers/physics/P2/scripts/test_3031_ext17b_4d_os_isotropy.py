#!/usr/bin/env python3
r"""
test_3031_ext17b_4d_os_isotropy.py — 4D Isotropic Osterwalder-Seiler Lattice QED:
Ward Identity, Anisotropic Collins-Karsch Sensitivity & Kogut-Susskind Bridge,
Electron Self-Energy, Reflection Positivity, and W1 Discrete-Advance Shift.

Serves:
  - Derivation §109.4, §74.2, §74.3, row 163 (open)
  - Gemini running notes Extension 17B (§4.15F)

Conventions:
  - Pure Python stdlib only; Euclidean 4D lattice with spatial spacing a_x = 1 and
    advance spacing a_4 = 1/xi (bare aspect ratio xi = a_x / a_4; isotropic OS at xi = 1;
    Kogut-Susskind continuous-advance limit as xi -> infinity).
  - Half-integer shifted periodic Brillouin zone k_a = (2 pi / N_a)(n + 0.5) for fermion loops.
  - Physical lattice momentum q_hat_j = 2 sin(q_j/2) (j=1,2,3), q_hat_4 = 2 xi sin(q_4/2).
  - Exact rational arithmetic (fractions.Fraction) for O(eta^2) / O(eta^4) expansion of sigma G^2.

Pre-registered claims:
  P1 [numeric, tol 1e-13]   Exact 4D Wilson Ward-Takahashi identity |q_hat_mu Pi_{mu,nu}| < 1e-13:
                            (a) isotropic N=8 (xi=1, m=0.40, r=1.0) at generic momentum q;
                            (b) anisotropic Ns=N4=6 (xi=1.35, m=0.40, r=1.0) where H_4 symmetry
                                is explicitly broken.
  P2 [numeric, tol 1e-13]   4D isotropic photon mass Pi_{mu,mu}(0) (m=0.50, r=1.0) decays
                            monotonically across N in {6, 8, 10} with |Pi_11(0)| < 1e-3 at N=10;
                            |Pi_11(0) - Pi_44(0)| < 1e-13 (H_4 axis-permutation sanity check).
  P3 [numeric]              Collins-Karsch speed-of-light anisotropy & Kogut-Susskind bridge:
                            (a) N=10 head-to-head (m=0.40, r=1.0, q1=2pi/10): §74.2 Kogut-Susskind
                                gives |Pi_E - Pi_B| > 1e-3; isotropic 4D OS (xi=1) gives
                                |Pi_E - Pi_B| < 1e-13 and |Pi_E - Pi_T| < 1e-13 (explicitly noted
                                as an H_4 axis-permutation sanity check at xi=1).
                            (b) Non-trivial sensitivity & continuum-advance bridge across
                                xi in {0.75, 1.0, 1.5, 3.0, 6.0} (Ns=6, N4=round(6*xi) for xi>=1):
                                Pi_E(xi) - Pi_B(xi) is strictly negative at xi=0.75 (< -5e-4),
                                vanishes at xi=1.0, is strictly positive and monotonically rising
                                for xi in {1.5, 3.0, 6.0}, and at xi=6.0 agrees in sign and lies
                                within 25% of the independent analytic k_4-contour Kogut-Susskind
                                value at N=6.
  P4 [numeric]              Dim-6 H_4 axis-vs-diagonal residual (N=8, m=0.40, r=1.0) between
                            q=0.30 and q=0.15 has ratio in (3.0, 6.0) (~4, O(q^2/Lambda^2)).
  P5 [numeric, tol 1e-11]   1-loop 4D Wilson electron self-energy (N=8, m=0.40, r=1.0, xi=1):
                            |sigma_4 - sigma_1| < 1e-11 (H_4 axis-permutation sanity check).
  P6 [numeric, tol 1e-13]   Osterwalder-Seiler discrete-advance reflection positivity:
                            (a) 4D lattice scalar propagator matches exp(-E_lat n)/(2 sinh E_lat)
                                (err < 1e-13) with site and link Gram min eigenvalues > -1e-13;
                            (b) 4D Wilson (r=1) fermion 12x12 link-reflection matrix R_link is
                                Hermitian (err < 1e-14) with min eigenvalue > -1e-13.
  P7 [exact + numeric]      W1 discrete-advance shift & 4D vacuum gradient isotropy:
                            (a) Exact Fraction expansion: O(eta^2) shift in sigma*G^2 is 0 and
                                O(eta^4) coefficient in sigma*G^2 / (9/4) is 7/11520.
                            (b) 64-node Gauss-Legendre quadrature at eta=0.05 matches 7/11520
                                (tol 1e-6); direct S^3(a) smooth-wall sum at K=300, eta=1 matches
                                W_2^ana = (1/4)(2/eta) asinh(eta/2) (rel_err < 1e-4).
                            (c) 4D isotropic scalar lattice (N=8, xi=1) gives <d_mu f d_mu f> = 1/4
                                in all four directions (tol 1e-14; H_4 symmetry sanity check).

Controls (must fail the claimed condition):
  C1 [control]              Dropping the seagull tadpole at xi=1.35 breaks the Ward-Takahashi
                            identity (|q_hat_mu Pi_bubble| > 1e-2).
  C2 [control]              Anisotropic bare aspect ratio xi=1.5 != 1 breaks photon isotropy
                            (|Pi_E - Pi_B| > 5e-4), and xi=1.35 (N=6) breaks electron kinetic
                            isotropy (|sigma_4 - sigma_1| > 1e-2).
  C3 [control]              Violating Osterwalder-Seiler's 0 < r <= 1 bound with r=1.8 breaks
                            Wilson fermion link-reflection positivity (min_eig(R_link) < -0.05).
  C4 [control]              (a) Omitting the h(1)^2 denominator renormalization in sigma*G^2 breaks
                                the exact O(eta^2) cancellation (shift = -1/12 != 0).
                            (b) Anisotropic 4D scalar lattice (xi=1.5, N=8) breaks vacuum gradient
                                isotropy (|v_4 - v_1| > 0.1).

Changes from initial version (card G-06, 25 Nov 2026):
  - Replaced bare assertions with check() printing [PASS]/[FAIL] and exit 1 on failure.
  - Explicitly labelled the xi=1 equalities Pi_E == Pi_B, sigma_4 == sigma_1, and v_4 == v_1
    as H_4 axis-permutation sanity checks rather than standalone evidence.
  - Replaced the vacuous Pi_E == Pi_B symmetry check with P1b + P3b (generalized anisotropic
    4D Wilson loop wilson_4d_pi_aniso(xi) verifying Ward at broken-H_4 xi=1.35, nonzero
    sign-changing Collins-Karsch anisotropy across xi=1, and monotonic convergence toward
    §74.2's analytic Kogut-Susskind value as xi grows).
  - Added controls C1 (no-tadpole Ward failure), C2 (anisotropic photon & electron splits),
    C3 (r=1.8 fermion RP violation), and C4 (unrenormalized O(eta^2) shift & anisotropic scalar).
"""
from fractions import Fraction
import math
import sys
import time

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def jacobi_eigs_real(A, tol=1e-14, max_iter=200):
    """Pure-Python Jacobi eigenvalue solver for real symmetric n x n matrices."""
    n = len(A)
    M = [row[:] for row in A]
    for _ in range(max_iter * n * n):
        p, q, mv = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                av = abs(M[i][j])
                if av > mv:
                    mv, p, q = av, i, j
        if mv < tol:
            break
        diff = M[q][q] - M[p][p]
        if abs(diff) < 1e-30:
            t = 1.0 if M[p][q] >= 0.0 else -1.0
        else:
            phi = 0.5 * diff / M[p][q]
            t = (1.0 if phi >= 0.0 else -1.0) / (abs(phi) + math.sqrt(1.0 + phi * phi))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        tau = s / (1.0 + c)
        apq = M[p][q]
        M[p][q] = M[q][p] = 0.0
        M[p][p] -= t * apq
        M[q][q] += t * apq
        for r in range(n):
            if r != p and r != q:
                arp, arq = M[r][p], M[r][q]
                M[r][p] = M[p][r] = arp - s * (arq + tau * arp)
                M[r][q] = M[q][r] = arq + s * (arp - tau * arq)
    return sorted(M[i][i] for i in range(n))


def herm_eigs_via_real(H):
    """Exact eigenvalues of Hermitian n x n matrix H via 2n x 2n real symmetric embedding."""
    n = len(H)
    R = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            re, im = H[i][j].real, H[i][j].imag
            R[i][j] = re
            R[i + n][j + n] = re
            R[i][j + n] = -im
            R[i + n][j] = im
    eigs_2n = jacobi_eigs_real(R, tol=1e-14)
    return [0.5 * (eigs_2n[2 * k] + eigs_2n[2 * k + 1]) for k in range(n)]


def gauss_legendre_01(n):
    """Pure-Python Gauss-Legendre nodes & weights on [0, 1]."""
    xs, ws = [], []
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(50):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-16:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        xs.append(0.5 * (1.0 - z))
        ws.append(0.5 * w)
        if i != n - 1 - i:
            xs.append(0.5 * (1.0 + z))
            ws.append(0.5 * w)
    return xs, ws


# ---------------------------------------------------------------------------
# PART 1: Analytic-Trace 4D Wilson QED Pi_{mu,nu}(q; xi) & §74.2 Kogut-Susskind
# ---------------------------------------------------------------------------
def wilson_4d_pi_aniso(q_vec, Ns=10, N4=None, m=0.40, r=1.0, xi=1.0, include_tadpole=True):
    """
    Exact 1-loop 4D Wilson QED vacuum polarization Pi_{mu,nu}^{phys}(q)/e^2 with bare
    anisotropy xi = a_x / a_4 on an Ns^3 x N4 periodic Brillouin zone (half-integer shifted).
    At xi = 1, N4 = Ns this reduces identically to the H_4-isotropic Osterwalder-Seiler lattice.
    """
    if N4 is None:
        N4 = Ns
    Ns_list = (Ns, Ns, Ns, N4)
    ks_list = [[(2.0 * math.pi / Ni) * (n + 0.5) for n in range(Ni)] for Ni in Ns_list]

    s_k = [[math.sin(k) for k in ks] for ks in ks_list]
    c_k = [[math.cos(k) for k in ks] for ks in ks_list]
    omc_k = [[1.0 - c for c in cs] for cs in c_k]

    s_kp = [[math.sin(k + q_vec[a]) for k in ks_list[a]] for a in range(4)]
    omc_kp = [[1.0 - math.cos(k + q_vec[a]) for k in ks_list[a]] for a in range(4)]
    c_km = [[math.cos(k + 0.5 * q_vec[a]) for k in ks_list[a]] for a in range(4)]
    s_km = [[math.sin(k + 0.5 * q_vec[a]) for k in ks_list[a]] for a in range(4)]

    Pi = [[0.0] * 4 for _ in range(4)]
    tad = [0.0] * 4
    inv_V = xi / (Ns * Ns * Ns * N4)
    r_over_xi = r / xi

    for i0 in range(Ns):
        sk0, ck0, o0 = s_k[0][i0], c_k[0][i0], omc_k[0][i0]
        skp0, op0 = s_kp[0][i0], omc_kp[0][i0]
        cm0, sm0 = c_km[0][i0], s_km[0][i0]
        sk0_2, skp0_2 = sk0 * sk0, skp0 * skp0
        for i1 in range(Ns):
            sk1, ck1, o1 = s_k[1][i1], c_k[1][i1], omc_k[1][i1]
            skp1, op1 = s_kp[1][i1], omc_kp[1][i1]
            cm1, sm1 = c_km[1][i1], s_km[1][i1]
            s2_01 = sk0_2 + sk1 * sk1
            sp2_01 = skp0_2 + skp1 * skp1
            o01 = o0 + o1
            op01 = op0 + op1
            dot01 = skp0 * sk0 + skp1 * sk1
            for i2 in range(Ns):
                sk2, ck2, o2 = s_k[2][i2], c_k[2][i2], omc_k[2][i2]
                skp2, op2 = s_kp[2][i2], omc_kp[2][i2]
                cm2, sm2 = c_km[2][i2], s_km[2][i2]
                s2_012 = s2_01 + sk2 * sk2
                sp2_012 = sp2_01 + skp2 * skp2
                o012 = o01 + o2
                op012 = op01 + op2
                dot012 = dot01 + skp2 * sk2
                for i3 in range(N4):
                    s3_raw = s_k[3][i3]
                    sk3 = xi * s3_raw
                    ck3 = c_k[3][i3]
                    o3 = xi * omc_k[3][i3]
                    skp3 = xi * s_kp[3][i3]
                    op3 = xi * omc_kp[3][i3]
                    cm3, sm3 = c_km[3][i3], s_km[3][i3]

                    Mk = m + r * (o012 + o3)
                    Mkp = m + r * (op012 + op3)
                    Dk = s2_012 + sk3 * sk3 + Mk * Mk
                    Dkp = sp2_012 + skp3 * skp3 + Mkp * Mkp
                    inv_DD = 4.0 / (Dk * Dkp)
                    inv_Dk = 4.0 / Dk

                    dotS = dot012 + skp3 * sk3
                    MM = Mkp * Mk
                    S = (sk0, sk1, sk2, sk3)
                    Sp = (skp0, skp1, skp2, skp3)
                    cm = (cm0, cm1, cm2, cm3)
                    rsm = (r * sm0, r * sm1, r * sm2, r * sm3)

                    tad[0] += (-sk0_2 + r * ck0 * Mk) * inv_Dk
                    tad[1] += (-sk1 * sk1 + r * ck1 * Mk) * inv_Dk
                    tad[2] += (-sk2 * sk2 + r * ck2 * Mk) * inv_Dk
                    tad[3] += (-s3_raw * s3_raw + r_over_xi * ck3 * Mk) * inv_Dk

                    mm_m_dot = MM - dotS
                    dot_p_mm = dotS + MM
                    b_vec = (
                        Mk * skp0 + Mkp * sk0,
                        Mk * skp1 + Mkp * sk1,
                        Mk * skp2 + Mkp * sk2,
                        Mk * skp3 + Mkp * sk3,
                    )
                    for mu in range(4):
                        c_mu, rs_mu, b_mu = cm[mu], rsm[mu], b_vec[mu]
                        sp_mu, s_mu = Sp[mu], S[mu]
                        diag_val = (
                            c_mu * c_mu * (2.0 * sp_mu * s_mu - dot_p_mm)
                            + 2.0 * c_mu * rs_mu * b_mu
                            + rs_mu * rs_mu * mm_m_dot
                        )
                        Pi[mu][mu] -= diag_val * inv_DD
                        for nu in range(mu + 1, 4):
                            off_val = (
                                c_mu * cm[nu] * (sp_mu * S[nu] + Sp[nu] * s_mu)
                                + c_mu * rsm[nu] * b_mu
                                + rs_mu * cm[nu] * b_vec[nu]
                                + rs_mu * rsm[nu] * mm_m_dot
                            )
                            val = off_val * inv_DD
                            Pi[mu][nu] -= val
                            Pi[nu][mu] -= val

    for mu in range(4):
        Pi[mu][mu] = (Pi[mu][mu] + (tad[mu] if include_tadpole else 0.0)) * inv_V
        for nu in range(mu + 1, 4):
            Pi[mu][nu] *= inv_V
            Pi[nu][mu] *= inv_V
    return Pi


def wilson_4d_pi(q_vec, N=10, m=0.40, r=1.0):
    return wilson_4d_pi_aniso(q_vec, Ns=N, N4=N, m=m, r=r, xi=1.0, include_tadpole=True)


def ks_kogut_susskind_pi_eb(N=10, m=0.40, r=1.0):
    """
    §74.2 Kogut-Susskind (3D spatial Wilson lattice + continuous advance k4 in R):
    Analytic k4 contour integration, exact spatial lattice momentum q1 = 2*pi/N.
    Returns (Pi_E, Pi_B) normalized by q_hat_1^2.
    """
    step = 2.0 * math.pi / N
    ks = [step * (n + 0.5) for n in range(N)]
    q1 = step
    inv_V3 = 1.0 / (N ** 3)

    s_k = [math.sin(k) for k in ks]
    c_k = [math.cos(k) for k in ks]
    omc_k = [1.0 - c for c in c_k]
    s_kp1 = [math.sin(k + q1) for k in ks]
    omc_kp1 = [1.0 - math.cos(k + q1) for k in ks]

    sum_44 = 0.0
    sum_22 = 0.0
    sum_22_0 = 0.0
    sum_tad2 = 0.0

    for i0 in range(N):
        sk0, o0 = s_k[i0], omc_k[i0]
        skp0, op0 = s_kp1[i0], omc_kp1[i0]
        for i1 in range(N):
            sk1, ck1, o1 = s_k[i1], c_k[i1], omc_k[i1]
            c2, s2 = ck1, sk1
            c2_2, rs2 = c2 * c2, r * s2
            rs2_2 = rs2 * rs2
            tk4_2 = -4.0 * (c2_2 + rs2_2)
            for i2 in range(N):
                sk2, o2 = s_k[i2], omc_k[i2]
                Mk = m + r * (o0 + o1 + o2)
                Mkp = m + r * (op0 + o1 + o2)
                wk = math.sqrt(sk0 * sk0 + sk1 * sk1 + sk2 * sk2 + Mk * Mk)
                wkp = math.sqrt(skp0 * skp0 + sk1 * sk1 + sk2 * sk2 + Mkp * Mkp)

                I0 = 1.0 / (2.0 * wk * wkp * (wk + wkp))
                I2 = 1.0 / (2.0 * (wk + wkp))
                dotS = skp0 * sk0 + sk1 * sk1 + sk2 * sk2
                sum_44 -= 4.0 * (I2 - (dotS + Mkp * Mk) * I0)

                b2 = Mk * sk1 + Mkp * sk1
                tr_k4_0 = 4.0 * (
                    c2_2 * (2.0 * sk1 * sk1 - dotS - Mkp * Mk)
                    + 2.0 * c2 * rs2 * b2
                    + rs2_2 * (Mkp * Mk - dotS)
                )
                sum_22 -= tk4_2 * I2 + tr_k4_0 * I0

                dot0 = sk0 * sk0 + sk1 * sk1 + sk2 * sk2
                tr0_0 = 4.0 * (
                    c2_2 * (2.0 * sk1 * sk1 - dot0 - Mk * Mk)
                    + 4.0 * c2 * rs2 * Mk * sk1
                    + rs2_2 * (Mk * Mk - dot0)
                )
                sum_22_0 -= tk4_2 / (4.0 * wk) + tr0_0 / (4.0 * wk * wk * wk)
                sum_tad2 += 4.0 * (-s2 * s2 + r * c2 * Mk) / (2.0 * wk)

    qh2 = (2.0 * math.sin(0.5 * q1)) ** 2
    Pi_44 = sum_44 * inv_V3
    Pi_22 = (sum_22 + sum_tad2) * inv_V3
    Pi_22_0 = (sum_22_0 + sum_tad2) * inv_V3
    return Pi_44 / qh2, (Pi_22 - Pi_22_0) / qh2


# ---------------------------------------------------------------------------
# PART 2: Analytic-Trace 4D Wilson 1-Loop Electron Self-Energy (with xi)
# ---------------------------------------------------------------------------
def wilson_4d_electron_z4_z1(N=8, m=0.40, r=1.0, xi=1.0):
    """
    Exact 1-loop electron kinetic renormalizations sigma_4 vs. sigma_1
    on the N^4 Wilson lattice with bare anisotropy xi = a_x / a_4 in Feynman gauge.
    """
    step = 2.0 * math.pi / N
    ks = [step * n for n in range(N)]
    kh2_sp = [4.0 * math.sin(0.5 * k) ** 2 for k in ks]
    kh2_4 = [4.0 * (xi * xi) * math.sin(0.5 * k) ** 2 for k in ks]
    inv_V = xi / (N ** 4)
    w = (1.0, 1.0, 1.0, xi)

    tad_c = 0.0
    for a0 in kh2_sp:
        for a1 in kh2_sp:
            a01 = a0 + a1
            for a2 in kh2_sp:
                a012 = a01 + a2
                for a3 in kh2_4:
                    kh2 = a012 + a3
                    if kh2 > 1e-12:
                        tad_c += 1.0 / kh2
    tad_c *= inv_V

    def coeff_igamma(alpha, p_phys):
        p_lat = [0.0, 0.0, 0.0, 0.0]
        p_lat[alpha] = p_phys / w[alpha]
        s_kp = [[w[a] * math.sin(k + p_lat[a]) for k in ks] for a in range(4)]
        omc_kp = [[w[a] * (1.0 - math.cos(k + p_lat[a])) for k in ks] for a in range(4)]
        c_km = [[math.cos(p_lat[a] + 0.5 * k) for k in ks] for a in range(4)]
        s_km = [[math.sin(p_lat[a] + 0.5 * k) for k in ks] for a in range(4)]
        c2_p_r2s2 = [[c_km[a][i] ** 2 + (r * s_km[a][i]) ** 2 for i in range(N)] for a in range(4)]

        acc = 0.0
        for i0 in range(N):
            a0 = kh2_sp[i0]
            sp0, op0 = s_kp[0][i0], omc_kp[0][i0]
            w0 = c2_p_r2s2[0][i0]
            for i1 in range(N):
                a01 = a0 + kh2_sp[i1]
                sp1, op1 = s_kp[1][i1], omc_kp[1][i1]
                w01 = w0 + c2_p_r2s2[1][i1]
                s2_01 = sp0 * sp0 + sp1 * sp1
                op01 = op0 + op1
                for i2 in range(N):
                    a012 = a01 + kh2_sp[i2]
                    sp2, op2 = s_kp[2][i2], omc_kp[2][i2]
                    w012 = w01 + c2_p_r2s2[2][i2]
                    s2_012 = s2_01 + sp2 * sp2
                    op012 = op01 + op2
                    for i3 in range(N):
                        kh2 = a012 + kh2_4[i3]
                        if kh2 <= 1e-12:
                            continue
                        sp3, op3 = s_kp[3][i3], omc_kp[3][i3]
                        Mkp = m + r * (op012 + op3)
                        Dkp = s2_012 + sp3 * sp3 + Mkp * Mkp
                        w_sum = w012 + c2_p_r2s2[3][i3]
                        idx_a = (i0, i1, i2, i3)[alpha]
                        sp_a = (sp0, sp1, sp2, sp3)[alpha]
                        ca = c_km[alpha][idx_a]
                        sa = s_km[alpha][idx_a]
                        num = -w_sum * sp_a + 2.0 * (ca * ca * sp_a + ca * r * sa * Mkp)
                        acc += num / (kh2 * Dkp)
        return acc * inv_V + 0.5 * tad_c * (1.0 / w[alpha]) * math.sin(p_lat[alpha])

    dp = 1e-4
    sig4 = (coeff_igamma(3, dp) - coeff_igamma(3, -dp)) / (2.0 * dp)
    sig1 = (coeff_igamma(0, dp) - coeff_igamma(0, -dp)) / (2.0 * dp)
    return sig4, sig1


# ---------------------------------------------------------------------------
# PART 3: Exact Osterwalder-Seiler Reflection Positivity on Discrete Advance
# ---------------------------------------------------------------------------
def wilson_fermion_rp_min_eig(r_f=1.0, m_f=0.30, p_vecs=([0.3, 0.2, 0.1], [1.4, 0.9, 2.2])):
    """Compute max Hermiticity residual and minimum eigenvalue of 12x12 R_link = gamma_4 S(a+b+1)."""
    M_k4 = 2048
    k4s = [-math.pi + 2.0 * math.pi * i / M_k4 for i in range(M_k4)]

    def mat_mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

    g1 = [[0, 0, 0, -1j], [0, 0, -1j, 0], [0, 1j, 0, 0], [1j, 0, 0, 0]]
    g2 = [[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]]
    g3 = [[0, 0, -1j, 0], [0, 0, 0, 1j], [1j, 0, 0, 0], [0, -1j, 0, 0]]
    g4 = [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]
    G_sp = (g1, g2, g3)

    min_f_eig = 1e9
    max_herm_err = 0.0
    for p_vec in p_vecs:
        B_p = m_f + r_f * sum(1.0 - math.cos(pj) for pj in p_vec)
        S_sp = [math.sin(pj) for pj in p_vec]
        S_sp2 = sum(s * s for s in S_sp)
        S_sp_mat = [
            [sum(S_sp[a] * G_sp[a][i][j] for a in range(3)) for j in range(4)]
            for i in range(4)
        ]
        S_by_n = {}
        for n in range(1, 7):
            c_I = c_sp = c_4 = 0.0
            for k4 in k4s:
                Mk = B_p + r_f * (1.0 - math.cos(k4))
                sk4 = math.sin(k4)
                Dk = sk4 * sk4 + S_sp2 + Mk * Mk
                cn = math.cos(k4 * n)
                c_I += cn * Mk / Dk
                c_sp += cn / Dk
                c_4 += math.sin(k4 * n) * sk4 / Dk
            c_I /= M_k4
            c_sp /= M_k4
            c_4 /= M_k4
            S_by_n[n] = [
                [
                    (c_I if i == j else 0.0) - 1j * c_sp * S_sp_mat[i][j] + c_4 * g4[i][j]
                    for j in range(4)
                ]
                for i in range(4)
            ]
        R_big = [[0j] * 12 for _ in range(12)]
        for a in range(3):
            for b in range(3):
                blk = mat_mul(g4, S_by_n[a + b + 1])
                for i in range(4):
                    for j in range(4):
                        R_big[4 * a + i][4 * b + j] = blk[i][j]
        for i in range(12):
            for j in range(12):
                max_herm_err = max(max_herm_err, abs(R_big[i][j] - R_big[j][i].conjugate()))
        eigs_f = herm_eigs_via_real(R_big)
        min_f_eig = min(min_f_eig, eigs_f[0])
    return max_herm_err, min_f_eig


def verify_discrete_advance_rp():
    """Verify exact site & link RP for 4D lattice scalar and link RP for Wilson r=1 fermion."""
    M_k4 = 2048
    k4s = [-math.pi + 2.0 * math.pi * i / M_k4 for i in range(M_k4)]
    max_G_err = 0.0
    min_site_eig = 1e9
    min_link_eig = 1e9
    for p_vec in ([0.3, 0.0, 0.0], [0.5, 0.4, 0.2], [2.1, 1.7, 2.8]):
        m_sc = 0.25
        phat2 = sum(4.0 * math.sin(0.5 * pj) ** 2 for pj in p_vec)
        E_lat = 2.0 * math.asinh(0.5 * math.sqrt(phat2 + m_sc * m_sc))
        G_by_n = {}
        for n in range(1, 10):
            val = sum(
                math.cos(k4 * n) / (4.0 * math.sin(0.5 * k4) ** 2 + phat2 + m_sc * m_sc)
                for k4 in k4s
            ) / M_k4
            G_by_n[n] = val
            ana = math.exp(-E_lat * n) / (2.0 * math.sinh(E_lat))
            max_G_err = max(max_G_err, abs(val - ana))
        M_site = [[G_by_n[i + j] for j in range(1, 5)] for i in range(1, 5)]
        M_link = [[G_by_n[i + j + 1] for j in range(4)] for i in range(4)]
        min_site_eig = min(min_site_eig, jacobi_eigs_real(M_site)[0])
        min_link_eig = min(min_link_eig, jacobi_eigs_real(M_link)[0])

    max_herm_err, min_f_eig = wilson_fermion_rp_min_eig(r_f=1.0)
    _, min_f_eig_bad_r = wilson_fermion_rp_min_eig(r_f=1.8, p_vecs=([0.3, 0.2, 0.1],))
    return max_G_err, min_site_eig, min_link_eig, max_herm_err, min_f_eig, min_f_eig_bad_r


# ---------------------------------------------------------------------------
# PART 4: Impact of Discrete Advance on KS's W1 Numbers & 4D Vacuum Stress Isotropy
# ---------------------------------------------------------------------------
def scalar_vacuum_gradients(N_iso=8, xi=1.0):
    ks = [2.0 * math.pi * (n + 0.5) / N_iso for n in range(N_iso)]
    s2_sp = [4.0 * math.sin(0.5 * k) ** 2 for k in ks]
    s2_4 = [4.0 * (xi * xi) * math.sin(0.5 * k) ** 2 for k in ks]
    v_acc = [0.0, 0.0, 0.0, 0.0]
    for a0 in s2_sp:
        for a1 in s2_sp:
            a01 = a0 + a1
            for a2 in s2_sp:
                a012 = a01 + a2
                for a3 in s2_4:
                    inv_d = 1.0 / (a012 + a3)
                    v_acc[0] += a0 * inv_d
                    v_acc[1] += a1 * inv_d
                    v_acc[2] += a2 * inv_d
                    v_acc[3] += a3 * inv_d
    return [v / (N_iso ** 4) for v in v_acc]


def verify_w1_discrete_advance_and_isotropy():
    """
    1. Exact Fraction proof of O(eta^2) cancellation in sigma*G^2 under discrete advance.
    2. Direct S^3(a) smooth-wall summation check (K = 300) of the W2 coefficient h(1).
    3. 4D scalar lattice gradient tensor <d_mu f d_mu f> at xi=1 and anisotropic control xi=1.5.
    """
    c_ceil_2 = Fraction(-1, 2) * Fraction(1, 4) * Fraction(1, 6) / Fraction(1, 4)
    c_ceil_4 = Fraction(3, 8) * Fraction(1, 16) * Fraction(1, 8) / Fraction(1, 4)
    h_2 = Fraction(-1, 6) * Fraction(1, 4)
    h_4 = Fraction(3, 40) * Fraction(1, 16)
    h2_2 = 2 * h_2
    h2_4 = h_2 * h_2 + 2 * h_4
    cancel_2 = c_ceil_2 - h2_2
    coeff_4 = c_ceil_4 - h2_4

    xs, ws = gauss_legendre_01(64)
    table = []
    for eta in (0.0, 0.05, 0.5, 1.0, math.pi):
        if eta == 0.0:
            GL2_ratio, sG2, zpe_ratio = 1.0, 2.25, 1.0
        else:
            Ic = sum(w * (x ** 3) / math.sqrt(1.0 + 0.25 * eta * eta * x * x) for x, w in zip(xs, ws))
            Iw = sum(w * (x ** 2) * (2.0 / eta) * math.asinh(0.5 * eta * x) for x, w in zip(xs, ws))
            h1 = (2.0 / eta) * math.asinh(0.5 * eta)
            GL2_ratio = 1.0 / h1
            sG2 = 9.0 * Ic / (h1 * h1)
            zpe_ratio = Iw / Ic
        table.append((eta, GL2_ratio, sG2, zpe_ratio))

    K_test, eta_test, dw = 300.0, 1.0, 0.04
    Eu_slope = Eu_conf = 0.0
    for n in range(1, int(1.6 * K_test)):
        hn = (2.0 / eta_test) * math.asinh(0.5 * eta_test * (n / K_test))
        base = 0.5 * (n * n) * K_test * hn
        Eu_slope += base * 0.5 * math.erfc(((n * n - 1.0) / (K_test * K_test) - 1.0) / dw)
        Eu_conf += base * 0.5 * math.erfc(((n * n) / (K_test * K_test) - 1.0) / dw)
    W2_num = (Eu_slope - Eu_conf) / (K_test * K_test)
    W2_ana = 0.25 * (2.0 / eta_test) * math.asinh(0.5 * eta_test)
    W2_rel_err = abs(W2_num - W2_ana) / W2_ana

    v_dirs_iso = scalar_vacuum_gradients(N_iso=8, xi=1.0)
    v_dirs_aniso = scalar_vacuum_gradients(N_iso=8, xi=1.5)
    return c_ceil_2, cancel_2, coeff_4, table, W2_rel_err, v_dirs_iso, v_dirs_aniso


def main():
    t0 = time.time()
    print("=" * 78)
    print("EXTENSION 17B (§4.15F): 4D ISOTROPIC OSTERWALDER-SEILER LATTICE CHECKS")
    print("=" * 78)

    # --- Part 1a/b: Ward-Takahashi (isotropic & broken-H4 anisotropic + no-tadpole control) ---
    N_w = 8
    q_lat = [2.0 * math.pi * m_i / N_w for m_i in (1, -2, 3, 1)]
    Pi_gen = wilson_4d_pi(q_lat, N=N_w, m=0.40, r=1.0)
    q_hat = [2.0 * math.sin(0.5 * qa) for qa in q_lat]
    ward_res = max(abs(sum(q_hat[mu] * Pi_gen[mu][nu] for mu in range(4))) for nu in range(4))
    check(
        "P1a: isotropic 4D Wilson Ward-Takahashi |q_hat_mu Pi_{mu,nu}| < 1e-13 (N=8, xi=1)",
        ward_res < 1e-13,
        f"max_res={ward_res:.3e}",
    )

    xi_w = 1.35
    q_an = [2.0 * math.pi * m_i / 6 for m_i in (1, -2, 1, 1)]
    qh_an = [
        2.0 * math.sin(0.5 * q_an[0]),
        2.0 * math.sin(0.5 * q_an[1]),
        2.0 * math.sin(0.5 * q_an[2]),
        2.0 * xi_w * math.sin(0.5 * q_an[3]),
    ]
    Pi_an = wilson_4d_pi_aniso(q_an, Ns=6, N4=6, m=0.40, r=1.0, xi=xi_w, include_tadpole=True)
    ward_an = max(abs(sum(qh_an[mu] * Pi_an[mu][nu] for mu in range(4))) for nu in range(4))
    check(
        "P1b: broken-H4 anisotropic 4D Wilson Ward-Takahashi |q_hat_phys_mu Pi_{mu,nu}| < 1e-13 (Ns=N4=6, xi=1.35)",
        ward_an < 1e-13,
        f"max_res={ward_an:.3e}",
    )

    Pi_notad = wilson_4d_pi_aniso(q_an, Ns=6, N4=6, m=0.40, r=1.0, xi=xi_w, include_tadpole=False)
    ward_notad = max(abs(sum(qh_an[mu] * Pi_notad[mu][nu] for mu in range(4))) for nu in range(4))
    check(
        "C1 [control]: dropping seagull tadpole at xi=1.35 breaks Ward-Takahashi (res > 1e-2)",
        ward_notad > 1e-2,
        f"max_res_no_tadpole={ward_notad:.3e}",
    )

    # --- Part 1c: Photon mass Pi_{mu,mu}(0) exponential finite-volume decay ---
    pi0_vals = []
    max_iso0 = 0.0
    for N_sz in (6, 8, 10):
        P0 = wilson_4d_pi([0.0, 0.0, 0.0, 0.0], N=N_sz, m=0.50, r=1.0)
        pi0_vals.append(abs(P0[0][0]))
        max_iso0 = max(max_iso0, abs(P0[0][0] - P0[3][3]))
    check(
        "P2: 4D OS photon mass |Pi_11(0)| decays across N=6,8,10 to < 1e-3 (H_4 sanity |Pi_11-Pi_44| < 1e-13)",
        pi0_vals[0] > pi0_vals[1] > pi0_vals[2] and pi0_vals[2] < 1e-3 and max_iso0 < 1e-13,
        f"|Pi_11(0)|={[f'{v:.2e}' for v in pi0_vals]}, H4_sanity_diff={max_iso0:.2e}",
    )

    # --- Part 1d/e: Collins-Karsch head-to-head + genuine xi-anisotropy sensitivity & KS bridge ---
    N_cmp = 10
    q1_lat = 2.0 * math.pi / N_cmp
    qh2 = (2.0 * math.sin(0.5 * q1_lat)) ** 2
    Pi4_q1 = wilson_4d_pi([q1_lat, 0.0, 0.0, 0.0], N=N_cmp, m=0.40, r=1.0)
    Pi4_q4 = wilson_4d_pi([0.0, 0.0, 0.0, q1_lat], N=N_cmp, m=0.40, r=1.0)
    Pi4_0 = wilson_4d_pi([0.0, 0.0, 0.0, 0.0], N=N_cmp, m=0.40, r=1.0)
    PiE_4d = (Pi4_q1[3][3] - Pi4_0[3][3]) / qh2
    PiB_4d = (Pi4_q1[1][1] - Pi4_0[1][1]) / qh2
    PiT_4d = (Pi4_q4[0][0] - Pi4_0[0][0]) / qh2
    PiE_ks, PiB_ks = ks_kogut_susskind_pi_eb(N=N_cmp, m=0.40, r=1.0)
    alpha_em = 1.0 / 137.035999
    dc_ks = -0.5 * (4.0 * math.pi * alpha_em) * (PiE_ks - PiB_ks)
    dc_4d = -0.5 * (4.0 * math.pi * alpha_em) * (PiE_4d - PiB_4d)
    check(
        "P3a: N=10 Kogut-Susskind gives |Pi_E-Pi_B| > 1e-3; xi=1 4D OS satisfies H_4 sanity Pi_E==Pi_B==Pi_T",
        abs(PiE_ks - PiB_ks) > 1e-3 and abs(PiE_4d - PiB_4d) < 1e-13 and abs(PiE_4d - PiT_4d) < 1e-13,
        f"KS(dEB={PiE_ks-PiB_ks:+.6f}, dc/c={dc_ks:+.3e}); 4D_H4_sanity(dEB={PiE_4d-PiB_4d:+.2e}, dc/c={dc_4d:+.2e})",
    )

    # Non-trivial xi scan at Ns=6 bridging to independent analytic Kogut-Susskind (N=6)
    PiE_ks6, PiB_ks6 = ks_kogut_susskind_pi_eb(N=6, m=0.40, r=1.0)
    dEB_ks6 = PiE_ks6 - PiB_ks6
    q1_6 = 2.0 * math.pi / 6
    qh2_6 = (2.0 * math.sin(0.5 * q1_6)) ** 2
    xi_scan = []
    for xi_val, n4_val in ((0.75, 6), (1.0, 6), (1.5, 9), (3.0, 18), (6.0, 36)):
        Pq = wilson_4d_pi_aniso([q1_6, 0.0, 0.0, 0.0], Ns=6, N4=n4_val, m=0.40, r=1.0, xi=xi_val)
        P0 = wilson_4d_pi_aniso([0.0, 0.0, 0.0, 0.0], Ns=6, N4=n4_val, m=0.40, r=1.0, xi=xi_val)
        dEB = (Pq[3][3] - P0[3][3] - (Pq[1][1] - P0[1][1])) / qh2_6
        xi_scan.append((xi_val, dEB))
    d_075, d_100, d_150, d_300, d_600 = [v for _, v in xi_scan]
    rel_to_ks6 = abs(d_600 - dEB_ks6) / abs(dEB_ks6)
    check(
        "P3b: Pi_E(xi)-Pi_B(xi) changes sign across xi=1 and rises monotonically toward §74.2 Kogut-Susskind",
        d_075 < -5e-4 and abs(d_100) < 1e-13 and 5e-4 < d_150 < d_300 < d_600 and rel_to_ks6 < 0.25,
        f"dEB(0.75,1,1.5,3,6)=({d_075:+.5f},{d_100:+.1e},{d_150:+.5f},{d_300:+.5f},{d_600:+.5f}) vs KS_N6={dEB_ks6:+.5f}",
    )

    # --- Part 1f: Dim-6 H_4 rotational residual ---
    P0_8 = wilson_4d_pi([0.0, 0.0, 0.0, 0.0], N=8, m=0.40, r=1.0)
    diffs = []
    for qm in (0.30, 0.15):
        Pax = wilson_4d_pi([qm, 0.0, 0.0, 0.0], N=8, m=0.40, r=1.0)
        Pdg = wilson_4d_pi([qm / math.sqrt(2.0), qm / math.sqrt(2.0), 0.0, 0.0], N=8, m=0.40, r=1.0)
        diffs.append(((Pax[2][2] - P0_8[2][2]) - (Pdg[2][2] - P0_8[2][2])) / (qm * qm))
    h4_ratio = diffs[0] / diffs[1]
    check(
        "P4: dim-6 H_4 axis-vs-diagonal residual ratio q=0.30 / q=0.15 lies in (3.0, 6.0)",
        3.0 < h4_ratio < 6.0,
        f"diffs=({diffs[0]:+.3e}, {diffs[1]:+.3e}), ratio={h4_ratio:.3f}",
    )

    # --- Part 2: 1-loop electron self-energy (xi=1 H4 sanity + xi=1.35 anisotropic control) ---
    sig4, sig1 = wilson_4d_electron_z4_z1(N=8, m=0.40, r=1.0, xi=1.0)
    check(
        "P5: 1-loop electron self-energy at xi=1 (N=8) gives |sigma_4 - sigma_1| < 1e-11 (H_4 symmetry sanity check)",
        abs(sig4 - sig1) < 1e-11,
        f"sig4={sig4:+.10f}, sig1={sig1:+.10f}, |diff|={abs(sig4 - sig1):.2e}",
    )

    sig4_a, sig1_a = wilson_4d_electron_z4_z1(N=6, m=0.40, r=1.0, xi=1.35)
    check(
        "C2 [control]: non-unit xi breaks photon isotropy (xi=1.5) and electron kinetic isotropy (xi=1.35)",
        abs(d_150) > 5e-4 and abs(sig4_a - sig1_a) > 1e-2,
        f"|dEB(xi=1.5)|={abs(d_150):.3e}, |sig4-sig1|(xi=1.35)={abs(sig4_a - sig1_a):.3e}",
    )

    # --- Part 3: Osterwalder-Seiler reflection positivity + r=1.8 control ---
    max_G_err, min_site, min_link, herm_err, min_f, min_f_bad_r = verify_discrete_advance_rp()
    check(
        "P6a: 4D lattice scalar propagator matches analytic exponential and has positive site/link Gram matrices",
        max_G_err < 1e-13 and min_site > -1e-13 and min_link > -1e-13,
        f"|G_num-G_ana|={max_G_err:.2e}, min_site={min_site:+.2e}, min_link={min_link:+.2e}",
    )
    check(
        "P6b: 4D Wilson (r=1) fermion 12x12 R_link is Hermitian and positive semi-definite",
        herm_err < 1e-14 and min_f > -1e-13,
        f"Herm_err={herm_err:.2e}, min_eig={min_f:+.2e}",
    )
    check(
        "C3 [control]: violating Osterwalder-Seiler 0 < r <= 1 with r=1.8 yields strictly negative R_link eigenvalue",
        min_f_bad_r < -0.05,
        f"min_eig(r=1.8)={min_f_bad_r:+.6f}",
    )

    # --- Part 4: W1 discrete-advance O(eta^2) cancellation & 4D vacuum gradient isotropy ---
    c_ceil_2, cancel_2, coeff_4, table, W2_rel_err, v_iso, v_aniso = verify_w1_discrete_advance_and_isotropy()
    num_c4 = (table[1][2] / 2.25 - 1.0) / (0.05 ** 4)
    check(
        "P7a [exact]: Fraction O(eta^2) shift in sigma*G^2 is 0 and O(eta^4) coefficient is 7/11520",
        cancel_2 == Fraction(0, 1) and coeff_4 == Fraction(7, 11520),
        f"cancel_2={cancel_2}, coeff_4={coeff_4}",
    )
    check(
        "P7b: quadrature at eta=0.05 matches 7/11520 (tol 1e-6) and S^3(a) smooth-wall W_2 sum matches analytic (tol 1e-4)",
        abs(num_c4 - float(coeff_4)) < 1e-6 and W2_rel_err < 1e-4,
        f"c4_num={num_c4:.8f}, W2_rel_err={W2_rel_err:.2e}, sG2(eta=1)={table[3][2]:.6f}",
    )
    check(
        "P7c: 4D isotropic scalar lattice (N=8, xi=1) gives <d_mu f d_mu f> = 1/4 in all 4 dirs (H_4 sanity check)",
        all(abs(v - 0.25) < 1e-14 for v in v_iso),
        f"v_dirs={[round(v, 14) for v in v_iso]}",
    )
    check(
        "C4 [control]: unrenormalized sigma*G^2 has nonzero O(eta^2) shift -1/12; xi=1.5 scalar breaks gradient isotropy",
        c_ceil_2 == Fraction(-1, 12) and abs(v_aniso[3] - v_aniso[0]) > 0.1,
        f"c_ceil_2={c_ceil_2}, |v4-v1|(xi=1.5)={abs(v_aniso[3] - v_aniso[0]):.6f}",
    )

    dt = time.time() - t0
    print(f"\nElapsed: {dt:.2f}s")
    print("ALL PASS" if not FAIL else f"FAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
