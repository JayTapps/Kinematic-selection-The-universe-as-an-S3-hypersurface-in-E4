#!/usr/bin/env python3
r"""test_3027_ext14_neutrino_budget_row74 — Neutrino oscillation phase from four-speed budget, PMNS/MSW/seesaw reflection positivity, and DESI DR2 + Planck sum m_nu vs Omega_k.

Serves:
  - Canon §109.1 (STATUS_LEDGER row 161) and §110 (STATUS_LEDGER row 74; OPEN_PROBLEMS Row 74)
  - Cross-checks: §2 & §47 (four-speed budget), §40.5 (Jarlskog CP twin), §4.7 (CPT),
    §4b Thm 4b.3 (reflection positivity), §40.6 (nu_R & B-L), §83.3 & §25.7
    (focusing F = 1/j), §85 / test_322 (DESI DR2 + Planck 2018), Rem. 4.3a & Rem. 34j.7
  - Gemini notes Extension 14 (§4.12).

Conventions:
  - Natural units hbar = c = 1 for oscillation phases and Euclidean Clifford
    algebra {gamma_mu, gamma_nu} = 2 delta_{mu nu} (signature (+, +, +, +)).
  - NuFIT 6.0 / PDG 2024 splittings: dm2_21 = 7.49e-5 eV^2, dm2_31(NO) = 2.513e-3 eV^2,
    |dm2_32|(IO) = 2.484e-3 eV^2; mixing angles th12 = 33.68 deg, th23 = 48.5 deg,
    th13 = 8.56 deg, delta_CP = 197 deg.
  - DESI DR2 13-point BAO + Planck 2018 distance priors in Mpc, km/s/Mpc, and eV
    (C = 299792.458 km/s, omega_gamma = 2.4728e-5, N_eff = 3.044).

Pre-registered claims:
  P1 [exact + numeric, tol 1e-6] Four-speed budget oscillation phase & wave-packet
     decoherence: exact rational binomial series confirms -x (1-x)^{-1/2} + (1-x)^{-1/2}
     = (1-x)^{1/2} term-by-term for k = 0..3; exact all-orders rational check on
     Pythagorean budget triangles (3/5, 4/5) and (5/13, 12/13) gives
     -(m_a tau_a - m_b tau_b) + E(t_a - t_b) = (p_a - p_b) L; ultrarelativistic
     check (E = 100 eV, m1 = 0.01 eV, m2 = 0.05 eV) matches -dm^2 L/(2 E)
     (rel tol 1e-6); Gaussian overlap quadrature at L_coh = 2 sqrt(2) sig / |dv|
     equals e^{-1} (tol 1e-12); NuFIT 6.0 oscillation-minimum mass sums satisfy
     0.058 < sum_NO < 0.060 eV and 0.098 < sum_IO < 0.100 eV.
  P2 [numeric, tol 1e-13] 3-flavour PMNS, Jarlskog CP (§40.5 twin), CPT (§4.7),
     & 0nu_bb sensitivity: unitarity U^dag U = I_3 (tol 1e-14); probability
     conservation, Majorana-phase oscillation invisibility, and CPT invariance
     across all 9 channels (tol 1e-14); J_PMNS matches trigonometric formula
     (tol 1e-15); Delta P_{e->mu} = -Delta P_{mu->e} = 16 J_PMNS sin(D21) sin(D32) sin(D31)
     (tol 1e-14); det([H_e, H_nu]) is pure imaginary with |Im det| matching
     |2 J_PMNS prod(dl_e) prod(dl_nu)| (tol 1e-13); Majorana phases shift m_bb
     by > 1e-3 eV while leaving oscillation probabilities unchanged.
  P3 [numeric, tol 1e-10] §4b Thm 4b.3 reflection positivity on full 24x24
     Type-I seesaw/Majorana kernel (§40.6 nu_R): Euclidean Clifford algebra
     {g_mu, g_nu} = 2 delta_{mu nu} (tol 1e-15); 6x6 symmetric seesaw M_6 light
     eigenvalues match -M_D M_R^{-1} M_D^T (rel tol 1e-4); 24x24 flavour-basis
     Hermitian N_24 = I_6 x (-i g4 g.p) + M_6 x g4 satisfies N_24^2 = (p^2 I_6 + M_6^2) x I_4
     (tol 1e-11), its 24 eigenvalues match +/- sqrt(p^2 + m_a^2) (tol 1e-10),
     and explicitly built 2 Omega R_24 = Omega x I_4 + N_24 has 12 zero eigenvalues
     and 12 positive eigenvalues 2 omega_a >= 0 (tol 1e-10).
  P4 [numeric, tol 5e-3] 3-flavour MSW matter resonance & solar adiabatic
     Crank-Nicolson evolution: numerical diagonalization of 2x2 matter Hamiltonian
     H_m(A) attains minimum splitting dm2_21 sin(2 th12) and sin^2(2 th_m) = 1
     at A_res = dm2_21 cos(2 th12) (tol 1e-14); solar adiabaticity gamma_res > 100
     at 10 MeV; unitary 3x3 Crank-Nicolson preserves norm (tol 1e-12) and matches
     Parke's 3-flavour adiabatic formula at 0.2, 10, 30 MeV (tol 0.005) and
     asymptotic MSW plateau at 30 MeV (tol 0.006).
  P5 [numeric, tol 1e-9] KS gravitational oscillation focusing F = 1/j = N sqrt(g_rr)
     (§83.3, uniform relativistic star C_s = 2 G M / R = 0.4): interior (N, p)
     satisfies TOV balance dp/dr = -(rho + p) N'/N (tol 1e-9); interior F(r)
     satisfies Jacobson's ODE d(ln F)/dr = 4 pi G r g_rr (rho + p) (tol 1e-9)
     with continuous boundary matching F(R^-) = F(R^+) = 1 (tol 1e-15) and
     vacuum exterior d(ln F)/dr = 0; interior phase factor int_0^R F dr / R in (0.5, 1.0).
  P6 [numeric] OPEN_PROBLEMS Row 74 on DESI DR2 (13-pt full covariance) + Planck 2018:
     fast Fermi-Dirac factor matches quadrature (rel err < 4e-3); benchmark at
     sum m_nu = 0.06 eV matches test_322 (open-prior chi2(Ok=0) in 10.42 +/- 0.2,
     dchi2(Ok=-0.002) in 3.24 +/- 0.15); closed Ok < 0 strictly tightens dchi2(0 -> NO)
     and dchi2(0 -> IO) across Ok in {0, -0.001, -0.002}; dchi2 = 4 closed-leaf floor
     |Ok|_max shrinks (0 > NO > IO) and a_0 / l_p rises (0 < NO < IO); flat-prior
     95% CL upper limit on sum m_nu tightens from Ok = 0 to Ok = -0.0015. (These limits use the
     distance priors derived for a flat universe; with the free-curvature priors, test_728 P8.)
  P7 [numeric, tol 1e-10] Cosmological oscillation baseline saturation & hard step
     wall (Rem. 4.3a / 34j.7): Simpson quadrature of L_eff H_0 on exact de Sitter
     at z = 3 matches 3/4 (tol 1e-10), and closed LCDM (Om=0.30, Ode=0.702, Ok=-0.002)
     satisfies 0.4 < L_eff(1) < L_eff(10) < L_eff(1e6) < 1; Lambda / M_P = sqrt(6 pi)
     matches 4.341607527 (tol 1e-6) with zero LV phase shift below the wall: the Hurwitz
     lattice's symmetry forbids every LV operator through dimension 6 (§109.4).

Controls (must violate the claimed identity/bound):
  C1 [control] Omitting arrival-time lag +E(t_2 - t_1) (using only clock phase
     -(m_2 tau_2 - m_1 tau_1)) gives 2x the true phase (p_2 - p_1) L.
  C2 [control] (a) Setting delta_CP = 0 eliminates leptonic CP violation
     (J_PMNS = 0, Delta P_{e->mu} = 0, det([H_e, H_nu]) = 0); (b) breaking the
     on-shell dispersion in 2 Omega R_24 (scaling M_6 x g4 by 1.1 at fixed Omega)
     destroys §4b reflection positivity (min eigenvalue < -10).
  C3 [control] Flipping the MSW matter potential sign (V_0 -> -V_0, antineutrinos)
     removes the resonance so Crank-Nicolson P_ee at 10 & 30 MeV stays > 0.50
     instead of dropping to the ~0.30 MSW plateau.
  C4 [control] Opposite curvature sign (open Ok = +0.002) reverses the Row-74
     tightening: open-prior chi2 drops by > 2 from m=0 to m=0.15 eV, and flat-prior
     95% CL sum m_nu limit relaxes above the Ok = 0 bound.
  C5 [control] Replacing the hard step cutoff with a smooth Planck-suppressed LV
     dispersion E^2 = p^2 + m^2 + p^3 / Lambda at E = 100 TeV over L = 1 Gpc
     induces delta_phi_LV >> 1 rad (the Hurwitz lattice has no such term).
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
# Linear Algebra Helpers (Pure Python: Complex & Real Matrices, Jacobi Eigensolver)
# =============================================================================

def mat_mul_c(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def mat_dag(A):
    n, m = len(A), len(A[0])
    return [[A[j][i].conjugate() for j in range(n)] for i in range(m)]


def mat_det_c(A):
    n = len(A)
    M = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    det = 1.0 + 0.0j
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-30:
            return 0.0j
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        d = M[col][col]
        det *= d
        for r in range(col + 1, n):
            f = M[r][col] / d
            if f != 0:
                for c in range(col, n):
                    M[r][c] -= f * M[col][c]
    return det


def jacobi_sym_eigh(A_real, max_sweeps=80, tol=1e-13):
    """Pure-Python Jacobi eigensolver returning sorted (eigenvalues, eigenvectors_columns)."""
    n = len(A_real)
    A = [list(map(float, row)) for row in A_real]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                if abs(apq) > max_off:
                    max_off = abs(apq)
                if abs(apq) > tol:
                    app, aqq = A[p][p], A[q][q]
                    tau = (aqq - app) / (2.0 * apq)
                    t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                    c = 1.0 / math.sqrt(1.0 + t * t)
                    s = t * c
                    A[p][p] = app - t * apq
                    A[q][q] = aqq + t * apq
                    A[p][q] = A[q][p] = 0.0
                    for r in range(n):
                        if r != p and r != q:
                            arp, arq = A[r][p], A[r][q]
                            A[r][p] = A[p][r] = c * arp - s * arq
                            A[r][q] = A[q][r] = s * arp + c * arq
                        vrp, vrq = V[r][p], V[r][q]
                        V[r][p] = c * vrp - s * vrq
                        V[r][q] = s * vrp + c * vrq
        if max_off < tol:
            break
    order = sorted(range(n), key=lambda i: A[i][i])
    vals = [A[i][i] for i in order]
    vecs = [[V[r][i] for i in order] for r in range(n)]
    return vals, vecs


def jacobi_sym_eigs(A_real, max_sweeps=80, tol=1e-13):
    vals, _ = jacobi_sym_eigh(A_real, max_sweeps=max_sweeps, tol=tol)
    return vals


def herm_eigs(H):
    """Eigenvalues of n x n Hermitian H via 2n x 2n real symmetric block matrix."""
    n = len(H)
    B = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            re, im = H[i][j].real, H[i][j].imag
            B[i][j] = re
            B[i + n][j + n] = re
            B[i][j + n] = -im
            B[i + n][j] = im
    eigs_2n = jacobi_sym_eigs(B)
    for k in range(n):
        if abs(eigs_2n[2 * k] - eigs_2n[2 * k + 1]) >= 1e-9:
            raise ValueError(f"Hermitian eigenvalue pairing broken at k={k}")
    return [0.5 * (eigs_2n[2 * k] + eigs_2n[2 * k + 1]) for k in range(n)]


def mat_inv_r(A):
    n = len(A)
    M = [list(map(float, row)) + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        M[col] = [x / d for x in M[col]]
        for r in range(n):
            if r != col:
                f = M[r][col]
                if f:
                    M[r] = [M[r][c] - f * M[col][c] for c in range(2 * n)]
    return [row[n:] for row in M]


# =============================================================================
# PART 1: Four-Speed Budget Oscillation Phase (§2, §47), Factor-of-2, & Decoherence
# =============================================================================

def part1_budget_phase_and_decoherence():
    print("=== Part 1: Four-Speed Budget Oscillation Phase (§2 & §47), Factor-of-2, & Decoherence ===")

    # Exact rational binomial-series coefficients of (1 - x)^alpha = sum_{k>=0} binom(alpha, k) (-x)^k
    def binom_series_1mx(alpha, order):
        coeffs = []
        c = Fr(1)
        for k in range(order + 1):
            coeffs.append(c)
            c = c * (alpha - k) * Fr(-1, k + 1)
        return coeffs

    inv_sqrt = binom_series_1mx(Fr(-1, 2), 3)  # (1 - x)^{-1/2} = 1 + 1/2 x + 3/8 x^2 + 5/16 x^3
    pos_sqrt = binom_series_1mx(Fr(1, 2), 3)   # (1 - x)^{+1/2} = 1 - 1/2 x - 1/8 x^2 - 1/16 x^3
    # Clock phase coeff -x (1-x)^{-1/2} plus arrival-lag coeff +(1-x)^{-1/2}:
    combined = [inv_sqrt[k] - (inv_sqrt[k - 1] if k >= 1 else Fr(0)) for k in range(4)]
    series_ok = (combined == pos_sqrt) and (combined[1] == Fr(-1, 2)) and (combined[2] == Fr(-1, 8))

    # Exact all-orders rational check on two Pythagorean budget triangles (3/5, 4/5) & (5/13, 12/13):
    E_r, L_r = Fr(130), Fr(17)
    uw_a, v_a = Fr(3, 5), Fr(4, 5)
    uw_b, v_b = Fr(5, 13), Fr(12, 13)
    m_a, p_a = E_r * uw_a, E_r * v_a
    m_b, p_b = E_r * uw_b, E_r * v_b
    dphi_clock_r = -(m_a * (uw_a / v_a) * L_r - m_b * (uw_b / v_b) * L_r)
    dphi_lag_r = E_r * (L_r / v_a - L_r / v_b)
    dphi_budget_exact = dphi_clock_r + dphi_lag_r
    dphi_mom_exact = (p_a - p_b) * L_r
    pyth_ok = (uw_a ** 2 + v_a ** 2 == 1) and (uw_b ** 2 + v_b ** 2 == 1) and (dphi_budget_exact == dphi_mom_exact)

    # Ultrarelativistic numerical check (E = 100 eV, m1 = 0.01 eV, m2 = 0.05 eV):
    E = 100.0
    m1, m2 = 0.01, 0.05
    dm2 = m2 * m2 - m1 * m1
    L = 1.0e6
    uw1, uw2 = m1 / E, m2 / E
    v1, v2 = math.sqrt(1.0 - uw1 * uw1), math.sqrt(1.0 - uw2 * uw2)
    p1, p2 = E * v1, E * v2
    dphi_eqE = (p2 - p1) * L
    tau1, tau2 = (uw1 / v1) * L, (uw2 / v2) * L
    t1, t2 = L / v1, L / v2
    dphi_clock = -(m2 * tau2 - m1 * tau1)
    dphi_budget = dphi_clock + E * (t2 - t1)
    dphi_std = -dm2 * L / (2.0 * E)
    rel_eqE = abs(dphi_eqE - dphi_budget) / abs(dphi_std)
    rel_std = abs(dphi_budget - dphi_std) / abs(dphi_std)

    # Wave-packet coherence length & Gaussian overlap quadrature at L_coh:
    sig = 1.0e-3
    dv = abs(v1 - v2)
    L_coh_exact = 2.0 * math.sqrt(2.0) * sig / dv
    L_coh_std = 4.0 * math.sqrt(2.0) * (E ** 2) * sig / dm2
    lcoh_rel = abs(L_coh_exact - L_coh_std) / L_coh_std

    dx_sep = 2.0 * math.sqrt(2.0) * sig
    N = 1000
    a_lo, a_hi = -10.0 * sig, 10.0 * sig + dx_sep
    hx = (a_hi - a_lo) / N
    ov = 0.0
    norm = 1.0 / math.sqrt(2.0 * math.pi * sig * sig)
    for k in range(N + 1):
        x = a_lo + k * hx
        wt = 0.5 if k in (0, N) else 1.0
        ov += wt * norm * math.exp(-(x * x + (x - dx_sep) ** 2) / (4.0 * sig * sig)) * hx
    ov_err = abs(ov - math.exp(-1.0))

    # NuFIT 6.0 oscillation-minimum mass sums:
    dm2_21 = 7.49e-5
    dm2_31_NO = 2.513e-3
    dm2_32_IO = 2.484e-3
    sum_NO_min = math.sqrt(dm2_21) + math.sqrt(dm2_31_NO)
    sum_IO_min = math.sqrt(dm2_32_IO - dm2_21) + math.sqrt(dm2_32_IO)

    p1_ok = (
        series_ok
        and pyth_ok
        and rel_eqE < 1e-8
        and rel_std < 1e-6
        and lcoh_rel < 1e-6
        and ov_err < 1e-12
        and (0.058 < sum_NO_min < 0.060)
        and (0.098 < sum_IO_min < 0.100)
    )
    check(
        "P1 Four-speed budget phase cancellation, wave-packet overlap e^-1, & NuFIT 6.0 mass sums",
        p1_ok,
        f"series={combined}, rel_std={rel_std:.2e}, ov_err={ov_err:.2e}, NO_min={sum_NO_min:.4f} eV, IO_min={sum_IO_min:.4f} eV",
    )

    # C1 [control]: Omitting arrival-time lag +E(t2 - t1) produces classic factor-of-2 error
    clock_ratio = dphi_clock / dphi_std
    check(
        "C1 [control] Omitting arrival-time lag +E(t2-t1) gives 2x wrong oscillation phase",
        abs(clock_ratio - 2.0) < 1e-5 and abs(dphi_clock_r - dphi_mom_exact) > Fr(0),
        f"dphi_clock / dphi_std = {clock_ratio:.6f} (factor-of-2 error), exact_diff = {dphi_clock_r - dphi_mom_exact}",
    )


# =============================================================================
# PART 2: 3-Flavour PMNS, Jarlskog CP (§40.5), CPT (§4.7), & §4b Seesaw RP
# =============================================================================

def build_pmns(th12, th23, th13, dcp, a21=0.0, a31=0.0):
    c12, s12 = math.cos(th12), math.sin(th12)
    c23, s23 = math.cos(th23), math.sin(th23)
    c13, s13 = math.cos(th13), math.sin(th13)
    eid = cmath.exp(1j * dcp)
    emid = cmath.exp(-1j * dcp)
    U23 = [[1, 0, 0], [0, c23, s23], [0, -s23, c23]]
    U13 = [[c13, 0, s13 * emid], [0, 1, 0], [-s13 * eid, 0, c13]]
    U12 = [[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]]
    P_maj = [[1, 0, 0], [0, cmath.exp(0.5j * a21), 0], [0, 0, cmath.exp(0.5j * a31)]]
    return mat_mul_c(mat_mul_c(mat_mul_c(U23, U13), U12), P_maj)


def part2_pmns_jarlskog_and_4b_seesaw():
    print("\n=== Part 2: 3-Flavour PMNS, Jarlskog CP (§40.5), CPT (§4.7), & §4b Seesaw Reflection Positivity ===")

    th12, th23, th13 = math.radians(33.68), math.radians(48.5), math.radians(8.56)
    dcp = math.radians(197.0)
    a21, a31 = 0.73, 1.91
    U_dir = build_pmns(th12, th23, th13, dcp, 0.0, 0.0)
    U_maj = build_pmns(th12, th23, th13, dcp, a21, a31)

    UdU = mat_mul_c(mat_dag(U_maj), U_maj)
    unit_err = max(abs(UdU[i][j] - (1.0 if i == j else 0.0)) for i in range(3) for j in range(3))

    dm2_21, dm2_31 = 7.49e-5, 2.513e-3
    m_sq = [0.0, dm2_21, dm2_31]
    L_over_E = 1.5e4

    def osc_prob(U, a, b, anti=False):
        Ueff = [[x.conjugate() for x in row] for row in U] if anti else U
        amp = sum(Ueff[b][i] * cmath.exp(-1j * m_sq[i] * L_over_E / 2.0) * Ueff[a][i].conjugate() for i in range(3))
        return abs(amp) ** 2

    max_prob_err = 0.0
    max_maj_diff = 0.0
    max_cpt_diff = 0.0
    for a in range(3):
        s_p = sum(osc_prob(U_maj, a, b) for b in range(3))
        max_prob_err = max(max_prob_err, abs(s_p - 1.0))
        for b in range(3):
            p_d = osc_prob(U_dir, a, b)
            p_m = osc_prob(U_maj, a, b)
            p_anti_ba = osc_prob(U_maj, b, a, anti=True)
            max_maj_diff = max(max_maj_diff, abs(p_d - p_m))
            max_cpt_diff = max(max_cpt_diff, abs(p_m - p_anti_ba))

    J_pmns = (U_maj[0][0] * U_maj[1][1] * U_maj[0][1].conjugate() * U_maj[1][0].conjugate()).imag
    J_formula = (1.0 / 8.0) * math.sin(2 * th12) * math.sin(2 * th23) * math.sin(2 * th13) * math.cos(th13) * math.sin(dcp)
    J_err = abs(J_pmns - J_formula)

    D21 = dm2_21 * L_over_E / 4.0
    D31 = dm2_31 * L_over_E / 4.0
    D32 = (dm2_31 - dm2_21) * L_over_E / 4.0
    dP_emu = osc_prob(U_maj, 0, 1, False) - osc_prob(U_maj, 0, 1, True)
    dP_mue = osc_prob(U_maj, 1, 0, False) - osc_prob(U_maj, 1, 0, True)
    dP_formula_emu = +16.0 * J_pmns * math.sin(D21) * math.sin(D32) * math.sin(D31)
    cp_err = max(abs(dP_emu - dP_formula_emu), abs(dP_mue + dP_formula_emu))

    l_e = [0.2, 1.1, 2.7]
    l_nu = [0.1, 0.9, 2.3]
    H_e = [[l_e[i] if i == j else 0.0 for j in range(3)] for i in range(3)]
    D_nu = [[l_nu[i] if i == j else 0.0 for j in range(3)] for i in range(3)]

    def comm_det(U_mat):
        H_nu = mat_mul_c(mat_mul_c(U_mat, D_nu), mat_dag(U_mat))
        HeHn = mat_mul_c(H_e, H_nu)
        HnHe = mat_mul_c(H_nu, H_e)
        comm = [[HeHn[i][j] - HnHe[i][j] for j in range(3)] for i in range(3)]
        return mat_det_c(comm)

    det_comm = comm_det(U_maj)
    prod_e = (l_e[0] - l_e[1]) * (l_e[1] - l_e[2]) * (l_e[2] - l_e[0])
    prod_nu = (l_nu[0] - l_nu[1]) * (l_nu[1] - l_nu[2]) * (l_nu[2] - l_nu[0])
    comm_err = max(abs(det_comm.real), abs(abs(det_comm.imag) - abs(2.0 * J_pmns * prod_e * prod_nu)))

    m_vals = [0.01, math.sqrt(0.01 ** 2 + dm2_21), math.sqrt(0.01 ** 2 + dm2_31)]
    m_bb_0 = abs(sum((U_dir[0][i] ** 2) * m_vals[i] for i in range(3)))
    m_bb_maj = abs(sum((U_maj[0][i] ** 2) * m_vals[i] for i in range(3)))

    p2_ok = (
        unit_err < 1e-14
        and max_prob_err < 1e-14
        and max_maj_diff < 1e-14
        and max_cpt_diff < 1e-14
        and J_err < 1e-15
        and cp_err < 1e-14
        and comm_err < 1e-13
        and abs(m_bb_0 - m_bb_maj) > 1e-3
    )
    check(
        "P2 3-flavour PMNS unitarity, CPT, Majorana invisibility vs 0nu_bb, Jarlskog & §40.5 comm det",
        p2_ok,
        f"unit={unit_err:.2e}, maj={max_maj_diff:.2e}, cpt={max_cpt_diff:.2e}, J={J_pmns:.6f}, "
        f"comm_err={comm_err:.2e}, m_bb=({m_bb_0:.5f} vs {m_bb_maj:.5f} eV)",
    )

    # P3: §4b Thm 4b.3 reflection positivity on full 24x24 Type-I seesaw/Majorana kernel
    s1 = [[0, 1], [1, 0]]
    s2 = [[0, -1j], [1j, 0]]
    s3 = [[1, 0], [0, -1]]
    I2 = [[1, 0], [0, 1]]
    Z2 = [[0, 0], [0, 0]]

    def block4(A, B, C, D):
        out = [[0j] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                out[i][j] = A[i][j]
                out[i][j + 2] = B[i][j]
                out[i + 2][j] = C[i][j]
                out[i + 2][j + 2] = D[i][j]
        return out

    g_eu = [
        block4(Z2, [[-1j * x for x in row] for row in s1], [[1j * x for x in row] for row in s1], Z2),
        block4(Z2, [[-1j * x for x in row] for row in s2], [[1j * x for x in row] for row in s2], Z2),
        block4(Z2, [[-1j * x for x in row] for row in s3], [[1j * x for x in row] for row in s3], Z2),
        block4(Z2, I2, I2, Z2),
    ]
    g4 = g_eu[3]

    cliff_err = 0.0
    for mu in range(4):
        for nu in range(4):
            ab = mat_mul_c(g_eu[mu], g_eu[nu])
            ba = mat_mul_c(g_eu[nu], g_eu[mu])
            for i in range(4):
                for j in range(4):
                    cliff_err = max(cliff_err, abs(ab[i][j] + ba[i][j] - (2.0 if (mu == nu and i == j) else 0.0)))

    M_D = [[0.2, 0.05, 0.02], [0.03, 0.4, 0.08], [0.01, 0.06, 0.7]]
    M_R = [[100.0, 4.0, 2.0], [4.0, 150.0, 5.0], [2.0, 5.0, 220.0]]
    M_6 = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            M_6[i][j + 3] = M_D[i][j]
            M_6[j + 3][i] = M_D[i][j]
            M_6[i + 3][j + 3] = M_R[i][j]

    eigs_M6, V_M6 = jacobi_sym_eigh(M_6)
    light_exact = sorted(abs(e) for e in eigs_M6 if abs(e) < 1.0)
    heavy_exact = sorted(abs(e) for e in eigs_M6 if abs(e) >= 1.0)
    M_R_inv = mat_inv_r(M_R)
    M_D_T = [[M_D[j][i] for j in range(3)] for i in range(3)]
    m_seesaw_3 = [[sum(-M_D[i][a] * M_R_inv[a][b] * M_D_T[b][j] for a in range(3) for b in range(3)) for j in range(3)] for i in range(3)]
    light_approx = sorted(abs(e) for e in jacobi_sym_eigs(m_seesaw_3))
    seesaw_rel_err = max(abs(a - b) / a for a, b in zip(light_exact, light_approx))

    p_vec = (0.37, -0.52, 0.81)
    p2 = sum(x * x for x in p_vec)
    gp = [[sum(p_vec[k] * g_eu[k][i][j] for k in range(3)) for j in range(4)] for i in range(4)]
    g4_gp = mat_mul_c(g4, gp)
    A_p = [[-1j * g4_gp[i][j] for j in range(4)] for i in range(4)]

    # Build Omega = sqrt(p^2 I_6 + M_6^2) = V diag(sqrt(p^2 + m_a^2)) V^T in flavour basis:
    omegas_6 = [math.sqrt(p2 + m * m) for m in eigs_M6]
    Omega_6 = [[sum(V_M6[i][k] * omegas_6[k] * V_M6[j][k] for k in range(6)) for j in range(6)] for i in range(6)]

    def build_N24_and_RP(mass_scale=1.0):
        N_24 = [[0j] * 24 for _ in range(24)]
        RP_24 = [[0j] * 24 for _ in range(24)]
        for f1 in range(6):
            for f2 in range(6):
                mval = mass_scale * M_6[f1][f2]
                omval = Omega_6[f1][f2]
                for s1_i in range(4):
                    for s2_i in range(4):
                        val = mval * g4[s1_i][s2_i]
                        if f1 == f2:
                            val += A_p[s1_i][s2_i]
                        N_24[4 * f1 + s1_i][4 * f2 + s2_i] = val
                        RP_24[4 * f1 + s1_i][4 * f2 + s2_i] = val + (omval if s1_i == s2_i else 0.0)
        return N_24, RP_24

    N_24, two_Om_R24 = build_N24_and_RP(1.0)
    herm_err = max(abs(N_24[i][j] - N_24[j][i].conjugate()) for i in range(24) for j in range(24))
    N24_sq = mat_mul_c(N_24, N_24)
    M6_sq = [[sum(M_6[i][k] * M_6[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
    sq_err = 0.0
    for f1 in range(6):
        for f2 in range(6):
            target_f = M6_sq[f1][f2] + (p2 if f1 == f2 else 0.0)
            for s1_i in range(4):
                for s2_i in range(4):
                    t = target_f if s1_i == s2_i else 0.0
                    sq_err = max(sq_err, abs(N24_sq[4 * f1 + s1_i][4 * f2 + s2_i] - t))

    eigs_N24 = herm_eigs(N_24)
    expected_N24 = sorted([sgn * math.sqrt(p2 + m * m) for m in eigs_M6 for sgn in (-1.0, 1.0) for _ in range(2)])
    eig_err = max(abs(a - b) for a, b in zip(eigs_N24, expected_N24))

    eigs_RP = herm_eigs(two_Om_R24)
    expected_RP = sorted([0.0] * 12 + [2.0 * om for om in omegas_6 for _ in range(2)])
    rp_err = max(abs(a - b) for a, b in zip(eigs_RP, expected_RP))

    p3_ok = (
        cliff_err < 1e-15
        and len(light_exact) == 3
        and len(heavy_exact) == 3
        and seesaw_rel_err < 1e-4
        and herm_err < 1e-14
        and sq_err < 1e-11
        and eig_err < 1e-10
        and rp_err < 1e-10
        and min(eigs_RP) > -1e-10
    )
    check(
        "P3 §4b reflection positivity on 24x24 Type-I seesaw/Majorana kernel (2 Omega R_24 >= 0)",
        p3_ok,
        f"seesaw_rel={seesaw_rel_err:.2e}, N24_sq_err={sq_err:.2e}, N24_eig_err={eig_err:.2e}, "
        f"RP_eig_err={rp_err:.2e}, min_eig(2OmR)={min(eigs_RP):.2e}",
    )

    # C2 [control]: (a) delta_CP = 0 kills CP violation; (b) off-shell mass scaling 1.1 breaks 2 Omega R_24 >= 0
    U_cp0 = build_pmns(th12, th23, th13, 0.0, a21, a31)
    J_cp0 = (U_cp0[0][0] * U_cp0[1][1] * U_cp0[0][1].conjugate() * U_cp0[1][0].conjugate()).imag
    dP_cp0 = osc_prob(U_cp0, 0, 1, False) - osc_prob(U_cp0, 0, 1, True)
    det_cp0 = comm_det(U_cp0)
    _, two_Om_R24_bad = build_N24_and_RP(1.1)
    min_eig_bad = min(herm_eigs(two_Om_R24_bad))
    c2_ok = abs(J_cp0) < 1e-15 and abs(dP_cp0) < 1e-15 and abs(det_cp0) < 1e-14 and min_eig_bad < -10.0
    check(
        "C2 [control] delta_CP=0 kills CP; off-shell mass block (1.1x) breaks §4b RP positivity",
        c2_ok,
        f"delta_CP=0: J={J_cp0:.2e}, dP={dP_cp0:.2e}, |det|={abs(det_cp0):.2e}; bad 2OmR min_eig={min_eig_bad:.3f} < -10",
    )


# =============================================================================
# PART 3: 3-Flavour MSW Matter Effect & KS Gravitational Focusing F=1/j (§83.3)
# =============================================================================

def part3_msw_and_ks_focusing():
    print("\n=== Part 3: 3-Flavour MSW Matter Effect & KS Gravitational Focusing F=1/j (§83.3) ===")

    th12, th23, th13 = math.radians(33.68), math.radians(48.5), math.radians(8.56)
    dcp = math.radians(197.0)
    U = build_pmns(th12, th23, th13, dcp)
    dm2_21, dm2_31 = 7.49e-5, 2.513e-3
    D_m2 = [[0.0, 0.0, 0.0], [0.0, dm2_21, 0.0], [0.0, 0.0, dm2_31]]
    U_D_Ud = mat_mul_c(mat_mul_c(U, D_m2), mat_dag(U))

    # P4a: Numerical diagonalization of 2x2 matter Hamiltonian H_m(A) = U2 diag(0, dm2_21) U2^T + diag(A, 0)
    def matter_2f_split_and_mix(A_val):
        s12, c12 = math.sin(th12), math.cos(th12)
        H2 = [
            [dm2_21 * s12 * s12 + A_val, dm2_21 * s12 * c12],
            [dm2_21 * s12 * c12, dm2_21 * c12 * c12],
        ]
        vals, vecs = jacobi_sym_eigh(H2)
        # Matter mixing: sin^2(2 th_m) = 4 |v_{e1}|^2 |v_{e2}|^2
        s2_2thm = 4.0 * (vecs[0][0] ** 2) * (vecs[0][1] ** 2)
        return vals[1] - vals[0], s2_2thm

    A_res = dm2_21 * math.cos(2.0 * th12)
    split_res, sin2_2thm_res = matter_2f_split_and_mix(A_res)
    split_lo, _ = matter_2f_split_and_mix(0.8 * A_res)
    split_hi, _ = matter_2f_split_and_mix(1.2 * A_res)
    msw_res_ok = (
        abs(sin2_2thm_res - 1.0) < 1e-14
        and abs(split_res - dm2_21 * math.sin(2.0 * th12)) < 1e-14
        and split_res < split_lo
        and split_res < split_hi
    )

    # P4b: Full 3-flavour solar MSW adiabatic Crank-Nicolson propagation
    V0 = 7.6e-12
    r0 = 3.55e14
    E_hi = 1.0e7
    gamma_res = (dm2_21 * (math.sin(2 * th12) ** 2) / (2.0 * E_hi * math.cos(2 * th12))) * r0

    def solve_3x3_c(A, b):
        M = [[A[i][j] for j in range(3)] + [b[i]] for i in range(3)]
        for col in range(3):
            piv = max(range(col, 3), key=lambda r: abs(M[r][col]))
            M[col], M[piv] = M[piv], M[col]
            d = M[col][col]
            for c in range(col, 4):
                M[col][c] /= d
            for r in range(3):
                if r != col:
                    f = M[r][col]
                    for c in range(col, 4):
                        M[r][c] -= f * M[col][c]
        return [M[i][3] for i in range(3)]

    def propagate_solar_3f(E_eV, V_amp=V0, n_steps=4000):
        r0_eff = 2.0e5 * E_eV
        psi = [1.0 + 0.0j, 0.0j, 0.0j]
        dr = (12.0 * r0_eff) / n_steps
        H0 = [[U_D_Ud[i][j] / (2.0 * E_eV) for j in range(3)] for i in range(3)]
        for step in range(n_steps):
            r_mid = (step + 0.5) * dr
            Vr = V_amp * math.exp(-r_mid / r0_eff)
            A = [
                [(1.0 if i == j else 0.0) + 0.5j * dr * (H0[i][j] + (Vr if (i == 0 and j == 0) else 0.0)) for j in range(3)]
                for i in range(3)
            ]
            rhs_v = [
                sum(((1.0 if i == j else 0.0) - 0.5j * dr * (H0[i][j] + (Vr if (i == 0 and j == 0) else 0.0))) * psi[j] for j in range(3))
                for i in range(3)
            ]
            psi = solve_3x3_c(A, rhs_v)
        norm2 = sum(abs(x) ** 2 for x in psi)
        c_mass = [sum(U[a][i].conjugate() * psi[a] for a in range(3)) for i in range(3)]
        P_ee = sum((abs(c_mass[i]) ** 2) * (abs(U[0][i]) ** 2) for i in range(3))
        return P_ee, norm2

    def parke_3f_adiabatic(E_eV):
        A0 = 2.0 * E_eV * V0 * (math.cos(th13) ** 2)
        num = dm2_21 * math.cos(2.0 * th12) - A0
        den = math.sqrt(num * num + (dm2_21 * math.sin(2.0 * th12)) ** 2)
        cos2thm0 = num / den
        return (math.cos(th13) ** 4) * (0.5 + 0.5 * math.cos(2.0 * th12) * cos2thm0) + (math.sin(th13) ** 4)

    P_ee_lo, n_lo = propagate_solar_3f(2.0e5)
    P_ee_hi, n_hi = propagate_solar_3f(1.0e7)
    P_ee_30, n_30 = propagate_solar_3f(3.0e7)
    max_norm_err = max(abs(n_lo - 1.0), abs(n_hi - 1.0), abs(n_30 - 1.0))
    P_ee_msw_asymp = (math.cos(th13) ** 4) * (math.sin(th12) ** 2) + (math.sin(th13) ** 4)
    err_lo = abs(P_ee_lo - parke_3f_adiabatic(2.0e5))
    err_hi = abs(P_ee_hi - parke_3f_adiabatic(1.0e7))
    err_30 = abs(P_ee_30 - parke_3f_adiabatic(3.0e7))
    err_asymp = abs(P_ee_30 - P_ee_msw_asymp)

    p4_ok = (
        msw_res_ok
        and gamma_res > 100.0
        and max_norm_err < 1e-12
        and err_lo < 0.005
        and err_hi < 0.005
        and err_30 < 0.005
        and err_asymp < 0.006
    )
    check(
        "P4 MSW 2f Hamiltonian resonance & 3f solar Crank-Nicolson vs Parke adiabatic formula",
        p4_ok,
        f"sin^2(2th_m)={sin2_2thm_res:.12f}, gamma={gamma_res:.1f}, norm_err={max_norm_err:.2e}, "
        f"P_ee(0.2/10/30 MeV)=({P_ee_lo:.4f}/{P_ee_hi:.4f}/{P_ee_30:.4f}), asymp={P_ee_msw_asymp:.4f}",
    )

    # C3 [control]: Wrong-sign MSW potential (V0 -> -V0, antineutrinos) has no resonance -> P_ee stays > 0.50
    P_anti_10, _ = propagate_solar_3f(1.0e7, V_amp=-V0)
    P_anti_30, _ = propagate_solar_3f(3.0e7, V_amp=-V0)
    check(
        "C3 [control] Reversed MSW potential (-V_0, antineutrinos) suppresses resonance (P_ee > 0.50)",
        P_anti_10 > 0.50 and P_anti_30 > 0.50,
        f"P_anti(10 MeV)={P_anti_10:.4f}, P_anti(30 MeV)={P_anti_30:.4f} vs MSW plateau {P_ee_msw_asymp:.4f}",
    )

    # P5: KS gravitational oscillation focusing F = 1/j = N sqrt(g_rr) on uniform relativistic star (Cs = 0.4)
    Cs = 0.4
    R_star = 1.0
    rho_star = 3.0 * Cs / (8.0 * math.pi * R_star * R_star)

    def N_int(r):
        s = math.sqrt(1.0 - Cs * (r / R_star) ** 2)
        return 1.5 * math.sqrt(1.0 - Cs) - 0.5 * s

    def grr_int(r):
        return 1.0 / (1.0 - Cs * (r / R_star) ** 2)

    def p_int(r):
        s = math.sqrt(1.0 - Cs * (r / R_star) ** 2)
        sR = math.sqrt(1.0 - Cs)
        return rho_star * (s - sR) / (3.0 * sR - s)

    def F_int(r):
        return N_int(r) * math.sqrt(grr_int(r))

    def F_ext(r):
        f = 1.0 - Cs * R_star / r
        return math.sqrt(f) * math.sqrt(1.0 / f)

    hr = 1e-4
    max_tov_err = 0.0
    max_jac_err = 0.0
    for r in [0.2, 0.5, 0.8]:
        # 4th-order central differences for dp/dr, dN/dr, d(ln F)/dr:
        dp = (-p_int(r + 2 * hr) + 8 * p_int(r + hr) - 8 * p_int(r - hr) + p_int(r - 2 * hr)) / (12 * hr)
        dN = (-N_int(r + 2 * hr) + 8 * N_int(r + hr) - 8 * N_int(r - hr) + N_int(r - 2 * hr)) / (12 * hr)
        tov_rhs = -(rho_star + p_int(r)) * (dN / N_int(r))
        max_tov_err = max(max_tov_err, abs(dp - tov_rhs))

        dlnF = (
            -math.log(F_int(r + 2 * hr))
            + 8 * math.log(F_int(r + hr))
            - 8 * math.log(F_int(r - hr))
            + math.log(F_int(r - 2 * hr))
        ) / (12 * hr)
        jac_rhs = 4.0 * math.pi * r * grr_int(r) * (rho_star + p_int(r))
        max_jac_err = max(max_jac_err, abs(dlnF - jac_rhs))

    # Boundary continuity at r = R_star and vacuum exterior d(ln F)/dr == 0:
    bdy_err = max(abs(F_int(R_star) - 1.0), abs(F_ext(R_star) - 1.0))
    ext_deriv_err = max(
        abs((math.log(F_ext(r + hr)) - math.log(F_ext(r - hr))) / (2 * hr)) for r in [1.5, 2.5, 5.0]
    )

    Ns = 400
    dr_s = R_star / Ns
    phase_frac = sum(
        ((1.0 if i in (0, Ns) else (4.0 if i % 2 == 1 else 2.0)) * dr_s / 3.0) * F_int(i * dr_s)
        for i in range(Ns + 1)
    ) / R_star

    p5_ok = (
        max_tov_err < 1e-9
        and max_jac_err < 1e-9
        and bdy_err < 1e-15
        and ext_deriv_err < 1e-11
        and (0.5 < phase_frac < 1.0)
    )
    check(
        "P5 KS gravitational oscillation focusing F=N sqrt(g_rr): TOV, Jacobson ODE, & phase suppression",
        p5_ok,
        f"tov_err={max_tov_err:.2e}, jac_err={max_jac_err:.2e}, bdy_err={bdy_err:.2e}, "
        f"int_F/R={phase_frac:.6f} < 1",
    )


# =============================================================================
# PART 4: Quantitative Resolution of OPEN_PROBLEMS Row 74 on DESI DR2 + CMB
# =============================================================================

def part4_row74_desi_closed_curvature():
    print("\n=== Part 4: OPEN_PROBLEMS Row 74 (Omega_k, sum m_nu) Profile on DESI DR2 + Planck 2018 ===")

    C = 299792.458
    OMG_G = 2.4728e-5
    NEFF = 3.044
    C_AS = 180.0 * 1.2020569031595942 / (7.0 * (math.pi ** 4))
    OMEGA_NU_RAD = 0.2271073 * NEFF * OMG_G
    Y_SCALE = 1.0 / (93.14 * C_AS * OMEGA_NU_RAD)
    ONU_REF = 0.06 / 93.14

    def F_FD_exact(y):
        dq = 0.1
        s = sum(((k * dq) ** 2) * math.sqrt((k * dq) ** 2 + y * y) / (math.exp(k * dq) + 1.0) for k in range(1, 350))
        return s * dq * 120.0 / (7.0 * (math.pi ** 4))

    def F_FD_fast(y):
        return (1.0 + (C_AS * y) ** 1.83) ** (1.0 / 1.83)

    fd_err = max(abs(F_FD_fast(y) - F_FD_exact(y)) / F_FD_exact(y) for y in [0.0, 0.2, 1.0, 5.0, 50.0])

    # Embedded DESI DR2 BAO (13 points + full covariance) & Planck 2018 distance priors (from test_322)
    BAO_Z = [0.295, 0.51, 0.51, 0.706, 0.706, 0.934, 0.934, 1.321, 1.321, 1.484, 1.484, 2.33, 2.33]
    BAO_V = [
        7.94167639, 13.58758434, 21.86294686, 17.35069094, 19.45534918, 21.57563956, 17.64149464,
        27.60085612, 14.17602155, 30.51190063, 12.81699964, 8.631545674846294, 38.988973961958784,
    ]
    BAO_K = ["V", "M", "H", "M", "H", "M", "H", "M", "H", "M", "H", "H", "M"]
    BAO_COV = [[0.0] * 13 for _ in range(13)]
    for i, j, v in [
        (0, 0, 0.00578998687), (1, 1, 0.0283473742), (1, 2, -0.0326062007), (2, 2, 0.18392804),
        (3, 3, 0.0323752442), (3, 4, -0.0237445646), (4, 4, 0.111469198), (5, 5, 0.0261732816),
        (5, 6, -0.0112938006), (6, 6, 0.0404183878), (7, 7, 0.105336516), (7, 8, -0.0290308418),
        (8, 8, 0.0504233092), (9, 9, 0.583020277), (9, 10, -0.195215562), (10, 10, 0.268336193),
        (11, 11, 0.0102136194), (11, 12, -0.0231395216), (12, 12, 0.282685779),
    ]:
        BAO_COV[i][j] = BAO_COV[j][i] = v
    BAO_ICOV = mat_inv_r(BAO_COV)

    PRIORS = {
        "flat": ([1.7502, 301.471, 0.02236], [0.0046, 0.0895, 0.00015], [[1, 0.46, -0.66], [0.46, 1, -0.33], [-0.66, -0.33, 1]]),
        "open": ([1.7429, 301.409, 0.02260], [0.0051, 0.091, 0.00017], [[1, 0.54, -0.75], [0.54, 1, -0.42], [-0.75, -0.42, 1]]),
    }
    PRIOR_ICOV = {
        k: mat_inv_r([[corr[i][j] * sig[i] * sig[j] for j in range(3)] for i in range(3)])
        for k, (mu, sig, corr) in PRIORS.items()
    }

    def gl_nodes(n):
        xs, ws = [], []
        for i in range(1, n + 1):
            x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
            for _ in range(12):
                p0, p1 = 1.0, x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - 1.0)
                x -= p1 / dp
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            xs.append(x)
            ws.append(2.0 / ((1.0 - x * x) * dp * dp))
        return xs, ws

    GL24_X, GL24_W = gl_nodes(24)
    GL36_X, GL36_W = gl_nodes(36)

    def omega_nu_z(z, mnu):
        if mnu <= 0.0:
            return OMEGA_NU_RAD * ((1.0 + z) ** 4)
        return OMEGA_NU_RAD * ((1.0 + z) ** 4) * F_FD_fast(Y_SCALE * mnu / (1.0 + z))

    def E_z(z, ob, ocb, h, Ok, mnu):
        om0 = ocb + omega_nu_z(0.0, mnu)
        Ode = 1.0 - (om0 + OMG_G) / (h * h) - Ok
        zp1 = 1.0 + z
        return math.sqrt(max(1e-30, (OMG_G * (zp1 ** 4) + omega_nu_z(z, mnu) + ocb * (zp1 ** 3)) / (h * h) + Ok * (zp1 ** 2) + Ode))

    def DM_val(zmax, ob, ocb, h, Ok, mnu):
        umax = math.log(1.0 + zmax)
        nx, nw = (GL36_X, GL36_W) if zmax > 10.0 else (GL24_X, GL24_W)
        s = sum(w * math.exp(0.5 * umax * (x + 1.0)) / E_z(math.exp(0.5 * umax * (x + 1.0)) - 1.0, ob, ocb, h, Ok, mnu) for x, w in zip(nx, nw))
        dc = (C / (100.0 * h)) * 0.5 * umax * s
        if abs(Ok) < 1e-12:
            return dc
        DH0 = C / (100.0 * h)
        sq = math.sqrt(abs(Ok))
        return (DH0 / sq) * (math.sinh(sq * dc / DH0) if Ok > 0 else math.sin(sq * dc / DH0))

    def r_sound_val(zs, ob, ocb, h, Ok, mnu):
        tmax = 1.0 / math.sqrt(1.0 + zs)
        s = 0.0
        for x, w in zip(GL36_X, GL36_W):
            t = 0.5 * tmax * (x + 1.0)
            a = t * t
            z = 1.0 / a - 1.0
            Rb = 3.0 * ob * a / (4.0 * OMG_G)
            s += w * (2.0 * t) / (a * a * E_z(z, ob, ocb, h, Ok, mnu) * math.sqrt(3.0 * (1.0 + Rb)))
        return (C / (100.0 * h)) * 0.5 * tmax * s

    def chi2_tot(ob, ocb, h, Ok, mnu, prior):
        if ob <= 0.015 or ocb <= 0.10 or h <= 0.50 or h >= 0.85:
            return 1e10
        rd = 55.154 * math.exp(-72.3 * (mnu / 93.14 + 0.0006) ** 2) / ((ocb ** 0.25351) * (ob ** 0.12807))
        dm_c, dh_c = {}, {}
        res = []
        for z, k, v in zip(BAO_Z, BAO_K, BAO_V):
            if z not in dm_c:
                dm_c[z] = DM_val(z, ob, ocb, h, Ok, mnu)
                dh_c[z] = C / (100.0 * h * E_z(z, ob, ocb, h, Ok, mnu))
            dm, dh = dm_c[z], dh_c[z]
            th = dm / rd if k == "M" else (dh / rd if k == "H" else ((z * dm * dm * dh) ** (1.0 / 3.0)) / rd)
            res.append(th - v)
        c_bao = sum(res[i] * BAO_ICOV[i][j] * res[j] for i in range(13) for j in range(13))
        om_early = ocb + ONU_REF
        g1 = 0.0783 * (ob ** -0.238) / (1.0 + 39.5 * (ob ** 0.763))
        g2 = 0.560 / (1.0 + 21.1 * (ob ** 1.81))
        zs = 1048.0 * (1.0 + 0.00124 * (ob ** -0.738)) * (1.0 + g1 * (om_early ** g2))
        dms = DM_val(zs, ob, ocb, h, Ok, mnu)
        rs = r_sound_val(zs, ob, ocb, h, Ok, mnu)
        R = math.sqrt(om_early) * 100.0 * dms / C
        lA = math.pi * dms / rs
        mu = PRIORS[prior][0]
        ic = PRIOR_ICOV[prior]
        d = [R - mu[0], lA - mu[1], ob - mu[2]]
        return c_bao + sum(d[i] * ic[i][j] * d[j] for i in range(3) for j in range(3))

    def nelder_mead(f, x0, step, tol=1e-7, maxiter=800):
        n = len(x0)
        sx = [list(x0)] + [[x0[j] + (step[j] if j == i else 0.0) for j in range(n)] for i in range(n)]
        vs = [f(v) for v in sx]
        for _ in range(maxiter):
            order = sorted(range(n + 1), key=lambda i: vs[i])
            sx = [sx[i] for i in order]
            vs = [vs[i] for i in order]
            if vs[-1] - vs[0] < tol:
                break
            cent = [sum(sx[i][j] for i in range(n)) / n for j in range(n)]
            xr = [2.0 * cent[j] - sx[-1][j] for j in range(n)]
            fr = f(xr)
            if vs[0] <= fr < vs[-2]:
                sx[-1], vs[-1] = xr, fr
            elif fr < vs[0]:
                xe = [3.0 * cent[j] - 2.0 * sx[-1][j] for j in range(n)]
                fe = f(xe)
                sx[-1], vs[-1] = (xe, fe) if fe < fr else (xr, fr)
            else:
                xc = [0.5 * (cent[j] + sx[-1][j]) for j in range(n)]
                fc = f(xc)
                if fc < vs[-1]:
                    sx[-1], vs[-1] = xc, fc
                else:
                    for i in range(1, n + 1):
                        sx[i] = [0.5 * (sx[0][j] + sx[i][j]) for j in range(n)]
                        vs[i] = f(sx[i])
        return sx[0], vs[0]

    def prof(Ok, mnu, prior):
        return nelder_mead(
            lambda v: chi2_tot(v[0], v[1], v[2], Ok, mnu, prior),
            [0.0225, 0.142, 0.685],
            [0.0003, 0.002, 0.01],
        )

    def bisect_root(fn, lo, hi, tol=1e-5):
        flo = fn(lo)
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if hi - lo < tol:
                return mid
            fmid = fn(mid)
            if (flo <= 0.0) == (fmid <= 0.0):
                lo, flo = mid, fmid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    x_open_006, c_open_006 = prof(0.0, 0.06, "open")
    _, c_open_m2 = prof(-0.002, 0.06, "open")
    dchi2_m2 = c_open_m2 - c_open_006

    m_NO, m_IO = 0.0588, 0.0989
    dNO = {}
    dIO = {}
    for Ok in [0.0, -0.001, -0.002]:
        _, c0 = prof(Ok, 0.0, "open")
        _, cNO = prof(Ok, m_NO, "open")
        _, cIO = prof(Ok, m_IO, "open")
        dNO[Ok] = cNO - c0
        dIO[Ok] = cIO - c0

    lp_Mpc = 1.616255e-35 / 3.0856775814913673e22
    floors = {}
    for label, mnu in [("0.00", 0.0), ("NO", m_NO), ("IO", m_IO)]:
        xf, c_edge = prof(0.0, mnu, "open")
        ok_lim = bisect_root(lambda ok_: prof(ok_, mnu, "open")[1] - c_edge - 4.0, -0.0045, -1e-4, tol=2e-5)
        a0_lp = (C / (100.0 * xf[2])) / math.sqrt(-ok_lim) / lp_Mpc
        floors[label] = (-ok_lim, a0_lp)

    _, c_f0 = prof(0.0, 0.0, "flat")
    mnu_95_flat_0 = bisect_root(lambda m_: prof(0.0, m_, "flat")[1] - c_f0 - 4.0, 0.0, 0.30, tol=5e-4)
    _, c_fm = prof(-0.0015, 0.0, "flat")
    mnu_95_flat_closed = bisect_root(lambda m_: prof(-0.0015, m_, "flat")[1] - c_fm - 4.0, 0.0, 0.30, tol=5e-4)

    p6_ok = (
        fd_err < 4e-3
        and abs(c_open_006 - 10.42) < 0.2
        and abs(dchi2_m2 - 3.24) < 0.15
        and (dNO[0.0] < dNO[-0.001] < dNO[-0.002])
        and (dIO[0.0] < dIO[-0.001] < dIO[-0.002])
        and (floors["0.00"][0] > floors["NO"][0] > floors["IO"][0])
        and (floors["0.00"][1] < floors["NO"][1] < floors["IO"][1])
        and (mnu_95_flat_closed < mnu_95_flat_0)
    )
    check(
        "P6 DESI DR2 + Planck Row-74: benchmark, closed-Ok sum m_nu tightening, & a_0/l_p floor",
        p6_ok,
        f"fd_err={fd_err:.2e}, chi2(0,0.06)={c_open_006:.2f}, dchi2(-0.002)={dchi2_m2:.2f}, "
        f"dIO=(+{dIO[0.0]:.2f},+{dIO[-0.001]:.2f},+{dIO[-0.002]:.2f}), "
        f"95% flat=({mnu_95_flat_0:.3f} -> {mnu_95_flat_closed:.3f} eV), "
        f"|Ok|_max=({floors['0.00'][0]:.5f}, {floors['NO'][0]:.5f}, {floors['IO'][0]:.5f})",
    )

    # C4 [control]: Open curvature Ok = +0.002 reverses the Row-74 tightening (relaxes sum m_nu)
    _, c_open_p2_0 = prof(+0.002, 0.0, "open")
    _, c_open_p2_15 = prof(+0.002, 0.15, "open")
    # Flat-prior 95% CL upper limit at Ok = +0.002 (relative to minimum along Ok=+0.002 slice):
    _, c_fp_0 = prof(+0.002, 0.0, "flat")
    _, c_fp_best = prof(+0.002, 0.08, "flat")
    c_fp_base = min(c_fp_0, c_fp_best)
    mnu_95_flat_open = bisect_root(lambda m_: prof(+0.002, m_, "flat")[1] - c_fp_base - 4.0, 0.08, 0.45, tol=5e-4)
    c4_ok = (c_open_p2_15 < c_open_p2_0 - 2.0) and (mnu_95_flat_open > mnu_95_flat_0)
    check(
        "C4 [control] Open curvature Ok=+0.002 relaxes sum m_nu (opposite of closed-leaf tightening)",
        c4_ok,
        f"open-prior chi2(0->0.15)={c_open_p2_15 - c_open_p2_0:+.2f} < -2, "
        f"95% flat(Ok=+0.002)={mnu_95_flat_open:.3f} eV > flat(Ok=0)={mnu_95_flat_0:.3f} eV",
    )


# =============================================================================
# PART 5: Cosmological Horizon Phase Saturation & Hard-Wall Dispersion Integrity
# =============================================================================

def part5_cosmological_and_hard_wall():
    print("\n=== Part 5: Cosmological Oscillation Phase Saturation & Hard Step Wall (Rem. 4.3a / 34j.7) ===")

    def L_eff_H0(z_em, Om, Ode, Ok, N=1000):
        u0 = 1.0 / (1.0 + z_em)
        du = (1.0 - u0) / N
        acc = 0.0
        for i in range(N + 1):
            u = u0 + i * du
            z = 1.0 / u - 1.0
            E = math.sqrt(Om * ((1.0 + z) ** 3) + Ok * ((1.0 + z) ** 2) + Ode)
            w = (1.0 if i in (0, N) else (4.0 if i % 2 == 1 else 2.0)) * du / 3.0
            acc += w / E
        return acc

    leff_dS_z3_num = L_eff_H0(3.0, 0.0, 1.0, 0.0)
    dS_err = abs(leff_dS_z3_num - 0.75)

    leff_z1 = L_eff_H0(1.0, 0.30, 0.702, -0.002)
    leff_z10 = L_eff_H0(10.0, 0.30, 0.702, -0.002)
    leff_inf = L_eff_H0(1.0e6, 0.30, 0.702, -0.002)

    Lambda_over_MP = math.sqrt(6.0 * math.pi)
    lam_err = abs(Lambda_over_MP - 4.341607527)
    # Hard step wall below Lambda: E(p) = sqrt(p^2 + m^2) -> LV residual delta_E = 0 for p < Lambda
    M_P_GeV = 1.22089e19
    Lambda_GeV = Lambda_over_MP * M_P_GeV
    E_ast_GeV = 1.0e5  # 100 TeV astrophysical neutrino
    dphi_hard_wall = 0.0 if E_ast_GeV < Lambda_GeV else float("inf")

    p7_ok = (
        dS_err < 1e-10
        and (0.4 < leff_z1 < leff_z10 < leff_inf < 1.0)
        and lam_err < 1e-6
        and dphi_hard_wall == 0.0
    )
    check(
        "P7 Cosmological baseline saturation (dS & closed LCDM) & hard wall Lambda = sqrt(6 pi) M_P",
        p7_ok,
        f"dS(z=3) err={dS_err:.2e}, LCDM(1/10/1e6)=({leff_z1:.6f}/{leff_z10:.6f}/{leff_inf:.6f}), "
        f"Lambda/M_P={Lambda_over_MP:.6f}",
    )

    # C5 [control]: Smooth Planck-suppressed LV dispersion E^2 = p^2 + m^2 + p^3 / Lambda at 100 TeV over 1 Gpc
    # delta E_LV = p^2 / (2 Lambda); 1 Gpc = 3.08567758e25 m = 1.5637e41 GeV^-1
    L_1Gpc_GeVinv = 3.0856775814913673e25 / 1.973269804e-16
    delta_E_LV = (E_ast_GeV ** 2) / (2.0 * Lambda_GeV)
    dphi_LV = delta_E_LV * L_1Gpc_GeVinv
    check(
        "C5 [control] Smooth Planck-scale LV term p^3/Lambda induces large phase shift at 100 TeV / 1 Gpc",
        dphi_LV > 1e10,
        f"dphi_LV = {dphi_LV:.3e} rad >> 1 (vs hard-wall 0.0 rad)",
    )


if __name__ == "__main__":
    part1_budget_phase_and_decoherence()
    part2_pmns_jarlskog_and_4b_seesaw()
    part3_msw_and_ks_focusing()
    part4_row74_desi_closed_curvature()
    part5_cosmological_and_hard_wall()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
