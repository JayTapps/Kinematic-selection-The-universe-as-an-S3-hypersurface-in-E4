#!/usr/bin/env python3
r"""
test_3030_ext17_smatrix_qed_wall — Interacting QED S-matrix on KS walled leaf,
hard-step-wall gauge audit, g-2, running of alpha_EM, and Born-Infeld cap.

Serves:
  - §109.2–§109.4, §74.2, §53, §97, §40a.4, Prop. 40.1, Prop. 40.3,
    Theorem 34j.3 (STATUS_LEDGER rows 162–163);
  - Gemini notes Extension 17 (§4.15) cross-checks: QED on walled leaf,
    scattering amplitudes, Ward audit, Collins-Karsch loop anisotropy,
    electron/muon g-2, 2-loop SM running of alpha_EM, and Born-Infeld cap.

Conventions:
  - Natural units hbar = c = 1; masses/energies in GeV (CODATA/PDG alpha_0 =
    1/137.035999084, M_Pl = G^{-1/2} = 1.2209e19 GeV, KS wall Lambda =
    sqrt(6 pi) M_Pl).
  - Part A uses Minkowski Dirac-Pauli signature (+, -, -, -); Parts B–D use
    Euclidean signature (+, +, +, +) for Wick-rotated loops and §74.2
    Kogut-Susskind spatial-lattice + continuous-advance regularization.
  - Exact rational checks use fractions.Fraction; floating-point tolerances
    are stated per claim below.

Pre-registered claims:
  P1 [numeric, tol 1e-14] 4x4 Minkowski Dirac Clifford algebra
     {gamma^mu, gamma^nu} = 2 eta^{mu nu} I_4, Dirac equations (p_slash - m) u
     = 0, (p_slash + m) v = 0, and spinor completeness sum u u_bar = p_slash+m,
     sum v v_bar = p_slash - m.
  P2 [numeric, tol 1e-13] Tree-level e- e+ -> mu- mu+ from explicit 16-spinor
     contractions at theta in {0.4, 1.1, 2.3}: Mandelstam sum s+t+u =
     2(m_e^2 + m_mu^2) and spin-averaged |M|^2 match the analytic massive
     formula within 1e-13.
  P3 [numeric, tol 1e-13 / 1e-4] Tree-level Compton scattering (gamma e- ->
     gamma e-) from explicit s + u 4x4 Dirac amplitudes across 9 (omega, theta)
     points: on-shell Ward identities k_mu M^{mu nu} = 0 and k'_nu M^{mu nu}
     = 0 hold to < 1e-13, transverse polarization sum matches Klein-Nishina to
     < 1e-13, and low-energy (omega/m = 1e-5) cross section matches Thomson
     sigma_T within 1e-4.
  P4 [numeric, tol 1e-13] 1-loop Optical Theorem cut and exact Crossing
     Symmetry:
     (a) Angular Simpson integral of explicit 16-spinor e-e+ -> mu-mu+ |M|^2
         matches the 1-loop Im Pi_mu(s) optical cut within 1e-13;
     (b) Explicit 16-amplitude 4x4 Dirac spinor/polarization sum for pair
         annihilation e- e+ -> gamma gamma (t + u channels) at physical CM
         kinematics obeys on-shell Ward identities and matches
         -M_Compton(t, u, m) (analytic continuation of Klein-Nishina) to < 1e-13.
  P5 [numeric, tol 1e-14 / 2e-6] §74.2 Kogut-Susskind spatial-lattice +
     continuous-advance wall (Wilson r = 1): lattice Ward-Takahashi identity
     sum_mu qhat_mu Pi_{mu nu}(q) = 0 holds for all 4 nu (< 1e-14 at N = 10);
     |Pi_44(0)| < 1e-15 and |Pi_11(0)| decays by > 1000x from N = 8 to N = 24
     (< 2e-6).
  P6 [exact + numeric, tol 1e-6] Collins-Karsch cylinder-vs-ball surface
     theorem: exact Fraction tracelessness tr_elec == 0, tr_phot == 0; exact
     surface shifts dcyl_elec*pi^2 == 1/96, dcyl_phot*pi^2 == -1/20; exact
     velocity shifts (c_e^2-1)/(e^2/pi^2) == 1/12, (c_gam^2-1)/(e^2/pi^2) ==
     1/20, (c_e - c_gam)/c = +alpha/(15 pi); direct numerical cylinder-minus-
     ball integral matches -1/(24 pi^2) across R_xi gauges xi in {0, 1, 3} and
     p_4 in {0.0, 1.2} within 1e-6.
  P7 [numeric] Karsch (1982) photon anisotropy on §74.2 Kogut-Susskind lattice
     (N = 24, m = 0.30): (Pi_E - Pi_B)/e^2 < -0.005 for Wilson r = 1 (c_g > 1)
     and > +0.005 per doubler for naive r = 0 (opposite sign).
  P8 [exact + numeric, tol 1e-4 / 2%] UV-finite anomalous magnetic moment
     F_2(0): exact Fraction wall slopes c_so4 = -1/3 and c_cyl = -1/4 match
     numerical Feynman-parameter integration at Lambda/m = 500 within 1e-4;
     3D shifted-ball integral for a boosted lepton (Fermilab magic gamma =
     29.30) matches -(5/2) Delta a^2 / Lambda^4 within 2%.
  P9 [numeric, tol 1e-8 / 5e-12] Precision g - 2 benchmarks and KS wall shifts:
     2-loop Petermann-Sommerfield C_2 matches -0.328478965579 within 1e-8,
     4-loop QED a_e matches Fan et al. (2023) 1.15965218059e-3 within 5e-12,
     and KS wall shifts at Lambda = sqrt(6 pi) M_Pl satisfy |Delta a_e^wall|
     < 1e-49 and |Delta a_mu^wall| < 1e-44.
  P10 [numeric, tol 1e-4 / 0.05 MHz / 1e-5] 1-loop renormalized QED vacuum
      polarization Pi_ren(Q^2): low-Q^2 Uehling limit matches Q^2/(15 pi m^2)
      within 1e-4, Hydrogen 2S Uehling Lamb shift matches -27.13 MHz within
      0.05 MHz, and high-Q^2 limit matches (1/(3 pi))(ln(Q^2/m^2) - 5/3) within
      1e-5.
  P11 [numeric, tol 1e-4 cyl / 5e-3 lat] 1-loop QED beta-function slope
      1/(12 pi^2) verified on both KS continuum cylinder (< 1e-4) and §74.2
      Wilson (r = 1) lattice (< 5e-3).
  P12 [numeric, tol 0.02] Running alpha_EM(0) -> M_Z and 2-loop SM RGE run to
      KS wall Lambda: on-shell alpha_OS(M_Z)^{-1} matches PDG 128.951 within
      0.02; 2-loop SM RK4 run from M_t to Lambda = sqrt(6 pi) M_Pl gives
      100 < alpha_EM^{-1}(Lambda) < 108, 53 < alpha_3^{-1}(Lambda) < 56, and
      Landau poles satisfy log10(mu_Landau(U(1)_Y)) > 40 > log10(Lambda).
  P13 [exact + numeric, tol 1e-12 / 1e-4] Born-Infeld vs 1-loop QED
      Euler-Heisenberg quartic structure and EM self-duality:
      (a) Direct 4x4 determinant det(eta + F/b) equals -(1 - 2S/b^2 - P^2/b^4)
          to < 1e-13; exact binomial Fraction series and numerical L_BI match
          c_S2 = 1/8, c_P2 = 1/2, ratio c_P2/c_S2 == 4 (quartic error < 1e-12);
      (b) Exact Bernoulli Fraction derivation and direct numerical Schwinger
          proper-time quadrature of 1-loop QED Euler-Heisenberg yield
          c_EH_1 = 2/45, c_EH_2 = 14/45, ratio 7 (numerical err < 1e-4);
      (c) Born-Infeld satisfies exact Gaillard-Zumino EM self-duality
          P(L_S^2 - L_P^2 - 1) - 2 S L_S L_P = 0 to < 1e-12.
  P14 [numeric] KS tension cap sigma_0 = 9/4 M_Pl^4 and closed-leaf IR photon
      gap: sqrt(b_BI^KS)/(100 GeV) > 1e17, A_BI/A_EH < 1e-84, and
      Delta_gamma = 2/a_0 < 2e-34 eV (> 1e15 below PDG 1e-18 eV bound).

Controls (must violate the claimed identity/bound):
  C1 [control] Dropping the u-channel in Compton scattering (s-channel alone)
     violates on-shell Ward identity (max|k_mu M_s^{mu nu}| > 1e-2 vs < 1e-13).
  C2 [control] Naive hard spatial cutoff |k| <= Lambda with uncut k_4 in R
     (computed by numerical k_4 + k quadrature directly from Euclidean trace
     _tr4_euclid): |Pi_44(0)| < 1e-14 yet Pi_11(0) matches -Lambda^2 /
     (3 pi^2 sqrt(1 + m^2/Lambda^2)) within 1e-6, breaking gauge invariance
     with photon mass m_gamma ~ 2.95e18 GeV.
  C3 [control] Dropping the lattice seagull/diamagnetic tadpole in _pi_lat
     breaks the §74.2 lattice Ward-Takahashi identity (max|sum qhat Pi| > 0.1
     vs < 1e-14 with tadpole).
  C4 [control] Low cutoff scale Lambda_low = 50 GeV violates the Fermilab muon
     g-2 uncertainty (|Delta a_mu^wall(50 GeV)| > 2.2e-10), and isotropic SO(4)
     ball slope -1/3 deviates from KS cylinder slope -1/4 by 1/12 > 0.08.
  C5 [control] Naive lattice fermions (Wilson r = 0, 8 spatial doublers)
     violate the single-flavour 1-loop QED beta-function slope 1/(12 pi^2) by
     a factor of ~8 (|b0_lat(r=0)/b0_exact - 8| < 0.05).
  C6 [control] 1-loop QED Euler-Heisenberg (ratio 7 vs Born-Infeld 4) violates
     Gaillard-Zumino EM self-duality P(L_S^2 - L_P^2 - 1) - 2 S L_S L_P = 0
     with nonzero residual > 1e-6 (vs < 1e-13 for Born-Infeld).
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
ALPHA_0 = 1.0 / 137.035999084          # CODATA / PDG fine-structure constant at q^2 = 0
E_CHARGE = math.sqrt(4.0 * PI * ALPHA_0)
M_E = 0.510998950e-3                   # GeV
M_MU = 0.1056583755                    # GeV
M_TAU = 1.77686                        # GeV
M_Z = 91.1876                          # GeV
M_T = 172.57                           # GeV (PDG 2024, matching test_636)
M_H = 125.20                           # GeV
ALPHA_S_MZ = 0.1180
M_PL = 1.2209e19                       # GeV, G^(-1/2)
LAMBDA_WALL = math.sqrt(6.0 * PI) * M_PL  # KS hard step wall: G Lambda^2 = 6 pi (§34j, §62, §97)


# =============================================================================
# PART A: INTERACTING S-MATRIX FROM KS's WALLED LEAF (LSZ, 4x4 DIRAC SPINORS,
#         e+e- -> mu+mu-, COMPTON / KLEIN-NISHINA, WARD, CROSSING, OPTICAL)
# =============================================================================

def _mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def _mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(4)) for i in range(4)]


def _mat_add(A, B, cA=1.0, cB=1.0):
    return [[cA * A[i][j] + cB * B[i][j] for j in range(4)] for i in range(4)]


def _det4(M):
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


def _block4(A, B, C, D):
    M = [[0j] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            M[i][j] = A[i][j]
            M[i][j + 2] = B[i][j]
            M[i + 2][j] = C[i][j]
            M[i + 2][j + 2] = D[i][j]
    return M


_I2 = [[1, 0], [0, 1]]
_Z2 = [[0, 0], [0, 0]]
_SIG = [
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
]
_NEG_I2 = [[-1, 0], [0, -1]]
_NEG_SIG = [[[-s[i][j] for j in range(2)] for i in range(2)] for s in _SIG]

GAM_M = [
    _block4(_I2, _Z2, _Z2, _NEG_I2),                 # gamma^0
    _block4(_Z2, _SIG[0], _NEG_SIG[0], _Z2),         # gamma^1
    _block4(_Z2, _SIG[1], _NEG_SIG[1], _Z2),         # gamma^2
    _block4(_Z2, _SIG[2], _NEG_SIG[2], _Z2),         # gamma^3
]
ETA = [1.0, -1.0, -1.0, -1.0]
GAM_M_LOW = [[[ETA[mu] * GAM_M[mu][i][j] for j in range(4)] for i in range(4)] for mu in range(4)]
I4 = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]


def mink_dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def slash(p):
    M = [[0j] * 4 for _ in range(4)]
    for mu in range(4):
        c = p[mu]
        G = GAM_M_LOW[mu]
        for i in range(4):
            for j in range(4):
                M[i][j] += c * G[i][j]
    return M


def u_spinor(p, s):
    """Exact Dirac-Pauli u_s(p) spinor, normalized u_bar u = 2m."""
    E, px, py, pz = p
    m = math.sqrt(max(0.0, E * E - px * px - py * py - pz * pz))
    chi = [1.0, 0.0] if s == 0 else [0.0, 1.0]
    sp = [
        pz * chi[0] + (px - 1j * py) * chi[1],
        (px + 1j * py) * chi[0] - pz * chi[1],
    ]
    fac = math.sqrt(E + m)
    inv = 1.0 / (E + m)
    return [fac * chi[0], fac * chi[1], fac * sp[0] * inv, fac * sp[1] * inv]


def v_spinor(p, s):
    """Exact Dirac-Pauli v_s(p) spinor, normalized v_bar v = -2m."""
    E, px, py, pz = p
    m = math.sqrt(max(0.0, E * E - px * px - py * py - pz * pz))
    eta = [0.0, 1.0] if s == 0 else [-1.0, 0.0]
    sp = [
        pz * eta[0] + (px - 1j * py) * eta[1],
        (px + 1j * py) * eta[0] - pz * eta[1],
    ]
    fac = math.sqrt(E + m)
    inv = 1.0 / (E + m)
    return [fac * sp[0] * inv, fac * sp[1] * inv, fac * eta[0], fac * eta[1]]


def bar(psi):
    """Dirac conjugate psi^dagger gamma^0."""
    return [psi[0].conjugate(), psi[1].conjugate(), -psi[2].conjugate(), -psi[3].conjugate()]


def bilinear(psi1_bar, M, psi2):
    v = _mat_vec(M, psi2)
    return sum(psi1_bar[i] * v[i] for i in range(4))


def _mumu_spin_avg_explicit(E_cm, me, mmu, cos_th):
    """Explicit 16-spinor contraction for tree-level e- e+ -> mu- mu+ in units of e^4."""
    pe = math.sqrt(E_cm ** 2 - me ** 2)
    pmu = math.sqrt(E_cm ** 2 - mmu ** 2)
    sin_th = math.sqrt(max(0.0, 1.0 - cos_th * cos_th))
    p1 = (E_cm, 0.0, 0.0, +pe)
    p2 = (E_cm, 0.0, 0.0, -pe)
    p3 = (E_cm, pmu * sin_th, 0.0, +pmu * cos_th)
    p4 = (E_cm, -pmu * sin_th, 0.0, -pmu * cos_th)
    s_inv = mink_dot([p1[i] + p2[i] for i in range(4)], [p1[i] + p2[i] for i in range(4)])
    t_inv = mink_dot([p1[i] - p3[i] for i in range(4)], [p1[i] - p3[i] for i in range(4)])
    u_inv = mink_dot([p1[i] - p4[i] for i in range(4)], [p1[i] - p4[i] for i in range(4)])
    sq_sum = 0.0
    for s1 in (0, 1):
        u1 = u_spinor(p1, s1)
        for s2 in (0, 1):
            vb2 = bar(v_spinor(p2, s2))
            J_in = [bilinear(vb2, GAM_M[mu], u1) for mu in range(4)]
            for s3 in (0, 1):
                ub3 = bar(u_spinor(p3, s3))
                for s4 in (0, 1):
                    v4 = v_spinor(p4, s4)
                    J_out = [bilinear(ub3, GAM_M_LOW[mu], v4) for mu in range(4)]
                    M_amp = sum(J_in[mu] * J_out[mu] for mu in range(4)) / s_inv
                    sq_sum += abs(M_amp) ** 2
    return 0.25 * sq_sum, s_inv, t_inv, u_inv


def verify_part_a():
    print("=== A. Interacting S-Matrix (4x4 Dirac Algebra, Compton/KN, e+e-->mu+mu-, Ward, Crossing, Optical) ===")

    # P1: Clifford algebra, Dirac equations, and spinor completeness
    cliff_err = 0.0
    for mu in range(4):
        for nu in range(4):
            ac = _mat_add(_mat_mul(GAM_M[mu], GAM_M[nu]), _mat_mul(GAM_M[nu], GAM_M[mu]))
            tgt = 2.0 * (ETA[mu] if mu == nu else 0.0)
            for i in range(4):
                for j in range(4):
                    cliff_err = max(cliff_err, abs(ac[i][j] - tgt * I4[i][j]))

    p_test = (math.sqrt(0.3 ** 2 + 0.5 ** 2 + 0.7 ** 2 + 0.9 ** 2), 0.3, -0.5, 0.7)
    m_test = 0.9
    ps = slash(p_test)
    comp_u = [[0j] * 4 for _ in range(4)]
    comp_v = [[0j] * 4 for _ in range(4)]
    dirac_err = 0.0
    for s in (0, 1):
        u = u_spinor(p_test, s)
        ub = bar(u)
        v = v_spinor(p_test, s)
        vb = bar(v)
        res_u = _mat_vec(_mat_add(ps, I4, 1.0, -m_test), u)
        res_v = _mat_vec(_mat_add(ps, I4, 1.0, +m_test), v)
        dirac_err = max(dirac_err, max(abs(x) for x in res_u), max(abs(x) for x in res_v))
        for i in range(4):
            for j in range(4):
                comp_u[i][j] += u[i] * ub[j]
                comp_v[i][j] += v[i] * vb[j]
    err_cu = max(abs(comp_u[i][j] - (ps[i][j] + m_test * I4[i][j])) for i in range(4) for j in range(4))
    err_cv = max(abs(comp_v[i][j] - (ps[i][j] - m_test * I4[i][j])) for i in range(4) for j in range(4))
    p1_err = max(cliff_err, dirac_err, err_cu, err_cv)
    check(
        "P1 4x4 Minkowski Dirac Clifford algebra, Dirac equations, and spinor completeness",
        p1_err < 1e-14,
        f"cliff_err={cliff_err:.2e}, dirac_err={dirac_err:.2e}, comp_err={max(err_cu, err_cv):.2e}",
    )

    # P2: Tree-level e- e+ -> mu- mu+ from 16 explicit spinor contractions
    me, mmu = 0.35, 0.80
    E_cm = 2.5
    max_err_mumu = 0.0
    max_stu_err = 0.0
    for theta in (0.4, 1.1, 2.3):
        avg_num, s_inv, t_inv, u_inv = _mumu_spin_avg_explicit(E_cm, me, mmu, math.cos(theta))
        max_stu_err = max(max_stu_err, abs(s_inv + t_inv + u_inv - 2.0 * (me ** 2 + mmu ** 2)))
        avg_exact = (2.0 / (s_inv ** 2)) * (
            (t_inv - me ** 2 - mmu ** 2) ** 2 + (u_inv - me ** 2 - mmu ** 2) ** 2 + 2.0 * s_inv * (me ** 2 + mmu ** 2)
        )
        max_err_mumu = max(max_err_mumu, abs(avg_num - avg_exact) / avg_exact)
    check(
        "P2 Tree-level e-e+ -> mu-mu+ explicit 16-spinor sum vs analytic massive formula",
        max_stu_err < 1e-12 and max_err_mumu < 1e-13,
        f"max|s+t+u-2(me^2+mmu^2)|={max_stu_err:.2e}, max rel_err={max_err_mumu:.2e}",
    )

    # P3 & C1: Compton scattering (gamma e- -> gamma e-) explicit s + u channels
    m_c = 1.0
    max_ward_err = 0.0
    max_kn_err = 0.0
    max_shell_err = 0.0
    min_s_only_ward = 1e9
    for omega in (0.25, 1.3, 4.0):
        for theta in (0.5, 1.4, 2.5):
            p = (m_c, 0.0, 0.0, 0.0)
            k = (omega, 0.0, 0.0, omega)
            omega_p = omega / (1.0 + (omega / m_c) * (1.0 - math.cos(theta)))
            kp = (omega_p, omega_p * math.sin(theta), 0.0, omega_p * math.cos(theta))
            pp = tuple(p[i] + k[i] - kp[i] for i in range(4))
            max_shell_err = max(max_shell_err, abs(mink_dot(pp, pp) - m_c ** 2))
            p_plus_k = tuple(p[i] + k[i] for i in range(4))
            p_minus_kp = tuple(p[i] - kp[i] for i in range(4))
            denom_s = 2.0 * mink_dot(p, k)
            denom_u = -2.0 * mink_dot(p, kp)
            prop_s = _mat_add(slash(p_plus_k), I4, 1.0 / denom_s, m_c / denom_s)
            prop_u = _mat_add(slash(p_minus_kp), I4, 1.0 / denom_u, m_c / denom_u)

            eps_k = [(0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0)]
            eps_kp = [(0.0, math.cos(theta), 0.0, -math.sin(theta)), (0.0, 0.0, 1.0, 0.0)]

            kn_sum = 0.0
            for si in (0, 1):
                ui = u_spinor(p, si)
                for sf in (0, 1):
                    ubf = bar(u_spinor(pp, sf))
                    M_ten = [[0j] * 4 for _ in range(4)]
                    M_s_only = [[0j] * 4 for _ in range(4)]
                    for mu in range(4):
                        for nu in range(4):
                            term_s = bilinear(ubf, _mat_mul(_mat_mul(GAM_M[nu], prop_s), GAM_M[mu]), ui)
                            term_u = bilinear(ubf, _mat_mul(_mat_mul(GAM_M[mu], prop_u), GAM_M[nu]), ui)
                            M_s_only[mu][nu] = term_s
                            M_ten[mu][nu] = term_s + term_u
                    s_only_ward = 0.0
                    for nu in range(4):
                        w1 = sum(ETA[mu] * k[mu] * M_ten[mu][nu] for mu in range(4))
                        w2 = sum(ETA[mu] * kp[mu] * M_ten[nu][mu] for mu in range(4))
                        w_s = sum(ETA[mu] * k[mu] * M_s_only[mu][nu] for mu in range(4))
                        max_ward_err = max(max_ward_err, abs(w1), abs(w2))
                        s_only_ward = max(s_only_ward, abs(w_s))
                    min_s_only_ward = min(min_s_only_ward, s_only_ward)

                    for e1 in eps_k:
                        for e2 in eps_kp:
                            amp = 0j
                            for mu in range(4):
                                for nu in range(4):
                                    amp += (ETA[mu] * e1[mu]) * (ETA[nu] * e2[nu]) * M_ten[mu][nu]
                            kn_sum += abs(amp) ** 2
            kn_num = 0.25 * kn_sum
            pk = mink_dot(p, k)
            pkp = mink_dot(p, kp)
            kn_exact = 2.0 * (
                pkp / pk + pk / pkp
                + 2.0 * m_c ** 2 * (1.0 / pk - 1.0 / pkp)
                + m_c ** 4 * (1.0 / pk - 1.0 / pkp) ** 2
            )
            max_kn_err = max(max_kn_err, abs(kn_num - kn_exact) / kn_exact)

    # Thomson low-energy limit sigma(omega -> 0) / sigma_T == 1
    w_low = 1e-5
    N_th = 200
    h = 2.0 / N_th
    sig_ratio = 0.0
    for j in range(N_th + 1):
        c = -1.0 + j * h
        r = 1.0 / (1.0 + w_low * (1.0 - c))
        integrand = r * r * (r + 1.0 / r - (1.0 - c * c))
        wt = 1.0 if j in (0, N_th) else (4.0 if j % 2 == 1 else 2.0)
        sig_ratio += wt * integrand * (h / 3.0)
    thomson_ratio = sig_ratio / (8.0 / 3.0)

    check(
        "P3 Compton scattering s+u Ward identity, Klein-Nishina, and Thomson limit",
        max_shell_err < 1e-12 and max_ward_err < 1e-13 and max_kn_err < 1e-13 and abs(thomson_ratio - 1.0) < 1e-4,
        f"max_ward={max_ward_err:.2e}, max_KN_err={max_kn_err:.2e}, Thomson_ratio={thomson_ratio:.8f}",
    )
    check(
        "C1 [control] Dropping u-channel in Compton scattering breaks on-shell Ward identity",
        min_s_only_ward > 1e-2,
        f"min|k_mu M_s^(mu nu)|={min_s_only_ward:.3e} > 1e-2 (vs {max_ward_err:.2e} for s+u)",
    )

    # P4a: 1-loop Optical Theorem / Im Pi_mu cut integrated directly from explicit 16-spinor sum
    s_opt = (2.0 * E_cm) ** 2
    beta_e = math.sqrt(1.0 - 4.0 * me ** 2 / s_opt)
    beta_mu = math.sqrt(1.0 - 4.0 * mmu ** 2 / s_opt)
    N_opt = 20  # |M|^2 is quadratic in cos(theta), so Simpson is exact
    h_opt = 2.0 / N_opt
    int_m2 = 0.0
    for j in range(N_opt + 1):
        c = -1.0 + j * h_opt
        m2_exp, _, _, _ = _mumu_spin_avg_explicit(E_cm, me, mmu, c)
        wt = 1.0 if j in (0, N_opt) else (4.0 if j % 2 == 1 else 2.0)
        int_m2 += wt * m2_exp * (h_opt / 3.0)
    sig_tree_over_a2 = (PI / (2.0 * s_opt)) * (beta_mu / beta_e) * int_m2
    im_pi_over_a = (1.0 / 3.0) * beta_mu * (1.0 + 2.0 * mmu ** 2 / s_opt)
    sig_opt_over_a2 = (4.0 * PI / s_opt) * (im_pi_over_a / beta_e) * (1.0 + 2.0 * me ** 2 / s_opt)
    opt_err = abs(sig_tree_over_a2 - sig_opt_over_a2) / sig_opt_over_a2

    # P4b: Genuine Crossing Symmetry — explicit 4x4 Dirac spinor calculation of e- e+ -> gamma gamma
    #      compared against analytic continuation -kn_stu(t, u, m) of Compton Klein-Nishina!
    #      Note: in Compton (a = s-m^2 = 2 p.k, b = u-m^2 = -2 p.k'), the m^4 term is +4 m^4 (1/a + 1/b)^2.
    def kn_stu(s, u, m):
        a = s - m * m
        b = u - m * m
        return 2.0 * (-b / a - a / b + 4.0 * m * m * (1.0 / a + 1.0 / b) + 4.0 * m ** 4 * (1.0 / a + 1.0 / b) ** 2)

    m0 = 1.0
    E_ann = 1.8
    p_ann = math.sqrt(E_ann ** 2 - m0 ** 2)
    max_cross_err = 0.0
    max_ann_ward = 0.0
    for th_a in (0.6, 1.3, 2.2):
        p1 = (E_ann, 0.0, 0.0, +p_ann)
        p2 = (E_ann, 0.0, 0.0, -p_ann)
        k1 = (E_ann, E_ann * math.sin(th_a), 0.0, E_ann * math.cos(th_a))
        k2 = (E_ann, -E_ann * math.sin(th_a), 0.0, -E_ann * math.cos(th_a))
        qt = tuple(p1[i] - k1[i] for i in range(4))
        qu = tuple(p1[i] - k2[i] for i in range(4))
        t_ann = mink_dot(qt, qt)
        u_ann = mink_dot(qu, qu)
        prop_t = _mat_add(slash(qt), I4, 1.0 / (t_ann - m0 * m0), m0 / (t_ann - m0 * m0))
        prop_u = _mat_add(slash(qu), I4, 1.0 / (u_ann - m0 * m0), m0 / (u_ann - m0 * m0))
        eps1 = [(0.0, math.cos(th_a), 0.0, -math.sin(th_a)), (0.0, 0.0, 1.0, 0.0)]
        eps2 = [(0.0, -math.cos(th_a), 0.0, math.sin(th_a)), (0.0, 0.0, 1.0, 0.0)]
        ann_sum = 0.0
        for s1 in (0, 1):
            u1 = u_spinor(p1, s1)
            for s2 in (0, 1):
                vb2 = bar(v_spinor(p2, s2))
                M_ann = [[0j] * 4 for _ in range(4)]
                for mu in range(4):
                    for nu in range(4):
                        t_term = bilinear(vb2, _mat_mul(_mat_mul(GAM_M[nu], prop_t), GAM_M[mu]), u1)
                        u_term = bilinear(vb2, _mat_mul(_mat_mul(GAM_M[mu], prop_u), GAM_M[nu]), u1)
                        M_ann[mu][nu] = t_term + u_term
                for nu in range(4):
                    wa1 = sum(ETA[mu] * k1[mu] * M_ann[mu][nu] for mu in range(4))
                    wa2 = sum(ETA[mu] * k2[mu] * M_ann[nu][mu] for mu in range(4))
                    max_ann_ward = max(max_ann_ward, abs(wa1), abs(wa2))
                for e1 in eps1:
                    for e2 in eps2:
                        amp = 0j
                        for mu in range(4):
                            for nu in range(4):
                                amp += (ETA[mu] * e1[mu]) * (ETA[nu] * e2[nu]) * M_ann[mu][nu]
                        ann_sum += abs(amp) ** 2
        ann_explicit = 0.25 * ann_sum
        ann_crossed = -kn_stu(t_ann, u_ann, m0)
        max_cross_err = max(max_cross_err, abs(ann_explicit - ann_crossed) / ann_crossed)

    check(
        "P4 1-loop Optical Theorem (Im Pi_mu cut) and explicit 4x4 Dirac Crossing Symmetry (e-e+ -> gamma gamma)",
        opt_err < 1e-13 and max_ann_ward < 1e-13 and max_cross_err < 1e-13,
        f"opt_err={opt_err:.2e}, ann_ward={max_ann_ward:.2e}, crossing_err={max_cross_err:.2e}",
    )


# =============================================================================
# PART B: HARD-STEP-WALL GAUGE AUDIT — NAIVE SPATIAL WALL vs. §74.2 KOGUT-SUSSKIND
#         LATTICE WALL, EXACT WARD IDENTITY, & COLLINS-KARSCH LOOP ANISOTROPY
# =============================================================================

def _tr4_euclid(a0, a, b0, b, c0, c, d0, d):
    ab = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    ac = a[0] * c[0] + a[1] * c[1] + a[2] * c[2] + a[3] * c[3]
    ad = a[0] * d[0] + a[1] * d[1] + a[2] * d[2] + a[3] * d[3]
    bc = b[0] * c[0] + b[1] * c[1] + b[2] * c[2] + b[3] * c[3]
    bd = b[0] * d[0] + b[1] * d[1] + b[2] * d[2] + b[3] * d[3]
    cd = c[0] * d[0] + c[1] * d[1] + c[2] * d[2] + c[3] * d[3]
    return 4.0 * (
        a0 * b0 * c0 * d0
        - (a0 * b0 * cd + a0 * c0 * bd + a0 * d0 * bc + b0 * c0 * ad + b0 * d0 * ac + c0 * d0 * ab)
        + (ab * cd - ac * bd + ad * bc)
    )


def _pi_lat(q_vec, q4, mu, nu, m=0.5, r=1.0, N=12, include_tadpole=True):
    tot = 0.0
    dk = 2.0 * PI / N
    qx, qy, qz = q_vec
    ks = [-PI + (i + 0.5) * dk for i in range(N)]
    for kx in ks:
        kx1 = kx + qx
        sx2, cx2 = math.sin(kx), math.cos(kx)
        sx1, cx1 = math.sin(kx1), math.cos(kx1)
        smx, cmx = math.sin(kx + 0.5 * qx), math.cos(kx + 0.5 * qx)
        for ky in ks:
            ky1 = ky + qy
            sy2, cy2 = math.sin(ky), math.cos(ky)
            sy1, cy1 = math.sin(ky1), math.cos(ky1)
            smy, cmy = math.sin(ky + 0.5 * qy), math.cos(ky + 0.5 * qy)
            for kz in ks:
                kz1 = kz + qz
                sz2, cz2 = math.sin(kz), math.cos(kz)
                sz1, cz1 = math.sin(kz1), math.cos(kz1)
                smz, cmz = math.sin(kz + 0.5 * qz), math.cos(kz + 0.5 * qz)
                M2 = m + r * ((1.0 - cx2) + (1.0 - cy2) + (1.0 - cz2))
                M1 = m + r * ((1.0 - cx1) + (1.0 - cy1) + (1.0 - cz1))
                E2 = math.sqrt(sx2 * sx2 + sy2 * sy2 + sz2 * sz2 + M2 * M2)
                E1 = math.sqrt(sx1 * sx1 + sy1 * sy1 + sz1 * sz1 + M1 * M1)

                def vert(idx):
                    if idx == 3:
                        return 0.0, (0.0, 0.0, 0.0, 1.0)
                    elif idx == 0:
                        return r * smx, (cmx, 0.0, 0.0, 0.0)
                    elif idx == 1:
                        return r * smy, (0.0, cmy, 0.0, 0.0)
                    return r * smz, (0.0, 0.0, cmz, 0.0)

                b0, b = vert(mu)
                d0, d = vert(nu)
                if abs(q4) < 1e-14 and abs(E1 - E2) < 1e-14:
                    P0 = _tr4_euclid(M1, (-sx1, -sy1, -sz1, 0.0), b0, b, M2, (-sx2, -sy2, -sz2, 0.0), d0, d)
                    P_p1 = _tr4_euclid(M1, (-sx1, -sy1, -sz1, -1.0), b0, b, M2, (-sx2, -sy2, -sz2, -1.0), d0, d)
                    P_m1 = _tr4_euclid(M1, (-sx1, -sy1, -sz1, +1.0), b0, b, M2, (-sx2, -sy2, -sz2, +1.0), d0, d)
                    P2 = 0.5 * (P_p1 + P_m1) - P0
                    val = P0 / (4.0 * E1 ** 3) + P2 / (4.0 * E1)
                else:
                    z1 = 1j * E2
                    z2 = -q4 + 1j * E1
                    Pz1 = _tr4_euclid(M1, (-sx1, -sy1, -sz1, -(z1 + q4)), b0, b, M2, (-sx2, -sy2, -sz2, -z1), d0, d)
                    Pz2 = _tr4_euclid(M1, (-sx1, -sy1, -sz1, -(z2 + q4)), b0, b, M2, (-sx2, -sy2, -sz2, -z2), d0, d)
                    res1 = Pz1 / ((2.0 * z1) * ((z1 + q4) ** 2 + E1 * E1))
                    res2 = Pz2 / ((z2 * z2 + E2 * E2) * (2.0 * (z2 + q4)))
                    val = (1j * (res1 + res2)).real
                if include_tadpole and mu == nu and mu < 3:
                    sm = (sx2, sy2, sz2)[mu]
                    cm = (cx2, cy2, cz2)[mu]
                    val -= 4.0 * (M2 * r * cm - sm * sm) / (2.0 * E2)
                tot += val
    return tot / (N ** 3)


def verify_part_b():
    print("\n=== B. Hard-Step-Wall Gauge Audit: Naive Wall vs. §74.2 Kogut-Susskind Lattice & Collins-Karsch Anisotropy ===")

    # C2 [control]: Naive sharp spatial wall |k| <= Lam, uncut k_4 in R computed directly via
    # numerical k_4 = w tan(theta) quadrature of Euclidean trace _tr4_euclid (no hardcoded 0!)
    Lam_t, m_t = 50.0, 1.0
    N_k = 1000
    dk = Lam_t / N_k
    N_th_k4 = 16
    dth = PI / N_th_k4
    e4 = (0.0, 0.0, 0.0, 1.0)
    e1 = (1.0, 0.0, 0.0, 0.0)
    pi44_naive = 0.0
    pi11_naive = 0.0
    inv_sqrt3 = 1.0 / math.sqrt(3.0)
    for j in range(N_k + 1):
        k = j * dk
        w = math.sqrt(k * k + m_t * m_t)
        # Isotropic point kx = ky = kz = k / sqrt(3) has kx^2 = k^2/3, k_vec^2 = k^2
        kc = k * inv_sqrt3
        int44 = 0.0
        int11 = 0.0
        for it in range(N_th_k4):
            th = -0.5 * PI + (it + 0.5) * dth
            ct = math.cos(th)
            k4 = w * math.tan(th)
            # dk_4 / ((2 pi) * (k_4^2 + w^2)^2) = cos^2(th) dth / (2 pi w^3)
            jac = (ct * ct) * dth / (2.0 * PI * (w ** 3))
            kv = (-kc, -kc, -kc, -k4)
            tr44 = _tr4_euclid(m_t, kv, 0.0, e4, m_t, kv, 0.0, e4)
            tr11 = _tr4_euclid(m_t, kv, 0.0, e1, m_t, kv, 0.0, e1)
            int44 += tr44 * jac
            int11 += tr11 * jac
        wt = 0.5 if j in (0, N_k) else 1.0
        # Pi_{mu nu}(0) = + int d^3k/(2pi)^3 int dk_4/(2pi) Tr[g_mu (-ik+m) g_nu (-ik+m)] / (k^2+m^2)^2
        # with _tr4_euclid sign: tr44 = 4(k4^2 - w^2), tr11 = -4(k4^2 + w^2 - 2k^2/3)
        measure = (k * k / (2.0 * PI ** 2)) * wt * dk
        pi44_naive += measure * int44
        pi11_naive += measure * int11
    pi11_exact = -(Lam_t ** 2) / (3.0 * PI ** 2 * math.sqrt(1.0 + (m_t / Lam_t) ** 2))
    pi11_rel_err = abs(pi11_naive - pi11_exact) / abs(pi11_exact)
    m_gam_naive = math.sqrt(4.0 * ALPHA_0 / (3.0 * PI)) * LAMBDA_WALL
    check(
        "C2 [control] Naive sharp spatial wall |k| <= Lam breaks spatial gauge invariance (m_gamma > 0)",
        abs(pi44_naive) < 1e-13 and pi11_rel_err < 1e-6 and abs(pi11_naive) > 10.0,
        f"Pi_44(0)={pi44_naive:.2e}, Pi_11(0)={pi11_naive:.4f} vs exact {pi11_exact:.4f} (rel {pi11_rel_err:.2e}), m_gamma={m_gam_naive:.2e} GeV",
    )

    # P5 & C3: §74.2 Kogut-Susskind spatial-lattice + continuous-advance wall (Wilson r = 1)
    N_w = 10
    q_lat = (2.0 * PI * 1 / N_w, -2.0 * PI * 1 / N_w, 2.0 * PI * 2 / N_w)
    q4_lat = 0.65
    qhat = [2.0 * math.sin(q_lat[0] / 2), 2.0 * math.sin(q_lat[1] / 2), 2.0 * math.sin(q_lat[2] / 2), q4_lat]
    max_lat_ward = 0.0
    max_lat_ward_notad = 0.0
    for nu in range(4):
        w_sum = sum(qhat[mu] * _pi_lat(q_lat, q4_lat, mu, nu, m=0.5, r=1.0, N=N_w, include_tadpole=True) for mu in range(4))
        w_sum_nt = sum(qhat[mu] * _pi_lat(q_lat, q4_lat, mu, nu, m=0.5, r=1.0, N=N_w, include_tadpole=False) for mu in range(4))
        max_lat_ward = max(max_lat_ward, abs(w_sum))
        max_lat_ward_notad = max(max_lat_ward_notad, abs(w_sum_nt))

    p11_N8 = _pi_lat((0, 0, 0), 0.0, 0, 0, m=0.5, r=1.0, N=8)
    p11_N24 = _pi_lat((0, 0, 0), 0.0, 0, 0, m=0.5, r=1.0, N=24)
    p44_N8 = _pi_lat((0, 0, 0), 0.0, 3, 3, m=0.5, r=1.0, N=8)
    check(
        "P5 §74.2 Kogut-Susskind lattice Ward identity and vanishing photon mass",
        max_lat_ward < 1e-14 and abs(p44_N8) < 1e-15 and abs(p11_N24) < 2e-6 and abs(p11_N24) < abs(p11_N8) / 1000.0,
        f"max|sum qhat Pi|={max_lat_ward:.2e}, Pi_44(0)={p44_N8:.2e}, Pi_11(0): {p11_N8:.2e} (N=8) -> {p11_N24:.2e} (N=24)",
    )
    check(
        "C3 [control] Dropping seagull tadpole in _pi_lat breaks §74.2 lattice Ward identity",
        max_lat_ward_notad > 0.1,
        f"max|sum qhat Pi_notad|={max_lat_ward_notad:.4f} > 0.1 (vs {max_lat_ward:.2e} with tadpole)",
    )

    # P6: Exact rational Collins-Karsch cylinder-vs-ball surface theorem + R_xi gauge invariance
    def wallis_over_pi(m):
        val = Fraction(1, 2)
        for j in range(1, m + 1):
            val *= Fraction(2 * j - 1, 2 * j)
        return val

    def C_harm(m):
        return sum(Fraction((-1) ** (k - 1), k) for k in range(1, 2 * m + 1))

    tr_elec = Fraction(1, 1) * wallis_over_pi(1) - Fraction(4, 3) * wallis_over_pi(2)
    dcyl_elec_pi2 = -Fraction(1, 2) * (
        Fraction(1, 1) * wallis_over_pi(1) * C_harm(1) - Fraction(4, 3) * wallis_over_pi(2) * C_harm(2)
    )
    tr_phot = 2 * wallis_over_pi(1) - Fraction(16, 3) * wallis_over_pi(2) + Fraction(16, 5) * wallis_over_pi(3)
    dcyl_phot_pi2 = -Fraction(1, 2) * (-4) * (
        2 * wallis_over_pi(1) * C_harm(1)
        - Fraction(16, 3) * wallis_over_pi(2) * C_harm(2)
        + Fraction(16, 5) * wallis_over_pi(3) * C_harm(3)
    )
    ce2_pi2 = 8 * dcyl_elec_pi2
    cg2_pi2 = -dcyl_phot_pi2
    diff_c2_pi2 = ce2_pi2 - cg2_pi2
    dc_over_alpha_pi = Fraction(1, 2) * 4 * diff_c2_pi2
    dc_phys_cyl = float(dc_over_alpha_pi) * ALPHA_0 / PI

    def elec_sigma_diff_num(p4_val, xi, m=1.0, Lam=250.0):
        N_psi, N_t = 80, 20
        dpsi = PI / N_psi
        tot = 0.0
        for j in range(1, N_psi):
            psi = j * dpsi
            sp, cp = math.sin(psi), math.cos(psi)
            tmax = -math.log(sp)
            dt = tmax / N_t
            sub = 0.0
            for l in range(N_t + 1):
                r = Lam * math.exp(l * dt)
                k2 = r * r
                k4 = r * cp
                ks2 = k2 * sp * sp
                k1sq = ks2 / 3.0
                q4 = p4_val - k4
                Dq = ks2 + q4 * q4 + m * m
                kq = p4_val * k4 - k2
                num4 = 2.0 * q4 / k2 + (1.0 - xi) * (2.0 * kq * k4 - k2 * q4) / (k2 * k2)
                dnum4 = 2.0 / k2 + (1.0 - xi) * (2.0 * k4 * k4 - k2) / (k2 * k2)
                df4 = dnum4 / Dq - 2.0 * q4 * num4 / (Dq * Dq)
                C1 = -2.0 / k2 + (1.0 - xi) * (2.0 * kq + k2) / (k2 * k2)
                dnum1 = 2.0 / k2 + (1.0 - xi) * (2.0 * k1sq - k2) / (k2 * k2)
                df1 = dnum1 / Dq + 2.0 * k1sq * C1 / (Dq * Dq)
                wt = 0.5 if l in (0, N_t) else 1.0
                sub += wt * (df4 - df1) * (k2 * k2) * dt
            tot += sub * (sp * sp) * dpsi
        return tot / (4.0 * PI ** 3)

    exact_sdiff = -1.0 / (24.0 * PI ** 2)
    max_gauge_err = 0.0
    for p4_v in (0.0, 1.2):
        for xi_v in (0.0, 1.0, 3.0):
            v = elec_sigma_diff_num(p4_v, xi_v)
            max_gauge_err = max(max_gauge_err, abs(v - exact_sdiff))

    p6_exact_ok = (
        tr_elec == 0
        and tr_phot == 0
        and dcyl_elec_pi2 == Fraction(1, 96)
        and dcyl_phot_pi2 == Fraction(-1, 20)
        and ce2_pi2 == Fraction(1, 12)
        and cg2_pi2 == Fraction(1, 20)
        and diff_c2_pi2 == Fraction(1, 30)
        and dc_over_alpha_pi == Fraction(1, 15)
    )
    check(
        "P6 Exact Fraction Collins-Karsch cylinder-vs-ball theorem and R_xi gauge invariance",
        p6_exact_ok and max_gauge_err < 1e-6,
        f"dc_e/c=+a/(6pi), dc_g/c=+a/(10pi), (c_e-c_g)/c=+a/(15pi)={dc_phys_cyl:+.3e}, max_Rxi_err={max_gauge_err:.2e}",
    )

    # P7: Karsch (1982) photon anisotropy on §74.2 lattice
    eps = 1e-3
    qh = 2.0 * math.sin(eps / 2.0)
    p0_r1 = _pi_lat((0, 0, 0), 0.0, 0, 0, m=0.30, r=1.0, N=24)
    pE_r1 = (_pi_lat((0, 0, 0), eps, 0, 0, m=0.30, r=1.0, N=24) - p0_r1) / (eps ** 2)
    pB_r1 = (_pi_lat((0, 0, eps), 0.0, 0, 0, m=0.30, r=1.0, N=24) - p0_r1) / (qh ** 2)
    karsch_r1 = pE_r1 - pB_r1
    p0_r0 = _pi_lat((0, 0, 0), 0.0, 0, 0, m=0.30, r=0.0, N=24)
    pE_r0 = (_pi_lat((0, 0, 0), eps, 0, 0, m=0.30, r=0.0, N=24) - p0_r0) / (eps ** 2)
    pB_r0 = (_pi_lat((0, 0, eps), 0.0, 0, 0, m=0.30, r=0.0, N=24) - p0_r0) / (qh ** 2)
    karsch_r0 = (pE_r0 - pB_r0) / 8.0
    dc_gam_lat_r1 = -0.5 * (4.0 * PI * ALPHA_0) * karsch_r1
    check(
        "P7 Karsch (1982) photon anisotropy on §74.2 lattice (r=1 vs r=0 opposite signs)",
        karsch_r1 < -0.005 and karsch_r0 > +0.005,
        f"(Pi_E-Pi_B)/e^2={karsch_r1:+.5f} (r=1, dc_g/c={dc_gam_lat_r1:+.2e}) vs {karsch_r0:+.5f}/doubler (r=0)",
    )


# =============================================================================
# PART C: PRECISION QED LOOPS — ELECTRON & MUON g-2 UNDER KS HARD STEP WALL
# =============================================================================

def verify_part_c():
    print("\n=== C. Precision QED Loops: Electron & Muon g-2 (Schwinger + 2-Loop + KS Hard-Wall Bounds) ===")

    I_x2 = Fraction(1, 3) - Fraction(1, 4)
    c_so4 = 2 * Fraction(-2, 1) * I_x2
    c_cyl = 2 * Fraction(-3, 2) * I_x2

    def f2_ratio(Lam, mode="cyl", N=2000):
        h = 1.0 / N
        s = 0.0
        for j in range(N + 1):
            x = j * h
            u = (x / Lam) ** 2
            R = 1.0 / ((1.0 + u) ** 2) if mode == "so4" else 1.0 / ((1.0 + u) ** 1.5)
            wt = 0.5 if j in (0, N) else 1.0
            s += wt * 2.0 * (1.0 - x) * R * h
        return s

    L_chk = 500.0
    slope_so4 = (f2_ratio(L_chk, "so4") - 1.0) * L_chk ** 2
    slope_cyl = (f2_ratio(L_chk, "cyl") - 1.0) * L_chk ** 2

    def R_shifted_ball(Delta, a_shift, Lam, N_th=40):
        h = 2.0 / N_th
        tot = 0.0
        for j in range(N_th + 1):
            u = -1.0 + j * h
            disc = Lam * Lam - a_shift * a_shift * (1.0 - u * u)
            lmax = math.sqrt(disc) - a_shift * u
            val = (lmax ** 3) / ((lmax * lmax + Delta) ** 1.5)
            wt = 1.0 if j in (0, N_th) else (4.0 if j % 2 == 1 else 2.0)
            tot += wt * val * (h / 3.0)
        return 0.5 * tot

    gam_mag = 29.30
    p_mag = math.sqrt(gam_mag ** 2 - 1.0)
    r_rest = R_shifted_ball(0.25, 0.0, 500.0)
    r_boost = R_shifted_ball(0.25, 0.5 * p_mag, 500.0)
    shift_boost = r_boost - r_rest
    pred_boost = -2.5 * 0.25 * (0.5 * p_mag) ** 2 / (500.0 ** 4)
    boost_rel = abs(shift_boost - pred_boost) / abs(pred_boost)

    check(
        "P8 Exact Fraction F_2(0) wall slopes (-1/3 SO(4), -1/4 KS cylinder) and boosted O(D a^2/Lam^4) scaling",
        I_x2 == Fraction(1, 12)
        and c_so4 == Fraction(-1, 3)
        and c_cyl == Fraction(-1, 4)
        and abs(slope_so4 - float(c_so4)) < 1e-4
        and abs(slope_cyl - float(c_cyl)) < 1e-4
        and boost_rel < 0.02,
        f"slope_so4={slope_so4:+.6f}, slope_cyl={slope_cyl:+.6f}, boost_rel_err={boost_rel:.4f}",
    )

    a_schw = ALPHA_0 / (2.0 * PI)
    zeta3 = sum(1.0 / (n ** 3) for n in range(1, 20000))
    C2_qed = 197.0 / 144.0 + (PI ** 2) / 12.0 - (PI ** 2 / 2.0) * math.log(2.0) + 0.75 * zeta3
    C3_qed = 1.181241456587
    C4_qed = -1.912245764926
    x_a = ALPHA_0 / PI
    a_e_4loop = 0.5 * x_a + C2_qed * (x_a ** 2) + C3_qed * (x_a ** 3) + C4_qed * (x_a ** 4)
    a_e_exp = 1.15965218059e-3
    a_e_err = 1.3e-13

    da_e_wall = -0.25 * a_schw * (M_E / LAMBDA_WALL) ** 2
    da_mu_wall = -0.25 * a_schw * (M_MU / LAMBDA_WALL) ** 2
    da_e_grav = (M_E / M_PL) ** 2 / PI
    da_mu_grav = (M_MU / M_PL) ** 2 / PI

    check(
        "P9 Precision 4-loop QED a_e and KS hard-wall shifts for electron and muon g-2",
        abs(C2_qed - (-0.328478965579)) < 1e-8
        and abs(a_e_4loop - a_e_exp) < 5e-12
        and abs(da_e_wall) < 1e-49
        and abs(da_mu_wall) < 1e-44,
        f"C2={C2_qed:+.10f}, a_e={a_e_4loop:.12f} (exp {a_e_exp:.12f}), |da_e^wall|={abs(da_e_wall):.2e}, |da_mu^wall|={abs(da_mu_wall):.2e}, G m^2/pi=({da_e_grav:.2e}, {da_mu_grav:.2e})",
    )

    # Control C4: low wall scale Lambda_low = 50 GeV violates Fermilab muon g-2 bound; SO(4) slope != cylinder slope
    da_mu_low = abs(-0.25 * a_schw * (M_MU / 50.0) ** 2)
    slope_diff = abs(slope_so4 - float(c_cyl))
    check(
        "C4 [control] Low cutoff (50 GeV) violates Fermilab muon g-2 bound and SO(4) ball slope deviates from cylinder",
        da_mu_low > 2.2e-10 and slope_diff > 0.08,
        f"|da_mu(Lam=50 GeV)|={da_mu_low:.2e} > 2.2e-10; |slope_so4 - c_cyl|={slope_diff:.4f} > 0.08 (a_e_err={a_e_err:.1e})",
    )


# =============================================================================
# PART D: RUNNING OF alpha_EM FROM q^2=0 TO M_Z AND TO KS WALL Lambda (2-LOOP SM)
#         & ELIMINATION OF THE QED / U(1)_Y LANDAU POLE (§53, §97, test_636)
# =============================================================================

def verify_part_d():
    print("\n=== D. Running of alpha_EM(mu) From q^2=0 to M_Z and KS Wall Lambda & Landau-Pole Elimination ===")

    def pi_ren_over_alpha(Q2, m, N=1000):
        h = 1.0 / N
        s = 0.0
        for j in range(N + 1):
            x = j * h
            val = x * (1.0 - x) * math.log(1.0 + (Q2 / (m * m)) * x * (1.0 - x))
            wt = 0.5 if j in (0, N) else 1.0
            s += wt * val * h
        return (2.0 / PI) * s

    q2_lo = 1e-4
    ueh_num = pi_ren_over_alpha(q2_lo, 1.0)
    ueh_exact = q2_lo / (15.0 * PI)
    gev_to_MHz = 2.417989242e17
    dE_ueh_MHz = -(ALPHA_0 ** 5 * M_E / (30.0 * PI)) * gev_to_MHz

    q2_hi = 1e8
    uv_num = pi_ren_over_alpha(q2_hi, 1.0)
    uv_exact = (1.0 / (3.0 * PI)) * (math.log(q2_hi) - 5.0 / 3.0)

    check(
        "P10 1-loop renormalized QED Pi_ren(Q^2) Uehling limit, H 2S Lamb shift, and high-Q^2 log",
        abs(ueh_num - ueh_exact) / ueh_exact < 1e-4
        and abs(dE_ueh_MHz - (-27.13)) < 0.05
        and abs(uv_num - uv_exact) / uv_exact < 1e-5,
        f"Uehling rel_err={abs(ueh_num-ueh_exact)/ueh_exact:.2e}, dE_2S={dE_ueh_MHz:.2f} MHz, UV rel_err={abs(uv_num-uv_exact)/uv_exact:.2e}",
    )

    def pi_E_cyl(Lam, m=1.0, N=4000):
        u_max = math.asinh(Lam / m)
        du = u_max / N
        s = 0.0
        for j in range(N + 1):
            u = j * du
            k = m * math.sinh(u)
            w = m * math.cosh(u)
            cE = -1.0 / (8.0 * w ** 3) + (k * k) / (24.0 * w ** 5)
            wt = 0.5 if j in (0, N) else 1.0
            s += -4.0 * (k * k / (2.0 * PI ** 2)) * cE * w * wt * du
        return s

    b0_cyl = (pi_E_cyl(1000.0) - pi_E_cyl(100.0)) / math.log(100.0)
    b0_exact = 1.0 / (12.0 * PI ** 2)

    def pi_E_lat_sinh(m, r=1.0, M_half=14):
        A = math.asinh((0.5 * PI) / m) + 1.0
        sA = math.sinh(A)
        dt = 1.0 / M_half
        ks_lo = [0.5 * PI * math.sinh(A * (i + 0.5) * dt) / sA for i in range(M_half)]
        ws_lo = [0.5 * (A * math.cosh(A * (i + 0.5) * dt) / sA) * dt for i in range(M_half)]
        # Mirror onto [pi/2, pi] so both k=0 and k=pi (doubler) corners are resolved equally
        ks = ks_lo + [PI - k for k in reversed(ks_lo)]
        ws = ws_lo + list(reversed(ws_lo))
        M_pts = len(ks)
        sv = [math.sin(k) for k in ks]
        cv = [math.cos(k) for k in ks]
        tot = 0.0
        for ix in range(M_pts):
            sx, cx, wx = sv[ix], cv[ix], ws[ix]
            b0 = r * sx
            bx = cx
            for iy in range(M_pts):
                sy, cy, wy = sv[iy], cv[iy], ws[iy]
                for iz in range(iy, M_pts):
                    sz, cz, wz = sv[iz], cv[iz], ws[iz]
                    mult = 1.0 if iz == iy else 2.0
                    M = m + r * ((1.0 - cx) + (1.0 - cy) + (1.0 - cz))
                    E2 = sx * sx + sy * sy + sz * sz + M * M
                    E = math.sqrt(E2)
                    ab = -sx * bx
                    s2 = sx * sx + sy * sy + sz * sz
                    C = 4.0 * (b0 * b0 + bx * bx)
                    P0 = 4.0 * (M * M * b0 * b0 - (4 * M * b0 * ab + M * M * bx * bx + b0 * b0 * s2) + (2 * ab * ab - s2 * bx * bx))
                    tot += mult * wx * wy * wz * (-(P0 / E - C * E) / (16.0 * E2 * E2))
        return tot

    b0_lat = (pi_E_lat_sinh(1e-4, r=1.0) - pi_E_lat_sinh(1e-3, r=1.0)) / math.log(100.0)
    check(
        "P11 1-loop QED beta-function slope 1/(12 pi^2) on KS continuum cylinder and §74.2 Wilson lattice",
        abs(b0_cyl - b0_exact) / b0_exact < 1e-4 and abs(b0_lat - b0_exact) / b0_exact < 5e-3,
        f"exact={b0_exact:.6f}, cyl={b0_cyl:.6f}, lat(r=1)={b0_lat:.6f}",
    )

    # Control C5: naive r = 0 lattice fermions carry 8 spatial doublers -> 8x single-flavour beta slope
    b0_lat_r0 = (pi_E_lat_sinh(1e-4, r=0.0) - pi_E_lat_sinh(1e-3, r=0.0)) / math.log(100.0)
    doubler_mult = b0_lat_r0 / b0_exact
    check(
        "C5 [control] Naive r=0 lattice fermions violate single-flavour QED beta slope by 8x (doublers)",
        abs(doubler_mult - 8.0) < 0.05,
        f"b0_lat(r=0)/b0_exact={doubler_mult:.4f} (expected ~8.0 from 2^3 spatial doublers)",
    )

    da_lep = ALPHA_0 * (
        pi_ren_over_alpha(M_Z ** 2, M_E)
        + pi_ren_over_alpha(M_Z ** 2, M_MU)
        + pi_ren_over_alpha(M_Z ** 2, M_TAU)
    )
    da_had5 = 0.02766
    da_top = -0.00007
    alpha_inv_MZ = (1.0 / ALPHA_0) * (1.0 - da_lep - da_had5 - da_top)

    K1 = 1.0 / (16.0 * PI ** 2)
    dt_i, dh_i, da_i = M_T - 173.34, M_H - 125.15, (ALPHA_S_MZ - 0.1184) / 0.0007
    y = [
        math.sqrt(5.0 / 3.0) * (0.35830 + 0.00011 * dt_i),
        0.64779 + 0.00004 * dt_i,
        1.1666 + 0.00314 * da_i - 0.00046 * dt_i,
        0.93690 + 0.00556 * dt_i - 0.00042 * da_i,
        0.12604 + 0.00206 * dh_i - 0.00004 * dt_i,
    ]

    def beta_sm(v):
        g1, g2, g3, yt, lam = v
        gp2 = 0.6 * g1 ** 2
        g22, g32, yt2 = g2 ** 2, g3 ** 2, yt ** 2
        bg1 = K1 * g1 ** 3 * (41 / 10) + K1 ** 2 * g1 ** 3 * (199 / 50 * g1 ** 2 + 27 / 10 * g22 + 44 / 5 * g32 - 17 / 10 * yt2)
        bg2 = K1 * g2 ** 3 * (-19 / 6) + K1 ** 2 * g2 ** 3 * (9 / 10 * g1 ** 2 + 35 / 6 * g22 + 12 * g32 - 3 / 2 * yt2)
        bg3 = K1 * g3 ** 3 * (-7) + K1 ** 2 * g3 ** 3 * (11 / 10 * g1 ** 2 + 9 / 2 * g22 - 26 * g32 - 2 * yt2)
        byt = (
            K1 * yt * (9 / 2 * yt2 - 17 / 20 * g1 ** 2 - 9 / 4 * g22 - 8 * g32)
            + K1 ** 2 * yt * (
                -12 * yt2 ** 2 + yt2 * (393 / 80 * g1 ** 2 + 225 / 16 * g22 + 36 * g32)
                + 1187 / 600 * g1 ** 4 - 9 / 20 * g1 ** 2 * g22 + 19 / 15 * g1 ** 2 * g32
                - 23 / 4 * g22 ** 2 + 9 * g22 * g32 - 108 * g32 ** 2 + 6 * lam ** 2 - 12 * lam * yt2
            )
        )
        b1l = 24 * lam ** 2 - 6 * yt2 ** 2 + 3 / 8 * (2 * g22 ** 2 + (g22 + gp2) ** 2) + lam * (12 * yt2 - 9 * g22 - 3 * gp2)
        b2l = (
            -312 * lam ** 3 + 36 * lam ** 2 * (gp2 + 3 * g22)
            - lam * (73 / 8 * g22 ** 2 - 39 / 4 * g22 * gp2 - 629 / 24 * gp2 ** 2)
            + 305 / 16 * g22 ** 3 - 289 / 48 * g22 ** 2 * gp2 - 559 / 48 * g22 * gp2 ** 2 - 379 / 48 * gp2 ** 3
            - 32 * g32 * yt2 ** 2 - 8 / 3 * gp2 * yt2 ** 2 - 9 / 4 * g22 ** 2 * yt2
            + lam * yt2 * (85 / 6 * gp2 + 45 / 2 * g22 + 80 * g32)
            + gp2 * yt2 * (-19 / 4 * gp2 + 21 / 2 * g22)
            - 144 * lam ** 2 * yt2 - 3 * lam * yt2 ** 2 + 30 * yt2 ** 3
        )
        return [bg1, bg2, bg3, byt, K1 * b1l + K1 ** 2 * b2l]

    t0, t1 = math.log(M_T), math.log(LAMBDA_WALL)
    N_rg = 2000
    h = (t1 - t0) / N_rg
    aY_inv_Mt = 4.0 * PI / (0.6 * y[0] ** 2)
    for _ in range(N_rg):
        k1 = beta_sm(y)
        k2 = beta_sm([a + 0.5 * h * b for a, b in zip(y, k1)])
        k3 = beta_sm([a + 0.5 * h * b for a, b in zip(y, k2)])
        k4 = beta_sm([a + h * b for a, b in zip(y, k3)])
        y = [a + h / 6.0 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
    g1W, g2W, g3W = y[0], y[1], y[2]
    gYW = math.sqrt(0.6) * g1W
    aY_inv_W = 4.0 * PI / (gYW ** 2)
    a2_inv_W = 4.0 * PI / (g2W ** 2)
    a3_inv_W = 4.0 * PI / (g3W ** 2)
    aEM_inv_W = aY_inv_W + a2_inv_W
    sin2W_W = gYW ** 2 / (gYW ** 2 + g2W ** 2)
    log10_LQED = math.log10(M_E) + (3.0 * PI / (2.0 * ALPHA_0)) / math.log(10.0)
    log10_LU1Y = math.log10(M_T) + (12.0 * PI * aY_inv_Mt / 41.0) / math.log(10.0)

    check(
        "P12 Running alpha_EM(0) -> M_Z -> KS wall Lambda (2-loop SM) and Landau-pole hierarchy",
        abs(alpha_inv_MZ - 128.951) < 0.02
        and 100.0 < aEM_inv_W < 108.0
        and 53.0 < a3_inv_W < 56.0
        and log10_LU1Y > 40.0 > math.log10(LAMBDA_WALL),
        f"a_OS^-1(M_Z)={alpha_inv_MZ:.3f}, a_EM^-1(Lam)={aEM_inv_W:.3f}, a_3^-1={a3_inv_W:.2f}, sin2W={sin2W_W:.4f}, log10(mu_L)={log10_LU1Y:.1f} vs log10(Lam)={math.log10(LAMBDA_WALL):.2f} (QED 10^{log10_LQED:.1f})",
    )


# =============================================================================
# PART E: KS BORN-INFELD MAXIMAL FIELD CAP (Prop. 40.3, Remark 5.5, §40a.4)
#         LIGHT-BY-LIGHT SCATTERING vs. QED EULER-HEISENBERG & CLOSED-LEAF IR GAP
# =============================================================================

def verify_part_e():
    print("\n=== E. KS Born-Infeld Cap (sigma_0 = 9/4): Light-by-Light Scattering vs. Euler-Heisenberg & Closed-Leaf IR Gap ===")

    # P13a: Born-Infeld directly from 4x4 determinant det(eta_{mu nu} + F_{mu nu}/b)
    E_vec = (0.31, -0.17, 0.23)
    B_vec = (-0.19, 0.27, 0.13)
    b_det = 5.0
    F_mat = [
        [0.0, E_vec[0], E_vec[1], E_vec[2]],
        [-E_vec[0], 0.0, -B_vec[2], B_vec[1]],
        [-E_vec[1], B_vec[2], 0.0, -B_vec[0]],
        [-E_vec[2], -B_vec[1], B_vec[0], 0.0],
    ]
    eta_plus_F = [[(ETA[i] if i == j else 0.0) + F_mat[i][j] / b_det for j in range(4)] for i in range(4)]
    det_num = _det4(eta_plus_F)
    S_v = 0.5 * (sum(e * e for e in E_vec) - sum(bv * bv for bv in B_vec))
    P_v = sum(e * bv for e, bv in zip(E_vec, B_vec))
    det_closed = -(1.0 - 2.0 * S_v / (b_det ** 2) - (P_v ** 2) / (b_det ** 4))
    det_err = abs(det_num - det_closed)

    # Exact Fraction binomial expansion of -sqrt(1 - (2S + P^2)) + 1 where (1 - u)^{1/2} = 1 - (1/2)u - (1/8)u^2 - ...
    # Coeff of S^2: (1/8)*4 = 1/2 -> coeff of (E^2 - B^2)^2 = (1/2)*(1/4) = 1/8; coeff of P^2 = 1/2
    binom1 = Fraction(1, 2)
    binom2 = binom1 * (binom1 - 1) / 2  # -1/8
    c_BI_S2 = -binom2 * 4               # +1/2 coeff of S^2
    c_BI_EB2 = c_BI_S2 * Fraction(1, 4) # +1/8 coeff of (E^2 - B^2)^2
    c_BI_P2 = binom1                    # +1/2 coeff of (E.B)^2
    ratio_BI = c_BI_P2 / c_BI_EB2

    b = 100.0
    S_t, P_t = 0.03, 0.05
    L_exact = -b * b * math.sqrt(1.0 - 2.0 * S_t / (b * b) - P_t * P_t / (b ** 4)) + b * b
    L_quart = S_t + float(c_BI_S2) * (S_t * S_t) / (b * b) + float(c_BI_P2) * (P_t * P_t) / (b * b)
    bi_quart_err = abs(L_exact - L_quart)

    # P13b: 1-loop QED Euler-Heisenberg derived BOTH from exact Bernoulli series (Fraction)
    #       AND from direct numerical Schwinger proper-time quadrature!
    # Bernoulli numbers B_2 = 1/6, B_4 = -1/30 -> x coth(x) = 1 + (2^2 B_2 / 2!) x^2 + (2^4 B_4 / 4!) x^4 + ...
    B2, B4 = Fraction(1, 6), Fraction(-1, 30)
    a2 = Fraction(4, 2) * B2     # +1/3
    a4 = Fraction(16, 24) * B4   # -1/45
    # Product (x cot x)(y coth y) = (1 - a2 x^2 + a4 x^4)(1 + a2 y^2 + a4 y^4)
    # Quartic part: a4 (x^4 + y^4) - a2^2 x^2 y^2 = a4 [(x^2 - y^2)^2 + (2 - a2^2/a4) x^2 y^2]
    # Note L_EH / (alpha^2 / m^4) = 2 * (-quartic_coeff):
    c_EH_1 = -2 * a4
    c_EH_2 = -2 * (2 * a4 - a2 * a2)
    ratio_EH = c_EH_2 / c_EH_1

    # Direct numerical Schwinger proper-time quadrature (pole-free Euclidean continuation):
    #   I_B  = -int_0^inf (ds/s^3) e^{-s} [(x0 s) coth(x0 s) - 1 - (x0 s)^2/3] -> (1/45) x0^4
    #   I_EB = -int_0^inf (ds/s^3) e^{-s} [((x0 s) coth(x0 s))^2 - 1 - 2/3 (x0 s)^2] -> -(1/15) x0^4
    def schwinger_eh_at(x0, s_max=35.0, N_s=3000):
        ds = s_max / N_s
        ib = 0.0
        ieb = 0.0
        for j in range(N_s):
            s = (j + 0.5) * ds
            u = x0 * s
            u2 = u * u
            if u < 0.02:
                d1 = -(u2 * u2) / 45.0 + (2.0 * u2 * u2 * u2) / 945.0
            else:
                xc = u / math.tanh(u)
                d1 = xc - 1.0 - u2 / 3.0
            # Algebraically equivalent to (u coth u)^2 - 1 - 2 u^2/3 without subtracting 1
            d2 = 2.0 * d1 * (1.0 + u2 / 3.0) + d1 * d1 + (u2 * u2) / 9.0
            w = math.exp(-s) / (s ** 3) * ds
            ib -= w * d1
            ieb -= w * d2
        c1_num = 2.0 * ib / (x0 ** 4)
        c2_num = 4.0 * c1_num - 2.0 * ieb / (x0 ** 4)
        return c1_num, c2_num

    # Richardson extrapolation eliminates O(x0^2) 6-photon correction from Schwinger's exact integral
    c1_a, c2_a = schwinger_eh_at(0.08)
    c1_b, c2_b = schwinger_eh_at(0.04)
    c1_eh_num = (4.0 * c1_b - c1_a) / 3.0
    c2_eh_num = (4.0 * c2_b - c2_a) / 3.0
    eh_num_err = max(abs(c1_eh_num - float(c_EH_1)) / float(c_EH_1), abs(c2_eh_num - float(c_EH_2)) / float(c_EH_2))

    # P13c & C6: Gaillard-Zumino EM self-duality P*(L_S^2 - L_P^2 - 1) - 2*S*L_S*L_P == 0
    # Evaluate derivatives L_S, L_P numerically by 4th-order central difference on L_BI and L_EH
    def gz_duality_residual(L_fn, S0, P0, eps_d=2e-3):
        LS = (-L_fn(S0 + 2 * eps_d, P0) + 8.0 * L_fn(S0 + eps_d, P0) - 8.0 * L_fn(S0 - eps_d, P0) + L_fn(S0 - 2 * eps_d, P0)) / (12.0 * eps_d)
        LP = (-L_fn(S0, P0 + 2 * eps_d) + 8.0 * L_fn(S0, P0 + eps_d) - 8.0 * L_fn(S0, P0 - eps_d) + L_fn(S0, P0 - 2 * eps_d)) / (12.0 * eps_d)
        return abs(P0 * (LS * LS - LP * LP - 1.0) - 2.0 * S0 * LS * LP)

    b_gz = 2.0
    L_bi_fn = lambda S, P: -b_gz * b_gz * math.sqrt(1.0 - 2.0 * S / (b_gz * b_gz) - (P * P) / (b_gz ** 4)) + b_gz * b_gz
    # Euler-Heisenberg truncated quartic Lagrangian with matching scale (c1 = 1/(8 b_gz^2), c2 = 7 c1)
    c1_sc = 1.0 / (8.0 * b_gz * b_gz)
    L_eh_fn = lambda S, P: S + 4.0 * c1_sc * (S * S) + 7.0 * c1_sc * (P * P)
    gz_bi = gz_duality_residual(L_bi_fn, 0.25, 0.30)
    gz_eh = gz_duality_residual(L_eh_fn, 0.25, 0.30)

    check(
        "P13 Born-Infeld 4x4 det & quartic ratio 4:1, Schwinger QED EH ratio 7:1, and Gaillard-Zumino self-duality",
        det_err < 1e-13
        and c_BI_EB2 == Fraction(1, 8)
        and c_BI_P2 == Fraction(1, 2)
        and ratio_BI == Fraction(4, 1)
        and bi_quart_err < 1e-12
        and c_EH_1 == Fraction(2, 45)
        and c_EH_2 == Fraction(14, 45)
        and ratio_EH == Fraction(7, 1)
        and eh_num_err < 1e-4
        and gz_bi < 1e-12,
        f"det_err={det_err:.2e}, BI_ratio={ratio_BI}, EH_ratio={ratio_EH} (Schwinger num err={eh_num_err:.2e}), GZ_BI={gz_bi:.2e}",
    )
    check(
        "C6 [control] 1-loop QED Euler-Heisenberg (ratio 7:1) violates Gaillard-Zumino EM self-duality",
        gz_eh > 1e-3,
        f"GZ_residual(EH)={gz_eh:.4e} > 1e-3 (vs {gz_bi:.2e} for Born-Infeld)",
    )

    # P14: KS tension cap sigma_0 = 9/4 M_Pl^4 and closed-leaf IR photon gap
    sigma_0 = Fraction(9, 4)
    b_BI_KS_over_MPl2 = math.sqrt(float(2 * sigma_0))
    sqrt_b_BI_GeV = math.sqrt(b_BI_KS_over_MPl2) * M_PL
    b_BI_KS_GeV2 = b_BI_KS_over_MPl2 * (M_PL ** 2)
    E_schw_GeV2 = (M_E ** 2) / E_CHARGE
    ratio_field_schw = b_BI_KS_GeV2 / E_schw_GeV2
    amp_ratio_BI_EH = (1.0 / (8.0 * b_BI_KS_GeV2 ** 2)) / (2.0 * ALPHA_0 ** 2 / (45.0 * M_E ** 4))
    lhc_bound_GeV = 100.0

    a0_lp = 1.7e62
    gap_gamma_eV = 2.0 * (M_PL * 1e9) / a0_lp
    pdg_mgam_eV = 1e-18

    check(
        "P14 KS Born-Infeld tension cap (sigma_0 = 9/4 M_Pl^4) and closed-leaf IR photon gap (Delta_gamma = 2/a_0)",
        sqrt_b_BI_GeV / lhc_bound_GeV > 1e17
        and amp_ratio_BI_EH < 1e-84
        and gap_gamma_eV < 2e-34
        and pdg_mgam_eV / gap_gamma_eV > 1e15,
        f"sqrt(b_BI)={sqrt_b_BI_GeV:.3e} GeV, b_BI/E_Schw={ratio_field_schw:.2e}, A_BI/A_EH={amp_ratio_BI_EH:.2e}, Delta_gamma={gap_gamma_eV:.2e} eV",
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
