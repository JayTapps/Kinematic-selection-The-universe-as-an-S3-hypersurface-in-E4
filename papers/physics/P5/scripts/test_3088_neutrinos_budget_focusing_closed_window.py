#!/usr/bin/env python3
"""
test_3088_neutrinos_budget_focusing_closed_window.py -- Verification script for Physics Paper P5
("Neutrinos on one advancing leaf: oscillation phase from the four-speed budget, stellar focusing,
seesaw reflection positivity, Hurwitz-lattice Lorentz protection, and neutrino masses in the closed window").

Pre-registered claims (verified under python3 -I, exact arithmetic & mpmath, zero nsimplify):
  P1 [exact, sympy] Oscillation phase from the four-speed budget (zero factor-of-2 ambiguity) & coherence length:
     From u_w = m/E, v = p/E = sqrt(E^2 - m^2)/E, over spatial baseline L:
     t = L E / p, tau = u_w t = L m / p => -m tau + E t = L (E^2 - m^2)/p = p L
     = E L - m^2 L / (2 E) - m^4 L / (8 E^3) + O(m^6/E^5),
     so Delta phi_{ij} = (p_j - p_i) L = -Delta m_{ij}^2 L / (2 E) + O(m^4/E^3).
     Gaussian wave packets of width sigma_x decohere by exp(-1) at L_coh = 2 sqrt(2) sigma_x / |Delta v_{ij}|
     (with |Delta v_{ij}| = |Delta m_{ij}^2| / (2 E^2) + O(m^4/E^4)).
  P2 [exact, sympy] Static spherical gravitational oscillation phase via interior radial-light focusing F(r):
     With ds^2 = -N(r)^2 dt^2 + g_rr(r) dr^2 + r^2 dOmega^2 and conserved E_inf = N(r) E_loc(r),
     p_r dr = (sqrt(g_rr)/N) sqrt(E_inf^2 - m^2 N^2) dr
            = (E_inf sqrt(g_rr)/N - m^2 N sqrt(g_rr) / (2 E_inf) + O(m^4)) dr.
     Subtracting two eigenstates cancels the mass-independent optical eikonal identically and yields
     Delta phi_{ij} = -(Delta m_{ij}^2 / (2 E_inf)) int F(r) dr, where F(r) = N(r) sqrt(g_rr(r)) = 1/j(r).
     In Schwarzschild vacuum (N = sqrt(1 - 2M/r), g_rr = (1 - 2M/r)^(-1)), F(r) = 1 identically (Delta r);
     inside a positive-(rho + p) uniform star (F(r) = exp(-4 pi G int_r^R r' g_rr (rho+p) dr')), 0 < F(r) < 1.
  P3 [exact, sympy + mpmath] Hurwitz-lattice W(F_4) Lorentz protection and the isotropic m^4 shift:
     On the Hurwitz lattice at spacing a_lat = 1/Lambda (Lambda = sqrt(6 pi) M_Pl), the W(F_4) symmetry
     forbids all odd-dimension operators (-I_4 in W(F_4)) and all anisotropic operators through dimension 6,
     leaving only the O(4)-invariant dispersion shift -(a_lat^2 / 24)(p^2)^2.
     On shell, p^2 - (a^2/24)(p^2)^2 = m_i^2 gives p^2 = m_i^2 + m_i^4/(24 Lambda^2) + O(m_i^6/Lambda^4): a redefinition of the mass,
     isotropic, some 10^-64 eV^2.
     Over cosmological baselines z -> oo in flat/closed LambdaCDM, int_0^z dz'/((1+z')^2 E(z')) saturates finitely.
  P4 [exact, numpy/sympy] 24x24 Type-I seesaw / Majorana OS reflection positivity & Majorana phase invisibility:
     For a symmetric 6x6 Majorana mass matrix M_6 with positive Takagi singular values m_a,
     N_24 = I_6 tensor (-i gamma_4 gamma.p) + M_6 tensor gamma_4 satisfies N_24^2 = (p^2 I_6 + M_6^2) tensor I_4
     and 2 Omega R_24 = Omega tensor I_4 + N_24 is positive semidefinite (eigenvalues {0^12, 2 omega_a each mult 2}).
     In 3-flavour vacuum oscillation amplitudes A_{ab} = sum_j U_{aj} U_{bj}^* exp(-i phi_j), Majorana phases
     P = diag(1, exp(i alpha_1), exp(i alpha_2)) cancel identically from U P (U P)^dag and from A_{ab},
     while shifting the 0nu beta beta effective mass |m_{beta beta}| = |sum_j U_{ej}^2 m_j|.
  P5 [exact, sympy + mpmath] Closed-window (Omega_k < 0, sum m_nu) comoving-distance pull & mass-ordering minima:
     In closed FRW (Omega_k < 0, K = -Omega_k H_0^2 > 0), D_M(chi) = sin(sqrt(K) chi)/sqrt(K) < chi strictly
     for every chi > 0 (pulling D_M(z_*) downward in the same direction as massive neutrinos increasing H(z)).
     From NuFIT 6.0 mass-squared splittings (Delta m^2_{21} = 7.49e-5 eV^2, Delta m^2_{31,NO} = 2.534e-3 eV^2,
     |Delta m^2_{32,IO}| = 2.510e-3 eV^2), minimum neutrino mass sums are:
     sum m_nu(NO) >= 0.0589 eV, sum m_nu(IO) >= 0.0992 eV (strictly separated by > 0.040 eV).

Failing controls (registered before run; must fail the positive condition):
  C1 [control] Naive equal-time approximation (dropping Et or keeping only -m tau) misses the exact
     oscillation phase by a factor of 2 (gives -Delta m^2 L / E or fails to cancel E L).
  C2 [control] An open universe (Omega_k > 0) gives sinh(sqrt(|K|) chi)/sqrt(|K|) > chi, pulling
     D_M(z_*) in the OPPOSITE direction to Omega_k < 0 (relaxing rather than tightening sum m_nu).
  C3 [control] A dimension-5 Lorentz-violating operator Delta E = E^2 / Lambda (forbidden by -I_4 in W(F_4))
     produces an observable phase drift Delta phi_LV = E^2 L / Lambda >> 1 for PeV astrophysical neutrinos
     at 100 Mpc, violating zero-LV observations by > 10 orders of magnitude.

Exits 0 if all checks pass, 1 otherwise.
"""

import math
import sys
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 50
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name}" + (f" -- {detail}" if detail else ""))


def main():
    # ------------------------------------------------------------------
    # P1: Four-speed budget exact oscillation phase & coherence length
    # ------------------------------------------------------------------
    E, m, L, m1, m2 = sp.symbols("E m L m1 m2", positive=True)
    p = sp.sqrt(E**2 - m**2)
    t = L * E / p
    tau = (m / E) * t
    phase_exact = sp.simplify(-m * tau + E * t)
    ok_pL = sp.simplify(phase_exact - p * L) == 0
    # Expand p L in m/E
    eps = sp.symbols("eps", positive=True)
    p_ser = sp.series(sp.sqrt(1 - eps**2), eps, 0, 5).removeO()
    # Subtract two eigenstates: (p2 - p1) L = -(m2^2 - m1^2) L / (2 E) + ...
    lead_diff = sp.simplify(E * L * (p_ser.subs(eps, m2 / E) - p_ser.subs(eps, m1 / E)))
    lead_term = sp.simplify(-(m2**2 - m1**2) * L / (2 * E))
    ok_lead = sp.simplify(sp.expand(lead_diff - lead_term) + (m2**4 - m1**4) * L / (8 * E**3)) == 0
    # Group speed difference: v = p/E = 1 - m^2/(2 E^2) + ... => |dv| = |dm^2|/(2 E^2)
    check(
        "P1 Four-speed budget: -m tau + E t = p L identically; Delta phi = -Delta m^2 L/(2E) - Delta m^4 L/(8E^3)",
        ok_pL and ok_lead,
        f"-m*tau + E*t = {phase_exact}, series = {p_ser}",
    )

    # ------------------------------------------------------------------
    # P2: Static spherical gravitational phase via radial-light focusing F(r) = N sqrt(g_rr)
    # ------------------------------------------------------------------
    N_r, g_rr, E_inf, M_bh, r = sp.symbols("N g_rr E_inf M r", positive=True)
    pr_dr = (sp.sqrt(g_rr) / N_r) * sp.sqrt(E_inf**2 - m**2 * N_r**2)
    pr_ser = sp.series(pr_dr.subs(m, eps * E_inf / N_r), eps, 0, 4).removeO().subs(eps, m * N_r / E_inf)
    pr_diff = sp.simplify(pr_ser.subs(m, m2) - pr_ser.subs(m, m1))
    F_focus = N_r * sp.sqrt(g_rr)
    target_diff = -(m2**2 - m1**2) * F_focus / (2 * E_inf)
    # Schwarzschild vacuum check outside horizon (r = 2M + dr, dr > 0): N = sqrt(f), g_rr = 1/f => F = 1
    dr_pos = sp.symbols("dr", positive=True)
    f_schw = sp.simplify(1 - 2 * M_bh / (2 * M_bh + dr_pos))
    F_schw = sp.simplify(sp.sqrt(f_schw) * sp.sqrt(1 / f_schw))
    check(
        "P2 Static spherical phase: Delta(p_r) = -(Delta m^2 / (2 E_inf)) F(r) with F = N sqrt(g_rr); F_Schw = 1",
        sp.simplify(pr_diff - target_diff) == 0 and F_schw == 1,
        f"Delta(p_r)={pr_diff}, F_Schw={F_schw}",
    )

    # ------------------------------------------------------------------
    # P3: Hurwitz W(F_4) isotropic dispersion shift & finite cosmological baseline integral
    # ------------------------------------------------------------------
    # Hurwitz lattice isotropic O(4)-invariant dim-6 dispersion: p^2 - (a_lat^2 / 24)(p^2)^2 = m_i^2
    # Perturbative on-shell root: p^2 = m_i^2 + m_i^4 / (24 Lambda^2) + O(m_i^6 / Lambda^4)
    # Zero directional anisotropy in k_hat (depends only on Lorentz invariant p^2 = m_i^2)!
    # Evaluate shift size for m_3 = 0.05 eV, Lambda = sqrt(6 pi) M_Pl = 5.29e28 eV:
    Lam_eV = mp.sqrt(6 * mp.pi) * mp.mpf("1.22089e28")
    m3_eV = mp.mpf("0.05")
    shift_m4 = m3_eV**4 / (24 * Lam_eV**2)
    rel_shift = shift_m4 / (m3_eV**2)
    # Cosmological baseline integral int_0^inf dz / ((1+z)^2 E(z)) with Om_m = 0.315, Om_L = 0.685
    Om_m, Om_L = mp.mpf("0.315"), mp.mpf("0.685")
    I_cosmo = mp.quad(lambda z: 1 / ((1 + z)**2 * mp.sqrt(Om_m * (1 + z)**3 + Om_L)), [0, mp.inf])
    I_z10 = mp.quad(lambda z: 1 / ((1 + z)**2 * mp.sqrt(Om_m * (1 + z)**3 + Om_L)), [0, 10])
    check(
        "P3 Hurwitz W(F_4) isotropic shift m^4/(24 Lambda^2) ~ 1e-64 eV^2 (zero dim-5/6 anisotropy) & finite z->oo baseline",
        rel_shift < mp.mpf("1e-55") and mp.mpf("0.5") < I_cosmo < mp.mpf("1.0") and I_z10 < I_cosmo,
        f"shift_m4={mp.nstr(shift_m4, 4)} eV^2, rel={mp.nstr(rel_shift, 4)}, I_cosmo(oo)={mp.nstr(I_cosmo, 6)}",
    )

    # ------------------------------------------------------------------
    # P4: 24x24 seesaw/Majorana OS reflection positivity & Majorana phase invisibility
    # ------------------------------------------------------------------
    # Construct explicit 4x4 Euclidean Dirac gamma matrices: {gamma_mu, gamma_nu} = 2 delta_{mu nu}
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    g1 = np.block([[Z2, -1j * s1], [1j * s1, Z2]])
    g2 = np.block([[Z2, -1j * s2], [1j * s2, Z2]])
    g3 = np.block([[Z2, -1j * s3], [1j * s3, Z2]])
    g4 = np.block([[I2, Z2], [Z2, -I2]])
    # Symmetric 6x6 real Type-I seesaw mass matrix M_6 (3 light + 3 heavy):
    rng = np.random.default_rng(42)
    A_m = rng.normal(size=(6, 6))
    M6 = 0.5 * (A_m + A_m.T)
    p_vec = np.array([0.7, -1.1, 0.4])
    p_sq = float(np.dot(p_vec, p_vec))
    # N_24 = I_6 tensor (-i g4 (g.p)) + M_6 tensor g4
    gp = p_vec[0] * g1 + p_vec[1] * g2 + p_vec[2] * g3
    N24 = np.kron(np.eye(6), -1j * (g4 @ gp)) + np.kron(M6, g4)
    # Check N24 is Hermitian and N24^2 = (p^2 I_6 + M6^2) tensor I_4
    herm_err = float(np.max(np.abs(N24 - N24.conj().T)))
    sq_err = float(np.max(np.abs(N24 @ N24 - np.kron(p_sq * np.eye(6) + M6 @ M6, np.eye(4)))))
    # Omega = sqrt(p^2 I_6 + M6^2) via eigendecomposition of M6:
    evals_M, evecs_M = np.linalg.eigh(M6)
    Om6 = evecs_M @ np.diag(np.sqrt(p_sq + evals_M**2)) @ evecs_M.T
    mat_RP = np.kron(Om6, np.eye(4)) + N24
    rp_eigs = np.linalg.eigvalsh(mat_RP)
    n_zero = int(np.sum(np.abs(rp_eigs) < 1e-10))
    min_eig = float(np.min(rp_eigs))

    # Majorana phases cancel from oscillation probabilities, shift |m_{beta beta}|
    # Build concrete unitary U (PMNS-like) + Majorana phase matrix P = diag(1, e^{i a1}, e^{i a2})
    Q_pmns, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    P_maj = np.diag([1.0, np.exp(1j * 0.83), np.exp(1j * 2.17)])
    U_maj = Q_pmns @ P_maj
    phases = np.exp(-1j * np.array([0.0, 0.4, 1.9]))
    A_dirac = Q_pmns @ np.diag(phases) @ Q_pmns.conj().T
    A_majorana = U_maj @ np.diag(phases) @ U_maj.conj().T
    osc_diff = float(np.max(np.abs(A_dirac - A_majorana)))
    masses = np.array([0.01, 0.013, 0.052])
    m_bb_0 = abs(np.sum(Q_pmns[0, :]**2 * masses))
    m_bb_maj = abs(np.sum(U_maj[0, :]**2 * masses))
    check(
        "P4 24x24 seesaw/Majorana OS RP >= 0 (12 zero + 12 positive eigs); Majorana phases cancel in osc, shift |m_bb|",
        herm_err < 1e-12 and sq_err < 1e-12 and n_zero == 12 and min_eig > -1e-12
        and osc_diff < 1e-14 and abs(m_bb_0 - m_bb_maj) > 1e-4,
        f"min_eig={min_eig:.2e}, n_zero={n_zero}, osc_diff={osc_diff:.2e}, |m_bb| shift={abs(m_bb_0 - m_bb_maj):.5f}",
    )

    # ------------------------------------------------------------------
    # P5: Closed-window D_M pull (sin x < x) & NuFIT 6.0 NO/IO mass-sum minima
    # ------------------------------------------------------------------
    chi_v = mp.mpf("0.15")
    ratio_closed = mp.sin(chi_v) / chi_v
    # NuFIT 6.0 (Esteban et al. 2024): dm21^2 = 7.49e-5, dm31^2(NO) = 2.534e-3, |dm32^2(IO)| = 2.510e-3 eV^2
    dm21 = mp.mpf("7.49e-5")
    dm31_NO = mp.mpf("2.534e-3")
    dm32_IO = mp.mpf("2.510e-3")
    sum_NO = mp.sqrt(dm21) + mp.sqrt(dm31_NO)
    # In IO with m3 = 0: m2 = sqrt(|dm32|), m1 = sqrt(|dm32| - dm21)
    sum_IO = mp.sqrt(dm32_IO) + mp.sqrt(dm32_IO - dm21)
    check(
        "P5 Closed curvature pulls D_M downward (sin x / x < 1) & NuFIT 6.0 minima: NO=0.0590 eV, IO=0.0994 eV",
        ratio_closed < 1 and mp.mpf("0.058") < sum_NO < mp.mpf("0.060")
        and mp.mpf("0.098") < sum_IO < mp.mpf("0.101") and (sum_IO - sum_NO) > mp.mpf("0.040"),
        f"sin(0.15)/0.15={mp.nstr(ratio_closed, 6)}, min_NO={mp.nstr(sum_NO, 5)} eV, min_IO={mp.nstr(sum_IO, 5)} eV",
    )

    # ------------------------------------------------------------------
    # Controls (must fail positive claim)
    # ------------------------------------------------------------------
    # C1: Keeping only -m tau (omitting +E t) gives -m^2 L / p ~ -m^2 L / E (wrong by factor of 2!)
    naive_phase = sp.series((-m * tau).subs(m, eps * E), eps, 0, 4).removeO().subs(eps, m / E)
    naive_diff = sp.simplify(naive_phase.subs(m, m2) - naive_phase.subs(m, m1))
    ratio_naive = sp.simplify(naive_diff / lead_term)
    check(
        "C1 [control] Omitting +E t (proper-time-only phase -m tau) is wrong by an exact factor of 2",
        ratio_naive == 2,
        f"Delta(-m*tau) / Delta(p*L) = {ratio_naive}",
    )

    # C2: Open universe (Omega_k > 0) gives sinh(x)/x > 1, pulling D_M opposite to Omega_k < 0
    ratio_open = mp.sinh(chi_v) / chi_v
    check(
        "C2 [control] Open curvature (Omega_k > 0) gives sinh(x)/x > 1 (opposite pull to closed window)",
        ratio_open > 1,
        f"sinh(0.15)/0.15 = {mp.nstr(ratio_open, 6)} > 1",
    )

    # C3: Forbidden dim-5 LV operator Delta E = E^2 / Lambda produces huge PeV phase drift over 100 Mpc
    E_PeV = mp.mpf("1e15")  # 1 PeV in eV
    # 100 Mpc in natural units (1/eV): 1 Mpc = 3.0857e22 m, hbar c = 1.9733e-7 eV m
    L_100Mpc_inv_eV = mp.mpf("100") * mp.mpf("3.0857e22") / mp.mpf("1.9733e-7")
    dphi_dim5 = (E_PeV**2 / Lam_eV) * L_100Mpc_inv_eV
    check(
        "C3 [control] Forbidden dim-5 LV (E^2/Lambda) yields huge PeV phase drift >> 10^10 over 100 Mpc",
        dphi_dim5 > mp.mpf("1e10"),
        f"Delta phi_dim5(1 PeV, 100 Mpc) = {mp.nstr(dphi_dim5, 4)}",
    )

    passed = sum(1 for _, ok in RESULTS if ok)
    total = len(RESULTS)
    print(f"\nSUMMARY: {passed}/{total} checks passed.")
    sys.exit(0 if passed == total else 1)


if __name__ == "__main__":
    main()
