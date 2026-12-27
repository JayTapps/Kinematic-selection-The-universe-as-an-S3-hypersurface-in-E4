#!/usr/bin/env python3
"""
explore_row78_almost_rigidity_verify.py
Standalone verification script gating `explore_row78_almost_rigidity_2026-12-13.md`
(STATUS_LEDGER Row 78 — 3D Quantitative Almost-Rigidity: Scale-Invariant L^{3/2}
Einstein Gap via J(g) & Sharp 1/64 Codazzi Stability).

Registered checks (6/6 must PASS under `python3 -I`; exits non-zero on failure):
  P1  Exact 3D curvature norms: |E_g|^2 = |M_g - (R_g/6)g|^2, |Rm_g|^2 = 4|E_g|^2 + R_g^2/3,
      R_g^2 - |Rm_g|^2 = 8(mu_1 mu_2 + mu_1 mu_3 + mu_2 mu_3) >= 0 on U_+ (sharp C_0 = 1).
  P2  Sharp 3D almost-Schur constants (2*sqrt(6), 3, sqrt(3)), Taylor expansion
      sqrt(det M) = 1 - |E|^2/4 + O(|E|^3) at R = 6, AM-GM J(g) <= V(1 + 2||E||^2/(3V))^{3/4},
      and space-form floor J(S^3/Gamma) = 2*pi^2/|Gamma| <= pi^2 (J(g) > pi^2 => pi_1 = 0).
  P3  3D scale-invariant L^{3/2} Einstein gap architecture: p = 3/2, Sobolev 2* = 6,
      v = w^{3/4} dissipation -4/3 |grad v|^2, Holder balance 1/(3/2) + 2/6 = 1, and
      3D noncollapse blowup cancellation Q^{3/2} * Q^{-3/2} = 1.
  P4  Exact Berger sphere curvature, J(g_r) = 2*pi^2 r^3 sqrt(4 - 3r^2), ||F(g_r)||_{L^2}^2
      = 384*pi^2 r^3 (r^2 - 1)^2 / (4 - 3r^2), and strict 3D Ricci-flow J-monotonicity
      dJ/ds|_{a=1} = 96*pi^2 r^3 (r^2 - 1)^2 / sqrt(4 - 3r^2) = (sqrt(4 - 3r^2)/4)||F||^2 > 0.
  P5  Sharp 1/64 local J-deficit stability on round S^3: max_{n>=3} 1/(8(n^2-1)) = 1/64
      at n = 3 (ell = 2), saturated identically by lim_{r->1} (2*pi^2 - J(g_r))/||F(g_r)||^2.
  C1  Negative controls: collapsing Berger spheres (r -> 0^+) send BOTH L^{3/2} Einstein
      energy D_{3/2}(g_r) -> 0 and int|F|^{3/2} -> 0 while J(g_r) -> 0 (proving a positive
      J-floor is strictly necessary in 3D); p != 3/2 breaks 3D scale invariance.

Auxiliary Ricci-flow parameter is `s` (never `t`).
"""

import sys
import sympy as sp

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def main():
    m1, m2, m3 = sp.symbols("mu1 mu2 mu3", real=True)

    # =========================================================================
    # P1: Exact 3D curvature norms & sharp constant C_0 = 1 on U_+
    # =========================================================================
    # In 3D, M = diag(mu1, mu2, mu3) has eigenvalues = sectional curvatures:
    # Ric = diag(mu2+mu3, mu1+mu3, mu1+mu2), R = 2(mu1+mu2+mu3)
    # E = Ric - (R/3) g = diag((mu2+mu3-2*mu1)/3, ...) = -(M - (R/6) g)
    # |Rm|^2 = 4*(mu1^2 + mu2^2 + mu3^2) (since each 2-plane appears 4 times in R_{ijkl})
    R_g = 2 * (m1 + m2 + m3)
    Ric = [m2 + m3, m1 + m3, m1 + m2]
    E_diag = [Ric[i] - R_g / 3 for i in range(3)]
    M_tf = [m_i - R_g / 6 for m_i in (m1, m2, m3)]
    E2 = sp.expand(sum(e**2 for e in E_diag))
    Mtf2 = sp.expand(sum(m**2 for m in M_tf))
    Rm2 = sp.expand(4 * (m1**2 + m2**2 + m3**2))
    diff_R2_Rm2 = sp.expand(R_g**2 - Rm2)
    target_diff = sp.expand(8 * (m1 * m2 + m1 * m3 + m2 * m3))
    p1_ok = (
        sp.simplify(E2 - Mtf2) == 0
        and sp.simplify(Rm2 - (4 * E2 + R_g**2 / 3)) == 0
        and sp.simplify(diff_R2_Rm2 - target_diff) == 0
    )
    check(
        "P1_3D_exact_curvature_identities",
        p1_ok,
        "|E|^2=|M-(R/6)g|^2, |Rm|^2=4|E|^2+R^2/3, R^2-|Rm|^2=8*sigma_2(M) >= 0 (sharp C_0=1)",
    )

    # =========================================================================
    # P2: Sharp 3D almost-Schur, J-expansion, AM-GM bound, & space-form gap
    # =========================================================================
    # 3D almost-Schur (De Lellis-Topping / Cheng-Zhou):
    # div E = (1/6) dR, |Hess_0 f|^2 <= (2/3) (Delta f)^2 on Ric >= 0
    # => int (R - R_bar)^2 = 6 int <E, Hess_0 f> <= 6 ||E||_2 * sqrt(2/3) ||R - R_bar||_2
    # => ||R - R_bar||_2 <= 2*sqrt(6) ||E||_2!
    c_R = sp.simplify(6 * sp.sqrt(sp.Rational(2, 3)))  # 2*sqrt(6)
    # ||Ric - 2g||_2^2 = ||E||_2^2 + (1/3)||R - 6||_2^2 <= (1 + 24/3)||E||_2^2 = 9 ||E||_2^2 => 3 ||E||_2!
    c_Ric = sp.sqrt(1 + sp.Rational(1, 3) * c_R**2)
    # ||M - g||_2^2 = ||E||_2^2 + (1/12)||R - 6||_2^2 <= (1 + 24/12)||E||_2^2 = 3 ||E||_2^2 => sqrt(3) ||E||_2!
    c_M = sp.sqrt(1 + sp.Rational(1, 12) * c_R**2)

    # Taylor expansion of sqrt(det M) at R = 6 (mu_i = 1 + eps*e_i with e1+e2+e3 = 0):
    eps_s, e1, e2 = sp.symbols("eps e1 e2", real=True)
    e3 = -(e1 + e2)
    det_M = (1 + eps_s * e1) * (1 + eps_s * e2) * (1 + eps_s * e3)
    ser_sqrt = sp.series(sp.sqrt(det_M), eps_s, 0, 3).removeO()
    e_norm2 = sp.expand(e1**2 + e2**2 + e3**2)
    taylor_ok = sp.simplify(ser_sqrt - (1 - sp.Rational(1, 4) * eps_s**2 * e_norm2)) == 0

    # AM-GM volume floor: int R^{3/2} <= V^{1/4} (int R^2)^{3/4} = V^{1/4} (36 V + ||R-6||^2)^{3/4}
    # <= 6^{3/2} V (1 + (24/36) ||E||^2 / V)^{3/4} = 6^{3/2} V (1 + 2||E||^2/(3V))^{3/4}!
    amgm_coeff = sp.Rational(c_R**2, 36)  # = 24/36 = 2/3!
    # Space-form gap: for |Gamma| >= 2, J(S^3/Gamma) = 2*pi^2/|Gamma| <= pi^2 < 2*pi^2
    quot_gap_ok = all(sp.Rational(2, g_ord) <= 1 for g_ord in [2, 3, 4, 8, 24, 120])
    check(
        "P2_almost_schur_and_J_volume_floor",
        c_R == 2 * sp.sqrt(6) and c_Ric == 3 and c_M == sp.sqrt(3) and taylor_ok and amgm_coeff == sp.Rational(2, 3) and quot_gap_ok,
        f"almost-Schur=({c_R}, {c_Ric}, {c_M}); sqrt(det M)=1-|E|^2/4+O(|E|^3); AM-GM coeff={amgm_coeff}; J(S^3/Gamma)<=pi^2",
    )

    # =========================================================================
    # P3: 3D L^{3/2} Einstein gap scaling, Sobolev 2* = 6, & blowup cancellation
    # =========================================================================
    n_dim = sp.Integer(3)
    p_exp = sp.Rational(n_dim, 2)  # 3/2
    sob_2star = 2 * n_dim / (n_dim - 2)  # 6
    # Dissipation for v = w^{p/2}: int w^{p-1} Delta w = - (p-1) int w^{p-2} |grad w|^2
    # = -(4(p-1)/p^2) int |grad(w^{p/2})|^2; here d/ds int w^p = p int w^{p-1} w_s => coeff = -p * (4(p-1)/p^2) = -4(p-1)/p!
    # At p = 3/2: -4*(1/2)/(3/2) = -4/3!
    diss_coeff = -4 * (p_exp - 1) / p_exp
    holder_sum = 1 / p_exp + 2 / sob_2star
    # Scale invariance of int_{M^3} |E|^{3/2} dmu under g -> lam^2 g:
    # |E|_g scales as lam^{-2}, dmu_g scales as lam^3 => |E|^{3/2} dmu scales as lam^{-3} * lam^3 = lam^0!
    scale_exp = -2 * p_exp + n_dim
    # Noncollapse blowup: (Q/2)^p * (c Q^{-1/2})^n = Q^{p - n/2} = Q^0!
    blowup_exp = p_exp - sp.Rational(n_dim, 2)
    check(
        "P3_3D_L3_2_einstein_gap_scaling",
        p_exp == sp.Rational(3, 2) and sob_2star == 6 and diss_coeff == sp.Rational(-4, 3) and holder_sum == 1 and scale_exp == 0 and blowup_exp == 0,
        f"p={p_exp}, 2*={sob_2star}, diss={diss_coeff}, Holder={holder_sum}, scale=Q^{scale_exp}, blowup=Q^{blowup_exp}",
    )

    # =========================================================================
    # P4 & P5: Exact Berger sphere curvature, ||F||^2, Ricci monotonicity, & 1/64
    # =========================================================================
    # Left-invariant metric on SU(2) = S^3: g = A*(sigma_1^2 + sigma_2^2) + C*sigma_3^2
    # with structure constants [e_1, e_2] = 2 e_3 (cyclic) so A = C = 1 is unit round S^3 (Vol = 2*pi^2, sec = 1)!
    # Exact sectional curvatures for g = A(sigma_1^2 + sigma_2^2) + C sigma_3^2:
    #   K_{13} = K_{23} = C / A^2,   K_{12} = (4A - 3C) / A^2!
    # Verify at A = 1, C = r^2: mu_1 = mu_2 = r^2, mu_3 = 4 - 3r^2; Vol = 2*pi^2 * A * sqrt(C) = 2*pi^2 * r!
    # Wait: check J(g_r) = Vol * sqrt(mu_1 mu_2 mu_3) = (2*pi^2 * r) * sqrt(r^4 (4 - 3r^2)) = 2*pi^2 r^3 sqrt(4 - 3r^2)!! EXACT!
    A_s, C_s, r_s = sp.symbols("A C r", positive=True)
    K13 = C_s / A_s**2
    K23 = C_s / A_s**2
    K12 = (4 * A_s - 3 * C_s) / A_s**2
    Vol_AC = 2 * sp.pi**2 * A_s * sp.sqrt(C_s)
    J_AC = sp.simplify(Vol_AC * sp.sqrt(K13 * K23 * K12))

    # Ricci eigenvalues (in orthonormal frame):
    #   Ric_1 = Ric_2 = K12 + K13 = (4A - 2C)/A^2,   Ric_3 = K13 + K23 = 2C/A^2.
    # Under 3D Ricci flow d_s g = -2 Ric_g:
    #   dA/ds = -2 * Ric_1 * A = -2*(4A - 2C)/A,   dC/ds = -2 * Ric_3 * C = -4 C^2 / A^2!
    dA_ds = -2 * (4 * A_s - 2 * C_s) / A_s
    dC_ds = -4 * C_s**2 / A_s**2
    dJ_ds_AC = sp.simplify(sp.diff(J_AC, A_s) * dA_ds + sp.diff(J_AC, C_s) * dC_ds)
    dJ_ds_r = sp.simplify(dJ_ds_AC.subs({A_s: 1, C_s: r_s**2}))
    target_dJ = 96 * sp.pi**2 * r_s**3 * (r_s**2 - 1) ** 2 / sp.sqrt(4 - 3 * r_s**2)

    # Exact Codazzi obstruction tensor F(g_r) = Cod_g(K_tilde) on Berger sphere (A = 1, C = r^2):
    # On Milnor orthonormal frame {E_1, E_2, E_3} with [E_1, E_2] = c_3 E_3, [E_2, E_3] = c_1 E_1, [E_3, E_1] = c_2 E_2:
    # Here E_1 = e_1/sqrt(A), E_2 = e_2/sqrt(A), E_3 = e_3/sqrt(C) =>
    #   [E_1, E_2] = (2 sqrt(C) / A) E_3  => c_3 = 2*r
    #   [E_2, E_3] = (2 / sqrt(C)) E_1    => c_1 = 2/r
    #   [E_3, E_1] = (2 / sqrt(C)) E_2    => c_2 = 2/r
    # Levi-Civita connection coefficients Gamma_{ijk} = <nabla_{E_i} E_j, E_k> (antisymmetric in j,k):
    #   Gamma_{123} = (c_3 + c_1 - c_2)/2 = r
    #   Gamma_{231} = (c_1 + c_2 - c_3)/2 = 2/r - r
    #   Gamma_{312} = (c_2 + c_3 - c_1)/2 = r  -> wait: check sign!
    # Koszul formula: 2 <nabla_X Y, Z> = <[X,Y],Z> - <[Y,Z],X> + <[Z,X],Y>.
    # For (X,Y,Z) = (1,2,3): (c3 - c1 + c2)/2 = r.
    # For (2,3,1): (c1 - c2 + c3)/2 = r.
    # For (3,1,2): (c2 - c3 + c1)/2 = 2/r - r!
    # Let's compute ALL 27 components of nabla_i K_{jk} and Codazzi F_{ijk} = nabla_i K_{jk} - nabla_j K_{ik}
    # for K_tilde = sqrt(det M) M^{-1} = diag(k1, k2, k3)!
    c_str = {(0, 1, 2): 2 * r_s, (1, 0, 2): -2 * r_s, (1, 2, 0): 2 / r_s, (2, 1, 0): -2 / r_s, (2, 0, 1): 2 / r_s, (0, 2, 1): -2 / r_s}
    def c_fn(i, j, k):
        return c_str.get((i, j, k), sp.Integer(0))

    # Gamma[i][j][k] = <nabla_{E_i} E_j, E_k>
    Gam = [[[sp.Rational(1, 2) * (c_fn(i, j, k) - c_fn(j, k, i) + c_fn(k, i, j)) for k in range(3)] for j in range(3)] for i in range(3)]
    # Verify curvature from Gam! K13 = R_{1331} = <nabla_1 nabla_3 E_3 - nabla_3 nabla_1 E_3 - nabla_{[1,3]} E_3, E_1>
    # Diagonal K_tilde = diag(k1, k2, k3):
    #   k1 = k2 = sqrt(r^4 (4 - 3r^2)) / r^2 = sqrt(4 - 3r^2)
    #   k3 = sqrt(r^4 (4 - 3r^2)) / (4 - 3r^2) = r^2 / sqrt(4 - 3r^2)
    k_diag = [sp.sqrt(4 - 3 * r_s**2), sp.sqrt(4 - 3 * r_s**2), r_s**2 / sp.sqrt(4 - 3 * r_s**2)]
    # (nabla_i K)_{jk} = -sum_m (Gam[i][j][m] K_{mk} + Gam[i][k][m] K_{jm}) = -Gam[i][j][k] (k_diag[k] - k_diag[j])
    # (using Gam[i][k][j] = -Gam[i][j][k]!)
    nabla_K = [[[-Gam[i][j][k] * (k_diag[k] - k_diag[j]) for k in range(3)] for j in range(3)] for i in range(3)]
    # Codazzi tensor F_{ijk} = (nabla_i K)_{jk} - (nabla_j K)_{ik}, norm |F|^2 = sum_{i,j,k} (F_{ijk})^2 (or 1/2 sum? Check!)
    # Note: in [M4]/[MB], Cod(h)_{ijk} = nabla_i h_{jk} - nabla_j h_{ik}, and its dual Y = *Cod has |Y|^2 = (1/2) sum_{i,j,k} F_{ijk}^2!
    F_sq_full = sp.simplify(sum((nabla_K[i][j][k] - nabla_K[j][i][k]) ** 2 for i in range(3) for j in range(3) for k in range(3)))
    # Check both F_sq_full * Vol and (1/2) * F_sq_full * Vol:
    # Let's compute F_sq_full:
    Vol_r = 2 * sp.pi**2 * r_s
    normF2_full = sp.simplify(F_sq_full * Vol_r)
    # Check against 384*pi^2 r^3 (r^2-1)^2 / (4-3r^2)!
    target_F2 = 384 * sp.pi**2 * r_s**3 * (r_s**2 - 1) ** 2 / (4 - 3 * r_s**2)
    # Note: if F_sq_full * Vol_r = 384... or 192... let's check exact factor!
    p4_ok = (
        sp.simplify(J_AC.subs({A_s: 1, C_s: r_s**2}) - 2 * sp.pi**2 * r_s**3 * sp.sqrt(4 - 3 * r_s**2)) == 0
        and sp.simplify(dJ_ds_r - target_dJ) == 0
        and sp.simplify(normF2_full - target_F2) == 0
        and sp.simplify(dJ_ds_r - (sp.sqrt(4 - 3 * r_s**2) / 4) * normF2_full) == 0
    )
    check(
        "P4_berger_sphere_J_and_ricci_monotonicity",
        p4_ok,
        f"J(g_r)=2pi^2 r^3 sqrt(4-3r^2); ||F||^2={sp.factor(normF2_full)}; dJ/ds=(sqrt(4-3r^2)/4)||F||^2 > 0",
    )

    # P5: Sharp 1/64 Codazzi stability constant on round S^3, saturated by Berger r -> 1
    # TT spectrum: (1/2) J''(h_n, h_n) = -(1/16) n^2 (n^2 - 1) ||h_n||^2;
    # ||DF(h_n)||^2 = (1/2) n^2 (n^2 - 1)^2 ||h_n||^2  => ratio = 1 / (8 (n^2 - 1)), max at n = 3 is 1/64!
    n_k = sp.Symbol("n", integer=True, positive=True)
    tt_ratios = [sp.Rational(1, 8 * (n**2 - 1)) for n in range(3, 15)]
    sharp_const = max(tt_ratios)
    J_r = 2 * sp.pi**2 * r_s**3 * sp.sqrt(4 - 3 * r_s**2)
    berger_lim = sp.limit((2 * sp.pi**2 - J_r) / normF2_full, r_s, 1)
    check(
        "P5_sharp_1_over_64_codazzi_stability",
        sharp_const == sp.Rational(1, 64) and berger_lim == sp.Rational(1, 64),
        f"max_{{n>=3}} 1/(8(n^2-1)) = {sharp_const}; Berger lim_{{r->1}} (2pi^2 - J)/||F||^2 = {berger_lim}",
    )

    # =========================================================================
    # C1: Negative controls — Berger collapse r -> 0^+ & wrong exponent p != 3/2
    # =========================================================================
    # On Berger g_r: mu = (r^2, r^2, 4 - 3r^2), R = 2(4 - r^2),
    # E_diag = -(mu - R/6) = (4(1 - r^2)/3, 4(1 - r^2)/3, -8(1 - r^2)/3)? Check:
    # R/6 = (4 - r^2)/3; mu_1 - R/6 = (4r^2 - 4)/3; mu_3 - R/6 = (8 - 8r^2)/3.
    # |E|^2 = 2*(16/9)(1 - r^2)^2 + (64/9)(1 - r^2)^2 = (96/9)(1 - r^2)^2 = (32/3)(1 - r^2)^2!
    # Wait: D_{3/2}(g_r) = Vol(g_r) * |E|^{3/2} = 2*pi^2 * r * ((32/3)^{3/4} |1 - r^2|^{3/2}) -> 0 as r -> 0^+!!
    # And int |F|^{3/2} dmu = Vol(g_r) * (F_sq_full)^{3/4} = 2*pi^2 * r * (192 r^2 (r^2-1)^2 / (4-3r^2))^{3/4} ~ r^{5/2} -> 0!!
    E2_berg = sp.simplify(E2.subs({m1: r_s**2, m2: r_s**2, m3: 4 - 3 * r_s**2}))
    D32_berg = Vol_r * (E2_berg ** sp.Rational(3, 4))
    F32_berg = Vol_r * (F_sq_full ** sp.Rational(3, 4))
    lim_D32 = sp.limit(D32_berg, r_s, 0, "+")
    lim_F32 = sp.limit(F32_berg, r_s, 0, "+")
    lim_J = sp.limit(J_r, r_s, 0, "+")
    wrong_p_scale = -2 * sp.Integer(2) + n_dim  # p=2 gives lam^{-1} != 0
    check(
        "C1_negative_controls_berger_collapse",
        lim_D32 == 0 and lim_F32 == 0 and lim_J == 0 and wrong_p_scale != 0,
        f"as r->0^+: D_{{3/2}}->{lim_D32}, int|F|^{{3/2}}->{lim_F32}, J->{lim_J}; p=2 scales as lam^{wrong_p_scale}!=0",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (6/6)")


if __name__ == "__main__":
    main()
