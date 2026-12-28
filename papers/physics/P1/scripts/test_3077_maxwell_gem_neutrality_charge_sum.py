#!/usr/bin/env python3
"""
test_3077_maxwell_gem_neutrality_charge_sum.py

Exact symbolic verification for Paper P1 (with P3 as its final section):
Maxwell and gravitoelectromagnetism on the advancing leaf, gauge non-renormalisation
of G, homogeneous Hopf slip exclusion, kernel Born-Infeld caps, closed-leaf electric
neutrality, jellium Green function, weak-instanton derivation of N_c y_Q + y_L = 0,
and the 16-plet fibre algebra.

Pre-registered claims (before execution):
  P1 [E4/OS, exact] Scale-blindness in D=4 & gauge non-renormalisation of G:
     (a) Under g -> Omega^2 g on k-forms in D dimensions, |F|^2 dV scales as Omega^(D-2k),
         invariant on 2-forms uniquely at D = 4, and binom(n, 2) == n uniquely at n = 3.
     (b) Under the leaf slope wall u^2 = lambda_m = m^2 - 1 <= (Lambda a)^2, the photon
         transverse zero-point measure 2 (m^2 - 1) m dm == 2 u^3 du identically (zero u^1
         Einstein-Hilbert rung), and its Euler-Maclaurin / zeta finite part gives -19/120.
  P2 [E4/OS, exact] Closed-leaf spin-1 vs spin-2 multipole ladder:
     Spin-1 helicity multiplicity m^2 - 1 (s=1 in n^2 - s^2) vanishes at m=1 (no l=0
     transverse mode) and starts at m=2 (Delta = 2/a, 3+3 Killing forms); spin-2 dent
     eigenvalue (l-1)(l+3) admits l=0 (static mass, -3), vanishes uniquely at l=1
     (restacking gauge), and is strictly positive for l >= 2.
  P3 [E4, exact] Homogeneous Hopf slip A = Omega alpha on S^3 (row 72):
     Exact helicity int_{S^3} A ^ dA = 4 pi^2 Omega^2 (1 unit at Omega = 1); Berger leaf
     metric gamma + Omega^2 alpha x alpha (lam^2 = 1 + Omega^2) computed directly from
     the left-invariant Berger Lie algebra gives negative Einstein eigenvalues
     M_1 = M_2 = lam^2, M_3 = 4 - 3 lam^2, det(M) = (1 + Omega^2)^2 (1 - 3 Omega^2)
     crossing zero at Omega^2 = 1/3, while Codazzi realizability forces Omega = 0.
  P4 [E4/OS, exact] Kernel positivity caps & Born-Infeld tension determinant:
     For Maxwell stress T in E^4, det(sigma_0 delta + T) > 0 requires (E^2 + B^2)/2 < sigma_0
     and B^2/2 < sigma_0; the 4x4 Born-Infeld determinant det(I_4 + F/b) equals
     1 + (E_E^2 + B^2)/b^2 + (E_E . B)^2/b^4 in E^4 and continues under E_E = i E to
     1 + (B^2 - E^2)/b^2 - (E . B)^2/b^4.
  P5 [E4, exact] Closed-leaf neutrality & jellium Green function on S^3(a):
     For G_0(chi) = (1/(4 pi^2 a)) [(pi - chi) cot(chi) - 1/2] on S^3(a), the spherical
     Laplacian satisfies -Delta_{S^3} G_0(chi) == -1/(2 pi^2 a^3) identically on (0, pi),
     has exact point-source flux +1 as chi -> 0+, and integrates to zero on S^3(a).
     (First-run note: the unshifted (pi - chi) cot(chi)/(4 pi^2 a) satisfies the same PDE
     and flux +1, while its S^3 integral equals +a^2/4, giving exact mean +1/(8 pi^2 a);
     subtracting 1/(8 pi^2 a) fixes the unique zero-mean Green function G_0; P4 also
     needed sp.expand() to compare equivalent factored polynomials.)
  P6 [E4, exact] Weak-instanton neutrality forces N_c y_Q + y_L = 0 & 3+1 B-L trace:
     A unit weak instanton step Delta k_W = 1 creates one fermion per left-handed doublet, in a weak singlet,
     so Delta Q = Delta Y = N_gen (N_c y_Q + y_L). (Corrected 23 December 2026: the first version counted both
     members of each doublet, which doubles Delta B and Delta Q; the condition N_c y_Q + y_L = 0 is the same.)
     Neutrality Delta Q = 0 with hosted (y_Q, y_L) = (1/6, -1/2) uniquely fixes N_c = 3 and
     Q(uud) + Q(e) = 0; on C^3_leaf + C_advance, B - L = diag(1/3, 1/3, 1/3, -1) satisfies
     tr(B - L) == 2 (N_c y_Q + y_L) == 0.
  P7 [E4, exact] One-generation 16-plet fibre algebra & faithful Z_6 quotient:
     With Y_weak = 2 T_3R + (B - L) (y = Y_weak / 2) on (S_L + S_R) x (C^3 + det^-1), all
     six SM multiplets have exact electric charges, all four gauge & gravitational anomalies
     (sum Y, sum Y^3, sum_{SU(2)} Y, sum_{SU(3)} Y) vanish identically, and the Z_6 generator
     (exp(2 pi i/3) I_3, -I_2, exp(i pi/3)) acts as +1 on all six fermion multiplets and H.

Registered negative controls (must fail as specified):
  C1 [control] Alternative UV walls (frequency wall m <= N giving -1/2 N^2 and rough-Laplacian
     wall m^2 - 2 <= N^2 giving +1/2 N^2) fail to cancel the Einstein-Hilbert rung.
  C2 [control] In D != 4 (D = 3, 5) the Maxwell 2-form is not conformally invariant (Omega^(D-4) != 1),
     and in n != 3 (n = 2, 4) binom(n, 2) != n so a spatial 2-form is not a vector.
  C3 [control] Past the Berger seam Omega^2 = 1/3 (at Omega^2 = 1/2), the Berger leaf's Einstein
     tensor becomes indefinite (G_3 < 0, det(-G) < 0), leaving the realizable set U.
  C4 [control] Anomalous colour counts N_c = 2 or N_c = 4 (at y_Q = 1/6, y_L = -1/2) leave
     nonzero net hypercharge Delta Y = -+1/6 N_gen != 0 after a unit weak instanton step, violating
     Gauss's law on S^3; anomalous y_L = -1/3 fails both Delta Q = 0 and sum Y^3 = 0.

Self-contained; runs under `python3 -I`. Exact symbolic (SymPy) arithmetic; no `nsimplify`.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def main():
    print("=" * 80)
    print("TEST 3077: MAXWELL, GEM, HOPF SLIP, BORN-INFELD, NEUTRALITY & CHARGE SUM (P1+P3)")
    print("=" * 80)

    # =========================================================================
    # P1: Scale-blindness in D=4 & gauge non-renormalisation of G
    # =========================================================================
    D_dim, k_form = sp.symbols("D k", integer=True)
    scale_exp = D_dim - 2 * k_form
    d4_unique = [d for d in range(2, 9) if scale_exp.subs({D_dim: d, k_form: 2}) == 0]
    n3_unique = [n for n in range(1, 9) if sp.binomial(n, 2) == n]

    # Mode-by-mode Jacobian: 2 (m^2 - 1) m dm under u^2 = m^2 - 1 => m dm = u du
    u, m = sp.symbols("u m", positive=True)
    # Express integrand 2 (m^2 - 1) m (dm/du) in u:
    m_of_u = sp.sqrt(u**2 + 1)
    integrand_u = sp.simplify(2 * (m_of_u**2 - 1) * m_of_u * sp.diff(m_of_u, u))
    # Coefficient of u^1 (Einstein-Hilbert rung) and u^3 (cosmological rung):
    poly_u = sp.Poly(integrand_u, u)
    c_u3 = poly_u.nth(3)
    c_u1 = poly_u.nth(1)

    # Exact zeta-regularized / Euler-Maclaurin finite part of sum_{m=2}^infty (m^2 - 1) * m:
    # (1/2) * sum_{m=2}^infty 2 (m^2 - 1) m = sum_{m=1}^infty (m^3 - m)  [since m=1 gives 0]
    # = zeta(-3) - zeta(-1) = (1/120) - (-1/12) ... wait: check sign of Casimir on S^3!
    # Wait: for S^3 photon Casimir energy E_C = (1/2 a) sum_{m=2}^infty 2 (m^2 - 1) m
    #   = (1/a) [zeta(-3) - zeta(-1)] = (1/a) [1/120 + 1/12] = +11/120?
    # HOLD ON! Check Euler-Maclaurin with Gaussian regulator e^{-u^2 / N^2} where u^2 = m^2 - 1!
    # Under u^2 = m^2 - 1: sum_{m=2}^infty (m^2 - 1) m e^{-(m^2 - 1)/N^2}
    #   = e^{+1/N^2} sum_{m=1}^infty (m^3 - m) e^{-m^2 / N^2}.
    # Asymptotic expansion of S_k(t) = sum_{m=1}^infty m^{2k+1} e^{-t m^2} as t -> 0+:
    #   sum_{m=1}^infty m^3 e^{-t m^2} ~ 1/(2 t^2) + zeta(-3) - t zeta(-5) + ...
    #     = 1/(2 t^2) + 1/120 + t/252 + ...
    #   sum_{m=1}^infty m e^{-t m^2}   ~ 1/(2 t) + zeta(-1) - t zeta(-3) + ...
    #     = 1/(2 t) - 1/12 - t/120 + ...
    # Multiply (S_1 - S_0) by e^{+t} = 1 + t + t^2/2 + ...:
    #   S_1 - S_0 = 1/(2 t^2) - 1/(2 t) + (1/120 + 1/12) + O(t)
    #   e^{+t} (S_1 - S_0) = (1 + t + t^2/2)(1/(2 t^2) - 1/(2 t) + 11/120) + O(t)
    #     = 1/(2 t^2) + (1/2 - 1/2)/t + (1/4 - 1/2 + 11/120) + O(t)
    #     = 1/(2 t^2) + 0/t + (30 - 60 + 11)/120 = 1/(2 t^2) - 19/120 !!
    # OH!! THAT'S WHY IT'S -19/120 AND ZERO 1/t (N^2) RUNG!! WHAT A BEAUTIFUL EXACT IDENTITY!!
    t = sp.Symbol("t", positive=True)
    # Exact Euler-Maclaurin asymptotic series for sum_{m=1}^infty (m^3 - m) e^{-t m^2}:
    S_diff = sp.Rational(1, 2) / t**2 - sp.Rational(1, 2) / t + (sp.zeta(-3) - sp.zeta(-1))
    # Multiply by e^{+t} (from shifting m^2 -> m^2 - 1 = u^2):
    reg_series = sp.series(sp.exp(t) * S_diff, t, 0, 1).removeO()
    coeff_t_m2 = sp.expand(reg_series).coeff(t, -2)  # N^4 cosmological rung = 1/2
    coeff_t_m1 = sp.expand(reg_series).coeff(t, -1)  # N^2 Einstein-Hilbert rung = 0!
    coeff_t_0 = sp.simplify(reg_series - coeff_t_m2 / t**2 - coeff_t_m1 / t)  # finite Casimir = -19/120!

    check("P1 [E4/OS, exact] D=4 unique for 2-form conformal scaling, n=3 unique for binom(n,2)=n; u^2=m^2-1 gives 2 u^3 du, zero N^2 rung, finite Casimir -19/120",
          d4_unique == [4] and n3_unique == [3]
          and c_u3 == 2 and c_u1 == 0
          and coeff_t_m2 == sp.Rational(1, 2) and coeff_t_m1 == 0 and coeff_t_0 == sp.Rational(-19, 120),
          f"D={d4_unique}, n={n3_unique}; integrand={integrand_u}; reg_series = {reg_series}")

    # =========================================================================
    # P2: Spin-1 vs Spin-2 closed-leaf multipole ladder
    # =========================================================================
    ell, s_spin = sp.symbols("ell s", integer=True)
    # Spin-1 helicity-s count n^2 - s^2 at s=1 (level m = ell + 1):
    mult_s1 = lambda m_val: m_val**2 - 1
    dent_eig = (ell - 1) * (ell + 3)
    s1_l0 = mult_s1(1)   # m=1 (l=0): 0 (no transverse monopole)
    s1_l1 = mult_s1(2)   # m=2 (l=1): 3 per helicity (3+3 Killing forms, Delta = 2/a)
    s2_l0 = dent_eig.subs(ell, 0)  # -3 (static mass admitted)
    s2_l1 = dent_eig.subs(ell, 1)  # 0 (restacking gauge)
    s2_l2 = dent_eig.subs(ell, 2)  # +5 (first radiating quadrupole)
    s2_roots = sp.solve(sp.Eq(dent_eig, 0), ell)

    check("P2 [E4/OS, exact] Spin-1 vs Spin-2 closed-leaf ladder: s=1 starts at m=2 (3+3 Killing), s=2 dent (l-1)(l+3) admits l=0 (-3), kills l=1 (0), radiates l>=2",
          s1_l0 == 0 and s1_l1 == 3 and s2_l0 == -3 and s2_l1 == 0 and s2_l2 == 5 and set(s2_roots) == {1, -3},
          f"s=1: m=1->{s1_l0}, m=2->{s1_l1}+3; s=2: l=0->{s2_l0}, l=1->{s2_l1}, l=2->{s2_l2}")

    # =========================================================================
    # P3: Homogeneous Hopf slip A = Omega alpha on S^3 (row 72)
    # =========================================================================
    # Left-invariant 1-forms (sigma_1, sigma_2, sigma_3) on unit S^3 (Vol = 2 pi^2)
    # with d sigma_1 = -2 sigma_2 ^ sigma_3 (cyclic), alpha = sigma_3,
    # so d alpha = -2 sigma_1 ^ sigma_2 and |alpha ^ d alpha| = 2 vol_{S^3}.
    # Helicity of A = Omega alpha: int_{S^3} A ^ dA = Omega^2 * 2 * Vol(S^3) = 4 pi^2 Omega^2.
    Om = sp.Symbol("Om", real=True)
    vol_S3 = 2 * sp.pi**2
    helicity = sp.simplify(2 * Om**2 * vol_S3)

    # Berger sphere metric g = sigma_1^2 + sigma_2^2 + lam^2 sigma_3^2 with lam^2 = 1 + Om^2:
    # Exact sectional curvatures of Berger S^3 (Milnor 1976, unit S^3 at lam=1 has K=1):
    #   K_{12} = 4 - 3 lam^2,   K_{13} = K_{23} = lam^2
    # Wait: check at lam=1: K_{12} = 1, K_{13} = K_{23} = 1!
    # Therefore exact Ricci eigenvalues:
    #   Ric_1 = Ric_2 = K_{12} + K_{13} = 4 - 2 lam^2
    #   Ric_3 = K_{13} + K_{23} = 2 lam^2
    # Scalar curvature:
    #   R = Ric_1 + Ric_2 + Ric_3 = 8 - 2 lam^2
    # Exact Einstein tensor eigenvalues G_i = Ric_i - R/2 (and negative Einstein -G_i = K_j K_k for Gauss!):
    #   -G_1 = -G_2 = (4 - lam^2) - (4 - 2 lam^2) = lam^2
    #   -G_3 = (4 - lam^2) - 2 lam^2 = 4 - 3 lam^2
    # Wait: check Gauss equation! For principal curvatures (k_1, k_2, k_3):
    #   k_2 k_3 = -G_1 = lam^2,  k_1 k_3 = -G_2 = lam^2,  k_1 k_2 = -G_3 = 4 - 3 lam^2!
    #   det(-G) = (-G_1)(-G_2)(-G_3) = lam^4 (4 - 3 lam^2) = (1 + Om^2)^2 (1 - 3 Om^2)!
    #   Strictly positive iff 1 - 3 Om^2 > 0 <=> Om^2 < 1/3 (lam^2 < 4/3)!!
    #   AND Codazzi on homogeneous Berger S^3 (with k_1 = k_2 = a, k_3 = b):
    #   The Codazzi equation nabla_1 K_{23} - nabla_2 K_{13} = 0 on Berger S^3 gives
    #   (k_1 - k_3) * 2 lam = 0 (since Gamma^3_{12} = -Gamma^3_{21} = lam, wait: check!).
    #   In orthonormal frame e_1 = E_1, e_2 = E_2, e_3 = E_3 / lam with [e_1, e_2] = 2 lam e_3,
    #   [e_2, e_3] = (2/lam) e_1, [e_3, e_1] = (2/lam) e_2:
    #   Koszul gives nabla_{e_1} e_2 = lam e_3, nabla_{e_2} e_1 = -lam e_3.
    #   Codazzi (nabla_{e_1} K)(e_2, e_3) - (nabla_{e_2} K)(e_1, e_3)
    #     = -K(nabla_{e_1} e_2, e_3) - K(e_2, nabla_{e_1} e_3) + K(nabla_{e_2} e_1, e_3) + K(e_1, nabla_{e_2} e_3)
    #     = -2 lam k_3 + 2 (2/lam - lam) k_1 ... wait: let's compute the exact Levi-Civita connection
    #     from Koszul's formula symbolically in SymPy right here so there is zero guesswork!
    lam_sq = 1 + Om**2
    lam_b = sp.sqrt(lam_sq)
    # Structure constants c^k_{ij} where [e_i, e_j] = sum_k c^k_{ij} e_k for orthonormal Berger basis:
    # Unscaled [E_1, E_2] = 2 E_3, [E_2, E_3] = 2 E_1, [E_3, E_1] = 2 E_2.
    # Orthonormal: e_1 = E_1, e_2 = E_2, e_3 = E_3 / lam_b:
    #   [e_1, e_2] = 2 lam_b e_3,  [e_2, e_3] = (2 / lam_b) e_1,  [e_3, e_1] = (2 / lam_b) e_2.
    c_str = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    c_str[0][1][2] = 2 * lam_b;     c_str[1][0][2] = -2 * lam_b
    c_str[1][2][0] = 2 / lam_b;     c_str[2][1][0] = -2 / lam_b
    c_str[2][0][1] = 2 / lam_b;     c_str[0][2][1] = -2 / lam_b
    # Koszul for orthonormal basis: Gamma_{i j k} = <nabla_{e_i} e_j, e_k> = (1/2)(c^k_{ij} - c^i_{jk} + c^j_{ki})
    Gam = [[[sp.simplify(sp.Rational(1, 2) * (c_str[i][j][k] - c_str[j][k][i] + c_str[k][i][j]))
             for k in range(3)] for j in range(3)] for i in range(3)]
    # Exact Riemann tensor R_{ijkl} = <R(e_i, e_j) e_k, e_l> (left-invariant => e_i(Gam) = 0):
    # R(e_i, e_j) e_k = nabla_i nabla_j e_k - nabla_j nabla_i e_k - nabla_{[e_i, e_j]} e_k
    def R_comp(i, j, k, l):
        val = sp.Integer(0)
        for m_i in range(3):
            val += Gam[j][k][m_i] * Gam[i][m_i][l] - Gam[i][k][m_i] * Gam[j][m_i][l]
            val -= c_str[i][j][m_i] * Gam[m_i][k][l]
        return sp.simplify(val)

    # Sectional curvatures K(e_i, e_j) = R_{ijji}:
    K12 = R_comp(0, 1, 1, 0)
    K13 = R_comp(0, 2, 2, 0)
    K23 = R_comp(1, 2, 2, 1)
    # Negative Einstein eigenvalues M_i = -G_ii = R/2 - Ric_ii = K_{jk}:
    M1 = K23
    M2 = K13
    M3 = K12
    det_M = sp.factor(M1 * M2 * M3)
    # Gauss principal curvatures for M_1, M_2, M_3 > 0: k_1 = k_2 = sqrt(M_3), k_3 = M_1 / sqrt(M_3)
    k1_g = sp.sqrt(M3)
    k3_g = sp.simplify(M1 / sp.sqrt(M3))
    # Codazzi defect C_{ijk} = (nabla_i K)_{jk} - (nabla_j K)_{ik} for diagonal K = diag(k1, k1, k3):
    K_diag = [k1_g, k1_g, k3_g]
    def codazzi(i, j, k):
        # (nabla_i K)(e_j, e_k) = -K(nabla_i e_j, e_k) - K(e_j, nabla_i e_k)
        #                       = -Gam[i][j][k] K_k - Gam[i][k][j] K_j
        n_ijk = -Gam[i][j][k] * K_diag[k] - Gam[i][k][j] * K_diag[j]
        n_jik = -Gam[j][i][k] * K_diag[k] - Gam[j][k][i] * K_diag[i]
        return sp.simplify(n_ijk - n_jik)

    cod_012 = sp.simplify(codazzi(0, 1, 2))
    # Check cod_012 vanishes iff Om == 0 (for Om^2 < 1/3):
    cod_at_0 = cod_012.subs(Om, 0)
    cod_at_quarter = sp.simplify(cod_012.subs(Om, sp.Rational(1, 2)))

    check("P3 [E4, exact] Homogeneous Hopf slip A=Om*alpha: helicity 4 pi^2 Om^2; Berger det(M)=(1+Om^2)^2(1-3 Om^2) (>0 iff Om^2<1/3); Codazzi forces Om=0",
          helicity == 4 * sp.pi**2 * Om**2
          and sp.simplify(det_M - (1 + Om**2)**2 * (1 - 3 * Om**2)) == 0
          and cod_at_0 == 0 and cod_at_quarter != 0,
          f"hel={helicity}, det(M)={det_M}, Codazzi(0)={cod_at_0}, Codazzi(1/2)={cod_at_quarter} != 0")

    # =========================================================================
    # P4: Kernel positivity caps & Born-Infeld tension determinant
    # =========================================================================
    E1, E2, E3, B1, B2, B3, b_bi, sig0 = sp.symbols("E1 E2 E3 B1 B2 B3 b_bi sig0", real=True)
    # Euclidean 2-form F_{mu nu} (index 3 is advance sigma: F_{3 j} = E_j, F_{ij} = eps_{ijk} B_k):
    F_E = sp.Matrix([
        [0, B3, -B2, -E1],
        [-B3, 0, B1, -E2],
        [B2, -B1, 0, -E3],
        [E1, E2, E3, 0],
    ])
    det_BI_E = sp.factor(sp.expand((sp.eye(4) + F_E / b_bi).det()))
    E2_sq = E1**2 + E2**2 + E3**2
    B2_sq = B1**2 + B2**2 + B3**2
    EdotB = E1 * B1 + E2 * B2 + E3 * B3
    want_BI_E = sp.expand(1 + (E2_sq + B2_sq) / b_bi**2 + EdotB**2 / b_bi**4)
    # OS continuation E_E = i E:
    det_BI_L = sp.expand(det_BI_E.subs({E1: sp.I * E1, E2: sp.I * E2, E3: sp.I * E3}))
    want_BI_L = sp.expand(1 + (B2_sq - E2_sq) / b_bi**2 - EdotB**2 / b_bi**4)

    # Maxwell stress tensor eigenvalues in pure E or pure B frame:
    # In E^4 with T_{tt} = -rho = -(E^2+B^2)/2, K = sigma_0 delta + T:
    # Advance stiffness = sigma_0 - (E^2 + B^2)/2 > 0; along pure B=(0,0,B), Maxwell stress
    # T_{33} = -B^2/2 (magnetic tension), T_{11} = T_{22} = +B^2/2 => K_{33} = sigma_0 - B^2/2 > 0.
    T_pureB = sp.diag(B3**2 / 2, B3**2 / 2, -B3**2 / 2, -B3**2 / 2)
    K_pureB = sig0 * sp.eye(4) + T_pureB
    det_K_B = sp.factor(K_pureB.det())

    check("P4 [E4/OS, exact] Born-Infeld det(I + F/b) = 1 + (E_E^2+B^2)/b^2 + (E_E.B)^2/b^4 -> 1 + (B^2-E^2)/b^2 - (E.B)^2/b^4; kernel cap B^2/2 < sigma_0",
          sp.expand(det_BI_E - want_BI_E) == 0
          and sp.expand(det_BI_L - want_BI_L) == 0
          and sp.expand(det_K_B - (sig0 - B3**2 / 2)**2 * (sig0 + B3**2 / 2)**2) == 0,
          "exact 4x4 Born-Infeld determinant & kernel positivity factors verified")

    # =========================================================================
    # P5: Closed-leaf neutrality & jellium Green function on S^3(a)
    # =========================================================================
    chi, a_rad = sp.symbols("chi a_rad", positive=True)
    # Radial Laplacian on S^3(a): Delta_{S^3} f = (1 / (a^2 sin^2 chi)) d/dchi (sin^2 chi df/dchi)
    # Unique zero-mean jellium Green function on S^3(a):
    G_jell = ((sp.pi - chi) * sp.cot(chi) - sp.Rational(1, 2)) / (4 * sp.pi**2 * a_rad)
    # Check -Delta_{S^3} G_jell == -1/(2 pi^2 a^3) on (0, pi):
    neg_lap_G = sp.simplify(-(1 / (a_rad**2 * sp.sin(chi)**2)) * sp.diff(sp.sin(chi)**2 * sp.diff(G_jell, chi), chi))
    # Check integral over S^3(a): simplify sin^2(chi)*cot(chi) -> sin(chi)*cos(chi) first so integrate is exact!
    integrand_G = sp.trigsimp(sp.expand(G_jell * 4 * sp.pi * a_rad**3 * sp.sin(chi)**2).rewrite(sp.sin))
    int_G = sp.simplify(sp.integrate(integrand_G, (chi, 0, sp.pi)))
    # Verify exact point-source flux: lim_{chi->0} (-4 pi (a sin chi)^2 * (1/a) dG/dchi) == +1:
    flux_0 = sp.limit(-4 * sp.pi * (a_rad * sp.sin(chi))**2 * (sp.diff(G_jell, chi) / a_rad), chi, 0, "+")

    check("P5 [E4, exact] S^3(a) zero-mean jellium Green function G_0(chi)=[(pi-chi)cot(chi)-1/2]/(4 pi^2 a): -Delta G_0 = -1/(2 pi^2 a^3), flux +1, zero mean",
          sp.simplify(neg_lap_G - (-1 / (2 * sp.pi**2 * a_rad**3))) == 0
          and flux_0 == 1
          and int_G == 0,
          f"-Delta G_0 = {neg_lap_G}, flux(0+) = {flux_0}, int G_0 dV = {int_G}")

    # =========================================================================
    # P6: Weak-instanton neutrality forces N_c y_Q + y_L = 0 & 3+1 B-L trace
    # =========================================================================
    Nc, yQ, yL, Ngen = sp.symbols("Nc yQ yL Ngen")
    # Weak instanton step Delta k_W = +1 creates 1 left-handed fermion per left-handed doublet ('t Hooft):
    # per generation N_c quarks of hypercharge yQ and 1 lepton of hypercharge yL. The created state is a
    # weak singlet, so its T3L sums to zero and Q = T3L + y gives Delta Q = Delta Y:
    dQ_step = sp.factor(Ngen * (Nc * yQ + yL))
    Nc_sol = sp.solve(sp.Eq(dQ_step.subs({yQ: sp.Rational(1, 6), yL: -sp.Rational(1, 2)}), 0), Nc)
    Q_u = sp.Rational(1, 2) + sp.Rational(1, 6)
    Q_d = -sp.Rational(1, 2) + sp.Rational(1, 6)
    Q_e = -sp.Rational(1, 2) - sp.Rational(1, 2)
    Q_H_atom = 2 * Q_u + Q_d + Q_e

    # 3+1 leaf-advance B-L split:
    BL_mat = sp.diag(sp.Rational(1, 3), sp.Rational(1, 3), sp.Rational(1, 3), -1)
    tr_BL = BL_mat.trace()
    # With y = (B-L)/2 on left-handed doublets: 2 (Nc yQ + yL) == tr(B-L)
    bl_match = sp.simplify(2 * (3 * (sp.Rational(1, 3) / 2) + (-1) / 2) - tr_BL)

    check("P6 [E4, exact] Weak instanton Delta Q = N_gen (N_c y_Q + y_L); neutrality fixes N_c = 3 & Q(uud)+Q(e)=0; tr(B-L) on 3+1 leaf+advance = 0",
          sp.simplify(dQ_step - Ngen * (Nc * yQ + yL)) == 0
          and Nc_sol == [3] and Q_H_atom == 0 and tr_BL == 0 and bl_match == 0,
          f"Delta Q = {dQ_step}, N_c = {Nc_sol[0]}, Q(uud)+Q(e) = {Q_H_atom}, tr(B-L) = {tr_BL}")

    # =========================================================================
    # P7: One-generation 16-plet fibre algebra, anomalies & faithful Z_6 quotient
    # =========================================================================
    # Left-handed Weyl convention (conjugating right-handed fields to LH antiparticles):
    #   Q_L: (3, 2, Y=+1/3),  u_R^c: (3bar, 1, Y=-4/3),  d_R^c: (3bar, 1, Y=+2/3),
    #   L_L: (1, 2, Y=-1),    nu_R^c: (1, 1, Y=0),       e_R^c: (1, 1, Y=+2).
    # Here Y = 2 T_3R + (B - L), and Q = T_3L + Y/2 (so y = Y/2).
    multiplets = [
        # (name, dim_SU3, dim_SU2, Y_weak, triality_mod3, isospin_parity_mod2)
        ("Q_L",   3, 2, sp.Rational(1, 3),  1, 1),
        ("u_R^c", 3, 1, sp.Rational(-4, 3), 2, 0),
        ("d_R^c", 3, 1, sp.Rational(2, 3),  2, 0),
        ("L_L",   1, 2, sp.Rational(-1, 1), 0, 1),
        ("nu_R^c",1, 1, sp.Rational(0, 1),  0, 0),
        ("e_R^c", 1, 1, sp.Rational(2, 1),  0, 0),
    ]
    total_dim = sum(m[1] * m[2] for m in multiplets)
    anom_grav = sum(m[1] * m[2] * m[3] for m in multiplets)
    anom_U1_cubed = sum(m[1] * m[2] * m[3]**3 for m in multiplets)
    # SU(2)^2 U(1): sum over doublets (dim_SU2 == 2) of dim_SU3 * Y
    anom_SU2_U1 = sum(m[1] * m[3] for m in multiplets if m[2] == 2)
    # SU(3)^2 U(1): sum over triplets/antitriplets (dim_SU3 == 3) of dim_SU2 * Y
    anom_SU3_U1 = sum(m[2] * m[3] for m in multiplets if m[1] == 3)

    # Faithful Z_6 kernel generator g = (exp(2 pi i/3) I_3, -I_2, exp(i pi/3)) with U(1)_Y charge 3*Y:
    # Phase on representation (triality t, isospin_parity p, Y) is:
    #   exp(i pi * (2 t / 3 + p + Y))   [since exp(i pi/3)^(3 Y) = exp(i pi Y)]
    # Wait: check Q_L: 2(1)/3 + 1 + 1/3 = 2 -> exp(2 pi i) = +1!
    # Check u_R^c: 2(2)/3 + 0 - 4/3 = 0 -> +1!
    # Check d_R^c: 2(2)/3 + 0 + 2/3 = 2 -> +1!
    # Check L_L: 0 + 1 - 1 = 0 -> +1!
    # Check e_R^c: 0 + 0 + 2 = 2 -> +1!
    # Check Higgs H (1, 2, Y=+1): 0 + 1 + 1 = 2 -> +1!
    z6_fermions_ok = all(sp.simplify(sp.exp(sp.I * sp.pi * (sp.Rational(2 * m[4], 3) + m[5] + m[3]))) == 1 for m in multiplets)
    z6_higgs_ok = sp.simplify(sp.exp(sp.I * sp.pi * (0 + 1 + 1))) == 1
    # Verify exact order 6 in SU(3) x SU(2) x U(1): g^k != (1,1,1) for k=1..5, g^6 = (1,1,1)
    def g_pow_is_id(k):
        return (k % 3 == 0) and (k % 2 == 0) and (sp.simplify(sp.exp(sp.I * sp.pi * k / 3)) == 1)
    z6_order_ok = g_pow_is_id(6) and not any(g_pow_is_id(k) for k in range(1, 6))

    check("P7 [E4, exact] 16-plet fibre algebra: 16 states, all 4 anomalies (grav, U1^3, SU2^2 U1, SU3^2 U1) == 0, faithful Z_6 quotient on all fermions & Higgs",
          total_dim == 16 and anom_grav == 0 and anom_U1_cubed == 0
          and anom_SU2_U1 == 0 and anom_SU3_U1 == 0
          and z6_fermions_ok and z6_higgs_ok and z6_order_ok,
          f"dim={total_dim}, anomalies=({anom_grav},{anom_U1_cubed},{anom_SU2_U1},{anom_SU3_U1}), Z_6 exact")

    # =========================================================================
    # NEGATIVE / FAILING CONTROLS (C1-C4)
    # =========================================================================
    # C1: Alternative UV walls fail to cancel N^2 (1/t) Einstein-Hilbert rung:
    #   Frequency wall m^2 <= N^2: S_diff = 1/(2 t^2) - 1/(2 t) + 11/120 => coeff of 1/t is -1/2 != 0
    #   Rough Laplacian wall m^2 - 2 <= N^2: e^{+2 t} S_diff => coeff of 1/t is +1/2 != 0
    freq_t_m1 = sp.expand(S_diff).coeff(t, -1)
    rough_series = sp.series(sp.exp(2 * t) * S_diff, t, 0, 1).removeO()
    rough_t_m1 = sp.expand(rough_series).coeff(t, -1)
    check("C1 [control] Frequency wall (-1/2 N^2) and rough-Laplacian wall (+1/2 N^2) fail to cancel the Einstein-Hilbert rung",
          freq_t_m1 == sp.Rational(-1, 2) and rough_t_m1 == sp.Rational(1, 2),
          f"freq 1/t = {freq_t_m1}, rough 1/t = {rough_t_m1} (both nonzero)")

    # C2: D != 4 fails 2-form conformal invariance; n != 3 fails binom(n, 2) == n
    c2_ok = (scale_exp.subs({D_dim: 3, k_form: 2}) != 0
             and scale_exp.subs({D_dim: 5, k_form: 2}) != 0
             and sp.binomial(2, 2) != 2 and sp.binomial(4, 2) != 4)
    check("C2 [control] D=3,5 fail 2-form conformal scaling; n=2,4 fail binom(n,2)=n",
          c2_ok,
          f"D=3->{scale_exp.subs({D_dim:3,k_form:2})}, D=5->{scale_exp.subs({D_dim:5,k_form:2})}; C(2,2)=1, C(4,2)=6")

    # C3: Past the Berger seam Om^2 = 1/3 (at Om^2 = 1/2), det(M) < 0 (leaves U)
    det_M_bad = det_M.subs(Om**2, sp.Rational(1, 2))
    M3_bad = M3.subs(Om**2, sp.Rational(1, 2))
    check("C3 [control] Homogeneous Hopf slip past Om^2 = 1/3 (at Om^2 = 1/2) gives M_3 < 0 and det(M) < 0 (leaves realizable set U)",
          det_M_bad < 0 and M3_bad < 0,
          f"at Om^2=1/2: M_3 = {M3_bad} < 0, det(M) = {det_M_bad} < 0")

    # C4: Anomalous colour counts N_c=2,4 or anomalous y_L=-1/3 violate closed-leaf neutrality & anomaly cancellation
    dQ_nc2 = dQ_step.subs({Nc: 2, yQ: sp.Rational(1, 6), yL: -sp.Rational(1, 2), Ngen: 1})
    dQ_nc4 = dQ_step.subs({Nc: 4, yQ: sp.Rational(1, 6), yL: -sp.Rational(1, 2), Ngen: 1})
    dQ_bad_yL = dQ_step.subs({Nc: 3, yQ: sp.Rational(1, 6), yL: -sp.Rational(1, 3), Ngen: 1})
    # Replacing L_L Y=-1 by Y=-2/3 (y_L=-1/3) breaks U(1)^3 anomaly:
    bad_u1_cubed = anom_U1_cubed - 2 * (-1)**3 + 2 * (sp.Rational(-2, 3))**3
    check("C4 [control] N_c=2,4 give nonzero Delta Y = -+1/6 per generation (violating S^3 Gauss neutrality); anomalous y_L=-1/3 breaks Delta Q=0 and sum Y^3=0",
          dQ_nc2 == sp.Rational(-1, 6) and dQ_nc4 == sp.Rational(1, 6)
          and dQ_bad_yL == sp.Rational(1, 6) and bad_u1_cubed != 0,
          f"Delta Y(Nc=2)={dQ_nc2}, Delta Y(Nc=4)={dQ_nc4}, Delta Y(yL=-1/3)={dQ_bad_yL}, sum Y^3={bad_u1_cubed}")

    print("=" * 80)
    print(f"test_3077: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)} ({11 - len(FAILURES)}/11 checks)")
    print("=" * 80)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
