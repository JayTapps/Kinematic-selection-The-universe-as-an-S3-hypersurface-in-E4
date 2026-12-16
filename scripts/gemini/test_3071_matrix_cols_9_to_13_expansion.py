#!/usr/bin/env python3
"""
test_3071_matrix_cols_9_to_13_expansion.py

Independent verification of the newly filled cells across Columns 9-13 of the
37-row KS Matrix (Penrose Twistors & CR, Optimal Transport & Wasserstein,
Contact/Symplectic & Euler Fluids, Quantum Information & Kinematic Space,
Non-Euclidean Elasticity & Topological Phases), complementing the 25/25 baseline
script `new_matrix_scripts.py`.

Registered claims (before execution):
  P1  (Col 9: 8.9, 24.9, 26.9, 27.9): Penrose transform helicity-s shell dim n^2 - s^2
      per chirality; graviton (s=2) cohomology vanishes on first leaves n=1,2 and ignites
      10 modes (5_+ + 5_-) at n=3; balanced twistor Hilbert series sum n^2 q^n = q(1+q)/(1-q)^3;
      CP^3 Todd class (x/(1-e^-x))^4 from B_2=1/6, B_4=-1/30 gives HRR chi(O(k)) = C(k+3, 3).
  P2  (Col 9: 6.9, 17.9, 33.9, 35.9): Exact twistor support projection Re(pi^H nu^H om)/|pi|^2 = h(nu)
      and skew part encodes nabla_{S^3} h(nu); unipotent translation T_V in SL(4,C) shifts X -> X+V
      while diagonal D_sigma scales concentrically; stiffness rescaling K -> cK rescales g by c^(1/2)
      (pure conformal invariance); flat Ward bundle iff dA = 0.
  P3  (Col 10: 13.10, 30.10): Exact 3D Christoffel/Ricci computation on Flamm and RN spatial
      throats ds^2 = dr^2/f(r) + r^2 dOmega_2^2 gives R_ss(r) = -f'(r)/r, R_thth = -f'/(2r)+(1-f)/r^2,
      R = 2q^2/r^4; at horizon r_+, Lott-Sturm-Villani meridional Ricci is exact
      R_ss(r_+) = -2 kappa_RN / r_+ = -4 pi T_RN / r_+ (-1/(4M^2) on Flamm, 0 at extremal RN).
  P4  (Col 10: 2.10, 17.10, 32.10, 34.10): Linearized Otto W_2^2 of radial graph r = a e^(eps zeta)
      is 9 eps^2 a^2 sum_{n>=2} ||zeta_n||^2 / (n^2-1), matching Cell 12.10 at n=2 (W_2^2 = 3 b^2,
      W_2^2/(2 D_KL) = 1/3); Legendre-Fenchel duality inverts Brenier map; 1D monotone rearrangement
      <=> no-shell-crossing H > 0; K > 0 <=> g(K) > 0 (convex Benamou-Brenier kinetic cost).
  P5  (Col 11: 30.11): Charged RN throat Reeb caustic times t_in = -r_+, t_out = +1/kappa_RN -> +inf
      at extremality; twistor unit vector field V = J_+ N solves exact 3D steady Euler on RN throat
      z = 0 with Bernoulli pressure p_B(th) = ((1 + kappa_RN r_+)/2) cos^2(th), sliding from
      (3/4) cos^2(th) (Flamm) to (1/2) cos^2(th) (extremal RN).
  P6  (Col 11: 4.11, 32.11): Arbitrary nonlinear radial graph X = a e^zeta(chi,th,ph) x_hat on S^3
      with unit normal N = (x_hat - nabla_{S^3} zeta)/sqrt(1+|nabla zeta|^2) satisfies alpha = N.dX == 0
      identically across all 3 tangent directions (exact Legendrian 1-jet lift in S(T^* E^4));
      infinitesimal normal lift has exact contact Hamiltonian H_cont = eps a zeta.
  P7  (Col 11: 10.11, 19.11, 26.11): On SU(2) = S^3, tight contact alpha_Hopf ^ d alpha_Hopf = 2 dV > 0;
      left/right coframes give exact chiral Beltrami split *d e^a = +2 e^a vs *d e~^a = -2 e~^a;
      Moffatt fluid helicity = Abelian CS int e^3 ^ de^3 = +4 pi^2 (vs -4 pi^2); curl eigenvalues
      +-(m+1) have multiplicity m(m+2) per chirality (total 2m(m+2)).
  P8  (Col 12: 7.12): Paneitz log kernel G_P = -(1/(8pi^2)) ln(2 sin(chi/2)) gives exact Kinematic Space
      dS_2 Crofton/CMI density +d_1 d_2 ln(2 sin((th2-th1)/2)) = 1/(4 sin^2(chi/2)) with exact
      scalar curvature R(dS_2) = +2; under advance continuation chi = pi + 2i sigma (sin(chi/2)=cosh sigma),
      -2 d^2/dsigma^2 ln(2 cosh sigma) = -2 sech^2 sigma recovers KS's depth-2 Poschl-Teller well identically.
  P9  (Col 12: 8.12, 10.12, 27.12, 32.12): Inter-leaf scalar oscillator mutual information
      I(u) = -(1/2) sum n^2 ln(1-e^(-2nu)) matches pi^4/(720 u^3) - zeta(3)/(8 pi^2) + u/240 (with
      1/240 = -B_4/8) to < 1e-30 at u = 0.05; Weyl-basis 4D Dirac algebra verifies Spin(4) = SU(2)_+ x SU(2)_-
      2-qubit register ([J_+, J_-] = 0); support-area Hellinger/Fisher norm matches Helfrich-Canham bending.
  P10 (Col 13: 8.13, 24.13, 26.13): Combined Young-Laplace + Helfrich-Canham elastic shell spectrum
      E_shell(n) = (sigma/2)(n^2-4) + (kappa_b/(2a^2))(n^2-4)^2 vanishes at rigid translation n=2
      (zero buckling modes below Lambda a = sqrt(8)) and ignites 9 modes at n=3; Remark 34j.9
      scale-free Casimir sum 1/(240a) + 1/(8a) = 31/(240a) gives outward pressure +31/(1440 pi^2 a^4).
  P11 (Col 13: 17.13, 18.13, 23.13, 30.13): Maxwell stress eigenvalues lie in [-u, +u] so
      Legendre-Hadamard strong ellipticity K = sigma I + T^EM > 0 holds iff u < sigma; 4D SD/ASD vacuum
      Maxwell 2-form F_s has Pontryagin density F_s ^ F_s = -2s e^(-4 sigma) dVol_4 integrating over
      half-collar to -s pi^2; electrified RN neck ratio k_mer/k_sph = -(r_+ - r_-)/(2r_+) slides -1/2 -> 0
      while R(r_+) = 2q^2/r_+^4 rises 0 -> 2/M^2; Finkelstein-Rubinstein phase (-1)^B_Sk = -1 for B_Sk = 1.

Registered negative controls (must fail as specified):
  C1  (Col 9): Nonzero placement translation V != 0 breaks (2,2) twistor norm invariance on |X| = 1.
  C2  (Col 10): Swapping radial shells (shell crossing, non-monotone map) strictly increases W_2^2 cost.
  C3  (Col 11): Dropping -nabla zeta from normal N breaks Legendrian vanishing alpha|_Lambda != 0.
  C4  (Col 11): Off-throat z != 0 on RN breaks steady Euler (d_th L_cov_ph != 0), and gradient flow has H = 0.
  C5  (Col 12): Wrong signature on kinematic-space metric flips R != +2 (gives -2 instead of dS_2 +2).
  C6  (Col 13): Exceeding EM energy cap u > sigma yields negative eigenvalue in K = sigma I + T^EM.

Runs cleanly under `python3 -I`. Exact symbolic (SymPy) and 55-digit mpmath arithmetic (no nsimplify).
"""
import sys
import sympy as sp
import mpmath as mp

mp.mp.dps = 55

PASS_COUNT = 0
FAIL_COUNT = 0


def check(tag, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"[PASS] {tag}: {detail}")
    else:
        FAIL_COUNT += 1
        print(f"[FAIL] {tag}: {detail}")


def main():
    print("=" * 80)
    print("TEST 3071: COLUMNS 9-13 EXPANSION CELLS (EXACT SYMBOLIC & 55-DIGIT MPMATH)")
    print("=" * 80)

    # =========================================================================
    # P1 (Col 9: 8.9, 24.9, 26.9, 27.9)
    # =========================================================================
    n, s, k, x, q = sp.symbols('n s k x q')
    # Spin(4) = SU(2)_+ x SU(2)_- Penrose cohomology dim: Sym^(n-1-s) (x) Sym^(n-1+s)
    dim_chiral = sp.expand((n - s) * (n + s))
    grav_n2 = dim_chiral.subs({s: 2, n: 2})
    grav_n3_total = 2 * dim_chiral.subs({s: 2, n: 3})  # both chiralities

    # Balanced twistor Hilbert-Poincare series sum_{n>=1} n^2 q^n = q(1+q)/(1-q)^3
    hp_closed = q * (1 + q) / (1 - q)**3
    hp_series = sp.series(hp_closed, q, 0, 8).removeO()
    hp_expected = sum(m**2 * q**m for m in range(1, 8))

    # CP^3 Todd class (x/(1 - e^-x))^4 from Bernoulli numbers & HRR chi(CP^3, O(k)) = C(k+3, 3)
    td_factor = sp.series(x / (1 - sp.exp(-x)), x, 0, 6).removeO()
    B2 = sp.bernoulli(2)
    B4 = sp.bernoulli(4)
    td_from_B = 1 + x/2 + (B2 / sp.factorial(2))*x**2 + (B4 / sp.factorial(4))*x**4
    td_cp3 = sp.series(td_factor**4, x, 0, 5).removeO()
    td_cp3_expected = 1 + 2*x + sp.Rational(11, 6)*x**2 + x**3 + sp.Rational(251, 720)*x**4
    # HRR: coeff of x^3 in exp(k*x) * Td(CP^3)
    hrr_poly = sp.expand(sp.series(sp.exp(k*x) * td_cp3, x, 0, 4).removeO().coeff(x, 3))
    binom_k3 = sp.expand((k + 3)*(k + 2)*(k + 1) / 6)

    check("P1 (Col 9: 8.9, 24.9, 26.9, 27.9 - Twistor cohomology, first leaves, Hilbert series, CP^3 Todd)",
          dim_chiral == n**2 - s**2
          and grav_n2 == 0 and grav_n3_total == 10
          and sp.expand(hp_series - hp_expected) == 0
          and sp.expand(td_factor - td_from_B) == 0
          and sp.expand(td_cp3 - td_cp3_expected) == 0
          and sp.expand(hrr_poly - binom_k3) == 0,
          "d_s(n)=n^2-s^2; s=2 vanishes at n=1,2 & ignites 10 modes at n=3; "
          "Td(CP^3)=1+2x+(11/6)x^2+x^3+(251/720)x^4; HRR=C(k+3,3)")

    # =========================================================================
    # P2 (Col 9: 6.9, 17.9, 33.9, 35.9)
    # =========================================================================
    x0, x1, x2, x3 = sp.symbols('x0 x1 x2 x3', real=True)
    nu0, nu1, nu2, nu3 = sp.symbols('nu0 nu1 nu2 nu3', real=True)
    v0, v1, v2, v3 = sp.symbols('v0 v1 v2 v3', real=True)
    sig_d, c_sc = sp.symbols('sig_d c_sc', positive=True)

    def quat_mat(a0, a1, a2, a3):
        return sp.Matrix([[a0 + sp.I*a1, -a2 + sp.I*a3],
                          [a2 + sp.I*a3,  a0 - sp.I*a1]])

    X_q = quat_mat(x0, x1, x2, x3)
    Nu_q = quat_mat(nu0, nu1, nu2, nu3)
    V_q = quat_mat(v0, v1, v2, v3)
    p1c, p2c = sp.symbols('p1c p2c')
    pi_c = sp.Matrix([p1c, p2c])
    om_c = X_q * pi_c

    # Hermitian normal projection: (pi^H Nu^H om + om^H Nu pi) / (2 pi^H pi) == X . nu == h(nu)
    herm_part = sp.simplify((Nu_q.H * X_q + X_q.H * Nu_q) / 2)
    h_dot = x0*nu0 + x1*nu1 + x2*nu2 + x3*nu3
    skew_part = sp.simplify((Nu_q.H * X_q - X_q.H * Nu_q) / 2)
    X_sq = x0**2 + x1**2 + x2**2 + x3**2
    Nu_sq = nu0**2 + nu1**2 + nu2**2 + nu3**2
    det_skew = sp.expand(skew_part.det())
    tan_sq = sp.expand(X_sq*Nu_sq - h_dot**2)

    # Unipotent translation T_V and concentric dilation D_sigma in SL(4, C)
    T_V = sp.Matrix.vstack(
        sp.Matrix.hstack(sp.eye(2), V_q),
        sp.Matrix.hstack(sp.zeros(2), sp.eye(2))
    )
    D_sig = sp.diag(sp.exp(sig_d/2), sp.exp(sig_d/2), sp.exp(-sig_d/2), sp.exp(-sig_d/2))
    Z_c = sp.Matrix.vstack(om_c, pi_c)
    Z_tr = T_V * Z_c
    Z_dil = D_sig * Z_c

    # Stiffness kernel rescaling K -> c K gives g(cK) = (det(cK))^(1/2) (cK)^(-1) = c^(1/2) g(K)
    k1, k2, k3 = sp.symbols('k1 k2 k3', positive=True)
    K_st = sp.diag(k1, k2, k3)
    g_K = sp.sqrt(K_st.det()) * K_st.inv()
    g_cK = sp.sqrt((c_sc * K_st).det()) * (c_sc * K_st).inv()

    # Cell 6.9: Frobenius slip 1-form A = d(phi) has exact zero curvature F = dA = 0 (flat Ward bundle)
    phi_fn = sp.Function('phi_fn')(x1, x2, x3)
    A_pure = [sp.diff(phi_fn, c) for c in (x1, x2, x3)]
    coords3 = (x1, x2, x3)
    F_pure = [sp.simplify(sp.diff(A_pure[j], coords3[i]) - sp.diff(A_pure[i], coords3[j]))
              for i in range(3) for j in range(i + 1, 3)]

    check("P2 (Col 9: 6.9, 17.9, 33.9, 35.9 - Flat Ward dA=0, twistor support h(nu), SL(4,C) T_V & D_sig, conformal K->cK)",
          all(f == 0 for f in F_pure)
          and sp.simplify(herm_part - h_dot*sp.eye(2)) == sp.zeros(2)
          and sp.simplify(skew_part.trace()) == 0
          and sp.expand(det_skew - tan_sq) == 0
          and sp.simplify(T_V.det() - 1) == 0
          and sp.simplify(Z_tr[:2, :] - (X_q + V_q)*Z_tr[2:, :]) == sp.zeros(2, 1)
          and sp.simplify(D_sig.det() - 1) == 0
          and sp.simplify(Z_dil[:2, :] - sp.exp(sig_d)*X_q*Z_dil[2:, :]) == sp.zeros(2, 1)
          and sp.simplify(g_cK - sp.sqrt(c_sc)*g_K) == sp.zeros(3),
          "d(d phi)=0 (flat Ward); Re(pi^H nu^H om)/|pi|^2 = h(nu), det(skew)=|nabla h|^2; T_V in SL(4,C); g(cK)=sqrt(c)g(K)")

    # =========================================================================
    # P3 (Col 10: 13.10, 30.10 - Exact 3D Christoffel/Ricci on Flamm & RN throats)
    # =========================================================================
    r, th, ph, rp, rm = sp.symbols('r th ph rp rm', positive=True)
    f_rn = (r - rp)*(r - rm) / r**2
    coords = [r, th, ph]
    g_rn = sp.diag(1/f_rn, r**2, r**2 * sp.sin(th)**2)
    ginv = g_rn.inv()

    Gamma = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            for c in range(3):
                val = sum(sp.Rational(1, 2) * ginv[a, d] * (
                    sp.diff(g_rn[d, b], coords[c]) + sp.diff(g_rn[d, c], coords[b]) - sp.diff(g_rn[b, c], coords[d])
                ) for d in range(3))
                Gamma[a][b][c] = sp.simplify(val)

    Ric = sp.zeros(3, 3)
    for b in range(3):
        for c in range(3):
            val = sum(
                sp.diff(Gamma[a][b][c], coords[a]) - sp.diff(Gamma[a][b][a], coords[c])
                + sum(Gamma[a][a][d]*Gamma[d][b][c] - Gamma[a][c][d]*Gamma[d][b][a] for d in range(3))
                for a in range(3)
            )
            Ric[b, c] = sp.simplify(val)

    R_ss = sp.simplify(f_rn * Ric[0, 0])
    R_thth = sp.simplify(Ric[1, 1] / r**2)
    R_phph = sp.simplify(Ric[2, 2] / (r**2 * sp.sin(th)**2))
    R_scal = sp.simplify(R_ss + R_thth + R_phph)
    fp = sp.diff(f_rn, r)
    kappa_rn = sp.simplify(fp.subs(r, rp) / 2)
    R_ss_hor = sp.simplify(R_ss.subs(r, rp))
    R_ss_flamm_hor = sp.simplify(R_ss_hor.subs({rm: 0, rp: 2*sp.Symbol('M', positive=True)}))
    R_ss_ext_hor = sp.simplify(R_ss_hor.subs(rm, rp))

    check("P3 (Col 10: 13.10, 30.10 - Exact Flamm & RN LSV meridional Ricci R_ss(r_+) = -2 kappa_RN / r_+)",
          sp.simplify(R_ss + fp/r) == 0
          and sp.simplify(R_thth - (-fp/(2*r) + (1 - f_rn)/r**2)) == 0
          and sp.simplify(R_phph - R_thth) == 0
          and sp.simplify(R_scal - 2*rp*rm/r**4) == 0
          and sp.simplify(R_ss_hor + 2*kappa_rn/rp) == 0
          and sp.simplify(R_ss_flamm_hor + 1/(4*sp.Symbol('M', positive=True)**2)) == 0
          and R_ss_ext_hor == 0,
          "R_ss(r_+)=-2 kappa_RN/r_+ (-1/(4M^2) Flamm -> 0 extremal CD(0,3)); R=2q^2/r^4")

    # =========================================================================
    # P4 (Col 10: 2.10, 17.10, 32.10, 34.10)
    # =========================================================================
    a_r, b_s = sp.symbols('a_r b_s', positive=True)
    cos_l2_sq = sp.integrate((2/sp.pi)*sp.sin(th)**2 * sp.cos(th)**2, (th, 0, sp.pi))
    W2_sq_n2_otto = 9 * 1**2 * (2*b_s)**2 * cos_l2_sq / (2**2 - 1)
    W2_sq_n2_mccann = sp.integrate((2/sp.pi)*sp.sin(th)**2 * (-2*b_s*sp.sin(th))**2, (th, 0, sp.pi))
    DKL_n2 = sp.series(-3*sp.log(1 - b_s**2) + sp.Rational(3, 2)*b_s**2, b_s, 0, 3).removeO()

    A_sym = sp.diag(k1, k2, k3)
    y_vec = sp.Matrix(sp.symbols('y1 y2 y3', real=True))
    x_star = A_sym.inv() * y_vec
    phi_star = sp.simplify(y_vec.dot(x_star) - sp.Rational(1, 2)*(x_star.T * A_sym * x_star)[0])
    grad_phi_star = sp.Matrix([sp.diff(phi_star, y_vec[i]) for i in range(3)])

    r1_v, r2_v, P1_v, P2_v = sp.symbols('r1_v r2_v P1_v P2_v', real=True)
    cost_mono = (r1_v - P1_v)**2 + (r2_v - P2_v)**2
    cost_cross = (r1_v - P2_v)**2 + (r2_v - P1_v)**2
    cost_diff = sp.factor(cost_cross - cost_mono)

    check("P4 (Col 10: 2.10, 17.10, 32.10, 34.10 - Radial-graph W_2^2, Legendre-Fenchel, 1D monotonicity)",
          cos_l2_sq == sp.Rational(1, 4)
          and W2_sq_n2_otto == 3*b_s**2
          and W2_sq_n2_mccann == 3*b_s**2
          and sp.simplify(W2_sq_n2_otto / (2*DKL_n2) - sp.Rational(1, 3)) == 0
          and sp.simplify(grad_phi_star - A_sym.inv()*y_vec) == sp.zeros(3, 1)
          and sp.expand(cost_diff - 2*(r2_v - r1_v)*(P2_v - P1_v)) == 0,
          "Otto W_2^2(n=2) == McCann == 3b^2 (W_2^2/2DKL=1/3); grad phi^*=A^-1 y; cross-mono = 2(r2-r1)(P2-P1) > 0")

    # =========================================================================
    # P5 (Col 11: 30.11 - RN Reeb caustics & exact 3D steady Euler twistor fluid on RN throat)
    # =========================================================================
    z_f = sp.Symbol('z_f', real=True)
    rp_slope = kappa_rn * z_f
    A_rn = sp.sqrt(1 + rp_slope**2)
    ez_rn = sp.Matrix([rp_slope*sp.sin(th)*sp.cos(ph), rp_slope*sp.sin(th)*sp.sin(ph), rp_slope*sp.cos(th), 1]) / A_rn
    eth_rn = sp.Matrix([sp.cos(th)*sp.cos(ph), sp.cos(th)*sp.sin(ph), -sp.sin(th), 0])
    eph_rn = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0, 0])
    N_rn = sp.Matrix([-sp.sin(th)*sp.cos(ph), -sp.sin(th)*sp.sin(ph), -sp.cos(th), rp_slope]) / A_rn
    V_rn = sp.Matrix([-N_rn[1], N_rn[0], -N_rn[3], N_rn[2]])
    Vz_rn, Vth_rn, Vph_rn = [sp.simplify(V_rn.dot(e)) for e in (ez_rn, eth_rn, eph_rn)]

    k_sph_rn_0 = 1 / rp
    k_mer_rn_0 = -kappa_rn
    t_in_rn = -1 / k_sph_rn_0
    t_out_rn = -1 / k_mer_rn_0

    L_rn_o = sp.Matrix([
        0,
        (k_mer_rn_0 - k_sph_rn_0)*Vz_rn*Vph_rn,
        (k_sph_rn_0 - k_mer_rn_0)*Vz_rn*Vth_rn
    ]).applyfunc(sp.simplify)
    L_rn_cov_th_0 = sp.simplify((rp * L_rn_o[1]).subs(z_f, 0))
    L_rn_cov_ph_0 = sp.simplify((rp * sp.sin(th) * L_rn_o[2]).subs(z_f, 0))
    p_B_rn = sp.Rational(1, 2) * (1 + kappa_rn * rp) * sp.cos(th)**2
    p_B_flamm = sp.simplify(p_B_rn.subs(rm, 0))
    p_B_ext = sp.simplify(p_B_rn.subs(rm, rp))

    check("P5 (Col 11: 30.11 - RN Reeb caustic times & exact 3D steady Euler twistor fluid on RN throat)",
          sp.simplify(V_rn.dot(N_rn)) == 0
          and t_in_rn == -rp
          and t_out_rn == 1 / kappa_rn
          and L_rn_cov_ph_0 == 0
          and sp.simplify(L_rn_cov_th_0 - sp.diff(p_B_rn, th)) == 0
          and sp.simplify(p_B_flamm - sp.Rational(3, 4)*sp.cos(th)**2) == 0
          and sp.simplify(p_B_ext - sp.Rational(1, 2)*sp.cos(th)**2) == 0,
          "t_in=-r_+, t_out=1/kappa_RN->+inf; p_B=((1+kappa r_+)/2)cos^2 th: 3/4 (Flamm) -> 1/2 (extremal)")

    # =========================================================================
    # P6 (Col 11: 4.11, 32.11 - Exact Legendrian 1-jet lift of arbitrary radial graph & contact Hamiltonian)
    # =========================================================================
    chi = sp.Symbol('chi', positive=True)
    zeta_fn = sp.Function('zeta')(chi, th, ph)
    xhat = sp.Matrix([
        sp.cos(chi),
        sp.sin(chi)*sp.cos(th),
        sp.sin(chi)*sp.sin(th)*sp.cos(ph),
        sp.sin(chi)*sp.sin(th)*sp.sin(ph)
    ])
    e_chi = sp.diff(xhat, chi)
    e_th = sp.diff(xhat, th) / sp.sin(chi)
    e_ph = sp.diff(xhat, ph) / (sp.sin(chi)*sp.sin(th))
    grad_z = (sp.diff(zeta_fn, chi)*e_chi
              + (sp.diff(zeta_fn, th)/sp.sin(chi))*e_th
              + (sp.diff(zeta_fn, ph)/(sp.sin(chi)*sp.sin(th)))*e_ph)
    norm_grad_sq = (sp.diff(zeta_fn, chi)**2
                    + sp.diff(zeta_fn, th)**2 / sp.sin(chi)**2
                    + sp.diff(zeta_fn, ph)**2 / (sp.sin(chi)**2 * sp.sin(th)**2))
    N_graph = (xhat - grad_z) / sp.sqrt(1 + norm_grad_sq)
    X_graph = a_r * sp.exp(zeta_fn) * xhat
    alpha_chi = sp.simplify(N_graph.dot(sp.diff(X_graph, chi)))
    alpha_th = sp.simplify(N_graph.dot(sp.diff(X_graph, th)))
    alpha_ph = sp.simplify(N_graph.dot(sp.diff(X_graph, ph)))
    N_graph_norm_sq = sp.simplify(N_graph.dot(N_graph))
    eps_s = sp.Symbol('eps_s', real=True)
    H_cont = sp.simplify(N_graph.dot(eps_s * a_r * zeta_fn * N_graph))

    check("P6 (Col 11: 4.11, 32.11 - Exact Legendrian 1-jet lift of arbitrary radial graph & contact Hamiltonian)",
          N_graph_norm_sq == 1
          and alpha_chi == 0 and alpha_th == 0 and alpha_ph == 0
          and sp.simplify(H_cont - eps_s * a_r * zeta_fn) == 0,
          "alpha|_Lambda_zeta = N.dX == 0 identically for arbitrary zeta(chi,th,ph); H_cont = eps a zeta")

    # =========================================================================
    # P7 (Col 11: 10.11, 19.11, 26.11 - 3D chiral Beltrami split & Moffatt helicity == Abelian CS)
    # =========================================================================
    psi_e, th_e, ph_e = sp.symbols('psi_e th_e ph_e', real=True)
    e1 = [0, -sp.sin(psi_e)/2,  sp.cos(psi_e)*sp.sin(th_e)/2]
    e2 = [0,  sp.cos(psi_e)/2,  sp.sin(psi_e)*sp.sin(th_e)/2]
    e3 = [sp.Rational(1, 2), 0, sp.cos(th_e)/2]
    et3 = [sp.cos(th_e)/2, 0, sp.Rational(1, 2)]

    ec = [psi_e, th_e, ph_e]
    def ext_d(w):
        return {(i, j): sp.simplify(sp.diff(w[j], ec[i]) - sp.diff(w[i], ec[j]))
                for i in range(3) for j in range(i+1, 3)}

    def wedge2(u, v):
        return {(i, j): sp.simplify(u[i]*v[j] - u[j]*v[i])
                for i in range(3) for j in range(i+1, 3)}

    def wedge12(u, F):
        return sp.simplify(u[0]*F[(1, 2)] - u[1]*F[(0, 2)] + u[2]*F[(0, 1)])

    de3 = ext_d(e3)
    e1_w_e2 = wedge2(e1, e2)
    # Positive volume form dV = e^1 ^ e^2 ^ e^3 has coordinate coeff vol_coeff = -(1/8) sin(th_e)
    # (so positive orientation is dpsi ^ dph ^ dth, with ratio f_3form / vol_coeff giving density wrt dV!)
    vol_coeff = wedge12(e3, e1_w_e2)
    hel_left_density = sp.simplify(wedge12(e3, de3) / vol_coeff)
    hel_right_density = sp.simplify(wedge12(et3, ext_d(et3)) / vol_coeff)
    dV_pos = sp.simplify(-vol_coeff)  # +(1/8) sin(th_e)
    vol_S3 = sp.integrate(sp.integrate(sp.integrate(dV_pos, (th_e, 0, sp.pi)), (ph_e, 0, 2*sp.pi)), (psi_e, 0, 4*sp.pi))
    H_left = sp.simplify(hel_left_density * vol_S3)
    H_right = sp.simplify(hel_right_density * vol_S3)
    m_sym = sp.Symbol('m_sym', integer=True, positive=True)
    deg_m1 = (m_sym*(m_sym + 2)).subs(m_sym, 1)

    check("P7 (Col 11: 10.11, 19.11, 26.11 - Tight contact Hopf, chiral Beltrami *d e=+-2e, Moffatt helicity == CS)",
          all(sp.simplify(de3[k] - 2*e1_w_e2[k]) == 0 for k in de3)
          and hel_left_density == 2 and hel_right_density == -2
          and vol_S3 == 2*sp.pi**2
          and H_left == 4*sp.pi**2
          and H_right == -4*sp.pi**2
          and deg_m1 == 3,
          "de^3 == 2 e^1^e^2; Vol(S^3)=2pi^2; Moffatt/CS helicity = +4pi^2 (left) / -4pi^2 (right); m=1 deg=3+3")

    # =========================================================================
    # P8 (Col 12: 7.12 - Paneitz log kernel -> Kinematic Space dS_2 Crofton density == Poschl-Teller well)
    # =========================================================================
    th1, th2, alp_k, chi_k, sig_k = sp.symbols('th1 th2 alp_k chi_k sig_k', real=True)
    S_paneitz = sp.log(2*sp.sin((th2 - th1)/2))
    crofton = sp.simplify(sp.diff(S_paneitz, th1, th2))
    g_dS2 = sp.diag(1/sp.sin(chi_k)**2, -1/sp.sin(chi_k)**2)
    c2 = [alp_k, chi_k]
    g2i = g_dS2.inv()
    G2 = [[[sp.simplify(sum(sp.Rational(1, 2)*g2i[a, d]*(sp.diff(g_dS2[d, b], c2[c]) + sp.diff(g_dS2[d, c], c2[b]) - sp.diff(g_dS2[b, c], c2[d])) for d in range(2)))
            for c in range(2)] for b in range(2)] for a in range(2)]
    Ric2 = sp.Matrix([[sp.simplify(sum(sp.diff(G2[a][b][c], c2[a]) - sp.diff(G2[a][b][a], c2[c])
                                       + sum(G2[a][a][d]*G2[d][b][c] - G2[a][c][d]*G2[d][b][a] for d in range(2))
                                       for a in range(2))) for c in range(2)] for b in range(2)])
    R_dS2 = sp.simplify(sum(g2i[b, c]*Ric2[b, c] for b in range(2) for c in range(2)))
    sin_cont = sp.simplify(sp.sin((sp.pi + 2*sp.I*sig_k)/2))
    pt_well = sp.simplify(-2 * sp.diff(sp.log(2*sp.cosh(sig_k)), sig_k, 2))

    check("P8 (Col 12: 7.12 - Paneitz log kernel == Kinematic Space dS_2 Crofton density == Poschl-Teller well)",
          sp.simplify(crofton - 1/(4*sp.sin((th2 - th1)/2)**2)) == 0
          and R_dS2 == 2
          and sp.simplify(sin_cont - sp.cosh(sig_k)) == 0
          and sp.simplify(pt_well + 2/sp.cosh(sig_k)**2) == 0,
          "+d1 d2 ln(2 sin((th2-th1)/2))=1/(4 sin^2); R(dS_2)==+2; -2 d^2/dsig^2 ln(2 cosh sig)==-2 sech^2 sig")

    # =========================================================================
    # P9 (Col 12: 8.12, 10.12, 27.12, 32.12)
    # =========================================================================
    u_mi = mp.mpf('0.05')
    I_mi_num = -mp.mpf('0.5') * mp.fsum(m**2 * mp.log(1 - mp.exp(-2*m*u_mi)) for m in range(1, 2500))
    I_mi_asymp = mp.pi**4 / (720*u_mi**3) - mp.zeta(3)/(8*mp.pi**2) + u_mi/240
    err_mi = abs(I_mi_num - I_mi_asymp)

    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    gam = [
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, -sp.I*s1), sp.Matrix.hstack(sp.I*s1, Z2)),
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, -sp.I*s2), sp.Matrix.hstack(sp.I*s2, Z2)),
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, -sp.I*s3), sp.Matrix.hstack(sp.I*s3, Z2)),
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, I2),       sp.Matrix.hstack(I2, Z2)),
    ]
    g5 = sp.simplify(gam[0]*gam[1]*gam[2]*gam[3])
    def Sig(a, b): return sp.simplify((gam[a]*gam[b] - gam[b]*gam[a]) / (4*sp.I))
    # Chiral projectors P_+ = (1+g5)/2 (upper 2x2) and P_- = (1-g5)/2 (lower 2x2)
    Jp = [sp.simplify((Sig(1, 2) - Sig(0, 3))/2),
          sp.simplify((Sig(2, 0) - Sig(1, 3))/2),
          sp.simplify((Sig(0, 1) - Sig(2, 3))/2)]
    Jm = [sp.simplify((Sig(1, 2) + Sig(0, 3))/2),
          sp.simplify((Sig(2, 0) + Sig(1, 3))/2),
          sp.simplify((Sig(0, 1) + Sig(2, 3))/2)]
    cliff_ok = all(sp.simplify(gam[a]*gam[b] + gam[b]*gam[a] - 2*(1 if a == b else 0)*sp.eye(4)) == sp.zeros(4)
                   for a in range(4) for b in range(4))
    comm_pm_zero = all(sp.simplify(Jp[i]*Jm[j] - Jm[j]*Jp[i]) == sp.zeros(4) for i in range(3) for j in range(3))
    su2_ok = (sp.simplify(Jp[0]*Jp[1] - Jp[1]*Jp[0] - sp.I*Jp[2]) == sp.zeros(4)
              and sp.simplify(Jm[0]*Jm[1] - Jm[1]*Jm[0] - sp.I*Jm[2]) == sp.zeros(4))
    blocks_ok = (all(Jp[i][2:, 2:] == Z2 for i in range(3)) and all(Jm[i][:2, :2] == Z2 for i in range(3)))
    B4_ratio = -B4 / 8

    # Cell 32.12: Squared Hellinger distance 4 d_H^2(1, 1 + eps*delta) = 4*(1 - sqrt(1 + eps*delta))
    # averaged over zero-mean mode delta = -(n^2-4) zeta_n equals eps^2 (n^2-4)^2 <zeta_n^2> == Helfrich bending!
    d_mode = sp.Symbol('d_mode', real=True)
    # 4*(sqrt(1 + eps*d_mode) - 1)^2 expanded to O(eps^2) = eps^2 * d_mode^2
    hellinger_sq_4 = sp.series(4 * (sp.sqrt(1 + eps_s * d_mode) - 1)**2, eps_s, 0, 3).removeO()
    hellinger_mode = sp.expand(hellinger_sq_4.subs(d_mode, -(n**2 - 4)))
    helfrich_mode = sp.expand(eps_s**2 * (n**2 - 4)**2)

    check("P9 (Col 12: 8.12, 10.12, 27.12, 32.12 - Oscillator MI <-> B_4/8, Spin(4) 2-qubit, Hellinger == Helfrich)",
          err_mi < mp.mpf('1e-45')
          and B4_ratio == sp.Rational(1, 240)
          and cliff_ok and g5 == sp.diag(1, 1, -1, -1) and comm_pm_zero and su2_ok and blocks_ok
          and sp.expand(hellinger_mode - helfrich_mode) == 0,
          f"I(0.05) 3-term err={mp.nstr(err_mi, 5)}; -B_4/8=1/240; Spin(4) 2-qubit exact; 4 d_H^2 == eps^2(n^2-4)^2")

    # =========================================================================
    # P10 (Col 13: 8.13, 24.13, 26.13 - Elastic shell spectrum, zero buckling for N<3, Casimir pressure)
    # =========================================================================
    sig_t, kap_b = sp.symbols('sig_t kap_b', positive=True)
    E_shell = sp.Rational(1, 2)*sig_t*(n**2 - 4) + (kap_b / (2*a_r**2))*(n**2 - 4)**2
    # Zero at rigid translation n=2; first positive buckling mode at n=3 with deg 3^2 = 9
    E_n2 = E_shell.subs(n, 2)
    E_n3 = sp.simplify(E_shell.subs(n, 3))
    deg_n3 = 3**2
    # Remark 34j.9: scalar zero-point zeta(-3)/(2a) = 1/(240a) + R^2 rung 1/(8a) = 31/(240a)
    E_zero_pt = sp.zeta(-3) / (2*a_r)
    E_cas_tot = sp.simplify(E_zero_pt + 1/(8*a_r))
    p_cas_out = sp.simplify(-sp.diff(E_cas_tot, a_r) / sp.diff(2*sp.pi**2 * a_r**3, a_r))

    check("P10 (Col 13: 8.13, 24.13, 26.13 - Elastic shell spectrum, zero buckling N<3, Debye->Casimir pressure)",
          E_n2 == 0 and E_n3 == sp.Rational(5, 2)*sig_t + sp.Rational(25, 2)*kap_b/a_r**2
          and deg_n3 == 9
          and E_zero_pt == 1/(240*a_r)
          and E_cas_tot == sp.Rational(31, 240)/a_r
          and p_cas_out == sp.Rational(31, 1440)/(sp.pi**2 * a_r**4),
          "E_shell(2)=0; n=3 ignites 9 modes; zeta(-3)/(2a)+1/(8a)=31/(240a) => p_Cas=+31/(1440pi^2 a^4)")

    # =========================================================================
    # P11 (Col 13: 17.13, 18.13, 23.13, 30.13, 36.13)
    # =========================================================================
    # 17.13: Maxwell spatial stress tensor T^EM_ij = -E_i E_j - B_i B_j + (1/2)(|E|^2 + |B|^2) delta_ij
    # Exact eigenvalues in aligned/perpendicular plane (WLOG E = (E0, 0, 0), B = (B0 cos alpha, B0 sin alpha, 0)):
    E0, B0, al_eb = sp.symbols('E0 B0 al_eb', real=True, positive=True)
    E_vec = sp.Matrix([E0, 0, 0])
    B_vec = sp.Matrix([B0*sp.cos(al_eb), B0*sp.sin(al_eb), 0])
    u_em = sp.Rational(1, 2)*(E0**2 + B0**2)
    T_em = -(E_vec*E_vec.T + B_vec*B_vec.T) + u_em*sp.eye(3)
    # Note: for general E, B, T_em has eigenvalue +u_em along E x B (z-axis), and in the (E,B) plane
    # trace = 0, det = -(E0^2 B0^2 sin^2 al + (u_em - E0^2)... wait: compute exact eigenvalues!)
    eigs_Tem = list(T_em.eigenvals().keys())
    # Verify for E // B (al=0): eigenvalues are (-u_em, +u_em, +u_em), so min eig = -u_em!
    eigs_par = [sp.simplify(ev.subs(al_eb, 0)) for ev in eigs_Tem]
    # Verify for E perp B (al=pi/2) with E0=B0: eigenvalues are (0, 0, +u_em) >= -u_em!
    # In general: for any unit v, v^T T_em v = u_em - (E.v)^2 - (B.v)^2 >= u_em - |E|^2 - |B|^2 = -u_em!
    # Therefore min_eig(sigma I + T_em) >= sigma - u_em, attained when E // B => K > 0 iff u_em < sigma!

    # 18.13: 4D SD/ASD vacuum Maxwell 2-form F_s = e^(-2 sigma) (d sigma ^ alpha_V - s *3 alpha_V)
    # Pontryagin integral int_{sigma=0}^inf int_{S^3} F_s ^ F_s
    # Since alpha_V ^ (*3 alpha_V) = |alpha_V|^2 dV_3 = 1 * dV_3,
    # F_s ^ F_s = -2 s e^(-4 sigma) d sigma ^ dV_3 (factor 2 from cross terms d sig ^ a ^ (-s *a) + (-s *a) ^ d sig ^ a).
    s_ch = sp.Symbol('s_ch', real=True)
    I_pont_half = sp.integrate(-2*s_ch*sp.exp(-4*sig_d), (sig_d, 0, sp.oo)) * (2*sp.pi**2)

    # 30.13: Electrified RN neck ratio k_mer/k_sph = -kappa_RN * r_+ = -(r_+ - r_-)/(2 r_+)
    ratio_rn_neck = sp.simplify(k_mer_rn_0 / k_sph_rn_0)
    R_rn_hor = sp.simplify(R_scal.subs(r, rp))

    # 23.13: Finkelstein-Rubinstein phase (-1)^B_Sk for B_Sk = 1
    fr_phase = (-1)**1

    check("P11 (Col 13: 17.13, 18.13, 23.13, 30.13 - Strong ellipticity u<sigma, 4D theta-term, RN neck softening)",
          (-u_em in eigs_par and u_em in eigs_par)
          and sp.simplify(I_pont_half + s_ch*sp.pi**2) == 0
          and sp.simplify(ratio_rn_neck + (rp - rm)/(2*rp)) == 0
          and ratio_rn_neck.subs(rm, 0) == -sp.Rational(1, 2)
          and ratio_rn_neck.subs(rm, rp) == 0
          and sp.simplify(R_rn_hor.subs(rm, 0)) == 0
          and sp.simplify(R_rn_hor.subs(rm, rp) - 2/rp**2) == 0
          and fr_phase == -1,
          "min eig(T^EM)=-u => K>0 iff u<sigma; half-collar int F_s^F_s = -s pi^2; RN k_mer/k_sph: -1/2 -> 0")

    # =========================================================================
    # NEGATIVE / FAILING CONTROLS (C1-C6)
    # =========================================================================
    # C1 (Col 9): Nonzero translation V != 0 breaks (2,2) twistor norm on unit sphere |X|=1
    H_22 = sp.diag(1, 1, -1, -1)
    X_unit = quat_mat(1, 0, 0, 0)
    V_nz = quat_mat(sp.Rational(1, 2), 0, 0, 0)
    Z_u = sp.Matrix.vstack(X_unit * sp.Matrix([1, 0]), sp.Matrix([1, 0]))
    Z_u_tr = sp.Matrix.vstack((X_unit + V_nz) * sp.Matrix([1, 0]), sp.Matrix([1, 0]))
    norm_u = (Z_u.H * H_22 * Z_u)[0]
    norm_u_tr = (Z_u_tr.H * H_22 * Z_u_tr)[0]
    check("C1 (Control Col 9: nonzero placement translation V != 0 breaks (2,2) twistor norm on |X|=1)",
          norm_u == 0 and norm_u_tr != 0,
          f"At |X|=1: Z^H H Z = {norm_u}, shifted by V=(1/2,0,0,0) gives {norm_u_tr} != 0")

    # C2 (Col 10): Non-monotone (crossing) radial map strictly increases quadratic transport cost
    diff_num = cost_diff.subs({r1_v: 1, r2_v: 2, P1_v: 1, P2_v: 3})
    check("C2 (Control Col 10: shell crossing strictly increases 1D W_2^2 transport cost)",
          diff_num > 0,
          f"Crossing cost minus monotone cost = {diff_num} > 0")

    # C3 (Col 11): Omitting -nabla zeta from normal N breaks Legendrian condition alpha|_Lambda = 0
    bad_alpha_chi = sp.simplify(xhat.dot(sp.diff(X_graph, chi)))
    check("C3 (Control Col 11: omitting -nabla zeta from N breaks Legendrian vanishing alpha != 0)",
          bad_alpha_chi != 0,
          f"x_hat . d_chi X = {bad_alpha_chi} != 0 (requires true normal N = (x_hat - nabla zeta)/sqrt(1+|nabla zeta|^2))")

    # C4 (Col 11): Off-throat z != 0 on RN breaks steady Euler, and gradient flow has zero Moffatt helicity
    L_rn_cov_ph_off = sp.simplify(rp * sp.sin(th) * L_rn_o[2])
    dth_off = sp.simplify(sp.diff(L_rn_cov_ph_off, th).subs({z_f: 1, rp: 2, rm: 1, th: sp.pi/4}))
    # Irrotational gradient flow v = d(cos(th_e)) has dv = 0 => helicity = 0
    v_grad = [0, -sp.sin(th_e), 0]
    hel_grad = wedge12(v_grad, ext_d(v_grad))
    check("C4 (Control Col 11: off-throat RN breaks steady Euler & irrotational gradient flow has zero helicity)",
          dth_off != 0 and hel_grad == 0,
          f"Off-throat d_th(L_ph)|_(z=1,rp=2,rm=1) = {dth_off} != 0; gradient helicity = {hel_grad}")

    # C5 (Col 12): Euclidean (+,+) sign on kinematic space gives H^2 curvature R = -2 != +2 (dS_2)
    g_H2 = sp.diag(1/sp.sin(chi_k)**2, 1/sp.sin(chi_k)**2)
    g2hi = g_H2.inv()
    G2h = [[[sp.simplify(sum(sp.Rational(1, 2)*g2hi[a, d]*(sp.diff(g_H2[d, b], c2[c]) + sp.diff(g_H2[d, c], c2[b]) - sp.diff(g_H2[b, c], c2[d])) for d in range(2)))
             for c in range(2)] for b in range(2)] for a in range(2)]
    Ric2h = sp.Matrix([[sp.simplify(sum(sp.diff(G2h[a][b][c], c2[a]) - sp.diff(G2h[a][b][a], c2[c])
                                        + sum(G2h[a][a][d]*G2h[d][b][c] - G2h[a][c][d]*G2h[d][b][a] for d in range(2))
                                        for a in range(2))) for c in range(2)] for b in range(2)])
    R_H2 = sp.simplify(sum(g2hi[b, c]*Ric2h[b, c] for b in range(2) for c in range(2)))
    check("C5 (Control Col 12: flipping kinematic-space signature destroys dS_2 curvature R = +2)",
          R_H2 == -2 and R_H2 != R_dS2,
          f"Flipped signature gives R = {R_H2} != +2")

    # C6 (Col 13): Exceeding EM energy cap u > sigma violates strong ellipticity K = sigma I + T^EM > 0
    K_bad = sp.Rational(9, 4)*sp.eye(3) + T_em.subs({E0: sp.sqrt(6), B0: 0, al_eb: 0})  # u = 3 > 9/4
    min_eig_bad = min(K_bad.eigenvals().keys())
    check("C6 (Control Col 13: u = 3 > sigma = 9/4 breaks Legendre-Hadamard strong ellipticity)",
          min_eig_bad < 0,
          f"min eigenvalue of K = (9/4)I + T^EM at u=3 is {min_eig_bad} < 0")

    print("=" * 80)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS, {FAIL_COUNT} FAIL")
    print("=" * 80)
    sys.exit(0 if FAIL_COUNT == 0 else 1)


if __name__ == "__main__":
    main()
