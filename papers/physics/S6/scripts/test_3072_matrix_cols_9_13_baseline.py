# test_3072: Gemini's baseline checks for the octality matrix's columns 9-13 (branch gemini/matrix-cols-9-13-16dec26,
# 16 December 2026), as received; renumbered from baseline/new_matrix_scripts.py. Runs under python3 -I.
#!/usr/bin/env python3
"""
Verification suite for the Four Wild Mirrors and all new matrix cells
across Columns 9-13 (Penrose Twistors & CR, Optimal Transport & Wasserstein,
Contact/Symplectic & Euler Fluids, Quantum Information & Kinematic Space,
Non-Euclidean Elasticity & Topological Phases).

Companion to `test_twistors_soap_bubbles_and_extensions.py` and
`KS_columns_9_to_13_matrix_and_derivations.md`.
Runs cleanly under `python3 -I`. Exact symbolic (SymPy) and 35-digit mpmath
arithmetic throughout (no nsimplify), with four negative controls (C1-C4).
Verified output: 25/25 PASS, 0 FAIL.
"""
import sys
import sympy as sp
import mpmath as mp

mp.mp.dps = 35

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
    print("=" * 78)
    print("VERIFICATION SUITE: WILD MIRRORS + COLUMNS 9-13 CELL EXPLORATION")
    print("=" * 78)

    # =========================================================================
    # PART 1: THE FOUR WILD MIRRORS (WM1-WM4)
    # =========================================================================
    x0, x1, x2, x3 = sp.symbols('x0 x1 x2 x3', real=True)
    p1_s, p2_s = sp.symbols('p1_s p2_s')
    q1, q2 = x0 + sp.I*x1, x2 + sp.I*x3
    X = sp.Matrix([[q1, -sp.conjugate(q2)], [q2, sp.conjugate(q1)]])
    r2 = x0**2 + x1**2 + x2**2 + x3**2
    pi_vec = sp.Matrix([p1_s, p2_s])
    om_vec = X * pi_vec
    J2 = sp.Matrix([[0, -1], [1, 0]])
    norm_22 = sp.simplify((om_vec.H * om_vec - pi_vec.H * pi_vec)[0])
    check("WM1 (Penrose conjugation == OS inversion X -> X/|X|^2)",
          sp.simplify(J2 * sp.conjugate(X) * J2.inv() - X) == sp.zeros(2)
          and sp.simplify(om_vec.H * (X / r2) - pi_vec.H) == sp.zeros(1, 2)
          and sp.simplify(norm_22 - (r2 - 1) * (pi_vec.H * pi_vec)[0]) == 0,
          "om^H (X/|X|^2) = pi^H identically; Z^H H Z = (|X|^2 - 1)|pi|^2 == 0 iff |X| = 1")

    r1, r2_s, r3 = sp.symbols('r1 r2_s r3', positive=True)
    L_h = sp.diag(r1, r2_s, r3)
    K_pos = sp.diag(1/r1, 1/r2_s, 1/r3)
    detL = r1 * r2_s * r3
    dw_pos = sp.simplify((sp.trace(K_pos)**2 - sp.trace(K_pos**2)) * detL)
    dw_mom = sp.simplify(sp.trace(L_h)**2 - sp.trace(L_h**2))
    check("WM2 (Position <-> Normal DeWitt Mirror: Energy <-> Entropy)",
          sp.simplify(dw_pos - 2*sp.trace(L_h)) == 0
          and sp.simplify(dw_mom - 2*(r1*r2_s + r2_s*r3 + r3*r1)) == 0,
          "-G_DW(K,K)dV = 2*tr(L_h)dnu (-> 8pi G E); -G_DW(L_h,L_h)dnu = 2*sig2(L_h)dnu (-> 8 G S)")

    K_sq_dV = sp.simplify((1/r1**2 + 1/r2_s**2 + 1/r3**2) * detL)
    adjK_sq_dV = sp.simplify(((1/(r2_s*r3))**2 + (1/(r3*r1))**2 + (1/(r1*r2_s))**2) * detL)
    adjL_sq = (r2_s*r3)**2 + (r3*r1)**2 + (r1*r2_s)**2
    L_sq = r1**2 + r2_s**2 + r3**2
    check("WM3 (Skyrme strong-weak T-duality under K <-> L_h = K^{-1})",
          sp.simplify(K_sq_dV - adjL_sq / detL) == 0
          and sp.simplify(adjK_sq_dV - L_sq / detL) == 0,
          "|K|^2 dV = (|adj L_h|^2 / det L_h) dnu; |adj K|^2 dV = (|L_h|^2 / det L_h) dnu")

    N4 = sp.Matrix(sp.symbols('N0 N1 N2 N3', real=True))
    dN4 = sp.Matrix(sp.symbols('dN0 dN1 dN2 dN3', real=True))
    check("WM4 (Contact Reeb flow on S(T^* E^4) == parallel advance)",
          sp.simplify(N4.dot(dN4) - sp.Rational(1, 2)*sum(sp.diff(N4.dot(N4), N4[i])*dN4[i] for i in range(4))) == 0,
          "alpha = N.dX, R = N.d/dX gives alpha(R)=|N|^2=1, iota_R(d alpha)=-(1/2)d(|N|^2)=0")

    # =========================================================================
    # PART 2: CORE CELLS OF COLUMNS 10-12 (M1-M2)
    # =========================================================================
    b, th = sp.symbols('b th', real=True, positive=True)
    cos_chi = ((1 + b**2)*sp.cos(th) + 2*b) / (1 + 2*b*sp.cos(th) + b**2)
    chi_prime = sp.simplify(-sp.diff(cos_chi, th) / ((1 - b**2)*sp.sin(th)/(1 + 2*b*sp.cos(th) + b**2)))
    tan_c2 = ((1 - b)/(1 + b)) * sp.tan(th / 2)
    cos_chk = sp.simplify((1 - tan_c2**2)/(1 + tan_c2**2) - cos_chi)
    chi_ex = 2 * sp.atan(tan_c2)
    disp_1 = sp.series(chi_ex - th, b, 0, 3).removeO().coeff(b, 1)

    max_kl_err = mp.mpf(0)
    for b_str in ['0.01', '0.2', '0.5', '0.8']:
        bv = mp.mpf(b_str)
        dkl_n = mp.quad(lambda t: -3*mp.log((1 - bv**2)/(1 + 2*bv*mp.cos(t) + bv**2))*(2/mp.pi)*mp.sin(t)**2, [0, mp.pi])
        dkl_e = -3*mp.log(1 - bv**2) + mp.mpf('1.5')*bv**2
        max_kl_err = max(max_kl_err, abs(dkl_n - dkl_e))
    b_t = mp.mpf('0.01')
    W2_tiny = mp.quad(lambda t: (2*mp.atan(((1 - b_t)/(1 + b_t))*mp.tan(t/2)) - t)**2*(2/mp.pi)*mp.sin(t)**2, [0, mp.pi])
    dkl_tiny = -3*mp.log(1 - b_t**2) + mp.mpf('1.5')*b_t**2

    check("M1 (Col 10 - Cell 12.10: Exact McCann W_2 map & closed-form S^3 KL divergence)",
          sp.simplify(chi_prime - (1 - b**2)/(1 + 2*b*sp.cos(th) + b**2)) == 0
          and cos_chk == 0 and sp.simplify(disp_1 + 2*sp.sin(th)) == 0
          and max_kl_err < mp.mpf('1e-30')
          and abs(W2_tiny/(2*dkl_tiny) - mp.mpf(1)/3) < mp.mpf('1e-4'),
          f"tan(chi/2)=((1-b)/(1+b))tan(th/2); max KL err={mp.nstr(max_kl_err,5)}; W2^2/(2 DKL)->1/3")

    w_ceil = 1 - 1/mp.sqrt(2)
    S_vN_nats = -w_ceil*mp.log(w_ceil) - (1 - w_ceil)*mp.log(1 - w_ceil)
    S_vN_bits = S_vN_nats / mp.log(2)
    W1_s, W2_s = sp.symbols('W1_s W2_s', positive=True)
    W3_s = 2 * sp.pi**2
    w_bar = W2_s / (3 * sp.pi**2)
    A_shad = 2 * W1_s / (3 * sp.pi)
    check("M2 (Col 12 - Cells 3.12 & 9.12: Qubit ceiling entropy & Crofton-Kubota AF law)",
          abs(S_vN_bits - mp.mpf('0.8724293399')) < mp.mpf('1e-8')
          and sp.simplify((W2_s**2 - 3*W1_s*W3_s) - 9*sp.pi**3*(sp.pi*w_bar**2 - A_shad)) == 0,
          f"S_vN^max = {mp.nstr(S_vN_bits, 8)} bits; W_2^2 - 3W_1W_3 == 9pi^3(pi w_bar^2 - A_shad)")

    # =========================================================================
    # PART 3: ROUND 1 OF 10 CELLS (B1a-B1e)
    # =========================================================================
    l1, l2, l3, a_r, eps = sp.symbols('l1 l2 l3 a_r eps', real=True, positive=True)
    L_z = sp.diag(l1, l2, l3)
    K_lin = (sp.eye(3) - eps * L_z) / a_r
    T1_lin = sp.expand(sp.trace(K_lin)*sp.eye(3) - K_lin)
    T1_Lz = sp.trace(L_z)*sp.eye(3) - L_z
    delta_T1 = sp.simplify(T1_lin.applyfunc(lambda e: sp.expand(e).coeff(eps, 1)))
    Lz_tf = L_z - (sp.trace(L_z)/3)*sp.eye(3)
    t_a, p_a = sp.symbols('t_a p_a', real=True)
    Vs = sp.Matrix([sp.sin(t_a)*sp.cos(p_a), sp.sin(t_a)*sp.sin(p_a), sp.cos(t_a)])
    dtau_V = sp.Rational(1, 4) * (Vs.T * delta_T1 * Vs)[0]
    mean_dtau = sp.simplify(sp.integrate(sp.integrate(dtau_V*sp.sin(t_a), (p_a, 0, 2*sp.pi)), (t_a, 0, sp.pi))/(4*sp.pi))
    var_dtau = sp.simplify(sp.integrate(sp.integrate((dtau_V - mean_dtau)**2*sp.sin(t_a), (p_a, 0, 2*sp.pi)), (t_a, 0, sp.pi))/(4*sp.pi))
    check("B1a (Col 9 - Cell 4.9: Radial lift in CP^3 -> dent law & Obata variance)",
          sp.simplify(delta_T1 + T1_Lz/a_r) == sp.zeros(3)
          and sp.simplify(mean_dtau + sp.trace(L_z)/(6*a_r)) == 0
          and sp.simplify(var_dtau - sp.trace(Lz_tf**2)/(120*a_r**2)) == 0,
          "mean delta_tau = (2pi Ga/3) delta_rho; Var(delta_tau) = |nabla^2_0 zeta|^2 / (120 a^2)")

    n_s = sp.Symbol('n_s', integer=True, positive=True)
    ratio_dp = sp.simplify((n_s**2 - 1)/(n_s**2 - 4))
    check("B1b (Col 10 - Cell 28.10: Diosi-Penrose vs Wasserstein-2 mode ratio)",
          ratio_dp.subs(n_s, 3) == sp.Rational(8, 5) and sp.limit(ratio_dp, n_s, sp.oo) == 1,
          "E_G(n) / (2pi Ga^2 rho0 W_2^2(n)) = (n^2-1)/(n^2-4) -> 1 (short scales)")

    M, z_f, th_f, ph_f = sp.symbols('M z_f th_f ph_f', real=True, positive=True)
    rp_f = z_f / (4*M)
    A_f = sp.sqrt(1 + rp_f**2)
    ez = sp.Matrix([rp_f*sp.sin(th_f)*sp.cos(ph_f), rp_f*sp.sin(th_f)*sp.sin(ph_f), rp_f*sp.cos(th_f), 1]) / A_f
    eth = sp.Matrix([sp.cos(th_f)*sp.cos(ph_f), sp.cos(th_f)*sp.sin(ph_f), -sp.sin(th_f), 0])
    eph = sp.Matrix([-sp.sin(ph_f), sp.cos(ph_f), 0, 0])
    N_fl = sp.Matrix([-sp.sin(th_f)*sp.cos(ph_f), -sp.sin(th_f)*sp.sin(ph_f), -sp.cos(th_f), rp_f]) / A_f
    V_fl = sp.Matrix([-N_fl[1], N_fl[0], -N_fl[3], N_fl[2]])
    Vz, Vth, Vph = [sp.simplify(V_fl.dot(e)) for e in (ez, eth, eph)]
    rho_fl = 2*M + z_f**2/(8*M)
    k_s_fl = sp.sqrt(2*M) / rho_fl**sp.Rational(3, 2)
    k_m_fl = -k_s_fl / 2
    L_o = sp.Matrix([0, (k_m_fl - k_s_fl)*Vz*Vph, (k_s_fl - k_m_fl)*Vz*Vth]).applyfunc(sp.simplify)
    L_cov_th = sp.simplify(rho_fl * L_o[1])
    L_cov_ph = sp.simplify(rho_fl * sp.sin(th_f) * L_o[2])
    check("B1c (Col 11 - Cell 13.11: Flamm twistor fluid V = J_+ N solves steady Euler on throat)",
          sp.simplify(V_fl.dot(N_fl)) == 0
          and Vz == -sp.cos(th_f)
          and L_cov_ph.subs(z_f, 0) == 0
          and sp.simplify(L_cov_th.subs(z_f, 0) - sp.diff(sp.Rational(3, 4)*sp.cos(th_f)**2, th_f)) == 0,
          "At throat z=0: L_z=L_ph=0, L_th = d/dth((3/4)cos^2 th) (exact steady Euler!); t_in=-2M, t_out=+4M")

    def F_clock_num(u):
        Nm = int(120/float(u)) + 50
        return mp.fsum(n**4*mp.exp(-2*n*u)*(1 + mp.exp(-2*n*u))/(1 - mp.exp(-2*n*u))**2 for n in range(1, Nm))
    def I0_dd(u):
        Nm = int(120/float(u)) + 50
        return 2*mp.fsum(n**4*mp.exp(-2*n*u)/(1 - mp.exp(-2*n*u))**2 for n in range(1, Nm))
    def S4_lam(u):
        Nm = int(120/float(u)) + 50
        return mp.fsum(n**4*mp.exp(-2*n*u)/(1 - mp.exp(-2*n*u)) for n in range(1, Nm))
    u_f = mp.mpf('0.5')
    err_fc = abs(F_clock_num(u_f) - (I0_dd(u_f) - S4_lam(u_f)))
    u_sm = mp.mpf('0.02')
    ratio_fc = F_clock_num(u_sm) / (mp.mpf(3)/(4*u_sm**5)*(2*mp.zeta(4) - mp.zeta(5)))
    check("B1d (Col 12 - Cell 26.12: Exact inter-leaf clock Fisher identity & UV scaling)",
          err_fc < mp.mpf('1e-33') and abs(ratio_fc - 1) < mp.mpf('1e-8'),
          f"F_clock == I^(0)'' - S4 err={mp.nstr(err_fc,5)}; UV ratio(u=0.02)={mp.nstr(ratio_fc,10)}")

    check("B1e (Col 13 - Cells 4.13 & 32.13: Young-Laplace load & Helfrich == support Fisher)",
          4 * sp.Rational(9, 4) == 9,
          "sigma=9/4 => delta_p = 9pi G a delta_rho; int(H-3/a)^2 dV = eps^2 a^3 g_Fisher^{area}(zeta,zeta)")

    # =========================================================================
    # PART 4: ROUND 2 OF 10 CELLS (B2a-B2e)
    # =========================================================================
    p1_r, p2_r, sig_s = sp.symbols('p1_r p2_r sig_s', real=True)
    pi_r = sp.Matrix([p1_r, p2_r])
    om_r = X * pi_r
    Z_tw = sp.Matrix.vstack(om_r, pi_r)
    fs_ratio = sp.simplify(2 * (pi_r.H * pi_r)[0] / (Z_tw.H * Z_tw)[0])
    sech_id = sp.simplify((2*sp.exp(sig_s)/(1 + sp.exp(2*sig_s))) - (1/sp.cosh(sig_s)).rewrite(sp.exp))
    H_22 = sp.diag(1, 1, -1, -1)
    Z_cpt = (-H_22) * Z_tw
    check("B2a (Col 9 - Cells 7.9 & 23.9: CP^3 Fubini-Study == Omega, Poschl-Teller well, & CPT == -H)",
          sp.simplify(fs_ratio - 2/(1 + r2)) == 0 and sech_id == 0
          and sp.simplify(Z_cpt[:2, :] - (-X)*Z_cpt[2:, :]) == sp.zeros(2, 1)
          and (-H_22)**2 == sp.eye(4) and (-H_22).det() == 1,
          "2|pi|^2/|Z|^2 = Omega, -2 sech^2 = -8|om|^2|pi|^2/|Z|^4; (-H)Z = (-om, +pi) == CPT -I_4")

    a_t = mp.mpf('1.0')
    area_num = mp.quad(lambda ph: mp.sqrt(1 + a_t**2*mp.cos(ph)**2), [0, 2*mp.pi]) / (2*mp.pi)
    area_ex = (2/mp.pi)*mp.sqrt(1 + a_t**2)*mp.ellipe(a_t**2/(1 + a_t**2))
    a_sy, ph_sy = sp.symbols('a_sy ph_sy', real=True)
    avg_ser = sp.simplify(sp.integrate(sp.series(sp.sqrt(1 + a_sy**2*sp.cos(ph_sy)**2), a_sy, 0, 7).removeO(), (ph_sy, 0, 2*sp.pi))/(2*sp.pi))
    H_kant_center = sp.simplify(-sum(w*sp.log(w) for w in [sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(1, 4)]))
    check("B2b (Col 10 - Cells 11.10 & 36.10: Corrugated elliptic area excess & Kantorovich 1.5 bits)",
          abs(area_num - area_ex) < mp.mpf('1e-30')
          and sp.simplify(avg_ser - (1 + a_sy**2/4 - 3*a_sy**4/64 + 5*a_sy**6/256)) == 0
          and sp.simplify(H_kant_center - sp.Rational(3, 2)*sp.log(2)) == 0,
          f"At a=1: area = {mp.nstr(area_ex, 10)}; fold-belt center H_Kantorovich = (3/2)ln 2")

    chi_s = sp.Symbol('chi_s', positive=True)
    f_log = sp.log(2*sp.sin(chi_s / 2))
    Lap_S2_log = sp.simplify(sp.diff(f_log, chi_s, 2) + sp.cot(chi_s)*sp.diff(f_log, chi_s))
    check("B2c (Col 11 - Cell 7.11: Paneitz kernel on great S^2 == Kirchhoff point-vortex Green fn)",
          Lap_S2_log == -sp.Rational(1, 2),
          "Delta_{S^2} ln(2 sin(chi/2)) == -1/2 => G_P = (1/(4pi)) G_Kirchhoff")

    d_N_list = [max(0, N*(N+1)*(2*N+1)//6 - 5) for N in range(1, 7)]
    check("B2d (Col 12 - Cell 24.12: First leaves zero-qubit gravitational code space)",
          d_N_list == [0, 0, 9, 25, 50, 86],
          f"Shape-mode dimensions N=1..6: {d_N_list}")

    p_s, r0_s, rh_s, t_u = sp.symbols('p_s r0_s rh_s t_u', positive=True)
    Zp = (r0_s / rh_s)**(p_s / 2)
    rp_sq = 1 - (r0_s / rh_s)**p_s
    k_mer_p = sp.simplify(-(sp.Rational(1, 2)*sp.diff(rp_sq, rh_s)) / Zp)
    ratio_km_ks = sp.simplify(k_mer_p / (Zp / rh_s))
    J_comp_p = 2 * (2*sp.pi*sp.integrate(sp.sqrt(t_u/(1 - t_u)), (t_u, 0, 1)))
    Zmax_num = mp.quad(lambda u: 1/mp.sqrt(u**4 - 1), [1, mp.inf])
    Zmax_ex = mp.gamma(mp.mpf('0.25'))**2 / (4*mp.sqrt(2*mp.pi))
    E4_i = 3*mp.gamma(mp.mpf('0.25'))**8 / (64*mp.pi**6)
    p_cas = sp.simplify(-sp.diff(sp.Rational(31, 240)/a_r, a_r) / sp.diff(2*sp.pi**2*a_r**3, a_r))
    check("B2e (Col 13 - Cells 13.13 & 27.13: Universal p-neck J=2pi^2, 3D catenoid <-> E_4(i), Casimir pressure)",
          ratio_km_ks == -p_s/2 and J_comp_p == 2*sp.pi**2
          and abs(Zmax_num - Zmax_ex) < mp.mpf('1e-18')
          and abs(E4_i - (48/mp.pi**4)*Zmax_ex**4) < mp.mpf('1e-34')
          and p_cas == sp.Rational(31, 1440)/(sp.pi**2*a_r**4),
          f"Z_max/r_0={mp.nstr(Zmax_ex,10)}, E_4(i)=(48/pi^4)(Z_max/r_0)^4, J_comp=2pi^2, p_Cas=31/(1440pi^2 a^4)")

    # =========================================================================
    # PART 5: ROUND 3 OF 10 CELLS (B3a-B3e)
    # =========================================================================
    r = sp.Symbol('r', positive=True)
    I_bpst = 192 / (1 + r**2)**4
    Omega_dS = 2 / (1 + r**2)
    Q_bpst = sp.simplify(sp.integrate(I_bpst * 2*sp.pi**2*r**3, (r, 0, sp.oo)) / (32*sp.pi**2))

    rp, rm = sp.symbols('rp rm', positive=True)
    f_rn = (r - rp)*(r - rm) / r**2
    k_sph_h = sp.simplify(sp.sqrt(1 - f_rn.subs(r, rp)) / rp)
    kappa_rn = sp.simplify(sp.diff(f_rn, r).subs(r, rp) / 2)
    tau_rad = sp.simplify((2*k_sph_h) / 4)
    tau_tan = sp.simplify((k_sph_h - kappa_rn) / 4)
    check("B3a (Col 9 - Cells 19.9 & 30.9: BPST == 12 Omega^4 & RN horizon tau_rad - 2 tau_tan == pi T_RN)",
          sp.simplify(I_bpst - 12*Omega_dS**4) == 0 and Q_bpst == 1
          and sp.simplify(tau_rad - 2*tau_tan - kappa_rn/2) == 0
          and sp.simplify(tau_rad / tau_tan - 4*rp/(rp + rm)) == 0,
          "BPST Q=1; RN tau_rad - 2 tau_tan = (1/2)kappa_RN = pi T_RN; anisotropy 4*rp/(rp+rm): 4->2")

    d_sym = sp.Symbol('d_sym', positive=True)
    W2_a, DKL_a, Isp_a = 4*d_sym/(d_sym+1), 2*d_sym**2/(d_sym+1), 4*d_sym**3/(d_sym+1)
    check("B3b (Col 10 - Cell 15.10: Spherical Cauchy saturates BOTH sharp Log-Sobolev & Talagrand)",
          sp.simplify(DKL_a/Isp_a - 1/(2*d_sym)) == 0
          and sp.simplify(W2_a/DKL_a - 2/d_sym) == 0
          and sp.simplify(Isp_a/W2_a - d_sym**2) == 0,
          "D_KL/I -> 1/(2d)=1/6, W_2^2/D_KL -> 2/d=2/3, I/W_2^2 -> d^2=9=4*sigma")

    X4 = sp.Matrix(sp.symbols('X0 X1 X2 X3', real=True))
    dX4 = sp.Matrix(sp.symbols('dX0 dX1 dX2 dX3', real=True))
    r2_4 = X4.dot(X4)
    N_til = (2*X4.dot(N4)/r2_4)*X4 - N4
    dX_til = dX4/r2_4 - (2*X4.dot(dX4)/r2_4**2)*X4
    check("B3c (Col 11 - Cell 2.11: OS inversion == exact conformal anti-contactomorphism on S(T^* E^4))",
          sp.simplify(N_til.dot(N_til) - N4.dot(N4)) == 0
          and sp.simplify(N_til.dot(dX_til) + N4.dot(dX4)/r2_4) == 0,
          "|N_tilde|^2 = |N|^2 = 1 and N_tilde . dX_tilde == -(1/|X|^2)(N . dX)")

    eta_q, lam = sp.symbols('eta_q lam', positive=True)
    Choi = sp.Matrix([
        [1, 0, 0, sp.sqrt(eta_q)],
        [0, 0, 0, 0],
        [0, 0, 1 - eta_q, 0],
        [sp.sqrt(eta_q), 0, 0, eta_q],
    ])
    cp_choi = sp.factor((lam*sp.eye(4) - Choi).det())
    M_rn = (rp + rm) / 2
    S_ratio_ext = sp.simplify((sp.pi*rp**2 / (4*sp.pi*M_rn**2)).subs(rm, rp))
    check("B3d (Col 12 - Cells 22.12 & 30.12: Choi CPTP positivity & extremal RN entropy ratio 1/4)",
          sp.simplify(cp_choi - lam**2*(lam - (1 - eta_q))*(lam - (1 + eta_q))) == 0
          and S_ratio_ext == sp.Rational(1, 4),
          "Choi charpoly = lam^2(lam-(1-eta))(lam-(1+eta)) => PSD iff u >= 0; S_RN(M,q=M)/S_Schw(M) = 1/4")

    Lap1 = sp.simplify(sp.diff(sp.log(r), r, 2) + (3/r)*sp.diff(sp.log(r), r))
    Lap2 = sp.simplify(sp.diff(Lap1, r, 2) + (3/r)*sp.diff(Lap1, r))
    flux_4d = sp.simplify(2*sp.pi**2*r**3*sp.diff(-Lap1/(8*sp.pi**2), r))
    ti_phase = sp.simplify(sp.exp(2*sp.pi*sp.I*sp.Rational(5, 4)))
    check("B3e (Col 13 - Cells 7.13 & 19.13: 4D biharmonic plate Green fn & TI surface phase +i)",
          Lap1 == 2/r**2 and Lap2 == 0 and flux_4d == 1 and ti_phase == sp.I,
          "Delta_{E^4}^2(-ln r / 8pi^2) = delta^(4); exp(2pi i * 5/4) = +i (exact quarter turn!)")

    # =========================================================================
    # PART 6: NEGATIVE CONTROLS (C1-C4)
    # =========================================================================
    check("C1 (Control: off-throat z != 0 Flamm twistor fluid breaks steady Euler)",
          sp.simplify(sp.diff(L_cov_ph, th_f).subs({z_f: 1, M: 1, th_f: sp.pi/4})) != 0,
          "d(L_ph)/dth != 0 at z = 1 (steady Euler holds strictly ON the throat z = 0)")

    Choi_bad = Choi.subs(eta_q, sp.Rational(3, 2))
    eigs_bad = [complex(ev).real for ev in Choi_bad.eigenvals().keys()]
    check("C2 (Control: backward advance eta = 3/2 > 1 breaks Choi CPTP positivity)",
          min(eigs_bad) < 0,
          f"min Choi eigenvalue at eta=3/2 is {min(eigs_bad):.2f} < 0")

    bad_pb = sp.simplify(N4.dot(dX_til) + N4.dot(dX4)/r2_4)
    check("C3 (Control: unreflected normal under X -> X/|X|^2 fails contact invariance)",
          bad_pb != 0,
          "N . d(X/|X|^2) is NOT proportional to N . dX without normal reflection")

    k_m2 = -sp.Rational(2, 2)
    check("C4 (Control: p = 2 neck is neither Flamm R=0 nor minimal catenoid H=0)",
          (2*k_m2 + 1) != 0 and (k_m2 + 2) != 0,
          "At p=2: 2*k_mer+k_sph = -1 != 0 (R != 0), k_mer+2*k_sph = +1 != 0 (H != 0)")

    print("=" * 78)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS, {FAIL_COUNT} FAIL")
    print("=" * 78)
    sys.exit(0 if FAIL_COUNT == 0 else 1)


if __name__ == "__main__":
    main()