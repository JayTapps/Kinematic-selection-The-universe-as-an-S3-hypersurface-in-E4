# test_3073: Batch 1 of the octality matrix's columns 9-13 (twistors, corrugated CR, soap bubbles and films, the
# Hurwitz foam, all-helicity information, EiBI, spherical Cauchy, Flamm and Kerr), from Jay's attachment
# twistors_and_soap.py of 16 December 2026, as received. Runs under python3 -I.
#!/usr/bin/env python3
"""
Verification suite for the Twistor, Corrugated-CR, Soap-Bubble, Hurwitz D4 Foam,
All-Helicity (E4, E2) Information, Eddington-Born-Infeld NMG, Spherical-Cauchy
Bohm/Heisenberg, and Flamm/Kerr extensions of Kinematic Selection (MA, MB, M1-M10).

Runs cleanly under `python3 -I`. Exact symbolic (SymPy) and 40-digit mpmath
arithmetic throughout (no nsimplify), with four negative controls (C1-C4).
Verified output: 27/27 PASS, 0 FAIL.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_ivp

mp.mp.dps = 40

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
    print("VERIFICATION SUITE: TWISTORS, CORRUGATED CR MATRICES, SOAP BUBBLES,")
    print("HURWITZ D4 FOAM, ALL-HELICITY E4/E2 INFORMATION, EIBI-NMG, FLAMM & KERR")
    print("=" * 78)

    # =========================================================================
    # P1: SOAP FILMS (H = sigma_1(K) = 0) IN E^4
    # =========================================================================
    k1, k2 = sp.symbols('k1 k2', real=True)
    k3 = -(k1 + k2)
    K_sf = sp.diag(k1, k2, k3)
    I3 = sp.eye(3)
    sig1_sf = sp.trace(K_sf)
    Ric_sf = sp.simplify(sig1_sf * K_sf - K_sf**2)
    R_sf = sp.simplify(sp.trace(Ric_sf))
    G_sf = sp.simplify(Ric_sf - (R_sf / 2) * I3)
    D_sf = K_sf**2  # Skyrme strain tensor D = K^2
    sig1_D = sp.trace(D_sf)
    sig2_D = sp.simplify((sig1_D**2 - sp.trace(D_sf**2)) / 2)
    T1_sf = sp.simplify(sig1_sf * I3 - K_sf)
    GDW_sf = sp.simplify(sp.trace(K_sf**2) - sig1_sf**2)

    check("P1a (Soap film intrinsic Skyrme strain & Jacobi operator)",
          sp.simplify(Ric_sf + D_sf) == sp.zeros(3) and sp.simplify(R_sf + sig1_D) == 0
          and sp.simplify(sig2_D - sp.trace(G_sf**2)) == 0,
          "Ric = -K^2 = -D, R = -|K|^2 = -sig1(D), sig2(D) = |G|^2")
    check("P1b (Soap film DeWitt spacelike & never TT-admissible)",
          sp.simplify(GDW_sf - sp.trace(K_sf**2)) == 0 and sp.simplify(T1_sf + K_sf) == sp.zeros(3),
          "G_DW(K,K) = +|K|^2 > 0 (spacelike), T_1(K) = -K (indefinite on U_-)")

    # =========================================================================
    # P2: EQUAL DOUBLE SOAP BUBBLE IN E^4 (120-DEGREE PLATEAU JUNCTION)
    # =========================================================================
    chi, beta = sp.symbols('chi beta', real=True)
    V_cap = sp.integrate(sp.Rational(4, 3) * sp.pi * sp.sin(chi)**4, (chi, 0, 2 * sp.pi / 3))
    V_db = sp.simplify(2 * V_cap)
    W0_cap = sp.integrate(4 * sp.pi * sp.sin(chi)**2, (chi, 0, 2 * sp.pi / 3))
    W0_outer = sp.simplify(2 * W0_cap)
    rho0 = sp.sqrt(3) / 2
    W0_wall = sp.Rational(4, 3) * sp.pi * rho0**3
    W0_total = sp.simplify(W0_outer + W0_wall)

    W2_ridge = sp.simplify(2 * 3 * W0_cap - 8 * sp.pi * rho0 * sp.integrate(sp.sin(beta), (beta, sp.pi / 3, 2 * sp.pi / 3)))
    W2_ibp = sp.simplify(2 * 4 * sp.pi * sp.integrate(1 + sp.cos(chi)**2, (chi, 0, 2 * sp.pi / 3)))
    N_minus = sp.simplify(4 * sp.pi * sp.integrate(sp.sin(beta)**2, (beta, sp.pi / 3, 2 * sp.pi / 3)))
    W3_outer = sp.simplify(2 * W0_cap - N_minus)
    J_outer = sp.simplify(2 * W0_cap + N_minus)
    J_ratio = sp.simplify(J_outer / (2 * sp.pi**2))
    QB_db = float(W2_ridge**3 / (108 * sp.pi**4 * W0_outer))
    QA_db = float(W2_ridge**4 / (2592 * sp.pi**6 * V_db))

    check("P2a (Double bubble Noether/Young-Laplace lock)",
          sp.simplify(W0_total - 4 * V_db) == 0,
          f"W0_total = 4*V_db = {W0_total}")
    check("P2b (Double bubble W2 ridge == [M7] IBP & W3 == 2pi^2)",
          sp.simplify(W2_ridge - W2_ibp) == 0 and sp.simplify(W3_outer - 2 * sp.pi**2) == 0,
          f"W2_outer = {W2_ridge}, W3_outer = 2*pi^2")
    check("P2c (Double bubble J crosses [M1] 4pi^2 gap while QB, QA > 1)",
          sp.simplify(J_ratio - (sp.Rational(5, 3) + sp.sqrt(3) / sp.pi)) == 0
          and float(J_ratio) > 2.0 and QB_db > 1.0 and QA_db > 1.0,
          f"J/(2pi^2) = 5/3 + sqrt(3)/pi ~ {float(J_ratio):.6f} > 2, QB={QB_db:.4f}, QA={QA_db:.4f}")

    # =========================================================================
    # P3: PENROSE TWISTOR LIFT M_Sigma^5 = pi^{-1}(Sigma^3) subset CP^3,
    #     QUARTER-TURN IDENTITY, GUDERMANNIAN LEVI MATRIX, & ROW 37 SPINORS
    # =========================================================================
    n0, n1, n2, n3, a_s, b_s = sp.symbols('n0 n1 n2 n3 a_s b_s', real=True)
    z_c = a_s + sp.I * b_s

    def qmat(x0, x1, x2, x3):
        q1 = x0 + sp.I * x1
        q2 = x2 + sp.I * x3
        return sp.Matrix([[q1, -sp.conjugate(q2)], [q2, sp.conjugate(q1)]])

    pi_sp = sp.Matrix([1, z_c])
    rhs_qt = sp.I * qmat(n0, n1, n2, n3) * pi_sp
    D_qt = 1 + a_s**2 + b_s**2
    q1_V = sp.simplify((rhs_qt[0] + z_c * sp.conjugate(rhs_qt[1])) / D_qt)
    q2_V = sp.simplify((rhs_qt[1] - z_c * sp.conjugate(rhs_qt[0])) / D_qt)
    V_qt = sp.Matrix([sp.simplify(f) for f in (sp.re(q1_V), sp.im(q1_V), sp.re(q2_V), sp.im(q2_V))])
    N_qt = sp.Matrix([n0, n1, n2, n3])
    V_e4 = V_qt.subs({n0: 0, n1: 0, n2: 0, n3: 1}).applyfunc(sp.simplify)
    V_stereo = sp.Matrix([-2*a_s/D_qt, -2*b_s/D_qt, (a_s**2 + b_s**2 - 1)/D_qt, 0])

    check("P3a (Exact twistor quarter-turn (X + (delta + it)N)pi = (X + delta N + t V(z))pi)",
          sp.simplify(qmat(*V_qt) * pi_sp - rhs_qt) == sp.zeros(2, 1)
          and sp.simplify(V_qt.dot(N_qt)) == 0
          and sp.simplify(V_qt.dot(V_qt) - N_qt.dot(N_qt)) == 0
          and sp.simplify(V_e4 - V_stereo) == sp.zeros(4, 1),
          "V(z) = J_+(z)N purely tangent, unit, stereographic S^2 at N = e_4")

    eta = sp.Symbol('eta', real=True)
    L_gd = sp.Matrix([[sp.sinh(eta), -sp.I / 2], [sp.I / 2, 0]])
    vp = sp.Matrix([-sp.I * sp.exp(eta), 1])
    vm = sp.Matrix([sp.I * sp.exp(-eta), 1])
    r_vp = (L_gd * vp - sp.Rational(1, 2) * sp.exp(eta) * vp).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    r_vm = (L_gd * vm + sp.Rational(1, 2) * sp.exp(-eta) * vm).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
    t_pos = sp.Symbol('t_pos', positive=True)
    gd_ok = (sp.simplify((t_pos**2 - 1)/(t_pos**2 + 1) - sp.tanh(sp.log(t_pos)).rewrite(sp.exp)) == 0
             and sp.simplify((t_pos**2 - 1)/(2*t_pos) - sp.sinh(sp.log(t_pos)).rewrite(sp.exp)) == 0)
    check("P3b (Twistor Levi matrix Gudermannian angle & eigenvalues)",
          r_vp == sp.zeros(2, 1) and r_vm == sp.zeros(2, 1) and sp.simplify(L_gd.det() + sp.Rational(1, 4)) == 0 and gd_ok,
          "det = -1/4, eigs = +/- (1/2)e^{+/-eta}, mixing angle tan(phi)=e^eta <=> gd(eta) = 2*phi - pi/2")

    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    e_cl = [-sp.I * s1, -sp.I * s2, -sp.I * s3]
    Z2 = sp.zeros(2)
    Kmat = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'K{min(i,j)+1}{max(i,j)+1}', real=True))
    Ktf = Kmat - (sp.trace(Kmat) / 3) * sp.eye(3)
    sgn = sp.Symbol('sgn', real=True)
    N_act = [(sgn / 2) * sum((Kmat[b, a] * e_cl[b] for b in range(3)), Z2) for a in range(3)]
    D_act = sp.simplify(sum((e_cl[a] * N_act[a] for a in range(3)), Z2))
    tw_op_ok = all(sp.simplify(N_act[a] + sp.Rational(1, 3) * e_cl[a] * D_act
                               - (sgn / 2) * sum((Ktf[b, a] * e_cl[b] for b in range(3)), Z2)) == Z2 for a in range(3))
    N_plus = [sp.Rational(1, 2) * sum((Kmat[b, a] * e_cl[b] for b in range(3)), Z2) for a in range(3)]
    N_minus = [-sp.Rational(1, 2) * sum((Kmat[b, a] * e_cl[b] for b in range(3)), Z2) for a in range(3)]
    cross_ok = all(sp.simplify(N_plus[b].H + N_minus[b] + sum((Kmat[c, b] * e_cl[c] for c in range(3)), Z2)) == Z2
                   and all(sp.simplify(N_plus[b].H * e_cl[a] + e_cl[a] * N_minus[b] - Kmat[a, b] * sp.eye(2)) == Z2
                           for a in range(3)) for b in range(3))
    check("P3c (3D Penrose twistor operator & cross-chirality height equations on Row 37)",
          tw_op_ok and cross_ok,
          "P_a psi = +/- (1/2)(K^tf e_a).psi; cross-chirality gives nabla u = -K W, nabla W = u K")

    kk1, kk2, kk3, v1, v2, v3, sc = sp.symbols('kk1 kk2 kk3 v1 v2 v3 sc', real=True)
    V3 = sp.Matrix([v1, v2, v3])
    Kd = sp.diag(kk1, kk2, kk3)
    T1d = sp.trace(Kd) * sp.eye(3) - Kd
    eps3 = lambda a, b, c: int(sp.LeviCivita(a, b, c))
    nabV = sp.Matrix(3, 3, lambda b, a: sum(sc * eps3(a, d, c) * V3[d] * Kd[c, b] for d in range(3) for c in range(3)))
    curlV = sp.Matrix([sp.simplify(sum(eps3(k, b, a) * nabV[b, a] for b in range(3) for a in range(3))) for k in range(3)])
    LVg = nabV + nabV.T

    def avg_S2(expr):
        t_a, p_a = sp.symbols('t_a p_a', real=True)
        sub = sp.expand(expr).subs(sc**2, 1).subs({v1: sp.sin(t_a)*sp.cos(p_a), v2: sp.sin(t_a)*sp.sin(p_a), v3: sp.cos(t_a)})
        return sp.simplify(sp.integrate(sp.integrate(sub * sp.sin(t_a), (p_a, 0, 2*sp.pi)), (t_a, 0, sp.pi)) / (4*sp.pi))

    sig1_d, sig2_d = kk1 + kk2 + kk3, kk1*kk2 + kk2*kk3 + kk3*kk1
    Ktf2_d = sp.simplify(kk1**2 + kk2**2 + kk3**2 - sig1_d**2 / 3)
    avg_hel = avg_S2(sc * V3.dot(curlV))
    avg_curl2 = avg_S2(curlV.dot(curlV))
    avg_LVg2 = avg_S2(sp.trace(LVg**2))
    avg_geod2 = avg_S2((V3.cross(Kd * V3)).dot(V3.cross(Kd * V3)))
    var_levi = sp.simplify(avg_S2(((V3.T * T1d * V3)[0])**2) - (sp.Rational(2, 3) * sig1_d)**2)
    avg_kub = avg_S2(sc * (Kd * V3).dot(curlV))

    check("P3d (Twistor-fiber averages, variance, DeWitt cone, & [M6] Kubota flux)",
          sp.simplify(sp.trace(nabV)) == 0
          and sp.simplify(curlV - sc * T1d * V3) == sp.zeros(3, 1)
          and sp.simplify(avg_hel - sp.Rational(2, 3) * sig1_d) == 0
          and sp.simplify(avg_LVg2 - 2 * Ktf2_d) == 0
          and sp.simplify(avg_geod2 - sp.Rational(1, 5) * Ktf2_d) == 0
          and sp.simplify(var_levi - sp.Rational(2, 15) * Ktf2_d) == 0
          and sp.simplify(2 * sig2_d - (sp.Rational(3, 2) * avg_curl2 - sp.Rational(3, 4) * avg_LVg2)) == 0
          and sp.simplify(avg_kub - sp.Rational(2, 3) * sig2_d) == 0,
          "div V=0, curl V=s T1 V, mean=2/3 sig1, Var=2/15|K^tf|^2, R=3/2 avg|curl|^2-3/4 avg|LVg|^2, Kubota=2/3 sig2")

    # =========================================================================
    # P4: CORRUGATED TWISTORS IN FLAT CP^3 (FINITE SLOPE, CR DENSITY MATRIX,
    #     BOTH GRAVITON HELICITIES h_R z^2 + h_L conj(z)^2, & PENROSE ACTION)
    # =========================================================================
    w1, w2, z_v, w1b, w2b, zb_v = sp.symbols('w1 w2 z_v w1b w2b zb_v')
    Dc = 1 + z_v * zb_v
    q1c, q2c = (w1 + z_v * w2b) / Dc, (w2 - z_v * w1b) / Dc
    q1cb, q2cb = (w1b + zb_v * w2) / Dc, (w2b - zb_v * w1) / Dc
    x0c, x1c = (q1c + q1cb) / 2, (q1c - q1cb) / (2 * sp.I)
    x2c, x3c = (q2c + q2cb) / 2, (q2c - q2cb) / (2 * sp.I)
    p0, p1, p2 = sp.symbols('p0 p1 p2', real=True)
    Hmat = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'H{min(i,j)}{max(i,j)}', real=True))
    xvec_c, pvec_c = sp.Matrix([x0c, x1c, x2c]), sp.Matrix([p0, p1, p2])
    rho_c = x3c - pvec_c.dot(xvec_c) - sp.Rational(1, 2) * (xvec_c.T * Hmat * xvec_c)[0]
    pt0 = {w1: 0, w2: 0, z_v: 0, w1b: 0, w2b: 0, zb_v: 0}
    M3 = sp.Matrix(3, 3, lambda a, b: sp.simplify(sp.diff(rho_c, [w1, w2, z_v][a], [w1b, w2b, zb_v][b]).subs(pt0)))
    eH_c, eV_c = sp.Matrix([1 - sp.I * p2, p1 + sp.I * p0, 0]), sp.Matrix([0, 0, 1])
    Levi2 = sp.Matrix(2, 2, lambda A, B: sp.simplify(([eH_c, eV_c][A].T * M3 * [eH_c, eV_c][B].conjugate())[0]))
    p2_n = p0**2 + p1**2 + p2**2
    L01_unit = sp.simplify(Levi2[0, 1] / (1 + p2_n))
    det_unit = sp.simplify(Levi2.det() / (1 + p2_n)**2)

    s_amp, kap, kw0, kw1, kw2 = sp.symbols('s_amp kap kw0 kw1 kw2', real=True)
    subs_w = {p0: s_amp*kw0, p1: s_amp*kw1, p2: s_amp*kw2}
    for i in range(3):
        for j in range(i, 3):
            subs_w[Hmat[i, j]] = kap * [kw0, kw1, kw2][i] * [kw0, kw1, kw2][j]
    LHH_w = sp.simplify(sp.expand(Levi2[0, 0].subs(subs_w)).subs(kw0**2, 1 - kw1**2 - kw2**2) / (1 + s_amp**2)**sp.Rational(3, 2))

    check("P4a (Finite-slope corrugated twistor Levi matrix & Born-Infeld factor)",
          L01_unit == -sp.I / 2 and det_unit == -sp.Rational(1, 4)
          and sp.simplify(LHH_w + kap * (1 - kw2**2) / (4 * (1 + s_amp**2)**sp.Rational(3, 2))) == 0,
          "L_HV = -i/2, det(L_unit) = -1/4 identically; L_HH = -kap*sin^2(theta)/(4(1+s^2)^{3/2})")

    w_m = sp.Symbol('w_m', positive=True)
    bar_Pi = sp.Matrix([[1 - w_m*(1 - kw2**2), -w_m*kw2*(kw0 + sp.I*kw1)],
                        [-w_m*kw2*(kw0 - sp.I*kw1), w_m*(1 - kw2**2)]])
    det_bPi = sp.simplify(sp.expand(bar_Pi.det()).subs(kw0**2, 1 - kw1**2 - kw2**2))
    a_num = mp.mpf('0.6')
    avg_err = abs(mp.quad(lambda ph: 1/(1 + a_num**2 * mp.cos(ph)**2), [0, 2*mp.pi])/(2*mp.pi) - 1/mp.sqrt(1 + a_num**2))

    hp, hx = sp.symbols('hp hx', real=True)
    Stf_gw = sp.Matrix([[hp, hx, 0], [hx, -hp, 0], [0, 0, 0]])
    Vz_3 = sp.Matrix([-2*a_s/D_qt, -2*b_s/D_qt, (a_s**2 + b_s**2 - 1)/D_qt])
    quad_gw = sp.simplify(-(Vz_3.T * Stf_gw * Vz_3)[0])
    hel_gw = sp.simplify(-2 / D_qt**2 * ((hp - sp.I*hx)*z_c**2 + (hp + sp.I*hx)*sp.conjugate(z_c)**2))
    var_gw = avg_S2((V3.T * Stf_gw * V3)[0]**2)

    check("P4b (Corrugated CR density matrix & BOTH helicities h_R z^2 + h_L conj(z)^2 on flat CP^1)",
          sp.trace(bar_Pi) == 1
          and sp.simplify(det_bPi - w_m*(1 - w_m)*(1 - kw2**2)) == 0
          and avg_err < mp.mpf('1e-30')
          and sp.simplify(quad_gw - hel_gw) == 0
          and sp.simplify(var_gw - sp.Rational(4, 15) * (hp**2 + hx**2)) == 0,
          "tr=1, det=w(1-w)sin^2, -V^T S^tf V = -2/(1+|z|^2)^2 [h_R z^2 + h_L zb^2], Var = (4/15)(h_+^2+h_x^2)")

    g0, g1, g2, gN = sp.symbols('g0 g1 g2 gN', real=True)
    gphi = sp.Matrix([g0, g1, g2])
    kin_ex = sp.simplify(((gphi + pvec_c * gN).T * (sp.eye(3) + pvec_c * pvec_c.T).inv() * (gphi + pvec_c * gN))[0])
    kin_id = gphi.dot(gphi) - pvec_c.dot(gphi)**2/(1+p2_n) + (p2_n/(1+p2_n))*gN**2 + (2/(1+p2_n))*pvec_c.dot(gphi)*gN
    check("P4c (Corrugated Penrose field effective kinetic action)",
          sp.simplify(kin_ex - kin_id) == 0,
          "<g_N^{ij} d_i phi d_j phi> = (delta^{ij} - S_eff^{ij}) d_i phi d_j phi + tr(S_eff)(d_N phi)^2")

    # =========================================================================
    # P5: TOP-RUNG EDDINGTON-BORN-INFELD = 3D NEW MASSIVE GRAVITY IN [M9]'S J_kappa
    # =========================================================================
    b_ebi, m1, m2, m3 = sp.symbols('b_ebi m1 m2 m3', real=True)
    L_ebi = sp.series(sp.sqrt((1 + b_ebi*m1)*(1 + b_ebi*m2)*(1 + b_ebi*m3)), b_ebi, 0, 4).removeO()
    R_e = 2*(m1 + m2 + m3)
    G2_e = m1**2 + m2**2 + m3**2
    K_NMG = (G2_e + sp.Rational(1, 4)*R_e**2) - sp.Rational(3, 8)*R_e**2
    Heron_m = m1**2 + m2**2 + m3**2 - 2*(m1*m2 + m2*m3 + m3*m1)
    c1_e, c2_e, c3_e = [sp.expand(L_ebi).coeff(b_ebi, k) for k in (1, 2, 3)]

    check("P5 (Eddington-Born-Infeld J_{-1/beta} == BHT 3D New Massive Gravity == Heron)",
          sp.simplify(c1_e - R_e/4) == 0
          and sp.simplify(c2_e + sp.Rational(1, 4)*K_NMG) == 0
          and sp.simplify(c2_e + sp.Rational(1, 8)*Heron_m) == 0
          and sp.simplify(c3_e + (m1+m2-m3)*(m2+m3-m1)*(m3+m1-m2)/16) == 0,
          "beta^1: R/4, beta^2: -(1/4)(|Ric|^2 - 3/8 R^2) = -(1/8)Heron(M), beta^3: -prod(m_i+m_j-m_k)/16")

    # =========================================================================
    # P6: SPHERICAL CAUCHY BOHMIAN QUANTUM POTENTIAL & SHARP HEISENBERG AT 9/4
    # =========================================================================
    ch_s, b_s2, d_s, u_s, th_s = sp.symbols('ch_s b_s2 d_s u_s th_s', positive=True)
    u_sc = (1 - b_s2**2) / (1 - 2*b_s2*sp.cos(ch_s) + b_s2**2)
    psi_sc = u_sc**(d_s / 2)
    Q_d = sp.simplify(-(sp.diff(psi_sc, ch_s, 2) + (d_s - 1)*sp.cot(ch_s)*sp.diff(psi_sc, ch_s)) / psi_sc)
    cos_u = (1 + b_s2**2 - (1 - b_s2**2)/u_s) / (2*b_s2)
    Q_d_u = sp.simplify(Q_d.subs(sp.sin(ch_s)**2, 1 - sp.cos(ch_s)**2).subs(sp.cos(ch_s), cos_u))
    Q_target = sp.Rational(1, 4)*d_s*((d_s + 2)*u_s**2 - 4*((1 + b_s2**2)/(1 - b_s2**2))*u_s - (d_s - 2))

    x_par = ((1 + b_s2**2)*sp.cos(th_s) + 2*b_s2) / (1 + 2*b_s2*sp.cos(th_s) + b_s2**2)
    mob_id = sp.simplify(u_sc.subs(sp.cos(ch_s), x_par)**2 * (1 - x_par**2) - sp.sin(th_s)**2)

    Ex_S3 = b_s2 * (3 - b_s2**2) / 2
    Var_S3 = sp.simplify(1 - Ex_S3**2)
    EQ_S3 = sp.Rational(27, 4) * b_s2**2 / (1 - b_s2**2)**2
    heis_S3 = sp.simplify(Var_S3 * EQ_S3 / Ex_S3**2)

    b_tiny = mp.mpf('0.01')
    ex_n = mp.quad(lambda th: (((1+b_tiny**2)*mp.cos(th)+2*b_tiny)/(1+2*b_tiny*mp.cos(th)+b_tiny**2))*(2/mp.pi)*mp.sin(th)**2, [0, mp.pi])
    ex2_n = mp.quad(lambda th: (((1+b_tiny**2)*mp.cos(th)+2*b_tiny)/(1+2*b_tiny*mp.cos(th)+b_tiny**2))**2*(2/mp.pi)*mp.sin(th)**2, [0, mp.pi])
    eq_n = mp.mpf(27)/4 * b_tiny**2 / (1 - b_tiny**2)**2
    sharp_tiny = (1 - ex2_n) * eq_n / ex_n**2

    check("P6a (General-d Bohmian quantum potential & Fisher ladder E[Q] = (d/4)rung(d)sinh^2 r)",
          sp.simplify(Q_d_u - Q_target) == 0 and mob_id == 0,
          "Q_Bohm = (d/4)((d+2)u^2 - 4cosh(r)u - (d-2)); u_b^2 sin^2 chi = sin^2 theta")
    check("P6b (S^3 polynomial mean E[x]=b(3-b^2)/2 & sharp Heisenberg-CR saturating 9/4 = rung(3))",
          abs(ex_n - b_tiny*(3 - b_tiny**2)/2) < mp.mpf('1e-30')
          and sp.limit(heis_S3, b_s2, 1) == sp.Rational(81, 16)
          and abs(sharp_tiny - mp.mpf(9)/4) < mp.mpf('1e-3'),
          f"sharp(b=0.01)={mp.nstr(sharp_tiny,8)} -> 9/4=rung(3); b->1^- gives 81/16=rung(3)^2")

    # =========================================================================
    # P7: HURWITZ D4 LATTICE = 4D PLATEAU 120-DEG SOAP FOAM + TWISTOR OCTAHEDRON
    #     + ONE-LINE ANALYTIC WILSON-FERMION POSITIVITY OBSTRUCTION (ROW 163)
    # =========================================================================
    roots_D4 = [tuple(si if k==i else (sj if k==j else 0) for k in range(4))
                for i in range(4) for j in range(i+1, 4) for si in (-1, 1) for sj in (-1, 1)]
    intra = [r for r in roots_D4 if r[3] == 0]
    fwd = [r for r in roots_D4 if r[3] == 1]
    bwd = [r for r in roots_D4 if r[3] == -1]
    adj_24 = [(a, b) for i, a in enumerate(roots_D4) for b in roots_D4[i+1:] if sum(a[k]*b[k] for k in range(4)) == 1]
    dot_fcc = sorted(set(sum(a[k]*b[k] for k in range(3)) for a in intra for b in intra if a != b))

    def qmul(p, q):
        a, b, c, d = p; e, f, g, h = q
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    def qconj(p):
        return (p[0], -p[1], -p[2], -p[3])

    hurw_units = [tuple(sp.Integer(sgn if k == idx else 0) for k in range(4)) for idx in range(4) for sgn in (-1, 1)]
    hurw_units += [(sp.Rational(s0,2), sp.Rational(s1,2), sp.Rational(s2,2), sp.Rational(s3,2))
                   for s0 in (-1,1) for s1 in (-1,1) for s2 in (-1,1) for s3 in (-1,1)]
    i_q = (sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0))
    hopf_imgs = {}
    for q in hurw_units:
        v3 = qmul(qmul(q, i_q), qconj(q))[1:]
        hopf_imgs[v3] = hopf_imgs.get(v3, 0) + 1

    I2 = sp.eye(2)
    g4 = sp.BlockMatrix([[Z2, I2], [I2, Z2]]).as_explicit()
    gj = [sp.BlockMatrix([[Z2, -sp.I*s], [sp.I*s, Z2]]).as_explicit() for s in (s1, s2, s3)]
    r_w, C_s, S1, S2, S3 = sp.symbols('r_w C_s S1 S2 S3', real=True)
    A_d4 = sp.simplify(g4 * (2*r_w*C_s*sp.eye(4) - sp.sqrt(2)*C_s*g4 - sp.I*sp.sqrt(2)*(S1*gj[0] + S2*gj[1] + S3*gj[2])))

    check("P7a (Hurwitz D4 = 12 FCC + 6 fwd + 6 bwd; 120-deg Plateau foam in 4D & 3D)",
          len(intra) == 12 and len(fwd) == 6 and len(bwd) == 6
          and len(adj_24) == 96 and max(dot_fcc) == 1,
          "24-cell (96 ridges) & 3D FCC rhombic dodecahedron both have exact 120-deg dihedral angles")
    check("P7b (24 Hurwitz units Hopf-project onto 6 octahedron vertices with mult 4)",
          len(hopf_imgs) == 6 and all(cnt == 4 for cnt in hopf_imgs.values())
          and set(r[:3] for r in fwd) == set(hopf_imgs.keys()),
          "Exact match between 6 forward 45-deg crossing bonds and Hopf image of 24 Hurwitz units")
    check("P7c (One-line analytic proof of Row 163 Hurwitz Wilson-fermion obstruction)",
          sp.simplify(A_d4.H - A_d4) == sp.zeros(4)
          and sp.simplify((A_d4 + sp.sqrt(2)*C_s*sp.eye(4))**2 - (4*r_w**2*C_s**2 + 2*(S1**2+S2**2+S3**2))*sp.eye(4)) == sp.zeros(4),
          "spec(A) = -sqrt(2)C +/- sqrt(4 r^2 C^2 + 2|S|^2) => indefinite for every r whenever |S| > 0")

    # =========================================================================
    # P8: ALL-HELICITY (s = 0, 1, 2) INTER-LEAF SHANNON INFORMATION, (E4, E2),
    #     [M4] DETERMINANT LOCK, & KS LEDGER ROW 40 LOG CANCELLATION
    # =========================================================================
    def I_hel(u, s_val):
        Nmax = int(120 / float(u)) + 50
        if s_val == 0:
            return -mp.mpf('0.5') * mp.fsum(n**2 * mp.log(1 - mp.exp(-2*n*u)) for n in range(1, Nmax))
        return -mp.mpf('0.5') * mp.fsum(2*(n**2 - s_val**2) * mp.log(1 - mp.exp(-2*n*u)) for n in range(s_val+1, Nmax))

    def R0_poly(u):
        s = mp.mpf(0)
        for m in range(1, 35):
            am = 2*m*mp.pi**2 / u
            if am > 120:
                break
            q = mp.exp(-am)
            s += am**2*(-mp.log(1 - q)) + 2*am*mp.polylog(2, q) + 2*mp.polylog(3, q)
        return -s / (8 * mp.pi**2)

    def R_eta(u):
        s = mp.mpf(0)
        for m in range(1, 35):
            am = 2*m*mp.pi**2 / u
            if am > 120:
                break
            s += mp.log(1 - mp.exp(-am))
        return s

    def E2_fn(u):
        Nmax = int(120 / float(u)) + 50
        return 1 - 24 * mp.fsum(n * mp.exp(-2*n*u) / (1 - mp.exp(-2*n*u)) for n in range(1, Nmax))

    def E4_fn(u):
        Nmax = int(120 / float(u)) + 50
        return 1 + 240 * mp.fsum(n**3 * mp.exp(-2*n*u) / (1 - mp.exp(-2*n*u)) for n in range(1, Nmax))

    u_chk = mp.mpf('1.0')
    err_I0 = abs(I_hel(u_chk, 0) - (mp.pi**4/(720*u_chk**3) - mp.zeta(3)/(8*mp.pi**2) + u_chk/240 + R0_poly(u_chk)))
    err_I1 = abs(I_hel(u_chk, 1) - (mp.pi**4/(360*u_chk**3) - mp.pi**2/(12*u_chk) - mp.mpf('0.5')*mp.log(u_chk/mp.pi)
                                    - mp.zeta(3)/(4*mp.pi**2) + mp.mpf(11)/120*u_chk + 2*R0_poly(u_chk) + R_eta(u_chk)))
    err_I2 = abs((I_hel(u_chk, 2) + 3*mp.log(1 - mp.exp(-2*u_chk)))
                 - (mp.pi**4/(360*u_chk**3) - mp.pi**2/(3*u_chk) - 2*mp.log(u_chk/mp.pi)
                    - mp.zeta(3)/(4*mp.pi**2) + mp.mpf(41)/120*u_chk + 2*R0_poly(u_chk) + 4*R_eta(u_chk)))

    u_sm = mp.mpf('0.001')
    ln_det_P1_TT = mp.zeta(3)/(2*mp.pi**2) - 4*mp.log(2) - 4*mp.log(mp.pi)
    const_M4 = -mp.mpf('0.5') * (ln_det_P1_TT + 10*mp.log(2))
    I2_sm = (mp.pi**4/(360*u_sm**3) - mp.pi**2/(3*u_sm) - 2*mp.log(u_sm/mp.pi)
             - mp.zeta(3)/(4*mp.pi**2) + mp.mpf(41)/120*u_sm - 3*mp.log(1 - mp.exp(-2*u_sm)))
    err_M4_lock = abs(I2_sm - (mp.pi**4/(360*u_sm**3) - mp.pi**2/(3*u_sm) - 5*mp.log(u_sm)
                               + const_M4 + mp.mpf(401)/120*u_sm - u_sm**2/2))

    I_r40_sm = (4*(mp.pi**4/(720*u_sm**3) - mp.zeta(3)/(8*mp.pi**2) + u_sm/240)
                + 4*(mp.mpf('0.5')*mp.log(mp.pi/u_sm) - mp.pi**2/(12*u_sm)) + u_sm/3
                + 2*mp.log(1 - mp.exp(-2*u_sm)) + 4*mp.log(1 + mp.exp(-2*u_sm)))
    err_r40 = abs(I_r40_sm - (mp.pi**4/(180*u_sm**3) - mp.pi**2/(3*u_sm) - mp.zeta(3)/(2*mp.pi**2)
                              + 6*mp.log(2) + 2*mp.log(mp.pi) - mp.mpf(113)/20*u_sm + mp.mpf(7)/3*u_sm**2))

    u_d = mp.mpf('0.7')
    Nmax_d = int(120 / float(u_d)) + 50
    dI1_num = -2 * mp.fsum(n*(n**2-1)*mp.exp(-2*n*u_d)/(1-mp.exp(-2*n*u_d)) for n in range(2, Nmax_d))
    err_E2_E4 = abs(dI1_num - (mp.mpf(11)/120 - E4_fn(u_d)/120 - E2_fn(u_d)/12)) + abs(E2_fn(mp.pi) - 3/mp.pi)

    check("P8a (Exact E4/E2 modular formulas for s = 0, 1, 2 inter-leaf information)",
          err_I0 < mp.mpf('1e-36') and err_I1 < mp.mpf('1e-36') and err_I2 < mp.mpf('1e-36') and err_E2_E4 < mp.mpf('1e-36'),
          f"max modular err = {mp.nstr(max(err_I0, err_I1, err_I2, err_E2_E4), 5)}")
    check("P8b (Spin-2 I^(2) matches -5 ln u & -(1/2)ln det(2 P1|_TT) from [M4]; Row 40 kills ln u)",
          err_M4_lock < mp.mpf('1e-12') and err_r40 < mp.mpf('1e-11'),
          f"M4 lock err={mp.nstr(err_M4_lock,5)}, Row 40 zero-log err={mp.nstr(err_r40,5)}")

    # =========================================================================
    # P9: FLAMM & KERR DORAN LEAF IN CP^3 + ROW 80 FAST-SPIN KERR IN E^4
    # =========================================================================
    M_s, rho_s, th_f = sp.symbols('M_s rho_s th_f', positive=True)
    ks_f = sp.sqrt(2*M_s) / rho_s**sp.Rational(3, 2)
    Kf = sp.diag(-ks_f/2, ks_f, ks_f)
    T1f = sp.trace(Kf)*sp.eye(3) - Kf
    tau_f = sp.simplify(sp.Rational(1, 4)*(T1f[0,0]*sp.cos(th_f)**2 + T1f[1,1]*sp.sin(th_f)**2))
    check("P9a (Flamm throat twistor Levi trace == kappa_Hawking = 2pi T_H in radial plane)",
          sp.simplify(tau_f.subs({rho_s: 2*M_s, th_f: 0}) - 1/(4*M_s)) == 0
          and sp.simplify(tau_f.subs({rho_s: 2*M_s, th_f: sp.pi/2}) - 1/(16*M_s)) == 0,
          "tau(2M, theta) = (1 + 3 cos^2 theta)/(16M); radial=1/(4M)=kappa_H, 4:1 anisotropy")

    r_k, a_k, x_k, rp_k = sp.symbols('r_k a_k x_k rp_k', positive=True)
    Sig_k = r_k**2 + a_k**2 * x_k**2
    beta_sq_k = 2*M_s*r_k*a_k**2*(1 - x_k**2) / (Sig_k*(r_k**2 + a_k**2))
    beta_hor_eq = sp.simplify(sp.sqrt(beta_sq_k.subs(2*M_s*r_k, r_k**2 + a_k**2).subs({r_k: rp_k, x_k: 0})))
    lam_ext = sp.simplify((sp.sqrt(1 + sp.Rational(1, 4)) + sp.Rational(1, 2))**2)
    phi_gold = (1 + sp.sqrt(5)) / 2
    R_eq_sq_k = r_k**2 + a_k**2 + 2*M_s*a_k**2 / r_k
    sl_eq_sq_k = sp.simplify(sp.diff(R_eq_sq_k, r_k)**2 / (4 * r_k**2))

    s_p, c2_p, a3_p = sp.symbols('s_p c2_p a3_p', real=True)
    r1_p, r2_p = s_p + a3_p*s_p**3, c2_p*s_p**2
    gss_p = sp.series(sp.diff(r1_p, s_p)**2 + sp.diff(r2_p, s_p)**2, s_p, 0, 4).removeO()
    gpp_p = sp.series(r1_p**2 + 4*r2_p**2, s_p, 0, 5).removeO()
    sol_p = sp.solve([sp.expand(gss_p).coeff(s_p, 2), sp.expand(gpp_p).coeff(s_p, 4) - sp.Rational(1, 6)], [a3_p, c2_p])

    def rhs_ext_E4(x_v, y_v):
        psi = y_v[0]
        R = 2.0 * np.sqrt(max(1.0 - x_v**2, 0.0) / (1.0 + x_v**2))
        Rp = 4.0 * x_v / (1.0 + x_v**2)**2
        ds_dx = -np.sqrt((1.0 + x_v**2) / max(1.0 - x_v**2, 1e-15))
        c, sn = np.cos(psi), np.sin(psi)
        A = R**2 * (sn**2 + 0.25*c**2)
        B = -1.5 * R * Rp * sn * c
        C = Rp**2 * (c**2 + 0.25*sn**2) - 1.0
        return [((-B + np.sqrt(B**2 - 4*A*C)) / (2*A)) * ds_dx]

    sol_ode_ext = solve_ivp(rhs_ext_E4, [1.0 - 1e-6, 0.0], [0.5*2.0*np.sqrt(1e-6)], max_step=1e-3, rtol=1e-10, atol=1e-12)

    check("P9b (Exact Kerr shear beta_max=a/r_+, golden ratio at extremal, & equatorial E^3 slope <= 1)",
          beta_hor_eq == a_k / rp_k
          and sp.simplify(lam_ext - phi_gold**2) == 0
          and sp.simplify(sl_eq_sq_k - (1 - M_s*a_k**2/r_k**3)**2) == 0,
          "beta_max = a/r_+ <= 1; extremal lam_+ = phi^2; (dR_eq/ds)^2 = (1 - M a^2/r^3)^2 <= 1")
    check("P9c (Row 80: Smooth E^4 (k=1,2) embedding of extremal Kerr horizon pole->equator)",
          (sp.Rational(-1, 24), sp.Rational(1, 4)) in sol_p and sol_ode_ext.success and abs(sol_ode_ext.t[-1]) < 1e-12,
          f"pole jet (a3=-1/24, c2=1/4) matches K_hor=-1/2; ODE reaches equator psi={sol_ode_ext.y[0,-1]:.5f} rad")

    # =========================================================================
    # C1-C4: NEGATIVE CONTROLS (MUST DETECT BREAKING!)
    # =========================================================================
    check("C1 (Control: wrong DeWitt sign breaks Flamm curl/shear balance)",
          sp.simplify(sp.trace(Kf**2) + sp.trace(Kf)**2) != 0,
          "sum |K|^2 + (tr K)^2 != 0 on Flamm (R = 0 needs minus sign)")

    err_C2 = abs(I_hel(u_chk, 2) - (mp.pi**4/(360*u_chk**3) - mp.pi**2/(3*u_chk) - 2*mp.log(u_chk/mp.pi)
                                    - mp.zeta(3)/(4*mp.pi**2) + mp.mpf(41)/120*u_chk + 2*R0_poly(u_chk) + 4*R_eta(u_chk)))
    check("C2 (Control: physical I^(2) without 6 Killing modes breaks pure modularity)",
          err_C2 > mp.mpf('0.4'),
          f"discrepancy = {mp.nstr(err_C2, 6)} (= 3|ln(1-e^-2)|)")

    roots_Z4 = [tuple(sgn if k == idx else 0 for k in range(4)) for idx in range(4) for sgn in (-1, 1)]
    max_dot_Z4 = max(sum(a[k]*b[k] for k in range(4)) for a in roots_Z4 for b in roots_Z4 if a != b)
    A_Z4_proj = g4 * (sp.eye(4) - g4)
    check("C3 (Control: hypercubic Z^4 is 90-deg non-Plateau & its r=1 link IS a projector)",
          max_dot_Z4 == 0 and sp.simplify(A_Z4_proj**2 + 2*A_Z4_proj) == sp.zeros(4),
          "Z^4 adjacent dot=0 (90 deg, not 120 deg); g4(1-g4) has clean projector eigs {0, 0, -2, -2}")

    sl_E3_ext_max = 16 * (sp.sqrt(3)/3)**2 / ((sp.sqrt(3)/3)**2 + 1)**4
    check("C4 (Control: axisymmetric E^3 extremal Kerr horizon violates (dR/ds)^2 <= 1)",
          sp.simplify(sl_E3_ext_max - sp.Rational(27, 16)) == 0 and float(sl_E3_ext_max) > 1.0,
          f"max (dR_circ/ds)^2 in E^3 = 27/16 = {float(sl_E3_ext_max):.4f} > 1 (fails E^3, passes E^4)")

    print("=" * 78)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS, {FAIL_COUNT} FAIL")
    print("=" * 78)
    sys.exit(0 if FAIL_COUNT == 0 else 1)


if __name__ == "__main__":
    main()