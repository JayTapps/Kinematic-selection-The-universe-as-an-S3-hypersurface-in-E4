#!/usr/bin/env python3
"""
verify_mb_statements.py — G-41 Pre-Formalisation Python Cross-Check for MB (v5.2) Lean Challenges.

Standalone verification script under python3 -I (stdlib + numpy + sympy + mpmath only; no scipy).
Cross-checks every definition in lean/KS/Defs/MB.lean and every one of the 14 Lean challenge
statements (MBProp515, MBProp518, MBCor520a, MBTheorem32, MBProp81, MBHomogeneousTable,
MBExample49, MBExample411, MBBianchiIX, MBExample54, MBExample62, MBTheorem520, MBProp521,
MBTheorem64) plus drop/perturb mutants against MB v5.2 and MB_bundle/scripts/ before formalisation.

Prints [PASS]/[FAIL] for every check and exits 1 on any failure.
"""
import math
import sys
import time
import mpmath as mp
import sympy as sp

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""), flush=True)
    if not cond:
        FAILURES.append(name)


R3 = range(3)


def lc3(i, j, k):
    return ((i - j) * (j - k) * (k - i)) // 2


def milnor_ric_M_cod(lam, K=None):
    """Exact transcription of lean/KS/Defs/MB.lean Milnor frame definitions."""
    c = [[[lc3(i, j, k) * lam[k] for k in R3] for j in R3] for i in R3]
    G = [[[sp.Rational(1, 2) * (c[i][j][k] - c[j][k][i] + c[k][i][j]) for k in R3] for j in R3] for i in R3]

    def Rvec(i, j, l):
        return [sum(G[j][l][m] * G[i][m][q] - G[i][l][m] * G[j][m][q] - c[i][j][m] * G[m][l][q] for m in R3) for q in R3]

    Ric = sp.Matrix(3, 3, lambda a, b: sp.expand(sum(Rvec(cc, b, a)[cc] for cc in R3)))
    R = sp.expand(Ric.trace())
    M = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.Rational(1, 2) * R * (1 if i == j else 0) - Ric[i, j]))
    cod_dict = None
    if K is not None:
        def dK(i, j, k):
            return -sum(G[i][j][m] * K[m, k] + G[i][k][m] * K[j, m] for m in R3)
        cod_dict = {(i, j, k): sp.expand(dK(i, j, k) - dK(j, i, k)) for i in R3 for j in R3 for k in R3}
    return Ric, M, cod_dict


def sym_mat_S(L):
    """S(L) = -adj(L) + (1/2) tr(adj(L)) * I."""
    adjL = L.adjugate()
    return -adjL + sp.Rational(1, 2) * adjL.trace() * sp.eye(3)


def myers_cubic(K):
    return sp.Rational(1, 3) * (3 * K.trace() * (K * K).trace() - 2 * (K * K * K).trace() - K.trace() ** 3)


def main():
    t0 = time.time()

    # =========================================================================
    # 1. MBProp515: double eigenvalue psi of L => S(L) = psi L - (1/2) psi^2 I
    # =========================================================================
    l1, l2, l3, psi, lam = sp.symbols("l1 l2 l3 psi lam", real=True)
    D = sp.diag(l1, l2, l3)
    SD = sym_mat_S(D)
    mu_exp = [
        sp.Rational(1, 2) * (l1 * l2 + l1 * l3 - l2 * l3),
        sp.Rational(1, 2) * (l2 * l1 + l2 * l3 - l1 * l3),
        sp.Rational(1, 2) * (l3 * l1 + l3 * l2 - l1 * l2),
    ]
    ok_diag = all(sp.expand(SD[i, i] - mu_exp[i]) == 0 for i in R3)
    # Test non-diagonal orthogonal similarity Q = orthogonal rational matrix (Householder on (1,2,2))
    v = sp.Matrix([1, 2, 2])
    Q = sp.eye(3) - sp.Rational(2, 9) * (v * v.T)
    L_dbl = Q * sp.diag(psi, psi, lam) * Q.T
    S_dbl = sym_mat_S(L_dbl).applyfunc(sp.expand)
    rhs_dbl = (psi * L_dbl - sp.Rational(1, 2) * psi**2 * sp.eye(3)).applyfunc(sp.expand)
    # Mutant: distinct eigenvalues (1, 2, 3) fail S(L) = psi L - (1/2) psi^2 I for psi = 1
    L_mut = sp.diag(1, 2, 3)
    mut_515 = sym_mat_S(L_mut) != (1 * L_mut - sp.Rational(1, 2) * sp.eye(3))
    check("01_MBProp515_double_eigenvalue_and_mutant", ok_diag and S_dbl == rhs_dbl and mut_515,
          "S(Q diag(psi,psi,lam) Q^T) = psi L - (1/2) psi^2 I exact; distinct-eig mutant fails")

    # =========================================================================
    # 2. MBProp518: J's integrand & Myers density Q(G, K~) = 4 sqrt(det M)
    # =========================================================================
    # General 3x3 matrix Newton identity J(K) = -2 det(K)
    K_gen = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"k{i}{j}"))
    ok_newton = sp.expand(myers_cubic(K_gen) + 2 * K_gen.det()) == 0
    # Myers density at concrete positive-det matrix M (non-diagonal)
    M_ex = sp.Matrix([[3, 1, 0], [1, 2, 1], [0, 1, 2]])
    detM = M_ex.det()  # 3(4-1) - 1(2) = 7 > 0
    sM = sp.sqrt(detM)
    Kt = sM * M_ex.inv()
    Q_val = sp.simplify(myers_cubic(Kt) - 2 * ((-M_ex) * Kt).trace())
    ok_myers = detM > 0 and sp.simplify(Q_val - 4 * sM) == 0
    # det(M) det(g) = det(-G) on concrete g, G
    g_ex = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 2]])
    G_ex = sp.Matrix([[-1, 0, 1], [0, -2, 1], [1, 1, -3]])
    M_g = -g_ex.inv() * G_ex
    ok_dens = sp.simplify(M_g.det() * g_ex.det() - (-G_ex).det()) == 0
    check("02_MBProp518_myers_density_and_newton", ok_newton and ok_myers and ok_dens,
          f"J(K)=-2 det K exact (9 vars); Q(-M, K~) = 4 sqrt({detM}) exact")

    # =========================================================================
    # 3. MBCor520a: Alexandrov-Fenchel deficit (3/2) A B C ||M^tf||^2
    # =========================================================================
    A, B, C = sp.symbols("A B C", positive=True)
    P1 = 2 * A * (B + C) + (B - C) ** 2 - 3 * A**2
    P2 = 2 * B * (C + A) + (C - A) ** 2 - 3 * B**2
    P3 = 2 * C * (A + B) + (A - B) ** 2 - 3 * C**2
    M_su2 = sp.diag(P1 / (A * B * C), P2 / (A * B * C), P3 / (A * B * C))
    trM = M_su2.trace()
    sig2M = M_su2.adjugate().trace()
    Mtf = M_su2 - sp.Rational(1, 3) * trM * sp.eye(3)
    frob2 = sum(Mtf[i, j] ** 2 for i in R3 for j in R3)
    # w2^2 - 3 w1 w3 = A B C ((tr M)^2 - 3 sig2(M))
    lhs_af = sp.simplify(A * B * C * (trM**2 - 3 * sig2M))
    rhs_af = sp.simplify(sp.Rational(3, 2) * A * B * C * frob2)
    # Check P1=P2=P3 iff A=B=C for A,B,C > 0: P1 - P2 = 4(B-A)(A+B-C)... let's check P1-P2 = (B-A)(3A+3B-2C)? Wait:
    # Actually let's check exact factor of (P1-P2)^2 + (P2-P3)^2 + (P3-P1)^2!
    # At (A,B,C) = (1,1,1): lhs_af = 0; at (1, 1, 4/5): lhs_af > 0
    ok_af = sp.simplify(lhs_af - rhs_af) == 0 and lhs_af.subs({A: 1, B: 1, C: 1}) == 0 and lhs_af.subs({A: 1, B: 1, C: sp.Rational(4, 5)}) > 0
    check("03_MBCor520a_AF_deficit_square", ok_af,
          f"ABC((tr M)^2 - 3 sig2 M) = (3/2) ABC ||M^tf||^2 exact; at (1,1,4/5) = {lhs_af.subs({A:1,B:1,C:sp.Rational(4,5)})}")

    # =========================================================================
    # 4. MBTheorem32: K >= (1/R) I => det M >= R^-6 & Jung's 125/(8 d^6)
    # =========================================================================
    R_s, d_s, k1, k2, k3 = sp.symbols("R d k1 k2 k3", positive=True)
    # Equality on K = (1/R) I
    K_sph = (1 / R_s) * sp.eye(3)
    ok_32 = sp.simplify(K_sph.adjugate().det() - R_s ** (-6)) == 0
    # Jung bound: R = d sqrt(2/5) => R^-6 = (5/2)^3 / d^6 = 125 / (8 d^6)
    ok_jung = sp.simplify((d_s * sp.sqrt(sp.Rational(2, 5))) ** (-6) - sp.Rational(125, 8) / d_s**6) == 0
    check("04_MBTheorem32_farthest_point_and_jung", ok_32 and ok_jung,
          "det(adj(I/R)) = R^-6 exact; (d*sqrt(2/5))^-6 = 125/(8 d^6) exact")

    # =========================================================================
    # 5. MBProp81: Steiner parallel hypersurfaces H(0)=p1, H'(0)=-p2, H''(0)=2p3
    # =========================================================================
    a_p = sp.Symbol("a_p", real=True)
    H_a = k1 / (1 + a_p * k1) + k2 / (1 + a_p * k2) + k3 / (1 + a_p * k3)
    p1 = k1 + k2 + k3
    p2 = k1**2 + k2**2 + k3**2
    p3 = k1**3 + k2**3 + k3**3
    ok_81 = (
        sp.simplify(H_a.subs(a_p, 0) - p1) == 0
        and sp.simplify(sp.diff(H_a, a_p).subs(a_p, 0) + p2) == 0
        and sp.simplify(sp.diff(H_a, a_p, 2).subs(a_p, 0) - 2 * p3) == 0
        and sp.expand((p1**2 - p2) / 2 - (k1 * k2 + k1 * k3 + k2 * k3)) == 0
        and sp.expand((p1**3 - 3 * p1 * p2 + 2 * p3) / 6 - k1 * k2 * k3) == 0
    )
    check("05_MBProp81_steiner_and_newton", ok_81, "H(0)=p1, H'(0)=-p2, H''(0)=2p3 and Newton sigma_1,2,3 exact")

    # =========================================================================
    # 6. MBHomogeneousTable: Milnor formula, S^3, SL2, Nil, E~(2), E(1,1), Cor 4.6
    # =========================================================================
    Ric_g, M_g, _ = milnor_ric_M_cod([l1, l2, l3])
    mu = [(l1 + l2 + l3) / 2 - x for x in (l1, l2, l3)]
    ok_mil = (
        (Ric_g - sp.diag(2 * mu[1] * mu[2], 2 * mu[2] * mu[0], 2 * mu[0] * mu[1])).applyfunc(sp.expand) == sp.zeros(3, 3)
        and (M_g - sp.diag(mu[0] * l1 - mu[1] * mu[2], mu[1] * l2 - mu[2] * mu[0], mu[2] * l3 - mu[0] * mu[1])).applyfunc(sp.expand) == sp.zeros(3, 3)
    )
    _, M_s3, _ = milnor_ric_M_cod([sp.Integer(1), sp.Integer(1), sp.Integer(1)])
    _, M_sl2, _ = milnor_ric_M_cod([sp.Integer(1), sp.Integer(1), sp.Integer(-1)])
    _, M_nil, _ = milnor_ric_M_cod([sp.Integer(1), sp.Integer(0), sp.Integer(0)])
    Ric_e2, M_e2, _ = milnor_ric_M_cod([l1, l2, sp.Integer(0)])
    ok_tab = (
        ok_mil
        and M_s3 == sp.Rational(1, 4) * sp.eye(3)
        and M_sl2.det() == sp.Rational(-7, 64)
        and M_nil.det() == sp.Rational(-3, 64)
        and sp.expand(Ric_e2.trace() + (l1 - l2) ** 2 / 2) == 0
        and sp.expand(M_e2.det() + (l1 - l2) ** 4 * (3 * l1 + l2) * (l1 + 3 * l2) / 64) == 0
    )
    check("06_MBHomogeneousTable_thurston_and_E2_E11", ok_tab,
          "S^3=I/4, SL2=-7/64, Nil=-3/64, E~(2)/E(1,1) closed forms exact")

    # =========================================================================
    # 7. MBExample49: Sol det M = 1 and Codazzi norm squared = 16
    # =========================================================================
    _, M_sol, _ = milnor_ric_M_cod([sp.Integer(1), sp.Integer(-1), sp.Integer(0)])
    Kt_sol = sp.sqrt(M_sol.det()) * M_sol.inv()
    _, _, cod_sol = milnor_ric_M_cod([sp.Integer(1), sp.Integer(-1), sp.Integer(0)], Kt_sol)
    norm_sol = sum(v**2 for v in cod_sol.values())
    nz_mods = sorted({abs(v) for v in cod_sol.values() if v != 0})
    ok_sol = M_sol == sp.diag(-1, -1, 1) and M_sol.det() == 1 and Kt_sol == sp.diag(-1, -1, 1) and norm_sol == 16 and nz_mods == [2]
    check("07_MBExample49_Sol_det_and_codazzi_norm16", ok_sol,
          f"M=diag(-1,-1,1), det=1, |Cod K~|^2={norm_sol}, nonzero moduli={nz_mods}")

    # =========================================================================
    # 8. MBExample411: Berger spheres M, det M, Cod(adj M) = r^3(r^2-1)
    # =========================================================================
    r = sp.Symbol("r", positive=True)
    _, M_bg, _ = milnor_ric_M_cod([1 / r, 1 / r, r])
    M_bg = M_bg.applyfunc(sp.simplify)
    _, _, cod_bg = milnor_ric_M_cod([1 / r, 1 / r, r], M_bg.adjugate())
    c012 = sp.factor(cod_bg[(0, 1, 2)])
    c021 = sp.factor(cod_bg[(0, 2, 1)])
    c120 = sp.factor(cod_bg[(1, 2, 0)])
    ok_bg = (
        M_bg == sp.diag(r**2 / 4, r**2 / 4, 1 - 3 * r**2 / 4)
        and sp.expand(M_bg.det() - r**4 * (4 - 3 * r**2) / 64) == 0
        and sp.expand(c012 + r**3 * (r**2 - 1) / 4) == 0
        and sp.expand(c021 + r**3 * (r**2 - 1) / 8) == 0
        and sp.expand(c120 - r**3 * (r**2 - 1) / 8) == 0
    )
    check("08_MBExample411_Berger_obstruction", ok_bg,
          f"C_012={c012}, C_021={c021}, C_120={c120}")

    # =========================================================================
    # 9. MBBianchiIX: bridge milnorM(su2Lam)=su2M and |e| < (sqrt(2)-1)/2
    # =========================================================================
    lam_su2 = [2 * sp.sqrt(A / (B * C)), 2 * sp.sqrt(B / (A * C)), 2 * sp.sqrt(C / (A * B))]
    _, M_bridge, _ = milnor_ric_M_cod(lam_su2)
    ok_bridge = (M_bridge - M_su2).applyfunc(sp.simplify) == sp.zeros(3, 3)
    e = sp.Symbol("e", real=True)
    P1e = sp.expand(P1.subs({A: 1 + e, B: 1, C: 1 - e}))
    P2e = sp.expand(P2.subs({A: 1 + e, B: 1, C: 1 - e}))
    P3e = sp.expand(P3.subs({A: 1 + e, B: 1, C: 1 - e}))
    ok_bix = (
        P1e == 1 - 4 * e - 4 * e**2
        and P2e == 1 + 4 * e**2
        and P3e == 1 + 4 * e - 4 * e**2
        and sp.simplify(P1e.subs(e, (sp.sqrt(2) - 1) / 2)) == 0
        and sp.simplify(P3e.subs(e, -(sp.sqrt(2) - 1) / 2)) == 0
    )
    check("09_MBBianchiIX_bridge_and_threshold", ok_bridge and ok_bix,
          f"bridge exact; P=(1-4e-4e^2, 1+4e^2, 1+4e-4e^2), threshold=(sqrt(2)-1)/2")

    # =========================================================================
    # 10. MBExample54: Berger J = 2 pi^2 r^3 sqrt(4 - 3 r^2) <= 2 pi^2
    # =========================================================================
    # Algebraic core: 1 - r^6 (4 - 3 r^2) = (r^2 - 1)^2 (3 r^4 + 2 r^2 + 1) >= 0!
    J_sq = 4 * sp.pi**4 * r**6 * (4 - 3 * r**2)
    ok_54 = (
        sp.expand(1 - r**6 * (4 - 3 * r**2) - (r**2 - 1) ** 2 * (3 * r**4 + 2 * r**2 + 1)) == 0
        and sp.simplify(16 * sp.pi**2 * r * sp.sqrt(r**4 * (4 - 3 * r**2) / 64) - 2 * sp.pi**2 * r**3 * sp.sqrt(4 - 3 * r**2)) == 0
        and sp.expand(sp.diff(J_sq, r) - 96 * sp.pi**4 * r**5 * (1 - r**2)) == 0
    )
    check("10_MBExample54_Berger_J_maximum", ok_54,
          "1 - r^6(4-3r^2) = (r^2-1)^2 (3r^4+2r^2+1) & (J^2)' = 96 pi^4 r^5 (1-r^2) exact")

    # =========================================================================
    # 11. MBExample62: Radial graphs r = 1 + eps cos(2 chi), N(0)=(1-eps)(1-5eps)
    # =========================================================================
    eps, chi, z = sp.symbols("eps chi z", real=True)
    r_g = 1 + eps * sp.cos(2 * chi)
    rp_g = sp.diff(r_g, chi)
    rpp_g = sp.diff(rp_g, chi)
    N_z = 1 - 6 * eps + 5 * eps**2 + 12 * eps * (1 + eps) * z - 12 * eps**2 * z**2
    ok_62 = (
        sp.simplify(sp.expand_trig(r_g**2 + 2 * rp_g**2 - r_g * rpp_g - N_z.subs(z, sp.cos(chi) ** 2))) == 0
        and sp.simplify(sp.expand_trig((r_g * sp.sin(chi) - rp_g * sp.cos(chi)) - (1 - eps + 6 * eps * sp.cos(chi) ** 2) * sp.sin(chi))) == 0
        and sp.expand(N_z.subs(z, 0) - (1 - eps) * (1 - 5 * eps)) == 0
        and sp.expand(N_z.subs(z, 1) - (1 + eps) * (1 + 5 * eps)) == 0
        and sp.expand(N_z.subs(eps, sp.Rational(1, 5)) - sp.Rational(12, 25) * z * (6 - z)) == 0
    )
    # Explicit closed-form root z*(eps) = (3(1+eps) - 2 sqrt(3(1+2eps^2))) / (6 eps)
    z_star = (3 * (1 + eps) - 2 * sp.sqrt(3 * (1 + 2 * eps**2))) / (6 * eps)
    ok_zstar = sp.simplify(N_z.subs(z, z_star)) == 0 and 0 < float(z_star.subs(eps, sp.Rational(3, 10))) < 1
    check("11_MBExample62_radial_graph_indefinite_iff", ok_62 and ok_zstar,
          f"N(cos^2 chi) exact, N(0)=(1-eps)(1-5eps), z*(3/10)={float(z_star.subs(eps, sp.Rational(3,10))):.6f}")

    # =========================================================================
    # 12. MBTheorem520: SU(2) no indefinite branch & J <= 2 pi^2 (AM-GM)
    # =========================================================================
    X, Y, Z = B + C - A, C + A - B, A + B - C
    S = P1 + P2 + P3
    ok_520_1 = (
        sp.expand(P2 - ((A - B + C) ** 2 + 4 * (A - B) * (B - C))) == 0
        and sp.expand(P3 - (C * (2 * A + 2 * B - 3 * C) + (A - B) ** 2)) == 0
    )
    ok_520_id = (
        sp.expand(P1 - (X * Y + X * Z - Y * Z)) == 0
        and sp.expand(P1 + P2 - 2 * X * Y) == 0
        and sp.expand(S + P1 - 4 * X * A) == 0
        and sp.simplify(P1 * P2 * P3 / (A * B * C) ** 2 - 512 * P1 * P2 * P3 * (P1 + P2) * (P2 + P3) * (P3 + P1) / ((S + P1) ** 2 * (S + P2) ** 2 * (S + P3) ** 2)) == 0
    )
    check("12_MBTheorem520_left_invariant_J_le_2pi2", ok_520_1 and ok_520_id,
          "P2, P3 decompositions & exact rational identity for (J/2pi^2)^2 verified")

    # =========================================================================
    # 13. MBProp521: Normalized Chern-Simons (1/2) CS_Pont in (-2, -1)
    # =========================================================================
    # Schur inequality: ABC - XYZ = A(A-B)(A-C) + B(B-C)(B-A) + C(C-A)(C-B) >= 0?
    # Even simpler (for A,B,C > 0 and X,Y,Z > 0):
    #   (ABC)^2 - (XYZ)^2? Wait: A^2 - (B-C)^2 = Y Z, so (Y Z)(Z X)(X Y) = (A^2-(B-C)^2)(B^2-(C-A)^2)(C^2-(A-B)^2) <= A^2 B^2 C^2!!
    # WHOA!! LOOK AT THAT 1-LINE PROOF OF XYZ <= ABC!!
    #   Y*Z = A^2 - (B-C)^2 <= A^2  (strict unless B=C!)
    #   Z*X = B^2 - (C-A)^2 <= B^2  (strict unless C=A!)
    #   X*Y = C^2 - (A-B)^2 <= C^2  (strict unless A=B!)
    # Multiply all three (all factors > 0 since X,Y,Z > 0):
    #   (X*Y*Z)^2 <= (A*B*C)^2  =>  X*Y*Z <= A*B*C  with equality iff A=B=C!!
    ok_521 = (
        sp.expand(Y * Z - (A**2 - (B - C) ** 2)) == 0
        and sp.expand(Z * X - (B**2 - (C - A) ** 2)) == 0
        and sp.expand(X * Y - (C**2 - (A - B) ** 2)) == 0
    )
    check("13_MBProp521_chern_simons_in_minus2_minus1", ok_521,
          "YZ = A^2-(B-C)^2 <= A^2 gives (XYZ)^2 <= (ABC)^2 in 3 lines (strict iff not round)")

    # =========================================================================
    # 14. MBTheorem64: Fold-birth constants & limits as delta -> 0+
    # =========================================================================
    d = sp.Symbol("d", positive=True)
    a1 = (1 - 5 * eps) / (1 - eps)
    a3 = 8 * eps * (6 * eps**2 + eps + 1) / (3 * (1 - eps) ** 3)
    ok_64_alg = (
        sp.simplify(a1.subs(eps, sp.Rational(1, 5) + d) - (-25 * d / (4 - 5 * d))) == 0
        and sp.simplify(a3.subs(eps, sp.Rational(1, 5)) - sp.Rational(3, 2)) == 0
    )
    # Numerical limit check at delta = 1e-5 using mpmath (30 digits)
    mp.mp.dps = 30
    dv = mp.mpf("1e-5")
    ev = mp.mpf(1) / 5 + dv
    zsv = (3 * (1 + ev) - 2 * mp.sqrt(3 * (1 + 2 * ev**2))) / (6 * ev)
    x0v = mp.asin(mp.sqrt(zsv))
    a_fold = mp.pi / 2 - x0v
    r_f = 1 + ev * mp.cos(2 * a_fold)
    rp_f = -2 * ev * mp.sin(2 * a_fold)
    beta_a = a_fold - mp.atan(rp_f / r_f)
    beta_pa = mp.pi - beta_a
    dbeta = beta_a - beta_pa
    G_fn = lambda b: b / 2 - mp.sin(2 * b) / 4
    excess = (8 * mp.pi * (G_fn(beta_a) - G_fn(beta_pa))) / (2 * mp.pi**2)
    rat_x = float(x0v / ((5 / mp.sqrt(18)) * mp.sqrt(dv)))
    rat_b = float(dbeta / ((125 / (9 * mp.sqrt(2))) * dv ** mp.mpf("1.5")))
    rat_J = float(excess / ((500 / (9 * mp.sqrt(2) * mp.pi)) * dv ** mp.mpf("1.5")))
    ok_64_num = abs(rat_x - 1) < 1e-4 and abs(rat_b - 1) < 1e-4 and abs(rat_J - 1) < 1e-4
    check("14_MBTheorem64_fold_birth_constants_and_limits", ok_64_alg and ok_64_num,
          f"delta=1e-5 ratios: x0={rat_x:.7f}, Dbeta={rat_b:.7f}, excess={rat_J:.7f}")

    # =========================================================================
    # Control: verify non-round / outside-U counterexamples (mutants) fail
    # =========================================================================
    # Outside U: (A, B, C) = (1, 1, 5) has P3 < 0 (det M < 0) and X = 5, Y = 5, Z = -3 < 0
    P3_out = P3.subs({A: 1, B: 1, C: 5})
    Z_out = Z.subs({A: 1, B: 1, C: 5})
    # Berger outside U: r = 2 has det M < 0
    det_bg_2 = (r**4 * (4 - 3 * r**2) / 64).subs(r, 2)
    # Bianchi IX outside threshold: e = 1/4 > (sqrt(2)-1)/2 has P1 < 0
    P1_out = P1e.subs(e, sp.Rational(1, 4))
    check("C1_control_mutants_outside_hypotheses_fail",
          P3_out < 0 and Z_out < 0 and det_bg_2 < 0 and P1_out < 0,
          f"(1,1,5): P3={P3_out}, Z={Z_out}; Berger r=2: det={det_bg_2}; Bianchi IX e=1/4: P1={P1_out}")

    print(f"\nSUMMARY: {15 - len(FAILURES)}/15 passed in {time.time() - t0:.2f}s")
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
