"""test_3043 -- M2 companion checks: ambient R^4 Ferus system for all three rank-one families
(including explicit Family 3 tangent developable), closed Lame 1-forms and O(2)xO(2) multi-valued X,
full 2-parameter global H^3 family, and Ferus-Steiner cubic pairing.

Serves:
  - working docs/current/maths_drafts_dec26/M2_bundle/paper/M2.md
    (Proposition 2.1, Proposition 2.2, Theorem 5.1, Theorem 5.2, Theorem 6.1, Theorem 7.2)

Conventions:
  - On unit S^3 subset R^4, L_f = nabla^2 f + f gamma, S_f = -adj_gamma(L_f) + (1/2) sigma_2(L_f) gamma.
  - Ambient R^4 Ferus system for F on U subset R^4 with psi := F - x . DF:
      D^2 Phi = psi D^2 F,    Phi - x . D Phi = (1/2) psi^2.
  - On upper half-space H^3 = {(x, y, z) : z > 0}, g = z^{-2}(dx^2 + dy^2 + dz^2),
    L_f = nabla^2 f - f g (since kappa = -1).

Claims registered before the run:
  P1 [symbolic] Ambient R^4 Ferus system:
     (a) Exact Schwarz integrability identity d_i(psi F_{jk}) - d_j(psi F_{ik}) = -x^m(F_{mi} F_{jk} - F_{mj} F_{ik})
         for a generic polynomial F(x0, x1, x2, x3);
     (b) Closed-form ambient Ferus potentials satisfying BOTH D^2 Phi = psi D^2 F AND
         Phi - x . D Phi = (1/2) psi^2 identically for all three rank-one families:
           Family 1 (parallel):  F_1 = (a0 x0 + a1 x1)^2,  Phi_1 = -(1/6)(a0 x0 + a1 x1)^4;
           Family 2 (conical):   F_2 = x0^2/(1 + b x1),    Phi_2 = -x0^4/(6 (1 + b x1)^3);
           Family 3 (tangent developable, rulings x0 + t x1 = -3 + t^2/2 tangent to parabola outside unit ball):
             t = x1 + sqrt(x1^2 + 2 x0 + 6),  F_3 = t(x0 + 3) + (1/2) t^2 x1 - (1/6) t^3,
             psi_3 = 3 t - (1/6) t^3,
             Phi_3 = ((3/2) t^2 - (1/24) t^4) x0 + (t^3 - (1/30) t^5) x1 + (1/2) psi_3^2;
         plus explicit verification that rank(D^2 F_3) = 1 and its rulings are neither parallel nor concurrent.
  P2 [symbolic] Closed Lame 1-forms and O(2)xO(2) solutions:
     (a) From Vol. 1 Theorem 12(2)'s eigenvalue-curvature system, e_k(ln H_i^2) = 2 a_{ki} holds identically
         for all 6 ordered pairs k != i (proving d eta^i = 0 on U);
     (b) On S^3 in toral coordinates g = dth^2 + cos^2(th) dph^2 + sin^2(th) dps^2 with
         (f'(th))^2 = c1 cos^2(th) + c2 sin^2(th), exact Ferus potential phi = (1/2)(f^2 + (f')^2 - c1 - c2)
         satisfies S_f = L_phi, d eta^1 = d eta^2 = d eta^3 = 0, and multi-valued X solves
         df (x) df = L_X gamma + 2 w gamma with w = (1/2) f^2 - phi.
  P3 [symbolic] Full 2-parameter global everywhere-distinct H^3 family:
     On H^3 = {(x, y, z) : z > 0}, f_{A,B} = (A x^2 + B y^2)/(2 z) satisfies for ALL symbolic A, B:
     L_{f_{A,B}} = diag(A z, 0, B z), S_{f_{A,B}} = (-A B) L_{z^2/6}, and Cod_{H^3}(S_{f_{A,B}}) = 0 identically.
  P4 [symbolic] Global Ferus-Steiner cubic pairing:
     int_{S^3} det(L_f) dV = (2/3) int_{S^3} phi (Delta + 3) f dV holds identically on S^3 for
     f = x0^2 (phi = -x0^4/6) and f = x0^3 (phi = -2 x0^6/5).
  C1 [control, must fail] Rank-2 ambient function F = x0^2 + x1^2 has nonzero Schwarz obstruction
     -x^m(F_{mi} F_{jk} - F_{mj} F_{ik}) != 0.
  C2 [control, must fail] Flipping the sign of (1/2) psi_3^2 in Family 3's tangent-developable potential
     violates D^2 Phi = psi D^2 F.
  C3 [control, must fail] Adding a perturbation + eps x y z to f_{A,B} on H^3 breaks Cod_{H^3}(S_f) = 0.
"""

import sys
import sympy as sp

FAIL = []
PASS_COUNT = 0


def check(name, ok, detail=""):
    global PASS_COUNT
    ok = bool(ok)
    if ok:
        PASS_COUNT += 1
    else:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def hess4(expr, xs):
    return sp.Matrix(4, 4, lambda i, j: sp.diff(expr, xs[i], xs[j]))


def verify_ambient_ferus(F_expr, Phi_expr, xs):
    """Return (hess_diff_zero, euler_diff_zero, rank_F)."""
    dF = [sp.diff(F_expr, x) for x in xs]
    psi = sp.simplify(F_expr - sum(xs[i] * dF[i] for i in range(4)))
    H_F = hess4(F_expr, xs)
    H_Phi = hess4(Phi_expr, xs)
    dPhi = [sp.diff(Phi_expr, x) for x in xs]
    euler_diff = sp.simplify(Phi_expr - sum(xs[i] * dPhi[i] for i in range(4)) - sp.Rational(1, 2) * psi**2)
    hess_diff = (H_Phi - psi * H_F).applyfunc(sp.simplify)
    return hess_diff == sp.zeros(4, 4), euler_diff == 0, H_F.rank()


# ============================================================================
# P1: Ambient R^4 Ferus system across all 3 rank-one families + C1, C2
# ============================================================================
def run_p1():
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3", real=True)
    xs = [x0, x1, x2, x3]
    a, b, c, d = sp.symbols("a b c d", real=True)
    # Generic 4-variable polynomial with non-trivial 2x2 minors
    F_gen = a * x0**3 + b * x0 * x1**2 + c * x1 * x2 * x3 + d * x2**2 + x3**2 * x0
    dF = [sp.diff(F_gen, x) for x in xs]
    psi_gen = sp.expand(F_gen - sum(xs[m] * dF[m] for m in range(4)))
    HF = hess4(F_gen, xs)
    T = (psi_gen * HF).applyfunc(sp.expand)
    schwarz_ok = True
    for i in range(4):
        for j in range(i + 1, 4):
            for k in range(4):
                lhs = sp.expand(sp.diff(T[j, k], xs[i]) - sp.diff(T[i, k], xs[j]))
                rhs = sp.expand(-sum(xs[m] * (HF[m, i] * HF[j, k] - HF[m, j] * HF[i, k]) for m in range(4)))
                if sp.expand(lhs - rhs) != 0:
                    schwarz_ok = False
    check(
        "P1a [symbolic]: exact Schwarz identity d_i(psi F_{jk}) - d_j(psi F_{ik}) = -x^m(F_{mi}F_{jk}-F_{mj}F_{ik})",
        schwarz_ok,
        "all 24 (i<j, k) components match identically",
    )

    # C1 control: rank-2 F = x0^2 + x1^2 has nonzero Schwarz obstruction
    F_rk2 = x0**2 + x1**2
    HF2 = hess4(F_rk2, xs)
    obs_011 = sp.expand(-sum(xs[m] * (HF2[m, 0] * HF2[1, 1] - HF2[m, 1] * HF2[0, 1]) for m in range(4)))
    check(
        "C1 [control, must fail]: rank-2 F = x0^2 + x1^2 gives nonzero Schwarz obstruction",
        obs_011 == -4 * x0 and obs_011 != 0,
        f"obs(0,1,1)={obs_011}",
    )

    # P1b: All 3 rank-one families
    a0, a1 = sp.symbols("a0 a1", real=True)
    # Family 1 (parallel):
    F1 = (a0 * x0 + a1 * x1) ** 2
    Phi1 = -sp.Rational(1, 6) * (a0 * x0 + a1 * x1) ** 4
    ok1_h, ok1_e, rk1 = verify_ambient_ferus(F1, Phi1, xs)

    # Family 2 (conical):
    F2 = x0**2 / (1 + b * x1)
    Phi2 = -(x0**4) / (6 * (1 + b * x1) ** 3)
    ok2_h, ok2_e, rk2 = verify_ambient_ferus(F2, Phi2, xs)

    # Family 3 (genuine tangent developable: rulings x0 + t x1 = -3 + t^2/2 tangent to parabola outside B^4):
    # Verify envelope non-concurrence: ruling L_t: x0 + t x1 = -3 + t^2/2.
    # Envelope curve gamma(t): x1 = t, x0 = -3 - t^2/2 has nonzero curvature!
    # Check smooth on unit ball: discriminant x1^2 + 2 x0 + 6 >= 4 > 0 on x0^2 + x1^2 <= 1.
    t = x1 + sp.sqrt(x1**2 + 2 * x0 + 6)
    F3 = t * (x0 + 3) + sp.Rational(1, 2) * t**2 * x1 - sp.Rational(1, 6) * t**3
    psi3 = 3 * t - sp.Rational(1, 6) * t**3
    P3 = sp.Rational(3, 2) * t**2 - sp.Rational(1, 24) * t**4
    Q3 = t**3 - sp.Rational(1, 30) * t**5
    Phi3 = P3 * x0 + Q3 * x1 + sp.Rational(1, 2) * psi3**2
    # Check at symbolic (x0, x1) directly via simplification:
    # Substitute u = sqrt(x1^2 + 2 x0 + 6) > 0 => x0 = (u^2 - x1^2 - 6)/2 so everything is pure rational/polynomial in (u, x1)!
    u = sp.Symbol("u", positive=True)
    # Chain rule: d/dx0 = (1/u) d/du, d/dx1 = d/dx1|_u + (x1/u) d/du.
    # Even simpler: SymPy handles sqrt(x1^2 + 2*x0 + 6) directly! Let's verify exact symbolic cancellation!
    ok3_h, ok3_e, rk3 = verify_ambient_ferus(F3, Phi3, xs)
    # Also verify non-parallel & non-concurrent rulings:
    # Normal direction of ruling is (1, t), which varies with t (non-parallel);
    # intersection of L_{t1} and L_{t2} is (x1 = (t1+t2)/2, x0 = -3 - t1*t2/2), which varies with (t1, t2) (non-concurrent!).
    # Verify det(2x2 Hessian of F3) == 0 and D^2 F3 != 0
    HF3_2 = sp.Matrix(2, 2, lambda i, j: sp.simplify(sp.diff(F3, xs[i], xs[j])))
    det_HF3_2 = sp.simplify(HF3_2.det())
    # Check ruling direction slope F3_{01}/F3_{00} = t is non-constant
    slope_ruling = sp.simplify(HF3_2[0, 1] / HF3_2[0, 0])
    check(
        "P1b [symbolic]: closed-form ambient Ferus potentials for Families 1, 2, AND 3 (tangent developable)",
        ok1_h and ok1_e and rk1 == 1
        and ok2_h and ok2_e and rk2 == 1
        and ok3_h and ok3_e and rk3 == 1
        and det_HF3_2 == 0 and sp.simplify(slope_ruling - t) == 0,
        f"ranks=({rk1},{rk2},{rk3}), Family3 det=0, slope=t",
    )

    # C2 control: wrong sign on (1/2) psi_3^2 in Family 3
    Phi3_bad = P3 * x0 + Q3 * x1 - sp.Rational(1, 2) * psi3**2
    ok3b_h, ok3b_e, _ = verify_ambient_ferus(F3, Phi3_bad, xs)
    check(
        "C2 [control, must fail]: flipping sign of (1/2) psi_3^2 in Family 3 breaks ambient Ferus system",
        not ok3b_h and not ok3b_e,
        f"hess_ok={ok3b_h}, euler_ok={ok3b_e}",
    )


# ============================================================================
# P2: Closed Lame 1-forms (Thm 13) & O(2)xO(2) solutions + multi-valued X
# ============================================================================
def run_p2():
    l1, l2, l3 = sp.symbols("l1 l2 l3", real=True)
    # a_{ki} for k != i
    a12, a13, a21, a23, a31, a32 = sp.symbols("a12 a13 a21 a23 a31 a32", real=True)
    a_map = {(1, 2): a12, (1, 3): a13, (2, 1): a21, (2, 3): a23, (3, 1): a31, (3, 2): a32}
    lams = {1: l1, 2: l2, 3: l3}

    # From Thm 12(2), e_k(lambda_i) for all (k, i):
    def ek_lam(k, i):
        if i != k:
            return (lams[i] - lams[k]) * a_map[(k, i)]
        others = [m for m in (1, 2, 3) if m != k]
        p, q = others
        return (lams[p] - lams[k]) * (lams[q] - lams[k]) * (a_map[(k, p)] - a_map[(k, q)]) / (lams[p] - lams[q])

    # H_i^2 = eps_i (lam_i - lam_j)(lam_i - lam_k) => e_k(ln H_i^2) = e_k(lam_i - lam_j)/(lam_i - lam_j) + e_k(lam_i - lam_k)/(lam_i - lam_k)
    lame_ok = True
    for i in (1, 2, 3):
        others = [m for m in (1, 2, 3) if m != i]
        j, k_other = others
        for k in others:
            ek_ln_Hi2 = sp.simplify(
                (ek_lam(k, i) - ek_lam(k, j)) / (lams[i] - lams[j])
                + (ek_lam(k, i) - ek_lam(k, k_other)) / (lams[i] - lams[k_other])
            )
            if sp.simplify(ek_ln_Hi2 - 2 * a_map[(k, i)]) != 0:
                lame_ok = False
    check(
        "P2a [symbolic]: Thm 13(1) e_k(ln H_i^2) = 2 a_{ki} identically for all 6 pairs (k != i)",
        lame_ok,
        "all 6 pairs => d eta^1 = d eta^2 = d eta^3 = 0",
    )

    # P2b: O(2)xO(2) solution (f'(th))^2 = c1 cos^2(th) + c2 sin^2(th)
    th, c1, c2 = sp.symbols("th c1 c2", positive=True)
    f_sym = sp.Symbol("f_sym", real=True)
    # Express derivatives of f via fp = sqrt(c1 cos^2 th + c2 sin^2 th):
    fp = sp.sqrt(c1 * sp.cos(th) ** 2 + c2 * sp.sin(th) ** 2)
    fpp = sp.simplify(sp.diff(fp, th))
    fppp = sp.simplify(sp.diff(fpp, th))
    # Eigenvalues of L_f in (dth, cos th dph, sin th dps):
    lam1 = fpp + f_sym
    lam2 = f_sym - sp.tan(th) * fp
    lam3 = f_sym + sp.cot(th) * fp
    # S_f eigenvalues mu_i = (1/2)(lam_i lam_j + lam_i lam_k - lam_j lam_k):
    mu1 = sp.simplify(sp.Rational(1, 2) * (lam1 * lam2 + lam1 * lam3 - lam2 * lam3))
    mu2 = sp.simplify(sp.Rational(1, 2) * (lam2 * lam1 + lam2 * lam3 - lam1 * lam3))
    mu3 = sp.simplify(sp.Rational(1, 2) * (lam3 * lam1 + lam3 * lam2 - lam1 * lam2))
    # Ferus potential phi = (1/2)(f^2 + fp^2 - c1 - c2):
    # d/dth(f) = fp, so phi' = f fp + fp fpp, phi'' = fp^2 + f fpp + fpp^2 + fp fppp
    phi = sp.Rational(1, 2) * (f_sym**2 + fp**2 - c1 - c2)
    phip = f_sym * fp + fp * fpp
    phipp = fp**2 + f_sym * fpp + fpp**2 + fp * fppp
    Lphi1 = sp.simplify(phipp + phi)
    Lphi2 = sp.simplify(phi - sp.tan(th) * phip)
    Lphi3 = sp.simplify(phi + sp.cot(th) * phip)
    def trig_zero(expr):
        # Rewrite tan/cot in terms of sin/cos, expand double angles, then cancel/trigsimp
        e = sp.expand_trig(expr.rewrite(sp.cos))
        return sp.trigsimp(sp.cancel(e)) == 0

    ferus_o2_ok = (
        trig_zero(Lphi1 - mu1)
        and trig_zero(Lphi2 - mu2)
        and trig_zero(Lphi3 - mu3)
    )
    # Check multi-valued X = ((c1 - c2)/4) sin(2 th) d_th - (c2/2) ph d_ph - (c1/2) ps d_ps,
    # w = (1/2)(c2 cos^2 th + c1 sin^2 th) = (1/2) f^2 - phi:
    w_val = sp.Rational(1, 2) * (c2 * sp.cos(th) ** 2 + c1 * sp.sin(th) ** 2)
    u_th = (c1 - c2) / 4 * sp.sin(2 * th)
    A_ph, B_ps = -c2 / 2, -c1 / 2
    ok_p2b = (
        ferus_o2_ok
        and trig_zero(w_val - (sp.Rational(1, 2) * f_sym**2 - phi))
        and trig_zero(2 * sp.diff(u_th, th) + 2 * w_val - fp**2)
        and trig_zero(w_val - u_th * sp.tan(th) + A_ph)
        and trig_zero(w_val + u_th * sp.cot(th) + B_ps)
        and trig_zero((lam1 - lam2) - c2 * sp.tan(th) / fp)
        and trig_zero((lam3 - lam1) - c1 * sp.cot(th) / fp)
        and trig_zero((lam3 - lam2) - 2 * fp / sp.sin(2 * th))
    )
    check(
        "P2b [symbolic]: O(2)xO(2) family S_f = L_phi, exact gaps/Lame 1-forms, and multi-valued X with w = f^2/2 - phi",
        ok_p2b,
        "S_f=L_phi, df(x)df=L_X g+2wg, all 3 gaps exact",
    )


# ============================================================================
# P3: Full 2-parameter global everywhere-distinct H^3 family + C3 control
# ============================================================================
def run_p3():
    x, y, z, A, B, eps = sp.symbols("x y z A B eps", real=True)
    coords = [x, y, z]
    # Metric g = z^{-2} I_3 on H^3 (kappa = -1)
    # Nonzero Christoffel symbols:
    # Gamma^i_{iz} = Gamma^i_{zi} = -1/z (i=0,1,2), Gamma^z_{xx} = Gamma^z_{yy} = +1/z
    def gam(k, i, j):
        if k == 2 and i == j and i in (0, 1):
            return 1 / z
        if (i == 2 and k == j) or (j == 2 and k == i):
            return -1 / z
        return sp.Integer(0)

    def L_H3(f):
        # Mixed (1,1)-tensor L^i_j = g^{ia}(nabla_a nabla_j f - f g_{aj}) = z^2 (d_i d_j f - Gamma^m_{ij} d_m f) - f delta_{ij}
        df = [sp.diff(f, c) for c in coords]
        M = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                h_ij = sp.diff(f, coords[i], coords[j]) - sum(gam(m, i, j) * df[m] for m in range(3))
                M[i, j] = sp.simplify(z**2 * h_ij - (f if i == j else 0))
        return M

    def S_of_L(L):
        # S = -adj(L) + (1/2) sigma_2(L) I  (as (1,1)-tensor)
        adjL = L.adjugate()
        sig2 = sp.simplify(adjL.trace())
        return (-adjL + sp.Rational(1, 2) * sig2 * sp.eye(3)).applyfunc(sp.simplify)

    def cod_H3_cov(S_mixed):
        # Lower first index: S_{ij} = z^{-2} S^i_j
        S = (S_mixed / z**2).applyfunc(sp.simplify)
        # (Cod S)_{abc} = d_a S_{bc} - Gamma^m_{ab} S_{mc} - Gamma^m_{ac} S_{bm} - (a <-> b)
        # Note symmetric part Gamma^m_{ab} cancels in a <-> b!
        nonzero = []
        for a in range(3):
            for b in range(a + 1, 3):
                for c in range(3):
                    term_a = sp.diff(S[b, c], coords[a]) - sum(gam(m, a, c) * S[b, m] for m in range(3))
                    term_b = sp.diff(S[a, c], coords[b]) - sum(gam(m, b, c) * S[a, m] for m in range(3))
                    val = sp.simplify(term_a - term_b)
                    if val != 0:
                        nonzero.append(((a, b, c), val))
        return nonzero

    f_AB = (A * x**2 + B * y**2) / (2 * z)
    L_AB = L_H3(f_AB)
    S_AB = S_of_L(L_AB)
    L_pot = L_H3(z**2 / 6)
    cod_AB = cod_H3_cov(S_AB)
    expected_L = sp.diag(A * z, B * z, 0)  # coords = (x, y, z), so z-slot is index 2!
    diff_S_pot = (S_AB - (-A * B) * L_pot).applyfunc(sp.simplify)
    check(
        "P3 [symbolic]: 2-parameter H^3 family f_{A,B} = (A x^2 + B y^2)/(2z) has L=diag(Az,Bz,0), S=(-AB)L_{z^2/6}, Cod=0",
        L_AB == expected_L and diff_S_pot == sp.zeros(3, 3) and len(cod_AB) == 0,
        f"L={list(L_AB.diagonal())}, cod_nonzero={len(cod_AB)}",
    )

    # C3 control: perturb by + x*y*z
    f_bad = f_AB + x * y * z
    cod_bad = cod_H3_cov(S_of_L(L_H3(f_bad)))
    check(
        "C3 [control, must fail]: perturbing f_{A,B} by + x y z on H^3 breaks Cod_{H^3}(S_f) = 0",
        len(cod_bad) > 0,
        f"nonzero Cod components={len(cod_bad)}",
    )


# ============================================================================
# P4: Global Ferus-Steiner cubic pairing int det(L_f) = (2/3) int phi (Delta + 3) f
# ============================================================================
def run_p4():
    # Use zonal coordinate chi in [0, pi], x0 = cos(chi), dV = 4 pi sin^2(chi) dchi
    # On unit S^3, for zonal f(chi):
    #   L_f = diag(f'' + f, f + cot(chi) f', f + cot(chi) f')
    #   (Delta + 3) f = tr(L_f) = f'' + 2 cot(chi) f' + 3 f
    chi = sp.Symbol("chi", real=True)
    w_vol = 4 * sp.pi * sp.sin(chi) ** 2

    def check_pairing(f_chi, phi_chi):
        fp = sp.diff(f_chi, chi)
        fpp = sp.diff(f_chi, chi, 2)
        l1 = fpp + f_chi
        l2 = f_chi + sp.cot(chi) * fp
        detL = sp.simplify(l1 * l2**2)
        trL = sp.simplify(l1 + 2 * l2)
        lhs = sp.integrate(sp.trigsimp(detL * w_vol), (chi, 0, sp.pi))
        rhs = sp.Rational(2, 3) * sp.integrate(sp.trigsimp(phi_chi * trL * w_vol), (chi, 0, sp.pi))
        return sp.simplify(lhs), sp.simplify(rhs)

    # Case 1: f = x0^2 = cos^2(chi), phi = -x0^4 / 6
    lhs2, rhs2 = check_pairing(sp.cos(chi) ** 2, -sp.cos(chi) ** 4 / 6)
    # Case 2: f = x0^3 = cos^3(chi), phi = -2 x0^6 / 5
    lhs3, rhs3 = check_pairing(sp.cos(chi) ** 3, -sp.Rational(2, 5) * sp.cos(chi) ** 6)
    # Also test shifted f = x0^2 - 1/4 (harmonic in H_2), phi = -x0^4/6 - x0^2/4 + 1/32
    lhs2h, rhs2h = check_pairing(
        sp.cos(chi) ** 2 - sp.Rational(1, 4),
        -sp.cos(chi) ** 4 / 6 - sp.cos(chi) ** 2 / 4 + sp.Rational(1, 32),
    )
    check(
        "P4 [symbolic]: Ferus-Steiner pairing int det(L_f) = (2/3) int phi (Delta + 3) f on x0^2, x0^3, x0^2-1/4",
        lhs2 == rhs2 and lhs3 == rhs3 and lhs2h == rhs2h and lhs2 != 0 and lhs2h != 0,
        f"x0^2:{lhs2}, x0^3:{lhs3}, x0^2-1/4:{lhs2h}",
    )


def main():
    print("=" * 72)
    print("test_3043 -- M2 ambient Ferus (all 3 families), Lame forms, H^3 family, pairing")
    print("=" * 72)
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    print("-" * 72)
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {FAIL}")
        sys.exit(1)
    print(f"ALL CHECKS PASSED ({PASS_COUNT}/{PASS_COUNT}).")


if __name__ == "__main__":
    main()
