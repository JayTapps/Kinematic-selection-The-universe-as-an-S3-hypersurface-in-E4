"""test_3039 -- Extension E (Vol. 2 Thms 33, 34, 36, 37): R >= 0, chiral spinor Weitzenbock, fold seams, A_{2m-1} hierarchy.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol2_Extensions_ADE.md
    (Theorems 33, 34, 36, 37; Theorem 35's 4-term coercivity identity is verified in test_3034.)

Conventions:
  - Clifford multiplication on S^3 / Sigma^3: e_i . = -i sigma_i, satisfying
    e_i . e_j . + e_j . e_i . = -2 delta_{ij} I and e_1 . e_2 . e_3 . = -I.
  - Chiral spin connections: nabla^pm_X = nabla_X -/+ (1/2) K_tilde(X) .
  - Chiral Dirac operators: D^pm = sum_i e_i . nabla^pm_{e_i} = D +/- (1/2) tr(K_tilde).
  - First Newton tensor: T_1(K) = (tr K) I - K.

Claims registered before the run:
  P1 [symbolic + numeric, tol 1e-13] Theorem 33:
     (a) On U_- with M = diag(m1, -a, -b) and R = 2(m1 - a - b) >= 0, K = -K_tilde satisfies
         T_1(K) > 0 strictly everywhere; when R = 0, T_1(K) = diag(k2+k3, k3^2/(k2+k3), k2^2/(k2+k3)).
     (b) Complete Flamm paraboloid rho(z) = 2m + z^2/(8m): direct computation from induced metric
         gives R = 0, sqrt(det M) = sqrt(2) m^{3/2} / rho^{9/2}, symbolic J_sheet = pi^2,
         J(Flamm_complete) = 2 pi^2 (independent of m > 0), confirmed numerically to < 1e-13.
  P2 [symbolic] Theorem 34:
     (a) On a general non-homogeneous O(2) x O(2) metric ds^2 = dth^2 + A(th)^2 dph^2 + B(th)^2 dps^2
         with arbitrary A(th), B(th) and arbitrary 2-component spinor psi(th, ph, ps),
         the exact Lichnerowicz identity D^2 psi - nabla^* nabla psi = (1/4) R psi and the exact
         chiral Weitzenbock identity (D^pm)^2 psi - (nabla^pm)^* nabla^pm psi
         = +/- (1/2) (d(tr K) - div K) . psi +/- sum_i (T_1(K) e_i) . nabla^pm_{e_i} psi
         hold identically for BOTH signs + and -, with nonzero contracted Codazzi defect!
     (b) On unit round S^3 (left-invariant frame [e_j, e_k] = 2 e_i, K_tilde = I, F = 0),
         a constant spinor is nabla^- -parallel (or nabla^+ -parallel under opposite orientation),
         killing both sides of Theorem 34 identically.
  P3 [symbolic] Theorem 36:
     (a) Generic fold seam K(s) = diag(alpha s + beta s^2, k2 + g2 s, k3 + g3 s) + O(s) symmetric
         off-diagonal perturbations + arbitrary O(s) frame rotation: (d_s M)|_{E_0} = diag(alpha k3, alpha k2)
         is frame-independent, det M = m1 mu2 mu3 s^2 + O(s^3), intrinsic 1-jet formulas recover
         (k2, k3, alpha) exactly, and sign(s) K_tilde(s) -> K(0) smoothly.
     (b) Explicit S^2 x S^1 tube X(ph, th, ps) in E^4: direct computation of g, N, K, M = adj K
         matches intrinsic Einstein tensor identically, int det K dV = 0, J = 4 pi^2 (independent of R > r > 0),
         and 1-jet seam recovery at th = pi/2 recovers (1/r, 1/r, 1/(r R)) exactly.
  P4 [symbolic + numeric, tol 1e-4] Theorem 37:
     (a) Exact Codazzi-constrained jet count at a double zero K|_{E_0} = 0, d(K|_{E_0}) = 0:
         unconstrained is 3 + 9 = 12 (codim 8); with Codazzi symmetry it is 3 + 4 + 3 = 10 independent
         equations in 4 variables (codim 6 >= 2, audit clarification confirmed).
     (b) Exact A_{2m-1} integral I_m = 8 pi m^2 / ((2m+1)(4m+1)) symbolically for general m,
         and exact prefactors for m = 1 (32 sqrt(2) pi / 15), m = 2 (128 pi / 45), m = 3 (288 pi / 91).
     (c) Direct 3D numerical quadrature of 2 int_{k1<0} (-k1) k2 k3 dV WITH higher-weight perturbation
         terms and spatially varying k2, k3 converges to the exact A_{2m-1} leading law as delta -> 0^+
         for m = 1, 2, 3 (relative error < 1e-4 at delta = 1e-8 and empirical exponent matches 2 + 1/(2m)).
  C1 [control, must fail]
     (a) R < 0 metric on U_- (K = diag(2, 3, -3)) is NOT 2-convex under either orientation;
     (b) Flipping the sign of the 0th-order contracted Codazzi term or breaking Gauss (R != 2 sigma_2(K))
         breaks Theorem 34's Weitzenbock identity;
     (c) Non-transverse fold k1 = beta s^2 (alpha = 0) gives (d_s M)|_{E_0} = 0 and det M = O(s^4);
     (d) Applying the m=1 (delta^{5/2}) law to an m=2 quartic A_3 onset diverges as delta^{-1/4}.
"""

import math
import sys
import numpy as np
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ============================================================================
# P1: Theorem 33 -- Automatic 2-convexity for R >= 0 & Complete Flamm J = 2pi^2
# ============================================================================
def run_p1():
    a, b, r = sp.symbols("a b r", positive=True)
    r_nn = sp.Symbol("r_nn", nonnegative=True)
    m1 = a + b + r_nn  # R = 2(m1 - a - b) = 2 r_nn >= 0
    # M = diag(m1, -a, -b), det M = m1 a b > 0
    sdet = sp.sqrt(m1 * a * b)
    # K = -K_tilde = diag(-k1, k2, k3)
    k1 = sdet / m1
    k2 = sdet / a
    k3 = sdet / b
    # Eigenvalues of T_1(K) = (tr K) I - K:
    # tr K = -k1 + k2 + k3
    # T1_11 = k2 + k3, T1_22 = k3 - k1, T1_33 = k2 - k1
    t1 = sp.simplify(k2 + k3)
    t2 = sp.factor(sp.simplify(k3 - k1))
    t3 = sp.factor(sp.simplify(k2 - k1))
    # Verify exact factorisations: k3 - k1 = sqrt(m1 a b) (a + r_nn)/(m1 b) > 0, etc.
    t2_exp = sdet * (a + r_nn) / (m1 * b)
    t3_exp = sdet * (b + r_nn) / (m1 * a)
    ok_pos = (
        sp.simplify(t2 - t2_exp) == 0
        and sp.simplify(t3 - t3_exp) == 0
        and t1.is_positive is True
        and t2_exp.is_positive is True
        and t3_exp.is_positive is True
    )
    # Specialise to R = 0 (r_nn = 0)
    k1_0 = k1.subs(r_nn, 0)
    k2_0 = k2.subs(r_nn, 0)
    k3_0 = k3.subs(r_nn, 0)
    inv_diff = sp.simplify(1 / k1_0 - (1 / k2_0 + 1 / k3_0))
    t2_0_diff = sp.simplify((k3_0 - k1_0) - k3_0**2 / (k2_0 + k3_0))
    t3_0_diff = sp.simplify((k2_0 - k1_0) - k2_0**2 / (k2_0 + k3_0))
    check(
        "P1a [symbolic]: Thm 33(1) R >= 0 on U_- forces T_1(-K_tilde) > 0 & exact R = 0 formula",
        ok_pos and inv_diff == 0 and t2_0_diff == 0 and t3_0_diff == 0,
        f"1/k1-(1/k2+1/k3)={inv_diff}, R=0 diffs=({t2_0_diff},{t3_0_diff})",
    )

    # Control C1a: R < 0 metric on U_- (K = diag(2, 3, -3)) is NOT 2-convex under either sign
    K_ctrl = sp.diag(2, 3, -3)
    T1_plus = K_ctrl.trace() * sp.eye(3) - K_ctrl
    T1_minus = (-K_ctrl).trace() * sp.eye(3) - (-K_ctrl)
    min_plus = min(T1_plus.diagonal())
    min_minus = min(T1_minus.diagonal())
    M_ctrl = K_ctrl.adjugate()
    R_ctrl = 2 * M_ctrl.trace()
    check(
        "C1a [control]: R < 0 metric on U_- (K=diag(2,3,-3), R=-18) fails 2-convexity for both signs",
        M_ctrl.det() > 0 and R_ctrl < 0 and min_plus < 0 and min_minus < 0,
        f"R={R_ctrl}, min eig T1(K)={min_plus}, min eig T1(-K)={min_minus}",
    )

    # P1b: Complete Flamm paraboloid rho(z) = 2m + z^2/(8m)
    # Induced metric on sheet rho > 2m: ds^2 = (1 - 2m/rho)^{-1} d rho^2 + rho^2 (dth^2 + sin^2 th dph^2).
    # Write in arclength s with d rho / ds = sqrt(1 - 2m/rho):
    # Warped sphere ds^2 = ds^2 + rho(s)^2 g_{S^2}:
    # Sectional curvatures of warped S^2 metric:
    #   K_{s,th} = K_{s,ph} = -rho''(s) / rho(s)
    #   K_{th,ph} = (1 - (rho'(s))^2) / rho(s)^2
    # Hence Einstein tensor M = diag(m_s, m_th, m_ph) where:
    #   m_s = K_{th,ph},  m_th = m_ph = K_{s,th}.
    m_sym, rho = sp.symbols("m rho", positive=True)
    # Since (rho')^2 = 1 - 2m/rho, differentiating w.r.t. s: 2 rho' rho'' = (2m/rho^2) rho' => rho'' = m / rho^2!
    rhop_sq = 1 - 2 * m_sym / rho
    rhopp = m_sym / rho**2
    m_s = sp.simplify((1 - rhop_sq) / rho**2)      # = 2m / rho^3
    m_th = sp.simplify(-rhopp / rho)                # = -m / rho^3
    m_ph = m_th
    R_flamm = sp.simplify(2 * (m_s + m_th + m_ph))
    detM_flamm = sp.simplify(m_s * m_th * m_ph)     # = 2 m^3 / rho^9
    sdetM_flamm = sp.simplify(sp.sqrt(detM_flamm))  # = sqrt(2) m^{3/2} / rho^{9/2}
    # Symbolic integration via u = 2m / rho in (0, 1):
    # dV = 4 pi rho^2 (1 - 2m/rho)^{-1/2} d rho
    # J_sheet = 4 pi int_{2m}^inf sqrt(2) m^{3/2} rho^{-5/2} (1 - 2m/rho)^{-1/2} d rho
    u = sp.Symbol("u", positive=True)
    # rho = 2m / u, d rho = -2m / u^2 du
    integrand_rho = 4 * sp.pi * sdetM_flamm * rho**2 / sp.sqrt(1 - 2 * m_sym / rho)
    integrand_u = sp.simplify(integrand_rho.subs(rho, 2 * m_sym / u) * (2 * m_sym / u**2))
    J_sheet_sym = sp.integrate(integrand_u, (u, 0, 1))
    J_complete_sym = 2 * J_sheet_sym

    # Direct numerical quadrature for three distinct masses m = 0.3, 1.0, 4.7
    # Substitute u = sin^2(alpha), du = 2 sin(alpha) cos(alpha) d alpha, alpha in [0, pi/2]
    xs, ws = np.polynomial.legendre.leggauss(64)
    als = 0.25 * math.pi * (xs + 1.0)
    wals = 0.25 * math.pi * ws
    max_num_err = 0.0
    for mv in (0.3, 1.0, 4.7):
        us = np.sin(als) ** 2
        rhos = 2.0 * mv / us
        # d rho / d alpha = -4 m cos(alpha) / sin^3(alpha)
        d_rho_d_al = 4.0 * mv * np.cos(als) / (np.sin(als) ** 3)
        sdetM_v = math.sqrt(2.0) * (mv**1.5) / (rhos**4.5)
        jac_v = 4.0 * math.pi * (rhos**2) / np.cos(als)  # sqrt(1 - 2m/rho) = sqrt(1 - sin^2 al) = cos(al)
        J_sheet_num = float(np.sum(wals * sdetM_v * jac_v * d_rho_d_al))
        max_num_err = max(max_num_err, abs(2.0 * J_sheet_num - 2.0 * math.pi**2))

    check(
        "P1b [symbolic + numeric, tol 1e-13]: Thm 33(2) Flamm paraboloid R=0, J_sheet=pi^2, J_complete=2pi^2 (all m > 0)",
        R_flamm == 0
        and sp.simplify(sdetM_flamm - sp.sqrt(2) * m_sym**sp.Rational(3, 2) / rho**sp.Rational(9, 2)) == 0
        and sp.simplify(J_sheet_sym - sp.pi**2) == 0
        and sp.simplify(J_complete_sym - 2 * sp.pi**2) == 0
        and max_num_err < 1e-13,
        f"R={R_flamm}, J_sheet={J_sheet_sym}, J_complete={J_complete_sym}, max_num_err={max_num_err:.2e}",
    )


# ============================================================================
# P2: Theorem 34 -- Exact Chiral Spinor Weitzenbock Identity on U
# ============================================================================
def run_p2():
    # Pauli matrices & Clifford representation c_i = -i sigma_i (c_i^2 = -I, c_1 c_2 c_3 = -I)
    I2 = sp.eye(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    C = [-sp.I * s1, -sp.I * s2, -sp.I * s3]

    # Verify Clifford algebra axioms first
    cliff_ok = all(
        C[i] * C[j] + C[j] * C[i] == (-2 if i == j else 0) * I2
        for i in range(3)
        for j in range(3)
    ) and (C[0] * C[1] * C[2] == -I2)

    # P2a: General non-homogeneous O(2) x O(2) metric ds^2 = dth^2 + A(th)^2 dph^2 + B(th)^2 dps^2
    th, ph, ps = sp.symbols("th ph ps", real=True)
    A = sp.Function("A")(th)
    B = sp.Function("B")(th)
    Ap, App = sp.diff(A, th), sp.diff(A, th, 2)
    Bp, Bpp = sp.diff(B, th), sp.diff(B, th, 2)

    # Arbitrary smooth 2-component spinor psi(th, ph, ps)
    p1 = sp.Function("p1")(th, ph, ps)
    p2 = sp.Function("p2")(th, ph, ps)
    psi = sp.Matrix([p1, p2])

    # Orthonormal frame directional derivatives: e_0 = d_th, e_1 = (1/A) d_ph, e_2 = (1/B) d_ps
    def e_deriv(idx, mat):
        if idx == 0:
            return mat.applyfunc(lambda f: sp.diff(f, th))
        elif idx == 1:
            return mat.applyfunc(lambda f: sp.diff(f, ph) / A)
        else:
            return mat.applyfunc(lambda f: sp.diff(f, ps) / B)

    # Levi-Civita connection coefficients Gamma[a][b][c] = <nabla_{e_a} e_b, e_c>
    # Nonzero:
    #   nabla_{e_1} e_0 = (A'/A) e_1 => Gamma[1][0][1] = +A'/A, Gamma[1][1][0] = -A'/A
    #   nabla_{e_2} e_0 = (B'/B) e_2 => Gamma[2][0][2] = +B'/B, Gamma[2][2][0] = -B'/B
    Gamma = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    Gamma[1][0][1] = Ap / A
    Gamma[1][1][0] = -Ap / A
    Gamma[2][0][2] = Bp / B
    Gamma[2][2][0] = -Bp / B

    # Spin connection matrix Omega_a = (1/4) sum_{b,c} <nabla_{e_a} e_b, e_c> c_b c_c
    Omega = []
    for a_i in range(3):
        Oa = sp.zeros(2, 2)
        for b_i in range(3):
            for c_i in range(3):
                if Gamma[a_i][b_i][c_i] != 0:
                    Oa += sp.Rational(1, 4) * Gamma[a_i][b_i][c_i] * (C[b_i] * C[c_i])
        Omega.append(sp.simplify(Oa))

    # Sanity check: [Omega_a, c_d] == sum_c Gamma[a][d][c] c_c (metric compatibility of Clifford action)
    compat_ok = True
    for a_i in range(3):
        for d_i in range(3):
            lhs = sp.simplify(Omega[a_i] * C[d_i] - C[d_i] * Omega[a_i])
            rhs = sum((Gamma[a_i][d_i][c_i] * C[c_i] for c_i in range(3)), sp.zeros(2, 2))
            if sp.simplify(lhs - rhs) != sp.zeros(2, 2):
                compat_ok = False

    def nabla_LC(idx, spinor):
        return e_deriv(idx, spinor) + Omega[idx] * spinor

    def Dirac_LC(spinor):
        return sum((C[i] * nabla_LC(i, spinor) for i in range(3)), sp.zeros(2, 1))

    # Bochner Laplacian: nabla^* nabla psi = -sum_i (nabla_{e_i} nabla_{e_i} psi - nabla_{nabla_{e_i} e_i} psi)
    # Here sum_i nabla_{e_i} e_i = -(A'/A + B'/B) e_0.
    div_e0 = Ap / A + Bp / B

    def rough_lap_LC(spinor):
        res = sp.zeros(2, 1)
        for i in range(3):
            res -= nabla_LC(i, nabla_LC(i, spinor))
        res -= div_e0 * nabla_LC(0, spinor)
        return res

    # Exact scalar curvature R = 2(m1 + m2 + m3)
    m1 = -(Ap * Bp) / (A * B)
    m2 = -Bpp / B
    m3 = -App / A
    R_scal = sp.simplify(2 * (m1 + m2 + m3))

    # Verify Lichnerowicz first! D^2 psi - nabla^* nabla psi == (1/4) R psi
    lich_diff = (Dirac_LC(Dirac_LC(psi)) - rough_lap_LC(psi) - sp.Rational(1, 4) * R_scal * psi).applyfunc(
        lambda e: sp.simplify(sp.expand(e))
    )
    lich_ok = lich_diff == sp.zeros(2, 1)

    # Now define general diagonal K = diag(k1(th), k2(th), k3(th)) satisfying Gauss on O(2)xO(2):
    # Rather than square roots, express A'', B'', A'B' via Gauss:
    # m1 = k2 k3, m2 = k1 k3, m3 = k1 k2, i.e.,
    #   R_scal = 2(k1 k2 + k2 k3 + k3 k1) identically!
    # We keep k1(th), k2(th), k3(th) as arbitrary smooth functions and substitute
    #   App -> -A * k1 * k2, Bpp -> -B * k1 * k3, and (Ap*Bp) -> -A*B*k2*k3 (note Ap*Bp appears in R_scal!).
    # Wait: let's substitute R_scal directly via Gauss ONLY inside the curvature identity?
    # Even cleaner: pick an explicit NON-REALIZABLE O(2)xO(2) metric with rational k_i(th)?
    # Better yet: use symbolic k1(th), k2(th), k3(th) and substitute the exact Gauss relations
    #   App = -A k1 k2, Bpp = -B k1 k3, and Ap*Bp = -A B k2 k3
    # (Wait: in (D^pm)^2 - (nabla^pm)^* nabla^pm, derivatives of A, B appear ONLY up to second order via R_scal,
    #  plus first order A'/A, B'/B in div K! Let's check directly with arbitrary k1(th), k2(th), k3(th)!)
    k1 = sp.Function("k1")(th)
    k2 = sp.Function("k2")(th)
    k3 = sp.Function("k3")(th)
    ks = [k1, k2, k3]
    trK = k1 + k2 + k3

    # Contracted Codazzi defect: d(tr K) - div K.
    # For diagonal K = diag(k1(th), k2(th), k3(th)) on O(2)xO(2):
    #   (div K)_0 = e_0(k1) + <nabla_{e_1} e_1, e_0>(k2 - k1) + <nabla_{e_2} e_2, e_0>(k3 - k1)
    # Wait: check definition (div K)(e_a) = sum_i (nabla_{e_i} K)(e_i, e_a)
    #   = sum_i [ e_i(K(e_i, e_a)) - K(nabla_{e_i} e_i, e_a) - K(e_i, nabla_{e_i} e_a) ]
    # For a = 0:
    #   i=0: k1'
    #   i=1: -K(-(A'/A) e_0, e_0) - K(e_1, (A'/A) e_1) = (A'/A)(k1 - k2)
    #   i=2: -K(-(B'/B) e_0, e_0) - K(e_2, (B'/B) e_2) = (B'/B)(k1 - k3)
    # For a = 1, 2: (div K)_1 = 0, (div K)_2 = 0.
    divK_0 = sp.diff(k1, th) + (Ap / A) * (k1 - k2) + (Bp / B) * (k1 - k3)
    dtrK_0 = sp.diff(trK, th)
    cod_defect_0 = sp.simplify(dtrK_0 - divK_0)  # nonzero for general k1, k2, k3, A, B!

    # Check BOTH signs + (sgn = +1) and - (sgn = -1)
    # nabla^pm_{e_i} = nabla_{e_i} - sgn * (1/2) k_i C[i]
    # D^pm = sum_i C[i] nabla^pm_{e_i}
    gauss_subs = {App: -A * k1 * k2, Bpp: -B * k1 * k3}
    # After substituting App and Bpp, replace remaining Ap*Bp -> -A*B*k2*k3 via poly/subs on Ap*Bp
    def apply_gauss(expr):
        e = sp.expand(expr.subs(gauss_subs))
        # Replace (Ap * Bp) / (A * B) -> -k2 * k3 cleanly by replacing Ap * Bp -> -A * B * k2 * k3
        e = sp.expand(e.subs(Ap * Bp, -A * B * k2 * k3))
        return sp.simplify(e)

    both_signs_ok = True
    Dpm_shift_ok = True
    for sgn in (+1, -1):
        def nabla_pm(idx, spinor, _s=sgn):
            return nabla_LC(idx, spinor) - _s * sp.Rational(1, 2) * ks[idx] * (C[idx] * spinor)

        def D_pm(spinor, _s=sgn):
            return sum((C[i] * nabla_pm(i, spinor, _s) for i in range(3)), sp.zeros(2, 1))

        # Check D^pm psi == (D + sgn * (1/2) tr K) psi
        dpm_diff = (D_pm(psi) - (Dirac_LC(psi) + sgn * sp.Rational(1, 2) * trK * psi)).applyfunc(sp.simplify)
        if dpm_diff != sp.zeros(2, 1):
            Dpm_shift_ok = False

        # (nabla^pm)^* nabla^pm psi = -sum_i nabla^pm_{e_i} nabla^pm_{e_i} psi - div_e0 * nabla^pm_{e_0} psi
        rough_pm = sp.zeros(2, 1)
        for i in range(3):
            rough_pm -= nabla_pm(i, nabla_pm(i, psi))
        rough_pm -= div_e0 * nabla_pm(0, psi)

        lhs = D_pm(D_pm(psi)) - rough_pm
        # RHS of Theorem 34:
        #   sgn * (1/2) (d(tr K) - div K) . psi + sgn * sum_i (T_1(K) e_i) . nabla^pm_{e_i} psi
        rhs = sgn * sp.Rational(1, 2) * cod_defect_0 * (C[0] * psi)
        for i in range(3):
            t1_i = trK - ks[i]
            rhs += sgn * t1_i * (C[i] * nabla_pm(i, psi))

        residual = (lhs - rhs).applyfunc(apply_gauss)
        if residual != sp.zeros(2, 1):
            both_signs_ok = False

    check(
        "P2a [symbolic]: Thm 34 exact chiral Weitzenbock identity on general non-homogeneous O(2)xO(2) (both + and -, nonzero Cod defect)",
        cliff_ok and compat_ok and lich_ok and Dpm_shift_ok and both_signs_ok and cod_defect_0 != 0,
        f"cliff={cliff_ok}, lich={lich_ok}, Dpm_shift={Dpm_shift_ok}, both_signs={both_signs_ok}, cod_defect_0={cod_defect_0}",
    )

    # Control C1b: (1) flipping the sign of the 0th-order contracted Codazzi term breaks the identity;
    # (2) breaking Gauss (adding +c_err to R_scal without changing K) leaves +(1/2) c_err psi residual!
    # Test on the plus sign directly:
    # Since LHS - RHS == 0 on Gauss, flipping sign of cod_defect_0 changes residual by +cod_defect_0 C[0] psi != 0.
    # Let's compute explicitly without applying Gauss to check the exact Gauss defect coefficient too!
    def nabla_p(idx, spinor):
        return nabla_LC(idx, spinor) - sp.Rational(1, 2) * ks[idx] * (C[idx] * spinor)

    def D_p(spinor):
        return sum((C[i] * nabla_p(i, spinor) for i in range(3)), sp.zeros(2, 1))

    rough_p = -sum((nabla_p(i, nabla_p(i, psi)) for i in range(3)), sp.zeros(2, 1)) - div_e0 * nabla_p(0, psi)
    lhs_p = D_p(D_p(psi)) - rough_p
    rhs_p_true = sp.Rational(1, 2) * cod_defect_0 * (C[0] * psi) + sum(
        ((trK - ks[i]) * (C[i] * nabla_p(i, psi)) for i in range(3)), sp.zeros(2, 1)
    )
    rhs_p_flip = -sp.Rational(1, 2) * cod_defect_0 * (C[0] * psi) + sum(
        ((trK - ks[i]) * (C[i] * nabla_p(i, psi)) for i in range(3)), sp.zeros(2, 1)
    )
    res_flip = (lhs_p - rhs_p_flip).applyfunc(apply_gauss)
    # Without Gauss substitution, lhs_p - rhs_p_true == (1/4)(R_scal - 2 sigma_2(K)) psi!
    sig2_K = k1 * k2 + k2 * k3 + k3 * k1
    res_no_gauss = (lhs_p - rhs_p_true).applyfunc(lambda e: sp.simplify(sp.expand(e)))
    expected_no_gauss = sp.Rational(1, 4) * (R_scal - 2 * sig2_K) * psi
    gauss_defect_ok = (res_no_gauss - expected_no_gauss).applyfunc(sp.simplify) == sp.zeros(2, 1)
    check(
        "C1b [control]: Thm 34 breaks if Codazzi sign is flipped or Gauss R = 2 sigma_2(K) fails",
        res_flip != sp.zeros(2, 1) and gauss_defect_ok,
        f"flip_nonzero={res_flip != sp.zeros(2,1)}, off_gauss_residual=(1/4)(R-2sigma2)psi: {gauss_defect_ok}",
    )

    # P2b: Unit round S^3 in left-invariant orthonormal frame [e_j, e_k] = 2 e_i (so nabla_{e_i} e_j = e_k cyclically)
    # Spin connection: Omega_a = (1/4) sum_{b,c} eps_{abc} c_b c_c.
    # For a = 0: eps_{012} = +1, eps_{021} = -1 => Omega_0 = (1/2) c_1 c_2 = (1/2) (-i s2)(-i s3) = -(1/2) (i s1) = +(1/2) c_0!
    # Wait: check [Omega_0, c_1] = (1/2)[c_0, c_1] = c_0 c_1 = -c_2... let's compute via exact Gamma!
    eps3 = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    Omega_S3 = []
    for a_i in range(3):
        Oa = sp.zeros(2, 2)
        for b_i in range(3):
            for c_i in range(3):
                g_abc = eps3.get((a_i, b_i, c_i), 0)
                if g_abc:
                    Oa += sp.Rational(1, 4) * g_abc * (C[b_i] * C[c_i])
        Omega_S3.append(sp.simplify(Oa))
    # Notice Omega_S3[a] = +(1/2) C[a] (check: (-i s2)(-i s3) = -i s1 = c_0, times 2 * 1/4 = +(1/2) c_0!).
    # So for K_tilde = +I:
    #   nabla^+_{e_a} (const psi) = (Omega_S3[a] - (1/2) C[a]) psi = 0 IDENTICALLY!
    # Thus EVERY constant spinor in the left-invariant frame is nabla^+-parallel on unit S^3!
    psi0 = sp.Matrix([sp.Symbol("z1"), sp.Symbol("z2")])
    parallel_plus = all(sp.simplify((Omega_S3[a] - sp.Rational(1, 2) * C[a]) * psi0) == sp.zeros(2, 1) for a in range(3))
    D_plus_psi0 = sum((C[a] * (Omega_S3[a] - sp.Rational(1, 2) * C[a]) * psi0 for a in range(3)), sp.zeros(2, 1))
    # Also check nabla^- on psi0: nabla^-_{e_a} psi0 = +C[a] psi0, D^- psi0 = -3 psi0, (D^-)^2 psi0 = 9 psi0,
    # (nabla^-)^* nabla^- psi0 = -sum_a C[a]^2 psi0 = +3 psi0,
    # RHS of Thm 34 for '-': 0 - sum_a (2 C[a])(C[a] psi0) = +6 psi0 == 9 - 3!
    nab_m = [Omega_S3[a] + sp.Rational(1, 2) * C[a] for a in range(3)]
    D_m_mat = sum((C[a] * nab_m[a] for a in range(3)), sp.zeros(2, 2))
    rough_m_mat = -sum((nab_m[a] * nab_m[a] for a in range(3)), sp.zeros(2, 2))
    rhs_m_mat = -sum((2 * C[a] * nab_m[a] for a in range(3)), sp.zeros(2, 2))
    s3_minus_ok = sp.simplify((D_m_mat * D_m_mat - rough_m_mat - rhs_m_mat) * psi0) == sp.zeros(2, 1)
    check(
        "P2b [symbolic]: Thm 34 on unit round S^3: constant spinors are nabla^+-parallel & nabla^- checks 9 - 3 = 6",
        parallel_plus and sp.simplify(D_plus_psi0) == sp.zeros(2, 1) and s3_minus_ok,
        f"nabla^+_parallel={parallel_plus}, nabla^-_check={s3_minus_ok}",
    )


# ============================================================================
# P3: Theorem 36 -- Intrinsic 1-jet Seam Recovery & Tight S^2 x S^1 Tube
# ============================================================================
def run_p3():
    # P3a: General smooth K(s) across generic fold s = 0 with arbitrary O(s) symmetric perturbations
    # and arbitrary O(s) orthogonal frame rotation R(s) = I + s W + (1/2) s^2 W^2 (W skew-symmetric)
    s = sp.Symbol("s", real=True)
    al, k2, k3 = sp.symbols("al k2 k3", positive=True)
    beta, g2, g3, p2, p3, k23 = sp.symbols("beta g2 g3 p2 p3 k23", real=True)
    w12, w13, w23 = sp.symbols("w12 w13 w23", real=True)

    K_s = sp.Matrix([
        [al * s + beta * s**2, p3 * s, p2 * s],
        [p3 * s, k2 + g2 * s, k23 * s],
        [p2 * s, k23 * s, k3 + g3 * s],
    ])
    M_s = K_s.adjugate()
    M0 = M_s.subs(s, 0)
    # Frame-rotated M_rot(s) = R(s)^T M(s) R(s), where R(s) = I + s W + O(s^2)
    W = sp.Matrix([[0, w12, w13], [-w12, 0, w23], [-w13, -w23, 0]])
    R_s = sp.eye(3) + s * W
    M_rot = (R_s.T * M_s * R_s)
    dM_rot_0 = M_rot.applyfunc(lambda e: sp.diff(e, s).subs(s, 0))
    dM_E0 = dM_rot_0[1:, 1:]  # restriction to E_0 = span(e_2, e_3)
    expected_E0 = sp.diag(al * k3, al * k2)

    # Check det M(s) = m1 mu2 mu3 s^2 + O(s^3)
    m1 = M0[0, 0]
    mu2, mu3 = dM_E0[0, 0], dM_E0[1, 1]
    detM_series = sp.Poly(sp.expand(M_s.det()), s)
    c0 = detM_series.coeff_monomial(1)
    c1 = detM_series.coeff_monomial(s)
    c2 = sp.simplify(detM_series.coeff_monomial(s**2) - m1 * mu2 * mu3)

    # Recovery formulas
    k2_rec = sp.simplify(sp.sqrt(m1 * mu3 / mu2))
    k3_rec = sp.simplify(sp.sqrt(m1 * mu2 / mu3))
    al_rec = sp.simplify(sp.sqrt(mu2 * mu3 / m1))

    # Smooth limit sign(s) K_tilde(s) -> K(0) as s -> 0^+ (since det M = m1 mu2 mu3 s^2 + O(s^3),
    # sqrt(det M) = |s| sqrt(m1 mu2 mu3) (1 + O(s)), so sign(s) sqrt(det M) M^{-1} = sign(s) (|s|/s) K(s) = K(s)!)
    # Verify M(s) * K(s) == (det K(s)) I => sign(s) sqrt(det M) M^{-1} = sign(s) |det K| / (det K) K(s) = K(s) for s > 0 and s < 0!
    detK_c0 = sp.Poly(sp.expand(K_s.det()), s).coeff_monomial(1)
    detK_c1 = sp.simplify(sp.Poly(sp.expand(K_s.det()), s).coeff_monomial(s) - al * k2 * k3)
    check(
        "P3a [symbolic]: Thm 36(1) frame-independent (nabla_s M)|_{E0}=diag(al k3, al k2), det M = m1 mu2 mu3 s^2 + O(s^3), exact recovery",
        M0 == sp.diag(k2 * k3, 0, 0)
        and sp.simplify(dM_E0 - expected_E0) == sp.zeros(2, 2)
        and c0 == 0 and c1 == 0 and c2 == 0
        and k2_rec == k2 and k3_rec == k3 and al_rec == al
        and detK_c0 == 0 and detK_c1 == 0,
        f"dM_E0={list(dM_E0.diagonal())}, detM_coeffs=({c0},{c1},{c2}), rec=({k2_rec},{k3_rec},{al_rec})",
    )

    # Control C1c: Non-transverse fold k1 = beta s^2 (alpha = 0)
    K_nt = K_s.subs(al, 0)
    M_nt = K_nt.adjugate()
    dM_nt_E0 = M_nt.applyfunc(lambda e: sp.diff(e, s).subs(s, 0))[1:, 1:]
    detM_nt = sp.Poly(sp.expand(M_nt.det()), s)
    low_coeffs = [detM_nt.coeff_monomial(s**k) for k in range(4)]
    c4_nt = sp.simplify(detM_nt.coeff_monomial(s**4))
    check(
        "C1c [control]: non-transverse fold k1=beta s^2 (al=0) gives (d_s M)|_{E0}=0 and det M = O(s^4)",
        dM_nt_E0 == sp.zeros(2, 2) and all(c == 0 for c in low_coeffs) and c4_nt != 0,
        f"low_order_coeffs={low_coeffs}, s^4_coeff={c4_nt}",
    )

    # P3b: Explicit embedded S^2 x S^1 tube in E^4
    R_maj, r_min = sp.symbols("R_maj r_min", positive=True)
    ph, th, ps = sp.symbols("ph th ps", real=True)
    X = sp.Matrix([
        (R_maj + r_min * sp.cos(th)) * sp.cos(ph),
        (R_maj + r_min * sp.cos(th)) * sp.sin(ph),
        r_min * sp.sin(th) * sp.cos(ps),
        r_min * sp.sin(th) * sp.sin(ps),
    ])
    coords = [ph, th, ps]
    dX = [X.applyfunc(lambda e: sp.diff(e, c)) for c in coords]
    g = sp.Matrix([[sp.trigsimp(dX[i].dot(dX[j])) for j in range(3)] for i in range(3)])
    g_exp = sp.diag((R_maj + r_min * sp.cos(th)) ** 2, r_min**2, r_min**2 * sp.sin(th) ** 2)

    N = sp.Matrix([
        sp.cos(th) * sp.cos(ph),
        sp.cos(th) * sp.sin(ph),
        sp.sin(th) * sp.cos(ps),
        sp.sin(th) * sp.sin(ps),
    ])
    N_unit = sp.trigsimp(N.dot(N)) == 1
    N_orth = all(sp.trigsimp(N.dot(dX[i])) == 0 for i in range(3))

    # Second fundamental form h_{ab} = +<d_a N, d_b X> (check sign: for sphere of radius r with outward N, dN = (1/r) dX => K = +(1/r) I)
    dN = [N.applyfunc(lambda e: sp.diff(e, c)) for c in coords]
    h = sp.Matrix([[sp.trigsimp(dN[i].dot(dX[j])) for j in range(3)] for i in range(3)])
    K_tube = sp.simplify(g.inv() * h)
    K_exp = sp.diag(sp.cos(th) / (R_maj + r_min * sp.cos(th)), 1 / r_min, 1 / r_min)
    M_tube = sp.simplify(K_tube.adjugate())
    M_exp = sp.diag(1 / r_min**2, sp.cos(th) / (r_min * (R_maj + r_min * sp.cos(th))), sp.cos(th) / (r_min * (R_maj + r_min * sp.cos(th))))

    # Intrinsic Einstein tensor of warped product g = (R + r cos th)^2 dph^2 + r^2 dth^2 + r^2 sin^2 th dps^2
    # In arclength s_th = r th: A(s_th) = R + r cos(s_th/r), B(s_th) = r sin(s_th/r)
    # Wait: M = diag(m_ph, m_th, m_ps) where (remember O(2)xO(2) coordinate order is (th, ph, ps)!):
    #   m_th = -A' B' / (A B) = (r sin(th) / r) * (r cos(th) / r) / ... wait: A' = -sin th, B' = cos th => -A' B' / (A B) = sin th cos th / ((R+r cos th) r sin th) = cos th / (r(R+r cos th))!
    #   m_ph = -B'' / B = (1/r^2)!
    #   m_ps = -A'' / A = (cos th / r) / (R + r cos th) = cos th / (r(R+r cos th))!
    A_t = R_maj + r_min * sp.cos(th)
    B_t = r_min * sp.sin(th)
    Ap_t, App_t = sp.diff(A_t, th) / r_min, sp.diff(A_t, th, 2) / r_min**2
    Bp_t, Bpp_t = sp.diff(B_t, th) / r_min, sp.diff(B_t, th, 2) / r_min**2
    M_intr = sp.diag(sp.simplify(-Bpp_t / B_t), sp.simplify(-(Ap_t * Bp_t) / (A_t * B_t)), sp.simplify(-App_t / A_t))
    gauss_tube_ok = sp.simplify(M_intr - M_tube) == sp.zeros(3, 3)

    # Signed Gauss integral & total absolute curvature J (assuming R_maj > r_min > 0 so R + r cos th > 0)
    # dV = (R_maj + r_min cos th) r_min^2 sin th dth dph dps (for th in [0, pi])
    dV_fac = (R_maj + r_min * sp.cos(th)) * r_min**2 * sp.sin(th)
    detK_dV = sp.simplify(K_tube.det() * dV_fac)  # = cos(th) sin(th)
    int_signed = 4 * sp.pi**2 * sp.integrate(detK_dV, (th, 0, sp.pi))
    int_abs = 4 * sp.pi**2 * (
        sp.integrate(detK_dV, (th, 0, sp.pi / 2)) + sp.integrate(-detK_dV, (th, sp.pi / 2, sp.pi))
    )

    # Seam recovery at th = pi/2 with signed distance s = r_min * (pi/2 - th) (positive on U_+ where th < pi/2)
    # d/ds = -(1/r_min) d/dth
    m1_s = M_tube[0, 0].subs(th, sp.pi / 2)
    mu2_s = sp.simplify((-sp.diff(M_tube[1, 1], th) / r_min).subs(th, sp.pi / 2))
    mu3_s = sp.simplify((-sp.diff(M_tube[2, 2], th) / r_min).subs(th, sp.pi / 2))
    k2_t_rec = sp.simplify(sp.sqrt(m1_s * mu3_s / mu2_s))
    k3_t_rec = sp.simplify(sp.sqrt(m1_s * mu2_s / mu3_s))
    al_t_rec = sp.simplify(sp.sqrt(mu2_s * mu3_s / m1_s))
    al_t_true = sp.simplify((-sp.diff(K_tube[0, 0], th) / r_min).subs(th, sp.pi / 2))

    check(
        "P3b [symbolic]: Thm 36(2) S^2 x S^1 tube: g, N, K, M=adj K=M_intr, int det K dV=0, J=4pi^2, exact seam recovery",
        sp.simplify(g - g_exp) == sp.zeros(3, 3)
        and N_unit and N_orth
        and sp.simplify(K_tube - K_exp) == sp.zeros(3, 3)
        and sp.simplify(M_tube - M_exp) == sp.zeros(3, 3)
        and gauss_tube_ok
        and int_signed == 0
        and sp.simplify(int_abs - 4 * sp.pi**2) == 0
        and k2_t_rec == 1 / r_min and k3_t_rec == 1 / r_min and al_t_rec == al_t_true,
        f"int_detK={int_signed}, J={int_abs}, seam_rec=({k2_t_rec},{k3_t_rec},{al_t_rec})",
    )


# ============================================================================
# P4: Theorem 37 -- Codazzi-Constrained Jet Count & Exact A_{2m-1} Hierarchy
# ============================================================================
def run_p4():
    # P4a: Exact jet count for double zero K|_{E_0}(p,0) = 0 and d_{S^3}(K|_{E_0})(p,0) = 0
    # Unconstrained symmetric 2x2 matrix K_{ab} (a,b in {1,2}) has 3 values and 3x3 = 9 1st derivatives -> 12.
    # WITH Codazzi symmetry nabla_i K_{jk} = nabla_j K_{ik} (totally symmetric 3-tensor D_{ijk} in R^3):
    # The entries in d_{S^3}(K|_{E_0}) are D_{i,a,b} for i in {1,2,3}, a,b in {1,2} (a <= b):
    #   - i in {1,2}: D_{a,b,c} for a,b,c in {1,2} totally symmetric => Sym^3(R^2), dimension 4!
    #     (Specifically D_{111}, D_{112}, D_{122}, D_{222}; note D_{2,11} == D_{1,12} and D_{1,22} == D_{2,12}.)
    #   - i = 3: D_{3,11}, D_{3,12}, D_{3,22} => 3 independent components (Sym^2(R^2)).
    # Build the explicit linear map from Sym^3(R^3) (10-dim space of Codazzi 1-jets) to R^9 (d_i K_{ab}, i=1..3, a<=b in {1,2})
    # and compute its exact rank!
    # Basis of Sym^3(R^3): sorted triples (i <= j <= k) in {0,1,2}^3 (10 elements).
    sym3_basis = [(i, j, k) for i in range(3) for j in range(i, 3) for k in range(j, 3)]
    idx_map = {t: idx for idx, t in enumerate(sym3_basis)}
    # Equations: for i in {0,1,2} and (a,b) in {(0,0),(0,1),(1,1)} -> 9 rows
    rows = []
    for i in range(3):
        for (a, b) in ((0, 0), (0, 1), (1, 1)):
            row = [0] * len(sym3_basis)
            key = tuple(sorted((i, a, b)))
            row[idx_map[key]] = 1
            rows.append(row)
    M_cod_1jet = sp.Matrix(rows)
    rank_1jet_cod = M_cod_1jet.rank()
    total_cod_eqs = 3 + rank_1jet_cod  # 3 zero-jet + 7 Codazzi-independent 1-jet = 10
    codim_cod = total_cod_eqs - 4      # 4 variables (p in S^3, delta in R) => codim 6
    check(
        "P4a [symbolic]: Thm 37(1) Codazzi-constrained 1-jet rank = 7 (10 eqs in 4 vars -> codim 6 >= 2; unconstrained 12 -> codim 8)",
        len(sym3_basis) == 10 and M_cod_1jet.rows == 9 and rank_1jet_cod == 7 and total_cod_eqs == 10 and codim_cod == 6,
        f"unconstrained=3+9=12 (codim 8), Codazzi_constrained=3+{rank_1jet_cod}={total_cod_eqs} (codim {codim_cod})",
    )

    # P4b: Exact A_{2m-1} integral I_m = (pi/2) int_{-1}^1 (1 - y^{2m})^2 dy = 8 pi m^2 / ((2m+1)(4m+1))
    m_sym = sp.Symbol("m", integer=True, positive=True)
    y = sp.Symbol("y", real=True)
    I_m_sym = sp.simplify(sp.Rational(1, 2) * sp.pi * sp.integrate((1 - y ** (2 * m_sym)) ** 2, (y, -1, 1)))
    I_m_exp = 8 * sp.pi * m_sym**2 / ((2 * m_sym + 1) * (4 * m_sym + 1))
    # Prefactors 4 * I_m (and for m=1 with c_eff = lam1 / 2 -> factor 2^{1/2})
    pref_m1 = sp.simplify(4 * I_m_exp.subs(m_sym, 1) * sp.sqrt(2))  # 32 sqrt(2) pi / 15
    pref_m2 = sp.simplify(4 * I_m_exp.subs(m_sym, 2))               # 128 pi / 45
    pref_m3 = sp.simplify(4 * I_m_exp.subs(m_sym, 3))               # 288 pi / 91
    check(
        "P4b [symbolic]: Thm 37(2) exact A_{2m-1} integral I_m = 8pi m^2/((2m+1)(4m+1)) & exact m=1,2,3 prefactors",
        sp.simplify(I_m_sym - I_m_exp) == 0
        and pref_m1 == 32 * sp.sqrt(2) * sp.pi / 15
        and pref_m2 == 128 * sp.pi / 45
        and pref_m3 == 288 * sp.pi / 91,
        f"I_m={I_m_sym}, prefs=({pref_m1}, {pref_m2}, {pref_m3})",
    )

    # P4c: Direct 3D numerical quadrature of 2 int_{k1(x,delta)<0} (-k1) k2(x) k3(x) dx
    # WITH higher-weight perturbation terms and spatially varying k2(x), k3(x)!
    # Parameterize the exact perturbed region by cylindrical-like coordinates:
    #   x1 = s1 * y1,  x2 = s2 * r cos(phi),  x3 = s3 * r sin(phi),
    #   where s1 = (a delta / c_eff)^{1/(2m)}, s2 = sqrt(2 a delta / lam2), s3 = sqrt(2 a delta / lam3).
    # For each (y1, phi), find the exact boundary r_max(y1, phi) where k1(x(y1, r, phi), delta) = 0
    # by Newton's method from r0 = sqrt(max(0, 1 - y1^{2m})) (exact to 1e-15!) and integrate r in [0, r_max]
    # with Gauss-Legendre!
    a_val, lam2, lam3, c_eff = 1.7, 2.3, 3.1, 1.4
    k20, k30 = 1.9, 2.6
    # Use Gauss-Legendre in y1 on [-1.05, 1.05] (or exact y1-roots), phi on [0, 2pi), u = r/r_max on [0, 1]
    gl_y, gw_y = np.polynomial.legendre.leggauss(64)
    gl_u, gw_u = np.polynomial.legendre.leggauss(24)
    n_phi = 24
    phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    dphi = 2.0 * math.pi / n_phi

    def eval_excess(m_int, delta):
        s1 = (a_val * delta / c_eff) ** (1.0 / (2.0 * m_int))
        s2 = math.sqrt(2.0 * a_val * delta / lam2)
        s3 = math.sqrt(2.0 * a_val * delta / lam3)

        def k1_fn(x1, x2, x3):
            # Exact leading model + genuine higher-weight perturbations (weight > 1):
            # wt(x1^{2m+1}) = 1 + 1/(2m), wt(x1 x2^2) = 1 + 1/(2m), wt(x2^3) = 3/2
            return (
                -a_val * delta
                + 0.5 * (lam2 * x2**2 + lam3 * x3**2)
                + c_eff * (x1 ** (2 * m_int))
                + 0.3 * (x1 ** (2 * m_int + 1))
                + 0.5 * x1 * (x2**2)
                + 0.2 * (x2**3)
            )

        # Find exact left/right y1-endpoints where k1(s1*y1, 0, 0) = 0 via Newton
        def find_y1_root(y_init):
            y_cur = y_init
            for _ in range(15):
                x1 = s1 * y_cur
                f = -a_val * delta + c_eff * (x1 ** (2 * m_int)) + 0.3 * (x1 ** (2 * m_int + 1))
                df = (2 * m_int * c_eff * (x1 ** (2 * m_int - 1)) + 0.3 * (2 * m_int + 1) * (x1 ** (2 * m_int))) * s1
                y_cur -= f / df
            return y_cur

        y_lo = find_y1_root(-1.0)
        y_hi = find_y1_root(+1.0)
        ys = 0.5 * (y_hi - y_lo) * gl_y + 0.5 * (y_hi + y_lo)
        wys = 0.5 * (y_hi - y_lo) * gw_y
        # u in [0, 1] for r = r_max * u
        us = 0.5 * (gl_u + 1.0)
        wus = 0.5 * gw_u

        total = 0.0
        cph = np.cos(phis)
        sph = np.sin(phis)
        for y1, wy1 in zip(ys, wys):
            x1 = s1 * y1
            # Exact radial initial guess from k1(x1, 0, 0) < 0 so shifted roots y_lo < -1 never overshoot
            k1_axis = k1_fn(x1, 0.0, 0.0)
            r0 = math.sqrt(max(0.0, -k1_axis / (a_val * delta)))
            r = np.full(n_phi, r0)
            for _ in range(12):
                x2 = s2 * r * cph
                x3 = s3 * r * sph
                f = k1_fn(x1, x2, x3)
                df = (lam2 * x2 + 1.0 * x1 * x2 + 0.6 * x2**2) * (s2 * cph) + (lam3 * x3) * (s3 * sph)
                r = np.maximum(1e-15, r - f / df)
            # Integrate u in [0, 1]: r_grid = r[:, None] * us[None, :]
            R_g = r[:, None] * us[None, :]
            X2 = s2 * R_g * cph[:, None]
            X3 = s3 * R_g * sph[:, None]
            K1 = k1_fn(x1, X2, X3)
            K2 = k20 * (1.0 + 0.4 * x1 - 0.2 * X3)
            K3 = k30 * (1.0 - 0.3 * X2 + 0.1 * x1)
            # 2 * (-k1) * k2 * k3 * (s1 * s2 * s3 * r_max * R_g) du dphi dy1
            integrand = 2.0 * (-K1) * K2 * K3 * (r[:, None] * R_g)
            slice_val = float(np.sum(integrand * wus[None, :]) * dphi)
            total += wy1 * slice_val
        return total * s1 * s2 * s3

    ratios_1e8 = {}
    slopes = {}
    for m_int in (1, 2, 3):
        coeff = (
            (32.0 * math.pi * m_int**2 / ((2 * m_int + 1) * (4 * m_int + 1)))
            * (k20 * k30 * (a_val ** (2.0 + 1.0 / (2 * m_int))))
            / ((c_eff ** (1.0 / (2 * m_int))) * math.sqrt(lam2 * lam3))
        )
        exp_true = 2.0 + 1.0 / (2.0 * m_int)
        v_big = eval_excess(m_int, 1e-6)
        v_small = eval_excess(m_int, 1e-8)
        asym_small = coeff * (1e-8 ** exp_true)
        ratios_1e8[m_int] = v_small / asym_small
        slopes[m_int] = math.log(v_big / v_small) / math.log(1e-6 / 1e-8)

    p4c_ok = all(
        abs(ratios_1e8[m_int] - 1.0) < 1e-4 and abs(slopes[m_int] - (2.0 + 1.0 / (2.0 * m_int))) < 1e-3
        for m_int in (1, 2, 3)
    )
    check(
        "P4c [numeric, tol 1e-4]: Thm 37(2) 3D quadrature with higher-weight perturbations matches A_{2m-1} law for m=1,2,3",
        p4c_ok,
        ", ".join(f"m={m}: ratio={ratios_1e8[m]:.7f} slope={slopes[m]:.5f}" for m in (1, 2, 3)),
    )

    # Control C1d: Applying the m=1 (delta^{5/2}) law to an m=2 onset diverges as delta^{-1/4}
    v_m2_a = eval_excess(2, 1e-4)
    v_m2_b = eval_excess(2, 1e-8)
    ratio_wrong_a = v_m2_a / (1e-4 ** 2.5)
    ratio_wrong_b = v_m2_b / (1e-8 ** 2.5)
    blowup = ratio_wrong_b / ratio_wrong_a  # theoretically (1e-4 / 1e-8)^{1/4} = 10.0!
    check(
        "C1d [control]: m=1 (delta^{5/2}) scaling fails on m=2 A_3 onset (blows up by factor ~10 over 4 decades)",
        abs(blowup - 10.0) < 0.2,
        f"blowup_factor={blowup:.4f} (expected ~10.0 = 10^{{4/4}})",
    )


if __name__ == "__main__":
    print("=== test_3039: Extension E (R >= 0, Chiral Spinors, Fold Seams, A_{2m-1} Hierarchy) ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
