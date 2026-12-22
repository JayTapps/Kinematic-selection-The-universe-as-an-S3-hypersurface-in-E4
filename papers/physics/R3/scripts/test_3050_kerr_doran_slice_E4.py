#!/usr/bin/env python3
r"""test_3050_kerr_doran_slice_E4 — Exact all-spin Kerr Doran slice in flat E^4: shear form, Cartan M, Minkowski/prolate Codazzi obstruction, O(a^2) York-Cotton-York split, corrugation kernel, and 3-primitive Nash-Kuiper realization.

Serves:
  Piece 0 of working docs/current/further_explore_11dec26/ (00_kerr_doran_slice/kerr_doran_slice.md);
  extends derivation §§17, 32, 33; R3 §§3-4; MA §§3, 11; W1; W6; STATUS_LEDGER rows 12, 80, 96, 176.
  (Complements canon scripts test_621, test_3014, test_3015, test_3016.)

Conventions:
  - Units G = c = 1; Riemannian 3-metric signature (+, +, +) on the Kerr proper-time (Doran) slice h.
  - x = cos(theta), s = sin(theta) = sqrt(1 - x^2), Sigma = r^2 + a^2 x^2, alpha = sqrt(2 M r (r^2 + a^2)),
    r_+ = M + sqrt(M^2 - a^2) for 0 <= a <= M, and P_2(x) = (3 x^2 - 1) / 2.
  - Flat oblate-spheroidal orthonormal coframe:
      e_1^0 = sqrt(Sigma/(r^2+a^2)) dr,  e_2^0 = sqrt(Sigma) dtheta,  e_3^0 = sqrt(r^2+a^2) sin(theta) dphi~.
    Kerr Doran orthonormal coframe:
      e_1 = e_1^0 - beta e_3^0,  e_2 = e_2^0,  e_3 = e_3^0,
    with beta = a sin(theta) sqrt(2 M r) / sqrt((r^2 + a^2) Sigma).
  - Negative Einstein endomorphism M = -G(h) = (1/2) R I - Ric in the orthonormal coframe (e_1, e_2, e_3).
  - Conformal Killing operator K(X) = L_X delta - (2/3) (div X) delta on flat R^3.
  - Linearised Cotton-York tensor in flat spherical orthonormal frame:
      Y_{ij} = eps_{ikl} nabla_k (Ric^{(2)}_{lj} - (1/4) R^{(2)} delta_{lj}),  eps_{123} = +1.
  - Exact symbolic arithmetic in SymPy throughout; zero floating-point tolerances and zero nsimplify.

Pre-registered claims:
  P1 [exact symbolic] Proposition 1.1: h = (e_1^0 - beta e_3^0)^2 + (e_2^0)^2 + (e_3^0)^2, det_{h_0}(h) = 1,
     eigenvalues lambda_pm(beta) = ((sqrt(4 + beta^2) +- beta)/2)^2 with lambda_+ lambda_- = 1;
     d(beta^2)/d(x^2) < 0 and d(beta^2)/dr|_{x=0} < 0 on r > 0; beta(r_+, pi/2) = a/r_+ <= 1,
     reaching golden-ratio squares phi^{+-2} = (3 +- sqrt(5))/2 at extremality a = M.
  P2 [exact symbolic] Theorem 2.1: Independent Cartan-structure calculation in (e_1, e_2, e_3) yields all 6
     components of M = -G(h) (with corrected sign M_{12} = +M a^2 x sqrt(1-x^2)(3 a^4 x^2 + 5 a^2 r^2 x^2
     - 9 a^2 r^2 - 7 r^4)/(sqrt(r^2+a^2) Sigma^4)), M_{13} = M_{23} = 0, tr M = (1/2) R = -2 M a^2 r P_2/Sigma^3,
     det M = -M^3 a^6 r (1 + x^2) P_Kerr / ((r^2 + a^2) Sigma^9) with P_Kerr == B (test_3015) and
     P_Kerr - 9 r^2 (r^2 + a^2) >= 0 as an explicit sum of nonnegative terms on x in [-1, 1];
     signature (+, +, -) on r > 0; and M = M^{-2} diag(3, -3, 1), det M = -9 M^{-6} at (a=M, r=M, x=0).
  P3 [exact symbolic] Proposition 2.2: Leading O(a^2) limit M^{(2)} matches R3 Prop 4.2a with Q_Kerr = -M a^2;
     Minkowski R^{3,1} algebraic shape proxy K~_Mink = +-sqrt(det(+G)) G^{-1} passes det(+G) > 0 everywhere
     yet fails Codazzi at O(a): in the flat spherical orthonormal frame at theta = pi/2,
     Cod(K~_Mink)_{r phi phi} = +-11 sqrt(M) a / (2 r^{7/2}) and
     Cod(K~_Mink)_{r theta theta} = +-11 sqrt(M) a / (6 r^{7/2}) (identical E^4 Codazzi failure for
     prolate Hartle-Thorne stars Q > 0 under M a^2 -> Q).
  P4 [exact symbolic] Proposition 3.1: Under R3 Cor 3.6 twist dphi~ = dphi^ + a sqrt(2M) r^{-5/2} dr,
     h^{(0)} = delta, h^{(1)} = 0, and h^{(2)} = L_{X_obl} delta + h_2^{phys} with
     h_2^{phys} = (2 M a^2 sin^2 theta / r^3) diag(-1, 0, +1), tr(h_2^{phys}) = 0,
     div(h_2^{phys}) = -(M a^2 sin 2theta / r^4) e_theta, delta R(h_2^{phys}) = -4 M a^2 P_2 / r^5.
  P5 [exact symbolic] Theorem 3.2: T_harm = +K(X_harm) (with X_harm = r^{-2}(3 P_2 e_r + (d_theta P_2) e_theta))
     satisfies tr(T_harm) = 0, div(T_harm) = 0, delta R(T_harm) = 0, delta Y(T_harm) = 0, while
     delta Ric(T_harm) = -Hess(2 P_2 / r^3) != 0; the exact York split satisfies
     2 zeta_2 delta + L_{X_2} delta + h_2^{TT} = h_2^{phys}, -4 Delta zeta_2 = R^{(2)}, div X_2 = -3 zeta_2,
     tr(h_2^{TT}) = 0, div(h_2^{TT}) = 0, delta R(h_2^{TT}) = 0, and exact purely axial Cotton-York tensor
     Y^{(2)}(h_2^{phys}) = Y^{(2)}(h_2^{TT}) = -(3 M a^2 / r^6) offdiag(sin 2theta, (3/2) sin^2 theta),
     strictly independent of r_0.
  P6 [exact symbolic] Proposition 4.1 & Theorem 4.2: Spatial corrugation kernel K = sigma sqrt(det_{h_0} h) h^{-1}
     = sigma I + T_eff has exact eigenvalues (sigma lambda_-(beta), sigma, sigma lambda_+(beta)), uniformly
     pinched in [phi^{-2} sigma, phi^2 sigma] on {r >= r_+}; exact 3-primitive Cholesky identity (4.4)
     reproduces h - c^2 h_0 identically with third coefficient strictly positive iff
     0 < c < c_max(a) = (sqrt(4 + (a/r_+)^2) - a/r_+)/2 >= phi^{-1}, and slow-rotation expansion
     c_max(a) = 1 - a/(4M) + a^2/(32 M^2) - a^3/(16 M^3) + O(a^4).
  P7 [exact symbolic] Open Problem Row 80 (Smarr fast-spin comparison): Restricting the Doran slice h to r = r_+
     reproduces Smarr's 2D horizon metric with polar Gauss curvature K_Gauss(r_+, 0) = (r_+^2 - 3 a^2)/(r_+^2 + a^2)^2,
     vanishing at a = (sqrt(3)/2) M and negative for (sqrt(3)/2) M < a <= M; meanwhile on the 3D Doran leaf,
     beta_max(a) = a/r_+, lambda_min(K)/sigma = lambda_-(beta_max), and c_max(a) remain smooth and strictly
     positive across a = (sqrt(3)/2) M (where beta_max = 1/sqrt(3), c_max = (sqrt(39) - sqrt(3))/6) up to a = M.
  C1 [control, exact] Caught raw-draft sign/notation errors fail: (i) negated M_{12} disagrees with Cartan M
     and with M^{(2)}_{12}; (ii) -K(X_harm) != T_harm; (iii) using dP_2/dx = 3x instead of dP_2/dtheta breaks
     div(X_2) = -3 zeta_2 and the York reconstruction.
  C2 [control, exact] Schwarzschild a = 0 collapses beta, M, h_2^{phys}, and Y^{(2)} to zero; reversing the
     O(a^1) twist sign leaves a nonzero O(a^1) off-diagonal metric term.
  C3 [control, exact] (Edit, 11 December 2026 — old wording: "Perturbing X_2's radial constant (1/12 -> 1/12 + 1/10,
     off a_1 = 3 b_1 + 7/30) breaks div(h_2^{TT}) = 0 and div(X_2) = -3 zeta_2"):
     (i) perturbing X_2's radial constant (1/12 -> 1/12 + 1/10) adds a divergence-free radial r^{-2} P_2 field,
     so div(X_2) = -3 zeta_2 still holds while div(h_2^{TT}) = 0 breaks; (ii) perturbing X_2's meridional constant
     (-1/20 -> -1/20 + 1/10) breaks BOTH div(X_2) = -3 zeta_2 and div(h_2^{TT}) = 0.
  C4 [control, exact] Taking c = 13/20 > phi^{-1} makes the third Cholesky coefficient negative at the extremal
     horizon equator (r = M, a = M, theta = pi/2); and inside the extremal horizon at (r = M/2, theta = pi/2),
     beta = 4/sqrt(5) > 1 makes the exterior-valid contraction c = 3/5 < phi^{-1} fail shortness.

Re-posed checks (first run, 11 December 2026):
  - P5 failed on first run solely because SymPy's heuristic trigsimp left the trigonometric zero
    -sin(2*theta)*tan(theta) - cos(2*theta) + 1 == 0 uncollapsed in Y(T_harm) and Ric(T_harm) + Hess(2 P_2 / r^3).
    Replaced trigsimp with exact canonical reduction modulo cos(theta)^2 = 1 - sin(theta)^2; claim unchanged.
  - C3 failed on first run because a purely radial r^{-2} f(theta) e_r vector is identically divergence-free
    (div = r^{-2} d_r f = 0), so perturbing a_1 alone breaks div(h_2^{TT}) = 0 without breaking div(X_2) = -3 zeta_2.
    Re-posed C3 to verify both (i) radial perturbation breaks div(h_2^{TT}) = 0 with div(X_2) + 3 zeta_2 = 0, and
    (ii) meridional perturbation b_1 -> b_1 + 1/10 breaks both div(X_2) = -3 zeta_2 and div(h_2^{TT}) = 0.
"""
import sys
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def run_all():
    r, th, ph, M, a, c, r0, sig = sp.symbols("r theta phi M a c r_0 sigma", positive=True)
    xx = sp.Symbol("x", positive=True)  # represents cos(theta) in (0, 1); formulas are rational/even-odd in x
    s_th = sp.sin(th)
    c_th = sp.cos(th)
    s_x = sp.sqrt(1 - xx**2)
    r2a2 = r**2 + a**2

    # ------------------------------------------------------------------
    # P1: Proposition 1.1 — Exact shear form & exterior horizon maximum
    # ------------------------------------------------------------------
    Sig_th = r**2 + a**2 * c_th**2
    alpha = sp.sqrt(2 * M * r * r2a2)
    A_th = Sig_th / r2a2
    B_shift_th = a * s_th**2 * alpha / Sig_th
    h_coord = sp.Matrix([
        [A_th, 0, -A_th * B_shift_th],
        [0, Sig_th, 0],
        [-A_th * B_shift_th, 0, A_th * B_shift_th**2 + r2a2 * s_th**2],
    ])
    E0 = sp.diag(sp.sqrt(A_th), sp.sqrt(Sig_th), sp.sqrt(r2a2) * s_th)
    E0_inv = E0.inv()
    h_in_E0 = sp.simplify(E0_inv.T * h_coord * E0_inv)
    beta_th = a * s_th * sp.sqrt(2 * M * r) / sp.sqrt(r2a2 * Sig_th)
    h_shear_expected = sp.Matrix([
        [1, 0, -beta_th],
        [0, 1, 0],
        [-beta_th, 0, 1 + beta_th**2],
    ])
    p1_shear_ok = sp.simplify(h_in_E0 - h_shear_expected) == sp.zeros(3, 3)
    p1_det_ok = sp.simplify(h_in_E0.det() - 1) == 0

    b = sp.Symbol("beta", positive=True)
    H_b = sp.Matrix([[1, 0, -b], [0, 1, 0], [-b, 0, 1 + b**2]])
    lam_p = ((sp.sqrt(4 + b**2) + b) / 2) ** 2
    lam_m = ((sp.sqrt(4 + b**2) - b) / 2) ** 2
    p1_eig_ok = (
        sp.simplify(lam_p - (1 + b**2 / 2 + b * sp.sqrt(1 + b**2 / 4))) == 0
        and sp.simplify(lam_m - (1 + b**2 / 2 - b * sp.sqrt(1 + b**2 / 4))) == 0
        and sp.simplify((H_b - lam_p * sp.eye(3)).det()) == 0
        and sp.simplify((H_b - lam_m * sp.eye(3)).det()) == 0
        and sp.simplify((H_b - sp.eye(3)).det()) == 0
        and sp.simplify(lam_p * lam_m - 1) == 0
    )

    # Monotonicity of beta^2 in u = x^2 >= 0 and in r > 0 at u = 0
    u = sp.Symbol("u", nonnegative=True)
    beta2_u = 2 * M * a**2 * r * (1 - u) / (r2a2 * (r**2 + a**2 * u))
    dbeta2_du = sp.factor(sp.diff(beta2_u, u))
    # d/du [ (1-u)/(r^2 + a^2 u) ] = -(r^2 + a^2) / (r^2 + a^2 u)^2 < 0
    dbeta2_du_want = -2 * M * a**2 * r / (r**2 + a**2 * u) ** 2
    beta2_eq = beta2_u.subs(u, 0)  # 2 M a^2 / (r (r^2 + a^2))
    dbeta2_dr_eq = sp.factor(sp.diff(beta2_eq, r))
    dbeta2_dr_eq_want = -2 * M * a**2 * (3 * r**2 + a**2) / (r**2 * r2a2**2)

    rp = M + sp.sqrt(M**2 - a**2)
    # Using Kerr horizon identity rp^2 + a^2 = 2 M rp:
    p1_hor_id = sp.simplify(rp**2 + a**2 - 2 * M * rp) == 0
    beta2_rp_eq = sp.simplify(beta2_eq.subs(r, rp) - (a / rp) ** 2) == 0
    phi_gold = (1 + sp.sqrt(5)) / 2
    p1_ext_ok = (
        sp.simplify((a / rp).subs(a, M) - 1) == 0
        and sp.simplify(lam_p.subs(b, 1) - phi_gold**2) == 0
        and sp.simplify(lam_m.subs(b, 1) - phi_gold ** (-2)) == 0
    )
    p1_mono_ok = (
        sp.simplify(dbeta2_du - dbeta2_du_want) == 0
        and sp.simplify(dbeta2_dr_eq - dbeta2_dr_eq_want) == 0
    )
    check(
        "P1 [exact]: Prop 1.1 shear form, det=1, eigenvalues, exterior monotonicity, beta_max=a/r_+<=1, extremal phi^{+-2}",
        p1_shear_ok and p1_det_ok and p1_eig_ok and p1_mono_ok and p1_hor_id and beta2_rp_eq and p1_ext_ok,
        "all algebraic identities vanish identically",
    )

    # ------------------------------------------------------------------
    # P2: Theorem 2.1 — Direct Cartan computation of M = -G(h) in (e_1, e_2, e_3)
    # Work in the exact algebraic extension ring Q(r, x, a, M)[U, V, W, Z] with
    #   U^2 = Sigma,  V^2 = r^2 + a^2,  W^2 = 1 - x^2,  Z^2 = 2 M r,
    # keeping all square-root generators strictly in numerators (zero radicals in denominators).
    # ------------------------------------------------------------------
    Sig_x = r**2 + a**2 * xx**2
    s2_x = 1 - xx**2
    U, V, W, Z = sp.symbols("U V W Z", positive=True)
    ring_rels = [(U, Sig_x), (V, r2a2), (W, s2_x), (Z, 2 * M * r)]
    d_ring = {
        r: {U: r * U / Sig_x, V: r * V / r2a2, W: sp.Integer(0), Z: Z / (2 * r)},
        xx: {U: a**2 * xx * U / Sig_x, V: sp.Integer(0), W: -xx * W / s2_x, Z: sp.Integer(0)},
        ph: {U: sp.Integer(0), V: sp.Integer(0), W: sp.Integer(0), Z: sp.Integer(0)},
    }

    def reduce_ring(expr):
        if expr == 0:
            return sp.Integer(0)
        num, den = sp.fraction(sp.together(expr))
        p = sp.Poly(num, U, V, W, Z)
        res = sp.Integer(0)
        for (dU, dV, dW, dZ), coeff in p.terms():
            res += (
                coeff
                * (Sig_x ** (dU // 2)) * (U if dU % 2 else 1)
                * (r2a2 ** (dV // 2)) * (V if dV % 2 else 1)
                * (s2_x ** (dW // 2)) * (W if dW % 2 else 1)
                * ((2 * M * r) ** (dZ // 2)) * (Z if dZ % 2 else 1)
            )
        return sp.cancel(res / den)

    def diff_ring(expr, var):
        out = sp.diff(expr, var)
        for gen, dgen in d_ring[var].items():
            if dgen != 0:
                out += sp.diff(expr, gen) * dgen
        return reduce_ring(out)

    coords_x = (r, xx, ph)
    # Coframe E_x: e_1 = (U/V) dr - a(1-x^2)(Z/U) dphi, e_2 = -(U/W) dx, e_3 = V W dphi
    E_x = sp.Matrix([
        [U * V / r2a2, 0, -a * s2_x * U * Z / Sig_x],
        [0, -U * W / s2_x, 0],
        [0, 0, V * W],
    ])
    E_x_inv = sp.Matrix([
        [U * V / Sig_x, 0, a * W * Z / Sig_x],
        [0, -U * W / Sig_x, 0],
        [0, 0, V * W / (r2a2 * s2_x)],
    ])
    # Verify E_x * E_x_inv == I in the extension ring
    prod_E = sp.Matrix([[reduce_ring((E_x * E_x_inv)[i, j]) for j in range(3)] for i in range(3)])
    assert prod_E == sp.eye(3)

    E_vecs = [E_x_inv.col(i) for i in range(3)]

    def lie_bracket_x(va, vb):
        out = [sp.Integer(0)] * 3
        for mu in range(3):
            val = sp.Integer(0)
            for nu in range(3):
                if va[nu] != 0:
                    val += va[nu] * diff_ring(vb[mu], coords_x[nu])
                if vb[nu] != 0:
                    val -= vb[nu] * diff_ring(va[mu], coords_x[nu])
            out[mu] = reduce_ring(val)
        return sp.Matrix(out)

    # Structure coefficients C^c_{ab} = e^c([E_a, E_b])
    C = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for aa in range(3):
        for bb in range(aa + 1, 3):
            comp = E_x * lie_bracket_x(E_vecs[aa], E_vecs[bb])
            for cc in range(3):
                val = reduce_ring(comp[cc])
                C[cc][aa][bb] = val
                C[cc][bb][aa] = -val

    # Orthonormal connection coefficients Gamma_{cab} = <nabla_{E_c} E_b, E_a>
    Gam = [
        [
            [
                reduce_ring(sp.Rational(1, 2) * (C[aa][cc][bb] - C[cc][bb][aa] + C[bb][aa][cc]))
                for bb in range(3)
            ]
            for aa in range(3)
        ]
        for cc in range(3)
    ]

    def E_dir_x(cc, expr):
        if expr == 0:
            return sp.Integer(0)
        return reduce_ring(sum(E_vecs[cc][mu] * diff_ring(expr, coords_x[mu]) for mu in range(3) if E_vecs[cc][mu] != 0))

    def R_comp_x(aa, bb, cc, dd):
        val = E_dir_x(cc, Gam[dd][aa][bb]) - E_dir_x(dd, Gam[cc][aa][bb])
        for ee in range(3):
            val += (
                Gam[cc][aa][ee] * Gam[dd][ee][bb]
                - Gam[dd][aa][ee] * Gam[cc][ee][bb]
                - C[ee][cc][dd] * Gam[ee][aa][bb]
            )
        return reduce_ring(val)

    Ric_on = sp.zeros(3, 3)
    for bb in range(3):
        for dd in range(bb, 3):
            val = reduce_ring(sum(R_comp_x(aa, bb, aa, dd) for aa in range(3)))
            Ric_on[bb, dd] = val
            Ric_on[dd, bb] = val

    R_scal = reduce_ring(Ric_on.trace())
    M_on = sp.Matrix([[reduce_ring(sp.Rational(1, 2) * R_scal * (1 if i == j else 0) - Ric_on[i, j]) for j in range(3)] for i in range(3)])

    # Closed forms in the same exact ring (V = sqrt(r^2+a^2), W = sqrt(1-x^2), with corrected sign on M_12!)
    M11_cl = 3 * M * a**2 * r * (a**2 * xx**4 - 3 * a**2 * xx**2 - 3 * r**2 * xx**2 + r**2) / Sig_x**4
    M22_cl = -M * a**2 * r * (7 * a**2 * xx**4 - 9 * a**2 * xx**2 - 5 * r**2 * xx**2 + 3 * r**2) / Sig_x**4
    M12_cl_ring = M * a**2 * xx * W * V * (3 * a**4 * xx**2 + 5 * a**2 * r**2 * xx**2 - 9 * a**2 * r**2 - 7 * r**4) / (r2a2 * Sig_x**4)
    M12_cl = M * a**2 * xx * s_x * (3 * a**4 * xx**2 + 5 * a**2 * r**2 * xx**2 - 9 * a**2 * r**2 - 7 * r**4) / (sp.sqrt(r2a2) * Sig_x**4)
    M33_cl = M * a**2 * r * (1 + xx**2) / Sig_x**3
    M_cl_ring = sp.Matrix([
        [M11_cl, M12_cl_ring, 0],
        [M12_cl_ring, M22_cl, 0],
        [0, 0, M33_cl],
    ])
    M_cl = sp.Matrix([
        [M11_cl, M12_cl, 0],
        [M12_cl, M22_cl, 0],
        [0, 0, M33_cl],
    ])
    P2_x = (3 * xx**2 - 1) / 2
    R_cl = -4 * M * a**2 * r * P2_x / Sig_x**3
    P_kerr = 9 * a**4 * xx**2 * (1 - xx**2) + 3 * a**2 * r**2 * (3 + 4 * xx**2 - 3 * xx**4) + r**4 * (9 + 7 * xx**2 - 4 * xx**4)
    B_3015 = 3 * r**2 * r2a2 * (3 + xx**2) + (4 * r**4 + 9 * r**2 * a**2 + 9 * a**4) * xx**2 * (1 - xx**2)
    P_kerr_excess = 9 * a**4 * xx**2 * (1 - xx**2) + 3 * a**2 * r**2 * xx**2 * (4 - 3 * xx**2) + r**4 * xx**2 * (7 - 4 * xx**2)
    detM_cl = -M**3 * a**6 * r * (1 + xx**2) * P_kerr / (r2a2 * Sig_x**9)

    p2_M_ok = sp.Matrix([[reduce_ring(M_on[i, j] - M_cl_ring[i, j]) for j in range(3)] for i in range(3)]) == sp.zeros(3, 3)
    p2_R_ok = reduce_ring(R_scal - R_cl) == 0 and reduce_ring(M_on.trace() - R_cl / 2) == 0
    p2_det_ok = reduce_ring(reduce_ring(M_on.det()) - detM_cl) == 0
    p2_B_ok = sp.expand(P_kerr - B_3015) == 0
    p2_lb_ok = sp.expand(P_kerr - 9 * r**2 * r2a2 - P_kerr_excess) == 0
    M_ext_eq = sp.simplify(M_cl.subs({a: M, r: M, xx: 0}))
    p2_ext_ok = M_ext_eq == sp.diag(3 / M**2, -3 / M**2, 1 / M**2) and sp.simplify(M_ext_eq.det() + 9 / M**6) == 0
    check(
        "P2 [exact]: Thm 2.1 Cartan M in (e_1,e_2,e_3) (corrected M_12), det M < 0, P_Kerr==B_3015 >= 9 r^2(r^2+a^2), extremal diag(3,-3,1)/M^2",
        p2_M_ok and p2_R_ok and p2_det_ok and p2_B_ok and p2_lb_ok and p2_ext_ok,
        "all 6 M components, trace, det, P_Kerr==B, SOS bound, extremal value verified identically",
    )

    # ------------------------------------------------------------------
    # P3: Proposition 2.2 — O(a^2) M^{(2)}, Minkowski R^{3,1} & prolate HT Codazzi failure
    # ------------------------------------------------------------------
    M2_on = sp.Matrix([[sp.limit(M_cl[i, j] / a**2, a, 0) * a**2 for j in range(3)] for i in range(3)])
    M2_on_th = sp.simplify(M2_on.subs({xx: c_th, s_x: s_th}))
    M2_want = (M * a**2 / r**5) * sp.Matrix([
        [-3 * (3 * c_th**2 - 1), -7 * c_th * s_th, 0],
        [-7 * c_th * s_th, 5 * c_th**2 - 3, 0],
        [0, 0, 1 + c_th**2],
    ])
    p3_M2_ok = sp.simplify(M2_on_th - M2_want) == sp.zeros(3, 3)

    # Minkowski shape proxy K~_Mink = +sqrt(det(+G)) (+G)^{-1}, with +G = -M^{(2)}
    G2_on = -M2_want
    detG2 = sp.simplify(G2_on.det())
    detG2_want = M**3 * a**6 * (1 + c_th**2) * (9 + 7 * c_th**2 - 4 * c_th**4) / r**15
    p3_detG_ok = sp.simplify(detG2 - detG2_want) == 0

    K_mink_on = sp.simplify(sp.sqrt(detG2) * G2_on.inv())
    coords_s = (r, th, ph)
    sf = [sp.Integer(1), r, r * s_th]
    g0 = sp.diag(1, r**2, r**2 * s_th**2)
    g0_inv = g0.inv()
    Gam0 = [
        [
            [
                sp.simplify(
                    sp.Rational(1, 2)
                    * sum(
                        g0_inv[ll, mm]
                        * (
                            sp.diff(g0[mm, ii], coords_s[jj])
                            + sp.diff(g0[mm, jj], coords_s[ii])
                            - sp.diff(g0[ii, jj], coords_s[mm])
                        )
                        for mm in range(3)
                    )
                )
                for jj in range(3)
            ]
            for ii in range(3)
        ]
        for ll in range(3)
    ]

    K_mink_cov = sp.Matrix([[K_mink_on[i, j] * sf[i] * sf[j] for j in range(3)] for i in range(3)])

    def nabla0_T(T_cov, cc, aa, bb):
        val = sp.diff(T_cov[aa, bb], coords_s[cc])
        for ee in range(3):
            val -= Gam0[ee][cc][aa] * T_cov[ee, bb] + Gam0[ee][cc][bb] * T_cov[aa, ee]
        return val

    cod_rpp_eq = sp.simplify(((nabla0_T(K_mink_cov, 0, 2, 2) - nabla0_T(K_mink_cov, 2, 0, 2)) / (sf[0] * sf[2] * sf[2])).subs(th, sp.pi / 2))
    cod_rtt_eq = sp.simplify(((nabla0_T(K_mink_cov, 0, 1, 1) - nabla0_T(K_mink_cov, 1, 0, 1)) / (sf[0] * sf[1] * sf[1])).subs(th, sp.pi / 2))
    p3_cod_ok = (
        sp.simplify(cod_rpp_eq - 11 * sp.sqrt(M) * a / (2 * r ** sp.Rational(7, 2))) == 0
        and sp.simplify(cod_rtt_eq - 11 * sp.sqrt(M) * a / (6 * r ** sp.Rational(7, 2))) == 0
    )

    # Prolate Hartle-Thorne Q > 0: M_HT = (-Q / (M a^2)) M^{(2)} = (Q / (M a^2)) G2_on
    Q_pos = sp.Symbol("Q", positive=True)
    M_prolate_on = (Q_pos / (M * a**2)) * G2_on
    K_prolate_on = sp.simplify(sp.sqrt(M_prolate_on.det()) * M_prolate_on.inv())
    p3_prolate_ok = sp.simplify(K_prolate_on - K_mink_on.subs({a: 1, M: Q_pos})) == sp.zeros(3, 3)
    check(
        "P3 [exact]: Prop 2.2 O(a^2) M^{(2)}, Minkowski R^{3,1} Codazzi (11 sqrt(M) a / (2 r^{7/2}), /6) & prolate HT E^4 failure",
        p3_M2_ok and p3_detG_ok and p3_cod_ok and p3_prolate_ok,
        f"Cod_rphph={cod_rpp_eq}, Cod_rthth={cod_rtt_eq}",
    )

    # ------------------------------------------------------------------
    # Helpers for flat spherical differential operators in orthonormal frame
    # ------------------------------------------------------------------
    def cov_from_on(T_on):
        return sp.Matrix([[T_on[i, j] * sf[i] * sf[j] for j in range(3)] for i in range(3)])

    def on_from_cov(T_cov):
        return sp.Matrix([[sp.simplify(T_cov[i, j] / (sf[i] * sf[j])) for j in range(3)] for i in range(3)])

    def lie_delta_on(V_on):
        V_cov = [sf[i] * V_on[i] for i in range(3)]
        L_cov = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                niVj = sp.diff(V_cov[j], coords_s[i]) - sum(Gam0[k][i][j] * V_cov[k] for k in range(3))
                njVi = sp.diff(V_cov[i], coords_s[j]) - sum(Gam0[k][j][i] * V_cov[k] for k in range(3))
                L_cov[i, j] = sp.simplify(niVj + njVi)
        return on_from_cov(L_cov)

    def div_vec_on(V_on):
        return sp.simplify(
            (sp.diff(r**2 * s_th * V_on[0], r) + sp.diff(r * s_th * V_on[1], th) + sp.diff(r * V_on[2], ph))
            / (r**2 * s_th)
        )

    def K_ck_op(V_on):
        return sp.simplify(lie_delta_on(V_on) - sp.Rational(2, 3) * div_vec_on(V_on) * sp.eye(3))

    def fast_trig(expr):
        if expr == 0:
            return sp.Integer(0)
        e = expr.replace(sp.tan, lambda u: sp.sin(u) / sp.cos(u)).replace(sp.cot, lambda u: sp.cos(u) / sp.sin(u))
        e = sp.expand_log(sp.expand_trig(e), force=True)
        num, den = sp.fraction(sp.together(e))
        if num.has(c_th):
            p = sp.Poly(num, c_th)
            res = sp.Integer(0)
            for (deg,), coeff in p.terms():
                res += coeff * ((1 - s_th**2) ** (deg // 2)) * (c_th if deg % 2 else 1)
            num = res
        return sp.cancel(num / den)

    def div_sym2_on(T_on):
        T_cov = cov_from_on(T_on)
        out = []
        for j in range(3):
            val = sp.Integer(0)
            for i in range(3):
                val += g0_inv[i, i] * nabla0_T(T_cov, i, i, j)
            out.append(fast_trig(val / sf[j]))
        return sp.Matrix(out)

    def lap_scalar(f):
        return fast_trig(
            (sp.diff(r**2 * s_th * sp.diff(f, r), r) + sp.diff(s_th * sp.diff(f, th), th) + sp.diff(f, ph, 2) / s_th)
            / (r**2 * s_th)
        )

    def cov_deriv_t2(T_cov):
        return [[[fast_trig(nabla0_T(T_cov, k, i, j)) for j in range(3)] for i in range(3)] for k in range(3)]

    def lin_ricci_and_cotton_york_on(h_on):
        h_cov = cov_from_on(h_on)
        A1 = cov_deriv_t2(h_cov)

        def nab2(ll, kk, ii, jj):
            val = sp.diff(A1[kk][ii][jj], coords_s[ll])
            for mm in range(3):
                val -= (
                    Gam0[mm][ll][kk] * A1[mm][ii][jj]
                    + Gam0[mm][ll][ii] * A1[kk][mm][jj]
                    + Gam0[mm][ll][jj] * A1[kk][ii][mm]
                )
            return val

        trh = fast_trig(h_on.trace())
        d_trh = [sp.diff(trh, coords_s[i]) for i in range(3)]
        Ric1 = sp.zeros(3, 3)
        for i in range(3):
            for j in range(i, 3):
                t1 = sum(g0_inv[k, k] * nab2(k, i, k, j) for k in range(3))
                t2 = sum(g0_inv[k, k] * nab2(k, j, k, i) for k in range(3))
                t3 = sum(g0_inv[k, k] * nab2(k, k, i, j) for k in range(3))
                t4 = sp.diff(d_trh[j], coords_s[i]) - sum(Gam0[m][i][j] * d_trh[m] for m in range(3))
                val = fast_trig(sp.Rational(1, 2) * (t1 + t2 - t3 - t4))
                Ric1[i, j] = val
                Ric1[j, i] = val
        R1 = fast_trig(sum(g0_inv[i, i] * Ric1[i, i] for i in range(3)))
        S_cov = sp.Matrix([[fast_trig(Ric1[i, j] - sp.Rational(1, 4) * R1 * g0[i, j]) for j in range(3)] for i in range(3)])
        dS = cov_deriv_t2(S_cov)
        perms = [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]
        Y_on = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                val = sp.Integer(0)
                for (p0, p1, p2, sgn) in perms:
                    if p0 == i:
                        val += sgn * dS[p1][p2][j] / (sf[p1] * sf[p2] * sf[j])
                Y_on[i, j] = fast_trig(val)
        Ric_on_out = sp.Matrix([[fast_trig(Ric1[i, j] / (sf[i] * sf[j])) for j in range(3)] for i in range(3)])
        return Ric_on_out, R1, Y_on

    # ------------------------------------------------------------------
    # P4: Proposition 3.1 — O(a^1) twist removal & O(a^2) physical perturbation
    # ------------------------------------------------------------------
    J_g = sp.Matrix([
        [1, 0, 0],
        [0, 1, 0],
        [a * sp.sqrt(2 * M) * r ** (-sp.Rational(5, 2)), 0, 1],
    ])
    h_gauged_cov = J_g.T * h_coord * J_g
    h_ser = sp.Matrix([[sp.series(h_gauged_cov[i, j] / (sf[i] * sf[j]), a, 0, 3).removeO() for j in range(3)] for i in range(3)])
    h_a0 = sp.simplify(h_ser.subs(a, 0))
    h_a1 = sp.simplify(sp.diff(h_ser, a).subs(a, 0))
    h_a2 = sp.simplify(sp.Rational(1, 2) * sp.diff(h_ser, a, 2).subs(a, 0)) * a**2

    X_obl = sp.Matrix([a**2 / (2 * r) * s_th**2, a**2 / (2 * r) * s_th * c_th, 0])
    L_obl = lie_delta_on(X_obl)
    L_obl_want = (a**2 / r**2) * sp.diag(-s_th**2, c_th**2, 1)
    h2_phys = sp.simplify(h_a2 - L_obl)
    h2_phys_want = (2 * M * a**2 * s_th**2 / r**3) * sp.diag(-1, 0, 1)
    div_h2 = div_sym2_on(h2_phys)
    div_h2_want = sp.Matrix([0, -M * a**2 * sp.sin(2 * th) / r**4, 0])
    P2_th = (3 * c_th**2 - 1) / 2
    R2_want = -4 * M * a**2 * P2_th / r**5
    dR_h2 = sp.simplify(div_vec_on(div_h2) - lap_scalar(h2_phys.trace()))

    p4_ok = (
        h_a0 == sp.eye(3)
        and h_a1 == sp.zeros(3, 3)
        and sp.simplify(L_obl - L_obl_want) == sp.zeros(3, 3)
        and sp.simplify(h2_phys - h2_phys_want) == sp.zeros(3, 3)
        and sp.simplify(h2_phys.trace()) == 0
        and sp.simplify(div_h2 - div_h2_want) == sp.zeros(3, 1)
        and sp.simplify(dR_h2 - R2_want) == 0
    )
    check(
        "P4 [exact]: Prop 3.1 O(a^1) twist removal, M=0 oblate gauge, h_2^{phys}, div, and delta R = -4 M a^2 P_2 / r^5",
        p4_ok,
        "all O(a^0), O(a^1), O(a^2) identities verified identically",
    )

    # ------------------------------------------------------------------
    # P5: Theorem 3.2 — Harmonic overlap T_harm, York split, and Cotton-York tensor
    # ------------------------------------------------------------------
    dP2_dth = sp.diff(P2_th, th)  # = -3 sin(th) cos(th)
    X_harm = sp.Matrix([3 * P2_th / r**2, dP2_dth / r**2, 0])
    T_harm = (1 / r**3) * sp.diag(4 - 12 * c_th**2, 1 + 3 * c_th**2, 9 * c_th**2 - 5)
    def mat_zero(M_in):
        return all(fast_trig(M_in[i, j]) == 0 for i in range(M_in.rows) for j in range(M_in.cols))

    p5_Tharm_eq = mat_zero(K_ck_op(X_harm) - T_harm)
    p5_Tharm_TT = fast_trig(T_harm.trace()) == 0 and mat_zero(div_sym2_on(T_harm))
    Ric_Th, R_Th, Y_Th = lin_ricci_and_cotton_york_on(T_harm)
    zeta_harm = 2 * P2_th / r**3
    Hess_zh_cov = sp.Matrix([
        [
            fast_trig(
                sp.diff(zeta_harm, coords_s[i], coords_s[j])
                - sum(Gam0[k][i][j] * sp.diff(zeta_harm, coords_s[k]) for k in range(3))
            )
            for j in range(3)
        ]
        for i in range(3)
    ])
    Hess_zh_on = sp.Matrix([[fast_trig(Hess_zh_cov[i, j] / (sf[i] * sf[j])) for j in range(3)] for i in range(3)])
    p5_Tharm_curv = (
        fast_trig(R_Th) == 0
        and mat_zero(Y_Th)
        and mat_zero(Ric_Th + Hess_zh_on)
        and not mat_zero(Ric_Th)
    )

    L_log = sp.log(r / r0)
    zeta2 = -M * a**2 / (5 * r**3) * L_log * P2_th
    X2 = (M * a**2 / r**2) * sp.Matrix([
        (sp.Rational(1, 12) - sp.Rational(3, 10) * L_log) * P2_th,
        (-sp.Rational(1, 20) - sp.Rational(1, 10) * L_log) * dP2_dth,
        0,
    ])
    h2_TT = (M * a**2 / r**3) * sp.Matrix([
        [sp.Rational(17, 5) * c_th**2 - sp.Rational(37, 15), sp.Rational(2, 5) * c_th * s_th, 0],
        [sp.Rational(2, 5) * c_th * s_th, -sp.Rational(17, 20) * c_th**2 + sp.Rational(23, 60), 0],
        [0, 0, -sp.Rational(51, 20) * c_th**2 + sp.Rational(25, 12)],
    ]) + (M * a**2 / 10) * L_log * T_harm

    p5_zeta = fast_trig(-4 * lap_scalar(zeta2) - R2_want) == 0
    p5_divX2 = fast_trig(div_vec_on(X2) + 3 * zeta2) == 0
    p5_recon = mat_zero(2 * zeta2 * sp.eye(3) + lie_delta_on(X2) + h2_TT - h2_phys)
    p5_TT = fast_trig(h2_TT.trace()) == 0 and mat_zero(div_sym2_on(h2_TT))

    Ric_phys, R_phys, Y_phys = lin_ricci_and_cotton_york_on(h2_phys)
    Ric_TT, R_TT, Y_TT = lin_ricci_and_cotton_york_on(h2_TT)
    Y_want = -(3 * M * a**2 / r**6) * sp.Matrix([
        [0, 0, sp.sin(2 * th)],
        [0, 0, sp.Rational(3, 2) * s_th**2],
        [sp.sin(2 * th), sp.Rational(3, 2) * s_th**2, 0],
    ])
    p5_CY = (
        fast_trig(R_phys - R2_want) == 0
        and fast_trig(R_TT) == 0
        and mat_zero(Y_phys - Y_want)
        and mat_zero(Y_TT - Y_want)
        and mat_zero(sp.diff(Y_TT, r0))
    )
    check(
        "P5 [exact]: Thm 3.2 T_harm=+K(X_harm) (R=0, Y=0, Ric=-Hess(2P_2/r^3)!=0), York split, axial Y^{(2)} independent of r_0",
        p5_Tharm_eq and p5_Tharm_TT and p5_Tharm_curv and p5_zeta and p5_divX2 and p5_recon and p5_TT and p5_CY,
        "York reconstruction, TT constraints, and axial Cotton-York tensor match identically",
    )

    # ------------------------------------------------------------------
    # P6: Proposition 4.1 & Theorem 4.2 — Kernel K and 3-primitive Cholesky Nash-Kuiper
    # ------------------------------------------------------------------
    K_b = sp.simplify(sig * sp.sqrt(H_b.det()) * H_b.inv())
    K_b_want = sig * sp.Matrix([[1 + b**2, 0, b], [0, 1, 0], [b, 0, 1]])
    p6_K_ok = (
        sp.simplify(K_b - K_b_want) == sp.zeros(3, 3)
        and sp.simplify((K_b - sig * lam_p * sp.eye(3)).det()) == 0
        and sp.simplify((K_b - sig * lam_m * sp.eye(3)).det()) == 0
        and sp.simplify((K_b - sig * sp.eye(3)).det()) == 0
    )

    e1_v = sp.Matrix([1, 0, 0])
    e2_v = sp.Matrix([0, 1, 0])
    e3_v = sp.Matrix([0, 0, 1])
    w1 = e2_v
    w2 = e1_v - (b / (1 - c**2)) * e3_v
    w3 = e3_v
    chol_coeff3 = ((1 - c**2) ** 2 - c**2 * b**2) / (1 - c**2)
    chol_rhs = (1 - c**2) * (w1 * w1.T) + (1 - c**2) * (w2 * w2.T) + chol_coeff3 * (w3 * w3.T)
    p6_chol_ok = sp.simplify(chol_rhs - (H_b - c**2 * sp.eye(3))) == sp.zeros(3, 3)

    # Threshold (1 - c^2)^2 - c^2 b^2 = (1 - c^2 - c b)(1 - c^2 + c b) > 0 <=> c < (sqrt(4+b^2) - b)/2 = lam_m^{1/2}
    c_root = (sp.sqrt(4 + b**2) - b) / 2
    p6_thresh_ok = (
        sp.simplify(c_root**2 - lam_m) == 0
        and sp.simplify(((1 - c**2) ** 2 - c**2 * b**2).subs(c, c_root)) == 0
        and sp.simplify(c_root.subs(b, 1) - phi_gold ** (-1)) == 0
    )
    c_max_a = c_root.subs(b, a / rp)
    c_max_ser = sp.series(c_max_a, a, 0, 4).removeO()
    c_max_ser_want = 1 - a / (4 * M) + a**2 / (32 * M**2) - a**3 / (16 * M**3)
    p6_ser_ok = sp.simplify(c_max_ser - c_max_ser_want) == 0
    check(
        "P6 [exact]: Prop 4.1 kernel K in [phi^{-2} sigma, phi^2 sigma] & Thm 4.2 3-primitive Cholesky (4.4), c_max(a) series",
        p6_K_ok and p6_chol_ok and p6_thresh_ok and p6_ser_ok,
        "K eigenvalues, Cholesky identity, c_max >= phi^{-1}, and O(a^3) series verified identically",
    )

    # ------------------------------------------------------------------
    # P7: Row 80 (Smarr fast-spin comparison)
    # ------------------------------------------------------------------
    Sig_rp = rp**2 + a**2 * c_th**2
    # Restrict Doran metric (1.1) to r = r_+, dr = 0, using alpha(r_+)^2 = 2 M r_+ (r_+^2 + a^2) = (r_+^2 + a^2)^2
    h_hor_phph = sp.simplify(
        (rp**2 + a**2) * s_th**2
        + (Sig_rp / (rp**2 + a**2)) * (a**2 * s_th**4 * (rp**2 + a**2) ** 2 / Sig_rp**2)
    )
    smarr_phph = (rp**2 + a**2) ** 2 * s_th**2 / Sig_rp
    p7_smarr_metric = sp.simplify(h_hor_phph - smarr_phph) == 0

    # 2D Gauss curvature K_G = -(1/(2 sqrt(EG))) d_th(G' / sqrt(EG)), sqrt(EG) = (rp^2 + a^2) sin(th)
    sqrt_EG = (rp**2 + a**2) * s_th
    KG_hor = sp.simplify(-sp.diff(sp.diff(smarr_phph, th) / sqrt_EG, th) / (2 * sqrt_EG))
    KG_smarr = (rp**2 + a**2) * (rp**2 - 3 * a**2 * c_th**2) / Sig_rp**3
    KG_pole = sp.simplify(KG_smarr.subs(th, 0))
    a_smarr = sp.sqrt(3) * M / 2
    p7_smarr_curv = (
        sp.simplify(KG_hor - KG_smarr) == 0
        and sp.simplify(KG_pole.subs(a, a_smarr)) == 0
        and sp.simplify(KG_pole.subs(a, sp.Rational(4, 5) * M)) > 0
        and sp.simplify(KG_pole.subs(a, sp.Rational(12, 13) * M)) < 0
        and sp.simplify(KG_pole.subs(a, M)) < 0
    )
    # 3D Doran slice at Smarr spin a = (sqrt(3)/2) M and beyond to extremality a = M:
    b_smarr = sp.simplify((a / rp).subs(a, a_smarr))
    c_smarr = sp.simplify(c_max_a.subs(a, a_smarr))
    lam_min_smarr = sp.simplify(lam_m.subs(b, b_smarr))
    p7_doran_smooth = (
        sp.simplify(b_smarr - 1 / sp.sqrt(3)) == 0
        and sp.simplify(c_smarr - (sp.sqrt(39) - sp.sqrt(3)) / 6) == 0
        and lam_min_smarr > 0
        and sp.simplify(lam_m.subs(b, 1) - phi_gold ** (-2)) == 0
    )
    check(
        "P7 [exact]: Row 80 Smarr 2D horizon K_Gauss(pole) flips at a=(sqrt(3)/2)M while 3D Doran beta_max, K, c_max stay smooth/positive to a=M",
        p7_smarr_metric and p7_smarr_curv and p7_doran_smooth,
        f"at Smarr spin: beta_max={b_smarr}, c_max={c_smarr}",
    )

    # ------------------------------------------------------------------
    # C1 [control]: Caught raw-draft sign and notation bugs MUST fail
    # ------------------------------------------------------------------
    M12_raw_bad = -M12_cl
    c1_m12_fails = reduce_ring(M_on[0, 1] - (-M12_cl_ring)) != 0 and sp.simplify(
        sp.limit(M12_raw_bad / a**2, a, 0).subs({xx: c_th, s_x: s_th}) * a**2 - M2_want[0, 1]
    ) != 0
    c1_Tharm_sign_fails = sp.simplify(-K_ck_op(X_harm) - T_harm) != sp.zeros(3, 3)
    # Using dP_2/dx = 3 cos(theta) instead of dP_2/dtheta in X_2 breaks div X_2 = -3 zeta_2
    X2_bad_prime = (M * a**2 / r**2) * sp.Matrix([
        (sp.Rational(1, 12) - sp.Rational(3, 10) * L_log) * P2_th,
        (-sp.Rational(1, 20) - sp.Rational(1, 10) * L_log) * (3 * c_th),
        0,
    ])
    c1_prime_fails = sp.simplify(div_vec_on(X2_bad_prime) + 3 * zeta2) != 0
    check(
        "C1 [control]: Caught raw-draft errors fail (negated M_12, negated -K(X_harm), and P_2' read as dP_2/dx)",
        c1_m12_fails and c1_Tharm_sign_fails and c1_prime_fails,
        "all 3 caught errors rejected as nonzero residuals",
    )

    # ------------------------------------------------------------------
    # C2 [control]: Schwarzschild a = 0 collapse & wrong O(a^1) twist sign
    # ------------------------------------------------------------------
    c2_schw = (
        sp.simplify(beta_th.subs(a, 0)) == 0
        and sp.simplify(M_cl.subs(a, 0)) == sp.zeros(3, 3)
        and sp.simplify(h2_phys.subs(a, 0)) == sp.zeros(3, 3)
        and sp.simplify(Y_phys.subs(a, 0)) == sp.zeros(3, 3)
    )
    J_g_bad = sp.Matrix([
        [1, 0, 0],
        [0, 1, 0],
        [-a * sp.sqrt(2 * M) * r ** (-sp.Rational(5, 2)), 0, 1],
    ])
    h_bad_02 = (J_g_bad.T * h_coord * J_g_bad)[0, 2] / (sf[0] * sf[2])
    h_bad_a1 = sp.simplify(sp.diff(sp.series(h_bad_02, a, 0, 2).removeO(), a).subs(a, 0))
    c2_twist_fails = h_bad_a1 != 0
    check(
        "C2 [control]: Schwarzschild a=0 vanishes identically; flipped O(a^1) twist leaves nonzero O(a^1) h_{r phi}",
        c2_schw and c2_twist_fails,
        f"flipped-twist O(a^1) h_{{r phi}} = {h_bad_a1}",
    )

    # ------------------------------------------------------------------
    # C3 [control]: York ODE perturbations off a_1 = 3 b_1 + 7/30
    # ------------------------------------------------------------------
    X2_pert_r = X2 + (M * a**2 / r**2) * sp.Matrix([sp.Rational(1, 10) * P2_th, 0, 0])
    h2_TT_pert_r = sp.Matrix([[fast_trig((h2_phys - 2 * zeta2 * sp.eye(3) - lie_delta_on(X2_pert_r))[i, j]) for j in range(3)] for i in range(3)])
    div_X2_pert_r = fast_trig(div_vec_on(X2_pert_r) + 3 * zeta2)
    div_TT_pert_r = div_sym2_on(h2_TT_pert_r)

    X2_pert_th = X2 + (M * a**2 / r**2) * sp.Matrix([0, sp.Rational(1, 10) * dP2_dth, 0])
    h2_TT_pert_th = sp.Matrix([[fast_trig((h2_phys - 2 * zeta2 * sp.eye(3) - lie_delta_on(X2_pert_th))[i, j]) for j in range(3)] for i in range(3)])
    div_X2_pert_th = fast_trig(div_vec_on(X2_pert_th) + 3 * zeta2)
    div_TT_pert_th = div_sym2_on(h2_TT_pert_th)
    check(
        "C3 [control]: Radial X_2 shift breaks div(h_2^{TT})=0 (with div=0); meridional shift breaks both div(X_2)=-3 zeta_2 and div(h_2^{TT})=0",
        div_X2_pert_r == 0 and div_TT_pert_r != sp.zeros(3, 1) and div_X2_pert_th != 0 and div_TT_pert_th != sp.zeros(3, 1),
        f"div_r={div_X2_pert_r}, div_th={div_X2_pert_th}",
    )

    # ------------------------------------------------------------------
    # C4 [control]: Shortness violation c > phi^{-1} on horizon & interior r < r_+
    # ------------------------------------------------------------------
    coeff3_over = sp.simplify(chol_coeff3.subs({b: 1, c: sp.Rational(13, 20)}))
    # Inside extremal horizon: r = M/2, a = M, theta = pi/2 => beta = 4/sqrt(5)
    beta_int = sp.simplify(beta_th.subs({a: M, r: M / 2, th: sp.pi / 2}))
    coeff3_int = sp.simplify(chol_coeff3.subs({b: beta_int, c: sp.Rational(3, 5)}))
    coeff3_ext_ok = sp.simplify(chol_coeff3.subs({b: 1, c: sp.Rational(3, 5)}))
    check(
        "C4 [control]: c=13/20 > phi^{-1} fails shortness at extremal horizon; c=3/5 < phi^{-1} passes exterior yet fails inside (r=M/2)",
        coeff3_over < 0 and coeff3_ext_ok > 0 and coeff3_int < 0 and sp.simplify(beta_int - 4 / sp.sqrt(5)) == 0,
        f"coeff3(c=13/20,b=1)={coeff3_over}, coeff3(c=3/5,b=1)={coeff3_ext_ok}, coeff3(c=3/5,r=M/2)={coeff3_int}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}", flush=True)
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    run_all()
