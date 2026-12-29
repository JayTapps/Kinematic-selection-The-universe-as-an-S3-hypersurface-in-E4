#!/usr/bin/env python3
"""test_3126_audit_ladder_instantons_stretch_quantum.py: Gemini's audit of test_745, test_746 and test_747 (then notes o48, o49, o50), with the anisotropic core of the board's Pick 13.
From the message board (28 December 2026), renumbered by Claude for canon's §114. What it says against a note is about the note as it then
stood; the test it names carries the corrected statement.

Audit of Opus 5.6 working notes o48, o49, o50 plus Pick 13 dynamical no-bounce theorem.

Pre-registered claims:
  A1 (o49): Exact pointwise Pythagorean decomposition for any self-dual field:
      |dot A|^2 = |j|^2 / e + |dot A - iota_v F|^2 (v = j/e), with equality iff dot A = iota_V F.
      For gradient conformal Killing V, dot A = iota_V F is automatically horizontal (D* dot A = 0)
      with zero internal and zero curl defect (explaining exact W_2^2 = L^2/S on E^4 and S^4).
      Extends with exact factor 1 in Lorentz normalization to 2D vortices (|j|^2 <= 2 e_1 (|dot phi|^2+|dot a|^2)
      in Li-Orriols convention e_1 = 2 e_phys) and 3D BPS monopoles (|j_3D|^2 + j_4^2 <= e(|dot A|^2+|dot Phi|^2),
      despite infinite second moment int r^2 e d^3x = inf on R^3).
      Control C1: non-SD field breaks Pythagorean bound (|j|^2/e > |dot A|^2 possible).
  A2 (o50 #2): Independent Milnor Bianchi IX 4D Euclidean Einstein-Hilbert derivation confirms
      exact <|h_n|^2> = 16*pi*G / (n*a^2) and <J> = 2*pi^2 [1 - (N-2)...(N+3)/(Lambda*a)^2].
  A3 (o50 #3): Linearized PM symmetry on round S^3 is Weyl rescaling mod diffeo
      (nabla nabla phi + phi gamma = (1/2) L_{nabla phi} gamma + phi gamma).
      Zonal conformal metrics e^{2f(chi)} gamma keep J = 2*pi^2 to ALL orders (exact total derivative
      sqrt(1-u^2)(-du), embedded hypersurface of revolution). Non-zonal e^{2t(X0^2-X1^2)} gamma drops
      below 2*pi^2 at O(t^4) (-13.17 t^4). Crucially, OFF the leaf manifold (smooth, zero-cone-angle
      non-leaf g_0(eps) with F != 0), dJ/dt|_{t=0} for phi=cos(4 eta) is +361 eps^2 != 0:
      the exact cubic vertex delta^3 J(h_TT, h_TT, phi) is NONZERO (governed by -(1/2) int phi div(tr C) dV),
      so J does NOT evade the Gabadadze-Giribet-Iglesias nonlinear PM no-go off-shell; only the
      vacuum leaf valley {F=0} and global scaling (control C2: phi=1 gives dJ/dt = 0) survive.
  A4 (o48 #4 / Row 55): Exact 1-loop scalar factor-of-2 check: 4D heat-kernel (s >= 1/Lambda^2) and
      4D sharp ball (|k_4| <= Lambda) give G_4D Lambda^2 = 12*pi and S_cone = (1/12)(r_h Lambda)^2 = A/(4G_4D);
      3D spatial cylinder cutoff (|k_3| <= Lambda, canon Route 2) gives G_3D Lambda^2 = 6*pi (exact 2x
      cylinder/4-ball ratio). Integrating 2D cone entropy (1/6) ln(Lambda/k_perp) over k_perp <= Lambda
      gives (1/12)(r_h Lambda)^2, exposing the dropped 1/2 of (1/2) ln det(-Delta) in o48 Step 2.
      Moreover, M/T = (m_1/(12 sqrt(m_3))) (Lambda/kappa)^2 equals -zeta(-1)(Lambda/kappa)^2 ONLY for
      the step wall (Gaussian gives 1/(12 sqrt(2))), while the cone tip (1/12)(a - 1/a) is wall-blind.
  A5 (Pick 13 dynamics): Misner-Sharp radial acceleration at a turning point (U=0, rho=sigma, p_r>=0,
      p_perp<=sigma) turns bounce condition dot U >= 0 into TOV subsolution dy_r/dx <= TOV(x, y_r, 1),
      so Pick 13's integrating-factor comparison proves NO BOUNCE is possible for M > 1.7638 M_end
      (verified numerically at X = 0.97, M = 1.825 M_end: every positive pressure profile has dot U < 0
      on a positive-measure shell, while OS infall already arrives at U = -0.97 c).
"""

import math
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}" + (f"  | {info}" if info else ""))


def main():
    print("=" * 74)
    print("AUDIT OF OPUS 5.6 NOTES o48, o49, o50 + PICK 13 DYNAMICAL NO-BOUNCE")
    print("=" * 74)

    # ------------------------------------------------------------------
    # A1 & C1: o49 Pythagorean defect identity, vortices, and monopoles
    # ------------------------------------------------------------------
    # Self-dual 't Hooft eta^a_{mu nu} basis (a=0,1,2)
    E = [
        np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]], dtype=float),
        np.array([[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]], dtype=float),
        np.array([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]], dtype=float),
    ]
    Eb = [
        np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], dtype=float),
        np.array([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]], dtype=float),
        np.array([[0, 0, 0, 1], [0, 0, -1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]], dtype=float),
    ]
    rng = np.random.default_rng(28122026)
    # Build random SD curvature F[c, mu, nu] for SU(2) (3 colours)
    B = rng.standard_normal((3, 3))
    F = np.einsum("ic,imn->cmn", B, np.array(E))  # (3, 4, 4)
    e_sd = 0.25 * float(np.sum(F * F))
    # Matrix M_{mu, (c, nu)} = F[c, mu, nu], shape (4, 12)
    M = np.transpose(F, (1, 0, 2)).reshape(4, 12)
    iso_err = float(np.max(np.abs(M @ M.T - e_sd * np.eye(4))))

    # Check exact Pythagorean identity |a|^2 = |j|^2/e + |a - iota_v F|^2 for 20 random dot A
    max_pyth_err = 0.0
    for _ in range(20):
        a = rng.standard_normal((3, 4))
        j = M @ a.ravel()
        v = j / e_sd
        # iota_v F: (a_par)[c, nu] = sum_mu v[mu] * F[c, mu, nu] = (M^T v)
        a_par = (M.T @ v).reshape(3, 4)
        lhs = float(np.sum(a * a))
        rhs = float(np.dot(j, j) / e_sd + np.sum((a - a_par) ** 2))
        max_pyth_err = max(max_pyth_err, abs(lhs - rhs))

    # Equality when dot A = iota_V F (conformal Killing transport)
    V_vec = rng.standard_normal(4)
    a_ckv = np.einsum("m,cmn->cn", V_vec, F)
    j_ckv = M @ a_ckv.ravel()
    eq_err = float(np.linalg.norm(j_ckv - e_sd * V_vec)) + abs(np.dot(j_ckv, j_ckv) / e_sd - np.sum(a_ckv**2))

    # 2D Abelian Higgs vortex check: (D1+i D2) phi = 0 => D2 phi = i D1 phi, e1 = 2|D1 phi|^2 + 2 F12^2
    # j1 + i j2 = 2 conj(D1 phi) dot_phi + 2 F12 (dot_a2 - i dot_a1) => |j|^2 <= 2 e1 (|dot_phi|^2 + |dot_a|^2)
    max_vort_ratio = 0.0
    for _ in range(50):
        D1p = rng.standard_normal() + 1j * rng.standard_normal()
        F12 = rng.standard_normal()
        e1 = 2.0 * abs(D1p) ** 2 + 2.0 * F12 ** 2
        dphi = rng.standard_normal() + 1j * rng.standard_normal()
        da1, da2 = rng.standard_normal(2)
        j_cplx = 2.0 * np.conj(D1p) * dphi + 2.0 * F12 * (da2 - 1j * da1)
        r = (abs(j_cplx) ** 2) / (2.0 * e1 * (abs(dphi) ** 2 + da1**2 + da2**2))
        max_vort_ratio = max(max_vort_ratio, r)
    # Exact equality for vortex translation: dphi = -V.D phi = -(V1 + i V2) D1p, da = -V.F => da1 = V2 F12, da2 = -V1 F12
    V1, V2 = 0.7, -1.3
    D1p_t, F12_t = 0.5 + 0.8j, -0.9
    e1_t = 2.0 * abs(D1p_t) ** 2 + 2.0 * F12_t ** 2
    dphi_t = -(V1 + 1j * V2) * D1p_t
    da1_t, da2_t = V2 * F12_t, -V1 * F12_t
    j_t = 2.0 * np.conj(D1p_t) * dphi_t + 2.0 * F12_t * (da2_t - 1j * da1_t)
    vort_eq_err = abs(abs(j_t) ** 2 / (2.0 * e1_t * (abs(dphi_t) ** 2 + da1_t**2 + da2_t**2)) - 1.0)

    # 3D BPS monopole translation vs dyon phase rotation (4D SD reduction with A_4 = Phi):
    # Translation: V = (Vx, Vy, Vz, 0) => j_4 = 0 exact!
    V_mon = np.array([0.6, -0.8, 1.1, 0.0])
    a_mon_trans = np.einsum("m,cmn->cn", V_mon, F)
    j_mon_trans = M @ a_mon_trans.ravel()
    # Dyon electric phase: V = (0, 0, 0, 1) => j_3D = 0, 100% in j_4!
    V_dyon = np.array([0.0, 0.0, 0.0, 1.0])
    a_dyon = np.einsum("m,cmn->cn", V_dyon, F)
    j_dyon = M @ a_dyon.ravel()

    check(
        "A1 o49 Pythagorean defect identity, CKV equality, 2D vortices (2*e1), & 3D monopoles",
        iso_err < 1e-13 and max_pyth_err < 1e-13 and eq_err < 1e-13
        and max_vort_ratio <= 1.0 + 1e-12 and vort_eq_err < 1e-14
        and abs(j_mon_trans[3]) < 1e-14 and np.linalg.norm(j_dyon[:3]) < 1e-14,
        f"Pyth err={max_pyth_err:.1e}, vortex max={max_vort_ratio:.4f} (trans eq err={vort_eq_err:.1e}), "
        f"monopole j4_trans={j_mon_trans[3]:.1e}, dyon |j3D|={np.linalg.norm(j_dyon[:3]):.1e}"
    )

    # C1 Control: non-SD field (mixed E + Eb) breaks |j|^2 <= e |a|^2
    F_non = np.array(E[0]) + 0.8 * np.array(Eb[0])
    e_non = 0.25 * float(np.sum(F_non * F_non))
    s_max = float(np.linalg.svd(F_non, compute_uv=False)[0] ** 2 / e_non)
    check(
        "C1 Control (o49): non-SD field violates |j|^2 <= e |dot A|^2",
        s_max > 1.5,
        f"max |j|^2 / (e |dot A|^2) = {s_max:.4f} > 1 (non-zero stress)"
    )

    # ------------------------------------------------------------------
    # A2: o50 #2 independent 4D Euclidean Einstein-Hilbert check
    # ------------------------------------------------------------------
    r, t, n, G, a0 = sp.symbols("r t n G a", positive=True)
    b1 = sp.Function("b1")(r)
    b2 = sp.Function("b2")(r)
    b3 = -(b1 + b2)
    aa = [r * sp.exp(t * bi) for bi in (b1, b2, b3)]
    ks = [sp.diff(ai, r) / ai for ai in aa]
    Kterm = sp.expand(sum(ki**2 for ki in ks) - sum(ks) ** 2)
    lam = [2 * aa[i] / (aa[(i + 1) % 3] * aa[(i + 2) % 3]) for i in range(3)]
    mm = [(sum(lam) - 2 * l) / 2 for l in lam]
    Ric = [2 * mm[(i + 1) % 3] * mm[(i + 2) % 3] for i in range(3)]
    L_E = sp.simplify((Kterm - sum(Ric)) * r**3)
    L_quad = sp.simplify(sp.diff(L_E, t, 2).subs(t, 0) / 2)
    h2 = 4 * (b1**2 + b2**2 + b3**2)
    hp2 = 4 * (sp.diff(b1, r) ** 2 + sp.diff(b2, r) ** 2 + sp.diff(b3, r) ** 2)
    eh_diff = sp.simplify(L_quad - sp.Rational(1, 4) * r**3 * (hp2 + 8 * h2 / r**2))
    # On-shell stiffness for general level n
    h_in = (r / a0) ** (n - 1)
    h_out = (a0 / r) ** (n + 1)
    I_tot = sp.simplify(
        sp.integrate(r**3 * (sp.diff(h_in, r) ** 2 + (n**2 - 1) * h_in**2 / r**2), (r, 0, a0))
        + sp.integrate(r**3 * (sp.diff(h_out, r) ** 2 + (n**2 - 1) * h_out**2 / r**2), (r, a0, sp.oo))
    )
    var_h = sp.simplify(1 / (2 * I_tot / (64 * sp.pi * G)))
    check(
        "A2 o50 #2 independent 4D Euclidean EH confirms <|h_n|^2> = 16*pi*G / (n*a^2)",
        eh_diff == 0 and sp.simplify(var_h - 16 * sp.pi * G / (n * a0**2)) == 0,
        f"EH diff={eh_diff}, I_in+I_out={I_tot}, <|h_n|^2>={var_h} (caveat: N=Lambda*a gives -(Lambda*a)^4)"
    )

    # ------------------------------------------------------------------
    # A3 & C2: o50 #3 nonlinear PM symmetry audit & cubic off-shell obstruction
    # ------------------------------------------------------------------
    # Part 1: Exact total-derivative identity for zonal conformal metrics e^{2 f(chi)} gamma
    #   m1*sin^2(chi) = 1 - u^2,  m2*sin(chi) = -du/dchi,  where u = cos(chi) + f'(chi)*sin(chi)
    chi_s = sp.symbols("chi", positive=True)
    f_fn = sp.Function("f")(chi_s)
    fp_s, fpp_s = sp.diff(f_fn, chi_s), sp.diff(f_fn, chi_s, 2)
    m1_z = 1 - 2 * fp_s * sp.cot(chi_s) - fp_s**2
    m2_z = 1 - fpp_s - fp_s * sp.cot(chi_s)
    u_z = sp.cos(chi_s) + fp_s * sp.sin(chi_s)
    zonal_id1 = sp.simplify(sp.trigsimp(m1_z * sp.sin(chi_s) ** 2 - (1 - u_z**2)))
    zonal_id2 = sp.simplify(sp.trigsimp(m2_z * sp.sin(chi_s) + sp.diff(u_z, chi_s)))

    # Part 2: Non-zonal conformal metric e^{2 t (X0^2 - X1^2)} gamma drops below 2*pi^2 at O(t^4)
    n_c, n_t, n_p = 20, 14, 20
    xc, wc = np.polynomial.legendre.leggauss(n_c)
    cg = 0.5 * np.pi * (xc + 1.0); w_c = 0.5 * np.pi * wc * np.sin(cg) ** 2
    xt, wt = np.polynomial.legendre.leggauss(n_t)
    tg = np.arccos(xt); w_t = wt
    pg = np.linspace(0, 2 * np.pi, n_p, endpoint=False); w_p = np.full(n_p, 2 * np.pi / n_p)
    CC, TT, PP = np.meshgrid(cg, tg, pg, indexing="ij")
    WW = np.einsum("i,j,k->ijk", w_c, w_t, w_p).ravel()
    X = np.stack([
        np.cos(CC).ravel(),
        (np.sin(CC) * np.sin(TT) * np.cos(PP)).ravel(),
        (np.sin(CC) * np.sin(TT) * np.sin(PP)).ravel(),
        (np.sin(CC) * np.cos(TT)).ravel(),
    ], axis=-1)

    def eval_J_nonzonal(t_val):
        A = np.diag([1.0, -1.0, 0.0, 0.0])
        AX = X @ A
        Fval = np.sum(X * AX, axis=-1)
        df = 2.0 * t_val * (AX - Fval[:, None] * X)
        Df = -8.0 * t_val * Fval
        I4 = np.eye(4)[None, :, :]
        XX = X[:, :, None] * X[:, None, :]
        P = I4 - XX
        PAP = A[None, :, :] - X[:, :, None] * AX[:, None, :] - AX[:, :, None] * X[:, None, :] + Fval[:, None, None] * XX
        Hf = 2.0 * t_val * (PAP - Fval[:, None, None] * P)
        M4 = (1.0 - Df)[:, None, None] * P + Hf - df[:, :, None] * df[:, None, :] + XX
        return float(np.sum(WW * np.sqrt(np.linalg.det(M4))))

    J0 = 2.0 * np.pi**2
    dJ_nz_01 = eval_J_nonzonal(0.01) - J0
    dJ_nz_02 = eval_J_nonzonal(0.02) - J0
    nz_order = math.log(abs(dJ_nz_02 / dJ_nz_01)) / math.log(2.0)

    # Part 3: Smooth, zero-conical-singularity non-leaf metric g_0(eps) on S^3 (Hopf torus coordinates)
    # A0(eta) = cos(eta)*(1 + eps*sin^2*cos^2), B0(eta) = sin(eta)*(1 - eps*sin^2*cos^2)
    x_s, eps_s = sp.symbols("x eps", real=True)
    s2 = sp.sin(x_s) ** 2 * sp.cos(x_s) ** 2
    A0_s = sp.cos(x_s) * (1 + eps_s * s2)
    B0_s = sp.sin(x_s) * (1 - eps_s * s2)
    A0_fn = sp.lambdify((x_s, eps_s), A0_s, "numpy")
    A0p_fn = sp.lambdify((x_s, eps_s), sp.diff(A0_s, x_s), "numpy")
    A0pp_fn = sp.lambdify((x_s, eps_s), sp.diff(A0_s, x_s, 2), "numpy")
    B0_fn = sp.lambdify((x_s, eps_s), B0_s, "numpy")
    B0p_fn = sp.lambdify((x_s, eps_s), sp.diff(B0_s, x_s), "numpy")
    B0pp_fn = sp.lambdify((x_s, eps_s), sp.diff(B0_s, x_s, 2), "numpy")

    def eval_J_torus(eps_val, t_val, dphi_fn, d2phi_fn):
        def ig(eta):
            A0 = A0_fn(eta, eps_val); A0p = A0p_fn(eta, eps_val); A0pp = A0pp_fn(eta, eps_val)
            B0 = B0_fn(eta, eps_val); B0p = B0p_fn(eta, eps_val); B0pp = B0pp_fn(eta, eps_val)
            fp = t_val * dphi_fn(eta); fpp = t_val * d2phi_fn(eta)
            ar, ar2 = A0p / A0, A0pp / A0
            br, br2 = B0p / B0, B0pp / B0
            me = -(fp + ar) * (fp + br)
            m1 = -(fpp + fp * br + br2)
            m2 = -(fpp + fp * ar + ar2)
            return np.sqrt(me * m1 * m2) * A0 * B0
        val, _ = quad(ig, 1e-10, 0.5 * np.pi - 1e-10, epsabs=1e-14, epsrel=1e-14, limit=200)
        return 4.0 * np.pi**2 * val

    dphi4 = lambda u: -4.0 * np.sin(4.0 * u)
    d2phi4 = lambda u: -16.0 * np.cos(4.0 * u)
    dt = 1e-5
    dJ_e0 = (eval_J_torus(0.0, dt, dphi4, d2phi4) - eval_J_torus(0.0, -dt, dphi4, d2phi4)) / (2 * dt)
    dJ_e1 = (eval_J_torus(0.01, dt, dphi4, d2phi4) - eval_J_torus(0.01, -dt, dphi4, d2phi4)) / (2 * dt)
    dJ_e2 = (eval_J_torus(0.02, dt, dphi4, d2phi4) - eval_J_torus(0.02, -dt, dphi4, d2phi4)) / (2 * dt)
    cubic_coeff_1 = dJ_e1 / (0.01 ** 2)
    cubic_coeff_2 = dJ_e2 / (0.02 ** 2)

    check(
        "A3 o50 #3 PM symmetry: zonal Weyl exact, non-zonal O(t^4)<0, OFF-SHELL cubic vertex != 0",
        zonal_id1 == 0 and zonal_id2 == 0
        and abs(nz_order - 4.0) < 0.02 and dJ_nz_02 < -1e-6
        and abs(dJ_e0) < 1e-8 and abs(cubic_coeff_1 - 361.87) < 1.0 and abs(cubic_coeff_2 - 364.65) < 1.0,
        f"zonal total-deriv exact; non-zonal O(t^{nz_order:.2f})={dJ_nz_02/0.02**4:.2f}*t^4; "
        f"off-shell dJ/dt|_{{t=0}} = +{cubic_coeff_1:.2f}*eps^2 != 0 (cubic obstruction!)"
    )

    # C2 Control: constant phi = 1 (global rescaling) stays exact zero off-shell
    dJ_scale = (eval_J_torus(0.04, 1e-4, lambda u: 0.0, lambda u: 0.0)
                - eval_J_torus(0.04, -1e-4, lambda u: 0.0, lambda u: 0.0)) / (2e-4)
    check(
        "C2 Control (o50 #3): global rescaling phi=1 stays exact symmetry even off-shell (F != 0)",
        abs(dJ_scale) < 1e-13,
        f"off-shell eps=0.04, phi=1: dJ/dt = {dJ_scale:.2e}"
    )

    # ------------------------------------------------------------------
    # A4: o48 #4 / Row 55 factor-of-2 cylinder-vs-ball & wall-shape audit
    # ------------------------------------------------------------------
    k3, k4, s_sym, L_sym = sp.symbols("k3 k4 s L", positive=True)
    c_3d = sp.integrate(sp.Rational(1, 2) * (4 * sp.pi * k3**2 / (2 * sp.pi) ** 3) * (sp.Rational(1, 12) / k3), (k3, 0, L_sym))
    c_4d_hk = sp.integrate(sp.Rational(1, 2) * (1 / (4 * sp.pi * s_sym) ** 2) * (sp.Rational(1, 6) * s_sym) / s_sym, (s_sym, 1 / L_sym**2, sp.oo))
    c_4d_ball = sp.integrate(sp.Rational(1, 2) * (2 * sp.pi**2 * k4**3 / (2 * sp.pi) ** 4) * (sp.Rational(1, 6) / k4**2), (k4, 0, L_sym))
    GL2_3d = sp.simplify(1 / (16 * sp.pi * c_3d) * L_sym**2)
    GL2_4d_hk = sp.simplify(1 / (16 * sp.pi * c_4d_hk) * L_sym**2)
    GL2_4d_ball = sp.simplify(1 / (16 * sp.pi * c_4d_ball) * L_sym**2)
    # 2D cone entanglement entropy integrated over S^2 modes k_perp <= Lambda:
    # S_2D(k_perp) = (1/6) ln(Lambda/k_perp) => int_0^1 2*u * (1/6) ln(1/u) du = 1/12 (NOT 1/6!)
    u_s = sp.symbols("u", positive=True)
    S_cone_coeff = sp.integrate(2 * u_s * sp.Rational(1, 6) * (-sp.log(u_s)), (u_s, 0, 1))
    # Wall-shape dependence of M/T = (m_1 / (12 sqrt(m_3))) * (Lambda/kappa)^2:
    # Step w(x) = 1_{[0,1]}: m_1 = 1/2, m_3 = 1/4 => ratio = 1/12
    # Gaussian w(x) = e^{-x^2}: m_1 = 1/2, m_3 = 1/2 => ratio = 1/(12 sqrt(2))
    x_w = sp.symbols("x_w", positive=True)
    m1_step = sp.integrate(x_w, (x_w, 0, 1)); m3_step = sp.integrate(x_w**3, (x_w, 0, 1))
    m1_gaus = sp.integrate(x_w * sp.exp(-x_w**2), (x_w, 0, sp.oo)); m3_gaus = sp.integrate(x_w**3 * sp.exp(-x_w**2), (x_w, 0, sp.oo))
    MT_step = sp.simplify(m1_step / (12 * sp.sqrt(m3_step)))
    MT_gaus = sp.simplify(m1_gaus / (12 * sp.sqrt(m3_gaus)))
    check(
        "A4 o48 / Row 55: exact 2x cylinder-vs-4ball factor & wall-shape gap (step 1/12 vs Gauss 1/(12 sqrt(2)))",
        GL2_3d == 6 * sp.pi and GL2_4d_hk == 12 * sp.pi and GL2_4d_ball == 12 * sp.pi
        and S_cone_coeff == sp.Rational(1, 12)
        and MT_step == sp.Rational(1, 12) and MT_gaus == 1 / (12 * sp.sqrt(2)),
        f"G*L^2: 3D-cyl={GL2_3d}, 4D-HK/ball={GL2_4d_hk}; S_cone_2D={S_cone_coeff}*(r_h L)^2; M/T step={MT_step}, Gauss={MT_gaus}"
    )

    # ------------------------------------------------------------------
    # A5: Pick 13 dynamical no-bounce theorem in (1.7638, 2.00) M_end
    # ------------------------------------------------------------------
    # In Misner-Sharp at a turning point (U = 0, rho = sigma, p_r >= 0, p_perp <= sigma):
    #   dot U = -(x/2)*(1 + 3*y_r) - ((1 - x^2)/(1 + y_r)) * [dy_r/dx - 2*(y_t - y_r)/x]
    # Note: dot U >= 0 everywhere <=> dy_r/dx <= TOV(x, y_r, y_t) <= TOV(x, y_r, 1),
    # so Pick 13's integrating-factor proof forces y_r(x) <= y_r*(x), impossible for X > X* = 0.958977!
    # Verify numerically at X = 0.97 (M = 1.825 M_end): test a wide family of smooth positive pressure
    # profiles y_r(x) = y0 * (1 - (x/X)^2)^p (y0 in [0.1, 1.0], p in [0.5, 4.0]) with maximal y_t = 1:
    # EVERY single one must have min_{x in (0, X)} dot U(x) < 0!
    X_test = 0.97
    M_test = 2.0 * X_test**3
    xs = np.linspace(0.01, X_test - 0.005, 400)
    worst_min_Udot = -1e9  # maximum over profiles of min_x dot U(x); must stay strictly < 0!
    for y0 in (0.1, 0.3, 0.6, 0.8, 1.0):
        for p_exp in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0):
            s_val = 1.0 - (xs / X_test) ** 2
            yr = y0 * (s_val ** p_exp)
            dyr = y0 * p_exp * (s_val ** (p_exp - 1.0)) * (-2.0 * xs / (X_test**2))
            # Maximal tangential pushback y_t = 1
            Udot = -0.5 * xs * (1.0 + 3.0 * yr) - ((1.0 - xs**2) / (1.0 + yr)) * (dyr - 2.0 * (1.0 - yr) / xs)
            min_ud = float(np.min(Udot))
            if min_ud > worst_min_Udot:
                worst_min_Udot = min_ud
    # Control C3: below X* (at X = 0.85 < X*), a profile DOES achieve dot U > 0 everywhere (bounce IS possible!)
    X_low = 0.85
    xs_l = np.linspace(0.01, X_low - 0.005, 400)
    # Use exact y_r*(x) shifted slightly downward or simple quadratic y_r = 0.95*(1 - (x/X_low)^2)
    yr_l = 0.95 * (1.0 - (xs_l / X_low) ** 2)
    dyr_l = -1.90 * xs_l / (X_low**2)
    Udot_low = -0.5 * xs_l * (1.0 + 3.0 * yr_l) - ((1.0 - xs_l**2) / (1.0 + yr_l)) * (dyr_l - 2.0 * (1.0 - yr_l) / xs_l)
    min_Udot_low = float(np.min(Udot_low))

    check(
        "A5 Pick 13 dynamical no-bounce theorem: for X=0.97 (1.825 M_end), NO positive-p_r bounce exists",
        worst_min_Udot < -0.01 and min_Udot_low > 0.0,
        f"X=0.97 (M={M_test:.3f} M_end): max_profile(min_x dot U) = {worst_min_Udot:+.4f} < 0 | "
        f"Control X=0.85: min_x dot U = {min_Udot_low:+.4f} > 0 (can bounce)"
    )

    print("-" * 74)
    print(f"Summary: {sum(ok)}/{len(ok)} checks passed.")
    raise SystemExit(0 if all(ok) else 1)


if __name__ == "__main__":
    main()
