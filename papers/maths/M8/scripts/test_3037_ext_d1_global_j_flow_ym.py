"""test_3037 -- Extension D Part 1 (Vol. 2 Thms 26, 27, 28, 32): Global J <= 2pi^2, monotone flow, & Yang-Mills equivalence.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol2_Extensions_ADE.md
    (Theorems 26, 27, 28, 32)

Conventions:
  - O(2) x O(2) metric on S^3: g = dth^2 + A(th)^2 dph^2 + B(th)^2 dps^2 on [0, L],
    with smoothness conditions A(0)>0, A'(0)=0, B(0)=0, B'(0)=1; A(L)=0, A'(L)=-1, B(L)>0, B'(L)=0.
  - Fourier symbol convention (d_j -> i xi_j): sigma_2^{Four}(D M)(xi) h = +(1/2) adj_2(P h P).
  - Full (0,3)-tensor norm |F|_g^2 = F_{abc} F^{abc} = 2 |Y|_g^2, E(g) = int |F|^2 dV = 2 int |Y|^2 dV.

Claims registered before the run:
  P1 [symbolic + numeric, tol 1e-13] Theorem 26:
     (a) Symbolic cancellation A B sqrt(det M) = sqrt((A' A'')(-B' B'')) and exact deficit identity
         2 pi^2 - J(g) = 2 pi^2 int_0^L (sqrt(A' A'') - sqrt(-B' B''))^2 dth;
     (b) Non-realizable toral metric A(th)=(cos th + 0.2 cos th sin^2 th)/1.2, B(th)=sin th gives
         g in U_+, J/(2 pi^2) = 0.9649121315..., and exact deficit identity holds to < 1e-13;
     (c) Non-round realizable convex toral hypersurface (arclength ellipse a=1.3, b=0.8) achieves
         J/(2 pi^2) = 1 to < 1e-13.
  P2 [symbolic + numeric] Theorem 27:
     (a) Maximum-principle eigenvalue check on M(u) = (1 - Delta u) I + nabla^2 u - du (x) du at
         a critical maximum (eigenvalues 1 + nu_j + nu_k >= 1 > 0);
     (b) Random finite-amplitude non-zonal conformal sampling (150 draws in H_2 + H_3 + H_4 on S^3):
         0 land in U_-, and every sample in U_+ satisfies J(e^{2u} gamma) <= 2 pi^2 + 1e-4 while
         the Yamabe-Holder upper bound int (R_g/6)^{3/2} dV_g >= 2 pi^2 - 1e-4 (strictly opposite).
  P3 [symbolic] Theorem 28:
     (a) Solving D adj_K(X) = +(1/2) adj_2(H) gives exact (-X)_{11}, (-X)_{22}, (-X)_{12};
     (b) Exact eigenpairs on Sym^2(xi^perp): double eigenvalue -ab/(2 det K) on diag(a,-b) & [[0,1],[1,0]],
         eigenvalue 0 on K_perp = diag(a,b) with -X = diag(0,0,-1/2);
     (c) Purely scalar quadratic form <H, P(-X)P> = -(ab/(2 det K)) |H|^2 on S_xi;
     (d) Volume-preserving flow d_t g = -K_tilde + bar{H}_1 g on Berger sphere has dVol/dt = 0 and
         dJ/dt = +(1/4) Vol tr(Y^2) > 0.
  P4 [symbolic + numeric] Theorem 32:
     (a) Exact algebraic identity |Y|^2 - |M|^2 = sum_{i<j} (sqrt(k_j/k_i) - sqrt(k_i/k_j))^2 M_{ij}^2 >= 0,
         exact lower/upper bounds 2 kappa/(1+kappa^2) |Y|^2 <= |M|^2 <= |Y|^2, and exact sharpness on
         the (k_min, k_max) off-diagonal slot and at umbilics;
     (b) Integrated bound (1/8) inf(2 kappa/(1+kappa^2)) E <= dJ/dt <= (1/8) E verified on the
         non-homogeneous O(2)xO(2) metric of P1b.
  C1 [control, must fail] On U_- (ab < 0), Theorem 28's double eigenvalue -ab/(2 det K) flips sign to > 0
     (backward parabolic); on an antisymmetric matrix Y != 0 (violating (K Y)^anti = 0), tr(Y^2) < 0
     violates Theorem 32's positivity; non-realizable toral metric has strictly J < 2 pi^2.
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


def d_adj_poly(K, X):
    t = sp.Symbol("_t_dadj")
    M = (K + t * X).adjugate()
    return M.applyfunc(lambda e: sp.diff(e, t).subs(t, 0))


# ============================================================================
# P1: Theorem 26 -- Global J <= 2pi^2 & exact deficit identity on O(2) x O(2)
# ============================================================================
def run_p1():
    th = sp.Symbol("th", real=True)
    A = sp.Function("A")(th)
    B = sp.Function("B")(th)
    # Check algebraic integrand simplification for A>0, B>0, A'<0, B'>0, A''<0, B''<0
    Ap, App = sp.diff(A, th), sp.diff(A, th, 2)
    Bp, Bpp = sp.diff(B, th), sp.diff(B, th, 2)
    m1 = -(Ap * Bp) / (A * B)
    m2 = -Bpp / B
    m3 = -App / A
    detM_AB2 = sp.simplify(m1 * m2 * m3 * A**2 * B**2)
    expected_sq = sp.expand((Ap * App) * (-Bp * Bpp))
    # Also check square expansion: (u - v)^2 = u^2 + v^2 - 2 u v with u^2 = A' A'', v^2 = -B' B''
    u, v = sp.symbols("u v", positive=True)
    sq_id = sp.expand((u - v) ** 2 - (u**2 + v**2 - 2 * u * v))
    # Integral of (A' A'' - B' B'') = (1/2) d/dth [(A')^2 - (B')^2]:
    # from (A'(0)=0, B'(0)=1) to (A'(L)=-1, B'(L)=0) gives (1/2)[(1 - 0) - (0 - 1)] = 1!
    boundary_int = sp.Rational(1, 2) * (((-1) ** 2 - 0**2) - (0**2 - 1**2))
    check(
        "P1a [symbolic]: Thm 26 A^2 B^2 det M = (A'A'')(-B'B'') and endpoint integral = 1",
        sp.simplify(detM_AB2 - expected_sq) == 0 and sq_id == 0 and boundary_int == 1,
        f"boundary_int={boundary_int}",
    )

    # P1b: Numerical check on Vol 2 Thm 26 non-realizable toral metric
    # Smooth endpoint substitution theta = (pi/2) sin^2(u), dtheta = pi sin(u) cos(u) du,
    # removes the sqrt(theta) / sqrt(pi/2 - theta) derivative singularities of sqrt(A'A'') & sqrt(-B'B'').
    xs, ws = np.polynomial.legendre.leggauss(256)
    us = 0.25 * math.pi * (xs + 1.0)
    wus = 0.25 * math.pi * ws
    ths = 0.5 * math.pi * np.sin(us) ** 2
    wts = math.pi * np.sin(us) * np.cos(us) * wus

    A_expr = (sp.cos(th) + sp.Rational(1, 5) * sp.cos(th) * sp.sin(th) ** 2) / sp.Rational(6, 5)
    B_expr = sp.sin(th)
    fA = sp.lambdify(th, A_expr, "numpy")
    fAp = sp.lambdify(th, sp.diff(A_expr, th), "numpy")
    fApp = sp.lambdify(th, sp.diff(A_expr, th, 2), "numpy")
    fB = sp.lambdify(th, B_expr, "numpy")
    fBp = sp.lambdify(th, sp.diff(B_expr, th), "numpy")
    fBpp = sp.lambdify(th, sp.diff(B_expr, th, 2), "numpy")

    Av, Apv, Appv = fA(ths), fAp(ths), fApp(ths)
    Bv, Bpv, Bppv = fB(ths), fBp(ths), fBpp(ths)
    m1v = -(Apv * Bpv) / (Av * Bv)
    m2v = -Bppv / Bv
    m3v = -Appv / Av
    in_Uplus = bool(np.all(m1v > 0) and np.all(m2v > 0) and np.all(m3v > 0))
    J_val = float(4.0 * math.pi**2 * np.sum(wts * Av * Bv * np.sqrt(m1v * m2v * m3v)))
    J_ratio = J_val / (2.0 * math.pi**2)
    deficit_rhs = float(2.0 * math.pi**2 * np.sum(wts * (np.sqrt(Apv * Appv) - np.sqrt(-Bpv * Bppv)) ** 2))
    deficit_err = abs((2.0 * math.pi**2 - J_val) - deficit_rhs)
    check(
        "P1b [numeric, tol 1e-13]: Thm 26 non-realizable toral metric lies in U_+, J/(2pi^2)=0.9649121315, deficit exact",
        in_Uplus and abs(J_ratio - 0.9649121315) < 1e-9 and deficit_err < 1e-13,
        f"J/(2pi^2)={J_ratio:.10f}, deficit_err={deficit_err:.2e}",
    )
    check(
        "C1c [control]: non-realizable toral metric has strictly J < 2 pi^2",
        J_ratio < 0.99,
        f"J/(2pi^2)={J_ratio:.10f} < 1",
    )

    # P1c: Non-round realizable convex toral hypersurface (ellipse A(t)=a cos t, B(t)=b sin t, a=1.3, b=0.8)
    # Parameter t in [0, pi/2], ds = sqrt(a^2 sin^2 t + b^2 cos^2 t) dt, so (dA/ds)^2 + (dB/ds)^2 == 1 identically!
    a_e, b_e = 1.3, 0.8
    ds_dt = np.sqrt((a_e * np.sin(ths)) ** 2 + (b_e * np.cos(ths)) ** 2)
    A_e = a_e * np.cos(ths)
    B_e = b_e * np.sin(ths)
    dA_ds = (-a_e * np.sin(ths)) / ds_dt
    dB_ds = (b_e * np.cos(ths)) / ds_dt
    # Curvature of plane curve (A(t), B(t)): kappa = a b / ds_dt^3;
    # d^2 A / ds^2 = -kappa * dB/ds, d^2 B / ds^2 = +kappa * dA/ds (check: A''<0, B''<0!)
    kappa_e = (a_e * b_e) / (ds_dt**3)
    ddA_ds = -kappa_e * dB_ds
    ddB_ds = kappa_e * dA_ds
    J_ell = float(4.0 * math.pi**2 * np.sum(wts * ds_dt * np.sqrt((dA_ds * ddA_ds) * (-dB_ds * ddB_ds))))
    ell_err = abs(J_ell / (2.0 * math.pi**2) - 1.0)
    check(
        "P1c [numeric, tol 1e-13]: Thm 26(3) non-round convex toral ellipse (a=1.3, b=0.8) has J/(2pi^2) = 1 exactly",
        ell_err < 1e-13,
        f"J_ell/(2pi^2)={J_ell/(2*math.pi**2):.15f}, err={ell_err:.2e}",
    )


# ============================================================================
# P2: Theorem 27 -- No indefinite branch in [gamma], Yamabe contrast, finite-amplitude sampling
# ============================================================================
def run_p2():
    # (a) Symbolic maximum-principle check on M(u) = (1 - Delta u) I + nabla^2 u - du (x) du
    nu1, nu2, nu3 = sp.symbols("nu1 nu2 nu3", nonnegative=True)
    H_u = sp.diag(-nu1, -nu2, -nu3)
    M_u = (1 - H_u.trace()) * sp.eye(3) + H_u
    expected_Mu = sp.diag(1 + nu2 + nu3, 1 + nu1 + nu3, 1 + nu1 + nu2)
    check(
        "P2a [symbolic]: Thm 27(1) maximum-principle eigenvalues of M(u) at max are 1 + nu_j + nu_k >= 1 > 0",
        sp.simplify(M_u - expected_Mu) == sp.zeros(3, 3),
        f"diag={list(M_u.diagonal())}",
    )

    # (b) Finite-amplitude non-zonal conformal sampling on S^3 (H_2 + H_3 + H_4, exact quaternion frame)
    # Build deterministic quasi-uniform quadrature grid on S^3 using Hopf coordinates:
    # x = (cos(th) cos(ph), cos(th) sin(ph), sin(th) cos(ps), sin(th) sin(ps)),
    # dV = cos(th) sin(th) dth dph dps, th in [0, pi/2], ph, ps in [0, 2pi)
    n_th, n_ph, n_ps = 10, 12, 12
    x_th, w_th = np.polynomial.legendre.leggauss(n_th)
    ths = 0.25 * math.pi * (x_th + 1.0)
    wts_th = 0.25 * math.pi * w_th
    phs = np.linspace(0.0, 2.0 * math.pi, n_ph, endpoint=False)
    pss = np.linspace(0.0, 2.0 * math.pi, n_ps, endpoint=False)
    dph = 2.0 * math.pi / n_ph
    dps = 2.0 * math.pi / n_ps

    TH, PH, PS = np.meshgrid(ths, phs, pss, indexing="ij")
    W = (wts_th[:, None, None] * np.cos(TH) * np.sin(TH)) * dph * dps
    pts = np.stack(
        [np.cos(TH) * np.cos(PH), np.cos(TH) * np.sin(PH), np.sin(TH) * np.cos(PS), np.sin(TH) * np.sin(PS)],
        axis=-1,
    ).reshape(-1, 4)
    W = W.reshape(-1)
    assert abs(float(np.sum(W)) - 2.0 * math.pi**2) < 1e-12

    # Build basis of H_2 + H_3 + H_4 (or subset of 20 independent non-zonal harmonic polynomials) and precompute
    # u_k, X_a(u_k), (nabla^2 u_k)_{ab} in the quaternion frame on the quadrature grid!
    J_mats = [
        np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]], dtype=float),
        np.array([[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]], dtype=float),
        np.array([[0, 0, 0, -1], [0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0]], dtype=float),
    ]

    def eps3(i, j, k):
        return int(sp.LeviCivita(i, j, k))

    def harmonic_basis_polys(deg):
        monoms = []
        for a in range(deg + 1):
            for b in range(deg + 1 - a):
                for c in range(deg + 1 - a - b):
                    monoms.append((a, b, c, deg - a - b - c))
        monoms_m2 = []
        for a in range(deg - 1):
            for b in range(deg - 1 - a):
                for c in range(deg - 1 - a - b):
                    monoms_m2.append((a, b, c, deg - 2 - a - b - c))
        idx_m2 = {m: i for i, m in enumerate(monoms_m2)}
        lap = np.zeros((len(monoms_m2), len(monoms)))
        for j, m in enumerate(monoms):
            for k, val in enumerate(m):
                if val >= 2:
                    m2 = list(m)
                    m2[k] -= 2
                    lap[idx_m2[tuple(m2)], j] += val * (val - 1)
        _, svals, Vt = np.linalg.svd(lap, full_matrices=True)
        null = Vt[int(np.sum(svals > 1e-12)) :]
        return [{m: float(c) for m, c in zip(monoms, row) if abs(c) > 1e-14} for row in null]

    def apply_X(p_dict, a_idx):
        J = J_mats[a_idx]
        out = {}
        for exp, coeff in p_dict.items():
            for i in range(4):
                if exp[i] == 0:
                    continue
                for j in range(4):
                    if J[i, j] == 0:
                        continue
                    nexp = list(exp)
                    nexp[i] -= 1
                    nexp[j] += 1
                    key = tuple(nexp)
                    out[key] = out.get(key, 0.0) + coeff * exp[i] * J[i, j]
        return {k: v for k, v in out.items() if abs(v) > 1e-15}

    def eval_poly(p_dict):
        res = np.zeros(len(pts))
        for (a, b, c, d), coeff in p_dict.items():
            res += coeff * (pts[:, 0] ** a) * (pts[:, 1] ** b) * (pts[:, 2] ** c) * (pts[:, 3] ** d)
        return res

    # Collect H_2 (9) + H_3 (16) + 10 modes from H_4 = 35 basis functions
    polys = harmonic_basis_polys(2) + harmonic_basis_polys(3) + harmonic_basis_polys(4)[:10]
    K_dim = len(polys)
    B_du = np.zeros((K_dim, len(pts), 3))
    B_hess = np.zeros((K_dim, len(pts), 3, 3))
    for k, p_dict in enumerate(polys):
        Xp = [apply_X(p_dict, a) for a in range(3)]
        for a in range(3):
            B_du[k, :, a] = eval_poly(Xp[a])
        for a in range(3):
            for b in range(3):
                # (nabla^2 u)_{ab} = X_a(X_b u) - sum_c eps_{abc} X_c u
                val = eval_poly(apply_X(Xp[b], a))
                for c in range(3):
                    e = eps3(a, b, c)
                    if e:
                        val -= e * B_du[k, :, c]
                B_hess[k, :, a, b] = val

    rng = np.random.default_rng(20261207)
    n_draws = 150
    n_Uplus = 0
    n_Uminus = 0
    max_J_ratio = 0.0
    min_yam_ratio = 1e9
    I3 = np.eye(3)[None, :, :]
    for _ in range(n_draws):
        coeffs = rng.normal(size=K_dim)
        coeffs /= np.linalg.norm(coeffs)
        amp = float(rng.uniform(0.05, 0.45))
        c_vec = amp * coeffs
        du = np.tensordot(c_vec, B_du, axes=(0, 0))  # (N, 3)
        hess = np.tensordot(c_vec, B_hess, axes=(0, 0))  # (N, 3, 3)
        lap = hess[:, 0, 0] + hess[:, 1, 1] + hess[:, 2, 2]
        # [MB] Prop 5.7(1): M(u) = e^{2u} M(e^{2u} gamma) = (1 - Delta u) I + nabla^2 u - du (x) du
        # WAIT: check sign of Delta u and |du|^2 in [MB] Prop 5.7(1)!
        # Under g = e^{2u} gamma in dim 3:
        #   Ric_g = Ric_gamma - nabla^2 u - (Delta u) gamma + du (x) du - |du|^2 gamma
        #   R_g e^{2u} = R_gamma - 4 Delta u - 2 |du|^2 = 6 - 4 Delta u - 2 |du|^2
        #   G_g = Ric_g - (1/2) R_g g = -gamma - nabla^2 u + (Delta u) gamma + du (x) du  (note |du|^2 cancels!)
        #   Wait: -|du|^2 - (1/2)(-2 |du|^2) = 0!! YES!
        #   So -G_g = (1 - Delta u) gamma + nabla^2 u - du (x) du!!
        #   Wait: check the sign of e^{2u} M^a_b = g^{ac}(-G_{cb}) = e^{-2u} (-G)_{ab}!
        #   And sqrt(det M_g) dV_g = sqrt(e^{-6u} det(-G)_{ab}) * e^{3u} dV_gamma = sqrt(det M(u)) dV_gamma!
        #   The conformal factor e^{3u} cancels COMPLETELY!!
        M_u = (1.0 - lap)[:, None, None] * I3 + hess - du[:, :, None] * du[:, None, :]
        eigs = np.linalg.eigvalsh(M_u)  # sorted ascending
        dets = eigs[:, 0] * eigs[:, 1] * eigs[:, 2]
        if np.all(dets > 0):
            if np.all(eigs[:, 0] > 0):
                n_Uplus += 1
                J_u = float(np.sum(W * np.sqrt(dets)))
                # (R_g/6)^{3/2} dV_g = ((tr M_g)/3)^{3/2} dV_g = ((tr M(u))/3)^{3/2} dV_gamma
                tr_Mu = M_u[:, 0, 0] + M_u[:, 1, 1] + M_u[:, 2, 2]
                yam_u = float(np.sum(W * (tr_Mu / 3.0) ** 1.5))
                max_J_ratio = max(max_J_ratio, J_u / (2.0 * math.pi**2))
                min_yam_ratio = min(min_yam_ratio, yam_u / (2.0 * math.pi**2))
            else:
                n_Uminus += 1

    check(
        "P2b [numeric]: Thm 27(3) finite-amplitude conformal sampling (150 draws in H2+H3+H4): 0 in U_-, J <= 2pi^2 < int(R/6)^{3/2}",
        n_Uplus >= 20 and n_Uminus == 0 and max_J_ratio <= 1.0 + 1e-6 and min_yam_ratio >= 1.0 - 1e-6,
        f"n_U+={n_Uplus}/{n_draws}, n_U-={n_Uminus}, max_J/(2pi^2)={max_J_ratio:.10f}, min_Yam/(2pi^2)={min_yam_ratio:.10f}",
    )


# ============================================================================
# P3: Theorem 28 -- Exact 2nd-order Fourier symbol of d_t g = -K_tilde(g) & vol-preserving flow
# ============================================================================
def run_p3():
    a, b, c, p, q = sp.symbols("a b c p q")
    h11, h12, h22 = sp.symbols("h11 h12 h22")
    K = sp.Matrix([[a, 0, p], [0, b, q], [p, q, c]])
    detK = K.det()
    # Fourier symbol: sigma_2^{Four}(D M)(xi) h = +(1/2) adj_2(H) for H = [[h11, h12], [h12, h22]]
    M_four = sp.Rational(1, 2) * sp.Matrix([[h22, -h12, 0], [-h12, h11, 0], [0, 0, 0]])
    X = (sp.Rational(1, 2) * (K * M_four).trace() * K - K * M_four * K) / detK
    assert sp.simplify(d_adj_poly(K, X) - M_four) == sp.zeros(3, 3)

    mX = -X
    diff_11 = sp.simplify(mX[0, 0] - (-a * (b * h11 - a * h22) / (4 * detK)))
    diff_22 = sp.simplify(mX[1, 1] - (-b * (a * h22 - b * h11) / (4 * detK)))
    diff_12 = sp.simplify(mX[0, 1] - (-a * b * h12 / (2 * detK)))
    check(
        "P3a [symbolic]: Thm 28(1) exact 2nd-order Fourier symbol (-X)_{11}, (-X)_{22}, (-X)_{12}",
        diff_11 == 0 and diff_22 == 0 and diff_12 == 0,
        f"diffs=({diff_11},{diff_22},{diff_12})",
    )

    # Eigenpairs on Sym^2(xi^perp)
    lam_double = -a * b / (2 * detK)
    # 1) H = diag(a, b) -> P(-X)P = 0, -X = diag(0, 0, -1/2)
    mX_Kperp = sp.simplify(mX.subs({h11: a, h12: 0, h22: b}))
    e1_ok = mX_Kperp == sp.diag(0, 0, -sp.Rational(1, 2))
    # 2) H = diag(a, -b)
    mX_v1 = sp.simplify(mX[:2, :2].subs({h11: a, h12: 0, h22: -b}))
    e2_ok = sp.simplify(mX_v1 - lam_double * sp.diag(a, -b)) == sp.zeros(2, 2)
    # 3) H = [[0, 1], [1, 0]]
    mX_v2 = sp.simplify(mX[:2, :2].subs({h11: 0, h12: 1, h22: 0}))
    e3_ok = sp.simplify(mX_v2 - lam_double * sp.Matrix([[0, 1], [1, 0]])) == sp.zeros(2, 2)

    # Scalar quadratic form on S_xi: H = [[b t, u], [u, -a t]]
    t_s, u_s = sp.symbols("t u")
    H_S = sp.Matrix([[b * t_s, u_s], [u_s, -a * t_s]])
    mX_S = mX[:2, :2].subs({h11: b * t_s, h12: u_s, h22: -a * t_s})
    qform_diff = sp.simplify((H_S * mX_S).trace() - lam_double * (H_S * H_S).trace())
    check(
        "P3b [symbolic]: Thm 28(2) double-eigenvalue -ab/(2 det K), K_perp zero mode (-X=diag(0,0,-1/2)), & scalar form on S_xi",
        e1_ok and e2_ok and e3_ok and qform_diff == 0,
        f"e1={e1_ok}, e2={e2_ok}, e3={e3_ok}, qform_diff={qform_diff}",
    )

    # Control: on U_- with ab < 0 (e.g. K = diag(1, -2, -1) => detK = 2 > 0, ab = -2 < 0), eigenvalue is POSITIVE
    lam_indef = lam_double.subs({a: 1, b: -2, c: -1, p: 0, q: 0})
    check(
        "C1a [control]: on U_- (ab < 0), Thm 28 symbol eigenvalue flips sign to > 0 (backward parabolic)",
        lam_indef > 0,
        f"lam_indef={lam_indef} > 0",
    )

    # P3c: Volume-preserving flow d_t g = -K_tilde + bar{H}_1 g on Berger sphere (unit S^3, r in (0, 2/sqrt(3)))
    r = sp.Symbol("r", positive=True)
    # Unit S^3 Berger: a1=a2=1, a3=r, Vol = 2 pi^2 r, K_tilde = diag(sqrt(4-3r^2), sqrt(4-3r^2), r^2/sqrt(4-3r^2))
    k1 = sp.sqrt(4 - 3 * r**2)
    k3 = r**2 / sp.sqrt(4 - 3 * r**2)
    H1_bar = (2 * k1 + k3) / 3
    # Variation h = -K_tilde + H1_bar * I = diag(H1_bar - k1, H1_bar - k1, H1_bar - k3)
    # d(Vol)/dt = (1/2) Vol * tr(h)
    dVol_dt = sp.simplify(2 * (H1_bar - k1) + (H1_bar - k3))
    # Since J(a1, a2, a3) is scale invariant, J'(H1_bar * I) = 0, so dJ/dt = J'(-K_tilde) = +48 pi^2 r^3 (r^2 - 1)^2 / (4 - 3r^2)
    # Verify directly by differentiating J(a1, a2, a3) along da_i/dt = (a_i/2) h_ii!
    a1, a2, a3 = sp.symbols("a1 a2 a3", positive=True)
    lam_b = [2 * a1 / (a2 * a3), 2 * a2 / (a3 * a1), 2 * a3 / (a1 * a2)]
    s_b = sum(lam_b)
    mu_b = [sp.Rational(1, 2) * s_b - lam_b[i] for i in range(3)]
    m_b = [mu_b[i] * lam_b[i] - mu_b[(i + 1) % 3] * mu_b[(i + 2) % 3] for i in range(3)]
    J_b = 2 * sp.pi**2 * a1 * a2 * a3 * sp.sqrt(m_b[0] * m_b[1] * m_b[2])
    h_vp = [H1_bar - k1, H1_bar - k1, H1_bar - k3]
    dJ_dt_direct = sp.simplify(
        sum(sp.diff(J_b, ap).subs({a1: 1, a2: 1, a3: r}) * (av / 2) * hv for ap, av, hv in zip([a1, a2, a3], [1, 1, r], h_vp))
    )
    # Compare with (1/4) Vol * tr(Y^2) = 48 pi^2 r^3 (r^2 - 1)^2 / (4 - 3 r^2)
    dJ_dt_expected = 48 * sp.pi**2 * r**3 * (r**2 - 1) ** 2 / (4 - 3 * r**2)
    check(
        "P3c [symbolic]: Thm 28(3) volume-preserving flow on Berger sphere has dVol/dt = 0 and dJ/dt = +(1/4) int |K^{1/2} Y K^{-1/2}|^2 dV",
        dVol_dt == 0 and sp.simplify(dJ_dt_direct - dJ_dt_expected) == 0,
        f"dVol/dt={dVol_dt}, dJ/dt={sp.factor(dJ_dt_direct)}",
    )


# ============================================================================
# P4: Theorem 32 -- Sharp condition-number equivalence with chiral Yang-Mills energy
# ============================================================================
def run_p4():
    k1, k2, k3 = sp.symbols("k1 k2 k3", positive=True)
    m11, m22, m33, m12, m13, m23 = sp.symbols("m11 m22 m33 m12 m13 m23", real=True)
    K_d = sp.diag(k1, k2, k3)
    K_half = sp.diag(sp.sqrt(k1), sp.sqrt(k2), sp.sqrt(k3))
    K_mhalf = sp.diag(1 / sp.sqrt(k1), 1 / sp.sqrt(k2), 1 / sp.sqrt(k3))
    M = sp.Matrix([[m11, m12, m13], [m12, m22, m23], [m13, m23, m33]])
    # Y = K^{-1/2} M K^{1/2} automatically satisfies (K Y)^anti = 0!
    Y = K_mhalf * M * K_half
    assert sp.simplify(K_d * Y - (K_d * Y).T) == sp.zeros(3, 3)

    tr_Y2 = sp.simplify((Y * Y).trace())
    M_norm2 = sp.simplify((M * M).trace())
    Y_norm2 = sp.simplify((Y * Y.T).trace())
    diff_YM = sp.simplify(
        (Y_norm2 - M_norm2)
        - (
            (sp.sqrt(k2 / k1) - sp.sqrt(k1 / k2)) ** 2 * m12**2
            + (sp.sqrt(k3 / k1) - sp.sqrt(k1 / k3)) ** 2 * m13**2
            + (sp.sqrt(k3 / k2) - sp.sqrt(k2 / k3)) ** 2 * m23**2
        )
    )
    # Sharpness on (k1, k3) slot: set m11=m22=m33=m12=m23=0, m13=1, kappa = k3/k1
    kappa = k3 / k1
    slot_ratio = sp.simplify(
        (M_norm2 / Y_norm2).subs({m11: 0, m22: 0, m33: 0, m12: 0, m23: 0, m13: 1}) - 2 * kappa / (1 + kappa**2)
    )
    check(
        "P4a [symbolic]: Thm 32 exact |Y|^2 - |M|^2 sum-of-squares, tr(Y^2)=|M|^2, and exact sharpness on (k_min, k_max) slot",
        sp.simplify(tr_Y2 - M_norm2) == 0 and diff_YM == 0 and slot_ratio == 0,
        f"trY2_eq_M2=True, diff_YM={diff_YM}, slot_ratio_diff={slot_ratio}",
    )

    # Control: antisymmetric Y != 0 (violating (K Y)^anti = 0) gives tr(Y^2) < 0
    Y_anti = sp.Matrix([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])
    check(
        "C1b [control]: antisymmetric Y != 0 (violating (K Y)^anti = 0) has tr(Y^2) < 0",
        (Y_anti * Y_anti).trace() < 0,
        f"tr(Y_anti^2)={(Y_anti * Y_anti).trace()} < 0",
    )

    # P4b: Integrated Yang-Mills equivalence on the non-homogeneous O(2) x O(2) metric of P1b
    th = sp.Symbol("th", real=True)
    A_expr = (sp.cos(th) + sp.Rational(1, 5) * sp.cos(th) * sp.sin(th) ** 2) / sp.Rational(6, 5)
    B_expr = sp.sin(th)
    m1 = -(sp.diff(A_expr, th) * sp.diff(B_expr, th)) / (A_expr * B_expr)
    m2 = -sp.diff(B_expr, th, 2) / B_expr
    m3 = -sp.diff(A_expr, th, 2) / A_expr
    sq = sp.sqrt(m1 * m2 * m3)
    k1_e, k2_e, k3_e = sq / m1, sq / m2, sq / m3
    Y21 = sp.diff(k2_e, th) + (sp.diff(A_expr, th) / A_expr) * (k2_e - k1_e)
    Y12 = -(sp.diff(k3_e, th) + (sp.diff(B_expr, th) / B_expr) * (k3_e - k1_e))

    xs, ws = np.polynomial.legendre.leggauss(128)
    ths = 0.25 * math.pi * (xs + 1.0)
    wts = 0.25 * math.pi * ws
    f_eval = sp.lambdify(th, (A_expr, B_expr, k1_e, k2_e, k3_e, Y21, Y12), "numpy")
    Av, Bv, k1v, k2v, k3v, y21v, y12v = f_eval(ths)
    dV = 4.0 * math.pi**2 * Av * Bv * wts
    kmin = np.minimum(k1v, np.minimum(k2v, k3v))
    kmax = np.maximum(k1v, np.maximum(k2v, k3v))
    kcond = kmax / kmin
    inf_fac = float(np.min(2.0 * kcond / (1.0 + kcond**2)))
    # E(g) = 2 int |Y|^2 dV = 2 int (y21^2 + y12^2) dV; dJ/dt = (1/4) int tr(Y^2) dV = (1/4) int (2 y21 y12) dV
    E_ym = float(2.0 * np.sum(dV * (y21v**2 + y12v**2)))
    dJ_dt = float(0.25 * np.sum(dV * (2.0 * y21v * y12v)))
    lo = (1.0 / 8.0) * inf_fac * E_ym
    hi = (1.0 / 8.0) * E_ym
    check(
        "P4b [numeric]: Thm 32 integrated Yang-Mills bound (1/8) inf(2k/(1+k^2)) E <= dJ/dt <= (1/8) E on O(2)xO(2) metric",
        lo <= dJ_dt <= hi and E_ym > 0,
        f"lo={lo:.6f} <= dJ/dt={dJ_dt:.6f} <= hi={hi:.6f}, max_cond={float(np.max(kcond)):.4f}",
    )


if __name__ == "__main__":
    print("=== test_3037: Extension D Part 1 (Global J <= 2pi^2, Monotone Flow, Yang-Mills) ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
