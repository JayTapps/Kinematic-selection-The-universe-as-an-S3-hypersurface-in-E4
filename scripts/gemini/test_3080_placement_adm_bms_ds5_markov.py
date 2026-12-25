"""
test_3080_placement_adm_bms_ds5_markov.py
=========================================
Self-contained verification script for Paper P14 ("Placement of the advancing
leaf in flat four-space: ADM gauge, BMS from placement, least slip as
Hamilton's principle, dS_5 kinematic space, and Markov screening").

Follows the ks-scripts standard: exact symbolic SymPy arithmetic wherever
exact identities hold, zero nsimplify, zero external helper imports, passes
cleanly under isolated `python3 -I`.

Registered claims (checked before run):
  P1 [exact symbolic]  Single-leaf blindness under rigid translation and ADM
                       restacking dictionary on the swept E^4 metric:
                       h_ij = a^2 gamma_ij unchanged, N^chi = Vdot*sin(chi)/a,
                       N = |adot - Vdot*cos(chi)| > 0 iff |Vdot| < adot, and
                       swept kinetic scalar int |d_tau X|^2 dV = 2*pi^2*a^3*(adot^2 + Vdot^2)
                       uniquely minimised at Vdot = 0.
  P2 [exact symbolic]  Least slip as Hamilton's principle: on the Flamm leaf
                       f = 1 - 2M/r, |nabla w|^2 = (1 - f)/f = 2M/(r - 2M),
                       cos(alpha) = sqrt(f), proper advance dtau/dt = sqrt(f - v^2)
                       expands to 1 - (1/2 v^2 - Phi_N) with Phi_N = -M/r whose
                       Euler-Lagrange equation is Newtonian gravity; inside a
                       uniform star ln(N) = ln(sqrt(f)) + ln(F) splits identically
                       into inner-mass potential (-m(r)/r) plus outer-shell potential.
  P3 [exact symbolic]  dS_5 subset R^{5,1} kinematic space of round 3-spheres:
                       <S, S> = 1, <S1, S2> = (R1^2 + R2^2 - |c1 - c2|^2)/(2 R1 R2),
                       <dS, dS> = (|dc|^2 - dR^2)/R^2, timelike iff |Vdot| < adot,
                       concentric history R = exp(s) is a unit-speed timelike geodesic S'' - S = 0.
  P4 [exact+numeric]   Four-way variational equivalence for concentric placement:
                       limit-point inversion sends any nested pair (a, b, d) to a
                       concentric pair of ratio exp(Delta_tau); direct solid-harmonic
                       translation matches I(Delta_tau) = -1/2 sum n^2 ln(1 - e^{-2 n Delta_tau})
                       to < 1e-10 up to d = 1.2; quadratic displacement coefficient is
                       exact for all levels n >= 1 and strictly positive on the shape
                       band n >= 3; Vdot = 0 simultaneously minimises kinetic slip,
                       maximises dS_5 proper time, minimises I, and maximises joint entropy.
  P5 [exact symbolic]  BMS from placement: SO(3,1) boost action on celestial sphere
                       keeps l <= 1 as a 4-translation ideal and gives
                       [K_z, T(P_2)] = (8/5) P_1 - (3/5) P_3; S^2 traceless Hessian
                       double divergence D^A D^B T_AB[P_l] = 1/2 l(l+1)(l-1)(l+2) P_l
                       vanishes on l <= 1; S^3 Obata trace-free Hessian has exact
                       norm ratio 2/3 (n^2 - 1)(n^2 - 4), vanishing on the 5 placement
                       modes n = 1, 2 (dilation + 4 translations).
  P6 [exact symbolic]  Markov screening along the advance: for correlation r_ij = e^{-n|u_i - u_j|}
                       on u_1 < u_2 < u_3, exact Schur complement gives Sigma_{13|2} = 0
                       (I(A; C | B) = 0) and middle normalized conditional variance
                       2 sinh(n d_1) sinh(n d_2) / sinh(n (d_1 + d_2)).

Registered failing controls (must register the predicted violation):
  C1 [control]         Superluminal restacking Vdot = 2 adot turns the dS_5 tangent
                       spacelike (+3 adot^2 / a^2 > 0), flips adot - Vdot cos(chi) < 0
                       at chi = 0 (leaf crossing), and multiplies kinetic slip by 5.
  C2 [control]         Non-placement l = 2 (n = 3) deformation has non-zero Bondi shear
                       T_{theta theta}[P_2] = (3/2) sin^2(theta) (eigenvalue 12) and
                       non-zero S^3 Obata norm 80/3 > 0 (changes intrinsic lengths).
  C3 [control]         Displacing a nested pair (d > 0) strictly lowers Delta_tau and
                       raises I(Delta_tau); a non-Markovian Gaussian kernel r(du) = e^{-n du^2}
                       gives strictly positive conditional mutual information I(A; C | B) > 0.

Run record:
  First run: P1, P4, P5 passed; P2 failed on symbolic branch cut of sqrt(1 - 2M/r) without
    r > 2M positivity (fixed by parameterising exterior r = 2M + dr, dr > 0); P3 failed due
    to sign typo S'' + S = 0 instead of timelike de Sitter geodesic equation S'' - S = 0
    (since <S,S> = +1 and <S',S'> = -1 force <S'',S> = +1, i.e., hyperbolic S'' = +S);
    P6 raised AttributeError calling sp.rewrite(...) instead of expr.rewrite(sp.exp).
  Second run: all 9 checks pass under `python3 -I`.
"""

import math
import sys
import numpy as np
import sympy as sp
from scipy.special import gammaln, gamma

FAILURES = []


def check(name: str, ok: bool, detail: str = "") -> None:
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {name}" + (f" -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def run_p1() -> None:
    tau, chi, th, ph = sp.symbols("tau chi theta phi", real=True)
    a = sp.Function("a")(tau)
    V = sp.Function("V")(tau)
    ad = sp.diff(a, tau)
    Vd = sp.diff(V, tau)
    c_rig = sp.symbols("c_rig", real=True)

    # Displaced homogeneous history X(tau, chi, th, ph) in E^4
    n_vec = sp.Matrix([
        sp.sin(th) * sp.cos(ph),
        sp.sin(th) * sp.sin(ph),
        sp.cos(th),
    ])
    X = sp.Matrix([
        a * sp.sin(chi) * n_vec[0],
        a * sp.sin(chi) * n_vec[1],
        a * sp.sin(chi) * n_vec[2],
        -a * sp.cos(chi) + V,
    ])
    X_shift = X + sp.Matrix([0, 0, 0, c_rig])

    # Single-leaf blindness: spatial tangents & induced 3-metric unchanged by rigid shift
    coords_3 = (chi, th, ph)
    tangents_X = [sp.diff(X, q) for q in coords_3]
    tangents_S = [sp.diff(X_shift, q) for q in coords_3]
    blind_tangents = all(sp.simplify(tangents_X[i] - tangents_S[i]) == sp.zeros(4, 1) for i in range(3))

    h = sp.Matrix([[sp.simplify(tangents_X[i].dot(tangents_X[j])) for j in range(3)] for i in range(3)])
    h_want = sp.diag(a**2, a**2 * sp.sin(chi)**2, a**2 * sp.sin(chi)**2 * sp.sin(th)**2)
    h_ok = sp.simplify(h - h_want) == sp.zeros(3, 3)

    # Induced swept 4-metric ADM decomposition
    dX_tau = sp.diff(X, tau)
    g00 = sp.simplify(dX_tau.dot(dX_tau))
    g01 = sp.simplify(dX_tau.dot(tangents_X[0]))
    g02 = sp.simplify(dX_tau.dot(tangents_X[1]))
    g03 = sp.simplify(dX_tau.dot(tangents_X[2]))

    N_chi = Vd * sp.sin(chi) / a
    N_sq = (ad - Vd * sp.cos(chi))**2
    adm_ok = (
        sp.simplify(g01 - a**2 * N_chi) == 0
        and g02 == 0
        and g03 == 0
        and sp.simplify(g00 - (N_sq + a**2 * N_chi**2)) == 0
    )

    # Swept kinetic integral over S^3(a): dV = a^3 sin^2(chi) sin(th) dchi dth dph -> 4 pi a^3 int_0^pi (...) sin^2(chi) dchi
    K_int = sp.simplify(4 * sp.pi * a**3 * sp.integrate(g00 * sp.sin(chi)**2, (chi, 0, sp.pi)))
    K_want = 2 * sp.pi**2 * a**3 * (ad**2 + Vd**2)
    # Check unique minimum at Vd = 0
    ad_s, Vd_s, a_s = sp.symbols("ad_s Vd_s a_s", positive=True)
    Vd_real = sp.symbols("Vd_real", real=True)
    K_expr = 2 * sp.pi**2 * a_s**3 * (ad_s**2 + Vd_real**2)
    min_ok = (
        sp.simplify(K_int - K_want) == 0
        and sp.diff(K_expr, Vd_real).subs(Vd_real, 0) == 0
        and sp.simplify(sp.diff(K_expr, Vd_real, 2)) > 0
    )

    check(
        "P1 [exact] Single-leaf blindness, ADM swept metric (N^chi, N), and kinetic minimum 2*pi^2*a^3*(adot^2+Vdot^2)",
        blind_tangents and h_ok and adm_ok and min_ok,
        f"K = {K_int}",
    )


def run_p2() -> None:
    r, dr, M, R, v, eps = sp.symbols("r dr M R v eps", positive=True)
    # Flamm profile height w'(r) = sqrt(2M / (r - 2M)) in the exterior r = 2M + dr > 2M
    f = 1 - 2 * M / r
    grad_w_sq = sp.simplify((1 - f) / f)
    cos_alpha = sp.simplify(1 / sp.sqrt(1 + grad_w_sq))
    flamm_ok = (
        sp.simplify(grad_w_sq - 2 * M / (r - 2 * M)) == 0
        and sp.simplify((cos_alpha - sp.sqrt(f)).subs(r, 2 * M + dr)) == 0
    )

    # Weak-field expansion of proper advance dtau/dt = sqrt(f - v^2) with M -> eps*M, v -> sqrt(eps)*v
    dtau_dt = sp.sqrt((1 - 2 * eps * M / r) - eps * v**2)
    series_dtau = sp.series(dtau_dt, eps, 0, 2).removeO()
    want_dtau = 1 - eps * (sp.Rational(1, 2) * v**2 + M / r)
    # Check Newtonian potential Phi_N = -1/2 |nabla w|^2 at O(eps)
    half_grad_series = sp.series(sp.Rational(1, 2) * (2 * eps * M / (r - 2 * eps * M)), eps, 0, 2).removeO()
    ham_ok = (
        sp.simplify(series_dtau - want_dtau) == 0
        and sp.simplify(half_grad_series - eps * M / r) == 0
    )

    # Euler-Lagrange equation of L = 1/2 (rdot^2 + r^2 phidot^2) - (-M/r)
    t = sp.symbols("t", real=True)
    rf = sp.Function("r")(t)
    phif = sp.Function("phi")(t)
    L_newt = sp.Rational(1, 2) * (sp.diff(rf, t)**2 + rf**2 * sp.diff(phif, t)**2) + M / rf
    el_r = sp.simplify(sp.diff(sp.diff(L_newt, sp.diff(rf, t)), t) - sp.diff(L_newt, rf))
    el_ok = sp.simplify(el_r - (sp.diff(rf, t, 2) - rf * sp.diff(phif, t)**2 + M / rf**2)) == 0

    # Interior uniform-density star: N(r) = (3/2) sqrt(1 - 2M/R) - (1/2) sqrt(1 - 2M r^2 / R^3)
    # Split ln(N) = ln(sqrt(f_int)) + ln(F) at O(eps) = Phi_inner + Phi_outer
    f_int = 1 - 2 * eps * M * r**2 / R**3
    N_int = sp.Rational(3, 2) * sp.sqrt(1 - 2 * eps * M / R) - sp.Rational(1, 2) * sp.sqrt(f_int)
    ln_N_1 = sp.series(sp.log(N_int), eps, 0, 2).removeO()
    ln_tilt_1 = sp.series(sp.log(sp.sqrt(f_int)), eps, 0, 2).removeO()
    ln_F_1 = sp.series(sp.log(N_int / sp.sqrt(f_int)), eps, 0, 2).removeO()

    Phi_inner = -eps * M * r**2 / R**3
    Phi_outer = -eps * sp.Rational(3, 2) * M * (R**2 - r**2) / R**3
    Phi_tot = Phi_inner + Phi_outer
    star_ok = (
        sp.simplify(ln_tilt_1 - Phi_inner) == 0
        and sp.simplify(ln_F_1 - Phi_outer) == 0
        and sp.simplify(ln_N_1 - Phi_tot) == 0
    )

    check(
        "P2 [exact] Least slip = Hamilton's principle (vacuum Flamm + uniform-star inner/outer split)",
        flamm_ok and ham_ok and el_ok and star_ok,
        f"dtau/dt = {series_dtau}; ln N = {sp.simplify(ln_N_1)}",
    )


def run_p3() -> None:
    c = sp.symbols("c1:5", real=True)
    d = sp.symbols("d1:5", real=True)
    R1, R2 = sp.symbols("R1 R2", positive=True)

    def embed(cv, Rv):
        cc = sum(x**2 for x in cv)
        return [x / Rv for x in list(cv) + [(1 - cc + Rv**2) / 2, (1 + cc - Rv**2) / 2]]

    def ip(A, B):
        return sum(A[i] * B[i] for i in range(5)) - A[5] * B[5]

    S1 = embed(c, R1)
    S2 = embed(d, R2)
    norm_ok = sp.simplify(ip(S1, S1) - 1) == 0
    inv_dist = (R1**2 + R2**2 - sum((c[i] - d[i])**2 for i in range(4))) / (2 * R1 * R2)
    pair_ok = sp.simplify(ip(S1, S2) - inv_dist) == 0

    t = sp.symbols("t", real=True)
    cf = [sp.Function(f"c{i}")(t) for i in range(4)]
    Rf = sp.Function("R")(t)
    St = embed(cf, Rf)
    dSt = [sp.diff(x, t) for x in St]
    metric_want = (sum(sp.diff(x, t)**2 for x in cf) - sp.diff(Rf, t)**2) / Rf**2
    metric_ok = sp.simplify(ip(dSt, dSt) - metric_want) == 0

    # Concentric history R = exp(s), c = 0: unit timelike speed (<S',S'> = -1) and dS_5 geodesic S'' - S = 0
    s = sp.symbols("s", real=True)
    Sc = embed([sp.Integer(0)] * 4, sp.exp(s))
    dSc = [sp.diff(x, s) for x in Sc]
    ddSc = [sp.diff(x, s, 2) for x in Sc]
    geo_ok = (
        sp.simplify(ip(dSc, dSc) + 1) == 0
        and all(sp.simplify(ddSc[i] - Sc[i]) == 0 for i in range(6))
    )

    check(
        "P3 [exact] dS_5 subset R^{5,1}: <S,S>=1, <S1,S2>=cosh(Delta_tau), metric=(|dc|^2-dR^2)/R^2, concentric geodesic",
        norm_ok and pair_ok and metric_ok and geo_ok,
    )


def I_concentric(dtau: float, nmax: int = 5000) -> float:
    ns = np.arange(1, nmax, dtype=float)
    return float(-0.5 * np.sum(ns**2 * np.log1p(-np.exp(-2.0 * ns * dtau))))


def hL(L: int, j: int) -> float:
    lam = j + 1
    return float(
        math.pi
        * (2.0 ** (1 - 2 * lam))
        * math.exp(gammaln(L + 2 * lam) - gammaln(L + 1))
        / ((L + lam) * (gamma(lam) ** 2))
    )


def MI_displaced(a: float, b: float, d: float, lmax: int = 45, sig: float = 9.0 / 4.0) -> float:
    tot = 0.0
    for j in range(lmax + 1):
        ls = list(range(j, lmax + 1))
        N_norm = {l: hL(l - j, j) ** -0.5 for l in ls}
        c_step = {l: (N_norm[l] / N_norm[l - 1]) * (l + j + 1) for l in ls if l - 1 >= j}
        R_mat = np.zeros((len(ls), len(ls)))
        for ii, lp in enumerate(ls):
            for jj, l in enumerate(ls):
                if lp > l:
                    continue
                k = l - lp
                prod = 1.0
                for step in range(k):
                    prod *= c_step[l - step]
                cov = (d**k / math.factorial(k)) * prod * (a**lp) / (2.0 * sig * (l + 1) * (b ** (l + 2)))
                R_mat[ii, jj] = cov / math.sqrt(
                    (1.0 / (2.0 * sig * (lp + 1) * a * a)) * (1.0 / (2.0 * sig * (l + 1) * b * b))
                )
        sign, logdet = np.linalg.slogdet(np.eye(len(ls)) - R_mat @ R_mat.T)
        if sign <= 0:
            return float("nan")
        tot += (2 * j + 1) * (-0.5 * logdet)
    return float(tot)


def run_p4() -> None:
    # (a) Limit-point inversion makes any nested pair concentric with ln(ratio) = Delta_tau
    rng = np.random.default_rng(3080)

    def invert(x, center):
        v = x - center
        return center + v / np.dot(v, v)

    def fit_sphere(P):
        A = np.c_[2.0 * P, np.ones(len(P))]
        y = np.sum(P**2, axis=1)
        sol = np.linalg.lstsq(A, y, rcond=None)[0]
        cen = sol[:4]
        rad = math.sqrt(float(sol[4] + cen @ cen))
        err = float(np.max(np.abs(np.linalg.norm(P - cen, axis=1) - rad)))
        return cen, rad, err

    inv_ok = True
    max_inv_err = 0.0
    for a, b, d in ((1.0, 2.5, 0.6), (1.0, 2.0, 0.5), (1.0, 3.0, 1.2)):
        t0 = (d * d + b * b - a * a) / (2.0 * d)
        rho = math.sqrt(t0 * t0 - b * b)
        L_pt = np.array([0.0, 0.0, 0.0, t0 - rho if abs(t0 - rho) < b else t0 + rho])
        u_in = rng.normal(size=(40, 4))
        u_in /= np.linalg.norm(u_in, axis=1, keepdims=True)
        u_out = rng.normal(size=(40, 4))
        u_out /= np.linalg.norm(u_out, axis=1, keepdims=True)
        pts_in = np.array([0.0, 0.0, 0.0, d]) + a * u_in
        pts_out = b * u_out
        im_in = np.array([invert(p, L_pt) for p in pts_in])
        im_out = np.array([invert(p, L_pt) for p in pts_out])
        ci, ri, ei = fit_sphere(im_in)
        co, ro, eo = fit_sphere(im_out)
        ratio = max(ri, ro) / min(ri, ro)
        dtau = math.acosh((a * a + b * b - d * d) / (2.0 * a * b))
        err = max(float(np.linalg.norm(ci - co)), ei, eo, abs(math.log(ratio) - dtau))
        max_inv_err = max(max_inv_err, err)
        inv_ok &= err < 1e-10

    # (b) Direct finite-displacement solid-harmonic mutual information == I_concentric(Delta_tau)
    mi_ok = True
    max_mi_err = 0.0
    for a, b, d in ((1.0, 2.5, 0.0), (1.0, 2.5, 0.6), (1.0, 2.0, 0.5), (1.0, 3.0, 1.2)):
        dtau = math.acosh((a * a + b * b - d * d) / (2.0 * a * b))
        direct = MI_displaced(a, b, d)
        mobius = I_concentric(dtau)
        err = abs(direct - mobius)
        max_mi_err = max(max_mi_err, err)
        mi_ok &= err < 1e-10

    # (c) Quadratic placement coefficient: exact match on n >= 1, strictly positive on shape band n >= 3
    ns = np.arange(1, 200, dtype=float)
    nb = ns[ns >= 3]
    quad_ok = True
    for a, b in ((1.0, 2.0), (1.0, 1.5), (2.0, 5.0)):
        u = math.log(b / a)
        r = a / b
        with np.errstate(over="ignore"):
            pred = float(np.sum(ns**3 / np.expm1(2.0 * ns * u)) / (2.0 * a * b * math.sinh(u)))
            exact_sum = float(
                np.sum(0.5 * ns**2 * (ns + 1) ** 2 * r ** (2 * ns) / ((1.0 - r ** (2 * ns)) * (1.0 - r ** (2 * ns + 2))))
                / (2.0 * b * b)
            )
            pred3 = float(np.sum(nb**3 / np.expm1(2.0 * nb * u)) / (2.0 * a * b * math.sinh(u)))
            exact3 = float(
                np.sum(0.5 * nb**2 * (nb + 1) ** 2 * r ** (2 * nb) / ((1.0 - r ** (2 * nb)) * (1.0 - r ** (2 * nb + 2))))
                / (2.0 * b * b)
            )
        quad_ok &= abs(exact_sum / pred - 1.0) < 1e-12 and exact3 > 0.0 and abs(exact3 / pred3 - 1.0) > 0.05

    # (d) Symbolic four-way optimality at Vdot = 0: max dS_5 proper time & min I(Delta_tau) -> max S_joint
    ad, aa = sp.symbols("adot a", positive=True)
    Vd = sp.symbols("Vdot", real=True)
    L_ds5 = sp.sqrt(ad**2 - Vd**2) / aa
    ds5_max_ok = (
        sp.simplify(sp.diff(L_ds5, Vd).subs(Vd, 0)) == 0
        and sp.simplify(sp.diff(L_ds5, Vd, 2).subs(Vd, 0)) < 0
    )
    # Single-mode I_n(u) = -1/2 n^2 ln(1 - e^{-2nu}) has dI_n/du = -n^3 / (e^{2nu} - 1) < 0
    u_s, n_s = sp.symbols("u_s n_s", positive=True)
    dI_du = sp.simplify(sp.diff(-sp.Rational(1, 2) * n_s**2 * sp.log(1 - sp.exp(-2 * n_s * u_s)), u_s))
    mono_ok = sp.simplify(dI_du + n_s**3 / (sp.exp(2 * n_s * u_s) - 1)) == 0

    check(
        "P4 [exact+numeric] Four-way equivalence: limit-point inversion, finite-d MI(Delta_tau), shape-band min, max S_joint",
        inv_ok and mi_ok and quad_ok and ds5_max_ok and mono_ok,
        f"max_inv_err={max_inv_err:.2e}, max_MI_err={max_mi_err:.2e}",
    )


def run_p5() -> None:
    th, chi = sp.symbols("theta chi", real=True)
    x = sp.cos(th)

    # (a) SO(3,1) boost K_z on supertranslation functions f(cos(theta)):
    #     [K_z, T(f)] = T( -sin(th) f'(th) + cos(th) f(th) )
    def Kz_act(f_expr):
        return sp.simplify(-sp.sin(th) * sp.diff(f_expr, th) + sp.cos(th) * f_expr)

    P0 = sp.Integer(1)
    P1 = x
    P2 = sp.Rational(1, 2) * (3 * x**2 - 1)
    P3 = sp.Rational(1, 2) * (5 * x**3 - 3 * x)
    boost_ok = (
        sp.simplify(Kz_act(P0) - P1) == 0
        and sp.simplify(Kz_act(P1) - P0) == 0
        and sp.simplify(Kz_act(P2) - (sp.Rational(8, 5) * P1 - sp.Rational(3, 5) * P3)) == 0
    )

    # (b) S^2 traceless Hessian T_{AB}[f] for axisymmetric f(th) = P_l(cos(th)):
    #     On unit S^2 (g_{th,th} = 1, g_{ph,ph} = sin^2(th), Gamma^th_{ph,ph} = -sin th cos th, Gamma^ph_{th,ph} = cot th):
    #     nabla_th nabla_th f = f'', nabla_ph nabla_ph f = sin(th) cos(th) f'
    #     Laplacian Delta f = f'' + cot(th) f'
    #     T_{th,th} = 1/2 (f'' - cot(th) f'), T_{ph,ph} = -sin^2(th) T_{th,th}, T_{th,ph} = 0
    #     Double divergence D^A D^B T_{AB} for diagonal axisymmetric traceless T (with t = T_{th,th}):
    #     D^B T_{th,B} = t' + 2 cot(th) t; D^A D^B T_{AB} = (1/sin(th)) d/dth [ sin(th) (t' + 2 cot(th) t) ]
    s2_ok = True
    for ell in range(5):
        Pl = sp.legendre(ell, x)
        t_comp = sp.simplify(sp.Rational(1, 2) * (sp.diff(Pl, th, 2) - sp.cot(th) * sp.diff(Pl, th)))
        div1 = sp.simplify(sp.diff(t_comp, th) + 2 * sp.cot(th) * t_comp)
        div2 = sp.simplify(sp.diff(sp.sin(th) * div1, th) / sp.sin(th))
        eig = sp.Rational(1, 2) * ell * (ell + 1) * (ell - 1) * (ell + 2)
        s2_ok &= sp.simplify(div2 - eig * Pl) == 0
        if ell <= 1:
            s2_ok &= sp.simplify(t_comp) == 0
        if ell == 2:
            s2_ok &= sp.simplify(t_comp - sp.Rational(3, 2) * sp.sin(th)**2) == 0

    # (c) S^3 Obata trace-free Hessian mathring{L}_{ij}[f] = nabla_i nabla_j f - (1/3) (Delta f) g_{ij}
    #     on unit S^3 (ds^2 = dchi^2 + sin^2(chi) dOmega^2) for zonal harmonics f_n(chi) = U_{n-1}(cos chi) = sin(n chi)/sin(chi):
    #     nabla_chi nabla_chi f = f'', nabla_th nabla_th f = sin(chi) cos(chi) f'
    #     Delta f = f'' + 2 cot(chi) f' = -(n^2 - 1) f
    #     L_{chi,chi} = (2/3) (f'' - cot(chi) f'), L_{th,th}/sin^2(chi) = L_{ph,ph}/(sin^2(chi) sin^2(th)) = -(1/2) L_{chi,chi}
    #     Pointwise |mathring{L}|^2 = (3/2) L_{chi,chi}^2
    obata_ok = True
    for n in range(1, 6):
        fn = sp.chebyshevu(n - 1, sp.cos(chi))
        L_cc = sp.simplify(sp.Rational(2, 3) * (sp.diff(fn, chi, 2) - sp.cot(chi) * sp.diff(fn, chi)))
        if n in (1, 2):
            obata_ok &= sp.simplify(L_cc) == 0
        num = sp.simplify(sp.integrate(sp.Rational(3, 2) * L_cc**2 * sp.sin(chi)**2, (chi, 0, sp.pi)))
        den = sp.simplify(sp.integrate(fn**2 * sp.sin(chi)**2, (chi, 0, sp.pi)))
        want_ratio = sp.Rational(2, 3) * (n**2 - 1) * (n**2 - 4)
        obata_ok &= sp.simplify(num / den - want_ratio) == 0

    check(
        "P5 [exact] BMS from placement: SO(3,1) l<=1 ideal, S^2 Bondi shear, S^3 Obata norm (2/3)(n^2-1)(n^2-4)",
        boost_ok and s2_ok and obata_ok,
    )


def run_p6() -> None:
    d1, d2, n = sp.symbols("d1 d2 n", positive=True)
    r1 = sp.exp(-n * d1)
    r2 = sp.exp(-n * d2)
    r13 = r1 * r2

    # Normalized 3-leaf correlation matrix for u_1 < u_2 < u_3
    Sigma = sp.Matrix([
        [1, r1, r13],
        [r1, 1, r2],
        [r13, r2, 1],
    ])
    # Conditional covariance of (1, 3) given 2: Sigma_{(1,3)|2} = Sigma_{13} - Sigma_{13,2} Sigma_{22}^{-1} Sigma_{2,13}
    S_outer = sp.Matrix([[1, r13], [r13, 1]])
    v_mid = sp.Matrix([r1, r2])
    S_outer_cond = sp.simplify(S_outer - v_mid * v_mid.T)
    markov_ok = sp.simplify(S_outer_cond[0, 1]) == 0 and sp.simplify(S_outer_cond[1, 0]) == 0

    # Conditional variance of middle leaf 2 given outer leaves (1, 3)
    var_mid_cond = sp.simplify(1 - (v_mid.T * S_outer.inv() * v_mid)[0, 0])
    want_mid = 2 * sp.sinh(n * d1) * sp.sinh(n * d2) / sp.sinh(n * (d1 + d2))
    mid_ok = sp.simplify((var_mid_cond - want_mid).rewrite(sp.exp)) == 0

    check(
        "P6 [exact] Markov stack: Sigma_{13|2} = 0 (I(A;C|B) = 0) and middle cond. var = 2 sinh(n d1) sinh(n d2)/sinh(n(d1+d2))",
        markov_ok and mid_ok,
    )


def run_controls() -> None:
    # C1: Superluminal restacking Vdot = 2 adot
    ad, a = sp.symbols("adot a", positive=True)
    Vd_super = 2 * ad
    # dS_5 tangent squared (|Vdot|^2 - adot^2)/a^2 = +3 adot^2 / a^2 > 0 (spacelike)
    ds5_norm_sq = sp.simplify((Vd_super**2 - ad**2) / a**2)
    outward_at_pole = sp.simplify(ad - Vd_super * sp.cos(0))
    K_ratio = sp.simplify((ad**2 + Vd_super**2) / ad**2)
    c1_ok = (
        sp.simplify(ds5_norm_sq - 3 * ad**2 / a**2) == 0
        and outward_at_pole == -ad
        and K_ratio == 5
    )
    check(
        "C1 [control] Superluminal Vdot = 2 adot is spacelike in dS_5 (+3 adot^2/a^2), reverses pole advance, 5x slip",
        c1_ok,
    )

    # C2: l = 2 (n = 3) non-placement deformation has nonzero Bondi shear and Obata norm 80/3
    th, chi = sp.symbols("theta chi", real=True)
    P2 = sp.legendre(2, sp.cos(th))
    t2 = sp.simplify(sp.Rational(1, 2) * (sp.diff(P2, th, 2) - sp.cot(th) * sp.diff(P2, th)))
    eig2 = sp.Rational(1, 2) * 2 * 3 * 1 * 4
    f3 = sp.chebyshevu(2, sp.cos(chi))
    L_cc3 = sp.simplify(sp.Rational(2, 3) * (sp.diff(f3, chi, 2) - sp.cot(chi) * sp.diff(f3, chi)))
    ratio3 = sp.simplify(
        sp.integrate(sp.Rational(3, 2) * L_cc3**2 * sp.sin(chi)**2, (chi, 0, sp.pi))
        / sp.integrate(f3**2 * sp.sin(chi)**2, (chi, 0, sp.pi))
    )
    c2_ok = (
        sp.simplify(t2.subs(th, sp.pi / 2) - sp.Rational(3, 2)) == 0
        and eig2 == 12
        and ratio3 == sp.Rational(80, 3)
    )
    check(
        "C2 [control] l = 2 (n = 3) shear is non-placement: T_{th,th}[P_2](pi/2) = 3/2, eig = 12, Obata norm = 80/3",
        c2_ok,
    )

    # C3: Displacing (d > 0) lowers Delta_tau and raises I; non-Markovian kernel e^{-n du^2} has I(A;C|B) > 0
    a_v, b_v = 1.0, 2.5
    dt0 = math.log(b_v / a_v)
    I0 = I_concentric(dt0)
    disp_ok = True
    for d_v in (0.3, 0.7, 1.1):
        dt = math.acosh((a_v**2 + b_v**2 - d_v**2) / (2.0 * a_v * b_v))
        Iv = I_concentric(dt)
        disp_ok &= dt < dt0 and Iv > I0

    # Non-Markovian Gaussian correlation r(du) = exp(-du^2) at d1 = d2 = 1/2
    r1_nm = math.exp(-0.25)
    r2_nm = math.exp(-0.25)
    r13_nm = math.exp(-1.0)
    cov_13_cond = r13_nm - r1_nm * r2_nm
    var_1_cond = 1.0 - r1_nm**2
    var_3_cond = 1.0 - r2_nm**2
    rho_cond = cov_13_cond / math.sqrt(var_1_cond * var_3_cond)
    I_cond_nm = -0.5 * math.log(1.0 - rho_cond**2)
    c3_ok = disp_ok and abs(cov_13_cond) > 0.1 and I_cond_nm > 0.05
    check(
        "C3 [control] Displaced d > 0 lowers Delta_tau and raises I; non-Markovian kernel e^{-du^2} has I(A;C|B) > 0",
        c3_ok,
        f"I_cond_non_markov={I_cond_nm:.6f}",
    )


if __name__ == "__main__":
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    run_p6()
    run_controls()
    print()
    if FAILURES:
        print(f"test_3080: FAILED ({len(FAILURES)}): {', '.join(FAILURES)}")
        sys.exit(1)
    print("test_3080: ALL 9 CHECKS PASSED")
    sys.exit(0)
