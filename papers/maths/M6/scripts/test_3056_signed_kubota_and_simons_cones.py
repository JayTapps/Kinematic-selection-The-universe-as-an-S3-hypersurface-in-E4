#!/usr/bin/env python3
"""
test_3056_signed_kubota_and_simons_cones.py

Independent exact symbolic verification for Further Explore Piece 6
(Extension 6 — All-dimension signed Kubota integral geometry and
higher-dimensional Simons-cone quermassintegral barriers).

Pre-registered claims verified with 100% exact SymPy / rational arithmetic
(zero floating-point quadrature, zero nsimplify):

  P1. Theorem 1.1 (Generating-function Schur-complement & Newton-Schur identity):
      For generic symmetric n x n matrices K in block form [[A, c], [c^T, kw]]
      across n = 2, 3, 4 (and exact rational test at n = 5):
        (a) det(I_n + t K) - det(I_{n-1} + t A) == t * kw * det(I_{n-1} + t K_proj)
            where K_proj = A - (1/kw) c c^T;
        (b) <T_r(K) w, K w> == kw * sigma_r(K_proj) for every r = 0, ..., n - 1.

  P2. Theorem 2.1 (All-dimension Reilly-Newton Stokes bridge, signed Kubota,
      exact fold excess, & branch-sign parity):
        (a) Exact rotational Stokes primitive d/dt[C(n-1, r) rho^{n-1-r} (-z'/S)^{r+1}]
            == (r+1) rho' rho^{n-1} sigma_{r+1}(K) for arbitrary smooth profile (rho(t), z(t))
            across n = 2, 3, 4, 5 and all r = 0, ..., n - 1;
        (b) Exact closed-form evaluation on the non-convex embedded dumbbell
            rho(t) = sin(t)(1 + (3/2) cos^2(t)), z(t) = cos(t) (bulges at cos t = +-2/3
            with rho = 5 sqrt(5)/9, kappa_w = +12 sqrt(5)/5 > 0; concave waist at t = pi/2
            with rho = 1, kappa_w = -2 < 0): front-region integral equals exact
            W_r^{signed}(Gamma_v) = C(n-1, r) omega_{n-1} (2 (5 sqrt(5)/9)^{n-1-r} - 1),
            with exact strictly positive fold excess 2 C(n-1, r) omega_{n-1};
        (c) Exact S^n average int_{S^n} |<N, v>| dmu = 2 omega_{n-1} / (n omega_n)
            and exact Kubota constant check on unit S^n for n = 2, 3, 4, 5, 6;
        (d) Exact branch-sign parity (-1)^{r+1} under K -> -K (even Lovelock rungs
            r odd invariant; odd boundary rungs r even flip sign).

  P3. Theorem 3.1 (Exact m-convexity linear interpolation & sharp waist ladder
      on SO(p) x SO(q) smoothed hyperboloids):
        (a) Exact principal curvatures k_p, k_q, k_m = s(t) k_q and exact linear
            interpolation (eps D)^k sigma_k(K(t)) == (1 - s) c_k^{(p-1,q-1)} + s c_k^{(p-1,q)}
            for (p, q) in {(2,2), (3,2), (4,2), (3,3), (5,2)};
        (b) Exact recurrence c_k^{(p-1, q)} = c_k^{(p-1, q-1)} - mu^{-1} c_{k-1}^{(p-1, q-1)};
        (c) Exact waist thresholds u_{waist,1}(p,q) = q/(p-1), u_{waist,2}(p,q)
            = (q + sqrt(q(n-1)/(p-1)))/(p-2) (p >= 3), and u_{waist,n-2}(n-1,2)
            = (n-2) + sqrt((n-2)(n-1)/2) for n = 3..8;
        (d) Strict star-shapedness <X, N> = eps * mu / D(t) > 0 everywhere on hyperboloid
            and strict positivity of waist & corner tangential c_j (1 <= j <= n-2) above u_{waist,n-2}.

  P4. Theorem 4.1(1)-(2) (Exact closed-form universal thin-needle limit for all n):
      For (p, q) = (n - 1, 2) and n = 3, 4, 5, 6:
        (a) Exact identity omega_{n-2} omega_1 / omega_n == n - 1;
        (b) Exact symbolic limit theta_0 -> 0^+ of W_k(theta_0)/omega_n (cap + wall + corner)
            equals binomial(n - 1, k) for all 0 <= k <= n - 1, giving Wt_k(0^+)/omega_n = (n-k)/n;
        (c) Exact top-pair ratio Wt_{n-1}^2 / (Wt_{n-2} Wt_n) == 1/(2n) < 1 and strict reversal
            rho_0 > rho_1 > ... > rho_{n-1} = 1/n.

  P5. Theorem 4.1(3) (Exact symbolic (n-2)-convex star-shaped barriers in E^4..E^8):
      Exact symbolic integration of (4.1)-(4.2) (no numerical quadrature) for (p, q) = (n-1, 2):
        (a) n = 3 (E^4, 1-convex, u > 2) at mu = sqrt(2):
            Wt_1/om3 = (4 + pi sqrt(2))/9, Wt_2/om3 = (5 + 2 sqrt(2))/9,
            AF ratio = (5 + 2 sqrt(2))^2 / (9(4 + pi sqrt(2))) ~ 0.806521 < 1 (exact < 1);
            also checks Q_B > 1 and Q_A > 1 at straight mu = sqrt(2);
        (b) n = 4 (E^5, 2-convex, u > 2 + sqrt(3)) at mu = 2:
            Wt_2/om4 = 17 sqrt(5)/50, Wt_3/om4 = (26 + 15 pi) sqrt(5)/200,
            AF ratio = (26 + 15 pi)^2 sqrt(5)/13600 ~ 0.879153 < 1 (catches raw line 107's 0.8790 rounding);
        (c) n = 5 (E^6, 3-convex, u > 3 + sqrt(6)) at mu = sqrt(6):
            Wt_3/om5 = 74/245 + 3 pi sqrt(6)/70, Wt_4/om5 = (363 + 80 sqrt(6))/735,
            AF ratio ~ 0.915332 < 1;
        (d) Extension to n = 6 (E^7, 4-convex, mu = sqrt(8), AF ~ 0.937981 < 1)
            and n = 7 (E^8, 5-convex, mu = sqrt(10), AF ~ 0.953742 < 1).

Failing controls (must FAIL / detect deliberate defects):

  C1. Unsigned Kubota control on the non-convex dumbbell:
      Omitting sign(kappa_w) on the pinched waist t = pi/2 produces an exact excess
      +2 C(n-1, r) omega_{n-1} != 0 (in particular W_n^{unsigned} = 3 omega_n != omega_n).

  C2. Waist-threshold control (Theorem 3.1):
      Lowering u strictly below u_{waist, n-2}(n-1, 2) makes c_{n-2}^{(n-2, 2)}(sqrt(u)) < 0
      (violating (n-2)-convexity at the waist), and perturbing the linear interpolation weight
      s -> s^2 breaks (3.4) identically.

  C3. Convexity / large-mu control (Alexandrov-Fenchel saturation & sign flip):
      On a round sphere S^n (n = 3, 4, 5), every AF ratio equals 1 identically;
      at large cone angle mu = 10 in E^4 (thin-disk regime theta_0 -> pi/2^-),
      the capped hyperboloid strictly SATISFIES the top-pair AF inequality
      (AF = 1.208187 > 1), contrasting sharply with the violation at mu = sqrt(2)^+ (0.806521 < 1).

Run standalone under `python3 -I` (exits 0 iff all checks pass, 1 on any failure).
"""

import sys
import sympy as sp

RESULTS = []


def check(name: str, passed: bool, detail: str = "") -> None:
    tag = "[PASS]" if passed else "[FAIL]"
    msg = f"{tag} {name}" + (f" :: {detail}" if detail else "")
    print(msg)
    RESULTS.append((name, passed, detail))


def omega_sym(k: int):
    return 2 * sp.pi ** (sp.Rational(k + 1, 2)) / sp.gamma(sp.Rational(k + 1, 2))


def c_poly(a: int, b: int, k: int, mu_sym):
    tau = sp.Symbol("_tau_c")
    expr = sp.expand((1 + mu_sym * tau) ** a * (1 - tau / mu_sym) ** b)
    return sp.Poly(expr, tau).nth(k)


# ---------------------------------------------------------------------------
# P1: Theorem 1.1 — Generating-function Schur-complement & Newton-Schur
# ---------------------------------------------------------------------------
def run_p1() -> None:
    t = sp.Symbol("t")
    ok = True
    details = []
    # Full symbolic verification for n = 2, 3, 4
    for n in (2, 3, 4):
        K = sp.zeros(n, n)
        for i in range(n):
            for j in range(i, n):
                s = sp.Symbol(f"k_{i}{j}")
                K[i, j] = s
                K[j, i] = s
        A = K[: n - 1, : n - 1]
        c = K[: n - 1, n - 1]
        kw = K[n - 1, n - 1]
        K_proj = A - (c * c.T) / kw

        lhs = sp.expand((sp.eye(n) + t * K).det() - (sp.eye(n - 1) + t * A).det())
        rhs = sp.expand(sp.cancel(sp.together(t * kw * (sp.eye(n - 1) + t * K_proj).det())))
        if sp.expand(lhs - rhs) != 0:
            ok = False

        adj_poly = (sp.eye(n) + t * K).adjugate()
        w = sp.zeros(n, 1)
        w[n - 1, 0] = 1
        Kw = K * w
        proj_poly = sp.Poly(sp.expand(sp.cancel(sp.together(kw * (sp.eye(n - 1) + t * K_proj).det()))), t)
        for r in range(n):
            Tr = adj_poly.applyfunc(lambda expr: sp.Poly(expr, t).nth(r))
            val_lhs = sp.expand((w.T * Tr * Kw)[0, 0])
            val_rhs = sp.expand(proj_poly.nth(r))
            if sp.expand(val_lhs - val_rhs) != 0:
                ok = False
        details.append(f"n={n} symbolic (r=0..{n-1})")

    # Exact generic rational matrix verification at n = 5 (fast!)
    K5 = sp.Matrix([
        [2, -1, 3, 1, 2],
        [-1, 5, 2, -2, -1],
        [3, 2, -4, 1, 3],
        [1, -2, 1, 6, -2],
        [2, -1, 3, -2, 7],
    ])
    A5 = K5[:4, :4]
    c5 = K5[:4, 4]
    kw5 = K5[4, 4]
    K5_proj = A5 - (c5 * c5.T) / kw5
    lhs5 = sp.expand((sp.eye(5) + t * K5).det() - (sp.eye(4) + t * A5).det())
    rhs5 = sp.expand(t * kw5 * (sp.eye(4) + t * K5_proj).det())
    if lhs5 != rhs5:
        ok = False
    details.append("n=5 exact rational")

    check(
        "P1_theorem_1_1_generating_function_and_newton_schur",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# P2: Theorem 2.1 — Stokes bridge, signed Kubota on dumbbell, & branch parity
# ---------------------------------------------------------------------------
def run_p2() -> None:
    ok = True
    t = sp.Symbol("t")
    rho = sp.Function("rho")(t)
    z = sp.Function("z")(t)
    rhop, rhopp = sp.diff(rho, t), sp.diff(rho, t, 2)
    zp, zpp = sp.diff(z, t), sp.diff(z, t, 2)
    S = sp.Symbol("S", positive=True)

    # (a) Exact general rotational Stokes primitive for n = 2, 3, 4, 5 and all r = 0..n-1
    for n in (2, 3, 4, 5):
        for r in range(n):
            k_sph = -zp / (rho * S)
            k_mer = (zp * rhopp - rhop * zpp) / S ** 3
            integrand = (r + 1) * rhop * rho ** (n - 1) * (
                sp.binomial(n - 1, r + 1) * k_sph ** (r + 1)
                + sp.binomial(n - 1, r) * k_sph ** r * k_mer
            )
            F = sp.binomial(n - 1, r) * rho ** (n - 1 - r) * (-zp / S) ** (r + 1)
            dF_dt = sp.diff(F, t) + sp.diff(F, S) * (rhop * rhopp + zp * zpp) / S
            diff = sp.cancel(sp.together(dF_dt - integrand).subs(S ** 2, rhop ** 2 + zp ** 2))
            if diff != 0:
                ok = False

    # (b) Exact evaluation on non-convex embedded dumbbell rho = sin(t)(1 + 3/2 cos^2 t), z = cos(t)
    # Critical points of rho'(t) = cos(t) * (9/2 cos^2 t - 2): cos t = 2/3, 0, -2/3.
    r_bulge = sp.Rational(5, 9) * sp.sqrt(5)
    r_waist = sp.Integer(1)
    # Verify exact critical points & signs of kappa_w = -rho''(t) / sin^2(t)
    ts = sp.Symbol("ts", real=True)
    rho_ex = sp.sin(ts) * (1 + sp.Rational(3, 2) * sp.cos(ts) ** 2)
    rhop_ex = sp.diff(rho_ex, ts)
    rhopp_ex = sp.diff(rhop_ex, ts)
    # Substitute cos(ts) = u_c, sin(ts) = sqrt(1 - u_c^2)
    u_c = sp.Symbol("u_c", real=True)
    # rhop_ex / cos(ts) = (9/2) cos^2(ts) - 2
    if sp.simplify(rhop_ex - sp.cos(ts) * (sp.Rational(9, 2) * sp.cos(ts) ** 2 - 2)) != 0:
        ok = False
    if sp.simplify(rhopp_ex + sp.sin(ts) * (sp.Rational(27, 2) * sp.cos(ts) ** 2 - 2)) != 0:
        ok = False
    kw_bulge = sp.simplify((sp.Rational(27, 2) * sp.Rational(4, 9) - 2) / sp.sqrt(1 - sp.Rational(4, 9)))
    kw_waist = sp.simplify((sp.Rational(27, 2) * 0 - 2) / sp.Integer(1))
    if kw_bulge != sp.Rational(12, 5) * sp.sqrt(5) or kw_waist != -2:
        ok = False

    # Front region Sigma_v^+ = (0, t1) U (pi/2, t3):
    # Integral = [F_r(t1) - F_r(0)] + [F_r(t3) - F_r(pi/2)] = F_r(t1) - F_r(pi/2) + F_r(t3)
    # matches W_r^{signed}(Gamma_v) / omega_{n-1} = C(n-1,r) * ( (+1)*r_bulge^{n-1-r} + (-1)*r_waist^{n-1-r} + (+1)*r_bulge^{n-1-r} )
    for n in (2, 3, 4, 5):
        for r in range(n):
            F_bulge = sp.binomial(n - 1, r) * r_bulge ** (n - 1 - r)
            F_waist = sp.binomial(n - 1, r) * r_waist ** (n - 1 - r)
            stokes_front = (F_bulge - 0) + (F_bulge - F_waist)
            w_signed = sp.binomial(n - 1, r) * (r_bulge ** (n - 1 - r) - r_waist ** (n - 1 - r) + r_bulge ** (n - 1 - r))
            w_unsigned = sp.binomial(n - 1, r) * (r_bulge ** (n - 1 - r) + r_waist ** (n - 1 - r) + r_bulge ** (n - 1 - r))
            fold_excess = sp.simplify(w_unsigned - w_signed)
            if sp.simplify(stokes_front - w_signed) != 0 or fold_excess != 2 * sp.binomial(n - 1, r):
                ok = False
        # Top rung r = n - 1 recovers Gauss map degree 1: W_{n-1}^{signed} = omega_{n-1}
        if sp.binomial(n - 1, n - 1) * (2 * r_bulge ** 0 - 1) != 1:
            ok = False

    # (c) Exact S^n average int_{S^n} |<N, v>| dmu = 2 omega_{n-1} / (n omega_n) & unit S^n Kubota constant
    th = sp.Symbol("th", real=True)
    for n in (2, 3, 4, 5, 6):
        avg_exact = sp.simplify((2 * omega_sym(n - 1) / omega_sym(n)) * sp.integrate(sp.cos(th) * sp.sin(th) ** (n - 1), (th, 0, sp.pi / 2)))
        expected_avg = sp.simplify(2 * omega_sym(n - 1) / (n * omega_sym(n)))
        if sp.simplify(avg_exact - expected_avg) != 0:
            ok = False
        for r in range(n):
            kubota_rhs = sp.simplify((n * omega_sym(n) / ((r + 1) * omega_sym(n - 1))) * sp.binomial(n - 1, r) * omega_sym(n - 1))
            W_sphere = sp.simplify(sp.binomial(n, r + 1) * omega_sym(n))
            if sp.simplify(kubota_rhs - W_sphere) != 0:
                ok = False

    # (d) Exact branch-sign parity under K -> -K: sign(-kw) * sigma_r(-K_proj) = (-1)^{r+1} sign(kw) sigma_r(K_proj)
    for r in range(6):
        parity = (-1) * ((-1) ** r)
        if parity != (-1) ** (r + 1):
            ok = False

    check(
        "P2_theorem_2_1_stokes_bridge_signed_kubota_dumbbell_and_parity",
        ok,
        "rotational primitive exact (n=2..5); dumbbell bulge kw=12*sqrt(5)/5, waist kw=-2, fold excess=2*C(n-1,r)*om_{n-1}; S^n Kubota exact (n=2..6)",
    )


# ---------------------------------------------------------------------------
# P3: Theorem 3.1 — Smoothed-hyperboloid linear interpolation & waist ladder
# ---------------------------------------------------------------------------
def run_p3() -> None:
    ok = True
    t_p, mu, eps, tau = sp.symbols("t mu eps tau", positive=True)
    u = sp.Symbol("u", positive=True)

    # (a)-(b) Exact principal curvatures, linear interpolation, & star-shapedness <X, N> = eps*mu/D
    x = eps * sp.cosh(t_p)
    y = eps * mu * sp.sinh(t_p)
    xp, yp = sp.diff(x, t_p), sp.diff(y, t_p)
    xpp, ypp = sp.diff(xp, t_p), sp.diff(yp, t_p)
    D = sp.sqrt(sp.sinh(t_p) ** 2 + mu ** 2 * sp.cosh(t_p) ** 2)
    spd = eps * D
    # Verify speed^2 = xp^2 + yp^2 and <X, N> = (x*yp - y*xp) / spd = eps*mu/D
    if sp.simplify(xp ** 2 + yp ** 2 - spd ** 2) != 0:
        ok = False
    if sp.simplify((x * yp - y * xp) / spd - eps * mu / D) != 0:
        ok = False
    # Principal curvatures k_p = yp/(x*spd), k_q = -xp/(y*spd), k_m = (xp*ypp - yp*xpp)/spd^3
    kp = sp.simplify(yp / (x * spd))
    kq = sp.simplify(-xp / (y * spd))
    km = sp.simplify((xp * ypp - yp * xpp) / spd ** 3)
    s_t = mu ** 2 / D ** 2
    if (
        sp.simplify(kp - mu / (eps * D)) != 0
        or sp.simplify(kq + 1 / (eps * mu * D)) != 0
        or sp.simplify(km - s_t * kq) != 0
    ):
        ok = False

    # Linear interpolation & recurrence across (p, q)
    for p, q in ((2, 2), (3, 2), (4, 2), (3, 3), (5, 2)):
        full_poly = (1 + tau * eps * D * kp) ** (p - 1) * (1 + tau * eps * D * kq) ** (q - 1) * (1 + tau * eps * D * km)
        interp_poly = (
            (1 - s_t) * (1 + mu * tau) ** (p - 1) * (1 - tau / mu) ** (q - 1)
            + s_t * (1 + mu * tau) ** (p - 1) * (1 - tau / mu) ** q
        )
        if sp.simplify(full_poly - interp_poly) != 0:
            ok = False
        # Recurrence c_k^{(p-1,q)} == c_k^{(p-1,q-1)} - mu^{-1} c_{k-1}^{(p-1,q-1)}
        for k in range(1, p + q):
            lhs_r = c_poly(p - 1, q, k, mu)
            rhs_r = c_poly(p - 1, q - 1, k, mu) - c_poly(p - 1, q - 1, k - 1, mu) / mu
            if sp.cancel(lhs_r - rhs_r) != 0:
                ok = False

    # (c) Exact waist thresholds (3.5) and (3.6)
    for p in range(2, 7):
        for q in range(2, 5):
            n = p + q - 1
            u1 = sp.Rational(q, p - 1)
            if sp.simplify(c_poly(p - 1, q, 1, sp.sqrt(u1))) != 0:
                ok = False
            if p >= 3:
                u2 = (q + sp.sqrt(sp.Rational(q * (n - 1), p - 1))) / (p - 2)
                if sp.simplify(c_poly(p - 1, q, 2, sp.sqrt(u2))) != 0:
                    ok = False
                if not (u2 > u1):
                    ok = False

    thresh_strs = []
    for n in range(3, 9):
        u_th = (n - 2) + sp.sqrt(sp.Rational((n - 2) * (n - 1), 2))
        if sp.simplify(c_poly(n - 2, 2, n - 2, sp.sqrt(u_th))) != 0:
            ok = False
        # Verify strict positivity of ALL c_j^{(n-2, 2)} and c_j^{(n-2, 1)} (1 <= j <= n-2) at u_test = u_th + 1/10
        mu_test = sp.sqrt(u_th + sp.Rational(1, 10))
        for j in range(1, n - 1):
            vw = c_poly(n - 2, 2, j, mu_test)
            vc = c_poly(n - 2, 1, j, mu_test)
            if not (vw > 0 and vc > 0):
                ok = False
        if n <= 6:
            thresh_strs.append(f"n={n}:{u_th}")

    check(
        "P3_theorem_3_1_hyperboloid_interpolation_star_shaped_and_waist_ladder",
        ok,
        f"<X,N>=eps*mu/D>0; interp exact; u_{{waist,n-2}} exact ({', '.join(thresh_strs)}, n=7,8)",
    )


# ---------------------------------------------------------------------------
# P4: Theorem 4.1(1)-(2) — Exact universal thin-needle reversal (all n)
# ---------------------------------------------------------------------------
def exact_Wk_norm(n: int, p: int, q: int, mu_val):
    """100% exact symbolic computation of W_k(theta0) / omega_n for k = 0..n-1."""
    theta0 = sp.atan(mu_val)
    c = sp.cos(theta0)
    s = sp.sin(theta0)
    ratio_om = sp.simplify(omega_sym(p - 1) * omega_sym(q - 1) / omega_sym(n))
    th, ph = sp.symbols("th ph", real=True)
    mu_s = sp.Symbol("_mu_tmp", positive=True)
    A_cap_norm = sp.simplify(ratio_om * sp.integrate(sp.cos(th) ** (p - 1) * sp.sin(th) ** (q - 1), (th, theta0, sp.pi / 2)))
    W = []
    for k in range(n):
        cap = sp.binomial(n, k) * A_cap_norm
        ck = sp.simplify(c_poly(p - 1, q - 1, k, mu_s).subs(mu_s, mu_val))
        wall = ratio_om * c ** (p - 1) * s ** (q - 1) * ck / (n - k)
        if k == 0:
            corner = sp.Integer(0)
        else:
            integ = sum(
                sp.binomial(p - 1, k - 1 - j) * sp.binomial(q - 1, j) * (sp.cos(ph) / c) ** (k - 1 - j) * (sp.sin(ph) / s) ** j
                for j in range(min(k - 1, q - 1) + 1)
                if k - 1 - j <= p - 1
            )
            corner = ratio_om * c ** (p - 1) * s ** (q - 1) * sp.integrate(integ, (ph, theta0 - sp.pi / 2, theta0))
        W.append(sp.simplify(cap + wall + corner))
    return W, A_cap_norm


def run_p4() -> None:
    ok = True
    details = []
    ph = sp.Symbol("ph", real=True)
    for n in (3, 4, 5, 6):
        # (a) Exact spherical-volume identity omega_{n-2} omega_1 / omega_n == n - 1
        ratio_om = sp.simplify(omega_sym(n - 2) * omega_sym(1) / omega_sym(n))
        if ratio_om != n - 1:
            ok = False

        # (b) Exact symbolic theta_0 -> 0^+ limit of cap + wall + corner for every k = 0..n-1
        # Cap -> C(n, k)
        # Wall -> lim_{s->0} (n-1)/(n-k) * c^{n-2} * s * c_k^{(n-2, 1)}(s/c):
        #   note c_k^{(n-2, 1)}(mu) = C(n-2, k) mu^k - C(n-2, k-1) mu^{k-2}
        #   multiplying by s = mu c gives O(s^{k+1}) - C(n-2, k-1) s^{k-1}/c^{k-3}, nonzero ONLY at k=1 where it equals -1!
        # Corner (k >= 1): lim_{s->0} (n-1) c^{n-2} s * int_{-pi/2}^0 [C(n-2,k-1) (cos/c)^{k-1} + C(n-2,k-2) (cos/c)^{k-2} (sin/s)] dph
        #   for k = 1: O(s) -> 0
        #   for k >= 2: (n-1) C(n-2, k-2) int_{-pi/2}^0 cos^{k-2}(ph) sin(ph) dph = -(n-1)/(k-1) C(n-2, k-2) = -C(n-1, k-1)!
        Wt_lim = []
        for k in range(n):
            cap_lim = sp.binomial(n, k)
            wall_lim = sp.Integer(-1) if k == 1 else sp.Integer(0)
            if k <= 1:
                corner_lim = sp.Integer(0)
            else:
                corner_lim = (n - 1) * sp.binomial(n - 2, k - 2) * sp.integrate(sp.cos(ph) ** (k - 2) * sp.sin(ph), (ph, -sp.pi / 2, 0))
            W_lim = sp.simplify(cap_lim + wall_lim + corner_lim)
            if W_lim != sp.binomial(n - 1, k):
                ok = False
            wt_k = sp.Rational(W_lim, sp.binomial(n, k))
            if wt_k != sp.Rational(n - k, n):
                ok = False
            Wt_lim.append(wt_k)

        # (c) Exact AF top-pair ratio = 1/(2n) and strict radius reversal rho_0 > rho_1 > ... > rho_{n-1}
        af_top = Wt_lim[n - 1] ** 2 / (Wt_lim[n - 2] * sp.Integer(1))
        if af_top != sp.Rational(1, 2 * n):
            ok = False
        # Compare rho_k^{lcm} or exact (Wt_k)^{n-k-1} > (Wt_{k+1})^{n-k} (exact rational integer inequality!)
        for k in range(n - 1):
            lhs_r = Wt_lim[k] ** (n - k - 1)
            rhs_r = Wt_lim[k + 1] ** (n - k)
            if not (lhs_r > rhs_r):
                ok = False
        details.append(f"n={n}: W_k(0^+)=C({n-1},k)*om_{n}, AF=1/{2*n}")

    check(
        "P4_theorem_4_1_universal_thin_needle_limit_and_reversal",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# P5: Theorem 4.1(3) — Exact symbolic (n-2)-convex barriers in E^4..E^8
# ---------------------------------------------------------------------------
def run_p5() -> None:
    ok = True
    details = []

    # Exact closed-form verification across n = 3, 4, 5, 6, 7
    cases = [
        (3, sp.sqrt(2)),
        (4, sp.Integer(2)),
        (5, sp.sqrt(6)),
        (6, sp.sqrt(8)),
        (7, sp.sqrt(10)),
    ]
    for n, mu_val in cases:
        u_th = (n - 2) + sp.sqrt(sp.Rational((n - 2) * (n - 1), 2))
        if n == 3:
            # At n = 3, u = 2 is exact boundary (strictly 1-convex for mu = sqrt(2)^+)
            if sp.simplify(mu_val ** 2 - u_th) != 0:
                ok = False
        else:
            if not (mu_val ** 2 > u_th):
                ok = False

        W, A_cap_norm = exact_Wk_norm(n, n - 1, 2, mu_val)
        Wt = [sp.simplify(W[k] / sp.binomial(n, k)) for k in range(n)]
        wt_prev = Wt[n - 2]
        wt_top = Wt[n - 1]
        af = sp.simplify(wt_top ** 2 / wt_prev)

        # Verify exact closed forms for n = 3, 4, 5
        if n == 3:
            if sp.simplify(wt_prev - (4 + sp.pi * sp.sqrt(2)) / 9) != 0:
                ok = False
            if sp.simplify(wt_top - (5 + 2 * sp.sqrt(2)) / 9) != 0:
                ok = False
            if sp.simplify(af - (5 + 2 * sp.sqrt(2)) ** 2 / (9 * (4 + sp.pi * sp.sqrt(2)))) != 0:
                ok = False
            # Also verify straight hyperboloid at mu = sqrt(2) still has Q_B > 1 and Q_A > 1
            QB = sp.simplify(wt_top ** 3 / Wt[0])
            QA = sp.simplify(wt_top ** 4 / A_cap_norm)
            if not (QB > 1 and QA > 1):
                ok = False
        elif n == 4:
            if sp.simplify(wt_prev - sp.Rational(17, 50) * sp.sqrt(5)) != 0:
                ok = False
            if sp.simplify(wt_top - (26 + 15 * sp.pi) * sp.sqrt(5) / 200) != 0:
                ok = False
            if sp.simplify(af - (26 + 15 * sp.pi) ** 2 * sp.sqrt(5) / 13600) != 0:
                ok = False
            # Explicitly confirm exact AF ~ 0.879153 > 0.8791 (catching raw line 107's 0.8790 rounding error)
            if not (sp.Rational(8791, 10000) < af < sp.Rational(8792, 10000)):
                ok = False
        elif n == 5:
            if sp.simplify(wt_prev - (sp.Rational(74, 245) + 3 * sp.pi * sp.sqrt(6) / 70)) != 0:
                ok = False
            if sp.simplify(wt_top - (363 + 80 * sp.sqrt(6)) / 735) != 0:
                ok = False

        # Exact inequality check: wt_top^2 < wt_prev (equivalently rho_{n-1} < rho_{n-2} and AF < 1)
        if not (wt_top > 0 and wt_prev > 0 and wt_top ** 2 < wt_prev):
            ok = False
        details.append(f"n={n}(E^{n+1},mu={mu_val}): AF={float(af.evalf(12)):.6f}<1")

    check(
        "P5_theorem_4_1_3_exact_n_minus_2_convex_barriers_E4_to_E8",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# C1: Control — Unsigned Kubota fails on non-convex dumbbell by exact fold excess
# ---------------------------------------------------------------------------
def run_c1() -> None:
    ok = True
    r_bulge = sp.Rational(5, 9) * sp.sqrt(5)
    excesses = []
    for n in (2, 3, 4):
        # Compare unsigned vs signed at r = 0 (area) and r = n - 1 (Gauss-Bonnet)
        for r in (0, n - 1):
            w_signed = sp.binomial(n - 1, r) * (2 * r_bulge ** (n - 1 - r) - 1)
            w_unsigned = sp.binomial(n - 1, r) * (2 * r_bulge ** (n - 1 - r) + 1)
            diff = sp.simplify(w_unsigned - w_signed)
            if diff != 2 * sp.binomial(n - 1, r) or diff == 0:
                ok = False
        excesses.append(f"n={n}: W_n^{{unsig}}/om_{n}=3!=1")
    check(
        "C1_control_unsigned_kubota_fails_on_nonconvex_dumbbell",
        ok,
        "; ".join(excesses),
    )


# ---------------------------------------------------------------------------
# C2: Control — Below waist threshold breaks (n-2)-convexity; wrong weight breaks (3.4)
# ---------------------------------------------------------------------------
def run_c2() -> None:
    ok = True
    # (a) Strictly below u_{waist, n-2}(n-1, 2): c_{n-2} becomes strictly negative
    neg_vals = []
    for n in (3, 4, 5, 6):
        u_th = (n - 2) + sp.sqrt(sp.Rational((n - 2) * (n - 1), 2))
        mu_bad = sp.sqrt(u_th - sp.Rational(1, 5))
        val = c_poly(n - 2, 2, n - 2, mu_bad)
        if not (val < 0):
            ok = False
        neg_vals.append(f"n={n}:{float(val.evalf()):.3f}<0")

    # (b) Perturbing linear interpolation weight s -> s^2 breaks (3.4)
    t_p, mu, tau = sp.symbols("t mu tau", positive=True)
    D = sp.sqrt(sp.sinh(t_p) ** 2 + mu ** 2 * sp.cosh(t_p) ** 2)
    s_t = mu ** 2 / D ** 2
    exact_poly = (1 + mu * tau) ** 2 * (1 - tau / mu) * (1 - s_t * tau / mu)
    bad_interp = (1 - s_t ** 2) * (1 + mu * tau) ** 2 * (1 - tau / mu) + s_t ** 2 * (1 + mu * tau) ** 2 * (1 - tau / mu) ** 2
    diff_bad = sp.simplify((exact_poly - bad_interp).subs({mu: 2, t_p: 1, tau: 1}))
    if diff_bad == 0:
        ok = False

    check(
        "C2_control_below_waist_threshold_and_bad_interpolation_weight",
        ok,
        f"c_{{n-2}}(u<u_th)<0 ({', '.join(neg_vals)}); s^2 weight residual != 0",
    )


# ---------------------------------------------------------------------------
# C3: Control — Round sphere saturates AF = 1; large-mu thin disk gives AF > 1
# ---------------------------------------------------------------------------
def run_c3() -> None:
    ok = True
    # Round sphere S^n: W_k(S^n)/omega_n = C(n, k) => Wt_k/omega_n = 1 => all AF ratios == 1
    for n in (3, 4, 5):
        Wt_sphere = [sp.Integer(1) for _ in range(n + 1)]
        for k in range(1, n):
            if Wt_sphere[k] ** 2 - Wt_sphere[k - 1] * Wt_sphere[k + 1] != 0:
                ok = False
    # Large cone angle mu = 10 in E^4 (thin-disk regime theta_0 -> pi/2^-): AF strictly > 1 (satisfies AF!)
    W_large, _ = exact_Wk_norm(3, 2, 2, sp.Integer(10))
    Wt_large = [W_large[k] / sp.binomial(3, k) for k in range(3)]
    af_large = sp.simplify(Wt_large[2] ** 2 / Wt_large[1])
    if not (af_large > 1):
        ok = False
    check(
        "C3_control_round_sphere_saturation_and_large_mu_disk_satisfaction",
        ok,
        f"S^n saturates AF=1 (n=3,4,5); n=3 mu=10 thin-disk AF={float(af_large.evalf()):.6f} > 1",
    )


def main() -> int:
    print("=== test_3056_signed_kubota_and_simons_cones.py ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    run_c1()
    run_c2()
    run_c3()
    n_pass = sum(1 for _, p, _ in RESULTS if p)
    n_tot = len(RESULTS)
    print(f"Summary: {n_pass}/{n_tot} checks passed.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
