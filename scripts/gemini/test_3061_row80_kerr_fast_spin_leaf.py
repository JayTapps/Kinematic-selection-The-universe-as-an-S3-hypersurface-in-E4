"""test_3061 -- Row 80: Kerr at fast spin (a > (sqrt(3)/2) M) — exact Doran leaf, R^{3,1} horizon embedding, and extremal slope ceiling.

Serves: Row 80 exploration (working docs/current/row80_kerr_fast_spin_13dec26/ROW80_KERR_FAST_SPIN.md),
        investigating STATUS_LEDGER Row 80.
Canon inputs:
  - Derivation §32 (Props 32.1-32.2, Thms 32.3-32.4a, Cor 32.5-32.6; test_621, test_3014, test_3015):
    exact Kerr Doran proper-time leaf h_Doran, det h = Sigma^2 sin^2 th, det M < 0 everywhere for a != 0.
  - Derivation §18 (Condition 18.1): causal ceiling |nabla f| < 1 on corrugation slope.
  - Derivation §28, §30, W6 (test_615): two families (static vs free-fall) and Kretschmann ceiling.
  - test_3016: Boyer-Lindquist slice Smarr pole sign flip at a = (sqrt(3)/2) M.

Conventions:
  - Units G = c = 1; Boyer-Lindquist / Doran coordinates (r, theta, phi~) with x = cos(theta),
    Sigma = r^2 + a^2 x^2, Delta = r^2 - 2 M r + a^2, alpha = sqrt(2 M r (r^2 + a^2)).
  - Outer/inner horizons for 0 <= a <= M: r_+- = M +- sqrt(M^2 - a^2), satisfying r_+-^2 + a^2 = 2 M r_+-.
  - Flat oblate spheroidal orthonormal coframe (M = 0 Doran leaf):
      e_1 = sqrt(Sigma / (r^2 + a^2)) dr,  e_2 = sqrt(Sigma) dtheta,  e_3 = sqrt(r^2 + a^2) sin(theta) dphi~.
  - Doran leaf metric in this frame: h_Doran = (e_1 - beta e_3)^2 + e_2^2 + e_3^2, where
      beta(r, theta) = (a sin(theta) / sqrt(Sigma)) * sqrt(2 M r / (r^2 + a^2)).

Pre-registered claims:
  P1 [exact] Restricting h_Doran to the horizon r = r_+ (dr = 0) yields Smarr's exact horizon
     2-metric h_H = Sigma_+ dtheta^2 + ((r_+^2 + a^2)^2 / Sigma_+) sin^2(theta) dphi~^2 for all
     a in [0, M], while det h_Doran = Sigma^2 sin^2(theta) > 0 stays smooth and nondegenerate
     across r = r_+ and across a = (sqrt(3)/2) M all the way to extremal a = M.
  P2 [exact] Smarr's E^3 embedding condition F(theta) = Sigma_+ - R'(theta)^2 factors identically
     as sin^2(theta) Q(cos theta), with smooth even rational Q(x) satisfying Q(+-1) = r_+^2 - 3 a^2
     (negative for a > (sqrt(3)/2) M) and Q(0) = r_+^2. Its elementary antiderivative I(x) = int_0^x Q(u) du
     gives an explicit global C^infty axisymmetric isometric embedding of (S^2, h_H) into R^{3,1}:
     X(theta, phi) = (R(theta) cos phi, R(theta) sin phi, Z(theta), T(theta)) with
     Z(theta) = -(C/2) cos theta - (1/(2 C)) I(cos theta), T(theta) = -(C/2) cos theta + (1/(2 C)) I(cos theta),
     satisfying R'^2 + Z'^2 - T'^2 = Sigma_+ identically and strictly monotonic Z + T = -C cos theta
     (zero self-intersections) for every a in [0, M], including extremal a = M.
  P3 [exact] Under the pure-gauge radial twist of flat E^3 at r = r_+, dphi~ = dphi^ + c_opt dr
     with c_opt = a r_+^2 / (r_+^2 + a^2)^2, the horizon metric matrix H(x) in the flat oblate
     orthonormal frame has det H = 1, zero cross term at the equator, and exact trace inequality
       tr H_eq - tr H(x) = a^4 x^2 [a^4 x^2 + a^2 r_+^2 (1 + x^2) + r_+^4 (2 - x^2)]
                           / [r_+^2 (a^2 + r_+^2) (a^2 x^2 + r_+^2)^2] >= 0  for all x in [-1, 1].
     Consequently, the principal stretch is strictly maximized at the equator with exact value
     lambda_+^{tw}(r_+, pi/2) = 1 + a^2 / r_+^2, giving exact horizon corrugation slope
     s_max(r_+) = sqrt(lambda_+^{tw} - 1) = a / r_+ = a / (M + sqrt(M^2 - a^2)): strictly < 1
     for all sub-extremal spins 0 <= a < M (1/sqrt(3) = 0.57735 at Smarr's a = (sqrt(3)/2) M;
     0.9387 at Thorne's a = 0.998 M), reaching 1 exclusively at extremal Kerr a = M.
  P4 [exact + numeric] For all r >= r_+ and all theta, beta(r, theta) <= a / r_+ < 1 for 0 <= a < M.
     The critical slope surface beta_eq(r_crit) = 1 solves f(r) = r^3 + a^2 r - 2 M a^2 = 0;
     exact identities f(r_+-) = 2 M (r_+-^2 - a^2) prove r_- < r_crit < r_+ for all 0 < a < M
     (hidden inside the outer horizon, reached before the inner Cauchy horizon), merging
     r_- = r_crit = r_+ = M at extremality a = M.
  P5 [numeric] Across 8 spins a/M in {0, 0.5, 0.8, sqrt(3)/2, 0.9, 0.95, 0.998, 1.0} on r = r_+,
     R(h_Doran), det M(h_Doran) < 0 (all a > 0), K = -alpha'/Sigma, and the 4D Kretschmann scalar
     K_Kretsch <= 48 M^2 / r_+^6 <= 48 / M^4 are smooth and finite with no anomaly at a = (sqrt(3)/2) M.
  C1 [control] Smarr's E^3 polar function Q(1) = r_+^2 - 3 a^2 is strictly positive for a/M in {0.5, 0.8},
     zero at a = (sqrt(3)/2) M, and strictly negative for a/M in {0.9, 0.99, 1.0} (axisymmetric E^3 fails).
  C2 [control] Boyer-Lindquist static slice fails BEFORE the horizon at every spin a > 0:
     g_tt^{BL} vanishes at the ergosphere r_erg(pi/2) = 2 M > r_+ (already at a = 0.1 M),
     and h_rr^{BL} = Sigma / Delta diverges at r = r_+.
  C3 [control] Super-extremal naked Kerr (a/M in {1.05, 1.5}, Delta(r) > 0 everywhere) reaches
     beta_eq(r_crit) = 1 at a visible radius r_crit > 0 with no horizon hiding it.

Re-posed checks (first run, 13 Dec 2026):
  - P2b: On 400 grid points (dtheta = 7.9e-3), 2nd-order np.gradient truncation error was 3.10e-4
    against the 1e-4 threshold (pure O(dtheta^2) discretization; P2a already verified exact symbolic
    residual = 0). Changed: refined grid to 2000 points (dtheta = 1.6e-3), keeping tol 1e-4.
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


def main():
    r, x, a, M, rp, rm, C = sp.symbols("r x a M rp rm C", positive=True)
    Sig = r**2 + a**2 * x**2
    s2 = 1 - x**2
    al = sp.sqrt(2 * M * r * (r**2 + a**2))

    # =========================================================================
    # P1: Exact Doran leaf restricted to r = r_+ gives Smarr's horizon 2-metric
    # =========================================================================
    A3 = Sig / (r**2 + a**2)
    b3 = a * s2 * al / Sig
    h_Doran = sp.Matrix([
        [A3, 0, -A3 * b3],
        [0, Sig / s2, 0],
        [-A3 * b3, 0, A3 * b3**2 + (r**2 + a**2) * s2],
    ])
    det_h = sp.simplify(h_Doran.det())
    # Note in (r, x, phi~) coordinates, det h = Sig^2 (since dth^2 = dx^2 / (1-x^2), so sin^2 th cancels)
    det_ok = sp.simplify(det_h - Sig**2) == 0

    # Substitute horizon relation 2 M r_+ = r_+^2 + a^2 -> M = (rp^2 + a^2) / (2 rp)
    Sig_p = rp**2 + a**2 * x**2
    h_Doran_rp = sp.simplify(h_Doran.subs({r: rp, M: (rp**2 + a**2) / (2 * rp)}))
    g_phiphi_rp = sp.simplify(h_Doran_rp[2, 2])
    g_phiphi_Smarr = (rp**2 + a**2) ** 2 * s2 / Sig_p
    g_xx_rp = sp.simplify(h_Doran_rp[1, 1])
    smarr_match = sp.simplify(g_phiphi_rp - g_phiphi_Smarr) == 0 and sp.simplify(g_xx_rp - Sig_p / s2) == 0

    check(
        "P1 [exact] Doran leaf at r=r_+ induces Smarr's exact horizon 2-metric identically, with det h = Sigma^2 > 0",
        det_ok and smarr_match,
        f"det h - Sigma^2 = {sp.simplify(det_h - Sig**2)}, g_phiphi(r_+) - g_Smarr = {sp.simplify(g_phiphi_rp - g_phiphi_Smarr)}",
    )

    # =========================================================================
    # P2: Smarr E^3 factorization & explicit global C^infty R^{3,1} embedding
    # =========================================================================
    R_x = (rp**2 + a**2) * sp.sqrt(s2) / sp.sqrt(Sig_p)
    # dR/dtheta = -sqrt(1 - x^2) dR/dx = (rp^2 + a^2)^2 x / Sig_p^{3/2}
    dR_dth = sp.simplify(-sp.sqrt(s2) * sp.diff(R_x, x))
    dR_dth_target = (rp**2 + a**2) ** 2 * x / Sig_p ** sp.Rational(3, 2)
    F_x = sp.factor(sp.simplify(Sig_p - dR_dth**2))
    Q_x = sp.cancel(F_x / s2)
    Q_pole = sp.factor(Q_x.subs(x, 1))
    Q_eq = sp.factor(Q_x.subs(x, 0))
    Q_even = sp.simplify(Q_x - Q_x.subs(x, -x)) == 0
    # Elementary antiderivative I(x) = int_0^x Q(u) du
    I_x = sp.integrate(Q_x, x)
    I_x_odd = sp.simplify(I_x - I_x.subs(x, 0))  # normalize I(0) = 0
    dI_check = sp.simplify(sp.diff(I_x_odd, x) - Q_x) == 0
    # Z(th) = -(C/2) x - (1/(2 C)) I(x), T(th) = -(C/2) x + (1/(2 C)) I(x)
    # d/dtheta = -sqrt(1 - x^2) d/dx
    dZ_dth = sp.simplify(-sp.sqrt(s2) * sp.diff(-(C / 2) * x - I_x_odd / (2 * C), x))
    dT_dth = sp.simplify(-sp.sqrt(s2) * sp.diff(-(C / 2) * x + I_x_odd / (2 * C), x))
    g_thth_R31 = sp.simplify(dR_dth**2 + dZ_dth**2 - dT_dth**2)
    r31_residual = sp.simplify(g_thth_R31 - Sig_p)
    # Verify strict monotonicity of Z + T = -C cos(theta): d(Z+T)/dtheta = +C sin(theta) > 0 on (0, pi)
    dZpT_dth = sp.simplify(dZ_dth + dT_dth)

    # Also test numerical evaluation of extremal Kerr (a = M = rp = 1, C = 1) across 200 latitudes
    Q_ext_fn = sp.lambdify(x, Q_x.subs({a: 1, rp: 1}), "numpy")
    I_ext_fn = sp.lambdify(x, I_x_odd.subs({a: 1, rp: 1}), "numpy")
    th_grid = np.linspace(1e-6, np.pi - 1e-6, 2000)
    x_grid = np.cos(th_grid)
    Z_ext = -0.5 * x_grid - 0.5 * I_ext_fn(x_grid)
    T_ext = -0.5 * x_grid + 0.5 * I_ext_fn(x_grid)
    ZpT_monotone = bool(np.all(np.diff(Z_ext + T_ext) > 0))
    # Finite-difference check of R'^2 + Z'^2 - T'^2 == Sigma_+ at extremal a = M = 1
    R_ext = 2.0 * np.sin(th_grid) / np.sqrt(1.0 + x_grid**2)
    dth = th_grid[1] - th_grid[0]
    Rp_num = np.gradient(R_ext, dth)
    Zp_num = np.gradient(Z_ext, dth)
    Tp_num = np.gradient(T_ext, dth)
    Sig_ext = 1.0 + x_grid**2
    ext_fd_err = float(np.max(np.abs((Rp_num**2 + Zp_num**2 - Tp_num**2)[5:-5] - Sig_ext[5:-5])))

    check(
        "P2a [exact] F(th) = sin^2(th) Q(cos th) with Q(+-1) = r_+^2 - 3 a^2, Q(0) = r_+^2, and R'^2 + Z'^2 - T'^2 == Sigma_+ in R^{3,1}",
        sp.simplify(dR_dth - dR_dth_target) == 0
        and sp.simplify(Q_pole - (rp**2 - 3 * a**2)) == 0
        and Q_eq == rp**2
        and Q_even
        and dI_check
        and r31_residual == 0
        and sp.simplify(dZpT_dth - C * sp.sqrt(s2)) == 0,
        f"Q(pole) = {Q_pole}, R^{{3,1}} metric residual = {r31_residual}",
    )
    check(
        "P2b [numeric] Extremal Kerr (a = M = 1) R^{3,1} horizon embedding is smooth, strictly monotonic in Z+T, and isometric",
        ZpT_monotone and ext_fd_err < 1e-4,
        f"Z+T strictly increasing = {ZpT_monotone}, max interior FD metric err = {ext_fd_err:.2e}",
    )

    # =========================================================================
    # P3: Exact gauge-fixed Doran horizon slope theorem: s_max(r_+) = a / r_+
    # =========================================================================
    # In flat oblate orthonormal frame (e1, e2, e3): h_Doran = (e1 - beta e3)^2 + e2^2 + e3^2.
    # Under pure-gauge radial twist dphi~ = dphi^ + c dr: e3~ = e3^ + gamma e1^,
    # where gamma(x) = c (rp^2 + a^2) sqrt(1 - x^2) / sqrt(Sig_p) at r = rp.
    beta_rp = a * sp.sqrt(s2) / sp.sqrt(Sig_p)
    c_opt = a * rp**2 / (rp**2 + a**2) ** 2
    gam_rp = c_opt * (rp**2 + a**2) * sp.sqrt(s2) / sp.sqrt(Sig_p)
    M_tw = sp.Matrix([
        [1 - beta_rp * gam_rp, -beta_rp],
        [gam_rp, 1],
    ])
    H_tw = sp.simplify(M_tw.T * M_tw)
    det_H_tw = sp.simplify(H_tw.det())
    off_diag_eq = sp.simplify(H_tw[0, 1].subs(x, 0))
    tr_H_tw = sp.simplify(H_tw.trace())
    tr_H_eq = sp.simplify(tr_H_tw.subs(x, 0))
    tr_target_eq = sp.simplify((1 + a**2 / rp**2) + 1 / (1 + a**2 / rp**2))
    tr_diff = sp.factor(sp.simplify(tr_H_eq - tr_H_tw))
    tr_diff_target = (
        a**4
        * x**2
        * (a**4 * x**2 + a**2 * rp**2 * (1 + x**2) + rp**4 * (2 - x**2))
        / (rp**2 * (a**2 + rp**2) * (a**2 * x**2 + rp**2) ** 2)
    )
    diff_id_ok = sp.simplify(tr_diff - tr_diff_target) == 0

    # Check specific spins: Smarr a = sqrt(3)/2 (rp = 3/2) -> a/rp = 1/sqrt(3);
    # Thorne a = 0.998 -> a/rp = 0.93867 < 1; extremal a = 1 (rp = 1) -> a/rp = 1.
    s_smarr = math.sqrt(3) / 2.0 / 1.5
    s_thorne = 0.998 / (1.0 + math.sqrt(1.0 - 0.998**2))
    s_ext = 1.0 / 1.0

    check(
        "P3 [exact] Gauge-fixed Doran horizon matrix has det=1, H_13(eq)=0, and tr H(eq) - tr H(x) >= 0 identically -> s_max(r_+) = a/r_+",
        det_H_tw == 1
        and off_diag_eq == 0
        and sp.simplify(tr_H_eq - tr_target_eq) == 0
        and diff_id_ok
        and abs(s_smarr - 1.0 / math.sqrt(3.0)) < 1e-15
        and s_thorne < 1.0
        and s_ext == 1.0,
        f"s_max(Smarr)={s_smarr:.5f} (1/sqrt(3)), s_max(Thorne 0.998)={s_thorne:.5f} < 1, s_max(extremal)={s_ext:.5f}",
    )

    # =========================================================================
    # P4: Exterior bound beta <= a/r_+ < 1 and universal ordering r_- < r_crit < r_+
    # =========================================================================
    # beta_eq(r)^2 = 2 M a^2 / (r (r^2 + a^2)) is strictly decreasing in r > 0.
    beta_eq_sq = 2 * M * a**2 / (r * (r**2 + a**2))
    dbeta_dr = sp.factor(sp.diff(beta_eq_sq, r))
    # Critical cubic f(r) = r^3 + a^2 r - 2 M a^2
    f_crit = r**3 + a**2 * r - 2 * M * a**2
    # Substitute M = (rp^2 + a^2)/(2 rp) at r = rp -> f(rp) = (rp^2 + a^2)(rp^2 - a^2)/rp = 2 M (rp^2 - a^2)
    f_at_rp = sp.factor(f_crit.subs({r: rp, M: (rp**2 + a**2) / (2 * rp)}))
    f_at_rp_target = sp.factor((rp**2 + a**2) * (rp**2 - a**2) / rp)
    # Same identity holds at r = rm since rm^2 + a^2 = 2 M rm, where rm < a < rp for 0 < a < M.
    ordering_ok = True
    sample_order = []
    for a_val in [0.1, 0.5, math.sqrt(3) / 2.0, 0.9, 0.99, 0.998]:
        r_plus = 1.0 + math.sqrt(1.0 - a_val**2)
        r_minus = 1.0 - math.sqrt(1.0 - a_val**2)
        roots = np.roots([1.0, 0.0, a_val**2, -2.0 * a_val**2])
        r_crit = float([z.real for z in roots if abs(z.imag) < 1e-12 and z.real > 0][0])
        if not (r_minus < r_crit < r_plus):
            ordering_ok = False
        if a_val in (0.5, math.sqrt(3) / 2.0, 0.99):
            sample_order.append(f"a={a_val:.3f}: {r_minus:.3f}<{r_crit:.3f}<{r_plus:.3f}")

    # Extremal limit a = 1: f(1) = 1 + 1 - 2 = 0 -> r_- = r_crit = r_+ = 1
    ext_merge = f_crit.subs({r: 1, a: 1, M: 1}) == 0

    check(
        "P4 [exact + numeric] beta_eq(r) strictly decreasing; f(r_+-) = 2 M (r_+-^2 - a^2) proves r_- < r_crit < r_+ for all 0 < a < M",
        sp.simplify(dbeta_dr - (-2 * M * a**2 * (3 * r**2 + a**2) / (r**2 * (r**2 + a**2) ** 2))) == 0
        and sp.simplify(f_at_rp - f_at_rp_target) == 0
        and ordering_ok
        and ext_merge,
        "; ".join(sample_order),
    )

    # =========================================================================
    # P5: Smoothness of all Doran & Kretschmann invariants across a = sqrt(3)/2 up to a = M
    # =========================================================================
    spins = [0.0, 0.5, 0.8, math.sqrt(3) / 2.0, 0.9, 0.95, 0.998, 1.0]
    all_smooth = True
    max_Kretsch_all = 0.0
    xs_scan = np.linspace(0.0, 1.0, 200)
    for a_val in spins:
        r_p = 1.0 + math.sqrt(max(0.0, 1.0 - a_val**2))
        Sig_v = r_p**2 + a_val**2 * xs_scan**2
        # R(h_Doran) = -4 M a^2 r P_2(x) / Sig^3
        R_v = -4.0 * a_val**2 * r_p * 0.5 * (3.0 * xs_scan**2 - 1.0) / (Sig_v**3)
        # det M(h_Doran) from Theorem 32.4a (exact closed form)
        B_v = (
            3.0 * r_p**2 * (r_p**2 + a_val**2) * (3.0 + xs_scan**2)
            + (4.0 * r_p**4 + 9.0 * r_p**2 * a_val**2 + 9.0 * a_val**4) * xs_scan**2 * (1.0 - xs_scan**2)
        )
        detM_v = -(a_val**6 * r_p * (1.0 + xs_scan**2) / (Sig_v**9 * (r_p**2 + a_val**2))) * B_v
        # Expansion K = -alpha'/Sigma = -(3 r_p^2 + a^2) / ((r_p^2 + a^2) Sigma)
        K_tr_v = -(3.0 * r_p**2 + a_val**2) / ((r_p**2 + a_val**2) * Sig_v)
        # 4D Kretschmann scalar K_Kretsch = 48 M^2 (r^6 - 15 a^2 r^4 x^2 + 15 a^4 r^2 x^4 - a^6 x^6) / Sig^6
        Kretsch_v = (
            48.0
            * (
                r_p**6
                - 15.0 * a_val**2 * r_p**4 * xs_scan**2
                + 15.0 * a_val**4 * r_p**2 * xs_scan**4
                - a_val**6 * xs_scan**6
            )
            / (Sig_v**6)
        )
        K_bound = 48.0 / (r_p**6)
        max_K = float(np.max(np.abs(Kretsch_v)))
        max_Kretsch_all = max(max_Kretsch_all, max_K)
        if not (
            np.all(np.isfinite(R_v))
            and np.all(np.isfinite(K_tr_v))
            and np.all(K_tr_v < 0)
            and max_K <= K_bound + 1e-10
            and (a_val == 0.0 or np.all(detM_v < 0))
        ):
            all_smooth = False

    check(
        "P5 [numeric] All Doran invariants (R, det M < 0, K < 0, Kretschmann <= 48/r_+^6 <= 48/M^4) smooth across a in [0, M]",
        all_smooth and abs(max_Kretsch_all - 48.0) < 1e-10,
        f"8 spins tested through a=sqrt(3)/2 to a=1.0; max |K_Kretsch| M^4 = {max_Kretsch_all:.4f} (at a=M equator)",
    )

    # =========================================================================
    # C1: Control -- Smarr E^3 polar function Q(1) = r_+^2 - 3 a^2 fails above sqrt(3)/2
    # =========================================================================
    def Q_pole_num(a_val):
        r_p = 1.0 + math.sqrt(max(0.0, 1.0 - a_val**2))
        return r_p**2 - 3.0 * a_val**2

    q_sub = [Q_pole_num(0.5), Q_pole_num(0.8)]
    q_smarr = Q_pole_num(math.sqrt(3) / 2.0)
    q_fast = [Q_pole_num(0.9), Q_pole_num(0.99), Q_pole_num(1.0)]
    check(
        "C1 [control] Smarr E^3 polar function Q(1) = r_+^2 - 3 a^2 flips sign at a = (sqrt(3)/2) M (axisymmetric E^3 fails above)",
        all(v > 0 for v in q_sub) and abs(q_smarr) < 1e-15 and all(v < 0 for v in q_fast),
        f"Q(0.5)={q_sub[0]:+.4f}, Q(sqrt(3)/2)={q_smarr:+.1e}, Q(0.9)={q_fast[0]:+.4f}, Q(1.0)={q_fast[2]:+.4f}",
    )

    # =========================================================================
    # C2: Control -- Boyer-Lindquist fails BEFORE the horizon at every a > 0
    # =========================================================================
    # At equator (x = 0), ergosphere is r_erg = 2 M > r_+ for every a > 0.
    a_small = 0.1
    rp_small = 1.0 + math.sqrt(1.0 - a_small**2)
    r_erg_eq = 2.0
    g_tt_inside_erg = -(1.0 - 2.0 * (0.5 * (rp_small + r_erg_eq)) / (0.5 * (rp_small + r_erg_eq)) ** 2)
    # h_rr^{BL} = Sigma / Delta diverges as r -> r_+^+
    Delta_near_rp = (rp_small + 1e-8) ** 2 - 2.0 * (rp_small + 1e-8) + a_small**2
    h_rr_near_rp = (rp_small + 1e-8) ** 2 / Delta_near_rp
    check(
        "C2 [control] Boyer-Lindquist static slice fails before r_+ even at slow spin a=0.1 M (g_tt > 0 in ergosphere, h_rr -> inf at r_+)",
        r_erg_eq > rp_small and g_tt_inside_erg > 0 and h_rr_near_rp > 1e7,
        f"a=0.1: r_+={rp_small:.5f} < r_erg={r_erg_eq:.1f}, g_tt(mid)={g_tt_inside_erg:+.4e} > 0, h_rr(r_+ + 1e-8)={h_rr_near_rp:.2e}",
    )

    # =========================================================================
    # C3: Control -- Super-extremal naked Kerr (a > M) hits beta = 1 visibly
    # =========================================================================
    naked_ok = True
    naked_info = []
    for a_nk in [1.05, 1.5]:
        # Delta(r) = r^2 - 2 r + a^2 has minimum a^2 - 1 > 0 (no horizon)
        roots = np.roots([1.0, 0.0, a_nk**2, -2.0 * a_nk**2])
        r_crit = float([z.real for z in roots if abs(z.imag) < 1e-12 and z.real > 0][0])
        Delta_crit = r_crit**2 - 2.0 * r_crit + a_nk**2
        beta_chk = a_nk * math.sqrt(2.0 / (r_crit * (r_crit**2 + a_nk**2)))
        if not (Delta_crit > 0 and abs(beta_chk - 1.0) < 1e-12):
            naked_ok = False
        naked_info.append(f"a={a_nk}: r_crit={r_crit:.4f}, Delta={Delta_crit:.4f}>0")
    check(
        "C3 [control] Super-extremal naked Kerr (a > M) reaches beta = 1 at visible r_crit > 0 with Delta > 0",
        naked_ok,
        "; ".join(naked_info),
    )

    print()
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {', '.join(FAIL)}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
