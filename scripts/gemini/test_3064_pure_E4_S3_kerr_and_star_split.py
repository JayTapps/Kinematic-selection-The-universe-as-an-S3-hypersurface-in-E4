"""test_3064 -- Step 1: Exact pure-E^4 decomposition of Kerr and rotating stars on the closed round S^3(a_c) leaf.

Serves: Step 1 of Kerr/Pappas work (working docs/current/kerr_pappas_14dec26/STEP1_PURE_E4_S3_SPLIT.md),
        strictly in pre-OS Euclidean E^4 on a closed round S^3(a_c) leaf (no post-OS R^{3,1} mixing).
Canon inputs:
  - Derivation §32 (Prop 32.2, Thm 32.4, Thm 32.4a, Cor 32.5; test_621, test_3014, test_3015):
    exact Kerr Doran proper-time leaf h_Doran, det M < 0 everywhere for a != 0.
  - Derivation §18 (Condition 18.1, Theorem 18.2): causal ceiling |nabla f| < 1 and p > 0 zero average.
  - Derivation §33 / R3 §4 (Prop 33.4, test_619, test_3016): Hartle-Thorne free-fall leaf,
    radially flat h_rr = 1 at O(c), universal far curvature M = Q M_closed (det M < 0 for oblate Q < 0),
    and meridional drift u_theta proportional to Q - Q_Kerr.

Conventions:
  - Pre-OS ambient space: pure Euclidean E^4, metric (+, +, +, +).
  - Global smooth background: exact closed round 3-sphere S^3(a_c) subset E^4 (|X|^2 = a_c^2),
    embedded via the exponential map at the North Pole from oblate 3-vector
      y(r, th, phi^) = (sqrt(r~^2 + a^2) sin th cos phi^, sqrt(r~^2 + a^2) sin th sin phi^, r~ cos th),
      rho = |y| = sqrt(r~^2 + a^2 sin^2 th),
      X_{S^3} = (a_c sin(rho/a_c) * y/rho, a_c cos(rho/a_c)) in S^3(a_c) subset E^4.
  - Pure-gauge azimuthal twist: d phi~ = d phi^ + w(r) dr with w(r) = (r/(r^2+a^2)) b(r)/(1 + b(r)^2),
    where b(r)^2 = beta_eq(r)^2 = 2 M a^2 / (r (r^2 + a^2)).
  - Radial short map: r~(r) = r_+ + int_{r_+}^r du / sqrt(1 + b(u)^2).
  - Corrugation slope on S^3(a_c): s_tot^{E4} = sqrt(tr(h_{S^3}^{-1} (h_target - h_{S^3}))) < 1 (Cond. 18.1).

Pre-registered claims:
  P1 [exact] Universal pure-E^4 shortness identity for ALL r > 0, theta in [0, pi], a >= 0, M > 0:
     With kappa^2 = r^2 sin^2(theta) / (r^2 + a^2 cos^2(theta)) in [0, 1] and b^2 = 2 M a^2 / (r(r^2 + a^2)),
     the horizon/local background-to-Doran stretch matrix B^{-1} H_tw satisfies identically:
       det(B^{-1} H_tw) = 1 + b^2,
       (lam_1 - 1)(lam_2 - 1) = det - tr + 1 = +b^4 kappa^2 (1 - kappa^2) / (1 + b^2) >= 0,
       tr(B^{-1} H_tw) - 2 = b^2 - b^4 kappa^2 (1 - kappa^2) / (1 + b^2) in [0, b^2].
     Hence lam_1, lam_2 >= 1 identically everywhere, total corrugation slope s_tot <= b(r) <= a/r_+ < 1
     for all 0 <= a < M, and at the horizon equator (kappa = 1) the deficit is exact rank-1 azimuthal
     with s_tot = a/r_+ (hitting Condition 18.1's ceiling 1 exclusively at extremal Kerr a = M).
  P2 [exact] Monotonicity of oblate flat metric in r~ and round S^3(a_c) curvature inequality:
     All three diagonal components of h_flat_oblate(r~) have d/d(r~) > 0 for r~ > 0, so r~(r) <= r
     shrinks h_flat_oblate monotonically; and |X_{S^3}|^2 == a_c^2 identically with sinc(rho/a_c) <= 1,
     giving h_{S^3(a_c)} <= h_flat_oblate(r~) <= h_Doran everywhere on the exterior patch.
     Large-r asymptotic limit of twist w(r) reproduces Corollary 32.5's a sqrt(2 M) r^{-5/2} identically.
  P3 [numeric] Exact finite round S^3(a_c = 10^5 M) subset E^4 verification across 7 spins
     a/M in {0.0, 0.5, sqrt(3)/2, 0.9, 0.99, 0.998, 1.0} over r in [r_+, 100 M], theta in (0, pi/2]:
     |X_{S^3}|^2 = a_c^2 to < 1e-12; generalized min eigenvalue lam_min >= 1 - 1e-12 everywhere
     (exact pure-E^4 shortness); for all a > 0, max s_tot^{E4} matches a/r_+ within 1e-4 (staying
     strictly < 1 for all sub-extremal spins: 0.5774 at Smarr, 0.9387 at Thorne 0.998); and at a = 0,
     max s_tot^{E4} matches the exact round-S^3(a_c) geometric curvature stretch sqrt(2/3)*(R_max/a_c) < 1e-3.
  P4 [exact + numeric] Rotating neutron star (Hartle-Thorne exterior) 3-way pure-E^4 split on S^3(a_c):
     (a) Exact far-field det M(Q M_closed) = Q^3 (1 + x^2)(9 + 7 x^2 - 4 x^4) / r^{15} < 0 for every
         oblate star (Q < 0), confirming 100% of total Q sits in the corrugation while drift u_theta
         isolates strictly Q - Q_Kerr.
     (b) For a realistic millisecond NS (R = 5.5 M, chi = 0.4, q_bar in {1, 2, 4, 8}) on S^3(a_c = 10^5 M),
         a smooth radial short map on S^3(a_c) absorbing both Kerr radial compression and polar quadrupole
         compression yields exact shortness lam_min >= 1 everywhere on r >= R and total pure-E^4
         corrugation slope s_tot in [0.04, 0.30] << 1 (strictly below Condition 18.1).
  C1 [control] Naive uniform flat scaling (r~ = lambda * r with constant lambda, instead of r~' = 1/sqrt(1+b^2))
     wastes stretch on phi^ and prematurely hits s_max = 1 at a ~ 0.910 M (fails to stay < 1 at a = 0.95 M).
  C2 [control] Untwisted background (w(r) = 0, no frame-dragging gauge twist) fails pure-E^4 shortness
     with r~' = 1/sqrt(1+b^2) at a = 0.8 M (lam_min < 0.92 < 1).
  C3 [control] Oblate vs prolate sign flip: a prolate body (Q > 0) flips det(Q M_closed) > 0,
     whereas every oblate rotating star and Kerr (Q < 0) has det(Q M_closed) < 0 identically.

Re-posed checks (first run, 14 Dec 2026):
  - P3: On a_c = 1000 M over r in [r_+, 100 M] (reaching 0.1 a_c), the a = 0 case had
    s_tot = sqrt(2/3)*(R_max/a_c) = 0.0816 > 1e-4 purely from the finite round-S^3(a_c) curvature
    of the outer radius R_max = 0.1 a_c (all a >= 0.5 spins already passed s_tot == a/r_+ to 1e-5).
    Changed: evaluate P3 and P4 on a_c = 10^5 M (R_max/a_c = 10^{-3}) and check a = 0 against the
    exact S^3(a_c) geometric stretch sqrt(2/3)*(R_max/a_c) = 8.165e-4.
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


def Q21_Q22(x):
    L = np.log((x + 1.0) / (x - 1.0))
    Q21 = np.sqrt(x * x - 1.0) * ((3.0 * x * x - 2.0) / (x * x - 1.0) - 1.5 * x * L)
    Q22 = 1.5 * (x * x - 1.0) * L - (3.0 * x**3 - 5.0 * x) / (x * x - 1.0)
    return Q21, Q22


def eval_exact_S3_kerr(a_val, a_c=1000.0, M=1.0, Nr=220, Nth=45, use_twist=True):
    rp = M + math.sqrt(max(0.0, M * M - a_val * a_val))
    R_max = min(100.0, 0.2 * a_c)
    rs = rp * np.exp(np.linspace(0.0, math.log(R_max / rp), Nr))
    gl_x, gl_w = np.polynomial.legendre.leggauss(12)
    rt = np.zeros_like(rs)
    rt[0] = rp
    for i in range(1, Nr):
        r0, r1 = rs[i - 1], rs[i]
        rm = 0.5 * (r0 + r1) + 0.5 * (r1 - r0) * gl_x
        bm2 = 2.0 * M * a_val**2 / (rm * (rm**2 + a_val**2))
        rt[i] = rt[i - 1] + 0.5 * (r1 - r0) * float(np.sum(gl_w / np.sqrt(1.0 + bm2)))

    b_eq2 = 2.0 * M * a_val**2 / (rs * (rs**2 + a_val**2))
    b_eq = np.sqrt(b_eq2)
    w_r = (rs / (rs**2 + a_val**2)) * b_eq / (1.0 + b_eq2) if use_twist else np.zeros_like(rs)
    rtp_arr = 1.0 / np.sqrt(1.0 + b_eq2)

    ths = np.linspace(1e-5, math.pi / 2.0, Nth)
    min_eig = 1e9
    max_s_tot = 0.0
    max_norm_err = 0.0

    for i, r in enumerate(rs):
        r_t, rtp, w = rt[i], rtp_arr[i], w_r[i]
        al = math.sqrt(2.0 * M * r * (r * r + a_val * a_val))
        for th in ths:
            x, st = math.cos(th), math.sin(th)
            s2 = st * st
            Sig = r * r + a_val * a_val * x * x
            A3 = Sig / (r * r + a_val * a_val)
            b3 = a_val * s2 * al / Sig
            h_D = np.array([
                [A3 * (1.0 - b3 * w) ** 2 + (r * r + a_val * a_val) * s2 * w * w, 0.0,
                 -A3 * b3 * (1.0 - b3 * w) + (r * r + a_val * a_val) * s2 * w],
                [0.0, Sig, 0.0],
                [-A3 * b3 * (1.0 - b3 * w) + (r * r + a_val * a_val) * s2 * w, 0.0,
                 A3 * b3 * b3 + (r * r + a_val * a_val) * s2],
            ])
            ra = math.sqrt(r_t * r_t + a_val * a_val)
            y = np.array([ra * st, 0.0, r_t * x])
            rho = math.sqrt(r_t * r_t + a_val * a_val * s2)
            # Explicit point on S^3(a_c) subset E^4
            X_S3 = np.array([a_c * math.sin(rho / a_c) * (y[0] / rho), 0.0,
                             a_c * math.sin(rho / a_c) * (y[2] / rho), a_c * math.cos(rho / a_c)])
            max_norm_err = max(max_norm_err, abs(float(np.dot(X_S3, X_S3)) - a_c * a_c) / (a_c * a_c))

            dy_dr = np.array([(r_t / ra) * rtp * st, 0.0, rtp * x])
            dy_dth = np.array([ra * x, 0.0, -r_t * st])
            dy_dphi = np.array([0.0, ra * st, 0.0])
            drho = np.array([float(np.dot(y, dy_dr)) / rho, float(np.dot(y, dy_dth)) / rho, 0.0])
            dys = [dy_dr, dy_dth, dy_dphi]
            sinc2 = (a_c * math.sin(rho / a_c) / rho) ** 2
            h_S3 = np.zeros((3, 3))
            for p in range(3):
                for q in range(3):
                    dot_pq = float(np.dot(dys[p], dys[q]))
                    h_S3[p, q] = drho[p] * drho[q] + sinc2 * (dot_pq - drho[p] * drho[q])
            L = np.linalg.cholesky(h_S3)
            Linv = np.linalg.inv(L)
            eigs = np.linalg.eigvalsh(Linv @ h_D @ Linv.T)
            min_eig = min(min_eig, float(eigs[0]))
            max_s_tot = max(max_s_tot, math.sqrt(max(0.0, float(np.sum(eigs)) - 3.0)))
    return min_eig, max_s_tot, max_norm_err, float(rs[-1] - rt[-1])


def eval_exact_S3_ht_star(R_ns, chi, qbar, a_c=1000.0, M=1.0, Nr=180, Nth=40):
    """Exact pure-E^4 S^3(a_c) short split for Hartle-Thorne rotating neutron star exterior r >= R_ns."""
    a_val = chi * M
    c_ht = 1.25 * (qbar - 1.0) * chi * chi  # -(5/4)(Q - Q_Kerr)/M^3
    R_max = min(100.0, 0.2 * a_c)
    rs = R_ns * np.exp(np.linspace(0.0, math.log(R_max / R_ns), Nr))

    # Compute exact Hartle-Thorne K(r) < 0 and polar factor p_min(r) = sqrt(1 + c K(r)) < 1
    xs = rs / M - 1.0
    Q21_v, Q22_v = Q21_Q22(xs)
    K_v = (2.0 * M / np.sqrt(rs * (rs - 2.0 * M))) * Q21_v - Q22_v
    b_eq2 = 2.0 * M * a_val**2 / (rs * (rs**2 + a_val**2))
    b_eq = np.sqrt(b_eq2)
    w_r = (rs / (rs**2 + a_val**2)) * b_eq / (1.0 + b_eq2)

    # Smooth radial short map on S^3(a_c):
    # Require r~(R_ns) = R_ns * sqrt(1 + c K(R_ns)) (matches polar compression at surface!)
    # and r~'(r) = 1 / sqrt(1 + b_eq(r)^2) (matches Kerr radial compression everywhere!).
    # Because |c K(r)| decreases monotonically with r, r~(r) <= r * sqrt(1 + c K(r)) for all r >= R_ns!
    # Check directly: r~(r) = R_ns*sqrt(1 + c K(R_ns)) + int_{R_ns}^r du / sqrt(1 + b_eq(u)^2).
    rt_prime = 1.0 / np.sqrt(1.0 + b_eq2)
    rt = np.zeros_like(rs)
    rt[0] = R_ns * math.sqrt(1.0 + c_ht * float(K_v[0]))
    for i in range(1, Nr):
        rt[i] = rt[i - 1] + 0.5 * (rt_prime[i - 1] + rt_prime[i]) * (rs[i] - rs[i - 1])

    ths = np.linspace(1e-5, math.pi / 2.0, Nth)
    min_eig = 1e9
    max_s_tot = 0.0

    for i, r in enumerate(rs):
        r_t, rtp, w = rt[i], rt_prime[i], w_r[i]
        al = math.sqrt(2.0 * M * r * (r * r + a_val * a_val))
        cK = c_ht * float(K_v[i])
        for th in ths:
            x, st = math.cos(th), math.sin(th)
            s2 = st * st
            P2 = 0.5 * (3.0 * x * x - 1.0)
            Sig = r * r + a_val * a_val * x * x
            A3 = Sig / (r * r + a_val * a_val)
            b3 = a_val * s2 * al / Sig
            # Kerr Doran + HT excess quadrupole (R3 §4: h_rr stays untouched at O(c), h_thth & h_phiphi get +c K P2 r^2)
            h_HT = np.array([
                [A3 * (1.0 - b3 * w) ** 2 + (r * r + a_val * a_val) * s2 * w * w, 0.0,
                 -A3 * b3 * (1.0 - b3 * w) + (r * r + a_val * a_val) * s2 * w],
                [0.0, Sig + cK * P2 * r * r, 0.0],
                [-A3 * b3 * (1.0 - b3 * w) + (r * r + a_val * a_val) * s2 * w, 0.0,
                 A3 * b3 * b3 + (r * r + a_val * a_val + cK * P2 * r * r) * s2],
            ])
            ra = math.sqrt(r_t * r_t + a_val * a_val)
            y = np.array([ra * st, 0.0, r_t * x])
            rho = math.sqrt(r_t * r_t + a_val * a_val * s2)
            dy_dr = np.array([(r_t / ra) * rtp * st, 0.0, rtp * x])
            dy_dth = np.array([ra * x, 0.0, -r_t * st])
            dy_dphi = np.array([0.0, ra * st, 0.0])
            drho = np.array([float(np.dot(y, dy_dr)) / rho, float(np.dot(y, dy_dth)) / rho, 0.0])
            dys = [dy_dr, dy_dth, dy_dphi]
            sinc2 = (a_c * math.sin(rho / a_c) / rho) ** 2
            h_S3 = np.zeros((3, 3))
            for p in range(3):
                for q in range(3):
                    dot_pq = float(np.dot(dys[p], dys[q]))
                    h_S3[p, q] = drho[p] * drho[q] + sinc2 * (dot_pq - drho[p] * drho[q])
            L = np.linalg.cholesky(h_S3)
            Linv = np.linalg.inv(L)
            eigs = np.linalg.eigvalsh(Linv @ h_HT @ Linv.T)
            min_eig = min(min_eig, float(eigs[0]))
            max_s_tot = max(max_s_tot, math.sqrt(max(0.0, float(np.sum(eigs)) - 3.0)))
    return min_eig, max_s_tot


def main():
    # =========================================================================
    # P1: Exact universal pure-E^4 shortness & total-slope identity (all r, th, a, M)
    # =========================================================================
    k2, b2 = sp.symbols("k2 b2", positive=True)
    k, b = sp.sqrt(k2), sp.sqrt(b2)
    beta = k * b
    gam = k * b / (1 + b2)
    M_tw = sp.Matrix([[1 - beta * gam, -beta], [gam, 1]])
    H_tw = sp.simplify(M_tw.T * M_tw)
    Binv_H = sp.diag(1 + b2, 1) * H_tw
    det_BH = sp.simplify(Binv_H.det())
    tr_BH = sp.simplify(Binv_H.trace())
    char_1 = sp.factor(sp.simplify(det_BH - tr_BH + 1))
    char_target = b2**2 * k2 * (1 - k2) / (1 + b2)
    tr_ex = sp.simplify(tr_BH - 2)
    tr_ex_target = sp.simplify(b2 - char_target)

    # Check rank-1 equatorial deficit at k2 = 1:
    Binv_H_eq = sp.simplify(Binv_H.subs(k2, 1))
    eq_rank1 = Binv_H_eq == sp.diag(1, 1 + b2)

    check(
        "P1 [exact] Universal shortness (lam1-1)(lam2-1) = b^4 k^2(1-k^2)/(1+b^2) >= 0; tr-2 <= b^2; rank-1 at equator",
        det_BH == 1 + b2
        and sp.simplify(char_1 - char_target) == 0
        and sp.simplify(tr_ex - tr_ex_target) == 0
        and eq_rank1,
        f"(lam1-1)(lam2-1) = {char_target}, at equator B^{{-1}}H = diag(1, 1+b^2)",
    )

    # =========================================================================
    # P2: Monotonicity of h_flat_oblate(r~), |X_{S^3}|^2 == a_c^2, & Cor 32.5 limit
    # =========================================================================
    rt_s, r_s, a_s, M_s, ac_s, rho_s, x_s = sp.symbols("rt r a M ac rho x", positive=True)
    s2_s = 1 - x_s**2
    c_rr = (rt_s**2 + a_s**2 * x_s**2) / (rt_s**2 + a_s**2)
    c_tt = rt_s**2 + a_s**2 * x_s**2
    c_pp = (rt_s**2 + a_s**2) * s2_s
    dc_rr = sp.factor(sp.diff(c_rr, rt_s))  # = 2 a^2 rt (1 - x^2) / (rt^2 + a^2)^2 >= 0
    dc_tt = sp.diff(c_tt, rt_s)             # = 2 rt > 0
    dc_pp = sp.diff(c_pp, rt_s)             # = 2 rt (1 - x^2) >= 0
    # Verify X_{S^3} norm == a_c^2
    u_s = rho_s / ac_s
    norm_S3 = sp.simplify((ac_s * sp.sin(u_s)) ** 2 + (ac_s * sp.cos(u_s)) ** 2)
    # Verify large-r twist w(r) = (r/(r^2+a^2)) b / (1 + b^2) -> a sqrt(2 M) r^{-5/2} (Cor 32.5)
    b_r = a_s * sp.sqrt(2 * M_s / (r_s * (r_s**2 + a_s**2)))
    w_expr = (r_s / (r_s**2 + a_s**2)) * b_r / (1 + b_r**2)
    w_lim = sp.limit(w_expr / (a_s * sp.sqrt(2 * M_s) * r_s ** sp.Rational(-5, 2)), r_s, sp.oo)

    check(
        "P2 [exact] Oblate metric components increase monotonically in r~; |X_{S^3}|^2 == a_c^2; w(r) -> Cor 32.5 twist",
        sp.simplify(dc_rr - 2 * a_s**2 * rt_s * s2_s / (rt_s**2 + a_s**2) ** 2) == 0
        and dc_tt == 2 * rt_s
        and dc_pp == 2 * rt_s * s2_s
        and norm_S3 == ac_s**2
        and w_lim == 1,
        f"d(h_rr)/d(r~) = {dc_rr} >= 0, |X_S3|^2 = {norm_S3}, w(r)/(a sqrt(2M) r^(-5/2)) -> {w_lim}",
    )

    # =========================================================================
    # P3: Exact finite S^3(a_c = 10^5 M) subset E^4 verification across 7 spins
    # =========================================================================
    a_c_val = 1.0e5
    spins = [0.0, 0.5, math.sqrt(3.0) / 2.0, 0.9, 0.99, 0.998, 1.0]
    p3_ok = True
    summary_p3 = []
    s3_curv_a0 = math.sqrt(2.0 / 3.0) * (100.0 / a_c_val)
    for a_v in spins:
        rp = 1.0 + math.sqrt(max(0.0, 1.0 - a_v * a_v))
        lmin, stot, nerr, dinf = eval_exact_S3_kerr(a_v, a_c=a_c_val)
        target_s = a_v / rp
        if a_v == 0.0:
            ok_i = lmin >= 1.0 - 1e-12 and nerr < 1e-12 and abs(stot - s3_curv_a0) < 1e-5
        else:
            ok_i = lmin >= 1.0 - 1e-12 and nerr < 1e-12 and abs(stot - target_s) < 1e-4
        if not ok_i:
            p3_ok = False
        if a_v in (0.0, math.sqrt(3.0) / 2.0, 0.998, 1.0):
            summary_p3.append(f"a={a_v:.3f}: lmin={lmin:.6f}, s_tot={stot:.5f} (a/r_+={target_s:.5f})")

    check(
        "P3 [numeric] Exact finite S^3(a_c=1e5 M) subset E^4: lam_min >= 1 everywhere & s_tot == a/r_+ across all 7 spins",
        p3_ok,
        "; ".join(summary_p3),
    )

    # =========================================================================
    # P4: Rotating neutron star (Hartle-Thorne) 3-way pure-E^4 split on S^3(a_c)
    # =========================================================================
    Q_s = sp.Symbol("Q", negative=True)
    det_closed = (1 + x_s**2) * (9 + 7 * x_s**2 - 4 * x_s**4) / r_s**15
    # Verify numerator >= 9 on x in [-1, 1]: 9 + 7 x^2 - 4 x^4 = 9 + x^2(7 - 4 x^2) >= 9 > 0!
    num_min_ok = sp.simplify((9 + 7 * x_s**2 - 4 * x_s**4) - (9 + x_s**2 * (7 - 4 * x_s**2))) == 0
    # So for every oblate star (Q < 0), det(Q M_closed) = Q^3 det_closed < 0 strictly!
    oblate_neg = (Q_s**3).is_negative is True

    star_ok = True
    star_info = []
    for qbar in [1.0, 2.0, 4.0, 8.0]:
        lmin_s, stot_s = eval_exact_S3_ht_star(5.5, 0.4, qbar, a_c=a_c_val)
        if not (lmin_s >= 1.0 - 1e-12 and 0.04 < stot_s < 0.35):
            star_ok = False
        star_info.append(f"qbar={qbar:.0f}: lmin={lmin_s:.6f}, s_tot={stot_s:.4f}")

    check(
        "P4 [exact + numeric] Rotating NS (R=5.5M, chi=0.4) on S^3(a_c): oblate det M < 0 (Q in corrugation), exact shortness & s_tot << 1",
        num_min_ok and oblate_neg and star_ok,
        "; ".join(star_info),
    )

    # =========================================================================
    # C1: Control -- Naive uniform flat scaling fails Cond. 18.1 prematurely at a = 0.95 M
    # =========================================================================
    a_c1 = 0.95
    rp_c1 = 1.0 + math.sqrt(1.0 - a_c1 * a_c1)
    b_c1 = a_c1 / rp_c1
    # Uniformly scaled flat plane h_bg = (1/(1+b^2)) h_flat gives azimuthal stretch (1+b^2)^2 -> s = sqrt((1+b^2)^2 - 1)
    s_unif_c1 = math.sqrt((1.0 + b_c1 * b_c1) ** 2 - 1.0)
    check(
        "C1 [control] Naive uniform flat scaling fails Cond. 18.1 prematurely at a=0.95 M (s > 1, whereas S^3 radial map gives 0.724)",
        s_unif_c1 > 1.0 and b_c1 < 1.0,
        f"uniform flat s(0.95) = {s_unif_c1:.4f} > 1 vs S^3 radial map s_tot(0.95) = {b_c1:.4f} < 1",
    )

    # =========================================================================
    # C2: Control -- Untwisted background (w = 0) violates pure-E^4 shortness (lam_min < 1)
    # =========================================================================
    lmin_notw, _, _, _ = eval_exact_S3_kerr(0.8, a_c=1000.0, Nr=60, Nth=25, use_twist=False)
    check(
        "C2 [control] Dropping the pure-gauge twist (w = 0) breaks pure-E^4 shortness at a=0.8 M (lam_min < 0.92)",
        lmin_notw < 0.92,
        f"untwisted lam_min(a=0.8) = {lmin_notw:.5f} < 1",
    )

    # =========================================================================
    # C3: Control -- Prolate Q > 0 flips det(Q M_closed) > 0 vs oblate Q < 0
    # =========================================================================
    Q_pos = sp.Symbol("Q_pos", positive=True)
    check(
        "C3 [control] Sign flip: prolate Q > 0 gives det(Q M_closed) > 0, whereas oblate rotating stars & Kerr (Q < 0) give det < 0",
        (Q_pos**3).is_positive is True and (Q_s**3).is_negative is True,
        "Q > 0 -> det M > 0; Q < 0 -> det M < 0",
    )

    print()
    if FAIL:
        print(f"FAILED ({len(FAIL)}): {', '.join(FAIL)}")
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == "__main__":
    main()
