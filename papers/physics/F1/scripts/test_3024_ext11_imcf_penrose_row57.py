#!/usr/bin/env python3
r"""test_3024_ext11_imcf_penrose_row57 — IMCF, Hawking mass, Newton-flux theorem, peanut leaf, and Szekeres Penrose bound.

Serves:
  - Canon §105.1–§105.2 (STATUS_LEDGER rows 154 & 57; OPEN_PROBLEMS Row 57)
  - Cross-checks: Remark 28.4 (Kottler degenerate seam), §64.3 #1 (Newton flux),
    W7 §5 (Einstein-Straus-Flamm peanut leaf), §90.1 (quasi-spherical Szekeres leaf)
  - Gemini notes Extension 11.

Conventions:
  - Riemannian 3-leaves (\Sigma^3, g) embedded in flat E^4, signature (+, +, +).
  - Units G = c = 1 unless 1/G is written explicitly; cosmological leaf radius a
    with background scalar curvature R_g = 2 sigma_2(K) = 6 / a^2.
  - Cosmological Hawking mass of a closed 2-surface S \subset \Sigma^3:
      m_{H,a}(S) = sqrt(A / (16 pi)) * (1 - (1 / (16 pi)) \int_S H^2 dA - A / (4 pi a^2)).
  - Exact rational arithmetic via fractions.Fraction where marked [exact];
    numerical quadratures and finite differences use IEEE-754 float64 with
    pre-registered tolerances below.

Pre-registered claims:
  P1 [numeric, tol 1e-10] Exact Kottler IMCF (M = 0.8, a = 10): positive roots
     r_h < R_* < r_c < a of f(R) = 1 - 2M/R - R^2/a^2 satisfy f'(R_*) = 0
     (tol 1e-11) and metric scalar curvature R_g(R) = (2/R^2)(1 - f - R f') = 6/a^2
     (tol 1e-10); along R(t) = r_h exp(t/2), m_{H,a}(S_t) computed from the
     metric area derivative H(R) = (sqrt(f)/A) dA/dR equals M across [0, t_max]
     (tol 1e-11), and throat area satisfies A_h < 4 pi a^2 / 3.
  P2 [numeric, tol 1e-9] Kottler + smooth positive matter shell (rho_0 = 0.0025
     on [2.5, 5.5]): metric scalar curvature satisfies R_g - 6/a^2 = 16 pi rho
     (tol 1e-9); Geroch IMCF integral of (sqrt(A)/(16 pi)^{3/2}) \int (R_g - 6/a^2) dA
     matches m_{H,a}(S_eq) - m_{H,a}(S_h) (tol 1e-10); strict Penrose-Nariai chain
     m_{H,a}(S_h) < m_{H,a}(S_eq) < a/(3 sqrt(3)), BGH shrinkage r_eq < r_c, and
     area ordering A_h < 4 pi a^2 / 3 < A_eq < A_c < 4 pi a^2.
  P3 [exact] Zero-symmetry E^4 Newton-flux theorem and Gauss equation: at the
     origin of a generic anisotropic cubic graph u = f(x, y, z) in E^4 with
     rational 3-jet, computing intrinsic R_g from Christoffel 2-jets of
     g_{ij} = delta_{ij} + p_i p_j and extrinsic K_{ij} = -h_{ij}/W independently
     gives R_g = 2 sigma_2(K) (diff 0) and
     W div_g(-T_1(grad u)) = W * 2 sigma_2(K) (nu . w_hat) = W * R_g (nu . w_hat) != 0
     (diff 0).
  P4 [numeric, tol 1e-10] Integrated closed-leaf Newton-flux balance on Kottler +
     matter: M_a(S_eq) - M_a(S_h) computed from surface integrals
     (1/(16 pi)) \int H_{R^3} dA - (3/(8 pi a^2)) V_flat equals the bulk integral
     (1/(16 pi)) \int_Omega (R_g - 6/a^2) (nu . w_hat) dV_g (tol 1e-10).
  P5 [numeric] Triaxial ellipsoidal throat (c_1, c_2, c_3) = (0.30, 0.36, 0.44)
     inside a = 1.0: both Minkowski surplus (1/(16 pi)) \int H dA - sqrt(A/(16 pi)) > 0
     and isoperimetric surplus -(3/(8 pi a^2)) V_flat + sqrt(A/(16 pi))(A/(4 pi a^2)) > 0,
     giving M_a(S_h) > sqrt(A_h/(16 pi))(1 - A_h/(4 pi a^2)).
  P6 [numeric, tol 1e-9] Exact closed E^4 Einstein-Straus-Flamm peanut leaf
     Sigma_ESF(M, a_1, a_2): closed forms for W_0, W_1, W_2, W_3 match direct
     Simpson quadrature of lobe + Flamm neck integrals (including W_2 neck = 0
     computed from explicit Flamm principal curvatures; rel err < 1e-9 on W_0, W_1;
     abs err < 1e-12 on W_2 neck and W_3 = 2 pi^2); IMCF Hawking mass equals M
     on the Flamm neck and increases monotonically to a_i/2 at each lobe equator.
  P7 [numeric, tol 1e-2] Peanut small-M asymptotics (M = 1e-5, a_1 = a_2 = 1):
     |Delta W_0| < 1e-6 (O(M^{5/3}), O(M) cancels), Delta W_1 matches
     (48 pi / 5)(2M)^{5/3} (rel err < 1e-2), and Delta W_2 matches -16 pi M
     (rel err < 1e-2; energy defect Delta E_leaf = -4M/G).
  P8 [numeric, tol 1e-3] Peanut non-convex 2-convex Alexandrov-Fenchel dichotomy:
     AF_1 = W_2^2 - 3 W_1 W_3 > 0 on all tested symmetric (2M/a in [0.001, 0.99])
     and asymmetric peanuts (matching +72 pi^4 a_1 a_2 at M = 1e-6, rel err < 1e-3),
     while AF_2 = W_1^2 - 3 W_0 W_2 > 0 for symmetric lobes and < 0 for asymmetric
     lobes (matching -36 pi^4 a_1 a_2 (a_1 - a_2)^2, rel err < 1e-3).
  P9 [numeric, tol 1e-7] All-orders nonlinear 3D-drifting quasi-spherical Szekeres
     leaf (§90.1): constructed from explicit smooth 3D-drifting (S(r), P(r), Q(r))
     and E(r, p, q), 3D finite-difference Christoffel scalar curvature matches
     6/a^2 + (4 m' + 12 m W.n)/(r^2 H_in) (tol 1e-7); shell mean curvature from
     metric finite difference yields drift-invariant m_{H,a}(S_r) = m_bg(r)
     (tol 1e-10), pointwise rho_Szek >= 0, exact dipole-averaged growth
     dm_{H,a}/dr = (1/(16 pi)) \int (R_Szek - 6/a^2) H_in dA (tol 1e-10), and
     closed-leaf Penrose-Nariai chain m_{H,a}(S_h) < m_{H,a}(S_r) < m_{H,a}(S_eq) < a/(3 sqrt(3)).

Controls (must violate the claimed identity/bound):
  C1 [control] Negative matter shell (rho_0 = -0.0025, R_g < 6/a^2) reverses
     Geroch monotonicity (m_{H,a}(S_eq) < m_{H,a}(S_h) and r_eq > r_c), and
     supercritical mass M = 2.0 > M_Nariai has f(R) < 0 everywhere (no horizons).
  C2 [control] Perturbing T_1^{ij} = H g^{ij} - K^{ij} to H g^{ij} + K^{ij} on
     the exact rational 3-jet gives nonzero Newton-flux residual.
  C3 [control] Non-convex overhanging torus throat (R = 0.30, r = 0.27, a = 10.0)
     violates Minkowski inequality ((1/(16 pi)) \int H dA < sqrt(A/(16 pi))) and
     M_a(S) >= sqrt(A/(16 pi))(1 - A/(4 pi a^2)).
  C4 [control] Mismatched peanut gluing radius R_bad = 1.2 R_{m,i} breaks C^{1,1}
     normal-angle continuity across the Flamm-lobe seam and gives W_3 != 2 pi^2.
  C5 [control] Excessive Szekeres drift |W| > m'/(3 m) violates pointwise
     R_Szek >= 6/a^2, and |W| > 1/r causes shell crossing H_in < 0.
"""

from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def simpson(f, a, b, n=2000):
    if n <= 0 or n % 2 != 0:
        raise ValueError("simpson requires a positive even n")
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * f(a + i * h)
    return s * h / 3.0


def solve_kottler_roots(M, a):
    """Positive roots r_h < R_* < r_c of 1 - 2M/R - R^2/a^2 = 0 for 0 < 27 M^2 < a^2."""
    if not (0.0 < 27.0 * M * M < a * a):
        raise ValueError("Kottler sub-Nariai condition 0 < 27 M^2 < a^2 required")
    R_star = (M * a * a) ** (1.0 / 3.0)

    def bisect(lo, hi):
        f_lo = 1.0 - 2.0 * M / lo - (lo * lo) / (a * a)
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            f_mid = 1.0 - 2.0 * M / mid - (mid * mid) / (a * a)
            if (f_lo <= 0.0 and f_mid <= 0.0) or (f_lo >= 0.0 and f_mid >= 0.0):
                lo, f_lo = mid, f_mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    r_h = bisect(2.0 * M, R_star)
    r_c = bisect(R_star, a)
    return r_h, R_star, r_c


def scalar_curvature_radial(f_fn, R, h=1e-3):
    """3D intrinsic scalar curvature R_g = (2/R^2)(1 - f - R f') of ds^2 = dR^2/f + R^2 dOmega^2."""
    fp = (-f_fn(R + 2.0 * h) + 8.0 * f_fn(R + h) - 8.0 * f_fn(R - h) + f_fn(R - 2.0 * h)) / (12.0 * h)
    return (2.0 / (R * R)) * (1.0 - f_fn(R) - R * fp)


def part1_imcf_kottler_and_matter():
    print("=== Part 1: Gauss-Geroch IMCF on Closed E^4 Leaves & Gibbons-Nariai Bound ===")
    a = 10.0
    M = 0.8
    r_h, R_star, r_c = solve_kottler_roots(M, a)
    f_kot = lambda R: 1.0 - 2.0 * M / R - (R * R) / (a * a)

    # P1: Kottler seam f'(R_*)=0, metric R_g = 6/a^2, IMCF m_{H,a}(S_t) == M from area derivative
    h_fd = 1e-3
    fp_seam = (
        -f_kot(R_star + 2.0 * h_fd)
        + 8.0 * f_kot(R_star + h_fd)
        - 8.0 * f_kot(R_star - h_fd)
        + f_kot(R_star - 2.0 * h_fd)
    ) / (12.0 * h_fd)
    max_Rg_err = max(
        abs(scalar_curvature_radial(f_kot, R, h=1e-3) - 6.0 / (a * a))
        for R in [r_h + 0.3, 3.0, R_star, 6.0, r_c - 0.3]
    )
    t_max = 2.0 * math.log(r_c / r_h)
    max_mHa_err = 0.0
    for k in range(1, 200):
        t = t_max * k / 200.0
        R = r_h * math.exp(0.5 * t)
        fR = f_kot(R)
        A = 4.0 * math.pi * R * R
        dA_dR = (
            -4.0 * math.pi * (R + 2.0 * h_fd) ** 2
            + 8.0 * 4.0 * math.pi * (R + h_fd) ** 2
            - 8.0 * 4.0 * math.pi * (R - h_fd) ** 2
            + 4.0 * math.pi * (R - 2.0 * h_fd) ** 2
        ) / (12.0 * h_fd)
        H_shell = (math.sqrt(fR) / A) * dA_dR
        int_H2 = H_shell * H_shell * A
        m_H = math.sqrt(A / (16.0 * math.pi)) * (1.0 - int_H2 / (16.0 * math.pi))
        m_Ha = m_H - (1.0 / (2.0 * a * a)) * ((A / (4.0 * math.pi)) ** 1.5)
        max_mHa_err = max(max_mHa_err, abs(m_Ha - M))
    # Include exact endpoints t=0 (r_h) and t=t_max (r_c) where H=0:
    for R_end in (r_h, r_c):
        A_end = 4.0 * math.pi * R_end * R_end
        m_Ha_end = math.sqrt(A_end / (16.0 * math.pi)) * (1.0 - A_end / (4.0 * math.pi * a * a))
        max_mHa_err = max(max_mHa_err, abs(m_Ha_end - M))

    A_h = 4.0 * math.pi * r_h * r_h
    A_nariai = 4.0 * math.pi * a * a / 3.0
    p1_ok = (
        r_h < R_star < r_c < a
        and abs(fp_seam) < 1e-11
        and max_Rg_err < 1e-10
        and max_mHa_err < 1e-11
        and A_h < A_nariai
    )
    check(
        "P1 Kottler IMCF: f'(R_*)=0, R_g=6/a^2, m_{H,a}(S_t)=M, A_h < 4pi a^2/3",
        p1_ok,
        f"r_h={r_h:.6f}, R_*={R_star:.6f}, r_c={r_c:.6f}, |f'(R_*)|={abs(fp_seam):.2e}, "
        f"max|R_g-6/a^2|={max_Rg_err:.2e}, max|m_Ha-M|={max_mHa_err:.2e}",
    )

    # P2: Kottler + smooth positive matter shell on [R1, R2]
    R1, R2 = 2.5, 5.5
    rho0 = 0.0025

    def make_shell(rho_amp):
        k_w = 2.0 * math.pi / (R2 - R1)

        def rho_fn(R):
            if R <= R1 or R >= R2:
                return 0.0
            s = math.sin(math.pi * (R - R1) / (R2 - R1))
            return rho_amp * s * s

        # Exact antiderivative of 2 pi rho_amp r^2 (1 - cos(k_w (r - R1))) for smooth differentiation:
        def antideriv(r):
            u = k_w * (r - R1)
            poly_part = (r ** 3) / 3.0
            trig_part = ((r * r) * math.sin(u)) / k_w + (2.0 * r * math.cos(u)) / (k_w ** 2) - (2.0 * math.sin(u)) / (k_w ** 3)
            return 2.0 * math.pi * rho_amp * (poly_part - trig_part)

        a_R1 = antideriv(R1)

        def m_enc(R):
            if R <= R1:
                return M
            hi = min(R, R2)
            return M + (antideriv(hi) - a_R1)

        return rho_fn, m_enc

    rho_pos, m_enc_pos = make_shell(rho0)
    f_mat = lambda R: 1.0 - 2.0 * m_enc_pos(R) / R - (R * R) / (a * a)
    M_tot = m_enc_pos(R2)
    M_tot_simp = M + simpson(lambda r: 4.0 * math.pi * r * r * rho_pos(r), R1, R2, n=2000)
    _, _, r_eq = solve_kottler_roots(M_tot, a)

    # Verify R_g(R) - 6/a^2 == 16 pi rho(R) directly from finite-difference derivative of f_mat(R):
    max_Rg_mat_err = 0.0
    for R_test in [2.8, 3.5, 4.0, 4.7, 5.2]:
        Rg_val = scalar_curvature_radial(f_mat, R_test, h=1e-3)
        max_Rg_mat_err = max(max_Rg_mat_err, abs((Rg_val - 6.0 / (a * a)) - 16.0 * math.pi * rho_pos(R_test)))

    # Geroch IMCF integral computed directly from metric scalar curvature R_g(R(t)) - 6/a^2:
    t1 = 2.0 * math.log(R1 / r_h)
    t2 = 2.0 * math.log(R2 / r_h)

    def geroch_integrand(t):
        R = r_h * math.exp(0.5 * t)
        A = 4.0 * math.pi * R * R
        Rg_ex = scalar_curvature_radial(f_mat, R, h=1e-3) - 6.0 / (a * a)
        return (math.sqrt(A) / ((16.0 * math.pi) ** 1.5)) * (Rg_ex * A)

    geroch_inc = simpson(geroch_integrand, t1, t2, n=1000)
    mHa_throat = 0.5 * r_h * (1.0 - (r_h / a) ** 2)
    mHa_eq = 0.5 * r_eq * (1.0 - (r_eq / a) ** 2)
    M_nariai = a / (3.0 * math.sqrt(3.0))
    geroch_err = abs((mHa_eq - mHa_throat) - geroch_inc)

    # Also verify monotonicity along sample shells:
    mHa_samples = []
    for R_s in [r_h, 2.5, 3.5, 4.5, 5.5, r_eq]:
        f_s = max(0.0, f_mat(R_s))
        A_s = 4.0 * math.pi * R_s * R_s
        mHa_samples.append(math.sqrt(A_s / (16.0 * math.pi)) * (1.0 - f_s - A_s / (4.0 * math.pi * a * a)))
    monotone_ok = all(mHa_samples[i] <= mHa_samples[i + 1] + 1e-13 for i in range(len(mHa_samples) - 1))

    p2_ok = (
        M_tot > M
        and abs(M_tot - M_tot_simp) < 1e-13
        and 27.0 * M_tot * M_tot < a * a
        and max_Rg_mat_err < 1e-9
        and geroch_err < 1e-10
        and abs(mHa_throat - M) < 1e-13
        and abs(mHa_eq - M_tot) < 1e-13
        and monotone_ok
        and mHa_throat < mHa_eq < M_nariai
        and r_eq < r_c
        and A_h < A_nariai < 4.0 * math.pi * r_eq * r_eq < 4.0 * math.pi * r_c * r_c < 4.0 * math.pi * a * a
    )
    check(
        "P2 Kottler + positive matter: R_g-6/a^2=16pi rho, Geroch IMCF integral, Penrose-Nariai & BGH",
        p2_ok,
        f"Delta M={M_tot - M:.6f}, Rg_err={max_Rg_mat_err:.2e}, geroch_err={geroch_err:.2e}, "
        f"mHa_h={mHa_throat:.5f} < mHa_eq={mHa_eq:.5f} < M_Nar={M_nariai:.5f}, r_eq={r_eq:.6f} < r_c={r_c:.6f}",
    )

    # C1 [control]: negative matter shell reverses monotonicity & expands equator; M > M_Nariai has no horizons
    _, m_enc_neg = make_shell(-rho0)
    M_neg = m_enc_neg(R2)
    _, _, r_eq_neg = solve_kottler_roots(M_neg, a)
    mHa_eq_neg = 0.5 * r_eq_neg * (1.0 - (r_eq_neg / a) ** 2)
    M_super = 2.0  # 27 M^2 = 108 > a^2 = 100
    max_f_super = max(1.0 - 2.0 * M_super / R - (R * R) / (a * a) for R in [0.5 + 0.1 * k for k in range(120)])
    c1_ok = (mHa_eq_neg < mHa_throat) and (r_eq_neg > r_c) and (max_f_super < 0.0)
    check(
        "C1 [control] Negative matter reverses IMCF/BGH; M > M_Nariai has no real horizons",
        c1_ok,
        f"neg shell: mHa_eq={mHa_eq_neg:.5f} < mHa_h={mHa_throat:.5f}, r_eq_neg={r_eq_neg:.6f} > r_c={r_c:.6f}; "
        f"M={M_super}: max f(R)={max_f_super:.4f} < 0",
    )


def part2_nonspherical_E4_newton_flux():
    print("\n=== Part 2: Zero-Symmetry E^4 Newton-Flux Theorem (Exact Rational Jet) & Triaxial Ellipsoid ===")
    # P3: Generic anisotropic cubic graph u = f(x, y, z) in E^4, exact rational 2-jet algebra
    p = [Fr(2, 3), Fr(-1, 2), Fr(3, 5)]
    h = [
        [Fr(5, 7), Fr(-2, 5), Fr(1, 3)],
        [Fr(-2, 5), Fr(3, 4), Fr(4, 9)],
        [Fr(1, 3), Fr(4, 9), Fr(-7, 6)],
    ]
    t_vals = {
        (0, 0, 0): Fr(3, 5),  (0, 0, 1): Fr(-1, 4), (0, 0, 2): Fr(2, 7),
        (0, 1, 1): Fr(5, 6),  (0, 1, 2): Fr(-3, 8), (0, 2, 2): Fr(1, 2),
        (1, 1, 1): Fr(-2, 3), (1, 1, 2): Fr(4, 5),  (1, 2, 2): Fr(-5, 9),
        (2, 2, 2): Fr(7, 8),
    }

    def f3(i, j, k):
        return t_vals[tuple(sorted((i, j, k)))]

    # 1-jet algebra: (v0, [dv/dx0, dv/dx1, dv/dx2])
    def j_add(a, b):
        return (a[0] + b[0], [a[1][m] + b[1][m] for m in range(3)])

    def j_sub(a, b):
        return (a[0] - b[0], [a[1][m] - b[1][m] for m in range(3)])

    def j_mul(a, b):
        return (a[0] * b[0], [a[0] * b[1][m] + a[1][m] * b[0] for m in range(3)])

    def j_div(a, b):
        inv = Fr(1) / b[0]
        inv2 = inv * inv
        return (a[0] * inv, [(a[1][m] * b[0] - a[0] * b[1][m]) * inv2 for m in range(3)])

    jp = [(p[i], [h[i][m] for m in range(3)]) for i in range(3)]
    jh = [[(h[i][j], [f3(i, j, m) for m in range(3)]) for j in range(3)] for i in range(3)]

    jW2 = (Fr(1), [Fr(0), Fr(0), Fr(0)])
    for i in range(3):
        jW2 = j_add(jW2, j_mul(jp[i], jp[i]))

    jginv = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            base = (Fr(1 if i == j else 0), [Fr(0), Fr(0), Fr(0)])
            jginv[i][j] = j_sub(base, j_div(j_mul(jp[i], jp[j]), jW2))

    jKhat = [[(Fr(-1) * jh[i][j][0], [Fr(-1) * x for x in jh[i][j][1]]) for j in range(3)] for i in range(3)]
    jKm = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = (Fr(0), [Fr(0), Fr(0), Fr(0)])
            for a_idx in range(3):
                acc = j_add(acc, j_mul(jginv[i][a_idx], jKhat[a_idx][j]))
            jKm[i][j] = acc

    jHhat = j_add(j_add(jKm[0][0], jKm[1][1]), jKm[2][2])

    def build_newton_flux(sign_K):
        jT = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                term = (Fr(0), [Fr(0), Fr(0), Fr(0)])
                for a_idx in range(3):
                    term = j_add(term, j_mul(jginv[j][a_idx], jKm[i][a_idx]))
                if sign_K == -1:
                    jT[i][j] = j_sub(j_mul(jHhat, jginv[i][j]), term)
                else:
                    jT[i][j] = j_add(j_mul(jHhat, jginv[i][j]), term)
        jWV = []
        for i in range(3):
            acc = (Fr(0), [Fr(0), Fr(0), Fr(0)])
            for j in range(3):
                acc = j_sub(acc, j_mul(jT[i][j], jp[j]))
            jWV.append(acc)
        return sum(jWV[i][1][i] for i in range(3))

    lhs_exact = build_newton_flux(-1)
    trK2_0 = sum(jKm[i][j][0] * jKm[j][i][0] for i in range(3) for j in range(3))
    two_sig2_exact = (jHhat[0] * jHhat[0] - trK2_0) / jW2[0]

    # Independently compute intrinsic scalar curvature R_g from Christoffel 2-jets of g_{ij} = delta_{ij} + p_i p_j:
    ginv0 = [[jginv[i][j][0] for j in range(3)] for i in range(3)]
    dginv0 = [[[jginv[i][j][1][k] for j in range(3)] for i in range(3)] for k in range(3)]
    dg = [[[h[i][k] * p[j] + p[i] * h[j][k] for j in range(3)] for i in range(3)] for k in range(3)]
    ddg = [
        [
            [
                [
                    f3(i, k, l) * p[j] + h[i][k] * h[j][l] + h[i][l] * h[j][k] + p[i] * f3(j, k, l)
                    for j in range(3)
                ]
                for i in range(3)
            ]
            for l in range(3)
        ]
        for k in range(3)
    ]
    Gam = [
        [
            [
                Fr(1, 2) * sum(ginv0[a_i][m] * (dg[b_i][m][c_i] + dg[c_i][m][b_i] - dg[m][b_i][c_i]) for m in range(3))
                for c_i in range(3)
            ]
            for b_i in range(3)
        ]
        for a_i in range(3)
    ]
    dGam = [
        [
            [
                [
                    Fr(1, 2)
                    * sum(
                        dginv0[s_i][a_i][m] * (dg[b_i][m][c_i] + dg[c_i][m][b_i] - dg[m][b_i][c_i])
                        + ginv0[a_i][m] * (ddg[s_i][b_i][m][c_i] + ddg[s_i][c_i][m][b_i] - ddg[s_i][m][b_i][c_i])
                        for m in range(3)
                    )
                    for c_i in range(3)
                ]
                for b_i in range(3)
            ]
            for a_i in range(3)
        ]
        for s_i in range(3)
    ]
    Ric = [[Fr(0)] * 3 for _ in range(3)]
    for b_i in range(3):
        for d_i in range(3):
            val = Fr(0)
            for a_i in range(3):
                val += dGam[a_i][a_i][b_i][d_i] - dGam[d_i][a_i][b_i][a_i]
                for e_i in range(3):
                    val += Gam[a_i][a_i][e_i] * Gam[e_i][b_i][d_i] - Gam[a_i][d_i][e_i] * Gam[e_i][b_i][a_i]
            Ric[b_i][d_i] = val
    Rg_intrinsic = sum(ginv0[i][j] * Ric[i][j] for i in range(3) for j in range(3))

    p3_ok = (lhs_exact == two_sig2_exact) and (Rg_intrinsic == two_sig2_exact) and (lhs_exact != 0)
    check(
        "P3 Exact rational E^4 3-jet Gauss & Newton-flux identity",
        p3_ok,
        f"W*div_g(-T_1 grad u) = 2*sigma_2(K) = R_g = {lhs_exact}, "
        f"gauss_diff={Rg_intrinsic - two_sig2_exact}, flux_diff={lhs_exact - two_sig2_exact}",
    )

    # C2 [control]: perturbed Newton tensor H g^{ij} + K^{ij} breaks identity
    lhs_bad = build_newton_flux(+1)
    c2_res = lhs_bad - two_sig2_exact
    check(
        "C2 [control] Perturbed Newton tensor H g^{ij} + K^{ij} breaks flux identity",
        c2_res != Fr(0),
        f"residual = {c2_res} != 0",
    )

    # P4: Integrated closed-leaf Newton-flux balance on Kottler + matter (from surface & metric integrals)
    a = 10.0
    M = 0.8
    R1, R2, rho0 = 2.5, 5.5, 0.0025
    r_h, _, _ = solve_kottler_roots(M, a)
    k_w = 2.0 * math.pi / (R2 - R1)

    def antideriv_p4(r):
        u = k_w * (r - R1)
        poly_part = (r ** 3) / 3.0
        trig_part = ((r * r) * math.sin(u)) / k_w + (2.0 * r * math.cos(u)) / (k_w ** 2) - (2.0 * math.sin(u)) / (k_w ** 3)
        return 2.0 * math.pi * rho0 * (poly_part - trig_part)

    a_R1_p4 = antideriv_p4(R1)

    def m_enc(R):
        if R <= R1:
            return M
        hi = min(R, R2)
        return M + (antideriv_p4(hi) - a_R1_p4)

    f_mat = lambda R: 1.0 - 2.0 * m_enc(R) / R - (R * R) / (a * a)
    M_tot = m_enc(R2)
    _, _, r_eq = solve_kottler_roots(M_tot, a)

    # Surface functional M_a(S) = (1/(16 pi)) int_S H_{R^3} dA - (3/(8 pi a^2)) V_flat(S) for sphere S(R):
    def Ma_sphere(R):
        int_H_R3 = (2.0 / R) * (4.0 * math.pi * R * R)
        V_flat = (4.0 / 3.0) * math.pi * (R ** 3)
        return int_H_R3 / (16.0 * math.pi) - (3.0 / (8.0 * math.pi * a * a)) * V_flat

    # Bulk integral (1/(16 pi)) int_Omega (R_g - 6/a^2) (nu . w_hat) dV_g with nu.w_hat = sqrt(f), dV_g = 4 pi R^2 dR / sqrt(f):
    def bulk_integrand(R):
        fR = f_mat(R)
        nu_w = math.sqrt(fR)
        Rg_ex = scalar_curvature_radial(f_mat, R, h=1e-3) - 6.0 / (a * a)
        return (1.0 / (16.0 * math.pi)) * Rg_ex * nu_w * (4.0 * math.pi * R * R / nu_w)

    bulk_flux = simpson(bulk_integrand, R1, R2, n=1000)
    surf_diff = Ma_sphere(r_eq) - Ma_sphere(r_h)
    p4_err = abs(surf_diff - bulk_flux)
    check(
        "P4 Integrated closed-leaf Newton-flux balance M_a(S_eq) - M_a(S_h) = bulk flux",
        p4_err < 1e-10,
        f"surf_diff={surf_diff:.10f}, bulk_flux={bulk_flux:.10f}, err={p4_err:.2e}",
    )

    # P5: Triaxial ellipsoidal throat (0.30, 0.36, 0.44) inside a = 1.0
    a_ell = 1.0
    c1, c2, c3 = 0.30, 0.36, 0.44
    V_flat = (4.0 / 3.0) * math.pi * c1 * c2 * c3
    Nth, Nph = 80, 160
    dth = math.pi / Nth
    dph = 2.0 * math.pi / Nph
    A_ell = 0.0
    int_H_ell = 0.0
    for i in range(Nth):
        th = (i + 0.5) * dth
        sth, cth = math.sin(th), math.cos(th)
        for j in range(Nph):
            ph = (j + 0.5) * dph
            sph, cph = math.sin(ph), math.cos(ph)
            nx = sth * cph / c1
            ny = sth * sph / c2
            nz = cth / c3
            L2 = nx * nx + ny * ny + nz * nz
            L = math.sqrt(L2)
            dA = (c1 * c2 * c3) * L * sth * dth * dph
            H_val = (1.0 / L) * (1.0 / c1**2 + 1.0 / c2**2 + 1.0 / c3**2) - (1.0 / (L2 * L)) * (
                (nx / c1) ** 2 + (ny / c2) ** 2 + (nz / c3) ** 2
            )
            A_ell += dA
            int_H_ell += H_val * dA

    mink_lhs = int_H_ell / (16.0 * math.pi)
    mink_rhs = math.sqrt(A_ell / (16.0 * math.pi))
    iso_lhs = -(3.0 / (8.0 * math.pi * a_ell * a_ell)) * V_flat
    iso_rhs = -mink_rhs * (A_ell / (4.0 * math.pi * a_ell * a_ell))
    Ma_ell = mink_lhs + iso_lhs
    penrose_rhs = mink_rhs + iso_rhs
    check(
        "P5 Triaxial ellipsoid throat: positive Minkowski & isoperimetric surpluses",
        mink_lhs > mink_rhs and iso_lhs > iso_rhs and Ma_ell > penrose_rhs,
        f"Minkowski surplus={mink_lhs - mink_rhs:+.6e}, Iso surplus={iso_lhs - iso_rhs:+.6e}, "
        f"M_a={Ma_ell:.6f} > Penrose_RHS={penrose_rhs:.6f}",
    )

    # C3 [control]: Overhanging non-convex torus throat (R_maj=0.30, r_min=0.27, a=10.0)
    R_maj, r_min, a_tor = 0.30, 0.27, 10.0
    Nu_t = 400
    du_t = 2.0 * math.pi / Nu_t
    A_tor = 0.0
    int_H_tor = 0.0
    for i in range(Nu_t):
        u = (i + 0.5) * du_t
        cu = math.cos(u)
        dA_u = 2.0 * math.pi * r_min * (R_maj + r_min * cu) * du_t
        H_u = (1.0 / r_min) + cu / (R_maj + r_min * cu)
        A_tor += dA_u
        int_H_tor += H_u * dA_u
    V_tor = 2.0 * (math.pi ** 2) * R_maj * (r_min ** 2)
    tor_mink_lhs = int_H_tor / (16.0 * math.pi)
    tor_mink_rhs = math.sqrt(A_tor / (16.0 * math.pi))
    Ma_tor = tor_mink_lhs - (3.0 / (8.0 * math.pi * a_tor * a_tor)) * V_tor
    pen_tor = tor_mink_rhs * (1.0 - A_tor / (4.0 * math.pi * a_tor * a_tor))
    check(
        "C3 [control] Non-convex overhanging torus violates Minkowski & M_a throat bound",
        (tor_mink_lhs < tor_mink_rhs) and (Ma_tor < pen_tor),
        f"Minkowski diff={tor_mink_lhs - tor_mink_rhs:+.6e} < 0, M_a={Ma_tor:.6f} < Penrose_RHS={pen_tor:.6f}",
    )


def part3_einstein_straus_flamm_peanut():
    print("\n=== Part 3: Closed E^4 Einstein-Straus-Flamm Peanut Leaf Sigma_ESF(M, a_1, a_2) ===")

    def peanut_quermass_exact(M, a1, a2):
        W0 = W1 = W2 = W3 = 0.0
        for a in (a1, a2):
            if not (0.0 < 2.0 * M < a):
                raise ValueError("Requires 0 < 2M < a")
            s = (2.0 * M / a) ** (1.0 / 3.0)
            c0 = math.asin(s)
            c = math.cos(c0)
            vol_lobe = 2.0 * math.pi * (a ** 3) * (math.pi - c0 + s * c)
            W0 += vol_lobe
            W1 += (3.0 / a) * vol_lobe
            W2 += (3.0 / (a * a)) * vol_lobe
            W3 += (1.0 / (a ** 3)) * vol_lobe
            W0_hn = math.pi * (a ** 3) * (
                (4.0 / 3.0) * (s ** 3) * c
                + (5.0 / 3.0) * (s ** 5) * c
                + (5.0 / 2.0) * (s ** 7) * c
                + (5.0 / 2.0) * (s ** 9) * math.log((1.0 + c) / s)
            )
            W1_hn = 8.0 * math.pi * M * a * c * (1.0 + 2.0 * s * s)
            W2_hn = 0.0
            W3_hn = -2.0 * math.pi * (0.5 * math.pi - c0 + s * c)
            W0 += W0_hn
            W1 += W1_hn
            W2 += W2_hn
            W3 += W3_hn
        return W0, W1, W2, W3

    # P6: Cross-check closed forms vs direct Simpson quadrature of lobe + Flamm neck (incl. W_2 from principal curvatures)
    max_w0_rel = 0.0
    max_w1_rel = 0.0
    max_w2_neck_abs = 0.0
    max_w3_abs = 0.0
    for (M, a1, a2) in [(0.15, 1.0, 1.0), (0.35, 1.0, 2.5), (0.05, 1.2, 3.0)]:
        W0_ex, W1_ex, W2_ex, W3_ex = peanut_quermass_exact(M, a1, a2)
        W0_num = W1_num = W2_neck_num = W3_num = 0.0
        for a in (a1, a2):
            s = (2.0 * M / a) ** (1.0 / 3.0)
            c0 = math.asin(s)
            c = math.cos(c0)
            vol_lobe = 2.0 * math.pi * (a ** 3) * (math.pi - c0 + s * c)
            # Flamm neck parametrized by normal angle alpha in [c0, pi/2]:
            # R(alpha) = 2M / sin^2(alpha), ds/dalpha = 4M / sin^3(alpha), dV = 4 pi R^2 ds = 64 pi M^3 / sin^7(alpha) dalpha
            # Principal curvatures: k_alpha = -sin^3(alpha)/(4M), k_th = k_ph = +sin^3(alpha)/(2M)
            def w2_integrand(al):
                sa = math.sin(al)
                k_al = -(sa ** 3) / (4.0 * M)
                k_ang = (sa ** 3) / (2.0 * M)
                sig2 = 2.0 * k_al * k_ang + k_ang * k_ang
                dV = 64.0 * math.pi * (M ** 3) / (sa ** 7)
                return sig2 * dV

            W0_num += vol_lobe + simpson(lambda al: 64.0 * math.pi * (M ** 3) / (math.sin(al) ** 7), c0, 0.5 * math.pi, n=2000)
            W1_num += (3.0 / a) * vol_lobe + simpson(lambda al: 48.0 * math.pi * (M ** 2) / (math.sin(al) ** 4), c0, 0.5 * math.pi, n=2000)
            W2_neck_num += simpson(w2_integrand, c0, 0.5 * math.pi, n=2000)
            W3_num += (1.0 / (a ** 3)) * vol_lobe - simpson(lambda al: 4.0 * math.pi * (math.sin(al) ** 2), c0, 0.5 * math.pi, n=2000)
        max_w0_rel = max(max_w0_rel, abs(W0_ex - W0_num) / W0_ex)
        max_w1_rel = max(max_w1_rel, abs(W1_ex - W1_num) / W1_ex)
        max_w2_neck_abs = max(max_w2_neck_abs, abs(W2_neck_num))
        max_w3_abs = max(max_w3_abs, abs(W3_ex - 2.0 * math.pi ** 2), abs(W3_ex - W3_num))

    # IMCF Hawking mass check along peanut (M=0.15, a1=1.0, a2=2.0):
    M_im, a1_im, a2_im = 0.15, 1.0, 2.0
    mH_neck_err = 0.0
    lobe_ok = True
    for a_l in (a1_im, a2_im):
        Rm = (2.0 * M_im * a_l * a_l) ** (1.0 / 3.0)
        for R in [2.0 * M_im, 0.5 * (2.0 * M_im + Rm), Rm]:
            fR = max(0.0, 1.0 - 2.0 * M_im / R)
            mH = 0.5 * R * (1.0 - fR)
            mH_neck_err = max(mH_neck_err, abs(mH - M_im))
        c0 = math.asin((2.0 * M_im / a_l) ** (1.0 / 3.0))
        chis = [c0 + (0.5 * math.pi - c0) * k / 20.0 for k in range(21)]
        mH_lobe = [0.5 * a_l * (math.sin(ch) ** 3) for ch in chis]
        lobe_ok = (
            lobe_ok
            and abs(mH_lobe[0] - M_im) < 1e-14
            and abs(mH_lobe[-1] - 0.5 * a_l) < 1e-14
            and all(mH_lobe[i] < mH_lobe[i + 1] for i in range(len(mH_lobe) - 1))
        )

    p6_ok = (
        max_w0_rel < 1e-9
        and max_w1_rel < 1e-9
        and max_w2_neck_abs < 1e-12
        and max_w3_abs < 1e-12
        and mH_neck_err < 1e-14
        and lobe_ok
    )
    check(
        "P6 Peanut leaf closed forms vs quadrature (W_0..W_3) & IMCF m_H growth",
        p6_ok,
        f"W0_rel={max_w0_rel:.2e}, W1_rel={max_w1_rel:.2e}, W2_neck={max_w2_neck_abs:.2e}, "
        f"W3_err={max_w3_abs:.2e}, mH_neck_err={mH_neck_err:.2e}",
    )

    # P7: Small-M asymptotics (M = 1e-5, a1 = a2 = 1.0)
    M_tiny = 1e-5
    W0_t, W1_t, W2_t, _ = peanut_quermass_exact(M_tiny, 1.0, 1.0)
    dW0 = W0_t - 4.0 * math.pi ** 2
    dW1 = W1_t - 12.0 * math.pi ** 2
    dW2 = W2_t - 12.0 * math.pi ** 2
    want_dW1 = (48.0 * math.pi / 5.0) * ((2.0 * M_tiny) ** (5.0 / 3.0))
    want_dW2 = -16.0 * math.pi * M_tiny
    rel_dW1 = abs(dW1 - want_dW1) / want_dW1
    rel_dW2 = abs(dW2 - want_dW2) / abs(want_dW2)
    check(
        "P7 Peanut small-M asymptotics: O(M) cancel in W_0,W_1; Delta W_2 = -16 pi M",
        abs(dW0) < 1e-6 and rel_dW1 < 1e-2 and rel_dW2 < 1e-2,
        f"|dW0|={abs(dW0):.2e}, dW1_rel={rel_dW1:.2e}, dW2_rel={rel_dW2:.2e}",
    )

    # P8: Non-convex 2-convex Alexandrov-Fenchel dichotomy
    min_AF1_sym = float("inf")
    min_AF2_sym = float("inf")
    for ratio in [0.001, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99]:
        W0, W1, W2, W3 = peanut_quermass_exact(0.5 * ratio, 1.0, 1.0)
        min_AF1_sym = min(min_AF1_sym, W2 * W2 - 3.0 * W1 * W3)
        min_AF2_sym = min(min_AF2_sym, W1 * W1 - 3.0 * W0 * W2)

    min_AF1_asym = float("inf")
    max_AF2_asym = -float("inf")
    for (M_v, a1, a2) in [(0.001, 1.0, 3.0), (0.1, 1.0, 4.0), (0.45, 1.0, 10.0), (0.49, 1.0, 100.0)]:
        W0, W1, W2, W3 = peanut_quermass_exact(M_v, a1, a2)
        min_AF1_asym = min(min_AF1_asym, W2 * W2 - 3.0 * W1 * W3)
        max_AF2_asym = max(max_AF2_asym, W1 * W1 - 3.0 * W0 * W2)

    W0_lim, W1_lim, W2_lim, W3_lim = peanut_quermass_exact(1e-6, 1.0, 3.0)
    af1_lim = W2_lim ** 2 - 3.0 * W1_lim * W3_lim
    af2_lim = W1_lim ** 2 - 3.0 * W0_lim * W2_lim
    af1_target = 72.0 * (math.pi ** 4) * 3.0
    af2_target = -36.0 * (math.pi ** 4) * 3.0 * 4.0
    rel_af1 = abs(af1_lim - af1_target) / af1_target
    rel_af2 = abs(af2_lim - af2_target) / abs(af2_target)
    p8_ok = (
        min_AF1_sym > 0.0
        and min_AF2_sym > 0.0
        and min_AF1_asym > 0.0
        and max_AF2_asym < 0.0
        and rel_af1 < 1e-3
        and rel_af2 < 1e-3
    )
    check(
        "P8 Peanut AF dichotomy: AF1 > 0 everywhere; AF2 > 0 (sym) vs AF2 < 0 (asym)",
        p8_ok,
        f"min_AF1_sym={min_AF1_sym:.3f}, min_AF1_asym={min_AF1_asym:.3f}, "
        f"max_AF2_asym={max_AF2_asym:.3f}, lim_rel=({rel_af1:.2e}, {rel_af2:.2e})",
    )

    # C4 [control]: Mismatched gluing radius R_bad = 1.2 * R_{m,i} breaks C^{1,1} angle match & W_3 = 2 pi^2
    M_c, a1_c, a2_c = 0.15, 1.0, 1.5
    W3_bad = 0.0
    max_angle_jump = 0.0
    for a_c in (a1_c, a2_c):
        Rm_good = (2.0 * M_c * a_c * a_c) ** (1.0 / 3.0)
        R_bad = 1.2 * Rm_good
        sin_lobe = R_bad / a_c
        sin_flamm = math.sqrt(2.0 * M_c / R_bad)
        max_angle_jump = max(max_angle_jump, abs(sin_lobe - sin_flamm))
        c_lobe = math.asin(sin_lobe)
        c_flamm = math.asin(sin_flamm)
        W3_bad += 2.0 * math.pi * (math.pi - c_lobe + math.sin(c_lobe) * math.cos(c_lobe))
        W3_bad -= 2.0 * math.pi * (0.5 * math.pi - c_flamm + math.sin(c_flamm) * math.cos(c_flamm))
    W3_bad_err = abs(W3_bad - 2.0 * math.pi ** 2)
    check(
        "C4 [control] Mismatched peanut gluing radius breaks C^{1,1} slope & W_3 = 2 pi^2",
        max_angle_jump > 0.1 and W3_bad_err > 1.0,
        f"max|sin_lobe - sin_flamm|={max_angle_jump:.4f}, |W3_bad - 2pi^2|={W3_bad_err:.4f}",
    )


def part4_nonlinear_szekeres_all_orders():
    print("\n=== Part 4: All-Orders Nonlinear Szekeres Leaf (§90.1) & Closed-Leaf Penrose Bound ===")
    a = 10.0
    M = 0.8
    mu = 0.15
    r_h, _, _ = solve_kottler_roots(M, a)

    def m_bg(r):
        x = r - r_h
        return M + mu * (x * x) / (1.0 + 0.5 * x * x)

    def dm_bg(r):
        x = r - r_h
        return mu * 2.0 * x / ((1.0 + 0.5 * x * x) ** 2)

    def k_fn(r):
        return 2.0 * m_bg(r) / r + (r * r) / (a * a)

    lo, hi = 4.0, a
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if k_fn(mid) < 1.0:
            lo = mid
        else:
            hi = mid
    r_eq = 0.5 * (lo + hi)

    # Explicit global smooth 3D-drifting Szekeres functions S(r), P(r), Q(r) and exact derivatives:
    # Modulated by g_w(r) = (1 + 0.5 (r - r_h)^2)^(-2) so |W(r)| < 0.25 m'(r)/(3 m(r)) everywhere on [r_h+0.4, r_eq-0.3].
    def szek_SPQ_and_d(r, scale=1.0):
        x = r - r_h
        q_den = 1.0 + 0.5 * x * x
        gw = 1.0 / (q_den * q_den)
        dgw = -2.0 * x / (q_den ** 3)
        S = 1.0 + scale * 0.0025 * gw * math.sin(0.5 * r)
        dS = scale * 0.0025 * (dgw * math.sin(0.5 * r) + 0.5 * gw * math.cos(0.5 * r))
        P = scale * 0.0035 * gw * math.sin(0.7 * r)
        dP = scale * 0.0035 * (dgw * math.sin(0.7 * r) + 0.7 * gw * math.cos(0.7 * r))
        Q = scale * 0.0030 * gw * math.cos(1.1 * r)
        dQ = scale * 0.0030 * (dgw * math.cos(1.1 * r) - 1.1 * gw * math.sin(1.1 * r))
        return S, P, Q, dS, dP, dQ

    def E_and_dE_szek(r, p, q, scale=1.0):
        S, P, Q, dS, dP, dQ = szek_SPQ_and_d(r, scale)
        D = (p - P) ** 2 + (q - Q) ** 2
        E = 0.5 * (D + S * S) / S
        dE = 0.5 * (-dS * D / (S * S) + dS) - (dP * (p - P) + dQ * (q - Q)) / S
        return E, dE

    def W_from_SPQ(r, scale=1.0):
        S, _, _, dS, dP, dQ = szek_SPQ_and_d(r, scale)
        return (dP / S, dQ / S, dS / S)

    def szek_metric_3d(r, p, q, scale=1.0):
        E0, dE_dr = E_and_dE_szek(r, p, q, scale)
        Hin = 1.0 - r * (dE_dr / E0)
        grr = (Hin * Hin) / (1.0 - k_fn(r))
        gang = (r * r) / (E0 * E0)
        return [[grr, 0.0, 0.0], [0.0, gang, 0.0], [0.0, 0.0, gang]]

    def scalar_curvature_3d_fd(r, p, q, scale=1.0, h=1e-4):
        coords = (r, p, q)

        def g_at(c):
            return szek_metric_3d(c[0], c[1], c[2], scale=scale)

        g0 = g_at(coords)
        ginv0 = [[1.0 / g0[i][i] if i == j else 0.0 for j in range(3)] for i in range(3)]

        # 1st and 2nd derivatives via central differences:
        dg = [[[0.0] * 3 for _ in range(3)] for _ in range(3)]
        ddg = [[[[0.0] * 3 for _ in range(3)] for _ in range(3)] for _ in range(3)]
        for k in range(3):
            cp = list(coords)
            cm = list(coords)
            cp[k] += h
            cm[k] -= h
            gp, gm = g_at(cp), g_at(cm)
            for i in range(3):
                dg[k][i][i] = (gp[i][i] - gm[i][i]) / (2.0 * h)
                ddg[k][k][i][i] = (gp[i][i] - 2.0 * g0[i][i] + gm[i][i]) / (h * h)
        for k in range(3):
            for l in range(k + 1, 3):
                cpp, cpm, cmp_, cmm = list(coords), list(coords), list(coords), list(coords)
                cpp[k] += h; cpp[l] += h
                cpm[k] += h; cpm[l] -= h
                cmp_[k] -= h; cmp_[l] += h
                cmm[k] -= h; cmm[l] -= h
                gpp, gpm, gmp, gmm = g_at(cpp), g_at(cpm), g_at(cmp_), g_at(cmm)
                for i in range(3):
                    val = (gpp[i][i] - gpm[i][i] - gmp[i][i] + gmm[i][i]) / (4.0 * h * h)
                    ddg[k][l][i][i] = ddg[l][k][i][i] = val

        dginv = [[[-(ginv0[i][i] ** 2) * dg[k][i][i] if i == j else 0.0 for j in range(3)] for i in range(3)] for k in range(3)]
        Gam = [
            [
                [0.5 * ginv0[a_i][a_i] * (dg[b_i][a_i][c_i] + dg[c_i][a_i][b_i] - dg[a_i][b_i][c_i]) for c_i in range(3)]
                for b_i in range(3)
            ]
            for a_i in range(3)
        ]
        dGam = [
            [
                [
                    [
                        0.5
                        * (
                            dginv[s_i][a_i][a_i] * (dg[b_i][a_i][c_i] + dg[c_i][a_i][b_i] - dg[a_i][b_i][c_i])
                            + ginv0[a_i][a_i] * (ddg[s_i][b_i][a_i][c_i] + ddg[s_i][c_i][a_i][b_i] - ddg[s_i][a_i][b_i][c_i])
                        )
                        for c_i in range(3)
                    ]
                    for b_i in range(3)
                ]
                for a_i in range(3)
            ]
            for s_i in range(3)
        ]
        R_sc = 0.0
        for b_i in range(3):
            ric_bb = 0.0
            for a_i in range(3):
                ric_bb += dGam[a_i][a_i][b_i][b_i] - dGam[b_i][a_i][b_i][a_i]
                for e_i in range(3):
                    ric_bb += Gam[a_i][a_i][e_i] * Gam[e_i][b_i][b_i] - Gam[a_i][b_i][e_i] * Gam[e_i][b_i][a_i]
            R_sc += ginv0[b_i][b_i] * ric_bb
        return R_sc

    # Verify 3D Christoffel scalar curvature against closed form at generic off-axis points (r, p, q):
    max_R3d_err = 0.0
    for (r_pt, p_pt, q_pt) in [(2.5, 0.7, -0.4), (4.0, -0.5, 1.1), (6.5, 0.3, 0.8)]:
        R3d_num = scalar_curvature_3d_fd(r_pt, p_pt, q_pt, scale=1.0, h=1e-4)
        S, P, Q, _, _, _ = szek_SPQ_and_d(r_pt, scale=1.0)
        u_s, v_s = (p_pt - P) / S, (q_pt - Q) / S
        den_s = 1.0 + u_s * u_s + v_s * v_s
        nx, ny, nz = 2.0 * u_s / den_s, 2.0 * v_s / den_s, (u_s * u_s + v_s * v_s - 1.0) / den_s
        Wx, Wy, Wz = W_from_SPQ(r_pt, scale=1.0)
        Wdotn = Wx * nx + Wy * ny + Wz * nz
        Hin = 1.0 + r_pt * Wdotn
        R3d_closed = 6.0 / (a * a) + (4.0 * dm_bg(r_pt) + 12.0 * m_bg(r_pt) * Wdotn) / (r_pt * r_pt * Hin)
        max_R3d_err = max(max_R3d_err, abs(R3d_num - R3d_closed))

    # 2D quadrature over S^2: compute shell mean curvature H from finite difference of sqrt(det h(r,p,q))!
    Nu, Nph = 60, 48
    du = 2.0 / Nu
    dph = 2.0 * math.pi / Nph
    max_mHa_inv_err = 0.0
    max_dm_err = 0.0
    min_rho_szek = float("inf")
    min_Hin = float("inf")
    prev_mHa = -1.0
    hr_fd = 1e-3

    for r in [r_h + 0.4, 2.5, 4.0, 5.5, 7.0, r_eq - 0.3]:
        kv = k_fn(r)
        mv = m_bg(r)
        dmv = dm_bg(r)
        S, P, Q, _, _, _ = szek_SPQ_and_d(r, scale=1.0)
        Wx, Wy, Wz = W_from_SPQ(r, scale=1.0)
        int_H2 = 0.0
        int_R_excess_Hin = 0.0
        # Midpoint rule in u = cos(theta) avoids poles where stereographic p,q diverge:
        for i in range(Nu):
            u = -1.0 + (i + 0.5) * du
            cth = u
            sth = math.sqrt(max(0.0, 1.0 - u * u))
            for j in range(Nph):
                ph = (j + 0.5) * dph
                nx, ny, nz = sth * math.cos(ph), sth * math.sin(ph), cth
                u_s = nx / (1.0 - nz)
                v_s = ny / (1.0 - nz)
                p_pt = P + S * u_s
                q_pt = Q + S * v_s
                E0, dE_dr = E_and_dE_szek(r, p_pt, q_pt, scale=1.0)
                Ep1, _ = E_and_dE_szek(r + hr_fd, p_pt, q_pt, scale=1.0)
                Em1, _ = E_and_dE_szek(r - hr_fd, p_pt, q_pt, scale=1.0)
                Ep2, _ = E_and_dE_szek(r + 2.0 * hr_fd, p_pt, q_pt, scale=1.0)
                Em2, _ = E_and_dE_szek(r - 2.0 * hr_fd, p_pt, q_pt, scale=1.0)
                Hin = 1.0 - r * (dE_dr / E0)
                min_Hin = min(min_Hin, Hin)
                # Area density sqrt(det h) = r^2 / E^2 differentiated via 4th-order FD in r at fixed (p, q):
                sq_h0 = (r * r) / (E0 * E0)
                sq_hp1 = ((r + hr_fd) ** 2) / (Ep1 * Ep1)
                sq_hm1 = ((r - hr_fd) ** 2) / (Em1 * Em1)
                sq_hp2 = ((r + 2.0 * hr_fd) ** 2) / (Ep2 * Ep2)
                sq_hm2 = ((r - 2.0 * hr_fd) ** 2) / (Em2 * Em2)
                dsq_h_dr = (-sq_hp2 + 8.0 * sq_hp1 - 8.0 * sq_hm1 + sq_hm2) / (12.0 * hr_fd)
                N_lapse = Hin / math.sqrt(1.0 - kv)
                H_shell = (1.0 / (N_lapse * sq_h0)) * dsq_h_dr
                dA = (r * r) * du * dph
                int_H2 += (H_shell * H_shell) * dA
                Wdotn = Wx * nx + Wy * ny + Wz * nz
                R_ex = (4.0 * dmv + 12.0 * mv * Wdotn) / (r * r * Hin)
                min_rho_szek = min(min_rho_szek, R_ex / (16.0 * math.pi))
                int_R_excess_Hin += R_ex * Hin * dA

        A_r = 4.0 * math.pi * r * r
        mHa_r = math.sqrt(A_r / (16.0 * math.pi)) * (1.0 - int_H2 / (16.0 * math.pi) - A_r / (4.0 * math.pi * a * a))
        max_mHa_inv_err = max(max_mHa_inv_err, abs(mHa_r - mv))
        dm_from_R = int_R_excess_Hin / (16.0 * math.pi)
        max_dm_err = max(max_dm_err, abs(dm_from_R - dmv))
        if mHa_r <= prev_mHa:
            prev_mHa = float("inf")
        else:
            prev_mHa = mHa_r

    mHa_h = 0.5 * r_h * (1.0 - (r_h / a) ** 2)
    mHa_eq = 0.5 * r_eq * (1.0 - (r_eq / a) ** 2)
    M_nariai = a / (3.0 * math.sqrt(3.0))
    p9_ok = (
        max_R3d_err < 1e-7
        and min_Hin > 0.5
        and min_rho_szek >= 0.0
        and max_mHa_inv_err < 1e-10
        and max_dm_err < 1e-10
        and prev_mHa < float("inf")
        and mHa_h < mHa_eq < M_nariai
    )
    check(
        "P9 Nonlinear 3D Szekeres leaf: 3D Ricci, drift-invariant m_{H,a}, dipole cancel & Penrose bound",
        p9_ok,
        f"R3d_err={max_R3d_err:.2e}, min_rho={min_rho_szek:.4e}, mHa_err={max_mHa_inv_err:.2e}, "
        f"dm_err={max_dm_err:.2e}, {mHa_h:.5f} < {mHa_eq:.5f} < {M_nariai:.5f}",
    )

    # C5 [control]: Excessive drift violates R_Szek >= 6/a^2 (scale=50) and causes shell crossing H_in < 0 (scale=500)
    r_ctrl = 2.5
    Wx_e, Wy_e, Wz_e = W_from_SPQ(r_ctrl, scale=50.0)
    Wnorm_e = math.sqrt(Wx_e * Wx_e + Wy_e * Wy_e + Wz_e * Wz_e)
    Hin_back_e = 1.0 - r_ctrl * Wnorm_e
    R_ex_back_e = (4.0 * dm_bg(r_ctrl) - 12.0 * m_bg(r_ctrl) * Wnorm_e) / (r_ctrl * r_ctrl * Hin_back_e)

    Wx_x, Wy_x, Wz_x = W_from_SPQ(r_ctrl, scale=500.0)
    Wnorm_x = math.sqrt(Wx_x * Wx_x + Wy_x * Wy_x + Wz_x * Wz_x)
    Hin_back_x = 1.0 - r_ctrl * Wnorm_x
    check(
        "C5 [control] Excessive Szekeres drift violates R_Szek >= 6/a^2 and causes shell crossing",
        (Hin_back_e > 0.0 and R_ex_back_e < 0.0) and (Hin_back_x < 0.0),
        f"scale=50: H_in={Hin_back_e:.4f}, R_Szek-6/a^2={R_ex_back_e:.4e} < 0; "
        f"scale=500: H_in={Hin_back_x:.4f} < 0",
    )


if __name__ == "__main__":
    part1_imcf_kottler_and_matter()
    part2_nonspherical_E4_newton_flux()
    part3_einstein_straus_flamm_peanut()
    part4_nonlinear_szekeres_all_orders()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
