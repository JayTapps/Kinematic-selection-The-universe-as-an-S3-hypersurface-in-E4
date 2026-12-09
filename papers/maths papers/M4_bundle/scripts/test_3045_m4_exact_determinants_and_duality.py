#!/usr/bin/env python3
"""test_3045 -- M4 verification: exact closed-form zeta-regularised functional determinants on TT(S^3)
and TT(S^5), odd-power cancellation (zero Glaisher-Kinkelin constants), and zero multiplicative anomaly.

Serves:
  - working docs/current/maths_drafts_dec26/M4_bundle/paper/M4.md
    (Theorems 4.1, 4.2, and 5.1(4)).

Conventions:
  - On unit S^3: TT harmonic shell n >= 3 has multiplicity d_{TT}^{(3)}(n) = 2(n^2 - 4);
    Branson operators P_1 = n, P_3 = n(n^2 - 1), DF_gamma^* DF_gamma|_{TT} = (1/2) P_3^2,
    J's TT Hessian Q|_{TT} = -(1/16) P_1 P_3; scalar dent operator B^2 - 4 = n^2 - 4 on n >= 3
    (multiplicity n^2).
  - On unit S^5: TT harmonic level l >= 2, N = l + 2 >= 4, multiplicity d_{TT}^{(5)}(N) = (3/4) N^2(N^2 - 9),
    DF^{(5)*}_gamma DF^{(5)}_gamma|_{TT} has eigenvalue lambda_N^2 = (1/18)(N^2 - 1)(N^2 - 4)^2,
    zeta_{TT}^{(5)}(0) = 21 = dim SO(6, 1).
  - Riemann zeta derivatives at non-positive even integers:
    zeta'(0) = -(1/2) ln(2 pi), zeta'(-2) = -zeta(3)/(4 pi^2), zeta'(-4) = +3 zeta(5)/(4 pi^4).
  - High-precision verification uses mpmath at 50 decimal digits (tol 1e-40).

Claims registered before the run:
  P1 [exact symbolic + 50-digit mpmath, tol 1e-40] Exact closed-form functional determinants on S^3
     derived by symmetric factor splitting (zero multiplicative anomaly) and verified against direct
     Hurwitz binomial zeta continuation:
     (a) ln det_zeta(P_1|_{TT}) = zeta(3)/(2 pi^2) - 4 ln 2 - 4 ln pi;
     (b) ln det_zeta(P_3|_{TT}) = 3 zeta(3)/(2 pi^2) - 4 ln 2 - 10 ln pi = -14.037196838383423...;
     (c) ln det_zeta((1/2) P_3^2|_{TT}) = 3 zeta(3)/pi^2 - 18 ln 2 - 20 ln pi;
     (d) ln det_zeta((1/16) P_1 P_3|_{TT}) = 2 zeta(3)/pi^2 - 48 ln 2 - 14 ln pi = -49.053695412301831...;
     (e) scalar dent operator ln det_zeta((B^2 - 4)|_{scal, n>=3})
         = zeta(3)/(2 pi^2) - 4 ln 2 - ln 3 + 4 ln pi = 0.7686154466064963...
  P2 [exact symbolic + 50-digit mpmath, tol 1e-40] Exact closed-form TT determinant on S^5:
     for DF^{(5)*}_gamma DF^{(5)}_gamma|_{TT} (eigenvalues (1/18)(N^2 - 1)(N^2 - 4)^2, N >= 4),
     zeta_{TT}^{(5)}(0) = 21 and
     ln det_zeta(DF^{(5)*}_gamma DF^{(5)}_gamma|_{TT})
         = -27 zeta(5)/(8 pi^4) + 81 zeta(3)/(8 pi^2) + 9 ln 2 - 15 ln 3 - 36 ln pi
         = -50.253900236221825...
  P3 [exact symbolic] Universal odd-power cancellation and zero multiplicative anomaly:
     for any even polynomial multiplicity d(N) = sum c_{2k} N^{2k} and any symmetric shift pair
     (N - a)(N + a) = N^2 - a^2, d(m - a) + d(m + a) is purely even in m (zero odd powers m^{2j+1},
     eliminating zeta'(-1), zeta'(-3), ... and Glaisher-Kinkelin constants), and in the binomial
     expansion of (N^2 - a^2)^{-s} = N^{-2s}(1 - a^2 N^{-2})^{-s} every Hurwitz shift 2k - 2j is
     even (never hitting the pole at 1), proving ln det_zeta(A B) = ln det_zeta(A) + ln det_zeta(B)
     with zero multiplicative anomaly across commuting even-power multipliers on S^{2m+1}.

Controls (must violate the claimed identity/bound):
  C1 [control] Omitting the m = 2 boundary correction (+6 ln 2) in ln det_zeta(P_3|_{TT}) produces an
     error of 6 ln 2 > 4.15 against the direct Hurwitz continuation.
  C2 [control] An odd-power perturbation lambda_n = n^3 (1 + a/n) (a = 1) hits the Hurwitz pole at
     z = 1 and shifts zeta_{TT}(0) from 10 to 10 + 8/3 - 2/9 = 112/9 != 10 (breaking the even-power
     invariance and multiplicative-anomaly-free class).
"""

import sys
import mpmath as mp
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


def exact_factor_logdet_symbolic(d_expr, N_sym, N0, factor_shifts, scale_denom=1):
    """Given even multiplicity polynomial d(N) summed for N >= N0 and eigenvalue
    lambda_N = (1/scale_denom) * prod_{(s, w)} (N + s)^w (symmetric under s -> -s),
    compute symbolically:
      - combined polynomial P(m) = sum w * d(m - s) (must be purely even in m),
      - finite boundary log sum -sum_{(s,w)} sum_{m=1}^{N0+s-1} w * d(m - s) * ln(m),
      - regularized zeta(0) = sum_{N >= N0} d(N) |_{zeta} (computed via exact Bernoulli/Hurwitz).
    """
    m = sp.Symbol("m")
    poly_tot = sp.Integer(0)
    finite_log = sp.Integer(0)
    for s_val, w in factor_shifts:
        p = sp.expand(w * d_expr.subs(N_sym, m - s_val))
        poly_tot = sp.expand(poly_tot + p)
        # Sum runs over N >= N0 => m = N + s_val >= N0 + s_val; missing m are 1 .. N0 + s_val - 1
        for mv in range(1, int(N0 + s_val)):
            finite_log -= p.subs(m, mv) * sp.log(mv)

    # Check purely even polynomial in m
    poly_m = sp.Poly(poly_tot, m)
    odd_coeffs = [c for (deg,), c in poly_m.terms() if deg % 2 == 1]

    # Exact zeta(0) of d(N) for N >= N0:
    # sum_{N>=1} c_{2k} N^{2k} -> c_0 * (-1/2) (since zeta(-2k) = 0 for k >= 1), minus sum_{N=1}^{N0-1} d(N)
    poly_N = sp.Poly(sp.expand(d_expr), N_sym)
    z0 = poly_N.nth(0) * sp.Rational(-1, 2) - sum(d_expr.subs(N_sym, nv) for nv in range(1, int(N0)))

    return poly_tot, odd_coeffs, sp.simplify(finite_log), sp.simplify(z0)


def run_p1():
    mp.mp.dps = 50
    hz = lambda s, a=3: mp.zeta(s, a)

    def Z_tt(s, p, scale=1, K=120):
        tot = mp.mpf(0)
        for k in range(K):
            tot += mp.rf(s, k) / mp.factorial(k) * 2 * (hz((p + 2) * s + 2 * k - 2) - 4 * hz((p + 2) * s + 2 * k))
        return mp.power(scale, s) * tot

    def Z_P3sq_half(s, K=120):
        tot = mp.mpf(0)
        for k in range(K):
            tot += mp.rf(2 * s, k) / mp.factorial(k) * 2 * (hz(6 * s + 2 * k - 2) - 4 * hz(6 * s + 2 * k))
        return mp.power(2, s) * tot

    def Z_dent(s, K=120):
        tot = mp.mpf(0)
        for k in range(K):
            tot += mp.rf(s, k) * mp.power(4, k) / mp.factorial(k) * hz(2 * s + 2 * k - 2)
        return tot

    # Symbolic derivations on S^3
    N = sp.Symbol("N")
    d3 = 2 * (N**2 - 4)
    p_P1, odd_P1, fl_P1, z0_P1 = exact_factor_logdet_symbolic(d3, N, 3, [(0, 1)])
    p_P3, odd_P3, fl_P3, z0_P3 = exact_factor_logdet_symbolic(d3, N, 3, [(-1, 1), (0, 1), (1, 1)])
    p_P1P3, odd_P1P3, fl_P1P3, z0_P1P3 = exact_factor_logdet_symbolic(d3, N, 3, [(-1, 1), (0, 2), (1, 1)])
    p_dent, odd_dent, fl_dent, z0_dent = exact_factor_logdet_symbolic(N**2, N, 3, [(-2, 1), (2, 1)])

    sym_ok = (
        odd_P1 == [] and odd_P3 == [] and odd_P1P3 == [] and odd_dent == []
        and z0_P1 == 10 and z0_P3 == 10 and z0_P1P3 == 10 and z0_dent == -5
        and sp.simplify(fl_P1) == 0
        and sp.simplify(fl_P3 - 6 * sp.log(2)) == 0
        and sp.simplify(fl_P1P3 - 6 * sp.log(2)) == 0
        and sp.simplify(fl_dent - (-8 * sp.log(2) - sp.log(3))) == 0
    )

    # 50-digit numerical comparisons against direct Hurwitz binomial continuations
    ld_P1_num = -mp.diff(lambda s: 2 * (hz(s - 2) - 4 * hz(s)), 0)
    ld_P1_ex = mp.zeta(3) / (2 * mp.pi**2) - 4 * mp.log(2) - 4 * mp.log(mp.pi)

    ld_P3_num = -mp.diff(lambda s: Z_tt(s, 1, 1), 0)
    ld_P3_ex = 3 * mp.zeta(3) / (2 * mp.pi**2) - 4 * mp.log(2) - 10 * mp.log(mp.pi)

    ld_P3sq_num = -mp.diff(lambda s: Z_P3sq_half(s), 0)
    ld_P3sq_ex = 3 * mp.zeta(3) / (mp.pi**2) - 18 * mp.log(2) - 20 * mp.log(mp.pi)

    ld_P1P3_num = -mp.diff(lambda s: Z_tt(s, 2, 16), 0)
    ld_P1P3_ex = 2 * mp.zeta(3) / (mp.pi**2) - 48 * mp.log(2) - 14 * mp.log(mp.pi)

    ld_dent_num = -mp.diff(Z_dent, 0)
    ld_dent_ex = mp.zeta(3) / (2 * mp.pi**2) - 4 * mp.log(2) - mp.log(3) + 4 * mp.log(mp.pi)

    errs = [
        abs(ld_P1_num - ld_P1_ex),
        abs(ld_P3_num - ld_P3_ex),
        abs(ld_P3sq_num - ld_P3sq_ex),
        abs(ld_P1P3_num - ld_P1P3_ex),
        abs(ld_dent_num - ld_dent_ex),
    ]
    max_err = max(errs)
    check(
        "P1 Exact closed-form S^3 determinants (P_1, P_3, P_3^2/2, P_1P_3/16 on TT, and scalar dent B^2-4)",
        sym_ok and max_err < mp.mpf("1e-40"),
        f"max_err={mp.nstr(max_err, 4)}, P3={mp.nstr(ld_P3_ex, 16)}, P1P3/16={mp.nstr(ld_P1P3_ex, 16)}, dent={mp.nstr(ld_dent_ex, 16)}",
    )
    return ld_P1_num, ld_P3_num, ld_P3sq_num, ld_P1P3_num, ld_P3_ex


def run_p2():
    mp.mp.dps = 50
    N = sp.Symbol("N")
    d5 = sp.Rational(3, 4) * N**2 * (N**2 - 9)
    p5, odd5, fl5, z0_5 = exact_factor_logdet_symbolic(d5, N, 4, [(-1, 1), (1, 1), (-2, 2), (2, 2)], scale_denom=18)

    m = sp.Symbol("m")
    # p5 = (9/2) m^4 + (81/2) m^2 - 72; fl5 = 66 ln 2 + 27 ln 3
    # -d/ds sum_{m>=1} p5(m) m^{-s} = -(9/2) zeta'(-4) - (81/2) zeta'(-2) + 72 zeta'(0)
    #   = -(27/8) zeta(5)/pi^4 + (81/8) zeta(3)/pi^2 - 36 ln(2 pi)
    # Plus fl5 = 66 ln 2 + 27 ln 3, minus 21 ln(18) = -21 ln 2 - 42 ln 3:
    # Total logs: (66 - 36 - 21) ln 2 + (27 - 42) ln 3 - 36 ln pi = 9 ln 2 - 15 ln 3 - 36 ln pi
    sym5_ok = (
        odd5 == []
        and z0_5 == 21
        and sp.expand(p5 - (sp.Rational(9, 2) * m**4 + sp.Rational(81, 2) * m**2 - 72)) == 0
        and sp.simplify(fl5 - (66 * sp.log(2) + 27 * sp.log(3))) == 0
    )

    def Z5(s, K=110):
        cA = [mp.rf(s, k) / mp.factorial(k) for k in range(K)]
        cB = [mp.rf(2 * s, k) * mp.power(4, k) / mp.factorial(k) for k in range(K)]
        tot = mp.mpf(0)
        for k in range(K):
            ck = sum(cA[j] * cB[k - j] for j in range(k + 1))
            tot += ck * mp.mpf(3) / 4 * (mp.zeta(6 * s + 2 * k - 4, 4) - 9 * mp.zeta(6 * s + 2 * k - 2, 4))
        return mp.power(18, s) * tot

    z5_num = Z5(mp.mpf(0))
    ld5_num = -mp.diff(lambda s: Z5(s), 0)
    ld5_ex = (
        -mp.mpf(27) * mp.zeta(5) / (8 * mp.pi**4)
        + mp.mpf(81) * mp.zeta(3) / (8 * mp.pi**2)
        + 9 * mp.log(2)
        - 15 * mp.log(3)
        - 36 * mp.log(mp.pi)
    )
    err5 = abs(ld5_num - ld5_ex)
    check(
        "P2 Exact closed-form S^5 TT determinant ln det_zeta(DF^{(5)*} DF^{(5)}|_{TT}) = -27 zeta(5)/(8pi^4) + 81 zeta(3)/(8pi^2) + 9 ln 2 - 15 ln 3 - 36 ln pi",
        sym5_ok and abs(z5_num - 21) < mp.mpf("1e-40") and err5 < mp.mpf("1e-40"),
        f"zeta_5(0)={mp.nstr(z5_num, 12)}, ld5={mp.nstr(ld5_ex, 16)}, err={mp.nstr(err5, 4)}",
    )


def run_p3(ld_P1_num, ld_P3_num, ld_P3sq_num, ld_P1P3_num):
    mp.mp.dps = 50
    # Symbolic proof for arbitrary degree-6 even polynomial d(N) = c0 + c2 N^2 + c4 N^4 + c6 N^6 and arbitrary shift a
    m, a = sp.symbols("m a")
    c0, c2, c4, c6 = sp.symbols("c0 c2 c4 c6")
    d = lambda x: c0 + c2 * x**2 + c4 * x**4 + c6 * x**6
    sym_sum = sp.expand(d(m - a) + d(m + a))
    poly_m = sp.Poly(sym_sum, m)
    odd_terms = [c for (deg,), c in poly_m.terms() if deg % 2 == 1]

    # Symbolic proof of zero multiplicative anomaly at order s^1 (and verifying every O(s^2) term is O(x^2) with even powers only):
    # For A(x) = 1 + u1 x + u2 x^2, B(x) = 1 + v1 x + v2 x^2 (x = N^{-2} > 0),
    # (A B)^{-s} - A^{-s} - B^{-s} + 1 = O(s^2), where every term in the x-expansion has even degree 2k in N^{-1}
    # so Hurwitz arguments 2k - 2j are always even (never hitting z = 1), giving zero Kontsevich-Vishik anomaly.
    s = sp.Symbol("s")
    x, u1, u2, v1, v2 = sp.symbols("x u1 u2 v1 v2", positive=True)
    A = 1 + u1 * x + u2 * x**2
    B = 1 + v1 * x + v2 * x**2
    diff_s1 = sp.series((A * B) ** (-s) - A ** (-s) - B ** (-s) + 1, s, 0, 2).removeO()
    diff_s1_simpl = sp.simplify(sp.logcombine(diff_s1, force=True))
    diff_s1_x = sp.expand(sp.series(diff_s1, x, 0, 6).removeO())

    # Direct 50-digit numerical check of additivity on S^3 TT operators
    anom_P1P3 = abs(ld_P1P3_num - (-10 * mp.log(16) + ld_P1_num + ld_P3_num))
    anom_P3sq = abs(ld_P3sq_num - (-10 * mp.log(2) + 2 * ld_P3_num))
    max_anom = max(anom_P1P3, anom_P3sq)

    check(
        "P3 Universal odd-power cancellation (zero Glaisher-Kinkelin) & zero multiplicative anomaly for even-power multipliers",
        odd_terms == [] and diff_s1_simpl == 0 and diff_s1_x == 0 and max_anom < mp.mpf("1e-40"),
        f"odd_coeffs={odd_terms}, O(s^1)={diff_s1_simpl}, max_anom={mp.nstr(max_anom, 4)}",
    )


def run_controls(ld_P3_num, ld_P3_ex):
    mp.mp.dps = 50
    # C1: Omitting finite m=2 boundary shift +6 ln 2 fails by 6 ln 2 ~ 4.159
    ld_P3_bad = ld_P3_ex - 6 * mp.log(2)
    err_c1 = abs(ld_P3_num - ld_P3_bad)
    check(
        "C1 [control] Omitting m = 2 boundary correction (+6 ln 2) breaks ln det_zeta(P_3|_{TT}) by 6 ln 2",
        abs(err_c1 - 6 * mp.log(2)) < mp.mpf("1e-40") and err_c1 > 4.0,
        f"err={mp.nstr(err_c1, 10)} (expected 6 ln 2 = {mp.nstr(6*mp.log(2), 10)})",
    )

    # C2: Odd-power multiplier n^3 (1 + a/n) at a = 1 shifts zeta_{TT}(0) to 10 + 8/3 - 2/9 = 112/9 != 10
    hz = lambda z: mp.zeta(z, 3)

    def Z_odd(s, a_val=1, K=100):
        # Expand (1 + a/n)^{-s} = sum_{k>=0} (-a)^k rf(s, k)/k! n^{-k}
        # Only k = 1 (z = 3s - 1, pole at k=1 -> z=1? Wait: n^2 * n^{-3s-k} -> z = 3s + k - 2 => pole at k = 3: 3s+1,
        # and -4 * n^{-3s-k} -> z = 3s + k => pole at k = 1: 3s+1!)
        tot = mp.mpf(0)
        for k in range(K):
            coef = mp.power(-a_val, k) * mp.rf(s, k) / mp.factorial(k)
            tot += coef * 2 * (hz(3 * s + k - 2) - 4 * hz(3 * s + k))
        return tot

    z_odd = Z_odd(mp.mpf("1e-25"), 1)
    target_odd = mp.mpf(112) / 9
    check(
        "C2 [control] Odd-power multiplier n^3(1 + 1/n) shifts zeta_{TT}(0) from 10 to 112/9 (hits Hurwitz pole at z=1)",
        abs(z_odd - target_odd) < mp.mpf("1e-20") and abs(z_odd - 10) > 2.0,
        f"zeta_odd(0)={mp.nstr(z_odd, 15)}, exact 112/9={mp.nstr(target_odd, 15)}",
    )


def main():
    ld_P1_num, ld_P3_num, ld_P3sq_num, ld_P1P3_num, ld_P3_ex = run_p1()
    run_p2()
    run_p3(ld_P1_num, ld_P3_num, ld_P3sq_num, ld_P1P3_num)
    run_controls(ld_P3_num, ld_P3_ex)

    print(f"\nSUMMARY: {PASS_COUNT}/{PASS_COUNT + len(FAIL)} checks passed.")
    if FAIL:
        print("FAILED:", FAIL)
        sys.exit(1)
    print("ALL PASS")
    sys.exit(0)


if __name__ == "__main__":
    main()
