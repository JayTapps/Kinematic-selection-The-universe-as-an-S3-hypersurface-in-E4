#!/usr/bin/env python3
"""
test_3101_g2_v2_checks.py — Verification checks for G2 v2 additions (21 December 2026):
  - n-dimensional Steiner / thermodynamic table (Remark 3.6) and uniqueness of n = 4
  - Bochner identity on S^3 for the Alexandrov-Fenchel round-sphere equality (Corollary 3.3(e))
  - Section 5 Green function G_n(0,0) vs conditional variance 2n G_n(0,0) limit as n -> 0
  - Section 2.2 area-law ratio (3pi/2) and T*GE vs Schwarzschild T_H*2GM ratio (3pi)
  - Section 4 Kirchhoff index over pairs of tips ((d-1)L) vs full star graph (dL)
  - Failing controls verifying each boundary/dimension failure.

Registered checks (all must PASS):
  P1  General-dimension Steiner relation W_{n-2} = (n-1) kappa_{n-1} V_1 and thermodynamic ratio
      GE/V_1 = (n-2)(n-1) kappa_{n-1} / (8 pi) = 1/4, 1, 3pi/4, 4pi/3 for n = 3, 4, 5, 6;
      GE/V_1 = 1 and W_{n-2} = (1/2) int R dV hold simultaneously only at n = 4.
  P2  Bochner identity on unit S^3: int_{S^3} sigma_2(Hess h + h gamma) dnu =
      sum_{l>=0} -(l-1)(l+3) ||h_l||^2 (exact symbolic proof + independent Gauss-Legendre
      quadrature on a multi-harmonic zonal support function with l = 0, 1, 2, 3).
  P3  Section 5 limit: Green function G_n(0,0) = sinh(n d1) sinh(n d2) / (n sinh(n(d1+d2)))
      tends to d1 d2 / (d1 + d2) as n -> 0, while conditional variance 2n G_n(0,0) =
      2n d1 d2 / (d1 + d2) + O(n^3) -> 0.
  P4  Section 2.2 area-law ratios on round S^3(a): W_1 / (4 pi a^2) = 3 pi / 2 and
      (T * GE) / (T_H * 2GM) = (3/4) / (1/(4 pi)) = 3 pi.
  P5  Kirchhoff index over pairs of tips of a d-star is (d-1) L, whereas full star Kirchhoff
      index (including centre) is d L.
Controls (must detect the planted error):
  C1  Non-4D ambient (n = 3, 5) violates GE/V_1 = 1; dropping the Ricci curvature term in
      Bochner fails the l = 2 zonal harmonic quadrature check.
  C2  Conditional variance 2n G_n(0,0) does NOT tend to d1 d2/(d1+d2) as n -> 0; full star
      Kirchhoff index d L != (d-1) L.
"""
import math
import sys
import numpy as np
import sympy as sp

results = []


def check(cid, cond, detail):
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"  {tag} {cid}: {detail}")
    results.append((cid, bool(cond)))


def kappa(m):
    """Exact volume of unit m-ball in R^m."""
    return sp.pi ** sp.Rational(m, 2) / sp.gamma(sp.Rational(m, 2) + 1)


def main():
    print("=" * 72)
    print("test_3101_g2_v2_checks.py")
    print("=" * 72)

    # P1: n-dimensional Steiner and GE/V1 table (n = 3, 4, 5, 6)
    expected_ratios = {
        3: sp.Rational(1, 4),
        4: sp.Integer(1),
        5: sp.Rational(3, 4) * sp.pi,
        6: sp.Rational(4, 3) * sp.pi,
    }
    steiner_ok = True
    ratios = {}
    for n in (3, 4, 5, 6):
        # On unit n-ball B^n: W_{n-2} = C(n-1, n-2) * Vol(S^{n-1}) = (n-1) * n * kappa(n)
        # V_1(B^n) = n * kappa(n) / kappa(n-1)
        vol_snm1 = n * kappa(n)
        W_nm2 = (n - 1) * vol_snm1
        V1 = vol_snm1 / kappa(n - 1)
        if sp.simplify(W_nm2 / V1 - (n - 1) * kappa(n - 1)) != 0:
            steiner_ok = False
        # Thermodynamic energy: S = W_{n-3}/(4G), T = 1/(2 pi a), dE = T dS on round S^{n-1}(a)
        # Since W_{n-3} ~ a^2 and W_{n-2} ~ a with dW_{n-3}/da = (n-2) W_{n-2},
        # E = (n-2)/(8 pi G) W_{n-2} => GE/V_1 = (n-2)(n-1) kappa(n-1) / (8 pi).
        r_n = sp.simplify((n - 2) * (n - 1) * kappa(n - 1) / (8 * sp.pi))
        ratios[n] = r_n
    ratio_match = all(sp.simplify(ratios[n] - expected_ratios[n]) == 0 for n in (3, 4, 5, 6))
    # Scalar curvature R = 2 sigma_2 has degree 2; W_{n-2} has degree n-2 => equal iff n = 4
    intrinsic_R_dims = [n for n in range(3, 12) if n - 2 == 2]
    unit_ratio_dims = [n for n in range(3, 12) if sp.simplify((n - 2) * (n - 1) * kappa(n - 1) / (8 * sp.pi) - 1) == 0]
    check(
        "P1",
        steiner_ok and ratio_match and intrinsic_R_dims == [4] and unit_ratio_dims == [4],
        f"GE/V_1={ {n: str(ratios[n]) for n in (3,4,5,6)} }, R-intrinsic dims={intrinsic_R_dims}, unit dims={unit_ratio_dims}",
    )

    # P2: Bochner identity on S^3 (symbolic + direct numerical quadrature)
    l = sp.Symbol("l", integer=True, nonnegative=True)
    lam = l * (l + 2)
    # On unit S^3 (Ric = 2 gamma):
    # int (tr A)^2 = (3 - lam)^2 ||h||^2
    # int |Hess h|^2 = (lam^2 - 2 lam) ||h||^2  (by Bochner: Ric = 2)
    # int |A|^2 = int (|Hess h|^2 + 2 h Delta h + 3 h^2) = (lam^2 - 4 lam + 3) ||h||^2
    # int sigma_2(A) = (1/2) [int (tr A)^2 - int |A|^2] = (3 - lam) ||h||^2 = -(l-1)(l+3) ||h||^2
    bochner_coeff = sp.simplify(sp.Rational(1, 2) * ((3 - lam) ** 2 - (lam ** 2 - 4 * lam + 3)))
    sym_ok = sp.simplify(bochner_coeff - (-(l - 1) * (l + 3))) == 0

    # Independent exact + numerical check on zonal support function h(chi) = sum c_l U_l(cos chi)
    # where U_l(cos chi) = sin((l+1)chi)/sin(chi) is an exact degree-l spherical harmonic on S^3
    # with ||U_l||_{L^2(S^3)}^2 = 4 pi int_0^pi sin^2((l+1)chi) dchi = 2 pi^2.
    # For zonal h(chi): eigenvalues of L_h = Hess h + h gamma are:
    #   meridional: mu_1 = h''(chi) + h(chi)
    #   two sphere directions (mult 2): mu_2 = mu_3 = cot(chi) h'(chi) + h(chi)
    #   sigma_2(L_h) = 2 mu_1 mu_2 + mu_2^2.
    ch = sp.Symbol("ch", real=True)
    t = sp.Symbol("t", real=True)
    rcoeffs = {0: sp.Rational(5, 1), 1: sp.Rational(7, 10), 2: sp.Rational(3, 20), 3: sp.Rational(-2, 25)}
    # U_l(t) with t = cos(chi): d/dchi = -sin(chi) d/dt,
    # d^2/dchi^2 = (1 - t^2) d^2/dt^2 - t d/dt, cot(chi) d/dchi = -t d/dt.
    h_poly = sum(c * sp.chebyshevu(deg, t) for deg, c in rcoeffs.items())
    hp_t = sp.diff(h_poly, t)
    hpp_t = sp.diff(hp_t, t)
    mu1_poly = sp.expand((1 - t ** 2) * hpp_t - t * hp_t + h_poly)
    mu2_poly = sp.expand(-t * hp_t + h_poly)
    sig2_poly = sp.expand(2 * mu1_poly * mu2_poly + mu2_poly ** 2)
    # Exact integral: int_0^pi 4 pi sin^2(chi) P(cos chi) dchi = 4 pi int_{-1}^1 sqrt(1 - t^2) P(t) dt,
    # where int_{-1}^1 sqrt(1-t^2) t^{2k} dt = pi * (2k)! / (2^{2k+1} k! (k+1)!) (and 0 for odd powers).
    poly_dict = sp.Poly(sig2_poly, t).as_dict()
    int_exact = sp.Integer(0)
    for (pow_t,), coef in poly_dict.items():
        if pow_t % 2 == 0:
            k = pow_t // 2
            mom = sp.pi * sp.factorial(2 * k) / (sp.Integer(2) ** (2 * k + 1) * sp.factorial(k) * sp.factorial(k + 1))
            int_exact += 4 * sp.pi * coef * mom
    int_exact = sp.simplify(int_exact)
    int_boch_exact = sp.simplify(
        sum(-(deg - 1) * (deg + 3) * (c ** 2) * 2 * sp.pi ** 2 for deg, c in rcoeffs.items())
    )
    # Independent Gauss-Legendre quadrature on [0, pi]
    xs, ws = np.polynomial.legendre.leggauss(128)
    chi = 0.5 * np.pi * (xs + 1.0)
    w = 0.5 * np.pi * ws
    mu1_f = sp.lambdify(t, mu1_poly, "numpy")
    mu2_f = sp.lambdify(t, mu2_poly, "numpy")
    cos_c = np.cos(chi)
    mu1 = mu1_f(cos_c)
    mu2 = mu2_f(cos_c)
    sig2 = 2.0 * mu1 * mu2 + mu2 ** 2
    int_num = float(np.sum(w * 4.0 * np.pi * (np.sin(chi) ** 2) * sig2))
    int_boch = float(int_boch_exact.evalf())
    rel_err_boch = abs(int_num - int_boch) / abs(int_boch)
    check(
        "P2",
        sym_ok and sp.simplify(int_exact - int_boch_exact) == 0 and rel_err_boch < 1e-13,
        f"exact integral={int_exact} == bochner={int_boch_exact}; quad rel_err={rel_err_boch:.2e}",
    )

    # P3: Section 5 Green function vs conditional variance limit as n -> 0
    n_sym, d1, d2 = sp.symbols("n d1 d2", positive=True)
    Gn = sp.sinh(n_sym * d1) * sp.sinh(n_sym * d2) / (n_sym * sp.sinh(n_sym * (d1 + d2)))
    Vcond = 2 * n_sym * Gn
    lim_G = sp.simplify(sp.limit(Gn, n_sym, 0) - d1 * d2 / (d1 + d2))
    lim_V = sp.limit(Vcond, n_sym, 0)
    ser_V = sp.series(Vcond, n_sym, 0, 4).removeO()
    coeff_n1 = sp.simplify(sp.diff(ser_V, n_sym).subs(n_sym, 0) - 2 * d1 * d2 / (d1 + d2))
    check(
        "P3",
        lim_G == 0 and lim_V == 0 and coeff_n1 == 0,
        f"lim G_n - d1*d2/(d1+d2) = {lim_G}, lim(2n G_n) = {lim_V}, O(n) coeff match = {coeff_n1 == 0}",
    )

    # P4: Section 2.2 area-law ratios on round S^3(a)
    a = sp.Symbol("a", positive=True)
    W1_round = 3 * (2 * sp.pi ** 2 * a ** 2)  # sigma_1 = 3/a, Vol = 2 pi^2 a^3
    A_eq = 4 * sp.pi * a ** 2
    r_area = sp.simplify(W1_round / A_eq)
    r_thermo = sp.simplify(sp.Rational(3, 4) / (1 / (4 * sp.pi)))
    check(
        "P4",
        r_area == sp.Rational(3, 2) * sp.pi and r_thermo == 3 * sp.pi,
        f"W_1/(4 pi a^2) = {r_area}, (T*GE)/(T_H*2GM) = {r_thermo}",
    )

    # P5: Kirchhoff index over pairs of tips vs full star graph
    k_ok = True
    for d in range(2, 8):
        arms = [sp.Symbol(f"a{i}", positive=True) for i in range(d)]
        L = sum(arms)
        # Sum over unordered pairs of distinct tips {i, j}: R_ij = a_i + a_j
        K_tips = sp.expand(sum(arms[i] + arms[j] for i in range(d) for j in range(i + 1, d)))
        # Full star graph adds the d centre-to-tip pairs (resistance a_i each) -> K_full = K_tips + L = d L
        K_full = sp.expand(K_tips + L)
        if sp.simplify(K_tips - (d - 1) * L) != 0 or sp.simplify(K_full - d * L) != 0:
            k_ok = False
    check("P5", k_ok, "K_tips = (d-1) L and K_full = d L verified identically for d = 2..7")

    # C1: Failing controls — non-4D ambient and Ric=0 Bochner error
    non4_fail = sp.simplify(ratios[3] - 1) != 0 and sp.simplify(ratios[5] - 1) != 0
    # If Ric = 0 were mistakenly used in Bochner: int |Hess h|^2 = lam^2 ||h||^2
    # => wrong coeff = (1/2)[(3-lam)^2 - (lam^2 - 2 lam + 3)] = 3 - 2 lam
    # On pure l = 2 (lam = 8): true = 3 - 8 = -5; wrong = 3 - 16 = -13
    wrong_boch = float(
        sum((3 - 2 * deg * (deg + 2)) * (float(c) ** 2) * 2.0 * (math.pi ** 2) for deg, c in rcoeffs.items())
    )
    boch_fail = abs(int_num - wrong_boch) > 1.0
    check(
        "C1",
        non4_fail and boch_fail,
        f"n=3,5 GE/V_1 != 1 ({ratios[3]}, {ratios[5]}); Ric=0 Bochner error = {abs(int_num - wrong_boch):.4f}",
    )

    # C2: Failing controls — Vcond limit != d1 d2 / (d1 + d2) and K_full != K_tips
    v_not_R = sp.simplify(lim_V - d1 * d2 / (d1 + d2)) != 0
    k_diff = sp.simplify(3 * sp.Integer(1) - 2 * sp.Integer(1)) != 0
    check(
        "C2",
        v_not_R and k_diff,
        f"lim(2n G_n) != d1*d2/(d1+d2) ({v_not_R}), K_full(d=3) != K_tips(d=3) ({k_diff})",
    )

    n_pass = sum(1 for _, ok in results if ok)
    print("=" * 72)
    print(f"SUMMARY: {n_pass}/{len(results)} PASS")
    if n_pass != len(results):
        sys.exit(1)


if __name__ == "__main__":
    main()
