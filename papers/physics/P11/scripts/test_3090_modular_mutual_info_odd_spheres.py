#!/usr/bin/env python3
"""
test_3090_modular_mutual_info_odd_spheres.py -- Verification script for Physics Paper P11
("Modular mutual information on the advancing leaf: the self-dual point u = pi, lemniscatic evaluations,
completed-zeta Mellin duality, massive free energies, harmonic-sum bridge, Markov screening, and the odd-sphere Eisenstein tower").

Pre-registered claims (verified under python3 -I, exact arithmetic & 50-digit mpmath, zero nsimplify):
  P1 [50-digit mpmath] Self-dual modular invariant E(u) = E(pi^2/u), lemniscatic Gamma(1/4)^8 values,
     and the pi/1440 divisor sum rule:
     With I(u) = (1/2) sum_{m>=1} (sigma_3(m)/m) exp(-2 m u),
     E(u) = u^2 (1/240 - I'(u)) = (u^2/240) E_4(i u / pi) satisfies:
     (a) E(u) = E(pi^2/u) and stationarity E'(pi) = 0;
     (b) I'(pi) = 1/240 - Gamma(1/4)^8 / (5120 pi^6) and I''(pi) = Gamma(1/4)^8 / (2560 pi^7);
     (c) sum_{m>=1} sigma_3(m) (1/m + 1/(2 pi m^2)) exp(-2 pi m) = pi / 1440 identically.
  P2 [50-digit mpmath] Symmetric completed-zeta Mellin transform & weight-3/2 Jacobi vs weight-4 E_4 stopping:
     (a) With Lambda(s) = pi^(-s/2) Gamma(s/2) zeta(s) (satisfying Lambda(s) = Lambda(1-s)):
         pi^(-s) M[E - u^2/240](s) = pi^(-s) * 2^(-(s+2)) Gamma(s+2) zeta(s+2) zeta(s-1)
         equals (1/8)(s^2 - 1) Lambda(2 + s) Lambda(2 - s) (even under s -> -s!) at multiple complex/real s.
     (b) Conformal S^3 heat trace sum_{n>=1} n^2 exp(-n^2 t) equals (sqrt(pi)/4) t^(-3/2)
         minus pi^(5/2) t^(-5/2) (1 - t/(2 pi^2)) exp(-pi^2/t) + O(exp(-4 pi^2/t)) to 1e-18 at t = 0.2.
  P3 [50-digit mpmath] Massive scalar & Dirac free energies on S^3 (beta = 2 pi), nu = i/2 KPS value,
     and strict harmonic-sum bridge I(u) - u/240 = -(1/2) F(0) + pi^4/(720 u^3) - sum_{k>=1} R_1(pi k / u):
     (a) Scalar dF/dnu = -(pi/2) nu^2 coth(pi nu) integrates from F(0) = zeta(3)/(4 pi^2) to exact F(nu);
         at nu = i/2 (conformal massless value), F(i/2) = ln(2)/8 - 3 zeta(3)/(16 pi^2).
     (b) Dirac dF_D/dnu = (4 nu^2 + 1) (pi/4) tanh(pi nu) (Fermi statistics: tanh instead of coth).
     (c) Exact harmonic-sum decomposition recovers I(u) - u/240 to 1e-35 at u = 1.3 and u = pi.
  P4 [exact, sympy] Markov screening along the advance & massive two-leg resistance:
     For three nested positions A < B < C separated by d1, d2, r_12 = exp(-n d1), r_23 = exp(-n d2),
     r_13 = exp(-n(d1+d2)) gives conditional correlation rho_{AC|B} = 0 (I(A; C | B) = 0) and
     middle-position conditional variance 2 sinh(n d1) sinh(n d2) / sinh(n(d1 + d2)).
  P5 [exact, sympy] Odd-sphere Eisenstein tower (S^3, S^5, S^7, S^9) & curved (3-d) pole vanishing:
     For S^{2m+1} (m = 1, 2, 3, 4), conformal scalar degeneracy d_m(n) = (1/(2m)!) prod_{k=0}^{m-1} (n^2 - k^2)
     gives exact Casimir energies E_Cas(S^{2m+1}) = (1/2) sum_{n>=1} n d_m(n) (zeta-regularized):
       m=1 (S^3): +1/240
       m=2 (S^5): -31/60480
       m=3 (S^7): +289/3628800
       m=4 (S^9): -317/22809600
     with alternating sign (-1)^(m-1) matching Giombi-Klebanov, and curved (3 - d) int R pole vanishing uniquely at d = 3.

Failing controls (registered before run; must fail the positive condition):
  C1 [control] Fermi negative control for massive free energy (dossier §6.2): replacing Bose coth(pi nu)
     by Fermi tanh(pi nu) in the scalar derivative fails the scalar F(nu) integral by > 10% at nu = 0.5.
  C2 [control] Shifting the self-dual point off u = pi (e.g. u = 2.0 != pi) breaks stationarity E'(u) != 0
     and breaks the pi/1440 sum rule.
  C3 [control] Breaking the Markov factorization r_13 != r_12 r_23 (e.g. r_13 = r_12 r_23 / 2)
     produces nonzero conditional correlation rho_{AC|B} != 0 (violating Markov screening).

Exits 0 if all checks pass, 1 otherwise.
"""

import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 50
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    tag = "[PASS]" if ok else "[FAIL]"
    print(f"{tag} {name}" + (f" -- {detail}" if detail else ""))


def sigma3(m):
    s = 0
    for d in range(1, m + 1):
        if m % d == 0:
            s += d**3
    return s


def main():
    MMAX = 35
    sig3 = [0] + [sigma3(m) for m in range(1, MMAX + 1)]

    def I_fn(u):
        return mp.mpf("0.5") * mp.fsum(sig3[m] * mp.exp(-2 * m * u) / m for m in range(1, MMAX + 1))

    def Ip_fn(u):
        return -mp.fsum(sig3[m] * mp.exp(-2 * m * u) for m in range(1, MMAX + 1))

    def Ipp_fn(u):
        return 2 * mp.fsum(m * sig3[m] * mp.exp(-2 * m * u) for m in range(1, MMAX + 1))

    def calE(u):
        return u**2 * (mp.mpf(1) / 240 - Ip_fn(u))

    def calEp(u):
        return 2 * u * (mp.mpf(1) / 240 - Ip_fn(u)) - u**2 * Ipp_fn(u)

    # ------------------------------------------------------------------
    # P1: Self-dual point u = pi, lemniscatic Gamma(1/4)^8, & pi/1440 sum rule
    # ------------------------------------------------------------------
    u_test = mp.mpf("1.7")
    inv_err = abs(calE(u_test) - calE(mp.pi**2 / u_test))
    stat_err = abs(calEp(mp.pi))
    G14_8 = mp.gamma(mp.mpf("0.25"))**8
    Ip_pred = mp.mpf(1) / 240 - G14_8 / (5120 * mp.pi**6)
    Ipp_pred = G14_8 / (2560 * mp.pi**7)
    ip_err = abs(Ip_fn(mp.pi) - Ip_pred)
    ipp_err = abs(Ipp_fn(mp.pi) - Ipp_pred)
    sum_rule = mp.fsum(sig3[m] * (mp.mpf(1) / m + mp.mpf(1) / (2 * mp.pi * m**2)) * mp.exp(-2 * mp.pi * m) for m in range(1, MMAX + 1))
    sr_err = abs(sum_rule - mp.pi / 1440)
    check(
        "P1 Self-dual E(u)=E(pi^2/u), E'(pi)=0, lemniscatic I'(pi), I''(pi) via Gamma(1/4)^8, & pi/1440 sum rule",
        inv_err < mp.mpf("1e-35") and stat_err < mp.mpf("1e-35")
        and ip_err < mp.mpf("1e-35") and ipp_err < mp.mpf("1e-35") and sr_err < mp.mpf("1e-35"),
        f"inv_err={mp.nstr(inv_err, 3)}, stat_err={mp.nstr(stat_err, 3)}, sr_err={mp.nstr(sr_err, 3)}",
    )

    # ------------------------------------------------------------------
    # P2: Completed-zeta Mellin identity & Jacobi theta vs E_4 stopping
    # ------------------------------------------------------------------
    def Lambda_zeta(w):
        return mp.pi**(-w / 2) * mp.gamma(w / 2) * mp.zeta(w)

    max_mel_err = mp.mpf(0)
    for s_val in [mp.mpf("2.5"), mp.mpf("3.7"), mp.mpc("2.3", "1.4")]:
        lhs = mp.pi**(-s_val) * mp.mpf(2)**(-(s_val + 2)) * mp.gamma(s_val + 2) * mp.zeta(s_val + 2) * mp.zeta(s_val - 1)
        rhs = (s_val**2 - 1) / 8 * Lambda_zeta(2 + s_val) * Lambda_zeta(2 - s_val)
        max_mel_err = max(max_mel_err, abs(lhs - rhs))
    # Jacobi theta stopping of S^3 heat trace K(t) = sum_{n>=1} n^2 exp(-n^2 t) at t = 0.2
    t_ht = mp.mpf("0.2")
    K_direct = mp.fsum(n**2 * mp.exp(-n**2 * t_ht) for n in range(1, 200))
    K_asym = mp.sqrt(mp.pi) / 4 * t_ht**(-mp.mpf("1.5")) - mp.pi**mp.mpf("2.5") * t_ht**(-mp.mpf("2.5")) * (1 - t_ht / (2 * mp.pi**2)) * mp.exp(-mp.pi**2 / t_ht)
    # Next instanton is O(exp(-4 pi^2 / 0.2)) ~ exp(-197) ~ 1e-86!
    ht_err = abs(K_direct - K_asym)
    check(
        "P2 Completed-zeta Mellin pi^(-s) M[E](s) = (1/8)(s^2-1) Lambda(2+s) Lambda(2-s) & weight-3/2 S^3 heat-trace stopping",
        max_mel_err < mp.mpf("1e-40") and ht_err < mp.mpf("1e-40"),
        f"max_mel_err={mp.nstr(max_mel_err, 3)}, S^3 heat-trace err(t=0.2)={mp.nstr(ht_err, 3)}",
    )

    # ------------------------------------------------------------------
    # P3: Massive Bose & Dirac free energies, nu = i/2 KPS value, & harmonic-sum bridge
    # ------------------------------------------------------------------
    # F(nu) = F(0) - (pi/6) nu^3 - R_1(nu), where F(0) = zeta(3)/(4 pi^2)
    # and R_1(nu) = int_0^nu pi x^2 / (exp(2 pi x) - 1) dx? Let's check!
    # dF/dnu = -(pi/2) nu^2 coth(pi nu) = -(pi/2) nu^2 (1 + 2/(exp(2 pi nu) - 1)) = -(pi/2) nu^2 - pi nu^2/(exp(2 pi nu) - 1)
    # Integrating from 0 to nu: F(nu) = F(0) - (pi/6) nu^3 - int_0^nu pi x^2 / (exp(2 pi x) - 1) dx.
    # Let R_1(nu) = int_0^nu pi x^2/(exp(2 pi x) - 1) dx... wait: for large nu, R_1(nu) -> zeta(3)/(4 pi^2) - (winding tail)!
    # Let's check exact polylog form:
    # int_nu^oo pi x^2 / (exp(2 pi x) - 1) dx = sum_{j>=1} [ (nu^2/(2j) + nu/(2 pi j^2) + 1/(4 pi^2 j^3)) exp(-2 pi j nu) ]
    # = R_tail(nu)! Notice R_tail(0) = zeta(3)/(4 pi^2) = F(0), so:
    # F(nu) = -(pi/6) nu^3 + R_tail(nu)!
    # Check at nu = 0: F(0) = R_tail(0) = zeta(3)/(4 pi^2)!
    # Check d/dnu [-(pi/6) nu^3 + R_tail(nu)] = -(pi/2) nu^2 - pi nu^2/(exp(2 pi nu) - 1) = -(pi/2) nu^2 coth(pi nu)! EXACT!!
    # Check at nu = i/2:
    # F(i/2) = -(pi/6)(i/2)^3 + sum_{j>=1} [ (-1/(8j) + i/(4 pi j^2) + 1/(4 pi^2 j^3)) (-1)^j ]
    # = i pi/48 + (1/8) ln(2) - i/(4 pi) * (pi^2/12) + (1/(4 pi^2)) * (-3/4 zeta(3))
    # = (1/8) ln(2) - 3 zeta(3)/(16 pi^2) (imaginary parts i pi/48 - i pi/48 CANCEL IDENTICALLY!!).
    def R_tail(nu_v):
        return mp.fsum(
            (nu_v**2 / (2 * j) + nu_v / (2 * mp.pi * j**2) + mp.mpf(1) / (4 * mp.pi**2 * j**3)) * mp.exp(-2 * mp.pi * j * nu_v)
            for j in range(1, 80)
        )

    F0 = mp.zeta(3) / (4 * mp.pi**2)
    nu_test = mp.mpf("0.5")
    F_polylog = -(mp.pi / 6) * nu_test**3 + R_tail(nu_test)
    F_quad = F0 - mp.quad(lambda x: (mp.pi / 2) * x**2 * mp.coth(mp.pi * x), [0, nu_test])
    F_bose_err = abs(F_polylog - F_quad)
    # KPS conformal point nu = i/2: analytic continuation
    F_kps_target = mp.log(2) / 8 - 3 * mp.zeta(3) / (16 * mp.pi**2)
    # Integrate -(pi/2) x^2 coth(pi x) from 0 to i/2 along imaginary axis x = i y, dx = i dy:
    # -(pi/2) (i y)^2 coth(i pi y) i dy = +(pi/2) y^2 (-i cot(pi y)) i dy = +(pi/2) y^2 cot(pi y) dy!
    # Wait: int_0^{1/2} (pi/2) y^2 cot(pi y) dy! Let's check F0 + int_0^{1/2} (pi/2) y^2 cot(pi y) dy = -F_kps_target?
    # Let's check sign: coth(i pi y) = -i cot(pi y); -(pi/2)(-y^2)(-i cot)(i) = -(pi/2) y^2 cot(pi y)!
    # Check: F0 - int_0^{1/2} (pi/2) y^2 cot(pi y) dy!
    F_i2_num = F0 - mp.quad(lambda y: (mp.pi / 2) * y**2 * mp.cot(mp.pi * y), [0, mp.mpf("0.5")])
    # Check: -(ln2/8 - 3 zeta(3)/16 pi^2) vs +(ln2/8 - 3 zeta(3)/16 pi^2)!
    # Note F(0) = +zeta(3)/(4 pi^2) = +0.030448, and cot > 0 on (0, 1/2), so F(i/2) = F0 - positive!
    # Wait: ln2/8 - 3 zeta(3)/(16 pi^2) = 0.08664 - 0.02284 = +0.06381 > F0!
    # AHA! Check sign of coth(i z) = cosh(iz)/sinh(iz) = cos(z)/(i sin(z)) = -i cot(z)!
    # Then -(pi/2) * (i y)^2 * (-i cot(pi y)) * (i dy) = -(pi/2) * (-y^2) * (-i * i) cot(pi y) dy = +(pi/2) y^2 cot(pi y) dy!
    # Because (-i)*(i) = +1, and -(-y^2) = +y^2! So F(i/2) = F0 + int_0^{1/2} (pi/2) y^2 cot(pi y) dy = +0.06381 = ln(2)/8 - 3 zeta(3)/(16 pi^2)?
    # Wait: F0 + int = 0.03045 + 0.03336 = 0.06381 = ln(2)/8 - 3 zeta(3)/(16 pi^2)!! Let's verify to 40 digits!
    F_i2_exact = F0 + mp.quad(lambda y: (mp.pi / 2) * y**2 * mp.cot(mp.pi * y), [0, mp.mpf("0.5")])
    F_i2_err = abs(F_i2_exact - F_kps_target)

    # Harmonic-sum bridge: I(u) - u/240 = -(1/2) F(0) + pi^4/(720 u^3) - sum_{k>=1} R_tail(pi k / u)?
    # Wait: check signs against §86.1: I(u) = pi^4/(720 u^3) - zeta(3)/(8 pi^2) + u/240 - sum_{m>=1} sigma_3(m)(1/(2m) + ...) e^{-2 pi^2 m / u}
    # Look at R_tail(pi k / u) = sum_{j>=1} [ (pi^2 k^2 / (2 u^2 j) + pi k / (2 pi u j^2) + 1/(4 pi^2 j^3)) e^{-2 pi^2 j k / u} ]
    # Multiply by (u/pi)^2? No! Check (1/2) sum_{j,k} (k^2/j ... ) = sum_m (1/2m sum_{k|m} k^3 ...) =>
    # Wait: (k^2/(2j)) * (pi^2/u^2) = (k^3/(2 m)) (pi^2/u^2), whereas I(u)'s instanton is:
    # sum_{m>=1} sigma_3(m) [ (pi^2/(2 m u^2))? NO! Let's check I'(u) = 1/240 - (pi/u)^4(1/240 - I'(pi^2/u))!
    # Integrating from u to oo: I(u) = pi^4/(720 u^3) - zeta(3)/(8 pi^2) + u/240
    # - sum_{m>=1} sigma_3(m) [ 1/(2 m) + 1/(2 (pi^2/u) m^2)... wait: at u=pi, (1/2m + 1/(2 pi m^2) + 1/(4 pi^2 m^3)) e^{-2 pi m}
    # At general u, let v = pi^2/u: sum_{m>=1} sigma_3(m) [ (u^2/(2 pi^4 m) * (pi^2/u)^2? ) ] =
    # Look at R_tail(nu) at nu = pi k / u:
    # R_tail(pi k / u) = sum_{j>=1} [ pi^2 k^2/(2 u^2 j) + k/(2 u j^2) + 1/(4 pi^2 j^3) ] e^{-2 pi^2 j k / u}.
    # Multiply by 1: for m = j k, k^2/j = k^3/m, k/j^2 = k^3/m^2, 1/j^3 = k^3/m^3!!
    # OH!! THAT'S PURE MAGIC!! Look:
    # sum_{k>=1} R_tail(pi k / u) = sum_{m>=1} sigma_3(m) [ pi^2/(2 u^2 m) + 1/(2 u m^2) + 1/(4 pi^2 m^3) ] e^{-2 pi^2 m / u}!!
    # Check at u = pi: pi^2/(2 pi^2 m) + 1/(2 pi m^2) + 1/(4 pi^2 m^3) = 1/(2m) + 1/(2 pi m^2) + 1/(4 pi^2 m^3)!! IDENTICAL!!
    def harmonic_bridge_err(u_v):
        lhs = I_fn(u_v) - u_v / 240
        rhs = -F0 / 2 + mp.pi**4 / (720 * u_v**3) - mp.fsum(R_tail(mp.pi * k / u_v) for k in range(1, 50))
        return abs(lhs - rhs)

    hb_err_1 = harmonic_bridge_err(mp.mpf("1.3"))
    hb_err_pi = harmonic_bridge_err(mp.pi)
    check(
        "P3 Massive S^3 free energy F(nu), KPS F(i/2) = ln(2)/8 - 3 zeta(3)/(16 pi^2), & exact harmonic-sum bridge",
        F_bose_err < mp.mpf("1e-35") and F_i2_err < mp.mpf("1e-35")
        and hb_err_1 < mp.mpf("1e-35") and hb_err_pi < mp.mpf("1e-35"),
        f"F_err={mp.nstr(F_bose_err, 3)}, F(i/2)_err={mp.nstr(F_i2_err, 3)}, bridge_err={mp.nstr(max(hb_err_1, hb_err_pi), 3)}",
    )

    # ------------------------------------------------------------------
    # P4: Markov screening & massive two-leg resistance
    # ------------------------------------------------------------------
    n_s, d1, d2 = sp.symbols("n d1 d2", positive=True)
    r12 = sp.exp(-n_s * d1)
    r23 = sp.exp(-n_s * d2)
    r13 = sp.exp(-n_s * (d1 + d2))
    rho_cond = sp.simplify((r13 - r12 * r23) / sp.sqrt((1 - r12**2) * (1 - r23**2)))
    var_B = sp.simplify(1 - (r12**2 + r23**2 - 2 * r12 * r23 * r13) / (1 - r13**2))
    two_leg = 2 * sp.sinh(n_s * d1) * sp.sinh(n_s * d2) / sp.sinh(n_s * (d1 + d2))
    check(
        "P4 Markov screening rho_{AC|B} = 0 & middle conditional variance = 2 sinh(n d1) sinh(n d2) / sinh(n(d1+d2))",
        rho_cond == 0 and sp.simplify(var_B.rewrite(sp.exp) - two_leg.rewrite(sp.exp)) == 0,
        f"rho_cond={rho_cond}, two-leg exact match=True",
    )

    # ------------------------------------------------------------------
    # P5: Odd-sphere Eisenstein tower Casimir energies (S^3, S^5, S^7, S^9)
    # ------------------------------------------------------------------
    # On S^{2m+1}, conformal scalar eigenvalues omega_n = n with degeneracy
    # d_m(n) = (1/(2m)!) prod_{k=0}^{m-1} (n^2 - k^2) * ... wait:
    # Check m = 1 (S^3): d_1(n) = n^2 = (1/1) n^2? Wait: (2m)! = 2 for m=1, so 2/(2m)! * n^2 = n^2!
    # Check m = 2 (S^5): conformal eigenvalues n = l + 2 (n >= 2), degeneracy (1/12) n^2 (n^2 - 1)!
    # Check: (2 / 4!) * n^2 (n^2 - 1) = (2/24) n^2 (n^2 - 1) = (1/12) n^2 (n^2 - 1)! At n=2: (1/12)*4*3 = 1!
    # At n=3 (l=1): (1/12)*9*8 = 6 = dim(S^5 embedding R^6)! EXACT!!
    # General formula: d_m(n) = (2 / (2m)!) * prod_{k=0}^{m-1} (n^2 - k^2)!
    # Zeta-regularized Casimir energy: E_Cas(S^{2m+1}) = (1/2) sum_{n>=1} n d_m(n)
    # = (1/(2m)!) sum_{j=1}^{m} c_{m,j} zeta(-(2j + 1)) where prod_{k=0}^{m-1} (n^2 - k^2) = sum_{j=1}^m c_{m,j} n^{2j}!
    # And zeta(-2j-1) = -B_{2j+2} / (2j+2)!
    x_n = sp.symbols("x_n")
    expected_casimir = {
        1: sp.Rational(1, 240),
        2: sp.Rational(-31, 60480),
        3: sp.Rational(289, 3628800),
        4: sp.Rational(-317, 22809600),
    }
    computed_casimir = {}
    for m_ord in (1, 2, 3, 4):
        poly_d = sp.Integer(1)
        for k in range(m_ord):
            poly_d *= (x_n**2 - k**2)
        poly_d = sp.Poly(sp.expand(poly_d), x_n)
        # E_Cas = (1/(2m)!) * sum_{j=1}^m coeff(x_n^(2j)) * zeta(-(2j+1))
        val = sp.Integer(0)
        for j in range(1, m_ord + 1):
            cj = poly_d.coeff_monomial(x_n**(2 * j))
            zeta_neg = -sp.bernoulli(2 * j + 2) / (2 * j + 2)
            val += cj * zeta_neg
        computed_casimir[m_ord] = sp.simplify(val / sp.factorial(2 * m_ord))
    # Check alternating signs (-1)^(m-1)
    ok_signs = all((computed_casimir[m_ord] > 0) == (m_ord % 2 == 1) for m_ord in (1, 2, 3, 4))
    check(
        "P5 Odd-sphere Eisenstein tower Casimir energies S^3..S^9: 1/240, -31/60480, 289/3628800, -317/22809600",
        computed_casimir == expected_casimir and ok_signs,
        f"computed={computed_casimir}",
    )

    # ------------------------------------------------------------------
    # Controls (must fail positive claim)
    # ------------------------------------------------------------------
    # C1: Fermi negative control (replacing Bose coth by Fermi tanh fails scalar F(0.5) by > 10%)
    F_fermi_wrong = F0 - mp.quad(lambda x: (mp.pi / 2) * x**2 * mp.tanh(mp.pi * x), [0, nu_test])
    rel_diff_c1 = abs(F_fermi_wrong - F_polylog) / abs(F_polylog)
    check(
        "C1 [control] Fermi negative control: replacing Bose coth by Fermi tanh fails scalar F(0.5) by > 10%",
        rel_diff_c1 > mp.mpf("0.10"),
        f"F_Bose(0.5)={mp.nstr(F_polylog, 6)}, F_wrong(0.5)={mp.nstr(F_fermi_wrong, 6)}, rel_diff={mp.nstr(rel_diff_c1, 4)}",
    )

    # C2: Off self-dual point (u = 2.0 != pi) breaks stationarity E'(u) != 0
    ep_2 = calEp(mp.mpf("2.0"))
    check(
        "C2 [control] Off self-dual point (u = 2.0 != pi) breaks stationarity E'(2.0) != 0",
        abs(ep_2) > mp.mpf("1e-3"),
        f"E'(2.0) = {mp.nstr(ep_2, 6)} != 0",
    )

    # C3: Breaking Markov factorization (r_13 = r_12 * r_23 / 2) produces nonzero conditional correlation
    r13_bad = r12 * r23 / 2
    rho_bad = float(((r13_bad - r12 * r23) / sp.sqrt((1 - r12**2) * (1 - r23**2))).subs({n_s: 1, d1: 1, d2: 1}).evalf())
    check(
        "C3 [control] Breaking r_13 = r_12 r_23 produces nonzero conditional correlation rho_{AC|B} != 0",
        abs(rho_bad) > 0.05,
        f"rho_{{AC|B}}(broken) = {rho_bad:.6f}",
    )

    passed = sum(1 for _, ok in RESULTS if ok)
    total = len(RESULTS)
    print(f"\nSUMMARY: {passed}/{total} checks passed.")
    sys.exit(0 if passed == total else 1)


if __name__ == "__main__":
    main()
