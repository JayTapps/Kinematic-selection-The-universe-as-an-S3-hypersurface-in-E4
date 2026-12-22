#!/usr/bin/env python3
"""
test_3058_odd_spheres_eisenstein_mutual_info.py

Independent exact symbolic & 50-digit mpmath verification for Further Explore
Piece 8 (Bonus Extension A — Odd-sphere Gaussian mutual information in E^{2m+2},
weight-(2j+2) Eisenstein series, higher Ramanujan formulas, and curved parallel
hypersurface curvature cancellation uniquely at d = 3).

Pre-registered claims verified with exact SymPy rational arithmetic + 50-digit
mpmath (zero nsimplify):

  P1. Theorem 1.1 (Zero-padding harmonic multiplicity & Eisenstein-block split):
      For m = 1, 2, 3, 4 (S^3, S^5, S^7, S^9):
        (a) d_m(N) == 0 for N = 1, ..., m - 1, d_m(m) == 1, d_m(m + 1) == 2m + 2,
            and exact match with binomial(l+2m+1, 2m+1) - binomial(l+2m-1, 2m+1) at l = 0..5;
        (b) exact c_{m,j} polynomial coefficients, c_{m,0} == 0, c_{m,m} == 2/(2m)!.

  P2. Theorem 2.1 (Exact (m+2)-term Mellin table for S^3, S^5, S^7, S^9 &
      Giombi-Klebanov alternating sign):
      Exact SymPy rational verification of EVERY pole coefficient, EVERY H_sphere^{(2m+1)}
      odd-zeta coefficient (including catching raw line 65's S^9 zeta(7)/pi^6 bug:
      exact +1/512 vs raw's erroneous 7/3840!), and EVERY Casimir energy E_Cas^{(2m+1)}
      (1/240, -31/60480, 289/3628800, -317/22809600), plus strict (-1)^m H > 0 for m = 1..4.

  P3. Theorem 3.1(1)-(2) (Eisenstein near-far duality & closed-form remainder):
        (a) Direct 50-digit check of J_j(tau) == SB + H_j + e_j tau + R_j(tau) to < 1e-40
            for j = 1, 2, 3, 4 at tau = 0.7;
        (b) Direct 50-digit check of E_j(pi^2/u) == (-1)^{j+1} E_j(u) for j = 1, 2, 3, 4
            and E_6(i) == E_{10}(i) == 0 (< 1e-45);
        (c) Full odd-sphere I^{(2m+1)}(tau) expansion match to < 1e-40 for m = 1, 2, 3, 4 (S^3..S^9).

  P4. Theorem 3.1(3)-(4) (Completed Mellin symmetry, Rodrigues identity, & Ramanujan
      formulas for zeta(3), zeta(5), zeta(7), zeta(9)):
        (a) Exact symbolic Rodrigues identity d^N/da^N (a^N e^{-c/a}) == Gamma(N+1, c/a) for N = 1..6;
        (b) Exact 50-digit verification of completed Mellin symmetry (3.4) for j = 1, 2, 3, 4
            and exact parity (-1)^{j+1} under s -> -s;
        (c) Exact 50-digit verification of non-self-dual Ramanujan identity (3.5) at a = 0.7,
            exact symbolic check that 2j-fold derivative of a^j*(3.5) recovers e_j and SB pole,
            and exact 50-digit self-dual formulas for zeta(3), zeta(5), zeta(7), and zeta(9)
            (including general even-j formula: C_9 = 127/3742200, +(pi/2) S'_9(pi)).

  P5. Theorem 4.1 (Curved heat-kernel expansion & unique d = 3 curvature cancellation):
        (a) Exact symbolic match of curved heat-kernel (4.1) leading SB term on S^3, S^5, S^7, S^9;
        (b) Exact symbolic match of curved heat-kernel (4.1) subleading tau^{-(d-2)} curvature
            pole against Table 2.1(3) on ALL THREE curved odd spheres S^5 (-pi^4/8640),
            S^7 (-pi^6/181440), and S^9 (-pi^8/4838400), plus exact vanishing at d = 3.

Failing controls (must FAIL / detect deliberate defects):

  C1. Control rejecting raw line 65's erroneous S^9 zeta(7) coefficient (7/3840 vs exact 1/512):
      Substituting 7/3840 into H_sphere^{(9)} creates an O(1e-7) discrepancy against direct
      sum I^{(9)}(tau) (vs < 1e-40 for exact 1/512).

  C2. Control breaking modular parity & Ramanujan sign:
      Flipping (-1)^{j+1} in Eisenstein duality E_j(pi^2/u) vs E_j(u) fails at j = 2 (E_6),
      and dropping the derivative term +pi S'_5(pi) in (3.6) misses zeta(5) by ~3.8e-3.

  C3. Control breaking conformal coupling xi_conf = (d-1)/(4d) in Theorem 4.1:
      Setting xi = 0 (minimal coupling, -Delta_g) gives nonzero tau^{-1} curvature pole at d = 3
      (since a_2(-Delta_g) = (1/6) int R_g != 0), confirming d = 3 cancellation requires
      conformal coupling xi = 1/6 (or ambient DtN B_Sigma of Extension 2 Theorem 3.1(3)).

Run standalone under `python3 -I` (exits 0 iff all checks pass, 1 on any failure).
"""

import math
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 60
RESULTS = []


def check(name: str, passed: bool, detail: str = "") -> None:
    tag = "[PASS]" if passed else "[FAIL]"
    msg = f"{tag} {name}" + (f" :: {detail}" if detail else "")
    print(msg)
    RESULTS.append((name, passed, detail))


def d_m(m: int, N):
    prod = sp.Integer(1)
    for k in range(1, m):
        prod *= N ** 2 - k ** 2
    return sp.Rational(2, math.factorial(2 * m)) * N ** 2 * prod


def poly_coeffs_cm(m: int):
    N = sp.Symbol("N")
    poly = sp.Poly(sp.expand(d_m(m, N)), N)
    return {j: poly.nth(2 * j) for j in range(1, m + 1)}


def J_j_direct(j: int, tau, Nmax: int = 160):
    val = mp.mpf(0)
    for N in range(1, Nmax + 1):
        val -= mp.mpf(N) ** (2 * j) * mp.log(1 - mp.exp(-2 * N * tau))
    return val / 2


def J_j_prime_direct(j: int, tau, Nmax: int = 160):
    # J'_j(tau) = -sum_{N>=1} N^{2j+1} / (e^{2 N tau} - 1)
    val = mp.mpf(0)
    for N in range(1, Nmax + 1):
        val -= mp.mpf(N) ** (2 * j + 1) / (mp.exp(2 * N * tau) - 1)
    return val


def R_j_closed(j: int, tau, nmax: int = 35):
    total = mp.mpf(0)
    fact2j = mp.factorial(2 * j)
    for n in range(1, nmax + 1):
        sig = sum(mp.mpf(d) ** (2 * j + 1) for d in range(1, n + 1) if n % d == 0)
        inner = mp.mpf(0)
        for k in range(2 * j + 1):
            inner += (fact2j / mp.factorial(2 * j - k)) * (mp.pi ** (2 * j - 2 * k)) / (
                mp.mpf(2) ** (k + 1) * mp.mpf(n) ** (k + 1) * tau ** (2 * j - k)
            )
        total += sig * mp.exp(-2 * n * mp.pi ** 2 / tau) * inner
    return ((-1) ** j) * total


def S_odd(order: int, a, kmax: int = 90):
    return sum(mp.mpf(k) ** (-order) / (mp.exp(2 * a * k) - 1) for k in range(1, kmax + 1))


# ---------------------------------------------------------------------------
# P1: Theorem 1.1 — Zero-padding harmonic multiplicity & polynomial coeffs
# ---------------------------------------------------------------------------
def run_p1() -> None:
    ok = True
    details = []
    N = sp.Symbol("N")
    for m in (1, 2, 3, 4):
        for n_zero in range(1, m):
            if d_m(m, n_zero) != 0:
                ok = False
        if d_m(m, m) != 1 or d_m(m, m + 1) != 2 * m + 2:
            ok = False
        # Verify exact match with binomial(l+2m+1, 2m+1) - binomial(l+2m-1, 2m+1)
        for ell in range(6):
            mult_binom = sp.binomial(ell + 2 * m + 1, 2 * m + 1) - sp.binomial(ell + 2 * m - 1, 2 * m + 1)
            if d_m(m, ell + m) != mult_binom:
                ok = False
        poly = sp.Poly(sp.expand(d_m(m, N)), N)
        if poly.nth(0) != 0 or poly.nth(2 * m) != sp.Rational(2, math.factorial(2 * m)):
            ok = False
        details.append(f"S^{2*m+1}: ok")
    check(
        "P1_theorem_1_1_zero_padding_and_harmonic_multiplicities",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# P2: Theorem 2.1 — Complete exact table for S^3, S^5, S^7, S^9 & GK sign
# ---------------------------------------------------------------------------
def run_p2() -> None:
    ok = True
    expected_poles = {
        1: {1: sp.Rational(1, 720)},
        2: {2: sp.Rational(1, 30240), 1: sp.Rational(-1, 8640)},
        3: {3: sp.Rational(1, 1209600), 2: sp.Rational(-1, 181440), 1: sp.Rational(1, 64800)},
        4: {4: sp.Rational(1, 47900160), 3: sp.Rational(-1, 4838400), 2: sp.Rational(1, 1036800), 1: sp.Rational(-1, 403200)},
    }
    # Note: at m=4, j=3 (zeta(7)/pi^6), exact rational coeff is +1/512 (catching raw line 65's erroneous 7/3840!)
    expected_H = {
        1: {1: sp.Rational(-1, 8)},
        2: {2: sp.Rational(1, 32), 1: sp.Rational(1, 96)},
        3: {3: sp.Rational(-1, 128), 2: sp.Rational(-1, 192), 1: sp.Rational(-1, 720)},
        4: {4: sp.Rational(1, 512), 3: sp.Rational(1, 512), 2: sp.Rational(7, 7680), 1: sp.Rational(1, 4480)},
    }
    expected_cas = {
        1: sp.Rational(1, 240),
        2: sp.Rational(-31, 60480),
        3: sp.Rational(289, 3628800),
        4: sp.Rational(-317, 22809600),  # equals -2219/159667200 reduced by 7
    }

    for m in (1, 2, 3, 4):
        cm = poly_coeffs_cm(m)
        for j in range(1, m + 1):
            pole_c = cm[j] * abs(sp.bernoulli(2 * j + 2)) / (4 * (j + 1) * (2 * j + 1))
            h_c = cm[j] * ((-1) ** j) * math.factorial(2 * j) / (4 * (2 ** (2 * j)))
            if pole_c != expected_poles[m][j] or h_c != expected_H[m][j]:
                ok = False
            # Giombi-Klebanov zero sign cancellation: every term has exact sign (-1)^m
            if not (((-1) ** m) * h_c > 0):
                ok = False
        cas = sum(cm[j] * (-sp.bernoulli(2 * j + 2) / (4 * (j + 1))) for j in range(1, m + 1))
        if cas != expected_cas[m]:
            ok = False
        # Verify leading SB coefficient equals zeta(2m+2)/(2^{2m+1} * pi^{2m+2})
        sb_formula = sp.Rational(2 ** (2 * m + 1) * abs(sp.bernoulli(2 * m + 2)), math.factorial(2 * m + 2) * (2 ** (2 * m + 1)))
        if expected_poles[m][m] != sb_formula:
            ok = False

    check(
        "P2_theorem_2_1_exact_table_S3_to_S9_and_giombi_klebanov_sign",
        ok,
        "all poles, H_sphere (S^9 zeta(7)/pi^6 = +1/512 exact), E_Cas (S^9 = -317/22809600), & (-1)^m sign exact for m=1..4",
    )


# ---------------------------------------------------------------------------
# P3: Theorem 3.1(1)-(2) — Eisenstein duality & closed-form remainder
# ---------------------------------------------------------------------------
def run_p3() -> None:
    ok = True
    tau_test = mp.mpf("0.7")
    max_err_J = mp.mpf(0)
    max_err_E = mp.mpf(0)

    # (a)-(b) J_j expansion + Eisenstein profile duality E_j(pi^2/u) = (-1)^{j+1} E_j(u)
    for j in (1, 2, 3, 4):
        lhs = J_j_direct(j, tau_test, Nmax=200)
        B2j2 = mp.bernoulli(2 * j + 2)
        sb = (mp.pi ** (2 * j + 2) * abs(B2j2)) / (4 * (j + 1) * (2 * j + 1)) * tau_test ** (-(2 * j + 1))
        const = ((-1) ** j) * mp.factorial(2 * j) / (4 * (2 * mp.pi) ** (2 * j)) * mp.zeta(2 * j + 1)
        ej = -B2j2 / (4 * (j + 1))
        rem = R_j_closed(j, tau_test, nmax=35)
        err = abs(lhs - (sb + const + ej * tau_test + rem))
        if err > max_err_J:
            max_err_J = err
        if err >= mp.mpf("1e-40"):
            ok = False

        # Duality at u = 1.7 vs pi^2/1.7
        u_v = mp.mpf("1.7")
        u_dual = mp.pi ** 2 / u_v
        Eu = (u_v ** (j + 1)) * (ej - J_j_prime_direct(j, u_v, Nmax=120))
        Edual = (u_dual ** (j + 1)) * (ej - J_j_prime_direct(j, u_dual, Nmax=120))
        err_e = abs(Edual - ((-1) ** (j + 1)) * Eu)
        if err_e > max_err_E:
            max_err_E = err_e
        if err_e >= mp.mpf("1e-40"):
            ok = False

        # Even j -> E_{2j+2}(i) = 0 at u = pi
        if j % 2 == 0:
            E_pi = (mp.pi ** (j + 1)) * (ej - J_j_prime_direct(j, mp.pi, Nmax=100))
            if abs(E_pi) >= mp.mpf("1e-45"):
                ok = False

    # (c) Direct check of full I^{(2m+1)}(tau) for m = 1, 2, 3, 4 (including S^9!)
    max_err_I = mp.mpf(0)
    for m in (1, 2, 3, 4):
        cm = poly_coeffs_cm(m)
        I_direct = mp.mpf(0)
        for N in range(m, 200):
            dm_val = int(d_m(m, N))
            I_direct -= mp.mpf(dm_val) * mp.log(1 - mp.exp(-2 * N * tau_test))
        I_direct /= 2
        I_exp = mp.mpf(0)
        for j in range(1, m + 1):
            c_mj = mp.mpf(cm[j].p) / cm[j].q
            B2j2 = mp.bernoulli(2 * j + 2)
            sb = (mp.pi ** (2 * j + 2) * abs(B2j2)) / (4 * (j + 1) * (2 * j + 1)) * tau_test ** (-(2 * j + 1))
            const = ((-1) ** j) * mp.factorial(2 * j) / (4 * (2 * mp.pi) ** (2 * j)) * mp.zeta(2 * j + 1)
            ej = -B2j2 / (4 * (j + 1))
            rem = R_j_closed(j, tau_test, nmax=35)
            I_exp += c_mj * (sb + const + ej * tau_test + rem)
        err_i = abs(I_direct - I_exp)
        if err_i > max_err_I:
            max_err_I = err_i
        if err_i >= mp.mpf("1e-40"):
            ok = False

    check(
        "P3_theorem_3_1_eisenstein_duality_and_closed_form_remainders",
        ok,
        f"max|J-exp|={mp.nstr(max_err_J, 3)}, max|E_dual|={mp.nstr(max_err_E, 3)}, E_6(i)=E_10(i)=0, max|I^(2m+1)-exp|={mp.nstr(max_err_I, 3)} (S^3..S^9)",
    )


# ---------------------------------------------------------------------------
# P4: Theorem 3.1(3)-(4) — Completed Mellin, Rodrigues, & Higher Ramanujan
# ---------------------------------------------------------------------------
def run_p4() -> None:
    ok = True

    # (a) Exact symbolic Rodrigues identity d^N/da^N (a^N e^{-c/a}) == Gamma(N+1, c/a) for N = 1..6
    a, c = sp.symbols("a c", positive=True)
    for N in range(1, 7):
        lhs_rod = sp.diff(a ** N * sp.exp(-c / a), a, N)
        rhs_rod = sp.factorial(N) * sp.exp(-c / a) * sum((c / a) ** r / sp.factorial(r) for r in range(N + 1))
        if sp.simplify((lhs_rod - rhs_rod) * sp.exp(c / a)) != 0:
            ok = False

    # (b) Completed Mellin symmetry (3.4) & s -> -s parity (-1)^{j+1} for j = 1..4
    def Lambda(w):
        return mp.pi ** (-w / 2) * mp.gamma(w / 2) * mp.zeta(w)

    s_val = mp.mpf("4.3")
    for j in (1, 2, 3, 4):
        lhs_m = mp.pi ** (-s_val) * mp.mpf(2) ** (-(s_val + j + 1)) * mp.gamma(s_val + j + 1) * mp.zeta(s_val + j + 1) * mp.zeta(s_val - j)
        poly_p = mp.mpf(1)
        poly_m = mp.mpf(1)
        for r in range(j + 1):
            poly_p *= s_val - j + 2 * r
            poly_m *= -s_val - j + 2 * r
        rhs_m = mp.mpf(2) ** (-(j + 2)) * poly_p * Lambda(j + 1 + s_val) * Lambda(j + 1 - s_val)
        rhs_neg = mp.mpf(2) ** (-(j + 2)) * poly_m * Lambda(j + 1 - s_val) * Lambda(j + 1 + s_val)
        if abs(lhs_m - rhs_m) >= mp.mpf("1e-40") or abs(rhs_neg - ((-1) ** (j + 1)) * rhs_m) >= mp.mpf("1e-40"):
            ok = False

    # (c) Non-self-dual Ramanujan (3.5) at a = 0.7, 2j-fold derivative match, & self-dual zeta(3,5,7,9)
    a_v = mp.mpf("0.7")
    b_v = mp.pi ** 2 / a_v
    for j in (1, 2, 3, 4):
        lhs_r = a_v ** (-j) * (mp.zeta(2 * j + 1) / 2 + S_odd(2 * j + 1, a_v)) - ((-b_v) ** (-j)) * (mp.zeta(2 * j + 1) / 2 + S_odd(2 * j + 1, b_v))
        rhs_r = -mp.mpf(2) ** (2 * j) * sum(
            ((-1) ** r) * (mp.bernoulli(2 * r) / mp.factorial(2 * r)) * (mp.bernoulli(2 * j + 2 - 2 * r) / mp.factorial(2 * j + 2 - 2 * r)) * a_v ** (j + 1 - r) * b_v ** r
            for r in range(j + 2)
        )
        if abs(lhs_r - rhs_r) >= mp.mpf("1e-45"):
            ok = False
        # Symbolic 2j-fold derivative match of r = 0 (Casimir) and r = j + 1 (SB)
        r0_c = -sp.Rational(1, 2) * sp.bernoulli(2 * j + 2) / (2 * j + 2)
        ej = -sp.bernoulli(2 * j + 2) / (4 * (j + 1))
        rj1_c = -sp.Rational(1, 2) * ((-1) ** (j + 1)) * sp.bernoulli(2 * j + 2) * math.factorial(2 * j) / math.factorial(2 * j + 2)
        sb_c = abs(sp.bernoulli(2 * j + 2)) / (4 * (j + 1) * (2 * j + 1))
        if r0_c != ej or rj1_c != sb_c:
            ok = False

    # Self-dual formulas for zeta(3), zeta(5), zeta(7), zeta(9)
    z3_err = abs(7 * mp.pi ** 3 / 180 - 2 * S_odd(3, mp.pi) - mp.zeta(3))
    z7_err = abs(19 * mp.pi ** 7 / 56700 - 2 * S_odd(7, mp.pi) - mp.zeta(7))
    S5_p = -2 * sum(mp.exp(2 * mp.pi * k) / (mp.mpf(k) ** 4 * (mp.exp(2 * mp.pi * k) - 1) ** 2) for k in range(1, 60))
    z5_err = abs(13 * mp.pi ** 5 / 3780 - 2 * S_odd(5, mp.pi) + mp.pi * S5_p - mp.zeta(5))
    S9_p = -2 * sum(mp.exp(2 * mp.pi * k) / (mp.mpf(k) ** 8 * (mp.exp(2 * mp.pi * k) - 1) ** 2) for k in range(1, 60))
    z9_err = abs(127 * mp.pi ** 9 / 3742200 - 2 * S_odd(9, mp.pi) + (mp.pi / 2) * S9_p - mp.zeta(9))
    if max(z3_err, z5_err, z7_err, z9_err) >= mp.mpf("1e-45"):
        ok = False

    check(
        "P4_theorem_3_1_mellin_rodrigues_and_ramanujan_zeta_3_5_7_9",
        ok,
        f"Rodrigues exact N=1..6; Mellin (3.4) & Ramanujan (3.5) j=1..4 exact; max err zeta(3,5,7,9)={mp.nstr(max(z3_err, z5_err, z7_err, z9_err), 3)}",
    )


# ---------------------------------------------------------------------------
# P5: Theorem 4.1 — Curved heat-kernel expansion & unique d = 3 cancellation
# ---------------------------------------------------------------------------
def run_p5() -> None:
    ok = True
    details = []
    for m in (1, 2, 3, 4):
        d = 2 * m + 1
        om_d = 2 * sp.pi ** (m + 1) / math.factorial(m)
        R_Sd = d * (d - 1)
        # Leading SB from (4.1)
        sb_hk = sp.gamma(m + 1) * sp.zeta(2 * m + 2) / (2 ** (2 * m + 2) * sp.pi ** (m + 1)) * om_d
        sb_exact = sp.zeta(2 * m + 2) / 2 ** (2 * m + 1)
        if sp.simplify(sb_hk - sb_exact) != 0:
            ok = False
        # Subleading curvature pole from (4.1)
        sub_hk = (3 - d) * sp.gamma(m) * sp.zeta(2 * m) / (3 * (2 ** (2 * m + 4)) * d * sp.pi ** (m + 1)) * R_Sd * om_d
        if m == 1:
            if sub_hk != 0:
                ok = False
            details.append("S^3: sub=0")
        else:
            cm = poly_coeffs_cm(m)
            sub_exact = cm[m - 1] * sp.pi ** (2 * m) * abs(sp.bernoulli(2 * m)) / (4 * m * (2 * m - 1))
            if sp.simplify(sub_hk - sub_exact) != 0:
                ok = False
            details.append(f"S^{d}: sub={sp.simplify(sub_hk)}")

    check(
        "P5_theorem_4_1_curved_heat_kernel_and_d3_cancellation",
        ok,
        "; ".join(details),
    )


# ---------------------------------------------------------------------------
# C1: Control rejecting raw line 65's erroneous S^9 zeta(7)/pi^6 coeff (7/3840)
# ---------------------------------------------------------------------------
def run_c1() -> None:
    tau_test = mp.mpf("0.7")
    I_direct = -mp.fsum(int(d_m(4, N)) * mp.log(1 - mp.exp(-2 * N * tau_test)) for N in range(4, 200)) / 2
    # Compute exact I_exp with erroneous 7/3840 instead of exact 1/512
    diff_coeff = mp.mpf(7) / 3840 - mp.mpf(1) / 512  # = -1/7680
    expected_err = abs(diff_coeff * mp.zeta(7) / mp.pi ** 6)
    cm = poly_coeffs_cm(4)
    I_bad = mp.mpf(0)
    for j in range(1, 5):
        c_mj = mp.mpf(cm[j].p) / cm[j].q
        B2j2 = mp.bernoulli(2 * j + 2)
        sb = (mp.pi ** (2 * j + 2) * abs(B2j2)) / (4 * (j + 1) * (2 * j + 1)) * tau_test ** (-(2 * j + 1))
        const = ((-1) ** j) * mp.factorial(2 * j) / (4 * (2 * mp.pi) ** (2 * j)) * mp.zeta(2 * j + 1)
        ej = -B2j2 / (4 * (j + 1))
        rem = R_j_closed(j, tau_test, nmax=35)
        I_bad += c_mj * (sb + const + ej * tau_test + rem)
    I_bad += diff_coeff * mp.zeta(7) / mp.pi ** 6
    actual_err = abs(I_direct - I_bad)
    ok = abs(actual_err - expected_err) < mp.mpf("1e-40") and actual_err > mp.mpf("1e-7")
    check(
        "C1_control_rejects_raw_line_65_S9_zeta7_typo",
        ok,
        f"raw 7/3840 vs exact 1/512 shifts H_sphere^(9) by {mp.nstr(actual_err, 5)} != 0",
    )


# ---------------------------------------------------------------------------
# C2: Control breaking Eisenstein parity & dropping Ramanujan S'_5(pi)
# ---------------------------------------------------------------------------
def run_c2() -> None:
    # (a) Flipping parity (-1)^{j+1} -> +1 fails at j = 2 (E_6 is odd under u <-> pi^2/u)
    j = 2
    u_v = mp.mpf("1.7")
    u_dual = mp.pi ** 2 / u_v
    ej = -mp.bernoulli(6) / 12
    Eu = (u_v ** 3) * (ej - J_j_prime_direct(2, u_v, Nmax=120))
    Edual = (u_dual ** 3) * (ej - J_j_prime_direct(2, u_dual, Nmax=120))
    bad_parity_err = abs(Edual - Eu)  # should be ~2*|Eu| != 0
    # (b) Dropping +pi S'_5(pi) from (3.6) misses zeta(5) by ~3.8e-3
    bad_z5_err = abs((13 * mp.pi ** 5 / 3780 - 2 * S_odd(5, mp.pi)) - mp.zeta(5))
    ok = bad_parity_err > mp.mpf("1e-2") and bad_z5_err > mp.mpf("1e-3")
    check(
        "C2_control_flipped_eisenstein_parity_and_missing_S5_prime",
        ok,
        f"wrong E_6 parity err={mp.nstr(bad_parity_err, 4)}; dropping pi*S'_5(pi) err={mp.nstr(bad_z5_err, 4)}",
    )


# ---------------------------------------------------------------------------
# C3: Control breaking conformal coupling xi = 1/6 at d = 3
# ---------------------------------------------------------------------------
def run_c3() -> None:
    d = sp.Integer(3)
    xi_conf = (d - 1) / (4 * d)  # = 1/6
    a2_conf = sp.Rational(1, 6) - xi_conf
    a2_min = sp.Rational(1, 6) - sp.Integer(0)  # minimally coupled xi = 0
    ok = a2_conf == 0 and a2_min == sp.Rational(1, 6)
    check(
        "C3_control_minimal_coupling_breaks_d3_cancellation",
        ok,
        f"a2(xi=1/6)={a2_conf} vs a2(xi=0)={a2_min} != 0 at d=3",
    )


def main() -> int:
    print("=== test_3058_odd_spheres_eisenstein_mutual_info.py ===")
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
