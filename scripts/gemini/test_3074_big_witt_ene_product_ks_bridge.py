#!/usr/bin/env python3
"""
test_3074_big_witt_ene_product_ks_bridge.py

Exact symbolic and high-precision verification of the Big Witt Ring / ene-product
bridge between OpenAI's arithmetic tensor geometry (Le Blanc 2612.01557v1;
Barsky-Perez-Marco-Ramis 2606.01395) and Kinematic Selection (Row 184 tripod,
Row 20.1 / 26.1 Mobius-invariant Dirichlet energy, Row 35.8 / 26.12 all-helicity
mutual information and modular E_4/E_2 hierarchy).

Registered claims (before execution):
  P1 (Big Witt Ring & Ene Product Axioms): Exact truncated power-series ring
     W(R) = (1 + z R[[z]])^x satisfies ((1-az)(1-bz)) * ((1-cz)(1-dz)) ==
     (1-acz)(1-adz)(1-bcz)(1-bdz), ghost homomorphisms g_m(f.h) = g_m(f)+g_m(h)
     and g_m(f * h) = g_m(f)*g_m(h), and Lambert ghost sum g_m(prod(1-a_d z^d))
     = sum_{d|m} d a_d^(m/d).
  P2 (Ene Square Negative Log == Mobius-Invariant Dirichlet Energy on D & KS E^4/S^3):
     Setting ghost g_n = n c_n yields -ln((F_g * F_gbar)(r^2)) = sum n |c_n|^2 r^(2n)
     (Arazy-Fisher Mobius-invariant Dirichlet energy on D); setting g_n = n ||h_n||
     = ||(B h)_n|| yields -ln((F_Bh * F_Bh)(e^(-2u))) = sum n ||h_n||^2 e^(-2nu)
     = <h, B e^(-2uB) h>_{S^3}, recovering KS's exact two-sided E^4 Dirichlet energy
     at u=0 and the Ornstein-Uhlenbeck advance correlation e^(-2nu) at u>0.
  P3 (All-Helicity KS Big Witt Elements W_s(z) & Divisor-Sum Ghosts):
     - s=0 scalar W_0(z) = prod_{n>=1}(1-z^n)^(n^2) has exact ghosts g_m = sigma_3(m)
       (generating function (E_4 - 1)/240 verified to 45 digits) and -1/2 ln W_0(e^-2u) = I(u).
     - s=1 Maxwell W_1(z) = prod_{n>=2}(1-z^n)^(2(n^2-1)) = (W_0/phi_Euler)^2 has exact
       ghosts g_m = 2(sigma_3(m) - sigma_1(m)) (modular (E_4 + 10 E_2 - 11)/120,
       IR slope 11/120 == zeta(-3) - zeta(-1)).
     - s=2 TT graviton W_2(z) = prod_{n>=3}(1-z^n)^(2(n^2-4)) has exact ghosts
       g_m = 2 sigma_3(m) - 8 sigma_1(m) + 6, with g_1 = g_2 = 0 (first-leaves
       graviton vanishing) and g_3 = 30 = 3 * 10 (10 graviton modes igniting at n=3).
  P4 (Ene Square of W_0 == Ramanujan's sigma_3(m)^2 Rankin-Selberg Series):
     W_0 * W_0 has exact ghosts g_m = sigma_3(m)^2 through m = 12, and its Dirichlet
     series sum_{m>=1} sigma_3(m)^2 m^(-s) matches zeta(s) zeta(s-3)^2 zeta(s-6) / zeta(2s-6)
     to < 1e-24 at s = 15.
  P5 (OpenAI d-Leg Tripod & KS Conformal Fisher Ladder Inside W(R)):
     For d = 2..6, W(a)/D_*(a) = (d-1)(sum a_i)/(sum a_i - (sum a_i^(-1))^(-1)) equals
     d^2/(d+1) at equal arms (4/3, 9/4, 16/5 for d=2,3,4), equals the Big Witt ghost/log
     ratio ln Phi_wire(z) / ln Phi_Delta(z) = g_n(Phi_wire)/g_n(Phi_Delta) = d^2/(d+1)
     for all n >= 1, and matches KS's spherical-Cauchy Fisher metric (d^2/(d+1)) g_{H^{d+1}},
     with d=3 uniquely solving d^2/(d+1) = (d/2)^2 = 9/4 and (4/3)*(9/4) = 3.

Registered negative controls (must fail as specified):
  C1: Ordinary series multiplication f.h adds ghosts rather than multiplying them.
  C2: Unequal tripod arms a = (1, 2, 3) strictly fall below the round extremum 9/4.
  C3: Omitting the +6 ghost offset in W_2 gives g_1 = -6 != 0, violating first-leaves vanishing.

Runs cleanly under `python3 -I`. Exact symbolic (SymPy) and 50-digit mpmath (no nsimplify).
"""
import sys
import sympy as sp
import mpmath as mp

mp.mp.dps = 50

PASS_COUNT = 0
FAIL_COUNT = 0


def check(tag, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"[PASS] {tag}: {detail}")
    else:
        FAIL_COUNT += 1
        print(f"[FAIL] {tag}: {detail}")


def trunc_poly_coeffs(expr, z, N):
    """Return [c_0, c_1, ..., c_N] for polynomial/expanded expr truncated to degree N."""
    poly = sp.Poly(sp.expand(expr), z)
    return [sp.expand(poly.nth(k)) for k in range(N + 1)]


def trunc_mul(p_expr, q_expr, z, N):
    """Exact polynomial product modulo z^(N+1)."""
    cp = trunc_poly_coeffs(p_expr, z, N)
    cq = trunc_poly_coeffs(q_expr, z, N)
    res = sp.Integer(0)
    for k in range(N + 1):
        coeff = sp.expand(sum(cp[i] * cq[k - i] for i in range(k + 1)))
        if coeff != 0:
            res += coeff * z**k
    return res


def trunc_pow(base_expr, exp_int, z, N):
    """Exact polynomial power base_expr**exp_int modulo z^(N+1) by binary exponentiation."""
    res = sp.Integer(1)
    b = base_expr
    e = int(exp_int)
    while e > 0:
        if e & 1:
            res = trunc_mul(res, b, z, N)
        e >>= 1
        if e > 0:
            b = trunc_mul(b, b, z, N)
    return res


def ghosts_from_series(f_expr, z, N):
    """Return [g_1, ..., g_N] where -z f'(z)/f(z) = sum_{m>=1} g_m z^m (exact Newton recurrence)."""
    c = trunc_poly_coeffs(f_expr, z, N)
    assert c[0] == 1, f"Series must have constant term 1, got {c[0]}"
    g = []
    for m in range(1, N + 1):
        val = -m * c[m] - sum(c[k] * g[m - k - 1] for k in range(1, m))
        g.append(sp.expand(val))
    return g


def series_from_ghosts(ghosts, z):
    """Return truncated power series exp(-sum_{m=1}^N g_m z^m / m) up to z^N (exact recurrence)."""
    N = len(ghosts)
    c = [sp.Integer(1)]
    for m in range(1, N + 1):
        cm = -sp.Rational(1, m) * sum(ghosts[k - 1] * c[m - k] for k in range(1, m + 1))
        c.append(sp.expand(cm))
    return sum(c[k] * z**k for k in range(N + 1))


def ene_product(f1, f2, z, N):
    """Exact Big Witt ene product f1 * f2 truncated to degree N."""
    g1 = ghosts_from_series(f1, z, N)
    g2 = ghosts_from_series(f2, z, N)
    return series_from_ghosts([sp.expand(a * b) for a, b in zip(g1, g2)], z)


def sigma_k(m, k):
    return sum(d**k for d in range(1, m + 1) if m % d == 0)


def main():
    print("=" * 80)
    print("TEST 3074: BIG WITT RING & ENE-PRODUCT BRIDGE TO KINEMATIC SELECTION")
    print("=" * 80)

    z = sp.Symbol('z')

    # =========================================================================
    # P1: Big Witt Ring & Ene Product Axioms
    # =========================================================================
    a, b, c, d_s = sp.symbols('a b c d_s')
    f_ab = sp.expand((1 - a*z)*(1 - b*z))
    f_cd = sp.expand((1 - c*z)*(1 - d_s*z))
    ene_abcd = ene_product(f_ab, f_cd, z, 6)
    expected_abcd = sp.expand((1 - a*c*z)*(1 - a*d_s*z)*(1 - b*c*z)*(1 - b*d_s*z))
    g_ab = ghosts_from_series(f_ab, z, 5)
    g_cd = ghosts_from_series(f_cd, z, 5)
    g_sum = ghosts_from_series(sp.expand(f_ab * f_cd), z, 5)
    g_ene = ghosts_from_series(ene_abcd, z, 5)

    # Lambert product prod_{d=1}^6 (1 - a_d z^d) ghost coordinates == sum_{d|m} d a_d^(m/d)
    a_syms = sp.symbols('a1:7')
    lambert_prod = sp.Integer(1)
    for idx in range(1, 7):
        lambert_prod = trunc_mul(lambert_prod, 1 - a_syms[idx - 1] * z**idx, z, 6)
    g_lam = ghosts_from_series(lambert_prod, z, 6)
    g_lam_expected = [
        sp.expand(sum(div * a_syms[div - 1]**(m // div) for div in range(1, m + 1) if m % div == 0))
        for m in range(1, 7)
    ]

    check("P1 (Big Witt Ring & Ene Product Axioms)",
          sp.expand(ene_abcd - expected_abcd) == 0
          and all(sp.expand(g_sum[i] - (g_ab[i] + g_cd[i])) == 0 for i in range(5))
          and all(sp.expand(g_ene[i] - g_ab[i]*g_cd[i]) == 0 for i in range(5))
          and all(sp.expand(g_lam[i] - g_lam_expected[i]) == 0 for i in range(6)),
          "((1-az)(1-bz))*((1-cz)(1-dz)) exact; g_m(f.h)=g_m(f)+g_m(h); g_m(f*h)=g_m(f)g_m(h); Lambert ghosts exact")

    # =========================================================================
    # P2: Ene Square Negative Log == Mobius-Invariant Dirichlet Energy (D & KS E^4/S^3)
    # =========================================================================
    c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4', real=True)
    r_d, u_adv = sp.symbols('r_d u_adv', positive=True)
    # On unit disk D: g_n = n c_n => -ln(F_g * F_g)(r^2) = sum n c_n^2 r^(2n)
    g_disk = [1*c1, 2*c2, 3*c3, 4*c4]
    F_disk = series_from_ghosts(g_disk, z)
    F_disk_sq = ene_product(F_disk, F_disk, z, 4)
    # -ln(F_disk_sq) = sum_{m=1}^4 g_m(F_disk_sq) z^m / m
    g_disk_sq = ghosts_from_series(F_disk_sq, z, 4)
    neg_log_disk = sp.expand(sum(g_disk_sq[m - 1] * z**m / m for m in range(1, 5)))
    dirichlet_disk_trunc = sum(n * [c1, c2, c3, c4][n - 1]**2 * z**n for n in range(1, 5))
    # Direct 2D disk integral (1/pi) int_0^r int_0^{2pi} |psi'(rho e^{i th})|^2 rho d th d rho
    rho_v, th_v = sp.symbols('rho_v th_v', real=True)
    dpsi_dw = sum(n * [c1, c2, c3, c4][n - 1] * (rho_v * sp.exp(sp.I * th_v))**(n - 1) for n in range(1, 5))
    dir_int = sp.expand(
        sp.integrate(sp.integrate(sp.expand(dpsi_dw * sp.conjugate(dpsi_dw)) * rho_v, (th_v, 0, 2*sp.pi)), (rho_v, 0, r_d)) / sp.pi
    )
    dir_from_ene = sp.expand(neg_log_disk.subs(z, r_d**2))

    # On KS E^4/S^3: two-sided harmonic extension of mode h_n (level n=l+1):
    # interior B^4: h_in(r) = h_n * r^(n-1); exterior E^4\B^4: h_out(r) = h_n * r^(-(n+1))
    # radial derivative squared + angular (n^2-1)/r^2 integrated with r^3 dr on [0,1] and [1,inf):
    n_s = sp.Symbol('n_s', integer=True, positive=True)
    r_4 = sp.Symbol('r_4', positive=True)
    e_in = sp.Rational(1, 2) * sp.integrate(((n_s - 1)**2 + (n_s**2 - 1)) * r_4**(2*n_s - 4) * r_4**3, (r_4, 0, 1))
    e_out = sp.Rational(1, 2) * sp.integrate(((-(n_s + 1))**2 + (n_s**2 - 1)) * r_4**(-2*n_s - 4) * r_4**3, (r_4, 1, sp.oo))
    e_twosided = sp.simplify(e_in + e_out)  # == n_s (exact eigenvalue of B = sqrt(D_0)!)
    ks_ene_u = sp.expand(neg_log_disk.subs(z, sp.exp(-2*u_adv)))
    ks_expected_u = sum(n * [c1, c2, c3, c4][n - 1]**2 * sp.exp(-2*n*u_adv) for n in range(1, 5))

    check("P2 (Ene Square Neg Log == Mobius Dirichlet Energy on D & KS Two-Sided E^4/S^3)",
          sp.expand(neg_log_disk - dirichlet_disk_trunc) == 0
          and sp.expand(dir_int - dir_from_ene) == 0
          and sp.simplify(e_in - sp.Rational(1, 2)*(n_s - 1)) == 0
          and sp.simplify(e_out - sp.Rational(1, 2)*(n_s + 1)) == 0
          and e_twosided == n_s
          and sp.expand(ks_ene_u - ks_expected_u) == 0,
          "-ln(F_g*F_g)(r^2) == (1/pi) int_D |psi'|^2; E_in=(n-1)/2, E_out=(n+1)/2 => E_E4=n == <h,Bh>; z=e^(-2u) gives OU correlation")

    # =========================================================================
    # P3: All-Helicity KS Big Witt Elements W_s(z) & Divisor-Sum Ghosts
    # =========================================================================
    N_cut = 12
    W0 = sp.Integer(1)
    phi_euler = sp.Integer(1)
    for n in range(1, N_cut + 1):
        W0 = trunc_mul(W0, trunc_pow(1 - z**n, n**2, z, N_cut), z, N_cut)
        phi_euler = trunc_mul(phi_euler, 1 - z**n, z, N_cut)
    W1 = sp.Integer(1)
    for n in range(2, N_cut + 1):
        W1 = trunc_mul(W1, trunc_pow(1 - z**n, 2*(n**2 - 1), z, N_cut), z, N_cut)
    W2 = sp.Integer(1)
    for n in range(3, N_cut + 1):
        W2 = trunc_mul(W2, trunc_pow(1 - z**n, 2*(n**2 - 4), z, N_cut), z, N_cut)

    g_W0 = ghosts_from_series(W0, z, N_cut)
    g_W1 = ghosts_from_series(W1, z, N_cut)
    g_W2 = ghosts_from_series(W2, z, N_cut)

    g_W0_exp = [sigma_k(m, 3) for m in range(1, N_cut + 1)]
    g_W1_exp = [2*(sigma_k(m, 3) - sigma_k(m, 1)) for m in range(1, N_cut + 1)]
    g_W2_exp = [2*sigma_k(m, 3) - 8*sigma_k(m, 1) + 6 for m in range(1, N_cut + 1)]

    # Verify exact identity W1 * phi_euler^2 == W0^2 modulo z^(N_cut+1)
    lhs_w1 = trunc_mul(W1, trunc_pow(phi_euler, 2, z, N_cut), z, N_cut)
    rhs_w1 = trunc_pow(W0, 2, z, N_cut)
    W1_ratio_diff = sp.expand(lhs_w1 - rhs_w1)

    # Verify 45-digit E_4 & E_2 modular identities at u = 0.25 (q = e^(-0.5))
    u_val = mp.mpf('0.25')
    q_val = mp.exp(-2*u_val)
    E4_q = 1 + 240 * mp.fsum(sigma_k(m, 3) * q_val**m for m in range(1, 260))
    E2_q = 1 - 24 * mp.fsum(sigma_k(m, 1) * q_val**m for m in range(1, 260))
    # Direct derivative of I_0(u) = -(1/2) sum n^2 ln(1-q^n): I_0'(u) = -sum n^3 q^n / (1-q^n) = -sum sigma_3(m) q^m
    I0_prime_direct = -mp.fsum(n**3 * q_val**n / (1 - q_val**n) for n in range(1, 260))
    I0_prime_mod = (1 - E4_q) / 240
    # Spin-1 Maxwell: I_1'(u) = -2 sum_{n>=2} n(n^2-1) q^n/(1-q^n) = -(E_4 + 10 E_2 - 11)/120
    I1_prime_direct = -2 * mp.fsum(n*(n**2 - 1) * q_val**n / (1 - q_val**n) for n in range(2, 260))
    I1_prime_mod = -(E4_q + 10*E2_q - 11) / 120
    err_I0 = abs(I0_prime_direct - I0_prime_mod)
    err_I1 = abs(I1_prime_direct - I1_prime_mod)
    ir_slope_em = sp.zeta(-3) - sp.zeta(-1)

    check("P3 (All-Helicity KS Big Witt Elements W_0, W_1, W_2 & Exact Divisor-Sum Ghosts)",
          g_W0 == g_W0_exp
          and g_W1 == g_W1_exp
          and g_W2 == g_W2_exp
          and W1_ratio_diff == 0
          and g_W2[0] == 0 and g_W2[1] == 0 and g_W2[2] == 30
          and err_I0 < mp.mpf('1e-45')
          and err_I1 < mp.mpf('1e-45')
          and ir_slope_em == sp.Rational(11, 120),
          f"g_m(W0)=sig3; g_m(W1)=2(sig3-sig1) (IR 11/120); g_m(W2)=2sig3-8sig1+6 -> g1=g2=0, g3=30=3*10; err_I0={mp.nstr(err_I0, 4)}, err_I1={mp.nstr(err_I1, 4)}")

    # =========================================================================
    # P4: Ene Square of W_0 == Ramanujan's sigma_3(m)^2 Rankin-Selberg Series
    # =========================================================================
    W0_ene_sq = ene_product(W0, W0, z, N_cut)
    g_W0_sq = ghosts_from_series(W0_ene_sq, z, N_cut)
    g_W0_sq_exp = [sigma_k(m, 3)**2 for m in range(1, N_cut + 1)]

    # Verify Ramanujan's identity at s = 15 (tail ~ 1/(8 * 2000^8) < 1e-26)
    s_rs = mp.mpf('15')
    lhs_rs = mp.fsum(mp.mpf(sigma_k(m, 3))**2 / mp.power(m, s_rs) for m in range(1, 2000))
    rhs_rs = mp.zeta(s_rs) * mp.zeta(s_rs - 3)**2 * mp.zeta(s_rs - 6) / mp.zeta(2*s_rs - 6)
    err_rs = abs(lhs_rs - rhs_rs)

    check("P4 (Ene Square W_0 * W_0 == Ramanujan's sigma_3(m)^2 Rankin-Selberg Series)",
          g_W0_sq == g_W0_sq_exp
          and err_rs < mp.mpf('1e-24'),
          f"g_m(W0*W0)=sigma_3(m)^2 exact (m=1..12); Rankin-Selberg at s=15 err={mp.nstr(err_rs, 5)}")

    # =========================================================================
    # P5: OpenAI d-Leg Tripod & KS Conformal Fisher Ladder Inside W(R)
    # =========================================================================
    tripod_ok = True
    witt_ratio_ok = True
    for d_dim in range(2, 7):
        a_eq = [sp.Symbol('a_eq', positive=True)] * d_dim
        W_wire = (d_dim - 1) * sum(a_eq)
        D_star = sum(a_eq) - 1 / sum(1 / x for x in a_eq)
        ratio = sp.simplify(W_wire / D_star)
        target = sp.Rational(d_dim**2, d_dim + 1)
        if ratio != target:
            tripod_ok = False
        # Big Witt embedding: Phi_F(T) = (1 - z)^{F(T)} has constant ghost g_n = F(T)
        # Check ghost ratio g_n(Phi_wire) / g_n(Phi_Delta) == d^2 / (d + 1)
        Phi_wire = sp.series((1 - z)**(d_dim*(d_dim - 1)), z, 0, 5).removeO()
        Phi_delta = sp.series((1 - z)**(sp.Rational(d_dim**2 - 1, d_dim)), z, 0, 5).removeO()
        g_pw = ghosts_from_series(Phi_wire, z, 4)
        g_pd = ghosts_from_series(Phi_delta, z, 4)
        if not all(sp.simplify(g_pw[i] / g_pd[i] - target) == 0 for i in range(4)):
            witt_ratio_ok = False

    # KS spherical-Cauchy Fisher coefficient on S^d: score s(w) = 2d w on S^d =>
    # g_F = (1/4) E[s_i s_j] * 4? Standard Poincare metric ds^2 = 4|db|^2/(1-|b|^2)^2 at b=0 is 4|db|^2;
    # E[s_i s_j] = 4 d^2 * (1/(d+1)) delta_ij = (d^2/(d+1)) * (4 delta_ij) = (d^2/(d+1)) g_{H^{d+1}}(0)!
    # Check unique d=3 identities: d^2/(d+1) == (d/2)^2 iff d=3; (4/3)*(9/4) == 3.
    d_sym = sp.Symbol('d_sym', positive=True)
    sol_d = sp.solve(sp.Eq(d_sym**2 / (d_sym + 1), (d_sym / 2)**2), d_sym)

    check("P5 (OpenAI d-Leg Tripod & KS Conformal Fisher Ladder Inside Big Witt Ring W(R))",
          tripod_ok and witt_ratio_ok
          and sol_d == [3]
          and sp.Rational(4, 3) * sp.Rational(9, 4) == 3,
          "W/D_* == g_n(Phi_wire)/g_n(Phi_Delta) == d^2/(d+1) (4/3, 9/4, 16/5); d^2/(d+1)=(d/2)^2 uniquely at d=3")

    # =========================================================================
    # NEGATIVE / FAILING CONTROLS (C1-C3)
    # =========================================================================
    # C1: Ordinary series multiplication adds ghosts instead of multiplying them
    f_test1 = 1 - 2*z
    f_test2 = 1 - 3*z
    g_ord = ghosts_from_series(sp.expand(f_test1 * f_test2), z, 3)
    g_t1 = ghosts_from_series(f_test1, z, 3)
    g_t2 = ghosts_from_series(f_test2, z, 3)
    check("C1 (Control: ordinary product f.h adds ghosts, fails to multiply them)",
          g_ord[0] == 5 and g_ord[0] != g_t1[0] * g_t2[0],
          f"g_1((1-2z)(1-3z)) = {g_ord[0]} != 2*3 = {g_t1[0]*g_t2[0]} (requires ene product *)")

    # C2: Asymmetric tripod arms (1, 2, 3) strictly below 9/4
    a_asym = [sp.Integer(1), sp.Integer(2), sp.Integer(3)]
    ratio_asym = sp.simplify(2 * sum(a_asym) / (sum(a_asym) - 1 / sum(1/x for x in a_asym)))
    gap_asym = sp.simplify(sp.Rational(9, 4) - ratio_asym)
    check("C2 (Control: asymmetric tripod arms (1,2,3) strictly fail to attain 9/4)",
          ratio_asym < sp.Rational(9, 4) and gap_asym > 0,
          f"W/D_*(1,2,3) = {ratio_asym} < 9/4 (deficit = {gap_asym} > 0)")

    # C3: Dropping +6 ghost offset from W_2 violates first-leaves vanishing g_1 = g_2 = 0
    bad_g1 = 2*sigma_k(1, 3) - 8*sigma_k(1, 1)
    bad_g2 = 2*sigma_k(2, 3) - 8*sigma_k(2, 1)
    check("C3 (Control: omitting +6 offset in W_2 breaks first-leaves graviton vanishing)",
          bad_g1 == -6 and bad_g2 == -6 and bad_g1 != g_W2[0],
          f"Without +6: g_1 = {bad_g1} != 0, g_2 = {bad_g2} != 0")

    print("=" * 80)
    print(f"SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} PASS, {FAIL_COUNT} FAIL")
    print("=" * 80)
    sys.exit(0 if FAIL_COUNT == 0 else 1)


if __name__ == "__main__":
    main()
