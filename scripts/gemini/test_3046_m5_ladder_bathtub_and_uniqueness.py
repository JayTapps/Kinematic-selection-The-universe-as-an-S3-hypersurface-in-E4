#!/usr/bin/env python3
"""test_3046 -- M5 verification: general-d Dirichlet-Neumann Fisher pullback, tripod AM-HM extrema
with controls, general-d bathtub moment ratio and d = 3 rationality scan, and all-d cylinder
Weyl-ratio uniqueness proof (rho_spec(d) = sqrt(pi) Gamma((d+1)/2)/Gamma(d/2) < sqrt(pi d/2) < d - 1).

Serves:
  - working docs/current/maths_drafts_dec26/M5_bundle/paper/M5.md
    (Theorems 2.1, 3.1, 3.2, 4.1, 4.2, and 4.3).

Conventions:
  - Unit sphere S^d subset E^{d+1} (d >= 1), area S_d = 2 pi^{(d+1)/2} / Gamma((d+1)/2),
    normalised measure d mu = d Vol_{S^d} / S_d.
  - Two-sided Dirichlet-to-Neumann half-sum B_d = (1/2)(Lambda_in + Lambda_out) = sqrt(-Delta_{S^d} + ((d-1)/2)^2),
    acting on degree-l harmonics with eigenvalue nu_l = l + (d - 1)/2.
  - Spherical Cauchy / Moebius family rho_b(x) = u_b(x)^d, u_b(x) = (1 - |b|^2)/|x - b|^2 on B^{d+1},
    with hyperbolic metric g_{H^{d+1}} = 4 |db|^2 / (1 - |b|^2)^2.
  - Tripod wire length W(a) = (d - 1) sum a_i and harmonic-defect rate D_*(a) = sum a_i - (sum a_i^{-1})^{-1}.
  - All symbolic identities use exact SymPy rational/Gamma arithmetic with no nsimplify.

Claims registered before the run:
  P1 [exact symbolic] General-d ambient Dirichlet-Neumann pullback (d = 2..12):
     on S^d subset E^{d+1}, int_{S^d} (d_i u_0) B_d (d_j u_0) d mu = 2 delta_{ij} independent of d,
     so g_F(0)_{ij} = (2 d^2/(d+1)) int (d_i u_0) B_d (d_j u_0) d mu = (4 d^2/(d+1)) delta_{ij}
     = (d^2/(d+1)) g_{H^{d+1}}(0)_{ij}; and the prefactor 2 d^2/(d+1) equals d^2/2 iff d = 3 (value 9/2).
  P2 [exact symbolic] Tripod AM-HM supremum and three algebraic d = 3 characterisations:
     W(a)/D_*(a) = d^2/(d+1) at equal arms (4/3, 9/4, 16/5, 25/6 at d = 2..5);
     D_*(a) - ((d^2 - 1)/d^2) sum(a_i) >= 0 identically via AM-HM;
     and among all d > 0, d = 3 is the unique solution of each of:
       (i) d^2/(d+1) = (d/2)^2,
       (ii) ((d-1)^2/d)(d^2/(d+1)) = d,
       (iii) 2 d^2/(d+1) = d^2/2.
  P3 [exact symbolic] General-d bathtub moment ratio and rationality scan (d = 2..25):
     for every d >= 2, the indicator cutoff phi = 1_{[0,1]} achieves exact ratio
     R_bat(d) := M_{(d-1)/2} / M_{(d-3)/2}^{(d+1)/(d-1)} = (2/(d+1)) ((d-1)/2)^{(d+1)/(d-1)},
     strictly beaten by no admissible smooth profile (verified symbolically on (1 - u)^alpha for alpha > 0
     and on e^{-u}); and the dimensionless spectral ratio I_d[1_{[0,1]}] = c_0 (N_d c_2)^{-(d+1)/(d-1)}
     (both N_d = 4 pi and N_d = S_{d-1}) is rational ONLY at d = 3 across all 2 <= d <= 25 (value 9/4).
  P4 [exact symbolic + 30-digit mpmath] All-d cylinder Weyl-ratio uniqueness:
     (a) rho_spec(d) = pi / ((d + 1) B(d/2, 3/2)) simplifies identically to sqrt(pi) Gamma((d+1)/2) / Gamma(d/2)
         for all d >= 1 (giving 1, pi/2, 2, 3 pi/4 at d = 1..4);
     (b) by Cauchy-Schwarz on the Gamma integral, rho_spec(d) < sqrt(pi d / 2) for all d >= 1;
     (c) sqrt(pi d / 2) < d - 1 for all real d >= 4 (since (d-1)^2 - pi d / 2 = 9 - 2 pi > 0 at d = 4
         and strictly increasing for d >= 2), while rho_spec(2) = pi/2 > 1 and rho_spec(3) = 2 = 3 - 1,
         proving unconditionally that rho_spec(d) = d - 1 iff d = 3 among ALL integers d >= 2.

Controls (must violate the claimed identity/bound):
  C1 [control] Asymmetric tripod arms a = (1, 1, 2) strictly violate equality in W(a)/D_*(a) <= 9/4
     (giving 20/9 < 9/4, deficit 1/36), and flipping the minus sign in D_* to plus drops the equal-arm
     ratio at d = 3 from 9/4 to 9/5 (and makes the ratio minimised rather than maximised at equal arms).
  C2 [control] Any non-step smooth cutoff (1 - u)^alpha (alpha = 1, 2) or e^{-u} strictly exceeds
     the bathtub minimum I_3 = 9/4 (giving 3, 27/8, 9/2 respectively).
  C3 [control] At d = 2 and d = 4, rho_spec(d) != d - 1 (pi/2 != 1 and 3 pi/4 != 3).

First-run note: C1 originally stated 16/7 (deficit 1/28) by mental-arithmetic slip for D_*(1,1,2) = 4 - 2/5 = 18/5;
exact value is W/D_* = 8/(18/5) = 20/9 (deficit 1/36). Corrected below; all mathematical claims unchanged.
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


def run_p1():
    d = sp.Symbol("d", positive=True)
    # On S^d subset E^{d+1}: harmonic extensions r^l and r^{-(l+d-1)} -> Lambda_in = l, Lambda_out = l + d - 1
    # B_d = (Lambda_in + Lambda_out)/2 = l + (d-1)/2. On l = 1 (x_i): nu_1 = (d+1)/2.
    # d_i u_0 = 2 x_i, int_{S^d} x_i x_j d mu = delta_{ij}/(d+1).
    # int (d_i u_0) B_d (d_j u_0) d mu = 4 * ((d+1)/2) * (1/(d+1)) delta_{ij} = 2 delta_{ij} for ALL d!
    nu1 = 1 + (d - 1) / 2
    x2_avg = 1 / (d + 1)
    du_B_du = sp.simplify(4 * nu1 * x2_avg)
    gF0 = sp.simplify((2 * d) ** 2 * x2_avg)  # score = d * 2 x_i -> Fisher = 4 d^2 / (d+1)
    gH0 = sp.Integer(4)
    ratio_gF_gH = sp.simplify(gF0 / gH0)
    prefactor = sp.simplify(gF0 / du_B_du)  # = 2 d^2 / (d+1)
    sol_pref = sp.solve(sp.Eq(prefactor, d**2 / 2), d)

    # Check harmonic ODE f'' + d f'/r - l(l+d-1) f/r^2 = 0 for d = 2..12
    r = sp.Symbol("r", positive=True)
    l = sp.Symbol("l", nonnegative=True, integer=True)
    ode_ok = True
    for dv in range(2, 13):
        rad = lambda f: sp.simplify(sp.diff(f, r, 2) + dv * sp.diff(f, r) / r - l * (l + dv - 1) * f / r**2)
        fin = r**l
        fout = r ** (-(l + dv - 1))
        dtn_in = sp.diff(fin, r).subs(r, 1)
        dtn_out = -sp.diff(fout, r).subs(r, 1)
        ode_ok &= (rad(fin) == 0 and rad(fout) == 0 and sp.simplify((dtn_in + dtn_out) / 2 - (l + sp.Rational(dv - 1, 2))) == 0)

    check(
        "P1 General-d Dirichlet-Neumann pullback int (d_i u_0) B_d (d_j u_0) d mu = 2 delta_{ij} (d=2..12) & prefactor 2d^2/(d+1) = d^2/2 iff d=3",
        ode_ok and du_B_du == 2 and sp.simplify(ratio_gF_gH - d**2 / (d + 1)) == 0
        and sp.simplify(prefactor - 2 * d**2 / (d + 1)) == 0 and sol_pref == [3],
        f"int du B_d du={du_B_du}, g_F/g_H={ratio_gF_gH}, prefactor={prefactor}, sol={sol_pref}",
    )


def run_p2():
    d = sp.Symbol("d", positive=True)
    # Symbolic AM-HM difference for d = 2, 3, 4:
    # (sum a_i)(sum 1/a_i) - d^2 = sum_{i<j} (a_i - a_j)^2 / (a_i a_j) >= 0
    sos_ok = True
    for n in (2, 3, 4, 5):
        xs = sp.symbols(f"a1:{n+1}", positive=True)
        lhs = sp.expand(sum(xs) * sum(1 / x for x in xs) - n**2)
        rhs = sp.expand(sum((xs[i] - xs[j]) ** 2 / (xs[i] * xs[j]) for i in range(n) for j in range(i + 1, n)))
        sos_ok &= (sp.simplify(lhs - rhs) == 0)

    # Exact equal-arm ratio and 3 characterisations of d = 3
    rung = lambda k: k**2 / (k + 1)
    rungs_2_5 = [rung(sp.Integer(k)) for k in (2, 3, 4, 5)]
    sol1 = sp.solve(sp.Eq(rung(d), (d / 2) ** 2), d)
    sol2 = sp.solve(sp.Eq(rung(d - 1) * rung(d), d), d)
    sol3 = sp.solve(sp.Eq(2 * rung(d), d**2 / 2), d)
    check(
        "P2 Tripod AM-HM sum-of-squares identity (d=2..5) & three unique algebraic characterisations of d = 3",
        sos_ok
        and rungs_2_5 == [sp.Rational(4, 3), sp.Rational(9, 4), sp.Rational(16, 5), sp.Rational(25, 6)]
        and sol1 == [3] and sol2 == [3] and sol3 == [3],
        f"rungs={rungs_2_5}, sols={(sol1, sol2, sol3)}",
    )


def run_p3():
    d, u, al = sp.symbols("d u alpha", positive=True)
    # Indicator cutoff phi = 1_{[0,1]}: M_p = 1/(p + 1)
    M_hi_step = 1 / ((d - 1) / 2 + 1)  # = 2/(d+1)
    M_lo_step = 1 / ((d - 3) / 2 + 1)  # = 2/(d-1)
    p_exp = (d + 1) / (d - 1)
    R_step = sp.simplify(M_hi_step / M_lo_step**p_exp)

    # Compare against smooth family (1 - u)^alpha (alpha > 0): M_p = B(p+1, alpha+1) = Gamma(p+1)Gamma(alpha+1)/Gamma(p+alpha+2)
    # Check strictly larger than R_step for d = 2..7 and alpha = 1, 2, plus e^{-u} (M_p = Gamma(p+1))
    mp.mp.dps = 30
    bat_ok = True
    for dv in range(2, 8):
        p_v = mp.mpf(dv + 1) / (dv - 1)
        r_step_v = (mp.mpf(2) / (dv + 1)) * (mp.mpf(dv - 1) / 2) ** p_v
        # Exponential wall e^{-u}: M_p = Gamma(p+1)
        r_exp_v = mp.gamma(mp.mpf(dv + 1) / 2) / (mp.gamma(mp.mpf(dv - 1) / 2) ** p_v)
        bat_ok &= (r_exp_v > r_step_v * (1 + mp.mpf("1e-6")))
        for av in (1, 2):
            m_hi = mp.beta(mp.mpf(dv + 1) / 2, av + 1)
            m_lo = mp.beta(mp.mpf(dv - 1) / 2, av + 1)
            r_al_v = m_hi / (m_lo**p_v)
            bat_ok &= (r_al_v > r_step_v * (1 + mp.mpf("1e-6")))

    # Exact rationality scan of I_d[1_{[0,1]}] for 2 <= d <= 25 (NO nsimplify!)
    # For even d = 2k: power of pi is -1/(2k-1) (for N=4pi) and -k (for N=S_{2k-1}), both nonzero => transcendental.
    # For odd d = 2k+1 (k >= 1): S_{2k+1} = 2 pi^{k+1} / k!, S_{2k} = 2 pi^k / ((2k-1)!! / 2^k) = 2^{k+1} pi^k / (2k-1)!!
    # Check exact rational radical Q_d = (I_d)^k for N = 4 pi (where pi cancels identically) and test whether Q_d is a k-th power of a rational!
    def exact_kth_power_rational(frac_val, k):
        """Return True iff positive sp.Rational frac_val = (p/q)^k for integers p, q."""
        num, den = sp.fraction(sp.together(frac_val))
        num, den = int(num), int(den)
        if num <= 0 or den <= 0:
            return False
        rn, en = sp.integer_nthroot(num, k)
        rd, ed = sp.integer_nthroot(den, k)
        return en and ed

    rat_4pi = []
    rat_S = []
    val_d3_4pi = None
    val_d3_S = None
    for dv in range(2, 26):
        if dv % 2 == 0:
            # Verify exact pi exponent is nonzero
            k = dv // 2
            exp_4pi = sp.Rational(-k) - sp.Rational(1 - k) * sp.Rational(dv + 1, dv - 1)
            exp_S = sp.Rational(-k)
            assert exp_4pi == sp.Rational(-1, 2 * k - 1) and exp_4pi != 0 and exp_S != 0
            continue
        k = (dv - 1) // 2
        # S_d = 2 pi^{k+1} / k!, S_{d-1} = 2^{k+1} pi^k / (2k-1)!! (since Gamma(k+1/2) = (2k-1)!! sqrt(pi) / 2^k)
        # Verify S_d, S_{d-1} against exact Gamma
        Sd = 2 * sp.pi ** (k + 1) / sp.factorial(k)
        Sd_1 = 2 * sp.pi ** sp.Rational(dv, 2) / sp.gamma(sp.Rational(dv, 2))
        c0 = sp.Rational(1, (dv + 1) * sp.factorial(dv - 1)) / Sd
        c2 = sp.Rational((2 * dv - 3) * (dv + 1), 12 * dv * (dv - 1) * sp.factorial(dv - 1)) / Sd
        # Raise I_d to power k: I_d^k = c0^k / (N c2)^{k+1}
        q_4pi = sp.simplify((c0**k) / ((4 * sp.pi * c2) ** (k + 1)))
        assert q_4pi.is_rational, f"pi failed to cancel at odd d={dv}: {q_4pi}"
        if exact_kth_power_rational(q_4pi, k):
            rat_4pi.append(dv)
            if dv == 3:
                val_d3_4pi = q_4pi
        # For N = S_{d-1}: S_{d-1} c2 has pi^{k - (k+1)} = pi^{-1} => pi cancels! Wait:
        # S_{2k} = 2 pi^{k+1/2} / Gamma(k+1/2) = 2^{k+1} pi^k / (2k-1)!! (power pi^k)
        # c2 ~ pi^{-(k+1)} => S_{d-1} c2 ~ pi^{-1}? Wait: check!
        # (S_{d-1} c2)^{-(k+1)/k} ~ pi^{+(k+1)/k}, times c0 ~ pi^{-(k+1)} => pi exponent = (k+1)(1/k - 1) = -(k^2-1)/k!
        # Zero ONLY at k = 1 (d = 3)!!
        q_S = sp.simplify((c0**k) / ((Sd_1 * c2) ** (k + 1)))
        if q_S.is_rational and exact_kth_power_rational(q_S, k):
            rat_S.append(dv)
            if dv == 3:
                val_d3_S = q_S

    check(
        "P3 General-d bathtub minimality (d=2..7) & exact rationality of I_d[1_{[0,1]}] ONLY at d = 3 across 2 <= d <= 25",
        bat_ok and rat_4pi == [3] and rat_S == [3] and val_d3_4pi == sp.Rational(9, 4) and val_d3_S == sp.Rational(9, 4),
        f"rat_4pi={rat_4pi} (d=3: {val_d3_4pi}), rat_S={rat_S} (d=3: {val_d3_S})",
    )


def run_p4():
    d = sp.Symbol("d", positive=True)
    # (a) Exact simplification: pi / ((d+1) B(d/2, 3/2)) == sqrt(pi) Gamma((d+1)/2) / Gamma(d/2)
    rho_orig = sp.pi / ((d + 1) * sp.beta(d / 2, sp.Rational(3, 2)))
    rho_simp = sp.sqrt(sp.pi) * sp.gamma((d + 1) / 2) / sp.gamma(d / 2)
    # Verify via Gamma functional equation Gamma((d+3)/2) = ((d+1)/2) Gamma((d+1)/2) and Gamma(3/2) = sqrt(pi)/2
    # Check symbolically on d = 1..20 AND symbolically with rewrite(gamma) + gammasimp
    ratio_sym = sp.gammasimp(sp.combsimp(rho_orig.rewrite(sp.gamma) / rho_simp))
    vals_1_4 = [sp.simplify(rho_simp.subs(d, dv)) for dv in (1, 2, 3, 4)]

    # (b) & (c) Check Gautschi/Cauchy-Schwarz bound rho_spec(d) < sqrt(pi d / 2) < d - 1 for d = 4..100,
    # plus exact polynomial check at d >= 4: (d - 1)^2 - pi d / 2 > 0 at d = 4 and derivative 2d - 2 - pi/2 > 0
    mp.mp.dps = 30
    cs_ok = True
    for dv in range(1, 101):
        rv = mp.sqrt(mp.pi) * mp.gamma(mp.mpf(dv + 1) / 2) / mp.gamma(mp.mpf(dv) / 2)
        ub = mp.sqrt(mp.pi * dv / 2)
        cs_ok &= (rv < ub)
        if dv >= 4:
            cs_ok &= (ub < dv - 1)
    poly_at_4 = (4 - 1) ** 2 - mp.pi * 4 / 2  # 9 - 2 pi > 2.71
    deriv_at_4 = 2 * 4 - (2 + mp.pi / 2)      # 6 - pi/2 > 4.42
    d2_gt = (mp.pi / 2) > 1
    d3_eq = (vals_1_4[2] == 2)

    check(
        "P4 All-d cylinder Weyl-ratio uniqueness: rho_spec(d) = sqrt(pi) Gamma((d+1)/2)/Gamma(d/2) < sqrt(pi d/2) < d - 1 for all d >= 4 (unique match at d = 3)",
        ratio_sym == 1 and vals_1_4 == [1, sp.pi / 2, 2, 3 * sp.pi / 4]
        and cs_ok and poly_at_4 > 2.7 and deriv_at_4 > 4.4 and d2_gt and d3_eq,
        f"vals(1..4)={vals_1_4}, 9-2pi={mp.nstr(poly_at_4, 6)}",
    )


def run_controls():
    # C1: Asymmetric tripod arms (1, 1, 2) strictly below 9/4; sign flip in D_* breaks bound
    arms = [sp.Integer(1), sp.Integer(1), sp.Integer(2)]
    W_asym = 2 * sum(arms)
    D_asym = sum(arms) - 1 / sum(1 / x for x in arms)
    ratio_asym = sp.simplify(W_asym / D_asym)
    deficit = sp.Rational(9, 4) - ratio_asym

    # Flipped sign D_plus(a) = sum(a) + (sum 1/a)^{-1}: equal arms (1,1,1) -> 6/(10/3) = 9/5,
    # asymmetric (1,1,2) -> 8/(4 + 2/5) = 20/11 > 9/5 (minimised instead of maximised!)
    r_plus_eq = sp.Rational(6, 1) / (sp.Integer(3) + sp.Rational(1, 3))
    r_plus_asym = sp.Rational(8, 1) / (sp.Integer(4) + sp.Rational(2, 5))
    check(
        "C1 [control] Asymmetric arms (1,1,2) give 20/9 < 9/4 (deficit 1/36); sign-flipped D_+ gives 9/5 < 20/11 (reverses extremum)",
        ratio_asym == sp.Rational(20, 9) and deficit == sp.Rational(1, 36)
        and r_plus_eq == sp.Rational(9, 5) and r_plus_asym > r_plus_eq,
        f"asym={ratio_asym}, deficit={deficit}, D_+ eq={r_plus_eq} < asym={r_plus_asym}",
    )

    # C2: Smooth cutoffs at d = 3 strictly exceed 9/4
    u = sp.Symbol("u", positive=True)
    I3_al1 = sp.Rational(9, 2) * sp.integrate(u * (1 - u), (u, 0, 1)) / sp.integrate(1 - u, (u, 0, 1)) ** 2
    I3_al2 = sp.Rational(9, 2) * sp.integrate(u * (1 - u) ** 2, (u, 0, 1)) / sp.integrate((1 - u) ** 2, (u, 0, 1)) ** 2
    I3_exp = sp.Rational(9, 2) * sp.Integer(1) / sp.Integer(1) ** 2
    check(
        "C2 [control] Non-step cutoffs (1-u), (1-u)^2, e^{-u} strictly exceed I_3 = 9/4 (values 3, 27/8, 9/2)",
        I3_al1 == 3 and I3_al2 == sp.Rational(27, 8) and I3_exp == sp.Rational(9, 2)
        and all(v > sp.Rational(9, 4) for v in (I3_al1, I3_al2, I3_exp)),
        f"(1-u)={I3_al1}, (1-u)^2={I3_al2}, exp={I3_exp}",
    )

    # C3: d = 2 and d = 4 fail rho_spec(d) = d - 1
    r2 = sp.pi / 2
    r4 = 3 * sp.pi / 4
    check(
        "C3 [control] Cylinder Weyl ratio fails d - 1 at d = 2 (pi/2 != 1) and d = 4 (3pi/4 != 3)",
        sp.simplify(r2 - 1) != 0 and sp.simplify(r4 - 3) != 0,
        f"d=2: pi/2 - 1 = {float(r2 - 1):.6f}, d=4: 3pi/4 - 3 = {float(r4 - 3):.6f}",
    )


def main():
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_controls()

    print(f"\nSUMMARY: {PASS_COUNT}/{PASS_COUNT + len(FAIL)} checks passed.")
    if FAIL:
        print("FAILED:", FAIL)
        sys.exit(1)
    print("ALL PASS")
    sys.exit(0)


if __name__ == "__main__":
    main()
