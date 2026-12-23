#!/usr/bin/env python3
"""
test_649_polya_backbone_krein_string.py
KS RH Krein-String Backbone — 60-Parameter Zeta Cauer LC Verification (360 digits),
KS Bare n=1 Reflection-Cusp Breakdown at a_6, and Polya's Smooth Liouville-Morse
Wall as Zeta's Proved-Positive Backbone (a_j^(zeta) = a_j^(Polya) * (1 + delta_j)).

Targets: KS §44, §54.6-54.8, §69.4; NOTES §17.2 (x20 L1), §15.7;
         KS_RH_Unified_Monograph_nov26 §5.8, §7.3; ledger row 53.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: 60-parameter zeta Cauer LC / Krein string at 360-digit precision
           (N_mom = 60, purely from zeta & digamma at s = 1/2, ZERO zeros used):
           (a) all 60 parameters a_0..a_59 are strictly positive (min > 14.0, max > 240.0);
           (b) characteristic impedance Z_j = 2*sqrt(a_{2j+1}/a_{2j}) crosses Clock-I's
               round-leaf limit pi by rung j = 15 (Z_15 > pi) and climbs to Z_29 > 3.65,
               separating logarithmic zero density from Clock I's constant density.
  P2 [C3]: KS bare n=1 reflected cusp kernel Phi_1(|u|) (zero primes, non-smooth cusp
           at u = 0 on the reflection leaf):
           matches full zeta's a_0..a_4 within 3%, then explodes negative at j = 6
           (a_6 < -2000), proving that healing the u=0 reflection cusp via the integer
           comb (Jacobi theta inversion) is essential to keep the string passive.
  P3 [C2]: Polya's (1926) smooth C^inf Liouville-Morse wall Phi*(u)
           = 4*pi^2*(e^(9u/2) + e^(-9u/2))*exp(-2*pi*cosh(2u)) (zero primes, zeros
           proved real unconditionally -> a_j^(Polya) > 0 for all j):
           (a) all 24 computed parameters a_0..a_23^(Polya) are strictly positive;
           (b) from rung j = 1 to 11 (indices k = 2..23), full zeta tracks Polya's
               proved-positive ladder within +/-13%: max |a_k^(zeta)/a_k^(Polya) - 1| < 0.13,
               and characteristic impedance matches within 6% across j = 1..11.
"""

import sys
import time
import mpmath as mp


def compute_half_line_moments(N_mom):
    M_deg = 2 * N_mom + 2
    z_c = [mp.zeta(mp.mpf("0.5"), derivative=m) / mp.factorial(m) for m in range(M_deg + 1)]
    ld = [mp.mpf(0)] * M_deg
    for m in range(M_deg):
        s = (m + 1) * z_c[m + 1]
        for j in range(m):
            s -= z_c[m - j] * ld[j]
        ld[m] = s / z_c[0]

    mu = []
    for n in range(N_mom):
        m = 2 * n + 1
        c_pole = -2 * mp.power(4, n + 1)
        c_gam = mp.mpf("0.5") * mp.psi(m, mp.mpf("0.25")) / (mp.power(2, m) * mp.factorial(m))
        mu.append(((-1) ** n) * (c_pole + c_gam + ld[m]) / 2)
    return mu


def qd_sfraction(moments):
    M = len(moments)
    q = [[mp.mpf(0)] * M for _ in range(M)]
    e = [[mp.mpf(0)] * M for _ in range(M)]
    for k in range(M - 1):
        q[1][k] = moments[k + 1] / moments[k]
    max_m = M // 2
    for m in range(1, max_m):
        for k in range(M - 2 * m):
            e[m][k] = q[m][k + 1] - q[m][k] + e[m - 1][k + 1]
        for k in range(M - 2 * m - 1):
            q[m + 1][k] = (e[m][k + 1] / e[m][k]) * q[m][k + 1]
    qs = [q[m][0] for m in range(1, max_m + 1)]
    es = [e[m][0] for m in range(1, max_m)]
    a = [1 / moments[0]]
    for k in range(len(es)):
        a.append(1 / (a[-1] * qs[k]))
        a.append(1 / (a[-1] * es[k]))
    if len(qs) > len(es):
        a.append(1 / (a[-1] * qs[-1]))
    return qs, es, a


def krein_from_even_kernel(kern, N_p, umax):
    I_ev = [2 * mp.quad(lambda u: kern(u) * (u ** (2 * m)), [0, mp.mpf("1.0"), mp.mpf(umax)]) for m in range(N_p + 1)]
    c_ev = [I_ev[m] / mp.factorial(2 * m) for m in range(N_p + 1)]
    d_ev = [mp.mpf(0)] * N_p
    for m in range(N_p):
        s = (m + 1) * c_ev[m + 1]
        for j in range(m):
            s -= c_ev[m - j] * d_ev[j]
        d_ev[m] = s / c_ev[0]
    mu_k = [((-1) ** n) * d_ev[n] for n in range(N_p)]
    return qd_sfraction(mu_k)


def main():
    t0 = time.time()
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    # --- P1: 60-parameter zeta Krein/Cauer ladder at 360 digits ---
    mp.mp.dps = 360
    mu_z = compute_half_line_moments(60)
    _, _, a_z = qd_sfraction(mu_z)
    all_pos_60 = all(x > 0 for x in a_z)
    min_a = float(min(a_z))
    max_a = float(max(a_z))
    Z15 = float(2 * mp.sqrt(a_z[31] / a_z[30]))
    Z29 = float(2 * mp.sqrt(a_z[59] / a_z[58]))
    p1_ok = len(a_z) == 60 and all_pos_60 and min_a > 14.0 and max_a > 240.0 and Z15 > float(mp.pi) and Z29 > 3.65
    record(
        "P1 [C2] 60-parameter zeta Cauer LC positivity (360 digits) & Z > pi",
        p1_ok,
        f"all60_pos={all_pos_60}, a_j in [{min_a:.3f}, {max_a:.3f}], Z15={Z15:.4f} (>pi), Z29={Z29:.4f}",
    )

    # --- P2: KS bare n=1 reflected cusp kernel Phi_1(|u|) ---
    mp.mp.dps = 110

    def phi1_pos(u):
        e2u = mp.exp(2 * u)
        return 2 * mp.pi * (2 * mp.pi * e2u - 3) * mp.exp(mp.mpf("2.5") * u) * mp.exp(-mp.pi * e2u)

    _, _, a_n1 = krein_from_even_kernel(phi1_pos, N_p=10, umax="3.5")
    max_rel_04 = max(float(abs(a_n1[j] - a_z[j]) / a_z[j]) for j in range(5))
    a6_n1 = float(a_n1[6])
    p2_ok = max_rel_04 < 0.03 and a6_n1 < -2000.0
    record(
        "P2 [C3] KS bare n=1 cusp kernel matches a_0..a_4 then explodes at a_6",
        p2_ok,
        f"max_rel_err(a_0..a_4)={100*max_rel_04:.2f}%, a_6(n=1)={a6_n1:.2f} (vs zeta {float(a_z[6]):.2f})",
    )

    # --- P3: Polya smooth Liouville-Morse backbone vs full zeta ---
    def phi_polya(u):
        return (
            4
            * mp.pi
            * mp.pi
            * (mp.exp(mp.mpf("4.5") * u) + mp.exp(-mp.mpf("4.5") * u))
            * mp.exp(-2 * mp.pi * mp.cosh(2 * u))
        )

    _, _, a_pol = krein_from_even_kernel(phi_polya, N_p=24, umax="3.0")
    pol_all_pos = all(x > 0 for x in a_pol)
    ripples = [float(a_z[k] / a_pol[k] - 1) for k in range(2, 24)]
    max_abs_ripple = max(abs(r) for r in ripples)
    min_ripple = min(ripples)
    max_ripple = max(ripples)
    max_Z_rel = max(
        abs(float(2 * mp.sqrt(a_z[2 * j + 1] / a_z[2 * j])) / float(2 * mp.sqrt(a_pol[2 * j + 1] / a_pol[2 * j])) - 1.0)
        for j in range(1, 12)
    )
    p3_ok = pol_all_pos and max_abs_ripple < 0.13 and max_Z_rel < 0.06
    record(
        "P3 [C2] Polya Liouville-Morse smooth backbone tracks zeta Cauer ladder",
        p3_ok,
        f"all24_Polya_pos={pol_all_pos}, ripple delta_k (k=2..23) in [{100*min_ripple:+.2f}%, {100*max_ripple:+.2f}%], "
        f"max_Z_rel(j=1..11)={100*max_Z_rel:.2f}%",
    )

    elapsed = time.time() - t0
    if failures:
        print(f"\nFAILED ({elapsed:.1f}s): {len(failures)} check(s): {failures}")
        sys.exit(1)
    print(f"\nALL CHECKS PASSED (3/3) in {elapsed:.1f}s.")


if __name__ == "__main__":
    main()
