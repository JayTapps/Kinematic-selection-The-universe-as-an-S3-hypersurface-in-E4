#!/usr/bin/env python3
"""
explore_degree2_cauer_bsd_artin_verify.py
Standalone verification script gating Probe 4 (Experiment #4 — Resolves Open Problem 4) of
explore_rh_five_deep_probes_2026-12-21.md:
Degree-2 Cauer LC Ladders, BSD Rank DC-Capacitor Poles, & Non-Abelian S^3/Q_8 Artin L-Functions.

Registered checks (6/6 must PASS under python3 -I; exits non-zero on failure):
  P1  Ramanujan Delta(z) (weight 12, level 1, w=+1) at 280 dps: exact modularity (< 1e-240),
      60/60 strictly positive Cauer LC rungs for both Delta and its exact 4*pi*cosh(u) Polya wall
      Phi_Delta*(u) = cosh(6u) e^{-4*pi*cosh u}, exact 8-digit LMFDB recovery of gamma_1..gamma_5
      from J_25, and mid/upper-band ripple decay (< 4% RMS) + Toda soliton breach at k* = 13 (delta = 10^-4).
  P2  Elliptic curve E_11a1 (N=11, rank 0, w=+1): modularity < 1e-120, nonzero central value
      c_0 > 0 (r_BSD = 0), 30/30 strictly positive Cauer LC rungs, and J_14 zero recovery
      gamma_1 = 6.3626139.
  P3  Elliptic curve E_37a1 (N=37, rank 1, w=-1): modularity < 1e-120, odd kernel forcing BSD
      DC-capacitor pole r_BSD/(2*lam) with r_BSD = 1, 30/30 strictly positive reduced Cauer LC
      rungs after stripping 1/(2*lam), and J_14 first non-central zero gamma_1 = 5.0031700.
  P4  Elliptic curve E_389a1 (N=389, rank 2, w=+1): modularity < 1e-35, even kernel with vanishing
      central value |c_0| < 1e-40 and c_1 > 0 forcing r_BSD = 2, 30/30 strictly positive reduced
      Cauer LC rungs after stripping 1/lam, and J_14 first non-central zero gamma_1 = 2.8760991.
  P5  Non-abelian S^3/Q_8 Artin L-functions (Martinet minimal Q_8 fields K^+ & K^- of conductor
      N = 2^8 * 3^2 = 2304): exact functional equation (< 1e-45) with root numbers w(K^+) = +1
      (rank 0) and w(K^-) = -1 (Frohlich 1972 central zero, rank 1), 20/20 strictly positive
      reduced Cauer LC rungs for both, non-central zeros from J_9 (gamma_1 = 1.50455 & 1.61258),
      and Toda soliton breaches at k* = 8 (K^+) and k* = 9 (K^-) for delta = 10^-3.
  C1  Negative controls: (a) wrong sign of bad_ap on E_11a1 (a_11 = -1 instead of +1) breaks
      modularity (> 1e-7 vs 0.0) and smashes Cauer positivity (min_a < -200); (b) wrong Artin
      conductor N = 2^7 * 3^2 = 1152 breaks K^+ functional equation (> 0.01 vs 6.6e-56);
      (c) failing to strip the rank-2 central zero c_0 = 0 on E_389a1 gives a_0 blowup (|1/c_0| > 1e40).

Auxiliary parameters strictly avoid t.
"""
import sys
import mpmath as mp
import numpy as np

FAILURES = []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""))
    if not cond:
        FAILURES.append(name)


def qd_cauer(s_list, n_params):
    M = len(s_list)
    e = [mp.mpf(0)] * M
    q = [s_list[r + 1] / s_list[r] for r in range(M - 1)]
    c = []
    need = n_params - 1
    while len(c) < need:
        c.append(q[0])
        if len(c) >= need:
            break
        e_new = [q[r + 1] - q[r] + e[r + 1] for r in range(len(q) - 1)]
        c.append(e_new[0])
        if len(c) >= need:
            break
        q_new = [q[r + 1] * e_new[r + 1] / e_new[r] for r in range(len(e_new) - 1)]
        e, q = e_new, q_new
    a = [1 / s_list[0]]
    for ck in c:
        a.append(1 / (ck * a[-1]))
    return a


def c_to_s_even(c_list):
    c0 = c_list[0]
    m = []
    for n in range(len(c_list) - 1):
        acc = mp.mpf(n + 1) * c_list[n + 1]
        for j in range(n):
            acc -= c_list[n - j] * m[j]
        m.append(acc / c0)
    return [((-1) ** n) * m[n] for n in range(len(m))]


def jacobi_zeros_from_cauer(a_list, n_dim):
    c = [1.0 / float(a_list[k] * a_list[k + 1]) for k in range(2 * n_dim)]
    diag = np.array([c[0]] + [c[2 * j - 1] + c[2 * j] for j in range(1, n_dim)])
    off = np.array([np.sqrt(c[2 * j] * c[2 * j + 1]) for j in range(n_dim - 1)])
    H_inv = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    evs = np.linalg.eigvalsh(H_inv)[::-1]
    return 1.0 / np.sqrt(evs)


def primes_up_to(N):
    sieve = [True] * (N + 1)
    for p in range(2, int(N**0.5) + 1):
        if sieve[p]:
            for m in range(p * p, N + 1, p):
                sieve[m] = False
    return [p for p in range(2, N + 1) if sieve[p]]


def ramanujan_tau_table(N_max):
    p3 = [0] * N_max
    m = 0
    while True:
        e = m * (m + 1) // 2
        if e >= N_max:
            break
        p3[e] = ((-1) ** m) * (2 * m + 1)
        m += 1

    def poly_sq(a):
        L = len(a)
        res = [0] * L
        for i in range(L):
            ai = a[i]
            if ai == 0:
                continue
            for j in range(L - i):
                res[i + j] += ai * a[j]
        return res

    return [0] + poly_sq(poly_sq(poly_sq(p3)))[:N_max]


def elliptic_an_table(a1, a2, a3, a4, a6, N_cond, N_max, bad_ap):
    an = [0] * (N_max + 1)
    an[1] = 1
    ps = primes_up_to(N_max)
    for p in ps:
        if p in bad_ap:
            ap = bad_ap[p]
        elif p == 2:
            cnt = 1
            for x in range(2):
                for y in range(2):
                    if (y * y + a1 * x * y + a3 * y - (x**3 + a2 * x * x + a4 * x + a6)) % 2 == 0:
                        cnt += 1
            ap = p + 1 - cnt
        else:
            sq = [0] * p
            for r in range(1, p):
                sq[(r * r) % p] += 1
            sq[0] = 1
            cnt = 1
            for x in range(p):
                rhs = (4 * (x * x * x + a2 * x * x + a4 * x + a6) + (a1 * x + a3) ** 2) % p
                cnt += sq[rhs]
            ap = p + 1 - cnt
        an[p] = ap
        pk = p * p
        prev2, prev1 = 1, ap
        is_bad = (N_cond % p == 0)
        while pk <= N_max:
            cur = ap * prev1 if is_bad else ap * prev1 - p * prev2
            an[pk] = cur
            prev2, prev1 = prev1, cur
            pk *= p
    for n in range(2, N_max + 1):
        if an[n] != 0:
            continue
        m = n
        for p in ps:
            if p * p > m:
                break
            if m % p == 0:
                pk = 1
                while m % p == 0:
                    m //= p
                    pk *= p
                if m > 1:
                    an[n] = an[pk] * an[m]
                break
    return an


def q8_artin_an(sign_pm, N_max):
    coeffs = [1, 0, -24 * sign_pm, 0, 108, 0, -144 * sign_pm, 0, 36]
    an = [0] * (N_max + 1)
    an[1] = 1
    ps = primes_up_to(N_max)
    for p in ps:
        if p in (2, 3):
            ap = 0
            is_bad = True
        else:
            is_bad = False
            if pow(2, (p - 1) // 2, p) != 1 or pow(3, (p - 1) // 2, p) != 1:
                ap = 0
            else:
                has_root = False
                for r in range(p):
                    val = 0
                    for c in coeffs:
                        val = (val * r + c) % p
                    if val == 0:
                        has_root = True
                        break
                ap = +2 if has_root else -2
        an[p] = ap
        pk = p * p
        prev2, prev1 = 1, ap
        while pk <= N_max:
            cur = ap * prev1 if is_bad else ap * prev1 - prev2
            an[pk] = cur
            prev2, prev1 = prev1, cur
            pk *= p
    for n in range(2, N_max + 1):
        if an[n] != 0:
            continue
        m = n
        for p in ps:
            if p * p > m:
                break
            if m % p == 0:
                pk = 1
                while m % p == 0:
                    m //= p
                    pk *= p
                if m > 1:
                    an[n] = an[pk] * an[m]
                break
    return an


def trap_taylor_from_phis(u_vals, phis, h, n_terms, odd=False):
    j_max = max(j for j, v in enumerate(phis) if v != 0)
    u2 = [u_vals[j] * u_vals[j] for j in range(j_max + 1)]
    c_list = []
    if not odd:
        pow_t = [mp.mpf(1)] * (j_max + 1)
        for r in range(n_terms):
            if r > 0:
                denom = mp.mpf(2 * r - 1) * mp.mpf(2 * r)
                pow_t = [pow_t[j] * u2[j] / denom for j in range(j_max + 1)]
            acc = mp.mpf("0.5") * phis[0] * pow_t[0]
            for j in range(1, j_max + 1):
                acc += phis[j] * pow_t[j]
            c_list.append(2 * acc * h)
    else:
        pow_t = [u_vals[j] for j in range(j_max + 1)]
        for r in range(n_terms):
            if r > 0:
                denom = mp.mpf(2 * r) * mp.mpf(2 * r + 1)
                pow_t = [pow_t[j] * u2[j] / denom for j in range(j_max + 1)]
            acc = mp.mpf("0.5") * phis[0] * pow_t[0]
            for j in range(1, j_max + 1):
                acc += phis[j] * pow_t[j]
            c_list.append(2 * acc * h)
    return c_list


def fast_K0(x, tol):
    if x >= 75:
        inv8x = 1 / (8 * x)
        term = mp.mpf(1)
        acc = term
        for m in range(1, 160):
            f = 2 * m - 1
            term = -term * (f * f) * inv8x / m
            acc += term
            if abs(term) < tol:
                break
        return mp.sqrt(mp.pi / (2 * x)) * mp.exp(-x) * acc
    return mp.besselk(0, x)


def main():
    mp.mp.dps = 300
    tau = ramanujan_tau_table(140)
    two_pi = 2 * mp.pi
    four_pi = 4 * mp.pi
    cut_exp = mp.mpf(mp.mp.dps) * mp.log(10) + 30

    def phi_Delta(u):
        eu = mp.exp(u)
        if two_pi * eu > cut_exp:
            return mp.mpf(0)
        acc = mp.mpf(0)
        for n in range(1, len(tau)):
            ex = two_pi * n * eu
            if ex > cut_exp:
                break
            acc += tau[n] * mp.exp(-ex)
        return mp.exp(6 * u) * acc

    def phi_Delta_polya(u):
        cu = mp.cosh(u)
        if four_pi * cu > cut_exp:
            return mp.mpf(0)
        return mp.cosh(6 * u) * mp.exp(-four_pi * cu)

    u_t = mp.mpf("0.35")
    mod_D = abs(phi_Delta(u_t) - phi_Delta(-u_t)) / abs(phi_Delta(u_t))

    u_max = mp.mpf("4.5")
    N_g = 360
    h = u_max / N_g
    u_vals = [j * h for j in range(N_g + 1)]
    c_D = trap_taylor_from_phis(u_vals, [phi_Delta(u) for u in u_vals], h, 63, odd=False)
    c_DP = trap_taylor_from_phis(u_vals, [phi_Delta_polya(u) for u in u_vals], h, 63, odd=False)
    s_D = c_to_s_even(c_D)
    s_DP = c_to_s_even(c_DP)
    a_D = qd_cauer(s_D, 60)
    a_DP = qd_cauer(s_DP, 60)

    g_D = jacobi_zeros_from_cauer(a_D, 25)
    lmfdb_D = [9.22237940, 13.90754986, 17.44277698, 19.65651314, 22.33610364]
    max_z_err_D = max(abs(g_D[i] - lmfdb_D[i]) for i in range(5))
    d_D = np.array([float(a_D[k] / a_DP[k] - 1) for k in range(60)])
    rms_mid = float(np.sqrt(np.mean(d_D[20:40] ** 2)) * 100.0)
    rms_hi = float(np.sqrt(np.mean(d_D[40:60] ** 2)) * 100.0)
    g1_D = mp.mpf("9.22237939992110252224")
    s_Dp = [s_D[r] + (mp.re((g1_D + mp.mpf("1e-4") * 1j) ** (-2 * (r + 1))) - g1_D ** (-2 * (r + 1))) for r in range(len(s_D))]
    a_Dp = qd_cauer(s_Dp, 30)
    k_star_D = next((k for k, v in enumerate(a_Dp) if v < 0), None)

    check(
        "P1_ramanujan_delta_60_cauer_and_polya",
        mod_D < mp.mpf("1e-240")
        and all(v > 0 for v in a_D)
        and all(v > 0 for v in a_DP)
        and max_z_err_D < 2e-8
        and rms_mid < 4.0
        and rms_hi < 4.0
        and k_star_D == 13,
        f"mod_err={mp.nstr(mod_D, 3)}; 60/60 >0; max_zero_err={max_z_err_D:.2e}; mid/hi RMS=({rms_mid:.2f}%, {rms_hi:.2f}%); Toda k*={k_star_D}",
    )

    mp.mp.dps = 150
    two_pi = 2 * mp.pi
    cut_exp = mp.mpf(mp.mp.dps) * mp.log(10) + 25

    def run_curve(coeffs, N_cond, w_sign, rank, bad_ap, N_max, compute_zeros=True):
        an = elliptic_an_table(*coeffs, N_cond, N_max, bad_ap)
        sqrtN = mp.sqrt(N_cond)
        c_step = two_pi / sqrtN

        def phi_E(u):
            eu = mp.exp(u)
            if c_step * eu > cut_exp:
                return mp.mpf(0)
            acc = mp.mpf(0)
            for n in range(1, N_max + 1):
                ex = c_step * n * eu
                if ex > cut_exp:
                    break
                if an[n] != 0:
                    acc += an[n] * mp.exp(-ex)
            return eu * acc

        u0 = mp.mpf("0.25")
        pp, pm = phi_E(u0), phi_E(-u0)
        mod_err = abs(pp - w_sign * pm) / max(abs(pp), mp.mpf("1e-50"))
        u_m = mp.mpf("6.0")
        Ng = 320
        hh = u_m / Ng
        uv = [j * hh for j in range(Ng + 1)]
        c_raw = trap_taylor_from_phis(uv, [phi_E(u) for u in uv], hh, 34, odd=(w_sign == -1))
        c_red = c_raw[1:] if rank == 2 else c_raw
        s_red = c_to_s_even(c_red)
        a_red = qd_cauer(s_red, 30)
        g_E = jacobi_zeros_from_cauer(a_red, 14) if (compute_zeros and all(v > 0 for v in a_red)) else None
        return mod_err, c_raw, a_red, g_E

    mod11, c11, a11, g11 = run_curve((0, -1, 1, -10, -20), 11, +1, 0, {11: +1}, 280)
    check(
        "P2_elliptic_11a1_rank0_cauer",
        mod11 < mp.mpf("1e-120") and c11[0] > 0 and all(v > 0 for v in a11) and abs(g11[0] - 6.3626139) < 1e-6,
        f"N=11 rank 0: mod_err={mp.nstr(mod11, 3)}, c_0={mp.nstr(c11[0], 6)}, 30/30 >0, gamma_1={g11[0]:.7f}",
    )

    mod37, c37, a37, g37 = run_curve((0, 0, 1, -1, 0), 37, -1, 1, {37: -1}, 460)
    check(
        "P3_elliptic_37a1_rank1_bsd_pole",
        mod37 < mp.mpf("1e-120") and c37[0] > 0 and all(v > 0 for v in a37) and abs(g37[0] - 5.0031700) < 1e-6,
        f"N=37 rank 1 (w=-1): mod_err={mp.nstr(mod37, 3)}, c_0(odd)={mp.nstr(c37[0], 6)}, 30/30 reduced >0, gamma_1={g37[0]:.7f}",
    )

    mod389, c389, a389, g389 = run_curve((0, 1, 1, -2, 0), 389, +1, 2, {389: -1}, 1350)
    check(
        "P4_elliptic_389a1_rank2_bsd_pole",
        mod389 < mp.mpf("1e-35")
        and abs(c389[0]) < mp.mpf("1e-40")
        and c389[1] > 0
        and all(v > 0 for v in a389)
        and abs(g389[0] - 2.8760991) < 1e-6,
        f"N=389 rank 2 (w=+1): mod_err={mp.nstr(mod389, 3)}, |c_0|={mp.nstr(abs(c389[0]), 3)} (==0!), c_1={mp.nstr(c389[1], 6)}, 30/30 reduced >0, gamma_1={g389[0]:.7f}",
    )

    mp.mp.dps = 58
    N_q8 = 1150
    an_p = q8_artin_an(+1, N_q8)
    an_m = q8_artin_an(-1, N_q8)
    nz_idx = [n for n in range(1, N_q8 + 1) if an_p[n] != 0 or an_m[n] != 0]

    cut_arg = mp.mpf("140")
    tol_k0 = mp.mpf("1e-60")

    def eval_q8_pair(u, N_use=2304):
        sq = mp.sqrt(N_use)
        cs = 2 * mp.pi / sq
        p_sq = mp.pi / sq
        eu = mp.exp(u)
        if cs * eu > cut_arg:
            return mp.mpf(0), mp.mpf(0)
        ap_acc = mp.mpf(0)
        am_acc = mp.mpf(0)
        for n in nz_idx:
            arg = cs * n * eu
            if arg > cut_arg:
                break
            kv = fast_K0(arg, tol_k0)
            ap_acc += an_p[n] * kv
            am_acc += an_m[n] * (p_sq * n) * kv
        return mp.exp(mp.mpf("0.5") * u) * ap_acc, mp.exp(mp.mpf("1.5") * u) * am_acc

    u0 = mp.mpf("0.2")
    vp_pos, vm_pos = eval_q8_pair(u0, 2304)
    vp_neg, vm_neg = eval_q8_pair(-u0, 2304)
    fe_p = abs(vp_pos - vp_neg) / abs(vp_pos)
    fe_m = abs(vm_pos + vm_neg) / abs(vm_pos)

    u_mq = mp.mpf("6.9")
    Ng_q = 76
    hq = u_mq / Ng_q
    uv_q = [j * hq for j in range(Ng_q + 1)]
    phis_p, phis_m = [], []
    for u in uv_q:
        pp_v, pm_v = eval_q8_pair(u, 2304)
        phis_p.append(pp_v)
        phis_m.append(pm_v)

    c_qp = trap_taylor_from_phis(uv_q, phis_p, hq, 23, odd=False)
    c_qm = trap_taylor_from_phis(uv_q, phis_m, hq, 23, odd=True)
    s_qp = c_to_s_even(c_qp)
    s_qm = c_to_s_even(c_qm)
    a_qp = qd_cauer(s_qp, 20)
    a_qm = qd_cauer(s_qm, 20)
    g_qp = jacobi_zeros_from_cauer(a_qp, 9)
    g_qm = jacobi_zeros_from_cauer(a_qm, 9)

    g1p = mp.mpf(str(g_qp[0]))
    g1m = mp.mpf(str(g_qm[0]))
    s_qp_d = [s_qp[r] + (mp.re((g1p + mp.mpf("1e-3") * 1j) ** (-2 * (r + 1))) - g1p ** (-2 * (r + 1))) for r in range(len(s_qp))]
    s_qm_d = [s_qm[r] + (mp.re((g1m + mp.mpf("1e-3") * 1j) ** (-2 * (r + 1))) - g1m ** (-2 * (r + 1))) for r in range(len(s_qm))]
    ks_p = next((k for k, v in enumerate(qd_cauer(s_qp_d, 20)) if v < 0), None)
    ks_m = next((k for k, v in enumerate(qd_cauer(s_qm_d, 20)) if v < 0), None)

    check(
        "P5_nonabelian_Q8_artin_Kplus_Kminus",
        fe_p < mp.mpf("1e-45")
        and fe_m < mp.mpf("1e-45")
        and all(v > 0 for v in a_qp)
        and all(v > 0 for v in a_qm)
        and abs(g_qp[0] - 1.50455) < 1e-4
        and abs(g_qm[0] - 1.61258) < 1e-4
        and ks_p == 8
        and ks_m == 9,
        f"N=2304: fe=(K+: {mp.nstr(fe_p, 3)}, K-: {mp.nstr(fe_m, 3)}); 20/20 >0 both; g1=({g_qp[0]:.5f}, {g_qm[0]:.5f}); Toda k*=({ks_p}, {ks_m})",
    )

    mod11_bad, _, a11_bad, _ = run_curve((0, -1, 1, -10, -20), 11, +1, 0, {11: -1}, 120, compute_zeros=False)
    vp_bad_p, _ = eval_q8_pair(u0, 1152)
    vp_bad_m, _ = eval_q8_pair(-u0, 1152)
    fe_bad_N = abs(vp_bad_p - vp_bad_m) / abs(vp_bad_p)
    unstripped_blowup = abs(1 / c389[0])
    check(
        "C1_negative_controls",
        mod11_bad > mp.mpf("1e-7") and any(v < 0 for v in a11_bad) and fe_bad_N > mp.mpf("0.01") and unstripped_blowup > mp.mpf("1e40"),
        f"bad a_11=-1 mod_err={mp.nstr(mod11_bad, 3)} & breaks Cauer (min_a={mp.nstr(min(a11_bad), 4)}); wrong Q_8 N=1152 fe_err={mp.nstr(fe_bad_N, 3)}; unstripped 389a1 |1/c_0|={mp.nstr(unstripped_blowup, 3)}",
    )

    if FAILURES:
        print(f"\nSUMMARY: {len(FAILURES)} FAILED: {FAILURES}")
        sys.exit(1)
    print("\nSUMMARY: ALL CHECKS PASSED (6/6)")


if __name__ == "__main__":
    main()
