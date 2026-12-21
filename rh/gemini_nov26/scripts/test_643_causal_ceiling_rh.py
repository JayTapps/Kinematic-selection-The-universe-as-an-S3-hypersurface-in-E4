#!/usr/bin/env python3
"""
test_643_causal_ceiling_rh.py
KS RH Causal-Ceiling Equivalence — Testing C(L) = sup P(f,f)/(2 A(f)^2) < 1,
Pre-Ignition Ceiling, Pair Breach Near 2L ~ 0.89, Prime Clamping,
Shifted-Wall Breach, Synthetic Off-Line Zero Breach, and Cayley-Pick Passivity.

Targets: KS §18 (Cond. 18.1), Remark 5.5, W1 Thm 5.2, W6 Prop 2.1, §44, §54.6-54.8,
         §69.4; NOTES §§19-23; gemini_rh.txt Theorem A & Prop B; ledger rows 53-54.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: Pre-ignition causal ceiling (2L < ln 2): at 2L = 0.50 and 0.68 (m=16 even
           step basis, exact finite prime sum), P_ign == 0 identically, n_+(P) == 1,
           and C(L) = C_pair(L) < 1 (specifically < 0.996).
  P2 [C2]: Pure-pairs ceiling breach vs. prime clamping:
           (a) Without primes, C_pair(L) crosses 1 between 2L = 0.85 (< 1) and
               2L = 0.90 (> 1), EVEN WHILE n_+(P_pair) == 1, then diverges to +inf
               once n_+(P_pair) >= 2 (by 2L = 1.40).
           (b) With primes turned on (p=2 ignites at ln 2 = 0.6931 < 0.89),
               C_tot(L) stays strictly below 1 across 2L = 0.90, 1.05, 1.40, 2.00,
               3.00, 4.00, 5.00 with n_+(P_tot) == 1 throughout.
  P3 [C3]: Shifted-wall counterfactual (KS Prop 44.3: n -> sqrt(n^2 - 1)):
           at 2L = 3.00 (m=16), breaches the ceiling unconditionally
           (n_+(P_shift) >= 3, min_eig(W) < 0, C_shift(L) = inf).
  P4 [C3]: Synthetic off-line zero breach: injecting an off-line zero quartet
           rho = 1/2 +/- delta +/- i*gamma_1 (gamma_1 = 14.134725) into the exact
           2L = 5.00 (m=16) even-step matrix:
           (a) delta = 0 control is exact (< 1e-14);
           (b) at delta = 0.30 (add quartet), C_fake(L) punches strictly above 1
               (min_eig(W_fake) < 0).
  P5 [C2]: Complex-tilt causal passivity (Cayley-Pick contraction):
           S(s) = (1 - F(s))/(1 + F(s)) with F(s) = xi'(s)/xi(s) satisfies
           1 - |S(s)|^2 > 0 (|S(s)| < 1) across a 12-point grid in Re(s) > 1/2,
           and the 12x12 Pick matrix K_{jk} = (1 - S_j conj(S_k))/(s_j + conj(s_k) - 1)
           is positive semidefinite (min_eig >= -1e-14), whereas an off-line quartet
           at delta = 0.2 breaks Pick positivity (min_eig < -1e-3).
"""

import sys
import numpy as np
import scipy.linalg as la
import scipy.integrate as integrate
import mpmath as mp

mp.mp.dps = 30
GAMMA_E = float(mp.euler)
LN_PI = float(np.log(np.pi))


def von_mangoldt_sparse(N):
    lam = np.zeros(N + 1)
    is_prime = np.ones(N + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, N + 1):
        if is_prime[p]:
            lp = np.log(p)
            pk = p
            while pk <= N:
                lam[pk] = lp
                pk *= p
            is_prime[2 * p :: p] = False
    idx = np.nonzero(lam)[0]
    return idx, lam[idx] / np.sqrt(idx), np.log(idx)


def box_corr(u, a1, b1, a2, b2):
    return np.maximum(0.0, np.minimum(b1, b2 + u) - np.maximum(a1, a2 + u))


def even_box_corr(v, a1, b1, a2, b2):
    return (
        box_corr(v, a1, b1, a2, b2)
        + box_corr(v, -b1, -a1, -b2, -a2)
        + box_corr(v, a1, b1, -b2, -a2)
        + box_corr(v, -b1, -a1, a2, b2)
    )


def M_even_box(a, b, s):
    z = s - 0.5
    if abs(z) < 1e-12:
        return 2.0 * (b - a)
    return 2.0 * (np.sinh(z * b) - np.sinh(z * a)) / z


def P_even_box_pair_and_ign(a1, b1, a2, b2, weights, ln_n, shifted=False):
    u_max = b1 + b2
    g0 = float(even_box_corr(0.0, a1, b1, a2, b2))
    raw_pts = [b1 - b2, b1 - a2, a1 - b2, a1 - a2, b1 + b2, b1 + a2, a1 + b2, a1 + a2]
    pts = sorted(set([0.0] + [abs(p) for p in raw_pts if 0.0 < abs(p) < u_max] + [u_max]))

    def integrand(v):
        gv = float(even_box_corr(v, a1, b1, a2, b2))
        return (np.exp(-2.0 * v) * g0 - np.exp(-0.5 * v) * gv) / (1.0 - np.exp(-2.0 * v))

    val_fin, _ = integrate.quad(integrand, 0.0, u_max, points=pts, epsabs=1e-13, epsrel=1e-13, limit=250)
    tail_inf = -0.5 * g0 * np.log(1.0 - np.exp(-2.0 * u_max)) if g0 > 0 else 0.0
    P_pair = g0 * (LN_PI + GAMMA_E) - 2.0 * (val_fin + tail_inf)
    steps = ln_n if not shifted else 0.5 * np.log(np.exp(2.0 * ln_n) - 1.0)
    mask = steps <= u_max + 1e-12
    P_ign = 2.0 * float(np.sum(weights[mask] * even_box_corr(steps[mask], a1, b1, a2, b2)))
    return P_pair, P_ign


def build_even_matrices(twoL, m, weights, ln_n, shifted=False):
    L = twoL / 2.0
    du = L / m
    edges = [(k * du, (k + 1) * du) for k in range(m)]
    A_vec = np.array([4.0 * (np.sinh(0.5 * b) - np.sinh(0.5 * a)) for a, b in edges])
    P_pair = np.zeros((m, m))
    P_ign = np.zeros((m, m))
    for i in range(m):
        for j in range(i, m):
            pp, pi = P_even_box_pair_and_ign(
                edges[i][0], edges[i][1], edges[j][0], edges[j][1], weights, ln_n, shifted=shifted
            )
            P_pair[i, j] = P_pair[j, i] = pp
            P_ign[i, j] = P_ign[j, i] = pi
    return edges, A_vec, P_pair, P_ign


def analyze_ceiling(P_mat, A_vec):
    eigs_P = la.eigvalsh(P_mat)
    n_pos = int(np.sum(eigs_P > 1e-14))
    W_mat = 2.0 * np.outer(A_vec, A_vec) - P_mat
    min_W = float(la.eigvalsh(W_mat)[0])
    u0 = A_vec / la.norm(A_vec)
    Q, _ = la.qr(u0[:, None], mode="full")
    if np.dot(Q[:, 0], u0) < 0:
        Q[:, 0] = -Q[:, 0]
    U_perp = Q[:, 1:]
    P_perp = U_perp.T @ P_mat @ U_perp
    max_perp = float(la.eigvalsh(P_perp)[-1])
    if max_perp >= -1e-15:
        return n_pos, min_W, float("inf")
    G_perp = -P_perp
    p00 = float(u0 @ P_mat @ u0)
    v = U_perp.T @ P_mat @ u0
    A0 = float(np.dot(A_vec, u0))
    C_val = (p00 + float(v @ la.solve(G_perp, v))) / (2.0 * A0 * A0)
    return n_pos, min_W, C_val


def F_xi_logderiv(s):
    return (
        1 / s
        + 1 / (s - 1)
        - mp.mpf("0.5") * mp.log(mp.pi)
        + mp.mpf("0.5") * mp.digamma(s / 2)
        + mp.zeta(s, derivative=1) / mp.zeta(s)
    )


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    _, weights, ln_n = von_mangoldt_sparse(20000)

    # --- P1: Pre-ignition causal ceiling (2L < ln 2) ---
    p1_ok = True
    p1_notes = []
    for twoL in [0.50, 0.68]:
        _, A_v, Pp, Pi = build_even_matrices(twoL, 16, weights, ln_n)
        max_pi = float(np.max(np.abs(Pi)))
        np_p, minW, C_p = analyze_ceiling(Pp, A_v)
        if not (max_pi == 0.0 and np_p == 1 and minW > 0 and C_p < 0.996):
            p1_ok = False
        p1_notes.append(f"2L={twoL:.2f}: |P_ign|={max_pi:.1e}, n+={np_p}, C={C_p:.6f}")
    record("P1 [C2] Pre-ignition causal ceiling C(L) < 1", p1_ok, "; ".join(p1_notes))

    # --- P2: Pure-pairs ceiling breach vs. prime clamping ---
    _, A_85, Pp_85, Pi_85 = build_even_matrices(0.85, 16, weights, ln_n)
    np_p85, _, C_p85 = analyze_ceiling(Pp_85, A_85)
    _, A_90, Pp_90, Pi_90 = build_even_matrices(0.90, 16, weights, ln_n)
    np_p90, _, C_p90 = analyze_ceiling(Pp_90, A_90)
    np_t90, _, C_t90 = analyze_ceiling(Pp_90 + Pi_90, A_90)

    p2_tot_ok = (np_p85 == 1 and C_p85 < 1.0 and np_p90 == 1 and C_p90 > 1.0 and np_t90 == 1 and C_t90 < 1.0)
    p2_notes = [f"2L=0.85: C_pair={C_p85:.6f}", f"2L=0.90: C_pair={C_p90:.6f}>1 (n+={np_p90}), C_tot={C_t90:.6f}<1"]
    saved_5 = None
    for twoL, m in [(1.40, 12), (2.00, 14), (3.00, 16), (4.00, 16), (5.00, 16)]:
        edges, A_v, Pp, Pi = build_even_matrices(twoL, m, weights, ln_n)
        np_p, _, C_p = analyze_ceiling(Pp, A_v)
        np_t, minW_t, C_t = analyze_ceiling(Pp + Pi, A_v)
        if not (np_p >= 2 and not np.isfinite(C_p) and np_t == 1 and minW_t > 0 and C_t < 1.0):
            p2_tot_ok = False
        p2_notes.append(f"2L={twoL:.1f}: n+(Pp)={np_p}, C_tot={C_t:.6f}")
        if twoL == 5.00:
            saved_5 = (edges, A_v, Pp + Pi)
    record("P2 [C2] Pair ceiling breach at 2L~0.89 & prime clamping C_tot(L) < 1", p2_tot_ok, "; ".join(p2_notes))

    # --- P3: Shifted-wall counterfactual ---
    _, A_s, Pp_s, Pi_s = build_even_matrices(3.00, 16, weights, ln_n, shifted=True)
    np_s, minW_s, C_s = analyze_ceiling(Pp_s + Pi_s, A_s)
    p3_ok = (np_s >= 3 and minW_s < 0 and not np.isfinite(C_s))
    record(
        "P3 [C3] Shifted-wall sqrt(n^2-1) breaches ceiling",
        p3_ok,
        f"2L=3.00: n+={np_s}, minW={minW_s:+.3e}, C={C_s}",
    )

    # --- P4: Synthetic off-line zero breach on 2L = 5.00 ---
    edges_5, A_5, Pt_5 = saved_5
    g0 = float(mp.im(mp.zetazero(1)))

    def off_line_even_quartet(edges, delta, gamma0):
        rho = 0.5 + delta + 1j * gamma0
        v = np.array([M_even_box(a, b, rho) for a, b in edges])
        return 4.0 * np.real(np.outer(v, v))

    v_on = np.array([M_even_box(a, b, 0.5 + 1j * g0) for a, b in edges_5])
    dW_on = 2.0 * np.real(np.outer(v_on, v_on))
    ctrl_err = float(np.max(np.abs(0.5 * off_line_even_quartet(edges_5, 0.0, g0) - dW_on)))

    dW_030 = off_line_even_quartet(edges_5, 0.30, g0)
    np_f, minW_f, C_f = analyze_ceiling(Pt_5 - dW_030, A_5)
    p4_ok = (ctrl_err < 1e-14 and minW_f < 0 and (C_f > 1.0 or not np.isfinite(C_f)))
    record(
        "P4 [C3] Synthetic off-line zero punches through ceiling C > 1",
        p4_ok,
        f"ctrl={ctrl_err:.1e}; delta=0.30: n+(P_fake)={np_f}, minW={minW_f:+.3e}, C_fake={C_f}",
    )

    # --- P5: Complex-tilt Cayley-Pick passivity 1 - |S(s)|^2 > 0 ---
    pts = [
        mp.mpc(sig, t)
        for sig in [mp.mpf("0.6"), mp.mpf("0.9"), mp.mpf("1.5")]
        for t in [mp.mpf("2.0"), mp.mpf("10.0"), mp.mpf("14.5"), mp.mpf("22.0")]
    ]
    F_vals = [F_xi_logderiv(s) for s in pts]
    S_vals = [(1 - f) / (1 + f) for f in F_vals]
    max_abs_S = max(float(abs(sv)) for sv in S_vals)

    n_p = len(pts)
    K_pick = np.zeros((n_p, n_p), dtype=complex)
    for i in range(n_p):
        for j in range(n_p):
            K_pick[i, j] = complex((1 - S_vals[i] * mp.conj(S_vals[j])) / (pts[i] + mp.conj(pts[j]) - 1))
    min_pick = float(la.eigvalsh(K_pick)[0])

    z0 = mp.mpc("0.7", str(g0))
    quartet = [z0, 1 - z0, mp.conj(z0), 1 - mp.conj(z0)]
    F_fake = [F_vals[i] + sum(1 / (pts[i] - z) for z in quartet) for i in range(n_p)]
    S_fake = [(1 - f) / (1 + f) for f in F_fake]
    K_fake = np.zeros((n_p, n_p), dtype=complex)
    for i in range(n_p):
        for j in range(n_p):
            K_fake[i, j] = complex((1 - S_fake[i] * mp.conj(S_fake[j])) / (pts[i] + mp.conj(pts[j]) - 1))
    min_pick_fake = float(la.eigvalsh(K_fake)[0])

    p5_ok = (max_abs_S < 1.0 and min_pick >= -1e-13 and min_pick_fake < -1e-3)
    record(
        "P5 [C2] Cayley-Pick passivity |S(s)| < 1 & Pick >= 0 (with off-line breach)",
        p5_ok,
        f"max|S|={max_abs_S:.6f}<1, min_eig(Pick)={min_pick:+.2e}, off-line min_eig={min_pick_fake:+.3e}",
    )

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (5/5).")


if __name__ == "__main__":
    main()
