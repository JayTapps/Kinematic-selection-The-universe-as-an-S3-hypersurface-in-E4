#!/usr/bin/env python3
"""
test_645_semilocal_baton_handoff.py
KS RH Extension 4 / Method 1 — Finite-Prime Semilocal Baton Hand-Off,
Shrinking Overshoot Law, Negative-Autocorrelation Rescue Mechanism,
and Single-Prime Irreplaceability.

Targets: KS §44 (Prop 44.3), §54.8, §69.4; KS_RH_Unified_Monograph_nov26 §5, §7;
         ledger row 53.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: Ordered baton hand-off for S_0=[], S_1=[2], S_2=[2,3]:
           ln(p_{k+1}) < 2L_odd(S_k) < 2L_even(S_k), with shrinking positive
           overshoot dL_odd = 2L_odd(S_k) - ln(p_{k+1}):
             S_0 -> p=2: dL_odd in (0.04, 0.07), dL_even in (0.11, 0.14);
             S_1 -> p=3: dL_odd in (0.015, 0.035), dL_even in (0.035, 0.060);
             S_2 -> p=5 (M=8, above float64 floor): dL_odd in (0.005, 0.020),
                                                    dL_even in (0.015, 0.035),
           strictly decreasing: dL_odd(S_0) > dL_odd(S_1) > dL_odd(S_2) > 0.
  P2 [C2]: Negative-autocorrelation rescue mechanism for k = 0, 1, 2, 3:
           just past the breach of S_k (at 2L = 0.85, 1.22, 1.72, 2.05 for
           missing p = 2, 3, 5, 7), both the even breach eigenvector f of W_{S_k}
           and the odd breach eigenvector f' of K_{S_k} have strictly negative
           autocorrelation at v = ln(p_{k+1}), so adding the single missing prime
           p_{k+1} injects a strictly positive rescue -2*(ln p / sqrt(p))*auto > 0
           that lifts the breached mode strictly above zero (W_after > 0, K_after > 0).
  P3 [C3]: Single-prime irreplaceability at 2L = 3.00 (X = 20.09, primes <= 19):
           omitting ANY single prime p_miss in {2, 3, 5, 7, 11, 13, 17, 19} while
           keeping all other primes <= 19 breaks positivity of both W_full and K_psi
           (min_eig(W) < -5e-4, min_eig(K) < -20.0; even for p_miss = 19 sitting
           just 0.056 inside 2L = 3.00!).
"""

import sys
import numpy as np
import scipy.linalg as la
import scipy.integrate as integrate
from scipy.optimize import brentq
import mpmath as mp

mp.mp.dps = 30
GAMMA_E = float(mp.euler)
LN_PI = float(np.log(np.pi))


def g_cos(v, j, k, L):
    v = np.asarray(v, dtype=float)
    mask = np.abs(v) < 2.0 * L
    out = np.zeros_like(v)
    va = np.abs(v[mask])
    a = j * np.pi / L
    b = k * np.pi / L
    if j == k:
        if j == 0:
            out[mask] = 2.0 * L - va
        else:
            out[mask] = 0.5 * (2.0 * L - va) * np.cos(a * va) - 0.5 * np.sin(a * va) / a
    else:
        sgn = 1.0 if ((j + k) % 2 == 0) else -1.0
        out[mask] = sgn * (b * np.sin(b * va) - a * np.sin(a * va)) / (a * a - b * b)
    return out


def A_cos(k, L):
    a = k * np.pi / L
    sgn = 1.0 if (k % 2 == 0) else -1.0
    return sgn * np.sinh(0.5 * L) / (0.25 + a * a)


def semilocal_prime_powers(primes, u_max):
    steps, weights = [], []
    for p in primes:
        lp = np.log(p)
        m = 1
        while m * lp <= u_max + 1e-12:
            steps.append(m * lp)
            weights.append(lp / (p ** (0.5 * m)))
            m += 1
    return np.array(steps, dtype=float), np.array(weights, dtype=float)


def eval_semilocal_W(twoL, M, primes):
    L = twoL / 2.0
    u_max = 2.0 * L
    A_vec = np.array([A_cos(k, L) for k in range(M + 1)])
    P_pair = np.zeros((M + 1, M + 1))
    P_S = np.zeros((M + 1, M + 1))
    steps, wts = semilocal_prime_powers(primes, u_max)
    for i in range(M + 1):
        for j in range(i, M + 1):
            g0 = float(g_cos(0.0, i, j, L))

            def integ(v):
                gv = float(g_cos(v, i, j, L))
                return (np.exp(-2.0 * v) * g0 - np.exp(-0.5 * v) * gv) / (1.0 - np.exp(-2.0 * v))

            val_fin, _ = integrate.quad(integ, 0.0, u_max, epsabs=1e-13, epsrel=1e-13, limit=250)
            tail = -0.5 * g0 * np.log(1.0 - np.exp(-2.0 * u_max)) if abs(g0) > 0 else 0.0
            P_pair[i, j] = P_pair[j, i] = g0 * (LN_PI + GAMMA_E) - 2.0 * (val_fin + tail)
            if len(steps) > 0:
                P_S[i, j] = P_S[j, i] = 2.0 * float(np.sum(wts * g_cos(steps, i, j, L)))
    W_full = 2.0 * np.outer(A_vec, A_vec) - (P_pair + P_S)
    W_full = 0.5 * (W_full + W_full.T)
    C = np.zeros((M + 1, M))
    D = np.zeros((M + 1, M))
    for k in range(1, M + 1):
        C[k, k - 1] = 1.0
        C[0, k - 1] = -1.0 if (k % 2 == 0) else 1.0
        D[k, k - 1] = (k * np.pi / L) ** 2
    W_psi = 0.5 * (C.T @ W_full @ C + (C.T @ W_full @ C).T)
    K_psi = 0.5 * (D.T @ W_full @ C + C.T @ W_full @ D)
    return W_full, W_psi, K_psi, C, D


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    # --- P1: Ordered baton hand-off & shrinking overshoot ---
    configs = [
        ([], 2, 16, (0.04, 0.07), (0.11, 0.14)),
        ([2], 3, 16, (0.015, 0.035), (0.035, 0.060)),
        ([2, 3], 5, 8, (0.005, 0.020), (0.015, 0.035)),
    ]
    dL_odds = []
    p1_ok = True
    p1_notes = []
    for S, p_next, M, b_odd, b_even in configs:
        ln_p = np.log(p_next)
        r_odd = brentq(lambda x: float(la.eigvalsh(eval_semilocal_W(x, M, S)[2])[0]), ln_p, ln_p + 0.10, xtol=1e-7)
        r_even = brentq(lambda x: float(la.eigvalsh(eval_semilocal_W(x, M, S)[0])[0]), ln_p, ln_p + 0.18, xtol=1e-7)
        do = r_odd - ln_p
        de = r_even - ln_p
        dL_odds.append(do)
        if not (ln_p < r_odd < r_even and b_odd[0] < do < b_odd[1] and b_even[0] < de < b_even[1]):
            p1_ok = False
        p1_notes.append(f"S={S}->p={p_next}: dL_odd=+{do:.5f}, dL_even=+{de:.5f}")
    if not (dL_odds[0] > dL_odds[1] > dL_odds[2] > 0):
        p1_ok = False
    record("P1 [C2] Ordered baton hand-off & shrinking overshoot", p1_ok, "; ".join(p1_notes))

    # --- P2: Negative-autocorrelation rescue mechanism ---
    p2_ok = True
    p2_notes = []
    for S, p_next, twoL_t in [([], 2, 0.85), ([2], 3, 1.22), ([2, 3], 5, 1.72), ([2, 3, 5], 7, 2.05)]:
        M = 16
        L = twoL_t / 2.0
        ln_p = np.log(p_next)
        W_full, _, K_psi, C, D = eval_semilocal_W(twoL_t, M, S)
        ew, Vw = la.eigh(W_full)
        ek, Vk = la.eigh(K_psi)
        v_min = Vw[:, 0]
        u_min = Vk[:, 0]
        G_p = np.array([[float(g_cos(ln_p, i, j, L)) for j in range(M + 1)] for i in range(M + 1)])
        auto_e = float(v_min @ G_p @ v_min)
        resc_e = -2.0 * (ln_p / np.sqrt(p_next)) * auto_e
        w_after = float(ew[0]) + resc_e

        K_p_mat = 0.5 * (D.T @ G_p @ C + C.T @ G_p @ D)
        auto_o = float(u_min @ K_p_mat @ u_min)
        resc_o = -2.0 * (ln_p / np.sqrt(p_next)) * auto_o
        k_after = float(ek[0]) + resc_o
        if not (ew[0] < 0 and auto_e < 0 and w_after > 0 and ek[0] < 0 and auto_o < 0 and k_after > 0):
            p2_ok = False
        p2_notes.append(f"p={p_next}: W({ew[0]:+.2e}->{w_after:+.2e}), K({ek[0]:+.1f}->{k_after:+.1f})")
    record("P2 [C2] Missing-prime negative-autocorrelation rescue", p2_ok, "; ".join(p2_notes))

    # --- P3: Single-prime irreplaceability at 2L = 3.00 ---
    all_p = [2, 3, 5, 7, 11, 13, 17, 19]
    p3_ok = True
    p3_notes = []
    for p_miss in all_p:
        S_m = [p for p in all_p if p != p_miss]
        Wm, _, Km, _, _ = eval_semilocal_W(3.00, 18, S_m)
        mw = float(la.eigvalsh(Wm)[0])
        mk = float(la.eigvalsh(Km)[0])
        if not (mw < -5e-4 and mk < -20.0):
            p3_ok = False
        if p_miss in (2, 7, 13, 19):
            p3_notes.append(f"-p={p_miss}: minW={mw:+.3e}, minK={mk:+.1f}")
    record("P3 [C3] Single-prime irreplaceability (all 8 primes <= 19)", p3_ok, "; ".join(p3_notes))

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (3/3).")


if __name__ == "__main__":
    main()
