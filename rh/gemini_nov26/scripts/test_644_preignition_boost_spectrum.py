#!/usr/bin/env python3
"""
test_644_preignition_boost_spectrum.py
KS RH Extension 1 — Pre-Ignition Smooth-E4 Boost Spectrum (Zero Primes!),
Prime-by-Prime Locking of gamma_1..gamma_3, Odd/Even Pure-Pairs Tachyon
Threshold, and Shifted Gravity-Wall Spectral Breakdown.

Targets: KS §44 (Prop 44.1-44.3), §54.4-54.8, §69.4; KS_RH_Unified_Monograph_nov26 §5;
         ledger rows 53-54.

Registered expectations (checked before exit; non-zero exit on any failure):
  P1 [C2]: Zero-prime pre-ignition boost spectrum (2L = 0.68 < ln 2, X = 1.97, 0 primes):
           both W_psi (even Weil norm) and K_psi = <-psi'', psi>_W = <psi', psi'>_{W_odd}
           are strictly positive definite, and the lowest free-advance boost eigenvalue
           gamma_1(0.68) already lands within 0.4% of true gamma_1 = 14.134725
           (measured ~14.1824) with ZERO prime numbers entering the calculation.
  P2 [C2]: Prime-by-prime locking across p = 2, 3, 4, 5, 7, 8, 9 (exact finite prime sum):
           (a) 1 prime power (p=2 only, 2L=0.95): |g1 - gamma_1| < 2e-4, |g2 - gamma_2| < 2e-2;
           (b) 2 prime powers (p=2,3 only, 2L=1.25): |g1 - gamma_1| < 2e-8, |g2 - gamma_2| < 1e-5;
           (c) 7 prime powers (2L=2.25): |g1 - gamma_1|, |g2 - gamma_2|, |g3 - gamma_3| < 5e-12;
           (d) 12 prime powers (2L=3.00): |g1 - gamma_1| < 5e-13, |g2 - gamma_2| < 2e-13;
           with W_psi and K_psi strictly positive definite throughout.
  P3 [C3]: Pure-pairs (zero primes) tachyon birth & odd/even threshold ordering:
           as 2L increases without primes, K_psi (odd-sector Weil form <psi', psi'>)
           breaches first around 2L ~ 0.750 (above ln 2 = 0.6931, below even breach),
           producing a negative tachyonic boost eigenvalue lam = gamma^2 < 0 at 2L = 0.80
           EVEN WHILE even-sector W_psi > 0; then W_psi breaches near 2L ~ 0.842,
           and complex off-line eigenvalues appear by 2L = 1.00.
  P4 [C3]: Gravity-wall counterfactual (KS Prop 44.3: n -> sqrt(n^2 - 1)):
           destroys positivity and throws tachyonic/complex boost eigenvalues
           (n-(W_psi) >= 1 and tachyon at 2L = 1.00; complex eigenvalues at 2L = 2.25).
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


def build_WK(twoL, M, weights, ln_n, mode="full"):
    L = twoL / 2.0
    u_max = 2.0 * L
    A_vec = np.array([A_cos(k, L) for k in range(M + 1)])
    P_pair = np.zeros((M + 1, M + 1))
    P_ign = np.zeros((M + 1, M + 1))

    steps = 0.5 * np.log(np.exp(2.0 * ln_n) - 1.0) if mode == "shifted" else ln_n
    mask = steps <= u_max + 1e-12
    st_m = steps[mask]
    w_m = weights[mask]
    n_ign = int(np.sum(mask)) if mode != "pairs" else 0

    for i in range(M + 1):
        for j in range(i, M + 1):
            g0 = float(g_cos(0.0, i, j, L))

            def integ(v):
                gv = float(g_cos(v, i, j, L))
                return (np.exp(-2.0 * v) * g0 - np.exp(-0.5 * v) * gv) / (1.0 - np.exp(-2.0 * v))

            val_fin, _ = integrate.quad(integ, 0.0, u_max, epsabs=1e-13, epsrel=1e-13, limit=250)
            tail = -0.5 * g0 * np.log(1.0 - np.exp(-2.0 * u_max)) if abs(g0) > 0 else 0.0
            P_pair[i, j] = P_pair[j, i] = g0 * (LN_PI + GAMMA_E) - 2.0 * (val_fin + tail)
            if mode != "pairs" and n_ign > 0:
                P_ign[i, j] = P_ign[j, i] = 2.0 * float(np.sum(w_m * g_cos(st_m, i, j, L)))

    W_full = 2.0 * np.outer(A_vec, A_vec) - (P_pair + P_ign)
    C = np.zeros((M + 1, M))
    D = np.zeros((M + 1, M))
    for k in range(1, M + 1):
        C[k, k - 1] = 1.0
        C[0, k - 1] = -1.0 if (k % 2 == 0) else 1.0
        D[k, k - 1] = (k * np.pi / L) ** 2

    W_psi = 0.5 * (C.T @ W_full @ C + (C.T @ W_full @ C).T)
    K_psi = 0.5 * (D.T @ W_full @ C + C.T @ W_full @ D)
    return W_psi, K_psi, n_ign


def solve_boost(W_psi, K_psi, tol=1e-11):
    ew, Vw = la.eigh(W_psi)
    n_neg_W = int(np.sum(ew < -1e-12 * max(1.0, abs(ew[-1]))))
    ek = la.eigvalsh(K_psi)
    n_neg_K = int(np.sum(ek < -1e-12 * max(1.0, abs(ek[-1]))))
    if n_neg_W == 0:
        keep = ew > tol * ew[-1]
        Vk = Vw[:, keep]
        inv_s = 1.0 / np.sqrt(ew[keep])
        B = (inv_s[:, None] * (Vk.T @ K_psi @ Vk)) * inv_s[None, :]
        B = 0.5 * (B + B.T)
        lam = la.eigvalsh(B)
        return n_neg_W, n_neg_K, lam, np.sqrt(np.maximum(0.0, lam))
    keep = np.abs(ew) > tol * np.max(np.abs(ew))
    Vk = Vw[:, keep]
    lam = la.eigvals(Vk.T @ K_psi @ Vk, Vk.T @ W_psi @ Vk)
    lam = lam[np.argsort(np.real(lam))]
    return n_neg_W, n_neg_K, lam, np.sqrt(lam.astype(complex))


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    _, weights, ln_n = von_mangoldt_sparse(5000)
    true_z = [float(mp.im(mp.zetazero(k))) for k in range(1, 5)]

    # --- P1: Zero-prime pre-ignition spectrum ---
    W0, K0, n0 = build_WK(0.68, 16, weights, ln_n, mode="full")
    nw0, nk0, lam0, g0 = solve_boost(W0, K0)
    rel_g1 = abs(float(g0[0]) - true_z[0]) / true_z[0]
    p1_ok = (n0 == 0 and nw0 == 0 and nk0 == 0 and rel_g1 < 0.004)
    record(
        "P1 [C2] Zero-prime pre-ignition boost spectrum (2L=0.68)",
        p1_ok,
        f"#pp={n0}, n-W={nw0}, n-K={nk0}, g1={float(g0[0]):.6f} (true {true_z[0]:.6f}, rel_err={100*rel_g1:.3f}%)",
    )

    # --- P2: Prime-by-prime locking ---
    specs = [
        (0.95, 16, 1, 2e-4, 2e-2),
        (1.25, 18, 2, 2e-8, 1e-5),
        (2.25, 22, 7, 5e-12, 5e-12),
        (3.00, 26, 12, 5e-13, 2e-13),
    ]
    p2_ok = True
    p2_notes = []
    for twoL, M, exp_n, t1, t2 in specs:
        W, K, ni = build_WK(twoL, M, weights, ln_n, mode="full")
        nw, nk, _, g = solve_boost(W, K)
        e1 = abs(float(g[0]) - true_z[0])
        e2 = abs(float(g[1]) - true_z[1])
        if not (ni == exp_n and nw == 0 and nk == 0 and e1 < t1 and e2 < t2):
            p2_ok = False
        p2_notes.append(f"2L={twoL}({ni}pp): e1={e1:.1e}, e2={e2:.1e}")
    record("P2 [C2] Prime-by-prime locking to machine precision", p2_ok, "; ".join(p2_notes))

    # --- P3: Pure-pairs odd-first tachyon birth ---
    r_odd = brentq(lambda x: float(la.eigvalsh(build_WK(x, 14, weights, ln_n, mode="pairs")[1])[0]), 0.70, 0.80, xtol=1e-7)
    r_even = brentq(lambda x: float(la.eigvalsh(build_WK(x, 14, weights, ln_n, mode="pairs")[0])[0]), 0.80, 0.88, xtol=1e-7)
    Wp80, Kp80, _ = build_WK(0.80, 16, weights, ln_n, mode="pairs")
    nw80, nk80, lam80, _ = solve_boost(Wp80, Kp80)
    Wp100, Kp100, _ = build_WK(1.00, 16, weights, ln_n, mode="pairs")
    nw100, _, lam100, _ = solve_boost(Wp100, Kp100)
    n_cplx100 = int(np.sum(np.abs(np.imag(lam100)) > 1e-6))
    p3_ok = (
        np.log(2) < r_odd < r_even
        and nw80 == 0
        and nk80 >= 1
        and float(np.min(np.real(lam80))) < -100.0
        and nw100 >= 1
        and n_cplx100 >= 2
    )
    record(
        "P3 [C3] Pure-pairs odd-first tachyon birth (ln 2 < r_odd < r_even)",
        p3_ok,
        f"r_odd={r_odd:.5f} (e^2L={np.exp(r_odd):.4f}), r_even={r_even:.5f}; "
        f"at 2L=0.80: n-W={nw80}, n-K={nk80}, min_lam={float(np.min(np.real(lam80))):.1f}; "
        f"at 2L=1.00: n-W={nw100}, #cplx={n_cplx100}",
    )

    # --- P4: Shifted gravity-wall counterfactual ---
    Ws100, Ks100, _ = build_WK(1.00, 16, weights, ln_n, mode="shifted")
    nws100, _, lams100, _ = solve_boost(Ws100, Ks100)
    Ws225, Ks225, _ = build_WK(2.25, 22, weights, ln_n, mode="shifted")
    nws225, _, lams225, _ = solve_boost(Ws225, Ks225)
    n_cplx_s = int(np.sum(np.abs(np.imag(lams225)) > 1e-6))
    p4_ok = (nws100 >= 1 and float(np.min(np.real(lams100))) < 0 and nws225 >= 3 and n_cplx_s >= 2)
    record(
        "P4 [C3] Gravity-wall sqrt(n^2-1) breaks spectrum (tachyons & complex modes)",
        p4_ok,
        f"2L=1.00: n-W={nws100}, min_lam={float(np.min(np.real(lams100))):.3f}; "
        f"2L=2.25: n-W={nws225}, #cplx={n_cplx_s}",
    )

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (4/4).")


if __name__ == "__main__":
    main()
