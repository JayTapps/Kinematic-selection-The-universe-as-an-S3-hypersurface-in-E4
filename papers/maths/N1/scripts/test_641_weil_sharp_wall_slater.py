#!/usr/bin/env python3
"""
test_641_weil_sharp_wall_slater.py
KS RH Positivity Exploration — Sharp-Wall Probe, Inter-Ignition Shells,
Slater/Cauchy-Binet Determinant Identity, and Off-Line Zero Falsification.

Targets: KS §44 (Prop 44.1-44.3), §54.8, §62, §67.5, §69.4, S4;
         ledger rows 53-54; Octality Matrix cells 5.8, 7.8, 9.8, 23.8.

Registered expectations (checked before exit; non-zero exit on any failure):
  P0 [C1]: Pipeline calibration of Weil's explicit formula on Gaussian h(u)=exp(-25 u^2)
           against first 60 Riemann zeros; both frequency-space and position-space
           W_inf agree with W_spec to < 1e-12.
  P1 [C2]: Two-step sharp-wall probe g_{X,eta} = 1_[0,ln X] + X^eta 1_[0,1/X] at
           X = 10, 50, 200 (exact finite prime sum, zero truncation error):
           2x2 Gram matrix G2 strictly positive definite, det(G2) > 0, and
           W(g * Theta g) > 0 for eta in {0, 0.25, 0.5}.
  P2 [C2]: KS inter-ignition shell matrix W_jk = W(chi_j * Theta chi_k) on
           chi_k = 1_[ln k, ln(k+1)] for m in {4, 8, 12, 16, 20} (exact finite
           prime sum up to m+1): strictly positive definite (min eig > 0,
           min generalized eig > 0, det(W_m) > 0).
  P3 [C2]: Cauchy-Binet / free-fermion Slater determinant identity on KS §69.4
           Phi_1 Weil-OS Gram matrix M_m for m = 2, 3, 4: direct det(M_m) matches
           Pauli-excluded sum over distinct m-tuples of zeros weighted by
           |det(k^{i gamma_r})|^2 to relative error < 1e-9.
  P4 [C3]: Falsification control on compactly supported KS shell matrices:
           delta = 0 splitting control equals 0 to < 1e-14; injecting an off-line
           zero quartet 1/2 +/- delta +/- i*gamma_1 flips min_eig < 0 at
           delta = 0.35 (add) / 0.45 (split) on m=20 inter-ignition shells (L=3.04),
           and tightens to delta = 0.20 (add) / 0.35 (split) on m=25 uniform shells (L=5.0).
"""

import sys
from itertools import combinations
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


def F_box_pole_sum(a1, b1, a2, b2):
    m1_1 = 2.0 * (np.exp(0.5 * b1) - np.exp(0.5 * a1))
    m1_0 = 2.0 * (np.exp(-0.5 * a1) - np.exp(-0.5 * b1))
    m2_1 = 2.0 * (np.exp(0.5 * b2) - np.exp(0.5 * a2))
    m2_0 = 2.0 * (np.exp(-0.5 * a2) - np.exp(-0.5 * b2))
    return m1_1 * m2_0 + m1_0 * m2_1


def M_box_complex(a, b, s):
    z = s - 0.5
    if abs(z) < 1e-12:
        return b - a
    return (np.exp(z * b) - np.exp(z * a)) / z


def W_box_arith(a1, b1, a2, b2, weights, ln_n):
    u_max = max(abs(b1 - a2), abs(b2 - a1))
    h0 = float(box_corr(0.0, a1, b1, a2, b2))
    mask = ln_n <= u_max + 1e-12
    ln_m = ln_n[mask]
    w_m = weights[mask]
    p_sum = float(np.sum(w_m * (box_corr(ln_m, a1, b1, a2, b2) + box_corr(-ln_m, a1, b1, a2, b2))))

    raw_pts = [b1 - b2, b1 - a2, a1 - b2, a1 - a2]
    pts = sorted(set([0.0] + [abs(p) for p in raw_pts if abs(p) > 0]))

    def integrand(u):
        he = 0.5 * (box_corr(u, a1, b1, a2, b2) + box_corr(-u, a1, b1, a2, b2))
        return (np.exp(-2.0 * u) * h0 - np.exp(-0.5 * u) * he) / (1.0 - np.exp(-2.0 * u))

    val_fin, _ = integrate.quad(integrand, 0.0, u_max, points=pts, epsabs=1e-13, epsrel=1e-13, limit=250)
    tail_inf = -0.5 * h0 * np.log(1.0 - np.exp(-2.0 * u_max)) if h0 > 0 else 0.0
    w_inf = -h0 * (LN_PI + GAMMA_E) + 2.0 * (val_fin + tail_inf)
    return F_box_pole_sum(a1, b1, a2, b2) + w_inf - p_sum


def off_line_quartet_matrix(edges, delta, gamma0):
    rho = 0.5 + delta + 1j * gamma0
    rho_m = 0.5 - delta + 1j * gamma0
    v_p = np.array([M_box_complex(a, b, rho) for a, b in edges])
    v_m = np.array([M_box_complex(a, b, rho_m) for a, b in edges])
    return 2.0 * np.real(np.outer(v_p, np.conj(v_m)) + np.outer(v_m, np.conj(v_p)))


def M_phi1_mp(s):
    return (s - 1) * mp.power(mp.pi, -s / 2) * mp.gamma(1 + s / 2)


def main():
    failures = []

    def record(name, ok, detail):
        tag = "PASS" if ok else "FAIL"
        print(f"[{tag}] {name}: {detail}")
        if not ok:
            failures.append(name)

    idx, weights, ln_n = von_mangoldt_sparse(50000)

    # --- P0: Gaussian calibration ---
    a = mp.mpf("25.0")
    h_g = lambda u: mp.exp(-a * u**2)
    F_g = lambda s: mp.sqrt(mp.pi / a) * mp.exp((s - mp.mpf("0.5")) ** 2 / (4 * a))
    zeros_60 = [mp.im(mp.zetazero(k)) for k in range(1, 61)]
    W_spec = 2 * sum(mp.re(F_g(mp.mpf("0.5") + 1j * g)) for g in zeros_60)
    mask_g = idx <= 5000
    p_sum_g = sum(
        mp.mpf(float(w)) * (h_g(mp.mpf(float(lu))) + h_g(-mp.mpf(float(lu))))
        for w, lu in zip(weights[mask_g], ln_n[mask_g])
    )
    W_inf_freq = -h_g(0) * mp.log(mp.pi) + (1 / mp.pi) * mp.quad(
        lambda t: mp.re(F_g(mp.mpf("0.5") + 1j * t)) * mp.re(mp.digamma(mp.mpf("0.25") + 1j * t / 2)),
        [0, 60],
    )
    W_inf_pos = -h_g(0) * (mp.log(mp.pi) + mp.euler) + 2 * mp.quad(
        lambda u: (mp.exp(-2 * u) * h_g(0) - mp.exp(-u / 2) * h_g(u)) / (1 - mp.exp(-2 * u)),
        [0, 15],
    )
    diff_freq = float(abs(W_spec - (F_g(1) + F_g(0) - p_sum_g + W_inf_freq)))
    diff_pos = float(abs(W_spec - (F_g(1) + F_g(0) - p_sum_g + W_inf_pos)))
    record(
        "P0 [C1] Weil explicit-formula Gaussian calibration",
        diff_freq < 1e-12 and diff_pos < 1e-12,
        f"W_spec={float(W_spec):.12f}, diff_freq={diff_freq:.2e}, diff_pos={diff_pos:.2e}",
    )

    # --- P1: Two-step sharp-wall probe ---
    p1_ok = True
    p1_notes = []
    for X in [10.0, 50.0, 200.0]:
        L = np.log(X)
        eps = 1.0 / X
        W_LL = W_box_arith(0.0, L, 0.0, L, weights, ln_n)
        W_Le = W_box_arith(0.0, L, 0.0, eps, weights, ln_n)
        W_ee = W_box_arith(0.0, eps, 0.0, eps, weights, ln_n)
        G2 = np.array([[W_LL, W_Le], [W_Le, W_ee]])
        e2 = la.eigvalsh(G2)
        det2 = float(la.det(G2))
        w_vals = [W_LL + 2 * (X**eta) * W_Le + (X ** (2 * eta)) * W_ee for eta in (0.0, 0.25, 0.5)]
        if not (e2[0] > 0 and det2 > 0 and all(v > 0 for v in w_vals)):
            p1_ok = False
        p1_notes.append(f"X={int(X)}: det={det2:.3e}, min_eig={e2[0]:.4e}")
    record("P1 [C2] Two-step sharp-wall probe G2 > 0", p1_ok, "; ".join(p1_notes))

    # --- P2: KS inter-ignition shell matrix ---
    p2_ok = True
    p2_notes = []
    W20 = None
    edges_20 = None
    for m in [4, 8, 12, 16, 20]:
        edges = [(np.log(i + 1), np.log(i + 2)) for i in range(m)]
        W = np.zeros((m, m))
        for i in range(m):
            for j in range(i, m):
                W[i, j] = W[j, i] = W_box_arith(edges[i][0], edges[i][1], edges[j][0], edges[j][1], weights, ln_n)
        eigs = la.eigvalsh(W)
        G_diag = np.diag([b - a for a, b in edges])
        geigs = la.eigvalsh(W, G_diag)
        sgn, logdet = np.linalg.slogdet(W)
        if not (eigs[0] > 0 and geigs[0] > 0 and sgn > 0):
            p2_ok = False
        p2_notes.append(f"m={m}: min_eig={eigs[0]:.3e}, logdet={logdet:.2f}")
        if m == 20:
            W20 = W
            edges_20 = edges
    record("P2 [C2] Inter-ignition shell matrix W_m > 0", p2_ok, "; ".join(p2_notes))

    # --- P3: Cauchy-Binet / Slater determinant identity ---
    K = 12
    g_pos = [float(zeros_60[k]) for k in range(K)]
    g_all = np.array(g_pos + [-g for g in g_pos])
    w_pos = [float(abs(M_phi1_mp(mp.mpf("0.5") + 1j * g)) ** 2) for g in g_pos]
    w_all = np.array(w_pos + w_pos)
    p3_ok = True
    p3_notes = []
    for m in [2, 3, 4]:
        ks = np.arange(1, m + 1, dtype=float)
        V = np.exp(1j * np.outer(np.log(ks), g_all))
        M_m = np.real((V * w_all) @ V.conj().T)
        det_dir = float(la.det(M_m))
        cb_sum = 0.0
        for comb in combinations(range(2 * K), m):
            w_prod = float(np.prod(w_all[list(comb)]))
            if w_prod < 1e-100:
                continue
            d = la.det(V[:, list(comb)])
            cb_sum += w_prod * (abs(d) ** 2)
        rel_err = abs(det_dir - cb_sum) / abs(det_dir)
        if not (det_dir > 0 and rel_err < 1e-9):
            p3_ok = False
        p3_notes.append(f"m={m}: det={det_dir:.4e}, rel_err={rel_err:.2e}")
    record("P3 [C2] Cauchy-Binet / Slater determinant identity", p3_ok, "; ".join(p3_notes))

    # --- P4: Falsification control (synthetic off-line zero) ---
    g0 = float(zeros_60[0])
    v_on = np.array([M_box_complex(a, b, 0.5 + 1j * g0) for a, b in edges_20])
    dW_on = 2.0 * np.real(np.outer(v_on, np.conj(v_on)))
    dW_0 = off_line_quartet_matrix(edges_20, 0.0, g0)
    ctrl_err = float(np.max(np.abs(0.5 * dW_0 - dW_on)))

    e20_add_035 = float(la.eigvalsh(W20 + off_line_quartet_matrix(edges_20, 0.35, g0))[0])
    e20_rep_045 = float(la.eigvalsh(W20 - dW_on + 0.5 * off_line_quartet_matrix(edges_20, 0.45, g0))[0])

    # Uniform advance shells [0, 5.0], m=25
    m_u, L_u = 25, 5.0
    du = L_u / m_u
    edges_u = [(k * du, (k + 1) * du) for k in range(m_u)]
    Wu = np.zeros((m_u, m_u))
    for i in range(m_u):
        for j in range(i, m_u):
            Wu[i, j] = Wu[j, i] = W_box_arith(edges_u[i][0], edges_u[i][1], edges_u[j][0], edges_u[j][1], weights, ln_n)
    eu_true = float(la.eigvalsh(Wu)[0])
    v_on_u = np.array([M_box_complex(a, b, 0.5 + 1j * g0) for a, b in edges_u])
    dW_on_u = 2.0 * np.real(np.outer(v_on_u, np.conj(v_on_u)))
    eu_add_020 = float(la.eigvalsh(Wu + off_line_quartet_matrix(edges_u, 0.20, g0))[0])
    eu_rep_035 = float(la.eigvalsh(Wu - dW_on_u + 0.5 * off_line_quartet_matrix(edges_u, 0.35, g0))[0])

    p4_ok = (
        ctrl_err < 1e-14
        and e20_add_035 < 0
        and e20_rep_045 < 0
        and eu_true > 0
        and eu_add_020 < 0
        and eu_rep_035 < 0
    )
    record(
        "P4 [C3] Off-line zero falsification & kinematic tightening",
        p4_ok,
        f"ctrl={ctrl_err:.1e}; m20(d=0.35 add)={e20_add_035:+.3e}, (d=0.45 split)={e20_rep_045:+.3e}; "
        f"m25(true)={eu_true:+.3e}, (d=0.20 add)={eu_add_020:+.3e}, (d=0.35 split)={eu_rep_035:+.3e}",
    )

    if failures:
        print(f"\nFAILED: {len(failures)} check(s): {failures}")
        sys.exit(1)
    print("\nALL CHECKS PASSED (5/5).")


if __name__ == "__main__":
    main()
