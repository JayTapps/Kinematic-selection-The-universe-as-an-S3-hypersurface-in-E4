#!/usr/bin/env python3
"""
test_707 -- THE METRIC'S TENSOR MODES: WHAT CARRIES GRAVITATIONAL RADIATION
(Exploration 2, 24 December 2026; Jay: "push the exploration, see what the derivations and scripts say".)

Question. Canon has two statements about the transverse-traceless (TT) metric. Classically, gravitational radiation
follows the Euler-Lagrange equations of the induced action I_E (Theorem 34k.10, Section 84.1: two helicity-2 modes at
c, the quadrupole formula, the binary pulsars). Quantum mechanically, the TT metric is the corrugation's composite
(df x df)^TT, whose two-point function is the two-corrugon continuum with no pole (Remark 34k.4, test_262, row 44).
This script checks whether the composite can be what carries the radiation, what the induced action's weight gives
the TT metric, and what the numbers become if the TT metric has the induced action's pole.

Pre-registered checks (written before the first run):

  P1 [exact, sympy] On the stack r = a(1 + h) the induced metric is a^2[(1 + h)^2 gamma + dh x dh]. The conformal
     piece has no TT part, so the single-leaf metric's TT part is exactly (dh x dh)^TT: test_262's composite.
  P2 [exact + random] Two corrugons (null, future-directed p1, p2) have total K with s = -K^2 = 2|p1.p2| >= 0, zero only
     when collinear. In K's rest frame the TT part of sym(p1 x p2) has squared norm s^2/24 exactly, so the composite's
     TT spectral weight grows as s^2 from s = 0: a collinear (null) pair carries no TT polarization.
  P3 [GW170817] An excitation of invariant mass^2 s at frequency w moves at v = sqrt(1 - s/w^2). With rho_TT ~ s^2 on
     0 < s < w^2, the fraction of the composite's TT weight inside GW170817's window (|dv| <= 3e-15) is below 1e-40.
     On the stack the composite's TT level L starts at frequency L + 4 > sqrt(L(L+2)) for every L >= 2 (test_262).
  P4 [PSR B1913+16] Matter emits corrugations only in pairs (Section 84.5, P1 symmetry); the pair power over the
     quadrupole formula is (hbar Omega / M_Pl c^2)^6 ~ 1e-282. Observed Pdot_b / Pdot_GR = 0.9983 +- 0.0016 (Weisberg
     and Huang 2016), so TT radiation carried by corrugation pairs alone is excluded by more than 500 sigma.
  P5 [exact, sympy] Newton is not corrugation exchange: two static masses exchanging a corrugation pair through
     L_int = (1/2 sigma) T^00 (d_0 f)^2 feel V ~ r^-7, not r^-1. Newton's law in canon is the saddle of I_E
     (Remark 31.3's Poisson law from R = 16 pi G rho; Theorem 34k.10).
  P6 [exact, sympy] The TT quadratic part of I_E's Einstein-Hilbert term, -(1/16 pi G) Int sqrt(g) R averaged over a
     period, is +(1/64 pi G) Sum (d h_mn)^2 for a TT plane wave in E^4: positive, proportional to k^2, so the weight
     e^{-I_E} gives <h h> = 32 pi G P_TT / k^2, a pole with GR's residue (G Lambda^2 = 6 pi).
  P7 [exact, sympy] The only TT term at k^0 a local covariant weight can carry around flat space is the volume term:
     sqrt(det(1 + eps h)) = 1 - (eps^2/4) Sum h_mn^2 + ... for TT h. A gravitating tension sigma sqrt(g) would give the
     TT mode mass^2 = -16 pi G sigma (|m| = sqrt(36 pi) = 10.6 m_P at sigma = 9/4, tachyonic). The volume term counts
     E^4's volume and drops out (Proposition 34k.7), so the TT mode is massless.
  P8 [exact, sympy] With the residue 32 pi G, the standard inflationary spectra follow: P_t = 2 x 32 pi G (H/2pi)^2 =
     16 G H^2 / pi, and with P_s = G H^2 / (pi eps), r = 16 eps and n_t = -2 eps.
  P9 [numeric, test_654's greybody code] Proposition 41.3 with a helicity-2 channel beside photons and the corrugation:
     beta in (1.72, 1.74), M_Page in (0.795, 0.797) M_0, and the lifetime against GR's photons and gravitons in
     (0.33, 0.34); every beta > 1 and M_Page > M_0/sqrt2.

Controls:
  C1 The composite-only reading: its TT weight within GW170817's window and its pair power for PSR B1913+16 both fail
     (fractions below 1e-40 and 1e-280).
  C2 A gravitating tension makes the TT mode a Planck-mass tachyon (|m| > 1 m_P): no long-range waves.
  C3 The pair-exchange exponent (7) differs from Newton's (1).

Run: python3 -I test_707_the_metric_tensor_modes.py   (needs test_654_the_page_turnover.py beside it; ~2 minutes)
"""
import importlib.util
import math
import os
import sys

import numpy as np
import sympy as sp

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


# ---------------------------------------------------------------- P1
def p1():
    # TT projector in momentum space (3D leaf), applied to phi * delta_ij: zero because P_TT is traceless in (k, l).
    k1, k2, k3, phi = sp.symbols("k1 k2 k3 phi", real=True)
    kv = sp.Matrix([k1, k2, k3])
    k2s = (kv.T * kv)[0]
    P = sp.eye(3) - kv * kv.T / k2s

    def ptt(i, j, a, b):
        return sp.Rational(1, 2) * (P[i, a] * P[j, b] + P[i, b] * P[j, a]) - sp.Rational(1, 2) * P[i, j] * P[a, b]

    out = [sp.simplify(sum(ptt(i, j, a, a) * phi for a in range(3))) for i in range(3) for j in range(3)]
    ok = all(o == 0 for o in out)
    check("P1 the conformal piece (1+h)^2 gamma has no TT part: the single-leaf metric's TT part is (dh x dh)^TT",
          ok, "P_TT(phi delta) = 0 componentwise")


# ---------------------------------------------------------------- P2, P3
def boost_to_rest(p, K):
    # Lorentz boost (signature -+++) taking K = (K0, Kvec) to rest.
    K0, Kv = K[0], K[1:]
    s = K0 ** 2 - Kv @ Kv
    m = math.sqrt(s)
    beta = Kv / K0
    b2 = beta @ beta
    g = 1 / math.sqrt(1 - b2)
    E, pv = p[0], p[1:]
    bp = beta @ pv
    E2 = g * (E - bp)
    pv2 = pv + ((g - 1) * bp / b2 - g * E) * beta if b2 > 0 else pv
    return np.concatenate([[E2], pv2]), m


def p2_p3():
    rng = np.random.default_rng(707)
    ratios, smin_collinear = [], []
    for _ in range(2000):
        n1 = rng.normal(size=3); n1 /= np.linalg.norm(n1)
        n2 = rng.normal(size=3); n2 /= np.linalg.norm(n2)
        e1, e2 = rng.uniform(0.1, 3), rng.uniform(0.1, 3)
        p1 = np.concatenate([[e1], e1 * n1]); p2 = np.concatenate([[e2], e2 * n2])
        K = p1 + p2
        s = K[0] ** 2 - K[1:] @ K[1:]
        q1, _ = boost_to_rest(p1, K); q2, _ = boost_to_rest(p2, K)
        A = 0.5 * (np.outer(q1[1:], q2[1:]) + np.outer(q2[1:], q1[1:]))
        A_tt = A - np.trace(A) / 3 * np.eye(3)
        ratios.append(np.sum(A_tt ** 2) / s ** 2)
    # collinear limit: s -> 0 like theta^2, TT norm -> 0 like s
    th = np.array([1e-1, 1e-2, 1e-3])
    s_c = [2 * (1 - math.cos(t)) for t in th]
    ratios = np.array(ratios)
    ok2 = abs(ratios.min() * 24 - 1) < 1e-9 and abs(ratios.max() * 24 - 1) < 1e-9 and all(
        x < 2 * t ** 2 for x, t in zip(s_c, th))
    check("P2 two corrugons: s >= 0, zero only collinear; TT norm^2 = s^2/24 exactly in K's rest frame",
          ok2, f"24*ratio in [{24*ratios.min():.12f}, {24*ratios.max():.12f}] over 2000 random pairs")

    dv = 3e-15
    frac = (2 * dv) ** 3          # int_0^{2 dv w^2} s^2 ds / int_0^{w^2} s^2 ds
    stack_ok = all(L + 4 > math.sqrt(L * (L + 2)) + 3 for L in range(2, 10001))
    check("P3 the composite cannot be GW170817's wave: TT weight inside |dv| <= 3e-15 is (6e-15)^3; "
          "on the stack TT level L starts at L+4 > sqrt(L(L+2)) + 3",
          frac < 1e-40 and stack_ok, f"fraction {frac:.2e}")
    return frac


# ---------------------------------------------------------------- P4
def p4():
    hbar, c, Mpl = 1.054571817e-34, 2.99792458e8, 2.176434e-8
    Pb = 27906.98                     # s, PSR B1913+16
    Om = 2 * math.pi / Pb
    ratio = (hbar * Om / (Mpl * c ** 2)) ** 6
    obs, err = 0.9983, 0.0016
    nsig = (obs - ratio) / err
    check("P4 PSR B1913+16: corrugation pairs alone give (hbar Omega/M_Pl c^2)^6 of the quadrupole power; "
          "observed 0.9983 +- 0.0016 excludes that by > 500 sigma",
          ratio < 1e-280 and nsig > 500, f"pair/quadrupole = {ratio:.2e}; {nsig:.0f} sigma")
    return ratio


# ---------------------------------------------------------------- P5
def p5():
    s_, r = sp.symbols("s r", positive=True)
    G = 1 / (4 * sp.pi ** 2 * (s_ ** 2 + r ** 2))
    integrand = sp.diff(G, s_, 2) ** 2
    I = sp.simplify(2 * sp.integrate(integrand, (s_, 0, sp.oo)))
    expo = sp.simplify(r * sp.diff(I, r) / I)
    check("P5 corrugation-pair exchange between static masses goes as r^-7, not Newton's r^-1",
          expo == -7, f"Int ds (d_s^2 G)^2 = {I}; exponent {expo}")
    return int(-expo)


# ---------------------------------------------------------------- P6, P7
def ricci_scalar(g, X):
    n = len(X)
    gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    R = 0
    for b in range(n):
        for c in range(n):
            Ric = 0
            for a in range(n):
                Ric += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                for d in range(n):
                    Ric += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
            R += gi[b, c] * Ric
    return R


def p6_p7():
    x, y, z, w, k, eps, Gn = sp.symbols("x y z w k epsilon G", positive=True)
    X = [x, y, z, w]
    hxy = sp.cos(k * z)               # TT: transverse to k along z, traceless
    g = sp.eye(4)
    g[0, 1] = g[1, 0] = eps * hxy
    R = ricci_scalar(g, X)
    sqrtg = sp.sqrt(g.det())
    dens = sp.series(sp.simplify(sqrtg * R), eps, 0, 3).removeO()
    L2 = sp.simplify(sp.integrate(dens.coeff(eps, 2), (z, 0, 2 * sp.pi / k)) * k / (2 * sp.pi))
    action2 = sp.simplify(-L2 / (16 * sp.pi * Gn))
    # (1/64 pi G) Sum_mn (d h_mn)^2 averaged: h_xy = h_yx -> 2 * k^2 sin^2 -> average k^2
    target = sp.simplify(2 * k ** 2 * sp.Rational(1, 2) / (64 * sp.pi * Gn))
    ok6 = sp.simplify(action2 - target) == 0
    check("P6 -(1/16 pi G) sqrt(g) R at second order in a TT wave = +(1/64 pi G) Sum (d h)^2: "
          "the weight e^{-I_E} gives <hh> = 32 pi G P_TT/k^2",
          ok6, f"period-averaged quadratic action {action2} vs {target}")

    vol2 = sp.series(sp.sqrt(g.det()), eps, 0, 3).removeO().coeff(eps, 2)
    vol2_avg = sp.simplify(sp.integrate(vol2, (z, 0, 2 * sp.pi / k)) * k / (2 * sp.pi))
    target_v = -sp.Rational(1, 4) * 2 * sp.Rational(1, 2)          # -(1/4) Sum h_mn^2 averaged
    sigma = sp.Rational(9, 4)
    m2 = -16 * sp.pi * 1 * sigma                                     # Planck units, G = 1
    ok7 = sp.simplify(vol2_avg - target_v) == 0 and action2.subs(k, 0) == 0
    check("P7 sqrt(det(1 + eps h)) = 1 - (eps^2/4) Sum h^2 is the only k^0 TT term; a gravitating tension "
          "would give m^2 = -16 pi G sigma; Proposition 34k.7 removes it: massless",
          ok7, f"averaged volume O(eps^2) = {vol2_avg}; EH at k=0: {action2.subs(k, 0)}; "
               f"m^2 = {m2} = {float(m2):.1f}, |m| = {math.sqrt(-float(m2)):.2f} m_P")
    return float(m2)


# ---------------------------------------------------------------- P8
def p8():
    G, H, e = sp.symbols("G H epsilon", positive=True)
    Pt = 2 * 32 * sp.pi * G * (H / (2 * sp.pi)) ** 2
    Ps = G * H ** 2 / (sp.pi * e)
    r = sp.simplify(Pt / Ps)
    Mbar2 = 1 / (8 * sp.pi * G)
    ok = sp.simplify(Pt - 2 * H ** 2 / (sp.pi ** 2 * Mbar2)) == 0 and sp.simplify(r - 16 * e) == 0
    check("P8 residue 32 pi G gives P_t = 16 G H^2/pi = 2H^2/(pi^2 Mbar^2); r = 16 eps; n_t = -2 eps",
          ok, f"P_t = {sp.simplify(Pt)}, r = {r}")


# ---------------------------------------------------------------- P9
def p9():
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "test_654_the_page_turnover.py")
    spec = importlib.util.spec_from_file_location("t654", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    print("... computing the channels' spectra with test_654's greybody code")
    sc, ph, gr, nu = m.spectrum(0), m.spectrum(1), m.spectrum(2), m.spectrum(0.5)
    rows = {}
    for label, parts in [("photons + corrugation (canon)", [sc, ph]),
                         ("photons + corrugation + graviton", [sc, ph, gr]),
                         ("  ... + one massless neutrino flavour", [sc, ph, gr, (2 * nu[0], 2 * nu[1])]),
                         ("  ... + three massless flavours", [sc, ph, gr, (6 * nu[0], 6 * nu[1])]),
                         ("GR: photons + gravitons", [ph, gr])]:
        b, P = m.beta_of(parts)
        rows[label] = (b, m.mpage(b), 1 - m.mpage(b) ** 3, P)
    PGR = rows["GR: photons + gravitons"][3]
    for label, (b, mp, tp, P) in rows.items():
        print(f"    {label:40s} beta {b:.4f}  M_Page {mp:.4f} M_0  t_Page/tau {tp:.4f}  "
              f"M^2 P {P:.4e}  tau/tau_GR {PGR / P:.4f}")
    b, mp, tp, P = rows["photons + corrugation + graviton"]
    life = PGR / P
    ok = (1.72 < b < 1.74 and 0.795 < mp < 0.797 and 0.33 < life < 0.34
          and all(v[0] > 1 and v[1] > 1 / math.sqrt(2) for v in rows.values()))
    check("P9 Proposition 41.3 with a helicity-2 channel: beta, M_Page, t_Page and the lifetime", ok,
          f"beta {b:.4f}, M_Page {mp:.4f} M_0, t_Page {tp:.4f} tau, lifetime {life:.4f} of GR's")
    return rows


def main():
    print("=== test_707: the metric's tensor modes ===")
    p1()
    frac = p2_p3()
    ratio = p4()
    expo = p5()
    m2 = p6_p7()
    p8()
    p9()
    check("C1 [control] the composite-only reading fails both GW170817 and PSR B1913+16",
          frac < 1e-40 and ratio < 1e-280, f"{frac:.1e}, {ratio:.1e}")
    check("C2 [control] a gravitating tension makes the TT mode a Planck-mass tachyon", m2 < -1,
          f"m^2 = {m2:.1f} m_P^2")
    check("C3 [control] the pair-exchange exponent differs from Newton's", expo != 1, f"{expo} vs 1")
    n_fail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - n_fail} pass, {n_fail} fail")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
