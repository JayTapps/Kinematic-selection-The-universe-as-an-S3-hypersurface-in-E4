#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
test_172 -- INDUCED COEFFICIENT: CONTINUUM STRUCTURE (Sakharov reading)
========================================================================

Follow-up to test_171. Established there: under the canonical Gaussian
measure on band-limited wrinkle coefficients, the pushed-forward law of
the realized stretch is exactly

    rho(H) ~ Gamma(shape = M, scale = sigma^2) ~ H^(M-1) exp(-H/sigma^2),

so the realizer gauge carries an induced power-law weight
    exp[(M-1) ln H]   per stretch component,
with M the complex-mode count of the band-limited realizer sector.

This script computes the CONTINUUM STRUCTURE of the coefficient on the
compact leaf (unit S^3):

  BLOCK A  Exact mode counting
    A1  scalar tower on unit S^3: lambda_n = n(n+2), degeneracy (n+1)^2;
        exact cumulative count M(Lambda) via closed-form sum
        Nbar(Nbar+1)(2Nbar+3)/6 with Nbar = floor(sqrt(Lambda+1) - 1)
    A2  Weyl asymptotics: M ~ Lambda^{3/2}/3 + subleading;
        three-parameter fit (c0 + c1 L^-1/2 + c2/L) -> c0 -> 1/3

  BLOCK B  Shape law deep extension
    B1  Gamma shape-hat tracks M at M = 64, 128 (moment estimator)

  BLOCK C  Heat-kernel bridge (corpus tie-in)
    C1  Tr e^{-t Delta} on unit S^3: extract a0 via t->0 extrapolation
        of t^{3/2} Tr against subtractions; closed form a0 = sqrt(pi)/4
        (= Vol/(4pi)^{3/2}, Vol = 2 pi^2)
    C2  correspondence statement (printed): the induced coefficient
        c(Lambda) = M(Lambda) - 1 ~ Lambda^{3/2}/3 is the SAME growth
        class as the a0 pole t^{-3/2}: the induced term inherits the
        standard MP pole structure -> renormalization is the standard
        Sakharov move, not an ad hoc patch.

  BLOCK D  Physical saturation scale (INFORMATIONAL, flagged estimate)
    D1  one-quantum-per-mode strain accumulation against the causal
        ceiling (Condition 18.1), natural units, leaf radius R in Planck
        units: solve sum_{modes<=K*} h_q^2 = 1 with
        h_q(w)^2 = 32 pi G hbar / (V c^2 w).  Reports the scaling
        K* R^2 = const, i.e. minimum resolved wavelength ~ l_P^2 / R.
        Conventions rough (factor-of-few); NOT gated.

Scope notes:
  - Realizer DOF are DISPLACEMENT SCALARS on the leaf (one normal
    direction), hence scalar Weyl counting is the right M(K). The strain
    field's own tower enters Z_h (inherited), not the induced term.
  - Tensor (rotation-covariant) completion of the induced term remains
    queued; until then reading (ii) is supported at scalar-toy level.

Pass criteria explicit per line; aggregate exit code (suite convention).
"""
import sys
import numpy as np

FAILURES = []
rng = np.random.default_rng(172)


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}"
          + (f"   ({detail})" if detail else ""), flush=True)


print("=" * 72)
print("BLOCK A -- exact mode counting on unit S^3")
print("=" * 72)


def M_count(K):
    """Exact number of scalar modes with wavenumber sqrt(lambda)<=K,
    lambda_n = n(n+2), degeneracy (n+1)^2."""
    Lam = K * K
    Nbar = int(np.floor(np.sqrt(Lam + 1.0) - 1.0))
    Nb = Nbar + 1
    return Nb * (Nb + 1) * (2 * Nb + 1) // 6      # sum_{n=0}^{Nbar}(n+1)^2


# sanity of the counting identity against brute force
ok = True
for K in (1.0, 2.0, 3.5, 10.0):
    brute = sum((n + 1) ** 2 for n in range(500) if n * (n + 2) <= K * K)
    if brute != M_count(K):
        ok = False
check("A0 closed-form count == brute force", ok)

# A2: Weyl fit ---------------------------------------------------------
KK = np.linspace(20.0, 400.0, 39)
LL = KK ** 2
NN = np.array([float(M_count(float(k))) for k in KK])
# model: N = L^{3/2}(c0 + c1 L^-1/2 + c2/L) = c0 L^{3/2} + c1 L + c2 L^{1/2}
Amat = np.vstack([LL ** 1.5, LL, np.sqrt(LL)]).T
coef, *_ = np.linalg.lstsq(Amat, NN, rcond=None)
c0 = coef[0]
check("A2 Weyl leading coefficient -> 1/3", abs(c0 - 1.0 / 3.0) < 3e-3,
      f"c0 = {c0:.6f} (target {1/3:.6f}); "
      f"resid max {np.max(np.abs(Amat @ coef - NN)) / NN.max():.1e}")
print(f"      subleading: c1 = {coef[1]:+.3f}, c2 = {coef[2]:+.4f}")

# =====================================================================
print()
print("=" * 72)
print("BLOCK B -- shape law deep extension")
print("=" * 72)

NBIG = 300_000
okB = True
for M in (64, 128):
    aa = rng.normal(size=(NBIG, M))
    bb = rng.normal(size=(NBIG, M))
    Hs = 0.5 * ((aa ** 2 + bb ** 2).sum(axis=1))
    shp = float(Hs.mean() ** 2 / Hs.var())
    print(f"      M={M:4d}: shape_hat = {shp:9.3f}")
    if abs(shp - M) / M > 0.02:
        okB = False
check("B1 shape_hat -> M at M = 64, 128", okB)

# =====================================================================
print()
print("=" * 72)
print("BLOCK C -- heat-kernel bridge")
print("=" * 72)


def heat_trace(t):
    """Tr e^{-t Delta} on unit S^3, tail negligible (tn^2 > 60 cut)."""
    nmax = int(np.ceil(np.sqrt(60.0 / t))) + 3
    nn = np.arange(nmax + 1)
    lam = nn * (nn + 2)
    dg = (nn + 1.0) ** 2
    return float(np.sum(dg * np.exp(-t * lam)))


tt = np.array([0.05, 0.04, 0.03, 0.025, 0.02])
y = np.array([heat_trace(t) * t ** 1.5 for t in tt])
sq = np.sqrt(tt)
# y = a0 + b t^{1/2} + c t : linear system (small-t window keeps the
# neglected a3 t^{3/2} term below tolerance)
Amat = np.vstack([np.ones_like(tt), sq, tt]).T
sol, *_ = np.linalg.lstsq(Amat, y, rcond=None)
a0 = sol[0]
target = np.sqrt(np.pi) / 4.0
resid = float(np.max(np.abs(Amat @ sol - y)))
print(f"      t-grid extrapolated a0 = {a0:.6f}   closed form sqrt(pi)/4 "
      f"= {target:.6f}   max residual {resid:.1e}")
check("C1 heat-trace a0 = sqrt(pi)/4", abs(a0 - target) < 5e-3,
      f"dev {abs(a0 - target) / target:.2e}")

# induced coefficient table -------------------------------------------
print()
print("      induced coefficient c(Lambda) = M(Lambda) - 1:")
for K in (2, 5, 10, 20, 50, 100):
    Mc = M_count(float(K))
    weyl = (K ** 2) ** 1.5 / 3.0
    print(f"      K={K:5.0f}  Lambda={K*K:9.0f}  M={Mc:12d}  "
          f"M-1={Mc-1:12d}  Weyl L^1.5/3={weyl:12.0f}  "
          f"ratio={(Mc - 1) / weyl:6.4f}")
print("      -> c ~ Lambda^{3/2}/3: same growth class as the a0 pole")
print("         (t^-3/2). The induced term carries the standard MP pole")
print("         structure; renormalization proceeds as in Sakharov")

# =====================================================================
print()
print("=" * 72)
print("BLOCK D -- physical saturation scale (INFORMATIONAL, flagged)")
print("=" * 72)

# natural units G=c=hbar=1; leaf radius R (Planck units), volume 2 pi^2 R^3
# one quantum per mode: h_q(w)^2 = 32 pi / (V w)  (Isaacson inverted)
# ceiling: sum over occupied modes of h_q^2 = 1
# modes: omega_n = sqrt(n(n+2))/R, degeneracy (n+1)^2, n>=1 (n=0 is the
# constant displacement = gauge, not a corrugation mode)
for R in (1.0, 10.0, 100.0):
    acc = 0.0
    kstar = 0.0
    n = 0
    while acc < 1.0:
        n += 1
        w = np.sqrt(n * (n + 2)) / R
        d = (n + 1) ** 2
        acc += 32.0 * np.pi / ((2 * np.pi ** 2) * R ** 3 * w) * d
        kstar = np.sqrt(n * (n + 2)) / R
    print(f"      R = {R:8.1f}: crossing at physical wavenumber "
          f"kappa* = {kstar:.4f} (Planck^-1 units); "
          f"lambda_min = {2 * np.pi / kstar:.3f}")
print("      analytic large-R limit: n* ~ R sqrt(pi/8) ->")
print(f"      kappa* -> sqrt(pi/8) = {np.sqrt(np.pi / 8):.4f} independent"
      " of leaf size R")
print("      READING: the causal ceiling binds at PLANCKIAN wavenumbers")
print("      regardless of leaf size -- per-mode strain falls as V^(-1/2)")
print("      while the mode density rises as V. The induced coefficient's")
print("      divergence is physically cut by Condition 18.1 at kappa ~")
print("      l_P^(-1). (Estimate only: one-quantum occupation is a proxy;")
print("      conventions factor-of-few.)")

# =====================================================================
print()
print("=" * 72)
print("SUMMARY")
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
print("""
CONTINUUM STRUCTURE OF THE INDUCED TERM (scalar-toy level):

  c(Lambda) = M(Lambda) - 1  ~  Lambda^{3/2}/3 + O(Lambda),
  verified against exact closed-form counting and against the
  heat-kernel pole a0 = sqrt(pi)/4 (same growth class, t^{-3/2}).

  Under reading (ii) -- canonical E^4 measure kept -- the induced
  weight exp[c(Lambda) ln det(stretch)] carries a Lambda^(3/2)-growing
  coefficient: the UV behaviour is the standard Sakharov/Polyakov
  class, renormalizable by the standard moves, with the causal
  ceiling (Condition 18.1) available as the physical regulator --
  see Block D: the ceiling binds at kappa* -> sqrt(pi/8) ~ 0.63/l_P,
  INDEPENDENT of leaf size (per-mode strain falls as V^(-1/2) while
  mode density rises as V).

  Corpus echoes: findings-doc 3.3 (a2 UV-domination: "needs a cutoff"),
  deep-explore 4.7 (Sakharov resonance). Both are now grounded: the
  cutoff is not ad hoc, it is the embedding filter's own wall.

  QUEUED (in dependency order):
    1. Tensor completion: induced term on the stretch TENSOR with
       rotation covariance (where reading (ii) lives or dies).
    2. Exact-pointwise realizer fiber (branch/sign freedom).
    3. Renormalization bookkeeping: which measured constants absorb
       the divergent coefficient (sigma? G?) -- kill-condition audit
       required before any claim touches w = -1.
""")

sys.exit(1 if FAILURES else 0)
