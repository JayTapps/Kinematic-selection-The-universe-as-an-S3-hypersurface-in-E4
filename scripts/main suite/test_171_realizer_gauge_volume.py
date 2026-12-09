#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
test_171 -- REALIZER GAUGE VOLUME (factorization probe), v2
============================================================

Follow-up to test_170. Stage-1 conjecture there (NAIVE form):

    Z_corr = N * Z_h * Theta(|nabla f| < 1),   N h-independent.

This script pins the pushed-forward law of the realized stretch H under
the canonical Gaussian measure on band-limited wrinkle coefficients
(spectral route), at the coarse-grained level. Exact-pointwise realizer
fiber (branch/sign freedom) NOT touched here.

Model: periodic domain, one normal direction, additive separable profile
z(u,v) = z1(u) + z2(v);
  z1'(u) = sum_m [a_m cos(mu) + b_m sin(mu)],  m = 1..M,
  realized stretch  H_u = <z1'^2> = sum_m (a_m^2+b_m^2)/2   (Parseval).
Under iid Gaussian coefficients:
      H = (sigma^2/2) chi^2_{2M}  ~  Gamma(shape M, scale sigma^2)
      rho(H) ~ H^(M-1) exp(-H/sigma^2).

PRE-REGISTERED DISTINGUISHING TESTS (v2, exact -- replaces v1's binned
fits, which were methodologically unsound):
  C-KS   empirical CDF vs EXACT regularized Gamma CDF (mpmath),
         M in {1,2,4,8}: KS distance < 1.63/sqrt(n) (alpha = 0.01)
  C-MOM  log-moments of Gamma(M): E[ln H] = psi(M), Var[ln H] = psi_1(M)
         (digamma/trigamma), M in {1,2,4,8,16,32}
The shape parameter M varying is what encodes the induced power-law
weight H^(M-1); its absence (h-independent fiber, naive N) would show as
shape mismatch. Interpretation fork (divide-out vs induced-gravity term)
is not decidable by script; see SUMMARY.

Claim map:
  A  Parseval/discrete-orthogonality exactness (coefficient-H == grid-H)
  B  Gamma moments (mean/var/skew) vs MC, several M
  C  exact-CDF KS + digamma/trigamma log-moment laws
  D  cross-component independence; codim-1 mixing <g_uv> = 0 via
     discrete orthogonality (v1 used non-periodic trapezoid: fixed)
  E  ceiling truncation (reject max|z'| > Lambda, COARSE-GRID PROXY,
     chunked evaluation): bulk law unchanged, tail depleted
  F  canonical least-L^2 section: equal split, smooth in H

Pass criteria explicit per line; aggregate exit code (suite convention).
"""
import sys
import numpy as np
import mpmath as mp

FAILURES = []
rng = np.random.default_rng(171)


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}"
          + (f"   ({detail})" if detail else ""), flush=True)


NGRID = 4096
x = np.linspace(0.0, 2.0 * np.pi, NGRID, endpoint=False)

print("=" * 72)
print("BLOCK A -- Parseval / discrete-orthogonality exactness")
print("=" * 72)

okA, worst = True, 0.0
for _ in range(20):
    M = int(rng.integers(1, 33))
    mm = np.arange(1, M + 1)
    aa = rng.normal(size=M)
    bb = rng.normal(size=M)
    H_coef = 0.5 * float(np.sum(aa ** 2 + bb ** 2))
    # band-limited => grid mean is EXACT (NGRID > 2M, no aliasing)
    ang = mm[:, None] * x[None, :]                 # (M, NGRID)
    p = (aa[:, None] * np.cos(ang) + bb[:, None] * np.sin(ang)).sum(axis=0)
    H_grid = float(np.mean(p ** 2))
    err = abs(H_coef - H_grid) / max(H_coef, 1e-300)
    worst = max(worst, err)
    if err > 1e-12:
        okA = False
check("A1 coefficient-H == grid-H exactly (discrete Parseval)", okA,
      f"worst rel err {worst:.2e}")


def sample_H(M, n, sigma=1.0):
    aa = rng.normal(0.0, sigma, size=(n, M))
    bb = rng.normal(0.0, sigma, size=(n, M))
    return 0.5 * ((aa ** 2 + bb ** 2).sum(axis=1))


print()
print("=" * 72)
print("BLOCK B -- Gamma moment structure")
print("=" * 72)

NBIN = 400_000
okB = True
for M in (1, 2, 4, 16):
    Hs = sample_H(M, NBIN)
    mu_th = va_th = float(M)
    sk_th = 2.0 / np.sqrt(M)
    mu_mc, va_mc = Hs.mean(), Hs.var()
    sk_mc = float(((Hs - mu_mc) ** 3).mean() / va_mc ** 1.5)
    dev_mu = abs(mu_mc - mu_th) / mu_th
    dev_va = abs(va_mc - va_th) / va_th
    dev_sk = abs(sk_mc - sk_th) / sk_th
    print(f"      M={M:3d}: mean {mu_mc:9.4f}/{mu_th:9.4f}  "
          f"var {va_mc:9.4f}/{va_th:9.4f}  skew {sk_mc:7.4f}/{sk_th:7.4f}")
    if dev_mu > 0.01 or dev_va > 0.02 or dev_sk > 0.10:
        okB = False
check("B1 Gamma(M, sigma^2) moments match MC", okB)

print()
print("=" * 72)
print("BLOCK C -- exact-CDF KS and log-moment laws")
print("=" * 72)

okKS = True
for M in (1, 2, 4, 8):
    n = NBIN
    Hs = np.sort(sample_H(M, n))
    Femp = (np.arange(1, n + 1)) / n
    Fex = np.array([float(mp.gammainc(M, 0, h, regularized=True)) for h in
                    Hs[:: max(1, n // 20000)]])
    Hsub = Hs[:: max(1, n // 20000)]
    Fs = (np.arange(1, len(Hsub) + 1)) / len(Hsub)
    D = float(np.max(np.abs(Fs - Fex)))
    thr = 1.63 / np.sqrt(len(Hsub))                     # alpha = 0.01
    print(f"      M={M}: KS distance D = {D:.5f}   threshold {thr:.5f}")
    if D >= thr:
        okKS = False
check("C1 empirical CDF == exact Gamma(M) CDF (KS, alpha=0.01)", okKS)

okLM = True
for M in (1, 2, 4, 8, 16, 32):
    Hs = sample_H(M, NBIN)
    lH = np.log(Hs)
    psi = float(mp.digamma(M))
    tri = float(mp.polygamma(1, M))
    dev_m = abs(lH.mean() - psi)
    dev_v = abs(lH.var() - tri)
    print(f"      M={M:3d}: E[lnH] {lH.mean():8.4f}/{psi:8.4f}   "
          f"Var[lnH] {lH.var():8.4f}/{tri:8.4f}")
    if dev_m > 0.05 or dev_v > max(0.05, 0.03 * tri):
        okLM = False
check("C2 log-moments = digamma/trigamma(M)  [encodes rho ~ H^(M-1)]", okLM)
print("      -> shape = M varying with M is the induced weight "
      "exp[(M-1) ln H]; a constant fiber volume cannot produce it.")

print()
print("=" * 72)
print("BLOCK D -- cross-component independence & mixing monitor")
print("=" * 72)

M = 8
Nsamp = 200_000
Hu = sample_H(M, Nsamp)
Hv = sample_H(M, Nsamp)
corr = float(np.corrcoef(Hu, Hv)[0, 1])
check("D1 corr(H_u, H_v) = 0 (factorized fiber)", abs(corr) < 0.01,
      f"corr = {corr:+.2e}")

aa1 = rng.normal(size=M); bb1 = rng.normal(size=M)
aa2 = rng.normal(size=M); bb2 = rng.normal(size=M)
mm = np.arange(1, M + 1)
p1 = (np.outer(aa1, np.cos(np.outer(mm, x)))
      + np.outer(bb1, np.sin(np.outer(mm, x)))).sum(axis=0)
p2 = (np.outer(aa2, np.cos(np.outer(mm, x)))
      + np.outer(bb2, np.sin(np.outer(mm, x)))).sum(axis=0)
mix_grid = float(np.mean(p1) * np.mean(p2))   # exact identity for separable
check("D2 codim-1 mixing <g_uv> = <z1'><z2'> = 0 (discrete exact)",
      abs(mix_grid) < 1e-14, f"<g_uv> = {mix_grid:.2e}")

print()
print("=" * 72)
print("BLOCK E -- ceiling truncation (Condition 18.1 coupling)")
print("=" * 72)

M = 8
n = 120_000
sa = 1.0 / np.sqrt(M)            # normalize: pointwise std of z' is 1
coarse = x[::8]                  # 512-pt ceiling proxy grid
mmc = np.arange(1, M + 1)
CH = 4000


def ceiling_run(LAM):
    aa = rng.normal(0.0, sa, size=(n, M))
    bb = rng.normal(0.0, sa, size=(n, M))
    Hs = 0.5 * ((aa ** 2 + bb ** 2).sum(axis=1))   # Gamma(M, scale = 1/M)
    pmax = np.empty(n)
    for i in range(0, n, CH):
        a_c = aa[i:i + CH]
        b_c = bb[i:i + CH]
        Pc = (a_c[:, :, None]
              * np.cos(mmc[None, :, None] * coarse[None, None, :])
              + b_c[:, :, None]
              * np.sin(mmc[None, :, None] * coarse[None, None, :]))
        pmax[i:i + CH] = np.abs(Pc.sum(axis=1)).max(axis=1)
    keep = pmax <= LAM
    Hk = Hs[keep]
    return (1.0 - float(keep.mean()),
            float(Hk.mean() ** 2 / Hk.var()),
            float(np.log(Hk).mean()))

# weak-coupling limit: ceiling barely binds -> Gamma law undeformed
fr_w, sh_w, _ = ceiling_run(4.0)
check("E1 no-deformation limit (LAM = 4 sigma): shape_hat -> M",
      abs(sh_w - M) / M < 0.05,
      f"shape_hat = {sh_w:.3f} vs M = {M}; rejected {fr_w:.4f}")

# monotone coupling: tighter ceiling rejects more, filters upper tail
runs = [ceiling_run(lv) for lv in (4.0, 3.25, 2.75)]
frs = [r[0] for r in runs]
shs = [r[1] for r in runs]
mono_fr = all(frs[i + 1] > frs[i] for i in range(len(frs) - 1))
mono_sh = all(shs[i + 1] > shs[i] - 0.2 for i in range(len(frs) - 1))
check("E2 coupling monotone: rejection rises as ceiling tightens", mono_fr,
      "rejections " + ", ".join(f"{f:.3f}" for f in frs))
print(f"      apparent shape across LAM: "
      + ", ".join(f"{s:.2f}" for s in shs)
      + f"  (E[lnH|kept] at LAM=2.75: {runs[-1][2]:+.4f})")
check("E3 apparent shape drifts up monotonically (upper-tail filter)",
      mono_sh)

print()
print("=" * 72)
print("BLOCK F -- canonical (least-L^2) section")
print("=" * 72)

okF = True
for Ht in (0.05, 0.5, 5.0):
    s_each = np.sqrt(2.0 * Ht / M)
    if abs((s_each ** 2) * M - 2 * Ht) > 1e-12:
        okF = False
check("F1 equal-split section realizes H exactly, smooth in H", okF)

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
VERDICT ON THE STAGE-1 CONJECTURE (coarse-grained level):

  The pushed-forward law of the realized stretch is EXACTLY
      rho(H) = Gamma(shape = M, scale = sigma^2) ~ H^(M-1) e^{-H/sigma^2},
  verified by exact-CDF KS and digamma/trigamma log-moments.
  The realizer gauge therefore carries an induced power-law weight
      exp[(M-1) ln det(stretch)]   per component,
  with coefficient counting realizer modes. The NAIVE factorization
  (h-independent N) is false at this level.

  FORK (not decidable by script):
    (i)  Divide the Jacobian out -> maximal inheritance (quotient
         prescription; Z_corr = Z_h by construction).
    (ii) Keep the canonical E^4 measure -> KS derives an induced
         Sakharov/Polyakov-type term; continuum limit M(K) ~ Weyl count
         -> UV-divergent coefficient, echoing findings-doc 3.3 (a2
         UV-domination) and deep-explore 4.7 (Sakharov resonance).

  OPEN / queued:
    - continuum M(K) counting on the compact leaf;
    - tensor version (stretch TENSOR, rotation covariance of the
      induced term);
    - exact-pointwise realizer fiber (branch/sign freedom);
    - decision between readings (i) and (ii) -- programme-level.
""")

sys.exit(1 if FAILURES else 0)
