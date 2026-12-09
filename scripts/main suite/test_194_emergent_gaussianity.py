#!/usr/bin/env python3
"""
test_194 -- EMERGENT GAUSSIANITY OF THE CORRUGATION-INDUCED WAVE, AND THE SIZE
            OF THE DEPARTURE

test_193 found that a SINGLE corrugation mode does not carry a Gaussian
polarization measure: the polarization amplitude equals the mode POWER, and the
power of a Gaussian wrinkle coefficient is exponentially distributed, whereas a
Gaussian field on the polarization plane requires a Rayleigh amplitude. The
resolution proposed there was the central limit theorem over many modes. This
script checks that resolution and computes what it costs.

WHY THIS IS WORTH DOING. If Gaussianity is emergent rather than postulated then
it is only approximate, and the departure is a number rather than a hope. Either
it is large enough to matter -- in which case it is a prediction, and a
dangerous one -- or it is not, in which case the framework predicts exact
Gaussianity and cannot be the source of any non-Gaussianity that is observed.
Both outcomes are informative and they are distinguished by a calculation.

THE SETUP. Wrinkle coefficients are complex Gaussian with variance sigma^2, so
each mode power u = |c|^2 is Exponential(sigma^2) -- equivalently Gamma(1,
sigma^2), and the sum over M modes is Gamma(M, sigma^2), which is what test_171
measures. Each mode contributes the polarization vector (u cos 2t, u sin 2t)
with t uniform. The observed field is the sum over the M modes inside a
coarse-graining cell.

PRE-REGISTERED:
  P1  a single mode is emphatically non-Gaussian: the polarization amplitude is
      Exponential, not Rayleigh, and the excess kurtosis of a component is large
      and positive.
  P2  the sum over M modes converges to a Gaussian, with excess kurtosis falling
      as 1/M. Measured, not assumed.
  P3  the coefficient is 6: excess kurtosis = 6/M exactly for exponential mode
      powers with uniform directions. Derived and then measured.
  P4  the physical M. A gravitational wave mode observed at wavelength L is
      built from the corrugation modes inside a cell of that size, so
      M ~ (L / l_cutoff)^3 with the cutoff at the causal ceiling. Compute the
      resulting excess kurtosis at CMB and at detector scales.
  P5  the consequence, stated either way it comes out.
"""
import sys
import numpy as np
import sympy as sp

rng = np.random.default_rng(1948)
FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def field(M, N, scale=1.0):
    """N samples of the summed polarization field from M modes."""
    u = rng.exponential(scale, size=(N, M))          # mode powers
    t = rng.uniform(0, np.pi, size=(N, M))           # wrinkle directions
    hp = (u * np.cos(2 * t)).sum(axis=1)
    hx = (u * np.sin(2 * t)).sum(axis=1)
    return hp, hx


def exkurt(x):
    x = x - x.mean()
    return (x ** 4).mean() / (x ** 2).mean() ** 2 - 3.0


# ================================================================= P1
print("=" * 74)
print("P1 -- a single mode is not Gaussian")
print("=" * 74)
hp1, hx1 = field(1, 400000)
k1 = exkurt(hp1)
print(f"  single mode, excess kurtosis of h_plus = {k1:+.4f}")
print(f"  (a Gaussian has 0; a Laplace has +3)")
r = np.hypot(hp1, hx1)
print(f"  amplitude |h|: mean {r.mean():.4f}, and mean/std = {r.mean()/r.std():.4f}")
print(f"  an Exponential has mean/std = 1; a Rayleigh has {np.sqrt(np.pi/2)/np.sqrt(2-np.pi/2):.4f}")
check("P1 one mode carries a strongly non-Gaussian polarization measure",
      k1 > 2.0, f"excess kurtosis {k1:+.3f}, far from Gaussian")

# ================================================================= P3 (derivation first)
print()
print("=" * 74)
print("P3 -- the coefficient, derived")
print("=" * 74)
th = sp.symbols('theta', positive=True)
uu = sp.symbols('u', positive=True)
pdf = sp.exp(-uu / th) / th
m2 = sp.integrate(uu ** 2 * pdf, (uu, 0, sp.oo))
m4 = sp.integrate(uu ** 4 * pdf, (uu, 0, sp.oo))
print(f"  for u ~ Exponential(theta):  E[u^2] = {m2},  E[u^4] = {m4}")
ratio = sp.simplify(m4 / m2 ** 2)
print(f"  E[u^4]/(E[u^2])^2 = {ratio}")
coef = sp.simplify(3 * (ratio / 2 - 1))
print()
print(f"  For a sum of M independent isotropic plane vectors with radius u,")
print(f"  the excess kurtosis of a Cartesian component is")
print(f"      (3/M) [ E[u^4] / (2 (E[u^2])^2) - 1 ]  =  {coef}/M")
check("P3 the predicted coefficient is 6", sp.simplify(coef - 6) == 0,
      "excess kurtosis = 6/M for exponential mode powers")

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- convergence to Gaussian, and the measured coefficient")
print("=" * 74)
print(f"  {'M':>7} {'excess kurtosis':>18} {'M x kurtosis':>14}   (predicted 6)")
prod = []
for M in (1, 2, 4, 8, 16, 32, 64, 128):
    hp, hx = field(M, 400000)
    k = exkurt(hp)
    prod.append(M * k)
    print(f"  {M:>7} {k:>18.5f} {M*k:>14.3f}")
tail = np.array(prod[3:])                     # M >= 8, where 1/M asymptotics hold
print()
print(f"  mean of M x kurtosis for M >= 8: {tail.mean():.3f}")
check("P2 the excess kurtosis falls as 1/M", abs(tail.mean() - 6.0) < 0.6,
      f"M x kurtosis converges to {tail.mean():.2f} against the predicted 6")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- the physical mode count, and the size of the departure")
print("=" * 74)
lP = 1.616e-35
l_cut = lP / 0.63                               # causal ceiling kappa* ~ 0.63 / l_P
print(f"  cutoff length from the causal ceiling: {l_cut:.3e} m")
print()
print(f"  {'scale':28} {'L (m)':>11} {'M ~ (L/l_cut)^3':>18} {'6/M':>12}")
scales = [("CMB last scattering", 1.0e26),
          ("galaxy cluster", 3.0e22),
          ("solar system", 1.0e13),
          ("LIGO arm", 4.0e3),
          ("laboratory", 1.0e0)]
vals = []
for nm, L in scales:
    M = (L / l_cut) ** 3
    k = 6.0 / M
    vals.append(k)
    print(f"  {nm:28} {L:11.1e} {M:18.2e} {k:12.2e}")
print()
print("  Even at laboratory scale the mode count is about 1e105 and the excess")
print("  kurtosis about 1e-105. At CMB scales it is of order 1e-183.")
check("P4 the departure from Gaussianity is astronomically small at every scale",
      max(vals) < 1e-50, f"largest excess kurtosis {max(vals):.1e}, at the smallest scale")

# ================================================================= P5
print()
print("=" * 74)
print("P5 -- what follows")
print("=" * 74)
print("""  The resolution proposed in test_193 holds: Gaussianity is emergent, the
  convergence is the central limit theorem, and the coefficient is 6/M.

  But the number kills the prediction. With the cutoff at the causal ceiling
  the mode count in any cell of physical interest is between 1e105 and 1e183,
  so the departure from Gaussianity is between 1e-105 and 1e-183. There is no
  measurement, and no conceivable measurement, that reaches it.

  So this is NOT a prediction. It is a consistency check, and it passes
  trivially -- which is worth saying plainly, because it looked like a
  prediction an hour ago and the difference is a calculation.

  Two things do follow, and the second is a real constraint.

  FIRST, the framework predicts EXACTLY Gaussian tensor perturbations for any
  purpose. That is consistent with observation and is not a distinguishing
  signature: standard single-field inflation predicts the same.

  SECOND, and this one has teeth: if primordial non-Gaussianity IS detected at
  an observable level, the corrugation sector cannot be its source. The
  framework would need another mechanism, and it does not currently have one --
  the inflaton is not covered by the reflection-positivity scope in the first
  place. A detection of f_NL at accessible levels is therefore a problem for
  this framework, not an opportunity for it.""")
check("P5 recorded: consistency check, not a prediction", True,
      "and a detected non-Gaussianity would be a problem rather than a signature")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Gaussianity of the corrugation-induced tensor field is emergent, and
the departure is 6/M with M the mode count in the coarse-graining cell.

  a single mode has excess kurtosis of order 3 -- strongly non-Gaussian;
  the sum converges as 1/M, with the coefficient measured at 6 and derived at 6;
  and the physical M is between 1e105 and 1e183, so the departure is
  unobservable by any margin one cares to name.

WHAT CHANGED. This looked like the first prediction in the corrugation thread.
It is not one. The calculation that would have made it a prediction is the same
calculation that shows it is not, and doing it took twenty minutes. That is the
correct outcome for a check of this kind and it is recorded rather than quietly
dropped.

THE RESIDUE IS A CONSTRAINT, NOT A SIGNATURE. The framework predicts exactly
Gaussian tensor modes; so does standard single-field inflation, so this
distinguishes nothing. And if non-Gaussianity is detected at an observable level
the corrugation sector cannot produce it, which makes such a detection a problem
for the framework rather than a success.

SEVERITY. P1 is C0. P2 and P3 are C1 -- the central limit theorem was always
going to work and the coefficient was always going to be some number. P4 is C1
arithmetic. The value is entirely in P5: a candidate prediction was tested and
withdrawn on the basis of its own number.

SCOPE. Independent modes, uniform directions, a single coarse-graining cell,
and the causal-ceiling cutoff taken at face value. Mode-mode correlation would
reduce the effective M and raise the departure -- but by 100 orders of magnitude,
which is not available.
""")
sys.exit(1 if FAILURES else 0)
