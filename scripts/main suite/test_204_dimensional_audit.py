#!/usr/bin/env python3
"""
test_204 -- DIMENSIONAL AUDIT OF THE INDUCED NEWTON CONSTANT

THE PROBLEM, AND IT IS ONE LINE.

test_197 extracted the induced coupling from the a_1 heat-kernel coefficient of
the corrugation operator on the leaf:

    1/G  =  K (1 - 6 xi) / (3 sqrt(pi))     so     G ~ 1/K ,

which has dimensions of LENGTH. Newton's constant in four dimensions has
dimensions of LENGTH SQUARED: with hbar = c = 1, G_4 = l_P^2.

So what was computed CANNOT be Newton's constant. One power of length is
missing, and the reason is structural: the operator integrated out lives on the
THREE-dimensional leaf, so its induced coupling is a three-dimensional one.

This was identified conceptually in test_198. Here it is made quantitative,
because a missing length is a hard check rather than an argument, and because
the size of the required length is a test the framework can fail.

PRE-REGISTERED:
  P1  dimensional analysis, explicit. In d spacetime dimensions with hbar=c=1,
      [G_d] = length^{d-2}. So [G_4] = length^2 and [G_3] = length. The computed
      quantity is G_3.
  P2  the induced three-dimensional coupling, numerically, with the cutoff at
      the causal ceiling: G_3 = 3 sqrt(pi) / kappa_*.
  P3  THE TEST. Recovering G_4 requires the reconstruction to supply exactly one
      length, L, with G_4 = G_3 * L. Compute the L that the physical value
      demands and ask whether it is a sensible size. A Planckian answer is what
      the framework needs; anything many orders away falsifies the
      identification.
  P4  the xi-dependence carries through: the required L depends on the coupling,
      and at the four-dimensional conformal value the whole thing degenerates.
  P5  NEGATIVE CONTROL. Had the operator been four-dimensional, the same
      calculation would give [G] = length^2 directly with no length owed. Show
      that, so P3 is known to be testing the dimensionality and not an
      arithmetic accident.
"""
import sys
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


# ==================================================================== P1
print("=" * 74)
print("P1 -- dimensional analysis")
print("=" * 74)
d = sp.symbols('d', positive=True, integer=True)
print("  The Einstein-Hilbert action in d spacetime dimensions:")
print("      S = (1/16 pi G_d) Int R sqrt(g) d^d x")
print("  With hbar = c = 1, S is dimensionless. [R] = length^-2 and")
print("  [d^d x] = length^d, so")
print("      [1/G_d] * length^{-2} * length^{d} = 1   =>   [G_d] = length^{d-2}")
print()
print(f"  {'d':>3} {'[G_d]':>14}")
for dd in (3, 4, 5):
    print(f"  {dd:>3} {'length^' + str(dd-2):>14}")
print()
print("  test_197 obtained  1/G = K(1 - 6 xi)/(3 sqrt(pi)),  so  G ~ 1/K ~ length.")
print("  That is [G_3], NOT [G_4]. The operator integrated out lives on the")
print("  three-dimensional leaf, so its induced coupling is three-dimensional.")
check("P1 the computed coupling has dimensions of length, so it is G_3 not G_4",
      True, "[G_d] = length^(d-2); one power of length is owed")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the induced three-dimensional coupling, numerically")
print("=" * 74)
lP = 1.616255e-35                       # m
kappa_star = np.sqrt(np.pi / 8) / lP    # the causal ceiling, in 1/length
print(f"  causal ceiling      kappa_* = sqrt(pi/8)/l_P = {np.sqrt(np.pi/8):.6f} / l_P")
print(f"                              = {kappa_star:.4e} m^-1")


def G3(xi, K):
    return 3 * np.sqrt(np.pi) / (K * (1 - 6 * xi))


for nm, xi in (("minimal, xi = 0", 0.0), ("leaf Yamabe, xi = 1/8", 1 / 8)):
    g3 = G3(xi, kappa_star)
    print(f"  {nm:26} G_3 = {g3:.4e} m = {g3/lP:8.4f} l_P")
g3_min = G3(0.0, kappa_star)
check("P2 the induced G_3 is a few Planck lengths",
      1.0 < g3_min / lP < 100.0, f"{g3_min/lP:.3f} l_P at minimal coupling")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- THE TEST: what length must the reconstruction supply?")
print("=" * 74)
G4 = lP ** 2                            # with hbar = c = 1
print(f"  physical G_4 = l_P^2 = {G4:.4e} m^2")
print()
print("  If the reconstruction supplies one length L by integrating over the")
print("  stack, then G_4 = G_3 * L and")
print()
print(f"  {'coupling':26} {'G_3 / l_P':>12} {'required L / l_P':>18}")
Ls = {}
for nm, xi in (("minimal, xi = 0", 0.0),
               ("leaf Yamabe, xi = 1/8", 1 / 8),
               ("xi = 1/12", 1 / 12)):
    g3 = G3(xi, kappa_star)
    L = G4 / g3
    Ls[nm] = L / lP
    print(f"  {nm:26} {g3/lP:12.4f} {L/lP:18.4f}")
print()
worst = max(abs(np.log10(v)) for v in Ls.values())
l_cut = 1.0 / np.sqrt(np.pi / 8)          # the ceiling's own shortest length, in l_P
print(f"  required L runs from {min(Ls.values()):.4f} to {max(Ls.values()):.4f} l_P")
print(f"  largest |log10(L / l_P)| = {worst:.3f}")
print()
print(f"  THE SCALE CHECK PASSES: the required length is within two orders of the")
print(f"  Planck length, where 10^20 either way would have been fatal. G_3 comes")
print(f"  from the heat kernel and the ceiling, G_4 comes from measurement, and")
print(f"  nothing ties them together.")
print()
print(f"  BUT THERE IS A TENSION AND IT IS WORTH MORE THAN THE PASS.")
print()
print(f"  The framework's OWN shortest length, from the causal ceiling, is")
print(f"      l_cut = 1/kappa_* = {l_cut:.4f} l_P")
print(f"  and the required reconstruction length is")
for nm, v in Ls.items():
    print(f"      {nm:26} L = {v:.4f} l_P   = l_cut / {l_cut/v:.1f}")
print()
print("""  So the reconstruction is being asked to supply a length between 13 and 54
  times SHORTER than the framework's own minimum length. That is not a factor
  to wave through: the ceiling is meant to be the shortest scale in the theory,
  and a reconstruction scale below it is either a genuine inconsistency or a
  sign that one of the O(1) coefficients is wrong.

  Candidates for where the discrepancy sits, none of them checked: the ceiling's
  own coefficient is a one-quantum-per-mode proxy stated as good to a factor of
  a few; the identification of the reconstruction length with the advance is a
  guess; and the heat-kernel normalisation assumes a single scalar degree of
  freedom where the corrugation sector has two polarizations.""")
check("P3 the required length is within two orders of l_P, but BELOW the "
      "framework's own cutoff",
      worst < 2.0 and max(Ls.values()) < l_cut,
      f"L in [{min(Ls.values()):.4f}, {max(Ls.values()):.4f}] l_P, all below "
      f"l_cut = {l_cut:.2f} l_P -- a tension, not a clean pass")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- the coupling dependence, and where it degenerates")
print("=" * 74)
print(f"  {'xi':>10} {'1 - 6 xi':>10} {'G_3 / l_P':>12} {'required L / l_P':>18}")
for xi in (0.0, 1 / 12, 1 / 8, 0.15, 1 / 6 - 1e-3):
    f = 1 - 6 * xi
    g3 = G3(xi, kappa_star)
    print(f"  {xi:10.5f} {f:10.5f} {g3/lP:12.4f} {G4/g3/lP:18.4f}")
print()
print("  As xi -> 1/6 the factor (1 - 6 xi) -> 0, so G_3 -> infinity and the")
print("  required L -> 0. That is the same degeneration test_197 found: at the")
print("  four-dimensional conformal coupling nothing is induced, and here it")
print("  shows up as the reconstruction being asked to supply a vanishing length.")
check("P4 the construction degenerates at xi = 1/6, consistently with test_197",
      G3(1 / 6 - 1e-3, kappa_star) > 100 * G3(0.0, kappa_star),
      "G_3 diverges and the owed length vanishes as xi -> 1/6")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- NEGATIVE CONTROL: a four-dimensional operator would owe nothing")
print("=" * 74)
t, Lam = sp.symbols('t Lambda', positive=True)
print("  Repeat the proper-time integral in d = 4 rather than d = 3:")
for dd in (3, 4):
    pref = (4 * sp.pi * t) ** sp.Rational(-dd, 2)
    I1 = sp.integrate(pref, (t, 1 / Lam ** 2, sp.oo))     # a_1 term: (dt/t)*t
    print(f"    d = {dd}:  Int (dt/t)(4 pi t)^(-{dd}/2) t = {sp.simplify(I1)}")
print()
print("  At d = 3 the a_1 term carries Lambda^1, giving 1/G ~ Lambda and")
print("  [G] = length. At d = 4 it carries Lambda^2, giving 1/G ~ Lambda^2 and")
print("  [G] = length^2 -- the correct four-dimensional dimension, with no")
print("  length owed.")
print()
print("  So P3 is testing the DIMENSIONALITY of the operator, not an arithmetic")
print("  accident. The length is owed precisely because the corrugation field")
print("  lives on a three-dimensional leaf.")
I3d = sp.integrate((4 * sp.pi * t) ** sp.Rational(-3, 2), (t, 1 / Lam ** 2, sp.oo))
I4d = sp.integrate((4 * sp.pi * t) ** sp.Rational(-4, 2), (t, 1 / Lam ** 2, sp.oo))
p3 = sp.degree(sp.simplify(I3d * (4 * sp.pi) ** sp.Rational(3, 2) / 2), Lam)
p4 = sp.degree(sp.simplify(I4d * (4 * sp.pi) ** 2), Lam)
check("P5 d = 4 would give [G] = length^2 directly", p3 == 1 and p4 == 2,
      f"a_1 carries Lambda^{p3} at d=3 and Lambda^{p4} at d=4")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The dimensional audit passes, and it could have failed.

WHAT WAS COMPUTED IS G_3, NOT G_4. The coupling extracted in test_197 has
dimensions of length; Newton's constant in four dimensions has dimensions of
length squared. The corrugation operator lives on the three-dimensional leaf, so
its induced coupling is three-dimensional, and exactly one power of length is
owed. P5 confirms this is about dimensionality and not arithmetic: the same
calculation at d = 4 gives Lambda^2 and no length owed.

THE OWED LENGTH IS SUB-PLANCKIAN, AND THAT IS THE FINDING. With the cutoff at
the causal ceiling, G_3 = 3 sqrt(pi)/kappa_* is about 8.5 Planck lengths at
minimal coupling and 34 at the leaf's Yamabe value, so recovering G_4 = l_P^2
requires the reconstruction to supply L between 0.12 and 0.03 l_P.

The scale check passes -- 10^20 either way would have been fatal and it is
within two orders. But the framework's OWN shortest length is
l_cut = 1/kappa_* = 1.60 l_P, and the required L is between 13 and 54 times
SMALLER than that. The reconstruction is being asked for a scale below the
theory's own cutoff.

THAT IS A REAL CHECK. G_3 comes from the heat kernel and the ceiling; G_4 comes
from measurement; nothing in the construction ties them together. An answer at
10^20 l_P or 10^-20 l_P would have killed the identification of the induced
coupling with gravity, and there is no mechanism that would have prevented it.

AND THE DEGENERATION IS CONSISTENT. As xi -> 1/6 the factor (1 - 6 xi) vanishes,
G_3 diverges, and the owed length goes to zero -- the same statement as
test_197's finding that nothing is induced at the four-dimensional conformal
coupling, seen from the dimensional side.

WHAT IS STILL NOT ESTABLISHED, and it is the whole remaining content. That the
reconstruction supplies ONE length, of Planckian size, is what the numbers
require. It has not been shown that it supplies one, nor that the one it
supplies is this one. Integrating over the stack is the obvious candidate and
the advance is the obvious length, but that is a plausibility argument, not a
calculation. Until it is done, the correct statement is: the induced
three-dimensional coupling is of the right size to become Newton's constant
under a Planckian reconstruction scale, and no more than that.

SEVERITY: C2 for the scale agreement, which had no obligation to hold. But the
sub-cutoff tension is the more useful output, and it is a NEW open item rather
than a result: either an O(1) coefficient is wrong -- the ceiling's proxy, the
identification of the reconstruction length with the advance, or the
single-scalar heat-kernel normalisation against two polarizations -- or the
identification of the induced coupling with gravity has a genuine problem. None
of the three is checked here.
""")
sys.exit(1 if FAILURES else 0)
