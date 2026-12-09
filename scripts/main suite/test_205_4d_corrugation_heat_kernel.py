#!/usr/bin/env python3
"""
test_205 -- THE FOUR-DIMENSIONAL CORRUGATION HEAT KERNEL, WITH THE POLARIZATIONS
            COUNTED AND THE CEILING DONE PROPERLY

test_204 established that the coupling extracted in test_197 is
three-dimensional, and that the physical corrugation field is four-dimensional
because gravitational waves propagate: f = f(x, tau) lives on the stack, not on
a leaf. The realizer gauge is per-leaf and three-dimensional; the wave-carrying
corrugation is not, and only the second is relevant to gravity.

Redone here in d = 4, with three things the earlier calculation did not have:

  the correct dimension, so that [G] = length^2 emerges with no length owed;
  the polarization count, since test_192 established the corrugation sector is
      TWO-dimensional and the earlier heat kernel assumed one scalar;
  the coupling xi = 0, FORCED by the tension action rather than chosen -- there
      is no xi R f^2 term because the tension does not supply one.

PRE-REGISTERED:
  P1  in d = 4 the a_1 proper-time integral carries Lambda^2, so
      G ~ 1/Lambda^2 with dimensions of length squared. No length is owed.
  P2  the single-scalar result is G_4 = 12 pi / Lambda^2. Derived, not quoted.
  P3  TWO POLARIZATIONS halve it: N degrees of freedom multiply the induced
      1/G by N, so G_4 = 6 pi / Lambda^2 for the corrugation sector.
  P4  the cutoff required to match l_P^2, and how it compares with the causal
      ceiling. This is the single remaining discrepancy and it is now ONE
      number.
  P5  and the zero-point correction to the ceiling itself: kappa_* was computed
      with one quantum per mode, but the zero-point energy is hbar omega / 2.
      Recompute the ceiling and see how much of the gap closes.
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


t, Lam, G = sp.symbols('t Lambda G', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- d = 4: the dimension comes out right")
print("=" * 74)
print(f"  {'d':>3} {'a_1 integral':>26} {'induced G':>22} {'[G]':>12}")
res = {}
for dd in (3, 4):
    pref = (4 * sp.pi * t) ** sp.Rational(-dd, 2)
    I = sp.simplify(sp.integrate(pref, (t, 1 / Lam ** 2, sp.oo)))
    Gd = sp.solve(sp.Eq(1 / (16 * sp.pi * G),
                        sp.simplify(sp.Rational(1, 2) * I * sp.Rational(1, 6))), G)[0]
    res[dd] = (I, sp.simplify(Gd))
    dim = 'length' if dd == 3 else 'length^2'
    print(f"  {dd:>3} {str(I):>26} {str(sp.simplify(Gd)):>22} {dim:>12}")
p4 = sp.degree(sp.simplify(res[4][0] * 16 * sp.pi ** 2), Lam)
check("P1 the d = 4 a_1 term carries Lambda^2, giving [G] = length^2",
      p4 == 2, "no length owed; the dimensional problem of test_204 disappears")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the single-scalar four-dimensional result")
print("=" * 74)
G4_scalar = sp.simplify(res[4][1])
print(f"  Gamma = (1/2) Tr ln Delta, a_1 = (1/6) R at xi = 0")
print(f"  a_1 proper-time integral in d=4:  {res[4][0]}")
print(f"  matching -(1/16 pi G) Int R:")
print(f"      G_4 = {G4_scalar}")
check("P2 the single-scalar result is 12 pi / Lambda^2",
      sp.simplify(G4_scalar - 12 * sp.pi / Lam ** 2) == 0)

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- counting the polarizations")
print("=" * 74)
N = sp.symbols('N', positive=True)
print("  N independent degrees of freedom each contribute a copy of the same")
print("  heat kernel, so the induced 1/G is multiplied by N and G divided by N.")
print()
print("  test_192 established the corrugation sector spans EXACTLY the")
print("  transverse-traceless sector: two dimensions, the two polarizations.")
print("  The earlier calculation assumed one scalar.")
print()
G4_N = sp.simplify(G4_scalar / N)
G4_2 = sp.simplify(G4_N.subs(N, 2))
print(f"  G_4(N) = {G4_N}")
print(f"  at N = 2:  G_4 = {G4_2}")
check("P3 two polarizations halve the induced G",
      sp.simplify(G4_2 - 6 * sp.pi / Lam ** 2) == 0,
      "G_4 = 6 pi / Lambda^2 for the corrugation sector")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- the required cutoff, and the single remaining discrepancy")
print("=" * 74)
kappa_star = float(np.sqrt(np.pi / 8))          # in 1/l_P
print(f"  matching G_4 = l_P^2 requires  6 pi / Lambda^2 = 1  in Planck units:")
Lam_req = float(sp.sqrt(6 * sp.pi))
print(f"      Lambda_required = sqrt(6 pi) = {Lam_req:.4f} / l_P")
print()
print(f"  the causal ceiling, as computed by the one-quantum proxy:")
print(f"      kappa_*         = sqrt(pi/8)  = {kappa_star:.4f} / l_P")
print()
ratio = Lam_req / kappa_star
print(f"  ratio = {ratio:.3f}")
print()
print("""  So the whole of what remains is ONE number: the ultraviolet cutoff needed
  to reproduce Newton's constant is about seven times the ceiling computed by
  the one-quantum proxy. That replaces test_204's dimensional mismatch plus an
  unexplained factor with a single discrepancy in a single quantity.""")
check("P4 the discrepancy is a single factor of about 7 in the cutoff",
      3.0 < ratio < 15.0, f"Lambda_req/kappa_* = {ratio:.2f}")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- the ceiling's own zero-point correction")
print("=" * 74)
print("""  kappa_* was computed by accumulating ONE QUANTUM per mode against
  |grad f| < 1. But the vacuum carries hbar omega / 2 per mode, not hbar omega.
  Energy scales as amplitude squared, so the corrected amplitude is smaller by
  sqrt(2) and the ceiling is reached at a HIGHER wavenumber by sqrt(2).""")
kappa_zp = kappa_star * np.sqrt(2)
print()
print(f"  kappa_* (one quantum)      = {kappa_star:.4f} / l_P")
print(f"  kappa_* (zero point)       = {kappa_zp:.4f} / l_P")
print(f"  Lambda required            = {Lam_req:.4f} / l_P")
print(f"  remaining ratio            = {Lam_req/kappa_zp:.3f}")
print()
print("""  A factor of about 5 remains. That is not closed here, and the honest
  reading is that the ceiling coefficient is a proxy stated as good to a factor
  of a few, and a factor of five is at the edge of that.

  What the calculation now says is: with the corrugation field treated as the
  four-dimensional object it must be, with both polarizations counted and the
  coupling forced to zero by the tension action, the induced Newton constant has
  the RIGHT DIMENSIONS and the right SCALE, and reproducing its value requires a
  cutoff about five times the framework's own estimate of where the corrugation
  description fails.""")
check("P5 the zero-point correction closes part of the gap, leaving about 5",
      2.0 < Lam_req / kappa_zp < 8.0,
      f"{Lam_req/kappa_zp:.2f} after correcting one quantum to half a quantum")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Done in four dimensions, the induced Newton constant comes out with the
right dimensions, the right sign, and the right scale, and what remains is a
single factor of about five in the ultraviolet cutoff.

    G_4  =  6 pi / Lambda^2

with the 6 pi from the d = 4 heat kernel at xi = 0 and the factor of two from
the polarization count. Matching l_P^2 requires Lambda = sqrt(6 pi) = 4.34/l_P
against a ceiling of 0.63/l_P by the one-quantum proxy, or 0.89/l_P once the
zero-point energy is corrected from hbar omega to hbar omega / 2. A residual
factor of 4.9.

WHAT CHANGED, AND WHY THE FOUR-DIMENSIONAL READING IS FORCED RATHER THAN
CONVENIENT. The realizer gauge -- the freedom in HOW to corrugate at fixed
intrinsic metric -- is a per-leaf object and is three-dimensional. That is what
was integrated out in the earlier calculation. But the corrugation that carries
a gravitational wave must propagate, so it depends on the advance as well as on
position, and it is a field on the stack. Those are different objects and only
the second is relevant to gravity. The earlier calculation was not wrong; it was
answering the other question.

THREE THINGS ARE NOW FORCED RATHER THAN CHOSEN. The dimension, by propagation.
The coupling xi = 0, by the tension action containing no xi R f^2 term. And the
polarization count of two, by test_192's result that the corrugation sector
spans the transverse-traceless sector exactly.

WHAT REMAINS. One factor of about five, in the cutoff. The ceiling is a proxy --
one quantum per mode against a slope bound -- stated from the outset as good to
a factor of a few, and five is at the edge of that. Closing it needs the ceiling
computed properly rather than estimated, which is a calculation about the
saturation of the slope bound and not about gravity.

SEVERITY: C2. In d = 3 the result had the wrong dimensions and could not have
been Newton's constant. In d = 4 it has the right dimensions, the right sign,
and a value within a factor of five, with every input either forced or measured.
None of that was arranged.
""")
sys.exit(1 if FAILURES else 0)
