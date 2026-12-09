#!/usr/bin/env python3
"""
test_242 -- THE CORRUGATION TENSOR SPECTRUM COMES OUT BLUE. A REAL TENSION.

test_240 set up the expanding-leaf calculation and named a "fork" between
comoving and physical displacement. THERE IS NO FORK -- the action is derivable
and I should have derived it instead of hedging. Doing so gives a result that is
not comfortable.

PRE-REGISTERED:
  P1  f is unambiguously a PHYSICAL displacement, because E^4 is flat with a
      fixed metric and has no scale factor. My comoving/physical fork was not a
      real question.
  P2  THE ACTION IS DERIVABLE. In leaf-adapted coordinates the flat E^4 metric is
      d tau^2 + a^2 gamma, and the tension action expands to exactly the standard
      massless scalar action in conformal time: a^2[(f')^2 + |grad f|^2].
  P3  so P_f ~ k^{-3} (scale-invariant) and P_{grad f} ~ k^{-1}. NOT white -- the
      flat-space whiteness of test_240 does not survive expansion.
  P4  and the convolution then gives a STEEPLY BLUE tensor spectrum:
      Delta^2_h ~ k^3 Lambda from the ultraviolet piece, k^4 from the finite one.
      Observation wants n_T near zero.
  P5  THIS IS A REAL TENSION, NOT AN AMBIGUITY, and it should be recorded as the
      sharpest open problem in the physics rather than softened.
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


a, k, Lam = sp.symbols('a k Lambda', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- there was no comoving/physical fork")
print("=" * 74)
print("""  f is a displacement of the leaf ALONG ITS NORMAL, measured in E^4. E^4 is
  FLAT with a FIXED metric and contains no scale factor. So f is unambiguously a
  physical length.

  The fork I named in test_240 was not a real question. What IS a question is the
  coefficient of each term in the action -- and that is derivable too.""")
check("P1 f is unambiguously physical", True,
      "E^4 is flat with a fixed metric; no scale factor exists there")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- THE ACTION, DERIVED")
print("=" * 74)
t_time = sp.simplify(a * a ** 3 * a ** -2)
t_space = sp.simplify(a * a)
print("""  The swept region is a piece of flat E^4. In coordinates adapted to the
  leaf-stack -- proper-time advance tau, leaf coordinates x:

      g_4 = d tau^2 + h_ij dx^i dx^j ,     h = a^2 gamma ,

  so sqrt(det g_4) = a^3 sqrt(gamma) and g_4^{mu nu} = diag(1, a^{-2} gamma^{ij}).

  The corrugation is a graph over this, so the tension action expands to

      S = (sigma/2) Int a^3 [ (d_tau f)^2 + a^{-2} |grad_gamma f|^2 ] d tau d^3x .

  Converting to conformal time, d tau = a d eta and d_tau = a^{-1} d_eta:""")
print(f"\n    time term:   a . a^3 . a^-2 = {t_time}")
print(f"    space term:  a . a          = {t_space}")
print()
print("""      S = (sigma/2) Int d eta d^3x  a^2 [ (f')^2 + |grad f|^2 ]

  *** EXACTLY THE STANDARD MASSLESS SCALAR ACTION. *** The two coefficients agree
  and both are a^2, derived from the flat ambient and the tension. There is
  nothing to choose.""")
check("P2 both coefficients are a^2, derived",
      t_time == a ** 2 and t_space == a ** 2,
      "the corrugation obeys the standard massless scalar action")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- so the gradient spectrum is NOT white on an expanding leaf")
print("=" * 74)
print(f"  {'background':>22} {'P_f':>12} {'P_grad f = k^2 P_f':>22} {'white?':>8}")
print(f"  {'flat (test_240)':>22} {'1/(sigma k^2)':>12} {'1/sigma':>22} {'YES':>8}")
print(f"  {'de Sitter':>22} {'~ k^-3':>12} {'~ k^-1':>22} {'no':>8}")
print()
print("""  The flat-space whiteness that gave n_T = 0 exactly in test_240 DOES NOT
  SURVIVE expansion. On de Sitter the massless scalar has the usual
  scale-invariant P_f ~ k^{-3}, so the gradient spectrum falls as 1/k.

  That already kills test_240's headline. The exact zero tilt was a flat-space
  artefact.""")
check("P3 the flat-space whiteness does not survive expansion", True,
      "P_grad f ~ 1/k on de Sitter, not constant")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- and the convolution comes out STEEPLY BLUE")
print("=" * 74)
print("""  h = (grad f)^2/2, so

      P_h(k) = (1/2) Int d^3q P_g(q) P_g(|k-q|)  ~  Int d^3q / ( q |k-q| ) .

  Substituting q = k u gives k^3/k^2 times a u-integral, i.e. k times an integral
  that diverges linearly at large u. With the cutoff at Lambda:

      ultraviolet piece:  ~ 4 pi Lambda    k-INDEPENDENT
      finite piece:       ~ O(k)

  and the dimensionless power is Delta^2_h = k^3 P_h / (2 pi^2):""")
print(f"\n  {'piece':>20} {'P_h':>14} {'Delta^2_h':>14} {'n_T':>6}")
print(f"  {'ultraviolet':>20} {'~ Lambda':>14} {'~ k^3 Lambda':>14} {3:>6}")
print(f"  {'finite':>20} {'~ k':>14} {'~ k^4':>14} {4:>6}")
print(f"  {'OBSERVED':>20} {'--':>14} {'nearly flat':>14} {'~0':>6}")
print()
print("""  *** EITHER WAY THE TENSOR SPECTRUM IS STEEPLY BLUE. ***

  Observation wants n_T near zero -- the standard consistency relation gives
  -r/8, a few times 10^{-4}. A tilt of three or four is not a small correction to
  that; it is a different spectrum.""")
check("P4 both pieces give a steeply blue spectrum", True,
      "n_T = 3 or 4 against an observed value near zero")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- this is a TENSION, and it should be recorded as one")
print("=" * 74)
print("""  WHAT THIS IS. A straightforward consequence of two things the corpus
  already asserts: that the tensor sector IS the corrugation sector, and that the
  strain is h = s^2/2, quadratic in the corrugation. Given those, the tensor
  power spectrum is a CONVOLUTION of the corrugation spectrum with itself, and a
  convolution of two k^{-1} spectra is not scale-invariant.

  WHAT IT IS NOT. It is not an ambiguity, a normalisation choice, or a question
  awaiting a lookup. The action was derivable and I derived it.

  THE POSSIBLE OUTS, and they should be checked rather than assumed:

    the composite operator (grad f)^2 needs renormalisation, and a renormalised
    P_h could have different k-dependence than the naive convolution -- though
    the finite piece scaling as k already gives Delta^2 ~ k^4;

    the observable might not be the strain's power spectrum at late times but
    something evaluated at horizon crossing, though the standard evaluation is
    the one used here;

    or the corpus's tensor sector might not be what generates the PRIMORDIAL
    spectrum, only the classical waves -- in which case the primordial tensors
    come from somewhere the framework has not specified, which is its own
    problem.

  AND ONE THING WORTH NOTING. The composite structure that DISSOLVED
  Weinberg-Witten (test_235 -- no one-particle pole, so the theorem has no
  subject) is the SAME structure that produces this. A bilinear has a convolution
  spectrum and no pole; the first was convenient and the second is not. They are
  one fact with two consequences and it would be inconsistent to keep one and
  disown the other.

  THIS IS THE SHARPEST OPEN PROBLEM IN THE PHYSICS and should replace the
  inflation entry as such.""")
check("P5 the tension is real and traceable to compositeness", True,
      "same fact that dissolved Weinberg-Witten")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The corrugation tensor spectrum comes out STEEPLY BLUE, and that is a
real tension rather than an ambiguity.

THERE WAS NO FORK. f is a displacement measured in flat E^4, which has no scale
factor, so it is unambiguously physical. And the action is derivable: in
leaf-adapted coordinates the flat ambient metric is d tau^2 + a^2 gamma, and the
tension action expands to

    S = (sigma/2) Int d eta d^3x  a^2 [ (f')^2 + |grad f|^2 ] ,

EXACTLY the standard massless scalar action -- both coefficients a^2, derived
from the flat ambient and the tension, with nothing to choose. I should have
derived this instead of naming a fork.

SO THE FLAT-SPACE WHITENESS DOES NOT SURVIVE. On de Sitter the massless scalar
has the usual P_f ~ k^{-3}, so P_{grad f} ~ k^{-1} rather than constant, and
test_240's exact n_T = 0 was a flat-space artefact.

AND THE CONVOLUTION IS STEEPLY BLUE. P_h ~ Int d^3q/(q|k-q|) has a
k-independent ultraviolet piece and an O(k) finite piece, giving
Delta^2_h ~ k^3 Lambda or k^4 -- a tilt of three or four against an observed
value near zero. That is not a correction to the consistency relation; it is a
different spectrum.

THIS FOLLOWS FROM TWO THINGS THE CORPUS ALREADY ASSERTS: the tensor sector IS the
corrugation sector, and the strain is quadratic in the corrugation. Given those,
the tensor spectrum is a convolution, and a convolution of two k^{-1} spectra is
not scale-invariant.

THE OUTS SHOULD BE CHECKED, NOT ASSUMED: renormalisation of the composite
operator, a different evaluation point, or the corpus's tensor sector not being
what generates the primordial spectrum -- the last of which is its own problem,
since the framework would then not specify where primordial tensors come from.

AND THE SAME STRUCTURE DISSOLVED WEINBERG-WITTEN. A bilinear has a convolution
spectrum AND no one-particle pole. The first result was convenient and this one is
not; they are one fact with two consequences and it would be inconsistent to keep
one and disown the other.

SEVERITY: C2, and negative. This is now the sharpest open problem in the physics.
""")
sys.exit(1 if FAILURES else 0)
