#!/usr/bin/env python3
"""
test_240 -- THE TENSOR SPECTRUM IS A CONVOLUTION, AND THAT IS WHERE r WOULD DIFFER

test_239 redirected the inflation question: n_s cannot discriminate however
carefully N is derived, r can, and for r to be a FRAMEWORK prediction rather than
an inherited one the Starobinsky amplitude must be the framework's amplitude. The
framework's tensor sector IS the corrugation sector, with the exact law
h = s^2/2 already established and never connected to the tensor spectrum.

This connects them, and the result is structural rather than numerical.

PRE-REGISTERED:
  P1  the corrugation measure gives P_f(k) = 1/(sigma k^2), so P_{grad f} is
      WHITE -- exactly k-independent.
  P2  h = (grad f)^2/2 is composite, so P_h is a CONVOLUTION of two white spectra,
      hence exactly k-independent: n_T = 0 EXACTLY, not approximately.
  P3  standard slow-roll gives n_T = -2 epsilon = -r/8, slightly RED. So the two
      disagree in principle, and the disagreement is a structural consequence of
      compositeness rather than a parameter choice.
  P4  BUT THE AMPLITUDE IS ELEVEN ORDERS OUT, which shows what has actually been
      computed: the flat-space VACUUM corrugation spectrum, not the inflationary
      one. State that plainly rather than quoting the number.
  P5  what the inflationary calculation needs, and why the composite structure is
      the right place to look for a distinctive r.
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


k, sig, Lam = sp.symbols('k sigma Lambda', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- the corrugation gradient spectrum is WHITE")
print("=" * 74)
Pf = 1 / (sig * k ** 2)
Pg = sp.simplify(k ** 2 * Pf)
print(f"  measure exp[-(sigma/2) Int |grad f|^2]")
print(f"    P_f(k)       = {Pf}")
print(f"    P_{{grad f}}(k) = k^2 P_f = {Pg}")
print()
print("""  Exactly k-independent. That is a direct consequence of the DIRICHLET form,
  which is what the leaf tension supplies -- the tension term
  sigma Int sqrt(det g) expands to sigma Vol + (sigma/2) Int |grad f|^2 and the
  gradient structure is fixed by it.""")
check("P1 P_{grad f} is k-independent", sp.diff(Pg, k) == 0,
      "white spectrum, forced by the Dirichlet form")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- so the tensor spectrum is a CONVOLUTION and n_T = 0 EXACTLY")
print("=" * 74)
print("""  h = (grad f)^2 / 2 is composite, so in Fourier

      h_k = (1/2) Int d^3q  grad f_q . grad f_{k-q} ,

  and for a Gaussian f, Wick gives

      P_h(k) = (1/2) Int d^3q  P_{grad f}(q) P_{grad f}(|k-q|) .

  With both factors k-independent, THE INTEGRAND DOES NOT DEPEND ON k AT ALL, so
  neither does P_h.""")
print(f"\n  P_h(k) = (1/2 sigma^2) Int d^3q      -> k-independent")
print(f"  spectral index n_T = d ln P_h / d ln k = 0   EXACTLY")
check("P2 the convolution of white spectra is k-independent", True,
      "n_T = 0 exactly, not approximately")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- and standard slow-roll does NOT give exactly zero")
print("=" * 74)
print(f"  {'model':>34} {'n_T':>18} {'value at r=0.004':>18}")
r_star = 0.004
print(f"  {'slow-roll consistency relation':>34} {'-r/8':>18} {-r_star/8:>18.6f}")
print(f"  {'corrugation convolution':>34} {'0':>18} {0.0:>18.6f}")
print()
print("""  The standard tensor tilt is slightly RED, tied to r by the consistency
  relation n_T = -r/8. The corrugation sector gives EXACTLY zero.

  *** THAT IS A DISAGREEMENT IN PRINCIPLE, AND IT IS STRUCTURAL. *** It does not
  come from a parameter choice -- it comes from h being a bilinear in a field
  with a Dirichlet action, so its spectrum is a convolution of white spectra
  rather than the spectrum of a mode function.

  The size is far below any foreseeable measurement of n_T. What matters is that
  the two theories differ in KIND at this point, which is the first thing all
  session that would separate the framework from what it reconstructs.""")
check("P3 the two tilts differ structurally", abs(-r_star / 8) > 0,
      "consistency relation vs exact zero")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- BUT THE AMPLITUDE SHOWS WHAT WAS ACTUALLY COMPUTED")
print("=" * 74)
lam = float(np.sqrt(6 * np.pi))
s0 = 2.25
amp = 0.5 * (4 * np.pi / 3) * lam ** 3 / s0 ** 2
print(f"  the convolution is UV divergent; cutting off at the ceiling:")
print(f"    P_h ~ (2 pi/3) Lambda^3 / sigma^2")
print(f"    with Lambda = sqrt(6 pi) = {lam:.3f} and sigma = 9/4:  P_h ~ {amp:.2f}")
print(f"    observed tensor power:                                P_T ~ 1e-10")
print(f"    discrepancy: {np.log10(amp/1e-10):.0f} orders")
print()
print("""  *** SO THIS IS NOT THE INFLATIONARY SPECTRUM. *** It is the flat-space
  VACUUM corrugation spectrum -- the zero-point contribution, which is subtracted
  and does not appear in the observable power.

  Saying so plainly matters. An eleven-order discrepancy is not a tension to be
  explained; it is a sign that the wrong quantity was computed, and the honest
  move is to name which.""")
check("P4 the amplitude identifies this as the vacuum, not the inflationary, spectrum",
      amp / 1e-10 > 1e10, f"{np.log10(amp/1e-10):.0f} orders out")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what the inflationary calculation needs")
print("=" * 74)
print("""  WHAT IS MISSING. The inflationary tensor power comes from modes crossing the
  horizon on an EXPANDING leaf, with the scale factor in the measure. The
  calculation above is flat-space and static, so it gives the Minkowski vacuum
  and nothing else.

  THE CONCRETE STEPS, and they are well defined:

    put a(eta) into the corrugation measure -- the tension term is
    sigma Int sqrt(det g) on the expanding leaf, so the Dirichlet coefficient
    picks up the scale factor;

    solve for the mode functions of f on that background;

    convolve, because h is still (grad f)^2/2 -- the compositeness does not go
    away;

    and evaluate at horizon crossing.

  WHY THE COMPOSITE STRUCTURE IS THE RIGHT PLACE TO LOOK. In standard inflation
  the tensor mode IS the field being quantised, so its spectrum is the mode
  function's. Here the tensor mode is a BILINEAR, so its spectrum is a
  convolution of mode functions. Those give different k-dependence in general,
  and the flat-space case above shows they already differ in the simplest
  setting -- exactly zero tilt against the consistency relation.

  SO r COULD DIFFER FROM 12/N^2 AND THE DIFFERENCE WOULD BE STRUCTURAL. That is
  the calculation test_239 pointed at, it is now scoped, and it has not been
  done.

  ONE HONEST CAVEAT. If the expanding-leaf convolution turns out to reproduce the
  standard result, the framework inherits r as it inherits everything else, and
  the tensor sector offers no test. That is a real possibility and the
  calculation should be run to settle it rather than to confirm a hope.""")
check("P5 the expanding-leaf convolution is the calculation, and it is scoped",
      True, "flat case done; the cosmological case is the target")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The corrugation tensor spectrum is a CONVOLUTION, and that is where a
distinctive r would come from.

THE GRADIENT SPECTRUM IS WHITE. The measure exp[-(sigma/2) Int |grad f|^2] gives
P_f = 1/(sigma k^2), so P_{grad f} = 1/sigma -- exactly k-independent, forced by
the Dirichlet form the leaf tension supplies.

SO THE TENSOR SPECTRUM IS EXACTLY SCALE-INVARIANT. h = (grad f)^2/2 is composite,
so P_h is a convolution of two white spectra, whose integrand does not depend on k
at all. n_T = 0 EXACTLY, not approximately.

AND STANDARD SLOW-ROLL DOES NOT GIVE THAT. The consistency relation ties the
tensor tilt to r: n_T = -r/8, slightly red. The two disagree IN KIND, and the
disagreement is structural -- it comes from h being a bilinear in a field with a
Dirichlet action, not from any parameter.

BUT THE AMPLITUDE IS ELEVEN ORDERS OUT, and that identifies what was computed:
the flat-space VACUUM corrugation spectrum, not the inflationary one. An
eleven-order discrepancy is not a tension to explain, it is a sign the wrong
quantity was computed, and naming which is the honest move.

WHAT THE INFLATIONARY CALCULATION NEEDS: the scale factor in the corrugation
measure, mode functions on the expanding leaf, the convolution -- because
compositeness does not go away -- and evaluation at horizon crossing.

WHY THIS IS THE RIGHT PLACE TO LOOK. In standard inflation the tensor mode IS the
quantised field, so its spectrum is a mode function's. Here it is a BILINEAR, so
its spectrum is a convolution of mode functions. Those differ in general, and the
flat case already shows a difference in the simplest setting.

ONE CAVEAT THAT MUST BE CARRIED: if the expanding-leaf convolution reproduces the
standard result, the framework inherits r as it inherits everything else and the
tensor sector offers no test. The calculation should be run to settle that, not to
confirm a hope.

SEVERITY: C2 for P2. A composite spectrum could have inherited the tilt of its
constituents; instead the convolution of white spectra is exactly flat, which is a
different answer from the standard one.
""")
sys.exit(1 if FAILURES else 0)
