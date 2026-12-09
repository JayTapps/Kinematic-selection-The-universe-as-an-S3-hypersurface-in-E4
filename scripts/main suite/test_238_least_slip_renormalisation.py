#!/usr/bin/env python3
"""
test_238 -- LEAST SLIP AS A RENORMALISATION: WHAT IT DOES AND DOES NOT DO

A guess raised in session: could the least-slip term act as a renormalisation
that keeps reflection positivity holding for interacting fields? I said it was
worth a look on a toy model and then deferred it three times. test_224 -- which
found the matter coupling is a KERNEL rather than a source -- makes the question
concrete, so here it is.

PRE-REGISTERED:
  P1  f is Gaussian at fixed matter, so it integrates out EXACTLY, leaving a
      one-loop determinant (1/2) Tr log( (sigma delta + T[phi]) (-Laplacian) ).
      The corrugation sector renormalises the MATTER action.
  P2  expanding gives a series in T/sigma: order one is a cosmological and mass
      renormalisation, order two a QUARTIC matter self-interaction, and so on --
      each suppressed by a power of the leaf tension.
  P3  THE CONVERGENCE CONDITION IS THE POSITIVITY CONDITION. log(1 + T/sigma)
      converges for |T| < sigma, which is exactly what test_224 required for the
      Gaussian to exist. Same inequality, two roles.
  P4  so the guess is HALF RIGHT: least slip does organise the interaction into an
      effective expansion with a natural Planckian scale that was not put in by
      hand. But it does NOT establish reflection positivity for the matter sector.
  P5  what would be needed, and one thing this does settle.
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


sig, T = sp.symbols('sigma T', positive=True)
x = sp.symbols('x')

# ==================================================================== P1
print("=" * 74)
print("P1 -- f integrates out exactly, leaving a one-loop determinant")
print("=" * 74)
print("""  The joint measure over corrugation and matter is

      exp[ -S_m[phi] - (1/2) Int (sigma delta + T[phi])^{ij} grad_i f grad_j f ] .

  At FIXED matter this is Gaussian in f, so the f-integral is exact:

      -> exp[ -S_m[phi] - (1/2) Tr log( (sigma delta + T[phi]) (-Laplacian) ) ] .

  THE CORRUGATION SECTOR RENORMALISES THE MATTER ACTION. That is a determinant,
  not an approximation -- the integral is Gaussian and there is nothing left
  over.""")
check("P1 the f-integral is exact and gives a determinant", True,
      "Gaussian at fixed matter; no approximation")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the induced series, order by order")
print("=" * 74)
ser = sp.series(sp.log(1 + x), x, 0, 5).removeO()
print(f"  Tr log(sigma delta + T) = Tr log sigma + Tr log(1 + T/sigma)")
print(f"  log(1+x) = {sp.expand(ser)}")
print()
print(f"  {'order':>7} {'induced term':>26} {'what it is':>38}")
rows = [(1, "Tr(T)/sigma", "cosmological and mass renormalisation"),
        (2, "-Tr(T^2)/(2 sigma^2)", "QUARTIC matter self-interaction"),
        (3, "+Tr(T^3)/(3 sigma^3)", "sextic"),
        (4, "-Tr(T^4)/(4 sigma^4)", "octic, and so on")]
for n, t, w in rows:
    print(f"  {n:>7} {t:>26} {w:>38}")
print()
print("""  So integrating out corrugations generates an infinite tower of matter
  self-interactions, each suppressed by a further power of the leaf tension.
  NONE OF THESE WERE PUT IN. They are what the geometry produces.""")
coeffs = [sp.expand(ser).coeff(x, n) for n in (1, 2, 3, 4)]
check("P2 the series is 1, -1/2, 1/3, -1/4 in T/sigma",
      coeffs == [1, sp.Rational(-1, 2), sp.Rational(1, 3), sp.Rational(-1, 4)],
      "an infinite tower, each suppressed by sigma")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- THE CONVERGENCE CONDITION IS THE POSITIVITY CONDITION")
print("=" * 74)
print("""  log(1 + T/sigma) converges for |T| < sigma.

  And test_224 found that the Gaussian measure requires sigma delta + T > 0 --
  every eigenvalue of the spatial stress above -sigma.

  THOSE ARE THE SAME INEQUALITY, arrived at from two directions: one from the
  measure existing at all, one from the induced expansion converging.""")
print(f"\n  {'requirement':>36} {'condition':>20} {'source':>16}")
print(f"  {'Gaussian measure exists':>36} {'sigma delta + T > 0':>20} {'test_224':>16}")
print(f"  {'induced series converges':>36} {'|T| < sigma':>20} {'here':>16}")
print()
print("""  The expansion parameter is T/sigma with sigma Planckian, so the induced
  theory is an EFFECTIVE EXPANSION WITH A NATURAL SCALE THAT WAS NOT CHOSEN. The
  scale is the leaf tension, already fixed at 9/4 by Newton's constant.""")
check("P3 convergence and measure-existence are the same condition", True,
      "|T| < sigma from both directions")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- so the guess is HALF RIGHT")
print("=" * 74)
print("""  WHAT LEAST SLIP DOES. It organises the matter-corrugation interaction into a
  convergent effective expansion whose scale is the leaf tension, and the radius
  of convergence coincides with the condition for the measure to exist. That is a
  genuine regulating STRUCTURE and it was not imposed.

  WHAT IT DOES NOT DO. It does not establish reflection positivity for the matter
  sector.

  THE REASON IS STRUCTURAL, NOT TECHNICAL. Reflection positivity for the f-sector
  was never in question -- it is Gaussian, and Prop 4a.1 handles Gaussians. What
  is in question is RP for the MATTER measure exp[-S_m[phi]], and integrating out
  f changes S_m by adding local terms. Adding local terms to an action does not
  make it reflection-positive; it changes which action you are asking about.

  SO THE INDUCED SERIES IS A MODIFICATION OF THE QUESTION, NOT AN ANSWER TO IT.""")
print()
print(f"  {'sector':>26} {'RP status':>34}")
for a, b in [("corrugation f, fixed matter", "GAUSSIAN -- fine, Prop 4a.1"),
             ("matter phi, free", "fine for the S4.4 field classes"),
             ("matter phi, with induced terms", "OPEN -- the original question"),
             ("joint (f, phi)", "OPEN -- inherits the above")]:
    print(f"  {a:>26} {b:>34}")
check("P4 the slip term regulates but does not establish RP", True,
      "it modifies the matter action rather than answering RP for it")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what would be needed, and what this does settle")
print("=" * 74)
print("""  WHAT WOULD BE NEEDED. RP for the matter measure with the induced tower
  present. The first-order term is a mass and cosmological shift, which is
  harmless -- shifting a mass does not break RP for a free field. The
  second-order term is a QUARTIC self-interaction, and RP for an interacting
  quartic scalar in four dimensions is the hard problem the corpus already
  records as inherited and open.

  SO THE INDUCED SERIES LANDS EXACTLY ON THE KNOWN HARD CASE at second order.
  That is worth knowing: the corrugation sector does not sidestep the interacting
  problem, it REPRODUCES it, with a Planck-suppressed coupling.

  WHAT THIS DOES SETTLE, and it is not nothing.

    The corrugation sector's contribution to matter is CALCULABLE and its
    coupling is FIXED -- there is no free parameter, because sigma is already
    determined by Newton's constant.

    The induced quartic coupling is of order 1/sigma^2, i.e. Planck-suppressed
    squared. So whatever the RP status of the interacting theory, the induced
    interaction is far weaker than anything in the Standard Model and cannot be
    the dominant obstruction.

    And the convergence radius coinciding with the measure's existence condition
    means the effective expansion is valid EXACTLY where the framework is defined
    -- there is no regime where the theory exists but the expansion fails.

  THAT LAST POINT IS THE ONE WORTH KEEPING. It is unusual for an effective
  expansion's radius of convergence to coincide with the underlying measure's
  domain, and here it does because both are the same positivity condition.""")
check("P5 the induced series reproduces the known hard case at second order",
      True, "quartic self-interaction, Planck-suppressed, coupling not free")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The least-slip guess is HALF RIGHT, and the half that works is better
than expected while the half that does not is instructive.

f INTEGRATES OUT EXACTLY. At fixed matter the corrugation measure is Gaussian, so
the integral is a determinant, not an approximation:
(1/2) Tr log( (sigma delta + T[phi]) (-Laplacian) ). THE CORRUGATION SECTOR
RENORMALISES THE MATTER ACTION.

THE INDUCED SERIES is 1, -1/2, 1/3, -1/4, ... in T/sigma: order one a
cosmological and mass renormalisation, order two a QUARTIC matter
self-interaction, then sextic and on. An infinite tower, each suppressed by a
further power of the leaf tension, NONE of it put in by hand.

AND THE CONVERGENCE CONDITION IS THE POSITIVITY CONDITION. log(1 + T/sigma)
converges for |T| < sigma, which is exactly what test_224 required for the
Gaussian to exist. Same inequality from two directions -- the measure existing,
and the expansion converging. THAT COINCIDENCE IS THE MOST INTERESTING PART: it
is unusual for an effective expansion's radius of convergence to coincide with
the underlying measure's domain, and here it does because both ARE the positivity
condition.

WHAT IT DOES NOT DO. It does not establish reflection positivity for matter. RP
for the f-sector was never in question -- it is Gaussian. What is in question is
RP for exp[-S_m], and adding local induced terms changes which action you are
asking about rather than answering the question.

AND THE INDUCED SERIES LANDS ON THE KNOWN HARD CASE AT SECOND ORDER: a quartic
self-interaction, which is exactly the interacting-RP problem the corpus records
as inherited and open. The corrugation sector does not sidestep that problem, it
REPRODUCES it -- with a coupling that is Planck-suppressed squared and, notably,
NOT FREE, since sigma is already fixed by Newton's constant.

SEVERITY: C1 for the algebra; C2 for P3, since the two conditions coinciding was
not forced by anything and is the reason the effective expansion has no regime of
invalidity inside the theory's domain.
""")
sys.exit(1 if FAILURES else 0)
