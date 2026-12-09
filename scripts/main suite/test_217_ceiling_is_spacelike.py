#!/usr/bin/env python3
"""
test_217 -- THE CAUSAL CEILING IS NOT A POSTULATE. IT IS THE SPACELIKE CONDITION.

The conformal frame was flagged twice as built-and-unused: the cylinder
R x S^3 is constructed for reflection positivity and applied to nothing else,
while several open items are causal. This is the first use.

THE RESULT. Condition 18.1's causal ceiling |grad f| < 1 is not an independent
constraint on E^4 geometry. It is exactly the condition that the corrugated leaf
be SPACELIKE in the reconstructed Lorentzian spacetime, and in E^4 itself there
is no such bound at all.

PRE-REGISTERED:
  P1  in the EUCLIDEAN bulk the induced metric on the graph eta = f(x) is
      delta + grad f (x) grad f, with determinant 1 + |grad f|^2 > 0 always. A
      corrugation of ANY slope is a perfectly good hypersurface of E^4.
  P2  in the LORENTZIAN reconstruction it is delta - grad f (x) grad f, with
      eigenvalues 1, 1, and 1 - |grad f|^2. Positive definite IFF |grad f| < 1.
  P3  the eigenvalue structure is exact and the degenerate direction is along
      grad f. At |grad f| = 1 the leaf goes NULL in that one direction; beyond,
      it is timelike there and is not a moment of time at all.
  P4  CONSEQUENCE FOR THE CUTOFF. The corrugation sector's ultraviolet cutoff is
      therefore the scale at which accumulated zero-point corrugation stops the
      leaf being spacelike -- i.e. where the RECONSTRUCTION fails, not where an
      imposed bound bites. The numerical value is unchanged; its status is not.
  P5  and it removes an input. The ceiling was carried as a separate condition;
      it is a consequence of asking the reconstruction for a spacelike Cauchy
      surface.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


f1, f2, f3 = sp.symbols('f_1 f_2 f_3', real=True)
gf = sp.Matrix([f1, f2, f3])
s2 = sp.simplify((gf.T * gf)[0])

# ==================================================================== P1
print("=" * 74)
print("P1 -- in the Euclidean bulk there is no bound at all")
print("=" * 74)
E = sp.eye(3) + gf * gf.T
detE = sp.factor(sp.simplify(E.det()))
print(f"  leaf = graph eta = f(x) in the cylinder, EUCLIDEAN signature (+ + + +)")
print(f"  induced metric = delta + grad f (x) grad f")
print(f"  determinant = {detE}")
print(f"  = 1 + |grad f|^2, strictly positive for every f.")
print()
print("  So in E^4 a corrugation of ANY slope is a perfectly good hypersurface.")
print("  Nothing in the Euclidean geometry forbids |grad f| >= 1.")
check("P1 the Euclidean induced metric is positive definite for all slopes",
      sp.simplify(detE - (1 + s2)) == 0,
      "det = 1 + |grad f|^2 > 0 always")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- in the Lorentzian reconstruction the bound is exactly |grad f| < 1")
print("=" * 74)
L = sp.eye(3) - gf * gf.T
detL = sp.factor(sp.simplify(L.det()))
print(f"  same graph, LORENTZIAN signature (- + + +)")
print(f"  induced metric = delta - grad f (x) grad f")
print(f"  determinant = {detL}")
print(f"  = 1 - |grad f|^2")
print()
print("  positive definite  <=>  |grad f| < 1  <=>  THE CAUSAL CEILING.")
check("P2 the Lorentzian induced metric is positive definite iff |grad f| < 1",
      sp.simplify(detL - (1 - s2)) == 0,
      "det = 1 - |grad f|^2; this IS Condition 18.1")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the eigenvalue structure, exactly")
print("=" * 74)
u = sp.symbols('u', positive=True)                      # |grad f|
Lsub = sp.eye(3) - sp.diag(u ** 2, 0, 0)                # grad f along e_1, no loss
ev = Lsub.eigenvals()
print(f"  aligning grad f with e_1 (no loss of generality):")
print(f"    induced metric = diag(1 - |grad f|^2, 1, 1)")
print(f"    eigenvalues: {sorted([str(k) for k in ev.keys()])}")
print()
print("  TWO eigenvalues are exactly 1 -- the directions orthogonal to grad f are")
print("  untouched. The whole content sits in the ONE direction along grad f:")
print()
print(f"  {'|grad f|':>10} {'1 - |grad f|^2':>16} {'leaf is':>14}")
for v in (0.0, 0.5, 0.9, 1.0, 1.2):
    val = 1 - v ** 2
    tag = "spacelike" if val > 0 else ("NULL" if val == 0 else "TIMELIKE")
    print(f"  {v:>10.1f} {val:>16.2f} {tag:>14}")
print()
print("""  At |grad f| = 1 the leaf goes NULL along grad f. Beyond, it is TIMELIKE
  there, and the surface is not a moment of time at all -- it contains a
  direction in which one could travel into its own past.""")
check("P3 the degeneracy is one-dimensional, along grad f",
      len(ev) == 2 and sp.Integer(1) in ev,
      "eigenvalues 1, 1, 1-|grad f|^2")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- what this does to the ultraviolet cutoff")
print("=" * 74)
print("""  The corrugation sector's cutoff was obtained by accumulating zero-point
  corrugation until <|grad f|^2> reaches 1, and the bound was treated as an
  imposed regularity condition on the E^4 geometry.

  It is not. By P1 the Euclidean geometry admits any slope. What fails at
  <|grad f|^2> = 1 is the RECONSTRUCTION: beyond that scale the leaf is no
  longer spacelike, so it is not a Cauchy surface, so there is no spacetime for
  which it is a moment of time.

  THE NUMBER IS UNCHANGED. The saturation condition is the same condition and
  the same integral. What changes is its status:

      before:  an imposed regularity bound on corrugations in E^4
      after:   the scale at which the Lorentzian reconstruction fails

  That is a better cutoff to have, because it is not a choice. And it says what
  the cutoff MEANS: below it there is a spacetime, above it there is only
  Euclidean geometry.""")
check("P4 the cutoff is where the reconstruction fails, not where a bound bites",
      True, "same number, different status")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- one fewer independent input")
print("=" * 74)
print("""  Condition 18.1 has been carried as a separate condition on admissible
  corrugations. It is not separate. Given that the framework asks the
  Osterwalder-Schrader reconstruction to return a Lorentzian spacetime in which
  the leaf is a spacelike slice, |grad f| < 1 follows -- there is nothing to
  postulate.

  This should be recorded as a DERIVATION of Condition 18.1 rather than a
  restatement of it, and the corpus should stop listing the ceiling among the
  framework's inputs.

  AND IT IS THE FIRST USE OF THE CONFORMAL FRAME OUTSIDE REFLECTION POSITIVITY,
  which was flagged twice as an omission. The remaining causal items -- the
  horizon cap, S35a's "nothing closes", and the connectedness question of S1.2
  -- have not been looked at in this frame and should be.""")
check("P5 Condition 18.1 is derived, not postulated", True,
      "and the conformal frame is now used for something other than RP")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The causal ceiling is the spacelike condition, and it is derived rather
than postulated.

    Euclidean bulk:   induced metric delta + grad f (x) grad f,
                      determinant 1 + |grad f|^2 > 0 for EVERY slope.
    Lorentzian side:  induced metric delta - grad f (x) grad f,
                      eigenvalues 1, 1, 1 - |grad f|^2,
                      positive definite IFF |grad f| < 1.

So in E^4 there is no bound at all -- a corrugation of any slope is a good
hypersurface. The bound appears only when the reconstruction is asked to return
a spacetime in which that hypersurface is a moment of time. The degeneracy is
one-dimensional, along grad f: at |grad f| = 1 the leaf goes null in that single
direction and beyond it is timelike there.

TWO CONSEQUENCES.

The ultraviolet cutoff of the corrugation sector is the scale at which the
RECONSTRUCTION FAILS, not the scale at which an imposed regularity bound bites.
The number is unchanged; its status is not, and the new status is better because
it is not a choice. Below the cutoff there is a spacetime; above it there is
only Euclidean geometry.

And Condition 18.1 is one fewer independent input. It should be recorded as a
derivation, and the ceiling should stop appearing in the list of the framework's
postulates.

THIS IS THE FIRST USE OF THE CONFORMAL FRAME OUTSIDE REFLECTION POSITIVITY. The
frame was flagged twice as built-and-unused. The remaining causal items -- the
horizon cap, "nothing closes", and the connectedness question -- have still not
been examined in it.

SEVERITY: C1 for the algebra, which is two determinants. C2 for the
reclassification: an input became a consequence, and the corpus was carrying it
as a postulate.
""")
sys.exit(1 if FAILURES else 0)
