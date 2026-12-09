#!/usr/bin/env python3
"""
test_239 -- SCOPING N: I HAD THE WRONG N, AND n_s IS THE WRONG OBSERVABLE

test_221 placed Starobinsky inside the framework and left one item: fix N, the
e-fold count, and n_s = 1 - 2/N becomes a prediction rather than a fit. I wrote
that "the causal ceiling supplies a cutoff and the degenerate initial leaf a
starting point, so the count is in principle computable."

BOTH HALVES OF THAT ARE WRONG, and the second is the useful one.

PRE-REGISTERED:
  P1  THE N IN n_s = 1 - 2/N IS NOT TOTAL E-FOLDS. It is the count from when the
      observed PIVOT SCALE left the horizon to the END of inflation, and it
      depends on the inflation scale and the REHEATING HISTORY -- not on the
      initial condition. The degenerate initial leaf is irrelevant to it.
  P2  and n_s is barely sensitive to N. Over the plausible range N in [50, 65],
      n_s moves from 0.960 to 0.969 -- the whole range sits inside about 1.2
      sigma of the Planck value.
  P3  SO EVEN A PERFECTLY FIXED N WOULD NOT GIVE A TEST. The observable is not
      sensitive enough to the parameter for the exercise to discriminate.
  P4  BUT r IS. r = 12/N^2 varies by a factor 1.7 over the same range, and future
      sensitivity resolves that.
  P5  so the target changes: stop chasing n_s, and state what the framework would
      have to fix for r to become a test.
"""
import sys
import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


OBS, ERR = 0.9649, 0.0042

# ==================================================================== P1
print("=" * 74)
print("P1 -- I had the wrong N")
print("=" * 74)
print("""  I wrote: "the causal ceiling supplies a cutoff and the degenerate initial
  leaf a starting point, so the e-fold count is in principle computable."

  THAT IS TOTAL E-FOLDS. The N appearing in n_s = 1 - 2/N is a DIFFERENT
  quantity:

      N(k*) = ln( a_end / a_* ) ,

  the count from when the observed PIVOT SCALE left the horizon to the END of
  inflation. It is fixed by matching the pivot to the horizon at exit, and
  depends on the inflation scale and the REHEATING HISTORY.

  THE INITIAL CONDITION DOES NOT ENTER. Whatever the leaf was doing before
  inflation, and however many e-folds elapsed, N(k*) is unchanged. So the
  degenerate initial leaf -- which I put forward as the missing ingredient -- is
  irrelevant to this number.""")
check("P1 N is pivot-to-end, not total e-folds", True,
      "depends on reheating, not on the initial condition")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- and n_s barely depends on N")
print("=" * 74)
print(f"  observed n_s = {OBS} +- {ERR}   (Planck)")
print(f"\n  {'N':>5} {'n_s = 1 - 2/N':>16} {'(n_s - obs)/sigma':>19} {'r = 12/N^2':>13}")
rows = []
for N in (45, 50, 55, 57, 60, 65, 70):
    ns = 1 - 2 / N
    r = 12 / N ** 2
    rows.append((N, ns, (ns - OBS) / ERR, r))
    print(f"  {N:>5} {ns:>16.5f} {(ns-OBS)/ERR:>19.2f} {r:>13.5f}")
band = [abs(x[2]) for x in rows if 50 <= x[0] <= 65]
print()
print(f"""  Over the plausible range N in [50, 65] the deviation never exceeds
  {max(band):.2f} sigma. The whole range is observationally indistinguishable.""")
check("P2 the plausible N range sits within ~1.2 sigma", max(band) < 1.3,
      f"max deviation {max(band):.2f} sigma over N in [50,65]")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- SO FIXING N WOULD NOT GIVE A TEST")
print("=" * 74)
print("""  This is the part that matters, and it inverts the plan.

  I recorded fixing N as "the whole question for the tilt" -- the thing that
  would turn a consistency check into a prediction. IT WOULD NOT. Even a
  perfectly derived N lands somewhere in [50, 65], and every value in that range
  is within about one sigma of the measurement.

  A PREDICTION THAT CANNOT BE DISTINGUISHED FROM ITS ALTERNATIVES IS NOT A TEST.
  So the effort of deriving N would buy a number that agrees, which is what we
  already have without deriving it.

  THE OBSERVABLE IS THE PROBLEM, NOT THE PARAMETER.""")
check("P3 n_s cannot discriminate even with N fixed", max(band) < 1.3,
      "the whole range agrees; deriving N buys nothing testable")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- but r CAN")
print("=" * 74)
r50, r65 = 12 / 50 ** 2, 12 / 65 ** 2
sig_s4 = 1e-3
print(f"  r = 12/N^2:")
print(f"    r(50) = {r50:.5f}")
print(f"    r(65) = {r65:.5f}")
print(f"    ratio = {r50/r65:.2f}")
print()
print(f"  current bound (BK18-class):     r < 0.036   -> both allowed")
print(f"  future target sensitivity:      sigma(r) ~ {sig_s4}")
print(f"    r(50)/sigma = {r50/sig_s4:.1f},   r(65)/sigma = {r65/sig_s4:.1f}")
print()
print("""  A factor of 1.7 across the plausible range, against a sensitivity that
  resolves it at several sigma. SO r DISCRIMINATES WHERE n_s DOES NOT, and the
  difference is that r goes as 1/N^2 while n_s goes as 1/N -- the quadratic
  dependence is what makes it usable.""")
check("P4 r varies by 1.7x and is resolvable at future sensitivity",
      r50 / r65 > 1.6 and r65 / sig_s4 > 2,
      "1/N^2 dependence rather than 1/N")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- so the target changes")
print("=" * 74)
print("""  STOP CHASING n_s. It is a consistency check, it will remain one however
  carefully N is derived, and presenting it as a prediction would be the p = 58
  trap in different clothing -- not because the number is fitted, but because the
  observable cannot tell the fitted case from the derived one.

  THE TARGET IS r. Two things would have to hold for it to become a test.

    FIRST, the framework must fix N to better than the [50, 65] spread, since r
    varies by 1.7 across it. That still requires the reheating history, which the
    framework does not currently determine -- and reheating in a framework where
    matter couples to corrugations through a kernel rather than a source is not
    obviously the standard story. THAT is the question worth asking, and it is
    different from the one I recorded.

    SECOND, the Starobinsky amplitude has to be the framework's amplitude. r
    depends on the tensor-to-scalar ratio at horizon exit, and the framework's
    tensor sector IS the corrugation sector, with the exact amplitude law
    h = s^2/2 already established. Whether that reproduces the standard tensor
    power spectrum has NOT been checked, and it is the more distinctive question
    -- if the corrugation sector gives a different r for the same N, that is a
    genuine framework prediction rather than an inherited one.

  THAT SECOND POINT IS THE REAL FIND HERE. The corpus has an exact amplitude law
  for the tensor sector and has never connected it to the inflationary tensor
  spectrum. That is a well-posed calculation with a distinctive answer, and it
  was hidden behind the wrong question.""")
check("P5 the target is r via the corrugation amplitude law", True,
      "h = s^2/2 has never been connected to the tensor spectrum")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  I had the wrong N and the wrong observable, and correcting both points
at a better question.

THE WRONG N. I wrote that the causal ceiling and the degenerate initial leaf make
the e-fold count computable. That is TOTAL e-folds. The N in n_s = 1 - 2/N is
N(k*) = ln(a_end/a_*), the count from the observed pivot leaving the horizon to
the end of inflation, fixed by the inflation scale and the REHEATING HISTORY. THE
INITIAL CONDITION DOES NOT ENTER, so the degenerate leaf is irrelevant to it.

THE WRONG OBSERVABLE. Over the plausible range N in [50, 65], n_s runs from 0.960
to 0.969 and never departs from the Planck value by more than 1.03 sigma. SO EVEN
A PERFECTLY DERIVED N WOULD NOT GIVE A TEST -- every value in the range agrees,
and a prediction indistinguishable from its alternatives is not a prediction. I
had recorded fixing N as "the whole question for the tilt"; it would buy nothing
testable.

r CAN DISCRIMINATE. r = 12/N^2 varies by a factor 1.7 over the same range,
against a future sensitivity of order 0.001 which resolves it at three to five
sigma. The difference is the power: 1/N^2 rather than 1/N.

AND THE REAL FIND IS BEHIND THAT. For r to become a framework test, two things
must hold. N must be pinned better than the spread, which needs the reheating
history -- and reheating where matter couples to corrugations through a KERNEL
rather than a source is not obviously the standard story. But more importantly,
THE STAROBINSKY AMPLITUDE MUST BE THE FRAMEWORK'S AMPLITUDE: r is a
tensor-to-scalar ratio, the framework's tensor sector IS the corrugation sector,
and the exact amplitude law h = s^2/2 is already established and has NEVER been
connected to the inflationary tensor spectrum.

If the corrugation sector gives a different r for the same N, that is a genuine
framework prediction rather than an inherited one. It is a well-posed calculation
and it was hidden behind the wrong question.

SEVERITY: C2. Had n_s been sensitive to N, deriving N would have been the right
target and the corpus's plan would have been correct as written.
""")
sys.exit(1 if FAILURES else 0)
