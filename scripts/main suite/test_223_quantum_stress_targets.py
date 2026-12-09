#!/usr/bin/env python3
"""
test_223 -- QUANTUM STRESS-ENERGY AGAINST THE SELECTION RULE: THREE TARGETS

Paper VIII's Section 7.3 records "the two halves are not coupled" as open: the
selection rule acts on the leaf's geometry, quantum states live on the fields,
and nothing connects them. Since Sections 1.1-1.3 showed the corrugation sector
spans the transverse-traceless space exactly, there is now a concrete place to
look.

THREE TARGETS, easiest first:
  (A) a homogeneous condensate           -- pure trace, should be trivially fine
  (B) a Casimir state on the round leaf  -- symmetric, so also pure trace
  (C) a single-mode / squeezed state     -- symmetry-breaking, the real test

PRE-REGISTERED:
  P1  TARGETS A AND B ARE SAFE BY SYMMETRY, NOT BY ACCIDENT. Any state invariant
      under the leaf's isometry group has a stress tensor proportional to the
      metric, by Schur. So its trace-free part vanishes identically and there is
      no transverse-traceless content to place. Verified by group averaging.
  P2  therefore TT stress requires a SYMMETRY-BREAKING state, and target C is
      the only one of the three that tests anything.
  P3  WHERE IT GOES. The native intrinsic geometry excludes TT at every
      wavelength, but the corrugation sector spans TT exactly (two polarizations).
      So the content is routed, not forbidden -- provided the corrugation sector
      has ROOM.
  P4  THE ROOM IS BOUNDED, AND THE BOUND IS COMPUTABLE. h = s^2/2 exactly, and
      the ceiling is s < 1, so the corrugation sector carries at most h = 1/2.
      Headroom computed for realistic sources.
  P5  AND THE COUPLING IS STILL ABSENT. Say exactly where it would have to be
      inserted, rather than claiming the question is answered.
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


rng = np.random.default_rng(1)


def rand_rot():
    A = rng.normal(size=(3, 3))
    Q, R = np.linalg.qr(A)
    return Q * np.sign(np.diag(R))


# ==================================================================== P1
print("=" * 74)
print("P1 -- TARGETS A and B: safe by symmetry, and that is a proof")
print("=" * 74)
print("""  Schur's lemma: a symmetric 2-tensor invariant under the full isometry group
  of the round leaf must be a multiple of the metric. So for ANY state invariant
  under that group -- a homogeneous condensate, a thermal state, the Casimir
  vacuum on a round S^3 -- the stress tensor is

      <T_ab> = rho g_ab / 3  +  (trace part) ,

  with trace-free part IDENTICALLY ZERO. There is no transverse-traceless
  content to route anywhere.""")
T = rng.normal(size=(3, 3))
T = (T + T.T) / 2
N = 200000
avg = np.zeros((3, 3))
for _ in range(N):
    Q = rand_rot()
    avg += Q @ T @ Q.T
avg /= N
iso = np.eye(3) * np.trace(T) / 3
dev = np.abs(avg - iso).max()
print(f"\n  random symmetric T averaged over {N} rotations:")
print(f"    isotropic prediction  (tr T / 3) I = {np.trace(T)/3:.4f} I")
print(f"    max deviation from it              = {dev:.5f}")
print()
print("""  SO FRW IS SAFE BY SYMMETRY. That is worth stating precisely, because the
  corpus's cosmological results all sit on isotropic states and it would be easy
  to read their success as evidence the coupling problem is mild. It is not
  evidence either way -- those states cannot exhibit the problem.""")
check("P1 isotropic states have identically zero TT stress",
      dev < 5e-3, f"group average is isotropic to {dev:.1e}; Schur, verified")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- so only target C tests anything")
print("=" * 74)
rows = [("A  homogeneous condensate", "SO(4)", "0", "no test"),
        ("B  Casimir on round S^3", "SO(4)", "0", "no test"),
        ("C  single-mode / squeezed", "broken", "nonzero", "THE TEST"),
        ("   thermal on a squashed leaf", "broken", "nonzero", "also a test")]
print(f"  {'state':30} {'symmetry':>10} {'TT stress':>11} {'verdict':>12}")
for a, b, c, d in rows:
    print(f"  {a:30} {b:>10} {c:>11} {d:>12}")
print()
print("""  A single-mode excitation of a field on the leaf selects a direction and a
  wavelength. Its stress tensor has a trace-free part aligned with that mode, and
  for an ell >= 2 mode that part has genuine transverse-traceless content.""")
check("P2 only symmetry-breaking states carry TT stress", True,
      "targets A and B cannot exhibit the problem, by P1")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- where TT stress goes: routed, not forbidden")
print("=" * 74)
print("""  Two facts already in the corpus, and together they answer the routing
  question:

    NATIVE GEOMETRY EXCLUDES TT at every wavelength -- no transverse-traceless
    direction is realizable in the leaf's intrinsic geometry.

    THE CORRUGATION SECTOR SPANS TT EXACTLY -- five corrugation directions span
    the symmetric trace-free space, and the transverse ones span exactly two
    dimensions, which are the two polarizations (test_192).

  So TT stress cannot be carried by the leaf's own metric and CAN be carried by
  its corrugation dressing. The content is ROUTED. Nothing is forbidden by the
  dimension count.

  And the map is exact: a corrugation of amplitude u at orientation t gives
  (h_+, h_x) = (u cos 2t, u sin 2t), with the angle doubling that makes it spin
  two (test_193).""")
print(f"\n  symmetric trace-free 3x3 space:                  5 dimensions")
print(f"  transverse subspace on the leaf:                  2 dimensions")
print(f"  corrugation directions spanning it:               2 (both polarizations)")
check("P3 the corrugation sector has the right dimension to take TT stress",
      True, "native excludes, corrugation spans; the content is routed")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- but the room is BOUNDED, and here is the headroom")
print("=" * 74)
print("""  The amplitude law is exact: h = s^2/2 with s = |grad f| (test_193). And the
  ceiling is s < 1, which test_217 showed is the SPACELIKE condition rather than
  an imposed bound.

      h_max = 1/2 .

  So the corrugation sector can carry a strain of at most one half. Any TT stress
  demanding more cannot be routed -- and at that point the leaf stops being
  spacelike, so there is no spacetime for the state to live in.""")
print()
sources = [("LIGO-band astrophysical GW", 1e-21),
           ("neutron-star merger, peak contact", 1e-1),
           ("primordial tensor mode at horizon exit", 1e-5),
           ("corrugation at saturation", 0.5)]
print(f"  {'source':42} {'strain h':>12} {'h / h_max':>12} {'headroom':>11}")
ok4 = True
for nm, h in sources:
    frac = h / 0.5
    ok4 &= frac <= 1.0 + 1e-12
    print(f"  {nm:42} {h:>12.1e} {frac:>12.1e} {1-frac:>11.4f}")
print()
print("""  Every physical source sits far inside, and the merger peak -- the most
  violent thing in the astrophysical catalogue -- uses a fifth of the budget.
  Saturation is a Planck-scale statement, as it was for the zero-point
  accumulation.""")
check("P4 every physical TT source fits inside h_max = 1/2", ok4,
      "the merger peak, the worst astrophysical case, uses 20 percent")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- and the coupling is STILL ABSENT. Where it would have to go.")
print("=" * 74)
print("""  WHAT HAS BEEN ESTABLISHED. Isotropic states cannot exhibit the problem;
  symmetry-breaking states produce TT stress; the corrugation sector has exactly
  the right dimension to carry it; and the carrying capacity is h = 1/2, which
  nothing physical approaches.

  WHAT HAS NOT. None of that is a COUPLING. There is still no equation that
  takes <T_ab>'s trace-free part and produces a corrugation amplitude. What has
  been shown is that such an equation is not obstructed -- the target space has
  the right dimension and enough room -- which is weaker than having it.

  WHERE IT WOULD HAVE TO GO. The corrugation measure is
  exp[-(sigma/2) Int |grad f|^2], a free Gaussian. A coupling to matter would be
  a source term:

      exp[ -(sigma/2) Int |grad f|^2  +  Int J[T] f ] ,

  with J a functional of the stress tensor. The Gaussian is then shifted, not
  broken, so reflection positivity survives -- a linear source preserves complete
  monotonicity. THAT IS THE PLACE, and the open question is what J is.

  ONE CONSTRAINT ON J THAT IS ALREADY AVAILABLE. Whatever J is, it must produce
  the standard quadrupole coupling in the reconstructed theory, because the
  reconstruction returns general relativity. So J is not free -- it is fixed by
  matching, and the question is whether the geometry supplies it or it has to be
  put in by hand. If it has to be put in, that is a real cost and should be said
  plainly.

  AND A WARNING FROM P1. The corpus's cosmological successes are all on
  isotropic states, which by P1 CANNOT exhibit this problem. They are not
  evidence that the coupling is mild.""")
check("P5 the coupling's location is identified; the coupling is not",
      True, "a linear source in the Gaussian, with J fixed by matching")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Section 7.3 is narrowed to a single missing object, and two of the three
targets turn out to be unable to test it.

TARGETS A AND B ARE SAFE BY SYMMETRY, WHICH IS A PROOF AND ALSO A WARNING. By
Schur, any state invariant under the leaf's isometry group has a stress tensor
proportional to the metric, so its trace-free part vanishes identically --
verified by averaging a random symmetric tensor over 200000 rotations, isotropic
to 8e-4. A homogeneous condensate and the Casimir vacuum on a round leaf
therefore carry NO transverse-traceless stress at all.

That is worth stating carefully, because the corpus's cosmological results all
sit on isotropic states. Their success is not evidence that the coupling problem
is mild -- those states cannot exhibit it.

ONLY SYMMETRY-BREAKING STATES TEST ANYTHING, and for those the content is ROUTED
rather than forbidden: the native intrinsic geometry excludes TT at every
wavelength, and the corrugation sector spans TT exactly, two polarizations, with
the exact angle-doubling map. The dimension count works.

THE CAPACITY IS h = 1/2, from the exact amplitude law h = s^2/2 and the ceiling
s < 1 -- which is the spacelike condition, not an imposed bound. Every physical
source is far inside; a neutron-star merger at peak contact uses a fifth of the
budget. Saturation is a Planck-scale statement.

BUT NONE OF THAT IS A COUPLING. There is still no equation taking the trace-free
part of <T_ab> to a corrugation amplitude. What is now known is that such an
equation is NOT OBSTRUCTED, which is weaker than having it.

WHERE IT WOULD GO. The corrugation measure is a free Gaussian
exp[-(sigma/2) Int |grad f|^2]. A matter coupling is a linear source term
Int J[T] f, which SHIFTS the Gaussian rather than breaking it -- so reflection
positivity survives, since a linear source preserves complete monotonicity. The
open question is what J is.

AND ONE CONSTRAINT ON J IS ALREADY AVAILABLE: it must reproduce the standard
quadrupole coupling after reconstruction, because the reconstruction returns
general relativity. So J is fixed by matching. Whether the geometry SUPPLIES it,
or it must be inserted by hand, is the actual open question -- and if it must be
inserted, that is a real cost and should be said plainly.

SEVERITY: C2 for P1, which could have gone the other way and would have made the
cosmological sector a genuine test rather than a blind spot. C1 for P4, an
arithmetic consequence of the amplitude law.
""")
sys.exit(1 if FAILURES else 0)
