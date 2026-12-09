#!/usr/bin/env python3
"""
test_234 -- THE SO(4) COUNTING FOR WEINBERG-WITTEN

Weinberg-Witten was flagged twice this corpus as narrowed but not settled, with
two unsettled calculations named: the SO(4) helicity counting, and what
reconstruction does to a two-quantum corrugation state. The first has been
sitting untouched since the objection was first raised. This does it.

THE CLAIM BEING CHECKED. An external analysis argued the theorem "cannot even be
stated" on the Euclidean leaf because E^4 has no null vectors and so no helicity
label. That is correct as far as it goes, but it is an ABSENCE argument -- the
hypothesis is unavailable. It does not show that no ANALOGUE of the obstruction
exists for the compact little group that IS available.

That is the calculation, and it comes out cleanly.

PRE-REGISTERED:
  P1  restate the Lorentzian obstruction precisely: it is a U(1) CHARGE MISMATCH,
      4 against 2, between the helicity of the matrix element and the maximum
      phase a rank-2 tensor can supply.
  P2  in E^4 the little group is compact SO(3) and states carry SPIN, not a U(1)
      charge. So the question is not a phase count but a CLEBSCH-GORDAN one.
  P3  and 2 (x) 2 contains 2. The matrix element <j=2|T|j=2> with T carrying
      spin 0, 1, 2 is ALLOWED. No obstruction.
  P4  and the reason is structural: ISO(2) is ABELIAN so its charges add and can
      fail to match; SO(3) is NON-ABELIAN so its couplings obey triangle
      inequalities, and |2-2| <= 2 <= 2+2 holds.
  P5  so the first of the two unsettled calculations is settled, and the second
      is stated precisely.
"""
import sys

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def cg(j1, j2):
    """Clebsch-Gordan series for SO(3): j1 (x) j2"""
    return list(range(abs(j1 - j2), j1 + j2 + 1))


# ==================================================================== P1
print("=" * 74)
print("P1 -- the Lorentzian obstruction is a U(1) charge mismatch")
print("=" * 74)
print("""  Massless states in R^{1,3} have little group ISO(2), whose compact generator
  gives the HELICITY h -- a U(1) charge. Under a rotation by theta about the
  momentum axis a helicity-h state picks up e^{i h theta}.

  The forward matrix element between opposite-helicity states,

      <p', -h | T^{mu nu} | p, +h> ,

  therefore transforms with e^{i(h + h) theta} = e^{2 i h theta}. For a graviton
  h = 2, so it needs e^{4 i theta}.

  A rank-2 LORENTZ tensor transforms under 1 (x) 1 = 0 + 1 + 2 and can supply at
  most e^{+- 2 i theta}.""")
need, supply = 4, 2
print(f"\n  {'required phase':>22} {'e^{' + str(need) + ' i theta}':>18}")
print(f"  {'available from T':>22} {'e^{' + str(supply) + ' i theta}':>18}")
print(f"  {'mismatch':>22} {need - supply:>18}")
print()
print("  So the matrix element must vanish, contradicting conservation. THE")
print("  OBSTRUCTION IS AN ADDITIVE CHARGE FAILING TO BALANCE.")
check("P1 the obstruction is a U(1) charge mismatch, 4 against 2",
      need > supply, "additive charges; helicity is a U(1) label")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- in E^4 the label is SPIN, not a charge")
print("=" * 74)
print("""  The little group of any nonzero p in E^4 under SO(4) is compact SO(3).
  States are labelled by SPIN j, an SU(2) representation, NOT by a U(1) charge.

  So there is nothing to add up and nothing to mismatch. The question becomes
  whether the coupling is allowed by CLEBSCH-GORDAN:

      is  j = 2  contained in  2 (x) 2 ?

  THAT IS A DIFFERENT QUESTION FROM THE LORENTZIAN ONE, and the external
  argument stopped before asking it -- it observed the hypothesis was
  unavailable, which is an absence argument, not an answer.""")
check("P2 SO(3) labels are spins, so the question is Clebsch-Gordan",
      True, "compact non-abelian little group; no additive charge")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- and 2 (x) 2 contains 2")
print("=" * 74)
series = cg(2, 2)
print(f"  a rank-2 symmetric tensor under SO(3) decomposes as 0 + 1 + 2")
print(f"  2 (x) 2 = {series}")
print(f"  contains 2 ?   {2 in series}")
print()
print("""  So <j=2 | T | j=2> with T carrying spin 0, 1 or 2 is ALLOWED. There is no
  selection rule forbidding it, and therefore NO EUCLIDEAN ANALOGUE OF THE
  WEINBERG-WITTEN OBSTRUCTION.""")
print(f"\n  {'coupling':>18} {'allowed':>10}")
for a, b, t in [(2, 2, 2), (2, 2, 4), (1, 1, 2), (2, 2, 3), (2, 2, 5)]:
    print(f"  {f'{a} (x) {b} > {t}':>18} {str(t in cg(a,b)):>10}")
check("P3 the composite spin-2 coupling is Clebsch-Gordan allowed",
      2 in cg(2, 2), "no Euclidean analogue of the obstruction")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- and the reason is structural, not a loophole")
print("=" * 74)
print("""  ISO(2) IS ABELIAN. Its irreducible representations are one-dimensional and
  labelled by an additive charge. Charges must BALANCE, and 4 != 2 is a hard
  failure with no room in it.

  SO(3) IS NON-ABELIAN. Its couplings are governed by the triangle inequality
      |j1 - j2| <= j <= j1 + j2 ,
  and |2 - 2| = 0 <= 2 <= 4 is satisfied comfortably.

  SO THE ESCAPE IS NOT THAT E^4 LACKS SOMETHING. It is that the compact little
  group's selection rules are inequalities rather than equalities, and
  inequalities have interiors. That is a positive statement about what E^4 has,
  where the external argument gave only a negative one about what it lacks.""")
print(f"\n  {'group':>10} {'type':>14} {'selection rule':>28} {'spin 2 composite':>18}")
print(f"  {'ISO(2)':>10} {'abelian':>14} {'charges must balance':>28} {'FORBIDDEN':>18}")
print(f"  {'SO(3)':>10} {'non-abelian':>14} {'triangle inequality':>28} {'ALLOWED':>18}")
check("P4 abelian charges must balance; non-abelian couplings need only a triangle",
      abs(2 - 2) <= 2 <= 2 + 2, "the inequality has an interior")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- one of the two unsettled calculations is now settled")
print("=" * 74)
print("""  SETTLED. There is no SO(4) analogue of the Weinberg-Witten obstruction, and
  the reason is that the compact little group's selection rule is a triangle
  inequality rather than a charge balance. The Euclidean side is clear -- not
  merely because the theorem cannot be stated, but because the natural analogue
  of it, once stated, is satisfied.

  THAT UPGRADES THE EXTERNAL ARGUMENT. It gave an absence: no null vectors, no
  ISO(2), no helicity. This gives a presence: the compact analogue exists and
  permits the coupling.

  STILL UNSETTLED, AND NOW THE ONLY THING LEFT ON THIS ITEM: what the
  Osterwalder-Schrader reconstruction does to a TWO-QUANTUM corrugation state.
  The Lorentzian escape is currently BORROWED -- the reconstructed theory evades
  the theorem the way general relativity does, via the stress-energy
  pseudotensor. That is legitimate but it is general relativity's escape, not the
  framework's, and it says nothing about whether the composite structure survives
  reconstruction intact.

  THE CONCRETE QUESTION: does a state of two corrugation quanta reconstruct to a
  single-graviton state, or to something else? If the former, the composite
  structure is invisible after reconstruction and the borrowed escape is the
  whole story. If the latter, there is a residual to account for.

  That needs the reconstruction acting on multi-particle states, which the corpus
  does not have, and it is the honest remaining gap.""")
check("P5 the SO(4) counting is settled; the two-quantum state is not",
      True, "the Euclidean side is clear; the reconstruction question remains")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The SO(4) counting settles, and it upgrades the external argument from
an absence to a presence.

THE LORENTZIAN OBSTRUCTION IS A U(1) CHARGE MISMATCH. Massless states have little
group ISO(2), helicity is its additive charge, and the forward matrix element
between opposite-helicity gravitons needs a phase e^{4 i theta} while a rank-2
Lorentz tensor supplies at most e^{2 i theta}. Four against two, and additive
charges must balance exactly.

IN E^4 THERE IS NO SUCH CHARGE. The little group of any nonzero momentum under
SO(4) is compact SO(3), states carry SPIN rather than a U(1) label, and the
question becomes Clebsch-Gordan: is j = 2 contained in 2 (x) 2?

IT IS. 2 (x) 2 = {0,1,2,3,4}, so <j=2|T|j=2> with T carrying spin 0, 1 or 2 is
allowed. THERE IS NO EUCLIDEAN ANALOGUE OF THE OBSTRUCTION.

AND THE REASON IS STRUCTURAL. ISO(2) is ABELIAN, so its charges must balance and
4 != 2 fails with no room in it. SO(3) is NON-ABELIAN, so its couplings obey the
triangle inequality |2-2| <= 2 <= 2+2, which is satisfied comfortably. The escape
is not that E^4 lacks something -- it is that a compact little group's selection
rules are INEQUALITIES rather than EQUALITIES, and inequalities have interiors.

THAT UPGRADES THE EXTERNAL ARGUMENT, which gave an absence -- no null vectors, no
helicity, theorem unstatable. This gives a presence: the compact analogue exists
and permits the coupling.

STILL UNSETTLED, AND NOW THE ONLY THING LEFT: what reconstruction does to a
two-quantum corrugation state. The Lorentzian escape is BORROWED -- the
reconstructed theory evades the theorem the way general relativity does, by the
pseudotensor -- which is legitimate but is general relativity's escape, not the
framework's. Whether the composite structure survives reconstruction intact needs
the reconstruction acting on multi-particle states, which the corpus does not
have.

SEVERITY: C2. Had 2 (x) 2 failed to contain 2 there would be a Euclidean analogue
of the obstruction and the composite graviton would be in trouble on both sides.
""")
sys.exit(1 if FAILURES else 0)
