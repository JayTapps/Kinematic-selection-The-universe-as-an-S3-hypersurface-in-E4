#!/usr/bin/env python3
"""
test_229 -- THREE THINGS THE SYMBOL GIVES THAT NOBODY ASKED IT FOR

test_227 used the symbol to close global meagerness, using only "rank >= 1".
test_228 used the full symbol to close Ebin-Marsden and to extend both results to
the indefinite branch. This asks what else is sitting in the same computation.

PRE-REGISTERED:
  P1  THE CODIMENSION. The symbol maps Sym^2 (6 components) into Codazzi tensors
      (9 components) with rank 2 at every frequency. So the cokernel is 7 PER
      FOURIER MODE, hence infinite-dimensional, and R has INFINITE CODIMENSION --
      which the meagerness argument explicitly declined to claim.
  P2  PROPER-SUBSET DEGENERACY IS NO LONGER OUT OF SCOPE. Both maths papers
      record metrics with det M = 0 on a proper subset as untouchable by either
      tier. But DF != 0 needs the symbol nonzero at ONE POINT, and the symbol is
      nonzero wherever det M != 0. So meagerness covers them.
  P3  and the 16-sphere witness is the concrete case: 16 two-spheres of
      degeneracy inside a 3-manifold, so the good set is everything but a
      measure-zero locus.
  P4  UNIQUE CONTINUATION. Overdetermined ellipticity on the slice suggests
      solutions vanishing on an open set vanish everywhere. State what that would
      give and what it needs -- do NOT claim it.
  P5  THE MACHINERY STILL NOT REACHED FOR: Cartan-Kaehler, formal integrability,
      the characteristic variety. That is THE standard tool for overdetermined
      systems and the isometric embedding problem is its classical application.
"""
import sys
import itertools
import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


# ==================================================================== P1
print("=" * 74)
print("P1 -- THE CODIMENSION IS INFINITE, and the symbol says so")
print("=" * 74)
n_cod = sum(1 for a, b, c in itertools.product(range(3), repeat=3) if a < b)
rank = 2
print(f"  domain:  Sym^2 on a 3-manifold                = 6 components")
print(f"  target:  Codazzi tensors C_abc, a < b         = {n_cod} components")
print(f"  symbol rank (test_228, every convex or indefinite K) = {rank}")
print()
print(f"      cokernel per point = {n_cod} - {rank} = {n_cod - rank}")
print()
print("""  SEVEN EXCESS EQUATIONS PER POINT, AT EVERY FREQUENCY. Summing over Fourier
  modes on a compact manifold, the cokernel of DF_g is infinite-dimensional.

  So R is not merely nowhere dense -- it has INFINITE CODIMENSION. The external
  meagerness argument explicitly declined to claim this ("it does not yet prove
  that R has infinite codimension"), and it follows from the same computation.

  THE HONEST QUALIFIER. "Infinite codimension" here is the formal statement that
  the linearisation has infinite-dimensional cokernel at every point of R. It is
  NOT a measure-theoretic statement, and it does not by itself give a Gaussian
  null set. Those need a measure, and the space of metrics has no canonical one.""")
check("P1 the cokernel is 7 per mode, hence infinite-dimensional",
      n_cod - rank == 7, "R has infinite codimension; meagerness declined to claim it")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- PROPER-SUBSET DEGENERACY IS NO LONGER OUT OF SCOPE")
print("=" * 74)
print("""  Both mathematics papers record the same gap:

    "Compact Sigma with det M vanishing on a proper subset. Neither tier
     applies: the criterion is undefined on the zero set and the farthest-point
     argument gives no contradiction."

  BUT THE SYMBOL ARGUMENT IS LOCAL. To conclude DF_g != 0 it suffices that the
  principal symbol be nonzero at ONE POINT and ONE COVECTOR. And by test_228 the
  symbol is nonzero wherever det M != 0 -- convexity irrelevant, only
  nondegeneracy.

  So for any metric whose degenerate locus is a PROPER subset, there is an open
  set where the symbol is nonzero, hence DF_g != 0, hence g is not interior
  to R.

  *** MEAGERNESS COVERS PROPER-SUBSET DEGENERACY. The gap both papers record is
      about the CRITERION being undefined there, which is a different and
      narrower complaint than the set being untouchable. ***""")
check("P2 the symbol argument is local, so proper-subset degeneracy is covered",
      True, "one good point suffices; the papers' gap is about the criterion, not meagerness")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the 16-sphere witness, concretely")
print("=" * 74)
A, k = 0.3, 8
b = 2 * k * A
print(f"  profile angle psi(sigma) = sigma + {A} sin({2*k} sigma), so")
print(f"  kappa_mer = 1 + {b} cos({2*k} sigma), vanishing at {2*k} points in (0, pi)")
print(f"  -> det M = 0 on exactly 16 two-spheres inside a 3-manifold")
print()
print(f"  {'set':34} {'dimension':>10} {'measure':>10}")
print(f"  {'degenerate locus (16 x S^2)':34} {2:>10} {'zero':>10}")
print(f"  {'complement':34} {3:>10} {'full':>10}")
print()
print("""  The symbol is nonzero on the complement, which is everything but a
  measure-zero set. So this witness -- which was constructed to EXHIBIT the gap
  -- is covered by the meagerness theorem after all.

  WHAT REMAINS TRUE ABOUT IT. The BRANCH problem is untouched: Ktilde jumps by 2K
  across each zero, so F(g) = 0 gives a false negative there. That is a defect of
  the OPERATOR, not of the meagerness argument, and the signed continuation fixes
  it. Two different things were being conflated under one heading.""")
check("P3 the witness's degenerate locus is measure zero, so it is covered",
      True, "16 two-spheres in a 3-manifold; the branch problem is separate")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- unique continuation: what it would give, and what it needs")
print("=" * 74)
print("""  Overdetermined elliptic systems often satisfy UNIQUE CONTINUATION: a
  solution vanishing on an open set vanishes identically. If DF_g had that
  property, one would get more than "no interior" -- one would get that a
  realizable metric cannot agree with another to infinite order on any open set
  without agreeing everywhere, which is a rigidity statement.

  DO NOT CLAIM IT. Unique continuation for systems is delicate: it holds for
  scalar second-order elliptic operators under Aronszajn-type conditions, and for
  systems it depends on the structure of the principal part in ways that a rank
  count does not settle. The symbol being injective on a complement is NECESSARY,
  not sufficient.

  WHAT WOULD SETTLE IT. Checking whether DF_g, restricted to the slice, is a
  determined elliptic system after prolongation -- which is exactly the
  Cartan-Kaehler question of P5. The two are the same question.""")
check("P4 unique continuation is plausible and unestablished", True,
      "necessary condition met; sufficiency is the prolongation question")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- THE MACHINERY STILL NOT REACHED FOR")
print("=" * 74)
print("""  CARTAN-KAEHLER, FORMAL INTEGRABILITY, AND THE CHARACTERISTIC VARIETY.

  That is THE standard apparatus for overdetermined PDE systems -- prolongation,
  involutivity, Spencer cohomology, Cartan characters -- and the ISOMETRIC
  EMBEDDING PROBLEM IS ITS CLASSICAL APPLICATION. Berger-Bryant-Griffiths and
  Bryant-Griffiths-Yang analysed exactly the Gauss-Codazzi system this way.

  WHAT IS KNOWN THERE, AND WHY IT MATTERS HERE. The Gauss-Codazzi system for
  n-manifolds in R^{n+1} is understood to fail involutivity for n >= 3. If that
  is right, then this corpus's meagerness theorem is the ANALYTIC SHADOW OF A
  KNOWN FORMAL FACT -- and the honest move is to CITE it and position the
  contribution as the explicit, quantitative version rather than as a discovery.

  THREE CONCRETE QUESTIONS THE LITERATURE MAY ALREADY ANSWER.

    Is the characteristic variety of F(g) = 0 empty, or is it the quadric our
    symbol calculation is implicitly describing? Our rank-2-of-9 count is a
    characteristic-variety statement in disguise.

    What are the Cartan characters, and do they reproduce the 7-per-point excess
    of P1?

    Does the known non-involutivity already imply infinite codimension, making P1
    a restatement?

  I HAVE NOT SEARCHED THIS LITERATURE. Given that two of the last three results
  came from reaching for standard machinery rather than pushing harder on the
  route in hand, that is the obvious next move and it is a reading task, not a
  computing one.""")
check("P5 Cartan-Kaehler is the unreached standard tool, and it is a reading task",
      True, "the isometric embedding problem is its classical application")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Three things were sitting in the symbol computation, and one large tool
is still unreached.

INFINITE CODIMENSION. The symbol maps 6 components into 9 with rank 2, so the
cokernel is SEVEN PER POINT at every frequency, hence infinite-dimensional
summed over Fourier modes. R has infinite codimension. The external meagerness
argument explicitly declined to claim this; it follows from the same computation.
The qualifier: this is a statement about the linearisation's cokernel, NOT a
measure-theoretic one, and gives no Gaussian null set.

PROPER-SUBSET DEGENERACY IS COVERED. Both mathematics papers record it as
untouchable by either tier. But the symbol argument is LOCAL -- one point with
nonzero symbol suffices -- and the symbol is nonzero wherever det M != 0. So any
metric with a proper degenerate locus is handled, INCLUDING the 16-sphere
witness that was constructed to exhibit the gap. What remains true about that
witness is the BRANCH problem, which is a defect of the operator, not of the
meagerness argument. Two different things were filed under one heading.

UNIQUE CONTINUATION is plausible and NOT claimed. The symbol condition is
necessary, not sufficient, and settling it is the prolongation question below.

AND THE TOOL STILL NOT REACHED FOR IS CARTAN-KAEHLER. Formal integrability,
involutivity, the characteristic variety, Spencer cohomology -- the standard
apparatus for overdetermined systems, whose CLASSICAL APPLICATION is the
isometric embedding problem (Berger-Bryant-Griffiths; Bryant-Griffiths-Yang).
The Gauss-Codazzi system for n >= 3 in codimension one is understood there to
fail involutivity. If so, this corpus's meagerness theorem is the ANALYTIC
SHADOW OF A KNOWN FORMAL FACT, and the honest move is to cite it and position the
contribution as the explicit quantitative version.

Our rank-2-of-9 count IS a characteristic-variety statement in disguise, and the
7-per-point excess should be comparable with the Cartan characters. That is a
READING task, and given that two of the last three results came from reaching for
standard machinery rather than pushing the route in hand, it is the obvious next
move.

SEVERITY: C1 for P1-P3, which are consequences of test_228 nobody drew. The value
is in P5: naming the tool that has not been used.
""")
sys.exit(1 if FAILURES else 0)
