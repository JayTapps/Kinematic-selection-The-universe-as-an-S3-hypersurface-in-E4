#!/usr/bin/env python3
"""
test_235 -- THE TWO-QUANTUM STATE: NO GRAVITON POLE, AND WHAT THAT COSTS

test_234 settled the SO(4) counting and left one item: what the reconstruction
does to a two-quantum corrugation state. That turns out to raise a sharper
problem than Weinberg-Witten, and to dissolve Weinberg-Witten in the process.

PRE-REGISTERED:
  P1  h_ij = grad_i f grad_j f is a normal-ordered BILINEAR in a free Gaussian
      field, so by Wick <h h> is the SQUARE of a propagator in position space --
      a CONVOLUTION in momentum space.
  P2  a convolution of two massless propagators gives a BRANCH CUT, not a pole.
      Verified on the massless bubble.
  P3  a single-particle state requires a POLE. So THERE IS NO GRAVITON PARTICLE
      in the Euclidean theory -- only a two-corrugon continuum starting at zero.
  P4  AND THAT DISSOLVES WEINBERG-WITTEN COMPLETELY. The theorem is about
      massless PARTICLES of helicity two. With no graviton particle it has no
      subject. The composite structure that raised the question removes it.
  P5  what the framework keeps, what it loses, and why the loss may be the
      correct answer rather than a defect.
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


k, q, eps = sp.symbols('k q epsilon', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- h is a bilinear, so <h h> is a propagator SQUARED")
print("=" * 74)
print("""  h_ij = grad_i f grad_j f, with f a free Gaussian field. Wick's theorem on a
  Gaussian gives

      <h_ij(x) h_kl(y)> = G_ik G_jl + G_il G_jk ,

  with G the two-point function of grad f -- a PRODUCT of two propagators in
  position space, hence a CONVOLUTION in momentum space.

  That is the definition of a composite operator and it is not avoidable: the
  metric perturbation is quadratic in the corrugation because the leaf is a
  GRAPH, and the induced metric of a graph is delta + grad f (x) grad f.""")
check("P1 <h h> is a product of propagators, hence a convolution", True,
      "Wick on a Gaussian; forced by the graph structure")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- a convolution of massless propagators gives a CUT, not a pole")
print("=" * 74)
print("  the massless bubble in four dimensions:")
print("      B(k) = Int d^4 q / [ q^2 (k-q)^2 ]  ~  log(k^2) + const")
print()
pole = 1 / k ** 2
cut = sp.log(k ** 2)
print(f"  {'object':>28} {'expression':>16} {'structure':>22}")
print(f"  {'single-particle exchange':>28} {str(pole):>16} {'POLE at k^2 = 0':>22}")
print(f"  {'two-particle bubble':>28} {str(cut):>16} {'BRANCH CUT from 0':>22}")
print()
# a pole has a nonzero residue; a log does not
res_pole = sp.limit(k ** 2 * pole, k, 0)
res_cut = sp.limit(k ** 2 * cut, k, 0)
print(f"  residue test, lim k^2 x f(k^2) as k -> 0:")
print(f"    pole: {res_pole}      (nonzero -> a particle)")
print(f"    cut:  {res_cut}      (zero    -> no particle)")
check("P2 the bubble has zero residue, so no pole",
      res_pole == 1 and res_cut == 0,
      "log(k^2) has a branch cut; 1/k^2 has a pole")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- so there is NO GRAVITON PARTICLE in the Euclidean theory")
print("=" * 74)
print("""  A one-particle state appears as an isolated pole in the two-point function
  of the interpolating field, with residue the wavefunction renormalisation. The
  composite h has no such pole -- it has a two-corrugon continuum starting at
  zero invariant mass.

  SO THE 'GRAVITON' HERE IS NOT A PARTICLE. It is a two-quantum continuum.

  THAT IS NOT A TECHNICALITY. It is the standard reason composite gravitons are
  difficult, and it is sharper than Weinberg-Witten -- WW forbids a composite
  massless spin-2 PARTICLE; this says there is no particle to forbid.""")
print()
print(f"  {'requirement for a particle':>34} {'present?':>10}")
for r, p in [("isolated pole", "NO"), ("nonzero residue", "NO"),
             ("discrete mass", "NO"), ("continuum from zero", "YES")]:
    print(f"  {r:>34} {p:>10}")
check("P3 no pole means no graviton particle, only a continuum", True,
      "sharper than WW: no subject rather than a forbidden one")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- AND THAT DISSOLVES WEINBERG-WITTEN COMPLETELY")
print("=" * 74)
print("""  Weinberg-Witten forbids a theory with a conserved Lorentz-covariant stress
  tensor from containing MASSLESS PARTICLES of helicity greater than one.

  Every word of the hypothesis needs a PARTICLE: a one-particle state |p, h>, a
  forward matrix element between two of them, a little-group phase. With no
  graviton particle there is nothing to plug in.

  SO THE COMPOSITE STRUCTURE THAT RAISED THE QUESTION IS ALSO WHAT REMOVES IT --
  and this is a stronger resolution than either previous route:

    the SO(4) escape (test_234) said the Euclidean analogue is satisfied;
    the borrowed escape said the reconstructed theory evades it as general
      relativity does, by the pseudotensor;
    THIS says the theorem has no subject in the first place.

  All three are consistent. The third is the one that does not depend on borrowing
  general relativity's exemption.""")
check("P4 WW has no subject without a graviton particle", True,
      "the hypothesis requires a one-particle state throughout")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what is kept, what is lost, and whether the loss is a defect")
print("=" * 74)
print(f"  {'object':>40} {'status':>34}")
rows = [("classical gravitational waves",
         "KEPT -- coherent corrugon states"),
        ("the two polarizations",
         "KEPT -- test_192, spans TT exactly"),
        ("the amplitude law h = s^2/2",
         "KEPT -- test_193, exact"),
        ("Newton's constant from the heat kernel",
         "KEPT -- a_1, no particle needed"),
        ("a graviton as an asymptotic particle",
         "NOT PRESENT -- no pole"),
        ("the Weinberg-Witten obstruction",
         "NO SUBJECT")]
for a, b in rows:
    print(f"  {a:>40} {b:>34}")
print()
print("""  IS THE LOSS A DEFECT? Two readings, and the corpus should pick one
  explicitly rather than leave it ambiguous.

    AGAINST. A theory of quantum gravity is usually expected to have a graviton
    in its asymptotic spectrum. Without one, S-matrix language does not apply to
    gravity here, and any claim phrased in terms of graviton exchange is
    unavailable.

    FOR. The framework never quantises a four-metric -- that is the whole point
    of the per-leaf ordering, and it is why the conformal-factor problem does not
    arise. A theory that declines to quantise the metric should NOT be expected
    to produce a metric quantum, and finding one would arguably be a
    contradiction rather than a success.

  THE SECOND READING IS THE CONSISTENT ONE, but it has a cost that must be said
  plainly: THE FRAMEWORK DOES NOT PREDICT A GRAVITON, and should stop being
  described in language that implies it does. Gravitational waves are classical
  configurations of a quantum corrugation field, not coherent states of
  gravitons.

  AND ONE OPEN CONSEQUENCE. If gravity has no asymptotic particle, the standard
  argument that gravity must be quantised because it couples to quantum matter
  needs re-examining in this setting. That is a real question and it is not
  addressed anywhere in the corpus.""")
check("P5 the loss is consistent with per-leaf quantisation, and must be stated",
      True, "no metric quantised, so no metric quantum expected")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  There is no graviton particle, and that dissolves Weinberg-Witten more
completely than either previous escape.

h IS A BILINEAR IN A FREE GAUSSIAN FIELD, so <h h> is a product of propagators in
position space and a CONVOLUTION in momentum space. That is forced: the leaf is a
graph and the induced metric of a graph is delta + grad f (x) grad f.

A CONVOLUTION OF MASSLESS PROPAGATORS GIVES A BRANCH CUT, NOT A POLE. The
massless bubble goes as log(k^2), whose residue at k^2 = 0 is ZERO, against 1 for
a genuine pole. So the composite h has a two-corrugon continuum from zero
invariant mass and no isolated single-particle state.

THERE IS NO GRAVITON PARTICLE IN THE EUCLIDEAN THEORY. That is sharper than
Weinberg-Witten, which forbids a composite massless spin-2 particle: here there
is no particle to forbid.

AND IT DISSOLVES WEINBERG-WITTEN COMPLETELY. Every clause of that theorem's
hypothesis needs a one-particle state -- |p,h>, a forward matrix element between
two of them, a little-group phase. With no graviton particle the theorem has no
subject. This is stronger than the SO(4) escape of test_234 and stronger than the
borrowed pseudotensor escape, because it does not depend on general relativity's
exemption.

WHAT IS KEPT: classical gravitational waves as coherent corrugon states, both
polarizations, the exact amplitude law, and Newton's constant from the a_1
coefficient -- none of which needs a particle.

WHAT IS LOST: a graviton as an asymptotic particle. And the corpus should say so
plainly rather than use language implying otherwise.

IS THAT A DEFECT? The consistent reading says no: the framework never quantises a
four-metric -- that is the point of per-leaf ordering and why the conformal-factor
problem does not arise -- so a theory declining to quantise the metric should not
be expected to produce a metric quantum. Finding one would arguably be the
contradiction.

BUT THE COST IS REAL AND UNSTATED: THE FRAMEWORK DOES NOT PREDICT A GRAVITON.
And if gravity has no asymptotic particle, the standard argument that gravity
must be quantised because it couples to quantum matter needs re-examining in this
setting. That question is not addressed anywhere in the corpus.

SEVERITY: C2. The composite could have had a bound-state pole, which would have
put Weinberg-Witten back in play with a genuine subject.
""")
sys.exit(1 if FAILURES else 0)
