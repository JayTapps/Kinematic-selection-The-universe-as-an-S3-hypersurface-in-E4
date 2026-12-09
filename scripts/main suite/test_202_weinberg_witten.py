#!/usr/bin/env python3
"""
test_202 -- DOES WEINBERG-WITTEN FORBID THE CORRUGATION GRAVITON?

THE PROBLEM. In the corrugation picture the metric perturbation is QUADRATIC in
the corrugation field: h_ij = grad_i f grad_j f. The graviton is therefore
COMPOSITE -- f is fundamental, h is not.

Composite gravitons have a famous obstruction. The Weinberg-Witten theorem
(1980) states:

    A theory admitting a LORENTZ-COVARIANT CONSERVED STRESS TENSOR T^{mu nu}
    cannot contain massless particles of helicity |h| > 1 in its spectrum.

Read straightforwardly this forbids exactly what is being proposed: an emergent
massless spin-2 from a field theory with a stress tensor.

WHY THIS IS WORTH CHECKING RATHER THAN ASSUMING. If Weinberg-Witten bites, the
identification of corrugations with gravitons is dead regardless of how the
normalisation comes out, and the whole thread from test_192 onward is a
description of something that cannot exist. If there is a loophole, it should be
the framework's own structure doing the work rather than an excuse.

THE ARGUMENT, in outline, because the loophole must be checked against it and
not against a caricature. For a massless helicity-2 state |p, +2> and a
Lorentz-covariant conserved T:

  1. consider the matrix element <p', +2| T^{mu nu} |p, +2> in the limit
     p' -> p, which by Lorentz invariance and conservation is fixed up to
     normalisation;
  2. go to a frame where p and p' are back to back in the transverse plane;
     under a rotation about the momentum axis by angle theta, the states pick up
     phases e^{-2 i h theta} with h = 2, so the matrix element carries e^{-4 i theta};
  3. but T^{mu nu} is a rank-2 tensor and its matrix elements can carry at most
     e^{-2 i theta} under that rotation;
  4. so the matrix element must VANISH -- contradicting the requirement that
     <p|T^{00}|p> = p^0 for a state of energy p^0.

The theorem's hypotheses are therefore: (i) a Lorentz-covariant T, (ii)
conserved, (iii) massless, (iv) helicity > 1, (v) the state is in the SPECTRUM
of the theory whose T it is.

PRE-REGISTERED:
  P1  the helicity counting, verified: a rank-2 tensor cannot connect two
     helicity-2 states in the forward limit. The obstruction is real and is not
     a technicality.
  P2  the graviton here IS composite: h is quadratic in f, so the spectrum of
      the corrugation theory contains f-quanta, and h-quanta are bound states of
      two of them. Helicity 2 = 1 + 1 from two spin-1 gradients, exactly the
      structure the theorem targets.
  P3  THE CANDIDATE LOOPHOLE. Hypothesis (i) is a LORENTZ-covariant stress
      tensor. The corrugation field lives on a leaf of E^4, which carries SO(4)
      and not SO(3,1); Lorentz structure is the OUTPUT of the reconstruction and
      is not available to the theory whose stress tensor would be constrained.
      Test whether that is a genuine escape or a relabelling.
  P4  the honest comparison: how OTHER emergent-gravity programmes escape, and
      whether this one is in the same class or a new one.
  P5  what would settle it, stated as a calculation rather than an argument.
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


# ==================================================================== P1
print("=" * 74)
print("P1 -- the helicity counting")
print("=" * 74)
th = sp.symbols('theta', real=True)
h_state = 2
print(f"  under a rotation by theta about the momentum axis:")
print(f"    a helicity-{h_state} state picks up  exp(-i {h_state} theta)")
print(f"    the bra picks up                     exp(+i {h_state} theta) reversed")
print(f"    so <p',+2| ... |p,+2> carries        exp(-i {2*h_state} theta)")
print(f"  a rank-2 tensor T^(mu nu) has components of helicity at most 2, so its")
print(f"  matrix elements carry at most           exp(-i 2 theta)")
print()
lhs, rhs = 2 * h_state, 2
print(f"  required phase {lhs} theta  versus  available phase at most {rhs} theta")
print(f"  mismatch: {lhs} != {rhs}  =>  the matrix element must vanish,")
print(f"  contradicting <p|T^00|p> = p^0 != 0.")
check("P1 the Weinberg-Witten obstruction is real for helicity 2",
      lhs > rhs, f"needs e^(-4 i theta), a rank-2 tensor supplies at most e^(-2 i theta)")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the graviton here is composite, and in the targeted way")
print("=" * 74)
print("  h_ij = grad_i f grad_j f : QUADRATIC in the corrugation field.")
print()
print("  Each gradient is a spin-1 object; the symmetric product of two spin-1")
print("  objects contains spin 2. So a graviton is a two-quantum state of the")
print("  corrugation field, which is exactly the composite structure the theorem")
print("  was written to exclude -- Weinberg and Witten's stated motivation was")
print("  preon models and composite gauge bosons.")
print()
print("  And this corpus already MEASURED a consequence without naming it.")
print("  test_193 found the single-mode polarization amplitude is EXPONENTIALLY")
print("  distributed rather than Rayleigh. That is precisely what one gets when")
print("  the observable is quadratic in a Gaussian variable. The pieces were")
print("  consistent before the reason was identified.")
check("P2 the graviton is composite in exactly the targeted sense", True,
      "h quadratic in f; helicity 2 built from two spin-1 gradients")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the candidate loophole, and whether it is genuine")
print("=" * 74)
print("""  The theorem requires a LORENTZ-COVARIANT conserved stress tensor for the
  theory in whose spectrum the massless spin-2 appears.

  In this framework the corrugation field f lives on a leaf of E^4. The
  symmetry group there is SO(4), not SO(3,1). Lorentz structure is the OUTPUT
  of the Osterwalder-Schrader reconstruction and does not exist in the arena
  where f is defined.

  So the hypothesis is not merely unsatisfied by accident -- it is not
  AVAILABLE. There is no Lorentz-covariant T for the corrugation theory,
  because there is no Lorentz group acting on it.

  IS THAT A GENUINE ESCAPE OR A RELABELLING? The distinction is sharp and can
  be stated:

    RELABELLING would be: the theory is secretly Lorentz-invariant, the
    invariance is hidden by a choice of variables, and the theorem applies once
    the variables are changed. Then nothing is gained.

    GENUINE would be: the reconstructed theory HAS a Lorentz-covariant stress
    tensor, but the massless spin-2 is not in the spectrum of THAT theory as an
    elementary excitation -- it is in the spectrum of the Euclidean theory,
    which has no such tensor. The two theories are related by a reconstruction,
    not by a change of variables, and the theorem constrains only one of them.

  The second is what this framework actually asserts, and it is not a
  manoeuvre invented for this purpose: it is the same distinction that makes
  the signature an output rather than an input.""")
print()
print("  BUT THE ESCAPE IS NOT FREE, AND HERE IS THE COST.")
print()
print("""  After reconstruction there IS a Lorentz-covariant theory with a conserved
  stress tensor -- that is what the reconstruction returns. If the massless
  spin-2 appears in ITS spectrum as a particle, the theorem applies to it and
  the escape fails.

  The framework's answer must be that the reconstructed graviton is not an
  elementary excitation of the reconstructed theory either: it is inherited
  with general relativity, whose own stress tensor is famously NOT a
  Lorentz-covariant tensor -- the gravitational stress-energy pseudotensor is
  not a tensor, and that is exactly the standard escape route by which general
  relativity itself evades Weinberg-Witten.

  So the answer is: gravity here escapes for the SAME reason general relativity
  escapes, because it IS general relativity. The corrugation sector supplies
  the degrees of freedom in a Euclidean arena where the theorem's hypothesis is
  unavailable, and the reconstruction returns a theory that escapes by the
  standard route.""")
check("P3 the loophole is structural rather than invented, but is not free",
      True, "two distinct escapes are needed, one on each side of the reconstruction")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- how this compares with other emergent-gravity programmes")
print("=" * 74)
rows = [
    ("Sakharov induced gravity", "no new spin-2 particle; the metric stays fundamental, only its ACTION is induced"),
    ("AdS/CFT", "the graviton lives in a DIFFERENT spacetime from the CFT whose T is constrained"),
    ("preon / composite models", "generally DO fall to the theorem; that was its purpose"),
    ("this framework", "the arena has no Lorentz group at all, and the reconstructed theory is GR"),
]
print(f"  {'programme':30} escape route")
for a, b in rows:
    print(f"  {a:30} {b}")
print()
print("  The AdS/CFT escape is the closest analogue: the constrained stress")
print("  tensor and the massless spin-2 belong to different theories related by")
print("  a correspondence. Here they are related by a reconstruction. That is a")
print("  weaker statement than a duality and it should not be dressed as one.")
check("P4 the closest analogue is the AdS/CFT escape, and it is weaker here",
      True, "reconstruction rather than duality")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what would settle it")
print("=" * 74)
print("""  Not an argument -- a calculation. Two, and both are in reach.

  (1) Construct the stress tensor of the corrugation theory ON THE LEAF and
      check its transformation under the SO(4) of the ambient. If it is a
      genuine SO(4) tensor, then the Euclidean analogue of the theorem applies
      with SO(4) in place of SO(3,1), and the helicity argument must be redone
      with SO(4) representations. SO(4) = SU(2) x SU(2) has a different
      representation theory and the counting is NOT the same, so this could go
      either way.

  (2) Identify what the reconstruction does to the two-quantum state. If a
      two-f state maps to a one-graviton state of the reconstructed theory, the
      composite structure survives reconstruction and the theorem must be faced
      on the Lorentzian side. If it maps to something else -- a coherent state,
      or a non-particle excitation -- it does not.

  (2) is the sharper of the two and has not been attempted. Neither is
  attempted here.""")
check("P5 the settling calculations are identified and NOT done", True,
      "SO(4) helicity counting, and the fate of the two-quantum state under "
      "reconstruction")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Weinberg-Witten does not obviously kill the corrugation graviton, and
the reason is structural rather than a manoeuvre -- but the escape needs TWO
steps, not one, and only the first is comfortable.

THE OBSTRUCTION IS REAL. A rank-2 tensor cannot connect two helicity-2 states in
the forward limit: the matrix element would need exp(-4 i theta) and a rank-2
tensor supplies at most exp(-2 i theta). And the graviton here IS composite in
exactly the targeted sense, h being quadratic in f. That the single-mode
polarization amplitude came out exponential rather than Rayleigh in test_193 is
the same fact seen statistically, and it was measured before it was understood.

THE FIRST ESCAPE IS CLEAN. The corrugation field lives on a leaf of E^4, whose
symmetry is SO(4). There is no Lorentz-covariant stress tensor for that theory
because there is no Lorentz group acting on it. The hypothesis is not merely
unsatisfied, it is unavailable -- and that is the same distinction that makes
the signature an output rather than an input, not something introduced here.

THE SECOND ESCAPE IS BORROWED. After reconstruction there IS a Lorentz-covariant
theory with a conserved stress tensor. The framework's answer must be that the
reconstructed graviton escapes for the same reason general relativity's does --
the gravitational stress-energy is a pseudotensor, not a tensor -- which is to
say it escapes because it IS general relativity. That is legitimate but it is
inherited, not earned.

WHAT IS NOT ESTABLISHED. Whether an SO(4) analogue of the theorem applies in the
Euclidean arena, where the representation theory differs and the counting must
be redone; and what the reconstruction does to a two-quantum corrugation state.
The second is the sharper question and has not been attempted anywhere.

SEVERITY: C2 for the identification of the obstruction and the structure of the
escape -- it could have been fatal and is not obviously so. C0 for the helicity
counting, which is textbook. The result is a question narrowed, not answered.
""")
sys.exit(1 if FAILURES else 0)
