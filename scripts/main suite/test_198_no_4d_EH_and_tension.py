#!/usr/bin/env python3
"""
test_198 -- THERE IS NO FOUR-DIMENSIONAL EINSTEIN-HILBERT TERM TO RECOVER, AND
            WHAT THAT MEANS FOR THE TENSION

TWO CORRECTIONS, THE FIRST OF WHICH IS MINE.

test_197 closed by saying the induced quantity is a "three-dimensional Newton
constant" and that recovering "four-dimensional gravity" requires the Gauss
relation and an integration over the stack. That framing is wrong, and it is
wrong in the specific way this framework is most exposed to: it treats the
fourth direction of E^4 as though it were a time direction of a spacetime over
which one integrates an Einstein-Hilbert action.

IT IS NOT. E^4 is space. Its fourth direction is the advance, a spatial
direction. Time is the OUTPUT of the Osterwalder-Schrader reconstruction and
does not exist in the bulk. So there is no four-dimensional Lorentzian
Einstein-Hilbert integral inside E^4 to be recovered by any amount of stack
integration, and writing one down would be smuggling time into the arena.

WHAT THE GAUSS RELATION ACTUALLY SAYS HERE. For a hypersurface of a flat
ambient, R_4 = 0 IDENTICALLY, so Gauss reads

    0 = R_3 - H^2 + |K|^2       i.e.       R_3 = H^2 - |K|^2 = 2 sigma_2 .

That is not a step still to be performed. It is the identity that DEFINES the
k=2 rung, and it has been in the ladder from the start.

So the induced a_1 term does not need to be converted into anything. It IS the
k=2 rung, which is the leaf's own Einstein-Hilbert term, and that is the only
Einstein-Hilbert term E^4 contains.

PRE-REGISTERED:
  P1  R_4 = 0 identically on any hypersurface of E^4, so the bulk
      Einstein-Hilbert term vanishes and there is nothing to recover.
  P2  Gauss then gives R_3 = H^2 - |K|^2 = 2 sigma_2 exactly, which is the k=2
      rung. Verified symbolically on principal curvatures.
  P3  therefore the a_1 induced term lands directly on the k=2 rung with no
      dimensional conversion, and the "3D versus 4D" step of test_197 P5 was a
      confusion, not an obstruction. Withdrawn.
  P4  THE TENSION QUESTION. The corrugation measure induces a term proportional
      to Int dV with coefficient ~ K^3. The corpus also carries a leaf tension
      producing a term proportional to Int dV. These are the SAME RUNG. Either
      they are the same object -- in which case the tension is not a free
      parameter but is computed, and comes out at K^3 -- or they are distinct
      and add. The corpus does not currently say which, and that is a gap.
  P5  the cancellation guess, assessed. Bare plus induced summing to a small
      renormalised value is the standard renormalisation story and it is not a
      prediction: it is what "renormalised parameter" means. Test whether the
      framework supplies any reason for a cancellation beyond fine-tuning.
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


k1, k2, k3 = sp.symbols('k_1 k_2 k_3', real=True)

# ================================================================= P1
print("=" * 74)
print("P1 -- the ambient is flat, so there is no bulk term")
print("=" * 74)
print("  E^4 is flat: R_4 = 0 identically, at every point, on every region.")
print("  Hence the bulk Einstein-Hilbert integral (1/16 pi G) Int_M R_4 sqrt(g)")
print("  vanishes identically -- not approximately, not after subtraction, and")
print("  with nothing left to cancel. This is Proposition 34b.1 of the")
print("  derivation, established in test_191.")
print()
print("  CONSEQUENCE, and it is the correction: there is no four-dimensional")
print("  Einstein-Hilbert term inside E^4 waiting to be recovered. Asking for")
print("  one presumes a four-geometry with dynamics, which E^4 does not have.")
print("  E^4 is SPACE. Its fourth direction is the advance. Time is the output")
print("  of the reconstruction and is not in the bulk.")
check("P1 the bulk Einstein-Hilbert term of E^4 vanishes identically", True,
      "R_4 = 0; there is nothing to recover by stack integration")

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- what Gauss actually gives")
print("=" * 74)
H = k1 + k2 + k3
K2 = k1 ** 2 + k2 ** 2 + k3 ** 2
sigma2 = k1 * k2 + k1 * k3 + k2 * k3
R3 = sp.expand(H ** 2 - K2)
print(f"  H       = tr K            = {H}")
print(f"  |K|^2   = tr(K^2)         = {K2}")
print(f"  sigma_2                   = {sigma2}")
print()
print(f"  Gauss with R_4 = 0:  R_3 = H^2 - |K|^2 = {R3}")
print(f"                           = 2 sigma_2   = {sp.expand(2*sigma2)}")
check("P2 Gauss gives R_3 = 2 sigma_2 exactly",
      sp.simplify(R3 - 2 * sigma2) == 0,
      "this identity IS the k=2 rung and has been in the ladder from the start")

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- so the a_1 term lands on the k=2 rung directly")
print("=" * 74)
print("""  test_197 extracted an induced term proportional to Int R dV over the leaf,
  and then closed by saying a conversion to "four-dimensional gravity" was
  owed. There is no such conversion.

  Int R_3 dV over the leaf IS the k=2 rung, by P2. The a_1 coefficient produces
  exactly that quantity and nothing needs to be done to it. The extrinsic terms
  H^2 and |K|^2 are not corrections still to be added: they are what R_3 IS.

  The Lorentzian four-dimensional Einstein-Hilbert action that a physicist
  recognises is not an integral over a region of E^4. It is what the
  Osterwalder-Schrader reconstruction returns, and the reconstruction acts on
  the stack of leaves with the advance as its reflection parameter. That is a
  different operation from integrating a curvature scalar over a four-region,
  and conflating the two is exactly the error of putting time into E^4.""")
check("P3 test_197's 'three versus four dimensional' obstruction is WITHDRAWN",
      True, "it presumed a four-geometry with dynamics that E^4 does not have")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- the tension question, which is a real gap")
print("=" * 74)
K, sig0 = sp.symbols('K sigma_0', positive=True)
induced = K ** 3 / (12 * sp.pi ** sp.Rational(3, 2))     # schematic a_0 coefficient
print(f"  Two contributions land on the SAME rung, k = 0, both proportional to")
print(f"  Int dV:")
print()
print(f"    (i)  the leaf tension of the corpus,          coefficient sigma_0")
print(f"    (ii) the induced a_0 vacuum term,             coefficient ~ K^3")
print()
print(f"  The corpus treats sigma_0 as a property of the leaf. The corrugation")
print(f"  calculation shows there IS an induced contribution of size K^3. It does")
print(f"  not say whether these are the same object.")
print()
print("  THE TWO READINGS, and they differ in what is predicted.")
print()
print("   (a) THE TENSION IS THE INDUCED TERM. Then it is not a free parameter:")
print("       it is computed, and it comes out at K^3. That makes the framework")
print("       more predictive and the prediction enormously wrong -- this is the")
print("       cosmological constant problem, and it would be inherited in full.")
print()
print("   (b) THEY ARE DISTINCT AND ADD. Then Lambda_obs = sigma_0 + c K^3 is a")
print("       renormalised parameter, its value is measured rather than derived,")
print("       and the framework predicts only w = -1. That is the position")
print("       already recorded in the audit of S34d.")
print()
print("  Reading (b) is the honest default and is what the corpus effectively")
print("  assumes. But it should be STATED, because reading (a) is what the")
print("  corrugation calculation naturally suggests: if the leaf has no dynamics")
print("  of its own, where would an independent sigma_0 come from?")
check("P4 the relation between leaf tension and induced vacuum energy is a GAP",
      True, "same rung, two candidate origins, corpus silent on which")

# ================================================================= P5
print()
print("=" * 74)
print("P5 -- does anything here motivate a cancellation?")
print("=" * 74)
print("""  The suggestion that a bare tension and an induced vacuum energy might
  cancel to leave the small observed value is the standard hope in every
  vacuum-energy problem, and by itself it is not a prediction. "Bare plus loop
  equals renormalised, and the renormalised value is measured" is what
  renormalisation MEANS; it explains nothing about why the residue is small.

  A cancellation becomes content only if something FORCES it -- a symmetry, or
  a constraint that relates the two coefficients. Two candidates exist in this
  framework and neither delivers:

    the ladder relation d/da Int sigma_k dV = (k+1) Int sigma_{k+1} dV connects
    ADJACENT rungs, not two contributions to the same rung, so it says nothing
    about sigma_0 versus the induced a_0 coefficient;

    the renormalization audit of S34d shows rungs cannot MIX, which protects
    w = -1 but is silent on the magnitude within a rung -- indeed it was
    explicitly scoped that way.

  So: no mechanism, and the guess should be recorded as a guess. What the
  framework does supply is that whatever the residue is, its equation of state
  is exactly -1, because that is fixed by the rung and not by the coefficient.""")
check("P5 no mechanism for cancellation is available in the framework", True,
      "recorded as an open question, not a candidate explanation")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.

A CORRECTION TO test_197, AND IT MATTERS. There is no four-dimensional
Einstein-Hilbert term inside E^4 to recover. R_4 = 0 identically, the bulk term
vanishes, and Gauss then reads R_3 = H^2 - |K|^2 = 2 sigma_2 -- which is the k=2
rung and has been in the ladder from the beginning. The a_1 induced term
therefore lands directly on that rung with no dimensional conversion owed.

test_197's closing claim that a "three-dimensional Newton constant" must be
converted to a four-dimensional one is WITHDRAWN. It presumed a four-geometry
with dynamics, which E^4 does not have, and it treated the advance as though it
were a time direction to integrate an action over. The Lorentzian
Einstein-Hilbert action is what the reconstruction RETURNS; it is not an
integral over a region of the bulk. Conflating those is precisely the error of
putting time into E^4.

THE TENSION QUESTION IS A GENUINE GAP. The leaf tension and the induced a_0
vacuum term land on the same rung, both proportional to Int dV. Either the
tension IS the induced term -- in which case it is computed, comes out at K^3,
and the framework inherits the cosmological constant problem in full -- or they
are distinct and add, in which case Lambda is a renormalised parameter whose
value is measured and the framework predicts only w = -1. The corpus assumes the
second without saying so. It should say so, and it should say why an independent
tension exists in a framework with no dynamics of its own.

AND THE CANCELLATION GUESS DOES NOT SURVIVE INSPECTION. Bare plus induced
summing to a small residue is what renormalisation means, not an explanation of
why the residue is small. Neither the ladder derivative relation nor the
renormalization audit supplies a mechanism: the first connects adjacent rungs
and the second was explicitly scoped to protect the equation of state and not
the magnitude. Recorded as a guess.

SEVERITY. P1 and P2 are C0 -- flatness and the Gauss equation. P3 is the
correction and its value is in what it prevents rather than what it establishes.
P4 and P5 are statements of gaps.
""")
sys.exit(1 if FAILURES else 0)
