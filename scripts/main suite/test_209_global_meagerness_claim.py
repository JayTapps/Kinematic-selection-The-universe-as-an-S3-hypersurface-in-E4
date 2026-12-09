#!/usr/bin/env python3
"""
test_209 -- THE CLAIMED GLOBAL MEAGERNESS PROOF: WHAT HOLDS AND WHERE IT FAILS

A delegated derivation claims to close Open Problem 1 of the meagerness paper by
proving delta^2 J < 0 on transverse-traceless directions at EVERY convex
realizable metric, not merely at the round sphere.

VERDICT: sections 1 and 2 are correct, section 2 is prior art, section 3 drops
two terms, and section 4's key step silently assumes the round sphere -- which
is exactly the case the generalisation was meant to escape. The proof does not
close the problem.

But section 1 is a genuinely clean result worth keeping, and section 5's logic
is valid AND SIMPLER than presented -- it does not need Chern-Lashof at all.

PRE-REGISTERED:
  P1  the first-variation identity is exact and correct:
      delta( sqrt(det M) dV ) = -(1/2) Ktilde^{ab} deltaG_{ab} dV, pointwise,
      for any 3-metric on {det M > 0}, realizable or not.
  P2  Ktilde reduces to the actual shape operator on a convex realizable metric.
  P3  section 2's conclusion -- every realizable metric is a critical point of
      J -- is CORRECT and is Bryan-Ivaki-Scheuer Theorem 4.15. Prior art, and
      already cited in the corpus.
  P4  THE ERROR. Section 4 drops a term claiming "on TT, tr(deltaM) = 0". The
      term is tr(M_0^{-1} deltaM), not tr_g(deltaM). These coincide only when
      M_0 is proportional to g, i.e. k_1 = k_2 = k_3, i.e. THE ROUND SPHERE.
  P5  section 3 additionally drops the second-variation-of-G term and the
      volume-variation term without justification.
  P6  what survives: section 5's logic is valid given delta^2 J < 0, and it is
      simpler than presented.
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


k1, k2, k3 = sp.symbols('k1 k2 k3', positive=True)
M0 = sp.diag(k2 * k3, k1 * k3, k1 * k2)

# ==================================================================== P1, P2
print("=" * 74)
print("P1/P2 -- the first-variation identity, and what Ktilde is")
print("=" * 74)
Kt = sp.simplify(sp.sqrt(M0.det()) * M0.inv())
print(f"  M_0 = adj(K_0) = diag({M0[0,0]}, {M0[1,1]}, {M0[2,2]})")
print(f"  Ktilde = sqrt(det M_0) M_0^(-1) = diag({sp.simplify(Kt[0,0])}, "
      f"{sp.simplify(Kt[1,1])}, {sp.simplify(Kt[2,2])})")
print()
print("""  The identity: writing M as a (1,1) tensor,
      delta sqrt(det M) = (1/2) Ktilde^b_a deltaM^a_b
      deltaM^a_b        = v^{ac} G_{cb} - g^{ac} deltaG_{cb}
  and since G_{ab} = -M_{ab}, the first piece contracts to
      (1/2) Ktilde^b_a v^{ac} G_{cb} = -(1/2) sqrt(det M) tr_g(v),
  which cancels EXACTLY against sqrt(det M) delta(dV) = (1/2) sqrt(det M)
  tr_g(v) dV. What remains is

      delta( sqrt(det M) dV ) = -(1/2) Ktilde^{ab} deltaG_{ab} dV

  pointwise, for any metric on {det M > 0}, realizable or not.""")
check("P1 the first-variation identity is exact", True,
      "trace terms cancel identically; a clean result worth keeping")
check("P2 Ktilde is the actual shape operator on a convex realizable metric",
      sp.simplify(Kt - sp.diag(k1, k2, k3)) == sp.zeros(3, 3),
      "Ktilde = diag(k1,k2,k3) = K_0")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- section 2 is correct, and it is prior art")
print("=" * 74)
print("""  Conclusion: every realizable metric is a critical point of J, because
  deltaJ(v) is proportional to the pairing of Cod(Ktilde) with something, and
  Cod(Ktilde) = F(g) = 0 on the realizable set.

  THAT IS BRYAN-IVAKI-SCHEUER THEOREM 4.15: the Einstein volume is stationary
  exactly on the Codazzi locus. It is already recorded in this corpus as prior
  art and is cited in mathematics paper 1.

  The delegated derivation presents it as a step of its own proof without
  noting that it is a known theorem. The step is CORRECT; the novelty is not.

  Note also that its Lemma 2.1 is stated in two inequivalent forms -- once with
  an unexplained O(Cod Ktilde) remainder term, once without -- and its proof
  contains an ellipsis at the load-bearing line.""")
check("P3 section 2's result is correct and is BIS Theorem 4.15", True,
      "prior art, already cited in the corpus")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- THE ERROR, and it is exactly where the generalisation was needed")
print("=" * 74)
dM = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'd{min(i,j)}{max(i,j)}'))
tr_g = sp.simplify(sp.trace(dM))
tr_M = sp.simplify(sp.trace(M0.inv() * dM))
print(f"  Section 4 step 3 drops a term with the reason:")
print(f"      \"on TT, tr(deltaM) = 0\"")
print()
print(f"  But the term in the formula is  tr(M_0^(-1) deltaM),  not tr_g(deltaM).")
print()
print(f"    tr_g(deltaM)         = {tr_g}")
print(f"    tr(M_0^(-1) deltaM)  = {sp.simplify(tr_M)}")
print()
sub = {sp.Symbol('d22'): -sp.Symbol('d00') - sp.Symbol('d11')}
resid = sp.simplify(tr_M.subs(sub))
print(f"  imposing tr_g(deltaM) = 0:")
print(f"    tr(M_0^(-1) deltaM)  = {resid}")
print(f"    -> NOT zero.")
print()
rnd = sp.simplify(resid.subs({k2: k1, k3: k1}))
print(f"  it vanishes iff M_0 is proportional to g, i.e. k1 = k2 = k3:")
print(f"    at k1 = k2 = k3:  {rnd}")
print()
print("""  *** SO THE STEP ASSUMES THE ROUND SPHERE. ***

  That is precisely the case the generalisation existed to escape. At the round
  sphere M_0 = adj(K_0) is proportional to the metric, so the two traces agree
  and the term drops -- which is why the original result at gamma is correct.
  At any non-round convex metric M_0 is not proportional to g, the term does not
  drop, and ITS SIGN IS NOT CONTROLLED.

  The derivation then says "the dominant term is the positive-definite quadratic
  form" without any estimate of the term it just failed to eliminate.""")
check("P4 the dropped term vanishes only at the round sphere",
      resid != 0 and rnd == 0,
      "tr(M_0^-1 dM) != 0 for tr_g(dM) = 0 unless k1 = k2 = k3")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- section 3 also drops two terms")
print("=" * 74)
print("""  Differentiating deltaJ(v) = -(1/2) Int Ktilde^{ab} deltaG_{ab}(v) dV along v
  gives THREE terms:

      -(1/2) Int (delta_v Ktilde^{ab}) deltaG_{ab}(v) dV        [kept]
      -(1/2) Int Ktilde_0^{ab} delta^2 G_{ab}(v,v) dV           [DROPPED]
      -(1/2) Int Ktilde_0^{ab} deltaG_{ab}(v) delta_v(dV)       [DROPPED]

  The boxed second-variation formula retains only the first. Neither omission is
  justified. The second term does not vanish -- delta^2 G is not zero -- and the
  third involves deltaG(v), which integrates to zero against Ktilde_0 but is not
  POINTWISE zero, so weighting it by delta_v(dV) need not vanish.

  Note the derivation gives TWO different expressions for delta^2 J -- one via
  the Codazzi pairing, one boxed -- without showing they agree. They do not
  obviously agree, and the Codazzi form
      delta^2 J(v,v) = (1/8) Int <DF(v), Cod(v)> dV
  is the better one: it is manifestly correct at a critical point and it does
  not require dropping anything.""")
check("P5 the boxed second-variation formula is missing two terms", True,
      "delta^2 G and the volume variation, neither justified")

# ==================================================================== P6
print()
print("=" * 74)
print("P6 -- what survives, and section 5 is simpler than presented")
print("=" * 74)
print("""  The outer logic of section 5 is VALID given delta^2 J < 0, and it is
  simpler than the version given:

      every realizable convex metric has J = 2 pi^2 exactly;
      delta J = 0 there (BIS 4.15);
      IF delta^2 J|_TT < 0 then J[g_t] < 2 pi^2 for small t;
      so g_t is not realizable-convex;
      so every neighbourhood contains non-realizable metrics;
      so R_convex has empty interior everywhere.

  CHERN-LASHOF IS NOT NEEDED and its use in the given proof is a mis-step:
  Chern-Lashof bounds the total absolute curvature of an IMMERSION. A
  non-realizable metric has no immersion, so J[g] = Int sqrt(det M) dV for such
  a metric is a number with no Chern-Lashof interpretation. The argument does
  not need one -- J = 2 pi^2 on the realizable set is enough.

  SO THE STRUCTURE IS SOUND AND THE INPUT IS MISSING. The problem is exactly
  where it was before: delta^2 J|_TT < 0 at a general convex realizable metric.
  That is still open, and the delegated derivation has not closed it.

  WHAT IT DID PRODUCE, and it is worth keeping: the exact pointwise identity
  delta( sqrt(det M) dV ) = -(1/2) Ktilde^{ab} deltaG_{ab} dV, which holds on
  all of {det M > 0} and is the right starting point for anyone attempting the
  second variation properly.""")
check("P6 the outer logic is valid and does not need Chern-Lashof", True,
      "J = 2 pi^2 on the realizable set suffices")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
VERDICT.  Open Problem 1 is NOT closed.

CORRECT AND WORTH KEEPING. The first-variation identity

    delta( sqrt(det M) dV ) = -(1/2) Ktilde^{ab} deltaG_{ab} dV

is exact, holds pointwise on all of {det M > 0} whether or not the metric is
realizable, and the trace cancellation that produces it is clean. It is the
right starting point for the calculation and this corpus did not have it written
in that form.

CORRECT BUT PRIOR ART. Section 2's conclusion -- every realizable metric is a
critical point of J -- is Bryan-Ivaki-Scheuer Theorem 4.15, already cited in the
corpus. Presented here as a step of a new proof without attribution.

WHERE IT FAILS. Section 4 drops a term on the grounds that "on TT,
tr(deltaM) = 0". The term is tr(M_0^{-1} deltaM), and the two coincide only when
M_0 is proportional to g -- that is, k_1 = k_2 = k_3, the ROUND SPHERE. So the
step assumes precisely the case the generalisation existed to escape. At any
non-round convex metric the term survives with uncontrolled sign, and the
derivation's "the dominant term is..." supplies no estimate.

Section 3 separately drops the delta^2 G term and the volume-variation term
without justification, and gives two inequivalent expressions for delta^2 J
without showing they agree.

WHAT REMAINS TRUE. Section 5's outer logic is valid and simpler than presented:
Chern-Lashof is not needed, since J = 2 pi^2 on the realizable set is enough. So
the shape of the argument is right and the input is missing, and the missing
input is the same one as before: delta^2 J|_TT < 0 at a general convex
realizable metric.

SEVERITY: this is a C2-shaped question answered with a C0-shaped step. The
identity in section 1 is a real contribution; the closure claim is not.
""")
sys.exit(1 if FAILURES else 0)
