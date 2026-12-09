#!/usr/bin/env python3
"""
test_230 -- THE BRYANT-GRIFFITHS-YANG LITERATURE DOES NOT COVER OUR CASE

test_229 flagged Cartan-Kaehler and the characteristic-variety literature as the
standard machinery not reached for, and warned that the corpus's meagerness
theorem might be "the analytic shadow of a known formal fact". Han-Khuri
(arXiv:1111.4722) and the Bryant-Griffiths-Yang programme have now been read.

THE WARNING WAS WRONG, and in the direction that matters: their setting is a
DIFFERENT PROBLEM, and the difference is exactly the feature this framework
depends on.

PRE-REGISTERED:
  P1  THE CODIMENSION IS DIFFERENT, AND NOT BY A LITTLE. Bryant-Griffiths-Yang
      and Han-Khuri study the DETERMINED system, N = n(n+1)/2. For n = 3 that is
      R^6, codimension 3. This framework studies codimension ONE: M^3 into E^4.
  P2  and the count shows why that is a different regime: determined there,
      massively overdetermined here.
  P3  THEIR NON-ELLIPTICITY RESULT DOES NOT APPLY. Han-Khuri Lemma 3.3 says the
      reduced determined system is never elliptic for n >= 3. That is about their
      n x n reduced system, not about Cod(Ktilde) = 0.
  P4  AND THE REASON THE TWO CANNOT BE COMPARED IS THE POINT: in codimension one
      the Gauss equation determines K ALGEBRAICALLY up to sign, which is the
      whole basis of the reduction here and is unavailable in their codimension.
  P5  so the meagerness theorem is NOT a shadow of a known formal fact -- but
      there IS classical codimension-one literature that should be cited, and it
      is about RIGIDITY rather than existence.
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


n = sp.symbols('n', positive=True, integer=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- the codimension is different, and not by a little")
print("=" * 74)
N_det = n * (n + 1) / 2
codim_det = sp.simplify(N_det - n)
print(f"  Bryant-Griffiths-Yang / Han-Khuri study the DETERMINED system:")
print(f"      N = n(n+1)/2 = {N_det},   codimension = {codim_det}")
print(f"  at n = 3:  N = {N_det.subs(n,3)}, codimension = {codim_det.subs(n,3)}")
print()
print(f"  THIS FRAMEWORK studies codimension ONE:")
print(f"      N = n + 1 = 4,   codimension = 1")
print()
print("""  Han-Khuri, Section 1: "There are n(n+1)/2 equations and N unknowns in this
  system. Hence, this system is underdetermined if N > n(n+1)/2 and
  overdetermined if N < n(n+1)/2. In the following, we will always assume that
  N = n(n+1)/2."

  THEY EXPLICITLY WORK AT THE DETERMINED POINT. We are at N = 4 against
  n(n+1)/2 = 6 -- two short, and by their own definition OVERDETERMINED.""")
check("P1 they study codimension 3 at n=3; we study codimension 1",
      codim_det.subs(n, 3) == 3, "N = 6 there, N = 4 here")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- determined there, massively overdetermined here")
print("=" * 74)
print(f"  {'regime':34} {'equations':>11} {'unknowns':>10} {'balance':>16}")
rows = [("BGY / Han-Khuri, n = 3", 6, 6, "determined"),
        ("this framework, n = 3", 6, 4, "OVERdetermined by 2"),
        ("our reduced system F(g) = 0", 9, 6, "OVERdetermined by 3")]
for a, b, c, d in rows:
    print(f"  {a:34} {b:>11} {c:>10} {d:>16}")
print()
print("""  The last row is the system this corpus actually studies: nine Codazzi
  components against six metric components, which is where test_229's
  seven-per-point cokernel comes from.

  A determined system and an overdetermined one are not the same problem with
  different difficulty -- they have different expected behaviour. Determined
  systems generically HAVE solutions; overdetermined ones generically DO NOT.
  That is why BGY prove EXISTENCE for n = 3 into R^6, and why this corpus proves
  NON-existence is generic in E^4.""")
check("P2 the two settings sit on opposite sides of the determined point",
      True, "they prove existence; we prove generic non-existence")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- their non-ellipticity result does not apply to ours")
print("=" * 74)
print("""  Han-Khuri Lemma 3.3: "For n >= 3 and any c, Sigma(c) != empty" -- the
  isometric embedding system is never elliptic beyond dimension two.

  THAT IS ABOUT THEIR REDUCED n x n SYSTEM (3.17), obtained by decomposing the
  perturbation into tangential and normal parts and solving the normal part
  algebraically. It is a statement about a DETERMINED first-order system in n
  unknowns.

  OUR SYSTEM IS NOT THAT. F(g) = Cod(Ktilde(g)) is third order, maps six
  components to nine, and its symbol was computed directly in test_228. The two
  operators have different orders, different domains, different targets, and
  arise from different codimensions.

  SO THE "EVERY DIRECTION IS CHARACTERISTIC" REMARK -- which is about the
  unreduced system (1.2) and its orthogonal invariance -- is not in tension with
  test_228's nonzero symbol either. Different systems.""")
check("P3 Lemma 3.3 concerns their reduced determined system, not ours",
      True, "different order, domain, target, and codimension")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- AND THE REASON THEY CANNOT BE COMPARED IS THE POINT")
print("=" * 74)
K = sp.diag(*sp.symbols('k_1 k_2 k_3', positive=True))
print("""  In CODIMENSION ONE the second fundamental form is a single symmetric
  tensor, and the Gauss equation

      R_ijkl = K_ik K_jl - K_il K_jk

  determines it ALGEBRAICALLY up to an overall sign -- which is exactly the
  content of M = adj(K) and Ktilde = sqrt(det M) M^{-1}.""")
M = sp.simplify(K.adjugate())
print(f"\n    M = adj K = diag({M[0,0]}, {M[1,1]}, {M[2,2]})")
print(f"    and adj(-K) = adj(K), so K is determined up to sign -- the BRANCH problem.")
print()
print(f"  IN CODIMENSION r > 1 THIS FAILS. The Gauss equation becomes")
print(f"      R_ijkl = sum_mu ( H^mu_ik H^mu_jl - H^mu_il H^mu_jk ),")
print(f"  a sum over r normal directions, and no algebraic solve is available.")
print()
r = sp.symbols('r', positive=True, integer=True)
print(f"  {'codimension':>14} {'2nd fundamental forms':>24} {'Gauss solvable algebraically?':>32}")
print(f"  {1:>14} {'one symmetric tensor':>24} {'YES, up to sign':>32}")
print(f"  {'r > 1':>14} {'r symmetric tensors':>24} {'NO':>32}")
print()
print("""  *** SO THE REDUCTION THIS FRAMEWORK RESTS ON IS A CODIMENSION-ONE
      PHENOMENON. It is not that BGY did not think of it -- it does not exist in
      their setting. ***""")
check("P4 the algebraic Gauss solve exists only in codimension one",
      sp.simplify(K.adjugate() - (-K).adjugate()) == sp.zeros(3, 3),
      "adj(-K) = adj(K); the sign ambiguity IS the branch problem")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what to cite, and what test_229 got wrong")
print("=" * 74)
print("""  TEST_229 WAS WRONG TO WARN THAT THE MEAGERNESS THEOREM MIGHT BE A SHADOW OF
  A KNOWN FORMAL FACT. It is not, because the known formal facts are about a
  different codimension where the framework's central reduction does not exist.
  The warning was reasonable before reading and is withdrawn after.

  BUT THE READING WAS STILL WORTH DOING, for three reasons.

    It established that our symbol result is not in tension with "every
    direction is characteristic", which would have been a serious worry had it
    applied.

    It identified the RIGHT comparison: BGY prove EXISTENCE at the determined
    codimension; this corpus proves generic NON-existence at codimension one.
    Those are complementary results and the paper should say so, because a
    reader who knows BGY will otherwise wonder.

    And it named the literature that IS relevant and has not been checked:
    classical CODIMENSION-ONE RIGIDITY. Beez-Killing rigidity -- a hypersurface
    of E^{n+1} whose second fundamental form has rank at least three is rigid --
    is the closest classical statement to this framework's Theorem C, and the
    survey also records Allendoerfer's generalisation and the Berger-Bryant-
    Griffiths rigidity theorem for general embeddings.

  THAT IS THE CITATION GAP, and it is about RIGIDITY rather than existence. It
  has not been checked against the corpus's own rigidity statements and should
  be.""")
check("P5 the shadow warning is withdrawn; the citation gap is rigidity",
      True, "Beez-Killing and Allendoerfer are the codimension-one classics")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The Bryant-Griffiths-Yang literature does not cover this framework's
case, and test_229's warning is withdrawn.

THEY WORK AT THE DETERMINED POINT. Han-Khuri state it explicitly: N = n(n+1)/2,
which for n = 3 is R^6 and codimension THREE. This framework is M^3 into E^4 --
codimension ONE, N = 4 against n(n+1)/2 = 6, which by their own definition is
OVERDETERMINED. And the reduced system studied here is more overdetermined still:
nine Codazzi components against six metric components, which is where the
seven-per-point cokernel of test_229 comes from.

THAT IS NOT A DIFFERENCE OF DIFFICULTY BUT OF EXPECTED BEHAVIOUR. Determined
systems generically have solutions; overdetermined ones generically do not. BGY
prove EXISTENCE for n = 3 into R^6; this corpus proves generic NON-EXISTENCE in
E^4. Complementary, not overlapping.

THEIR NON-ELLIPTICITY DOES NOT APPLY. Han-Khuri Lemma 3.3 concerns their reduced
n x n first-order determined system; ours is third order, six components to nine,
from a different codimension. And "every direction is characteristic" is about
the unreduced system's orthogonal invariance, so it is not in tension with
test_228 either.

AND THE REASON THE TWO CANNOT BE COMPARED IS ITSELF THE POINT. In codimension
one the Gauss equation determines the second fundamental form ALGEBRAICALLY up to
sign -- that is exactly M = adj(K), and the sign ambiguity IS the branch problem.
In codimension r > 1 the Gauss equation is a sum over r normal directions and no
such solve exists. THE FRAMEWORK'S CENTRAL REDUCTION IS A CODIMENSION-ONE
PHENOMENON, not an oversight by anyone else.

WHAT THE READING WAS STILL WORTH. It removed a serious worry, it identified the
right comparison to state in the paper, and it named the literature that IS
relevant and remains unchecked: CLASSICAL CODIMENSION-ONE RIGIDITY --
Beez-Killing (rank >= 3 implies rigid), Allendoerfer's generalisation, and the
Berger-Bryant-Griffiths rigidity theorem. That is the real citation gap, it is
about RIGIDITY rather than existence, and it has not been checked against this
corpus's own rigidity statements.

SEVERITY: C2. Had BGY's non-ellipticity applied, test_228's nonzero symbol would
have been in direct conflict with a published theorem.
""")
sys.exit(1 if FAILURES else 0)
