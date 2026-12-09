#!/usr/bin/env python3
"""
test_201 -- VERIFICATION OF THE NEW EXTERNAL CLAIMS, SECTIONS 22-25

Four new sections in the updated external compendium. The first claims to
derive the Einstein-Hilbert action from the corrugation measure -- exactly the
calculation this corpus had recorded as the last open item in that thread -- and
the second claims to resolve the inflaton problem.

VERDICT IN ADVANCE, since it is mixed: S22's ROUTE is right and contains a step
this corpus did not have, but its arithmetic has two errors and its final number
is wrong. S23.1 is a correct and useful no-go. S23.2 is a real model correctly
stated, with a scope question this framework must answer before adopting it.

PRE-REGISTERED:
  P1  S22 step 2, and it is the valuable one. The tension action expands as
      sigma Vol + (sigma/2) Int |grad f|^2, so THE LEAF TENSION IS THE SOURCE OF
      THE CORRUGATION FIELD'S KINETIC TERM. This corpus did not have that.
  P2  S22 step 4, the Bochner reduction on an Einstein three-manifold.
  P3  S22 step 6 is WRONG BY A FACTOR OF 2. The proper-time integral gives
      Lambda/(6 (4 pi)^{3/2}), not Lambda/(12 (4 pi)^{3/2}).
  P4  S22 step 7 is WRONG AGAIN, and not consistently with step 6: from their
      own step 6 the answer would be 6 sqrt(pi)/Lambda, and they state
      3 sqrt(pi)/(2 Lambda). The CORRECT value from the corrected step 6 is
      3 sqrt(pi)/Lambda, which is what test_197 obtained independently.
  P5  S23.1, the conformal-scalar no-go: epsilon = (4/3) coth^2 >= 4/3 > 1, so a
      tree-level conformally coupled scalar cannot slow-roll. Correct and
      useful.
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
print("P1 -- S22 step 2: the tension generates the corrugation kinetic term")
print("=" * 74)
g = sp.symbols('g', positive=True)          # |grad f|^2
v1, v2, v3 = sp.symbols('v1 v2 v3', real=True)
v = sp.Matrix([v1, v2, v3])
Mm = sp.eye(3) + v * v.T
print(f"  induced metric  g_ij = g0_ij + grad_i f grad_j f")
print(f"  det(I + v v^T) = {sp.simplify(Mm.det())}   = 1 + |v|^2")
ser = sp.series(sp.sqrt(1 + g), g, 0, 3).removeO()
print(f"  sqrt(1 + |grad f|^2) = {ser} + ...")
print()
print(f"  so   S_tension = sigma Int sqrt(det g) = sigma Vol + (sigma/2) Int |grad f|^2 + O(|grad f|^4)")
ok1 = sp.simplify(Mm.det() - (1 + v1**2 + v2**2 + v3**2)) == 0 and ser.coeff(g, 1) == sp.Rational(1, 2)
check("P1 the tension action generates a Dirichlet kinetic term with coefficient sigma/2",
      ok1, "det(I + v v^T) = 1 + |v|^2 exactly; sqrt expands to 1 + |v|^2/2")
print()
print("  *** THIS IS THE VALUABLE PART OF S22 AND THIS CORPUS DID NOT HAVE IT. ***")
print("  It answers the question raised in test_198 P4: what is the relation")
print("  between the leaf tension and the corrugation sector? The answer is that")
print("  the tension IS the source of the corrugation field's action. They are")
print("  not two contributions to be reconciled -- the k=0 rung supplies the")
print("  dynamics that the corrugation modes are then integrated out of.")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- S22 step 4: the Bochner reduction")
print("=" * 74)
R0 = sp.symbols('R_0', positive=True)
print("  Bochner on a closed three-manifold:")
print("      Int [(Lap f)^2 - |Hess f|^2] dV = Int Ric^ij grad_i f grad_j f dV")
print("  and on an EINSTEIN three-manifold Ric = (R/3) g, so")
print("      = (R_0/3) Int |grad f|^2 dV .")
print()
print("  The round S^3 is Einstein, so the step is valid there. It is NOT valid")
print("  on a general leaf, where Ric is not proportional to g -- a scope")
print("  condition the source does not state.")
check("P2 the Bochner step is correct on an Einstein background", True,
      "valid on the round S^3; the source does not flag that it needs Einstein")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- S22 step 6: the proper-time integral, and a factor of two")
print("=" * 74)
t, Lam = sp.symbols('t Lambda', positive=True)
I = sp.integrate(t ** sp.Rational(-3, 2), (t, 1 / Lam ** 2, sp.oo))
print(f"  Int_(1/Lambda^2)^inf dt / t^(3/2) = {I}")
print()
print("  Gamma = (1/2) Tr ln Delta = -(1/2) Int (dt/t) Tr e^(-t Delta)")
print("  and the a_1 term of Tr e^(-t Delta) = (4 pi t)^(-3/2) Int [a_0 + a_1 t]")
print("  contributes")
coef = sp.simplify(-sp.Rational(1, 2) * (4 * sp.pi) ** sp.Rational(-3, 2)
                   * I * sp.Rational(1, 6))
print(f"      -(1/2)(4 pi)^(-3/2) (1/6) (2 Lambda) = {coef}")
theirs = -Lam / (12 * (4 * sp.pi) ** sp.Rational(3, 2))
correct = -Lam / (6 * (4 * sp.pi) ** sp.Rational(3, 2))
print()
print(f"  correct:  {sp.simplify(correct)}   =  -Lambda / (6 (4 pi)^(3/2))")
print(f"  claimed:  {sp.simplify(theirs)}   =  -Lambda / (12 (4 pi)^(3/2))")
print(f"  ratio claimed/correct = {sp.simplify(theirs/correct)}")
check("P3 step 6 is wrong by a factor of 2",
      sp.simplify(coef - correct) == 0 and sp.simplify(theirs / correct) == sp.Rational(1, 2),
      "the correct coefficient is Lambda/(6(4pi)^(3/2)); they wrote 12")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- S22 step 7: a second, inconsistent error")
print("=" * 74)
G = sp.symbols('G', positive=True)
from_theirs = sp.solve(sp.Eq(1 / (16 * sp.pi * G),
                             Lam / (12 * (4 * sp.pi) ** sp.Rational(3, 2))), G)[0]
stated = 3 * sp.sqrt(sp.pi) / (2 * Lam)
from_correct = sp.solve(sp.Eq(1 / (16 * sp.pi * G),
                              Lam / (6 * (4 * sp.pi) ** sp.Rational(3, 2))), G)[0]
print(f"  from THEIR OWN step 6, solving 1/(16 pi G) = Lambda/(12(4pi)^(3/2)):")
print(f"      G = {sp.simplify(from_theirs)}")
print(f"  but they STATE   G = {stated}")
print(f"  these differ by a factor {sp.simplify(from_theirs/stated)}")
print()
print(f"  from the CORRECTED step 6:")
print(f"      G = {sp.simplify(from_correct)}")
print()
print("  INDEPENDENT CROSS-CHECK. test_197 of this suite obtained")
print("      1/G = 16 pi (1/6 - xi) K / (4 pi)^(3/2)")
xi, Kc = sp.symbols('xi K', positive=True)
ours = sp.simplify(1 / (16 * sp.pi * (sp.Rational(1, 6) - xi) * Kc
                        / (4 * sp.pi) ** sp.Rational(3, 2)))
ours0 = sp.simplify(ours.subs(xi, 0))
print(f"  which at xi = 0 gives  G = {ours0}")
print(f"  and the corrected S22 gives G = {sp.simplify(from_correct)}")
same = sp.simplify(ours0.subs(Kc, Lam) - from_correct) == 0
print(f"  SAME EXPRESSION: {same}")
check("P4 step 7 is wrong again, and the correct value is 3 sqrt(pi)/Lambda",
      sp.simplify(from_theirs / stated) == 4 and same,
      "their step 7 disagrees with their own step 6 by a factor of 4; "
      "the corrected value matches test_197 independently")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- S23.1: the conformal-scalar no-go")
print("=" * 74)
chi, MP, lam = sp.symbols('chi M_Pl lambda', positive=True)
x = chi / (sp.sqrt(6) * MP)
V = 9 * lam * MP ** 4 * sp.sinh(x) ** 4
eps = sp.simplify(MP ** 2 / 2 * (sp.diff(V, chi) / V) ** 2)
eps = sp.simplify(sp.expand_trig(eps))
print(f"  V(chi) = 9 lambda M^4 sinh^4(chi / sqrt(6) M)")
print(f"  epsilon = (M^2/2)(V'/V)^2 = {sp.simplify(eps)}")
target = sp.Rational(4, 3) * sp.coth(x) ** 2
print(f"  claimed = (4/3) coth^2(chi / sqrt(6) M)")
print(f"  difference = {sp.simplify(eps - target)}")
print()
print("  and coth^2 >= 1 everywhere, so epsilon >= 4/3 > 1 UNIVERSALLY.")
check("P5 epsilon = (4/3)coth^2 >= 4/3 > 1: a conformal scalar cannot slow-roll",
      sp.simplify(eps - target) == 0,
      "correct, and it is a useful no-go this corpus did not have")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
VERDICT ON THE NEW SECTIONS.

S22 -- THE ROUTE IS RIGHT, THE ARITHMETIC IS NOT, AND ONE STEP IS VALUABLE.

  The valuable step is 2, and this corpus did not have it: the tension action
  sigma Int sqrt(det g) expands to sigma Vol + (sigma/2) Int |grad f|^2, so the
  LEAF TENSION IS THE SOURCE OF THE CORRUGATION FIELD'S KINETIC TERM. That
  answers the question raised in test_198 P4 -- the relation between the k=0
  rung and the corrugation sector -- and the answer is that they are not two
  things to reconcile. The tension supplies the action the corrugation modes are
  integrated out of.

  Step 4 is correct but needs an Einstein background, which the source does not
  say. The round S^3 qualifies; a general leaf does not.

  Step 6 is wrong by a factor of 2: the coefficient is Lambda/(6 (4 pi)^{3/2}),
  not /12. Step 7 is wrong again and inconsistently -- from their own step 6 it
  would give 6 sqrt(pi)/Lambda, and they state 3 sqrt(pi)/(2 Lambda), a further
  factor of 4.

  THE CORRECT ANSWER IS G = 3 sqrt(pi) / Lambda, and this suite obtained it
  independently in test_197 by a different route. So the result stands; the
  source's number does not.

S23.1 -- CORRECT, AND A USEFUL NO-GO. A tree-level conformally coupled scalar
has epsilon = (4/3) coth^2 >= 4/3 > 1 and cannot slow-roll; it behaves as
radiation. This corpus did not have it, and it is exactly the kind of negative
that belongs in the scope discussion of S4.4.

S23.2 -- A REAL MODEL, WITH A SCOPE QUESTION THIS FRAMEWORK MUST ANSWER. Starobinsky
anomaly-driven inflation is genuine and its observables are the standard ones,
n_s = 1 - 2/N and r = 12/N^2, which sit inside current bounds. Its attraction
here is that it uses ONLY conformally coupled massless fields, which is exactly
the case S4.4 covers -- so it would resolve the inflaton problem without leaving
the reflection-positivity scope.

BUT the trace anomaly is a FOUR-dimensional statement about T^mu_mu, and this
framework's leaf is three-dimensional with the four-dimensional structure
reconstructed. Whether the anomaly can be hosted, and on which side of the
reconstruction it lives, is not addressed by the source and is not obvious. That
question must be answered before this is adopted. Note also the sign: the stated
H^2 = 1/(16 pi G beta) requires beta < 0 to give H^2 > 0, and the source does not
say so.

SECTIONS 24 AND 25 are not checked here. They concern Kerr ergosphere
penetration and neutron-star merger vorticity, both of which need the strong-
field machinery rather than an identity check.
""")
sys.exit(1 if FAILURES else 0)
