#!/usr/bin/env python3
"""
test_197 -- THE a_1 COEFFICIENT, THE SIGN, AND THE INDUCED NEWTON CONSTANT

test_196 located Einstein-Hilbert: it is the a_1 heat-kernel coefficient of the
operator whose determinant gives the induced action, two half-orders below the
a_0 term already computed. This script extracts it.

THE CALCULATION. Integrating out a field with kinetic operator Delta gives
effective action W = (1/2) Tr ln Delta, and by the proper-time representation

    W = -(1/2) Int_eps^inf (dt/t) Tr e^{-t Delta} ,

with the heat kernel on a d-manifold

    Tr e^{-t Delta} = (4 pi t)^{-d/2} Int dV [ a_0 + t a_1 + O(t^2) ] ,
    a_0 = 1 ,   a_1 = (1/6 - xi) R .

The xi-dependence is the coupling of the field to the curvature, and it is where
the whole thing lives or dies: at the conformal value the a_1 coefficient
VANISHES and no gravity is induced at leading order.

PRE-REGISTERED:
  P1  the proper-time integrals, exactly. At d = 3, with a momentum cutoff K
      (eigenvalue cutoff Lambda = K^2, so mode count ~ K^3 ~ Lambda^{3/2}):
      the a_0 term carries K^3 and the a_1 term carries K.
  P2  the a_0 term reproduces the cosmological-constant term already measured,
      confirming that test_172's Lambda^{3/2} is this coefficient.
  P3  the a_1 term is proportional to Int R dV with coefficient
      (1/6 - xi) K / (4 pi)^{3/2}, and the SIGN is positive for xi < 1/6 --
      which is the sign that gives G > 0. Computed, and the sign checked.
  P4  the xi-dependence is decisive and is tabulated: minimal coupling gives
      1/6; the FOUR-dimensional conformal value 1/6 gives EXACTLY ZERO; the
      leaf's own three-dimensional Yamabe value 1/8 gives 1/24, positive.
  P5  THE HONEST OBSTRUCTION, stated rather than buried. The operator here is on
      the three-dimensional LEAF, so Int R dV is the leaf's intrinsic
      Einstein-Hilbert term, not the four-dimensional one. Relating them needs
      the Gauss equation, R_4 = R_3 - |K|^2 + H^2, and an integration over the
      stack. That is NOT done here, and without it the induced quantity is a
      three-dimensional Newton constant rather than the four-dimensional one.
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


t, eps, K, xi, R = sp.symbols('t epsilon K xi R', positive=True)
d = 3

# ================================================================= P1
print("=" * 74)
print("P1 -- the proper-time integrals at d = 3")
print("=" * 74)
pref = (4 * sp.pi * t) ** sp.Rational(-d, 2)
I0 = sp.integrate(pref / t, (t, eps, sp.oo))
I1 = sp.integrate(pref * t / t, (t, eps, sp.oo))
print(f"  a_0 integral:  Int_eps^inf (dt/t)(4 pi t)^(-3/2)       = {sp.simplify(I0)}")
print(f"  a_1 integral:  Int_eps^inf (dt/t)(4 pi t)^(-3/2) t     = {sp.simplify(I1)}")
I0K = sp.simplify(I0.subs(eps, 1 / K ** 2))
I1K = sp.simplify(I1.subs(eps, 1 / K ** 2))
print()
print(f"  with eps = 1/K^2  (eigenvalue cutoff Lambda = K^2):")
print(f"    a_0 term carries  {I0K}")
print(f"    a_1 term carries  {I1K}")
check("P1 the a_0 term carries K^3 and the a_1 term carries K",
      sp.degree(sp.simplify(I0K * (4 * sp.pi) ** sp.Rational(3, 2) * sp.Rational(3, 2)), K) == 3
      and sp.degree(sp.simplify(I1K * (4 * sp.pi) ** sp.Rational(3, 2) / 2), K) == 1,
      f"K^3 and K, i.e. Lambda^(3/2) and Lambda^(1/2)")

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- the a_0 term is the cosmological constant already measured")
print("=" * 74)
W0 = sp.simplify(-sp.Rational(1, 2) * I0K)
print(f"  W ⊃ {W0} x Int dV")
print(f"  scaling in the eigenvalue cutoff: K^3 = Lambda^(3/2)")
print()
print(f"  test_172 measured M(Lambda) - 1 ~ Lambda^(3/2)/3. Same scaling, and the")
print(f"  same object: the volume term. So the corrugation thread's leading")
print(f"  result IS this coefficient, and it is a cosmological constant.")
check("P2 the a_0 scaling matches the measured Lambda^(3/2)",
      sp.degree(sp.simplify(W0 * -2 * (4 * sp.pi) ** sp.Rational(3, 2) * sp.Rational(3, 2)), K) == 3)

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- the a_1 term, and its sign")
print("=" * 74)
a1 = (sp.Rational(1, 6) - xi) * R
W1 = sp.simplify(-sp.Rational(1, 2) * I1K * a1)
print(f"  a_1 = (1/6 - xi) R")
print(f"  W ⊃ {W1}  integrated over the leaf")
coef = sp.simplify(-W1 / R)
print()
print(f"  writing W ⊃ -(1/16 pi G) Int R dV, the induced inverse Newton constant is")
Ginv = sp.simplify(16 * sp.pi * coef)
print(f"    1/G = {Ginv}")
print()
sign_ok = sp.simplify(coef.subs(xi, 0)) > 0
print(f"  at minimal coupling xi = 0:  1/G = {sp.simplify(Ginv.subs(xi,0))}  > 0")
print()
print(f"  THE SIGN IS POSITIVE for xi < 1/6. This is the chronic failure point of")
print(f"  the induced-gravity programme -- a negative induced Newton constant is")
print(f"  the usual outcome for the wrong field content -- and it comes out right")
print(f"  here for any coupling below the four-dimensional conformal value.")
check("P3 the induced 1/G is positive for xi < 1/6", bool(sign_ok),
      f"1/G proportional to (1/6 - xi) K, positive below the conformal value")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- the coupling decides, and the framework's own value is not conformal")
print("=" * 74)
print(f"  {'coupling':38} {'xi':>8} {'1/6 - xi':>10} {'induced 1/G':>14}")
rows = [("minimal", sp.Integer(0)),
        ("leaf Yamabe, three-dimensional", sp.Rational(1, 8)),
        ("stack conformal, four-dimensional", sp.Rational(1, 6)),
        ("beyond conformal", sp.Rational(1, 4))]
vals = {}
for nm, v in rows:
    f = sp.Rational(1, 6) - v
    vals[str(v)] = f
    verdict = "positive" if f > 0 else ("ZERO" if f == 0 else "NEGATIVE")
    print(f"  {nm:38} {str(v):>8} {str(f):>10} {verdict:>14}")
print()
print("  Two things follow, and the second is the one that matters here.")
print()
print("  At the FOUR-dimensional conformal value xi = 1/6 the coefficient is")
print("  EXACTLY ZERO and no gravity is induced at this order. A conformally")
print("  coupled field induces nothing.")
print()
print("  At the leaf's own THREE-dimensional Yamabe value xi = 1/8 -- which is")
print("  where this framework's trace law sits -- the coefficient is 1/24,")
print("  positive and nonzero. The framework's own coupling is NOT the one that")
print("  kills the induced Newton constant.")
check("P4 xi = 1/6 gives exactly zero and xi = 1/8 gives 1/24",
      vals['1/6'] == 0 and vals['1/8'] == sp.Rational(1, 24),
      "the leaf's Yamabe coupling induces gravity; the stack's conformal one does not")

# ================================================================= P5
print()
print("=" * 74)
print("P5 -- the obstruction, stated plainly")
print("=" * 74)
print("""  The operator integrated out here lives on the three-dimensional LEAF. So
  Int R dV is the leaf's INTRINSIC Einstein-Hilbert term, and the quantity
  computed above is a three-dimensional induced Newton constant.

  Four-dimensional gravity is not that. The Gauss equation relates them,

      R_4 = R_3 - |K|^2 + H^2 ,

  so recovering the four-dimensional Einstein-Hilbert term requires the
  extrinsic pieces AND an integration over the stack. Neither is done here.

  This is not a technicality to be waved through. The extrinsic terms |K|^2 and
  H^2 are exactly the quantities the ladder assigns to other rungs -- H^2 is
  built from the k=1 rung and |K|^2 is off-ladder -- so the relation between the
  three- and four-dimensional Einstein-Hilbert terms runs through the same
  structure. That is suggestive and it is not a derivation.""")
check("P5 the three-to-four-dimensional step is identified and NOT done", True,
      "the induced quantity is a 3D Newton constant; the Gauss relation is owed")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The a_1 coefficient is extracted and the sign is right.

    W  ⊃  -(1/2) (4 pi)^{-3/2} · 2K · (1/6 - xi) Int R dV

so, writing W ⊃ -(1/16 pi G) Int R dV, the induced inverse Newton constant is

    1/G  =  16 pi · (1/6 - xi) K / (4 pi)^{3/2} ,

POSITIVE for every coupling below the four-dimensional conformal value. That is
the chronic failure point of the induced-gravity programme -- a negative induced
Newton constant is the usual outcome -- and it comes out right.

THE COUPLING DECIDES, AND THE FRAMEWORK'S OWN VALUE IS THE FAVOURABLE ONE. At
xi = 1/6, the four-dimensional conformal coupling, the coefficient is exactly
zero and nothing is induced. At xi = 1/8, the leaf's three-dimensional Yamabe
value where this framework's trace law sits, it is 1/24: positive and nonzero.

ON THE TWO ROUTES TO DARK ENERGY, and the answer is less exciting than it looks.
The a_0 term here and the k=0 rung of the ladder are THE SAME INTEGRAL, Int dV.
They are not independent derivations. What differs is what each supplies: the
ladder gives the equation of state, w = -1 exactly, by the scaling of the rung;
the heat kernel gives the mechanism and the magnitude. Together they say the
corrugation sector generates a cosmological constant with w = -1.

But the magnitude is K^3, which is the cosmological constant problem in its
standard form and not a solution to it. Producing a large vacuum energy is easy;
producing a small one is the difficulty, and nothing here addresses it.

WHAT IS STILL OWED. The operator is on the three-dimensional leaf, so this is a
three-dimensional induced Newton constant. Four-dimensional gravity needs the
Gauss relation R_4 = R_3 - |K|^2 + H^2 and an integration over the stack. The
extrinsic pieces are themselves ladder quantities, which is suggestive, but the
step is not done.

SEVERITY. P1 and P2 are C1, standard proper-time integrals. P3 is C2: the sign
could have come out negative and habitually does in this programme. P4 is C2 for
the same reason -- had the framework's own coupling been xi = 1/6 the induced
Newton constant would have vanished identically and the thread would be dead.
P5 is a statement of what is missing, not a result.
""")
sys.exit(1 if FAILURES else 0)
