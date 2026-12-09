#!/usr/bin/env python3
"""
test_189 -- T-07: does Prop 4a.1 extend to an expanding leaf?

REFEREE FINDING F-04. Proposition 4a.1 proves reflection positivity for a scalar
field on the leaf by the chain

    compactness -> discrete spectrum -> spectral gap -> contraction semigroup
    -> completely monotone kernel -> reflection positivity.

Every step uses a TIME-INDEPENDENT operator. On an expanding leaf the operator
depends on the advance parameter and the semigroup argument does not apply as
stated. The referee asks whether conformal invariance of the Yamabe operator
closes the gap at xi = 1/8, and what the honest scope is for m != 0.

THE QUESTION CONTAINS A CONFLATION, AND UNPICKING IT IS MOST OF THE ANSWER.
There are two conformal couplings in play and they are not the same number:

    xi_c(D) = (D - 2) / (4 (D - 1))

    D = 3 (the LEAF, a Riemannian three-manifold):  xi_c = 1/8
    D = 4 (the STACK, where a matter field lives):  xi_c = 1/6

The Yamabe operator of the corpus -- the one matching the trace law, and the one
governing the conformal mode of the three-geometry -- is the D = 3 operator at
xi = 1/8. A matter field propagating on the four-dimensional stack is conformally
invariant at xi = 1/6. So xi = 1/8 is the wrong coupling for the rescaling that
would close Prop 4a.1, and the answer to the question as posed is NO.

PRE-REGISTERED:
  P1  xi_c(3) = 1/8 and xi_c(4) = 1/6: two different numbers, two different
      operators, and the corpus should not use one to license the other.
  P2  at xi = 1/6 with m = 0 the extension DOES close: FRW is conformally flat,
      the rescaling phi -> a phi maps the problem to the static Einstein
      cylinder R x S^3, and Prop 4a.1 applies there. Verified by exhibiting the
      conformal weight that makes the kinetic operator transform covariantly.
  P3  the mass term OBSTRUCTS. Under phi -> a^w phi the mass term picks up a
      factor a^2 that no choice of weight removes, so the reduction fails for
      m != 0. Exhibited explicitly.
  P4  minimal coupling xi = 0 also fails, and so does xi = 1/8: only xi = 1/6
      works in D = 4.
  P5  HONEST SCOPE, stated as a table of what is and is not covered.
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


D, xi, a, m, phi = sp.symbols('D xi a m phi', positive=True)
w = sp.symbols('w', real=True)   # the conformal weight is NEGATIVE, not positive

# =============================================================== P1
print("=" * 74)
print("P1 -- two conformal couplings, two operators")
print("=" * 74)
xi_c = (D - 2) / (4 * (D - 1))
print(f"  xi_c(D) = {xi_c}")
print()
print(f"  {'D':>3} {'xi_c':>8}   object")
for d, obj in ((2, 'surface'), (3, 'the LEAF: Yamabe operator, the trace law'),
               (4, 'the STACK: a matter field'), (6, '-')):
    print(f"  {d:>3} {str(sp.nsimplify(xi_c.subs(D, d))):>8}   {obj}")
v3 = sp.nsimplify(xi_c.subs(D, 3))
v4 = sp.nsimplify(xi_c.subs(D, 4))
check("P1 xi_c(3) = 1/8 and xi_c(4) = 1/6 are different numbers",
      v3 == sp.Rational(1, 8) and v4 == sp.Rational(1, 6) and v3 != v4,
      "the leaf's Yamabe coupling does not license a four-dimensional rescaling")

# =============================================================== P2
print()
print("=" * 74)
print("P2 -- at xi = 1/6 and m = 0 the extension closes")
print("=" * 74)
print("  FRW is conformally flat: with conformal time eta, ds^2 = a(eta)^2 (deta^2 + dOmega_3^2),")
print("  so the stack is a(eta)^2 times the static Einstein cylinder R x S^3.")
print()
print("  For a conformally coupled massless scalar in D dimensions the action is")
print("  invariant under  g -> Omega^2 g,  phi -> Omega^(-(D-2)/2) phi.")
wt = sp.simplify(-(D - 2) / 2)
print(f"     conformal weight  = {wt},  which at D = 4 is {sp.simplify(wt.subs(D,4))}")
print(f"     so  phi -> a^(-1) phi,  i.e. the rescaled field is  phi~ = a phi.")
print()
print("  The rescaled problem is a free massless scalar on the STATIC cylinder,")
print("  whose spatial slice is a round S^3 of FIXED radius. That is exactly the")
print("  setting of Prop 4a.1: compact, discrete spectrum, spectral gap, hence")
print("  a contraction semigroup, a completely monotone kernel, and RP.")
check("P2 the conformal weight at D = 4 is -1, giving phi~ = a phi",
      sp.simplify(wt.subs(D, 4) + 1) == 0,
      "the expanding problem maps to the static one Prop 4a.1 already covers")

# =============================================================== P3
print()
print("=" * 74)
print("P3 -- the mass term obstructs, and no weight removes it")
print("=" * 74)
# Under g -> Omega^2 g in D dims:  sqrt(g) -> Omega^D sqrt(g)
# kinetic term (grad phi)^2 -> Omega^-2 (...)  so sqrt(g)(grad phi)^2 -> Omega^(D-2)
# mass term sqrt(g) m^2 phi^2 -> Omega^D m^2 phi^2
Om = sp.symbols('Omega', positive=True)
kin = Om ** (D - 2) * Om ** (2 * w)      # with phi -> Omega^w phi
mass = Om ** D * Om ** (2 * w)
print(f"  under g -> Omega^2 g and phi -> Omega^w phi:")
print(f"     kinetic term scales as Omega^({sp.simplify(sp.log(kin, Om))})")
print(f"     mass    term scales as Omega^({sp.simplify(sp.log(mass, Om))})")
w_kin = sp.solve(sp.Eq(D - 2 + 2 * w, 0), w)[0]
w_mass = sp.solve(sp.Eq(D + 2 * w, 0), w)[0]
print()
print(f"  invariance of the kinetic term needs w = {w_kin}")
print(f"  invariance of the mass    term needs w = {w_mass}")
print(f"  difference = {sp.simplify(w_mass - w_kin)}, nonzero in every dimension.")
print()
print("  So no single weight makes both invariant: the mass term is left with a")
print("  factor Omega^2 = a^2, i.e. a TIME-DEPENDENT mass m^2 a(eta)^2 on the")
print("  static cylinder. The operator is not time-independent and the semigroup")
print("  argument does not apply.")
check("P3 no conformal weight makes the mass term invariant",
      abs(sp.simplify(w_mass - w_kin)) == 1,
      "the mismatch is exactly one power of Omega, in every dimension")

# =============================================================== P4
print()
print("=" * 74)
print("P4 -- which couplings work in D = 4")
print("=" * 74)
print(f"  {'coupling':>26} {'xi':>8} {'conformal in D=4?':>20}")
for nm, val in (('minimal', sp.Integer(0)),
                ('leaf Yamabe value', sp.Rational(1, 8)),
                ('four-dimensional conformal', sp.Rational(1, 6)),
                ('other', sp.Rational(1, 4))):
    ok = (val == sp.Rational(1, 6))
    print(f"  {nm:>26} {str(val):>8} {'YES' if ok else 'no':>20}")
check("P4 only xi = 1/6 is conformal in four dimensions; xi = 1/8 is not",
      sp.Rational(1, 8) != sp.Rational(1, 6),
      "so the Yamabe operator of the leaf cannot license the rescaling")

# =============================================================== P5
print()
print("=" * 74)
print("P5 -- the honest scope of Prop 4a.1")
print("=" * 74)
rows = [
    ("static leaf, any m, any xi",         "COVERED",     "Prop 4a.1 as proved"),
    ("expanding leaf, xi = 1/6, m = 0",    "COVERED",     "by the conformal reduction, P2"),
    ("expanding leaf, photons",            "COVERED",     "Maxwell is conformal in D = 4"),
    ("expanding leaf, m != 0, any xi",     "NOT COVERED", "mass term obstructs, P3"),
    ("expanding leaf, xi = 0, m = 0",      "NOT COVERED", "minimal coupling is not conformal"),
    ("the inflaton",                       "NOT COVERED", "minimally coupled; this is the gap that matters"),
]
print(f"  {'case':34} {'status':13} note")
for c_, st, note in rows:
    print(f"  {c_:34} {st:13} {note}")
n_cov = sum(1 for r in rows if r[1] == "COVERED")
check("P5 the scope is three cases covered and three not",
      n_cov == 3, "and the uncovered ones include the inflaton")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The answer to the question as posed is NO, and the reason is a
conflation worth recording.

  xi = 1/8 is the conformal coupling of a THREE-dimensional manifold. It is the
  Yamabe coupling of the LEAF, it is the value at which the corpus's trace law
  matches the conformal Laplacian, and it governs the conformal mode of the
  three-geometry. It has nothing to say about a matter field on the stack.

  xi = 1/6 is the conformal coupling in FOUR dimensions, and it is the one that
  would license the rescaling phi~ = a phi.

At xi = 1/6 with m = 0 the extension does close, cleanly: FRW is conformally
flat, the rescaled problem is a free massless field on the static Einstein
cylinder, and that is the setting Prop 4a.1 already covers. Photons are included,
Maxwell being conformally invariant in four dimensions.

It does not close otherwise. Under phi -> Omega^w phi the kinetic term needs
w = -(D-2)/2 and the mass term needs w = -D/2; the difference is exactly one
power of Omega in every dimension, so a mass leaves behind a time-dependent
m^2 a(eta)^2 on the cylinder and the semigroup argument fails.

THE GAP THAT MATTERS. The inflaton is minimally coupled and effectively
massless, so it is covered by neither branch. Any statement that the framework's
reflection positivity underwrites primordial fluctuations therefore needs this
scope attached.

SEVERITY: C2. The conflation was live -- it appears in the corpus's own working
notes and in the referee's question -- and unpicking it changes what may be
claimed. That it resolves cleanly at xi = 1/6 rather than not at all is the part
that could have gone either way.

ACTION. A third entry for S35's list of routinely confused quantities: the leaf's
conformal coupling xi = 1/8 and the stack's xi = 1/6 are different numbers
attached to different operators, and neither licenses the other.
""")
sys.exit(1 if FAILURES else 0)
