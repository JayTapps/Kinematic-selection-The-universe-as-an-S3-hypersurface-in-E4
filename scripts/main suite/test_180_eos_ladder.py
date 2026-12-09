#!/usr/bin/env python3
"""
test_180 -- THE EQUATION-OF-STATE LADDER, AND WHY w = -1 SURVIVES RENORMALIZATION

THE AUDIT QUESTION.  The induced coefficient c(Lambda) = M(Lambda) - 1 ~
Lambda^{3/2}/3 diverges (test_172).  Absorbing it needs counterterms.  Sakharov's
programme has a known weak point exactly here: the gravitational couplings are
RADIATIVELY UNSTABLE, with Lambda and G extremely sensitive to the matter sector
and to the cutoff.  Since w = -1 is a KS kill condition, the audit must ask
whether the counterterms can move it.

THE ANSWER IS STRUCTURAL, and it is the quermassintegral ladder that supplies it.

Write a candidate term on rung k of the ladder,
    S_k = c_k Int sigma_k dV = c_k C(3,k) 2 pi^2 a^(3-k),
treat it as an energy E_k(a) against V = 2 pi^2 a^3, and read off
    rho = E/V,   p = -dE/dV = -(dE/da)/(dV/da),   w = p/rho.

PRE-REGISTERED:
  P1  w_k = -1 + k/3 exactly, for every rung.
  P2  the four rungs give w = -1, -2/3, -1/3, 0 -- and these are precisely the
      equations of state of a network of p-dimensional defects in three spatial
      dimensions, w = -p/3, with p = 3 - k identically.
  P3  the a2 heat-kernel counterterm is OFF the ladder (quadratic in curvature,
      so k_eff = 4) and carries w = +1/3, i.e. radiation.
  P4  THE AUDIT: a term's rung is fixed by its degree in curvature, which fixes
      its a-scaling, which fixes its w.  Renormalization rescales COEFFICIENTS
      on rungs; it cannot move a term between rungs.  Hence no counterterm can
      change the w of any other, and w = -1 for the tension sector is protected
      structurally rather than by fine-tuning.  Gated as: the map k -> w is
      INJECTIVE, so rungs cannot mix without changing degree.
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


a = sp.symbols('a', positive=True)
V = 2 * sp.pi ** 2 * a ** 3
NAMES = {0: 'Lambda (leaf tension)', 1: 'the unassigned rung',
         2: 'Einstein-Hilbert', 3: 'J (the certificate)'}
DEFECT = {0: 'space-filling  p=3', 1: 'domain walls   p=2',
          2: 'cosmic strings p=1', 3: 'point defects  p=0'}


def eos(k):
    """w for a term whose energy scales as a^(3-k)."""
    E = a ** (3 - k)
    rho = sp.simplify(E / V)
    p = sp.simplify(-sp.diff(E, a) / sp.diff(V, a))
    return sp.simplify(p / rho)


print("=" * 72)
print("THE LADDER, RUNG BY RUNG")
print("=" * 72)
print(f"  {'k':>3} {'E ~ a^':>7} {'rho ~ a^':>9} {'w':>7}   {'rung':<22} {'defect reading':<20}")
ws = []
for k in range(4):
    w = eos(k)
    ws.append(w)
    print(f"  {k:3d} {3-k:7d} {-k:9d} {str(w):>7}   {NAMES[k]:<22} {DEFECT[k]:<20}")

check("P1 w_k = -1 + k/3 exactly on every rung",
      all(sp.simplify(ws[k] - (-1 + sp.Rational(k, 3))) == 0 for k in range(4)),
      "closed form verified symbolically, not fitted")

# P2 -- the defect correspondence
defect_w = [sp.Rational(-(3 - k), 3) for k in range(4)]     # w = -p/3, p = 3-k
check("P2 the rungs ARE the defect-network ladder, w = -p/3 with p = 3-k",
      all(sp.simplify(ws[k] - defect_w[k]) == 0 for k in range(4)),
      "Lambda / domain walls / strings / dust at k = 0,1,2,3")

# P3 -- a2 is off the ladder
w_a2 = eos(4)
check("P3 the a2 counterterm is off-ladder (k_eff = 4) and is RADIATION",
      sp.simplify(w_a2 - sp.Rational(1, 3)) == 0, f"w = {w_a2}")

# P4 -- the audit itself
inj = len(set(sp.nsimplify(x) for x in ws)) == len(ws)
print()
print("=" * 72)
print("P4 -- THE AUDIT")
print("=" * 72)
print("  Available counterterms and the w each carries:")
print(f"    a0  ->  rung k=0  ->  w = {ws[0]}      (tension)")
print(f"    a1  ->  rung k=2  ->  w = {ws[2]}    (curvature)")
print(f"    a2  ->  off-ladder ->  w = {w_a2}     (radiation)")
print()
print("  A term's RUNG is fixed by its degree in curvature; the degree fixes the")
print("  a-scaling; the a-scaling fixes w.  Renormalization rescales coefficients")
print("  ON rungs.  To move a term BETWEEN rungs would require changing its")
print("  degree in curvature, which no rescaling can do.")
check("P4 k -> w is injective, so rungs cannot mix under rescaling", inj,
      f"w values {[str(x) for x in ws]} all distinct")

print()
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
AUDIT RESULT.  w = -1 for the tension sector SURVIVES renormalization, and it
survives structurally rather than by fine-tuning.  Each counterterm carries its
own definite equation of state, fixed by which rung it sits on, and no
rescaling can move it to another rung.  The radiative instability of Lambda and
G in the Sakharov programme is an instability of COEFFICIENTS; the kill
condition is a statement about the RUNG.

SCOPE.  (i) This is the homogeneous round leaf, where the a-scaling argument is
exact.  (ii) It assumes the divergences are exhausted by the heat-kernel
coefficients, which is the standard Sakharov situation but is an assumption.
(iii) It says nothing about the VALUE of Lambda, only about its equation of
state -- the coefficient remains radiatively unstable, as it is for everybody.

BY-PRODUCT.  The unassigned k=1 rung now carries three independent properties:
it is the advance-derivative of the tension term (d/da of the volume); it is the
only rung the leaf metric cannot see, since sigma_1 = H is odd in K and flips
under the sign ambiguity Gauss cannot fix; and it sits at w = -2/3, the
domain-wall equation of state.  Whatever occupies that rung has to satisfy all
three at once.
""")
sys.exit(1 if FAILURES else 0)
