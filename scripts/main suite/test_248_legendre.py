#!/usr/bin/env python3
"""
test_248 -- THE FACTOR OF TWO IS THE LEGENDRE TRANSFORM, AND THE LADDER CARRIES
            THE WHOLE THERMODYNAMIC SET

test_247 flagged a factor of two between E = W_2/(4 pi) and the Einstein-Hilbert
action W_2/(8 pi G), and said it wanted explaining before write-up. It explains.

PRE-REGISTERED:
  P1  the FREE ENERGY F = E - TS computed from the ladder equals the
      EINSTEIN-HILBERT ACTION exactly.
  P2  and TS = F here, so E = F + TS = 2F. THE FACTOR OF TWO IS THE LEGENDRE
      TRANSFORM, not a discrepancy.
  P3  this is standard Euclidean black-hole thermodynamics: the Euclidean action
      is beta F (Gibbons-Hawking), and for Schwarzschild I = beta M/2 gives
      E = 2F. Our ladder reproduces the same relation.
  P4  so the four rungs carry FOUR THERMODYNAMIC POTENTIALS -- free energy,
      entropy, temperature, energy -- with the Legendre transform exact.
  P5  and the last uninterpreted chain-rule step reads: dE/da = 3 W_3/(4 pi), so
      THE ENERGY GROWS LINEARLY IN THE ADVANCE AT A RATE FIXED BY THE EULER
      CHARACTERISTIC.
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
W = [2 * sp.pi**2 * a**3, 6 * sp.pi**2 * a**2, 6 * sp.pi**2 * a, 2 * sp.pi**2]

S = sp.simplify(W[1] / 4)          # area law, G = 1
T = 1 / (2 * sp.pi * a)            # cap identity
E = sp.simplify(W[2] / (4 * sp.pi))  # from test_247
I_EH = sp.simplify(W[2] / (8 * sp.pi))  # |Einstein-Hilbert action|, G = 1

# ==================================================================== P1
print("=" * 74)
print("P1 -- THE FREE ENERGY IS THE EINSTEIN-HILBERT ACTION")
print("=" * 74)
F = sp.simplify(E - T * S)
print(f"  E  = W_2/(4 pi)   = {E}")
print(f"  S  = W_1/(4G)     = {S}")
print(f"  T  = kappa/(2 pi) = {T}")
print(f"\n  F = E - TS        = {F}")
print(f"  |EH action| = W_2/(8 pi G) = {I_EH}")
ok1 = sp.simplify(F - I_EH) == 0
print(f"\n  F == |EH action| ?  {ok1}")
print("""
  *** THE EINSTEIN-HILBERT ACTION IS THE FREE ENERGY, NOT THE ENERGY. ***
  test_247 compared the wrong pair of quantities.""")
check("P1 F = E - TS equals the EH action exactly", ok1,
      "the EH action is a free energy")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- AND TS = F, SO E = 2F")
print("=" * 74)
TS = sp.simplify(T * S)
print(f"  TS = {TS}")
print(f"  F  = {F}")
ok2 = sp.simplify(TS - F) == 0
print(f"  TS == F ?  {ok2}")
print(f"\n  so  E = F + TS = 2F = {sp.simplify(2*F)},  and E/|EH| = {sp.simplify(E/I_EH)}")
print("""
  *** THE FACTOR OF TWO IS THE LEGENDRE TRANSFORM. Not a discrepancy, not an
      unexplained constant -- the exact relation between a free energy and an
      internal energy when TS happens to equal F. ***""")
check("P2 TS = F, hence E = 2F", ok2 and sp.simplify(E / I_EH) == 2,
      "Legendre transform, exact")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- THIS IS STANDARD, AND THE LADDER REPRODUCES IT")
print("=" * 74)
print("""  Gibbons-Hawking: the Euclidean gravitational action is beta F.
  For Schwarzschild, I_E = beta M/2, so F = M/2 and E = F + TS = M.

     *** E = 2F IS THE STANDARD SCHWARZSCHILD RELATION. ***

  Our ladder produces the same structure with no black hole present -- just a
  round leaf, its quermassintegrals, and the chain rule between them.""")
M, beta = sp.symbols('M beta', positive=True)
Fs = M / 2
Ss = beta * M / 2
Ts = 1 / beta
Es = sp.simplify(Fs + Ts * Ss)
print(f"\n  Schwarzschild check:  F = {Fs},  TS = {sp.simplify(Ts*Ss)},  E = F + TS = {Es}")
ok3 = sp.simplify(Es - M) == 0 and sp.simplify(Es / Fs) == 2
print(f"  E == M ?  {sp.simplify(Es-M)==0}      E/F = {sp.simplify(Es/Fs)}")
check("P3 E = 2F matches Schwarzschild", ok3,
      "Gibbons-Hawking: the Euclidean action is beta F")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- FOUR RUNGS, FOUR THERMODYNAMIC POTENTIALS")
print("=" * 74)
print(f"  {'quantity':>22} {'from the ladder':>26} {'value':>18}")
for nm, ex, v in [('FREE ENERGY   F', 'W_2/(8 pi G) = EH ACTION', F),
                  ('ENTROPY       S', 'W_1/(4G)     = AREA LAW', S),
                  ('TEMPERATURE   T', '3 W_3/(2 pi W_2)', T),
                  ('ENERGY        E', 'F + TS = W_2/(4 pi)', E)]:
    print(f"  {nm:>22} {ex:>26} {str(v):>18}")
print(f"\n  Legendre check:  E - TS - F = {sp.simplify(E - T*S - F)}")
print("""
  *** THE LADDER CARRIES THE WHOLE THERMODYNAMIC SET, AND THE LEGENDRE TRANSFORM
      BETWEEN F AND E IS EXACT. ***

  Note which rung plays which role:
     W_1 (area, ODD rung, boundary)      -> ENTROPY
     W_2 (Einstein-Hilbert, EVEN, bulk)  -> FREE ENERGY, and E
     W_3 (Gauss-Bonnet, ODD, INTEGER)    -> sets T
  The parity grading of the ladder maps onto the thermodynamic roles.""")
check("P4 four rungs, four potentials, Legendre exact",
      sp.simplify(E - T * S - F) == 0,
      "F, S, T, E all from the ladder")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- AND THE LAST UNINTERPRETED STEP")
print("=" * 74)
dE = sp.simplify(sp.diff(E, a))
print(f"  the chain rule gives d/da(W_2) = {sp.diff(W[2],a)} = 3 W_3 = 3 x 2 pi^2 chi")
print(f"  so  dE/da = 3 W_3/(4 pi) = {dE}   -- CONSTANT")
print(f"  and in units of pi:  dE/da / pi = {sp.simplify(dE/sp.pi)} = 3 chi / 2")
print("""
  *** READING: THE ENERGY GROWS LINEARLY IN THE ADVANCE AT A RATE FIXED BY THE
      EULER CHARACTERISTIC. ***

  That is the last chain-rule step and it was uninterpreted in test_247. The
  three steps now read:

     d/da(W_0) = W_1       ->  dV/da = A                  (geometric)
     d/da(W_1) = 2 W_2     ->  dS/da proportional to E    (THE FIRST LAW)
     d/da(W_2) = 3 W_3     ->  dE/da fixed by chi         (TOPOLOGICAL RATE)

  ⚠ AND ONE CAUTION. All of this is computed ON THE ROUND LEAF, where every rung
  is a power of a. Whether the roles survive deformation is NOT established --
  the chain rule is general, but the identification of E and S with particular
  rungs was read off a one-parameter family.""")
check("P5 dE/da is constant and set by chi", sp.simplify(sp.diff(dE, a)) == 0,
      "3 chi/2 in these units")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The factor of two is the Legendre transform, and the ladder carries the
whole thermodynamic set.

THE EINSTEIN-HILBERT ACTION IS THE FREE ENERGY, NOT THE ENERGY. F = E - TS
computed from the ladder equals W_2/(8 pi G) exactly. test_247 compared the wrong
pair of quantities.

AND TS = F HERE, so E = F + TS = 2F. THE FACTOR OF TWO IS THE EXACT RELATION
BETWEEN A FREE ENERGY AND AN INTERNAL ENERGY, not an unexplained constant.

THIS IS STANDARD AND THE LADDER REPRODUCES IT. Gibbons-Hawking: the Euclidean
gravitational action is beta F. For Schwarzschild I_E = beta M/2, giving F = M/2
and E = 2F = M. Our ladder produces the same structure WITH NO BLACK HOLE PRESENT
-- just a round leaf, its quermassintegrals, and the chain rule between them.

SO FOUR RUNGS CARRY FOUR THERMODYNAMIC POTENTIALS:

    W_1  area, ODD rung, boundary        ->  ENTROPY      S = W_1/4G
    W_2  Einstein-Hilbert, EVEN, bulk    ->  FREE ENERGY  F = W_2/8 pi G,  E = 2F
    W_3  Gauss-Bonnet, ODD, INTEGER      ->  sets T = 3 W_3/(2 pi W_2)

with the Legendre transform E - TS - F = 0 exact. THE PARITY GRADING OF THE
LADDER MAPS ONTO THE THERMODYNAMIC ROLES.

AND THE LAST CHAIN-RULE STEP NOW READS. d/da(W_2) = 3 W_3 gives dE/da = 3 chi/2,
constant: THE ENERGY GROWS LINEARLY IN THE ADVANCE AT A RATE FIXED BY THE EULER
CHARACTERISTIC. All three steps are now interpreted -- geometric, the first law,
and the topological rate.

⚠ CAUTION CARRIED FORWARD. All of this is on the ROUND LEAF, where every rung is
a power of a. The chain rule is general; the IDENTIFICATION of E and S with
particular rungs was read off a one-parameter family, and whether the roles
survive deformation is NOT established.

SEVERITY: C2. A flagged discrepancy resolved into a standard thermodynamic
relation, and the set completed.
""")
sys.exit(1 if FAILURES else 0)
