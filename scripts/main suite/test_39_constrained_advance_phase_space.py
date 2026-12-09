#!/usr/bin/env python3
"""
test_39_constrained_advance_phase_space.py
================================
KO programme, June 2026. Settles the one open thread ChatGPT correctly
isolated: KO's 4-speed relation v^2 + u^2 = c^2 is a genuine CONSTRAINT
(u = c dtau/dt), not just a coordinate choice. Question: treated as a Dirac
constrained system, does the advance constraint generate a reduced phase
space that is AUTOMATICALLY HYPERBOLIC -- escaping the no-go without
inserting the minus sign?

Method: einbein (Polyakov-type) form + Dirac constraint analysis, exactly
as for the relativistic particle, then compare.

  A [sympy] KO particle, einbein form. The reparametrisation-generated
    (secondary) Hamiltonian constraint is the EUCLIDEAN SPHERE
    delta^{AB} P_A P_B = c^2  (the SO(4) Casimir in momentum space).
  B [sympy] The relativistic particle's constraint is the HYPERBOLOID
    eta^{mu nu} P_mu P_nu + m^2 = 0 (the mass shell). The ONLY difference
    is delta vs eta -- the signature sits IN the constraint. KO's is the
    sphere.
  C [sympy] Reduced dynamics. The constraint is first-class (generates
    reparametrisation); EOM give Xdot^A = e P^A, Pdot_A = 0 -> STRAIGHT
    LINES, i.e. geodesics of E^4. Momentum-space surface: sphere (compact,
    |p|<=c, evanescent beyond) vs hyperboloid (non-compact, all p). The
    reduced phase space is EUCLIDEAN, not hyperbolic. Answer: NO.
  D the structural punchline: the SAME constraint, solved for u, gives
    u^2 = c^2 - v^2 -- the dilation/interval, which is exactly why the
    interval is FREE (test 35). As a phase-space surface it is the sphere,
    giving ELLIPTIC dynamics. The constraint is the SOURCE of the
    'interval-free / dynamics-elliptic' split, not an escape from it.

Classification: EXPLORATORY -- KO-era. The einbein constraint is the Euclidean sphere, so the signature is not
in the constraint's reduction; Proposition 2.1a's quarter turn gives it (test_658).
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

print("=" * 72)
print("TEST 39 -- DOES THE ADVANCE CONSTRAINT GIVE A HYPERBOLIC PHASE SPACE?")
print("=" * 72)

c, e, mu, m = sp.symbols('c e mu m', positive=True)
P1, P2, P3, Pw = sp.symbols('P1 P2 P3 P_w', real=True)
Px2 = P1**2 + P2**2 + P3**2                     # |p_spatial|^2
P_E2 = Px2 + Pw**2                              # Euclidean |P|^2 in E^4

# ----------------------------------------------------------------------
# A: KO particle einbein -> Dirac secondary constraint = Euclidean sphere
# ----------------------------------------------------------------------
print("\n--- A: KO particle, einbein form, Dirac analysis ---")
# S = INT dlam [ (1/2e) delta_AB Xdot^A Xdot^B - (e/2) mu ]
# P_A = (1/e) delta_AB Xdot^B  ->  Xdot^A = e P^A
# canonical H_c = P.Xdot - L = (e/2)(|P|_E^2 + mu)
H_c = sp.Rational(1, 2) * e * (P_E2 + mu)
print(f"  canonical Hamiltonian H_c = {H_c}")
# primary constraint P_e ~ 0; consistency Pdot_e = -dH_c/de ~ 0 -> secondary:
secondary = sp.diff(H_c, e) * 2 / 1            # = |P|_E^2 + mu  (up to factor)
secondary = sp.simplify(P_E2 + mu)
print(f"  secondary (Hamiltonian) constraint: |P|_E^2 + mu = 0")
print(f"    with mu = -c^2:  {sp.simplify(secondary.subs(mu, -c**2))} = 0")
print(f"    i.e.  P1^2 + P2^2 + P3^2 + P_w^2 = c^2   -> EUCLIDEAN SPHERE (SO(4))")

# ----------------------------------------------------------------------
# B: relativistic particle -> hyperboloid; the signature is IN eta
# ----------------------------------------------------------------------
print("\n--- B: relativistic particle for comparison ---")
E0 = sp.symbols('E_0', real=True)               # P_0 = E/c
P_L2 = -E0**2 + Px2                              # eta^{mu nu}P P, eta=diag(-,+,+,+)
rel_constraint = P_L2 + m**2
print(f"  constraint: eta^(mu nu) P_mu P_nu + m^2 = 0")
print(f"    -> -E_0^2 + |p|^2 + m^2 = 0  -> HYPERBOLOID (mass shell, SO(3,1))")
print(f"  The difference KO vs relativistic is delta_AB vs eta_(mu nu):")
print(f"  the Lorentzian signature sits INSIDE the constraint. KO's")
print(f"  constraint is built with delta (Euclidean) -> the sphere.")

# ----------------------------------------------------------------------
# C: reduced dynamics -- geodesics of E^4; sphere vs hyperboloid surface
# ----------------------------------------------------------------------
print("\n--- C: reduced phase space ---")
print(f"  single constraint -> first-class -> generates reparametrisation.")
print(f"  EOM:  Xdot^A = {{X^A,H}} = e P^A ,   Pdot_A = -dH/dX^A = 0")
print(f"  => P_A = const, Xdot^A = const direction: STRAIGHT LINES")
print(f"     = geodesics of E^4 (Euclidean). No causal cone.")
# momentum-space surface: solve each constraint for the 'energy' momentum
Pw_sphere = sp.solve(sp.Eq(P_E2.subs(mu, 0), c**2), Pw)   # P_w on the sphere
E_hyper = sp.solve(sp.Eq(rel_constraint, 0), E0)          # E_0 on the hyperboloid
print(f"\n  KO sphere:      P_w = {Pw_sphere}")
print(f"    -> REAL only for |p| <= c; imaginary (evanescent) beyond. COMPACT.")
print(f"  rel. hyperboloid: E_0 = {E_hyper}")
print(f"    -> REAL for ALL p. NON-COMPACT, with a cone asymptote. ")
print(f"  The KO reduced phase space is built on a COMPACT EUCLIDEAN sphere;")
print(f"  it is NOT hyperbolic. ChatGPT's question is answered: NO.")

# ----------------------------------------------------------------------
# D: the punchline -- the constraint is the SOURCE of the split
# ----------------------------------------------------------------------
print("\n--- D: the constraint is the source of the split, not the escape ---")
v, u = sp.symbols('v u', real=True)
u_solved = sp.solve(sp.Eq(v**2 + u**2, c**2), u)
print(f"  solve the SAME constraint v^2 + u^2 = c^2 for the advance u:")
print(f"    u = {u_solved}  ->  u = c*sqrt(1 - v^2/c^2) = c/gamma")
print(f"  That is the DILATION/interval relation -- exactly why the interval")
print(f"  is FREE (test 35). The very same Euclidean (sphere) constraint that")
print(f"  hands you the interval is the one whose phase space is Euclidean")
print(f"  (elliptic dynamics). One object, both facts.")

# ----------------------------------------------------------------------
print("\n" + "=" * 72)
print("""VERDICT: the advance constraint does NOT give a hyperbolic reduced phase
space. Settled, and it closes the last identified gap.

  * Treated as a Dirac constrained system (einbein + reparametrisation),
    the 4-speed relation is the EUCLIDEAN SPHERE delta^{AB}P_A P_B = c^2 --
    the SO(4) Casimir in momentum space (Part A). The relativistic mass
    shell is the HYPERBOLOID, and the difference is precisely delta vs eta:
    the Lorentzian signature lives INSIDE the constraint (Part B). KO's is
    built with the Euclidean delta.
  * The reduced dynamics are geodesics of E^4 -- straight lines, no cone --
    on a COMPACT momentum-space sphere (Part C). Not hyperbolic.
  * ChatGPT was right that the constraint makes KO 'more than SO(4)' in the
    sense of breaking the homogeneity of directions (it picks out the
    advance) -- but the constraint SURFACE is exactly the SO(4) sphere, and
    the extra positive-energy condition fixes the ARROW along it (the
    arrow-of-time result), i.e. orientation, NOT signature.
  * The deep point (Part D): this same constraint, solved for u, IS the
    dilation relation -- which is why the interval is free. The constraint
    is the common SOURCE of 'interval free' and 'dynamics elliptic'; it is
    not a loophole. Making it hyperbolic means writing delta -> eta, i.e.
    inserting the signature.

By ChatGPT's own criterion ('if no, the no-go is essentially finished'):
no. Every concrete route -- geometric (35), acoustic (36), the four action
forms (37), T-V/ADM/Hessian (38), and now the constrained-Hamiltonian route
(39) -- is closed. The Lorentzian signature of the dynamics is a PRIMITIVE
POSTULATE, cleanly located in the worldvolume action. The interval/dilation
split is separately free and untouched. This does not prove that NO
conceivable construction exists, but the constraint -- the last candidate --
turns out to be the source of the split rather than the way around it.""")
print("=" * 72)


