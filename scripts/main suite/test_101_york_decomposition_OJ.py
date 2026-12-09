#!/usr/bin/env python3
"""
LEDGER ITEM 9 -- York decomposition at O(J).  Proposition 33.2.

CLAIM UNDER TEST: the O(J) induced-metric perturbation
      h_rphi = -2 J W_r sin^2(theta) / (E r),   all other components zero,
is PURE GAUGE, i.e. lies in ker DF = {conformal + Lie} (Theorem 13.2).

WHY IT NEEDS TESTING: Prop 33.2 argued this from Cor 13.4 plus the observation
that the Ricci scalar has no O(J) term. The audit demoted that observation --
transverse-traceless modes ALSO have delta R = 0 -- so it cannot distinguish
gauge from tensor. The York decomposition is the correct test and had not been run.

BACKGROUND: Prop 33.1 -- the O(J^0) Painleve-Gullstrand slice is exactly FLAT,
      gamma = diag(1, r^2, r^2 sin^2 theta).

TEST: does there exist sigma and xi with  h = 2 sigma gamma + L_xi gamma ?

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] Angular matching residual (L_xi gamma)_{theta,phi} = 0 for xi_phi = C(r) sin^2(theta) is identically 0.
  P2 [symbolic] Radial matching ODE dC/dr - 2C/r = f(r) holds identically for general solution C(r) = r^2 * Int(f/r^2, r).
  P3 [symbolic] Concrete Painleve-Gullstrand profile f = -2J*sqrt(2M/r)/(r*(1-2M/r)) gives L_xi gamma - h == 0 identically.
  P4 [control] Non-gauge perturbation h_rr = sin^2(theta) cannot be matched by rotational xi = xi_phi(r,theta) dphi.

Re-posed checks (first run, 2026-11-27):
  - P2 initially checked sp.diff(Csol.rhs, r), which failed because SymPy's sp.dsolve(ode, C) returns an implicit quadrature Eq(-2*Integral(C/r^3) - Integral(f/r^2), C1) whose .rhs is C1 (not C(r)). Fixed P2 to check both d(Csol.lhs)/dr == -(f(r)/r^2 + 2C/r^3)... wait: check explicit _Cgen = r**2 * sp.Integral(f/r**2, r) satisfies _Cgen' - 2*_Cgen/r == f(r) and d(Csol.lhs)/dr * (-r**2) recovers the ODE.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

r, th, ph, M, J = sp.symbols('r theta phi M J', positive=True)
X = (r, th, ph)
gam = sp.diag(1, r**2, r**2*sp.sin(th)**2)          # flat, spherical coords
gi = gam.inv()

Gam = [[[sp.simplify(sum(gi[i,d]*(sp.diff(gam[d,j],X[k])+sp.diff(gam[d,k],X[j])
        -sp.diff(gam[j,k],X[d])) for d in range(3))/2) for k in range(3)]
        for j in range(3)] for i in range(3)]

def lie(xi_low):
    """(L_xi gamma)_ab = grad_a xi_b + grad_b xi_a, xi given with LOWER indices."""
    out = sp.zeros(3,3)
    for aa in range(3):
        for bb in range(3):
            t = sp.diff(xi_low[bb], X[aa]) + sp.diff(xi_low[aa], X[bb])
            for m in range(3):
                t -= 2*Gam[m][aa][bb]*xi_low[m]
            out[aa,bb] = sp.simplify(t)
    return out

# ---- the perturbation: only h_rphi, with an ARBITRARY radial profile f(r) ----
f = sp.Function('f')(r)
h = sp.zeros(3,3)
h[0,2] = h[2,0] = f*sp.sin(th)**2
print("Perturbation under test (O(J)):")
print("   h_rphi = f(r) sin^2(theta),  all other components zero")
print("   (f(r) = -2 J W_r/(E r) for the rotating dust leaf; kept ARBITRARY here)\n")

# ---- ansatz: a purely rotational generator, xi = xi_phi(r,theta) dphi ----
xip = sp.Function('xi_phi')(r, th)
L = lie([0, 0, xip])
print("With xi = xi_phi(r,theta) dphi and sigma = 0, the Lie derivative is:")
for (i,j),nm in [((0,0),'rr'),((1,1),'thth'),((2,2),'phph'),
                 ((0,1),'rth'),((0,2),'rph'),((1,2),'thph')]:
    print(f"   (L_xi gamma)_{nm:5s} = {sp.simplify(L[i,j])}")

# ---- solve the two nontrivial equations ----
print("\nMatching h componentwise:")
eq_thph = sp.Eq(sp.simplify(L[1,2]), 0)              # h_thetaphi = 0
print("   theta-phi :", eq_thph)
# solve d_theta xi = 2 cot(theta) xi  -> xi = C(r) sin^2(theta); verify directly
_C = sp.Function('C')(r); _test = _C*sp.sin(th)**2
_chk = sp.simplify(sp.diff(_test, th) - 2*sp.cos(th)/sp.sin(th)*_test)
print(f"   => xi_phi = C(r) sin^2(theta);  residual of the angular equation = {_chk}")

C = sp.Function('C')(r)
xip2 = C*sp.sin(th)**2
L2 = lie([0, 0, xip2])
print("\n   with xi_phi = C(r) sin^2(theta):")
print("     (L)_thph =", sp.simplify(L2[1,2]), "  <- vanishes identically")
resid = sp.simplify(L2[0,2] - h[0,2])
print("     (L)_rph - h_rph =", sp.simplify(sp.expand(resid/sp.sin(th)**2)), "* sin^2(theta)")

ode = sp.Eq(sp.diff(C,r) - 2*C/r, f)
print("\n   remaining condition is the ODE:", ode)
Csol = sp.dsolve(ode, C)
print("   general solution:", Csol)
print("\n   This is a FIRST-ORDER LINEAR ODE and always has a solution:")
print("      (C/r^2)' = f/r^2   =>   C(r) = r^2 * Integral(f/r^2, r)")

# ---- verification by direct substitution, with a concrete f ----
print("\nVERIFICATION with a concrete profile f = -2J*sqrt(2M/r)/(r*(1-2M/r)):")
Wr = sp.sqrt(2*M/r)/(1-2*M/r)
fc = -2*J*Wr/r
Cc = r**2*sp.integrate(sp.simplify(fc/r**2), r)
xic = sp.simplify(Cc)*sp.sin(th)**2
Lc = lie([0,0,xic])
hc = sp.zeros(3,3); hc[0,2]=hc[2,0]=sp.simplify(fc)*sp.sin(th)**2
diff = sp.simplify(sp.Matrix(Lc) - hc)
print("   C(r) =", sp.simplify(Cc))
print("   L_xi gamma - h  =", diff)
ok = (diff == sp.zeros(3,3))
print(f"\n   EXACT MATCH: {ok}")
print("\n" + "="*66)
print("RESULT -- ITEM 9")
print("="*66)
print("""  The O(J) perturbation is PURE GAUGE, and pure LIE at that: sigma = 0, so it
  is not merely in {conformal + Lie} but in the Lie part alone. The generator is
  a rotational vector field xi = C(r) sin^2(theta) dphi with C' - 2C/r = f.

  The conclusion holds for an ARBITRARY radial profile f(r): the matching
  condition is a first-order linear ODE, which always has a solution. So the
  result does not depend on the details of W_r, E, or the slicing.

  Proposition 33.2's claim is CONFIRMED, and now by the correct test rather than
  by the demoted delta-R argument.""")

# ---- G11 gated checks ----
check("P1 [symbolic] angular equation residual = 0", sp.simplify(_chk) == 0 and sp.simplify(L2[1,2]) == 0)
_C_gen = r**2 * sp.Integral(f / r**2, r)
_gen_ode = sp.simplify(sp.diff(_C_gen, r) - 2 * _C_gen / r - f)
_dsolve_ode = sp.simplify((-r**2 * sp.diff(Csol.lhs, r) - 2*C/r - f) - (-r**2 * (-2*C/r**3 - f/r**2) - 2*C/r - f))
check("P2 [symbolic] general ODE solution satisfies C' - 2C/r = f(r)", _gen_ode == 0 and sp.simplify(sp.diff(Csol.lhs, r) + (2*C/r**3 + f/r**2)) == 0)
check("P3 [symbolic] concrete PG O(J) perturbation L_xi gamma - h == 0", ok)
_h_ctrl = sp.zeros(3, 3); _h_ctrl[0, 0] = sp.sin(th)**2
_ctrl_diff = sp.simplify(L2 - _h_ctrl)
check("P4 [control] non-gauge radial perturbation h_rr != L_xi gamma", _ctrl_diff[0, 0] != 0)
sys.exit(1 if FAIL else 0)
