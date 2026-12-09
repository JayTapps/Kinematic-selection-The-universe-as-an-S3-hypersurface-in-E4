"""Angular test: sample the theta-dependence instead of inferring it.
Runs base B2 at r=1/2, s in {0,1,2}, at three rational points on the circle.
PREDICTION: roots identical at every angle (each component factorises as
radial(s) x angular(theta)); only the overall scale changes."""
import sympy as sp
from sympy import Rational as R
import bijet as B

pts = [("3/5,4/5", R(3,5), R(4,5)), ("5/13,12/13", R(5,13), R(12,13)),
       ("8/17,15/17", R(8,17), R(15,17))]
r = sp.Symbol('r')
Af, Ff = 1 + r**2/4, r - r**3/12
r0 = R(1,2)

import t107f as T
print(f"{'theta0':>12s} {'comp':>10s} {'f(0)':>26s} {'f(1)':>6s} {'s2':>16s}")
store = {}
for nm, c0, s0 in pts:
    B.set_point(c0, s0)
    for cname, which in [("C_rthr",(0,1,0)), ("C_rthth",(0,1,1)), ("C_thphph",(1,2,2))]:
        f0 = T.residual(Af, Ff, r0, R(0), which)
        f1 = T.residual(Af, Ff, r0, R(1), which)
        f2 = T.residual(Af, Ff, r0, R(2), which)
        s2 = sp.nsimplify(sp.simplify(2*f0/(f0+f2))) if (f0+f2)!=0 else None
        store[(nm,cname)] = (sp.nsimplify(f0), f1, s2)
        print(f"{nm:>12s} {cname:>10s} {str(sp.nsimplify(f0))[:26]:>26s} {str(f1):>6s} {str(s2)[:16]:>16s}")
    print()

print("--- root invariance across angles ---")
for cname in ["C_rthr","C_rthth","C_thphph"]:
    roots = {store[(nm,cname)][2] for nm,_,_ in pts}
    ones  = {store[(nm,cname)][1] for nm,_,_ in pts}
    print(f"  {cname:10s} s2 identical at all angles: {len(roots)==1} ({roots.pop()})"
          f"   f(1)=0 at all angles: {ones=={0}}")

print("\n--- scale ratios (should be the ratio of angular factors) ---")
for cname in ["C_rthr","C_rthth","C_thphph"]:
    base = store[(pts[0][0],cname)][0]
    rs = [sp.nsimplify(store[(nm,cname)][0]/base) for nm,_,_ in pts]
    print(f"  {cname:10s} " + "  ".join(f"{str(x):>14s}" for x in rs))
