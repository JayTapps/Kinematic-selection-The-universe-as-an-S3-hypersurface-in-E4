#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_161d_milnor_scan.py instead. Not gated; its output must not be
# quoted as a verification.
"""
T-F -- PINCER SCAN ENGINE (coordinate pipeline, scale-corrected).

Engine: Euler-coordinate Ricci on SU(2) (verified this run against session
anchors up to the global radius-2 normalization: curvatures multiplied x4).

THREE-LEG PINCER over g = a^2 s1^2 + b^2 s2^2 + c^2 s3^2 (closed leaves):
  LEG 1 gate          det M < 0                 -> excluded pointwise
  LEG 2 Chern-Lashof  J = abc sqrt(detM) < 2pi^2 -> excluded (any realizability)
  LEG 3 A-F sharp     a1^3/(4pi^4 a0) < 1       -> convex-realizability impossible
                                                  (only on M > 0)

GATES before scan: round -> M-eigs {1,1,1}, R=6 ; Berger e=0.5 -> {0.25,0.25,3.25}
                   ; Berger e=1.5 -> {-2.75, 2.25, 2.25}.
"""
import sympy as sp
import numpy as np

th, ph, ps = sp.symbols('theta phi psi', real=True)
X = [th, ph, ps]
st, ct = sp.sin(th), sp.cos(th)
sp_, cp_ = sp.sin(ps), sp.cos(ps)
POINT = (sp.Rational(7,10), sp.Rational(9,10), sp.Rational(13,10))

def ricci_pipeline(a, b, c):
    """returns (M-eigs, detM, R) for numeric (a,b,c), radius-normalized."""
    g = sp.Matrix([
        [a*a*cp_*cp_ + b*b*sp_*sp_,             (a*a - b*b)*st*sp_*cp_,        0          ],
        [(a*a - b*b)*st*sp_*cp_,                st*st*(a*a*sp_*sp_ + b*b*cp_*cp_) + c*c*ct*ct, c*c*ct],
        [0,                                     c*c*ct,                        c*c       ]])
    gi = g.inv()
    Gam = [[[(sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m]))
              for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
    Ric = sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            acc = 0
            for l in range(3):
                acc += sp.diff(Gam[l][i][j],X[l]) - sp.diff(Gam[l][i][l],X[j])
                for m in range(3):
                    acc += Gam[l][l][m]*Gam[m][i][j] - Gam[l][j][m]*Gam[m][i][l]
            Ric[i,j] = acc
    sub = dict(zip(X, POINT))
    Rs  = float(sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3)).subs(sub))*4.0
    Gl  = Ric - sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3))*g/2
    Mm  = -gi*Gl
    Mn  = np.array([[float(Mm[i,j].subs(sub)) for j in range(3)] for i in range(3)])*4.0
    ev  = np.sort(np.linalg.eigvals(Mn).real)
    return ev, float(np.linalg.det(Mn))*(4.0**3), Rs

# ---------------- gates ----------------
print("GATES")
for nm,(a,b,c),tgt in [("round",(1,1,1),np.array([1,1,1.])),
                       ("Berger e=.5",(1,1,.5),np.array([.25,.25,3.25])),
                       ("Berger e=1.5",(1,1,1.5),np.array([-2.75,2.25,2.25]))]:
    ev,det,R = ricci_pipeline(a,b,c)
    ok = np.allclose(ev,tgt,atol=1e-6) and abs(R-(6 if nm=="round" else 8-2*c*c))<1e-6
    print(f"  {nm:14s} eigs {np.round(ev,6)} R={R:.6f}  {'PASS' if ok else 'FAIL'}", flush=True)
    assert ok

# ---------------- three-leg pincer classification ----------------
def classify(av,bv,cv):
    ev,det,R = ricci_pipeline(av,bv,cv)
    if det < 0: return "GATE"
    J = av*bv*cv*np.sqrt(det)
    if J < 2*np.pi**2/ (2*np.pi**2):   # abc*sqrt(detM) < 1
        return "J-CERT"
    if all(x>0 for x in ev):
        af = R**3*(av*bv*cv)**2/(864*np.pi**4)
        return "OPEN" if af>=1 else "AF-CERT"
    return "INDEF"

grid=[0.40,0.60,0.80,0.90,1.00,1.10,1.30,1.60]
print("\nPINCER SCAN b=1  (rows a, cols c):")
print("      a\\c " + "".join(f"{x:>10.2f}" for x in grid))
for av in grid:
    row=f"  {av:5.2f} "
    for cv in grid:
        row+=f"{classify(av,1.0,cv)[:9]:>10}"
    print(row, flush=True)

# Berger analytic boundaries for cross-check
print("\nBerger-slice boundaries (a=b=1):")
print("   J-leg roots:      c^2 sqrt(4-3c^2)=1 -> c = 1, sqrt((1+sqrt13)/6)=%.4f"%(((1+13**0.5)/6)**0.5))
print("   gate boundary:    c = 2/sqrt(3) = %.4f"%(2/3**0.5))
