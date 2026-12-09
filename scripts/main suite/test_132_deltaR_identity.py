#!/usr/bin/env python3
"""
test_132 -- Curvature response identity dR[du x du] = (Lap u)^2 - |Hess u|^2 - 4|grad u|^2.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] dR - ((Lap u)^2 - |Hess u|^2 - 4|grad u|^2) == 0 on all 4 S^3 harmonics (using expand_trig + simplify).
  P2 [control] Wrong curvature coefficient (-2|grad u|^2 instead of -4|grad u|^2) is nonzero.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp
chi,th,ph=sp.symbols('chi theta phi',real=True); X=[chi,th,ph]
gam=sp.diag(1,sp.sin(chi)**2,sp.sin(chi)**2*sp.sin(th)**2); gi=gam.inv()
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def hess(f): return sp.Matrix(3,3,lambda i,j: sp.diff(f,X[i],X[j])-sum(Gam[l][i][j]*sp.diff(f,X[l]) for l in range(3)))
def lap(f): return sp.simplify(sum(gi[i,j]*hess(f)[i,j] for i in range(3) for j in range(3)))
def cov3(T,n,i,j):
    return sp.diff(T[i,j],X[n])-sum(Gam[l][n][i]*T[l,j] for l in range(3))-sum(Gam[l][n][j]*T[i,l] for l in range(3))
print("dR[du(x)du] = (Lap u)^2 - |Hess u|^2 - 4|grad u|^2   -- CORRECT contraction\n")
_resids = []
_ctrl_resids = []
for uname,u in [('cos(chi)  [L=1]',sp.cos(chi)), ('4cos^2-1  [L=2]',4*sp.cos(chi)**2-1),
                ('sin(chi)cos(th) [L=1]',sp.sin(chi)*sp.cos(th)),
                ('sin^2 sin(th)cos(th) [L=2]',sp.sin(chi)**2*sp.sin(th)*sp.cos(th))]:
    du=[sp.diff(u,X[i]) for i in range(3)]
    h=sp.Matrix(3,3,lambda i,j: du[i]*du[j])
    trh=sp.simplify(sum(gi[i,j]*h[i,j] for i in range(3) for j in range(3)))
    D=[[[sp.together(cov3(h,n,i,j)) for j in range(3)] for i in range(3)] for n in range(3)]
    acc=0
    for m in range(3):
     for n in range(3):
      for a in range(3):
       for b in range(3):
        if gi[m,a]==0 or gi[n,b]==0: continue
        t=sp.diff(D[n][a][b],X[m])
        for l in range(3):
            t-=Gam[l][m][n]*D[l][a][b]+Gam[l][m][a]*D[n][l][b]+Gam[l][m][b]*D[n][a][l]
        acc+=gi[m,a]*gi[n,b]*t          # nabla^a nabla^b h_ab  (derivative onto tensor slots)
    dR=sp.simplify(-lap(trh)+sp.simplify(acc)-2*trh)
    H=hess(u); H2=sum(gi[i,k]*gi[j,l]*H[i,j]*H[k,l] for i in range(3) for j in range(3)
                      for k in range(3) for l in range(3) if gi[i,k]!=0 and gi[j,l]!=0)
    g2=sum(gi[i,j]*du[i]*du[j] for i in range(3) for j in range(3))
    _diff = sp.simplify(sp.expand_trig(dR-(lap(u)**2-H2-4*g2)))
    _resids.append(_diff)
    _ctrl_resids.append(sp.simplify(sp.expand_trig(dR-(lap(u)**2-H2-2*g2))))
    print(f"   u={uname:28s}  dR - pred = {_diff}")

# ---- G11 gated checks ----
check("P1 [symbolic] dR[du x du] = (Lap u)^2 - |Hess u|^2 - 4|grad u|^2 on all 4 modes", len(_resids) == 4 and all(r == 0 for r in _resids))
check("P2 [control] wrong coeff (-2|grad u|^2) fails on cos(chi)", _ctrl_resids[0] != 0, f"diff={_ctrl_resids[0]}")
sys.exit(1 if FAIL else 0)
