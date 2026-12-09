#!/usr/bin/env python3
"""
test_133 -- Trace law with curvature coupling xi: Tr dE = -(1/3) lam_L d (lam_n + 6 xi) ||u||^2/Vol.
Classification: VERDICT (Section [B] only; Section [A]'s buggy contraction is replaced by test_132_deltaR_identity.py, see TEST_INDEX_sep26.md)
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-4] Section [B] trace law ratio measured/predicted = 1.0000 +/- 1e-4 across all 18 (u, multiplet, xi) configurations (xi in {0, 1/8, 1/4}).
  P2 [numeric, tol 1e-4] Yamabe coupling xi = 1/8 shifts lam_n -> lam_n + 3/4 (matching test_169_yamabe_rp.py).
  P3 [control] Omitting curvature coupling (comparing xi=1/4 measurement against xi=0 prediction) fails.
"""
import sys

import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
for _cand in [_HERE, _os.path.join(_HERE, '..', 'libraries')]:
    if _os.path.isdir(_cand) and _cand not in sys.path:
        sys.path.insert(0, _cand)

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp, numpy as np
chi,th,ph=sp.symbols('chi theta phi',real=True); X=[chi,th,ph]
gam=sp.diag(1,sp.sin(chi)**2,sp.sin(chi)**2*sp.sin(th)**2); gi=gam.inv()
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def hess(f): return sp.Matrix(3,3,lambda i,j: sp.diff(f,X[i],X[j])-sum(Gam[l][i][j]*sp.diff(f,X[l]) for l in range(3)))
def lap(f): return sp.simplify(sum(gi[i,j]*hess(f)[i,j] for i in range(3) for j in range(3)))
def cov3(T,n,i,j):   # nabla_n T_ij
    return sp.diff(T[i,j],X[n])-sum(Gam[l][n][i]*T[l,j] for l in range(3))-sum(Gam[l][n][j]*T[i,l] for l in range(3))

print("[A] pointwise check:  dR[du(x)du] = (Lap u)^2 - |Hess u|^2 - 4|grad u|^2\n")
for uname,u in [('cos(chi)',sp.cos(chi)), ('4cos^2-1',4*sp.cos(chi)**2-1),
                ('sin(chi)cos(th)',sp.sin(chi)*sp.cos(th))]:
    du=[sp.diff(u,X[i]) for i in range(3)]
    h=sp.Matrix(3,3,lambda i,j: du[i]*du[j])
    trh=sp.simplify(sum(gi[i,j]*h[i,j] for i in range(3) for j in range(3)))
    # nabla^a nabla^b h_ab
    D=[[[sp.together(cov3(h,n,i,j)) for j in range(3)] for i in range(3)] for n in range(3)]
    acc=0
    for m in range(3):
        for n in range(3):
            if gi[m,n]==0: continue
            for i in range(3):
                for j in range(3):
                    if gi[i,j]==0: continue
                    t=sp.diff(D[n][i][j],X[m])
                    for l in range(3):
                        t-=Gam[l][m][n]*D[l][i][j]+Gam[l][m][i]*D[n][l][j]+Gam[l][m][j]*D[n][i][l]
                    acc+=gi[m,n]*gi[i,j]*t
    dR=sp.simplify(-lap(trh)+sp.simplify(acc)-2*trh)
    H=hess(u); H2=sum(gi[i,k]*gi[j,l]*H[i,j]*H[k,l] for i in range(3) for j in range(3)
                      for k in range(3) for l in range(3) if gi[i,k]!=0 and gi[j,l]!=0)
    g2=sum(gi[i,j]*du[i]*du[j] for i in range(3) for j in range(3))
    pred=sp.simplify(lap(u)**2-H2-4*g2)
    print(f"    u={uname:18s}  dR - pred = {sp.simplify(dR-pred)}")

print("\n[B] TRACE LAW with curvature coupling:  Tr dE = -(1/3) lam_L d (lam_n + 6 xi) ||u||^2/Vol")
from ks_speclib import *   # grid / ev / I / grad2 / dot / x1..x4 / chi, th, ph
CC,TT,PP,WV=set_grid(48)
iS2=1/np.sin(CC)**2; iST2=1/(np.sin(CC)**2*np.sin(TT)**2)
def pack(f): return (ev(f),ev(sp.diff(f,chi)),ev(sp.diff(f,th)),ev(sp.diff(f,ph)))
def dp(A,B): return A[1]*B[1]+A[2]*B[2]*iS2+A[3]*B[3]*iST2
XS=[pack(f) for f in [x1,x2,x3,x4]]
n2f=[x1*x2,x1*x3,x1*x4,x2*x3,x2*x4,x3*x4,x1**2-x2**2,x1**2+x2**2-2*x3**2,1-4*x4**2]
n2=[pack(f) for f in n2f]; Vol=2*np.pi**2
def trDE(uf,PS,lam_n,xi):
    U=pack(uf); gu=dp(U,U); du=[dp(U,P) for P in PS]
    H=hess(uf); Hs=sum(gi[i,k]*gi[j,l]*H[i,j]*H[k,l] for i in range(3) for j in range(3)
                       for k in range(3) for l in range(3) if gi[i,k]!=0 and gi[j,l]!=0)
    dR=ev(sp.together(lap(uf)**2-Hs))-4*gu
    tot=0.0
    for a,P in enumerate(PS):
        nrm=I(P[0]**2)
        tot+=I(0.5*gu*dp(P,P)-du[a]**2-0.5*lam_n*gu*P[0]**2+xi*dR*P[0]**2)/nrm
    return tot
print(f"  {'u':>10} {'lam_L':>6} {'mult':>5} {'xi':>7} {'measured':>12} {'predicted':>12} {'ratio':>9}")
_ratios_b = []
_yamabe_ok = True
for un,uf,lamL in [('x4',x4,3.),('4x4^2-1',4*x4**2-1,8.),('x1x2',x1*x2,8.)]:
    nu=I(pack(uf)[0]**2)
    for mn,PS,ln,d in [('n=1',XS,3.,4),('n=2',n2,8.,9)]:
        for xi in (0.0,0.125,0.25):
            t=trDE(uf,PS,ln,xi); pr=-(1/3)*lamL*d*(ln+6*xi)*nu/Vol
            _ratios_b.append(t/pr)
            if abs(xi - 0.125) < 1e-12:
                _yamabe_ok = _yamabe_ok and abs(t/pr - 1.0) < 1e-4
            print(f"  {un:>10} {lamL:6.0f} {mn:>5} {xi:7.3f} {t:12.6f} {pr:12.6f} {t/pr:9.6f}")

# ---- G11 gated checks (Section [B]; Section [A] is replaced by test_132) ----
_max_b = max(abs(r - 1.0) for r in _ratios_b)
check("P1 [numeric] Sec [B] trace law with curvature coupling across 18 configs", len(_ratios_b) == 18 and _max_b < 1e-4, f"max|ratio-1|={_max_b:.3e}")
check("P2 [numeric] Sec [B] Yamabe xi=1/8 spectrum shift (lam_n + 3/4) matches", _yamabe_ok)
_t25 = trDE(x4, XS, 3.0, 0.25)
_pr0 = -(1/3)*3.0*4*3.0*I(pack(x4)[0]**2)/Vol
check("P3 [control] xi=0.25 trace differs from xi=0 prediction", abs(_t25/_pr0 - 1.0) > 0.4, f"ratio={_t25/_pr0:.4f}")
sys.exit(1 if FAIL else 0)
