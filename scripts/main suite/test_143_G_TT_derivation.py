#!/usr/bin/env python3
"""
G's TT multiplier, DERIVED and verified.

For TT h on the unit S^3:
   delta Ric^a_b = (1 - Lap/2) h        (so tr = 0, and delta R = 0)
   |Ric|^2 = 12 + 4 R^(2) + |(1-Lap/2)h|^2
   => delta^2 int|Ric|^2 = 4[(1/4)<h,Lap h>+(1/2)||h||^2] + <h,(1-Lap/2)^2 h> - 3||h||^2
                         = (1/4)<h,Lap^2 h>
   delta^2 int R^2 = 3<h,Lap h> - 3||h||^2
   delta^2 a2 = (1/120)[ (1/2)<h,Lap^2 h> + 3<h,Lap h> - 3||h||^2 ]
   delta^2 a0 = -(1/4)||h||^2 ,  delta^2 a1 = (1/6)[(1/4)<h,Lap h> - ||h||^2]
   G = a2 a0/a1^2, all first variations vanish, so
       delta^2 G / G0 = delta^2 a2/a2 + delta^2 a0/a0 - 2 delta^2 a1/a1
                      = < h, (Lap-2)^2 h > / (120 Vol)
   i.e. delta^2 G per ||h||^2 = (1/2)[<h,Lap^2 h> - 4<h,Lap h> + 4||h||^2] / (120 Vol ||h||^2)

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 5e-4] Measured/predicted ratio equals 1.000 +/- 5e-4 on all 3 non-eigenmode TT tensors and Berger (mu=-6).
  P2 [control] Wrong sign (mu+2)^2 fails against Berger mu=-6.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp, numpy as np, time
from scipy.integrate import dblquad
chi, th = sp.symbols('chi theta', real=True); X=[chi,th,sp.Symbol('phi')]
S,C=sp.sin(chi),sp.cos(chi)
gam=sp.diag(1,S**2,S**2*sp.sin(th)**2); gi=gam.inv()
Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def TT(a):
    b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; c=-a*S**2/2
    d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
    h=sp.zeros(3,3); h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
    h[1,1]=c*Y+d*Tth; h[2,2]=c*sp.sin(th)**2*Y+d*Tph
    return h
def lap(h):
    D=[[[sp.together(sp.diff(h[i,j],X[n])-sum(Gam[l][n][i]*h[l,j] for l in range(3))
                                         -sum(Gam[l][n][j]*h[i,l] for l in range(3)))
         for j in range(3)] for i in range(3)] for n in range(3)]
    L=sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            acc=0
            for m in range(3):
                for n in range(3):
                    if gi[m,n]==0: continue
                    t=sp.diff(D[n][i][j],X[m])
                    for l in range(3):
                        t-=Gam[l][m][n]*D[l][i][j]+Gam[l][m][i]*D[n][l][j]+Gam[l][m][j]*D[n][i][l]
                    acc+=gi[m,n]*t
            L[i,j]=sp.cancel(sp.together(acc))
    return L
def ip(A,B):
    e=0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    if gi[i,k]!=0 and gi[j,l]!=0: e+=gi[i,k]*gi[j,l]*A[i,j]*B[k,l]
    f=sp.lambdify((chi,th),sp.together(e)*S**2*sp.sin(th),'numpy')
    return 2*np.pi*dblquad(lambda t_,c_: f(c_,t_),1e-9,np.pi-1e-9,
                           lambda _:1e-9,lambda _:np.pi-1e-9,epsabs=1e-12)[0]
TP=2*np.pi**2
MEAS={'sin^4':0.068937,'sin^8':0.183572,'sin^4(1-3cos^2)':0.230403}
CASES={'sin^4':S**4,'sin^8':S**8,'sin^4(1-3cos^2)':S**4*(1-3*C**2)}
print(__doc__.split("i.e.")[0].strip()); print()
print(f"  {'case':20s} {'||h||^2':>10} {'<h,Lh>':>12} {'<h,L^2h>':>12} {'predicted':>11} {'measured':>10} {'ratio':>8}")
# Berger, exact: mu = -6 eigenmode
pred_b = 0.5*((-6)**2-4*(-6)+4)/(120*TP)
_ratios143 = [0.013509 / pred_b]
print(f"  {'Berger (mu=-6)':20s} {'-':>10} {'-':>12} {'-':>12} {pred_b:11.6f} {0.013509:10.6f} {0.013509/pred_b:8.5f}")
for nm,a in CASES.items():
    t0=time.time(); h=TT(a); L=lap(h)
    n0,n1,n2 = ip(h,h), ip(h,L), ip(L,L)
    pred = 0.5*(n2-4*n1+4*n0)/(120*TP*n0)
    _ratios143.append(MEAS[nm]/pred)
    print(f"  {nm:20s} {n0:10.5f} {n1:12.4f} {n2:12.4f} {pred:11.6f} {MEAS[nm]:10.6f} "
          f"{MEAS[nm]/pred:8.5f}   [{time.time()-t0:.0f}s]", flush=True)

# ---- G11 gated checks ----
_dev143 = max(abs(r - 1.0) for r in _ratios143)
check("P1 [numeric] measured/predicted ratio = 1.000 +/- 5e-4 (Berger + 3 TT tensors)", len(_ratios143) == 4 and _dev143 < 5e-4, f"max|ratio-1|={_dev143:.3e}")
_ctrl_b = 0.5*((-6)**2 + 4*(-6) + 4)/(120*TP)
check("P2 [control] wrong root (mu+2)^2 fails on Berger", abs(0.013509/_ctrl_b - 1.0) > 1.0)
sys.exit(1 if FAIL else 0)
