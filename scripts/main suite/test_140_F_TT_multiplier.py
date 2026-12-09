#!/usr/bin/env python3
"""
TT multiplier of delta^2 F, F = a1^3/a0.

DERIVED for TT h (tr h = 0):
   delta^2 V = -(1/4)||h||^2
   delta^2 A = int R^(2) - (3/2)||h||^2 = (1/4)<h,Lap h> - ||h||^2     [using int R^(2) = (1/4)<h,Lap h> + (1/2)||h||^2]
   both first variations vanish, so
       delta^2 F / F0 = 3 delta^2 A / A0 - delta^2 V / V0
                      = ( <h,Lap h> - 2||h||^2 ) / (8 Vol)
   i.e. the TT multiplier is (Lap - 2)/8 -- the SAME (Lap-2) factor that appears in
   DF|_TT and as one root of delta^2 J.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-3] Measured/predicted ratio equals 1.000 +/- 1e-3 for all 3 TT tensors.
  P2 [control] Wrong sign (mu + 2)/(8 Vol) fails against measured values.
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

import sympy as sp, numpy as np, time
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP
S,C=sp.sin(chi),sp.cos(chi)
gam=sp.diag(1,S**2,S**2*sp.sin(th)**2)
Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
def TT(a):
    b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; cc=-a*S**2/2
    d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
    h=sp.zeros(3,3); h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
    h[1,1]=cc*Y+d*Tth; h[2,2]=cc*sp.sin(th)**2*Y+d*Tph
    return h
def a0a1(Cm,ev,n=220):
    """Vol and (1/6) int R for the compiled metric at parameter ev"""
    fG,fdG,fg,fgi,fdet=Cm
    x,w=np.polynomial.legendre.leggauss(n); Cq=(x+1)*np.pi/2; W=w*np.pi/2
    CC,TT_,=np.meshgrid(Cq,Cq,indexing='ij'); WW=np.outer(W,W)
    sh=CC.shape
    B=lambda f: np.broadcast_to(np.asarray(f(CC,TT_,ev),dtype=float),sh)
    G=np.array([[[B(fG[l][i][j]) for j in range(3)] for i in range(3)] for l in range(3)])
    dG=np.zeros((3,3,3,3)+sh)
    for k in range(2):
        for l in range(3):
            for i in range(3):
                for j in range(3): dG[k,l,i,j]=B(fdG[k][l][i][j])
    gmi=np.array([[B(fgi[i][j]) for j in range(3)] for i in range(3)])
    Ric=np.zeros((3,3)+sh)
    for i in range(3):
        for j in range(3):
            acc=np.zeros(sh)
            for l in range(3):
                acc+=dG[l,l,i,j]-dG[j,l,i,l]
                for m in range(3): acc+=G[l,l,m]*G[m,i,j]-G[l,j,m]*G[m,i,l]
            Ric[i,j]=acc
    Rs=np.einsum('ij...,ij...->...',gmi,Ric)
    vol=np.sqrt(np.abs(B(fdet)))
    a0=2*np.pi*np.sum(WW*vol); a1=2*np.pi*np.sum(WW*Rs*vol)/6.0
    return a0,a1
TPv=2*np.pi**2; F0=4*np.pi**4
DATA={'a = sin^4':(S**4,15.70655,-209.5286),
      'a = sin^8':(S**8,21.01438,-477.4079),
      'a = sin^4(1-3cos^2)':(S**4*(1-3*C**2),28.01018,-756.6003)}
print(__doc__.strip()); print()
print(f"{'case':22s} {'mu_eff':>9} {'predicted':>12} {'measured':>12} {'ratio':>9}")
_ratios140 = []
_bad140 = []
for nm,(a,n0,n1) in DATA.items():
    h=TT(a); Cm=compile_metric(gam+e*h)
    A0,A1=a0a1(Cm,0.0); F_0=A1**3/A0
    res=[]
    for ev in (0.004,0.008):
        A0e,A1e=a0a1(Cm,ev); res.append((ev,(A1e**3/A0e-F_0)/F_0/ev**2))
    meas=2*res[0][1]-res[1][1]
    pred=(n1-2*n0)/(8*TPv)
    _ratios140.append(meas/pred); _bad140.append(meas/((n1+2*n0)/(8*TPv)))
    print(f"{nm:22s} {n1/n0:9.4f} {pred:12.6f} {meas:12.6f} {meas/pred:9.6f}",flush=True)
print(f"\n  Berger (mu=-6): predicted {(-6-2)/8/TPv*TPv:.6f}/Vol = {-1/TPv:.6f} per ||h||^2;"
      f" measured -0.0498 to -0.0516")

# ---- G11 gated checks ----
_dev = max(abs(r - 1.0) for r in _ratios140)
check("P1 [numeric] measured/predicted ratio = 1.000 +/- 1e-3 on 3 TT tensors", len(_ratios140) == 3 and _dev < 1e-3, f"max|ratio-1|={_dev:.3e}")
check("P2 [control] wrong root (mu+2) fails", max(abs(r - 1.0) for r in _bad140) > 0.1)
sys.exit(1 if FAIL else 0)
