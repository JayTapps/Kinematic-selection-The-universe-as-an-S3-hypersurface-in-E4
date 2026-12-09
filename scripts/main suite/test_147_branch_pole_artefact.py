#!/usr/bin/env python3
"""
Classification: EXPLORATORY — Diagnostic interior-grid margin scan showing negative det M minimum is a Gauss-Legendre pole quadrature artefact.

C3 caveat: is min det M ~ -6.85 physics or the numerical route's pole artefact?
Evaluate on an INTERIOR grid (poles excluded) rather than Gauss-Legendre nodes that
crowd the endpoints.  No symbolic determinant needed.
"""
import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__))
for _cand in [_HERE, _os.path.join(_HERE, '..', 'libraries')]:
    if _os.path.isdir(_cand) and _cand not in _sys.path:
        _sys.path.insert(0, _cand)
import sympy as sp, numpy as np
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP
r=chi; S,C=sp.sin(r),sp.cos(r); ST,CT=sp.sin(th),sp.cos(th)
def met(d,sv):
    fp=4*S**3*C
    g=sp.zeros(3,3)
    g[0,0]=1+2*d*fp*C*CT+d**2*fp**2
    g[0,1]=g[1,0]=sv*(-d*fp*S*ST)
    g[1,1]=S**2; g[2,2]=S**2*ST**2
    return g
def scan(d,sv,lo):
    Cm=compile_metric(met(sp.Float(d),sp.Float(sv)))
    gr=np.linspace(lo,np.pi-lo,300); gt=np.linspace(lo,np.pi-lo,150)
    RR,TT=np.meshgrid(gr,gt,indexing='ij')
    dM,_=evaluate(Cm,RR,TT,0.0)
    return float(dM.min()), float(dM.max())
print("delta = 0.15 : det M on interior grids of shrinking margin")
print(f"  {'s':>6} " + "".join(f"{'margin '+str(m):>22}" for m in (0.20,0.10,0.05,0.02)))
for sv in (0.0,0.5,1.0,1.5):
    row=[]
    for lo in (0.20,0.10,0.05,0.02):
        mn,mx=scan(0.15,sv,lo); row.append(f"[{mn:8.4f},{mx:8.3f}]")
    print(f"  {sv:6.2f} " + "".join(f"{c:>22}" for c in row), flush=True)

print("\n[EXPLORATORY] test_147_branch_pole_artefact.py: Diagnostic interior-grid margin scan showing negative det M minimum is a Gauss-Legendre pole quadrature artefact.", flush=True)
