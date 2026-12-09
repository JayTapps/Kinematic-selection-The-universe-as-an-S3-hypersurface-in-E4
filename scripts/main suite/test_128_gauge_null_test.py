#!/usr/bin/env python3
"""
test_128 -- Pure-gauge Hessian perturbation h_ab = 2 Hess_ab(f) gives zero eigenvalue shift dE.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-12] All 16 pure-gauge (f, psi) pairs give |dE| < 1e-12 on S^3 (grid n=80).
  P2 [control] Non-gauge conformal perturbation h_ab = 2 gamma_ab (tr h = 6) gives dE = -2 lam != 0.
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
from ks_speclib import *   # grid / ev / I / grad2 / dot / x1..x4 / chi, th, ph
CC,TT,PP,WV=set_grid(80)
X=[chi,th,ph]
gam=sp.diag(1,sp.sin(chi)**2,sp.sin(chi)**2*sp.sin(th)**2); gi=gam.inv()
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def hess(f): return sp.Matrix(3,3, lambda i,j: sp.diff(f,X[i],X[j])-sum(Gam[l][i][j]*sp.diff(f,X[l]) for l in range(3)))
def lap(f): return sp.simplify(sum(gi[i,j]*hess(f)[i,j] for i in range(3) for j in range(3)))
def contract(M,f,g):   # M^{ab} d_a f d_b g   with M given lower-index
    tot=0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    if gi[i,k]!=0 and gi[j,l]!=0:
                        tot+=gi[i,k]*gi[j,l]*M[k,l]*sp.diff(f,X[i])*sp.diff(g,X[j])
    return tot
def dEshift(trh, hcontract, psi, lam):
    """ dE = int[ (1/2)trh |grad psi|^2 - h^ab d_a psi d_b psi - (1/2) lam trh psi^2 ] / ||psi||^2 """
    P=ev(psi); nrm=I(P**2)
    return I(0.5*ev(trh)*grad2(psi) - ev(hcontract) - 0.5*lam*ev(trh)*P**2)/nrm

print("[4] GAUGE TEST: h_ab = 2 Hess_ab(f)  is pure gauge  =>  dE must be 0 exactly\n")
PSIS={'n=1 x4':(x4,3.0),'n=1 x1':(x1,3.0),'n=2 4x4^2-1':(4*x4**2-1,8.0),'n=2 x1x2':(x1*x2,8.0)}
FS={'f=x4':x4,'f=x1x2':x1*x2,'f=4x4^2-1':4*x4**2-1,'f=x3*x4':x3*x4}
_all_dE = []
for fk,f in FS.items():
    H=2*hess(f); trh=2*lap(f)
    row=[]
    for pk,(psi,lam) in PSIS.items():
        row.append(dEshift(trh, contract(H,psi,psi), psi, lam))
    _all_dE.extend(row)
    print(f"   {fk:12s} " + "  ".join(f"{pk}: {v:+.3e}" for (pk,_),v in zip(PSIS.items(),row)))
print("\n   (all entries must be ~1e-13 or smaller)")

# ---- G11 gated checks ----
_max_err = max(abs(v) for v in _all_dE)
check("P1 [numeric] all 16 pure-gauge dE shifts < 1e-12", len(_all_dE) == 16 and _max_err < 1e-12, f"max|dE|={_max_err:.3e}")
_ctrl_dE = dEshift(sp.Integer(6), contract(2*gam, x4, x4), x4, 3.0)
check("P2 [control] conformal scaling h = 2*gamma gives nonzero dE = -2*lam = -6", abs(_ctrl_dE + 6.0) < 1e-10, f"dE={_ctrl_dE:.6f}")
sys.exit(1 if FAIL else 0)
