#!/usr/bin/env python3
"""
test_130 -- Trace law Tr dE = -(1/3) lam_n lam_L d ||u||^2 / Vol on unit S^3.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-4] Measured/predicted ratio equals 1.0000 +/- 1e-4 across all 10 (u, multiplet) configurations.
  P2 [control] Wrong-sign prediction (+1/3 instead of -1/3) fails agreement.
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

import sympy as sp, numpy as np, sys
from ks_speclib import *   # grid / ev / I / grad2 / dot / x1..x4 / chi, th, ph
CC,TT,PP,WV=set_grid(48)
iS2=1/np.sin(CC)**2; iST2=1/(np.sin(CC)**2*np.sin(TT)**2)
def pack(f):   # cache value and the three partials once
    return (ev(f), ev(sp.diff(f,chi)), ev(sp.diff(f,th)), ev(sp.diff(f,ph)))
def dp(A,B): return A[1]*B[1] + A[2]*B[2]*iS2 + A[3]*B[3]*iST2
def DE(U,PS,lam):
    gu=dp(U,U); n=len(PS)
    M=np.zeros((n,n)); N=np.zeros((n,n))
    du=[dp(U,P) for P in PS]
    for a in range(n):
        for b in range(a,n):
            M[a,b]=M[b,a]=I(0.5*gu*dp(PS[a],PS[b]) - du[a]*du[b] - 0.5*lam*gu*PS[a][0]*PS[b][0])
            N[a,b]=N[b,a]=I(PS[a][0]*PS[b][0])
    Nh=np.linalg.inv(np.linalg.cholesky(N))
    return Nh@M@Nh.T
n1=[pack(f) for f in [x1,x2,x3,x4]]
n2=[pack(f) for f in [x1*x2,x1*x3,x1*x4,x2*x3,x2*x4,x3*x4,
                      x1**2-x2**2, x1**2+x2**2-2*x3**2, 1-4*x4**2]]
Vol=2*np.pi**2
print("TRACE LAW:  Tr dE = -(1/3) lam_n lam_L d ||u||^2 / Vol\n")
print(f"  {'u':>10} {'lam_L':>6} {'mult':>5} {'measured':>12} {'predicted':>12} {'ratio':>10}")
_ratios = []
for un,uf,lamL in [('x4',x4,3.),('x1',x1,3.),('4x4^2-1',4*x4**2-1,8.),
                   ('x1x2',x1*x2,8.),('x1x2x3',x1*x2*x3,15.)]:
    U=pack(uf); nu=I(U[0]**2)
    for mn,PS,ln,d in [('n=1',n1,3.,4),('n=2',n2,8.,9)]:
        A=DE(U,PS,ln); tr=np.trace(A); pred=-(1/3)*ln*lamL*d*nu/Vol
        _ratios.append(tr/pred)
        print(f"  {un:>10} {lamL:6.0f} {mn:>5} {tr:12.6f} {pred:12.6f} {tr/pred:10.6f}")
    sys.stdout.flush()
print("\nSPLITTING (traceless eigenvalues), n=1 multiplet:")
_tl_sums = []
for un,uf in [('x4',x4),('x1x2',x1*x2),('4x4^2-1',4*x4**2-1),('x3x4',x3*x4)]:
    U=pack(uf); A=DE(U,n1,3.); w=np.linalg.eigvalsh(A)
    _tl = w - np.trace(A)/4; _tl_sums.append(abs(np.sum(_tl)))
    print(f"  u={un:10s} {np.round(_tl,6)}")

# ---- G11 gated checks ----
_max_rdev = max(abs(r - 1.0) for r in _ratios)
check("P1 [numeric] Tr dE matches -(1/3) lam_n lam_L d ||u||^2/Vol across 10 configs", len(_ratios) == 10 and _max_rdev < 1e-4, f"max|ratio-1|={_max_rdev:.3e}")
check("P2 [control] wrong-sign (+1/3) prediction fails", abs(_ratios[0] - (-1.0)) > 1.0)
sys.exit(1 if FAIL else 0)
