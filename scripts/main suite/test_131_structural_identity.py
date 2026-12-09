#!/usr/bin/env python3
"""
test_131 -- Structural identity dE^tl = -2 N^tl - P^tl on S^3 n=1 multiplet.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-12] grad x_a . grad x_b = delta_ab - x_a x_b holds pointwise.
  P2 [numeric, tol 1e-12] dE^tl = -2 N^tl - P^tl holds across all 6 harmonic profiles u.
  P3 [control] Wrong sign (-2 N^tl + P^tl) fails on x4.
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
CC,TT,PP,WV=set_grid(48)
iS2=1/np.sin(CC)**2; iST2=1/(np.sin(CC)**2*np.sin(TT)**2)
def pack(f): return (ev(f), ev(sp.diff(f,chi)), ev(sp.diff(f,th)), ev(sp.diff(f,ph)))
def dp(A,B): return A[1]*B[1]+A[2]*B[2]*iS2+A[3]*B[3]*iST2
XS=[pack(f) for f in [x1,x2,x3,x4]]
Vol=2*np.pi**2

print("[a] identity check  grad x_a . grad x_b = delta_ab - x_a x_b")
err=max(abs(np.max(np.abs(dp(XS[a],XS[b])-((1.0 if a==b else 0.0)-XS[a][0]*XS[b][0]))))
        for a in range(4) for b in range(4))
print(f"    max error {err:.2e}\n")

def tl(M): return M-np.trace(M)/4*np.eye(4)
def pieces(U):
    gu=dp(U,U); du=[dp(U,X) for X in XS]
    DEm=np.zeros((4,4)); N=np.zeros((4,4)); P=np.zeros((4,4))
    for a in range(4):
        for b in range(4):
            DEm[a,b]=I(0.5*gu*dp(XS[a],XS[b]) - du[a]*du[b] - 0.5*3.0*gu*XS[a][0]*XS[b][0])
            N[a,b]=I(gu*XS[a][0]*XS[b][0]); P[a,b]=I(du[a]*du[b])
    nrm=I(XS[0][0]**2)                      # each x_a has the same norm
    return DEm/nrm, tl(N)/nrm, tl(P)/nrm

print("[b] structural identity   dE^tl  =  -2 N^tl - P^tl")
print(f"    {'u':>12} {'lam_L':>6} {'max|dE^tl-(-2N-P)|':>22}   dE^tl eigenvalues")
CASES=[('x4',x4,3),('x1',x1,3),('4x4^2-1',4*x4**2-1,8),('x1x2',x1*x2,8),
       ('x3x4',x3*x4,8),('x1x2x3',x1*x2*x3,15),('x4(5x4^2-3)',None,15)]
_errs_b = []
for un,uf,lamL in CASES:
    if uf is None: continue
    U=pack(uf); D,Nt,Pt=pieces(U)
    Dt=tl(D); pred=-2*Nt-Pt
    w=np.linalg.eigvalsh(Dt)
    _e_b = float(np.max(np.abs(Dt-pred))); _errs_b.append(_e_b)
    print(f"    {un:>12} {lamL:6d} {_e_b:22.3e}   {np.round(w,6)}")

print("\n[c] coefficient vs L: pattern normalised to  traceless(C.C) of u's coefficient tensor")
for un,uf,lamL,ref in [('x4',x4,3,np.diag([-.25,-.25,-.25,.75])),
                       ('4x4^2-1',4*x4**2-1,8,np.diag([-2.,-2.,-2.,6.])),
                       ('x1x2x3',x1*x2*x3,15,None)]:
    U=pack(uf); D,_,_=pieces(U); Dt=tl(D); nu=I(U[0]**2)
    if ref is not None:
        k=np.trace(Dt@ref)/np.trace(ref@ref)
        print(f"    u={un:12s} lam_L={lamL:2d}  coeff={k:9.5f}   coeff*Vol/||u||^2 = {k*Vol/nu:9.5f}")
    else:
        print(f"    u={un:12s} lam_L={lamL:2d}  eigenvalues {np.round(np.linalg.eigvalsh(Dt),6)}  ||u||^2={nu:.5f}")

# ---- G11 gated checks ----
check("P1 [numeric] grad x_a . grad x_b = delta_ab - x_a x_b < 1e-12", err < 1e-12, f"err={err:.2e}")
check("P2 [numeric] dE^tl = -2 N^tl - P^tl < 1e-12 across 6 cases", len(_errs_b) == 6 and max(_errs_b) < 1e-12, f"max_err={max(_errs_b):.2e}")
_U0 = pack(x4); _D0, _N0, _P0 = pieces(_U0)
_ctrl_err = float(np.max(np.abs(tl(_D0) - (-2*_N0 + _P0))))
check("P3 [control] wrong sign (-2 N^tl + P^tl) fails on x4", _ctrl_err > 1e-2, f"ctrl_err={_ctrl_err:.3f}")
sys.exit(1 if FAIL else 0)
