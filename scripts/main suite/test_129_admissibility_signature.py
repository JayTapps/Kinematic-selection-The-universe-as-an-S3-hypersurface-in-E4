#!/usr/bin/env python3
"""
Classification: EXPLORATORY — Diagnostic probe printing admissibility signature matrix eigenvalues on n=1 and n=2 degenerate multiplets; quantitative laws gated in test_130 and test_131.
"""
import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__))
for _cand in [_HERE, _os.path.join(_HERE, '..', 'libraries')]:
    if _os.path.isdir(_cand) and _cand not in _sys.path:
        _sys.path.insert(0, _cand)
import sympy as sp, numpy as np
from ks_speclib import *   # grid / ev / I / grad2 / dot / x1..x4 / chi, th, ph
CC,TT,PP,WV=set_grid(80)
def dotv(f,g):
    return (ev(sp.diff(f,chi))*ev(sp.diff(g,chi))
            + ev(sp.diff(f,th))*ev(sp.diff(g,th))/np.sin(CC)**2
            + ev(sp.diff(f,ph))*ev(sp.diff(g,ph))/(np.sin(CC)**2*np.sin(TT)**2))

def DE(u, psis, lam):
    """admissibility signature matrix on a degenerate multiplet"""
    gu = grad2(u)
    n=len(psis); M=np.zeros((n,n)); N=np.zeros((n,n))
    for a in range(n):
        for b in range(n):
            M[a,b]=I(0.5*gu*dotv(psis[a],psis[b]) - dotv(u,psis[a])*dotv(u,psis[b])
                     - 0.5*lam*gu*ev(psis[a])*ev(psis[b]))
            N[a,b]=I(ev(psis[a])*ev(psis[b]))
    # generalised: solve M v = e N v  (harmonics of same n are orthogonal, N diagonal)
    Nh=np.diag(1/np.sqrt(np.diag(N)))
    return Nh@M@Nh

n1=[x1,x2,x3,x4]
n2=[4*x4**2-1, x1*x2, x1*x3, x2*x3, x1*x4, x2*x4, x3*x4]

for uname,u in [('u = x4   (L=1)', x4), ('u = 4x4^2-1  (L=2)', 4*x4**2-1), ('u = x1*x2  (L=2)', x1*x2)]:
    print(f"\n=== {uname} ===")
    A=DE(u,n1,3.0); w=np.linalg.eigvalsh(A)
    print(f"  n=1 multiplet (lam=3):  eigenvalues {np.round(w,6)}")
    print(f"     trace {np.trace(A):+.6f}   traceless part {np.round(w-np.trace(A)/4,6)}")
    B=DE(u,n2,8.0); w2=np.linalg.eigvalsh(B)
    print(f"  n=2 subset    (lam=8):  eigenvalues {np.round(w2,6)}")

print("\n[EXPLORATORY] test_129_admissibility_signature.py: Diagnostic probe printing admissibility signature matrix eigenvalues on n=1 and n=2 degenerate multiplets; quantitative laws gated in test_130 and test_131.", flush=True)
