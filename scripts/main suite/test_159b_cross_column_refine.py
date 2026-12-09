#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_159c_quarter_pin.py (half-epsilon stage of the same ladder) instead. Not gated; its output must not be
# quoted as a verification.
"""
T-C2 -- refinement of the anomalous generic-conformal column of T-C (test_159).

Probe 2 there measured slope +0.342 with linearity residual 0.35 -- either a
genuine mixed Hessian term B(TT, conf_generic) != 0, or higher-order mixed
structures (D^3J class) leaking through the finite-epsilon extraction.

DISCRIMINATOR: contamination shrinks with the epsilon scale; a true quadratic
cross-term does not.  This script reruns the zonal-l=2 probe at HALF the
epsilon pair, adds alpha = +/-0.25 to pin the alpha-shape, and prints the
raw per-alpha pairs so the epsilon-scaling of the extracted w can be inspected
directly.
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sympy as sp, numpy as np, time
from ks_jlib import compile_metric, J, chi, th, e
S,C = sp.sin(chi), sp.cos(chi)
gam = sp.diag(1, S**2, S**2*sp.sin(th)**2)

Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
def TT(a):
    b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; c=-a*S**2/2
    d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
    hh=sp.zeros(3,3); hh[0,0]=a*Y; hh[0,1]=hh[1,0]=b*sp.diff(Y,th)
    hh[1,1]=c*Y+d*Tth; hh[2,2]=c*sp.sin(th)**2*Y+d*Tph
    return hh
h = TT(sp.sin(chi)**4)
k = 2*(4*sp.cos(chi)**2-1)*gam               # generic conformal direction

ALPHAS=[-1.0,-0.5,-0.25,0.25,0.5,1.0]
EPS   =(0.004,0.002)                          # HALF of test_159's pair
print(__doc__.split("DISCRIMINATOR")[0].strip()); print()
rows={}
t0=time.time()
for al in ALPHAS:
    g = gam + e*(h + sp.Float(al)*k)
    Cm=compile_metric(g); J0,_=J(Cm,0.0,n=200)
    r=[]
    for evv in EPS:
        Jv,_=J(Cm,evv,n=200); r.append((Jv-J0)/evv**2)
    w_rich  = 2*r[1]-r[0]                     # Richardson, kills O(e^2) drift
    w_raw_s = r[1]
    rows[al]=(w_rich,w_raw_s,r[0])
    print(f"  alpha={al:+5.2f}   w/raw(small e)={w_raw_s:14.6f}   "
          f"w/raw(big e)={r[0]:14.6f}   w/Rich={w_rich:14.6f}", flush=True)

A_=np.array(ALPHAS); W_=np.array([rows[a][0] for a in ALPHAS])
sl,ic = np.polyfit(A_,W_,1)
linres=np.max(np.abs(W_-(sl*A_+ic)))
print(f"\n  eps-halved slope = {sl:+12.6f}   (test_159 at full eps: +0.341623)")
print(f"  linearity residual {linres:.3e}")
print(f"  VERDICT HEURISTIC: slope collapsed -> contamination;"
      f"   slope stable -> genuine mixed term", flush=True)
print(f"  [{time.time()-t0:.0f}s]")
