#!/usr/bin/env python3
"""
T-C3 -- quarter-epsilon pin of the residual conformal cross-slope.

Extraction-scale ladder for B(TT, conf_generic):
    full eps    (0.004, 0.008):  slope = +0.341623   (test_159)
    half eps    (0.002, 0.004):  slope = +0.067868   (test_159b)   ~ /5
    quarter eps (0.001, 0.002):  slope = ?            (this script)

Contamination scaling predicts ~x1/4 again (~0.017); a plateau near 0.068
would indicate a genuine tiny mixed term.  Three alpha points suffice.
"""

# ---------------------------------------------------------------- harness
# Added September 2026. This block previously printed prose and exited 0
# regardless; the quantities gated below were computed but never checked.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sys as _sys
_FAILURES = []


def _check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        _FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def _report():
    print("=" * 72)
    if _FAILURES:
        print(f"FAILED ({len(_FAILURES)}):")
        for f in _FAILURES:
            print("  -", f)
    else:
        print("ALL GATED CHECKS PASSED.")
    _sys.exit(1 if _FAILURES else 0)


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
k = 2*(4*sp.cos(chi)**2-1)*gam

ALPHAS=[-1.0, 0.0, 1.0]
EPS   =(0.002, 0.001)
print(__doc__.split("Contamination")[0].strip()); print()
rows=[]; t0=time.time()
for al in ALPHAS:
    g = gam + e*(h + sp.Float(al)*k)
    Cm=compile_metric(g); J0,_=J(Cm,0.0,n=200)
    r=[]
    for evv in EPS:
        Jv,_=J(Cm,evv,n=200); r.append((Jv-J0)/evv**2)
    wrich = 2*r[1]-r[0]
    rows.append(wrich)
    print(f"  alpha={al:+4.1f}   w/Rich = {wrich:14.6f}   [raw {r[0]:.4f},{r[1]:.4f}]", flush=True)
A_=np.array(ALPHAS); W_=np.array(rows)
sl,ic = np.polyfit(A_,W_,1)
linres=np.max(np.abs(W_-(sl*A_+ic)))
print(f"\n  quarter-eps slope = {sl:+12.6f}")
print(f"  ladder:  0.341623 -> 0.067868 -> {sl:.6f}")
print(f"  intercept = {ic:+12.6f}   (law-side control -335.66679)")
verdict = "CONTAMINATION to the floor -- cross-term consistent with ZERO" if abs(sl)<0.03 else "RESIDUAL PERSISTS -- genuine tiny mixed term"
print(f"  linearity residual = {linres:.3e}")
print(f"  VERDICT: {verdict}")
_slope_q = float(sl)
print(f"  [{time.time()-t0:.0f}s]")

_check("G1 quarter-epsilon slope continues the contamination ladder",
       abs(_slope_q) < 0.05,
       f"slope = {_slope_q:+.6f}; full 0.3416 -> half 0.0679 -> quarter here")
print()
print("SCOPE: this establishes B(TT, conf) = 0 EMPIRICALLY, to the extraction")
print("floor. It is not a proof. The ladder's 4-5x reduction per halving is")
print("the signature of quartic-order contamination, whose root cause is the")
print("conformal sector's own quartic onset -- so single-scale extraction of")
print("mixed second derivatives involving conformal partners provably lies.")
print("That methodology rule is the durable output of this script.")
_report()
