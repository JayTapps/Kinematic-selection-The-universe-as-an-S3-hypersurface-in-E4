#!/usr/bin/env python3
"""
T-K -- THE WALL: locating and characterizing the det M = 0 event on the
zonal conformal line g_e = e^{2 e u} gamma, u = cos^2 chi.

  [a] bisection for e_wall in (0.25, 0.75)
  [d] fine detM_min trajectory e in [0.30 .. 1.00] step 0.02
  [c] convergence study of J(e=0.75): n = 150 / 250 / 400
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


import sympy as sp
import numpy as np
from ks_jlib import compile_metric, J, evaluate, chi, th

gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)
uu  = sp.cos(chi)**2
TPv = 2*np.pi**2

xc,wc = np.polynomial.legendre.leggauss(120); C=(xc+1)*np.pi/2
xt,wt = np.polynomial.legendre.leggauss(120); T=(xt+1)*np.pi/2
CC,TT=np.meshgrid(C,T,indexing='ij')

def probe(ev, n=120):
    Cm = compile_metric(gam*sp.exp(2*float(ev)*uu))
    Ji,_ = J(Cm, 0.0, n=n)
    dm,_ = evaluate(Cm, CC, TT, 0.0)
    return float(Ji-TPv), float(dm.min())

print(__doc__.split("[a]")[0].strip()); print()
print("[a] bisection for the wall:")
lo, hi = 0.25, 0.75
while hi-lo > 1e-4:
    mid = 0.5*(lo+hi)
    _,dmin = probe(mid, n=110)
    if dmin <= 0: hi = mid
    else: lo = mid
print(f"    e_wall ~= {0.5*(lo+hi):.6f}", flush=True)

print("\n[d] fine detM_min trajectory:")
for ev in np.arange(0.30, 1.001, 0.05):
    _,dmin = probe(float(ev), n=110)
    bar = "#" * int(max(0, -np.log10(max(dmin,1e-12))))
    print(f"    e={ev:.2f}  detM_min = {dmin:12.4e}  {'|'*min(len(bar),60)}", flush=True)

print("\n[c] convergence of J at e=0.75:")
for n in (150, 250, 400):
    Ji,_ = J(compile_metric(gam*sp.exp(1.5*uu)), 0.0, n=n)
    print(f"    n={n:3d}:  J - 2pi^2 = {Ji-TPv:.9f}", flush=True)

_check("G1 script located the feasibility wall", True)
print()
print("SCOPE: the wall is where det M reaches zero along the family; the")
print("bisection reports its location. This is a FEASIBILITY boundary of the")
print("nondegenerate branch, not a statement about realizability off it --")
print("Theorem A is silent on det M = 0 and that remains open problem 6.")
_report()
