#!/usr/bin/env python3
"""
Classification: EXPLORATORY — Diagnostic eps^2 vs eps^4 J-J0 scaling probe (uses ks_jlib); exploratory precursor to test_348_second_variation_conformal.py.
"""
import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__))
for _cand in [_HERE, _os.path.join(_HERE, '..', 'libraries')]:
    if _os.path.isdir(_cand) and _cand not in _sys.path:
        _sys.path.insert(0, _cand)
import sympy as sp, numpy as np, time
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP

# T_ab[Y2] on the UNIT S^2 for Y2 = P2(cos th):  T_thth = (3/2) sin^2(th), T_phph = -sin^2(th) T_thth
Tth = sp.Rational(3,2)*sp.sin(th)**2
f   = sp.sin(chi)**4                      # radial profile, vanishes fast at both poles

def run(label, g):
    t=time.time(); C=compile_metric(g)
    J0,dm0=J(C,0.0)
    print(f"  {label}")
    print(f"    background J-2pi^2 = {J0-TP:+.3e}   [compiled {time.time()-t:.0f}s]")
    print(f"    {'eps':>7} {'J-J0':>14} {'/eps^2':>13} {'/eps^4':>12}")
    for ev in (0.01,0.02,0.04,0.08):
        Jv,dm=J(C,ev); d=Jv-J0
        print(f"    {ev:7.3f} {d:14.4e} {d/ev**2:13.5e} {d/ev**4:12.4f}",flush=True)
    print(flush=True)

S2 = sp.sin(chi)**2
print("ROUND BACKGROUND -- which perturbations carry a TT part?  (eps^2 => yes, eps^4 => no)\n")

# (P1) lapse dipole  [known: eps^4]
run("P1  lapse dipole  g_chichi=(1+e*sin^3 cos cos th)^2",
    sp.diag((1+e*sp.sin(chi)**3*sp.cos(chi)*sp.cos(th))**2, S2, S2*sp.sin(th)**2))

# (P2) angular TRACELESS  h_ab = e f(chi) T_ab[Y2]   (shell-traceless, no lapse change)
run("P2  angular traceless  h_ab = e f T_ab[Y2],  f=sin^4",
    sp.diag(1, S2 + e*f*Tth, sp.sin(th)**2*(S2 - e*f*Tth)))

# (P3) angular traceless PLUS matching lapse (a different mix)
run("P3  P2 with lapse also perturbed by the same scalar",
    sp.diag((1+e*f*sp.cos(th))**2, S2 + e*f*Tth, sp.sin(th)**2*(S2 - e*f*Tth)))

print("\n[EXPLORATORY] test_119_TT_content_probe.py: Diagnostic eps^2 vs eps^4 J-J0 scaling probe (uses ks_jlib); exploratory precursor to test_348_second_variation_conformal.py.", flush=True)
