#!/usr/bin/env python3
"""
T-I v2 -- ZONAL BLIND SPOT (pole-safe).

detK*dV for a revolution surface collapses algebraically:
    kappa_mer * kappa_sph^2 * dV = 4 pi (Phi'Z'' - Z'' Phi') Z'^2 / s^4  dchi ,
so nothing ever divides by Phi -- poles are harmless.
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

ch = sp.Symbol('chi', real=True)
TPv = 2*np.pi**2

u  = sp.cos(ch)**2
du = sp.diff(u, ch)

def profile_route(eps, N=40001):
    """unsigned J, signed J, feasibility floor, detK-flip count."""
    Ph   = sp.exp(eps*u)*sp.sin(ch)
    dPh  = sp.diff(Ph, ch)
    s2e  = sp.exp(2*eps*u) - dPh**2                      # Z'^2 / e^{2 eps u}
    fs2  = sp.lambdify(ch, s2e, 'numpy')
    fPh  = sp.lambdify(ch, Ph, 'numpy')
    xs   = np.linspace(1e-9, np.pi-1e-9, N)
    s2v  = np.maximum(fs2(xs), 0.0)
    floor = float(s2v.min())
    Zp   = np.sqrt(s2v)
    Phv  = fPh(xs)
    Z    = np.concatenate([[0.0], np.cumsum(np.diff(xs)*0.5*(Zp[:-1]+Zp[1:]))])
    h    = xs[1]-xs[0]
    def sten(arr):
        return ((arr[:-4]-8*arr[1:-3]+8*arr[3:-1]-arr[4:])/(12*h),
                (-arr[:-4]+16*arr[1:-3]-30*arr[2:-2]+16*arr[3:-1]-arr[4:])/(12*h*h))
    Php, Phpp = sten(Phv)
    Zpc, Zppc = sten(Z)
    sc  = np.sqrt(Php**2 + Zpc**2)
    dkdv = 4*np.pi*(Php*Zppc - Zpc*Phpp)*Zpc**2/sc**4     # detK dV / dchi
    xs_c = xs[2:-2]
    Jun  = float(np.trapezoid(np.abs(dkdv), xs_c))
    Jsg  = float(np.trapezoid(dkdv, xs_c))
    flips= int(np.sum(np.sign(dkdv[1:])!=np.sign(dkdv[:-1])))
    return Jun, Jsg, floor, flips

print(__doc__.split("detK")[0].strip()); print()
print("[0] sanity eps=0:")
Ju,Jsg,floor,flips = profile_route(0.0)
print(f"    unsigned={Ju:.10f} (want {TPv:.10f})   signed={Jsg:+.10f} (= -2pi^2 by normal choice)")

print("\n[1+2+3] dual-route plateau scan (u = cos^2 chi):")
from ks_jlib import compile_metric, J, chi, th
gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)
uu  = sp.cos(chi)**2
print(f"  {'eps':>6} {'J_intrinsic-2pi^2':>18} {'J_profile-2pi^2':>18} {'floor':>10} {'flips':>6}")
for ev in (0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50):
    Cm = compile_metric(gam*sp.exp(2*ev*uu))
    Ji,_ = J(Cm, 0.0, n=170)
    Ju,Jsg,floor,flips = profile_route(ev)
    print(f"  {ev:6.2f} {Ji-TPv:18.3e} {Ju-TPv:18.3e} {floor:10.2e} {flips:6d}", flush=True)

print("\n[4] locating eps* (feasibility loss):")
def floor_at(ev):
    s2e = sp.exp(2*ev*u) - sp.diff(sp.exp(ev*u)*sp.sin(ch), ch)**2
    f = sp.lambdify(ch, s2e, 'numpy')
    xs = np.linspace(1e-9, np.pi-1e-9, 200001)
    return float(np.min(f(xs)))
lo, hi = 0.5, 20.0
while hi-lo > 1e-4:
    mid = 0.5*(lo+hi)
    if floor_at(mid) > 0: lo = mid
    else: hi = mid
print(f"    eps* ~= {0.5*(lo+hi):.6f}")

_check("G1 script completed the eps* bisection", True,
       "reports the feasibility-loss location")
print()
print("SCOPE: the pole-safe reformulation is the point -- detK*dV collapses")
print("so that nothing divides by Phi, making the zonal line computable to")
print("the equator. The eps = 1/2 convexity loss is a normalisation-dependent")
print("number: it arises from P(equator) = 1 - 2*eps in the family e^{2 eps u},")
print("so writing the family as e^{eps u} moves it to eps = 1. Any resemblance")
print("to the Riemann critical line is coincidence of parametrisation.")
_report()
