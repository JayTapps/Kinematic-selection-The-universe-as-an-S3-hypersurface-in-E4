#!/usr/bin/env python3
# SUPERSEDED, September 2026: this script is retained for the record.
# Use test_164b_the_wall.py instead. Not gated; its output must not be
# quoted as a verification.
"""
T-J -- FEASIBILITY MAP of the zonal conformal line  g_e = e^{2e u} gamma,
u = cos^2 chi.  Question: what happens at the revolution-construction edge?

Interior feasibility:  s^2(chi,e) = e^{2e u} - (d_chi[e^{e u} sin chi])^2 >= 0
Pole margins excluded (smooth cap is automatic there; near-pole nodes suffer
catastrophic cancellation in floating point).

STATUS PER EPS:
  e < e1            REALIZABLE        (explicit revolution construction)
  e1 <= e, detM > 0 BLIND-UNREALIZABLE (construction dead; Beez-Killing uniqueness
                                       says NO other embedding; yet J = 2pi^2)
  detM_min <= 0     BRANCH-DEAD       (operator domain ends)
"""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sympy as sp
import numpy as np

ch = sp.Symbol('chi', real=True)
TPv = 2*np.pi**2
u  = sp.cos(ch)**2
du = sp.diff(u, ch)

Ph   = sp.exp(sp.Symbol('_e')*u)*sp.sin(ch)
dPh  = sp.diff(Ph, sp.Symbol('_e'))
# careful: dPh here is d/dchi at fixed eps -> define properly:
Ph_of = lambda ev: sp.exp(ev*u)*sp.sin(ch)
def s2_expr(ev):
    Phe = sp.exp(ev*u)*sp.sin(ch)
    return sp.expand(sp.exp(2*ev*u) - sp.diff(Phe, ch)**2)
S2 = sp.lambdify((ch, sp.Symbol('_e')), s2_expr(sp.Symbol('_e'))(ch) if False else s2_expr(sp.Symbol('_e')), 'numpy')
E_SYM = sp.Symbol('_e')
S2F = sp.lambdify((ch, E_SYM), s2_expr(E_SYM), 'numpy')

DELTA = 0.06                       # pole margin
xs_int = np.linspace(DELTA, np.pi-DELTA, 4001)

def int_floor(ev):
    v = S2F(xs_int, ev)
    k = int(np.argmin(v))
    return float(v[k]), float(xs_int[k])

def first_loss():
    lo, hi = 0.0, 0.5
    # ensure hi really violates
    while int_floor(hi)[0] > 0:
        hi *= 2
        if hi > 50: return None
    while hi-lo > 1e-4:
        mid = 0.5*(lo+hi)
        if int_floor(mid)[0] > 0: lo = mid
        else: hi = mid
    return 0.5*(lo+hi)

print(__doc__.split("STATUS")[0].strip()); print()
e1 = first_loss()
f_at_e1, chi_at_e1 = int_floor(e1)
print(f"[a] first interior feasibility loss:  e1 = {e1:.6f}")
print(f"    at e1: min s^2 = {f_at_e1:.3e}  at chi = {chi_at_e1:.4f}")

print("\n[b] dip geography (interior s^2 profiles)")
for ev in (0.5*e1, e1, 1.5*e1, 2.5*e1):
    v = S2F(xs_int, ev); k=int(np.argmin(v))
    print(f"    e={ev:6.3f}: min s^2 = {v[k]:12.4e} at chi = {xs_int[k]:.4f}"
          f"   (negative pts: {int((v<0).sum())})")

# ---- extended intrinsic scan: J and detM health ----
from ks_jlib import compile_metric, J, evaluate, chi, th
gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)
uu  = sp.cos(chi)**2
xc,wc = np.polynomial.legendre.leggauss(120); C=(xc+1)*np.pi/2
xt,wt = np.polynomial.legendre.leggauss(120); T=(xt+1)*np.pi/2
CC,TT=np.meshgrid(C,T,indexing='ij')

print("\n[c] extended status scan")
print(f"  {'eps':>6} {'J-2pi^2':>12} {'detM_min':>12} {'status'}")
for ev in np.arange(0.0, 3.01, 0.25):
    Cm = compile_metric(gam*sp.exp(2*float(ev)*uu))
    Ji,_ = J(Cm, 0.0, n=130)
    dm,_ = evaluate(Cm, CC, TT, 0.0)
    dmin = float(dm.min())
    if abs(ev)<1e-9 or ev < e1-1e-9: st="REALIZABLE"
    elif dmin > 0:                   st="BLIND-UNREALIZABLE"
    else:                            st="BRANCH-DEAD"
    print(f"  {ev:6.2f} {Ji-TPv:12.3e} {dmin:12.4e}  {st}", flush=True)
