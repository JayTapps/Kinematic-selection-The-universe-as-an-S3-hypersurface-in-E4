#!/usr/bin/env python3
"""
test_152a -- E^4 worldline path curvature under dilation family and forced stacking.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-6] Under forced concentric stacking W0 = -a(tau), interior path curvature kappa < 1e-6 and interior slip < 1e-6.
  P2 [control] Pole-pinned stacking W0 = 0 gives nonzero interior slip (> 0.9) and large exterior kappa (> 0.1).
  P3 [numeric] Forced stacking exterior worldlines have genuine nonzero curvature kappa > 1e-3.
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

from ks_pathlib import *   # model, kinematics, curvature, W_profile, GRID
import numpy as np

TAU = 5.0
H   = 0.01
aT  = a_of(TAU)
print(f"tau={TAU}, a(tau)={aT:.5f}, R0={R0:.4f}, M={M:.4f}\n")

def diagnostics(W0fun, label):
    R, W, Rd, Rdd, Wd, Wdd = kinematics(TAU, H, W0fun)
    kap, aperp, spd = curvature(Rd, Rdd, Wd, Wdd)
    _, _, wp0 = W_profile(TAU)
    out = []
    for frac in (0.4, 0.8, 1.1, 1.6, 2.0, 2.6, 3.4):
        i  = np.argmin(abs(GRID - frac*R0))
        Rp = Rprime(TAU, GRID[i]); wpi = wp0[i]
        A  = np.sqrt(Rp**2 + wpi**2)
        sl = abs(Rd[i]*Rp + Wd[i]*wpi)/A / (spd[i] + 1e-30)
        out.append((GRID[i], kap[i], sl, spd[i]))
    print(f"--- {label}")
    print("     Rstar     kappa       slip frac   speed|V|   region")
    for Rs, k, sl, sp in out:
        print(f"    {Rs:7.3f} {k:11.4e} {sl:10.5f} {sp:10.5f}   "
              f"{'interior' if Rs < R0 else 'exterior'}")
    return out

# the family W0 = c*a(tau): every member is a dilation, so every member straightens
print("[F] the dilation family  W0(tau) = c*a(tau)  -- kappa vs slip in the INTERIOR")
print("      c      interior kappa    interior slip frac")
for c in (0.0, -0.5, -1.0, -1.5, -2.0):
    _, _, Rd, Rdd, Wd, Wdd = kinematics(TAU, H, lambda t, c=c: c*a_of(t))
    kap, _, spd = curvature(Rd, Rdd, Wd, Wdd)
    _, _, wp0 = W_profile(TAU)
    i  = np.argmin(abs(GRID - 0.6*R0))
    Rp = Rprime(TAU, GRID[i]); wpi = wp0[i]
    sl = abs(Rd[i]*Rp + Wd[i]*wpi)/np.sqrt(Rp**2+wpi**2)/spd[i]
    print(f"    {c:+5.2f}   {kap[i]:13.4e}     {sl:.6f}")

print("\n[G] the FORCED (concentric, zero-slip) stacking  W0 = -a(tau)")
_out_forced = diagnostics(lambda t: -a_of(t), "W0 = -a(tau)")

print("\n[H] for contrast, the pole-pinned stacking of the first run")
_out_pinned = diagnostics(lambda t: 0.0, "W0 = 0")

# how big is the stacking's own acceleration?
add = (-a_of(TAU-2*H) + 16*a_of(TAU-H) - 30*aT + 16*a_of(TAU+H) - a_of(TAU+2*H))/(12*H*H)
print(f"\n[I] a_ddot(tau) = {add:+.5f}   so the forced stacking carries W0ddot = {-add:+.5f}")
print("    compare the straightening W0ddot the exterior labels wanted: ~ -0.0002 to -0.0005")

# ---- G11 gated checks ----
_int_f = [r for r in _out_forced if r[0] < R0]
_ext_f = [r for r in _out_forced if r[0] >= R0]
_int_p = [r for r in _out_pinned if r[0] < R0]
_ext_p = [r for r in _out_pinned if r[0] >= R0]
check("P1 [numeric] forced stacking W0=-a(tau): interior kappa < 1e-6 and slip < 1e-6", max(r[1] for r in _int_f) < 1e-6 and max(r[2] for r in _int_f) < 1e-6)
check("P2 [control] pole-pinned W0=0 has large interior slip (>0.9) and large exterior kappa (>0.1)", min(r[2] for r in _int_p) > 0.9 and max(r[1] for r in _ext_p) > 0.1)
check("P3 [numeric] forced stacking leaves nonzero exterior curvature (>1e-3)", max(r[1] for r in _ext_f) > 1e-3)
sys.exit(1 if FAIL else 0)
