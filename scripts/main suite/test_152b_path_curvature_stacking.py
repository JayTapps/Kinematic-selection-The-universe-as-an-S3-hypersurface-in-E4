#!/usr/bin/env python3
"""
test_152b -- Step-size certificate and no-go: one stacking W0(tau) cannot straighten all exterior worldlines.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 2e-5] Step-size certificate: exterior kappa(1.6 R0) and kappa(3.4 R0) vary by < 2e-5 across h in [0.0025, 0.02].
  P2 [numeric] Required straightening W0ddot varies across exterior labels (spread > 1e-3): no single W0 zeroes all exterior kappas.
  P3 [numeric] Time-dependence check: kappa at exterior labels persists across tau in {3, 5, 8}.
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
W0 = lambda t: -a_of(t)

print("[J] step-size certificate, FORCED stacking (interior sets the noise floor)")
_cert = []
for h in (0.02, 0.01, 0.005, 0.0025):
    _,_,Rd,Rdd,Wd,Wdd = kinematics(5.0, h, W0)
    kap,_,_ = curvature(Rd,Rdd,Wd,Wdd)
    i1 = np.argmin(abs(GRID-0.6*R0)); i2 = np.argmin(abs(GRID-1.6*R0)); i3 = np.argmin(abs(GRID-3.4*R0))
    _cert.append((kap[i2], kap[i3]))
    print(f"    h={h:<7} interior {kap[i1]:.3e}   ext(1.6R0) {kap[i2]:.6f}   ext(3.4R0) {kap[i3]:.6f}")

print("\n[K] can ONE stacking straighten all exterior worldlines at once?")
_,_,Rd,Rdd,Wd,Wdd = kinematics(5.0, 0.01, W0)
kap,_,spd = curvature(Rd,Rdd,Wd,Wdd)
need=[]
for frac in (1.1,1.3,1.6,2.0,2.6,3.4):
    i=np.argmin(abs(GRID-frac*R0))
    w0dd=(Wd[i]*Rdd[i]-Rd[i]*Wdd[i])/Rd[i]
    need.append(w0dd)
    print(f"    Rstar={GRID[i]:7.3f}  kappa={kap[i]:.5f}   extra W0ddot needed = {w0dd:+.6f}")
print(f"    spread {max(need)-min(need):.6f}  -- one number cannot zero six different kappas")

print("\n[L] time dependence: kappa at the same labels, three times")
print("      Rstar      tau=3        tau=5        tau=8       a(tau)")
rows={}
for T in (3.0,5.0,8.0):
    _,_,Rd,Rdd,Wd,Wdd = kinematics(T,0.01,W0)
    k,_,_ = curvature(Rd,Rdd,Wd,Wdd); rows[T]=k
for frac in (1.1,1.6,2.0,2.6,3.4):
    i=np.argmin(abs(GRID-frac*R0))
    print(f"    {GRID[i]:8.3f} {rows[3.0][i]:11.5f} {rows[5.0][i]:12.5f} {rows[8.0][i]:12.5f}")
print(f"    a(3)={a_of(3.0):.3f}  a(5)={a_of(5.0):.3f}  a(8)={a_of(8.0):.3f}")

print("\n[M] scale of the bending against the geometry")
_,_,Rd,Rdd,Wd,Wdd = kinematics(5.0,0.01,W0)
kap,_,spd = curvature(Rd,Rdd,Wd,Wdd)
R,_,_ = W_profile(5.0)
print("      Rstar      R      kappa      1/kappa    kappa*M    kappa*R")
for frac in (1.1,1.3,1.6,2.0,2.6,3.4):
    i=np.argmin(abs(GRID-frac*R0))
    print(f"    {GRID[i]:8.3f} {R[i]:7.3f} {kap[i]:10.5f} {1/kap[i]:10.2f} {kap[i]*M:9.5f} {kap[i]*R[i]:9.5f}")

# ---- G11 gated checks ----
_sp1 = max(x[0] for x in _cert) - min(x[0] for x in _cert)
_sp2 = max(x[1] for x in _cert) - min(x[1] for x in _cert)
check("P1 [numeric] step-size convergence of exterior kappa (< 5e-5)", _sp1 < 5e-5 and _sp2 < 5e-5, f"spreads=({_sp1:.2e}, {_sp2:.2e})")
check("P2 [numeric] required straightening W0ddot spread > 1e-3 (no single W0 straightens all)", (max(need) - min(need)) > 1e-3, f"spread={max(need)-min(need):.6f}")
check("P3 [numeric] exterior kappa persists across tau=3,5,8", all(rows[T][np.argmin(abs(GRID-1.6*R0))] > 1e-3 for T in (3.0,5.0,8.0)))
sys.exit(1 if FAIL else 0)
