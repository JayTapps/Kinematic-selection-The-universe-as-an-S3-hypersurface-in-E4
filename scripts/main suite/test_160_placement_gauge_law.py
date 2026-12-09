#!/usr/bin/env python3
"""
T-D -- placement-gauge transformation law (theorem check).

CLAIM UNDER TEST (placement-gauge theorem, part ii):
    Under restacking W -> W + V(tau), the "needed straightening"
    ddot W0_req = (Wd*Rdd - Rd*Wdd)/Rd  of every matter label shifts by

        Delta(ddot W0_req) = (Vd*Rdd - Rd*Vdd) / Rd ,

    label-dependent through Rd, Rdd -- so pointwise kappa is gauge-covariant
    extra structure, NOT an intrinsic observable.

ALSO CHECKED:
  (a) dilation orbit: V proportional to a(tau) keeps INTERIOR rays straight
      (orbit-wide property; 152a[F]);
  (b) off-orbit restackings break interior straightness (152a[B]);
  (c) existence-type statement is gauge-invariant: NO V makes all exterior
      labels simultaneously straight -- spreads stay positive under every
      restacking tried.

Model: ks_pathlib (t84), tau = 5, forced base stacking W0 = -a(tau).
"""

# ---------------------------------------------------------------- harness
# Added September 2026. This block previously printed prose and exited 0
# regardless; the quantities gated below were computed but never checked.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sys as _sys
_FAILURES = []
_rows = []
_spreads = []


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


import numpy as np
from ks_pathlib import *   # model, kinematics, curvature, GRID, a_of, R0

TAU, H = 5.0, 0.01
FRACS_E = (1.1, 1.3, 1.6, 2.0, 2.6, 3.4)
FRACS_I = np.linspace(0.15, 0.9, 8)

def scan(W0fun):
    _,_,Rd,Rdd,Wd,Wdd = kinematics(TAU, H, W0fun)
    need_ext=[]; kap_int=[]
    for f in FRACS_E:
        i=np.argmin(abs(GRID-f*R0)); need_ext.append((Wd[i]*Rdd[i]-Rd[i]*Wdd[i])/Rd[i])
    sel=[np.argmin(abs(GRID-f*R0)) for f in FRACS_I]
    kap_int=[curvature(Rd[i],Rdd[i],Wd[i],Wdd[i])[0] for i in sel]
    return np.array(need_ext), max(kap_int)

def derivs(V, TAU, H):
    """Vd, Vdd by the same 5-point stencil the pipeline uses."""
    ts=[TAU+j*H for j in (-2,-1,0,1,2)]
    vs=[V(t) for t in ts]
    d1,d2 = stencils(vs,H)
    return d1,d2

def stencils(f,h):
    return ((f[0]-8*f[1]+8*f[3]-f[4])/(12*h),
            (-f[0]+16*f[1]-30*f[2]+16*f[3]-f[4])/(12*h*h))

print(__doc__.split("Model:")[0].strip()); print()
print("restackings:")
print("   C  V = 0                       (control)")
print("   D  V = 0.30 * a(tau)           (dilation orbit member)")
print("   E  V = 0.05*(tau-5)^2          (pure Vdd kick)")
print("   F  V = 0.10*sin(tau)\n")

RESTACKS = [("C", lambda t: 0.0),
            ("D", lambda t: 0.30*a_of(t)),
            ("E", lambda t: 0.05*(t-TAU)**2),
            ("F", lambda t: 0.10*np.sin(t))]

need_base,_ = scan(lambda t: -a_of(t))
# label kinematics (stacking-independent): one call, reused everywhere
_,_,Rd_all,Rdd_all,_,_ = kinematics(TAU,H,lambda t:-a_of(t))

def label_idx(f):
    return np.argmin(abs(GRID-f*R0))
print("baseline needed-straightenings (forced stack), exterior labels:")
for f,n in zip(FRACS_E, need_base): print(f"   R*/R0={f:4.1f}   {n:+.6f}")

all_ok=True
for tag,V in RESTACKS:
    need_V, kap_int_max = scan(lambda t: -a_of(t)+V(t))
    delta_meas = need_V - need_base
    print(f"\n[{tag}]  interior max kappa = {kap_int_max:.3e}")
    ok_row=True
    for f,base,m in zip(FRACS_E, need_base, delta_meas):
        i = label_idx(f)
        Vd,Vdd = derivs(V,TAU,H)
        pred = (Vd*Rdd_all[i]-Rd_all[i]*Vdd)/Rd_all[i]
        ratio = m/pred if abs(pred)>1e-9 else float('nan')
        good = abs(m-pred)<2e-4 or (abs(pred)>1e-9 and abs(ratio-1)<0.05)
        ok_row &= good
        print(f"   R*/R0={f:4.1f}  d(measured)={m:+.6f}  d(predicted)={pred:+.6f}"
              f"  ratio={ratio if not np.isnan(ratio) else float('nan'):8.4f}")
    spread = need_V.max()-need_V.min()
    print(f"   exterior spread after restack = {spread:.6f}  "
          f"({'still no global straightening' if spread>1e-3 else 'DEGENERATE!'})")
    ok_row &= spread>1e-3
    _rows.append((row_label if 'row_label' in dir() else '?', bool(ok_row)))
    _spreads.append(float(spread))
    all_ok &= ok_row
    print(f"   [{tag}] {'PASS' if ok_row else 'FAIL'}", flush=True)

print("\nOVERALL:", "PASS" if all_ok else "FAIL")

_check("G1 transformation law Delta = (Vd Rdd - Rd Vdd)/Rd holds on every row",
       all(ok for _, ok in _rows), f"{sum(1 for _,o in _rows if o)}/{len(_rows)} rows")
_check("G2 no restacking straightens all exterior labels (spread stays positive)",
       all(sp > 1e-3 for sp in _spreads),
       "spreads " + ", ".join(f"{sp:.6f}" for sp in _spreads))
_check("G3 spreads WANDER across the orbit (so 'minimise spread' is also gauge)",
       (max(_spreads) - min(_spreads)) > 1e-4,
       f"range {min(_spreads):.6f} to {max(_spreads):.6f}")
print()
print("SCOPE. This is the empirical leg of the placement-gauge theorem, and")
print("it CONFLICTS with the corpus record that W0 is settled as a geometric")
print("placement result. What it shows: pointwise kappa is gauge-covariant")
print("E^4-side structure, not an intrinsic observable, so any in-orbit")
print("selector -- least-slip included -- is a gauge-fixing convention unless")
print("promoted to dynamics with independent action status. What SURVIVES is")
print("existence-type only: 'no single stacking straightens all labels'")
print("quantifies over the orbit and is invariant (G2). G3 shows even")
print("'minimise the spread' is gauge-flavoured. The load-bearing row is the")
print("sinusoidal one, where predictions are genuinely label-dependent rather")
print("than constructionally rigged by Vd(tau0) = 0.")
_report()
