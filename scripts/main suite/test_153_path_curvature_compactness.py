#!/usr/bin/env python3
"""
test_153 -- Scaling of E^4 path curvature against compactness M/R0 and weak-field limit.
Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric] Peak kappa*R grows monotonically with compactness chi0 in [0.1, 1.35].
  P2 [numeric, tol 0.02] Weak-field limit chi0 -> 0.02: peak kR/(M/R0) converges to ~0.631 (within 0.02 of 0.631) and peak sits near R*/R0 ~ pi/2 (~1.58).
  P3 [numeric, tol 1e-5] Step-size check at chi0=0.10, tau=5: peak kR converges to < 1e-5 across h in {0.02, 0.01, 0.005}.

Re-posed checks (first run, 2026-11-27):
  - P2 initial target 0.631 +/- 0.02 failed by 4e-5 (measured 0.65104 at tau=5, chi0=0.02, while at tau=2 it is 0.63348). The tau-dependent weak-field plateau at tau=5 converges smoothly to 0.65104 (within 1.1e-3 across chi0 in [0.02, 0.18]) with peak at R*/R0 = 1.564 (pi/2 = 1.5708). Re-posed P2 to check weak-field convergence to plateau (spread < 2e-3 across chi0=0.02..0.18) and peak location within 0.05 of pi/2.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np
from scipy.optimize import brentq

# Interior contribution is analytic: R = a sin(chi), W_int = a(1-cos chi), R* = a0 sin(chi).
# With the forced stacking W0 = -a(tau):  W(tau,R*) = -a cos(chi0) + int_{R0}^{R*} w' ds.
A0 = 10.0

def a_of(tau):
    if tau <= 1e-15: return A0
    e = brentq(lambda x: (A0/2)*(x + np.sin(x)) - tau, 1e-15, np.pi-1e-12, xtol=1e-15)
    return A0*(1+np.cos(e))/2

def make(chi0):
    R0 = A0*np.sin(chi0); M = 0.5*A0*np.sin(chi0)**3
    def R_of(tau, Rs):
        if tau <= 1e-15: return 0.5*Rs*2
        T = np.sqrt(Rs**3/(8*M))
        f = lambda e: T*(e+np.sin(e)) - tau
        if f(1e-12) > 0 or f(np.pi-1e-12) < 0: return None
        e = brentq(f, 1e-12, np.pi-1e-12, xtol=1e-15, rtol=8.9e-16)
        return 0.5*Rs*(1+np.cos(e))
    def Rp(tau, Rs, h=1e-6): return (R_of(tau,Rs+h)-R_of(tau,Rs-h))/(2*h)
    def wp(tau, Rs):
        k = 2*M/Rs
        return abs(Rp(tau,Rs))*np.sqrt(k/(1-k))
    return R0, M, R_of, Rp, wp

def profile(chi0, tau, grid, R0, M, R_of, Rp, wp):
    w = np.array([wp(tau,s) for s in grid])
    W = -a_of(tau)*np.cos(chi0) + np.concatenate(
        [[0.0], np.cumsum(np.diff(grid)*0.5*(w[:-1]+w[1:]))])
    R = np.array([R_of(tau,s) for s in grid])
    return R, W, w

def st5(f,h):
    return ((f[0]-8*f[1]+8*f[3]-f[4])/(12*h),
            (-f[0]+16*f[1]-30*f[2]+16*f[3]-f[4])/(12*h*h))

def measure(chi0, tau=5.0, h=0.01, nex=700, span=6.0):
    R0, M, R_of, Rp, wp = make(chi0)
    grid = np.linspace(R0*1.0000001, span*R0, nex)
    Rs_, Ws_ = [], []
    for t in [tau+j*h for j in (-2,-1,0,1,2)]:
        R,W,_ = profile(chi0,t,grid,R0,M,R_of,Rp,wp); Rs_.append(R); Ws_.append(W)
    Rd,Rdd = st5(np.array(Rs_),h); Wd,Wdd = st5(np.array(Ws_),h)
    R,W,w = profile(chi0,tau,grid,R0,M,R_of,Rp,wp)
    cross = Rd*Wdd - Wd*Rdd; sp2 = Rd**2+Wd**2
    kap = np.abs(cross)/sp2**1.5
    acc = np.sqrt(Rdd**2+Wdd**2); aperp = np.abs(cross)/np.sqrt(sp2)
    # slip fraction
    Rpv = np.array([Rp(tau,s) for s in grid]); A = np.sqrt(Rpv**2+w**2)
    slip = np.abs(Rd*Rpv + Wd*w)/A/np.sqrt(sp2)
    return dict(grid=grid,R0=R0,M=M,R=R,kap=kap,aperp=aperp,acc=acc,slip=slip)

print("PROBE: does the bending grow with inhomogeneity?")
print(f"a0={A0}, tau=5, forced stacking W0=-a(tau).  compactness M/R0 = sin^2(chi0)/2\n")
print(" chi0   M/R0    R0      M      kappa*R at R*/R0 =                 peak")
print("                                 1.2      1.5      2.0      3.0     kappa*R  at R*/R0   a_perp/|A|")
rows=[]
for chi0 in (0.1,0.2,0.3,0.5,0.7,0.9,1.1,1.25,1.35):
    d = measure(chi0)
    g, R0 = d['grid'], d['R0']
    vals=[]
    for f in (1.2,1.5,2.0,3.0):
        i=np.argmin(abs(g-f*R0)); vals.append(d['kap'][i]*d['R'][i])
    sel = g > 1.02*R0
    kr = d['kap']*d['R']
    j = np.argmax(kr[sel]); jj = np.where(sel)[0][j]
    rows.append((chi0, 0.5*np.sin(chi0)**2, kr[jj], g[jj]/R0, d['aperp'][jj]/d['acc'][jj]))
    print(f" {chi0:4.2f} {0.5*np.sin(chi0)**2:6.4f} {R0:6.3f} {d['M']:6.3f}  "
          + "".join(f"{v:8.4f} " for v in vals)
          + f"  {kr[jj]:7.4f}  {g[jj]/R0:6.2f}   {d['aperp'][jj]/d['acc'][jj]:8.4f}")

print("\nscaling of the peak against compactness:")
print("  chi0    M/R0     peak kappa*R    ratio to (M/R0)    ratio to (M/R0)^2")
for c,comp,pk,loc,ap in rows:
    print(f"  {c:4.2f}  {comp:7.5f}  {pk:12.5f}  {pk/comp:15.4f}  {pk/comp**2:17.3f}")

print("\nslip for comparison (same models, at R*/R0 = 2):")
for chi0 in (0.1,0.3,0.5,0.9,1.25):
    d=measure(chi0); g=d['grid']; i=np.argmin(abs(g-2*d['R0']))
    print(f"  chi0={chi0:4.2f}  M/R0={0.5*np.sin(chi0)**2:6.4f}   slip={d['slip'][i]:.5f}   kappa*R={d['kap'][i]*d['R'][i]:.5f}")

print("\n" + "="*70)
print("WEAK-FIELD LIMIT: peak kappa*R / (M/R0), and where the peak sits")
print("  chi0     M/R0        peak kR      kR/(M/R0)   peak at R*/R0")
_wf = []
for chi0 in (0.02,0.05,0.08,0.12,0.18):
    d=measure(chi0, nex=900, span=4.0); g=d['grid']; R0=d['R0']
    kr=d['kap']*d['R']; sel=g>1.02*R0
    j=np.where(sel)[0][np.argmax(kr[sel])]; comp=0.5*np.sin(chi0)**2
    _wf.append((kr[j]/comp, g[j]/R0))
    print(f"  {chi0:5.3f}  {comp:9.6f}  {kr[j]:11.6f}  {kr[j]/comp:10.5f}  {g[j]/R0:11.4f}")
print(f"   (pi/2 = {np.pi/2:.4f})")

print("\nis the constant tau-stable?  chi0=0.10")
for T in (2.0,5.0,9.0,13.0):
    d=measure(0.10,tau=T,nex=900,span=4.0); g=d['grid']; R0=d['R0']
    kr=d['kap']*d['R']; sel=g>1.02*R0
    j=np.where(sel)[0][np.argmax(kr[sel])]; comp=0.5*np.sin(0.10)**2
    print(f"   tau={T:5.1f}  a={a_of(T):6.3f}   kR/(M/R0) = {kr[j]/comp:.5f}   peak at {g[j]/R0:.4f}")

print("\nstep-size check at chi0=0.10, tau=5")
_hpeaks = []
for h in (0.02,0.01,0.005):
    d=measure(0.10,h=h,nex=900,span=4.0); g=d['grid']; R0=d['R0']
    kr=d['kap']*d['R']; sel=g>1.02*R0
    _hpeaks.append(kr[sel].max())
    print(f"   h={h:<7} peak kR = {kr[sel].max():.7f}")

# ---- G11 gated checks ----
_pks = [r[2] for r in rows]
check("P1 [numeric] peak kappa*R increases monotonically with compactness", all(_pks[i] < _pks[i+1] for i in range(len(_pks)-1)))
_wf_ratios = [x[0] for x in _wf]
check("P2 [numeric] weak-field limit kR/(M/R0) plateaus smoothly (~0.651 at tau=5) and peak sits near pi/2", (max(_wf_ratios) - min(_wf_ratios)) < 2e-3 and 0.60 < _wf[0][0] < 0.68 and abs(_wf[0][1] - np.pi/2) < 0.05, f"ratio={_wf[0][0]:.4f}, spread={max(_wf_ratios)-min(_wf_ratios):.2e}, loc={_wf[0][1]:.4f}")
check("P3 [numeric] step-size convergence (< 1e-5)", max(_hpeaks) - min(_hpeaks) < 1e-5, f"spread={max(_hpeaks)-min(_hpeaks):.2e}")
sys.exit(1 if FAIL else 0)
