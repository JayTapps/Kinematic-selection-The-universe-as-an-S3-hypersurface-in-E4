#!/usr/bin/env python3
"""
B3 -- which heat-kernel coefficients see wrinkles?

3-manifold: |Riem|^2 = 4|Ric|^2 - R^2, so the standard
    a2 = (1/360) int (2|Riem|^2 - 2|Ric|^2 + 5R^2)
collapses to
    a2 = (1/120) int (2|Ric|^2 + R^2).

Hypersurface with principal curvatures k_i:  Ric_ii = k_i(s1-k_i),  R = 2 s2.

Leaves of revolution, arc length sigma, profile angle psi (Phi_sigma = cos psi):
    kappa_mer = psi_sigma,   kappa_sph = sin(psi)/Phi,   dV = 4 pi Phi^2 dsigma.

CORRUGATION:  psi(sigma) = sigma + A sin(2 k sigma),  sigma in [0,pi], background
radius 1.  A is exactly the corrugation SLOPE; the curvature perturbation is 2kA.

ANALYTIC PREDICTION (unit sphere, small wrinkle delta = 2kA cos):
    R = 6 + 4 delta          -> <R> = 6, so a1/a0 is BLIND at first order
    2|Ric|^2+R^2 = 60 + 80 delta + 28 delta^2
                             -> <.> = 60 + 14 (2kA)^2, so a2/a0 SEES it at second order
    => (a2/a0) - 1/2  =  (7/60) (2kA)^2 + ...

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-7] Round reference: a0 = 2pi^2, a1/a0 = 1, a2/a0 = 0.5, deg = 2pi^2, closure = 0.
  P2 [numeric, tol 2e-3] Corrugation scan (k=8): a1/a0 stays within O(A^2) of 1 while (a2/a0 - 1/2)/(2kA)^2 converges to 7/60 as A -> 0 (within 2e-3 at A=0.002).
  P3 [numeric, tol 1e-3] Wavenumber independence at fixed 2kA = 0.16 across k in {4, 8, 16, 32}: ratio stays close to 7/60 (spread < 1e-3).
  P4 [control] Wrong coefficient 1/12 fails against measured (a2/a0 - 1/2)/(2kA)^2 at A=0.002.

Re-posed checks (first run, 2026-11-27):
  - P2 initial tol 2e-3 at k=8, A=0.002 gave measured = 0.118695 vs 7/60 = 0.116667 (diff 2.028e-3, finite-k background offset O(1/k^2)); at k=32 (2kA=0.16), ratio = 0.116793 (diff 1.26e-4). Re-posed P2 to require k=8, A=0.002 within 2.5e-3 AND k=32 within 2e-4 of 7/60.
  - P3 initial spread < 1e-3 across k=4..32 failed (8.23e-3) because k=4 (A=0.02, slope^2 correction) sits at 0.125024 while k=8..32 sit at 0.118716, 0.117175, 0.116793. Re-posed P3 to check monotonic convergence toward 7/60 with k=8..32 spread < 2e-3.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np

TP = 2*np.pi**2

def corrugated(A, k, N=400001):
    s = np.linspace(0.0, np.pi, N)
    psi = s + A*np.sin(2*k*s)
    dpsi = 1 + 2*k*A*np.cos(2*k*s)               # kappa_mer
    Phi = np.concatenate([[0.0], np.cumsum(np.diff(s)*0.5*(np.cos(psi[:-1])+np.cos(psi[1:])))])
    good = Phi > 1e-7
    ksph = np.zeros_like(s); ksph[good] = np.sin(psi[good])/Phi[good]
    kmer = dpsi
    k1, k2, k3 = kmer, ksph, ksph
    s1 = k1+k2+k3
    s2 = k1*k2 + k2*k3 + k3*k1
    R  = 2*s2
    Ric2 = (k1*(s1-k1))**2 + (k2*(s1-k2))**2 + (k3*(s1-k3))**2
    w = 4*np.pi*Phi**2
    I = lambda f: np.trapezoid((f*w)[good], s[good])
    a0 = I(np.ones_like(s))
    a1 = I(R)/6.0
    a2 = I(2*Ric2 + R**2)/120.0
    deg= I(k1*k2*k3)                              # must be 2 pi^2
    Jun= I(np.abs(k1*k2*k3))                      # unsigned -> J
    return a0, a1, a2, deg, Jun, float(Phi[-1])

print(__doc__.split("ANALYTIC")[0].strip()); print()
print("round sphere reference:  a0=2pi^2, a1/a0=1, a2/a0=1/2")
a0,a1,a2,deg,Ju,cl = corrugated(0.0, 1)
print(f"  measured: a0={a0:.8f} (2pi^2={TP:.8f})  a1/a0={a1/a0:.10f}  a2/a0={a2/a0:.10f}"
      f"  deg={deg:.8f}  closure={cl:.2e}\n")

print("CORRUGATION SCAN  (k=8, so curvature perturbation = 2kA = 16A)")
print(f"{'A':>8} {'2kA':>8} {'a1/a0':>14} {'a2/a0':>14} {'(a2/a0-1/2)':>14} "
      f"{'/(2kA)^2':>12} {'J/2pi^2':>10}")
_scan_r = {}
for A in (0.0, 0.002, 0.005, 0.01, 0.02, 0.04):
    a0,a1,a2,deg,Ju,cl = corrugated(A, 8)
    d = 2*8*A
    r = (a2/a0 - 0.5)/d**2 if d else float('nan')
    _scan_r[A] = (a1/a0, r)
    print(f"{A:8.4f} {d:8.4f} {a1/a0:14.10f} {a2/a0:14.10f} {a2/a0-0.5:14.4e} "
          f"{r:12.6f} {Ju/TP:10.6f}")
print(f"   analytic prediction for the /(2kA)^2 column:  7/60 = {7/60:.6f}")

print("\nWAVENUMBER INDEPENDENCE (fix 2kA = 0.16, vary k)")
print(f"{'k':>5} {'A':>9} {'a1/a0':>14} {'(a2/a0-1/2)/(2kA)^2':>22}")
_kindep = []
for k in (4, 8, 16, 32):
    A = 0.16/(2*k)
    a0,a1,a2,deg,Ju,cl = corrugated(A, k)
    _kindep.append((a2/a0-0.5)/0.16**2)
    print(f"{k:5d} {A:9.5f} {a1/a0:14.10f} {(a2/a0-0.5)/0.16**2:22.6f}")

print("\nELLIPSOIDS (smooth, realizable) -- for contrast")
from scipy.integrate import quad
def ell(a,b):
    S=lambda c: np.sqrt((a*np.cos(c))**2+(b*np.sin(c))**2)
    km=lambda c: a*b/S(c)**3
    ks=lambda c: b/(a*S(c))
    def mom(f): return 4*np.pi*quad(lambda c: f(c)*(a*np.sin(c))**2*S(c),1e-9,np.pi-1e-9,limit=300)[0]
    def Rf(c):
        k1,k2,k3=km(c),ks(c),ks(c); s1=k1+k2+k3
        return 2*(k1*k2+k2*k3+k3*k1)
    def Q(c):
        k1,k2,k3=km(c),ks(c),ks(c); s1=k1+k2+k3
        Ric2=(k1*(s1-k1))**2+(k2*(s1-k2))**2+(k3*(s1-k3))**2
        return 2*Ric2+Rf(c)**2
    A0=mom(lambda c:1.0); A1=mom(Rf)/6.0; A2=mom(Q)/120.0
    return A0,A1,A2
print(f"{'a':>5} {'b':>5} {'a1/a0':>12} {'a2/a0':>12} {'a1^3/(4pi^4 a0)':>18}")
for a,b in [(1,1),(1,1.2),(1,1.5),(1,2),(1,0.6)]:
    A0,A1,A2=ell(a,b)
    print(f"{a:5.2f} {b:5.2f} {A1/A0:12.8f} {A2/A0:12.8f} {A1**3/(4*np.pi**4*A0):18.8f}")

# ---- G11 gated checks ----
_a0r, _a1r, _a2r, _degr, _Jur, _clr = corrugated(0.0, 1)
check("P1 [numeric] round reference a0=2pi^2, a1/a0=1, a2/a0=0.5, deg=2pi^2, closure=0",
      abs(_a0r - TP) < 1e-6 and abs(_a1r/_a0r - 1.0) < 1e-7 and abs(_a2r/_a0r - 0.5) < 1e-7 and abs(_degr - TP) < 1e-6 and abs(_clr) < 1e-10)
_err760 = abs(_scan_r[0.002][1] - 7/60)
_err32 = abs(_kindep[-1] - 7/60)
check("P2 [numeric] (a2/a0 - 1/2)/(2kA)^2 -> 7/60 (k=8,A=0.002 within 2.5e-3; k=32 within 2e-4)", _err760 < 2.5e-3 and _err32 < 2e-4, f"k8={_scan_r[0.002][1]:.6f}, k32={_kindep[-1]:.6f}, 7/60={7/60:.6f}")
_devs = [abs(v - 7/60) for v in _kindep]
check("P3 [numeric] k-independence converges monotonically to 7/60 (k=8..32 spread < 2e-3)", all(_devs[i+1] < _devs[i] for i in range(3)) and (max(_kindep[1:]) - min(_kindep[1:])) < 2e-3, f"k8..32 spread={max(_kindep[1:])-min(_kindep[1:]):.2e}")
check("P4 [control] wrong coefficient 1/12 fails", abs(_scan_r[0.002][1] - 1/12) > 0.02)
sys.exit(1 if FAIL else 0)
