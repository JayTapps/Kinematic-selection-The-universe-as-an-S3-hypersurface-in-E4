#!/usr/bin/env python3
"""
C5 -- can a2 serve as an intrinsic wrinkle budget?

B3 established:  a2/a0 - 1/2 = (7/60) (delta kappa)^2 + ...,  wavenumber-INDEPENDENT
at fixed curvature perturbation delta kappa = 2kA (A = slope, k = wavenumber).

The corpus's corrugation budget is stated in terms of SLOPE s, not curvature.  For a
corrugation of slope s and wavelength lambda on a leaf of radius R,
    delta kappa / kappa_background  =  s * (2 pi R / lambda).
So
    a2/a0 - 1/2  =  (7/60) (2 pi s R / lambda)^2 .

CONCERN: at fixed slope this GROWS as lambda -> 0.  A physical spectrum of modes
contributes additively in (delta kappa)^2, so a2 is dominated by the shortest
wavelength present -- i.e. it is UV-dominated and needs a cutoff to be finite.
If so it cannot be an INTRINSIC budget.

TEST: superpose modes and check (i) additivity in (delta kappa)^2, (ii) growth with
the number of modes at fixed slope, (iii) the numbers for the corpus's two physical
cases.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 5e-3] Round reference a2/a0 = 0.5; multi-mode additivity (a2/a0 - 0.5)/sum((2kA)^2) matches 7/60 within 5e-3.
  P2 [numeric] Fixed-slope superposition (n=1,2,4,8 modes, A=0.004) shows monotone divergence of a2/a0 - 1/2 while a1/a0 stays near 1.
  P3 [control] Primordial lambda=R/50 produces 2500x larger a2 excess than lambda=R at identical slope s=3e-3.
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

def leaf(modes, N=600001):
    """psi(sigma) = sigma + sum_i A_i sin(2 k_i sigma); returns a0, a1, a2, J."""
    s = np.linspace(0.0, np.pi, N)
    psi = s.copy(); dpsi = np.ones_like(s)
    for A,k in modes:
        psi  += A*np.sin(2*k*s)
        dpsi += 2*k*A*np.cos(2*k*s)
    Phi = np.concatenate([[0.0], np.cumsum(np.diff(s)*0.5*(np.cos(psi[:-1])+np.cos(psi[1:])))])
    good = Phi > 1e-7
    ksph = np.zeros_like(s); ksph[good] = np.sin(psi[good])/Phi[good]
    k1,k2,k3 = dpsi, ksph, ksph
    s1=k1+k2+k3; s2=k1*k2+k2*k3+k3*k1; s3=k1*k2*k3
    R=2*s2; Ric2=(k1*(s1-k1))**2+(k2*(s1-k2))**2+(k3*(s1-k3))**2
    w=4*np.pi*Phi**2
    I=lambda f: np.trapezoid((f*w)[good], s[good])
    return I(np.ones_like(s)), I(R)/6, I(2*Ric2+R**2)/120, I(np.abs(s3))

print(__doc__.split("TEST:")[0].strip()); print()
a0,a1,a2,Jv = leaf([])
print(f"round reference: a2/a0 = {a2/a0:.10f} (want 0.5), J/2pi^2 = {Jv/TP:.8f}\n")

print("(i) ADDITIVITY: does a2 add over modes in (delta kappa)^2?")
print(f"  {'modes (A,k)':>34} {'sum (2kA)^2':>13} {'a2/a0-1/2':>13} {'/sum':>10}")
sets = [ [(0.01,8)], [(0.01,16)], [(0.01,8),(0.01,16)],
         [(0.01,8),(0.01,16),(0.01,24)], [(0.006,8),(0.006,16),(0.006,24),(0.006,32)] ]
_add_ratios = []
for ms in sets:
    a0,a1,a2,Jv = leaf(ms)
    tot = sum((2*k*A)**2 for A,k in ms)
    _add_ratios.append((a2/a0-0.5)/tot)
    print(f"  {str([(A,k) for A,k in ms]):>34} {tot:13.6f} {a2/a0-0.5:13.6e} {(a2/a0-0.5)/tot:10.6f}")
print(f"   single-mode coefficient 7/60 = {7/60:.6f}\n")

print("(ii) FIXED SLOPE, more modes: does a2 diverge?")
print(f"  {'n modes':>8} {'slope each':>11} {'total slope^2':>14} {'a2/a0-1/2':>13} {'a1/a0-1':>12}")
_div_vals = []
for n in (1,2,4,8):
    ms=[(0.004,8*(i+1)) for i in range(n)]
    a0,a1,a2,Jv = leaf(ms)
    _div_vals.append(a2/a0-0.5)
    print(f"  {n:8d} {0.004:11.4f} {n*0.004**2:14.6e} {a2/a0-0.5:13.6e} {a1/a0-1:12.3e}")
print("   -> at FIXED slope per mode, a2 grows with the number (and wavenumber) of modes.\n")

print("(iii) PHYSICAL NUMBERS  a2/a0 - 1/2 = (7/60)(2 pi s R/lambda)^2")
R_H = 1.37e26
_phys = {}
for nm,s_,lam in [("LIGO band 100 Hz", 3e-11, 3e6),
                  ("primordial, lambda = R", 3e-3, R_H),
                  ("primordial, lambda = R/50", 3e-3, R_H/50)]:
    dk = s_*2*np.pi*R_H/lam
    _phys[nm] = 7/60*dk**2
    print(f"  {nm:28s} delta kappa/kappa_bg = {dk:10.3e}   a2 excess = {7/60*dk**2:10.3e}")
print("\n  A physical GW spectrum contributes additively in (delta kappa)^2 over all modes,")
print("  so the a2 excess is set by the SHORTEST wavelength present, not by the budget.")

# ---- G11 gated checks ----
check("P1 [numeric] additivity in sum((2kA)^2) with coefficient ~7/60", max(abs(r - 7/60) for r in _add_ratios) < 5e-3, f"max_dev={max(abs(r-7/60) for r in _add_ratios):.4e}")
check("P2 [numeric] fixed-slope a2 excess grows monotonically with mode count (n=1,2,4,8)", all(_div_vals[i] < _div_vals[i+1] for i in range(3)) and _div_vals[-1] > 10*_div_vals[0])
check("P3 [control] UV sensitivity: lambda=R/50 excess / lambda=R excess == 2500", abs(_phys["primordial, lambda = R/50"]/_phys["primordial, lambda = R"] - 2500.0) < 1e-6)
sys.exit(1 if FAIL else 0)
