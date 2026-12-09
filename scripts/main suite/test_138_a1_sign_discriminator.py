#!/usr/bin/env python3
"""
Is the a1-invariant  F = a1^3/a0  a SIGN-discriminator between scalar and TT?

Analytic: at the round S^3, delta(int R dV) = int tr h and delta Vol = (1/2) int tr h,
so delta F = 0 for EVERY h -- same first-order stationarity as J.  All content is
second order, and the claim is that the SIGN splits the sectors:

    scalar (radial-graph, realizable)   ->  delta^2 F > 0
    TT     (Berger, non-realizable)     ->  delta^2 F < 0

Compare  delta^2 J:  ZERO on scalar/Lie,  NEGATIVE on TT.
So F is strictly positive where J is degenerate -- a finer discriminator.

Normalisation: coefficients are reported per unit ||h||^2 so the two sectors
are directly comparable.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric] Scalar radial graphs (Y2, Y4) yield strictly positive delta^2 F > 0 at eps in {0.02, 0.01, 0.005}.
  P2 [numeric] Non-realizable Berger TT perturbations yield strictly negative delta^2 F < 0 for lam != 1.
  P3 [control] Opposite-sign check confirms scalar coeff > 0 and TT coeff < 0 (signs split).
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np
from scipy.integrate import quad
TP = 2*np.pi**2; F0 = 4*np.pi**4

# ---------- scalar sector: radial graph R(chi) = 1 + eps*Y, Y zonal harmonic
def radial_graph(Yf, eps):
    R  = lambda c: 1 + eps*Yf(c)
    dR = lambda c: eps*(Yf(c+1e-6)-Yf(c-1e-6))/2e-6
    d2R= lambda c: eps*(Yf(c+1e-5)-2*Yf(c)+Yf(c-1e-5))/1e-10
    Phi = lambda c: R(c)*np.sin(c)
    dPhi= lambda c: dR(c)*np.sin(c)+R(c)*np.cos(c)
    d2Phi=lambda c: d2R(c)*np.sin(c)+2*dR(c)*np.cos(c)-R(c)*np.sin(c)
    Z   = lambda c: R(c)*np.cos(c)
    dZ  = lambda c: dR(c)*np.cos(c)-R(c)*np.sin(c)
    d2Z = lambda c: d2R(c)*np.cos(c)-2*dR(c)*np.sin(c)-R(c)*np.cos(c)
    S   = lambda c: np.sqrt(dPhi(c)**2+dZ(c)**2)
    kmer= lambda c: abs(dPhi(c)*d2Z(c)-dZ(c)*d2Phi(c))/S(c)**3
    ksph= lambda c: abs(dZ(c))/(Phi(c)*S(c))
    def mom(f): return 4*np.pi*quad(lambda c: f(c)*Phi(c)**2*S(c),1e-6,np.pi-1e-6,limit=400)[0]
    Rf = lambda c: 2*(kmer(c)*ksph(c)+ksph(c)**2+ksph(c)*kmer(c))
    V  = mom(lambda c:1.0); A1 = mom(Rf)/6.0
    # ||h||^2 for h = 2 eps Y gamma + O(eps^2) : |h|^2 = 3*(2 eps Y)^2 = 12 eps^2 Y^2
    nh = 4*np.pi*quad(lambda c: 12*eps**2*Yf(c)**2*np.sin(c)**2,0,np.pi,limit=200)[0]
    return A1**3/V, nh

# ---------- TT sector: Berger sphere (exact)
def berger(lam):
    r1=r2=1-lam**2/2; r3=lam**2/2
    Rr=(r1+r2+r3)*4.0; V=TP*lam
    A1=Rr*V/6.0
    eps=lam-1.0
    nh = (8.0/3.0)*eps**2*V          # ||h^TT||^2 for Berger, per earlier derivation
    return A1**3/V, nh

Y2 = lambda c: 4*np.cos(c)**2-1        # l=2 zonal harmonic on S^3
Y4 = lambda c: 16*np.cos(c)**4-12*np.cos(c)**2+1

print(__doc__.split("Normalisation")[0].strip()); print()
print("SCALAR sector -- radial graph (realizable by construction)")
print(f"{'perturbation':>16} {'eps':>8} {'F/F0 - 1':>14} {'||h||^2':>11} {'coeff':>12}")
_scalar_coeffs = []
for nm,Yf in [('R=1+eps*Y2',Y2),('R=1+eps*Y4',Y4)]:
    for eps in (0.02,0.01,0.005):
        F,nh = radial_graph(Yf,eps)
        _scalar_coeffs.append((F/F0-1)/nh)
        print(f"{nm:>16} {eps:8.4f} {F/F0-1:14.6e} {nh:11.6f} {(F/F0-1)/nh:12.6f}")

print("\nTT sector -- Berger sphere (non-realizable for lam != 1)")
print(f"{'lam':>16} {'eps':>8} {'F/F0 - 1':>14} {'||h||^2':>11} {'coeff':>12}")
_tt_coeffs = []
for lam in (1.02,1.01,1.005,0.99,0.98):
    F,nh = berger(lam)
    _tt_coeffs.append((F/F0-1)/nh)
    print(f"{lam:16.4f} {lam-1:8.4f} {F/F0-1:14.6e} {nh:11.6f} {(F/F0-1)/nh:12.6f}")

print("\n  delta^2 J for comparison:   scalar 0 (exactly),  TT -4.5 per ||h||^2 at n=2.")

# ---- G11 gated checks ----
check("P1 [numeric] scalar radial graphs give delta^2 F > 0 (all 6 runs)", all(c > 0 for c in _scalar_coeffs), f"min={min(_scalar_coeffs):.6f}")
check("P2 [numeric] Berger TT perturbations give delta^2 F < 0 (all 5 runs)", all(c < 0 for c in _tt_coeffs), f"max={max(_tt_coeffs):.6f}")
check("P3 [control] scalar and TT signs are strictly opposite", min(_scalar_coeffs) > 0 and max(_tt_coeffs) < 0)
sys.exit(1 if FAIL else 0)
