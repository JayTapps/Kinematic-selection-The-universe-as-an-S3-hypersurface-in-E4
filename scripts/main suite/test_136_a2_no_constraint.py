#!/usr/bin/env python3
"""
B4 -- does a2 add embedding information beyond the (a0,a1) constraint?

TWO IDENTITIES / INEQUALITIES UNDER TEST

(I)  Algebraic simplification of the a2 integrand for a hypersurface:
        2|Ric|^2 + R^2  =  8 s2^2 - 4 s1 s3
     so a2 = (1/30) int (2 s2^2 - s1 s3) dV.  Note s1 s3 is degree 4 = even,
     hence intrinsic (Labbi), consistent with a2 being spectral.

(II) A GENERAL Riemannian bound (no embedding needed):
        |Ric|^2 >= R^2/3  (equality iff Einstein)  and  int R^2 >= (int R)^2/Vol
        =>  a2 >= a1^2 / (2 a0),  equality iff constant curvature (=> round).

     Compare with the EMBEDDING bound from B1:
        a1^3 >= 4 pi^4 a0,  equality iff round, valid only for realizable convex.

QUESTION: do realizable and non-realizable separate in the a2 invariant, or is
(II) satisfied by both -- i.e. does a2 add nothing beyond B1?

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] 2|Ric|^2 + R^2 == 8 s2^2 - 4 s1 s3 identically, and evaluates to 60 on unit sphere (k=1,1,1).
  P2 [numeric, tol 1e-9] Ellipsoids satisfy alt-form agreement, a1^3/(4pi^4 a0) >= 1, and a2 a0 / a1^2 >= 0.5 (with equality at a=b=1).
  P3 [numeric] Non-realizable Berger spheres violate the B1 embedding bound a1^3/(4pi^4 a0) < 1 (for lam != 1) yet still satisfy a2 a0/a1^2 >= 0.5.
  P4 [control] Berger sphere at lam=0.8 violates B1 embedding bound (< 1).
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np, sympy as sp
from scipy.integrate import quad
TP = 2*np.pi**2

# ---------- (I) verify the algebraic identity symbolically
k1,k2,k3 = sp.symbols('k1 k2 k3')
s1 = k1+k2+k3; s2 = k1*k2+k2*k3+k3*k1; s3 = k1*k2*k3
R  = 2*s2
Ric = [k1*(s1-k1), k2*(s1-k2), k3*(s1-k3)]
lhs = sp.expand(2*sum(r**2 for r in Ric) + R**2)
rhs = sp.expand(8*s2**2 - 4*s1*s3)
print("(I)  2|Ric|^2 + R^2 - (8 s2^2 - 4 s1 s3) =", sp.simplify(lhs-rhs))
print("     round sphere check (k=1,1,1):", lhs.subs({k1:1,k2:1,k3:1}), "(want 60)\n")

# ---------- ellipsoids (realizable convex)
def ell(a,b):
    S=lambda c: np.sqrt((a*np.cos(c))**2+(b*np.sin(c))**2)
    km=lambda c: a*b/S(c)**3
    ks=lambda c: b/(a*S(c))
    def mom(f): return 4*np.pi*quad(lambda c: f(c)*(a*np.sin(c))**2*S(c),1e-9,np.pi-1e-9,limit=400)[0]
    def K(c): return km(c),ks(c),ks(c)
    def Rf(c):
        x,y,z=K(c); return 2*(x*y+y*z+z*x)
    def Q(c):
        x,y,z=K(c); s=x+y+z
        return 2*((x*(s-x))**2+(y*(s-y))**2+(z*(s-z))**2)+Rf(c)**2
    def Qalt(c):
        x,y,z=K(c); s=x+y+z; e2=x*y+y*z+z*x; e3=x*y*z
        return 8*e2**2-4*s*e3
    return mom(lambda c:1.0), mom(Rf)/6.0, mom(Q)/120.0, mom(Qalt)/120.0

# ---------- Berger (homogeneous, non-realizable for lam != 1)
def berger(lam):
    r1=r2=1-lam**2/2; r3=lam**2/2                      # Ricci eigenvalues, radius-2 normalisation
    Rr=(r1+r2+r3)*4.0                                   # rescale to unit radius
    Ric2=(r1**2+r2**2+r3**2)*16.0
    V=TP*lam
    return V, Rr*V/6.0, (2*Ric2+Rr**2)*V/120.0, 1-3*lam**2/4

print("REALIZABLE CONVEX (ellipsoids)")
print(f"{'a':>5} {'b':>5} {'a1^3/(4pi^4 a0)':>17} {'a2 a0/a1^2':>12} {'a2 alt-form':>13} {'agree':>7}")
_ell_ok = True; _ell_b1 = True; _ell_b2 = True; _ell_round = None
for a,b in [(1,1),(1,1.2),(1,1.5),(1,2),(1,3),(1,0.7),(1,0.5),(1,0.3)]:
    A0,A1,A2,A2b=ell(a,b)
    _b1 = A1**3/(4*np.pi**4*A0); _b2 = A2*A0/A1**2
    _ell_ok &= (abs(A2-A2b) < 1e-9); _ell_b1 &= (_b1 >= 1.0 - 1e-9); _ell_b2 &= (_b2 >= 0.5 - 1e-9)
    if a==1 and b==1: _ell_round = _b2
    print(f"{a:5.2f} {b:5.2f} {_b1:17.8f} {_b2:12.8f} {A2b*A0/A1**2:13.8f} {abs(A2-A2b)<1e-9:>7}")

print("\nNON-REALIZABLE (Berger spheres, on branch until lam = 2/sqrt3 = 1.1547)")
print(f"{'lam':>7} {'a1^3/(4pi^4 a0)':>17} {'a2 a0/a1^2':>12} {'branch':>8}")
_berg_b2 = True; _berg_nonround_b1_lt1 = True; _berg_08 = None
for lam in (1.0,0.95,0.9,0.8,0.6,1.05,1.1,1.15):
    V,A1,A2,M3 = berger(lam)
    _bb1 = A1**3/(4*np.pi**4*V); _bb2 = A2*V/A1**2
    _berg_b2 &= (_bb2 >= 0.5 - 1e-12)
    if lam != 1.0: _berg_nonround_b1_lt1 &= (_bb1 < 1.0)
    if lam == 0.8: _berg_08 = _bb1
    print(f"{lam:7.3f} {_bb1:17.8f} {_bb2:12.8f} {'yes' if M3>0 else 'OFF':>8}")

print("\n  (II) general bound: a2 a0 / a1^2 >= 0.5 for ANY metric, equality iff round.")
print("  (B1) embedding bound: a1^3/(4pi^4 a0) >= 1, realizable convex only.")

# ---- G11 gated checks ----
check("P1 [symbolic] 2|Ric|^2 + R^2 = 8 s2^2 - 4 s1 s3 and round=60", sp.simplify(lhs-rhs) == 0 and lhs.subs({k1:1,k2:1,k3:1}) == 60)
check("P2 [numeric] convex ellipsoids: alt-form agrees, B1>=1, general a2 bound >=0.5", _ell_ok and _ell_b1 and _ell_b2 and abs(_ell_round - 0.5) < 1e-9)
check("P3 [numeric] non-realizable Berger (lam != 1) satisfy a2 a0/a1^2 >= 0.5 while violating B1", _berg_b2 and _berg_nonround_b1_lt1)
check("P4 [control] Berger lam=0.8 violates B1 embedding bound (< 1)", _berg_08 < 0.95, f"B1(0.8)={_berg_08:.6f}")
sys.exit(1 if FAIL else 0)
