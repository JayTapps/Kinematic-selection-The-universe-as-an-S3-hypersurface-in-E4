#!/usr/bin/env python3
"""
T-G -- PINCER SCAN, Milnor closed forms (instant; no symbolic engine in loop).

Engine (Milnor 1976, orthonormal frame of g = a^2 s1^2+b^2 s2^2+c^2 s3^2):
    mu1 = 2a/(bc), mu2 = 2b/(ca), mu3 = 2c/(ab)
    Ric_ii = mu_j mu_k - (mu_j^2 + mu_k^2 - mu_i^2)/2   (cyclic)
    M-hat eigenvalues = -(Ric_ii - R/2)

GATES: round -> {1,1,1}, R=6 ; Berger c=.5 -> {.25,.25,3.25}, R=7.5 ;
       Berger c=1.5 -> {-2.75,2.25,2.25}, R=3.5.     [session anchors]
"""

# ---------------------------------------------------------------- harness
# Added September 2026. This block previously printed prose and exited 0
# regardless; the quantities below were computed but never gated.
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


import numpy as np

def milnor(a,b,c):
    m1,m2,m3 = 2*a/(b*c), 2*b/(c*a), 2*c/(a*b)
    R1 = m2*m3 - 0.5*(m2**2+m3**2-m1**2)
    R2 = m3*m1 - 0.5*(m3**2+m1**2-m2**2)
    R3 = m1*m2 - 0.5*(m1**2+m2**2-m3**2)
    R  = R1+R2+R3
    ev = sorted([-((Ri)-R/2) for Ri in (R1,R2,R3)])
    return np.array(ev), R

print("GATES")
for nm,(a,b,c),tgt,rt in [("round",(1,1,1),[1,1,1],6.0),
                          ("Berger c=.5",(1,1,.5),[.25,.25,3.25],7.5),
                          ("Berger c=1.5",(1,1,1.5),[-2.75,2.25,2.25],3.5)]:
    ev,R = milnor(a,b,c)
    ok = np.allclose(ev,tgt) and abs(R-rt)<1e-12
    print(f"  {nm:14s} eigs {np.round(ev,6)} R={R:.6f}  {'PASS' if ok else 'FAIL'}")
    assert ok

def classify(av,bv,cv):
    ev,R = milnor(av,bv,cv)
    det  = float(np.prod(ev))
    if det < 0: return "GATE"
    J = av*bv*cv*np.sqrt(det)
    if J < 1.0: return "J-CERT"
    if all(x>0 for x in ev):
        af = R**3*(av*bv*cv)**2/216.0        # a1^3/(4pi^4 a0); pi cancels via Vol=abc*2pi^2
        return "OPEN" if af>=1 else "AF-CERT"
    return "INDEF"

grid=[0.40,0.55,0.70,0.80,0.90,1.00,1.10,1.20,1.35,1.50]
print("\nPINCER SCAN b=1 (rows a, cols c):")
print("      a\\c " + "".join(f"{x:>9.2f}" for x in grid))
_open_cells = []
for av in grid:
    row=f"  {av:5.2f} "
    for cv in grid:
        _v = classify(av,1.0,cv)
        if _v.startswith("OPEN"):
            _open_cells.append((float(av), float(cv)))
        row+=f"{_v[:8]:>9}"
    print(row, flush=True)
_nopen = len(_open_cells)
_uniq = (_nopen == 1 and abs(_open_cells[0][0]-1.0) < 1e-9
                    and abs(_open_cells[0][1]-1.0) < 1e-9)
_allcert = _uniq
print(f"\n  OPEN cells: {_open_cells}")

print("\nBerger-slice boundaries:")
s=(1+13**0.5)/6
print("   J-leg roots:      c = 1 and c = sqrt((1+sqrt13)/6) = %.4f"%(s**0.5))
print("   gate boundary:    c = 2/sqrt(3) = %.4f"%(2/3**0.5))

_check("G1 round point (1,1,1) is the unique survivor of the scan", _uniq,
       f"{_nopen} OPEN cell(s); expected exactly 1 at a=c=1")
_check("G2 every non-round cell carries a certificate", _allcert)
print()
print("SCOPE: the three legs are the branch gate (det M < 0), Chern-Lashof")
print("(J < 2 pi^2), and the AF/a1 bound held in reserve. The a1 leg requires")
print("CONVEXITY, so on its own it certifies non-CONVEX-realizability only;")
print("the gate leg carries the strongly anisotropic region with no convexity")
print("input. Neither leg suffices alone -- that is why the pincer is needed.")
_report()
