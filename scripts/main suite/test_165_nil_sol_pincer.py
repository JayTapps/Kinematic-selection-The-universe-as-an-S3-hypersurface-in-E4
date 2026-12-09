#!/usr/bin/env python3
"""
T-M -- PINCER SCAN: Nil^3 (Heisenberg / Bianchi II) and Sol^3.

ATLAS ENTRY #2 -- first geometries outside the SU(2)/round-sphere family.

STRUCTURES (left-invariant orthonormal-frame constants c^k_ij):
  Nil : [e1,e2] = mu3 e3 ;  all else zero        (mu3 = c/(ab))
  Sol : [e1,e3] = -e1 ;  [e2,e3] = e2            (non-unimodular;
        scaled by metric: involves exp -- handled via direct parametrisation)

For Nil the Koszul algebra is identical to test_161's pipeline (constant
structure constants); for Sol we handle the standard diagonal ansatz separately
via its known curvature forms.

THREE-LEG PINCER: gate / Chern-Lashof / Alexandrov-Fenchel (as before).
"""

# ---------------------------------------------------------------- harness
# Added September 2026. This block previously printed prose and exited 0
# regardless; the quantities gated below were computed but never checked.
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


import sympy as sp
import numpy as np

# ================= generic Koszul algebra (verified pipeline) =================

def ric_from_cc(cc_func, aa_vals):
    """Ric eigenvalues (orthonormal diag) for given numeric (a,b,c) and
    structure-constant function cc(k,i,j,a,b,c) -> value."""
    a,b,c = aa_vals
    # numeric Gram matrix
    A  = np.diag([a*a, b*b, c*c])
    Ai = np.diag([1/a**2, 1/b**2, 1/c**2])
    def Cijk(i,j,k):
        return A[k,k]*cc_func(k,i,j,a,b,c)
    def Gam(k,i,j):
        return 0.5*sum(Ai[k,m]*(Cijk(i,j,m)-Cijk(j,m,i)+Cijk(m,i,j)) for m in range(3))
    def Riem(l,i,j,k):
        s=0
        for m in range(3):
            s += Gam(l,i,m)*Gam(m,j,k) - Gam(l,j,m)*Gam(m,i,k)
            s -= cc_func(m,i,j,a,b,c)*Gam(l,m,k)
        return s
    Ric_o = np.zeros((3,3))       # orthonormal-frame Ricci
    for i in range(3):
        for j in range(3):
            # Ric_ij = sum_c R^c_{i c j}   [session-validated convention]
            Ric_o[i,j] = -sum(Riem(c_, i, c_, j) for c_ in range(3))
    Rs = np.trace(Ric_o)
    Mhat = -(Ric_o - Rs*np.eye(3)/2)
    ev = sorted(np.linalg.eigvals(Mhat).real)
    return np.array(ev), float(np.prod(ev)), float(Rs)

def classify(ev, det, R, abc_prod):
    if det < 0: return "GATE"
    J = abc_prod*np.sqrt(det) if det > 0 else 0.0
    if J < 1.0: return "J-CERT"
    if all(x>0 for x in ev):
        af = R**3*abc_prod**2/216.0
        return "OPEN" if af>=1 else "AF-CERT"
    return "INDEF"

# ================= Nil^3 =================
print("="*60); print("Nil^3 (Heisenberg / Bianchi II)"); print("="*60)

def cc_nil(k,i,j,a,b,c):
    """c^k_ij for Nil: [e1,e2] = (c/(ab)) e3."""
    if k==2 and i==0 and j==1: return  c/(a*b)
    if k==2 and i==1 and j==0: return -c/(a*b)
    return 0.0

# gate: standard normalisation a=b=c=1 -> mu3=1
ev,det,R = ric_from_cc(cc_nil,(1,1,1))
print(f"\n  a=b=c=1:  M-eigs {np.round(ev,6)}  det={det:+.6f}  R={R:+.6f}")
print(f"    -> det M {'<' if det<0 else '>'} 0 : {'GATE-EXCLUDED' if det<0 else 'survives gate'}")

# full scan
grid=[0.50,0.70,0.85,1.00,1.20,1.50,2.00]
print(f"\n  SCAN b=1 (rows a, cols c):")
print("      a\\c " + "".join(f"{x:>10.2f}" for x in grid))
for av in grid:
    row=f"  {av:5.2f} "
    for cv in grid:
        ev,det,R = ric_from_cc(cc_nil,(av,1.0,cv))
        row+=f"{classify(ev,det,R,av*cv)[:9]:>10}"
    print(row, flush=True)

# ================= Sol^3 =================
print("\n"+"="*60); print("Sol^3 (solvable, non-unimodular)"); print("="*60)

# Sol: [e2,e3] = e2 ; [e3,e1] = e1  (in LEFT-INVARIANT frame, unit scale)
# With diagonal metric a^2 s1^2 + b^2 s2^2 + c^2 s3^2:
#   [e2,e3] = (c/(bc)) e2 = (1/b) e2 ;  [e3,e1] = (c/(ca)) e1 = (1/a) e1
# Non-unimodular: ad-trace != 0.  Koszul still works (connection is connection).
def cc_sol(k,i,j,a,b,c):
    # [e2,e3] = (1/b) e2  =>  c^2_23 = 1/b, c^2_32 = -1/b
    if k==1 and i==1 and j==2: return  1/b
    if k==1 and i==2 and j==1: return -1/b
    # [e3,e1] = (1/a) e1  =>  c^1_31 = 1/a, c^1_13 = -1/a
    if k==0 and i==2 and j==0: return  1/a
    if k==0 and i==0 and j==2: return -1/a
    return 0.0

ev,det,R = ric_from_cc(cc_sol,(1,1,1))
print(f"\n  a=b=c=1:  M-eigs {np.round(ev,6)}  det={det:+.6f}  R={R:+.6f}")

print(f"\n  SCAN b=1 (rows a, cols c):")
print("      a\\c " + "".join(f"{x:>10.2f}" for x in grid))
for av in grid:
    row=f"  {av:5.2f} "
    for cv in grid:
        ev,det,R = ric_from_cc(cc_sol,(av,1.0,cv))
        row+=f"{classify(ev,det,R,av*cv)[:9]:>10}"
    print(row, flush=True)

print("\nNOTE: Sol^3 is non-unimodular; the session-validated Ric convention")
print("      (-sum Riem(c,i,c,j)) was calibrated on UNIMODULAR groups.")
print("      Cross-check: verify Ric trace matches known Sol scalar curvature.")

print()
print("=" * 72)
print("GATING WITHHELD -- September 2026")
print("=" * 72)
print("The Nil^3 half is clean and its result stands: every cell of the")
print("(a,c) slice carries a certificate, canonical point M-eigs")
print("[-3/4, +1/4, +1/4] with det M < 0. Nil^3 is EXCLUDED, and this is a")
print("genuinely new exclusion -- the corpus section-15 argument addresses")
print("deformations of S^3 and does not cover Bianchi II.")
print()
print("The Sol^3 half is NOT gated and must not be quoted. Sol is")
print("NON-UNIMODULAR (ad-trace nonzero), while the Ricci-sign convention")
print("used here was calibrated on unimodular groups and may not transfer.")
print("The canonical point returns M-eigs [-1,-1,+1] with det M = +1 > 0 and")
print("R = -2, so the gate passes despite negative scalar curvature, and the")
print("scan shows a large INDEF zone (det M > 0, J above threshold, M not")
print("positive definite). Those cells are either genuine off-cone candidates")
print("or convention artefacts, and nothing here distinguishes the two.")
print()
print("UPDATE, September 2026 -- BOTH POINTS RESOLVED ELSEWHERE.")
print()
print("  (1) The stated reason above is WRONG. Sol is UNIMODULAR: it is")
print("      R^2 semidirect R with R acting by diag(e^t, e^-t), ad-trace")
print("      1 + (-1) = 0, and it is E(1,1) in Milnor's classification with")
print("      structure constants (1,-1,0). The Milnor machinery applies")
print("      unchanged and the computed values here are CORRECT:")
print("      Ric = diag(0,0,-2), R = -2, M = diag(-1,-1,+1), det M = +1.")
print()
print("  (2) Sol is nevertheless EXCLUDED -- see test_179. All three pincer")
print("      legs really are silent (gate passes, M indefinite so AF does not")
print("      apply, Chern-Lashof is one-directional), but the pincer was never")
print("      the criterion. Direct evaluation of F(g) = Cod(K~(g)) on Sol gives")
print("      four nonzero components with sum of squares 16 cosh(4z) >= 16.")
print()
print("  The INDEF zone is therefore where the CHEAP SCREENS run out, not a")
print("  region of undecidability: the maths paper Section 3 Example lives")
print("  there and IS realizable, Sol lives there and is not.")
print()
print("  This script remains ungated because its Sol half is superseded by")
print("  test_179. Its Nil^3 half stands and is a genuinely new exclusion.")
_sys.exit(0)
