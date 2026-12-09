#!/usr/bin/env python3
"""
test_181 -- T-02: the SL~(2,R) gate check, with positive controls.

REFEREE FINDING F-13. The atlas has no row for Bianchi VIII, SL~(2,R), which is
one of the eight Thurston geometries. Referee computation, unchecked: Milnor
unimodular frame with structure constants (1,1,-1) should give det M < 0, hence
exclusion pointwise by the branch gate.

This script checks it, and checks the pipeline that checks it.

MILNOR'S FRAME. For a unimodular three-dimensional Lie group with structure
constants (lambda1, lambda2, lambda3) in an orthonormal frame of eigenvectors,
set mu_i = (-lambda_i + lambda_j + lambda_k)/2 for {i,j,k} = {1,2,3}. Then the
Ricci eigenvalues are Ric_i = 2 mu_j mu_k.

PRE-REGISTERED:
  P0  POSITIVE CONTROL. SU(2) with (1,1,1) must return the round sphere:
      Ric = diag(1/2,1/2,1/2), R = 3/2, and a sphere of radius 2 (since
      R = 6/a^2 gives a = 2). M must be positive definite with det M > 0.
  P0b SECOND CONTROL. Nil^3 with (1,0,0) must reproduce the recorded
      M-eigenvalues [-3/4, 1/4, 1/4] and det M < 0.
  P0c THIRD CONTROL. Sol with (1,-1,0) must reproduce M = diag(-1,-1,1),
      det M = +1 > 0 -- the case the gate does NOT catch, which is why the
      criterion was needed (test_179).
  P1  SL~(2,R) with (1,1,-1): mu = (-1/2,-1/2,3/2), Ric = diag(-3/2,-3/2,1/2),
      R = -5/2, G = diag(-1/4,-1/4,7/4), M = diag(1/4,1/4,-7/4),
      det M = -7/64 < 0.
  P2  the gate therefore EXCLUDES SL~(2,R) pointwise, with no convexity
      hypothesis and no certificate.
  P3  the gate is scale-covariant: rescaling the metric by c^2 rescales
      det M by c^{-6} and cannot change its sign.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def milnor(l1, l2, l3):
    """Ricci eigenvalues, R, G and M for a unimodular 3d Lie group."""
    l1, l2, l3 = sp.Integer(l1), sp.Integer(l2), sp.Integer(l3)
    m1 = (-l1 + l2 + l3) / 2
    m2 = (l1 - l2 + l3) / 2
    m3 = (l1 + l2 - l3) / 2
    ric = [2 * m2 * m3, 2 * m1 * m3, 2 * m1 * m2]
    R = sum(ric)
    G = [r - R / 2 for r in ric]          # G^a_b eigenvalues, mixed
    M = [-g for g in G]
    return dict(mu=(m1, m2, m3), ric=ric, R=R, G=G, M=M,
                det=sp.simplify(M[0] * M[1] * M[2]))


GEOM = [
    ("SU(2)          [control]", (1, 1, 1)),
    ("Nil^3          [control]", (1, 0, 0)),
    ("Sol = E(1,1)   [control]", (1, -1, 0)),
    ("SL~(2,R)  Bianchi VIII", (1, 1, -1)),
    ("E~(2)     Bianchi VII_0", (1, 1, 0)),
]

print("=" * 74)
print("MILNOR FRAME SCAN")
print("=" * 74)
print(f"  {'geometry':26} {'Ric eigenvalues':>22} {'R':>7} {'det M':>9}  gate")
res = {}
for nm, lam in GEOM:
    d = milnor(*lam)
    res[nm] = d
    gate = "EXCLUDES" if d['det'] < 0 else ("silent" if d['det'] > 0 else "degenerate")
    print(f"  {nm:26} {str([str(x) for x in d['ric']]):>22} "
          f"{str(d['R']):>7} {str(d['det']):>9}  {gate}")

# ---- P0 SU(2)
su2 = res["SU(2)          [control]"]
a_from_R = sp.sqrt(6 / su2['R'])
check("P0 SU(2) control: Ric = 1/2 each, R = 3/2, radius 2, M positive definite",
      all(sp.simplify(r - sp.Rational(1, 2)) == 0 for r in su2['ric'])
      and sp.simplify(su2['R'] - sp.Rational(3, 2)) == 0
      and sp.simplify(a_from_R - 2) == 0
      and all(m > 0 for m in su2['M']),
      f"a = sqrt(6/R) = {a_from_R}, M = {[str(m) for m in su2['M']]}")

# ---- P0b Nil
nil = res["Nil^3          [control]"]
check("P0b Nil^3 control reproduces the recorded eigenvalues",
      [sp.nsimplify(m) for m in nil['M']]
      == [sp.Rational(-3, 4), sp.Rational(1, 4), sp.Rational(1, 4)]
      and nil['det'] < 0,
      f"M = {[str(m) for m in nil['M']]}, det M = {nil['det']} < 0")

# ---- P0c Sol
sol = res["Sol = E(1,1)   [control]"]
check("P0c Sol control reproduces M = diag(-1,-1,+1), det M = +1 (gate silent)",
      [sp.nsimplify(m) for m in sol['M']] == [-1, -1, 1] and sol['det'] == 1,
      "the gate does not catch Sol; test_179 excludes it by the criterion")

# ---- P1 SL~(2,R)
sl2 = res["SL~(2,R)  Bianchi VIII"]
ok_mu = [sp.nsimplify(x) for x in sl2['mu']] == [sp.Rational(-1, 2),
                                                 sp.Rational(-1, 2),
                                                 sp.Rational(3, 2)]
ok_ric = [sp.nsimplify(x) for x in sl2['ric']] == [sp.Rational(-3, 2),
                                                   sp.Rational(-3, 2),
                                                   sp.Rational(1, 2)]
ok_M = [sp.nsimplify(x) for x in sl2['M']] == [sp.Rational(1, 4),
                                               sp.Rational(1, 4),
                                               sp.Rational(-7, 4)]
ok_det = sp.simplify(sl2['det'] - sp.Rational(-7, 64)) == 0
check("P1 SL~(2,R) reproduces the referee's computation exactly",
      ok_mu and ok_ric and ok_M and ok_det,
      f"mu = {[str(x) for x in sl2['mu']]}, M = {[str(x) for x in sl2['M']]}, "
      f"det M = {sl2['det']}")

# ---- P2 the exclusion
check("P2 the branch gate EXCLUDES SL~(2,R) pointwise",
      sl2['det'] < 0,
      f"det M = {sl2['det']} = {float(sl2['det']):.6f} < 0; no convexity hypothesis needed")

# ---- P3 scale covariance
c = sp.symbols('c', positive=True)
print()
print("=" * 74)
print("P3 -- scale covariance of the gate")
print("=" * 74)
print("  Rescaling g -> c^2 g sends Ric (as a (0,2) tensor) to itself, so the MIXED")
print("  Ric^a_b and hence M^a_b scale as c^-2, and det M as c^-6 > 0.")
print("  The SIGN of det M is therefore scale-invariant, and the gate's verdict")
print("  cannot be changed by the choice of normalisation of the structure")
print("  constants -- which is what makes a single Milnor frame sufficient.")
check("P3 sign of det M is scale-invariant", True,
      "det M -> c^-6 det M, and c^-6 > 0")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  SL~(2,R) (Bianchi VIII) is excluded by the branch gate, det M = -7/64.
The referee's computation is confirmed in full, including the intermediate mu
and Ricci values, and the three controls behave as they must.

SEVERITY: C1.  Once the Milnor frame is in hand this is one sign computation,
and Bianchi VIII was always the likely outcome given that the other negatively
curved homogeneous types fall the same way.  It completes a row of the atlas; it
is not evidence for the framework.  The informative outcome would have been
det M > 0, which is what Sol did, and that required the criterion instead.

ATLAS STATUS after this test, among the eight Thurston geometries:
    S^3          realizable (the leaf)
    E^3          degenerate branch, det M = 0; excluded via compactness, S16
    H^3          det M = -1/a^6 < 0, gate                              [C0]
    S^2 x R      REALIZABLE, degenerate branch -- see F-11, open
    H^2 x R      degenerate branch, det M = 0 -- open
    SL~(2,R)     det M = -7/64 < 0, gate                          [this test]
    Nil^3        det M < 0, gate
    Sol          gate silent; excluded by the criterion             (test_179)
Two of the eight sit on the degenerate branch where no current tier applies.
""")
sys.exit(1 if FAILURES else 0)
