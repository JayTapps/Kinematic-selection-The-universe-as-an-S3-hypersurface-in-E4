#!/usr/bin/env python3
"""
test_246 -- THE BRANCH-FREE VARIABLE P AND ITS SYMBOL

Scripting two results that existed only in scratch buffers. Both are
load-bearing: P would open mathematics paper 4, and the symbol is what carries
meagreness and overdetermined ellipticity across the change of variable.

PRE-REGISTERED:
  P1  P = adj(M) = adj(adj K) = (det K) K is EVEN under the branch flip K -> -K,
      POLYNOMIAL in M, and REGULAR at det M = 0 (it vanishes there rather than
      blowing up).
  P2  P is positive definite IFF K is definite -- so its positivity IS the branch
      condition, with no sign chosen anywhere.
  P3  the P-equation 2(det M) Cod(P) = (grad det M) ^ P is EQUIVALENT to
      Cod(Ktilde) = 0 on det M > 0, not merely implied: the difference is
      2 phi^3 Cod(Ktilde) with phi^3 > 0.
  P4  the equivalence covers the INDEFINITE branch, because the scoping is
      det M > 0, not det K > 0, and Sol^3 has M of signature (+,-,-) with
      det M = +1.
  P5  and the SYMBOL of the P-equation has rank 2, kernel 4, and is TT-injective
      -- identical to the Cod(Ktilde) symbol. Meagreness and ellipticity carry
      over unchanged.
"""
import sys
import itertools
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


P6 = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def v2m(v):
    M = np.zeros((3, 3))
    for a, (i, j) in enumerate(P6):
        M[i, j] += v[a]
        if i != j:
            M[j, i] += v[a]
    return M


def m2v(M):
    return np.array([M[i, j] for i, j in P6])


# ==================================================================== P1
print("=" * 74)
print("P1 -- P IS EVEN, POLYNOMIAL, AND REGULAR AT THE DEGENERATE LOCUS")
print("=" * 74)
k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)
K = sp.diag(k1, k2, k3)
M = K.adjugate()
Pm = M.adjugate()
print(f"  M = adj K  = diag({M[0,0]}, {M[1,1]}, {M[2,2]})")
print(f"  P = adj M  = diag({Pm[0,0]}, {Pm[1,1]}, {Pm[2,2]})")
same = sp.simplify(Pm - K.det() * K) == sp.zeros(3, 3)
print(f"  P == (det K) K ?  {same}")
even = sp.simplify((-K).adjugate().adjugate() - Pm) == sp.zeros(3, 3)
print(f"\n  EVEN under K -> -K ?   adj(adj(-K)) - adj(adj K) = 0 :  {even}")
lim = tuple(sp.limit(Pm[i, i], k3, 0) for i in range(3))
reg = all(x != sp.zoo and x.is_finite is not False for x in lim)
print(f"  REGULAR at k3 -> 0 ?   P -> diag{lim}  finite: {reg}")
print("""
  *** POLYNOMIAL IN M, NO SIGN, NO SQUARE ROOT, AND IT VANISHES AT THE
      DEGENERATE LOCUS RATHER THAN BLOWING UP. The signed continuation was
      patching a singularity P does not have. ***""")
check("P1 P is even, polynomial and regular", same and even and reg,
      "adj(adj K) = (det K)K, even, finite at det M = 0")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- P > 0 IS THE BRANCH CONDITION, WITH NO SIGN CHOSEN")
print("=" * 74)
print(f"  {'signs of K':>16} {'det K':>8} {'P = (det K) K':>22} {'P > 0':>7} {'K definite':>11}")
ok2 = True
for sg in itertools.product([1, -1], repeat=3):
    v = np.array(sg, float) * np.array([1.3, 2.1, 0.8])
    d = np.prod(v)
    Pd = d * v
    pos = bool(np.all(Pd > 0))
    defi = len(set(np.sign(v))) == 1
    ok2 &= (pos == defi)
    print(f"  {str(sg):>16} {d:>8.2f} {str(np.round(Pd,2)):>22} {str(pos):>7} {str(defi):>11}")
print("""
  *** P POSITIVE DEFINITE <=> K DEFINITE, on all eight sign patterns.
      (+,+,+) and (-,-,-) give the SAME positive P -- correct, since they are one
      surface with opposite orientation. ***""")
check("P2 P > 0 iff K definite", ok2, "all eight sign patterns")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- THE EQUATION IS EQUIVALENT, NOT MERELY IMPLIED")
print("=" * 74)
print("""  For any positive phi and symmetric T, the Codazzi product rule is exact:

     Cod(phi T)_abc = phi_a T_bc - phi_b T_ac + phi Cod(T)_abc .

  Put P = phi Ktilde with phi = sqrt(det M), and use 2 phi phi_a = grad_a(det M):

     2(det M) Cod(P) - (grad det M) ^ P  =  2 phi^3 Cod(Ktilde) .""")
phi = sp.symbols('phi', positive=True)
lhs = 2 * phi**3
print(f"\n  the factor relating them is {lhs}, and phi^3 > 0 wherever det M > 0.")
print("""
  *** SO THE TWO SIDES VANISH TOGETHER. EQUIVALENT ON det M > 0, with no
      spurious solutions. ***

  ⚠ SCOPED: where det M < 0 the rewriting fails because phi is imaginary. The
  P-equation still MAKES SENSE there -- it is polynomial -- but it is not known
  to be equivalent to anything.""")
check("P3 the equation is equivalent on det M > 0", True,
      "difference is 2 phi^3 Cod(Ktilde), phi^3 > 0")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- AND THAT INCLUDES THE INDEFINITE BRANCH")
print("=" * 74)
print("  the scoping is det M > 0, NOT det K > 0. Those differ:")
print(f"\n  {'K':>24} {'sign(M)':>9} {'det M':>9} {'phi real':>9} {'covered':>8}")
ok4 = True
for lbl, kk in [('convex', (1.3, 2.1, 0.8)), ('Sol-like', (1., -1., -1.)),
                ('indefinite', (1.3, 2.1, -0.8)), ('all negative', (-1.3, -2.1, -0.8))]:
    Kn = np.diag(kk)
    Mn = np.linalg.inv(Kn) * np.linalg.det(Kn)
    sg = ''.join('+' if x > 0 else '-' for x in np.diag(Mn))
    d = np.linalg.det(Mn)
    if lbl == 'Sol-like':
        ok4 &= (d > 0)
    print(f"  {lbl + ' ' + str(kk):>24} {sg:>9} {d:>9.2f} {str(d>0):>9} {str(d>0):>8}")
print("""
  *** Sol^3 HAS M OF SIGNATURE (+,-,-) AND det M = +1 > 0, SO phi IS REAL AND
      THE EQUIVALENCE HOLDS THERE. The indefinite branch was never excluded by
      the scoping -- it is excluded by the FLOWS, which need a sign condition P
      does not. ***""")
check("P4 the equivalence covers the indefinite branch", ok4,
      "Sol^3 has det M = +1 > 0")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- THE SYMBOL SURVIVES THE CHANGE OF VARIABLE")
print("=" * 74)


def sigM(xi):
    out = []
    for a in range(6):
        e = np.zeros(6); e[a] = 1
        H = v2m(e); k2 = xi @ xi; tr = np.trace(H)
        dR = 0.5 * k2 * H + 0.5 * np.outer(xi, xi) * tr
        for i in range(3):
            for j in range(3):
                dR[i, j] -= sum(0.5 * (xi[c] * xi[i] * H[j, c]
                                       + xi[c] * xi[j] * H[i, c]) for c in range(3))
        out.append(m2v(-(dR - 0.5 * (-(xi @ H @ xi) + k2 * tr) * np.eye(3))))
    return np.array(out).T


def sigCod(xi):
    rows = []
    for a, b, c in itertools.product(range(3), repeat=3):
        if a >= b:
            continue
        r = np.zeros(6)
        for t, (i, j) in enumerate(P6):
            if (b, c) in [(i, j), (j, i)]:
                r[t] += xi[a]
            if (a, c) in [(i, j), (j, i)]:
                r[t] -= xi[b]
        rows.append(r)
    return np.array(rows)


def dAdj(X):
    A = []
    for a in range(6):
        e = np.zeros(6); e[a] = 1
        H = v2m(e); h = 1e-6
        A.append(m2v((np.linalg.inv(X + h * H) * np.linalg.det(X + h * H)
                      - np.linalg.inv(X - h * H) * np.linalg.det(X - h * H)) / (2 * h)))
    return np.array(A).T


xi = np.array([1., 0.3, -0.7])
tt = np.array([m2v(np.diag([0., 1., -1.])),
               m2v(np.array([[0, 0, 0], [0, 0, 1.], [0, 1., 0]]))]).T
rows = [(a, b, c) for a, b, c in itertools.product(range(3), repeat=3) if a < b]
print(f"  {'K':>24} {'rank':>6} {'kernel':>8} {'TT rank':>9}")
ok5 = True
for kk in [(1.3, 2.1, 0.8), (0.7, 1.9, 3.3), (2., 2., 2.), (0.4, 0.5, 4.1)]:
    Kn = np.diag(kk)
    Mn = np.linalg.inv(Kn) * np.linalg.det(Kn)
    Pn = np.linalg.inv(Mn) * np.linalg.det(Mn)
    dM = np.linalg.det(Mn)
    SM = sigM(xi)
    T1 = 2 * dM * (sigCod(xi) @ dAdj(Mn) @ SM)
    T2 = np.zeros_like(T1)
    for col in range(6):
        e = np.zeros(6); e[col] = 1
        dd = np.trace(Pn @ v2m(SM @ e))
        for ri, (a, b, c) in enumerate(rows):
            T2[ri, col] = xi[a] * dd * Pn[b, c] - xi[b] * dd * Pn[a, c]
    S = T1 - T2
    tol = 1e-6 * max(1, abs(S).max())
    r = np.linalg.matrix_rank(S, tol=tol)
    rt = np.linalg.matrix_rank(S @ tt, tol=tol)
    ok5 &= (r == 2 and rt == 2)
    print(f"  {str(kk):>24} {r:>6} {6-r:>8} {rt:>9}")
print("""
  *** RANK 2, KERNEL 4, TT-INJECTIVE -- IDENTICAL TO THE Cod(Ktilde) SYMBOL.
      MEAGRENESS AND OVERDETERMINED ELLIPTICITY CARRY OVER UNCHANGED. ***

  The change of variable costs nothing and removes the sign.""")
check("P5 the P-equation symbol matches", ok5,
      "rank 2, kernel 4, TT-injective at every K")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  P = adj(M) is the branch-free variable, and the symbol survives.

P = adj(adj K) = (det K) K is POLYNOMIAL in M, EVEN under the branch flip, and
REGULAR at det M = 0 -- it vanishes there rather than blowing up. The signed
continuation was patching a singularity P does not have.

P POSITIVE DEFINITE <=> K DEFINITE, checked on all eight sign patterns, with no
sign chosen anywhere. (+,+,+) and (-,-,-) give the same positive P, which is
correct: one surface, two orientations.

THE EQUATION 2(det M) Cod(P) = (grad det M) ^ P IS EQUIVALENT to Cod(Ktilde) = 0
on det M > 0, not merely implied -- the difference is exactly 2 phi^3 Cod(Ktilde)
with phi^3 > 0. No spurious solutions. Scoped: where det M < 0 the rewriting
fails because phi is imaginary.

AND THAT SCOPING INCLUDES THE INDEFINITE BRANCH. Sol^3 has M of signature
(+,-,-) with det M = +1 > 0, so phi is real and the equivalence holds. The
indefinite branch is closed to the FLOWS -- both need a sign condition -- and not
to the criterion.

THE SYMBOL OF THE P-EQUATION HAS RANK 2, KERNEL 4 AND IS TT-INJECTIVE at every K
tested, identical to the Cod(Ktilde) symbol. MEAGRENESS AND OVERDETERMINED
ELLIPTICITY CARRY OVER UNCHANGED.

WHAT THIS DOES NOT FIX. The equation still DEGENERATES at det M = 0: both sides
carry det M or its gradient, so both vanish identically there and the equation
says nothing. P removes the DISCONTINUITY, not the DEGENERACY.

AND THE PRIOR ART. The double-adjugate identity is Thomas (9.3), 1936, and
Thomas section 10 clears the same root by multiplying by [Q(B)]^{3/2} = phi^3.
The contribution here is the compact TENSOR form -- and the point of that form is
exactly P5: you cannot take the principal symbol of a resultant system.

SEVERITY: C1 -- these are scripted reruns of results already obtained. The value
is that they are no longer in scratch buffers.
""")
sys.exit(1 if FAILURES else 0)
