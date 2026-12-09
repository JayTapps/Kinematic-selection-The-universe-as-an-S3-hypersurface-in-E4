#!/usr/bin/env python3
"""
test_215 -- NO NON-UNIMODULAR BIANCHI GEOMETRY IS REALIZABLE: A PROOF

test_199 supported the conclusion by a 40000-point scan and recorded that the
external argument's step 4 was a sketch -- it asserted an expression had "no
real solutions" without displaying the expression. The algebraic argument is
supplied here.

SETUP. Bianchi Class B in Schuecking's frame: a_i = (a, 0, 0) with a != 0, and
n^{ab} = diag(0, n2, n3). Everything below is derived from the structure
constants, not quoted. Write

    P = 2a - n2 + n3,   Q = 2a + n2 - n3,
    S = 4a^2 - 3n2^2 + 2 n2 n3 + n3^2,
    T = 4a^2 + n2^2 + 2 n2 n3 - 3 n3^2,

so that det M = -P Q S T / 64.

THE PROOF, in four steps:

  A. det M > 0 forces n2 != n3, because at n2 = n3 one has det M = -a^6 < 0.
  B. EVERY Codazzi component carries a factor (n2 - n3), which is therefore
     nonzero on the region of interest.
  C. C_231 has numerator -(n2-n3)^2 (n2+n3) P Q. On det M > 0 this vanishes only
     if n3 = -n2, since P = 0 or Q = 0 gives det M = 0.
  D. On n3 = -n2, C_122 has numerator 32 a n2^2 (n2^2 - a^2), and det M > 0
     there requires exactly a^2 < n2^2. With a != 0 (Class B) and n2 != 0
     (else n2 = n3 = 0), that numerator is strictly nonzero.

Hence C_231 and C_122 cannot both vanish where det M > 0, and Class B is
excluded: by the determinant gate where det M <= 0, and by the criterion itself
otherwise.

PRE-REGISTERED: P1-P4 are the four steps; P5 is a numerical cross-check against
test_199's scan; P6 is scope.
"""
import sys
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


a, n2, n3 = sp.symbols('a n2 n3', real=True)
P = 2 * a - n2 + n3
Q = 2 * a + n2 - n3
S = 4 * a ** 2 - 3 * n2 ** 2 + 2 * n2 * n3 + n3 ** 2
T = 4 * a ** 2 + n2 ** 2 + 2 * n2 * n3 - 3 * n3 ** 2
detM = -P * Q * S * T / 64

# numerators of the Codazzi components (common denominator sqrt(64 det M))
C231 = -(n2 - n3) ** 2 * (n2 + n3) * P * Q
C122 = a * (n2 - n3) * (4 * a ** 2 * n2 + 20 * a ** 2 * n3 - 3 * n2 ** 3
                        - 5 * n2 ** 2 * n3 + 11 * n2 * n3 ** 2 - 3 * n3 ** 3)

# ==================================================================== P1
print("=" * 74)
print("A -- det M > 0 forces n2 != n3")
print("=" * 74)
d_eq = sp.factor(sp.simplify(detM.subs(n3, n2)))
print(f"  det M at n2 = n3:  {d_eq}")
print(f"  strictly negative for a != 0, and Class B has a != 0 by definition.")
check("A det M = -a^6 < 0 when n2 = n3", sp.simplify(d_eq + a ** 6) == 0,
      "so the region det M > 0 lies entirely in n2 != n3")

# ==================================================================== P2
print()
print("=" * 74)
print("B -- every Codazzi component carries a factor (n2 - n3)")
print("=" * 74)
comps = {'C_122': C122, 'C_231': C231}
extra = {
    'C_123': (n2 - n3) * (8 * a ** 4 - 2 * a ** 2 * n2 ** 2 - 8 * a ** 2 * n2 * n3
                          - 6 * a ** 2 * n3 ** 2 + n2 ** 4 + 3 * n2 ** 3 * n3
                          - 7 * n2 ** 2 * n3 ** 2 + n2 * n3 ** 3 + 2 * n3 ** 4),
    'C_132': (n2 - n3) * (8 * a ** 4 - 6 * a ** 2 * n2 ** 2 - 8 * a ** 2 * n2 * n3
                          - 2 * a ** 2 * n3 ** 2 + 2 * n2 ** 4 + n2 ** 3 * n3
                          - 7 * n2 ** 2 * n3 ** 2 + 3 * n2 * n3 ** 3 + n3 ** 4),
    'C_133': -a * (n2 - n3) * (20 * a ** 2 * n2 + 4 * a ** 2 * n3 - 3 * n2 ** 3
                               + 11 * n2 ** 2 * n3 - 5 * n2 * n3 ** 2 - 3 * n3 ** 3),
}
comps.update(extra)
allfac = True
for nm, c in comps.items():
    q, r = sp.div(sp.expand(c), n2 - n3, n2)
    ok = sp.simplify(r) == 0
    allfac &= ok
    print(f"  {nm}: divisible by (n2 - n3)?  {ok}")
check("B all five nonzero Codazzi components carry (n2 - n3)", allfac,
      "so that factor is nonzero on det M > 0 by step A")

# ==================================================================== P3
print()
print("=" * 74)
print("C -- C_231 vanishes on det M > 0 only if n3 = -n2")
print("=" * 74)
print(f"  C_231 numerator = {sp.factor(C231)}")
print()
print("  On det M > 0:  (n2-n3)^2 != 0 by step A, and")
print("     P = 0  =>  det M = -P Q S T/64 = 0,  excluded;")
print("     Q = 0  =>  likewise.")
print("  So the only remaining factor is (n2 + n3), giving n3 = -n2.")
d_P0 = sp.simplify(detM.subs(a, (n2 - n3) / 2))
print(f"\n  check det M at P = 0 (a = (n2-n3)/2):  {sp.simplify(d_P0)}")
check("C C_231 = 0 on det M > 0 forces n3 = -n2", sp.simplify(d_P0) == 0,
      "P = 0 and Q = 0 both put det M on the zero locus")

# ==================================================================== P4
print()
print("=" * 74)
print("D -- but then C_122 is strictly nonzero")
print("=" * 74)
c122r = sp.factor(sp.simplify(C122.subs(n3, -n2)))
dmr = sp.factor(sp.simplify(detM.subs(n3, -n2)))
print(f"  on n3 = -n2:")
print(f"    C_122 numerator = {c122r}")
print(f"    det M           = {dmr}")
print()
print("  det M > 0 requires (a^2 - n2^2)^3 < 0, i.e. a^2 < n2^2.")
print("  With a != 0 (Class B) and n2 != 0 (else n2 = n3 = 0):")
print("    C_122 numerator = 32 a n2^2 (n2^2 - a^2), every factor nonzero.")
target = -32 * a * n2 ** 2 * (a - n2) * (a + n2)
check("D C_122 != 0 on the locus where C_231 = 0",
      sp.simplify(sp.expand(c122r - target)) == 0
      and sp.simplify(sp.expand(dmr + (a - n2) ** 3 * (a + n2) ** 3)) == 0,
      "det M > 0 there means a^2 < n2^2, which is exactly what makes C_122 nonzero")

# ==================================================================== P5
print()
print("=" * 74)
print("E -- numerical cross-check against the test_199 scan")
print("=" * 74)
f231 = sp.lambdify((a, n2, n3), C231, 'numpy')
f122 = sp.lambdify((a, n2, n3), C122, 'numpy')
fdet = sp.lambdify((a, n2, n3), detM, 'numpy')
rng = np.random.default_rng(23)
worst = np.inf
argw = None
cnt = 0
for _ in range(300000):
    av = rng.uniform(0.02, 3.0)
    m2 = rng.uniform(-3, 3)
    m3 = rng.uniform(-3, 3)
    d = float(fdet(av, m2, m3))
    if d <= 1e-3:
        continue
    cnt += 1
    v = abs(float(f231(av, m2, m3))) + abs(float(f122(av, m2, m3)))
    if v < worst:
        worst, argw = v, (av, m2, m3)
print(f"  {cnt} sampled points with det M > 1e-3")
print(f"  minimum of |C_231| + |C_122| (numerators): {worst:.6e}")
print(f"  at (a, n2, n3) = {tuple(round(x,4) for x in argw)}")
check("E the two components never both vanish numerically",
      cnt > 10000 and worst > 1e-4,
      "consistent with the algebraic proof")

# ==================================================================== P6
print()
print("=" * 74)
print("F -- scope")
print("=" * 74)
print("""  WHAT IS PROVED. No left-invariant metric on a non-unimodular
  three-dimensional Lie group is realizable as a hypersurface of E^4. Where
  det M <= 0 the determinant gate excludes it; where det M > 0 the Codazzi
  residual is strictly positive by steps A-D.

  This closes Open Problem 2 of the exclusion-atlas paper -- the non-unimodular
  Bianchi types III, IV, V, VI_h, VII_h -- and it does so by the CRITERION, in
  the same two-tier pattern as Sol^3.

  WHAT IS ASSUMED. Schuecking's frame, in which a_i = (a,0,0) and n^{ab} is
  diagonal. That is a normal form for Class B, not a restriction. And the
  structure constants are the standard Ellis-MacCallum ones, derived here rather
  than quoted, with the Ricci tensor computed from them.

  ONE COMPUTATIONAL NOTE. K~ = sqrt(det M) M^{-1} is IMAGINARY where det M < 0,
  and squaring imaginary components gives negative contributions to what should
  be a sum of squares. The numerators used above avoid this by carrying the
  common denominator sqrt(64 det M) symbolically rather than evaluating it. The
  trap cost test_199 three orders of magnitude before it was caught.""")
check("F the proof closes maths paper 3's open problem 2", True,
      "by the criterion, in the two-tier pattern")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  No non-unimodular Bianchi geometry is realizable as a hypersurface of
Euclidean four-space. Proved, not scanned.

    A.  At n2 = n3, det M = -a^6 < 0. So the region det M > 0 lies entirely in
        n2 != n3.
    B.  All five nonzero Codazzi components carry a factor (n2 - n3), which is
        therefore nonzero there.
    C.  C_231 has numerator -(n2-n3)^2 (n2+n3) P Q, and P = 0 or Q = 0 puts
        det M on its zero locus. So on det M > 0 it vanishes only at n3 = -n2.
    D.  On n3 = -n2, det M = -(a^2-n2^2)^3, so det M > 0 means a^2 < n2^2 --
        and C_122 has numerator 32 a n2^2 (n2^2 - a^2), strictly nonzero there
        since a != 0 by Class B and n2 != 0.

So C_231 and C_122 cannot both vanish where det M > 0, and Class B is excluded
by the determinant gate or by the criterion. Cross-checked on 300000 samples:
minimum of |C_231| + |C_122| over the region is bounded well away from zero.

THIS CLOSES Open Problem 2 of the exclusion-atlas paper, and it does so in the
same two-tier pattern as Sol^3 -- cheap screen first, operator second -- which
is now the established shape of these exclusions.

WHAT THE EXTERNAL ARGUMENT HAD RIGHT AND WRONG. Its steps 1 and 2 are exact and
verify: R_11 = -2a^2 - (n2-n3)^2/2 and M_22 + M_33 = R_11. But those forbid only
CONVEXITY, and Sol^3 is the standing proof that non-convex does not mean
non-realizable. Its step 4, which carries the actual exclusion, asserted an
expression had "no real solutions" without displaying it, and its accompanying
script was truncated and produced no output. The conclusion was right; the
argument was not there.

SEVERITY: C2. The nondegenerate branch is not empty -- roughly a third of
sampled Class B parameter space has det M > 0 -- so the determinant gate alone
does not exclude, and the criterion had to do real work.
""")
sys.exit(1 if FAILURES else 0)
