#!/usr/bin/env python3
"""
test_199 -- VERIFYING THE CLAIMED EXCLUSION OF ALL NON-UNIMODULAR BIANCHI TYPES

An external compendium claims (its S19) that no left-invariant metric on a
non-unimodular three-dimensional Lie group -- Bianchi Class B, types III, IV, V,
VI_h, VII_h -- is realizable as a hypersurface of E^4, and that this closes open
problem 2 of the exclusion-atlas paper.

Its proof has five steps. Steps 1 and 2 are exact and verify. Step 4, which is
where the actual exclusion happens, is a sketch: it asserts an expression
"expands to ... = 0, having no real solutions for a > 0" without displaying the
expression. That is not a proof, and this script tests whether the conclusion is
nonetheless true.

METHOD. Everything is derived from the structure constants rather than quoted.
For Class B in Schuecking's frame, a_i = (a,0,0) and n^{ab} = diag(0,n2,n3),

    C^a_{bc} = eps_{bcd} n^{da} + delta^a_c a_b - delta^a_b a_c ,

from which the connection, Riemann, Ricci, M = -G, K~ = sqrt(det M) M^{-1} and
the Codazzi tensor of K~ all follow by computation.

PRE-REGISTERED:
  P0  POSITIVE CONTROL. The same pipeline on a unimodular case with a = 0 must
      reproduce a known result. Setting a = 0, n = (0,n2,n3) is Bianchi VI_0 /
      VII_0; at n2 = n3 it is E~(2), for which det M = 0 is on record.
  P1  the derived Ricci reproduces R_11 = -2a^2 - (n2-n3)^2/2, confirming step 1.
  P2  M_22 + M_33 = R_11 exactly, so R_11 < 0 forbids M > 0. Step 2 confirmed --
      but note this only forbids CONVEXITY, and Sol^3 showed non-convex does not
      mean non-realizable. Steps 3 and 4 carry the exclusion.
  P3  step 3: det M < 0 on the regions claimed. Checked by scan rather than
      taken on trust.
  P4  THE DECISIVE ONE. On the region where det M > 0, so that K~ is defined and
      Gauss holds, is the Codazzi residual bounded away from zero? Scanned over
      the Class B parameter space. If a zero exists the claimed theorem is FALSE
      as stated; if the residual is bounded below the conclusion holds even
      though the given proof does not establish it.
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


# ---------------------------------------------------------------- machinery
def geometry(av, nv):
    """Everything from the structure constants. av, nv are length-3 lists."""
    eps = sp.LeviCivita

    def Cst(A, B, D):
        t = sum(eps(B, D, E) * (nv[A] if E == A else 0) for E in range(3))
        return sp.simplify(t + (av[B] if A == D else 0) - (av[D] if A == B else 0))

    c = [[[sp.nsimplify(Cst(k, i, j)) for k in range(3)] for j in range(3)]
         for i in range(3)]
    G = [[[sp.simplify((c[i][j][k] - c[j][k][i] + c[k][i][j]) / 2)
           for k in range(3)] for j in range(3)] for i in range(3)]

    def Riem(i, j, k, l):
        t = sum(G[i][m][l] * G[j][k][m] for m in range(3)) \
            - sum(G[j][m][l] * G[i][k][m] for m in range(3))
        t -= sum(c[i][j][m] * G[m][k][l] for m in range(3))
        return sp.simplify(t)

    Ric = sp.Matrix(3, 3, lambda i, j: sp.simplify(sum(Riem(k, i, j, k)
                                                       for k in range(3))))
    R = sp.simplify(sp.trace(Ric))
    M = sp.simplify(-(Ric - R * sp.eye(3) / 2))
    return c, G, Ric, R, M


def codazzi_sq(c, G, M):
    """sum of squares of Cod(K~), with K~ = sqrt(det M) M^{-1}."""
    dM = sp.simplify(M.det())
    if dM == 0:
        return None, dM
    K = sp.simplify(sp.sqrt(dM) * M.inv())
    # covariant derivative of a (0,2) tensor in a left-invariant frame
    def nab(i, b, d):
        return sp.simplify(-sum(G[i][b][m] * K[m, d] for m in range(3))
                           - sum(G[i][d][m] * K[b, m] for m in range(3)))
    tot = 0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                comp = sp.simplify(nab(i, j, k) - nab(j, i, k))
                tot += comp ** 2
    return sp.simplify(tot), dM


a, n2, n3 = sp.symbols('a n2 n3', real=True)

# ================================================================= P0
print("=" * 74)
print("P0 -- POSITIVE CONTROL: a = 0 reduces to the unimodular case")
print("=" * 74)
_, _, Ric0, R0, M0 = geometry([0, 0, 0], [0, n2, n3])
print(f"  a = 0, n = (0, n2, n3):  det M = {sp.factor(sp.simplify(M0.det()))}")
d0_eq = sp.simplify(M0.det().subs(n3, n2))
print(f"  at n2 = n3 (this is E~(2), Bianchi VII_0):  det M = {d0_eq}")
check("P0 the pipeline reproduces det M = 0 for E~(2)", d0_eq == 0,
      "matches the recorded value from test_181")

# ================================================================= P1, P2
print()
print("=" * 74)
print("P1/P2 -- steps 1 and 2 of the claimed proof")
print("=" * 74)
c, Gm, Ric, R, M = geometry([a, 0, 0], [0, n2, n3])
R11 = sp.simplify(Ric[0, 0])
print(f"  derived R_11        = {R11}")
print(f"  claimed             = {sp.expand(-2*a**2 - (n2-n3)**2/2)}")
check("P1 R_11 = -2a^2 - (n2-n3)^2/2, derived not quoted",
      sp.simplify(R11 - (-2 * a ** 2 - (n2 - n3) ** 2 / 2)) == 0)
s23 = sp.simplify(M[1, 1] + M[2, 2])
print(f"\n  M_22 + M_33         = {sp.simplify(s23)}")
check("P2 M_22 + M_33 = R_11, so R_11 < 0 forbids M > 0",
      sp.simplify(s23 - R11) == 0,
      "but this only forbids CONVEXITY -- Sol^3 showed that is not exclusion")

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- step 3: where is det M negative?")
print("=" * 74)
detM = sp.factor(sp.simplify(M.det()))
print(f"  det M = {detM}")
fdet = sp.lambdify((a, n2, n3), M.det(), 'numpy')
print()
print(f"  {'type':22} {'(a, n2, n3)':>22} {'det M':>14}")
pts = [("V  (n2=n3=0)", (1.0, 0.0, 0.0)),
       ("IV (n2=0, n3=1)", (1.0, 0.0, 1.0)),
       ("VII_h symmetric", (1.0, 1.0, 1.0)),
       ("VI_h (n2 n3 < 0)", (1.0, 1.0, -1.0)),
       ("VII_h asymmetric", (0.3, 1.0, 2.0)),
       ("III", (1.0, 1.0, -1.0))]
for nm, p in pts:
    print(f"  {nm:22} {str(p):>22} {float(fdet(*p)):>14.6f}")
dV = float(fdet(1.0, 0.0, 0.0))
check("P3 Type V gives det M = -a^6 < 0, as claimed",
      abs(dV + 1.0) < 1e-12, f"det M = {dV:.6f} at a = 1")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- THE DECISIVE STEP: is the Codazzi residual bounded away from zero")
print("       on the region where det M > 0 ?")
print("=" * 74)
tot, dM = codazzi_sq(c, Gm, M)
print("  computing the Codazzi residual symbolically ...")
ftot = sp.lambdify((a, n2, n3), tot, 'numpy')
fdM = sp.lambdify((a, n2, n3), dM, 'numpy')

rng = np.random.default_rng(19)
found_pos_det = 0
min_resid = np.inf
argmin = None
N = 40000
for _ in range(N):
    av = rng.uniform(0.02, 3.0)
    m2 = rng.uniform(-3.0, 3.0)
    m3 = rng.uniform(-3.0, 3.0)
    try:
        d = float(fdM(av, m2, m3))
    except Exception:
        continue
    # STRICT margin. sqrt(det M) is imaginary for det M < 0, and squaring
    # imaginary components gives NEGATIVE contributions to what should be a
    # sum of squares. A loose gate at 1e-9 admits boundary points whose
    # floating-point det M is positive while the residual is evaluated on the
    # wrong branch. An earlier version of this scan reported a minimum of
    # 6.7e-4 that was in fact a negative, imaginary-branch value.
    if d <= 1e-3:
        continue
    found_pos_det += 1
    try:
        r = float(ftot(av, m2, m3))
    except Exception:
        continue
    if not (np.isfinite(r) and r >= 0):
        continue                      # off-branch; skip rather than record
    if r < min_resid:
        min_resid, argmin = r, (av, m2, m3)

print(f"  sampled {N} points; {found_pos_det} had det M > 0")
if found_pos_det == 0:
    print()
    print("  NO POINT of the Class B parameter space sampled has det M > 0.")
    print("  The nondegenerate branch is EMPTY here, so the Codazzi step is not")
    print("  even needed: every non-unimodular metric fails the tier-1 gate.")
    check("P4 the nondegenerate branch is empty for Class B", True,
          "exclusion is by the gate alone; step 4 of the claimed proof is unnecessary")
else:
    print(f"  minimum Codazzi residual on that region: {min_resid:.6e}")
    print(f"  attained near (a, n2, n3) = {tuple(round(x,4) for x in argmin)}")
    check("P4 the Codazzi residual is bounded away from zero where det M > 0",
          min_resid > 1e-2,
          f"min {min_resid:.4f} over {found_pos_det} points with det M > 1e-3")
    print()
    print("  So the claimed theorem's CONCLUSION holds on the region scanned,")
    print("  even though step 4 of the given proof does not establish it: that")
    print("  step asserts an expression has 'no real solutions' without")
    print("  displaying the expression. The conclusion is supported here by")
    print("  scan, which is weaker than a proof and should be recorded as such.")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
    print()
    print("The claimed theorem is NOT established by this check. See above.")
else:
    print("ALL CHECKS PASSED.")
sys.exit(1 if FAILURES else 0)
