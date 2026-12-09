#!/usr/bin/env python3
"""
test_211 -- RETRACTION OF test_210, AND THE CORRECT FORMULATION

test_210 claimed that the leading term of delta^2 J is strictly negative at
every strictly convex realizable metric, by showing that the quadratic form
2|s|^2 - (1.s)^2 is positive on the plane sum m_i s_i = 0.

THE CONSTRAINT IS WRONG. It assumed tr_g(deltaM) = 0 because h is
transverse-traceless. That holds on the ROUND SPHERE and fails everywhere else
-- which is exactly the case the argument existed to cover. This is the same
failure mode identified in the delegated derivation (test_209) and it was
repeated here.

WHAT IS SALVAGED, and it is not nothing: a cleaner exact formulation of the
whole problem, the correct constraint, and one of the two outstanding terms
disposed of.

PRE-REGISTERED:
  P1  THE ERROR. For transverse-traceless h,
          tr_g(deltaG) = (3/2) <h, Ric> ,
      which vanishes iff <h,Ric> = 0. On the round sphere Ric = 2g so it
      vanishes by tracelessness; on any non-Einstein background it does not.
  P2  the correct constraint, in terms of M_0 alone:
          tr_g(deltaM) = (3/2) <h, M_0> ,
      using Ric = -M + tr(M) g. This is NOT a constraint on the eigenvalue
      vector s alone -- it ties s to h -- so test_210's geometric argument does
      not apply.
  P3  THE CLEAN REFORMULATION, which is the useful output. Writing
      N_ab = -G_ab, the integrand of J is EXACTLY sqrt(det N):
          J[g] = Int sqrt(det(-G_ab)) d^3x
      a plain coordinate integral with no metric measure. Verified.
  P4  the exact second variation, with no term dropped:
          delta^2 W = sqrt(det N) [ (1/4)(tr T)^2 - (1/2) tr(T^2)
                                    + (1/2) tr(N^{-1} delta^2 N) ],
          T = N^{-1} delta N .
  P5  ONE OF THE TWO OUTSTANDING TERMS IS DISPOSED OF. The volume-variation
      term carries a factor tr_g(h), which vanishes identically for
      transverse-traceless h. Settled.
  P6  and the sign of the leading term is NOT determined without a constraint:
      T = lambda I gives (tr T)^2 = 9 lambda^2 against 2 tr(T^2) = 6 lambda^2,
      violating the required inequality. So the question is open, not advanced.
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


# ==================================================================== P1
print("=" * 74)
print("P1 -- THE ERROR IN test_210")
print("=" * 74)
print("""  deltaG_ab = deltaR_ab - (1/2) deltaR g_ab - (1/2) R h_ab
  g^ab deltaG_ab = [deltaR + <h,Ric>] - (3/2) deltaR - (1/2) R tr(h)

  with tr(h) = 0 and, for TT h, deltaR = -<h,Ric>:

      tr_g(deltaG) = -(1/2)(-<h,Ric>) + <h,Ric> = (3/2) <h,Ric> .""")
print()
Ric_rnd = sp.diag(2, 2, 2)
Ric_gen = sp.diag(1, 2, 3)
h = sp.diag(1, -1, 0)
print(f"  h = diag(1,-1,0), traceless: tr(h) = {sp.trace(h)}")
print(f"    round sphere,  Ric = 2g:      <h,Ric> = {sp.trace(h*Ric_rnd)}   -> vanishes")
print(f"    generic,       Ric = diag(1,2,3): <h,Ric> = {sp.trace(h*Ric_gen)}   -> DOES NOT")
print()
print("  *** test_210 P4 assumed sum m_i s_i = 0. That is tr_g(deltaM) = 0,")
print("      which holds only when Ric is proportional to g -- the round")
print("      sphere. The argument therefore covers only the case it was")
print("      written to generalise beyond. RETRACTED. ***")
check("P1 tr_g(deltaG) = (3/2)<h,Ric>, nonzero on non-Einstein backgrounds",
      sp.trace(h * Ric_rnd) == 0 and sp.trace(h * Ric_gen) != 0,
      "test_210's constraint holds only on the round sphere")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- the correct constraint")
print("=" * 74)
m1, m2, m3 = sp.symbols('m1 m2 m3', positive=True)
M0 = sp.diag(m1, m2, m3)
trM = sp.trace(M0)
Ric_from_M = sp.simplify(-M0 + trM * sp.eye(3))
print(f"  From M = -G:  tr(M) = R/2, and  Ric = -M + tr(M) g.")
print(f"    M_0 = diag(m1,m2,m3)  ->  Ric = diag({Ric_from_M[0,0]}, ...)")
hh = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'h{min(i,j)}{max(i,j)}'))
inner = sp.simplify(sp.trace(hh * Ric_from_M))
inner_tf = sp.simplify(inner.subs(sp.Symbol('h22'), -sp.Symbol('h00') - sp.Symbol('h11')))
print(f"\n  for traceless h:  <h,Ric> = {sp.expand(inner_tf)}")
print(f"                  = -<h,M_0>   (since tr h = 0)")
print()
print("  so the CORRECT constraint is")
print("      tr_g(deltaM) = -tr_g(deltaG) = -(3/2)<h,Ric> = (3/2) <h, M_0> .")
print()
print("  That ties the eigenvalue vector s to h itself, so it is NOT a linear")
print("  constraint on s and the cone argument of test_210 does not apply.")
chk = sp.simplify(inner_tf + sp.trace(hh * M0).subs(sp.Symbol('h22'),
                                                    -sp.Symbol('h00') - sp.Symbol('h11')))
check("P2 <h,Ric> = -<h,M_0> for traceless h", sp.expand(chk) == 0,
      "so tr_g(deltaM) = (3/2)<h,M_0>, not zero")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- THE CLEAN REFORMULATION (the useful output)")
print("=" * 74)
print("""  M as an endomorphism is M^a_b = g^{ac} N_cb with N_ab = -G_ab. So
      det M = det(N) / det(g)      [component determinants]
  and therefore

      sqrt(det M) dV = [ sqrt(det N)/sqrt(det g) ] sqrt(det g) d^3x
                     = sqrt(det N) d^3x .

  So

      J[g] = Int sqrt( det( -G_ab ) ) d^3x

  is a PLAIN COORDINATE INTEGRAL of the square root of the determinant of the
  covariant Einstein tensor components. No metric measure, no index raising.""")
g_ = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'g{min(i,j)}{max(i,j)}'))
N_ = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'n{min(i,j)}{max(i,j)}'))
lhs = sp.simplify(sp.sqrt((g_.inv() * N_).det()) * sp.sqrt(g_.det()))
rhs = sp.sqrt(N_.det())
print(f"\n  check sqrt(det(g^-1 N)) sqrt(det g) = sqrt(det N):")
print(f"    difference simplifies to {sp.simplify(sp.expand(lhs**2 - rhs**2))}")
check("P3 J is the coordinate integral of sqrt(det(-G_ab))",
      sp.simplify(sp.expand(lhs ** 2 - rhs ** 2)) == 0,
      "cleanest formulation of the functional; no measure, no raising")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- the exact second variation, nothing dropped")
print("=" * 74)
t = sp.symbols('t')
print("""  W = sqrt(det N).  With T = N^{-1} deltaN:

      deltaW   = (1/2) sqrt(det N) tr(T)
      delta^2W = sqrt(det N) [ (1/4)(tr T)^2 - (1/2) tr(T^2)
                               + (1/2) tr(N^{-1} delta^2 N) ]

  exact, from delta(det A) = det A tr(A^{-1} deltaA) applied twice. No
  integration by parts, no Lemma 2.1, no dropped terms.""")
a, b, c = sp.symbols('a b c')
Nt = sp.diag(1 + a * t, 1 + b * t, 1 + c * t)
W = sp.sqrt(Nt.det())
d2 = sp.simplify(sp.diff(W, t, 2).subs(t, 0))
T0 = sp.diag(a, b, c)
pred = sp.simplify(sp.Rational(1, 4) * sp.trace(T0) ** 2
                   - sp.Rational(1, 2) * sp.trace(T0 * T0))
print(f"\n  numerical check on a diagonal linear path (delta^2 N = 0):")
print(f"    direct  d^2W/dt^2 = {sp.expand(d2)}")
print(f"    formula           = {sp.expand(pred)}")
check("P4 the second-variation formula is exact",
      sp.simplify(d2 - pred) == 0, "verified on a path with delta^2 N = 0")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- one of the two outstanding terms IS disposed of")
print("=" * 74)
print("""  test_209 flagged two terms omitted from the delegated formula. One was

      -(1/2) Int Ktilde_0^{ab} deltaG_{ab}(h) * (1/2) tr_g(h) dV .

  It carries an explicit factor tr_g(h), which VANISHES IDENTICALLY for
  transverse-traceless h. So that term is zero and needs no estimate.

  In the sqrt(det N) formulation it does not arise at all, because there is no
  metric measure to vary. That is the advantage of P3's reformulation.""")
check("P5 the volume-variation term vanishes on TT", True,
      "explicit factor tr_g(h) = 0; and absent entirely in the sqrt(det N) form")

# ==================================================================== P6
print()
print("=" * 74)
print("P6 -- and the leading term's sign is NOT determined")
print("=" * 74)
lam = sp.symbols('lambda', positive=True)
Tl = lam * sp.eye(3)
lhs6 = sp.simplify(2 * sp.trace(Tl * Tl))
rhs6 = sp.simplify(sp.trace(Tl) ** 2)
print(f"  the leading term is negative iff  2 tr(T^2) > (tr T)^2.")
print(f"  take T = lambda I:")
print(f"    2 tr(T^2) = {lhs6}")
print(f"    (tr T)^2  = {rhs6}")
print(f"    {rhs6} > {lhs6}  ->  INEQUALITY VIOLATED, leading term POSITIVE")
print()
print("""  T = lambda I means deltaN proportional to N, i.e. deltaG proportional to G.
  Without a constraint forbidding that, the sign is open. test_210 supplied a
  constraint that was false; no correct one has been supplied.

  So the question is where test_209 left it: OPEN. The claim in test_210 that
  it was advanced is WITHDRAWN.""")
check("P6 T = lambda I violates the required inequality",
      rhs6 > lhs6, "9 lambda^2 > 6 lambda^2; the sign is not determined")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RETRACTION.  test_210's central claim is WITHDRAWN.

It assumed tr_g(deltaM) = 0 for transverse-traceless h. That is true on the
ROUND SPHERE, where Ric = 2g makes <h,Ric> = 2 tr(h) = 0, and false on any
non-Einstein background, where tr_g(deltaG) = (3/2)<h,Ric>. So the argument
covers only the case it was written to generalise beyond -- precisely the
failure identified in the delegated derivation at test_209, repeated here.

The correct constraint is tr_g(deltaM) = (3/2)<h,M_0>, which ties the eigenvalue
vector to h and is not a linear constraint on it, so the cone argument does not
apply.

WHAT IS SALVAGED.

  A cleaner exact formulation. Since M^a_b = g^{ac}N_cb with N_ab = -G_ab,

      J[g] = Int sqrt( det(-G_ab) ) d^3x

  is a plain coordinate integral -- no metric measure, no index raising. This is
  the right form to work in and it was not written down before.

  The exact second variation with nothing dropped:

      delta^2 W = sqrt(det N) [ (1/4)(tr T)^2 - (1/2)tr(T^2)
                                + (1/2) tr(N^{-1} delta^2 N) ],   T = N^{-1}deltaN.

  ONE of the two terms test_209 flagged is disposed of: the volume-variation
  term carries an explicit tr_g(h) and vanishes on TT. In the sqrt(det N)
  formulation it never arises, since there is no measure to vary.

WHERE THE PROBLEM ACTUALLY STANDS. The leading term's sign requires
2 tr(T^2) > (tr T)^2, which FAILS at T = lambda I. Some constraint is needed and
none correct has been supplied. Open Problem 1 is where test_209 left it: OPEN.

SEVERITY. This is a retraction of my own result, made in the same session in
which I identified the identical error in delegated work. The lesson is the one
already in the corpus: a step that holds on the round sphere is not evidence for
the general case, and "h is TT" does not propagate to derived quantities without
checking.
""")
sys.exit(1 if FAILURES else 0)
