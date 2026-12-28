#!/usr/bin/env python3
"""
test_256 -- THE KERNEL DEFINES THE METRIC, EXACTLY (A1-remainder and A5)

SUPERSEDES test_251 P1, P2, P4 and P5. test_251 stays as run; old papers cite it.

QUOTED VERBATIM, the results this test revisits:
  derivation Proposition 34k.1: "With matter stress T present the corrugation
    operator is -d_i(K^ij d_j) with K^ij = sigma delta^ij + T^ij. That is
    Laplace-Beltrami for a metric whose inverse is proportional to K, so to first
    order g_ij ~ (1/sigma)(delta_ij - T_ij/sigma)."
  test_251 P1: "-d_i(K^ij d_j) with K = sigma delta + T IS LAPLACE-BELTRAMI for a
    metric with inverse proportional to K. So T does not ADD to the operator --
    IT DEFINES THE METRIC, g_ij ~ (1/sigma)(delta_ij - T_ij/sigma)."

WHY IT SUPERSEDES test_251:
  * test_251 P1 inverted a 2x2 matrix. That is not the Laplace-Beltrami identity,
    and d = 2 is the one dimension in which the identity cannot hold unless
    det K = 1. P1 here tests the identity itself.
  * test_251 P2, P4 and P5 were check(name, True): they could not fail. P4 here
    gates on the arithmetic it prints. P2 gates on the measure facts its
    conclusion depends on, and the conclusion is printed as STATED, NOT TESTED.
    P5 is printed as STATED, NOT TESTED.
  * test_251 P3 (A4) is not carried over; see test_255.

DIMENSION. The corrugation f is a field on the 4D stage (§34j: "f is a
four-dimensional field"), so the operator acts in d = 4 and d = 4 is the physical
case. The leaf is 3D. The d = 3 runs and the d = 2 control check the general-d
identity only; they are not a claim about the leaf.

WHAT STANDS, AND IS SHARPER: T does not add a term to the corrugation operator; it
defines the metric the corrugation propagates on. That holds exactly, not only to
first order. There is one metric, and matter and the selected geometry are
coupled through it.

PRE-REGISTERED:
  P1  A1-remainder. -d_i(K^ij d_j f) = -sqrt(g) Delta_g f exactly iff
      K^ij = sqrt(g) g^ij, i.e.   g_ij = (det K)^(1/(d-2)) (K^-1)_ij.
        P1a  the algebraic identity sqrt(det g) g^-1 = K, d = 3 and d = 4
        P1b  the operator identity with a position-dependent K, d = 3 and d = 4
        P1c  d = 2 control: det(sqrt(g) g^-1) = 1 for every g, so a K with
             det K != 1 has no Laplace-Beltrami metric
        P1d  first order in d = 4, K = sigma delta + T:
                 g = sigma [ delta - (T - (1/2) delta trT)/sigma ]
             -- the trace-reversed combination, as a contact term (algebraic
             in T, no Green function: derivation Remark 34k.4)
        P1e  the formula quoted in test_251 P1 and derivation §34k.1,
             (1/sigma)(delta - T/sigma), is K^-1, the SYMBOL metric h. It is
             the Laplace-Beltrami metric only up to the conformal factor
             (det K)^(1/2); they differ at first order by the trace term
  P2  The measure facts that "G is unchanged by T" depends on (d = 4):
        P2a  det g = det K, so sqrt(g) = (det K)^(1/2)
        P2b  h = K^-1 = g / sqrt(g)
        P2c  the a_0 density is sqrt(g) = (det K)^(1/2) for a measure that is
             covariant in g, and sqrt(h) = (det K)^(-1/2) for the flat d^4x
             measure; their first-order dependence on tr T has opposite sign
      STATED, NOT TESTED: c_1 is universal for Laplace-Beltrami, so G is
      unchanged by T IF the corrugation measure is covariant in g. With the
      flat d^4x measure the heat kernel's metric is h, and the conformal
      factor and an E-term enter. Which measure the corrugation integral uses
      is part of the open item on how Lambda and G correspond to the measure.
  P4  A5. (16 pi^2 sigma)^(1/4) = sqrt(6 pi) at sigma = 9/4, and the converse,
      computed symbolically. The match pairs a sharp three-momentum cutoff
      (the ceiling, test_245) with a proper-time cutoff (G_4 = 6 pi/Lambda^2,
      test_205, N = 2); whether one regulator for both gives the same sigma is
      open (TODO, the Lambda/G item). P4 checks the arithmetic only.
  P5  STATED, NOT TESTED: given the field content, the gravity sector has zero
      free parameters. A counting statement, conditional on the field content.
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


def stated(name, detail=""):
    print(f"[STATED, NOT TESTED] {name}" + (f"   ({detail})" if detail else ""), flush=True)


sig, e = sp.symbols('sigma epsilon', positive=True)


def generic_T(d):
    T = sp.zeros(d, d)
    for i in range(d):
        for j in range(i, d):
            T[i, j] = T[j, i] = sp.Symbol(f'T{i}{j}')
    return T


def rational_point(d):
    pt = {sp.Symbol(f'T{i}{j}'): sp.Rational((3 * i + 5 * j) % 7 + 1, 11)
          for i in range(d) for j in range(i, d)}
    pt.update({sig: sp.Rational(9, 4), e: sp.Rational(1, 3)})
    return pt


# ==================================================================== P1
print("=" * 74)
print("P1 -- A1 REMAINDER: THE KERNEL DEFINES THE METRIC, AND WHICH METRIC")
print("=" * 74)
print("""  -d_i(K^ij d_j f) = -sqrt(g) Delta_g f  exactly iff  K^ij = sqrt(g) g^ij.
  Taking determinants, det K = sqrt(g)^d / det g = sqrt(g)^(d-2), so

      g_ij = (det K)^(1/(d-2)) (K^-1)_ij .
""")

# P1a -- algebraic identity, exact arithmetic at random rational K (positive definite)
ok1a = True
rq = __import__('random').Random(3)
for d in (3, 4):
    zero_all = True
    for _ in range(5):
        A = sp.Matrix(d, d, lambda i, j: sp.Rational(rq.randint(-9, 9), 7))
        K = A.T * A + sp.eye(d)                       # symmetric positive definite
        g = sp.root(K.det(), d - 2) * K.inv()
        resid = sp.sqrt(g.det()) * g.inv() - K
        zero_all &= all(sp.simplify(q) == 0 for q in resid)
    print(f"  d = {d}: sqrt(det g) g^-1 - K = 0 at 5 random rational K, exact arithmetic: {zero_all}")
    ok1a &= zero_all
check("P1a sqrt(det g) g^-1 = K for g = (det K)^(1/(d-2)) K^-1, d = 3, 4", ok1a)

# P1b -- the operator identity with a position-dependent K. Delta_g is built from
# the Christoffel symbols of g, NOT from the divergence form with K, so the check
# does not presuppose the identity. Evaluated at random points to 40 digits.
import random
import mpmath as mp
mp.mp.dps = 40


def operator_residual(d, Kx, X, fexpr, metric, npts=4, seed=7):
    detK = Kx.det()
    if metric == 'LB':
        g = (detK ** sp.Rational(1, d - 2) / detK) * Kx.adjugate()   # (det K)^(1/(d-2)) K^-1
    else:
        g = Kx.adjugate() / detK                                       # K^-1, the symbol metric
    dg = [g.diff(a) for a in X]
    Lf = -sum(sp.diff(Kx[i, j] * sp.diff(fexpr, X[j]), X[i]) for i in range(d) for j in range(d))
    grad = [sp.diff(fexpr, a) for a in X]
    hess = [[sp.diff(fexpr, a, b) for b in X] for a in X]
    rnd, worst = random.Random(seed), mp.mpf(0)
    for _ in range(npts):
        p = {a: sp.Rational(rnd.randint(-50, 50), 100) for a in X}
        ev = lambda q: mp.mpf(sp.N(q.subs(p), 45))
        G = mp.matrix([[ev(g[i, j]) for j in range(d)] for i in range(d)])
        dG = [mp.matrix([[ev(dg[k][i, j]) for j in range(d)] for i in range(d)]) for k in range(d)]
        Gi, sqrtg = G ** -1, mp.sqrt(mp.det(G))
        Gam = [[[sum(Gi[k, l] * (dG[i][l, j] + dG[j][l, i] - dG[l][i, j]) for l in range(d)) / 2
                 for j in range(d)] for i in range(d)] for k in range(d)]
        gr = [ev(q) for q in grad]
        he = [[ev(hess[i][j]) for j in range(d)] for i in range(d)]
        LB = sum(Gi[i, j] * (he[i][j] - sum(Gam[k][i][j] * gr[k] for k in range(d)))
                 for i in range(d) for j in range(d))
        lhs = ev(Lf)
        worst = max(worst, abs(lhs + sqrtg * LB) / (abs(lhs) + 1))
    return worst


x, y, z, w = sp.symbols('x y z w', real=True)
K3x = sp.Matrix([[2 + x**2, x * y / 3, 0], [x * y / 3, 3 + z, y / 5], [0, y / 5, 1 + y**2]])
K4x = sp.Matrix([[2 + x**2, x * y / 3, 0, w / 7], [x * y / 3, 3 + z**2, y / 5, 0],
                 [0, y / 5, 1 + y**2, x / 4], [w / 7, 0, x / 4, 2 + w**2]])
f3 = sp.sin(x) * sp.exp(y) + x * z**2
f4 = sp.sin(x) * sp.exp(y) + x * z**2 * w + sp.cos(w * y)
r3 = operator_residual(3, K3x, (x, y, z), f3, 'LB')
r4 = operator_residual(4, K4x, (x, y, z, w), f4, 'LB')
r4s = operator_residual(4, K4x, (x, y, z, w), f4, 'symbol', npts=1)
print(f"  d = 3: max |L f + sqrt(g) Delta_g f| / (|L f| + 1), g = (det K) K^-1      = {mp.nstr(r3, 3)}")
print(f"  d = 4: same, g = (det K)^(1/2) K^-1                                    = {mp.nstr(r4, 3)}")
print(f"  d = 4 control, g = K^-1 (the symbol metric)                            = {mp.nstr(r4s, 3)}")
ok1b = r3 < 1e-30 and r4 < 1e-30 and r4s > 1e-3
check("P1b the operator IS -sqrt(g) Delta_g for g = (det K)^(1/(d-2)) K^-1, "
      "and is NOT for g = K^-1", ok1b, "Christoffel-built Delta_g, position-dependent K")

# P1c -- d = 2 control
a_, b_, c_ = sp.symbols('a b c', positive=True)
g2 = sp.Matrix([[a_, b_], [b_, c_]])
det2 = sp.simplify((sp.sqrt(g2.det()) * g2.inv()).det())
print(f"  d = 2: det(sqrt(g) g^-1) = {det2} for EVERY g")
check("P1c d = 2 control: no Laplace-Beltrami metric unless det K = 1", det2 == 1,
      "the case the old P1 used")

# P1d, P1e -- first order in d = 4
d = 4
T = generic_T(d)
K = sig * sp.eye(d) + e * T
trT = T.trace()
gLB = K.det() ** sp.Rational(1, 2) * K.inv()
first = lambda M: M.applyfunc(lambda q: sp.expand(sp.series(q, e, 0, 2).removeO()))
gLB1 = first(gLB / sig)
target_LB = sp.eye(d) - e * (T - sp.Rational(1, 2) * trT * sp.eye(d)) / sig
ok1d = (gLB1 - target_LB).applyfunc(sp.simplify) == sp.zeros(d, d)
print(f"\n  d = 4, first order:  g / sigma = delta - (T - (1/2) delta trT)/sigma :  {ok1d}")
check("P1d first order in d = 4 is trace-reversed", ok1d, "contact term, algebraic in T")

h = K.inv()
h1 = first(h * sig)
ok_h = (h1 - (sp.eye(d) - e * T / sig)).applyfunc(sp.simplify) == sp.zeros(d, d)
conf = first(sp.Matrix([[K.det() ** sp.Rational(1, 2) / sig**2]]))[0, 0]
ok_conf = sp.simplify(conf - (1 + e * trT / (2 * sig))) == 0
ok_exact = (gLB - K.det() ** sp.Rational(1, 2) * h).applyfunc(sp.simplify) == sp.zeros(d, d)
print(f"  K^-1 = (1/sigma)(delta - T/sigma) to first order          :  {ok_h}")
print(f"  g = (det K)^(1/2) K^-1 exactly                            :  {ok_exact}")
print(f"  (det K)^(1/2) = sigma^2 (1 + trT/(2 sigma)) to first order :  {ok_conf}")
print("""
  So the formula in test_251 and §34k.1, (1/sigma)(delta - T/sigma), is K^-1: the SYMBOL
  metric. The Laplace-Beltrami metric is (det K)^(1/2) times it, and the trace
  reversal is that conformal factor at first order. They agree only when
  tr T = 0 (and up to the constant background normalisation).""")
check("P1e the earlier first-order formula is K^-1, conformal to g by (det K)^(1/2)",
      ok_h and ok_exact and ok_conf)

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- WHAT 'G IS UNCHANGED BY T' DEPENDS ON")
print("=" * 74)
pt = rational_point(4)
gn, Kn = gLB.subs(pt), K.subs(pt)
ok2a = sp.simplify(sp.nsimplify(gn.det() - Kn.det())) == 0
hn = Kn.inv()
ok2b = all(sp.simplify(sp.nsimplify(q)) == 0 for q in (hn - gn / sp.sqrt(gn.det())))
cov = first(sp.Matrix([[K.det() ** sp.Rational(1, 2)]]))[0, 0]
flat = first(sp.Matrix([[K.det() ** sp.Rational(-1, 2)]]))[0, 0]
ok2c = (sp.simplify(cov - sig**2 * (1 + e * trT / (2 * sig))) == 0
        and sp.simplify(flat - (1 - e * trT / (2 * sig)) / sig**2) == 0)
print(f"  det g = det K                                  :  {ok2a}")
print(f"  h = K^-1 = g / sqrt(g)                         :  {ok2b}")
print(f"  a_0 density, measure covariant in g: sqrt(g)   =  {sp.factor(cov)}")
print(f"  a_0 density, flat d^4x measure:      sqrt(h)   =  {sp.factor(flat)}")
check("P2a det g = det K in d = 4", ok2a)
check("P2b the symbol metric is h = g / sqrt(g)", ok2b)
check("P2c the a_0 density depends on tr T with opposite sign in the two measures", ok2c)
stated("P2 G is unchanged by T",
       "true for Laplace-Beltrami with a measure covariant in g; with the flat measure "
       "h, its conformal factor and an E-term enter -- part of the open Lambda/G item")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- A5: ONE HEAT KERNEL, ONE CUTOFF -- THE ARITHMETIC")
print("=" * 74)
Lc = (16 * sp.pi**2 * sig) ** sp.Rational(1, 4)
at94 = sp.simplify(Lc.subs(sig, sp.Rational(9, 4)) - sp.sqrt(6 * sp.pi))
solved = sp.solve(sp.Eq(16 * sp.pi**2 * sig, (sp.sqrt(6 * sp.pi))**4), sig)
print(f"  (16 pi^2 sigma)^(1/4) at sigma = 9/4  minus  sqrt(6 pi)  =  {at94}")
print(f"  (16 pi^2 sigma)^(1/4) = sqrt(6 pi)  solved for sigma    =  {solved}")
print("""
  The ceiling side is a sharp three-momentum cutoff (test_245); the G side is a
  proper-time cutoff with N = 2 (test_205). This checks the arithmetic only.
  Whether one regulator for both gives the same sigma is open.""")
check("P4 the ceiling equals sqrt(6 pi) exactly at sigma = 9/4, and only there",
      at94 == 0 and solved == [sp.Rational(9, 4)])

# ==================================================================== P5
print()
stated("P5 given the field content, the gravity sector has zero free parameters",
       "a_0, a_1, a_2 of one heat kernel with the ceiling as cutoff; conditional on the "
       "field content (section 4.4); a statement about counting, not agreement")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL GATED CHECKS PASSED.")
    print("""
RESULT.
A1 REMAINDER. With K = sigma delta + T the corrugation action
(1/2) Int K^ij d_i f d_j f IS the minimally coupled scalar action on
g = (det K)^(1/(d-2)) K^-1 -- exactly, not to first order. T does not add a term:
it defines the metric, and there is one metric. In d = 4 the first-order form is
trace-reversed, sigma[delta - (T - delta trT/2)/sigma], as a contact term. The
formula in test_251 and §34k.1, (1/sigma)(delta - T/sigma), is K^-1, the symbol metric;
the two differ by the conformal factor (det K)^(1/2).

Whether G is unchanged by T is not settled here: it holds for a measure covariant
in g and needs the conformal factor and an E-term for the flat measure. That is
part of the open item on how Lambda and G correspond to the measure.

A4. Not carried over from test_251; see test_255.

A5. The ceiling-heat-kernel identity at sigma = 9/4 is exact arithmetic. It pairs
two regulators; the single-scheme value is open.

SEVERITY. C0 for P1c, P2a, P2b, P4 (arithmetic and definitions); C1 for P1a,
P1b, P1d, P1e, P2c (classical identities, now actually computed). Nothing here
is evidence for the framework; it fixes what the corpus says the kernel does.
""")
sys.exit(1 if FAILURES else 0)
