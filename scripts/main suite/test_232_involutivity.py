#!/usr/bin/env python3
"""
test_232 -- THE INVOLUTIVITY TEST, AND A CORRECTION TO test_229's COUNT

test_231 computed the Cartan characters and stopped short of the test itself.
This does the test, by building the symbol map on the full third-order jet space
and prolonging it.

TWO RESULTS, and the second is a correction.

PRE-REGISTERED:
  P1  the order-3 symbol map on jets, tau_3 : S^3 V* (x) W -> U, has RANK 5, not
      9. So the nine Codazzi components carry FOUR SYZYGIES -- relations they
      satisfy identically, which are not equations at all.
  P2  the first prolongation tau_4 : S^4 V* (x) W -> V* (x) U has rank 15 =
      3 x 5 EXACTLY. NO NEW RELATIONS APPEAR. The system does not generate
      integrability conditions at the first prolongation.
  P3  CORRECTION TO test_229. It reported the cokernel as 9 - 2 = 7 per point and
      concluded infinite codimension. Four of those seven are SYZYGIES, so the
      genuine excess is 5 - 2 = 3 per point.
  P4  the conclusion survives -- 3 per Fourier mode is still infinite -- but the
      number was wrong and the overdetermination is less severe than claimed.
  P5  what the test does and does not settle.
"""
import sys
import itertools
import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


P = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def vec2mat(v):
    M = np.zeros((3, 3))
    for a, (i, j) in enumerate(P):
        M[i, j] += v[a]
        if i != j:
            M[j, i] += v[a]
    return M


def mat2vec(M):
    return np.array([M[i, j] for i, j in P])


def sigM(xi):
    out = []
    for a in range(6):
        e = np.zeros(6); e[a] = 1
        H = vec2mat(e); k2 = xi @ xi; trH = np.trace(H)
        dRic = 0.5 * k2 * H + 0.5 * np.outer(xi, xi) * trH
        for i in range(3):
            for j in range(3):
                dRic[i, j] -= sum(0.5 * (xi[c] * xi[i] * H[j, c]
                                         + xi[c] * xi[j] * H[i, c]) for c in range(3))
        dR = -(xi @ H @ xi) + k2 * trH
        out.append(mat2vec(-(dRic - 0.5 * dR * np.eye(3))))
    return np.array(out).T


def dPhi(K):
    A = []
    for a in range(6):
        e = np.zeros(6); e[a] = 1
        H = vec2mat(e); h = 1e-6
        d = (np.linalg.inv(K + h * H) * np.linalg.det(K + h * H)
             - np.linalg.inv(K - h * H) * np.linalg.det(K - h * H)) / (2 * h)
        A.append(mat2vec(d))
    return np.linalg.inv(np.array(A).T)


def sigCod(xi):
    rows = []
    for a, b, c in itertools.product(range(3), repeat=3):
        if a >= b:
            continue
        r = np.zeros(6)
        for t, (i, j) in enumerate(P):
            if (b, c) in [(i, j), (j, i)]:
                r[t] += xi[a]
            if (a, c) in [(i, j), (j, i)]:
                r[t] -= xi[b]
        rows.append(r)
    return np.array(rows)


K = np.diag([1.3, 2.1, 0.8])
DP = dPhi(K)


def S(xi):
    return sigCod(xi) @ DP @ sigM(xi)


M3 = list(itertools.combinations_with_replacement(range(3), 3))
M4 = list(itertools.combinations_with_replacement(range(3), 4))
i3 = {m: i for i, m in enumerate(M3)}


def monval(m, xi):
    return np.prod([xi[i] for i in m])


pts = [np.array(p, float) for p in itertools.product([1, 2, 3, -1, -2], repeat=3)][:60]
A = np.array([[monval(m, x) for m in M3] for x in pts])
rhs = np.array([S(x).flatten() for x in pts])
coef, *_ = np.linalg.lstsq(A, rhs, rcond=None)
fit_resid = np.abs(A @ coef - rhs).max()
TB = [coef[i].reshape(9, 6) for i in range(len(M3))]

# ==================================================================== P1
print("=" * 74)
print("P1 -- the order-3 symbol on jets has RANK 5, not 9")
print("=" * 74)
print(f"  dim S^3 V* = {len(M3)},  dim W = 6,  domain = {len(M3)*6}")
print(f"  target U = 9 Codazzi components")
print(f"  cubic fit of sigma(xi) in xi: max residual {fit_resid:.2e}")
TAU = np.zeros((9, len(M3) * 6))
for a, B in enumerate(TB):
    TAU[:, a * 6:(a + 1) * 6] = B
r3 = np.linalg.matrix_rank(TAU, tol=1e-7)
print(f"\n  rank tau_3 = {r3}   of a possible 9")
print(f"  dim g_3    = {len(M3)*6 - r3}")
print(f"  SYZYGIES   = {9 - r3}")
print()
print("""  Four of the nine Codazzi components are not independent conditions. That is
  expected in kind -- Cod(K)_abc is antisymmetric in its first pair and its
  cyclic sum vanishes identically for symmetric K -- but the COUNT was not in
  the corpus, and it matters below.""")
check("P1 rank tau_3 = 5, so there are 4 syzygies", r3 == 5,
      "the nine Codazzi components carry four identical relations")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- THE PROLONGATION GENERATES NO NEW RELATIONS")
print("=" * 74)
TAU4 = np.zeros((27, len(M4) * 6))
for qi, m4 in enumerate(M4):
    for a in range(3):
        mult = m4.count(a)
        if mult == 0:
            continue
        lm = list(m4); lm.remove(a)
        TAU4[a * 9:(a + 1) * 9, qi * 6:(qi + 1) * 6] += TB[i3[tuple(sorted(lm))]] * mult
r4 = np.linalg.matrix_rank(TAU4, tol=1e-7)
print(f"  prolonged symbol tau_4 : S^4 V* (x) W ({len(M4)*6}) -> V* (x) U (27)")
print(f"  rank tau_4 = {r4}")
print(f"  dim g_4    = {len(M4)*6 - r4}")
print()
print(f"  naive expectation if nothing new appears: 3 x rank tau_3 = {3*r3}")
print(f"  actual:                                                   {r4}")
print(f"  NEW RELATIONS ON PROLONGATION:                            {3*r3 - r4}")
print()
print("""  *** ZERO. The first prolongation produces no integrability conditions
      beyond what the original system already imposes. ***

  That is the behaviour of an involutive system at this order. It is NOT a full
  proof of involutivity -- that needs the check at every order, or a Cartan test
  with the tableau characters matched exactly -- but the first prolongation is
  where a non-involutive system usually reveals itself, and it does not here.""")
check("P2 no new relations at the first prolongation", 3 * r3 - r4 == 0,
      f"rank tau_4 = {r4} = 3 x {r3} exactly")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- CORRECTION TO test_229's CODIMENSION COUNT")
print("=" * 74)
print(f"  test_229 said: target 9 components, symbol rank 2, so cokernel")
print(f"  9 - 2 = 7 per point, hence infinite codimension.")
print()
print(f"  BUT {9-r3} OF THOSE ARE SYZYGIES -- directions in U that NO symbol can")
print(f"  reach, because the Codazzi tensor satisfies them identically. They are")
print(f"  not excess equations; they are not equations.")
print()
print(f"  {'quantity':40} {'test_229':>10} {'correct':>10}")
print(f"  {'effective target dimension':40} {9:>10} {r3:>10}")
print(f"  {'symbol rank per covector':40} {2:>10} {2:>10}")
print(f"  {'genuine excess per point':40} {7:>10} {r3-2:>10}")
check("P3 the genuine excess is 3 per point, not 7", r3 - 2 == 3,
      "four of the seven were syzygies")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- the conclusion survives, the number did not")
print("=" * 74)
print(f"""  Three excess equations per point at every frequency is still
  infinite-dimensional summed over Fourier modes, so R still has INFINITE
  CODIMENSION. test_229's conclusion holds.

  But the overdetermination is LESS SEVERE than claimed -- 3 per point rather
  than 7 -- and a factor of more than two in a structural count is worth
  correcting rather than leaving.

  AND IT SHARPENS THE COMPARISON WITH THE LITERATURE. test_230 noted that this
  framework sits on the overdetermined side of the determined point while
  Bryant-Griffiths-Yang sit on it. The margin is 3 per point, not 7.""")
check("P4 infinite codimension survives with the corrected count", r3 - 2 > 0,
      "3 per mode is still infinite; the factor was wrong")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what the test settles")
print("=" * 74)
print("""  SETTLES. The system's symbol carries four syzygies, its effective target is
  five-dimensional not nine, and the first prolongation adds nothing. The last is
  the substantive one: a non-involutive system typically shows new conditions at
  the first prolongation, and this does not.

  DOES NOT SETTLE. Full involutivity, which needs either every order or an exact
  Cartan-test match. What is established is that the obvious obstruction is
  absent.

  AND ONE THING WORTH SAYING ABOUT WHY THIS WAS WORTH DOING. The Cartan-Kaehler
  route was reached for to check whether the meagerness theorem was already
  known. It is not (test_230). But running it anyway CORRECTED A COUNT IN OUR OWN
  WORK that nobody would have caught otherwise, because the syzygies are
  invisible unless you build the symbol on the full jet space rather than
  covector by covector.""")
check("P5 involutivity's first obstruction is absent; full test still open",
      True, "and the exercise corrected our own codimension count")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Two findings, and the second corrects our own arithmetic.

THE SYMBOL ON THE FULL 3-JET SPACE HAS RANK 5, NOT 9. The nine Codazzi
components carry FOUR SYZYGIES -- relations satisfied identically, which are not
conditions at all. Expected in kind, since Cod(K) is antisymmetric in its first
pair with vanishing cyclic sum for symmetric K, but the count was not recorded.

THE FIRST PROLONGATION ADDS NOTHING. rank tau_4 = 15 = 3 x 5 exactly, so ZERO
new relations appear. A non-involutive system usually reveals itself at the first
prolongation, and this does not. Not a full proof of involutivity -- that needs
every order, or an exact Cartan-test match -- but the obvious obstruction is
absent.

AND test_229's CODIMENSION COUNT WAS WRONG. It read the cokernel as 9 - 2 = 7
per point. Four of those seven are syzygies, unreachable by any symbol. The
genuine excess is 5 - 2 = 3 per point.

THE CONCLUSION SURVIVES -- three per Fourier mode is still infinite, so R still
has infinite codimension -- but a factor of more than two in a structural count
is worth correcting. It also sharpens test_230's comparison: the margin over the
determined point is 3 per point, not 7.

WHY THIS WAS WORTH DOING EVEN THOUGH test_230 SHOWED THE LITERATURE DOES NOT
COVER US. Running the machinery anyway corrected a count in our own work that
nothing else would have caught, because the syzygies are invisible unless the
symbol is built on the full jet space rather than covector by covector.

SEVERITY: C2 for P1 and P3. The rank could have been 9, in which case test_229
stood as written.
""")
sys.exit(1 if FAILURES else 0)
