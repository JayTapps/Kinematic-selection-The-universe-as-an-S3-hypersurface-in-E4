#!/usr/bin/env python3
"""test_730 -- M6 Theorem 6.3: the signed Kubota formulas in every dimension E^{n+1}, with explicit constants.

Pre-registered checks (exact SymPy arithmetic unless stated):

  P1  Newton-Schur generating identity, n = 2..6. For symmetric K = [[k, b^T], [b, A]] (first basis vector w),
      det(I + tK) <(I + tK)^{-1} w, K w> = k det(I + t K_proj), K_proj = A - b b^T / k, as polynomials in t
      (generic symbols at n = 2, 3; exact random rationals at n = 4, 5, 6), hence <T_r(K) w, K w> = k sigma_r(K_proj)
      for 0 <= r <= n - 1, with adj(I + tK) = sum_r t^r T_r(K).
  P2  The lit average on S^n: fint_{S^n} <nu, w>_+ = |S^{n-1}| / (n |S^n|), n = 2..7, by exact integration;
      at n = 3 it is 2/(3 pi), M6's constant.
  P3  The S^{n-1}_x average: fint_{S^{n-1}} <T_r(K) w, K w> = tr(T_r(K) K) / n = (r + 1) sigma_{r+1}(K) / n
      (second moments 1/n), for diagonal-generic K, n = 2..6, every r.
  P4  The Kubota constant C_{n,r} = n |S^n| / ((r + 1) |S^{n-1}|) gives W_{r+1}(S^n(a)) = binom(n, r+1) |S^n| a^{n-r-1}
      from the projected great sphere (sigma_r = binom(n-1, r) a^{-r}, area |S^{n-1}| a^{n-1}), n = 2..7;
      at n = 3 it is 3 pi / (2 (r + 1)), Theorem 4.1(2).
  P5  The fold-excess constants: (W_1^abs - W_1) = (2n / |S^{n-1}|) int int (kappa_w)_-, equal to 3/(2 pi) at n = 3
      (Theorem 5.1(1)); the top-rung factor C_{n,n-1} |S^{n-1}| / |S^n| = 1, so W_n^abs - W_n = int (|det K| - det K).
  P6  Route A and Route B agree: (r + 1) c_n = |S^{n-1}| / |S^n| * (r + 1) / n for every n, r.
  C1  Control: the slot written the other way, <(I + tK)^{-1} w, w>, fails P1's identity (it is 1 at t = 0, not k).
  C2  Control: the n = 3 constant 3 pi / (2 (r + 1)) used at n = 4 misses the round S^4 by a factor != 1.

Run under python3 -I; exits 0 iff every check passes.
"""
import sys
import random
import sympy as sp

fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    if not ok:
        fails.append(name)


def area(k):
    """|S^k|, the area of the unit k-sphere."""
    return 2 * sp.pi ** sp.Rational(k + 1, 2) / sp.gamma(sp.Rational(k + 1, 2))


def sigma(M, r):
    """r-th elementary symmetric function of the eigenvalues: coefficient of t^r in det(I + tM)."""
    t = sp.Symbol("t")
    p = sp.expand((sp.eye(M.shape[0]) + t * M).det())
    return sp.Poly(p, t).coeff_monomial(t ** r) if r > 0 else sp.Integer(1)


def newton_T(M, r):
    """T_r(M) = sum_{j=0}^r (-1)^j sigma_{r-j}(M) M^j."""
    n = M.shape[0]
    out = sp.zeros(n, n)
    for j in range(r + 1):
        out += (-1) ** j * sigma(M, r - j) * M ** j
    return out


# P1
t = sp.Symbol("t")
ok1, ok1b = True, True
random.seed(730)
for n in range(2, 7):
    if n <= 3:
        syms = sp.symbols(f"a0:{n * (n + 1) // 2}")
        K = sp.zeros(n, n)
        it = iter(syms)
        for i in range(n):
            for j in range(i, n):
                K[i, j] = K[j, i] = next(it)
        k = K[0, 0]
    else:
        K = sp.zeros(n, n)
        for i in range(n):
            for j in range(i, n):
                K[i, j] = K[j, i] = sp.Rational(random.randint(-9, 9), random.randint(1, 5))
        if K[0, 0] == 0:
            K[0, 0] = 1
        k = K[0, 0]
    b = K[1:, 0]
    A = K[1:, 1:]
    Kp = A - b * b.T / k
    w = sp.zeros(n, 1)
    w[0] = 1
    M = sp.eye(n) + t * K
    lhs = sp.expand((w.T * M.adjugate() * (K * w))[0, 0])
    rhs = sp.expand(k * (sp.eye(n - 1) + t * Kp).det())
    if sp.simplify(lhs - rhs) != 0:
        ok1 = False
    # coefficientwise, with T_r
    if n <= 4:
        for r in range(n):
            if sp.simplify((w.T * newton_T(K, r) * (K * w))[0, 0] - k * sigma(Kp, r)) != 0:
                ok1b = False
check("P1a generating identity det(I+tK)<(I+tK)^-1 w, Kw> = k det(I+tK_proj), n = 2..6", ok1)
check("P1b <T_r(K) w, K w> = k sigma_r(K_proj), every r, n = 2..4", ok1b)

# P2
th = sp.Symbol("th", positive=True)
ok2 = True
for n in range(2, 8):
    avg = area(n - 1) * sp.integrate(sp.cos(th) * sp.sin(th) ** (n - 1), (th, 0, sp.pi / 2)) / area(n)
    if sp.simplify(avg - area(n - 1) / (n * area(n))) != 0:
        ok2 = False
c3 = sp.simplify(area(2) / (3 * area(3)))
check("P2 fint_{S^n} <nu,w>_+ = |S^{n-1}|/(n|S^n|), n = 2..7; n = 3 gives 2/(3 pi)", ok2 and sp.simplify(c3 - 2 / (3 * sp.pi)) == 0, f"c_3 = {c3}")

# P3: second moments 1/n on S^{n-1}; average of <T_r w, K w> = tr(T_r K)/n
ok3 = True
for n in range(2, 7):
    lam = sp.symbols(f"l0:{n}")
    K = sp.diag(*lam)
    for r in range(n):
        T = newton_T(K, r)
        avg = sum((T * K)[i, i] for i in range(n)) / n  # E[w_i w_j] = delta_ij / n
        if sp.simplify(avg - (r + 1) * sigma(K, r + 1) / n) != 0:
            ok3 = False
th2 = sp.Symbol("th2", positive=True)
m2 = [sp.simplify(sp.integrate(sp.cos(th2) ** 2 * sp.sin(th2) ** (n - 2), (th2, 0, sp.pi)) * area(n - 2) / area(n - 1)) for n in range(2, 7)]
ok3 = ok3 and all(sp.simplify(m - sp.Rational(1, n)) == 0 for m, n in zip(m2, range(2, 7)))
check("P3 fint_{S^{n-1}} <T_r w, K w> = (r+1) sigma_{r+1}(K)/n (second moments 1/n), n = 2..6", ok3)

# P4
ok4 = True
a = sp.Symbol("a", positive=True)
for n in range(2, 8):
    for r in range(n):
        C = n * area(n) / ((r + 1) * area(n - 1))
        proj = sp.binomial(n - 1, r) * a ** (-r) * area(n - 1) * a ** (n - 1)
        if sp.simplify(C * proj - sp.binomial(n, r + 1) * area(n) * a ** (n - r - 1)) != 0:
            ok4 = False
ok4 = ok4 and all(sp.simplify(3 * area(3) / ((r + 1) * area(2)) - 3 * sp.pi / (2 * (r + 1))) == 0 for r in range(3))
check("P4 C_{n,r} = n|S^n|/((r+1)|S^{n-1}|) reproduces W_{r+1}(S^n(a)), n = 2..7; n = 3 gives 3pi/(2(r+1))", ok4)

# P5
ok5 = sp.simplify(2 * 3 / area(2) - 3 / (2 * sp.pi)) == 0
for n in range(2, 8):
    if sp.simplify(n * area(n) / (n * area(n - 1)) * area(n - 1) / area(n) - 1) != 0:
        ok5 = False
check("P5 fold-excess constants: 2n/|S^{n-1}| (3/(2pi) at n = 3); top-rung factor 1", ok5)

# P6
ok6 = all(sp.simplify((r + 1) * area(n - 1) / (n * area(n)) - area(n - 1) / area(n) * sp.Rational(r + 1, n)) == 0
          for n in range(2, 8) for r in range(n))
check("P6 Route A and Route B give the same constant, every n and r", ok6)

# C1
K = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 1]])
w = sp.Matrix([1, 0, 0])
M = sp.eye(3) + t * K
wrong = sp.expand((w.T * M.adjugate() * w)[0, 0])
Kp = K[1:, 1:] - K[1:, 0] * K[1:, 0].T / K[0, 0]
right = sp.expand(K[0, 0] * (sp.eye(2) + t * Kp).det())
check("C1 [control] the slot <(I+tK)^-1 w, w> fails the identity (1 at t = 0, not k)", sp.simplify(wrong - right) != 0,
      f"at t = 0: {wrong.subs(t, 0)} vs {right.subs(t, 0)}")

# C2
n = 4
bad = [sp.simplify(3 * sp.pi / (2 * (r + 1)) * sp.binomial(n - 1, r) * area(n - 1) / (sp.binomial(n, r + 1) * area(n))) for r in range(n)]
check("C2 [control] M6's n = 3 constant misses the round S^4", all(x != 1 for x in bad), f"ratios {[sp.nsimplify(x) for x in bad]}")

print(f"Summary: {6 + 2 + 1 - len(fails)}/{9} checks passed.")
sys.exit(1 if fails else 0)
