"""test_672: independent check of the extensions' Theorem 38: zeta_TT^(n)(0) = dim SO(n+1,1) on odd spheres S^n.

Serves: `working docs/current/gemini_extended_maths_07dec26/Vol3_Extension_F_Track4.md`, Theorem 38(3); MA
Remark 6.1 and section 12 (the n = 3 case, zeta_TT(0) = 10, is canon section 79.1 and test_627). Written 8 December
2026 in the review of the extensions, by a route that does not use test_3040's Weyl-dimension computation.

Method. The TT multiplicities on the unit S^n at harmonic level l >= 2 are Rubin and Ordonez's (J. Math. Phys. 25
(1984) 2888): d(l) = (n+1)(n-2)(l+n)(l-1)(2l+n-1)(l+n-3)! / (2 (n-1)! (l+1)!). With N = l + (n-1)/2 the extensions'
singular values satisfy lambda_N^2 = c_n (N^2 - a^2)(N^2 - b^2)^2, a = (n-3)/2, b = (n-1)/2. The constant c_n does not
change zeta(0). For eigenvalues that are a product of k linear factors N + s_j, with d a polynomial in N, zeta(0) is the
mean over j of sum_N d(N)(N + s_j)^{-s} at s = 0 (no logarithmic terms arise), and each of those is a finite sum of
Hurwitz zeta values at non-positive integers.

Registered claims (8 December 2026, before the run).
P1 [exact] Rubin-Ordonez at n = 3 gives d(l) = 2((l+1)^2 - 4) (MA's TT count 2(n^2 - 4) at level n = l + 1).
P2 [exact] zeta_TT^(n)(0) = (n+1)(n+2)/2 = dim SO(n+1,1) for n = 3, 5, 7, 9: 10, 21, 36, 55.
Controls (must fail).
C1 Shifting the level by one (summing from l = 3) changes zeta(0) at n = 5 away from 21.
C2 Using the multiplicity without the factor (n+1)(n-2)/2 at n = 5 does not give 21.
"""
import sys
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


N, x, l = sp.symbols('N x l')


def d_tt(n, ll, pref=True):
    c = sp.Rational((n + 1) * (n - 2), 2) if pref else 1
    return c * (ll + n) * (ll - 1) * (2 * ll + n - 1) * sp.factorial(ll + n - 3) / (sp.factorial(n - 1) * sp.factorial(ll + 1))


def zeta0(n, lmin=2, pref=True):
    h = sp.Rational(n - 1, 2)
    d = sp.expand(sp.combsimp(d_tt(n, N - h, pref)))
    a, b = sp.Rational(n - 3, 2), h
    shifts = [-a, a, -b, -b, b, b]
    N0 = lmin + h
    tot = 0
    for s in shifts:
        poly = sp.Poly(sp.expand(d.subs(N, x - s)), x)
        tot += sum(c * sp.zeta(-m, N0 + s) for (m,), c in poly.terms())
    val = sp.simplify(sp.expand_func(tot / len(shifts)))   # Hurwitz zeta at negative integers: exact Bernoulli values
    if not val.is_Rational:
        raise ValueError(f"zeta_TT(0) did not reduce to an exact rational: {val}")
    return val


d3 = sp.simplify(sp.combsimp(d_tt(3, l)))
check("P1 [exact]: Rubin-Ordonez at n = 3 equals 2((l+1)^2 - 4)", sp.simplify(d3 - 2 * ((l + 1)**2 - 4)) == 0, f"d(l)={sp.factor(d3)}")
for n in (3, 5, 7, 9):
    z = zeta0(n)
    target = (n + 1) * (n + 2) // 2
    check(f"P2 [exact]: zeta_TT^({n})(0) = {target}", z == target, f"zeta(0)={z}")
z1 = zeta0(5, lmin=3)
check("C1 [control]: summing from l = 3 at n = 5 does not give 21", z1 != 21, f"zeta(0)={z1}")
z2 = zeta0(5, pref=False)
check("C2 [control]: dropping (n+1)(n-2)/2 at n = 5 does not give 21", z2 != 21, f"zeta(0)={z2}")
print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
sys.exit(1 if FAIL else 0)
