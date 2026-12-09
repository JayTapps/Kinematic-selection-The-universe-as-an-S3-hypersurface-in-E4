#!/usr/bin/env python3
"""
test_302 -- BIANCHI IX EXCLUDED BY ALGEBRA ALONE, AND LEAST SLIP AS HAMILTON'S PRINCIPLE

Derivation: Theorem 15.1, proof regime (a') (17 October 2026), and Remark 25.8's closing paragraph.
Both were first found in an independent re-derivation from the postulate; the shown algebra there
had a sign slip and missed the exceptional set, both repaired here.

PRE-REGISTERED:
  P1 [E4] for a left-invariant metric on SU(2) in a Milnor frame ([e_i, e_j] = lambda_k eps_ijk e_k),
          the Ricci tensor computed from the frame connection is diagonal with entries
          2 mu_j mu_k, mu_i = (lambda_1 + lambda_2 + lambda_3)/2 - lambda_i (Milnor's formula).
  P2 [E4] for a constant diagonal K = diag(kappa_1, kappa_2, kappa_3) the Codazzi residual is linear in
          kappa; the system has rank 2 with kernel kappa_1 = kappa_2 = kappa_3, except where the 2x2
          minors vanish, and they factor as Heron's product: one sqrt(lambda_i) equals the sum of the
          other two.
  P3 [E4] on that exceptional set R = 0 and det M < 0, so tier 1 has already excluded it.
  P4 [E4] M proportional to the identity forces lambda_1 = lambda_2 = lambda_3 (lambda_i > 0): with
          det M > 0, Codazzi forces K~ umbilic, hence the round sphere. No classification theorem is
          used.
  P5 [E4/OS] least slip. The Flamm profile w = sqrt(8M(r - 2M)) has |dw/dr|^2 = (1 - f)/f with
          f = 1 - 2M/r, and its tilt cos(alpha) = (1 + |dw/dr|^2)^(-1/2) = sqrt f (Proposition 25.7's
          lapse). In the weak field d tau/dt = sqrt(f - v^2) = 1 - (v^2 + |dw/dr|^2)/2 + O(2) and
          |dw/dr|^2/2 = M/r + O(M^2) = -Phi_N: maximising the proper advance is Hamilton's principle
          with L = v^2/2 - Phi_N = (v^2 + |dw/dr|^2)/2.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


l1, l2, l3 = sp.symbols('lambda1 lambda2 lambda3', positive=True)
k1, k2, k3 = sp.symbols('kappa1 kappa2 kappa3', real=True)
lam, kap = [l1, l2, l3], [k1, k2, k3]


def c(i, j, k):           # <[e_i, e_j], e_k>
    return sp.LeviCivita(i, j, k) * lam[k]


# Koszul for an orthonormal left-invariant frame: nabla_{e_i} e_j = sum_k G[i][j][k] e_k
G = [[[sp.Rational(1, 2) * (c(i, j, k) - c(j, k, i) + c(k, i, j)) for k in range(3)] for j in range(3)] for i in range(3)]

# ---------------------------------------------------------------- P1
print("P1  Ricci from the frame connection")


def nab(i, vec):          # nabla_{e_i} of a constant-coefficient vector
    return [sum(vec[j] * G[i][j][k] for j in range(3)) for k in range(3)]


def bracket(i, j):
    return [c(i, j, k) for k in range(3)]


def Riem(i, j, kk):       # R(e_i, e_j) e_k
    ek = [1 if m == kk else 0 for m in range(3)]
    a = nab(i, nab(j, ek))
    b = nab(j, nab(i, ek))
    br = bracket(i, j)
    cterm = [sum(br[m] * sum(ek[jj] * G[m][jj][q] for jj in range(3)) for m in range(3)) for q in range(3)]
    return [sp.expand(a[q] - b[q] - cterm[q]) for q in range(3)]


Ric = sp.Matrix(3, 3, lambda j, kk: sp.expand(sum(Riem(i, j, kk)[i] for i in range(3))))
mu = [(l1 + l2 + l3) / 2 - x for x in lam]
milnor = sp.diag(2 * mu[1] * mu[2], 2 * mu[0] * mu[2], 2 * mu[0] * mu[1])
check("Ric is diagonal with entries 2 mu_j mu_k (Milnor)", sp.simplify(Ric - milnor) == sp.zeros(3))
R = sp.simplify(Ric.trace())
Mmat = sp.simplify(-(Ric - R / 2 * sp.eye(3)))

# ---------------------------------------------------------------- P2
print("P2  the Codazzi system for a constant diagonal K")
rows = []
for i in range(3):
    for j in range(i + 1, 3):
        for k in range(3):
            e = sp.expand(G[i][j][k] * (kap[j] - kap[k]) - G[j][i][k] * (kap[i] - kap[k]))
            if e != 0:
                rows.append(e)
A = sp.Matrix([[sp.diff(r_, kk) for kk in kap] for r_ in rows])
check("the residual is linear in kappa and (1,1,1) is always in the kernel", all(sp.simplify(sum(A[r_, :])) == 0 for r_ in range(A.rows)))
minors = {sp.factor(A.extract([a_, b_], [c_, d_]).det()) for a_ in range(A.rows) for b_ in range(a_ + 1, A.rows)
          for c_ in range(3) for d_ in range(c_ + 1, 3)} - {0}
s1, s2, s3 = sp.symbols('s1 s2 s3', positive=True)
heron = -(s1 + s2 + s3) * (-s1 + s2 + s3) * (s1 - s2 + s3) * (s1 + s2 - s3)
ok2 = all(sp.simplify(sp.expand(m.subs({l1: s1**2, l2: s2**2, l3: s3**2}) * 4 - heron)) == 0
          or sp.simplify(sp.expand(m.subs({l1: s1**2, l2: s2**2, l3: s3**2}) * 4 + heron)) == 0 for m in minors)
check("every nonzero 2x2 minor is +-(Heron's product)/4 in sqrt(lambda)", ok2 and len(minors) > 0)
check("rank 2 with kernel (1,1,1) at sample points off the exceptional set",
      all(A.subs(pt).rank() == 2 and A.subs(pt).nullspace()[0].T == sp.Matrix([[1, 1, 1]])
          for pt in ({l1: 2, l2: 3, l3: 5}, {l1: 1, l2: 1, l3: 3}, {l1: 1, l2: 1, l3: 2})))

# ---------------------------------------------------------------- P3
print("P3  the exceptional set is already excluded")
s, t = sp.symbols('s t', positive=True)
ok3r, ok3d = True, True
for exc in ({l1: (s + t)**2, l2: s**2, l3: t**2}, {l2: (s + t)**2, l1: s**2, l3: t**2}, {l3: (s + t)**2, l1: s**2, l2: t**2}):
    ok3r &= sp.simplify(R.subs(exc)) == 0
    ok3d &= sp.simplify(sp.factor(Mmat.subs(exc).det()) + 8 * s**4 * t**4 * (s + t)**4) == 0
check("R = 0 wherever one sqrt(lambda) is the sum of the other two (all three cases)", ok3r)
check("det M = -8 s^4 t^4 (s+t)^4 < 0 there", ok3d)

# ---------------------------------------------------------------- P4
print("P4  umbilic means round")
eqs = [sp.simplify(Mmat[0, 0] - Mmat[1, 1]), sp.simplify(Mmat[1, 1] - Mmat[2, 2])]
sol = sp.solve(eqs, [l2, l3], dict=True)
check("M proportional to the identity iff lambda_1 = lambda_2 = lambda_3 (positive lambda)",
      sol == [{l2: l1, l3: l1}], str(sol))

# ---------------------------------------------------------------- P5
print("P5  least slip is Hamilton's principle")
r, M, v = sp.symbols('r M v', positive=True)
f = 1 - 2 * M / r
w = sp.sqrt(8 * M * (r - 2 * M))
slope2 = sp.simplify(sp.diff(w, r)**2)
check("|dw/dr|^2 = (1 - f)/f on the Flamm profile", sp.simplify(slope2 - (1 - f) / f) == 0, str(slope2))
u = sp.Symbol('u', positive=True)        # r = 2M + u outside the horizon
check("cos(alpha) = (1 + |dw/dr|^2)^(-1/2) = sqrt f (r > 2M)",
      sp.simplify(((1 + slope2)**sp.Rational(-1, 2) - sp.sqrt(f)).subs(r, 2 * M + u)) == 0)
eps = sp.Symbol('epsilon', positive=True)
dtau = sp.sqrt(f.subs(M, eps * M) - (eps**sp.Rational(1, 2) * v)**2)
ser = sp.series(dtau, eps, 0, 2).removeO()
target = 1 - eps * (v**2 + 2 * M / r) / 2
check("d tau/dt = 1 - (v^2 + 2M/r)/2 at first order (v^2 and M/r both first order)", sp.simplify(sp.expand(ser - target)) == 0, str(ser))
check("|dw/dr|^2 / 2 = M/r + O(M^2) = -Phi_N", sp.simplify(sp.series(slope2.subs(M, eps * M) / 2, eps, 0, 2).removeO() - eps * M / r) == 0)

print()
print(f"test_302: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
