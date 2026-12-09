#!/usr/bin/env python3
"""
test_273 -- WORKING-LEDGER FOUNDATIONS, CORRECTED (intake test_273, 15 October 2026)

Write-up: KS_extensions_writeup_oct26.md, B6, D4, E2, F1-F4.

Corrected version of the intake's test_273. The intake script set a 3D leaf stress against
sigma_0 to get an instanton core radius; the kernel is four-dimensional (Prop 34k.1, test_259),
so P1 now checks what the kernel actually sees. The Page root is chosen positive explicitly
(the intake script took sympy's first root).

PRE-REGISTERED:
  P1 [E4] for a self-dual or anti-self-dual Yang-Mills field (E^a = +-B^a for each colour),
          all sixteen components of the classical 4D Euclidean stress vanish, so it leaves the
          kernel sigma*delta untouched at every size. The intake's 3D leaf stress has trace
          B^2/2 > 0 only because it drops E.
  P2 [E4] the functional equation at s = 4 sends zeta(4) = pi^4/90 to zeta(-3) = 1/120; the
          conformal Casimir on S^3(a) is zeta(-3)/(2a) = 1/(240a); with the curvature shift
          1/(8a) it is canon's 31/(240a) (Remark 34j.9); G_min = G_conf + 2 G_P (test_272).
  P3 [E4] the Flamm parabola rho = 2M + Z^2/8M induces the Schwarzschild slice; its vertex
          curvature is 1/(4M); Z = 0 is the only stationary cut, with d2A/dZ2 = 4 pi
          (CORRECTION: the ledger says 8 pi; A'' = 8 pi (rho'^2 + rho rho'') = 8 pi x 1/2 at the throat).
          [OS] the saddle exchange S1 = (A0 - A)/4G = A/4G = S2 happens at M = M0/sqrt(2).
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
def euclidean_stress(E, B):
    """Summed over colours: T_mn = F_ma F_na - 1/4 delta_mn F^2; index 3 is the advance."""
    T = sp.zeros(4, 4)
    for a in range(len(E)):
        F = sp.zeros(4, 4)
        for i in range(3):
            F[3, i] = E[a][i]
            F[i, 3] = -E[a][i]
            for j in range(3):
                F[i, j] = sum(sp.LeviCivita(i, j, k) * B[a][k] for k in range(3))
        F2 = sum(F[m, n] ** 2 for m in range(4) for n in range(4))
        T += F * F.T - sp.Rational(1, 4) * F2 * sp.eye(4)
    return T.applyfunc(sp.expand)


B = [[sp.Symbol(f'B_{a}{i}', real=True) for i in range(3)] for a in range(3)]
negB = [[-x for x in row] for row in B]
check("P1 [E4] self-dual (E = B): all 16 classical Euclidean stress components vanish",
      all(x == 0 for x in euclidean_stress(B, B)))
check("P1 [E4] anti-self-dual (E = -B): all 16 vanish",
      all(x == 0 for x in euclidean_stress(negB, B)))

# the intake's 3D leaf formula: Theta_ij = F_ik F_jk - 1/4 delta_ij F_kl F_kl over leaf indices only
theta_trace = 0
for a in range(3):
    Fs = sp.Matrix(3, 3, lambda i, j: sum(sp.LeviCivita(i, j, k) * B[a][k] for k in range(3)))
    F2s = sum(Fs[i, j] ** 2 for i in range(3) for j in range(3))
    theta_trace += (Fs * Fs.T - sp.Rational(1, 4) * F2s * sp.eye(3)).trace()
Bsq = sum(B[a][i] ** 2 for a in range(3) for i in range(3))
check("P1 [E4] the intake's leaf-only formula has trace B^2/2 > 0: it drops E, the kernel's 4D stress is 0",
      sp.simplify(theta_trace - Bsq / 2) == 0)

# ---------------------------------------------------------------- P2
s = sp.Integer(4)
zm3 = sp.nsimplify(2 * (2 * sp.pi) ** (-s) * sp.cos(sp.pi * s / 2) * sp.gamma(s) * sp.zeta(4))
check("P2 [E4] functional equation: zeta(4) = pi^4/90 reflects to zeta(-3) = 1/120",
      zm3 == sp.Rational(1, 120) and sp.zeta(-3) == sp.Rational(1, 120))
a = sp.Symbol('a', positive=True)
check("P2 [E4] conformal Casimir zeta(-3)/(2a) = 1/(240a); plus 1/(8a) gives 31/(240a)",
      sp.zeta(-3) / (2 * a) == 1 / (240 * a) and sp.simplify(1 / (240 * a) + 1 / (8 * a) - sp.Rational(31, 240) / a) == 0)
n = sp.Symbol('n', positive=True)
check("P2 [E4] G_min = n/(2(n^2-1)) = 1/(2n) + 2 * 1/(4n(n^2-1))",
      sp.simplify(n / (2 * (n ** 2 - 1)) - (1 / (2 * n) + 2 / (4 * n * (n ** 2 - 1)))) == 0)

# ---------------------------------------------------------------- P3
M, M0 = sp.symbols('M M0', positive=True)
Z = sp.Symbol('Z', real=True)
rho = 2 * M + Z ** 2 / (8 * M)
check("P3 [E4] Flamm parabola induces 1/(1 - 2M/rho): 1 + (dZ/drho)^2 matches Schwarzschild",
      sp.simplify(1 + 1 / sp.diff(rho, Z) ** 2 - 1 / (1 - 2 * M / rho)) == 0)
check("P3 [E4] vertex curvature rho''(0) = 1/(4M), the surface gravity of Prop 30.1",
      sp.diff(rho, Z, 2).subs(Z, 0) == 1 / (4 * M))
A = 4 * sp.pi * rho ** 2
crit = sp.solve(sp.diff(A, Z), Z)
A2 = sp.simplify(sp.diff(A, Z, 2).subs(Z, 0))
check("P3 [E4] the only real stationary cut is the throat Z = 0, with d2A/dZ2 = 4 pi (ledger said 8 pi)",
      crit == [0] and sp.simplify(A2 - 4 * sp.pi) == 0, f"{crit}, d2A/dZ2 = {A2}")
Mp = [r for r in sp.solve(sp.Eq(16 * sp.pi * M0 ** 2 - 16 * sp.pi * M ** 2, 16 * sp.pi * M ** 2), M) if r.is_positive]
check("P3 [OS] saddle exchange at M = M0/sqrt(2) (positive root)",
      len(Mp) == 1 and sp.simplify(Mp[0] - M0 / sp.sqrt(2)) == 0, f"{Mp}")

print(f"\ntest_273: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
