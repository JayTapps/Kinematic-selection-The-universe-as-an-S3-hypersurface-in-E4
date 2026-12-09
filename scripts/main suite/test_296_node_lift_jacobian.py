#!/usr/bin/env python3
"""
test_296 -- THE JACOBIAN OF THE NODE-TO-LIFT MAP IN THE E4 MEASURE

Write-up: KS_extensions_writeup_oct26.md, E5 (with G2 and G5).

SETTING. E4 has no dynamics; there is only the measure. The map from node positions to the lift
is a change of variables in it, in two steps: nodes -> density rho (collective field), then
density -> lift zeta (G2, linear). OS reconstruction then gives the Hamiltonian.

PRE-REGISTERED:
  P1 [E4] density -> lift is linear, so its Jacobian is a constant: det of L = -Delta_S3 - 3 on
          l >= 2 (eigenvalues n^2 - 4, multiplicity n^2, n = l + 1 >= 3). By zeta regularisation,
          zeta_L(s) = sum n^2 (n^2 - 4)^-s. Its binomial expansion matches the direct sum at s = 3,
          and zeta_L'(0) = 2 zeta'(-2) + 8 ln 2 - 10 + sum_{n>=3} n^2 [-ln(1 - 4/n^2) - 4/n^2],
          the same number by two routes. Finite and field-independent: it only normalises.
  P2 [E4/OS] nodes -> density carries the content. Its Jacobian (Jevicki-Sakita) gives the term
          (1/8) int |grad rho|^2 / rho, the Fisher information of the density. With
          psi = sqrt(rho) e^{iS}, |grad psi|^2 = rho |grad S|^2 + |grad rho|^2 / (4 rho) pointwise
          on the leaf's metric, and int rho Q dV = (1/8) int |grad rho|^2/rho dV on the closed leaf,
          with Q = -(1/2) Delta sqrt(rho) / sqrt(rho) the quantum potential: after OS the term is
          the quantum pressure, the Madelung form of Schrodinger's equation (hbar = m = 1).
  P3 [E4/OS] one dimension, the c = 1 case. Bosons: a condensate of N in a harmonic trap has
          (1/8) int rho'^2/rho + int x^2 rho / 2 = N/2, the exact ground energy. Fermions: the
          Jacobian with Pauli exclusion gives (pi^2/6) rho^3 (Das-Jevicki's cubic term); minimised
          in the trap, rho = sqrt(2N - x^2)/pi and E = N^2/2 = sum_{k<N} (k + 1/2), exactly.
  P4 [E4/OS] three dimensions, the leaf's case for fermion nodes: the Thomas-Fermi term
          (3/10)(6 pi^2)^(2/3) rho^(5/3) per spin state gives N = mu^3/6, E = mu^4/8 in an isotropic
          trap, and E_TF(N) = (6N)^(4/3)/8 matches the exact shell sum as N grows.
"""
import sys
import mpmath as mp
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
mp.mp.dps = 30
KMAX = 200


def zetaL(s):
    # sum_{n>=3} n^-z is the Hurwitz zeta(z, 3): no cancellation against the n = 1, 2 terms
    tot = mp.zeta(2 * s - 2, 3)
    for k in range(1, KMAX):
        tot += mp.rf(s, k) / mp.factorial(k) * mp.mpf(4) ** k * mp.zeta(2 * s + 2 * k - 2, 3)
    return tot


direct = mp.nsum(lambda n: n ** 2 / (n ** 2 - 4) ** 3, [3, mp.inf])
check("P1 [E4] the expansion of zeta_L matches the direct sum at s = 3",
      abs(zetaL(3) - direct) < mp.mpf('1e-20'), mp.nstr(direct, 15))
d_num = mp.diff(zetaL, 0)
d_closed = (2 * mp.zeta(-2, derivative=1) + 8 * mp.log(2) - 10
            + mp.nsum(lambda n: n ** 2 * (-mp.log(1 - 4 / n ** 2) - 4 / n ** 2), [3, mp.inf]))
check("P1 [E4] zeta_L'(0) by two routes agree: ln det L = -zeta_L'(0) is finite and field-independent",
      abs(d_num - d_closed) < mp.mpf('1e-15'), f"zeta_L'(0) = {mp.nstr(d_closed, 12)}")

# ---------------------------------------------------------------- P2
chi, th, ph = sp.symbols('chi theta phi', positive=True)
q = [chi, th, ph]
ginv = sp.diag(1, 1 / sp.sin(chi) ** 2, 1 / (sp.sin(chi) ** 2 * sp.sin(th) ** 2))
rho = 2 + sp.cos(chi) + sp.Rational(3, 10) * sp.sin(chi) * sp.cos(th) * sp.sin(ph)
S = sp.sin(chi) * sp.cos(ph) + sp.Rational(1, 2) * sp.cos(th)
psi_mod = sp.sqrt(rho)
grad2 = lambda f, gq=None: sum(ginv[i, i] * sp.diff(f, q[i]) * sp.diff(gq if gq is not None else f, q[i]) for i in range(3))
lhs = grad2(psi_mod) + rho * grad2(S)                     # |grad psi|^2 for psi = sqrt(rho) e^{iS}
rhs = rho * grad2(S) + grad2(rho) / (4 * rho)
check("P2 [E4/OS] |grad psi|^2 = rho |grad S|^2 + |grad rho|^2/(4 rho) pointwise on the leaf's metric",
      sp.simplify(lhs - rhs) == 0)
x = sp.Symbol('x', positive=True)
rz = 2 + sp.cos(x) + sp.Rational(1, 3) * sp.cos(2 * x)
lapz = lambda f: sp.diff(sp.sin(x) ** 2 * sp.diff(f, x), x) / sp.sin(x) ** 2
Q = -sp.Rational(1, 2) * lapz(sp.sqrt(rz)) / sp.sqrt(rz)
fQ = sp.lambdify(x, rz * Q * 4 * sp.pi * sp.sin(x) ** 2, 'mpmath')
fF = sp.lambdify(x, sp.diff(rz, x) ** 2 / rz / 8 * 4 * sp.pi * sp.sin(x) ** 2, 'mpmath')
iQ, iF = mp.quad(fQ, [0, mp.pi]), mp.quad(fF, [0, mp.pi])
check("P2 [E4/OS] int rho Q dV = (1/8) int |grad rho|^2/rho dV on the closed leaf (quantum pressure = Fisher term)",
      abs(iQ - iF) < mp.mpf('1e-20'), mp.nstr(iF, 15))

# ---------------------------------------------------------------- P3
y = sp.Symbol('y', real=True)
Nn, mu = sp.symbols('N mu', positive=True)
rb = Nn * sp.exp(-y ** 2) / sp.sqrt(sp.pi)
Eb = sp.integrate(sp.diff(rb, y) ** 2 / rb / 8 + y ** 2 * rb / 2, (y, -sp.oo, sp.oo))
check("P3 [E4/OS] 1D bosons: (1/8) int rho'^2/rho + int x^2 rho/2 = N/2, exact", sp.simplify(Eb - Nn / 2) == 0, f"{sp.simplify(Eb)}")
rf = sp.sqrt(2 * mu - y ** 2) / sp.pi
xm = sp.sqrt(2 * mu)
Nf = sp.integrate(rf, (y, -xm, xm))
Ef = sp.integrate(sp.pi ** 2 / 6 * rf ** 3 + y ** 2 / 2 * rf, (y, -xm, xm))
k = sp.Symbol('k', integer=True, nonnegative=True)
exact = sp.summation(k + sp.Rational(1, 2), (k, 0, Nn - 1))
check("P3 [E4/OS] 1D fermions, Das-Jevicki's (pi^2/6) rho^3: N = mu and E = N^2/2 = sum (k + 1/2), exactly",
      sp.simplify(Nf - mu) == 0 and sp.simplify(Ef.subs(mu, Nn) - Nn ** 2 / 2) == 0 and sp.simplify(exact - Nn ** 2 / 2) == 0,
      f"N = {sp.simplify(Nf)}, E = {sp.simplify(Ef)}")

# ---------------------------------------------------------------- P4
rr = sp.Symbol('r', positive=True)
rho3 = (2 * (mu - rr ** 2 / 2)) ** sp.Rational(3, 2) / (6 * sp.pi ** 2)
rmax = sp.sqrt(2 * mu)
okTF = True
for mv in (mp.mpf('1.3'), mp.mpf('3.7')):
    r3 = lambda r_: (2 * (mv - r_ ** 2 / 2)) ** mp.mpf(1.5) / (6 * mp.pi ** 2)
    N3 = mp.quad(lambda r_: 4 * mp.pi * r_ ** 2 * r3(r_), [0, mp.sqrt(2 * mv)])
    E3 = mp.quad(lambda r_: 4 * mp.pi * r_ ** 2 * (mp.mpf(3) / 10 * (6 * mp.pi ** 2) ** (mp.mpf(2) / 3) * r3(r_) ** (mp.mpf(5) / 3)
                                                 + r_ ** 2 / 2 * r3(r_)), [0, mp.sqrt(2 * mv)])
    okTF &= abs(N3 - mv ** 3 / 6) < mp.mpf('1e-20') and abs(E3 - mv ** 4 / 8) < mp.mpf('1e-20')
check("P4 [E4/OS] 3D Thomas-Fermi: N = mu^3/6 and E = mu^4/8 (mu = 1.3, 3.7)", okTF)
ratios = []
for M in (25, 100, 400):
    Nex = sum((n + 1) * (n + 2) // 2 for n in range(M + 1))
    Eex = sum(mp.mpf(2 * n + 3) / 2 * (n + 1) * (n + 2) / 2 for n in range(M + 1))
    ratios.append(Eex / (mp.mpf(6 * Nex) ** (mp.mpf(4) / 3) / 8))
check("P4 [E4/OS] the exact shell sum approaches E_TF(N) = (6N)^(4/3)/8 as N grows",
      abs(ratios[2] - 1) < abs(ratios[1] - 1) < abs(ratios[0] - 1) and abs(ratios[2] - 1) < 0.01,
      f"E_exact/E_TF = {[mp.nstr(r_, 6) for r_ in ratios]}")

print(f"\ntest_296: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
