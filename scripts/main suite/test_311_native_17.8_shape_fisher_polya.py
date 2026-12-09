#!/usr/bin/env python3
"""
test_311 -- 17.8 ON THE NATIVE MEASURE, THE SHAPE-SPLITTING FISHER LAW, THE CONFORMAL FISHER LADDER,
AND POLYA'S KERNEL ON THE STACK (GEMINI, 20 OCTOBER), CHECKED

Write-up: KS_extensions_writeup_oct26.md, L24. Intake:
working docs/current/intake_17oct26/gemini_17.8_fisher_polya_20oct26.txt. Canon used: §34j Route 2
(G_l(a, a') = a_<^l/(2 sigma n a_>^(l+2))), L21.3 (one-leaf precision), Proposition 40.3's dictionary
(stiffness sigma - rho along the advance, sigma + t_i along the leaf), Corollary 34k.2, L9.4, L17
(the stage operator's heat trace), Proposition 44.3 (ignition steps ln n).

PRE-REGISTERED:
  P1 [E4] 17.8 on the native measure. With radially constant stress (A along the advance, B along the
          leaf), the one-leaf covariance shift from Route 2's Green function is
          chi_n = (A + B)/2 sigma + (A - B)/(2 sigma n^2) (numerical radial integrals, n = 2..6). For
          4D-isotropic stress the 1/n^2 term vanishes (a pure rescaling, Corollary 34k.2); with
          A = -rho, B = p the spectrum-deforming term is -(rho + p)/(2 sigma n^2).
  P2 [E4] the shape-splitting law. For f = 4 cos^2 chi - 1 (unit norm), P_n f P_n on level n has
          eigenvalues 1 - 2j(j+1)/(n^2-1) with multiplicity 2j+1 (j = 0..n-1), trace 0, and
          Tr[(P_n f P_n)^2] = n^2/3, so the intra-level Fisher information is 2n^2/3 (n = 2..5, explicit
          harmonic bases). And to first order the 4D Green function on the deformed leaf
          r = a e^(eps f) is G_0 (1 - eps (f + f')), which is the intake's delta C = -(c_i + c_j) f_ij.
  P3 [E4] the conformal Fisher ladder: the density Gamma(d)/(pi^(d/2) Gamma(d/2)) s^d/(|x-X|^2+s^2)^d
          has Fisher metric (d^2/(d+1)) (ds^2 + dX^2)/s^2: 4/3, 9/4, 16/5 at d = 2, 3, 4.
  P4 [E4] Polya's kernel on the stack, corrected. (d^2/du^2 - 1/4)[e^(u/2) sum exp(-pi n^2 e^(2u))] is
          sum 2 pi n^2 (2 pi n^2 e^(2u) - 3) e^(5u/2) exp(-pi n^2 e^(2u)), even in u, and
          Xi(t) = 2 int_0^inf Phi cos(tu) du (t = 0, 5, 20, and a zero at 14.1347). It is the convolution
          sum n^(-1/2) Phi_1(u + ln n). The single-mode factor s(s-1) pi^(-s/2) Gamma(s/2)/2 is zero-free
          in the critical strip; its one zero, at s = 1, cancels zeta's pole.
"""
import sys
import numpy as np
import mpmath as mp
from math import gamma as G_
from scipy.linalg import null_space
from scipy.integrate import quad

FAILURES = []
mp.mp.dps = 20


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------- P1
print("P1  17.8 on the native measure")
sigma, a = 9 / 4, 1.3
ok = True
for n in range(2, 7):
    l = n - 1; lam = l * (l + 2); C0 = 1 / (2 * sigma * n * a * a)
    G = lambda r: C0 * (r / a)**l if r < a else C0 * (a / r)**(l + 2)
    dG = lambda r: C0 * l * r**(l - 1) / a**l if r < a else -C0 * (l + 2) * a**(l + 2) / r**(l + 3)
    IA = quad(lambda r: r**3 * dG(r)**2, 0, a)[0] + quad(lambda r: r**3 * dG(r)**2, a, np.inf)[0]
    IB = quad(lambda r: r * lam * G(r)**2, 0, a)[0] + quad(lambda r: r * lam * G(r)**2, a, np.inf)[0]
    for A, B in [(0.3, 0.3), (-0.5, 0.2), (0.0, 1.0)]:
        chi = (A * IA + B * IB) / C0
        ok &= abs(chi - ((A + B) / (2 * sigma) + (A - B) / (2 * sigma * n * n))) < 1e-10
check("chi_n = (A + B)/2 sigma + (A - B)/(2 sigma n^2) from Route 2's radial Green function, n = 2..6", ok)
chis = []
for n in range(2, 7):
    l = n - 1; lam = l * (l + 2); C0 = 1 / (2 * sigma * n * a * a)
    G = lambda r: C0 * (r / a)**l if r < a else C0 * (a / r)**(l + 2)
    dG = lambda r: C0 * l * r**(l - 1) / a**l if r < a else -C0 * (l + 2) * a**(l + 2) / r**(l + 3)
    IA = quad(lambda r: r**3 * dG(r)**2, 0, a)[0] + quad(lambda r: r**3 * dG(r)**2, a, np.inf)[0]
    IB = quad(lambda r: r * lam * G(r)**2, 0, a)[0] + quad(lambda r: r * lam * G(r)**2, a, np.inf)[0]
    chis.append(0.3 * (IA + IB) / C0)
check("4D-isotropic stress (A = B): chi_n is the same at every level, a pure rescaling (numerical)",
      max(chis) - min(chis) < 1e-10, f"chi = {chis[0]:.12f}")

# ---------------------------------------------------------------- P2
print("P2  the shape-splitting Fisher law")


def exponents(d):
    return [(i, j, k, d - i - j - k) for i in range(d + 1) for j in range(d - i + 1) for k in range(d - i - j + 1)]


def moment(e):
    if any(x % 2 for x in e):
        return 0.0
    return G_(2) / G_(2 + sum(e) / 2) * np.prod([G_((x + 1) / 2) / G_(0.5) for x in e])


def harmonic_basis(d):
    es = exponents(d)
    if d < 2:
        Hm = np.eye(len(es))
    else:
        lower = exponents(d - 2)
        lap = np.zeros((len(lower), len(es)))
        for col, e in enumerate(es):
            for j in range(4):
                if e[j] >= 2:
                    f = list(e); f[j] -= 2
                    lap[lower.index(tuple(f)), col] += e[j] * (e[j] - 1)
        Hm = null_space(lap)
    Gram = np.array([[moment(tuple(x + y for x, y in zip(e, f))) for f in es] for e in es])
    vals, vec = np.linalg.eigh(Hm.T @ Gram @ Hm)
    return es, Hm @ vec @ np.diag(vals**-0.5)          # orthonormal for the probability measure


ok_spec = True; ok_tr = True; ok_fish = True
for n in range(2, 6):
    es, C = harmonic_basis(n - 1)
    # f = 4 x0^2 - 1 as a matrix in the monomial basis, then in the harmonic basis
    F = np.array([[4 * moment(tuple(x + y + (2 if k == 0 else 0) for k, (x, y) in enumerate(zip(e, g)))) - moment(tuple(x + y for x, y in zip(e, g)))
                   for g in es] for e in es])
    Mf = C.T @ F @ C
    ev = np.sort(np.linalg.eigvalsh(Mf))
    pred = np.sort(np.concatenate([[1 - 2 * j * (j + 1) / (n * n - 1)] * (2 * j + 1) for j in range(n)]))
    ok_spec &= np.allclose(ev, pred, atol=1e-10)
    ok_tr &= abs(np.trace(Mf)) < 1e-10
    ok_fish &= abs(2 * np.trace(Mf @ Mf) - 2 * n * n / 3) < 1e-10
check("P_n f P_n has eigenvalues 1 - 2j(j+1)/(n^2-1), multiplicity 2j+1, n = 2..5", ok_spec)
check("trace zero at every level", ok_tr)
check("intra-level Fisher information 2 Tr[(P_n f P_n)^2] = 2n^2/3 at every level", ok_fish)
check("f = 4 cos^2 chi - 1 has unit norm on the probability measure", abs(16 * moment((4, 0, 0, 0)) - 8 * moment((2, 0, 0, 0)) + 1 - 1) < 1e-12)
rng = np.random.default_rng(311)
eps = 1e-6
ok = True
for _ in range(4):
    w1 = rng.normal(size=4); w1 /= np.linalg.norm(w1); w2 = rng.normal(size=4); w2 /= np.linalg.norm(w2)
    f1, f2 = 4 * w1[0]**2 - 1, 4 * w2[0]**2 - 1
    X1, X2 = a * np.exp(eps * f1) * w1, a * np.exp(eps * f2) * w2
    G0 = 1 / np.sum((a * w1 - a * w2)**2); Ge = 1 / np.sum((X1 - X2)**2)
    ok &= abs((Ge / G0 - 1) / eps + (f1 + f2)) < 1e-4
check("the 4D Green function on r = a e^(eps f): G = G_0 (1 - eps (f + f')) to first order", ok)

# ---------------------------------------------------------------- P3
print("P3  the conformal Fisher ladder")
for d in (2, 3, 4):
    cd = mp.gamma(d) / (mp.pi**(mp.mpf(d) / 2) * mp.gamma(mp.mpf(d) / 2))
    area = 2 * mp.pi**(mp.mpf(d) / 2) / mp.gamma(mp.mpf(d) / 2)
    s0 = mp.mpf('0.8')
    pr = lambda r: cd * area * r**(d - 1) * s0**d / (r * r + s0 * s0)**d
    norm = mp.quad(pr, [0, mp.inf])
    Iss = mp.quad(lambda r: pr(r) * (d / s0 - 2 * d * s0 / (r * r + s0 * s0))**2, [0, mp.inf])
    Ixx = mp.quad(lambda r: pr(r) * (2 * d)**2 * r * r / (r * r + s0 * s0)**2 / d, [0, mp.inf])
    target = mp.mpf(d)**2 / (d + 1) / s0**2
    check(f"d = {d}: normalised, Fisher = (d^2/(d+1))/s^2 = {d * d}/{d + 1} for size and centre",
          abs(norm - 1) < 1e-15 and abs(Iss - target) < 1e-15 and abs(Ixx - target) < 1e-15, mp.nstr(Iss * s0**2, 10))

# ---------------------------------------------------------------- P4
print("P4  Polya's kernel on the stack, with the intake's two slips corrected")
psit = lambda v: mp.e**(v / 2) * sum(mp.e**(-mp.pi * n * n * mp.e**(2 * v)) for n in range(1, 12))


def Phi(u):
    u = abs(u)
    return sum(2 * mp.pi * n * n * (2 * mp.pi * n * n * mp.e**(2 * u) - 3) * mp.e**(5 * u / 2) * mp.e**(-mp.pi * n * n * mp.e**(2 * u)) for n in range(1, 10))


u0 = mp.mpf('0.3')
direct = mp.diff(psit, u0, 2) - psit(u0) / 4
check("(d^2/du^2 - 1/4) psi~ = sum 2 pi n^2 (2 pi n^2 e^(2u) - 3) e^(5u/2) exp(-pi n^2 e^(2u))",
      abs(direct - Phi(u0)) < 1e-12, f"{mp.nstr(direct, 12)} vs {mp.nstr(Phi(u0), 12)}")
Phi_signed = lambda u: sum(2 * mp.pi * n * n * (2 * mp.pi * n * n * mp.e**(2 * u) - 3) * mp.e**(5 * u / 2) * mp.e**(-mp.pi * n * n * mp.e**(2 * u)) for n in range(1, 60))
check("and it is even: Phi(u) = Phi(-u) (theta inversion)", abs(Phi_signed(mp.mpf('0.5')) - Phi_signed(mp.mpf('-0.5'))) < 1e-12)
Xi = lambda t: mp.re((lambda s: s * (s - 1) / 2 * mp.pi**(-s / 2) * mp.gamma(s / 2) * mp.zeta(s))(mp.mpf(1) / 2 + 1j * t))
ok = True
for t in [0, 5, 20]:
    I = 2 * mp.quad(lambda u: Phi(u) * mp.cos(t * u), [0, 0.5, 1, 2, 4])
    ok &= abs(I / Xi(t) - 1) < 1e-10
Iz = 2 * mp.quad(lambda u: Phi(u) * mp.cos(mp.mpf('14.134725141734693') * u), [0, 0.5, 1, 2, 4])
check("Xi(t) = 2 int_0^inf Phi cos(tu) du at t = 0, 5, 20, and zero at t = 14.1347", ok and abs(Iz) < 1e-12)
Phi1 = lambda u: 2 * mp.pi * (2 * mp.pi * mp.e**(2 * u) - 3) * mp.e**(5 * u / 2) * mp.e**(-mp.pi * mp.e**(2 * u))
uu = mp.mpf('0.2')
conv = sum(mp.mpf(n)**(-0.5) * Phi1(uu + mp.log(n)) for n in range(1, 12))
check("Phi = sum n^(-1/2) Phi_1(u + ln n): the ignition comb convolved with one mode's kernel", abs(conv - Phi(uu)) < 1e-12)
F1 = lambda s: s * (s - 1) / 2 * mp.pi**(-s / 2) * mp.gamma(s / 2)
grid = [F1(mp.mpf(x) / 10 + 1j * y) for x in range(1, 10) for y in (0.5, 3, 14, 30)]
check("the single-mode factor is zero-free in the strip; its zero at s = 1 cancels zeta's pole",
      min(abs(v) for v in grid) > 1e-12 and abs(F1(mp.mpf(1))) < 1e-25)

print()
print(f"test_311: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
