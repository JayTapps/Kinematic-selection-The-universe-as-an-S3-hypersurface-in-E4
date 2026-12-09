#!/usr/bin/env python3
"""
test_305 -- SHANNON AND DYSON ON THE STACK: THE QUANTUM PRESSURE IS ENTROPY PRODUCTION, HEISENBERG
FROM THE JACOBIAN, THE MEASURE AND THE WALL FROM MAXIMUM ENTROPY, THE LAST QUANTUM CARRIES THE LAST
BIT, AND THE PANEITZ KERNEL IS THE FOUR-DIMENSIONAL COULOMB GAS

Write-up: KS_extensions_writeup_oct26.md, L13. Source: Jay, 18 October (Shannon and Dyson),
relayed through Gemini (intake_17oct26/gemini_shannon_dyson_18oct26.txt). Canon used: Theorem
42.2 (the Fisher term), Theorem 43.1, §34j Route 2 and Condition 18.1 (the wall), Remark 34l.2,
Proposition 41.5, Proposition 4a.2d (G_P = -(1/8 pi^2) ln chord), §42.1 (the lift is the
Liouville field), §42.4.

PRE-REGISTERED:
  P1 [E4] de Bruijn's identity on the leaf. For a density on S^3 smoothed by the heat flow
          d rho/dt = Lap rho, the Shannon entropy H = -int rho ln rho dV rises at exactly the
          Fisher information, dH/dt = int |grad rho|^2/rho dV = J. Theorem 42.2's Jacobian term is
          (hbar^2/8m) J, so the quantum pressure is the entropy production of Gaussian smoothing.
  P2 [E4/OS] Heisenberg from the Jacobian (Stam 1959). Cramer-Rao: J Var(x) >= 1, equality only
          for the Gaussian. For psi = sqrt(rho), <p^2> = hbar^2 J/4, so Dx Dp >= hbar/2, equality
          only for the Gaussian (checked on a Gaussian, a two-bump mixture and a sech^2 density).
  P3 [E4] Shannon's maximum entropy. (a) At fixed variance the Gaussian has the largest entropy
          (against uniform, Laplace and a mixture): at fixed mean slope the measure is Gaussian.
          (b) Across the levels, at fixed normalisation and fixed mean lambda, the Gibbs weights
          e^(-beta lambda) are a strict maximum: every perturbation inside the constraints lowers
          the entropy. On lambda = n^2 - 1 that is the Gaussian wall.
  P4 [E4] sampling. With the hard wall lambda <= (Lambda a)^2, the leaf's configurations span
          sum n^2 ~ (Lambda a)^3/3 dimensions: finite, growing as the volume and not the area
          (Remark 34l.2). A band-limited zonal configuration is fixed exactly by as many samples
          as levels.
  P5 [OS] the last quantum carries the last bit. With S = 4 pi M^2 and T = 1/(8 pi M) (G = 1),
          M_end = 1/(4 Lambda), Lambda = sqrt(6 pi): S = 1 nat at 2 sqrt6 M_end (0.28 m_P), one bit
          (S = ln 2) at 0.235 m_P, and M = T at 2 sqrt3 M_end (0.20 m_P), where S = 1/2 nat. The hole
          holds exactly one quantum when it emits it, and that quantum takes the last bit.
  P6 [E4] the four-dimensional Coulomb gas. ln r is the fundamental solution of Delta^2 in four
          dimensions as it is of Delta in two (away from the origin, both vanish). On the unit S^3
          the chord at angle chi is 2 sin(chi/2), so Proposition 4a.2d's G_P = -(1/8 pi^2) ln chord
          is Dyson's circular log-gas potential on any great circle, and at beta = 2 the Boltzmann
          weight prod |e^(i th_i) - e^(i th_j)|^2 is the squared Slater determinant of free
          fermions on the circle (the Vandermonde): Dyson's beta = 2 is Pauli exclusion.
  P7 [E4] Lee-Yang, the mechanism. For a ferromagnetic Ising ring the partition function's zeros in
          the fugacity lie on the unit circle (purely imaginary field); for an antiferromagnetic
          ring they do not. Positivity puts the zeros on the line.
"""
import sys
import itertools
import numpy as np
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 30

# ---------------------------------------------------------------- P1
print("P1  de Bruijn's identity on the leaf")
# zonal density on the unit S^3: dV = 4 pi sin^2 chi dchi, level-n zonal harmonic sin(n chi)/sin(chi), Lap eigenvalue -(n^2-1)
cs = {2: mp.mpf('0.35'), 3: mp.mpf('-0.2'), 5: mp.mpf('0.1')}


def rho(ch, t):
    return (1 + sum(c * mp.e**(-(n * n - 1) * t) * mp.sin(n * ch) / mp.sin(ch) for n, c in cs.items())) / (2 * mp.pi**2)


def drho(ch, t):
    return mp.diff(lambda x: rho(x, t), ch)


H = lambda t: -mp.quad(lambda ch: rho(ch, t) * mp.log(rho(ch, t)) * 4 * mp.pi * mp.sin(ch)**2, [0, mp.pi / 2, mp.pi])
J = lambda t: mp.quad(lambda ch: drho(ch, t)**2 / rho(ch, t) * 4 * mp.pi * mp.sin(ch)**2, [0, mp.pi / 2, mp.pi])
ok1, det1 = True, []
for t in (mp.mpf('0.02'), mp.mpf('0.1')):
    lhs = mp.diff(H, t)
    ok1 &= abs(lhs - J(t)) < 1e-12 * abs(J(t)) and mp.diff(H, t) > 0
    det1.append(f"t={t}: dH/dt={mp.nstr(lhs,12)}, J={mp.nstr(J(t),12)}")
check("dH/dt = J under the heat flow on S^3 (and H rises)", ok1, "; ".join(det1))

# ---------------------------------------------------------------- P2
print("P2  Heisenberg from the Jacobian")
x = sp.symbols('x', real=True)
hbar = sp.Symbol('hbar', positive=True)
dens = {
    'Gaussian': sp.exp(-x**2 / 2) / sp.sqrt(2 * sp.pi),
    'two bumps': (sp.exp(-(x - 1)**2 / 2) + sp.exp(-(x + 1)**2 / 2)) / (2 * sp.sqrt(2 * sp.pi)),
    'sech^2': sp.sech(x)**2 / 2,
}
ok2, det2 = True, []
for name, r in dens.items():
    f = sp.lambdify(x, r, 'mpmath')
    fp = sp.lambdify(x, sp.diff(r, x), 'mpmath')
    psip = sp.lambdify(x, sp.diff(sp.sqrt(r), x), 'mpmath')
    Jv = mp.quad(lambda u: fp(u)**2 / f(u), [-mp.inf, 0, mp.inf])
    var = mp.quad(lambda u: u**2 * f(u), [-mp.inf, 0, mp.inf])
    p2 = mp.quad(lambda u: psip(u)**2, [-mp.inf, 0, mp.inf])          # <p^2>/hbar^2 for psi = sqrt(rho)
    cr = Jv * var
    ok2 &= cr >= 1 - 1e-20 and abs(p2 - Jv / 4) < 1e-20 and ((abs(cr - 1) < 1e-20) == (name == 'Gaussian'))
    det2.append(f"{name}: J Var = {mp.nstr(cr,8)}, Dx Dp/hbar = {mp.nstr(mp.sqrt(var * p2),8)}")
check("J Var >= 1 and <p^2> = hbar^2 J/4, so Dx Dp >= hbar/2; equality only for the Gaussian", ok2, "; ".join(det2))

# ---------------------------------------------------------------- P3
print("P3  Shannon's maximum entropy: the measure and the wall")
ent_unit_var = {
    'Gaussian': 0.5 * np.log(2 * np.pi * np.e),
    'uniform': np.log(np.sqrt(12)),
    'Laplace': 1 + np.log(2 / np.sqrt(2)),
}
mix = lambda u: 0.5 * (np.exp(-(u - 0.8)**2 / (2 * 0.6**2)) + np.exp(-(u + 0.8)**2 / (2 * 0.6**2))) / (0.6 * np.sqrt(2 * np.pi))
uu = np.linspace(-12, 12, 400001)
pm = mix(uu); du = uu[1] - uu[0]
sd = np.sqrt(np.sum(uu**2 * pm) * du)
ent_unit_var['mixture'] = -np.sum(pm * np.log(pm + 1e-300)) * du - np.log(sd)
check("(a) at fixed variance the Gaussian has the largest entropy",
      all(ent_unit_var['Gaussian'] > v + 1e-6 for k, v in ent_unit_var.items() if k != 'Gaussian'),
      ", ".join(f"{k}: {v:.4f}" for k, v in ent_unit_var.items()))
lev = np.arange(1, 61)
lam = lev**2 - 1.0
beta = 1 / 200.0
w = lev**2 * np.exp(-beta * lam)
p = w / w.sum()
S = lambda q: -np.sum(q * np.log(q / lev**2))           # entropy counting the n^2 modes per level
C = np.vstack([np.ones_like(lam), lam])                   # constraints: normalisation, mean lambda
_, _, Vt = np.linalg.svd(C)
null = Vt[2:].T
grad = lambda q: -(np.log(q / lev**2) + 1)                 # dS/dq_i; the Hessian is -diag(1/q): strictly concave
proj = lambda q: np.linalg.norm(null.T @ grad(q)) / np.linalg.norm(grad(q))
alt = lev**2 * (1 + lam)**-1.2; alt /= alt.sum()            # a non-Gibbs comparison
rng = np.random.default_rng(305)
check("(b) Gibbs weights: the entropy's gradient lies in the constraint span (stationary) and S is strictly concave, so a strict maximum; a non-Gibbs law is not stationary",
      proj(p) < 1e-12 and proj(alt) > 1e-3, f"projected gradient: Gibbs {proj(p):.1e}, power law {proj(alt):.2f}")

# ---------------------------------------------------------------- P4
print("P4  sampling: smooth and discrete at once")
dims = {}
for La in (20, 40, 80, 160):
    nmax = int(np.floor(np.sqrt(La**2 + 1)))
    dims[La] = sum(n * n for n in range(1, nmax + 1))
r3 = [dims[La] / La**3 for La in dims]
r2 = [dims[La] / La**2 for La in dims]
check("the walled leaf has sum n^2 ~ (Lambda a)^3/3 dimensions: finite, and volume-like, not area-like",
      abs(r3[-1] - 1 / 3) < 0.01 and r2[-1] > 4 * r2[0], f"dim/(La)^3: {', '.join(f'{v:.4f}' for v in r3)}")
nl = 12
chi_s = np.pi * (np.arange(nl) + 0.5) / nl
basis = lambda ch: np.array([np.sin(n * ch) / np.sin(ch) for n in range(1, nl + 1)]).T
coef = rng.normal(size=nl)
samples = basis(chi_s) @ coef
rec = np.linalg.solve(basis(chi_s), samples)
chk = np.linspace(0.05, np.pi - 0.05, 37)
check("a band-limited zonal configuration (12 levels) is rebuilt exactly from 12 samples",
      np.allclose(rec, coef, atol=1e-9) and np.allclose(basis(chk) @ rec, basis(chk) @ coef, atol=1e-8))

# ---------------------------------------------------------------- P5
print("P5  the last quantum carries the last bit")
Lam = mp.sqrt(6 * mp.pi)
Mend = 1 / (4 * Lam)
Sbh = lambda M: 4 * mp.pi * M**2
M_T = mp.findroot(lambda M: M - 1 / (8 * mp.pi * M), mp.mpf('0.2'))
M_nat = mp.findroot(lambda M: Sbh(M) - 1, mp.mpf('0.28'))
M_bit = mp.findroot(lambda M: Sbh(M) - mp.log(2), mp.mpf('0.23'))
check("S = 1 nat at 2 sqrt6 M_end; M = T at 2 sqrt3 M_end with S = 1/2 nat (Proposition 41.5)",
      abs(M_nat - 2 * mp.sqrt(6) * Mend) < 1e-20 and abs(M_T - 2 * mp.sqrt(3) * Mend) < 1e-20 and abs(Sbh(M_T) - mp.mpf(1) / 2) < 1e-20,
      f"M_nat={mp.nstr(M_nat,5)}, M_T={mp.nstr(M_T,5)} m_P")
check("one bit sits between them: the hole reaches one quantum just after it falls below one bit",
      M_nat > M_bit > M_T and abs(Sbh(M_T) / mp.log(2) - mp.mpf('0.7213')) < 1e-4,
      f"M_bit={mp.nstr(M_bit,5)} m_P; at the last quantum S = {mp.nstr(Sbh(M_T)/mp.log(2),4)} bits")

# ---------------------------------------------------------------- P6
print("P6  the Paneitz kernel is the four-dimensional Coulomb gas")
r = sp.symbols('r', positive=True)
lap = lambda f, dim: sp.diff(f, r, 2) + (dim - 1) / r * sp.diff(f, r)
check("ln r: Delta^2 = 0 in four dimensions and Delta = 0 in two, away from the origin (and Delta ln r = 2/r^2 in 4D)",
      sp.simplify(lap(lap(sp.log(r), 4), 4)) == 0 and sp.simplify(lap(sp.log(r), 2)) == 0 and sp.simplify(lap(sp.log(r), 4) - 2 / r**2) == 0)
ok6 = True
for _ in range(5):
    a_ = rng.normal(size=4); a_ /= np.linalg.norm(a_)
    b_ = rng.normal(size=4); b_ /= np.linalg.norm(b_)
    ang = np.arccos(np.clip(a_ @ b_, -1, 1))
    ok6 &= np.isclose(np.linalg.norm(a_ - b_), 2 * np.sin(ang / 2))
check("on the unit S^3 the chord at angle chi is 2 sin(chi/2): G_P is Dyson's circular log-gas potential", ok6)
th = rng.uniform(0, 2 * np.pi, size=7)
vdm = np.prod([abs(np.exp(1j * th[i]) - np.exp(1j * th[j]))**2 for i in range(7) for j in range(i + 1, 7)])
slater = abs(np.linalg.det(np.exp(1j * np.outer(np.arange(7), th))))**2
boltz = np.exp(-2 * sum(-np.log(2 * np.sin(abs(th[i] - th[j]) / 2)) for i in range(7) for j in range(i + 1, 7)))
check("beta = 2: the log-gas Boltzmann weight = the Vandermonde = the squared Slater determinant of free fermions",
      np.isclose(vdm, slater, rtol=1e-9) and np.isclose(boltz, vdm, rtol=1e-9), f"{vdm:.6e}")

# ---------------------------------------------------------------- P7
print("P7  Lee-Yang: positivity puts the zeros on the circle")


def ring_zeros(Jc, N=8, bt=1.0):
    coeffs = np.zeros(N + 1)
    for s in itertools.product([-1, 1], repeat=N):
        e = sum(s[i] * s[(i + 1) % N] for i in range(N))
        coeffs[s.count(1)] += np.exp(bt * Jc * e)
    return np.roots(coeffs[::-1])


zf = ring_zeros(+1.0)
za = ring_zeros(-1.0)
check("ferromagnetic ring: every zero in the fugacity on |z| = 1",
      np.allclose(np.abs(zf), 1, atol=1e-8), f"|z| in [{np.abs(zf).min():.6f}, {np.abs(zf).max():.6f}]")
check("antiferromagnetic ring: zeros leave the circle", np.max(np.abs(np.abs(za) - 1)) > 0.1,
      f"|z| in [{np.abs(za).min():.3f}, {np.abs(za).max():.3f}]")

print()
print(f"test_305: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
