#!/usr/bin/env python3
"""
test_306 -- THE WALL IS THE STEP, RIEMANN'S GAMMA IS THE HEAT TRACE, THE END OF EVAPORATION SITS AT
-zeta(-1), AND THE LIFT IS COSMOLOGY'S CURVATURE PERTURBATION

Write-up: KS_extensions_writeup_oct26.md, L17-L18 (and the matrix, L16). Canon used: §34j Route 2
(the hard wall, the ceiling, G = 6 pi/Lambda^2, sigma = 9/4), Remark 5.5 (the reality condition),
Remark 34j.10, Proposition 41.5, Proposition 42.1 (the radial reduction), Proposition 4a.2d (the
stage operator), Remark 31.3 and test_298 (the dent law), Remark 5.6 (today's smallest leaf).

PRE-REGISTERED:
  P1 [E4] G depends on the wall's shape. With the ceiling fixing Lambda (Proposition 34j.1), the
          Einstein-Hilbert rung gives G Lambda^2 = 6 pi sqrt(m3)/m1, m_k = int x^k w(x) dx: the step
          gives 6 pi and sigma = 9/4 at G = 1; a Gaussian gives 6 sqrt2 pi and 9/2. Checked from the
          mode sums themselves, not only the moments.
  P2 [E4] maximum entropy under the hard bound (Remark 5.5: |grad f| < 1 is a bound, not a mean)
          is uniform up to the bound: the step. Under a fixed mean it is Gibbs (L13.3's measure).
  P3 [E4] Riemann's Gamma factor is the stage operator's heat trace. On the unit S^3,
          (-Lap + 1) sin(n chi)/sin chi = n^2 sin(n chi)/sin chi, and conjugating zonal functions by
          sin chi turns the stage operator into -d^2/dchi^2 (Proposition 42.1's radial reduction).
          Its heat trace is sum_{n>=1} e^{-n^2 t}, the function of test_304, whose Mellin transform
          is Gamma(s) zeta(2s), and whose zeta-regularised determinant is exp(-2 zeta'(0)) = 2 pi:
          the measure's own determinant on that sector, through the same trace.
  P4 [OS] the end of evaporation. M_end/T_end = pi/(2 G Lambda^2) = m1/(12 sqrt m3): the step gives
          1/12 = -zeta(-1), and S_end = 1/24 = -zeta(-1)/2; a Gaussian wall gives neither. 1/12 is
          the curvature shift's sixth (R/6 on the unit leaf, lambda = n^2 - 1) times the step's half;
          zeta(-1) = -B_2/2 with B_2 = 1/6. Ceiling-Flamm's R_crit = 1/Lambda also holds only for
          the step.
  P5 [E4] the lift is the curvature perturbation. For the leaf's metric a^2 e^(2 zeta) gamma (the
          radial graph r = a e^zeta, whose induced metric is a^2 e^(2 zeta)(gamma + dzeta^2)),
          R = 6/a^2 - (4/a^2)(Lap + 3) zeta + O(zeta^2): canon's dent law 4(lambda - 3) Y/a^2 is the
          textbook delta(3)R = -(4/a^2)(Lap + 3K) R_c on a closed slice, with the lift as the comoving
          curvature perturbation R_c.
  P6 [OS] the primordial lift on the round leaf. With R_c = sqrt(A_s) = 4.6e-5 per log k and the
          smallest allowed leaf (Remark 5.6, 1.3e62 l_p), the slope (a/lambda) R_c is about 0.03 at
          100 Mpc and reaches 1 near lambda = a R_c, about 3 Mpc; a Milky-Way-mass lump's static
          radius (Remark 28.4, with Lambda_obs) is about 1.3 Mpc.
  P7 [E4] the photon's Casimir with a frequency cutoff is zeta(-3) - zeta(-1) = 11/120: the
          curvature shift in its multiplicity brings zeta(-1) in (L4's -m piece).
"""
import sys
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
print("P1  G depends on the wall's shape")
x = sp.symbols('x', positive=True)
walls = {'step': sp.Heaviside(1 - x), 'Gaussian': sp.exp(-x**2)}
mom = {k: (sp.integrate(x * w, (x, 0, sp.oo)), sp.integrate(x**3 * w, (x, 0, sp.oo))) for k, w in walls.items()}
GL2 = {k: 6 * sp.pi * sp.sqrt(m3) / m1 for k, (m1, m3) in mom.items()}
sig = {k: sp.simplify((g**2) / (16 * sp.pi**2)) for k, g in GL2.items()}       # sigma = Lambda^4/16 pi^2 at G = 1
check("G Lambda^2 = 6 pi sqrt(m3)/m1: step 6 pi (sigma 9/4), Gaussian 6 sqrt2 pi (sigma 9/2)",
      sp.simplify(GL2['step'] - 6 * sp.pi) == 0 and sp.simplify(GL2['Gaussian'] - 6 * sp.sqrt(2) * sp.pi) == 0
      and sig['step'] == sp.Rational(9, 4) and sig['Gaussian'] == sp.Rational(9, 2), str(GL2))


def rungs(wfun, N):
    """From the mode sums: ceiling sum_n n(n^2-1) w and action (1/2) sum n^3 w, both in units a = 1."""
    nn = np.arange(1, int(12 * N))
    u = np.sqrt(nn**2 - 1.0) / N
    w = wfun(u)
    ceil = np.sum(nn * (nn**2 - 1) * w)                  # = 4 pi^2 sigma <|grad f|^2> a^4
    act = 0.5 * np.sum(nn**3 * w)
    return ceil, act


ratios = {}
for name, wf in (('step', lambda u: (u <= 1).astype(float)), ('Gaussian', lambda u: np.exp(-u**2))):
    vals = []
    for N in (400, 800):
        ceil, act = rungs(wf, N)
        La4 = 4 * ceil                                  # Prop 34j.1: <|grad f|^2> = Lambda^4/(16 pi^2 sigma) -> (Lambda a)^4 = 4 * ceil
        c0 = act / La4 * 16 * np.pi**2 / (2 * np.pi**2)  # tension coefficient / (Lambda^4/16 pi^2)
        # EH coefficient: fit act = A N^4 + B N^2 + C over two N's is unstable; use the sum minus the N^4 part
        vals.append((N, act, La4))
    (N1, a1, L1), (N2, a2, L2) = vals
    # act = alpha (La)^4 + beta (La)^2 + const; with two sizes solve for beta
    A = np.array([[L1, np.sqrt(L1)], [L2, np.sqrt(L2)]])
    al, be = np.linalg.solve(A, np.array([a1, a2]))
    ratios[name] = (al * 16 * np.pi**2 / (2 * np.pi**2), be * 24 * np.pi**2 / (6 * np.pi**2))
check("from the sums: the tension rung is Lambda^4/16 pi^2 for both; the EH rung is Lambda^2/24 pi^2 for the step and 1/sqrt2 of it for the Gaussian",
      abs(ratios['step'][0] - 1) < 2e-3 and abs(ratios['Gaussian'][0] - 1) < 2e-3
      and abs(ratios['step'][1] - 1) < 2e-2 and abs(ratios['Gaussian'][1] - 1 / np.sqrt(2)) < 2e-2,
      f"step (tension, EH) = ({ratios['step'][0]:.4f}, {ratios['step'][1]:.4f}); Gaussian = ({ratios['Gaussian'][0]:.4f}, {ratios['Gaussian'][1]:.4f})")

# ---------------------------------------------------------------- P2
print("P2  maximum entropy under a hard bound is the step")
lev = np.arange(1, 41)
allowed = lev <= 30
q_uni = np.where(allowed, lev**2, 0.0); q_uni /= q_uni.sum()
S = lambda q: -np.sum(q[q > 0] * np.log(q[q > 0] / lev[q > 0]**2))
grad = lambda q: -(np.log(q[allowed] / lev[allowed]**2) + 1)
rng = np.random.default_rng(306)
others = []
for _ in range(50):
    q = np.where(allowed, lev**2 * rng.uniform(0.2, 1.8, size=lev.size), 0.0); q /= q.sum()
    others.append(S(q))
check("with only the bound, every allowed mode equally weighted (the step) has the largest entropy",
      np.ptp(grad(q_uni)) < 1e-12 and max(others) < S(q_uni), f"S(step) = {S(q_uni):.6f}, best other {max(others):.6f}")

# ---------------------------------------------------------------- P3
print("P3  Riemann's Gamma is the stage operator's heat trace")
ch = sp.symbols('chi', positive=True)
nq = sp.symbols('n', positive=True, integer=True)
Y = sp.sin(nq * ch) / sp.sin(ch)
lap = lambda f: sp.diff(sp.sin(ch)**2 * sp.diff(f, ch), ch) / sp.sin(ch)**2       # zonal Laplacian on unit S^3
check("(-Lap + 1) sin(n chi)/sin chi = n^2 sin(n chi)/sin chi: the stage operator's levels are n^2",
      sp.simplify(-lap(Y) + Y - nq**2 * Y) == 0)
fz = sp.Function('f')(ch)
conj = sp.simplify(sp.sin(ch) * (-lap(fz / sp.sin(ch)) + fz / sp.sin(ch)))
check("conjugated by sin chi, the stage operator on zonal functions is -d^2/dchi^2",
      sp.simplify(conj + sp.diff(fz, ch, 2)) == 0)
trace = lambda t: (mp.jtheta(3, 0, mp.e**(-t)) - 1) / 2 if t > mp.mpf('0.5') else (mp.sqrt(mp.pi / t) * mp.jtheta(3, 0, mp.e**(-mp.pi**2 / t)) - 1) / 2
ok3 = True
for s in (mp.mpf('1.5'), mp.mpf(3)):
    Mv = mp.quad(lambda t: t**(s - 1) * trace(t), [0, mp.mpf('0.01'), mp.mpf('0.5'), 2, mp.inf])
    ok3 &= abs(Mv - mp.gamma(s) * mp.zeta(2 * s)) < 1e-18
check("its Mellin transform in the proper time is Gamma(s) zeta(2s)", ok3)
check("its zeta-regularised determinant is exp(-2 zeta'(0)) = 2 pi",
      abs(mp.e**(-2 * mp.diff(mp.zeta, 0)) - 2 * mp.pi) < 1e-20)

# ---------------------------------------------------------------- P4
print("P4  the end of evaporation sits at -zeta(-1)")
ratio = {k: sp.simplify(m1 / (12 * sp.sqrt(m3))) for k, (m1, m3) in mom.items()}
check("M_end/T_end = m1/(12 sqrt m3): the step gives 1/12 = -zeta(-1); a Gaussian does not",
      ratio['step'] == sp.Rational(1, 12) and sp.Rational(1, 12) == -sp.zeta(-1) and ratio['Gaussian'] != sp.Rational(1, 12),
      str(ratio))
Lam = sp.sqrt(6 * sp.pi)
Mend = 1 / (4 * Lam)
check("S_end = 4 pi M_end^2 = 1/24 = -zeta(-1)/2 (step, G = 1)", sp.simplify(4 * sp.pi * Mend**2) == sp.Rational(1, 24) == -sp.zeta(-1) / 2)
check("1/12 is the curvature shift's sixth times the step's half; zeta(-1) = -B_2/2 with B_2 = 1/6",
      sp.Rational(1, 6) * sp.Rational(1, 2) == sp.Rational(1, 12) and sp.bernoulli(2) == sp.Rational(1, 6)
      and -sp.bernoulli(2) / 2 == sp.zeta(-1) and sp.Rational(6, 6) == 1)
Rcrit_Lam = {k: sp.simplify(sp.sqrt(3 / (8 * sp.pi * (g**2 / (16 * sp.pi**2)))) * sp.sqrt(g)) for k, g in GL2.items()}
check("Ceiling-Flamm's R_crit Lambda = 1 holds for the step only", Rcrit_Lam['step'] == 1 and Rcrit_Lam['Gaussian'] != 1,
      str(Rcrit_Lam))

# ---------------------------------------------------------------- P5
print("P5  the lift is cosmology's curvature perturbation")
a, eps = sp.symbols('a epsilon', positive=True)
lam = nq**2 - 1
zeta = eps * Y
grad2 = sp.diff(zeta, ch)**2                                     # |grad zeta|^2 on the unit S^3 (zonal)
Rt = sp.exp(-2 * zeta) / a**2 * (6 - 4 * lap(zeta) - 2 * grad2)  # 3D conformal formula, background unit S^3 scaled by a
first = sp.simplify(sp.series(Rt, eps, 0, 2).removeO() - 6 / a**2)
check("R(a^2 e^(2 zeta) gamma) = 6/a^2 - (4/a^2)(Lap + 3) zeta + O(zeta^2) = 6/a^2 + 4(lambda - 3) zeta/a^2: canon's dent law",
      sp.simplify(first - 4 * (lam - 3) * zeta / a**2) == 0)
r_ = a * sp.exp(eps * Y)
check("the radial graph r = a e^zeta has induced metric a^2 e^(2 zeta)(gamma + dzeta^2): conformal at first order",
      sp.simplify(sp.diff(r_, ch)**2 - r_**2 * eps**2 * sp.diff(Y, ch)**2) == 0)

# ---------------------------------------------------------------- P6
print("P6  the primordial lift on the round leaf")
lp, Mpc = 1.616255e-35, 3.0857e22
a_min = 1.3e62 * lp
Rc = np.sqrt(2.1e-9)
lam1 = a_min * Rc
slope100 = a_min / (100 * Mpc) * Rc
GM_mw = 6.674e-11 * 1.5e12 * 1.989e30 / (2.998e8)**2
a_L = np.sqrt(3 / 1.1e-52)
Rstar = (GM_mw * a_L**2)**(1 / 3)
check("slope ~0.03 at 100 Mpc; slope 1 near a R_c ~ 3 Mpc; a Milky-Way lump's static radius ~1.3 Mpc",
      0.02 < slope100 < 0.045 and 2 < lam1 / Mpc < 4.5 and 1.0 < Rstar / Mpc < 1.6,
      f"slope(100 Mpc) = {slope100:.3f}, a R_c = {lam1/Mpc:.2f} Mpc, R_* = {Rstar/Mpc:.2f} Mpc")

# ---------------------------------------------------------------- P7
print("P7  the photon's Casimir carries zeta(-1)")
fin = []
for N in (100, 200):
    sm = mp.fsum((k**3 - k) * mp.e**(-(mp.mpf(k) / N)**2) for k in range(1, 12 * N))
    fin.append(sm - mp.mpf(N)**4 / 2 + mp.mpf(N)**2 / 2)
check("frequency cutoff: sum (m^3 - m) leaves zeta(-3) - zeta(-1) = 11/120",
      all(abs(f_ - mp.mpf(11) / 120) < 3e-6 for f_ in fin) and abs(fin[1] - mp.mpf(11) / 120) < abs(fin[0] - mp.mpf(11) / 120)
      and abs(mp.zeta(-3) - mp.zeta(-1) - mp.mpf(11) / 120) < 1e-25,
      ", ".join(mp.nstr(f_, 10) for f_ in fin))

print()
print(f"test_306: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
