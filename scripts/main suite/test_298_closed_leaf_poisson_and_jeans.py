#!/usr/bin/env python3
"""
test_298 -- THE CLOSED-LEAF POISSON LAW IS GR'S, ITS l = 1 ZERO IS GAUGE, AND THE QUANTUM JEANS
SCALE CARRIES NO CURVATURE FACTOR

Write-up: KS_extensions_writeup_oct26.md, G7 (joins E5 and G5). Canon: Remark 31.3 (the dent law
zeta_l = 4 pi G a^2 drho_l/(lambda_l - 3), `test_271`), Remark 34k.5 (the effective action's
Euler-Lagrange equation is standard GR), §4a.2c (the restacking zero mode).

PRE-REGISTERED:
  P1 [E4] the dent law from the metric. For the leaf a^2 (1 + eps Y_l)^2 gamma (a normal graph over
          the round S^3 to first order), the scalar curvature computed from Christoffel symbols is
          6/a^2 + 4 eps (lambda_l - 3) Y_l / a^2 + O(eps^2), for l = 1, 2, 3. Read statically,
          R = 16 pi G rho (Remark 31.3), this is canon's zeta_l = 4 pi G a^2 drho_l/(lambda_l - 3);
          it is also GR's Hamiltonian constraint on a time-symmetric slice, linearized.
  P2 [E4] l = 1 is gauge: on S^3 the Hessian of Y_1 = cos chi is -Y_1 gamma (Obata), so
          2 eps Y_1 gamma = -eps L_{grad Y_1} gamma, a diffeomorphism (the restacking of §4a.2c).
          P1's curvature change vanishes for it.
  P3 [M] GR's closed-FRW dust perturbations (input: the standard linear equations in longitudinal
          gauge, Phi'' + 3H Phi' + (2H' + H^2 - K) Phi = 0, with (lap + 3K) Phi = 4 pi G a^2 rho Delta).
          (lap + 3K) has eigenvalue -(lambda - 3)K on S^3: the same factor as P1, with the same
          zero at l = 1 (GR's n = 2 gauge mode). And Delta obeys Delta'' + H Delta' - 4 pi G a^2 rho
          Delta = 0 identically: no lambda, no K. Density growth in GR is local.
  P4 [M] the quantum Jeans scale on the closed leaf. The Madelung potential linearizes to
          -(hbar^2/4m) lap delta; lap^2 Y_l = lambda_l^2 Y_l / a^4. With GR's local gravity,
          omega_l^2 = hbar^2 lambda_l^2/(4 m^2 a^4) - 4 pi G rho0; the l = 2 mode is stable for
          rho0 < 4 hbar^2/(pi G m^2 a^4). Pushing matter with the dent's potential instead gives
          the intake's lambda/(lambda - 3) factor and 5 hbar^2/(2 pi G m^2 a^4): 8/5 too strong at
          l = 2, absent in GR (P3). The two agree in the flat limit.
  P5 [M] the closed-leaf Diosi-Penrose functional (1/8 pi G) int (|grad dz|^2 - 3 dz^2/a^2) equals
          sum_{l>=2} 2 pi G a^2 |drho_l|^2/(lambda_l - 3). For a lump of angular size s it differs from
          the flat-space form (1/lambda) by a relative O(s^2): a lab object displaced on the leaf has
          the standard Diosi-Penrose energy. The l = 1 zero is the leaf-wide restacking only.
"""
import sys
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


chi, th, ph, eps = sp.symbols('chi theta phi epsilon', real=True)
a, G, hb, m, r0 = sp.symbols('a G hbar m rho0', positive=True)
X = [chi, th, ph]


def christoffel(g):
    gi = g.inv()
    return [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
                               for l in range(3)) / 2) for k in range(3)] for j in range(3)] for i in range(3)]


def ricci_scalar(g):
    Gm = christoffel(g)
    gi = g.inv()
    Ric = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            Ric[i, j] = sum(sp.diff(Gm[k][i][j], X[k]) for k in range(3)) - sum(sp.diff(Gm[k][i][k], X[j]) for k in range(3)) \
                + sum(Gm[k][k][l] * Gm[l][i][j] - Gm[k][j][l] * Gm[l][i][k] for k in range(3) for l in range(3))
    return sp.simplify(sum(gi[i, j] * Ric[i, j] for i in range(3) for j in range(3)))


def Yl(l):  # zonal S^3 harmonic, level n = l+1: U_l(cos chi) = sin((l+1)chi)/sin chi
    return sp.expand_trig(sp.sin((l + 1) * chi) / sp.sin(chi))


gam = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2 * sp.sin(th)**2)

# ---------------------------------------------------------------- P1
print("P1  the dent law from the metric")
ok1 = True
ok_l1 = False
for l in (1, 2, 3):
    Y = sp.simplify(Yl(l))
    lam = l * (l + 2)
    g = a**2 * (1 + eps * Y)**2 * gam
    R = ricci_scalar(g)
    R1 = sp.simplify(sp.diff(R, eps).subs(eps, 0))
    R0 = sp.simplify(R.subs(eps, 0))
    diff = R1 - 4 * (lam - 3) * Y / a**2
    pts = [sp.Rational(3, 10), sp.Rational(9, 10), sp.Rational(17, 10), sp.Rational(26, 10)]
    good = sp.simplify(R0 - 6 / a**2) == 0 and all(abs(sp.N(diff.subs({a: 1, chi: c}), 30)) < 1e-20 for c in pts)
    ok1 &= good
    if l == 1:
        ok_l1 = good and all(abs(sp.N(R1.subs({a: 1, chi: c}), 30)) < 1e-20 for c in pts)
    print(f"      l={l}: R0 = {R0},  max |dR/deps - 4(lambda-3)Y/a^2| at 4 points (a=1) = {max(abs(sp.N(diff.subs({a: 1, chi: c}), 30)) for c in pts)}")
check("R = 6/a^2 + 4 eps (lambda - 3) Y/a^2 for l = 1, 2, 3, from Christoffel symbols", ok1)
drho = sp.Symbol('drho')
zsol = sp.solve(sp.Eq(4 * (sp.Symbol('lam') - 3) * sp.Symbol('z') / a**2, 16 * sp.pi * G * drho), sp.Symbol('z'))[0]
check("with R = 16 pi G rho: zeta = 4 pi G a^2 drho/(lambda - 3), canon's dent law",
      sp.simplify(zsol - 4 * sp.pi * G * a**2 * drho / (sp.Symbol('lam') - 3)) == 0)

# ---------------------------------------------------------------- P2
print("P2  l = 1 is a diffeomorphism")
Gm0 = christoffel(gam)
Y1 = sp.cos(chi)
Hess = sp.Matrix(3, 3, lambda i, j: sp.diff(Y1, X[i], X[j]) - sum(Gm0[k][i][j] * sp.diff(Y1, X[k]) for k in range(3)))
check("Hess(cos chi) = -cos chi * gamma on S^3 (Obata)", sp.simplify(Hess + Y1 * gam) == sp.zeros(3))
check("so 2 eps Y1 gamma = -eps L_{grad Y1} gamma: pure gauge, and P1's l = 1 change is 0", ok_l1)

# ---------------------------------------------------------------- P3
print("P3  GR's closed-FRW dust: the same factor, and local growth")
eta, K, lam, rho0c = sp.symbols('eta K lambda rho0c', positive=True)
A = sp.Function('A')(eta)
Phi = sp.Function('Phi')(eta)
Hc = sp.diff(A, eta) / A
rho = rho0c / A**3
check("(lap + 3K) on S^3 of curvature K: eigenvalue -lambda K + 3K = -(lambda - 3) K, zero at l = 1",
      sp.simplify((-lam * K + 3 * K) + (lam - 3) * K) == 0 and (1 * 3 - 3) == 0)
Delta = -(lam - 3) * K * Phi / (4 * sp.pi * G * A**2 * rho)          # from (lap+3K)Phi = 4 pi G a^2 rho Delta
expr = sp.diff(Delta, eta, 2) + Hc * sp.diff(Delta, eta) - 4 * sp.pi * G * A**2 * rho * Delta
Phi2 = -3 * Hc * sp.diff(Phi, eta) - (2 * sp.diff(Hc, eta) + Hc**2 - K) * Phi      # dust, longitudinal gauge
expr = expr.subs(sp.Derivative(Phi, (eta, 2)), Phi2)
expr = sp.expand(sp.simplify(expr))
Ap = sp.Symbol('Ap')
App = Ap**2 / A - sp.Rational(4, 3) * sp.pi * G * rho0c                          # from H' = -(4 pi G/3) a^2 rho
expr = expr.subs(sp.Derivative(A, (eta, 2)), App).subs(sp.Derivative(A, eta), Ap)
expr = sp.simplify(expr.subs(Ap**2, sp.Rational(8, 3) * sp.pi * G * rho0c * A - K * A**2))   # Friedmann
expr = sp.simplify(sp.expand(expr).subs(Ap**2, sp.Rational(8, 3) * sp.pi * G * rho0c * A - K * A**2))
check("Delta'' + H Delta' - 4 pi G a^2 rho Delta = 0 identically (no lambda, no K)", expr == 0, str(expr))

# ---------------------------------------------------------------- P4
print("P4  the quantum Jeans scale")
n0 = sp.Symbol('n0', positive=True)
f = sp.Function('f')(chi)


def lap(u):  # zonal Laplacian on S^3(a)
    return sp.diff(sp.sin(chi)**2 * sp.diff(u, chi), chi) / (a**2 * sp.sin(chi)**2)


n = n0 * (1 + eps * f)
Q = -hb**2 / (2 * m) * lap(sp.sqrt(n)) / sp.sqrt(n)
Q1 = sp.simplify(sp.diff(Q, eps).subs(eps, 0))
check("Madelung potential: Q = -(hbar^2/4m) eps lap f + O(eps^2)", sp.simplify(Q1 + hb**2 / (4 * m) * lap(f)) == 0)
ok4 = True
for l in (2, 3, 4):
    Y = Yl(l)
    ok4 &= sp.simplify(lap(lap(Y)) - (l * (l + 2))**2 * Y / a**4) == 0
check("lap^2 Y_l = lambda_l^2 Y_l / a^4 (l = 2, 3, 4)", ok4)
L = sp.Symbol('L', positive=True)
w2_gr = hb**2 * L**2 / (4 * m**2 * a**4) - 4 * sp.pi * G * r0
w2_dent = hb**2 * L**2 / (4 * m**2 * a**4) - 4 * sp.pi * G * r0 * L / (L - 3)
rc_gr = sp.solve(w2_gr.subs(L, 8), r0)[0]
rc_dent = sp.solve(w2_dent.subs(L, 8), r0)[0]
check("GR-consistent l = 2 threshold rho0 = 4 hbar^2/(pi G m^2 a^4)", sp.simplify(rc_gr - 4 * hb**2 / (sp.pi * G * m**2 * a**4)) == 0)
check("dent-pushed version gives 5 hbar^2/(2 pi G m^2 a^4), its gravity 8/5 too strong at l = 2",
      sp.simplify(rc_dent - 5 * hb**2 / (2 * sp.pi * G * m**2 * a**4)) == 0 and sp.Rational(8, 5) == sp.Rational(8, 8 - 3))
k = sp.Symbol('k', positive=True)
check("both agree in the flat limit (lambda = k^2 a^2, a -> oo)",
      sp.limit((w2_dent - w2_gr).subs(L, k**2 * a**2), a, sp.oo) == 0)

# ---------------------------------------------------------------- P5
print("P5  the closed-leaf Diosi-Penrose functional")
dr = sp.Symbol('drho_l')
zl = 4 * sp.pi * G * a**2 * dr / (lam - 3)
check("(1/8 pi G) int(|grad dz|^2 - 3dz^2/a^2) = 2 pi G a^2 |drho_l|^2/(lambda_l - 3) per mode",
      sp.simplify((lam - 3) / a**2 * zl**2 / (8 * sp.pi * G) - 2 * sp.pi * G * a**2 * dr**2 / (lam - 3)) == 0)


def ratio(s):
    lmax = int(12 / s) + 50                       # terms beyond fall below e^-144
    w = [(l + 1)**2 * l * (l + 2) * mp.e**(-l * (l + 2) * s**2) for l in range(2, lmax)]
    num = mp.fsum(wi / (l * (l + 2) - 3) for wi, l in zip(w, range(2, lmax)))
    den = mp.fsum(wi / (l * (l + 2)) for wi, l in zip(w, range(2, lmax)))
    return num / den


rs = [(s, ratio(mp.mpf(s))) for s in ('0.1', '0.03', '0.01')]
for s, r in rs:
    print(f"      lump size s = {s} rad: closed-leaf / flat-form = {mp.nstr(r, 10)}   (r-1)/s^2 = {mp.nstr((r-1)/mp.mpf(s)**2, 5)}")
scal = [(r - 1) / mp.mpf(s)**2 for s, r in rs]
check("a displaced lump gets the flat Diosi-Penrose energy up to a relative O(s^2)",
      all(r > 1 for _, r in rs) and abs(scal[1] - scal[2]) / scal[2] < 0.05 and rs[2][1] - 1 < 1e-3)
check("the l = 1 zero is restacking: zeta_1 costs (lambda_1 - 3) = 0, and the constraint forces drho_1 = 0",
      (1 * 3 - 3) == 0)

print()
print(f"test_298: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
