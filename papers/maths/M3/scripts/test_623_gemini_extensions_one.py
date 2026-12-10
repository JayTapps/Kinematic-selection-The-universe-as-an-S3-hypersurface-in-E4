"""test_623 -- extensions from Gemini's review of 12 November 2026, batch one: the derivation results.

  P1 [exact] Negative mass is excluded near infinity. For the Schwarzschild end in isotropic form,
     g = (1 + M/2r)^4 delta, the realizability matrix M = -G has eigenvalues (2M/r^3, -M/r^3, -M/r^3) + O(r^-4)
     and det M = 2M^3/r^9 + O(r^-10), the sign of M. A smooth O(r^-2) addition to the metric leaves the leading
     term unchanged. Since det M = (det K)^2 >= 0 on a realizable leaf, an end with M < 0 is not realizable in any
     neighbourhood of infinity.
  P2 [numeric] Generations, the fifth gate. For -d^2/ds^2 + m^2 + U(s) along the advance, with U even and
     carrying bound states (U = -6 sech^2 s, two bound states), the reflection kernel G(-s, s') for s, s' > 0 has
     rank one: its second singular value is below 1e-10 of the first. The OS one-particle space per spatial mode is
     one-dimensional, so bound states along the advance cannot multiply species.
  P3 [exact + numeric] W_2 is Fisher information in n = 3. For g = rho^2 gamma on the unit S^3, with zonal rho,
     R(g) = rho^-2 (6 - 4 Lap zeta - 2|grad zeta|^2), zeta = ln rho, and W_2 = (1/2) int R dV_g = 3 int rho + int
     |grad rho|^2/rho (dV_gamma); checked for rho = 1 + 0.3 cos chi and 1 + 0.2 cos 2chi. With rho normalised to
     unit mean, int rho ln rho <= (1/6) int |grad rho|^2/rho (the sharp log-Sobolev inequality on S^3).
  P4 [exact + numeric] Alexandrov-Fenchel as concavity along the advance. With W_0' = W_1, W_1' = 2W_2,
     W_2' = 3W_3: (W_0^(1/3))'' = (2/9) W_0^(-5/3) (3 W_0 W_2 - W_1^2), (W_1^(1/2))'' = W_1^(-3/2)(3 W_1 W_3 - W_2^2),
     (ln W_0)'' = (2 W_0 W_2 - W_1^2)/W_0^2 <= -(1/3)((ln W_0)')^2. On the parallel bodies of the box with sides
     (1, 2, 3, 4) both inequalities hold strictly and all three concavities follow; on the ball they are equalities.
  P5 [exact] The free-energy identity is the Hamiltonian constraint. On the round leaf of radius l,
     F = E - TS = (W_2/4 pi G) - (1/2 pi l)(W_1/4G) = 3 pi l/4G, and rho_Lambda W_0(l) = (3/8 pi G l^2)(2 pi^2 l^3) is the
     same; it is int R dV/16 pi G = rho V at K_ij = 0, R = 6/l^2. The leaf today: a_0/l = sqrt(Omega_Lambda/|Omega_k|)
     >= 17.3 at |Omega_k| < 0.0023 (DESI DR2 + CMB, closed-window refit) and >= 27.9 at 0.00088 (with Lyman-alpha).
  P6 [exact] S5's Thomas-Fermi error. With N = sum n^2 and E = sum n^2 (n^2 - 1)/2 over n = 1..K, E_TF = (3N)^(5/3)/10
     exceeds E by the relative amount 25/(12 K^2) + O(K^-3), checked in exact rationals at K = 500 and 4000; at the
     leading order the excess is 5K^3/24 = (5/48) R N with R = 6.
  P7 [exact + numeric] G1's second bound. With S = W_1/4G, E = W_2/4 pi G, V = W_0, the two Alexandrov-Fenchel
     inequalities give E^3/V >= 27 pi/16 G^3, equality on the ball (E^3/V = 27 pi/16 G^3 exactly); it holds on the
     box's parallel bodies.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp

FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

# ---------------------------------------------------------------- helpers: Ricci of a diagonal 3-metric
def ricci_mixed_diag(gdiag, X):
    n = 3
    g = sp.diag(*gdiag); gi = sp.diag(*[1/v for v in gdiag])
    Gm = [[[sp.simplify(sum(gi[i, l]*(sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
                               for l in range(n))/2) for k in range(n)] for j in range(n)] for i in range(n)]
    Ric = sp.zeros(n)
    for j in range(n):
        for k in range(n):
            Ric[j, k] = sp.simplify(sum(sp.diff(Gm[i][j][k], X[i]) - sp.diff(Gm[i][j][i], X[k])
                                        + sum(Gm[i][i][l]*Gm[l][j][k] - Gm[i][k][l]*Gm[l][j][i] for l in range(n))
                                        for i in range(n)))
    mixed = (gi*Ric).applyfunc(sp.simplify)
    R = sp.simplify(sum(mixed[i, i] for i in range(n)))
    return mixed, R

r, th, ph, M, c2 = sp.symbols('r theta phi M c2', real=True)
rp = sp.Symbol('r', positive=True)

# ---------------------------------------------------------------- P1
print("P1  negative mass is excluded near infinity")
psi = 1 + M/(2*rp)
for label, conf in [("Schwarzschild, isotropic", psi**4), ("plus a smooth O(r^-2) term", psi**4 + c2/rp**2)]:
    gd = [conf, conf*rp**2, conf*rp**2*sp.sin(th)**2]
    mixed, R = ricci_mixed_diag(gd, [rp, th, ph])
    G = mixed - sp.Rational(1, 2)*R*sp.eye(3)
    Mm = -G
    eig = [sp.series(Mm[i, i], rp, sp.oo, 5).removeO() for i in range(3)]
    lead = [sp.limit(e*rp**3, rp, sp.oo) for e in eig]
    det_lead = sp.limit(sp.simplify(Mm.det())*rp**9, rp, sp.oo)
    ok = lead == [2*M, -M, -M] and sp.simplify(det_lead - 2*M**3) == 0 and all(Mm[i, j] == 0 for i in range(3) for j in range(3) if i != j)
    check(f"P1 {label}: M = -G has eigenvalues (2M, -M, -M)/r^3 at leading order; det M ~ 2M^3/r^9", ok,
          f"r^3 x eigenvalues -> {lead}, r^9 det -> {sp.factor(det_lead)}")

# ---------------------------------------------------------------- P2
print("P2  the OS reflection kernel along the advance has rank one")
L, Npts, m = 12.0, 1601, 0.7
s = np.linspace(-L, L, Npts); h = s[1] - s[0]
U = -6.0/np.cosh(s)**2
A = (np.diag(2.0/h**2 + m**2 + U) - np.diag(np.ones(Npts - 1)/h**2, 1) - np.diag(np.ones(Npts - 1)/h**2, -1))
evals = np.linalg.eigvalsh(A)
nbound = int(np.sum(evals < m**2 - 1e-9))
G = np.linalg.inv(A)/h
neg = np.where((s < -0.05) & (s > -8.0))[0]; pos = np.where((s > 0.05) & (s < 8.0))[0]
K = G[np.ix_(neg[::-1], pos)]
sv = np.linalg.svd(K, compute_uv=False)
check("P2 with two bound states of -6 sech^2 s, G(-s, s') (s, s' > 0) has rank one", nbound == 2 and sv[1]/sv[0] < 1e-10,
      f"bound states {nbound}, s2/s1 = {sv[1]/sv[0]:.2e}")

# ---------------------------------------------------------------- P3
print("P3  W_2 is Fisher information plus 3 int rho, in n = 3")
chi = sp.Symbol('chi', positive=True)
rho_f = sp.Function('rho')(chi)
gd = [rho_f**2, rho_f**2*sp.sin(chi)**2, rho_f**2*sp.sin(chi)**2*sp.sin(th)**2]
_, Rg = ricci_mixed_diag(gd, [chi, th, ph])
zeta = sp.log(rho_f)
lap = sp.diff(sp.sin(chi)**2*sp.diff(zeta, chi), chi)/sp.sin(chi)**2
formula = rho_f**-2*(6 - 4*lap - 2*sp.diff(zeta, chi)**2)
ok3a = sp.simplify(Rg - formula) == 0
mp.mp.dps = 25
def check_rho(expr):
    f = sp.lambdify(chi, expr, 'mpmath'); fp = sp.lambdify(chi, sp.diff(expr, chi), 'mpmath')
    Rn = sp.lambdify(chi, sp.simplify(formula.subs(rho_f, expr).doit()), 'mpmath')
    w = lambda x: 4*mp.pi*mp.sin(x)**2               # sphere-angle measure of the unit S^3
    W2 = mp.quad(lambda x: 0.5*Rn(x)*f(x)**3*w(x), [0, mp.pi])
    rhs = mp.quad(lambda x: (3*f(x) + fp(x)**2/f(x))*w(x), [0, mp.pi])
    vol = 2*mp.pi**2
    mean = mp.quad(lambda x: f(x)*w(x), [0, mp.pi])/vol
    q = lambda x: f(x)/mean
    ent = mp.quad(lambda x: q(x)*mp.log(q(x))*w(x), [0, mp.pi])/vol
    fis = mp.quad(lambda x: (fp(x)/mean)**2/q(x)*w(x), [0, mp.pi])/vol
    return abs(W2 - rhs) < mp.mpf('1e-15'), ent <= fis/6, (W2, rhs, ent, fis/6)
res = [check_rho(1 + sp.Rational(3, 10)*sp.cos(chi)), check_rho(1 + sp.Rational(1, 5)*sp.cos(2*chi))]
check("P3 R(rho^2 gamma) formula; W_2 = 3 int rho + int |grad rho|^2/rho; log-Sobolev with constant 1/6",
      ok3a and all(a and b for a, b, _ in res),
      f"cos chi: W2 = {mp.nstr(res[0][2][0], 12)}, entropy {mp.nstr(res[0][2][2], 6)} <= {mp.nstr(res[0][2][3], 6)}")

# ---------------------------------------------------------------- P4
print("P4  Alexandrov-Fenchel as concavity along the advance")
d = sp.Symbol('d')
W0f, W1f, W2f, W3f = [sp.Function(f'W{k}')(d) for k in range(4)]
subs = {sp.Derivative(W0f, d): W1f, sp.Derivative(W1f, d): 2*W2f, sp.Derivative(W2f, d): 3*W3f}
def dd(e):
    return sp.diff(e, d).subs(subs)
e1 = sp.simplify(dd(dd(W0f**sp.Rational(1, 3))) - sp.Rational(2, 9)*W0f**sp.Rational(-5, 3)*(3*W0f*W2f - W1f**2))
e2 = sp.simplify(dd(dd(sp.sqrt(W1f))) - W1f**sp.Rational(-3, 2)*(3*W1f*W3f - W2f**2))
e3 = sp.simplify(dd(dd(sp.log(W0f))) - (2*W0f*W2f - W1f**2)/W0f**2)
sides = [1, 2, 3, 4]
kappa = [1, 2, mp.pi, 4*mp.pi/3, mp.pi**2/2]
esym = [1, sum(sides), sum(sides[i]*sides[j] for i in range(4) for j in range(i+1, 4)),
        sum(sides[i]*sides[j]*sides[k] for i in range(4) for j in range(i+1, 4) for k in range(j+1, 4)), 24]
Vol = lambda t: mp.fsum(esym[j]*kappa[4 - j]*t**(4 - j) for j in range(5))
ok4 = True
for t0 in [mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(2)]:
    W0 = mp.diff(Vol, t0, 1); W1 = mp.diff(Vol, t0, 2); W2 = mp.diff(Vol, t0, 3)/2; W3 = mp.diff(Vol, t0, 4)/6
    ok4 &= abs(W3 - 2*mp.pi**2) < mp.mpf('1e-15')
    ok4 &= (W1**2 > 3*W0*W2) and (W2**2 > 3*W1*W3)
    Hp = W1/W0; Hpp = (2*W0*W2 - W1**2)/W0**2
    ok4 &= Hpp < -Hp**2/3
ok4b = True
a = sp.Symbol('a', positive=True)
B = [2*sp.pi**2*a**3, 6*sp.pi**2*a**2, 6*sp.pi**2*a, 2*sp.pi**2]
ok4b = sp.simplify(B[1]**2 - 3*B[0]*B[2]) == 0 and sp.simplify(B[2]**2 - 3*B[1]*B[3]) == 0
check("P4 the three concavity identities; strict on the box's parallel bodies (W_3 = 2 pi^2), equalities on the ball",
      e1 == 0 and e2 == 0 and e3 == 0 and ok4 and ok4b)

# ---------------------------------------------------------------- P5
print("P5  the free-energy identity is the integrated Hamiltonian constraint")
l, Gs = sp.symbols('l G', positive=True)
W0l, W1l, W2l = 2*sp.pi**2*l**3, 6*sp.pi**2*l**2, 6*sp.pi**2*l
F = W2l/(4*sp.pi*Gs) - (1/(2*sp.pi*l))*(W1l/(4*Gs))
rhoL = 3/(8*sp.pi*Gs*l**2)
ok5 = sp.simplify(F - 3*sp.pi*l/(4*Gs)) == 0 and sp.simplify(rhoL*W0l - F) == 0 and sp.simplify((6/l**2)/(16*sp.pi*Gs) - rhoL) == 0
r1 = mp.sqrt(mp.mpf('0.685')/mp.mpf('0.0023')); r2 = mp.sqrt(mp.mpf('0.685')/mp.mpf('0.00088'))
check("P5 rho_Lambda W_0(l) = F(l) = 3 pi l/4G = int R dV/16 pi G; a_0/l >= 17.3 (|Omega_k| < 0.0023), 27.9 (0.00088)",
      ok5 and abs(r1 - mp.mpf('17.26')) < 0.05 and abs(r2 - mp.mpf('27.90')) < 0.05, f"{mp.nstr(r1, 4)}, {mp.nstr(r2, 4)}")

# ---------------------------------------------------------------- P6
print("P6  S5: the Thomas-Fermi error is 25/(12 K^2)")
Ks = sp.Symbol('K', positive=True)
nn = sp.Symbol('n', integer=True, positive=True)
Nsum = sp.factor(sp.summation(nn**2, (nn, 1, Ks)))
Esum = sp.factor(sp.summation(nn**2*(nn**2 - 1)/2, (nn, 1, Ks)))
ok6 = True
for Kv in [500, 4000]:
    Nv = sp.Integer(Nsum.subs(Ks, Kv)); Ev = sp.Rational(Esum.subs(Ks, Kv))
    ETF = mp.mpf(3*Nv)**(mp.mpf(5)/3)/10
    rel = ETF/mp.mpf(Ev) - 1
    ok6 &= abs(rel/(mp.mpf(25)/(12*Kv**2)) - 1) < mp.mpf(10)/Kv
check("P6 E_TF/E - 1 = 25/(12 K^2) + O(K^-3) at K = 500, 4000; leading excess 5K^3/24 = (5/48) R N, R = 6",
      ok6 and sp.simplify(Esum - (Ks**5/10 + Ks**4/4 - Ks**2/4 - Ks/10)) == 0
      and sp.simplify(sp.Rational(5, 48)*6*Ks**3/3 - 5*Ks**3/24) == 0)

# ---------------------------------------------------------------- P7
print("P7  G1's second Alexandrov-Fenchel bound")
E_b = B[2]/(4*sp.pi*Gs); V_b = B[0]
ok7 = sp.simplify(E_b**3/V_b - 27*sp.pi/(16*Gs**3)) == 0
okbox = True
for t0 in [mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(2)]:
    W0 = mp.diff(Vol, t0, 1); W2 = mp.diff(Vol, t0, 3)/2
    okbox &= (W2/(4*mp.pi))**3/W0 > 27*mp.pi/16
check("P7 E^3/V >= 27 pi/16 G^3: equality on the ball, strict on the box's parallel bodies", ok7 and okbox)

print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
