"""test_687: Claude's independent checks of Gemini's further-explore extensions (11-13 December 2026).

Each check recomputes a claim of working docs/current/further_explore_11dec26/ by a route of its own, not by
re-running Gemini's scripts (tests 3050-3058).

Registered checks (all must PASS):
  P1  Kerr's Doran leaf (derivation §32, Proposition 32.2), from the metric's own Christoffel symbols at
      (r, x, M, a) = (2, 1/2, 1, 1/2): the 1-form d(phi~) is an eigen-1-form of M = -h^{-1} G(h)
      (M^phi_r = M^phi_x = 0) with eigenvalue M a^2 r (1 + x^2)/Sigma^3, while the coordinate vector
      d/d(phi~) is not an eigenvector (M^r_phi, M^x_phi nonzero). This corrects Theorem 32.4a's wording.
  P2  The half-sum B = (1/2)(Lambda_in + Lambda_out) of the ambient Dirichlet-to-Neumann maps of
      S^p(1) x R^{n-p} in E^{n+1}, by Debye's uniform expansions of I_nu and K_nu (not the Riccati or
      Kohn-Nirenberg route of test_3052): the first heat coefficient of B^2, R/6 - <q0>, equals
      (n - 3)[|K^tf|^2/(4(n + 2)) - R/(12n)] exactly on ten cylinders with 2 <= n <= 5, and vanishes for every
      cylinder at n = 3 (Piece 2, Theorem 3.1(3)).
  P3  The explicit map X^L of Piece 4, (4.2), is a spacelike isometric embedding of Sol
      (e^{2z} du^2 + e^{-2z} dv^2 + dz^2) in AdS_4(-1) inside R^{3,2}, with unit timelike normal N^L and shape
      operator +-diag(sqrt2 e^{-z}, -sqrt2 e^{z}, 0).
  P4  The odd-sphere Casimir energies of Piece 8's table from the zeta-regularised sum
      (1/2) sum N d_m(N): 1/240, -31/60480, 289/3628800, -317/22809600 (S^3 to S^9), and the S^9 entropy
      coefficient of zeta(7)/pi^6 is +1/512 (not the raw draft's 7/3840).
Controls (must detect the planted error):
  C1  In P2, dropping the extrinsic term (|K^tf|^2 -> 0) in the prediction fails on at least one cylinder.
  C2  In P3, the normal with its last component's sign flipped is not normal to the embedding.
"""
import sys
import sympy as sp

results = []
def check(name, cond, detail=""):
    results.append(bool(cond))
    print(("[PASS] " if cond else "[FAIL] ") + name + (("  (" + detail + ")") if detail else ""))

# ---- P1: the Doran leaf's M matrix
r, x, M, a = sp.symbols('r x M a', positive=True)
ph = sp.Symbol('ph')
Sig = r**2 + a**2*x**2; A2 = r**2 + a**2; al = sp.sqrt(2*M*r*A2)
h = sp.zeros(3)
h[0, 0] = Sig/A2
h[0, 2] = h[2, 0] = -a*(1 - x**2)*al/A2
h[2, 2] = a**2*(1 - x**2)**2*al**2/(Sig*A2) + A2*(1 - x**2)
h[1, 1] = Sig/(1 - x**2)
X = [r, x, ph]; hi = h.inv(); n = 3
Gam = [[[sum(hi[i, l]*(sp.diff(h[l, j], X[k]) + sp.diff(h[l, k], X[j]) - sp.diff(h[j, k], X[l])) for l in range(n))/2
         for k in range(n)] for j in range(n)] for i in range(n)]
def Ric(i, j):
    return (sum(sp.diff(Gam[k][i][j], X[k]) for k in range(n)) - sum(sp.diff(Gam[k][i][k], X[j]) for k in range(n))
            + sum(Gam[k][k][l]*Gam[l][i][j] - Gam[k][j][l]*Gam[l][i][k] for k in range(n) for l in range(n)))
pt = {r: 2, x: sp.Rational(1, 2), M: 1, a: sp.Rational(1, 2)}
Rc = sp.Matrix(3, 3, lambda i, j: Ric(i, j).subs(pt))
hp = h.subs(pt); hip = hi.subs(pt)
Rs = sum(hip[i, j]*Rc[i, j] for i in range(3) for j in range(3))
Mm = (-(hip*(Rc - Rs*hp/2))).applyfunc(lambda e: sp.radsimp(sp.simplify(e)))
lam = (M*a**2*r*(1 + x**2)/Sig**3).subs(pt)
row_ok = sp.simplify(Mm[2, 0]) == 0 and sp.simplify(Mm[2, 1]) == 0 and sp.simplify(Mm[2, 2] - lam) == 0
col_nonzero = sp.N(Mm[0, 2], 30) != 0 and sp.N(Mm[1, 2], 30) != 0
check("P1 Doran leaf: d(phi~) is an eigen-1-form of M; d/d(phi~) is not an eigenvector",
      row_ok and col_nonzero,
      f"M^ph_r={Mm[2,0]}, M^ph_x={Mm[2,1]}, M^ph_ph-lam={sp.simplify(Mm[2,2]-lam)}, "
      f"M^r_ph={sp.N(Mm[0,2],8)}, M^x_ph={sp.N(Mm[1,2],8)}")

# ---- P2: the Dirichlet-to-Neumann half-sum on cylinders, by Debye's expansions
P, e, phi = sp.symbols('P e phi', positive=True)
U1 = (3*P - 5*P**3)/24; U2 = (81*P**2 - 462*P**4 + 385*P**6)/1152
V1 = (-9*P + 7*P**3)/24; V2 = (-135*P**2 + 594*P**4 - 455*P**6)/1152
rI = (1 + V1*e + V2*e**2)/(1 + U1*e + U2*e**2)          # (k I'/I)/rho
rK = (1 - V1*e + V2*e**2)/(1 - U1*e + U2*e**2)          # (-k K'/K)/rho
half = sp.series((rI + rK)/2, e, 0, 3).removeO()
c1 = sp.simplify(half.coeff(e, 1)); c2 = sp.simplify(half.coeff(e, 2))
q0core = sp.simplify(2*c2/P**2)                          # B^2 - rho^2 -> 2 c2 rho^2/nu^2, P = nu/rho
cases = [(1, 2), (1, 3), (2, 3), (1, 4), (2, 4), (3, 4), (2, 5), (3, 5), (4, 5), (3, 3)]
ok2 = (c1 == 0); bad_ok = False; rows = []
for (p, nn) in cases:
    q0 = q0core.subs(P, sp.cos(phi)) + sp.Rational(p - 1, 2)**2
    if nn > p:
        w = sp.cos(phi)**(p - 1)*sp.sin(phi)**(nn - p - 1)
        avg = sp.integrate(sp.expand_trig(q0*w), (phi, 0, sp.pi/2))/sp.integrate(w, (phi, 0, sp.pi/2))
    else:
        avg = q0.subs(phi, 0)
    R = p*(p - 1); Ktf2 = sp.Rational(p) - sp.Rational(p*p, nn)
    got = sp.simplify(sp.Rational(R, 6) - avg)
    pred = (nn - 3)*(Ktf2/(4*(nn + 2)) - sp.Rational(R, 12*nn))
    ok2 = ok2 and sp.simplify(got - pred) == 0 and (nn != 3 or got == 0)
    if sp.simplify(got - (nn - 3)*(-sp.Rational(R, 12*nn))) != 0:
        bad_ok = True
    rows.append(f"S^{p}xR^{nn-p}:{got}")
check("P2 DtN half-sum: R/6 - <q0> = (n-3)[|K^tf|^2/(4(n+2)) - R/(12n)] on ten cylinders; zero at n = 3",
      ok2, ", ".join(rows))

# ---- P3: Sol in AdS_4(-1)
u, v, z = sp.symbols('u v z', real=True); s2 = sp.sqrt(2)
XL = sp.Matrix([sp.exp(z)/s2*sp.cosh(s2*u), sp.exp(z)/s2*sp.sinh(s2*u), sp.exp(-z)/s2*sp.cosh(s2*v),
                sp.exp(-z)/s2*sp.sinh(s2*v), s2*sp.sinh(z)])
eta = sp.diag(-1, 1, -1, 1, 1)
ip = lambda A, B: sp.simplify((A.T*eta*B)[0].rewrite(sp.exp))
NL = sp.Matrix([sp.cosh(s2*u), sp.sinh(s2*u), -sp.cosh(s2*v), -sp.sinh(s2*v), 1])
J = [XL.diff(w) for w in (u, v, z)]
g = sp.Matrix(3, 3, lambda i, j: ip(J[i], J[j]))
sol = sp.diag(sp.exp(2*z), sp.exp(-2*z), 1)
II = sp.Matrix(3, 3, lambda i, j: ip(XL.diff((u, v, z)[i]).diff((u, v, z)[j]), NL))
K = (g.inv()*II).applyfunc(sp.simplify)
ok3 = (ip(XL, XL) == -1 and (g - sol).applyfunc(sp.simplify) == sp.zeros(3) and ip(NL, NL) == -1
       and ip(NL, XL) == 0 and all(ip(NL, Jj) == 0 for Jj in J)
       and ((K - sp.diag(-s2*sp.exp(-z), s2*sp.exp(z), 0)).applyfunc(sp.simplify) == sp.zeros(3)))
check("P3 Sol embeds in AdS_4(-1): <X,X> = -1, induced metric Sol, unit timelike normal, K = +-diag(sqrt2 e^-z, -sqrt2 e^z, 0)",
      ok3, f"K diag = {[sp.simplify(K[i,i]) for i in range(3)]}")
NLbad = NL.copy(); NLbad[4] = -1
check("C2 control: flipping the normal's last component breaks normality", any(ip(NLbad, Jj) != 0 for Jj in J) or ip(NLbad, XL) != 0)

# ---- P4: odd-sphere Casimir energies and the S^9 zeta(7) coefficient
Nn = sp.symbols('N')
want = {1: sp.Rational(1, 240), 2: sp.Rational(-31, 60480), 3: sp.Rational(289, 3628800), 4: sp.Rational(-317, 22809600)}
ok4 = True; got4 = []
for m in (1, 2, 3, 4):
    d = 2*Nn**2*sp.prod([Nn**2 - j**2 for j in range(1, m)])/sp.factorial(2*m)
    pol = sp.Poly(sp.expand(Nn*d), Nn)
    E = sum(c*sp.zeta(-k) for (k,), c in pol.terms())/2
    got4.append(E); ok4 = ok4 and E == want[m]
d9 = sp.Poly(sp.expand(2*Nn**2*(Nn**2 - 1)*(Nn**2 - 4)*(Nn**2 - 9)/sp.factorial(8)), Nn)
c43 = d9.coeff_monomial(Nn**6)
zp6 = sp.Rational(-45, 8)                      # zeta'(-6) = -45 zeta(7)/(8 pi^6)
coef = sp.Rational(1, 2)*c43*zp6
ok4 = ok4 and coef == sp.Rational(1, 512)
check("P4 odd-sphere Casimir energies 1/240, -31/60480, 289/3628800, -317/22809600; S^9 zeta(7)/pi^6 coefficient 1/512",
      ok4, f"E={got4}, coef={coef}")

check("C1 control: dropping |K^tf|^2 from the prediction fails on a cylinder", bad_ok)

print("ALL PASS" if all(results) else "SOME CHECKS FAILED")
sys.exit(0 if all(results) else 1)
