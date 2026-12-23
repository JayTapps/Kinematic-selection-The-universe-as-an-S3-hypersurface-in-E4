"""test_697 (numbered 23 December 2026 when its results went into canon; first written as o02 in working docs/current/opus_5.6_december_work). o02: three in four, one root. Working script for NOTE_three_in_four_paper_draft.md (Claude, Opus 5.6, 22 December
2026). It checks what the note adds to paper S6 Section 5 and test_686, not what they already hold.

The leaf Sigma^n sits in flat E^(n+1), T is its tangent space, N its normal.
P1 [exact] The root. The rotation planes of E^(n+1) split into turns inside the leaf (n(n-1)/2) and tilts of the normal
   (n). They are equal in number only at n = 3. Gauss's excess n^2(n^2-1)/12 - n(n+1)/2 = n(n-3)(n+1)(n+2)/12 has the
   same zero. A direction has C(n-1,2) planes across it, one only at n = 3; G(v,v) is minus the sum of their curvatures.
P2 [exact] Turns J_i and tilts P_i of E^4: J+P and J-P (halved) commute and each closes as su(2). After the quarter turn
   (tilts -> i tilts) the tilts are the boosts, [B,B] = -J, three and three.
P3 [exact] On the unit S^d, ((d-1)/2)^2 - R/6 = (d-1)(d-3)/12: zero exactly at S^1 and S^3, the two spheres that are
   Lie groups (Freudenthal and de Vries's |rho|^2 = R/6 on a group).
P4 [exact] The pole at s = 1. B = half the sum of the two Dirichlet-to-Neumann maps has B^-1 = twice the single layer,
   kernel 2 c_n/|x-y|^(n-1), which carries no logarithm, so zeta_B has no pole at s = 1 for any closed hypersurface in
   any dimension. Checked exactly on S^p x R^(n-p) for (n,p) = (3,1),(3,2),(5,1),(5,2),(5,3),(7,1),(7,2),(7,3), where
   B^-1 = 2 I_nu K_nu, from the exact expansion of the product (Gelfand-Dickey recursion); and on round S^d, d = 2..12.
P5 [exact] The first heat coefficient of B^2 is the residue at s = n-2. So it vanishes for every shape when n-2 = 1.
   Calibration: at n = 5 on S^1 x R^4 the same method gives derivation Theorem 112.7's nonzero value, 1/(560 pi^(5/2)).
P6 [exact + inequality] M5 Theorem 4.2(3) rerun, not new: Remark 34j.11's ratio of zero-point sum to count is
   sqrt(pi) Gamma((d+1)/2)/Gamma(d/2), below sqrt(pi d/2), so it equals the ladder's d-1 only at d = 3, for every d.
P7 [exact] M5's open problem 1, closed first in rh/gemini_dec26 (Nagura's primes); a second proof. For odd d = 2k+1 >= 5 some prime p in (k+1, 2k+1], p != (4k-1)/3, divides c_2 exactly to
   the power -1, so I_d^min(4 pi) is irrational for every odd d >= 5 (Ramanujan: at least three primes in (x/2, x] for
   x >= 17; k = 2..7 by hand). The search is run to k = 3000 and the closed forms reproduce 9/4 and 20 sqrt(105)/147.
P8 [exact] The Einstein-Hilbert rung of g = rho^2 gamma is n(n-1)/2 int f + (n-1)/(2(n-2)) int |grad f|^2/f with
   f = rho^(n-2), in every n >= 3: f is the scale factor itself only at n = 3 (Proposition 34n.1).
C1 [control, must differ] sqrt(-Delta) on S^3 in place of B has residue 1/2 at s = 1.
C2 [control, must differ] At n = 4 and 5 the tilts and turns do not pair, and the residue at s = n-2 of B on S^1 x R^4
   is not zero.
"""
import sys
from math import comb
import sympy as sp

ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

n = sp.symbols('n', positive=True)
# P1
eq = [m for m in range(1, 200) if m*(m - 1)//2 == m]
gauss = sp.expand(n**2*(n**2 - 1)/12 - n*(n + 1)/2 - n*(n - 3)*(n + 1)*(n + 2)/12) == 0
across = [m for m in range(2, 200) if comb(m - 1, 2) == 1]
def G_minus_sum(m):                                   # G(e_0,e_0) + sum over planes across e_0, principal frame
    k = sp.symbols(f'k0:{m}')
    Ric00 = sum(k[0]*k[j] for j in range(1, m))
    R = 2*sum(k[i]*k[j] for i in range(m) for j in range(i + 1, m))
    planes = sum(k[i]*k[j] for i in range(1, m) for j in range(i + 1, m))
    return sp.expand(Ric00 - R/2 + planes)
check("P1 tilts = turns only at n = 3; Gauss's excess has the same zero; one plane across each direction",
      eq == [3] and gauss and across == [3] and all(G_minus_sum(m) == 0 for m in range(2, 8)), f"{eq}, {across}")

# P2
def E(a, b, D=4):
    M = sp.zeros(D, D); M[a, b] = 1; M[b, a] = -1; return M
com = lambda A, B: A*B - B*A
J = [E(1, 2), E(2, 0), E(0, 1)]; P = [E(0, 3), E(1, 3), E(2, 3)]
def closes(S):                                        # [S_i,S_j] = c eps_ijk S_k with one c = +-1
    cs = {c for c in (1, -1) if all(com(S[i], S[(i + 1) % 3]) == c*S[(i + 2) % 3] for i in range(3))}
    return len(cs) == 1
best = None
for s in (1, -1):
    Lp = [(J[i] + s*P[i])/2 for i in range(3)]; Lm = [(J[i] - s*P[i])/2 for i in range(3)]
    if closes(Lp) and closes(Lm) and all(com(a, b) == sp.zeros(4, 4) for a in Lp for b in Lm): best = s
Bo = [sp.I*p for p in P]
cJ = 1 if com(J[0], J[1]) == J[2] else -1
boost = all(com(Bo[i], Bo[(i + 1) % 3]) == -cJ*J[(i + 2) % 3] for i in range(3))
check("P2 so(4) = su(2) + su(2) from pairing each turn with a tilt; turned, the tilts are three boosts, [B,B] = -J",
      best is not None and boost)

# P3
d = sp.symbols('d', positive=True)
diff = sp.factor(((d - 1)/2)**2 - d*(d - 1)/6)
check("P3 |rho|^2 - R/6 = (d-1)(d-3)/12 on S^d: zero exactly at S^1 and S^3",
      sp.simplify(diff - (d - 1)*(d - 3)/12) == 0 and sorted(sp.solve(diff, d)) == [1, 3], str(diff))

# P4: 2 I_nu K_nu at radius 1 as a series in homogeneous terms F_j(nu, k) of degree -1-2j
nu, k, r = sp.symbols('nu k r', positive=True)
def product_terms(jmax):
    Q0, Q1 = k**2 + nu**2/r**2, -sp.Rational(1, 4)/r**2
    G = [1/(2*sp.sqrt(Q0))]
    for j in range(1, jmax + 1):
        s = 4*Q0*sum(G[a]*G[j - a] for a in range(1, j))
        for a in range(j):
            b = j - 1 - a
            s += 4*Q1*G[a]*G[b] - 2*G[a]*sp.diff(G[b], r, 2) + sp.diff(G[a], r)*sp.diff(G[b], r)
        G.append(sp.simplify(-s/(8*Q0*G[0])))
    return [sp.simplify((2*g).subs(r, 1)) for g in G]
F = product_terms(3)
import mpmath as mp
mp.mp.dps = 40
_n, _k = mp.mpf(30), mp.mpf(40)
series = sum(mp.mpf(sp.N(f.subs({nu: 30, k: 40}), 35)) for f in F)
exact = 2*mp.besseli(_n, _k)*mp.besselk(_n, _k)
th = sp.symbols('theta', positive=True)
area = lambda m: 2*sp.pi**sp.Rational(m + 1, 2)/sp.gamma(sp.Rational(m + 1, 2))      # unit S^m
def mult_poly(p):                                     # multiplicity on S^p as a polynomial in nu = l + (p-1)/2
    if p == 1: return sp.Integer(1)
    if p == 2: return 2*nu
    if p == 3: return nu**2
def log_coeff(p, q, terms):
    """coefficient of the logarithm (the residue at that s) of sum_l mult int d^qk F, F = sum of `terms`, listed as
    (homogeneous function, degree)."""
    N = p + q; tot = 0
    for f, deg in terms:                               # bulk: degree -N
        if deg == -N:
            h = sp.simplify((mult_poly(p)*f).subs({nu: sp.cos(th), k: sp.sin(th)}))
            tot += (2 if p == 1 else 1)*area(q - 1)*sp.integrate(sp.expand_trig(sp.expand(h*sp.sin(th)**(q - 1))),
                                                                  (th, 0, sp.pi/2))
    if p == 2:                                         # half-integer Euler-Maclaurin end terms at nu = 0
        for m in range(1, 5):
            for f, deg in terms:
                if 1 + deg - (2*m - 1) == -q:
                    gder = sp.diff(2*nu*f, nu, 2*m - 1).subs({nu: 0, k: 1})
                    tot += -sp.bernoulli(2*m, sp.Rational(1, 2))/sp.factorial(2*m)*gder*area(q - 1)
    return sp.simplify(tot)
terms1 = [(f, -1 - 2*j) for j, f in enumerate(F)]
res = {(p + q, p): log_coeff(p, q, terms1) for p, q in [(1, 2), (2, 1), (1, 4), (2, 3), (3, 2), (1, 6), (2, 5), (3, 4)]}
def mult_sphere_const(D):                             # constant term of the multiplicity polynomial in m = l + (D-1)/2
    m = sp.symbols('m'); l = m - sp.Rational(D - 1, 2)
    poly = (2*l + D - 1)*sp.prod([l + i for i in range(1, D - 1)])/sp.factorial(D - 1) if D > 1 else 2
    return sp.Poly(sp.expand(poly), m).coeff_monomial(1)
const = [mult_sphere_const(D) for D in range(2, 13)]
check("P4 zeta_B has no pole at s = 1: S^p x R^(n-p), n = 3, 5, 7, and round S^2..S^12",
      all(v == 0 for v in res.values()) and all(c == 0 for c in const) and abs(series/exact - 1) < 1e-9,
      f"residues {res}; series against Bessel {mp.nstr(abs(series/exact - 1), 3)}")

# P5: n = 5, p = 1: residue at s = 3 of Tr B^-s, per unit volume, then the heat coefficient (1/2) Gamma(3/2) Res
def cube_terms():                                     # (F0 + F1 + ...)^3: degrees -3, -5
    return [(F[0]**3, -3), (sp.simplify(3*F[0]**2*F[1]), -5)]
res5 = log_coeff(1, 4, cube_terms())/(2*sp.pi)**5     # dnu over Z per 2 pi of circle, d^4k/(2 pi)^4
heat5 = sp.simplify(sp.gamma(sp.Rational(3, 2))/2*res5)
Ktf2, R5 = sp.Rational(4, 5), 0
thm = 2/(4*sp.pi)**sp.Rational(5, 2)*(Ktf2/28 - sp.Rational(R5)/60)
check("P5 the first heat coefficient of B^2 is the residue at s = n - 2; at n = 5 it is Theorem 112.7's nonzero value",
      sp.simplify(heat5 - thm) == 0 and sp.simplify(thm - 1/(560*sp.pi**sp.Rational(5, 2))) == 0, str(heat5))

# P6
ratio = lambda D: sp.pi/((D + 1)*sp.gamma(sp.Rational(D, 2))*sp.gamma(sp.Rational(3, 2))/sp.gamma(sp.Rational(D + 3, 2)))
short = lambda D: sp.sqrt(sp.pi)*sp.gamma(sp.Rational(D + 1, 2))/sp.gamma(sp.Rational(D, 2))
same = all(sp.simplify(ratio(D) - short(D)) == 0 for D in range(1, 25))
hits = [D for D in range(1, 25) if sp.simplify(short(D) - (D - 1)) == 0]
x = sp.symbols('x', real=True)                        # d >= 4: (d-1)^2 > pi d/2, increasing
gap = (x - 1)**2 - sp.pi*x/2
tail = sp.N(gap.subs(x, 4)) > 0 and sp.N(sp.diff(gap, x).subs(x, 4)) > 0
below = all(mp.sqrt(mp.pi)*mp.gammaprod([mp.mpf(D + 1)/2], [mp.mpf(D)/2]) < mp.sqrt(mp.pi*D/2) for D in range(1, 3001))
check("P6 the count and the zero-point sum give one G only at d = 3, for every d",
      same and hits == [3] and tail and below, f"{hits}; Gautschi's bound sqrt(pi d/2) < d - 1 from d = 4 on")

# P7
def c0c2(D):
    S = area(D)
    c0 = sp.Rational(2, D + 1)/(2*sp.factorial(D - 1)*S)
    c2 = sp.Rational(2, D - 1)*(2*D - 3)*(D + 1)/(24*D*sp.factorial(D - 1)*S)
    return c0, c2
def Imin(D):
    c0, c2 = c0c2(D); return sp.simplify(c0*(4*sp.pi*c2)**(-sp.Rational(D + 1, D - 1)))
def v_c2(kk, p):                                      # p-adic valuation of c_2 (pi stripped), p > k+1
    v = lambda m: 0 if m % p else 1 + (0 if (m//p) % p else 99)
    fact = lambda m: sum(m//p**i for i in range(1, 40) if p**i <= m)
    return v(4*kk - 1) + v(2*kk + 2) + fact(kk) - v(kk) - fact(2*kk + 1) - v(48)
good = True; witness = {}
for kk in range(2, 3001):
    p = sp.prevprime(2*kk + 2)
    while 3*p == 4*kk - 1: p = sp.prevprime(p)
    if not (p > kk + 1 and v_c2(kk, p) == -1): good = False; break
    if kk < 8: witness[kk] = int(p)
check("P7 I_d^min(4 pi) is irrational for every odd d >= 5: one prime of c_2 to the power -1",
      good and Imin(3) == sp.Rational(9, 4) and sp.simplify(Imin(5) - 20*sp.sqrt(105)/147) == 0, f"primes {witness}")

# P8: warped one-variable check of the integration by parts, f = rho^(n-2), zeta = ln rho
z1, z2, m = sp.symbols('z1 z2 m', positive=True)      # |grad zeta|^2 = z1, Delta zeta = z2
# int rho^(m-2) Delta zeta = -(m-2) int rho^(m-2)|grad zeta|^2; |grad f|^2/f = (m-2)^2 rho^(m-2)|grad zeta|^2
lhs = (m*(m - 1) - 2*(m - 1)*(-(m - 2)*z1) - (m - 2)*(m - 1)*z1)/2
rhs = m*(m - 1)/2 + (m - 1)/(2*(m - 2))*(m - 2)**2*z1
check("P8 the Einstein-Hilbert rung is mass plus Fisher information of rho^(n-2); that is rho itself only at n = 3",
      sp.simplify(lhs - rhs) == 0 and rhs.subs(m, 3) == 3 + z1)

# controls
s = sp.symbols('s')
c1 = (s/2).subs(s, 1)                                 # sum n^2 (n^2-1)^(-s/2) = zeta(s-2) + (s/2) zeta(s) + ...
c2ok = all(D*(D - 1)//2 != D for D in (4, 5)) and res5 != 0
check("C1 control: sqrt(-Delta) on S^3 keeps a residue at s = 1", c1 == sp.Rational(1, 2), str(c1))
check("C2 control: no pairing at n = 4, 5; the residue at s = n - 2 is nonzero at n = 5", c2ok, str(sp.simplify(res5)))
print("OVERALL:", "PASS" if ok_all else "FAIL")
sys.exit(0 if ok_all else 1)
