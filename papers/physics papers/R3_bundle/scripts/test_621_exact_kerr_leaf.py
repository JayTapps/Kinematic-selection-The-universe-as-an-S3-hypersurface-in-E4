"""test_621 -- the exact Kerr proper-time leaf, at every spin.

The zero-angular-momentum free-fall congruence from rest at infinity in Kerr (Doran 2000) has
proper-time function S = t + W(r), W' = alpha/Delta, alpha = sqrt(2 M r (r^2 + a^2)). Its leaves
S = const are the KS leaves around a spinning hole. Sig = r^2 + a^2 cos^2 th, Delta = r^2 - 2Mr + a^2.

  P1  S solves the Hamilton-Jacobi equation g^{mu nu} dS dS = -1 exactly, at every a: no meridional
      drift at any order.
  P2  The induced metric of Boyer-Lindquist Kerr on S = const, after the radial twist
      d phi~ = d phi + a alpha/(Delta (r^2 + a^2)) dr, is the sum of three squares
        h = Sig/(r^2+a^2) (dr - a sin^2 th alpha/Sig dphi~)^2 + Sig dth^2 + (r^2+a^2) sin^2 th dphi~^2,
      with no Delta anywhere (smooth through the ergosphere and r_+), and det h = Sig^2 sin^2 th:
      the volume element of flat space in oblate spheroidal coordinates, independent of M. At M = 0 it is
      flat space in those coordinates.
  P3  Its scalar curvature, from its own Christoffel symbols, is exactly
        R = -4 M a^2 r P2(cos th) / Sig^3,
      at every a and every r > 0.
  P4  The same R (a) from the untwisted Boyer-Lindquist induced metric, and (b) from the vacuum
      Hamiltonian constraint R = K_ij K^ij - K^2 with K_mu nu = nabla_mu u_nu computed from the Kerr metric
      and pulled back to the leaf; (c) K is symmetric; (d) the expansion is K = nabla.u = -alpha'/Sig: the infalling
      congruence converges.
  P5  Limits: a = 0 is the flat Painleve-Gullstrand leaf; O(a) is pure gauge (the twist
      phi~ = phi^ - (2/3) a sqrt(2M) r^(-3/2), orthonormal generator ~ r^(-1/2) -> 0); O(a^2) is
      R = -4 M a^2 P2/r^5 with zero average on every sphere; O(a^4) is +6 M a^4 x^2 (3x^2 - 1)/r^7.
  P6  The leaf is not conformally flat: its Cotton tensor, evaluated in exact arithmetic at a rational
      point, has nonzero components (and vanishes identically at M = 0). So the content is genuine tensor
      content, not conformal and not gauge, and it needs no drift.

Method: exact arithmetic in the field Q(r, x, a, M) extended by alpha, alpha^2 = 2 M r (r^2 + a^2), with
d alpha/dr = alpha M (3 r^2 + a^2)/alpha^2; x = cos th. Every quantity is p + q alpha with p, q exact rational
functions. No floating point. P6 evaluates exactly at points (with alpha in a quadratic field).

History: Gemini's handoff of 12 November 2026 gave the leaf metric and its K_ij correctly and stated a closed
form for R with Sig^4 and an extra a^2 term, which agrees only on the equator. The closed form above is
derived from its K_ij (P4b) and from the two intrinsic routes. A first version of this script used generic
sympy reduction and ran out of memory; the extension-field arithmetic replaced it.
"""
import sys
import sympy as sp
from sympy import QQ

FAIL = []

def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

r_, x_, a_, M_ = sp.symbols('r x a M')
F, r, x, a, M = sp.field("r, x, a, M", QQ)
Q = 2*M*r*(r**2 + a**2)              # alpha^2
DQ = M*(3*r**2 + a**2)               # alpha * alpha'

class E:
    """p + q*alpha, p, q in F."""
    __slots__ = ("p", "q")
    def __init__(self, p, q=0):
        self.p = F(p) if not hasattr(p, "numer") else p
        self.q = F(q) if not hasattr(q, "numer") else q
    def __add__(s, o): o = o if isinstance(o, E) else E(o); return E(s.p + o.p, s.q + o.q)
    __radd__ = __add__
    def __neg__(s): return E(-s.p, -s.q)
    def __sub__(s, o): return s + (-(o if isinstance(o, E) else E(o)))
    def __rsub__(s, o): return E(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, E) else E(o)
        return E(s.p*o.p + s.q*o.q*Q, s.p*o.q + s.q*o.p)
    __rmul__ = __mul__
    def inv(s):
        d = s.p**2 - s.q**2*Q
        return E(s.p/d, -s.q/d)
    def __truediv__(s, o): o = o if isinstance(o, E) else E(o); return s*o.inv()
    def __rtruediv__(s, o): return E(o)*s.inv()
    def iszero(s): return s.p == 0 and s.q == 0
    def d(s, v):
        """derivative along v in {'r','x','t','phi'}"""
        if v == 'r':
            return E(s.p.diff(r), s.q.diff(r) + s.q*DQ/Q)
        if v == 'x':
            return E(s.p.diff(x), s.q.diff(x))
        return E(0, 0)

al = E(0, 1)
Sig = r**2 + a**2*x**2
s2 = 1 - x**2
Dl = r**2 - 2*M*r + a**2
P2x = (3*x**2 - 1)/2
R_claim = E(-4*M*a**2*r*P2x/Sig**3)

def inv3(g):
    n = len(g)
    m = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"g{i}{j}"))
    # explicit adjugate for symmetric 3x3 / 4x4 via cofactors in E arithmetic
    def det(mat):
        k = len(mat)
        if k == 1: return mat[0][0]
        if k == 2: return mat[0][0]*mat[1][1] - mat[0][1]*mat[1][0]
        tot = E(0)
        for j in range(k):
            if mat[0][j].iszero(): continue
            minor = [row[:j] + row[j+1:] for row in mat[1:]]
            term = mat[0][j]*det(minor)
            tot = tot + term if j % 2 == 0 else tot - term
        return tot
    D = det(g)
    inv = [[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [row[:i] + row[i+1:] for k, row in enumerate(g) if k != j]
            c = det(minor) if n > 1 else E(1)
            inv[i][j] = c/D if (i + j) % 2 == 0 else -(c/D)
    return inv, D

def christoffel(g, gi, V):
    n = len(g)
    dg = [[[g[i][j].d(V[k]) for k in range(n)] for j in range(n)] for i in range(n)]
    G = [[[sum((gi[i][l]*(dg[l][j][k] + dg[l][k][j] - dg[j][k][l]) for l in range(n)), E(0))*E(F(1)/2)
           for k in range(n)] for j in range(n)] for i in range(n)]
    return G

def ricci_scalar(g, V):
    n = len(g)
    gi, _ = inv3(g)
    G = christoffel(g, gi, V)
    R = E(0)
    for j in range(n):
        for k in range(n):
            if gi[j][k].iszero(): continue
            Rjk = E(0)
            for i in range(n):
                Rjk = Rjk + G[i][j][k].d(V[i]) - G[i][j][i].d(V[k])
                for l in range(n):
                    Rjk = Rjk + G[i][i][l]*G[l][j][k] - G[i][k][l]*G[l][j][i]
            R = R + gi[j][k]*Rjk
    return R

# ---- Kerr in BL, coordinates (t, r, x, phi), d theta^2 = dx^2/(1 - x^2)
gtt = E(-(1 - 2*M*r/Sig)); gtph = E(-2*M*r*a*s2/Sig)
g4 = [[gtt, E(0), E(0), gtph], [E(0), E(Sig/Dl), E(0), E(0)], [E(0), E(0), E(Sig/s2), E(0)],
      [gtph, E(0), E(0), E((r**2 + a**2 + 2*M*r*a**2*s2/Sig)*s2)]]
g4i, _ = inv3(g4)
Wp = al/Dl

print("=" * 74); print("P1  Hamilton-Jacobi, exact at every spin"); print("=" * 74)
dS = [E(1), Wp, E(0), E(0)]
HJ = sum((g4i[m][n]*dS[m]*dS[n] for m in range(4) for n in range(4)), E(0))
check("P1 g^{mu nu} dS dS = -1 with W' = alpha/Delta, theta-independent: no meridional drift", (HJ + 1).iszero())

print("=" * 74); print("P2  the leaf metric is a sum of three squares"); print("=" * 74)
hB = [[g4[1][1] + gtt*Wp*Wp, E(0), -(gtph*Wp)], [E(0), g4[2][2], E(0)], [-(gtph*Wp), E(0), g4[3][3]]]
c = E(a)*al/E(Dl*(r**2 + a**2))
# (dr, dx, dphi) = J (dr, dx, dphi~): dphi = dphi~ - c dr
J = [[E(1), E(0), E(0)], [E(0), E(1), E(0)], [-c, E(0), E(1)]]
hTw = [[sum((J[k][i]*hB[k][l]*J[l][j] for k in range(3) for l in range(3)), E(0)) for j in range(3)] for i in range(3)]
A3 = E(Sig/(r**2 + a**2)); b3 = E(a*s2/Sig)*al
hA = [[A3, E(0), -(A3*b3)], [E(0), E(Sig/s2), E(0)], [-(A3*b3), E(0), A3*b3*b3 + E((r**2 + a**2)*s2)]]
check("P2a induced metric, twisted, equals the three-squares form",
      all((hTw[i][j] - hA[i][j]).iszero() for i in range(3) for j in range(3)))
_, detA = inv3(hA)
check("P2b det h = Sig^2 in (r, x, phi~), i.e. Sig^2 sin^2 th in (r, th, phi~), independent of M",
      (detA - E(Sig**2)).iszero())
noDelta = all(Dl.numer.gcd(hA[i][j].p.denom) == 1 and Dl.numer.gcd(hA[i][j].q.denom) == 1 for i in range(3) for j in range(3))
check("P2c no factor of Delta in any denominator: smooth through the ergosphere and r_+", noDelta)
rP, xP, aP, MP = sp.symbols('r x a M')
flat_oblate = {(0, 0): (rP**2 + aP**2*xP**2)/(rP**2 + aP**2), (1, 1): (rP**2 + aP**2*xP**2)/(1 - xP**2),
               (2, 2): (rP**2 + aP**2)*(1 - xP**2)}
def at_M0(e):   # p + q*alpha at M = 0, where alpha = 0
    return sp.cancel(e.p.as_expr().subs(MP, 0))
flatM0 = all(sp.cancel(at_M0(hA[i][j]) - flat_oblate.get((i, j), 0)) == 0 for i in range(3) for j in range(3))
check("P2d at M = 0 the leaf is flat space in oblate spheroidal coordinates", flatM0)

print("=" * 74); print("P3  the exact scalar curvature"); print("=" * 74)
RA = ricci_scalar(hA, ['r', 'x', 'phi'])
check("P3 R(h) = -4 M a^2 r P2(cos th)/Sig^3 exactly, every a, every r > 0", (RA - R_claim).iszero(),
      f"R = {sp.factor(RA.p.as_expr())}")

print("=" * 74); print("P4  two more routes"); print("=" * 74)
RB = ricci_scalar(hB, ['r', 'x', 'phi'])
check("P4a R of the untwisted Boyer-Lindquist induced metric is the same", (RB - R_claim).iszero())
V4 = ['t', 'r', 'x', 'phi']
G4 = christoffel(g4, g4i, V4)
u = [E(-1), -Wp, E(0), E(0)]                                # u_mu = -dS_mu
Kmn = [[u[n].d(V4[m]) - sum((G4[l][m][n]*u[l] for l in range(4)), E(0)) for n in range(4)] for m in range(4)]
check("P4c K_mu nu = nabla_mu u_nu is symmetric", all((Kmn[m][n] - Kmn[n][m]).iszero() for m in range(4) for n in range(4)))
Et = [[-Wp, E(1), E(0), E(0)], [E(0), E(0), E(1), E(0)], [E(0), E(0), E(0), E(1)]]   # leaf tangents in (t, r, x, phi)
Kab = [[sum((Et[i][m]*Kmn[m][n]*Et[j][n] for m in range(4) for n in range(4)), E(0)) for j in range(3)] for i in range(3)]
hBi, _ = inv3(hB)
Kmix = [[sum((hBi[i][k]*Kab[k][j] for k in range(3)), E(0)) for j in range(3)] for i in range(3)]
KK = sum((Kmix[i][j]*Kmix[j][i] for i in range(3) for j in range(3)), E(0))
Ktr = sum((Kmix[i][i] for i in range(3)), E(0))
check("P4b vacuum Hamiltonian constraint R = K_ij K^ij - K^2 gives the same R", (KK - Ktr*Ktr - R_claim).iszero())
alp = E(DQ)/al                                              # alpha'
check("P4d the expansion is K = nabla.u = -alpha'/Sig < 0: the infalling congruence converges", (Ktr + alp/E(Sig)).iszero(),
      "alpha' = M(3r^2 + a^2)/alpha")

print("=" * 74); print("P5  limits"); print("=" * 74)
Rs = sp.sympify(str(R_claim.p.as_expr()))
rr, xx, aa, MM = sp.symbols('r x a M')
Rs = Rs.subs({sp.Symbol('r'): rr})
check("P5a a = 0: R = 0, the flat Painleve-Gullstrand leaf", sp.simplify(Rs.subs(aa, 0)) == 0)
# O(a): h_r phi~ = -a sin^2 th sqrt(2M/r) + O(a^3); twist phi~ = phi^ + f(r), f' = a sqrt(2M) r^(-5/2)
rp, ap, Mp = sp.symbols('r a M', positive=True); xp = sp.Symbol('x', real=True)
f = -sp.Rational(2, 3)*ap*sp.sqrt(2*Mp)*rp**sp.Rational(-3, 2)
# h_r phi~ from the leaf metric itself, to O(a)
hrph = (hA[0][2].q.as_expr()*sp.sqrt(2*Mp*rp*(rp**2 + ap**2))).subs({rP: rp, aP: ap, MP: Mp, xP: xp}) + hA[0][2].p.as_expr()
hrph_O1 = sp.series(hrph, ap, 0, 2).removeO()
cancel_O1 = sp.simplify(hrph_O1 + rp**2*(1 - xp**2)*sp.diff(f, rp))
check("P5b O(a) is pure gauge: phi~ = phi^ - (2/3) a sqrt(2M) r^(-3/2) removes it; orthonormal generator r sin th f ~ r^(-1/2) -> 0",
      cancel_O1 == 0 and sp.limit(rp*f, rp, sp.oo) == 0, f"h_r phi~ = {sp.simplify(hrph_O1)} + O(a^3)")
ser = sp.series(Rs, aa, 0, 5).removeO()
c2, c4 = sp.simplify(ser.coeff(aa, 2)), sp.simplify(ser.coeff(aa, 4))
check("P5c O(a^2): R = -4 M a^2 P2(cos th)/r^5, zero average on every sphere",
      sp.simplify(c2 + 4*MM*(3*xx**2 - 1)/2/rr**5) == 0 and sp.integrate(c2, (xx, -1, 1)) == 0)
check("P5d O(a^4): +6 M a^4 x^2 (3x^2 - 1)/r^7", sp.simplify(c4 - 6*MM*xx**2*(3*xx**2 - 1)/rr**7) == 0)

print("=" * 74); print("P6  not conformally flat: the Cotton tensor"); print("=" * 74)
rS, xS, phS = sp.symbols('r x phi', positive=True)
XS = [rS, xS, phS]

def leaf_sym(av, Mv):
    SigS = rS**2 + av**2*xS**2; s2S = 1 - xS**2
    alS = sp.sqrt(2*Mv*rS*(rS**2 + av**2))
    AS = SigS/(rS**2 + av**2); bS = av*s2S*alS/SigS
    return sp.Matrix([[AS, 0, -AS*bS], [0, SigS/s2S, 0], [-AS*bS, 0, AS*bS**2 + (rS**2 + av**2)*s2S]])

def cotton_at(g, pt):
    n = 3
    ev = lambda e: sp.nsimplify(sp.radsimp(e.subs(pt)))
    cache = {}
    def Dg(i, j, *ks):
        key = (min(i, j), max(i, j)) + tuple(sorted(ks))
        if key not in cache:
            cache[key] = ev(sp.diff(g[i, j], *[XS[k] for k in ks])) if ks else ev(g[i, j])
        return cache[key]
    g0 = sp.Matrix(n, n, lambda i, j: Dg(i, j)); gi = g0.inv()
    dgi = [[[-sum(gi[i, p]*Dg(p, q, m)*gi[q, l] for p in range(n) for q in range(n)) for m in range(n)] for l in range(n)] for i in range(n)]
    def ddgi(i, l, m, k):
        return -sum(dgi[i][p][k]*Dg(p, q, m)*gi[q, l] + gi[i, p]*Dg(p, q, m, k)*gi[q, l] + gi[i, p]*Dg(p, q, m)*dgi[q][l][k]
                    for p in range(n) for q in range(n))
    def C3(l, j, k, *ms):
        return (Dg(l, j, k, *ms) + Dg(l, k, j, *ms) - Dg(j, k, l, *ms))/2
    G = [[[sum(gi[i, l]*C3(l, j, k) for l in range(n)) for k in range(n)] for j in range(n)] for i in range(n)]
    dG = [[[[sum(dgi[i][l][m]*C3(l, j, k) + gi[i, l]*C3(l, j, k, m) for l in range(n)) for m in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    def ddG(i, j, k, m, q):
        return sum(ddgi(i, l, m, q)*C3(l, j, k) + dgi[i][l][m]*C3(l, j, k, q) + dgi[i][l][q]*C3(l, j, k, m) + gi[i, l]*C3(l, j, k, m, q)
                   for l in range(n))
    def Ric(j, k):
        return sum(dG[i][j][k][i] - dG[i][j][i][k] + sum(G[i][i][l]*G[l][j][k] - G[i][k][l]*G[l][j][i] for l in range(n)) for i in range(n))
    def dRic(j, k, q):
        return sum(ddG(i, j, k, i, q) - ddG(i, j, i, k, q)
                   + sum(dG[i][i][l][q]*G[l][j][k] + G[i][i][l]*dG[l][j][k][q] - dG[i][k][l][q]*G[l][j][i] - G[i][k][l]*dG[l][j][i][q] for l in range(n))
                   for i in range(n))
    Rc = sp.Matrix(n, n, lambda j, k: Ric(j, k))
    Rsc = sum(gi[j, k]*Rc[j, k] for j in range(n) for k in range(n))
    dRc = [[[dRic(j, k, q) for q in range(n)] for k in range(n)] for j in range(n)]
    dRs = [sum(dgi[j][k][q]*Rc[j, k] + gi[j, k]*dRc[j][k][q] for j in range(n) for k in range(n)) for q in range(n)]
    P = sp.Matrix(n, n, lambda i, j: Rc[i, j] - Rsc*g0[i, j]/4)
    dP = [[[dRc[i][j][q] - (dRs[q]*g0[i, j] + Rsc*Dg(i, j, q))/4 for q in range(n)] for j in range(n)] for i in range(n)]
    nabP = lambda i, j, k: dP[i][j][k] - sum(G[l][k][i]*P[l, j] + G[l][k][j]*P[i, l] for l in range(n))
    C = {(i, j, k): sp.nsimplify(sp.radsimp(sp.simplify(nabP(i, j, k) - nabP(i, k, j))))
         for i in range(n) for j in range(n) for k in range(n) if j < k}
    return C, sp.nsimplify(sp.radsimp(sp.simplify(Rsc)))

C1, R1 = cotton_at(leaf_sym(sp.Integer(1), sp.Integer(5)), {rS: 2, xS: sp.Rational(1, 2)})
nz = {k: v for k, v in C1.items() if v != 0}
check("P6a at (r, x, a, M) = (2, 1/2, 1, 5), alpha = 10: R = 320/4913 (as P3) and the Cotton tensor is nonzero",
      R1 == sp.Rational(320, 4913) and len(nz) > 0, f"C_rrx = {C1[(0, 0, 1)]}, C_xrx = {C1[(1, 0, 1)]}")
C0, R0 = cotton_at(leaf_sym(sp.Integer(1), sp.Integer(0)), {rS: 2, xS: sp.Rational(1, 2)})
check("P6b control: at M = 0 (flat oblate spheroidal) R = 0 and every Cotton component is 0",
      R0 == 0 and all(v == 0 for v in C0.values()))

print()
print("ALL PASS" if not FAIL else f"FAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
