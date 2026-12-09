"""
audit2_b1_core.py -- BATCH 1 core engine (second full maths audit, July 28 2026)

Same independent dual-number route as audit2_b1_canaltie.py, but comparisons are
evaluated NUMERICALLY at sample points instead of via sp.simplify, which does not
terminate on the generic base.  Exact symbolic differentiation is retained
throughout; only the final equality test is numeric (mpmath, 30 digits).

CORRECTION LINEAGE
  v1 (audit2_b1_canaltie.py): full sp.simplify on generic-base expressions did not
  terminate within 50 min.  Replaced by exact-derivative / numeric-evaluation.
  No mathematical content changed.
"""
import sympy as sp

r, th, ph = sp.symbols('r theta phi')
X = [r, th, ph]

def dadd(a, b):  return (a[0] + b[0], a[1] + b[1])
def dsub(a, b):  return (a[0] - b[0], a[1] - b[1])
def dmul(a, b):  return (a[0]*b[0], a[0]*b[1] + a[1]*b[0])
def dinv(a):     return (1/a[0], -a[1]/a[0]**2)
def dsqrt(a):    return (sp.sqrt(a[0]), a[1]/(2*sp.sqrt(a[0])))
def dscal(c, a): return (c*a[0], c*a[1])
def ddiff(a, x): return (sp.diff(a[0], x), sp.diff(a[1], x))
def dzero():     return (sp.S(0), sp.S(0))
def dcan(a):     return (sp.cancel(sp.together(a[0])), sp.cancel(sp.together(a[1])))

def build(Aa, Pp, Y, need=None, canon=True):
    """Return dict with M (dual), C (dual) for metric A^2(1+eY)^2 dr^2 + Phi^2 dOmega^2.
       `need` = list of (a,b,c) Codazzi components to compute; None = all."""
    g = [[dzero() for _ in range(3)] for _ in range(3)]
    g[0][0] = (Aa**2, 2*Aa**2*Y)
    g[1][1] = (Pp**2, sp.S(0))
    g[2][2] = (Pp**2*sp.sin(th)**2, sp.S(0))
    gi = [[dzero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        gi[i][i] = dinv(g[i][i])

    Gam = [[[dzero() for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            for c in range(b, 3):
                acc = dzero()
                d = a  # metric diagonal => g^{ad} nonzero only for d=a
                t = dadd(ddiff(g[d][b], X[c]), ddiff(g[d][c], X[b]))
                t = dsub(t, ddiff(g[b][c], X[d]))
                acc = dmul(gi[a][d], t)
                v = dscal(sp.Rational(1, 2), acc)
                if canon:
                    v = dcan(v)
                Gam[a][b][c] = v
                Gam[a][c][b] = v

    Riem = {}
    def R(a, b, c, d):
        if (a, b, c, d) in Riem:
            return Riem[(a, b, c, d)]
        e_ = dsub(ddiff(Gam[a][d][b], X[c]), ddiff(Gam[a][c][b], X[d]))
        for e in range(3):
            e_ = dadd(e_, dsub(dmul(Gam[a][c][e], Gam[e][d][b]),
                               dmul(Gam[a][d][e], Gam[e][c][b])))
        if canon:
            e_ = dcan(e_)
        Riem[(a, b, c, d)] = e_
        return e_

    Ric = [[dzero() for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc = dzero()
            for c in range(3):
                acc = dadd(acc, R(c, a, c, b))
            Ric[a][b] = dcan(acc) if canon else acc
    Rs = dzero()
    for a in range(3):
        Rs = dadd(Rs, dmul(gi[a][a], Ric[a][a]))
    Rs = dcan(Rs) if canon else Rs

    Gd = [[dcan(dsub(Ric[a][b], dscal(sp.Rational(1, 2), dmul(Rs, g[a][b])))) for b in range(3)] for a in range(3)]
    M = [[dzero() for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            M[a][b] = dscal(-1, dmul(gi[a][a], Gd[a][b]))
            if canon:
                M[a][b] = dcan(M[a][b])

    A0 = sp.Matrix(3, 3, lambda i, j: M[i][j][0])
    A1 = sp.Matrix(3, 3, lambda i, j: M[i][j][1])
    A0i = A0.inv()
    d0 = sp.cancel(A0.det())
    d1 = sp.cancel(d0*sp.trace(A0i*A1))
    sq = dsqrt((d0, d1))
    Mi1 = -A0i*A1*A0i
    Minv = [[(sp.cancel(A0i[i, j]), sp.cancel(Mi1[i, j])) for j in range(3)] for i in range(3)]

    K = [[dzero() for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            K[a][b] = dmul(g[a][a], dmul(sq, Minv[a][b]))

    def covd(a, b, c):
        out = ddiff(K[b][c], X[a])
        for d in range(3):
            out = dsub(out, dmul(Gam[d][a][b], K[d][c]))
            out = dsub(out, dmul(Gam[d][a][c], K[b][d]))
        return out

    comps = need if need is not None else [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
    C = {}
    for (a, b, c) in comps:
        C[(a, b, c)] = dsub(covd(a, b, c), covd(b, a, c))
    return dict(M=M, C=C, K=K)

def numeq(expr1, expr2, pts, tol=1e-22):
    """max |expr1-expr2| over sample points, 30-digit evaluation."""
    worst = 0.0
    for sub in pts:
        v = sp.N((expr1 - expr2).subs(sub), 30)
        worst = max(worst, abs(complex(v)))
    return worst
