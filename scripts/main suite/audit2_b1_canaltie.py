"""
audit2_b1_canaltie.py -- BATCH 1 of the second full maths audit (July 28 2026)

TARGET
  KS_canal_tie_theorem_postaudit.md  (UPLOADED version, 4113 words -- newer than the
  project copy).  Boxed theorem, sec.1:

      C_{r theta r} = -((Lambda-2)/2) * A^3 / (Phi * sqrt(A^2 - Phi'^2)) * d_theta Y

  with Lambda = ell(ell+1) the S^2 eigenvalue, and the full round-base residual of sec.4a:

      C_{rar} = -((Lambda-2)/2) d_a Y / sin^2 r
      C_{abc} = -((Lambda-2)/2) (ghat_bc d_a Y - ghat_ac d_b Y)
      C_{rab} = 0

METHOD -- deliberately NOT the document's route
  The document computes M, then K = g sqrt(det M) M^{-1}, then linearises K via its
  boxed K_1 formula (sec.3.4).  Here we instead carry the FULL nonlinear objects as
  first-order dual numbers (a0 + eps a1) from the metric onward, so the linearisation
  is done by the arithmetic rather than by a hand-derived formula.  If the document's
  K_1 formula were wrong, this would disagree.

  Base chosen independently of the document's examples:
      A(r) = 1 + r^2 ,  Phi(r) = r + r^3/10
  This is neither round, nor LTB, nor the document's (r^{13/10}, 1 + 2r^2/5) profile.
  Checked below: Q > 0 and P > 0 on the sampled range, so the positive branch applies.

CHECKS
  T1  ghat Laplacian of P_ell(cos theta) returns -Lambda Y with Lambda = ell(ell+1).
  T2  Background M_0 = diag(Q,P,P) with Q,P as in sec.3.1.
  T3  Background Codazzi vanishes identically (sec.3.2 claim).
  T4  C_{r theta r} at O(eps) matches the boxed closed form, generic base, ell = 2,3,4.
  T5  The five M_1 components of sec.3.3 reproduced.
  T6  Round base: all four sec.4a components, including the two claimed identically zero.
  T7  The ell = 1 kernel: the FULL residual (every component) vanishes on the round base.

CORRECTION LINEAGE
  none yet for this file.
"""
import sympy as sp

r, th, ph = sp.symbols('r theta phi')
X = [r, th, ph]
n = 3

# ---------- first-order dual arithmetic:  a = (a0, a1) means a0 + eps*a1 ----------
def dadd(a, b):  return (a[0] + b[0], a[1] + b[1])
def dsub(a, b):  return (a[0] - b[0], a[1] - b[1])
def dmul(a, b):  return (a[0]*b[0], a[0]*b[1] + a[1]*b[0])
def dinv(a):     return (1/a[0], -a[1]/a[0]**2)
def ddiv(a, b):  return dmul(a, dinv(b))
def dsqrt(a):    return (sp.sqrt(a[0]), a[1]/(2*sp.sqrt(a[0])))
def dscal(c, a): return (c*a[0], c*a[1])
def ddiff(a, x): return (sp.diff(a[0], x), sp.diff(a[1], x))
def dzero():     return (sp.S(0), sp.S(0))
def dsimp(a):    return (sp.simplify(a[0]), sp.simplify(a[1]))

def dmatinv(Mt):
    """inverse of a 3x3 dual matrix with DIAGONAL zeroth order."""
    A0 = sp.Matrix(3, 3, lambda i, j: Mt[i][j][0])
    A1 = sp.Matrix(3, 3, lambda i, j: Mt[i][j][1])
    A0i = A0.inv()
    first = -A0i*A1*A0i
    return [[(sp.together(A0i[i, j]), sp.together(first[i, j])) for j in range(3)] for i in range(3)]

def dmatdet(Mt):
    A0 = sp.Matrix(3, 3, lambda i, j: Mt[i][j][0])
    A1 = sp.Matrix(3, 3, lambda i, j: Mt[i][j][1])
    d0 = A0.det()
    d1 = d0*sp.trace(A0.inv()*A1)
    return (sp.together(d0), sp.together(d1))

# ---------- the base and the perturbation ----------
A = 1 + r**2
Phi = r + r**3/sp.Integer(10)

def run(ell, round_base=False, verbose=True):
    Aa = sp.S(1) if round_base else A
    Pp = sp.sin(r) if round_base else Phi
    Y = sp.legendre(ell, sp.cos(th))
    Lam = ell*(ell + 1)

    # metric: only g_rr is perturbed -> stays diagonal
    g = [[dzero() for _ in range(3)] for _ in range(3)]
    g[0][0] = (Aa**2, 2*Aa**2*Y)          # A^2 (1+eps Y)^2  -> A^2 + eps 2A^2 Y
    g[1][1] = (Pp**2, sp.S(0))
    g[2][2] = (Pp**2*sp.sin(th)**2, sp.S(0))
    gi = [[dzero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        gi[i][i] = dinv(g[i][i])

    # Christoffel
    Gam = [[[dzero() for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            for c in range(3):
                acc = dzero()
                for d in range(3):
                    t = dadd(dsub(ddiff(g[d][b], X[c]), dzero()), ddiff(g[d][c], X[b]))
                    t = dsub(t, ddiff(g[b][c], X[d]))
                    acc = dadd(acc, dmul(gi[a][d], t))
                Gam[a][b][c] = dscal(sp.Rational(1, 2), acc)

    # Riemann R^a_{bcd}
    Riem = [[[[dzero() for _ in range(3)] for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    e_ = dsub(ddiff(Gam[a][d][b], X[c]), ddiff(Gam[a][c][b], X[d]))
                    for e in range(3):
                        e_ = dadd(e_, dsub(dmul(Gam[a][c][e], Gam[e][d][b]),
                                           dmul(Gam[a][d][e], Gam[e][c][b])))
                    Riem[a][b][c][d] = e_

    Ric = [[dzero() for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc = dzero()
            for c in range(3):
                acc = dadd(acc, Riem[c][a][c][b])
            Ric[a][b] = acc
    Rs = dzero()
    for a in range(3):
        for b in range(3):
            Rs = dadd(Rs, dmul(gi[a][b], Ric[a][b]))

    # G_ab  and  M^a_b = -G^a_b
    Gd = [[dsub(Ric[a][b], dscal(sp.Rational(1, 2), dmul(Rs, g[a][b]))) for b in range(3)] for a in range(3)]
    M = [[dzero() for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc = dzero()
            for c in range(3):
                acc = dadd(acc, dmul(gi[a][c], Gd[c][b]))
            M[a][b] = dscal(-1, acc)

    detM = dmatdet(M)
    sq = dsqrt(detM)
    Minv = dmatinv(M)

    # K_ab = g_ac sqrt(detM) (M^{-1})^c_b
    K = [[dzero() for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc = dzero()
            for c in range(3):
                acc = dadd(acc, dmul(g[a][c], dmul(sq, Minv[c][b])))
            K[a][b] = acc

    # Codazzi C_abc = nabla_a K_bc - nabla_b K_ac
    def covd(a, b, c):
        out = ddiff(K[b][c], X[a])
        for d in range(3):
            out = dsub(out, dmul(Gam[d][a][b], K[d][c]))
            out = dsub(out, dmul(Gam[d][a][c], K[b][d]))
        return out
    C = [[[dsub(covd(a, b, c), covd(b, a, c)) for c in range(3)] for b in range(3)] for a in range(3)]
    return dict(g=g, M=M, K=K, C=C, Y=Y, Lam=Lam, Aa=Aa, Pp=Pp)


print("=" * 74)
print("T1  angular eigenvalue convention")
for ell in [0, 1, 2, 3]:
    Y = sp.legendre(ell, sp.cos(th))
    lap = sp.simplify(sp.diff(sp.sin(th)*sp.diff(Y, th), th)/sp.sin(th))
    lam = sp.simplify(-lap/Y) if sp.simplify(Y) != 0 else None
    print(f"   ell={ell}: -lap_S2 Y / Y = {sp.simplify(lam)}   (ell(ell+1) = {ell*(ell+1)})")

print()
print("=" * 74)
print("T2/T3  background M_0 and background Codazzi, generic base")
res = run(2)
Aa, Pp = res['Aa'], res['Pp']
Q = sp.simplify((Aa**2 - sp.diff(Pp, r)**2)/(Aa**2*Pp**2))
P = sp.simplify((sp.diff(Aa, r)*sp.diff(Pp, r) - Aa*sp.diff(Pp, r, 2))/(Aa**3*Pp))
print("   Q > 0 on (0,2)? ", [sp.nsimplify(Q.subs(r, v)) > 0 for v in [sp.Rational(1,2), 1, sp.Rational(3,2)]])
print("   P > 0 on (0,2)? ", [sp.nsimplify(P.subs(r, v)) > 0 for v in [sp.Rational(1,2), 1, sp.Rational(3,2)]])
M0 = sp.Matrix(3, 3, lambda i, j: sp.simplify(res['M'][i][j][0]))
print("   M_0 = diag(Q,P,P)? ", sp.simplify(M0 - sp.diag(Q, P, P)) == sp.zeros(3))
bg = max(sp.simplify(res['C'][a][b][c][0]) != 0 for a in range(3) for b in range(3) for c in range(3))
print("   background Codazzi identically zero? ", not bg)

print()
print("=" * 74)
print("T4  boxed theorem on a GENERIC base  (A = 1+r^2, Phi = r + r^3/10)")
for ell in [2, 3, 4]:
    res = run(ell)
    Lam = res['Lam']
    Y = res['Y']
    got = sp.simplify(res['C'][0][1][0][1])            # C_{r theta r}, O(eps)
    Phip = sp.diff(Phi, r)
    closed = -sp.Rational(Lam - 2, 2)*A**3/(Phi*sp.sqrt(A**2 - Phip**2))*sp.diff(Y, th)
    diff = sp.simplify(sp.expand_trig(sp.simplify(got - closed)))
    print(f"   ell={ell} (Lambda={Lam}): C_rtr - closed form = {diff}")

print()
print("=" * 74)
print("T5  the five M_1 components of sec.3.3, generic base, ell=2")
res = run(2)
Y = res['Y']
Phip, Phipp, Ap = sp.diff(Phi, r), sp.diff(Phi, r, 2), sp.diff(A, r)
expect = {
    (0, 0): 2*Y*Phip**2/(A**2*Phi**2),
    (0, 1): -Phip*sp.diff(Y, th)/(A**2*Phi),
    (1, 0): -Phip*sp.diff(Y, th)/Phi**3,
    (1, 1): -sp.diff(Y, th)/(Phi**2*sp.tan(th)) + 2*Y*Phipp/(A**2*Phi) - 2*Y*Ap*Phip/(A**3*Phi),
    (2, 2): -sp.diff(Y, th, 2)/Phi**2 + 2*Y*Phipp/(A**2*Phi) - 2*Y*Ap*Phip/(A**3*Phi),
}
for (i, j), e in expect.items():
    got = res['M'][i][j][1]
    print(f"   M_1^{i}_{j}: match = {sp.simplify(sp.expand_trig(sp.simplify(got - e))) == 0}")
others = [(i, j) for i in range(3) for j in range(3) if (i, j) not in expect]
nz = [(i, j) for (i, j) in others if sp.simplify(res['M'][i][j][1]) != 0]
print(f"   all other components zero? {nz == []}")

print()
print("=" * 74)
print("T6  ROUND base -- the full sec.4a residual")
for ell in [2, 3]:
    res = run(ell, round_base=True)
    Lam, Y = res['Lam'], res['Y']
    c = lambda a, b, d: sp.simplify(sp.expand_trig(sp.simplify(res['C'][a][b][d][1])))
    e_rtr = -sp.Rational(Lam - 2, 2)*sp.diff(Y, th)/sp.sin(r)**2
    e_tpp = -sp.Rational(Lam - 2, 2)*sp.sin(th)**2*sp.diff(Y, th)
    print(f"   ell={ell}:")
    print(f"     C_rtr  - expected = {sp.simplify(c(0,1,0) - e_rtr)}")
    print(f"     C_tpp  - expected = {sp.simplify(c(1,2,2) - e_tpp)}")
    print(f"     C_rtt  = {c(0,1,1)}   (claimed identically 0)")
    print(f"     C_rpp  = {c(0,2,2)}   (claimed identically 0)")
    print(f"     C_rtp  = {c(0,1,2)} ,  C_tpr = {c(1,2,0)}")

print()
print("=" * 74)
print("T7  the ell = 1 kernel -- FULL residual on the round base")
res = run(1, round_base=True)
allz = True
bad = []
for a in range(3):
    for b in range(3):
        for c in range(3):
            v = sp.simplify(sp.expand_trig(sp.simplify(res['C'][a][b][c][1])))
            if v != 0:
                allz = False
                bad.append(((a, b, c), v))
print(f"   every component of C^(1) vanishes at ell=1? {allz}")
if bad:
    for k, v in bad[:6]:
        print("     nonzero:", k, v)

print()
print("T7b  ell = 0 (constant Y): full residual")
res = run(0, round_base=True)
allz0 = all(sp.simplify(res['C'][a][b][c][1]) == 0 for a in range(3) for b in range(3) for c in range(3))
print(f"   every component vanishes at ell=0? {allz0}")
