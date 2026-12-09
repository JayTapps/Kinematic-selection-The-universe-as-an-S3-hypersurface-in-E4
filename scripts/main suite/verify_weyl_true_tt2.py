"""
verify_weyl_true_tt2.py -- REAL P1 test, building-block evaluation strategy.
All geometric data (X, dX, ddX, dddX, conf and derivatives) evaluated at the
rational point first; h, dh, ddh, Christoffel pairs, curvature, Ricci, Weyl
assembled by exact rational arithmetic (no nsimplify anywhere: it approximates large rationals as surds and corrupts exactness -- caught and removed). Validators: tr h, div h, single-mu
eigen-certificate (predicted mu = 2n). n=3 control (Weyl==0), n=4 verdict.
"""
import sympy as sp
from itertools import product
import random

def build_C(N, seed=11):
    random.seed(seed)
    S = [[sp.Rational(random.randint(-3,3), random.randint(1,4)) for _ in range(N)] for _ in range(N)]
    S = [[(S[i][j]+S[j][i])/2 for j in range(N)] for i in range(N)]
    trS = sum(S[i][i] for i in range(N))
    S = [[S[i][j]-(trS/N if i==j else 0) for j in range(N)] for i in range(N)]
    C = [[[[S[a][c]*S[b][d]-S[a][d]*S[b][c] for d in range(N)] for c in range(N)]
          for b in range(N)] for a in range(N)]
    r = [[sum(C[a][b][a][d] for a in range(N)) for d in range(N)] for b in range(N)]
    tr_r = sum(r[b][b] for b in range(N))
    d_ = lambda i,j: 1 if i==j else 0
    D = [[[[C[A][B][Cc][Dd]
            - (d_(A,Cc)*r[B][Dd]+d_(B,Dd)*r[A][Cc]-d_(A,Dd)*r[B][Cc]-d_(B,Cc)*r[A][Dd])/sp.Integer(N-2)
            + tr_r*(d_(A,Cc)*d_(B,Dd)-d_(A,Dd)*d_(B,Cc))/sp.Integer((N-1)*(N-2))
            for Dd in range(N)] for Cc in range(N)] for B in range(N)] for A in range(N)]
    chk = max(abs(sp.N(sum(D[a][b][a][dd] for a in range(N)))) for b in range(N) for dd in range(N))
    assert chk < 1e-12
    return D

def run(n):
    N = n+1
    ys = sp.symbols(f'y1:{n+1}')
    rho = sum(y*y for y in ys)
    X = [2*y/(1+rho) for y in ys] + [(1-rho)/(1+rho)]
    pts = [sp.Rational(1,3), sp.Rational(1,5), sp.Rational(1,7), sp.Rational(1,11)][:n]
    sub = dict(zip(ys, pts))
    # building blocks at the point (exact rationals)
    Xp   = [(x.subs(sub)) for x in X]
    dX   = [[(sp.diff(x, ys[i]).subs(sub)) for i in range(n)] for x in X]
    ddX  = [[[(sp.diff(x, ys[i], ys[j]).subs(sub)) for j in range(n)] for i in range(n)] for x in X]
    dddX = [[[[(sp.diff(x, ys[i], ys[j], ys[k]).subs(sub)) for k in range(n)]
              for j in range(n)] for i in range(n)] for x in X]
    conf   = 4/(1+rho)**2
    c0   = (conf.subs(sub))
    dc   = [(sp.diff(conf, ys[i]).subs(sub)) for i in range(n)]
    ddc  = [[(sp.diff(conf, ys[i], ys[j]).subs(sub)) for j in range(n)] for i in range(n)]
    Cw = build_C(N)
    # M_AC(x) = C_ABCD x^B x^D and derivatives at the point via chain rule
    def Mval(A,Cc):        return sum(Cw[A][B][Cc][D]*Xp[B]*Xp[D] for B in range(N) for D in range(N))
    def dM(A,Cc,i):        return sum(Cw[A][B][Cc][D]*(dX[B][i]*Xp[D]+Xp[B]*dX[D][i]) for B in range(N) for D in range(N))
    def ddM(A,Cc,i,j):     return sum(Cw[A][B][Cc][D]*(ddX[B][i][j]*Xp[D]+dX[B][i]*dX[D][j]
                                    +dX[B][j]*dX[D][i]+Xp[B]*ddX[D][i][j]) for B in range(N) for D in range(N))
    Mv  = [[Mval(A,Cc) for Cc in range(N)] for A in range(N)]
    Md  = [[[dM(A,Cc,i) for i in range(n)] for Cc in range(N)] for A in range(N)]
    Mdd = [[[[ddM(A,Cc,i,j) for j in range(n)] for i in range(n)] for Cc in range(N)] for A in range(N)]
    # h, dh, ddh at the point: h_ij = sum_{A,C} e^A_i M_AC e^C_j with e^A_i = dX[A][i]
    def hval(i,j):
        return sum(dX[A][i]*Mv[A][Cc]*dX[Cc][j] for A in range(N) for Cc in range(N))
    def dh(i,j,k):
        return sum(ddX[A][i][k]*Mv[A][Cc]*dX[Cc][j] + dX[A][i]*Md[A][Cc][k]*dX[Cc][j]
                 + dX[A][i]*Mv[A][Cc]*ddX[Cc][j][k] for A in range(N) for Cc in range(N))
    def ddh(i,j,k,l):
        s = sp.Integer(0)
        for A in range(N):
            for Cc in range(N):
                s += (dddX[A][i][k][l]*Mv[A][Cc]*dX[Cc][j]
                    + ddX[A][i][k]*Md[A][Cc][l]*dX[Cc][j]
                    + ddX[A][i][k]*Mv[A][Cc]*ddX[Cc][j][l]
                    + ddX[A][i][l]*Md[A][Cc][k]*dX[Cc][j]
                    + dX[A][i]*Mdd[A][Cc][k][l]*dX[Cc][j]
                    + dX[A][i]*Md[A][Cc][k]*ddX[Cc][j][l]
                    + ddX[A][i][l]*Mv[A][Cc]*ddX[Cc][j][k]
                    + dX[A][i]*Md[A][Cc][l]*ddX[Cc][j][k]
                    + dX[A][i]*Mv[A][Cc]*dddX[Cc][j][k][l])
        return s
    hp   = [[hval(i,j) for j in range(n)] for i in range(n)]
    hd   = [[[dh(i,j,k) for k in range(n)] for j in range(n)] for i in range(n)]
    hdd  = [[[[ddh(i,j,k,l) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    # metric blocks
    gp   = [[c0 if i==j else sp.Integer(0) for j in range(n)] for i in range(n)]
    gd   = [[[ (dc[k] if i==j else sp.Integer(0)) for k in range(n)] for j in range(n)] for i in range(n)]
    gdd  = [[[[ (ddc[k][l] if i==j else sp.Integer(0)) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    gi0  = [[ (1/c0 if i==j else sp.Integer(0)) for j in range(n)] for i in range(n)]
    gi0d = [[[ (-dc[k]/c0**2 if i==j else sp.Integer(0)) for k in range(n)] for j in range(n)] for i in range(n)]
    gi1  = [[-hp[i][j]/c0**2 for j in range(n)] for i in range(n)]
    gi1d = [[[-hd[i][j][k]/c0**2 + 2*hp[i][j]*dc[k]/c0**3 for k in range(n)] for j in range(n)] for i in range(n)]
    # Christoffel pairs and their derivatives at the point
    def G0f(l,i,j):
        return sum(gi0[l][m]*(gd[m][i][j]+gd[m][j][i]-gd[i][j][m]) for m in range(n))/2
    def G1f(l,i,j):
        s = sp.Integer(0)
        for m in range(n):
            s += gi0[l][m]*(hd[m][i][j]+hd[m][j][i]-hd[i][j][m])
            s += gi1[l][m]*(gd[m][i][j]+gd[m][j][i]-gd[i][j][m])
        return s/2
    def dG0f(l,i,j,k):
        s = sp.Integer(0)
        for m in range(n):
            s += gi0d[l][m][k]*(gd[m][i][j]+gd[m][j][i]-gd[i][j][m])
            s += gi0[l][m]*(gdd[m][i][j][k]+gdd[m][j][i][k]-gdd[i][j][m][k])
        return s/2
    def dG1f(l,i,j,k):
        s = sp.Integer(0)
        for m in range(n):
            s += gi0d[l][m][k]*(hd[m][i][j]+hd[m][j][i]-hd[i][j][m])
            s += gi0[l][m]*(hdd[m][i][j][k]+hdd[m][j][i][k]-hdd[i][j][m][k])
            s += gi1d[l][m][k]*(gd[m][i][j]+gd[m][j][i]-gd[i][j][m])
            s += gi1[l][m]*(gdd[m][i][j][k]+gdd[m][j][i][k]-gdd[i][j][m][k])
        return s/2
    G0p = {}; G1p = {}; dG0p = {}; dG1p = {}
    for l,i,j in product(range(n), repeat=3):
        if i<=j:
            G0p[(l,i,j)] = G0f(l,i,j); G1p[(l,i,j)] = G1f(l,i,j)
            dG0p[(l,i,j)] = [dG0f(l,i,j,k) for k in range(n)]
            dG1p[(l,i,j)] = [dG1f(l,i,j,k) for k in range(n)]
    pG0 = lambda l,i,j: G0p[(l,i,j)] if i<=j else G0p[(l,j,i)]
    pG1 = lambda l,i,j: G1p[(l,i,j)] if i<=j else G1p[(l,j,i)]
    pdG0 = lambda l,i,j,k: dG0p[(l,i,j)][k] if i<=j else dG0p[(l,j,i)][k]
    pdG1 = lambda l,i,j,k: dG1p[(l,i,j)][k] if i<=j else dG1p[(l,j,i)][k]
    # validators
    trh = sum(gi0[i][j]*hp[i][j] for i in range(n) for j in range(n))
    divmax = 0
    for j in range(n):
        s = sum(gi0[i][k]*(hd[i][j][k]
              - sum(pG0(m,k,i)*hp[m][j] + pG0(m,k,j)*hp[i][m] for m in range(n)))
              for i in range(n) for k in range(n))
        divmax = max(divmax, 0 if sp.simplify(s) == 0 else abs(sp.N(s)))
    # Riemann pairs
    def Rup(l,i,j,k):
        r0 = pdG0(l,i,k,j) - pdG0(l,i,j,k)
        r1 = pdG1(l,i,k,j) - pdG1(l,i,j,k)
        for m in range(n):
            r0 += pG0(l,j,m)*pG0(m,i,k) - pG0(l,k,m)*pG0(m,i,j)
            r1 += (pG0(l,j,m)*pG1(m,i,k) + pG1(l,j,m)*pG0(m,i,k)
                   - pG0(l,k,m)*pG1(m,i,j) - pG1(l,k,m)*pG0(m,i,j))
        return r0, r1
    RU = {}
    for l,i,j,k in product(range(n), repeat=4):
        if j<k: RU[(l,i,j,k)] = Rup(l,i,j,k)
    def rup(l,i,j,k):
        if j==k: return sp.Integer(0), sp.Integer(0)
        if j<k:  return RU[(l,i,j,k)]
        a,b = RU[(l,i,k,j)]; return -a,-b
    RL = {}
    for l,i,j,k in product(range(n), repeat=4):
        if j<k:
            a0=sp.Integer(0); a1=sp.Integer(0)
            for m in range(n):
                u0,u1 = rup(m,i,j,k)
                a0 += gp[l][m]*u0; a1 += gp[l][m]*u1 + hp[l][m]*u0
            RL[(l,i,j,k)] = (a0,a1)
    def prl(l,i,j,k):
        if j==k: return sp.Integer(0), sp.Integer(0)
        if j<k:  return RL[(l,i,j,k)]
        a,b = RL[(l,i,k,j)]; return -a,-b
    RIC0=[[sp.Integer(0)]*n for _ in range(n)]; RIC1=[[sp.Integer(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            a0=sp.Integer(0); a1=sp.Integer(0)
            for l in range(n):
                for k in range(n):
                    u0,u1 = prl(l,i,k,j)
                    a0 += gi0[l][k]*u0; a1 += gi0[l][k]*u1 + gi1[l][k]*u0
            RIC0[i][j]=a0; RIC1[i][j]=a1
    S0 = sum(gi0[i][j]*RIC0[i][j] for i in range(n) for j in range(n))
    S1 = sp.simplify(sum(gi0[i][j]*RIC1[i][j] + gi1[i][j]*RIC0[i][j]
                          for i in range(n) for j in range(n)))
    mus = set()
    for i in range(n):
        for j in range(n):
            if hp[i][j] != 0:
                mus.add((sp.cancel(RIC1[i][j]/hp[i][j])))
    def weyl1(l,i,j,k):
        _, r1 = prl(l,i,j,k)
        t1 = r1
        t1 -= (gp[l][j]*RIC1[i][k] + hp[l][j]*RIC0[i][k]
               - gp[l][k]*RIC1[i][j] - hp[l][k]*RIC0[i][j]
               - gp[i][j]*RIC1[l][k] - hp[i][j]*RIC0[l][k]
               + gp[i][k]*RIC1[l][j] + hp[i][k]*RIC0[l][j])/(n-2)
        t1 += (S1*(gp[l][j]*gp[i][k] - gp[l][k]*gp[i][j])
               + S0*(gp[l][j]*hp[i][k] + hp[l][j]*gp[i][k]
                     - gp[l][k]*hp[i][j] - hp[l][k]*gp[i][j]))/((n-1)*(n-2))
        return t1
    f2 = 1/c0
    N2 = sp.Integer(0); comp = sp.Integer(0)
    for l,i,j,k in product(range(n), repeat=4):
        if j < k:
            w = (sp.cancel(weyl1(l,i,j,k)))
            if (l,i,j,k)==(0,1,0,1): comp = w*f2**2
            N2 += 2*(w*f2**2)**2
    return dict(trh=(trh), divmax=divmax, S1=S1, mu=mus,
                N2=(N2), comp=(comp))

for n in (3, 4):
    r = run(n)
    print(f"=== n = {n} (genuine window-TT floor mode) ===")
    print(f"  validators: tr h = {r['trh']},  max|div h| = {r['divmax']:.1e},  "
          f"deltaR_scalar = {r['S1']}")
    print(f"  deltaRic = mu*h: mu set = {r['mu']}   (single value 2n = {2*n} certifies the floor eigenmode)")
    print(f"  |deltaW|^2 = {r['N2']}   probe dW_1212 = {r['comp']}")
    if n == 3:
        print(f"  3D CONTROL: {'PASS' if r['N2']==0 else 'FAIL'}")
    else:
        nz = r['N2'] != 0
        print(f"  P1 VERDICT (n=4): deltaW {'NONZERO — Gauss/Weyl obstruction ESTABLISHED at the floor' if nz else 'ZERO — expectation REFUTED'}")
