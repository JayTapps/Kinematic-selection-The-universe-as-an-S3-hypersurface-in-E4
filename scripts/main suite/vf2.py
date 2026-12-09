"""Numerical check of the delta-Ktilde variation formula and h-tilde_rth,
on a non-round base. Same claim as vf1, evaluated rather than simplified."""
import sympy as sp
r,th,eps = sp.symbols('r theta epsilon')
X=[r,th,sp.Symbol('phi')]; N=3
A = 1+r**2; PH = r + r**3/10
ell=2; Y = sp.legendre(ell, sp.cos(th))

g = sp.diag((A*(1+eps*Y))**2, PH**2, PH**2*sp.sin(th)**2)
ginv = sp.diag(1/g[0,0], 1/g[1,1], 1/g[2,2])
dg=[[[sp.diff(g[i,j],X[k]) for k in range(N)] for j in range(N)] for i in range(N)]
Gam=[[[sum(ginv[l,m]*(dg[m][i][j]+dg[m][j][i]-dg[i][j][m]) for m in range(N))/2
       for j in range(N)] for i in range(N)] for l in range(N)]
Ric=sp.zeros(N,N)
for i in range(N):
    for j in range(N):
        s=0
        for l in range(N):
            s+= sp.diff(Gam[l][i][j],X[l]) - sp.diff(Gam[l][i][l],X[j])
            for m in range(N):
                s+= Gam[l][l][m]*Gam[m][i][j] - Gam[l][j][m]*Gam[m][i][l]
        Ric[i,j]=s
Rs = sum(ginv[i,j]*Ric[i,j] for i in range(N) for j in range(N))
Mmix = ginv*( -(Ric - Rs*g/2) )

pts=[(sp.Rational(3,5), sp.Rational(7,10)), (sp.Rational(11,10), sp.Rational(5,4))]
ok_f=ok_h=True
for rv,tv in pts:
    sub={r:rv, th:tv}
    Mn = Mmix.subs(sub)
    M0 = sp.Matrix(3,3, lambda i,j: sp.nsimplify(Mn[i,j].subs(eps,0)))
    M1 = sp.Matrix(3,3, lambda i,j: sp.diff(Mn[i,j],eps).subs(eps,0))
    M0 = M0.applyfunc(lambda e: sp.N(e,40)); M1=M1.applyfunc(lambda e: sp.N(e,40))
    sq = sp.sqrt(M0.det()); M0i = M0.inv()
    formula = sq*( sp.Rational(1,2)*(M0i*M1).trace()*M0i - M0i*M1*M0i )
    # direct
    Kt = sp.sqrt(Mn.det())*Mn.inv()
    direct = sp.Matrix(3,3, lambda i,j: sp.N(sp.diff(Kt[i,j],eps).subs(eps,0),40))
    err = max(abs(sp.N(formula[i,j]-direct[i,j])) for i in range(3) for j in range(3))
    # h_rth
    g0 = sp.Matrix(3,3, lambda i,j: sp.N(g[i,j].subs(eps,0).subs(sub),40))
    htil = g0*direct
    Pp = sp.diff(PH,r)
    claim = sp.N((A*Pp*sp.diff(Y,th)/sp.sqrt(A**2-Pp**2)).subs(sub),40)
    errh = abs(sp.N(htil[0,1]-claim))
    print(f"  r={float(rv):.2f} th={float(tv):.2f}   |formula-direct|={float(err):.2e}   |h_rth-claim|={float(errh):.2e}")
    ok_f &= err<1e-25; ok_h &= errh<1e-25
print("\ndelta-Ktilde variation formula:", "PASS" if ok_f else "FAIL")
print("h-tilde_rth = A Phi' d_th Y / sqrt(A^2-Phi'^2):", "PASS" if ok_h else "FAIL")
