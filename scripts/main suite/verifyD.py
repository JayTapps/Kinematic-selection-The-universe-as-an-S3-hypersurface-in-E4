"""Independent check of the D prefactor, from the FULL nonlinear chain.
First order, pure l=2 lapse deformation, no drift:  C_rab = D * T_ab[Y].
Extract D = C_rthth / T_thth and compare to (a) my recorded form (b) the correction
(c) the claimed curvature identity."""
import sympy as sp
from sympy import Rational as R
import bijet as B

r = sp.Symbol('r')
def run(Af, Ff, r0, label):
    Ax=[R(sp.nsimplify(sp.diff(Af,r,k).subs(r,r0)/sp.factorial(k))) for k in range(B.JX+1)]
    Fx=[R(sp.nsimplify(sp.diff(Ff,r,k).subs(r,r0)/sp.factorial(k))) for k in range(B.JX+1)]
    A_,F_ = B.poly_x(Ax), B.poly_x(Fx)
    cos_t, sin_t = B.cos_u(), B.sin_u()
    # Y = P2(cos th) = (3cos^2 th - 1)/2
    Y = B.smul(R(1,2), B.sub(B.smul(3, B.mul(cos_t,cos_t)), B.const(1)))
    A2 = B.mul(A_,A_)
    g=[[B.zero() for _ in range(3)] for _ in range(3)]
    grr=B.zero(); tw=B.smul(2,B.mul(A2,Y))
    for j in range(B.JX+1):
        for k in range(B.JU+1):
            grr[0][j][k]=A2[0][j][k]; grr[1][j][k]=tw[0][j][k]
    g[0][0]=grr
    F2=B.mul(F_,F_); g[1][1]=F2; g[2][2]=B.mul(F2,B.mul(sin_t,sin_t))
    D=[B.dx,B.du,lambda a: B.zero()]
    ginv=[[B.zero() for _ in range(3)] for _ in range(3)]
    ginv[0][0]=B.inv(g[0][0]); ginv[1][1]=B.inv(g[1][1]); ginv[2][2]=B.inv(g[2][2])
    dg=[[[D[k](g[i][j]) for k in range(3)] for j in range(3)] for i in range(3)]
    Gam=[[[None]*3 for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                acc=B.zero()
                for m in range(3):
                    acc=B.add(acc,B.mul(ginv[l][m],B.sub(B.add(dg[m][i][j],dg[m][j][i]),dg[i][j][m])))
                Gam[l][i][j]=B.smul(R(1,2),acc)
    Ric=[[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc=B.zero()
            for l in range(3):
                acc=B.add(acc,D[l](Gam[l][i][j])); acc=B.sub(acc,D[j](Gam[l][i][l]))
                for m in range(3):
                    acc=B.add(acc,B.mul(Gam[l][l][m],Gam[m][i][j]))
                    acc=B.sub(acc,B.mul(Gam[l][j][m],Gam[m][i][l]))
            Ric[i][j]=acc
    Rs=B.zero()
    for i in range(3):
        for j in range(3): Rs=B.add(Rs,B.mul(ginv[i][j],Ric[i][j]))
    Ml=[[B.smul(-1,B.sub(Ric[i][j],B.smul(R(1,2),B.mul(Rs,g[i][j])))) for j in range(3)] for i in range(3)]
    M=[[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc=B.zero()
            for m in range(3): acc=B.add(acc,B.mul(ginv[i][m],Ml[m][j]))
            M[i][j]=acc
    def det3(X):
        t=B.zero()
        for (p,q,s2,sg) in [(0,1,2,1),(1,2,0,1),(2,0,1,1),(0,2,1,-1),(2,1,0,-1),(1,0,2,-1)]:
            t=B.add(t,B.smul(sg,B.mul(X[0][p],B.mul(X[1][q],X[2][s2]))))
        return t
    def adj3(X):
        Aj=[[B.zero() for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                r1,r2=[a for a in range(3) if a!=i]; c1,c2=[a for a in range(3) if a!=j]
                Aj[j][i]=B.smul((-1)**(i+j),B.sub(B.mul(X[r1][c1],X[r2][c2]),B.mul(X[r1][c2],X[r2][c1])))
        return Aj
    dM=det3(M); sq=B.sqrtj(dM); iD=B.inv(dM); aM=adj3(M)
    Km=[[B.mul(sq,B.mul(aM[i][j],iD)) for j in range(3)] for i in range(3)]
    K=[[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc=B.zero()
            for m in range(3): acc=B.add(acc,B.mul(g[i][m],Km[m][j]))
            K[i][j]=acc
    def cod(a,j,k):
        t=B.sub(D[a](K[j][k]),D[j](K[a][k]))
        for m in range(3):
            t=B.sub(t,B.mul(Gam[m][a][j],K[m][k])); t=B.sub(t,B.mul(Gam[m][a][k],K[j][m]))
            t=B.add(t,B.mul(Gam[m][j][a],K[m][k])); t=B.add(t,B.mul(Gam[m][j][k],K[a][m]))
        return t
    C = B.val(cod(0,1,1),1)                      # C_rthth at O(eps)
    Tth = R(3,2)*B.S0**2                          # T_thth = (3/2) sin^2 th  for l=2
    Dmeas = sp.nsimplify(C/Tth)
    # closed forms
    A0=Af.subs(r,r0); F0=Ff.subs(r,r0); Fp=sp.diff(Ff,r).subs(r,r0)
    Q=(Af**2-sp.diff(Ff,r)**2)/(Af**2*Ff**2); P=(sp.diff(Af,r)*sp.diff(Ff,r)-Af*sp.diff(Ff,r,2))/(Af**3*Ff)
    sQP=sp.sqrt(Q)/P
    rec = -sp.diff(sQP,r) - 2*sp.diff(Ff,r)/Ff*sQP + Af*sp.diff(Ff,r)/(Ff**2*sp.sqrt(Af**2-sp.diff(Ff,r)**2))
    cor = -sp.diff(sQP,r) + sp.diff(Ff,r)/Ff*sQP - Af*sp.diff(Ff,r)/sp.sqrt(Af**2-sp.diff(Ff,r)**2)
    # curvature identity
    Zp=sp.sqrt(Af**2-sp.diff(Ff,r)**2)
    k_sph=Zp/(Af*Ff)
    k_mer=(sp.diff(Ff,r)*sp.diff(Zp,r)-Zp*sp.diff(Ff,r,2))/Af**3
    ident=(1/k_mer)*sp.diff(sp.log(k_mer/k_sph),r)
    ev=lambda e: sp.nsimplify(sp.simplify(e.subs(r,r0)))
    print(f"{label}  r={r0}")
    print(f"   D measured (full chain)   = {Dmeas}")
    print(f"   recorded form (mine)      = {ev(rec)}   match: {sp.simplify(ev(rec)-Dmeas)==0}")
    print(f"   corrected form            = {ev(cor)}   match: {sp.simplify(ev(cor)-Dmeas)==0}")
    print(f"   curvature identity        = {ev(ident)}   match: {sp.simplify(ev(ident)-Dmeas)==0}")

run(1+r**2/4, r-r**3/12, R(1,2), "B2")
run(1+r**2/2, r-r**3/8,  R(1,2), "B4")
