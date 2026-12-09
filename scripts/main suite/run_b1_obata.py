"""Independent check of the canal-tie sec.6 normal-deformation insert, via an
explicit S^3 -> E^4 embedding rather than the quoted variation formulas."""
import sympy as sp
ch,th,ph,eps=sp.symbols('chi theta phi epsilon')
U=[ch,th,ph]
nhat=sp.Matrix([sp.cos(ch), sp.sin(ch)*sp.cos(th),
                sp.sin(ch)*sp.sin(th)*sp.cos(ph), sp.sin(ch)*sp.sin(th)*sp.sin(ph)])
gam=sp.Matrix(3,3, lambda i,j: sp.simplify(sum(sp.diff(nhat[k],U[i])*sp.diff(nhat[k],U[j]) for k in range(4))))
print("background induced metric = diag:", [sp.simplify(gam[i,i]) for i in range(3)], " offdiag zero:",
      all(sp.simplify(gam[i,j])==0 for i in range(3) for j in range(3) if i!=j))

Ys={0:sp.Integer(1),1:sp.cos(ch),2:4*sp.cos(ch)**2-1,3:sp.cos(ch)*(2*sp.cos(ch)**2-1)}
def lap(f):
    gi=gam.inv()
    Gam=[[[sp.simplify(sum(gi[a,d]*(sp.diff(gam[d,b],U[c])+sp.diff(gam[d,c],U[b])-sp.diff(gam[b,c],U[d])) for d in range(3))/2)
           for c in range(3)] for b in range(3)] for a in range(3)]
    return sp.simplify(sum(gi[a,b]*(sp.diff(f,U[a],U[b])-sum(Gam[c][a][b]*sp.diff(f,U[c]) for c in range(3))) for a in range(3) for b in range(3))), Gam
def hess(f,Gam):
    return sp.Matrix(3,3, lambda a,b: sp.simplify(sp.diff(f,U[a],U[b])-sum(Gam[c][a][b]*sp.diff(f,U[c]) for c in range(3))))

for ell in [0,1,2,3]:
    xi=Ys[ell]
    L,Gam=lap(xi)
    Lam=sp.simplify(-L/xi) if sp.simplify(xi)!=0 else sp.S(0)
    X=(1+eps*xi)*nhat
    # induced metric to O(eps)
    h=sp.Matrix(3,3, lambda i,j: sum(sp.diff(X[k],U[i])*sp.diff(X[k],U[j]) for k in range(4)))
    h0=sp.Matrix(3,3, lambda i,j: sp.simplify(h[i,j].subs(eps,0)))
    h1=sp.Matrix(3,3, lambda i,j: sp.simplify(sp.diff(h[i,j],eps).subs(eps,0)))
    # unit normal to O(eps): N = (nhat - eps*grad xi)/|..| ; build by Gram-Schmidt on tangents
    T=[sp.Matrix([sp.diff(X[k],U[i]) for k in range(4)]) for i in range(3)]
    Nv=nhat - eps*sum((gam.inv()[a,b]*sp.diff(xi,U[b])*T[a] for a in range(3) for b in range(3)), sp.zeros(4,1))
    # K_ij = -N . d_i d_j X   (outward normal => K=+h on background)
    K=sp.Matrix(3,3, lambda i,j: -sum(Nv[k]*sp.diff(X[k],U[i],U[j]) for k in range(4)))
    K0=sp.Matrix(3,3, lambda i,j: sp.simplify(K[i,j].subs(eps,0)))
    K1=sp.Matrix(3,3, lambda i,j: sp.simplify(sp.diff(K[i,j],eps).subs(eps,0)))
    # checks
    c1=sp.simplify(h1-2*xi*K0)                        # dh = 2 xi K
    Hs=hess(xi,Gam)
    c2=sp.simplify(K1-(-Hs+xi*h0))                    # dK_ij = -nabla nabla xi + xi h
    trK1=sp.simplify(sum(h0.inv()[i,j]*K1[i,j] for i in range(3) for j in range(3)))
    dKscal=sp.simplify(trK1-2*xi*sum(h0.inv()[i,a]*h0.inv()[j,b]*K0[a,b]*K0[i,j] for i in range(3) for j in range(3) for a in range(3) for b in range(3)))
    TF=sp.simplify(K1-(sp.Rational(1,3))*h0*trK1)
    # shape operator variation
    S1=sp.simplify(-h0.inv()*h1*h0.inv()*K0*h0 + h0.inv()*K1)   # d(h^{-1}K)
    S1=sp.simplify(h0.inv()*K1 - h0.inv()*h1*h0.inv()*K0)
    print(f"\n ell={ell}  Lambda_S3={sp.simplify(Lam)}")
    print(f"   dh = 2 xi K            : {c1==sp.zeros(3)}")
    print(f"   dK_ij formula          : {c2==sp.zeros(3)}")
    print(f"   dK_ij itself zero?     : {K1==sp.zeros(3)}   (K1 = {sp.simplify(K1[0,0])} * ... )")
    print(f"   traceless part of dK   : {'ZERO' if TF==sp.zeros(3) else 'nonzero'}")
    print(f"   scalar dK              : {sp.simplify(dKscal)}   (expect (Lambda-3)*xi = {sp.simplify((Lam-3)*xi)})")
    print(f"   shape-operator var     : {'ZERO' if sp.simplify(S1)==sp.zeros(3) else 'nonzero'}")
