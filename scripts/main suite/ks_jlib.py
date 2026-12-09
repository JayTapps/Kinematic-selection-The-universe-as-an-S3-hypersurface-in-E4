import sympy as sp, numpy as np, time
chi, th, e, c = sp.symbols('chi theta e c', real=True)
X=[chi,th,sp.Symbol('phi')]; TP=2*np.pi**2

def compile_metric(g):
    gi=g.inv()
    Gam=[[[ sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m]))
            for m in range(3))/2 for j in range(3)] for i in range(3)] for l in range(3)]
    a=(chi,th,e)
    fG =[[[sp.lambdify(a,Gam[l][i][j],'numpy') for j in range(3)] for i in range(3)] for l in range(3)]
    fdG=[[[[sp.lambdify(a,sp.diff(Gam[l][i][j],X[k]),'numpy') for j in range(3)]
           for i in range(3)] for l in range(3)] for k in range(2)]
    fgi=[[sp.lambdify(a,gi[i,j],'numpy') for j in range(3)] for i in range(3)]
    fg =[[sp.lambdify(a,g[i,j],'numpy') for j in range(3)] for i in range(3)]
    fdet=sp.lambdify(a,sp.factor(g.det()),'numpy')
    return fG,fdG,fg,fgi,fdet

def evaluate(C,CC,TT,ev):
    fG,fdG,fg,fgi,fdet=C; sh=CC.shape
    B=lambda f: np.broadcast_to(np.asarray(f(CC,TT,ev),dtype=float),sh)
    G=np.array([[[B(fG[l][i][j]) for j in range(3)] for i in range(3)] for l in range(3)])
    dG=np.zeros((3,3,3,3)+sh)
    for k in range(2):
        for l in range(3):
            for i in range(3):
                for j in range(3): dG[k,l,i,j]=B(fdG[k][l][i][j])
    gm =np.array([[B(fg[i][j]) for j in range(3)] for i in range(3)])
    gmi=np.array([[B(fgi[i][j]) for j in range(3)] for i in range(3)])
    Ric=np.zeros((3,3)+sh)
    for i in range(3):
        for j in range(3):
            acc=np.zeros(sh)
            for l in range(3):
                acc+=dG[l,l,i,j]-dG[j,l,i,l]
                for m in range(3): acc+=G[l,l,m]*G[m,i,j]-G[l,j,m]*G[m,i,l]
            Ric[i,j]=acc
    Rs=np.einsum('ij...,ij...->...',gmi,Ric)
    M=-np.einsum('im...,mj...->ij...',gmi,Ric-Rs*gm/2)
    return np.linalg.det(np.moveaxis(M,[0,1],[-2,-1])), np.sqrt(np.abs(B(fdet)))

def J(C,ev,n=220):
    x,w=np.polynomial.legendre.leggauss(n); Cq=(x+1)*np.pi/2; W=w*np.pi/2
    CC,TT=np.meshgrid(Cq,Cq,indexing='ij'); WW=np.outer(W,W)
    d,v=evaluate(C,CC,TT,ev)
    return 2*np.pi*np.sum(WW*np.sqrt(np.abs(d))*v), float(d.min())



# ---------------------------------------------------------------
# Demonstration. Guarded so that importing this module has no side
# effects; the dependent tests previously split this file's source at
# a marker string to avoid running it, which was fragile.
# ---------------------------------------------------------------
if __name__ == '__main__':
    prof=sp.sin(chi)**3*sp.cos(chi)*sp.cos(th)
    print("STEP 3: is J stationary-to-second-order in the SCALAR direction at a NON-ROUND")
    print("        realizable convex background?  (round background gave eps^4)\n")
    print(f"{'c':>5} {'J0-2pi^2':>12} | {'eps':>6} {'J-J0':>13} {'/eps^2':>12} {'/eps^4':>10} {'minM':>8}")
    for cv in (0, sp.Rational(1,4), sp.Rational(1,2), 1):
        A0=1+cv*sp.sin(chi)**2; Phi=sp.sin(chi)
        A=A0*(1+e*prof)
        g=sp.diag(A**2, Phi**2, Phi**2*sp.sin(th)**2)
        t=time.time(); C=compile_metric(g)
        J0,dm0=J(C,0.0)
        print(f"{str(cv):>5} {J0-TP:12.3e} |   [compiled {time.time()-t:.0f}s, background min detM={dm0:.4f}]",flush=True)
        for ev in (0.02,0.04,0.08,0.16):
            Jv,dm=J(C,ev); d=Jv-J0
            print(f"{'':5} {'':12} | {ev:6.3f} {d:13.4e} {d/ev**2:12.4e} {d/ev**4:10.5f} {dm:8.4f}",flush=True)
        print()
