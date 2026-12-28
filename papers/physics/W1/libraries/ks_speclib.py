import sympy as sp, numpy as np
chi, th, ph = sp.symbols('chi theta phi', real=True)
# S^3 embedding coords
x1=sp.sin(chi)*sp.sin(th)*sp.cos(ph); x2=sp.sin(chi)*sp.sin(th)*sp.sin(ph)
x3=sp.sin(chi)*sp.cos(th);            x4=sp.cos(chi)
S=sp.sin(chi); ST=sp.sin(th)

def grid(n=90):
    xg,wg=np.polynomial.legendre.leggauss(n)
    C=(xg+1)*np.pi/2; WC=wg*np.pi/2
    T=(xg+1)*np.pi/2; WT=wg*np.pi/2
    P=np.linspace(0,2*np.pi,2*n,endpoint=False); WP=np.full(2*n,2*np.pi/(2*n))
    CC,TT,PP=np.meshgrid(C,T,P,indexing='ij')
    W=WC[:,None,None]*WT[None,:,None]*WP[None,None,:]
    vol=np.sin(CC)**2*np.sin(TT)
    return CC,TT,PP,W*vol
CC,TT,PP,WV=grid()

def set_grid(n):
    """Rebind the module-level quadrature grid. Children must call this rather
    than assigning CC/TT/PP/WV themselves: ev() and I() close over the module
    globals, so a local rebinding would leave them on the default grid."""
    global CC,TT,PP,WV
    CC,TT,PP,WV = grid(n)
    return CC,TT,PP,WV
def ev(expr): 
    f=sp.lambdify((chi,th,ph),expr,'numpy')
    return np.broadcast_to(np.asarray(f(CC,TT,PP),dtype=float),CC.shape)
def I(A): return float(np.sum(WV*A))

def grad2(f):      # |grad f|^2
    return (ev(sp.diff(f,chi))**2 + ev(sp.diff(f,th))**2/np.sin(CC)**2
            + ev(sp.diff(f,ph))**2/(np.sin(CC)**2*np.sin(TT)**2))
def dot(f,g):
    return (ev(sp.diff(f,chi))*ev(sp.diff(g,chi))
            + ev(sp.diff(f,th))*ev(sp.diff(g,th))/np.sin(CC)**2
            + ev(sp.diff(f,ph))*ev(sp.diff(g,ph))/(np.sin(CC)**2*np.sin(TT)**2))



# ---------------------------------------------------------------
# Demonstration. Guarded so that importing this module has no side
# effects; the dependent tests previously split this file's source at
# a marker string to avoid running it, which was fragile.
# ---------------------------------------------------------------
if __name__ == '__main__':
    print("[1] quadrature: Vol(S^3) =", I(np.ones_like(CC)), " exact", 2*np.pi**2)

    # harmonics and their Laplace eigenvalues via  lam = int|grad Y|^2 / int Y^2
    HARM={'n=1: x4':x4, 'n=1: x1':x1, 'n=2: 4x4^2-1':4*x4**2-1,
          'n=2: x1x2':x1*x2, 'n=3: x4(4x4^2-3)':x4*(4*x4**2-3), 'n=3: x1x2x3':x1*x2*x3}
    print("\n[2] Laplace eigenvalues  lam = n(n+2):")
    for k,Y in HARM.items():
        Yv=ev(Y); num=I(grad2(Y)); den=I(Yv**2)
        print(f"    {k:22s} lam = {num/den:10.6f}")

    print("\n[3] first-order shift formula vs EXACT scaling (u = const eps):")
    print("    leaf = sphere of radius 1+eps  =>  E = lam/(1+eps)^2  =>  E1 = -2 lam eps")
    for k,Y in list(HARM.items())[:3]:
        Yv=ev(Y); nrm=I(Yv**2); lam=I(grad2(Y))/nrm
        # h = 2*eps*gamma  (u=eps const, du=0):  tr h = 6 eps, h^ab d_a d_b = 2 eps |grad|^2
        dE = I(0.5*6*grad2(Y)/nrm - 2*grad2(Y)/nrm - 0.5*lam*6*Yv**2/nrm)
        print(f"    {k:22s} formula {dE:10.6f}   exact {-2*lam:10.6f}")
