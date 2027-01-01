"""The closed binary leaf: psi = beta0 + b1 + b2, three bubbles (rooms of radius a0, a1, a2), all three rooms closed. Base as in walk.py."""
import numpy as np, sys, pickle
import flat
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_simpson
def setup(H,A,a0):                    # H=[(m,pos)], A=[a1,a2]
    eps=[m*m/8/a for (m,_),a in zip(H,A)]
    def P_and(s,z,_=None):
        q=1+(s+z*z)/4/a0**2; psi=q**-.5; ps=-q**-1.5/8/a0**2; pz=-q**-1.5*z/4/a0**2
        for (m,p),e in zip(H,eps): R2=s+(z-p)**2+e*e; psi=psi+m/2*R2**-.5; ps=ps-m/4*R2**-1.5; pz=pz-m/2*(z-p)*R2**-1.5
        return psi**2,2*psi*ps,2*psi*pz
    prof=[]
    for i,(m,p) in enumerate(H):
        Bb=1+sum(mm/2/abs(p-pp) for j,(mm,pp) in enumerate(H) if j!=i); lr=np.linspace(np.log(eps[i]*1e-3),np.log(a0*1e4),200001); r=np.exp(lr); be=(1+r*r/4/a0**2)**-.5; bi=m/2/np.sqrt(r*r+eps[i]**2); ps=Bb*be+bi; dps=-Bb*be**3*r/4/a0**2-bi**3*r/(m/2)**2
        rad=1+2*r*dps/ps; dZ=ps**2*np.sqrt(np.maximum(1-rad**2,0)); Z=np.r_[0,np.cumsum(.5*(dZ[1:]*r[1:]+dZ[:-1]*r[:-1])*np.diff(lr))]; ith=np.where(np.diff(np.sign(ps**2*r-0*r)))[0]; a=ps**2*r
        loc=np.where((a[1:-1]<a[:-2])&(a[1:-1]<a[2:]))[0]; Z=Z-(Z[loc[0]] if len(loc) else 0); prof.append((CubicSpline(lr,Z),Bb,len(loc),a[loc[0]] if len(loc) else None))
    return eps,P_and,prof
def F0(rho,z,H,eps,prof,a0,k):
    r=[np.sqrt(rho**2+(z-p)**2) for m,p in H]; be=(1+(rho**2+z**2)/4/a0**2)**-.5; bs=[m/2/np.sqrt(x*x+e*e) for (m,p),x,e in zip(H,r,eps)]; W=be**2*z; zs=[]
    for i,((m,p),x,b) in enumerate(zip(H,r,bs)):
        W=W+(2*be*b+b*b)*(z-p); ot=sum(bb for j,bb in enumerate(bs) if j!=i); Bx=1+ot; Bb=prof[i][1]; g=lambda B:4*np.sqrt(x)*np.sqrt(m/2*B)*B; zs.append(prof[i][0](np.log(x+1e-300))+(g(Bx)-g(Bb))*be**4*(x/(x+eps[i]*10)))
    zs=np.array(zs); m0=zs.min(0); return np.array([W,-(m0-np.log(np.exp(-k*(zs-m0)).sum(0))/k)])
def mesh(H,eps,a0,lr=.1,nth=37,chi=.03):
    from scipy.spatial import Delaunay
    d=abs(H[0][1]-H[1][1]); pts=[]; th=np.linspace(0,np.pi,nth)
    for (m,a),e in zip(H,eps):
        for rr in np.exp(np.arange(np.log(e*np.tan(chi/2)),np.log(.5*d),lr)): pts.append(np.c_[rr*np.sin(th),a+rr*np.cos(th)])
    for rr in np.exp(np.arange(np.log(1.02*d),np.log(2*a0/np.tan(chi/2)),lr)): pts.append(np.c_[rr*np.sin(th),rr*np.cos(th)])
    X,Z=np.meshgrid(np.linspace(0,1.02*d,31),np.linspace(-1.02*d,1.02*d,61)); fl=np.c_[X.ravel(),Z.ravel()]; keep=np.hypot(*fl.T)<.985*d
    for m,a in H: keep&=np.hypot(fl[:,0],fl[:,1]-a)>.53*d
    pts.append(fl[keep]); X=np.vstack(pts); X[np.abs(X[:,0])<1e-13*(1+np.abs(X[:,1])),0]=0; T=Delaunay(X).simplices; ct=X[T].mean(1); ok=np.ones(len(T),bool)
    for (m,a),e in zip(H,eps): ok&=np.hypot(ct[:,0],ct[:,1]-a)>e*np.tan(chi/2)
    A=X[T]; ar=.5*((A[:,1,0]-A[:,0,0])*(A[:,2,1]-A[:,0,1])-(A[:,2,0]-A[:,0,0])*(A[:,1,1]-A[:,0,1])); per=np.linalg.norm(A-np.roll(A,1,1),axis=2).max(1); ok&=np.abs(ar)>1e-4*per**2; T=T[ok];ar=ar[ok]; T[ar<0]=T[ar<0][:,[0,2,1]]; return X,T
def build(H,A,a0,k=.3,sched=((2,1,60),(4.,.5,80),(8.,.3,80),(16.,.15,150)),u0=None,lr=.1,nth=37,verbose=True):
    from fe import FE
    eps,P,prof=setup(H,A,a0); flat.P_and=P; flat.mesh=lambda h,**kw:mesh(H,eps,a0,lr,nth)
    S=FE(H); f=lambda a,b:F0(a,b,H,eps,prof,a0,k); S.base(f); u=np.zeros((S.n,2)) if u0 is None else u0; best=None
    if verbose: print("  start",S.report(u))
    for p,mix,n in sched:
        for i in range(0,n,10):
            u=S.arap(u,10,p,mix); st=S.report(u)
            if st['flips']==0 and (best is None or st['slope']<best[0]): best=(st['slope'],u.copy(),st)
    F=u if best is None else best[1]; V=S.X; T=F+f(np.maximum(V[:,0],1e-12),V[:,1]).T; return S,F,T,(best[2] if best else st),eps,prof,P
if __name__=="__main__":
    for d,A,a0 in ((10.,(3.,3.),40.),(10.,(20.,20.),40.),(4.,(2.,2.),40.)):
        H=[(1.,-d/2),(1.,d/2)]; S,u,T,st,eps,prof,P=build(H,A,a0); print(d,A,a0,"throats",[p[2] for p in prof],"tri",len(S.T),{k:np.round(v,3) for k,v in st.items()},flush=True); pickle.dump((H,A,a0,S.X,S.T,u,T,st),open(f"closed_{d}_{A[0]}.pkl","wb"))
