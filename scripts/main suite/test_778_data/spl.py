"""Base for two holes as a smooth (C^2) surface: leaned F0 plus cubic splines in log-distance times cosines, on three overlapping patches."""
import numpy as np, sys, pickle
from scipy.interpolate import BSpline
from lean import f0t,angles
from flat import P_and,q_metric
from smoothsurf import dense
class Spl:
    def __init__(S,H,k,tilt=1.,nk=(13,13,14),L=(10,10,10),Rout=18.,npts=(110,55),seed=1,X=None):
        S.H=H; S.f=f0t(H,k,tilt); d=H[1][1]-H[0][1]; S.d=d; S.L=L; S.nk=nk; M=H[0][0]+H[1][0]; S.kn=[]
        for i in range(3):
            if i<2: m=H[i][0]; mo=H[1-i][0]; lo,hi=np.log(m*m/4/(Rout*1.3*max(m*(1+mo/2/d),.3))),np.log(1.6*d)
            else: lo,hi=np.log(.3*d),np.log(1.3*Rout*M+d)
            x=np.linspace(lo,hi,nk[i]-2); h=x[1]-x[0]; S.kn.append(np.r_[x[0]-3*h,x[0]-2*h,x[0]-h,x,x[-1]+h,x[-1]+2*h,x[-1]+3*h])
        S.X=dense(H,Rout,*npts,seed=seed) if X is None else X; S.setup(S.X)
    def B(S,a,b):
        d=S.d; r=[np.hypot(a,b-p) for _,p in S.H]; i4=[x**-4. for x in r]; ic=(.9*d)**-4.; tot=i4[0]+i4[1]+ic; ro=np.sqrt(a*a+b*b+(.3*d)**2); out=[]
        for i in range(3):
            x=np.log(r[i] if i<2 else ro); c=(b-S.H[i][1])/r[i] if i<2 else b/ro; w=(i4[i] if i<2 else ic)/tot; t=S.kn[i]; x=np.clip(x,t[3]+1e-9,t[-4]-1e-9); D=BSpline.design_matrix(x,t,3).toarray(); T=np.polynomial.chebyshev.chebvander(c,S.L[i]); out.append((D[:,:,None]*T[:,None,:]*w[:,None,None]).reshape(len(a),-1))
        return np.hstack(out)
    def der(S,g,a,b):
        h=1e-3*np.min([np.hypot(a,b-p) for _,p in S.H],0); h=np.minimum(h,.3*a); D=lambda e:(8*(e(1)-e(-1))-(e(2)-e(-2)))
        sh=lambda v:v if v.ndim==1 else v
        r=D(lambda t:g(a+t*h/2,b)); z=D(lambda t:g(a,b+t*h/2)); return r,z,6*h
    def frame(S,X):
        a,b=X.T; s=a*a; A,Bq,C=q_metric(s,b,S.H); q=np.stack([np.stack([A,Bq],-1),np.stack([Bq,C],-1)],-2); Li=np.linalg.inv(np.linalg.cholesky(q)); P,Ps,Pz=P_and(s,b,S.H); r=np.einsum('nij,nj->ni',Li,np.stack([P/2/a+a*Ps,a*Pz],-1)); fr,fz,h=S.der(S.f,a,b); J0=np.einsum('pab,bkp->pka',Li,np.array([fr/h/2/a,fz/h])); return Li,r,J0
    def setup(S,X):
        a,b=X.T; S.Li,S.r,S.J0=S.frame(X); br,bz,h=S.der(S.B,a,b); S.G=np.einsum('pab,bpk->pak',S.Li,np.array([br/(h*2*a)[:,None],bz/h[:,None]])); S.n=S.G.shape[2]
    def Jac(S,c): return S.J0+np.einsum('pak,kc->pca',S.G,c)
    @staticmethod
    def meas(J,r):
        sm=np.linalg.svd(J,compute_uv=False).max(); G=J/sm; g=np.einsum('nka,nkb->nab',G,G); rr=r[:,:,None]*r[:,None,:]; t=np.trace(np.linalg.solve(g+rr,np.eye(2)+rr),axis1=1,axis2=2)-2; return sm,np.sqrt(t.max()),int(t.argmax()),bool((np.linalg.det(J)>0).all())
    def step(S,c,p,mix,reg=1e-8):
        J=S.Jac(c); U,s,V=np.linalg.svd(J); D=np.sign(np.linalg.det(U@V)); U=U.copy(); U[:,:,1]*=D[:,None]; R=U@V; s=s.copy(); s[:,1]*=D; e=((s-1)**2).sum(1); w=np.sqrt((e/e.max()+1e-3)**(p/2-1)) if p>2 else np.ones(len(e)); A=(S.G*w[:,None,None]).reshape(-1,S.n); T=((R-S.J0)*w[:,None,None]).transpose(0,2,1).reshape(-1,2); N=A.T@A; N[np.diag_indices(S.n)]+=reg*np.trace(N)/S.n; return (1-mix)*c+mix*np.linalg.solve(N,A.T@T)
    def fit(S,c=None,sched=((2,1.,25),(4,.6,30),(8,.35,50),(14,.2,60)),reg=1e-8):
        c=np.zeros((S.n,2)) if c is None else c; best=(9e9,c)
        for p,mix,n in sched:
            for i in range(n):
                c=S.step(c,p,mix,reg)
                if i%5==4: m=S.meas(S.Jac(c),S.r); best=(m[1],c.copy()) if m[3] and m[1]<best[0] else best
        return best[1]
    def test(S,c,X):
        a,b=X.T; Li,r,J0=S.frame(X); br,bz,h=S.der(S.B,a,b); G=np.einsum('pab,bpk->pak',Li,np.array([br/(h*2*a)[:,None],bz/h[:,None]])); J=J0+np.einsum('pak,kc->pca',G,c); m=S.meas(J,r); return dict(stretch=m[0],slope=m[1],at=np.round(X[m[2]],3),orient=m[3],n=len(X))
if __name__=="__main__":
    import time
    for q,d in ((1.,1.53),(1.,.5),(1.,5.),(.2,1.53)):
        t=time.time(); H=[(1.,-d/2),(q,d/2)]; S=Spl(H,.3/np.sqrt(q)); c=S.fit(); m=S.meas(S.Jac(c),S.r); r=S.test(c,dense(H,18.,130,60,seed=99)); print(f"q={q} d={d}: {S.n} functions, fit {len(S.X)} points slope {m[1]:.3f}; {r['n']} new points: stretch {r['stretch']:.3f} slope {r['slope']:.3f} at {r['at']} orient {r['orient']}  ({time.time()-t:.0f}s)",flush=True)
