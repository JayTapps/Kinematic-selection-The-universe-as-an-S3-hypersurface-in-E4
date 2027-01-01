"""Turn a mesh solution into a C^1 surface (Clough-Tocher on the correction u, even across the axis) and measure it at points unrelated to the mesh."""
import numpy as np, pickle
from scipy.interpolate import CloughTocher2DInterpolator
from lean import f0t
from flat import P_and,q_metric
def ang(rng,n):
    u=rng.uniform(size=n); near=np.pi*rng.beta(.5,1,size=n)*.25; return np.clip(np.where(u<.5,np.arccos(rng.uniform(-1,1,n)),np.where(u<.7,rng.uniform(0,np.pi,n),np.where(u<.85,near,np.pi-near))),.004,np.pi-.004)
def dense(H,Rout=18.,nr=170,nt=61,seed=1):
    rng=np.random.default_rng(seed); d=H[1][1]-H[0][1]; out=[]; 
    for i,(m,p) in enumerate(H):
        mo=H[1-i][0]; mu=m*(1+mo/2/d); r=np.exp(rng.uniform(np.log(m*m/4/(Rout*max(mu,.3))),np.log(.7*d),nr*nt)); t=ang(rng,nr*nt); out.append(np.c_[r*np.sin(t),p+r*np.cos(t)])
    r=np.exp(rng.uniform(np.log(.05*d),np.log(Rout*(H[0][0]+H[1][0])),nr*nt)); t=ang(rng,nr*nt); out.append(np.c_[r*np.sin(t),r*np.cos(t)]); X=np.vstack(out); keep=X[:,0]>1e-9
    for i,(m,p) in enumerate(H): keep&=np.hypot(X[:,0],X[:,1]-p)>=m*m/4/(Rout*max(m*(1+H[1-i][0]/2/d),.3))        # stay out of the far end of a room, where nothing is fitted
    return X[keep]
class Surf:
    def __init__(S,H,k,tilt,V,u,scale=None):
        S.H=H; S.f=f0t(H,k,tilt); off=V[:,0]>0; S.C=CloughTocher2DInterpolator(np.r_[V,V[off]*[-1,1]],np.r_[u,u[off]],tol=1e-10,maxiter=2000); S.rim=np.array([np.hypot(V[:,0],V[:,1]-p).min() for _,p in H]); S.rmax=np.hypot(*V.T).max()
    def F(S,a,b): return S.f(a,b)+S.C(np.c_[a,b]).T
    def J(S,X):
        a,b=X.T; h=3e-4*np.min([np.hypot(a,b-p) for _,p in S.H],0); h=np.minimum(h,.3*a); return np.stack([(S.F(a+h,b)-S.F(a-h,b))/2/h/(2*a),(S.F(a,b+h)-S.F(a,b-h))/2/h],-1).transpose(1,0,2)       # dF_k/d(s,z)
def measure(sf,X):
    H=sf.H; J=sf.J(X); a=X[:,0]; s=a*a; z=X[:,1]; A,B,C=q_metric(s,z,H); q=np.stack([np.stack([A,B],-1),np.stack([B,C],-1)],-2); Li=np.linalg.inv(np.linalg.cholesky(q)); P,Ps,Pz=P_and(s,z,H); r=np.einsum('nij,nj->ni',Li,np.stack([P/2/a+a*Ps,a*Pz],-1)); Jo=J@Li.transpose(0,2,1); good=np.isfinite(Jo).all((1,2)); Jo,r,X=Jo[good],r[good],X[good]; sm=np.linalg.svd(Jo,compute_uv=False).max(); G=Jo/sm; g=np.einsum('nka,nkb->nab',G,G); rr=r[:,:,None]*r[:,None,:]; t=np.trace(np.linalg.solve(g+rr,np.eye(2)+rr),axis1=1,axis2=2)-2; i=t.argmax(); return dict(stretch=sm,slope=np.sqrt(t.max()),at=X[i],p999=np.sqrt(np.quantile(t,.999)),orient=(np.linalg.det(Jo)>0).all(),n=len(X))
if __name__=="__main__":
    for q in (1.0,.5,.2,.1):
        o=pickle.load(open(f"grid_q{q}.pkl","rb"))
        for d in (.5,.75,1.53,5.,20.): H,u,V,T,st,l2=o[d]; r=measure(Surf(H,.3/np.sqrt(q),1.,V,u),dense(H)); print(f"q={q} d={d}: centres {st['slope']:.3f} (stretch {st['smax']:.3f}); smooth surface at {r['n']} random points: stretch {r['stretch']:.3f} slope {r['slope']:.3f} (99.9% below {r['p999']:.3f}) at {np.round(r['at'],3)} orient {r['orient']}",flush=True)
