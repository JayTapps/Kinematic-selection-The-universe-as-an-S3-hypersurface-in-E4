import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as sla
from scipy.spatial import Delaunay
def P_and(s,z,holes):
    psi=1.;ps=0.;pz=0.
    for m,a in holes:
        r2=s+(z-a)**2; r=np.sqrt(r2); psi=psi+m/2/r; ps=ps-m/4/r**3; pz=pz-m/2*(z-a)/r**3
    return psi**2,2*psi*ps,2*psi*pz
def q_metric(s,z,holes):       # quotient of h by dR^2, R = psi^2 rho, in coordinates (s=rho^2, z)
    P,Ps,Pz=P_and(s,z,holes); return -P*Ps-s*Ps**2, -Pz*(P/2+s*Ps), P**2-s*Pz**2
def mesh(holes,Rout=60.,nth=41,lr=.075):
    pts=[]; d=abs(holes[0][1]-holes[1][1]); 
    for k,(m,a) in enumerate(holes):
        mo,ao=holes[1-k]; mu=m*(1+mo/2/d); rmin=(m/2)**2/(Rout*mu) if False else m*m/4/(Rout*max(mu,.3))
        frac=.5; r=np.exp(np.arange(np.log(rmin),np.log(d*frac),lr)); th=np.linspace(0,np.pi,nth)
        for rr in r: pts.append(np.c_[rr*np.sin(th),a+rr*np.cos(th)])
    c=np.mean([a for _,a in holes]); r=np.exp(np.arange(np.log(d*1.02),np.log(Rout*sum(m for m,_ in holes)),lr)); th=np.linspace(0,np.pi,nth)
    for rr in r: pts.append(np.c_[rr*np.sin(th),c+rr*np.cos(th)])
    # filler between
    g=np.linspace(-1.02*d,1.02*d,61); X,Z=np.meshgrid(np.linspace(0,1.02*d,31),c+g); fl=np.c_[X.ravel(),Z.ravel()]
    keep=(np.hypot(fl[:,0],fl[:,1]-c)<d*.985)
    for m,a in holes: keep&=np.hypot(fl[:,0],fl[:,1]-a)>d*.53
    pts.append(fl[keep]); X=np.unique(np.round(np.vstack(pts),12),axis=0); X[np.abs(X[:,0])<1e-9*d,0]=0
    T=Delaunay(X).simplices; ctr=X[T].mean(1)
    ok=np.ones(len(T),bool)
    for m,a in holes:
        rm=min(np.hypot(X[:,0],X[:,1]-a)); ok&=np.hypot(ctr[:,0],ctr[:,1]-a)>rm*1.0000
    A=X[T]; ar=.5*((A[:,1,0]-A[:,0,0])*(A[:,2,1]-A[:,0,1])-(A[:,2,0]-A[:,0,0])*(A[:,1,1]-A[:,0,1])); 
    per=np.max(np.linalg.norm(A-np.roll(A,1,1),axis=2),axis=1); ok&=np.abs(ar)>1e-4*per**2
    T=T[ok]; ar=ar[ok]; T[ar<0]=T[ar<0][:,[0,2,1]]; return X,T
class Flat:
    def __init__(S,holes,**k):
        S.h=holes; X,T=mesh(holes,**k); used=np.unique(T); mp=-np.ones(len(X),int); mp[used]=np.arange(len(used)); S.X=X[used]; S.T=mp[T]; S.n=len(used)
        s=S.X[:,0]**2; z=S.X[:,1]; U=np.c_[s,z]; A=U[S.T]; E=np.stack([A[:,1]-A[:,0],A[:,2]-A[:,0]],-1)   # edges in (s,z)
        cs=(S.X[S.T,0]**2).mean(1); cz=z[S.T].mean(1); a,bq,c=q_metric(cs,cz,holes); q=np.stack([np.stack([a,bq],-1),np.stack([bq,c],-1)],-2); S.q=q; S.ev=np.linalg.eigvalsh(q)
        L=np.linalg.cholesky(q); LT=np.swapaxes(L,1,2); S.LT=LT; Eo=LT@E; S.area=.5*np.abs(np.linalg.det(Eo)); Ei=np.linalg.inv(Eo)
        P,Ps,Pz=P_and(cs,cz,holes); r=np.stack([P/2/np.sqrt(cs)+np.sqrt(cs)*Ps,np.sqrt(cs)*Pz],-1); S.r=np.einsum('nij,nj->ni',np.linalg.inv(L),r)  # dR in q-orthonormal frame
        nt=len(S.T); g=np.zeros((nt,2,3)); g[:,:,1]=Ei[:,0,:]; g[:,:,2]=Ei[:,1,:]; g[:,:,0]=-Ei[:,0,:]-Ei[:,1,:]   # J_{k,a}=sum_v F_v g[a,v]
        S.g=g; rows=np.repeat(np.arange(2*nt),3); cols=np.repeat(S.T,2,axis=0).ravel(); S.G=sps.csr_matrix((g.reshape(-1),(rows,cols)),shape=(2*nt,S.n)); S.cs=cs; S.cz=cz
    def J(S,F): return (S.G@F).reshape(-1,2,2).transpose(0,2,1)            # J[k,a]
    def solve(S,F,w,Rt):
        W=sps.diags(np.repeat(w,2)); A=(S.G.T@W@S.G).tocsc()+1e-12*sps.eye(S.n,format='csc'); b=S.G.T@(W@Rt.transpose(0,2,1).reshape(-1,2)); lu=sla.splu(A); return np.c_[lu.solve(b[:,0]),lu.solve(b[:,1])]
    def slope2(S,F):
        J=S.J(F); f=np.einsum('nka,nkb->nab',J,J); rr=S.r[:,:,None]*S.r[:,None,:]; h=np.eye(2)+rr; gb=f+rr; tr=np.trace(np.linalg.solve(gb,h),axis1=1,axis2=2)-2; return tr,np.linalg.svd(J)[1]
def flamm_guess(S):
    zs=[];ws=[]
    for m,a in S.h:
        r=np.hypot(S.X[:,0],S.X[:,1]-a); b=m/2/r; psi=1+sum(mm/2/np.hypot(S.X[:,0],S.X[:,1]-aa) for mm,aa in S.h); B=psi-b; zs.append(4*r*np.sqrt(b*B)*(B-b))
    zs=np.array(zs); k=1.; Z=-np.log(np.exp(-k*(zs-zs.min(0))).sum(0))/k+zs.min(0)
    W=S.X[:,1].copy()
    for m,a in S.h:
        dz=S.X[:,1]-a; r=np.hypot(S.X[:,0],dz); W=W+m*dz/r+m*m/4*dz/r**2
    return np.c_[W,Z]
def relax(S,F,it=200,p=0,verbose=False):
    w=S.area.copy()
    for k in range(it):
        J=S.J(F); u,s,vt=np.linalg.svd(J); Rt=u@vt; neg=np.linalg.det(Rt)<0; u2=u.copy(); u2[neg,:,1]*=-1; Rt=u2@vt
        if p: e=((s-1)**2).sum(1)+1e-9; w=S.area**(1/(1+p*.0))*e**(p/2-1) if p>2 else S.area
        F=S.solve(F,w/w.max()+1e-9,Rt)
    return F
if __name__=="__main__":
    import sys
    for d in (0.5,1.,2.,4.,10.,40.):
        S=Flat([(1.,-d/2),(1.,d/2)]); F=flamm_guess(S); t0,s0=S.slope2(F); F=relax(S,F,300); t,s=S.slope2(F); c=s.max(); t2,_=S.slope2(F/c)
        print(f"d={d}: tri {len(S.T)}, min eig q {S.ev.min():.1e}; guess stretch {s0.min():.3f}..{s0.max():.3f}; ARAP stretch {s.min():.3f}..{s.max():.3f}; after scaling slope {np.sqrt(t2.max()):.3f} at ({np.sqrt(S.cs[t2.argmax()]):.2f},{S.cz[t2.argmax()]:.2f})",flush=True)
