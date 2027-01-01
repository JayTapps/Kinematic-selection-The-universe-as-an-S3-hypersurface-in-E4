import numpy as np, sys, pickle
exec(open('closed.py').read().split('\nif __name__')[0])
from lean import angles
from scipy.spatial import cKDTree
F0_up=F0
def F0(rho,z,H,eps,prof,a0,k):
    W,Z=F0_up(rho,z,H,eps,prof,a0,k); al=angles(H,1.); be=(1+(rho**2+z**2)/4/a0**2)**-.5; bs=[m/2/np.sqrt(rho**2+(z-p)**2+e*e) for (m,p),e in zip(H,eps)]; psi=be+sum(bs); out=np.array([W,Z])
    for i,(m,p) in enumerate(H):
        x=bs[i]/psi; w=2*x*x/(1+x*x); an=(1 if i==0 else -1)*al[i]*w; d=abs(H[1][1]-H[0][1]); mo=H[1-i][0]; cw=p+np.sign(p)*0+(mo*np.sign(p-H[1-i][1])); D=np.array([W-cw,Z]); c,s=np.cos(an),np.sin(an); out=out+np.array([c*D[0]-s*D[1]-D[0],s*D[0]+c*D[1]-D[1]])
    return out
def selfcut(S,T,P):
    """does the surface (R,W,Z) meet itself? triangle against triangle, edges through faces"""
    V=S.X; R=P(V[:,0]**2,V[:,1])[0]*V[:,0]; Y=np.c_[R,T]; A=Y[S.T]; c=A.mean(1); rad=np.linalg.norm(A-c[:,None],axis=2).max(1); tr=cKDTree(c); hits=0; order=np.argsort(rad); 
    nb=tr.query_ball_point(c,2*np.minimum(rad*1.02,rad.max())+0); gap=np.inf
    I=[];J=[]
    for i,l in enumerate(nb):
        l=np.array(l); l=l[(rad[l]<=rad[i])&(l!=i)]; l=l[~np.isin(S.T[l],S.T[i]).any(1)]; I.append(np.full(len(l),i));J.append(l)
    I=np.concatenate(I);J=np.concatenate(J)
    def seg(p,q,t):                                           # segment p-q through triangle t
        e1=t[:,1]-t[:,0];e2=t[:,2]-t[:,0];D=q-p;h=np.cross(D,e2);a=(e1*h).sum(1);a=np.where(np.abs(a)<1e-300,1e-300,a);s=p-t[:,0];u=(s*h).sum(1)/a;qv=np.cross(s,e1);v=(D*qv).sum(1)/a;tt=(e2*qv).sum(1)/a;return (u>1e-9)&(v>1e-9)&(u+v<1-1e-9)&(tt>1e-9)&(tt<1-1e-9)
    hit=np.zeros(len(I),bool)
    for a,b in ((0,1),(1,2),(2,0)): hit|=seg(A[I][:,a],A[I][:,b],A[J]); hit|=seg(A[J][:,a],A[J][:,b],A[I])
    return int(hit.sum()),len(I)
def ring(S,T,H,eps,P,a0):                                     # how round each closing cap is: ring at the edge of the grid against a round cap of the room's own radius
    out=[]
    for i,p in [(0,H[0][1]),(1,H[1][1]),(None,0.)]:
        r=np.hypot(S.X[:,0],S.X[:,1]-p); lim=r.min() if i is not None else r.max(); j=np.abs(r-lim)<1e-9*lim; R=P(S.X[j,0]**2,S.X[j,1])[0]*S.X[j,0]; Q=T[j]; c=np.linalg.lstsq(np.c_[np.ones(j.sum()),np.cos(np.arctan2(S.X[j,0],S.X[j,1]-p))],Q,rcond=None); fit=np.c_[np.ones(j.sum()),np.cos(np.arctan2(S.X[j,0],S.X[j,1]-p))]@c[0]; out.append(np.abs(Q-fit).max()/R.max())
    return out
if __name__=="__main__":
    for d,A,a0 in ((10.,(3.,3.),40.),(4.,(2.,2.),40.),(1.53,(1.6,1.6),40.),(3.,(2.,2.),40.)):
        H=[(1.,-d/2),(1.,d/2)] if d!=3. else [(1.,-1.5),(.5,1.5)]; A=A if d!=3. else (2.,1.); S,u,T,st,eps,prof,P=build(H,A,a0,verbose=False,sched=((2,1,60),(4.,.5,60),(8.,.3,80),(16.,.15,120))); print("masses",H[0][0],H[1][0],"d",d,"rooms",A,a0,"throats",[p[2] for p in prof],"tri",len(S.T),{k:np.round(v,3) for k,v in st.items()},"cuts itself (hits, pairs tested):",selfcut(S,T,P),"cap rings off round by",np.round(ring(S,T,H,eps,P,a0),4),flush=True); pickle.dump((H,A,a0,S.X,S.T,u,T,st,eps),open(f"closed2_{d}.pkl","wb"))
