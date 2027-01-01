import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as sla
from flat import Flat,P_and,q_metric
from f0 import guess
class FE(Flat):
    def base(S,f):                                    # exact Jacobian of a smooth map f(rho,z)->(W,Z) at centroids, in q-orthonormal frame
        rho=np.sqrt(S.cs); z=S.cz; h=1e-5*np.min([np.hypot(rho,z-a) for m,a in S.h],0); h=np.minimum(h,.3*rho)
        A=np.stack([(np.array(f(rho+h,z))-np.array(f(rho-h,z)))/2/h/(2*rho),(np.array(f(rho,z+h))-np.array(f(rho,z-h)))/2/h],0)  # [dir s,z][comp][tri]
        A=A.transpose(2,1,0); LTi=np.linalg.inv(S.LT); S.J0=A@LTi; return S          # J[k,a]=dF_k(e_a), e_a columns of LT^{-1}
    def Jt(S,u): return S.J0+S.J(u)
    def evs(S,u,c=1.):
        J=S.Jt(u)*c; f=np.einsum('nka,nkb->nab',J,J); rr=S.r[:,:,None]*S.r[:,None,:]; M=np.linalg.solve(f+rr,np.eye(2)+rr); tr=np.trace(M,axis1=1,axis2=2); dt=np.linalg.det(M); D=np.sqrt(np.maximum(tr**2/4-dt,0)); return tr/2-D,tr/2+D,np.linalg.det(J)
    def report(S,u):
        s=np.linalg.svd(S.Jt(u))[1]; c=1/s.max(); lo,hi,dt=S.evs(u,c); t=lo+hi-2; i=t.argmax(); return dict(smin=s.min(),smax=s.max(),slope=np.sqrt(max(t.max(),0)),at=(np.sqrt(S.cs[i]),S.cz[i]),flips=int((dt<0).sum()))
    def arap(S,u,it=100,p=2.,mix=.5):
        for k in range(it):
            J=S.Jt(u); U,s,V=np.linalg.svd(J); D=np.linalg.det(U@V); U=U.copy(); U[:,:,1]*=np.sign(D)[:,None]; Rt=U@V; s=s.copy(); s[:,1]*=np.sign(D)
            e=((s-1)**2).sum(1); w=S.area*np.ones_like(e) if p==2 else S.area**(2/p)*(e+1e-6)**(p/2-1)
            w=w/w.max()+1e-10; un=S.solve(None,w,Rt-S.J0); u=(1-mix)*u+mix*un if p>2 else un
        return u
if __name__=="__main__":
    for d in (20.,10.,5.,3.,2.,1.,.5):
        holes=[(1.,-d/2),(1.,d/2)]; S=FE(holes,Rout=25.,nth=41,lr=.08); S.base(lambda a,b:(lambda W,Z:(W,-Z))(*guess(a,b,holes,.3))); u=np.zeros((S.n,2)); a=S.report(u); u=S.arap(u,60); b=S.report(u); u=S.arap(u,60,4.); c=S.report(u); u=S.arap(u,120,8.,.3); e=S.report(u)
        print(d,len(S.T)); [print("   ",n,' '.join(f"{k} {np.round(v,3)}" for k,v in x.items()),flush=True) for n,x in zip(("start","arap","p4","p8"),(a,b,c,e))]
        np.save(f"u_{d}.npy",u)
