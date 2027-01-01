import numpy as np, sys, pickle
from fe import FE
from f0 import guess
def angles(H,tilt=1.):
    (m1,p1),(m2,p2)=H; d=p2-p1; x=m1*m2/2/d; M0,M1,M2=m1+m2,m1+x,m2+x; a1=np.arccos((M0**2+M1**2-M2**2)/2/M0/M1); a2=np.arccos((M0**2+M2**2-M1**2)/2/M0/M2); return tilt*a1,tilt*a2
def f0t(H,k,tilt):
    al=angles(H,tilt); d=H[1][1]-H[0][1]; C=[]
    for i,(m,p) in enumerate(H):
        B=1+H[1-i][0]/2/d; rt=m/2/B; e=1e-9; c=np.array(guess(np.array([rt]),np.array([p]),H,k))[:,0]; C.append(np.array([c[0],-c[1]]))
    def f(a,b):
        W,Z=guess(a,b,H,k); F=np.array([W,-Z]); r=[np.hypot(a,b-p) for m,p in H]; bs=[m/2/x for (m,p),x in zip(H,r)]; psi=1+sum(bs); out=F.copy()
        for i in range(2):
            w=(bs[i]/psi)**2*2/(1+(bs[i]/psi)**2)          # 0 in our sheet, 1 deep in room i
            an=(1 if i==0 else -1)*al[i]*w; D=F-C[i][:,None]; c,s=np.cos(an),np.sin(an); out=out+np.array([c*D[0]-s*D[1]-D[0],s*D[0]+c*D[1]-D[1]])
        return out
    return f
def run(q,d,tilt,Rout=20.,lr=.09,nth=37,sched=((2,1,60),(4.,.5,80),(8.,.3,100),(16.,.15,200)),sgn=1):
    H=[(1.,-d/2),(q,d/2)]; k=.3/np.sqrt(q); S=FE(H,Rout=Rout,nth=nth,lr=lr); f=f0t(H,k,tilt*sgn); S.base(f); u=np.zeros((S.n,2)); best=None; l2=None
    for p,mix,n in sched:
        for i in range(0,n,10):
            u=S.arap(u,10,p,mix); st=S.report(u)
            if st['flips']==0 and (best is None or st['slope']<best[0]): best=(st['slope'],u.copy(),st)
        if p==2: s=np.linalg.svd(S.Jt(u))[1]; l2=float((S.area*((s-1)**2).sum(1)).sum())
    return S,(best or (st['slope'],u,st)),l2,f,H
if __name__=="__main__":
    for q,d in ((1.,3.),(1.,1.53),(1.,.5)):
        for t in (0.,.5,1.,1.3):
            S,b,l2,f,H=run(q,d,t); st=b[2]; print(f"q={q} d={d} start tilt x{t}: rms misfit energy {l2:.3f}; stretch {st['smin']:.3f}..{st['smax']:.3f} slope {st['slope']:.3f} flips {st['flips']}",flush=True)
