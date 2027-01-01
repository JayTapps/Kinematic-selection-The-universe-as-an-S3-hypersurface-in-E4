import numpy as np
from flat import q_metric,P_and
def guess(rho,z,holes,k=1.,cross=True):
    zs=[];W=z.copy()
    r=[np.hypot(rho,z-a) for m,a in holes]; bs=[m/2/rr for (m,a),rr in zip(holes,r)]; psi=1+sum(bs)
    for (m,a),rr,b in zip(holes,r,bs):
        B=psi-b; zs.append(4*rr*np.sqrt(b*B)*(B-b)); W=W+m*(z-a)/rr+m*m/4*(z-a)/rr**2
    if cross and len(holes)==2:
        (m1,a1),(m2,a2)=holes; d=abs(a1-a2)     # axial part of the S^2 projection for the pencil through p1,p2: (r1^2+r2^2-d^2)/(2 r1 r2)
        n=(r[0]**2+r[1]**2-d*d)/(2*r[0]*r[1]); S.append(n) if False else None; W=W+m1*m2/2/d*0*n
    zs=np.array(zs); m0=zs.min(0); Z=m0-np.log(np.exp(-k*(zs-m0)).sum(0))/k; return W,Z
def jac(f,rho,z,holes,e=1e-5):   # derivative in log-scaled steps
    h=e*np.min([np.hypot(rho,z-a) for m,a in holes],0); h=np.minimum(h,rho*.3); A=[(np.array(f(rho+h,z,holes))-np.array(f(rho-h,z,holes)))/2/h,(np.array(f(rho,z+h,holes))-np.array(f(rho,z-h,holes)))/2/h]; return np.array(A)   # A[dir][comp]
def eigs(f,rho,z,holes,scale=1.):
    A=jac(f,rho,z,holes); s=rho**2; P,Ps,Pz=P_and(s,z,holes); Rr=P+2*s*Ps; Rz=rho*Pz
    g=np.zeros(rho.shape+(2,2)); hh=g.copy(); hh[...,0,0]=P**2; hh[...,1,1]=P**2; rr=np.stack([Rr,Rz],-1)
    for i in range(2):
        for j in range(2): g[...,i,j]=scale**2*(A[i][0]*A[j][0]+A[i][1]*A[j][1])+rr[...,i]*rr[...,j]
    m=np.linalg.solve(g,hh); return np.sort(np.linalg.eigvals(m).real,-1)
if __name__=="__main__":
    S=[]
    th=np.linspace(.01,np.pi-.01,60)
    for d in (.5,1.,2.,4.,10.,40.,400.):
        holes=[(1.,-d/2),(1.,d/2)]
        rr=np.exp(np.linspace(np.log(.003),np.log(d/2),80)); R,T=np.meshgrid(rr,th); r2=np.exp(np.linspace(np.log(d*.5),np.log(100*max(d,1)),80)); R2,T2=np.meshgrid(r2,th)
        rho=np.r_[(R*np.sin(T)).ravel(),(R2*np.sin(T2)).ravel()]; z=np.r_[(d/2+R*np.cos(T)).ravel(),(R2*np.cos(T2)).ravel()]
        out=[]
        for k in (.1,.3,1.,3.):
            L=eigs(lambda a,b,c:guess(a,b,c,k),rho,z,holes); i=L[:,0].argmin(); j=(L.sum(1)).argmax(); out.append(f"k={k}: min {L[:,0].min():.3f} max {L[:,1].max():.2f}")
        print(d," | ".join(out))
