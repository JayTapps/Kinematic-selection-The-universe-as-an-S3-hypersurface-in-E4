import numpy as np, flat, pickle
from twocentre import TwoCentre
exec(open('lean.py').read().split('if __name__')[0])
P_old=flat.P_and; TC=None; U=1.
def vb(rho,zz): return TC.v(np.stack([rho*U,0*rho,zz*U],-1),m0=True)
def P_ex(s,zz,H):
    P,Ps,Pz=P_old(s,zz,H); psi=np.sqrt(P); ps=Ps/2/psi; pz=Pz/2/psi; rho=np.sqrt(s); h=1e-3*np.min([np.hypot(rho,zz-p) for _,p in H],0); h=np.minimum(h,.3*rho)
    v=vb(rho,zz); return (psi+v)**2,2*(psi+v)*(ps+(vb(rho+h,zz)-vb(rho-h,zz))/2/h/2/rho),2*(psi+v)*(pz+(vb(rho,zz+h)-vb(rho,zz-h))/2/h)
flat.P_and=P_ex
def guess(rho,zz,holes,k=1.,cross=True):
    r=[np.hypot(rho,zz-a) for m,a in holes]; bs=[m/2/x for (m,a),x in zip(holes,r)]; e=vb(rho,zz); psi=1+sum(bs)+e; W=zz*(1+2*e); zs=[]
    for (m,a),x,b in zip(holes,r,bs): B=psi-b; zs.append(4*x*np.sqrt(b*B)*(B-b)); W=W+m*(1+e)*(zz-a)/x+m*m/4*(zz-a)/x**2
    zs=np.array(zs); m0=zs.min(0); return W,m0-np.log(np.exp(-k*(zs-m0)).sum(0))/k
def angles(H,tilt=1.):
    (m1,p1),(m2,p2)=H; d=p2-p1; a=np.array([1e-2]); M1=m1*(1+m2/2/d+vb(a,a*0+p1)[0]); M2=m2*(1+m1/2/d+vb(a,a*0+p2)[0]); M0=m1+m2+2*TC.mono/U; f=lambda a,b,c:np.arccos(np.clip((a*a+b*b-c*c)/2/a/b,-1,1)); a1,a2=f(M0,M1,M2),f(M0,M2,M1); return tilt*a1,tilt*a2
if __name__=="__main__":
    z=lambda *a:np.array(a,float)
    for name,m,b,P,S1,S2 in (("three orbits out, no spin",.483,3.257,.133,z(0,0,0),z(0,0,0)),("one orbit before merger, no spin",.453,1.1686,.3332,z(0,0,0),z(0,0,0)),("three orbits out, both spins 0.7 along the orbit's axis",.33,3.257,.133,z(0,.15,0),z(0,.15,0)),("three orbits out, spins 0.7 tilted",.33,3.257,.133,z(.1,0,.11),z(0,.1,-.11)),("one orbit before merger, both spins 0.7",.33,1.1686,.3332,z(0,.15,0),z(0,.15,0))):
        TC=TwoCentre((m,m),b,[z(P,0,0),z(-P,0,0)],[S1,S2],lmax=10,nr=160); U=m; H0=(1.,1.)
        S,bst,l2,f,H=run(1.,2*b/m,1.,sched=((2,1,60),(4.,.5,60),(8.,.3,80),(16.,.15,120))); u=bst[1]; s=np.linalg.svd(S.Jt(u))[1]; lo,hi,_=S.evs(u,1/s.max()); s2=lo+hi-2; rho=np.sqrt(S.cs)*m; zc=S.cz*m; pb=1+TC.al(np.stack([rho,0*rho,zc],-1))+vb(S.X[:0,0],S.X[:0,1]).sum()+TC.v(np.stack([rho,0*rho,zc],-1),m0=True); hi_=np.zeros(len(rho)); lo_=hi_+9
        for t in np.linspace(0,2*np.pi,16,endpoint=False): X=np.stack([rho*np.cos(t),rho*np.sin(t),zc],-1); fc=((1+TC.al(X)+TC.v(X))/pb)**4; hi_=np.maximum(hi_,fc); lo_=np.minimum(lo_,fc)
        tot=hi_/lo_.min()*(s2+3)-3; i=tot.argmax(); print(f"{name}: M {TC.M:.3f}, far-side masses {np.round([m*(1+m/4/b+TC.v(c[None]+1e-2)[0]) for c in TC.c],3)}, lean {np.degrees(sum(angles(H))):.1f} deg; averaged leaf's slope {np.sqrt(s2.max()):.3f}; full slope {np.sqrt(tot.max()):.3f} at ({rho[i]:.2f},{zc[i]:.2f}); flips {bst[2]['flips']}; uneven part {lo_.min():.3f}..{hi_.max():.3f}",flush=True)
