import numpy as np, flat, time
import spin2, spl
from spin2 import TwoCentre
spl.P_and=spin2.P_ex; spl.f0t=spin2.f0t
z=lambda *a:np.array(a,float)
def main():
    out=[]
    for name,m,b,P,S1,S2 in (("one orbit before merger, no spin",.453,1.1686,.3332,z(0,0,0),z(0,0,0)),("one orbit before merger, spins 0.7",.33,1.1686,.3332,z(0,.15,0),z(0,.15,0)),("three orbits out, spins 0.7 tilted",.33,3.257,.133,z(.1,0,.11),z(0,.1,-.11))):
        t=time.time(); TC=TwoCentre((m,m),b,[z(P,0,0),z(-P,0,0)],[S1,S2],lmax=10,nr=160); spin2.TC=TC; spin2.U=m; H=[(1.,-b/m),(1.,b/m)]; S=spl.Spl(H,.3,npts=(80,45)); c=S.fit(); X=spl.dense(H,18.,110,55,seed=99); a,bb=X.T; Li,rr,J0=S.frame(X); br,bz,h=S.der(S.B,a,bb); G=np.einsum('pab,bpk->pak',Li,np.array([br/(h*2*a)[:,None],bz/h[:,None]])); J=J0+np.einsum('pak,kc->pca',G,c); sm=np.linalg.svd(J,compute_uv=False).max(); g=np.einsum('nka,nkb->nab',J/sm,J/sm); R=rr[:,:,None]*rr[:,None,:]; s2=np.trace(np.linalg.solve(g+R,np.eye(2)+R),axis1=1,axis2=2)-2
        rho,zc=a*m,bb*m; X0=np.stack([rho,0*rho,zc],-1); pb=1+TC.al(X0)+TC.v(X0,m0=True); hi=np.zeros(len(a)); lo=hi+9
        for ph in np.linspace(0,2*np.pi,12,endpoint=False): Y=np.stack([rho*np.cos(ph),rho*np.sin(ph),zc],-1); f=((1+TC.al(Y)+TC.v(Y))/pb)**4; hi=np.maximum(hi,f); lo=np.minimum(lo,f)
        tot=hi/lo.min()*(s2+3)-3; print(f"{name}: M {TC.M:.3f}, far-side masses {np.round([m*(1+m/4/b+TC.v(q[None]+1e-2)[0]) for q in TC.c],3)}, lean {np.degrees(sum(spin2.angles(H))):.1f}; averaged leaf {np.sqrt(s2.max()):.3f}, with the uneven part {np.sqrt(tot.max()):.3f}, orient {(np.linalg.det(J)>0).all()} ({time.time()-t:.0f}s)",flush=True); out.append((float(np.sqrt(tot.max())),bool((np.linalg.det(J)>0).all())))
    return out
if __name__=="__main__": main()
