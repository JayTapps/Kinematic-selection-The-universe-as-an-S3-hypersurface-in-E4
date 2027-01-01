import numpy as np
from lean import f0t,angles
def flux(H,k,tilt,S=16.,n=500,T0=2e-6):
    f=f0t(H,k,tilt); p1,p2=H[0][1],H[1][1]; d=p2-p1; tot=np.zeros(3)
    def X(s,a):
        e=np.exp(s+1j*a); zeta=(p1-p2*e)/(1-e); y=np.abs(zeta.imag); WZ=f(y.ravel(),zeta.real.ravel()).reshape((2,)+y.shape); return np.array([(1+sum(m/2/np.abs(zeta-p) for m,p in H))**2*y,WZ[0],WZ[1]])
    def patch(ch,u0,u1,v0,v1,nu=n,nv=n):
        nonlocal tot
        x,wx=np.polynomial.legendre.leggauss(nu); y,wy=np.polynomial.legendre.leggauss(nv); U=(x[:,None]+1)/2*(u1-u0)+u0+0*y[None]; lo=v0(U) if callable(v0) else v0; V=(y[None]+1)/2*(v1-lo)+lo; wt=np.outer(wx*(u1-u0)/2,wy)*(v1-lo)/2; h=1e-3
        ev=lambda a,b:X(*ch(a,b)); P=ev(U,V);Pu=(ev(U+h,V)-ev(U-h,V))/2/h;Pv=(ev(U,V+h)-ev(U,V-h))/2/h;Puu=(ev(U+h,V)-2*P+ev(U-h,V))/h**2;Pvv=(ev(U,V+h)-2*P+ev(U,V-h))/h**2;Puv=(ev(U+h,V+h)-ev(U+h,V-h)-ev(U-h,V+h)+ev(U-h,V-h))/4/h**2
        N=np.cross(Pu,Pv,axis=0);J=np.sqrt((N**2).sum(0));N=N/J;E=(Pu**2).sum(0);F=(Pu*Pv).sum(0);G=(Pv**2).sum(0);L=(Puu*N).sum(0);M=(Puv*N).sum(0);Q=(Pvv*N).sum(0);D=E*G-F*F;K2=(L*Q-M*M)/D;H2=(E*Q-2*F*M+G*L)/D;R=2*(K2-N[0]/P[0]*H2); tot+=np.array([(R*N[i]*J*2*np.pi*P[0]*wt).sum()/16/np.pi for i in range(3)])
    I=lambda a,b:(a,b); e=1e-7
    patch(I,1.,S,e,np.pi-e);patch(I,-S,-1.,e,np.pi-e);patch(I,-1.,1.,lambda s:np.sqrt(np.maximum(1-s*s,0))+e,np.pi-e);patch(lambda a,b:(np.exp(a)*np.cos(b),np.exp(a)*np.sin(b)),np.log(T0),0.,e,np.pi-e)
    return tot
if __name__=="__main__":
    for q,d,t in ((1.,3.,0.),(1.,3.,1.),(1.,.8,1.),(.5,3.,0.),(.5,3.,1.)):
        H=[(1.,-d/2),(q,d/2)]; k=.3; x=q/2/d; mu=(1+x,q+x); al=angles(H,t); g=flux(H,k,t); mm=1. if q==1 else min(1,q); s=np.sign(g[2]) if t==0 else 1
        W=mu[0]*np.sin(al[0])-mu[1]*np.sin(al[1]); Z=mm-mu[0]*np.cos(al[0])-mu[1]*np.cos(al[1]); print(f"q={q} d={d} tilt {t}: integral (W,Z) = ({g[1]:.4f},{g[2]:.4f}), radial {g[0]:.2f}; ends' M N summed: |W| {abs(W):.4f}, |Z| {abs(Z):.4f}",flush=True)
