"""Bowen-York data for two holes solved in spherical harmonics about each hole (polar axis = the line through both)."""
import numpy as np
from scipy.special import sph_harm_y
from scipy.interpolate import CubicSpline
pi=np.pi
class TwoCentre:
    def __init__(S,m,b,P,Sp,lmax=12,nr=200,rmin=2e-3,rmax=3e3):
        S.m=m;S.c=[np.array([0,0,-b]),np.array([0,0,b])];S.P=P;S.Sp=Sp;S.l=lmax; S.x=np.linspace(np.log(rmin),np.log(rmax),nr); S.r=np.exp(S.x); nt=lmax+6; mu,w=np.polynomial.legendre.leggauss(nt); nph=2*lmax+8; ph=np.arange(nph)*2*pi/nph; S.th=np.arccos(mu)
        T,F=np.meshgrid(S.th,ph,indexing='ij'); S.Om=np.stack([np.sin(T)*np.cos(F),np.sin(T)*np.sin(F),np.cos(T)],-1).reshape(-1,3); S.w=np.repeat(w,nph)*2*pi/nph; S.lm=[(l,k) for l in range(lmax+1) for k in range(l+1)]; S.Y=np.array([sph_harm_y(l,k,T.ravel(),F.ravel()) for l,k in S.lm])
        S.f=[[CubicSpline(S.x,np.zeros((nr,len(S.lm)),complex)) for _ in (0,)][0] for _ in range(2)]; S.solve()
    def al(S,X): return sum(mi/2/np.linalg.norm(X-c,axis=-1) for mi,c in zip(S.m,S.c))
    def A2(S,X):
        A=np.zeros(X.shape[:-1]+(3,3)); I=np.eye(3)
        for c,P,s in zip(S.c,S.P,S.Sp):
            d=X-c;r=np.linalg.norm(d,axis=-1);n=d/r[...,None];Pn=n@P;A+=(1.5/r**2)[...,None,None]*(P[:,None]*n[...,None,:]+n[...,:,None]*P[None,:]-(I-n[...,:,None]*n[...,None,:])*Pn[...,None,None]);t=np.cross(np.broadcast_to(s,n.shape),n);A+=(3/r**3)[...,None,None]*(t[...,:,None]*n[...,None,:]+n[...,:,None]*t[...,None,:])
        return (A**2).sum((-1,-2))
    def one(S,i,X,m0=False):
        d=X-S.c[i]; r=np.maximum(np.linalg.norm(d,axis=-1),S.r[0]); ct=np.clip(d[...,2]/r,-1,1); th=np.arccos(ct); ph=np.arctan2(d[...,1],d[...,0]); lr=np.minimum(np.log(r),S.x[-1]); C=S.f[i](lr); out=np.zeros(r.shape)
        for j,(l,k) in enumerate(S.lm):
            if m0 and k: continue
            out+= (1 if k==0 else 2)*(C[...,j]*sph_harm_y(l,k,th,ph)).real
        return out*np.where(np.log(r)>S.x[-1],np.exp(S.x[-1])/r,1)
    def v(S,X,m0=False): return S.one(0,X,m0)+S.one(1,X,m0)
    def solve(S):
        G=[S.c[i]+S.r[:,None,None]*S.Om[None] for i in range(2)]; A=[S.A2(g) for g in G]; al=[S.al(g) for g in G]; W=[]
        for i in range(2): ri=S.r[:,None]; rj=np.linalg.norm(G[i]-S.c[1-i],axis=-1); W.append(rj**4/(rj**4+ri**4))
        old=0; cache={}
        for i in range(2):
            for j in range(2):
                d=G[j]-S.c[i]; r=np.maximum(np.linalg.norm(d,axis=-1),S.r[0]); th=np.arccos(np.clip(d[...,2]/r,-1,1)); ph=np.arctan2(d[...,1],d[...,0]); cache[i,j]=(np.minimum(np.log(r),S.x[-1]),np.array([(1 if k==0 else 2)*sph_harm_y(l,k,th,ph) for l,k in S.lm]),np.where(np.log(r)>S.x[-1],S.r[-1]/r,1))
        ev=lambda i,j:np.einsum('...k,k...->...',S.f[i](cache[i,j][0]),cache[i,j][1]).real*cache[i,j][2]
        for it in range(40):
            v=[ev(0,j)+ev(1,j) for j in range(2)]; mono=0; new=[]
            for i in range(2):
                s=A[i]/8*(1+al[i]+v[i])**-7*W[i]; slm=(s*S.w)@np.conj(S.Y).T; F=np.zeros_like(slm)
                for j,(l,k) in enumerate(S.lm):
                    a=CubicSpline(S.x,slm[:,j]*S.r**(l+3)).antiderivative(); bb=CubicSpline(S.x,slm[:,j]*S.r**(2-l)).antiderivative(); F[:,j]=(S.r**(-l-1)*(a(S.x)-a(S.x[0]))+S.r**l*(bb(S.x[-1])-bb(S.x)))/(2*l+1)
                    if l==0: mono+=(a(S.x[-1])-a(S.x[0])).real*np.sqrt(4*pi)/4/pi
                new.append(CubicSpline(S.x,F))
            S.f=new; S.mono=mono; S.err=abs(mono-old); old=mono
            if S.err<1e-9: break
        S.M=sum(S.m)+2*mono
if __name__=="__main__":
    z=lambda *a:np.array(a,float); rng=np.random.default_rng(0)
    for name,m,b,P,S1,S2 in (("QC-0",.453,1.1686,.3332,z(0,0,0),z(0,0,0)),("R1",.483,3.257,.1330,z(0,0,0),z(0,0,0)),("one hole, spin only",.35,3.257,0.,z(.1,0,.1),z(0,0,0)),("fast spins",.33,3.257,.133,z(0,.15,0),z(0,.15,0))):
        T=TwoCentre((m,m),b,[z(P,0,0),z(-P,0,0)],[S1,S2]); X=rng.normal(size=(300,3))*2+z(0,0,b)*rng.choice([-1,1],300)[:,None]; h=.02*np.minimum(np.linalg.norm(X-T.c[0],axis=1),np.linalg.norm(X-T.c[1],axis=1))[:,None]; E=np.eye(3); lap=sum(T.v(X+h*e)+T.v(X-h*e)-2*T.v(X) for e in E)/h[:,0]**2; src=T.A2(X)/8*(1+T.al(X)+T.v(X))**-7.
        pun=[T.v(c[None]+1e-2)[0] for c in T.c]; Mi=[m*(1+pun[i]+m/4/b) for i in (0,1)]
        print(f"{name}: M {T.M:.4f}, v at the holes {np.round(pun,4)}, mass of each far side {np.round(Mi,4)}, v>0 {T.v(X).min()>0}, equation to {np.abs(lap+src).max()/src.max():.1e}",flush=True)
