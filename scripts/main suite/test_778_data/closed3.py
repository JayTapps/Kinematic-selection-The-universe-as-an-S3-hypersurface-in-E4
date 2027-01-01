"""The closed binary leaf, smooth over the whole S^3: three rooms, two throats, leaned; self-contact tested on the smooth surface."""
import numpy as np, pickle, sys, time, flat
exec(open('closed2.py').read().split('\nif __name__')[0])          # setup, F0 (leaned), mesh, build, selfcut
import spl
from smoothsurf import Surf, ang
class C3(spl.Spl):
    def __init__(S,H,A,a0,k,nk=(22,22,22),L=(9,9,9),npts=5200,seed=1):
        S.H=H;S.A=A;S.a0=a0; S.eps,S.P,S.prof=setup(H,A,a0); flat.P_and=S.P; spl.P_and=S.P; S.f=lambda a,b:F0(a,b,H,S.eps,S.prof,a0,k); S.d=H[1][1]-H[0][1]; S.L=L; S.kn=[]; S.big=6*a0
        for i in range(3):
            lo,hi=(np.log(.3*S.eps[i]),np.log(1.6*S.d)) if i<2 else (np.log(.3*S.d),np.log(S.big)); x=np.linspace(lo,hi,nk[i]-2); h=x[1]-x[0]; S.kn.append(np.r_[x[0]-3*h,x[0]-2*h,x[0]-h,x,x[-1]+h,x[-1]+2*h,x[-1]+3*h])
        S.X=S.points(npts,seed); S.setup(S.X)
    def points(S,n,seed):
        rng=np.random.default_rng(seed); out=[]
        for i,(m,p) in enumerate(S.H):
            r=np.r_[S.eps[i]*np.tan(rng.uniform(.01,3.,n)/2),np.exp(rng.uniform(np.log(S.eps[i]),np.log(.7*S.d),2*n))]; r=r[r<.7*S.d]; t=ang(rng,len(r)); out.append(np.c_[r*np.sin(t),p+r*np.cos(t)])
        r=np.r_[2*S.a0*np.tan(rng.uniform(.01,3.13,n)/2),np.exp(rng.uniform(np.log(.05*S.d),np.log(2*S.a0),2*n))]; t=ang(rng,len(r)); out.append(np.c_[r*np.sin(t),r*np.cos(t)]); X=np.vstack(out); return X[X[:,0]>1e-9]
    def B(S,a,b):
        d=S.d; r2=[a*a+(b-p)**2 for _,p in S.H]; rc=(.9*d)**-4.; i4=[(x+1e-12)**-2. for x in r2]; tot=i4[0]+i4[1]+rc; out=[]
        for i in range(3):
            if i<2: y=np.sqrt(r2[i]+(.3*S.eps[i])**2); c=(b-S.H[i][1])/y; w=i4[i]/tot
            else: y=np.sqrt(a*a+b*b+(.3*d)**2); g=1/np.sqrt(1+(y/S.big)**2); c=b/y*g; y=y*g; w=rc/tot
            t=S.kn[i]; D=BS.design_matrix(np.clip(np.log(y),t[3]+1e-9,t[-4]-1e-9),t,3).toarray(); T=np.polynomial.chebyshev.chebvander(c,S.L[i]); out.append((D[:,:,None]*T[:,None,:]*w[:,None,None]).reshape(len(a),-1))
        return np.hstack(out)
from scipy.interpolate import BSpline as BS, CloughTocher2DInterpolator
def warm(S,V,u):
    off=V[:,0]>0; C=CloughTocher2DInterpolator(np.r_[V,V[off]*[-1,1]],np.r_[u,u[off]]); a,b=S.X.T; fF=lambda x,y:S.f(x,y)+C(np.c_[x,y]).T; h=3e-4*np.sqrt(np.min([a*a+(b-p)**2 for _,p in S.H],0)); h=np.minimum(h,.3*a); J=np.stack([(fF(a+h,b)-fF(a-h,b))/2/h/(2*a),(fF(a,b+h)-fF(a,b-h))/2/h],-1).transpose(1,0,2)@S.Li.transpose(0,2,1); bad=~np.isfinite(J).all((1,2)); J[bad]=S.J0[bad]; U,s,W=np.linalg.svd(J); D=np.sign(np.linalg.det(U@W)); U[:,:,1]*=D[:,None]; T=(U@W-S.J0).transpose(0,2,1).reshape(-1,2); ww=np.repeat(np.where(bad,1e-3,1.),2); A=S.G.reshape(-1,S.n)*ww[:,None]; N=A.T@A; N[np.diag_indices(S.n)]+=1e-8*np.trace(N)/S.n; return np.linalg.solve(N,A.T@(T*ww[:,None]))
if __name__=="__main__":
    for fn in ("closed2_1.53","closed2_3.0"):
        t=time.time(); H,A,a0,V,Tr,u,T,st,eps=pickle.load(open(fn+".pkl","rb")); S=C3(H,A,a0,.3); c=S.fit(warm(S,V,u)); m=S.meas(S.Jac(c),S.r); r=S.test(c,S.points(7000,99))
        class O: pass
        o=O(); o.X=V; o.T=Tr; Y=S.f(np.maximum(V[:,0],1e-12),V[:,1]).T+S.B(np.maximum(V[:,0],1e-12),V[:,1])@c; R=S.P(V[:,0]**2,V[:,1])[0]*V[:,0]
        print(f"masses {H[0][0]},{H[1][0]} d={S.d} rooms {A} and {a0}: {S.n} functions; fit {m[1]:.3f}; {r['n']} new points: stretch {r['stretch']:.3f} slope {r['slope']:.3f} at {r['at']} orient {r['orient']}; meets itself {selfcut(o,Y,S.P)[0]} times ({time.time()-t:.0f}s)",flush=True); pickle.dump(dict(H=H,A=A,a0=a0,k=.3,c=c,slope=r['slope'],Y=np.c_[R,Y],T=Tr,V=V),open(fn.replace('2_','3_')+".pkl","wb"))
