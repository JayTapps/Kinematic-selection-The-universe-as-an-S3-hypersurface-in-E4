"""test_787 (o68d; §111.9, Theorems 111.11-111.13). Row 187 by filling the leaf in. g on S^3 with M > 0; for a function f with |df|^2 < 2f, g is the graph r = sqrt(2f) in the cone over h_f = (g - df^2/2f)/2f, with shape S = (1 - Hess f)/N, N^2 = 2f - |df|^2,
and T = M - adj S is the cone's curvature on the leaf's planes (T >= 0 iff sec h_f >= 1). E = int (1/2)[tr(S M) - det S] dV_g = (1/4) int (R - 2) dV over h_f, and E <= 2 pi^2 when sec h_f >= 1 (Xu 2609.26357 Thm 11.7;
Ge-Li-Li 2609.19851). The checks: E's two forms; where T is flat in one direction the integrand beats sqrt(det M); shrinking the filling raises E; J <= E for constant least curvature; and fillings with E > J found for lumpy leaves.
python3 -I test_787_the_leaf_filled_in.py            verifies the stored fillings on finer grids;   with "climb" it finds them again (about 15 minutes)."""
import sys,os,time
import numpy as np
def mul(a,b): a0,a1,a2,a3=a; b0,b1,b2,b3=b; return np.array([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0])
C=np.zeros((3,3,3))
for i,j,k in ((0,1,2),(1,2,0),(2,0,1)): C[i,j,k]=2; C[j,i,k]=-2                 # [V_i, V_j] = C_ijk V_k
def V(f,x,i,h=4e-3):                                                             # derivative along the frame, sixth order
    def s(t): u=np.zeros(4); u[0]=np.cos(t*h); u[1+i]=np.sin(t*h); return f(mul(x,u))
    return (45*(s(1)-s(-1))-9*(s(2)-s(-2))+(s(3)-s(-3)))/60/h
def gamma(g,x):                                                                  # G[a,b,c]: nabla_a V_b = G V_c
    G=g(x); D=np.array([V(g,x,i) for i in range(3)]); L=np.einsum('abd,dc...->abc...',C,G); low=.5*(np.einsum('abc...->abc...',D)+np.einsum('bac...->abc...',D)-np.einsum('cab...->abc...',D)+L-np.einsum('bca...->abc...',L)+np.einsum('cab...->abc...',L))
    gi=np.moveaxis(np.linalg.inv(np.moveaxis(G,-1,0)),0,-1); return np.einsum('abd...,dc...->abc...',low,gi)
def geom(g,th,x):
    G=g(x); gi=np.moveaxis(np.linalg.inv(np.moveaxis(G,-1,0)),0,-1); Ga=gamma(g,x); dG=np.array([V(lambda y:gamma(g,y),x,i) for i in range(3)])
    R=np.einsum('abcd...->abcd...',dG)-np.einsum('bacd...->abcd...',dG)+np.einsum('bce...,aed...->abcd...',Ga,Ga)-np.einsum('ace...,bed...->abcd...',Ga,Ga)-np.einsum('abe,ecd...->abcd...',C,Ga)      # R(a,b)c -> d
    Ric=np.einsum('abca...->bc...',R); Rm=np.einsum('ab...,bc...->ac...',gi,Ric); sc=np.einsum('aa...',Rm); M=.5*sc*np.eye(3)[:,:,None]-Rm
    d=np.array([V(th,x,i) for i in range(3)]); dd=np.array([V(lambda y:np.array([V(th,y,j) for j in range(3)]),x,i) for i in range(3)]); H=np.einsum('ab...,bc...->ac...',gi,dd-np.einsum('abc...,c...->ab...',Ga,d))
    det=lambda A:np.linalg.det(np.moveaxis(A,-1,0)); return np.sqrt(det(G)),M,H,1-np.einsum('a...,ab...,b...',d,gi,d),det(M),det(H),np.linalg.eigvals(np.moveaxis(M,-1,0)).real.min()
def metric(k,r2=1.,seed=None):
    if seed is None: return lambda x:np.einsum('ab,...->ab...',np.diag([1,1,r2]),1+0*x[0])
    r=np.random.default_rng(seed); A=r.normal(size=(6,4)); B=r.normal(size=(6,4,4)); B=B+B.transpose(0,2,1); ij=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    def g(x):
        G=np.zeros((3,3)+x.shape[1:]); 
        for m,(i,j) in enumerate(ij): v=k*(np.einsum('a,a...',A[m],x)+.4*np.einsum('ab,a...,b...',B[m],x,x)); G[i,j]=(i==j)*np.diag([1,1,r2])[i,i]+v; G[j,i]=G[i,j]
        return G
    return g
def pts(n,m):
    x,w=np.polynomial.legendre.leggauss(n); u=(x+1)/2; w=w/2; a=np.arange(m)*2*np.pi/m; U,P,Q=[z.ravel() for z in np.meshgrid(u,a,a,indexing='ij')]; return np.array([np.sqrt(1-U)*np.cos(P),np.sqrt(1-U)*np.sin(P),np.sqrt(U)*np.cos(Q),np.sqrt(U)*np.sin(Q)]),np.repeat(w,m*m)*2*np.pi**2/m**2*1.
def total(g,th,n=12,m=22):
    x,W=pts(n,m); dv,M,H,q2,dM,dH,lo=geom(g,th,x); q=np.sqrt(q2); t=np.einsum('ab...,ba...',M,H); return (W*dv*(q*t-dH/q)).sum(),(W*dv*abs(q*t)).sum(),(W*dv*np.sqrt(dM)).sum()/2/np.pi**2,1-q2.min(),lo
f1=lambda x:.4*(x[0]*x[2]+x[1]**2); f2=lambda x:.35*(x[0]*x[1]*x[2]+x[0]**2*x[3]+x[1]/2+.6*x[2]**2)
from scipy.optimize import linprog
import itertools
mons=lambda d:[m for k in range(1,d+1) for m in itertools.combinations_with_replacement(range(4),k)]
def basis(d):                                        # polynomials on S^3 up to degree d, dropping those that repeat by |x|^2 = 1
    B=[lambda x:1+0*x[0]]; rng=np.random.default_rng(9); y=rng.normal(size=(4,300)); y/=np.sqrt((y*y).sum(0)); A=[np.ones(300)]
    for m in mons(d):
        f=(lambda m:lambda x:np.prod([x[i] for i in m],0))(m); c=f(y)
        if np.linalg.matrix_rank(np.array(A+[c]),1e-8)>len(A): A.append(c); B.append(f)
    return B
def prep(g,B,n,m):
    x,W=pts(n,m); dv,M,H,q2,dM,dH,lo=geom(g,f1,x); G=g(x); mv=lambda A:np.moveaxis(A,-1,0); gi=np.moveaxis(np.linalg.inv(mv(G)),0,-1); Ga=gamma(g,x); Hs=[];ds=[];vs=[]
    for f in B:
        d=np.array([V(f,x,i) for i in range(3)]); dd=np.array([V(lambda y:np.array([V(f,y,j) for j in range(3)]),x,i) for i in range(3)]); Hs.append(mv(dd-np.einsum('abc...,c...->ab...',Ga,d))); ds.append(d.T); vs.append(f(x))
    L=np.linalg.cholesky(mv(G)); Li=np.linalg.inv(L); O=lambda A:np.einsum('nai,nij,nbj->nab',Li,A,Li)          # orthonormal frame
    Ml=O(np.einsum('nab,nbc->nac',mv(G),mv(M))); return dict(w=W*dv,M=.5*(Ml+Ml.transpose(0,2,1)),H=np.array([O(h) for h in Hs]),d=np.array([np.einsum('nai,ni->na',Li,d) for d in ds]),v=np.array(vs))
def adj(S): t=np.trace(S,axis1=1,axis2=2); S2=S@S; return S2-t[:,None,None]*S+.5*(t**2-np.trace(S2,axis1=1,axis2=2))[:,None,None]*np.eye(3)
def ev(p,c):
    f=c@p['v']; d=np.einsum('k,kna->na',c,p['d']); N=np.sqrt(np.maximum(2*f-(d*d).sum(1),1e-9)); S=(np.eye(3)-np.einsum('k,knab->nab',c,p['H']))/N[:,None,None]; T=p['M']-adj(S); E=(p['w']*.5*(np.einsum('nab,nab->n',S,p['M'])-np.linalg.det(S))).sum()/2/np.pi**2; return E,np.linalg.eigvalsh(T),np.linalg.eigvalsh(S)[:,0].min()
def solve(p,it=40,tr=.05):
    k=len(p['v']); m=np.linalg.eigvalsh(p['M']).min(); c=np.zeros(k); c[0]=.5/m*1.0001; E,T,s=ev(p,c); E0=E
    for _ in range(it):
        h=1e-6; g=np.zeros(k); D=np.zeros((k,)+T.shape)
        for j in range(k): e=np.zeros(k); e[j]=h; a=ev(p,c+e); b=ev(p,c-e); g[j]=(a[0]-b[0])/2/h; D[j]=(a[1]-b[1])/2/h
        ok=False
        while tr>1e-6 and not ok:
            r=linprog(-g,A_ub=-np.vstack([D[:,:,0].T,D[:,:,1].T]),b_ub=np.r_[T[:,0],T[:,1]],bounds=[(-tr,tr)]*k,method='highs')
            if r.status: tr/=2; continue
            for fr in (1.,.7,.4,.2):
                cn=c+fr*r.x; 
                # restore feasibility by a small constant shift (raises every eigenvalue of T)
                for sh in (0,1e-6,1e-5,1e-4,1e-3,3e-3,1e-2):
                    cs=cn.copy(); cs[0]+=sh; En,Tn,sn=ev(p,cs)
                    if Tn[:,0].min()>=0 and sn>0: break
                if Tn[:,0].min()>=0 and sn>0 and En>E+1e-10: ok=True; break
            if not ok: tr/=2
        if not ok: break
        c,E,T=cs,En,Tn; tr=min(tr*1.5,.2)
    return E0,E,c,T
def ortho(p,sizes):
    Q=np.linalg.qr((p['v']*np.sqrt(p['w'])).T)[1]; I=np.linalg.inv(Q).T*np.sign(np.diag(Q))[:,None]; return I        # new basis = I @ old (lower triangular)
def ap(p,I): r=dict(p); r['v']=I@p['v']; r['H']=np.einsum('kj,jnab->knab',I,p['H'],optimize=True); r['d']=np.einsum('kj,jna->kna',I,p['d']); return r
def cut(p,k): return {a:(b[:k] if a in('H','d','v') else b) for a,b in p.items()}
def climb(p,c,it,tr,tmax):
    E,T,s=ev(p,c); k=len(c); sc=p['v'].std(1).max()+1; 
    for n in range(it):
        h=1e-6; g=np.zeros(k); D=np.zeros((k,len(T),2)); act=T[:,0]<np.quantile(T[:,0],1)
        for j in range(k): e=np.zeros(k); e[j]=h; a=ev(p,c+e); b=ev(p,c-e); g[j]=(a[0]-b[0])/2/h; D[j]=(a[1]-b[1])[:,:2]/2/h
        ok=False
        while tr>1e-6 and not ok:
            r=linprog(-g,A_ub=-np.vstack([D[:,:,0].T,D[:,:,1].T]),b_ub=np.r_[T[:,0],T[:,1]],bounds=[(-tr,tr)]*k,method='highs')
            if r.status==0:
                for fr in (1.,.5,.25):
                    cn=c+fr*r.x
                    for sh in (0,1e-6,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2):
                        cs=cn.copy(); cs[0]+=sh; En,Tn,sn=ev(p,cs)
                        if Tn[:,0].min()>=0 and sn>0: break
                    if Tn[:,0].min()>=0 and sn>0 and En>E+1e-9: ok=True; break
            if not ok: tr/=2
        if not ok: break
        c,E,T=cs,En,Tn; tr=min(tr*1.6,tmax)
    return E,c,T

OKS=[]
def check(name,ok,info=""): OKS.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}. {info}",flush=True)

HERE=os.path.dirname(os.path.abspath(__file__)); TWO=2*np.pi**2; LEAVES=((1,.005,1.),(3,.02,1.),(4,.02,.9))
if len(sys.argv)>1 and sys.argv[1]=="climb":
    ds=(2,3,4,5,6); Bs={d:len(basis(d)) for d in ds}; B=basis(6); out={}
    for sd,k,r2 in LEAVES:
        p0=prep(metric(k,r2,sd),B,9,16); e=np.linalg.eigvalsh(p0['M']); J=(p0['w']*np.sqrt(e.prod(1))).sum()/TWO; I=ortho(p0,Bs); p=ap(p0,I); s=solve(cut(p0,Bs[3]),it=60); c=np.linalg.solve(I[:Bs[3],:Bs[3]].T,s[2]); print(f"lumpy {sd}: J {J:.6f}; start {s[1]:.6f}",flush=True)
        for d in (4,5,6): c=np.r_[c,np.zeros(Bs[d]-len(c))]; E,c,T=climb(cut(p,Bs[d]),c,22 if d<6 else 12,.03,.2); print(f"  degree {d}: E {E:.6f}, passes J: {E>=J}; share of the leaf pressed flat {np.mean(T[:,0]<.02*e.mean()):.2f}",flush=True)
        out[f"lumpy{sd}"]=c@I[:len(c)]
    np.savez("fillings_new.npz",**out); raise SystemExit
import sympy as sp
y,z=sp.symbols("y z",positive=True); check("P1 where the filling is flat, exactly",sp.simplify((y+1/y+z-z)/2-1-(sp.sqrt(y)-1/sp.sqrt(y))**2/2)==0,"with S = K~^(1/2) X K~^(1/2) the integrand is sqrt(det M) (tr X - det X)/2, T >= 0 is adj X <= 1, and T flat in one direction gives X = (y, 1/y, z): (y + 1/y)/2 >= 1")
rng=np.random.default_rng(0); lo=9
for _ in range(20000):
    B=rng.normal(size=(3,3)); S=(B@B.T)[None]; v=rng.normal(size=(3,2)); T=v@v.T*rng.exponential(); M=adj(S)[0]+T; lo=min(lo,.5*(np.trace(S[0]@M)-np.linalg.det(S[0]))/np.sqrt(np.linalg.det(M)))
check("P2 the same on 20000 random pairs",lo>=1-1e-9,f"least ratio {lo:.6f}")
g=metric(.02,1.,3); B=basis(3); p=prep(g,B,12,22); m=np.linalg.eigvalsh(p['M']).min(); bad=[0,0]
for _ in range(4):
    c=np.zeros(30); c[0]=.6/m; c[1:]=.02*rng.normal(size=29); F=lambda x,c=c:sum(a*q(x) for a,q in zip(c,B))
    def h(x): d=np.array([V(F,x,i) for i in range(3)]); f=F(x); return (g(x)-np.einsum('a...,b...->ab...',d,d)/2/f)/2/f
    x,W=pts(12,22); dv,Mh,*_=geom(h,f1,x); Eh=.5*(W*dv*(np.einsum('aa...',Mh)-1)).sum()/TWO; bad[0]=max(bad[0],abs(Eh-ev(p,c)[0]))
    ph=rng.normal(size=30); num=(ev(p,c+1e-5*ph)[0]-ev(p,c-1e-5*ph)[0])/2e-5*TWO; f=c@p['v']; d=np.einsum('k,kna->na',c,p['d']); N2=2*f-(d*d).sum(1); S=(np.eye(3)-np.einsum('k,knab->nab',c,p['H']))/np.sqrt(N2)[:,None,None]; T=p['M']-adj(S); bad[1]=max(bad[1],abs(num/(-.5*(p['w']*(ph@p['v'])*np.einsum('nab,nab->n',T,S)/N2).sum())-1))
check("P3 the filling's total, two ways",bad[0]<1e-5,f"int (1/2)[tr(S M) - det S] over the leaf = (1/4) int (R - 2) over the link, to {bad[0]:.0e} of 2 pi^2, four random fillings")
check("P4 the shrinking rule",bad[1]<1e-7,f"dE = -(1/2) int df <T, S>/N^2 dV, to {bad[1]:.0e}: pulling the filling in raises E wherever T > 0")
r2=np.linspace(.01,1.33,400); r=np.sqrt(r2); Mb=np.stack([r2,r2,4-3*r2]); l=np.sqrt(Mb.min(0)); Eb=.5*(l*Mb.sum(0)-l**3)*r; Jb=r*np.sqrt(Mb.prod(0)); check("P5 constant least curvature",(Eb>=Jb-1e-12).all() and (Eb<=1+1e-12).all(),f"stretched spheres, 400 of them: J <= E <= 2 pi^2 throughout, E - J up to {(Eb-Jb).max():.3f} of 2 pi^2")
a=1+3*rng.random((200000,3))**2; q=2*a.prod(1)/((a*a).sum(1)-1); top=a.max(1); check("P6 the bound for every convex-branch metric",(q<=2*top**3/(3*top**2-1)+1e-12).all(),"J/2pi^2 <= 2A^3/(3A^2 - 1), A^2 the ratio of largest to smallest curvature: "+", ".join(f"{A2}: {2*A2**1.5/(3*A2-1):.3f}" for A2 in (1.1,1.5,2,4)))
Z=np.load(os.path.join(HERE,"test_787_data","fillings.npz")); B6=basis(6); allok=True
for sd,k,r2_ in LEAVES:
    for n,mm in ((14,26),(20,34)):
        c=Z[f"lumpy{sd}"].copy(); p=prep(metric(k,r2_,sd),B6[:len(c)],n,mm); e=np.linalg.eigvalsh(p['M']); J=(p['w']*np.sqrt(e.prod(1))).sum()/TWO; E,T,s=ev(p,c); sh=0
        while T[:,0].min()<0: sh+=2e-5; c[0]+=2e-5; E,T,s=ev(p,c)
        allok&=(E>J and s>0 and E<1); print(f"  lumpy {sd}, {n*mm*mm} points: curvature ratio {e.max()/e.min():.2f}; J {J:.6f} < E {E:.6f} < 1 of 2 pi^2 (margin {E-J:+.1e}, constant added {sh:.1e}); T >= 0 and S >= {s:.2f} everywhere on the grid",flush=True)
check("P7 fillings for three leaves with no symmetry",allok,"each has a filling of non-negative curvature whose total passes J, so J < 2 pi^2 there")
print(f"{sum(OKS)}/{len(OKS)} checks pass"); raise SystemExit(0 if all(OKS) else 1)
