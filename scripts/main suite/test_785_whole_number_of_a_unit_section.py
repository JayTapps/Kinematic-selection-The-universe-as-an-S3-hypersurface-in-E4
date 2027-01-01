"""test_785 (o68b; §111.9). One identity for every metric on S^3: a unit section s = (V, q) of T + R has  int det(Ds, s) + (1/2)[ q tr(M DV) - M(V, dq) ] dV = 2 pi^2 n,  n its degree (Chern's transgression).
For V = grad(th) it reads  int det(Hess th)/q + q tr(M Hess th) dV = 2 pi^2 n. Checked in the group's own frame on metrics with no symmetry."""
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

OKS=[]
def check(name,ok,info=""): OKS.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}. {info}",flush=True)

f3=lambda x:.5*x[0]*x[1]*x[2]+.3*x[3]**2*x[0]+.2*x[1]; f4=lambda x:.3*x[0]+.25*x[1]**2+.2*x[2]*x[3]*x[0]
def parts(g,th,n=12,m=22): x,W=pts(n,m); dv,M,H,q2,dM,dH,lo=geom(g,th,x); q=np.sqrt(q2); t=np.einsum('ab...,ba...',M,H); return (W*dv*q*t).sum(),(W*dv*dH/q).sum(),lo,1-q2.min()
METS=(("round",metric(0)),("stretched",metric(0,.8)),("lumpy A",metric(.02,1.,1)),("lumpy B",metric(.03,.9,2)),("lumpy C",metric(.03,1.,3)),("lumpy D, mixed signs",metric(.05,1.,3)))
bad=0; big=0
for nm,g in METS:
    for fn,th in (("f1",f1),("f2",f2),("f3",f3),("f4",f4)): a,b,lo,gr=parts(g,th); bad=max(bad,abs(a+b)); big=max(big,abs(a)); print(f"  {nm}, {fn}: int q tr(M Hess) = {a:+.6f}, int det(Hess)/q = {b:+.6f}; max |grad|^2 {gr:.2f}; least curvature {lo:.2f}",flush=True)
check("P1 whole number zero",bad<2e-6 and big>.03,f"24 pairs: the two integrals cancel to {bad:.0e} though each reaches {big:.3f}")

def Phi(g,sec,n=12,m=22):                              # V given in a g-orthonormal frame (inverse Cholesky factor)
    x,W=pts(n,m); dv,M,*_ ,lo=geom(g,f1,x); Ga=gamma(g,x); mv=lambda A:np.moveaxis(A,-1,0)
    ch=lambda G:np.moveaxis(np.linalg.inv(np.linalg.cholesky(mv(G))).transpose(0,2,1),0,-1); Vv=lambda y:np.einsum('ab...,b...->a...',ch(g(y)),sec(y)[:3]); v=Vv(x)
    DV=np.array([V(Vv,x,i) for i in range(3)])+np.einsum('abc...,b...->ac...',Ga,v); dq=np.array([V(lambda y:sec(y)[3],x,i) for i in range(3)])
    A=np.zeros((4,4,x.shape[1])); A[:3,:3]=DV; A[:3,3]=dq; A[3,:3]=v; A[3,3]=sec(x)[3]; t=np.einsum('ac...,ac...->...',DV,M); Mv=np.einsum('ab...,b...->a...',M,v)
    return (W*dv*np.linalg.det(mv(A))).sum(),(W*dv*.5*(sec(x)[3]*t-np.einsum('a...,a...',Mv,dq))).sum(),lo
rot=lambda x:np.array([x[1],x[2],x[3],x[0]])
def rot2(x): y=np.array([x[1]+.3*x[0]*x[2],x[2]-.2*x[3]**2,x[3]+.2*x[1]*x[0],x[0]+.25*x[1]*x[2]]); return y/np.sqrt((y*y).sum(0))
bad=0; sp_=[]
for nm,g in METS:
    for sn,s in (("s1",rot),("s2",rot2)): a,b,lo=Phi(g,s); bad=max(bad,abs(abs(a+b)/2/np.pi**2-1)); sp_.append(abs(a/(a+b))); print(f"  {nm}, {sn}: {a/2/np.pi**2:+.6f} {b/2/np.pi**2:+.6f}, sum {(a+b)/2/np.pi**2:+.7f} of 2 pi^2",flush=True)
check("P2 whole number one",bad<2e-6 and max(sp_)-min(sp_)>.02,f"12 pairs: the sum is 2 pi^2 to {bad:.0e}, while the split between the parts moves from {min(sp_):.3f} to {max(sp_):.3f}")

rng=np.random.default_rng(0); lo=9
for _ in range(20000): B=rng.normal(size=(3,3)); M_=B@B.T; B=rng.normal(size=(3,3)); A_=B@B.T; A_*=(np.sqrt(np.linalg.det(M_))/np.linalg.det(A_))**(1/3); lo=min(lo,(np.linalg.det(A_)+np.trace(M_@A_))/np.sqrt(np.linalg.det(M_))/4)
check("P3 the inequality used",lo>=1-1e-12,f"det A + tr(M A) >= 4 sqrt(det M) when det A = sqrt(det M): 20000 random pairs, least ratio {lo:.4f}")

print(f"{sum(OKS)}/{len(OKS)} checks pass"); raise SystemExit(0 if all(OKS) else 1)
