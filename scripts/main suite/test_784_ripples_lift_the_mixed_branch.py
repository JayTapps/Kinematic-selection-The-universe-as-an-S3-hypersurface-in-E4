"""test_784 (o68a; §111.9, Theorem 111.10). Row 187 on the mixed-sign branch: ripples make J as large as you like. Exact determinant rule, then the true curvature of S^3 after two overlapping ripples."""
import mpmath as mp, numpy as np, sympy as sp, itertools
mp.mp.dps=50
r2=mp.mpf(8)/3; r=mp.sqrt(r2)
def frame(x):                                        # left-invariant coframe in coordinates (chi, p1, p2); rows E1, E2, E3
    c,s=mp.cos(x[0]),mp.sin(x[0]); b=x[1]+x[2]; cb,sb=mp.cos(b),mp.sin(b); e1=[1,0,0]; e2=[0,s*c,-s*c]; e3=[0,r*c*c,r*s*s]
    return mp.matrix([[cb*e1[i]-sb*e2[i] for i in range(3)],[sb*e1[i]+cb*e2[i] for i in range(3)],e3])
def curvM(gf,x,h=None):                                # M = -G in an orthonormal frame, from the metric function gf(x) (3x3)
    h=h or mp.mpf(10)**-14; I=range(3); e=lambda i:[h if j==i else mp.mpf(0) for j in I]; add=lambda a,b,s=1:[p+s*q for p,q in zip(a,b)]
    g0=gf(x); gp=[gf(add(x,e(i))) for i in I]; gm=[gf(add(x,e(i),-1)) for i in I]; d1=[(gp[i]-gm[i])/(2*h) for i in I]; d2={}
    for i in I:
        d2[i,i]=(gp[i]-2*g0+gm[i])/h**2
        for j in range(i): d2[i,j]=d2[j,i]=(gf(add(add(x,e(i)),e(j)))-gf(add(add(x,e(i)),e(j),-1))-gf(add(add(x,e(i),-1),e(j)))+gf(add(add(x,e(i),-1),e(j),-1)))/(4*h*h)
    gi=g0**-1; Gl=lambda k,i,j:(d1[i][k,j]+d1[j][k,i]-d1[k][i,j])/2; G1={(k,i,j):Gl(k,i,j) for k in I for i in I for j in I}
    R=lambda i,j,k,l:(d2[j,k][i,l]+d2[i,l][j,k]-d2[i,k][j,l]-d2[j,l][i,k])/2+sum(gi[m,n]*(G1[m,j,k]*G1[n,i,l]-G1[m,i,k]*G1[n,j,l]) for m in I for n in I)
    L=np.linalg.cholesky(np.array(g0.tolist(),float)); Li=np.linalg.inv(L)       # frame vectors: rows of Li
    Rm=np.zeros((3,3,3,3))
    for i,j in itertools.combinations(I,2):
        for k,l in itertools.combinations(I,2): v=float(R(i,j,k,l)); Rm[i,j,k,l]=Rm[j,i,l,k]=v; Rm[j,i,k,l]=Rm[i,j,l,k]=-v
    for i,j in itertools.combinations(I,2):
        for k,l in itertools.combinations(I,2): Rm[k,l,i,j]=Rm[i,j,k,l]; Rm[l,k,j,i]=Rm[i,j,k,l]; Rm[l,k,i,j]=Rm[k,l,j,i]=-Rm[i,j,k,l]
    Rf=np.einsum('ai,bj,ck,dl,ijkl',Li,Li,Li,Li,Rm); ric=np.einsum('abcb->ac',Rf); return .5*np.trace(ric)*np.eye(3)-ric,Li
def unit(v): n=mp.sqrt(sum(a*a for a in v)); return [a/n for a in v]
def cross(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def step(gf,Mlead,theta,xi,N,amp):
    """one corrugation along theta (xi = d theta in the frame). Mlead(x): the current M in the frame, to leading order. amp(x): wanted drop of the Schur determinant.
    returns the new metric and its leading M"""
    def data(x):
        M=Mlead(x); u=xi(x); n2=sum(a*a for a in u); uh=unit(u); f=unit([(1 if i==0 else 0)-uh[0]*uh[i] for i in range(3)]); k=cross(uh,f); q=lambda a,b:sum(a[i]*M[i,j]*b[j] for i in range(3) for j in range(3))
        a=q(uh,uh); p=q(f,f)-q(f,uh)**2/a; y=q(f,k)-q(f,uh)*q(k,uh)/a; Z=amp(x)/p; U=mp.sqrt(2*p*Z); return n2,f,k,p,y,Z,U
    def S(x,A,B):                                        # A, B: the two harmonics' factors; block entries (fk, kk)
        n2,f,k,p,y,Z,U=data(x); fk=U*A; kk=2*y/p*U*A+Z*B; return n2,f,k,fk,kk
    def gnew(x):
        ph=N*theta(x); n2,f,k,fk,kk=S(x,-mp.cos(ph)/N**2,-mp.cos(2*ph)/(4*N**2)); c=mp.mpf(-2)/n2         # q'' = c adj(S): adj swaps, q_ff = c S_kk, q_fk = -c S_fk
        Q=mp.matrix(3,3)
        for i in range(3):
            for j in range(3): Q[i,j]=c*(kk*f[i]*f[j]-fk*(f[i]*k[j]+f[j]*k[i]))
        F=frame(x); return gf(x)+F.T*Q*F
    def Mnew(x):
        ph=N*theta(x); n2,f,k,fk,kk=S(x,mp.cos(ph),mp.cos(2*ph)); M=Mlead(x); T=mp.matrix(3,3)
        for i in range(3):
            for j in range(3): T[i,j]=M[i,j]+fk*(f[i]*k[j]+f[j]*k[i])+kk*k[i]*k[j]
        return T
    return gnew,Mnew
g0=lambda x:(lambda F:F.T*F)(frame(x)); M0=lambda x:mp.diag([r2,r2,4-3*r2])
xi1=lambda x:(lambda t,b:[-t*mp.sin(b),t*mp.cos(b),1/r])(mp.tan(x[0]),x[1]+x[2])                    # d p1 = E3/r + tan(chi) e2

OKS=[]
def check(name,ok,info=""): OKS.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}. {info}",flush=True)

p,y,c_,Z,ph=sp.symbols("p y c Z phi",positive=True); U=sp.sqrt(2*p*Z); P=sp.Matrix([[p,y],[y,c_]]); S=sp.Matrix([[0,U*sp.cos(ph)],[U*sp.cos(ph),2*y/p*U*sp.cos(ph)+Z*sp.cos(2*ph)]])
check("P1 the determinant rule",sp.simplify(sp.expand_trig(sp.expand((P+S).det()-P.det()+p*Z)))==0 and all(sp.integrate(q,(ph,0,2*sp.pi))==0 for q in S),"one ripple of zero average lowers the 2 x 2 determinant by exactly pZ at every phase, so det M rises by |M(u,u)| p Z")
x=[mp.mpf('.3'),mp.mpf('.7'),mp.mpf('1.1')]; ev=np.linalg.eigvalsh(curvM(g0,x)[0]); check("P2 the start",np.abs(ev-np.array([float(4-3*r2),float(r2),float(r2)])).max()<1e-9,f"Berger sphere with r^2 = 8/3: M = {np.round(ev,4)}, det M = {np.prod(ev):.3f} < 0, and M(e3,e3) = -4")
L=mp.mpf(100)+r2**2*(3*r2-4)                                   # target det M = 100, from r2^2 (4 - 3 r2) < 0
quadf=lambda M,a,b:sum(a[i]*M[i,j]*b[j] for i in range(3) for j in range(3))
w=lambda x:mp.pi/2*(x[0]-mp.mpf('.05'))/mp.mpf('.35'); de=mp.mpf('.15'); I1=mp.mpc(0,1)
th2=lambda x:mp.arg(mp.cos(de)*mp.cos(x[0])*mp.exp(I1*x[1])+mp.sin(de)*mp.sin(x[0])*mp.exp(I1*x[2]))
def xi2(x):
    z=mp.cos(de)*mp.cos(x[0])*mp.exp(I1*x[1])+mp.sin(de)*mp.sin(x[0])*mp.exp(I1*x[2]); dz=[-mp.cos(de)*mp.sin(x[0])*mp.exp(I1*x[1])+mp.sin(de)*mp.cos(x[0])*mp.exp(I1*x[2]),I1*mp.cos(de)*mp.cos(x[0])*mp.exp(I1*x[1]),I1*mp.sin(de)*mp.sin(x[0])*mp.exp(I1*x[2])]
    d=mp.matrix([mp.im(q/z) for q in dz]); c=(frame(x).T)**-1*d; return [c[i] for i in range(3)]
def am(Mf,xi,wt): return lambda x:(lambda u:L*wt(x)/abs(quadf(Mf(x),u,u)))(unit(xi(x)))
rng=np.random.default_rng(5); P=[[mp.mpf(float(rng.uniform(.06,.38))),mp.mpf(float(rng.uniform(0,6.28))),mp.mpf(float(rng.uniform(0,6.28)))] for _ in range(14)]
rows=[]
for N1,N2 in ((300,30000),(3000,3*10**6),(30000,3*10**8)):
    g1,M1=step(g0,M0,lambda x:x[1],xi1,N1,am(M0,xi1,lambda x:mp.cos(w(x))**2)); g2,M2=step(g1,M1,th2,xi2,N2,am(M1,xi2,lambda x:mp.sin(w(x))**2)); D=[];sg=0;amax=-9;C0=0
    for y in P:
        M,_=curvM(g2,y,mp.mpf(10)**-16); ev=np.linalg.eigvalsh(M); D.append(np.linalg.det(M)); sg+=(ev[0]<0 and ev[1]<0 and ev[2]>0); u=unit(xi2(y)); amax=max(amax,float(quadf(M1(y),u,u))); G=g2(y)-g0(y); C0=max(C0,max(abs(G[i,j]) for i in range(3) for j in range(3)))
    print(f"N = {N1}, {N2}: det M from {min(D):.3f} to {max(D):.3f} (rule: 100); signature (+,-,-) at {sg}/14; largest M(u2,u2) {amax:.2f}; metric moved by at most {float(C0):.1e}",flush=True); rows.append((max(abs(np.array(D)-100)),sg,C0))

check("P3 two overlapping ripples",all(r[1]==14 for r in rows) and rows[-1][0]<.2 and rows[0][0]>5*rows[1][0]>25*rows[2][0]*.9,"true curvature: det M goes to the chosen 100 everywhere sampled, with error falling as 1/N, signature (+,-,-) at every point")
check("P4 the metric hardly moves",rows[-1][2]<1e-6,f"largest change of any component {float(rows[-1][2]):.1e}, so the volume stays put while J is at least sqrt(100) times it")
rng=np.random.default_rng(2); worst=-9; n=0; w=np.arange(48)*2*np.pi/48
while n<4000:
    B=rng.normal(size=(2,2)); P0=B@B.T; s=[rng.normal(size=(2,2)) for _ in range(4)]; s=[q+q.T for q in s]; am=.4*rng.random(); T=[P0+am*sum(q*f(k*z) for q,f,k in zip(s,(np.cos,np.sin,np.cos,np.sin),(1,1,2,2)))*np.linalg.eigvalsh(P0)[0] for z in w]
    if min(np.linalg.eigvalsh(q)[0] for q in T)<=0: continue
    n+=1; worst=max(worst,np.mean([np.sqrt(np.linalg.det(q)) for q in T])/np.sqrt(np.linalg.det(P0))-1)
check("P5 the convex branch is the other way round",worst<0,f"4000 random ripples of a positive M: the average of sqrt(det M) always falls (closest {worst:.1e}), because sqrt(det) is concave on positive 2 x 2 forms")

print(f"{sum(OKS)}/{len(OKS)} checks pass"); raise SystemExit(0 if all(OKS) else 1)
