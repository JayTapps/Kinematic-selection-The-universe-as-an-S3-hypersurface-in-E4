#!/usr/bin/env python3
"""test_800: light on the leaf's own metric, the kernel's sign and the dented leaf (Opus 5.6's o76a, promoted for canon items 100 and 101 on 1 January 2027).

o76a: Born-Infeld from the leaf's own metric (17.5), the sign of the matter term in the leaf's kernel (40.3), and whether a
dented leaf snaps (14.13). Run with python3 -I."""
import numpy as np, sympy as sp
from scipy.optimize import root
from scipy.linalg import eigh
R_=[]
def check(n,ok,info=""):
    R_.append(bool(ok)); print(("PASS " if ok else "FAIL ")+n+" | "+info)

# ---- B: Remark 34k.4's area form with light living on the same metric ---------------------------------------------
a,b,s,m,f1,f2,E,B=sp.symbols('a b sigma mu f1 f2 E B',positive=True)
A=s*(a+b)-m*a*b+(f1**2*b/a+f2**2*a/b)/2      # (sigma/2)sqrt(g)g^{mn}delta_mn - mu sqrt(g) + (1/4)sqrt(g)F^2, g=diag(a,a,b,b)
b2=s**2/(2*m); D=sp.sqrt((1+f1**2/b2)*(1+f2**2/b2)); r=sp.sqrt((b2+f2**2)/(b2+f1**2))
sol={a:s*(1+r)/(2*r*m), b:s*(1+r)/(2*m)}
check("B1 stationary in the metric, the action is exactly Born-Infeld's: b^2 (1 + sqrt det(1 + F/b)), b^2 = sigma^2/2 mu",
      all(sp.simplify(sp.diff(A,x).subs(sol))==0 for x in (a,b)) and sp.simplify(A.subs(sol)-b2*(1+D))==0, "area alone (mu = sigma): b^2 = sigma/2")
rng=np.random.default_rng(1); S,M=1.7,1.1; iu=[(i,j) for i in range(4) for j in range(i,4)]
F=rng.normal(size=(4,4))*.35; F=F-F.T
def mat(x):
    g=np.zeros((4,4))
    for k,(i,j) in enumerate(iu): g[i,j]=g[j,i]=x[k]
    return g
def act(x):
    g=mat(x); gi=np.linalg.inv(g); rt=np.sqrt(np.linalg.det(g)); return S/2*rt*np.trace(gi)-M*rt+rt/4*np.sum((gi@F@gi)*F)
gr=lambda x,h=1e-5: np.array([(act(x+h*e)-act(x-h*e))/(2*h) for e in np.eye(10)])
so=root(gr,np.array([S/M if i==j else 0. for i,j in iu]),tol=1e-11); g=mat(so.x); bb=S*S/(2*M); H=F/np.sqrt(bb)
rd=np.sqrt(np.linalg.det(np.eye(4)+H)); K=S*np.sqrt(np.linalg.det(g))*np.linalg.inv(g)
check("B2 the same for a general field and a general metric (ten unknowns, no ansatz)",so.success and abs(act(so.x)-bb*(1+rd))<1e-9,f"{act(so.x):.10f} = {bb*(1+rd):.10f}")
Kx=S*S/(2*M)*(np.eye(4)+rd*np.linalg.inv(np.eye(4)-H@H))
check("B3 the kernel sigma sqrt(g) g^{mn} is half the flat one and half Born-Infeld's (the open-string metric's)",np.abs(K-Kx).max()<1e-8,f"largest difference {np.abs(K-Kx).max():.0e}")
rt2=((b2+B**2)/(b2-E**2))
check("B4 after the turn (E -> iE) the kernel is real exactly while E < b: the kernel's limit is Born-Infeld's maximal field",sp.limit(rt2,E,sp.sqrt(b2),'-')==sp.oo and sp.simplify(1/rt2).subs({s:1,m:1,B:0,E:2})<0,"b = sigma/sqrt(2 mu)")
Gn=sp.symbols('G',positive=True)
check("B5 the graviton's mass and b are one dial: m^2 b^2 = 16 pi G mu x sigma^2/2mu = 8 pi G sigma^2, and at mu = 0 light is exactly Maxwell",
      sp.simplify(16*sp.pi*Gn*m*b2-8*sp.pi*Gn*s**2)==0 and sp.simplify(sp.limit(b2*(D-1),m,0,'+')-(f1**2+f2**2)/2)==0)

# ---- K: the sign of matter in the kernel, from S[Phi, g] with g = delta + df df (Theorem 34k.10's own action) --------
e=sp.symbols('e'); v=sp.Matrix(sp.symbols('v0:4',real=True)); G_=sp.eye(4)+e*v*v.T; gi=G_.inv(); rt=sp.sqrt(sp.simplify(G_.det()))
def ker(Sx):
    q=2*sp.simplify(sp.diff(Sx,e).subs(e,0)); return sp.Matrix(4,4,lambda i,j: sp.simplify(sp.diff(q,v[i],v[j])/2))
sig,mm,p1,Ex,Bx=sp.symbols('sigma m p1 Ex Bx',positive=True)
kT=ker(sig*rt); kd=ker(mm*sp.sqrt(G_[0,0])); pv=sp.Matrix([0,p1,0,0]); ks=ker(rt*(pv.T*gi*pv)[0]/2)
Fm=sp.zeros(4); Fm[0,1]=Ex;Fm[1,0]=-Ex;Fm[2,3]=Bx;Fm[3,2]=-Bx; kM=ker(-rt*sp.trace(gi*Fm*gi*Fm)/4)
kMt=kM.subs(Ex,sp.I*Ex)          # the turn
check("K1 tension: +sigma in every direction (the calibration)",kT==sig*sp.eye(4))
check("K2 a mass at rest ADDS to the advance stiffness: sigma + rho, as a bead adds inertia to a string",kd==sp.diag(mm,0,0,0))
check("K3 a static scalar gradient: advance +rho; along the leaf minus the principal stress",ks==sp.diag(p1**2/2,-p1**2/2,p1**2/2,p1**2/2),"stress along the gradient is +p1^2/2 and lowers that direction")
u=(Ex**2+Bx**2)/2
check("K4 light after the turn: advance +u, along the field +u, across it -u; so u < sigma stands, from the pressure across the field",
      [sp.simplify(kMt[i,i]-q) for i,q in enumerate((u,u,-u,-u))]==[0]*4)
rho,p=sp.symbols('rho p',positive=True)
c_new=(sig-p)/(sig+rho); c_old=(sig+p)/(sig-rho); gam=lambda x: 2*sp.sqrt(x)/(1+x)
check("K5 the corrugation's speed in matter is then (sigma - p)/(sigma + rho) < 1, Carter's tension over energy; canon's sign gives more than 1",
      sp.simplify(1-c_new-(p+rho)/(sig+rho))==0 and sp.simplify(c_old-1-(p+rho)/(sig-rho))==0)
check("K6 G with matter does not change: 2 sqrt(x)/(1+x) is the same for x and 1/x, second-order shift -(rho+p)^2/8 sigma^2 either way",
      sp.simplify(sp.series(gam((sig-e*p)/(sig+e*rho)),e,0,3).removeO().coeff(e,2)+(rho+p)**2/(8*sig**2))==0)
L=sp.symbols('Lambda',positive=True); sg=L**4/(16*sp.pi**2); Gv=6*sp.pi/L**2; En=sp.symbols('En',positive=True)
check("K7 the density cap has a second leg, the leaf's shape (40.3a): R < 6 Lambda^2 is rho < sigma, and one walled lump of energy E takes 8E/3Lambda of it, the same 3/8 Lambda",
      sp.simplify(6*L**2/(16*sp.pi*Gv)-sg)==0 and sp.simplify(En*L**3/(6*sp.pi**2)/sg-sp.Rational(8,3)*En/L)==0)

# ---- S: does a dented leaf snap? r = 1 + eps cos 2chi, matter fixed on its threads -----------------------------------
def geo(c,eps):
    q=1+eps*np.cos(2*c); q1=-2*eps*np.sin(2*c); q2=-4*eps*np.cos(2*c); w=np.sqrt(q*q+q1*q1)
    return q*np.sin(c),w,(q*q+2*q1*q1-q*q2)/w**3,(q*np.sin(c)-q1*np.cos(c))/(q*np.sin(c)*w)
def low(eps,l,N=800):
    h=np.pi/N; c=(np.arange(N)+.5)*h; R,w,km,kh=geo(c,eps); f=np.arange(1,N)*h; Rf,wf,_,kf=geo(f,eps)
    A=np.zeros((N,N)); q=2*kf*Rf**2/wf/h; i=np.arange(N-1); A[i,i]+=q; A[i+1,i+1]+=q; A[i,i+1]-=q; A[i+1,i]-=q
    i=np.arange(N); A[i,i]+=((km+kh)*l*(l+1)/R**2+3*km*kh**2)*R**2*w*h
    return eigh(A,np.diag(R**2*w*h),eigvals_only=True,subset_by_index=[0,0])[0]
rd0=[low(0,l) for l in range(4)]
check("S1 round leaf: the second variation is 2(n^2-1) + 3, positive for every mode",np.allclose(rd0,[2*((l+1)**2-1)+3 for l in range(4)],atol=1e-2),str(np.round(rd0,3)))
eps=np.array([.05,.1,.15,.2,.25,3/11,.3,.32,1/3]); mn=[min(low(x,l) for l in (0,1,2,3,5,8,20,60)) for x in eps]
check("S2 no mode reaches zero as the dent deepens: through det K = 0 at 1/5, R = 0 at 3/11, up to 1/3",min(mn)>2.9,"lowest: "+", ".join(f"{x:.3f}: {y:.2f}" for x,y in zip(eps,mn)))
past=[(l,low(.345,l)) for l in (20,60,120)]; before=[(l,low(.330,l)) for l in (20,60,120)]
check("S3 just past 1/3 the shortest ripples go first, and just before it they are stiff",past[-1][1]<0 and past[2][1]<past[1][1] and min(x for _,x in before)>0,f"0.345: {[(l,round(x,1)) for l,x in past]}; 0.330: {[(l,round(x,1)) for l,x in before]}")
c=np.linspace(1e-3,np.pi-1e-3,4001)
mR=lambda x: (lambda g:(2*g[2]*g[3]+g[3]**2).min())(geo(c,x)); mT=lambda x:(lambda g:(g[2]+g[3]).min())(geo(c,x))
check("S4 the density at rest goes negative first: R < 0 past 3/11, before the ripples can go at 1/3",mR(.27)>0>mR(.276) and mT(.30)>0 and mT(.33)>0>mT(.337))
print(f"\n{sum(R_)}/{len(R_)} passed")
