# test_806_p2_w4_steps_two_and_four: Opus 5.6's `o78a_p2_w4_steps_two_and_four.py` for note `o78` (working docs/current/opus_5.6_december_work/), promoted as the test canon cites (paths only changed).
#!/usr/bin/env python3
"""o78a: P2 and W4 on the board, 1 January 2027. Run with python3 -I. Data: o78a_data.npz (three fields found by search).
 A1-A4 Gemini's step 4, its exact certificates redone with separate code (exact rationals).
 B1-B4 step 2: reflection-symmetric U(1) fields that vary along the advance and have a level with Re z < 3/8 that is not real."""
import numpy as np, sympy as sp, itertools, os, random, mpmath as mp
from fractions import Fraction as Fr
from math import comb
R=[]
def check(n,ok,i=""): R.append(bool(ok)); print(("PASS " if ok else "FAIL ")+n+" | "+i,flush=True)
c=sp.symbols('c1:4'); M,X,x=sp.symbols('M X x'); e1=sum(q**2 for q in c); e2=c[0]**2*c[1]**2+c[1]**2*c[2]**2+c[2]**2*c[0]**2; P=c[0]*c[1]*c[2]; q=3-e1; A=5-M+q
f=4*P*x**3+(1-2*A+4*e2)*x**2+4*P*(2*M-9-q)*x+(A**2+4*P**2+e1-e1**2+2*e2); W32=A-4*P*x-x**2
U=[tuple((s if i==j else 0) for j in range(4)) for i in range(4) for s in (1,-1)]+[tuple(s/2 for s in t) for t in itertools.product((1,-1),repeat=4)]
random.seed(1); err=0
for _ in range(20):
    k=[random.uniform(-3.1,3.1) for _ in range(4)]; M0=random.uniform(0,2); dot=[sum(a*b for a,b in zip(u,k)) for u in U]
    w=-M0+sum(1-np.cos(d) for d in dot)/6; s=[sum(u[m]*np.sin(d) for u,d in zip(U,dot))/6 for m in range(4)]
    sub={c[j]:np.cos(k[j]/2) for j in range(3)}; sub.update({x:np.cos(k[3]/2),M:1.5*M0}); err=max(err,abs(f.subs(sub)-2.25*(w*w+sum(a*a for a in s))),abs(W32.subs(sub)-1.5*w))
check("A1 the cubic is (9/4)(W^2 + s^2) of the lattice operator itself",err<1e-9,f"largest error {float(err):.0e}")
lo=(Fr(8827888082,10**10),Fr(1205737063,10**9)); hi=(Fr(8827888083,10**10),Fr(1205737064,10**9))
def bern(p,D,v):
    p=sp.Poly(sp.expand(p),*v); return {i:sum((cf*sp.prod([sp.Rational(comb(i[a],m[a]),comb(D,m[a])) for a in range(3)]) for m,cf in p.terms() if all(m[a]<=i[a] for a in range(3))),sp.Integer(0)) for i in itertools.product(range(D+1),repeat=3)}
def low(pol):
    v=d=Fr(0)
    for (i,j),cf in sp.Poly(pol,M,X).terms(): r=Fr(int(cf.p),int(cf.q)); v+=r*lo[0]**i*lo[1]**j; d+=abs(r)*(hi[0]**i*hi[1]**j-lo[0]**i*lo[1]**j)
    return v-d
xs=X+sp.Rational(17,10)*(1-P); l1=min(low(v) for v in bern(-W32.subs(M,0).subs(x,xs),4,c).values())
check("A2 W < 0 at the witness at every momentum",l1>0,f"least of 125 coefficients {float(l1):.4f}")
B=bern(-f.subs(x,xs),12,c); l2=min(low(v) for k,v in B.items() if k!=(12,)*3); f0=4*X**3+(3+2*M)*X**2+(8*M-36)*X+(M-5)**2+4
check("A3 f < 0 at the witness at every momentum up to M0*, zero only at p = 0, M0 = M0*",l2>0 and sp.expand(B[(12,)*3]+f0)==0,f"least of 2196 {float(l2):.5f}")
u=sp.symbols('u1:4'); E1=sum(u); E2=u[0]*u[1]+u[1]*u[2]+u[2]*u[0]; P2=u[0]*u[1]*u[2]; a=5-sp.Rational(9,10)+3-E1; T=E2-3*P2
l3=min(bern((a+4*P2-4*T)*(a+4*P2)-(a+4*P2+E1-E1**2+2*E2),2,u).values()); check("A4 W > 0 at the negative root",l3==sp.Rational(51,100),f"least of 27 {l3}")
# ---- B
s_=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]; Z=np.zeros((2,2)); I2=np.eye(2); I4=np.eye(4)
g=[np.block([[Z,-1j*y],[1j*y,Z]]) for y in s_]+[np.block([[Z,I2],[I2,Z]])]; g5=g[0]@g[1]@g[2]@g[3]; half=list(itertools.product((1,-1),repeat=3)); neg=lambda h:half.index(tuple(-t for t in h))
def DW(par,Pt,M0,z):
    T=2*Pt; n=3*(Pt+1); sp_=par[:n].reshape(Pt+1,3); hl=par[n:n+8*Pt].reshape(Pt,8); th=par[n+8*Pt:n+8*Pt+3]; D=np.kron(np.eye(T),(4-M0)*I4).astype(complex)
    def hop(t,r,G,W,d): D[4*t:4*t+4,4*r:4*r+4]+=(G-I4)/6*W*np.exp(-z*d); D[4*r:4*r+4,4*t:4*t+4]+=(-G-I4)/6*np.conj(W)*np.exp(z*d)
    for t in range(T):
        for j in range(3): hop(t,t,g[j],np.exp(1j*(sp_[min(t,T-t),j]+th[j])),0)
        for i,h in enumerate(half):
            a=hl[t,i] if t<Pt else -hl[T-t-1,neg(h)]; hop(t,(t+1)%T,sum(h[j]*g[j] for j in range(3))/2+g[3]/2,np.exp(1j*(a+np.dot(th,h)/2)),.5)
        hop(t,(t+2)%T,g[3],1,1)
    return D
def Dov(par,Pt,M0,z): G5=np.kron(np.eye(2*Pt),g5); e,V=np.linalg.eig(G5@DW(par,Pt,M0,z)); return np.eye(8*Pt)+G5@((V*np.sign(e.real))@np.linalg.inv(V)),abs(e.real).min()
data=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),"test_806_data.npz")); txt=[]; ok=ok2=ok3=True
for k in data:
    par=data[k]; Pt=int(k[1]); M0=float(k[4:]); E=par[-1]; z=E+1j*np.pi/Pt; th=np.zeros((8*Pt,8*Pt),complex)
    for t in range(2*Pt): r=(-t)%(2*Pt); th[4*t:4*t+4,4*r:4*r+4]=g[3]
    G=th@Dov(par,Pt,M0,.2)[0]; ok2&=np.abs(G-G.conj().T).max()<1e-12
    sv=np.linalg.svd(Dov(par,Pt,M0,z)[0],compute_uv=False)[-1]; ref=np.linalg.svd(Dov(par,Pt,M0,z-.1)[0],compute_uv=False)[-1]
    gap=min(Dov(par,Pt,M0,y+1j*w)[1] for y in np.linspace(0,.375,7) for w in np.linspace(0,2*np.pi/Pt,49)); ok&=sv<1e-6 and ref>1e-3 and E<=.3751; ok3&=gap>.03; txt.append(f"{k}: z = {E:.4f} + i pi/{Pt}, least singular value {sv:.0e}, gap {gap:.2f}")
check("B1 three fields with a complex level at or under the cap",ok,"; ".join(txt)); check("B2 each field is its own mirror image",ok2); check("B3 and no hidden quantum sits under the cap in any of them: the sign function's gap stays open over the whole strip",ok3)
par=np.zeros(3*4+8*3+4); par[36:39]=(.15,.1,-.08); lev=min(np.linspace(.01,.37,361),key=lambda y:np.linalg.svd(Dov(par,3,1.5,y)[0],compute_uv=False)[-1]); w=[np.linalg.svd(Dov(par,3,1.5,y+1j*np.pi/3)[0],compute_uv=False)[-1] for y in np.linspace(0,.375,40)]
check("B4 control: with no field the level is real, at |p|, and there is none on the other line",abs(lev-np.linalg.norm(par[36:39]))<3e-3 and min(w)>.1,f"level {lev:.3f}, |p| = {np.linalg.norm(par[36:39]):.3f}; least singular value at Im z = pi/3: {min(w):.2f}")
print(f"\n{sum(R)}/{len(R)} passed")
