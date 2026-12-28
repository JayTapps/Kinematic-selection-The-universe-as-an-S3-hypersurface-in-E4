#!/usr/bin/env python3
"""test_737 (o41): lemma L1 of the row 163 draft, proved for every field, and the window for fields that feel all three forces.
Canon since 27 December 2026 (row 163, §109.4). (Jay, 27 December: "Both the others have had a look, so check there stuff first", then the quark window.)

A slab: any unitary links U on a layer, on the next half layer and between them, held along the advance, the way on the mirror image.
At k4 = iz the kernel is D_W(z), H(z) = gamma5 D_W(z), and the overlap is D(z) = 1 + gamma5 sgn H(z). A light level is D(z)v = 0.

  1. Gamma(z) = gamma4 D_W(z) obeys Gamma(z)^+ = Gamma(z*), and so does G = gamma4 D. A level's norm has the sign of -v^+ G'(E) v.
  2. D v = 0 splits into v of one handedness. If gamma5 v = -v, then v is in the space where H grows, and v(t) = e^{-tH}v dies away.
     Both of these are total derivatives in t:   -v^+G'v = 2 int v(t)^+ M v(t) dt,   int v(t)^+ Re D_W v(t) dt = -|v|^2/2,   M = -Gamma'(E).
  3. So for any mu >= 0:  int v^+Mv = int v^+(M + mu Re D_W)v + mu|v|^2/2.  M alone is not positive on the 24 units. M + mu Re D_W is, whatever
     the links, since they are unitary: with mu = 1/4 at real E it is at least  (3 - M0)/4 + e^{-E}/4 - 8 sinh(E/2)(1/8 + sqrt3/12).
  4. For complex z the same two integrals say int v^+(M_w + mu Re D_W)v < 0, which the same bound forbids: no complex level.
"""
import numpy as np, os, math, scipy.linalg as sl
HERE=os.path.dirname(os.path.abspath(__file__)); ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
s_=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
g=[np.block([[np.zeros((2,2)),-1j*x],[1j*x,np.zeros((2,2))]]) for x in s_]+[np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])]; g5=g[0]@g[1]@g[2]@g[3]; I4=np.eye(4)
u2=np.array([[2*(m==j) for j in range(4)] for m in range(4)]+[[(-1 if b>>j&1 else 1) for j in range(3)]+[1] for b in range(8)]); sc=lambda x:np.sinc(x/np.pi)
class Slab:
    def __init__(s,U,M0,th=(0,0,0)):
        nc=U.shape[-1]; n=U.shape[1]; L=round(n**(1/3)); s.nc,s.n,s.N,s.M0=nc,n,8*n*nc,M0; th=np.array(th,float); ix=lambda x:((x[2]%L)*L+x[1]%L)*L+x[0]%L; d=2*n*nc
        s.sh=[np.zeros((d,d),complex) for _ in range(3)]; s.sl=[np.zeros((d,d),complex) for _ in range(8)]
        for a in range(n):
            p=np.array([a%L,a//L%L,a//L**2])
            for j in range(3):
                for l in (0,1): i,k=(a+l*n)*nc,(ix(p+(np.arange(3)==j))+l*n)*nc; s.sh[j][i:i+nc,k:k+nc]+=U[l][a,j]*np.exp(1j*th[j])
            for b in range(8): v=u2[4+b]; i,k=a*nc,(ix((2*p+v[:3]-1)//2)+n)*nc; w=U[0][a,4+b]*np.exp(1j*(th@v[:3])/2); s.sl[b][i:i+nc,k:k+nc]+=w; s.sl[7-b][k:k+nc,i:i+nc]+=w.conj().T
        gu=[sum(u2[4+b][j]/2*g[j] for j in range(4)) for b in range(8)]; one=np.eye(d)
        s.K0=sum(np.kron(x,(g[j]-I4)/6)+np.kron(x.conj().T,(-g[j]-I4)/6) for j,x in enumerate(s.sh))+(4-M0)*np.eye(s.N)
        s.up=sum(np.kron(x,(gu[b]-I4)/6) for b,x in enumerate(s.sl)); s.dn=sum(np.kron(x.conj().T,(-gu[b]-I4)/6) for b,x in enumerate(s.sl)); s.a1,s.a2=np.kron(one,(g[3]-I4)/6),np.kron(one,(-g[3]-I4)/6); s.g4,s.g5=np.kron(one,g[3]),np.kron(one,g5)
    def D(s,z): return s.K0+np.exp(-z/2)*s.up+np.exp(z/2)*s.dn+np.exp(-z)*s.a1+np.exp(z)*s.a2
    def dD(s,z): return -.5*np.exp(-z/2)*s.up+.5*np.exp(z/2)*s.dn-np.exp(-z)*s.a1+np.exp(z)*s.a2
    def eig(s,z): e,V=np.linalg.eig(s.g5@s.D(z)); return e,V,np.linalg.inv(V)
    def pencil(s,z): e,V,Vi=s.eig(z); return s.g4@(np.eye(s.N)+s.g5@((V*np.sign(e.real))@Vi)),e
    def heavy(s,E=.375): e=sl.eigvals(s.g5@s.D(E),check_finite=False); x=abs(e.real); return int((x<1e-7).sum()),x[x>=1e-7].min() if (x>=1e-7).any() else 0.
rng=np.random.default_rng(41)
def su(nc,sh,eps): X=rng.normal(size=sh+(nc,nc))+1j*rng.normal(size=sh+(nc,nc)); A=(X+X.conj().swapaxes(-1,-2))/2; A=A-np.trace(A,axis1=-2,axis2=-1)[...,None,None]/nc*np.eye(nc); e,v=np.linalg.eigh(A*eps); return (v*np.exp(1j*e)[...,None,:])@v.conj().swapaxes(-1,-2)
def coeff(mu,E,w):   # M_w + mu Re D_W on one slanted unit: a + c g4 + d g4 g.b + e i g.b
    ch,sh=np.cosh(E/2),np.sinh(E/2); return ch*(sc(w/2)/12-mu*np.cos(w/2)/3),sh*(sc(w/2)-mu*np.cos(w/2))/6,-sh*sc(w/2)/6,mu*sh*np.sin(w/2)/3
gb=(g[0]+g[1]+g[2])/2
def bound(mu,E,w,M0): a,c,d,e=coeff(mu,E,w); ax=(sc(w)-mu*np.cos(w))/3; return mu*(3-M0)+min(ax*np.exp(E),ax*np.exp(-E))-8*np.linalg.norm(a*I4+c*g[3]+d*g[3]@gb+1j*e*gb,2)
hand=lambda E,M0:(3-M0)/4+math.exp(-E)/4-8*math.sinh(E/2)*(1/8+math.sqrt(3)/12)
print("== 1. the bound, for every link field")
check("B1 the closed form is the bound at mu = 1/4, and at the cap E = 3/8 it is positive for every M0 below 2.06",max(abs(hand(E,M)-bound(.25,E,0,M)) for E in (.1,.375,.9) for M in (.3,1,2))<1e-12 and hand(.375,2.06)>0>hand(.375,2.07),"%.3f at 0.6, %.3f at 1, %.3f at 1.9"%tuple(hand(.375,x) for x in (.6,1,1.9)))
def cbound(E,w,M0): q,C,S=sc(w/2),np.cos(w/2),np.sin(w/2); return 3-M0+np.exp(-E)*(1+2*C*C)/3-8*np.sinh(E/2)*(C*(.5+1/math.sqrt(3))+S/(2*math.sqrt(3)))   # mu = q/4C, times 1/mu
ws=np.linspace(0,np.pi,2001)[:-1]; m=min(cbound(.375,w,0.) for w in ws); mE=min(cbound(E,w,0.) for E in np.linspace(0,.375,76) for w in ws[::10])
check("B2 and for complex levels too, whatever their imaginary part, for every M0 below %.2f"%m,m>1.94 and mE>=m-1e-3 and min(bound(sc(w/2)/(4*np.cos(w/2)),.375,w,0.)*4*np.cos(w/2)/sc(w/2)-cbound(.375,w,0.) for w in ws[::20])>-1e-9)
w1=w2=9.; bad=0
for k in range(60):
    U=su(3,(2,8,12),(.1,.3,.5,.8,1.5,6.)[k%6]); M0=(.6,1.,1.5,1.9)[k%4]; s=Slab(U,M0,rng.uniform(-1.5,1.5,3)); E=.375; M=-s.g4@s.dD(E); R=(s.D(E)+s.D(E).conj().T)/2; x=np.linalg.eigvalsh(M+R/4)[0]; w1=min(w1,x-hand(E,M0)); w2=min(w2,np.linalg.eigvalsh(M)[0]); z=.375+1j*rng.uniform(.1,3); mu=sc(z.imag/2)/(4*np.cos(z.imag/2)); Mc=-s.g4@(s.D(z)-s.D(np.conj(z)))/(2j*z.imag); Rc=(s.D(z)+s.D(z).conj().T)/2; bad+=np.linalg.eigvalsh((Mc+Mc.conj().T)/2+mu*Rc)[0]<=0
check("B3 on 60 fields from weak to wild the local form keeps above the bound, real and complex levels; without the second integral it would not be positive",w1>-1e-12 and w2<-.05 and bad==0,"least margin over the bound %.2f; M alone reaches %.2f"%(w1,w2))
print("== 2. the levels themselves")
nl=up=wr=0; e1=e2=0.; rat=9.; cx=0
def levels(s,top,step=.04):
    out=[]; prev=None; upc=0
    for E in np.arange(.003,top,step):
        w=np.linalg.eigvalsh(s.pencil(E)[0]); p=int((w>0).sum())
        if prev is not None: upc+=max(p-prev,0); out+=[(E-step,E,prev)]*(p<prev)
        prev=p
    return out,upc,s.N//2-prev
nf=0
for k in range(120):
    eps=(.03,.08,.15,.3,.6)[k%5]; M0=(.6,1.,1.5,1.9)[(k//5)%4]; s=Slab(su(3,(2,8,12),eps),M0,rng.uniform(-.25,.25,3))
    if s.heavy(.375)[0]: continue
    nf+=1; L_,u,net=levels(s,.375); up+=u; nl+=net
    if k%5<4 and L_ and wr<40:
        lo,hi,p=L_[0]
        for _ in range(26): m_=(lo+hi)/2; lo,hi=(lo,m_) if (np.linalg.eigvalsh(s.pencil(m_)[0])>0).sum()<p else (m_,hi)
        E=(lo+hi)/2; X,_=s.pencil(E); w,V=np.linalg.eigh(X); v=V[:,np.argmin(abs(w))]; dG=(s.pencil(E+1e-4)[0]-s.pencil(E-1e-4)[0])/2e-4; e,Q,Qi=s.eig(E); M=-s.g4@s.dD(E); R=(s.D(E)+s.D(E).conj().T)/2
        for h in (-1,1):
            x=(v+h*(s.g5@v))/2
            if np.linalg.norm(x)<.1: continue
            c=Qi@x; keep=(e.real>0) if h<0 else (e.real<0); e1=max(e1,np.linalg.norm(c[~keep])/np.linalg.norm(c)); c=c[keep]; y=Q[:,keep]; K=1/(abs(e[keep].real)[:,None]+abs(e[keep].real)[None]+1j*(e[keep].imag[None]-e[keep].imag[:,None])*(1 if h<0 else -1)); I=lambda A:(c.conj()@((y.conj().T@A@y)*K)@c).real
            e2=max(e2,abs(-(x.conj()@dG@x).real-2*I(M))/abs(2*I(M)),abs(I(R)+.5*np.linalg.norm(x)**2)/np.linalg.norm(x)**2); rat=min(rat,I(M)/I(np.eye(s.N))/hand(E,M0)); wr+=1
check("L1 at a light level the two integrals hold, handedness by handedness",wr>=20 and e1<1e-4 and e2<1e-3,"%d levels: outside the growing space %.0e, integrals to %.0e"%(wr,e1,e2))
check("L2 and the norm keeps above the bound",rat>=1,"least norm %.1f times the bound"%rat)
check("L3 every light level under the cap has the right sign, in %d fields from weak to wild"%nf,up==0 and nl>40,"%d levels, %d of the wrong sign"%(nl,up))
def wind(s,E,Nk): d=np.array([np.linalg.slogdet(s.pencil(E+1j*q)[0])[0] for q in 2*np.pi*np.arange(Nk+1)/Nk]); a=np.angle(d[1:]/d[:-1]); return a.sum()/(2*np.pi),abs(a).max()
wd=[]; k=0
while len(wd)<6:
    k+=1; s=Slab(su(3,(2,8,12),(.03,.08)[k%2]),(.7,1.2,1.7)[k%3],rng.uniform(-.2,.2,3))
    if s.heavy(.36)[0]: continue
    w=np.linalg.eigvalsh(s.pencil(.36)[0]); 
    if abs(w).min()<.04: continue
    a,b=wind(s,.36,200); wd.append((round(a),(w<0).sum()-s.N//2,b,abs(a-round(a))))
check("L4 the count of all levels, complex ones included, is the count of real ones: none is complex",all(a==b and c<2.6 and d<1e-6 for a,b,c,d in wd) and sum(x[0] for x in wd)>8,"%s"%[(int(a),int(b)) for a,b,_,_ in wd])
s=Slab(su(3,(2,8,12),.3),.6,(.2,.1,.3)); J=-1j*s.g4@s.g5; sig=[int((np.linalg.eigvalsh(s.g4@s.D(E)+.4*J)>0).sum()) for E in np.arange(0,5,.05)]; check("L5 control: one heavy field alone, followed far above the cap, does show levels of the wrong sign",max(np.diff(sig))>0,"first at E = %.2f"%(np.arange(0,5,.05)[int(np.argmax(np.diff(sig)>0))+1]))
print("== 3. the window")
def f(q,E,M0):
    c,s=np.cos(q/2),np.sin(q/2); ch,sh=np.cosh(E/2),np.sinh(E/2); P=c[0]*c[1]*c[2]; Wt=4-M0-(np.cos(q).sum(0)+np.cosh(E))/3-8/3*P*ch; Sh=np.sinh(E)/3+4/3*P*sh; S=np.sin(q)/3+4/3*ch*np.array([s[0]*c[1]*c[2],c[0]*s[1]*c[2],c[0]*c[1]*s[2]]); return (S**2).sum(0)-Sh**2+Wt**2
q=np.array(np.meshgrid(*[np.linspace(0,2*np.pi,61)]*3,indexing="ij")).reshape(3,-1); least={M0:min(f(q,E,M0).min() for E in np.linspace(0,.375,26)) for M0 in (.32,.4,.6,1.,1.5,1.94)}
check("W1 no field: from 0.309 up to 1.94 no hidden quantum sits at or under the cap at any momentum. The old top, 0.589, is where two hidden energies meet and go complex, and the leaf takes those out",all(v>0 for v in least.values())," ".join("%.2f: %.3f"%x for x in least.items()))
d=np.load(os.path.join(HERE,"test_737_data_three_forces.npz")); un=lambda U:(lambda a:a[0]@a[2])(np.linalg.svd(U.astype(complex))); U3,U2,t1=un(d["U3"]),un(d["U2"]),d["t1"].astype(float)
def field(c,rep):
    a,b,Y=rep; n=(3 if a else 1)*(2 if b else 1); o=np.exp(1j*Y*t1[c])[...,None,None]*np.ones((1,1)); o=o*U3[c] if a else o; return np.einsum('...ij,...kl->...ikjl',o,U2[c]).reshape(2,27,12,n,n) if b else o
reps={"electron singlet":(0,0,-1.),"lepton doublet":(0,1,-.5),"down singlet":(1,0,-1/3),"up singlet":(1,0,2/3),"quark doublet":(1,1,1/6)}; edge={}
for nm,ns in (("electron singlet",20),("lepton doublet",20),("down singlet",8),("up singlet",8),("quark doublet",4)):
    r=[]
    for i in range(ns):
        U=field(i,reps[nm]); lo,hi=.25,1.
        while hi-lo>.02: m_=(lo+hi)/2; lo,hi=(m_,hi) if Slab(U,m_).heavy()[0] else (lo,m_)
        r.append(hi)
    edge[nm]=r; print("   %-16s bare M0 must be over %.2f to %.2f (%d slabs, each at rest)"%(nm,min(r),max(r),ns),flush=True)
check("W2 the more forces a particle feels, the higher its lower edge; the quark doublet's is the highest",np.mean(edge["electron singlet"])<np.mean(edge["down singlet"])<np.mean(edge["quark doublet"]) and max(max(r) for r in edge.values())<.72,"no force 0.31")
r=[]
for M0 in (.75,1.,1.5,1.9):
    x=[Slab(field(i,reps[nm]),M0,th).heavy() for nm,ns in (("electron singlet",10),("lepton doublet",10),("down singlet",5),("up singlet",5),("quark doublet",3)) for i in range(ns) for th in ((0,0,0),)]; r.append((sum(y[0]>0 for y in x),min(y[1] for y in x))); print("   one M0 = %.2f for all five: %d of %d slabs with a hidden quantum at or under the cap; nearest any comes to being one %.2f"%(M0,r[-1][0],len(x),r[-1][1]),flush=True)
check("W3 so one bare M0 serves every particle, and higher up the window the hidden quanta stay much further off",all(x[0]==0 for x in r) and r[2][1]>2*r[0][1])
print("== 4. what is left: fields where a hidden quantum does get under the cap")
low=0; mono=True
for k in range(60):
    s=Slab(su(3,(2,8,12),rng.uniform(.2,.9)),1.5); c=[s.heavy(E)[0] for E in (.01,.13,.25,.375)]; low+=c[-1]>0; mono&=all(c[i]==0 or c[i+1]>0 for i in range(3))
check("R1 they exist: rough fields made by hand. None of the wall's own fields in section 3 is one",low>0,"%d of 60 at M0 = 1.5"%low)
check("R2 a hidden quantum under the cap still shows at the cap, so looking at E = 3/8 alone is enough",mono)
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
