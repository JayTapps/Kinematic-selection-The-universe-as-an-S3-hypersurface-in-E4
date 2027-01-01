# test_807_p2_w4_steps_one_and_three: Opus 5.6's `o79b_p2_w4_steps_one_and_three.py` for note `o79` (working docs/current/opus_5.6_december_work/), promoted as the test canon cites (paths only changed).
#!/usr/bin/env python3
"""o79b. P2 and W4, Gemini's steps 1 and 3, rebuilt from scratch. Exploration, 1 January 2027; not canon."""
import numpy as np, math
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
import numpy as np, itertools
rng=np.random.default_rng(79); s_=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]; Z=np.zeros((2,2)); g=[np.block([[Z,-1j*x],[1j*x,Z]]) for x in s_]+[np.block([[Z,np.eye(2)],[np.eye(2),Z]])]; g5=g[0]@g[1]@g[2]@g[3]; I4=np.eye(4); I2=np.eye(2)
ub=np.array([[(-1 if b>>j&1 else 1) for j in range(3)]+[1] for b in range(8)])/2.; Pm,Pp=(I4-g[3])/2,(I4+g[3])/2
def su2(e): a=rng.normal(size=3)*e; n=np.linalg.norm(a); return np.cos(n)*I2+1j*np.sin(n)/n*sum(x*s for x,s in zip(a,s_))
# a half field lives on t>=0: slanted links 0->1/2, 1/2->1 (8 each), the straight link 0->1, and half the jump
half=lambda e:dict(s0=[su2(e) for _ in range(8)],s1=[su2(e) for _ in range(8)],a=su2(e),j=su2(e))
def H(lo,hi,M0,th,stops=False):
    N=5; n=8; X=np.zeros(((N+stops)*n,)*2,complex); G=np.kron(g5,I2)
    for i in range(N): X[i*n:i*n+n,i*n:i*n+n]=G@np.kron((4-M0)*I4+sum(np.cos(th[j])*(-I4)+1j*np.sin(th[j])*g[j] for j in range(3))/3,I2)
    def hop(i,k,Gm,U): h=G@np.kron(Gm,U); X[i*n:i*n+n,k*n:k*n+n]+=h; X[k*n:k*n+n,i*n:i*n+n]+=h.conj().T
    ph=lambda b:np.exp(1j*th@ub[b][:3]); F=[(sum(ub[b][j]*g[j] for j in range(4))-I4)/6*ph(b) for b in range(8)]
    for b in range(8): hop(2,3,F[b],hi['s0'][b]); hop(3,4,F[b],hi['s1'][b]); hop(1,2,F[7-b],lo['s0'][b].conj().T) if 0 else hop(1,2,F[b],lo['s0'][7-b].conj().T); hop(0,1,F[b],lo['s1'][7-b].conj().T)
    hop(2,4,-Pm/3,hi['a']); hop(0,2,-Pm/3,lo['a'].conj().T)
    if not stops: hop(1,3,-Pm/3,lo['j'].conj().T@hi['j'])
    else:
        c=5*n; X[c:,c:]=G; vm=G@np.kron(Pm,lo['j'].conj().T)/3**.5; vp=G@np.kron(Pp,hi['j'].conj().T)/3**.5
        for i,v in ((1,vm),(3,vp)): X[i*n:i*n+n,c:]=v; X[c:,i*n:i*n+n]=v.conj().T
    return X

th=np.array([.4,-.3,.9]); lo,hi=half(.9),half(.9); A=H(lo,hi,.6,th); B=H(lo,hi,.6,th,True); S=B[:40,:40]-B[:40,40:]@np.linalg.inv(B[40:,40:])@B[40:,:40]; lo_=slice(0,16); hi_=slice(24,40)
Y=H(hi,hi,.6,th,True); r=np.r_[range(8,16),range(0,8)]; R=np.kron(np.kron(I2,g[3]@g5),I2)
check("B1 a field on the cut gives back each jump exactly, and nothing else then joins the two sides",abs(S-A).max()<1e-14 and abs(B[lo_,hi_]).max()==0)
check("B2 the two sides are mirror images, gauge field by gauge field, so integrating each side's links on its own keeps them so",abs(R@Y[hi_,hi_]@R.conj().T+Y[lo_,lo_][np.ix_(r,r)]).max()<1e-14)
hs=[half(.9) for _ in range(10)]; least={}
for full in (1,0):
    K=np.zeros((10,10))
    for i in range(10):
        for j in range(10):
            if full: K[i,j]=-np.log(np.linalg.eigvalsh(H(hs[i],hs[j],.6,th))**2+.25).sum()
            else: X=H(hs[i],hs[j],.6,th,True); E=np.diag(np.r_[np.ones(40),np.zeros(8)]); K[i,j]=-sum(np.linalg.slogdet((X+1j*q*E)[w,w])[1] for q in (.5,-.5) for w in (lo_,hi_))
    M=np.exp(K-K.mean()); d=np.sqrt(np.diag(M)); least[full]=np.linalg.eigvalsh((M+M.T)/2/np.outer(d,d))[0]
check("B3 the obstruction: the hidden weight is not positive across the cut, and it is once no hidden quantum sits on the cut",least[1]<-.05 and least[0]>-1e-10,"%.3f and %.0e"%(least[1],least[0]))
Hr=lambda M:np.linalg.eigvalsh((M+M.conj().T)/2); check("B4 the slanted hop's symmetric part is -1/12 and +1/4",np.allclose(Hr(g[3]@(sum(ub[0][j]*g[j] for j in range(4))-I4)/6),[-1/12,-1/12,.25,.25]))
from collections import defaultdict
def build(n):
    V=[p for p in itertools.product(range(0,2*n+1,2),repeat=4) if any(x in (0,2*n) for x in p)]; C=[p for p in itertools.product(range(0,2*n+1),repeat=4) if sum(x%2 for x in p)==3 and any(x in (0,2*n) for x in p)]
    return V,C
def adj(n):
    V,C=build(n); iv={p:i for i,p in enumerate(V)}; ic={p:i for i,p in enumerate(C)}; E=set(); VC=[]; F=defaultdict(list)
    for p in C:
        ax=[k for k in range(4) if p[k]%2]; c=ic[p]
        for s in itertools.product((-1,1),repeat=3): q=list(p); [q.__setitem__(a,p[a]+t) for a,t in zip(ax,s)]; VC.append((iv[tuple(q)],c))
        for a in ax:
            for t in (-1,1): q=list(p); q[a]+=t; F[tuple(q)].append(c)
            for s in itertools.product((-1,1),repeat=2):
                q=list(p); o=[b for b in ax if b!=a]; q[o[0]]+=s[0]; q[o[1]]+=s[1]; r=list(q); q[a]-=1; r[a]+=1; E.add((iv[tuple(q)],iv[tuple(r)]))
    FF=[tuple(x) for x in F.values()]; assert all(len(x)==2 for x in FF); return V,C,sorted(E),FF,VC
def link(n,m2,nk=24):
    V,C,E,F,VC=adj(n); a,b=len(V),len(C); N=a+b; A=np.zeros((N,N)); X=np.zeros((N,N))
    for i,j in E: A[i,j]=A[j,i]=1
    for i,j in F: A[a+i,a+j]=A[a+j,a+i]=1
    for i,j in VC: X[i,a+j]=X[a+j,i]=1
    deg=A.sum(1)+2*X.sum(1)+2; G0=np.zeros((N,N)); G1=np.zeros(N)
    for k in (np.arange(nk//4)+.5)*4*np.pi/nk: I=np.linalg.inv(np.diag((deg-2*np.cos(k))/3+m2)-A/3-2*np.cos(k/2)/3*X); G0+=4*I/nk; G1+=4*np.cos(k)*np.diag(I)/nk   # the other three quarters are the same
    l=G1-(G0*A).sum(1)/A.sum(1); c=np.array([sum(x in (0,2*n) for x in p) for p in V]); edge=np.array([p for p,q in zip(V,c) if q>=3]); d=np.array([abs(edge-np.array(p)).sum(1).min()//2 for p in V]); r=G1[:a].mean(); return l,c,d,r,a,G1.mean()

good=True
for n in (1,2,3,5):
    V,C,E,F,VC=adj(n); dg=2+np.bincount(np.array(E).ravel(),minlength=len(V))+2*np.bincount([a for a,_ in VC],minlength=len(V)); good&=(len(V),len(E),len(F),len(C))==(8*n**3+8*n,24*n**3+8*n,24*n**3,8*n**3) and (dg==14).sum()==16 and (dg==19).sum()==32*(n-1)
check("B5 Gemini's counts for the four-cube's surface; the star is off on its 32 edges (19 links) and 16 corners (14), and is the flat 24 everywhere else",good)
R_={n:link(n,.5) for n in (2,3,4,5,6)}; av={n:x[0].mean()/x[5]*n*n for n,x in R_.items()}; l,c,d,r_,a_,_=R_[6]; v=abs(l[:a_])/r_; m0={n:link(n,0.)[0].mean()*2*n*n for n in (4,6)}
check("B6 averaged over the leaf the difference between the advance and the leaf falls as 1/n^2",all(-.17<av[n]<-.11 for n in av) and abs(av[6]-av[5])<.005 and all(abs(x)<.008 for x in m0.values()),"times n^2: "+", ".join("%.3f"%x for x in av.values())+"; massless "+", ".join("%.4f"%x for x in m0.values()))
l4,c4,d4,r4,a4,_=R_[4]; v4=abs(l4[:a4])/r4
check("B7 the posted 0.265 is at the 16 corners; along the 32 edges it is 0.07, and it dies away from them",abs(v4[c4==4].max()-.265)<.001 and .06<v4[c4==3].max()<.08 and v[d==5].max()<1e-4,"n = 6, by distance: "+", ".join("%.1e"%v[d==k].max() for k in range(7)))
print("%d/%d pass"%(sum(ok),len(ok)))
