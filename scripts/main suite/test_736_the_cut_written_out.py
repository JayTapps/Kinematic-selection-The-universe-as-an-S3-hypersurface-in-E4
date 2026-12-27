#!/usr/bin/env python3
"""test_736 (o40): lemma L2 of the row 163 draft: the units that jump the cut, written out (Jay, 27 December: "go for the second one").
Canon since 27 December 2026 (row 163, §109.4).

The cut is the layer at advance 0. The unit along the advance spans two half layers, so from the layer below to the layer above
it jumps the cut without landing on it. On the Hurwitz lattice nothing else does. Give each jump a stop on the cut: a field eta
with on-site term gamma5, tied to the lower end by k gamma5 P_- and to the upper end by k gamma5 P_+, k^2 = 1/3, P = (1 +- gamma4)/2.
Integrating eta out gives the jump back exactly, because P_-P_+ = 0. The link itself is set to one by a gauge choice above the cut.
Then neighbouring layers are all that couple, and with the fields on the cut given, the two sides are independent.

Small lattice: 2^3 leaf, layers -1 to 1 in half steps, open ends, SU(3) links; the two sides have DIFFERENT fields.
"""
import numpy as np, math
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
s_=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
g=[np.block([[np.zeros((2,2)),-1j*x],[1j*x,np.zeros((2,2))]]) for x in s_]+[np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])]; g5=g[0]@g[1]@g[2]@g[3]; I3,I4=np.eye(3),np.eye(4)
u2=np.array([[2*(m==j) for j in range(4)] for m in range(4)]+[[(-1 if b>>j&1 else 1) for j in range(3)]+[1] for b in range(8)]); GU=[sum(u[j]/2*g[j] for j in range(4)) for u in u2]
bar={a:b for a in range(4,12) for b in range(4,12) if (u2[a][:3]==-u2[b][:3]).all()}; Pp,Pm=(I4+g[3])/2,(I4-g[3])/2; L,T=2,2; dd=np.linalg.slogdet; inv=np.linalg.inv
rng=np.random.default_rng(40)
def su3(eps): X=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); A=(X+X.conj().T)/2; A-=np.trace(A)/3*I3; e,v=np.linalg.eigh(A*eps); return (v*np.exp(1j*e))@v.conj().T
class Half(dict):
    def __init__(s,eps): s.eps=eps
    def __missing__(s,k): s[k]=su3(s.eps); return s[k]
wrap=lambda q:(q[0]%(2*L),q[1]%(2*L),q[2]%(2*L),q[3]); mir=lambda s:(s[0],s[1],s[2],-s[3])
sites=[(2*x+(t&1),2*y+(t&1),2*z+(t&1),t) for t in range(-T,T+1) for z in range(L) for y in range(L) for x in range(L)]; ix={s:i for i,s in enumerate(sites)}; N=12*len(sites)
def build(low,zero,up,M0):   # low and up are half fields; the lower one is put in as its mirror image
    H=np.zeros((N,N),complex); hops=[]
    for s in sites:
        for u in range(12):
            q=np.array(s)+u2[u]; a,b=s[3],q[3]
            if b>T: continue
            r=wrap(q); i,j=12*ix[s],12*ix[r]
            if a<0<b: W=I3; hops.append((i,j))
            elif a==0==b: W=zero[s,u]
            elif a>=0: W=up[s,u]
            elif u>=3: W=low[mir(r),3 if u==3 else bar[u]].conj().T
            else: W=low[mir(s),u]
            B=np.kron(g5@(GU[u]-I4)/6,W); H[i:i+12,j:j+12]+=B; H[j:j+12,i:i+12]+=B.conj().T
    return H+np.kron(np.eye(len(sites)),np.kron((4-M0)*g5,I3)),hops
k3=1/math.sqrt(3); a_,b_=np.kron(k3*g5@Pm,I3),np.kron(k3*g5@Pp,I3)
def stops(H,hops):
    E=np.zeros((N+12*len(hops),)*2,complex); E[:N,:N]=H
    for m,(i,j) in enumerate(hops):
        e=N+12*m; E[i:i+12,j:j+12]=E[j:j+12,i:i+12]=0; E[e:e+12,e:e+12]=np.kron(g5,I3); E[i:i+12,e:e+12]=a_; E[e:e+12,i:i+12]=a_.conj().T; E[j:j+12,e:e+12]=b_; E[e:e+12,j:j+12]=b_.conj().T
    return E
t=np.repeat([s[3] for s in sites],12); nh=L**3; lo,hi,ze=np.where(t<0)[0],np.where(t>0)[0],np.r_[np.where(t==0)[0],np.arange(N,N+12*nh)]; own=np.r_[np.ones(N),np.zeros(12*nh)]
R=np.kron(np.eye(len(ze)//12),np.kron(g5@g[3],I3))
def sides(low,zero,up,M0,s):   # for H_W + i s: the cut's own matrix, what each side adds to it, and the sides' own determinants
    H,hops=build(low,zero,up,M0); X=stops(H,hops); M=X+1j*np.diag(s*own); A=lambda o:M[np.ix_(ze,o)]@inv(M[np.ix_(o,o)])@M[np.ix_(o,ze)]
    return H,X,M,M[np.ix_(ze,ze)],A(lo),A(hi),dd(M[np.ix_(lo,lo)])[1]+dd(M[np.ix_(hi,hi)])[1]
print("== 1. the cut")
full=np.vstack([u2,-u2]); allj=[(tuple(v),a) for v in full for a in (-1,-2) if a<0<a+v[3]]; check("C1 only the unit along the advance jumps the cut",set(v for v,_ in allj)=={(0,0,0,2)})
w=np.zeros(6)
for eps in (.2,.6,1.5):
    zero,A,B,C=Half(eps),Half(eps),Half(eps),Half(eps); s=.37; H,X,M,M0_,Al,Ah,l=sides(B,zero,A,.6,s); d0=dd(H+1j*s*np.eye(N)); d1=dd(M); w[0]=max(w[0],abs(d0[1]-d1[1])+abs(d0[0]-d1[0])); w[1]=max(w[1],abs(M[np.ix_(lo,hi)]).max()); w[2]=max(w[2],abs(l+dd(M0_-Al-Ah)[1]-d0[1]))
    w[3]=max(w[3],abs(sides(C,zero,A,.6,s)[5]-Ah).max()); w[4]=max(w[4],abs(sides(A,zero,B,.6,-s)[4]+R@Ah@inv(R)).max()); w[5]=max(w[5],abs(H[np.ix_(lo,hi)]).max())
check("C2 the stops change nothing: the same determinant, for SU(3) fields from weak to wild",w[0]<1e-10,"%.0e"%w[0])
check("C3 and nothing jumps any more",w[1]==0 and w[5]>.1,"coupling across the cut %.2f before, 0 after"%w[5])
check("C4 so with the cut given the two sides are independent: the whole is (below)(above)det(cut - A_below - A_above), and A_above does not move when the field below is changed",w[2]<1e-10 and w[3]==0,"%.0e"%w[2])
check("C5 and mirror images: A_below of a field is minus the mirror of A_above, with the pole's sign turned",w[4]<1e-14,"%.0e"%w[4])
print("== 2. the links")
lam=13.03/3; S=[su3(.8) for _ in range(40)]; G=np.array([[np.exp(lam*(np.trace(a.conj().T@b).real-3)) for b in S] for a in S]); e=np.linalg.eigvalsh(G)
gx,gw=np.polynomial.hermite.hermgauss(40); r=max(abs(np.prod([(gw*np.exp(2*gx*math.sqrt(lam)/2*z)).sum()/math.sqrt(math.pi) for z in np.r_[(a+b).real.ravel(),(a+b).imag.ravel()]])/np.exp(lam/4*(np.abs(a+b)**2).sum())-1) for a,b in zip(S[:6],S[6:12]))
check("C6 the triangles through a jump give exp(lambda Re tr A^+B), a positive kernel, and a number-valued matrix on the cut splits it exactly",e[0]>-1e-12 and r<1e-8,"least eigenvalue %.1e of %.1f; %.0e"%(e[0],e[-1],r))
print("== 3. where the wrong sign is")
def poles(n): th=(np.arange(n)+.5)*np.pi/(2*n); return np.tan(th),1/np.cos(th)**2/n
sj,wj=poles(2); G5=np.kron(np.eye(len(sites)),np.kron(g5,I3))
def least(Lg): Lg=Lg-Lg.real.mean(); G=np.exp(Lg); G=(G+G.conj().T)/2; d=np.sqrt(abs(np.diag(G))); return np.linalg.eigvalsh(G/np.outer(d,d))[0]
res=[]
for eps,M0 in ((.3,.6),(1.2,.6)):
    zero=Half(eps); hs=[Half(eps) for _ in range(12)]; ov=np.zeros((12,12),complex); B=np.zeros((12,12)); ref=Half(0.); b=np.zeros(12); 
    for i in range(12):
        for j in range(12):
            H,_=build(hs[i],zero,hs[j],M0); e,V=np.linalg.eigh(H); q=dd(np.eye(N)+G5@(V*sum(w_*e/(e*e+s*s) for w_,s in zip(wj,sj)))@V.conj().T); ov[i,j]=q[1]+1j*np.angle(q[0]); B[i,j]=sum(np.log(e*e+s*s).sum() for s in sj)
    vac=0.; own_=np.zeros(12)
    for s in sj:
        _,_,_,C0,_,Ar,_=sides(ref,zero,ref,M0,s); Arl=sides(ref,zero,ref,M0,s)[4]; vac-=2*dd(C0-Arl-Ar)[1]
        for j in range(12): _,_,M,_,_,Aj,_=sides(ref,zero,hs[j],M0,s); b[j]-=2*dd(C0-Arl-Aj)[1]; own_[j]-=2*dd(M[np.ix_(hi,hi)])[1]
    proj=b[:,None]+b[None]-vac+own_[:,None]+own_[None]; ratio=np.exp(proj+B); res.append((least(ov),least(-B),least(proj),ratio.min(),ratio.max())); print("   field strength %.1f: overlap %+.2f, hidden fields %+.2f; hidden fields with nothing in them at the cut %+.0e (%.2f to %.2f of the whole)"%(eps,*res[-1]))
check("C7 with different fields on the two sides the overlap's kernel is negative, and so is the hidden fields'",all(x[0]<-.03 and x[1]<-.2 for x in res))
check("C8 with no hidden quantum at the cut the hidden fields' kernel is one side times its mirror image, and positive",all(x[2]>-1e-9 for x in res))
def pairing(X,M): 
    up=[s for s in sites if s[3]>0]; f=lambda l:np.concatenate([np.arange(12*ix[s],12*ix[s]+12) for s in l]); Q=X[np.ix_(f(up),f([mir(s) for s in up]))]@np.kron(np.eye(len(up)),np.kron(M,I3)); h=np.linalg.norm(Q-Q.conj().T)/np.linalg.norm(Q); x=np.linalg.eigvalsh((Q+Q.conj().T)/2); return x[0]/abs(x).max(),h
r=[]
for eps in (0.,.4,.8):
    zero,A=Half(eps),Half(eps); H,_=build(A,zero,A,.6); e,V=np.linalg.eigh(H); f=lambda F:(V*F)@V.conj().T; r.append((pairing(inv(np.eye(N)+G5@f(np.sign(e))),g[3]),pairing(f(1/(e+1j*sj[0]))@G5,g[3])))
check("C9 one matter particle in a mirror-symmetric field: the overlap's has no wrong sign, one of the local form's heavy fields has. So the heavy matter quanta have to go as well, and they are over the same line (Step 2)",all(x[0][0]>-1e-9 and x[0][1]<1e-9 for x in r) and all(x[1][0]<-.02 for x in r),"overlap least %s; heavy field %s"%(", ".join("%+.0e"%x[0][0] for x in r),", ".join("%+.2f"%x[1][0] for x in r)))
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
