# test_808_the_number_at_the_wall: Opus 5.6's `o79c_the_number_at_the_wall.py` for note `o79` (working docs/current/opus_5.6_december_work/), promoted as the test canon cites (paths only changed).
#!/usr/bin/env python3
"""o79c. The number at the wall (row 163, P2 and W4): how much of a light quantum's weight the hidden partners take, at the wall's own couplings.
Exploration, 1 January 2027; not canon. One loop, overlap quarks on the Hurwitz lattice with every vertex kept, hidden partners in the loop; nothing fitted.

A level's norm is the slope of its inverse propagator. For a gluon that is (1/g^2) + (the quark loop's slope), which is gauge invariant. With n poles the
hidden partners can be counted on their own; their part grows as n and is cancelled by the heavy ends of the local fields, so only the whole is a number.
"""
import sys
import numpy as np, math
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
import numpy as np, math, os, sys, time
T38=os.path.join(os.path.dirname(os.path.abspath(__file__)),"test_738_the_hidden_partners_energy.py")
src=open(T38).read(); HERE=os.path.dirname(T38); G={"__file__":T38}; exec(open(os.path.join(HERE,"test_737_light_states_in_every_gauge_field.py")).read().split('print("== 1.')[0],G); g,g5=G["g"],G["g5"]; I4=np.eye(4)
blk=src[src.index('u=np.array([[2*(m==j)'):src.index('Dw=lambda p,M0')]; exec(blk)
gC={"electron singlet":.6/2.566,"lepton doublet":.75/3.974+.6/2.566/4,"down singlet":4/3/4.344+.6/2.566/9,"up singlet":4/3/4.344+.6/2.566*4/9,"quark doublet":4/3/4.344+.75/3.974+.6/2.566/36}
def grid(N,o3,o4): k3=2*np.pi*(np.arange(N)+o3)/N; k4=4*np.pi*(np.arange(2*N)+o4)/(2*N); return np.array(np.meshgrid(k3,k3,k3,k4,indexing="ij")).reshape(4,-1).T
def Hw(p,M0): c=np.exp(1j*p@u.T); return g5@((4-M0)*I4+np.einsum('ku,uab->kab',c,F)+np.einsum('ku,uab->kab',c.conj(),B))
def V1(p,k): e=np.exp(1j*p@u.T); ek=np.exp(1j*k@u.T); return 1j*np.einsum('ab,kubc->kuac',g5,np.einsum('ku,uab->kuab',e,F)-np.einsum('ku,uab->kuab',e.conj()*ek.conj(),B))     # p -> p+k
def W2(p): e=np.exp(1j*p@u.T); return -np.einsum('ab,kubc->kuac',g5,np.einsum('ku,uab->kuab',e,F)+np.einsum('ku,uab->kuab',e.conj(),B))
def dd1(f,fp,x,y): d=x[:,:,None]-y[:,None,:]; s=abs(d)<1e-7; return np.where(s,fp((x[:,:,None]+y[:,None,:])/2),(f(x)[:,:,None]-f(y)[:,None,:])/np.where(s,1,d))
def sgnf(n):
    if n is None: return np.sign,lambda x:0*x
    th=(2*np.arange(1,n+1)-1)*np.pi/4/n; w=1/np.cos(th)**2/n; s2=np.tan(th)**2; return (lambda x:(w*x[...,None]/(x[...,None]**2+s2)).sum(-1)),(lambda x:(w*(s2-x[...,None]**2)/(x[...,None]**2+s2)**2).sum(-1))
def pol(k,P,M0,n=None):   # Pi_uv(k) of one charged Dirac particle, per site; and the hidden partners' own part when n is finite
    k=np.broadcast_to(k,P.shape); q=P+k; f,fp=sgnf(n); e,U=np.linalg.eigh(Hw(P,M0)); d,X=np.linalg.eigh(Hw(q,M0)); v=V1(P,k); Vv=np.einsum('kia,kuij,kjb->kuab',X.conj(),v,U)              # <q|V_u(k)|p>
    Vb=Vv.conj().swapaxes(-1,-2)                                                                                                                                       # <p|V_u(-k)|q>
    w=np.einsum('kia,kuij,kjb->kuab',U.conj(),W2(P),U); l=dd1(f,fp,d,e); D1=Vv*l[:,None]; Dp=np.einsum('ab,kbc->kac',g5,U*f(e)[:,None,:])@U.conj().swapaxes(-1,-2)+I4; Dq=np.einsum('ab,kbc->kac',g5,X*f(d)[:,None,:])@X.conj().swapaxes(-1,-2)+I4
    Sp=U.conj().swapaxes(-1,-2)@np.linalg.inv(Dp)@g5@U; Sq=X.conj().swapaxes(-1,-2)@np.linalg.inv(Dq)@g5@X
    bub=np.einsum('kab,kubc,kcd,kvda->uv',Sp,D1.conj().swapaxes(-1,-2),Sq,D1,optimize=True)
    def sec(e,d,l,S,A,B_): # sum_abc S_ca A_ab B_bc f[ea,eb,ec]
        lab=l.swapaxes(1,2); x=e[:,:,None]-e[:,None,:]; s=abs(x)<1e-7; num=lab[:,:,None,:]-lab[:,None,:,:]; eb=d[:,None,None,:]; ea=e[:,:,None,None]
        sm=(fp(e)[:,:,None,None]*(ea-eb)-(f(e)[:,:,None,None]-f(d)[:,None,None,:]))/np.where(abs(ea-eb)<1e-7,np.inf,ea-eb)**2; t=np.where(s[...,None],sm,num/np.where(s,1,x)[...,None]); return np.einsum('kca,kuab,kvbc,kacb->uv',S,A,B_,t,optimize=True)
    q_=sec(e,d,l,Sp,Vb,Vv)+np.einsum('kab,kuba,kba->u',Sp,w,dd1(f,fp,e,e)).real*np.eye(12)
    # the term with the other order, p -> p-k -> p, is the same sum with k -> -k and u <-> v: add it from the q side
    Vq=Vv; lq=l.swapaxes(1,2); q2=sec(d,e,lq,Sq,Vv,Vb).T
    Pi=(-(q_+q2)+bub)/len(P)
    if n is None: return Pi,None
    s2=np.tan((2*np.arange(1,n+1)-1)*np.pi/4/n)**2; h=lambda x:(2*x[...,None]/(x[...,None]**2+s2)).sum(-1); hp=lambda x:(2*(s2-x[...,None]**2)/(x[...,None]**2+s2)**2).sum(-1)
    Hd=(np.einsum('kuab,kvba,kab->uv',Vb,Vv,dd1(h,hp,e,d),optimize=True)+np.diag(np.einsum('kuaa,ka->u',w,h(e))))/len(P); return Pi,Hd
def Qk(k):
    lk=lambda a,x:(lambda v:(v.__setitem__(a%12,np.exp(1j*k@x) if a<12 else -np.exp(1j*k@(x+w12[a]))),v)[1])(np.zeros(12,complex)); Q=np.zeros((12,12),complex)
    for a,b,c in tri: nn=lk(a,np.zeros(4))+lk(b,w12[a])+lk(c,w12[a]+w12[b]); Q+=.5*np.outer(nn.conj(),nn)
    return Q
w12=np.r_[u,-u]
g2={'colour':1/4.344,'weak':1/3.974,'hypercharge':1/2.566}; b=1/(12*math.pi**2)
def glu(N,M0,d=0):
    P=grid(N,.25,.25); k=np.array([2*np.pi/N,0,0,0]); pol_=np.array([0,0,1.,0])
    if d==1: k=np.array([2*np.pi/N,2*np.pi/N,0,0]); pol_=np.array([1,-1,0,0])/2**.5
    a=pol_@u.T*np.exp(1j*(u@k)/2); return np.linalg.norm(k),(a.conj()@pol(k,P,M0)[0]@a).real/(a.conj()@Qk(k)@a).real
def props(K):
    C=[]; 
    for k in K: e,V=np.linalg.eigh(Qk(k)); e[0]=np.inf; C.append((V/e)@V.conj().T)
    return np.array(C)
def quark(p4,K,Cs,M0):           # one-loop change of the overlap kernel at p = (0,0,0,p4), for each gluon line in Cs: tr(-i gamma4 .)/4 and tr/4
    p=np.array([0,0,0,p4]); Pp=np.broadcast_to(p,K.shape); f,fp=np.sign,lambda x:0*x; e,U=np.linalg.eigh(Hw(p[None],M0)); e,U=e[0],U[0]; q=Pp+K; d,X=np.linalg.eigh(Hw(q,M0)); V=np.einsum('kia,kuij,jb->kuab',X.conj(),V1(Pp,K),U); E=np.broadcast_to(e,d.shape)
    l=dd1(f,fp,d,E); D1=V*l[:,None]; Dq=np.einsum('ab,kbc->kac',g5,X*f(d)[:,None,:])@X.conj().swapaxes(-1,-2)+I4; S=X.conj().swapaxes(-1,-2)@np.linalg.inv(Dq)@g5@X
    lab=l.swapaxes(1,2); x=e[:,None]-e[None,:]; s=abs(x)<1e-7; num=lab[:,:,None,:]-lab[:,None,:,:]; ea=e[None,:,None,None]; eb=d[:,None,None,:]; df=f(ea)-f(eb); sm=-df/(ea-eb)**2; t=np.where(s[None,...,None],sm,num/np.where(s,1,x)[None,...,None])
    w=np.einsum('ia,uij,jb->uab',U.conj(),W2(p[None])[0],U)*dd1(f,fp,e[None],e[None])[0]; out=[]
    for C in Cs: M=np.einsum('kuv,kuba,kvbc,kacb->ac',C,V.conj(),V,t,optimize=True)+.5*np.einsum('kuu,uac->ac',C,w)-np.einsum('kuv,kuba,kbc,kvcd->ad',C,D1.conj(),S,D1,optimize=True); M=g5@U@(M/len(K))@U.conj().T; out.append((np.trace(-1j*g[3]@M).real/4,np.trace(M).real/4))
    D0=g5@(U*f(e))@U.conj().T+I4; return np.array([(np.trace(-1j*g[3]@D0).real/4,np.trace(D0).real/4)]+out)

k=np.array([.02,0,0,0]); a=np.array([0,0,1.,0])@u.T*np.exp(1j*(u@k)/2); P=grid(8,.25,.25); k8=np.array([2*np.pi/8,0,0,0]); Pi=pol(k8,P,1.5)[0]
check("C1 controls: the gauge action is k^2/2 per site, and the loop is exactly gauge invariant (every vertex is there)",abs((a.conj()@Qk(k)@a).real/2e-4-1)<1e-4 and np.abs(Pi@(np.exp(1j*u@k8)-1)).max()/np.abs(Pi).max()<1e-12)
x={M0:[glu(N,M0) for N in (12,16)] for M0 in (.5,.7,1.,1.5,1.94)}; sl={M:(v[1][1]-v[0][1])/math.log(v[0][0]**2/v[1][0]**2)/b for M,v in x.items()}
check("C2 control: at long wavelength it runs as one light Dirac particle, with no doubler and no hidden one left over",all(.84<sl[M]<1.05 for M in sl if M>=.7) and sl[1.94]>sl[1.]>sl[.7],"slope between k = 0.52 and 0.39, over 1/12 pi^2, M0 0.5 to 1.94: "+", ".join("%.2f"%s for s in sl.values()))
a=np.array([0,0,1.,0])@u.T*np.exp(1j*(u@k8)/2); gt=(a.conj()@Qk(k8)@a).real; f=lambda M:(a.conj()@M@a).real/gt; h={n:tuple(map(f,pol(k8,P,.7,n))) for n in (1,2,4,8,16)}; inf=f(pol(k8,P,.7)[0])
check("C3 the hidden partners counted on their own are not a number: their part grows as n, and the whole settles",all(abs(h[n][1]/n/h[16][1]*16-1)<.05 for n in h) and abs(h[16][0]-inf)<1e-5,"n = 1, 4, 16: hidden %.3f, %.3f, %.3f; whole %.5f, %.5f, %.5f"%(h[1][1],h[4][1],h[16][1],h[1][0],h[4][0],h[16][0]))
cap={M:v[1][1]+b*math.log(v[1][0]**2/.375**2) for M,v in x.items()}; wt={(M,n):1+3*g*cap[M] for M in cap if M>=.7 for n,g in g2.items()}
check("C4 a light gluon, W or B at the cap keeps its weight, all three generations in the loop, for every M0 from 0.7 to 1.94; longer waves keep more",all(1<v<1.03 for v in wt.values()),"from %.4f to %.4f"%(min(wt.values()),max(wt.values())))
hi={M0:glu(6,M0)[1] for M0 in (.5,.7,1.,1.5,1.94)}; low=min(1+3*g*v for v in hi.values() for g in g2.values()); check("C5 the partners do win above the cap and at small M0, by a percent or so; it would take a coupling squared some 80 times the wall's to bring the weight to zero",.98<low<1,"least %.4f, at M0 0.5 and k = 1.05; times %.0f"%(low,1/(1-low)))
q={}; 
for N in (4,6):
    K=grid(N,.5,.5); C=props(K)
    for M0 in (.7,1.,1.5,1.9):
        Cs=[C]
        if N==4: PP=grid(4,.25,.25); Cs+=[-C@np.array([pol(k,PP,M0)[0] for k in K])@C]
        r=quark(.05,K,Cs,M0)[:,0]; q[N,M0]=r/r[0]
wq={(M,n):1+gc*q[6,M][1] for M in (.7,1.,1.5,1.9) for n,gc in gC.items()}
check("C6 every light quark and lepton keeps its weight too, at one loop (Landau gauge, where it does not run)",all(1<v<1.35 for v in wq.values()) and all(abs(q[4,M][1]/q[6,M][1]-1)<.02 for M in (.7,1.,1.5,1.9)),"from %.3f to %.3f; the quark doublet %.3f at M0 0.7, %.3f at 1.5"%(min(wq.values()),max(wq.values()),wq[.7,"quark doublet"],wq[1.5,"quark doublet"]))
pr={M:3*q[4,M][2]*(4/3/4.344**2+.75/3.974**2+.6/36/2.566**2) for M in (.7,1.,1.5,1.9)}
check("C7 a quark making a pair by exchange, light pairs and hidden ones together: a part in a thousand, and it adds",all(0<v<2e-3 for v in pr.values()),"; ".join("M0 %.1f: %.4f"%x for x in pr.items()))
print("%d/%d pass"%(sum(ok),len(ok)))
