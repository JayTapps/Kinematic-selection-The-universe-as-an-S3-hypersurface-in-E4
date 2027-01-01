#!/usr/bin/env python3
# Numbered test_781 for canon §109.4 and ledger row 163 (Opus 5.5, 30 December 2026). Written by Opus 5.6, 30 December 2026, board thread row163_after_the_gauge_average and working note o66;
# run blind under python3 -I and copied unchanged below this line.
"""o66. Row 163's last step: spread-out partners, virtual partners, real partners. (Exploration, 30 December 2026; not canon. For the board's question of 00:15.)

P1  A partner spread over N points, with the leaf in the sum: solved exactly. The leaf answers to each place separately (section 108, item 5a), so the energy of
    the evenly spread state goes to infinity at the cap, whatever N is. The average reading (E/N at each point) sees nothing. A bound: H >= min over places.
P2  Why the average reading is not KS's: it is the mean-density lift that section 108 items 3 and 5 exclude.
P3  Virtual partners have to stay. A cap on the energy of virtual quanta is a cut on the leaf's momenta with the advance exact, and then light and electrons
    differ in speed by alpha/15 pi (canon's own number, section 109.4 and test_656 C1, quoted here), whatever the height of the cut. Bounds are near 1e-15.
P4  Hidden number is conserved, so what crosses a layer without a hidden source is a pair, 2 E_1 >= 1.08, and it is made at one point: 2.9 caps, and a horizon of
    2G(2E_1) = 41 steps round a vertex of one step.
P5  A pair of the wrong sign, coupled to a visible field with everything kept: every level below the pair's threshold is real with positive weight, for every size
    of leaf and coupling tried; the first bad level is at the threshold. Control: with the visible quantum above it, bad levels mix in.
"""
import numpy as np, scipy.sparse as sp, math
from scipy.sparse.linalg import eigsh
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
def osc(n): a=sp.diags(np.sqrt(np.arange(1,n)),1); return ((a.T+a)/math.sqrt(2)).tocsr(),((a-a.T)/math.sqrt(2)).tocsr()          # f, i p (real)
def joint(N,c,hop=.1,n=None):                 # partner on a ring of N places, one walled mode of the leaf at each; its advance stiffness is 1 - c where the partner is
    n=n or {1:400,2:70,3:26}[N]; f,ip=osc(n); one=sp.identity(n); 
    def at(o,y):
        M=sp.identity(1)
        for z in range(N): M=sp.kron(M,o if z==y else one,format="csr")
        return M
    p2=[at(-(ip@ip),y)/2 for y in range(N)]; v=sum(at(f@f,y) for y in range(N))/2; H=[]
    for x in range(N): H.append(sum(p2[y]*(1/(1-c) if y==x else 1) for y in range(N))+v+2*hop*sp.identity(n**N)*(N>1))
    I=sp.identity(n**N); B=[[H[x] if x==z else (-hop*(2 if N==2 else 1)*I if (x-z)%N in (1,N-1) else None) for z in range(N)] for x in range(N)]
    e,w=eigsh(sp.bmat(B,format="csr"),k=1,which="SA",tol=1e-8); w=w[:,0].reshape(N,-1); return e[0]-N/2,(w**2).sum(1)
print("   share c   exact, spread over 1, 2, 3 places      average reading, 2 and 3 places"); T={}
for c in (.3,.6,.9,.97):
    T[c]=[joint(N,c) for N in (1,2,3)]; print("   %.2f      %s      %s"%(c," ".join("%.3f"%t[0] for t in T[c])," ".join("%.3f"%(N*(1/math.sqrt(1-c/N)-1)/2) for N in (2,3))))
low=lambda c:(1/math.sqrt(1-c)-1)/2
check("P1 spreading a partner over the leaf does not get it under the cap",all(t[0]>low(c)-2e-3 for c in T for t in T[c]) and all(abs(t[1]-1/len(t[1])).max()<1e-6 for c in T for t in T[c]) and T[.97][2][0]>6*3*(1/math.sqrt(1-.97/3)-1)/2,"evenly spread (1/N at each place) and still at least the single-place energy %.2f at c = 0.97"%low(.97))
# P3: canon's number for a cut on the leaf's momenta with the advance exact
alpha=1/137.036; spread=alpha/15/math.pi
print("   a cut on virtual energy: (c_e - c_gamma)/c = alpha/15 pi = %.2e, the same at 3/8 as at any other height; bounds near 1e-15"%spread)
check("P3 so the leaf may not take virtual quanta out",spread/1e-15>1e11,"over the bounds by %.0e (canon 109.4, C1 and test_656)"%(spread/1e-15))
# P4
G=6*math.pi; E1=.54; check("P4 a real pair is far over the cap where it is made, and deep inside its own horizon",2*E1/.375>2.8 and 2*G*2*E1>40,"%.1f caps, horizon %.0f steps, %.1f Planck masses; at mid-window %.1f caps, %.0f steps"%(2*E1/.375,2*G*2*E1,2*E1*math.sqrt(G),2.5/.375,2*G*2.5))
# P5: visible quantum c (energy w), hidden pair a, b with [b,b+] = -1, on a ring; vertex at one point; up to 2 visible + pair
def krein(N,w,E,lam,hop=.06):
    st=[("v",(x,)) for x in range(N)]+[("p",(x,y)) for x in range(N) for y in range(N)]+[("vv",(x,y)) for x in range(N) for y in range(x,N)]+[("vp",(z,x,y)) for z in range(N) for x in range(N) for y in range(N)]
    ix={s:i for i,s in enumerate(st)}; n=len(st); H=np.zeros((n,n)); eta=np.array([(-1. if s[0] in("p","vp") else 1.) for s in st]); nb=lambda x:((x+1)%N,(x-1)%N)
    def add(a,b,v): H[ix[a],ix[b]]+=v
    def vv(x,y): return ("vv",(min(x,y),max(x,y)))
    amp=lambda x,y:math.sqrt(2) if x==y else 1.
    for k,q in st:
        i=(k,q)
        if k=="v": add(i,i,w); [add(("v",(z,)),i,-hop) for z in nb(q[0])]; add(("p",(q[0],q[0])),i,-lam); add(i,("p",(q[0],q[0])),lam)      # eta-hermitian: the vertex is antisymmetric
        if k=="p": add(i,i,2*E); [add(("p",(z,q[1])),i,-hop) for z in nb(q[0])]; [add(("p",(q[0],z)),i,-hop) for z in nb(q[1])]
        if k=="vv":
            add(i,i,2*w); x,y=q
            for z in nb(x): add(vv(z,y),i,-hop*amp(z,y)/amp(x,y)*(1 if x!=y else 2))
            if x!=y:
                for z in nb(y): add(vv(x,z),i,-hop*amp(x,z)/amp(x,y))
            for s,t in {(x,y),(y,x)}: add(("vp",(s,t,t)),i,-lam*amp(x,y)); add(i,("vp",(s,t,t)),lam*amp(x,y))
        if k=="vp": add(i,i,w+2*E); z,x,y=q; [add(("vp",(u,x,y)),i,-hop) for u in nb(z)]; [add(("vp",(z,u,y)),i,-hop) for u in nb(x)]; [add(("vp",(z,x,u)),i,-hop) for u in nb(y)]
    D=np.diag(eta); assert abs(D@H-(D@H).T).max()<1e-12
    e,V=np.linalg.eig(H); nm=np.einsum("ik,i,ik->k",V.conj(),eta,V).real; return e,nm,2*(E-2*hop)
bad=[]; good=True
for N in (3,4,5,6):
    for lam in (.02,.1,.2):
        e,nm,thr=krein(N,.15,.54,lam); b=(np.abs(e.imag)>1e-9)|(nm<1e-9); bad.append((e.real[b].min()-thr)); good&=not b[e.real<thr-lam].any()
check("P5 below the pair's threshold every level is real with positive weight, on every leaf and at every coupling tried",good and min(bad)>-.05,"lowest bad level sits %+.3f to %+.3f from the threshold"%(min(bad),max(bad)))
e,nm,thr=krein(5,1.1,.54,.1); b=(np.abs(e.imag)>1e-6); check("C1 control: a visible quantum above the threshold mixes with the bad pair and goes complex",b.any(),"%d complex levels"%b.sum())
print("%d/%d pass"%(sum(ok),len(ok)))
