#!/usr/bin/env python3
"""test_735 (o34): the lattice sum with the leaf in it (row 163; Jay, 26 December: "You can try it now"). Canon since 27 December 2026 (row 163, §109.4). (The partner's energy sits at a point: canon's node, see o37.)

o33 put two rules in by hand: each configuration has its own leaf, and past the density cap there is none. Here they are
looked for in the sum itself, canon's one measure int Df DPhi e^{-S[f,Phi]} with the leaf's kernel sigma delta + T[Phi]
(Theorem 34k.10, Proposition 34k.1), the walled modes, and the advance left exact (Route 2, Remark 34j.7).

1. The determinant. For ANY leaf and ANY gauge field, det D_ov = det(local fields) / prod_s det(H_W^2 + s^2). The
   overlap's sign function is a sum of simple poles, so this is algebra. The bottom factors are commuting fields that
   step from one layer to the next: they have configurations, and their lightest state is the regulator's partner E_b.
2. The leaf over one partner. A partner of energy E at a point changes the advance stiffness to sigma(1 - c|g><g|),
   c = (8/3)E/Lambda, g the walled mode peaked on it. The leaf is then a set of coupled oscillators, solved exactly.
   For a partner that moves, x is a label in the leaf's part and its kinetic term only adds, so the energy found here
   is a lower bound for every state with one partner in it, spread out or not.
3. The reflected sum with the leaf integrated, on the lattice's own half steps.
Units: 1/Lambda = 1; sigma scales out of part 2.
"""
import numpy as np, math
from scipy.optimize import brentq
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""))
rng=np.random.default_rng(34)
print("== 1. the determinant and its hidden fields, on any leaf")
s_=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
g=[np.block([[np.zeros((2,2)),-1j*x],[1j*x,np.zeros((2,2))]]) for x in s_]+[np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])]; g5=g[0]@g[1]@g[2]@g[3]
u2=[[2*(m==j) for j in range(4)] for m in range(4)]+[[(-1 if b>>j&1 else 1) for j in range(3)]+[1] for b in range(8)]
def HW(M0,lapse,links,L=2,N4=4):
    V=L**3*N4; H=np.zeros((4*V,4*V),complex); ix=lambda t,z,y,x:((t*L+z)*L+y)*L+x
    for t in range(N4):
        for z in range(L):
            for y in range(L):
                for x in range(L):
                    a=ix(t,z,y,x)
                    for u,v in enumerate(u2):
                        o=t&1; tt=t+v[3]; sg=-1. if tt>=N4 else 1.; tt%=N4; c=[]
                        for A,j in((x,0),(y,1),(z,2)):
                            b=(2*A+o+v[j]-(tt&1))//2; sg*=-1. if b>=L or b<0 else 1.; c.append(b%L)
                        n=ix(tt,c[2],c[1],c[0]); w=.5*(lapse[a]+lapse[n]); G=sum(v[j]/2*g[j] for j in range(4))
                        B=g5@(G-np.eye(4))/6*w*sg*np.exp(1j*links[a,u]); H[4*a:4*a+4,4*n:4*n+4]+=B; H[4*n:4*n+4,4*a:4*a+4]+=B.conj().T
    return H+np.kron(np.eye(V),(4-M0)*g5),np.kron(np.eye(V),g5)
worst=0; conv=[]
for t in range(6):
    V=32; H,G5=HW(.58,1-.5*rng.random(V)*(t>0),rng.normal(size=(V,12))*(.6 if t>1 else 0)); n=4*V; I=np.eye(n)
    e,U=np.linalg.eigh(H); direct=np.linalg.slogdet(I+G5@(U*np.sign(e))@U.conj().T)
    for N in (4,16):
        th=(np.arange(N)+.5)*np.pi/(2*N); sj,wj=np.tan(th),1/np.cos(th)**2/N
        rat=np.linalg.slogdet(I+G5@(U*sum(w*e/(e*e+s*s) for w,s in zip(wj,sj)))@U.conj().T)
        # local form: psi with two fields per pole, each stepping by H itself. Eliminate them one at a time (Schur), so the big determinant is a product
        S=I.copy().astype(complex); top=0j; bot=0.
        for w,s in zip(wj,sj):
            for sg in (1,-1): Mx=H+1j*sg*s*I; S=S+w/2*G5@np.linalg.inv(Mx); a=np.linalg.slogdet(Mx); top+=a[1]+np.log(a[0])
            bot+=np.log(e*e+s*s).sum()
        a=np.linalg.slogdet(S); loc=a[1]+np.log(a[0])+top-bot; worst=max(worst,abs(np.exp(loc-rat[1])/rat[0]-1))
        if N==16: conv.append(abs(rat[1]-direct[1]))
check("L1 the determinant is the local fields' over the hidden fields', for six leaves and gauge fields",worst<1e-7,"worst %.0e; 16 poles against the exact sign function: %.0e"%(worst,max(conv)))
# on the leaf at rest (q = 0), k4 = iE: H_W^2 = W^2 - Sh^2, the three in-leaf axis pairs giving the constant 1
W=lambda E,M:3-M-(math.cosh(E)+8*math.cosh(E/2))/3; Sh=lambda E:(math.sinh(E)+4*math.sinh(E/2))/3
def Es(s,M):   # lightest state of the field with pole s: W^2 + s^2 = Sh^2
    f=lambda E:W(E,M)**2+s*s-Sh(E)**2; x=np.linspace(1e-6,3,30001); y=np.array([f(q) for q in x]); i=np.where((y[:-1]>0)&(y[1:]<=0))[0]
    return brentq(f,x[i[0]],x[i[0]+1]) if len(i) else None
print("== 2. the leaf over one partner")
nk=80; u,wu=np.polynomial.legendre.leggauss(nk); k,wk=(u+1)/2,wu/2; gv=math.sqrt(3)*k*np.sqrt(wk)
def share_op(E,reach):
    if reach==0: return 8*E/3*np.outer(gv,gv)
    r=np.linspace(0,14*reach,3000); d=np.exp(-2*r/reach)*r*r; d/=np.trapezoid(d,r); j=np.sinc(np.outer(k,r)/np.pi); return 8*E/3*np.trapezoid(j[:,None,:]*j[None,:,:]*d,r,axis=2)*np.outer(gv,gv)
def rise(C):   # half the sum of the leaf's frequencies, with the partner less without
    m,v=np.linalg.eigh(np.eye(nk)-C)
    if m[0]<=0: return None
    A=(v/np.sqrt(m))@v.T; return .5*(np.sqrt(np.linalg.eigvalsh((A*k*k)@A.T)).sum()-k.sum())
for E in (.001,.1,.3,.36,.37,.374,.3749): print("   E = %.4f: share %.4f, the leaf adds %.3f, total/E %.3f"%(E,8*E/3,rise(share_op(E,0)),1+rise(share_op(E,0))/E))
check("L2 every light mass is multiplied by one and the same number, 3/2: a change of unit",abs(rise(share_op(1e-5,0))/1e-5-.5)<1e-3 and abs(rise(share_op(1e-3,0))/1e-3-.5)<2e-3)
a=[rise(share_op(.375*(1-x),0))*math.sqrt(x) for x in (1e-4,1e-6,1e-8)]
check("L3 at the cap the energy goes to infinity, as (1/2) sqrt(3/5) / sqrt(1 - share)",abs(a[2]-.5*math.sqrt(.6))<1e-3,"%.4f against %.4f"%(a[2],.5*math.sqrt(.6)))
check("L4 past it there is no leaf: the stiffness has a negative direction and no oscillator",rise(share_op(.376,0)) is None and rise(share_op(.8,1/.8)) is None and rise(share_op(.7,1/.7)) is not None)
print("== 3. the reflected sum with the leaf integrated")
def weight(C,steps,eps,flat=False):   # vacuum leaf, partner present for `steps` steps of length eps, vacuum leaf
    I=np.eye(nk); M=I-C; al=np.sqrt(k*k+eps**2*k**4/4); A=np.diag(al); lg=0.; V=np.diag(k*k); D0=1/eps+eps*k*k/2
    m=np.linalg.eigvalsh(M)
    if m[0]<=0 and not flat: return 0.
    for _ in range(steps):
        Q=M/eps+eps*V/2+A; q=np.linalg.eigvalsh(Q)
        if q[0]<=0: return float("nan")
        lg+=-.5*np.log(q).sum()+.5*np.log(D0+al).sum()+(0 if flat else .5*np.log(m).sum()); A=M/eps+eps*V/2-M/eps@np.linalg.solve(Q,M/eps)
    return math.exp(lg-.5*np.linalg.slogdet((A+np.diag(al))/2)[1]+.5*np.log(al).sum())
C=share_op(.3,0); r=math.log(weight(C,64,1/8)/weight(C,72,1/8)); r2=math.log(weight(C,256,1/32)/weight(C,288,1/32))
check("L5 the step-by-step sum gives the energies of part 2",abs(r2-rise(C))<3e-3,"%.4f at 1/8 step, %.4f at 1/32, exact %.4f"%(r,r2,rise(C)))
Es_=(.05,.2,.3,.36,.374,.37499,.3749999,.376,.631,1.103,1.262); w=[weight(share_op(E,0),1,.5) for E in Es_]; w2=[weight(share_op(E,0),2,.5) for E in Es_]
print("   E_b            "+" ".join("%8.7g"%E for E in Es_)); print("   weight, 1 half step "+" ".join("%.1e"%x for x in w)); print("   weight, 1 step      "+" ".join("%.1e"%x for x in w2))
check("L6 the wrong-sign state's weight falls to zero AT the cap, by itself, on the lattice's own half steps",all(x>y for x,y in zip(w[:7],w[1:7])) and abs(w[6]/w[5]*math.sqrt(100)-1)<.05 and abs(w2[6]/w2[5]*100-1)<.05 and max(w[7:])==0,"as sqrt(1 - share) over a half step, 1 - share over a step")
nl,nx,no=8,16,14; el=.05+.06*np.arange(nl); Lm=rng.normal(size=(no,nl)); Rm=rng.normal(size=(no,nx))
least=[np.linalg.eigvalsh((Lm*np.exp(-el))@Lm.T-math.exp(-2*E)*weight(share_op(E,0),2,.5)**2*Rm@Rm.T)[0] for E in Es_]
print("   Gram's least eigenvalue "+" ".join("%+.0e"%x for x in least))
check("L7 the tuned Gram: negative below the cap, shrinking to nothing at it, not negative beyond",max(least[:5])<-1e-7 and all(x<y for x,y in zip(least[:6],least[1:6])) and min(least[6:])>-1e-9)
f=[weight(share_op(E,0),2,.5,True) for E in (.2,.3,.36,.374)]; fp=weight(share_op(.376,0),2,.5,True)
check("L8 what the measure does: leave out its own factor (o33's one-step integral) and the weight grows instead, and the sum runs on past the cap",f[0]<f[1]<f[2]<f[3] and fp>f[3],", ".join("%.2f"%x for x in f+[fp]))
x=np.linspace(-7,7,561); h=x[1]-x[0]; tr=lambda M:np.sort(np.linalg.eigvalsh(np.exp(-M*(x[:,None]-x[None])**2/2-.25*(x[:,None]**2+x[None]**2))*h))
check("L9 but past the cap that sum's own leaf steps are not positive, whatever the matter's sign: nothing there can be reconstructed",tr(-.2)[0]<-.1 and tr(.2)[0]>-1e-9,"least eigenvalue of a leaf step %.2f at share 1.2, %.0e at share 0.8"%(tr(-.2)[0],tr(.2)[0]))
eb=[Es(0,M) for M in (.3,.45,.58)]; hv=[Es(q,.45) for q in (.02,.05,.1)]
check("L10 the hidden fields' lightest state is o27's partner, at the pole s = 0, and the other poles' are heavier",max(abs(a-b) for a,b in zip(eb,(.3617,.6313,1.1033)))<2e-3 and eb[1]<hv[0]<hv[1]<hv[2],"%.3f, %.3f, %.3f; then %.4f, %.4f, %.4f"%(*eb,*hv))
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
