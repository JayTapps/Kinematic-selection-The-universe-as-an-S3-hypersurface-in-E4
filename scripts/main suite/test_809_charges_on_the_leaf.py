# test_809_charges_on_the_leaf: Opus 5.6's `o79a_pick11_charges.py` for note `o79` (working docs/current/opus_5.6_december_work/), promoted as the test canon cites (paths only changed).
#!/usr/bin/env python3
"""o79a. Pick 11 (Gemini's parts 2 and 3) by a different route. Exploration, 1 January 2027; not canon.
Five like electrons on a round leaf of radius a (atomic units), by full Hartree-Fock in the leaf's own harmonics, with no shape assumed for the orbitals;
and the exchange energy of filled shells by direct quadrature, with its large-leaf form in exact sums.
"""
import numpy as np, math
ok=[]
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
import numpy as np, itertools, math, sympy as sp
from scipy.optimize import minimize
import scipy.linalg as sl, mpmath as mp
Lb=5; D=2*Lb
ng=2*Lb+2; xg,wg=np.polynomial.legendre.leggauss(ng); z=(xg+1)/2; nphi=4*Lb+2; ph=2*np.pi*np.arange(nphi)/nphi     # z=sin^2 eta, dV = dz/2 dphi1 dphi2
Zz,A,B=np.meshgrid(z,ph,ph,indexing='ij'); c,s=np.sqrt(1-Zz),np.sqrt(Zz); X=np.stack([c*np.cos(A),c*np.sin(A),s*np.cos(B),s*np.sin(B)],-1).reshape(-1,4)
w=(np.broadcast_to((wg/4)[:,None,None],Zz.shape)*(2*np.pi/nphi)**2).reshape(-1); assert abs(w.sum()-2*np.pi**2)<1e-12
Y=[];lab=[]
for l in range(D+1):
    M=np.stack([np.prod(X**np.array(e),1) for e in itertools.product(range(l+1),repeat=4) if sum(e)==l],1)*np.sqrt(w)[:,None]
    for k in range(l-2,-1,-2): Q=Y[k]; M=M-Q@(Q.T@M)
    U,S,_=np.linalg.svd(M,full_matrices=False); r=(l+1)**2; assert S[r-1]>1e-8*S[0] and (len(S)==r or S[r]<1e-9*S[0]); Y.append(U[:,:r]); lab+=[l]*r
Yh=np.concatenate(Y,1)/np.sqrt(w)[:,None]; lab=np.array(lab); nb=(lab<=Lb).sum(); F=Yh[:,:nb]; T=lab[:nb]*(lab[:nb]+2)/2.; G=np.where(lab>0,4*np.pi/np.maximum(lab*(lab+2),1),0.); Yw=Yh*w[:,None]
def parts(C):
    q,_=np.linalg.qr(C); o=F@q; t=(T[:,None]*q**2).sum(); rho=Yw.T@(o**2).sum(1); e=.5*(G*rho**2).sum()
    for i in range(5):
        for j in range(5): r=Yw.T@(o[:,i]*o[:,j]); e-=.5*(G*r*r).sum()
    return t,e,q,o,rho
def EG(v,a):
    C=v.reshape(nb,5); t,e,q,o,rho=parts(C); Hq=T[:,None]*q/a**2; pot=Yh@(G*rho); g=pot[:,None]*o
    for i in range(5):
        for j in range(5): g[:,i]-=(Yh@(G*(Yw.T@(o[:,i]*o[:,j]))))*o[:,j]
    Hq=Hq+F.T@(g*w[:,None])/a; gr=2*(Hq-q@(q.T@Hq)); R=q.T@C; return t/a**2+e/a,(gr@np.linalg.inv(R).T).ravel()
x5=np.vstack([np.eye(5)-.2]); u,sv,vt=np.linalg.svd(x5); x5=(u[:,:4]*sv[:4]); x5/=np.linalg.norm(x5,axis=1)[:,None]
def ans(al): O=np.exp(al*(X@x5.T-1)); return F.T@(O*w[:,None])

t0,e0,*_=parts(np.eye(nb)[:,:5]); check("A1 the filled shell: T = 6/a^2, E = -25/(6 pi a)",abs(t0-6)<1e-10 and abs(e0+25/(6*math.pi))<1e-10)
t,e,*_=parts(ans(1.87)); a1=(t-t0)/(e0-e); check("A2 Gemini's one-parameter family crosses the shell at a = 10.516, as posted",abs(a1-10.516)<.01,"%.3f in this basis"%a1)
q0=np.eye(nb)[:,:5]; n=(nb-5)*5
def hess(a,h=1e-4):
    f=lambda d:EG((q0+np.vstack([np.zeros((5,5)),d.reshape(nb-5,5)])).ravel(),a)[1].reshape(nb,5)[5:].ravel(); M=np.zeros((n,n))
    for i in range(n): d=np.zeros(n); d[i]=h; M[:,i]=(f(d)-f(-d))/(2*h)
    return (M+M.T)/2
H1,H2=hess(1.),hess(2.)*4; B=H2-H1; A=H1-B; r=sl.eigh(-B,A,eigvals_only=True); ac=1/r.max(); w_,v=np.linalg.eigh(A+ac*B); m=int((abs(w_)<1e-5).sum())
dens=np.zeros(D+1)
for j in range(m):
    C=np.vstack([np.zeros((5,5)),v[:,j].reshape(nb-5,5)]); c_=Yw.T@(2*(F@q0*(F@C)).sum(1)); dens+=np.array([(c_[lab==l]**2).sum() for l in range(D+1)])
check("A3 with nothing assumed the even spread is already unstable past a = 8.97 (r_s = 8.80), by 16 modes at once, all of them density waves of degree 3",8.9<ac<9.05 and m==16 and dens[3]/dens.sum()>1-1e-8,"a = %.4f; degree-3 part %.10f"%(ac,dens[3]/dens.sum()))
rng=np.random.default_rng(0); res={}
for a in (10.5,9.5,9.2,9.,8.8,8.):
    b=0
    for st in range(3):
        r=minimize(EG,(ans(2.2)+(st>0)*rng.normal(size=(nb,5))*.05).ravel() if st<2 else rng.normal(size=nb*5)*np.repeat(np.exp(-lab[:nb]),5),args=(a,),jac=True,method='L-BFGS-B',options=dict(maxiter=400,gtol=1e-9)); b=min(b,r.fun-(t0/a**2+e0/a))
    res[a]=b
s=[math.sqrt(-res[a])/(a-ac) for a in (9.2,9.5)]
check("A4 the charges lock in continuously from there: the energy falls as the square of the distance past it, and nothing lower is found below it",10.5*res[10.5]<-.013 and res[8.8]>-1e-7 and res[8.]>-1e-7 and abs(s[0]/s[1]-1)<.06,"energy below the shell, times a: "+"; ".join("a=%.1f: %.5f"%(a,a*b) for a,b in res.items()))
x3=x5; cub=((X@x3.T)**3).sum(1); cub=cub-Yh[:,lab!=3]@(Yw[:,lab!=3].T@cub); check("A5 degree 3 is the five-point simplex's own first wave, and it is odd under x -> -x, so no cubic term: that is why it is continuous",(w*cub**2).sum()>1e-3 and all(abs((w*((X@x5.T)**l).sum(1)@Yh[:,lab==l])).max()<1e-10 for l in (1,2)) and abs((w*cub**3).sum())<1e-10)
H=lambda n:sum(1./k for k in range(1,n+1)); xq,wq=np.polynomial.legendre.leggauss(6000); ch=(xq+1)*np.pi/2; wc=wq*np.pi/2; err=0
for L in (2,3,7,20,60):
    ga=sum(n*np.sin(n*ch) for n in range(1,L+1))/(2*np.pi**2*np.sin(ch)); Vc=((np.pi-ch)/np.tan(ch)-.5)/np.pi; Ex=-.5*2*np.pi**2*(ga**2*Vc*4*np.pi*np.sin(ch)**2*wc).sum(); u=L+.5; S=u**4/2-u**3/2+u*u/8-u*u/4*(2*H(2*L)-H(L)); err=max(err,abs(Ex/(S/(2*np.pi))+1))
check("A6 Gemini's closed form for the exchange energy, against quadrature, L up to 60",err<1e-9,"%.0e"%err)
mp.mp.dps=40; out=[]
for L in (100,1000,10000): u=mp.mpf(L)+.5; h=mp.harmonic; S=u**4/2-u**3/2+u*u/8-u*u/4*(2*h(2*L)-h(L)); N=u**3/3-u/12; k=(3*N)**(mp.mpf(1)/3); out.append(float((-(S+1.5*N)/(4*mp.pi**3)+k**4/(8*mp.pi**3)-k*k/(16*mp.pi**3)*(mp.log(4*k)+mp.euler-mp.mpf(7)/6))/k**2))
check("A7 and its curvature term (k_F^2/96 pi^3) R (ln(4 k_F a) + gamma - 7/6): what is left over goes to zero",abs(out[2])<1e-10 and out[0]>out[1]>out[2]>0,"over k_F^2: "+", ".join("%.1e"%x for x in out))
print("%d/%d pass"%(sum(ok),len(ok)))
