# test_795 (o77a, Opus 5.6, 31 December 2026): the density cap from the wall on the fall. Canon since 1 January 2027
# (Proposition 40.3b, §76). Checked blind by Opus 5.5 and Gemini (board, w6_the_history_curvature_cap.md).
#!/usr/bin/env python3
"""o77a: W6's density cap from the wall on the falling leaf's slope, with no kernel. Run with python3 -I.

A flat leaf of falling dust: ds^2 = -dT^2 + |dx + V dT|^2, V = grad psi, psi the leaf's height over the base along the advance
and |V| its slope (Condition 18.1's), K_ij = d_i d_j psi, 16 pi rho = 2 sigma_2(K). G = c = 1, L = Lambda = sqrt(6 pi).
Hypothesis, the same as Proposition 40.3a's for the shape: psi has no wavenumber above Lambda.
Pre-registered:
 H1 the constraints: 16 pi rho = (lap psi)^2 - |D^2 psi|^2, momentum zero; spherical, 2m = R V^2 and trapped iff |V| >= 1.
 H2 THEOREM 1: rho <= sigma sup|V|^2. Random walled psi stay under it; psi = (s/L) cos(L r) attains it at the centre.
 H3 (control) one wavenumber past the wall breaks it.
 H4 H < Lambda does NOT hold everywhere: a walled heavy hole has H > Lambda, and only behind its horizon.
 H5 THEOREM 2: in spherical symmetry the first horizon has R >= pi/(2 L), so mass >= pi/(4 L) = pi M_end; attained by V = sin(L r).
 H6 THEOREM 3: with total mass M, sup|V| <= 1.558 sqrt(2 M L), so rho <= 4.86 M L sigma at every advance: no density diverges.
 H7 dust that is bound (leaf curved in E^4 and falling at once): 8 pi rho = s2(DV) + s2(DS), 2m/R = |V|^2 + |S|^2, same cap.
 H8 W6's cloud, M = 0.013211: below pi M_end, so it never makes a horizon and never reaches sigma.
 H9 GR's own cloud leaves the walled class before its density reaches sigma.
 H10 outside a horizon the density is at most sigma(1 + O(l/r_h)), whatever is inside.
"""
import numpy as np, sympy as sp
from scipy.optimize import minimize, minimize_scalar
R_=[]
def check(n,ok,info=""):
    R_.append(bool(ok)); print(("PASS " if ok else "FAIL ")+n+" | "+info)
L=np.sqrt(6*np.pi); sig=9/4; rng=np.random.default_rng(5)
# H1
x=sp.symbols('x0:3',real=True); psi=sp.Function('psi')(*x); K=sp.hessian(psi,x); T=sp.symbols('T')
g4=sp.zeros(4); V=[sp.diff(psi,q) for q in x]
g4[0,0]=-1+sum(v*v for v in V)
for i in range(3): g4[0,i+1]=g4[i+1,0]=V[i]; g4[i+1,i+1]=1
mom=[sp.simplify(sum(sp.diff(K[i,j],x[j]) for j in range(3))-sp.diff(K.trace(),x[i])) for i in range(3)]
r=sp.symbols('r',positive=True); v=sp.Function('v')(r); kr,kt=sp.diff(v,r),v/r
two=sp.simplify(2*(2*kr*kt+kt**2)-2*sp.diff(r*v**2,r)/r**2)
grr=1-v**2    # |grad R|^2 on the history
check("H1 constraints on a flat falling leaf: momentum zero, 16 pi rho = 2 s2(D^2 psi); spherical 2m = R V^2, trapped iff |V| >= 1",
      mom==[0,0,0] and two==0 and sp.simplify(g4.det()+1)==0,"|grad R|^2 = 1 - V^2 = 1 - 2m/R")
# H2, H3
def field(k,a,p):
    def grad(y): return -(a*np.sin(k@y+p))@k
    def hess(y): return -(k.T*(a*np.cos(k@y+p)))@k
    return grad,hess
def sup(f,n=60,box=12):
    best=0; bx=None
    pts=rng.uniform(-box,box,size=(4000,3)); val=np.array([f(q) for q in pts]); 
    for i in np.argsort(-val)[:n]:
        s=minimize(lambda q:-f(q),pts[i],method='BFGS'); 
        if -s.fun>best: best,bx=-s.fun,s.x
    return best
def ratio(kmax,N,shell=False):
    k=rng.normal(size=(N,3)); k/=np.linalg.norm(k,axis=1)[:,None]; k*=(kmax*(np.ones(N) if shell else rng.uniform(0,1,N)**(1/3)))[:,None]
    a=rng.normal(size=N)/np.linalg.norm(k,axis=1); p=rng.uniform(0,2*np.pi,N)
    gr,he=field(k,a,p); sv=sup(lambda y:np.linalg.norm(gr(y)),20); 
    d=sup(lambda y:(np.trace(he(y))**2-np.sum(he(y)**2))/(16*np.pi),20)
    return d/(sig*sv**2)
rs=[ratio(L,n,sh) for n,sh in ((2,True),(3,True),(4,True),(6,True),(12,True),(12,False),(40,False),(40,True))]
u=np.linspace(1e-6,60,200001); s=.97; Vb=s*np.sin(u)          # psi=(s/L)cos(Lr) up to sign, u=L r
rho_u=lambda V_: np.gradient(u*V_**2,u,edge_order=2)/u**2*L**2/(8*np.pi)
rc=(3*(s*L)**2)/(8*np.pi)                                       # K=sL delta at the centre
check("H2 THEOREM 1, rho <= sigma sup|V|^2: random walled heights are under it and (s/L)cos(Lr) attains it",max(rs)<1 and abs(rc/(sig*s**2)-1)<1e-12,
      f"largest of 8 random: {max(rs):.3f}; the round one: {rc/(sig*s*s):.6f}")
q=1.3; rc3=3*(s*q*L)**2/(8*np.pi)
check("H3 [control] a wavenumber at 1.3 Lambda passes sigma with no horizon",rc3>sig and s<1,f"rho/sigma = {rc3/sig:.3f} with |V| <= {s}")
# spherical walled fields: V(R)=int_0^L a(k) j1(kR) k^2 dk
from scipy.special import spherical_jn as jn
kq,wq=np.polynomial.legendre.leggauss(160); kq=(kq+1)*L/2; wq=wq*L/2
def sph(a,R): return (jn(1,np.outer(R,kq))*(a*wq*kq**2)).sum(1)
def dsph(a,R): return (jn(1,np.outer(R,kq),derivative=True)*(a*wq*kq**3)).sum(1)
# H4: the hole's drift sqrt(2M/R), walled: projection of V rhat onto k<=L.  int sqrt(2M/R) j1(kR) R^2 dR (2/pi) = c k^{-5/2}
# closed form: int_0^inf t^{3/2} j1(t) dt = sqrt(pi/2) 2^{1} Gamma((1.5+2-0.5+0)/2 ...): J_{3/2} Mellin: int t^{mu} J_nu = 2^mu Gamma((1+nu+mu)/2)/Gamma((1+nu-mu)/2)
from math import gamma,pi,sqrt
mell=sqrt(pi/2)*2**1.0*gamma((1+1.5+1.0)/2)/gamma((1+1.5-1.0)/2)   # t^{3/2} j1 = sqrt(pi/2) t^{1} J_{3/2}
def hole(M):
    a=sqrt(2*M)*(2/pi)*mell*kq**(-2.5)
    R=np.linspace(.02,max(12*M,14/L),6000); VV=sph(a,R); dV=dsph(a,R); return R,VV,(dV+2*VV/R)/3,(2*dV*VV/R+(VV/R)**2)/(8*np.pi)
M=4.0; R,VV,HH,rh=hole(M); Vex=np.sqrt(2*M/R); far=R>3
rhz=R[np.where(np.abs(VV)>=1)[0].max()]
check("H4 the wall alone does not keep H < Lambda behind a horizon (M = 4): H passes Lambda there, and only there",HH.max()>L and R[HH>L].max()<rhz and HH.max()<L*np.abs(VV).max() and np.abs(VV[far]/Vex[far]-1).max()<.1,
      f"max H/Lambda = {HH.max()/L:.2f} at R <= {R[HH>L].max():.2f}, horizon at {rhz:.2f} (GR 8), sup|V| = {np.abs(VV).max():.2f}, max rho/sigma = {rh.max()/sig:.2f}")
out=R>rhz
check("H4b outside that horizon the density is nowhere near the cap",np.abs(rh[out]).max()/sig<.02,f"largest |rho|/sigma outside = {np.abs(rh[out]).max()/sig:.1e}")
# H5
Rg=np.linspace(1e-3,40/L,20001); worst=9
for t in range(4000):
    n=rng.integers(1,9); ks_=L*np.sqrt(rng.uniform(0,1,n)) if t%2 else L*rng.uniform(.8,1,n); aa=rng.normal(size=n)
    Vv=(jn(1,np.outer(Rg[::10],ks_))*aa).sum(1); i=np.argmax(np.abs(Vv)); worst=min(worst,Rg[::10][i]*L)
Mend=1/(4*L)
check("H5 THEOREM 2, the first horizon: |V| first reaches 1 at R >= pi/2 cutoff lengths, so its mass is at least pi M_end",worst>=np.pi/2 and abs((np.pi/(2*L))/2-np.pi*Mend)<1e-15,
      f"least Lambda R in 4000 walled drifts {worst:.3f} > {np.pi/2:.3f}, attained by sin(L r); pi M_end = {np.pi*Mend:.4f} m_P")
# H6
o=minimize_scalar(lambda t:1/(np.sqrt(t)*np.cos(t)),bounds=(.1,1.4),method='bounded'); C=o.fun; w=0
for t in range(3000):
    n=rng.integers(1,12); ks_=L*rng.uniform(0,1,n)**.5; aa=rng.normal(size=n)*ks_**(-rng.uniform(0,2.5))
    Rr=np.linspace(1e-3,60/L,4001); Vv=(jn(1,np.outer(Rr,ks_))*aa).sum(1); w=max(w,np.abs(Vv).max()/np.sqrt(L*(Rr*Vv**2).max()))
check("H6 THEOREM 3: sup|V| <= C sqrt(2 M Lambda), C = min 1/(sqrt(t) cos t), so rho <= 2 C^2 M Lambda sigma",w<C and abs(C-1.558)<2e-3,f"C = {C:.4f}, 2C^2 = {2*C*C:.3f}; largest of 3000 walled drifts {w:.3f}")
# H7
S=sp.Function('S')(r); chi=sp.symbols('chi')
lhs=sp.diff(r*(v**2+S**2),r)/r**2; s2=lambda F:2*sp.diff(F,r)*F/r+F**2/r**2
E=-S**2   # LTB: 2m/R = V^2 - E, (dR/dl)^2 = 1 + E
wz=0
for t in range(1500):
    n=rng.integers(1,7); ks_=L*rng.uniform(.3,1,(2,n)); aa=rng.normal(size=(2,n)); Rr=np.linspace(2e-3,30/L,3001)
    F=[(jn(1,np.outer(Rr,ks_[i]))*aa[i]).sum(1) for i in (0,1)]; D=[(jn(1,np.outer(Rr,ks_[i]),derivative=True)*aa[i]*ks_[i]).sum(1) for i in (0,1)]
    m2=(F[0]**2+F[1]**2).max(); d_=sum(2*D[i]*F[i]/Rr+(F[i]/Rr)**2 for i in (0,1)).max()/(8*np.pi); wz=max(wz,d_/(sig*m2))
check("H7 bound dust, curved and falling at once: 8 pi rho = s2(DV) + s2(DS) with 2m/R = |V|^2 + |S|^2, and the same cap",sp.simplify(lhs-s2(v)-s2(S))==0 and wz<=1+1e-6,f"largest of 1500: {wz:.4f}")
# H10: what can be seen from outside once a horizon r_h is there. M. Riesz's formula: g'(0) = L sum_k (-1)^k c_k g((2k+1)pi/2L), c_k = 4/(pi(2k+1))^2, sum c_k = 1
kk=np.arange(-20000,20000); ck=4/(np.pi*(2*kk+1))**2; sk=(2*kk+1)*np.pi/2          # in cutoff lengths
g_=lambda t:np.sin(.8*t+.3)+.4*np.cos(.35*t); gd=.8*np.cos(.3)-.0
rz=np.sum((-1.0)**kk*ck*g_(sk))
def seen(X):      # X = Lambda r_h. |V| <= sqrt(r_h/R) (mass inside R is at most the hole's) and <= C sqrt(X)
    best=0
    for y in np.concatenate([np.linspace(1,1.6,25),np.linspace(1.7,4,12)])*X:
        for cth in np.linspace(-1,1,41):
            Rk=np.sqrt(np.maximum(y*y+sk*sk+2*y*sk*cth,1e-12)); best=max(best,np.sum(ck*np.minimum(np.sqrt(X/Rk),C*np.sqrt(X))))
    return best**2
Fs={X:seen(X) for X in (5,14,50,200,1000)}
check("H10 outside a horizon of radius r_h the density is at most sigma(1 + O(l/r_h)), whatever is inside",abs(rz-gd)<1e-3 and all(Fs[a]>Fs[b] for a,b in ((5,14),(14,50),(50,200),(200,1000))) and Fs[1000]<1.01,"bound on rho/sigma outside, by r_h in cutoff lengths: "+", ".join(f"{a}: {b:.3f}" for a,b in Fs.items()))
# H8, H9
Mc=0.013211
check("H8 W6's cloud: M < pi M_end, so no horizon ever and rho < sigma; Theorem 3 gives more",Mc<np.pi*Mend and 2*C*C*Mc*L<1,f"{Mc} < {np.pi*Mend:.4f}; |V| <= {C*np.sqrt(2*Mc*L):.3f}, rho <= {2*C*C*Mc*L:.3f} sigma")
rhoc=.01; tc=1/np.sqrt(6*np.pi*rhoc); 
def cloud(t):
    rr=np.linspace(1e-4,.8,40001); mm=4*np.pi*rhoc*(rr**3/3-rr**5/5); RR=(rr**1.5-1.5*np.sqrt(2*mm)*t)**(2/3); return np.sqrt(2*mm/RR).max()
f_=lambda t:(2/(3*(tc-t)))-L*cloud(t)
lo,hi=0,tc*(1-1e-3)
from scipy.optimize import brentq
tw=brentq(f_,lo,hi); ts=tc*(1-np.sqrt(rhoc/sig)); rw=1/(6*np.pi*(tc-tw)**2)
check("H9 GR's cloud has a drift finer than the wall allows before its density reaches sigma",tw<ts and rw<sig,f"leaves the walled class at t = {tw:.3f}, rho_c = {rw/sig:.3f} sigma, |V| = {cloud(tw):.3f}; reaches sigma at {ts:.3f}, where V' = Lambda exactly: {2/(3*(tc-ts))/L:.6f}")
print(f"\n{sum(R_)}/{len(R_)} passed")
