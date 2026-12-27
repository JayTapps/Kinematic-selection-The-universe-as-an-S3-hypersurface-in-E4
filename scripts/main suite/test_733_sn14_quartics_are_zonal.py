#!/usr/bin/env python3
"""test_733 -- side note 14 (Gemini web app, 16 December), checked independently: the homogeneous quartic solutions of
Cod S_f = 0 on S^3 are the zonal ones.

For F homogeneous of degree 4 on R^4 restricted to the unit S^3 (orthonormal tangent frame e_a at x), L = D^2F(e_a, e_b)
- 3F delta_ab and (nabla_c L)_ab = D^3F(e_a, e_b, e_c) - 3(DF(e_b) delta_ac + DF(e_a) delta_bc + DF(e_c) delta_ab) (Euler and
the normal frame), S = -adj L + sigma_2(L)/2 = -L^2 + (tr L) L - sigma_2(L)/2, and Cod S is its antisymmetrised derivative,
written here independently of the side note's script, at 48 random points and frames.

Pre-registered checks:
  P1  The zonal quartics c4 (v.x)^4 + c2 |x|^2 (v.x)^2 + c0 |x|^4 solve Cod S = 0 (residual < 1e-10), as M2 has for cubics.
  P2  At the four zonal types (c4, c2) = (1, -0.7), (1, 0.5), (1, 0), (0, 1) the Jacobian of c -> Cod S on the 35
      coefficients has rank 26: a 9-dimensional kernel, three more than the zonal family's tangent space, as the side note says.
  P3  Least-squares searches from 16 random starts over all 35 coefficients (normalised) converge to solutions, and every
      one is zonal: it is fitted by the zonal family about the axis read off its quadratic covariant to 1e-6.
  C1  Control: a triaxial quartic, x0^2 x1^2 + 2 x1^2 x2^2, does not solve it.

Run under python3 -I; exits 0 iff every check passes.
"""
import sys
fails = 0
def check(name, ok, detail=""):
    global fails
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    fails += (not ok)

import numpy as np, itertools
from scipy.optimize import least_squares
rng=np.random.default_rng(14)
mons=[a for a in itertools.product(range(5),repeat=4) if sum(a)==4]; assert len(mons)==35
def dmon(a,idx):   # coefficient and exponent after differentiating x^a by the variables in idx
    a=list(a); c=1
    for i in idx:
        if a[i]==0: return 0,None
        c*=a[i]; a[i]-=1
    return c,tuple(a)
NP=48; X=rng.normal(size=(NP,4)); X/=np.linalg.norm(X,axis=1)[:,None]
E=np.linalg.qr(np.concatenate([X[:,:,None],rng.normal(size=(NP,4,3))],axis=2))[0][:,:,1:]
def ev(a,x): return np.prod(x**np.array(a))
# precompute for each point: per monomial F, DF(e_a), D2F(e_a,e_b), D3F(e_a,e_b,e_c) in the tangent frame
pre=[]
for p in range(NP):
    x=X[p]; e=E[p]; F=np.zeros(35); D1=np.zeros((35,4)); D2=np.zeros((35,4,4)); D3=np.zeros((35,4,4,4))
    for m,a in enumerate(mons):
        F[m]=ev(a,x)
        for i in range(4):
            c,b=dmon(a,(i,)); D1[m,i]=c*ev(b,x) if c else 0
            for j in range(4):
                c,b=dmon(a,(i,j)); D2[m,i,j]=c*ev(b,x) if c else 0
                for k in range(4):
                    c,b=dmon(a,(i,j,k)); D3[m,i,j,k]=c*ev(b,x) if c else 0
    t1=np.einsum('mi,ia->ma',D1,e); t2=np.einsum('mij,ia,jb->mab',D2,e,e); t3=np.einsum('mijk,ia,jb,kc->mabc',D3,e,e,e)
    I=np.eye(3); L=t2-3*F[:,None,None]*I
    dL=t3-3*(np.einsum('mb,ac->mabc',t1,I)+np.einsum('ma,bc->mabc',t1,I)+np.einsum('mc,ab->mabc',t1,I))
    pre.append((L,dL))
def cod(c):
    out=[]
    for L,dL in pre:
        Lc=np.einsum('m,mab->ab',c,L); dLc=np.einsum('m,mabc->abc',c,dL)   # dLc[a,b,c] = (nabla_c L)_ab
        tr=np.trace(Lc); dtr=np.einsum('aac->c',dLc)
        dS=-(np.einsum('akc,kb->abc',dLc,Lc)+np.einsum('ak,kbc->abc',Lc,dLc))+np.einsum('c,ab->abc',dtr,Lc)+tr*dLc \
           -np.einsum('c,ab->abc',tr*dtr-np.einsum('kl,lkc->c',Lc,dLc),np.eye(3))*0.5
        # S = -L^2 + (tr L) L - sigma_2/2 I with sigma_2 = ((trL)^2 - tr L^2)/2 ; d sigma_2 = trL dtr - tr(L dL)
        C=dS-dS.transpose(0,2,1); out.append(C.ravel())
    return np.concatenate(out)
ix={a:m for m,a in enumerate(mons)}
def poly(terms):
    c=np.zeros(35)
    for coef,a in terms: c[ix[a]]+=coef
    return c
r2=[(1,(2,0,0,0)),(1,(0,2,0,0)),(1,(0,0,2,0)),(1,(0,0,0,2))]
def times(p,q):
    out={}
    for c1,a in p:
        for c2,b in q: k=tuple(np.add(a,b)); out[k]=out.get(k,0)+c1*c2
    return [(v,k) for k,v in out.items()]
x3sq=[(1,(0,0,0,2))]; x3_4=[(1,(0,0,0,4))]
def zonal(c4,c2,c0=0): return c4*poly(x3_4)+c2*poly(times(r2,x3sq))+c0*poly(times(r2,r2))
z1=max(np.abs(cod(zonal(a,b,cc))).max() for a,b,cc in ((1,-.7,.3),(1,.5,0),(0,1,2),(2,0,1)))
check("P1 zonal quartics solve Cod S = 0", z1<1e-10, "largest residual %.1e"%z1)
ctl=np.abs(cod(poly([(1,(2,2,0,0)),(2,(0,2,2,0))]))).max()
check("C1 control: a triaxial quartic does not", ctl>1, "x0^2 x1^2 + 2 x1^2 x2^2: %.2f"%ctl)
def jac(c0,h=1e-6): return np.array([(cod(c0+h*np.eye(35)[k])-cod(c0-h*np.eye(35)[k]))/(2*h) for k in range(35)]).T
ranks=[]
for c4,c2 in ((1,-.7),(1,.5),(1,0),(0,1)):
    s=np.linalg.svd(jac(zonal(c4,c2)),compute_uv=False); rk=(s>1e-6*s[0]).sum(); ranks.append((rk,s[rk-1]/max(s[rk],1e-300)))
check("P2 at every zonal type the Jacobian has rank 26 of 35: a 9-dimensional kernel", all(r==26 and g>1e6 for r,g in ranks), "; ".join("rank %d (gap %.0e)"%r for r in ranks))
# zonal test by symmetry: a zonal F about v is invariant under rotations fixing v. Find v from the 4x4 'quadratic covariant' Q = sum_k F_ijkk:
def covariant(c):
    Q=np.zeros((4,4))
    for m,a in enumerate(mons):
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    cc,b=dmon(a,(i,j,k,k))
                    if cc: Q[i,j]+=c[m]*cc
    return Q
def zonality(c):
    Q=covariant(c); w,V=np.linalg.eigh(Q); gaps=np.diff(w); k=0 if abs(gaps[0])>abs(gaps[2]) else 3; v=V[:,k]
    R=np.linalg.qr(np.c_[v,rng.normal(size=(4,3))])[0]   # rotate v to e3 and fit
    Y=rng.normal(size=(400,4)); Y/=np.linalg.norm(Y,axis=1)[:,None]; Fv=np.array([sum(c[m]*ev(a,y) for m,a in enumerate(mons)) for y in Y])
    z=Y@v; A=np.c_[z**4,z**2,np.ones_like(z)]; coef,res,*_=np.linalg.lstsq(A,Fv,rcond=None); return np.linalg.norm(A@coef-Fv)/max(np.linalg.norm(Fv),1e-12)
found=[]
for st in range(16):
    c=rng.normal(size=35); c/=np.linalg.norm(c)
    r=least_squares(lambda c:np.r_[cod(c),10*(c@c-1)],c,method='lm',xtol=1e-14,ftol=1e-14,max_nfev=4000)
    found.append((np.abs(cod(r.x)).max(),zonality(r.x)))
check("P3 every least-squares search over all 35 coefficients lands on a zonal quartic", max(f[0] for f in found)<1e-10 and max(f[1] for f in found)<1e-6, "16 starts: residual %.0e, distance from the zonal family %.0e"%(max(f[0] for f in found),max(f[1] for f in found)))
sys.exit(1 if fails else 0)
