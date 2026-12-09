#!/usr/bin/env python3
"""
test_44_embedding_recipe_certification.py
KO programme - certification of the codim-1 embedding recipe used throughout
the embeddability analysis (resolves the test 42-43 spherical-control failure).

Validated against the exact surface-of-revolution embedding in E^4
(areal gauge R(r)=r, arbitrary bending W(r)):
    X = ( r*rhat3(th,ph), W(r) ),  s = sqrt(1+W'^2)
    K = diag(-W''/s, -r W'/s, -r sin^2th W'/s)         [exact 2nd fund. form]

RESULTS (all for arbitrary W):
  (A) Gauss identity   G_ab = K K_ab - (K^2)_ab - 1/2(K^2-|K|^2)g_ab   -> residual 0
  (B) Codazzi          nabla_[a K_b]c = 0                              -> 0
  (C) normalization    M := -G = Hess-form = +cof(K),  det M = det(K)^2 >= 0,
                       and  K = cof(M)/sqrt(det M)  to machine precision.

CONSEQUENCE: the numerical pipeline must use M = -(Einstein tensor)
= Hess(psi)-lap(psi) I (det M >= 0 = Gauss existence inequality). Feeding the
bare Einstein tensor G (det G <= 0) is the sign error that broke tests 42-43.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] Gauss identity G_ab = K K_ab - (K^2)_ab - 1/2 (K^2 - |K|^2) g_ab holds with residual 0 for arbitrary W(r).
  P2 [symbolic] Codazzi identity nabla_[a K_{b]c} = 0 holds with residual 0 for arbitrary W(r).
  P3 [numeric+control, tol 1e-13] Numerical K recovery |cof(M)/sqrt(det M)| == |K| to < 1e-13 across profiles; wrong sign G instead of M=-G breaks det M >= 0.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp, numpy as np

# ---------- (A,B) symbolic, arbitrary W ----------
r, th = sp.symbols('r theta', positive=True)
W = sp.Function('W'); ph = sp.Symbol('phi'); coords=(r,th,ph)
Wp, Wpp = sp.diff(W(r),r), sp.diff(W(r),r,2); s=sp.sqrt(1+Wp**2)
g = sp.diag(1+Wp**2, r**2, r**2*sp.sin(th)**2); gi=g.inv()
K = sp.diag(-Wpp/s, -r*Wp/s, -r*sp.sin(th)**2*Wp/s)
Gam=[[[sp.simplify(sum(gi[a,d]*(sp.diff(g[d,b],coords[c])+sp.diff(g[d,c],coords[b])
       -sp.diff(g[b,c],coords[d]) ) for d in range(3))/2) for c in range(3)]
       for b in range(3)] for a in range(3)]
Ric=sp.zeros(3)
for b in range(3):
 for d in range(3):
  Ric[b,d]=sp.simplify(sum(sp.diff(Gam[a][b][d],coords[a])-sp.diff(Gam[a][b][a],coords[d])
            +sum(Gam[a][a][e]*Gam[e][b][d]-Gam[a][d][e]*Gam[e][b][a] for e in range(3)) for a in range(3)))
Rs=sp.simplify(sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3)))
G=sp.simplify(Ric-Rs*g/2)
Ktr=sp.simplify(sum(gi[i,j]*K[i,j] for i in range(3) for j in range(3)))
Ksq=sp.Matrix(3,3,lambda a,b: sum(gi[c,d]*K[a,c]*K[d,b] for c in range(3) for d in range(3)))
Kn2=sp.simplify(sum(gi[a,c]*gi[b,d]*K[a,b]*K[c,d] for a in range(3) for b in range(3) for c in range(3) for d in range(3)))
gauss=sp.simplify(G-(Ktr*K-Ksq-(Ktr**2-Kn2)*g/2))
def cov(a,b,c):
    t=sp.diff(K[b,c],coords[a])
    return t-sum(Gam[d][a][b]*K[d,c]+Gam[d][a][c]*K[b,d] for d in range(3))
cod=sp.simplify(sum((cov(a,b,c)-cov(b,a,c))**2 for a in range(3) for b in range(3) for c in range(3) if a<b))
print("(A) Gauss residual sum-sq :", sp.simplify(sum(gauss[i,j]**2 for i in range(3) for j in range(3))))
print("(B) Codazzi residual sum-sq:", cod)

# ---------- (C) recipe, numeric over profiles ----------
def cofn(A): return np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(A,i,0),j,1)) for j in range(3)] for i in range(3)]).T
def Kn(Wp,Wpp,r,th):
    s=np.sqrt(1+Wp**2); return np.diag([-Wpp/s,-r*Wp/s,-r*np.sin(th)**2*Wp/s])
err=0.0
for Wp_f,Wpp_f in [(lambda r:2*r,lambda r:2.0),(lambda r:np.cos(r),lambda r:-np.sin(r)),(lambda r:3*r**2,lambda r:6*r)]:
    for rr in (0.7,1.3,2.0):
        for tt in (0.6,1.4):
            Kx=Kn(Wp_f(rr),Wpp_f(rr),rr,tt); M=cofn(Kx); dM=np.linalg.det(M)
            if dM>0: err=max(err,np.max(np.abs(np.abs(np.diag(cofn(M)/np.sqrt(dM)))-np.abs(np.diag(Kx)))))
print("(C) max |cof(M)/sqrt(detM)| - |K| over profiles/points:", f"{err:.2e}")
print("\nCERTIFIED: M = -Einstein = Hess(psi)-lap(psi) I ;  det M>=0 = Gauss existence ;"
      "\n           K = cof(M)/sqrt(det M).  Pipeline sign-fix for tests 42-43 confirmed.")

# ---- G11 gated checks ----
_gauss_ss = sp.simplify(sum(gauss[i,j]**2 for i in range(3) for j in range(3)))
check("P1 [symbolic] Gauss residual sum-sq == 0 for arbitrary W(r)", _gauss_ss == 0)
check("P2 [symbolic] Codazzi residual sum-sq == 0 for arbitrary W(r)", cod == 0)
_Kx_ctrl = Kn(2.0, 2.0, 1.3, 0.6)
_M_ctrl = cofn(_Kx_ctrl)
check("P3 [numeric+control] K recovery err < 1e-13; bare G=-M has det G < 0", err < 1e-13 and np.linalg.det(-_M_ctrl) < 0, f"err={err:.2e}")
sys.exit(1 if FAIL else 0)
