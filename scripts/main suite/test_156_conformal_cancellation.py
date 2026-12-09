#!/usr/bin/env python3
"""
Numerical test of the conformal cancellation identity (J findings 7.4).
CLAIM:  sqrt(det M[e^{2u}gamma]) dV_g  ==  sqrt(det A) dV_gamma  pointwise,
        A = (1 - Lap u) I + Hess u - du(x)du.
All derivatives by central finite differences; nothing symbolic.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [numeric, tol 1e-6] Finite-difference sqrt(det M[e^{2u} gamma]) dV_g == sqrt(det A) dV_gamma to rel err < 1e-6 on zonal and non-zonal perturbations at eps in {0.05, 0.15}.
  P2 [control] Wrong sign of (1 - Lap u) -> (1 + Lap u) in A fails pointwise equality.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import numpy as np
H=1e-4
def gam(x):
    c,t,p=x; return np.diag([1.0,np.sin(c)**2,(np.sin(c)*np.sin(t))**2])
def metric(x,u,ev):
    return np.exp(2*ev*u(x))*gam(x)
def dmet(f,x,k):
    e=np.zeros(3); e[k]=H
    return (f(x+e)-f(x-e))/(2*H)
def christoffel(f,x):
    g=f(x); gi=np.linalg.inv(g)
    dg=np.array([dmet(f,x,k) for k in range(3)])   # dg[k]_{ij}
    Gm=np.zeros((3,3,3))
    for l in range(3):
        for i in range(3):
            for j in range(3):
                Gm[l,i,j]=0.5*sum(gi[l,m]*(dg[j][m,i]+dg[i][m,j]-dg[m][i,j]) for m in range(3))
    return Gm,g,gi
def ricci(f,x):
    Gm,g,gi=christoffel(f,x)
    dG=np.zeros((3,3,3,3))
    for k in range(3):
        e=np.zeros(3); e[k]=H
        Gp,_,_=christoffel(f,x+e); Gm_,_,_=christoffel(f,x-e)
        dG[k]=(Gp-Gm_)/(2*H)
    Ric=np.zeros((3,3))
    for i in range(3):
        for j in range(3):
            acc=0.0
            for l in range(3):
                acc+=dG[l,l,i,j]-dG[j,l,i,l]
                for m in range(3): acc+=Gm[l,l,m]*Gm[m,i,j]-Gm[l,j,m]*Gm[m,i,l]
            Ric[i,j]=acc
    return Ric,g,gi
def Mof(f,x):
    Ric,g,gi=ricci(f,x); Rs=np.einsum('ij,ij->',gi,Ric)
    return -gi@(Ric-Rs*g/2), g
def Aof(u,ev,x):
    G,_,gi=christoffel(gam,x)
    du=np.array([(u(x+np.eye(3)[k]*H)-u(x-np.eye(3)[k]*H))/(2*H) for k in range(3)])*ev
    Hs=np.zeros((3,3))
    for i in range(3):
        for j in range(3):
            ei,ej=np.eye(3)[i]*H,np.eye(3)[j]*H
            d2=(u(x+ei+ej)-u(x+ei-ej)-u(x-ei+ej)+u(x-ei-ej))/(4*H*H)
            Hs[i,j]=ev*d2-sum(G[l,i,j]*du[l] for l in range(3))
    gi_=np.linalg.inv(gam(x)); Hm=gi_@Hs; Lap=np.trace(Hm)
    Cm=gi_@np.outer(du,du)
    return np.eye(3)*(1-Lap)+Hm-Cm
x=np.array([0.7,0.9,0.5])
zon=lambda y: 3*np.cos(y[0])**2-(np.sin(y[0])**2)
non=lambda y: 2*(np.sin(y[0])*np.sin(y[1]))**2*np.cos(y[2])*np.sin(y[2])
print("CLAIM: sqrt(detM) dV_g == sqrt(detA) dV_gamma  pointwise")
print("%-10s %6s %16s %16s %10s"%("case","eps","sqrt(detM)dVg","sqrt(detA)dVgam","rel"))
_rels = []
for lbl,u in (("zonal",zon),("non-zonal",non)):
    for ev in (0.05,0.15):
        M,g=Mof(lambda y: metric(y,u,ev),x)
        A=Aof(u,ev,x)
        L=np.sqrt(abs(np.linalg.det(M))*abs(np.linalg.det(g)))
        R=np.sqrt(abs(np.linalg.det(A))*abs(np.linalg.det(gam(x))))
        _rels.append(abs(L-R)/abs(L))
        print("%-10s %6.2f %16.8f %16.8f %10.2e"%(lbl,ev,L,R,abs(L-R)/abs(L)))

# ---- G11 gated checks ----
check("P1 [numeric] pointwise conformal cancellation rel err < 1e-6 across all 4 cases", len(_rels) == 4 and max(_rels) < 1e-6, f"max_rel={max(_rels):.2e}")
_M_c, _g_c = Mof(lambda y: metric(y, non, 0.15), x)
_L_c = np.sqrt(abs(np.linalg.det(_M_c))*abs(np.linalg.det(_g_c)))
_A_bad = np.eye(3)*(1 + (3 - np.trace(Aof(non, 0.15, x)))) + Aof(non, 0.15, x)
_R_bad = np.sqrt(abs(np.linalg.det(_A_bad))*abs(np.linalg.det(gam(x))))
check("P2 [control] wrong sign on Lap u fails pointwise identity", abs(_L_c - _R_bad)/abs(_L_c) > 1e-2)
sys.exit(1 if FAIL else 0)
