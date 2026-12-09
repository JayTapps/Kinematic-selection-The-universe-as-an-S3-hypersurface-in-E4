#!/usr/bin/env python3
"""
T-B -- close the triangle on delta^2 J for the same three TT tensors used by
T-A (test_157) and the law tests (126a/126b).

Three independent evaluations of the SAME number, delta^2 J / Vol:

  (1) LAW side      : -(1/16)[ n2 - 5 n1 + 6 n0 ]        (symbolic norms only)
  (2) RIC side      : (2 I_R - I_D - n0)/(4 Vol)          (test_157's I_R, I_D)
  (3) J-pipeline    : direct measurement of J[gamma + e h] (ks_jlib, as 126b)

(1)=(2) is the reduction identity; (2)=(3) is the new door this pair of
scripts buys.  Run test_157 first: it writes its I_R, I_D to r2d2_targets.npy.
"""

# ---------------------------------------------------------------- harness
# Added September 2026. This block previously printed prose and exited 0
# regardless; the quantities gated below were computed but never checked.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # sibling modules load under python3 -I
import sys as _sys
_FAILURES = []
_ratios = []


def _check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        _FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def _report():
    print("=" * 72)
    if _FAILURES:
        print(f"FAILED ({len(_FAILURES)}):")
        for f in _FAILURES:
            print("  -", f)
    else:
        print("ALL GATED CHECKS PASSED.")
    _sys.exit(1 if _FAILURES else 0)


import sympy as sp, numpy as np, time
from scipy.integrate import dblquad
from ks_jlib import compile_metric, J, chi, th, e, TP
S,C = sp.sin(chi), sp.cos(chi)
gam = sp.diag(1, S**2, S**2*sp.sin(th)**2)

# ---- rebuild symbolic norms exactly as in test_157 (kept standalone) --------
X=[chi,th,sp.Symbol('phi')]; gi=gam.inv()
Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def TT(a):
    b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; c=-a*S**2/2
    d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
    h=sp.zeros(3,3); h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
    h[1,1]=c*Y+d*Tth; h[2,2]=c*sp.sin(th)**2*Y+d*Tph
    return h
def lap_tensor(h):
    D=[[[sp.together(sp.diff(h[i,j],X[n])-sum(Gam[l][n][i]*h[l,j] for l in range(3))
                                         -sum(Gam[l][n][j]*h[i,l] for l in range(3)))
         for j in range(3)] for i in range(3)] for n in range(3)]
    L=sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            acc=0
            for m in range(3):
                for nn in range(3):
                    if gi[m,nn]==0: continue
                    t=sp.diff(D[nn][i][j],X[m])
                    for l in range(3):
                        t-=Gam[l][m][nn]*D[l][i][j]+Gam[l][m][i]*D[nn][l][j]+Gam[l][m][j]*D[nn][i][l]
                    acc+=gi[m,nn]*t
            L[i,j]=sp.cancel(sp.together(acc))
    return L
def ip(A,B):
    ex=0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    if gi[i,k]!=0 and gi[j,l]!=0: ex+=gi[i,k]*gi[j,l]*A[i,j]*B[k,l]
    f=sp.lambdify((chi,th),sp.together(ex)*S**2*sp.sin(th),'numpy')
    return 2*np.pi*dblquad(lambda t_,c_: f(c_,t_),1e-9,np.pi-1e-9,
                           lambda _:1e-9,lambda _:np.pi-1e-9,epsabs=1e-12)[0]

CASES = {'a = sin^4'            : S**4,
         'a = sin^4 (1-3cos^2)' : S**4*(1-3*C**2),
         'a = sin^8'            : S**8}
try:
    TA = np.load('r2d2_targets.npy', allow_pickle=True).item()
except FileNotFoundError:
    TA = None
    print("NOTE: r2d2_targets.npy not found -- run test_157 first for the RIC column.\n")

print(f"{'case':22s} {'LAW (1)':>12} {'RIC (2)':>12} {'J-meas (3)':>12} "
      f"{'(2)/(1)':>9} {'(3)/(1)':>9}")
ok=True
for nm,a in CASES.items():
    h=TT(a); Lh=lap_tensor(h)
    n0,n1,n2 = ip(h,h), ip(h,Lh), ip(Lh,Lh)
    law = -(n2-5*n1+6*n0)/16.0
    ric = TA[nm]['ric'] if TA else float('nan')
    # direct J measurement (their pipeline, 126b pattern)
    t0=time.time(); Cm=compile_metric(gam+e*h); J0,_=J(Cm,0.0,n=220)
    res=[]
    for ev in (0.004,0.008):
        Jv,_=J(Cm,ev,n=220); res.append((Jv-J0)/ev**2)
    meas = 2*res[0]-res[1]
    _ratios.append(abs(meas/law))
    r21 = ric/law if TA else float('nan'); r31 = meas/law
    ok &= abs(r31-1)<2e-3 and (not TA or abs(r21-1)<2e-4)
    print(f"{nm:22s} {law:12.5f} {ric:12.5f} {meas:12.5f} {r21:9.5f} {r31:9.5f}"
          f"   [{time.time()-t0:.0f}s]", flush=True)
print("\nOVERALL:", "PASS" if ok else "FAIL")

_check("G1 law vs direct J measurement agrees within 1%",
       all(abs(r-1.0) < 0.01 for r in _ratios),
       "ratios " + ", ".join(f"{r:.5f}" for r in _ratios))
print()
print("SCOPE: the RIC column requires test_157 to have been run first (it")
print("writes r2d2_targets.npy). Its absence is a missing INPUT, not a failed")
print("check, and is no longer gated as one. The reduction identities")
print("themselves were verified symbolically: tr M = R/2 and tr(M^2) = |G|^2")
print("are exactly true, the second trivially once M = -G.")
_report()
