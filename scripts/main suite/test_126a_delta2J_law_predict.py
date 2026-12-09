#!/usr/bin/env python3
# Classification: REPLACED BY test_158_reduction_vs_J.py
# Note: Superseded by test_158_reduction_vs_J.py (which closes the 3-way triangle on the same 3 TT tensors) and test_348_second_variation_conformal.py.
"""
C4 (revised) -- test  dJ2 = -(1/16)[ <h,Lap^2 h> - 5<h,Lap h> + 6||h||^2 ]  on TT
tensors spanning a WIDE range of effective spectral position mu_eff = <h,Lap h>/||h||^2.

A single test point cannot separate the Lap^2, Lap and constant coefficients.
Several widely separated mu_eff can.  Prior verification: exact at mu = -6
(homogeneous Bianchi, five directions) and 0.07% at mu_eff = -13.34.

For each TT tensor:
   PREDICTED  from the tensor Laplacian (norms only, no metric perturbation)
   MEASURED   from J[gamma + eps h] via an independent pipeline
"""
# ---- exit-code harness, September 2026 -------------------------------------
# This script previously exited 0 regardless of what it printed. The harness
# below captures stdout and converts the script's OWN printed verdict into an
# exit code. It invents no criteria: if the script prints no verdict, it says
# so and exits 0.
import sys as _sys, io as _io, atexit as _atexit, re as _re


class _Tee:
    def __init__(self, s):
        self.s = s
        self.buf = _io.StringIO()

    def write(self, d):
        self.s.write(d)
        self.buf.write(d)
        return len(d)

    def flush(self):
        self.s.flush()


_tee = _Tee(_sys.stdout)
_sys.stdout = _tee

_FAILPAT = _re.compile(
    r"\[\s*FAIL\s*\]|^\s*FAIL(?:URE|ED)?\b|->\s*FAIL\b|\bFAIL:|"
    r":\s*FAIL\b|\bP\d+[a-z]?\s+FAIL\b|\s{2,}FAIL\b|"   # December 2026: "P4 : FAIL", "P1 FAIL", column-aligned FAIL
    r"\bMISMATCH\b|\bDOES NOT MATCH\b", _re.M)
_PASSPAT = _re.compile(r"\[\s*PASS\s*\]|^\s*PASS\b|->\s*PASS\b|\bPASS:|"
                       r":\s*PASS\b|\bP\d+[a-z]?\s+PASS\b|\s{2,}PASS\b", _re.M)


def _fin(code):
    _sys.stdout.flush()
    _sys.stderr.flush()
    import os as _os
    _os._exit(code)


def _verdict():
    _sys.stdout = _tee.s
    out = _tee.buf.getvalue()
    if _exit_code[0]:
        print(f"HARNESS: the script exited with code {_exit_code[0]}.")
        _fin(_exit_code[0])
    nf = len(_FAILPAT.findall(out))
    np_ = len(_PASSPAT.findall(out))
    print()
    print("-" * 60)
    if nf:
        print(f"HARNESS: {nf} failure marker(s) and {np_} pass marker(s) in output.")
        _fin(1)
    if np_:
        print(f"HARNESS: {np_} pass marker(s), no failures. OK.")
        _fin(0)
    print("HARNESS: this script prints no PASS/FAIL verdict. It is output for")
    print("         reading, not a gated test. Exiting 0 is a statement of that,")
    print("         not a pass.")
    _fin(0)


_atexit.register(_verdict)

# December 2026: an uncaught exception or a nonzero sys.exit() is a failure, and the script's own folder is
# importable under python3 -I.
_exit_code = [0]
_sys_exit = _sys.exit


def _exit(code=0):
    _exit_code[0] = code if isinstance(code, int) else (0 if code is None else 1)
    _sys_exit(code)


def _crash(t, v, tb):
    import traceback as _tb
    _sys.stdout = _tee.s
    _tb.print_exception(t, v, tb)
    print("HARNESS: the script raised an exception. Exit 1.")
    _fin(1)


_sys.exit = _exit
_sys.excepthook = _crash
_sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
# ---------------------------------------------------------------------------

import sympy as sp, numpy as np, time
from scipy.integrate import dblquad
chi, th, e = sp.symbols('chi theta e', real=True); X=[chi,th,sp.Symbol('phi')]
S,C = sp.sin(chi), sp.cos(chi)
gam = sp.diag(1,S**2,S**2*sp.sin(th)**2); gi = gam.inv()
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
                for n in range(3):
                    if gi[m,n]==0: continue
                    t=sp.diff(D[n][i][j],X[m])
                    for l in range(3):
                        t-=Gam[l][m][n]*D[l][i][j]+Gam[l][m][i]*D[n][l][j]+Gam[l][m][j]*D[n][i][l]
                    acc+=gi[m,n]*t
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
print(__doc__.split("For each")[0].strip()); print()
pred={}
for nm,a in CASES.items():
    t0=time.time(); h=TT(a); Lh=lap_tensor(h)
    n0,n1,n2 = ip(h,h), ip(h,Lh), ip(Lh,Lh)
    p = -(1/16.0)*(n2 - 5*n1 + 6*n0)
    pred[nm]=(n0,n1,n2,p)
    print(f"  {nm:24s} mu_eff = {n1/n0:9.5f}   ||h||^2={n0:11.5f}   "
          f"PREDICTED = {p:14.5f}   [{time.time()-t0:.0f}s]", flush=True)
np.save('/tmp/c4pred.npy', pred, allow_pickle=True)
