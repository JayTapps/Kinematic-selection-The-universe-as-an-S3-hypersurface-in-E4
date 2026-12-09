#!/usr/bin/env python3
# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: the exact TT eigenmodes at levels 3-7 are in test_348 (MB bundle).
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

"""
C4, stage 1 -- pure TT eigenmodes on S^3, and the tower spectrum.

TT family (shell harmonic Y with Lambda = l(l+1) on the unit S^2):
    h_chichi = a(chi) Y,  h_chi_a = b d_a Y,  h_ab = c ghat_ab Y + d T_ab[Y]
with the trace/transverse conditions
    c = -a S^2/2,   b = (S^2 a' + 3 S C a)/Lambda,
    d = -S^2 [ b' + 2(C/S) b - a/2 ] / (1 - Lambda/2)
so ANY a(chi) generates a TT tensor.  Pole regularity for l=2 needs a ~ chi^4.

Basis: a_j = sin^4(chi) cos^j(chi), j = 0..4.
Build Gram G_ij = <h_i,h_j> and L_ij = <h_i, Lap h_j>; solve L v = mu G v.

EXPECTED: mu = -(n(n+2)-2) = -6, -13, -22, -33, ...   (corpus tensor tower)
"""
import sympy as sp, numpy as np, time, pickle
from scipy.integrate import dblquad
chi, th = sp.symbols('chi theta', real=True); X=[chi,th,sp.Symbol('phi')]
S,C = sp.sin(chi), sp.cos(chi)
gam = sp.diag(1, S**2, S**2*sp.sin(th)**2); gi = gam.inv()
Y = (3*sp.cos(th)**2-1)/2; Lam = 6
Tth = sp.diff(Y,th,2) + Lam*Y/2; Tph = -sp.sin(th)**2*Tth

Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]

def TT(a):
    b = (S**2*sp.diff(a,chi) + 3*S*C*a)/Lam
    c = -a*S**2/2
    d = -S**2*(sp.diff(b,chi) + 2*(C/S)*b - a/2)/(1-sp.Rational(Lam,2))
    h = sp.zeros(3,3)
    h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
    h[1,1]=c*Y+d*Tth; h[2,2]=c*sp.sin(th)**2*Y+d*Tph
    return h

def lap_tensor(h):
    D=[[[sp.together(sp.diff(h[i,j],X[n]) - sum(Gam[l][n][i]*h[l,j] for l in range(3))
                                          - sum(Gam[l][n][j]*h[i,l] for l in range(3)))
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

def ipfun(A,B):
    e=0
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for l in range(3):
                    if gi[i,k]!=0 and gi[j,l]!=0: e+=gi[i,k]*gi[j,l]*A[i,j]*B[k,l]
    return sp.lambdify((chi,th), sp.together(e)*S**2*sp.sin(th),'numpy')
def I(f):
    return 2*np.pi*dblquad(lambda t_,c_: f(c_,t_), 1e-9, np.pi-1e-9,
                           lambda _:1e-9, lambda _:np.pi-1e-9, epsabs=1e-11)[0]

t0=time.time()
import sys
NB=int(sys.argv[1]) if len(sys.argv)>1 else 5
BAS=[S**4*C**j for j in range(NB)]
H=[TT(a) for a in BAS]
LH=[lap_tensor(h) for h in H]
print(f"built {len(H)} TT tensors + Laplacians in {time.time()-t0:.0f}s", flush=True)

# sanity: trace and divergence of each
for idx,h in enumerate(H):
    tr=sp.simplify(sum(gi[i,j]*h[i,j] for i in range(3) for j in range(3)))
    assert tr==0, f"basis {idx} not traceless"
print("all basis tensors traceless: OK", flush=True)

m=len(H); G=np.zeros((m,m)); L=np.zeros((m,m))
for i in range(m):
    for j in range(i,m):
        G[i,j]=G[j,i]=I(ipfun(H[i],H[j]))
        L[i,j]=L[j,i]=I(ipfun(H[i],LH[j]))
    pass

from scipy.linalg import eigh
mu,V = eigh(L,G)
print("\nTT tower eigenvalues (rough Laplacian):")
print(f"  {'measured mu':>14} {'-(n(n+2)-2)':>14} {'n':>4}")
for x in sorted(mu, reverse=True):
    n_guess = None
    for n in range(2,12):
        if abs(x + (n*(n+2)-2)) < 0.5: n_guess = n
    tgt = -(n_guess*(n_guess+2)-2) if n_guess else float('nan')
    print(f"  {x:14.7f} {tgt:14.1f} {str(n_guess):>4}")
np.save(f'/tmp/c4_{NB}.npy', {'mu':mu,'V':V,'G':G,'L':L}, allow_pickle=True)
with open('/tmp/c4_basis.pkl','wb') as F: pickle.dump([sp.srepr(a) for a in BAS],F)
print("\nsaved eigenvectors")
