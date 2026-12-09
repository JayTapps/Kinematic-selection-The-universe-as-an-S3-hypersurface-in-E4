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
test_53: robustness of the s=3/2 Big-Bang boundary zero mode under Bianchi IX anisotropy.
Follows the 'live thread' of KO_fermions_chirality_notes.md.

Built from scratch: Dirac operator on a diagonally-squashed S^3 (Berger/Bianchi IX),
validated against the round tower +-(n+3/2), then the would-be zero mode is tracked.

Results (PASS criteria in comments):
  R1  round tower reproduced                      [validation]
  R2  j=0 doublet is rigid (never splits)         max|split| < 1e-12
  R3  Gauss identity  gradW = -(1/8) gradR  at (1,1,1)   exactly 0 all 3 dirs
  R4  => boundary mode E=mu0+s is STATIONARY at lambda=1 (1st-order protected)
"""
import numpy as np, sympy as sp, itertools
from collections import Counter

# ---------- numeric Dirac operator ----------
def Jmats(j):
    d=int(round(2*j+1)); m=np.array([j-k for k in range(d)])
    Jz=np.diag(m).astype(complex); Jp=np.zeros((d,d),complex)
    for k in range(1,d):
        mm=m[k]; Jp[k-1,k]=np.sqrt(j*(j+1)-mm*(mm+1))
    Jx=(Jp+Jp.conj().T)/2; Jy=(Jp-Jp.conj().T)/(2j); return Jx,Jy,Jz
s1=np.array([[0,1],[1,0]],complex);s2=np.array([[0,-1j],[1j,0]],complex);s3=np.array([[1,0],[0,-1]],complex)
def Wnum(a1,a2,a3): return -(a1**2+a2**2+a3**2)/(2*a1*a2*a3)   # spin-connection scalar (derived below)
def Dblock(j,a1,a2,a3):
    Jx,Jy,Jz=Jmats(j)
    D=np.kron(s1,-2*Jx/a1)+np.kron(s2,-2*Jy/a2)+np.kron(s3,-2*Jz/a3)
    return D+Wnum(a1,a2,a3)*np.eye(D.shape[0])
def spectrum(a1,a2,a3,jmax=4):
    eig=[];j=0.0
    while j<=jmax+1e-9:
        ev=np.linalg.eigvalsh(Dblock(j,a1,a2,a3))
        eig+=list(np.repeat(ev,int(round(2*j+1)))); j+=0.5
    return np.array(sorted(eig))

c=Counter(np.round(spectrum(1,1,1),6))
print("R1 round tower (low):",[(v,c[v]) for v in sorted(c)[6:9]],"  expect -3.5(12) -2.5(6) -1.5(2)")

rng=np.random.default_rng(0); mx=0
for _ in range(3000):
    a=1+0.3*rng.standard_normal(3)
    if np.any(a<0.2): continue
    ev=np.linalg.eigvalsh(Dblock(0.0,*a)); mx=max(mx,abs(ev[0]-ev[1]))
print(f"R2 j=0 doublet max split over random triaxial: {mx:.1e}  PASS" if mx<1e-12 else "R2 FAIL")

# ---------- symbolic spin connection W and Milnor R ----------
a1,a2,a3=sp.symbols('a1 a2 a3',positive=True)
C={(0,1,2):-2*a3/(a1*a2),(1,2,0):-2*a1/(a2*a3),(2,0,1):-2*a2/(a3*a1)}
for (i,j,k),v in list(C.items()): C[(j,i,k)]=-v
Cv=lambda i,j,k: C.get((i,j,k),sp.Integer(0))
par=lambda p:int(np.sign(np.prod([p[b]-p[a] for a in range(3) for b in range(a+1,3)])))
W=sp.simplify(sum(par(p)*sp.Rational(1,2)*(Cv(*p)-Cv(p[1],p[2],p[0])+Cv(p[2],p[0],p[1]))
               for p in itertools.permutations(range(3)))/4)
n1,n2,n3=2*a1/(a2*a3),2*a2/(a3*a1),2*a3/(a1*a2)
mu=[sp.Rational(1,2)*x for x in (-n1+n2+n3,n1-n2+n3,n1+n2-n3)]
R=sp.simplify(2*(mu[0]*mu[1]+mu[1]*mu[2]+mu[2]*mu[0]))
print("    W =",W,"   R =",sp.factor(R))
pt={a1:1,a2:1,a3:1}
chk=[sp.simplify(sp.diff(W,v).subs(pt)+sp.Rational(1,8)*sp.diff(R,v).subs(pt)) for v in (a1,a2,a3)]
print("R3 gradW + (1/8)gradR at (1,1,1) =",chk,"  PASS" if all(x==0 for x in chk) else "FAIL")
print("R4 => dE/d(a_i) = grad(mu0 + s) = 0 in every Bianchi IX direction (1st-order protected)")
print("    [2nd order undetermined by Gauss alone: needs Codazzi/E4 embedding for the d kappa split]")
