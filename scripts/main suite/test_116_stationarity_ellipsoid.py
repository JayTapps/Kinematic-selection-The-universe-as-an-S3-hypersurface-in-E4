# Classification: REPLACED BY test_355_J_stationary_quartic_sign_isolated_onset.py
# Note: Superseded by test_355_J_stationary_quartic_sign_isolated_onset.py (proves J stationary at every realizable metric) and test_154b_J_degree_ellipsoids.py.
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
chi, th, e = sp.symbols('chi theta e', real=True)
X=[chi,th,sp.Symbol('phi')]; TP=2*np.pi**2

def build(A0, Phi, prof, tag):
    A = A0*(1+e*prof)
    g = sp.diag(A**2, Phi**2, Phi**2*sp.sin(th)**2)
    gi = g.inv()
    Gam=[[[(sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m]))
        for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
    Ric=sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            acc=0
            for l in range(3):
                acc+=sp.diff(Gam[l][i][j],X[l])-sp.diff(Gam[l][i][l],X[j])
                for m in range(3):
                    acc+=Gam[l][l][m]*Gam[m][i][j]-Gam[l][j][m]*Gam[m][i][l]
            Ric[i,j]=sp.cancel(sp.together(acc))
    Rs=sp.cancel(sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3)))
    M=-gi*(Ric-Rs*g/2)
    t=time.time()
    detM=sp.cancel(sp.together(sp.expand(
        M[0,0]*M[1,1]*M[2,2]-M[0,0]*M[1,2]*M[2,1]-M[0,1]*M[1,0]*M[2,2]
       +M[0,1]*M[1,2]*M[2,0]+M[0,2]*M[1,0]*M[2,1]-M[0,2]*M[1,1]*M[2,0])))
    print(f"  [{tag}] det built {time.time()-t:.0f}s",flush=True)
    return (sp.lambdify((chi,th,e),detM,'numpy'),
            sp.lambdify((chi,th,e),sp.sqrt(sp.factor(g.det())),'numpy'))

def J(fd,fv,ev,n=300):
    x,w=np.polynomial.legendre.leggauss(n); C=(x+1)*np.pi/2; W=w*np.pi/2
    CC,TT=np.meshgrid(C,C,indexing='ij'); WW=np.outer(W,W)
    d=np.broadcast_to(np.asarray(fd(CC,TT,ev),dtype=float),CC.shape)
    v=np.broadcast_to(np.asarray(fv(CC,TT,ev),dtype=float),CC.shape)
    return 2*np.pi*np.sum(WW*np.sqrt(np.abs(d))*v), float(d.min())

prof = sp.sin(chi)**3*sp.cos(chi)*sp.cos(th)     # pole-regular dipole

# background ellipsoid of revolution in E^4: x = (a sin(chi) nhat, b cos(chi))
# induced metric  g = (a^2cos^2 + b^2 sin^2) dchi^2 + a^2 sin^2 dOmega^2   -- REALIZABLE, CONVEX
import sys
CASES={"R":(1,1,"round a=b=1"),"E":(1,sp.Rational(3,2),"ellipsoid b/a=1.5"),"F":(1,sp.Rational(1,2),"ellipsoid b/a=0.5")}
if len(sys.argv) < 2:
    print(f"runs one case per call: python3 {__file__.split('/')[-1]} <case>, case in {list(CASES)}"); sys.exit(0)
for (a,b,tag) in [CASES[sys.argv[1]]]:
    A0 = sp.sqrt(a**2*sp.cos(chi)**2 + b**2*sp.sin(chi)**2)
    Phi = a*sp.sin(chi)
    fd,fv = build(A0,Phi,prof,tag)
    J0,dm0 = J(fd,fv,0.0)
    print(f"  {tag}:  J(eps=0) - 2pi^2 = {J0-TP:+.3e}   (realizable => must be 0)   min detM={dm0:.4f}")
    print(f"   {'eps':>7} {'J-2pi^2':>14} {'/eps':>12} {'/eps^2':>12} {'/eps^4':>11} {'minM':>8}")
    for ev in (0.02,0.04,0.08,0.16):
        Jv,dm = J(fd,fv,ev); d=Jv-TP
        print(f"   {ev:7.3f} {d:14.4e} {d/ev:12.4e} {d/ev**2:12.4e} {d/ev**4:11.5f} {dm:8.4f}",flush=True)
    print()
