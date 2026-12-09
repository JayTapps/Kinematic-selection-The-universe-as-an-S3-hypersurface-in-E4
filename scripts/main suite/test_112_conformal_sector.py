# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: MB_bundle README: superseded by test_348_second_variation_conformal.py (exact conformal quartic coefficients and radical).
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

import numpy as np, sympy as sp
TP = 2*np.pi**2
chi, th, ph, e = sp.symbols('chi theta phi epsilon', real=True)

# unit S^3:  gamma = dchi^2 + sin^2 chi (dth^2 + sin^2 th dph^2)
s, t = sp.sin(chi), sp.sin(th)
gam  = sp.diag(1, s**2, (s*t)**2)
gi   = gam.inv()
X = [chi, th, ph]
Gam = [[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
                         for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]

def build(v):
    dv  = [sp.diff(v, X[i]) for i in range(3)]
    H   = sp.Matrix(3,3, lambda i,j: sp.diff(v, X[i], X[j]) - sum(Gam[l][i][j]*dv[l] for l in range(3)))
    Hm  = gi*H                                   # (nabla^2 v)^a_b
    Lap = sp.trace(Hm)
    Cm  = gi*sp.Matrix(3,3, lambda i,j: dv[i]*dv[j])
    A   = sp.eye(3)*(1 - e*Lap) + e*Hm - e**2*Cm
    # lambdify each entry separately to keep shapes homogeneous
    return [[sp.lambdify((chi,th,ph,e), A[i,j], 'numpy') for j in range(3)] for i in range(3)]

def integrate(Af, eps, n=48):
    # Gauss-Legendre in chi and th, trapezoid (periodic) in ph
    xc,wc = np.polynomial.legendre.leggauss(n); C = (xc+1)*np.pi/2; WC = wc*np.pi/2
    xt,wt = np.polynomial.legendre.leggauss(n); T = (xt+1)*np.pi/2; WT = wt*np.pi/2
    P = np.linspace(0,2*np.pi,2*n,endpoint=False); WP = np.full(2*n, 2*np.pi/(2*n))
    tot = 0.0
    for i,c in enumerate(C):
        for j,tt in enumerate(T):
            blk = np.empty((len(P),3,3))
            for a in range(3):
                for b in range(3):
                    val = Af[a][b](c, tt, P, eps)
                    blk[:,a,b] = np.broadcast_to(np.asarray(val, dtype=float), P.shape)
            ev = np.linalg.eigvals(blk)
            if np.any(ev.real <= 0) or np.any(abs(ev.imag) > 1e-9): return np.nan
            d = np.linalg.det(blk)
            tot += WC[i]*WT[j]*np.sum(WP*np.sqrt(d))*np.sin(c)**2*np.sin(tt)
    return tot

# ---- S^3 embedding coords
x1 = sp.sin(chi)*sp.sin(th)*sp.cos(ph); x2 = sp.sin(chi)*sp.sin(th)*sp.sin(ph)
x3 = sp.sin(chi)*sp.cos(th);            x4 = sp.cos(chi)

CASES = {
 "zonal l=2   (Q eigs 3,-1,-1,-1)" : 3*x4**2 - (x1**2+x2**2+x3**2),
 "NON-zonal l=2  (Q eigs 1,-1,0,0)": 2*x1*x2,
 "NON-zonal l=2  generic Q"        : 2*x1*x2 + 3*x2*x3 - x1*x4 + (x1**2 - x3**2),
 "l=3 non-zonal"                   : x1*x2*x3,
 "NON-harmonic generic"            : x1*x2 + x3**3 + sp.Rational(1,2)*x4**2*x1,
}


TPx = 2*np.pi**2
x1 = sp.sin(chi)*sp.sin(th)*sp.cos(ph); x2 = sp.sin(chi)*sp.sin(th)*sp.sin(ph)
x3 = sp.sin(chi)*sp.cos(th);            x4 = sp.cos(chi)
CASES = {
 "zonal l=2  [realizable control]" : 3*x4**2 - (x1**2+x2**2+x3**2),
 "NON-zonal l=2  (Q eigs 1,-1,0,0)": 2*x1*x2,
 "NON-zonal l=2  generic Q"        : 2*x1*x2 + 3*x2*x3 - x1*x4 + (x1**2 - x3**2),
 "l=3 non-zonal"                   : x1*x2*x3,
 "NON-harmonic generic"            : x1*x2 + x3**3 + sp.Rational(1,2)*x4**2*x1,
}
print(f"branch check = M positive definite (local convexity), not just det M > 0")
print(f"exact target 2*pi^2 = {TPx:.12f}\n")
for name, v in CASES.items():
    Af = build(v)
    print(f"--- {name}")
    prev=None
    for eps in (0.02,0.03,0.04,0.06):
        Jp = integrate(Af, eps); Jm = integrate(Af, -eps)
        dp = Jp-TPx
        line = f"    eps={eps:5.3f}  J-2pi^2 = {dp:12.4e}"
        if not np.isnan(Jm): line += f"   J(-eps)-2pi^2 = {Jm-TPx:12.4e}"
        if prev is not None and not np.isnan(dp) and prev[1]!=0:
            p = np.log(abs(dp/prev[1]))/np.log(eps/prev[0])
            line += f"   local power = {p:5.2f}"
        print(line)
        if not np.isnan(dp): prev=(eps,dp)
    print()
