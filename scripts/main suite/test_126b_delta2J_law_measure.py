#!/usr/bin/env python3
# Classification: REPLACED BY test_158_reduction_vs_J.py
# Note: Superseded by test_158_reduction_vs_J.py and test_348_second_variation_conformal.py.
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

"""C4 measurement stage -- independent measurement of delta^2 J for the three TT tensors."""
import sympy as sp, numpy as np, time
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP
S,C=sp.sin(chi),sp.cos(chi)
gam=sp.diag(1,S**2,S**2*sp.sin(th)**2)
Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
def TT(a):
    b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; cc=-a*S**2/2
    d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
    h=sp.zeros(3,3); h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
    h[1,1]=cc*Y+d*Tth; h[2,2]=cc*sp.sin(th)**2*Y+d*Tph
    return h
import sys
ALL={'a = sin^4':S**4,'a = sin^4 (1-3cos^2)':S**4*(1-3*C**2),'a = sin^8':S**8}
if len(sys.argv) < 2:
    print(f"runs one case per call: python3 {__file__.split('/')[-1]} <case>, case in {list(ALL)}"); sys.exit(0)
k=sys.argv[1]; CASES={k:ALL[k]}
pred=np.load('/tmp/c4pred.npy',allow_pickle=True).item()
TPv=2*np.pi**2
print(f"{'case':24s} {'mu_eff':>9} {'measured':>13} {'predicted':>13} {'ratio':>9}")
for nm,a in CASES.items():
    h=TT(a); g=gam+e*h
    Cm=compile_metric(g); J0,_=J(Cm,0.0,n=240)
    res=[]
    for ev in (0.003,0.006):
        Jv,_=J(Cm,ev,n=240); res.append((ev,(Jv-J0)/ev**2))
    c0=2*res[0][1]-res[1][1]
    n0,n1,n2,p=pred[nm]
    print(f"{nm:24s} {n1/n0:9.4f} {c0:13.4f} {p:13.4f} {c0/p:9.6f}",flush=True)
