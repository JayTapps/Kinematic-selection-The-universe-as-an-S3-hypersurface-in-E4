# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: MB_bundle README: superseded by test_348_second_variation_conformal.py (and test_158_reduction_vs_J.py).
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
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP
S,C=sp.sin(chi),sp.cos(chi)
gam=sp.diag(1,S**2,S**2*sp.sin(th)**2)
Y=(3*sp.cos(th)**2-1)/2; Lam=6
Tth=sp.diff(Y,th,2)+Lam*Y/2; Tph=-sp.sin(th)**2*Tth
a=S**4; b=(S**2*sp.diff(a,chi)+3*S*C*a)/Lam; cc=-a*S**2/2
d=-S**2*(sp.diff(b,chi)+2*(C/S)*b-a/2)/(1-sp.Rational(Lam,2))
h=sp.zeros(3,3); h[0,0]=a*Y; h[0,1]=h[1,0]=b*sp.diff(Y,th)
h[1,1]=cc*Y+d*Tth; h[2,2]=cc*sp.sin(th)**2*Y+d*Tph
g = gam + e*h                                    # NOT diagonal: h_chitheta != 0
t=time.time(); Cm=compile_metric(g); print(f"compiled {time.time()-t:.0f}s",flush=True)
TPv=2*np.pi**2
J0,_=J(Cm,0.0,n=260)
print(f"background J-2pi^2 = {J0-TPv:+.3e}\n")
print(f"  {'eps':>8} {'J-J0':>15} {'/eps^2':>14}")
res=[]
for ev in (0.004,0.008,0.016,0.032):
    Jv,_=J(Cm,ev,n=260); dd=Jv-J0; res.append((ev,dd/ev**2))
    print(f"  {ev:8.4f} {dd:15.6e} {dd/ev**2:14.5f}",flush=True)
c0=2*res[0][1]-res[1][1]
print(f"\n  extrapolated (eps->0): {c0:.4f}")
pred=np.load('/tmp/pred.npy')[3]
print(f"  LAW predicts:          {pred:.4f}")
print(f"  ratio measured/predicted = {c0/pred:.6f}")
