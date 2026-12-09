# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: MB_bundle README: superseded by test_348_second_variation_conformal.py.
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

import sympy as sp, numpy as np
from ks_jlib import *   # compile_metric / evaluate / J / chi, th, e, TP
r=chi; S,C=sp.sin(r),sp.cos(r); ST,CT=sp.sin(th),sp.cos(th); TPv=2*np.pi**2
def met(d,sv):
    fp=4*S**3*C
    g=sp.zeros(3,3)
    g[0,0]=1+2*d*fp*C*CT+d**2*fp**2
    g[0,1]=g[1,0]=sv*(-d*fp*S*ST)
    g[1,1]=S**2; g[2,2]=S**2*ST**2
    return g
print("CONVEXITY: J at the tie (s=1) must be exactly 2pi^2 while the leaf is convex")
print(f"  {'delta':>7} {'J(1)-2pi^2':>15}")
for d in (0.05,0.10,0.15,0.20,0.25,0.30):
    Jv,_=J(compile_metric(met(sp.Float(d),sp.Float(1.0))),0.0,n=240)
    print(f"  {d:7.2f} {Jv-TPv:15.6e}",flush=True)
print("\nQUARTIC LAW in the detuning (convex regime)")
print(f"  {'delta':>7} {'s':>6} {'J-2pi^2':>14} {'/(s-1)^2':>12} {'/(s-1)^4':>12}")
for d in (0.05,0.10,0.15):
    for sv in (0.0,0.5,0.8):
        Jv,_=J(compile_metric(met(sp.Float(d),sp.Float(sv))),0.0,n=240)
        dd=Jv-TPv
        print(f"  {d:7.2f} {sv:6.2f} {dd:14.5e} {dd/(sv-1)**2:12.5e} {dd/(sv-1)**4:12.5e}",flush=True)
