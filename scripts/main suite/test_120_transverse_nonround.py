# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: MB_bundle README: superseded by test_348_second_variation_conformal.py; general-background meagerness route retracted in RETRACTIONS M10, replaced by test_227_global_meagerness_symbol.py.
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
Tth = sp.Rational(3,2)*sp.sin(th)**2
f   = sp.sin(chi)**4
print("STEP 3 (transverse direction): is delta^2 J < 0 at NON-ROUND realizable backgrounds?")
print("  background  A0 = 1 + c sin^2(chi),  Phi = sin(chi)   [realizable, convex, non-round for c>0]")
print("  perturbation  h_ab = eps * f(chi) * T_ab[Y2]         [carries a TT part]\n")
print(f"  {'c':>5} {'J0-2pi^2':>12} {'|':>2} {'eps':>6} {'J-J0':>13} {'/eps^2':>11}   extrapolated")
for cv in (0, sp.Rational(1,4), sp.Rational(1,2), 1, 2):
    A0 = 1 + cv*sp.sin(chi)**2
    S2 = sp.sin(chi)**2
    g = sp.diag(A0**2, S2 + e*f*Tth, sp.sin(th)**2*(S2 - e*f*Tth))
    C = compile_metric(g)
    J0,_ = J(C,0.0)
    cs=[]
    for ev in (0.01,0.02):
        Jv,_ = J(C,ev); cs.append((Jv-J0)/ev**2)
    ext = 2*cs[0]-cs[1]
    print(f"  {str(cv):>5} {J0-TP:12.3e} {'|':>2} {0.01:6.3f} {cs[0]*1e-4:13.4e} {cs[0]:11.4f}   c0 = {ext:9.4f}",flush=True)
    print(f"  {'':5} {'':12} {'|':>2} {0.02:6.3f} {cs[1]*4e-4:13.4e} {cs[1]:11.4f}",flush=True)
