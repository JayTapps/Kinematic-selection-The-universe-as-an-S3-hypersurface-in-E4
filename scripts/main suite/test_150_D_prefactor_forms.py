# Classification: REPLACED BY test_337_shell_metrics_first_order.py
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

import sympy as sp
r = sp.symbols('r', positive=True)

def check(A, Phi, label):
    Ap, Php, Phpp = sp.diff(A,r), sp.diff(Phi,r), sp.diff(Phi,r,2)
    Q = (A**2 - Php**2)/(A**2*Phi**2)
    P = (Ap*Php - A*Phpp)/(A**3*Phi)
    sq = sp.sqrt(A**2 - Php**2)
    # recorded form (master 24.4a / MP 6.1.1 / errata S4)
    Drec = -sp.diff(sp.sqrt(Q)/P, r) - 2*(Php/Phi)*(sp.sqrt(Q)/P) + A*Php/(Phi**2*sq)
    # form derived from the master's own h~ components: D = f' - (Phi'/Phi) f - j, f=-sqrt(Q)/P
    Dnew = -sp.diff(sp.sqrt(Q)/P, r) + (Php/Phi)*(sp.sqrt(Q)/P) - A*Php/sq
    # curvature form: k1 = meridional, k2 = spherical
    k2 = sp.sqrt(Q); k1 = P/k2
    Dcurv = (1/k1)*sp.diff(sp.log(k1/k2), r)
    f = lambda e,v: sp.nsimplify(sp.simplify(e.subs(r,v)))
    print(f"\n{label}")
    for v in [sp.Rational(1,3), sp.Rational(1,2), sp.Rational(3,4)]:
        print(f"  r={v}: recorded={sp.N(f(Drec,v),8)}  derived={sp.N(f(Dnew,v),8)}  curvature={sp.N(f(Dcurv,v),8)}")
    print("  derived - curvature simplifies to:", sp.simplify(Dnew - Dcurv))

check(sp.Integer(1), sp.sin(r), "ROUND BASE  (A=1, Phi=sin r)  -- master says D == 0 here")
check(1+r**2/4, r-r**3/12, "B2  (A=1+r^2/4, Phi=r-r^3/12)")
check(2+r**2, r+r**2/5, "B3  (A=2+r^2, Phi=r+r^2/5)")
