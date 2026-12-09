# Classification: RETIRED (RETRACTIONS F1). A main-suite copy of `pre sep 2026 scripts_superseded/retired/
# test_18_J_sensitivity.py`; the J-factor void-embedding line it served is retracted. Nothing replaces it.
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
test_18: sensitivity of J = H0 int (Phi(t)/Phi0) dt to modelling choices.
KO-A derivation gives psi_leaf = -Phi(1-J): the residual (J-1) is the
surviving void signature on the brane leaf. Is J > 1 robust?
Vary: early-time cutoff, Omega_m, and add a crude radiation-era Phi
suppression (Phi const in matter era, damped before equality).
"""
import numpy as np
from scipy.integrate import quad

def J_value(Om=0.315, a_min=1e-4, a_eq=2.94e-4, suppress_early=False):
    OL = 1.0 - Om
    E = lambda a: np.sqrt(Om/a**3 + OL)
    def D(a):
        v,_ = quad(lambda x: 1.0/(x*E(x))**3, 1e-7, a, limit=200)
        return 2.5*Om*E(a)*v
    D0 = D(1.0)
    aa = np.linspace(a_min, 1.0, 4000)
    Da = np.array([D(x) for x in aa])
    phi = (Da/aa)/D0
    if suppress_early:
        phi = phi/(1.0 + a_eq/aa)        # crude: Phi -> 0 deep in radiation era
    return np.trapezoid(phi/(aa*E(aa)), aa)

print(f"{'variant':>42} {'J':>7} {'J-1':>8}")
for label, kw in [
    ("baseline (Om=0.315, a_min=1e-4)", dict()),
    ("a_min = 1e-3", dict(a_min=1e-3)),
    ("a_min = 0.01", dict(a_min=0.01)),
    ("a_min = 0.1 (only z<9 counted)", dict(a_min=0.1)),
    ("Om = 0.27", dict(Om=0.27)),
    ("Om = 0.36", dict(Om=0.36)),
    ("radiation-era suppression on", dict(suppress_early=True)),
    ("suppression + a_min=1e-3", dict(suppress_early=True, a_min=1e-3)),
]:
    Jv = J_value(**kw)
    print(f"{label:>42} {Jv:7.3f} {Jv-1:+8.3f}")
