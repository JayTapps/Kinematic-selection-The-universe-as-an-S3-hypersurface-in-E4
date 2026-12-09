# Classification: REPLACED BY test_70_sigw_kernel.py
# Note: TEST_INDEX & RETRACTIONS F4: order-of-magnitude guess pinned by gated test_70_sigw_kernel.py.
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
test_59 — residual / wrinkle budget.   *** TENTATIVE ESTIMATE — NOT A CONFIRMED RESULT ***

The leaf metric = (radial graph) + (residual trace-free part h_res).  The radial graph
absorbs EXACTLY tracefree(df df) -- the local gradient-squared shear.  Whatever is left over
(the non-local / second-order induced-tensor remainder) must be taken up by an extra wrinkle.

RIGOROUS part (from test_58): a wrinkle w changes the trace-free metric by ~ (d w)^2, so
    wrinkle slope  =  sqrt( residual amplitude ).

UNCONFIRMED part: the residual amplitude itself.  We only have an order-of-magnitude guess,
residual ~ zeta^2 (second order in the curvature perturbation), times an unknown O(1)-O(100)
mode-coupling factor.  The precise multi-scale amplitude REQUIRES full second-order
cosmological perturbation theory on the closed background, which has NOT been done.
==> Treat the "within budget" conclusion below as plausible-but-unverified.
"""
import math
A_s   = 2.1e-9                       # Planck scalar amplitude
zeta  = math.sqrt(A_s)               # rms curvature perturbation ~ 4.6e-5
budget = 5e-3                        # reference "negligible" wrinkle slope (from void work)
slope = lambda amp: math.sqrt(amp)

print(f"zeta_rms (first order)      ~ {zeta:.2e}")
print(f"reference budget slope      ~ {budget:.0e}   (NOT a hard threshold; finite bending")
print( "                                       holds for any smooth wrinkle regardless)")
print("\n  residual amp (guess)   wrinkle slope    slope/budget   status")
for label, C in [("~zeta^2 (large scale)", 1), ("x10", 10), ("x100", 100), ("x1e4 (implausible)", 1e4)]:
    amp = C*zeta**2; s = slope(amp)
    print(f"  {label:22s} {amp:.2e}   {s:.2e}    {s/budget:8.3f}    {'within' if s<budget else 'AT/OVER'}")

amp_needed = budget**2
print(f"\nresidual amplitude that would reach the budget: {amp_needed:.1e}"
      f"  (= {amp_needed/zeta**2:.0e} x zeta^2)")
print("\nCAVEAT: amplitude unconfirmed. The slope=sqrt(amp) relation is rigorous; the amplitude")
print("is an order-of-magnitude guess. Full 2nd-order CPT on the closed background is required")
print("to turn this into a real number. The induced-tensor remainder is, physically, a small")
print("PREDICTED second-order signature (scalar-induced shear on the leaf), not a wall.")
