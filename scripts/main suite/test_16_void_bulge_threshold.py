# Classification: RETIRED (RETRACTIONS F1)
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
test_16_void_bulge_threshold.py  (KO framework)

QUESTION
A void region (psi < 0 metric perturbation) violates the necessary embedding
condition det(M) >= 0 for a hypersurface in E^4 (see test_15). The framework's
differential-advance mechanism (u(x) = u0*sqrt(-g_tt); voids advance faster,
bulging ahead in w4) adds a bulge w(r) to the brane. Does the bulge rescue
embeddability, and what amplitude is required?

METHOD (exact for spherical symmetry)
3-metric: ds^2 = F(r) dr^2 + Q(r) dOmega^2 with
   F = (1 + 2 psi) + w'(r)^2     (bulge adds radial proper length)
   Q = (1 + 2 psi) r^2
In proper-radius form ds^2 = dtau^2 + q(tau)^2 dOmega^2 the curvature operator
is diagonal: K_tan-tan = (1 - q'^2)/q^2, K_rad-tan = -q''/q, and
   det M = K_tt * K_rt^2   =>   sign(det M) = sign(1 - q'^2).
NECESSARY embedding condition: |dq/dtau| <= 1 everywhere.

PROFILES (this test: free bulge shape, uncompensated Gaussian void)
   psi(r) = -A exp(-r^2 / 2 s^2)
   w(r)   =  B exp(-r^2 / 4 s^2)   <- broader profile (decay length sqrt(2)
                                       longer); analytics show the bulge tail
                                       must decay at HALF the rate of psi
                                       (w'^2 must track psi', so w ~ sqrt-profile)

ANALYTIC PREDICTION
Linearised condition: r psi' <= w'^2 / 2  everywhere
=> threshold B* = 2*sqrt(2) * s * sqrt(A)   (square-root law: O(sqrt(eps))
   embedding response to an O(eps) metric perturbation)

RESULT (this run): B*/(s*sqrt(A)) = 2.84 across A in [0.0025, 0.04];
matches 2*sqrt(2) = 2.828 to ~0.5%.

STATUS
- Necessary condition only (Codazzi not checked).
- Free bulge shape. The physically locked shape (w tracking the potential of a
  COMPENSATED void) FAILS structurally -- see test_17. This test establishes
  the scaling law and that the mechanism is the right kind; test_17 establishes
  what actually closes it.
"""
import numpy as np

def min_cond(A, B, s=1.0, rmax=8.0, n=400000):
    r = np.linspace(1e-9, rmax, n)
    e2 = np.exp(-r**2/(2*s**2)); e4 = np.exp(-r**2/(4*s**2))
    psi  = -A*e2
    dpsi =  A*(r/s**2)*e2                      # analytic derivative
    dw   = -B*(r/(2*s**2))*e4                  # analytic derivative
    F = (1+2*psi) + dw**2
    dq_dr = np.sqrt(1+2*psi) + r*dpsi/np.sqrt(1+2*psi)
    qp = dq_dr/np.sqrt(F)                      # dq / d(proper radius)
    return np.min(1 - qp**2)

def threshold(A, s=1.0):
    lo, hi = 0.0, 5.0
    for _ in range(60):
        mid = (lo+hi)/2
        if min_cond(A, mid, s) >= 0: hi = mid
        else: lo = mid
    return hi

if __name__ == "__main__":
    A0, s0 = 0.01, 1.0
    print("A=%.4g, sigma=%.1f" % (A0, s0))
    print(f"{'B':>8} {'min(1-q_p^2)':>14} {'embeds?':>8}")
    for Bv in [0.0, 0.05, 0.10, 0.20, 0.25, 0.28, 0.30, 0.35, 0.50]:
        v = min_cond(A0, Bv, s0)
        print(f"{Bv:8.3f} {v:14.4e} {'YES' if v >= 0 else 'no':>8}")

    print("\nsqrt-law: prediction B* = 2*sqrt(2)*sigma*sqrt(A)")
    for A1 in [0.0025, 0.01, 0.04]:
        Bstar = threshold(A1)
        pred  = 2*np.sqrt(2)*np.sqrt(A1)
        print(f"A={A1:7.4f}: B* = {Bstar:.4f}  predicted {pred:.4f}"
              f"  ratio B*/(s*sqrt(A)) = {Bstar/np.sqrt(A1):.4f}")
