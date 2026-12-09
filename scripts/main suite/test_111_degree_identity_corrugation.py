# Classification: REPLACED BY test_347_degree_identity.py
# Note: MB_bundle README: superseded by test_347_degree_identity.py (and test_154_J_degree_verification.py).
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

import numpy as np
TP = 2*np.pi**2

# Corrugated leaf of revolution in E^4, unit background radius R=1.
#   profile angle  psi(s) = s + A sin(k*2*s),  s in [0,pi]  (k full cycles)
#   Phi_s = cos psi, Z_s = sin psi ;  kappa_mer = psi_s, kappa_sph = sin(psi)/Phi
#   det K dV = 4pi sin^2(psi) dpsi
# A is exactly the CORRUGATION SLOPE (normal displacement u ~ (A/w)cos, u_s ~ A).
# wavelength lambda = pi/k  in units of R.

def leaf(A, k, N=4_000_00):
    s = np.linspace(0, np.pi, N)
    psi = s + A*np.sin(2*k*s)
    dpsi = 1 + 2*k*A*np.cos(2*k*s)          # = kappa_mer
    w = np.sin(psi)**2
    signed = 4*np.pi*np.trapezoid(w*dpsi, s)
    unsigned = 4*np.pi*np.trapezoid(w*np.abs(dpsi), s)
    Phi = np.concatenate([[0], np.cumsum(np.diff(s)*0.5*(np.cos(psi[:-1])+np.cos(psi[1:])))])
    closure = Phi[-1]                        # must return to the axis
    return signed, unsigned, dpsi.min(), Phi[1:-1].min(), closure

print("SIGNED integral = deg(nu)*|S^3| = 2pi^2 : TOPOLOGICAL, must be A-independent")
print(f"  target 2pi^2 = {TP:.10f}")
print(f"  {'A (slope)':>10} {'k':>5} {'signed':>16} {'rel err':>10} {'min kappa_mer':>14} {'closure':>10}")
for A, k in [(0.0,1),(0.05,1),(0.30,1),(0.05,8),(0.30,8),(0.02,40),(0.30,40)]:
    sg, un, mk, mp, cl = leaf(A,k)
    print(f"  {A:10.3f} {k:5d} {sg:16.10f} {abs(sg-TP)/TP:10.2e} {mk:14.4f} {cl:10.2e}")

print("\nUNSIGNED J = int |det K| dV : sign flips iff min kappa_mer < 0 iff 2kA > 1")
print(f"  {'A (slope)':>10} {'k':>5} {'2kA':>8} {'J/2pi^2':>12} {'flips?':>7} {'4Ak/pi (asym)':>15}")
for k in (1, 8, 40):
    for A in (0.001, 0.01, 0.05, 0.10, 0.30):
        sg, un, mk, mp, cl = leaf(A,k)
        print(f"  {A:10.3f} {k:5d} {2*k*A:8.3f} {un/TP:12.6f} {'YES' if mk<0 else ' no':>7} {4*A*k/np.pi:15.4f}")
    print()

print("threshold check: flips start exactly at 2kA = 1  (i.e. slope s = lambda/(2 pi R))")
for k in (1,5,20):
    for A in (0.99/(2*k), 1.01/(2*k)):
        sg, un, mk, _, _ = leaf(A,k)
        print(f"  k={k:3d}  2kA={2*k*A:.3f}   min kappa_mer={mk:+.5f}   J/2pi^2={un/TP:.8f}")
