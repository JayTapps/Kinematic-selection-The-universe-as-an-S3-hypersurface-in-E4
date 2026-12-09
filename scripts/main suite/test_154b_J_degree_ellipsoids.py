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

"""P4 redone: genuine hypersurfaces of revolution in E^4, not reparametrisations.

x = (Phi(t) n_hat, Z(t)),  n_hat in S^2.
  |v| = sqrt(Phi'^2 + Z'^2)
  kappa_sph = Z'/(|v| Phi)   (twice)
  kappa_mer = (Phi'Z'' - Z'Phi'')/|v|^3
  dV        = 4 pi Phi^2 |v| dt
=> det K dV = 4 pi Z'^2 (Phi'Z'' - Z'Phi'') / |v|^4  dt
Adaptive quadrature, so endpoint behaviour is handled.
"""
import numpy as np
from scipy.integrate import quad
TWO_PI2 = 2*np.pi**2

def J(Phi, dPhi, d2Phi, Z, dZ, d2Z, t0=0.0, t1=np.pi, signed=False):
    def f(t):
        v2 = dPhi(t)**2 + dZ(t)**2
        num = 4*np.pi * dZ(t)**2 * (dPhi(t)*d2Z(t) - dZ(t)*d2Phi(t))
        val = num / v2**2
        return val if signed else abs(val)
    out = 0.0
    # split to help the integrator at the poles
    edges = np.linspace(t0, t1, 9)
    for a,b in zip(edges[:-1], edges[1:]):
        out += quad(f, a, b, limit=400, epsabs=1e-13, epsrel=1e-13)[0]
    return out

print("ellipsoids of revolution  Phi = b sin t, Z = a cos t")
print("%8s %8s %18s %12s" % ("a","b","J","|J-2pi^2|"))
ok = True
for a,b in [(1,1),(3,1),(10,1),(30,1),(1,3),(1,10),(1,30),(0.1,1),(1,0.1)]:
    Phi   = lambda t,b=b: b*np.sin(t)
    dPhi  = lambda t,b=b: b*np.cos(t)
    d2Phi = lambda t,b=b: -b*np.sin(t)
    Z     = lambda t,a=a: a*np.cos(t)
    dZ    = lambda t,a=a: -a*np.sin(t)
    d2Z   = lambda t,a=a: -a*np.cos(t)
    Jv = J(Phi,dPhi,d2Phi,Z,dZ,d2Z)
    err = abs(Jv-TWO_PI2); ok &= err < 1e-8
    print("%8.2f %8.2f %18.12f %12.2e" % (a,b,Jv,err))

print("\nnon-ellipsoidal convex profile  Phi = sin t (1 + c sin^2 t)")
for c in [0.1,0.3,0.6]:
    Phi   = lambda t,c=c: np.sin(t)*(1+c*np.sin(t)**2)
    dPhi  = lambda t,c=c: np.cos(t)*(1+3*c*np.sin(t)**2)
    d2Phi = lambda t,c=c: -np.sin(t)*(1+3*c*np.sin(t)**2)+6*c*np.sin(t)*np.cos(t)**2
    Z     = lambda t: np.cos(t)
    dZ    = lambda t: -np.sin(t)
    d2Z   = lambda t: -np.cos(t)
    Jv = J(Phi,dPhi,d2Phi,Z,dZ,d2Z)
    err = abs(Jv-TWO_PI2); ok &= err < 1e-8
    print("   c=%.1f  J = %.12f   |J-2pi^2| = %.2e" % (c,Jv,err))

print("\nP4:", "PASS" if ok else "FAIL")
