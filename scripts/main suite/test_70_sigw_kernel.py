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
test_70_sigw_kernel.py -- pin the 'order-one transfer factor' of the
radiation-era scalar-induced gravitational-wave kernel (the open piece named
in Paper IV Sec. 7 and in test_63b's caveats).

Computes the standard late-time, oscillation-averaged induced-tensor power
for a scale-invariant curvature spectrum P_zeta = A_s during radiation
domination, using the analytic RD kernel (Kohri & Terada 2018; Espinosa,
Racco & Riotto 2018; conventions as in Domenech's 2021 review):

  Omega_GW(k) = (1/6) * Int du dv  K_geom(u,v) * I2bar(u,v) * A_s^2,
  region |1-u| <= v <= 1+u, u in (0, inf),
  K_geom = [ (4v^2 - (1+v^2-u^2)^2) / (4uv) ]^2,
  I2bar  = (1/2) [ 3(u^2+v^2-3) / (4 u^3 v^3) ]^2 *
           [ ( -4uv + (u^2+v^2-3) L )^2 + pi^2 (u^2+v^2-3)^2 Theta(u+v-sqrt3) ],
  L = ln | (3-(u+v)^2) / (3-(u-v)^2) |.

Literature anchor for the scale-invariant result: Omega_GW / A_s^2 ~ 0.82.

Translation used by the framework: the corrugation carries the induced wave
at horizon crossing; mapping the late-time envelope back with the 1/x^2
falloff gives an effective crossing strain h_eff = sqrt(24 Omega) and hence

  corrugation slope = sqrt(h_eff) = (24 Omega/A_s^2)^{1/4} * sqrt(A_s)
                    = C * sqrt(A_s).

The fourth root makes C insensitive to convention: a stray factor 2 in the
normalization moves C by 19%. This test computes C and re-runs the Paper IV
Sec. 5 comparison with the pinned number.
"""
import numpy as np
from scipy import integrate

S3 = np.sqrt(3.0)

def I2bar(u, v):
    y = u * u + v * v - 3.0
    pref = 0.5 * (3.0 * y / (4.0 * u**3 * v**3))**2
    L = np.log(abs((3.0 - (u + v)**2) / (3.0 - (u - v)**2)))
    res = (-4.0 * u * v + y * L)**2
    if u + v > S3:
        res += (np.pi * y)**2
    return pref * res

def K_geom(u, v):
    return ((4.0 * v * v - (1.0 + v * v - u * u)**2) / (4.0 * u * v))**2

def integrand(v, u):
    return K_geom(u, v) * I2bar(u, v)

def inner(u):
    lo, hi = abs(1.0 - u) + 1e-12, 1.0 + u - 1e-12
    pts = [x for x in (S3 - u,) if lo < x < hi]
    val, _ = integrate.quad(integrand, lo, hi, args=(u,), points=pts,
                            limit=300, epsabs=1e-12, epsrel=1e-10)
    return val

# outer integral: split at the kink u=1 and the resonance-related scales
val1, _ = integrate.quad(inner, 1e-6, 1.0, limit=400, epsrel=1e-9,
                         points=[S3 - 1.0])
val2, _ = integrate.quad(inner, 1.0, 10.0, limit=400, epsrel=1e-9,
                         points=[S3, S3 / 2.0 + 0.5])
val3, _ = integrate.quad(inner, 10.0, 400.0, limit=200, epsrel=1e-8)
tail = inner(400.0) * 400.0            # crude bound, integrand ~ log^2(u)/u^4
J = val1 + val2 + val3
Omega_over_A2 = J / 6.0

print(f"double integral J                 = {J:.4f}")
print(f"Omega_GW / A_s^2 (scale-inv, RD)  = {Omega_over_A2:.4f}"
      f"   [literature anchor ~ 0.82; UV tail bound {tail:.1e}]")

ok_norm = 0.5 < Omega_over_A2 < 1.3
C = (24.0 * Omega_over_A2)**0.25
print(f"pinned transfer factor  C = (24 Omega/A^2)^(1/4) = {C:.3f}"
      f"   (was 'order one, not pinned')")

# ---- rerun the Paper IV Sec. 5 comparison with the pinned number ------------
As, r = 2.1e-9, 0.034
slope_sigw = C * np.sqrt(As)
slope_prim = (r * As)**0.25
ratio = slope_prim / slope_sigw
r_cross = 24.0 * Omega_over_A2 * As
print(f"\npinned scalar-induced corrugation slope = {slope_sigw:.2e}"
      f"   (order-of-magnitude value was 4.6e-5)")
print(f"primordial slope at r = {r}            = {slope_prim:.2e}")
print(f"margin primordial / scalar-induced      = {ratio:.0f}x"
      f"   (was ~63x at C = 1)")
print(f"crossover requires r < 24 Omega = {r_cross:.1e}"
      f"   -> still never, for any realistic r")
print(f"convention insensitivity: factor-2 normalization slip moves C by"
      f" {(2**0.25-1)*100:.0f}% only (fourth root).")

ok = ok_norm and ratio > 10.0 and r_cross < 1e-6
print(f"\n{'PASS' if ok else 'FAIL'}: radiation-era kernel pinned at"
      f" C = {C:.2f}; the Sec. 5 hierarchy and the retirement of the r-bound"
      f"\nare unchanged and now rest on a computed transfer, not an assumed"
      f" order-one factor.\nOutstanding (unchanged): the gauge-matched"
      f" smooth-vs-corrugated split and the\ncurved-S^3 kernel correction"
      f" (the DC piece of that correction is test_69).")
