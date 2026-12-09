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
test_62_gw_propertime_slice.py   [KS / Kinematic Selection]   -- "fence 2"

QUESTION:
    The KS leaf is the matter PROPER-TIME slice. Does a gravitational wave leave that
    leaf's 3-metric flat (wave in the lean, per test_61) or does the leaf pick up the
    tensor part?

METHOD:
    Same plane wave, two gauges, related by an explicit coordinate transformation:
      * Rosen/TT     : free test masses sit at fixed (X,Y), g_tt = -1  =>  coordinate
                       time = proper time. This IS the matter proper-time / comoving slice.
      * Brinkmann    : transverse coords x = a(u) X move with the wave  =>  NOT comoving.
    Transform Rosen -> Brinkmann to first order and read off the transverse 3-metric in
    each gauge.

RESULT:
    Rosen (proper-time) transverse 3-metric:  (1+2eps*al) dX^2 + (1+2eps*be) dY^2
        -> TT (traceless) when be = -al      =>  TENSOR sits in the intrinsic 3-metric.
    Brinkmann transverse 3-metric:            dx^2 + dy^2  (FLAT); wave is in g_uu.

    => The KS proper-time leaf is the Rosen/TT slice. It does NOT stay flat; it carries
       the GW as a transverse-traceless part of its intrinsic 3-metric, with zero lean.

CONSEQUENCE (does the embedding break? no):
    A TT 3-metric has no smooth small-deformation codim-1 embedding (test_60) but embeds
    as a finite-bending C^1 corrugation, slope ~ sqrt(strain) (Nash-Kuiper / convex
    integration scaling) -- inside the C^{1,alpha} regularity KS already accepts.
        LIGO-band   strain h ~ 1e-21         -> corrugation slope ~ 3e-11   (negligible)
        primordial  r ~ 0.06: h ~ sqrt(r A_s) ~ 1e-5 -> slope ~ 3e-3  (~ the rough budget)
    => the wrinkle budget is dominated by PRIMORDIAL TENSORS; a real budget would bound r.
"""
import sympy as sp

u, vb, xb, yb, eps = sp.symbols('u v_b x_b y_b epsilon')
new = [u, vb, xb, yb]
al, be = sp.Function('al')(u), sp.Function('be')(u)     # first-order scale factors
a, b = 1 + eps*al, 1 + eps*be                            # TT (traceless) iff be = -al

# old (Rosen) coords as functions of new (Brinkmann)
U = u
X = xb/a
Y = yb/b
V = vb - sp.Rational(1,2)*((sp.diff(a,u)/a)*xb**2 + (sp.diff(b,u)/b)*yb**2)
old = [U, V, X, Y]

# Rosen metric (order U,V,X,Y):  ds^2 = -2 dU dV + a^2 dX^2 + b^2 dY^2
gR = sp.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,a**2,0],[0,0,0,b**2]])
J = sp.Matrix([[sp.diff(old[i], new[j]) for j in range(4)] for i in range(4)])
gB = J.T * gR * J
trunc = lambda e: sum(sp.expand(e).coeff(eps, k)*eps**k for k in range(2))   # to O(eps)
gB = sp.Matrix([[sp.simplify(trunc(gB[i,j])) for j in range(4)] for i in range(4)])

rosen_T = sp.Matrix([[sp.simplify(trunc(gR[i,j])) for j in (2,3)] for i in (2,3)])
brink_T = gB[2:, 2:]

print("ROSEN (proper-time/comoving) transverse 3-metric:")
sp.pprint(rosen_T)
print("   -> TT (tensor) in the intrinsic 3-metric when be = -al\n")
print("BRINKMANN transverse 3-metric:")
sp.pprint(brink_T)
print("   -> flat; wave lives in g_uu =", sp.simplify(gB[0,0]), "\n")

rosen_is_tt = (rosen_T[0,0] != rosen_T[1,1])      # not isotropic -> carries tensor part
brink_is_flat = (brink_T == sp.eye(2))
print("PASS:" if (rosen_is_tt and brink_is_flat) else "FAIL:",
      "proper-time leaf carries the tensor part; Brinkmann (flat) is a different slicing")

# corrugation slopes
for label, h in [("LIGO-band  h~1e-21", 1e-21), ("primordial r~0.06 h~1e-5", 1e-5)]:
    print(f"   corrugation slope ~ sqrt(strain): {label:28s} -> {h**0.5:.2e}")
assert rosen_is_tt and brink_is_flat
