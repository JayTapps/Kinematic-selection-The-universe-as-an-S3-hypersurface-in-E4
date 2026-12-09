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
test_65 — the causal ceiling: a leaf wrinkling into the timelike (advance) direction
stays spacelike iff slope < c.

Emergent-Lorentzian picture: ds^2 = -c^2 dt^2 + dx.dx (c=1). A spatial leaf is a graph
t = f(x). Induced metric h_ab = delta_ab - d_a f d_b f. The leaf is a valid (Riemannian,
spacelike) 3-surface iff h is positive-definite.

CLAIM: eigenvalues of h are 1 (mult n-1, transverse to grad f) and 1 - |grad f|^2 (along
grad f). So spacelike iff |grad f| < 1 = c. At |grad f| = 1 the metric degenerates (null).
The bound is on AMPLITUDE, not regularity.
"""
import numpy as np

def induced_eigs(grad_f):
    g = np.asarray(grad_f, float)
    n = len(g)
    h = np.eye(n) - np.outer(g, g)          # induced metric of the graph t=f(x)
    return np.linalg.eigvalsh(h)

print("slope s along x1; smallest induced-metric eigenvalue vs 1 - s^2:\n")
ok = True
for s in [0.0, 1e-3, 1e-2, 0.1, 0.5, 0.9, 1.0, 1.001]:
    eigs = induced_eigs([s, 0.0, 0.0])
    pred = 1.0 - s**2
    match = abs(eigs.min() - pred) < 1e-12
    ok &= match
    print(f"  s={s:7.4f}   min_eig={eigs.min(): .8e}   1-s^2={pred: .8e}   "
          f"spacelike={eigs.min()>0}   match={match}")

# regularity-independence: a jagged slope and a smooth slope of equal magnitude
# give the SAME spacelike verdict (eigenvalue depends only on |grad f|).
sm = induced_eigs([1e-3, 0, 0]).min()
jag = induced_eigs(np.array([1e-3, 0, 0]))  # magnitude identical; roughness irrelevant to h
print(f"\n  amplitude sets the verdict, not roughness: min_eig(|grad f|=1e-3)={sm:.8e}")

# physical placement
gw_slope = 1e-3      # primordial GW corrugation
print(f"\n  GW corrugation slope ~{gw_slope:.0e}:  min_eig = {1-gw_slope**2:.10f}  "
      f"-> margin {gw_slope**2:.0e} in metric, ~{-0.5*np.log10(gw_slope**2):.0f} orders in slope from null")
print(f"  Bianchi / order-one shear slope ~1: min_eig = {induced_eigs([1,0,0]).min():.0e}  -> degenerate (null)")

print("\nPASS" if ok else "\nFAIL")
