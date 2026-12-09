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

r"""
test_60_tensor_boundary.py   [KS / Kinematic Selection]

CLAIM (the selection boundary, native sector):
    A codimension-1 embedding of the round S^3 into flat E^4 can realise, at FIRST
    order, ONLY conformal + gauge perturbations of the 3-metric. The transverse-
    traceless (tensor) sector is not in the achievable space at all.

    achievable  delta g_ij  =  2 vN gamma_ij  +  (nabla_i c_j + nabla_j c_i)
                               \-- conformal --/   \------- gauge -------/

    By the York decomposition the achievable set is {all trace} (+) {all longitudinal},
    whose exact orthogonal complement is the TT sector. => TT (gravitational-wave) modes
    are EXCLUDED from the native intrinsic geometry of the leaf at first order.

WHY IT MATTERS:
    This DERIVES the framework's native/inherited split (scalar/Psi = native;
    tensor/vector = inherited) from geometry, and UNIFIES with the homogeneous
    Bianchi exclusion (non-conformal shear can't embed) -- same rule, all amplitudes.

NOTE ON METHOD:
    The symbolic identity is true but sympy.simplify FAILS to reduce the messy
    trig*(arbitrary functions) difference to zero (returns a non-zero unevaluated
    expression -- a known false-negative). The decisive check is therefore NUMERICAL:
    substitute concrete arbitrary deformation functions and evaluate the difference at
    random interior points; it vanishes to machine precision.
"""
import sympy as sp, random

chi, th, ph = sp.symbols('chi theta phi')
coords = [chi, th, ph]; n = 3

# round S^3 as a unit hypersurface in E^4
nhat = sp.Matrix([sp.sin(chi)*sp.sin(th)*sp.cos(ph),
                  sp.sin(chi)*sp.sin(th)*sp.sin(ph),
                  sp.sin(chi)*sp.cos(th),
                  sp.cos(chi)])
gamma = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)
e = [sp.Matrix([sp.diff(nhat[A], coords[a]) for A in range(4)]) for a in range(n)]  # tangent basis

def chris(met):
    mi = met.inv()
    return [[[sum(mi[a,d]*(sp.diff(met[d,b],coords[c]) + sp.diff(met[d,c],coords[b])
            - sp.diff(met[b,c],coords[d]))/2 for d in range(n)) for c in range(n)]
            for b in range(n)] for a in range(n)]
G = chris(gamma)

# ---- concrete (arbitrary) first-order embedding deformation  X = nhat + eps V ----
#   V = vN * nhat        (normal push  -> conformal)
#     + sum_a cu^a * e_a (tangential   -> gauge)
#   4 free functions = fully general first-order deformation of a codim-1 surface
vN = sp.sin(2*chi)*sp.cos(th) + sp.cos(chi)*sp.sin(ph)
cu = [chi**2*sp.sin(ph)*sp.cos(th),
      sp.cos(chi)*sp.sin(th)*sp.cos(ph),
      sp.sin(chi)*sp.cos(2*th)*sp.sin(ph)]
V = sp.Matrix([vN*nhat[A] + sum(cu[a]*e[a][A] for a in range(n)) for A in range(4)])

def dot(p, q): return sum(p[A]*q[A] for A in range(4))
dV = [sp.Matrix([sp.diff(V[A], coords[j]) for A in range(4)]) for j in range(n)]
# induced metric perturbation
dg = sp.Matrix([[sp.expand(dot(e[i], dV[j]) + dot(e[j], dV[i])) for j in range(n)] for i in range(n)])

# predicted: conformal + gauge
c_low = [sum(gamma[i,a]*cu[a] for a in range(n)) for i in range(n)]          # lower index on c
nab = lambda d, k: sp.diff(c_low[k], coords[d]) - sum(G[m][d][k]*c_low[m] for m in range(n))
claim = sp.Matrix([[2*vN*gamma[i,j] + nab(i,j) + nab(j,i) for j in range(n)] for i in range(n)])

# ---- decisive numerical check ----
maxerr = 0.0
for _ in range(8):
    s = {chi: random.uniform(.3, 2.8), th: random.uniform(.3, 2.8), ph: random.uniform(.1, 6.0)}
    for i in range(n):
        for j in range(n):
            maxerr = max(maxerr, abs(float((dg[i,j] - claim[i,j]).evalf(subs=s))))

print(f"max | delta_g  -  (2 vN gamma + Lie_c gamma) |  over random points = {maxerr:.3e}")
ok = maxerr < 1e-9
print("PASS: achievable first-order perturbation = conformal + gauge" if ok else "FAIL")
print()
print("=> TT (tensor / gravitational-wave) modes are EXCLUDED from the native")
print("   intrinsic geometry of the leaf at first order.  Boundary found:")
print("   native sector = scalar/conformal ; tensor = inherited.")
assert ok
