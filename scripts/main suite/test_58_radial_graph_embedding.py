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
test_58 — the embedding criterion is EXACTLY the radial-graph form over S^3.

Push the unit S^3 in E^4 out along its (radial) normal by a displacement u(x):
    X = (1 + u) * nhat,     nhat = unit position on S^3.
The induced metric is, EXACTLY and to all orders,
    g_ij = (1 + u)^2 gamma_ij + d_i u  d_j u .
So any 3-metric of this form embeds in E^4 (it literally IS a surface).  At O(eps^2) with
u = eps f this reads  g1 = 2 f gamma  and  g2 = f^2 gamma + df df, hence
    tracefree(g2) = tracefree(df df),
which is exactly the traceless piece that cancels the Codazzi "obstruction" in test_57.

Consequence: a cosmological leaf embeds (at this order) iff it is a radial graph over S^3,
i.e. iff its trace-free second-order metric equals tracefree(df df) with no extra structure.
Spherical / Schwarzschild / LTB / axisymmetric leaves are radial graphs -> embed exactly.
Anisotropic homogeneous (Bianchi) leaves are O(1) shear, not small radial deformations -> excluded.

PASS criterion: all four identity checks below are True.
"""
import sympy as sp
chi, th, ph, eps = sp.symbols('chi theta phi epsilon')
coords = [chi, th, ph]; n = 3
nhat = sp.Matrix([sp.sin(chi)*sp.sin(th)*sp.cos(ph),
                  sp.sin(chi)*sp.sin(th)*sp.sin(ph),
                  sp.sin(chi)*sp.cos(th),
                  sp.cos(chi)])
gamma = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2); gi0 = gamma.inv()

# 1. nhat reproduces the round S^3 metric
gcheck = sp.Matrix([[sp.simplify(sum(sp.diff(nhat[a],coords[i])*sp.diff(nhat[a],coords[j])
            for a in range(4))) for j in range(n)] for i in range(n)])
c1 = sp.simplify(gcheck - gamma) == sp.zeros(n)

# 2. induced metric of the radial graph == (1+u)^2 gamma + du du   (exact, generic u)
u = sp.Function('u')(chi, th, ph)
X = (1+u)*nhat
g = sp.Matrix([[sp.expand(sum(sp.diff(X[a],coords[i])*sp.diff(X[a],coords[j])
            for a in range(4))) for j in range(n)] for i in range(n)])
du = sp.Matrix([sp.diff(u,coords[i]) for i in range(n)])
claim = sp.Matrix([[sp.expand((1+u)**2*gamma[i,j]+du[i]*du[j]) for j in range(n)] for i in range(n)])
c2 = sp.simplify(g - claim) == sp.zeros(n)

# 3 & 4. order-by-order with u = eps f (built directly, no subs-into-derivative)
f = sp.Function('f')(chi, th, ph)
Xf = sp.Matrix([(1+eps*f)*nhat[a] for a in range(4)])
gf = sp.Matrix([[sp.expand(sum(sp.diff(Xf[a],coords[i])*sp.diff(Xf[a],coords[j])
            for a in range(4))) for j in range(n)] for i in range(n)])
g1 = sp.Matrix([[gf[i,j].coeff(eps,1) for j in range(n)] for i in range(n)])
g2 = sp.Matrix([[gf[i,j].coeff(eps,2) for j in range(n)] for i in range(n)])
c3 = sp.simplify(g1 - 2*f*gamma) == sp.zeros(n)
tr  = sp.expand(sum(gi0[i,j]*g2[i,j] for i in range(n) for j in range(n)))
g2tf= sp.Matrix([[sp.expand(g2[i,j]-tr/3*gamma[i,j]) for j in range(n)] for i in range(n)])
dfdf= sp.Matrix([[sp.diff(f,coords[i])*sp.diff(f,coords[j]) for j in range(n)] for i in range(n)])
trd = sp.expand(sum(gi0[i,j]*dfdf[i,j] for i in range(n) for j in range(n)))
dftf= sp.Matrix([[sp.expand(dfdf[i,j]-trd/3*gamma[i,j]) for j in range(n)] for i in range(n)])
c4 = sp.simplify(g2tf - dftf) == sp.zeros(n)

print("round metric reproduced by nhat               :", c1)
print("induced metric == (1+u)^2 gamma + du du (exact):", c2)
print("g1 == 2 f gamma                                :", c3)
print("tracefree g2 == tracefree(df df)               :", c4)
print("PASS" if all([c1,c2,c3,c4]) else "FAIL")
