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
test_57 — the scalar-mode "Codazzi obstruction" is an ANSATZ ARTIFACT.

Background: round S^3, metric gamma.  First-order conformal scalar mode g1 = 2 f gamma,
with f = F(chi) sin(theta) cos(phi)  (non-axisymmetric).  Concrete F = sin^2(chi)
(a genuine non-gauge profile).

The published second-order tests fix the SECOND-order metric to be pure conformal
(g2 = 0 in the metric, K2 solved from Gauss).  That metric is NOT the induced metric of any
surface in E^4 -> Codazzi fails (the "obstruction").

This test shows that adding the single traceless tensor  T1 = tracefree( d_i f d_j f )
at UNIT coefficient cancels ALL Codazzi components.  T1 is exactly the O(eps^2) term that a
normal/radial displacement of S^3 induces in the metric (see test_58); the pure-conformal
ansatz simply dropped it.

PASS criterion:
  - control (g2 = 0)        -> 8 nonzero O(eps^2) Codazzi components  (the artifact)
  - g2 = tracefree(df df)   -> 0 nonzero O(eps^2) Codazzi components  (absorbed)
"""
import sympy as sp
chi, th, ph, eps = sp.symbols('chi theta phi epsilon')
coords = [chi, th, ph]; n = 3
gamma = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2); gi0 = gamma.inv()
F = sp.sin(chi)**2
f = F*sp.sin(th)*sp.cos(ph)

def chris(met):
    mi = met.inv()
    return [[[sum(mi[a,d]*(sp.diff(met[d,b],coords[c])+sp.diff(met[d,c],coords[b])
            -sp.diff(met[b,c],coords[d]))/2 for d in range(n)) for c in range(n)]
            for b in range(n)] for a in range(n)]
Gam0 = chris(gamma)
def hess(s):
    return sp.Matrix([[sp.diff(s,coords[i],coords[j])
        -sum(Gam0[m][i][j]*sp.diff(s,coords[m]) for m in range(n))
        for j in range(n)] for i in range(n)])
Hf = hess(f); K1 = sp.expand(f*gamma - Hf)
def tracefree(T):
    tr = sum(gi0[i,j]*T[i,j] for i in range(n) for j in range(n))
    return sp.Matrix([[sp.expand(T[i,j]-tr/3*gamma[i,j]) for j in range(n)] for i in range(n)])
df = sp.Matrix([sp.diff(f,coords[i]) for i in range(n)])
T1 = tracefree(sp.Matrix([[df[i]*df[j] for j in range(n)] for i in range(n)]))

def n_codazzi(g2mat):
    """number of nonzero O(eps^2) Codazzi components for metric gamma + 2eps f gamma + eps^2 g2."""
    g = sp.Matrix([[sp.expand(gamma[i,j]+2*eps*f*gamma[i,j]+eps**2*g2mat[i,j])
                 for j in range(n)] for i in range(n)])
    h1 = sp.Matrix([[2*f*gamma[i,j] for j in range(n)] for i in range(n)]); h2 = g2mat
    ginv = sp.Matrix([[sp.expand(gi0[i,j]-eps*(gi0*h1*gi0)[i,j]
            +eps**2*((gi0*h1*gi0*h1*gi0)[i,j]-(gi0*h2*gi0)[i,j])) for j in range(n)]
            for i in range(n)])
    tr = lambda e:(lambda x:sum(x.coeff(eps,k)*eps**k for k in range(3)))(sp.expand(e))
    Gam = [[[tr(sum(ginv[A,d]*(sp.diff(g[d,b],coords[c])+sp.diff(g[d,c],coords[b])
        -sp.diff(g[b,c],coords[d]))/2 for d in range(n))) for c in range(n)]
        for b in range(n)] for A in range(n)]
    Ru = [[[[tr(sp.diff(Gam[A][b][d],coords[c])-sp.diff(Gam[A][b][c],coords[d])
        +sum(Gam[A][c][e]*Gam[e][b][d]-Gam[A][d][e]*Gam[e][b][c] for e in range(n)))
        for d in range(n)] for c in range(n)] for b in range(n)] for A in range(n)]
    R = [[[[tr(sum(g[A,e]*Ru[e][b][c][d] for e in range(n))) for d in range(n)]
        for c in range(n)] for b in range(n)] for A in range(n)]
    o2 = lambda e: sp.expand(e).coeff(eps,2)
    W = [[[[K1[i,k]*K1[j,l]-K1[i,l]*K1[j,k] for l in range(n)] for k in range(n)]
        for j in range(n)] for i in range(n)]
    RHS = [[[[sp.expand(o2(R[i][j][k][l])-W[i][j][k][l]) for l in range(n)] for k in range(n)]
        for j in range(n)] for i in range(n)]
    Q = sp.Matrix([[sp.expand(sum(gi0[j,l]*RHS[i][j][k][l] for j in range(n) for l in range(n)))
        for k in range(n)] for i in range(n)])
    trQ = sp.expand(sum(gi0[i,k]*Q[i,k] for i in range(n) for k in range(n)))
    K2 = sp.Matrix([[sp.expand(Q[i,k]-trQ/4*gamma[i,k]) for k in range(n)] for i in range(n)])
    K = sp.Matrix([[sp.expand(gamma[i,j]+eps*K1[i,j]+eps**2*K2[i,j]) for j in range(n)]
                 for i in range(n)])
    def cov(A,b,c):
        return sp.expand(sp.diff(K[b,c],coords[A])-sum(Gam[m][A][b]*K[m,c] for m in range(n))
                -sum(Gam[m][A][c]*K[b,m] for m in range(n)))
    cnt = 0
    for A in range(n):
        for b in range(A+1,n):
            for c in range(n):
                if sp.simplify(o2(cov(A,b,c)-cov(b,A,c))) != 0: cnt += 1
    return cnt

ctrl = n_codazzi(sp.zeros(n))
absb = n_codazzi(T1)
print(f"control  (pure-conformal g2=0)       : {ctrl} nonzero Codazzi components")
print(f"g2 = tracefree(df df)  (unit coeff)  : {absb} nonzero Codazzi components")
print("PASS" if (ctrl == 8 and absb == 0) else "FAIL")
