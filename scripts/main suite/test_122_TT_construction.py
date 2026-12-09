# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: MB_bundle README: superseded by test_348_second_variation_conformal.py (122 also writes tt.pkl to the system temp folder).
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

import sympy as sp
chi, th, ph = sp.symbols('chi theta phi', real=True)
X=[chi,th,ph]
S,C = sp.sin(chi), sp.cos(chi)
gam = sp.diag(1, S**2, S**2*sp.sin(th)**2)          # unit S^3

Y   = (3*sp.cos(th)**2-1)/2                          # l=2 on the shell, Lambda=6
Lam = 6
Tth = sp.simplify(sp.diff(Y,th,2) + Lam*Y/2)         # T_thth[Y] on unit S^2
Tph = sp.simplify(-sp.sin(th)**2*Tth)
print("T_thth =", Tth, "   (expect 3sin^2(th)/2)")

a = S**4
b = sp.simplify((S**2*sp.diff(a,chi) + 3*S*C*a)/Lam)
c = sp.simplify(-a*S**2/2)
d = sp.simplify(-S**2*(sp.diff(b,chi) + 2*(C/S)*b - a/2)/(1-sp.Rational(Lam,2)))
print("a =",a,"\nb =",sp.simplify(b),"\nc =",c,"\nd =",sp.factor(sp.simplify(d)))

h = sp.zeros(3,3)
h[0,0] = a*Y
h[0,1] = h[1,0] = b*sp.diff(Y,th)
h[1,1] = c*Y + d*Tth
h[2,2] = c*sp.sin(th)**2*Y + d*Tph

gi = gam.inv()
tr = sp.simplify(sum(gi[i,j]*h[i,j] for i in range(3) for j in range(3)))
print("\nTRACE  gamma^ab h_ab =", tr, "   (must be 0)")

Gam=[[[sp.simplify(sum(gi[l,m]*(sp.diff(gam[m,i],X[j])+sp.diff(gam[m,j],X[i])-sp.diff(gam[i,j],X[m]))
      for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]
def cov(i,j,k):   # nabla_i h_jk
    return sp.diff(h[j,k],X[i]) - sum(Gam[l][i][j]*h[l,k] for l in range(3)) \
                                - sum(Gam[l][i][k]*h[j,l] for l in range(3))
div = [sp.simplify(sum(gi[i,j]*cov(i,j,k) for i in range(3) for j in range(3))) for k in range(3)]
print("DIV    nabla^a h_ab =", div, "   (must be [0,0,0])")
sp.srepr
import pickle
with open(__import__('os').path.join(__import__('tempfile').gettempdir(), 'tt.pkl'),'wb') as F: pickle.dump(sp.srepr(h),F)
print("\nsaved h")
