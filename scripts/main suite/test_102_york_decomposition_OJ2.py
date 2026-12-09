# Classification: RETIRED (RETRACTIONS F5)
# Note: its O(J^2) drift comes from the slow-rotation metric truncated at O(J); in Kerr the zero-angular-momentum
# free-fall congruence has no meridional drift at any order (test_604, test_619, test_621).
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
test_102_york_decomposition_OJ2.py -- LEDGER ITEM 8.  Proposition 33.5.

CLAIM UNDER TEST: at O(J^2) the York decomposition h = 2 sigma gamma + L_xi gamma
FAILS -- the system is over-determined and consistency forces I == 0 -- so the
off-diagonal is not pure gauge and there is genuine TT content (Cor 33.6, the
sole support for "tensor content is sourced by the meridional drift").

Background flat (Prop 33.1). Perturbation (Props 33.4, 33.5):
   orthonormal traceless pattern (2/3,-1/3,-1/3)*A with A = 4 sin^2(th)/(r^2(r-2M)^2)
   plus off-diagonal h_rth = beta(r) sin(2 th).

RESULT: over-determination CONFIRMED. The diagonal sector gives an ODE for b(r);
the (r,theta) equation fixes b = -beta/2 ALGEBRAICALLY; both must hold. With the
drift potential defined by I'(r) = 1/(sqrt2 r^{3/2}(r-2M)^2), the residual reduces
to 3 I(r)/2 = 0, matching Prop 33.5's 3 sqrt2 I/r^{3/2} in structure and in the
coefficient 3 (ratio -1; the overall factor depends on the orthonormal-vs-coordinate
normalisation of B, which the source text does not fix).

CORRECTION LINEAGE: a first run expressed the source as sin^2(th) and relied on
rewrite/subs to convert it to cos(2 th). It did not convert, so the source leaked
into the constant bucket and the b-equation lost its source term entirely, giving
the wrong obstruction (b' = b/r instead of b' - b/r = -1/(r^2(r-2M)^2)). Everything
is now written in cos(2 th) from the start, with an assertion that no theta survives
the separation.
"""

import sympy as sp
r, th, M = sp.symbols('r theta M', positive=True)
a=sp.Function('a')(r); b=sp.Function('b')(r); c=sp.Function('c')(r)
k=sp.Function('k')(r); beta=sp.Function('beta')(r); I=sp.Function('I')(r)
C2 = sp.cos(2*th)

# A = 4 sin^2(th)/(r^2 (r-2M)^2)  written in cos(2th):  sin^2 = (1 - cos2th)/2
D = r**2*(r-2*M)**2
A = 2*(1-C2)/D

h_rr   = sp.Rational(2,3)*A
h_thth = -sp.Rational(1,3)*A*r**2
rhs = sp.expand(h_thth - r**2*h_rr)          # = -A r^2 = -2 r^2 (1-C2)/D
xi_th = k*sp.sin(th); xi_r = a + b*C2 + c*sp.cos(th)
lhs = sp.expand(2*sp.diff(xi_th,th) + 2*r*xi_r - 2*r**2*sp.diff(xi_r,r))
E = sp.expand(lhs - rhs)

u,v = sp.symbols('u v')
Eu = sp.expand(E.subs({C2:u, sp.cos(th):v}))
eq_cos2 = sp.simplify(sp.expand(Eu).coeff(u,1))
eq_cos1 = sp.simplify(sp.expand(Eu).coeff(v,1))
eq_cnst = sp.simplify(sp.expand(Eu).subs({u:0,v:0}))
print("Harmonic separation of the diagonal sector (sigma eliminated):")
print(f"   cos(2th) : {eq_cos2} = 0")
print(f"   cos(th)  : {eq_cos1} = 0")
print(f"   constant : {eq_cnst} = 0")
assert not eq_cnst.has(th) and not eq_cos2.has(th), "separation leaked"
b_ode = sp.simplify(sp.solve(sp.Eq(eq_cos2,0), sp.Derivative(b,r))[0])
print(f"\n   DIAGONAL sector ODE:   b'(r) = {sp.simplify(b_ode)}")

# (r,theta) equation:  d_r xi_th + d_th xi_r - 2 xi_th/r = h_rth = beta sin(2th)
rth = sp.expand(sp.expand_trig(sp.diff(xi_th,r)+sp.diff(xi_r,th)-2*xi_th/r
                               - beta*sp.sin(2*th)))
cc = sp.simplify(rth.coeff(sp.sin(th)*sp.cos(th)))
b_alg = sp.solve(sp.Eq(cc,0), b)[0]
print(f"   (r,theta) ALGEBRAIC:   b = {b_alg}")

print("\n" + "="*70)
print("THE OVER-DETERMINATION")
print("="*70)
obstr = sp.simplify(sp.diff(b_alg,r) - b_ode.subs(b,b_alg).doit())
print(f"   substituting the algebraic b into the ODE leaves:")
print(f"      {sp.simplify(obstr)} = 0")
beta_eq = sp.simplify(sp.solve(sp.Eq(obstr,0), sp.Derivative(beta,r))[0])
print(f"   i.e.  beta'(r) = {sp.simplify(beta_eq)}")

print("\n   In terms of the drift potential, beta = 2 sqrt(2) I(r)/sqrt(r):")
sub = {beta: 2*sp.sqrt(2)*I/sp.sqrt(r)}
o2 = sp.simplify(sp.expand(sp.simplify(obstr.subs(sub).doit())))
print(f"      obstruction = {o2} = 0")
o2m = sp.simplify(o2*r**sp.Rational(3,2)/sp.sqrt(2))
print(f"      times r^(3/2)/sqrt(2):  {sp.expand(o2m)} = 0")

print("\n" + "="*70)
print("COMPARISON WITH PROPOSITION 33.5")
print("="*70)
print("""   Prop 33.5 states that every term cancels except  3 sqrt(2) I(r)/r^(3/2) = 0.
   The computation gives three pieces: an I' term, the 3-coefficient I term, and
   the diagonal source. They reduce to Prop 33.5's form exactly when""")
Idef = 1/(sp.sqrt(2)*r**sp.Rational(3,2)*(r-2*M)**2)
print(f"      I'(r) = {Idef}")
print("   i.e. when I is DEFINED as the integral of the drift source. Substituting:")
red = sp.simplify(o2m.subs(sp.Derivative(I,r), Idef).doit())
print(f"      reduced obstruction = {sp.simplify(red)}")
print(f"      Prop 33.5's form    = -3 I(r)/2   (up to overall normalisation)")
print(f"      ratio               = {sp.simplify(red/(-3*I/2))}")
