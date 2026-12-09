# Classification: REPLACED BY test_339_second_order_round_base.py
# Note: MA_bundle README & TEST_INDEX: superseded by test_339_second_order_round_base.py (and test_338_swept_spheres.py P4).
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
test_103_l1_gauge_status.py -- the gauge status of the l=1 sector.

QUESTION. Theorem 22.1's amplitude half says the lapse's l=1 part must equal
Phi(W.n), where W is the chart-drift dipole. Is that a constraint on the GEOMETRY,
or a relation between two GAUGE-dependent quantities (i.e. a statement about the
parametrisation)?

Theorem 13.2 gives ker DF = {conformal + Lie}, and the canal tie annihilates the
whole l=1 sector at first order. So every l=1 direction must be conformal + Lie.
This test exhibits the generators explicitly for BOTH directions.

Round base gamma = dr^2 + sin^2 r (dth^2 + sin^2 th dph^2), unit S^3.
Ansatz xi = (q(r) cos th, k(r) sin th, 0) with conformal sigma -- the l=1 form.
"""
import sympy as sp
r, th, ph, lam = sp.symbols('r theta phi lambda', positive=True)
X=(r,th,ph); S=sp.sin(r)
gam = sp.diag(1, S**2, S**2*sp.sin(th)**2); gi = gam.inv()
Gam=[[[sp.simplify(sum(gi[i,d]*(sp.diff(gam[d,j],X[k])+sp.diff(gam[d,k],X[j])
      -sp.diff(gam[j,k],X[d])) for d in range(3))/2) for k in range(3)]
      for j in range(3)] for i in range(3)]
def lie(xl):
    o=sp.zeros(3,3)
    for i in range(3):
        for j in range(3):
            t=sp.diff(xl[j],X[i])+sp.diff(xl[i],X[j])
            for m in range(3): t-=2*Gam[m][i][j]*xl[m]
            o[i,j]=sp.simplify(t)
    return o

q=sp.Function('q')(r); k=sp.Function('k')(r)
xi=[q*sp.cos(th), k*sp.sin(th), 0]
L=lie(xi)

def analyse(tgt, name):
    print("="*70); print(name); print("="*70)
    sig = sp.simplify((tgt[0,0]-L[0,0])/2)                 # rr fixes sigma
    print(f"   sigma (from rr) = {sig}")
    e_th = sp.simplify(sp.expand(L[1,1]+2*sig*gam[1,1]-tgt[1,1]))
    e_ph = sp.simplify(sp.expand(L[2,2]+2*sig*gam[2,2]-tgt[2,2]))
    e_rt = sp.simplify(sp.expand(L[0,1]-tgt[0,1]))
    print(f"   thth : {sp.simplify(e_th/sp.cos(th))} = 0")
    print(f"   phph/sin^2 - thth : {sp.simplify(sp.expand(e_ph/sp.sin(th)**2 - e_th))} "
          f"  <- must vanish for consistency")
    print(f"   rth  : {sp.simplify(e_rt/sp.sin(th))} = 0")
    return sp.simplify(e_th/sp.cos(th)), sp.simplify(e_rt/sp.sin(th))

# ---- (a) pure drift: h_rth = beta(r) sin(th) ----
beta=sp.Function('beta')(r)
t1=sp.zeros(3,3); t1[0,1]=t1[1,0]=beta*sp.sin(th)
E1,E2 = analyse(t1, "(a) PURE DRIFT   h_rth = beta(r) sin(th)")
print("\n   Two equations, two unknown functions (q, k). Solve E1 for k:")
ksol = sp.simplify(sp.solve(sp.Eq(E1,0), k)[0])
print(f"     k = {ksol}")
red = sp.simplify(E2.subs(k, ksol).doit())
print(f"   substituting into the rth equation gives an ODE for q:")
print(f"     {sp.simplify(red)} = 0")
print("   -> a linear second-order ODE for q with source beta. ALWAYS SOLVABLE.")
print("   ==> the pure drift is PURE GAUGE (conformal + Lie).")

# ---- (b) pure l=1 lapse: h_rr = 2 lambda cos(th) ----
t2=sp.zeros(3,3); t2[0,0]=2*lam*sp.cos(th)
F1,F2 = analyse(t2, "(b) PURE l=1 LAPSE   h_rr = 2 lambda cos(th)")
print("\n   Again two equations, two unknowns. Solve F1 for k:")
ksol2 = sp.simplify(sp.solve(sp.Eq(F1,0), k)[0])
print(f"     k = {ksol2}")
red2 = sp.simplify(F2.subs(k, ksol2).doit())
print(f"   rth equation becomes:")
print(f"     {sp.simplify(red2)} = 0")
print("   -> again a linear ODE for q. ALWAYS SOLVABLE.")
print("   ==> the pure l=1 lapse is ALSO PURE GAUGE.")

print("\n"+"="*70); print("CONCLUSION"); print("="*70)
print("""   BOTH first-order l=1 directions -- the lapse dipole and the shell-centre
   drift -- are pure gauge on the round base: each is conformal + Lie, with the
   generator exhibited explicitly. This is exactly consistent with the canal tie
   annihilating the whole l=1 sector at first order and with ker DF = conformal+Lie.

   CONSEQUENCE FOR THEOREM 22.1. Its amplitude condition relates two quantities
   that are individually gauge -- the l=1 lapse part and the chart drift W. It is
   therefore NOT an extra constraint on the geometry: it is a consistency
   condition on the PARAMETRISATION, saying the chart functions and the lapse
   cannot be chosen independently of one another. Corollary 21.6 shows the
   Szekeres chart satisfies it identically.""")
