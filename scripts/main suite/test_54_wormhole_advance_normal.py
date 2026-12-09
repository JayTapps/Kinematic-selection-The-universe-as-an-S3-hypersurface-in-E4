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
test_54: wormhole throats through KO's leaf embedding (Paper 3, wormhole section).
Spatial slice  dr^2/f + r^2 dOmega^2 , f=1-b/r , embedded as Paper-2 surface of revolution
X=(r n, W(r)) in E^4.  Diagnostic: advance-normal overlap N4 = leaf_normal . w4_axis.

PASS criteria:
  W1  N4 = sqrt(f) identically (advance-normal overlap = sqrt of metric function)
  W2  N4 -> 0 at every throat (f->0), for ER bridge AND traversable b'<1 throat
  W3  shape operator signature (+,+,-) at throat (detM<0, indefinite)
Verdict: KO caps the slice at the throat (one-sided boundary, = Paper2 'horizon=leaf-boundary');
         the traversable continuation (2nd sheet) needs N4<0 -> forbidden by monotone advance.
         This obstruction is geometric, INDEPENDENT of the inherited NEC/exotic-matter argument.
"""
import sympy as sp
r=sp.symbols('r',positive=True); f=sp.symbols('f',positive=True)

N4=sp.simplify(1/sp.sqrt(1+(1-f)/f))
assert sp.simplify(N4-sp.sqrt(f))==0
print("W1 N4 = 1/sqrt(1+W'^2) =",N4," = sqrt(f)  PASS")

def throat(name,b,thr):
    fr=1-b/r; Q=sp.simplify((1-fr)/r**2); P=sp.simplify(-sp.diff(fr,r)/(2*r))
    n4=sp.limit(sp.sqrt(sp.simplify(fr)),r,thr,'+')
    kth=sp.simplify(sp.sqrt(Q).subs(r,thr)); kr=sp.simplify((P/sp.sqrt(Q)).subs(r,thr))
    bp=sp.simplify(sp.diff(b,r).subs(r,thr))
    print(f"   [{name}] b'={bp}(<1 ok)  N4(throat)={n4}  k_ang={kth}  k_rad={kr}  -> sig(+,+,-), detM<0")
    assert n4==0 and kth>0 and kr<0
print("W2/W3 throats:")
b0=sp.symbols('b0',positive=True)
throat('Einstein-Rosen (Schwarzschild, b=2m)',2*sp.Symbol('m',positive=True),2*sp.Symbol('m',positive=True))
throat('traversable (b=b0^2/r)',b0**2/r,b0)
print("PASS: every throat has N4->0 and indefinite shape operator -> KO admits the cap, forbids the thread.")
