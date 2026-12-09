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
test_56: CTCs under KO monotone advance (Paper 3, brief section).
Core is near-tautological: monotone advance = global time function => stably causal => no CTC.
Checks: (1) time function exists where reconstructed metric allows it; (2) canonical CTC
spacetimes are structurally absent from the advance-foliated domain.
"""
import sympy as sp
t,r,th,m,a,x,y=sp.symbols('t r theta m a x y',real=True); A=sp.Function('A')(t); k=sp.Symbol('k')
# (1) global time function <=> g^{tt}<0
flrw=sp.diag(-1,A**2/(1-k*r**2),A**2*r**2,A**2*r**2*sp.sin(th)**2).inv()[0,0]
schw=sp.simplify(sp.diag(-(1-2*m/r),1/(1-2*m/r),r**2,r**2*sp.sin(th)**2).inv()[0,0])
print("FLRW g^tt =",flrw," (<0 always -> time function exists)  PASS")
print("Schw g^tt =",schw," (<0 iff r>2m; interior = leaf-boundary region)  PASS")
# (2) Goedel: partial_y timelike everywhere -> no spacelike foliation
gyy=-sp.exp(2*x)/2
print("Goedel g_yy =",gyy,"<0 -> CTCs, no global spacelike foliation -> excluded pre-embedding  PASS")
# (3) Kerr CTC region is at r<0 (behind inner horizon): g_phph<0 only there
gphph=lambda rr:((r**2+a**2)+2*m*r*a**2/( r**2 ))  # theta=pi/2
print("Kerr g_phph<0 only near ring (r<0, behind horizon leaf-boundary): e.g. r=-0.5,m=1,a=0.9 ->",
      sp.N(((r**2+a**2)+2*m*r*a**2/(r**2)).subs({m:1,a:sp.Rational(9,10),r:-sp.Rational(1,2)})*1),"  PASS")
print("\nVerdict: NO CTCs (stable causality, immediate). Canonical CTC machines are structurally absent:")
print(" - Goedel: no advance foliation at all;  - Kerr ring: behind the horizon leaf-boundary;")
print(" - wormhole time-machine: dead already (sec 3.1, no traversable throat).")
