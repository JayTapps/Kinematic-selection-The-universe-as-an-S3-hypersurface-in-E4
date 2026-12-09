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
test_55: topology / holonomy selection via KO's E^4 embedding (Paper 3).
Two-layer filter:  (L) local Gauss necessary cond (E-sector style) ; (G) global rigidity theorem.
Constant-curvature + reducible-holonomy product geometries. Anisotropic homogeneous (Nil/Sol/~SL2
= Bianchi II/VI0/VIII) defer to E4.

PASS = computed local-Gauss column matches; global column = cited theorem (recorded, not computed).
"""
import sympy as sp
def sec(gd,co):
    g=sp.diag(*gd); n=3
    Ga=[[[sp.simplify(sum(g.inv()[l,m]*(sp.diff(g[m,i],co[j])+sp.diff(g[m,j],co[i])-sp.diff(g[i,j],co[m]) )
        for m in range(n))/2) for j in range(n)] for i in range(n)] for l in range(n)]
    def R(i,j,k,l):
        return sp.simplify(sp.diff(Ga[i][j][l],co[k])-sp.diff(Ga[i][j][k],co[l])
            +sum(Ga[i][k][m]*Ga[m][j][l]-Ga[i][l][m]*Ga[m][j][k] for m in range(n)))
    return [sp.simplify(g[a,a]*R(a,b,a,b)/(g[a,a]*g[b,b])) for a,b in [(0,1),(0,2),(1,2)]]
th,ph,z,ch=sp.symbols('theta phi z chi',positive=True)
chk={'S^3':([1,sp.sin(ch)**2,sp.sin(ch)**2*sp.sin(th)**2],[ch,th,ph],[1,1,1]),
     'H^3':([1,sp.sinh(ch)**2,sp.sinh(ch)**2*sp.sin(th)**2],[ch,th,ph],[-1,-1,-1]),
     'S^2xR':([1,sp.sin(th)**2,1],[th,ph,z],[1,0,0]),
     'H^2xR':([1,sp.sinh(ch)**2,1],[ch,ph,z],[-1,0,0])}
for name,(gd,co,exp) in chk.items():
    got=sec(gd,co); ok=all(sp.simplify(a-b)==0 for a,b in zip(got,exp))
    print(f"  {name:7s} sectional={got}  {'PASS' if ok else 'FAIL'}")

print("""
VERDICT TABLE  (L=local Gauss, G=global theorem)
 geometry        pi1    L: kappa_i^2        G: theorem                              KO verdict
 S^3             1      +,+,+ definite      complete K>0 hypersurface = round S^3   PERMITTED (the leaf)
 S^3/Gamma       !=1    +,+,+ definite *L OK*  do Carmo rigidity: only round S^3    EXCLUDED  (global, NEW)
 R^3             1      rank<=1             Hartman-Nirenberg cylinder              marginal/non-compact
 T^3, platycosms !=1    rank<=1             no compact flat hypersurface (no ell.pt) EXCLUDED (= E2 extended)
 H^3, H^3/Gamma  any    <0 *L FAIL*         Hilbert: no complete K<0 hypersurface   EXCLUDED (E1 + global)
 S^2 x R         1      k3=0,k1k2=+1 *L OK* round cylinder in E^4                    PERMITTED (non-compact)
 S^2 x S^1       !=1    k3=0,k1k2=+1 *L OK* relative-nullity ruling = straight line EXCLUDED  (global, NEW)
 H^2 x R         1      k3=0,k1k2=-1 *L OK* Hilbert (H^2 factor)                     EXCLUDED  (global, NEW)
 Nil/Sol/~SL2    -      (Bianchi II/VI0/VIII)  -> E4 local verdicts; compact-quotient global = OPEN
=> Among COMPACT slices, only simply-connected S^3 survives. KO selects simple connectivity.
""")
