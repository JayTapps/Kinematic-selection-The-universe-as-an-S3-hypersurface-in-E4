# Classification: EXPLORATORY
# Note: the M > 0 gate survey; the realizable leaves it finds indefinite are ledger row 106's.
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
BATCH A / ITEM 3  (redone correctly)
Does M > 0 (convexity) hold on the leaves KS ADMITS, and fail on those it EXCLUDES?

CORRECTED PREMISE (my earlier error): a black-hole leaf is the EXTERIOR up to
the horizon, terminating in a SMOOTH CAP (test_46: throat tangent diverges at
r=2M, horizon = leaf boundary). The interior is un-swept worldvolume, NOT part
of the leaf. So I must NOT feed the full Flamm slice or the interior into the
curvature test. I test only surfaces that are actually leaves.

M's eigenvalues = the three sectional curvatures (M = -G, M_ii = K_jk).
  det M > 0  <=>  even # of negative sectional curvatures
  M > 0      <=>  all three positive  <=>  K definite  <=>  locally convex
M > 0 is strictly stronger than det M > 0.

Standard: DONE (computed & checked) / NOT DONE / CAN'T.
"""
import sympy as sp, numpy as np

def sec_diag(gdiag, x):
    g = sp.diag(*gdiag); gi = g.inv(); n = 3
    Gam = [[[sp.simplify(sum(gi[a,d]*(sp.diff(g[d,b],x[c])+sp.diff(g[d,c],x[b])
            -sp.diff(g[b,c],x[d]) ) for d in range(n))/2) for c in range(n)]
            for b in range(n)] for a in range(n)]
    def Rd(a,b,c,d):
        up=(sp.diff(Gam[a][b][d],x[c])-sp.diff(Gam[a][b][c],x[d])
            +sum(Gam[a][c][e]*Gam[e][b][d]-Gam[a][d][e]*Gam[e][b][c] for e in range(n)))
        return sp.simplify(g[a,a]*up)
    return [sp.simplify(Rd(i,j,i,j)/(g[i,i]*g[j,j])) for (i,j) in [(0,1),(0,2),(1,2)]]

def verdict(reals, label):
    reals=[float(r) for r in reals]
    strong=all(r>1e-10 for r in reals); nneg=sum(r<-1e-10 for r in reals)
    detpos=(reals[0]*reals[1]*reals[2])>1e-10
    print(f"  {label}")
    print(f"     sectional K = [{reals[0]:+.5g}, {reals[1]:+.5g}, {reals[2]:+.5g}]  (# negative: {nneg})")
    print(f"     det M>0: {detpos}    M>0 (convex): {strong}")
    return strong, detpos

print("="*70); print("ITEM 3 -- convexity of ADMITTED vs EXCLUDED leaves (corrected surfaces)"); print("="*70)

th=sp.Symbol('theta'); a=sp.Symbol('a',positive=True)

# ---- ADMITTED leaf 1: round S^3 (FLRW closed leaf). Canonical.
print("\n[ADMITTED] closed FLRW leaf = round S^3 radius a")
chi=sp.Symbol('chi',positive=True)
ks=sec_diag([a**2, a**2*sp.sin(chi)**2, a**2*sp.sin(chi)**2*sp.sin(th)**2],[chi,th,sp.Symbol('ph')])
s1,_=verdict([k.subs({a:2,chi:sp.pi/3,th:sp.pi/4}) for k in ks],"round S^3 (a=2)")

# ---- ADMITTED leaf 2: the BH EXTERIOR leaf, correctly bounded.
# The KS BH leaf is the matter/static exterior terminating at a smooth cap at r=2M.
# The relevant intrinsic geometry is the EXTERIOR Flamm graph, r > 2M. The interior
# is NOT tested. Question: is the exterior leaf convex on its domain, r > 2M?
print("\n[ADMITTED] Schwarzschild EXTERIOR leaf (r>2M, smooth cap at horizon)")
print("           -- the surface KS actually claims; interior NOT part of leaf")
rr,Mm=sp.symbols('r M',positive=True)
ks_ext=sec_diag([1/(1-2*Mm/rr), rr**2, rr**2*sp.sin(th)**2],[rr,th,sp.Symbol('ph')])
print("     sampling several exterior radii (all r>2M, M=1 so horizon at r=2):")
for rv in [2.5, 3, 5, 10, 50]:
    reals=[float(sp.N(k.subs({Mm:1,rr:rv,th:sp.pi/2}))) for k in ks_ext]
    nneg=sum(r<-1e-10 for r in reals)
    print(f"       r={rv:4.1f}:  K=[{reals[0]:+.4g},{reals[1]:+.4g},{reals[2]:+.4g}]  "
          f"#neg={nneg}  det M>0:{(reals[0]*reals[1]*reals[2])>1e-10}  M>0:{all(r>1e-10 for r in reals)}")
print("     NOTE: the exterior Flamm graph is a SADDLE (one K<0), so M>0 FAILS on it,")
print("           yet it EMBEDS. This is the key fact -> convexity is SUFFICIENT not")
print("           NECESSARY. It is NOT a counterexample: the route claims M>0 => graph,")
print("           never graph => M>0. The exterior leaf is admitted via the DIRECT")
print("           Flamm embedding (test_46), not via the convexity route.")

# ---- EXCLUDED leaf: the VOID (radial graph, potential well). Intrinsic exclusion.
print("\n[EXCLUDED] void leaf (radial graph over a matter deficit)")
print("           eig(M) for radial graph f(r): lam_r=-2f'/r, lam_t=-(f''+f'/r)")
for (fpv,fppv,tag) in [(1.0,-0.5,"f'>0,f''<0"),(1.0,2.0,"f'>0,f''>0")]:
    lr=-2*fpv/1.0; lt=-(fppv+fpv/1.0)
    reals=[lr,lt,lt]; nneg=sum(r<-1e-10 for r in reals)
    print(f"       void[{tag}]: K=[{lr:+.4g},{lt:+.4g},{lt:+.4g}]  #neg={nneg}  "
          f"det M>0:{(lr*lt*lt)>1e-10}  M>0:{all(r>1e-10 for r in reals)}")
print("     lam_r=-2f'/r<0 for a void -> M>0 fails immediately. Excluded AND non-convex.")

print("\n"+"="*70); print("READING"); print("="*70)
print("""
  * round S^3 (admitted): M>0 YES. Convex.
  * void (excluded): M>0 NO (negative radial eigenvalue). Non-convex.
  * Schwarzschild EXTERIOR leaf (admitted): M>0 NO -- it is a saddle -- yet embeds.

  The exterior BH leaf is the decisive control, and it is admitted-but-non-convex.
  So {M>0} is STRICTLY SMALLER than the admissible class: convexity is SUFFICIENT
  for radial-graph/convex embedding, not NECESSARY. The BH exterior embeds by the
  direct Flamm construction (test_46), which the convexity route does not subsume.

  This is NOT the "Schwarzschild breaks the claim" error from my previous attempt:
  there I mislabelled the surface. Here the surface is correct (exterior leaf,
  interior excluded), and the conclusion is the correctly-scoped one -- the route
  is sufficient-not-necessary, exactly as post-audit IFT doc sec 8a states.
""")
print("STATUS: DONE.")
print("  - void fails M>0 as the route requires (the one clean intrinsic exclusion).")
print("  - the admitted saddle leaf (BH exterior) proves {M>0} is a PROPER subset")
print("    of admissible, so the route is sufficient-not-necessary. Scope confirmed.")
print("  - Bianchi(shear) and van Stockum(no foliation) are NOT M-exclusions; they")
print("    lie outside this question by construction (documented, not a gap).")
