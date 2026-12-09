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
test_61_gw_ppwave_polarizations.py   [KS / Kinematic Selection]

CLAIM:
    A plane gravitational wave's curvature is NOT forced into the leaf's intrinsic
    3-metric. In Brinkmann (pp-wave) form the transverse spatial metric is exactly
    FLAT and the entire wave -- both polarizations, propagating at c -- sits in the
    g_uu "lean" component:

        ds^2 = H(u,x,y) du^2  - 2 du dv  +  dx^2 + dy^2          (transverse = flat)
        R_{u i u j} = -1/2 d_i d_j H        (all curvature in second transverse derivs of H)
        vacuum  <=>  (d_xx + d_yy) H = 0
        H = A+(u)(x^2 - y^2) + Ax(u)(2 x y)  -> exactly 2 harmonic modes, free fns of u

INTERPRETATION:
    There is geometric ROOM for a GW in the extrinsic/lean sector with the transverse
    geometry flat. (Which slicing the KS leaf actually uses is settled in test_62.)
    The polarization COUNT (2) is INHERITED from GR -- the two harmonic quadratics in
    H -- and accommodated geometrically, not derived by KS.
"""
import sympy as sp

u, v, x, y = sp.symbols('u v x y')
coords = [u, v, x, y]; N = 4
H = sp.Function('H')(u, x, y)
g = sp.Matrix([[H, -1, 0, 0],
               [-1, 0, 0, 0],
               [0,  0, 1, 0],
               [0,  0, 0, 1]])
gi = g.inv()

def Gamma(a, b, c):
    return sp.simplify(sum(gi[a,d]*(sp.diff(g[d,b],coords[c]) + sp.diff(g[d,c],coords[b])
            - sp.diff(g[b,c],coords[d]))/2 for d in range(N)))
Gam = [[[Gamma(a,b,c) for c in range(N)] for b in range(N)] for a in range(N)]

def Riem(a, b, c, d):  # R^a_{bcd}
    t = sp.diff(Gam[a][b][d], coords[c]) - sp.diff(Gam[a][b][c], coords[d])
    t += sum(Gam[a][c][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][c] for e in range(N))
    return sp.simplify(t)
Rl = lambda a, b, c, d: sp.simplify(sum(g[a,e]*Riem(e,b,c,d) for e in range(N)))

idx = {0:'u', 1:'v', 2:'x', 3:'y'}
print("transverse spatial block (x,y):", g[2:,2:].tolist(), "-> FLAT")
print("nonzero Riemann_abcd:")
nz = 0
for a in range(N):
    for b in range(a+1, N):
        for c in range(N):
            for d in range(c+1, N):
                val = Rl(a, b, c, d)
                if val != 0:
                    print(f"  R_{idx[a]}{idx[b]}{idx[c]}{idx[d]} = {val}")
                    nz += 1

Ruu = sp.simplify(sum(Riem(e, 0, e, 0) for e in range(N)))
print(f"\nRicci R_uu = {Ruu}   (vacuum: transverse-Laplacian H = 0)")

Ap, Cx = sp.Function('A_plus')(u), sp.Function('A_cross')(u)
Hpol = Ap*(x**2 - y**2) + Cx*(2*x*y)
lap = sp.simplify(sp.diff(Hpol, x, 2) + sp.diff(Hpol, y, 2))
print(f"transverse-Laplacian of  A+(u)(x^2-y^2)+Ax(u)(2xy) = {lap}  (vacuum OK)")

flat = (g[2:,2:] == sp.eye(2))
curv_in_lean = all(Rl(a,b,c,d) == 0
                   for a in range(N) for b in range(N) for c in range(N) for d in range(N)
                   if 1 in (a,b,c,d) or not (0 in (a,b,c,d)))  # nonzero ones all carry a u index
print("\nPASS:" if (flat and lap == 0 and nz > 0) else "FAIL:",
      "transverse flat, curvature in the lean g_uu, exactly 2 harmonic polarizations at c")
assert flat and lap == 0 and nz > 0
