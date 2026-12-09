# Classification: REPLACED BY test_603_szekeres_doppler.py
# Note: Superseded by test_603_szekeres_doppler.py (R1), test_328_swept_spheres_and_the_tilt.py, and test_347_degree_identity.py.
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

import sympy as sp, numpy as np
"""
Quasi-spherical Szekeres closed leaf -- Chern-Lashof / degree test.

Metric (constant-t slice, Hellaby form):
    g = [(Phi' - Phi E'/E)^2/(1-k)] dr^2 + (Phi^2/E^2)(dp^2+dq^2)
The (p,q) part is exactly Phi^2 x (unit S^2) under stereographic projection, and
    E'/E = -(1/S)[ S' cos(th) + P' sin(th)cos(ph) + Q' sin(th)sin(ph) ]   -- a pure DIPOLE.
So a Szekeres slice is LTB with an ANGLE-DEPENDENT radial lapse:
    g = A(r,th,ph)^2 dr^2 + Phi(r)^2 (dth^2 + sin^2 th dph^2),
    A = A_LTB * (1 - (Phi/Phi')(E'/E)).

Closed background: Phi = sin(chi), k = sin^2(chi), A_LTB = 1  -> unit round S^3.
Regularity at the equator (Phi'=0, k=1) forces the dipole to vanish there.
Choosing S(chi) = exp(-G cos^3(chi)/3), P=Q=0 gives exactly

    A(chi,th) = 1 + G sin^2(chi) cos(chi) cos(th)

which vanishes at chi = 0, pi/2, pi as required.  This is genuine quasi-spherical
Szekeres (dipole present), NOT spherically symmetric.
"""
chi, th, ph, G = sp.symbols('chi theta phi G', real=True)

Phi = sp.sin(chi)
A   = 1 + G*sp.sin(chi)**2*sp.cos(chi)*sp.cos(th)

X = [chi, th, ph]
g = sp.diag(A**2, Phi**2, Phi**2*sp.sin(th)**2)
gi = g.inv()

Gam = [[[(sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m]))
        for m in range(3))/2) for j in range(3)] for i in range(3)] for l in range(3)]

Ric = sp.zeros(3,3)
for i in range(3):
    for j in range(3):
        acc = 0
        for l in range(3):
            acc += sp.diff(Gam[l][i][j], X[l]) - sp.diff(Gam[l][i][l], X[j])
            for m in range(3):
                acc += Gam[l][l][m]*Gam[m][i][j] - Gam[l][j][m]*Gam[m][i][l]
        Ric[i,j] = sp.cancel(sp.together(acc))

Rs = sp.cancel(sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3)))
Glow = Ric - Rs*g/2
M = -gi*Glow                      # M^a_b = -G^a_b
detM = sp.cancel(sp.together(M.det()))
sqrtdetg = A*Phi**2*sp.sin(th)

print("background check (G=0):")
print("  det M |_{G=0} =", sp.simplify(detM.subs(G,0)))
print("  R     |_{G=0} =", sp.simplify(Rs.subs(G,0)))
print("  M diag |_{G=0} =", [sp.simplify(M[i,i].subs(G,0)) for i in range(3)])

f_detM = sp.lambdify((chi,th,G), detM, 'numpy')
f_vol  = sp.lambdify((chi,th,G), sqrtdetg, 'numpy')
f_M    = sp.lambdify((chi,th,G), M, 'numpy')


def J_of(Gv, n=260):
    xc,wc = np.polynomial.legendre.leggauss(n); C=(xc+1)*np.pi/2; WC=wc*np.pi/2
    xt,wt = np.polynomial.legendre.leggauss(n); T=(xt+1)*np.pi/2; WT=wt*np.pi/2
    CC,TT = np.meshgrid(C,T,indexing='ij'); W = np.outer(WC,WT)
    d = f_detM(CC,TT,Gv); v = f_vol(CC,TT,Gv)
    bad = np.sum(d<=0)
    integ = np.sqrt(np.abs(d))*v
    return 2*np.pi*np.sum(W*integ), bad, d.min()

TP = 2*np.pi**2
print(f"\ntarget 2pi^2 = {TP:.10f}\n")
print(f"  {'G':>6} {'max|A-1|':>9} {'J':>16} {'J/2pi^2':>12} {'J-2pi^2':>12} {'min detM':>11} {'off-branch pts':>14}")
for Gv in (0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0):
    Jv, bad, dmin = J_of(Gv)
    print(f"  {Gv:6.2f} {0.3849*Gv:9.4f} {Jv:16.10f} {Jv/TP:12.8f} {Jv-TP:12.3e} {dmin:11.4f} {bad:14d}")
