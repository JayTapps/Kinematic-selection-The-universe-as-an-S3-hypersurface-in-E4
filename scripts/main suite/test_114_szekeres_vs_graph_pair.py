# Classification: REPLACED BY test_328_swept_spheres_and_the_tilt.py
# Note: Superseded by test_328_swept_spheres_and_the_tilt.py and test_338_swept_spheres.py.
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

import sympy as sp, numpy as np, time, sys
chi, th, e = sp.symbols('chi theta e', real=True)
X = [chi, th, sp.Symbol('phi')]; TP = 2*np.pi**2

def compile_metric(g):
    """lambdify Christoffels and their derivatives only -- assemble Ricci numerically."""
    gi = g.inv()
    Gam = [[[ sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m]))
              for m in range(3))/2 for j in range(3)] for i in range(3)] for l in range(3)]
    args = (chi, th, e)
    fG  = [[[sp.lambdify(args, Gam[l][i][j], 'numpy') for j in range(3)] for i in range(3)] for l in range(3)]
    fdG = [[[[sp.lambdify(args, sp.diff(Gam[l][i][j], X[k]), 'numpy') for j in range(3)]
             for i in range(3)] for l in range(3)] for k in range(2)]   # d_phi = 0
    fg  = [[sp.lambdify(args, g[i,j], 'numpy') for j in range(3)] for i in range(3)]
    fgi = [[sp.lambdify(args, gi[i,j], 'numpy') for j in range(3)] for i in range(3)]
    fdet= sp.lambdify(args, sp.factor(g.det()), 'numpy')
    return fG, fdG, fg, fgi, fdet

def evaluate(C, CC, TT, ev):
    fG, fdG, fg, fgi, fdet = C
    sh = CC.shape
    B = lambda f: np.broadcast_to(np.asarray(f(CC,TT,ev), dtype=float), sh)
    G  = np.array([[[B(fG[l][i][j]) for j in range(3)] for i in range(3)] for l in range(3)])
    dG = np.zeros((3,3,3,3)+sh)
    for k in range(2):
        for l in range(3):
            for i in range(3):
                for j in range(3):
                    dG[k,l,i,j] = B(fdG[k][l][i][j])
    gm  = np.array([[B(fg[i][j]) for j in range(3)] for i in range(3)])
    gmi = np.array([[B(fgi[i][j]) for j in range(3)] for i in range(3)])
    Ric = np.zeros((3,3)+sh)
    for i in range(3):
        for j in range(3):
            acc = np.zeros(sh)
            for l in range(3):
                acc += dG[l,l,i,j] - dG[j,l,i,l]
                for m in range(3):
                    acc += G[l,l,m]*G[m,i,j] - G[l,j,m]*G[m,i,l]
            Ric[i,j] = acc
    Rs = np.einsum('ij...,ij...->...', gmi, Ric)
    Glow = Ric - Rs*gm/2
    M = -np.einsum('im...,mj...->ij...', gmi, Glow)
    Mt = np.moveaxis(M, [0,1], [-2,-1])
    detM = np.linalg.det(Mt)
    return detM, np.sqrt(np.abs(B(fdet)))

def J(C, ev, n=200):
    x,w = np.polynomial.legendre.leggauss(n); Cq=(x+1)*np.pi/2; W=w*np.pi/2
    CC,TT = np.meshgrid(Cq,Cq,indexing='ij'); WW=np.outer(W,W)
    d, v = evaluate(C, CC, TT, ev)
    return 2*np.pi*np.sum(WW*np.sqrt(np.abs(d))*v), int((d<=0).sum()), float(d.min())

prof = sp.sin(chi)**3*sp.cos(chi)*sp.cos(th)   # POLE-REGULAR (h ~ chi^3)
gam  = sp.diag(1, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)
R    = 1 + e*prof
dR   = [sp.diff(R, X[i]) for i in range(3)]
gA   = sp.Matrix(3,3, lambda i,j: R**2*gam[i,j] + dR[i]*dR[j])   # radial graph: REALIZABLE
gB   = sp.diag((1+e*prof)**2, sp.sin(chi)**2, sp.sin(chi)**2*sp.sin(th)**2)  # SZEKERES

t=time.time(); CA = compile_metric(gA); print(f"graph compiled {time.time()-t:.0f}s", flush=True)
t=time.time(); CB = compile_metric(gB); print(f"szek  compiled {time.time()-t:.0f}s", flush=True)

for nm, C in (("radial graph", CA), ("szekeres", CB)):
    d,_ = evaluate(C, np.array([[1.0]]), np.array([[1.0]]), 0.0)
    print(f"  background detM [{nm}] = {d[0,0]:.12f}   (want 1)")
J0a,_,_ = J(CA,0.0); J0b,_,_ = J(CB,0.0)
print(f"  background J: graph {J0a-TP:+.3e}   szek {J0b-TP:+.3e}   (want 0)\n", flush=True)

print("  [validation] symbolic Szekeres gave  J-2pi^2 = -0.0064 * eps^4")
print(f"{'eps':>6} | {'GRAPH J-2pi^2':>14} {'/e^4':>10} {'minM':>8} | {'SZEK J-2pi^2':>14} {'/e^4':>10} {'minM':>8}")
for ev in (0.02,0.04,0.06,0.10,0.14,0.20):
    Ja,ba,da = J(CA,ev); Jb,bb,db = J(CB,ev)
    print(f"{ev:6.3f} | {Ja-TP:14.4e} {(Ja-TP)/ev**4:10.4f} {da:8.4f} | "
          f"{Jb-TP:14.4e} {(Jb-TP)/ev**4:10.4f} {db:8.4f}"
          + ("  OFF-BRANCH" if (ba or bb) else ""), flush=True)
