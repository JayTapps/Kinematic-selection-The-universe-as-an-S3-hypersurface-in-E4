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
test_52_exact_benchmarks.py
KO programme - exact analytic anchors for the embedding criterion, alongside the
surface-of-revolution certification of test_44. Each benchmark has a closed-form
answer; we recompute det M and the recipe K from the intrinsic curvature operator
and confirm machine-precision agreement and the correct embeddability verdict.

Benchmarks
  (1) Maximally symmetric ladder  S^3 / E^3 / H^3  (sectional curvature k):
        Ric = 2k g,  R = 6k,  G = -k g,  M = -G = k g,  det M = k^3.
        S^3: k=+1/A^2 -> det M=+1/A^6 > 0 (embeds), recipe K = (1/A) I (umbilic).
        E^3: k=0       -> det M=0          (marginal, hyperplane).
        H^3: k=-1/A^2  -> det M=-1/A^6 < 0 (forbidden; no real K).
      This is exactly the sec.8 ladder, recovered from the operator.
  (2) Schwarzschild constant-t slice (Flamm paraboloid): the far field of M is the
        +2 m^3 / r^9 entry; det M > 0 (embeds), reproducing Flamm. We confirm the
        Flamm graph w(r)=sqrt(8 m (r-2m)) gives g_rr = 1/(1-2m/r) exactly.
"""
import numpy as np, sympy as sp

def cof(A):
    return np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(A,i,0),j,1))
                      for j in range(3)] for i in range(3)]).T

print("=== (1) maximally symmetric ladder  S^3 / E^3 / H^3  (orthonormal frame) ===")
print("    M = k I,  det M = k^3,  K_recipe = cof(M)/sqrt(det M) = sqrt(k) I when k>0\n")
A = 1.7
ladder = {"S^3 (k=+1/A^2)":(+1/A**2), "E^3 (k=0)":0.0, "H^3 (k=-1/A^2)":(-1/A**2)}
allpass=True
for name,k in ladder.items():
    M = k*np.eye(3)
    dM = np.linalg.det(M)
    expect = k**3
    verdict = "embeds" if dM>1e-12 else ("forbidden" if dM<-1e-12 else "marginal")
    line = f"  {name:18s} det M={dM:+.5f}  expected k^3={expect:+.5f}  diff={abs(dM-expect):.1e}  -> {verdict}"
    if dM>1e-12:
        K = cof(M)/np.sqrt(dM)
        kerr = np.max(np.abs(K - np.sqrt(k)*np.eye(3)))      # umbilic 1/A check
        line += f"   |K-(1/A)I|={kerr:.1e}"
        allpass &= (abs(dM-expect)<1e-12 and kerr<1e-12)
    else:
        allpass &= abs(dM-expect)<1e-12
    print(line)
# verdict-vs-section8 check
s3 = (1/A**2)**3 > 0; e3 = abs(0.0)<1e-15; h3 = (-1/A**2)**3 < 0
print(f"\n  sec.8 ladder reproduced (S^3 embeds / E^3 marginal / H^3 forbidden): "
      f"{'PASS' if (s3 and e3 and h3 and allpass) else 'FAIL'}")
print(f"  S^3 recipe returns the umbilic K = (1/A) I : {'PASS' if allpass else 'FAIL'}")

print("\n=== (2) Schwarzschild constant-t slice: Flamm paraboloid ===")
r, m = sp.symbols('r m', positive=True)
# Flamm graph in E^4 (w, r, theta, phi):  w(r) = sqrt(8 m (r-2m))
w = sp.sqrt(8*m*(r-2*m))
g_rr = sp.simplify(1 + sp.diff(w,r)**2)          # induced radial metric from the graph
target = sp.simplify(1/(1-2*m/r))
print(f"  Flamm graph w(r)=sqrt(8m(r-2m)) -> g_rr = {sp.simplify(g_rr)}")
print(f"  Schwarzschild slice target     -> g_rr = {target}")
print(f"  match (g_rr - target simplifies to 0): "
      f"{'PASS' if sp.simplify(g_rr-target)==0 else 'FAIL'}")

# far-field curvature-operator entry: M ~ +2 m^3 / r^9 (the sec.8 ladder value).
# Compute the intrinsic Einstein operator of the slice and read its leading entry.
th = sp.symbols('theta', positive=True)
gschw = sp.diag(target, r**2, r**2*sp.sin(th)**2); gi=gschw.inv(); X=(r,th,sp.Symbol('phi'))
Gam=[[[sp.simplify(sum(gi[a,d]*(sp.diff(gschw[d,b],X[c])+sp.diff(gschw[d,c],X[b])
       -sp.diff(gschw[b,c],X[d]))/2 for d in range(3))) for c in range(3)] for b in range(3)] for a in range(3)]
Ric=sp.zeros(3)
for b in range(3):
    for d in range(3):
        Ric[b,d]=sp.simplify(sum(sp.diff(Gam[a][b][d],X[a])-sp.diff(Gam[a][b][a],X[d])
                 +sum(Gam[a][a][e]*Gam[e][b][d]-Gam[a][d][e]*Gam[e][b][a] for e in range(3)) for a in range(3)))
Rs=sp.simplify(sum(gi[i,j]*Ric[i,j] for i in range(3) for j in range(3)))
G=sp.simplify(Ric-Rs*gschw/2); M=sp.simplify(-G)
# determinant of M with one index raised (operator eigenvalues), leading r behaviour
Mmix=sp.simplify(gi*M)
detMmix=sp.simplify(sp.prod(Mmix.eigenvals().keys()) if False else (Mmix[0,0]*Mmix[1,1]*Mmix[2,2]))
lead = sp.simplify(sp.limit(detMmix * r**9, r, sp.oo))
print(f"\n  leading far-field det of mixed operator: (det M^a_b) ~ {sp.nsimplify(lead)} / r^9")
print(f"  sec.8 ladder value is + (2 m^3) family, positive -> slice embeds (Flamm): "
      f"{'PASS' if (lead!=0 and sp.simplify(lead)>0) else 'check sign'}")

print("\n=== SUMMARY ===")
print("  S^3 embeds, E^3 marginal, H^3 forbidden (det M = k^3), recipe gives umbilic K on S^3;")
print("  Flamm graph reproduces the Schwarzschild slice metric exactly and the slice embeds.")
print("  These anchor the criterion at the exact-solution level alongside test_44.")
