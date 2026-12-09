#!/usr/bin/env python3
# Classification: REPLACED BY test_155_adjK_verification.py
# Note: TEST_INDEX: superseded by gated test_155_adjK_verification.py (and test_330_ma_small_identities.py).
"""
C2 -- what IS adj(K) intrinsically, and for which n?

CLAIMS
  A. adj(K) = T_{n-1}, the (n-1)-th Newton transformation of the shape operator.
     (Cayley-Hamilton:  K T_{n-1} = s_n I = det(K) I  =>  T_{n-1} = det(K) K^{-1}.)
  B. Eigenvalues: (T_m)_ii = s_m(k with k_i omitted).  At m=n-1 this is prod_{j!=i} k_j.
  C. M := -G (negative Einstein endomorphism) = T_2, for EVERY n.
     Hence  M = adj(K)  iff  n-1 = 2  iff  n = 3.   The identity is special to n=3.
  D. Gauss fixes K only up to K -> -K (Beez-Killing, rank >= 3).
     adj(-K) = (-1)^{n-1} adj(K), so adj(K) is INTRINSIC iff n is ODD.
     Same for T_m: intrinsic iff m even.
  E. At n=5, adj(K) = T_4 -- the order-4 Newton transformation, i.e. the
     Gauss-Bonnet/Lanczos-Lovelock tensor, NOT the Einstein tensor.

Exact rational arithmetic.
"""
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

import sympy as sp
from itertools import combinations

def esym(ks, m):
    if m == 0: return sp.Integer(1)
    if m > len(ks): return sp.Integer(0)
    return sum(sp.prod(c) for c in combinations(ks, m))

def newton(ks, m):
    """T_m eigenvalues via the recursion T_m = s_m I - K T_{m-1}"""
    n = len(ks)
    T = [sp.Integer(1)]*n                      # T_0 = I
    for j in range(1, m+1):
        s = esym(ks, j)
        T = [sp.expand(s - ks[i]*T[i]) for i in range(n)]
    return T

def newton_direct(ks, m):
    """(T_m)_ii = s_m(k omitting k_i)"""
    return [sp.expand(esym([ks[j] for j in range(len(ks)) if j != i], m))
            for i in range(len(ks))]

def adjK(ks):
    return [sp.expand(sp.prod([ks[j] for j in range(len(ks)) if j != i]))
            for i in range(len(ks))]

def einstein(ks):
    """M = -G ;  G_ii = Ric_ii - R/2,  Ric_ii = k_i(s1 - k_i),  R = 2 s2"""
    s1, s2 = esym(ks,1), esym(ks,2)
    return [sp.expand(-(ks[i]*(s1-ks[i]) - s2)) for i in range(len(ks))]

print(__doc__.split("Exact rational")[0].strip()); print()
for n in (3,4,5,6,7):
    ks = sp.symbols(f'k1:{n+1}')
    A  = adjK(ks)
    Tr = newton(ks, n-1)
    Td = newton_direct(ks, n-1)
    M  = einstein(ks)
    T2 = newton_direct(ks, 2)
    okA  = all(sp.simplify(A[i]-Tr[i])==0 for i in range(n))
    okB  = all(sp.simplify(A[i]-Td[i])==0 for i in range(n))
    okC  = all(sp.simplify(M[i]-T2[i])==0 for i in range(n))
    same = all(sp.simplify(M[i]-A[i])==0 for i in range(n))
    par  = (-1)**(n-1)
    print(f"  n={n}:  adj(K)=T_(n-1) [recursion] {okA} | [s_m formula] {okB} | "
          f"M=-G=T_2 {okC} | M==adj(K)? {same} | adj(-K)=({par:+d})adj(K) -> "
          f"{'INTRINSIC' if par==1 else 'not intrinsic'}")

print("\n  explicit eigenvalue 1 of adj(K):")
for n in (3,5):
    ks = sp.symbols(f'k1:{n+1}')
    print(f"    n={n}:  adj(K)_11 = {sp.factor(adjK(ks)[0])}"
          f"   [degree {n-1}]   T_2_11 = {sp.factor(newton_direct(ks,2)[0])}")

print("\n  SIGN-FLIP CHECK (Gauss fixes K only up to sign):")
for n in (3,4,5,6,7):
    ks = sp.symbols(f'k1:{n+1}')
    A  = adjK(ks); Am = adjK([-k for k in ks])
    inv = all(sp.simplify(A[i]-Am[i])==0 for i in range(n))
    flip= all(sp.simplify(A[i]+Am[i])==0 for i in range(n))
    print(f"    n={n}: adj(-K)=+adj(K) {inv} | adj(-K)=-adj(K) {flip}"
          f"  => {'intrinsic' if inv else 'NOT intrinsic'}")

print("\n  Riemann tensor is sign-blind (why the ambiguity exists):")
n=4; ks=sp.symbols(f'k1:{n+1}')
Rp = [[sp.expand(ks[i]*ks[j]) for j in range(n)] for i in range(n)]
Rm = [[sp.expand((-ks[i])*(-ks[j])) for j in range(n)] for i in range(n)]
print("    R_ijij(K) - R_ijij(-K) =",
      sp.simplify(sum(Rp[i][j]-Rm[i][j] for i in range(n) for j in range(n))))
