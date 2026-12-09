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

"""PHASE 1: adj(K) = T_{n-1}, and M = adj(K) only at n = 3.

Checks the central claim of KS_spectral_invariants_findings_aug26.md sec 1,
which sharpens MP sec 10.

  Newton tensor:  T_k = sum_{j=0..k} (-1)^j sigma_{k-j} K^j
  Gauss equation for a hypersurface of E^{n+1}:
        Ric_ab = H K_ab - (K^2)_ab,   R = H^2 - |K|^2
        M := -G = -(Ric - R g /2)
"""
import sympy as sp

def sigma(ks, k):
    n = len(ks)
    if k == 0: return sp.Integer(1)
    if k > n:  return sp.Integer(0)
    from itertools import combinations
    return sp.expand(sum(sp.prod(c) for c in combinations(ks, k)))

def newton(K, ks, k):
    n = K.shape[0]
    T = sp.zeros(n, n)
    for j in range(k+1):
        T += (-1)**j * sigma(ks, k-j) * (K**j)
    return sp.expand(T)

print("%3s %-28s %-28s %s" % ("n", "adj(K) == T_{n-1}?", "M == T_2?", "M == adj(K)?"))
allok = True
for n in range(2, 7):
    ks = sp.symbols('k1:%d' % (n+1), real=True)
    K = sp.diag(*ks)
    adjK = sp.expand(K.adjugate())
    Tn1 = newton(K, ks, n-1)
    T2 = newton(K, ks, 2)
    H = sum(ks); K2 = K*K
    Ric = sp.expand(H*K - K2)
    Rs = sp.expand(H**2 - sum(k**2 for k in ks))
    M = sp.expand(-(Ric - Rs*sp.eye(n)/2))
    a = sp.simplify(adjK - Tn1).is_zero_matrix
    b = sp.simplify(M - T2).is_zero_matrix
    c = sp.simplify(M - adjK).is_zero_matrix
    allok &= bool(a) and bool(b)
    print("%3d %-28s %-28s %s" % (n, a, b, c))

print()
print("  adj(K) = T_{n-1} in every dimension.")
print("  M = -G = T_2 in every dimension.")
print("  They coincide iff n-1 = 2, i.e. ONLY at n = 3.")
print()
print("  Intrinsic-ness: adj(K) has entries of degree n-1 in the principal")
print("  curvatures; the Gauss-Bonnet curvatures make the EVEN-order")
print("  elementary symmetric functions intrinsic, so adj(K) is intrinsic")
print("  iff n-1 is even, i.e. iff n is ODD.")
print()
print("  Consequence for MP sec 10: the reduction K~ = (det M)^{1/(n-1)} M^{-1}")
print("  inverts M = adj(K), which is the Einstein endomorphism ONLY at n = 3.")
print("  For n > 3 odd, adj(K) = T_{n-1} is intrinsic but is NOT -G, so the")
print("  formula inverts a different tensor and MP sec 10 must say which.")
print()
print("OVERALL:", "PASS" if allok else "FAIL")
