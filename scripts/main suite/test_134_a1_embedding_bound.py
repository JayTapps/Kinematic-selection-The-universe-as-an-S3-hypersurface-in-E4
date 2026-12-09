#!/usr/bin/env python3
# Classification: REPLACED BY test_136_a2_no_constraint.py
# Note: the bound B1 = a1^3/(4 pi^4 a0) >= 1 is gated in test_136 P2-P4.
"""
B1 -- do embeddability constraints show up in the heat-kernel coefficients?

For a closed CONVEX hypersurface Sigma^3 in E^4:
   int sigma_1            mean curvature   -- NOT intrinsic
   int sigma_2 = (1/2)intR Gauss           -- intrinsic
   int sigma_3 = int det K = 2 pi^2        -- intrinsic AND constant (degree)

Alexandrov-Fenchel at k=2, l=0 (normalised p_k = sigma_k / C(n,k), n=3) reads
   (1/w3) int p_2  >=  [ (1/w3) int p_0 ]^{1/3},     w3 = |S^3| = 2 pi^2
and int p_2 = (1/3) int sigma_2 = (1/6) int R, int p_0 = Vol.  Hence

        ( int R dV )^3  >=  864 pi^4 Vol ,   equality iff round.

Heat trace  Tr e^{-t Lap} ~ (4 pi t)^{-3/2} [ a0 + a1 t + ... ],
   a0 = Vol,  a1 = (1/6) int R   =>

        a1^3  >=  4 pi^4 a0 ,   equality iff round.

This is a CLASSICAL inequality (AF + Gauss) repackaged spectrally.  What is
checked here is (i) sharpness at the round sphere, (ii) that it genuinely holds
with slack on non-round realizable convex leaves, and (iii) that it FAILS for
non-realizable metrics -- i.e. that it has content.

Leaves: surfaces of revolution in E^4, profile (Phi(chi), Z(chi)) rotated over S^2.
   kappa_sph = |Z'| / (Phi s)  (twice),   kappa_mer = |Phi'Z'' - Z'Phi''| / s^3,
   s = sqrt(Phi'^2 + Z'^2),   R = 4 k_mer k_sph + 2 k_sph^2,   dV = 4 pi Phi^2 s dchi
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

import numpy as np
from scipy.integrate import quad

TP = 2*np.pi**2

def leaf(Phi, dPhi, ddPhi, Z, dZ, ddZ, lo=1e-9, hi=np.pi-1e-9):
    def s(c):  return np.sqrt(dPhi(c)**2 + dZ(c)**2)
    def kmer(c): return abs(dPhi(c)*ddZ(c) - dZ(c)*ddPhi(c))/s(c)**3
    def ksph(c): return abs(dZ(c))/(Phi(c)*s(c))
    vol = 4*np.pi*quad(lambda c: Phi(c)**2*s(c), lo, hi, limit=300)[0]
    intR= 4*np.pi*quad(lambda c: (4*kmer(c)*ksph(c)+2*ksph(c)**2)*Phi(c)**2*s(c),
                       lo, hi, limit=300)[0]
    # sanity: the degree identity must return 2 pi^2
    deg = 4*np.pi*quad(lambda c: kmer(c)*ksph(c)**2*Phi(c)**2*s(c), lo, hi, limit=300)[0]
    return vol, intR, deg

def ellipsoid(a, b):
    return (lambda c: a*np.sin(c), lambda c: a*np.cos(c), lambda c: -a*np.sin(c),
            lambda c: b*np.cos(c), lambda c: -b*np.sin(c), lambda c: -b*np.cos(c))

print(__doc__.split("Leaves:")[0].strip()); print()
print(f"{'a':>6} {'b':>6} {'Vol':>12} {'int R':>12} {'deg (want 2pi^2)':>18} "
      f"{'(intR)^3':>14} {'864 pi^4 Vol':>14} {'ratio':>9}")
rows=[]
for a,b in [(1,1),(1,1.05),(1,1.2),(1,1.5),(1,2),(1,3),(1,0.9),(1,0.7),(1,0.5),(1,0.3),(2,1),(3,1)]:
    vol,intR,deg = leaf(*ellipsoid(a,b))
    lhs = intR**3; rhs = 864*np.pi**4*vol
    rows.append((a,b,lhs/rhs))
    print(f"{a:6.2f} {b:6.2f} {vol:12.6f} {intR:12.6f} {deg:18.10f} "
          f"{lhs:14.4f} {rhs:14.4f} {lhs/rhs:9.6f}")

print("\n  sharpness at the round point, and direction of the slack:")
for eps in (0.2,0.05,0.01,0.002):
    _,_,r = rows[0]
    v,I,_ = leaf(*ellipsoid(1,1+eps)); rp = I**3/(864*np.pi**4*v)
    v,I,_ = leaf(*ellipsoid(1,1-eps)); rm = I**3/(864*np.pi**4*v)
    print(f"    eps={eps:6.3f}   b=1+eps: ratio-1 = {rp-1:+.6e}   "
          f"b=1-eps: ratio-1 = {rm-1:+.6e}   (both must be >= 0)")

print("\n  CONTENT CHECK -- does it fail for non-realizable metrics?")
print("  Berger sphere g = sigma1^2+sigma2^2+lam^2 sigma3^2 (homogeneous, so R and Vol exact):")
print(f"    {'lam':>7} {'R':>10} {'a1^3/(4pi^4 a0)':>18} {'on branch?':>12}")
for lam in (1.0, 0.9, 0.8, 0.6, 1.05, 1.1, 1.15):
    # Milnor: r1=r2=1-lam^2/2, r3=lam^2/2 ; R = 2 - lam^2/2 ; M3 = 1-3lam^2/4
    R = 2 - lam**2/2
    # volume of the Berger sphere relative to round: vol ~ lam (fibre length)
    # normalise so that lam=1 is the unit S^3 of radius 2 -> rescale to unit radius:
    # both R and Vol scale, but the ratio a1^3/a0 is scale-invariant, so use
    # R_unit = R * 4 (radius 2 -> 1)  and Vol_unit = 2 pi^2 * lam
    Ru = R*4.0; Vu = TP*lam
    a1 = Ru*Vu/6.0; a0 = Vu
    M3 = 1 - 3*lam**2/4
    print(f"    {lam:7.3f} {Ru:10.5f} {a1**3/(4*np.pi**4*a0):18.6f} "
          f"{'yes' if M3>0 else 'OFF':>12}")
