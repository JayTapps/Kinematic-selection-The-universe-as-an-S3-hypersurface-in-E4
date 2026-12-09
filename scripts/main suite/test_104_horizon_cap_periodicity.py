# Classification: REPLACED BY test_218_horizon_cap_general.py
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
test_104_horizon_cap_periodicity.py -- LEDGER ITEM 10.  Proposition 30.1.

CLAIM UNDER TEST: Prop 30.1 asserts (does not compute) that the KS leaf caps at
the horizon, that "a cap in E^4 must close smoothly, without a conical defect",
and that this yields beta = 8 pi M. Separately, sec 28.2 says the horizon is a
ONE-SIDED BOUNDARY -- and a surface with a boundary does not close.

VERDICT (see stages below):
  * the RESULT beta = 2 pi / kappa_sg is DERIVABLE from the flat-E^4 embedding,
    and generalises: kappa_profile(throat) = kappa_surface-gravity EXACTLY, for
    any f(r) with a simple zero. Verified on Schwarzschild AND Reissner-Nordstrom.
  * the stated MECHANISM is wrong. Nothing closes: the throat is a 2-sphere of
    radius r+ > 0 and the profile is a parabola vertex, already C-infinity for
    every M. There is no conical defect to avoid and no condition being imposed.
  * consequently sec 28.2 SURVIVES and the sec 28 / sec 30 tension DISSOLVES.

Jay's hint -- "the 2 pi period is the great circle through the horizon" -- is
what identifies the right object: the OSCULATING CIRCLE of the leaf's profile at
the throat, of radius 1/kappa, circumference 2 pi/kappa = beta.

PASS CRITERIA
  P1  Schwarzschild: profile r(Z) = 2M + Z^2/(8M); vertex curvature 1/(4M)
  P2  that equals the surface gravity; osculating circumference = 8 pi M = beta
  P3  general f: kappa_profile = f'(r+)/2 = kappa_sg, exactly
  P4  Reissner-Nordstrom (independent, kappa_sg != 1/(4M)): matches, and
      beta_RN = 4 pi r+^2/(r+ - r-) with the correct Schwarzschild limit
  P5  nothing closes: r(0) = r+ > 0 and r'(0) = 0, a smooth minimum
"""
import sympy as sp

r, M, Q, Z = sp.symbols('r M Q Z', positive=True)

print("="*70); print("STAGE A -- Schwarzschild, exactly"); print("="*70)
f = 1 - 2*M/r
Zp2 = sp.simplify(1/f - 1)
print(f"   Z'^2 = 1/f - 1 = {Zp2}")
Zp = sp.sqrt(Zp2)
Zof = sp.simplify(sp.integrate(Zp, (r, 2*M, r)))
print(f"   Z(r) = {sp.simplify(Zof)}        <- Flamm paraboloid")
print(f"   check Z(2M) = {sp.simplify(Zof.subs(r,2*M))},  Z'(r->2M+) -> "
      f"{sp.limit(Zp, r, 2*M, '+')}  (vertical tangent)")

# invert: profile r as a function of Z
rZ = sp.solve(sp.Eq(Zof, Z), r)
rZ = [s for s in rZ if sp.simplify(s.subs(Z,0)) == 2*M][0]
rZ = sp.simplify(rZ)
print(f"   invert:  r(Z) = {rZ}")
d1 = sp.simplify(sp.diff(rZ, Z)); d2 = sp.simplify(sp.diff(rZ, Z, 2))
print(f"   r'(Z) = {d1},   r''(Z) = {d2}")
kap = sp.simplify((sp.Abs(d2)/(1+d1**2)**sp.Rational(3,2)).subs(Z, 0))
print(f"\n   profile curvature at the throat (Z=0):  kappa = {kap}")
print(f"   radius of the osculating circle       :  {sp.simplify(1/kap)}")
print(f"   CIRCUMFERENCE (the great circle)      :  {sp.simplify(2*sp.pi/kap)}")
kap_sg = sp.simplify(sp.diff(f, r).subs(r, 2*M)/2)
print(f"\n   surface gravity kappa_sg = f'(r+)/2   =  {kap_sg}")
print(f"   beta_Hawking = 2 pi / kappa_sg        =  {sp.simplify(2*sp.pi/kap_sg)}")
print(f"   MATCH kappa_profile == kappa_sg ?        {sp.simplify(kap - kap_sg) == 0}")

print("\n"+"="*70); print("STAGE B -- arbitrary f(r) with a simple zero at r+"); print("="*70)
rp, kp = sp.symbols('r_+ kappa', positive=True)
eps = sp.Symbol('epsilon', positive=True)
print("   Near a simple horizon,  f ~ 2 kappa (r - r+)  with kappa = f'(r+)/2.")
print("   Then Z'^2 = (1-f)/f -> 1/(2 kappa (r-r+))  as r -> r+, so")
u = sp.Symbol('u', positive=True)     # u = r - r+
Zn = sp.integrate(1/sp.sqrt(2*kp*u), (u, 0, eps))
print(f"      Z = int_0^(r-r+) du/sqrt(2 kappa u) = {sp.simplify(Zn)}   (eps = r-r+)")
print("   => Z^2 = 2 (r-r+)/kappa  =>  r(Z) = r+ + kappa Z^2 / 2")
rZ_gen = rp + kp*Z**2/2
d2g = sp.diff(rZ_gen, Z, 2)
print(f"      r''(Z) = {d2g}  and r'(0)=0, so kappa_profile = {sp.simplify(d2g)}")
print("\n   ==> kappa_profile(throat) = kappa   EXACTLY, for ANY f with a simple zero.")
print("       Hence  2 pi / kappa_profile = 2 pi / kappa_sg = beta_Hawking, generally.")

print("\n"+"="*70); print("STAGE B2 -- independent test: Reissner-Nordstrom")
print("="*70)
print("   (a real test: kappa_sg here is NOT 1/(4M), so it cannot pass by accident)")
rm_, rp_ = sp.symbols('r_- r_+', positive=True)
fRN = (r - rp_)*(r - rm_)/r**2
kap_sgRN = sp.simplify(sp.diff(fRN, r).subs(r, rp_)/2)
print(f"   f = (r-r+)(r-r-)/r^2 ;  kappa_sg = f'(r+)/2 = {sp.simplify(kap_sgRN)}")
ZpRN2 = sp.simplify((1-fRN)/fRN)
# expand near r = r+ : leading behaviour
ser = sp.series(ZpRN2.subs(r, rp_+u), u, 0, 0).removeO()
print(f"   Z'^2 near the throat ~ {sp.simplify(ser)}")
lead = sp.simplify(sp.limit(ZpRN2.subs(r, rp_+u)*u, u, 0))
print(f"   i.e. Z'^2 ~ {lead}/u  with u = r-r+")
print(f"   matching Z'^2 ~ 1/(2 kappa u)  gives kappa = {sp.simplify(1/(2*lead))}")
print(f"   equals kappa_sg ?  {sp.simplify(sp.simplify(1/(2*lead)) - kap_sgRN) == 0}")
print(f"\n   beta_RN = 2 pi/kappa_sg = {sp.simplify(2*sp.pi/kap_sgRN)}")
print(f"   Schwarzschild limit r- -> 0, r+ -> 2M : "
      f"{sp.simplify((2*sp.pi/kap_sgRN).subs({rm_:0, rp_:2*M}))}")

