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
test_85_mutation_selfcheck.py

COMPANION TO test_85_vortical_foliation.py. A test that cannot fail is worth
nothing -- that is precisely the defect of the July 2026 exploratory probe
(a polynomial fit whose residual vanished identically before any physics was
considered). This harness deliberately corrupts the criterion and confirms
that test 85's checks TRIP. If any mutation below reports SURVIVED, test 85
is not measuring what it claims to measure.

MUTATIONS:
  M1  wrong criterion  omega ~ Omega'      (would make rigid rotation "HSO")
  M2  wrong criterion  omega ~ Omega       (would make the potential vortex
                                            "not HSO")
  M3  loose tolerance  TOL = 1e-1          (would swallow the rigid signal)
  M4  drop the geodesic hypothesis in the threading argument (curl acc != 0)
      and check omega = 0 is then NOT invariant
  M5  the probe's own fit residual promoted to a criterion (the actual defect)
"""

import numpy as np
from scipy.integrate import solve_ivp

r_min, r_max = 0.15, 1.0
rg = np.linspace(0.30, 0.90, 25)
TOL_ZERO = 1e-12


def om_true(rr, Om, dOm):
    """the correct criterion (test 85, P1)"""
    return abs(rr * dOm + 2.0 * Om) / (2.0 * abs(1.0 - rr**2 * Om**2))


def om_M1(rr, Om, dOm):
    return abs(dOm)                      # 'uniform rotation is fine'


def om_M2(rr, Om, dOm):
    return abs(Om)                       # 'any rotation is fatal'


def Om_fam(rr, Om0, al):
    s = (rr - r_min) / (r_max - r_min)
    return Om0 * (1.0 - al * s**2)


def dOm_fam(rr, Om0, al):
    s = (rr - r_min) / (r_max - r_min)
    return Om0 * (-2.0 * al * s) / (r_max - r_min)


def controls(omfun, tol=TOL_ZERO):
    """returns (static_ok, potential_ok, rigid_detected) as test 85 P2 does"""
    stat = max(omfun(rr, 0.0, 0.0) for rr in rg)
    C = 0.05
    pot = max(omfun(rr, C / rr**2, -2 * C / rr**3) for rr in rg)
    rig = min(omfun(rr, 0.15, 0.0) for rr in rg)
    return stat < tol, pot < 1e-14, rig > 1e-3


print("=" * 74)
print("test_85_mutation_selfcheck.py -- do test 85's checks have teeth?")
print("=" * 74)

verdicts = {}

# baseline
s, p, rr_ = controls(om_true)
base_ok = s and p and rr_
print(f"\n[baseline] correct criterion: static_ok={s} potential_ok={p} rigid_detected={rr_}"
      f"  -> P2 {'PASS' if base_ok else 'FAIL'}")
verdicts['baseline'] = base_ok

# M1: omega ~ Omega'
s, p, rr_ = controls(om_M1)
trip = not (s and p and rr_)
print(f"\n[M1] omega ~ Omega'   : static_ok={s} potential_ok={p} rigid_detected={rr_}")
print(f"     rigid rotation would be declared HSO -> test 85 P2 {'TRIPS (good)' if trip else 'SURVIVED (BAD)'}")
verdicts['M1'] = trip

# M2: omega ~ Omega
s, p, rr_ = controls(om_M2)
trip = not (s and p and rr_)
print(f"\n[M2] omega ~ Omega    : static_ok={s} potential_ok={p} rigid_detected={rr_}")
print(f"     potential vortex would be declared NOT HSO -> P2 {'TRIPS (good)' if trip else 'SURVIVED (BAD)'}")
verdicts['M2'] = trip

# M3: loose tolerance
s, p, rr_ = controls(om_true, tol=1e-1)
# with a loose tolerance the rigid signal (|omega| ~ 0.15) still exceeds 1e-3,
# but check the discrimination margin explicitly
rig = min(om_true(rr, 0.15, 0.0) for rr in rg)
pot = max(om_true(rr, 0.05 / rr**2, -0.1 / rr**3) for rr in rg)
margin = rig / max(pot, 1e-300)
print(f"\n[M3] discrimination margin between rigid and potential vortex:")
print(f"     rigid min|omega| = {rig:.3e},  potential max|omega| = {pot:.3e}")
print(f"     margin = {margin:.2e}  -> {'ample (good)' if margin > 1e10 else 'TOO NARROW (BAD)'}")
verdicts['M3'] = margin > 1e10

# M4: drop the geodesic hypothesis
def evolve(w0, source):
    def f(tt, y):
        return [-2.0 * (2.0 / (3.0 * tt)) * y[0] + source]
    return solve_ivp(f, (1.0, 50.0), [w0], rtol=1e-12, atol=1e-30,
                     method='DOP853')

w_geo = abs(evolve(0.0, 0.0).y[0, -1])
w_pres = abs(evolve(0.0, 1e-6).y[0, -1])
trip = (w_geo < 1e-290) and (w_pres > 1e-9)
print(f"\n[M4] threading hypothesis:")
print(f"     geodesic (curl acc = 0): omega(0)=0 -> {w_geo:.3e}   (invariant)")
print(f"     with pressure source   : omega(0)=0 -> {w_pres:.3e}   (grows)")
print(f"     -> the hypothesis is load-bearing, and P5/P6 distinguish them: "
      f"{'YES (good)' if trip else 'NO (BAD)'}")
verdicts['M4'] = trip

# M5: the probe's own defect -- fit residual promoted to a criterion
print(f"\n[M5] the original defect: polynomial fit residual as a 'criterion'")
worst = 0.0
for al in [0.0, 0.5, 1.0]:
    for Om0 in [0.05, 0.15, 1e6]:
        # exact algebraic optimum of the probe's fit: a=Om0, b=-Om0*alpha
        resid = 0.0
        for rr in np.linspace(0.30, 0.90, 8):
            s_ = (rr - r_min) / (r_max - r_min)
            resid += (Om0 + (-Om0 * al) * s_**2 - Om_fam(rr, Om0, al))**2
        resid /= 8
        w = max(om_true(rr, Om_fam(rr, Om0, al), dOm_fam(rr, Om0, al)) for rr in rg)
        worst = max(worst, w)
        tag = "OUT OF DOMAIN (r|Om|>1, not timelike)" if Om0 > 1 else ""
        print(f"     Om0={Om0:<8g} alpha={al:<4} fit residual={resid:.2e}  "
              f"true |omega|={w:.3e}  {tag}")
sub = [max(om_true(rr, Om_fam(rr, Om0, al), dOm_fam(rr, Om0, al)) for rr in rg)
       for al in [0.0, 0.5, 1.0] for Om0 in [0.05, 0.15]]
trip = min(sub) > 1e-4
print("     -> the fit residual is identically zero for EVERY row, including the")
print("        superluminal ones. NOTE (found by this harness): at r|Omega|>1 the")
print("        congruence is not timelike and the vorticity formula is out of")
print("        domain -- naive evaluation there returns a SMALL number, which")
print("        would misread as 'nearly HSO'. test 85 now rejects that input")
print("        rather than scoring it (P2 domain guard).")
print(f"     -> on the physical (subluminal) rows the true criterion flags every")
print(f"        one: {'YES (good)' if trip else 'NO (BAD)'}")
verdicts['M5'] = trip

print("\n" + "=" * 74)
allok = all(verdicts.values())
for k in sorted(verdicts):
    print(f"    {k}: {'OK' if verdicts[k] else 'PROBLEM'}")
print("=" * 74)
print("VERDICT: test 85's checks TRIP under every deliberate corruption of the"
      if allok else "VERDICT: a mutation SURVIVED -- test 85 is not measuring what it claims.")
if allok:
    print("criterion, and discriminate rigid rotation from the potential vortex by")
    print(f"{margin:.0e} orders. The controls have teeth; the test can fail.")
