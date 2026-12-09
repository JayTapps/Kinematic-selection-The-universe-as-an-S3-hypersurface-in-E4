# Classification: RETIRED (RETRACTIONS F1)
# Note: the main-suite copy of the retired KO-A comparison.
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
test_20: consistency pass of the Paper-1 boxed predictions against KO-A.

The Section-2 exclusions were derived on the naive comoving slice.
KO-A says the physical leaf carries psi_leaf = -Phi(1-J) in Hubble-flow
regions (J=1.116). Which predictions survive on the physical leaf?

 P1. k >= 0 (H3 forbidden):       background-level. Background Phi = 0,
                                  no KO-A correction. Expect: SURVIVES.
 P2. no compact flat topology:    background/topological. Expect: SURVIVES.
 P3. voids must be compensated:   PERTURBATIVE, derived from the
                                  negative-mass 1/r tail on the naive
                                  slice. Tail is in the Hubble flow ->
                                  KO-A applies. Expect: AT RISK.

Test P3 numerically: uncompensated Gaussian void (raw -d0 exp(-r^2/2s^2),
no compensating shell -> potential has +G|M|/r hill tail). Evaluate the
embedding condition on (a) naive slice, (b) KO-A leaf, far into the tail.
Also check the mirror case: uncompensated linear OVERdensity on the KO-A
leaf (does the obstruction migrate there, and at what size?).
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid as cumtrapz, quad

N = 60000; rmax = 30.0
r = np.linspace(1e-6, rmax, N)

def potential(delta_profile):
    I1 = cumtrapz(delta_profile*r**2, r, initial=0.0)
    I2 = np.trapezoid(delta_profile*r, r) - cumtrapz(delta_profile*r, r, initial=0.0)
    return -(I1/r) - I2

# LCDM J
Om = 0.315; E = lambda a: np.sqrt(Om/a**3 + 1-Om)
def D(a):
    v,_ = quad(lambda x: 1.0/(x*E(x))**3, 1e-7, a, limit=200); return 2.5*Om*E(a)*v
aa = np.linspace(1e-4,1,2500); Da = np.array([D(x) for x in aa])
J = np.trapezoid((Da/aa)/D(1.0)/(aa*E(aa)), aa)

c_H0, sig, d0 = 4283.0, 150.0, 0.46
kap = 1.5*Om*(sig/c_H0)**2

def cond(psi):
    dpsi = np.gradient(psi, r)
    dqdr = np.sqrt(1+2*psi) + r*dpsi/np.sqrt(1+2*psi)
    return 1 - dqdr**2/(1+2*psi)

print(f"J = {J:.3f}\n")
for name, prof in [("UNCOMPENSATED VOID", -d0*np.exp(-r**2/2)),
                   ("UNCOMPENSATED OVERDENSITY", +d0*np.exp(-r**2/2))]:
    Phi = kap*potential(prof)            # dimensionless Phi/c^2 profile
    for slice_name, psi in [("naive slice", -Phi), ("KO-A leaf", -Phi*(1-J))]:
        cnd = cond(psi)
        tail = r > 3.0                   # well outside the structure
        mn_all, mn_tail = cnd.min(), cnd[tail].min()
        i = np.argmin(cnd)
        verdict = "embeds" if mn_all >= -1e-14 else f"FAILS (min {mn_all:.2e} at r={r[i]:.1f}s)"
        print(f"{name:>26} | {slice_name:>11}: {verdict};  tail min = {mn_tail:+.2e}")
    print()

# size of residual deficit on KO-A leaf for the overdensity (wrinkle coverage?)
Phi = kap*potential(+d0*np.exp(-r**2/2))
cnd = cond(-Phi*(1-J))
req = np.sqrt(max(-cnd.min(), 0))
print(f"residual wrinkle slope required (KO-A leaf, uncomp. overdensity): {req:.5f}")
print(f"(compare ambient substructure supply ~0.016-0.48 from test_17)")
