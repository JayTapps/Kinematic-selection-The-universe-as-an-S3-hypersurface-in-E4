# Classification: RETIRED (RETRACTIONS F1). A main-suite copy of `pre sep 2026 scripts_superseded/retired/
# test_19_KOA_leaf_embedding.py`; the J-factor void-embedding line it served is retracted. Nothing replaces it.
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
test_19: adversarial check of the KO-A leaf derivation.

KO-A: the physical leaf (level set of accumulated proper time along the
matter congruence) carries spatial perturbation psi_leaf = -Phi(1-J),
J = H0 int (Phi/Phi0) dt = 1.116 (LCDM). Derivation chain:
  (1) universal-speed tautology -> path length is the evolution parameter
  (2) time dilation = path tilt (the sag picture)
  (3) gauge shift t -> t + T(x): psi -> psi + H*T  [first-order coordinate
      transformation, valid at any scale: Malik & Wands 2009]
      with T = Delta tau = (Phi/H0) J for regions IN the Hubble flow.

ADVERSARIAL QUESTIONS
 A. Does the leaf embed across the WHOLE compensated profile (void+wall),
    or does the J>1 overshoot MIGRATE the obstruction from voids to walls?
 B. With the bulge gradient term included (w = (c/H0) J Phi), does the
    picture change?
 C. What residual wrinkle slope is required after KO-A, vs before?
 D. Sanity: virialised structures (Schwarzschild-like) are EXEMPT from the
    separate-universe response (decoupled from Hubble flow) -- their slices
    already embed (test_15). The correction applies only to linear regions.

Profile: compensated Gaussian void, KBC-like (sigma=150 Mpc, delta0=0.46).
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid as cumtrapz, quad

# --- compensated void potential (as test_17) ---
N = 40000; rmax = 12.0
r = np.linspace(1e-6, rmax, N)
S = -(1 - r**2/3.0)*np.exp(-r**2/2.0)
I1 = cumtrapz(S*r**2, r, initial=0.0)
I2 = np.trapezoid(S*r, r) - cumtrapz(S*r, r, initial=0.0)
Phi_hat = -(I1/r) - I2
p = Phi_hat/Phi_hat[0]                      # normalised: +1 at centre (hill),
phi0 = Phi_hat[0]                           # dips negative at the wall

# --- LCDM J ---
Om, OL = 0.315, 0.685
E = lambda a: np.sqrt(Om/a**3 + OL)
def D(a):
    v,_ = quad(lambda x: 1.0/(x*E(x))**3, 1e-7, a, limit=200); return 2.5*Om*E(a)*v
aa = np.linspace(1e-4, 1, 3000); Da = np.array([D(x) for x in aa])
J = np.trapezoid((Da/aa)/D(1.0)/(aa*E(aa)), aa)

c_H0, sig, d0 = 4283.0, 150.0, 0.46
A = 1.5*Om*(sig/c_H0)**2*d0*phi0
lam_av = A*(c_H0/sig)*J                     # bulge amplitude, sigma units
print(f"J = {J:.3f}, A = {A:.3e}, bulge lam_av = {lam_av:.4f} sigma")

def min_profile(psi_amp_p, bulge_lam):
    """1 - q'^2 across profile for psi = psi_amp_p * p(r), w = bulge_lam*p."""
    psi  = psi_amp_p*p
    dpsi = np.gradient(psi, r)
    dw   = bulge_lam*np.gradient(p, r)
    F = (1+2*psi) + dw**2
    dqdr = np.sqrt(1+2*psi) + r*dpsi/np.sqrt(1+2*psi)
    cond = 1 - dqdr**2/F
    return cond

scenarios = [
    ("naive slice  psi=-A p, no bulge",      -A,        0.0),
    ("naive slice + bulge",                  -A,        lam_av),
    ("KO-A leaf    psi=-A(1-J)p, no bulge",  -A*(1-J),  0.0),
    ("KO-A leaf + bulge",                    -A*(1-J),  lam_av),
]
print(f"\n{'scenario':>38} {'min cond':>12} {'where (r/sig)':>14} {'embeds?':>8}")
for name, amp, bl in scenarios:
    cond = min_profile(amp, bl)
    i = np.argmin(cond)
    print(f"{name:>38} {cond[i]:12.3e} {r[i]:14.2f} {'YES' if cond[i]>=0 else 'no':>8}")

# --- where does the residual obstruction live under KO-A? ---
cond = min_profile(-A*(1-J), lam_av)
neg = cond < 0
if neg.any():
    rngs = (r[neg].min(), r[neg].max())
    # void core is p>0 region; wall is p<0 region
    wall_mask = p < 0
    frac_in_wall = (neg & wall_mask).sum()/max(neg.sum(),1)
    print(f"\nresidual failing region: r/sig in [{rngs[0]:.2f}, {rngs[1]:.2f}]"
          f", fraction in wall (p<0): {frac_in_wall:.2f}")
    req = np.max(-cond)
    print(f"residual required wrinkle slope = {np.sqrt(req):.5f}")
# compare pre-KO-A requirement
cond0 = min_profile(-A, 0.0)
print(f"pre-KO-A required wrinkle slope  = {np.sqrt(np.max(-cond0)):.5f}")

# --- symbolic check of the gauge shift psi -> psi + H T ---
import sympy as sp
t, T = sp.symbols('t T_x')           # T = T(x) but spatial dependence enters
a_, H_, Phi_ = sp.symbols('a H Phi') # only via grad T terms (second order in
ts = sp.Symbol('t_s')                # the conformal part) -- check conformal part
a_func = sp.Function('a')(ts)
# spatial metric coefficient on new slice t_s = t - T(x):  a(t)^2 (1-2Phi)
# evaluate at t = t_s + T:  a(t_s+T)^2 (1-2Phi) ~ a^2 (1 + 2HT)(1-2Phi)
expr = (a_func.subs(ts, ts+T)**2).series(T, 0, 2).removeO()
expr = sp.simplify(expr/a_func**2)
H_def = sp.diff(a_func, ts)/a_func
check = sp.simplify(expr - (1 + 2*H_def*T))
print(f"\ngauge-shift conformal check (should be 0): {check}")
