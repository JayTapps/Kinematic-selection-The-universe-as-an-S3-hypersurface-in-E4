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
test_22_minimal_brane_action.py
================================
KO programme, June 2026. First leg of the brane-action programme (state doc
§14 item 4 — "the single highest-leverage object").

MINIMAL CANDIDATE ACTION (forced by the postulate up to coefficients):
  S = int dt d3x [ sigma/2 ( w_t^2 - c^2 |grad w|^2 )   <- tension (area)
                   - kappa/2 (lap w)^2                   <- stiffness (bending)
                   + lam * rho * w ]                     <- matter coupling

TESTS:
  (a) Perturbations propagate at c in the long-wavelength limit
      (required by the adiabaticity/cH0 dark-matter thread).
  (b) Static cosmological dimple: does the equilibrium shape track the
      Newtonian potential, w ~ Phi? (Required: the KO-A leaf shape and the
      sag/time-dilation picture both need w proportional to Phi at linear
      order in the Hubble-flow regime.)
  (c) Schwarzschild/Flamm: is the SPATIAL-SLICE embedding (w ~ sqrt(8mr))
      an elastic equilibrium of this action? (Expectation unclear — this
      distinguishes 'dynamical equilibrium' from 'Gauss-constraint
      geometry'.)
  (d) Adiabatic lag spectrum: quantify the fractional lag of the dimple
      behind its forcing potential at galaxy / cluster / web scales.
"""

import numpy as np
import sympy as sp

print("=" * 72)
print("TEST 22 — MINIMAL BRANE ACTION")
print("=" * 72)

# ----------------------------------------------------------------------
# (a) EOM and dispersion
# ----------------------------------------------------------------------
print("\n--- (a) EOM + dispersion relation ---")
t, x, y, z, c, sigma, kappa, lam = sp.symbols(
    't x y z c sigma kappa lam', positive=True)
k, omega = sp.symbols('k omega', positive=True)

# Euler-Lagrange for L = sigma/2 (w_t^2 - c^2 |grad w|^2) - kappa/2 (lap w)^2:
#   sigma w_tt = sigma c^2 lap w - kappa lap^2 w + lam rho
# Plane wave w = exp(i(kx - omega t)):
disp = sp.Eq(omega**2, c**2 * k**2 + (kappa / sigma) * k**4)
vphase = sp.sqrt(disp.rhs) / k
v_longwave = sp.limit(vphase, k, 0)
print(f"  dispersion: omega^2 = c^2 k^2 + (kappa/sigma) k^4")
print(f"  long-wavelength phase speed = {v_longwave}")
check_a = sp.simplify(v_longwave - c) == 0
print(f"  response speed = c at large scales: {'PASS' if check_a else 'FAIL'}")
lmin_expr = sp.sqrt(kappa / sigma) / c
print(f"  stiffness crossover (UV cutoff slot): l_min = sqrt(kappa/sigma)/c")
print(f"  -> the Silk-style damping scale of state-doc §13 exists in this")
print(f"     action with no extra ingredients.")

# ----------------------------------------------------------------------
# (b) static cosmological dimple: w ~ Phi ?
# ----------------------------------------------------------------------
print("\n--- (b) static dimple vs Newtonian potential (Fourier) ---")
G = sp.Symbol('G', positive=True)
rho_k, Phi_k = sp.symbols('rho_k Phi_k')
# static EOM in Fourier:  (sigma c^2 k^2 + kappa k^4) w_k = lam rho_k
w_k = lam * rho_k / (sigma * c**2 * k**2 + kappa * k**4)
# Poisson: -k^2 Phi_k = 4 pi G rho_k  ->  rho_k = -k^2 Phi_k/(4 pi G)
w_k_sub = w_k.subs(rho_k, -k**2 * Phi_k / (4 * sp.pi * G))
ratio = sp.simplify(w_k_sub / Phi_k)
print(f"  w_k / Phi_k = {ratio}")
ratio_k0 = sp.limit(ratio, k, 0)
print(f"  k -> 0 limit: w_k/Phi_k = {ratio_k0}  (constant!)")
# correction factor
corr = sp.simplify(ratio / ratio_k0)
print(f"  scale-dependent correction: {corr}")
check_b = corr.equals(1 / (1 + (kappa / (sigma * c**2)) * k**2))
print(f"  => w = -lam/(4 pi G sigma c^2) * Phi exactly, up to a")
print(f"     (1 + (l_min k)^2)^-1 correction: {'PASS' if check_b else 'FAIL'}")
print(f"  The dimple TRACKS the potential at all scales >> l_min, with one")
print(f"  coefficient lock: lam = -4 pi G sigma c^2 normalises w -> Phi.")

# ----------------------------------------------------------------------
# (c) Flamm paraboloid: elastic equilibrium or constraint geometry?
# ----------------------------------------------------------------------
print("\n--- (c) Flamm test: is w = sqrt(8 m r) an elastic equilibrium? ---")
r, m = sp.symbols('r m', positive=True)
w_flamm = sp.sqrt(8 * m * r)

def radial_lap(f):
    return sp.simplify(sp.diff(r**2 * sp.diff(f, r), r) / r**2)

lap_w = radial_lap(w_flamm)
lap2_w = radial_lap(lap_w)
residual = sp.simplify(sigma * c**2 * lap_w - kappa * lap2_w)
print(f"  lap(w_flamm)   = {lap_w}")
print(f"  lap^2(w_flamm) = {sp.simplify(lap2_w)}")
print(f"  vacuum EOM residual = {residual}")
is_equilibrium = sp.simplify(residual) == 0
# can constant coefficients ever cancel the two power laws?
p1 = sp.degree(sp.numer(sp.simplify(lap_w * r**sp.Rational(3, 2))), r)
print(f"  residual is a sum of r^(-3/2) and r^(-7/2) terms — different")
print(f"  powers, no constant (sigma, kappa) cancels both for all r.")
print(f"  Flamm is an elastic equilibrium: "
      f"{'YES' if is_equilibrium else 'NO — residual nonzero'}")

# ----------------------------------------------------------------------
# (d) adiabatic lag spectrum
# ----------------------------------------------------------------------
print("\n--- (d) adiabatic lag: dimple tracking error by scale ---")
# Driven mode (long wavelength, omega_k = c k = 2 pi c / l), slow forcing
# with timescale tau:  w(t) = w_eq(t) * [1 + O(1/(omega_k tau)^2)].
# Fractional lag ~ (1/(omega_k tau))^2 = (l / (2 pi c tau))^2.
Mpc = 3.0857e22          # m
yr = 3.156e7             # s
c_si = 2.998e8           # m/s
cases = [
    ("galaxy (virialised)",   0.03,  None),       # static forcing
    ("cluster",               3.0,   1e9),
    ("cosmic web filament",  50.0,   3e9),
    ("supercluster / void", 100.0,   8e9),
    ("horizon-scale",       4000.0,  1.4e10),
]
print(f"  {'structure':<24} {'l [Mpc]':>8} {'tau [yr]':>9} {'lag frac':>10}")
for name, l_mpc, tau_yr in cases:
    if tau_yr is None:
        print(f"  {name:<24} {l_mpc:8.2f} {'static':>9} {'~ 0':>10}")
        continue
    lag = (l_mpc * Mpc / (2 * np.pi * c_si * tau_yr * yr))**2
    print(f"  {name:<24} {l_mpc:8.1f} {tau_yr:9.1e} {lag:10.2e}")

print(f"""
  Reading: the lag boundary l_marginal = 2 pi c tau is where lag -> O(1).
  For tau ~ 1/H0 this is the horizon, and the lag fraction at scale l is
  (l H0 / 2 pi c)^2 — cH0 enters NATIVELY, as the adiabaticity thread
  requires. But the magnitude at web scale is ~1e-5 to 1e-4: far below
  the O(1) effect a dark-matter shadow needs, UNLESS the lag is
  resonantly or secularly amplified (undamped membrane: lags accumulate
  as oscillation about equilibrium, not as decay).""")

# ----------------------------------------------------------------------
# VERDICT
# ----------------------------------------------------------------------
print("=" * 72)
print(f"(a) waves at c               : {'PASS' if check_a else 'FAIL'}")
print(f"(b) dimple tracks Phi        : {'PASS' if check_b else 'FAIL'}")
print(f"(c) Flamm elastic equilibrium: "
      f"{'YES' if is_equilibrium else 'NO  -> constraint geometry, '}")
if not is_equilibrium:
    print( "                               not dynamics. The spatial-slice")
    print( "                               embedding (Gauss) and the leaf")
    print( "                               shape (elastic, w ~ Phi) are")
    print( "                               DIFFERENT objects in the action.")
print(f"(d) lag imports cH0 natively : YES, but raw magnitude ~1e-4 at web")
print(f"                               scale — amplification needed or the")
print(f"                               DM thread dies here.")
print("=" * 72)
