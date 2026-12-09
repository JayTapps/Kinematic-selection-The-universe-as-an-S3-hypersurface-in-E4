# Classification: RETIRED. A KO-era kill test of a rotation-curve candidate. Its verdict is FAIL (the candidate it
# tested is dead), so it exits 1. No canon result rests on it.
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
test_24_rar_shape.py
================================
KO programme, June 2026. THE DISCRIMINATOR for the fossil-stretch
dark-matter candidate (test 23, update doc §4 kill condition 2).

EMPIRICAL TARGET: the radial acceleration relation (McGaugh, Lelli &
Schombert 2016 fitting function),
    g_obs = g_bar / (1 - exp(-sqrt(g_bar/g_dag))),  g_dag = 1.2e-10 m/s^2
with observed scatter ~0.13 dex (mostly observational). Limits:
    high g:  g_obs -> g_bar
    low  g:  g_obs -> sqrt(g_bar g_dag)   [log-log slope 1/2]

MODELS UNDER TEST (both from test 23, no new ingredients):
  A. Additive environmental floor:  g_obs = g_bar + g_f,
     g_f drawn from the honest test-23b range (+/- 2 dex about g_dag).
  B. Elastic self-energy of the galaxy's OWN fossil dimple
     (channel 3 with the sigma c^2 = rho_Lambda identification):
     rho_wr(r) = (sigma/2) s(r)^2,  s(r) = J g_bar(r) / (c H0).
"""

import numpy as np

print("=" * 72)
print("TEST 24 — RAR SHAPE: THE DISCRIMINATOR")
print("=" * 72)

# constants
G = 6.674e-11
c = 2.998e8
Mpc = 3.0857e22
kpc = Mpc / 1000.0
Msun = 1.989e30
H0 = 70 * 1000 / Mpc
cH0 = c * H0
g_dag = 1.2e-10
J = 1.116
rho_crit = 3 * H0**2 / (8 * np.pi * G)
rho_L = 0.685 * rho_crit          # mass-equivalent dark-energy density

def rar(gbar):
    return gbar / (1 - np.exp(-np.sqrt(gbar / g_dag)))

def loglog_slope(f, g):
    eps = 1.001
    return np.log(f(g * eps) / f(g)) / np.log(eps)

# ----------------------------------------------------------------------
# Empirical limits (sanity)
# ----------------------------------------------------------------------
print("\n--- empirical target ---")
print(f"  low-g log-log slope of RAR at g_bar = 1e-13: "
      f"{loglog_slope(rar, 1e-13):.3f}  (must be ~0.5)")

# ----------------------------------------------------------------------
# MODEL A — additive floor
# ----------------------------------------------------------------------
print("\n--- Model A: additive environmental floor ---")
fA = lambda g: g + g_dag
slope_A = loglog_slope(fA, 1e-13)
print(f"  low-g log-log slope: {slope_A:.4f}  (data: 0.5)  "
      f"{'FAIL' if abs(slope_A - 0.5) > 0.1 else 'PASS'}")
print("  -> an additive floor FLATTENS at low g; the data RISE as")
print("     sqrt(g_bar). Wrong asymptote, unambiguously.")

# scatter: floor varies with environment across the honest 23b range
rng = np.random.default_rng(24)
log_gf = rng.uniform(np.log10(g_dag) - 2, np.log10(g_dag) + 2, 20000)
gf = 10.0**log_gf
gbar_test = 0.1 * g_dag
gobs_A = gbar_test + gf
scatter_A = np.std(np.log10(gobs_A))
print(f"  predicted scatter at g_bar = 0.1 g_dag: {scatter_A:.2f} dex")
print(f"  observed RAR scatter:                   0.13 dex")
print(f"  {'FAIL' if scatter_A > 0.3 else 'PASS'} — an environmental floor"
      f" cannot hide a +/-2 dex input range in a")
print("  0.13 dex relation. Two independent kills on Model A.")

# ----------------------------------------------------------------------
# MODEL B — own-dimple elastic energy (channel 3, sigma c^2 = rho_Lambda)
# ----------------------------------------------------------------------
print("\n--- Model B: elastic self-energy of the galaxy's own dimple ---")
# Toy galaxy: exponential disk, M_d = 5e10 Msun, R_d = 3 kpc (spherical
# enclosed-mass approximation — adequate for an order-of-magnitude shape
# test).
Md, Rd = 5e10 * Msun, 3 * kpc
r = np.logspace(np.log10(0.5 * kpc), np.log10(100 * kpc), 400)
Menc = Md * (1 - (1 + r / Rd) * np.exp(-r / Rd))
g_bar = G * Menc / r**2

slope_field = J * g_bar / cH0                  # the fossil dimple slope
rho_wr = 0.5 * rho_L * slope_field**2          # capped wrinkle density
M_wr = np.concatenate(([0], np.cumsum(
    4 * np.pi * 0.5 * (rho_wr[1:] * r[1:]**2 + rho_wr[:-1] * r[:-1]**2)
    * np.diff(r))))
g_wr = G * M_wr / r**2

g_needed = rar(g_bar) - g_bar                  # what the data demand
ratio = np.where(g_needed > 0, g_wr / g_needed, np.nan)
i10 = np.argmin(np.abs(r - 10 * kpc))
i30 = np.argmin(np.abs(r - 30 * kpc))
print(f"  dimple slope at 10 kpc: {slope_field[i10]:.3f}   "
      f"at 30 kpc: {slope_field[i30]:.3f}")
print(f"  {'r [kpc]':>8} {'g_bar':>10} {'g_needed':>10} {'g_wrinkle':>11} "
      f"{'shortfall':>10}")
for i in (i10, i30):
    print(f"  {r[i]/kpc:8.1f} {g_bar[i]:10.2e} {g_needed[i]:10.2e} "
          f"{g_wr[i]:11.2e} {g_wr[i]/g_needed[i]:10.1e}")

# the ceiling argument: rho_wr <= (sigma c^2/2) * s_max^2 <= rho_Lambda
# even at slope = 1. Max acceleration from a rho_Lambda-capped density
# over galaxy scale R:
R_gal = 30 * kpc
g_ceiling = (4 * np.pi / 3) * G * rho_L * R_gal
print(f"\n  CEILING: even at slope = 100%, wrinkle energy density is capped")
print(f"  at ~rho_Lambda. Max acceleration over 30 kpc: "
      f"{g_ceiling:.1e} m/s^2")
print(f"  vs needed ~{g_needed[i30]:.1e} m/s^2 — short by "
      f"{g_needed[i30]/g_ceiling:.0e}x.")
print(f"  Halo densities are ~1e5-1e6 x rho_Lambda; an elastic field whose")
print(f"  energy density cannot exceed ~rho_Lambda CANNOT make halos,")
print(f"  for ANY slope distribution. FAIL — and the failure is")
print(f"  structural, not parametric.")

# ----------------------------------------------------------------------
# The residue worth keeping
# ----------------------------------------------------------------------
print("\n--- residue [SPEC] ---")
print(f"  Fossil dimple slope s = J g_bar/(c H0):")
print(f"    at g_bar = g_dag      : s = {J*g_dag/cH0:.2f}")
print(f"    at g_bar = c H0       : s = {J:.2f}  (slope ~ UNITY)")
print(f"  The RAR knee (g_dag ~ cH0/2pi) sits exactly where the galaxy's")
print(f"  own embedding slope reaches O(0.2), and slope hits 1 at")
print(f"  g_bar ~ cH0. In KO, 'low acceleration' IS 'nonlinear embedding'.")
print(f"  The framework locates MOND phenomenology at the precise boundary")
print(f"  where its own linear machinery stops being trustworthy. Not a")
print(f"  mechanism — a signpost. Recorded.")

print("\n" + "=" * 72)
print("""VERDICT: FAIL — fossil-stretch candidate is DEAD as a RAR /
rotation-curve mechanism.
  Model A: wrong low-g asymptote (slope 0 vs 0.5) AND scatter
           catastrophe (0.9 dex vs 0.13 dex observed).
  Model B: structurally capped at ~rho_Lambda energy density;
           5-7 dex short of rotation-curve demands at galaxy scale.
SURVIVES as: (i) lensing-channel large-scale effect [T2-able],
(ii) cosmic mean-budget remark (within ~3x), (iii) the nonlinearity-
onset coincidence at g ~ cH0 [SPEC]. Dark matter remains open.""")
print("=" * 72)
