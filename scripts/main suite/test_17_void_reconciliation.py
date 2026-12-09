# Classification: RETIRED (RETRACTIONS F1). A main-suite copy of a KO-era void-embedding script; the det M
# criterion it uses is blind to Codazzi, and the void-embedding line it served is retracted. Nothing replaces it.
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
test_17_void_reconciliation.py  (KO framework)

QUESTION
test_16 showed a bulge of amplitude B* = 2*sqrt(2)*sigma*sqrt(A) rescues void
embeddability for a FREE bulge shape. Physically the bulge shape is LOCKED:
w(x) = accumulated differential advance ~ integral of Phi(x,t) dt, so the bulge
tracks the void's potential profile. Does the locked, physically normalised
bulge close the gap for a realistic (compensated) void under LCDM growth?

PIECES
 1. Compensated Gaussian void delta(r) = -d0 (1 - r^2/3s^2) exp(-r^2/2s^2)
    (mass-conserving: evacuated mass sits in the wall). Exact Poisson solve.
    NOTE: an UNCOMPENSATED void has a -k/r potential tail = negative-mass
    Schwarzschild exterior, which has det M < 0 at ALL radii -> embedding
    REQUIRES voids to be compensated. (Side result; physically voids are.)
 2. LCDM growth history (Om=0.315): Phi propto D(a)/a.
       J_plain   = H0 * int (Phi(t)/Phi0) dt           = 1.116
       J_stretch = same with comoving stretch (a0/a)    = 3.948
    (J_plain > 1 because potentials were stronger in the past: ISW physics.)
 3. Slicing self-consistency (SIGN CURRENTLY UNPINNED -- framework
    microphysics): the constant-w4 surface samples different cosmic times at
    different positions. Three accountings bracketed:
      (i)   A_eff = A(1-J): sampling cancels the potential perturbation
            -> voids embed trivially (problem dissolves)
      (ii)  A_eff = A: no correction (baseline)
      (iii) A_eff = A(1+J): advance-ahead = earlier-time sampling -> worse
 4. Smooth locked-shape bulge verdict.
 5. Wrinkle budget: substructure (galaxies/groups/sub-filaments inside the
    void) each accumulate their own differential advance, corrugating the
    brane at scale ell with rms slope ~ (c/H0) * J * Phi_sub / ell.
    The induced-metric stretch from corrugation ~ <w'^2> (homogenised).
 6. Tension probe: smoothing the bulge (tension penalises curvature) -- does
    required amplitude rise?

RESULTS (this run)
 - Locked smooth bulge: lambda* DIVERGES under accountings (ii) and (iii).
   Structural cause: at the compensated wall the potential gradient (hence
   bulge slope) vanishes at a radius where the embedding deficit does not.
   The deficit vanishes linearly, the rescue quadratically, at that annulus
   -> no amplitude closes it. The coherent bulge ALONE cannot carry the
   embedding. Tension/smoothing makes this worse, not better.
 - Wrinkle budget: required rms slope 1.5% (baseline) to 2.1% (worst case).
   Available substructure slope 1.6%--48% across Phi_sub in [1e-5, 1e-4],
   ell in [1, 10] Mpc. Oversupplied by ~1-500x in slope^2. CLOSES, robustly,
   under all slicing accountings.
 - Under accounting (i) the problem self-cancels and no mechanism is needed.

VERDICT
Void embeddability: resolved at order-of-magnitude by substructure
corrugation (wrinkles); coherent-bulge-only mechanism EXCLUDED; slicing sign
OPEN (decides which mechanism carries it, not whether it is carried).
Tension's role under the wrinkle resolution: UV cutoff on the corrugation
spectrum, not amplitude amplifier.

OPEN ITEMS
 - Codazzi (differential) condition unchecked everywhere.
 - Homogenisation of the wrinkle metric contribution stated at the
   order-of-magnitude level; rigorous averaged statement needed.
 - Slicing-correction sign requires pinning the brane stretch microphysics.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid as cumtrapz, quad

# ---------- 1. compensated void & exact Poisson ----------
N = 40000; rmax = 12.0
r = np.linspace(1e-6, rmax, N)
S = -(1 - r**2/3.0)*np.exp(-r**2/2.0)          # compensated, depth -1, sigma=1
I1 = cumtrapz(S*r**2, r, initial=0.0)
I2 = np.trapezoid(S*r, r) - cumtrapz(S*r, r, initial=0.0)
Phi_hat = -(I1/r) - I2                          # units: kappa * delta0 * sigma^2
dP = np.gradient(Phi_hat, r); d2P = np.gradient(dP, r)
print(f"Poisson check: max|lap Phi - S| = "
      f"{np.max(np.abs(d2P[200:-200] + 2*dP[200:-200]/r[200:-200] - S[200:-200])):.2e}")
p = Phi_hat/Phi_hat[0]; phi0 = Phi_hat[0]
print(f"central potential coefficient = {phi0:.4f}  (analytic 1/3)")

# ---------- 2. LCDM growth ----------
Om, OL = 0.315, 0.685
E = lambda a: np.sqrt(Om/a**3 + OL)
def D(a):
    v, _ = quad(lambda x: 1.0/(x*E(x))**3, 1e-6, a)
    return 2.5*Om*E(a)*v
D0 = D(1.0)
aa = np.linspace(1e-4, 1, 3000)
Da = np.array([D(x) for x in aa])
J  = np.trapezoid((Da/aa)/D0/(aa*E(aa)), aa)
Js = np.trapezoid((Da/aa)/D0/(aa*aa*E(aa)), aa)
t0 = np.trapezoid(1.0/(aa*E(aa)), aa)
print(f"LCDM: H0*t0 = {t0:.3f}, J_plain = {J:.3f}, J_stretch = {Js:.3f}")

# ---------- void parameters ----------
c_H0 = 4283.0                                   # Mpc (c/H0)
sig, d0 = 150.0, 0.46                           # KBC-like
A = 1.5*Om*(sig/c_H0)**2*d0*phi0
print(f"KBC-like void: sigma={sig} Mpc, delta0={d0}, A = {A:.3e}")

# ---------- 4. locked-shape smooth bulge ----------
def lam_required(A_eff, smooth_sig=0.0):
    psi = -A_eff*p
    dpsi = np.gradient(psi, r)
    pp = p.copy()
    if smooth_sig > 0:
        from scipy.ndimage import gaussian_filter1d
        pp = gaussian_filter1d(p, smooth_sig/(r[1]-r[0]))
    dp_ = np.gradient(pp, r)
    def mincond(lam):
        F = (1+2*psi) + (lam*dp_)**2
        dqdr = np.sqrt(1+2*psi) + r*dpsi/np.sqrt(1+2*psi)
        return np.min(1 - dqdr**2/F)
    if mincond(0.0) >= 0: return 0.0
    lo, hi = 0.0, 5.0
    if mincond(hi) < 0: return np.inf
    for _ in range(60):
        mid = (lo+hi)/2
        if mincond(mid) >= 0: hi = mid
        else: lo = mid
    return hi

print(f"\n--- smooth locked-shape bulge verdict ---")
print(f"{'accounting':>22} {'A_eff':>11} {'lam*':>8} {'avail':>8} {'avail_str':>10}")
for name, Aeff in [("(i) cancel A(1-J)", A*(1-J)),
                   ("(ii) baseline A", A),
                   ("(iii) worse A(1+J)", A*(1+J))]:
    ls = lam_required(Aeff)
    print(f"{name:>22} {Aeff:11.3e} {ls:8.3f} {A*(c_H0/sig)*J:8.4f} "
          f"{A*(c_H0/sig)*Js:10.4f}")
print("(lam* = 0: embeds with no bulge; lam* = inf: NO amplitude closes it)")

# ---------- 5. wrinkle budget ----------
print(f"\n--- wrinkle (substructure corrugation) budget ---")
for name, Aeff in [("(ii) baseline", A), ("(iii) worst", A*(1+J))]:
    psi = -Aeff*p; dpsi = np.gradient(psi, r)
    req = np.max(2*r*dpsi - 2*psi)
    print(f"{name}: required rms slope = {np.sqrt(max(req, 0)):.4f}"
          f"   (<w'^2> = {req:.3e})")
print("available slope = (c/H0)*J*Phi_sub/ell :")
for Phis in [1e-5, 3e-5, 1e-4]:
    row = [c_H0*J*Phis/ell for ell in (1, 3, 10)]
    print(f"  Phi_sub={Phis:7.0e}: {row[0]:.3f} (1 Mpc), {row[1]:.3f} (3 Mpc), "
          f"{row[2]:.3f} (10 Mpc)")

# ---------- 6. tension probe ----------
print(f"\n--- tension probe: lam* vs bulge smoothing (accounting ii) ---")
for sm in [0.0, 0.3, 0.6, 1.0]:
    print(f"smoothing {sm:.1f} sigma: lam* = {lam_required(A, sm)}")
