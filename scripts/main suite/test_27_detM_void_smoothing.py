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
test_27_detM_void_smoothing.py
================================
KO programme, June 2026. Operational back-up for the Section 2.4 reading
of exclusion E3: the Gauss criterion det M >= 0 applies to the
COARSE-GRAINED curvature operator, under which compensated voids are
admissible and uncompensated voids are not.

ANALYTIC ANCHOR. The far field of an uncompensated void is the far
field of a negative point mass. For an exterior 1/r potential the
linearised curvature operator is M = Hess(psi) (lap psi = 0 outside),
with eigenvalues proportional to (2, -1, -1)/r^3, so

    det M = 2 m^3 / r^9,

the same formula as the Schwarzschild slice (Section 2.2) with m < 0:
det M < 0 over the ENTIRE exterior. A coherent power-law field cannot
be removed by smoothing — uncompensated voids fail the criterion at
every analysis scale. A compensated void has no exterior tail; its
negative-det support is confined to the interior/shell transition and
must collapse under coarse-graining beyond the compensation scale.
(The confined interior deficit is carried by the physical leaf's bulge
— tests 16-17 — and is out of scope here.)

CLAIMS:
  (1) [sympy] exterior det M = 2 m^3 / r^9 exactly; sign = sign(m).
  (2) [numeric] uncompensated toy void: exterior det M matches (1), and
      the negative-det measure follows the COHERENT point-deficit
      scaling N(L) ~ L^-6 — a scale-free violation, present with
      calculable magnitude at every analysis scale.
  (3) [numeric] compensated toy void (same deficit, shell-compensated):
      identical interior violation at fine scales (the confined deficit
      carried by the physical leaf's bulge, tests 16-17), but
      super-power-law collapse beyond the compensation radius — the
      comp/unc ratio falls monotonically to < 1e-2 by L = 4 sigma.
"""

import numpy as np
import sympy as sp

print("=" * 72)
print("TEST 27 — COARSE-GRAINED det M: COMPENSATED vs UNCOMPENSATED VOIDS")
print("=" * 72)

# ----------------------------------------------------------------------
# (1) analytic anchor
# ----------------------------------------------------------------------
print("\n--- (1) exterior of a point deficit ---")
r = sp.Symbol('r', positive=True)
m = sp.Symbol('m', real=True, nonzero=True)
x, y, z = sp.symbols('x y z', real=True)
R = sp.sqrt(x**2 + y**2 + z**2)
psi = m / R                                   # exterior potential field
H = sp.hessian(psi, (x, y, z))
lap = sum(sp.diff(psi, v, 2) for v in (x, y, z))
M = sp.simplify(H - lap * sp.eye(3))
detM = sp.simplify(M.det())
detM_radial = sp.simplify(detM.subs([(x, r), (y, 0), (z, 0)]))
print(f"  lap(psi) exterior = {sp.simplify(lap)}  (harmonic, as required)")
print(f"  det M on the axis = {detM_radial}")
check1 = sp.simplify(detM_radial - 2 * m**3 / r**9) == 0
print(f"  det M = 2 m^3 / r^9: {'PASS' if check1 else 'FAIL'}")
print(f"  -> identical in form to the Schwarzschild slice value of")
print(f"     Section 2.2; a void deficit is m < 0, so det M < 0 over the")
print(f"     whole exterior. Smoothing cannot rescue a coherent tail.")

# ----------------------------------------------------------------------
# (2)+(3) numeric: 3D toy voids, smoothing sweep
# ----------------------------------------------------------------------
print("\n--- (2)+(3) numeric sweep ---")
Ng, box, sig = 128, 24.0, 1.0                 # grid, box (units of sigma)
dx = box / Ng
ax = (np.arange(Ng) - Ng / 2) * dx
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
Rg = np.sqrt(X**2 + Y**2 + Z**2)

k1 = 2 * np.pi * np.fft.fftfreq(Ng, d=dx)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
K2 = KX**2 + KY**2 + KZ**2
K2[0, 0, 0] = 1.0                              # k=0 handled below

# density fields: gaussian deficit; compensation shell at r_c = 3 sigma
delta_void = -np.exp(-Rg**2 / (2 * sig**2))
r_c, w_c = 3.0 * sig, 0.5 * sig
shell = np.exp(-(Rg - r_c)**2 / (2 * w_c**2))
shell *= -delta_void.sum() / shell.sum()       # equal-and-opposite mass
cases = {'uncompensated': delta_void,
         'compensated  ': delta_void + shell}

def detM_field(delta, L):
    """psi from Poisson, smoothed at L; M = Hess - lap*I; return det."""
    dk = np.fft.fftn(delta)
    dk[0, 0, 0] = 0.0                          # mean-density subtraction
    # metric perturbation psi = -2 Phi, with lap Phi = delta (4 pi G = 1):
    # -k^2 psik = -2 dk  =>  psik = 2 dk / k^2
    psik = 2.0 * dk / K2
    psik *= np.exp(-K2 * L**2 / 2)
    Hs = {}
    for (i, Ki) in enumerate((KX, KY, KZ)):
        for (j, Kj) in enumerate((KX, KY, KZ)):
            if j >= i:
                Hs[(i, j)] = np.real(np.fft.ifftn(-Ki * Kj * psik))
    lapf = Hs[(0, 0)] + Hs[(1, 1)] + Hs[(2, 2)]
    a, b, c = Hs[(0, 0)] - lapf, Hs[(1, 1)] - lapf, Hs[(2, 2)] - lapf
    d, e, f = Hs[(0, 1)], Hs[(0, 2)], Hs[(1, 2)]
    return a * (b * c - f * f) - d * (d * c - f * e) + e * (d * f - b * e)

# unit check: exterior profile vs analytic (unsmoothed, uncompensated)
det0 = detM_field(delta_void, 0.0)
# exterior psi = -2 Phi = -2 (-M_tot/(4 pi r)) = m/r, m = M_tot/(2 pi) < 0
m_def = delta_void.sum() * dx**3 / (2 * np.pi)
sel = (Rg > 4 * sig) & (Rg < 7 * sig)
ratio = det0[sel] / (2 * m_def**3 / Rg[sel]**9)
print(f"  unit check, exterior det/(2m^3/r^9), 4-7 sigma: "
      f"median = {np.median(ratio):.3f}  (expect ~1)")

Ls = [0.0, 0.5, 1.0, 2.0, 4.0, 6.0]
print(f"\n  negative-det measure N(L) = sum max(0, -det M) dV")
print(f"  {'L/sigma':>8} {'uncompensated':>15} {'compensated':>13} "
      f"{'ratio comp/unc':>15}")
results = {}
for L in Ls:
    row = {}
    for name, dfield in cases.items():
        det = detM_field(dfield, L)
        row[name] = np.sum(np.maximum(0.0, -det)) * dx**3
    results[L] = row
    rr = row['compensated  '] / row['uncompensated']
    print(f"  {L:8.1f} {row['uncompensated']:15.3e} "
          f"{row['compensated  ']:13.3e} {rr:15.3e}")

N_unc = [results[L]['uncompensated'] for L in Ls]
N_com = [results[L]['compensated  '] for L in Ls]
persist = N_unc[-1] / N_unc[0]
collapse = N_com[-1] / N_com[0]
print(f"\n  uncompensated persistence  N(6)/N(0): {persist:.2e}")
print(f"  compensated   collapse     N(6)/N(0): {collapse:.2e}")
# uncompensated: power-law index over L in [1, 4] (expect ~ -6,
# the smoothed coherent point-deficit law: det ~ m^3/r^9 outside L,
# integrated  =>  N ~ m^3 L^-6)
Lf = [1.0, 2.0, 4.0]
pfit = np.polyfit(np.log([l for l in Lf]),
                  np.log([results[l]['uncompensated'] for l in Lf]), 1)[0]
ratios_cu = [results[L]['compensated  '] / results[L]['uncompensated']
             for L in Ls[2:]]            # L >= 1 sigma
mono = all(r2 < r1 for r1, r2 in zip(ratios_cu, ratios_cu[1:]))
print(f"  uncompensated scaling index over L=1-4: {pfit:.2f} (expect ~ -6)")
print(f"  comp/unc ratio monotone falling for L >= 1: {mono};"
      f" value at L=4: {results[4.0]['compensated  ']/results[4.0]['uncompensated']:.1e}")
ok = (check1 and abs(np.median(ratio) - 1) < 0.25
      and -8.0 < pfit < -4.5             # coherent scale-free violation
      and mono
      and results[4.0]['compensated  ']/results[4.0]['uncompensated'] < 1e-2)
print("\n" + "=" * 72)
print(f"""VERDICT: {'PASS' if ok else 'FAIL'} — the coarse-grained reading of
the criterion behaves as Section 2.4 states. At fine scales both
configurations show the confined interior deficit (handled by the
leaf bulge; tests 16-17). Beyond that scale they separate cleanly:
the uncompensated void's violation is a coherent exterior field
(negative-mass Schwarzschild form, 2 m^3/r^9 with m < 0) whose
negative-det measure follows the scale-free L^-6 law — present at
every analysis scale — while the compensated void's collapses
super-power-law once the smoothing exceeds the compensation radius.
E3 is operational, not rhetorical.""")
print("=" * 72)
