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
test_21_homogenisation_lemma.py
================================
KO programme, June 2026. Kill-test for the wrinkle/corrugation mechanism's
bookkeeping (state doc §9, §14 item 2).

CLAIM UNDER TEST (homogenisation lemma, linear order):
Split the brane height field w = wbar + dw (smoothed at scale L + zero-mean
corrugation), with l_sub << L << sigma_void. Then:
  (A) The corrugation enters the coarse-grained induced metric ONLY through
      the quadratic moment <d_i dw d_j dw> — the linear (sign-carrying) term
      averages to zero. Sign upstairs, load downstairs.
  (B) The quadratic moment is positive-semidefinite (sign-definite stretch)
      and isotropises for an isotropic corrugation spectrum.
  (C) Observables are independent of where L sits inside the window
      (the analysis scale must drop out).
  (D) The cross term smooth(grad wbar . grad dw) is negligible after
      coarse-graining (validity of the two-moment bookkeeping).

FAIL conditions: any linear-in-dw survival, anisotropy of the moment for an
isotropic spectrum, or L-dependence of coarse observables beyond tolerance.
"""

import numpy as np
import sympy as sp

print("=" * 72)
print("TEST 21 — HOMOGENISATION LEMMA")
print("=" * 72)

# ----------------------------------------------------------------------
# PART 1 — SYMBOLIC: moment structure of the induced metric
# ----------------------------------------------------------------------
print("\n--- Part 1: symbolic moment split (3D graph in E4) ---")

# Graph embedding x -> (x, w(x)) in flat E4: induced metric
#   g_ij = delta_ij + d_i w d_j w        (exact, all orders in slope)
# Write grad w = a + e  (a = grad wbar, slowly varying; e = grad dw, <e>=0).
a1, a2, a3, e1, e2, e3 = sp.symbols('a1 a2 a3 e1 e2 e3', real=True)
a = sp.Matrix([a1, a2, a3])
e = sp.Matrix([e1, e2, e3])
v = a + e

g = sp.eye(3) + v * v.T
expansion = sp.expand(g - sp.eye(3))

# Averaging rule: <e_i> = 0, <a_i e_j> = a_i <e_j> = 0 (a slowly varying).
# Kill every term linear in e; keep aa^T and <ee^T>.
lin_terms = sp.zeros(3, 3)
for i in range(3):
    for j in range(3):
        poly = sp.Poly(expansion[i, j], e1, e2, e3)
        for monom, coeff in zip(poly.monoms(), poly.coeffs()):
            deg = sum(monom)
            if deg == 1:
                lin_terms[i, j] += coeff * e1**monom[0] * e2**monom[1] * e3**monom[2]

# The linear-in-e part must be exactly a_i e_j + a_j e_i — i.e. it carries
# the corrugation field itself, which has zero mean. After averaging it dies.
expected_lin = a * e.T + e * a.T
check_A = sp.simplify(lin_terms - expected_lin) == sp.zeros(3, 3)
print(f"  Linear-in-corrugation term = a e^T + e a^T (zero-mean): "
      f"{'PASS' if check_A else 'FAIL'}")
print("  => after averaging, corrugation survives ONLY at second moment.")

# Quadratic moment PSD: <ee^T> is a covariance matrix — PSD by construction.
# Area element: det(I + vv^T) = 1 + |v|^2  (stretch quadratic, sign-definite)
det_identity = sp.simplify(sp.det(sp.eye(3) + v * v.T) - (1 + (v.T * v)[0]))
check_B1 = det_identity == 0
print(f"  det(I + vv^T) = 1 + |grad w|^2 identity: "
      f"{'PASS' if check_B1 else 'FAIL'}")
print("  => embedding stretch is quadratic and sign-definite. The wrinkles")
print("     CANNOT carry a sign, by construction. Sign lives in wbar only.")

# ----------------------------------------------------------------------
# PART 2 — NUMERICAL: 2D realisation, L-independence inside the window
# ----------------------------------------------------------------------
print("\n--- Part 2: numerical realisation (2D, periodic box) ---")

rng = np.random.default_rng(21)
N = 1024
box = 200.0          # Mpc
dx = box / N
k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
KX, KY = np.meshgrid(k1, k1, indexing='ij')
K = np.sqrt(KX**2 + KY**2)

# Coherent structure: a compensated void bulge, sigma_void = 25 Mpc
x = (np.arange(N) - N / 2) * dx
X, Y = np.meshgrid(x, x, indexing='ij')
R2 = X**2 + Y**2
sigma_v = 25.0
A_void = 0.05                                    # bulge amplitude (Mpc)
w_void = A_void * np.exp(-R2 / (2 * sigma_v**2))

# Corrugation: isotropic random band, l_sub in [0.5, 3] Mpc
k_lo, k_hi = 2 * np.pi / 3.0, 2 * np.pi / 0.5
phases = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
Pk = np.where((K > k_lo) & (K < k_hi), K**-2.0, 0.0)
dw_f = phases * np.sqrt(Pk)
dw_field = np.real(np.fft.ifft2(dw_f))
dw_field *= 0.002 / dw_field.std()               # rms ~ 2e-3 Mpc

w = w_void + dw_field

def grad(f):
    fx = np.real(np.fft.ifft2(1j * KX * np.fft.fft2(f)))
    fy = np.real(np.fft.ifft2(1j * KY * np.fft.fft2(f)))
    return fx, fy

def lowpass(f, L):
    """Ideal spectral split at k_L = 2*pi/L."""
    kL = 2 * np.pi / L
    return np.real(np.fft.ifft2(np.fft.fft2(f) * (K <= kL)))

def smooth(f, Lam):
    """Gaussian coarse-graining at scale Lam (the observation scale)."""
    return np.real(np.fft.ifft2(np.fft.fft2(f) * np.exp(-(K * Lam)**2 / 2)))

wx, wy = grad(w)
Lambda_obs = 20.0                                # coarse-graining scale
G_full = smooth(wx * wx, Lambda_obs)             # reference: full metric
                                                 # perturbation g_xx - 1

window_L = [4.0, 6.0, 8.0, 10.0, 12.0]           # l_sub=3 << L << 25=sigma_v
print(f"  window: l_sub = 3 Mpc << L in {window_L} << sigma_void = 25 Mpc")
print(f"  {'L':>5} {'parseval err':>13} {'cross/quad':>11} "
      f"{'aniso':>9} {'wall slope':>11}")

results = []
for L in window_L:
    wbar = lowpass(w, L)
    dw = w - wbar
    bx, by = grad(wbar)
    ex, ey = grad(dw)

    # (i) exact partition of total stretch (Parseval, disjoint supports)
    tot = np.mean(wx**2 + wy**2)
    part = np.mean(bx**2 + by**2) + np.mean(ex**2 + ey**2)
    parseval_err = abs(tot - part) / tot

    # (D) cross term vs quadratic term after coarse-graining
    cross = smooth(2 * bx * ex, Lambda_obs)
    quad = smooth(ex * ex, Lambda_obs)
    cross_ratio = np.sqrt(np.mean(cross**2)) / np.sqrt(np.mean(quad**2))

    # (B) isotropy of the corrugation moment
    Mxx, Myy, Mxy = np.mean(ex * ex), np.mean(ey * ey), np.mean(ex * ey)
    aniso = max(abs(Mxx - Myy) / (Mxx + Myy), abs(Mxy) / (Mxx + Myy))

    # (C) coherent observable: max wall slope of wbar (the tilt — the
    # H0-anisotropy carrier). Must not depend on L.
    wall_slope = np.max(np.sqrt(bx**2 + by**2))

    results.append((L, parseval_err, cross_ratio, aniso, wall_slope))
    print(f"  {L:5.1f} {parseval_err:13.2e} {cross_ratio:11.2e} "
          f"{aniso:9.2e} {wall_slope:11.6e}")

slopes = np.array([r[4] for r in results])
L_spread = (slopes.max() - slopes.min()) / slopes.mean()

# (C) also: reconstructed coarse metric independent of L
recon_err = []
for L in window_L:
    wbar = lowpass(w, L)
    dw = w - wbar
    bx, _ = grad(wbar)
    ex, _ = grad(dw)
    G_recon = smooth(bx * bx, Lambda_obs) + smooth(ex * ex, Lambda_obs)
    recon_err.append(np.sqrt(np.mean((G_recon - G_full)**2))
                     / np.sqrt(np.mean(G_full**2)))

print(f"\n  coherent wall-slope spread across L window : {L_spread:.2e}")
print(f"  coarse-metric reconstruction error (max)   : {max(recon_err):.2e}")

# ----------------------------------------------------------------------
# VERDICT
# ----------------------------------------------------------------------
ok = (check_A and check_B1
      and all(r[1] < 1e-10 for r in results)      # exact partition
      and all(r[2] < 0.15 for r in results)       # cross term subdominant
      and all(r[3] < 0.05 for r in results)       # isotropy
      and L_spread < 0.01                         # L drops out of the tilt
      and max(recon_err) < 0.10)                  # two-moment bookkeeping

print("\n" + "=" * 72)
print(f"VERDICT: {'PASS' if ok else 'FAIL'} — homogenisation lemma "
      f"{'holds' if ok else 'BROKEN'} at linear order")
print("=" * 72)

# ----------------------------------------------------------------------
# PART 3 — HARDENED: continuous spectrum, no spectral gap
# ----------------------------------------------------------------------
print("\n--- Part 3: hardened — continuous P(k) ~ k^-3, no gap ---")
phases = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
kmin, kmax = 2 * np.pi / 80.0, 2 * np.pi / 0.5
Pk2 = np.where((K > kmin) & (K < kmax), np.maximum(K, kmin)**-3.0, 0.0)
w2 = np.real(np.fft.ifft2(phases * np.sqrt(Pk2)))
w2 *= 0.01 / w2.std()

wx2, wy2 = grad(w2)
G_full2 = smooth(wx2 * wx2, Lambda_obs)
print(f"  {'L':>5} {'cross/quad':>11} {'recon err':>10} {'coh slope rms':>14}")
res3 = []
for L in window_L:
    wbar = lowpass(w2, L)
    dw = w2 - wbar
    bx, by = grad(wbar)
    ex, ey = grad(dw)
    cross = smooth(2 * bx * ex, Lambda_obs)
    quad = smooth(ex * ex, Lambda_obs)
    cr = np.sqrt(np.mean(cross**2)) / np.sqrt(np.mean(quad**2))
    G_recon = smooth(bx * bx, Lambda_obs) + smooth(ex * ex, Lambda_obs)
    re = (np.sqrt(np.mean((G_recon - G_full2)**2))
          / np.sqrt(np.mean(G_full2**2)))
    # coherent observable: rms slope of wbar smoothed at the OBSERVATION
    # scale (what the tilt mechanism actually uses)
    coh = np.sqrt(np.mean(smooth(bx, Lambda_obs)**2
                          + smooth(by, Lambda_obs)**2))
    res3.append((L, cr, re, coh))
    print(f"  {L:5.1f} {cr:11.2e} {re:10.2e} {coh:14.6e}")

cohs = np.array([r[3] for r in res3])
spread3 = (cohs.max() - cohs.min()) / cohs.mean()
print(f"\n  coherent-tilt spread across L window (no gap): {spread3:.2e}")
ok3 = (all(r[1] < 0.35 for r in res3) and all(r[2] < 0.10 for r in res3)
       and spread3 < 0.02)
print(f"  hardened verdict: {'PASS' if ok3 else 'FAIL'}")
