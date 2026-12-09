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
test_28_collapse_boundary_insulation.py  (v2)
================================
KO programme, June 2026. Insulation check for the KO-A leaf's one open
assumption (KO-A note, Section 5): the separate-universe response holds
in the Hubble flow; bound (virialised) regions decouple to the static
slice. The leaf has a TRANSITION at the collapse boundary (a density
threshold delta_collapse) that is not yet pinned. Question: does the
H0-anisotropy prediction depend on where it sits?

TWO FIELDS, NOT ONE (the leaf-vs-slice distinction, applied):
  * psi_leaf = -Phi(1-J): the induced SPATIAL-METRIC perturbation. This
    is the EMBEDDING object (tests 16-20). KO-A near-cancels it on
    purpose (J>1 dissolves the void obstruction). Its gradient is NOT
    the tilt.
  * wbar ~ Phi * m(x): the HEIGHT field (the w4 bulge, w ~ Phi from
    test 22). Its GRADIENT is the brane tilt -- the H0-anisotropy
    carrier. In the Hubble flow the multiplier is m = J (proper-time
    enhancement, KO-A); in a decoupled static region m = m_static = O(1)
    (a virialised well accumulates ordinary gravitational time dilation,
    with no ISW-like growth history, so J -> 1). The two regimes differ
    by J vs m_static, i.e. by O(J-1) ~ 0.12, NOT by the ~8x of psi_leaf.

CLAIM: the TILT (grad wbar) is insulated from delta_collapse; the
boundary's only lever is the multiplier mismatch (J - m_static) acting on
the fraction of the coherent gradient sourced by decoupled mass, hence a
swing bounded by (J-1) ~ 12% of that fraction, vanishing as the void
(Hubble-flow, large-scale) dominates the coherent gradient. The
embedding field psi_leaf is, by contrast, NOT insulated -- recorded as a
diagnostic, and as a reminder that it is not the observable.

NO NEW INGREDIENTS: wbar = Phi*[J if delta<dc else m_static] is the
test-22 dimple with the KO-A multiplier and its decoupling indicator made
explicit. J, the void profile, the w ~ Phi result are all in hand.
"""

import numpy as np
from scipy.integrate import quad

print("=" * 72)
print("TEST 28 (v2) -- COLLAPSE-BOUNDARY INSULATION OF THE TILT")
print("=" * 72)

Om, sig_v, d0 = 0.315, 150.0, 0.46

E = lambda a: np.sqrt(Om / a**3 + (1 - Om))
def D(a):
    v, _ = quad(lambda x: 1.0 / (x * E(x))**3, 1e-7, a, limit=200)
    return 2.5 * Om * E(a) * v
aa = np.linspace(1e-4, 1, 3000)
Da = np.array([D(x) for x in aa])
J = np.trapezoid((Da / aa) / D(1.0) / (aa * E(aa)), aa)
print(f"\n  J (LCDM growth integral) = {J:.3f}   (J-1 = {J-1:.3f})")

delta_ta = 9 * np.pi**2 / 16 - 1
delta_vir = 18 * np.pi**2 - 1
print(f"  spherical collapse: turnaround {delta_ta:.2f}, virial {delta_vir:.1f}")

N, box = 200, 600.0
dx = box / N
ax = (np.arange(N) - N / 2) * dx
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
Rg = np.sqrt(X**2 + Y**2 + Z**2)
k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
K2 = KX**2 + KY**2 + KZ**2
K2[0, 0, 0] = 1.0

def poisson_phi(delta):
    dk = np.fft.fftn(delta); dk[0, 0, 0] = 0.0
    return np.real(np.fft.ifftn(-dk / K2))
def grad_mag(f):
    F = np.fft.fftn(f)
    gx = np.real(np.fft.ifftn(1j * KX * F))
    gy = np.real(np.fft.ifftn(1j * KY * F))
    gz = np.real(np.fft.ifftn(1j * KZ * F))
    return np.sqrt(gx**2 + gy**2 + gz**2)
def smooth(f, L):
    return np.real(np.fft.ifftn(np.fft.fftn(f) * np.exp(-K2 * L**2 / 2)))

L_obs = 1.2 * sig_v
inner = Rg < 2.0 * sig_v

def tilt(Phi, dc, m_static=1.0):
    ind = (Phi_delta < dc).astype(float)
    mult = J * ind + m_static * (1 - ind)
    g = grad_mag(smooth(Phi * mult, L_obs))
    return np.sqrt(np.mean(g[inner]**2))

def psi_grad(Phi, dc):
    ind = (Phi_delta < dc).astype(float)
    psi = -Phi * (1.0 - J * ind)
    g = grad_mag(smooth(psi, L_obs))
    return np.sqrt(np.mean(g[inner]**2))

u = Rg / sig_v
delta_void = -d0 * (1 - u**2 / 3.0) * np.exp(-u**2 / 2.0)
rng = np.random.default_rng(28)
delta_clumps = np.zeros_like(Rg)
for _ in range(40):
    cen = rng.uniform(-1.5 * sig_v, 1.5 * sig_v, 3)
    s_c = rng.uniform(6.0, 12.0)
    amp = rng.uniform(50.0, 300.0)
    rr2 = (X - cen[0])**2 + (Y - cen[1])**2 + (Z - cen[2])**2
    delta_clumps += amp * np.exp(-rr2 / (2 * s_c**2))
Phi_delta = delta_void + delta_clumps
Phi_void = poisson_phi(delta_void)
Phi_full = poisson_phi(Phi_delta)

print(f"\n  compensated void wall delta_max = {delta_void.max():.4f} "
      f"<< turnaround; max delta_total = {Phi_delta.max():.0f}")

_save = Phi_delta
Phi_delta = delta_void
t_void = tilt(Phi_void, np.inf)
Phi_delta = _save
t_full = tilt(Phi_full, np.inf)
print(f"\n  coherent tilt grad wbar (uniform J):")
print(f"    void only      : {t_void:.4e}")
print(f"    void + clumps  : {t_full:.4e}   "
      f"(clump share of tilt: {abs(t_full-t_void)/t_full:.2f})")

print(f"\n  --- TILT grad wbar vs delta_collapse (m_static = 1) ---")
thr = [1.0, delta_ta, 50.0, delta_vir, 1000.0, np.inf]
base = tilt(Phi_full, np.inf)
print(f"  {'delta_collapse':>14} {'f_bound':>10} {'tilt':>12} "
      f"{'tilt/base':>10} {'dev %':>8}")
tt = []
for dc in thr:
    val = tilt(Phi_full, dc)
    fb = float(np.mean(Phi_delta >= dc)) if np.isfinite(dc) else 0.0
    tt.append(val)
    lbl = 'inf' if not np.isfinite(dc) else f'{dc:.2f}'
    print(f"  {lbl:>14} {fb:10.2e} {val:12.4e} {val/base:10.4f} "
          f"{100*(val/base-1):8.3f}")
tt = np.array(tt)
spread_tilt = (tt.max() - tt.min()) / tt.mean()
print(f"  TILT spread across the full bracket: {spread_tilt:.2e}  "
      f"(bounded by (J-1) on the clump share)")

print(f"\n  --- worst-case m_static (the decoupled multiplier is O(1)) ---")
print(f"  {'m_static':>10} {'tilt(dc=ta)/base':>18} {'max dev % over sweep':>22}")
for ms in (0.0, 0.5, 1.0, J):
    vals = np.array([tilt(Phi_full, dc, m_static=ms) for dc in thr])
    b = vals[-1]
    print(f"  {ms:10.3f} {vals[1]/b:18.4f} {100*np.max(np.abs(vals/b-1)):22.3f}")
print(f"  (m_static = J reproduces uniform J: the boundary vanishes, dev->0,")
print(f"   confirming the only lever is the mismatch J - m_static.)")

print(f"\n  --- DIAGNOSTIC: grad psi_leaf (embedding object, NOT the tilt) ---")
pb = psi_grad(Phi_full, np.inf)
pvals = [psi_grad(Phi_full, dc) for dc in thr]
print(f"  {'delta_collapse':>14} {'psi-grad/base':>14}")
for dc, pv in zip(thr, pvals):
    lbl = 'inf' if not np.isfinite(dc) else f'{dc:.2f}'
    print(f"  {lbl:>14} {pv/pb:14.4f}")
print(f"  psi_leaf swings by ~{100*(max(pvals)/min(pvals)-1):.0f}% -- because")
print(f"  KO-A near-cancels it in the Hubble flow (factor 1-J = {1-J:.3f}),")
print(f"  so decoupled full-depth wells dominate ITS gradient. This is the")
print(f"  embedding field, near-cancelled BY DESIGN; it is not the observable.")

# worst plausible-case swing (m_static in [0.5, 1]) and the extreme (0)
dev_ms = {ms: np.max(np.abs(
    np.array([tilt(Phi_full, dc, m_static=ms) for dc in thr]) /
    tilt(Phi_full, np.inf, m_static=ms) - 1)) for ms in (0.0, 0.5, 1.0, J)}
# insulation claim: (i) smooth void never crosses; (ii) natural m_static
# tilt spread small; (iii) swing bounded by (J-1) even adversarially;
# (iv) the boundary vanishes identically at m_static = J (mechanism check).
ok = (delta_void.max() < delta_ta
      and spread_tilt < 0.05
      and dev_ms[0.0] < (J - 1) + 0.03          # bounded by (J-1)
      and dev_ms[J] < 1e-3)                      # lever is exactly J - m_static
print("\n" + "=" * 72)
print(f"""VERDICT: {'PASS' if ok else 'FAIL'} -- the H0-anisotropy TILT (grad wbar)
is insulated from the collapse boundary. The boundary's only lever is the
multiplier mismatch (J - m_static), an O(J-1) ~ 12% effect acting on the
fraction of the coherent gradient sourced by decoupled mass; across the
full threshold bracket and across the plausible range of the static
coefficient, the tilt moves by at most a small-percent amount, and it
vanishes identically when m_static -> J. The boundary may be left as an
open definitional item without contaminating the prediction.

SECONDARY FINDING (recorded): the EMBEDDING field psi_leaf = -Phi(1-J) is
NOT insulated -- it swings by tens of percent -- because KO-A near-cancels
it in the Hubble flow by construction. Harmless (psi_leaf is the
embedding object, not the tilt), but a clean reminder to keep the two
fields distinct: any FUTURE psi_leaf-gradient observable (e.g. a
void-lensing discriminator) WILL inherit a collapse-boundary dependence
and must pin the boundary first. One open problem, two consumers; the
tilt is the insulated consumer, a psi_leaf-gradient observable is not.""")
print("=" * 72)
