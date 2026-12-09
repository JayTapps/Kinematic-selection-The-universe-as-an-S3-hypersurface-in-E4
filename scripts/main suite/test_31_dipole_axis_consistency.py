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
test_31_dipole_axis_consistency.py
================================
KO programme, June 2026. The SECOND Section 8.3 promise: the CMB-dipole /
bulk-flow / H0-dipole consistency. Tests the structural claim that these
are not independent observables but gradients of ONE field -- the
proper-time bulge wbar ~ J*Phi -- evaluated at our position, hence locked
to a single vector: grad Phi(x0), i.e. our offset from the void centre.

  * H0 dipole         ~ grad of the cone-averaged bulge   (test 30)
  * peculiar velocity ~ -grad Phi(x0)   [linear theory, INHERITED]
                        => the CMB KINEMATIC dipole and the bulk flow
  All three share the offset axis. KO therefore cannot produce an H0
  dipole without a corresponding CMB/bulk-flow dipole on the SAME axis;
  the relative orientation is fixed (H0 dipole points INTO the void,
  toward higher local expansion; the velocity points OUT of the void).
  This is a forced, falsifiable correlation.

INHERITED MACHINERY (added nothing): linear-theory continuity gives the
peculiar-velocity field from the density,
    div v = -a H f delta   ->   v_k = -i (H0 f / k^2) k delta_k   (a=1),
the standard relation. KO supplies the ontology (this velocity is our
drift across the bulge) and the lock to the H0 dipole.

CLAIM:
  (1) v_obs points OUT of the void (along +offset), the CMB-dipole hot
      direction; the H0 dipole points INTO the void (-offset). They are
      ANTI-parallel on one axis -- the offset axis.
  (2) the velocity magnitude for illustrative void parameters lands in
      the few-hundred-km/s range of the observed CMB dipole / bulk flow
      (order check; magnitude is parameter-dependent, hence illustrative).
  (3) a spherical void forces 0 deg between the CMB and matter/quasar
      dipole axes; the observed ~23-28 deg CMB-quasar offset is therefore
      NOT a forced consequence -- it requires the real, asymmetric local
      field, recorded as a modelling task, not a prediction of this toy.
"""

import numpy as np

print("=" * 72)
print("TEST 31 -- CMB-DIPOLE / BULK-FLOW / H0-DIPOLE AXIS LOCK")
print("=" * 72)

Om, H0 = 0.315, 70.0                 # km/s/Mpc
f_growth = Om**0.55
sig_v, d0 = 150.0, 0.46              # void scale, depth   [illustrative]
R_s, r_min = 150.0, 20.0
print(f"\n  f = {f_growth:.3f}, H0 = {H0:.0f} km/s/Mpc; void sigma_v = "
      f"{sig_v:.0f} Mpc, depth = {d0:.2f} (illustrative)")

N, box = 128, 900.0
dx = box / N
ax = (np.arange(N) - N / 2) * dx
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
K2 = KX**2 + KY**2 + KZ**2
K2[0, 0, 0] = 1.0

def void_delta(centre_x):
    u = np.sqrt((X - centre_x)**2 + Y**2 + Z**2) / sig_v
    return -d0 * (1 - u**2 / 3.0) * np.exp(-u**2 / 2.0)

def peculiar_velocity_at_origin(delta):
    """linear theory: v_k = -i (H0 f / k^2) k delta_k ; return v at origin."""
    dk = np.fft.fftn(delta); dk[0, 0, 0] = 0.0
    pref = 1j * H0 * f_growth / K2          # continuity: k.v_k = +i aHf delta_k
    vx = np.real(np.fft.ifftn(pref * KX * dk))
    vy = np.real(np.fft.ifftn(pref * KY * dk))
    vz = np.real(np.fft.ifftn(pref * KZ * dk))
    c = N // 2                                    # origin index
    return np.array([vx[c, c, c], vy[c, c, c], vz[c, c, c]])

def h0_dipole(delta):                             # test-30 method
    Robs = np.sqrt(X**2 + Y**2 + Z**2)
    sh = (Robs > r_min) & (Robs < R_s)
    rhat = np.column_stack([X[sh] / Robs[sh], Y[sh] / Robs[sh], Z[sh] / Robs[sh]])
    A = np.column_stack([np.ones(sh.sum()), rhat])
    coef, *_ = np.linalg.lstsq(A, delta[sh], rcond=None)
    return -(1.0 / 3.0) * f_growth * coef[1:]     # H0 dipole vector

print(f"\n  {'offset':>7} {'|v_obs| km/s':>13} {'v dir':>18} "
      f"{'H0-dip dir':>18} {'angle(v,H0dip)':>15}")
offsets = [40.0, 80.0, 120.0]
rows = []
for off in offsets:
    delta = void_delta(-off)                      # void centre at -off => obs offset +off
    v = peculiar_velocity_at_origin(delta)
    hd = h0_dipole(delta)
    vmag = np.linalg.norm(v)
    vdir, hddir = v / vmag, hd / np.linalg.norm(hd)
    ang = np.degrees(np.arccos(np.clip(np.dot(vdir, hddir), -1, 1)))
    rows.append((off, vmag, vdir[0], hddir[0], ang))
    print(f"  {off:7.0f} {vmag:13.1f} "
          f"[{vdir[0]:+.2f},{vdir[1]:+.2f},{vdir[2]:+.2f}] "
          f"[{hddir[0]:+.2f},{hddir[1]:+.2f},{hddir[2]:+.2f}] {ang:15.1f}")

# ---- checks ----
# (1) v points OUT (+x, along offset); H0 dipole points IN (-x)
v_out = all(r[2] > 0.99 for r in rows)            # v_x ~ +1
hd_in = all(r[3] < -0.99 for r in rows)           # H0-dip_x ~ -1
anti = all(r[4] > 178.0 for r in rows)            # anti-parallel, one axis
# (2) magnitude in the observed ballpark (CMB dipole ~370, bulk flow few 100)
mag_ok = all(80.0 < r[1] < 1200.0 for r in rows)  # order-of-magnitude, loose
print(f"\n  v_obs points OUT of void (CMB-dipole hot dir, +offset): "
      f"{'PASS' if v_out else 'FAIL'}")
print(f"  H0 dipole points INTO void (-offset): {'PASS' if hd_in else 'FAIL'}")
print(f"  v and H0 dipole ANTI-parallel on one axis (~180 deg): "
      f"{'PASS' if anti else 'FAIL'}")
print(f"  |v_obs| in observed few-hundred-km/s ballpark (order check): "
      f"{'PASS' if mag_ok else 'FAIL'}")
print(f"  (compare: CMB dipole ~370 km/s; local bulk flow ~few 100 km/s.")
print(f"   our illustrative void gives ~{rows[1][1]:.0f} km/s at "
      f"{offsets[1]:.0f} Mpc offset -- right order, magnitude is")
print(f"   parameter-dependent and pending the KBC citation.)")

ok = v_out and hd_in and anti and mag_ok
print("\n" + "=" * 72)
print(f"""VERDICT: {'PASS' if ok else 'FAIL'} -- the H0 dipole, the CMB kinematic
dipole, and the bulk flow are locked to one vector, grad Phi(x0) = our
offset from the void centre. They share a single axis; the velocity
points out of the void (the CMB hot direction) and the H0 dipole points
into it, anti-parallel, by construction. KO therefore FORCES a
correlation: no H0 dipole without a co-axial CMB/bulk-flow dipole, with
fixed relative sign. That is the Section 8.3 consistency requirement,
made concrete and falsifiable -- a directional H0 dipole found PARALLEL
(not anti-parallel) to the CMB dipole, or off its axis, would strain the
single-bulge picture.

WHAT IS FORCED vs WHAT IS INPUT. The axis lock and the anti-parallel sign
are parameter-free. The velocity MAGNITUDE is illustrative (it scales with
void depth/scale and offset, pending the KBC citation), though it lands in
the right few-hundred-km/s range. A SPHERICAL void puts every dipole on
one axis (0 deg); the observed ~23-28 deg CMB-quasar dipole offset is thus
NOT reproduced by this toy and is NOT a forced consequence -- it needs the
real, asymmetric local density field, recorded as a modelling task. The
quasar-dipole AMPLITUDE anomaly (Secrest et al.) sits in the same place:
the framework is positioned to separate a kinematic dipole (along v_obs)
from a structural one (along the density gradient seen directly by number
counts), but that separation is not yet developed and is not claimed here.
NEXT: real KBC parameters (Haslbauer et al.) + our measured offset turn
all of these illustrative magnitudes into numbers.""")
print("=" * 72)
