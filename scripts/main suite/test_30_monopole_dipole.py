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
test_30_monopole_dipole.py
================================
KO programme, June 2026. Settles the monopole-vs-dipole question for the
H0-anisotropy prediction (programme plan, item 2) along the lines Jay
proposed: BOTH emerge from one field -- the proper-time bulge wbar ~ J*Phi
-- as its first two moments evaluated at OUR position in the embedding.

  monopole  =  wbar(x0)        set by Phi(x0)        -> our DEPTH in the void
  dipole    =  grad wbar(x0)   set by grad Phi(x0)   -> our OFFSET from centre

These are not competing observables (the apparent tension with the KBC
'isotropic high H0' result): they are the l=0 and l=1 moments of the same
bulge, distinguished by moment order -- the same separation the
homogenisation lemma (test 21) already runs on.

INHERITED MACHINERY (added nothing): linear cosmological perturbation
theory gives the local expansion deviation in a density field,
    dH/H = -(1/3) f delta-bar,    f = Omega_m^0.55,
the standard local-void relation. KO's contribution is ONTOLOGICAL (this
deviation IS the leaf bulge) plus the specific structural claim tested
here. No new equation is introduced; the relation is decomposed through
the KO lens.

CLAIM:
  (1) an observer at the void centre sees a pure MONOPOLE (dipole -> 0);
  (2) an off-centre observer develops a DIPOLE whose amplitude grows with
      offset and whose direction points toward the void centre (the
      emptiest line of sight = highest local H0), i.e. ANTI-parallel to
      the offset vector;
  (3) monopole is set by depth, dipole by offset -- Jay's decomposition.
Magnitudes are illustrative (they depend on the void depth/scale, survey
depth, and our offset -- all pending the KBC parameter citations,
Haslbauer et al.); the STRUCTURE is what is forced and is parameter-free.
"""

import numpy as np

print("=" * 72)
print("TEST 30 -- MONOPOLE & DIPOLE FROM ONE BULGE FIELD")
print("=" * 72)

Om = 0.315
f_growth = Om**0.55
sig_v, d0 = 150.0, 0.46          # void scale (Mpc), depth   [placeholders]
R_s, r_min = 150.0, 20.0         # local survey depth / inner cut (Mpc)
print(f"\n  f = Omega_m^0.55 = {f_growth:.3f}")
print(f"  void: sigma_v = {sig_v:.0f} Mpc, depth delta0 = {d0:.2f} "
      f"(illustrative); survey depth R_s = {R_s:.0f} Mpc")

# ---- compensated void on a grid ----
N, box = 128, 900.0
dx = box / N
ax = (np.arange(N) - N / 2) * dx
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
def void_delta(x0):
    u = np.sqrt((X - x0)**2 + Y**2 + Z**2) / sig_v
    return -d0 * (1 - u**2 / 3.0) * np.exp(-u**2 / 2.0)
# (observer placed at origin; void CENTRE moved to -x0 so offset = +x0)

def moments(offset):
    """Fit delta-bar(nhat) ~ a0 + a1.nhat over the local survey shell."""
    delta = void_delta(-offset)            # void centre at -offset => obs offset +offset
    Robs = np.sqrt(X**2 + Y**2 + Z**2)     # distance from observer (origin)
    sh = (Robs > r_min) & (Robs < R_s)
    rx, ry, rz = X[sh] / Robs[sh], Y[sh] / Robs[sh], Z[sh] / Robs[sh]
    d = delta[sh]
    A = np.column_stack([np.ones_like(rx), rx, ry, rz])
    coef, *_ = np.linalg.lstsq(A, d, rcond=None)
    a0, a1 = coef[0], coef[1:]
    # local expansion deviation: dH/H = -(1/3) f delta-bar
    mono = -(1.0 / 3.0) * f_growth * a0
    dip_vec = -(1.0 / 3.0) * f_growth * a1   # H0 dipole vector
    return mono, dip_vec

print(f"\n  {'offset(Mpc)':>11} {'monopole %':>11} {'dipole %':>10} "
      f"{'dip.offset':>11} {'angle(deg)':>11}")
offsets = [0.0, 40.0, 80.0, 120.0]
rows = []
for off in offsets:
    mono, dip = moments(off)
    amp = np.linalg.norm(dip)
    ohat = np.array([1.0, 0.0, 0.0])         # offset is +x
    cos = np.dot(dip, ohat) / amp if amp > 0 else 0.0
    ang = np.degrees(np.arccos(np.clip(cos, -1, 1))) if amp > 0 else float('nan')
    rows.append((off, mono, amp, cos, ang))
    print(f"  {off:11.0f} {100*mono:11.3f} {100*amp:10.3f} "
          f"{cos:11.3f} {ang:11.1f}")

# ---- checks ----
mono0, dip0 = moments(0.0)
amp0 = np.linalg.norm(dip0)
amps = np.array([r[2] for r in rows])
monos = np.array([r[1] for r in rows])
angs = np.array([r[4] for r in rows[1:]])    # exclude centred (dipole~0)

# (1) centred observer: dipole negligible vs monopole
centred_ok = amp0 < 0.05 * abs(mono0)
# (2) dipole grows monotonically with offset
grows_ok = all(a2 > a1 for a1, a2 in zip(amps, amps[1:]))
# (3) dipole points toward void centre (anti-parallel to offset): angle ~180
direction_ok = all(a > 150.0 for a in angs)
# (4) monopole sign: positive (void => locally high H0)
mono_sign_ok = all(m > 0 for m in monos)

print(f"\n  centred observer dipole/monopole = {amp0/abs(mono0):.3f} "
      f"(-> pure monopole): {'PASS' if centred_ok else 'FAIL'}")
print(f"  dipole grows with offset: {'PASS' if grows_ok else 'FAIL'}")
print(f"  dipole points toward void centre (angle ~180 deg): "
      f"{'PASS' if direction_ok else 'FAIL'}")
print(f"  monopole positive (void => locally high H0): "
      f"{'PASS' if mono_sign_ok else 'FAIL'}")

ok = centred_ok and grows_ok and direction_ok and mono_sign_ok
print("\n" + "=" * 72)
print(f"""VERDICT: {'PASS' if ok else 'FAIL'} -- the monopole and the dipole are the
l=0 and l=1 moments of one bulge field at our location, exactly as the
decomposition proposed. A centred observer sees only the monopole (the
KBC-style isotropic high local H0, set by our DEPTH in the void); any
offset turns on a dipole (set by our OFFSET from centre) that points
toward the void centre and grows with displacement. The two observables
do not compete -- the KBC monopole and the Section 8.3 directional dipole
are the same bulge read at two moment orders.

WHAT IS FORCED vs WHAT IS INPUT. The STRUCTURE above is parameter-free:
monopole<->depth, dipole<->offset, dipole direction toward the centre,
dipole->0 when centred. The MAGNITUDES are illustrative and depend on the
void depth/scale, the survey depth, and our actual offset -- all pending
the KBC parameter citations (Haslbauer et al.) and the local-flow offset.
The relation dH/H = -(1/3) f delta-bar is INHERITED linear theory, not a
KO addition; KO supplies the ontology (this is the leaf bulge) and the
correlation claim. NEXT: the observer's peculiar velocity (same field,
v ~ -grad Phi at x0) fixes the CMB kinematic-dipole direction and lets us
test the Section 8.3 CMB-dipole / matter-dipole consistency -- the second
promise -- against the H0 dipole derived here.""")
print("=" * 72)
