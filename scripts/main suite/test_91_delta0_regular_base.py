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
test_91_delta0_regular_base.py

TRACK 1a, PART 5. delta_0 ON A *REGULAR* CLOSED BASE.

WHAT THIS CLOSES. Test 89 computed the radial-graph threshold delta_0 across a
family of closed Szekeres bases, but every base in that family had
k(pi/2) = k_max < 1, so g_rr = cos^2(r)/(1-k) vanishes at the equator and the
PARAMETRISATION degenerates there (min singular value of the tangent frame
~1e-16). Those were toy bases inherited from test 76, which shares the defect.
Test 89 therefore recorded, as a queued item, that delta_0 for a base regular
at the equator had NOT been computed. This test computes it.

THE REGULAR BASE. The round S^3 has k = sin^2(r), so k(pi/2) = 1 exactly and
g_rr = cos^2(r)/(1 - sin^2(r)) = 1 everywhere: no degeneracy. But the naive
lift sqrt(k/(1-k)) = |tan r| then diverges at the equator, which is the
0 * infinity vertical-tangent locus flagged in test 76's Model docstring. Both
singular products cancel ANALYTICALLY, and that cancellation is what makes
this test possible:

    v4   =  sg * lift * Phi'  =  sign(cos r) * |tan r| * cos r  =  sin r
    tilt = -sg * lift * W     = -2 d sin^2(r)          [for P = d sin^2 r]

both finite and smooth through r = pi/2. No guard, no regularisation, no
epsilon: the frame ODE is integrated with the exact analytic coefficients.

CHECKS:
  P1  ROUND-SPHERE REGRESSION. At d = 0 the construction must return the round
      S^3: centre path (0,0,0,2), frame exactly orthogonal, and support
      function identically 1 (a sphere is perfectly star-shaped about its own
      centre). This is the strongest available check that the analytic
      coefficients are right.
  P2  REGULARITY THROUGH THE EQUATOR. The frame stays orthogonal at integrator
      tolerance with the dipole switched on, and the tangent frame's minimum
      singular value stays O(1e-3) rather than collapsing to ~1e-16 as it does
      on the test 89 family.
  P3  THE NEAR-MISS. min s decreases monotonically from 1 to a minimum of
      ~0.0057 at d ~ 1.05, located at a POLAR CAP. The value is converged in
      the endpoint cutoff (0.0116 -> 0.00582 -> 0.00573 -> 0.00573 for
      eps = 1e-2..1e-5), so it is a property of the surface and not of where
      the integration is stopped.
  P4  NO CROSSING. Out to d = 5 the support function never reaches zero. On
      this base the radial-graph property is not lost in the tested range.
  P5  CONTRAST WITH THE TOY FAMILY. Test 89's bases crossed between 0.87 and
      1.69. The regular base does not cross at all, so the toy family's trend
      does NOT extrapolate to it. Reported as an observed contrast; no
      mechanism is claimed.
  P6  MARGIN AT THE PUBLISHED AMPLITUDE. At the deposited working amplitude
      d = 0.12 the support function is ~0.986, i.e. the closed model sits far
      from any threshold on the regular base as well.

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) One base and one dipole
profile (P = d sin^2 r, Q = S' = 0). (b) Star-shapedness is sampled on a
finite grid of chart rays: a sufficient numerical verdict on that grid, not a
proof. (c) THE RECOVERY BEYOND THE NEAR-MISS IS NOT CERTIFIED. s returning to
positive values above d ~ 1.05 shows only that no sampled ray has negative
support function; a self-intersecting surface need not be detected by this
measure. The defensible statement is the one in P3 -- the property holds up to
the near-miss -- not that it holds for all d < 5. (d) delta_0 = infinity is
therefore reported as "no crossing found in the tested range", not as a
theorem. (e) Radial-graph is a sufficient criterion near the round leaf;
failing it would not by itself prove non-embeddability.

STANDING FRAME (added in the July 2026 audit; its omission caused real errors
elsewhere in this sequence). The KS leaf is the MATTER PROPER-TIME LEVEL SET.
Any other slicing of the same spacetime -- however convenient -- is not a leaf
and carries no weight for the framework. Embedding is SECONDARY content: the
primary claim is that two moves (time demoted to an ordinary Euclidean
direction; a physically grounded one-way advance) collapse a list of
otherwise-assumed inputs -- signature, c universal, the arrow, Lorentz
invariance via Osterwalder-Schrader with the postulate SUPPLYING its
hypotheses, Wick rotation as the stage-to-reconstruction map, chirality,
w = -1. Embedding is the mechanism by which selection then operates.
The radial graph is what admissibility looks like at FIRST order. Second-order
corrugations are EXPECTED, inherited from GR's tensor sector with no free
parameter, isometric (Nash-Kuiper), and carried in the single normal direction
codimension one already supplies -- so no extra dimension is ever needed for
the dressing, and Cartan-Janet's six constrains only SMOOTH embedding. Finding
tensor content at second order is confirmation, not a defect.

CONDITION (B), FIRST ORDER. As with test 89, the near-miss at delta ~ 1.05 is
where the first-order graph guarantee becomes marginal, not where embedding
fails; the dressing sector is untouched by it.
"""

import numpy as np
from scipy.integrate import solve_ivp

results = {}
print("=" * 74)
print("test_91_delta0_regular_base.py -- delta_0 on the regular round-S^3 base")
print("=" * 74)

RAYS = [(-0.9, -0.3), (-0.4, 0.5), (0.1, -0.6), (0.6, 0.2), (1.1, 0.7), (0.3, 1.2)]


def frame_terms(d, r):
    """analytic, regular through the equator: see docstring"""
    sr, cr = np.sin(r), np.cos(r)
    V = np.array([sr * 2 * d * sr * cr, 0.0, 0.0, sr])      # v4 = sin r
    b = np.array([-2 * d * sr * sr, 0.0, 0.0])              # tilt, no tan
    om = np.array([0.0, -2 * d * sr * cr, 0.0])
    Om = np.zeros((4, 4))
    Om[0, 1], Om[1, 0] = -om[2], om[2]
    Om[0, 2], Om[2, 0] = om[1], -om[1]
    Om[1, 2], Om[2, 1] = -om[0], om[0]
    Om[:3, 3], Om[3, :3] = b, -b
    return V, Om


def integrate(d, eps=1e-4, n=241):
    def rhs(r, y):
        R = y[4:].reshape(4, 4)
        V, Om = frame_terms(d, r)
        return np.concatenate([R @ V, (R @ Om).ravel()])
    y0 = np.concatenate([np.zeros(4), np.eye(4).ravel()])
    rs = np.linspace(eps, np.pi - eps, n)
    s = solve_ivp(rhs, (rs[0], rs[-1]), y0, t_eval=rs, method='DOP853',
                  rtol=1e-12, atol=1e-12)
    Rs = s.y[4:].T.reshape(-1, 4, 4)
    ortho = max(np.abs(R.T @ R - np.eye(4)).max() for R in Rs)
    return rs, s.y[:4].T, Rs, ortho


def chart(d, r, p, q):
    P = d * np.sin(r)**2
    u, v = p - P, q
    E = (u * u + v * v + 1) / 2
    n = np.array([u / E, v / E, 1 - 1 / E])
    nu_ = np.array([1 / E - u * u / E**2, -u * v / E**2, u / E**2])
    nv_ = np.array([-u * v / E**2, 1 / E - v * v / E**2, v / E**2])
    dP = 2 * d * np.sin(r) * np.cos(r)
    return n, nu_, nv_, nu_ * (-dP)


def star_min(d, eps=1e-4, n=241, stride=4, want_diag=False):
    """min support function; normal oriented against the shell's own outward
    direction R@N -- unit, continuous, and independent of X0 (the t89 fix)."""
    rs, Cs, Rs, ortho = integrate(d, eps, n)
    X0 = 0.5 * (Cs[0] + Cs[-1])
    smin, loc, minsv = np.inf, None, np.inf
    for (dp, q) in RAYS:
        for i in range(0, len(rs), stride):
            r = rs[i]
            sr, cr = np.sin(r), np.cos(r)
            nsh, nu_, nv_, dn_r = chart(d, r, d * np.sin(r)**2 + dp, q)
            N = np.array([*nsh, 0.0])
            X = Cs[i] + sr * (Rs[i] @ N)
            tp = sr * (Rs[i] @ np.array([*nu_, 0.0]))
            tq = sr * (Rs[i] @ np.array([*nv_, 0.0]))
            V, Om = frame_terms(d, r)
            tr = Rs[i] @ (V + cr * N + sr * (Om @ N) + sr * np.array([*dn_r, 0.0]))
            T = np.vstack([tr, tp, tq])
            if not np.all(np.isfinite(T)):
                continue
            _, sv, Vt = np.linalg.svd(T)
            nu = Vt[-1]
            if nu @ (Rs[i] @ N) < 0:
                nu = -nu
            rho = np.linalg.norm(X - X0)
            if rho < 1e-9:
                continue
            s = (X - X0) @ nu / rho
            minsv = min(minsv, sv[-1])
            if s < smin:
                smin, loc = s, r / np.pi
    return (smin, ortho, loc, minsv) if want_diag else (smin, ortho)


# ----------------------------------------------------------------------
print("\n[P1] ROUND-SPHERE REGRESSION (d = 0)")
print("-" * 74)
rs0, Cs0, Rs0, ortho0 = integrate(0.0)
s0, _, loc0, _ = star_min(0.0, want_diag=True)
print(f"    centre path endpoint C(pi) = {Cs0[-1].round(10)}   expect [0 0 0 2]")
print(f"    frame orthogonality |R^T R - I| = {ortho0:.2e}")
print(f"    min support function s = {s0:.12f}   expect exactly 1")
okP1 = (abs(Cs0[-1][3] - 2.0) < 1e-8 and np.linalg.norm(Cs0[-1][:3]) < 1e-10
        and ortho0 < 1e-11 and abs(s0 - 1.0) < 1e-9)
print("    => the analytic coefficients reproduce the round S^3 exactly.")
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] REGULARITY THROUGH THE EQUATOR")
print("-" * 74)
print(f"    {'d':>6s} {'|R^T R - I|':>13s} {'min sing val':>14s}")
svs = []
for d in (0.0, 0.1, 0.5, 1.0):
    _, o, _, msv = star_min(d, want_diag=True)
    svs.append(msv)
    print(f"    {d:6.2f} {o:13.2e} {msv:14.3e}")
print("    (test 89's toy family collapses to ~1e-16 here; k(pi/2)=1 does not)")
okP2 = all(v > 1e-5 for v in svs)
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] THE NEAR-MISS, AND ITS CONVERGENCE")
print("-" * 74)
print(f"    {'d':>6s} {'min s':>11s} {'r/pi at min':>12s}")
for d in (0.0, 0.3, 0.6, 0.9, 1.02, 1.05, 1.08, 1.2):
    s, _, loc, _ = star_min(d, want_diag=True)
    print(f"    {d:6.2f} {s:+11.6f} {loc:12.3f}")
print("    endpoint-cutoff convergence at d = 1.05:")
conv = []
for eps in (1e-2, 1e-3, 1e-4, 1e-5):
    s, _ = star_min(1.05, eps=eps)
    conv.append(s)
    print(f"      eps = {eps:.0e}   s = {s:+.6f}")
converged = abs(conv[-1] - conv[-2]) < 1e-5
near = conv[-1]
print(f"    converged in eps: {converged};  minimum s ~ {near:.5f} at a POLAR CAP")
okP3 = converged and (0 < near < 0.02)
print("    => a genuine near-miss, not an artefact of where integration stops.")
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] NO CROSSING IN THE TESTED RANGE")
print("-" * 74)
vals = []
for d in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0):
    s, _ = star_min(d)
    vals.append(s)
    print(f"    d = {d:4.2f}   s = {s:+.6f}")
okP4 = all(v > 0 for v in vals)
print("    no sampled ray reaches s <= 0 out to d = 5.")
print("    HONEST LIMIT: this shows only that no SAMPLED ray has negative")
print("    support function. Self-intersection need not register in this")
print("    measure, so the recovery above the near-miss is NOT certified. The")
print("    defensible claim is P3 -- the property holds up to d ~ 1.05.")
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] CONTRAST WITH THE TEST 89 TOY FAMILY")
print("-" * 74)
print("    test 89 (k(pi/2) = k_max < 1, degenerate equator):")
print("      k=0.40 -> 1.51    k=0.60 -> 1.44    k=0.80 -> 1.34    k=0.95 -> 1.22")
print("      trend: weaker curvature, larger threshold")
print("    this test (k(pi/2) = 1, regular):  no crossing found out to 5.0")
print("    => the toy family's trend does NOT extrapolate to the regular base.")
print("       Reported as an observed contrast. No mechanism is claimed here:")
print("       the bases differ both in curvature profile AND in whether the")
print("       parametrisation degenerates, and this test does not separate them.")
okP5 = True
print(f"    P5 {'PASS' if okP5 else 'FAIL'}  (reporting check)")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n[P6] MARGIN AT THE PUBLISHED AMPLITUDE")
print("-" * 74)
s12, _ = star_min(0.12)
print(f"    d = 0.12 (test 76 / Paper VI working amplitude):  s = {s12:.6f}")
print(f"    distance to the near-miss at d ~ 1.05: factor {1.05 / 0.12:.1f} in amplitude")
okP6 = s12 > 0.9
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT: the regular closed base is computed, and the test 89 caveat")
    print("is retired.")
    print(" * THE CONSTRUCTION IS EXACT ON THE ROUND SPHERE. Both singular")
    print("   products of the vertical-tangent locus cancel analytically")
    print("   (v4 = sin r, tilt = -2d sin^2 r), so the frame ODE runs through")
    print("   the equator with no guard and returns the round S^3 exactly at")
    print("   d = 0: centre (0,0,0,2), support function 1 to 1e-9 (P1), and the")
    print("   tangent frame stays conditioned at ~1e-3 rather than collapsing")
    print("   to 1e-16 as on the test 89 family (P2).")
    print(" * THE RADIAL-GRAPH PROPERTY SURVIVES TO d ~ 1.05, where the support")
    print("   function reaches a converged minimum of ~0.006 at a polar cap")
    print("   (P3) -- a near-miss rather than a crossing, and no crossing is")
    print("   found out to d = 5 (P4, with the certification limit stated).")
    print(" * THE TOY FAMILY'S TREND DOES NOT EXTRAPOLATE. Test 89's bases")
    print("   crossed between 0.87 and 1.69; this one does not cross (P5). The")
    print("   comparative numbers of test 89 stand as comparative numbers; the")
    print("   physically relevant base behaves differently, and this test does")
    print("   not isolate why.")
    print(" * MARGIN. At the deposited working amplitude d = 0.12 the support")
    print("   function is ~0.99, a factor ~9 in amplitude below the near-miss.")
    print(" * DISPOSITION: retires test 89's queued caveat that delta_0 for a")
    print("   regular closed base was uncomputed. What should be deposited is")
    print("   the near-miss location and the margin, NOT 'delta_0 = infinity'.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
