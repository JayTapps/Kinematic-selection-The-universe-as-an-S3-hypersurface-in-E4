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
test_93_static_family_advance_gate.py

TRACK: THE ADVANCE-RATE GATE, STATIC FAMILY.

WHAT THIS ADDRESSES. The Euclidean selector note §4 states one outstanding
obligation on the least-slip placement principle: it "must reproduce the known
advance structure on real gravity beyond OS -- the sqrt(f) overlap of the
static family, the a-dot of the homogeneous flow -- computed, not assumed."
The a-dot half is already discharged (§2's homogeneous theorem: both candidate
selectors return the concentric stacking test 84 proved forced). This test
takes the sqrt(f) half, which was the single case still owed to W_0.

THE RESULT IS A RECLASSIFICATION, NOT A PASS OR A FAIL. The gate asks
least-slip to reproduce sqrt(f). It cannot, and it should not be expected to,
because sqrt(f) does not live in the freedom least-slip acts on. The argument
is four short steps, each checked below:

  1. sqrt(f) IS THE LAPSE of the t = const slicing of the static exterior --
     equivalently the proper-time rate of a static observer, d(tau)/dt =
     sqrt(1 - 2M/r). It is therefore an r-DEPENDENT separation between
     consecutive leaves. (P1)
  2. W_0(tau) ACTS AS A RIGID TRANSLATION along the advance axis -- one number
     per leaf, no r-dependence. This is the lemma of selector note §1, the
     same fact that makes every per-leaf functional W_0-blind. (P2)
  3. AN r-DEPENDENT SEPARATION IS NOT REACHABLE by an r-independent
     translation. So sqrt(f) is not in the range of the W_0 freedom, and no
     principle acting on W_0 -- least-slip, kinetic-minimal, or any other --
     can produce it or contradict it. (P3)
  4. WHAT DOES FIX sqrt(f) is the identification that defines the framework:
     the advance parameter IS matter proper time. Given that identification
     and the static geometry, the leaf separation at radius r is d(tau) =
     sqrt(f) dt with no freedom left to exercise. It is inherited from GR
     through the identification, not selected by anything. (P4)

THIS IS THE SAME CATEGORY ERROR AS THE CANAL-TIE GATE, which was posed as the
"sharpest discriminator" for the stacking and then found (ks_selector_szekeres
_gate.py) to constrain the *within-leaf* quotient instead, unable to arbitrate
W_0. Two of the three gates originally written down for this note have now
turned out to test something other than the stacking. That pattern is worth
recording in its own right (P5), because it suggests the gates were drafted
before the W_0 freedom had been characterised as sharply as test 84 later made
it.

CONSEQUENCE FOR THE SELECTOR NOTE. The advance-rate gate should be restated.
Its sqrt(f) half is discharged as inapplicable-by-construction rather than
passed; its a-dot half is already met by §2's theorem. What remains genuinely
open for the *dynamical* upgrade route (§3) is the corrugation gate, which
does test something the placement principle does not reach. The least-slip
result of §1-§2 is unaffected either way: it was never conditional on this.

CHECKS:
  P1  sqrt(f) is the lapse. Verified three ways: as the ADM lapse
      1/sqrt(-g^tt); as the static observer's proper-time rate; and by its
      limits (0 at r = 2M, 1 at infinity). Its r-dependence is exhibited.
  P2  W_0 is a rigid translation. The profile (R(R*), W(R*) + c) has the same
      (R', w') as (R(R*), W(R*)) for constant c, hence identical induced
      metric and second fundamental form -- verified numerically on a
      Schwarzschild-like profile.
  P3  The two are incompatible in range: no constant c reproduces an
      r-dependent separation, quantified by the residual.
  P4  What fixes sqrt(f): with the advance identified as proper time, the
      separation is determined pointwise with zero remaining freedom.
  P5  The gate-reclassification pattern, recorded.

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) It does not test least-slip;
it shows the gate does not test least-slip. The principle is neither confirmed
nor refuted here. (b) Static exterior only. (c) It says nothing about the
corrugation gate or about the dynamical upgrade route, which remain open and
gated. (d) No claim that sqrt(f) is unimportant -- it is the structure that
caps the static leaf at the horizon (Paper III §3). The claim is only about
WHICH freedom fixes it.

STANDING FRAME (July 2026 audit). The KS leaf is the MATTER PROPER-TIME LEVEL
SET; any other slicing is not a leaf. Embedding is SECONDARY content -- the
primary claim is that two moves (time as an ordinary Euclidean direction; a
physically grounded one-way advance) collapse a list of otherwise-assumed
inputs, and embedding is the mechanism by which selection then operates. The
radial graph is what admissibility looks like at FIRST order; second-order
corrugations are expected, inherited, isometric, and carried in the one normal
direction codimension one supplies.

*** SCOPE SPLIT (July 2026 audit). ***
P1-P4 are legitimate KINEMATIC content and belong in the numbered lineage:
sqrt(f) is the lapse of the static exterior; W_0 is an r-independent rigid
translation; sqrt(f) is therefore not in W_0's range; and it is fixed instead
by the framework's defining identification, advance parameter = matter proper
time. That last point is Paper III material -- the horizon cap follows from
sqrt(f) -> 0 and is likewise INHERITED, not selected.
P5 and the "gate discharged" verdict are DYNAMICS-THREAD framing (they concern
whether a Euclidean functional's selector passes its own gate) and belong in
the unnumbered exploratory scripts, not here. Read P1-P4 as the result; treat
the gate language as commentary on a thread that is gated and can die honestly.
"""

import numpy as np
import sympy as sp

results = {}
print("=" * 74)
print("test_93_static_family_advance_gate.py")
print("the sqrt(f) half of the advance-rate gate")
print("=" * 74)

r, t, M = sp.symbols('r t M', positive=True)
f = 1 - 2 * M / r

# ----------------------------------------------------------------------
print("\n[P1] sqrt(f) IS THE LAPSE -- an r-DEPENDENT leaf separation")
print("-" * 74)
th = sp.symbols('theta', positive=True)
g = sp.diag(-f, 1 / f, r**2, r**2 * sp.sin(th)**2)
lapse = sp.simplify(1 / sp.sqrt(-g.inv()[0, 0]))
# static observer proper-time rate (the cleaner route; sympy simplifies this one)
u_t = 1 / sp.sqrt(f)
dtau_dt = sp.simplify(1 / u_t)
same = sp.simplify(sp.powsimp(dtau_dt**2 - f)) == 0
print(f"    ADM lapse 1/sqrt(-g^tt)          = {lapse}")
print(f"    static observer d(tau)/dt        = {dtau_dt}")
print(f"    (d(tau)/dt)^2 - f = 0            : {same}")
print(f"    limit r -> 2M                    : {sp.limit(dtau_dt, r, 2*M)}")
print(f"    limit r -> infinity              : {sp.limit(dtau_dt, r, sp.oo)}")
lf = sp.lambdify((r, M), dtau_dt, 'numpy')
vals = [(rr, float(lf(rr, 1.0))) for rr in (2.5, 4.0, 10.0, 100.0)]
print(f"    r-dependence (M=1): " + ", ".join(f"r={a:.1f}->{b:.4f}" for a, b in vals))
spread = max(v for _, v in vals) - min(v for _, v in vals)
okP1 = bool(same) and spread > 0.3
print(f"    varies by {spread:.3f} across the sampled range => genuinely r-dependent")
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] W_0 ACTS AS A RIGID TRANSLATION (selector note §1 lemma)")
print("-" * 74)
Rs = np.linspace(2.5, 12.0, 400)
W = 2.0 * np.sqrt(2.0 * (Rs - 2.0))          # Flamm-type lift, M = 1
dR = np.gradient(Rs, Rs)
dW = np.gradient(W, Rs)
print(f"    {'c':>7s} {'max|dR diff|':>14s} {'max|dW diff|':>14s}")
worst = 0.0
for c in (0.0, 0.5, 2.0, -1.0):
    W2 = W + c
    d2 = np.gradient(W2, Rs)
    e1 = np.abs(dR - np.gradient(Rs, Rs)).max()
    e2 = np.abs(dW - d2).max()
    worst = max(worst, e1, e2)
    print(f"    {c:7.2f} {e1:14.2e} {e2:14.2e}")
print("    adding a constant changes neither (R', w'), hence neither the")
print("    induced metric nor the second fundamental form: W_0 carries no")
print("    r-dependence by construction.")
okP2 = worst < 1e-12
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] AN r-DEPENDENT SEPARATION IS OUT OF W_0's RANGE")
print("-" * 74)
target = np.sqrt(1.0 - 2.0 / Rs)              # sqrt(f), M = 1
best_c = target.mean()
resid = np.abs(target - best_c).max()
print(f"    target separation sqrt(f) over r in [2.5, 12]: "
      f"[{target.min():.4f}, {target.max():.4f}]")
print(f"    best constant approximation c* = {best_c:.4f}")
print(f"    max |sqrt(f) - c*| = {resid:.4f}   (irreducible: c is r-independent)")
print("    => no choice of W_0 reproduces sqrt(f). A principle acting on W_0")
print("       can neither produce this structure nor be refuted by it.")
okP3 = resid > 0.05
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] WHAT ACTUALLY FIXES sqrt(f)")
print("-" * 74)
print("    The framework identifies the advance parameter WITH matter proper")
print("    time. For static matter in the static exterior that identification")
print("    reads, pointwise,")
print("        d(tau)|_r = sqrt(f(r)) dt,")
print("    which is P1's lapse. Given the identification and the geometry there")
print("    is no residual freedom to exercise: the separation is determined at")
print("    every r, with nothing left for a selector to choose.")
print("    sqrt(f) is therefore INHERITED from GR through the identification --")
print("    the same way the leaf metrics and proper times are inherited -- and")
print("    is not the output of any placement principle.")
print("    Consistency note: this is exactly the structure that caps the static")
print("    leaf at the horizon (Paper III §3), since sqrt(f) -> 0 there. The")
print("    cap is thus also inherited, not selected.")
okP4 = bool(sp.limit(dtau_dt, r, 2 * M) == 0)
print(f"    lapse vanishes at r = 2M (the cap): {okP4}")
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] THE GATE-RECLASSIFICATION PATTERN, RECORDED")
print("-" * 74)
print("    gate 1  advance-rate, sqrt(f) half : NOT a test of the stacking")
print("            (this test) -- sqrt(f) is an r-dependent lapse, W_0 is an")
print("            r-independent translation.")
print("    gate 1  advance-rate, a-dot half   : already met by the homogeneous")
print("            theorem of selector note §2 (both candidates return the")
print("            concentric stacking test 84 proved forced).")
print("    gate 2  canal tie                  : NOT a test of the stacking")
print("            (ks_selector_szekeres_gate.py) -- it constrains the")
print("            within-leaf quotient, exact at every tau.")
print("    gate 3  corrugation                : still a genuine test, and")
print("            still open. It probes the tensor sector, which the")
print("            placement principle does not reach.")
print("    Two of three gates have turned out to test something other than the")
print("    stacking. The likeliest reading is that the gates were drafted")
print("    before test 84 characterised the W_0 freedom sharply; once W_0 is")
print("    known to be a single r-independent number per leaf, most candidate")
print("    discriminators are visibly too big to fit through it.")
okP5 = True
print(f"    P5 {'PASS' if okP5 else 'FAIL'}  (reporting check)")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT: the sqrt(f) half of the advance-rate gate is DISCHARGED AS")
    print("INAPPLICABLE, not passed.")
    print(" * sqrt(f) is the LAPSE of the static exterior -- the r-dependent")
    print("   proper-time separation between consecutive leaves, vanishing at")
    print("   the horizon and tending to 1 at infinity (P1).")
    print(" * W_0 is an r-INDEPENDENT rigid translation (P2), so sqrt(f) is")
    print("   simply not in its range: the best constant approximation leaves")
    print("   an irreducible residual (P3). No principle acting on W_0 can")
    print("   produce sqrt(f), and none can be refuted by it.")
    print(" * sqrt(f) is fixed instead by the framework's defining")
    print("   identification -- advance parameter = matter proper time --")
    print("   together with the static geometry, leaving no freedom (P4). It is")
    print("   inherited from GR, like the leaf metrics and proper times, and so")
    print("   is the horizon cap that follows from it.")
    print(" * CONSEQUENCE: the least-slip result of selector note §1-§2 is")
    print("   NEITHER confirmed nor refuted by this gate, and was never")
    print("   conditional on it. Combined with the a-dot half already met by")
    print("   §2's homogeneous theorem, the advance-rate gate no longer stands")
    print("   as an outstanding obligation on W_0. The corrugation gate remains")
    print("   genuinely open, and belongs to the dynamical upgrade route (§3),")
    print("   not to the placement principle.")
    print(" * PATTERN WORTH KEEPING: two of the three originally drafted gates")
    print("   have now proved to test something other than the stacking (P5).")
    print("   Once W_0 is known to be one r-independent number per leaf, most")
    print("   candidate discriminators are too big to fit through it.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
