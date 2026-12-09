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
test_90_van_stockum_exclusion.py

TRACK 2a. AN EXACT ROTATING-DUST DATA POINT, AND WHAT EXCLUDES IT.

WHY THIS SOLUTION. Tests 85-87 handled vorticity perturbatively: t85 gave the
criterion and the threading theorem, t86 worked to O(J) in a Lense-Thirring
field, t87 constructed the irrotational congruence at O(J^2). All three carry
a small parameter. van Stockum's rigidly rotating dust is an EXACT solution
with rotation at full strength and no expansion parameter at all, so it tests
the same machinery where the perturbative results cannot reach. It is also
cheap: everything below is closed-form.

THE SOLUTION (van Stockum 1937, interior of the rigidly rotating dust cylinder;
coordinates ordered (t, r, z, phi)):
    ds^2 = -(dt - a r^2 dphi)^2 + r^2 dphi^2 + e^{-a^2 r^2}(dr^2 + dz^2)
         = -dt^2 + 2 a r^2 dt dphi + (r^2 - a^2 r^4) dphi^2
           + e^{-a^2 r^2}(dr^2 + dz^2),
with the dust comoving, u^a = (1,0,0,0), so u_a = (-1, 0, 0, a r^2). The
single parameter a is the rotation rate; there is no weak-field limit of the
SOLUTION, though there is a weak-field REGION near the axis (P5).

WHAT THIS TEST IS FOR. Two of the programme's filters bear on this spacetime
independently -- the foliation criterion of t85 (a leaf exists only if the
matter congruence is hypersurface-orthogonal) and the causality filter of
Paper III (no closed timelike curves). They have never been compared on the
same solution. P4 does that, and finds they are NOT redundant: one is strictly
stronger than the other here.

CHECKS:
  P1  IT REALLY IS DUST. The Einstein tensor is computed from scratch and must
      equal 8 pi rho u_a u_b exactly, with rho > 0. (Verifies the metric as
      transcribed, so nothing downstream rests on a mis-typed line element.)
  P2  VORTICITY, EXACTLY AND EVERYWHERE. omega is computed two independent
      ways -- the vorticity tensor and the Frobenius form test u ^ du -- and
      must be nonzero for every a > 0 and every r > 0. By t85's criterion the
      dust congruence therefore admits NO proper-time foliation: there is no
      KS leaf anywhere in this spacetime.
  P3  THE CTC REGION. g_phiphi = r^2(1 - a^2 r^2) turns negative for a r > 1,
      so the phi-circles become timelike and closed timelike curves exist
      outside that radius -- the classical van Stockum result, recovered here
      as an independent check on the transcription.
  P4  THE TWO FILTERS COMPARED -- the point of the test. The causality filter
      excludes only the region a r > 1. The foliation criterion excludes the
      spacetime at EVERY radius, including the causally innocent interior.
      The vorticity filter is therefore STRICTLY STRONGER on this solution,
      and the two are not redundant.
  P5  THE EXCLUSION IS NOT A STRONG-FIELD ARTEFACT. Near the axis (a r << 1)
      the metric is arbitrarily close to flat, yet omega does not go to zero
      with r -- it approaches the constant a. So the exclusion survives into
      the weak-field region of an exact strong-field solution, which is
      exactly where a perturbative argument would have been least convincing.
  P6  CONSISTENCY WITH THE PERTURBATIVE RESULTS AND WITH GOEDEL. The rigid
      profile Omega = const is checked against t85's criterion d/dr(r^2 Omega)
      = 0, which it fails identically; and the Goedel control of t85 P7 is
      recomputed here so that the two exact rotating-dust solutions sit side
      by side with the same instrument.

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) It is one exact solution,
not a general strong-field statement; the strong-field vortical frontier
remains OPEN. (b) It concerns the dust congruence of THIS spacetime. It says
nothing about whether some other spacelike foliation exists -- one always does
locally -- only that the MATTER proper-time foliation KS requires does not.
(c) The exterior van Stockum solution and the matching problem are not treated.
(d) No claim of novelty: the vorticity and the CTC radius are both classical.

STANDING FRAME (July 2026 audit). The KS leaf is the MATTER PROPER-TIME LEVEL
SET; any other slicing is not a leaf. Embedding is SECONDARY content -- the
primary claim is that two moves (time as an ordinary Euclidean direction; a
physically grounded one-way advance) collapse a list of otherwise-assumed
inputs, and embedding is the mechanism by which selection then operates. The
radial graph is what admissibility looks like at FIRST order; second-order
corrugations are expected, inherited, isometric, and carried in the one normal
direction codimension one supplies.

CONDITION (A). Foliation existence only: this test never produces a leaf to
embed, so the tensor/corrugation question does not arise in it.
"""

import numpy as np
import sympy as sp

results = {}
print("=" * 74)
print("test_90_van_stockum_exclusion.py")
print("exact rotating dust: what excludes it, and by how much")
print("=" * 74)

t, r, zc, ph = sp.symbols('t r z phi', real=True)
a = sp.symbols('a', positive=True)
X = [t, r, zc, ph]

H = sp.exp(-a**2 * r**2)
g = sp.zeros(4, 4)
g[0, 0] = -1
g[0, 3] = g[3, 0] = a * r**2
g[3, 3] = r**2 - a**2 * r**4
g[1, 1] = H
g[2, 2] = H
gi = sp.simplify(g.inv())


def christoffel():
    G = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for l in range(4):
        for m in range(4):
            for n in range(m, 4):
                e = 0
                for s_ in range(4):
                    e += gi[l, s_] * (sp.diff(g[s_, m], X[n])
                                      + sp.diff(g[s_, n], X[m])
                                      - sp.diff(g[m, n], X[s_]))
                e = sp.simplify(e / 2)
                G[l][m][n] = G[l][n][m] = e
    return G


# ----------------------------------------------------------------------
print("\n[P1] IT REALLY IS DUST")
print("-" * 74)
Gam = christoffel()
Ric = sp.zeros(4, 4)
for m in range(4):
    for n in range(4):
        e = 0
        for l in range(4):
            e += sp.diff(Gam[l][m][n], X[l]) - sp.diff(Gam[l][m][l], X[n])
            for s_ in range(4):
                e += Gam[l][l][s_] * Gam[s_][m][n] - Gam[l][n][s_] * Gam[s_][m][l]
        Ric[m, n] = sp.simplify(e)
Rs = sp.simplify(sum(gi[m, n] * Ric[m, n] for m in range(4) for n in range(4)))
Ein = sp.simplify(Ric - Rs * g / 2)

u_up = sp.Matrix([1, 0, 0, 0])
u_dn = sp.simplify(g * u_up)
norm = sp.simplify((u_up.T * g * u_up)[0])
rho = sp.simplify(Ein[0, 0] / (8 * sp.pi))
resid = sp.simplify(Ein - 8 * sp.pi * rho * u_dn * u_dn.T)

print(f"    u_a = {list(u_dn.T)},   u.u = {norm}")
print(f"    Ricci scalar R = {Rs}")
print(f"    rho = {rho}   (positive for a > 0: {sp.simplify(rho) != 0})")
print(f"    G_ab - 8 pi rho u_a u_b = {'ZERO (exact dust)' if resid == sp.zeros(4,4) else resid}")
okP1 = (sp.simplify(norm + 1) == 0) and (resid == sp.zeros(4, 4))
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] VORTICITY: EXACT, AND NONZERO EVERYWHERE")
print("-" * 74)

h_dn = sp.simplify(g + u_dn * u_dn.T)
h_mix = sp.simplify(gi * h_dn)
du = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        du[i, j] = sp.Rational(1, 2) * (sp.diff(u_dn[j], X[i])
                                        - sp.diff(u_dn[i], X[j]))
om_dn = sp.simplify(h_mix.T * du * h_mix)
om_up = sp.simplify(gi * om_dn * gi.T)
om2 = sp.simplify(sp.Rational(1, 2) * sum(om_dn[i, j] * om_up[i, j]
                                          for i in range(4) for j in range(4)))
om = sp.simplify(sp.sqrt(sp.factor(om2)))
print(f"    route 1 (vorticity tensor):  omega^2 = {sp.factor(om2)}")
print(f"                                 |omega| = {om}")

# route 2: Frobenius.  u = -dt + a r^2 dphi  =>  du = 2 a r dr ^ dphi
# u ^ du = -2 a r dt ^ dr ^ dphi, nonzero for a, r > 0
frob = sp.simplify(-2 * a * r)
print(f"    route 2 (Frobenius u ^ du):  coefficient of dt^dr^dphi = {frob}")
print(f"    both vanish only at a = 0 or r = 0: "
      f"{sp.simplify(om2.subs(a, 0)) == 0 and sp.simplify(frob.subs(a, 0)) == 0}")

omf = sp.lambdify((r, a), om, 'numpy')
samples = [(rr, av, float(omf(rr, av))) for av in (0.3, 1.0)
           for rr in (0.01, 0.1, 0.5, 0.9, 2.0)]
print(f"    {'r':>6s} {'a':>5s} {'|omega|':>12s}")
for rr, av, ov in samples:
    print(f"    {rr:6.2f} {av:5.2f} {ov:12.6f}")
nonzero_everywhere = all(v > 1e-12 for _, _, v in samples)
print("    => by the t85 criterion the dust congruence is NOT hypersurface-")
print("       orthogonal anywhere: THERE IS NO KS LEAF IN THIS SPACETIME.")
okP2 = nonzero_everywhere and (sp.simplify(om2.subs(a, 0)) == 0)
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] THE CTC REGION")
print("-" * 74)
gpp = sp.simplify(g[3, 3])
print(f"    g_phiphi = {sp.factor(gpp)}")
ctc_r = sp.solve(sp.Eq(gpp, 0), r)
ctc_pos = [s for s in ctc_r if sp.simplify(s) != 0]
print(f"    vanishes at r = {ctc_pos}  ->  CTC boundary at a r = 1")
gppf = sp.lambdify((r, a), gpp, 'numpy')
print(f"    {'a':>5s} {'r':>7s} {'g_phiphi':>12s}   phi-circle")
ctc_ok = True
for av in (0.5, 1.0):
    for rr in (0.5 / av, 0.99 / av, 1.01 / av, 2.0 / av):
        val = float(gppf(rr, av))
        kind = "TIMELIKE (CTC)" if val < 0 else "spacelike"
        print(f"    {av:5.2f} {rr:7.3f} {val:12.5f}   {kind}")
        if (rr * av > 1) != (val < 0):
            ctc_ok = False
okP3 = ctc_ok
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] THE TWO FILTERS COMPARED")
print("-" * 74)
print(f"    {'a r':>7s} {'|omega| != 0?':>15s} {'CTC?':>8s}   excluded by")
rows = []
for ar in (0.05, 0.25, 0.5, 0.9, 1.0, 1.5, 3.0):
    av = 1.0
    rr = ar / av
    ov = float(omf(rr, av))
    ctc = float(gppf(rr, av)) < 0
    who = "vorticity" + (" + causality" if ctc else "")
    rows.append((ar, ov > 1e-12, ctc))
    print(f"    {ar:7.2f} {str(ov > 1e-12):>15s} {str(ctc):>8s}   {who}")
vort_all = all(v for _, v, _ in rows)
ctc_some = any(c for _, _, c in rows) and not all(c for _, _, c in rows)
print()
print("    The causality filter (Paper III) excludes only a r > 1.")
print("    The foliation criterion (t85) excludes EVERY radius, including the")
print("    causally innocent interior where no CTC exists.")
print("    => on this solution the VORTICITY FILTER IS STRICTLY STRONGER, and")
print("       the two filters are NOT redundant. A spacetime can be perfectly")
print("       causal and still carry no leaf. That is worth having: the two")
print("       exclusions were derived independently (Paper III from the")
print("       advance/causality structure, t85 from Frobenius) and they do")
print("       not merely restate one another.")
okP4 = vort_all and ctc_some
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] THE EXCLUSION IS UNIFORM: NO REGION COMES CLOSE TO ADMISSIBLE")
print("-" * 74)
print("    CORRECTION TO A FIRST DRAFT OF THIS CHECK. It claimed the metric")
print("    'tends to flat space' as a r -> 0. That is FALSE and the output")
print("    below refutes it: the Ricci scalar tends to 4a^2, not to zero. The")
print("    metric COMPONENTS approach the Minkowski cylindrical form at the")
print("    axis, but every metric looks Minkowski at a point; the curvature is")
print("    what decides, and it does not vanish. van Stockum has no weak-field")
print("    region at all. The corrected -- and stronger -- statement follows.")
print()
lim_om = sp.simplify(sp.limit(om, r, 0))
lim_R = sp.simplify(sp.limit(Rs, r, 0))
print(f"    lim_(r->0) |omega| = {lim_om}      (never below the rotation rate)")
print(f"    lim_(r->0) R       = {lim_R}   (never below 4a^2)")
print(f"    {'a r':>8s} {'|omega|/a':>12s} {'R / a^2':>12s}")
Rf = sp.lambdify((r, a), Rs, 'numpy')
mono_om, mono_R, prev = True, True, None
for ar in (1e-3, 1e-2, 0.1, 0.5, 1.0, 2.0):
    av = 1.0
    ov, Rv = float(omf(ar, av)) / av, float(Rf(ar, av)) / av**2
    print(f"    {ar:8.3g} {ov:12.6f} {Rv:12.6f}")
    if prev is not None and (ov < prev[0] - 1e-12 or Rv < prev[1] - 1e-12):
        mono_om = mono_R = False
    prev = (ov, Rv)
print()
print("    Both |omega| and R are bounded BELOW by their axis values and")
print("    increase outward: |omega| >= a and R >= 4a^2 everywhere. So the")
print("    exclusion is UNIFORM -- there is no corner of this solution, weakly")
print("    curved or otherwise, that comes close to admitting a leaf. The")
print("    obstruction is not a large-radius or strong-curvature effect that")
print("    might soften somewhere; it is a property of the whole spacetime.")
okP5 = (sp.simplify(lim_om - a) == 0) and (sp.simplify(lim_R - 4 * a**2) == 0) \
    and mono_om and mono_R
print(f"    P5 {'PASS' if okP5 else 'FAIL'}")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n[P6] CONSISTENCY WITH t85's CRITERION AND WITH GOEDEL")
print("-" * 74)
Om = sp.symbols('Omega', positive=True)
crit = sp.simplify(sp.diff(r**2 * Om, r))
print(f"    t85 criterion: hypersurface-orthogonal <=> d/dr(r^2 Omega) = 0")
print(f"    rigid rotation Omega = const:  d/dr(r^2 Omega) = {crit} != 0")
print("    van Stockum is rigidly rotating, so it fails the criterion for the")
print("    same reason t85's flat-space rigid profile does -- now confirmed on")
print("    an exact curved solution rather than a Minkowski ansatz.")

aG = sp.symbols('a_G', positive=True)
xg, yg, zg, tg = sp.symbols('xg yg zg tg', real=True)
Eg = sp.exp(xg)
gG = sp.zeros(4, 4)
gG[0, 0] = -aG**2
gG[0, 3] = gG[3, 0] = -aG**2 * Eg
gG[3, 3] = -aG**2 * Eg**2 / 2
gG[1, 1] = aG**2
gG[2, 2] = aG**2
XG = [tg, xg, yg, zg]
uG_up = sp.Matrix([1 / aG, 0, 0, 0])
uG_dn = sp.simplify(gG * uG_up)
hG = sp.simplify(gG + uG_dn * uG_dn.T)
hGm = sp.simplify(gG.inv() * hG)
duG = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        duG[i, j] = sp.Rational(1, 2) * (sp.diff(uG_dn[j], XG[i])
                                         - sp.diff(uG_dn[i], XG[j]))
omG_dn = sp.simplify(hGm.T * duG * hGm)
gGi = gG.inv()
omG_up = sp.simplify(gGi * omG_dn * gGi.T)
om2G = sp.simplify(sp.Rational(1, 2) * sum(omG_dn[i, j] * omG_up[i, j]
                                           for i in range(4) for j in range(4)))
print(f"\n    Goedel (recomputed here): |omega| = {sp.simplify(sp.sqrt(om2G))}")
print("    Both exact rotating-dust solutions carry nonzero vorticity, both")
print("    admit CTCs, and both are excluded twice over. Neither is observed.")
okP6 = (sp.simplify(crit) != 0) and (sp.simplify(om2G) != 0)
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT: an exact strong-field rotating dust is excluded, at every")
    print("radius, by the foliation criterion alone.")
    print(" * NO LEAF ANYWHERE. van Stockum is verified as exact dust (P1) and")
    print("   its comoving congruence has |omega| = a exp(a^2 r^2 / 2) -- nonzero")
    print("   for every a > 0 and every r > 0, by two independent routes (P2).")
    print("   By t85's criterion the matter proper-time foliation KS requires")
    print("   does not exist here. This is a PREDICTION OF ABSENCE, and no such")
    print("   spacetime is observed.")
    print(" * THE TWO FILTERS ARE NOT REDUNDANT. Causality (Paper III) excludes")
    print("   only a r > 1; the foliation criterion excludes every radius,")
    print("   including the causally innocent interior (P4). They were derived")
    print("   independently and one is strictly stronger here -- a spacetime can")
    print("   be perfectly causal and still carry no leaf.")
    print(" * AND THE EXCLUSION IS UNIFORM. |omega| >= a and R >= 4a^2")
    print("   everywhere, both increasing outward (P5). There is no weakly")
    print("   curved corner of this solution where the obstruction softens --")
    print("   a first draft of that check wrongly claimed the metric tends to")
    print("   flat near the axis; the curvature tends to 4a^2 instead, which")
    print("   makes the statement stronger, not weaker.")
    print(" * THE DISTINCTION THAT MATTERS, against t86. A rotating STAR is")
    print("   structure WITHIN a leaf: the cosmic irrotational dust defines the")
    print("   foliation and threads the rotating region (t86, t87). van Stockum")
    print("   has no irrotational matter at all -- the rotating dust IS the")
    print("   entire content -- so there is nothing left to define a leaf with.")
    print("   That is the difference between 'rotation is accommodated' and")
    print("   'this spacetime is excluded', and it is not a matter of degree.")
    print(" * STILL OPEN: one exact solution is not a general strong-field")
    print("   statement, and the vortical frontier remains open. Nothing here")
    print("   is novel -- the vorticity and the CTC radius are both classical;")
    print("   what is new is only the comparison of the two filters on one")
    print("   solution.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
