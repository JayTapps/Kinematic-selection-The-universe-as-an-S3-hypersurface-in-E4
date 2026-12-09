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
test_86_frame_dragging_threading.py

TRACK 2a-OPEN, THE VORTICAL FRONTIER: DOES FRAME DRAGGING SPOIL THE LEAF?
KS PICTURE: t85 established the criterion (a leaf exists iff the defining
congruence is hypersurface-orthogonal) and the threading theorem (for geodesic
dust, omega = 0 is an exact invariant of the vorticity propagation law). But
t85's threading argument is a statement about an ODE; it does not by itself
show that a foliation survives in a spacetime that actually CONTAINS a
rotating source. Frame dragging is the obvious candidate obstruction: a
rotating mass twists local inertial frames, and the question is whether that
twist reaches the leaf. This test answers it at metric level, and locates the
order at which each part of the picture first strains.

SETUP. The Lense-Thirring metric -- the slow-rotation weak-field limit of
Kerr, i.e. the exterior of a rotating body, exact to first order in J:
    ds^2 = -f dt^2 + f^-1 dr^2 + r^2 dtheta^2 + r^2 sin^2(theta) dphi^2
           - (4J/r) sin^2(theta) dt dphi,        f = 1 - 2M/r.
Rotation enters ONLY through the off-diagonal g_tphi = -2J sin^2(theta)/r.
Vorticity is computed as in t85: omega_ab = h^m_a h^n_b d_[m u_n], the
Christoffels cancelling in the antisymmetrisation.

THE CENTRAL FINDING. Three congruences must be kept apart, and they fail at
three different orders:
  (i)   STATIC observers (at rest in the asymptotic frame) have omega ~ J.
        The naive choice of leaf-defining matter fails immediately.
  (ii)  The ZAMO / normal congruence is hypersurface-orthogonal for every J,
        so a foliation EXISTS -- but it is NOT geodesic, so it cannot be free
        dust. It is a valid slicing, not a matter proper-time foliation.
  (iii) FREE-FALLING zero-angular-momentum DUST -- the KS-relevant congruence
        -- is irrotational EXACTLY THROUGH O(J), acquiring vorticity only at
        O(J^2). So through first order in the rotation the leaf is a genuine
        matter proper-time foliation, and the leaf's intrinsic geometry is
        Schwarzschild's (already established as realizable). What rotation
        costs at O(J) is not shape but SLIP.

CHECKS:
  P1  SETUP -- the frame-dragging rate omega_Z = 2J/r^3, two independent
      routes (inverse metric and covariant form) agreeing.
  P2  THE NAIVE CONGRUENCE FAILS. Static observers have omega ~ J, vanishing
      as J -> 0, and the far field must reproduce the standard gravitomagnetic
      dipole omega -> J sqrt(1+3cos^2 theta)/r^3 (independent validation).
  P3  A FOLIATION EXISTS, BUT IT IS NOT FREE DUST. The normal congruence is
      hypersurface-orthogonal -- note honestly that this is near-definitional
      for a gradient-normal, so the load-bearing content is that the slices
      are SPACELIKE everywhere outside the horizon. The ZAMO acceleration is
      then computed and is NONZERO: the ZAMO is not geodesic, cannot be free
      dust.
  P4  THE KS-RELEVANT CONGRUENCE. Free-falling zero-angular-momentum dust
      (u_phi = 0, u_t = -E) has omega = 0 identically through O(J), with the
      leading vorticity at O(J^2) and angular structure sin^2(2theta) --
      vanishing on the axis and in the equatorial plane. Through first order
      the leaf IS a matter proper-time level set.
  P5  THE LEAF'S SHAPE IS UNTOUCHED AT O(J). The induced 3-metric on t=const
      is exactly the Schwarzschild spatial metric with no J-dependence:
      rotation lives entirely in the shift. Realizability is INHERITED from
      the established Schwarzschild/LTB result; no new embedding claim.
  P6  WHAT ROTATION COSTS: THE AZIMUTHAL SLIP. Circulating matter tilts
      relative to the leaf with azimuthal slip proportional to
      (Omega - omega_Z), vanishing exactly on the ZAMO. In a rotating region
      the least-slip stacking is the frame-dragged one -- a first constraint
      on the W0 freedom left open by t84.
  P7  WHERE ROTATION REACHES THE LEAF GEOMETRY: O(J^2), computed from the
      exact Kerr slice and stated honestly as located, not resolved.
  P8  MAGNITUDES, with the correct validity diagnostics (compactness and
      surface rotation speed, NOT a/M -- see the note in the code).

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) O(J) for P1-P6; the exact
strong-field rotating regime is untouched and remains OPEN. (b) P4's O(J^2)
vorticity is a property of that STATIONARY congruence; it does not contradict
the t85 conservation theorem, which guarantees that a congruence set up
irrotational stays irrotational -- such a congruence still exists at O(J^2),
it simply is not the stationary zero-angular-momentum one. Identifying it is
open. (c) P5 is an ADM statement about this (natural, asymptotically static)
foliation, not a foliation-independent theorem. (d) The E^4 placement slip of
t84 requires an explicit embedding; P6 is its metric-level precursor only.
(e) Vacuum Kerr is out of scope entirely (no matter, hence no leaf).

STANDING FRAME (July 2026 audit). The KS leaf is the MATTER PROPER-TIME LEVEL
SET; any other slicing is not a leaf. Embedding is SECONDARY content -- the
primary claim is that two moves (time as an ordinary Euclidean direction; a
physically grounded one-way advance) collapse a list of otherwise-assumed
inputs, and embedding is the mechanism by which selection then operates. The
radial graph is what admissibility looks like at FIRST order; second-order
corrugations are expected, inherited, isometric, and carried in the one normal
direction codimension one supplies.

*** PARTIAL SUPERSESSION -- READ BEFORE USING P5, P6 OR P7. ***
P1-P4 are condition (A) and stand: the three-congruence disentanglement, the
gravitomagnetic-dipole far-field anchor, the ZAMO's non-geodesy, and the
free-dust irrotationality through O(J).
P5, P6 and P7 were computed on the t = const (ZAMO) slice. P3 of THIS TEST
shows that congruence is NOT geodesic, so those slices are not matter
proper-time level sets and are NOT KS leaves. Consequently:
  * P5's "leaf geometry untouched at O(J)" is a statement about the ZAMO
    slice. On the actual leaf, frame dragging DOES enter the intrinsic
    geometry at O(J) -- as an (r,phi) off-diagonal, i.e. vector content, which
    is intrinsically gauge (maths-root LEMMA H) and carries no curvature.
    Test 95 computes this properly.
  * P6's azimuthal slip ~ (Omega - omega_Z), vanishing on the ZAMO, is
    measured relative to the ZAMO slicing. Whether it restates cleanly on the
    proper-time leaf is OPEN.
  * P7's O(a^2) Kerr-slice correction is likewise the wrong surface; test 95
    supersedes it, and finds a DIFFERENT structure (rank-one degenerate
    diagonal, with the departure from graph form isolated to one off-diagonal
    component that the York decomposition shows is not gauge).
Also note: an earlier reading treated P5's O(J) silence as a positive result.
It is what the TT-exclusion theorem PREDICTS, and carries no information about
whether the tensor sector embeds. The content is at second order.
"""

import numpy as np
import sympy as sp

results = {}

print("=" * 74)
print("test_86_frame_dragging_threading.py -- does frame dragging spoil the leaf?")
print("=" * 74)

t, r, th, ph = sp.symbols('t r theta phi', real=True)
M, J, a, E = sp.symbols('M J a E', real=True, positive=True)
f = 1 - 2 * M / r

g = sp.zeros(4, 4)
g[0, 0] = -f
g[1, 1] = 1 / f
g[2, 2] = r**2
g[3, 3] = r**2 * sp.sin(th)**2
g[0, 3] = g[3, 0] = -2 * J * sp.sin(th)**2 / r
X = [t, r, th, ph]
ginv = sp.simplify(g.inv())


def om2_from_u_dn(u_dn, metric=g, coords=X):
    """omega^2 = (1/2) omega_ab omega^ab from the covariant four-velocity."""
    h_dn = sp.simplify(metric + u_dn * u_dn.T)
    h_mix = sp.simplify(metric.inv() * h_dn)
    du = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            du[i, j] = sp.Rational(1, 2) * (sp.diff(u_dn[j], coords[i])
                                            - sp.diff(u_dn[i], coords[j]))
    om = sp.simplify(h_mix.T * du * h_mix)
    mi = metric.inv()
    omu = sp.simplify(mi * om * mi.T)
    return sp.simplify(sp.Rational(1, 2) * sum(om[i, j] * omu[i, j]
                                               for i in range(4) for j in range(4)))


# ----------------------------------------------------------------------
print("\n[P1] SETUP: the frame-dragging rate, two independent routes")
print("-" * 74)

om_Z_inv = sp.simplify(ginv[0, 3] / ginv[0, 0])
om_Z_cov = sp.simplify(-g[0, 3] / g[3, 3])
target = 2 * J / r**3
agree = sp.simplify(sp.series(om_Z_inv - om_Z_cov, J, 0, 2).removeO()) == 0
match_cov = sp.simplify(om_Z_cov - target) == 0
match_inv = sp.simplify(sp.series(om_Z_inv - target, J, 0, 2).removeO()) == 0
print(f"    omega_Z from inverse metric : {om_Z_inv}")
print(f"    omega_Z from covariant form : {om_Z_cov}")
print(f"    agree at O(J): {agree}   equal 2J/r^3: cov {match_cov}, inv {match_inv}")
okP1 = bool(agree) and bool(match_cov) and bool(match_inv)
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] THE NAIVE CONGRUENCE FAILS: static observers have omega != 0")
print("-" * 74)

u_st_up = sp.Matrix([1 / sp.sqrt(f), 0, 0, 0])
u_static_dn = sp.simplify(g * u_st_up)
norm_st = sp.simplify((u_st_up.T * g * u_st_up)[0])
om2_static = sp.simplify(sp.series(om2_from_u_dn(u_static_dn), J, 0, 3).removeO())
print(f"    u.u (static) = {norm_st}")
print(f"    omega^2 (to O(J^2)) = {sp.factor(om2_static)}")
vanishes_J0 = sp.simplify(om2_static.subs(J, 0)) == 0
is_quad = sp.simplify(sp.diff(om2_static, J, 2).subs(J, 0)) != 0
asym = sp.simplify(sp.limit(om2_static * r**6, r, sp.oo))
dipole_ok = sp.simplify(asym - J**2 * (1 + 3 * sp.cos(th)**2)) == 0
print(f"    vanishes at J = 0: {vanishes_J0}   leading order omega ~ J: {bool(is_quad)}")
print(f"    far field r^6 omega^2 -> {sp.factor(asym)}")
print(f"    matches gravitomagnetic dipole J^2(1+3cos^2 theta): {dipole_ok}")
okP2 = bool(vanishes_J0) and bool(is_quad) and bool(dipole_ok)
print("    => frame dragging IS a genuine vorticity of the asymptotic-rest")
print("       congruence: the naive leaf-defining matter choice fails.")
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] A FOLIATION EXISTS -- BUT IT IS NOT FREE DUST")
print("-" * 74)

N = 1 / sp.sqrt(-ginv[0, 0])
n_dn = sp.Matrix([-N, 0, 0, 0])
n_up = sp.simplify(ginv * n_dn)
norm_n = sp.simplify((n_up.T * g * n_up)[0])
om2_n = sp.simplify(om2_from_u_dn(n_dn))
print(f"    n.n = {norm_n},   omega^2 (ZAMO) = {om2_n}")
print("    HONEST NOTE: n_a dx^a = -N dt is proportional to a gradient, so its")
print("    hypersurface-orthogonality is near-definitional. The load-bearing")
print("    content is that the slices are genuinely SPACELIKE:")
N2 = sp.simplify(N**2)
print(f"      N^2 = {N2}")
N2f = sp.lambdify((r, th, M, J), N2, 'numpy')
sl = [N2f(rr, tt, 1.0, 0.3) for rr in [2.05, 3., 6., 20.] for tt in [0.2, 1.0, 1.5]]
spacelike = all(v > 0 for v in sl)
print(f"      N^2 > 0 for r > 2M (M=1, J=0.3), sampled: {spacelike}")

acc = [sp.simplify(sp.diff(sp.log(N), X[i])) for i in range(4)]
acc_nz = [(X[i], sp.simplify(sp.series(acc[i], J, 0, 3).removeO()))
          for i in range(4) if sp.simplify(acc[i]) != 0]
print("    ZAMO acceleration a_mu = grad_mu ln N (to O(J^2)):")
for nm, e in acc_nz:
    print(f"      a_{nm} = {sp.factor(e)}")
not_geodesic = len(acc_nz) > 0
print(f"    => ZAMO is NOT geodesic ({not_geodesic}); it requires forces, so it")
print("       is a valid SLICING but cannot be free dust. For KS the leaf must")
print("       be a MATTER proper-time level set -- hence P4.")
okP3 = (sp.simplify(norm_n + 1) == 0) and (om2_n == 0) and spacelike and not_geodesic
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] THE KS-RELEVANT CONGRUENCE: free-falling dust, irrotational at O(J)")
print("-" * 74)

ur2 = sp.simplify((-1 - ginv[0, 0] * E**2) / ginv[1, 1])
u_r_exact = -sp.sqrt(ur2)
u_dust = sp.Matrix([-E, u_r_exact, 0, 0])
om2_dust = om2_from_u_dn(u_dust)
om2_dust_s = sp.simplify(sp.series(sp.simplify(om2_dust), J, 0, 5).removeO())

order_J3 = sp.simplify(sp.series(om2_dust_s, J, 0, 4).removeO())
irrot_to_J = (order_J3 == 0)
lead4 = sp.simplify(sp.simplify(om2_dust_s / J**4).subs(J, 0))
print(f"    u_r^2 = {sp.simplify(ur2)}")
print(f"    omega^2 through O(J^3) = {order_J3}   (zero => irrotational at O(J))")
print("    leading term is O(J^4) in omega^2, i.e. omega ~ O(J^2):")
print(f"      omega^2 = J^4 * {sp.factor(lead4)}")
ratio = sp.simplify(sp.expand_trig(sp.simplify(lead4 / lead4.subs(th, sp.pi / 4))))
ang_ok = sp.simplify(ratio - sp.sin(2 * th)**2) == 0
print(f"    angular structure is sin^2(2 theta): {ang_ok}")
print("      => vanishes on the rotation axis AND in the equatorial plane;")
print("         peaks at theta = pi/4. Quadrupolar, not dipolar.")
okP4 = bool(irrot_to_J) and (sp.simplify(lead4) != 0) and bool(ang_ok)
print("    => THROUGH FIRST ORDER IN THE ROTATION, free-falling dust in a")
print("       rotating field IS irrotational: the leaf is a genuine matter")
print("       proper-time foliation, confirmed at metric level and not merely")
print("       as a propagation-ODE argument.")
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] THE LEAF'S SHAPE IS UNTOUCHED AT O(J)")
print("-" * 74)

g3 = g[1:, 1:]
g3_schw = sp.Matrix([[1 / f, 0, 0], [0, r**2, 0], [0, 0, r**2 * sp.sin(th)**2]])
same3 = sp.simplify(g3 - g3_schw) == sp.zeros(3, 3)
hasJ = any(sp.simplify(g3[i, j]).has(J) for i in range(3) for j in range(3))
print(f"    induced 3-metric on t=const = diag({g3[0,0]}, {g3[1,1]}, {g3[2,2]})")
print(f"    identical to Schwarzschild spatial metric: {same3};  any J: {hasJ}")
print("    => rotation lives ENTIRELY in the shift at O(J). The leaf's")
print("       realizability is INHERITED from the established Schwarzschild/LTB")
print("       result (t77, Papers II/VI); no new embedding claim is made.")
okP5 = bool(same3) and (not hasJ)
print(f"    P5 {'PASS' if okP5 else 'FAIL'}")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n[P6] WHAT ROTATION COSTS: THE AZIMUTHAL SLIP")
print("-" * 74)

Om = sp.symbols('Omega', real=True)
u_c = sp.Matrix([1, 0, 0, Om])
Anorm = 1 / sp.sqrt(-sp.simplify((u_c.T * g * u_c)[0]))
u_co = sp.simplify(Anorm * u_c)
Gam = sp.simplify(-(u_co.T * g * n_up)[0])
v_up = sp.simplify(u_co / Gam - n_up)
v_phi = sp.simplify(sp.expand(sp.series(v_up[3], J, 0, 2).removeO()))
zero_slip = sp.solve(sp.Eq(v_phi, 0), Om)
matches_ZAMO = any(sp.simplify(zz - om_Z_cov) == 0 for zz in zero_slip)
prop = sp.simplify(sp.factor(v_phi / (Om - om_Z_cov)))
prop_ok = not prop.has(Om)
print("    leaf-tangential azimuthal velocity (to O(J)):")
print(f"      v^phi = {sp.factor(v_phi)}")
print(f"    v^phi = 0 <=> Omega = {zero_slip};  equals omega_Z: {matches_ZAMO}")
print(f"    v^phi proportional to (Omega - omega_Z): {prop_ok}")
print("    => in a rotating region the LEAST-SLIP stacking is the frame-dragged")
print("       one. A first structural constraint on t84's open W0, in the")
print("       vortical setting: frame dragging is a THREADING effect.")
okP6 = bool(matches_ZAMO) and bool(prop_ok)
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
print("\n[P7] WHERE ROTATION REACHES THE LEAF GEOMETRY: O(J^2)")
print("-" * 74)

Sig = r**2 + a**2 * sp.cos(th)**2
Dl = r**2 - 2 * M * r + a**2
K = {'rr': Sig / Dl, 'thth': Sig,
     'phph': ((r**2 + a**2)**2 - Dl * a**2 * sp.sin(th)**2) * sp.sin(th)**2 / Sig}
base = {'rr': 1 / f, 'thth': r**2, 'phph': r**2 * sp.sin(th)**2}
d = {}
for k in ['rr', 'thth', 'phph']:
    d[k] = sp.simplify(sp.expand(sp.series(K[k], a, 0, 3).removeO() - base[k]))
    print(f"      dg_{k:5s} = {sp.factor(d[k])}")
is_a2 = all(sp.simplify(d[k].subs(a, 0)) == 0 for k in d)
has_theta = any(sp.simplify(sp.diff(d[k], th)) != 0 for k in d)
print(f"    all corrections O(a^2): {is_a2};  genuine theta-dependence: {has_theta}")
print("    STATUS, honestly: located and quantified, NOT resolved. Whether the")
print("    O(a^2) leaf stays in the radial-graph class is not settled here and")
print("    is not claimed. Vacuum Kerr is out of scope anyway (no matter => no")
print("    leaf); the physically relevant O(a^2) case is a rotating STAR, whose")
print("    interior this test does not model.")
okP7 = bool(is_a2) and bool(has_theta)
print(f"    P7 {'PASS' if okP7 else 'FAIL'}")
results['P7'] = okP7

# ----------------------------------------------------------------------
print("\n[P8] MAGNITUDES: where this treatment applies")
print("-" * 74)

G = 6.67430e-11
c = 2.99792458e8
bodies = {
    "Earth": (5.9722e24, 6.371e6, 86164.0, 0.3307),
    "Sun": (1.98892e30, 6.957e8, 2.16e6, 0.070),
    "ms pulsar (1.4 Msun, 10 km, 1.5 ms)": (2.7845e30, 1.0e4, 1.5e-3, 0.40),
}
# VALIDITY DIAGNOSTIC -- CORRECTED. A first draft used a/M as the slow-rotation
# parameter and flagged Earth "marginal" at a/M ~ 736. The number is right but
# the diagnostic is wrong: the Kerr bound a/M < 1 constrains BLACK HOLES, not
# extended bodies, for which a/M > 1 merely says the body spins fast relative
# to its (tiny) gravitational radius. The controlling parameters for the
# Lense-Thirring expansion are the compactness GM/(Rc^2) and vrot/c.
print(f"    {'body':38s} {'omega_Z (rad/s)':>15s} {'GM/Rc^2':>10s} {'vrot/c':>9s} {'a/M':>9s}")
mags = []
for name, (Mb, Rb, P, kI) in bodies.items():
    I = kI * Mb * Rb**2
    spin = 2 * np.pi / P
    Jb = I * spin
    om_Z = 2 * G * Jb / (c**2 * Rb**3)
    compact = G * Mb / (Rb * c**2)
    vrot = spin * Rb / c
    aM = Jb * c / (G * Mb**2)
    mags.append((om_Z, compact, vrot, aM, om_Z / spin))
    print(f"    {name:38s} {om_Z:15.3e} {compact:10.2e} {vrot:9.2e} {aM:9.3f}")
print("    validity (needs compactness AND vrot/c both << 1):")
for (nm, _), m in zip(bodies.items(), mags):
    ok = m[1] < 1e-3 and m[2] < 1e-3
    print(f"      {nm:38s} {'VALID' if ok else 'OUTSIDE weak-field/slow-rot'}"
          f"   framedrag/spin = {m[4]:.2e}")
okP8 = mags[0][1] < 1e-6 and mags[1][1] < 1e-3 and mags[2][1] > 0.1
print("    => Earth and the Sun sit deep inside the valid regime, where frame")
print("       dragging is utterly negligible. The millisecond pulsar has")
print("       compactness ~0.2 and vrot/c ~0.14: OUTSIDE this treatment, with")
print("       frame dragging ~17% of the spin rate. That is the declared-open")
print("       strong-field vortical regime, and nothing here speaks to it.")
print(f"    P8 {'PASS' if okP8 else 'FAIL'}")
results['P8'] = okP8

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT (KS picture): frame dragging does NOT spoil the leaf at O(J).")
    print(" * THE OBSTRUCTION IS REAL BUT MISPLACED: static observers in a")
    print("   rotating field genuinely have omega ~ J (P2, validated against the")
    print("   gravitomagnetic dipole). The naive 'matter at rest in the")
    print("   asymptotic frame' congruence cannot define leaves.")
    print(" * A SLICING EXISTS, BUT IS NOT DUST: the ZAMO congruence is")
    print("   hypersurface-orthogonal and its slices are spacelike, but it is")
    print("   NOT geodesic (P3) -- a valid foliation, not free matter.")
    print(" * THE KS CONGRUENCE SURVIVES AT O(J): free-falling zero-angular-")
    print("   momentum dust is irrotational EXACTLY through first order, with")
    print("   vorticity appearing only at O(J^2), carrying sin^2(2theta)")
    print("   structure that vanishes on the axis and equator (P4). The")
    print("   threading picture is confirmed at metric level.")
    print(" * WHAT ROTATION COSTS IS SLIP, NOT SHAPE: the leaf's intrinsic")
    print("   geometry is Schwarzschild's with no J-dependence at O(J) (P5), so")
    print("   realizability is inherited, not re-argued; circulating matter")
    print("   instead acquires an azimuthal slip ~ (Omega - omega_Z), zero")
    print("   exactly on the ZAMO (P6). In a rotating region the least-slip")
    print("   stacking is the frame-dragged one -- a first constraint on t84's")
    print("   open W0.")
    print(" * STILL OPEN, UNCHANGED: rotation reaches the leaf geometry at")
    print("   O(J^2), located but not resolved (P7); the O(J^2) irrotational")
    print("   congruence exists by the t85 conservation theorem but has not been")
    print("   identified; the strong-field regime is untouched (a pulsar sits")
    print("   outside this treatment entirely, P8); and the E^4 placement slip")
    print("   still needs the explicit embedding, of which P6 is the precursor.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
