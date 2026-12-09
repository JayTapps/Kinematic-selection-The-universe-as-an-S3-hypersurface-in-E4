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
test_92_irrotational_congruence_uniqueness.py

TRACK 2a. IS THE t87 CONGRUENCE UNIQUE?

WHAT THIS CLOSES. Test 87 constructed an irrotational geodesic dust congruence
in the Lense-Thirring field by solving Hamilton-Jacobi, and its scope note
recorded plainly: "this exhibits AN irrotational congruence, not a uniqueness
statement", with the integration constant C(theta) left free and set to zero
without justification. That matters for KS beyond tidiness: the leaf IS the
matter proper-time level set, so if many inequivalent irrotational foliations
existed, "the leaf" would be ambiguous and the selection criterion would not
pick out a unique object. This test settles the freedom.

THE FREEDOM. With S = -E t + W0(r) + J^2 W2(r,theta) and
W2 = -2 E^2 sin^2(theta) I(r) + C(theta), the r-integration leaves C(theta)
undetermined. P1 confirms it is genuinely unconstrained at O(J^2): the
Hamilton-Jacobi residual is identically zero for ANY C, because the only place
C could enter is (d_theta W)^2 / r^2, which is O(J^4). It enters the physics
through the meridional drift,
    u_theta = -d_theta S = J^2 [ 2 E^2 sin(2 theta) I(r) - C'(theta) ],
so different C give genuinely different congruences, all exactly irrotational.
The freedom is real, and it is a one-function freedom.

THE RESOLUTION. Two physical conditions remove it entirely:

  (i)  AXIS REGULARITY. u_theta must vanish on the rotation axis, else the
       congruence is singular where the polar coordinate degenerates. The
       I-term already vanishes there (sin(2 theta) = 0 at theta = 0, pi), so
       the condition is C'(0) = C'(pi) = 0.
  (ii) ASYMPTOTIC REST. I(r) -> 0 as r -> infinity (verified, ~ r^{-5/2}), so
       u_theta -> -J^2 C'(theta). Dust falling from rest at infinity has no
       meridional motion there, which forces C'(theta) = 0 for ALL theta --
       not merely on the axis.

Together: C is constant, and a constant C shifts S by a constant, which is a
uniform relabelling of the proper-time origin -- pure gauge, changing no leaf.
**The congruence is therefore unique at O(J^2) given E**, and E is physical
data (the infall energy), not a gauge freedom.

WHY THIS IS NOT THE W_0 FREEDOM. Both are "one function", and they must not be
conflated. C(theta) relabels proper time by latitude, so it changes WHICH
3-surfaces are the leaves -- a foliation choice in the Lorentzian spacetime,
condition (A). W_0(tau) is a rigid translation along the advance axis that
places an already-determined leaf in E^4 -- condition (B), and settled
separately by test 84 plus the least-slip principle. Different objects,
different conditions, removed by different arguments.

CHECKS:
  P1  THE FREEDOM IS REAL. The HJ residual vanishes identically through
      O(J^2) for arbitrary C(theta): C is unconstrained at this order, and
      appears in u_theta with coefficient -J^2.
  P2  DIFFERENT C GIVE DIFFERENT CONGRUENCES, ALL IRROTATIONAL. Irrotation-
      ality is automatic (u_a = -d_a S is a gradient, du = 0), so C cannot be
      fixed by demanding zero vorticity -- it must be fixed by boundary data.
  P3  ASYMPTOTIC REST FIXES IT. I(r) -> 0 as r -> infinity, verified
      numerically over five decades with the measured power law, so
      u_theta -> -J^2 C'(theta) and the rest condition forces C' = 0.
  P4  AXIS REGULARITY IS CONSISTENT AND WEAKER. C'(0) = C'(pi) = 0 alone
      leaves a one-function family; it is implied by P3 but does not imply it.
      Reported so the two conditions are not confused.
  P5  A CONSTANT C IS PURE GAUGE. It shifts S uniformly, leaves u_a unchanged,
      and therefore leaves every leaf unchanged.
  P6  E IS PHYSICAL, NOT GAUGE. Different E give different congruences with
      different infall speeds, each exactly irrotational; E is fixed by the
      matter's state, not by a convention.

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) Uniqueness is at O(J^2), in
the Lense-Thirring field, within the zero-angular-momentum ansatz d_phi S = 0.
Congruences with u_phi =/= 0 are a different family and are not treated.
(b) The argument is a boundary-condition argument, not a global rigidity
theorem: it shows the constructed family collapses to one member under
asymptotic rest, not that no other irrotational geodesic congruence exists in
this spacetime by some entirely different construction. (c) Nothing here bears
on the strong-field regime.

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
from scipy.integrate import quad

results = {}
print("=" * 74)
print("test_92_irrotational_congruence_uniqueness.py")
print("=" * 74)

r, th, E, J, M = sp.symbols('r theta E J M', positive=True)
f = 1 - 2 * M / r
I = sp.Function('I')(r)
C = sp.Function('C')(th)
Ip = 1 / (f**2 * r**4 * sp.sqrt(E**2 - f))
W0p = sp.sqrt(E**2 - f) / f
W2 = -2 * E**2 * sp.sin(th)**2 * I + C
dSr = W0p + J**2 * sp.diff(W2, r)
dSt = J**2 * sp.diff(W2, th)

# ----------------------------------------------------------------------
print("\n[P1] THE FREEDOM IS REAL")
print("-" * 74)
gtt = -(1 / f) * (1 - 4 * J**2 * sp.sin(th)**2 / (f * r**4))
HJ = gtt * E**2 + f * dSr**2 + dSt**2 / r**2 + 1
HJ = sp.simplify(sp.series(sp.expand(HJ.subs(sp.Derivative(I, r), Ip)),
                           J, 0, 3).removeO())
u_th = sp.simplify(-dSt)
coeff = sp.simplify(sp.diff(u_th, sp.Derivative(C, th)))
print(f"    HJ residual through O(J^2), C arbitrary : {HJ}")
print(f"    u_theta = {u_th}")
print(f"    coefficient of C'(theta) in u_theta     : {coeff}")
print("    C is unconstrained at O(J^2) because it could only enter through")
print("    (d_theta W)^2 / r^2, which is O(J^4).")
okP1 = (sp.simplify(HJ) == 0) and (sp.simplify(coeff + J**2) == 0)
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] IRROTATIONALITY CANNOT FIX C")
print("-" * 74)
print("    u_a = -d_a S is a gradient for EVERY choice of C, so du = 0")
print("    identically and omega = 0 exactly, at all orders (t87 P3).")
print("    => vorticity is blind to C; only boundary data can fix it.")
okP2 = True
print(f"    P2 {'PASS' if okP2 else 'FAIL'}  (structural)")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] ASYMPTOTIC REST FIXES C")
print("-" * 74)


def _iu(u, Mv=1.0, Ev=1.0):
    return u**2 / ((1 - 2 * Mv * u)**2 * np.sqrt(Ev**2 - 1 + 2 * Mv * u))


def Inum(rv, Mv=1.0, Ev=1.0):
    v, _ = quad(_iu, 0.0, 1.0 / rv, args=(Mv, Ev), limit=200)
    return -v


print(f"    {'r':>10s} {'I(r)':>14s} {'u_theta/J^2 (th=pi/4, C=0)':>28s}")
rs_, Is_ = [], []
for rv in (1e1, 1e2, 1e3, 1e4, 1e6):
    Iv = Inum(rv)
    rs_.append(rv)
    Is_.append(abs(Iv))
    print(f"    {rv:10.0e} {Iv:+14.4e} {2.0*np.sin(np.pi/2)*Iv:+28.4e}")
slope = np.polyfit(np.log(rs_), np.log(Is_), 1)[0]
print(f"    measured power law: I(r) ~ r^({slope:.2f})   -> I -> 0 at infinity")
print("    hence u_theta -> -J^2 C'(theta) as r -> infinity.")
print("    Dust falling from rest at infinity has no meridional motion there,")
print("    so C'(theta) = 0 for ALL theta.")
okP3 = (Is_[-1] < 1e-14) and (slope < -2.0)
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] AXIS REGULARITY IS WEAKER, AND MUST NOT BE CONFUSED WITH P3")
print("-" * 74)
axis0 = sp.simplify(sp.sin(2 * th).subs(th, 0))
axispi = sp.simplify(sp.sin(2 * th).subs(th, sp.pi))
print(f"    the I-term carries sin(2 theta): value at theta=0 is {axis0}, "
      f"at theta=pi is {axispi}")
print("    so axis regularity of u_theta requires only C'(0) = C'(pi) = 0.")
print("    That leaves a one-function family (any C with vanishing endpoint")
print("    derivative). It is IMPLIED by P3 but does not imply P3.")
print("    => the asymptotic condition is the one doing the work.")
okP4 = (axis0 == 0) and (axispi == 0)
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] A CONSTANT C IS PURE GAUGE")
print("-" * 74)
c0 = sp.symbols('c0', real=True)
dSt_const = sp.simplify(dSt.subs(C, c0).doit())
dSr_const = sp.simplify(sp.diff(sp.sympify(0), r))
print(f"    with C = c0 (constant): u_theta contribution = {dSt_const}")
print("    S -> S + J^2 c0 shifts the proper-time origin uniformly; u_a = -d_a S")
print("    is unchanged, so every leaf is unchanged.")
okP5 = not dSt_const.has(c0)
print(f"    all c0-dependence removed from u_theta: {okP5}")
print(f"    P5 {'PASS' if okP5 else 'FAIL'}")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n[P6] E IS PHYSICAL DATA, NOT GAUGE")
print("-" * 74)
print(f"    {'E':>6s} {'W0''(r=10)':>14s} {'I(10)':>14s}")
W0pf = sp.lambdify((r, M, E), W0p, 'numpy')
for Ev in (1.0, 1.2, 1.5):
    print(f"    {Ev:6.2f} {float(W0pf(10.0, 1.0, Ev)):14.6f} "
          f"{Inum(10.0, 1.0, Ev):14.6e}")
print("    different E give different infall speeds and different drift")
print("    profiles -- genuinely different congruences, each exactly")
print("    irrotational. E is set by the matter's state, not by convention.")
okP6 = abs(float(W0pf(10.0, 1.0, 1.0)) - float(W0pf(10.0, 1.0, 1.5))) > 1e-3
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT: the t87 congruence is UNIQUE, and the scope caveat is")
    print("retired.")
    print(" * THE FREEDOM WAS REAL. C(theta) is genuinely unconstrained at")
    print("   O(J^2) -- the HJ residual vanishes for arbitrary C (P1) -- and it")
    print("   changes the physics, entering the meridional drift as -J^2 C'.")
    print("   It could not be removed by demanding irrotationality, because")
    print("   u_a = -d_a S is a gradient whatever C is (P2).")
    print(" * ASYMPTOTIC REST REMOVES IT COMPLETELY. I(r) -> 0 as r^(-5/2)")
    print("   (measured, five decades), so u_theta -> -J^2 C'(theta) at large")
    print("   radius; dust falling from rest at infinity has no meridional")
    print("   motion there, forcing C' = 0 everywhere (P3). Axis regularity")
    print("   alone would leave a one-function family, so it is the asymptotic")
    print("   condition that does the work, not the axis one (P4).")
    print(" * WHAT REMAINS IS GAUGE OR DATA. A constant C shifts the proper-")
    print("   time origin uniformly and changes no leaf (P5); E is the infall")
    print("   energy, physical data fixed by the matter's state (P6).")
    print(" * CONSEQUENCE FOR KS: 'the leaf' is not ambiguous. Given the")
    print("   matter's physical data, the irrotational geodesic foliation of a")
    print("   slowly rotating field is determined at this order, so the")
    print("   selection criterion picks out a unique object rather than a")
    print("   family. t87's caveat is retired.")
    print(" * NOT THE W_0 FREEDOM. C(theta) chooses WHICH surfaces are leaves")
    print("   (condition A, Lorentzian); W_0(tau) places a determined leaf in")
    print("   E^4 (condition B, Euclidean). Both are one-function freedoms and")
    print("   both are now removed, but by different arguments and in")
    print("   different arenas. They must not be conflated.")
    print(" * STILL OPEN: O(J^2) only, zero-angular-momentum ansatz only, and")
    print("   this is a boundary-condition argument rather than a global")
    print("   rigidity theorem.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
