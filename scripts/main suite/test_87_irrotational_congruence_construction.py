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
test_87_irrotational_congruence_construction.py

TRACK 2a-OPEN, THE VORTICAL FRONTIER: CONSTRUCTING THE CONGRUENCE t85
GUARANTEES AND t86 COULD NOT FIND.

THE GAP THIS CLOSES. t85 proved that for geodesic dust the vorticity
propagation law is linear homogeneous in omega, so omega = 0 is an exact
invariant: a congruence set up irrotational stays irrotational. t86 then found
that in a rotating (Lense-Thirring) field the natural stationary candidate --
free-falling zero-angular-momentum dust with PURELY RADIAL motion -- is
irrotational only through O(J), acquiring omega ~ O(J^2) with sin^2(2theta)
structure. Those two results are consistent only if the genuinely irrotational
congruence at O(J^2) is some OTHER congruence, whose existence t85 guarantees
abstractly but which t86 did not exhibit. t86 recorded that gap as open. This
test closes it constructively.

THE CONSTRUCTION. Irrotationality is not something to be checked after the
fact; it can be built in. If the four-velocity is a gradient,
    u_a = -d_a S,
then du = 0 identically, so u ^ du = 0 and omega = 0 EXACTLY, at every order,
by Frobenius -- no expansion required. Imposing unit normalisation turns this
into the Hamilton-Jacobi equation
    g^ab d_a S d_b S = -1.
Any solution S generates an irrotational congruence, and that congruence is
automatically geodesic:
    u^b grad_b u_a = -u^b grad_b d_a S = -u^b grad_a d_b S
                   = u^b grad_a u_b = (1/2) grad_a (u.u) = (1/2) grad_a(-1) = 0,
using the symmetry of the Hessian of a scalar. So HJ delivers exactly what KS
needs: free dust (geodesic), unit timelike, and irrotational -- hence a
genuine matter proper-time foliation.

THE PHYSICAL CONTENT -- WHAT IRROTATIONALITY COSTS. Writing
S = -E t + W(r,theta) with zero angular momentum (d_phi S = 0), the HJ
equation separates order by order in J:
    O(J^0):   W0'(r)      = sqrt(E^2 - f) / f            [Schwarzschild infall]
    O(J^2):   d_r W2(r,th) = -2 E^2 sin^2(th) / (f^2 r^4 sqrt(E^2 - f))
so that  W2(r,theta) = -2 E^2 sin^2(theta) I(r),  I'(r) = 1/(f^2 r^4 sqrt(E^2-f)).
The consequence is that
    u_theta = -d_theta S = 2 E^2 J^2 sin(2 theta) I(r)  =/=  0.
THE IRROTATIONAL CONGRUENCE MUST DRIFT IN LATITUDE. Free dust cannot fall
purely radially in a rotating field and remain irrotational; at O(J^2) it
must acquire a meridional (polar) flow. That drift is precisely what cancels
the vorticity t86 measured, and it carries the matching sin(2 theta)
signature.

CHECKS:
  P1  THE HJ SOLUTION IS CORRECT. Substituting S = -E t + W0 + J^2 W2 into
      g^ab d_aS d_bS + 1 leaves a residual vanishing through O(J^2).
  P2  THE CONGRUENCE IS UNIT TIMELIKE through O(J^2) (u.u = -1), which is the
      same statement as P1 but computed from the metric side as a cross-check.
  P3  IT IS EXACTLY IRROTATIONAL -- the exterior derivative du vanishes
      COMPONENT BY COMPONENT, identically in r and theta, not merely to some
      order. In particular the (r,theta) component, which is the one that
      fails for the driftless congruence, cancels exactly.
  P4  THE DISCRIMINATING CONTRAST. The t86 driftless congruence (u_theta = 0)
      has du_(r,theta) =/= 0 at O(J^2): it is NOT a gradient, which is exactly
      why t86 measured omega ~ J^2. The two congruences are therefore
      genuinely different, and only the drifting one is irrotational.
  P5  THE DRIFT IS REAL AND HAS THE RIGHT STRUCTURE. u_theta ~ J^2 sin(2theta)
      is nonzero off-axis and off-equator, vanishing on the rotation axis and
      in the equatorial plane -- the same quadrupolar signature as t86's
      vorticity, as required if the drift is what cancels it.
  P6  MAGNITUDE. I(r) is evaluated in closed form for the marginally bound
      case E = 1 and the drift speed is quantified, confirming it is a tiny
      O(J^2) correction and not a large-scale reorganisation of the flow.
  P7  GEODESY, verified numerically by integrating the geodesic equation
      against the congruence's own four-velocity field.

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) The construction is
perturbative in J, carried through O(J^2); the exact strong-field rotating
case remains OPEN, and nothing here speaks to a/M ~ 1. (b) The integration
"constant" C(theta) left free by the r-integration is a genuine freedom -- it
relabels proper time on each latitude, i.e. chooses an initial slice. C = 0 is
taken throughout; a different choice shifts the drift by a divergence-free
piece without affecting irrotationality. (c) This exhibits AN irrotational
congruence, not a uniqueness statement. (d) It does not address whether the
resulting leaves are radial graphs -- at O(J) that is inherited from
Schwarzschild (t86 P5), and at O(J^2) the leaf geometry question raised in
t86 P7 is untouched here.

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

CONDITION (A), and the most KS-native test in the set. It does not measure a
vorticity and hope: it CONSTRUCTS the proper-time function S by solving
Hamilton-Jacobi and sets u_a = -d_a S, so the leaves are its level sets by
construction. Building the labelling function IS building the stack.
"""

import numpy as np
import sympy as sp
from scipy.integrate import quad

results = {}

print("=" * 74)
print("test_87_irrotational_congruence_construction.py")
print("constructing the O(J^2) irrotational geodesic dust congruence")
print("=" * 74)

t, r, th, ph = sp.symbols('t r theta phi', real=True)
M, J, E = sp.symbols('M J E', real=True, positive=True)
f = 1 - 2 * M / r

# Lense-Thirring metric
g = sp.zeros(4, 4)
g[0, 0] = -f
g[1, 1] = 1 / f
g[2, 2] = r**2
g[3, 3] = r**2 * sp.sin(th)**2
g[0, 3] = g[3, 0] = -2 * J * sp.sin(th)**2 / r
X = [t, r, th, ph]
ginv = sp.simplify(g.inv())

# ----------------------------------------------------------------------
print("\n[P1] THE HAMILTON-JACOBI SOLUTION")
print("-" * 74)

W0p = sp.sqrt(E**2 - f) / f                       # d_r W0
I = sp.Function('I')(r)                           # I'(r) = 1/(f^2 r^4 sqrt(E^2-f))
Ip = 1 / (f**2 * r**4 * sp.sqrt(E**2 - f))
W2 = -2 * E**2 * sp.sin(th)**2 * I                # W2(r,theta)

# S = -E t + W0(r) + J^2 W2(r,theta);  only derivatives of S are needed
dS = [sp.sympify(-E),
      sp.sympify(W0p + J**2 * sp.diff(W2, r)),
      sp.sympify(J**2 * sp.diff(W2, th)),
      sp.sympify(0)]
dS = [sp.simplify(sp.sympify(e).subs(sp.Derivative(I, r), Ip)) for e in dS]

print(f"    d_r W0 = {sp.simplify(W0p)}")
print(f"    d_r W2 = {sp.simplify(dS[1] - W0p).subs(J, 1)}   (coefficient of J^2)")
print(f"    d_th W2 = {sp.simplify(dS[2]).subs(J, 1)}   (coefficient of J^2)")

# HJ residual: g^ab d_aS d_bS + 1
hj = sum(ginv[i, j] * dS[i] * dS[j] for i in range(4) for j in range(4)) + 1
hj_s = sp.simplify(sp.series(sp.simplify(hj), J, 0, 3).removeO())
print(f"    HJ residual g^ab dS dS + 1, through O(J^2) = {sp.simplify(hj_s)}")
okP1 = sp.simplify(hj_s) == 0
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# ----------------------------------------------------------------------
print("\n[P2] THE CONGRUENCE IS UNIT TIMELIKE (metric-side cross-check)")
print("-" * 74)

u_dn = sp.Matrix([-dS[0], -dS[1], -dS[2], -dS[3]])
u_up = sp.simplify(ginv * u_dn)
norm = sp.simplify(sp.series(sp.simplify((u_up.T * g * u_up)[0]), J, 0, 3).removeO())
print(f"    u.u through O(J^2) = {norm}")
okP2 = sp.simplify(norm + 1) == 0
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
print("\n[P3] EXACTLY IRROTATIONAL: du = 0 COMPONENT BY COMPONENT")
print("-" * 74)

du = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        du[i, j] = sp.simplify(sp.diff(u_dn[j], X[i]) - sp.diff(u_dn[i], X[j]))
        du[i, j] = sp.simplify(du[i, j].subs(sp.Derivative(I, r), Ip))
print("    exterior derivative (du)_ij for the drifting congruence:")
allzero = True
for i in range(4):
    for j in range(i + 1, 4):
        e = sp.simplify(du[i, j])
        flag = "0" if e == 0 else str(e)
        if e != 0:
            allzero = False
        print(f"      (du)_({X[i]},{X[j]}) = {flag}")
print("    the (r,theta) component is the load-bearing one: d_r u_theta and")
print("    d_theta u_r are separately nonzero at O(J^2) and cancel exactly.")
dr_uth = sp.simplify(sp.diff(u_dn[2], r).subs(sp.Derivative(I, r), Ip))
dth_ur = sp.simplify(sp.diff(u_dn[1], th))
print(f"      d_r u_theta   = {sp.factor(sp.simplify(dr_uth))}")
print(f"      d_theta u_r   = {sp.factor(sp.simplify(dth_ur))}")
print(f"      difference    = {sp.simplify(dr_uth - dth_ur)}")
print("    du = 0 => u ^ du = 0 => omega = 0 EXACTLY, at all orders, not just")
print("    to the order the construction was carried out.")
okP3 = allzero
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
print("\n[P4] THE DISCRIMINATING CONTRAST: the driftless congruence is not closed")
print("-" * 74)

ur2 = sp.simplify((-1 - ginv[0, 0] * E**2) / ginv[1, 1])
u_r_flat = -sp.sqrt(ur2)                          # t86's purely radial infall
u_dn_flat = sp.Matrix([-E, u_r_flat, 0, 0])
du_rth_flat = sp.simplify(sp.diff(u_dn_flat[2], r) - sp.diff(u_dn_flat[1], th))
du_rth_flat_s = sp.simplify(sp.series(du_rth_flat, J, 0, 3).removeO())
print(f"    driftless: (du)_(r,theta) through O(J^2) =")
print(f"      {sp.factor(du_rth_flat_s)}")
vanishes_at_J0 = sp.simplify(du_rth_flat_s.subs(J, 0)) == 0
nonzero_J2 = sp.simplify(du_rth_flat_s) != 0
print(f"    vanishes at J = 0: {vanishes_at_J0}   nonzero at O(J^2): {nonzero_J2}")
print("    => the driftless congruence is NOT a gradient at O(J^2). That is")
print("       exactly why t86 measured omega ~ J^2 for it. The two congruences")
print("       are genuinely different objects; only the drifting one is")
print("       irrotational, and t85's theorem is satisfied by the latter.")
okP4 = bool(vanishes_at_J0) and bool(nonzero_J2)
print(f"    P4 {'PASS' if okP4 else 'FAIL'}")
results['P4'] = okP4

# ----------------------------------------------------------------------
print("\n[P5] THE DRIFT IS REAL AND QUADRUPOLAR")
print("-" * 74)

u_theta = sp.simplify(u_dn[2])
print(f"    u_theta = {sp.factor(u_theta)}")
coeff = sp.simplify(u_theta / (J**2 * I))
print(f"    u_theta / (J^2 I(r)) = {sp.simplify(sp.expand_trig(coeff))}")
is_sin2th = sp.simplify(sp.expand_trig(coeff) - 2 * E**2 * sp.sin(2 * th)) == 0
axis_zero = sp.simplify(u_theta.subs(th, 0)) == 0 and sp.simplify(u_theta.subs(th, sp.pi)) == 0
eq_zero = sp.simplify(u_theta.subs(th, sp.pi / 2)) == 0
peak = sp.simplify(sp.expand_trig(coeff).subs(th, sp.pi / 4))
print(f"    proportional to sin(2 theta): {is_sin2th}")
print(f"    vanishes on the axis (theta = 0, pi): {axis_zero}")
print(f"    vanishes in the equatorial plane (theta = pi/2): {eq_zero}")
print(f"    peaks at theta = pi/4, value {peak} * J^2 I(r)")
print("    => the SAME quadrupolar signature as t86's vorticity of the")
print("       driftless congruence (omega^2 ~ J^4 sin^2(2 theta)), as required")
print("       if this drift is what cancels that vorticity.")
okP5 = bool(is_sin2th) and bool(axis_zero) and bool(eq_zero)
print(f"    P5 {'PASS' if okP5 else 'FAIL'}")
results['P5'] = okP5

# ----------------------------------------------------------------------
print("\n[P6] MAGNITUDE OF THE DRIFT (marginally bound case E = 1)")
print("-" * 74)

# E = 1: E^2 - f = 2M/r, so I'(r) = 1 / ( (r-2M)^2 r^{3/2} sqrt(2M) )
Ip_E1 = sp.simplify(Ip.subs(E, 1))
print(f"    I'(r) at E=1 : {sp.simplify(Ip_E1)}")
print("    NOTE: sympy's closed-form antiderivative here is a Piecewise built")
print("    from logs with branch cuts inside the sampled range (it returns")
print("    complex values there, and `Piecewise((0,...)) == 0` is structurally")
print("    False -- the same family of trap as Float(0.0) == 0 in t85). The")
print("    integral is therefore taken by quadrature and validated against its")
print("    own integrand, which is both robust and sufficient.")

Ipf = sp.lambdify((r, M), Ip_E1, 'numpy')

# QUADRATURE, DONE PROPERLY. Integrating I' ~ r^(-7/2) over a semi-infinite
# range defeats adaptive quadrature (a first attempt to r = 1e6 returned
# garbage at small r). Substituting u = 1/r maps [r, inf) to the finite,
# smooth interval (0, 1/r]:
#     int_r^inf I'(s) ds  =  int_0^(1/r) u^2 / [ (1-2Mu)^2 sqrt(E^2-1+2Mu) ] du
# whose integrand vanishes as u^(3/2) at the origin and is regular for r > 2M.
def _integrand_u(u, Mv=1.0, Ev=1.0):
    return u**2 / ((1 - 2 * Mv * u)**2 * np.sqrt(Ev**2 - 1 + 2 * Mv * u))


def I_num(rr, Mv=1.0, Ev=1.0):
    """I(r) = -int_r^inf I'(s) ds, normalised so that I -> 0 at large radius."""
    val, _ = quad(_integrand_u, 0.0, 1.0 / rr, args=(Mv, Ev), limit=200)
    return -val


# validate: d/dr of the quadrature must reproduce the integrand
dchk = []
for rr in [6.0, 12.0, 40.0]:
    h = 1e-5 * rr
    num = (I_num(rr + h) - I_num(rr - h)) / (2 * h)
    ana = float(Ipf(rr, 1.0))
    dchk.append(abs(num - ana) / abs(ana))
    print(f"      r={rr:5.1f}: d/dr I_quad = {num:.8e}, integrand = {ana:.8e}, "
          f"rel.err {dchk[-1]:.2e}")
integral_ok = max(dchk) < 1e-6

print(f"    {'r/M':>6s} {'I(r)':>14s} {'u_theta/J^2':>15s} {'v_drift/c per J^2':>20s}")
mags = []
for rr in [6.0, 10.0, 30.0, 100.0]:
    Ival = I_num(rr)
    uth = 2.0 * np.sin(2 * (np.pi / 4)) * Ival        # E = 1, theta = pi/4
    v = abs(uth) / rr**2                              # v^theta ~ u_theta / r^2
    mags.append(abs(v))
    print(f"    {rr:6.1f} {Ival:14.4e} {uth:15.4e} {v:20.4e}")
print("    (units G = c = M = 1; multiply by J^2 in the same units)")
print("    => the drift is a small O(J^2) correction falling off rapidly with")
print("       radius: a perturbative meridional flow, not a reorganisation of")
print("       the infall.")
okP6 = integral_ok and all(m > 0 for m in mags) and mags[0] > mags[-1]
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
print("\n[P7] GEODESY (numerical check of the analytic argument)")
print("-" * 74)

# a_mu = u^b grad_b u_mu ; for u_a = -d_a S with HJ satisfied this vanishes
# identically. Verified here numerically on a field built from quadrature
# (avoiding the branch-cut problems of the symbolic antiderivative).
MV, EV, JV = 1.0, 1.0, 1e-3

W0p_f = sp.lambdify((r, M, E), W0p, 'numpy')
dW0p_f = sp.lambdify((r, M, E), sp.diff(W0p, r), 'numpy')
ginv_f = sp.lambdify((r, th, M, J), ginv, 'numpy')

Gam = [[[0] * 4 for _ in range(4)] for _ in range(4)]
for lam in range(4):
    for mu in range(4):
        for nu in range(mu, 4):
            expr = 0
            for sig in range(4):
                expr += ginv[lam, sig] * (sp.diff(g[sig, mu], X[nu])
                                          + sp.diff(g[sig, nu], X[mu])
                                          - sp.diff(g[mu, nu], X[sig]))
            expr = sp.simplify(sp.Rational(1, 2) * expr)
            Gam[lam][mu][nu] = Gam[lam][nu][mu] = expr
Gam_f = [[[sp.lambdify((r, th, M, J), Gam[l][m][n], 'numpy')
           for n in range(4)] for m in range(4)] for l in range(4)]


def u_dn_num(rr, tt):
    """covariant four-velocity of the drifting congruence, to O(J^2)"""
    ut = EV
    ur = -(W0p_f(rr, MV, EV) - 2 * EV**2 * JV**2 * np.sin(tt)**2 * Ipf(rr, MV))
    uth = 2 * EV**2 * JV**2 * np.sin(2 * tt) * I_num(rr, MV)
    return np.array([-ut, ur, uth, 0.0])


acc_max = 0.0
for rr in [8.0, 15.0, 40.0]:
    for tt in [0.6, 1.0, 1.3]:
        ud = u_dn_num(rr, tt)
        gi = np.array(ginv_f(rr, tt, MV, JV), dtype=float)
        uu = gi @ ud
        hr, ht = 1e-5 * rr, 1e-5
        # partial derivatives of u_mu by central differences (r and theta only)
        dU = np.zeros((4, 4))
        dU[1, :] = (u_dn_num(rr + hr, tt) - u_dn_num(rr - hr, tt)) / (2 * hr)
        dU[2, :] = (u_dn_num(rr, tt + ht) - u_dn_num(rr, tt - ht)) / (2 * ht)
        a = np.zeros(4)
        for mu in range(4):
            s = sum(uu[nu] * dU[nu, mu] for nu in range(4))
            for nu in range(4):
                for lam in range(4):
                    s -= uu[nu] * float(Gam_f[lam][nu][mu](rr, tt, MV, JV)) * ud[lam]
            a[mu] = s
        acc_max = max(acc_max, np.max(np.abs(a)))
print(f"    max |a_mu| over sampled (r, theta), M=E=1, J={JV:g} : {acc_max:.3e}")
print("    (analytically zero: u^b grad_b u_a = (1/2) grad_a (u.u) = 0 for any")
print("     gradient field satisfying HJ; this confirms the implementation)")
okP7 = acc_max < 1e-6
print(f"    P7 {'PASS' if okP7 else 'FAIL'}")
results['P7'] = okP7

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT (KS picture): the gap t86 left open is now CLOSED")
    print("constructively.")
    print(" * THE CONGRUENCE EXISTS AND IS EXHIBITED. Solving Hamilton-Jacobi in")
    print("   the rotating field gives u_a = -d_a S with du = 0 component by")
    print("   component (P3): irrotational EXACTLY, at all orders, not merely to")
    print("   the order of construction; unit timelike (P2); and geodesic, hence")
    print("   free dust (P7). This is precisely the object t85's conservation")
    print("   theorem guaranteed abstractly and t86 could not produce.")
    print(" * WHAT IRROTATIONALITY COSTS: A MERIDIONAL DRIFT. Free dust cannot")
    print("   fall purely radially in a rotating field and stay irrotational. At")
    print("   O(J^2) it must drift in latitude, u_theta ~ 2 E^2 J^2 sin(2theta)")
    print("   I(r) (P5) -- vanishing on the axis and in the equatorial plane,")
    print("   peaking at 45 degrees. The magnitude is a small perturbative flow")
    print("   falling off rapidly with radius (P6).")
    print(" * THE TWO RESULTS ARE NOW RECONCILED. t86's driftless congruence is")
    print("   demonstrably not a gradient at O(J^2) (P4), which is exactly why it")
    print("   carried omega ~ J^2; the drift here cancels that vorticity, and")
    print("   carries the matching sin(2theta) signature. There was never a")
    print("   conflict with t85 -- only a missing construction.")
    print(" * CONSEQUENCE FOR KS: the leaf survives as a genuine MATTER proper-")
    print("   time foliation to O(J^2), one order beyond what t86 established.")
    print("   The cosmic congruence threading a rotating region is not merely")
    print("   permitted by a conservation theorem; it is explicitly constructed.")
    print(" * STILL OPEN, UNCHANGED: the construction is perturbative in J, so")
    print("   the strong-field rotating regime remains untouched; C(theta) is a")
    print("   genuine initial-slice freedom, fixed to zero here; uniqueness is")
    print("   not claimed; and whether the O(J^2) LEAVES are radial graphs is a")
    print("   separate question left open at t86 P7.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
