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
test_85_vortical_foliation.py

TRACK 2a-OPEN, THE VORTICAL FRONTIER: THE CRITERION AND ITS CONTROLS.
KS PICTURE: the leaf IS the matter proper-time level set. That object exists
only if the matter four-velocity is hypersurface-orthogonal (Frobenius). So
the vortical question -- "can rotating matter carry a leaf?" -- is a vorticity
question, and nothing else. This test builds the instrument, proves it fails
on the cases it must fail on, and establishes why local rotation is not fatal
to the framework.

CORRECTION LINEAGE (recorded, per programme discipline). A July 2026
exploratory probe (external, not archived) reported "no kinematic obstruction"
to differential rotation. Its residual was a least-squares fit of a
2/3-parameter polynomial stacking ansatz Om_st(s) = a + b s^2 (+ c s^4) to a
matter profile Om_mat(s) = Om0 (1 - alpha s^2). That fit has the exact
algebraic solution a = Om0, b = -Om0 alpha (c = 0), so its residual vanishes
identically for EVERY (Om0, alpha) before any geometry is considered; the
leaf construction in that probe was a zeros() placeholder and never entered
the residual. P4 below reproduces that vanishing residual side by side with
the true criterion, so the conflation cannot recur silently.

SETUP (Part A). Minkowski in cylindrical coordinates (t, r, phi, z),
g = diag(-1, 1, r^2, 1). Stationary axisymmetric rotating congruence
    u = gamma ( d_t + Omega(r) d_phi ),   gamma = 1/sqrt(1 - r^2 Omega^2),
subluminal for r*Omega < 1. Vorticity tensor
    omega_ab = h^m_a h^n_b  d_[m u_n],     h_ab = g_ab + u_a u_b,
Christoffels cancelling in the antisymmetrisation. Independent route: the
Frobenius 1-form test u ^ du = 0.

KEY RESULT (both routes):
    omega^2 = (r Omega' + 2 Omega)^2 / [ 4 (1 - r^2 Omega^2)^2 ]
    omega = 0  <=>  d/dr (r^2 Omega) = 0  <=>  Omega = C / r^2,
i.e. EXACTLY the potential (irrotational) vortex. Rigid rotation is NOT
hypersurface-orthogonal. NOTE: this is a re-derivation of a standard result,
used here as the correct instrument; no novelty is claimed for it.

THREADING (Part D). Local rotation does not destroy the cosmic leaf, because
the leaf is the COSMIC congruence's proper-time foliation, not a rotating
body's rest frame. The supporting fact is the relativistic vorticity
propagation law for a geodesic congruence,
    omega-dot^a = -(2/3) theta omega^a + sigma^a_b omega^b + (1/2) curl(acc)^a,
which for dust (acc = 0) is LINEAR HOMOGENEOUS in omega: omega = 0 is an exact
invariant. An irrotational dust congruence stays irrotational for all time,
whatever rotating structure forms within it. The hypothesis is load-bearing:
with pressure, curl(acc) != 0 sources vorticity from zero (P6).

CHECKS:
  P1  The two derivations of omega agree symbolically (tensor route vs
      Frobenius u ^ du), and the vanishing locus is d/dr(r^2 Omega) = 0.
  P2  CONTROLS -- the instrument must fail where it should: rigid rotation
      (Omega = const) NOT hypersurface-orthogonal; potential vortex
      (Omega = C/r^2) hypersurface-orthogonal to machine precision; static
      (Omega = 0) hypersurface-orthogonal. A test that passes rigid rotation
      is broken.
  P3  REGRESSION GUARD -- the fitted family Om0(1 - alpha s^2) has
      |omega| = O(Om0) at every sampled radius, for every (Om0, alpha) with
      Om0 != 0; and Om0(1-alpha s^2) = C/r^2 has no nonzero solution, so no
      member of that family is hypersurface-orthogonal.
  P4  TAUTOLOGY GUARD -- the polynomial stacking residual and the vorticity
      are computed on the same configurations: residual ~ 1e-27 while
      |omega| ~ 1e-1 simultaneously. A fit residual is not a foliation
      criterion.
  P5  THREADING -- geodesic vorticity propagation: omega(0) = 0 stays exactly
      0 (invariant manifold), and omega(0) != 0 decays as a^-2 for dust in a
      matter-dominated background (the standard scaling).
  P6  CAVEAT IS REAL -- with a curl(acceleration) source switched on,
      vorticity grows from exactly zero, so the "dust/geodesic" hypothesis in
      P5 is load-bearing and is not silently assumed.
  P7  EXACT-SOLUTION CONTROL -- Goedel rotating dust has omega != 0 computed
      directly from its metric, confirming the instrument on a known exact
      rotating solution (and noting Goedel is already excluded by the Paper
      III causality filter, independently of vorticity).

SCOPE -- WHAT THIS TEST DOES *NOT* ESTABLISH. (a) Part A is the flat-space
stationary axisymmetric ansatz; the curved-space generalisation with frame
dragging is not computed here. (b) The strong-field nonlinear vortical
foliation remains OPEN. (c) The angular structure of the placement slip for
vortical matter (cf. t84 for the spherical case) remains OPEN. This test
establishes the criterion, its controls, and the threading theorem for dust --
not a general vortical realizability result.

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

CONDITION (A). This test is foliation existence, a question about whether the
configuration is WRITABLE as a leaf-stack -- Frobenius integrability of the
matter rest-frame distribution. It is not a claim that anything rotates in the
Euclidean bulk: vorticity here is an integrability obstruction, computed by
exterior calculus on a 1-form, with no time parameter anywhere. In E4 terms,
rotation appears as a twisting of the matter threads through the stack that
obstructs the EXISTENCE of a consistent stack.
"""

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

TOL_ZERO = 1e-12
results = {}

print("=" * 74)
print("test_85_vortical_foliation.py -- the vortical criterion and its controls")
print("=" * 74)

# ----------------------------------------------------------------------
# P1 -- the criterion, two independent symbolic derivations
# ----------------------------------------------------------------------
print("\n[P1] THE CRITERION: two independent derivations of the vorticity")
print("-" * 74)

t, r, ph, z = sp.symbols('t r phi z', real=True)
Om = sp.Function('Omega', real=True)(r)

g = sp.diag(-1, 1, r**2, 1)
X = [t, r, ph, z]
gam = 1 / sp.sqrt(1 - r**2 * Om**2)
u_up = sp.Matrix([gam, 0, gam * Om, 0])
u_dn = sp.simplify(g * u_up)

norm = sp.simplify((u_up.T * g * u_up)[0])
ok_norm = sp.simplify(norm + 1) == 0
print(f"    u.u = {norm}   (unit timelike)   {'OK' if ok_norm else 'FAIL'}")

# route 1: vorticity tensor omega_ab = h^m_a h^n_b d_[m u_n]
h_dn = sp.simplify(g + u_dn * u_dn.T)
h_mix = sp.simplify(g.inv() * h_dn)            # h^a_b
du = sp.zeros(4, 4)
for a_ in range(4):
    for b_ in range(4):
        du[a_, b_] = sp.Rational(1, 2) * (sp.diff(u_dn[b_], X[a_])
                                          - sp.diff(u_dn[a_], X[b_]))
om_dn = sp.simplify(h_mix.T * du * h_mix)
ginv = g.inv()
om_up = sp.simplify(ginv * om_dn * ginv.T)
om2_tensor = sp.simplify(sp.factor(
    sp.Rational(1, 2) * sum(om_dn[a_, b_] * om_up[a_, b_]
                            for a_ in range(4) for b_ in range(4))))

# route 2: Frobenius u ^ du.  u = gamma(-dt + A dphi), A = r^2 Omega.
# gamma drops out (same 1-form twice); u ^ du = -gamma^2 A'(r) dt^dr^dphi.
A = r**2 * Om
frob_coeff = sp.simplify(-gam**2 * sp.diff(A, r))

# AGREEMENT TEST. Both routes must vanish on the same locus. The naive
# "is the ratio constant?" test is WRONG here (the ratio is 1/r^2, which is
# non-constant but nowhere zero on r>0) -- it produced a false FAIL on first
# run. Correct test: divide each by the candidate common factor F = d/dr(r^2 Om)
# and check (i) the quotient no longer contains Omega', so F captured all the
# Omega'-dependence, and (ii) the quotient is nonvanishing on the physical
# domain r>0, r|Omega|<1. Then each expression vanishes iff F does.
F = sp.simplify(sp.diff(A, r))
q1 = sp.simplify(om2_tensor / F**2)
q2 = sp.simplify(frob_coeff**2 / F**2)
no_deriv = (not q1.has(sp.Derivative(Om, r))) and (not q2.has(sp.Derivative(Om, r)))

# quotients nonvanishing on a sample of the physical domain
q1f = sp.lambdify((r, Om), q1, 'numpy')
q2f = sp.lambdify((r, Om), q2, 'numpy')
rs_chk = np.linspace(0.05, 3.0, 40)
q_pos = True
for rr_ in rs_chk:
    for Om_ in [0.0, 0.1, 0.3, -0.25]:
        if abs(rr_ * Om_) >= 0.999:
            continue
        if not (abs(q1f(rr_, Om_)) > 1e-30 and abs(q2f(rr_, Om_)) > 1e-30):
            q_pos = False

# independent numeric cross-check: zero/nonzero agreement at random points
rng = np.random.default_rng(85)
om2f = sp.lambdify((r, Om, sp.Derivative(Om, r)), om2_tensor, 'numpy')
frobf = sp.lambdify((r, Om, sp.Derivative(Om, r)), frob_coeff, 'numpy')
agree = True
for _ in range(400):
    rr_ = rng.uniform(0.05, 3.0)
    Om_ = rng.uniform(-0.3, 0.3)
    if abs(rr_ * Om_) >= 0.9:
        continue
    dOm_ = rng.uniform(-1.0, 1.0)
    z1 = abs(om2f(rr_, Om_, dOm_)) < 1e-24
    z2 = abs(frobf(rr_, Om_, dOm_)) < 1e-12
    if z1 != z2:
        agree = False
# and force the shared zero: dOmega = -2 Omega / r  (i.e. F = 0)
for _ in range(50):
    rr_ = rng.uniform(0.05, 3.0)
    Om_ = rng.uniform(-0.3, 0.3)
    dOm_ = -2.0 * Om_ / rr_
    if not (abs(om2f(rr_, Om_, dOm_)) < 1e-24 and abs(frobf(rr_, Om_, dOm_)) < 1e-12):
        agree = False

print(f"    route 1 (vorticity tensor)  omega^2 = {om2_tensor}")
print(f"    route 2 (Frobenius u^du)    coeff   = {sp.factor(frob_coeff)}")
print(f"    common factor F = d/dr(r^2 Omega) = {sp.factor(F)}")
print(f"    omega^2 / F^2 = {q1}   (no Omega' dependence: {not q1.has(sp.Derivative(Om, r))})")
print(f"    frob^2  / F^2 = {q2}   (no Omega' dependence: {not q2.has(sp.Derivative(Om, r))})")
print(f"    quotients nonvanishing on physical domain: {q_pos}")
print(f"    numeric zero/nonzero agreement over 450 random points: {agree}")

print(f"    vanishing condition: d/dr(r^2 Omega) = {sp.factor(F)} = 0")
print("      => Omega = C/r^2 : the potential (irrotational) vortex")

okP1 = bool(ok_norm) and no_deriv and q_pos and agree
print(f"    P1 {'PASS' if okP1 else 'FAIL'}")
results['P1'] = okP1

# numeric vorticity function from the symbolic result
_Omf, _dOmf = sp.symbols('Omf dOmf', real=True)
om_expr = sp.sqrt(sp.simplify(om2_tensor.subs(
    {sp.Derivative(Om, r): _dOmf, Om: _Omf})))
omega_num = sp.lambdify((r, _Omf, _dOmf), om_expr, 'numpy')


def subluminal(rr, Omega):
    """the congruence is timelike only for r|Omega| < 1 (gamma real)"""
    return np.abs(rr * Omega) < 1.0


def vorticity(rr, Omega, dOmega):
    """|omega| for the stationary axisymmetric congruence.

    DOMAIN GUARD (added after the mutation harness flagged it): outside
    r|Omega| < 1 the four-velocity is not timelike and gamma is imaginary,
    so the expression is meaningless rather than merely large -- naive
    evaluation there returns a SMALL number, which would read as "nearly
    hypersurface-orthogonal". Reject instead of scoring.
    """
    if not np.all(subluminal(rr, Omega)):
        return np.nan
    return np.abs(omega_num(rr, Omega, dOmega))


# ----------------------------------------------------------------------
# P2 -- controls: the instrument must fail where it should
# ----------------------------------------------------------------------
print("\n[P2] CONTROLS: the instrument must FAIL on rigid rotation")
print("-" * 74)

rg = np.linspace(0.30, 0.90, 25)


def om_profile(Omfun, dOmfun, grid=rg):
    return np.array([vorticity(rr, Omfun(rr), dOmfun(rr)) for rr in grid])


ctrl = {}
ctrl['static      Omega=0'] = om_profile(lambda x: 0.0, lambda x: 0.0)
ctrl['rigid       Omega=0.15'] = om_profile(lambda x: 0.15, lambda x: 0.0)
ctrl['rigid       Omega=0.40'] = om_profile(lambda x: 0.40, lambda x: 0.0)
C = 0.05
ctrl['potential   Omega=C/r^2'] = om_profile(lambda x: C / x**2,
                                             lambda x: -2 * C / x**3)

for k, v in ctrl.items():
    print(f"    {k:26s} max|omega| = {v.max():.3e}")

# domain guard: superluminal input must be REJECTED, not scored. Naive
# evaluation at r|Omega|>1 returns a small number that would misread as
# "nearly HSO" (caught by the mutation harness).
sup = vorticity(np.array([2.0]), 1e6, 0.0)
guard_ok = bool(np.all(np.isnan(sup)))
print(f"    superluminal input (r|Omega|>1) rejected as out of domain: {guard_ok}")

okP2 = (ctrl['static      Omega=0'].max() < TOL_ZERO and
        ctrl['potential   Omega=C/r^2'].max() < 1e-14 and
        ctrl['rigid       Omega=0.15'].min() > 1e-3 and
        ctrl['rigid       Omega=0.40'].min() > 1e-3 and
        guard_ok)
print("    expected: static ~0, potential ~0, rigid STRICTLY NONZERO")
print(f"    P2 {'PASS' if okP2 else 'FAIL'}")
results['P2'] = okP2

# ----------------------------------------------------------------------
# P3 -- regression guard on the fitted family
# ----------------------------------------------------------------------
print("\n[P3] REGRESSION GUARD: the polynomial-fit family is not HSO")
print("-" * 74)

r_min, r_max = 0.15, 1.0


def Om_fam(rr, Om0, al):
    s = (rr - r_min) / (r_max - r_min)
    return Om0 * (1.0 - al * s**2)


def dOm_fam(rr, Om0, al):
    s = (rr - r_min) / (r_max - r_min)
    return Om0 * (-2.0 * al * s) / (r_max - r_min)


print(f"    {'alpha':>6s} {'Omega0':>7s} {'min|omega|':>12s} {'max|omega|':>12s}   verdict")
famrows = []
for al in [0.0, 0.5, 1.0]:
    for Om0 in [0.05, 0.15]:
        w = np.array([vorticity(rr, Om_fam(rr, Om0, al), dOm_fam(rr, Om0, al))
                      for rr in rg])
        famrows.append(w)
        v = "HSO" if w.max() < TOL_ZERO else "NOT HSO"
        print(f"    {al:6.1f} {Om0:7.3f} {w.min():12.4e} {w.max():12.4e}   {v}")

# and: does the family contain a potential vortex? Om0(1-alpha s^2) = C/r^2
rr_s = sp.symbols('rr', positive=True)
Om0_s, al_s, C_s = sp.symbols('Om0 alpha C', real=True)
s_s = (rr_s - r_min) / (r_max - r_min)
eq = sp.expand(sp.together(rr_s**2 * Om0_s * (1 - al_s * s_s**2) - C_s))
poly = sp.Poly(eq, rr_s)
# require all rr-dependent coefficients to vanish => forces Om0 = 0
coeffs_r = [c for c, m in zip(poly.all_coeffs(), range(poly.degree(), -1, -1)) if m > 0]
sol = sp.solve(coeffs_r, [Om0_s, al_s], dict=True)
# TRAP (house-known, cf. the test_60 sympy false-negative in the code audit):
# sympy.Float(0.0) == 0 evaluates to False -- structural, not numeric,
# equality. This produced a false FAIL on first run. Use .is_zero.
forces_zero = bool(sol) and all(
    (lambda v: v is not None and bool(sp.sympify(v).is_zero))(s.get(Om0_s, None))
    for s in sol)
print(f"    solving Om0(1-alpha s^2) = C/r^2 identically in r -> {sol}")
print(f"    forces Om0 = 0 (no nontrivial member is HSO): {forces_zero}")

okP3 = all(w.min() > 1e-4 for w in famrows) and bool(forces_zero)
print(f"    P3 {'PASS' if okP3 else 'FAIL'}")
results['P3'] = okP3

# ----------------------------------------------------------------------
# P4 -- tautology guard: fit residual vs the real criterion, side by side
# ----------------------------------------------------------------------
print("\n[P4] TAUTOLOGY GUARD: fit residual is NOT a foliation criterion")
print("-" * 74)


def stacking_residual(Om0, al, npar=2):
    """the polynomial stacking fit of the July 2026 probe, reproduced"""
    grid = np.linspace(0.30, 0.90, 8)

    def cost(x):
        acc = 0.0
        for rr in grid:
            s = (rr - r_min) / (r_max - r_min)
            m = x[0] + x[1] * s**2 + (x[2] * s**4 if npar == 3 else 0.0)
            acc += (m - Om_fam(rr, Om0, al))**2
        return acc / len(grid)

    res = minimize(cost, np.zeros(npar), method='Nelder-Mead',
                   options={'xatol': 1e-13, 'fatol': 1e-18, 'maxiter': 40000})
    return res.fun


print(f"    {'alpha':>6s} {'Omega0':>7s} {'fit residual':>14s} {'max|omega|':>12s}   "
      f"{'fit says':>9s} {'truth':>9s}")
conflict = []
for al in [0.0, 0.5, 1.0]:
    for Om0 in [0.05, 0.15]:
        fit = stacking_residual(Om0, al)
        w = max(vorticity(rr, Om_fam(rr, Om0, al), dOm_fam(rr, Om0, al))
                for rr in rg)
        conflict.append((fit, w))
        print(f"    {al:6.1f} {Om0:7.3f} {fit:14.3e} {w:12.4e}   "
              f"{'no obstr':>9s} {'NOT HSO':>9s}")
okP4 = all(f < 1e-16 and w > 1e-4 for f, w in conflict)
print("    every row: residual at machine zero WHILE vorticity is order Omega")
print(f"    P4 {'PASS' if okP4 else 'FAIL'}  (PASS = the conflation is demonstrated)")
results['P4'] = okP4

# ----------------------------------------------------------------------
# P5 -- threading: omega = 0 is an exact invariant for geodesic dust
# ----------------------------------------------------------------------
print("\n[P5] THREADING: irrotational dust stays irrotational")
print("-" * 74)

# symbolic: RHS homogeneous in omega when acceleration = 0
w_s, th_s, sig_s, curl_s = sp.symbols('omega theta sigma curlacc', real=True)
rhs = -sp.Rational(2, 3) * th_s * w_s + sig_s * w_s + sp.Rational(1, 2) * curl_s
rhs_geo = rhs.subs(curl_s, 0)
homog = sp.simplify(rhs_geo.subs(w_s, 0)) == 0
print(f"    omega-dot = {rhs}")
print(f"    geodesic (curl acc = 0): {rhs_geo};  vanishes at omega=0: {homog}")


def evolve(w0, source=0.0, t0=1.0, t1=50.0):
    """matter-dominated background: a ~ t^(2/3), H = 2/(3t), theta = 3H"""
    def f(tt, y):
        H = 2.0 / (3.0 * tt)
        return [-2.0 * H * y[0] + source]
    return solve_ivp(f, (t0, t1), [w0], rtol=1e-12, atol=1e-30,
                     dense_output=True, method='DOP853')


sol0 = evolve(0.0)
w_end0 = abs(sol0.y[0, -1])
print(f"    omega(0) = 0      -> omega(t_end) = {w_end0:.3e}   (exact invariant)")

w0 = 1e-3
solw = evolve(w0)
a_ratio = (50.0 / 1.0)**(2.0 / 3.0)
pred = w0 / a_ratio**2
got = solw.y[0, -1]
rel = abs(got - pred) / pred
print(f"    omega(0) = {w0:.0e}  -> omega(t_end) = {got:.6e}, "
      f"a^-2 prediction {pred:.6e}, rel.err {rel:.2e}")

okP5 = bool(homog) and w_end0 < 1e-290 and rel < 1e-6
print(f"    P5 {'PASS' if okP5 else 'FAIL'}")
results['P5'] = okP5

# ----------------------------------------------------------------------
# P6 -- the caveat is real: pressure sources vorticity from zero
# ----------------------------------------------------------------------
print("\n[P6] CAVEAT: with curl(acceleration) != 0, vorticity grows from zero")
print("-" * 74)

sol_src = evolve(0.0, source=1e-6)
w_src = abs(sol_src.y[0, -1])
print(f"    omega(0) = 0, curl(acc)/2 = 1e-6 -> omega(t_end) = {w_src:.3e}")
okP6 = w_src > 1e-9
print("    => the dust/geodesic hypothesis in P5 is load-bearing, not cosmetic")
print(f"    P6 {'PASS' if okP6 else 'FAIL'}")
results['P6'] = okP6

# ----------------------------------------------------------------------
# P7 -- exact-solution control: Goedel rotating dust
# ----------------------------------------------------------------------
print("\n[P7] EXACT-SOLUTION CONTROL: Goedel rotating dust has omega != 0")
print("-" * 74)

aG = sp.symbols('a_G', positive=True)
xg, yg, zg, tg = sp.symbols('x y z t', real=True)
# ds^2 = a^2[ -(dt + e^x dz)^2 + dx^2 + (1/2) e^{2x} dz^2 + dy^2 ]
E = sp.exp(xg)
gG = sp.zeros(4, 4)
gG[0, 0] = -aG**2
gG[0, 3] = gG[3, 0] = -aG**2 * E
gG[3, 3] = aG**2 * (-E**2 + sp.Rational(1, 2) * E**2)
gG[1, 1] = aG**2
gG[2, 2] = aG**2
XG = [tg, xg, yg, zg]

uG_up = sp.Matrix([1 / aG, 0, 0, 0])
uG_dn = sp.simplify(gG * uG_up)
normG = sp.simplify((uG_up.T * gG * uG_up)[0])
hG = sp.simplify(gG + uG_dn * uG_dn.T)
hG_mix = sp.simplify(gG.inv() * hG)
duG = sp.zeros(4, 4)
for a_ in range(4):
    for b_ in range(4):
        duG[a_, b_] = sp.Rational(1, 2) * (sp.diff(uG_dn[b_], XG[a_])
                                           - sp.diff(uG_dn[a_], XG[b_]))
omG_dn = sp.simplify(hG_mix.T * duG * hG_mix)
gGinv = gG.inv()
omG_up = sp.simplify(gGinv * omG_dn * gGinv.T)
om2G = sp.simplify(sp.Rational(1, 2) * sum(omG_dn[a_, b_] * omG_up[a_, b_]
                                           for a_ in range(4) for b_ in range(4)))
omG = sp.simplify(sp.sqrt(om2G))
print(f"    Goedel u.u = {normG}   (unit timelike)")
print(f"    |omega|_Goedel = {omG}   (constant, nonzero)")
okP7 = sp.simplify(normG + 1) == 0 and sp.simplify(om2G) != 0
print("    NOTE: Goedel is independently excluded by the Paper III causality")
print("    filter (CTCs); this is a control on the instrument, not a new result.")
print(f"    P7 {'PASS' if okP7 else 'FAIL'}")
results['P7'] = okP7

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
allpass = all(results.values())
for k in sorted(results):
    print(f"    {k}: {'PASS' if results[k] else 'FAIL'}")
print("=" * 74)
if allpass:
    print("VERDICT (KS picture): the vortical question is a FROBENIUS question.")
    print(" * THE CRITERION: omega^2 = (r Omega' + 2 Omega)^2 / [4(1-r^2Omega^2)^2],")
    print("   derived two independent ways (P1). A rotating congruence carries a")
    print("   leaf iff d/dr(r^2 Omega) = 0, i.e. iff it is the potential vortex.")
    print("   Rigid rotation does NOT (P2). This is a standard result, adopted")
    print("   here as the correct instrument; no novelty is claimed for it.")
    print(" * THE GUARD: a polynomial stacking residual can sit at machine zero")
    print("   while the vorticity is order Omega (P4). Fit residuals are not")
    print("   foliation criteria; the July 2026 'no obstruction' reading is")
    print("   excluded by construction, not by assertion.")
    print(" * WHY LOCAL ROTATION IS NOT FATAL: for geodesic dust the vorticity")
    print("   propagation is linear homogeneous in omega, so omega = 0 is an")
    print("   exact invariant (P5) -- an irrotational cosmic congruence stays")
    print("   irrotational whatever rotating structure forms within it. The leaf")
    print("   is the cosmic congruence's proper-time foliation; a spinning body")
    print("   is structure WITHIN a leaf, not a leaf of its own. The hypothesis")
    print("   is load-bearing: pressure sources vorticity from zero (P6).")
    print(" * STILL OPEN, UNCHANGED: the strong-field nonlinear vortical")
    print("   foliation, and the angular structure of the placement slip for")
    print("   vortical matter (t84 gives the spherical case only). This test")
    print("   sharpens the frontier and supplies its instrument; it does not")
    print("   close it.")
else:
    print("VERDICT: one or more checks FAILED -- see the P-lines above.")
