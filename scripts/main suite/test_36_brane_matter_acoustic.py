#!/usr/bin/env python3
"""
test_36_brane_matter_acoustic.py
================================
KO programme, June 2026. The sharpened target from test 35: write a brane
MATTER field (the geometric Nambu-Goto action was empty, codim-0) and ask
whether its fluctuations + the advance flow yield an effective acoustic
LORENTZIAN metric with signal speed c_s = c -- i.e. whether Wick emerges.

STANDARD RESULT (Unruh 1981, analog gravity): sound in an irrotational
barotropic fluid obeys the massless wave equation on a Lorentzian acoustic
metric. The Lorentzian signature requires TWO ingredients:
  (i)  the medium's own dynamics are already HYPERBOLIC in a genuine time
       (Euler + continuity in Newtonian time t give d_t^2 - c_s^2 grad^2);
  (ii) a background flow v that is a SPATIAL velocity, transverse to t,
       which tilts/drags the sound cones.

KO has NEITHER in the required form, and this script shows it:
  A [sympy] a matter field on the Euclidean substrate E^4 obeys an
    ELLIPTIC equation (Laplace): no propagation, evanescent dispersion
    k_w = +- i|k|. Declaring w = ct 'time' does not change this.
  B [sympy] the most general 2nd-order operator built from the Euclidean
    metric + the advance flow U = c w-hat is (alpha+beta c^2) d_w^2 +
    alpha grad_x^2. The advance (being PARALLEL to the would-be time w)
    can only rescale the d_w^2 term; flipping the relative sign to get a
    Lorentzian wave operator requires choosing beta < -alpha/c^2 -- which
    is NOT forced by anything, i.e. it is imposing Wick by hand. (In the
    fluid case the analogous sign IS forced -- but by Euler+continuity in
    a pre-existing Newtonian time, which KO does not have.)
  C [sympy] the brane as a physical surface: its static (Euclidean) shape
    obeys the minimal-surface equation -> linearised Laplace (elliptic).
    The membrane WAVE equation d_t^2 phi = c_s^2 grad^2 phi needs Newtonian
    inertia (F = m a) in a genuine time -- absent when w is spatial.

CONCLUSION: the acoustic / local-dynamical route to Lorentzian signature is
BLOCKED for KO, because the advance is parallel to the time direction
(zero transverse flow) and the substrate is elliptic (no intrinsic
hyperbolic medium equation). Wick is therefore a PRIMITIVE postulate, not
a free consequence -- as it is in the cousin frameworks (CDT builds
causality in by hand; thermal/Matsubara IS the analytic continuation;
Jacobson presupposes Rindler/Lorentzian horizons). A valuable no-go.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic] Euclidean Laplace dispersion -k_w^2 - k^2 = 0 yields imaginary roots [+-I*k] (no real propagating wave).
  P2 [symbolic+control] Advance-coupled operator gives k_w^2 = -alpha k^2/(alpha + beta c^2); real k_w requires imposed beta < -alpha/c^2 (beta=0 gives evanescent k_w^2/k^2 = -1).
  P3 [symbolic] Linearised minimal-surface equation is elliptic d_x^2 phi = 0.
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

print("=" * 72)
print("TEST 36 -- BRANE MATTER ACTION & THE ACOUSTIC ROUTE TO WICK")
print("=" * 72)

c = sp.symbols('c', positive=True)
kw, k = sp.symbols('k_w k', real=True)            # w- and spatial wavenumbers
alpha, beta = sp.symbols('alpha beta', real=True)

# ----------------------------------------------------------------------
# A: matter field on the Euclidean substrate is ELLIPTIC
# ----------------------------------------------------------------------
print("\n--- A: a field on Euclidean E^4 obeys Laplace (elliptic) ---")
# action (1/2)[(d_w phi)^2 + (grad phi)^2] -> EOM d_w^2 phi + grad^2 phi = 0
# plane wave exp(i k_w w + i k.x): dispersion
disp_euclid = -kw**2 - k**2                       # = 0
kw_sol = sp.solve(sp.Eq(disp_euclid, 0), kw)
print(f"  EOM: d_w^2 phi + grad^2 phi = 0  (Laplace)")
print(f"  dispersion -k_w^2 - k^2 = 0  ->  k_w = {kw_sol}")
print(f"  k_w is IMAGINARY for real k: evanescent, NO propagating wave.")
print(f"  Relabelling w as 'time' does not help -- elliptic stays elliptic")
print(f"  (the initial-value problem in w is ill-posed, Hadamard).")

# ----------------------------------------------------------------------
# B: the advance flow is parallel to time -> cannot flip the sign for free
# ----------------------------------------------------------------------
print("\n--- B: most general operator from metric + advance flow U = c*w-hat ---")
# O = alpha (d_w^2 + grad^2) + beta (U.d)^2,  U.d = c d_w
# acting on exp(i k_w w + i k.x):
O = alpha * (-kw**2 - k**2) + beta * (-(c * kw)**2)
O = sp.expand(O)
print(f"  O = alpha(d_w^2 + grad^2) + beta (c d_w)^2")
print(f"  symbol:  {sp.collect(O, [kw**2, k**2])} = 0")
# solve dispersion for k_w^2
kw2 = sp.solve(sp.Eq(O, 0), kw**2)[0]
print(f"  dispersion:  k_w^2 = {sp.simplify(kw2)}")
print(f"  PROPAGATION (real k_w) requires k_w^2 > 0, i.e. the bracket")
print(f"  -alpha/(alpha + beta c^2) > 0  ->  alpha and (alpha+beta c^2)")
print(f"  must have OPPOSITE signs  ->  beta < -alpha/c^2 (for alpha>0).")
# demonstrate: euclidean default beta=0 gives evanescent; tuned beta gives wave
import math
print(f"\n  {'beta (units alpha/c^2)':>24} {'k_w^2 / k^2':>14} {'character':>14}")
for b in [0.0, -0.5, -1.0, -2.0]:
    denom = 1.0 + b                               # (alpha + beta c^2)/alpha
    if abs(denom) < 1e-9:
        bs = f"{b:.1f}"
        print(f"  {bs:>24} {'singular':>14} {'d_w^2 term gone':>16}")
        continue
    val = -1.0 / denom                            # k_w^2/k^2 with alpha=1, c=1
    char = "wave (Lorentzian)" if val > 0 else "evanescent (Euclid)"
    bs = f"{b:.1f}"
    print(f"  {bs:>24} {val:14.3f} {char:>16}")
print(f"  -> the advance (parallel to w) only multiplies d_w^2; the sign")
print(f"     flip that makes it Lorentzian is a CHOICE of beta, not forced.")
print(f"     Choosing beta < -alpha/c^2 IS imposing the Wick rotation.")
print(f"     (Acoustic gravity forces the analogous sign via Euler+")
print(f"      continuity -- but those presuppose a Newtonian time KO lacks.)")

# ----------------------------------------------------------------------
# C: the physical brane (minimal surface) is elliptic; waves need inertia
# ----------------------------------------------------------------------
print("\n--- C: physical brane shape is a minimal surface (elliptic) ---")
x = sp.symbols('x', real=True)
phi = sp.Function('phi')
# static minimal-surface (Euclidean area extremiser), 1+1 for clarity:
#   d/dx [ phi' / sqrt(1+phi'^2) ] = 0  -> linearised: phi'' = 0 (Laplace)
ph = phi(x)
mins = sp.diff(sp.diff(ph, x) / sp.sqrt(1 + sp.diff(ph, x)**2), x)
mins_lin = sp.simplify(mins.subs(sp.Derivative(ph, x)**2, 0))  # small-slope
print(f"  minimal-surface EOM (small slope): {sp.simplify(mins_lin)} = 0")
print(f"  -> Laplace (elliptic). NO time, NO wave. The membrane WAVE")
print(f"     equation d_t^2 phi = c_s^2 grad^2 phi needs Newtonian inertia")
print(f"     (the d_t^2 is m*a), i.e. a genuine time direction with the")
print(f"     Lorentzian sign already in it. A spatial w cannot supply it.")

# ----------------------------------------------------------------------
print("\n" + "=" * 72)
print(f"""VERDICT: the acoustic / local-dynamical route to Lorentzian signature is
BLOCKED -- a clean no-go, with a precise structural cause.

Why it fails (and it is instructive):
  * Acoustic gravity needs (i) an intrinsically HYPERBOLIC medium equation
    (sound from Euler+continuity in Newtonian time) and (ii) a SPATIAL flow
    transverse to time, which tilts the cones.
  * KO has neither in the right form. The substrate is Euclidean -> the
    matter field equation is elliptic (Part A). The only flow is the
    advance, which is PARALLEL to the would-be time direction w, so it
    supplies zero transverse flow and can only rescale d_w^2, never flip
    its sign relative to grad_x^2 without an imposed coefficient (Part B).
    The brane's own geometric dynamics are the elliptic minimal-surface
    equation; a wave equation needs inertia in a genuine time (Part C).

What is and isn't settled:
  * The INTERVAL / dilation sector is still free (test 35, Part A): the
    Euclidean circle gives c^2 dtau^2 = c^2 dt^2 - dx^2 by algebra. Real
    strength; keep claiming it.
  * The Lorentzian signature of the DYNAMICS (the d'Alembertian, light
    cones for fields, the Lorentz group) is a PRIMITIVE POSTULATE in KO.
    It is not derivable from the Euclidean kinematics by the acoustic or
    local-dynamical route. This is shared with the cousin programmes:
    CDT builds causal (foliated) structure in by hand; thermal/Matsubara
    IS the analytic continuation; Jacobson presupposes Lorentzian Rindler
    horizons. None gets it for free.
  * This is a NO-GO for the specific hoped-for mechanism, not a proof that
    no non-perturbative / measure-theoretic selection could ever do it.
    But it closes the acoustic lead and clarifies the foundation honestly:
    KO postulates Euclidean E^4 + advance at c + Lorentzian field dynamics
    as a primitive; the third is irreducible at present.

Net for the programme: the one remaining 'new physics' lead (acoustic
emergence of Wick) is closed as a negative result. The minimal picture is
now genuinely at its boundary -- the honest position Jay reached at the
outset. Publishable as a no-go; it sharpens Section 8.1 from 'open
challenge' to 'this route is blocked, signature-of-dynamics is primitive.'""")
print("=" * 72)

# ---- G11 gated checks ----
check("P1 [symbolic] Euclidean E^4 dispersion has purely imaginary k_w = +-I*k", set(kw_sol) == {-sp.I*k, sp.I*k})
_kw2_0 = sp.simplify(kw2.subs(beta, 0))
_kw2_neg2 = sp.simplify(kw2.subs({alpha: 1, c: 1, beta: -2}))
check("P2 [symbolic+control] beta=0 gives elliptic -k^2; beta=-2 gives hyperbolic +k^2", _kw2_0 == -k**2 and _kw2_neg2 == k**2)
check("P3 [symbolic] linearised minimal surface reduces to phi''(x) = 0", sp.simplify(mins_lin - sp.diff(ph, x, 2)) == 0)
sys.exit(1 if FAIL else 0)
