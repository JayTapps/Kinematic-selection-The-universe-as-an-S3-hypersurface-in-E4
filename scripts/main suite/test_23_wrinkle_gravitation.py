#!/usr/bin/env python3
"""
Classification: EXPLORATORY — KO-era exploratory kill-test of fossil-stretch dark-matter channels and RAR acceleration floor (retired/unconfirmed).

test_23_wrinkle_gravitation.py
================================
KO programme, June 2026. Fossil-stretch dark-matter candidate, first
kill-tests.

QUESTION (a): does coarse-grained corrugation gravitate, and through which
channel? Three candidate channels, each derived from existing framework
machinery ONLY (no new fields, no new couplings):
  1. Spatial-metric / lensing channel: corrugation -> conformal spatial
     stretch (test 21) -> extra path for surface-confined light.
  2. Path-tilt channel for matter: does a massive element moving across
     wrinkles suffer an advance deficit (= g_tt depression)?
  3. Elastic self-energy channel: wrinkles store tension energy; the
     framework's own matter coupling (lambda, locked in test 22) forces
     that energy to source the smooth sag.

QUESTION (b): does the implied acceleration floor land at the empirical
RAR scale g_dagger ~ 1.2e-10 m/s^2, and does cH0 enter structurally?
"""
import numpy as np
import sympy as sp

print("=" * 72)
print("TEST 23 — WRINKLE GRAVITATION (a) AND THE ACCELERATION FLOOR (b)")
print("=" * 72)

# ======================================================================
# PART (a) — the three channels, symbolically
# ======================================================================
print("\n--- (a1) spatial / lensing channel ---")
s, v, c = sp.symbols('s v c', positive=True)
# Light is surface-confined (photon timelessness). On a wrinkled graph the
# along-surface element is ds^2 = (1+s^2) dx^2 (s = slope along the ray).
# Coordinate light speed:
c_coord = c / sp.sqrt(1 + s**2)
c_expand = sp.series(c_coord, s, 0, 4).removeO()
print(f"  coordinate light speed = {c_expand}")
# Coarse-grained: c_eff = c (1 - <s^2>/2)  ->  refractive index n = 1+<s^2>/2.
# Weak-field GR encoding: c_coord = c (1 + 2 Phi/c^2)  (isotropic gauge,
# g_tt and g_ij contributing Phi each).  Matching the DELAY:
#   Phi_lens / c^2 = - <s^2> / 4   (order-unity split between g_tt and
#   g_ij is the open encoding question; the magnitude is robust).
print("  => Phi_lens/c^2 = -<slope^2>/4 x O(1).  Light feels the wrinkles")
print("     at FULL strength. Derived; no new physics.  [CHANNEL OPEN]")

print("\n--- (a2) path-tilt channel for slow matter ---")
# Massive element moving on-brane with speed v across slope s: its E4
# velocity must include riding the wrinkle (v s vertically) plus advance.
# Universal-speed constraint:  v^2 (1 + s^2) + wdot^2 = c^2.
wdot = sp.sqrt(c**2 - v**2 * (1 + s**2))
wdot_flat = sp.sqrt(c**2 - v**2)
deficit = sp.simplify(1 - wdot / wdot_flat)
deficit_small_s = sp.series(deficit, s, 0, 4).removeO()
deficit_slow = sp.series(deficit_small_s, v, 0, 4).removeO()
print(f"  advance deficit (small s) = {sp.simplify(deficit_small_s)}")
print(f"  ... and slow matter (v<<c): deficit = {deficit_slow}")
limit_static = deficit.subs(v, 0)
print(f"  static element (v=0): deficit = {limit_static}")
print("  => suppressed by v^2/c^2.  A STATIC element on a static wrinkle")
print("     suffers NO time dilation. Wrinkles do not depress g_tt through")
print("     kinematics alone.  [CHANNEL DEAD for slow matter]")
# (Time-dependent wrinkles: vertical speed ~ H0 * height -> deficit
#  ~ (Phi/c^2)^2 ~ 1e-10. Negligible; recorded, not pursued.)

print("\n--- (a3) elastic self-energy channel ---")
print("""  Wrinkles store tension energy:  u = (sigma c^2 / 2) <slope^2>
  per unit volume (the gradient term of the test-22 action). The
  framework's OWN coupling (lambda rho w, with lambda locked to
  -4 pi G sigma c^2 by the w -> Phi normalisation) forces any energy
  density to source the smooth sag. Self-consistency therefore demands:

      lap(Phi_wrinkle) = 4 pi G rho_wr,   rho_wr = (sigma/2) <slope^2>

  This channel DOES depress g_tt — slow matter feels it — and it costs
  no new ingredient. Its magnitude is proportional to the brane density
  sigma: the one open coefficient of the action.  [CHANNEL OPEN,
  COEFFICIENT UNPINNED]

  Coefficient candidate (the foliation-cost identification): if the
  brane's intrinsic energy density IS the dark energy density,
  sigma c^2 = rho_Lambda, then:""")
rho_DM_frac, rho_L_frac = 0.265, 0.685
slope_needed = np.sqrt(2 * rho_DM_frac / rho_L_frac)
print(f"      rho_wr/rho_Lambda = <slope^2>/2 = rho_DM/rho_Lambda = "
      f"{rho_DM_frac/rho_L_frac:.3f}")
print(f"      => required rms slope = {slope_needed:.2f} = "
      f"{100*slope_needed:.0f}%")
print(f"      vs available wrinkle budget (state doc): 1.6% - 48%.")
print(f"      Factor ~{slope_needed/0.48:.1f} high in slope "
      f"(~{(slope_needed/0.48)**2:.1f}x in energy) at the TOP of the")
print(f"      budget. Right order; not closed. This is the meV-coincidence")
print(f"      thread (rho_Lambda^(1/4) ~ rho_DM^(1/4)) acquiring a mechanism.")

# ======================================================================
# PART (b) — the acceleration floor: magnitude and cH0 structure
# ======================================================================
print("\n--- (b1) symbolic: cH0 enters structurally ---")
Phih, ell, R, LH, J, H0 = sp.symbols('Phihat ell R L_H J H_0', positive=True)
# Wrinkle slope from a substructure potential (KO-A leaf record):
#   height = c * dtau = (Phi/c^2) * J * (c/H0)    [fossilised time dilation]
#   slope sigma_s = J * Phihat * L_H / ell,  Phihat = Phi_s/c^2, L_H = c/H0
sigma_s = J * Phih * LH / ell
# Lensing-channel floor: g = grad(c^2 <s^2>/4) ~ c^2 sigma_s^2 / (4 R_env)
g_floor = (c**2 * sigma_s**2 / (4 * R)).subs(LH, c / H0)
dimensionless = sp.simplify(g_floor / (c * H0))
print(f"  g_floor = {sp.simplify(g_floor)}")
print(f"  g_floor / (c H0) = {dimensionless}")
print("  -> substituting L_H = c/H0 back: g_floor = c H0 x "
      "[J^2 Phihat^2 L_H^3 / (4 ell^2 R)]")
print("  The bracket is pure dimensionless geometry+history. cH0 is the")
print("  conversion factor between accumulated proper time and embedding")
print("  height — it enters NATIVELY, not by insertion. (The lag candidate")
print("  failed exactly this magnitude test; this one inherits the import")
print("  through the FIRST-moment fossil record instead.)")

print("\n--- (b2) numbers ---")
c_si = 2.998e8
Mpc = 3.0857e22
H0_si = 70 * 1000 / Mpc
cH0 = c_si * H0_si
LH_mpc = (c_si / H0_si) / Mpc
g_dag = 1.2e-10
Jv = 1.116
print(f"  L_H = {LH_mpc:.0f} Mpc   cH0 = {cH0:.2e} m/s^2   "
      f"cH0/2pi = {cH0/(2*np.pi):.2e}   g_dagger = {g_dag:.1e}")

def floor(phih, l, r):
    bracket = Jv**2 * phih**2 * LH_mpc**3 / (4 * l**2 * r)
    return cH0 * bracket

print(f"\n  {'Phi_s/c^2':>10} {'l [Mpc]':>8} {'R [Mpc]':>8} "
      f"{'slope':>7} {'g_floor':>10} {'g/g_dag':>8}")
cases = [
    (3e-6, 2.0, 20.0, "pessimistic"),
    (1e-5, 1.0, 10.0, "central"),
    (3e-5, 0.5, 5.0,  "optimistic"),
]
for phih, l, r, tag in cases:
    sl = Jv * phih * LH_mpc / l
    g = floor(phih, l, r)
    print(f"  {phih:10.0e} {l:8.1f} {r:8.1f} {100*sl:6.1f}% "
          f"{g:10.2e} {g/g_dag:8.2f}   ({tag})")

g_lo, g_hi = floor(3e-6, 2, 20), floor(3e-5, 0.5, 5)
g_geo = np.sqrt(g_lo * g_hi)
print(f"\n  range: {g_lo:.1e} -- {g_hi:.1e} m/s^2 "
      f"(geometric centre {g_geo:.1e})")
print(f"  central case slope = 4.8%: INSIDE the independently derived")
print(f"  wrinkle budget (1.6%-48%) — consistency, not tuning.")

# ======================================================================
# VERDICT
# ======================================================================
print("\n" + "=" * 72)
print("""VERDICT:
(a1) lensing channel    : DERIVED — wrinkles bend light at full strength
(a2) kinematic g_tt     : DEAD — v^2/c^2 suppressed; static => zero
(a3) elastic g_tt       : EXISTS via locked coupling; magnitude ~ sigma
                          (one open coefficient). Foliation-cost guess
                          (sigma c^2 = rho_Lambda) lands within ~3x of the
                          DM budget at the top of the slope range.
(b)  acceleration floor : central parameters land ON g_dagger (~1.4x);
                          honest input ranges span ~4 dex around it;
                          cH0 enters structurally — the first KO DM
                          candidate to pass the structural-constant test
                          AND the magnitude test simultaneously.
NEXT (test 24, the discriminator): RAR SHAPE vs SPARC. An additive floor
gives g_obs -> const at low g_bar; the data want sqrt(g_bar g_dag).
If tilt and stretch do not couple multiplicatively, the candidate dies
as a RAR mechanism (and survives only as a lensing/budget effect).
KILL CONDITIONS standing: channel-3 coefficient; double-counting guard
(only the J^2-1 excess plus the (L_H/ell)-amplified second-order term
are new relative to counted matter).""")
print("=" * 72)

print("\n[EXPLORATORY] test_23_wrinkle_gravitation.py: KO-era exploratory kill-test of fossil-stretch dark-matter channels and RAR acceleration floor (retired/unconfirmed).", flush=True)
