#!/usr/bin/env python3
"""
Classification: EXPLORATORY — KO-era positioning/consistency check comparing velocity vs bulge channels in local H0 (superseded on cosmology by test_322 and test_613).

test_32_anisotropy_discriminator.py
================================
KO programme, June 2026. THE decision for the anisotropy sector: does the
KO-A leaf predict a DIFFERENT local-H0 deviation than standard linear
theory (-> a genuine KO test), or does it recover the standard number
(-> a consistency check, and w = -1 carries the distinctive weight)?

TWO CHANNELS into the locally-measured H0 deviation:
  * VELOCITY channel (standard, INHERITED): peculiar-velocity divergence
    from gravitational instability gives dH/H = -(1/3) f delta-bar. KO
    recovers Newtonian/GR gravity wholesale (test 22), so this channel is
    standard, order f*delta ~ 0.08.
  * GRAVITATIONAL / BULGE channel (the candidate KO-specific piece): the
    J-weighted proper-time bulge wbar ~ J*Phi. This is a POTENTIAL
    quantity, order Phi/c^2.

THE PRINCIPLE: locally-measured H0 is built from foliation-INVARIANT
observables (the photon's measured redshift, the source's measured flux;
the d_L(z) relation near z=0). KO-A's proper-time leaf is a CHOICE OF
FOLIATION. A foliation choice cannot change a foliation-invariant
observable. Therefore KO-A must return the standard local H0; the
J-bulge is the GLOBAL leaf shape (and the foliation cost = Lambda), not a
local-H0 modifier.

This script shows the two consequences quantitatively:
  (A) the gravitational/bulge channel is suppressed relative to the
      velocity channel by ~ (R/R_H)^2 -- order 1e-3 at void scales;
  (B) it reaches order unity only at R ~ R_H (the horizon), where the
      void/linear picture breaks down anyway;
  (C) the suppressed term has the FORM of the standard GR sub-horizon
      correction -- so it is not even KO-specific; J is reabsorbed.
Conclusion fixes the paper's stance.
"""
import numpy as np

print("=" * 72)
print("TEST 32 -- ANISOTROPY: DISCRIMINATOR OR CONSISTENCY CHECK?")
print("=" * 72)

Om = 0.315
f_growth = Om**0.55
R_H = 4283.0                       # c/H0 in Mpc (H0 = 70)
J = 1.116                          # LCDM growth integral (tests 18-19)
print(f"\n  f = {f_growth:.3f}, R_H = c/H0 = {R_H:.0f} Mpc, J = {J:.3f}")

# ---- numerical coefficients from the compensated void profile ----
# delta(r) = -d0 (1 - u^2/3) e^{-u^2/2}, u = r/sigma. Work in units sigma=1.
# Phi solves lap Phi = delta (4 pi G = 1, comoving); we want Phi at centre
# and the volume-averaged delta within the survey ball, to form the ratio
# of the two channels with the ACTUAL profile shape (not just order-of-mag).
sig = 1.0
Ng, box = 256, 16.0
dx = box / Ng
ax = (np.arange(Ng) - Ng / 2) * dx
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
Rg = np.sqrt(X**2 + Y**2 + Z**2)
u = Rg / sig
d0 = 1.0
delta = -d0 * (1 - u**2 / 3.0) * np.exp(-u**2 / 2.0)
k1 = 2 * np.pi * np.fft.fftfreq(Ng, d=dx)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
K2 = KX**2 + KY**2 + KZ**2; K2[0, 0, 0] = 1.0
dk = np.fft.fftn(delta); dk[0, 0, 0] = 0.0
Phi = np.real(np.fft.ifftn(-dk / K2))            # lap Phi = delta
c0 = Ng // 2
Phi_centre = Phi[c0, c0, c0]                     # in units (sigma^2 * d0)
ball = Rg < 1.0 * sig
delta_bar = delta[ball].mean()                   # mean contrast, ~void scale
print(f"\n  compensated void (units sigma=1, depth d0=1):")
print(f"    Phi(centre)  = {Phi_centre:+.4f}  (x d0 sigma^2)")
print(f"    delta-bar    = {delta_bar:+.4f}  (within 1 sigma)")
# dimensionless ratio of channels at void scale R = sigma:
#   grav  ~ J * Phi/c^2     = J * Phi_centre * d0 * (R/R_H)^2   [Phi=Phi_c*(R/R_H)^2 in physical]
#   veloc ~ (1/3) f delta-bar (* d0)
# ratio(R) = [J |Phi_centre| (R/R_H)^2] / [(1/3) f |delta-bar|]
def ratio_of_channels(R):
    grav = J * abs(Phi_centre) * (R / R_H)**2
    veloc = (1.0 / 3.0) * f_growth * abs(delta_bar)
    return grav / veloc

# ---- (A) magnitudes at a real void scale ----
print("\n--- (A) the two channels at void scale R = 150 Mpc, depth 0.46 ---")
R_void, depth = 150.0, 0.46
veloc_pct = (1.0 / 3.0) * f_growth * depth                     # ~8%
grav_pct = J * abs(Phi_centre) * depth * (R_void / R_H)**2     # ~1e-4
print(f"  velocity channel  dH/H = -(1/3) f delta-bar  = {100*veloc_pct:7.3f} %")
print(f"  gravitational/bulge channel  ~ J Phi/c^2      = {100*grav_pct:7.4f} %")
print(f"  ratio grav/velocity = {grav_pct/veloc_pct:.2e}  "
      f"(KO-specific piece is ~1000x below the observable)")

# ---- (B) scaling: where does the bulge channel ever compete? ----
print("\n--- (B) ratio vs structure scale R (expect ~ (R/R_H)^2) ---")
print(f"  {'R (Mpc)':>9} {'R/R_H':>8} {'ratio grav/vel':>16}")
for R in [50, 150, 300, 1000, 3000, R_H]:
    print(f"  {R:9.0f} {R/R_H:8.3f} {ratio_of_channels(R):16.2e}")
R_eq = R_H * np.sqrt((1.0 / 3.0) * f_growth * abs(delta_bar)
                     / (J * abs(Phi_centre)))
print(f"  channels equal at R ~ {R_eq:.0f} Mpc  (R/R_H ~ {R_eq/R_H:.2f}) "
      f"-- the horizon, where the void/linear picture fails.")

# ---- (C) the suppressed term is the standard GR correction ----
print("\n--- (C) form check: is the bulge term KO-specific or standard GR? ---")
print("  The gravitational channel enters at order (R/R_H)^2 = (k/aH)^-2,")
print("  the same order as the standard relativistic correction to the")
print("  local expansion in GR perturbation theory. Local H0 is built from")
print("  foliation-INVARIANT observables (measured z, measured flux), so the")
print("  proper-time leaf -- a foliation choice -- returns the standard")
print("  observable; the (R/R_H)^2 term is the GR correction re-expressed,")
print("  with J reabsorbed. No foliation-independent KO signature survives")
print("  in the local-H0 anisotropy.")

# ---- verdict ----
ratio_void = grav_pct / veloc_pct
scales_as_R2 = abs(np.log(ratio_of_channels(300) / ratio_of_channels(150))
                   / np.log(300.0 / 150.0) - 2.0) < 0.05
# claim: negligible at ALL scales where the void/linear picture is valid
# (largest real voids/superclusters ~300 Mpc), and parity pushed to
# super-cluster-to-horizon scales far above any coherent structure.
negligible_at_void = ratio_of_channels(300.0) < 0.05
consistency_check = (ratio_void < 1e-2) and scales_as_R2 and negligible_at_void
print("\n" + "=" * 72)
print(f"""VERDICT: the anisotropy is a CONSISTENCY CHECK, not a discriminator
({'as expected' if consistency_check else 'UNEXPECTED -- revisit'}).
The locally-measured H0 deviation is the standard velocity result
-(1/3) f delta-bar (~8% at void scale). The candidate KO-specific piece --
the J-weighted proper-time bulge -- is a potential-order quantity,
suppressed relative to the observable by ~ (R/R_H)^2 ~ 1e-3 at void
scales, reaching parity only at the horizon where the picture breaks
down. And it is not even KO-specific: it is the standard GR sub-horizon
correction, because local H0 is foliation-invariant and KO-A's leaf is a
foliation choice.

POSITIONING (what this means for the papers):
 * The anisotropy (tests 30-31) demonstrates KO is CONSISTENT with known
   local cosmology -- it recovers the standard monopole, dipole, and the
   axis lock. It is not an independent KO test. State it as such; do not
   oversell it.
 * The DISTINCTIVE weight sits on: (i) w = -1 as FORCED (test 29) -- KO
   forbids evolving dark energy, siding with LCDM against the DESI hint,
   and claiming the absence is structural, not assumed; (ii) the ontology;
   (iii) the arrow of time (the programme's strongest novel claim).
 * COROLLARY worth stating: because KO forbids dark-sector escape routes
   (w = -1 forced), it is COMMITTED to resolving the Hubble tension via
   local structure + systematics. If the tension demands new early- or
   dark-energy physics, KO is falsified. That is a sharp, honest corner.""")
print("=" * 72)

print("\n[EXPLORATORY] test_32_anisotropy_discriminator.py: KO-era positioning/consistency check comparing velocity vs bulge channels in local H0 (superseded on cosmology by test_322 and test_613).", flush=True)
