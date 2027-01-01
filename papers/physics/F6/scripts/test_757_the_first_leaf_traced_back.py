#!/usr/bin/env python3
"""test_757. F6's fifth point (Hexagon, 29 December 2026): does the history have a first leaf, and is it round?

Planck units (G = c = hbar = 1), sigma = 9/4, Lambda^2 = 6 pi, so (8 pi/3) sigma = Lambda^2 and the density cap rho < sigma
reads (1 + adot^2)/a^2 < Lambda^2 on a closed Friedmann leaf (derivation Proposition 31.1, test_721 P8).

Registered checks (each prints PASS or FAIL from the computed value):
P1  the measured content (Omega_m = 0.315, Omega_r = 9.2e-5, Omega_k = -0.0023 or -0.0009, Omega_Lambda = 1 - the rest),
    traced back: adot^2 > 0 for every a in (0, 1], so the expansion never turned, and the proper time back to the
    density cap is finite: the history has a first leaf
P2  with today's radiation carried back unchanged, the density reaches sigma at Lambda a_cap of order 10^31 (for
    H0 = 67.4 km/s/Mpc and the closed-curvature bound), where shape modes fit (Lambda a >= sqrt 8)
P3  at the cap Lambda^2 a^2 = 1 + adot^2 exactly, so a first leaf below sqrt 8 / Lambda needs adot^2 < 7 there
P4  a leaf at rest (adot = 0) that then grows needs addot > 0, i.e. rho + 3p < 0: the first leaf of the nucleation route
    (Theorem 3.1, route 3), at rest at nucleation and growing after, is vacuum-dominated
P5  for a vacuum density rho_v the throat has Lambda a = sqrt(sigma/rho_v): above the cap's 1 exactly when rho_v < sigma,
    and below sqrt 8, so with no shape mode, exactly when rho_v > sigma/8
C1  control: content tuned to Einstein's static universe makes adot^2 reach 0 at finite a, the history with no first
    instant that the note describes; the measured content is far from it

Written by Claude (Opus 5.5), 29 December 2026.
"""
import numpy as np
from scipy.integrate import quad

res = []


def check(name, ok, info=""):
    res.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))


sigma = 9/4; Lam = np.sqrt(6*np.pi)
tP = 5.391247e-44; Mpc = 3.0856775814913673e22
H0 = 67.4e3/Mpc*tP                                       # in Planck units
Om, Orad = 0.315, 9.2e-5

# P1
okP1 = True; tback = []
for Ok in (-0.0023, -0.0009):
    OL = 1 - Om - Orad - Ok
    E2 = lambda x: Orad/x**4 + Om/x**3 + Ok/x**2 + OL      # H^2/H0^2 at scale factor x (1 today)
    xs = np.logspace(-32, 0, 4000)
    adot2 = xs**2*np.array([E2(x) for x in xs])            # (a dot / a0 H0)^2
    okP1 &= (adot2 > 0).all()
    t = quad(lambda x: 1/(x*np.sqrt(E2(x))), 1e-32, 1, limit=400)[0]/H0
    tback.append(t)
check("P1 the measured content never turned, and the time back to a -> 0 is finite", okP1 and all(np.isfinite(tback)),
      f"t back = {tback[0]*tP/3.156e16:.2f} and {tback[1]*tP/3.156e16:.2f} Gyr")

# P2: radiation carried back to the cap
rho_c0 = 3*H0**2/(8*np.pi)
vals = []
for Ok in (-0.0023, -0.0009):
    a0 = 1/(H0*np.sqrt(-Ok))                               # today's curvature radius
    K = Orad*rho_c0*a0**4                                  # rho_r a^4, conserved
    a_cap = (K/sigma)**0.25
    vals.append(Lam*a_cap)
check("P2 with today's radiation unchanged the cap is reached at Lambda a ~ 10^31, where shape modes fit",
      min(vals) > 1e30 and min(vals) > np.sqrt(8), [f"{v:.2e}" for v in vals])

# P3: the exact relation at the cap, and the radiation history's speed there
a_cap = vals[0]/Lam; adot2_cap = (8*np.pi/3)*sigma*a_cap**2 - 1
check("P3 at the cap Lambda^2 a^2 = 1 + adot^2, so sqrt 8 needs adot^2 < 7; the radiation history has adot ~ Lambda a",
      abs(Lam**2*a_cap**2 - (1 + adot2_cap))/(Lam**2*a_cap**2) < 1e-12 and adot2_cap > 7, f"adot at the cap = {np.sqrt(adot2_cap):.2e}")

# P4: at rest and growing needs rho + 3p < 0
def addot_over_a(rho, p): return -(4*np.pi/3)*(rho + 3*p)
check("P4 at rest and then growing needs rho + 3p < 0: radiation, dust and stiff matter fall back, vacuum grows",
      addot_over_a(1, 1/3) < 0 and addot_over_a(1, 0) < 0 and addot_over_a(1, 1) < 0 and addot_over_a(1, -1) > 0)

# P5: the vacuum throat
rv = np.array([sigma*1.01, sigma, sigma*0.99, sigma/8*1.001, sigma/8*0.999, 1e-10])
La = np.sqrt(sigma/rv)
throat = np.sqrt(1/((8*np.pi/3)*rv))*Lam                  # 1/a^2 = (8 pi/3) rho_v at the throat
check("P5 the throat has Lambda a = sqrt(sigma/rho_v): round exactly when sigma/8 < rho_v < sigma",
      np.allclose(La, throat) and list((La > 1) & (La < np.sqrt(8))) == [False, False, True, True, False, False], [f"{v:.3f}" for v in La[:5]])

# C1: Einstein static: dust with Lambda_E = 4 pi rho at a = 1 has adot^2 -> 0 there
aE = 1.0; rhoE = 1/(4*np.pi*aE**2)                      # 1/a^2 = 4 pi rho for the static closed dust universe
LamE = 4*np.pi*rhoE
f = lambda x: (8*np.pi/3)*rhoE*aE**3/x + LamE*x**2/3 - 1  # adot^2 for dust plus Lambda, closed
check("C1 control: the Einstein-static content has adot^2 = 0 at finite a (no first instant); the measured content does not",
      abs(f(aE)) < 1e-12 and okP1)

print(f"\n{sum(res)}/{len(res)} checks pass")
raise SystemExit(0 if all(res) else 1)
