#!/usr/bin/env python3
"""
Classification: EXPLORATORY — Presentation/algebraic assembly script factoring 28 lam^2 - 164 lam + 240 and comparing against measured dict copied from test_141_G_scalar_measurement.py.

b8g -- G's SCALAR multiplier, derived and verified.

G := a2 a0 / a1^2 ,  scale-invariant, G = 1/2 at the round S^3.
Radial graph g = (1+u)^2 gamma + du(x)du, u = eps Y_l on the unit S^3, -Lap Y = lam Y.
So h^(1) = 2u gamma  and  h^(2) = u^2 gamma + du(x)du.

DERIVATION
  Conformal first-order Ricci (n=3):   delta Ric_ab = -(nabla nabla u)_ab - (Lap u) gamma_ab
  Mixed:  rho1 := delta Ric^a_b = (lam-4) u delta - nabla nabla u
  Check:  tr rho1 = 3(lam-4)u - Lap u = 4(lam-3) u = R^(1)   [matches -4(Lap+3)u]

  |Ric|^2 = 12 + 4 tr rho1 + [4 tr rho2 + tr(rho1^2)],   tr rho2 = R^(2)
  dV_g = (1 + 3u + 3u^2 + (1/2)|grad u|^2) dV_gamma
  int R^(2) = (-12 lam + 18)||u||^2

  => delta^2 int |Ric|^2 = (6 lam^2 - 28 lam + 12) ||u||^2
     delta^2 int R^2     = (16 lam^2 - 78 lam + 36) ||u||^2
     delta^2 a2 = (1/120)[2(...) + (...)] = (1/120)(28 lam^2 - 134 lam + 60)||u||^2
     delta^2 a0 = (3 + lam/2)||u||^2 ,  delta^2 a1 = (lam/2)||u||^2

  All first variations vanish (int u = 0 for l >= 1), so
     delta^2 G/G0 = delta^2 a2/a2 + delta^2 a0/a0 - 2 delta^2 a1/a1
                  = (1/(60 Vol)) [28 lam^2 - 164 lam + 240] ||u||^2
                  = (1/(15 Vol)) (lam-3)(7 lam-20) ||u||^2

RESULT:  the scalar multiplier is (lam-3)(7 lam - 20), NOT (lam-3)^2.

  root lam = 3   -> ambient TRANSLATIONS (on spectrum, forced by isometry invariance)
  root lam = 20/7 -> OFF the spectrum lam = l(l+2)

WHY THE EARLIER READING WAS WRONG: 7lam-20 = 7(lam-3) + 1, so dividing by (lam-3)^2
gives 7/(30 Vol) times a factor drifting only 3-5% over lam = 8..48.  That reads as
"flat" if one is expecting flat.  Fitting a ratio against an assumed form is not a
test of that form.
"""
import numpy as np, sympy as sp
TP = 2*np.pi**2
lam = sp.Symbol('lam')

print(__doc__.split("RESULT:")[0].strip()); print()
num = 28*lam**2 - 164*lam + 240
print("assembled numerator 28 lam^2 - 164 lam + 240 factors as:", sp.factor(num))
print("  -> delta^2 G / ||u||^2 = (lam-3)(7 lam-20) / (30 Vol)\n")

# measured values (b8d_a2exact.py, analytic derivatives, Richardson-extrapolated)
meas = {3: -0.000001, 8: 0.304074, 15: 1.724129, 24: 5.257776, 35: 12.178518, 48: 24.088768}
print(f"  {'l':>3} {'lam':>4} {'predicted':>12} {'measured':>12} {'ratio':>9} {'/(lam-3)^2':>12}")
for l in range(1, 7):
    L = l*(l+2)
    pred = (L-3)*(7*L-20)/(30*TP)
    m = meas[L]
    r = m/pred if pred != 0 else float('nan')
    q = pred/(L-3)**2 if L != 3 else float('nan')
    print(f"  {l:3d} {L:4d} {pred:12.6f} {m:12.6f} {r:9.5f} {q:12.7f}")

print(f"\n  roots: lam = 3 (translations, ON spectrum) and lam = 20/7 = {20/7:.5f} (OFF spectrum)")
print("\n  COMPLETED TABLE (all entries derived):")
print(f"    {'functional':22s} {'deg':>4} {'scalar':>22} {'TT':>18}")
print(f"    {'F = a1^3/a0':22s} {1:>4} {'(lam-3)':>22} {'(mu-2)':>18}")
print(f"    {'G = a2 a0/a1^2':22s} {2:>4} {'(lam-3)(7 lam-20)':>22} {'(mu-2)^2':>18}")
print(f"    {'J = int sqrt(det M)':22s} {'-':>4} {'0':>22} {'(mu-2)(mu-3)':>18}")
print("""
  SURVIVES: degree in Lap tracks degree in curvature (a derivative count, predictive).
  SURVIVES: translation invariance forces the scalar root lam = 3 in every invariant.
  DOES NOT SURVIVE: "multiplicity tracks degree".  G is quadratic yet has a SIMPLE
    root at lam = 3.  Only G's TT multiplier has a genuine double root.
  The extra roots (20/7 for G-scalar, 3 for J-TT) sit off their spectra and are not
    explained by any principle established here.""")

print("\n[EXPLORATORY] test_142_G_scalar_derivation.py: Presentation/algebraic assembly script factoring 28 lam^2 - 164 lam + 240 and comparing against measured dict copied from test_141_G_scalar_measurement.py.", flush=True)
