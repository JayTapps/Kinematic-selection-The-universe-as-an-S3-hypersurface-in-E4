#!/usr/bin/env python3
"""test_758. The tensor tilt on a closed leaf (P12 Section 8; derivation Remark 37.2, row 11), after Hexagon's note of
29 December 2026: the closed Friedmann equations carry the curvature term +1/a^2 in dH/dt.

Registered checks (each prints PASS or FAIL from the computed value):
P1  from H^2 = (8 pi G/3) rho - 1/a^2 and rho' = -3H(rho + p): dH/dt = -4 pi G (rho + p) + 1/a^2, so
    epsilon = -Hdot/H^2 = 4 pi G (rho + p)/H^2 - 1/(aH)^2 (symbolic)
P3  at pulsar-timing frequencies (1/yr) the curvature part is below 1e-24 for any closed leaf allowed today
    (|Omega_k| < 0.0023), so there n_t = -2 epsilon <= 0 follows from rho + p >= 0
P4  at the horizon exit of a mode of comoving wavenumber k, in units of the curvature radius, aH = k and the curvature
    part is 1/k^2. On the CMB's largest scales, k = 2/D_LS with D_LS = 3.13 Hubble radii, it is about 0.006 at
    |Omega_k| = 0.0023, the size of epsilon itself, so there rho + p >= 0 alone does not fix the sign; from the
    thirtieth multipole on it is below 1e-4
C1  control: with the curvature term dropped (the flat equation) the identity of P1 fails on a closed leaf

Written by Claude (Opus 5.5), 29 December 2026.
"""
import numpy as np
import sympy as sp

res = []


def check(name, ok, info=""):
    res.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))


t = sp.symbols('t', real=True); G = sp.symbols('G', positive=True)
a = sp.Function('a')(t); rho = sp.Function('rho')(t); p = sp.Function('p')(t)
H = sp.diff(a, t)/a
fried = sp.Eq(H**2, sp.Rational(8, 3)*sp.pi*G*rho - 1/a**2)
cont = {sp.diff(rho, t): -3*H*(rho + p)}
# differentiate Friedmann: 2 H Hdot = (8 pi G/3) rho' + 2 adot/a^3
Hdot = sp.symbols('Hdot')
eq = sp.Eq(2*H*Hdot, sp.Rational(8, 3)*sp.pi*G*cont[sp.diff(rho, t)] + 2*sp.diff(a, t)/a**3)
sol = sp.solve(eq, Hdot)[0]
target = -4*sp.pi*G*(rho + p) + 1/a**2
check("P1 dH/dt = -4 pi G (rho + p) + 1/a^2 on a closed leaf, so epsilon carries -1/(aH)^2", sp.simplify(sol - target) == 0)
flat = -4*sp.pi*G*(rho + p)
check("C1 control: the flat form misses the curvature term", sp.simplify(sol - flat) != 0)


H0 = 67.4e3/3.0856775814913673e22                        # s^-1
f_pta = 1/3.15576e7                                       # 1/yr
k_over_a0H0 = 2*np.pi*f_pta/H0                            # comoving k in units of today's Hubble radius
Ok_max = 0.0023
k_curv = k_over_a0H0/np.sqrt(Ok_max)                      # in units of the curvature radius (smallest it can be)
check("P3 at pulsar-timing frequencies the curvature part is below 1e-24", 1/k_curv**2 < 1e-24, f"{1/k_curv**2:.1e}")
D_LS = 3.13                                               # comoving distance to last scattering, in Hubble radii
def curv(ell):                                            # curvature part at the exit of the mode seen at multipole ell
    kH = ell/D_LS
    return (np.sqrt(Ok_max)/kH)**2
check("P4 on the largest CMB scales the curvature part is about |Omega_k|-sized (0.006 at ell = 2); from ell = 30 below 1e-4",
      0.004 < curv(2) < 0.008 and curv(30) < 1e-4, f"ell = 2: {curv(2):.4f}; ell = 10: {curv(10):.1e}; ell = 30: {curv(30):.1e}")

print(f"\n{sum(res)}/{len(res)} checks pass")
raise SystemExit(0 if all(res) else 1)
