#!/usr/bin/env python3
"""test_729 -- filed from o26 (working docs/current/row80_extremal_base_25dec26/claude_check/).

o26 -- why the bridge's stretch is below a/r in one line, and what the "slope as a speed" hunch says (Claude Opus 5.6, 25 December 2026).

G-39's base for Kerr's bridge has stretches lambda_theta = 1, lambda_rho = 1 + 2Mra^2cos^2/(Delta Sigma + 2Mr^3),
lambda_phi = 1 + 2Mra^2 sin^2/((r^2 + a^2) Sigma).  V^2 = 2Mr/(r^2 + a^2) is the speed squared of a body dropped from rest at infinity (axis).

P1  Delta = (r^2 + a^2)(1 - V^2), so lambda_rho = 1/(1 - x^2) with x = V a cos/sqrt(Sigma): a Lorentz factor squared, exactly.
P2  lambda_phi = 1 + (V u)^2, u = a sin/sqrt(Sigma) = gamma v of Carter's observers in flat space (v = a sin/sqrt(r^2 + a^2)).
P3  The infalling leaf is flat oblate space under one shear, and the shear is the same V u.
P4  The bound in one line, and sharper than G-39's s <= a/r: Sigma - V^2a^2cos^2 = r^2 + (1 - V^2)a^2cos^2 >= r^2 and Sigma >= r^2, so
    s^2 = V^2a^2[sin^2/Sigma + cos^2/(Sigma - V^2a^2cos^2)] <= (V a/r)^2 wherever V <= 1.  That is Proposition 32.8's b^2: Kerr's two leaves obey one
    pointwise bound, s <= V a/r, the free-fall speed times a/r, equal to it on the equator and to a/r_+ at the horizon's equator, where V = 1.
P5  x = V sin(psi), psi the phase of r + i a cos(theta), a third of the phase of Kerr's Weyl scalar -M/(r - i a cos)^3.
C1  Between the horizons (V > 1) the bound fails.
"""
import random
import sympy as sp
r, a, M, t = sp.symbols('r a M theta', positive=True)
S = r**2 + a**2*sp.cos(t)**2; D = r**2 - 2*M*r + a**2; V2 = 2*M*r/(r**2 + a**2)
fails = []
def ck(n, ok, m):
    print(f"[{'PASS' if ok else 'FAIL'}] {n}: {m}"); fails.append(n) if not ok else None
lr = 1 + 2*M*r*a**2*sp.cos(t)**2/(D*S + 2*M*r**3); lp = 1 + 2*M*r*a**2*sp.sin(t)**2/((r**2 + a**2)*S)
x2 = V2*a**2*sp.cos(t)**2/S; u2 = a**2*sp.sin(t)**2/S; v2 = a**2*sp.sin(t)**2/(r**2 + a**2)
z = lambda e: sp.simplify(sp.together(e.subs(sp.sin(t)**2, 1 - sp.cos(t)**2))) == 0
ck('P1', z(D - (r**2 + a**2)*(1 - V2)) and z(lr - 1/(1 - x2)), 'lambda_rho = 1/(1 - V^2 a^2 cos^2/Sigma)')
ck('P2', z(lp - 1 - V2*u2) and z(u2 - v2/(1 - v2)), 'lambda_phi - 1 = (V gamma v)^2, v Carter\'s flat-space speed')
e1r, e1p, e3p = sp.sqrt(S/(r**2 + a**2)), -sp.sqrt(2*M*r/S)*a*sp.sin(t)**2, sp.sqrt(r**2 + a**2)*sp.sin(t)
ck('P3', z((e1p/e3p)**2 - V2*u2), 'the Doran leaf is flat space with e1 -> e1 - V u e3')
s2 = lambda R, A, m, c: float((lr + lp - 2).subs({r: R, a: A, M: m, t: c}))
random.seed(5); worst = 0; n = 0; cf = sp.lambdify((r, a, M, t), lr + lp - 2)
for _ in range(20000):
    A = random.random()*.9999; rp = 1 + (1 - A*A)**.5; R = rp*(1 + 10**random.uniform(-6, 2)); c = random.uniform(0, sp.pi.evalf())
    worst = max(worst, cf(R, A, 1., float(c))*R*(R*R + A*A)/(2*A*A)); n += 1
ck('P4', worst <= 1 + 1e-9 and z(S*(1 - x2) - r**2 - (1 - V2)*a**2*sp.cos(t)**2) and z((lr + lp - 2).subs(t, sp.pi/2) - V2*a**2/r**2),
   f'max of s^2/(V a/r)^2 outside the horizon over {n} points: {worst:.6f}; equality on the equator')
ck('P5', z(sp.sin(sp.atan(a*sp.cos(t)/r))**2 - a**2*sp.cos(t)**2/S), 'x = V sin(psi), tan(psi) = a cos/r')
A, R = .8, 1.0; q = cf(R, A, 1., .3)*R*(R*R + A*A)/(2*A*A)
ck('C1', q > 1 or q < 0, f'between the horizons, r = 1, a = 0.8, theta = 0.3: s^2/(V a/r)^2 = {q:.3f}, so the bound needs V <= 1')
print('ALL PASS' if not fails else f'FAILED {fails}'); raise SystemExit(bool(fails))
