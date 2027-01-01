#!/usr/bin/env python3
"""test_798: outside a horizon that holds the mass the density stays below 0.55 sigma, and the cap is reached only
behind the horizon (W6 Proposition 2.6; Hexagon's note of 1 January 2027 on W6).

Marginally bound spherical dust on flat leaves, ds^2 = -dT^2 + |dx + V dT|^2 with V = grad psi radial. The Hessian of
psi has eigenvalues V' (radial) and V/R (twice), so 16 pi rho = 2 sigma_2 = 4 V' V / R + 2 V^2 / R^2, and 2m = R V^2.
With no wavenumber above Lambda in psi, Bernstein's inequality along a diameter gives |V'| <= Lambda S, S = sup|V|, and
Theorem 2.5 gives S <= C sqrt(2 M Lambda), C = 0.7648, M = sup m. At an untrapped sphere |V(R)| < 1, so

    rho(R) <= sigma [ (2/3) S |V(R)| / (Lambda R) + |V(R)|^2 / (3 Lambda^2 R^2) ],        sigma = 6 Lambda^2 / 16 pi.

At R >= 2M this is below sigma [ (2C/3) / sqrt(2 M Lambda) + 1 / (3 (2 M Lambda)^2) ], which is largest at the lightest
horizon, 2 M Lambda = pi/2 (Theorem 2.4), where it is 0.542. An untrapped sphere can carry rho > sigma only inside
Lambda R_* = (A + sqrt(A^2 + 4/3)) / 2, A = (2C/3) sqrt(2 M Lambda), and R_* < 2M for every 2 M Lambda >= pi/2.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  on 400 random falls with no wavenumber above Lambda (Lambda = 1; psi the radial transform of a random spectral
      weight on [0, Lambda], scaled so sup|V| runs from 0.1 to 30), Bernstein holds, |V'| <= Lambda sup|V|, and
      Theorem 2.5 holds, sup|V| <= C sqrt(2 M Lambda).
  P2  on the same falls the local bound holds at every untrapped sphere: rho / bound <= 1.
  P3  on every fall with a trapped sphere whose outermost trapped sphere holds the mass, rho < 0.542 sigma at every
      R outside it.
  P4  the closed forms: the outside bound is 0.542 at 2 M Lambda = pi/2, 0.138 at 14 cutoff lengths and 0.016 at 1000,
      and decreasing in M; Lambda R_* < 2 M Lambda on a grid of 2 M Lambda from pi/2 to 1e6.
  C1  the note's example is behind its horizon: psi = (s/Lambda) cos(Lambda |x|) with s = 2 has V = 0 and rho = sigma s^2
      at the centre, and its sphere at Lambda R = pi/2 has |V| = s > 1, trapped, enclosing the centre.
"""
import numpy as np
from scipy.special import spherical_jn as jn

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


rng = np.random.default_rng(798)
Lam = 1.0
C = 0.7648
sig = 6 * Lam ** 2 / (16 * np.pi)
k = np.linspace(1e-4, Lam, 600); dk = k[1] - k[0]
R = np.linspace(1e-3, 80, 16000)
J1 = jn(1, np.outer(R, k)); J1p = jn(1, np.outer(R, k), derivative=True)

bern = t25 = loc = out = 0.0
n_trap = n_held = 0
for trial in range(400):
    a = np.zeros_like(k)
    for _ in range(rng.integers(1, 5)):
        c0 = rng.uniform(0, Lam); w = rng.uniform(0.02, 0.3)
        a += rng.normal() * np.exp(-0.5 * ((k - c0) / w) ** 2)
    amp = 10 ** rng.uniform(-1, 1.5)
    V = -(J1 * (a * k ** 3)).sum(1) * dk          # psi(r) = int a(k) j0(kr) k^2 dk, V = psi'
    Vp = -(J1p * (a * k ** 4)).sum(1) * dk
    s = amp / np.max(np.abs(V)); V *= s; Vp *= s
    S = np.max(np.abs(V)); m = R * V ** 2 / 2; M = m.max()
    rho = (V ** 2 + 2 * R * V * Vp) / (8 * np.pi * R ** 2)
    bern = max(bern, np.max(np.abs(Vp)) / (Lam * S))
    t25 = max(t25, S / (C * np.sqrt(2 * M * Lam)))
    unt = np.abs(V) < 1
    bound = sig * ((2 / 3) * S * np.abs(V) / (Lam * R) + V ** 2 / (3 * (Lam * R) ** 2))
    loc = max(loc, np.max(rho[unt] / bound[unt]))
    if (~unt).any():
        n_trap += 1
        rh = R[~unt].max()
        if m[R <= rh].max() >= 0.999 * M:
            n_held += 1
            out = max(out, np.max(rho[R > rh]) / sig)
check("P1 Bernstein and Theorem 2.5 hold on 400 random walled falls", bern <= 1 + 1e-9 and t25 <= 1 + 1e-9,
      f"max |V'|/(Lambda S) = {bern:.4f}; max S/(C sqrt(2 M Lambda)) = {t25:.4f}")
check("P2 the local bound holds at every untrapped sphere", loc <= 1 + 1e-9, f"max rho/bound = {loc:.4f}")
check("P3 outside an outermost horizon that holds the mass, rho < 0.542 sigma", n_held > 50 and out < 0.542,
      f"{n_trap} falls with a trapped sphere, {n_held} with the mass held inside; max rho/sigma outside = {out:.4f}")


def outside(y):  # y = 2 M Lambda
    return (2 * C / 3) / np.sqrt(y) + 1 / (3 * y ** 2)


def xstar(y):
    A = (2 * C / 3) * np.sqrt(y)
    return (A + np.sqrt(A ** 2 + 4 / 3)) / 2


ys = np.logspace(np.log10(np.pi / 2), 6, 2000)
vals = outside(ys)
check("P4 the closed forms: 0.542 at the lightest horizon, 0.138 at 14 cutoff lengths, 0.016 at 1000; R_* < 2M",
      abs(outside(np.pi / 2) - 0.542) < 5e-4 and abs(outside(14.0) - 0.138) < 5e-4 and abs(outside(1000.0) - 0.016) < 5e-4
      and np.all(np.diff(vals) < 0) and np.all(xstar(ys) < ys),
      f"{outside(np.pi/2):.4f}, {outside(14.0):.4f}, {outside(1000.0):.4f}; max Lambda R_* / (2 M Lambda) = {np.max(xstar(ys)/ys):.4f}")

s = 2.0
x = np.linspace(1e-6, np.pi / 2, 200001)
Vc = -s * np.sin(x); Vcp = -s * Lam * np.cos(x)
rho0 = (Vc[0] ** 2 + 2 * x[0] * Vc[0] * Vcp[0]) / (8 * np.pi * x[0] ** 2)
check("C1 the note's cosine example: rho = sigma s^2 at the centre, enclosed by the trapped sphere at Lambda R = pi/2",
      abs(rho0 / sig - s ** 2) < 1e-6 and abs(abs(Vc[-1]) - s) < 1e-12 and abs(Vc[-1]) > 1,
      f"rho(0)/sigma = {rho0/sig:.6f}, |V| at Lambda R = pi/2: {abs(Vc[-1]):.6f}")

print(f"\n{sum(ok)}/{len(ok)} checks pass")
raise SystemExit(0 if all(ok) else 1)
