#!/usr/bin/env python3
"""
test_618 -- COLLAPSE ON A CLOSED LEAF: THE DIOSI-PENROSE ENERGY AS THE DIRICHLET ENERGY OF TWO LIFTS, THE l = 1 MODE AS A
            DIFFEOMORPHISM (OBATA), AND THE QUANTUM JEANS SCALE WITH LOCAL GRAVITY

For W8 (draft sections 2-4 and Appendix V).

Conventions. G, hbar, m explicit. Newtonian potential Phi with Laplacian 4 pi G rho. Unit S^3 with degree-l harmonics,
lambda_l = l(l + 2); a leaf of radius a.

PRE-REGISTERED:
  P1 [exact] Diosi-Penrose: for d rho = rho_A - rho_B, the Dirichlet form (1/8 pi G) int |grad(Phi_A - Phi_B)|^2 equals
     the double integral (G/2) iint d rho(x) d rho(y)/|x - y|; both equal 2 pi G int |d rho^(k)|^2/k^2 d^3k/(2 pi)^3
     (symbolic in Fourier space), and for two Gaussian blobs of mass m and width s displaced by d both give
     G m^2 [2/(sqrt(pi) s) - (2/d) erf(d/(2 s))] (numeric, three displacements, 1e-10 relative). [Re-posed: the
     closed form is G m^2 [1/(sqrt(pi) s) - (1/d) erf(d/(2 s))]; see below.]
  P2 [exact] Obata on the unit S^3: the l = 1 harmonic Y = cos chi has Hess Y = -Y gamma (all components), so the l = 1
     dent is a diffeomorphism (restacking), not a physical density mode.
  P3 [exact] The closed-leaf quantum Jeans relation: with the linearised quantum potential d Q = hbar^2 lambda d rho/
     (4 m rho0 a^2) and local gravity (d'' = ... + 4 pi G rho0 d), a mode of degree l has omega^2 = hbar^2 lambda^2/
     (4 m^2 a^4) - 4 pi G rho0; the l = 2 mode is stable iff rho0 < 4 hbar^2/(pi G m^2 a^4).
  P4 [exact] The non-local factor lambda/(lambda - 3) that a potential-driven gravity term would carry is 8/5 at l = 2:
     the size of the error that local growth removes.

Re-posed checks (first run, 2 November 2026): P1 failed by a factor of exactly 2 (relative deviation 0.5) in its
Gaussian closed form, which was the script's own error. With self-energy U_AA = m^2/(sqrt(pi) s) and interaction
U_AB = m^2 erf(d/2s)/d, (G/2)(U_AA + U_BB - 2 U_AB) = G m^2 [1/(sqrt(pi) s) - erf(d/2s)/d]; the registered form doubled
it. The symbolic identity (the Dirichlet form equals the double integral) passed in the first run, and the Fourier
evaluation is unchanged. All other checks passed in the first run.
"""
import sys
import time
import numpy as np
import sympy as sp
from scipy import integrate, special

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact + numeric] the Diosi-Penrose energy: Dirichlet form = double integral")
k, G, rk = sp.symbols("k G rho_k", positive=True)
Phik = -4 * sp.pi * G * rk / k ** 2
dirichlet = k ** 2 * Phik ** 2 / (8 * sp.pi * G)           # density in k-space of (1/8piG)|grad Phi|^2
double = G / 2 * rk ** 2 * 4 * sp.pi / k ** 2               # (G/2) rho_k^2 times the Fourier transform of 1/|x|
ok1a = sp.simplify(dirichlet - double) == 0 and sp.simplify(dirichlet - 2 * sp.pi * G * rk ** 2 / k ** 2) == 0


def EG_fourier(m, s, d, Gv=1.0):
    # two Gaussians: rho_hat = m e^{-k^2 s^2/2}; d rho_hat = rho_hat (1 - e^{i k.d}); |.|^2 = 2 rho_hat^2 (1 - cos k.d)
    # angular average of cos(k.d) = sin(kd)/(kd)
    f = lambda kk: 2 * np.pi * Gv * (m ** 2 * np.exp(-kk ** 2 * s ** 2) * 2 * (1 - np.sin(kk * d) / (kk * d))) / kk ** 2 \
        * 4 * np.pi * kk ** 2 / (2 * np.pi) ** 3
    return integrate.quad(f, 0, np.inf, limit=400, epsabs=1e-15, epsrel=1e-13)[0]


EG_closed = lambda m, s, d, Gv=1.0: Gv * m ** 2 * (1 / (np.sqrt(np.pi) * s) - (1 / d) * special.erf(d / (2 * s)))
devs = [abs(EG_fourier(1.0, 0.3, d) / EG_closed(1.0, 0.3, d) - 1) for d in (0.2, 1.0, 4.0)]
check("Dirichlet form = (G/2) double integral = 2piG int |d rho_k|^2/k^2; Gaussian closed form", ok1a and max(devs) < 1e-10,
      f"max rel dev {max(devs):.1e}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] Obata: Hess Y1 = -Y1 gamma on the unit S^3")
chi, th, ph = sp.symbols("chi theta phi", positive=True)
X = (chi, th, ph)
gm = sp.diag(1, sp.sin(chi) ** 2, sp.sin(chi) ** 2 * sp.sin(th) ** 2)
gi = gm.inv()
Gam = [[[sum(gi[i, l] * (sp.diff(gm[l, j], X[kk]) + sp.diff(gm[l, kk], X[j]) - sp.diff(gm[j, kk], X[l])) for l in range(3)) / 2
         for kk in range(3)] for j in range(3)] for i in range(3)]
Y = sp.cos(chi)
Hess = sp.Matrix(3, 3, lambda j, kk: sp.diff(Y, X[j], X[kk]) - sum(Gam[i][j][kk] * sp.diff(Y, X[i]) for i in range(3)))
check("Hess(cos chi) = -cos chi * gamma", sp.simplify(Hess + Y * gm) == sp.zeros(3))

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] the closed-leaf quantum Jeans relation with local gravity")
hb, m, rho0, a, lam, om = sp.symbols("hbar m rho0 a lambda omega", positive=True)
# d'' = (1/m) * (-Laplacian) acting on dQ / rho0 ... : linearised Madelung: d_t^2 d = -(lambda/a^2) (dQ/m) + 4 pi G rho0 d
dQ_over_d = hb ** 2 * lam / (4 * m * a ** 2)                 # dQ = hbar^2 lambda (d rho/rho0)/(4 m a^2)
omega2 = (lam / a ** 2) * dQ_over_d / m - 4 * sp.pi * G * rho0
ok3a = sp.simplify(omega2 - (hb ** 2 * lam ** 2 / (4 * m ** 2 * a ** 4) - 4 * sp.pi * G * rho0)) == 0
thr = sp.solve(sp.Eq(omega2.subs(lam, 8), 0), rho0)[0]
ok3b = sp.simplify(thr - 4 * hb ** 2 / (sp.pi * G * m ** 2 * a ** 4)) == 0
check("omega^2 = hbar^2 lambda^2/(4 m^2 a^4) - 4 pi G rho0; l = 2 stable iff rho0 < 4 hbar^2/(pi G m^2 a^4)", ok3a and ok3b,
      f"threshold {thr}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] the non-local factor at l = 2")
check("lambda/(lambda - 3) = 8/5 at lambda = 8", sp.Rational(8, 8 - 3) == sp.Rational(8, 5))

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_618: FAILURES:", FAILURES)
    sys.exit(1)
print("test_618: ALL PASS")
