#!/usr/bin/env python3
"""
test_620 -- HARTLE'S FRAME-DRAGGING WEIGHT j IS THE RECIPROCAL OF THE FOCUSING FACTOR F OF RADIAL LIGHT: j = 1/F

For R3 and R2 (R2's Theorem 3.2: N = N_tilt F, N_tilt = sqrt(1 - 2Gm/r), F = exp(-4 pi G int_r^R r' g_rr (rho + p_r) dr')).

Conventions. G explicit. Static spherical star, ds^2 = -e^nu dt^2 + e^lambda dr^2 + r^2 dOmega^2, e^{-lambda} = 1 - 2Gm/r,
N = e^{nu/2}. Hartle (1967): with omega the frame-dragging rate and bar-omega = Omega - omega,
(1/r^4) d/dr (r^4 j d bar-omega/dr) + (4/r) (dj/dr) bar-omega = 0, j = e^{-(nu + lambda)/2}.

PRE-REGISTERED:
  P1 [exact] j = e^{-(nu+lambda)/2} = 1/(N sqrt(g_rr)), and with N_tilt = e^{-lambda/2}, F := N/N_tilt = N sqrt(g_rr),
     so j = 1/F identically.
  P2 [exact] For the static spherical metric, G^r_r - G^t_t = e^{-lambda}(nu' + lambda')/r; with the perfect-fluid
     source (G^r_r - G^t_t = 8 pi G (p + rho)) this gives (nu + lambda)' = 8 pi G r e^lambda (rho + p), hence
     (ln j)' = -4 pi G r g_rr (rho + p) = -(ln F)' (R2's focusing integrand); with j(R) = F(R) = 1 at the surface, j = 1/F.
     So the term (4/r) j' bar-omega in Hartle's equation is -16 pi G g_rr (rho + p) j bar-omega: the momentum
     (rho + p)(Omega - omega) that drags frames, weighted by the focusing.
  P3 [numeric] Uniform star (Schwarzschild interior, 2GM/R = 0.6, G = M = 1): 1/(N sqrt(g_rr)) equals R2's
     F = exp(-4 pi int_r^R r' g_rr (rho + p) dr') at r/R = 0, 0.25, 0.5, 0.75, 1 (quadrature, 1e-10).
  P4 [exact] Outside the star j = 1, Hartle's equation is (r^4 bar-omega')' = 0, and the solution decaying to Omega at
     infinity... with bar-omega = Omega - omega and omega -> 0: omega = 2 G J/r^3 (frame dragging in vacuum), from
     r^4 omega' = -6 G J.

Re-posed checks (first run, 2 November 2026): P1 failed in sympy only. sqrt(e^lambda) was not reduced to e^{lambda/2}
because the metric functions were declared without being real. They are now declared real, and the square root is
combined with powsimp. P2-P4 passed in the first run, including the numerical identity P3 (to 9e-16).
"""
import sys
import time
import numpy as np
import sympy as sp
from scipy import integrate

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


r, G = sp.symbols("r G", positive=True)
nu = sp.Function("nu", real=True)(r)
lam = sp.Function("lambda", real=True)(r)

# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] j = 1/(N sqrt g_rr) = 1/F")
N = sp.exp(nu / 2)
grr = sp.exp(lam)
j = sp.exp(-(nu + lam) / 2)
Ntilt = sp.exp(-lam / 2)
F = N / Ntilt
check("j = 1/(N sqrt g_rr) = 1/F", sp.simplify(sp.powsimp(j - 1 / (N * sp.sqrt(grr)), force=True)) == 0 and sp.simplify(j * F - 1) == 0)

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] (ln j)' = -4 pi G r g_rr (rho + p) = -(ln F)'")
t, th, ph = sp.symbols("t theta phi", real=True)
coords = (t, r, th, ph)
g = sp.diag(-sp.exp(nu), sp.exp(lam), r ** 2, r ** 2 * sp.sin(th) ** 2)
gi = g.inv()
n = 4
Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, jj], coords[k]) + sp.diff(g[l, k], coords[jj]) - sp.diff(g[jj, k], coords[l]))
                         for l in range(n)) / 2) for k in range(n)] for jj in range(n)] for i in range(n)]


def ricci(a_, b_):
    return sp.simplify(sum(sp.diff(Gam[i][a_][b_], coords[i]) for i in range(n)) - sum(sp.diff(Gam[i][a_][i], coords[b_]) for i in range(n))
                       + sum(Gam[i][i][l] * Gam[l][a_][b_] - Gam[i][b_][l] * Gam[l][a_][i] for i in range(n) for l in range(n)))


Ric = sp.diag(*[ricci(i, i) for i in range(4)])
Rs = sp.simplify(sum(gi[i, i] * Ric[i, i] for i in range(4)))
Gmix = [sp.simplify(gi[i, i] * Ric[i, i] - Rs / 2) for i in range(4)]       # G^i_i
diff_rt = sp.simplify(Gmix[1] - Gmix[0])
ok2a = sp.simplify(diff_rt - sp.exp(-lam) * (sp.diff(nu, r) + sp.diff(lam, r)) / r) == 0
rho, p = sp.symbols("rho p", positive=True)
nl_prime = sp.solve(sp.Eq(sp.exp(-lam) * sp.Symbol("S") / r, 8 * sp.pi * G * (p + rho)), sp.Symbol("S"))[0]  # S = (nu + lambda)'
dlnj = -nl_prime / 2
dlnF = 4 * sp.pi * G * r * sp.exp(lam) * (rho + p)
ok2b = sp.simplify(dlnj + dlnF) == 0
check("G^r_r - G^t_t = e^{-lambda}(nu' + lambda')/r; (ln j)' = -4 pi G r g_rr (rho + p) = -(ln F)'", ok2a and ok2b)

# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] uniform star: 1/(N sqrt g_rr) = R2's F")
Gv, Mv = 1.0, 1.0
R = 2 * Gv * Mv / 0.6
rho0 = 3 * Mv / (4 * np.pi * R ** 3)
m_ = lambda rr: Mv * (rr / R) ** 3
grr_ = lambda rr: 1 / (1 - 2 * Gv * m_(rr) / rr) if rr > 0 else 1.0
s_ = lambda rr: np.sqrt(1 - 2 * Gv * Mv * rr ** 2 / R ** 3)
sR = np.sqrt(1 - 2 * Gv * Mv / R)
N_ = lambda rr: (3 * sR - s_(rr)) / 2
p_ = lambda rr: rho0 * (s_(rr) - sR) / (3 * sR - s_(rr))
Ff = lambda rr: np.exp(-4 * np.pi * Gv * integrate.quad(lambda x: x * grr_(x) * (rho0 + p_(x)), rr, R, epsabs=1e-14, epsrel=1e-13)[0])
devs = [abs(1 / (N_(x * R) * np.sqrt(grr_(x * R))) - 1 / Ff(x * R)) for x in (0.0, 0.25, 0.5, 0.75, 1.0)]
check("1/(N sqrt g_rr) = 1/F at r/R = 0..1 (i.e. j = 1/F)", max(devs) < 1e-10, f"max dev {max(devs):.1e}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [exact] vacuum: omega = 2GJ/r^3")
J = sp.symbols("J", positive=True)
om = 2 * G * J / r ** 3
ok4 = sp.simplify(sp.diff(r ** 4 * sp.diff(-om, r), r)) == 0 and sp.simplify(r ** 4 * sp.diff(om, r) + 6 * G * J) == 0
check("(r^4 bar-omega')' = 0 with omega = 2GJ/r^3; r^4 omega' = -6GJ", ok4)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_620: FAILURES:", FAILURES)
    sys.exit(1)
print("test_620: ALL PASS")
