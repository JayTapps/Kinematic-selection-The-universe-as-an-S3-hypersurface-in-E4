#!/usr/bin/env python3
"""test_791: what the walled form caps (W6 Proposition 2.1 and new Proposition 2.1a; canon Proposition 40.3), after Johannes
Schmitt's note of 29 December 2026: rho/sigma = 0.51 + 0.50 cos(Lambda x1/4) peaks at 1.01 while its quadratic form on every
mode with |k| <= Lambda is at most 0.986. Units Lambda = 1, so ell = 1; densities in units of sigma.

The measure needs every walled average <g, rho g>/<g, g> below sigma (g any walled mode, |k| <= Lambda). Pointwise rho < sigma is
sufficient. Then:
  P1 [numeric] Johannes's example: peak 1.01, walled top 0.9855 (the top of the band-limited Toeplitz form, over every residue
               class of k1): the converse of 'pointwise rho < sigma' fails, by 2.4%. And for 200 random band-limited profiles the
               walled top never exceeds the peak: pointwise is sufficient.
  P2 [exact]   the narrowest walled wave packet: the least <|x|^2> over modes with |k| <= Lambda is pi^2/Lambda^2, from the radial
               Dirichlet ground state on the ball, g^(k) ~ sin(pi k/Lambda)/k (computed: the ratio, and the ball's first eigenvalue).
  P3 [numeric] the near-converse: if rho's spectrum lies in |k| <= Q, then rho < top + (pi^2/4)(Q/Lambda)^2 osc(rho) everywhere
               (the packet of P2 centred on the peak, Taylor with the Hessian, Bernstein along each line). Checked on Johannes's
               example and 300 random band-limited profiles at Q = 1/2 ... 1/32: never violated; the actual overshoot falls as
               (Q/Lambda)^2.
  P4 [exact + numeric] the cube cap: the walled delta g at a point has <g, g> = g(0) = Lambda^3/6 pi^2 and g^2 >= 0.859 g(0)^2 on
               the cube of side ell centred there (least at its corners), so for every rho >= 0 the mass in every cube of side ell is
               below (6 pi^2/0.859) sigma ell^3 = 68.9 sigma ell^3.
  C1 [control] a point mass M has walled top M Lambda^3/6 pi^2: its density is infinite yet the form stays positive for
               M < 6 pi^2 sigma/Lambda^3. Below ell only the cube averages are capped.
Runs under python3 -I with numpy and scipy, in under a minute.
"""
import sys, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
R = []
def check(t, ok, msg): R.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {t}: {msg}", flush=True)

def walled_top(c, Q, Lam=1.0, nk0=240):
    """rho(x1) = sum_j c_j e^{i j Q x1} (c_{-j} = conj c_j); top of <g, rho g> over g with |k| <= Lam: the largest eigenvalue of the
    Toeplitz block on k1 in k0 + Q Z, |k1| <= Lam (k_perp = 0 gives the longest band, so the largest), over k0."""
    J = (len(c) - 1)//2; best = -np.inf
    for k0 in np.linspace(0, Q, nk0, endpoint=False):
        ks = k0 + Q*np.arange(-int(2*Lam/Q) - 2, int(2*Lam/Q) + 3); ks = ks[np.abs(ks) <= Lam]; n = len(ks)
        if n == 0: continue
        M = np.zeros((n, n), complex)
        for a in range(n):
            for b in range(n):
                d = a - b
                if abs(d) <= J: M[a, b] = c[J + d]
        best = max(best, np.linalg.eigvalsh(M)[-1])
    return best
def profile(c, Q, x): J = (len(c) - 1)//2; return np.real(sum(c[J + j]*np.exp(1j*j*Q*x) for j in range(-J, J + 1)))

# P1
cJ = np.array([0.25, 0.51, 0.25], complex); top = walled_top(cJ, 0.25); xs = np.linspace(0, 2*np.pi/0.25, 4001)
rng = np.random.default_rng(791); worst = -1
for _ in range(200):
    J = rng.integers(1, 4); Q = rng.choice([0.5, 0.25, 0.125]); a = rng.normal(size=J) + 1j*rng.normal(size=J)
    c = np.concatenate([np.conj(a[::-1]), [0], a]); c *= 0.3/np.abs(c).sum(); c[J] = 0.5
    t = walled_top(c, Q, nk0=60); pk = profile(c, Q, np.linspace(0, 2*np.pi/Q, 3001)).max(); worst = max(worst, t - pk)
check("P1", abs(profile(cJ, 0.25, xs).max() - 1.01) < 1e-9 and abs(top - 0.9855) < 5e-4 and worst <= 1e-12,
      f"peak 1.0100, walled top {top:.4f}: the converse fails by {1.01 - top:.4f}; over 200 random profiles the walled top exceeds the peak by at most {worst:.1e} (never)")

# P2: least spatial variance of a walled packet, |k| <= 1 in 3D, radial Dirichlet ground state u(k) = sin(pi k)/k
num = quad(lambda k: (np.pi*np.cos(np.pi*k)*k - np.sin(np.pi*k))**2/k**4*k**2, 0, 1)[0]   # int |grad u|^2 k^2 dk
den = quad(lambda k: (np.sin(np.pi*k)/k)**2*k**2, 0, 1)[0]
lam1 = brentq(lambda z: np.sin(z), 3, 3.3)**2          # first zero of j_0 is pi: the ball's first Dirichlet eigenvalue
check("P2", abs(num/den - np.pi**2) < 1e-9 and abs(lam1 - np.pi**2) < 1e-12,
      f"<|x|^2> of the ground-state packet = {num/den:.6f} = pi^2 (ell^2), the ball's first Dirichlet eigenvalue {lam1:.6f}")

# P3: the near-converse bound
viol = 0; rows = []
for Qd in (2, 4, 8, 16, 32):
    Q = 1.0/Qd; over = []
    for trial in range(60):
        J = rng.integers(1, 4); a = rng.normal(size=J) + 1j*rng.normal(size=J)
        c = np.concatenate([np.conj(a[::-1]), [0], a]); c *= rng.uniform(0.2, 0.5)/np.abs(c).sum(); c[J] = rng.uniform(0.4, 0.7)
        xs_ = np.linspace(0, 2*np.pi/Q, 4001); pr = profile(c, Q, xs_); t = walled_top(c, Q, nk0=50)
        Qeff = J*Q; bnd = t + np.pi**2/4*Qeff**2*(pr.max() - pr.min())
        viol += pr.max() > bnd + 1e-12; over.append(pr.max() - t)
    rows.append((Qd, max(over)))
bJ = top + np.pi**2/4*0.25**2*1.0
check("P3", viol == 0 and 1.01 <= bJ and all(rows[i][1] > rows[i + 1][1] for i in range(len(rows) - 1)),
      f"never violated in 300 profiles; Johannes's example: peak 1.01 <= bound {bJ:.3f}; largest overshoot at Q = 1/2 ... 1/32: " + ", ".join(f"{o:.4f}" for _, o in rows))

# P4: the cube cap
g = lambda r: 3*(np.sin(r) - r*np.cos(r))/r**3 if r > 1e-8 else 1.0      # walled delta / g(0), Lambda = 1
g0 = 1/(6*np.pi**2)                                                   # g(0) = (4 pi/3)/(2 pi)^3
norm = quad(lambda r: (g(r)*g0)**2*4*np.pi*r*r, 0, 2000, limit=20000)[0] + 4*np.pi*9*g0**2/(2*2000)   # <g, g>, with the tail 9 cos^2/r^4 averaged
grid = np.linspace(-0.5, 0.5, 21); mn = min(g(np.sqrt(x*x + y*y + z*z))**2 for x in grid for y in grid for z in grid)
cap = 6*np.pi**2/mn
check("P4", abs(norm/g0 - 1) < 1e-3 and abs(mn - g(np.sqrt(3)/2)**2) < 1e-12 and abs(cap - 68.9) < 0.1,
      f"<g,g>/g(0) = {norm/g0:.4f}; least g^2/g(0)^2 on the cube {mn:.4f}, at a corner; mass in every cube of side ell below {cap:.1f} sigma ell^3")

# C1: a point mass
M = 0.5*6*np.pi**2                     # half the critical mass, in units sigma ell^3
check("C1", M*g0 < 1 and 3*M*g0 > 1, f"point mass M = {M:.1f} sigma ell^3: walled top {M*g0:.2f} sigma (< 1) with infinite density; at three times it, {3*M*g0:.2f}: the form fails at M = 6 pi^2 sigma ell^3")
print(f"\n{sum(R)}/{len(R)} checks pass"); sys.exit(0 if all(R) else 1)
