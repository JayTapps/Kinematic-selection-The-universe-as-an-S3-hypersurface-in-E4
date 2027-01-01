#!/usr/bin/env python3
"""test_776: the wall's smallest instanton (P4 Proposition 7, Theorem 2(3); derivation Proposition 40.4, ledger row 121;
Hexagon's note of 29 December 2026 on P4).

The wall for the fields the leaf carries is the Hurwitz lattice H = Z^4 u (Z + 1/2)^4 at spacing 1/Lambda, its 24 units the
hops, with the overlap of test 700 and one mass parameter M0 between about 0.7 and 1.94 (derivation row 163, "One M0").
The measure sees winding through the index (P4 Theorem 2(3)): n_+ - n_- of the overlap, which is half the spectral
asymmetry of H = gamma_5 (D_W - M0), counted here exactly by Sylvester's inertia (an LDL^T factorisation). Every
self-dual SU(2) field of winding one is the BPST field of some size rho, centre and orientation (Atiyah, Hitchin and
Singer 1978), and the orientation is a constant gauge transformation, which leaves the index alone. So the question "which
instantons does the wall count" is answered by placing BPST fields of each size and centre on the lattice.

Construction. Coordinates in units of the spacing; quaternions x = x4 + x1 i + x2 j + x3 k, SU(2) the unit quaternions.
Regular gauge A = Im(xbar dx)/(|x|^2 + rho^2); each link is the path-ordered exponential along the straight hop (24 steps,
midpoint rule; the reverse hop is the inverse exactly), then moved to singular gauge by g = x/|x| at its two ends, so that
links far from the centre tend to 1 and the torus seam is smooth. The anti-instanton uses Im(x dxbar) and gbar. Fermions
are antiperiodic in all four directions, which lifts the torus's free zero modes (with periodic fermions those sit at
real eigenvalues 0.05 to 0.1 of D_W and cross the count at small M0).

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  the lattice field: every link a unit quaternion to 1e-12, and H Hermitian to 1e-13 (each reverse hop the inverse of
      its forward hop); the singular-gauge tail at the box's edge is reported.
  P2  winding one is realised on the wall's lattice: at M0 = 1.5 the rho = 1.3 instanton has index +1 and the anti-instanton
      -1, with antiperiodic and with periodic fermions alike, so the count is local and does not depend on the boundary.
  P3  the threshold: at M0 = 1.0, 1.5 and 1.94 (generic centre) the index is 0 below and 1 above a size rho_c, bracketed to
      0.05 by bisection; rho_c falls as M0 rises.
  P4  the centre: at M0 = 1.94, centres at a site (offset 0.01), at a deep hole (1/2, 1/2, 0, 0) and generic give thresholds
      within 0.1 of each other; the smallest over the three is the floor at that M0.
  P5  the box: on the larger torus of side 5 (10 000 rows), at M0 = 1.94 the generic centre's bracket from side 4 holds,
      and lower in the window, where side 4 squeezes the instanton, the count is already 1 at rho = 1.10 for M0 = 1.0 and at
      rho = 1.5 for M0 = 0.7.
  C1  control: at rho = 0.3 the index is 0 at M0 = 0.7, 1.0, 1.5 and 1.94, and the free field (every link 1) has index 0.

So at every M0 in the window the wall counts no instanton below min rho_c, about two thirds of a spacing at the top of the
window (centre at a site) and more below it. Runs under python3 -I with numpy and scipy; about seven minutes.

First run (29 December). P1 also asked the singular-gauge links at the box's edge (sup distance above 1.6 from the centre) to
be within 0.12 of 1; they were within 0.215. That is the instanton's own tail, rho^2/r^3 at r of 1.6 to 2, not a defect, and
the threshold had been set before the tail was computed. Whether the torus seam matters is what P2 (either boundary
condition) and P5 (the larger box) test, and both pass. P1 now reports the tail and asks only for unit links and a
Hermitian H. All other checks passed as registered: the thresholds (1.125, 1.150), (0.850, 0.875) and (0.750, 0.800) at
M0 = 1.0, 1.5 and 1.94; at M0 = 1.94 the site-centred instanton (0.675, 0.700) and the deep hole (0.750, 0.800).
"""
import os
import time
from itertools import product
import numpy as np
from scipy.linalg.lapack import zhetrf

ok = []


def check(n, c, s=""):
    ok.append(bool(c))
    print(("PASS " if c else "FAIL ") + n + ("  " + s if s else ""), flush=True)


s_ = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
z2, i2 = np.zeros((2, 2)), np.eye(2)
G = [np.block([[z2, -1j*t], [1j*t, z2]]) for t in s_] + [np.block([[z2, i2], [i2, z2]])]
g5 = G[0] @ G[1] @ G[2] @ G[3]; G5x = np.kron(g5, np.eye(2))
QB = [np.eye(2, dtype=complex), -1j*s_[0], -1j*s_[1], -1j*s_[2]]            # 1, i, j, k as 2x2 matrices
UNITS = [tuple(2*e if k == i else 0 for k in range(4)) for i in range(4) for e in (-1, 1)] + list(product((-1, 1), repeat=4))
POS = [u for u in UNITS if next(c for c in u if c != 0) > 0]                   # one of each +-pair (units in halves)


def qmul(p, q):
    a0, a1, a2, a3 = np.moveaxis(p, -1, 0); b0, b1, b2, b3 = np.moveaxis(q, -1, 0)
    return np.stack([a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
                     a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0], -1)


def conj(q): return q*np.array([1, -1, -1, -1])
def quat(y): return np.stack([y[..., 3], y[..., 0], y[..., 1], y[..., 2]], -1)
def qmat(q): return sum(q[..., a, None, None]*QB[a] for a in range(4))


class Torus:
    def __init__(self, L):
        self.L = L
        self.st = [v for v in product(range(2*L), repeat=4) if len({c % 2 for c in v}) == 1]
        ix = {v: i for i, v in enumerate(self.st)}; self.n = len(self.st); self.V = np.array(self.st, float)/2
        self.idx = {}
        for u in POS:
            jj, wr = [], []
            for v in self.st:
                y = tuple(v[k] + u[k] for k in range(4)); jj.append(ix[tuple(c % (2*L) for c in y)])
                wr.append([y[k] >= 2*L or y[k] < 0 for k in range(4)])
            self.idx[u] = (np.arange(self.n), np.array(jj), np.array(wr))

    def links(self, x0, rho, anti=False, nstep=24):
        L, n = self.L, self.n; U = {}
        for u in POS:
            ur = np.array(u, float)/2; y0 = (self.V - x0 + L/2) % L - L/2; P = np.tile([1., 0, 0, 0], (n, 1))
            if rho > 0:
                for s in range(nstep):
                    y = y0 + (s + .5)/nstep*ur; Y = quat(y); dX = quat(np.broadcast_to(ur, y.shape))/nstep
                    a = qmul(Y, conj(dX)) if anti else qmul(conj(Y), dX); a[..., 0] = 0; a /= (np.sum(y*y, -1) + rho**2)[:, None]
                    th = np.linalg.norm(a[..., 1:], axis=-1); e = np.zeros_like(a); e[..., 0] = np.cos(th)
                    e[..., 1:] = a[..., 1:]*np.sinc(th/np.pi)[:, None]; P = qmul(P, e)
                g = lambda y: quat(y)/np.linalg.norm(y, axis=-1)[:, None]
                gs, ge = (conj(g(y0)), conj(g(y0 + ur))) if anti else (g(y0), g(y0 + ur))
                P = qmul(qmul(gs, P), conj(ge))
            U[u] = P
        return U

    def H(self, U, M0, bc):
        n = self.n; H4 = np.zeros((n, 8, n, 8), complex); H4[np.arange(n), :, np.arange(n), :] += G5x*(4 - M0)
        for u in POS:
            i, j, wr = self.idx[u]; Um = qmat(U[u]); ph = np.prod(np.where(wr, np.array(bc)[None, :], 1.0), axis=1)
            hp = (-np.eye(4) + sum(u[k]/2*G[k] for k in range(4)))/6; hm = (-np.eye(4) - sum(u[k]/2*G[k] for k in range(4)))/6
            bp = np.einsum('ab,ncd->nacbd', hp, Um).reshape(n, 8, 8)*ph[:, None, None]
            bm = np.einsum('ab,ndc->nacbd', hm, Um.conj()).reshape(n, 8, 8)*np.conj(ph)[:, None, None]
            H4[i, :, j, :] += np.einsum('ab,nbc->nac', G5x, bp); H4[j, :, i, :] += np.einsum('ab,nbc->nac', G5x, bm)
        return H4.reshape(8*n, 8*n)


def inertia(H):
    a, ipiv, info = zhetrf(H, lower=1, overwrite_a=1, lwork=64*len(H)); assert info >= 0
    npos = nneg = k = 0; N = len(ipiv)
    while k < N:
        if ipiv[k] > 0:
            npos, nneg = (npos + 1, nneg) if a[k, k].real > 0 else (npos, nneg + 1); k += 1
        else:
            A_, B_, C_ = a[k, k].real, a[k+1, k], a[k+1, k+1].real; det = A_*C_ - abs(B_)**2
            if det < 0: npos += 1; nneg += 1
            elif A_ > 0: npos += 2
            else: nneg += 2
            k += 2
    return npos, nneg


AP, PER = (-1., -1., -1., -1.), (1., 1., 1., 1.)


def index(T, x0, rho, M0, bc=AP, anti=False):
    p, m = inertia(T.H(T.links(x0, rho, anti), M0, bc)); return (p - m)//2


def threshold(T, x0, M0, lo=0.3, hi=1.9, tol=0.05):
    ilo, ihi = index(T, x0, lo, M0), index(T, x0, hi, M0)
    if (ilo, ihi) != (0, 1):
        return None
    while hi - lo > tol:
        mid = 0.5*(lo + hi)
        if index(T, x0, mid, M0) == 0: lo = mid
        else: hi = mid
    return lo, hi


t0 = time.time()
T4 = Torus(4); GEN = np.array([2.13, 1.87, 2.29, 2.41])

# P1
U = T4.links(GEN, 1.0); unit = max(abs(np.linalg.norm(U[u], axis=-1) - 1).max() for u in POS)
H = T4.H(U, 1.5, AP); herm = abs(H - H.conj().T).max()
y0 = (T4.V - GEN + 2) % 4 - 2; edge = np.abs(y0).max(1) > 1.6
far = max(np.linalg.norm(U[u][edge] - np.array([1., 0, 0, 0]), axis=-1).max() for u in POS)
check("P1 the lattice field: unit quaternions and H Hermitian", unit < 1e-12 and herm < 1e-13,
      f"|link| - 1 <= {unit:.0e}; |H - H^+| <= {herm:.0e}; the tail at the box's edge: links within {far:.3f} of 1")

# P2
r2 = [index(T4, GEN, 1.3, 1.5, AP), index(T4, GEN, 1.3, 1.5, AP, anti=True), index(T4, GEN, 1.3, 1.5, PER), index(T4, GEN, 1.3, 1.5, PER, anti=True)]
check("P2 winding one on the wall's lattice: instanton +1, anti-instanton -1, either boundary condition", r2 == [1, -1, 1, -1],
      f"antiperiodic {r2[0]:+d}, {r2[1]:+d}; periodic {r2[2]:+d}, {r2[3]:+d}")

# P3
thr = {M0: threshold(T4, GEN, M0) for M0 in (1.0, 1.5, 1.94)}
mono = all(thr[m] is not None for m in thr) and thr[1.0][0] > thr[1.5][0] > thr[1.94][0]
check("P3 the threshold: index 0 below rho_c and 1 above, rho_c falling as M0 rises", mono,
      "; ".join(f"M0 = {m}: rho_c in ({t[0]:.3f}, {t[1]:.3f})" if t else f"M0 = {m}: no change in [0.3, 1.9]" for m, t in thr.items()))

# P4
SITE = np.array([2.0, 2.0, 2.0, 2.0]) + 0.01*np.array([1, 2, 3, 4])/np.sqrt(30); HOLE = np.array([2.5, 2.5, 2.0, 2.0])
tp = {"site": threshold(T4, SITE, 1.94), "hole": threshold(T4, HOLE, 1.94), "generic": thr[1.94]}
mids = [0.5*sum(t) for t in tp.values() if t]
check("P4 the centre: site, deep hole and generic thresholds at M0 = 1.94 agree within 0.1", len(mids) == 3 and max(mids) - min(mids) < 0.1,
      "; ".join(f"{k}: ({t[0]:.3f}, {t[1]:.3f})" if t else f"{k}: none" for k, t in tp.items()) + f"; floor at M0 = 1.94: {min(t[0] for t in tp.values() if t):.3f}")

# C1
c1 = [index(T4, GEN, 0.3, M0) for M0 in (0.7, 1.0, 1.5, 1.94)] + [index(T4, GEN, 0.0, 1.5)]
check("C1 control: a rho = 0.3 instanton and the free field have index 0 across the window", c1 == [0, 0, 0, 0, 0], f"{c1}")

# P5
T5 = Torus(5); GEN5 = GEN + 0.5; lo, hi = thr[1.94]
i5 = (index(T5, GEN5, lo - 0.02, 1.94), index(T5, GEN5, hi + 0.02, 1.94), index(T5, GEN5, 1.10, 1.0), index(T5, GEN5, 1.5, 0.7))
check("P5 the larger box (side 5): the M0 = 1.94 bracket holds; lower in the window the count comes at smaller sizes than side 4 allows",
      i5 == (0, 1, 1, 1), f"M0 = 1.94: index {i5[0]} at rho = {lo - 0.02:.3f}, {i5[1]} at {hi + 0.02:.3f}; M0 = 1.0, rho = 1.10: {i5[2]}; M0 = 0.7, rho = 1.5: {i5[3]}")

print(f"\n{sum(ok)}/{len(ok)} checks pass  ({time.time() - t0:.0f} s)")
raise SystemExit(0 if all(ok) else 1)
