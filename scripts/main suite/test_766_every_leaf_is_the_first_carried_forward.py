#!/usr/bin/env python3
"""test_766: every leaf of a history is the first leaf carried forward, and contact at |grad tau| > 1 is a kink
(W7 Proposition 5.1a; Hexagon's note of 29 December 2026 on W7).

A history of the base is a stack: by (P) and the derivation's Definition 1.1 its leaves are the level sets of matter's
proper time tau, each a smooth embedded hypersurface of E^4, and tau grows along the advance at dtau/dn = 1/u_w >= 1
(W4, Proposition 6.1). Where grad tau != 0 the implicit function theorem makes each level set one sheet, and the flow of
X = grad tau / |grad tau|^2 (X . grad tau = 1) carries each leaf diffeomorphically onto every later one. So every leaf
is the first leaf, a nucleated round three-sphere (derivation, Proposition 31.1), carried forward.

The note's family: in cylindrical coordinates (r, theta, z, w) on E^4, x = r cos theta, y = r sin theta, with
q = (r - 5)^2 + (theta - pi)^2 + z^2 + w^2, theta in [0, 2 pi), and tau = 2q. For 9 <= q < pi^2 the level sets are
embedded three-spheres with |grad tau| > 1; at q = pi^2 they touch where theta = 0 meets theta = 2 pi.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  the note's example holds below contact: for q0 in [9, pi^2) the level set keeps theta strictly inside (0, 2 pi)
      and r > 0, so it is the image of a round three-sphere under a diffeomorphism (embedded), and |grad tau| > 1 on it.
  P2  at contact tau is not differentiable: at p = (x, y, z, w) = (5, 0, 0, 0) its derivative along y is -4 pi/5 from
      y > 0 and +4 pi/5 from y < 0. p is a ridge: tau(p +- h e_y) < tau(p). One-sided gradients are opposite.
  P3  the contact level set is not a hypersurface: near p it is the two sheets y = +(5/2 pi) s^2 and y = -(5/2 pi) s^2,
      s^2 = (x - 5)^2 + z^2 + w^2, which meet only at p. Past contact (q = pi^2 + 0.5) the level sets are creased where
      theta = 0 meets 2 pi: the one-sided normals there differ by a finite angle.
  P4  a smooth stack with non-convex leaves: tau = |x| / f(x/|x|) with f(u) = 1 + 0.6 (u1^2 - u2^2), smooth on S^3, a
      peanut-shaped leaf (in the (x1, x2) plane its profile is 1 + 0.6 cos 2 phi, curvature of both signs). The flow of grad tau/|grad tau|^2 from tau = 1
      lands on tau = 2 to 1e-8, injectively (no two of 600 start points land within 1e-3 of each other), and is
      reversed by the backward flow to 1e-7.
  C1  control: the note's own tau is a stack before contact. Its flow carries q = 9 onto q = 9.8 the same way.
"""
import numpy as np

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


PI = np.pi
rng = np.random.default_rng(759)


def cyl(X):
    x, y, z, w = X[..., 0], X[..., 1], X[..., 2], X[..., 3]
    r = np.hypot(x, y)
    th = np.mod(np.arctan2(y, x), 2 * PI)
    return r, th, z, w


def tau_note(X):
    r, th, z, w = cyl(X)
    return 2 * ((r - 5) ** 2 + (th - PI) ** 2 + z ** 2 + w ** 2)


def grad_tau_note(X):
    # analytic gradient of tau = 2q off the cut: grad q = 2(r-5) e_r + 2(theta-pi)/r e_theta + 2 z e_z + 2 w e_w
    r, th, z, w = cyl(X)
    er = np.stack([np.cos(th), np.sin(th)], -1)
    et = np.stack([-np.sin(th), np.cos(th)], -1)
    gxy = 2 * (2 * (r - 5))[..., None] * er + 2 * (2 * (th - PI) / r)[..., None] * et
    return np.concatenate([gxy, (4 * z)[..., None], (4 * w)[..., None]], -1)


def sphere_points(n):
    v = rng.normal(size=(n, 4))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def note_level_set(q0, n):
    u = sphere_points(n) * np.sqrt(q0)            # round sphere about (r, theta, z, w) = (5, pi, 0, 0)
    r, th, z, w = 5 + u[:, 0], PI + u[:, 1], u[:, 2], u[:, 3]
    return np.stack([r * np.cos(th), r * np.sin(th), z, w], -1), r, th


# P1
worst_margin, worst_grad, worst_r = np.inf, np.inf, np.inf
for q0 in [9.0, 9.3, 9.6, 9.8, PI ** 2 - 1e-3]:
    X, r, th = note_level_set(q0, 20000)
    worst_margin = min(worst_margin, th.min(), 2 * PI - th.max())
    worst_r = min(worst_r, r.min())
    g = np.linalg.norm(grad_tau_note(X), axis=1)
    worst_grad = min(worst_grad, g.min())
    assert np.allclose(tau_note(X), 2 * q0, atol=1e-9)
check("P1 below contact: embedded three-spheres with |grad tau| > 1",
      worst_margin > 0 and worst_r > 0 and worst_grad > 1,
      f"min distance of theta from the cut {worst_margin:.2e} rad, min r {worst_r:.3f}, min |grad tau| {worst_grad:.3f}")

# P2
p = np.array([5.0, 0.0, 0.0, 0.0])
ey = np.array([0.0, 1.0, 0.0, 0.0])
t0 = tau_note(p)
hs = [1e-3, 1e-4, 1e-5]
right = [(tau_note(p + h * ey) - t0) / h for h in hs]
left = [(t0 - tau_note(p - h * ey)) / h for h in hs]
ridge = all(tau_note(p + s * h * ey) < t0 for h in hs for s in (1, -1))
check("P2 at contact tau has opposite one-sided derivatives across p (a ridge)",
      abs(t0 - 2 * PI ** 2) < 1e-12 and abs(right[-1] + 4 * PI / 5) < 1e-3 and abs(left[-1] - 4 * PI / 5) < 1e-3 and ridge,
      f"tau(p) = {t0:.6f} (2 pi^2 = {2 * PI ** 2:.6f}); d/dy from y>0 {right[-1]:+.5f}, from y<0 {left[-1]:+.5f}, 4pi/5 = {4 * PI / 5:.5f}")

# P3: the two sheets near p, solved exactly for y at given (x, z, w), and the crease past contact
def solve_y(x, z, w, target, sign):
    # bisection on y in the half-space of the given sign, near the cut
    lo, hi = (0.0, 0.5) if sign > 0 else (-0.5, 0.0)
    f = lambda y: tau_note(np.array([x, y, z, w])) - target
    a, b = lo, hi
    # tau falls away from the cut on both sides, so tau(y) - target changes sign between the cut and |y| = 0.5
    fa, fb = f(a if sign > 0 else b), f(b if sign > 0 else a)
    a, b = (a, b) if sign > 0 else (b, a)
    for _ in range(200):
        m = 0.5 * (a + b)
        if np.sign(f(m)) == np.sign(fa):
            a, fa = m, f(m)
        else:
            b = m
    return 0.5 * (a + b)

errs, gaps = [], []
for s in [0.02, 0.01, 0.005]:
    d = sphere_points(1)[0][:3]
    d = d / np.linalg.norm(d)
    x, z, w = 5 + s * d[0], s * d[1], s * d[2]
    yp = solve_y(x, z, w, 2 * PI ** 2, +1)
    ym = solve_y(x, z, w, 2 * PI ** 2, -1)
    pred = 5 * s ** 2 / (2 * PI)
    errs.append(max(abs(yp - pred), abs(ym + pred)) / pred)
    gaps.append(yp - ym)
q1 = PI ** 2 + 0.5
rr = 5 + np.sqrt(0.5)          # a point of the cut on that level set: theta = 0, (r-5)^2 = 0.5
eps = 1e-9
Xa = np.array([rr * np.cos(eps), rr * np.sin(eps), 0, 0])
Xb = np.array([rr * np.cos(-eps), rr * np.sin(-eps), 0, 0])
na, nb = grad_tau_note(Xa), grad_tau_note(Xb)
ang = np.degrees(np.arccos(np.dot(na, nb) / np.linalg.norm(na) / np.linalg.norm(nb)))
check("P3 the contact level set is two sheets y = +-(5/2pi)s^2 meeting at p; past contact the leaves are creased",
      max(errs) < 0.02 and min(gaps) > 0 and ang > 1,
      f"sheet law error {max(errs):.2e} (relative), smallest gap {min(gaps):.2e} > 0 away from p; crease angle at q = pi^2 + 0.5: {ang:.2f} deg")


# P4 and C1: the flow of grad tau / |grad tau|^2
def f_peanut(U):
    # smooth on the whole three-sphere; on the unit circle of the (x1, x2) plane it is 1 + 0.6 cos 2 phi
    return 1 + 0.6 * (U[..., 0] ** 2 - U[..., 1] ** 2)


def tau_peanut(X):
    R = np.linalg.norm(X, axis=-1)
    return R / f_peanut(X / R[..., None])


def num_grad(fun, X, h=1e-6):
    G = np.zeros_like(X)
    for k in range(4):
        e = np.zeros(4); e[k] = h
        G[..., k] = (fun(X + e) - fun(X - e)) / (2 * h)
    return G


def flow(fun, X, ds, steps, grad=None):
    grad = grad or (lambda Y: num_grad(fun, Y))
    def V(Y):
        g = grad(Y)
        return g / np.sum(g * g, axis=-1, keepdims=True)
    Y = X.copy()
    for _ in range(steps):                         # RK4 in the flow time, which equals the change in tau
        k1 = V(Y); k2 = V(Y + 0.5 * ds * k1); k3 = V(Y + 0.5 * ds * k2); k4 = V(Y + ds * k3)
        Y = Y + ds / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return Y


def min_pair_distance(Y):
    D = np.linalg.norm(Y[:, None, :] - Y[None, :, :], axis=-1)
    D[np.diag_indices(len(Y))] = np.inf
    return D.min()

U = sphere_points(600)
X1 = U * f_peanut(U)[:, None]                      # the leaf tau = 1
# the leaf has curvature of both signs: its profile in the (x1, x2) plane is concave at the waist
phis = np.linspace(0, 2 * PI, 4001)
rho = 1 + 0.6 * np.cos(2 * phis)
xp, yp_ = rho * np.cos(phis), rho * np.sin(phis)
dx, dy = np.gradient(xp, phis), np.gradient(yp_, phis)
ddx, ddy = np.gradient(dx, phis), np.gradient(dy, phis)
kap = (dx * ddy - dy * ddx) / (dx ** 2 + dy ** 2) ** 1.5
X2 = flow(tau_peanut, X1, 0.01, 100)
back = flow(lambda Y: tau_peanut(Y), X2, -0.01, 100)
land = np.abs(tau_peanut(X2) - 2).max()
check("P4 a smooth stack with non-convex leaves: the flow carries tau = 1 onto tau = 2, one to one",
      kap.min() < 0 < kap.max() and land < 1e-8 and min_pair_distance(X2) > 1e-3 and np.abs(back - X1).max() < 1e-7,
      f"profile curvature from {kap.min():.2f} to {kap.max():.2f}; |tau - 2| <= {land:.1e}; nearest landed pair "
      f"{min_pair_distance(X2):.2e}; backward flow returns to {np.abs(back - X1).max():.1e}")

Xq, _, _ = note_level_set(9.0, 400)
Xq2 = flow(tau_note, Xq, 0.016, 100, grad=grad_tau_note)     # tau from 18 to 19.6, q from 9 to 9.8
landq = np.abs(tau_note(Xq2) - 19.6).max()
_, thq = cyl(Xq2)[0], cyl(Xq2)[1]
check("C1 control: the note's tau before contact is a stack, carried the same way",
      landq < 1e-8 and min_pair_distance(Xq2) > 1e-3 and thq.min() > 0 and thq.max() < 2 * PI,
      f"|tau - 19.6| <= {landq:.1e}; nearest landed pair {min_pair_distance(Xq2):.2e}; theta in ({thq.min():.3f}, {thq.max():.3f})")

print(f"\n{sum(ok)}/{len(ok)} checks pass")
raise SystemExit(0 if all(ok) else 1)
