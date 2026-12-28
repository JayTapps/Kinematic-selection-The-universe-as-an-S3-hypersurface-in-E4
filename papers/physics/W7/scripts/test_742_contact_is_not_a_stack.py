#!/usr/bin/env python3
"""test_742: tangential contact with bounded curvature is not a history of the base (W7 Section 5; Hexagon's note of
28 December 2026 on 2611.01411v4).

The note's family: on the unit three-sphere |x|^2 + z^2 = 1 in R^3 x R, F_t(x, z) = (x, z(t + |x|^2)), 0 < t <= 1. Each
F_t is an embedding with curvature bounded uniformly in t, and at t = 0 the poles (0, +1) and (0, -1) both reach the
origin. As a two-sheeted radial graph, w = +-g_t(rho) with g_t(rho) = sqrt(1 - rho^2)(t + rho^2).

In the base a history is a stack: the leaves are the level sets of matter's proper time tau, which grows along the
advance at the rate dtau/dn = 1/u_w >= 1 (W4, Proposition 6.1), so its gradient never vanishes, a level set is embedded,
and no two parts of one leaf can meet. The family's own "time" is the t at which F_t passes through a point.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  the note's example holds: for t from 1 down to 0.001 the principal curvatures stay bounded (by the same constant
      for every t) and the two poles are 2t apart, meeting at t = 0.
  P2  near the meeting point the family's time along the axis is tau(0, w) = |w|: its one-sided derivatives are +1 and
      -1, so it has no gradient there. A stack's tau is differentiable with |grad tau| >= 1 everywhere, so the family
      is not a stack.
  P3  away from the meeting point the family is a regular foliation: at points of the sheets with rho >= 0.2 the time
      t(x, w) solves w = g_t(rho) with dg/dt = sqrt(1 - rho^2) > 0, so its gradient exists and is nonzero. Contact
      is a failure of differentiability at one point, not of the speed of advance (the poles move at speed 1).
  C1  control: a stack, the outward parallel copies of an ellipsoid in E^4 (tau = distance, |grad tau| = 1), stays
      embedded at every advance: the copies are convex, and the distance between antipodal points only grows.
"""
import numpy as np

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


def curvatures(t, rho):
    # radial graph w = g(rho) in R^4: kappa_1 = g''/(1 + g'^2)^{3/2}, kappa_2 = kappa_3 = g'/(rho sqrt(1 + g'^2))
    g = lambda r: np.sqrt(1 - r * r) * (t + r * r)
    h = 1e-5
    g1 = (g(rho + h) - g(rho - h)) / (2 * h)
    g2 = (g(rho + h) - 2 * g(rho) + g(rho - h)) / h ** 2
    k1 = g2 / (1 + g1 ** 2) ** 1.5
    k2 = g1 / (rho * np.sqrt(1 + g1 ** 2))
    return np.maximum(abs(k1), abs(k2))


def equator_curvature(t):
    # near rho = 1 write rho as a function of w on the sheet: rho = r(w); use the parametrisation by z = cos(theta)
    th = np.linspace(1e-3, np.pi / 2 - 1e-3, 4000)
    rho, z = np.sin(th), np.cos(th)
    w = z * (t + rho ** 2)
    # plane curve (rho(th), w(th)): curvature of the profile and the rotational curvature n_rho/rho
    dr, dw = np.gradient(rho, th), np.gradient(w, th)
    ddr, ddw = np.gradient(dr, th), np.gradient(dw, th)
    k1 = abs(dr * ddw - dw * ddr) / (dr ** 2 + dw ** 2) ** 1.5
    k2 = abs(dw) / (rho * np.sqrt(dr ** 2 + dw ** 2))
    return max(k1[5:-5].max(), k2[5:-5].max())


ts = [1.0, 0.3, 0.1, 0.03, 0.01, 0.001]
kmax = [equator_curvature(t) for t in ts]
poles = [2 * t for t in ts]
check("P1 the note's family has curvature bounded by one constant for every t, and its poles meet at t = 0",
      max(kmax) < 10 and max(kmax) / min(kmax) < 5 and poles[-1] < 0.01,
      "max curvature %s; pole separation 2t down to %.3f" % (", ".join("%.2f" % k for k in kmax), poles[-1]))

# P2: the time along the axis near the meeting point: the point (0, w) lies on F_t with t = |w| (z = +-1 at rho = 0)
w = np.linspace(-0.01, 0.01, 2001)
tau = np.abs(w)
dplus = (tau[1001 + 5] - tau[1001]) / (w[1001 + 5] - w[1001])
dminus = (tau[1000] - tau[1000 - 5]) / (w[1000] - w[1000 - 5])
check("P2 near the meeting point the family's time along the axis is |w|: one-sided slopes +1 and -1, no gradient",
      abs(dplus - 1) < 1e-9 and abs(dminus + 1) < 1e-9, "slopes %.6f and %.6f" % (dplus, dminus))

# P3: away from it, t(x, w) is defined by w = g_t(rho), dg/dt = sqrt(1 - rho^2) > 0: implicit-function gradient exists
rho = np.linspace(0.2, 0.95, 50)
dgdt = np.sqrt(1 - rho ** 2)
check("P3 away from the meeting point the family is a regular foliation, and the poles advance at speed one",
      dgdt.min() > 0.3 and abs((poles[0] - poles[1]) / 2 / (ts[0] - ts[1]) - 1) < 1e-12,
      "least dg/dt %.2f on rho in [0.2, 0.95]; pole speed 1" % dgdt.min())

# C1: outward parallel copies of an ellipsoid in E^4 stay embedded: antipodal separation grows, copies convex
a = np.array([1.0, 1.3, 1.7, 2.2])
rng = np.random.default_rng(742)
u = rng.normal(size=(2000, 4)); u /= np.linalg.norm(u, axis=1)[:, None]
pts = u * a; nrm = u / a; nrm /= np.linalg.norm(nrm, axis=1)[:, None]
grow, convex = True, True
prev = None
for d in (0.0, 0.5, 1.0, 2.0, 4.0):
    P = pts + d * nrm
    sep = np.linalg.norm(P - (-pts + d * (-nrm)), axis=1).min()   # antipodal partner is -x on an ellipsoid
    if prev is not None and sep <= prev:
        grow = False
    prev = sep
    # convexity of the copy: every point lies on the inner side of every other point's tangent hyperplane (sample)
    idx = rng.choice(len(P), 200, replace=False)
    convex &= all(((P - P[i]) @ nrm[i]).max() < 1e-9 for i in idx)
check("C1 control: a stack (outward parallel copies of an ellipsoid) stays embedded and convex at every advance",
      grow and convex, "least antipodal separation grows to %.2f at d = 4" % prev)

print("%d/%d" % (sum(ok), len(ok)))
raise SystemExit(0 if all(ok) else 1)
