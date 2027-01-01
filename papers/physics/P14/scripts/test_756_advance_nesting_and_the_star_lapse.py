#!/usr/bin/env python3
"""test_756. P14 Theorems 1 and 2 as revised for Hexagon's note of 29 December 2026; derivation §77.6(b).

Registered checks (each prints PASS or FAIL from the computed value):
P1  a history of round leaves with R' > |c'| (future timelike) advances outward at every point, N = R' + c'.x > 0
    on a dense sample of the sphere, and every pair of distinct positions is nested, |c(t) - c(s)| < R(t) - R(s)
P2  the moderators' history R = 1 + t, c = (cos t, sin t, 0, 0): every pair of distinct positions is strictly nested,
    yet R' = |c'| at every instant (null), and the point x = -c'/|c'|, which the centre moves away from, has N = 0
    to rounding: it stands still
P3  a history with R' < |c'| somewhere (spacelike there) has N < 0 on part of the leaf there, and consecutive positions
    cross (neither contains the other)
P4  Theorem 2: with b pointing to the centre (rho + 3p > 0), N = A - b.x is least at the centre, so N > 0 on a cap
    containing the centre exactly when A > |b|, checked over random (A, b) and caps
C1  control: without that hypothesis, N = x_4 is positive on a small cap round the north pole although A = 0 < |b| = 1

Written by Claude (Opus 5.5), 29 December 2026.
"""
import numpy as np

res = []


def check(name, ok, info=""):
    res.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))


rng = np.random.default_rng(756)
X = rng.normal(size=(20000, 4)); X /= np.linalg.norm(X, axis=1)[:, None]      # points of the unit S^3


def nested_all(R, c, ts):
    ok = True; worst = np.inf
    for i in range(len(ts)):
        for j in range(i + 1, len(ts)):
            gap = (R(ts[j]) - R(ts[i])) - np.linalg.norm(c(ts[j]) - c(ts[i]))
            worst = min(worst, gap); ok &= gap > 0
    return ok, worst


ts = np.linspace(0, 6, 121)
# P1: a timelike history, R' = 1, |c'| = 0.6
R1 = lambda t: 1 + t
c1 = lambda t: 0.6*np.array([np.cos(t), np.sin(t), 0, 0])        # |c'| = 0.6
dc1 = lambda t: 0.6*np.array([-np.sin(t), np.cos(t), 0, 0])
Nmin = min((1 + X @ dc1(t)).min() for t in ts)
ok1, w1 = nested_all(R1, c1, ts)
check("P1 timelike: N > 0 at every point and every pair nested", Nmin > 0 and ok1, f"min N = {Nmin:.4f}, least gap = {w1:.2e}")

# P2: the null history of the note
c2 = lambda t: np.array([np.cos(t), np.sin(t), 0, 0])
dc2 = lambda t: np.array([-np.sin(t), np.cos(t), 0, 0])
ok2, w2 = nested_all(R1, c2, ts)
null = max(abs(1 - np.linalg.norm(dc2(t))) for t in ts)
# the point of the leaf that faces against the centre's motion: N = R' + c'.x vanishes at x = -c'/|c'|
still = max(abs(1 + dc2(t) @ (-dc2(t))) for t in ts)
check("P2 the note's history: all pairs strictly nested, curve null, one point standing still each instant",
      ok2 and null < 1e-12 and still < 1e-12, f"least gap = {w2:.2e}, |R' - |c'|| = {null:.1e}, N there = {still:.1e}")

# P3: spacelike somewhere
c3 = lambda t: 1.5*np.array([np.cos(t), np.sin(t), 0, 0])
dc3 = lambda t: 1.5*np.array([-np.sin(t), np.cos(t), 0, 0])
neg = (1 + X @ dc3(1.0)).min()
t0, t1 = 1.0, 1.05
d = np.linalg.norm(c3(t1) - c3(t0)); r0, r1 = R1(t0), R1(t1)
cross = abs(r1 - r0) < d < r0 + r1                                  # spheres meet: neither inside the other
check("P3 spacelike: part of the leaf moves inward and consecutive positions cross", neg < 0 and cross, f"min N = {neg:.3f}")

# P4: Theorem 2 with b pointing to the centre
okall = True
for _ in range(400):
    centre = rng.normal(size=4); centre /= np.linalg.norm(centre)
    A = rng.uniform(0.1, 2.0); bmag = rng.uniform(0.0, 2.0); b = bmag*centre
    half = rng.uniform(0.2, 2.5)                                    # cap half-angle
    cap = X[(X @ centre) > np.cos(half)]
    cap = np.vstack([cap, centre])                                   # the centre is on the cap
    N = A - cap @ b
    pos = (N > 0).all() == (A - bmag > 0)
    okall &= pos
check("P4 with b towards the centre, N > 0 on a cap containing the centre exactly when A > |b|", okall)

# C1: the note's example without the hypothesis
north = np.array([0, 0, 0, 1.0]); cap = X[(X @ north) > np.cos(0.3)]
check("C1 control: N = x_4 is positive on a small cap round the north pole with A = 0 < |b| = 1", (cap @ north > 0).all())

print(f"\n{sum(res)}/{len(res)} checks pass")
raise SystemExit(0 if all(res) else 1)
