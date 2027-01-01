#!/usr/bin/env python3
"""test_797: a history of the model is one closed leaf's advance, and the bridge's leaves are embedded for every M > 0
(W7 Proposition 5.1a and Lemma 5.1b; Hexagon's note of 1 January 2027 on W7).

The model's stack is one leaf's history (derivation §2, "One leaf"; Theorem 3.1): a smooth family of embeddings
F: S^3 x [tau0, tau1] -> E^4 of the first leaf, with tau(F(x, t)) = t. Its levels are then compact and connected, and
tau is proper on every slab. Lemma 5.1b: a submersion whose levels over [tau0, tau1] are compact and connected is a
trivial fibration there (Ehresmann), so the flow of X = grad tau / |grad tau|^2 carries each leaf onto every later one.

Hexagon's example: tau = |x| on {1 <= |x| < 3} with the point 2 e1 removed. Every level is a smooth embedded hypersurface
and |grad tau| = 1, yet the trajectory from e1 ends at the missing point. Its level at tau = 2 is a three-sphere less a
point, which is not compact, so the example is not the image of an advance of the first leaf: it is not a history of
the model.

Checks (each printed PASS or FAIL from the computed values; exit 1 on any FAIL):
  P1  the example's level tau = 2 is not compact: the points 2(cos s, sin s, 0, 0), all on it, converge as s -> 0 to
      2 e1, which is not in it.
  P2  the example is not an advance of the first leaf: the advance of the unit sphere along its normal at unit speed,
      F(x, t) = t x, reaches the missing point, F(e1, 2) = 2 e1, so the region the family fills is not F(S^3 x [1, 5/2]);
      the trajectory of X from e1 leaves the region at tau = 2.
  P3  the bridge's leaf is embedded for every M > 0: Flamm's profile rho(Z) = 2M + Z^2/8M has minimum 2M, at Z = 0 alone,
      for every M on a grid from 1e-3 to 1e3, and (omega, Z) -> (rho(Z) omega, Z) is injective because Z is a coordinate
      and rho > 0 (checked on 20 000 random pairs per M: no two distinct pairs share an image within 1e-9).
  C1  control: with the point restored (the full shell), the same trajectory from e1 reaches the round leaf |x| = 5/2,
      at tau = 5/2, and lands on it to 1e-12.
"""
import numpy as np

ok = []


def check(name, cond, info=""):
    ok.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + ("  | " + info if info else ""), flush=True)


rng = np.random.default_rng(797)
e1 = np.array([1.0, 0.0, 0.0, 0.0])
hole = 2.0 * e1


def in_region(x, punctured=True):
    r = np.linalg.norm(x)
    return (1.0 <= r < 3.0) and not (punctured and np.linalg.norm(x - hole) < 1e-12)


# P1: the level tau = 2 is not compact
s = 10.0 ** -np.arange(1, 13)
pts = np.stack([2 * np.cos(s), 2 * np.sin(s), 0 * s, 0 * s], axis=1)
on_level = all(abs(np.linalg.norm(p) - 2.0) < 1e-12 and in_region(p) for p in pts)
dist_to_hole = np.linalg.norm(pts - hole, axis=1)
limit_missing = not in_region(hole)
check("P1 the example's level tau = 2 is a three-sphere less a point, not compact",
      on_level and dist_to_hole[-1] < 1e-11 and limit_missing,
      f"points on the level approach 2e1 to {dist_to_hole[-1]:.1e}; 2e1 in the region: {not limit_missing}")


# P2 and C1: the trajectory of X = x/|x| (|grad tau| = 1) from e1, by RK4 in tau
def flow(x0, t0, t1, punctured, n=4000):
    x = x0.copy()
    h = (t1 - t0) / n
    f = lambda y: y / np.linalg.norm(y)
    for i in range(n):
        if not in_region(x, punctured):
            return x, t0 + i * h, False
        k1 = f(x); k2 = f(x + h / 2 * k1); k3 = f(x + h / 2 * k2); k4 = f(x + h * k3)
        xn = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if punctured:  # does the step's segment pass through the missing point?
            d = xn - x
            u = np.clip(np.dot(hole - x, d) / np.dot(d, d), 0.0, 1.0)
            if np.linalg.norm(x + u * d - hole) < 1e-9:
                return hole.copy(), t0 + (i + u) * h, False
        x = xn
    return x, t1, True


xe, te, done = flow(e1, 1.0, 2.5, punctured=True)
F_hits_hole = np.linalg.norm(2.0 * e1 - hole) < 1e-15
check("P2 the example is not an advance of the first leaf: the advance F(x, t) = t x passes through the missing point",
      F_hits_hole and (not done) and abs(te - 2.0) < 1e-3,
      f"trajectory from e1 ends at tau = {te:.4f}, at distance {np.linalg.norm(xe - hole):.1e} from 2e1")

# P3: Flamm's leaf is embedded for every M > 0
good = True
worst = 0.0
for M in np.logspace(-3, 3, 25):
    Z = np.linspace(-50 * M, 50 * M, 200001)
    rho = 2 * M + Z ** 2 / (8 * M)
    imin = np.argmin(rho)
    good &= abs(rho[imin] - 2 * M) < 1e-12 * max(1, M) and abs(Z[imin]) < 1e-9 * max(1, M)
    good &= np.all(rho[np.abs(Z) > 1e-6 * M] > 2 * M)
    n = 20000
    om1 = rng.normal(size=(n, 3)); om1 /= np.linalg.norm(om1, axis=1)[:, None]
    om2 = rng.normal(size=(n, 3)); om2 /= np.linalg.norm(om2, axis=1)[:, None]
    Z1 = rng.uniform(-10 * M, 10 * M, n); Z2 = rng.uniform(-10 * M, 10 * M, n)
    r1 = 2 * M + Z1 ** 2 / (8 * M); r2 = 2 * M + Z2 ** 2 / (8 * M)
    img1 = np.column_stack([r1[:, None] * om1, Z1]); img2 = np.column_stack([r2[:, None] * om2, Z2])
    distinct = (np.abs(Z1 - Z2) > 1e-9 * M) | (np.linalg.norm(om1 - om2, axis=1) > 1e-9)
    gap = np.linalg.norm(img1 - img2, axis=1)[distinct]
    good &= gap.min() > 1e-9 * M
    worst = max(worst, (2 * M) / rho[imin])
check("P3 Flamm's leaf rho(Z) = 2M + Z^2/8M is embedded for every M on 1e-3..1e3, waist 2M at Z = 0 alone", good,
      f"min rho / 2M = {1/worst:.15f}")

# C1: the full shell's trajectory reaches the round leaf |x| = 5/2
xc, tc, donec = flow(e1, 1.0, 2.5, punctured=False)
check("C1 control: without the puncture the trajectory from e1 lands on |x| = 5/2 at tau = 5/2",
      donec and abs(np.linalg.norm(xc) - 2.5) < 1e-12, f"|x| = {np.linalg.norm(xc):.15f}")

print(f"\n{sum(ok)}/{len(ok)} checks pass")
raise SystemExit(0 if all(ok) else 1)
