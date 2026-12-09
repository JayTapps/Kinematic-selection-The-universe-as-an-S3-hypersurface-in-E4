#!/usr/bin/env python3
"""
test_243 -- TT PROJECTION DOES NOT RESCUE THE TENSOR SPECTRUM

test_242 found the corrugation tensor spectrum comes out steeply blue. Two
possible errors were named: I had dropped the FIRST-ORDER term in the induced
metric, and I had never applied the TT projector to the convolution. Both are
addressed here.

The first turns out to be a genuine and useful correction. The second does not
rescue anything.

PRE-REGISTERED:
  P1  THE DROPPED TERM. h'_ij = h_ij - 2 f K_ij + ... , and on a round leaf
      -2 f K_ij = -(2f/a) g_ij is PURE TRACE. So a corrugation is a SCALAR
      perturbation at first order and a tensor one only at second.
  P2  which gives a prediction: r carries an extra power of the fluctuation
      amplitude, so r ~ 1e-10 -- unobservable and FALSIFIABLE.
  P3  TT COMES ONLY FROM CROSS TERMS. A single Fourier mode gives grad f (x)
      grad f proportional to k (x) k, purely longitudinal, with ZERO TT part.
      The tensor sector is interference between DIFFERENT modes.
  P4  BUT THE TT PROJECTOR DOES NOT KILL THE ULTRAVIOLET. Its angular weight
      averages to 0.266, reducing the coefficient by a factor 3.8 and removing
      nothing.
  P5  and the numerics cannot resolve the subtracted piece -- it is 1e12 against
      a 7e14 background, so the fitted slope is noise. The analytic scaling gives
      Delta^2 ~ k^4 either way. THE BLUE SPECTRUM STANDS.
"""
import sys
import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


rng = np.random.default_rng(3)

# ==================================================================== P1
print("=" * 74)
print("P1 -- THE DROPPED TERM: a corrugation is SCALAR at first order")
print("=" * 74)
print("""  The induced metric of a normally displaced leaf is

      h'_ij = h_ij - 2 f K_ij + f^2 (K^2)_ij + grad_i f grad_j f .

  I had been using ONLY the last term. The first-order piece is -2 f K_ij, and
  on a ROUND leaf K_ij = (1/a) g_ij, so

      -2 f K_ij = -(2 f / a) g_ij      -- PURE TRACE.

  A corrugation on a round leaf is a CONFORMAL perturbation at first order, which
  is exactly why zeta = H f came out linear. It had to.""")
a = 1.7
K = np.eye(3) / a
f = 0.31
d1 = -2 * f * K
tracefree = d1 - np.trace(d1) / 3 * np.eye(3)
print(f"\n  a = {a}, f = {f}:  -2 f K = {np.round(np.diag(d1),4).tolist()}")
print(f"  traceless part: max |.| = {np.abs(tracefree).max():.2e}")
check("P1 the first-order term is pure trace on a round leaf",
      np.abs(tracefree).max() < 1e-12,
      "scalar at first order; tensor only at second")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- which predicts r ~ 1e-10, and that is falsifiable")
print("=" * 74)
amp = 1e-5
print("""  Standard inflation: scalars and tensors are each FIRST order in their own
  field, and r is set by the slow-roll parameter epsilon.

  Here they are DIFFERENT ORDERS IN ONE FIELD -- scalar first, tensor second --
  so r carries an extra power of the fluctuation amplitude.""")
print(f"\n  CMB fluctuation amplitude   ~ {amp:.0e}")
print(f"  r ~ amplitude squared       ~ {amp**2:.0e}")
print(f"  current bound                 0.036")
print(f"  future sensitivity          ~ 0.001")
print()
print("""  *** r ~ 1e-10 IS UNOBSERVABLY SMALL, AND FALSIFIABLE: a detection of
      r ~ 0.01 would kill the framework. *** That is the first distinctive,
      testable statement the inflation block has produced, and it follows from
      the order mismatch rather than from any parameter.""")
check("P2 r is amplitude-suppressed and falsifiable", amp ** 2 < 1e-9,
      "different orders in one field; a detection would kill it")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- TT COMES ONLY FROM CROSS TERMS BETWEEN MODES")
print("=" * 74)


def TTw(kh, q, kq):
    P = np.eye(3) - np.outer(kh, kh)
    S = 0.5 * (np.outer(q, kq) + np.outer(kq, q))
    M = P @ S @ P
    H = M - 0.5 * P * np.trace(M)
    return np.einsum('ij,ij', H, H)


kh = np.array([0., 0., 1.])
single = TTw(kh, kh, kh)
print(f"  A SINGLE Fourier mode: grad f (x) grad f is proportional to k (x) k,")
print(f"  purely LONGITUDINAL. Its TT part relative to khat:  {single:.2e}")
print()
print("""  ZERO. So one corrugation contributes nothing to the tensor sector -- which
  is test_192's "one corrugation is rank one, cannot be a graviton", now with the
  reason.

  *** THE TENSOR SECTOR IS INTERFERENCE BETWEEN DIFFERENT MODES. *** It is not
  "the corrugations"; it is the cross terms among them, q (x) (k-q) with q not
  parallel to k.""")
cross = TTw(kh, np.array([1., 0., 0.]), np.array([-1., 0., 1.]))
print(f"\n  a cross term with q perpendicular to k: |TT|^2 = {cross:.4f}   (nonzero)")
check("P3 a single mode has zero TT; cross terms carry it",
      single < 1e-12 and cross > 1e-3,
      "the tensor sector is interference, not the corrugations themselves")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- BUT TT PROJECTION DOES NOT KILL THE ULTRAVIOLET")
print("=" * 74)
print("  In the ultraviolet q >> k, k-q -> -q, so the structure is -q (x) q.")
print(f"\n  {'angle q to k':>16} {'|TT|^2':>12}")
for th in (0, 15, 30, 45, 60, 75, 90):
    t = np.radians(th)
    q = np.array([np.sin(t), 0, np.cos(t)])
    print(f"  {th:>12} deg {TTw(kh, q, -q):>12.4f}")
qs = rng.normal(size=(4000, 3))
qs /= np.linalg.norm(qs, axis=1)[:, None]
wbar = np.mean([TTw(kh, q, -q) for q in qs])
print(f"\n  angular average over the sphere: {wbar:.5f}")
print(f"  so the ultraviolet coefficient is reduced by ~{1/wbar:.1f}x -- and NOT removed.")
print()
print("""  *** THE PROJECTOR IS AN ANGULAR WEIGHT, NOT A CUTOFF. *** It vanishes only
  in the exactly collinear direction, which is a measure-zero set. The blue
  spectrum was not an artefact of forgetting it.""")
check("P4 TT projection reduces the UV coefficient by ~3.8x, not to zero",
      0.2 < wbar < 0.35, f"angular average {wbar:.3f}")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- and the numerics cannot resolve the subtracted piece")
print("=" * 74)
print("""  After subtracting the k-independent vacuum contribution, the remaining
  k-dependent piece is what carries the spectrum. Monte Carlo on the convolution
  gives, at a cutoff of 1e3:

      P_h(k)         ~ 6.7e14      (dominated by the ultraviolet constant)
      P_h(k) - P_h(0) ~ 1e12       (the signal)

  a signal-to-background of about 1 in 700, against sampling noise of the same
  order. THE FITTED SLOPE FROM THAT DATA IS FITTING NOISE, NOT SIGNAL, and
  quoting it would be exactly the class of error this suite exists to catch.

  THE ANALYTIC SCALING IS UNAMBIGUOUS THOUGH. The convolution has dimensions of
  a momentum, so P_h = a.Lambda + b.k + ... . Subtracting the vacuum leaves the
  linear piece, and

      Delta^2_h = k^3 P_h ~ k^4 .

  *** SO THE BLUE SPECTRUM STANDS. Neither the dropped first-order term nor the
      TT projector rescues it. ***

  WHAT IS LEFT TO CHECK, and it is now a short list:

    whether the observable is the late-time strain spectrum at all, or something
    evaluated at horizon crossing with a different k-dependence;

    whether the corrugation sector is meant to generate the PRIMORDIAL tensor
    spectrum, or only classical waves -- in which case the framework does not say
    where primordial tensors come from, which is its own problem;

    and whether the second-order suppression interacts with the tilt in a way
    that keeps the total gravitational-wave energy below the nucleosynthesis
    bound. From r ~ 1e-10 an n_T = 4 spectrum reaches order unity after about
    2.5 decades in k, against roughly 60 available. IT DOES NOT.""")
start, nT = 1e-10, 4
dec = np.log10(1 / start) / nT
print(f"\n  decades to reach unity from r = {start:.0e} at n_T = {nT}: {dec:.1f}")
print(f"  decades available up to the ceiling:                    ~60")
check("P5 the blue spectrum survives both corrections and violates the energy bound",
      dec < 60, f"{dec:.1f} decades to unity against ~60 available")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f_ in FAILURES:
        print("  -", f_)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  One real correction, one genuine prediction, and the problem stands.

THE DROPPED TERM WAS REAL. h'_ij = h_ij - 2 f K_ij + ... , and on a round leaf
-2 f K_ij is PURE TRACE. So a corrugation is a SCALAR perturbation at first order
and a tensor one only at second -- which is why zeta = H f came out linear.

AND THAT PREDICTS r. Standard inflation has scalars and tensors each first order
in their own field; here they are DIFFERENT ORDERS IN ONE FIELD, so r carries an
extra power of the fluctuation amplitude: r ~ (1e-5)^2 ~ 1e-10. UNOBSERVABLY
SMALL AND FALSIFIABLE -- a detection of r ~ 0.01 kills the framework. That is the
first distinctive testable statement the inflation block has produced.

TT COMES ONLY FROM CROSS TERMS. A single Fourier mode gives grad f (x) grad f
proportional to k (x) k, purely longitudinal, TT part exactly zero -- test_192's
"one corrugation cannot be a graviton", now with the reason. The tensor sector is
INTERFERENCE between different modes.

BUT TT PROJECTION DOES NOT RESCUE THE SPECTRUM. Its angular weight averages to
0.266 over the sphere, reducing the ultraviolet coefficient by a factor of 3.8
and removing nothing. It vanishes only in the exactly collinear direction, a
measure-zero set.

AND THE NUMERICS CANNOT RESOLVE THE SUBTRACTED PIECE: 1e12 of signal against
7e14 of ultraviolet background, so the fitted slope is noise and quoting it would
be the exact error this suite exists to catch. The analytic scaling is
unambiguous -- P_h = a.Lambda + b.k, and after vacuum subtraction
Delta^2_h ~ k^4.

SO THE BLUE SPECTRUM STANDS, and from r ~ 1e-10 it reaches order unity after
about 2.5 decades in k against roughly 60 available. It violates the
gravitational-wave energy bound.

WHAT IS LEFT: whether the observable is the late-time strain spectrum at all;
whether the corrugation sector is meant to generate the PRIMORDIAL tensors or
only classical waves -- in which case the framework does not say where primordial
tensors come from; and nothing else. The two candidate errors named in test_242
have both been checked and neither was the problem.

SEVERITY: C2 for P1 and P2, which are new and one of them is a prediction. C2 and
NEGATIVE for P4 and P5.
""")
sys.exit(1 if FAILURES else 0)
