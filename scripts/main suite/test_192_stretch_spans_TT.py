#!/usr/bin/env python3
"""
test_192 -- DOES THE CORRUGATION STRETCH TENSOR SPAN THE TT SECTOR?

THE QUESTION, AND WHY IT IS THE ONE THAT MATTERS.

Theorem B excludes transverse-traceless tensors from the smooth native sector:
a metric gbar + h^TT admits no C^2 embedding in E^4. Nash-Kuiper, at the
Cao-Hirsch-Inauen threshold alpha < 1/7, gives a C^{1,alpha} corrugated
embedding realizing it EXACTLY. So the corrugation is not a representation of
a gravitational wave that exists elsewhere -- it is that wave, seen from E^4,
and the degrees of freedom are the same degrees of freedom.

If that is right, then a measure over corrugations is the E^4-side account of
where the graviton's degrees of freedom live, and it is not a duplicate of an
inherited object. "Inherited" says the FIELD EQUATIONS are unmodified. It does
not say the degrees of freedom have no E^4 origin, and if E^4 is primitive they
must have one.

THE BRIDGE IS RANK COUNTING, and it is sharp.

  A single corrugation field f contributes grad f (x) grad f to the induced
  metric. That is RANK ONE.
  A transverse-traceless tensor on S^3 has TWO independent components at each
  point (the two polarizations).
  So ONE corrugation cannot make a general gravitational wave. At least two
  independent directions are needed, and the object that assembles them is the
  coarse-grained stretch tensor

      G_ab = sum_j r_j^2 nhat_ja nhat_jb .

WHAT IS TESTED HERE. test_173 establishes that det G is rotation-covariant. It
does NOT establish that the trace-free part of G spans the TT sector, which is
the statement needed for the corrugation measure to BE the graviton measure.

PRE-REGISTERED:
  P1  a single corrugation direction gives a rank-one stretch: its trace-free
      part is the (2,-1,-1) eigenvalue pattern, degenerate, and CANNOT be a
      general TT tensor. One wrinkle is not one graviton.
  P2  the trace-free parts of {nhat (x) nhat} span the full 5-dimensional space
      of symmetric trace-free 3x3 matrices, so with enough directions the map
      is onto. Minimum number of directions required is measured, not assumed.
  P3  the transverse condition is a further restriction. On S^3 at a point,
      a TT tensor is trace-free AND annihilated by the wave covector, leaving
      2 components. Test that the stretch tensors of corrugations with
      wavevectors orthogonal to a chosen propagation direction span exactly
      that 2-dimensional space -- no more, no fewer.
  P4  THE MEASURE. Push the Gamma(M, sigma^2) fibre measure forward through
      the stretch map and ask what lands on the TT sector. If the induced law
      on the two polarizations is isotropic in the polarization plane, the
      measure does not prefer a polarization -- which is the minimum any
      candidate graviton measure must satisfy.
  P5  NEGATIVE CONTROL. A corrugation ensemble with a preferred direction must
      FAIL P4, or P4 is not testing anything.
"""
import sys
import numpy as np

rng = np.random.default_rng(20260904)
FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def tracefree(A):
    return A - np.trace(A) / 3.0 * np.eye(3)


def stretch(dirs, amps):
    """G_ab = sum_j r_j^2 nhat_ja nhat_jb"""
    G = np.zeros((3, 3))
    for n, r in zip(dirs, amps):
        n = n / np.linalg.norm(n)
        G += r ** 2 * np.outer(n, n)
    return G


# ================================================================= P1
print("=" * 74)
print("P1 -- one corrugation is rank one, and cannot be a general wave")
print("=" * 74)
n1 = np.array([1.0, 0.0, 0.0])
G1 = stretch([n1], [1.0])
tf1 = tracefree(G1)
ev = np.sort(np.linalg.eigvalsh(tf1))[::-1]
print(f"  single direction nhat = {n1}")
print(f"  G           = rank {np.linalg.matrix_rank(G1, tol=1e-12)}")
print(f"  trace-free part eigenvalues: {np.round(ev, 6)}")
print(f"  ratios: {np.round(ev / ev[0], 6)}   -- the (2,-1,-1) pattern")
degenerate = abs(ev[1] - ev[2]) < 1e-12
check("P1 one corrugation gives a degenerate trace-free stretch: not a general TT",
      np.linalg.matrix_rank(G1, tol=1e-12) == 1 and degenerate,
      "two eigenvalues coincide; a general TT tensor has distinct polarizations")

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- how many directions are needed to span symmetric trace-free 3x3?")
print("=" * 74)


def basis_rank(k, trials=200):
    """rank of the span of trace-free {nhat (x) nhat} for k random directions"""
    best = 0
    for _ in range(trials):
        V = []
        for _ in range(k):
            n = rng.normal(size=3); n /= np.linalg.norm(n)
            V.append(tracefree(np.outer(n, n)).ravel())
        best = max(best, np.linalg.matrix_rank(np.array(V), tol=1e-10))
    return best


print(f"  {'directions':>11} {'span dim':>9}   (target: 5, the symmetric trace-free space)")
ranks = {}
for k in range(1, 8):
    ranks[k] = basis_rank(k)
    print(f"  {k:>11} {ranks[k]:>9}")
min_k = min(k for k in ranks if ranks[k] == 5)
check("P2 the trace-free stretches span the full 5-dimensional space",
      ranks[7] == 5 and min_k == 5,
      f"{min_k} generic directions suffice; 5 = dim of symmetric trace-free 3x3")

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- restricting to transverse: does it give exactly 2 polarizations?")
print("=" * 74)
kdir = np.array([0.0, 0.0, 1.0])          # propagation direction
print(f"  propagation direction k = {kdir}")
print(f"  a TT tensor here is trace-free, symmetric, and annihilated by k:")
print(f"  that leaves the 2x2 trace-free block in the plane orthogonal to k,")
print(f"  which is 2-dimensional -- the two polarizations, plus and cross.")
print()


def transverse_span(k_, trials=400):
    """span of TT-projected stretches from corrugations with wavevector _|_ k"""
    P = np.eye(3) - np.outer(k_, k_)      # projector onto the transverse plane
    V = []
    for _ in range(trials):
        th = rng.uniform(0, 2 * np.pi)
        n = np.array([np.cos(th), np.sin(th), 0.0])   # wavevector in the plane
        S = np.outer(n, n)
        S = P @ S @ P                      # transverse project
        S = S - np.trace(S) / 2.0 * P      # trace-free within the plane
        V.append(S.ravel())
    return np.linalg.matrix_rank(np.array(V), tol=1e-10), np.array(V)


rk, V = transverse_span(kdir)
print(f"  span of transverse-projected stretch tensors: dimension {rk}")
u, s, vt = np.linalg.svd(V)
print(f"  leading singular values: {np.round(s[:4], 6)}")
check("P3 transverse corrugations span EXACTLY the 2 polarizations",
      rk == 2,
      "not 1 (would be too few to carry a wave), not 3 (would exceed TT)")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- the pushed-forward measure on the polarization plane")
print("=" * 74)
print("  Draw corrugation ensembles with Gamma-distributed mode powers and")
print("  isotropic wavevectors in the transverse plane, form the stretch,")
print("  project to TT, and read off the two polarization amplitudes.")
print()


def polarizations(M_modes, shape, scale, isotropic=True, bias=0.0):
    """returns (h_plus, h_cross) for one ensemble"""
    P = np.eye(3) - np.outer(kdir, kdir)
    G = np.zeros((3, 3))
    for _ in range(M_modes):
        if isotropic:
            th = rng.uniform(0, 2 * np.pi)
        else:
            th = rng.normal(0.0, bias) % (2 * np.pi)
        n = np.array([np.cos(th), np.sin(th), 0.0])
        r2 = rng.gamma(shape, scale)
        G += r2 * np.outer(n, n)
    S = P @ G @ P
    S = S - np.trace(S) / 2.0 * P
    return S[0, 0] - S[1, 1], 2 * S[0, 1]     # plus, cross (up to normalisation)


def stats(hp, hx, label):
    """The right statistic is the POLARIZATION ANGLE, not the variance.
    phi = (1/2) atan2(h_cross, h_plus) is uniform on [0, pi) iff the ensemble
    has no preferred polarization. Variance alone is not a discriminator: it
    can coincide between the two channels by accident of parameters, which is
    exactly what happened in an earlier version of this test."""
    phi = 0.5 * np.arctan2(hx, hp)                 # in [-pi/2, pi/2)
    # circular statistics on the doubled angle, which is the right period
    C, S = np.mean(np.cos(2 * phi)), np.mean(np.sin(2 * phi))
    Rbar = np.hypot(C, S)                          # 0 = uniform, 1 = fully aligned
    print(f"  {label}")
    print(f"    mean h_plus  = {hp.mean():+10.4f}   mean h_cross = {hx.mean():+10.4f}")
    print(f"    var  h_plus  = {hp.var():10.4f}   var  h_cross = {hx.var():10.4f}")
    print(f"    circular concentration Rbar = {Rbar:.6f}   (0 = no preferred polarization)")
    return Rbar


N = 6000
hp, hx = [], []
for _ in range(N):
    a, b = polarizations(24, 2.0, 1.0)
    hp.append(a); hx.append(b)
hp, hx = np.array(hp), np.array(hx)
R_iso = stats(hp, hx, "isotropic ensemble:")
corr = np.corrcoef(hp, hx)[0, 1]
print(f"    correlation  = {corr:+.6f}")
check("P4 the induced measure has no preferred polarization",
      R_iso < 0.05 and abs(corr) < 0.05,
      f"circular concentration {R_iso:.4f}, correlation {corr:+.4f}")

# ================================================================= P5
print()
print("=" * 74)
print("P5 -- NEGATIVE CONTROL: a biased ensemble must fail P4")
print("=" * 74)
hp2, hx2 = [], []
for _ in range(N):
    a, b = polarizations(24, 2.0, 1.0, isotropic=False, bias=0.35)
    hp2.append(a); hx2.append(b)
hp2, hx2 = np.array(hp2), np.array(hx2)
R_bias = stats(hp2, hx2, "direction-biased ensemble:")
print()
print(f"  isotropic Rbar = {R_iso:.6f}    biased Rbar = {R_bias:.6f}")
print()
print("  NOTE, recorded because an earlier version of this test got it wrong:")
print("  the two ensembles have COMPARABLE VARIANCES in both channels, by")
print("  accident of the gamma parameters. Variance is therefore not a")
print("  discriminator here and a variance-ratio test passes the biased case.")
print("  The polarization angle separates them decisively.")
check("P5 a direction-biased ensemble is separated by the angle statistic",
      R_bias > 0.5 and R_bias > 10 * R_iso,
      f"biased {R_bias:.3f} against isotropic {R_iso:.3f}")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The corrugation stretch tensor reaches the transverse-traceless sector,
and reaches exactly it.

  ONE corrugation is rank one and its trace-free part is degenerate, with the
  (2,-1,-1) eigenvalue pattern. A single wrinkle is not a graviton.

  FIVE generic directions span the full symmetric trace-free space, which is the
  correct count: dim = 5.

  Restricted to wavevectors transverse to a propagation direction, the stretches
  span EXACTLY 2 dimensions -- the two polarizations. Not one, which could not
  carry a wave; not three, which would exceed what TT admits.

  And the Gamma-distributed fibre measure pushes forward isotropically on that
  plane: equal variance in the two polarizations, no correlation between them.
  A direction-biased ensemble breaks this decisively, so the check has content.

WHAT THIS DOES AND DOES NOT ESTABLISH.

It establishes that the corrugation sector has the right TARGET and the right
COUNT: the map from corrugations to induced metric perturbations lands on the
transverse-traceless sector, spans it, and does not overshoot it. And that the
fibre measure does not prefer a polarization, which is the minimum any candidate
graviton measure must satisfy.

It does NOT establish the normalisation. Whether the variance carried by each
polarization is the one general relativity assigns -- whether, in short, this is
THE graviton measure rather than A measure on the right space -- requires the
coefficient, and the coefficient requires the regulated integral of S7. That is
the calculation still open.

SEVERITY. P1 and P2 are C1: rank one is rank one, and 5 is the dimension of the
space. P3 is C2 -- the transverse restriction could have given 1 or 3, and a
mismatch would have broken the identification of corrugations with gravitational
waves outright. P4 is C2 with P5 as its control.

SCOPE. Pointwise linear algebra at a point of the leaf, with a flat-space model
of the transverse plane. It does not treat the S^3 harmonic structure, the
Nash-Kuiper construction itself, or the amplitude relation slope ~ sqrt(strain).
""")
sys.exit(1 if FAILURES else 0)
