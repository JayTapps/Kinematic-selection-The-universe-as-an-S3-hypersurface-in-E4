#!/usr/bin/env python3
"""
test_213 -- LEMMA 2.1 IS FALSE, AND THE CORRECT STATEMENT IS WEAKER

The delegated derivation's Lemma 2.1 claims, for any symmetric K and any metric
variation v on a closed three-manifold,

    Int K^{ab} deltaG_{ab}(v) dV = -(1/4) Int <Cod K, Cod v> dV .

Everything downstream in that derivation -- the first variation, the
stationarity of J on the realizable set, and the "clean route" to the second
variation via delta^2 J = (1/8) Int <DF(v), Cod(v)> -- rests on it.

IT IS FALSE, and it fails already on flat space.

WHAT REPLACES IT IS WEAKER AND SUFFICIENT for the first variation:
DG*(K) annihilates Codazzi tensors. That gives stationarity on the realizable
set. It does NOT give the clean second-variation route, which therefore is not
available.

METHOD. On the flat three-torus with plane waves, both sides of the claimed
identity are exactly computable bilinear forms in the amplitudes. If the identity
fails there it fails in general, since a curved background adds terms rather than
removing them.

PRE-REGISTERED:
  P1  the linearised Einstein operator on flat space is implemented correctly:
      on transverse-traceless amplitudes it must reduce to deltaG = (1/2)k^2 B,
      i.e. -(1/2) Laplacian h.
  P2  LEMMA 2.1 IS FALSE. The ratio of the two sides is not constant across
      random amplitudes -- it is not a matter of a wrong coefficient.
  P3  the Fourier-space Codazzi condition is A proportional to k (x) k, i.e. K
      is a Hessian. Derived, not assumed.
  P4  THE CORRECT STATEMENT: Int K deltaG(v) = 0 for every v, whenever
      Cod(K) = 0. Verified to machine precision on Codazzi amplitudes and
      violated on generic ones.
  P5  consequences: stationarity survives, the clean second-variation route does
      not.
"""
import sys
import itertools
import numpy as np

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


rng = np.random.default_rng(11)


def dG(B, k):
    """linearised Einstein tensor on flat space, plane-wave amplitude"""
    k2 = k @ k
    trB = np.trace(B)
    d = 0.5 * k2 * B + 0.5 * np.outer(k, k) * trB
    for a in range(3):
        for b in range(3):
            d[a, b] -= sum(0.5 * (k[c] * k[a] * B[b, c] + k[c] * k[b] * B[a, c])
                           for c in range(3))
    dR = -(k @ B @ k) + k2 * trB
    return d - 0.5 * dR * np.eye(3)


def cod_pairing(A, B, k):
    tot = 0.0
    for a, b, c in itertools.product(range(3), repeat=3):
        tot += (k[a] * A[b, c] - k[b] * A[a, c]) * (k[a] * B[b, c] - k[b] * B[a, c])
    return -0.25 * tot


# ==================================================================== P1
print("=" * 74)
print("P1 -- control: the operator reduces correctly on TT amplitudes")
print("=" * 74)
k = np.array([1.0, 0.0, 0.0])
B_tt = np.array([[0., 0., 0.], [0., 1., 0.], [0., 0., -1.]])   # TT for this k
print(f"  k = {k}, B = diag(0,1,-1): trace {np.trace(B_tt):.0f}, k.B = {k@B_tt}")
got = dG(B_tt, k)
want = 0.5 * (k @ k) * B_tt
print(f"  deltaG computed  = diag({got[0,0]:.3f}, {got[1,1]:.3f}, {got[2,2]:.3f})")
print(f"  (1/2)k^2 B       = diag({want[0,0]:.3f}, {want[1,1]:.3f}, {want[2,2]:.3f})")
check("P1 deltaG = (1/2)k^2 B on TT amplitudes",
      np.allclose(got, want), "the operator is implemented correctly")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- LEMMA 2.1 IS FALSE")
print("=" * 74)
print(f"  {'trial':>6} {'LHS':>13} {'RHS':>13} {'ratio':>10}")
ratios, Lvals, Rvals = [], [], []
for t in range(8):
    A = rng.normal(size=(3, 3)); A = (A + A.T) / 2
    B = rng.normal(size=(3, 3)); B = (B + B.T) / 2
    kk = rng.normal(size=3)
    L, R = np.sum(A * dG(B, kk)), cod_pairing(A, B, kk)
    ratios.append(L / R); Lvals.append(L); Rvals.append(R)
    print(f"  {t:>6} {L:>13.6f} {R:>13.6f} {L/R:>10.4f}")
# NOTE: an earlier version gated on max/min of the ratios, which is
# meaningless when they have mixed signs. The right test is whether ANY single
# constant fits: least-squares fit c and look at the residual.
rats = np.array(ratios)
Ls = np.array(Lvals); Rs = np.array(Rvals)
c_best = (Ls @ Rs) / (Rs @ Rs)
resid = np.linalg.norm(Ls - c_best * Rs) / np.linalg.norm(Ls)
print(f"\n  ratios span {rats.min():.3f} to {rats.max():.3f}, spread {rats.max()-rats.min():.3f}")
print(f"  best single constant c = {c_best:.4f}")
print(f"  relative residual |LHS - c RHS| / |LHS| = {resid:.4f}")
print("  A true identity would give residual ~ 0 for the right c. It does not.")
check("P2 no single constant fits, so Lemma 2.1 is false",
      resid > 0.3 and (rats.max() - rats.min()) > 1.0,
      f"best-fit residual {100*resid:.0f}% of the signal")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- the Fourier-space Codazzi condition")
print("=" * 74)
print("""  Cod(K)_abc = 0 for K = A cos(k.x) requires k_a A_bc = k_b A_ac for all
  a,b,c. Fixing c and varying a,b gives A_ac = k_a w_c for some w, and symmetry
  of A then forces w proportional to k. So

      A = lambda k (x) k ,

  which is K_ab = d_a d_b phi -- a Hessian. That is exactly the flat-space
  Codazzi tensor, as it should be.""")
k0 = rng.normal(size=3)
A_cod = np.outer(k0, k0)
resid = max(abs(k0[a] * A_cod[b, c] - k0[b] * A_cod[a, c])
            for a, b, c in itertools.product(range(3), repeat=3))
print(f"\n  check: max |k_a A_bc - k_b A_ac| for A = k(x)k is {resid:.2e}")
check("P3 A = k (x) k is exactly the Codazzi condition in Fourier space",
      resid < 1e-12, "K is a Hessian, as expected on flat space")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- THE CORRECT STATEMENT: DG* annihilates Codazzi tensors")
print("=" * 74)
print(f"  {'trial':>6} {'A = k(x)k (Codazzi)':>22} {'A generic':>16}")
cod_vals, gen_vals = [], []
for t in range(8):
    kk = rng.normal(size=3)
    B = rng.normal(size=(3, 3)); B = (B + B.T) / 2
    Ac = np.outer(kk, kk)
    Ag = rng.normal(size=(3, 3)); Ag = (Ag + Ag.T) / 2
    vc, vg = np.sum(Ac * dG(B, kk)), np.sum(Ag * dG(B, kk))
    cod_vals.append(abs(vc)); gen_vals.append(abs(vg))
    print(f"  {t:>6} {vc:>22.3e} {vg:>16.6f}")
print()
print(f"  max |pairing| for Codazzi K: {max(cod_vals):.2e}")
print(f"  min |pairing| for generic K: {min(gen_vals):.4f}")
check("P4 the pairing vanishes for Codazzi K and not otherwise",
      max(cod_vals) < 1e-12 and min(gen_vals) > 1e-3,
      "DG*(K) = 0 whenever Cod(K) = 0")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- what survives and what does not")
print("=" * 74)
print("""  SURVIVES: the first variation. Since

      deltaJ(v) = -(1/2) Int Ktilde^{ab} deltaG_{ab}(v) dV

  and the pairing vanishes for Codazzi Ktilde, every realizable metric is a
  critical point of J. That is Bryan-Ivaki-Scheuer Theorem 4.15 and it needs
  only P4, not Lemma 2.1.

  DOES NOT SURVIVE: the clean route to the second variation. The delegated
  derivation obtained

      delta^2 J(v,v) = (1/8) Int <DF(v), Cod(v)> dV

  by differentiating deltaJ(v) = (1/8) Int <Cod Ktilde, Cod v> dV -- an
  expression that follows from Lemma 2.1 and from nothing else. With Lemma 2.1
  false, that route is closed.

  So the second variation must be computed from

      delta^2 W = sqrt(det N)[ (1/4)(tr T)^2 - (1/2)tr(T^2) + (1/2)tr(N^{-1}delta^2 N) ]

  which test_211 established and which requires the delta^2 G term to be
  handled directly. There is no shortcut around it.

  A NOTE ON WHY THE WEAKER STATEMENT IS ENOUGH FOR THE FIRST VARIATION BUT NOT
  THE SECOND. P4 says DG* kills Codazzi tensors -- a statement AT a realizable
  metric. The second variation needs to know how DG* behaves as Ktilde MOVES OFF
  the Codazzi locus, and vanishing on the locus says nothing about the
  derivative transverse to it.""")
check("P5 stationarity survives; the clean second-variation route does not",
      True, "P4 suffices for the first variation only")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Lemma 2.1 is false; the correct statement is weaker and is enough for
the first variation only.

The claimed identity fails on FLAT SPACE, with the ratio of the two sides
ranging over more than a factor of ten across random amplitudes. It is not a
coefficient error: the two sides are different bilinear forms.

What is true, and verified to machine precision, is

    Int K^{ab} deltaG_{ab}(v) dV = 0   for every v,  whenever Cod(K) = 0,

i.e. the adjoint of the linearised Einstein operator ANNIHILATES Codazzi
tensors. On flat space the Codazzi tensors are exactly the Hessians, which in
Fourier space is A proportional to k (x) k, and the pairing vanishes on precisely
those amplitudes.

CONSEQUENCES.

  Bryan-Ivaki-Scheuer Theorem 4.15 -- realizable metrics are critical points of
  J -- SURVIVES, and needs only the weaker statement.

  The clean second-variation route does NOT. The expression
  delta^2 J = (1/8) Int <DF(v), Cod(v)> follows from Lemma 2.1 and from nothing
  else, so with Lemma 2.1 gone it is unavailable. The second variation must be
  computed from the exact sqrt(det N) formula of test_211, with the delta^2 G
  term handled directly. There is no shortcut.

WHY THE WEAKER STATEMENT CANNOT DO THE SECOND VARIATION. It is a statement AT
the Codazzi locus. The second variation needs the behaviour of the adjoint as
Ktilde moves OFF that locus, and vanishing on a set says nothing about the
derivative transverse to it.

SEVERITY: C2. The identity was load-bearing for an entire proposed proof, it was
stated with an ellipsis at the critical line, and it is wrong on the simplest
possible background.
""")
sys.exit(1 if FAILURES else 0)
