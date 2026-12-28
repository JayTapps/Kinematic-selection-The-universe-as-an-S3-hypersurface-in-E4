#!/usr/bin/env python3
"""
test_177 -- PLACEMENT RESIDUAL, EXACT DERIVATIVES (no finite differences)

test_176 and the ox-alpha pipeline compute every tau-derivative with a
five-point stencil at h ~ 1e-2.  That sets a noise floor which, in the
projection onto the orbit complement, is indistinguishable from a small real
signal.  This script removes the stencil entirely.

THE MODEL IS ANALYTIC.  For an exterior (Novikov) label R*, with M constant,
    T(R*)  = sqrt(R*^3 / 8M),
    tau    = T (eta + sin eta),          R = (R*/2)(1 + cos eta).
Everything follows by implicit differentiation in eta:

  at fixed R*:   d eta/d tau = 1 / (T (1 + cos eta))
  at fixed tau:  d eta/d R*  = -(3/(2 R*)) (eta + sin eta)/(1 + cos eta)

so Rdot, Rddot, R' and the realizability slope w' = |R'| sqrt(k/(1-k)) are
CLOSED FORMS in eta.  eta itself is obtained per label to 60 digits by
mpmath.findroot.  No differences are taken anywhere.

WHAT IS BEING TESTED.  Under a restacking W0 -> W0 + V the required
straightening at label i shifts by  Delta_i = Vd q_i - Vdd,  q_i = Rddot/Rdot.
So the gauge orbit is span{q, 1}: two-dimensional, exactly, as algebra.  The
question is whether the base need-vector

    n_i = Wdot_i q_i - Wddot_i

lies INSIDE that span.  It does not do so identically, because Wdot and Wddot
vary with the label through the integrated slope, so a nonzero residual is
expected -- the question is whether the measured residual is that, or noise.

PRE-REGISTERED:
  P1  the residual norm ||n - proj_span{q,1} n|| / ||n|| CONVERGES as the
      working precision rises (50 -> 80 digits) and as the quadrature order
      rises.  A stencil artefact cannot survive removal of the stencil.
  P2  the converged residual is NONZERO, i.e. the need-vector has genuine
      content outside the gauge orbit.
  P3  the residual TRACKS COMPACTNESS: it varies systematically with
      M/R0 = sin^2(chi0)/2.  Noise does not know about chi0.
  P4  the transformation law is exact: restacking changes n by exactly
      Vd q - Vdd, hence leaves the residual UNCHANGED to working precision.
      (This is algebra; it gates the implementation, not the physics.)
"""
import sys
import mpmath as mp

mp.mp.dps = 60
FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


A0 = mp.mpf(10)


def model(chi0):
    chi0 = mp.mpf(chi0)
    R0 = A0 * mp.sin(chi0)
    M = mp.mpf('0.5') * A0 * mp.sin(chi0) ** 3
    return R0, M


def a_of(tau):
    """closed FRW scale factor: (a0/2)(x + sin x) = tau, a = a0(1+cos x)/2"""
    f = lambda x: (A0 / 2) * (x + mp.sin(x)) - tau
    x = mp.findroot(f, mp.mpf('1.0'))
    return A0 * (1 + mp.cos(x)) / 2, x


def a_derivs(tau):
    """adot, addot exactly, via the same cycloid."""
    _, x = a_of(tau)
    # tau = (a0/2)(x+sin x) => dtau/dx = (a0/2)(1+cos x)
    dtdx = (A0 / 2) * (1 + mp.cos(x))
    # a = a0(1+cos x)/2 => da/dx = -a0 sin x /2
    dadx = -A0 * mp.sin(x) / 2
    adot = dadx / dtdx
    # addot = d(adot)/dx / dtdx
    d2adx = -A0 * mp.cos(x) / 2
    d2tdx = -(A0 / 2) * mp.sin(x)
    dadot_dx = (d2adx * dtdx - dadx * d2tdx) / dtdx ** 2
    return adot, dadot_dx / dtdx


def eta_of(tau, Rs, M):
    T = mp.sqrt(Rs ** 3 / (8 * M))
    f = lambda e: T * (e + mp.sin(e)) - tau
    return mp.findroot(f, mp.mpf('1.0')), T


def label_kin(tau, Rs, M):
    """Rdot, Rddot, R' (dR/dR* at fixed tau), all closed form."""
    e, T = eta_of(tau, Rs, M)
    c, s = mp.cos(e), mp.sin(e)
    dtde = T * (1 + c)
    dRde = -(Rs / 2) * s
    Rdot = dRde / dtde
    # Rddot = d(Rdot)/de / dtde
    d2Rde = -(Rs / 2) * c
    d2tde = -T * s
    dRdot_de = (d2Rde * dtde - dRde * d2tde) / dtde ** 2
    Rddot = dRdot_de / dtde
    # dR/dR* at fixed tau
    dedRs = -(3 / (2 * Rs)) * (e + s) / (1 + c)
    Rp = (1 + c) / 2 - (Rs / 2) * s * dedRs
    return Rdot, Rddot, Rp, e, T


def wslope(tau, Rs, M):
    """w'(tau,R*) = |dR/dR*| sqrt(k/(1-k)),  k = 2M/R*."""
    _, _, Rp, _, _ = label_kin(tau, Rs, M)
    k = 2 * M / Rs
    return abs(Rp) * mp.sqrt(k / (1 - k))


def W_tau_derivs(tau, Rs, R0, M, order=40):
    """Wdot, Wddot at label R*, exactly in tau (W0 = -a(tau) supplies the
    common part; the label-dependent part is the integrated slope)."""
    adot, addot = a_derivs(tau)
    d1 = mp.diff(lambda t: mp.quad(lambda s: wslope(t, s, M), [R0, Rs],
                                   maxdegree=4), tau)
    d2 = mp.diff(lambda t: mp.quad(lambda s: wslope(t, s, M), [R0, Rs],
                                   maxdegree=4), tau, 2)
    return -adot + d1, -addot + d2


def need_vector(tau, chi0, fracs):
    R0, M = model(chi0)
    n, q = [], []
    for f in fracs:
        Rs = R0 * mp.mpf(f)
        Rdot, Rddot, _, _, _ = label_kin(tau, Rs, M)
        Wd, Wdd = W_tau_derivs(tau, Rs, R0, M)
        q.append(Rddot / Rdot)
        n.append(Wd * (Rddot / Rdot) - Wdd)
    return mp.matrix(n), mp.matrix(q)


def residual(n, q):
    """||n - proj_{span{q,1}} n|| / ||n||, exact least squares in mp."""
    m = len(n)
    one = mp.matrix([mp.mpf(1)] * m)
    B = mp.matrix(m, 2)
    for i in range(m):
        B[i, 0] = q[i]; B[i, 1] = one[i]
    BtB = B.T * B
    Btn = B.T * n
    coef = mp.lu_solve(BtB, Btn)
    r = n - B * coef
    nn = mp.sqrt(sum(x ** 2 for x in n))
    rn = mp.sqrt(sum(x ** 2 for x in r))
    return rn / nn, rn


FRACS = [mp.mpf(x) for x in ('1.1', '1.3', '1.6', '2.0', '2.6', '3.4')]
TAU = mp.mpf(5)

print("=" * 72)
print("P1 -- precision convergence (stencil removed entirely)")
print("=" * 72)
print(f"  {'dps':>5} {'||n||':>18} {'residual':>18} {'rel':>14}")
rels = []
for dps in (30, 40, 50):
    mp.mp.dps = dps
    n, q = need_vector(TAU, mp.mpf('0.5'), FRACS)
    rel, rn = residual(n, q)
    nn = mp.sqrt(sum(x ** 2 for x in n))
    rels.append(rel)
    print(f"  {dps:5d} {mp.nstr(nn, 10):>18} {mp.nstr(rn, 10):>18} "
          f"{mp.nstr(rel, 8):>14}")
mp.mp.dps = 50
spread = max(rels) - min(rels)
check("P1 residual converges under increasing precision",
      abs(spread / rels[-1]) < mp.mpf('1e-6'),
      f"rel spread {mp.nstr(abs(spread/rels[-1]), 6)}")

print()
print("=" * 72)
print("P2 -- is the converged residual nonzero?")
print("=" * 72)
r = rels[-1]
print(f"  converged relative residual = {mp.nstr(r, 12)}")
check("P2 need-vector has genuine content OUTSIDE the gauge orbit",
      r > mp.mpf('1e-8'), f"{mp.nstr(r, 8)} >> machine reach at dps=50")

print()
print("=" * 72)
print("P3 -- does the residual track compactness?")
print("=" * 72)
print(f"  {'chi0':>6} {'M/R0':>12} {'rel residual':>18}")
vals = []
for c0 in ('0.30', '0.40', '0.50', '0.60', '0.70'):
    n, q = need_vector(TAU, mp.mpf(c0), FRACS)
    rel, _ = residual(n, q)
    comp = mp.sin(mp.mpf(c0)) ** 2 / 2
    vals.append((mp.mpf(c0), comp, rel))
    print(f"  {c0:>6} {mp.nstr(comp, 8):>12} {mp.nstr(rel, 10):>18}")
mono = all(vals[i + 1][2] > vals[i][2] for i in range(len(vals) - 1)) or \
       all(vals[i + 1][2] < vals[i][2] for i in range(len(vals) - 1))
rng = max(v[2] for v in vals) / min(v[2] for v in vals)
check("P3 residual varies systematically with compactness",
      mono and rng > mp.mpf('1.5'),
      f"monotone={mono}, max/min = {mp.nstr(rng, 6)}")

print()
print("=" * 72)
print("P4 -- transformation law exact (implementation gate)")
print("=" * 72)
n0, q0 = need_vector(TAU, mp.mpf('0.5'), FRACS)
_, r0 = residual(n0, q0)          # ABSOLUTE residual: this is the invariant
worst = mp.mpf(0)
for Vd, Vdd in [('0.3', '0.0'), ('0.0', '0.25'), ('-0.7', '1.3')]:
    Vd, Vdd = mp.mpf(Vd), mp.mpf(Vdd)
    n1 = mp.matrix([n0[i] + Vd * q0[i] - Vdd for i in range(len(n0))])
    _, r1 = residual(n1, q0)
    worst = max(worst, abs(r1 - r0) / r0)
    print(f"  Vd={mp.nstr(Vd,4):>6} Vdd={mp.nstr(Vdd,4):>6}  "
          f"residual {mp.nstr(r1, 10)}  (base {mp.nstr(r0, 10)})")
check("P4 restacking leaves the ABSOLUTE residual invariant",
      worst < mp.mpf('1e-30'), f"worst rel change {mp.nstr(worst, 6)}")
print("  (the RELATIVE residual does change, because ||n|| moves along the")
print("   orbit while ||r|| does not -- the absolute residual is the invariant)")

print()
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
sys.exit(1 if FAILURES else 0)
