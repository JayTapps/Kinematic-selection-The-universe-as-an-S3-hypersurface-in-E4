#!/usr/bin/env python3
"""
test_178 -- SLICE DIAGONALITY: is the reconstructed kinetic term placement gauge?

THE QUESTION.  The per-leaf quantization architecture requires the E^4 action to
be slice-diagonal, so that the stack path integral factorises into per-leaf
partition functions.  The reconstructed FRW action carries a kinetic term
~ a adot^2 coupling consecutive leaves.  If that term is placement gauge, the
architecture is coherent.  If it is genuine dynamics, KS is GENERATING dynamics
and contradicts its own central claim (selection, not dynamics).

This is the one open item that can falsify the architecture rather than refine
it, so it is done exactly and symbolically.

THE SETUP.  Homogeneous stack, leaves are round S^3 of radius a(tau) embedded in
E^4 as surfaces of revolution over S^2, with the pole placed at W0(tau) along
the advance axis:

    X(tau, chi, nhat) = ( a sin(chi) nhat ,  -a cos(chi) + V(tau) )

V = 0 is the FORCED (concentric) stacking of the homogeneous result; V != 0 is a
restacking, i.e. a move along the placement gauge orbit.

WHAT IS COMPUTED.  The induced 4-metric on the swept region, then its ADM
decomposition into lapse N, shift N^i and intrinsic 3-metric h_ij.

PRE-REGISTERED:
  P1  the intrinsic 3-metric h_ij is INDEPENDENT of V.  (If restacking changed
      the leaf geometry it would not be a gauge motion at all.)
  P2  g_{tau chi} = 0 iff Vdot = 0: a restacking switches on a SHIFT.
  P3  the shift is exactly N^chi = Vdot sin(chi) / a.
  P4  the lapse is exactly N = |adot - Vdot cos(chi)|; at V = 0 it reduces to
      |adot|, the concentric value.
  P5  the E^4 swept-volume kinetic scalar integrates to
          Int |dX/dtau|^2 dV  =  2 pi^2 a^3 (adot^2 + Vdot^2),
      so the cross term vanishes by parity and restacking can only ADD.  The
      forced stacking V = 0 is therefore the MINIMISER over the orbit, and the
      minimum value a^3 adot^2 is gauge-invariant.

READING (stated in advance so the test can contradict it): if P1-P5 hold, a
restacking is exactly an ADM lapse-and-shift change, which is foliation gauge
in general relativity, while the intrinsic 3-geometry -- the thing the framework
selects on -- is untouched.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


tau, chi, th, ph = sp.symbols('tau chi theta phi', real=True)
a = sp.Function('a', positive=True)(tau)
V = sp.Function('V', real=True)(tau)
ad, Vd = sp.diff(a, tau), sp.diff(V, tau)

# S^2 direction and the E^4 embedding
n = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
X = sp.Matrix([a * sp.sin(chi) * n[0],
               a * sp.sin(chi) * n[1],
               a * sp.sin(chi) * n[2],
               -a * sp.cos(chi) + V])

co = [tau, chi, th, ph]
dX = [sp.Matrix([sp.diff(X[i], c) for i in range(4)]) for c in co]
g = sp.Matrix(4, 4, lambda i, j: sp.simplify(dX[i].dot(dX[j])))

print("=" * 72)
print("INDUCED 4-METRIC ON THE SWEPT REGION")
print("=" * 72)
lbl = ['tau', 'chi', 'th', 'ph']
for i in range(4):
    for j in range(i, 4):
        if sp.simplify(g[i, j]) != 0:
            print(f"  g_{lbl[i]:4s}{lbl[j]:4s} = {sp.simplify(g[i, j])}")

# ---- P1: intrinsic 3-metric independent of V ------------------------
h = g[1:, 1:]
dep = [sp.simplify(sp.diff(h[i, j], tau).has(V) or h[i, j].has(V))
       for i in range(3) for j in range(3)]
check("P1 intrinsic 3-metric h_ij is independent of the placement V",
      not any(bool(d) for d in dep),
      f"h = diag({sp.simplify(h[0,0])}, {sp.simplify(h[1,1])}, ...)")

# ---- P2/P3: the shift ------------------------------------------------
g_tc = sp.simplify(g[0, 1])
print()
print("=" * 72)
print("ADM DECOMPOSITION")
print("=" * 72)
print(f"  g_tau,chi = {g_tc}")
check("P2 restacking switches on a SHIFT (g_tau,chi = 0 iff Vdot = 0)",
      sp.simplify(g_tc.subs(sp.Derivative(V, tau), 0)) == 0 and g_tc != 0,
      "vanishes exactly when Vdot = 0")

Nchi = sp.simplify(g_tc / h[0, 0])
print(f"  shift  N^chi = g_tau,chi / h_chi,chi = {Nchi}")
check("P3 shift is exactly Vdot sin(chi)/a",
      sp.simplify(Nchi - Vd * sp.sin(chi) / a) == 0)

# ---- P4: the lapse ---------------------------------------------------
N2 = sp.simplify(g[0, 0] - h[0, 0] * Nchi ** 2)
N2s = sp.simplify(sp.expand_trig(sp.expand(N2)))
print(f"  lapse^2 N^2 = g_tau,tau - h_ij N^i N^j = {sp.factor(N2s)}")
target = (ad - Vd * sp.cos(chi)) ** 2
check("P4 lapse is exactly N = |adot - Vdot cos(chi)|",
      sp.simplify(N2s - target) == 0,
      f"reduces to adot^2 at V = 0: {sp.simplify(target.subs(sp.Derivative(V,tau),0))}")

# ---- P5: the swept-volume kinetic scalar -----------------------------
print()
print("=" * 72)
print("E^4 KINETIC SCALAR OVER THE LEAF")
print("=" * 72)
speed2 = sp.simplify(dX[0].dot(dX[0]))
print(f"  |dX/dtau|^2 = {sp.simplify(sp.expand_trig(speed2))}")
vol = a ** 3 * sp.sin(chi) ** 2 * sp.sin(th)          # round S^3 measure
I = sp.integrate(sp.integrate(sp.integrate(
        sp.expand_trig(sp.expand(speed2)) * vol,
        (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)), (chi, 0, sp.pi))
I = sp.simplify(I)
print(f"  Int |dX/dtau|^2 dV = {sp.factor(I)}")
pred = 2 * sp.pi ** 2 * a ** 3 * (ad ** 2 + Vd ** 2)
check("P5 kinetic scalar = 2 pi^2 a^3 (adot^2 + Vdot^2): cross term vanishes",
      sp.simplify(I - pred) == 0,
      "restacking can only ADD; V = 0 is the orbit minimum")

print()
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
VERDICT.

A restacking W0 -> W0 + V is EXACTLY an ADM lapse-and-shift change:

    N     = |adot - Vdot cos(chi)|          (was |adot|)
    N^chi = Vdot sin(chi) / a               (was 0)
    h_ij  = a^2 (dchi^2 + sin^2 chi dOmega^2)   -- UNCHANGED

Lapse and shift are the foliation gauge freedom of general relativity.  So the
placement orbit is not a new symmetry the framework has to justify: it is the
ADM gauge freedom, seen from the embedding side.  The intrinsic 3-geometry --
the object the selection criterion acts on -- is untouched by it.

CONSEQUENCE FOR SLICE DIAGONALITY.  The question was posed the wrong way round.
The kinetic scalar is NOT pure gauge: restacking can only increase it, and the
minimum over the orbit, a^3 adot^2, is gauge-invariant.  But that term is not
something KS generates -- it is the FRW kinetic term, which belongs to general
relativity and is inherited unchanged.  The framework adds no dynamics because
the term was already there.

So the architecture splits cleanly, and consistently with the framework's own
claim:
  - the classical background evolves by inherited GR, and its action is not
    slice-diagonal, nor should it be;
  - the QUANTIZED sector is fields on a classical background, and those DO
    factorise per leaf, because the background is not quantized.

Slice diagonality holds where the architecture needs it and fails where it must.
""")
sys.exit(1 if FAILURES else 0)
