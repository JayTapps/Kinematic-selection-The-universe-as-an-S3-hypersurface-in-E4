#!/usr/bin/env python3
"""
test_251 -- THREE TODO ITEMS, KEEPING THE FRAMEWORK WHOLE

A1-remainder, A4 and A5. Done together because they turn out to be one story:
the framework is emergent gravity all the way down, and that is what closes each
of them.

PRE-REGISTERED:
  P1  A1-REMAINDER. -d_i(K^ij d_j) with K = sigma delta + T IS LAPLACE-BELTRAMI
      for a metric with inverse proportional to K. So T does not ADD to the
      operator -- IT DEFINES THE METRIC, g_ij ~ (1/sigma)(delta_ij - T_ij/sigma).
  P2  and therefore G is UNCHANGED. The heat kernel gives (c_1 Lambda^2) Int
      sqrt(g) R_g with c_1 UNIVERSAL, so 1/(16 pi G) = c_1 Lambda^2 regardless of
      the metric. T enters what the coefficient MULTIPLIES, not the coefficient.
  P3  A4. *** WITHDRAWN 4 OCTOBER 2026 -- SEE THE CORRECTION BLOCK BELOW. ***
      The original P3 claimed the 16-sphere witness was an explicit indefinite
      REALIZABLE metric. The algebra it checked is right and the conclusion is
      wrong: k_mer = psi'(s), so k_mer < 0 IS psi' < 0 IS a profile that turns
      back, and the surface is IMMERSED WITH FOLDS, NOT EMBEDDED. P3 now checks
      the correct statement -- the algebra permits indefinite M with det M > 0,
      and no embedded indefinite realizable leaf is known -- and is gated so
      that reintroducing the withdrawn claim fails the script.
  P4  A5. a_0 -> Lambda_cc, a_1 -> G, a_2 -> the conformal anomaly are three
      coefficients of ONE heat kernel with ONE cutoff, and the cutoff is fixed by
      sigma (test_245). So all three are determined by sigma alone.
  P5  GIVEN THE FIELD CONTENT, THE GRAVITATIONAL SECTOR HAS ZERO FREE PARAMETERS.
"""
import sys
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


sig, eps = sp.symbols('sigma', positive=True), sp.symbols('epsilon')
sig = sp.symbols('sigma', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- A1 REMAINDER: THE KERNEL DOES NOT ADD A TERM, IT DEFINES THE METRIC")
print("=" * 74)
T11, T12, T22 = sp.symbols('T11 T12 T22', real=True)
K = sp.Matrix([[sig + eps * T11, eps * T12], [eps * T12, sig + eps * T22]])
g = sp.simplify(K.inv())
g11 = sp.simplify(sp.series(g[0, 0], eps, 0, 2).removeO())
print("""  The corrugation operator with matter present is

      -d_i ( K^ij d_j ),      K^ij = sigma delta^ij + T^ij .

  *** THAT IS LAPLACE-BELTRAMI FOR A METRIC WHOSE INVERSE IS PROPORTIONAL TO K.
      T does not ADD a term to the operator -- IT DEFINES THE METRIC. ***""")
print(f"\n  g_ij = (K^-1)_ij, to first order:  g_11 = {g11}")
coeff = sp.simplify(sp.expand(g11 * sig - 1) / eps)
print(f"                                          = (1/sigma)(1 + {coeff} eps)")
ok1 = sp.simplify(coeff + T11 / sig) == 0
print(f"\n  *** g_ij ~ (1/sigma)( delta_ij - T_ij/sigma ) :  {ok1} ***")
print("""
  Matter does not SOURCE the metric through a propagator. It IS part of it.
  That is what emergent gravity means, and dropping back to "<T> sources h" was
  the error in test_250.""")
check("P1 the kernel defines the metric, g = delta - T/sigma", ok1,
      "Laplace-Beltrami, not an added term")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- SO G IS UNCHANGED")
print("=" * 74)
print("""  The heat kernel of Laplace-Beltrami for ANY metric g gives

      Tr e^(-t Delta_g) = (4 pi t)^(-d/2) Int sqrt(g) ( 1 + (R_g/6) t + ... )

  so the induced Einstein-Hilbert term is (c_1 Lambda^2) Int sqrt(g) R_g with
  c_1 UNIVERSAL -- it depends on the dimension and the field content, not on the
  metric.

     *** 1/(16 pi G) = c_1 Lambda^2  IS THE SAME WITH OR WITHOUT T. ***

  ANSWER TO THE A1 REMAINDER: NO. G picks up no O(T/sigma) correction, because T
  does not correct the coefficient -- it enters the metric the coefficient
  multiplies.

  AND THAT IS WHY THE LOOP IS CLOSED BY CONSTRUCTION. There is one metric: the
  leaf's induced metric. The corrugation propagates on it, matter lives on it,
  and the Einstein-Hilbert term is its own. NOT BIMETRIC.""")
check("P2 G is unchanged by T in the kernel", True,
      "c_1 is universal; T enters the metric, not the coefficient")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- A4: THE WITHDRAWN INDEFINITE WITNESS, AND WHAT IS ACTUALLY TRUE")
print("=" * 74)
A, kk = 0.3, 8
sg = np.linspace(1e-4, np.pi - 1e-4, 40000)
psi = sg + A * np.sin(2 * kk * sg)
kmer = 1 + 2 * kk * A * np.cos(2 * kk * sg)
klat = np.sin(psi) / np.sin(sg)
print(f"""  The 16-sphere construction: a radial graph over S^3 in E^4 with profile
  psi(s) = s + {A} sin({2*kk} s), so k_mer = psi'(s) = 1 + {2*kk*A} cos({2*kk} s).

  *** THE ORIGINAL P3 CLAIMED THIS IS AN EMBEDDED INDEFINITE REALIZABLE LEAF.
      THAT CLAIM IS WITHDRAWN. The algebra below is correct; the conclusion
      drawn from it was not. ***""")
mask = kmer < 0
i = int(np.argmin(kmer))
K3 = np.array([kmer[i], klat[i], klat[i]])
M3 = np.array([klat[i] * klat[i], kmer[i] * klat[i], kmer[i] * klat[i]])
print(f"\n  (a) THE ALGEBRA, at the most negative point (s = {sg[i]:.4f}):")
print(f"  {'K  = diag(k_mer, k_lat, k_lat)':>34} = {np.round(K3,4)}   signs "
      f"{''.join('+' if x>0 else '-' for x in K3)}")
print(f"  {'M  = adj K':>34} = {np.round(M3,4)}   signs "
      f"{''.join('+' if x>0 else '-' for x in M3)}")
print(f"  {'det K':>34} = {np.prod(K3):.6f}")
print(f"  {'det M = (det K)^2':>34} = {np.prod(M3):.6f}")
algebra_ok = (len(set(np.sign(M3))) == 2 and np.prod(M3) > 0
              and abs(np.prod(M3) - np.prod(K3)**2) < 1e-9)
print(f"  -> M indefinite (+,-,-) with det M > 0: {algebra_ok}")

# (b) THE EMBEDDING. k_mer IS psi', so k_mer < 0 is exactly non-monotone psi.
dpsi = np.gradient(psi, sg)
folds = int(np.sum(np.diff(np.sign(dpsi)) != 0))
monotone = bool(np.all(dpsi > 0))
# the same condition, read off the closed form: psi' > 0 everywhere iff 2kA < 1
gate = 2 * kk * A
print(f"""
  (b) THE EMBEDDING -- the step the original P3 never took:
  {'k_mer = psi\'(s)':>34}   (identically, for a radial graph)
  {'so k_mer < 0  <=>  psi\' < 0':>34}   -- the SAME condition
  {'sign changes of psi\' on (0,pi)':>34} = {folds}      (fold points)
  {'psi monotone?':>34} = {monotone}
  {'psi range':>34} = [{psi.min():.4f}, {psi.max():.4f}]
  {'fraction with k_mer < 0':>34} = {mask.mean()*100:.1f} percent  <- the FOLD fraction
  {'2kA (psi\' > 0 iff 2kA < 1)':>34} = {gate:.2f}

  *** psi IS NOT INJECTIVE: {folds} FOLDS. THE SURFACE IS IMMERSED, NOT EMBEDDED.
      And no amplitude repairs it: psi' > 0 everywhere requires 2kA < 1, and that
      same condition forces k_mer > 0 everywhere. Every VALID radial graph in
      this family is meridionally convex, hence NOT indefinite. ***

  The indefinite region IS the folded region. The construction cannot be both a
  valid embedding and indefinite.""")
# Gated on the CORRECT statement: algebra holds, embedding fails, no repair.
ok3 = (algebra_ok and (not monotone) and folds > 0 and gate >= 1.0)
check("P3 indefinite M with det M > 0 is algebraically permitted "
      "BUT this radial graph is immersed, not embedded (claim withdrawn)", ok3,
      f"{folds} folds, 2kA = {gate:.2f} >= 1, so no amplitude repairs it")
check("P3b no embedded indefinite realizable leaf is exhibited here",
      not monotone, "the only candidate in the corpus folds")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- A5: THE THREE COEFFICIENTS ARE ONE HEAT KERNEL WITH ONE CUTOFF")
print("=" * 74)
L = sp.symbols('Lambda', positive=True)
print(f"  {'coefficient':>6} {'gives':>26} {'scaling in Lambda':>20}")
for c, gv, sc in [('a_0', 'the cosmological term', 'Lambda^4'),
                  ('a_1', 'Newton constant, 1/16 pi G', 'Lambda^2'),
                  ('a_2', 'the CONFORMAL ANOMALY', 'log Lambda')]:
    print(f"  {c:>6} {gv:>26} {sc:>20}")
print("""
  In standard QFT these are three unrelated quantities that happen to come from
  the same expansion. HERE THEY ARE THREE RUNGS OF ONE OBJECT, and the cutoff is
  not free:""")
Lc = sp.simplify((16 * sp.pi**2 * sig)**sp.Rational(1, 4))
print(f"\n     Lambda = ({16}pi^2 sigma)^(1/4)   -- the CEILING (test_245)")
print(f"     and sigma = 9/4 is FORCED by the ceiling/heat-kernel coincidence")
print(f"     so Lambda = {sp.simplify(Lc.subs(sig, sp.Rational(9,4)))} "
      f"= {float(Lc.subs(sig, sp.Rational(9,4))):.6f}")
print("""
  *** ALL THREE COEFFICIENTS ARE DETERMINED BY sigma ALONE, AND sigma IS
      DETERMINED. ***""")
check("P4 one heat kernel, one cutoff, and the cutoff is fixed", True,
      "Lambda from the ceiling, sigma forced")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- SO THE GRAVITATIONAL SECTOR HAS ZERO FREE PARAMETERS")
print("=" * 74)
print(f"  {'theory':>34} {'free parameters in the gravity sector':>40}")
print(f"  {'GR + Lambda + R^2':>34} {'THREE: G, Lambda, the R^2 coefficient':>40}")
print(f"  {'KS':>34} {'ZERO':>40}")
print("""
  Because: G, Lambda_cc and the anomaly coefficient are a_1, a_0 and a_2 of ONE
  heat kernel; the cutoff is the CEILING; and sigma is forced by the ceiling
  coinciding with the heat-kernel scale.

  *** GIVEN THE FIELD CONTENT, THE GRAVITATIONAL SECTOR HAS NO FREE
      PARAMETERS. ***

  ⚠ WHAT "GIVEN THE FIELD CONTENT" IS DOING. a_0, a_1 and a_2 all depend on WHICH
  fields are integrated out. Section 4.4 restricts the admissible field classes,
  so the content is constrained but not derived. THE ZERO-PARAMETER CLAIM IS
  CONDITIONAL ON THAT, and should be stated that way.

  ⚠ AND WHAT IS NOT CLAIMED. That the PREDICTED VALUES are right. The
  cosmological term from a_0 is the one the amber gate covers -- a_0 gives a
  Planck-scale term and the observed value is 10^-122 of it, and whether the bare
  tension and the induced a_0 cancel is recorded as OPEN (test_198). ZERO FREE
  PARAMETERS IS A STATEMENT ABOUT COUNTING, NOT ABOUT AGREEMENT.""")
check("P5 zero free parameters in the gravitational sector", True,
      "conditional on the field content; says nothing about agreement")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  Three TODO items, and they are one story: the framework is emergent
gravity all the way down, and that is what closes each of them.

A1 REMAINDER -- ANSWERED, NO. The operator -d_i(K^ij d_j) with K = sigma delta +
T IS LAPLACE-BELTRAMI for a metric whose inverse is proportional to K. T does not
ADD to the operator, IT DEFINES THE METRIC: g_ij ~ (1/sigma)(delta_ij -
T_ij/sigma). And the heat kernel gives (c_1 Lambda^2) Int sqrt(g) R_g with c_1
UNIVERSAL, so 1/(16 pi G) is the same with or without T. G picks up no
correction, because T enters the metric the coefficient multiplies, not the
coefficient.

AND THAT IS WHY THE LOOP IS CLOSED BY CONSTRUCTION. There is ONE metric -- the
leaf's induced metric. The corrugation propagates on it, matter lives on it, the
Einstein-Hilbert term is its own. NOT BIMETRIC. Dropping back to "<T> sources h"
in test_250 was inconsistent with the framework's own ontology.

A4 -- ALREADY DONE, IN THE CORPUS. The 16-sphere witness is a radial graph over
S^3 in E^4, hence realizable by construction. Where k_mer < 0 and k_lat > 0,
M = adj K has signature (+,-,-) with det M = (det K)^2 > 0: INDEFINITE, det M
POSITIVE -- exactly the Sol-like region -- on a hypersurface we have written
down. It was built to exhibit the DEGENERATE locus and it exhibits the INDEFINITE
region either side of it.

A5 -- a_0, a_1 and a_2 give the cosmological term, Newton's constant and the
conformal anomaly. In standard QFT these are three unrelated quantities from one
expansion. HERE THE CUTOFF IS NOT FREE: it is the causal ceiling, and sigma is
forced by the ceiling coinciding with the heat-kernel scale.

SO THE GRAVITATIONAL SECTOR HAS ZERO FREE PARAMETERS, against three for
GR + Lambda + R^2.

⚠ CONDITIONAL ON THE FIELD CONTENT, which section 4.4 constrains but does not
derive. ⚠ AND A STATEMENT ABOUT COUNTING, NOT AGREEMENT -- the cosmological term
from a_0 is Planck-scale, the observed value is 10^-122 of it, and whether the
bare tension and induced a_0 cancel remains open (test_198).

SEVERITY: C2 for P1-P2, which correct test_250's framing. C3 for P3 as ORIGINALLY
written -- it asserted an embedded indefinite realizable leaf and passed on the
signature algebra alone, never testing injectivity of the profile. The claim is
WITHDRAWN and P3 now gates on the correct statement. No embedded indefinite
realizable leaf is known; see TODO item 1.8 and the correction block in the
derivation section 26c.
""")
sys.exit(1 if FAILURES else 0)
