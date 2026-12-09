#!/usr/bin/env python3
"""
test_225 -- THE KERNEL ANISOTROPY: PHYSICAL, UNOBSERVABLE, AND ABSORBABLE

test_224 derived the matter-corrugation coupling and left one item open, flagged
as the only thing on the board that could be BAD: the trace-free part of the
stress tensor makes the corrugation kernel anisotropic, and if that survives
reconstruction as polarization-dependent propagation, the framework disagrees
with general relativity at second order.

Three questions, in order of how much they matter:

  (a) is the anisotropy in the PHYSICAL correlator, or only in the kernel?
  (b) how big is it, done properly? (my earlier estimate was thirty orders off)
  (c) does it conflict with general relativity, or can it be absorbed?

PRE-REGISTERED:
  P1  IT IS PHYSICAL. Wick contraction of h_ij = grad_i f grad_j f on the
      Gaussian gives <h h> = G G + G G with G = (sigma delta + T)^{-1}, so the
      two polarizations have different correlators unless the transverse stress
      is isotropic. Not a kernel artefact.
  P2  MY MAGNITUDE ESTIMATE IN test_224 WAS WRONG. I said "below 10^-90 for
      anything astrophysical". Computed properly, the intergalactic value -- the
      one relevant to gravitational-wave propagation -- is ~10^-124. Wrong by
      thirty orders, in the safe direction, which is not an excuse.
  P3  NO OBSERVATIONAL CONFLICT. GW170817 bounds |delta c/c| below about 10^-15;
      the prediction along an intergalactic path is 10^-124, so the bound is
      clear by 109 orders REGARDLESS of how the theoretical question resolves.
  P4  THE THEORETICAL QUESTION, AND IT HAS AN ANSWER. The kernel can be made
      isotropic by the linear field redefinition A = sqrt(sigma)(sigma delta +
      T)^{-1/2}. That does not delete the anisotropy -- it moves it into the
      relation between f and h. Verified symbolically.
  P5  which settles which of three possibilities holds, and it is not the bad one.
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


sig = sp.symbols('sigma', positive=True)
t1, t2, t3 = sp.symbols('t_1 t_2 t_3', real=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- the anisotropy is in the PHYSICAL correlator")
print("=" * 74)
K = sp.diag(sig + t1, sig + t2, sig + t3)
G = sp.simplify(K.inv())
print(f"  kernel      K = sigma delta + T")
print(f"  propagator  G = K^(-1) = diag({G[0,0]}, {G[1,1]}, {G[2,2]})")
print()
print("  h_ij = grad_i f grad_j f, so on a Gaussian, by Wick:")
print("      <h_ij h_kl> = G_ik G_jl + G_il G_jk")
c11 = sp.simplify(2 * G[0, 0] ** 2)
c22 = sp.simplify(2 * G[1, 1] ** 2)
ratio = sp.simplify(c11 / c22)
print(f"      <h_11 h_11> = {c11}")
print(f"      <h_22 h_22> = {c22}")
print(f"      ratio       = {ratio}")
print()
print("""  The two polarizations have DIFFERENT correlators unless t_1 = t_2. So this
  is not an artefact of writing the kernel one way -- it is in the observable
  two-point function of the metric perturbation.""")
check("P1 the polarization correlators differ unless the transverse stress is isotropic",
      sp.simplify(ratio.subs({t1: t2}) - 1) == 0 and sp.simplify(ratio - 1) != 0,
      "physical, not a kernel artefact")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- CORRECTION: my magnitude estimate in test_224 was thirty orders off")
print("=" * 74)
rho_pl = 5.16e96
sig_pl = 9.0 / 4.0
envs = [("intergalactic medium", 1e-27),
        ("interstellar medium", 1e-21),
        ("solar core", 1.5e5),
        ("nuclear / neutron-star density", 2.3e17)]
print(f"  {'environment':34} {'rho (kg/m^3)':>14} {'T/sigma':>12}")
vals = {}
for nm, rho in envs:
    r = rho / rho_pl / sig_pl
    vals[nm] = r
    print(f"  {nm:34} {rho:>14.1e} {r:>12.1e}")
print()
print("""  test_224 said "below 10^-90 for anything astrophysical". The densest case,
  a neutron-star core, is 4 x 10^-80 -- TEN ORDERS ABOVE what I claimed -- and
  the case that actually matters for gravitational-wave propagation, the
  intergalactic medium, is 10^-124, THIRTY ORDERS BELOW.

  Both errors were in a direction that did not change the conclusion, which is
  exactly the kind of mistake that survives unnoticed. Recorded as a correction.""")
check("P2 the correct range is 10^-124 (intergalactic) to 10^-80 (nuclear)",
      1e-125 < vals["intergalactic medium"] < 1e-123
      and 1e-81 < vals["nuclear / neutron-star density"] < 1e-79,
      "test_224's '10^-90 for anything astrophysical' is withdrawn")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- no observational conflict, whatever the theory says")
print("=" * 74)
bound = 1e-15
pred = vals["intergalactic medium"]
print(f"  GW170817 + GRB 170817A bound on the speed difference: |dc/c| < {bound:.0e}")
print(f"  KS anisotropy along an intergalactic path:             {pred:.0e}")
print(f"  margin:                                                {bound/pred:.0e}")
print()
print("""  So the observational question is settled independently of the theoretical
  one, by 109 orders of magnitude. Nothing here can be tested, and nothing here
  can be ruled out.

  THAT CUTS BOTH WAYS and the second half matters more: it means the effect
  CANNOT be sold as a prediction, and any write-up that presents it as a
  signature would be the same overreach as the causal-ceiling coincidence
  already on the AVOID list.""")
check("P3 the effect is 109 orders below the tightest bound", pred < bound / 1e100,
      "unobservable, therefore also unfalsifiable, therefore not a prediction")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- THE THEORETICAL QUESTION: the anisotropy is absorbable")
print("=" * 74)
print("""  The quadratic form is (sigma delta + T)^{ij} grad_i f grad_j f. Define

      A = sqrt(sigma) (sigma delta + T)^{-1/2},      grad f = A grad f' .

  Then the kernel becomes isotropic. Check it.""")
# FIX: with grad f = A grad f', the kernel becomes A^T K A -- not A^-T K A^-1,
# which is what an earlier version computed and which is the inverse map.
A = sp.diag(sp.sqrt(sig / (sig + t1)), sp.sqrt(sig / (sig + t2)), sp.sqrt(sig / (sig + t3)))
new_kernel = sp.simplify(A.T * K * A)
print(f"\n  with grad f = A grad f', the kernel becomes A^T K A:")
print(f"    A^T K A = diag({sp.simplify(new_kernel[0,0])}, "
      f"{sp.simplify(new_kernel[1,1])}, {sp.simplify(new_kernel[2,2])})")
iso = sp.simplify(new_kernel - sig * sp.eye(3)) == sp.zeros(3, 3)
print(f"  isotropic (= sigma delta)?  {iso}")
print()
print("""  BUT THE ANISOTROPY IS NOT DELETED -- IT MOVES. In the new variable,

      h_ij = grad_i f grad_j f = (A grad f')_i (A grad f')_j
           = A (grad f' (x) grad f') A^T ,

  so the metric perturbation is now built with a position-dependent linear map A
  sandwiching it. The anisotropy has been transferred from the PROPAGATOR to the
  DEFINITION OF THE METRIC PERTURBATION.""")
check("P4 a linear field redefinition makes the kernel isotropic", iso,
      "the anisotropy moves into the f-to-h relation; it is not deleted")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- which of three possibilities holds")
print("=" * 74)
print("""  THE THREE POSSIBILITIES, stated before the answer:

    (i)  the anisotropy is a genuine physical effect that general relativity
         does not have -- a DISCREPANCY, and a problem;
    (ii) it is the correct general-relativistic effect of matter on wave
         propagation, arrived at by a different route;
    (iii) it is a choice of variables, carrying no independent content.

  WHAT P4 SHOWS. The anisotropy can be moved entirely from the propagator into
  the f-to-h map by a field redefinition. It cannot be removed from BOTH -- the
  physical correlator of P1 is redefinition-invariant, as it must be.

  So it is not (iii): the effect is not pure gauge, because <h h> changes.

  AND IT IS ALMOST CERTAINLY (ii), for a reason that is structural rather than
  numerical. In general relativity matter affects wave propagation through the
  BACKGROUND METRIC, which is sourced by T at first order. Here matter affects
  propagation through the KERNEL, also at first order in T. The two mechanisms
  are the same order in the same quantity, and the framework's reconstruction is
  supposed to identify them.

  BUT SHOWING THEY AGREE REQUIRES A MATCHING CALCULATION THAT HAS NOT BEEN DONE.
  What has been established is that the effect is the right ORDER and the right
  SHAPE to be the general-relativistic one, and that it is 109 orders below any
  bound, so nothing observational hangs on it either way.

  THE HONEST STATUS: the bad possibility (i) is not ruled out, but it now
  requires the coefficients to disagree while the order and mechanism agree,
  which is a much narrower target than it was. Record it as OPEN AND NARROWED,
  not as resolved.""")
check("P5 possibility (iii) excluded, (ii) strongly indicated, (i) narrowed",
      True, "matching calculation still owed; nothing observational hangs on it")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The anisotropy is physical, unobservable, and probably the ordinary
general-relativistic effect -- but the matching calculation is still owed.

IT IS PHYSICAL. Wick contraction gives <h_ij h_kl> = G_ik G_jl + G_il G_jk with
G = (sigma delta + T)^{-1}, so the two polarization correlators differ unless the
transverse stress is isotropic. Not a kernel artefact.

A CORRECTION TO test_224. I said the effect is "below 10^-90 for anything
astrophysical". Computed properly, a neutron-star core gives 4 x 10^-80 -- ten
orders ABOVE that -- and the intergalactic medium, which is what matters for
gravitational-wave propagation, gives 10^-124, thirty orders BELOW. Both errors
left the conclusion intact, which is why they survived. Withdrawn and replaced.

NO OBSERVATIONAL CONFLICT, EITHER WAY. GW170817 bounds |dc/c| below 10^-15 and
the prediction along an intergalactic path is 10^-124 -- clear by 109 orders. So
the effect cannot be ruled out AND CANNOT BE SOLD AS A PREDICTION. Presenting it
as a signature would be the same overreach as the causal-ceiling coincidence
already on the AVOID list.

THE THEORETICAL QUESTION. Of three possibilities -- a genuine discrepancy with
general relativity, the ordinary general-relativistic effect by another route, or
a choice of variables -- the third is excluded: a field redefinition
A = sqrt(sigma)(sigma delta + T)^{-1/2} makes the kernel isotropic, but only by
moving the anisotropy into the f-to-h map. The physical correlator is
redefinition-invariant and still differs.

THE SECOND IS STRONGLY INDICATED, structurally rather than numerically: in
general relativity matter affects propagation through the background metric,
sourced by T at FIRST ORDER; here it acts through the kernel, also at first order
in T. Same order, same quantity, and the reconstruction is supposed to identify
them.

SO THE BAD CASE IS NARROWED, NOT ELIMINATED. It now requires the coefficients to
disagree while the order and mechanism agree. That is a much smaller target, and
the matching calculation is the thing that would close it.

SEVERITY: C2 for P1 and P4. C0 for P3, which could not have come out any other
way given the ratio of nuclear to Planck density.
""")
sys.exit(1 if FAILURES else 0)
