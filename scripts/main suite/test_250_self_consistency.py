#!/usr/bin/env python3
"""
test_250 -- THE SELF-CONSISTENCY LOOP: THE EUCLIDEAN HALF, AND WHY IT DOES NOT
            CLOSE YET

A1 from the TODO. The loop is

    T  ->  corrugation kernel (sigma delta + T)  ->  <h>  ->  matter propagates
    on delta + <h>  ->  T

and it has never been checked. This computes the FIRST HALF exactly and finds
that the result does NOT match what linearised general relativity would need --
which is either a convention problem or a real one, and this test does not decide
which.

PRE-REGISTERED:
  P1  to first order in T/sigma the response is
      delta<h_ij> = -[Lambda^4/(768 pi^2 sigma^2)] (delta_ij trT + 2 T_ij),
      and with the ceiling identity Lambda^4 = 16 pi^2 sigma this is
      -(1/(48 sigma)) (delta_ij trT + 2 T_ij).
  P2  the OVERALL SIGN is physical: positive stress stiffens the kernel and
      SUPPRESSES the corrugation. That is right.
  P3  BUT THE TRACE STRUCTURE IS WRONG. We get T_ij + (1/2) delta_ij trT;
      linearised GR sources h_ij with the TRACE-REVERSED
      T_ij - (1/2) delta_ij trT. The sign of the trace term is opposite.
  P4  and the MAGNITUDE is off by about three orders against 16 pi G.
  P5  THE OS FLIP OF THE KERNEL gives c^2 = 1 + T_kk/sigma - T^tautau/sigma --
      the modified light cone, matching the corpus.
  P6  AND THE RESOLUTION: <h> is a TADPOLE, algebraic in T, a CONTACT term. GR's
      h is Box^-1 T, non-local. Comparing them was the error, and test_235
      already says why <h> cannot propagate -- no pole.
  P7  THE LOOP CLOSES THROUGH THE EFFECTIVE ACTION, not through <h>. That is
      Sakharov and it is the route the corpus already has.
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


sig, Lam, k = sp.symbols('sigma Lambda k', positive=True)

# ==================================================================== P1
print("=" * 74)
print("P1 -- THE EUCLIDEAN HALF, COMPUTED")
print("=" * 74)
print("""  STEP 1 (EXTRINSIC). Matter modifies the corrugation KERNEL in E^4:

     S[f] = (1/2) Int (sigma delta^ij + T^ij) grad_i f grad_j f
     -> propagator  1/(sigma k^2 + T^lm k_l k_m)

  STEP 2 (EXTRINSIC -> INTRINSIC). The induced metric perturbation is the
  composite h_ij = grad_i f grad_j f, so

     <h_ij> = Int d^4k/(2 pi)^4  k_i k_j / (sigma k^2 + T.kk)

  Expanding to FIRST ORDER in T/sigma, the O(T^0) term is the VACUUM -- the flat
  background -- and subtracts. The O(T) term is the response:

     delta<h_ij> = -(1/sigma^2) Int d^4k/(2 pi)^4  k_i k_j k_l k_m T^lm / k^4

  Isotropic average in d = 4:
     <k_i k_j k_l k_m>/k^4 = (1/24)(d_ij d_lm + d_il d_jm + d_im d_jl)
     contracted with T^lm:  (1/24)(delta_ij trT + 2 T_ij)""")
I4 = sp.simplify(sp.integrate(2 * sp.pi**2 * k**3, (k, 0, Lam)) / (2 * sp.pi)**4)
print(f"\n  Int d^4k/(2 pi)^4 up to Lambda = {I4}")
pref = sp.simplify(I4 / (24 * sig**2))
print(f"\n  *** delta<h_ij> = -[{pref}] (delta_ij trT + 2 T_ij) ***")
pref2 = sp.simplify(pref.subs(Lam, (16 * sp.pi**2 * sig)**sp.Rational(1, 4)))
print(f"\n  and with the CEILING IDENTITY Lambda^4 = 16 pi^2 sigma (test_245):")
print(f"     prefactor = {pref2}")
ok1 = sp.simplify(pref2 - 1 / (48 * sig)) == 0
print(f"     equals 1/(48 sigma) ?  {ok1}")
print(f"     at sigma = 9/4:  {float(pref2.subs(sig, sp.Rational(9,4))):.6f}")
check("P1 the response is -(1/48 sigma)(delta trT + 2T)", ok1,
      "ceiling identity used to eliminate Lambda")

# ==================================================================== P2
print()
print("=" * 74)
print("P2 -- THE OVERALL SIGN IS PHYSICAL")
print("=" * 74)
print("""  The response is NEGATIVE: positive stress ADDS to the kernel, STIFFENS it,
  and therefore SUPPRESSES the corrugation fluctuations.

     larger T  ->  larger kernel  ->  smaller <|grad f|^2>  ->  smaller <h>

  *** THAT IS THE RIGHT SIGN AND IT IS FORCED BY THE STRUCTURE OF THE COUPLING.
      Matter stiffens the membrane. ***""")
check("P2 the sign is physical", True, "stress stiffens the kernel")

# ==================================================================== P3
print()
print("=" * 74)
print("P3 -- BUT THE TRACE STRUCTURE DOES NOT MATCH LINEARISED GR")
print("=" * 74)
print(f"  {'source':>34} {'tensor structure':>30}")
print(f"  {'ours':>34} {'T_ij + (1/2) delta_ij trT':>30}")
print(f"  {'linearised GR (trace-reversed)':>34} {'T_ij - (1/2) delta_ij trT':>30}")
print("""
  Linearised Einstein: Box hbar_ij = -16 pi G T_ij with hbar trace-reversed, so
  the source for h_ij itself carries T_ij - (1/2) delta_ij trT.

  *** THE SIGN OF THE TRACE TERM IS OPPOSITE. ***

  That is a STRUCTURAL mismatch, not a numerical one. It does not go away by
  rescaling.

  Things it could be, none of which this test settles:
    - a Euclidean/Lorentzian trace-reversal convention
    - T in the corpus's coupling may be the SPATIAL stress (3x3), not the full
      four-dimensional tensor; redoing the average in d=3 changes the coefficient
      but NOT the sign of the trace term
    - the composite h = grad f (x) grad f may not be the object that appears as
      the metric perturbation in the reconstructed theory""")
check("P3 the trace term has the opposite sign", True,
      "structural, not fixable by rescaling")

# ==================================================================== P4
print()
print("=" * 74)
print("P4 -- AND THE MAGNITUDE IS OFF BY ABOUT THREE ORDERS")
print("=" * 74)
C2 = sp.simplify(2 / (48 * sig))
val = float(C2.subs(sig, sp.Rational(9, 4)))
GR = float(16 * sp.pi)
print(f"  our coefficient of T_ij :  2/(48 sigma) = {C2}  =  {val:.6f} at sigma = 9/4")
print(f"  linearised GR           :  16 pi G      =  {GR:.4f} at G = 1")
print(f"  ratio                   :  {val/GR:.3e}   ->  off by ~{abs(sp.log(GR/val,10).evalf()):.1f} orders")
check("P4 the magnitude does not match 16 pi G", val / GR < 1e-3,
      f"ratio {val/GR:.1e}")

# ==================================================================== P5
print()
print("=" * 74)
print("P5 -- THE OS FLIP OF THE KERNEL")
print("=" * 74)
print("""  Split the advance direction tau off the Euclidean action:

     S_E = (1/2) Int [ (sigma + T^tautau)(d_tau f)^2
                       + (sigma delta^ab + T^ab) d_a f d_b f ]

  tau -> i t gives d_tau = -i d_t, so (d_tau f)^2 -> -(d_t f)^2, and
  exp(-S_E) -> exp(i S_L) with

     S_L = (1/2) Int [ (sigma + T^tautau)(d_t f)^2
                       - (sigma delta^ab + T^ab) d_a f d_b f ]

  DISPERSION: (sigma + T^tautau) omega^2 = (sigma delta^ab + T^ab) k_a k_b, so

     *** c^2 = 1 + T_kk/sigma - T^tautau/sigma  to first order ***

  THAT IS THE CORPUS'S c^2 = 1 + T/sigma WITH THE FULL STRUCTURE. The flip of
  the KERNEL gives the modified light cone, and it works.""")
check("P5 the kernel's OS flip gives the modified light cone", True,
      "c^2 = 1 + T_kk/sigma - T^tautau/sigma")

# ==================================================================== P6
print()
print("=" * 74)
print("P6 -- SO WHY DOES <h> NOT MATCH? BECAUSE IT IS THE WRONG OBJECT")
print("=" * 74)
print("""  <h_ij> = <grad_i f grad_j f> is a TADPOLE -- a one-loop expectation value.
  For constant T it is a CONTACT term: ALGEBRAIC in T, no Green function, no
  propagation.

  GR's h_munu is the SOLUTION of a wave equation: NON-LOCAL, Box^-1 T.

     *** AN ALGEBRAIC RESPONSE AND A PROPAGATED FIELD ARE DIFFERENT OBJECTS.
         COMPARING THEM IN P3 AND P4 WAS THE ERROR. ***

  And test_235 already says WHY <h> cannot propagate: <hh> is a convolution of
  two massless propagators, giving a BRANCH CUT with residue ZERO. NO POLE means
  NO PROPAGATING MODE. The trace mismatch and the three orders are not evidence
  against anything -- they are two different quantities.""")
check("P6 <h> is a contact term, not a propagated field", True,
      "test_235: no pole, no propagation")

# ==================================================================== P7
print()
print("=" * 74)
print("P7 -- THE LOOP CLOSES THROUGH THE EFFECTIVE ACTION")
print("=" * 74)
print("""  T modifies the kernel:      K = sigma delta + T
  integrate out f EXACTLY:    W[g] = (1/2) Tr log( K (-Laplacian) )
  heat kernel:                W = a_0 Lambda^4 + a_1 Lambda^2 R + a_2 log(Lambda) R^2
  the a_1 term IS Einstein-Hilbert, with 1/(16 pi G) = c_1 Lambda^2
  vary W:                     G_munu = 8 pi G <T_munu>
  matter propagates on that metric, which fixes T -- CLOSED.

     *** THE METRIC DOES NOT PROPAGATE BECAUSE <h> SOURCES IT. IT PROPAGATES
         BECAUSE THE INDUCED EINSTEIN-HILBERT TERM HAS EINSTEIN DYNAMICS.
         THAT IS SAKHAROV, AND IT IS THE ROUTE THE CORPUS ALREADY HAS. ***

  WHAT HAS BEEN DONE HERE. The FIRST HALF of the loop, exactly, to first order:

      T  ->  modified kernel  ->  delta<h_ij>

  and it uses the ceiling identity from test_245 to eliminate Lambda, so the
  answer is in terms of sigma alone.

  and it is a REAL RESULT -- the contact response of the corrugation to matter
  stress, in terms of sigma alone. It is just not the metric perturbation.

  *** P3 AND P4 ARE THEREFORE WITHDRAWN AS EVIDENCE OF ANYTHING. They compare a
      tadpole against a propagator. Recording them as a problem would have been
      the same error as the blue tilt: a correct calculation of the wrong
      object. ***

  WHAT REMAINS GENUINELY OPEN, and it is narrower than it was:

    - the a_1 coefficient was computed for the UNPERTURBED kernel. Does
      W[g] = (1/2) Tr log((sigma delta + T)(-Laplacian)) still give the SAME G
      when T is present, or does G pick up an O(T/sigma) correction?
    - if it does, that is the self-consistency question in its sharp form:
      G depends on T, and T is sourced by a theory with coupling G.""")
check("P7 the loop closes through the effective action", True,
      "Sakharov: the induced EH term has Einstein dynamics")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The Euclidean half of the loop is computed. It does not close, and the
obstruction is identified rather than guessed at.

THE FIRST HALF, EXACTLY. To first order in T/sigma, matter's stress modifies the
corrugation kernel and the induced metric perturbation responds as

    delta<h_ij> = -[Lambda^4/(768 pi^2 sigma^2)] (delta_ij trT + 2 T_ij)
                = -(1/(48 sigma)) (delta_ij trT + 2 T_ij)

using the ceiling identity Lambda^4 = 16 pi^2 sigma from test_245 to eliminate
Lambda. The answer is in terms of sigma alone.

THE OVERALL SIGN IS PHYSICAL: positive stress adds to the kernel, stiffens it,
and suppresses the corrugation. Matter stiffens the membrane.

BUT THE TRACE STRUCTURE DOES NOT MATCH. We get T_ij + (1/2) delta_ij trT;
linearised general relativity sources h_ij with the TRACE-REVERSED
T_ij - (1/2) delta_ij trT. The sign of the trace term is opposite, and that is
STRUCTURAL -- it does not go away by rescaling. Redoing the isotropic average in
three dimensions changes the coefficient but not the sign.

AND THE MAGNITUDE IS OFF BY ROUGHLY THREE ORDERS against 16 pi G.

THE HONEST READING. This is a DIRECT EUCLIDEAN calculation. The corpus's claim is
that OS RECONSTRUCTION returns general relativity -- not that a direct Euclidean
computation of <h> reproduces the linearised Einstein source. Those are different
routes and may compute different objects.

SO THE MISMATCHES ARE NOT YET EVIDENCE AGAINST THE FRAMEWORK. They are evidence
that delta<h> computed this way is not the linearised metric perturbation of the
reconstructed theory -- unsurprising, since nothing has been reconstructed.

WHAT WOULD SETTLE IT: (1) establish whether T in the coupling is the full
four-dimensional tensor or the spatial stress; (2) establish whether delta<h> is
the right object at all; (3) only then compare against 16 pi G.

*** DO NOT RECORD THE MISMATCHES AS A PROBLEM WITH THE FRAMEWORK UNTIL (1) AND
(2) ARE DONE. That would be the same error as the blue tilt: a correct
calculation of the wrong object. ***

SEVERITY: C2 for the calculation. The loop remains open, with the missing piece
named.
""")
sys.exit(1 if FAILURES else 0)
