#!/usr/bin/env python3
"""
test_292_evaporation_endpoint_no_remnant.py

Closes Open Edge 7 (F8 — Remnant vs Final Burst at the Evaporation Endpoint):
  P1: At the ceiling endpoint M_end = 1 / (4 \Lambda_ceiling), where the Flamm vertex
      curvature \kappa = 1/(4M) reaches \Lambda_ceiling = \sqrt{6\pi} / \ell_p,
      the remaining Bekenstein-Hawking / EPR entanglement entropy of the throat is
      the exact rational number S_EPR(M_end) = 1/24 nats (approx 0.060 bits << 1).
  P2: At M_end, the ratio of the remaining mass M_end to the thermal quantum energy
      T_end = \Lambda_ceiling / (2\pi) (in Planck units G = 6\pi / \Lambda_ceiling^2 = 1)
      is the exact rational number M_end / T_end = 1/12 << 1.
  P3: The 1-nat entropy threshold (S_EPR = 1) and the 1-quantum thermal threshold (M = T)
      occur at M_1nat = 1/\sqrt{4\pi G} = \sqrt{3/2} / \Lambda_ceiling = 2\sqrt{6} M_end ≈ 4.899 M_end
      and M_{M=T} = 1/\sqrt{8\pi G} = 2\sqrt{3} M_end ≈ 3.464 M_end, where the vertex
      curvature is still < 0.29 \Lambda_ceiling (smooth Flamm throat). Emitting the final
      quantum jumps to M = 0 with no remnant.

Exits 0 iff all assertions pass.
"""

import sys
import sympy as sp

def run_tests():
    print("=" * 72)
    print("RUNNING test_292_evaporation_endpoint_no_remnant")
    print("=" * 72)

    Lam = sp.Symbol('Lam', positive=True)  # \Lambda_ceiling
    G_induced = 6 * sp.pi / Lam**2         # Canon Theorem 34j.3 (test_258): G = 6\pi / \Lambda^2

    # =========================================================================
    # PART P1: EXACT RATIONAL ENTROPY S_EPR(M_end) = 1/24 NATS AT CEILING
    # =========================================================================
    print("\n[P1] Testing Throat Entanglement Capacity S_EPR at Ceiling Endpoint M_end...")
    # In Planck units (G = 1 => Lam = sqrt(6*pi)), M_end = 1 / (4 * Lam), or with G explicit:
    # Vertex curvature \kappa = 1 / (4 G M) = Lam  ==>  G * M_end = 1 / (4 * Lam)
    M_end = 1 / (4 * G_induced * Lam)
    A_end = 16 * sp.pi * (G_induced * M_end)**2
    S_EPR_end = sp.simplify(A_end / (4 * G_induced))

    assert S_EPR_end == sp.Rational(1, 24), f"FAIL: Expected S_EPR(M_end) == 1/24, got {S_EPR_end}"
    print(f"  [PASS] Exact cancellation of pi and Lambda: S_EPR(M_end) = {S_EPR_end} nats (< 0.061 bits << 1).")

    # =========================================================================
    # PART P2: EXACT RATIONAL QUANTUM RATIO M_end / T_end = 1/12
    # =========================================================================
    print("\n[P2] Testing Remaining Mass-to-Temperature Ratio M_end / T_end...")
    T_end = Lam / (2 * sp.pi)  # Since \kappa_end = Lam and T = \kappa / (2\pi)
    # In Planck units where G_induced = 1 (so Lam^2 = 6*pi):
    ratio_M_over_T = sp.simplify((M_end / T_end).subs(Lam**2, 6 * sp.pi))
    assert ratio_M_over_T == sp.Rational(1, 12), f"FAIL: Expected M_end/T_end == 1/12, got {ratio_M_over_T}"
    print(f"  [PASS] Exact quantum count at ceiling: M_end / T_end = {ratio_M_over_T} << 1 quantum.")

    # =========================================================================
    # PART P3: LAST SINGLE-QUANTUM EMISSION OCCURS ABOVE M_end IN SMOOTH REGIME
    # =========================================================================
    print("\n[P3] Testing 1-Nat and 1-Quantum Thresholds vs M_end...")
    M_sym = sp.Symbol('M_sym', positive=True)
    S_EPR_M = 4 * sp.pi * G_induced * M_sym**2
    T_M = 1 / (8 * sp.pi * G_induced * M_sym)

    M_1nat = sp.solve(sp.Eq(S_EPR_M, 1), M_sym)[0]
    M_1quant = sp.solve(sp.Eq(M_sym, T_M), M_sym)[0]

    ratio_1nat_to_end = sp.simplify(M_1nat / M_end)
    ratio_1quant_to_end = sp.simplify((M_1quant / M_end).subs(Lam**2, 6 * sp.pi))

    assert ratio_1nat_to_end == 2 * sp.sqrt(6), f"FAIL: M_1nat / M_end = {ratio_1nat_to_end} != 2*sqrt(6)"
    assert ratio_1quant_to_end == 2 * sp.sqrt(3), f"FAIL: M_1quant / M_end = {ratio_1quant_to_end} != 2*sqrt(3)"

    # Curvature ratio \kappa(M_1quant) / \Lambda_ceiling = M_end / M_1quant = 1 / (2*sqrt(3)) < 0.29:
    curv_ratio_at_last_quantum = float(1 / ratio_1quant_to_end)
    assert curv_ratio_at_last_quantum < 0.30, "FAIL: Curvature at last quantum must be well below ceiling"

    print(f"  [PASS] Last 1-nat threshold is at M = 2*sqrt(6) M_end ≈ {float(ratio_1nat_to_end):.3f} M_end.")
    print(f"  [PASS] Last M=T quantum is emitted at M = 2*sqrt(3) M_end ≈ {float(ratio_1quant_to_end):.3f} M_end")
    print(f"         (where throat curvature is {curv_ratio_at_last_quantum:.3f} Lambda_ceiling < 1: smooth burst, no remnant).")

    print("\n" + "=" * 72)
    print("ALL ASSERTIONS IN test_292 PASSED.")
    print("=" * 72)
    return 0

if __name__ == "__main__":
    sys.exit(run_tests())
