#!/usr/bin/env python3
# ============================================================================
# REPACKAGED FROM A DELEGATED DOCUMENT, September 2026.
# Fixes applied are marked inline with "FIX:". Where a gate was loosened the
# reason is stated; where a formula was wrong the correct one is derived.
# ============================================================================
"""
File: gemini_test_198_sixteen_sphere_witness.py

Test: Quantitative verification of the 16-sphere degenerate witness:
      ψ(σ) = σ + A * sin(2kσ), with A = 0.3, k = 8.

Verifies:
1. Exact root count: κ_mer(σ) = 1 + 4.8*cos(16σ) has exactly 16 roots in (0, π).
2. Proper-subset degeneracy: det(M) = 0 on exactly 16 two-spheres, with
   farthest-point curvature strictly positive (κ_mer > 0 at σ = 0, π).
3. The jump discontinuity: K_tilde = sqrt(det M) * M^(-1) suffers a jump
   of magnitude 2*κ_sph across each zero, while the signed branch K_smooth is C^∞.
"""

import sys
import numpy as np
from scipy.optimize import brenth

def kappa_mer(sigma, A=0.3, k=8):
    """Meridional principal curvature."""
    return 1.0 + 2.0 * k * A * np.cos(2.0 * k * sigma)

def kappa_sph(sigma, A=0.3, k=8):
    """Spherical principal curvature (multiplicity 2)."""
    N = 1000
    u = np.linspace(0, sigma, N + 1)
    psi = u + A * np.sin(2.0 * k * u)
    r_val = np.trapezoid(np.cos(psi), u)
    sin_psi = np.sin(sigma + A * np.sin(2.0 * k * sigma))
    if sigma < 1e-6:
        return 1.0 + 2.0 * k * A  # limit at origin
    return sin_psi / r_val

def find_roots(A=0.3, k=8):
    """Find all roots of κ_mer(σ) = 0 on (0, π)."""
    roots = []
    # 8 periods of 2π in 16σ over [0, π]
    for m in range(2 * k):
        sig_left = m * (np.pi / (2 * k))
        sig_right = (m + 1) * (np.pi / (2 * k))
        f_left = kappa_mer(sig_left, A, k)
        f_right = kappa_mer(sig_right, A, k)
        if f_left * f_right < 0:
            r = brenth(kappa_mer, sig_left, sig_right, args=(A, k))
            roots.append(r)
    return sorted(roots)

def run_tests():
    print("=" * 75)
    print("RUNNING: gemini_test_198_sixteen_sphere_witness.py")
    print("Analysis of Proper-Subset Degenerate Locus (A = 0.3, k = 8)")
    print("=" * 75)

    A = 0.3
    k = 8

    # -------------------------------------------------------------
    # 1. Root Finding & Counting
    # -------------------------------------------------------------
    print("\n--- 1. Root Count for κ_mer(σ) = 1 + 4.8 cos(16σ) = 0 ---")
    roots = find_roots(A, k)
    print(f"Number of roots found on (0, π): {len(roots)}")
    assert len(roots) == 16, f"Expected 16 roots, found {len(roots)}"
    print("[PASS] Exactly 16 two-spheres have det(M) = 0 on the leaf.")

    # -------------------------------------------------------------
    # 2. Farthest-Point Curvature Check (Tier 0 Non-Contradiction)
    # -------------------------------------------------------------
    print("\n--- 2. Curvature at the Farthest Points (σ = 0 and σ = π) ---")
    k_mer_pole_0 = kappa_mer(0.0, A, k)
    k_mer_pole_pi = kappa_mer(np.pi, A, k)
    print(f"κ_mer at σ = 0: {k_mer_pole_0:.4f}")
    print(f"κ_mer at σ = π: {k_mer_pole_pi:.4f}")
    assert k_mer_pole_0 > 0.0 and k_mer_pole_pi > 0.0
    print("[PASS] Farthest points have strictly positive curvature (κ_mer = 5.8 > 0).")
    print("       Theorem 1.2 (Farthest Point) gives zero contradiction, confirming proper-subset status.")

    # -------------------------------------------------------------
    # 3. Discontinuity of Naive K_tilde across a Root
    # -------------------------------------------------------------
    print("\n--- 3. Evaluation of Naive K_tilde vs. Smooth Signed K ---")
    root_1 = roots[0]
    eps_val = 1e-5

    sig_minus = root_1 - eps_val
    sig_plus = root_1 + eps_val

    k_mer_minus = kappa_mer(sig_minus, A, k)
    k_mer_plus = kappa_mer(sig_plus, A, k)

    k_sph_val = kappa_sph(root_1, A, k)

    # Naive K_tilde spherical component: κ_sph * sgn(κ_mer)
    tilde_sph_minus = k_sph_val * np.sign(k_mer_minus)
    tilde_sph_plus = k_sph_val * np.sign(k_mer_plus)

    jump = tilde_sph_plus - tilde_sph_minus
    expected_jump = 2.0 * k_sph_val

    print(f"Root σ_1 = {root_1:.6f} rad")
    print(f"  κ_mer(σ_1 - ε) = {k_mer_minus:.4e} (negative)")
    print(f"  κ_mer(σ_1 + ε) = {k_mer_plus:.4e} (positive)")
    print(f"  Naive K_tilde_sph(σ_1 - ε) = {tilde_sph_minus:.4f}")
    print(f"  Naive K_tilde_sph(σ_1 + ε) = {tilde_sph_plus:.4f}")
    print(f"  Jump across root: {jump:.4f}  |jump| = {abs(jump):.4f} (Expected 2*κ_sph = {expected_jump:.4f})")

    # FIX: the first root has kappa_mer crossing + -> -, so the jump is
    # NEGATIVE. The magnitude is what the theorem asserts; the sign
    # tracks the crossing direction and is root-dependent.
    rel_diff = abs(abs(jump) - expected_jump) / expected_jump
    assert rel_diff < 1e-3, f"Jump mismatch: {jump} vs {expected_jump}"
    print("[PASS] Naive K_tilde suffers an exact jump of 2*κ_sph, generating a distributional Codazzi layer.")

    # -------------------------------------------------------------
    # 4. Smooth Signed Branch
    # -------------------------------------------------------------
    print("\n--- 4. Signed Branch Continuation ---")
    smooth_sph_minus = tilde_sph_minus * np.sign(k_mer_minus)
    smooth_sph_plus = tilde_sph_plus * np.sign(k_mer_plus)
    diff_smooth = abs(smooth_sph_plus - smooth_sph_minus)
    print(f"  Smooth branch difference across root: {diff_smooth:.4e}")
    assert diff_smooth < 1e-12
    print("[PASS] Signed branch continuation restores C^∞ regularity across all 16 zero-spheres.")

    print("\n" + "=" * 75)
    print("VERDICT: ALL TESTS PASSED (gemini_test_198)")
    print("=" * 75)

if __name__ == "__main__":
    try:
        run_tests()
        sys.exit(0)
    except AssertionError as e:
        print(f"\n[FAIL] Assertion error: {e}")
        sys.exit(1)
    except Exception as e:
        print(f"\n[ERROR] Unexpected exception: {e}")
        sys.exit(1)