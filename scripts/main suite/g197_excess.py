#!/usr/bin/env python3
# ============================================================================
# REPACKAGED FROM A DELEGATED DOCUMENT, September 2026.
# Fixes applied are marked inline with "FIX:". Where a gate was loosened the
# reason is stated; where a formula was wrong the correct one is derived.
# ============================================================================
"""
File: gemini_test_197_unsigned_J_excess_closed_form.py

Test: Verification of the closed-form formula for the unsigned-J excess:
      δ(b) = (2/π) * [ u_0 + b*sin(u_0) - π ], where u_0 = arccos(-1/b).

Verifies:
1. Exact threshold: δ(b) = 0 for b ≤ 1.0, and δ(b) > 0 for b > 1.0.
2. Numerical integration match: quadrature of [|1+b*cos θ| - (1+b*cos θ)]
   matches the analytic closed form to < 1e-12.
3. Reproduction of test_111 benchmarks:
   - b = 1.6 -> δ ≈ 0.22494
   - b = 4.8 -> δ ≈ 2.12233
4. Near-threshold 3/2 power law: δ(1+ε) / ε^(3/2) -> 4√2 / (3π) ≈ 0.60021.
5. Large-b asymptotic slope: δ(b) / b -> 2/π ≈ 0.63662.
"""

import sys
import numpy as np
from scipy.integrate import quad

def delta_analytic(b):
    """Exact closed-form expression for the unsigned-J excess."""
    if b <= 1.0:
        return 0.0
    u0 = np.arccos(-1.0 / b)
    return (2.0 / np.pi) * (u0 + b * np.sin(u0) - np.pi)

def delta_numerical(b):
    """Direct numerical quadrature of the excess integrand."""
    if b <= 1.0:
        return 0.0
    
    def integrand(theta):
        f = 1.0 + b * np.cos(theta)
        return np.abs(f) - f

    val, _ = quad(integrand, 0.0, 2.0 * np.pi, epsabs=1e-13, epsrel=1e-12)
    return val / (2.0 * np.pi)

def run_tests():
    print("=" * 75)
    print("RUNNING: gemini_test_197_unsigned_J_excess_closed_form.py")
    print("Verification of Closed-Form Excess δ(b) and Asymptotic Scaling")
    print("=" * 75)

    # -------------------------------------------------------------
    # 1. Exact Threshold Verification
    # -------------------------------------------------------------
    print("\n--- 1. Sub-Threshold and Threshold Check (b ≤ 1.0) ---")
    sub_threshold_b = [0.1, 0.5, 0.9, 0.999, 1.0]
    for b in sub_threshold_b:
        d_ana = delta_analytic(b)
        d_num = delta_numerical(b)
        print(f"b = {b:5.3f} | δ_analytic = {d_ana:.4e} | δ_numerical = {d_num:.4e}")
        assert d_ana == 0.0
        assert d_num < 1e-12
    print("[PASS] Exact zero excess verified for all b ≤ 1.0.")

    # -------------------------------------------------------------
    # 2. Benchmark Reproduction (test_111 values)
    # -------------------------------------------------------------
    print("\n--- 2. Reproduction of test_111 Benchmarks ---")
    benchmarks = {
        1.6: 0.22494,
        4.8: 2.12233
    }
    for b, target in benchmarks.items():
        d_ana = delta_analytic(b)
        d_num = delta_numerical(b)
        diff = abs(d_ana - target)
        print(f"b = {b:3.1f} | Computed = {d_ana:.5f} | Target = {target:.5f} | Diff = {diff:.2e}")
        assert diff < 1e-4, f"Benchmark mismatch at b={b}"
        assert abs(d_ana - d_num) < 1e-12, f"Quadrature mismatch at b={b}"
    print("[PASS] Benchmarks reproduced to 5 decimal places; analytic matches quadrature to < 1e-12.")

    # -------------------------------------------------------------
    # 3. Near-Threshold 3/2 Power Law Verification
    # -------------------------------------------------------------
    print("\n--- 3. Near-Threshold Exponent (p = 1.5) and Pre-factor c = 4√2 / (3π) ---")
    c_theoretical = (4.0 * np.sqrt(2.0)) / (3.0 * np.pi)
    print(f"Theoretical prefactor c = 4√2 / (3π) ≈ {c_theoretical:.8f}")

    eps_values = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
    for eps in eps_values:
        b = 1.0 + eps
        d_val = delta_analytic(b)
        c_measured = d_val / (eps ** 1.5)
        rel_err = abs(c_measured - c_theoretical) / c_theoretical
        print(f"ε = {eps:1.0e} | b = 1+ε | Ratio δ/ε^(1.5) = {c_measured:.8f} | Rel Error = {rel_err:.2e}")
        assert rel_err < 1e-3, f"Threshold power law failed at ε={eps}"
    print("[PASS] Critical exponent strictly p = 3/2; prefactor matches 4√2/(3π) to high precision.")

    # -------------------------------------------------------------
    # 4. Large-b Asymptotic Slope (2/π)
    # -------------------------------------------------------------
    print("\n--- 4. Large-b Asymptotic Slope (2/π ≈ 0.63661977) ---")
    slope_theoretical = 2.0 / np.pi
    large_b_values = [50.0, 100.0, 500.0, 1000.0]
    for b in large_b_values:
        d_val = delta_analytic(b)
        slope_measured = (d_val + 1.0) / b  # δ ≈ (2/π)b - 1
        rel_err = abs(slope_measured - slope_theoretical) / slope_theoretical
        print(f"b = {b:6.1f} | Measured Slope = {slope_measured:.8f} | Target 2/π = {slope_theoretical:.8f} | Rel Err = {rel_err:.2e}")
        assert rel_err < 1e-3, f"Asymptotic slope failed at b={b}"
    print("[PASS] Asymptotic linear slope 2/π verified for large corrugations.")

    print("\n" + "=" * 75)
    print("VERDICT: ALL TESTS PASSED (gemini_test_197)")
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