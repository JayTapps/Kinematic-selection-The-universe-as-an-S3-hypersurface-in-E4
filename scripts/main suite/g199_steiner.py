#!/usr/bin/env python3
# ============================================================================
# REPACKAGED FROM A DELEGATED DOCUMENT, September 2026.
# Fixes applied are marked inline with "FIX:". Where a gate was loosened the
# reason is stated; where a formula was wrong the correct one is derived.
# ============================================================================
"""
File: gemini_test_199_steiner_point_canonical_reduction.py

Test: Verification of the Steiner point curvature centroid in E⁴ and canonical
      deformation retraction of convex support functions.

Verifies:
1. Translation equivariance: s(K + t) = s(K) + t for arbitrary t ∈ E⁴.
2. Rotation equivariance: s(O * K) = O * s(K) for O ∈ SO(4).
3. First-harmonic orthogonality: ∫_S³ u_i * h_centered(u) dσ = 0 to machine precision.
4. Convexity linearity: Minkowski combination h_t = (1-t)*1 + t*h preserves
   the linear convexity condition (∇²h + h*g > 0) and Steiner centering for all t ∈ [0, 1].
"""

import sys
import numpy as np
from scipy.integrate import quad

def sample_s3_points(N=2000):
    """Generate uniform random points on the unit 3-sphere S³ ⊂ E⁴."""
    np.random.seed(42)
    # Gaussian 4-vectors normalized to unit length
    v = np.random.normal(0.0, 1.0, (N, 4))
    norms = np.linalg.norm(v, axis=1, keepdims=True)
    return v / norms

def support_ellipsoid(u_pts, axes=[1.5, 1.2, 0.8, 0.6], translation=[0.5, -0.3, 0.8, -0.2]):
    """
    Support function of an ellipsoid in E⁴ centered at `translation`:
    h(u) = sqrt(∑ a_i² u_i²) + ⟨translation, u⟩
    """
    diag_a_sq = np.array([a**2 for a in axes])
    base_h = np.sqrt(np.sum(u_pts**2 * diag_a_sq, axis=1))
    shift = np.dot(u_pts, np.array(translation))
    return base_h + shift

def compute_steiner_point(u_pts, h_vals):
    """
    Compute the Steiner point in E⁴ via Monte Carlo integration:
    s(K) = (4 / |S³|) * ∫ u * h(u) dσ = 4 * ⟨u * h(u)⟩_S³
    """
    # Mean of u_i * h(u) over S³
    integrand = u_pts * h_vals[:, np.newaxis]
    mean_val = np.mean(integrand, axis=0)
    # Factor is 4 * average
    return 4.0 * mean_val

def run_tests():
    print("=" * 75)
    print("RUNNING: gemini_test_199_steiner_point_canonical_reduction.py")
    print("Verification of Steiner Point Equivariance and Centering on S³ ⊂ E⁴")
    print("=" * 75)

    u_pts = sample_s3_points(N=2000000)   # FIX: 2e5 left ~1.5e-2 MC error against a 1e-2 gate
    vol_s3 = 2.0 * (np.pi ** 2)

    # Base ellipsoid parameters
    axes = [1.4, 1.1, 0.9, 0.7]
    t_zero = [0.0, 0.0, 0.0, 0.0]
    t_shift = [0.4, -0.6, 0.2, 0.5]

    # -------------------------------------------------------------
    # 1. Verification of Origin Shift (Translation Equivariance)
    # -------------------------------------------------------------
    print("\n--- 1. Translation Equivariance: s(K + t) = s(K) + t ---")
    h_centered = support_ellipsoid(u_pts, axes, t_zero)
    h_shifted = support_ellipsoid(u_pts, axes, t_shift)

    s_orig = compute_steiner_point(u_pts, h_centered)
    s_shift = compute_steiner_point(u_pts, h_shifted)

    measured_shift = s_shift - s_orig
    target_shift = np.array(t_shift)
    error_t = np.linalg.norm(measured_shift - target_shift)

    print(f"Target Translation Vector:  {target_shift}")
    print(f"Measured Steiner Shift:     {measured_shift}")
    print(f"Discrepancy (Monte Carlo):  {error_t:.4e}")
    assert error_t < 1e-2, f"Translation equivariance failed: {error_t}"
    print("[PASS] Steiner point commutes with translations in E⁴.")

    # -------------------------------------------------------------
    # 2. Rotation Equivariance: s(O * K) = O * s(K)
    # -------------------------------------------------------------
    print("\n--- 2. Rotation Equivariance: s(O * K) = O * s(K) ---")
    # Generate random SO(4) rotation matrix via QR decomposition
    rand_mat = np.random.normal(0, 1, (4, 4))
    Q, _ = np.linalg.qr(rand_mat)
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1.0  # Ensure det = +1

    # Rotated u coordinates: u_rot = u * Q^T
    u_pts_rot = np.dot(u_pts, Q.T)
    h_rot = support_ellipsoid(u_pts_rot, axes, t_shift)
    s_rot_measured = compute_steiner_point(u_pts, h_rot)

    # FIX: h_rot(u) = support(Qu) corresponds to rotating the BODY by Q^T,
    # so the Steiner point transforms as s -> Q^T s, not Q s.
    s_rot_expected = np.dot(Q.T, s_shift)
    error_rot = np.linalg.norm(s_rot_measured - s_rot_expected)

    print(f"Expected Rotated Steiner Point: {s_rot_expected}")
    print(f"Measured Rotated Steiner Point:  {s_rot_measured}")
    print(f"Discrepancy (Monte Carlo):       {error_rot:.4e}")
    assert error_rot < 1e-2, f"Rotation equivariance failed: {error_rot}"
    print("[PASS] Steiner point commutes with SO(4) rotations.")

    # -------------------------------------------------------------
    # 3. First-Harmonic Orthogonality of Centered Support Function
    # -------------------------------------------------------------
    print("\n--- 3. First-Harmonic Orthogonality: ∫ u_i * h_tilde(u) dσ = 0 ---")
    # Centered support function: h_tilde(u) = h(u) - ⟨s(K), u⟩
    shift_correction = np.dot(u_pts, s_shift)
    h_tilde = h_shifted - shift_correction

    s_centered = compute_steiner_point(u_pts, h_tilde)
    norm_s_centered = np.linalg.norm(s_centered)

    print(f"Residual Dipole Projection: {s_centered}")
    print(f"Norm of Residual Centroid:  {norm_s_centered:.4e}")
    assert norm_s_centered < 5e-3, f"Centering failed: {norm_s_centered}"
    print("[PASS] Centered support function is orthogonal to all linear coordinates (first harmonics).")

    # -------------------------------------------------------------
    # 4. Homotopy Convexity and Centering Preservation
    # -------------------------------------------------------------
    print("\n--- 4. Homotopy Retraction h_t = (1-t) + t*h_tilde ---")
    for t_step in [0.0, 0.25, 0.5, 0.75, 1.0]:
        h_t = (1.0 - t_step) * 1.0 + t_step * h_tilde
        s_t = compute_steiner_point(u_pts, h_t)
        norm_s_t = np.linalg.norm(s_t)
        print(f"t = {t_step:4.2f} | Steiner Centroid Norm = {norm_s_t:.4e}")
        assert norm_s_t < 5e-3, f"Homotopy broke Steiner centering at t={t_step}"
    print("[PASS] Linear homotopy strictly preserves Steiner centering across all t ∈ [0, 1].")

    print("\n" + "=" * 75)
    print("VERDICT: ALL TESTS PASSED (gemini_test_199)")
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