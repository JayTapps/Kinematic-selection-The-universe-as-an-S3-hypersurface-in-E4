"""leafgeom test suite. Every check is against a closed form or a published value."""
import math

import numpy as np
import pytest
import sympy as sp

from leafgeom import Hypersurface, integrals, realizability, milnor, classify, report, physics
from leafgeom import examples as ex

PI2 = math.pi ** 2


# ---- extrinsic --------------------------------------------------------------------------
def test_round_sphere_curvatures_and_integrals():
    a = 2.0
    s = ex.round_sphere(a)
    np.testing.assert_allclose(s.principal_curvatures(0.7, 1.1, 2.0), [1 / a] * 3, rtol=1e-12)
    I = integrals(s, npts=[32, 32, 32])
    M = I["M_k = ∫σ_k dA"]
    np.testing.assert_allclose(M, [2 * PI2 * a ** 3, 6 * PI2 * a ** 2, 6 * PI2 * a, 2 * PI2], rtol=1e-10)
    assert I["enclosed volume"] == pytest.approx(PI2 * a ** 4 / 2, rel=1e-10)
    assert I["Gauss map degree"] == pytest.approx(1, abs=1e-10)
    assert I["Reilly bound on λ1"] == pytest.approx(3 / a ** 2, rel=1e-10)   # equality: λ1(S^3(a)) = 3/a²
    assert max(abs(v) for v in I["Minkowski residuals (should be 0)"]) < 1e-12
    assert max(abs(v) for v in I["AF deficits, curvature form: M1²-3M0M2, M2²-3M1M3"]) < 1e-8 * M[1] ** 2


def test_ellipsoid_minkowski_degree_volume_and_strict_AF():
    a, b, c, d = 1, 1.3, 1.6, 2.0
    I = integrals(ex.ellipsoid(a, b, c, d), npts=[48, 48, 48])
    assert max(abs(v) for v in I["Minkowski residuals (should be 0)"]) < 1e-9
    assert I["Gauss map degree"] == pytest.approx(1, abs=1e-9)
    assert I["enclosed volume"] == pytest.approx(PI2 / 2 * a * b * c * d, rel=1e-10)
    assert all(v > 1 for v in I["AF deficits, curvature form: M1²-3M0M2, M2²-3M1M3"])


def test_tube_has_degree_zero_and_its_volume():
    R, rho = 2, 0.5
    I = integrals(ex.tube(R, sp.Rational(1, 2)), npts=[40, 40, 40])
    assert I["Gauss map degree"] == pytest.approx(0, abs=1e-9)
    assert I["enclosed volume"] == pytest.approx(2 * math.pi * R * 4 / 3 * math.pi * rho ** 3, rel=1e-10)
    assert max(abs(v) for v in I["Minkowski residuals (should be 0)"]) < 1e-9


def test_flamm_leaf_extrinsic_matches_intrinsic():
    """σ3² = det M = 2M³/r⁹ and σ2 = 0 (scalar-flat); at the throat det M = 1/(256 M⁶)."""
    f = ex.flamm(1)
    r = np.array([2.5, 3.5, 6.0]); th = np.array([1.0, 0.7, 2.2]); ph = np.array([0.5, 1.0, 4.0])
    np.testing.assert_allclose(f.sigma(3, r, th, ph) ** 2, 2 / r ** 9, rtol=1e-10)
    np.testing.assert_allclose(f.sigma(2, r, th, ph), 0, atol=1e-12)
    R = realizability(ex.schwarzschild_slice_metric(1))
    assert sp.simplify(R.detM - 2 / ex.r ** 9) == 0
    assert sp.limit(R.detM, ex.r, 2) == sp.Rational(1, 256)
    assert R.codazzi_is_zero()
    assert R.at(2.5, 1.0, 0.5)["convex"] is False          # the indefinite branch


def test_intrinsic_engine_recovers_extrinsic_curvatures():
    pb = ex.paraboloid()
    pt = (0.3, -0.2, 0.4)
    r0 = realizability(pb.metric()).at(*pt)
    np.testing.assert_allclose(r0["principal curvatures (candidate)"], pb.principal_curvatures(*pt), rtol=1e-9)
    assert r0["Codazzi holds"]


def test_classification():
    pts = np.array([[0.7, 1.1, 2.0], [1.3, 0.4, 5.0], [2.2, 2.5, 0.3]])
    c = classify(ex.round_sphere(1.5), pts)
    assert c["umbilic everywhere (pieces of spheres or hyperplanes)"] and c["isoparametric (all σ_k constant)"]
    c = classify(ex.ellipsoid(), pts)
    assert c["locally convex (principal curvatures of one sign)"] and not c["constant mean curvature"]
    c = classify(ex.flamm(1), np.array([[2.5, 1.0, 0.5], [3.5, 0.7, 1.0]]))
    assert c["scalar-flat (σ2 = 0: the induced metric has R = 0)"]


# ---- intrinsic: the Thurston atlas and beyond ----------------------------------------------
def test_thurston_atlas_gate():
    assert milnor(1, 1, 1)["det M"] == sp.Rational(1, 64)            # S^3: M = ¼ Id
    assert milnor(1, 1, -1)["det M"] == sp.Rational(-7, 64)          # SL2R~
    assert milnor(1, 0, 0)["det M"] == sp.Rational(-3, 64)           # Nil (paper 3 prints -3/16; eigenvalues (-3/4, 1/4, 1/4))
    assert milnor(1, -1, 0)["det M"] == 1                            # Sol
    assert sp.simplify(realizability(ex.hyperbolic_metric(2)).detM + sp.Rational(1, 64)) == 0   # H^3: -a^-6
    assert sp.simplify(realizability(ex.nil_metric()).detM + sp.Rational(3, 64)) == 0


def test_sol_fails_codazzi_with_the_published_components():
    C = realizability(ex.sol_metric()).codazzi
    z = ex.z
    assert sp.simplify(C[0][2][0] - 2 * sp.exp(2 * z)) == 0
    assert sp.simplify(C[1][2][1] + 2 * sp.exp(-2 * z)) == 0
    assert sp.simplify(C[2][0][0] + 2 * sp.exp(2 * z)) == 0
    assert sp.simplify(C[2][1][1] - 2 * sp.exp(-2 * z)) == 0


def test_round_sphere_realizable_and_degenerate_branches():
    v, _ = realizability(ex.round_S3_metric(1)).verdict([(0.7, 1.1, 0.3), (1.2, 0.5, 2.0)])
    assert v.startswith("locally realizable and rigid, locally convex")
    r = realizability(ex.S2xR_metric()).at(0.7, 0.4, 0.2)
    assert r["branch"].startswith("degenerate") and r["rank M"] == 1
    r = realizability(ex.flat_metric()).at(0.1, 0.2, 0.3)
    assert r["branch"].startswith("degenerate") and r["rank M"] == 0


def test_berger_sphere_excluded_and_not_conformally_flat():
    b = ex.berger_metric(sp.Rational(1, 2))
    R = realizability(b)
    assert sp.simplify(R.detM - sp.Rational(13, 4096)) == 0
    v, _ = R.verdict([(0.7, 0.4, 0.2), (1.1, 2.0, 0.9)])
    assert v.startswith("not realizable: det M > 0 but the Codazzi equation fails")
    assert not b.is_conformally_flat()
    assert ex.round_S3_metric(1).is_conformally_flat() and ex.hyperbolic_metric(1).is_conformally_flat()


def test_heat_kernel_round_S3():
    hk = ex.round_S3_metric(1).heat_kernel        # Tr e^{tΔ} ~ (4πt)^{-3/2} Vol (1 + t + t²/2 + ...)
    assert hk["a1"] == 1 and hk["a2"] == sp.Rational(1, 2)


# ---- physics layer ---------------------------------------------------------------------------
def test_physics_constants_and_ladder():
    for L in (2.0, 10.0, 137.0):
        assert physics.constants(L)["sigma G^2"] == pytest.approx(9 / 4, rel=1e-12)
    a, L = 3.0, 10.0
    M = [2 * PI2 * a ** 3, 6 * PI2 * a ** 2, 6 * PI2 * a, 2 * PI2]
    lad = physics.ladder(M, L, a=a)
    assert lad["tension / energy"] == pytest.approx((L * a) ** 2 / 2, rel=1e-12)


def test_report_runs():
    rep = report(ex.round_sphere(1), physics=True, Lambda=10.0, a=1.0)
    assert rep["integral geometry"]["Gauss map degree"] == pytest.approx(1, abs=1e-9)
    rep = report(ex.sol_metric(), points=[(0.1, 0.2, 0.3)])
    assert rep["realizability verdict"].startswith("not realizable")
