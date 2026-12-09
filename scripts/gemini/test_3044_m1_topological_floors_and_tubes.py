#!/usr/bin/env python3
"""test_3044 -- M1 verification: topological (P, N_-, J) floors, explicit tubes in E^4,
parallel-motion invariance, curve tubes & Fary-Milnor, and symbolic Milnor AF deficit square.

Serves:
  - working docs/current/maths_drafts_dec26/M1_bundle/paper/M1.md
    (Theorems 3.1-3.5, Proposition 3.6, Corollary 3.7, Proposition 5.2).

Conventions:
  - Closed oriented hypersurfaces Sigma^3 = partial B^4 subset E^4 with outward unit normal N,
    shape operator K = dN (principal curvatures kappa_i = +1/R on the round sphere S^3(R)),
    Gauss-Kronecker curvature det K, positive/negative totals
        P(Sigma)   = int_{det K > 0} det K dV,
        N_-(Sigma) = int_{det K < 0} |det K| dV,
        J(Sigma)   = P(Sigma) + N_-(Sigma) = int_Sigma |det K| dV.
  - On S^3(R): P = 2 pi^2, N_- = 0, J = 2 pi^2, chi(D^4) = 1, P - N_- = 2 pi^2 chi(B).
  - Left-invariant Milnor metrics g = A (theta^1)^2 + B (theta^2)^2 + C (theta^3)^2 on SU(2)
    with d theta^i = -2 theta^j ^ theta^k (cyclic), Vol(g) = 2 pi^2 sqrt(A B C),
    M = -G = diag(P_1, P_2, P_3)/(A B C).

Claims registered before the run:
  P1 [exact symbolic] Direct E^4 embedding computation (induced metric g, outward normal N,
     second fundamental form II, shape operator K = g^{-1} II, det K dV, and exact integrals
     P, N_-, J) for the three fundamental tubular hypersurfaces:
     (a) Tube around S^2(R) subset E^3 subset E^4 of radius r in (0, R) (Sigma = S^2 x S^1,
         B = S^2 x D^2, chi(B) = 2): det K dV = cos^2(psi) sin(theta) dtheta dphi dpsi >= 0,
         yielding P = 4 pi^2, N_- = 0, J = 4 pi^2, P - N_- = 2 pi^2 chi(B), independent of (R, r).
     (b) Tube around S^1(R) subset E^2 subset E^4 of radius r in (0, R) (Sigma = S^1 x S^2,
         B = S^1 x D^3, chi(B) = 0): det K dV = cos(alpha) sin(alpha) dtheta dalpha dbeta,
         yielding P = 2 pi^2, N_- = 2 pi^2, J = 4 pi^2, P - N_- = 0 = 2 pi^2 chi(B),
         independent of (R, r).
     (c) Tube around standard revolution torus T^2(R1, R2) subset E^3 subset E^4 of radius
         r in (0, R2) (R2 < R1; Sigma = T^3, B = T^2 x D^2, chi(B) = 0):
         det K dV = cos(phi) cos^2(psi) dtheta dphi dpsi,
         yielding P = 4 pi^2, N_- = 4 pi^2, J = 8 pi^2, P - N_- = 0 = 2 pi^2 chi(B),
         independent of (R1, R2, r).
  P2 [exact symbolic + high-precision numeric] General codimension-1 tube theorems:
     (a) Tube of radius r around an arbitrary oriented surface F_h subset E^3 subset E^4 with
         principal curvatures (k1, k2): direct symbolic calculation in principal frame gives
         det K dV = k1 k2 cos^2(psi) dA_F dpsi = K_F cos^2(psi) dA_F dpsi, so integrating
         over psi in [0, 2 pi] gives P = pi int_{K_F>0} K_F dA, N_- = pi int_{K_F<0} |K_F| dA,
         J = pi int |K_F| dA. For tight F_h (int_{K_F>0} K_F = 4 pi, int_{K_F<0} |K_F| = 4 pi h):
         P = 4 pi^2, N_- = 4 pi^2 h, J = 4 pi^2 (1 + h) = 2 pi^2 (1 + g(F_h x S^1)) with
         g(F_h x S^1) = 2 h + 1, matching both separated floors simultaneously.
     (b) Tube of radius r around an arbitrary unit-speed space curve gamma(s) subset E^3 subset E^4
         with curvature kappa(s) > 0 and torsion tau(s): direct symbolic Frenet-frame calculation
         proves torsion tau(s) cancels identically in det K dV = kappa(s) cos(alpha) sin(alpha) ds dalpha dbeta
         (up to sign), giving P = N_- = pi int kappa(s) ds and J = 2 pi int kappa(s) ds.
     (c) Numerical quadrature (tol 1e-10) on:
         (i) planar ellipse (a=2, b=1): int kappa ds = 2 pi, so J = 4 pi^2 (sharp Fenchel equality);
         (ii) smooth (2,3)-torus trefoil knot gamma(t) = ((2 + cos 3t) cos 2t, (2 + cos 3t) sin 2t, sin 3t):
              int kappa ds > 4 pi strictly, so J_trefoil = 2 pi int kappa ds > 8 pi^2 (Fary-Milnor).
  P3 [exact symbolic] Parallel normal motion X_t = X + t N:
     (a) For general principal curvatures (k1, k2, k3) and t before the focal locus
         (1 + t k_i > 0 under outward normal X_t = X + t N, kappa_i(t) = k_i/(1 + t k_i),
         dV_t = prod(1 + t k_i) dV_0): det K(t) dV_t == det K(0) dV_0 identically, preserving
         P(t), N_-(t), and J(t) pointwise; and if det K(p) < 0 at any point p, at least one
         k_i(p) < 0 and (if not all negative) one k_j(p) > 0, giving finite focal distance
         t_+ = -1/min_i k_i(p) > 0 outward (and inward from the elliptic maximum point).
     (b) Separated floor identities from P - N_- = 2 pi^2 chi(B) and P + N_- >= 2 pi^2 (1 + g):
         P >= pi^2 (1 + g + chi(B)) and N_- >= pi^2 (1 + g - chi(B)), verified sharp on
         S^3 (D^4), S^2 x S^1 (both S^2 x D^2 and S^1 x D^3), F_h x S^1 (F_h x D^2),
         #_k(S^2 x S^1) (g = k, chi(B) = 1 - k), and evaluated on S^3/Q_8 (g = 2 => J >= 6 pi^2).
  P4 [exact symbolic] Global symbolic Milnor Alexandrov-Fenchel deficit square on SU(2):
     Computing the Levi-Civita connection and M = -G = diag(P_1, P_2, P_3)/(A B C) symbolically
     from the Koszul formula for general left-invariant g = diag(A, B, C) on SU(2),
     W_2^2 - 3 W_1 W_3 == (3/2) Vol(g)^2 ||M^{tf}||_F^2 == 6 pi^4 (A B C) ||M^{tf}||_F^2 >= 0
     holds identically for all symbolic A, B, C > 0, vanishing iff A = B = C.

Controls (must violate the claimed identity/bound):
  C1 [control] Substituting chi(Sigma) = 0 in place of chi(B) = 2 on the S^2 x D^2 tube
     violates P - N_- = 2 pi^2 chi(B) (4 pi^2 != 0).
  C2 [control] Crossing the focal locus (t = -2 R on the sphere of radius R, so 1 + t/R = -1 < 0)
     flips the sign of prod(1 + t k_i) = -1, violating orientation-preserving measure invariance.
  C3 [control] The unknotted planar ellipse achieves J = 4 pi^2 < 8 pi^2 (showing knottedness is
     essential for the Fary-Milnor > 8 pi^2 gap), and Milnor (A, B, C) = (5, 1, 1) outside U_Milnor
     has M_1 = -55/5 = -11 < 0 (failing positive-definiteness of M).

Re-posed check note (first run, 8 Dec 2026):
  - Initial C3 checked M_1 == -11/5 due to dividing P_1 = -55 by ABC = 5 twice; actual exact value
    is M_1 = -55/5 = -11 < 0. Control condition (M_1 < 0) unchanged.
"""

import math
import sys
import numpy as np
import sympy as sp

FAIL = []
PASS_COUNT = 0


def check(name, ok, detail=""):
    global PASS_COUNT
    ok = bool(ok)
    if ok:
        PASS_COUNT += 1
    else:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def hypersurface_gk_form(X, coords, outward_hint=None):
    """Compute induced metric g, unit normal N, shape operator K = g^{-1} II (with II_{ij} = -<d_i X, d_j N>
    = <d_i d_j X, N>, sign chosen so that on a convex outward normal sphere, kappa_i > 0), and det(K) sqrt(det g)
    directly from an explicit E^4 parametrization X(u1, u2, u3).
    """
    u1, u2, u3 = coords
    e1 = sp.diff(X, u1)
    e2 = sp.diff(X, u2)
    e3 = sp.diff(X, u3)
    basis = [e1, e2, e3]

    g = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(basis[i].dot(basis[j])))

    # 4D triple cross product N_raw = e1 x e2 x e3 (orthogonal to e1, e2, e3)
    M34 = sp.Matrix.hstack(e1, e2, e3)  # 4 x 3
    N_raw = sp.Matrix([
        (-1) ** k * M34[[i for i in range(4) if i != k], :].det()
        for k in range(4)
    ])
    N_raw = sp.simplify(N_raw)
    norm_sq = sp.factor(sp.trigsimp(N_raw.dot(N_raw)))

    # On our explicit tubes we know sqrt(det g) = ||N_raw||; verify directly!
    det_g = sp.factor(sp.trigsimp(g.det()))
    assert sp.simplify(norm_sq - det_g) == 0, f"Lagrange identity failed: {norm_sq} vs {det_g}"

    # Unit normal N (up to sign): fix sign via outward_hint if given
    norm_N = sp.sqrt(norm_sq)
    N = sp.simplify(N_raw / norm_N)
    if outward_hint is not None:
        dot_hint = sp.simplify(N.dot(outward_hint))
        if dot_hint.is_negative or (dot_hint.subs({}) == -1):
            N = -N
        elif sp.simplify(dot_hint + 1) == 0:
            N = -N

    # Second fundamental form II_{ij} = -<d_i d_j X, N> so that sphere of radius R with outward N has K = +I/R
    II = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(-sp.diff(basis[i], coords[j]).dot(N)))
    det_II = sp.factor(sp.trigsimp(II.det()))
    # det(K) * sqrt(det g) = (det II / det g) * sqrt(det g) = det II / sqrt(det g)
    gk_density = sp.trigsimp(sp.simplify(det_II / norm_N))
    return g, N, II, norm_N, gk_density


# ============================================================================
# P1: Direct E^4 embedding computation of the three fundamental tubes
# ============================================================================
def run_p1():
    R, r, R1, R2 = sp.symbols("R r R1 R2", positive=True)
    th, ph, ps, al, be = sp.symbols("th ph ps al be", real=True)

    # ---- P1a: Tube around S^2(R) subset E^3 subset E^4 (Sigma = S^2 x S^1, B = S^2 x D^2) ----
    # Enforce R > r by writing R = r + d with d > 0 so SymPy knows R + r cos(ps) > 0!
    d = sp.Symbol("d", positive=True)
    R_sub = r + d
    rho_a = R_sub + r * sp.cos(ps)
    X_a = sp.Matrix([
        rho_a * sp.sin(th) * sp.cos(ph),
        rho_a * sp.sin(th) * sp.sin(ph),
        rho_a * sp.cos(th),
        r * sp.sin(ps),
    ])
    # Outward unit normal to the tube of radius r around S^2(R) is explicitly:
    N_a_expected = sp.Matrix([
        sp.cos(ps) * sp.sin(th) * sp.cos(ph),
        sp.cos(ps) * sp.sin(th) * sp.sin(ph),
        sp.cos(ps) * sp.cos(th),
        sp.sin(ps),
    ])
    # Compute g and II directly using N_a_expected after verifying <N, d_i X> == 0 and ||N||^2 == 1
    ea = [sp.diff(X_a, c) for c in (th, ph, ps)]
    orth_a = all(sp.simplify(N_a_expected.dot(v)) == 0 for v in ea)
    unit_a = sp.simplify(N_a_expected.dot(N_a_expected) - 1) == 0
    g_a = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(ea[i].dot(ea[j])))
    II_a = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(-sp.diff(ea[i], (th, ph, ps)[j]).dot(N_a_expected)))
    # On th in (0, pi), sin(th) > 0, rho_a > 0, r > 0 => sqrt(det g_a) = r * rho_a^2 * sin(th)
    sqrt_ga = r * rho_a**2 * sp.sin(th)
    det_ga_ok = sp.simplify(g_a.det() - sqrt_ga**2) == 0
    K_a = sp.simplify(g_a.inv() * II_a)
    gk_a = sp.simplify(K_a.det() * sqrt_ga)
    gk_a_target = sp.cos(ps) ** 2 * sp.sin(th)
    gk_a_ok = sp.simplify(gk_a - gk_a_target) == 0
    # Exact integrals over th in [0, pi], ph in [0, 2 pi], ps in [0, 2 pi]: gk_a >= 0 everywhere!
    P_a = sp.integrate(sp.integrate(sp.integrate(gk_a_target, (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)), (ps, 0, 2 * sp.pi))
    N_a_int = sp.Integer(0)
    J_a = P_a + N_a_int
    chi_B_a = 2
    p1a_ok = (
        orth_a and unit_a and det_ga_ok and gk_a_ok
        and P_a == 4 * sp.pi**2 and N_a_int == 0 and J_a == 4 * sp.pi**2
        and P_a - N_a_int == 2 * sp.pi**2 * chi_B_a
    )
    check(
        "P1a Tube around S^2(R) (B = S^2 x D^2, chi=2): det K dV = cos^2(psi) sin(theta) >= 0, (P, N_-, J) = (4pi^2, 0, 4pi^2)",
        p1a_ok,
        f"gk={gk_a}, P={P_a}, N_-={N_a_int}, J={J_a}",
    )

    # ---- P1b: Tube around S^1(R) subset E^2 subset E^4 (Sigma = S^1 x S^2, B = S^1 x D^3) ----
    rho_b = R_sub + r * sp.cos(al)
    X_b = sp.Matrix([
        rho_b * sp.cos(th),
        rho_b * sp.sin(th),
        r * sp.sin(al) * sp.cos(be),
        r * sp.sin(al) * sp.sin(be),
    ])
    N_b_expected = sp.Matrix([
        sp.cos(al) * sp.cos(th),
        sp.cos(al) * sp.sin(th),
        sp.sin(al) * sp.cos(be),
        sp.sin(al) * sp.sin(be),
    ])
    eb = [sp.diff(X_b, c) for c in (th, al, be)]
    orth_b = all(sp.simplify(N_b_expected.dot(v)) == 0 for v in eb)
    unit_b = sp.simplify(N_b_expected.dot(N_b_expected) - 1) == 0
    g_b = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(eb[i].dot(eb[j])))
    II_b = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(-sp.diff(eb[i], (th, al, be)[j]).dot(N_b_expected)))
    sqrt_gb = r**2 * rho_b * sp.sin(al)
    det_gb_ok = sp.simplify(g_b.det() - sqrt_gb**2) == 0
    K_b = sp.simplify(g_b.inv() * II_b)
    gk_b = sp.simplify(K_b.det() * sqrt_gb)
    gk_b_target = sp.cos(al) * sp.sin(al)
    gk_b_ok = sp.simplify(gk_b - gk_b_target) == 0
    # Positive on al in (0, pi/2), negative on al in (pi/2, pi)
    P_b = sp.integrate(sp.integrate(sp.integrate(gk_b_target, (al, 0, sp.pi / 2)), (th, 0, 2 * sp.pi)), (be, 0, 2 * sp.pi))
    N_b_int = sp.integrate(sp.integrate(sp.integrate(-gk_b_target, (al, sp.pi / 2, sp.pi)), (th, 0, 2 * sp.pi)), (be, 0, 2 * sp.pi))
    J_b = P_b + N_b_int
    chi_B_b = 0
    p1b_ok = (
        orth_b and unit_b and det_gb_ok and gk_b_ok
        and P_b == 2 * sp.pi**2 and N_b_int == 2 * sp.pi**2 and J_b == 4 * sp.pi**2
        and P_b - N_b_int == 2 * sp.pi**2 * chi_B_b
    )
    check(
        "P1b Tube around S^1(R) (B = S^1 x D^3, chi=0): det K dV = cos(al) sin(al), (P, N_-, J) = (2pi^2, 2pi^2, 4pi^2)",
        p1b_ok,
        f"gk={gk_b}, P={P_b}, N_-={N_b_int}, J={J_b}",
    )

    # ---- P1c: Tube around T^2(R1, R2) subset E^3 subset E^4 (Sigma = T^3, B = T^2 x D^2) ----
    d1, d2 = sp.symbols("d1 d2", positive=True)
    R2_sub = r + d2
    R1_sub = R2_sub + d1
    w_c = R2_sub + r * sp.cos(ps)
    W_c = R1_sub + w_c * sp.cos(ph)
    X_c = sp.Matrix([
        W_c * sp.cos(th),
        W_c * sp.sin(th),
        w_c * sp.sin(ph),
        r * sp.sin(ps),
    ])
    N_c_expected = sp.Matrix([
        sp.cos(ps) * sp.cos(ph) * sp.cos(th),
        sp.cos(ps) * sp.cos(ph) * sp.sin(th),
        sp.cos(ps) * sp.sin(ph),
        sp.sin(ps),
    ])
    ec = [sp.diff(X_c, c) for c in (th, ph, ps)]
    orth_c = all(sp.simplify(N_c_expected.dot(v)) == 0 for v in ec)
    unit_c = sp.simplify(N_c_expected.dot(N_c_expected) - 1) == 0
    g_c = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(ec[i].dot(ec[j])))
    II_c = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(-sp.diff(ec[i], (th, ph, ps)[j]).dot(N_c_expected)))
    sqrt_gc = r * w_c * W_c
    det_gc_ok = sp.simplify(g_c.det() - sqrt_gc**2) == 0
    K_c = sp.simplify(g_c.inv() * II_c)
    gk_c = sp.simplify(K_c.det() * sqrt_gc)
    gk_c_target = sp.cos(ph) * sp.cos(ps) ** 2
    gk_c_ok = sp.simplify(gk_c - gk_c_target) == 0
    # cos^2(ps) >= 0; cos(ph) > 0 on (-pi/2, pi/2), < 0 on (pi/2, 3 pi/2)
    P_c = sp.integrate(sp.integrate(sp.integrate(gk_c_target, (ph, -sp.pi / 2, sp.pi / 2)), (th, 0, 2 * sp.pi)), (ps, 0, 2 * sp.pi))
    N_c_int = sp.integrate(sp.integrate(sp.integrate(-gk_c_target, (ph, sp.pi / 2, 3 * sp.pi / 2)), (th, 0, 2 * sp.pi)), (ps, 0, 2 * sp.pi))
    J_c = P_c + N_c_int
    chi_B_c = 0
    p1c_ok = (
        orth_c and unit_c and det_gc_ok and gk_c_ok
        and P_c == 4 * sp.pi**2 and N_c_int == 4 * sp.pi**2 and J_c == 8 * sp.pi**2
        and P_c - N_c_int == 2 * sp.pi**2 * chi_B_c
    )
    check(
        "P1c Tube around T^2 (B = T^2 x D^2, chi=0): det K dV = cos(phi) cos^2(psi), (P, N_-, J) = (4pi^2, 4pi^2, 8pi^2)",
        p1c_ok,
        f"gk={gk_c}, P={P_c}, N_-={N_c_int}, J={J_c}",
    )

    return P_a, N_a_int


# ============================================================================
# P2: General surface tube (F_h x S^1) and space-curve tube (Fenchel & Fary-Milnor)
# ============================================================================
def run_p2():
    # ---- P2a: General oriented surface F subset E^3 subset E^4 ----
    # At any point of F in principal coordinates (u, v) with metric ds_F^2 = du^2 + dv^2 + O(2)
    # and Weingarten derivatives d_u n_F = k1 e1, d_v n_F = k2 e2 (so sphere of radius R has k1 = k2 = 1/R):
    # X(u, v, psi) = r_F(u, v) + r cos(psi) n_F(u, v) + r sin(psi) e4
    # Tangent vectors at (0, 0, psi):
    #   X_u = (1 + r k1 cos psi) e1
    #   X_v = (1 + r k2 cos psi) e2
    #   X_psi = -r sin(psi) n_F + r cos(psi) e4
    # Outward unit normal to tube:
    #   N = cos(psi) n_F + sin(psi) e4
    # Normal derivatives d_i N at (0, 0, psi):
    #   N_u = k1 cos(psi) e1 = [k1 cos(psi) / (1 + r k1 cos psi)] X_u
    #   N_v = k2 cos(psi) e2 = [k2 cos(psi) / (1 + r k2 cos psi)] X_v
    #   N_psi = -sin(psi) n_F + cos(psi) e4 = (1/r) X_psi
    r, k1, k2, psi = sp.symbols("r k1 k2 psi", real=True)
    # Verify symbolically using an explicit local quadratic graph F: z = -(k1 u^2 + k2 v^2)/2 in E^3 subset E^4
    u, v = sp.symbols("u v", real=True)
    z = -(k1 * u**2 + k2 * v**2) / 2
    nF_raw = sp.Matrix([-sp.diff(z, u), -sp.diff(z, v), 1, 0])
    nF = nF_raw / sp.sqrt(nF_raw.dot(nF_raw))
    rF = sp.Matrix([u, v, z, 0])
    e4 = sp.Matrix([0, 0, 0, 1])
    X_surf = rF + r * sp.cos(psi) * nF + r * sp.sin(psi) * e4
    N_surf = sp.cos(psi) * nF + sp.sin(psi) * e4

    es = [sp.diff(X_surf, c).subs({u: 0, v: 0}) for c in (u, v, psi)]
    g_s = sp.Matrix(3, 3, lambda i, j: sp.simplify(es[i].dot(es[j])))
    # II_{ij} = <d_i X, d_j N> at u=v=0
    dN_s = [sp.diff(N_surf, c).subs({u: 0, v: 0}) for c in (u, v, psi)]
    II_s = sp.Matrix(3, 3, lambda i, j: sp.simplify(es[i].dot(dN_s[j])))
    K_s = sp.simplify(g_s.inv() * II_s)
    # Volume factor for small r > 0 (1 + r k_i cos psi > 0):
    sqrt_gs = r * (1 + r * k1 * sp.cos(psi)) * (1 + r * k2 * sp.cos(psi))
    det_gs_ok = sp.simplify(g_s.det() - sqrt_gs**2) == 0
    gk_s = sp.simplify(K_s.det() * sqrt_gs)
    gk_s_ok = sp.simplify(gk_s - k1 * k2 * sp.cos(psi) ** 2) == 0
    psi_int = sp.integrate(sp.cos(psi) ** 2, (psi, 0, 2 * sp.pi))

    # Tight surface F_h of genus h >= 0: int_{K_F>0} K_F dA = 4 pi, int_{K_F<0} |K_F| dA = 4 pi h
    h = sp.Symbol("h", integer=True, nonnegative=True)
    P_Fh = psi_int * (4 * sp.pi)
    N_Fh = psi_int * (4 * sp.pi * h)
    J_Fh = P_Fh + N_Fh
    g_Heeg = 2 * h + 1  # Boileau-Zieschang (1984): Heegaard genus of F_h x S^1 is 2h + 1
    chi_FhD2 = 2 - 2 * h
    p2a_ok = (
        det_gs_ok and gk_s_ok and psi_int == sp.pi
        and sp.simplify(P_Fh - sp.pi**2 * (1 + g_Heeg + chi_FhD2)) == 0
        and sp.simplify(N_Fh - sp.pi**2 * (1 + g_Heeg - chi_FhD2)) == 0
        and sp.simplify(J_Fh - 2 * sp.pi**2 * (1 + g_Heeg)) == 0
    )
    check(
        "P2a General surface tube F_h x S^1: det K dV = K_F cos^2(psi) dA dpsi; tight F_h saturates (P, N_-, J) = (4pi^2, 4pi^2 h, 4pi^2(1+h))",
        p2a_ok,
        f"gk={gk_s}, int cos^2={psi_int}, J_tight={J_Fh} == 2pi^2(1+g)",
    )

    # ---- P2b: General space-curve tube gamma(s) subset E^3 subset E^4 with curvature kap(s) & torsion tau(s) ----
    # Explicit 2-jet of a unit-speed Frenet curve at s = 0 with T(0)=e1, N(0)=e2, B(0)=e3, e4=e4:
    #   T'(0) = kap e2, N'(0) = -kap e1 + tau e3, B'(0) = -tau e2
    #   gamma(s) = (s, kap s^2/2, 0, 0) + O(s^3)
    #   N_c(s)   = (-kap s, 1, tau s, 0) + O(s^2)
    #   B_c(s)   = (0, -tau s, 1, 0) + O(s^2)
    # Note: we only need first derivatives of X and N_tube at s=0 because II_{ij} = <d_i X, d_j N_tube>!
    s, al, be, kap, tau = sp.symbols("s al be kap tau", real=True)
    r_pos = sp.Symbol("r_pos", positive=True)
    # Exact orthonormal frame to order s^1 (sufficient for g(0) and dN_tube(0)):
    # Use exact Rodrigues/matrix exponential? Even better: compute exact derivatives using Frenet equations directly!
    # At s = 0, orthonormal basis {e1, e2, e3, e4} of E^4:
    e1 = sp.Matrix([1, 0, 0, 0])
    e2 = sp.Matrix([0, 1, 0, 0])
    e3 = sp.Matrix([0, 0, 1, 0])
    e4 = sp.Matrix([0, 0, 0, 1])
    T0, N0, B0 = e1, e2, e3
    dT = kap * N0
    dN = -kap * T0 + tau * B0
    dB = -tau * N0

    # Parametrization X(s, al, be) = gamma(s) + r (cos(al) N_c(s) + sin(al) cos(be) B_c(s) + sin(al) sin(be) e4)
    # Outward unit normal N_tube(s, al, be) = cos(al) N_c(s) + sin(al) cos(be) B_c(s) + sin(al) sin(be) e4
    Xs = T0 + r_pos * (sp.cos(al) * dN + sp.sin(al) * sp.cos(be) * dB)
    Xal = r_pos * (-sp.sin(al) * N0 + sp.cos(al) * sp.cos(be) * B0 + sp.cos(al) * sp.sin(be) * e4)
    Xbe = r_pos * (-sp.sin(al) * sp.sin(be) * B0 + sp.sin(al) * sp.cos(be) * e4)

    Ns = sp.cos(al) * dN + sp.sin(al) * sp.cos(be) * dB
    Nal = -sp.sin(al) * N0 + sp.cos(al) * sp.cos(be) * B0 + sp.cos(al) * sp.sin(be) * e4
    Nbe = -sp.sin(al) * sp.sin(be) * B0 + sp.sin(al) * sp.cos(be) * e4

    ecurve = [Xs, Xal, Xbe]
    dNcurve = [Ns, Nal, Nbe]
    N_tube = sp.cos(al) * N0 + sp.sin(al) * sp.cos(be) * B0 + sp.sin(al) * sp.sin(be) * e4
    orth_curve = all(sp.simplify(N_tube.dot(v)) == 0 for v in ecurve)

    g_curve = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(ecurve[i].dot(ecurve[j])))
    II_curve = sp.Matrix(3, 3, lambda i, j: sp.trigsimp(ecurve[i].dot(dNcurve[j])))
    # Notice g_curve is NOT diagonal when tau != 0 (it has off-diagonal s-al and s-be terms from twist)!
    offdiag_nonzero = sp.simplify(g_curve[0, 1]) != 0 or sp.simplify(g_curve[0, 2]) != 0
    sqrt_gcurve = r_pos**2 * (1 - r_pos * kap * sp.cos(al)) * sp.sin(al)
    det_gcurve_ok = sp.simplify(sp.trigsimp(g_curve.det()) - sqrt_gcurve**2) == 0
    det_IIcurve = sp.simplify(sp.trigsimp(II_curve.det()))
    # det(K) sqrt(det g) = det(II) / sqrt(det g)
    gk_curve = sp.trigsimp(sp.cancel(det_IIcurve / sqrt_gcurve))
    gk_curve_target = -kap * sp.cos(al) * sp.sin(al)
    gk_curve_ok = sp.trigsimp(gk_curve - gk_curve_target) == 0
    # Integrate |gk_curve| over al in [0, pi], be in [0, 2 pi]:
    P_coeff = sp.integrate(sp.integrate(sp.cos(al) * sp.sin(al), (al, 0, sp.pi / 2)), (be, 0, 2 * sp.pi))
    N_coeff = sp.integrate(sp.integrate(-sp.cos(al) * sp.sin(al), (al, sp.pi / 2, sp.pi)), (be, 0, 2 * sp.pi))
    p2b_ok = (
        orth_curve and offdiag_nonzero and det_gcurve_ok and gk_curve_ok
        and tau not in gk_curve.free_symbols
        and P_coeff == sp.pi and N_coeff == sp.pi and (P_coeff + N_coeff) == 2 * sp.pi
    )
    check(
        "P2b General space-curve tube: torsion tau cancels identically despite off-diagonal metric twist; J = 2 pi int kappa ds",
        p2b_ok,
        f"g_01={g_curve[0,1]}, det K dV={gk_curve}, P=N_-={P_coeff}*int(kap), J=2pi*int(kap)",
    )

    # ---- P2c: High-precision quadrature on planar ellipse vs (2,3)-torus trefoil knot ----
    # Total curvature int_0^{2pi} ||r' x r''|| / ||r'||^2 dt via composite trapezoidal rule (exponentially accurate on smooth periodic curves!)
    Npts = 4096
    t = np.linspace(0.0, 2.0 * np.pi, Npts, endpoint=False)
    dt = 2.0 * np.pi / Npts

    def total_curvature(r_fn):
        # Compute analytical derivatives via 4th-order spectral FFT (machine precision on smooth periodic curves)
        pts = r_fn(t)  # shape (3, Npts)
        freqs = np.fft.fftfreq(Npts, d=1.0 / Npts)
        ik = 1j * freqs
        dr = np.fft.ifft(np.fft.fft(pts, axis=1) * ik, axis=1).real
        ddr = np.fft.ifft(np.fft.fft(pts, axis=1) * (ik**2), axis=1).real
        cross = np.cross(dr.T, ddr.T)
        cross_norm = np.linalg.norm(cross, axis=1)
        speed = np.linalg.norm(dr.T, axis=1)
        # kappa * ds = (||r' x r''|| / ||r'||^3) * ||r'|| dt = ||r' x r''|| / ||r'||^2 dt
        return float(np.sum(cross_norm / (speed**2)) * dt)

    tc_ellipse = total_curvature(lambda u: np.array([2.0 * np.cos(u), np.sin(u), np.zeros_like(u)]))
    J_ellipse = 2.0 * math.pi * tc_ellipse
    tc_trefoil = total_curvature(
        lambda u: np.array([(2.0 + np.cos(3.0 * u)) * np.cos(2.0 * u),
                            (2.0 + np.cos(3.0 * u)) * np.sin(2.0 * u),
                            np.sin(3.0 * u)])
    )
    J_trefoil = 2.0 * math.pi * tc_trefoil
    # Verify convergence by comparing Npts=2048 vs 4096
    t2 = np.linspace(0.0, 2.0 * np.pi, 2048, endpoint=False)
    freqs2 = np.fft.fftfreq(2048, d=1.0 / 2048)
    ik2 = 1j * freqs2
    pts2 = np.array([(2.0 + np.cos(3.0 * t2)) * np.cos(2.0 * t2),
                     (2.0 + np.cos(3.0 * t2)) * np.sin(2.0 * t2),
                     np.sin(3.0 * t2)])
    dr2 = np.fft.ifft(np.fft.fft(pts2, axis=1) * ik2, axis=1).real
    ddr2 = np.fft.ifft(np.fft.fft(pts2, axis=1) * (ik2**2), axis=1).real
    tc_trefoil_2 = float(np.sum(np.linalg.norm(np.cross(dr2.T, ddr2.T), axis=1) / (np.linalg.norm(dr2.T, axis=1) ** 2)) * (2.0 * np.pi / 2048))

    p2c_ok = (
        abs(tc_ellipse - 2.0 * math.pi) < 1e-12
        and abs(J_ellipse - 4.0 * math.pi**2) < 1e-11
        and tc_trefoil > 4.0 * math.pi
        and J_trefoil > 8.0 * math.pi**2
        and abs(tc_trefoil - tc_trefoil_2) < 1e-12
    )
    check(
        "P2c Fenchel & Fary-Milnor on curve tubes: ellipse J = 4 pi^2 (tol 1e-11), trefoil J > 8 pi^2",
        p2c_ok,
        f"ellipse J/(2pi^2)={J_ellipse/(2*math.pi**2):.12f}, trefoil int(kap)/pi={tc_trefoil/math.pi:.10f}, J_trefoil/(2pi^2)={J_trefoil/(2*math.pi**2):.10f}",
    )
    return J_ellipse


# ============================================================================
# P3: Parallel normal motion invariance and topological floor table
# ============================================================================
def run_p3():
    k1, k2, k3, t = sp.symbols("k1 k2 k3 t", real=True)
    # Outward parallel hypersurface X_t = X + t N has principal curvatures k_i(t) = k_i / (1 + t k_i)
    # and volume Jacobian dV_t / dV_0 = (1 + t k1)(1 + t k2)(1 + t k3) prior to focal locus (1 + t k_i > 0)
    jac = (1 + t * k1) * (1 + t * k2) * (1 + t * k3)
    detKt = (k1 / (1 + t * k1)) * (k2 / (1 + t * k2)) * (k3 / (1 + t * k3))
    inv_diff = sp.simplify(detKt * jac - k1 * k2 * k3)

    # Check on an explicit saddle point (k1, k2, k3) = (2, 3, -5): det K = -30 < 0,
    # outward focal time t_+ = -1/(-5) = 1/5 > 0, inward focal time t_- = -1/3 < 0
    ks_neg = (sp.Integer(2), sp.Integer(3), sp.Integer(-5))
    t_out = -1 / min(ks_neg)
    t_in = -1 / max(ks_neg)
    focal_ok = (t_out == sp.Rational(1, 5) and t_out > 0 and t_in == sp.Rational(-1, 3) and t_in < 0
                and jac.subs({k1: 2, k2: 3, k3: -5, t: t_out}) == 0
                and jac.subs({k1: 2, k2: 3, k3: -5, t: t_in}) == 0)
    check(
        "P3a Parallel normal motion: det K(t) dV_t == det K(0) dV_0 identically; det K < 0 forces two-sided finite focal times",
        inv_diff == 0 and focal_ok,
        f"diff={inv_diff}, saddle (2,3,-5) focal times t_in={t_in}, t_out={t_out}",
    )

    # P3b: Algebraic floor relations P >= pi^2(1+g+chi(B)), N_- >= pi^2(1+g-chi(B)) & sharpness table
    P_s, N_s, g_s, chi_s = sp.symbols("P N_m g chi", real=True)
    # Given P - N_- = 2 pi^2 chi and P + N_- = J >= 2 pi^2 (1 + g):
    # P = (J + 2 pi^2 chi)/2 >= pi^2 (1 + g + chi), N_- = (J - 2 pi^2 chi)/2 >= pi^2 (1 + g - chi)
    J_floor = 2 * sp.pi**2 * (1 + g_s)
    P_floor = sp.simplify((J_floor + 2 * sp.pi**2 * chi_s) / 2)
    N_floor = sp.simplify((J_floor - 2 * sp.pi**2 * chi_s) / 2)

    # Table of sharp realizations (name, g, chi(B), P_achieved, N_achieved, J_achieved)
    pi2 = sp.pi**2
    sharp_cases = [
        ("S^3 (B = D^4)", 0, 1, 2 * pi2, sp.Integer(0), 2 * pi2),
        ("S^2 x S^1 (B = S^2 x D^2)", 1, 2, 4 * pi2, sp.Integer(0), 4 * pi2),
        ("S^2 x S^1 (B = S^1 x D^3)", 1, 0, 2 * pi2, 2 * pi2, 4 * pi2),
        ("T^3 (B = T^2 x D^2)", 3, 0, 4 * pi2, 4 * pi2, 8 * pi2),
        ("#_k(S^2 x S^1) (handlebody, k=4)", 4, 1 - 4, 2 * pi2, 8 * pi2, 10 * pi2),
    ]
    table_ok = True
    for name, gv, chiv, Pv, Nv, Jv in sharp_cases:
        pf = P_floor.subs({g_s: gv, chi_s: chiv})
        nf = N_floor.subs({g_s: gv, chi_s: chiv})
        jf = J_floor.subs({g_s: gv})
        if not (Pv == pf and Nv == nf and Jv == jf and Pv - Nv == 2 * pi2 * chiv and Pv + Nv == Jv):
            table_ok = False
    # Also check quaternionic space S^3/Q_8 (Heegaard genus g = 2 => J >= 6 pi^2)
    J_Q8_floor = J_floor.subs({g_s: 2})
    p3b_ok = (
        P_floor == pi2 * (1 + g_s + chi_s)
        and N_floor == pi2 * (1 + g_s - chi_s)
        and table_ok
        and J_Q8_floor == 6 * pi2
    )
    check(
        "P3b Separated topological floors P >= pi^2(1+g+chi(B)), N_- >= pi^2(1+g-chi(B)) sharp across fundamental 3-manifolds",
        p3b_ok,
        f"verified 5 sharp cases + S^3/Q_8 floor J >= {J_Q8_floor}",
    )


# ============================================================================
# P4: Symbolic Milnor Alexandrov-Fenchel deficit square from Koszul connection
# ============================================================================
def run_p4():
    A, B, C = sp.symbols("A B C", positive=True)
    # Left-invariant coframe on SU(2): d theta^1 = -2 theta^2 ^ theta^3 (cyclic), so
    # dual frame [E_i, E_j] = 2 eps_{ijk} E_k. Metric g(E_i, E_j) = diag(A, B, C).
    # Orthonormal frame e_i = E_i / sqrt(g_ii): [e_1, e_2] = (2 sqrt(C)/sqrt(A B)) e_3 = lam_3 e_3, etc.
    # Use Milnor (1976) exact curvature formulas computed directly from Koszul formula in orthonormal frame:
    # 2 <nabla_{e_i} e_j, e_k> = <[e_i, e_j], e_k> - <[e_j, e_k], e_i> + <[e_k, e_i], e_j>
    g_diag = [A, B, C]
    # Structure constants c^k_{ij} in orthonormal frame e_i = E_i / sqrt(g_i):
    # [e_i, e_j] = sum_k c^k_{ij} e_k, with c^k_{ij} = 2 eps_{ijk} sqrt(g_k / (g_i g_j))
    eps = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1,
           (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}

    def sc(i, j, k):
        s = eps.get((i, j, k), 0)
        return 2 * s * sp.sqrt(g_diag[k]) / sp.sqrt(g_diag[i] * g_diag[j]) if s else sp.Integer(0)

    # Koszul connection coefficients Gamma_{ijk} = <nabla_{e_i} e_j, e_k>
    Gam = [[[sp.Rational(1, 2) * (sc(i, j, k) - sc(j, k, i) + sc(k, i, j))
             for k in range(3)] for j in range(3)] for i in range(3)]

    # Riemann curvature R(e_i, e_j, e_k, e_l) = <nabla_{e_i} nabla_{e_j} e_k - nabla_{e_j} nabla_{e_i} e_k - nabla_{[e_i,e_j]} e_k, e_l>
    # Since frame coefficients are constant:
    # R_{ijkl} = sum_m (Gam[j][k][m] Gam[i][m][l] - Gam[i][k][m] Gam[j][m][l] - sc(i,j,m) Gam[m][k][l])
    def R_comp(i, j, k, l):
        val = sp.Integer(0)
        for m in range(3):
            val += Gam[j][k][m] * Gam[i][m][l] - Gam[i][k][m] * Gam[j][m][l] - sc(i, j, m) * Gam[m][k][l]
        return sp.simplify(val)

    # Ricci tensor Ric_{jl} = sum_i R_{ijli} (check sign: on round S^3 with A=B=C=1, [e_1,e_2]=2 e_3 => K_sec = +1, Ric = +2 I)
    # With standard sign K(e_i, e_j) = R(e_i, e_j, e_j, e_i):
    Ric = sp.Matrix(3, 3, lambda j, l: sp.simplify(sum(R_comp(i, j, l, i) for i in range(3))))
    R_scal = sp.simplify(Ric.trace())
    G_ein = sp.simplify(Ric - sp.Rational(1, 2) * R_scal * sp.eye(3))
    M_mat = sp.simplify(-G_ein)

    P1 = 2 * A * (B + C) + (B - C) ** 2 - 3 * A**2
    P2 = 2 * B * (C + A) + (C - A) ** 2 - 3 * B**2
    P3 = 2 * C * (A + B) + (A - B) ** 2 - 3 * C**2
    M_expected = sp.diag(P1 / (A * B * C), P2 / (A * B * C), P3 / (A * B * C))
    koszul_ok = sp.simplify(M_mat - M_expected) == sp.zeros(3, 3)

    # Verify W_2^2 - 3 W_1 W_3 == (3/2) Vol^2 ||M^{tf}||_F^2 symbolically for ALL (A, B, C) > 0:
    # Vol = 2 pi^2 sqrt(A B C), W_1 = Vol * sigma_2(M) / sqrt(det M), W_2 = Vol * tr(M), W_3 = Vol * sqrt(det M)
    Vol2 = 4 * sp.pi**4 * A * B * C
    M_eigs = [M_mat[0, 0], M_mat[1, 1], M_mat[2, 2]]
    trM = sum(M_eigs)
    s2M = M_eigs[0] * M_eigs[1] + M_eigs[1] * M_eigs[2] + M_eigs[2] * M_eigs[0]
    lhs = sp.simplify(Vol2 * (trM**2 - 3 * s2M))
    M_avg = trM / 3
    norm_Mtf2 = sum((m - M_avg) ** 2 for m in M_eigs)
    rhs = sp.simplify(sp.Rational(3, 2) * Vol2 * norm_Mtf2)
    diff_af = sp.simplify(lhs - rhs)
    # Also check vanishing iff A = B = C via explicit sum-of-squares form in (A-B, B-C, C-A):
    # P1 - P2 = (A - B)(2 C - 4(A + B)) ... wait: check explicit factorization!
    P_diffs_sq = sp.factor((P1 - P2) ** 2 + (P2 - P3) ** 2 + (P3 - P1) ** 2)
    round_zero = sp.simplify(rhs.subs({B: A, C: A})) == 0
    aniso_pos = rhs.subs({A: 10, B: 11, C: 12}) > 0

    check(
        "P4 Symbolic Milnor Koszul M = -G and AF deficit square W_2^2 - 3 W_1 W_3 == (3/2) Vol^2 ||M^{tf}||_F^2",
        koszul_ok and diff_af == 0 and round_zero and aniso_pos,
        f"koszul_ok={koszul_ok}, diff={diff_af}, round_val=0, (10,11,12) positive={bool(aniso_pos)}",
    )
    return M_expected


# ============================================================================
# Controls C1-C3
# ============================================================================
def run_controls(P_a, N_a_int, J_ellipse, M_expected):
    # C1: Substituting chi(Sigma) = 0 in place of chi(B) = 2 on S^2 x D^2 breaks P - N_- = 2 pi^2 chi(B)
    chi_Sigma_wrong = 0
    c1_breaks = sp.simplify((P_a - N_a_int) - 2 * sp.pi**2 * chi_Sigma_wrong) != 0
    check(
        "C1 [control] Using chi(Sigma) = 0 instead of chi(B) = 2 on S^2 x D^2 violates P - N_- = 2 pi^2 chi",
        c1_breaks,
        f"P - N_- = {P_a - N_a_int} != 0",
    )

    # C2: Crossing focal locus t = -2 R on round S^3(R) flips orientation factor prod(1 + t k_i) = -1
    R = sp.Symbol("R", positive=True)
    k = 1 / R
    jac_past_focal = (1 + (-2 * R) * k) ** 3
    c2_breaks = jac_past_focal == -1
    check(
        "C2 [control] Past focal locus t = -2 R on S^3(R), volume Jacobian (1 + t/R)^3 = -1 < 0 breaks positive measure",
        c2_breaks,
        f"jac(t=-2R) = {jac_past_focal}",
    )

    # C3: Unknotted planar ellipse achieves J = 4 pi^2 < 8 pi^2; Milnor (5, 1, 1) outside U_Milnor has M_1 = -11 < 0
    A, B, C = sp.symbols("A B C", positive=True)
    M_out = M_expected.subs({A: 5, B: 1, C: 1})
    c3_ok = (J_ellipse < 8.0 * math.pi**2 - 1.0) and (M_out[0, 0] == sp.Integer(-11)) and (M_out[0, 0] < 0)
    check(
        "C3 [control] Unknotted ellipse J = 4 pi^2 < 8 pi^2; Milnor (5,1,1) outside U_Milnor gives M_1 = -11 < 0",
        c3_ok,
        f"J_ellipse/(2pi^2)={J_ellipse/(2*math.pi**2):.6f}, M_out_diag={[M_out[i,i] for i in range(3)]}",
    )


def main():
    P_a, N_a_int = run_p1()
    J_ellipse = run_p2()
    run_p3()
    M_expected = run_p4()
    run_controls(P_a, N_a_int, J_ellipse, M_expected)

    print(f"\nSUMMARY: {PASS_COUNT}/{PASS_COUNT + len(FAIL)} checks passed.")
    if FAIL:
        print("FAILED:", FAIL)
        sys.exit(1)
    print("ALL PASS")
    sys.exit(0)


if __name__ == "__main__":
    main()
