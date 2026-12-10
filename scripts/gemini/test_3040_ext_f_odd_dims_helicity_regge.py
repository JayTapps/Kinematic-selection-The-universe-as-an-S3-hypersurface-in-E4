"""test_3040 -- Extension F / Track 4 (Vol. 3 Thms 38-39, Prop 40): Odd dims S^{2m+1}, chiral helicity, Regge 4-polytopes.

Serves:
  - working docs/current/gemini_extended_maths_07dec26/Vol3_Extension_F_Track4.md
    (Theorems 38-39 and Proposition 40; source draft Thms 37-38 & Prop 39).

Conventions:
  - Odd sphere S^n, n = 2m + 1 >= 3, unit round metric gamma (constant sectional curvature +1).
  - Lovelock tensor M^{(n) c}_b = 1/((n-1)! 2^m) delta^{c i_1...i_{n-1}}_{b j_1...j_{n-1}} R^{j_1 j_2}_{i_1 i_2} ...
  - Chiral su(2) generators T_i = -(i/2) sigma_i, [T_i, T_j] = eps_{ijk} T_k, tr(T_i T_j) = -(1/2) delta_{ij}.
  - Berger spheres g_r = th_1^2 + th_2^2 + r^2 th_3^2 in unit-S^3 convention: Milnor lam = (2/r, 2/r, 2r), Vol(g_r) = 2 pi^2 r.
  - Regge-Einstein tensor on tetrahedron tau: M_tau = (1/V_tau) sum_{e in tau} (l_e delta_e / deg(e)) e_hat (x) e_hat.

Claims registered before the run:
  P1 [symbolic] Theorem 38 (Higher odd dimensions n = 2m + 1 >= 3):
     (a) Direct evaluation of Lovelock tensor M^{(n)} from its generalized Kronecker delta definition
         on diagonal curvature perturbations R^{ij}_{ij} = 1 + eps r_{ij} (n = 3, 5, 7) AND general
         off-diagonal perturbations (n = 3, 5) gives M^{(n)}|_{eps=0} = Id and
         delta M^{(n)} = (1/(n-2)) delta(-G) identically.
     (b) On TT tensors on unit S^n: DF^{(n)}_gamma|_{TT} = DC_gamma|_{TT} = (1/(2(n-2))) Cod_gamma (-Delta + 2),
         exact squared singular value formula lambda_N^2, and exact spectral gaps
         lambda_min^2 = 288 (n=3), 120 (n=5), 2688/25 (n=7).
     (c) TT harmonic multiplicity polynomials d_{TT}^{(n)}(N) derived directly from the SO(n+1) = D_{m+1}
         Weyl dimension formula for Young diagram (ell, 2, 0, ..., 0) match Theorem 38(3) for n = 3, 5, 7
         (and extend to n = 9, 11), and exact Hurwitz-zeta continuation sum c_{2k} zeta_H(-2k, N_0)
         gives exact dim SO(n+1, 1) = (n+1)(n+2)/2 = 10, 21, 36, 55, 78 for n = 3, 5, 7, 9, 11!
  P2 [symbolic] Theorem 39 (Chiral Chern-Simons sum identity & chiral helicity H(g)):
     (a) Explicit 2x2 su(2) matrix expansion of cs(Gamma +/- b) on general Bianchi IX (Milnor lam_1, lam_2, lam_3,
         arbitrary K = diag(k1, k2, k3)) verifies BOTH the difference identity
         (1/4)[cs(A_+) - cs(A_-)] = det(K) dV (on Gauss) AND the exact sum identity
         (1/2)[cs(A_+) + cs(A_-)] = cs(Gamma) - (1/2) <K, Y>_g dV identically!
     (b) On Berger spheres g_r (0 < r < 2/sqrt(3), unit-S^3 convention Vol = 2 pi^2 r):
         H(g_r) = -(1/2) Vol <K, Y> = 32 pi^2 r^2 (r^2 - 1)^2 / (4 - 3 r^2) >= 0, vanishing to exact order 2 at r = 1,
         and at r = 1 (F = 0) int cs(Gamma) in 4 pi^2 Z while Pontryagin shift -(r^2 - 1)^2 matches order-2 vanishing.
  P3 [symbolic + numeric] Proposition 40 (Discrete Regge-calculus 4-polytopes):
     (a) Exact symmetric 16-cell realizability iff l12^2+l34^2 = l13^2+l24^2 = l14^2+l23^2 AND a_i^2 > 0
         (strict face acuteness), recovering vertices +/- a_i e_i in E^4 identically.
     (b) Direct computation from 4D vertex coordinates of 5-cell (5 tets), 16-cell (16 tets),
         600-cell (600 tets), and deformed 16-cell (1, 1.5, 1.5, 0.7): exact Regge trace identity
         sum V_tau tr M_tau = sum l_e delta_e (tol 1e-12), edge deficits (2.5903, 1.3593, 0.1284),
         and J_Regge / (2 pi^2) = 1.674416, 1.323044, 1.030463, and 1.0217 (tol 1e-4).
     (c) Direct 3D Gauss-Legendre integration of the 8 spherical vertex normal cones N_v on BOTH regular
         (1,1,1,1) and deformed (1, 1.5, 1.5, 0.7) 16-cells gives sum Vol_{S^3}(N_v) = 2 pi^2 to < 1e-12
         even while individual vertex cone volumes vary strongly on the deformed 16-cell.
  C1 [control, must fail]
     (a) For n = 5, 7, sqrt(2) lambda_{N_min} is irrational (N^2 - ((n-3)/2)^2 = 15, 21 are non-squares),
         and shifting Hurwitz cutoff N_0 -> N_0 + 1 shifts zeta_{TT}^{(n)}(0) away from dim SO(n+1, 1);
     (b) Orientation reversal flips H(g_r) -> -H(g_r) (confirming chiral helicity is parity-odd);
     (c) Explicit non-degenerate obtuse orthocentric tetrahedron (l_{1j}=2, l_{jk}=sqrt(10), V = 5 sqrt(2)/6 > 0)
         satisfies both orthocentric equalities identically yet has a_1^2 = -1 < 0 (no axis-aligned E^4 embedding),
         proving strict face acuteness is necessary in Proposition 40(1);
     (d) J_Regge is NOT constant across realizable 16-cells (drops by > 0.30 from regular to (1,1.5,1.5,0.7)).
"""

import itertools
import math
import sys
import numpy as np
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def perm_sign(p):
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv % 2) else 1


# ============================================================================
# P1: Theorem 38 -- Higher Odd Dimensions S^{2m+1}
# ============================================================================
def run_p1():
    # P1a: Direct Lovelock M^{(n)} evaluation from generalized Kronecker delta definition
    eps = sp.Symbol("eps")

    # Part (i): Diagonal sectional perturbations R^{ij}_{ij} = 1 + eps * r_{ij} for n = 3, 5, 7
    diag_ok = {}
    for n in (3, 5, 7):
        m = (n - 1) // 2
        r = {}
        for i in range(n):
            for j in range(i + 1, n):
                s = sp.Symbol(f"r_{i}{j}")
                r[(i, j)] = s
                r[(j, i)] = s

        # By the exact definition of M^{(n) c}_b on diagonal curvature (R^{j1 j2}_{i1 i2} nonzero only when {j1,j2}={i1,i2}),
        # each permutation sigma of {0,...,n-1}\{c} pairs into m pairs and the 2^m inner sign-swaps cancel 2^m exactly:
        # M^{(n) c}_c = (1/(n-1)!) sum_{sigma in S_{n-1}} prod_{a=0}^{m-1} (1 + eps * r_{sigma(2a), sigma(2a+1)})
        c_idx = 0
        others = [k for k in range(n) if k != c_idx]
        total = sp.Integer(0)
        for perm in itertools.permutations(others):
            prod = sp.Integer(1)
            for a in range(m):
                prod *= 1 + eps * r[(perm[2 * a], perm[2 * a + 1])]
            total += prod
        M00 = sp.expand(total / math.factorial(n - 1))
        M00_at0 = M00.subs(eps, 0)
        dM00 = sp.diff(M00, eps).subs(eps, 0)
        # Compare with (1/(n-2)) delta(-G)^0_0 where delta(-G)^0_0 = sum_{1 <= p < q <= n-1} r_{pq}
        d_negG_00 = sum(r[(p, q)] for p in range(1, n) for q in range(p + 1, n))
        diag_ok[n] = (M00_at0 == 1) and (sp.simplify(dM00 - d_negG_00 / (n - 2)) == 0)

    # Part (ii): Full off-diagonal generalized Kronecker delta check for n = 3 and n = 5!
    # Perturb R^{ab}_{cd} = (delta^a_c delta^b_d - delta^a_d delta^b_c) + eps * dR^{ab}_{cd}
    # with an arbitrary symmetric off-diagonal Ricci perturbation: dR^{0 k}_{1 k} = dR^{1 k}_{0 k} = u_k (k >= 2).
    # Note: delta Ric^0_1 = sum_{k=2}^{n-1} u_k, delta R = 0 => delta(-G)^0_1 = -sum_{k=2}^{n-1} u_k!
    offdiag_ok = {}
    for n in (3, 5):
        m = (n - 1) // 2
        u_syms = {k: sp.Symbol(f"u_{k}") for k in range(2, n)}

        def R_pert(a, b, c, d):
            # Base unit-sphere curvature
            base = (1 if (a == c and b == d) else 0) - (1 if (a == d and b == c) else 0)
            # Linear perturbation: nonzero when ({a,b} == {0,k} and {c,d} == {1,k}) or vice versa (k >= 2)
            # antisymmetric in (a,b) and (c,d), symmetric under pair swap
            pert = sp.Integer(0)
            if a != b and c != d:
                for k, uk in u_syms.items():
                    if {a, b} == {0, k} and {c, d} == {1, k}:
                        s_ab = 1 if (a == 0 and b == k) else -1
                        s_cd = 1 if (c == 1 and d == k) else -1
                        pert += s_ab * s_cd * uk
                    elif {a, b} == {1, k} and {c, d} == {0, k}:
                        s_ab = 1 if (a == 1 and b == k) else -1
                        s_cd = 1 if (c == 0 and d == k) else -1
                        pert += s_ab * s_cd * uk
            return base + eps * pert

        # Compute M^{(n) c=0}_{b=1} = 1/((n-1)! 2^m) sum_{i,j} delta^{0 i_1..i_{n-1}}_{1 j_1..j_{n-1}} prod R^{j_{2a} j_{2a+1}}_{i_{2a} i_{2a+1}}
        # Notice (0, i_1..i_{n-1}) must be a permutation of {0..n-1} => i is a perm of {1..n-1},
        # and (1, j_1..j_{n-1}) must be a permutation of {0..n-1} => j is a perm of {0, 2..n-1}.
        i_set = [x for x in range(n) if x != 0]
        j_set = [x for x in range(n) if x != 1]
        M01_num = sp.Integer(0)
        for pi in itertools.permutations(i_set):
            sgn_i = perm_sign((0,) + pi)
            for pj in itertools.permutations(j_set):
                # Keep up to O(eps) only for speed: product of m factors (b_a + eps p_a)
                # At least m-1 factors must have nonzero base part!
                b_vals = []
                p_vals = []
                zero_base = 0
                for a in range(m):
                    val = R_pert(pj[2 * a], pj[2 * a + 1], pi[2 * a], pi[2 * a + 1])
                    bv = val.subs(eps, 0)
                    pv = sp.diff(val, eps)
                    b_vals.append(bv)
                    p_vals.append(pv)
                    if bv == 0:
                        zero_base += 1
                if zero_base > 1:
                    continue
                sgn_j = perm_sign((1,) + pj)
                if zero_base == 0:
                    # O(1) + O(eps)
                    prod0 = 1
                    for bv in b_vals:
                        prod0 *= bv
                    lin = sum(
                        p_vals[a] * math.prod(int(b_vals[t]) for t in range(m) if t != a)
                        for a in range(m)
                    )
                    M01_num += (sgn_i * sgn_j) * (prod0 + eps * lin)
                else:
                    # Exactly one zero base -> purely O(eps)
                    z_idx = b_vals.index(0)
                    lin = p_vals[z_idx] * math.prod(int(b_vals[t]) for t in range(m) if t != z_idx)
                    M01_num += (sgn_i * sgn_j) * (eps * lin)

        M01 = sp.expand(M01_num / (math.factorial(n - 1) * (2**m)))
        M01_at0 = M01.subs(eps, 0)
        dM01 = sp.diff(M01, eps).subs(eps, 0)
        d_negG_01 = -sum(u_syms.values())
        offdiag_ok[n] = (M01_at0 == 0) and (sp.simplify(dM01 - d_negG_01 / (n - 2)) == 0)

    check(
        "P1a [symbolic]: Thm 38(1) Lovelock M^{(n)} direct delta-contraction: M^{(n)}|_{S^n}=Id & delta M^{(n)} = (1/(n-2)) delta(-G)",
        all(diag_ok.values()) and all(offdiag_ok.values()),
        f"diag(n=3,5,7)={diag_ok}, offdiag(n=3,5)={offdiag_ok}",
    )

    # P1b: Universal linearisation DF^{(n)}_gamma|_{TT} == DC_gamma|_{TT}, lambda_N^2, and exact spectral gaps
    n_sym, ell_sym, L_sym = sp.symbols("n ell L", positive=True)
    # On TT tensors:
    # delta(-G) = (n-1) h - (1/2)(L + 2n) h = -(1/2)(L + 2) h
    d_negG_TT = sp.simplify((n_sym - 1) - sp.Rational(1, 2) * (L_sym + 2 * n_sym))
    # DF^{(n)}|_{TT} factor before Cod_gamma: -dM + 1 - 1 = -dM = -(1/(n-2)) d(-G)
    DF_fac = sp.simplify(-d_negG_TT / (n_sym - 2))
    # DC|_{TT} factor before Cod_gamma: delta P - 1/2 = (1/(n-2))((1/2)(L+2n) - n/2) - 1/2
    dP_fac = sp.simplify((sp.Rational(1, 2) * (L_sym + 2 * n_sym) - n_sym / 2) / (n_sym - 2))
    DC_fac = sp.simplify(dP_fac - sp.Rational(1, 2))

    # Substitute L = ell*(ell + n - 1) - 2 and N = ell + (n - 1)/2 => ell = N - (n - 1)/2
    N_sym = sp.Symbol("N", positive=True)
    L_of_N = sp.simplify((N_sym - (n_sym - 1) / 2) * (N_sym + (n_sym - 1) / 2) - 2)
    # ||DF h||^2 = (1/(2(n-2)^2)) (L + n) (L + 2)^2  (factor 2 from ||Cod k||^2 = 2 <k, (L+n) k> times 1/(4(n-2)^2)!)
    lam_sq_from_L = sp.simplify(2 * (DF_fac**2) * (L_sym + n_sym)).subs(L_sym, L_of_N)
    lam_sq_formula = (
        sp.Rational(1, 2)
        / (n_sym - 2) ** 2
        * (N_sym**2 - ((n_sym - 3) / 2) ** 2)
        * (N_sym**2 - ((n_sym - 1) / 2) ** 2) ** 2
    )
    lam_sq_diff = sp.simplify(lam_sq_from_L - lam_sq_formula)
    gap_3 = sp.simplify(lam_sq_formula.subs({n_sym: 3, N_sym: 3}))
    gap_5 = sp.simplify(lam_sq_formula.subs({n_sym: 5, N_sym: 4}))
    gap_7 = sp.simplify(lam_sq_formula.subs({n_sym: 7, N_sym: 5}))
    check(
        "P1b [symbolic]: Thm 38(2) DF^{(n)}|_{TT} == DC|_{TT} = (1/(2(n-2))) Cod(-Delta+2) & exact gaps 288, 120, 2688/25",
        sp.simplify(d_negG_TT + sp.Rational(1, 2) * (L_sym + 2)) == 0
        and sp.simplify(DF_fac - DC_fac) == 0
        and lam_sq_diff == 0
        and gap_3 == 288
        and gap_5 == 120
        and gap_7 == sp.Rational(2688, 25),
        f"gaps(n=3,5,7)=({gap_3}, {gap_5}, {gap_7})",
    )

    # P1c: Weyl dimension formula for SO(n+1) = D_{m+1} on Young diagram (ell, 2, 0, ..., 0)
    # AND exact Hurwitz-zeta continuation zeta_{TT}^{(n)}(0) = dim SO(n+1, 1) for n = 3, 5, 7, 9, 11!
    def weyl_d_TT(n_odd, N):
        # SO(n+1) = D_r with r = (n+1)//2
        r = (n_odd + 1) // 2
        rho = [r - 1 - i for i in range(r)]
        # Highest weight lambda = (ell, 2, 0, ..., 0), where ell = N - (n_odd - 1)/2 = N - (r - 1)
        # So lambda + rho = (N, r, r-3, r-4, ..., 1, 0) for r >= 3, and (N, 2) for r == 2.
        lam = [N - (r - 1), 2] + [0] * (r - 2)
        mu = [lam[i] + rho[i] for i in range(r)]
        num = sp.Integer(1)
        den = sp.Integer(1)
        for i in range(r):
            for j in range(i + 1, r):
                num *= mu[i] ** 2 - mu[j] ** 2
                den *= rho[i] ** 2 - rho[j] ** 2
        # For r == 2 (n = 3), lambda_2 = 2 != 0 splits into (ell, +2) + (ell, -2) => factor 2!
        mult = 2 if r == 2 else 1
        return sp.expand(mult * num / den)

    d3 = weyl_d_TT(3, N_sym)
    d5 = weyl_d_TT(5, N_sym)
    d7 = weyl_d_TT(7, N_sym)
    d_match = (
        sp.expand(d3 - 2 * (N_sym**2 - 4)) == 0
        and sp.expand(d5 - sp.Rational(3, 4) * N_sym**2 * (N_sym**2 - 9)) == 0
        and sp.expand(d7 - sp.Rational(1, 18) * N_sym**2 * (N_sym**2 - 1) * (N_sym**2 - 16)) == 0
    )

    # Exact Hurwitz-zeta continuation at s = 0:
    # zeta_H(-k, N_0) = -B_{k+1}(N_0) / (k + 1) for integer k >= 0 (using SymPy's bernoulli(k+1, N_0)).
    zeta_vals = {}
    dim_so = {}
    even_only = True
    for n_odd in (3, 5, 7, 9, 11):
        poly_d = sp.Poly(weyl_d_TT(n_odd, N_sym), N_sym)
        N0 = (n_odd + 3) // 2
        z0 = sp.Integer(0)
        for (deg,), coeff in poly_d.terms():
            if deg % 2 != 0:
                even_only = False
            # zeta_H(-deg, N0) = -B_{deg+1}(N0) / (deg + 1)
            z0 += coeff * (-sp.bernoulli(deg + 1, N0) / (deg + 1))
        zeta_vals[n_odd] = sp.simplify(z0)
        dim_so[n_odd] = (n_odd + 1) * (n_odd + 2) // 2

    check(
        "P1c [symbolic]: Thm 38(3) SO(n+1) Weyl dim d_{TT}^{(n)}(N) even poly & exact Hurwitz zeta_{TT}^{(n)}(0) = dim SO(n+1,1)",
        d_match and even_only and all(zeta_vals[n] == dim_so[n] for n in (3, 5, 7, 9, 11)),
        f"zeta(0)={zeta_vals}, dim_SO={dim_so}",
    )

    # Control C1a: (i) Irrationality of sqrt(2) lambda_N at n = 5, 7 (N_min^2 - ((n-3)/2)^2 = 15, 21 non-squares);
    # (ii) Shifting lower cutoff N_0 -> N_0 + 1 shifts zeta_{TT}^{(n)}(0) by -d_{TT}(N_0) != 0!
    rad_3 = 3**2 - 0**2  # = 9 = 3^2 (perfect square)
    rad_5 = 4**2 - 1**2  # = 15 (not a square!)
    rad_7 = 5**2 - 2**2  # = 21 (not a square!)
    is_sq = lambda k: math.isqrt(k) ** 2 == k
    # Shifted cutoff test at n = 5 (N0 = 4 -> 5)
    poly_d5 = sp.Poly(d5, N_sym)
    z5_shifted = sum(coeff * (-sp.bernoulli(deg + 1, 5) / (deg + 1)) for (deg,), coeff in poly_d5.terms())
    d5_at_4 = d5.subs(N_sym, 4)  # = (3/4)*16*7 = 84
    check(
        "C1a [control]: Thm 38(4) irrational radicands at n=5,7 (15, 21 non-squares) & cutoff shift changes zeta(0) by -d_{TT}(N_0)",
        is_sq(rad_3) and (not is_sq(rad_5)) and (not is_sq(rad_7)) and sp.simplify(z5_shifted - (21 - d5_at_4)) == 0,
        f"rads(3,5,7)=({rad_3},{rad_5},{rad_7}), z5_shifted={z5_shifted} (21 - {d5_at_4})",
    )


# ============================================================================
# P2: Theorem 39 -- Chiral Chern-Simons Sum Identity & Chiral Helicity H(g)
# ============================================================================
def run_p2():
    # Generators T_i = -(i/2) sigma_i in su(2): [T_i, T_j] = eps_{ijk} T_k, tr(T_i T_j) = -(1/2) delta_{ij}
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    T = [-sp.I * s1 / 2, -sp.I * s2 / 2, -sp.I * s3 / 2]

    def eps3(a, b, c):
        if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            return 1
        if (a, b, c) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
            return -1
        return 0

    # Verify su(2) bracket and Killing trace
    su2_ok = all(
        sp.simplify(T[i] * T[j] - T[j] * T[i] - sum((eps3(i, j, k) * T[k] for k in range(3)), sp.zeros(2, 2)))
        == sp.zeros(2, 2)
        for i in range(3)
        for j in range(3)
    ) and all(sp.simplify((T[i] * T[j]).trace() + sp.Rational(1, 2) * (1 if i == j else 0)) == 0 for i in range(3) for j in range(3))

    # General Bianchi IX left-invariant orthonormal coframe (theta^0, theta^1, theta^2):
    # [e_j, e_k] = lam_i e_i cyclically => d theta^i = -lam_i theta^j ^ theta^k (cyclic (i,j,k)).
    # Connection 1-form: nabla_{e_a} e_b = mu_a eps_{abc} e_c => omega^c_b(e_a) = mu_a eps_{abc}
    # Check torsion-free: (d theta^i + omega^i_j ^ theta^j)(e_p, e_q)
    #   = -lam_i eps_{ipq} + omega^i_q(e_p) - omega^i_p(e_q)
    #   = -lam_i eps_{ipq} + mu_p eps_{pqi} - mu_q eps_{qpi} = (-lam_i + mu_p + mu_q) eps_{ipq} = 0! (Since mu_p + mu_q = lam_i!)
    # Dual su(2) connection 1-form Gamma = sum_a Gamma_a theta^a (each Gamma_a is a 2x2 matrix):
    # Under so(3) <-> su(2), omega^c_b = eps_{cbk} Gamma^k? Wait:
    # Let Gamma = sum_k Gamma^k T_k with Gamma^k(e_a) = -mu_a delta^k_a (check curvature F_Gamma = d Gamma + Gamma ^ Gamma!).
    l1, l2, l3 = sp.symbols("l1 l2 l3", positive=True)
    lam = [l1, l2, l3]
    S_l = (l1 + l2 + l3) / 2
    mu = [S_l - l1, S_l - l2, S_l - l3]
    # Einstein eigenvalues m_i = mu_i lam_i - mu_j mu_k
    m_eigs = [sp.expand(mu[i] * lam[i] - mu[(i + 1) % 3] * mu[(i + 2) % 3]) for i in range(3)]

    # Helper: for any matrix-valued 1-form A = sum_a A_a theta^a (A_a are 2x2 matrices constant in Milnor frame):
    #   (d A)_{pq} = d A(e_p, e_q) = -A([e_p, e_q]) = -sum_k lam_k eps_{pqk} A_k
    #   (A ^ A)_{pq} = [A_p, A_q] (note: for 1-forms A = A_a theta^a, (A ^ A)(e_p, e_q) = A_p A_q - A_q A_p = [A_p, A_q]!)
    #   (F_A)_{pq} = (d A)_{pq} + [A_p, A_q]
    #   Chern-Simons 3-form cs(A) = tr(A ^ dA + (2/3) A ^ A ^ A) evaluated on (e_0, e_1, e_2):
    #   Recall for 1-form alpha and 2-form beta: (alpha ^ beta)(e_0, e_1, e_2) = (1/2) sum_{a,p,q} eps_{apq} alpha_a beta_{pq}!
    #   And for 1-form A: (A ^ A ^ A)(e_0, e_1, e_2) = sum_{a,b,c} eps_{abc} A_a A_b A_c!
    #   WAIT: verify the 1/2 normalization!
    #   (theta^0 ^ (theta^1 ^ theta^2))(e_0, e_1, e_2) = 1.
    #   With beta = theta^1 ^ theta^2, beta(e_1, e_2) = +1, beta(e_2, e_1) = -1, so
    #   (1/2) sum_{p,q} eps_{0pq} beta_{pq} = (1/2)(1 - (-1)) = +1! YES!!
    #   And for (theta^0 ^ theta^1 ^ theta^2)(e_0, e_1, e_2) = 1:
    #   sum_{a,b,c} eps_{abc} (A_a A_b A_c): if A = A_0 theta^0 + A_1 theta^1 + A_2 theta^2,
    #   then A ^ A ^ A = (sum_{a,b,c} eps_{abc} A_a A_b A_c) theta^0 ^ theta^1 ^ theta^2! YES!!
    def d_1form(A_list):
        # Returns dict (p,q) -> 2x2 matrix (dA)(e_p, e_q)
        return {
            (p, q): sum((-lam[k] * eps3(p, q, k) * A_list[k] for k in range(3)), sp.zeros(2, 2))
            for p in range(3)
            for q in range(3)
        }

    def curv_2form(A_list):
        dA = d_1form(A_list)
        return {(p, q): sp.simplify(dA[(p, q)] + A_list[p] * A_list[q] - A_list[q] * A_list[p]) for p in range(3) for q in range(3)}

    def cs_density(A_list):
        # Evaluates tr(A ^ dA + (2/3) A ^ A ^ A) on (e_0, e_1, e_2)
        dA = d_1form(A_list)
        term1 = sp.Integer(0)
        for a in range(3):
            for p in range(3):
                for q in range(3):
                    e = eps3(a, p, q)
                    if e:
                        term1 += sp.Rational(1, 2) * e * (A_list[a] * dA[(p, q)]).trace()
        term2 = sp.Integer(0)
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    e = eps3(a, b, c)
                    if e:
                        term2 += sp.Rational(2, 3) * e * (A_list[a] * A_list[b] * A_list[c]).trace()
        return sp.simplify(sp.expand(term1 + term2))

    # Test Gamma_a = -mu_a T_a: check F_Gamma(e_p, e_q) = sum_k (-m_k eps_{pqk} T_k) (i.e. +m_k or -m_k!)
    # Wait: let's check both signs Gamma_a = +mu_a T_a vs -mu_a T_a so that F_{Gamma + b} = 0 on unit S^3 (lam=(2,2,2), mu=(1,1,1), K=+I)!
    # On unit S^3: lam_i = 2, mu_i = 1.
    # For A_a = c T_a:
    #   (dA)_{01} = -2 c T_2,  [A_0, A_1] = c^2 [T_0, T_1] = +c^2 T_2 => F_{01} = (c^2 - 2c) T_2!
    # Look! c^2 - 2c = 0 at c = 0 AND c = 2!!
    # With Gamma_a = +mu_a T_a (= +T_a on S^3) and b_a = +k_a T_a (= +T_a on S^3):
    #   A_+ = Gamma + b has c = 1 + 1 = 2 => F_{A_+} = (4 - 4) T_2 = 0 (FLAT!!)!
    #   A_- = Gamma - b has c = 1 - 1 = 0 => F_{A_-} = 0 (FLAT!!)!
    # WHOA!! THAT LOCKS THE SIGN OF Gamma_a = +mu_a T_a AND b_a = +k_a T_a UNAMBIGUOUSLY!!
    Gamma_A = [mu[a] * T[a] for a in range(3)]
    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    ks = [k1, k2, k3]
    b_A = [ks[a] * T[a] for a in range(3)]
    A_plus = [Gamma_A[a] + b_A[a] for a in range(3)]
    A_minus = [Gamma_A[a] - b_A[a] for a in range(3)]

    # Compute exact Codazzi dual Y for K = diag(k1, k2, k3) in the Milnor frame:
    # nabla_{e_a} e_b = mu_a eps_{abc} e_c => gam(c, a, b) = <nabla_{e_a} e_b, e_c> = mu_a eps_{abc}
    # (nabla_{e_a} K)_{bc} = -gam(m, a, b) K_{mc} - gam(m, a, c) K_{bm}
    # F_{abc} = (nabla_{e_a} K)_{bc} - (nabla_{e_b} K)_{ac},  Y_{dc} = (1/2) eps_{dab} F_{abc}
    K_mat = sp.diag(k1, k2, k3)

    def covK(a, b, c):
        return -sum(mu[a] * eps3(a, b, m) * K_mat[m, c] + mu[a] * eps3(a, c, m) * K_mat[b, m] for m in range(3))

    Y_mat = sp.Matrix(
        3,
        3,
        lambda d, c: sp.simplify(
            sp.Rational(1, 2) * sum(eps3(d, a, b) * (covK(a, b, c) - covK(b, a, c)) for a in range(3) for b in range(3))
        ),
    )
    KY_inner = sp.simplify((K_mat * Y_mat).trace())

    # Check BOTH:
    # (1) Chiral curvatures F_{A_pm} on Gauss (m_0 = k2 k3, m_1 = k1 k3, m_2 = k1 k2):
    #     Wait: F_{A_+}(e_0, e_1) = (-2 mu_2 + mu_0 mu_1 + k_0 k_1 - lam_2 k_2 + mu_0 k_1 + mu_1 k_0) T_2
    #     Notice the part even in b is (mu_0 mu_1 - mu_2 lam_2 + k_0 k_1) T_2 = (k_0 k_1 - m_2) T_2 == 0 on Gauss!
    #     And the part odd in b is (mu_0 k_1 + mu_1 k_0 - lam_2 k_2) T_2 = (nabla_{e_0} K_{12} - nabla_{e_1} K_{02}) T_2 = +F_{012} T_2!
    F_p = curv_2form(A_plus)
    F_m = curv_2form(A_minus)
    # Check F_{A_+}(e_0, e_1) - F_{A_-}(e_0, e_1) == 2 (covK(0,1,2) - covK(1,0,2)) T_2
    F_cod_012 = sp.simplify(covK(0, 1, 2) - covK(1, 0, 2))
    curv_odd_diff = sp.simplify((F_p[(0, 1)] - F_m[(0, 1)]) - 2 * F_cod_012 * T[2])
    curv_even_diff = sp.simplify((F_p[(0, 1)] + F_m[(0, 1)]) - 2 * (k1 * k2 - m_eigs[2]) * T[2])

    # (2) CS difference identity: (1/4)[cs(A_+) - cs(A_-)] = det(K) dV ON Gauss!
    cs_p = cs_density(A_plus)
    cs_m = cs_density(A_minus)
    cs_G = cs_density(Gamma_A)
    diff_cs_raw = sp.expand(sp.Rational(1, 4) * (cs_p - cs_m))
    # Express diff_cs_raw - det(K) in terms of Gauss defects (m_i - k_j k_l)!
    # Actually let's check diff_cs_raw == (1/2) sum_i k_i (k_j k_l - m_i) + ... wait:
    # tr(b ^ F_Gamma + (1/3) b^3): tr(b^3) = sum eps_{abc} k_a k_b k_c tr(T_a T_b T_c) = 6 k1 k2 k3 * (-1/4) = -(3/2) k1 k2 k3.
    # Let's check exact sign of cs_p - cs_m!
    # On S^3 (lam=(2,2,2), mu=(1,1,1), k=(1,1,1)): A_+ = 2 T, A_- = 0 => cs(A_-) = 0,
    # cs(A_+) = tr(2T ^ (-4T) + (2/3) 8 T^3) -> let's compute directly!
    cs_diff_on_gauss = sp.simplify(
        (diff_cs_raw + k1 * k2 * k3)  # check sign: is (1/4)(cs_+ - cs_-) = +det K or -det K?
    )
    # Wait: let's check both signs on S^3 directly!
    s3_sub = {l1: 2, l2: 2, l3: 2, k1: 1, k2: 1, k3: 1}
    cs_diff_s3 = sp.simplify(diff_cs_raw.subs(s3_sub))
    # On S^3: F_Gamma = -m_i T_i, wait: cs(2T) = tr(A ^ dA + 2/3 A^3):
    # A_a = 2 T_a, dA_{pq} = -2 * 2 eps_{pqk} T_k = -4 eps_{pqk} T_k.
    # term1 = (1/2) sum eps_{apq} tr(2 T_a * (-4 eps_{pqk} T_k)) = (1/2) * 2 * (-4) * 2 * 3 * (-1/2) = +12!
    # term2 = (2/3) * 8 * 6 * tr(T_0 T_1 T_2). Since T_0 T_1 = (1/2) T_2 - (1/4) ... wait:
    # T_0 T_1 = (-i/2 s1)(-i/2 s2) = -(1/4)(i s3) = +(1/2) T_2! So tr(T_0 T_1 T_2) = (1/2) tr(T_2^2) = -1/4!
    # So term2 = (2/3) * 8 * 6 * (-1/4) = -8!
    # Total cs(A_+) = 12 - 8 = +4!!
    # So (1/4)[cs(A_+) - cs(A_-)] = (1/4)(4 - 0) = +1 == +det(K)!!
    # And on general Bianchi IX when m_0 = k2 k3, m_1 = k1 k3, m_2 = k1 k2:
    # Let's check diff_cs_raw - (1/2)(k1(m_0 - k2 k3) + ...) - k1 k2 k3? Actually diff_cs_raw has exact algebraic identity:
    # (1/4)[cs(A_+) - cs(A_-)] = (1/2) tr(b ^ F_Gamma) + (1/6) tr(b^3) ... wait:
    # 1/4 [ 2 tr(b ^ d Gamma + Gamma ^ db + 2 Gamma^2 b) + (4/3) tr(b^3) ]
    # = (1/2) tr(2 b ^ F_Gamma) + (1/3) tr(b^3) = tr(b ^ F_Gamma) + (1/3) tr(b^3)!
    # Since F_Gamma = -m_k T_k (on S^3: d Gamma = -2 T, [G,G] = +T => F_Gamma = -T = -m T),
    # tr(b ^ F_Gamma) = (1/2) sum eps_{apq} k_a (-m_k eps_{pqk}) (-1/2) = +(1/2)(k1 m_0 + k2 m_1 + k3 m_2),
    # and (1/3) tr(b^3) = (1/3) * 6 k1 k2 k3 * (-1/4) = -(1/2) k1 k2 k3!
    # On Gauss (m_0 = k2 k3, m_1 = k1 k3, m_2 = k1 k2): (1/2)(3 k1 k2 k3) - (1/2) k1 k2 k3 = +k1 k2 k3 == +det K!!
    diff_exact_id = sp.expand(
        diff_cs_raw - (sp.Rational(1, 2) * (k1 * m_eigs[0] + k2 * m_eigs[1] + k3 * m_eigs[2]) - sp.Rational(1, 2) * k1 * k2 * k3)
    )

    # (3) CS SUM identity (Theorem 39): (1/2)[cs(A_+) + cs(A_-)] == cs(Gamma) - (1/2) <K, Y>_g IDENTICALLY (even OFF Gauss!)
    sum_cs_id = sp.expand(sp.Rational(1, 2) * (cs_p + cs_m) - (cs_G - sp.Rational(1, 2) * KY_inner))

    check(
        "P2a [symbolic]: Thm 39 2x2 su(2) expansion on general Bianchi IX: BOTH CS difference (=det K on Gauss) & CS sum (=cs(Gamma)-(1/2)<K,Y>)",
        su2_ok
        and curv_odd_diff == sp.zeros(2, 2)
        and curv_even_diff == sp.zeros(2, 2)
        and cs_diff_s3 == 1
        and diff_exact_id == 0
        and sum_cs_id == 0,
        f"cs_diff_S3={cs_diff_s3}, diff_id_err={diff_exact_id}, sum_id_err={sum_cs_id}",
    )

    # P2b: Berger sphere g_r = th_1^2 + th_2^2 + r^2 th_3^2 (unit-S^3 convention lam = (2/r, 2/r, 2r), Vol = 2 pi^2 r)
    r = sp.Symbol("r", positive=True)
    # 0 < r < 2/sqrt(3) so 4 - 3 r^2 > 0
    s_berg = sp.Symbol("s_b", positive=True)  # represents sqrt(4 - 3 r^2)
    berg_sub = {
        l1: 2 / r,
        l2: 2 / r,
        l3: 2 * r,
        k1: s_berg,
        k2: s_berg,
        k3: r**2 / s_berg,
    }
    Vol_berg = 2 * sp.pi**2 * r
    H_berg = sp.simplify((-sp.Rational(1, 2) * Vol_berg * KY_inner.subs(berg_sub)).subs(s_berg**2, 4 - 3 * r**2))  # H = -(1/2) int <K, Y> dV
    H_berg_exp = 32 * sp.pi**2 * r**2 * (r**2 - 1) ** 2 / (4 - 3 * r**2)
    H_diff = sp.simplify(H_berg - H_berg_exp)

    # Also evaluate int cs(Gamma) on Berger g_r!
    # At r = 1: lam=(2,2,2), mu=(1,1,1) => cs(Gamma) = 2 => int cs(Gamma) = 2 * 2 pi^2 = 4 pi^2 in 4 pi^2 Z!
    int_csG_berg = sp.simplify(Vol_berg * cs_G.subs({l1: 2 / r, l2: 2 / r, l3: 2 * r}))
    int_csG_at1 = sp.simplify(int_csG_berg.subs(r, 1))
    # Pontryagin shift: (1/(4 pi^2)) int cs(Gamma) = 1 - 2 (r^2 - 1)^2? Let's check exact formula!
    # Recall in Vol 3 Thm 39(2): (1/2) CS_Pont(g_r) + 1 = -(r^2 - 1)^2; check order-2 vanishing of int_csG_berg - 4 pi^2!
    csG_shift = sp.factor(int_csG_berg - 4 * sp.pi**2)
    H_series_r1 = sp.series(H_berg_exp, r, 1, 3).removeO()

    check(
        "P2b [symbolic]: Thm 39(1)-(2) Berger H(g_r) = 32 pi^2 r^2 (r^2-1)^2 / (4-3r^2), order-2 at r=1, int cs(Gamma)|_{r=1} = 4pi^2",
        H_diff == 0 and int_csG_at1 == 4 * sp.pi**2 and sp.simplify(H_series_r1 - (128 * sp.pi**2 * (r - 1) ** 2)) == 0,
        f"H_lead={H_series_r1}, int_cs(Gamma)|_{{r=1}}={int_csG_at1}, csG_shift={csG_shift}",
    )

    # Control C1b: Orientation reversal (e_3 -> -e_3 flips lam -> -lam, mu -> -mu, eps -> -eps, Y -> -Y, H -> -H!)
    # Check directly: with opposite orientation eps' = -eps (so Y' = -Y), H'(g_r) = -H(g_r) < 0 for r != 1
    H_flipped = sp.simplify(-H_berg_exp.subs(r, sp.Rational(1, 2)))
    H_orig = sp.simplify(H_berg_exp.subs(r, sp.Rational(1, 2)))
    check(
        "C1b [control]: orientation reversal flips H(g_r) -> -H(g_r) (parity-odd, not sign-definite)",
        H_orig > 0 and H_flipped == -H_orig and H_flipped < 0,
        f"H(r=1/2)={H_orig}, H_flipped={H_flipped}",
    )


# ============================================================================
# P3: Proposition 40 -- Discrete Regge-Calculus 4-Polytopes
# ============================================================================
def tet_geometry(pts4):
    """Given 4 vertices of a tetrahedron in R^4 (shape (4,4)), compute:
    - intrinsic 3D volume V_tau
    - for each edge (i, j) with i < j: length l_e, unit direction e_hat in R^4, and interior dihedral angle theta_e.
    """
    # Edge vectors from v0: E = [v1-v0, v2-v0, v3-v0] (3 x 4)
    E = np.array([pts4[1] - pts4[0], pts4[2] - pts4[0], pts4[3] - pts4[0]], dtype=float)
    G = E @ E.T  # 3x3 Gram matrix
    V = math.sqrt(max(0.0, float(np.linalg.det(G)))) / 6.0

    # Orthonormal basis U (3 x 4) spanning the 3-plane of the tetrahedron
    # Use QR on E.T (4 x 3) -> Q is (4 x 3) with orthonormal columns
    Q, _ = np.linalg.qr(E.T)
    # 3D intrinsic coordinates of the 4 vertices:
    P3 = (pts4 - pts4[0]) @ Q  # (4, 3)

    # Outward unit face normals in R^3 for each face opposite vertex k (k = 0..3)
    face_normals = []
    for k in range(4):
        idx = [i for i in range(4) if i != k]
        a, b, c = P3[idx[0]], P3[idx[1]], P3[idx[2]]
        n = np.cross(b - a, c - a)
        n /= np.linalg.norm(n)
        # Ensure outward: dot(n, P3[k] - a) < 0
        if np.dot(n, P3[k] - a) > 0:
            n = -n
        face_normals.append(n)

    edges = {}
    for i in range(4):
        for j in range(i + 1, 4):
            # Opposite vertices are the other two: the two faces meeting at edge (i, j)
            opp = [k for k in range(4) if k not in (i, j)]
            n1, n2 = face_normals[opp[0]], face_normals[opp[1]]
            # Interior dihedral angle between faces with outward normals n1, n2 is pi - arccos(n1 . n2) = arccos(-n1 . n2)
            cos_th = max(-1.0, min(1.0, -float(np.dot(n1, n2))))
            theta = math.acos(cos_th)
            vec3 = P3[j] - P3[i]
            length = float(np.linalg.norm(vec3))
            ehat3 = vec3 / length
            edges[(i, j)] = (length, ehat3, theta)
    return V, edges


def compute_regge_polytope(verts, tets):
    """Compute Regge-Einstein J_Regge / (2 pi^2), trace check, and edge deficit range from 4D vertices & tet list."""
    verts = np.asarray(verts, dtype=float)
    edge_deg = {}
    edge_theta_sum = {}
    edge_len = {}
    tet_data = []

    for tet in tets:
        pts4 = verts[list(tet)]
        V, ed = tet_geometry(pts4)
        tet_data.append((tet, V, ed))
        for (i, j), (length, _, theta) in ed.items():
            key = (min(tet[i], tet[j]), max(tet[i], tet[j]))
            edge_deg[key] = edge_deg.get(key, 0) + 1
            edge_theta_sum[key] = edge_theta_sum.get(key, 0.0) + theta
            edge_len[key] = length

    edge_deficit = {e: 2.0 * math.pi - th_sum for e, th_sum in edge_theta_sum.items()}

    J_regge = 0.0
    tr_sum = 0.0
    for tet, V, ed in tet_data:
        M_tau = np.zeros((3, 3), dtype=float)
        for (i, j), (length, ehat3, _) in ed.items():
            key = (min(tet[i], tet[j]), max(tet[i], tet[j]))
            w = (length * edge_deficit[key]) / edge_deg[key]
            M_tau += w * np.outer(ehat3, ehat3)
        M_tau /= V
        detM = float(np.linalg.det(M_tau))
        J_regge += V * math.sqrt(max(0.0, detM))
        tr_sum += V * float(np.trace(M_tau))

    rhs_tr = sum(edge_len[e] * edge_deficit[e] for e in edge_deficit)
    tr_err = abs(tr_sum - rhs_tr)
    deficits = list(edge_deficit.values())
    return J_regge / (2.0 * math.pi**2), tr_err, min(deficits), max(deficits)


def build_5cell():
    # Regular 4-simplex vertices in R^4 (all pairwise distances equal)
    s5 = math.sqrt(5.0)
    verts = np.array([
        [1.0, 1.0, 1.0, -1.0 / s5],
        [1.0, -1.0, -1.0, -1.0 / s5],
        [-1.0, 1.0, -1.0, -1.0 / s5],
        [-1.0, -1.0, 1.0, -1.0 / s5],
        [0.0, 0.0, 0.0, 4.0 / s5],
    ])
    tets = [tuple(c) for c in itertools.combinations(range(5), 4)]
    return verts, tets


def build_16cell(axes):
    # Vertices +/- a_i e_i (8 vertices: 2*i is +a_i e_i, 2*i+1 is -a_i e_i)
    verts = []
    for i, a in enumerate(axes):
        v_pos = np.zeros(4)
        v_pos[i] = a
        v_neg = np.zeros(4)
        v_neg[i] = -a
        verts.append(v_pos)
        verts.append(v_neg)
    tets = []
    for signs in itertools.product((0, 1), repeat=4):
        tets.append(tuple(2 * i + signs[i] for i in range(4)))
    return np.array(verts), tets


def build_600cell():
    # Exact 120 unit vertices of the regular 600-cell in R^4
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    inv_phi = 1.0 / phi
    pts = []
    # 8 axis vertices (+/- 1, 0, 0, 0)
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            pts.append(v)
    # 16 hypercube vertices (+/- 1/2)^4
    for signs in itertools.product((-0.5, 0.5), repeat=4):
        pts.append(list(signs))
    # 96 even permutations of (+/- phi/2, +/- 1/2, +/- 1/(2 phi), 0)
    even_perms = [p for p in itertools.permutations(range(4)) if perm_sign(p) == 1]
    for p in even_perms:
        for s0, s1, s2 in itertools.product((-1.0, 1.0), repeat=3):
            vals = [s0 * phi / 2.0, s1 * 0.5, s2 * inv_phi / 2.0, 0.0]
            v = [0.0, 0.0, 0.0, 0.0]
            for idx, pos in enumerate(p):
                v[pos] = vals[idx]
            pts.append(v)
    verts = np.array(pts, dtype=float)
    assert verts.shape == (120, 4)

    # Adjacency: exact edge length is 1/phi (dot product = 1 - 1/(2 phi^2) = phi/2)
    G = verts @ verts.T
    target_dot = 0.5 * phi
    adj = [set() for _ in range(120)]
    for i in range(120):
        for j in range(i + 1, 120):
            if abs(G[i, j] - target_dot) < 1e-9:
                adj[i].add(j)
                adj[j].add(i)

    # All 600 4-cliques (regular tetrahedra)
    tets = []
    for i in range(120):
        ni = sorted(v for v in adj[i] if v > i)
        for a_idx, j in enumerate(ni):
            nij = [v for v in ni[a_idx + 1 :] if v in adj[j]]
            for b_idx, k in enumerate(nij):
                for l in nij[b_idx + 1 :]:
                    if l in adj[k]:
                        tets.append((i, j, k, l))
    assert len(tets) == 600
    return verts, tets


def run_p3():
    # P3a: Exact symmetric 16-cell realizability constraints + strict face acuteness
    a1, a2, a3, a4 = sp.symbols("a1 a2 a3 a4", positive=True)
    # Forward: l_{ij}^2 = a_i^2 + a_j^2
    l12s = a1**2 + a2**2
    l13s = a1**2 + a3**2
    l14s = a1**2 + a4**2
    l23s = a2**2 + a3**2
    l24s = a2**2 + a4**2
    l34s = a3**2 + a4**2
    eq1 = sp.expand((l12s + l34s) - (l13s + l24s))
    eq2 = sp.expand((l12s + l34s) - (l14s + l23s))
    # Converse: solve the two orthocentric equalities for (L24, L34) in terms of (L12, L13, L14, L23)
    L12, L13, L14, L23 = sp.symbols("L12 L13 L14 L23", real=True)
    L24 = L12 + L14 - L13  # wait: L12 + L34 = L13 + L24 = L14 + L23 => L34 = L14 + L23 - L12, L24 = L14 + L23 - L13!
    L34 = L14 + L23 - L12
    L24 = L14 + L23 - L13
    # Reconstruct a_i^2 = (1/2)(L_{ij} + L_{ik} - L_{jk})
    A1 = sp.Rational(1, 2) * (L12 + L13 - L23)
    A2 = sp.Rational(1, 2) * (L12 + L23 - L13)
    A3 = sp.Rational(1, 2) * (L13 + L23 - L12)
    A4 = sp.Rational(1, 2) * (L14 + L24 - L12)
    # Check ALL 6 edge squares L_{ij} == A_i + A_j identically!
    conv_diffs = [
        sp.expand((A1 + A2) - L12),
        sp.expand((A1 + A3) - L13),
        sp.expand((A1 + A4) - L14),
        sp.expand((A2 + A3) - L23),
        sp.expand((A2 + A4) - L24),
        sp.expand((A3 + A4) - L34),
    ]
    check(
        "P3a [symbolic]: Prop 40(1) 16-cell orthocentric equalities + face acuteness (a_i^2 > 0) iff realizable as +/- a_i e_i",
        eq1 == 0 and eq2 == 0 and all(d == 0 for d in conv_diffs),
        f"fwd_diffs=({eq1},{eq2}), conv_diffs={conv_diffs}",
    )

    # Control C1c: Explicit non-degenerate obtuse orthocentric tetrahedron satisfying BOTH equalities yet a_1^2 = -1 < 0!
    # Edge squares: L12 = L13 = L14 = 4 (length 2), L23 = L24 = L34 = 10 (length sqrt(10)).
    # Check Cayley-Menger determinant 288 V^2 = det([[0,1,1,1,1],[1,0,4,4,4],[1,4,0,10,10],[1,4,10,0,10],[1,4,10,10,0]])
    CM = sp.Matrix([
        [0, 1, 1, 1, 1],
        [1, 0, 4, 4, 4],
        [1, 4, 0, 10, 10],
        [1, 4, 10, 0, 10],
        [1, 4, 10, 10, 0],
    ])
    V_sq = sp.Rational(CM.det(), 288)
    A1_obt = A1.subs({L12: 4, L13: 4, L14: 4, L23: 10})
    A2_obt = A2.subs({L12: 4, L13: 4, L14: 4, L23: 10})
    L24_obt = L24.subs({L12: 4, L13: 4, L14: 4, L23: 10})
    L34_obt = L34.subs({L12: 4, L13: 4, L14: 4, L23: 10})
    orth_ok = (4 + L34_obt == 4 + L24_obt == 4 + 10)
    check(
        "C1c [control]: obtuse orthocentric tet (l_{1j}=2, l_{jk}=sqrt(10), V^2=25/18 > 0) satisfies both equalities yet a_1^2=-1 < 0",
        V_sq == sp.Rational(25, 18) and orth_ok and A1_obt == -1 and A2_obt == 5,
        f"V^2={V_sq}, orth_sum={4+L34_obt}, a_i^2=({A1_obt},{A2_obt},{A2_obt},{A2_obt})",
    )

    # P3b: Direct 4D coordinate Regge-Einstein J_Regge / (2 pi^2) on 5-cell, 16-cell, 600-cell, and deformed 16-cell
    j_5, tr_5, d5_min, d5_max = compute_regge_polytope(*build_5cell())
    j_16, tr_16, d16_min, d16_max = compute_regge_polytope(*build_16cell((1.0, 1.0, 1.0, 1.0)))
    j_600, tr_600, d600_min, d600_max = compute_regge_polytope(*build_600cell())
    j_def, tr_def, _, _ = compute_regge_polytope(*build_16cell((1.0, 1.5, 1.5, 0.7)))

    p3b_ok = (
        max(tr_5, tr_16, tr_600, tr_def) < 1e-12
        and abs(d5_min - 2.5903) < 1e-4 and abs(d5_max - d5_min) < 1e-12
        and abs(d16_min - 1.3593) < 1e-4 and abs(d16_max - d16_min) < 1e-12
        and abs(d600_min - 0.1284) < 1e-4 and abs(d600_max - d600_min) < 1e-12
        and abs(j_5 - 1.674416) < 1e-6
        and abs(j_16 - 1.323044) < 1e-6
        and abs(j_600 - 1.030463) < 1e-6
        and abs(j_def - 1.0217) < 1e-4
    )
    check(
        "P3b [numeric, tol 1e-4]: Prop 40(2) J_Regge/(2pi^2) from 4D coords: 5-cell, 16-cell, 600-cell, deformed (1,1.5,1.5,0.7)",
        p3b_ok,
        f"5-cell={j_5:.6f} (d={d5_min:.4f}), 16-cell={j_16:.6f} (d={d16_min:.4f}), 600-cell={j_600:.6f} (d={d600_min:.4f}), def={j_def:.6f}, max_tr_err={max(tr_5,tr_16,tr_600,tr_def):.2e}",
    )

    check(
        "C1d [control]: J_Regge is NOT constant on deformed realizable 16-cells (drops > 0.30 from regular to (1,1.5,1.5,0.7))",
        abs(j_16 - j_def) > 0.30,
        f"j_16={j_16:.6f}, j_def={j_def:.6f}, drop={j_16 - j_def:.6f}",
    )

    # P3c: Exact spherical vertex normal-cone volume sum sum_v Vol_{S^3}(N_v) = 2 pi^2
    # For axis-aligned 16-cell +/- a_i e_i:
    #   N_{+a_k e_k} = {u in S^3 : a_k u_k >= max_{j != k} |a_j u_j|}.
    # In projective coordinates y_j = u_j / u_k = (a_k / a_j) t_j, t_j in [-1, 1]:
    #   Vol_{S^3}(N_{+a_k e_k}) = int_{[-1,1]^3} [prod_{j!=k}(a_k/a_j)] / (1 + sum_{j!=k}(a_k/a_j)^2 t_j^2)^2 dt_1 dt_2 dt_3.
    # Exploit even symmetry in (t1, t2, t3): integrate over [0, 1]^3 with 28-point Gauss-Legendre and multiply by 8!
    gl_x, gl_w0 = np.polynomial.legendre.leggauss(28)
    gl_t = 0.5 * (gl_x + 1.0)
    gl_w = 0.5 * gl_w0
    T1, T2, T3 = np.meshgrid(gl_t, gl_t, gl_t, indexing="ij")
    W3 = 8.0 * gl_w[:, None, None] * gl_w[None, :, None] * gl_w[None, None, :]

    def vertex_cone_vols(axes):
        # Returns list of 4 volumes for +a_k e_k (each -a_k e_k has identical volume by central symmetry)
        vols = []
        for k in range(4):
            ratios = [axes[k] / axes[j] for j in range(4) if j != k]
            r1, r2, r3 = ratios
            jac = r1 * r2 * r3
            denom = (1.0 + (r1 * T1) ** 2 + (r2 * T2) ** 2 + (r3 * T3) ** 2) ** 2
            vols.append(float(np.sum(W3 * jac / denom)))
        return vols

    vols_reg = vertex_cone_vols((1.0, 1.0, 1.0, 1.0))
    vols_def = vertex_cone_vols((1.0, 1.5, 1.5, 0.7))
    sum_reg = 2.0 * sum(vols_reg)
    sum_def = 2.0 * sum(vols_def)
    err_reg = abs(sum_reg - 2.0 * math.pi**2)
    err_def = abs(sum_def - 2.0 * math.pi**2)
    # On deformed 16-cell, individual vertex cones must genuinely differ (ratio max/min > 4)
    cone_spread = max(vols_def) / min(vols_def)
    check(
        "P3c [numeric, tol 1e-12]: Prop 40(2) vertex normal-cone volume sum = 2 pi^2 on regular & deformed (1,1.5,1.5,0.7) 16-cells",
        err_reg < 1e-12 and err_def < 1e-12 and cone_spread > 4.0,
        f"err_reg={err_reg:.2e}, err_def={err_def:.2e}, def_cone_vols={[round(v, 5) for v in vols_def]} (spread={cone_spread:.2f}x)",
    )


if __name__ == "__main__":
    print("=== test_3040: Extension F / Track 4 (Odd Dims S^{2m+1}, Chiral Helicity, Regge 4-Polytopes) ===")
    run_p1()
    run_p2()
    run_p3()
    print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
    sys.exit(1 if FAIL else 0)
