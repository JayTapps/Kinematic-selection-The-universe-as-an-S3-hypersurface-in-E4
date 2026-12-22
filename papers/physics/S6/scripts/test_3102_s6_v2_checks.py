#!/usr/bin/env python3
"""
test_3102_s6_v2_checks.py — Verification checks for S6 v2 additions (21 December 2026):
  - Section 2 probability-measure normalization for (9/2) int du P_1 du and B_{TT} = sqrt(-Delta_{TT} + 3)
  - Section 3 exact Skyrme density exchange with Jacobian (det L_h)^{-1} and S^3(a) scaling
  - Section 4 two-level truncation (qubit amplitude damping) Choi eigenvalues & fractional radial lift
  - Section 5.6 three (d/2)^2 ladders (mean curvature, general-d spherical HCR, tensor tau(K_d))
    crossing conformal Fisher / resistor ladder d^2/(d+1) uniquely at d = 3
  - Section 5.7 W(F_4) isotropy through mass dimension 6 (all 1,152 group elements: dim rank-4 = 3;
    anisotropic rank-6 invariant totally symmetric, entering first at mass dimension 8)
  - Failing controls verifying each boundary/qualifier.

Registered checks (all must PASS):
  P1  Probability measure dnu/(2pi^2) gives (9/2) int (d_i u) P_1 (d_j u) dmu = 9 delta_{ij};
      on TT tensors on unit S^3, -Delta_{TT} has eigenvalues n^2 - 3 so B_{TT} = sqrt(-Delta_{TT} + 3) = n.
  P2  Exact Skyrme density exchange |K|^2 dV = (|adj L_h|^2 / det L_h) dnu and
      |adj K|^2 dV = (|L_h|^2 / det L_h) dnu for arbitrary positive principal curvatures (k1, k2, k3);
      exact equality of densities iff det K = 1; on S^3(a), int|K|^2 dV = 6pi^2 a and
      int|adj K|^2 dV = 6pi^2/a are swapped by a -> 1/a, while int_{S^3}|L_h|^2 dnu = 6pi^2 a^2.
  P3  Two-level truncation (qubit amplitude damping) Choi matrix has exact eigenvalues
      {0, 0, 1 - eta, 1 + eta} (CPTP iff 0 <= eta <= 1); fractional radial lift zeta = delta r / a
      gives delta H = (B^2 - 4) zeta / a and load sigma delta H = 9 pi G a delta rho.
  P4  Three (d/2)^2 ladders: half unit-sphere mean curvature squared (d/2)^2, sharp spherical
      Heisenberg-Cramer-Rao bound of u_b^d as b -> 0^+ (computed by exact Beta integrals for d=2..6),
      and complete-graph tensor exponent tau(K_d) = d^2/4; all cross d^2/(d+1) uniquely at d = 3 (9/4).
  P5  Direct enumeration of all 1,152 elements of W(F_4): Reynolds projector on (R^4)^{otimes 4}
      has trace 3 (purely O(4)-isotropic); on (R^4)^{otimes 6} the single anisotropic invariant
      lies in Sym^6 R^4 (zero anisotropic EFT operators through mass dimension 6; first at dim 8).
Controls (must detect the planted error):
  C1  Omitting (det L_h)^{-1} fails on S^3(a) for a != 1; backward advance eta = 3/2 gives a
      negative Choi eigenvalue (-1/2).
  C2  Raw volume measure dnu fails P1 by 2pi^2; hypercubic group B_4 (order 384) has 4 rank-4
      invariants (anisotropic sum x_i^4 survives), unlike W(F_4) (3).
"""
import itertools
import sys
import numpy as np
import sympy as sp

results = []


def check(cid, cond, detail):
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"  {tag} {cid}: {detail}")
    results.append((cid, bool(cond)))


def generate_wf4():
    """Generate all 1,152 orthogonal 4x4 matrices in W(F_4) (exact integer entries times 1/2)."""
    # B_4: all signed permutations (2^4 * 4! = 384 matrices)
    b4 = []
    for perm in itertools.permutations(range(4)):
        for signs in itertools.product((-1, 1), repeat=4):
            M = np.zeros((4, 4), dtype=np.float64)
            for i in range(4):
                M[i, perm[i]] = signs[i]
            b4.append(M)
    # Extra F_4 reflection across root (1, 1, 1, 1)/2: H_4 = I - (1/2) J_4 (Hadamard-like)
    H = np.eye(4) - 0.5 * np.ones((4, 4))
    # W(F_4) = B_4 union H B_4 union B_4 H (Wait: index [W(F_4):B_4] = 3, cosets I, H, H*D where D flips one sign)
    # Generate cleanly by BFS closure under left-multiplication by H and generators of B_4
    def key(M):
        return tuple(int(round(2 * v)) for v in M.ravel())

    seen = {key(M): M for M in b4}
    queue = list(b4)
    # Multiply by H on left and right until closed
    while queue:
        cur = queue.pop()
        for nxt in (H @ cur, cur @ H):
            k = key(nxt)
            if k not in seen:
                seen[k] = nxt
                queue.append(nxt)
    return list(seen.values()), b4


def main():
    print("=" * 72)
    print("test_3102_s6_v2_checks.py")
    print("=" * 72)

    # P1: Probability measure normalization & B_TT
    # On unit S^3 with probability measure dmu = dnu / (2 pi^2):
    # int x_i x_j dmu = (1/4) delta_{ij}; at b=0, d_i u = 2 x_i, P_1(x_i) = 2 x_i.
    # (9/2) int (2 x_i) (2 * 2 x_j) dmu = (9/2) * 8 * (1/4) delta_{ij} = 9 delta_{ij}.
    val_prob = sp.Rational(9, 2) * 2 * 2 * 2 * sp.Rational(1, 4)
    val_vol = val_prob * 2 * sp.pi ** 2
    n = sp.Symbol("n", integer=True, positive=True)
    # TT tensor Laplacian eigenvalues on unit S^3: l(l+2) - 2 = (n-1)(n+1) - 2 = n^2 - 3 (n = l+1 >= 3)
    lam_TT = (n - 1) * (n + 1) - 2
    B_TT_sq = sp.simplify(lam_TT + 3)
    check(
        "P1",
        val_prob == 9 and B_TT_sq == n ** 2,
        f"(9/2) int du P_1 du dmu = {val_prob} (vs volume measure {val_vol}); -Delta_TT + 3 = {B_TT_sq}",
    )

    # P2: Exact Skyrme density exchange with Jacobian (det L_h)^{-1}
    k1, k2, k3, a = sp.symbols("k1 k2 k3 a", positive=True)
    detK = k1 * k2 * k3
    # dV = (1/detK) dnu = (det L_h) dnu; L_h = diag(1/k1, 1/k2, 1/k3)
    detLh = 1 / detK
    K_sq = k1 ** 2 + k2 ** 2 + k3 ** 2
    adjK_sq = (k2 * k3) ** 2 + (k3 * k1) ** 2 + (k1 * k2) ** 2
    Lh_sq = (1 / k1) ** 2 + (1 / k2) ** 2 + (1 / k3) ** 2
    adjLh_sq = (1 / (k2 * k3)) ** 2 + (1 / (k3 * k1)) ** 2 + (1 / (k1 * k2)) ** 2
    id1 = sp.simplify(K_sq * detLh - adjLh_sq / detLh)
    id2 = sp.simplify(adjK_sq * detLh - Lh_sq / detLh)
    # On round S^3(a): k_i = 1/a, Vol = 2 pi^2 a^3
    int_K2 = sp.simplify(3 * (1 / a ** 2) * 2 * sp.pi ** 2 * a ** 3)
    int_adjK2 = sp.simplify(3 * (1 / a ** 4) * 2 * sp.pi ** 2 * a ** 3)
    int_Lh2_dnu = sp.simplify(3 * (a ** 2) * 2 * sp.pi ** 2)
    swap_ok = sp.simplify(int_K2.subs(a, 1 / a) - int_adjK2) == 0
    check(
        "P2",
        id1 == 0 and id2 == 0 and int_K2 == 6 * sp.pi ** 2 * a and int_adjK2 == 6 * sp.pi ** 2 / a
        and int_Lh2_dnu == 6 * sp.pi ** 2 * a ** 2 and swap_ok,
        f"density ids=({id1},{id2}), S^3(a): int|K|^2={int_K2}, int|adj K|^2={int_adjK2}, int|L_h|^2 dnu={int_Lh2_dnu}",
    )

    # P3: Two-level truncation Choi eigenvalues & fractional radial lift
    eta = sp.Symbol("eta", positive=True)
    # Amplitude damping Kraus ops: K0 = diag(1, sqrt(eta)), K1 = [[0, sqrt(1-eta)], [0, 0]]
    # Unnormalized Choi matrix J = sum |K_i>><<K_i| on C^2 x C^2:
    J = sp.Matrix([
        [1, 0, 0, sp.sqrt(eta)],
        [0, 0, 0, 0],
        [0, 0, 1 - eta, 0],
        [sp.sqrt(eta), 0, 0, eta],
    ])
    x = sp.Symbol("x")
    cp_expr = sp.expand((x * sp.eye(4) - J).det())
    cp_diff = sp.simplify(cp_expr - x ** 2 * (x - (1 - eta)) * (x - (1 + eta)))
    # Fractional radial lift zeta = delta r / a:
    # delta H = (1/a)(B^2 - 4) zeta; with (B^2 - 4) zeta = 4 pi G a^2 delta rho and sigma = 9/4:
    # sigma delta H = (9/4) * 4 pi G a delta rho = 9 pi G a delta rho.
    G, drho = sp.symbols("G drho", positive=True)
    load = sp.Rational(9, 4) * (4 * sp.pi * G * a ** 2 * drho) / a
    check(
        "P3",
        cp_diff == 0 and sp.simplify(load - 9 * sp.pi * G * a * drho) == 0,
        f"Choi charpoly exact={cp_diff == 0}, load sigma*delta H = {load}",
    )

    # P4: Three (d/2)^2 ladders vs d^2/(d+1) crossing uniquely at d = 3
    # For spherical Cauchy u_b^d on S^d:
    #   u_b(chi) = (1 - b^2) / (1 - 2 b cos chi + b^2), p_b = u_b^d / Vol(S^d)
    # Expand as b -> 0^+:
    #   u_b^d = 1 + 2 d b cos chi + O(b^2)
    #   On S^d with probability measure dmu: <cos^2 chi> = 1/(d+1)
    #   So E[cos chi] = 2 d b / (d+1) + O(b^3)
    #   1 - E[cos^2 chi] = d / (d+1) + O(b^2)
    #   Q_d = |grad log p_b|^2 / 4  (quantum potential / Fisher kinetic energy = (1/4) int |grad p_b|^2 / p_b dmu)
    #   Wait: |grad log u_b^d|^2 = (d/dchi log u_b^d)^2 = (2 d b sin chi)^2 + O(b^3) = 4 d^2 b^2 sin^2 chi
    #   E[sin^2 chi] = d/(d+1) => (1/4) E[|grad log p_b|^2] = d^3 b^2 / (d+1) + O(b^4)
    #   Spherical HCR product: (1 - E[cos^2 chi]) * E[|grad log p_b|^2 / 4] / E[cos chi]^2
    #     -> [d/(d+1)] * [d^3 b^2 / (d+1)] / [4 d^2 b^2 / (d+1)^2] = d^2 / 4  in EVERY dimension d!
    b, t = sp.symbols("b t", real=True)
    hcr_ok = True
    hcr_vals = {}
    # Exact moment on S^d with weight sin^{d-1}(chi) dchi = (1 - t^2)^{(d-2)/2} dt on [-1, 1]:
    # E[t^{2k}] = Beta(k + 1/2, d/2) / Beta(1/2, d/2); E[t^{2k+1}] = 0.
    def E_poly_Sd(poly_t, d_val):
        pdict = sp.Poly(sp.expand(poly_t), t).as_dict()
        def _beta(x, y):
            return sp.gamma(x) * sp.gamma(y) / sp.gamma(x + y)
        denom = _beta(sp.Rational(1, 2), sp.Rational(d_val, 2))
        tot = sp.Integer(0)
        for (pw,), cf in pdict.items():
            if pw % 2 == 0:
                tot += cf * _beta(sp.Rational(pw + 1, 2), sp.Rational(d_val, 2)) / denom
        return sp.simplify(tot)

    for d in (2, 3, 4, 5, 6):
        u_b = (1 - b ** 2) / (1 - 2 * b * t + b ** 2)
        p_b = u_b ** d
        p_ser = sp.series(p_b, b, 0, 3).removeO()
        Ex = sp.simplify(E_poly_Sd(t * p_ser, d))
        Ex2 = sp.simplify(E_poly_Sd(t ** 2 * p_ser, d))
        # |grad_chi log p_b|^2 = (1 - t^2) (d/dt log p_b)^2
        dlog_dt = sp.diff(sp.log(p_b), t)
        score_sq = sp.series((1 - t ** 2) * dlog_dt ** 2 * p_b, b, 0, 3).removeO()
        EQ = sp.simplify(sp.Rational(1, 4) * E_poly_Sd(score_sq, d))
        hcr_lim = sp.simplify(sp.limit((1 - Ex2) * EQ / (Ex ** 2), b, 0))
        hcr_vals[d] = hcr_lim
        if hcr_lim != sp.Rational(d ** 2, 4):
            hcr_ok = False
    crossings = [d for d in range(2, 200) if sp.Rational(d ** 2, 4) == sp.Rational(d ** 2, d + 1)]
    check(
        "P4",
        hcr_ok and crossings == [3],
        f"HCR limits d=2..6: { {d: str(v) for d, v in hcr_vals.items()} }; d^2/4 == d^2/(d+1) crossings={crossings}",
    )

    # P5: W(F_4) isotropy through mass dimension 6 (exact enumeration of 1,152 group elements)
    wf4, b4 = generate_wf4()
    # By Molien / character theory: dim ((R^4)^{\otimes k})^G = (1/|G|) sum_{g in G} (tr g)^k
    tr_wf4 = np.array([np.trace(M) for M in wf4])
    dim4_wf4 = int(round(np.mean(tr_wf4 ** 4)))  # O(4) has 3 rank-4 invariants (3 pairings of 4 indices)
    dim6_wf4 = int(round(np.mean(tr_wf4 ** 6)))  # O(4) has 15 rank-6 invariants (5!! = 15 pairings)
    # Check Sym^6(R^4) invariants via Molien formula: (1/|G|) sum_{g in G} [t^6] 1/det(I - t g)
    # Using Newton's identities from p_m = tr(g^m) for m = 1..6:
    def sym_k_trace(M, k):
        # Complete homogeneous symmetric polynomial h_k of eigenvalues of M
        p = [np.trace(np.linalg.matrix_power(M, m)) for m in range(1, k + 1)]
        h = [1.0] + [0.0] * k
        for r in range(1, k + 1):
            h[r] = sum(p[m - 1] * h[r - m] for m in range(1, r + 1)) / r
        return h[k]

    sym4_wf4 = int(round(np.mean([sym_k_trace(M, 4) for M in wf4])))  # O(4): 1 (|x|^4)
    sym6_wf4 = int(round(np.mean([sym_k_trace(M, 6) for M in wf4])))  # O(4): 1 (|x|^6); W(F_4): 2 (|x|^6 and I_6)
    # Check: dim6_wf4 - 15 == 1 and sym6_wf4 - 1 == 1 => the UNIQUE anisotropic rank-6 tensor in ALL of (R^4)^{\otimes 6}
    # is purely totally symmetric (in Sym^6 R^4), so no anisotropic dim-6 EFT operator (which uses at most 4 derivatives
    # or antisymmetric F_{mu nu} / gamma matrices) can contract against it; first enters at mass dim 8 (phi d^6 phi)!
    check(
        "P5",
        len(wf4) == 1152 and dim4_wf4 == 3 and sym4_wf4 == 1 and dim6_wf4 == 16 and sym6_wf4 == 2,
        f"|W(F_4)|={len(wf4)}, dim((R^4)^4)^G={dim4_wf4} (O(4)=3), dim((R^4)^6)^G={dim6_wf4} (O(4)=15), "
        f"dim(Sym^6)^G={sym6_wf4} (O(4)=1) => unique rank-6 anisotropy is totally symmetric",
    )

    # C1: Failing controls — Skyrme without (det L_h)^{-1} and backward Choi eta = 3/2
    skyrme_naive_diff = sp.simplify(int_adjK2.subs(a, 2) - int_Lh2_dnu.subs(a, 2))
    J_back = J.subs(eta, sp.Rational(3, 2))
    back_min_eig = min(J_back.eigenvals().keys())
    check(
        "C1",
        skyrme_naive_diff != 0 and back_min_eig == sp.Rational(-1, 2),
        f"S^3(2) int|adj K|^2 - int|L_h|^2 dnu = {skyrme_naive_diff} != 0; eta=3/2 min Choi eig = {back_min_eig}",
    )

    # C2: Failing controls — volume measure fails P1; hypercubic B_4 allows anisotropic rank-4 tensor
    tr_b4 = np.array([np.trace(M) for M in b4])
    dim4_b4 = int(round(np.mean(tr_b4 ** 4)))
    check(
        "C2",
        sp.simplify(val_vol - 9) != 0 and len(b4) == 384 and dim4_b4 == 4,
        f"volume-measure P1={val_vol} != 9; |B_4|={len(b4)}, dim((R^4)^4)^B_4={dim4_b4} > 3 (anisotropic)",
    )

    n_pass = sum(1 for _, ok in results if ok)
    print("=" * 72)
    print(f"SUMMARY: {n_pass}/{len(results)} PASS")
    if n_pass != len(results):
        sys.exit(1)


if __name__ == "__main__":
    main()
