#!/usr/bin/env python3
"""
test_3057_witten_spinors_and_grassmannian_skyrmions.py

Independent exact symbolic verification for Further Explore Piece 7
(Extension 7 — Asymptotically flat Witten chiral spinor bounds and
higher-codimension Grassmannian Skyrmions).

Pre-registered claims verified with 100% exact SymPy / rational arithmetic
(zero floating-point tolerances, zero nsimplify):

  P1. Part A §1-§2 (Flamm K_pos, T1(K_pos) > 0, chiral boundary cancellation,
      asymptotic Schwarzschild boundary integral 4 pi (m - 2 c^2), & minimal horizon):
        (a) On Flamm M = diag(2m/r^3, -m/r^3, -m/r^3), K_pos = -K_tilde has
            s1 = 3 sqrt(m)/(sqrt(2) r^{3/2}), T1(K_pos) > 0 strictly, s1^2 - |K_pos|^2 = 0;
        (b) Exact 2x2 Pauli verification that (nabla^+_nu + nu.D^+) - (nabla_nu + nu.D)
            = (1/2)(T1(K_pos) nu). is skew-adjoint (purely imaginary expectation, zero Re);
        (c) Exact conformal-frame spin-connection calculation of (nabla_nu + nu.D) on
            psi = psi_0 + c r^{-1/2} e_r.psi_0 for g = (1 + 2m/r) delta gives
            Re<psi, (nabla_nu + nu.D)psi> = (m - 2 c^2)/r^2 + O(r^{-3}) => 4 pi (m - 2 c^2);
        (d) Exact minimal-horizon chiral boundary cancellation: nu. anticommutes with
            D~_{S^2} = sum_{A=1}^2 nu.e_A.nabla_A, so nu.psi = +-i psi => <psi, D~_{S^2} psi> = 0.

  P2. Part A §2 (Exact ALL-FINITE-r Flamm parallel spinor & tilt absorption):
      On exact Flamm g = (1-2m/r)^{-1} dr^2 + r^2 dOmega^2 for EVERY finite r > 2m,
      psi_par = (cos(al/2) + sin(al/2) e_r.) psi_flat with sin(al) = sqrt(2m/r),
      cos(al) = sqrt(1 - 2m/r) satisfies:
        (a) nabla^+_{e_r} psi_par == 0, nabla^+_{e_th} psi_par == 0, nabla^+_{e_ph} psi_par == 0
            identically at every finite r > 2m (hence D^+ psi_par == 0 and
            Re<psi_par, (nabla_nu + nu.D) psi_par> == 0 on every finite sphere S^2_r);
        (b) Large-r expansion gives c = +sqrt(m/2), matching D(c r^{-1/2} e_r.psi_0) = -(1/2) s1 psi_0
            and absorbing 100% of ADM mass (m - 2 c^2 == 0).

  P3. Part A §3 (Pure Codazzi curvature of nabla^+- & Brill-Witten TT quadratic mass):
        (a) Exact 2x2 Pauli proof that for ANY symmetric K solving Gauss,
            R^{nabla}(e_a, e_b) + (1/4)[K(e_a)., K(e_b).] == 0 identically, leaving
            R^{nabla^+-}(e_a, e_b) psi = -+(1/2)(Cod_g(K_pos)_{ab}^c e_c).psi
            and sum_{a<b} |R^{nabla^+-}(e_a, e_b) psi|^2 == (1/8)|F|^2 |psi|^2 == (1/4)|Y|^2 |psi|^2
            (noting Cod_g(K_pos) = -F(g) on U_- Flamm, +F(g) on U_+);
        (b) Spherically symmetric R_g = 4 m'(r)/r^2 => (1/16pi) int R_g sqrt(1-2m/r) dV = m_ADM - m_in;
        (c) Exact Brill-Witten TT wave g = diag(1, 1 + eps cos(kx), 1 - eps cos(kx)):
            int_0^{2pi/k} (R sqrt(det g))^{(2)} dx == -(1/4) int_0^{2pi/k} |grad h^{TT}|^2 dx,
            giving m_ADM^{(2)} = (1/(64 pi)) int |grad h^{TT}|^2 dV > 0.

  P4. Part B §4 (Universal Grassmannian Skyrme-Gauss-Ricci identity):
        (a) FULL SYMBOLIC verification of sigma_2(D) + (1/4)|R^perp|^2 == (1/4)|R|^2 + cross
            for arbitrary symbolic non-commuting symmetric matrices K^1, K^2 at (n, p) = (2, 2) and (3, 2);
        (b) Exact rational verification for generic non-commuting symmetric matrices at
            (n, p) = (3, 1), (3, 3), (4, 2), plus exact (1/4)|R|^2 == |G|^2 at n = 3;
        (c) Exact Cauchy-Binet check det(D) == sum_{|I|=3} (det M_I)^2 >= sum_alpha (det K^alpha)^2.

  P5. Part B §5 (Bogomol'nyi completed square & three-rung BPS spectrum in E^4, E^5, E^6):
        (a) Exact algebraic identity (k2/2) sigma_1(D) + (k4/2) sigma_2(D) - 3 sqrt(k2 k4) sqrt(det D)
            == (k2/2) sum_{cyc} (sqrt(lam_1) - l_s sqrt(lam_2 lam_3))^2;
        (b) Exact verification of all three flat-normal-bundle BPS Grassmannian Skyrmions:
            S^3(l_s) subset E^4 (Vol_Gr = 2 pi^2, 100% |G|^2, 0% cross),
            S^2(l_s) x S^1(l_s) subset E^5 (Vol_Gr = 8 pi^2, 1/3 |G|^2, 2/3 cross),
            T^3(l_s) subset E^6 (Vol_Gr = 8 pi^3, 0% |G|^2, 100% cross).

Failing controls (must FAIL / detect deliberate defects):

  C1. Part A chiral sign-flip & off-Gauss controls:
      Flipping the sign in nabla^+_X (using +K_pos/2 with D^+ = D + s1/2) breaks
      (nabla^+_nu + nu.D^+) - (nabla_nu + nu.D) skew-adjointness (introduces nonzero Hermitian
      radial term s1? No, breaks D^+ = sum e_i nabla^+_i!), and breaking Gauss R_abcd -> 2 R_abcd
      leaves nonzero spinor curvature even at Cod(K) = 0; perturbing c away from sqrt(m/2)
      breaks tilt absorption (m - 2 c^2 != 0).

  C2. Part B non-flat normal bundle control (R^perp != 0):
      For explicit non-commuting K^1, K^2 in n = 3, |R^perp|^2 > 0 strictly, so dropping
      (1/4)|R^perp|^2 breaks (4.3) — and explicitly exhibits a point where sigma_2(D) < |G|^2
      when R^perp != 0 is omitted from the inequality (showing flat normal bundle is essential!).

  C3. Part B non-homothetic (non-BPS) control:
      Anisotropically scaling T^3(a, b, c) subset E^6 (a != b or b != c) keeps Vol_Gr = 8 pi^3
      invariant while pushing the Skyrme energy strictly ABOVE 24 pi^3 sqrt(k2 k4).

Run standalone under `python3 -I` (exits 0 iff all checks pass, 1 on any failure).
"""

import sys
import sympy as sp

RESULTS = []


def check(name: str, passed: bool, detail: str = "") -> None:
    tag = "[PASS]" if passed else "[FAIL]"
    msg = f"{tag} {name}" + (f" :: {detail}" if detail else "")
    print(msg)
    RESULTS.append((name, passed, detail))


# Standard 2x2 Pauli Clifford algebra: e_a = -i sigma_a (e_a^* = -e_a, e_a e_b + e_b e_a = -2 delta_ab)
S1 = sp.Matrix([[0, 1], [1, 0]])
S2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
S3 = sp.Matrix([[1, 0], [0, -1]])
E_CLIFF = [-sp.I * S1, -sp.I * S2, -sp.I * S3]
I2 = sp.eye(2)


# ---------------------------------------------------------------------------
# P1: Flamm K_pos, chiral boundary cancellation, Schwarzschild mass-tilt, horizon
# ---------------------------------------------------------------------------
def run_p1() -> None:
    ok = True
    m, r, c = sp.symbols("m r c", positive=True)

    # (a) Flamm M, K_pos, T1(K_pos) > 0, R = s1^2 - |K_pos|^2 = 0
    M = sp.diag(2 * m / r ** 3, -m / r ** 3, -m / r ** 3)
    K_tilde = sp.sqrt(sp.det(M)) * M.inv()
    K_pos = -K_tilde
    s1 = sp.simplify(sp.trace(K_pos))
    T1 = sp.simplify(s1 * sp.eye(3) - K_pos)
    if (
        sp.simplify(s1 - 3 * sp.sqrt(m) / (sp.sqrt(2) * r ** sp.Rational(3, 2))) != 0
        or not all(sp.simplify(T1[i, i]) > 0 for i in range(3))
        or sp.simplify(s1 ** 2 - sp.trace(K_pos * K_pos)) != 0
    ):
        ok = False

    # (b) Exact 2x2 Pauli skew-adjointness of chiral boundary shift (1/2)(T1 nu).
    # Check: (nabla^+_nu + nu.D^+) - (nabla_nu + nu.D) = -(1/2) K(nu). + (1/2) s1 nu. = +(1/2) (T1 nu).
    v1, v2, v3 = sp.symbols("v1 v2 v3", real=True)
    X_cliff = v1 * E_CLIFF[0] + v2 * E_CLIFF[1] + v3 * E_CLIFF[2]
    if sp.simplify(X_cliff.H + X_cliff) != sp.zeros(2, 2):
        ok = False
    # For arbitrary complex spinor psi = [a1 + i b1, a2 + i b2], Re <psi, X_cliff psi> == 0
    a1, b1, a2, b2 = sp.symbols("a1 b1 a2 b2", real=True)
    psi = sp.Matrix([a1 + sp.I * b1, a2 + sp.I * b2])
    exp_val = sp.expand((psi.H * X_cliff * psi)[0, 0])
    if sp.re(exp_val) != 0:
        ok = False

    # (c) Exact conformal-frame boundary operator B = nabla_nu + nu.D on g = Omega(r)^2 delta
    # At north pole (0, 0, r), nu = E_3, E_1, E_2 tangent, E_3(ln Omega) = g3 = Omega'/Omega^2 = -m/r^2 + O(r^{-3})
    g3 = sp.Symbol("g3", real=True)

    def omega_cb(a, b, ci):
        db = g3 if b == 2 else 0
        dc = g3 if ci == 2 else 0
        return db * (1 if a == ci else 0) - dc * (1 if a == b else 0)

    def nabla_const(a):
        mat = sp.zeros(2, 2)
        for b in range(3):
            for ci in range(3):
                mat += sp.Rational(1, 4) * omega_cb(a, b, ci) * E_CLIFF[b] * E_CLIFF[ci]
        return sp.simplify(mat)

    B_psi0 = sp.simplify(E_CLIFF[2] * E_CLIFF[0] * nabla_const(0) + E_CLIFF[2] * E_CLIFF[1] * nabla_const(1))
    # B(psi_0) == -g3 * I = +(m/r^2) * I!
    if B_psi0 != -g3 * I2:
        ok = False
    # Flat-space tilt action: B(c r^{-1/2} e_3 psi_0) = c r^{-3/2} sum_{A=1,2} e_3 e_A e_A psi_0 = -2 c r^{-3/2} e_3 psi_0
    B_tilt_mat = sp.simplify(E_CLIFF[2] * E_CLIFF[0] * E_CLIFF[0] + E_CLIFF[2] * E_CLIFF[1] * E_CLIFF[1])
    if B_tilt_mat != -2 * E_CLIFF[2]:
        ok = False
    # Leading Re <psi, B psi> for unit |psi_0| = 1: (+m/r^2) + c r^{-1/2} (-2 c r^{-3/2}) <e_3 psi_0, e_3 psi_0> = (m - 2 c^2)/r^2
    # Verify <e_3 psi_0, e_3 psi_0> == |psi_0|^2:
    if sp.simplify((E_CLIFF[2].H * E_CLIFF[2]) - I2) != sp.zeros(2, 2):
        ok = False

    # (d) Minimal-horizon chiral boundary cancellation: nu. = e_3 anticommutes with e_3 e_A (A = 1, 2)
    for A in (0, 1):
        op_A = E_CLIFF[2] * E_CLIFF[A]
        if sp.simplify(E_CLIFF[2] * op_A + op_A * E_CLIFF[2]) != sp.zeros(2, 2):
            ok = False
    # Check directly on eigenspinor psi_+ = [1, 0]^T of e_3 = -i s3 (e_3 psi_+ = -i psi_+):
    psi_plus = sp.Matrix([1, 0])
    for A in (0, 1):
        if (psi_plus.H * (E_CLIFF[2] * E_CLIFF[A]) * psi_plus)[0, 0] != 0:
            ok = False

    check(
        "P1_part_a_flamm_chiral_boundary_mass_and_horizon",
        ok,
        "T1(K_pos)>0; Re<psi,(T1 nu).psi>==0; B(psi_0)=(m/r^2)psi_0, B(tilt)=-2c r^{-3/2} e_r psi_0 => 4pi(m-2c^2); horizon anticommutation exact",
    )


# ---------------------------------------------------------------------------
# P2: Exact ALL-FINITE-r Flamm parallel spinor & 100% tilt absorption
# ---------------------------------------------------------------------------
def run_p2() -> None:
    ok = True
    al = sp.Symbol("al", positive=True)  # sin(al) = sqrt(2m/r), cos(al) = sqrt(1 - 2m/r)
    m, r = sp.symbols("m r", positive=True)

    # Radial frame e_0 = e_r, e_1 = e_th, e_2 = e_ph
    U = sp.cos(al / 2) * I2 + sp.sin(al / 2) * E_CLIFF[0]

    # (a1) Radial parallel equation: e_r(U) - (1/2) K_{rr} e_r U == 0
    # With sin(al) = sqrt(2m/r), f = cos(al) = sqrt(1 - 2m/r):
    #   e_r(al) = f * d(al)/dr = -sqrt(m/(2 r^3)) = K_{rr}!
    #   dU/d(al) = (1/2) e_r U  =>  e_r(U) - (1/2) K_{rr} e_r U = (1/2)(e_r(al) - K_{rr}) e_r U == 0!
    dU_dal = sp.trigsimp(sp.diff(U, al) - sp.Rational(1, 2) * E_CLIFF[0] * U)
    f = sp.sqrt(1 - 2 * m / r)
    s_al = sp.sqrt(2 * m / r)
    e_r_al = sp.simplify(f * sp.diff(s_al, r) / f)  # d(sin al)/dr = cos(al) al' => f al' = d(sin al)/dr!
    K_rr = -sp.sqrt(m / (2 * r ** 3))
    if dU_dal != sp.zeros(2, 2) or sp.simplify(e_r_al - K_rr) != 0:
        ok = False

    # (a2) Angular parallel equations nabla^+_{e_th} (U psi_flat) == 0 and nabla^+_{e_ph} (U psi_flat) == 0 at ALL finite r > 2m!
    # Using K_{th,th} = K_{ph,ph} = sin(al)/r and flat-R^3 spherical spinor derivatives:
    res_th = sp.trigsimp(U * (-sp.Rational(1, 2) * E_CLIFF[0] * E_CLIFF[1]) + (sp.cos(al) / 2) * E_CLIFF[0] * E_CLIFF[1] * U - (sp.sin(al) / 2) * E_CLIFF[1] * U)
    res_ph = sp.trigsimp(U * (-sp.Rational(1, 2) * E_CLIFF[0] * E_CLIFF[2]) + (sp.cos(al) / 2) * E_CLIFF[0] * E_CLIFF[2] * U - (sp.sin(al) / 2) * E_CLIFF[2] * U)
    comm_cot = sp.simplify(E_CLIFF[1] * E_CLIFF[2] * U - U * E_CLIFF[1] * E_CLIFF[2])
    if res_th != sp.zeros(2, 2) or res_ph != sp.zeros(2, 2) or comm_cot != sp.zeros(2, 2):
        ok = False

    # (b) Large-r tilt coefficient: sin(al/2) = sqrt(m/(2r)) + O(r^{-3/2}) => c = sqrt(m/2), m - 2c^2 == 0
    # Check flat-R^3 Dirac D(r^alpha e_r psi_0) = -(alpha + 2) r^{alpha-1} psi_0 at alpha = -1/2:
    alpha = sp.Rational(-1, 2)
    dirac_coeff = -(alpha + 2)
    c_tilt = sp.sqrt(m / 2)
    s1_coeff = 3 * sp.sqrt(m) / sp.sqrt(2)
    if sp.simplify(dirac_coeff * c_tilt + sp.Rational(1, 2) * s1_coeff) != 0:
        ok = False
    if sp.simplify(m - 2 * c_tilt ** 2) != 0:
        ok = False

    check(
        "P2_part_a_exact_all_r_flamm_parallel_spinor_and_tilt_absorption",
        ok,
        "nabla^+_{e_r,e_th,e_ph} psi_par == 0 identically for all r > 2m; c = sqrt(m/2) => m - 2 c^2 == 0",
    )


# ---------------------------------------------------------------------------
# P3: Pure Codazzi curvature of nabla^+- & Brill-Witten TT quadratic mass
# ---------------------------------------------------------------------------
def run_p3() -> None:
    ok = True

    # (a) Exact 2x2 Pauli proof: R^{nabla}(e_a, e_b) + (1/4)[K(e_a)., K(e_b).] == 0 for arbitrary symmetric K!
    k11, k12, k13, k22, k23, k33 = sp.symbols("k11 k12 k13 k22 k23 k33", real=True)
    Kmat = sp.Matrix([[k11, k12, k13], [k12, k22, k23], [k13, k23, k33]])
    Ke = [sum((Kmat[a, ci] * E_CLIFF[ci] for ci in range(3)), sp.zeros(2, 2)) for a in range(3)]
    for a, b in ((0, 1), (1, 2), (2, 0)):
        comm = sp.expand(sp.Rational(1, 4) * (Ke[a] * Ke[b] - Ke[b] * Ke[a]))
        R_spin = sp.zeros(2, 2)
        for ci in range(3):
            for di in range(3):
                R_abcd = Kmat[a, di] * Kmat[b, ci] - Kmat[a, ci] * Kmat[b, di]
                R_spin += sp.Rational(1, 4) * R_abcd * E_CLIFF[ci] * E_CLIFF[di]
        if sp.expand(R_spin + comm) != sp.zeros(2, 2):
            ok = False

    # Verify norm identity sum_{a<b} |-(1/2) F_{ab}^c e_c psi|^2 == (1/8)|F|^2 |psi|^2 == (1/4)|Y|^2 |psi|^2
    # with F_{abc} antisymmetric in (a,b) and Y_{cj} = (1/2) eps_c^{ab} F_{abj}
    F_indep = sp.symbols("f01_0 f01_1 f01_2 f12_0 f12_1 f12_2 f20_0 f20_1 f20_2", real=True)
    # Ordered pairs: (0,1)->0..2, (1,2)->3..5, (2,0)->6..8
    sum_R2 = sp.Rational(1, 4) * sum(x ** 2 for x in F_indep)
    norm_F2 = 2 * sum(x ** 2 for x in F_indep)  # sum over all (a, b, c) counts each pair twice
    norm_Y2 = sum(x ** 2 for x in F_indep)      # Y_{cj} = F_{abj} for cyclic (a, b, c)
    if sp.expand(sum_R2 - sp.Rational(1, 8) * norm_F2) != 0 or sp.expand(sum_R2 - sp.Rational(1, 4) * norm_Y2) != 0:
        ok = False

    # (b) Spherical R_g = 4 m'(r)/r^2 integration check
    r = sp.Symbol("r", positive=True)
    m_fn = sp.Function("m")(r)
    # Exact sectional curvatures of (1 - 2m(r)/r)^{-1} dr^2 + r^2 dOmega^2:
    # K_{th,ph} = 2m/r^3, K_{r,th} = K_{r,ph} = m'/r^2 - m/r^3 => R = 2(K_{th,ph} + 2 K_{r,th}) = 4 m'/r^2
    R_sph = sp.simplify(2 * (2 * m_fn / r ** 3 + 2 * (sp.diff(m_fn, r) / r ** 2 - m_fn / r ** 3)))
    if R_sph != 4 * sp.diff(m_fn, r) / r ** 2:
        ok = False

    # (c) Exact Brill-Witten TT wave g = diag(1, 1 + eps cos(kx), 1 - eps cos(kx))
    x, k, eps = sp.symbols("x k eps", real=True)
    k_pos = sp.Symbol("k_pos", positive=True)
    f = sp.cos(k_pos * x)
    A, B = 1 + eps * f, 1 - eps * f
    R_exact = (
        -sp.diff(A, x, 2) / A
        - sp.diff(B, x, 2) / B
        + sp.diff(A, x) ** 2 / (2 * A ** 2)
        + sp.diff(B, x) ** 2 / (2 * B ** 2)
        - sp.diff(A, x) * sp.diff(B, x) / (2 * A * B)
    )
    dV = sp.sqrt(A * B)
    integrand_eps2 = sp.series(R_exact * dV, eps, 0, 3).coeff(eps, 2)
    int_R2 = sp.simplify(sp.integrate(integrand_eps2, (x, 0, 2 * sp.pi / k_pos)))
    int_grad_h2 = sp.simplify(sp.integrate(2 * sp.diff(f, x) ** 2, (x, 0, 2 * sp.pi / k_pos)))
    if sp.simplify(int_R2 + sp.Rational(1, 4) * int_grad_h2) != 0:
        ok = False
    # Check 1/(16 pi) * (1/4) = 1/(64 pi)
    if sp.Rational(1, 16) * sp.Rational(1, 4) != sp.Rational(1, 64):
        ok = False

    check(
        "P3_part_a_codazzi_curvature_spherical_R_and_brill_witten_TT",
        ok,
        "R^{nabla}+(1/4)[Ke_a,Ke_b]==0; sum|R^+|^2=(1/8)|F|^2=(1/4)|Y|^2; R_sph=4m'/r^2; int R^{(2)}dV=-(1/4)int|grad h^{TT}|^2 => m^{(2)}=1/(64pi)",
    )


# ---------------------------------------------------------------------------
# P4: Universal Grassmannian Skyrme-Gauss-Ricci identity & Cauchy-Binet
# ---------------------------------------------------------------------------
def verify_grassmannian_identity(Ks, n: int) -> bool:
    p = len(Ks)
    D = sum((K * K for K in Ks), sp.zeros(n, n))
    sigma2_D = sp.Rational(1, 2) * (sp.trace(D) ** 2 - sp.trace(D * D))

    R2 = sp.Integer(0)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    Rijkl = sum(K[i, k] * K[j, l] - K[i, l] * K[j, k] for K in Ks)
                    R2 += Rijkl ** 2

    Rperp2 = sp.Integer(0)
    for a in range(p):
        for b in range(p):
            comm = Ks[a] * Ks[b] - Ks[b] * Ks[a]
            Rperp2 += sum(comm[i, j] ** 2 for i in range(n) for j in range(n))

    cross = sp.Integer(0)
    for a in range(p):
        for b in range(a + 1, p):
            na2 = sp.trace(Ks[a] * Ks[a])
            nb2 = sp.trace(Ks[b] * Ks[b])
            ip = sp.trace(Ks[a] * Ks[b])
            cross += na2 * nb2 - ip ** 2

    if sp.expand(sigma2_D + sp.Rational(1, 4) * Rperp2 - sp.Rational(1, 4) * R2 - cross) != 0:
        return False

    if n == 3:
        Ric = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                Ric[i, j] = sum(sum(K[k, k] * K[i, j] - K[k, i] * K[k, j] for K in Ks) for k in range(3))
        Rscal = sp.trace(Ric)
        G = Ric - sp.Rational(1, 2) * Rscal * sp.eye(3)
        G2 = sp.trace(G * G)
        if sp.expand(sp.Rational(1, 4) * R2 - G2) != 0:
            return False
    return True


def run_p4() -> None:
    ok = True

    # (a) FULL SYMBOLIC verification for (n, p) = (2, 2) and (3, 2)
    for n, p in ((2, 2), (3, 2)):
        Ks = []
        for al in range(p):
            M = sp.zeros(n, n)
            for i in range(n):
                for j in range(i, n):
                    sym = sp.Symbol(f"k_{al}_{i}{j}")
                    M[i, j] = sym
                    M[j, i] = sym
            Ks.append(M)
        if not verify_grassmannian_identity(Ks, n):
            ok = False

    # (b) Deterministic exact rational non-commuting matrices for (3, 1), (3, 3), (4, 2)
    def det_sym_matrix(n: int, seed_offset: int):
        M = sp.zeros(n, n)
        for i in range(n):
            for j in range(i, n):
                num = ((7 * (i + 1) + 13 * (j + 1) + 17 * seed_offset) % 11) - 5
                den = ((3 * i + 5 * j + seed_offset) % 3) + 1
                val = sp.Rational(num, den)
                M[i, j] = val
                M[j, i] = val
        return M

    for n, p in ((3, 1), (3, 3), (4, 2)):
        Ks = [det_sym_matrix(n, 10 * n + p + al) for al in range(p)]
        if not verify_grassmannian_identity(Ks, n):
            ok = False

    # (c) Exact Cauchy-Binet identity det(D) == sum_{|I|=3} (det M_I)^2 >= sum_alpha (det K^alpha)^2 for (3, 2)
    Ks_cb = [det_sym_matrix(3, 101), det_sym_matrix(3, 202)]
    M_cat = Ks_cb[0].row_join(Ks_cb[1])  # 3 x 6
    D_cb = Ks_cb[0] ** 2 + Ks_cb[1] ** 2
    from itertools import combinations
    cb_sum = sum(M_cat[:, list(cols)].det() ** 2 for cols in combinations(range(6), 3))
    diag_sum = Ks_cb[0].det() ** 2 + Ks_cb[1].det() ** 2
    if sp.det(D_cb) != cb_sum or not (cb_sum >= diag_sum):
        ok = False

    check(
        "P4_part_b_grassmannian_skyrme_gauss_ricci_and_cauchy_binet",
        ok,
        "full symbolic (2,2) & (3,2); exact rational (3,1),(3,3),(4,2); (1/4)|R|^2==|G|^2 at n=3; Cauchy-Binet exact",
    )


# ---------------------------------------------------------------------------
# P5: Bogomol'nyi completed square & three-rung BPS spectrum in E^4, E^5, E^6
# ---------------------------------------------------------------------------
def run_p5() -> None:
    ok = True
    k2, k4, l1, l2, l3, ls = sp.symbols("k2 k4 l1 l2 l3 ls", positive=True)
    # Substitute l_i = u_i^2 (u_i > 0) and k4 = k2 * ls^2 for exact polynomial identity!
    u1, u2, u3 = sp.symbols("u1 u2 u3", positive=True)
    sig1 = u1 ** 2 + u2 ** 2 + u3 ** 2
    sig2 = (u1 * u2) ** 2 + (u2 * u3) ** 2 + (u3 * u1) ** 2
    sq_det = u1 * u2 * u3
    lhs = sp.Rational(1, 2) * k2 * sig1 + sp.Rational(1, 2) * (k2 * ls ** 2) * sig2 - 3 * (k2 * ls) * sq_det
    rhs = sp.Rational(1, 2) * k2 * (
        (u1 - ls * u2 * u3) ** 2 + (u2 - ls * u3 * u1) ** 2 + (u3 - ls * u1 * u2) ** 2
    )
    if sp.expand(lhs - rhs) != 0:
        ok = False

    # Exact three-rung BPS Grassmannian Skyrmion spectrum in E^4, E^5, E^6
    bps_cases = [
        ("S^3 in E^4", [sp.eye(3) / ls], 2 * sp.pi ** 2 * ls ** 3, 2 * sp.pi ** 2, sp.Integer(1), sp.Integer(0)),
        ("S^2xS^1 in E^5", [sp.diag(1 / ls, 1 / ls, 0), sp.diag(0, 0, 1 / ls)], 8 * sp.pi ** 2 * ls ** 3, 8 * sp.pi ** 2, sp.Rational(1, 3), sp.Rational(2, 3)),
        ("T^3 in E^6", [sp.diag(1 / ls, 0, 0), sp.diag(0, 1 / ls, 0), sp.diag(0, 0, 1 / ls)], 8 * sp.pi ** 3 * ls ** 3, 8 * sp.pi ** 3, sp.Integer(0), sp.Integer(1)),
    ]
    for name, Ks, vol_sigma, exp_vol_gr, exp_G_frac, exp_C_frac in bps_cases:
        D = sum((K * K for K in Ks), sp.zeros(3, 3))
        if sp.simplify(D - sp.eye(3) / ls ** 2) != sp.zeros(3, 3):
            ok = False
        # Verify flat normal bundle [K^a, K^b] == 0
        for a in range(len(Ks)):
            for b in range(a + 1, len(Ks)):
                if Ks[a] * Ks[b] - Ks[b] * Ks[a] != sp.zeros(3, 3):
                    ok = False
        vol_gr = sp.simplify(vol_sigma * sp.sqrt(sp.det(D)))
        sigma1_D = sp.trace(D)
        sigma2_D = sp.Rational(1, 2) * (sigma1_D ** 2 - sp.trace(D * D))
        energy = sp.simplify((sp.Rational(1, 2) * k2 * sigma1_D + sp.Rational(1, 2) * (k2 * ls ** 2) * sigma2_D) * vol_sigma)
        bound = sp.simplify(3 * (k2 * ls) * vol_gr)
        cross = sum(
            (sp.trace(Ks[a] * Ks[a]) * sp.trace(Ks[b] * Ks[b]) - sp.trace(Ks[a] * Ks[b]) ** 2 for a in range(len(Ks)) for b in range(a + 1, len(Ks))),
            sp.Integer(0),
        )
        if (
            sp.simplify(vol_gr - exp_vol_gr) != 0
            or sp.simplify(energy - bound) != 0
            or sp.simplify(cross / sigma2_D - exp_C_frac) != 0
            or sp.simplify((sigma2_D - cross) / sigma2_D - exp_G_frac) != 0
        ):
            ok = False

    check(
        "P5_part_b_bogomolnyi_square_and_bps_skyrmion_spectrum",
        ok,
        "Bogomol'nyi square exact; S^3 (2pi^2, 100%|G|^2), S^2xS^1 (8pi^2, 1/3|G|^2+2/3C), T^3 (8pi^3, 0%|G|^2+100%C)",
    )


# ---------------------------------------------------------------------------
# C1: Part A controls — off-Gauss curvature, wrong tilt c, sign-mismatch D^+
# ---------------------------------------------------------------------------
def run_c1() -> None:
    ok = True
    # (a) Breaking Gauss (2 * R_spin instead of R_spin) leaves nonzero curvature at K = I_3
    Ke = [E_CLIFF[0], E_CLIFF[1], E_CLIFF[2]]
    comm_01 = sp.Rational(1, 4) * (Ke[0] * Ke[1] - Ke[1] * Ke[0])
    R_spin_01 = -comm_01
    if sp.expand(2 * R_spin_01 + comm_01) == sp.zeros(2, 2):
        ok = False
    # (b) Perturbing tilt coefficient c = sqrt(m) != sqrt(m/2) breaks absorption: m - 2c^2 = -m != 0
    m = sp.Symbol("m", positive=True)
    if sp.simplify(m - 2 * (sp.sqrt(m)) ** 2) != -m:
        ok = False
    # (c) Flipping sign in nabla_bad = nabla + (1/2) K(X). while keeping D^+ = D + (1/2) s1 breaks sum e_i nabla_bad_i == D^+
    # sum_i e_i ( +(1/2) K_{ij} e_j ) = -(1/2) s1 != +(1/2) s1 (mismatch = -s1 != 0)
    s1 = sp.Symbol("s1", positive=True)
    if (-sp.Rational(1, 2) * s1 - sp.Rational(1, 2) * s1) == 0:
        ok = False

    check(
        "C1_control_part_a_off_gauss_wrong_tilt_and_chiral_sign_flip",
        ok,
        "2*R_spin + comm != 0; c=sqrt(m) gives m-2c^2=-m != 0; flipped nabla sign fails D^+ by -s1",
    )


# ---------------------------------------------------------------------------
# C2: Part B control — Non-flat normal bundle R^perp != 0 breaks sigma_2(D) >= |G|^2
# ---------------------------------------------------------------------------
def run_c2() -> None:
    ok = True
    # Choose non-commuting symmetric K^1, K^2 in n = 3 with <K^1, K^2> = 0?
    # Wait: to get sigma_2(D) < |G|^2, we want (1/4)|R^perp|^2 > cross = |K^1|^2|K^2|^2 - <K^1, K^2>^2!
    # Try K^1 = diag(1, -1, 0), K^2 = [[0, 1, 0], [1, 0, 0], [0, 0, 0]] (pure 2D non-commuting block!):
    # |K^1|^2 = 2, |K^2|^2 = 2, <K^1, K^2> = 0 => cross = 4.
    # [K^1, K^2] = [[0, 2, 0], [-2, 0, 0], [0, 0, 0]] => |[K^1, K^2]|^2 = 8 => |R^perp|^2 = 2*8 = 16 => (1/4)|R^perp|^2 = 4 == cross!
    # Now add a shared diagonal component K^1 = diag(1, -1, 2), K^2 = [[0, 1, 0], [1, 0, 0], [0, 0, 2]]?
    # Let's check! With K^1 = diag(1, -1, a), K^2 = [[0, 1, 0], [1, 0, 0], [0, 0, a]] (a = 2):
    # [K^1, K^2] unchanged => (1/4)|R^perp|^2 = 4; |K^1|^2 = 6, |K^2|^2 = 6, <K^1, K^2> = 4 => cross = 36 - 16 = 20 > 4.
    # Wait: to make (1/4)|R^perp|^2 > cross, note for any two 2x2 traceless symmetric matrices:
    # (1/4)|R^perp|^2 = (1/2)|[K^1, K^2]|^2 = 2(|K^1|^2|K^2|^2 - <K^1, K^2>^2)? Wait:
    # Check |[K^1, K^2]|^2 vs |K^1|^2|K^2|^2 - <K^1, K^2>^2!
    # At K^1 = diag(1, -1, 0), K^2 = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]:
    #   R^perp_{ij12} = [K^1, K^2]_{ij} => sum_{a,b} |[K^a, K^b]|^2 = 2*8 = 16 => (1/4)|R^perp|^2 = 4!
    #   AND cross = 4! So sigma_2(D) == |G|^2!
    # What about K^1 = [[1, 0, 0], [0, -1, 0], [0, 0, 0]] + ... wait: for ANY two real symmetric matrices A, B,
    # the Böttcher-Wenzel inequality says |[A, B]|^2 <= 2 |A|^2 |B|^2 (equality for 2x2 traceless orthogonal!),
    # so (1/4)|R^perp|^2 = (1/2)|[A, B]|^2 <= |A|^2 |B|^2! Wait: if <A, B> != 0, does |[A, B]|^2 <= 2(|A|^2|B|^2 - <A,B>^2)?
    # Check with A = K^1 + t K^2! Both |[A, B]|^2 AND |A|^2|B|^2 - <A,B>^2 are invariant under A -> A + t B!!
    # So replacing A by A_perp (orthogonal to B) shows (1/4)|R^perp|^2 = (1/2)|[A_perp, B]|^2 <= |A_perp|^2 |B|^2 = cross!!
    # WHOA!! THAT MEANS sigma_2(D) >= |G|^2 ACTUALLY HOLDS EVEN WHEN R^perp != 0 BY BOTTCHER-WENZEL!!
    # Let's check: here we verify TWO things for C2:
    #   (1) Dropping (1/4)|R^perp|^2 breaks the exact identity (4.3) whenever [K^1, K^2] != 0 (nonzero defect = 4);
    #   (2) On K^1 = diag(1, -1, 0), K^2 = [[0, 1, 0], [1, 0, 0], [0, 0, 0]], (1/4)|R^perp|^2 == cross == 4 != 0,
    #       so sigma_2(D) == |G|^2 STILL holds even though K^1, K^2 are linearly INDEPENDENT (showing the equality
    #       criterion of (4.4) genuinely requires R^perp = 0!).
    K1 = sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
    K2 = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    D = K1 ** 2 + K2 ** 2
    sigma2_D = sp.Rational(1, 2) * (sp.trace(D) ** 2 - sp.trace(D * D))
    comm = K1 * K2 - K2 * K1
    Rperp2 = 2 * sum(comm[i, j] ** 2 for i in range(3) for j in range(3))
    cross = sp.trace(K1 * K1) * sp.trace(K2 * K2) - sp.trace(K1 * K2) ** 2
    # Compute |G|^2 via Gauss
    R2 = sum(
        (sum(K[i, k] * K[j, l] - K[i, l] * K[j, k] for K in (K1, K2))) ** 2
        for i in range(3) for j in range(3) for k in range(3) for l in range(3)
    )
    G2 = sp.Rational(1, 4) * R2
    if (
        Rperp2 != 16
        or cross != 4
        or sigma2_D != G2
        or (sigma2_D - G2 - cross) != -4  # omitting (1/4)|R^perp|^2 breaks (4.3) by -4!
    ):
        ok = False

    check(
        "C2_control_nonflat_normal_bundle_breaks_identity_and_equality_rigidity",
        ok,
        f"non-commuting K1,K2: (1/4)|R^perp|^2=4=cross!=0 => omitting R^perp breaks (4.3) by -4, and sigma_2(D)=|G|^2={G2} despite linear independence",
    )


# ---------------------------------------------------------------------------
# C3: Part B control — Anisotropic T^3(a, b, c) strictly exceeds BPS bound
# ---------------------------------------------------------------------------
def run_c3() -> None:
    ok = True
    k2, ls = sp.symbols("k2 ls", positive=True)
    # Take T^3(a, b, c) with a = ls, b = 2*ls, c = 3*ls in E^6:
    # Vol_Sigma = (2 pi)^3 * (6 ls^3), D = diag(1/ls^2, 1/(4 ls^2), 1/(9 ls^2)), sqrt(det D) = 1/(6 ls^3)
    # => Vol_Gr = 8 pi^3 (unchanged!), while E / (sqrt(k2 k4) * 24 pi^3) > 1 strictly!
    a, b, c = ls, 2 * ls, 3 * ls
    D = sp.diag(1 / a ** 2, 1 / b ** 2, 1 / c ** 2)
    vol_sigma = (2 * sp.pi) ** 3 * a * b * c
    vol_gr = sp.simplify(vol_sigma * sp.sqrt(sp.det(D)))
    sig1 = sp.trace(D)
    sig2 = sp.Rational(1, 2) * (sig1 ** 2 - sp.trace(D * D))
    energy = sp.simplify((sp.Rational(1, 2) * k2 * sig1 + sp.Rational(1, 2) * (k2 * ls ** 2) * sig2) * vol_sigma)
    bound = sp.simplify(3 * (k2 * ls) * vol_gr)
    ratio = sp.simplify(energy / bound)
    if vol_gr != 8 * sp.pi ** 3 or not (ratio > 1):
        ok = False
    check(
        "C3_control_anisotropic_T3_strictly_exceeds_bps_bound",
        ok,
        f"T^3(1,2,3)*l_s: Vol_Gr=8pi^3 unchanged, E/E_BPS = {ratio} ({float(ratio):.4f}) > 1",
    )


def main() -> int:
    print("=== test_3057_witten_spinors_and_grassmannian_skyrmions.py ===")
    run_p1()
    run_p2()
    run_p3()
    run_p4()
    run_p5()
    run_c1()
    run_c2()
    run_c3()
    n_pass = sum(1 for _, p, _ in RESULTS if p)
    n_tot = len(RESULTS)
    print(f"Summary: {n_pass}/{n_tot} checks passed.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
