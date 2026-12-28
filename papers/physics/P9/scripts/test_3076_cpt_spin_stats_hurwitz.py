#!/usr/bin/env python3
"""
test_3076_cpt_spin_stats_hurwitz.py

Exact symbolic and algebraic verification for Paper P9: CPT and spin-statistics
as real rotations of E^4, exact with the UV wall (leaf-frame step and Hurwitz
lattice W(F_4)).

Conventions:
  - Flat Euclidean four-space E^4 with metric delta_{mu nu} (index 3 is x_4,
    the advance direction).
  - Hermitian Euclidean gamma matrices {gamma_mu, gamma_nu} = 2 delta_{mu nu} I_4
    in the chiral basis: gamma_j = [[0, -i sigma_j], [i sigma_j, 0]],
    gamma_4 = [[0, I_2], [I_2, 0]], gamma_5 = gamma_1 gamma_2 gamma_3 gamma_4
    = diag(I_2, -I_2), P_L = (I_4 + gamma_5)/2, P_R = (I_4 - gamma_5)/2.
  - Hurwitz lattice D_4 root set: the 24 unit-norm roots (+-e_a +-e_b)/sqrt(2),
    point group W(F_4) of order 1152.

Pre-registered claims (before execution):
  P1 [E4, exact] Connected Spin(4) paths to -I_4:
     Symbolically in phi, U_pm(phi) = exp((phi/2) gamma_1 gamma_4) exp(+-(phi/2) gamma_2 gamma_3)
     are unitary with det = 1, implement SO(4) rotations R_{14}(phi) R_{23}(+-phi)
     on gamma_mu, satisfy U_+(pi) == +gamma_5, U_-(pi) == -gamma_5,
     U_+(pi) U_-(pi) == -I_4 (2 pi spin-statistics sign), and
     U_pm(pi) gamma_mu U_pm(pi)^{-1} == -gamma_mu for all mu = 1..4.
  P2 [E4/OS, exact] Symbolic Dirac reflection-positivity kernel & chirality swap:
     gamma_4 P_L gamma_4 == P_R; N = gamma_4 (-i gamma_j p_j + m) satisfies
     N^2 == (|p|^2 + m^2) I_4 and tr(N) == 0 symbolically in (p_1, p_2, p_3, m);
     the forward kernel 2 omega R(+) = omega I_4 + N has exact characteristic
     polynomial lambda^2 (lambda - 2 omega)^2 (spectrum {0,0,2w,2w} >= 0),
     the backward kernel has lambda^2 (lambda + 2 omega)^2 ({-2w,-2w,0,0} <= 0),
     and P_L R(+) P_R + P_R R(+) P_L == (m / (2 omega)) gamma_4.
  P3 [E4/OS, exact] Convention-independent OS spin-statistics sign-product theorem:
     For any antilinear involution Theta(psi)=alpha psi_bar g4, Theta(psi_bar)=beta g4 psi
     with Theta^2=+1 (so alpha beta = +1 for real alpha != 0), the product of particle
     and antiparticle reflected traces eliminates alpha identically:
     Dirac gives -4 eps_stat e^{-4 w t} > 0 iff eps_stat = -1 (Fermi anticommutation),
     while a complex scalar gives +eps_stat e^{-4 w t}/(4 w^2) > 0 iff eps_stat = +1 (Bose).
  P4 [E4, exact] Exact -I_4 CPT invariance on the 24-bond Hurwitz lattice & W(F_4):
     (a) The 24 D_4 roots are closed under e -> -e, so the exact 24-bond Hurwitz
         scalar propagator and Wilson-Dirac momentum operator D_W(k) satisfy
         D_W(-k) == gamma_5 D_W(k) gamma_5^{-1} identically for arbitrary symbolic
         4-momentum (k_1, k_2, k_3, k_4), mass m, and Wilson parameter r.
     (b) Because -I_4 in W(F_4) acts as -1 on R^4, every odd-rank invariant tensor
         count N_{2m+1}(W(F_4)) = (1/|W(F_4)|) sum_{g in W(F_4)} (tr g)^{2m+1} == 0
         identically for m = 0, 1, 2, 3 (forbidding all CPT-odd SME operators).
  P5 [E4, exact] Closed-leaf S^4(ell) conformal CPT lift in SO(5):
     Under stereographic projection X in E^4 -> Y in S^4(ell) subset R^5, the
     conformal CPT map Psi_CPT = Theta_inv o P_0 (where P_0 flips spatial signs
     and Theta_inv inverts through radius ell) lifts symbolically to
     Y -> diag(+1, -1, -1, -1, -1) Y in SO(5) (det = +1) and preserves |Y_1 - Y_2|^2
     identically for arbitrary symbolic points X_1, X_2 in E^4.

Registered negative controls (must fail as specified):
  C1 [control] In 3D, total inversion -I_3 has det(-I_3) = -1 (not in SO(3)),
     and in 4D the quarter-turn U_+(pi/2) does not invert gamma_mu.
  C2 [control] Backward Dirac pole R(-) has negative trace -4 omega < 0 and
     negative eigenvalues {-2w, -2w, 0, 0}, violating OS reflection positivity.
  C3 [control] Breaking -I_4 bond symmetry on the Hurwitz lattice (assigning
     asymmetric weight (1 + eps) to +e_1-forward roots vs (1 - eps) to -e_1 roots)
     breaks gamma_5 D(-k) gamma_5^{-1} == D(k) at O(eps).

Self-contained; runs under `python3 -I`. Exact symbolic (SymPy) arithmetic;
no `nsimplify`.
"""
import itertools
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def build_gammas():
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)
    Z2 = sp.zeros(2, 2)

    def blk(A, B, C, D):
        return sp.Matrix([[A, B], [C, D]])

    g1 = blk(Z2, -sp.I * s1, sp.I * s1, Z2)
    g2 = blk(Z2, -sp.I * s2, sp.I * s2, Z2)
    g3 = blk(Z2, -sp.I * s3, sp.I * s3, Z2)
    g4 = blk(Z2, I2, I2, Z2)
    gs = [g1, g2, g3, g4]
    g5 = g1 * g2 * g3 * g4
    I4 = sp.eye(4)
    PL = (I4 + g5) / 2
    PR = (I4 - g5) / 2
    return gs, g5, I4, PL, PR


def generate_wf4():
    """Generate the 1152 integer/half-integer orthogonal matrices of W(F_4) exactly."""
    # Start from W(B_4) (384 signed permutation matrices) and close with s = I - J/2
    wb4 = []
    for perm in itertools.permutations(range(4)):
        for signs in itertools.product((-1, 1), repeat=4):
            M = [[0] * 4 for _ in range(4)]
            for r in range(4):
                M[r][perm[r]] = signs[r] * 2  # store 2*M as integer tuples for exact hashing
            wb4.append(tuple(tuple(row) for row in M))

    def mul2(A, B):
        return tuple(
            tuple(sum(A[i][k] * B[k][j] for k in range(4)) // 2 for j in range(4))
            for i in range(4)
        )

    # 2 * s = 2 I - J has entries +1 on diag, -1 off diag
    s2 = tuple(tuple(1 if i == j else -1 for j in range(4)) for i in range(4))
    group = set(wb4)
    queue = list(wb4)
    while queue:
        g = queue.pop()
        h = mul2(s2, g)
        if h not in group:
            group.add(h)
            queue.append(h)
        h2 = mul2(g, s2)
        if h2 not in group:
            group.add(h2)
            queue.append(h2)
    return group


def main():
    print("=" * 80)
    print("TEST 3076: CPT & SPIN-STATISTICS IN E^4, DIRAC RP, HURWITZ W(F_4), SO(5) LIFT")
    print("=" * 80)

    gs, g5, I4, PL, PR = build_gammas()
    g1, g2, g3, g4 = gs

    # =========================================================================
    # P1: Exact symbolic Spin(4) path U_pm(phi)
    # =========================================================================
    phi = sp.Symbol("phi", real=True)
    g14 = g1 * g4
    g23 = g2 * g3
    # Verify (g14)^2 = -I, (g23)^2 = -I, [g14, g23] = 0
    gen_ok = (g14 * g14 == -I4) and (g23 * g23 == -I4) and (g14 * g23 == g23 * g14)
    U_plus = (sp.cos(phi / 2) * I4 + sp.sin(phi / 2) * g14) * (sp.cos(phi / 2) * I4 + sp.sin(phi / 2) * g23)
    U_minus = (sp.cos(phi / 2) * I4 + sp.sin(phi / 2) * g14) * (sp.cos(phi / 2) * I4 - sp.sin(phi / 2) * g23)
    unitary_ok = (U_plus * U_plus.H).applyfunc(sp.trigsimp) == I4 and sp.trigsimp(U_plus.det()) == 1

    # Verify exact SO(4) vector action R_act[mu, nu] = (1/4) Tr(U g_mu U^dag g_nu)
    R_act = sp.Matrix(4, 4, lambda mu, nu: sp.trigsimp((U_plus * gs[mu] * U_plus.H * gs[nu]).trace() / 4))
    so4_ok = (R_act.T * R_act).applyfunc(sp.trigsimp) == I4 and sp.trigsimp(R_act.det()) == 1
    so4_pi_ok = R_act.subs(phi, sp.pi) == -I4

    Up_pi = U_plus.subs(phi, sp.pi)
    Um_pi = U_minus.subs(phi, sp.pi)
    inv_ok = all(Up_pi * gs[mu] * Up_pi.H == -gs[mu] for mu in range(4))

    check("P1 [E4, exact] Spin(4) paths U_pm(phi) give SO(4) rotation to -I_4, U_+(pi)=+g5, U_-(pi)=-g5, U_+(pi)U_-(pi)=-I_4",
          gen_ok and unitary_ok and so4_ok and so4_pi_ok
          and Up_pi == g5 and Um_pi == -g5 and Up_pi * Um_pi == -I4 and inv_ok,
          "U_+(pi)=+g5, U_-(pi)=-g5, U_+(pi)U_-(pi)=-I_4, R(pi)=-I_4 exact symbolically")

    # =========================================================================
    # P2: Symbolic Dirac OS reflection-positivity kernel & chirality swap
    # =========================================================================
    p1, p2, p3, m, om = sp.symbols("p1 p2 p3 m om", real=True)
    # Use om^2 = p1^2 + p2^2 + p3^2 + m^2
    p2_sq = p1**2 + p2**2 + p3**2
    N_op = g4 * (-sp.I * (p1 * g1 + p2 * g2 + p3 * g3) + m * I4)
    N_sq = (N_op * N_op).applyfunc(sp.expand)
    N_sq_ok = N_sq == (p2_sq + m**2) * I4 and N_op.trace() == 0
    # Forward kernel K_f = om I_4 + N_op; backward K_b = -om I_4 + N_op
    lam = sp.Symbol("lam")
    sub_om = {p1**2: om**2 - p2**2 - p3**2 - m**2}
    cp_f = sp.expand(((om * I4 + N_op) - lam * I4).det()).subs(sub_om)
    cp_b = sp.expand(((-om * I4 + N_op) - lam * I4).det()).subs(sub_om)
    want_f = sp.expand(lam**2 * (lam - 2 * om)**2)
    want_b = sp.expand(lam**2 * (lam + 2 * om)**2)
    # Off-diagonal chirality coupling of R(+) = (om I + N) / (2 om)
    R_fwd = (om * I4 + N_op) / (2 * om)
    off_diag = (PL * R_fwd * PR + PR * R_fwd * PL).applyfunc(sp.simplify)
    swap_ok = (g4 * PL * g4 == PR) and (g4 * PR * g4 == PL) and (off_diag == (m / (2 * om)) * g4)

    check("P2 [E4/OS, exact] g4 P_L g4 = P_R; N^2 = om^2 I_4; forward charpoly lam^2(lam-2w)^2; off-diag = (m/2w) g4",
          N_sq_ok and sp.expand(cp_f - want_f) == 0 and sp.expand(cp_b - want_b) == 0 and swap_ok,
          "forward eigs {0,0,2w,2w} >= 0, backward {-2w,-2w,0,0} <= 0, off-diag == (m/2w) g4")

    # =========================================================================
    # P3: Convention-independent OS spin-statistics sign-product theorem
    # =========================================================================
    # Under any antilinear OS reflection Theta(psi(x)) = alpha * psi_bar(theta x) g4,
    # Theta(psi_bar(x)) = beta * g4 psi(theta x) with Theta^2 = +1 => alpha^* beta = +1
    # (so for real alpha != 0, beta = 1/alpha has the SAME sign as alpha):
    #   Particle norm:     <Theta(F) F> = alpha * eps_stat * f^dag [S_E(+2t) g4] f
    #   Antiparticle norm: <Theta(G) G> = (1/alpha) * g^dag [g4 S_E(-2t)] g
    # Exact contour residues of S_E(x) = int (dp4/2pi) e^{i p4 t} (-i p4 g4 - i p.g + m)/(p4^2 + om^2):
    t_pos, om_p, alpha, eps_stat = sp.symbols("t_pos om_p alpha eps_stat", real=True)
    t_pos = sp.Symbol("t_pos", positive=True)
    om_p = sp.Symbol("om_p", positive=True)
    alpha = sp.Symbol("alpha", nonzero=True, real=True)
    # Upper half-plane pole p4 = +i om for +2t > 0:
    S_pos = sp.simplify(sp.I * (sp.exp(-2 * om_p * t_pos) * (om_p * g4 - sp.I * (p1 * g1 + p2 * g2 + p3 * g3) + m * I4)) / (2 * sp.I * om_p))
    # Lower half-plane pole p4 = -i om for -2t < 0 (clockwise factor -i):
    S_neg = sp.simplify(-sp.I * (sp.exp(-2 * om_p * t_pos) * (-om_p * g4 - sp.I * (p1 * g1 + p2 * g2 + p3 * g3) + m * I4)) / (-2 * sp.I * om_p))
    # Kernel traces (summing over an orthonormal spinor basis gives exact sector sign):
    tr_particle_kernel = sp.simplify((S_pos * g4).trace())      # == +2 e^{-2 w t} > 0
    tr_antiparticle_kernel = sp.simplify((g4 * S_neg).trace())  # == -2 e^{-2 w t} < 0
    # Product of particle and antiparticle OS traces: alpha cancels identically!
    dirac_prod = sp.simplify((alpha * eps_stat * tr_particle_kernel) * ((1 / alpha) * tr_antiparticle_kernel))
    # For a complex scalar, G_E(+2t) = G_E(-2t) = e^{-2 w t}/(2 w) is EVEN in t:
    G_pos = sp.exp(-2 * om_p * t_pos) / (2 * om_p)
    G_neg = sp.exp(-2 * om_p * t_pos) / (2 * om_p)
    scalar_prod = sp.simplify((alpha * eps_stat * G_pos) * ((1 / alpha) * G_neg))
    # Verify exact eigenvalues of S_pos * g4 are >= 0 and g4 * S_neg are <= 0 via characteristic poly:
    sub_omp = {p1**2: om_p**2 - p2**2 - p3**2 - m**2}
    cp_Sp = sp.expand(((2 * om_p * sp.exp(2 * om_p * t_pos) * S_pos * g4) - lam * I4).det()).subs(sub_omp)
    cp_Sn = sp.expand(((2 * om_p * sp.exp(2 * om_p * t_pos) * g4 * S_neg) - lam * I4).det()).subs(sub_omp)
    want_Sp = sp.expand(lam**2 * (lam - 2 * om_p)**2)
    want_Sn = sp.expand(lam**2 * (lam + 2 * om_p)**2)
    # Simultaneous positivity of particle & antiparticle norms requires product > 0:
    #   Dirac:  dirac_prod  = -4 eps_stat e^{-4 w t} > 0  <=>  eps_stat = -1 (Fermi)
    #   Scalar: scalar_prod = +eps_stat e^{-4 w t}/(4 w^2) > 0  <=>  eps_stat = +1 (Bose)
    dirac_ok = (dirac_prod == -4 * eps_stat * sp.exp(-4 * om_p * t_pos)
                and sp.expand(cp_Sp - want_Sp) == 0 and sp.expand(cp_Sn - want_Sn) == 0)
    scalar_ok = scalar_prod == eps_stat * sp.exp(-4 * om_p * t_pos) / (4 * om_p**2)
    # Also check alpha = -1, eps_stat = -1 gives BOTH traces strictly positive:
    both_pos_fermi = (
        (alpha * eps_stat * tr_particle_kernel).subs({alpha: -1, eps_stat: -1}) == 2 * sp.exp(-2 * om_p * t_pos)
        and ((1 / alpha) * tr_antiparticle_kernel).subs({alpha: -1, eps_stat: -1}) == 2 * sp.exp(-2 * om_p * t_pos)
    )

    check("P3 [E4/OS, exact] Convention-independent OS sign product: Dirac particle*antiparticle = -4 eps_stat e^(-4wt) (forces Fermi eps=-1); scalar = +eps_stat e^(-4wt)/(4w^2) (forces Bose eps=+1)",
          dirac_ok and scalar_ok and both_pos_fermi,
          "alpha cancels identically; Dirac forces eps_stat=-1 (both traces +2 e^(-2wt) at alpha=-1), scalar forces eps_stat=+1")

    # =========================================================================
    # P4: Exact -I_4 CPT invariance on 24-bond Hurwitz lattice & W(F_4) odd ranks
    # =========================================================================
    # 24 D_4 roots: (+-e_a +-e_b) (norm^2 = 2; unit-rescaled by 1/sqrt(2), or keep unscaled integer vectors)
    roots = [
        v for v in itertools.product((-1, 0, 1), repeat=4)
        if sum(abs(x) for x in v) == 2
    ]
    roots_set = set(roots)
    inv_closed = len(roots) == 24 and all(tuple(-x for x in v) in roots_set for v in roots)

    # Exact symbolic Hurwitz Wilson-Dirac momentum operator D_W(k):
    # D_W(k) = m I_4 + (1/lam) sum_{e in roots} [ i gamma.e sin(k.e) + r (1 - cos(k.e)) I_4 ]
    # (pairing +e and -e explicitly gives exact sum over 12 positive roots!)
    k1, k2, k3, k4, r_w, lam_h = sp.symbols("k1 k2 k3 k4 r_w lam_h", real=True)
    k_vec = (k1, k2, k3, k4)
    D_W_k = m * I4
    D_W_mk = m * I4
    for e in roots:
        ke = sum(e[mu] * k_vec[mu] for mu in range(4))
        ge = sum((e[mu] * gs[mu] for mu in range(4)), sp.zeros(4, 4))
        # Single-bond contribution: (1/lam) (ge - r I) exp(i k.e) + r/lam I
        D_W_k += (ge - r_w * I4) * sp.exp(sp.I * ke) / lam_h + (r_w / lam_h) * I4
        D_W_mk += (ge - r_w * I4) * sp.exp(-sp.I * ke) / lam_h + (r_w / lam_h) * I4
    # Exact symbolic CPT identity: gamma_5 D_W(-k) gamma_5^{-1} == D_W(k)
    # Wait: gamma_5 (ge - r I) gamma_5^{-1} = (-ge - r I). Since e -> -e maps roots -> roots and -k.(-e) = +k.e,
    # sum_e (-ge - r I) e^{-i k.e} = sum_{e'=-e} (g.e' - r I) e^{i k.e'} == sum_e (ge - r I) e^{i k.e} == D_W(k)!!
    diff_hurw = (g5 * D_W_mk * g5 - D_W_k).applyfunc(sp.expand)
    hurw_cpt_ok = diff_hurw == sp.zeros(4, 4)

    # Exact W(F_4) group (order 1152): verify -I_4 in W(F_4) and N_{2m+1}(W(F_4)) == 0 for m=0..3
    wf4 = generate_wf4()
    neg_I4_2 = tuple(tuple(-2 if i == j else 0 for j in range(4)) for i in range(4))
    has_neg_I = neg_I4_2 in wf4
    odd_counts = []
    for deg in (1, 3, 5, 7):
        s_tr = sum((sum(g[i][i] for i in range(4)))**deg for g in wf4)
        odd_counts.append(s_tr)
    # Also check even N_2 = 1, N_4 = 3
    N2 = sp.Rational(sum((sum(g[i][i] for i in range(4)))**2 for g in wf4), 4 * len(wf4))
    N4 = sp.Rational(sum((sum(g[i][i] for i in range(4)))**4 for g in wf4), 16 * len(wf4))

    check("P4 [E4, exact] 24-bond Hurwitz Wilson-Dirac operator satisfies g5 D_W(-k) g5 = D_W(k) identically; |W(F_4)|=1152, -I_4 in W(F_4), all odd N_{1,3,5,7}=0",
          inv_closed and hurw_cpt_ok and len(wf4) == 1152 and has_neg_I
          and odd_counts == [0, 0, 0, 0] and N2 == 1 and N4 == 3,
          f"|W(F_4)|={len(wf4)}, -I_4 in W(F_4)={has_neg_I}, odd N_k={odd_counts}, N_2={N2}, N_4={N4}")

    # =========================================================================
    # P5: Exact symbolic closed-leaf S^4(ell) SO(5) conformal CPT lift
    # =========================================================================
    ell = sp.Symbol("ell", positive=True)
    X1 = sp.symbols("x1_0:4", real=True)
    X2 = sp.symbols("x2_0:4", real=True)

    def lift_s4(X):
        r2 = sum(v**2 for v in X)
        den = ell**2 + r2
        return [2 * ell**2 * v / den for v in X] + [ell * (r2 - ell**2) / den]

    def psi_cpt_e4(X):
        # P_0(X) = (X_0, -X_1, -X_2, -X_3); Theta_inv(X) = (ell^2 / |X|^2) X
        P0X = (X[0], -X[1], -X[2], -X[3])
        r2 = sum(v**2 for v in P0X)
        return tuple((ell**2 / r2) * v for v in P0X)

    Y1 = lift_s4(X1)
    Y1_cpt = lift_s4(psi_cpt_e4(X1))
    want_Y1_cpt = [Y1[0], -Y1[1], -Y1[2], -Y1[3], -Y1[4]]
    s4_lift_ok = all(sp.simplify(a - b) == 0 for a, b in zip(Y1_cpt, want_Y1_cpt))
    S5_mat = sp.diag(1, -1, -1, -1, -1)
    so5_mat_ok = S5_mat.det() == 1 and S5_mat.T * S5_mat == sp.eye(5)
    # Chord distance preservation directly from S5_mat being orthogonal in SO(5)
    Y2 = lift_s4(X2)
    Y2_cpt = [Y2[0], -Y2[1], -Y2[2], -Y2[3], -Y2[4]]
    chord_diff = sp.simplify(sum((a - b)**2 for a, b in zip(Y1, Y2)) - sum((a - b)**2 for a, b in zip(Y1_cpt, Y2_cpt)))

    check("P5 [E4, exact] Closed-leaf conformal CPT lifts symbolically to diag(+1,-1,-1,-1,-1) in SO(5), preserving S^4 chord distance",
          s4_lift_ok and so5_mat_ok and chord_diff == 0,
          "Psi_CPT -> diag(+1,-1,-1,-1,-1) in SO(5) exact symbolically, chord_diff=0")

    # =========================================================================
    # NEGATIVE / FAILING CONTROLS (C1-C3)
    # =========================================================================
    # C1: 3D -I_3 has det = -1 (not in SO(3)); 4D U_+(pi/2) fails gamma_mu -> -gamma_mu
    det_mI3 = (-sp.eye(3)).det()
    Up_half = U_plus.subs(phi, sp.pi / 2)
    half_fails = any((Up_half * gs[mu] * Up_half.H + gs[mu]).applyfunc(sp.simplify) != sp.zeros(4, 4) for mu in range(4))
    check("C1 [control] det(-I_3) = -1 (outside SO(3)), and U_+(pi/2) fails vector inversion gamma_mu -> -gamma_mu",
          det_mI3 == -1 and half_fails,
          f"det(-I_3) = {det_mI3}; U_+(pi/2) does not invert gamma_mu")

    # C2: Backward Dirac pole R(-) fails OS reflection positivity (negative trace -4 w < 0)
    tr_b_sym = sp.simplify((-om_p * I4 + N_op).trace())
    check("C2 [control] Backward Dirac pole kernel -om I_4 + N has negative trace -4 om < 0 (fails OS positivity)",
          tr_b_sym == -4 * om_p,
          f"tr(2 om R(-)) = {tr_b_sym} < 0")

    # C3: Asymmetric Hurwitz bond weights (1 + eps*e_0) break CPT invariance at O(eps)
    eps_b = sp.Symbol("eps_b", nonzero=True, real=True)
    D_bad_k = m * I4
    D_bad_mk = m * I4
    for e in roots:
        ke = sum(e[mu] * k_vec[mu] for mu in range(4))
        ge = sum((e[mu] * gs[mu] for mu in range(4)), sp.zeros(4, 4))
        wt = 1 + eps_b * e[0]  # breaks e -> -e
        D_bad_k += wt * ((ge - r_w * I4) * sp.exp(sp.I * ke) / lam_h + (r_w / lam_h) * I4)
        D_bad_mk += wt * ((ge - r_w * I4) * sp.exp(-sp.I * ke) / lam_h + (r_w / lam_h) * I4)
    bad_diff = (g5 * D_bad_mk * g5 - D_bad_k).subs({k1: sp.pi / 3, k2: sp.pi / 5, k3: 0, k4: 0, r_w: 1, lam_h: 12})
    bad_nonzero = any(sp.simplify(x) != 0 for x in bad_diff)
    check("C3 [control] Breaking e -> -e symmetry on Hurwitz bonds breaks g5 D(-k) g5 == D(k) at O(eps)",
          bad_nonzero,
          "asymmetric Hurwitz weight gives nonzero CPT defect at O(eps)")

    print("=" * 80)
    print(f"test_3076: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)} ({8 - len(FAILURES)}/8 checks)")
    print("=" * 80)
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
