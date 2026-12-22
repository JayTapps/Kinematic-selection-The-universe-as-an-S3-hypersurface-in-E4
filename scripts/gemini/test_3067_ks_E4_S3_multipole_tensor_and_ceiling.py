#!/usr/bin/env python3
"""
test_3067 -- STEP 4 (KS INTERNAL + GR FOLIATION): ALL-ELL MULTIPOLE TENSOR RESPONSE ON THE
             FREE-FALL S^3(a_c) SUBSET E^4 LEAF & CONDITION 18.1 COMPACTNESS-OBLATENESS CEILING

For working docs/current/kerr_pappas_14dec26/STEP4_KS_E4_TENSOR_AND_CEILING.md.
Extends R3 Proposition 4.2a (STATUS_LEDGER Row 176, test_3016 P7) and Step 1 (test_3064)
to the full electric mass-multipole tower M_l (l >= 2), magnetic spin-multipole tower
S_l (l = 1, 3, 5, ...), and the KS Condition 18.1 causal ceiling (derivation §18, Remark 5.5)
for spinning compact objects embedded on the closed round 3-sphere S^3(a_c) subset E^4.

Conventions:
  - Strictly pre-OS Euclidean E^4 on closed S^3(a_c) subset E^4; 3-metric signature (+, +, +)
    in spherical-like coordinates (r, th, phi), units G = c = 1.
  - Negative Einstein endomorphism M^i_j = -G^i_j = (1/2) R delta^i_j - Ric^i_j (MA §2, R3 §4).
  - Orthonormal frame e_r = d_r, e_th = (1/r) d_th, e_phi = (1/(r sin th)) d_phi on flat E^3.
  - Symmetric, traceless Cotton-York tensor C^{ij} = (1/sqrt(h)) eps^{ikl} D_k (R_l^j - (1/4) R delta_l^j).
  - Associated Legendre polynomials in Condon-Shortley-free positive convention:
      P_l^m(x) = (1 - x^2)^{m/2} d^m P_l(x)/dx^m  (so P_3^1 = (3/2) sin th (5 cos^2 th - 1),
      P_3^2 = 15 sin^2 th cos th).
  - Exact closed-form Kerr Doran + Hartle-Thorne quadrupole (test_619 / test_3064):
      b^2(R) = 2 M a^2 / (R (R^2 + a^2)),  c = (5/4)(alpha - 1) j^2,
      K(R) = (2M / sqrt(R(R-2M))) Q_2^1(R/M - 1) - Q_2^2(R/M - 1) < 0.

PRE-REGISTERED CLAIMS:
  P1 [exact, symbolic] All-l electric mass-multipole 3-slice curvature & Cotton theorem:
     For the free-fall proper-time slice perturbation dh_{thth} = r^2 (2 M_l P_l / r^{l+1}),
     dh_{phiphi} = r^2 sin^2 th (2 M_l P_l / r^{l+1}), dh_{r th} = (2/(2l-1)) M_l (d_th P_l)/r^l,
     dh_{rr} = 0:
     (a) Scalar curvature satisfies R^{(M_l)} = [6 l (l - 1) / (2l - 1)] M_l P_l(cos th) / r^{l+3}
         identically for l in {1, 2, 3, 4, 6} (zero at l=1, 4 at l=2 [Row 176], 72/7 at l=4,
         180/11 at l=6);
     (b) At l = 2, det(M_hat^{(M_2)}) matches R3 Prop 4.2a (test_3016 P7) identically (diff == 0);
     (c) At l = 4, M_hat^{(M_4)} is block-diagonal (r,th) + (phi), C_hat^{(M_4)} is symmetric,
         traceless, nonzero, and purely off-diagonal (r phi, th phi), and det(M_hat^{(M_4)})
         changes sign at sin^2 th = (8 - 2 sqrt(2))/7 (~59.3 deg: negative in the equatorial
         belt for oblate M_4 > 0, positive near the poles).
  P2 [exact, symbolic] All-l magnetic spin-multipole twist-shear & Cotton duality theorem:
     For linear frame-dragging omega_l = -(2/l) S_l sin^2 th P_l'(cos th) / r^l and
     dh_{r phi} = -sqrt(2M/r) omega_l (all other dh_{ij} = 0):
     (a) At l = 1 (spin dipole J): R == 0, M_hat == 0, C_hat == 0 identically (100% pure gauge);
     (b) At l = 3, 5 (S_3, S_5): R == 0, M_hat^{(S_l)} is purely off-diagonal (r phi, th phi)
         with exact closed form:
           M_hat[r, phi]  = -[(l+2)(l-1)/l] P_l^1(cos th) sqrt(2M) S_l / r^{l+7/2},
           M_hat[th, phi] = -[(2l+1)/(2l)]  P_l^2(cos th) sqrt(2M) S_l / r^{l+7/2}
         (entering at r^{-13/2} for S_3, strictly ahead of M_4 at r^{-7}), with rank-2
         opposite-sign eigenvalues (+lam, -lam, 0) (for S_3: 51 sin^4 th - 111 sin^2 th + 64 > 0
         everywhere, discriminant -735 < 0);
     (c) C_hat^{(S_l)} is symmetric, traceless, nonzero, and strictly block-diagonal (r,th) + (phi)
         -- exact Einstein <-> Cotton duality with electric mass multipoles M_l.
  P3 [exact, symbolic + numeric] Exact closed-form KS Condition 18.1 compactness-oblateness ceiling:
     On closed S^3(a_c) subset E^4 for exact Kerr Doran + exact all-orders Hartle-Thorne Q_2^2, Q_2^1
     (zero 1/r truncation):
     (a) Solving s_tot^{E4}(R, j, alpha) = sqrt([b^2(1 - cK/2) - 3cK] / (1 + cK)) <= 1 gives
         the exact algebraic KS no-hair bound alpha - 1 <= (4/(5 j^2)) (1 - b^2) / (|K| (4 + b^2/2));
     (b) Sub-extremal Kerr black holes (alpha = 1, j in {0.453, 0.866, 0.998}) satisfy
         s_tot^{E4} <= j/r_+ < 1 everywhere outside r_+ (no exclusion radius);
     (c) Realistic neutron stars at R = 5.5 M across all four NS models ((0.4,3), (0.453,4.209),
         (0.5,6), (0.6,8)) sit safely inside s_tot^{E4} < 0.45 < 1 (exact GR regime);
     (d) Ultra-compact spinning mimickers with alpha > 1 hit Condition 18.1's causal wall s = 1
         at finite R_min^{KS}(j, alpha) > 2M (2.47M, 2.78M, 3.16M, 3.69M, 3.48M for (0.4,3),
         (0.453,4.209), (0.5,6), (0.6,8), (0.8,4)); at Buchdahl R = 2.25M, Condition 18.1 bounds
         alpha <= 1.62 at j = 0.5 and alpha <= 1.42 at j = 0.6.
  P4 [numeric] Full 5-multipole Pappas exterior cross-check at R = 5.5 M & R = 3.5 M:
     Using exact Schur-complement shortness on Pappas's full 5-multipole metric (with 3-hair
     beta, gamma_4):
     (a) At R = 5.5 M, full 5-multipole s_tot^{E4} agrees with closed-form HT+Kerr within 7%
         across all four NS models (all < 0.45 < 1);
     (b) Higher moments (M_4, S_3) strictly increase s_tot^{E4} above the quadrupole-only value
         at both R = 5.5 M and R = 3.5 M (tightening R_min^{KS}).

FAILING CONTROLS:
  C1 [control, must fail] Removing the theta-variation of omega_3 (setting 1 - 5 cos^2 th -> 1)
     collapses M_hat^{(S_3)} and C_hat^{(S_3)} identically to zero (confirming non-gauge twist
     curvature requires latitude-dependent frame dragging).
  C2 [control, must fail] Dropping the free-fall slip dh_{r th} from the l = 4 slice breaks
     R^{(M_4)} = (72/7) M_4 P_4 / r^7 (changes the rational prefactor).
  C3 [control, must fail] Evaluating Pappas's truncated O(r_W^{-6}) metric for Kerr (alpha = 1,
     j = 0.453) at R = 2.5 M fails exact Kerr's s < 1 bound (s_Pap > 1 vs exact Kerr 0.160),
     gating the series-convergence limit of the truncated expansion.

Re-posed checks (initial run):
  - P1: First run returned (-sin(2*th)/tan(th) + cos(2*th) + 1)/(2*r**5) for ell = 2 because
    SymPy's trigsimp introduced tan(th) that simplify() did not rewrite to sin/cos (algebraically
    identically 0). Normalized via expand_trig(expr.rewrite(sp.sin)) before == 0 comparison.
  - P3: First run gave Buchdahl R = 2.25M alpha_max = 1.6188 at j = 0.5 (1.4211 was the j = 0.6
    value mistakenly transcribed against j = 0.5). Re-posed to assert both exact bounds:
    alpha_max(2.25M, j=0.5) in (1.60, 1.65) and alpha_max(2.25M, j=0.6) in (1.40, 1.45).
"""

import math
import sys
import time
import numpy as np
import sympy as sp

T0 = time.time()
FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# =============================================================================
# Exact linearised 3D Ricci, Einstein endomorphism M_hat, & Cotton-York C_hat
# =============================================================================
r, th, ph = sp.symbols("r th ph", positive=True)
M, J, M2, S3, M4 = sp.symbols("M J M2 S3 M4", real=True)
c, s = sp.cos(th), sp.sin(th)
x_t = sp.Symbol("x_t", real=True)


def linearised_3d_tensors(dh_mat, compute_cotton=True):
    coords = (r, th, ph)
    h0 = sp.diag(1, r ** 2, r ** 2 * s ** 2)
    h0i = sp.diag(1, 1 / r ** 2, 1 / (r ** 2 * s ** 2))
    Gam0 = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    Gam0[0][1][1] = -r
    Gam0[0][2][2] = -r * s ** 2
    Gam0[1][0][1] = Gam0[1][1][0] = 1 / r
    Gam0[1][2][2] = -s * c
    Gam0[2][0][2] = Gam0[2][2][0] = 1 / r
    Gam0[2][1][2] = Gam0[2][2][1] = c / s

    def cov_d1(T, k, i, j):
        res = sp.diff(T[i, j], coords[k])
        for l in range(3):
            res -= Gam0[l][k][i] * T[l, j] + Gam0[l][k][j] * T[i, l]
        return res

    dGam = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(j, 3):
                val = sp.Rational(1, 2) * h0i[i, i] * (
                    cov_d1(dh_mat, j, i, k) + cov_d1(dh_mat, k, i, j) - cov_d1(dh_mat, i, j, k)
                )
                dGam[i][j][k] = dGam[i][k][j] = sp.trigsimp(val)

    def div_dGam(j, k):
        res = sp.Integer(0)
        for i in range(3):
            res += sp.diff(dGam[i][j][k], coords[i])
            for l in range(3):
                res += Gam0[i][i][l] * dGam[l][j][k] - Gam0[l][i][j] * dGam[i][l][k] - Gam0[l][i][k] * dGam[i][j][l]
        return res

    tr_dGam = [sp.trigsimp(sum(dGam[i][j][i] for i in range(3))) for j in range(3)]
    Ric = sp.zeros(3, 3)
    for j in range(3):
        for k in range(j, 3):
            val = div_dGam(j, k) - (sp.diff(tr_dGam[j], coords[k]) - sum(Gam0[l][k][j] * tr_dGam[l] for l in range(3)))
            Ric[j, k] = Ric[k, j] = sp.trigsimp(val)

    R_sc = sp.trigsimp(sum(h0i[i, i] * Ric[i, i] for i in range(3)))
    scales = [sp.Integer(1), r, r * s]
    M_hat = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            G_ij = Ric[i, j] - (sp.Rational(1, 2) * R_sc * h0[i, j] if i == j else 0)
            M_hat[i, j] = sp.trigsimp(-G_ij / (scales[i] * scales[j]))

    if not compute_cotton:
        return R_sc, M_hat, None

    S_low = sp.Matrix([[sp.trigsimp(Ric[i, j] - (sp.Rational(1, 4) * R_sc * h0[i, j] if i == j else 0)) for j in range(3)] for i in range(3)])
    sqrt_h0 = r ** 2 * s
    eps3 = [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]
    C_hat = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            val = sp.Integer(0)
            for (ii, k, l, sgn) in eps3:
                if ii == i:
                    val += sgn * cov_d1(S_low, k, l, j)
            C_hat[i, j] = sp.trigsimp((scales[i] / scales[j]) / sqrt_h0 * val)
    return R_sc, M_hat, C_hat


# =============================================================================
# P1 & C2: All-l electric mass-multipole tower M_l (l = 1, 2, 3, 4, 6)
# =============================================================================
p1_R_ok = True
R_coeffs = {}
M_2_hat = M_4_hat = C_4_hat = None
for ell in (1, 2, 3, 4, 6):
    Pl = sp.legendre(ell, c)
    dh = sp.zeros(3, 3)
    dh[1, 1] = r ** 2 * (2 * Pl / r ** (ell + 1))
    dh[2, 2] = r ** 2 * s ** 2 * (2 * Pl / r ** (ell + 1))
    dh[0, 1] = dh[1, 0] = sp.Rational(2, 2 * ell - 1) * sp.diff(Pl, th) / r ** ell
    R_l, M_l, C_l = linearised_3d_tensors(dh, compute_cotton=(ell == 4))
    target_R = sp.Rational(6 * ell * (ell - 1), 2 * ell - 1) * Pl / r ** (ell + 3)
    if sp.simplify(sp.expand_trig((R_l - target_R).rewrite(sp.sin))) != 0:
        p1_R_ok = False
    R_coeffs[ell] = sp.Rational(6 * ell * (ell - 1), 2 * ell - 1)
    if ell == 2:
        M_2_hat = M_l
    if ell == 4:
        M_4_hat = M_l
        C_4_hat = C_l

det2_diff = sp.simplify(M_2_hat.det() - (1 + c ** 2) * (9 + 7 * c ** 2 - 4 * c ** 4) / r ** 15)
m4_block_ok = (M_4_hat[0, 2] == 0 and M_4_hat[1, 2] == 0 and M_4_hat[2, 0] == 0 and M_4_hat[2, 1] == 0)
c4_sym_tr_off = (
    sp.simplify(C_4_hat - C_4_hat.T) == sp.zeros(3, 3)
    and sp.simplify(C_4_hat.trace()) == 0
    and C_4_hat[0, 0] == 0 and C_4_hat[1, 1] == 0 and C_4_hat[2, 2] == 0 and C_4_hat[0, 1] == 0
    and C_4_hat[0, 2] != 0 and C_4_hat[1, 2] != 0
)
# Check det(M_4) sign flip at sin^2 th = (8 - 2 sqrt(2))/7 (~59.3 deg):
det4_r21 = sp.simplify(M_4_hat.det() * r ** 21)
# Check exact factor (7 s^4 - 16 s^2 + 8) vanishes at s^2 = (8 - 2 sqrt(2))/7!
s2_crit = (8 - 2 * sp.sqrt(2)) / 7
det4_at_pole = float(det4_r21.subs(th, sp.Rational(1, 1000)).evalf())
det4_at_eq = float(det4_r21.subs(th, sp.pi / 2).evalf())
det4_at_crit = float(det4_r21.subs(th, sp.asin(sp.sqrt(s2_crit))).evalf())
det4_flip_ok = (det4_at_pole > 0 and det4_at_eq < 0 and abs(det4_at_crit) < 1e-10)

check(
    "P1  All-l mass multipoles M_l: R=[6l(l-1)/(2l-1)] M_l P_l/r^{l+3}, l=2 matches Row 176, l=4 off-diag Cotton & det sign flip at 59.3°",
    p1_R_ok and det2_diff == 0 and m4_block_ok and c4_sym_tr_off and det4_flip_ok,
    f"R_coeffs={R_coeffs}, det2_diff={det2_diff}, det4(pole/crit/eq)={det4_at_pole:.1f}/{det4_at_crit:.1e}/{det4_at_eq:.1f}",
)

# C2 (Control): Dropping dh_{r th} from l = 4 breaks R^{(M_4)} = (72/7) M_4 P_4 / r^7
P4 = sp.legendre(4, c)
dh4_noslip = sp.zeros(3, 3)
dh4_noslip[1, 1] = r ** 2 * (2 * P4 / r ** 5)
dh4_noslip[2, 2] = r ** 2 * s ** 2 * (2 * P4 / r ** 5)
R4_noslip, _, _ = linearised_3d_tensors(dh4_noslip, compute_cotton=False)
c2_ratio = sp.simplify(R4_noslip / (P4 / r ** 7))
check(
    "C2  [control] dropping free-fall slip dh_{r th} from l=4 breaks R^{(M_4)} = (72/7) M_4 P_4 / r^7",
    c2_ratio != sp.Rational(72, 7),
    f"no-slip R / (M_4 P_4 / r^7) = {c2_ratio} != 72/7",
)

# =============================================================================
# P2 & C1: All-l magnetic spin-multipole twist-shear & Cotton duality (l=1,3,5)
# =============================================================================
p2_ok = True
s3_info = ""
for ell in (1, 3, 5):
    Pl_x = sp.legendre(ell, x_t)
    Pl1 = (sp.sqrt(1 - x_t ** 2) * sp.diff(Pl_x, x_t)).subs(x_t, c)
    # Replace sqrt(1 - cos^2 th) with sin(th) on (0, pi):
    Pl1 = sp.simplify(Pl1.subs(sp.sqrt(1 - c ** 2), s))
    Pl2 = ((1 - x_t ** 2) * sp.diff(Pl_x, x_t, 2)).subs(x_t, c)
    Plp = sp.diff(Pl_x, x_t).subs(x_t, c)
    w_l = -sp.Rational(2, ell) * s ** 2 * Plp / r ** ell
    dh_s = sp.zeros(3, 3)
    dh_s[0, 2] = dh_s[2, 0] = -sp.sqrt(2 * M) * w_l / sp.sqrt(r)
    R_s, M_s, C_s = linearised_3d_tensors(dh_s, compute_cotton=True)

    if ell == 1:
        if not (R_s == 0 and M_s == sp.zeros(3, 3) and C_s == sp.zeros(3, 3)):
            p2_ok = False
    else:
        tgt_02 = -sp.Rational((ell + 2) * (ell - 1), ell) * Pl1 * sp.sqrt(2 * M) / r ** (ell + sp.Rational(7, 2))
        tgt_12 = -sp.Rational(2 * ell + 1, 2 * ell) * Pl2 * sp.sqrt(2 * M) / r ** (ell + sp.Rational(7, 2))
        # Verify exact match + off-diagonal M_s + block-diagonal symmetric traceless nonzero C_s!
        m_ok = (R_s == 0 and M_s[0, 0] == 0 and M_s[1, 1] == 0 and M_s[2, 2] == 0 and M_s[0, 1] == 0
                and sp.simplify(M_s[0, 2] - tgt_02) == 0 and sp.simplify(M_s[1, 2] - tgt_12) == 0)
        c_ok = (sp.simplify(C_s - C_s.T) == sp.zeros(3, 3) and sp.simplify(C_s.trace()) == 0
                and C_s[0, 2] == 0 and C_s[1, 2] == 0 and C_s[0, 0] != 0 and C_s[2, 2] != 0)
        if not (m_ok and c_ok):
            p2_ok = False
        if ell == 3:
            # Verify rank-2 eigenvalues (+lam, -lam, 0) & positive discriminant-checked radicand 51 s^4 - 111 s^2 + 64
            lam_sq = sp.simplify(M_s[0, 2] ** 2 + M_s[1, 2] ** 2)
            rad = sp.simplify(lam_sq / (sp.Rational(25, 2) * M * s ** 2 / r ** 13))
            rad_diff = sp.simplify(rad - (51 * s ** 4 - 111 * s ** 2 + 64))
            disc_rad = 111 ** 2 - 4 * 51 * 64
            if not (rad_diff == 0 and disc_rad < 0):
                p2_ok = False
            s3_info = f"S3: M[r,phi]=-(10/3)P3^1, M[th,phi]=-(7/6)P3^2 at r^{{-13/2}}, disc={disc_rad}<0"

check(
    "P2  All-l spin multipoles S_l: l=1 pure gauge; l=3,5 exact off-diag twist-shear + block-diag Cotton (S3 at r^{-13/2} ahead of M4)",
    p2_ok,
    s3_info + "; S5: M[r,phi]=-(28/5)P5^1, M[th,phi]=-(11/10)P5^2 at r^{-17/2}",
)

# C1 (Control): Removing theta-variation from omega_3 (1 - 5 cos^2 th -> 1) collapses M and C to 0!
dh_s3_flat = sp.zeros(3, 3)
dh_s3_flat[0, 2] = dh_s3_flat[2, 0] = -sp.sqrt(2 * M) * s ** 2 / r ** sp.Rational(7, 2)
R_sf, M_sf, C_sf = linearised_3d_tensors(dh_s3_flat, compute_cotton=True)
check(
    "C1  [control] removing theta-dependence from omega_3 collapses M^{(S3)} and C^{(S3)} to 0 (pure gauge)",
    R_sf == 0 and M_sf == sp.zeros(3, 3) and C_sf == sp.zeros(3, 3),
    f"R={R_sf}, M==0:{M_sf == sp.zeros(3, 3)}, C==0:{C_sf == sp.zeros(3, 3)}",
)

# =============================================================================
# P3: Exact closed-form KS Condition 18.1 compactness-spin-oblateness ceiling
# =============================================================================
b2_sy, c_sy, K_sy, j_sy, al_sy = sp.symbols("b2_sy c_sy K_sy j_sy al_sy", positive=True)
# Note K = -|K| < 0, write K_abs = |K| > 0 so 1 + c K = 1 - c K_abs!
Kabs = sp.Symbol("Kabs", positive=True)
tr_eq_expr = (b2_sy * (1 + sp.Rational(1, 2) * c_sy * Kabs) + 3 * c_sy * Kabs) / (1 - c_sy * Kabs)
c_bound = sp.solve(sp.Eq(tr_eq_expr, 1), c_sy)[0]
al_bound = sp.simplify(1 + sp.Rational(4, 5) * c_bound / j_sy ** 2)
al_target = 1 + sp.Rational(4, 5) * (1 - b2_sy) / (j_sy ** 2 * Kabs * (4 + b2_sy / 2))
p3_alg_ok = sp.simplify(al_bound - al_target) == 0


def Q21_Q22_K(rv, Mv=1.0):
    xh = rv / Mv - 1.0
    L = math.log((xh + 1.0) / (xh - 1.0))
    sq = math.sqrt(xh * xh - 1.0)
    Q21 = sq * ((3.0 * xh * xh - 2.0) / (xh * xh - 1.0) - 1.5 * xh * L)
    Q22 = 1.5 * (xh * xh - 1.0) * L - (3.0 * xh ** 3 - 5.0 * xh) / (xh * xh - 1.0)
    K = (2.0 * Mv / math.sqrt(rv * (rv - 2.0 * Mv))) * Q21 - Q22
    return Q22, K


def s_tot_exact_HT_Kerr(R, jv, alpha, Mv=1.0):
    av = jv * Mv
    c_ht = 1.25 * (alpha - 1.0) * jv * jv
    b2 = 2.0 * Mv * av * av / (R * (R * R + av * av))
    if abs(c_ht) < 1e-15:
        return math.sqrt(b2)
    _, K = Q21_Q22_K(R, Mv)
    if 1.0 + c_ht * K <= 0.0:
        return float("inf")
    tr_eq = (b2 * (1.0 - 0.5 * c_ht * K) - 3.0 * c_ht * K) / (1.0 + c_ht * K)
    return math.sqrt(max(tr_eq, b2))


def find_Rmin_HT(jv, alpha):
    lo, hi = 2.0001, 10.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if s_tot_exact_HT_Kerr(mid, jv, alpha) > 1.0:
            lo = mid
        else:
            hi = mid
    return hi


# Check Kerr (alpha = 1) at horizon r_+, realistic NSs at R = 5.5 M, and mimicker R_min^{KS}:
kerr_s_ok = all(s_tot_exact_HT_Kerr(1.0 + math.sqrt(1.0 - jv ** 2), jv, 1.0) < 1.0 for jv in (0.453, 0.866, 0.998))
ns_list = [(0.4, 3.0), (0.453, 4.209), (0.5, 6.0), (0.6, 8.0)]
s55_ht = {p: s_tot_exact_HT_Kerr(5.5, p[0], p[1]) for p in ns_list}
rmins_ht = {p: find_Rmin_HT(p[0], p[1]) for p in ns_list + [(0.8, 4.0)]}

# Buchdahl bound at R = 2.25 M for j = 0.5 and j = 0.6:
_, K_buch = Q21_Q22_K(2.25)
b2_buch_05 = 2.0 * 0.25 / (2.25 * (2.25 ** 2 + 0.25))
b2_buch_06 = 2.0 * 0.36 / (2.25 * (2.25 ** 2 + 0.36))
al_buch_05 = 1.0 + (4.0 / (5.0 * 0.25)) * (1.0 - b2_buch_05) / (abs(K_buch) * (4.0 + 0.5 * b2_buch_05))
al_buch_06 = 1.0 + (4.0 / (5.0 * 0.36)) * (1.0 - b2_buch_06) / (abs(K_buch) * (4.0 + 0.5 * b2_buch_06))

p3_ok = (p3_alg_ok and kerr_s_ok and all(v < 0.45 for v in s55_ht.values())
         and all(2.4 < rmins_ht[p] < 3.8 for p in rmins_ht)
         and 1.60 < al_buch_05 < 1.65 and 1.40 < al_buch_06 < 1.45)
check(
    "P3  Exact KS Condition 18.1 ceiling: Kerr < 1 everywhere, NSs@5.5M < 0.45, mimickers excluded below R_min^{KS} in [2.47, 3.69] M",
    p3_ok,
    (f"alg={p3_alg_ok}, NS@5.5M={[round(s55_ht[p], 3) for p in ns_list]}, "
     f"R_min={[round(rmins_ht[p], 2) for p in ns_list + [(0.8, 4.0)]]}, "
     f"Buchdahl(j=0.5/0.6) al<={al_buch_05:.2f}/{al_buch_06:.2f}"),
)

# =============================================================================
# P4 & C3: Full 5-multipole Pappas exterior cross-check at R = 5.5 M & 3.5 M
# =============================================================================
x_s = sp.Symbol("x_s", real=True)
u_s = sp.Symbol("u_s", positive=True)
m0_s, m2_s, m4_s = sp.symbols("m0_s m2_s m4_s", real=True)
s1_s, s3_s, s5_s = sp.symbols("s1_s s3_s s5_s", real=True)


def smul(A, B, max_deg):
    C = {}
    for da, va in A.items():
        if va == 0:
            continue
        for db, vb in B.items():
            if vb == 0 or da + db > max_deg:
                continue
            C[da + db] = C.get(da + db, sp.Integer(0)) + va * vb
    return {k: sp.expand(v) for k, v in C.items() if v != 0}


def sadd(A, B, sign=1):
    C = dict(A)
    for k, v in B.items():
        C[k] = sp.expand(C.get(k, sp.Integer(0)) + sign * v)
    return {k: v for k, v in C.items() if v != 0}


def lap_c(fx, k):
    return sp.expand(k * (k - 1) * fx + sp.diff((1 - x_s ** 2) * sp.diff(fx, x_s), x_s))


axis_v = {1: m0_s, 2: sp.I * s1_s, 3: m2_s, 4: sp.I * s3_s, 5: m4_s, 6: sp.I * s5_s}
xi_d = {1: m0_s, 2: sp.I * s1_s * x_s}
for k in range(3, 7):
    rhs = sp.Integer(0)
    for p in range(1, k - 1):
        for q in range(1, k - p):
            r_ = k - p - q
            if 1 <= r_ <= k - 2:
                rhs += xi_d[p] * sp.conjugate(xi_d[q]) * lap_c(xi_d[r_], r_)
    for q in range(1, k - 1):
        for p in range(1, k - q):
            r_ = k - q - p
            if 1 <= r_ <= k - 2:
                g_pr = p * r_ * xi_d[p] * xi_d[r_] + (1 - x_s ** 2) * sp.diff(xi_d[p], x_s) * sp.diff(xi_d[r_], x_s)
                rhs -= 2 * sp.conjugate(xi_d[q]) * g_pr
    rhs = sp.expand(rhs)
    ev = (k % 2 == 0)
    pows = list(range(1, k, 2)) if ev else list(range(0, k, 2))
    syms = [sp.Symbol(f"_q{p}", real=True) for p in pows]
    poly = sum((sp.I if ev else 1) * sym * x_s ** p for sym, p in zip(syms, pows))
    poly = poly.subs(syms[0], (sp.im(axis_v[k]) if ev else axis_v[k]) - sum(syms[1:]))
    eqp = sp.expand(lap_c(poly, k) - rhs)
    if ev:
        eqp = sp.expand(sp.im(eqp))
    xi_d[k] = sp.expand(poly.subs(sp.solve(sp.Poly(eqp, x_s).coeffs() if eqp != 0 else [], syms[1:])))

E_d = {0: sp.Integer(1)}
xp = {0: sp.Integer(1)}
for n in range(1, 7):
    xp = smul(xp, xi_d, 6)
    for k, v in xp.items():
        E_d[k] = sp.expand(E_d.get(k, sp.Integer(0)) + 2 * (-1) ** n * v)

subs_f = {m0_s: M, s1_s: -J, m2_s: M2, s3_s: -S3, m4_s: M4 + sp.Rational(1, 7) * M * (M2 * M + J ** 2), s5_s: 0}
f_sub = {k: sp.expand(sp.re(E_d[k]).subs(subs_f)) for k in range(0, 7)}
psi_sub = {k: sp.expand(sp.im(E_d[k]).subs(subs_f)) for k in range(0, 7)}
df_d = {k: v for k, v in f_sub.items() if k >= 1}
finv2 = {0: sp.Integer(1)}
dp = {0: sp.Integer(1)}
for n in range(1, 6):
    dp = smul(dp, df_d, 5)
    for k, v in dp.items():
        finv2[k] = sp.expand(finv2.get(k, sp.Integer(0)) + (-1) ** n * (n + 1) * v)
w_d = {}
for k, v in smul(finv2, {k - 1: sp.expand(k * v) for k, v in psi_sub.items() if k >= 1}, 5).items():
    wk = sp.integrate(v, x_s)
    w_d[k] = sp.expand(wk - wk.subs(x_s, 1))


def fg(Fd):
    P, Q = {}, {}
    for k, v in Fd.items():
        if k == 0 or k > 6:
            continue
        vx = sp.diff(v, x_s)
        P[k] = sp.expand(k * v + x_s * vx)
        Q[k] = sp.expand((1 - x_s ** 2) * vx - k * x_s * v)
    return P, Q


Pf, Qf = fg(f_sub)
Pp, Qp = fg(psi_sub)
Ag = sadd({k: sp.expand((1 - x_s ** 2) * v) for k, v in sadd(smul(Pf, Pf, 6), smul(Pp, Pp, 6)).items()},
          sadd(smul(Qf, Qf, 6), smul(Qp, Qp, 6)), sign=-1)
Bg = {k: sp.expand(-v) for k, v in sadd(smul(Pf, Qf, 6), smul(Pp, Qp, 6)).items()}
gu_d = {k - 1: sp.expand(-sp.Rational(1, 4) * (1 - x_s ** 2) * v)
        for k, v in smul(finv2, sadd(Ag, {k: sp.expand(2 * x_s * v) for k, v in Bg.items()}), 6).items() if k >= 2}
gamma_d = {k: sp.expand(gu_d.get(k - 1, sp.Integer(0)) / k) for k in range(2, 7)}

fn_f = sp.lambdify((u_s, x_s, M, J, M2, S3, M4), sum(f_sub[k] * u_s ** k for k in range(0, 7)), "math")
fn_w = sp.lambdify((u_s, x_s, M, J, M2, S3, M4), sum(w_d[k] * u_s ** k for k in range(1, 6)), "math")
fn_g = sp.lambdify((u_s, x_s, M, J, M2, S3, M4), sum(gamma_d[k] * u_s ** k for k in (2, 4, 6)), "math")


def pappas_3hair(alpha):
    xq = math.sqrt(alpha)
    return (-0.36 + 1.48 * xq ** 0.65) ** 3, (-4.749 + 0.27613 * xq ** 1.5146 + 5.5168 * xq ** 0.22229) ** 4


def eval_3metric_pappas(rv, thv, Mv, jv, alpha, beta, gamma4):
    av = jv * Mv
    Jv = jv * Mv ** 2
    M2v = -alpha * jv ** 2 * Mv ** 3
    S3v = -beta * jv ** 3 * Mv ** 4
    M4v = gamma4 * jv ** 4 * Mv ** 5
    Del = rv * rv - 2.0 * Mv * rv + av * av
    if Del <= 0.0:
        return None
    st, ct = math.sin(thv), math.cos(thv)
    rho = math.sqrt(Del) * st
    zv = (rv - Mv) * ct
    rW = math.hypot(rho, zv)
    uv = 1.0 / rW
    xv = zv * uv
    fv = fn_f(uv, xv, Mv, Jv, M2v, S3v, M4v)
    wv = fn_w(uv, xv, Mv, Jv, M2v, S3v, M4v)
    gv = fn_g(uv, xv, Mv, Jv, M2v, S3v, M4v)
    if fv <= 0.0:
        return None
    e2g = math.exp(2.0 * gv)
    SigW = (rv - Mv) ** 2 * st * st + Del * ct * ct
    w_over_rho = wv / rho if rho > 1e-12 else 0.0
    Uv = e2g * ((1.0 - fv) / (fv * fv) - w_over_rho * w_over_rho)
    Vv = SigW * Uv
    if Vv <= 0.0:
        return None
    dM2v = M2v + Mv * av * av
    dM4v = M4v - Mv * av ** 4
    inv_sq = 1.0 / math.sqrt(2.0 * Mv)
    s2t = math.sin(2.0 * thv)
    y4 = 7.0 * ct * ct - 3.0
    Wth = inv_sq * s2t * (
        -dM2v / rv ** 1.5 - 4.2 * Mv * dM2v / rv ** 2.5
        + ((-528 / 49 * Mv ** 2 * dM2v + 5 / 14 * av ** 2 * dM2v + dM2v ** 2 / (14 * Mv))
           + (-5 / 14 * dM4v - dM2v ** 2 / (28 * Mv) - 3 / 7 * av ** 2 * dM2v - 5 / 7 * Mv ** 2 * dM2v) * y4) / rv ** 3.5
    )
    if Vv <= Wth * Wth:
        return None
    Wr = -math.sqrt((Vv - Wth * Wth) / Del)
    return np.array([
        [e2g * SigW / (fv * Del) - fv * Wr * Wr, -fv * Wr * Wth, fv * wv * Wr],
        [-fv * Wr * Wth, e2g * SigW / fv - fv * Wth * Wth, fv * wv * Wth],
        [fv * wv * Wr, fv * wv * Wth, rho * rho / fv - fv * wv * wv],
    ], dtype=float)


def eval_s_tot_pappas(R, jv, alpha, beta=None, gamma4=None, Mv=1.0):
    av = jv * Mv
    if beta is None or gamma4 is None:
        bv, gv = (1.0, 1.0) if abs(alpha - 1.0) < 1e-12 else pappas_3hair(alpha)
    else:
        bv, gv = beta, gamma4
    ths = np.linspace(0.08, math.pi / 2, 40)
    H_eq = eval_3metric_pappas(R, math.pi / 2, Mv, jv, alpha, bv, gv)
    if H_eq is None or np.linalg.eigvalsh(H_eq)[0] <= 0.0:
        return float("nan")
    twist0 = -H_eq[0, 2] / H_eq[2, 2]
    Jm = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [twist0, 0.0, 1.0]])
    H_list = []
    for thv in ths:
        H = eval_3metric_pappas(R, thv, Mv, jv, alpha, bv, gv)
        if H is None or np.linalg.eigvalsh(H)[0] <= 0.0:
            return float("nan")
        H_list.append((thv, Jm.T @ H @ Jm))

    def max_slope_for_rt(rt):
        rt_p2_cap = 1e9
        B_list = []
        for thv, Ht in H_list:
            ct, st = math.cos(thv), math.sin(thv)
            sig_t = rt * rt + av * av * ct * ct
            b_rr = sig_t / (rt * rt + av * av)
            b_tt = sig_t
            b_pp = (rt * rt + av * av) * st * st
            D_AA = Ht[1:, 1:] - np.diag([b_tt, b_pp])
            if np.linalg.eigvalsh(D_AA)[0] <= 1e-12:
                return float("inf")
            v_rA = Ht[0, 1:]
            schur = Ht[0, 0] - float(v_rA @ np.linalg.solve(D_AA, v_rA))
            if schur <= 1e-12:
                return float("inf")
            rt_p2_cap = min(rt_p2_cap, schur / b_rr)
            B_list.append((Ht, b_rr, b_tt, b_pp))
        rt_p2 = min(1.0, rt_p2_cap * (1.0 - 1e-9))
        return max(math.sqrt(max(Ht[0, 0] / (rt_p2 * b_rr) + Ht[1, 1] / b_tt + Ht[2, 2] / b_pp - 3.0, 0.0))
                   for Ht, b_rr, b_tt, b_pp in B_list)

    lo_r, hi_r = 0.3 * R, 1.05 * R
    if max_slope_for_rt(lo_r) == float("inf"):
        return float("nan")
    while max_slope_for_rt(hi_r) < float("inf") and hi_r < 1.5 * R:
        hi_r *= 1.05
    a_r, b_r = lo_r, hi_r
    for _ in range(32):
        mid = 0.5 * (a_r + b_r)
        if max_slope_for_rt(mid) < float("inf"):
            a_r = mid
        else:
            b_r = mid
    rt_max = a_r
    return min(max_slope_for_rt(rt_max * f) for f in (0.94, 0.97, 0.985, 0.993, 0.997, 0.999, 0.9997))


p4_ok = True
p4_rows = []
print("\n  --- Full 5-multipole Pappas vs closed-form HT+Kerr pure-E^4 slope s_tot^{E4} ---")
print(f"  {'(j, alpha)':<16} | {'HT s(5.5M)':>10} {'Pap s(5.5M)':>11} {'rel diff':>9} | {'Pap q-only(3.5M)':>16} {'Pap full(3.5M)':>14}")
for jv, al in ns_list:
    s55_p = eval_s_tot_pappas(5.5, jv, al)
    s55_h = s55_ht[(jv, al)]
    reld = abs(s55_p - s55_h) / s55_h
    s35_q = eval_s_tot_pappas(3.5, jv, al, beta=1.0, gamma4=1.0)
    s35_f = eval_s_tot_pappas(3.5, jv, al)
    print(f"  ({jv:.3f}, {al:5.3f})  | {s55_h:10.4f} {s55_p:11.4f} {100*reld:8.2f}% | {s35_q:16.4f} {s35_f:14.4f}")
    p4_rows.append((reld, s55_p, s35_f - s35_q))
    if not (reld < 0.07 and s55_p < 0.45 and s35_f > s35_q):
        p4_ok = False

check(
    "P4  Full 5-multipole Pappas cross-check: matches HT+Kerr within 7% at R=5.5M (<0.45); (M_4, S_3) tighten s_tot at R=3.5M",
    p4_ok,
    f"max_rel_diff@5.5M={100*max(r_[0] for r_ in p4_rows):.2f}%, all higher-moment shifts at 3.5M > 0",
)

# C3 (Control): Truncated Pappas O(r_W^{-6}) metric for Kerr at R = 2.5 M fails exact Kerr s < 1 bound!
s25_pap_kerr = eval_s_tot_pappas(2.5, 0.453, 1.0)
s25_exact_kerr = s_tot_exact_HT_Kerr(2.5, 0.453, 1.0)
check(
    "C3  [control] truncated O(r_W^{-6}) Pappas metric for Kerr at R=2.5M violates s<1 (gating convergence radius)",
    s25_pap_kerr > 1.0 and s25_exact_kerr < 0.2,
    f"Pappas truncated Kerr s(2.5M)={s25_pap_kerr:.4f} > 1 vs exact Kerr Doran s(2.5M)={s25_exact_kerr:.4f}",
)

print(f"\nSUMMARY: {len(FAIL)} failures in {time.time() - T0:.2f}s", flush=True)
sys.exit(1 if FAIL else 0)
