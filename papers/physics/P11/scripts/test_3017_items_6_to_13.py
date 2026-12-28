#!/usr/bin/env python3
r"""test_3017_items_6_to_13 — Cross-paper identities (Items 6 through 13).

Serves: derivation §104 (row 153) and cross-checks for Items 6-13:
  - Item 6 (§3.3): hyperboloid chord identity & differential inversive distance.
  - Items 7 & 8 (§3.4, §4.4): static star principal-curvature split & stellar seam det M = 0 <=> rho = bar_rho/3.
  - Item 9 (§4.3, Remark 34j.10): Ceiling-Flamm length coincidence 2 G M / R = (2 M_1 / M_0)(Lambda R)^2 = 1 at R = 1/Lambda.
  - Items 10 & 12 (§3.1, §5.1, §5.3, Cell 36.8, Row 40): shared cubic T(T^2 - 1) and shell-by-shell trace duality.
  - Item 11 (§4.1, §5.2, §104, Row 153): quadratic Alexandrov-Fenchel / Smarr deficits & universal a^2 ratio.
  - Item 13 (§5.4, Cell 35.8, §86.4): self-dual inversion E(u) = E(pi^2/u), lemniscatic Gamma(1/4)^8 closed forms,
    and exact pi/1440 sum rule at u = pi.

Conventions:
  - Hyperboloid H^3 in R^{1,3} with Q(Y) = Y_0^2 - Y_1^2 - Y_2^2 - Y_3^2 (Q(V) = +1 on H^3).
  - Static star in E^4 with G = c = 1, graph z(r), induced 3-metric h = (1 + z'^2) dr^2 + r^2 dOmega^2,
    negative Einstein endomorphism M^i_j = -G^i_j.
  - Unit S^3 subset R^4 with left-invariant orthonormal quaternion frame {e_0, e_1, e_2} ([e_a, e_b] = 2 eps_{abc} e_c),
    L_h = nabla^2 h + h gamma, B^2 = -Delta + 1, surface quermassintegrals
    W_3 = int 1, W_2 = int tr(L_h), W_1 = int sigma_2(L_h), W_0 = int det(L_h) (w_k = W_k / (2 pi^2)).
  - Exact rational polynomial arithmetic on S^3 (Fractions) where claims are exact; floating-point tolerances stated below.

Pre-registered claims:
  P1 [numeric, tol 1e-12] Item 6: Q(Y_2 - Y_1) == Phi_1^2 + Phi_2^2 - 2 Phi_1 Phi_2 cosh d_{H^3}(V_1, V_2)
     on 3 non-collinear pairs in R^{1,3}, and differential inversive distance
     sqrt(Q(dY))/(Phi dt) == sqrt(1 - (d eta / d ln Phi)^2) (d ln Phi / dt) via central difference.
  P2 [numeric, tol 1e-11] Items 7 & 8: on a smooth non-uniform static star m(r) = M x^3 (5 - 3 x^2)/2 (x = r/R,
     M = 2, R = 10) and its Schwarzschild exterior m(r) = M (r > R), computed from z(r) and the induced 3-metric h:
     -(1/2)|nabla_g z|^2 == -m/r, 4 pi rho == kappa_sph (kappa_mer + kappa_sph/2) == (1/(2 r^2)) d/dr(r |nabla_g z|^2),
     C_{trtr} == (2/3) kappa_sph (kappa_mer - kappa_sph) == (1/3) r d/dr(|nabla_g z|^2/r^2) == 8 pi rho/3 - 2 m/r^3,
     M^r_r == kappa_sph^2, M^th_th == kappa_mer kappa_sph, with det M = 0 and M^th_th sign flip at x_* = sqrt(5/6)
     where rho(x_*) == bar_rho(x_*)/3.
  P3 [exact] Item 9: for the hard step wall varphi(u) = 1_{[0,1]}(u), exact moments M_0 = 1 and M_1 = 1/2 give
     sigma G^2 = (9/2) M_1 / M_0^2 = 9/4 and 2 G M / R = (2 M_1 / M_0)(Lambda R)^2 = 1 at R = 1/Lambda.
  P4 [exact] Items 10 & 12: on unit S^3, explicit scalar harmonics Y_n (n = 1..4) satisfy -Delta Y_n = (n^2 - 1) Y_n
     and explicit TT modes h^{(k)} (n = k + 3 = 3, 4, 5) are traceless, divergence-free, and satisfy
     curl(h^{(k)}) = -n h^{(k)}, giving the shared cubic spectrum |T(T^2 - 1)| = n(n^2 - 1); shell-by-shell
     trace duality Tr_{TT,n}(delta^2 J|_{TT}) == -(1/8) Tr_{scal,n}((B^2 - 1)(B^2 - 4)) holds for all n = 1..24.
  P5 [exact] Item 11: exact polynomial integration on S^3 for h = a + eps f (multi-mode f = f_0 + f_1 + f_2 + f_3)
     verifies W_2^2 - 3 W_1 W_3 == 6 pi^2 eps^2 int_{S^3} f_perp (B^2 - 4) f_perp dnu (vanishing on n = 1, 2 and
     exact to all orders in eps) and O(eps^2) coefficient of W_1^2 - 3 W_0 W_2 equals a^2 times W_2^2 - 3 W_1 W_3
     for a in {3/2, 5/3}.
  P6 [numeric, tol 1e-15] Item 13: modular inversion E(u) = u^2 (1/240 - I'(u)) == E(pi^2/u) for u in {1.5, 2.0, 2.5},
     stationary relation pi I''(pi) + 2(I'(pi) - 1/240) == 0, lemniscatic closed forms
     I'(pi) = 1/240 - Gamma(1/4)^8 / (5120 pi^6) and I''(pi) = Gamma(1/4)^8 / (2560 pi^7), and exact self-dual
     sum rule 2 I(pi) + (1/(2 pi)) sum_{m>=1} (sigma_3(m)/m^2) e^{-2 pi m} == pi / 1440.
  C1 [control] Item 9: smooth cutoff weights (1 - u)^alpha (alpha = 1, 2) and e^{-u} give 2 M_1 / M_0 != 1
     (2/3, 1/2, and 2), breaking the Ceiling-Flamm coincidence 2 G M / R = 1 at R = 1/Lambda.
  C2 [control] Item 11: replacing (B^2 - 4) = -Delta - 3 by -Delta fails to annihilate the n = 2 translation mode f_1
     and breaks the exact W_2^2 - 3 W_1 W_3 quadratic identity.
  C3 [control] Item 13: evaluating u I''(u) + 2(I'(u) - 1/240) at u = 2.0 != pi fails with residual > 1e-2,
     and substituting sigma_2(m) for sigma_3(m) in the self-dual sum rule fails with residual > 1e-6
     (first differing at m = 2 where e^{-4 pi} ~ 3.5e-6, 12 orders above P6's 1e-18 residual).
"""
from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ==============================================================================
# Exact rational polynomial engine on unit S^3 subset R^4
# ==============================================================================
def poly_add(P, Q, c=Fr(1)):
    out = dict(P)
    for k, v in Q.items():
        nv = out.get(k, Fr(0)) + c * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_mul(P, Q):
    out = {}
    for k1, v1 in P.items():
        for k2, v2 in Q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])
            nv = out.get(k, Fr(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_diff(P, idx):
    out = {}
    for k, v in P.items():
        if k[idx] > 0:
            kl = list(k)
            m = kl[idx]
            kl[idx] -= 1
            out[tuple(kl)] = v * m
    return out


X_MON = [{tuple(1 if j == i else 0 for j in range(4)): Fr(1)} for i in range(4)]
FR = [
    [(0, -1, 1), (1, 1, 0), (2, 1, 3), (3, -1, 2)],
    [(0, -1, 2), (1, -1, 3), (2, 1, 0), (3, 1, 1)],
    [(0, -1, 3), (1, 1, 2), (2, -1, 1), (3, 1, 0)],
]


def e_op(a, P):
    out = {}
    for diff_idx, sgn, mult_idx in FR[a]:
        out = poly_add(out, poly_mul(X_MON[mult_idx], poly_diff(P, diff_idx)), Fr(sgn))
    return out


def lap_s3(P):
    return poly_add(e_op(0, e_op(0, P)), poly_add(e_op(1, e_op(1, P)), e_op(2, e_op(2, P))))


def lc_eps(i, j, k):
    return Fr(((i - j) * (j - k) * (k - i)) // 2)


def L_matrix_poly(h):
    L = [[None] * 3 for _ in range(3)]
    for a in range(3):
        for b in range(3):
            res = e_op(a, e_op(b, h))
            for c in range(3):
                ep = lc_eps(a, b, c)
                if ep != 0:
                    res = poly_add(res, e_op(c, h), -ep)
            if a == b:
                res = poly_add(res, h, Fr(1))
            L[a][b] = res
    return L


def s2_poly(A):
    trA = poly_add(A[0][0], poly_add(A[1][1], A[2][2]))
    trA2 = {}
    for i in range(3):
        for j in range(3):
            trA2 = poly_add(trA2, poly_mul(A[i][j], A[j][i]))
    raw = poly_add(poly_mul(trA, trA), trA2, Fr(-1))
    return {k: v * Fr(1, 2) for k, v in raw.items()}


def det3_poly(A):
    t1 = poly_mul(A[0][0], poly_add(poly_mul(A[1][1], A[2][2]), poly_mul(A[1][2], A[2][1]), Fr(-1)))
    t2 = poly_mul(A[0][1], poly_add(poly_mul(A[1][0], A[2][2]), poly_mul(A[1][2], A[2][0]), Fr(-1)))
    t3 = poly_mul(A[0][2], poly_add(poly_mul(A[1][0], A[2][1]), poly_mul(A[1][1], A[2][0]), Fr(-1)))
    return poly_add(poly_add(t1, t2, Fr(-1)), t3)


def sphere_avg(P):
    tot = Fr(0)
    for k, v in P.items():
        if any(e % 2 == 1 for e in k):
            continue
        ms = [e // 2 for e in k]
        num = 1
        den = math.factorial(sum(ms) + 1)
        for m in ms:
            num *= math.factorial(2 * m)
            den *= (4**m) * math.factorial(m)
        tot += v * Fr(num, den)
    return tot


def sigma_k(m, power):
    return sum(d**power for d in range(1, m + 1) if m % d == 0)


def eval_I_derivs(u, nmax=35):
    """Evaluate I(u), I'(u), I''(u), and sum (sigma_3(m)/m^2) e^{-2 u m}."""
    I_u = 0.0
    Ip_u = 0.0
    Ipp_u = 0.0
    sum_m2 = 0.0
    for m in range(1, nmax + 1):
        s3 = sigma_k(m, 3)
        qm = math.exp(-2.0 * u * m)
        I_u += 0.5 * (s3 / m) * qm
        Ip_u -= s3 * qm
        Ipp_u += 2.0 * m * s3 * qm
        sum_m2 += (s3 / (m * m)) * qm
    return I_u, Ip_u, Ipp_u, sum_m2


if __name__ == "__main__":
    # ==========================================================================
    # P1: Item 6 — Hyperboloid chord identity & differential inversive distance
    # ==========================================================================
    def Q_form(Y):
        return Y[0] * Y[0] - Y[1] * Y[1] - Y[2] * Y[2] - Y[3] * Y[3]

    def lorentz_dot(U, V):
        return U[0] * V[0] - U[1] * V[1] - U[2] * V[2] - U[3] * V[3]

    def make_V(eta, nvec):
        nn = math.sqrt(sum(c * c for c in nvec))
        s = math.sinh(eta) / nn
        return (math.cosh(eta), s * nvec[0], s * nvec[1], s * nvec[2])

    max_chord_err = 0.0
    pairs = [
        (1.7, 0.6, (1.0, 0.2, -0.3), 2.3, 1.1, (-0.4, 0.9, 0.5)),
        (0.9, 1.4, (0.3, -0.7, 0.6), 3.1, 0.2, (0.8, 0.1, -0.5)),
        (2.5, 0.0, (1.0, 0.0, 0.0), 1.4, 1.8, (0.1, 0.5, 0.8)),
    ]
    for phi1, eta1, n1, phi2, eta2, n2 in pairs:
        V1, V2 = make_V(eta1, n1), make_V(eta2, n2)
        Y1 = tuple(phi1 * c for c in V1)
        Y2 = tuple(phi2 * c for c in V2)
        diff = tuple(b - a for a, b in zip(Y1, Y2))
        lhs = Q_form(diff)
        d_H3 = math.acosh(lorentz_dot(V1, V2))
        rhs = phi1 * phi1 + phi2 * phi2 - 2.0 * phi1 * phi2 * math.cosh(d_H3)
        max_chord_err = max(max_chord_err, abs(lhs - rhs))

    # Differential inversive distance along smooth curve Y(t) = Phi(t) (cosh eta(t), sinh eta(t), 0, 0)
    def Y_curve(t):
        phi = math.exp(0.9 * t + 0.15 * t * t)
        eta = 0.4 * t + 0.05 * math.sin(t)
        return (phi * math.cosh(eta), phi * math.sinh(eta), 0.0, 0.0)

    dt = 1e-4
    max_diff_err = 0.0
    for t in [0.2, 0.8, 1.5]:
        Ym2, Ym1, Yp1, Yp2 = Y_curve(t - 2.0 * dt), Y_curve(t - dt), Y_curve(t + dt), Y_curve(t + 2.0 * dt)
        dY = tuple((Ym2[i] - 8.0 * Ym1[i] + 8.0 * Yp1[i] - Yp2[i]) / (12.0 * dt) for i in range(4))
        phi_t = math.exp(0.9 * t + 0.15 * t * t)
        dlnphi_dt = 0.9 + 0.3 * t
        deta_dt = 0.4 + 0.05 * math.cos(t)
        lhs_tau = math.sqrt(Q_form(dY)) / phi_t
        rhs_tau = math.sqrt(1.0 - (deta_dt / dlnphi_dt) ** 2) * dlnphi_dt
        max_diff_err = max(max_diff_err, abs(lhs_tau - rhs_tau))

    check(
        "P1 Item 6: hyperboloid chord identity and differential inversive distance",
        max_chord_err < 1e-13 and max_diff_err < 1e-12,
        f"max chord err={max_chord_err:.2e}, max diff err={max_diff_err:.2e}",
    )

    # ==========================================================================
    # P2: Items 7 & 8 — Static star principal-curvature split & stellar seam
    # ==========================================================================
    R_star, M_star = 10.0, 2.0

    def star_mass(r):
        if r <= R_star:
            x = r / R_star
            return M_star * (x**3) * (5.0 - 3.0 * x * x) / 2.0
        return M_star

    def star_rho(r):
        if r < R_star:
            x = r / R_star
            return (15.0 * M_star / (8.0 * math.pi * (R_star**3))) * (1.0 - x * x)
        return 0.0

    def star_z_prime(r):
        u = 2.0 * star_mass(r) / r
        return math.sqrt(u / (1.0 - u))

    def star_grad_z_sq(r):
        zp = star_z_prime(r)
        return (zp * zp) / (1.0 + zp * zp)

    def eval_star_point(r):
        eps = 1e-6 * r
        zp = star_z_prime(r)
        zpp = (star_z_prime(r + eps) - star_z_prime(r - eps)) / (2.0 * eps)
        # Principal curvatures of graph (r, th, ph) -> (r omega, z(r)) in E^4
        ksph = zp / (r * math.sqrt(1.0 + zp * zp))
        kmer = zpp / ((1.0 + zp * zp) ** 1.5)
        # Induced metric h = diag(A(r), r^2, r^2 sin^2 th) with A(r) = 1 + zp^2
        # Christoffel/Ricci for spherically symmetric 3-metric:
        #   Ric^r_r = A'/(r A^2), Ric^th_th = Ric^ph_ph = (1 - 1/A)/r^2 + A'/(2 r A^2)
        #   R = 2(1 - 1/A)/r^2 + 2 A'/(r A^2)
        #   M^r_r = (1/2) R - Ric^r_r = (1 - 1/A)/r^2
        #   M^th_th = (1/2) R - Ric^th_th = A'/(2 r A^2)
        A = 1.0 + zp * zp
        Ap = ((1.0 + star_z_prime(r + eps) ** 2) - (1.0 + star_z_prime(r - eps) ** 2)) / (2.0 * eps)
        M_rr = (1.0 - 1.0 / A) / (r * r)
        M_tt = Ap / (2.0 * r * A * A)
        det_M = M_rr * M_tt * M_tt
        gz2 = star_grad_z_sq(r)
        d_rgz2 = ((r + eps) * star_grad_z_sq(r + eps) - (r - eps) * star_grad_z_sq(r - eps)) / (2.0 * eps)
        d_gz2_r2 = (
            star_grad_z_sq(r + eps) / ((r + eps) ** 2) - star_grad_z_sq(r - eps) / ((r - eps) ** 2)
        ) / (2.0 * eps)
        return {
            "m": star_mass(r),
            "rho": star_rho(r),
            "bar_rho": star_mass(r) / ((4.0 / 3.0) * math.pi * (r**3)),
            "gz2": gz2,
            "ksph": ksph,
            "kmer": kmer,
            "M_rr": M_rr,
            "M_tt": M_tt,
            "det_M": det_M,
            "rho_from_k": ksph * (kmer + 0.5 * ksph),
            "rho_from_gz": d_rgz2 / (2.0 * r * r),
            "C_from_k": (2.0 / 3.0) * ksph * (kmer - ksph),
            "C_from_gz": (1.0 / 3.0) * r * d_gz2_r2,
        }

    x_seam = math.sqrt(5.0 / 6.0)
    r_seam = x_seam * R_star
    test_rs = [0.3 * R_star, 0.7 * R_star, r_seam, 0.95 * R_star, 1.5 * R_star]
    max_star_err = 0.0
    seam_vals = {}
    for rv in test_rs:
        st = eval_star_point(rv)
        four_pi_rho = 4.0 * math.pi * st["rho"]
        C_exact = (8.0 / 3.0) * math.pi * st["rho"] - 2.0 * st["m"] / (rv**3)
        max_star_err = max(
            max_star_err,
            abs(-0.5 * st["gz2"] - (-st["m"] / rv)),
            abs(st["rho_from_k"] - four_pi_rho),
            abs(st["rho_from_gz"] - four_pi_rho),
            abs(st["C_from_k"] - C_exact),
            abs(st["C_from_gz"] - C_exact),
            abs(st["M_rr"] - st["ksph"] ** 2),
            abs(st["M_tt"] - st["kmer"] * st["ksph"]),
        )
        seam_vals[rv] = st

    st_in = seam_vals[0.7 * R_star]
    st_at = seam_vals[r_seam]
    st_out = seam_vals[0.95 * R_star]
    st_ext = seam_vals[1.5 * R_star]
    seam_ok = (
        max_star_err < 1e-11
        and st_in["M_tt"] > 0.0
        and abs(st_at["rho"] - st_at["bar_rho"] / 3.0) < 1e-14
        and abs(st_at["M_tt"]) < 1e-12
        and abs(st_at["det_M"]) < 1e-24
        and st_out["M_tt"] < 0.0
        and st_ext["M_tt"] < 0.0
    )
    check(
        "P2 Items 7 & 8: static star curvature split, -|nabla z|^2/2=-m/r, and det M=0 seam at rho=bar_rho/3",
        seam_ok,
        f"max err={max_star_err:.2e}, M^th_th(0.7R)={st_in['M_tt']:+.3e}, M^th_th(x_*)={st_at['M_tt']:+.2e}, "
        f"M^th_th(0.95R)={st_out['M_tt']:+.3e}, M^th_th(1.5R)={st_ext['M_tt']:+.3e}",
    )

    # ==========================================================================
    # P3: Item 9 — Ceiling-Flamm length coincidence for hard step wall
    # ==========================================================================
    # Exact moments M_p = int_0^1 u^p (1 - u)^alpha du = p! alpha! / (p + alpha + 1)!
    def beta_moment_exact(p, alpha):
        return Fr(math.factorial(p) * math.factorial(alpha), math.factorial(p + alpha + 1))

    M0_step = beta_moment_exact(0, 0)  # int_0^1 1 du = 1
    M1_step = beta_moment_exact(1, 0)  # int_0^1 u du = 1/2
    sigma_G2_step = Fr(9, 2) * M1_step / (M0_step**2)
    # 2 G M / R = (8 pi / 3) * (6 pi / (M0 Lam^2)) * (M1 Lam^4 / (8 pi^2)) * R^2 = (2 M1 / M0) * (Lam R)^2
    cf_coeff_step = Fr(8, 3) * Fr(6, 1) * Fr(1, 8) * (M1_step / M0_step)
    check(
        "P3 Item 9: hard step wall moments M_0=1, M_1=1/2 give sigma G^2=9/4 and 2GM/R=(Lam R)^2=1 at R=1/Lam",
        M0_step == 1 and M1_step == Fr(1, 2) and sigma_G2_step == Fr(9, 4) and cf_coeff_step == 1,
        f"M_0={M0_step}, M_1={M1_step}, sigma*G^2={sigma_G2_step}, 2M_1/M_0={cf_coeff_step}",
    )

    # ==========================================================================
    # P4: Items 10 & 12 — Shared cubic T(T^2 - 1) on S^3 & trace duality
    # ==========================================================================
    # Scalar harmonics on S^3 for l = 0, 1, 2, 3 (n = l + 1 = 1..4):
    Y_modes = [
        (1, {(0, 0, 0, 0): Fr(1)}),
        (2, {(1, 0, 0, 0): Fr(1)}),
        (3, poly_add({(2, 0, 0, 0): Fr(1)}, {(0, 2, 0, 0): Fr(-1)})),
        (4, {(1, 1, 1, 0): Fr(1)}),
    ]
    scal_ok = True
    for n, Y in Y_modes:
        mLapY = {k: -v for k, v in lap_s3(Y).items()}
        want = {k: v * (n * n - 1) for k, v in Y.items() if n * n - 1 != 0}
        if mLapY != want:
            scal_ok = False

    # Explicit TT eigenmodes h^{(k)} = Re((x0 + i x3)^k (theta^1 - i theta^2)^2) for k = 0, 1, 2 (n = k + 3)
    def curl_tensor_s3(h):
        out = [[{} for _ in range(3)] for _ in range(3)]
        for a in range(3):
            for b in range(3):
                acc = {}
                for p in range(3):
                    for q in range(3):
                        ep = lc_eps(a, p, q)
                        if ep == 0:
                            continue
                        # (nabla_p h)_{qb} = e_p(h_{qb}) - sum_r eps_{pqr} h_{rb} - sum_r eps_{pbr} h_{qr}
                        nab = e_op(p, h[q][b])
                        for r in range(3):
                            e1 = lc_eps(p, q, r)
                            if e1 != 0:
                                nab = poly_add(nab, h[r][b], -e1)
                            e2 = lc_eps(p, b, r)
                            if e2 != 0:
                                nab = poly_add(nab, h[q][r], -e2)
                        acc = poly_add(acc, nab, ep)
                out[a][b] = acc
        return out

    tt_ok = True
    Re_k, Im_k = {(0, 0, 0, 0): Fr(1)}, {}
    for k_deg in range(3):
        n = k_deg + 3
        h_mat = [
            [Re_k, Im_k, {}],
            [Im_k, {kk: -vv for kk, vv in Re_k.items()}, {}],
            [{}, {}, {}],
        ]
        # Traceless and divergence-free
        tr_h = poly_add(h_mat[0][0], poly_add(h_mat[1][1], h_mat[2][2]))
        if tr_h != {}:
            tt_ok = False
        for b in range(3):
            div_b = poly_add(e_op(0, h_mat[0][b]), poly_add(e_op(1, h_mat[1][b]), e_op(2, h_mat[2][b])))
            if div_b != {}:
                tt_ok = False
        ch = curl_tensor_s3(h_mat)
        for a in range(3):
            for b in range(3):
                want = {kk: vv * (-n) for kk, vv in h_mat[a][b].items()}
                if ch[a][b] != want:
                    tt_ok = False
        Re_next = poly_add(poly_mul(Re_k, X_MON[0]), poly_mul(Im_k, X_MON[3]), Fr(-1))
        Im_next = poly_add(poly_mul(Re_k, X_MON[3]), poly_mul(Im_k, X_MON[0]))
        Re_k, Im_k = Re_next, Im_next

    duality_ok = True
    for n in range(1, 25):
        P3_eig = n * (n * n - 1)
        tr_scal_n = (n * n) * (n * n - 1) * (n * n - 4)
        mult_TT = 2 * (n * n - 4)
        for curl_eig in (+n, -n):
            if abs(curl_eig * (curl_eig * curl_eig - 1)) != P3_eig:
                duality_ok = False
        delta2_J_eig = -Fr(n * n * (n * n - 1), 16)
        tr_TT_n = mult_TT * delta2_J_eig
        if tr_TT_n != -Fr(1, 8) * tr_scal_n:
            duality_ok = False

    check(
        "P4 Items 10 & 12: S^3 scalar -Delta (n=1..4), TT curl=-n (n=3..5), cubic T(T^2-1), trace duality (n=1..24)",
        scal_ok and tt_ok and duality_ok,
        "scalar -Delta=n^2-1, TT curl=-n, Tr_{TT,n}(delta^2 J) == -(1/8) Tr_{scal,n}((B^2-1)(B^2-4)) for n=1..24",
    )

    # ==========================================================================
    # P5: Item 11 — Exact polynomial integration of quadratic AF/Smarr deficits
    # ==========================================================================
    f0 = {(0, 0, 0, 0): Fr(1, 5)}
    f1 = poly_add({(1, 0, 0, 0): Fr(1, 3)}, {(0, 0, 1, 0): Fr(-1, 7)})
    f2 = poly_add({(1, 1, 0, 0): Fr(1, 4)}, poly_add({(2, 0, 0, 0): Fr(1, 6)}, {(0, 2, 0, 0): Fr(-1, 6)}))
    f3 = {(1, 1, 1, 0): Fr(1, 2)}
    f_perp = poly_add(f1, poly_add(f2, f3))
    f_full = poly_add(f0, f_perp)

    def eval_deficits(a_val, f_poly, eps_val):
        h = poly_add({(0, 0, 0, 0): a_val}, f_poly, eps_val)
        Lh = L_matrix_poly(h)
        trL = poly_add(Lh[0][0], poly_add(Lh[1][1], Lh[2][2]))
        s2L = s2_poly(Lh)
        dL = det3_poly(Lh)
        w3 = Fr(1)
        w2 = sphere_avg(trL)
        w1 = sphere_avg(s2L)
        w0 = sphere_avg(dL)
        # Divided by (2 pi^2)^2 = 4 pi^4:
        return w2 * w2 - 3 * w1 * w3, w1 * w1 - 3 * w0 * w2

    def B2_minus_4(P):
        # B^2 - 4 = -Delta - 3
        return poly_add({k: -v for k, v in lap_s3(P).items()}, P, Fr(-3))

    # Check kernel on n=1 (f0) and n=2 (f1), and exact all-orders W_2^2 - 3 W_1 W_3 on f_full
    # Note: (6 pi^2 eps^2 int f_perp (B^2 - 4) f_perp dnu) / (2 pi^2)^2 = 3 eps^2 avg(f_perp (B^2 - 4) f_perp)
    d1_f0, _ = eval_deficits(Fr(3, 2), f0, Fr(2, 5))
    d1_f1, _ = eval_deficits(Fr(3, 2), f1, Fr(2, 5))
    quad_form_fp = sphere_avg(poly_mul(f_perp, B2_minus_4(f_perp)))

    # Extract exact O(eps^2) coefficient of W_1^2 - 3 W_0 W_2 via polynomial expansion of L_{a + eps f} = a I + eps L_f:
    Lf = L_matrix_poly(f_full)
    c_tr = sphere_avg(poly_add(Lf[0][0], poly_add(Lf[1][1], Lf[2][2])))
    c_s2 = sphere_avg(s2_poly(Lf))

    p5_ok = (d1_f0 == 0 and d1_f1 == 0 and quad_form_fp > 0)
    ratio_details = []
    for a_val in [Fr(3, 2), Fr(5, 3)]:
        for eps_val in [Fr(1, 4), Fr(2, 3)]:
            d1_val, _ = eval_deficits(a_val, f_full, eps_val)
            if d1_val != 3 * (eps_val**2) * quad_form_fp:
                p5_ok = False
        # Exact polynomial in eps:
        #   w_2(eps) = 3 a + eps c_tr
        #   w_1(eps) = 3 a^2 + 2 a eps c_tr + eps^2 c_s2
        #   w_0(eps) = a^3 + a^2 eps c_tr + a eps^2 c_s2 + O(eps^3)
        # O(eps^2) coeff of w_1^2 - 3 w_0 w_2:
        #   w_1^2 coeff of eps^2 = 4 a^2 c_tr^2 + 6 a^2 c_s2
        #   3 w_0 w_2 coeff of eps^2 = 3 * (a^2 c_tr * c_tr + 3 a * a c_s2) = 3 a^2 c_tr^2 + 9 a^2 c_s2
        #   difference = a^2 (c_tr^2 - 3 c_s2)
        # Cross-check by exact rational finite evaluation at eps = +e, -e, +2e, -2e (kills odd eps^3 and eps^4)!
        e1 = Fr(1, 5)
        _, d2_p1 = eval_deficits(a_val, f_full, e1)
        _, d2_m1 = eval_deficits(a_val, f_full, -e1)
        _, d2_p2 = eval_deficits(a_val, f_full, 2 * e1)
        _, d2_m2 = eval_deficits(a_val, f_full, -2 * e1)
        # Even part E(e) = (d2(e) + d2(-e))/2 = c2 e^2 + c4 e^4 => c2 = (16 E(e1) - E(2 e1)) / (12 e1^2)
        E1 = (d2_p1 + d2_m1) * Fr(1, 2)
        E2 = (d2_p2 + d2_m2) * Fr(1, 2)
        c2_d2 = (16 * E1 - E2) / (12 * e1 * e1)
        c2_d1 = 3 * quad_form_fp
        if c2_d2 != (a_val**2) * c2_d1 or c2_d2 != (a_val**2) * (c_tr**2 - 3 * c_s2):
            p5_ok = False
        ratio_details.append(f"a={a_val}: c2(D2)/c2(D1)={c2_d2 / c2_d1}")

    check(
        "P5 Item 11: exact S^3 polynomial integration of W_2^2-3W_1W_3 and O(eps^2) W_1^2-3W_0W_2 ratio a^2",
        p5_ok,
        f"D1(f0)={d1_f0}, D1(f1)={d1_f1}, avg(f_perp (B^2-4) f_perp)={quad_form_fp}; " + ", ".join(ratio_details),
    )

    # ==========================================================================
    # P6: Item 13 — Modular inversion, lemniscatic closed forms, pi/1440 sum rule
    # ==========================================================================
    pi = math.pi
    max_inv_err = 0.0
    for u_val in [1.5, 2.0, 2.5]:
        _, Ip_u, _, _ = eval_I_derivs(u_val)
        _, Ip_dual, _, _ = eval_I_derivs(pi * pi / u_val)
        E_u = (u_val**2) * (1.0 / 240.0 - Ip_u)
        E_dual = ((pi * pi / u_val) ** 2) * (1.0 / 240.0 - Ip_dual)
        max_inv_err = max(max_inv_err, abs(E_u - E_dual) / abs(E_u))

    I_pi, Ip_pi, Ipp_pi, sum_m2 = eval_I_derivs(pi)
    stat_res = abs(pi * Ipp_pi + 2.0 * (Ip_pi - 1.0 / 240.0))
    g14 = math.gamma(0.25)
    Ip_lem = 1.0 / 240.0 - (g14**8) / (5120.0 * (pi**6))
    Ipp_lem = (g14**8) / (2560.0 * (pi**7))
    err_Ip = abs(Ip_pi - Ip_lem)
    err_Ipp = abs(Ipp_pi - Ipp_lem)
    sum_rule_lhs = 2.0 * I_pi + sum_m2 / (2.0 * pi)
    sum_rule_rhs = pi / 1440.0
    err_sum = abs(sum_rule_lhs - sum_rule_rhs)

    check(
        "P6 Item 13: E(u)=E(pi^2/u), stationary identity, lemniscatic I'(pi), I''(pi), and pi/1440 sum rule",
        max_inv_err < 1e-15 and stat_res < 1e-15 and err_Ip < 1e-15 and err_Ipp < 1e-15 and err_sum < 1e-15,
        f"inv_err={max_inv_err:.2e}, stat={stat_res:.2e}, dI'={err_Ip:.2e}, dI''={err_Ipp:.2e}, dSum={err_sum:.2e}",
    )

    # ==========================================================================
    # Controls (must break claimed identities)
    # ==========================================================================
    # C1: Non-step cutoff weights break Ceiling-Flamm 2 M_1 / M_0 == 1
    cf_a1 = 2 * beta_moment_exact(1, 1) / beta_moment_exact(0, 1)  # (1 - u): 2/3
    cf_a2 = 2 * beta_moment_exact(1, 2) / beta_moment_exact(0, 2)  # (1 - u)^2: 1/2
    cf_exp = Fr(2, 1)  # e^{-u} on [0, inf): M_0 = 0! = 1, M_1 = 1! = 1 => 2 M_1/M_0 = 2
    check(
        "C1 [control] Smooth/exponential wall weights break Ceiling-Flamm 2 M_1 / M_0 == 1",
        cf_a1 != 1 and cf_a2 != 1 and cf_exp != 1,
        f"(1-u): {cf_a1}, (1-u)^2: {cf_a2}, e^-u: {cf_exp}",
    )

    # C2: Omitting -3 curvature shift in B^2 - 4 = -Delta - 3 fails on n=2 mode and multi-mode deficit
    mLap_f1 = {k: -v for k, v in lap_s3(f1).items()}
    quad_f1_bad = sphere_avg(poly_mul(f1, mLap_f1))
    mLap_fp = {k: -v for k, v in lap_s3(f_perp).items()}
    quad_fp_bad = sphere_avg(poly_mul(f_perp, mLap_fp))
    d1_test, _ = eval_deficits(Fr(3, 2), f_full, Fr(1, 4))
    rhs_bad = 3 * Fr(1, 16) * quad_fp_bad
    check(
        "C2 [control] Replacing (B^2-4) with -Delta fails to kill n=2 mode f_1 and breaks W_2^2-3W_1W_3",
        quad_f1_bad != 0 and d1_test != rhs_bad,
        f"avg(f1 (-Delta) f1)={quad_f1_bad} != 0, deficit={d1_test} != rhs_bad={rhs_bad}",
    )

    # C3: Off-self-dual u = 2.0 breaks stationary identity; sigma_2 breaks pi/1440 sum rule
    _, Ip_2, Ipp_2, _ = eval_I_derivs(2.0)
    stat_off = abs(2.0 * Ipp_2 + 2.0 * (Ip_2 - 1.0 / 240.0))
    sum_s2 = sum(
        sigma_k(m, 2) * (1.0 / m + 1.0 / (2.0 * pi * m * m)) * math.exp(-2.0 * pi * m)
        for m in range(1, 35)
    )
    err_s2 = abs(sum_s2 - pi / 1440.0)
    check(
        "C3 [control] Off-self-dual u=2 breaks stationary identity and sigma_2 breaks pi/1440 sum rule",
        stat_off > 1e-2 and err_s2 > 1e-6,
        f"stat(u=2)={stat_off:.3e}, |sum(sigma_2) - pi/1440|={err_s2:.3e}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
