#!/usr/bin/env python3
r"""test_3019_ext6_cubic_AF_and_mellin — All-orders cubic/quartic AF deficit, Ferus pairing, and Mellin identity.

Serves: derivation §104 (row 153), derivation §86.5 (row 164), G1 Cor. 4.4, MA Lemma 4.6(2),
  MB Prop. 5.14, and Cell 35.8. Note: polynomial helpers in this module are imported by
  test_3020_ext7_noether_ladder.py; all test execution stays inside if __name__ == "__main__".

Conventions:
  - Unit S^3 subset R^4 with left-invariant quaternion frame {e_0, e_1, e_2},
    Delta = e_0^2 + e_1^2 + e_2^2, B^2 = -Delta + 1, L_h = nabla^2 h + h gamma.
  - Surface quermassintegrals W_3 = int 1 dnu = 2 pi^2, W_2 = int tr(L_h) dnu, W_1 = int sigma_2(L_h) dnu,
    W_0 = int det(L_h) dnu; normalized w_k = W_k / (2 pi^2), def1 = w_2^2 - 3 w_1 w_3, def2 = w_1^2 - 3 w_0 w_2.
  - Completed zeta function Lambda(w) = pi^{-w/2} Gamma(w/2) zeta(w) satisfying Lambda(w) = Lambda(1 - w),
    so Lambda(2 - s) = Lambda(s - 1). Interleaf energy E(u) = u^2 (1/240 - I'(u)) with
    -I'(u) = sum_{m>=1} sigma_3(m) exp(-2 u m).
  - Parts 1-2 use exact rational arithmetic (fractions.Fraction); Part 3 uses float64 with explicit tolerances.

Pre-registered claims:
  P1 [exact] Reilly / MA Lemma 4.6(2) skewness pairing on non-zonal zero-mean finite dent
     zeta = (1/3)(x0^2 - 1/4) + (1/4) x0 x1 + (1/5) x0 x1 x2: avg(zeta) == 0, avg(det L_zeta) != 0,
     and avg(det L_zeta) == (1/3) avg(zeta sigma_2(L_zeta)).
  P2 [exact] All-orders volume-entropy deficit identity at finite amplitude (h = a(1 + zeta), a = 3/2):
     w_1^2 - 3 w_0 w_2 == a^2 (w_2^2 - 3 w_1 w_3) - 9 a^4 avg(det L_zeta) + (w_2^2 - 3 w_1 w_3)^2 / 9.
  P3 [exact] Ferus-potential skewness pairing on zonal quadrupole z = x0^2 - 1/4 with
     phi_q = -x0^4/6 - x0^2/4 + 1/32: (-Delta - 3) z == 5 z, tr(L_{phi_q}) == (1/2) sigma_2(L_z)
     identically on S^3, avg(det L_z) == -(2/3) avg(phi_q (B^2 - 4) z), and odd parity
     avg(det L_{-z}) == -avg(det L_z).
  P4 [numeric, tol 1e-13] Self-dual inversion E(u) == E(pi^2/u) for u in {1.5, 2.0, 2.5} (tol 1e-15),
     and completed-zeta Mellin identity at s in {2.5, 3.5, 4.2}: pi^{-s} M[E](s) computed by direct
     Simpson quadrature of the pi-split Mellin integral matches both the Dirichlet product
     pi^{-s} 2^{-(s+2)} Gamma(s+2) zeta(s+2) zeta(s-1) and (1/8)(s^2 - 1) Lambda(2+s) Lambda(2-s)
     within relative error 1e-13.
  C1 [control] Omitting the quartic term def1^2 / 9 or flipping the sign of -9 a^4 avg(det L_zeta)
     breaks the exact finite-amplitude identity for def2 = w_1^2 - 3 w_0 w_2.
  C2 [control] Flipping the quadratic term in phi_q (-x0^2/4 -> +x0^2/4) breaks both
     tr(L_phi) == (1/2) sigma_2(L_z) and the skewness pairing avg(det L_z) == -(2/3) avg(phi (B^2 - 4) z).
  C3 [control] Omitting the (s^2 - 1) factor or replacing Lambda(2 - s) with Lambda(s) breaks the
     completed-zeta Mellin identity against pi^{-s} M[E](s) by relative error > 0.1 at all test s.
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


# Exact polynomial integration engine on S^3 (self-contained; exported to test_3020)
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


def det3_poly(A):
    t1 = poly_mul(A[0][0], poly_add(poly_mul(A[1][1], A[2][2]), poly_mul(A[1][2], A[2][1]), Fr(-1)))
    t2 = poly_mul(A[0][1], poly_add(poly_mul(A[1][0], A[2][2]), poly_mul(A[1][2], A[2][0]), Fr(-1)))
    t3 = poly_mul(A[0][2], poly_add(poly_mul(A[1][0], A[2][1]), poly_mul(A[1][1], A[2][0]), Fr(-1)))
    return poly_add(poly_add(t1, t2, Fr(-1)), t3)


def s2_poly(A):
    trA = poly_add(A[0][0], poly_add(A[1][1], A[2][2]))
    trA2 = {}
    for i in range(3):
        for j in range(3):
            trA2 = poly_add(trA2, poly_mul(A[i][j], A[j][i]))
    raw = poly_add(poly_mul(trA, trA), trA2, Fr(-1))
    return {k: v * Fr(1, 2) for k, v in raw.items()}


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


def _lap_s3(P):
    return poly_add(e_op(0, e_op(0, P)), poly_add(e_op(1, e_op(1, P)), e_op(2, e_op(2, P))))


def _sigma3(m):
    return sum(d**3 for d in range(1, m + 1) if m % d == 0)


if __name__ == "__main__":
    # P1 & P2: Reilly / MA Lemma 4.6(2) skewness pairing and all-orders W_1^2 - 3 W_0 W_2 identity
    a_rad = Fr(3, 2)
    zeta = poly_add(
        poly_add({(2, 0, 0, 0): Fr(1, 3)}, {(0, 0, 0, 0): Fr(-1, 12)}),
        poly_add({(1, 1, 0, 0): Fr(1, 4)}, {(1, 1, 1, 0): Fr(1, 5)}),
    )
    avg_zeta = sphere_avg(zeta)
    h_poly = poly_add({(0, 0, 0, 0): a_rad}, zeta, a_rad)

    Lh = L_matrix_poly(h_poly)
    Lz = L_matrix_poly(zeta)
    tr_Lh = poly_add(Lh[0][0], poly_add(Lh[1][1], Lh[2][2]))
    s2_Lh = s2_poly(Lh)
    det_Lh = det3_poly(Lh)

    w3 = Fr(1)
    w2 = sphere_avg(tr_Lh)
    w1 = sphere_avg(s2_Lh)
    w0 = sphere_avg(det_Lh)
    def1 = w2**2 - 3 * w1 * w3
    def2 = w1**2 - 3 * w0 * w2

    s2_Lz = s2_poly(Lz)
    det_Lz = det3_poly(Lz)
    avg_det_Lz = sphere_avg(det_Lz)
    avg_z_s2 = sphere_avg(poly_mul(zeta, s2_Lz))

    check(
        "P1 Reilly / MA Lemma 4.6(2) pairing on non-zonal finite dent: avg(det L_zeta) == (1/3) avg(zeta sigma_2(L_zeta))",
        avg_zeta == 0 and avg_det_Lz != 0 and avg_det_Lz == avg_z_s2 / 3,
        f"avg(zeta)={avg_zeta}, avg(det L_zeta)={avg_det_Lz}, (1/3) avg(zeta s2)={avg_z_s2 / 3}",
    )

    rhs_def2 = (a_rad**2) * def1 - 9 * (a_rad**4) * avg_det_Lz + (def1**2) / 9
    check(
        "P2 Exact all-orders W_1^2 - 3 W_0 W_2 identity at finite amplitude (a=3/2)",
        def2 == rhs_def2,
        f"def2={def2}, rhs={rhs_def2}",
    )

    # P3: Ferus-potential skewness pairing on TT-free zonal quadrupole z = x0^2 - 1/4
    z_quad = poly_add({(2, 0, 0, 0): Fr(1)}, {(0, 0, 0, 0): Fr(-1, 4)})
    B2m4_z = poly_add({k: -v for k, v in _lap_s3(z_quad).items()}, z_quad, Fr(-3))
    diff_eig = poly_add(B2m4_z, {k: v * 5 for k, v in z_quad.items()}, Fr(-1))
    z_eig_ok = sphere_avg(poly_mul(diff_eig, diff_eig)) == 0

    Lz_q = L_matrix_poly(z_quad)
    avg_det_q = sphere_avg(det3_poly(Lz_q))
    avg_det_mq = sphere_avg(det3_poly(L_matrix_poly({k: -v for k, v in z_quad.items()})))

    phi_q = poly_add({(4, 0, 0, 0): Fr(-1, 6)}, poly_add({(2, 0, 0, 0): Fr(-1, 4)}, {(0, 0, 0, 0): Fr(1, 32)}))
    L_phi_q = L_matrix_poly(phi_q)
    tr_L_phi_q = poly_add(L_phi_q[0][0], poly_add(L_phi_q[1][1], L_phi_q[2][2]))
    half_s2_q = {k: v * Fr(1, 2) for k, v in s2_poly(Lz_q).items()}
    diff_ferus = poly_add(tr_L_phi_q, half_s2_q, Fr(-1))
    ferus_eq_zero = sphere_avg(poly_mul(diff_ferus, diff_ferus)) == 0
    rhs_ferus_skew = -Fr(2, 3) * sphere_avg(poly_mul(phi_q, B2m4_z))

    check(
        "P3 Ferus-potential skewness pairing on z=x0^2-1/4: tr(L_phi)=(1/2)sigma_2(L_z) and avg(det L_z)=-(2/3)avg(phi(B^2-4)z)",
        z_eig_ok and ferus_eq_zero and avg_det_q == rhs_ferus_skew and avg_det_mq == -avg_det_q,
        f"(B^2-4)z=5z on S^3: {z_eig_ok}, avg(det L_z)={avg_det_q}, rhs={rhs_ferus_skew}, avg(det L_-z)={avg_det_mq}",
    )

    # P4: Completed-zeta Mellin identity for E(u) = u^2 (1/240 - I'(u))
    s3_table = [_sigma3(m) for m in range(1, 36)]

    def minus_Ip(u):
        return sum(s3_table[m - 1] * math.exp(-2.0 * u * m) for m in range(1, 36))

    def E_of(u):
        return (u * u) * (1.0 / 240.0 + minus_Ip(u))

    pi = math.pi
    max_inv_err = 0.0
    for u_val in [1.5, 2.0, 2.5]:
        eu = E_of(u_val)
        ed = E_of(pi * pi / u_val)
        max_inv_err = max(max_inv_err, abs(eu - ed) / abs(eu))

    # Gauss-Legendre nodes/weights on [-1, 1] for high-precision Mellin quadrature
    def _gl_nodes(n):
        xs, ws = [], []
        m = (n + 1) // 2
        for i in range(m):
            z = math.cos(pi * (i + 0.75) / (n + 0.5))
            for _ in range(50):
                p1, p2 = 1.0, 0.0
                for j in range(1, n + 1):
                    p3, p2 = p2, p1
                    p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
                pp = n * (z * p1 - p2) / (z * z - 1.0)
                dz = p1 / pp
                z -= dz
                if abs(dz) < 1e-16:
                    break
            w = 2.0 / ((1.0 - z * z) * pp * pp)
            xs.append(-z); ws.append(w)
            if i != n - 1 - i:
                xs.append(z); ws.append(w)
        return xs, ws

    _GL_X, _GL_W = _gl_nodes(32)

    def mellin_quad_pi_s(s_val, u_max=28.0, n_panels=8):
        """Evaluate pi^{-s} M[E](s) via composite 32-node Gauss-Legendre quadrature of the pi-split Mellin integral."""
        acc = 0.0
        du = (u_max - pi) / n_panels
        for p_idx in range(n_panels):
            a_p = pi + p_idx * du
            b_p = a_p + du
            mid = 0.5 * (a_p + b_p)
            half = 0.5 * (b_p - a_p)
            for xi, wi in zip(_GL_X, _GL_W):
                u = mid + half * xi
                ratio = u / pi
                acc += wi * half * ((ratio**s_val) + (ratio ** (-s_val))) * u * minus_Ip(u)
        return acc + (pi * pi / 240.0) * (1.0 / (s_val - 2.0) - 1.0 / (s_val + 2.0))

    def zeta_dirichlet(x, N=50000):
        s = sum(k ** (-x) for k in range(1, N))
        s += N ** (1 - x) / (x - 1) + 0.5 * N ** (-x) + (x / 12.0) * N ** (-x - 1) - (x * (x + 1) * (x + 2) / 720.0) * N ** (-x - 3)
        return s

    def Lambda_pos(w):
        # Completed zeta Lambda(w) = pi^{-w/2} Gamma(w/2) zeta(w) for w > 1
        return (pi ** (-w / 2.0)) * math.gamma(w / 2.0) * zeta_dirichlet(w)

    max_rel_dir_lam = 0.0
    max_rel_quad_lam = 0.0
    for s_val in [2.5, 3.5, 4.2]:
        dir_val = (pi ** (-s_val)) * (2.0 ** (-(s_val + 2.0))) * math.gamma(s_val + 2.0) * zeta_dirichlet(s_val + 2.0) * zeta_dirichlet(s_val - 1.0)
        # Functional equation Lambda(2 - s) = Lambda(1 - (2 - s)) = Lambda(s - 1)
        lam_val = (1.0 / 8.0) * (s_val**2 - 1.0) * Lambda_pos(2.0 + s_val) * Lambda_pos(s_val - 1.0)
        quad_val = mellin_quad_pi_s(s_val)
        max_rel_dir_lam = max(max_rel_dir_lam, abs(dir_val - lam_val) / abs(lam_val))
        max_rel_quad_lam = max(max_rel_quad_lam, abs(quad_val - lam_val) / abs(lam_val))

    check(
        "P4 Modular inversion E(u)=E(pi^2/u) and completed-zeta Mellin identity pi^{-s} M[E](s)=(1/8)(s^2-1)Lambda(2+s)Lambda(2-s)",
        max_inv_err < 1e-15 and max_rel_dir_lam < 1e-13 and max_rel_quad_lam < 1e-13,
        f"inv_err={max_inv_err:.2e}, dir_vs_lam={max_rel_dir_lam:.2e}, quad_vs_lam={max_rel_quad_lam:.2e}",
    )

    # C1 [control]: Dropping quartic term or flipping cubic sign breaks all-orders def2 identity
    rhs_no_quartic = (a_rad**2) * def1 - 9 * (a_rad**4) * avg_det_Lz
    rhs_bad_cubic = (a_rad**2) * def1 + 9 * (a_rad**4) * avg_det_Lz + (def1**2) / 9
    check(
        "C1 [control] Omitting quartic term def1^2/9 or flipping cubic sign breaks finite-amplitude def2 identity",
        def2 != rhs_no_quartic and def2 != rhs_bad_cubic,
        f"res(no_quartic)={def2 - rhs_no_quartic}, res(bad_cubic)={def2 - rhs_bad_cubic}",
    )

    # C2 [control]: Perturbed Ferus potential breaks tr(L_phi)==(1/2)sigma_2(L_z) and skewness pairing
    phi_bad = poly_add({(4, 0, 0, 0): Fr(-1, 6)}, poly_add({(2, 0, 0, 0): Fr(1, 4)}, {(0, 0, 0, 0): Fr(1, 32)}))
    L_phi_bad = L_matrix_poly(phi_bad)
    tr_L_phi_bad = poly_add(L_phi_bad[0][0], poly_add(L_phi_bad[1][1], L_phi_bad[2][2]))
    diff_bad = poly_add(tr_L_phi_bad, half_s2_q, Fr(-1))
    l2_bad = sphere_avg(poly_mul(diff_bad, diff_bad))
    rhs_skew_bad = -Fr(2, 3) * sphere_avg(poly_mul(phi_bad, B2m4_z))
    check(
        "C2 [control] Perturbed Ferus potential (+x0^2/4) breaks tr(L_phi)=(1/2)sigma_2(L_z) and skewness pairing",
        l2_bad != 0 and avg_det_q != rhs_skew_bad,
        f"L2_err^2={l2_bad}, avg(det L_z)={avg_det_q} != rhs_bad={rhs_skew_bad}",
    )

    # C3 [control]: Omitting (s^2-1) or shifting Lambda(2-s) -> Lambda(s) breaks Mellin identity
    min_err_no_poly = float("inf")
    min_err_bad_arg = float("inf")
    for s_val in [2.5, 3.5, 4.2]:
        quad_val = mellin_quad_pi_s(s_val)
        bad_no_poly = (1.0 / 8.0) * Lambda_pos(2.0 + s_val) * Lambda_pos(s_val - 1.0)
        bad_arg = (1.0 / 8.0) * (s_val**2 - 1.0) * Lambda_pos(2.0 + s_val) * Lambda_pos(s_val)
        min_err_no_poly = min(min_err_no_poly, abs(quad_val - bad_no_poly) / abs(quad_val))
        min_err_bad_arg = min(min_err_bad_arg, abs(quad_val - bad_arg) / abs(quad_val))
    check(
        "C3 [control] Omitting (s^2-1) or shifting Lambda(2-s)->Lambda(s) breaks Mellin identity (>10% error)",
        min_err_no_poly > 0.1 and min_err_bad_arg > 0.1,
        f"min_rel_err(no s^2-1)={min_err_no_poly:.3f}, min_rel_err(Lambda(s))={min_err_bad_arg:.3f}",
    )

    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
