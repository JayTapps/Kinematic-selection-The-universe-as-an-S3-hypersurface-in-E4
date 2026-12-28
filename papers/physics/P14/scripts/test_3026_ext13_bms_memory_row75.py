#!/usr/bin/env python3
r"""test_3026_ext13_bms_memory_row75 — BMS supertranslations from placement, Bondi & Christodoulou memory, closed-leaf de Sitter tail, and classical soft theorem.

Serves:
  - Canon §106 (STATUS_LEDGER row 75; OPEN_PROBLEMS Row 75)
  - Cross-checks: §77.6(a) (celestial Mobius), §25/§25a (STATUS_LEDGER row 102),
    §19 Thm 19.1 & Cor. 19.2, §4.2, §84.1 (P2 & P5), STATUS_LEDGER row 70,
    §18 Thm 18.2 & Cor. 18.5, Prop. 4a.2d (depth-2 Poschl-Teller well)
  - Gemini notes Extension 13 (§4.11).

Conventions:
  - Lorentzian signature (-, +, +, +) for 4D Minkowski scattering / soft factor;
    unit S^2 subset R^3 and unit S^3 subset R^4 with exact rational polynomial
    algebra in fractions.Fraction; G = c = 1 unless G is written explicitly.
  - Global closed de Sitter conformal scale factor a(eta) = ell / cos(eta).
  - Exact arithmetic via fractions.Fraction where marked [exact]; numerical
    quadratures and finite differences use float64 with tolerances listed below.

Pre-registered claims:
  P1 [exact] Exact rational BMS_4 Lie algebra: direct differential-operator
     verification of SO(3,1) Lorentz bracket on (x_0, x_1, x_2); 4D Poincare
     ideal closure on ell = 0, 1 ([K_i, T(1)] = T(x_i), [K_i, T(x_j)] = delta_ij T(1));
     supertranslation ladder [K_z, T(P_2)] = (8/5) P_1 - (3/5) P_3 with harmonic
     support {1, 3}; 10 exact Jacobi triples across rotations, boosts, and
     ell = 0..3 supertranslations.
  P2 [exact] Exact §19 Thm 19.1 / Cor. 19.2 traceless Hessian operator T_AB[f]
     on S^2 (ell = 0..4): D^2 Y_ell = -ell(ell+1) Y_ell; T_AB[Y_ell] = 0 for
     ell <= 1; D^A D^B T_AB[Y_ell] = (1/2) ell(ell+1)(ell-1)(ell+2) Y_ell;
     parity-odd curl eps^{CA} D_C D^B T_AB[Y_ell] = 0; exact S^2 integral
     ||T[Y_ell]||^2 / ||Y_ell||^2 = (1/2) ell(ell+1)(ell-1)(ell+2).
  P3 [exact] Closed-leaf S^3 BMS parent (n = 1..5): exact S^3 traceless Hessian
     norm ||mathring L_{Y_n}||^2 / ||Y_n||^2 = (2/3)(n^2 - 1)(n^2 - 4), vanishing
     on the 5D E^4 placement kernel n = 1, 2.
  P4 [exact] Exact rational Bondi Green's function Legendre expansion (ell = 2..8):
     c_ell[(1 - x) ln((1 - x)/2)] = 2(2 ell + 1)/(ell(ell+1)(ell-1)(ell+2)) and
     Bondi operator inversion (1/2) ell(ell+1)(ell-1)(ell+2) c_ell = 2 ell + 1.
  P5 [exact + numeric, tol 5e-9] Exact rational Christodoulou nonlinear memory
     from §84.1 circular-binary quadrupole flux (5/16)(1 + 6 x^2 + x^4) =
     P_0 + (10/7) P_2 + (1/14) P_4: Method A (Bondi inversion: f_2 = -5/21,
     f_4 = -1/1260) and Method B (analytic rational Thorne integral) both give
     (h_c0, h_c2) = (17/24, 1/24), i.e. Delta h_+(iota) = (G Delta E_rad/(24 r))
     sin^2(iota)(17 + cos^2(iota)) and Delta h_x = 0; Method C (2D rotated
     quadrature at 6 inclinations 15..90 deg) matches to < 5e-9.
  P6 [exact + numeric, tol 1e-10] Unified massive/massless Bondi PDE, linear
     memory conservation, & §18 Condition (B): exact 4-momentum conservation in
     2->3 scattering; exact rational verification of
     D^A D^B T_AB[(1 - v.n) ln(1 - v.n)] = (1 - v^2)^2/(1 - v.n)^3 - 1 - 3(v.n)
     and exact moments m_0 = 1, m_1 = v at 3 rational (v, x) pairs, cross-checked
     by Simpson quadrature on all 4 massive particles (tol 1e-11); 3D ball
     average of p = 1 DC Christodoulou memory |Delta C_+| / r over B_L(0) at
     L = 10, 100 matches (3/(2 L)) <|Delta C_+|>_{S^2} (tol 1e-10).
  P7 [numeric, tol 2e-4] Closed-leaf global de Sitter retarded Green's function
     & memory tail (Prop. 4a.2d): for n = 2..10, Poschl-Teller modes v_n^+/-
     satisfy Wronskian 2i n(n^2 - 1) (tol 1e-12), mode-sum identity for
     g_n(eta, eta') (tol 1e-14), ODE (d_eta^2 + n^2 - 2 sec^2(eta)) g_n = 0
     (tol 1e-8), and initial data g_n = 0, d_eta g_n = 1 (tol 1e-11); Cesaro
     real-space S^3 tail matches (1/(4 pi)) theta(Delta_eta - chi) inside and 0
     outside the light cone (tol 2e-4); 1/sin(chi) curvature series matches to
     1e-9; global de Sitter a(eta) = ell / cos(eta) light-cone strain ratio to
     1/D_L equals 1 + z = a(eta)/a(eta') (tol 1e-14).
  P8 [numeric, tol 1e-9] Weinberg classical soft theorem, universal G, & closed-
     leaf IR-gapped soft integral: Fourier transform of step + oscillatory burst
     matches analytic formula (tol 1e-11) and lim_{w->0}(-i w h_tilde(w)) = Delta_h
     (tol 1e-9); 2->3 Weinberg soft factor matches Braginsky-Thorne memory
     (tol 1e-14) and is gauge-invariant (delta S^(0) < 1e-14) for universal G;
     closed-leaf IR gap omega_min = sqrt(6)/a yields finite regulated soft
     integral scaling logarithmically as N_soft(10 a) - N_soft(a) = ln(10)
     (tol 1e-4).
  P9 [exact + numeric, rel tol 1e-13] §25a (Row 102) restacking vs ell >= 2 BMS
     physical shear: E^4 dot products of d_tau X, d_chi X for
     X = (a sin chi n, -a cos chi + V) match ADM g_00 = N^2 + g_{chi chi}(N^chi)^2
     and g_{0 chi} = g_{chi chi} N^chi (exact); Simpson quadrature of swept
     kinetic integral matches 2 pi^2 a^3 (da^2 + dV^2) (rel tol 1e-13, strictly
     minimized at dV = 0); applying exact surface_hess_S2 to eps P_2 at equator
     (1, 0, 0) yields T_{th th}[P_2] = 3/2, Delta C_{th th} = -3/10,
     Delta L / L = -3/2000 != 0, whereas ell = 0, 1 give T_{th th} = 0.

Controls (must violate the claimed identity/bound):
  C1 [control] Perturbing the BMS conformal weight from 1/2 to 1 breaks 4D
     Poincare ideal closure on ell = 0, 1 (spills into ell = 2); flipping the
     boost commutator sign [K_i, K_j] breaks the BMS Jacobi identity; a parity-odd
     magnetic shear T^{mag}_AB = eps_{(A}^C T_{B)C}[Y_2] has nonzero curl
     eps^{CA} D_C D^B T^{mag}_AB != 0.
  C2 [control] Perturbing the quadrupole flux anisotropy from (1 + 6 x^2 + x^4)
     to (1 + 4 x^2 + x^4) breaks the Wiseman-Will ratio h_c0/h_c2 = 17, and a
     non-decaying p = 0 DC step fails the 1/L -> 0 ball-average decay.
  C3 [control] Perturbing the Poschl-Teller potential depth from 2 sec^2(eta) to
     3 sec^2(eta) causes g_n to fail the ODE by O(1), and dropping the tail term
     (b_n = 0) gives 0 != 1/(4 pi) inside the light cone.
  C4 [control] Breaking universality of G (G_photon = 1.1 != 1.0) in the 2->3
     Weinberg soft factor violates gauge invariance (delta S^(0) > 0.05).
  C5 [control] Superluminal restacking |dV| > da (dV = 2 da) violates Thm 3.1
     monotone advance (lapse N(chi = 0) < 0).
"""

import cmath
from fractions import Fraction as Fr
import math
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# =============================================================================
# Exact Rational Polynomial Algebra on S^2 (dim=3) and S^3 (dim=4)
# =============================================================================

def poly_add(a, b, sign=Fr(1)):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fr(0)) + sign * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_scale(a, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in a.items()}


def poly_mul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(i + j for i, j in zip(k1, k2))
            nv = out.get(k, Fr(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_diff(a, var):
    out = {}
    for k, v in a.items():
        e = k[var]
        if e > 0:
            nk = list(k)
            nk[var] = e - 1
            out[tuple(nk)] = v * e
    return out


def poly_laplacian(a, dim):
    out = {}
    for var in range(dim):
        d2 = poly_diff(poly_diff(a, var), var)
        out = poly_add(out, d2)
    return out


def poly_euler(a):
    """Euler degree operator x . grad f."""
    out = {}
    for k, v in a.items():
        deg = sum(k)
        if deg:
            out[k] = v * deg
    return out


def poly_eval(a, pt):
    tot = Fr(0)
    for k, v in a.items():
        term = v
        for ci, ei in zip(pt, k):
            if ei:
                term *= ci ** ei
        tot += term
    return tot


def dbl_fact(n):
    res = 1
    while n > 1:
        res *= n
        n -= 2
    return res


def sphere_integral_S2(poly):
    """Exact integral over unit S^2 divided by 4*pi (average on S^2)."""
    tot = Fr(0)
    for (a, b, c), coeff in poly.items():
        if a % 2 == 1 or b % 2 == 1 or c % 2 == 1:
            continue
        num = dbl_fact(a - 1) * dbl_fact(b - 1) * dbl_fact(c - 1)
        den = dbl_fact(a + b + c + 1)
        tot += coeff * Fr(num, den)
    return tot


def sphere_integral_S3(poly):
    """Exact integral over unit S^3 divided by 2*pi^2 (average on S^3)."""
    tot = Fr(0)
    for (a, b, c, d), coeff in poly.items():
        if (a | b | c | d) & 1:
            continue
        ia, ib, ic, id_ = a // 2, b // 2, c // 2, d // 2
        s = ia + ib + ic + id_
        num = dbl_fact(a - 1) * dbl_fact(b - 1) * dbl_fact(c - 1) * dbl_fact(d - 1)
        den = (1 << s) * math.factorial(s + 1)
        tot += coeff * Fr(num, den)
    return tot


def r2_poly(dim):
    out = {}
    for i in range(dim):
        k = [0] * dim
        k[i] = 2
        out[tuple(k)] = Fr(1)
    return out


def reduce_on_sphere(poly, dim):
    """Reduce a polynomial modulo (r^2 - 1) to its unique harmonic decomposition sum_l H_l(x)."""
    by_deg = {}
    for k, v in poly.items():
        d = sum(k)
        by_deg.setdefault(d, {})[k] = v

    r2 = r2_poly(dim)

    def decomp_homog(P, d):
        if not P or d < 2:
            return {0: P} if P else {}
        lapP = poly_laplacian(P, dim)
        if not lapP:
            return {0: P}
        sub = decomp_full(lapP, d - 2)
        out_full = {}
        rem = dict(P)
        for m, A_harm in sorted(sub.items()):
            k = m + 1
            j = d - 2 * k
            factor = Fr(2 * k * (2 * j + dim + 2 * k - 2))
            B_harm = poly_scale(A_harm, Fr(1) / factor)
            out_full[k] = B_harm
            rp = {tuple([0] * dim): Fr(1)}
            for _ in range(k):
                rp = poly_mul(rp, r2)
            rem = poly_add(rem, poly_mul(rp, B_harm), Fr(-1))
        if rem:
            out_full[0] = rem
        return out_full

    def decomp_full(P, d):
        if not P:
            return {}
        if d < 2:
            return {0: P}
        return decomp_homog(P, d)

    harm_by_ell = {}
    for d, P in by_deg.items():
        full = decomp_full(P, d)
        for k, H in full.items():
            ell = d - 2 * k
            harm_by_ell[ell] = poly_add(harm_by_ell.get(ell, {}), H)

    res = {}
    for ell, H in harm_by_ell.items():
        if poly_laplacian(H, dim):
            raise ValueError(f"Non-harmonic component at ell={ell}")
        res = poly_add(res, H)
    return res, harm_by_ell


# Shared S^2 exact differential operators (used in Part 1 and Part 5)
def make_s2_operators():
    def x_var(i):
        k = [0, 0, 0]
        k[i] = 1
        return {tuple(k): Fr(1)}

    X = [x_var(0), x_var(1), x_var(2)]
    ONE = {(0, 0, 0): Fr(1)}

    def proj_P(i, j):
        p = poly_scale(poly_mul(X[i], X[j]), Fr(-1))
        if i == j:
            p = poly_add(p, ONE)
        return p

    def surface_grad_S2(f):
        eu = poly_euler(f)
        return [poly_add(poly_diff(f, i), poly_mul(X[i], eu), Fr(-1)) for i in range(3)]

    def surface_hess_S2(f):
        Df = surface_grad_S2(f)
        dDf = [[poly_diff(Df[b], a) for b in range(3)] for a in range(3)]
        H = [[{} for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                val = {}
                for a in range(3):
                    Pia = proj_P(i, a)
                    for b in range(3):
                        Pjb = proj_P(j, b)
                        val = poly_add(val, poly_mul(Pia, poly_mul(Pjb, dDf[a][b])))
                H[i][j], _ = reduce_on_sphere(val, 3)
        return H

    def traceless_hess_S2(f):
        H = surface_hess_S2(f)
        trH = poly_add(poly_add(H[0][0], H[1][1]), H[2][2])
        trH, _ = reduce_on_sphere(trH, 3)
        T = [
            [reduce_on_sphere(poly_add(H[i][j], poly_mul(proj_P(i, j), trH), Fr(-1, 2)), 3)[0] for j in range(3)]
            for i in range(3)
        ]
        return T, trH

    def surface_div_vec_S2(V):
        val = {}
        for i in range(3):
            for a in range(3):
                val = poly_add(val, poly_mul(proj_P(i, a), poly_diff(V[i], a)))
        red, _ = reduce_on_sphere(val, 3)
        return red

    def surface_div_sym2_S2(T):
        raw = [{} for _ in range(3)]
        for a in range(3):
            for j in range(3):
                for b in range(3):
                    raw[a] = poly_add(raw[a], poly_mul(proj_P(j, b), poly_diff(T[a][j], b)))
        out = [{} for _ in range(3)]
        for i in range(3):
            for a in range(3):
                out[i] = poly_add(out[i], poly_mul(proj_P(i, a), raw[a]))
            out[i], _ = reduce_on_sphere(out[i], 3)
        return out

    def surface_curl_vec_S2(V):
        val = {}
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            val = poly_add(val, poly_mul(X[i], poly_add(poly_diff(V[k], j), poly_diff(V[j], k), Fr(-1))))
        red, _ = reduce_on_sphere(val, 3)
        return red

    return X, ONE, proj_P, traceless_hess_S2, surface_div_sym2_S2, surface_div_vec_S2, surface_curl_vec_S2


# =============================================================================
# PART 1: Exact Rational BMS_4 Algebra, §19 T_AB[f], & Closed-Leaf S^3 Parent
# =============================================================================

def part1_bms_algebra_and_s3_parent():
    print("=== Part 1: Exact Rational BMS_4 Algebra, §19 T_AB[f], & Closed-Leaf S^3 Parent ===")
    X, ONE, proj_P, traceless_hess_S2, surface_div_sym2_S2, surface_div_vec_S2, surface_curl_vec_S2 = make_s2_operators()

    def apply_J(i, f):
        j, k = (i + 1) % 3, (i + 2) % 3
        t1 = poly_mul(X[j], poly_diff(f, k))
        t2 = poly_mul(X[k], poly_diff(f, j))
        return poly_add(t1, t2, Fr(-1))

    def apply_K(i, f):
        t1 = poly_diff(f, i)
        t2 = poly_mul(X[i], poly_euler(f))
        return poly_add(t1, t2, Fr(-1))

    def apply_Y(Y, f):
        out = {}
        for i in range(3):
            if Y[i] != 0:
                out = poly_add(out, poly_scale(apply_J(i, f), Y[i]))
            if Y[3 + i] != 0:
                out = poly_add(out, poly_scale(apply_K(i, f), Y[3 + i]))
        red, _ = reduce_on_sphere(out, 3)
        return red

    def div_Y(Y):
        out = {}
        for i in range(3):
            if Y[3 + i] != 0:
                out = poly_add(out, poly_scale(X[i], Fr(-2) * Y[3 + i]))
        return out

    lorentz_diff_ok = True

    def lorentz_bracket(Y1, Y2):
        nonlocal lorentz_diff_ok
        r1, b1 = Y1[:3], Y1[3:]
        r2, b2 = Y2[:3], Y2[3:]

        def cross(u, v):
            return (
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            )

        c_rr = cross(r1, r2)
        c_bb = cross(b1, b2)
        c_rb = cross(r1, b2)
        c_br = cross(b1, r2)
        Y_out = tuple(-c_rr[i] + c_bb[i] for i in range(3)) + tuple(-c_rb[i] - c_br[i] for i in range(3))
        for idx in range(3):
            lhs = poly_add(apply_Y(Y1, apply_Y(Y2, X[idx])), apply_Y(Y2, apply_Y(Y1, X[idx])), Fr(-1))
            rhs = apply_Y(Y_out, X[idx])
            if poly_add(lhs, rhs, Fr(-1)) != {}:
                lorentz_diff_ok = False
        return Y_out

    def bms_bracket(xi1, xi2, weight=Fr(1, 2)):
        Y1, f1 = xi1
        Y2, f2 = xi2
        Y_out = lorentz_bracket(Y1, Y2)
        t1 = apply_Y(Y1, f2)
        t2 = apply_Y(Y2, f1)
        t3 = poly_mul(f2, div_Y(Y1))
        t4 = poly_mul(f1, div_Y(Y2))
        f_raw = poly_add(t1, t2, Fr(-1))
        f_raw = poly_add(f_raw, t3, -weight)
        f_raw = poly_add(f_raw, t4, +weight)
        f_out, _ = reduce_on_sphere(f_raw, 3)
        return (Y_out, f_out)

    ZERO_Y = (Fr(0),) * 6
    J = [tuple(Fr(1 if k == i else 0) for k in range(6)) for i in range(3)]
    K = [tuple(Fr(1 if k == 3 + i else 0) for k in range(6)) for i in range(3)]

    # P1: 4D Poincare ideal closure on ell=0,1; [K_z, T(P_2)] ladder; 10 Jacobi triples
    poincare_ok = True
    for i in range(3):
        yb, fb = bms_bracket((K[i], {}), (ZERO_Y, ONE))
        poincare_ok = poincare_ok and (yb == ZERO_Y and fb == X[i])
        for j in range(3):
            yb2, fb2 = bms_bracket((K[i], {}), (ZERO_Y, X[j]))
            target = ONE if i == j else {}
            poincare_ok = poincare_ok and (yb2 == ZERO_Y and fb2 == target)

    P2_z, _ = reduce_on_sphere(poly_add(poly_scale(poly_mul(X[2], X[2]), Fr(3, 2)), poly_scale(ONE, Fr(-1, 2))), 3)
    _, f_mix = bms_bracket((K[2], {}), (ZERO_Y, P2_z))
    _, harm_mix = reduce_on_sphere(f_mix, 3)
    P3_z, _ = reduce_on_sphere(
        poly_add(poly_scale(poly_mul(X[2], poly_mul(X[2], X[2])), Fr(5, 2)), poly_scale(X[2], Fr(-3, 2))), 3
    )
    expected_mix = poly_add(poly_scale(X[2], Fr(8, 5)), poly_scale(P3_z, Fr(-3, 5)))
    ladder_ok = (poly_add(f_mix, expected_mix, Fr(-1)) == {}) and (set(harm_mix.keys()) == {1, 3})

    Y2_xy = poly_mul(X[0], X[1])
    Y3_xyz = poly_mul(X[0], poly_mul(X[1], X[2]))
    gens = [(J[0], ONE), (K[1], X[0]), (K[2], P2_z), (J[2], Y2_xy), (ZERO_Y, Y3_xyz)]
    jacobi_count = 0
    jacobi_ok = True
    for a in range(len(gens)):
        for b in range(a + 1, len(gens)):
            for c in range(b + 1, len(gens)):
                A, B, C = gens[a], gens[b], gens[c]
                t1 = bms_bracket(A, bms_bracket(B, C))
                t2 = bms_bracket(B, bms_bracket(C, A))
                t3 = bms_bracket(C, bms_bracket(A, B))
                Y_sum = tuple(t1[0][i] + t2[0][i] + t3[0][i] for i in range(6))
                f_sum = poly_add(poly_add(t1[1], t2[1]), t3[1])
                if Y_sum != ZERO_Y or f_sum != {}:
                    jacobi_ok = False
                jacobi_count += 1

    check(
        "P1 Exact rational BMS_4 algebra: SO(3,1), Poincare ideal, P_2 ladder, & 10 Jacobi triples",
        lorentz_diff_ok and poincare_ok and ladder_ok and jacobi_ok and jacobi_count == 10,
        f"lorentz_ok={lorentz_diff_ok}, poincare_ok={poincare_ok}, P2_support={sorted(harm_mix.keys())}, jacobi={jacobi_count}/10",
    )

    # P2: §19 Thm 19.1 / Cor. 19.2 traceless Hessian T_AB[f] on S^2 (ell = 0..4)
    Y_s2_samples = [
        (0, ONE),
        (1, X[2]),
        (2, poly_add(poly_mul(X[0], X[0]), poly_mul(X[1], X[1]), Fr(-1))),
        (3, poly_mul(X[0], poly_mul(X[1], X[2]))),
        (4, reduce_on_sphere(poly_mul(X[0], poly_mul(X[0], poly_mul(X[1], X[2]))), 3)[1][4]),
    ]
    eigs_s2 = []
    p2_ok = True
    T_ell2 = None
    for ell, f in Y_s2_samples:
        T, trH = traceless_hess_S2(f)
        if ell == 2:
            T_ell2 = T
        lap_ok = poly_add(trH, poly_scale(f, Fr(ell * (ell + 1)))) == {}
        ker_ok = True if ell > 1 else all(T[i][j] == {} for i in range(3) for j in range(3))
        divT = surface_div_sym2_S2(T)
        div2T = surface_div_vec_S2(divT)
        curl_divT = surface_curl_vec_S2(divT)
        expected_eig = Fr(ell * (ell + 1) * (ell - 1) * (ell + 2), 2)
        eig_ok = poly_add(div2T, poly_scale(f, -expected_eig)) == {}
        curl_ok = curl_divT == {}
        T2 = {}
        for i in range(3):
            for j in range(3):
                T2 = poly_add(T2, poly_mul(T[i][j], T[i][j]))
        ratio = sphere_integral_S2(T2) / sphere_integral_S2(poly_mul(f, f))
        p2_ok = p2_ok and lap_ok and ker_ok and eig_ok and curl_ok and (ratio == expected_eig)
        eigs_s2.append((ell, expected_eig))

    check(
        "P2 Exact §19 S^2 shear operator T_AB[Y_ell] (ell=0..4): eigenvalues, norm, & zero curl",
        p2_ok,
        ", ".join(f"ell={e}:{v}" for e, v in eigs_s2),
    )

    # C1 [control]: (a) BMS weight w=1 breaks 4D Poincare ideal on ell=0,1 (spills to ell=2);
    # (b) flipping boost commutator sign [K_i, K_j] -> -eps_{ijk} J_k breaks BMS Jacobi identity;
    # (c) parity-odd magnetic shear T^mag has nonzero curl.
    _, fb_bad = bms_bracket((K[2], {}), (ZERO_Y, X[2]), weight=Fr(1))
    _, harm_bad = reduce_on_sphere(fb_bad, 3)
    poincare_broken = (2 in harm_bad)

    def bms_bracket_bad_boost(xi1, xi2):
        Y1, f1 = xi1
        Y2, f2 = xi2
        r1, b1 = Y1[:3], Y1[3:]
        r2, b2 = Y2[:3], Y2[3:]
        def cr(u, v):
            return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
        c_rr, c_bb, c_rb, c_br = cr(r1, r2), cr(b1, b2), cr(r1, b2), cr(b1, r2)
        # Flipped sign on c_bb: -c_rr - c_bb instead of -c_rr + c_bb
        Y_out = tuple(-c_rr[i] - c_bb[i] for i in range(3)) + tuple(-c_rb[i] - c_br[i] for i in range(3))
        f_raw = poly_add(apply_Y(Y1, f2), apply_Y(Y2, f1), Fr(-1))
        f_raw = poly_add(f_raw, poly_mul(f2, div_Y(Y1)), Fr(-1, 2))
        f_raw = poly_add(f_raw, poly_mul(f1, div_Y(Y2)), Fr(1, 2))
        f_out, _ = reduce_on_sphere(f_raw, 3)
        return (Y_out, f_out)

    A_j, B_j, C_j = (K[0], {}), (K[1], {}), (ZERO_Y, X[0])
    tb1 = bms_bracket_bad_boost(A_j, bms_bracket_bad_boost(B_j, C_j))
    tb2 = bms_bracket_bad_boost(B_j, bms_bracket_bad_boost(C_j, A_j))
    tb3 = bms_bracket_bad_boost(C_j, bms_bracket_bad_boost(A_j, B_j))
    jacobi_bad_f = poly_add(poly_add(tb1[1], tb2[1]), tb3[1])

    eps3 = [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]
    J_op = [[{} for _ in range(3)] for _ in range(3)]
    for (i, k, a), sgn in eps3:
        J_op[i][a] = poly_add(J_op[i][a], poly_scale(X[k], Fr(sgn)))
    T_mag = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = {}
            for a in range(3):
                acc = poly_add(acc, poly_mul(J_op[i][a], T_ell2[a][j]), Fr(1, 2))
                acc = poly_add(acc, poly_mul(J_op[j][a], T_ell2[a][i]), Fr(1, 2))
            T_mag[i][j], _ = reduce_on_sphere(acc, 3)
    curl_mag = surface_curl_vec_S2(surface_div_sym2_S2(T_mag))
    check(
        "C1 [control] w=1 breaks Poincare ideal; flipped [K,K] breaks Jacobi; T^mag has nonzero curl",
        poincare_broken and (jacobi_bad_f != {}) and (curl_mag != {}),
        f"w=1 [K_z,T(z)] ell={sorted(harm_bad.keys())}, bad-boost jacobi_terms={len(jacobi_bad_f)}, curl_mag_terms={len(curl_mag)}",
    )

    # P3: Closed-leaf S^3 parent ||mathring L_{Y_n}||^2 / ||Y_n||^2 == (2/3)(n^2 - 1)(n^2 - 4)
    X4 = [{tuple(1 if k == i else 0 for k in range(4)): Fr(1)} for i in range(4)]
    ONE4 = {(0, 0, 0, 0): Fr(1)}

    def proj_P4(i, j):
        p = poly_scale(poly_mul(X4[i], X4[j]), Fr(-1))
        if i == j:
            p = poly_add(p, ONE4)
        return p

    def surface_grad_S3(f):
        eu = poly_euler(f)
        return [poly_add(poly_diff(f, i), poly_mul(X4[i], eu), Fr(-1)) for i in range(4)]

    def traceless_hess_norm_S3(f):
        Df = surface_grad_S3(f)
        dDf = [[poly_diff(Df[b], a) for b in range(4)] for a in range(4)]
        H = [[{} for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                val = {}
                for a in range(4):
                    Pia = proj_P4(i, a)
                    for b in range(4):
                        val = poly_add(val, poly_mul(Pia, poly_mul(proj_P4(j, b), dDf[a][b])))
                H[i][j], _ = reduce_on_sphere(val, 4)
        trH = {}
        for i in range(4):
            trH = poly_add(trH, H[i][i])
        trH, _ = reduce_on_sphere(trH, 4)
        L0_sq = {}
        for i in range(4):
            for j in range(4):
                t = poly_add(H[i][j], poly_mul(proj_P4(i, j), trH), Fr(-1, 3))
                L0_sq = poly_add(L0_sq, poly_mul(t, t))
        return sphere_integral_S3(L0_sq) / sphere_integral_S3(poly_mul(f, f))

    s3_samples = [
        (1, ONE4),
        (2, X4[0]),
        (3, poly_mul(X4[0], X4[1])),
        (4, poly_mul(X4[0], poly_mul(X4[1], X4[2]))),
        (5, poly_mul(X4[0], poly_mul(X4[1], poly_mul(X4[2], X4[3])))),
    ]
    s3_ratios = []
    p3_ok = True
    for n, f in s3_samples:
        r_val = traceless_hess_norm_S3(f)
        target = Fr(2 * (n * n - 1) * (n * n - 4), 3)
        p3_ok = p3_ok and (r_val == target)
        s3_ratios.append((n, r_val))

    check(
        "P3 Closed-leaf S^3 traceless Hessian norm (2/3)(n^2-1)(n^2-4) for n=1..5",
        p3_ok,
        ", ".join(f"n={n}:{v}" for n, v in s3_ratios),
    )


# =============================================================================
# PART 2: Bondi Balance Law, Linear Memory, & Exact Rational Christodoulou Memory
# =============================================================================

def part2_bondi_and_christodoulou():
    print("\n=== Part 2: Bondi Green's Function, Christodoulou Memory, Linear Memory, & §18 Condition (B) ===")

    def legendre_in_u(ell):
        p_prev = [Fr(1)]
        if ell == 0:
            return p_prev
        p_curr = [Fr(1), Fr(-2)]
        if ell == 1:
            return p_curr
        for l in range(1, ell):
            p_next = [Fr(0)] * (l + 2)
            for k, v in enumerate(p_curr):
                p_next[k] += Fr(2 * l + 1) * v
                p_next[k + 1] += Fr(-2 * (2 * l + 1)) * v
            for k, v in enumerate(p_prev):
                p_next[k] -= Fr(l) * v
            p_next = [v / Fr(l + 1) for v in p_next]
            p_prev, p_curr = p_curr, p_next
        return p_curr

    # P4: Exact rational Bondi Green's function Legendre coefficients for ell = 2..8
    p4_ok = True
    for ell in range(2, 9):
        coeffs = legendre_in_u(ell)
        integral = Fr(4) * sum(c * Fr(-1, (k + 2) ** 2) for k, c in enumerate(coeffs))
        c_ell = Fr(2 * ell + 1, 2) * integral
        target = Fr(2 * (2 * ell + 1), ell * (ell + 1) * (ell - 1) * (ell + 2))
        bondi_lhs = Fr(1, 2) * ell * (ell + 1) * (ell - 1) * (ell + 2) * c_ell
        p4_ok = p4_ok and (c_ell == target) and (bondi_lhs == Fr(2 * ell + 1))
    check(
        "P4 Exact rational Bondi Green's function c_ell[(1-x)ln((1-x)/2)] & inversion (ell=2..8)",
        p4_ok,
        "7/7 modes ell=2..8 match 2(2ell+1)/(ell(ell+1)(ell-1)(ell+2)) with exact 0 residual",
    )

    # P5: Christodoulou nonlinear memory from §84.1 circular-binary quadrupole flux by 3 methods
    lhs_poly = (Fr(5, 16), Fr(30, 16), Fr(5, 16))
    a0, a2, a4 = Fr(1), Fr(10, 7), Fr(1, 14)
    rhs_poly = (
        a0 * Fr(1) + a2 * Fr(-1, 2) + a4 * Fr(3, 8),
        a2 * Fr(3, 2) + a4 * Fr(-30, 8),
        a4 * Fr(35, 8),
    )
    f2 = Fr(-4) * a2 / Fr(2 * 3 * 1 * 4)
    f4 = Fr(-4) * a4 / Fr(4 * 5 * 3 * 6)
    h_c0 = -(f2 * Fr(3) + f4 * Fr(-15, 2))
    h_c2 = -(f4 * Fr(105, 2))

    # Method B: Exact rational analytic integration of rotated Thorne/Christodoulou integral
    I_1_u2 = Fr(4, 3)
    I_1_u2_sq = Fr(16, 15)
    I_u2_1_u2 = Fr(4, 15)
    pref = Fr(5, 16)
    b_c0 = pref * (Fr(3, 2) * I_1_u2 + Fr(1, 4) * I_1_u2_sq)
    b_c2 = pref * (Fr(-1, 4) * I_1_u2_sq + Fr(3, 2) * I_u2_1_u2)

    # Method C: Direct 2D rotated quadrature at 6 inclinations iota = 15..90 deg
    max_quad_err = 0.0
    for deg in [15, 30, 45, 60, 75, 90]:
        iota = math.radians(deg)
        si, ci = math.sin(iota), math.cos(iota)
        n_a, n_b = 120, 64
        du, db = 2.0 / n_a, 2.0 * math.pi / n_b
        tot_plus = 0.0
        tot_cross = 0.0
        for ia in range(n_a + 1):
            u = -1.0 + ia * du
            w_a = (1.0 if ia in (0, n_a) else (4.0 if ia % 2 == 1 else 2.0)) * du / 3.0
            sa = math.sqrt(max(0.0, 1.0 - u * u))
            for ib in range(n_b):
                b = ib * db
                zp = -sa * math.cos(b) * si + u * ci
                flux = (5.0 / (64.0 * math.pi)) * (1.0 + 6.0 * zp * zp + zp ** 4)
                tot_plus += 4.0 * flux * 0.5 * (1.0 + u) * math.cos(2.0 * b) * w_a * db
                tot_cross += 4.0 * flux * 0.5 * (1.0 + u) * math.sin(2.0 * b) * w_a * db
        exact_plus = (si ** 2) * (17.0 + ci ** 2) / 24.0
        max_quad_err = max(max_quad_err, abs(tot_plus - exact_plus), abs(tot_cross))

    p5_ok = (
        lhs_poly == rhs_poly
        and f2 == Fr(-5, 21)
        and f4 == Fr(-1, 1260)
        and (h_c0, h_c2) == (b_c0, b_c2) == (Fr(17, 24), Fr(1, 24))
        and max_quad_err < 5e-9
    )
    check(
        "P5 Christodoulou memory Delta h_+(iota) = (17 + cos^2 iota) sin^2 iota / 24 (3 methods)",
        p5_ok,
        f"f2={f2}, f4={f4}, (h_c0, h_c2)=({h_c0}, {h_c2}), 2D quad max_err={max_quad_err:.2e}",
    )

    # P6: Unified massive/massless Bondi PDE, 2->3 scattering moments, & 3D ball average (§18 Condition B)
    p_in = [(Fr(5, 4), Fr(0), Fr(0), Fr(3, 4)), (Fr(5, 4), Fr(0), Fr(0), Fr(-3, 4))]
    p_out = [
        (Fr(1, 2), Fr(1, 2), Fr(0), Fr(0)),
        (Fr(1), Fr(-1, 4), Fr(1, 2), Fr(0)),
        (Fr(1), Fr(-1, 4), Fr(-1, 2), Fr(0)),
    ]
    mom_cons_ok = all(sum(p[mu] for p in p_in) == sum(p[mu] for p in p_out) for mu in range(4))

    pde_ok = True
    for v_r, x_r in [(Fr(3, 5), Fr(1, 3)), (Fr(4, 5), Fr(-2, 5)), (Fr(1, 2), Fr(3, 7))]:
        t = Fr(1) - v_r * x_r
        F_direct = v_r * v_r * (Fr(1) - x_r * x_r) ** 2 / (Fr(2) * t)
        F_laurent = (
            t ** 3 - 4 * t ** 2 + (6 - 2 * v_r ** 2) * t - 4 * (1 - v_r ** 2) + (1 - v_r ** 2) ** 2 / t
        ) / (2 * v_r ** 2)
        d2F_dx2 = Fr(1, 2) * (6 * t - 8 + 2 * (1 - v_r ** 2) ** 2 / (t ** 3))
        mB_ell_ge_2 = (1 - v_r ** 2) ** 2 / (t ** 3) - 1 - 3 * v_r * x_r
        antideriv_0_hi = Fr(1) / (2 * v_r * (1 - v_r) ** 2)
        antideriv_0_lo = Fr(1) / (2 * v_r * (1 + v_r) ** 2)
        m0_exact = Fr(1, 2) * (1 - v_r ** 2) ** 2 * (antideriv_0_hi - antideriv_0_lo)
        antideriv_1_hi = Fr(1) / (v_r * (1 - v_r))
        antideriv_1_lo = Fr(1) / (v_r * (1 + v_r))
        m1_exact = Fr(1, 2) * (1 - v_r ** 2) ** 2 * ((antideriv_0_hi - antideriv_0_lo) - (antideriv_1_hi - antideriv_1_lo)) / v_r
        pde_ok = pde_ok and (F_direct == F_laurent) and (d2F_dx2 == mB_ell_ge_2) and (m0_exact == Fr(1)) and (m1_exact == v_r)

    max_mom_quad_err = 0.0
    for p in p_in + p_out[1:]:
        E = float(p[0])
        vx, vy, vz = float(p[1]) / E, float(p[2]) / E, float(p[3]) / E
        v2 = vx * vx + vy * vy + vz * vz
        v = math.sqrt(v2)
        N = 2000
        dx = 2.0 / N
        m0 = m1 = 0.0
        for i in range(N + 1):
            x = -1.0 + i * dx
            w = (1.0 if i in (0, N) else (4.0 if i % 2 == 1 else 2.0)) * dx / 3.0
            mb = E * ((1.0 - v2) ** 2) / ((1.0 - v * x) ** 3)
            m0 += 0.5 * mb * w
            m1 += 0.5 * x * mb * w
        max_mom_quad_err = max(max_mom_quad_err, abs(m0 - E), abs(m1 - E * v))

    # Genuine 3D ball average of p=1 DC Christodoulou memory |Delta C_+(iota)| / r over B_L(0):
    # <|Delta C_+|>_{S^2} = (1/2) int_{-1}^1 (1/24)(1 - x^2)(17 + x^2) dx = 11/24 * ... compute by Simpson:
    def ball_avg_power(L_rad, p_exp):
        Nr, Nx = 400, 200
        dr = L_rad / Nr
        dx = 2.0 / Nx
        ang_int = 0.0
        for ix in range(Nx + 1):
            x = -1.0 + ix * dx
            wx = (1.0 if ix in (0, Nx) else (4.0 if ix % 2 == 1 else 2.0)) * dx / 3.0
            dC = ((1.0 - x * x) * (17.0 + x * x)) / 24.0
            ang_int += 2.0 * math.pi * dC * wx
        rad_int = 0.0
        for ir in range(Nr + 1):
            r = ir * dr
            wr = (1.0 if ir in (0, Nr) else (4.0 if ir % 2 == 1 else 2.0)) * dr / 3.0
            # Integrand is (1/r^p) * r^2 = r^(2 - p)
            rad_int += (r ** (2 - p_exp)) * wr
        vol_ball = (4.0 / 3.0) * math.pi * (L_rad ** 3)
        return (rad_int * ang_int) / vol_ball, ang_int / (4.0 * math.pi)

    avg_L10, dC_s2 = ball_avg_power(10.0, 1)
    avg_L100, _ = ball_avg_power(100.0, 1)
    condB_err = max(abs(avg_L10 - 1.5 * dC_s2 / 10.0), abs(avg_L100 - 1.5 * dC_s2 / 100.0))

    p6_ok = mom_cons_ok and pde_ok and max_mom_quad_err < 1e-11 and condB_err < 1e-10 and (avg_L100 < 0.11 * avg_L10)
    check(
        "P6 Unified Bondi PDE, 2->3 scattering moments, & 3D ball-average decay (Condition B)",
        p6_ok,
        f"mom_cons={mom_cons_ok}, pde_exact={pde_ok}, mom_quad_err={max_mom_quad_err:.2e}, "
        f"ball_avg_err={condB_err:.2e}, L=10/L=100 ratio={avg_L10 / avg_L100:.6f}",
    )

    # C2 [control]: Perturbed quadrupole anisotropy (1 + 4 x^2 + x^4) breaks 17:1 ratio; p=0 DC step does not decay
    # Normalize (1 + 4 x^2 + x^4): int_{-1}^1 (1 + 4 x^2 + x^4) dx = 2 + 8/3 + 2/5 = 76/15 -> norm = 15/38
    # Expand (15/38)(1 + 4 x^2 + x^4) in P_0, P_2, P_4:
    # x^4 = (8/35) P_4 + (4/7) P_2 + (1/5) P_0; x^2 = (2/3) P_2 + (1/3) P_0
    a2_pert = Fr(15, 38) * (Fr(4) * Fr(2, 3) + Fr(4, 7))
    a4_pert = Fr(15, 38) * Fr(8, 35)
    f2_p = Fr(-4) * a2_pert / Fr(24)
    f4_p = Fr(-4) * a4_pert / Fr(360)
    hc0_p = -(f2_p * Fr(3) + f4_p * Fr(-15, 2))
    hc2_p = -(f4_p * Fr(105, 2))
    ratio_pert = hc0_p / hc2_p
    avg_p0_L10, _ = ball_avg_power(10.0, 0)
    avg_p0_L100, _ = ball_avg_power(100.0, 0)
    c2_ok = (ratio_pert != Fr(17)) and (abs(avg_p0_L100 - avg_p0_L10) < 1e-12) and (avg_p0_L100 > 0.4)
    check(
        "C2 [control] Perturbed flux breaks 17:1 ratio; non-decaying p=0 DC step fails Condition (B)",
        c2_ok,
        f"perturbed h_c0/h_c2={ratio_pert} != 17; p=0 ball avg L=10: {avg_p0_L10:.6f}, L=100: {avg_p0_L100:.6f}",
    )


# =============================================================================
# PART 3: Closed-Leaf Global de Sitter Green's Function & Memory Tail (Prop. 4a.2d)
# =============================================================================

def part3_closed_ds_tail():
    print("\n=== Part 3: Closed-Leaf Global de Sitter Green's Function & Memory Tail (Prop. 4a.2d) ===")

    def g_n(n, eta, etap):
        de = eta - etap
        return (
            math.sin(n * de) / n
            + (math.cos(de) * math.sin(n * de) - n * math.sin(de) * math.cos(n * de))
            / (n * (n * n - 1.0) * math.cos(eta) * math.cos(etap))
        )

    max_ode_err = 0.0
    max_ic_err = 0.0
    max_wronsk_err = 0.0
    max_mode_err = 0.0
    h1 = 1e-4
    h2 = 1e-3
    for n in range(2, 11):
        eta_t = 0.43
        vp = (1j * n + math.tan(eta_t)) * cmath.exp(1j * n * eta_t)
        vm = (-1j * n + math.tan(eta_t)) * cmath.exp(-1j * n * eta_t)
        sec2 = 1.0 / (math.cos(eta_t) ** 2)
        dvp = (-n * n + 1j * n * math.tan(eta_t) + sec2) * cmath.exp(1j * n * eta_t)
        dvm = (-n * n - 1j * n * math.tan(eta_t) + sec2) * cmath.exp(-1j * n * eta_t)
        W = vm * dvp - dvm * vp
        max_wronsk_err = max(max_wronsk_err, abs(W - 2j * n * (n * n - 1)))

        eta0, etap0 = 0.72, 0.19
        g0 = g_n(n, eta0, etap0)
        vp0 = (1j * n + math.tan(eta0)) * cmath.exp(1j * n * eta0)
        vm_p = (-1j * n + math.tan(etap0)) * cmath.exp(-1j * n * etap0)
        g_from_modes = (vm_p * vp0).imag / (n * (n * n - 1.0))
        max_mode_err = max(max_mode_err, abs(g0 - g_from_modes))

        d2g = (
            -g_n(n, eta0 + 2 * h2, etap0)
            + 16 * g_n(n, eta0 + h2, etap0)
            - 30 * g0
            + 16 * g_n(n, eta0 - h2, etap0)
            - g_n(n, eta0 - 2 * h2, etap0)
        ) / (12 * h2 * h2)
        ode_res = d2g + (n * n - 2.0 / (math.cos(eta0) ** 2)) * g0
        max_ode_err = max(max_ode_err, abs(ode_res))

        ic0 = abs(g_n(n, etap0, etap0))
        dg0 = (
            -g_n(n, etap0 + 2 * h1, etap0)
            + 8 * g_n(n, etap0 + h1, etap0)
            - 8 * g_n(n, etap0 - h1, etap0)
            + g_n(n, etap0 - 2 * h1, etap0)
        ) / (12 * h1)
        max_ic_err = max(max_ic_err, ic0, abs(dg0 - 1.0))

    N = 1200

    def cesaro_tail(d_eta, chi, include_tail=True):
        if not include_tail:
            return 0.0
        b1 = 0.5 * (d_eta - 0.5 * math.sin(2.0 * d_eta))
        s = (1.0 - 1.0 / (N + 1.0)) * math.sin(chi) * b1
        for n in range(2, N + 1):
            bn = (math.cos(d_eta) * math.sin(n * d_eta) - n * math.sin(d_eta) * math.cos(n * d_eta)) / (n * n - 1.0)
            s += (1.0 - n / (N + 1.0)) * math.sin(n * chi) * bn
        return s / (2.0 * math.pi * math.pi * math.sin(chi))

    inside_pts = [(0.7, 0.3), (1.1, 0.5), (1.4, 0.9)]
    outside_pts = [(0.4, 0.9), (0.6, 1.3)]
    max_in_err = max(abs(cesaro_tail(de, ch) - 1.0 / (4.0 * math.pi)) for de, ch in inside_pts)
    max_out_err = max(abs(cesaro_tail(de, ch)) for de, ch in outside_pts)

    chi_test = 0.05
    exact_enh = chi_test / math.sin(chi_test)
    series_enh = 1.0 + (chi_test ** 2) / 6.0 + 7.0 * (chi_test ** 4) / 360.0
    enh_err = abs(exact_enh - series_enh)

    # Global de Sitter a(eta) = ell / cos(eta) light-cone (1 + z) memory scaling:
    # Emission at etap = 0.30, observation at eta = etap + chi = 0.75 (chi = 0.45):
    ell_ds = 2.5
    etap_s, chi_s = 0.30, 0.45
    eta_obs = etap_s + chi_s
    a_src = ell_ds / math.cos(etap_s)
    a_obs = ell_ds / math.cos(eta_obs)
    one_plus_z = a_obs / a_src
    # Conformal source weight a(etap) times light-cone kernel 1/(a(eta) a(etap) sin chi) vs 1/D_L with D_L = (1+z) a_obs sin chi:
    lc_amp = a_src / (a_obs * a_src * math.sin(chi_s))
    D_L_ds = one_plus_z * a_obs * math.sin(chi_s)
    ds_z_err = abs(lc_amp * D_L_ds - one_plus_z)

    p7_ok = (
        max_wronsk_err < 1e-12
        and max_mode_err < 1e-14
        and max_ode_err < 1e-8
        and max_ic_err < 1e-11
        and max_in_err < 2e-4
        and max_out_err < 2e-4
        and enh_err < 1e-9
        and ds_z_err < 1e-14
    )
    check(
        "P7 Closed-leaf global dS Green's function (n=2..10), S^3 Cesaro tail, & (1+z) scaling",
        p7_ok,
        f"W_err={max_wronsk_err:.2e}, ode_err={max_ode_err:.2e}, ic_err={max_ic_err:.2e}, "
        f"tail_in_err={max_in_err:.2e}, tail_out_err={max_out_err:.2e}, enh_err={enh_err:.2e}",
    )

    # C3 [control]: Wrong Poschl-Teller depth (3 sec^2 eta) fails ODE; dropping tail (b_n=0) fails inside light cone
    n_c, eta_c, etap_c = 3, 0.72, 0.19
    g_c = g_n(n_c, eta_c, etap_c)
    d2g_c = (
        -g_n(n_c, eta_c + 2 * h2, etap_c)
        + 16 * g_n(n_c, eta_c + h2, etap_c)
        - 30 * g_c
        + 16 * g_n(n_c, eta_c - h2, etap_c)
        - g_n(n_c, eta_c - 2 * h2, etap_c)
    ) / (12 * h2 * h2)
    ode_bad_depth = abs(d2g_c + (n_c * n_c - 3.0 / (math.cos(eta_c) ** 2)) * g_c)
    notail_in_err = abs(cesaro_tail(0.7, 0.3, include_tail=False) - 1.0 / (4.0 * math.pi))
    check(
        "C3 [control] Wrong PT depth (3 sec^2 eta) breaks ODE; dropping tail term misses 1/(4 pi)",
        ode_bad_depth > 0.1 and notail_in_err > 0.07,
        f"ode_res(depth=3)={ode_bad_depth:.4f}, |0 - 1/(4pi)|={notail_in_err:.4f}",
    )


# =============================================================================
# PART 4: Weinberg Classical Soft Theorem, Universal G, & IR-Gapped Triangle
# =============================================================================

def part4_weinberg_soft_and_ir_gap():
    print("\n=== Part 4: Weinberg Classical Soft Theorem, Universal G, & Closed-Leaf IR Gap ===")
    Delta_h = 0.73
    tau, A_osc, sig, w0 = 0.4, 2.5, 1.1, 7.0

    def ft_dh_numeric(w):
        L, N = 20.0, 2000
        du = 2.0 * L / N
        acc = 0j
        for k in range(N + 1):
            u = -L + k * du
            wt = 0.5 if k in (0, N) else 1.0
            dh_step = (Delta_h / (2.0 * tau)) / (math.cosh(u / tau) ** 2)
            env = math.exp(-((u / sig) ** 2))
            dh_osc = A_osc * env * (-(2.0 * u / (sig * sig)) * math.cos(w0 * u) - w0 * math.sin(w0 * u))
            acc += wt * (dh_step + dh_osc) * cmath.exp(1j * w * u) * du
        return acc

    def ft_dh_analytic(w):
        x = 0.5 * math.pi * w * tau
        step_part = Delta_h * (1.0 if abs(x) < 1e-12 else x / math.sinh(x))
        osc_part = (
            -1j
            * w
            * A_osc
            * (0.5 * sig * math.sqrt(math.pi))
            * (math.exp(-0.25 * ((w - w0) * sig) ** 2) + math.exp(-0.25 * ((w + w0) * sig) ** 2))
        )
        return step_part + osc_part

    max_ft_err = max(abs(ft_dh_numeric(w) - ft_dh_analytic(w)) for w in [1e-4, 1e-2, 0.5])
    soft_lim = ft_dh_numeric(1e-5)
    soft_lim_err = abs(soft_lim - Delta_h)

    particles = [
        (-1, (1.25, 0.0, 0.0, 0.75)),
        (-1, (1.25, 0.0, 0.0, -0.75)),
        (+1, (0.5, 0.5, 0.0, 0.0)),
        (+1, (1.0, -0.25, 0.5, 0.0)),
        (+1, (1.0, -0.25, -0.5, 0.0)),
    ]
    th, ph = 1.03, 0.67
    nx, ny, nz = math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)
    e_th = (math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th))
    e_ph = (-math.sin(ph), math.cos(ph), 0.0)
    q_hat = (1.0, nx, ny, nz)

    def mink_dot(a, b):
        return -a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

    e_th4 = (0.0, e_th[0], e_th[1], e_th[2])
    e_ph4 = (0.0, e_ph[0], e_ph[1], e_ph[2])
    eps_plus = [[0.5 * (e_th4[mu] * e_th4[nu] - e_ph4[mu] * e_ph4[nu]) for nu in range(4)] for mu in range(4)]

    def soft_factor(eps4, G_list):
        tot = 0.0
        for (eta_A, pA), G_A in zip(particles, G_list):
            qp = -mink_dot(q_hat, pA)
            num = sum(eps4[mu][nu] * pA[mu] * pA[nu] for mu in range(4) for nu in range(4))
            tot += eta_A * G_A * num / qp
        return 4.0 * tot

    G_univ = [1.0] * len(particles)
    S_weinberg = soft_factor(eps_plus, G_univ)
    bt_direct = 0.0
    for eta_A, pA in particles:
        E = pA[0]
        p_vec = pA[1:]
        denom = E - (nx * p_vec[0] + ny * p_vec[1] + nz * p_vec[2])
        pth = sum(p_vec[i] * e_th[i] for i in range(3))
        pph = sum(p_vec[i] * e_ph[i] for i in range(3))
        bt_direct += 4.0 * eta_A * 0.5 * (pth * pth - pph * pph) / denom
    wb_bt_err = abs(S_weinberg - bt_direct)

    q_cov = (-q_hat[0], q_hat[1], q_hat[2], q_hat[3])
    zeta_cov = (0.37, -0.81, 0.29, 0.53)
    eps_shifted = [[eps_plus[mu][nu] + q_cov[mu] * zeta_cov[nu] + q_cov[nu] * zeta_cov[mu] for nu in range(4)] for mu in range(4)]
    delta_univ = abs(soft_factor(eps_shifted, G_univ) - S_weinberg)

    # Closed-leaf IR gap omega_min = sqrt(6)/a + hard wall w_max = 100 -> finite regulated soft integral & ln(10) scaling:
    def soft_reg_integral(a_leaf):
        w_min = math.sqrt(6.0) / a_leaf
        w_max = 100.0
        N_log = 2000
        ln_min, ln_max = math.log(w_min), math.log(w_max)
        dlw = (ln_max - ln_min) / N_log
        acc = 0.0
        for k in range(N_log + 1):
            w = math.exp(ln_min + k * dlw)
            wt = 0.5 if k in (0, N_log) else 1.0
            x = 0.5 * math.pi * w * tau
            fac = 1.0 if x < 1e-8 else x / math.sinh(x)
            acc += wt * (fac ** 2) * dlw
        return acc

    N_soft_1e4 = soft_reg_integral(1e4)
    N_soft_1e5 = soft_reg_integral(1e5)
    log_scale_err = abs((N_soft_1e5 - N_soft_1e4) - math.log(10.0))

    p8_ok = (
        max_ft_err < 1e-11
        and soft_lim_err < 1e-9
        and wb_bt_err < 1e-14
        and delta_univ < 1e-14
        and math.isfinite(N_soft_1e4)
        and log_scale_err < 1e-4
    )
    check(
        "P8 Weinberg soft limit, 2->3 Braginsky-Thorne & gauge invariance, & closed-leaf IR gap",
        p8_ok,
        f"ft_err={max_ft_err:.2e}, soft_err={soft_lim_err:.2e}, wb_bt_err={wb_bt_err:.2e}, "
        f"gauge_err={delta_univ:.2e}, N_soft(1e4)={N_soft_1e4:.4f}, log10_err={log_scale_err:.2e}",
    )

    # C4 [control]: Breaking universality of G (G_photon = 1.1 != 1.0) breaks soft-theorem gauge invariance
    G_broken = [1.0, 1.0, 1.1, 1.0, 1.0]
    delta_broken = abs(soft_factor(eps_shifted, G_broken) - soft_factor(eps_plus, G_broken))
    check(
        "C4 [control] Non-universal G_photon = 1.1 violates Weinberg soft-theorem gauge invariance",
        delta_broken > 0.05,
        f"delta S^(0) = {delta_broken:.6f} > 0.05",
    )


# =============================================================================
# PART 5: Reconciliation of §25a (Row 102) Restacking vs ell >= 2 BMS Shear
# =============================================================================

def part5_row102_reconciliation():
    print("\n=== Part 5: §25a (Row 102) Homogeneous Restacking vs ell >= 2 BMS Physical Shear ===")
    # P9a: Compute induced 4-metric directly from E^4 dot products of d_tau X and d_chi X
    # X(tau, chi, n) = (a sin chi n, -a cos chi + V), pick unit n = (1, 0, 0) in R^3:
    a, da, dV = Fr(7, 2), Fr(5, 3), Fr(4, 5)
    c, s = Fr(3, 5), Fr(4, 5)  # exact rational cos(chi), sin(chi) with c^2 + s^2 = 1
    dX_tau = (da * s, Fr(0), Fr(0), -da * c + dV)
    dX_chi = (a * c, Fr(0), Fr(0), a * s)

    def dot4(u, v):
        return sum(u[i] * v[i] for i in range(4))

    g00_e4 = dot4(dX_tau, dX_tau)
    g0chi_e4 = dot4(dX_tau, dX_chi)
    gchichi_e4 = dot4(dX_chi, dX_chi)
    N_chi = dV * s / a
    N_lapse = da - dV * c
    adm_ok = (
        N_lapse > 0
        and gchichi_e4 == a * a
        and g0chi_e4 == gchichi_e4 * N_chi
        and g00_e4 == N_lapse * N_lapse + gchichi_e4 * N_chi * N_chi
    )

    # Simpson quadrature of swept kinetic integral over chi in [0, pi]:
    def swept_kinetic(a_f, da_f, dV_f, N_s=1000):
        h = math.pi / N_s
        acc = 0.0
        for i in range(N_s + 1):
            chi = i * h
            w = (1.0 if i in (0, N_s) else (4.0 if i % 2 == 1 else 2.0)) * h / 3.0
            g00 = da_f * da_f + dV_f * dV_f - 2.0 * da_f * dV_f * math.cos(chi)
            acc += w * g00 * (4.0 * math.pi * (a_f ** 3) * (math.sin(chi) ** 2))
        return acc

    af, daf, dVf = float(a), float(da), float(dV)
    kin_num = swept_kinetic(af, daf, dVf)
    kin_exact = 2.0 * (math.pi ** 2) * (af ** 3) * (daf * daf + dVf * dVf)
    kin_zero_dV = swept_kinetic(af, daf, 0.0)
    kin_rel_err = abs(kin_num - kin_exact) / kin_exact

    # P9b: Compute T_{th th} directly from exact rational surface_hess_S2 at equator (1, 0, 0)
    # At (x, y, z) = (1, 0, 0), d_theta = -d_z, so T_{th th} == T_{zz} evaluated at (1, 0, 0)!
    X, ONE, _, traceless_hess_S2, _, _, _ = make_s2_operators()
    P2_z, _ = reduce_on_sphere(poly_add(poly_scale(poly_mul(X[2], X[2]), Fr(3, 2)), poly_scale(ONE, Fr(-1, 2))), 3)
    eq_pt = (Fr(1), Fr(0), Fr(0))
    T_p0, _ = traceless_hess_S2(ONE)
    T_p1, _ = traceless_hess_S2(X[2])
    T_p2, _ = traceless_hess_S2(P2_z)
    T_zz_0 = poly_eval(T_p0[2][2], eq_pt)
    T_zz_1 = poly_eval(T_p1[2][2], eq_pt)
    T_zz_2 = poly_eval(T_p2[2][2], eq_pt)

    eps = Fr(1, 10)
    r_obs = Fr(100)
    Delta_C_eq = Fr(-2) * eps * T_zz_2
    Delta_L_over_L = Delta_C_eq / (Fr(2) * r_obs)
    shear_ok = (T_zz_0 == Fr(0)) and (T_zz_1 == Fr(0)) and (T_zz_2 == Fr(3, 2)) and (Delta_C_eq == Fr(-3, 10)) and (Delta_L_over_L == Fr(-3, 2000))

    check(
        "P9 §25a ADM swept metric, kinetic integral min at dV=0, & exact T_{th th}[P_2] = 3/2 vs ell=0,1",
        adm_ok and kin_rel_err < 1e-13 and kin_zero_dV < kin_num and shear_ok,
        f"g_00={g00_e4}, N={N_lapse}, kin_rel_err={kin_rel_err:.2e}, T_zz(ell=0,1,2)=({T_zz_0},{T_zz_1},{T_zz_2}), "
        f"Delta C={Delta_C_eq}, Delta L/L={Delta_L_over_L}",
    )

    # C5 [control]: Superluminal restacking dV = 2 * da violates Thm 3.1 monotone advance (N(chi=0) < 0)
    dV_super = Fr(2) * da
    N_chi0_super = da - dV_super * Fr(1)  # cos(0) = 1
    check(
        "C5 [control] Superluminal restacking dV = 2 da yields negative lapse N(0) < 0",
        N_chi0_super < Fr(0),
        f"N(chi=0) = {N_chi0_super} < 0",
    )


if __name__ == "__main__":
    part1_bms_algebra_and_s3_parent()
    part2_bondi_and_christodoulou()
    part3_closed_ds_tail()
    part4_weinberg_soft_and_ir_gap()
    part5_row102_reconciliation()
    print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
    sys.exit(1 if FAIL else 0)
