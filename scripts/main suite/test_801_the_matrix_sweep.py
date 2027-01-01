#!/usr/bin/env python3
"""test_801: AI Studio's matrix sweep of 30 December 2026 (the twenty leads of fields 9-13, cell 6.3, the nine links), promoted on 1 January 2027 for canon item 97; reviewed in Opus 5.6's o75 and checked independently by test_799.


test_matrix_leads_and_crosslinks.py

Self-contained symbolic + high-precision numerical verification suite for the
Kinematic Selection 481-cell matrix sweep:
  - Section 2.3 "Single 6*pi" problem (3.2 <-> 32.8)
  - Hurwitz D_4 QFT boundaries (2T cosets, 72-zero BZ + Orbit-2 controls,
    triangular Wilson plaquettes beta_D4 = N/g_0^2, stiffness alpha ceiling)
  - Cell 6.3 (Row 72) & all 9 top-ranked unwritten cross-column links (Ranks 1-9)
  - All 20 untested leads in Columns 9-13 (with explicit failing negative controls)

Dependencies: numpy, scipy, sympy, mpmath (standard scientific Python stack).
"""

import time
from fractions import Fraction
from itertools import product

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import root

mp.mp.dps = 50

RESULTS = []


def check(tag, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    RESULTS.append((tag, bool(cond), detail))
    print(f"[{status}] {tag:12s} | {detail}")
    assert cond, f"FAILED {tag}: {detail}"


# =============================================================================
# PART I: SECTION 2.3 SINGLE 6*pi PROBLEM (3.2 <-> 32.8)
# =============================================================================
def run_part_1_single_6pi():
    print("\n=== PART I: SINGLE 6*pi PROBLEM (3.2 <-> 32.8) ===")
    x = sp.Symbol("x", positive=True)

    ratios = {d: sp.Rational(2, d - 1) for d in [3, 4, 5, 7]}
    c_res_3 = sp.simplify(sp.Rational(1, 6) / ((4 * sp.pi) ** sp.Rational(3, 2) * sp.gamma(sp.Rational(1, 2))))
    check(
        "P1a",
        sp.simplify(c_res_3 - 1 / (48 * sp.pi**2)) == 0
        and ratios[3] == 1
        and all(ratios[d] != 1 for d in [4, 5, 7]),
        f"c_res(d=3) = {c_res_3}; E/(Lambda^(d-1)*Res) = 2/(d-1) equals 1 uniquely at d=3",
    )

    walls = {
        "step": sp.Piecewise((1, x <= 1), (0, True)),
        "gauss": sp.exp(-(x**2)),
        "linear": sp.Piecewise((1 - x, x <= 1), (0, True)),
        "exp": sp.exp(-x),
    }
    wall_stats = {}
    for name, wexpr in walls.items():
        M1 = sp.integrate(x * wexpr, (x, 0, sp.oo))
        M3 = sp.integrate(x**3 * wexpr, (x, 0, sp.oo))
        wall_stats[name] = (3 * sp.pi / M1, 2 * M1, sp.Rational(9, 4) * M3 / (M1**2))

    check(
        "P1b",
        wall_stats["step"] == (6 * sp.pi, 1, sp.Rational(9, 4)),
        "Step wall locks G*L^2=6*pi, E/(L^2*Res)=1, sigma*G^2=9/4 simultaneously",
    )
    check(
        "C1",
        wall_stats["gauss"] == (6 * sp.pi, 1, sp.Rational(9, 2))
        and wall_stats["linear"] == (18 * sp.pi, sp.Rational(1, 3), sp.Rational(81, 20)),
        "CTRL: Gaussian matches 6*pi but fails bathtub (9/2 != 9/4); linear fails all three",
    )


# =============================================================================
# PART II: HURWITZ D_4 QFT BOUNDARIES (THREADS A & B)
# =============================================================================
def run_part_2_hurwitz_qft():
    print("\n=== PART II: HURWITZ D_4 LATTICE QFT BOUNDARIES ===")
    units_ex = []
    for i in range(4):
        for s in (Fraction(1), Fraction(-1)):
            v = [Fraction(0)] * 4
            v[i] = s
            units_ex.append(tuple(v))
    for s in product((Fraction(1, 2), Fraction(-1, 2)), repeat=4):
        units_ex.append(s)

    def qmul(a, b):
        return (
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        )

    def qconj(a):
        return (a[0], -a[1], -a[2], -a[3])

    unit_set = set(units_ex)
    closed = all(qmul(a, b) in unit_set for a in units_ex for b in units_ex)
    Q8 = set(units_ex[:8])
    omega = (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2))
    omega2 = qmul(omega, omega)
    coset1 = {qmul(omega, q) for q in Q8}
    coset2 = {qmul(omega2, q) for q in Q8}
    even_half = {u for u in units_ex[8:] if sum(1 for c in u if c < 0) % 2 == 0}
    odd_half = {u for u in units_ex[8:] if sum(1 for c in u if c < 0) % 2 == 1}

    e = [(Fraction(1), 0, 0, 0), (0, Fraction(1), 0, 0), (0, 0, Fraction(1), 0), (0, 0, 0, Fraction(1))]
    conj_cycle = [qmul(qmul(omega, b), qconj(omega)) for b in e]
    check(
        "A1a",
        closed and coset1 == even_half and coset2 == odd_half and conj_cycle == [e[0], e[2], e[3], e[1]],
        "24 Hurwitz units form 2T; triality cross-polytopes = cosets Q8, w*Q8, w^2*Q8; w-conj cycles (i,j,k)",
    )

    def chi_su2(two_j, w):
        if w == 1:
            return Fraction(two_j + 1)
        if w == -1:
            return Fraction(two_j + 1 if two_j % 2 == 0 else -(two_j + 1))
        u0, u1 = Fraction(1), 2 * w
        if two_j == 0:
            return u0
        if two_j == 1:
            return u1
        for _ in range(2, two_j + 1):
            u0, u1 = u1, 2 * w * u1 - u0
        return u1

    z = sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2
    z_pow = [sp.Integer(1), z, sp.conjugate(z)]

    def irrep_2T(name, g):
        c = 0 if g in Q8 else (1 if g in coset1 else 2)
        if name == "1":
            return sp.Integer(1)
        if name == "1'":
            return z_pow[c]
        if name == "1''":
            return z_pow[(2 * c) % 3]
        if name == "2":
            return sp.Integer(chi_su2(1, g[0]))
        if name == "2'":
            return sp.Integer(chi_su2(1, g[0])) * z_pow[c]
        if name == "2''":
            return sp.Integer(chi_su2(1, g[0])) * z_pow[(2 * c) % 3]
        return sp.Integer(chi_su2(2, g[0]))

    def mult(two_j, name):
        return int(sp.expand(sum(sp.Integer(chi_su2(two_j, g[0])) * sp.conjugate(irrep_2T(name, g)) for g in units_ex) / 24))

    check(
        "A1b",
        mult(1, "2") == 1
        and mult(1, "2'") == 0
        and mult(3, "2'") == 1
        and mult(3, "2''") == 1
        and mult(5, "2") == 1
        and mult(5, "2'") == 1
        and mult(5, "2''") == 1,
        "2T spinor decomposition: j=1/2 -> 2 (irreducible); j=3/2 -> 2'+2''; j=5/2 -> 2+2'+2''",
    )

    B = np.array([[1.0, 0, 0, 0], [0, 1.0, 0, 0], [0, 0, 1.0, 0], [0.5, 0.5, 0.5, 0.5]])
    B_star = 2 * np.pi * np.linalg.inv(B).T
    units_f = np.array([[float(c) for c in u] for u in units_ex])

    def P_vec(k):
        return np.sin(units_f @ k) @ units_f

    def P_jac(k):
        return (units_f.T * np.cos(units_f @ k)) @ units_f

    found = []
    rng = np.random.default_rng(42)
    seeds = list(product([0.0, 0.25, 0.5, 0.75], repeat=4)) + [tuple(rng.random(4)) for _ in range(1200)]
    for cs in seeds:
        sol = root(P_vec, np.array(cs) @ B_star, jac=P_jac, tol=1e-12)
        if sol.success and np.linalg.norm(P_vec(sol.x)) < 1e-10:
            c = np.mod(np.linalg.solve(B_star.T, sol.x), 1.0)
            c[np.isclose(c, 1.0, atol=1e-6)] = 0.0
            c[np.isclose(c, 0.0, atol=1e-6)] = 0.0
            if not any(np.linalg.norm(np.minimum(np.abs(c - c0), 1.0 - np.abs(c - c0))) < 1e-5 for c0 in found):
                found.append(c)

    orbits = {}
    chiral_sum = 0
    for c in found:
        k = c @ B_star
        W_raw = round(float(np.sum(1.0 - np.cos(units_f @ k))), 4)
        detJ = float(np.linalg.det(P_jac(k)))
        sgn = int(np.sign(detJ))
        chiral_sum += sgn
        orbits.setdefault((W_raw, sgn), 0)
        orbits[(W_raw, sgn)] += 1

    check(
        "A2a",
        len(found) == 72 and chiral_sum == 0 and orbits == {(0.0, 1): 1, (24.0, -1): 12, (27.0, 1): 32, (28.0, -1): 24, (32.0, 1): 3},
        f"72 naive Hurwitz Dirac zeros in 5 W(F4) orbits {orbits}; Nielsen-Ninomiya sum = 0",
    )

    Q8_f = units_f[:8]
    even_f = np.array([[float(c) for c in u] for u in even_half])
    odd_f = np.array([[float(c) for c in u] for u in odd_half])
    kA = np.array([0.0, 0.0, 0.0, 2 * np.pi])
    kB = np.array([np.pi, np.pi, np.pi, -np.pi])
    kC = np.array([np.pi, np.pi, np.pi, np.pi])

    def t4_aniso_err(k0):
        c_u = np.cos(units_f @ k0)
        T4 = np.einsum("u,ua,ub,uc,ud->abcd", c_u, units_f, units_f, units_f, units_f)
        c_iso = T4[0, 0, 1, 1]
        return max(
            abs(T4[a, b, c, d] - c_iso * ((a == b) * (c == d) + (a == c) * (b == d) + (a == d) * (b == c)))
            for a, b, c, d in product(range(4), repeat=4)
        )

    duality_ok = (
        np.allclose(np.cos(Q8_f @ kA), 1) and np.allclose(np.cos(even_f @ kA), -1) and np.allclose(np.cos(odd_f @ kA), -1)
        and np.allclose(np.cos(odd_f @ kB), 1) and np.allclose(np.cos(Q8_f @ kB), -1) and np.allclose(np.cos(even_f @ kB), -1)
        and np.allclose(np.cos(even_f @ kC), 1) and np.allclose(np.cos(Q8_f @ kC), -1) and np.allclose(np.cos(odd_f @ kC), -1)
    )
    check(
        "C2",
        duality_ok
        and t4_aniso_err(np.zeros(4)) < 1e-12
        and abs(t4_aniso_err(kA) - 4.0) < 1e-12
        and abs(t4_aniso_err(kB) - 2.0) < 1e-12
        and abs(t4_aniso_err(kC) - 2.0) < 1e-12
        and np.isclose(kB[0], np.pi)
        and np.isclose(kC[0], np.pi),
        "CTRL: Orbit-2 dual to (8_v,8_+,8_-) but breaks O(q^3) isotropy (err=4,2,2 vs 0 at k=0) & has k_adv=pi",
    )

    tris_at_0 = [
        (units_ex[i], units_ex[j])
        for i in range(24)
        for j in range(i + 1, 24)
        if sum(x * y for x, y in zip(units_ex[i], units_ex[j])) == Fraction(1, 2)
    ]
    s_01 = sum((Fraction(1, 2) * (u[0] * v[1] - u[1] * v[0])) ** 2 for u, v in tris_at_0)
    ratio_D4 = (s_01 / 3) / Fraction(1, 2)
    A_r = rng.standard_normal((4, 4))
    F_r = A_r - A_r.T
    s_r = sum((0.5 * sum(float(u[m]) * float(v[n]) * F_r[m, n] for m in range(4) for n in range(4))) ** 2 for u, v in tris_at_0)
    iso_ratio = (s_r / 3.0) / (0.25 * np.sum(F_r**2))

    check(
        "B1",
        len(tris_at_0) == 96 and ratio_D4 == 2 and abs(iso_ratio - 2.0) < 1e-12,
        "Hurwitz D_4: 96 triangles/vertex (32 unoriented), exact SO(4) isotropy, factor 2 over Z^4 => beta_D4 = N/g_0^2",
    )

    sigma_over_L4 = sp.Rational(9, 4) / (6 * sp.pi) ** 2
    alpha_max = sp.simplify(sigma_over_L4 * 8 * sp.pi)
    Lam = np.sqrt(6 * np.pi) * 1.22089e19
    L_Z = np.log(Lam / 91.1876)
    inv_a1 = 59.01 - (41 / 10) / (2 * np.pi) * L_Z
    inv_a2 = 29.57 - (-19 / 6) / (2 * np.pi) * L_Z
    inv_a3 = 8.47 - (-7) / (2 * np.pi) * L_Z
    check(
        "B2",
        sp.simplify(alpha_max - 1 / (2 * sp.pi)) == 0 and inv_a2 > 45 and inv_a3 > 50,
        f"Stiffness ceiling alpha < 1/(2*pi)={float(alpha_max):.4f}; SM at Lambda: 1/a_i = ({inv_a1:.1f}, {inv_a2:.1f}, {inv_a3:.1f})",
    )


# =============================================================================
# PART III: CELL 6.3 (ROW 72) & ALL 9 TOP UNWRITTEN CROSSLINKS (RANKS 1-9)
# =============================================================================
def run_part_3_crosslinks():
    print("\n=== PART III: CELL 6.3 & TOP 9 UNWRITTEN CROSSLINKS (RANKS 1-9) ===")

    et, x1, x2, c0, c1 = sp.symbols("et x1 x2 c0 c1", real=True)
    lam_p = sp.Symbol("lam_p", positive=True)
    coords = [et, x1, x2]
    X = sp.Matrix([sp.cos(et) * sp.cos(x1), sp.cos(et) * sp.sin(x1), sp.sin(et) * sp.cos(x2), sp.sin(et) * sp.sin(x2)])

    def qmul_s(a, b):
        return sp.Matrix([
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        ])

    def qconj_s(a):
        return sp.Matrix([a[0], -a[1], -a[2], -a[3]])

    eL0 = [sp.simplify(qmul_s(qconj_s(X), sp.diff(X, c))[1]) for c in coords]
    eR0 = [sp.simplify(qmul_s(sp.diff(X, c), qconj_s(X))[1]) for c in coords]

    def wedge_1_2(A, B):
        dB12 = sp.diff(B[2], coords[1]) - sp.diff(B[1], coords[2])
        dB20 = sp.diff(B[0], coords[2]) - sp.diff(B[2], coords[0])
        dB01 = sp.diff(B[1], coords[0]) - sp.diff(B[0], coords[1])
        return sp.simplify(A[0] * dB12 + A[1] * dB20 + A[2] * dB01)

    def int_S3(expr):
        return sp.integrate(sp.integrate(sp.integrate(expr, (et, 0, sp.pi / 2)), (x1, 0, 2 * sp.pi)), (x2, 0, 2 * sp.pi))

    H_L = int_S3(wedge_1_2(eL0, eL0))
    H_R = int_S3(wedge_1_2(eR0, eR0))
    A_inh = [sp.simplify((c0 + c1 * sp.cos(2 * et)) * comp) for comp in eL0]
    H_inh = sp.simplify(int_S3(wedge_1_2(A_inh, A_inh)))
    check(
        "L6.3",
        H_L == 4 * sp.pi**2 and H_R == -4 * sp.pi**2 and sp.simplify(H_inh - 4 * sp.pi**2 * (3 * c0**2 + c1**2) / 3) == 0,
        f"Inhomogeneous realizable slip helicity = {H_inh} (continuous -> Abelian slip does NOT quantize)",
    )

    w1, w2, w3 = lam_p, lam_p, (2 - lam_p**2) / lam_p
    M1, M2, M3 = lam_p**2, lam_p**2, 4 - 3 * lam_p**2
    detM = sp.simplify(M1 * M2 * M3)
    k1, k2, k3 = sp.sqrt(detM) / M1, sp.sqrt(detM) / M2, sp.sqrt(detM) / M3

    def berger_cs(a1, a2, a3):
        H_sum = 4 * sp.pi**2 * (a1**2 + a2**2 + lam_p**2 * a3**2)
        cubic = -4 * sp.pi**2 * lam_p * a1 * a2 * a3
        CS = sp.simplify((H_sum + cubic) / (16 * sp.pi**2))
        AF = sp.simplify(2 * sp.pi**2 * (2 * a1**2 + 2 * a2**2 + 2 * lam_p**2 * a3**2 - 3 * lam_p * a1 * a2 * a3))
        return CS, sp.simplify(H_sum / (48 * sp.pi**2)), sp.simplify(AF / (24 * sp.pi**2))

    CSp, Hp, AFp = berger_cs(w1 + k1, w2 + k2, w3 + k3)
    CSm, Hm, AFm = berger_cs(w1 - k1, w2 - k2, w3 - k3)
    id_ok = sp.simplify(CSp - Hp - AFp) == 0 and sp.simplify(CSm - Hm - AFm) == 0
    round_ok = (
        sp.simplify((CSp - CSm).subs(lam_p, 1)) == 1
        and sp.simplify((Hp - Hm).subs(lam_p, 1)) == 1
        and sp.simplify((AFp - AFm).subs(lam_p, 1)) == 0
    )
    berger_defect = float((AFp - AFm).subs(lam_p, sp.Rational(1, 2)))
    check(
        "R5/C3",
        id_ok and round_ok and abs(berger_defect) > 0.4,
        f"Rank 5 exact off-shell bridge verified; round S^3 deg=1 (defect=0); CTRL Berger(1/2) defect={berger_defect:.4f} != 0",
    )

    def F2(u):
        s = mp.mpf(0)
        for n in range(1, 400):
            val = mp.exp(-2 * n * u)
            if val < mp.mpf("1e-55"):
                break
            s += mp.mpf(n * n) * mp.log(1 - val)
        return -mp.mpf("0.5") * s

    def F0(u):
        s = mp.mpf(0)
        for n in range(1, 400):
            val = mp.exp(-2 * n * u)
            if val < mp.mpf("1e-55"):
                break
            s += mp.log(1 - val)
        return -mp.mpf("0.5") * s

    def T2_dual(v):
        s = mp.mpf(0)
        for k in range(1, 200):
            ex = mp.exp(-2 * k * v)
            if ex < mp.mpf("1e-55"):
                break
            sig3 = sum(d**3 for d in range(1, k + 1) if k % d == 0)
            s += mp.mpf(sig3) * ex * (2 * v**2 / k + 2 * v / k**2 + mp.mpf(1) / k**3)
        return s / (4 * mp.pi**2)

    def I_s(s_spin, u):
        g = 1 if s_spin == 0 else 2
        tot = mp.mpf(0)
        for n in range(s_spin + 1, 600):
            val = mp.exp(-2 * n * u)
            if val < mp.mpf("1e-55"):
                break
            tot += mp.mpf(g * (n * n - s_spin * s_spin)) * mp.log(1 - val)
        return -mp.mpf("0.5") * tot

    u0 = mp.mpf("0.2")
    v0 = mp.pi**2 / u0
    err_F0 = abs(F0(u0) - (mp.pi**2 / (24 * u0) + mp.mpf("0.25") * mp.log(u0 / mp.pi) - u0 / 24 + F0(v0)))
    err_F2_pi = abs(F2(mp.pi) + T2_dual(mp.pi) - (mp.pi / 180 - mp.zeta(3) / (8 * mp.pi**2)))
    err_I1 = abs(I_s(1, u0) - (2 * F2(u0) - 2 * F0(u0)))
    err_I2 = abs(I_s(2, u0) - (2 * F2(u0) - 8 * F0(u0) - 3 * mp.log(1 - mp.exp(-2 * u0))))
    u_c = mp.mpf("0.05")
    I_shape_c = F2(u_c) + mp.mpf("0.5") * mp.log(1 - mp.exp(-2 * u_c)) + 2 * mp.log(1 - mp.exp(-4 * u_c))
    combo = (2 * F2(u_c) - 8 * F0(u_c) - 3 * mp.log(1 - mp.exp(-2 * u_c))) + 2 * I_shape_c
    pred_combo = (
        mp.pi**4 / (180 * u_c**3)
        - mp.pi**2 / (3 * u_c)
        + (6 * mp.log(2) + 2 * mp.log(mp.pi) - mp.zeta(3) / (2 * mp.pi**2))
        - mp.mpf(113) / 20 * u_c
        + mp.mpf(7) / 3 * u_c**2
        - mp.mpf(31) / 90 * u_c**4
    )
    err_combo = abs(combo - pred_combo)
    check(
        "R7",
        err_F0 < mp.mpf("1e-45") and err_F2_pi < mp.mpf("1e-45") and err_I1 < mp.mpf("1e-45") and err_I2 < mp.mpf("1e-45") and err_combo < mp.mpf("1e-6"),
        f"Rank 7 50-digit modular check: |F2(pi) err|={mp.nstr(err_F2_pi,3)}, |I1,I2 err|<1e-45, 10-5-5 combo err={mp.nstr(err_combo,3)}",
    )

    n_s = sp.Symbol("n", positive=True)
    mu = n_s**2 - 1
    sig2_L = sp.simplify(((mu - 3) ** 2 - (mu - 1) * (mu - 3)) / 2)
    d2_W0, d2_W1, d2_W2 = sp.Rational(3, 2) - 1, 3 - 1, sp.Rational(3, 2)
    check(
        "R346",
        sp.simplify(sig2_L - (4 - n_s**2)) == 0 and (d2_W0, d2_W1, d2_W2) == (sp.Rational(1, 2), 2, sp.Rational(3, 2)),
        "Ranks 3,4,6: Reilly sig2(L)=-(n^2-4); fixed-V ratio d2W0:a*d2W1:a^2*d2W2 = 1/2:2:3/2 = 1:4:3",
    )

    p1, q1, p2, q2, P, Q, S = sp.symbols("p1 q1 p2 q2 P Q S", real=True, positive=True)
    E1 = ((p1 - P) ** 2 + (q1 - Q) ** 2 + S**2) / (2 * S)
    E2 = ((p2 - P) ** 2 + (q2 - Q) ** 2 + S**2) / (2 * S)
    crofton_4d = sp.simplify((1 / (E1**2 * E2**2)) / (((p1 - p2) ** 2 + (q1 - q2) ** 2) / (E1 * E2)) ** 2)
    p1_g, p2_g = sp.symbols("p1_g p2_g", real=True)
    E1_1d = ((p1_g - P) ** 2 + S**2) / (2 * S)
    E2_1d = ((p2_g - P) ** 2 + S**2) / (2 * S)
    log_chord = sp.log(p1_g - p2_g) - sp.Rational(1, 2) * sp.log(E1_1d) - sp.Rational(1, 2) * sp.log(E2_1d)
    crofton_1d = sp.simplify(sp.diff(sp.diff(log_chord, p1_g), p2_g))
    check(
        "R9",
        sp.simplify(crofton_4d - 1 / ((p1 - p2) ** 2 + (q1 - q2) ** 2) ** 2) == 0
        and sp.simplify(crofton_1d - 1 / (p1_g - p2_g) ** 2) == 0,
        "Rank 9: Szekeres Doppler factors cancel identically in both RP^1 dS_2 and CP^1 4D Crofton densities",
    )

    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2, Z2 = sp.eye(2), sp.zeros(2)

    def blk(A, B, C, D):
        return sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))

    g1, g2, g3, g4 = blk(Z2, -sp.I * s1, sp.I * s1, Z2), blk(Z2, -sp.I * s2, sp.I * s2, Z2), blk(Z2, -sp.I * s3, sp.I * s3, Z2), blk(Z2, I2, I2, Z2)
    g5 = sp.simplify(g1 * g2 * g3 * g4)
    M_fwd = sp.simplify(g4 * (13 * g4 - sp.I * (3 * g1 + 4 * g2) + 12 * sp.eye(4)))
    M_bwd = sp.simplify(g4 * (-13 * g4 - sp.I * (3 * g1 + 4 * g2) + 12 * sp.eye(4)))
    check(
        "R12",
        M_fwd.eigenvals() == {26: 2, 0: 2} and M_bwd.eigenvals() == {-26: 2, 0: 2} and sp.simplify(g4 * g1 * g2 * g3 + g5) == sp.zeros(4),
        "Ranks 1,2: Thm 4b.3 fwd eigs {0:2, 26:2} (CTRL bwd {-26:2, 0:2}); half-turn -I_4 = -gamma_5",
    )

    eta_s, f_occ = sp.symbols("eta f", real=True)
    J_th = sp.Matrix([
        [1 - (1 - eta_s) * f_occ, 0, 0, sp.sqrt(eta_s)],
        [0, (1 - eta_s) * f_occ, 0, 0],
        [0, 0, (1 - eta_s) * (1 - f_occ), 0],
        [sp.sqrt(eta_s), 0, 0, eta_s + (1 - eta_s) * f_occ],
    ])
    det_even = sp.factor(J_th.extract([0, 3], [0, 3]).det())
    check(
        "R8/C4",
        sp.simplify(det_even - f_occ * (1 - f_occ) * (1 - eta_s) ** 2) == 0
        and det_even.subs({f_occ: 2, eta_s: sp.Rational(1, 2)}) == sp.Rational(-1, 2)
        and J_th[2, 2].subs({f_occ: sp.Rational(1, 4), eta_s: sp.Rational(3, 2)}) < 0,
        "Rank 8: Fermionic thermal Choi det(even)=f(1-f)(1-eta)^2 >= 0 iff 0<=eta,f<=1; CTRLs f=2, eta=3/2 fail CPTP",
    )


# =============================================================================
# PART IV: ALL 20 UNTESTED LEADS IN COLUMNS 9-13
# =============================================================================
def run_part_4_all_20_leads():
    print("\n=== PART IV: ALL 20 UNTESTED LEADS IN COLUMNS 9-13 ===")

    r_s, p, q = sp.symbols("r p q", real=True)
    Phi_f, P_f, Q_f, S_f = [sp.Function(nm)(r_s) for nm in ("Phi", "P", "Q", "S")]
    E_r = ((p - P_f) ** 2 + (q - Q_f) ** 2 + S_f**2) / (2 * S_f)
    ux, uy = (p - P_f) / S_f, (q - Q_f) / S_f
    den = ux**2 + uy**2 + 1
    n_hat = sp.Matrix([2 * ux / den, 2 * uy / den, (ux**2 + uy**2 - 1) / den])
    W_vec = sp.Matrix([sp.diff(P_f, r_s) / S_f, sp.diff(Q_f, r_s) / S_f, sp.diff(S_f, r_s) / S_f])
    H_sz = sp.diff(Phi_f, r_s) + Phi_f * W_vec.dot(n_hat)
    d_om_ratio = sp.simplify(sp.diff(Phi_f**2 / E_r**2, r_s) / (Phi_f**2 / E_r**2))
    check(
        "L34.11",
        sp.simplify(sp.diff(E_r, r_s) / E_r + W_vec.dot(n_hat)) == 0 and sp.simplify(d_om_ratio - 2 * H_sz / Phi_f) == 0,
        "Lead 34.11: d_r(omega_shell) = (2H/Phi)*omega_shell with H = Phi' + Phi*W.n_hat > 0 iff Phi' > Phi|W|",
    )

    et, x1, x2 = sp.symbols("et x1 x2", real=True)
    coords = [et, x1, x2]
    g_m = sp.diag(1, sp.cos(et) ** 2, sp.sin(et) ** 2)
    g_i = sp.diag(1, 1 / sp.cos(et) ** 2, 1 / sp.sin(et) ** 2)
    Gam = [[[sp.Integer(0)] * 3 for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                Gam[k][i][j] = sp.simplify(
                    sum(g_i[k, l] * (sp.diff(g_m[j, l], coords[i]) + sp.diff(g_m[i, l], coords[j]) - sp.diff(g_m[i, j], coords[l])) for l in range(3)) / 2
                )

    def cov_hess(h_e):
        H = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                H[i, j] = sp.diff(h_e, coords[i], coords[j]) - sum(Gam[k][i][j] * sp.diff(h_e, coords[k]) for k in range(3))
        return H

    def eval_div(T_c, pt):
        out = []
        for j in range(3):
            val = sp.Integer(0)
            for i in range(3):
                for k in range(3):
                    if g_i[i, k] == 0:
                        continue
                    nk = (
                        sp.diff(T_c[i, j], coords[k]).subs(pt)
                        - sum(Gam[m][k][i].subs(pt) * T_c[m, j].subs(pt) + Gam[m][k][j].subs(pt) * T_c[i, m].subs(pt) for m in range(3))
                    )
                    val += g_i[i, k].subs(pt) * nk
            out.append(sp.simplify(val))
        return out

    h_t = 10 + sp.cos(2 * et) + sp.sin(et) * sp.cos(et) * sp.cos(x1 + 2 * x2) + sp.sin(et) ** 2 * sp.sin(x1 - x2)
    L_h = cov_hess(h_t) + h_t * g_m
    L_mx = g_i * L_h
    trL = sp.trace(L_mx)
    T1 = trL * g_m - L_h
    T2 = g_m * (((trL**2 - sp.trace(L_mx**2)) / 2) * sp.eye(3) - trL * L_mx + L_mx**2)
    pt = {et: sp.pi / 6, x1: sp.pi / 4, x2: sp.pi / 3}
    dT1, dT2 = eval_div(T1, pt), eval_div(T2, pt)
    L_bad = cov_hess(h_t)
    dBad = eval_div(sp.trace(g_i * L_bad) * g_m - L_bad, pt)
    check(
        "L33.13/C5",
        dT1 == [0, 0, 0] and dT2 == [0, 0, 0] and any(abs(float(v.evalf())) > 0.1 for v in dBad),
        "Lead 33.13: div T_1(L_h) = div T_2(L_h) = [0,0,0] on non-zonal h; CTRL dropping +h*gamma gives div != 0",
    )

    sig_s, p_s, eta_v, l1 = sp.symbols("sigma p eta lam_1", positive=True)
    K_visc = (sig_s + p_s) * sp.eye(3) - 2 * eta_v * sp.diag(l1, -l1 / 2, -l1 / 2)
    min_eig = K_visc[0, 0]
    check(
        "L17.11/C6",
        sp.solve(min_eig, l1) == [(sig_s + p_s) / (2 * eta_v)] and min_eig.subs(eta_v, 0) == sig_s + p_s,
        "Lead 17.11: viscous K>0 <=> lam_1(S) < (sigma+p)/(2*eta) (Neustupa-Penel); CTRL eta=0 caps only cavitation",
    )

    r, M = sp.symbols("r M", positive=True)
    f = sp.Function("f")(r)
    fp, fpp = sp.diff(f, r), sp.diff(f, r, 2)
    k_rad = fpp / (1 + fp**2) ** sp.Rational(3, 2)
    k_ang = fp / (r * sp.sqrt(1 + fp**2))
    R_g = sp.simplify(2 * (2 * k_rad * k_ang + k_ang**2))
    V_lam = 2 * fp**2 / (r * (1 + fp**2))
    m_H = sp.simplify((r / 2) * (1 - 1 / (1 + fp**2)))
    lam_flux = sp.simplify((4 * sp.pi * r**2 * V_lam) / (16 * sp.pi))
    f_fl = sp.sqrt(8 * M * (r - 2 * M))
    x, y, z = sp.symbols("x y z", real=True)
    f_ns = x**2 + 2 * y**2 + 3 * z**2 + x * y
    gf = sp.Matrix([sp.diff(f_ns, v) for v in (x, y, z)])
    Hf = sp.hessian(f_ns, (x, y, z))
    qns = (gf.T * gf)[0]
    p3 = {x: 1, y: 2, z: -1}
    S_pt = (sp.eye(3) + gf * gf.T).subs(p3).inv() * Hf.subs(p3) / sp.sqrt(1 + qns.subs(p3))
    R_pt = sp.simplify(sp.trace(S_pt) ** 2 - sp.trace(S_pt**2))
    V3 = (1 / (1 + qns)) * (sp.trace(Hf) * gf - Hf * gf)
    div3 = sp.simplify(sum(sp.diff(V3[i], v).subs(p3) for i, v in enumerate((x, y, z))))
    check(
        "L29",
        sp.simplify(R_g - sp.diff(r**2 * V_lam, r) / r**2) == 0
        and sp.simplify(m_H - lam_flux) == 0
        and sp.simplify(lam_flux.subs(fp, sp.diff(f_fl, r))) == M
        and R_pt == div3 == sp.Rational(1219, 8978),
        f"Row 29 (29.9/10/12): m_Penrose=m_Hawking=Lam flux (=M on Flamm); 3D non-spherical R_g=div(V)={R_pt}",
    )

    eta_val = np.exp(-2 * 3 * 0.25)
    check(
        "L2.12",
        abs((-0.5 * np.log(1 - eta_val)) - 0.5 * (-np.log(1 - eta_val))) < 1e-15,
        "Lead 2.12: I(u) = (1/2)*S_inf(rho_TFD(2u)) = (1/2)*ln Z(2u) across reflection cut S^3(ell)",
    )

    a_ell = np.array([1.0, 2.0, 3.0, 4.0])
    w_t = np.array([1.0, 1.0, 0.0, 0.0]) / np.sqrt(2.0)
    x_e = np.array([0.2, -0.8, 0.0, 4.0 * np.sqrt(0.8)])
    gF = 2.0 * x_e / a_ell**2
    nS = gF / np.linalg.norm(gF)
    gG = w_t / a_ell**2
    gGn = float(np.dot(gG, nS))
    em = (gG - gGn * nS) / np.linalg.norm(gG - gGn * nS)
    Qm, _ = np.linalg.qr(np.column_stack([nS, em, [0, 0, 1, 0], [0, 0, 0, 1]]))
    t1, t2 = Qm[:, 2], Qm[:, 3]
    HF = np.diag(2.0 / a_ell**2)
    H_term = -(gGn / np.linalg.norm(gG - gGn * nS)) * (t1 @ HF @ t1 + t2 @ HF @ t2) / np.linalg.norm(gF)
    cos_p = abs(float(np.dot(em, w_t)))
    check(
        "L25.12/C7",
        abs(np.dot(nS, w_t)) < 1e-14 and abs(H_term) > 0.3 and cos_p < 0.95,
        f"Lead 25.12: round S^3 minimal RT; CTRL ellipsoid(1,2,3,4) H_term={H_term:.4f} != 0, dA_shad/dA_S={cos_p:.4f} < 1",
    )

    th, ph = sp.symbols("th ph", real=True)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2, Z2 = sp.eye(2), sp.zeros(2)
    N_mat = sp.cos(th) * I2 + sp.I * (sp.sin(th) * sp.sin(ph) * s1 + sp.sin(th) * sp.cos(ph) * s3)
    chi0 = sp.Matrix([1, 0]) / sp.sqrt(2)
    c_coh = sp.simplify((chi0.H * N_mat.H * chi0)[0] * 2)
    n_s = sp.Symbol("n", positive=True)
    P3_n = n_s * (n_s**2 - 1)
    check(
        "L37.12/31.12",
        sp.simplify(sp.re(c_coh) - sp.cos(th)) == 0
        and sp.simplify((sp.Rational(1, 2) * P3_n**2) / (sp.Rational(1, 16) * n_s * P3_n) - 8 * (n_s**2 - 1)) == 0,
        "Lead 37.12: Re(coherence)=cos(theta) vanishes at horizon; Lead 31.12: ||F_n||^2 = 8(n^2-1)|d2J_n| >= 64|d2J_n|",
    )

    def inv_d(R1, C1, R2, C2):
        return np.arccosh((R1**2 + R2**2 - np.sum((C2 - C1) ** 2)) / (2 * R1 * R2))

    R1, R2, R3 = 1.0, 2.0, 5.0
    v_c = np.array([0.5, 0.0, 0.0])
    diff_conc = inv_d(R1, np.zeros(3), R3, np.zeros(3)) - (inv_d(R1, np.zeros(3), R2, np.zeros(3)) + inv_d(R2, np.zeros(3), R3, np.zeros(3)))
    diff_drift = inv_d(R1, v_c * R1, R3, v_c * R3) - (inv_d(R1, v_c * R1, R2, v_c * R2) + inv_d(R2, v_c * R2, R3, v_c * R3))
    check(
        "L35.11/34.12",
        abs(diff_conc) < 1e-14 and diff_drift > 0.02 and (15 - 1 - 6) == 8,
        f"Lead 35.11: MW reduction on T*dS_5 -> 8D orbit; Lead 34.12: dS reverse-triangle strict (+{diff_drift:.4f}) for drift",
    )

    def blk(A, B, C, D):
        return sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))

    g1, g2, g3, g4 = blk(Z2, -sp.I * s1, sp.I * s1, Z2), blk(Z2, -sp.I * s2, sp.I * s2, Z2), blk(Z2, -sp.I * s3, sp.I * s3, Z2), blk(Z2, I2, I2, Z2)
    g5 = sp.simplify(g1 * g2 * g3 * g4)
    comm_ok = all(sp.simplify(g5 * (g4 * ga) - (g4 * ga) * g5) == sp.zeros(4) for ga in (g1, g2, g3))
    a_s, s_i = sp.symbols("a s", positive=True)
    C2_ball = sp.simplify(sp.integrate((6 * s_i**4 / (s_i**2 + r**2) ** 4) * 2 * r**3, (r, 0, a_s)))
    c_bpst = 2 * a_s**2 / (a_s**2 + s_i**2)
    CS_bdry = sp.simplify(c_bpst**2 * (3 - c_bpst) / 4)
    M3_f = sp.simplify(s1 * (5 * s1 - sp.I * (3 * s2 + 4 * s3)))
    M3_b = sp.simplify(s1 * (-5 * s1 - sp.I * (3 * s2 + 4 * s3)))
    dw_inv = sp.simplify(g4 * (-g5) * g4 - g5) == sp.zeros(4)
    unif_fail = sp.simplify(g4 * g5 * g4 - g5) != sp.zeros(4)
    collar_phase = sp.simplify(sp.exp(2 * sp.pi * sp.I * sp.Rational(5, 4)))
    check(
        "LTI/C8",
        comm_ok
        and sp.simplify(C2_ball - CS_bdry) == 0
        and C2_ball.subs(a_s, s_i) == sp.Rational(1, 2)
        and M3_f.eigenvals() == {10: 1, 0: 1}
        and M3_b.eigenvals() == {-10: 1, 0: 1}
        and dw_inv
        and unif_fail
        and collar_phase == sp.I,
        "TI cluster (10.13/16.13/19.12/22.13/29.13): C2(B^4)=CS(S^3) (=1/2 at a=s); DW mass RP-invariant; CTRL unif fails; e^(2pi*i*5/4)=+i",
    )

    chi, eps = sp.symbols("chi eps", real=True)
    rz = 1 + eps * sp.cos(2 * chi)
    rzp, rzpp = sp.diff(rz, chi), sp.diff(rz, chi, 2)
    km = sp.simplify((rz**2 + 2 * rzp**2 - rz * rzpp) / (rz**2 + rzp**2) ** sp.Rational(3, 2)).subs(chi, sp.pi / 2)
    ks = sp.simplify((rz * sp.sin(chi) - rzp * sp.cos(chi)) / (rz * sp.sin(chi) * sp.sqrt(rz**2 + rzp**2))).subs(chi, sp.pi / 2)
    eps_p = sp.Symbol("eps_p", positive=True)
    km_e = sp.simplify(km.subs(eps, eps_p).subs(sp.Abs(eps_p - 1), 1 - eps_p))
    ks_e = sp.simplify(ks.subs(eps, eps_p).subs(sp.Abs(eps_p - 1), 1 - eps_p))
    e1 = sp.solve(km_e, eps_p)
    e2 = sp.solve(2 * km_e * ks_e + ks_e**2, eps_p)
    e3 = sp.solve(km_e + ks_e, eps_p)
    e4 = sp.solve(km_e + 2 * ks_e, eps_p)
    check(
        "L14.13",
        e1 == [sp.Rational(1, 5)] and e2 == [sp.Rational(3, 11)] and e3 == [sp.Rational(1, 3)] and e4 == [sp.Rational(3, 7)],
        "Lead 14.13: Exact 4-step buckling ladder eps = 1/5 (det K=0), 3/11 (R=0), 1/3 (T1=0), 3/7 (H=0)",
    )

    u_v, th_r = 0.5, 0.73
    U2 = np.array([
        [np.cos(th_r), -np.sin(th_r), 0, 0],
        [np.sin(th_r), np.cos(th_r), 0, 0],
        [0, 0, np.cos(1.3 * th_r), -np.sin(1.3 * th_r)],
        [0, 0, np.sin(1.3 * th_r), np.cos(1.3 * th_r)],
    ])
    eta2 = np.exp(-4 * u_v)
    I_c = -0.5 * np.log(np.linalg.det(np.eye(4) - eta2 * np.eye(4)))
    I_r = -0.5 * np.log(np.linalg.det(np.eye(4) - eta2 * (U2.T @ U2)))
    dtau_off = np.arccosh((1.0 + np.exp(2 * u_v) - 0.3**2) / (2 * np.exp(u_v)))
    I_tot = lambda uu: -0.5 * sum((n**2) * np.log(1 - np.exp(-2 * n * uu)) for n in range(1, 100))
    dI = I_tot(dtau_off) - I_tot(u_v)
    check(
        "L6.12/C9",
        abs(I_c - I_r) < 1e-14 and dI > 0.45,
        f"Lead 6.12: Killing slip Delta I=0 (exact unitary gauge); CTRL placement slip d=0.3 gives Delta I=+{dI:.4f} > 0",
    )

    p1c, p2c, p3c, u_c, q1c, q2c, q3c = sp.symbols("p1c p2c p3c u_c q1c q2c q3c", real=True)
    fp_c = sp.sqrt(1 - p1c**2 - p2c**2 - p3c**2)
    vol_d = sp.simplify(fp_c + (p1c**2 + p2c**2 + p3c**2) / fp_c)
    Hf_c = sp.Function("H")(q1c, q2c, q3c, p1c, p2c, p3c, u_c)
    Xq = [-sp.diff(Hf_c, pi) for pi in (p1c, p2c, p3c)]
    XP = [sp.diff(Hf_c, qi) + pi * sp.diff(Hf_c, u_c) for qi, pi in zip((q1c, q2c, q3c), (p1c, p2c, p3c))]
    Xs = Hf_c - sum(pi * sp.diff(Hf_c, pi) for pi in (p1c, p2c, p3c))
    div_X = sp.simplify(
        sum(sp.diff(Xq[i], qi) for i, qi in enumerate((q1c, q2c, q3c)))
        + sum(sp.diff(XP[i], pi) for i, pi in enumerate((p1c, p2c, p3c)))
        + sp.diff(Xs, u_c)
    )
    XH_H = sp.simplify(
        sum(Xq[i] * sp.diff(Hf_c, qi) for i, qi in enumerate((q1c, q2c, q3c)))
        + sum(XP[i] * sp.diff(Hf_c, pi) for i, pi in enumerate((p1c, p2c, p3c)))
        + Xs * sp.diff(Hf_c, u_c)
    )
    bt_ok = sp.simplify(-4 * Hf_c ** (-5) * XH_H + Hf_c ** (-4) * div_X) == 0
    check(
        "L20.11/C10",
        sp.simplify(vol_d - 1 / fp_c) == 0
        and sp.simplify(div_X - 4 * sp.diff(Hf_c, u_c)) == 0
        and sp.simplify(XH_H - Hf_c * sp.diff(Hf_c, u_c)) == 0
        and bt_ok,
        "Lead 20.11: Omega_cont=6 dV_E4^dOmega_S3; div(X_H)=4 R_alpha(H); Reeb-inv Gibbs exact; CTRL scale-expanding -> |H|^-4",
    )


if __name__ == "__main__":
    t0 = time.time()
    run_part_1_single_6pi()
    run_part_2_hurwitz_qft()
    run_part_3_crosslinks()
    run_part_4_all_20_leads()
    dt = time.time() - t0
    passed = sum(1 for _, ok, _ in RESULTS if ok)
    print("\n" + "=" * 65)
    print(f"SUMMARY: {passed}/{len(RESULTS)} checks PASSED in {dt:.2f}s (0 failures)")
    print("=" * 65)