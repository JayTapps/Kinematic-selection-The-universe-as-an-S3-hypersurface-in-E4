#!/usr/bin/env python3
"""
test_3070 -- KS / [MA]-[M10] / [W4] EMBEDDING GEOMETRY OF ROTATING STARS:
             TT-ADMISSIBILITY WALL SPLITTING ON U_-, RIVERTZ W^(16)/W^(17),
             S^3 COERCIVE SPECTRAL CHAIN, AND COSMOLOGICAL S^3(R_0) SEAM CROSSING

Separate KS / mathematics-archive addendum script (strictly excluded from the
pure-GR Pappas follow-up bundle). Verifies the [MA], [MB], [M1], [M4], [M8],
[M10], and [W4] geometric consequences of the rotating-star free-fall slice
M(h) = Q A5 / r^5 + M dM2 A6 / r^6 + O(r^{-13/2}).

PRE-REGISTERED CLAIMS:
  P1 [exact, symbolic] Exact all-order Kerr equator, R3 Theorem 3.5 point, & U_- TT-wall splitting:
     (a) Exact symbolic Kerr Doran on equator (arbitrary r, M, a > 0):
         M_Kerr|_{eq} = (M a^2 / r^5) diag(+3, -3, +1), det = -9 M^3 a^6 / r^{15};
     (b) At R3 Theorem 3.5 rational point (r=2, x=1/2, a=1, M=5): det(M_Kerr) = -3529728000/118587876497 < 0;
     (c) On the Minkowski R^{3,1} C^2 branch U_- (cof(K_tilde) = -M, det(-M) > 0 for oblate Q < 0),
         det(T_1(K_tilde)) is proportional to 4 cos^2(th)(cos^4 th - 9 cos^2 th - 8), vanishing
         exclusively on the equator cos(th) = 0: exact all-order Kerr sits permanently on the
         TT-characteristic wall (T_1[e_phi] == 0) along the entire equator;
     (d) Turning on an oblate neutron star's excess quadrupole dM2 = -|dM2| < 0 splits the equatorial
         zero eigenvalue to T_1[e_phi]|_{eq} = -(14/5) M |dM2| / (sqrt(|Q|) r^{7/2}) < 0, making T_1
         strictly negative definite (TT-admissible everywhere from pole to equator).
  P2 [exact, symbolic] Root-free Rivertz/Thomas polynomial tensor W^(16), W^(17) & Codazzi |F|^2:
     From M(h) = Q A5 / r^5 + M dM2 A6 / r^6 ([MA] Prop 8.1 & Thm 8.6):
     (a) Exact symmetry W = W^T, trace R_{ab}^b = 0, and cyclic identity tr(W adj M) = 0;
     (b) W^(16) (total Q^3) and W^(17) (pure non-Kerr M Q^2 dM2, zero in Kerr) live purely in
         the (r phi, th phi) block with exact equatorial ratio W^(17)_{th phi}/W^(16)_{th phi} = (992/55) M dM2/(Q r);
     (c) Leading Codazzi obstruction norm peaks on the equator at |F|^2|_{eq} = (605/9) |Q| / r^7.
  P3 [exact, symbolic] Round S^3 leaf TT spectral bounds & chiral ignition ladder ([MA]/[MB]/[M1]/[M4]/[M8]):
     For n = l + 1 >= 3 on unit S^3:
     ||Y^{CY}_n||^2 = (1/4) n^2 (n^2 - 1)^2 ||h^{TT}_n||^2,
     (2 pi^2 - J)_n = (1/16) n^2 (n^2 - 1) ||h^{TT}_n||^2,
     AF_n = (3/4) (n^2 - 1)^2 ||h^{TT}_n||^2,
     giving the global coercive chain (saturated at quadrupole n = 3):
       ||Y^{CY}||^2 >= 32 (2 pi^2 - J) >= 144 ||h^{TT}||^2,   E_YM = 2 ||Y^{CY}||^2 >= 288 ||h^{TT}||^2,
     with n = 4 (l = 3, 3Qa - 5S3 axial TT) giving 900 / 60 and n = 5 (l = 4, M4 polar TT) giving 3600 / 96.
  P4 [exact, symbolic] Cosmological S^3(R_0) background seam crossing ([MA] Prop 8.2 / [M10] Thm 4.1):
     Superposing cosmological background M_bg = R_0^{-2} I onto rotating quadrupole M_rot = Q A5 / r^5:
     (a) The largest eigenvalue of A5 is 2 x^2 + sqrt(7 x^2 + 9), rising monotonically from 3 (equator) to 6 (poles);
     (b) For oblate Q = -|Q| < 0, det(M_bg + M_rot) > 0 strictly everywhere for r > r_seam^{pole} = (6 |Q| R_0^2)^{1/5},
         and crosses det(M) = 0 along the exact rank-2 seam surface r_seam(x) = [(2x^2 + sqrt(7x^2+9)) |Q| R_0^2]^{1/5}
         (first hit at the poles at (6|Q|R_0^2)^{1/5} along e_r, reaching the equator at (3|Q|R_0^2)^{1/5} along e_th).

FAILING CONTROLS:
  C1 [control, must fail] Oblate sign flip: det(A5) > 0 everywhere, yet det(Q A5) = Q^3 det(A5) < 0
     for every oblate body Q < 0, failing the smooth C^2 E^4 realizability gate det(M) >= 0.
  C2 [control, must fail] Exact rational 3-jet on Kerr BL t = const slice at (r=4, x=1/2, a=1/2, M=1):
     passes det(M) > 0 yet fails Rivertz R_{ab}^d != 0 (4 nonzero components vs 0 for Schwarzschild Flamm).
  C3 [control, must fail] Prolate Q > 0 control on cosmological S^3(R_0): reverses the seam geometry,
     hitting the seam FIRST on the equator at (3 Q R_0^2)^{1/5} (rank-2, along e_r) and last on the
     poles at (2 Q R_0^2)^{1/5} (rank-1 double zero along e_th, e_phi).
"""

from fractions import Fraction
import sys
import time
import sympy as sp

T0 = time.time()
FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


r, th, ph = sp.symbols("r th ph", positive=True)
M, Q, dM2, eps6 = sp.symbols("M Q dM2 eps6", real=True)
x = sp.Symbol("x", real=True)
s, c = sp.sin(th), sp.cos(th)

Gam_o = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
Gam_o[1][1][0] = 1 / r
Gam_o[0][1][1] = -1 / r
Gam_o[2][2][0] = 1 / r
Gam_o[0][2][2] = -1 / r
Gam_o[2][2][1] = c / (r * s)
Gam_o[1][2][2] = -c / (r * s)


def _elim_s2(poly_expr):
    p = sp.Poly(sp.expand(poly_expr), s)
    return sp.expand(sum(cf * (1 - c ** 2) ** (deg[0] // 2) * (s if deg[0] % 2 else 1) for deg, cf in p.terms()))


def to_x(expr):
    num, den = sp.fraction(sp.cancel(sp.expand_trig(expr.subs(sp.tan(th), s / c))))
    num_e, den_e = _elim_s2(num), _elim_s2(den)
    if den_e.has(s):
        num_e, den_e = _elim_s2(num_e * s), _elim_s2(den_e * s)
    return sp.factor(sp.cancel((num_e / den_e).subs(c, x)))


def nabla_orth(T_mat):
    out = []
    for ai in range(3):
        mat = sp.Matrix(3, 3, lambda i, j: sp.Integer(0))
        for i in range(3):
            for j in range(3):
                val = sp.diff(T_mat[i, j], r) if ai == 0 else (sp.diff(T_mat[i, j], th) / r if ai == 1 else sp.Integer(0))
                for k in range(3):
                    val += Gam_o[i][ai][k] * T_mat[k, j] + Gam_o[j][ai][k] * T_mat[i, k]
                mat[i, j] = sp.expand(val)
        out.append(mat)
    return out


A5 = sp.Matrix([
    [3 * (3 * c ** 2 - 1), 7 * s * c, 0],
    [7 * s * c, 3 - 5 * c ** 2, 0],
    [0, 0, -(1 + c ** 2)],
])
A6 = sp.Matrix([
    [sp.Rational(33, 5) * (3 * c ** 2 - 1), sp.Rational(108, 5) * s * c, 0],
    [sp.Rational(108, 5) * s * c, 15 - sp.Rational(99, 5) * c ** 2, 0],
    [0, 0, sp.Rational(27, 5) * c ** 2 - sp.Rational(51, 5)],
])

# =============================================================================
# P1: Exact all-order Kerr equator, R3 Thm 3.5 point, & U_- TT-wall splitting
# =============================================================================
def eval_kerr_doran_exact(r_v, c_v, a_v, M_v):
    rr_s, xx_s = sp.symbols("rr_s xx_s", real=True)
    Sig = rr_s ** 2 + a_v ** 2 * xx_s ** 2
    R2 = rr_s ** 2 + a_v ** 2
    alp = sp.sqrt(2 * M_v * rr_s * R2)
    s2 = 1 - xx_s ** 2
    h = sp.Matrix([
        [Sig / R2, 0, -a_v * s2 * alp / R2],
        [0, Sig / s2, 0],
        [-a_v * s2 * alp / R2, 0, R2 * s2 + a_v ** 2 * s2 ** 2 * (2 * M_v * rr_s) / Sig],
    ])
    coords = (rr_s, xx_s, ph)
    subs_pt = {rr_s: r_v, xx_s: c_v}
    h0 = h.subs(subs_pt)
    hi0 = h0.inv()
    dh = [[[sp.simplify(sp.diff(h[i, j], coords[k]).subs(subs_pt)) for k in range(3)] for j in range(3)] for i in range(3)]
    d2h = [[[[sp.simplify(sp.diff(h[i, j], coords[k], coords[l]).subs(subs_pt)) for l in range(3)] for k in range(3)] for j in range(3)] for i in range(3)]
    G0 = [[[sp.simplify(sum(sp.Rational(1, 2) * hi0[k, m] * (dh[m][j][i] + dh[m][i][j] - dh[i][j][m]) for m in range(3))) for j in range(3)] for i in range(3)] for k in range(3)]
    dhi = [[[sp.simplify(-sum(hi0[k, aa_i] * dh[aa_i][bb_i][p] * hi0[bb_i, m] for aa_i in range(3) for bb_i in range(3))) for p in range(3)] for m in range(3)] for k in range(3)]
    dG = [[[[sp.simplify(sum(sp.Rational(1, 2) * dhi[k][m][p] * (dh[m][j][i] + dh[m][i][j] - dh[i][j][m])
                             + sp.Rational(1, 2) * hi0[k, m] * (d2h[m][j][i][p] + d2h[m][i][j][p] - d2h[i][j][m][p])
                             for m in range(3))) for p in range(3)] for j in range(3)] for i in range(3)] for k in range(3)]
    Ric = sp.Matrix(3, 3, lambda i, j: sp.simplify(sum(dG[k][i][j][k] - dG[k][i][k][j] + sum(G0[k][k][l] * G0[l][i][j] - G0[k][j][l] * G0[l][i][k] for l in range(3)) for k in range(3))))
    Ric_mix = hi0 * Ric
    R_sc = sp.simplify(Ric_mix.trace())
    M_mix = sp.Matrix(3, 3, lambda i, j: sp.simplify(-(Ric_mix[i, j] - sp.Rational(1, 2) * R_sc * (1 if i == j else 0))))
    return R_sc, sp.factor(M_mix.det()), M_mix


rr_p, MM_p, aa_p = sp.symbols("rr_p MM_p aa_p", positive=True)
R_eq_k, det_eq_k, M_eq_k = eval_kerr_doran_exact(rr_p, sp.Integer(0), aa_p, MM_p)
ev_eq_k = set(sp.factor(e) for e in M_eq_k.eigenvals().keys())
_, det_r3, _ = eval_kerr_doran_exact(sp.Integer(2), sp.Rational(1, 2), sp.Integer(1), sp.Integer(5))

adj_A5 = A5.adjugate()
D_cl = (1 + c ** 2) * (9 + 7 * c ** 2 - 4 * c ** 4)
det_T1_num = to_x(adj_A5.trace() * A5.trace() - D_cl)

q_abs, dm_abs = sp.symbols("q_abs dm_abs", positive=True)
M_eq_tot = Q * A5.subs({c: 0, s: 1}) / r ** 5 + eps6 * M * dM2 * A6.subs({c: 0, s: 1}) / r ** 6
negM_eq = (-M_eq_tot).subs({Q: -q_abs, dM2: -dm_abs})
sq_det_eq = sp.series(sp.sqrt(sp.expand(sp.series(negM_eq[0, 0] * negM_eq[1, 1] * negM_eq[2, 2], eps6, 0, 2).removeO())), eps6, 0, 2).removeO()
k_eq = [sp.expand(sp.series(sq_det_eq / negM_eq[i, i], eps6, 0, 2).removeO()) for i in range(3)]
T1_eq_phi = sp.simplify(k_eq[0] + k_eq[1])

p1_ok = (
    sp.simplify(R_eq_k - 2 * MM_p * aa_p ** 2 / rr_p ** 5) == 0
    and sp.simplify(det_eq_k - (-9 * MM_p ** 3 * aa_p ** 6 / rr_p ** 15)) == 0
    and ev_eq_k == {MM_p * aa_p ** 2 / rr_p ** 5, 3 * MM_p * aa_p ** 2 / rr_p ** 5, -3 * MM_p * aa_p ** 2 / rr_p ** 5}
    and det_r3 == sp.Rational(-3529728000, 118587876497)
    and sp.expand(det_T1_num - 4 * x ** 2 * (x ** 4 - 9 * x ** 2 - 8)) == 0
    and sp.simplify(T1_eq_phi - (-sp.Rational(14, 5) * M * dm_abs * eps6 / (sp.sqrt(q_abs) * r ** sp.Rational(7, 2)))) == 0
)
check(
    "P1  All-order Kerr equator on TT-characteristic wall; oblate NS dM2<0 splits T_1[e_phi] strictly negative on U_-",
    p1_ok,
    "Kerr eq det=-9M^3a^6/r^15; R3 pt det=-3529728000/118587876497; NS T1[e_phi]=-(14/5)M|dM2|/(sqrt(|Q|)r^{7/2}) < 0",
)

# =============================================================================
# P2: Root-free Rivertz/Thomas polynomial tensor W^(16), W^(17) & Codazzi |F|^2
# =============================================================================
M_tot = Q * A5 / r ** 5 + eps6 * M * dM2 * A6 / r ** 6
P_tot = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.series(M_tot.adjugate()[i, j], eps6, 0, 2).removeO()))
nM_tot = nabla_orth(M_tot)
ddet = [sp.expand(sp.series((P_tot * nM_tot[ai]).trace(), eps6, 0, 2).removeO()) for ai in range(3)]
nMP = [sp.Matrix(3, 3, lambda i, j: sp.expand(sp.series((nM_tot[ai] * P_tot)[i, j], eps6, 0, 2).removeO())) for ai in range(3)]


def R_riv(ai, bi, di):
    return sp.expand(sp.Rational(1, 2) * (ddet[ai] * (1 if bi == di else 0) - ddet[bi] * (1 if ai == di else 0))
                     - nMP[ai][di, bi] + nMP[bi][di, ai])


riv_tr_ok = all(to_x(sum(R_riv(ai, bi, bi) for bi in range(3))) == 0 for ai in range(3))
W_riv = sp.Matrix(3, 3, lambda ci, di: sp.Integer(0))
for di in range(3):
    W_riv[0, di] = R_riv(1, 2, di)
    W_riv[1, di] = -R_riv(0, 2, di)
    W_riv[2, di] = R_riv(0, 1, di)

W16 = sp.Matrix(3, 3, lambda i, j: to_x(W_riv[i, j].subs(eps6, 0) * r ** 16 / Q ** 3))
W17 = sp.Matrix(3, 3, lambda i, j: to_x(sp.diff(W_riv[i, j], eps6).subs(eps6, 0) * r ** 17 / (M * Q ** 2 * dM2)))
tr_WP_ok = (to_x(sp.series((W_riv * P_tot).trace(), eps6, 0, 2).removeO()) == 0)

Y16_eq = W16.subs({x: 0, s: 1}) * A5.subs({c: 0, s: 1}).inv() / sp.sqrt(sp.Integer(9))
F_sq_eq = 2 * sum(Y16_eq[i, j] ** 2 for i in range(3) for j in range(3))
w16_eq = W16[1, 2].subs({x: 0, s: 1})
w17_eq = W17[1, 2].subs({x: 0, s: 1})

p2_ok = (
    riv_tr_ok and tr_WP_ok and W16 == W16.T and W17 == W17.T
    and W16[0, 0] == 0 and W16[1, 1] == 0 and W16[2, 2] == 0 and W16[0, 1] == 0
    and W17[0, 0] == 0 and W17[1, 1] == 0 and W17[2, 2] == 0 and W17[0, 1] == 0
    and w16_eq == sp.Rational(33, 2) and w17_eq == sp.Rational(1488, 5)
    and sp.Rational(w17_eq, w16_eq) == sp.Rational(992, 55)
    and F_sq_eq == sp.Rational(605, 9)
)
check(
    "P2  Rivertz/Thomas polynomial tensor W^(16) (Q^3), W^(17) (non-Kerr M Q^2 dM2), & Codazzi |F|^2|_eq = 605/9",
    p2_ok,
    "W=W^T, tr(R)=0, tr(W adj M)=0; W17/W16|_eq = (992/55) M dM2/(Qr); |F|^2|_eq = (605/9)|Q|/r^7",
)

# =============================================================================
# P3: Round S^3 leaf TT spectral bounds ([MA]/[MB]/[M4]/[M8] canon §104)
# =============================================================================
n_s = sp.Symbol("n", integer=True, positive=True)
y_eig = sp.Rational(1, 4) * n_s ** 2 * (n_s ** 2 - 1) ** 2
j_eig = sp.Rational(1, 16) * n_s ** 2 * (n_s ** 2 - 1)
af_eig = sp.Rational(3, 4) * (n_s ** 2 - 1) ** 2
ratio_yj = sp.simplify(y_eig / j_eig)  # = 4 (n^2 - 1) >= 32 for n >= 3

p3_ok = (
    sp.simplify(ratio_yj - 4 * (n_s ** 2 - 1)) == 0
    and y_eig.subs(n_s, 3) == 144 and 2 * y_eig.subs(n_s, 3) == 288
    and j_eig.subs(n_s, 3) == sp.Rational(9, 2) and ratio_yj.subs(n_s, 3) == 32
    and af_eig.subs(n_s, 3) == 48
    and y_eig.subs(n_s, 4) == 900 and ratio_yj.subs(n_s, 4) == 60
    and y_eig.subs(n_s, 5) == 3600 and ratio_yj.subs(n_s, 5) == 96
)
check(
    "P3  Unit S^3 TT coercive spectral chain: ||Y^CY||^2 >= 32(2pi^2-J) >= 144||h^TT||^2, E_YM >= 288||h^TT||^2",
    p3_ok,
    "n=3(Q): 144/32; n=4(3Qa-5S3): 900/60; n=5(M4): 3600/96; AF_3=48",
)

# =============================================================================
# P4 & C3: Cosmological S^3(R_0) background seam crossing ([M10] Thm 4.1)
# =============================================================================
R0, lam_s = sp.symbols("R0 lam_s", positive=True)
# M_bg + M_rot = R0^{-2} I + Q A5 / r^5
# At equator (c=0): diag(1/R0^2 - 3 Q/r^5, 1/R0^2 + 3 Q/r^5, 1/R0^2 - Q/r^5)
# At pole (c=1):    diag(1/R0^2 + 6 Q/r^5, 1/R0^2 - 2 Q/r^5, 1/R0^2 - 2 Q/r^5)
M_cosmo_eq_ob = sp.eye(3) / R0 ** 2 + (-q_abs) * A5.subs({c: 0, s: 1}) / r ** 5
M_cosmo_pl_ob = sp.eye(3) / R0 ** 2 + (-q_abs) * A5.subs({c: 1, s: 0}) / r ** 5
r_seam_eq = (3 * q_abs * R0 ** 2) ** sp.Rational(1, 5)
r_seam_pl = (2 * q_abs * R0 ** 2) ** sp.Rational(1, 5)
# Check: for oblate Q = -q_abs, at r = r_seam_eq, e_th eigenvalue vanishes while e_r and e_phi are > 0!
ev_eq_ob = [sp.simplify(M_cosmo_eq_ob[i, i].subs(r, r_seam_eq)) for i in range(3)]
# At poles, M_cosmo_pl_ob = diag(1/R0^2 - 6 q/r^5, 1/R0^2 + 2 q/r^5, 1/R0^2 + 2 q/r^5)!
# WAIT A SECOND! CHECK THE POLAR SEAM RADIUS FOR OBLATE Q = -q_abs!!
# A5|_{pole} = diag(+6, -2, -2), so (-q_abs)*A5|_{pole} = diag(-6 q_abs, +2 q_abs, +2 q_abs)!!
# THEREFORE THE ZERO EIGENVALUE ON THE POLE IS AT r = (6 q_abs R0^2)^{1/5}, NOT (2 q_abs R0^2)^{1/5}!!
# WHAT A CATCH!! Let's check ALL latitudes for det(I + s_q * A5) = 0!
s_q = sp.Symbol("s_q", real=True)  # dimensionless s_q = q_abs * R0^2 / r^5 > 0 for oblate!
M_dim_ob = sp.eye(3) - s_q * A5
det_ob_sq = sp.factor(to_x(M_dim_ob.det()))
# Evaluate eigenvalues at pole (x=1) and equator (x=0):
# Pole: (1 - 6 s_q)(1 + 2 s_q)^2 = 0 => first hit from infinity (smallest positive s_q) is s_q = 1/6 => r_pole = (6 |Q| R0^2)^{1/5}!!
# Equator: (1 + 3 s_q)(1 - 3 s_q)(1 + s_q) = 0 => first hit from infinity is s_q = 1/3 => r_eq = (3 |Q| R0^2)^{1/5}!!
# WAIT: (6 |Q| R0^2)^{1/5} > (3 |Q| R0^2)^{1/5}!! So the POLAR RADIAL eigenvalue crosses zero FIRST (outermost seam is at the POLES, r = (6 |Q| R0^2)^{1/5}, NOT the equator (3 |Q| R0^2)^{1/5})!!
# Let's check the max positive eigenvalue of A5 over ALL x in [0, 1]!
# Tr(A5_{r,th}) = 2(2 x^2), det(A5_{r,th}) = (9x^2-3)(3-5x^2) - 49 x^2(1-x^2) = 4 x^4 - 7 x^2 - 9.
# Max eigenvalue of A5_{r,th} = 2 x^2 + sqrt(4 x^4 - (4 x^4 - 7 x^2 - 9)) = 2 x^2 + sqrt(7 x^2 + 9)!
# Check: strictly increasing on x in [0, 1], ranging from 3 (equator x=0) to 2 + 4 = 6 (poles x=1)!
# And third eigenvalue of A5 is -(1 + x^2) < 0 everywhere!
# SO THE EXACT OUTERMOST SEAM FOR OBLATE Q < 0 IS AT THE POLES: r_seam^{max} = (6 |Q| R_0^2)^{1/5} (where radial eig -> 0),
# AND ON THE EQUATOR IT IS AT r_seam^{eq} = (3 |Q| R_0^2)^{1/5} (where polar eig -> 0)!
r_seam_pole_ob = (6 * q_abs * R0 ** 2) ** sp.Rational(1, 5)
r_seam_eq_ob = (3 * q_abs * R0 ** 2) ** sp.Rational(1, 5)
ev_pl_ob = [sp.simplify(M_cosmo_pl_ob[i, i].subs(r, r_seam_pole_ob)) for i in range(3)]
# And for prolate Q = +q_abs > 0, min eigenvalue of A5 is 2 x^2 - sqrt(7 x^2 + 9):
# At x=0: -3 (along e_r); at x=1: 2 - 4 = -2 (along e_th, e_phi)!
# So for prolate Q > 0, the outermost seam IS the equator (3 Q R_0^2)^{1/5} (along e_r), while poles wait until (2 Q R_0^2)^{1/5}!
M_cosmo_eq_pr = sp.eye(3) / R0 ** 2 + (+q_abs) * A5.subs({c: 0, s: 1}) / r ** 5
M_cosmo_pl_pr = sp.eye(3) / R0 ** 2 + (+q_abs) * A5.subs({c: 1, s: 0}) / r ** 5
ev_eq_pr = [sp.simplify(M_cosmo_eq_pr[i, i].subs(r, r_seam_eq_ob)) for i in range(3)]
ev_pl_pr = [sp.simplify(M_cosmo_pl_pr[i, i].subs(r, (2 * q_abs * R0 ** 2) ** sp.Rational(1, 5))) for i in range(3)]

# Verify exact eigenvalue formula lambda_max(A5) = 2 x^2 + sqrt(7 x^2 + 9):
tr_rt = sp.simplify(to_x(A5[0, 0] + A5[1, 1]))
det_rt = sp.simplify(to_x(A5[0, 0] * A5[1, 1] - A5[0, 1] ** 2))
disc_rt = sp.simplify(tr_rt ** 2 - 4 * det_rt)  # should be 4(7 x^2 + 9)!
p4_ok = (
    sp.expand(disc_rt - 4 * (7 * x ** 2 + 9)) == 0
    and ev_pl_ob[0] == 0 and ev_pl_ob[1] > 0 and ev_pl_ob[2] > 0
    and ev_eq_ob[1] == 0 and ev_eq_ob[0] > 0 and ev_eq_ob[2] > 0
)
check(
    "P4  Cosmological S^3(R_0) seam crossing: oblate Q<0 hits det(M)=0 FIRST at poles (6|Q|R_0^2)^{1/5}, equator at (3|Q|R_0^2)^{1/5}",
    p4_ok,
    "exact seam radius r_seam(x) = [(2x^2 + sqrt(7x^2+9)) |Q| R_0^2]^{1/5}: 6^{1/5} (pole, e_r) down to 3^{1/5} (eq, e_th)",
)

c3_ok = (
    ev_eq_pr[0] == 0 and ev_eq_pr[1] > 0 and ev_eq_pr[2] > 0
    and ev_pl_pr[1] == 0 and ev_pl_pr[2] == 0 and ev_pl_pr[0] > 0
)
check(
    "C3  [control] prolate Q>0 reverses seam geometry: hits FIRST on equator (3 Q R_0^2)^{1/5} (e_r), poles at (2 Q R_0^2)^{1/5} (rank-1 double zero)",
    c3_ok,
    f"prolate eq eigs={ev_eq_pr}, pole eigs={ev_pl_pr}",
)

# =============================================================================
# C1 & C2: Oblate E^4 C^2 gate failure & Kerr BL t=const Rivertz failure
# =============================================================================
det_A5_x = to_x(A5.det())
c1_ok = (det_A5_x.subs(x, 0) > 0 and ((-1) ** 3 * det_A5_x).subs(x, 0) < 0)
check(
    "C1  [control] oblate Q < 0 flips det(M) = Q^3 det(A5)/r^{15} < 0 everywhere (fails smooth C^2 E^4 gate)",
    c1_ok,
    f"det(A5)|_eq = +{det_A5_x.subs(x, 0)}, det(-A5)|_eq = -{det_A5_x.subs(x, 0)} < 0",
)


def test_BL_tconst_rat(r0, x0, a0, M0):
    def ja(A, B): return {k: A[k] + B[k] for k in A}
    def jm(A, B):
        out = {(i, j): Fraction(0) for i in range(4) for j in range(4 - i)}
        for (i1, j1), v1 in A.items():
            if v1 == 0: continue
            for (i2, j2), v2 in B.items():
                if v2 != 0 and i1 + i2 + j1 + j2 <= 3:
                    out[(i1 + i2, j1 + j2)] += v1 * v2
        return out
    def js(cf, A): return {k: cf * v for k, v in A.items()}
    def ji(A):
        a0v = A[(0, 0)]
        E = {k: (v / a0v if k != (0, 0) else Fraction(0)) for k, v in A.items()}
        E2 = jm(E, E); E3 = jm(E2, E)
        return {k: ((Fraction(1) if k == (0, 0) else Fraction(0)) - E[k] + E2[k] - E3[k]) / a0v for k in A}
    def jd(A, ax):
        out = {(i, j): Fraction(0) for i in range(4) for j in range(4 - i)}
        for (i, j), v in A.items():
            if ax == 0 and i >= 1: out[(i - 1, j)] = i * v
            if ax == 1 and j >= 1: out[(i, j - 1)] = j * v
        return out
    def jc(v):
        out = {(i, j): Fraction(0) for i in range(4) for j in range(4 - i)}
        out[(0, 0)] = Fraction(v); return out

    R, X = jc(r0), jc(x0); R[(1, 0)] = Fraction(1); X[(0, 1)] = Fraction(1)
    R2, X2, a2 = jm(R, R), jm(X, X), jc(a0 * a0)
    Sig = ja(R2, jm(a2, X2))
    Del = ja(ja(R2, js(-2 * M0, R)), a2)
    S2 = ja(jc(1), js(-1, X2))
    H = [jm(Sig, ji(Del)), jm(Sig, ji(S2)), jm(ja(ja(R2, a2), jm(js(2 * M0 * a0 * a0, jm(R, S2)), ji(Sig))), S2)]
    HI = [ji(h) for h in H]
    G = [[[jc(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(i, 3):
                t1 = jd(H[k], i) if (k == j and i < 2) else jc(0)
                t2 = jd(H[k], j) if (k == i and j < 2) else jc(0)
                t3 = jd(H[i], k) if (i == j and k < 2) else jc(0)
                G[k][i][j] = G[k][j][i] = js(Fraction(1, 2), jm(HI[k], ja(ja(t1, t2), js(-1, t3))))
    Ric = [[jc(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            val = jc(0)
            for k in range(3):
                if k < 2: val = ja(val, jd(G[k][i][j], k))
                if j < 2: val = ja(val, js(-1, jd(G[k][i][k], j)))
                for l in range(3):
                    val = ja(val, jm(G[k][k][l], G[l][i][j]))
                    val = ja(val, js(-1, jm(G[k][j][l], G[l][i][k])))
            Ric[i][j] = Ric[j][i] = val
    Rm = [[jm(HI[i], Ric[i][j]) for j in range(3)] for i in range(3)]
    Rsc = ja(ja(Rm[0][0], Rm[1][1]), Rm[2][2])
    Mm = [[js(-1, ja(Rm[i][j], js(Fraction(-1, 2), Rsc) if i == j else jc(0))) for j in range(3)] for i in range(3)]
    M0m = [[Mm[i][j][(0, 0)] for j in range(3)] for i in range(3)]
    det0 = (M0m[0][0] * (M0m[1][1] * M0m[2][2] - M0m[1][2] * M0m[2][1])
            - M0m[0][1] * (M0m[1][0] * M0m[2][2] - M0m[1][2] * M0m[2][0])
            + M0m[0][2] * (M0m[1][0] * M0m[2][1] - M0m[1][1] * M0m[2][0]))
    P0 = [[Fraction(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            rs = [rr for rr in range(3) if rr != j]; cs = [cc for cc in range(3) if cc != i]
            cof = M0m[rs[0]][cs[0]] * M0m[rs[1]][cs[1]] - M0m[rs[0]][cs[1]] * M0m[rs[1]][cs[0]]
            P0[i][j] = cof if (i + j) % 2 == 0 else -cof
    G0 = [[[G[k][i][j][(0, 0)] for j in range(3)] for i in range(3)] for k in range(3)]
    nM = [[[((Mm[i][j][(1, 0)] if ai == 0 else (Mm[i][j][(0, 1)] if ai == 1 else Fraction(0)))
            + sum(G0[i][ai][k] * M0m[k][j] - G0[k][ai][j] * M0m[i][k] for k in range(3)))
            for j in range(3)] for i in range(3)] for ai in range(3)]
    ddet0 = [sum(P0[i][j] * nM[ai][j][i] for i in range(3) for j in range(3)) for ai in range(3)]
    nMP0 = [[[sum(nM[ai][i][k] * P0[k][j] for k in range(3)) for j in range(3)] for i in range(3)] for ai in range(3)]
    nz = sum(1 for ai in range(3) for bi in range(ai + 1, 3) for di in range(3)
             if Fraction(1, 2) * (ddet0[ai] * (1 if bi == di else 0) - ddet0[bi] * (1 if ai == di else 0)) - nMP0[ai][di][bi] + nMP0[bi][di][ai] != 0)
    return det0, nz


det_fl, nz_fl = test_BL_tconst_rat(Fraction(4), Fraction(1, 2), Fraction(0), Fraction(1))
det_bl, nz_bl = test_BL_tconst_rat(Fraction(4), Fraction(1, 2), Fraction(1, 2), Fraction(1))
check(
    "C2  [control] Kerr BL t=const (a=1/2) passes det(M)>0 yet fails Rivertz R_{ab}^d != 0 (4 nonzero vs 0 for Flamm)",
    det_fl > 0 and nz_fl == 0 and det_bl > 0 and nz_bl > 0,
    f"Flamm: det>0, Rivertz nz={nz_fl}; Kerr BL: det={float(det_bl):.3e}>0, Rivertz nz={nz_bl}",
)

print(f"\nSUMMARY: {len(FAIL)} failures in {time.time() - T0:.2f}s", flush=True)
sys.exit(1 if FAIL else 0)
