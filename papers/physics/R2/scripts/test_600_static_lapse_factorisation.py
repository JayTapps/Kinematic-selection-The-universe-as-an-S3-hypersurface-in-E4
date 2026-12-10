#!/usr/bin/env python3
"""
test_600 -- THE LAPSE OF ANY STATIC SPHERICAL STAR IS THE TILT OF FLAMM'S EMBEDDING TIMES THE FOCUSING OF RADIAL
            LIGHT; N/N_tilt IS CONSTANT IFF rho + p_r = 0, AND 1 WHEN IT VANISHES OUT TO THE NORMALISATION; NEWTON AS
            INNER MASS PLUS OUTER SHELLS; THE TIDAL FIELD AS THE EMBEDDING'S DEPARTURE FROM UMBILICITY

For R2 ("Clocks inside a star"), Lemma 2.1, Proposition 2.2, Lemma 3.1, Theorem 3.2, Corollaries 3.3-3.4 and
Proposition 4.1.

Conventions. Signature (-,+,+,+), c = 1, G kept as a symbol. ds^2 = -N(r)^2 dt^2 + h(r) dr^2 + r^2 dOmega^2 with
h = 1/(1 - 2 G m(r)/r). Riemann R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb,
Ricci R_bd = R^a_bad. The stress tensor is read off as T^a_b = G^a_b/(8 pi G) = diag(-rho, p_r, p_t, p_t). The
embedding of the slice in E^4 is X = (r omega, z(r)), omega in S^2, with z' = tan(alpha); alpha is the angle between the
embedded slice's unit normal and the axis e_4 (the tilt), and 2 G m/r = sin^2(alpha). All arithmetic is exact symbolic.

PRE-REGISTERED:
  P1 [M] (Lemma 2.1) The hypersurface of revolution X = (r omega, z(r)) with z' = tan(alpha) has induced metric
     sec^2(alpha) dr^2 + r^2 dOmega^2, which is the slice's iff sin^2(alpha) = 2 G m/r. Its unit normal has e_4-component
     cos(alpha) = sqrt(1 - 2 G m/r). Its principal curvatures are k_mer = (sin alpha)' and k_sph = sin(alpha)/r, and
     Gauss holds: k_sph^2 = Q := K(theta,phi) = 2 G m/r^3 and k_mer k_sph = P := K(r,theta) = G m'/r^2 - G m/r^3, the
     slice's intrinsic sectional curvatures (computed from the 3-metric). Positive controls: m = 0 gives the flat plane
     (alpha = 0); m = M gives Flamm's paraboloid z = sqrt(8 G M (r - 2 G M)), with k_mer = -k_sph/2.
  P2 [OS] (Lemma 3.1) For general N(r), h(r), a radial null geodesic with Killing energy E = N^2 dt/dlam has
     dr/dlam = E/(N sqrt h), and the geodesic equation gives d^2r/dlam^2 = -(E^2/(N^2 h)) (ln N sqrt h)'. The 4D Ricci
     tensor gives R_ab k^a k^b = (2 E^2/(r N^2 h)) (ln N sqrt h)' = -2 (d^2r/dlam^2)/r, which is Raychaudhuri's equation
     for the shear-free, twist-free radial congruence (theta = 2 r_dot/r). With T as above, T_ab k^a k^b =
     (rho + p_r) E^2/N^2, so G_ab = 8 pi G T_ab gives R_kk = 8 pi G (rho + p_r) E^2/N^2.
  P3 [OS] (Theorem 3.2) For general N(r), m(r): rho = m'/(4 pi r^2), and (ln N sqrt h)' = 4 pi G r h (rho + p_r)
     identically. Hence N = cos(alpha) F with F := N sqrt h = E dlam/dr, d ln F/dr = 4 pi G r h (rho + p_r), F = 1
     where the exterior is Schwarzschild. Under rho + p_r >= 0, F is non-decreasing in r, so N <= cos(alpha) below the
     surface.
  P4 [OS] (Corollary 3.3) For N = sqrt f, h = 1/f with f = 1 - 2GM/r (Schwarzschild), 1 - 2GM/r + G Q^2/r^2
     (Reissner-Nordstrom), 1 - H^2 r^2 (de Sitter static patch), 1 - 2GM/r - L r^2/3 (Kottler): rho + p_r = 0 and
     N = cos(alpha) exactly. For Reissner-Nordstrom, G^a_b = 8 pi G T^a_b with T the Maxwell stress of F_tr = Q/r^2,
     (Q^2/8 pi r^4) diag(-1,-1,1,1): the radial field's tension equals its energy density. Negative control: the
     Einstein static universe N = 1, h = 1/(1 - r^2/a^2) has rho + p_r = 1/(4 pi G a^2) > 0 and N != cos(alpha), with
     d ln F/dr = 4 pi G r h (rho + p_r) (the identity holds where the tilt rule fails).
  P5 [OS] (Proposition 2.2) For the general static metric, the orthonormal Weyl component C_(t r t r) minus (2/3)(P - Q)
     is a constant multiple c of the anisotropy p_t - p_r (c is computed and reported; the check is that it is a
     constant). So for isotropic pressure C_(t r t r) = (2/3)(P - Q) = (8 pi G/3)(rho - rhobar), rhobar = 3 m/(4 pi r^3).
     Schwarzschild control: C_(t r t r) = -2 G M/r^3.
  P6 [Newtonian] (Proposition 4.1) For a general density rho(r) on [0, R]: ln cos(alpha) = -G m(r)/r + O(G^2);
     Phi_in = -G m(r)/r and Phi_out = -4 pi G int_r^R rho s ds sum to the Newtonian potential: (r^2 Phi')'/r^2 =
     4 pi G rho, Phi(R) = -G M/R, Phi' = G m/r^2 (the whole force from the inner mass); and the tilt's slope at r depends on
     m(r) only (d/drho(s) of alpha(r) is zero for s > r).
  P7 [OS] (Corollary 3.3, the local form) A hollow shell: m = 0 for r < R1, m = M (3x^2 - 2x^3), x = (r - R1)/(R2 - R1),
     on [R1, R2], Schwarzschild outside, with p_r = 0 in the shell (so rho + p_r = rho >= 0). N'/N in the shell is solved
     from the Einstein tensor at p_r = 0 and integrated inwards from N(R2) = sqrt(1 - 2GM/R2) (G = 1, M = 1/10, R1 = 1,
     R2 = 2, 30 digits). Inside, -N0^2 dt^2 + dr^2 + r^2 dOmega^2 has zero Einstein tensor, so rho + p_r = 0 there, and
     N_tilt = 1; yet N = N0 = F(R1) = exp(-4 pi G int_R1^R2 r h rho dr) < 1, a constant. So rho + p_r = 0 on an interval
     makes N/N_tilt constant there, and not 1 when matter lies further out.

P7 was added on 18 November 2026, when Corollary 3.3 was restated to its local form (aiXiv's check of R2 version 1
pointed out that the earlier statement needed rho + p_r = 0 out to the normalisation).

Re-posed checks (first run, 1 November 2026): two checks failed for reasons in the script, not the mathematics.
  P3: sympy does not reduce sqrt(u) sqrt(1/u) to 1 without knowing u = 1 - 2Gm/r > 0. Since N, cos(alpha) and F are all
      positive in the static region, N = cos(alpha) F is now checked as N^2 = (1 - 2Gm/r) F^2.
  P4: the Maxwell stress was first built as F^a_c F_bc instead of F^ac F_bc (an index error in the script). Corrected.
"""
import sys
import time
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def z0(e):
    return sp.simplify(sp.expand_trig(sp.expand(e))) == 0


# ------------------------------------------------------------------------------------------------- tensor engine
def curvature(g, X):
    """Christoffels, Riemann R^a_bcd, Ricci R_bd, scalar, Einstein G^a_b for metric g in coordinates X."""
    n = len(X)
    gi = sp.simplify(g.inv())
    Gam = [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e]))
                             for e in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]
    Rm = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if c >= d:
                        continue
                    v = (sp.diff(Gam[a][d][b], X[c]) - sp.diff(Gam[a][c][b], X[d])
                         + sum(Gam[a][c][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][c][b] for e in range(n)))
                    v = sp.simplify(v)
                    Rm[(a, b, c, d)] = v
                    Rm[(a, b, d, c)] = -v
    for a in range(n):
        for b in range(n):
            for c in range(n):
                Rm[(a, b, c, c)] = sp.Integer(0)
    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(Rm[(a, b, a, d)] for a in range(n))))
    Rs = sp.simplify(sum(gi[b, d] * Ric[b, d] for b in range(n) for d in range(n)))
    Gud = sp.simplify(gi * Ric - Rs / 2 * sp.eye(n))
    return Gam, Rm, Ric, Rs, Gud, gi


t, r, th, ph = sp.symbols("t r theta phi", real=True)
G = sp.Symbol("G", positive=True)
X4 = [t, r, th, ph]
Nf = sp.Function("N")(r)
mf = sp.Function("m")(r)
hf = sp.Function("h")(r)

# ------------------------------------------------------------------------------------------------- P1 embedding
print("P1  [M] Flamm's embedding of the slice: induced metric, tilt, principal curvatures, Gauss")
al = sp.Function("alpha")(r)
zf = sp.Function("z")(r)
Xe = sp.Matrix([r * sp.sin(th) * sp.cos(ph), r * sp.sin(th) * sp.sin(ph), r * sp.cos(th), zf])
q = [r, th, ph]
sub_z = {sp.Derivative(zf, (r, 2)): sp.diff(sp.tan(al), r), sp.Derivative(zf, r): sp.tan(al)}
E = [Xe.diff(v) for v in q]
gind = sp.Matrix(3, 3, lambda i, j: sp.simplify(E[i].dot(E[j]).subs(sub_z)))
ok_metric = sp.simplify(gind - sp.diag(sp.sec(al) ** 2, r ** 2, r ** 2 * sp.sin(th) ** 2)) == sp.zeros(3)
# unit normal: (-sin(alpha) omega, cos(alpha))
om = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
nv = sp.Matrix([-sp.sin(al) * om[0], -sp.sin(al) * om[1], -sp.sin(al) * om[2], sp.cos(al)])
ok_normal = all(sp.simplify(nv.dot(E[i]).subs(sub_z)) == 0 for i in range(3)) and sp.simplify(nv.dot(nv) - 1) == 0
II = sp.Matrix(3, 3, lambda i, j: sp.simplify(nv.dot(Xe.diff(q[i], q[j])).subs(sub_z)))
S = sp.simplify(gind.inv() * II)
k_mer, k_sph = sp.simplify(S[0, 0]), sp.simplify(S[1, 1])
ok_shape = (z0(S[0, 1]) and z0(S[0, 2]) and z0(S[1, 2]) and z0(S[2, 2] - S[1, 1])
            and z0(k_mer - sp.diff(sp.sin(al), r)) and z0(k_sph - sp.sin(al) / r))
# the slice's own sectional curvatures, from the 3-metric with h = 1/(1 - 2Gm/r)
h_m = 1 / (1 - 2 * G * mf / r)
_, Rm3, _, _, _, gi3 = curvature(sp.diag(h_m, r ** 2, r ** 2 * sp.sin(th) ** 2), q)
g3 = sp.diag(h_m, r ** 2, r ** 2 * sp.sin(th) ** 2)


def sec3(i, j):
    Rlow = sum(g3[i, a] * Rm3[(a, j, i, j)] for a in range(3))
    return sp.simplify(Rlow / (g3[i, i] * g3[j, j]))


Qint, Pint = sec3(1, 2), sec3(0, 1)
ok_Q = z0(Qint - 2 * G * mf / r ** 3)
ok_P = z0(Pint - (G * sp.diff(mf, r) / r ** 2 - G * mf / r ** 3))
# Gauss with sin^2(alpha) = 2 G m / r: substitute alpha = asin(sqrt(2 G m / r))
sa = sp.sqrt(2 * G * mf / r)
ksph_m = sp.simplify((k_sph).subs(al, sp.asin(sa)).doit())
kmer_m = sp.simplify((k_mer).subs(al, sp.asin(sa)).doit())
ok_gauss = z0(ksph_m ** 2 - Qint) and z0(kmer_m * ksph_m - Pint)
ok_tilt = z0(sp.cos(sp.asin(sa)) - sp.sqrt(1 - 2 * G * mf / r)) and z0(sp.sec(sp.asin(sa)) ** 2 - h_m)
# controls
M = sp.Symbol("M", positive=True)
zF = sp.sqrt(8 * G * M * (r - 2 * G * M))
ok_ctrl = z0(1 + sp.diff(zF, r) ** 2 - 1 / (1 - 2 * G * M / r)) and sp.asin(sp.sqrt(2 * G * 0 / r)) == 0
# vacuum: k_mer = -k_sph/2 (the saddle shape of Flamm's paraboloid)
ksM = sp.sqrt(2 * G * M / r) / r
kmM = sp.diff(sp.sqrt(2 * G * M / r), r)
ok_ctrl &= z0(kmM + ksM / 2)
check("induced metric sec^2(alpha) dr^2 + r^2 dOmega^2; normal (-sin a omega, cos a)", ok_metric and ok_normal)
check("principal curvatures k_mer = (sin a)', k_sph = sin a / r (twice)", ok_shape)
check("intrinsic K(th,ph) = 2Gm/r^3, K(r,th) = Gm'/r^2 - Gm/r^3; Gauss: k_sph^2 = Q, k_mer k_sph = P",
      ok_Q and ok_P and ok_gauss)
check("tilt cos(alpha) = sqrt(1 - 2Gm/r), sec^2(alpha) = g_rr; controls: m = 0 flat, m = M Flamm's paraboloid, k_mer = -k_sph/2",
      ok_tilt and ok_ctrl)

# ------------------------------------------------------------------------------------------------- P2 radial light
print("P2  [OS] radial light: the geodesic equation, R_kk, Raychaudhuri, T_kk")
g4 = sp.diag(-Nf ** 2, hf, r ** 2, r ** 2 * sp.sin(th) ** 2)
Gam, Rm, Ric, Rs, Gud, gi = curvature(g4, X4)
Esym = sp.Symbol("E", positive=True)
tdot = Esym / Nf ** 2
rdot = Esym / (Nf * sp.sqrt(hf))
ok_null = z0(-Nf ** 2 * tdot ** 2 + hf * rdot ** 2)
rddot_geo = -(Gam[1][0][0] * tdot ** 2 + Gam[1][1][1] * rdot ** 2)
rddot_chain = rdot * sp.diff(rdot, r)
target = -(Esym ** 2 / (Nf ** 2 * hf)) * sp.diff(sp.log(Nf * sp.sqrt(hf)), r)
ok_geo = z0(rddot_geo - rddot_chain) and z0(rddot_geo - target)
k = [tdot, rdot, 0, 0]
Rkk = sp.simplify(sum(Ric[a, b] * k[a] * k[b] for a in range(4) for b in range(4)))
ok_Rkk = z0(Rkk - 2 * Esym ** 2 / (r * Nf ** 2 * hf) * sp.diff(sp.log(Nf * sp.sqrt(hf)), r)) and z0(Rkk + 2 * target / r)
# Raychaudhuri: theta = 2 rdot/r ; dtheta/dlam = rdot d/dr(theta) ; dtheta/dlam + theta^2/2 + R_kk = 0
theta_ex = 2 * rdot / r
ok_ray = z0(rdot * sp.diff(theta_ex, r) + theta_ex ** 2 / 2 + Rkk)
rho_s, pr_s, pt_s = sp.symbols("rho p_r p_t")
Tud = sp.diag(-rho_s, pr_s, pt_s, pt_s)
Tdd = g4 * Tud
Tkk = sp.simplify(sum(Tdd[a, b] * k[a] * k[b] for a in range(4) for b in range(4)))
ok_Tkk = z0(Tkk - (rho_s + pr_s) * Esym ** 2 / Nf ** 2)
# with rho, p_r read off from G^a_b: G_kk = R_kk (k null) = 8 pi G T_kk
rho_e = -Gud[0, 0] / (8 * sp.pi * G)
pr_e = Gud[1, 1] / (8 * sp.pi * G)
Gdd = g4 * Gud
Gkk = sum(Gdd[a, b] * k[a] * k[b] for a in range(4) for b in range(4))
ok_J = z0(Gkk - Rkk) and z0(Rkk - 8 * sp.pi * G * (rho_e + pr_e) * Esym ** 2 / Nf ** 2)
check("null; d2r/dlam2 from the geodesic equation = -(E^2/N^2 h)(ln N sqrt h)'", ok_null and ok_geo)
check("R_kk = (2E^2/(r N^2 h))(ln N sqrt h)' = -2 rddot/r; Raychaudhuri for theta = 2 rdot/r", ok_Rkk and ok_ray)
check("T_kk = (rho + p_r) E^2/N^2; R_kk = G_kk = 8 pi G (rho + p_r) E^2/N^2", ok_Tkk and ok_J)

# ------------------------------------------------------------------------------------------------- P3 factorisation
print("P3  [OS] the factorisation N = cos(alpha) F")
g4m = g4.subs(hf, h_m).doit()
_, _, _, _, Gudm, _ = curvature(g4m, X4)
rho_m = sp.simplify(-Gudm[0, 0] / (8 * sp.pi * G))
pr_m = sp.simplify(Gudm[1, 1] / (8 * sp.pi * G))
ok_rho = z0(rho_m - sp.diff(mf, r) / (4 * sp.pi * r ** 2))
lhs = sp.diff(sp.log(Nf * sp.sqrt(h_m)), r)
ok_id = z0(lhs - 4 * sp.pi * G * r * h_m * (rho_m + pr_m))
ok_id2 = z0(sp.diff(sp.log(Nf ** 2 * h_m), r) - 8 * sp.pi * G * r * h_m * (rho_m + pr_m))
# F = N sqrt h = E dlam/dr
F_ = Nf * sp.sqrt(h_m)
# N, cos(alpha) and F are positive in the static region r > 2Gm(r), so the products are compared through their squares
ok_F = z0(F_ - Esym / rdot.subs(hf, h_m)) and z0(Nf ** 2 - (1 - 2 * G * mf / r) * F_ ** 2)
# exterior Schwarzschild: F^2 = N^2 h = 1
ok_ext = sp.simplify((1 - 2 * G * M / r) * (1 / (1 - 2 * G * M / r)) - 1) == 0
check("rho = m'/(4 pi r^2); (ln N sqrt h)' = 4 pi G r h (rho + p_r) for every N(r), m(r)", ok_rho and ok_id and ok_id2)
check("F := N sqrt h = E dlam/dr, N = cos(alpha) F; F = 1 on the Schwarzschild exterior", ok_F and ok_ext)

# ------------------------------------------------------------------------------------------------- P4 four vacua
print("P4  [OS] rho + p_r = 0: Schwarzschild, Reissner-Nordstrom, de Sitter, Kottler; Einstein static as control")
Q_, H_, L_ = sp.symbols("Q H Lambda", positive=True)
cases = {
    "Schwarzschild": 1 - 2 * G * M / r,
    "Reissner-Nordstrom": 1 - 2 * G * M / r + G * Q_ ** 2 / r ** 2,
    "de Sitter": 1 - H_ ** 2 * r ** 2,
    "Kottler": 1 - 2 * G * M / r - L_ * r ** 2 / 3,
}
oks = []
for name, f in cases.items():
    gg = sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)
    _, _, _, _, Gf, _ = curvature(gg, X4)
    rpp = sp.simplify((-Gf[0, 0] + Gf[1, 1]) / (8 * sp.pi * G))
    m_f = sp.simplify(r * (1 - f) / (2 * G))
    tilt = sp.sqrt(1 - 2 * G * m_f / r)
    oks.append(rpp == 0 and sp.simplify(tilt - sp.sqrt(f)) == 0)
    if name == "Reissner-Nordstrom":
        # Maxwell stress of F_tr = Q/r^2 (Gaussian units): T^a_b = (1/4pi)(F^ac F_bc - delta F^2/4)
        Fdd = sp.zeros(4)
        Fdd[0, 1], Fdd[1, 0] = Q_ / r ** 2, -Q_ / r ** 2
        gin = gg.inv()
        Fuu = gin * Fdd * gin
        F2 = sum(Fuu[a, b] * Fdd[a, b] for a in range(4) for b in range(4))
        TM = sp.Matrix(4, 4, lambda a, b: sp.simplify((sum(Fuu[a, c] * Fdd[b, c] for c in range(4))
                                                      - sp.KroneckerDelta(a, b) * F2 / 4) / (4 * sp.pi)))
        okM = sp.simplify(Gf - 8 * sp.pi * G * TM) == sp.zeros(4)
        okM &= sp.simplify(TM - Q_ ** 2 / (8 * sp.pi * r ** 4) * sp.diag(-1, -1, 1, 1)) == sp.zeros(4)
        oks.append(okM)
check("rho + p_r = 0 and N = cos(alpha) exactly in all four; RN is Einstein-Maxwell with T = (Q^2/8pi r^4)diag(-1,-1,1,1)",
      all(oks))
aE = sp.Symbol("a", positive=True)
gE = sp.diag(-1, 1 / (1 - r ** 2 / aE ** 2), r ** 2, r ** 2 * sp.sin(th) ** 2)
_, _, _, _, GE, _ = curvature(gE, X4)
rpE = sp.simplify((-GE[0, 0] + GE[1, 1]) / (8 * sp.pi * G))
hE = 1 / (1 - r ** 2 / aE ** 2)
ok_neg = z0(rpE - 1 / (4 * sp.pi * G * aE ** 2)) and sp.simplify(1 - sp.sqrt(1 - r ** 2 / aE ** 2)) != 0
ok_neg &= z0(sp.diff(sp.log(sp.sqrt(hE)), r) - 4 * sp.pi * G * r * hE * rpE)
check("negative control: Einstein static universe has rho + p_r = 1/(4 pi G a^2), N != cos(alpha), identity holds",
      ok_neg, f"rho + p_r = {rpE}")

# ------------------------------------------------------------------------------------------------- P5 tides
print("P5  [OS] the tidal field: C_(trtr) = (2/3)(P - Q) + c (p_t - p_r)")
Weyl_trtr = None
Rlow = lambda a, b, c, d: sum(g4m[a, e] * Rm_m[(e, b, c, d)] for e in range(4))
_, Rm_m, Ric_m, Rs_m, Gud_m, _ = curvature(g4m, X4)
g = g4m
n = 4
Rl = Rlow(0, 1, 0, 1)
Cl = (Rl - (g[0, 0] * Ric_m[1, 1] + g[1, 1] * Ric_m[0, 0] - g[0, 1] * Ric_m[1, 0] - g[1, 0] * Ric_m[0, 1]) / (n - 2)
      + Rs_m * (g[0, 0] * g[1, 1] - g[0, 1] ** 2) / ((n - 1) * (n - 2)))
C_hat = sp.simplify(Cl / (-g[0, 0] * g[1, 1]))
pt_m = sp.simplify(Gud_m[2, 2] / (8 * sp.pi * G))
diff_ = sp.simplify(C_hat - sp.Rational(2, 3) * (Pint - Qint))
aniso = sp.simplify(pt_m - pr_m)
coef = sp.simplify(diff_ / aniso)
ok_coef = coef.free_symbols <= {G} and not coef.has(sp.Function)
rhobar = 3 * mf / (4 * sp.pi * r ** 3)
ok_iso = z0(sp.Rational(2, 3) * (Pint - Qint) - sp.Rational(8, 3) * sp.pi * G * (rho_m - rhobar))
gs = sp.diag(-(1 - 2 * G * M / r), 1 / (1 - 2 * G * M / r), r ** 2, r ** 2 * sp.sin(th) ** 2)
_, RmS, RicS, RsS, _, _ = curvature(gs, X4)
CS = sum(gs[0, e] * RmS[(e, 1, 0, 1)] for e in range(4)) / (-gs[0, 0] * gs[1, 1])
ok_S = z0(CS + 2 * G * M / r ** 3)
check("C_(trtr) - (2/3)(P - Q) = c (p_t - p_r) with c a constant; isotropic: (8 pi G/3)(rho - rhobar); Schwarzschild -2GM/r^3",
      ok_coef and ok_iso and ok_S, f"c = {coef}")

# ------------------------------------------------------------------------------------------------- P6 Newton
print("P6  [Newtonian] inner mass plus outer shells")
s, Rr = sp.symbols("s R", positive=True)
rhof = sp.Function("varrho")
m_int = sp.Integral(4 * sp.pi * s ** 2 * rhof(s), (s, 0, r))
Phi_in = -G * m_int / r
Phi_out = -4 * sp.pi * G * sp.Integral(rhof(s) * s, (s, r, Rr))
Phi = Phi_in + Phi_out
dPhi = sp.diff(Phi, r)
ok_force = sp.simplify(dPhi - G * m_int / r ** 2) == 0
ok_pois = sp.simplify(sp.diff(r ** 2 * dPhi, r) / r ** 2 - 4 * sp.pi * G * rhof(r)) == 0
ok_bc = sp.simplify(Phi.subs(r, Rr) + G * m_int.subs(r, Rr) / Rr) == 0
eps = sp.Symbol("epsilon")
ser = sp.series(sp.log(sp.sqrt(1 - 2 * eps * G * mf / r)), eps, 0, 2).removeO()
ok_tilt1 = sp.simplify(ser - (-eps * G * mf / r)) == 0
# slope at r depends on m(r) only: alpha(r) = asin(sqrt(2 G m(r)/r)), m(r) = int_0^r ...; perturbing rho beyond r leaves m(r)
ok_local = sp.diff(m_int, r) == 4 * sp.pi * r ** 2 * rhof(r)
check("Phi_in + Phi_out: Poisson, Phi(R) = -GM/R, Phi' = G m/r^2; ln cos(alpha) = -G m/r + O(G^2)",
      ok_force and ok_pois and ok_bc and ok_tilt1 and ok_local)

# ------------------------------------------------------------------------------------------------- P7 hollow shell
print("P7  [OS] a hollow shell: rho + p_r = 0 inside, N/N_tilt constant and below one")
import mpmath as mp
mp.mp.dps = 30
Nd = sp.Symbol("Nd")
pr_gen = sp.simplify(Gudm[1, 1] / (8 * sp.pi * G)).subs(sp.Derivative(Nf, r), Nd)
sol = sp.solve(sp.Eq(pr_gen, 0), Nd)
ok_sol = len(sol) == 1
dlnN = sp.simplify(sol[0] / Nf) if ok_sol else sp.nan            # N'/N at p_r = 0, in terms of m(r)
Mv, R1, R2 = sp.Rational(1, 10), 1, 2
xx = (r - R1) / (R2 - R1)
m_shell = Mv * (3 * xx ** 2 - 2 * xx ** 3)
f_dlnN = sp.lambdify(r, dlnN.subs(mf, m_shell).doit().subs(G, 1), "mpmath")
f_rho = sp.lambdify(r, (sp.diff(m_shell, r) / (4 * sp.pi * r ** 2)), "mpmath")
f_h = sp.lambdify(r, 1 / (1 - 2 * m_shell / r), "mpmath")
lnN0 = mp.log(mp.sqrt(1 - 2 * Mv / R2)) - mp.quad(f_dlnN, [R1, R2])
N0 = mp.e ** lnN0
F_R1 = mp.e ** (-4 * mp.pi * mp.quad(lambda x: x * f_h(x) * f_rho(x), [R1, R2]))
ok_rho_pos = all(f_rho(mp.mpf(R1) + k * mp.mpf(R2 - R1) / 50) >= 0 for k in range(51))
N0s = sp.Symbol("N0", positive=True)
gin = sp.diag(-N0s ** 2, 1, r ** 2, r ** 2 * sp.sin(th) ** 2)
_, _, _, _, Gin, _ = curvature(gin, X4)
ok_flat = all(z0(Gin[i, j]) for i in range(4) for j in range(4))
ok_const = mp.fabs(N0 - F_R1) < mp.mpf(10) ** -25 and N0 < 1
check("inside the shell rho + p_r = 0 (flat interior) and N_tilt = 1, yet N = F(R1) < 1 is constant",
      ok_sol and ok_flat and ok_rho_pos and ok_const, f"N0 = {mp.nstr(N0, 12)}, F(R1) = {mp.nstr(F_R1, 12)}")

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_600: FAILURES:", FAILURES)
    sys.exit(1)
print("test_600: ALL PASS")
