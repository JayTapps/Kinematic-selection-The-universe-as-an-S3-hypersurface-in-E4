#!/usr/bin/env python3
"""
test_601 -- THE UNIFORM STAR IN CLOSED FORM: A ROUND CAP GLUED TO FLAMM'S PARABOLOID; THE LAPSE AS TILT TIMES
            FOCUSING; BUCHDAHL'S BOUND AS THE SIGN OF THE OPTICAL CURVATURE; NEWTON'S SPLIT

For R2 ("Clocks inside a star"), Proposition 5.1, Corollary 5.2, Lemma 5.3, Proposition 5.4, Remark 5.5 and the
uniform-star example of Section 4.

Conventions. G = c = 1. Signature (-,+,+,+). Uniform density rho, radius R, mass M = 4 pi rho R^3/3. Cap radius
A_c = sqrt(3/(8 pi rho)); r = A_c sin(chi) inside, sin^2(chi_R) = R^2/A_c^2 = 2M/R, c_R := cos(chi_R). Riemann and Weyl
conventions as in test_600. The optical metric of a static metric -N^2 dt^2 + h is h/N^2. Exact symbolic arithmetic
throughout; the example value 2M/R = 4/15 is exact.

PRE-REGISTERED:
  P1 [M] (background) The cap metric A_c^2 (dchi^2 + sin^2 chi dOmega^2) has scalar curvature 6/A_c^2 (= 6 on the unit
     sphere, asserted first). In areal form h = 1/(1 - r^2/A_c^2), m(r) = r^3/(2 A_c^2), rho = m'/(4 pi r^2) =
     3/(8 pi A_c^2). The profile z' = tan(alpha), sin(alpha) = r/A_c, is a circle of radius A_c: the slice is a cap of a
     round 3-sphere. At r = R the tilt cos(chi_R) equals the exterior's sqrt(1 - 2M/R): the slopes match.
  P2 [OS] (Proposition 5.1) N = (3 c_R - cos chi)/2 and p = rho (cos chi - c_R)/(3 c_R - cos chi) satisfy all ten
     components of G^a_b = 8 pi T^a_b, T = diag(-rho, p, p, p); p(R) = 0; N(R) = c_R and N'(R) = d/dr sqrt(1 - 2M/r) at R.
  P3 [OS] (Proposition 5.1) cos(alpha) = cos(chi), F = N/cos(chi) = (3 c_R - cos chi)/(2 cos chi), d ln F/dr =
     4 pi r h (rho + p), F(R) = 1, F < 1 for chi < chi_R; (rho + p) N = rho c_R, a constant; in chi,
     d ln F/dchi = (3 c_R/2) tan(chi)/N.
  P4 [OS] (Corollary 5.2) At the centre cos(alpha) = 1, so N(0) = F(0) = (3 c_R - 1)/2; N(0) > 0 iff c_R > 1/3 iff
     2M/R < 8/9; p(0) = rho (1 - c_R)/(3 c_R - 1) diverges as c_R -> 1/3+. At 2M/R = 4/15, N(0) = (3 sqrt(11/15) - 1)/2
     = 0.7845... exactly.
  P5 [M] (Lemma 5.3, Proposition 5.4) On the unit round S^3, for u = A - B cos chi > 0 the metric g0/u^2 has
     Ric = 2 (A^2 - B^2) g (constant sectional curvature A^2 - B^2), symbolic in A, B; the pointwise formula
     K = u^2 K0 + 2 u phi - |grad u|^2 (with Hess u = phi g0) holds on the unit sphere and on flat R^3
     (u = (1 + |x|^2)/2 gives K = 1, u = (1 - |x|^2)/2 gives K = -1: positive controls). For the star,
     h/N^2 has K = (A^2 - B^2)/A_c^2 with A = 3 c_R/2, B = 1/2: K A_c^2 = (9 c_R^2 - 1)/4. K > 0 iff 2M/R < 8/9;
     K = 0 iff N(0) = 0; K < 0 puts the zero of A - B cos chi at cos chi = 3 c_R, inside the cap.
  P6 [OS] (Remark 5.5) The 4D metric -(A - B cos chi)^2 dt^2 + A_c^2 (dchi^2 + sin^2 chi dOmega^2) has vanishing Weyl
     tensor (all components) for every A, B.
  P7 [Newtonian] (Section 4, the uniform example) Expanding the exact N in eps = M/R at fixed x = r/R: ln N =
     -eps (3 - x^2)/2 + O(eps^2), which is Newton's Phi = -M(3R^2 - r^2)/(2R^3) = Phi_in + Phi_out with
     Phi_in = -M r^2/R^3 (the tilt) and Phi_out = -(3M/2R^3)(R^2 - r^2) (the focusing). The tilt's own gradient gives
     -dPhi_in/dr = +2 M r/R^3: outward and twice Newton's M r/R^3; the tilt's central potential is 0.

Re-posed checks: none.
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


def curvature(g, X):
    n = len(X)
    gi = sp.simplify(g.inv())
    Gam = [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e]))
                             for e in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]
    Rm = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                Rm[(a, b, c, c)] = sp.Integer(0)
                for d in range(c + 1, n):
                    v = (sp.diff(Gam[a][d][b], X[c]) - sp.diff(Gam[a][c][b], X[d])
                         + sum(Gam[a][c][e] * Gam[e][d][b] - Gam[a][d][e] * Gam[e][c][b] for e in range(n)))
                    v = sp.simplify(v)
                    Rm[(a, b, c, d)], Rm[(a, b, d, c)] = v, -v
    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(Rm[(a, b, a, d)] for a in range(n))))
    Rs = sp.simplify(sum(gi[b, d] * Ric[b, d] for b in range(n) for d in range(n)))
    Gud = sp.simplify(gi * Ric - Rs / 2 * sp.eye(n))
    return Gam, Rm, Ric, Rs, Gud, gi


t, chi, th, ph, r = sp.symbols("t chi theta phi r", real=True)
Ac, rho = sp.symbols("A_c rho", positive=True)
A, B = sp.symbols("A B", real=True)
cR = sp.Symbol("c_R", positive=True)

# ------------------------------------------------------------------------------------------------- P1 background
print("P1  [M] background: the cap, its density, the circle profile, the matched slope")
g3u = sp.diag(1, sp.sin(chi) ** 2, sp.sin(chi) ** 2 * sp.sin(th) ** 2)
_, _, _, R3u, _, _ = curvature(g3u, [chi, th, ph])
ok_bg = sp.simplify(R3u - 6) == 0
_, _, _, R3, _, _ = curvature(Ac ** 2 * g3u, [chi, th, ph])
ok_bg &= sp.simplify(R3 - 6 / Ac ** 2) == 0
m_r = r ** 3 / (2 * Ac ** 2)
ok_m = sp.simplify(1 / (1 - 2 * m_r / r) - 1 / (1 - r ** 2 / Ac ** 2)) == 0
ok_m &= sp.simplify(sp.diff(m_r, r) / (4 * sp.pi * r ** 2) - 3 / (8 * sp.pi * Ac ** 2)) == 0
zc = -sp.sqrt(Ac ** 2 - r ** 2)              # circle of radius A_c
sa = r / Ac
ok_circ = sp.simplify(sp.diff(zc, r) - sa / sp.sqrt(1 - sa ** 2)) == 0 and sp.simplify(sa ** 2 - 2 * m_r / r) == 0
Rs_ = sp.Symbol("R", positive=True)
M_ = 4 * sp.pi * (3 / (8 * sp.pi * Ac ** 2)) * Rs_ ** 3 / 3
ok_match = sp.simplify(M_ - m_r.subs(r, Rs_)) == 0 and \
    sp.simplify((1 - 2 * M_ / Rs_) - (1 - Rs_ ** 2 / Ac ** 2)) == 0
check("unit S^3 has R = 6; cap has R = 6/A_c^2", ok_bg)
check("h = 1/(1 - r^2/A_c^2), m = r^3/(2 A_c^2), rho = 3/(8 pi A_c^2); profile a circle; tilt matches at R",
      ok_m and ok_circ and ok_match)

# ------------------------------------------------------------------------------------------------- P2 Schwarzschild interior
print("P2  [OS] Schwarzschild's interior on the cap")
sR = sp.sqrt(1 - cR ** 2)
Nint = (3 * cR - sp.cos(chi)) / 2
rho_c = 3 / (8 * sp.pi * Ac ** 2)
p_int = rho_c * (sp.cos(chi) - cR) / (3 * cR - sp.cos(chi))
g4 = sp.diag(-Nint ** 2, Ac ** 2, Ac ** 2 * sp.sin(chi) ** 2, Ac ** 2 * sp.sin(chi) ** 2 * sp.sin(th) ** 2)
_, _, _, _, Gud, _ = curvature(g4, [t, chi, th, ph])
T = sp.diag(-rho_c, p_int, p_int, p_int)
ok_E = all(z0(Gud[i, j] - 8 * sp.pi * T[i, j]) for i in range(4) for j in range(4))
ok_bc = z0(p_int.subs(chi, sp.acos(cR))) and z0(Nint.subs(chi, sp.acos(cR)) - cR)
# N'(R) in r: dN/dr = (dN/dchi)/(A_c cos chi); exterior d/dr sqrt(1 - 2M/r) = M/(r^2 sqrt(1 - 2M/r))
Mv = Rs_ ** 3 / (2 * Ac ** 2)
dN_in = (sp.diff(Nint, chi) / (Ac * sp.cos(chi))).subs(chi, sp.acos(cR))
dN_out = (Mv / (Rs_ ** 2 * cR))
ok_bc &= z0((dN_in - dN_out).subs(Rs_, Ac * sR))
check("G^a_b = 8 pi T^a_b, all components (isotropic p)", ok_E)
check("p(R) = 0, N(R) = c_R, N'(R) = exterior's", ok_bc)

# ------------------------------------------------------------------------------------------------- P3 factorisation
print("P3  [OS] tilt times focusing on the cap")
F = Nint / sp.cos(chi)
h_chi = 1 / sp.cos(chi) ** 2                   # g_rr at r = A_c sin chi
rr = Ac * sp.sin(chi)
dlnF_dr = sp.diff(sp.log(F), chi) / (Ac * sp.cos(chi))
ok_F = z0(dlnF_dr - 4 * sp.pi * rr * h_chi * (rho_c + p_int)) and z0(F.subs(chi, sp.acos(cR)) - 1)
ok_RN = z0((rho_c + p_int) * Nint - rho_c * cR)
ok_chi = z0(sp.diff(sp.log(F), chi) - (3 * cR / 2) * sp.tan(chi) / Nint)
# F < 1 for chi < chi_R: 1 - F = (3/2)(cos chi - c_R)/cos chi > 0
ok_lt = z0(1 - F - sp.Rational(3, 2) * (sp.cos(chi) - cR) / sp.cos(chi))
check("F = (3c_R - cos chi)/(2 cos chi): d ln F/dr = 4 pi r h (rho + p), F(R) = 1, 1 - F = (3/2)(cos chi - c_R)/cos chi",
      ok_F and ok_lt)
check("(rho + p) N = rho c_R (constant); d ln F/dchi = (3c_R/2) tan chi / N", ok_RN and ok_chi)

# ------------------------------------------------------------------------------------------------- P4 Buchdahl
print("P4  [OS] the centre and Buchdahl's bound")
N0 = Nint.subs(chi, 0)
ok_c = sp.simplify(N0 - (3 * cR - 1) / 2) == 0 and sp.simplify(F.subs(chi, 0) - N0) == 0 and sp.cos(0) == 1
q = sp.Symbol("q", positive=True)                 # q = 2M/R = 1 - c_R^2
sol = sp.solve(sp.Eq((3 * sp.sqrt(1 - q) - 1) / 2, 0), q)
ok_b = sol == [sp.Rational(8, 9)]
ok_b &= sp.limit(p_int.subs(chi, 0), cR, sp.Rational(1, 3), dir="+") == sp.oo
qv = sp.Rational(4, 15)
N0v = ((3 * sp.sqrt(1 - qv) - 1) / 2)
ok_v = sp.simplify(N0v - (3 * sp.sqrt(sp.Rational(11, 15)) - 1) / 2) == 0 and abs(float(N0v) - 0.784523) < 1e-6
check("N(0) = F(0) = (3c_R - 1)/2; zero exactly at 2M/R = 8/9; p(0) -> oo as c_R -> 1/3+", ok_c and ok_b)
check("2M/R = 4/15: N(0) = (3 sqrt(11/15) - 1)/2", ok_v, f"N(0) = {sp.N(N0v, 15)}")

# ------------------------------------------------------------------------------------------------- P5 optical curvature
print("P5  [M] the optical geometry: constant curvature A^2 - B^2; Buchdahl as its sign")
u = A - B * sp.cos(chi)
gopt = g3u / u ** 2
_, _, Ric_o, Rs_o, _, _ = curvature(gopt, [chi, th, ph])
ok_ric = sp.simplify(Ric_o - 2 * (A ** 2 - B ** 2) * gopt) == sp.zeros(3)
# pointwise formula on the unit sphere: Hess u = phi g0 with phi = -(u - A); |grad u|^2 = B^2 sin^2 chi
phi_s = -(u - A)
grad2 = (sp.diff(u, chi)) ** 2
ok_form = z0(u ** 2 * 1 + 2 * u * phi_s - grad2 - (A ** 2 - B ** 2))
# flat-space controls: K = 2 u phi - |grad u|^2 with u = (1 +- |x|^2)/2, phi = +-1, |grad u|^2 = |x|^2
x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
X = [x1, x2, x3]
okfl = True
for sgn, Kexp in ((1, 1), (-1, -1)):
    uf = (1 + sgn * (x1 ** 2 + x2 ** 2 + x3 ** 2)) / 2
    _, _, Ricf, _, _, _ = curvature(sp.eye(3) / uf ** 2, X)
    okfl &= sp.simplify(Ricf - 2 * Kexp * sp.eye(3) / uf ** 2) == sp.zeros(3)
    okfl &= sp.simplify(2 * uf * sgn - sum(sp.diff(uf, v) ** 2 for v in X) - Kexp) == 0
# the star: h / N^2 = A_c^2 g3u / N^2, N = A - B cos chi with A = 3c_R/2, B = 1/2
Kstar = sp.simplify(((sp.Rational(3, 2) * cR) ** 2 - sp.Rational(1, 4)) / Ac ** 2)
ok_K = sp.simplify(Kstar * Ac ** 2 - (9 * cR ** 2 - 1) / 4) == 0
ok_sign = sp.solve(sp.Eq(9 * (1 - q) - 1, 0), q) == [sp.Rational(8, 9)]
# K < 0 (c_R < 1/3): zero of N at cos chi = 3 c_R > c_R, i.e. chi_0 < chi_R
cz = sp.solve(sp.Eq(Nint, 0), sp.cos(chi))
ok_zero = cz == [3 * cR]
check("Ric(g0/u^2) = 2(A^2 - B^2) g for u = A - B cos chi (symbolic A, B)", ok_ric)
check("K = u^2 K0 + 2u phi - |grad u|^2 on S^3; flat controls give the unit sphere and hyperbolic space", ok_form and okfl)
check("star: K A_c^2 = (9 c_R^2 - 1)/4; K > 0 iff 2M/R < 8/9; K < 0 puts N = 0 at cos chi = 3 c_R inside the cap",
      ok_K and ok_sign and ok_zero)

# ------------------------------------------------------------------------------------------------- P6 Weyl
print("P6  [OS] conformal flatness for every (A, B)")
g4w = sp.diag(-u ** 2, Ac ** 2, Ac ** 2 * sp.sin(chi) ** 2, Ac ** 2 * sp.sin(chi) ** 2 * sp.sin(th) ** 2)
X4 = [t, chi, th, ph]
_, Rm, Ric, Rs, _, gi = curvature(g4w, X4)
okW = True
for a in range(4):
    for b in range(4):
        for c in range(4):
            for d in range(4):
                Rl = sum(g4w[a, e] * Rm[(e, b, c, d)] for e in range(4))
                C = (Rl - (g4w[a, c] * Ric[b, d] - g4w[a, d] * Ric[b, c] - g4w[b, c] * Ric[a, d] + g4w[b, d] * Ric[a, c]) / 2
                     + Rs * (g4w[a, c] * g4w[b, d] - g4w[a, d] * g4w[b, c]) / 6)
                if not z0(C):
                    okW = False
check("C_abcd = 0 identically", okW)

# ------------------------------------------------------------------------------------------------- P7 Newton
print("P7  [Newtonian] the uniform star: inner mass plus outer shells")
eps, x = sp.symbols("epsilon x", positive=True)   # eps = M/R, x = r/R, R = 1
cosc = sp.sqrt(1 - 2 * eps * x ** 2)
cRe = sp.sqrt(1 - 2 * eps)
Ne = (3 * cRe - cosc) / 2
lnN1 = sp.series(sp.log(Ne), eps, 0, 2).removeO()
Phi_in = -eps * x ** 2
Phi_out = -sp.Rational(3, 2) * eps * (1 - x ** 2)
ok_N = sp.simplify(lnN1 - (-eps * (3 - x ** 2) / 2)) == 0 and sp.simplify(Phi_in + Phi_out + eps * (3 - x ** 2) / 2) == 0
tilt1 = sp.series(sp.log(cosc), eps, 0, 2).removeO()
F1 = sp.series(sp.log(Ne / cosc), eps, 0, 2).removeO()
ok_split = sp.simplify(tilt1 - Phi_in) == 0 and sp.simplify(F1 - Phi_out) == 0
ok_force = sp.simplify(-sp.diff(Phi_in, x) - 2 * eps * x) == 0 and Phi_in.subs(x, 0) == 0
check("ln N = -eps(3 - x^2)/2 + O(eps^2) = Newton; ln cos(alpha) -> Phi_in, ln F -> Phi_out at first order", ok_N and ok_split)
check("the tilt alone: central potential 0, force +2 eps x (outward, twice Newton's)", ok_force)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_601: FAILURES:", FAILURES)
    sys.exit(1)
print("test_601: ALL PASS")
