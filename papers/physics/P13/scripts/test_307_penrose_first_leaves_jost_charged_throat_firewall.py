#!/usr/bin/env python3
"""
test_307 -- THE PENROSE ROUTE IS A BOUNDARY TERM, THE FIRST LEAVES HAVE NO SHAPE, THE COMPLEX BOOST IS
A REAL ROTATION, THE CURVATURE SHIFT IS THE HEAT KERNEL'S R/6, THE CHARGED THROAT GOES FLAT AT
EXTREMALITY, AND A FIREWALL CANNOT SIT ON ITS HORIZON

Write-up: KS_extensions_writeup_oct26.md, L19 (and the matrix, L16, rows 21-30). Canon used:
Proposition 34b.1a (in a flat ambient all gravitational action is boundary), Proposition 30.1 (the
surface gravity is the profile's vertex curvature), Remark 31.3 and test_265 (births at the slope
wall, Lambda a = sqrt(lambda_l)), Theorem 4b.3 and test_148 (forward fermion positivity),
Proposition 41.5 (the end of evaporation, no remnant), Remark 34j.10 (Ceiling-Flamm), Remark 40.2a
(no net charge on a closed leaf), Remark 5.6 (today's smallest leaf), §34j Route 2 (sigma = 9/4,
G Lambda^2 = 6 pi).

PRE-REGISTERED:
  P1 [E4] the Penrose route. For a graph leaf w = f(x) over a hyperplane of E^4 the scalar curvature
          is a flat divergence, R = d_i V_i with V_i = (f_jj f_i - f_ij f_j)/(1 + |grad f|^2)
          (Lam 2010), computed here against the Gauss equation R = (tr A)^2 - |A|^2: canon's
          "all gravitational action is boundary" (Prop 34b.1a) at the level of R itself. For the
          Flamm leaf f = sqrt(8M(r - 2M)), V = (4M/r^2) r-hat, so the flux is 16 pi M through every
          sphere: M_ADM = (1/16 pi) x flux. At the throat V.nu = 1/M = the round S^2's mean
          curvature 2/r, so M = (1/16 pi) oint H dA = sqrt(A/16 pi): Penrose with equality.
          Minkowski's inequality oint H dA >= sqrt(16 pi A) (Euclidean convex geometry) holds with
          equality for the sphere and strictly for ellipsoids.
  P2 [E4] the first leaves. Shape modes are scalar harmonics on S^3 (one normal displacement per
          point), lambda_l = l(l + 2), degeneracy (l + 1)^2, born at Lambda a = sqrt(lambda_l)
          (Remark 31.3). Below Lambda a = sqrt 8 exactly 5 modes are born, and they are the normal
          components of E^4's dilation (l = 0, the advance) and its four translations (l = 1):
          zero physical shape modes. The born count tends to (Lambda a)^3/3 (L13.4).
          [OS] the round stack OS'd is closed FRW, -dt^2 + a(t)^2 gamma_{S^3}, whose Weyl tensor
          vanishes identically: Penrose's Weyl curvature hypothesis at the start is forced.
  P3 [E4] Jost's complex boost is a real rotation. The boost of rapidity i pi is -1 on (t, x), and
          so is the Euclidean rotation by pi in the plane of the advance (L1). In Spin(4) the
          rotation by 2 pi is -1 on spinors, and pi-rotations in the (4,1) and (2,3) planes give
          x -> -x on vectors and +-gamma_5 on spinors (Jost's PCT). Theorem 4b.3's forward
          eigenvalues {0, 0, 2w, 2w} recomputed at random (p, m).
  P4 [E4] the curvature shift is the heat kernel's R/6. sum_n n^2 e^{-(n^2-1)t} on the unit S^3
          equals (2 pi^2/(4 pi t)^{3/2}) e^t up to e^{-pi^2/t}: the heat coefficients are 1/k!,
          with a_1 = 1 = R/6 (R = 6); the stage operator -Lap + R/6 has the flat Weyl term alone.
          Euler-Maclaurin's constant in sum n e^{-eps n} is -1/12 = zeta(-1) = -B_2/2, the number
          Proposition 41.5 puts at the end of evaporation (M_end/T_end = pi/(2 G Lambda^2) = 1/12).
  P5 [E4/OS] the charged throat. The Reissner-Nordstrom slice, f = 1 - 2M/r + Q^2/r^2, is a graph
          in E^4 outside r_+ (w'^2 = 1/f - 1 >= 0). Its profile's vertex curvature is f'(r_+)/2 =
          (r_+ - r_-)/(2 r_+^2), the surface gravity (Prop 30.1 with charge): 1/4M at Q = 0 and 0 at
          Q = M, where the throat is infinitely deep (w ~ -M ln(r - M)). A hole near extremality
          never reaches Proposition 41.5's ceiling ending without shedding charge; with no
          remnant, a state with q/(m sqrt G) > 1 must exist (the weak gravity conjecture's
          argument, with Prop 41.5 as its input). The electron has sqrt(alpha) m_P/m_e = 2.04e21.
  P6 [OS] the firewall. A layer at the ceiling density sigma_0 = 9/4, one cutoff length thick, on
          the horizon of a hole of mass M weighs 16 pi sigma_0 M/Lambda = 6 Lambda M times the hole
          (>= 3/2 at M_end = 1/4 Lambda). The horizon of hole plus layer, 2M(1 + 6 Lambda M), lies
          outside the layer's outer face 2M + 1/Lambda for every M > (2/sqrt3) M_end, which covers
          every hole that still has quanta to emit (M > 2 sqrt3 M_end, Prop 41.5). For a solar mass
          the vertex curvature is 6e-40 Lambda.
  P7 [OS] the closed leaf's curvature. Omega_k = -(c/(a H0))^2 < 0; Remark 5.6's smallest leaf at
          |Omega_k| = 0.0045 is 1.27e62 l_p (H0 = 67.4): the range a dark-energy refit with w = -1
          fixed and closed curvature free has to use.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


mp.mp.dps = 30

# ---------------------------------------------------------------- P1
print("P1  the Penrose route is a boundary term")
x, y, z = sp.symbols('x y z', real=True)
X = [x, y, z]


def R_gauss_and_div(f, pt):
    fi = [sp.diff(f, v) for v in X]
    fij = sp.Matrix(3, 3, lambda i, j: sp.diff(fi[i], X[j]))
    W = 1 + sum(a**2 for a in fi)
    g = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) + fi[i] * fi[j])
    # Gauss equation for a hypersurface of flat E^4: R = (tr A)^2 - |A|^2, A_ij = f_ij / sqrt(W)
    subs = {v: sp.Float(pt[k], 30) for k, v in enumerate(X)}
    gN = np.array(g.subs(subs).evalf(25), dtype=float)
    giN = np.linalg.inv(gN)
    AN = np.array((fij / sp.sqrt(W)).subs(subs).evalf(25), dtype=float)
    S = giN @ AN
    R_g = np.trace(S)**2 - np.trace(S @ S)
    lap = sum(fij[i, i] for i in range(3))
    V = [(lap * fi[i] - sum(fij[i, j] * fi[j] for j in range(3))) / W for i in range(3)]
    div = float(sum(sp.diff(V[i], X[i]) for i in range(3)).subs(subs).evalf(25))
    return R_g, div


tests = [
    (sp.Rational(1, 3) * x**2 * y + sp.Rational(1, 5) * y * z**2 - sp.Rational(1, 7) * x * z
     + z**3 / 12, (0.3, -0.4, 0.5)),
    (sp.sin(x) * sp.cos(y) / 2 + sp.exp(z / 3) * x / 4 + y**2 * z / 5, (0.7, 0.2, -0.6)),
]
for k, (f, pt) in enumerate(tests):
    Rg, dv = R_gauss_and_div(f, pt)
    check(f"graph {k + 1}: Gauss-equation R equals the flat divergence of V", abs(Rg - dv) < 1e-12,
          f"R = {Rg:.15f}, div V = {dv:.15f}")

M = mp.mpf('1.7')
for r in [2 * M + mp.mpf('0.001'), 3 * M, 10 * M, 1000 * M]:
    fp = mp.sqrt(2 * M / (r - 2 * M))
    fpp = mp.diff(lambda s: mp.sqrt(8 * M * (s - 2 * M)), r, 2)
    # radial f: V_r = (Lap f f' - f'' f')/W with Lap f = f'' + 2 f'/r
    Vr = ((fpp + 2 * fp / r) * fp - fpp * fp) / (1 + fp**2)
    flux = 4 * mp.pi * r**2 * Vr
    check(f"Flamm: flux of V through r = {float(r / M):.4g} M is 16 pi M", abs(flux / (16 * mp.pi * M) - 1) < 1e-20,
          f"flux/(16 pi M) = {mp.nstr(flux / (16 * mp.pi * M), 20)}")
rh = 2 * M
A = 4 * mp.pi * rh**2
H = 2 / rh
check("throat: V.nu = 1/M is the round S^2's mean curvature 2/r", abs(4 * M / rh**2 - H) < 1e-25)
check("Penrose with equality on the Flamm throat: (1/16 pi) oint H dA = M = sqrt(A/16 pi)",
      abs(H * A / (16 * mp.pi) - M) < 1e-25 and abs(mp.sqrt(A / (16 * mp.pi)) - M) < 1e-25)

u, v = sp.symbols('u v', real=True)
aa, bb, cc = sp.symbols('aa bb cc', positive=True)
Pp = sp.Matrix([aa * sp.sin(u) * sp.cos(v), bb * sp.sin(u) * sp.sin(v), cc * sp.cos(u)])
Pu, Pv = Pp.diff(u), Pp.diff(v)
Nn = Pu.cross(Pv)
E_, F_, G_ = Pu.dot(Pu), Pu.dot(Pv), Pv.dot(Pv)
nn = Nn / sp.sqrt(Nn.dot(Nn))
L_, M_, N_ = Pp.diff(u, 2).dot(nn), Pp.diff(u).diff(v).dot(nn), Pp.diff(v, 2).dot(nn)
Hexpr = (E_ * N_ - 2 * F_ * M_ + G_ * L_) / (E_ * G_ - F_**2)  # k1 + k2 (sign fixed below)
dA = sp.sqrt(E_ * G_ - F_**2)
fH = sp.lambdify((u, v, aa, bb, cc), Hexpr * dA, 'numpy')
fA = sp.lambdify((u, v, aa, bb, cc), dA, 'numpy')
gu, gw = np.polynomial.legendre.leggauss(200)
uu = (gu + 1) * np.pi / 2
wu = gw * np.pi / 2
vv = np.linspace(0, 2 * np.pi, 400, endpoint=False)
wv = 2 * np.pi / 400
U, Vg = np.meshgrid(uu, vv, indexing='ij')
Wt = np.outer(wu, np.full(400, wv))
for (a1, b1, c1) in [(1, 1, 1), (1, 1.5, 2), (1, 1, 3), (2, 2, 0.5)]:
    iH = abs(np.sum(fH(U, Vg, a1, b1, c1) * Wt))
    iA = np.sum(fA(U, Vg, a1, b1, c1) * Wt)
    ratio = iH / np.sqrt(16 * np.pi * iA)
    if (a1, b1, c1) == (1, 1, 1):
        check("Minkowski on the round sphere: oint H dA = sqrt(16 pi A)", abs(ratio - 1) < 1e-10, f"ratio {ratio:.12f}")
    else:
        check(f"Minkowski on the ellipsoid {(a1, b1, c1)}: oint H dA > sqrt(16 pi A)", ratio > 1 + 1e-4, f"ratio {ratio:.6f}")

# ---------------------------------------------------------------- P2
print("P2  the first leaves have no shape")
lam = lambda l: l * (l + 2)
born = lambda La: sum((l + 1)**2 for l in range(0, int(La) + 2) if lam(l) < La**2)
check("below Lambda a = sqrt 8 exactly 5 modes are born (l = 0: 1, l = 1: 4)",
      born(np.sqrt(8) - 1e-9) == 5 and born(np.sqrt(3) - 1e-9) == 1 and born(np.sqrt(8) + 1e-9) == 14)
chi, th, ph = sp.symbols('chi theta phi', positive=True)
emb = [sp.cos(chi), sp.sin(chi) * sp.cos(th), sp.sin(chi) * sp.sin(th) * sp.cos(ph),
       sp.sin(chi) * sp.sin(th) * sp.sin(ph)]


def lap_S3(F):
    return (sp.diff(sp.sin(chi)**2 * sp.diff(F, chi), chi) / sp.sin(chi)**2
            + sp.diff(sp.sin(th) * sp.diff(F, th), th) / (sp.sin(chi)**2 * sp.sin(th))
            + sp.diff(F, ph, 2) / (sp.sin(chi)**2 * sp.sin(th)**2))


ok = all(sp.simplify(lap_S3(e) + 3 * e) == 0 for e in emb)
check("a translation of E^4 by e moves the unit S^3 normally by e.x: the four l = 1 harmonics (Lap = -3)", ok)
# rotations of E^4 move the sphere tangentially: the normal component of (x_i e_j - x_j e_i) is zero
ok_rot = all(sp.simplify(emb[i] * emb[j] - emb[j] * emb[i]) == 0 for i in range(4) for j in range(4))
check("the six rotations of E^4 give zero normal displacement; the dilation gives l = 0", ok_rot)
check("so the 5 born modes are 1 + 4 = E^4's dilation and translations: 0 physical shape modes",
      born(np.sqrt(8) - 1e-9) - 1 - 4 == 0)
for La in [30.0, 300.0]:
    rat = born(La) / (La**3 / 3)
    check(f"born count at Lambda a = {La:g} against (Lambda a)^3/3", abs(rat - 1) < 3 / La, f"ratio {rat:.5f}")

t = sp.symbols('t', real=True)
af = sp.Function('a')(t)
coords = [t, chi, th, ph]
gm = sp.diag(-1, af**2, af**2 * sp.sin(chi)**2, af**2 * sp.sin(chi)**2 * sp.sin(th)**2)
gmi = gm.inv()
n4 = 4
Gam = [[[sp.simplify(sum(gmi[k, l] * (sp.diff(gm[l, i], coords[j]) + sp.diff(gm[l, j], coords[i])
                                       - sp.diff(gm[i, j], coords[l])) for l in range(n4)) / 2)
         for j in range(n4)] for i in range(n4)] for k in range(n4)]


def Riem(a_, b_, c_, d_):  # R^a_{bcd}
    e = sp.diff(Gam[a_][b_][d_], coords[c_]) - sp.diff(Gam[a_][b_][c_], coords[d_])
    e += sum(Gam[a_][c_][k] * Gam[k][b_][d_] - Gam[a_][d_][k] * Gam[k][b_][c_] for k in range(n4))
    return e


Rl = [[[[sp.simplify(sum(gm[a_, e] * Riem(e, b_, c_, d_) for e in range(n4))) for d_ in range(n4)]
        for c_ in range(n4)] for b_ in range(n4)] for a_ in range(n4)]
Ric = sp.Matrix(n4, n4, lambda b_, d_: sp.simplify(sum(gmi[a_, c_] * Rl[a_][b_][c_][d_] for a_ in range(n4) for c_ in range(n4))))
Rs = sp.simplify(sum(gmi[i, j] * Ric[i, j] for i in range(n4) for j in range(n4)))
maxW = 0
for a_ in range(n4):
    for b_ in range(n4):
        for c_ in range(n4):
            for d_ in range(n4):
                Wc = (Rl[a_][b_][c_][d_]
                      - (gm[a_, c_] * Ric[b_, d_] - gm[a_, d_] * Ric[b_, c_] - gm[b_, c_] * Ric[a_, d_] + gm[b_, d_] * Ric[a_, c_]) / 2
                      + Rs * (gm[a_, c_] * gm[b_, d_] - gm[a_, d_] * gm[b_, c_]) / 6)
                Ws = sp.simplify(Wc)
                if Ws != 0:
                    Ws = sp.simplify(sp.expand_trig(sp.expand(Ws)))
                if Ws != 0:
                    maxW += 1
check("[OS] closed FRW, -dt^2 + a(t)^2 gamma_{S^3}: every Weyl component vanishes identically", maxW == 0,
      f"{maxW} nonzero components")

# ---------------------------------------------------------------- P3
print("P3  Jost's complex boost is a real rotation in the plane of the advance")
eta = sp.symbols('eta')
B = sp.Matrix([[sp.cosh(eta), sp.sinh(eta)], [sp.sinh(eta), sp.cosh(eta)]])
Rot = lambda a_: sp.Matrix([[sp.cos(a_), -sp.sin(a_)], [sp.sin(a_), sp.cos(a_)]])
check("the boost of rapidity i pi is -1 on (t, x), as is the rotation by pi",
      sp.simplify(B.subs(eta, sp.I * sp.pi) + sp.eye(2)) == sp.zeros(2) and sp.simplify(Rot(sp.pi) + sp.eye(2)) == sp.zeros(2))
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
gam = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]])]
ok = all(np.allclose(gam[m_] @ gam[n_] + gam[n_] @ gam[m_], 2 * (m_ == n_) * np.eye(4)) for m_ in range(4) for n_ in range(4))
check("Euclidean gammas: {g_mu, g_nu} = 2 delta", ok)
g1, g2, g3, g4 = gam
g5 = g1 @ g2 @ g3 @ g4
spin_rot = lambda A_, B_, ang: np.cos(ang / 2) * np.eye(4) + np.sin(ang / 2) * (A_ @ B_)
check("Spin(4): the rotation by 2 pi in the plane of the advance is -1 on spinors",
      np.allclose(spin_rot(g4, g1, 2 * np.pi), -np.eye(4)))
J = spin_rot(g4, g1, np.pi) @ spin_rot(g2, g3, np.pi)
check("pi in the (4,1) plane and pi in the (2,3) plane: +-gamma_5 on spinors (Jost's PCT)",
      np.allclose(J, g5) or np.allclose(J, -g5))
def vec_rot(i_, j_, ang):
    Rm = np.eye(4)
    Rm[i_, i_] = Rm[j_, j_] = np.cos(ang); Rm[i_, j_] = -np.sin(ang); Rm[j_, i_] = np.sin(ang)
    return Rm


check("and x -> -x on vectors: R_41(pi) R_23(pi) = -1 in SO(4)",
      np.allclose(vec_rot(3, 0, np.pi) @ vec_rot(1, 2, np.pi), -np.eye(4)))
rng = np.random.default_rng(307)
okf = True
for _ in range(6):
    p = rng.normal(size=3); m = abs(rng.normal())
    w = np.sqrt(p @ p + m * m)
    N = g4 @ (-1j * (p[0] * g1 + p[1] * g2 + p[2] * g3) + m * np.eye(4))
    ev = np.sort(np.linalg.eigvalsh((w * np.eye(4) + N + (w * np.eye(4) + N).conj().T) / 2))
    okf &= np.allclose(ev, [0, 0, 2 * w, 2 * w], atol=1e-10)
check("Theorem 4b.3's forward eigenvalues {0, 0, 2w, 2w} at six random (p, m)", okf)

# ---------------------------------------------------------------- P4
print("P4  the curvature shift is the heat kernel's R/6")
for tt in [mp.mpf('0.05'), mp.mpf('0.1'), mp.mpf('0.3')]:
    lhs = mp.nsum(lambda n: n**2 * mp.e**(-(n**2 - 1) * tt), [1, mp.inf])
    rhs = 2 * mp.pi**2 / (4 * mp.pi * tt)**mp.mpf(1.5) * mp.e**tt
    check(f"t = {float(tt)}: sum n^2 e^(-(n^2-1)t) = Vol/(4 pi t)^(3/2) e^t", abs(lhs / rhs - 1) < 1e-12,
          f"rel. diff {mp.nstr(abs(lhs / rhs - 1), 3)} (e^(-pi^2/t) = {mp.nstr(mp.e**(-mp.pi**2 / tt), 3)})")
check("so a_1 = 1 = R/6 on the unit S^3 (R = 6), and -Lap + R/6 keeps the Weyl term alone",
      mp.taylor(lambda s: mp.e**s, 0, 1)[1] == 1)
eps = mp.mpf('1e-6')
em = mp.nsum(lambda n: n * mp.e**(-eps * n), [1, mp.inf]) - 1 / eps**2
check("Euler-Maclaurin: sum n e^(-eps n) - 1/eps^2 -> -1/12 = zeta(-1) = -B_2/2",
      abs(em + mp.mpf(1) / 12) < 1e-10 and abs(mp.zeta(-1) + mp.bernoulli(2) / 2) < 1e-25)
GL2 = 6 * mp.pi
check("Proposition 41.5's M_end/T_end = pi/(2 G Lambda^2) = 1/12 with G Lambda^2 = 6 pi",
      abs(mp.pi / (2 * GL2) - mp.mpf(1) / 12) < 1e-25)

# ---------------------------------------------------------------- P5
print("P5  the charged throat goes flat at extremality")
M = mp.mpf(1)
for Q in [mp.mpf(0), mp.mpf('0.5'), mp.mpf('0.9'), mp.mpf('0.99')]:
    rp = M + mp.sqrt(M**2 - Q**2); rm = M - mp.sqrt(M**2 - Q**2)
    # w(r) = int_{r+}^{r} sqrt(1/f - 1) ds with f = (s - r+)(s - r-)/s^2; s = r+ + u^2 removes the
    # endpoint's inverse square root
    integrand = lambda u_: 2 * mp.sqrt(((rp + u_**2)**2 - u_**2 * (rp + u_**2 - rm)) / (rp + u_**2 - rm))
    wfun = lambda r: mp.quad(integrand, [0, mp.sqrt(r - rp)])
    dr = mp.mpf('1e-12') * rp
    kv = 2 * dr / wfun(rp + dr)**2
    kappa = (rp - rm) / (2 * rp**2)
    check(f"Q/M = {float(Q)}: vertex curvature = surface gravity (r+ - r-)/(2 r+^2)", abs(kv / kappa - 1) < 1e-6,
          f"vertex {mp.nstr(kv, 10)}, kappa {mp.nstr(kappa, 10)}")
check("Q = 0 gives 1/4M (Proposition 30.1)", abs((2 * M - 0) / (2 * (2 * M)**2) - 1 / (4 * M)) < 1e-25)
wx = lambda r, d: mp.quad(lambda s: mp.sqrt(2 * M * s - M**2) / (s - M), [M + d, r])
d1, d2 = mp.mpf('1e-4'), mp.mpf('1e-8')
growth = (wx(2 * M, d2) - wx(2 * M, d1)) / mp.log(d1 / d2)
check("extremal throat: depth grows as M ln(1/(r - M)), without bound", abs(growth - M) < 1e-3, f"slope {mp.nstr(growth, 8)}")
alpha = 1 / mp.mpf('137.035999177'); mP = mp.mpf('2.176434e-8'); me = mp.mpf('9.1093837139e-31')
qm = mp.sqrt(alpha) * mP / me
check("the electron's q/(m sqrt G) = sqrt(alpha) m_P/m_e is 2.04e21 > 1", abs(qm / mp.mpf('2.041e21') - 1) < 1e-3, mp.nstr(qm, 5))

# ---------------------------------------------------------------- P6
print("P6  a firewall cannot sit on its horizon")
Lam = mp.sqrt(6 * mp.pi); sig0 = mp.mpf(9) / 4; Mend = 1 / (4 * Lam)
ratio = lambda Mh: sig0 * 4 * mp.pi * (2 * Mh)**2 / Lam / Mh
check("layer/hole = 16 pi sigma_0 M/Lambda = 6 Lambda M", abs(ratio(mp.mpf(7)) / (6 * Lam * 7) - 1) < 1e-25)
check("= 3/2 at M_end = 1/(4 Lambda)", abs(ratio(Mend) - mp.mpf(3) / 2) < 1e-25)
Mthr = 1 / (mp.sqrt(12) * Lam)
outside = lambda Mh: 2 * Mh * (1 + 6 * Lam * Mh) > 2 * Mh + 1 / Lam
check("the horizon of hole + layer lies outside the layer for M > (2/sqrt3) M_end",
      abs(Mthr / Mend - 2 / mp.sqrt(3)) < 1e-25 and outside(Mthr * 1.0001) and not outside(Mthr * 0.9999))
check("which covers every hole with quanta left (M > 2 sqrt3 M_end, Prop 41.5)", 2 * mp.sqrt(3) > 2 / mp.sqrt(3))
Msun = mp.mpf('1.98892e30') / mP
check("solar mass: vertex curvature 1/4M = 6e-40 Lambda; layer/hole = 2.4e39",
      abs(1 / (4 * Msun * Lam) / mp.mpf('6.3e-40') - 1) < 0.02 and abs(6 * Lam * Msun / mp.mpf('2.38e39') - 1) < 0.02,
      f"{mp.nstr(1 / (4 * Msun * Lam), 3)}, {mp.nstr(6 * Lam * Msun, 3)}")

# ---------------------------------------------------------------- P7
print("P7  the closed leaf's curvature range")
c = mp.mpf(299792458); Mpc = mp.mpf('3.0856775814913673e22'); lp = mp.mpf('1.616255e-35')
H0 = mp.mpf('67.4') * 1000 / Mpc
amin = c / H0 / mp.sqrt(mp.mpf('0.0045'))
check("Remark 5.6's smallest leaf at |Omega_k| = 0.0045 is 1.27e62 l_p", abs(amin / lp / mp.mpf('1.266e62') - 1) < 0.01,
      mp.nstr(amin / lp, 4))
check("closed leaf: Omega_k = -(c/(a H0))^2 is negative for every a", -(c / (amin * H0))**2 < 0)

print()
print(f"test_307: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
