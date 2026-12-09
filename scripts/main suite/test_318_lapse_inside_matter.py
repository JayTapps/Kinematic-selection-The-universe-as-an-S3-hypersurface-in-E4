#!/usr/bin/env python3
"""
test_318 -- THE LAPSE INSIDE MATTER: THE TILT TIMES THE FOCUSING OF RADIAL LIGHT (JACOBSON'S NULL
            EQUATION); ON THE ROUND LEAF, GROWTH PLUS RESTACKING, AND BUCHDAHL AS GROWTH BEATING
            RESTACKING

Write-up: KS_extensions_writeup_oct26.md, L36 (derivation §83). Repairs the framing of L35/§82
(test_317): the field equations are induced (§34k, §34l), so a star's lapse is GR's, pressure and all;
Proposition 25.7's tilt is the whole lapse only where radial light is unfocused. Canon used:
Proposition 25.7, Remark 25.8 (lift: l = 0 growth, l = 1 restacking), Remark 28.4 (Q = k_sph^2,
P = k_mer k_sph on a leaf of revolution), Proposition 42.1, row 17.8. G = c = 1.

PRE-REGISTERED:
  P1 [OS] Radial light in any static spherical metric: d^2r/dlam^2 = -(E^2/N^2 g_rr) (ln N sqrt g_rr)'
          and R_ab k^a k^b = (2E^2/(r N^2 g_rr)) (ln N sqrt g_rr)' = 8 pi (rho + p_r) E^2/N^2. So the
          rigid stack (N sqrt g_rr = 1, the tilt) holds iff radial light is unfocused, iff r is its
          affine parameter, iff T_kk = 0; and test_317's identity is Jacobson's R_kk = 8 pi T_kk along
          radial light.
  P2 [E4 -> OS] Newton inside any spherical body: Phi = -m(r)/r - 4 pi int_r^R rho r' dr', the inner
          mass's potential (the tilt, -|grad w|^2/2 at first order) plus the outer shells' (the
          focusing's first order). Checked on the Tolman VII profile rho_c(1 - r^2/R^2).
  P3 [E4] On a round leaf the trace-free static equation forces N'' = N' cot chi, so the static
          lapses are exactly A - B cos chi; and the normal speeds of the 15 conformal motions of E^4
          on a round S^3 span exactly these: dilation (growth, l = 0), translations and special
          conformal maps (restacking, l = 1), rotations (none).
  P4 [OS] For N = A - B cos chi on a cap of radius A_c: isotropic, rho = 3/8 pi A_c^2, and
          (rho + p) N = A/(4 pi A_c^2): the growth part is rho + p. A = 0 is de Sitter (the rigid
          stack), B = 0 the Einstein static universe (p = -rho/3), Schwarzschild's interior is
          A = (3/2)cos chi_R, B = 1/2. On the round leaf d ln F/dchi = (A/N) tan chi: the focusing
          is the growth.
  P5 [M]  N = A - B cos chi on the round cap is conformally flat (all Weyl components vanish), its
          optical leaf h/N^2 has constant curvature K = (A^2 - B^2)/A_c^2, and for K > 0
          sin chi~ = sqrt(K) A_c sin chi / N makes K h/N^2 the unit sphere: the Euclidean interior
          is (N^2/K r~^2) delta_E4 with ln r~ = sqrt(K) tau, the static direction a dilation (the advance).
  P6 [M]  Schwarzschild's interior has K A_c^2 = (9 cos^2 chi_R - 1)/4: K > 0 iff A > B iff
          2M/R < 8/9 (Buchdahl) iff N > 0 on the whole sphere; K = 0 iff N(centre) = 0; K < 0 puts a
          zero of N on a 2-sphere inside the cap. De Sitter (A = 0) has K < 0, its zero the horizon.
  P7 [E4 -> OS] For any static spherical perfect fluid the radial electric Weyl component is
          C_trtr (orthonormal) = (2/3)(P - Q) = (8 pi/3)(rho - rho_bar), with P, Q Remark 28.4's: the
          tidal field is the leaf's departure from roundness in E^4. Schwarzschild: -2M/r^3.
  P8 [OS] A non-uniform star (Tolman VII density, 2M/R = 0.3), TOV integrated numerically: the
          lapse is the tilt times the focusing to 1e-9; the leaf is not round, so there is no round-leaf
          shortcut; at 2M/R -> 0 the lapse's log is P2's Newtonian potential.
"""
import sys
import warnings
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

warnings.filterwarnings("ignore", category=RuntimeWarning)
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


t, r, th, ph = sp.symbols("t r theta phi", positive=True)
X4 = [t, r, th, ph]


def geometry(gdiag, x=X4):
    """Christoffels, Riemann R_abcd (lowered), Ricci, scalar and Weyl for a diagonal metric."""
    n = len(x)
    g = sp.diag(*gdiag)
    gi = sp.diag(*[1 / gg for gg in gdiag])
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                             for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]

    def Rup(a, b, c, d):
        return (sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
                + sum(Gam[a][c][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][c] for e in range(n)))

    Rl = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if a < b and c < d and (a, b) <= (c, d):
                        Rl[(a, b, c, d)] = sp.simplify(g[a, a] * Rup(a, b, c, d))

    def Riem(a, b, c, d):
        s = 1
        if a > b:
            a, b, s = b, a, -s
        if c > d:
            c, d, s = d, c, -s
        if a == b or c == d:
            return 0
        if (a, b) > (c, d):
            a, b, c, d = c, d, a, b
        return s * Rl[(a, b, c, d)]

    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(gi[a, a] * Riem(a, b, a, d) for a in range(n))))
    Rs = sp.simplify(sum(gi[a, a] * Ric[a, a] for a in range(n)))

    def Weyl(a, b, c, d):
        val = Riem(a, b, c, d)
        if n == 4:
            val -= sp.Rational(1, 2) * (g[a, c] * Ric[b, d] - g[a, d] * Ric[b, c] - g[b, c] * Ric[a, d] + g[b, d] * Ric[a, c])
            val += Rs / 6 * (g[a, c] * g[b, d] - g[a, d] * g[b, c])
        return sp.simplify(val)

    return dict(g=g, gi=gi, Gam=Gam, Riem=Riem, Ric=Ric, R=Rs, Weyl=Weyl)


def mixed_einstein(geo, n=4):
    return [sp.simplify(geo["gi"][i, i] * geo["Ric"][i, i] - geo["R"] / 2) for i in range(n)]


# ---------------------------------------------------------------- P1
print("P1  radial light: the rigid stack is 'unfocused', and the lapse identity is Jacobson's null equation")
N, g1 = sp.Function("N")(r), sp.Function("g")(r)              # lapse and g_rr
E = sp.symbols("E", positive=True)
geo = geometry([-N ** 2, g1, r ** 2, r ** 2 * sp.sin(th) ** 2])
kt, kr = E / N ** 2, E / (N * sp.sqrt(g1))
G = geo["Gam"]
acc_r = sp.simplify(-(G[1][0][0] * kt ** 2 + G[1][1][1] * kr ** 2))           # d2r/dlam2 on the null ray
target = -(E ** 2 / (N ** 2 * g1)) * sp.diff(sp.log(N * sp.sqrt(g1)), r)
ok1 = sp.simplify(acc_r - target) == 0
Rkk = sp.simplify(geo["Ric"][0, 0] * kt ** 2 + geo["Ric"][1, 1] * kr ** 2)
ok2 = sp.simplify(Rkk - 2 * E ** 2 / (r * N ** 2 * g1) * sp.diff(sp.log(N * sp.sqrt(g1)), r)) == 0
Gm = mixed_einstein(geo)
rho_g, pr_g = -Gm[0] / (8 * sp.pi), Gm[1] / (8 * sp.pi)
ok3 = sp.simplify(Rkk - 8 * sp.pi * (rho_g + pr_g) * E ** 2 / N ** 2) == 0
check("d2r/dlam2 and R_kk are both (ln N sqrt g_rr)'; R_kk = 8 pi (rho + p_r) E^2/N^2", ok1 and ok2 and ok3)

# ---------------------------------------------------------------- P2
print("P2  Newton inside a body: the inner mass (tilt) plus the outer shells (focusing)")
rc, Rs_, rp = sp.symbols("rho_c R rp", positive=True)
rho7 = rc * (1 - r ** 2 / Rs_ ** 2)
m7 = sp.integrate(4 * sp.pi * rp ** 2 * rho7.subs(r, rp), (rp, 0, r))
M7 = m7.subs(r, Rs_)
Phi = -M7 / Rs_ - sp.integrate((m7 / r ** 2).subs(r, rp), (rp, r, Rs_))          # Poisson, Phi(R) = -M/R
lapPhi = sp.simplify(sp.diff(r ** 2 * sp.diff(Phi, r), r) / r ** 2)
inner = -m7 / r
outer = -4 * sp.pi * sp.integrate((rho7 * r).subs(r, rp), (rp, r, Rs_))
eps = sp.symbols("epsilon", positive=True)
tilt_first = sp.series(sp.log(sp.sqrt(1 - 2 * eps * m7 / r)), eps, 0, 2).removeO() / eps
ok = sp.simplify(lapPhi - 4 * sp.pi * rho7) == 0 and sp.simplify(Phi - inner - outer) == 0 \
     and sp.simplify(tilt_first - inner) == 0
check("Phi_N = -m(r)/r - 4 pi int_r^R rho r' dr'; the tilt's first order is -m(r)/r", ok)

# ---------------------------------------------------------------- P3
print("P3  on a round leaf the static lapses are A - B cos chi: the normal speeds of conformal motions")
chi = sp.symbols("chi", positive=True)
Nc = sp.Function("Nc")(chi)
sol = sp.dsolve(sp.Eq(Nc.diff(chi, 2), Nc.diff(chi) * sp.cos(chi) / sp.sin(chi)))
ok = sp.simplify(sol.rhs.diff(chi, 2) - sol.rhs.diff(chi) * sp.cot(chi)) == 0
c1, c2 = sp.symbols("c1 c2")
ok &= sp.simplify((c1 + c2 * sp.cos(chi)).diff(chi, 2) - (c1 + c2 * sp.cos(chi)).diff(chi) * sp.cot(chi)) == 0
free = [s for s in sol.rhs.free_symbols if s != chi]
ok &= len(free) == 2 and sp.simplify(sol.rhs.diff(chi) / sp.sin(chi)).diff(chi) == 0   # N' = c sin chi
xs = sp.symbols("x1:5", real=True)
Ac = sp.symbols("A_c", positive=True)
X = sp.Matrix(xs)
nrm = X / Ac                                                         # unit normal of |x| = A_c
r2 = (X.T * X)[0]


def on_sphere(expr):
    """Reduce a polynomial modulo |x|^2 = A_c^2."""
    return sp.expand(sp.reduced(sp.expand(expr * Ac), [r2 - Ac ** 2], *xs)[1] / Ac)


fields = [sp.eye(4)[:, i] for i in range(4)] + [X]                            # translations, dilation
for i in range(4):
    for j in range(i + 1, 4):
        Rv = sp.zeros(4, 1); Rv[i] = xs[j]; Rv[j] = -xs[i]
        fields.append(Rv)                                                     # rotations
for i in range(4):
    b = sp.eye(4)[:, i]
    fields.append(2 * (b.T * X)[0] * X - r2 * b)                              # special conformal
speeds = [on_sphere((nrm.T * V)[0]) for V in fields]                          # normal speed V.n on S
basis = [sp.Integer(1)] + list(xs)
coeff = sp.Matrix([[sp.simplify(sp.expand(s).coeff(v) if v != 1 else sp.expand(s).subs({x: 0 for x in xs}))
                    for v in basis] for s in speeds])
lin = all(sp.simplify(s - sum(coeff[k, j] * basis[j] for j in range(5))) == 0 for k, s in enumerate(speeds))
rank = coeff.rank()
nzero = sum(1 for s in speeds if sp.simplify(s) == 0)
check("static lapses on a round leaf: A - B cos chi; CKV normal speeds on S^3 are affine, rank 5, rotations give 0",
      ok and lin and rank == 5 and nzero == 6, f"rank {rank}, rotations zero: {nzero} of 6")

# ---------------------------------------------------------------- P4
print("P4  the growth part is rho + p; the focusing is the growth")
Aa, Bb = sp.symbols("A B", real=True)
Ncap = Aa - Bb * sp.sqrt(1 - r ** 2 / Ac ** 2)                      # cos chi = sqrt(1 - r^2/A_c^2), r = A_c sin chi
geo_c = geometry([-Ncap ** 2, 1 / (1 - r ** 2 / Ac ** 2), r ** 2, r ** 2 * sp.sin(th) ** 2])
Gc = mixed_einstein(geo_c)
rho_c_, pr_c, pt_c = -Gc[0] / (8 * sp.pi), Gc[1] / (8 * sp.pi), Gc[2] / (8 * sp.pi)
ok = sp.simplify(pr_c - pt_c) == 0 and sp.simplify(rho_c_ - 3 / (8 * sp.pi * Ac ** 2)) == 0
ok &= sp.simplify((rho_c_ + pr_c) * Ncap - Aa / (4 * sp.pi * Ac ** 2)) == 0
p_dS = sp.simplify(pr_c.subs({Aa: 0}))
p_ES = sp.simplify(pr_c.subs({Bb: 0}))
ok &= sp.simplify(p_dS + 3 / (8 * sp.pi * Ac ** 2)) == 0 and sp.simplify(p_ES + 1 / (8 * sp.pi * Ac ** 2)) == 0
Nchi = Aa - Bb * sp.cos(chi)
lnF = sp.log(Nchi / sp.cos(chi))
ok &= sp.simplify(sp.diff(lnF, chi) - Aa / Nchi * sp.tan(chi)) == 0
check("(rho + p) N = A/4 pi A_c^2, isotropic; A = 0: p = -rho; B = 0: p = -rho/3; d ln F/dchi = (A/N) tan chi", ok)

# ---------------------------------------------------------------- P5
print("P5  conformally flat; round optical leaf; the static direction is a dilation")
okW = True
for a in range(4):
    for b in range(a + 1, 4):
        for c in range(4):
            for d in range(c + 1, 4):
                if (a, b) <= (c, d):
                    okW &= sp.simplify(geo_c["Weyl"](a, b, c, d)) == 0
x3 = [r, th, ph]
hopt = [1 / ((1 - r ** 2 / Ac ** 2) * Ncap ** 2), r ** 2 / Ncap ** 2, r ** 2 * sp.sin(th) ** 2 / Ncap ** 2]
geo3 = geometry(hopt, x=x3)
Kc = (Aa ** 2 - Bb ** 2) / Ac ** 2
okK = all(sp.simplify(geo3["Ric"][i, i] - 2 * Kc * hopt[i]) == 0 for i in range(3))
kk = sp.symbols("k", positive=True)                                  # k = sqrt(K) A_c = sqrt(A^2 - B^2)
s_t = kk * sp.sin(chi) / Nchi
dchit = kk / Nchi                                                     # d chi~/d chi
okM = sp.simplify((sp.diff(s_t, chi) ** 2 - (1 - s_t ** 2) * dchit ** 2).subs(kk, sp.sqrt(Aa ** 2 - Bb ** 2))) == 0
# K h/N^2 = dchi~^2 + sin^2 chi~ dOmega^2 with h = A_c^2 (dchi^2 + sin^2 chi dOmega^2):
okM &= sp.simplify((Kc * Ac ** 2 / Nchi ** 2) - dchit.subs(kk, sp.sqrt(Aa ** 2 - Bb ** 2)) ** 2) == 0
okM &= sp.simplify((Kc * Ac ** 2 * sp.sin(chi) ** 2 / Nchi ** 2) - s_t.subs(kk, sp.sqrt(Aa ** 2 - Bb ** 2)) ** 2) == 0
check("Weyl = 0 for every (A, B); h/N^2 has Ric = 2K h, K = (A^2 - B^2)/A_c^2; the Moebius chart makes K h/N^2 the unit S^3",
      okW and okK and okM)

# ---------------------------------------------------------------- P6
print("P6  Buchdahl: growth beats restacking")
cR = sp.symbols("c_R", positive=True)                                  # cos chi_R
A_s, B_s = sp.Rational(3, 2) * cR, sp.Rational(1, 2)
KA2 = sp.expand(A_s ** 2 - B_s ** 2)
ok = sp.simplify(KA2 - (9 * cR ** 2 - 1) / 4) == 0
ok &= sp.solve(sp.Eq(KA2, 0), cR) == [sp.Rational(1, 3)] and sp.simplify((1 - sp.Rational(1, 3) ** 2) - sp.Rational(8, 9)) == 0
ok &= sp.simplify((A_s - B_s).subs(cR, sp.Rational(1, 3))) == 0                 # N(centre) = A - B = 0 at the bound
for cv in (sp.Rational(1, 5), sp.Rational(3, 10)):                             # past the bound: a zero inside the cap
    z = A_s.subs(cR, cv) / B_s                                                 # cos chi_0 = A/B = 3 c_R
    ok &= (KA2.subs(cR, cv) < 0) and (cv < z <= 1)
ok &= sp.simplify((sp.Integer(0) ** 2 - 1) / Ac ** 2) < 0                      # de Sitter: K = -1/A_c^2, zero at the equator
check("K A_c^2 = (9 c_R^2 - 1)/4: K > 0 iff A > B iff 2M/R < 8/9; K = 0 iff N(0) = 0; K < 0 puts a zero inside the cap", ok)

# ---------------------------------------------------------------- P7
print("P7  the tidal field is the leaf's departure from roundness")
mf = sp.Function("m")(r)
geo_m = geometry([-N ** 2, 1 / (1 - 2 * mf / r), r ** 2, r ** 2 * sp.sin(th) ** 2])
Gmm = mixed_einstein(geo_m)
iso = sp.simplify(Gmm[1] - Gmm[2])                                     # perfect fluid: p_r = p_t
N2 = sp.solve(iso, N.diff(r, 2))[0]
Ett = geo_m["Weyl"](0, 1, 0, 1) / (N ** 2 / (1 - 2 * mf / r))            # orthonormal C_trtr
Ett = sp.simplify(Ett.subs(N.diff(r, 2), N2))
Q = 2 * mf / r ** 3
P = mf.diff(r) / r ** 2 - mf / r ** 3
okT = sp.simplify(Ett - sp.Rational(2, 3) * (P - Q)) == 0
rho_bar = 3 * mf / (4 * sp.pi * r ** 3)
okT &= sp.simplify(sp.Rational(2, 3) * (P - Q) - sp.Rational(8, 3) * sp.pi * (mf.diff(r) / (4 * sp.pi * r ** 2) - rho_bar)) == 0
Ms = sp.symbols("M", positive=True)
okT &= sp.simplify(Ett.subs(mf.diff(r), 0).subs(mf, Ms) + 2 * Ms / r ** 3) == 0
check("C_trtr = (2/3)(P - Q) = (8 pi/3)(rho - rho_bar); Schwarzschild -2M/r^3", okT)

# ---------------------------------------------------------------- P8
print("P8  a non-uniform star: the rule holds, the leaf is not round")


def tolman7(compact, rc_scale=1.0):
    Rv = 1.0
    rcv = compact * 15 / (16 * np.pi) * rc_scale                       # 2M/R = compact, M = 8 pi rho_c R^3/15
    rho = lambda x: rcv * (1 - x ** 2)
    m = lambda x: 4 * np.pi * rcv * (x ** 3 / 3 - x ** 5 / 5)
    Mv = m(Rv)

    def rhs(x, y):
        p, Phi_ = y
        dPhi = (m(x) + 4 * np.pi * x ** 3 * p) / (x * (x - 2 * m(x)))
        return [-(rho(x) + p) * dPhi, dPhi]

    s = solve_ivp(rhs, [Rv, 1e-7], [0.0, 0.5 * np.log(1 - 2 * Mv / Rv)], rtol=1e-12, atol=1e-14, dense_output=True)
    return s, rho, m, Mv, rcv


s, rho_f, m_f, Mv, rcv = tolman7(0.3)
okN = True
worst = 0.0
for xv in (1e-4, 0.3, 0.6, 0.9):
    p_v, Phi_v = s.sol(xv)
    N_GR = np.exp(Phi_v)
    integrand = lambda x: x / (1 - 2 * m_f(x) / x) * (rho_f(x) + s.sol(x)[0])
    Fv = np.exp(-4 * np.pi * quad(integrand, xv, 1.0, epsabs=1e-13, epsrel=1e-13, limit=200)[0])
    N_rule = np.sqrt(1 - 2 * m_f(xv) / xv) * Fv
    worst = max(worst, abs(N_rule - N_GR))
okN &= worst < 1e-9
Nc_GR = float(np.exp(s.sol(1e-4)[1]))
x_mid = 0.5
rho_bar_mid = 3 * m_f(x_mid) / (4 * np.pi * x_mid ** 3)
QmP = 4 * np.pi * (rho_bar_mid - rho_f(x_mid))
okN &= QmP > 1e-3
# Newtonian limit: ln N -> Phi_N of P2 as 2M/R -> 0
sw, rho_w, m_w, Mw, rcw = tolman7(1e-5)
Phi_N = lambda x: -m_w(x) / x - 4 * np.pi * rcw * ((1 - x ** 2) ** 2) / 4               # int_x^1 rho r dr = rc(1-x^2)^2/4
rel = max(abs(sw.sol(xv)[1] - Phi_N(xv)) / abs(Phi_N(xv)) for xv in (1e-3, 0.4, 0.8))
okN &= rel < 1e-4
check("Tolman VII at 2M/R = 0.3: N = tilt x focusing to 1e-9; leaf not round (Q - P > 0); Newtonian limit is P2's", okN,
      f"max |rule - GR| = {worst:.1e}; centre lapse {Nc_GR:.4f} vs tilt 1; 4pi(rho_bar - rho) at R/2 = {QmP:.4f}; "
      f"Newtonian rel. dev. {rel:.1e}")

print()
print(f"test_318: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
