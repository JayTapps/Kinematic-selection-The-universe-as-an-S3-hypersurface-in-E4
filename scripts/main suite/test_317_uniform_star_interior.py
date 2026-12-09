#!/usr/bin/env python3
"""
test_317 -- THE UNIFORM STAR: THE LEAF IS GR'S EXACTLY; THE RIGID-STACK LAPSE IS GR'S ONLY WHERE
            rho + p = 0

Write-up: KS_extensions_writeup_oct26.md, L35 (derivation §82). Canon used: Proposition 25.7 and
Remark 25.8 (the lapse as the advance-normal overlap of a static stack, Phi_N = -|grad w|^2/2),
§28 (the Flamm leaf), Proposition 42.1 (the closed-leaf Gauss law, Newton near each node),
Remark 34j.10 (Ceiling-Flamm), row 17.8 (vacuum energy rescales, rho + p deforms). G = c = 1.
Framing repaired the same day in L36/§83 (test_318): nothing in KS fails inside matter; the tilt is
the whole lapse where radial light is unfocused, and the field equations add the focusing by rho + p.

PRE-REGISTERED (P3 and P5 are expected to show the tilt rule failing inside ordinary matter):
  P1 [E4] The leaf of a uniform star of density rho, mass M, radius R: inside, the round S^3 cap of
          radius A = sqrt(3/8 pi rho) (Schwarzschild 1916), scalar curvature 6/A^2 = 16 pi rho; outside,
          the Flamm funnel; the slopes w'^2 match at R. At the ceiling rho = 9/4 the cap radius is 1/Lambda.
  P2 [OS] A rigid static stack (the leaf translated along the advance) has lapse = the advance-normal
          overlap (1 + w'^2)^(-1/2) = sqrt(1 - 2m(r)/r): Schwarzschild outside, and inside exactly de
          Sitter's static patch: the reconstructed Einstein tensor gives p = -rho, isotropic (w = -1).
  P3 [OS] For every static spherical metric, (ln N^2 g_rr)' = 8 pi r g_rr (rho + p_r): the lapse is the
          tilt lapse times exp(-4 pi int_r^R r' g_rr (rho + p) dr'), and leaves it exactly where
          rho + p != 0.
  P4 [OS] Schwarzschild's interior with TOV pressure satisfies Einstein's equations; its lapse on the
          cap is N = (3 cos chi_R - cos chi)/2, not the tilt lapse cos chi; P3's factor turns one into
          the other; N(0) > 0 iff cos chi_R > 1/3 (Buchdahl, 2M/R < 8/9).
  P5 [E4 -> OS] Newtonian order. The dent law's potential (local Poisson, -lap zeta = 4 pi rho) gives
          1 - zeta = GR's interior lapse to first order in M/R. The tilt's -|grad w|^2/2 = -m(r)/r gives
          a central potential of 0 instead of -3M/2R and an interior force twice Newton's and outward:
          de Sitter's repulsion, as P2 says.
  P6 [M]  No rigid motion of E^4 moves a round cap with a constant normal speed (V.nu = u.x/A); GR's
          interior lapse is the normal speed of a dilation (growth, l = 0) plus the translation -e4/2
          (restacking, l = 1).
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad

FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


r, th, t = sp.symbols("r theta t", positive=True)
M, R, rho, A = sp.symbols("M R rho A", positive=True)


def einstein_mixed(N, grr):
    """G^a_b for ds^2 = -N^2 dt^2 + grr dr^2 + r^2 dOmega^2 (diagonal): returns G^t_t, G^r_r, G^th_th."""
    x = [t, r, th, sp.Symbol("ph")]
    g = sp.diag(-N ** 2, grr, r ** 2, r ** 2 * sp.sin(th) ** 2)
    gi = g.inv()
    n = 4
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    def Ric(b, c):
        return sp.simplify(sum(sp.diff(Gam[a][b][c], x[a]) - sp.diff(Gam[a][b][a], x[c])
                               + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(n))
                               for a in range(n)))
    Rc = sp.diag(*[Ric(i, i) for i in range(n)])
    Rs = sp.simplify(sum(gi[i, i] * Rc[i, i] for i in range(n)))
    return [sp.simplify(gi[i, i] * Rc[i, i] - Rs / 2) for i in range(3)]


# ---------------------------------------------------------------- P1
print("P1  the uniform star's leaf: a round cap glued to the Flamm funnel")
chi = sp.symbols("chi", positive=True)
cap_metric_rr = sp.simplify((sp.diff(A * sp.sin(chi), chi)) ** 2)            # (dr/dchi)^2 with r = A sin chi
ok = sp.simplify(cap_metric_rr - A ** 2 * (1 - sp.sin(chi) ** 2)) == 0       # dr^2/(1 - r^2/A^2) = A^2 dchi^2
Arho = sp.sqrt(3 / (8 * sp.pi * rho))
ok &= sp.simplify(6 / Arho ** 2 - 16 * sp.pi * rho) == 0
m_in = sp.Rational(4, 3) * sp.pi * rho * r ** 3
w2_in = r ** 2 / (Arho ** 2 - r ** 2)
w2_from_m = (2 * m_in / r) / (1 - 2 * m_in / r)
ok &= sp.simplify(w2_in - w2_from_m) == 0                                   # cap slope = 2m/(r-2m) form
w2_out_at_R = (2 * M / R) / (1 - 2 * M / R)
ok &= sp.simplify(w2_from_m.subs(r, R).subs(rho, 3 * M / (4 * sp.pi * R ** 3)) - w2_out_at_R) == 0
ok &= sp.simplify(Arho.subs(rho, sp.Rational(9, 4)) - 1 / sp.sqrt(6 * sp.pi)) == 0
check("cap of radius sqrt(3/8 pi rho), R_scalar = 16 pi rho, slopes match at R; at rho = 9/4 the radius is 1/Lambda", ok)

# ---------------------------------------------------------------- P2
print("P2  the rigid static stack's lapse is the tilt lapse: Schwarzschild outside, de Sitter inside")
Ntilt_in = sp.sqrt(1 - r ** 2 / A ** 2)
G_in = einstein_mixed(Ntilt_in, 1 / (1 - r ** 2 / A ** 2))
rho_in = sp.simplify(-G_in[0] / (8 * sp.pi))
ok = sp.simplify(rho_in - 3 / (8 * sp.pi * A ** 2)) == 0 and \
     all(sp.simplify(G_in[k] / (8 * sp.pi) + rho_in) == 0 for k in (1, 2))
G_out = einstein_mixed(sp.sqrt(1 - 2 * M / r), 1 / (1 - 2 * M / r))
ok &= all(sp.simplify(Gk) == 0 for Gk in G_out)
check("tilt lapse inside a uniform cap: rho = 3/8 pi A^2 with p_r = p_t = -rho (de Sitter, w = -1); outside: vacuum", ok)

# ---------------------------------------------------------------- P3
print("P3  the lapse leaves the tilt exactly by rho + p")
Nf, mf = sp.Function("N")(r), sp.Function("m")(r)
grr = 1 / (1 - 2 * mf / r)
Gg = einstein_mixed(Nf, grr)
rho_g, pr_g = -Gg[0] / (8 * sp.pi), Gg[1] / (8 * sp.pi)
ident = sp.simplify(sp.diff(sp.log(Nf ** 2 * grr), r) - 8 * sp.pi * r * grr * (rho_g + pr_g))
check("(ln N^2 g_rr)' = 8 pi r g_rr (rho + p_r) for any static spherical metric", ident == 0)

# ---------------------------------------------------------------- P4
print("P4  Schwarzschild's interior: Einstein's equations, its lapse on the cap, Buchdahl")
NGR = sp.Rational(3, 2) * sp.sqrt(1 - 2 * M / R) - sp.sqrt(1 - 2 * M * r ** 2 / R ** 3) / 2
pGR = (3 * M / (4 * sp.pi * R ** 3)) * (sp.sqrt(1 - 2 * M * r ** 2 / R ** 3) - sp.sqrt(1 - 2 * M / R)) / \
      (3 * sp.sqrt(1 - 2 * M / R) - sp.sqrt(1 - 2 * M * r ** 2 / R ** 3))
Gs = einstein_mixed(NGR, 1 / (1 - 2 * M * r ** 2 / R ** 3))
vals = {M: sp.Rational(1, 5), R: sp.Rational(3, 2)}
okE = True
for rv in (sp.Rational(1, 3), sp.Rational(9, 10), sp.Rational(7, 5)):
    s = {**vals, r: rv}
    okE &= abs(float((-Gs[0] / (8 * sp.pi)).subs(s)) - float((3 * M / (4 * sp.pi * R ** 3)).subs(s))) < 1e-12
    okE &= abs(float((Gs[1] / (8 * sp.pi)).subs(s)) - float(pGR.subs(s))) < 1e-12
    okE &= abs(float((Gs[2] / (8 * sp.pi)).subs(s)) - float(pGR.subs(s))) < 1e-12
check("uniform rho with TOV pressure satisfies G = 8 pi T (isotropic p), at three radii", okE)
cR = sp.sqrt(1 - 2 * M / R); cchi = sp.sqrt(1 - 2 * M * r ** 2 / R ** 3)
ok = sp.simplify(NGR - (3 * cR - cchi) / 2) == 0
Mv, Rv = 0.2, 1.5
rhov = 3 * Mv / (4 * np.pi * Rv ** 3)
pv = sp.lambdify(r, pGR.subs(vals), "numpy")
g_rr = lambda x: 1 / (1 - 2 * Mv * x ** 2 / Rv ** 3)
Ntilt = lambda x: np.sqrt(1 - 2 * Mv * x ** 2 / Rv ** 3)
NG = sp.lambdify(r, NGR.subs(vals), "numpy")
for rv in (0.0, 0.5, 1.2):
    fac = np.exp(-4 * np.pi * quad(lambda x: x * g_rr(x) * (rhov + pv(x)), rv, Rv)[0])
    ok &= abs(Ntilt(rv) * fac - NG(rv)) < 1e-10
q = sp.symbols("q", positive=True)                                  # q = 2M/R
ok &= sp.solve(sp.Eq(3 * sp.sqrt(1 - q) - 1, 0), q) == [sp.Rational(8, 9)]
check("N_GR = (3 cos chi_R - cos chi)/2 = tilt lapse x exp(-4 pi int (rho+p) r g_rr); N(0) > 0 iff 2M/R < 8/9", ok,
      f"centre: N_GR = {NG(0.0):.6f}, tilt = {Ntilt(0.0):.6f}")

# ---------------------------------------------------------------- P5
print("P5  Newtonian order: the dent law is Newton inside matter; the tilt is not")
eps = sp.symbols("epsilon", positive=True)
NGR_e = NGR.subs(M, eps * M)
first = sp.simplify(sp.series(NGR_e, eps, 0, 2).removeO())
zeta = (M / (2 * R)) * (3 - r ** 2 / R ** 2)
lap = sp.diff(r ** 2 * sp.diff(zeta, r), r) / r ** 2
ok = sp.simplify(first - (1 - eps * zeta)) == 0 and sp.simplify(-lap - 4 * sp.pi * 3 * M / (4 * sp.pi * R ** 3)) == 0
check("1 - zeta with -lap zeta = 4 pi rho is GR's interior lapse to first order in M/R", ok)
phi_tilt = -(sp.Rational(4, 3) * sp.pi * (3 * M / (4 * sp.pi * R ** 3)) * r ** 3) / r          # -m(r)/r
ok = sp.simplify(phi_tilt.subs(r, 0)) == 0 and sp.simplify(-zeta.subs(r, 0) + 3 * M / (2 * R)) == 0 and \
     sp.simplify(sp.diff(phi_tilt, r) / sp.diff(-zeta, r) + 2) == 0
check("the tilt's -m(r)/r: central potential 0 (Newton: -3M/2R), force twice Newton's and outward (de Sitter)", ok)

# ---------------------------------------------------------------- P6
print("P6  no rigid stack gives ordinary matter's lapse; growth plus restacking does")
xs = sp.symbols("x1:5", real=True); us = sp.symbols("u1:5", real=True)
Bm = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"b{min(i,j)}{max(i,j)}") * (1 if i < j else (-1 if i > j else 0)))
X = sp.Matrix(xs); U = sp.Matrix(us)
Vn = ((U + Bm * X).T * X)[0] / A                                     # V.nu on the sphere |x| = A, nu = x/A
ok = sp.simplify(Vn - (U.T * X)[0] / A) == 0                         # the rotation part drops: x.Bx = 0
cos_chi = xs[3] / A
growth = sp.Rational(3, 2) * cR                                      # dilation: constant normal speed
restack = -sp.Rational(1, 2) * cos_chi                               # translation by -e4/2: u.x/A
ok &= sp.simplify(growth + restack - (3 * cR - cos_chi) / 2) == 0
check("rigid motions give V.nu = u.x/A (no constant part); N_GR = dilation (3/2)cos chi_R + translation -e4/2", ok)

print()
print(f"test_317: {'ALL PASS' if not FAILURES else 'FAILURES: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
