#!/usr/bin/env python3
"""
test_261 -- THE BRANCH MAP OF A SPHERICAL LEAF: WHERE EACH BRANCH LIVES

THE QUESTION. TODO 1.9, Jay's hypothesis of 19 September, quoted verbatim: "A turning point
in the profile is exactly what the degenerate locus is. The horizon and det M = 0 look like
the same condition." And, October 2026: on a leaf carrying a lump of matter, which branch
lives where, and what is the degenerate sphere physically?

THE SETTING, [E4]. An SO(3)-symmetric leaf: a hypersurface of revolution in E^4 with profile
(R(l), Z(l)), R'^2 + Z'^2 = 1, induced metric dl^2 + R^2 dOmega^2. R is the areal radius and
l the proper distance along the leaf. M = adj K = -G = diag(Q, P, P). The advance axis w is
the profile's Z axis, as for the static family of §28.

LABELS. [E4] computed on the Euclidean side; [M] the Lorentzian reading (GR's constraint and
static lapse, inherited). The leaf of a static family is the reflection slice, so its own
geometry is the same on both sides.

PRE-REGISTERED:
  P1 [E4] Q = (1 - R'^2)/R^2 = kappa_sph^2 and P = -R''/R = kappa_mer kappa_sph, from the
          leaf's own Einstein tensor and from its principal curvatures. So the degenerate
          sphere P = 0 is the INFLECTION of the profile, R'' = 0: where the areal radius
          stops speeding up along the leaf (a lump's funnel) and starts slowing down (the
          bubble closing).
  P2 [E4] the TURNING POINT of the profile, R' = 0 (the vertex, the throat), is not
          degenerate: there Q = 1/R^2 and |kappa_mer| = R''. On the Flamm leaf Q = 1/4M^2,
          P = -1/8M^2, det M = 1/(256 M^6) > 0: indefinite, and the criterion is not silent.
  P3 [E4] the advance-normal overlap is |n.w| = R' = cos(tilt of the profile). It vanishes at
          the turning point, where the leaf is edge-on to the advance, and it is stationary
          exactly on the degenerate sphere, since d(R')/dl = R'' = -R P.
  P4 [M]  the static reading R'^2 = 1 - 2Gm/R, m = 4 pi Int rho R^2 dR (GR's constraint at
          a time-symmetric slice) gives Q = 8 pi G rhobar/3 and P = 4 pi G (rho - rhobar/3),
          rhobar the mean density inside R. Convex where rho > rhobar/3, indefinite where
          rho < rhobar/3; a homogeneous bubble is convex everywhere.
  P5 [E4] a point lump M on the round bubble of radius a, R'^2 = 1 - 2M/R - R^2/a^2:
          P = 1/a^2 - M/R^3, Q = 1/a^2 + 2M/R^3. Indefinite inside R*^3 = M a^2, convex
          outside. R* lies on the leaf, between the neck and the bubble's equator, iff
          27 M^2 < a^2. With a -> infinity it is the Flamm leaf, indefinite everywhere.
  P6 [M]  comparison with GR: the P5 leaf is the t = const slice of Kottler
          (Schwarzschild-de Sitter) with Lambda = 3/a^2, whose static lapse is sqrt f = R'
          (Prop. 25.7). So R* = (3GM/Lambda)^(1/3) is GR's static radius: the lapse peaks
          there, and the lump's pull equals the cosmic push.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
l, th, ph = sp.symbols('l theta phi', real=True)
Rf = sp.Function('R')(l)
x = [l, th, ph]
g = sp.diag(1, Rf**2, Rf**2 * sp.sin(th)**2)
gi = g.inv()
Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
             for d in range(3)) / 2 for c in range(3)] for b in range(3)] for a in range(3)]


def riem(a, b, c, d):                                   # R^a_{bcd}
    out = sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
    return out + sum(Gam[a][c][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][c] for e in range(3))


Ric = sp.Matrix(3, 3, lambda b, d: sp.simplify(sum(riem(a, b, a, d) for a in range(3))))
Rsc = sp.simplify(sum(gi[i, j] * Ric[i, j] for i in range(3) for j in range(3)))
Ein = (Ric - Rsc * g / 2).applyfunc(sp.simplify)
Q_int = sp.simplify(-Ein[0, 0])                         # orthonormal components of M = -G
P_int = sp.simplify(-Ein[1, 1] / Rf**2)
Rp, Rpp = Rf.diff(l), Rf.diff(l, 2)
ok_int = sp.simplify(Q_int - (1 - Rp**2) / Rf**2) == 0 and sp.simplify(P_int + Rpp / Rf) == 0

R, r1, r2 = sp.symbols('R Rp Rpp', real=True)           # R, R', R'' at a point
Z1 = sp.sqrt(1 - r1**2)                                 # Z'
Z2 = -r1 * r2 / Z1                                      # Z'' from R'^2 + Z'^2 = 1
k_mer = r2 * Z1 - Z2 * r1                               # X_ll . nu,  nu = (Z' xhat, -R')
k_sph = -Z1 / R                                         # X_ss . nu / R^2 on the unit-speed great circle
ok_ext = sp.simplify(k_sph**2 - (1 - r1**2) / R**2) == 0 and sp.simplify(k_mer * k_sph + r2 / R) == 0
pt = lambda e: sp.simplify(e.subs(Rpp, r2).subs(Rp, r1).subs(Rf, R))
print(f"  [E4] -G = diag({pt(Q_int)}, {pt(P_int)}, ...);  kappa_mer kappa_sph = {sp.simplify(k_mer * k_sph)}")
rnd = {Rf: sp.sin(l)}                                   # positive control: the unit round S^3
ok_bg = all(sp.simplify(e.subs(rnd).doit() - v) == 0 for e, v in ((Q_int, 1), (P_int, 1), (Rsc, 6)))
check("P0 [E4] background: the round S^3 has M = diag(1, 1, 1) and R = 6", ok_bg)
check("P1 [E4] the degenerate sphere is the inflection of the profile, R'' = 0", ok_int and ok_ext,
      "intrinsic and extrinsic agree")

# ---------------------------------------------------------------- P2
M, a, G, Lam = sp.symbols('M a G Lambda', positive=True)
fF = 1 - 2 * M / R                                      # Flamm: R'^2 = f
R2F = sp.diff(fF, R) / 2                                # R'' = (1/2) d(R'^2)/dR
QF, PF = (1 - fF) / R**2, -R2F / R
QF2, PF2 = sp.simplify(QF.subs(R, 2 * M)), sp.simplify(PF.subs(R, 2 * M))
detF = sp.simplify(QF2 * PF2**2)
ok2 = (sp.simplify(k_mer.subs(r1, 0) - r2) == 0 and sp.simplify(k_sph.subs(r1, 0)**2 - 1 / R**2) == 0
       and sp.simplify(QF2 - 1 / (4 * M**2)) == 0 and sp.simplify(PF2 + 1 / (8 * M**2)) == 0
       and sp.simplify(detF - 1 / (256 * M**6)) == 0
       and sp.simplify(QF - 2 * M / R**3) == 0 and sp.simplify(PF + M / R**3) == 0)
print(f"  [E4] Flamm throat: Q = {QF2}, P = {PF2}, det M = {detF}  (> 0, indefinite)")
check("P2 [E4] the turning point is not degenerate: the throat sits in the indefinite branch", ok2)

# ---------------------------------------------------------------- P3
nu = sp.Matrix([Z1, -r1])                               # (radial, Z) components of the normal
overlap = nu.dot(sp.Matrix([0, 1]))                     # n . w, w the advance axis
ok3 = sp.simplify(overlap + r1) == 0 \
    and sp.simplify(sp.diff(sp.sqrt(fF), R) * sp.sqrt(fF) - R2F) == 0 \
    and sp.simplify(R2F + R * PF) == 0                  # d(R')/dl = R'' = -R P on the Flamm leaf
print("  [E4] |n.w| = R' = cos(tilt): zero at the turning point, stationary where R'' = -R P = 0")
check("P3 [E4] the advance-normal overlap vanishes at the throat and peaks on the degenerate sphere", ok3)

# ---------------------------------------------------------------- P4
mf = sp.Function('m')(R)
f4 = 1 - 2 * G * mf / R
Q4, P4 = (1 - f4) / R**2, -(sp.diff(f4, R) / 2) / R
rho = sp.diff(mf, R) / (4 * sp.pi * R**2)
rhobar = mf / (sp.Rational(4, 3) * sp.pi * R**3)
rho0 = sp.symbols('rho0', positive=True)
ok4 = (sp.simplify(Q4 - 8 * sp.pi * G * rhobar / 3) == 0
       and sp.simplify(P4 - 4 * sp.pi * G * (rho - rhobar / 3)) == 0)
hom = {mf: sp.Rational(4, 3) * sp.pi * rho0 * R**3}
ok4 &= sp.simplify(P4.subs(hom).doit() - Q4.subs(hom).doit()) == 0 \
    and sp.simplify(P4.subs(hom).doit() - 8 * sp.pi * G * rho0 / 3) == 0
print("  [M]  Q = 8 pi G rhobar/3,  P = 4 pi G (rho - rhobar/3);  homogeneous: P = Q = 8 pi G rho/3 > 0")
check("P4 [M] static reading: convex where rho > rhobar/3, indefinite below, uniform matter convex", ok4)

# ---------------------------------------------------------------- P5
fK = 1 - 2 * M / R - R**2 / a**2
QK, PK = sp.simplify((1 - fK) / R**2), sp.simplify(-(sp.diff(fK, R) / 2) / R)
Rstar = (M * a**2)**sp.Rational(1, 3)
ok5 = (sp.simplify(PK - (1 / a**2 - M / R**3)) == 0 and sp.simplify(QK - (1 / a**2 + 2 * M / R**3)) == 0
       and sp.simplify(PK.subs(R, Rstar)) == 0 and sp.limit(PK, a, sp.oo) == -M / R**3)
fstar = sp.simplify(fK.subs(R, Rstar))
ok5 &= sp.simplify(fstar - (1 - 3 * (M / a)**sp.Rational(2, 3))) == 0
rows = []
for Mv, av in ((sp.Rational(1, 100), 1), (sp.Rational(1, 10), 1), (sp.Rational(19, 100), 1), (sp.Rational(1, 5), 1)):
    sub = {M: Mv, a: av}
    roots = sorted(float(rt) for rt in sp.Poly(sp.expand(-fK.subs(sub) * R * av**2), R).nroots() if abs(sp.im(rt)) < 1e-12 and sp.re(rt) > 0)
    rs = float(Rstar.subs(sub))
    on_leaf = len(roots) == 2 and roots[0] < rs < roots[1]
    inside = float(PK.subs(sub).subs(R, rs / 2)) < 0 and float(PK.subs(sub).subs(R, 0.999 * rs)) < 0
    outside = float(PK.subs(sub).subs(R, 1.001 * rs)) > 0
    cond = bool(27 * Mv**2 < av**2)
    rows.append((Mv, roots, rs, on_leaf, cond))
    ok5 &= (on_leaf == cond) and inside and outside
print("   M/a     neck, equator          R*        R* on leaf   27M^2 < a^2")
for Mv, roots, rs, on, cond in rows:
    print(f"   {float(Mv):<6}  {', '.join(f'{v:.5f}' for v in roots) or 'none':<20}  {rs:.5f}   {str(on):<11}  {cond}")
check("P5 [E4] a lump on the bubble is indefinite inside R*^3 = M a^2 and convex outside", ok5,
      "the seam where the lump's funnel turns back into the bubble")

# ---------------------------------------------------------------- P6
fSdS = 1 - 2 * G * M / R - Lam * R**2 / 3               # Kottler, c = 1
Rs = sp.solve(sp.Eq(sp.diff(fSdS, R), 0), R)
Rs_pos = [s for s in Rs if s.is_positive]
ok6 = (len(Rs_pos) == 1 and sp.simplify(Rs_pos[0] - (3 * G * M / Lam)**sp.Rational(1, 3)) == 0
       and sp.simplify(fSdS.subs({Lam: 3 / a**2, G: 1}) - fK) == 0
       and sp.simplify(Rs_pos[0].subs({Lam: 3 / a**2, G: 1}) - Rstar) == 0
       and bool(sp.simplify(sp.diff(fSdS, R, 2).subs(R, Rs_pos[0])) < 0))
GMsun_c2, Lam_obs, Mpc = 1476.6, 1.1e-52, 3.0857e22    # m, m^-2, m
R_LG = (3 * 2e12 * GMsun_c2 / Lam_obs)**(1 / 3) / Mpc
print(f"  [M]  static radius (3GM/Lambda)^(1/3) = R* at Lambda = 3/a^2; lapse maximal there")
print(f"  [M]  illustration: 2e12 solar masses (Local Group scale) -> R* ~ {R_LG:.2f} Mpc")
check("P6 [M] with Lambda = 3/a^2 the degenerate sphere is GR's static (zero-gravity) radius", ok6)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. On a spherical leaf the three objects sit at three different points of the profile.
The turning point (R' = 0) is where the leaf is edge-on to the advance and the overlap, the
lapse of the static family, vanishes: the horizon. It is not degenerate; it sits in the
indefinite branch. The degenerate sphere is the profile's inflection (R'' = 0), where the
overlap peaks: a lump's funnel turning back into the bubble. Read statically, the leaf is
convex wherever rho > rhobar/3 and indefinite where rho < rhobar/3, so uniform matter keeps it
convex and concentration makes the indefinite zone. For a point lump on a round bubble the
seam is at R*^3 = M a^2, which with Lambda = 3/a^2 is GR's static radius.

So TODO 1.9 as stated does not hold: the vertical tangent is the horizon, but the
degenerate locus is a different place.
""")
sys.exit(1 if FAILURES else 0)
