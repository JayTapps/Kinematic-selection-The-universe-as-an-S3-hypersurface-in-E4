#!/usr/bin/env python3
r"""
test_267 -- A RADIAL GRAPH'S MERIDIONAL CURVATURE IS NOT psi', AND EMBEDDED RADIAL GRAPHS CAN
BE INDEFINITE

THE CLAIM ADDRESSED. Mathematics paper 5 §6.1b, verbatim: "**Proposition.** *For a radial graph
over $S^3$ with profile $\psi$, the meridional curvature is the profile's derivative:*
$$k_{\rm mer} = \psi'(s).$$ **Corollary.** $\mathbb M = \mathrm{adj}(K)$ *is indefinite exactly
where $k_{\rm mer} < 0$, hence exactly where $\psi' < 0$ — and $\psi' < 0$ means the profile
turns back, so $s \mapsto \psi$ is not injective.* **Indefiniteness and non-injectivity are the
same condition, so an indefinite radial graph is immersed, not embedded.**"
RETRACTIONS, the 16-sphere row, verbatim: "**What survives, and is stronger: in the
radial-graph class indefiniteness and non-injectivity are provably the same condition**, so the
class contains no example — mathematics paper 5 §6.1b. **Consequence: no example of an embedded
indefinite realizable leaf is currently known at all**".
test_255, verbatim: "The radial graph X = (1 + u) n̂ over S^3 with u = ε cos 2χ (χ the polar
angle of n̂). Embedded for every ε < 1 (1 + u ≥ 1 - ε > 0), so its induced metric is realizable
by construction." and "κ_mer(equator) = (1 - 5ε)/(1 - ε)^2, κ_sph > 0 everywhere, so the
equatorial band is indefinite exactly when ε > 1/5."

THE SETTING, [E4]. A rotationally symmetric radial graph X = r(chi) n over S^3 in E^4, chi the
polar angle. Its meridian is the plane curve (r cos chi, r sin chi), with arclength s. Along it
the profile angle psi = chi (on the round leaf psi = s, as §6.1b's psi(s) = s + A sin 2ks reads
at A = 0); theta is the meridian's tangent angle. 𝕄 = diag(Q, P, P) with Q = k_sph^2 and
P = k_mer k_sph (test_255, shell form).

PRE-REGISTERED:
  P0 [E4] the meridian's curvature, from its parametrization, is
          k_mer = (r^2 + 2r'^2 - r r'')/(r^2 + r'^2)^(3/2) for every r(chi), and at the waist of
          r = 1 + eps cos 2chi it is test_255's closed form (1 - 5eps)/(1 - eps)^2.
  P1 [E4] THE IDENTITY FAILS. psi'(s) = dchi/ds = 1/sqrt(r^2 + r'^2), so
          k_mer - psi'(s) = (r'^2 - r r'')/(r^2 + r'^2)^(3/2) = -(ln r)'' r^2/(r^2 + r'^2)^(3/2).
          It vanishes identically only for r = C e^(c chi), and a closed radial graph has
          r' = 0 at the poles, so c = 0: the identity holds only on the round leaf.
  P2 [E4] THE COUNTEREXAMPLE, test_255's family. For r = 1 + eps cos 2chi, psi'(s) > 0
          everywhere for every eps < 1: the polar angle is strictly increasing, so the meridian
          is a simple arc and the leaf is embedded. Yet k_mer at the waist is negative exactly
          when eps > 1/5. At eps = 0.3, k_mer(pi/2) = -1.0204, test_255 P3's printed value.
  P3 [E4] THE TANGENT-ANGLE READING DOES NOT RESCUE IT. With psi read as theta, k_mer = theta'(s)
          holds by definition, but a theta that turns back does not fold the meridian: at
          eps = 0.3 theta decreases across the waist while the polar angle stays strictly
          increasing and no two points of the meridian coincide.
  P4 [E4] SO THE CLASS CONTAINS EMBEDDED INDEFINITE LEAVES. On the waist band of
          r = 1 + 0.3 cos 2chi, P < 0 < Q and det 𝕄 = Q P^2 > 0: 𝕄 is indefinite on an embedded
          radial graph, with the degenerate locus P = 0 bracketing the band. The 16-sphere
          construction stays withdrawn; only the generalization drawn from it fails.
"""
import math
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi, eps = sp.symbols('chi epsilon', real=True)
r = sp.Function('r')(chi)
r1, r2 = sp.diff(r, chi), sp.diff(r, chi, 2)

# ---------------------------------------------------------------- P0 the meridian's curvature
x, y = r * sp.cos(chi), r * sp.sin(chi)
xd, yd = sp.diff(x, chi), sp.diff(y, chi)
k_param = (xd * sp.diff(y, chi, 2) - yd * sp.diff(x, chi, 2)) / (xd**2 + yd**2)**sp.Rational(3, 2)
k_polar = (r**2 + 2 * r1**2 - r * r2) / (r**2 + r1**2)**sp.Rational(3, 2)
ok0 = sp.simplify(k_param - k_polar) == 0
R = 1 + eps * sp.cos(2 * chi)
sub = lambda e: e.subs(r, R).doit()
k_waist = sp.simplify(sub(k_polar).subs(chi, sp.pi / 2))
ok0 &= sp.simplify((k_waist - (1 - 5 * eps) / (1 - eps)**2).subs(eps, sp.Rational(3, 10))) == 0
ok0 &= all(abs(float(k_waist.subs(eps, e_)) - (1 - 5 * e_) / (1 - e_)**2) < 1e-12 for e_ in (0.1, 0.2, 0.45, 0.9))
print(f"  [E4] k_mer from the parametrization = (r^2 + 2r'^2 - r r'')/(r^2 + r'^2)^(3/2): {ok0};"
      f"  waist of 1 + eps cos 2chi: (1 - 5 eps)/(1 - eps)^2")
check("P0 [E4] the meridian's curvature is the polar-curve formula; at the waist it is test_255's closed form", ok0)

# ---------------------------------------------------------------- P1 the identity fails
psi_s = 1 / sp.sqrt(r**2 + r1**2)
diff_ = sp.simplify(k_polar - psi_s)
ok1 = sp.simplify(diff_ - (r1**2 - r * r2) / (r**2 + r1**2)**sp.Rational(3, 2)) == 0
ok1 &= sp.simplify(diff_ + sp.diff(sp.log(r), chi, 2) * r**2 / (r**2 + r1**2)**sp.Rational(3, 2)) == 0
C, c = sp.symbols('C c', positive=True)
ok1 &= sp.simplify(diff_.subs(r, C * sp.exp(c * chi)).doit()) == 0                 # the only solutions
ok1 &= sp.solve(sp.Eq(sp.diff(C * sp.exp(c * chi), chi).subs(chi, 0), 0), c) == []  # r'(0) = 0 needs c = 0
print(f"  [E4] k_mer - psi'(s) = {diff_}")
check("P1 [E4] k_mer = psi'(s) fails for radial graphs; it holds only where (ln r)'' = 0, i.e. on the round leaf",
      ok1, "a closed graph has r' = 0 at the poles")

# ---------------------------------------------------------------- P2 the counterexample
chis = np.linspace(0, math.pi, 20001)
okm = True
for e_ in (0.1, 0.3, 0.6, 0.9):
    rr = 1 + e_ * np.cos(2 * chis)
    rp = -2 * e_ * np.sin(2 * chis)
    psi_prime = 1 / np.sqrt(rr**2 + rp**2)
    okm &= psi_prime.min() > 0 and rr.min() > 0
kw = lambda e_: (1 - 5 * e_) / (1 - e_)**2
okm &= all((kw(e_) < 0) == (e_ > 0.2) for e_ in (0.1, 0.19, 0.21, 0.3, 0.6, 0.9))
k03 = float(k_waist.subs(eps, 0.3))
okm &= abs(k03 - (-1.020408)) < 1e-6
print(f"  [E4] eps = 0.1, 0.3, 0.6, 0.9: psi'(s) > 0 everywhere and r > 0 (embedded); k_mer(waist) < 0 iff eps > 1/5;"
      f"  eps = 0.3: k_mer(pi/2) = {k03:.6f}")
check("P2 [E4] r = 1 + eps cos 2chi is embedded for every eps < 1 and meridionally concave at the waist for eps > 1/5",
      okm, "test_255's family")

# ---------------------------------------------------------------- P3 the tangent-angle reading
e_ = 0.3
rr = 1 + e_ * np.cos(2 * chis)
rp = -2 * e_ * np.sin(2 * chis)
xs, ys = rr * np.cos(chis), rr * np.sin(chis)
dx = rp * np.cos(chis) - rr * np.sin(chis)
dy = rp * np.sin(chis) + rr * np.cos(chis)
theta = np.unwrap(np.arctan2(dy, dx))
dtheta = np.diff(theta)
turns_back = bool((dtheta < 0).any())
polar = np.unwrap(np.arctan2(ys, xs))
simple = bool((np.diff(polar) > 0).all())
pts = np.round(np.c_[xs, ys][1:-1], 12)
no_repeat = len({tuple(p) for p in pts}) == len(pts)
ds = np.sqrt(dx**2 + dy**2) * (chis[1] - chis[0])
k_num = dtheta / (0.5 * (ds[1:] + ds[:-1]))
i_w = np.argmin(abs(chis - math.pi / 2))
ok3 = turns_back and simple and no_repeat and abs(k_num[i_w] - kw(e_)) < 1e-3
print(f"  [E4] eps = 0.3: tangent angle turns back: {turns_back};  polar angle strictly increasing: {simple};"
      f"  no repeated points: {no_repeat};  dtheta/ds at the waist {k_num[i_w]:.5f}")
check("P3 [E4] read as the tangent angle, psi turns back on an embedded meridian: non-monotone is not non-embedded", ok3)

# ---------------------------------------------------------------- P4 an embedded indefinite radial graph
Phi = R * sp.sin(chi)
A = sp.sqrt(R**2 + sp.diff(R, chi)**2)
Qs = (A**2 - sp.diff(Phi, chi)**2) / (A**2 * Phi**2)
Ps = (sp.diff(A, chi) * sp.diff(Phi, chi) - A * sp.diff(Phi, chi, 2)) / (A**3 * Phi)
fQ = sp.lambdify(chi, Qs.subs(eps, 0.3), 'numpy')
fP = sp.lambdify(chi, Ps.subs(eps, 0.3), 'numpy')
inner = chis[200:-200]
Qv, Pv = fQ(inner), fP(inner)
band = Pv < 0
ok4 = band.any() and (Qv[band] > 0).all() and ((Qv * Pv**2)[band] > 0).all()
kmer_v = sp.lambdify(chi, sub(k_polar).subs(eps, 0.3), 'numpy')(inner)
ok4 &= np.allclose(Pv, kmer_v * np.sqrt(Qv), rtol=1e-9, atol=1e-12)            # P = k_mer k_sph
edges = inner[np.where(np.diff(np.sign(Pv)) != 0)[0]]
ok4 &= len(edges) == 2 and edges[0] < math.pi / 2 < edges[1]
print(f"  [E4] eps = 0.3: indefinite band chi in [{inner[band].min():.4f}, {inner[band].max():.4f}], "
      f"P = 0 at chi = {edges[0]:.4f}, {edges[1]:.4f};  P = k_mer k_sph to 1e-9")
check("P4 [E4] the radial-graph class contains embedded indefinite leaves, the band bracketed by the degenerate locus",
      ok4, "the 16-sphere construction stays withdrawn")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. For a radial graph r(chi) over S^3 the meridional curvature is
(r^2 + 2r'^2 - r r'')/(r^2 + r'^2)^(3/2), which differs from psi'(s) = 1/sqrt(r^2 + r'^2) by
-(ln r)'' r^2/(r^2 + r'^2)^(3/2): the identity holds only on the round leaf. Read as the tangent
angle it holds by definition, but then a turning-back profile need not fold. test_255's
r = 1 + eps cos 2chi is embedded for every eps < 1 and indefinite on an equatorial band for
eps > 1/5. So mathematics paper 5 §6.1b's corollary and RETRACTIONS' 'what survives' clause do
not hold: embedded indefinite realizable leaves exist, in the radial-graph class too.
""")
import sys                                                               # noqa: E402
sys.exit(1 if FAILURES else 0)
