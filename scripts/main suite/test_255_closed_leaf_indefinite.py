#!/usr/bin/env python3
"""
test_255 -- ON A CLOSED LEAF, THE INDEFINITE BRANCH ONLY OCCURS BEHIND A DEGENERATE LOCUS

Built from scratch, 4 October 2026. It does not use, and must not be read as
repairing, the withdrawn construction recorded in RETRACTIONS_sep26.md.

PRIOR WORK. Closed leaves with det K < 0 somewhere are already in the corpus:
the peanut and dumbbell profiles, and the non-convex profile of derivation §26a
("Verified numerically", min det K = -1.78 with det K = +2.11 at the farthest
point). The TODO 1.8 line saying no embedded indefinite leaf is known was stale.
This test re-derives that for one radial-graph family; what it adds is the
closed-leaf proposition below.

THE QUESTION (TODO 1.6). How does an indefinite region sit relative to the convex
one on a closed leaf?

PROPOSITION (proof, three lines). Let Σ be a closed connected 3-manifold immersed
in E^4. If det 𝕄 > 0 at every point then 𝕄 > 0 at every point.
  det 𝕄 = (det K)^2 > 0 means no principal curvature vanishes anywhere, so the
  property "K is definite" (all κ_i of one sign; independent of the choice of
  normal) is locally constant on Σ, hence constant. At the point of maximal
  distance from the origin every κ_i ≥ 1/R > 0 (derivation Lemma 26a.1). So K is
  definite everywhere and 𝕄 = adj K > 0.
COROLLARY. A closed leaf with 𝕄 indefinite anywhere has a non-empty degenerate
locus {det 𝕄 = 0}, and every path from an indefinite point to a farthest point
crosses it. So on a closed leaf, det 𝕄 > 0 everywhere holds exactly when the
leaf is strictly convex, and an indefinite region never occurs without a
degenerate locus.

THE EXAMPLE. The radial graph X = (1 + u) n̂ over S^3 with u = ε cos 2χ (χ the
polar angle of n̂). Embedded for every ε < 1 (1 + u ≥ 1 - ε > 0), so its induced
metric is realizable by construction. In shell form g = A(χ)^2 dχ^2 + Φ(χ)^2 dΩ^2
with Φ = r sin χ, A = sqrt(r^2 + r'^2), r = 1 + ε cos 2χ, and the shell formulas
of derivation §24.2 give 𝕄 = diag(Q, P, P) INTRINSICALLY:
    Q = (A^2 - Φ'^2)/(A^2 Φ^2),     P = (A'Φ' - AΦ'')/(A^3 Φ).
Closed forms: κ_mer(equator) = (1 - 5ε)/(1 - ε)^2, κ_sph > 0 everywhere, so the
equatorial band is indefinite exactly when ε > 1/5.

PRE-REGISTERED (each gate reads a computed value):
  P0  background: ε = 0 gives Q = P = 1 everywhere (the round S^3).
  P1  Gauss: intrinsic Q, P equal κ_sph^2 and κ_mer κ_sph computed from the
      embedding, to 1e-10 relative, at ε = 0.3.
  P2  embedded: min(1 + u) = 1 - ε > 0 (radial graph, injective).
  P3  indefinite: at the equator P < 0 < Q, det 𝕄 = Q P^2 > 0, and the values
      match the closed forms.
  P4  farthest points (the poles, r = 1 + ε) are convex: κ_mer, κ_sph ≥ 1/R.
  P5  the degenerate locus {P = 0} is exactly two latitude 2-spheres, and they
      bracket the indefinite band.
  P6  threshold over a family of ε: 𝕄 indefinite somewhere iff ε > 1/5, and in
      every indefinite case P has a zero.
  P7  the radial-graph homotopy u_t = t ε cos 2χ (ε = 0.3) stays realizable for
      every t, and leaves {det 𝕄 > 0 everywhere} exactly when it stops being
      convex, at t* = 1/(5ε) = 2/3.
  P8  the equatorial waist is a neck of the leaf metric (Φ' = 0, Φ'' = 5ε - 1 > 0,
      a strict local minimum of orbit area) exactly when P < 0 there. Since
      P = -Φ_ss/Φ in proper length s, on an SO(3)-symmetric leaf the indefinite
      band is exactly where the orbit radius is strictly convex in s.
OBSERVATION (not gated): the family pinches as ε -> 1 while staying an embedded
radial graph (waist radius 1 - ε), with Q = (1-ε)^-2 and P = (1-5ε)(1-ε)^-3 at
the waist -- a computable pinch family for TODO 1.7.
"""
import sys
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


chi, eps = sp.symbols('chi epsilon', real=True)
r = 1 + eps * sp.cos(2 * chi)
rp = sp.diff(r, chi)
Phi = r * sp.sin(chi)
A = sp.sqrt(r**2 + rp**2)
Q_expr = (A**2 - sp.diff(Phi, chi)**2) / (A**2 * Phi**2)
P_expr = (sp.diff(A, chi) * sp.diff(Phi, chi) - A * sp.diff(Phi, chi, 2)) / (A**3 * Phi)
# extrinsic: meridian (rho, z) = r (sin chi, -cos chi); outward normal has rho-component Zp/A
Zp = -rp * sp.cos(chi) + r * sp.sin(chi)
kmer_expr = (r**2 + 2 * rp**2 - r * sp.diff(r, chi, 2)) / A**3
ksph_expr = Zp / (A * Phi)

fQ, fP = sp.lambdify((chi, eps), Q_expr, 'numpy'), sp.lambdify((chi, eps), P_expr, 'numpy')
fkm, fks = sp.lambdify((chi, eps), kmer_expr, 'numpy'), sp.lambdify((chi, eps), ksph_expr, 'numpy')
fPhip = sp.lambdify((chi, eps), sp.diff(Phi, chi), 'numpy')
fPhipp = sp.lambdify((chi, eps), sp.diff(Phi, chi, 2), 'numpy')

grid = np.linspace(1e-3, np.pi - 1e-3, 20001)      # interior; avoids the axis

# ---------------------------------------------------------------- P0
# exact, symbolically (a float grid near the axis loses ~1e-10 to cancellation
# in A^2 - Phi'^2, which is conditioning, not content)
Q0s, P0s = sp.simplify(Q_expr.subs(eps, 0)), sp.simplify(P_expr.subs(eps, 0))
check("P0 background: eps=0 gives Q = P = 1 (round S^3), exactly", Q0s == 1 and P0s == 1,
      f"Q = {Q0s}, P = {P0s}")

E = 0.3
Q, P = fQ(grid, E), fP(grid, E)
km, ks = fkm(grid, E), fks(grid, E)

# ---------------------------------------------------------------- P1
# compared off a 0.01 collar at the axis, where float cancellation is ~1e-12
mask = (grid > 0.01) & (grid < np.pi - 0.01)
e1 = np.max(np.abs(Q[mask] - ks[mask]**2) / np.abs(ks[mask]**2))
mask &= np.abs(km) > 1e-6
e2 = np.max(np.abs(P[mask] - (km * ks)[mask]) / np.abs((km * ks)[mask]))
check("P1 Gauss: intrinsic diag(Q,P,P) = adj K from the embedding", e1 < 1e-10 and e2 < 1e-10,
      f"rel err Q {e1:.1e}, P {e2:.1e}")

# ---------------------------------------------------------------- P2
# Embedded: the meridian (rho, z) must be a simple arc from the south pole to the
# north pole, off the axis in between, meeting the axis orthogonally at the ends.
fr = sp.lambdify((chi, eps), r, 'numpy')
frp = sp.lambdify((chi, eps), rp, 'numpy')
full = np.linspace(0.0, np.pi, 20001)
rho, zz = fr(full, E) * np.sin(full), -fr(full, E) * np.cos(full)
polar = np.unwrap(np.arctan2(rho, -zz))
ok2 = (fr(full, E).min() > 0 and np.all(np.diff(polar) > 0)
       and np.all(rho[1:-1] > 0) and abs(frp(0.0, E)) < 1e-14 and abs(frp(np.pi, E)) < 1e-12)
check("P2 embedded: meridian is a simple arc, off-axis inside, orthogonal to the axis at the poles",
      ok2, f"min r = {fr(full, E).min():.4f}, polar angle strictly increasing: "
           f"{bool(np.all(np.diff(polar) > 0))}")

# ---------------------------------------------------------------- P3
eq = np.pi / 2
Qe, Pe = float(fQ(eq, E)), float(fP(eq, E))
km_cf, ks_cf = (1 - 5 * E) / (1 - E)**2, 1 / (1 - E)
check("P3 equator: P < 0 < Q, det M = Q P^2 > 0, matching closed forms",
      Pe < 0 < Qe and Qe * Pe**2 > 0
      and abs(float(fkm(eq, E)) - km_cf) < 1e-12 and abs(float(fks(eq, E)) - ks_cf) < 1e-12,
      f"Q = {Qe:.6f}, P = {Pe:.6f}, kappa_mer = {float(fkm(eq,E)):.6f} vs {km_cf:.6f}")

# ---------------------------------------------------------------- P4
Rmax = 1 + E
pole = 1e-4
check("P4 farthest points (poles) are convex: kappa >= 1/R",
      float(fkm(pole, E)) >= 1 / Rmax and float(fks(pole, E)) >= 1 / Rmax - 1e-6,
      f"kappa_mer = {float(fkm(pole,E)):.4f}, kappa_sph = {float(fks(pole,E)):.4f}, 1/R = {1/Rmax:.4f}")

# ---------------------------------------------------------------- P5
sgn = np.sign(P)
zeros = np.where(np.diff(sgn) != 0)[0]
zc = [0.5 * (grid[i] + grid[i + 1]) for i in zeros]
indef = grid[P < 0]
bracket = len(zc) == 2 and zc[0] < indef.min() and indef.max() < zc[1]
check("P5 degenerate locus {P=0} = two latitude 2-spheres bracketing the indefinite band", bracket,
      f"zeros at chi = {', '.join(f'{z:.4f}' for z in zc)}; indefinite band [{indef.min():.4f}, {indef.max():.4f}]")

# ---------------------------------------------------------------- P6
rows, ok6 = [], True
for e in (0.05, 0.10, 0.15, 0.19, 0.21, 0.25, 0.30, 0.50, 0.80):
    Pv = fP(grid, e)
    indefinite = bool(np.any(Pv < 0))
    has_zero = bool(np.any(np.diff(np.sign(Pv)) != 0))
    convex = bool(np.all(Pv > 0) and np.all(fQ(grid, e) > 0))
    rows.append((e, indefinite, has_zero, convex))
    ok6 &= (indefinite == (e > 0.2)) and (has_zero == indefinite) and (convex == (not indefinite))
print("     eps   indefinite  degenerate-locus  convex")
for e, i, z, c in rows:
    print(f"    {e:5.2f}   {str(i):>9}  {str(z):>15}  {str(c):>6}")
check("P6 indefinite somewhere iff eps > 1/5, always with a degenerate locus", ok6)

# ---------------------------------------------------------------- P7
ts = np.linspace(0.0, 1.0, 1001)
minP = np.array([fP(grid, t * E).min() for t in ts])
first = ts[np.argmax(minP <= 0)]
check("P7 homotopy leaves det M > 0 exactly where convexity is lost, t* = 1/(5 eps)",
      abs(first - 1 / (5 * E)) < 2e-3 and np.all(minP[ts < 1 / (5 * E) - 2e-3] > 0),
      f"first t with min P <= 0: {first:.4f}, predicted {1/(5*E):.4f}")

# ---------------------------------------------------------------- P8
# P = -Phi_ss/Phi (s = proper length) is what the shell formula says. At the
# equator Phi' = A' = 0, so P < 0 there exactly when Phi'' > 0: the waist is a
# neck (strict local minimum of orbit area). Closed form Phi''(pi/2) = 5 eps - 1.
ok8, rows8 = True, []
for e in (0.10, 0.19, 0.21, 0.30, 0.60):
    p1, p2, pe = float(fPhip(eq, e)), float(fPhipp(eq, e)), float(fP(eq, e))
    rows8.append((e, p1, p2, pe))
    ok8 &= abs(p1) < 1e-12 and abs(p2 - (5 * e - 1)) < 1e-12 and (p2 > 0) == (pe < 0)
print("\n     eps    Phi'(pi/2)   Phi''(pi/2)   P(pi/2)")
for e, p1, p2, pe in rows8:
    print(f"    {e:5.2f}   {p1:10.1e}   {p2:10.4f}   {pe:9.4f}")
check("P8 the equatorial waist is a neck (Phi'' = 5 eps - 1 > 0) exactly when P < 0 there", ok8)

# ---------------------------------------------------------------- observation
print("\nOBSERVATION (not gated): the family pinches as eps -> 1, inside the embedded")
print("radial graphs -- the waist radius is Phi(pi/2) = 1 - eps -- and at the waist")
print("Q = (1 - eps)^-2 and P = (1 - 5 eps)(1 - eps)^-3, so M diverges with")
print("opposite signs as the neck closes:")
for e in (0.5, 0.9, 0.99, 0.999):
    print(f"    eps = {e:6.3f}:  Phi = {1-e:.3f}   Q = {float(fQ(eq, e)):12.4e}   P = {float(fP(eq, e)):12.4e}")

print("\n" + "=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("On a closed leaf, det M > 0 everywhere forces M > 0 everywhere. An embedded")
    print("closed leaf with M indefinite (u = eps cos 2chi, eps > 1/5; peanut and dumbbell already showed it) has its")
    print("indefinite band bracketed by the degenerate locus, as the proposition requires.")
sys.exit(1 if FAILURES else 0)
