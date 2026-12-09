#!/usr/bin/env python3
"""
test_281 -- THE CUBIC CURVATURE BOUND NEEDS NO CONVEXITY

Write-up: KS_extensions_writeup_oct26.md, A1 (and A5's curvature formulas).

THE QUESTION. The ledger proves int |K~|^3 >= 6 sqrt3 pi^2 using convexity. Does the bound hold on
embedded leaves that are not convex, and is the round leaf still the only equality case? On the
way: the addendum's formula for the rotational principal curvature of a radial graph,
(sqrt(r^2+r'^2) - r' cot chi)/(r sqrt(r^2+r'^2)), agrees with the correct one only where r' = 0.

THE SETTING [E4]. Radial graphs X = r(chi) n over S^3, r = 1 + eps cos 2chi, a hypersurface of
revolution with profile (z, rho) = r (cos chi, sin chi). Meridional curvature
k_mer = (r^2 + 2r'^2 - r r'')/(r^2+r'^2)^(3/2); rotational (twice) k_rot = N_rho/rho =
(r - r' cot chi)/(r sqrt(r^2+r'^2)); dV = 4 pi sqrt(r^2+r'^2) r^2 sin^2 chi d chi.
eps < 1/5 is convex; eps > 1/5 has an indefinite band (A5).

PRE-REGISTERED:
  P1 [E4] the formulas are right: int K dV = 2 pi^2 (Gauss map of degree 1) for eps = 0, 0.1, 0.3, 0.5.
  P2 [E4] Chern-Lashof: int |K| dV = 2 pi^2 when convex (eps = 0, 0.1) and > 2 pi^2 when not (0.3, 0.5).
  P3 [E4] int |A|^3 dV >= 6 sqrt3 pi^2 for all four, with equality only at eps = 0, so the bound
          holds without convexity.
  P4 [E4] the addendum's rotational formula differs from the derived one at chi = pi/4, eps = 0.3,
          and with it int K dV is no longer 2 pi^2.
"""
import sys
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


mp.mp.dps = 25


def parts(eps, c, addendum=False):
    r = 1 + eps * mp.cos(2 * c)
    r1 = -2 * eps * mp.sin(2 * c)
    r2 = -4 * eps * mp.cos(2 * c)
    q = mp.sqrt(r * r + r1 * r1)
    kmer = (r * r + 2 * r1 * r1 - r * r2) / q ** 3
    if addendum:
        krot = (q - r1 * mp.cot(c)) / (r * q)
    else:
        krot = (r - r1 * mp.cot(c)) / (r * q)
    dV = 4 * mp.pi * q * r * r * mp.sin(c) ** 2
    return kmer, krot, dV


def integral(eps, fn, addendum=False):
    return mp.quad(lambda c: fn(*parts(eps, c, addendum)), [0, mp.pi / 4, mp.pi / 2, 3 * mp.pi / 4, mp.pi])


twopi2 = 2 * mp.pi ** 2
bound = 6 * mp.sqrt(3) * mp.pi ** 2
for eps in (0, 0.1, 0.3, 0.5):
    IK = integral(eps, lambda km, kr, dV: km * kr * kr * dV)
    IabsK = integral(eps, lambda km, kr, dV: abs(km * kr * kr) * dV)
    IA3 = integral(eps, lambda km, kr, dV: (km * km + 2 * kr * kr) ** 1.5 * dV)
    check(f"P1 [E4] eps = {eps}: int K dV = 2 pi^2", abs(IK - twopi2) < 1e-15, mp.nstr(IK, 12))
    convex = eps < 0.2
    if convex:
        check(f"P2 [E4] eps = {eps} (convex): int |K| dV = 2 pi^2", abs(IabsK - twopi2) < 1e-15)
    else:
        check(f"P2 [E4] eps = {eps} (not convex): int |K| dV > 2 pi^2", IabsK > twopi2 + 1e-6, mp.nstr(IabsK, 10))
    if eps == 0:
        check("P3 [E4] eps = 0: int |A|^3 dV = 6 sqrt3 pi^2 (equality, round)", abs(IA3 - bound) < 1e-15)
    else:
        check(f"P3 [E4] eps = {eps}: int |A|^3 dV = {mp.nstr(IA3, 10)} > 6 sqrt3 pi^2 = {mp.nstr(bound, 10)}",
              IA3 > bound + 1e-6)

_, kr_d, _ = parts(0.3, mp.pi / 4)
_, kr_a, _ = parts(0.3, mp.pi / 4, addendum=True)
IK_add = integral(0.3, lambda km, kr, dV: km * kr * kr * dV, addendum=True)
check("P4 [E4] the addendum's rotational curvature differs off the equator, and breaks int K dV = 2 pi^2",
      abs(kr_d - kr_a) > 1e-3 and abs(IK_add - twopi2) > 1e-3,
      f"{mp.nstr(kr_d, 8)} vs {mp.nstr(kr_a, 8)}; int K dV = {mp.nstr(IK_add, 8)}")

print(f"\ntest_281: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
