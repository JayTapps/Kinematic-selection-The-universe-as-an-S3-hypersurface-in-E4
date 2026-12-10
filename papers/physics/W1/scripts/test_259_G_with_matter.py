#!/usr/bin/env python3
"""
test_259 -- G WITH MATTER IN THE KERNEL, IN THE LEAF-BY-LEAF MEASURE

THE QUESTION. Derivation Corollary 34k.2, quoted verbatim: "Hence
1/16 pi G = c_1 Lambda^2 is the same with or without T", with its scope note:
"For the leaf-by-leaf measure of §34j Route 2, where G comes from the energy rung,
whether T leaves G unchanged has not yet been computed."

THE SETTING, ALL [E4]. As test_258: round S^3 leaves nested by radius in flat E^4,
the advance radial, one corrugation field, the positive two-point function between
leaves, the hard wall on the leaf slope lambda_l <= (Lambda a)^2. Now with
homogeneous matter in the kernel: stiffness sigma_a along the advance and sigma_s
along the leaf (K = sigma_a rhat rhat + sigma_s (delta - rhat rhat)). Lambda is the
vacuum's ceiling scale (§34j.2); matter does not reset the wall.

PRE-REGISTERED:
  P1 [E4] the radial equation sigma_a (R'' + 3R'/r) - sigma_s lambda R/r^2 = 0 is
          solved by r^(-1 +/- n_eff), n_eff = sqrt(1 + gamma lambda), gamma = sigma_s/sigma_a:
          the decay rate along the advance depends on the matter only through gamma.
  P2 [E4] the action per unit advance is
            sqrt(gamma) (Lambda^4 M3/4pi^2) W0 + cosh(ln(gamma)/2) (Lambda^2 M1/12pi^2) W2 + ...
          checked against direct sums at five values of gamma.
  P3 [E4] so G_T/G = 1/cosh(ln(gamma)/2) = 2 sqrt(gamma)/(1 + gamma): exactly 1 for
          isotropic matter (any common stiffness), and 1 - (gamma-1)^2/8 + ... for
          anisotropic matter: no first-order change.
  P4 [OS] reading the kernel through OS, T_tautau = -rho and T_ab = p delta_ab, so
          gamma = (sigma + p)/(sigma - rho). Vacuum energy (p = -rho) gives gamma = 1
          and leaves G exactly unchanged; ordinary matter changes it by
          -(rho + p)^2/(8 sigma^2), with sigma Planck-scale.
"""
import sys
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- P1
r, sa, ss, lam = sp.symbols('r sigma_a sigma_s lambda', positive=True)
gam = ss / sa
neff = sp.sqrt(1 + gam * lam)
ok1 = all(sp.simplify(sa * (sp.diff(R, r, 2) + 3 / r * sp.diff(R, r)) - ss * lam * R / r**2) == 0
          for R in (r**(-1 + neff), r**(-1 - neff)))
print(f"  [E4] n_eff = {neff}")
check("P1 [E4] matter enters each harmonic's decay rate only through gamma = sigma_s/sigma_a", ok1)

# ---------------------------------------------------------------- P2
mp.mp.dps = 30
delta = mp.mpf('0.05')
w = lambda y: mp.erfc((y - 1) / delta) / 2
M3 = mp.quad(lambda x: x**3 * w(x**2), [0, 0.9, 1, 1.1, 3])
M1 = mp.quad(lambda x: x * w(x**2), [0, 0.9, 1, 1.1, 3])
K = mp.mpf(400)
nmax = int(1.6 * K)
rows, ok2 = [], True
for g in ('0.5', '0.9', '1', '1.1', '2'):
    g = mp.mpf(g)
    S = mp.fsum(mp.mpf(k)**2 * mp.sqrt(1 + g * (k * k - 1)) * w((k * k - 1) / K**2) for k in range(1, nmax))
    coef = (S - mp.sqrt(g) * K**4 * M3) / (K**2 * M1)
    pred = mp.cosh(mp.log(g) / 2)
    rows.append((g, coef, pred))
    ok2 &= abs(coef - pred) < mp.mpf('1e-4')
print("   gamma    W2 coefficient / vacuum value    cosh(ln(gamma)/2)")
for g, cf, pr in rows:
    print(f"   {mp.nstr(g, 3):>5}    {mp.nstr(cf, 10):>14}                 {mp.nstr(pr, 10)}")
check("P2 [E4] with matter the W2 coefficient scales by cosh(ln(gamma)/2)", ok2)

# ---------------------------------------------------------------- P3
g, e = sp.symbols('gamma e', positive=True)
ratio = 1 / sp.cosh(sp.log(g) / 2)
ratio_alg = 2 * sp.sqrt(g) / (1 + g)
ser = sp.series(ratio_alg.subs(g, 1 + e), e, 0, 3).removeO()
ok3 = sp.simplify(ratio.rewrite(sp.exp) - ratio_alg) == 0 and ratio_alg.subs(g, 1) == 1 \
    and sp.simplify(ser - (1 - e**2 / 8)) == 0
print(f"  [E4] G_T/G = {ratio_alg};  at gamma = 1 + e: {ser}")
check("P3 [E4] G unchanged for isotropic matter, and unchanged at first order for any matter", ok3)

# ---------------------------------------------------------------- P4
sig, rho, p, t = sp.symbols('sigma rho p t', positive=True)
gam_os = (sig + p) / (sig - rho)
vac = sp.simplify(gam_os.subs(p, -rho))
dG = sp.series((ratio_alg.subs(g, gam_os) - 1).subs({rho: t * rho, p: t * p}), t, 0, 3).removeO().subs(t, 1)
ok4 = vac == 1 and sp.simplify(dG + (rho + p)**2 / (8 * sig**2)) == 0
print(f"  [OS] gamma = {gam_os};  vacuum energy (p = -rho): gamma = {vac};  delta G/G = {sp.factor(dG)}")
check("P4 [OS] vacuum energy leaves G exactly unchanged; ordinary matter at second order in (rho+p)/sigma", ok4)

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for fl in FAILURES:
        print("  -", fl)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT. In the leaf-by-leaf measure, matter in the kernel changes G only through
the ratio gamma of its leaf and advance stiffnesses, as G_T/G = 2 sqrt(gamma)/(1+gamma).
Isotropic matter leaves G exactly unchanged; any matter leaves it unchanged at first
order. Through OS, vacuum energy leaves it exactly unchanged, and ordinary matter
shifts it by -(rho+p)^2/(8 sigma^2) -- a medium effect suppressed by the square of
(density / Planck density). Corollary 34k.2 holds in the leaf-by-leaf measure to
first order, with that second-order correction.
""")
sys.exit(1 if FAILURES else 0)
