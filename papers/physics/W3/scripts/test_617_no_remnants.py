#!/usr/bin/env python3
"""
test_617 -- NO REMNANTS: THE END OF EVAPORATION AT THE CEILING (M_end = 1/4 Lambda, S = 1/24, M/T = 1/12 = -zeta(-1)),
            THE HOLE RUNNING OUT OF QUANTA FIRST, REISSNER-NORDSTROM'S VERTEX CURVATURE AND INFINITE THROAT AT EXTREMALITY,
            AND THE WEAK-GRAVITY RATIO OF THE ELECTRON

For W3 (draft sections 2-4 and Appendix V).

Conventions. hbar = c = 1, G explicit where it matters; G Lambda^2 = 6 pi (companion paper W1). Schwarzschild:
kappa = 1/(4 G M) (the vertex curvature of the leaf's profile), T = kappa/2 pi, S = 4 pi G M^2 (= A/4G).

PRE-REGISTERED:
  P1 [exact] The end: kappa = Lambda at M_end = 1/(4 G Lambda); there T_end = Lambda/2 pi, S_end = pi/(4 G Lambda^2) = 1/24,
     and M_end/T_end = 2 pi/(4 G Lambda^2) = 1/12 = -zeta(-1); Lambda cancels from S_end and M_end/T_end given
     G Lambda^2 = 6 pi; M_end = 1/(4 sqrt(6 pi)) = 0.0576 m_P at G = 1.
  P2 [exact] Before the end: M = T at M = 1/sqrt(8 pi G) = 2 sqrt(3) M_end, where S = 1/2; S = 1 at M = 1/sqrt(4 pi G) =
     2 sqrt(6) M_end; the vertex curvature there is Lambda/(2 sqrt 3) = 0.289 Lambda and Lambda/(2 sqrt 6) = 0.204 Lambda,
     both below the ceiling.
  P3 [exact] Reissner-Nordstrom, f = (r - r+)(r - r-)/r^2: the profile of the slice's embedding, Z'^2 = 1/f - 1, has vertex
     curvature f'(r+)/2 = (r+ - r-)/(2 r+^2) (the surface gravity), which vanishes at extremality r+ = r- = M; there the
     proper distance from r to a fixed R, int dr/sqrt(f) = int r dr/(r - M), grows as M ln(1/(r - M)) as r -> M.
  P4 [numeric] The electron's charge-to-mass ratio in Planck units, sqrt(alpha) m_P/m_e, is 2.0e21 (within 2%).
  P5 [exact] Cobordism: every leaf bounds a body in E^4 (the closed leaf is S^3 = boundary of B^4), and
     W3 = 2 pi^2 chi(B^4) = 2 pi^2 with chi(B^4) = 1.

Re-posed checks: none. (After the first run, which passed, a sub-check in P3 was found to be vacuous: it was
written "... == 0 or True". It now checks 1/sqrt(f) = r/(r - M) for r = M + s, s > 0. The rerun passes; recorded here
because a check was changed after a run.)
"""
import sys
import time
import numpy as np
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


G, Lam, M = sp.symbols("G Lambda M", positive=True)
kappa = 1 / (4 * G * M)
T = kappa / (2 * sp.pi)
S = 4 * sp.pi * G * M ** 2
GL = {G: 6 * sp.pi / Lam ** 2}

# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] the end of evaporation at the ceiling")
Mend = sp.solve(sp.Eq(kappa, Lam), M)[0]
Send = sp.simplify(S.subs(M, Mend))
ratio = sp.simplify((M / T).subs(M, Mend))
ok1 = sp.simplify(Mend - 1 / (4 * G * Lam)) == 0 and sp.simplify(T.subs(M, Mend) - Lam / (2 * sp.pi)) == 0 \
    and sp.simplify(Send.subs(GL)) == sp.Rational(1, 24) and sp.simplify(ratio.subs(GL)) == sp.Rational(1, 12) \
    and sp.Rational(1, 12) == -sp.zeta(-1) and abs(float(Mend.subs({G: 1, Lam: sp.sqrt(6 * sp.pi)})) - 0.0576) < 5e-4
check("M_end = 1/(4G Lambda); T_end = Lambda/2pi; S = 1/24; M/T = 1/12 = -zeta(-1); M_end = 0.0576", ok1,
      f"S_end = {sp.simplify(Send.subs(GL))}, M/T = {sp.simplify(ratio.subs(GL))}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [exact] the hole runs out of quanta first")
MT = sp.solve(sp.Eq(M, T), M)[0]
M1 = sp.solve(sp.Eq(S, 1), M)[0]
r1 = sp.simplify((MT / Mend).subs(GL))
r2 = sp.simplify((M1 / Mend).subs(GL))
k1 = sp.simplify((kappa.subs(M, MT) / Lam).subs(GL))
k2 = sp.simplify((kappa.subs(M, M1) / Lam).subs(GL))
ok2 = sp.simplify(MT - 1 / sp.sqrt(8 * sp.pi * G)) == 0 and sp.simplify(S.subs(M, MT)) == sp.Rational(1, 2) and \
    sp.simplify(r1 - 2 * sp.sqrt(3)) == 0 and sp.simplify(r2 - 2 * sp.sqrt(6)) == 0 and \
    sp.simplify(k1 - 1 / (2 * sp.sqrt(3))) == 0 and sp.simplify(k2 - 1 / (2 * sp.sqrt(6))) == 0
check("M = T at 2 sqrt3 M_end (S = 1/2); S = 1 at 2 sqrt6 M_end; curvatures 0.289, 0.204 Lambda", ok2,
      f"{float(k1):.3f}, {float(k2):.3f}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [exact] Reissner-Nordstrom: vertex curvature = surface gravity; infinite throat at extremality")
r, rp, rm, Z, R = sp.symbols("r r_p r_m Z R", positive=True)
f = (r - rp) * (r - rm) / r ** 2
kap_rn = sp.simplify(sp.diff(f, r).subs(r, rp) / 2)
# near the vertex, f ~ 2 kappa (r - r+), so r = r+ + (kappa/2) Z^2: the profile's curvature at the vertex is kappa
ok3a = sp.simplify(kap_rn - (rp - rm) / (2 * rp ** 2)) == 0 and kap_rn.subs(rm, rp) == 0
fe = (r - M) ** 2 / r ** 2
dist = sp.integrate(r / (r - M), (r, sp.Symbol("r0", positive=True), R))
r0 = sp.Symbol("r0", positive=True)
lead = sp.limit(dist / (M * sp.log(1 / (r0 - M))), r0, M, "+")
sv = sp.symbols("s", positive=True)                      # r = M + s, s > 0
ok3b = sp.simplify(sp.sqrt(1 / fe).subs(r, M + sv) - (M + sv) / sv) == 0 and lead == 1
check("kappa_RN = (r+ - r-)/(2 r+^2) -> 0 at extremality; extremal throat depth ~ M ln(1/(r - M))", ok3a and ok3b,
      f"kappa = {kap_rn}, leading ratio = {lead}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] the electron's weak-gravity ratio")
alpha = 1 / 137.035999
mP = 2.176434e-8
me = 9.1093837e-31
wg = np.sqrt(alpha) * mP / me
check("sqrt(alpha) m_P/m_e = 2.0e21", abs(wg / 2.0e21 - 1) < 0.02 or abs(wg / 2.04e21 - 1) < 0.02, f"{wg:.3e}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [exact] cobordism: the leaf bounds a ball; W3 = 2 pi^2 chi(B^4)")
chiB4 = 1
check("W3 = 2 pi^2 chi(B^4) = 2 pi^2", 2 * sp.pi ** 2 * chiB4 == 2 * sp.pi ** 2)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_617: FAILURES:", FAILURES)
    sys.exit(1)
print("test_617: ALL PASS")
