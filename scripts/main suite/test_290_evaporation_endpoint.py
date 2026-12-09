#!/usr/bin/env python3
"""
test_290 -- WHERE EVAPORATION MEETS THE CEILING

Write-up: KS_extensions_writeup_oct26.md, F8.

THE QUESTION. The ER=EPR note says that at M = 0 "the two sheets merge smoothly into uncurved
space". What does the Flamm leaf do as M -> 0, and where does the ceiling come in?

PRE-REGISTERED (Planck units, Lambda = sqrt(6 pi), canon):
  P1 [E4] the vertex curvature 1/(4M) diverges as M -> 0: the family reaches a singular member,
          outside Section 35a's smooth-family argument.
  P2 [E4] at fixed areal radius rho > 2M the sheet's height Z = 2 sqrt(2M(rho - 2M)) -> 0: both
          sheets flatten onto Z = 0, a folded double plane, not an embedded leaf.
  P3 [E4/OS] the vertex curvature reaches the cutoff Lambda at M_end = 1/(4 Lambda) = 0.0576 m_P,
          where the Hawking temperature 1/(8 pi M) is Lambda/(2 pi): the ceiling sets the end.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


M, Z, rho = sp.symbols('M Z rho', positive=True)
kappa = sp.diff(2 * M + Z ** 2 / (8 * M), Z, 2).subs(Z, 0)
check("P1 [E4] vertex curvature 1/(4M) diverges as M -> 0", kappa == 1 / (4 * M) and sp.limit(kappa, M, 0, '+') == sp.oo)
height = 2 * sp.sqrt(2 * M * (rho - 2 * M))
check("P2 [E4] at fixed rho the sheet height -> 0: the sheets fold onto Z = 0", sp.limit(height, M, 0, '+') == 0)
Lam = sp.sqrt(6 * sp.pi)
Mend = sp.solve(sp.Eq(1 / (4 * M), Lam), M)[0]
T = 1 / (8 * sp.pi * Mend)
check("P3 [E4/OS] M_end = 1/(4 Lambda) = 0.0576 m_P, with T = Lambda/(2 pi) there",
      sp.simplify(Mend - 1 / (4 * Lam)) == 0 and abs(float(Mend) - 0.0576) < 5e-4 and sp.simplify(T - Lam / (2 * sp.pi)) == 0,
      f"M_end = {float(Mend):.5f}")

print(f"\ntest_290: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
