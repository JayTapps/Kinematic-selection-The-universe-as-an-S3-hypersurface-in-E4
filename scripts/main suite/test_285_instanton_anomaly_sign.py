#!/usr/bin/env python3
"""
test_285 -- DOES THE TRACE ANOMALY SOFTEN OR STIFFEN THE KERNEL AT AN INSTANTON CORE?

Write-up: KS_extensions_writeup_oct26.md, B6 (Gemini's Route A).

THE QUESTION. Gemini (15 October) puts the one-loop anomalous stress of a self-dual instanton into
canon's kernel with the sign that softens it, and gets rho_min = (11 N_c/9 pi^2)^(1/4) l_p. Which
sign does the Euclidean effective action give in test_259's convention (vacuum: T_tautau = -rho)?

THE MODEL. One loop, a covariantly constant field as the local model:
L_E = I/(4 g_eff^2), with I = F_mn F_mn >= 0 and 1/g_eff^2 = 1/g^2 + (b/32 pi^2) ln(I/mu^4),
b = 11 N/3 > 0 (asymptotic freedom: the coupling weakens at strong field). Stress
T_mn = (2/sqrt g) dS/dg^mn = 4 L'(I) F_ma F_na - delta_mn L.

PRE-REGISTERED:
  P1 [E4] the convention: a constant L = V0 gives T = -V0 delta, so T_tautau = -rho, as in test_259.
  P2 [E4] the classical L = I/4g^2 is traceless; with L = c I + d I ln(I/mu^4) the trace is 4 d I.
  P3 [E4] for a self-dual field F_ma F_na = (I/4) delta_mn, so the one-loop stress is exactly
          isotropic, T = d I delta.
  P4 [E4/OS] asymptotic freedom gives d = b/(128 pi^2) > 0, so T_tautau = d I > 0: the anomalous
          energy density is negative and the advance stiffness becomes sigma + d I. The kernel is
          stiffened, not softened, and Route A gives no floor in this convention.
  P5 the Minkowski-form trace (beta/2g^3) F^2, beta = -b g^3/16 pi^2, is -(b/32 pi^2) F^2: the
          sign Gemini used, opposite to the Euclidean trace 4 d I = +(b/32 pi^2) I.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


I, c, d, mu, V0, g, b, sigma = sp.symbols('I c d mu V0 g b sigma', positive=True)


def trace_of(L):
    return sp.simplify(4 * sp.diff(L, I) * I - 4 * L)


check("P1 [E4] constant Lagrangian V0: T = -V0 delta, so T_tautau = -rho (test_259's convention)",
      sp.simplify(4 * sp.diff(V0, I) * I - V0 - (-V0)) == 0)
check("P2 [E4] classical I/(4 g^2) is traceless", trace_of(I / (4 * g ** 2)) == 0)
check("P2 [E4] c I + d I ln(I/mu^4) has trace 4 d I", sp.simplify(trace_of(c * I + d * I * sp.log(I / mu ** 4)) - 4 * d * I) == 0)

Bv = sp.symbols('B1:4', real=True)
F = sp.zeros(4, 4)
for i in range(3):
    F[3, i], F[i, 3] = Bv[i], -Bv[i]
    for j in range(3):
        F[i, j] = sum(sp.LeviCivita(i, j, k) * Bv[k] for k in range(3))
Isd = sum(F[m, n] ** 2 for m in range(4) for n in range(4))
check("P3 [E4] self-dual: F_ma F_na = (I/4) delta_mn, so T = (L' I - L) delta, isotropic",
      (F * F.T - Isd / 4 * sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4, 4))

Leff = I / 4 * (1 / g ** 2 + b / (32 * sp.pi ** 2) * sp.log(I / mu ** 4))
dval = sp.simplify(I * sp.diff(Leff, I, 2))   # L = c I + d I ln(I/mu^4) gives I L'' = d
iso = sp.simplify(sp.diff(Leff, I) * I - Leff)
check("P4 [E4] asymptotic freedom: d = b/(128 pi^2) > 0 and the isotropic stress is d I",
      sp.simplify(dval - b / (128 * sp.pi ** 2)) == 0 and sp.simplify(iso - dval * I) == 0, f"d = {dval}")
check("P4 [OS] T_tautau = d I > 0: rho_anom = -d I < 0, advance stiffness sigma + d I: stiffened",
      sp.simplify((sigma - (-iso)) - (sigma + dval * I)) == 0 and (dval * I).is_positive)

beta = -b * g ** 3 / (16 * sp.pi ** 2)
check("P5 the Minkowski-form trace (beta/2g^3) F^2 = -(b/32 pi^2) F^2, the negative of the Euclidean 4 d I",
      sp.simplify(beta / (2 * g ** 3) + b / (32 * sp.pi ** 2)) == 0 and sp.simplify(4 * dval - b / (32 * sp.pi ** 2)) == 0)

print(f"\ntest_285: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
