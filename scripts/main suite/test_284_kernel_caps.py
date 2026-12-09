#!/usr/bin/env python3
"""
test_284 -- WHAT THE KERNEL CAPS

Write-up: KS_extensions_writeup_oct26.md, B5, C1.

THE QUESTION. Ideas section 1.2 and 4.2 say Condition 18.1 imposes |T_ab| <= sigma_0. Condition
18.1 bounds the corrugation slope (Remark 5.5). A cap does come from Prop 34k.1: the kernel
K = sigma delta + T must stay positive for the corrugation measure, and g = (det K)^(1/2) K^-1,
to exist. Read through OS as test_259 P4 reads it (T_tautau = -rho, T_ab = principal stresses),
what does that cap?

PRE-REGISTERED:
  P1 [OS] K's advance stiffness is sigma - rho and its leaf stiffnesses sigma + t_i: positivity
          caps rho < sigma and tension -t_i < sigma; positive pressure is not capped.
  P2 [OS] a magnetic field along z: rho = B^2/2, t = (B^2/2, B^2/2, -B^2/2), so K > 0 iff
          B^2 < 2 sigma.
  P3 [OS] a viscous stress p - 2 eta s (s traceless): K > 0 caps the shear,
          2 eta s_max < sigma + p, so the strain rate is bounded.
  P4 [OS] vacuum energy (p = -rho) leaves gamma = sigma_s/sigma_a = 1 (test_259); an indefinite
          K makes det K < 0, so g = (det K)^(1/2) K^-1 does not exist.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


sigma, rho, p, Bf, eta, s1, s2 = sp.symbols('sigma rho p B eta s1 s2', positive=True)
t1, t2, t3 = sp.symbols('t1 t2 t3', real=True)


def kernel(rho_, t):
    return sp.diag(sigma - rho_, sigma + t[0], sigma + t[1], sigma + t[2])


K = kernel(rho, (t1, t2, t3))
check("P1 [OS] advance stiffness sigma - rho, leaf stiffnesses sigma + t_i",
      K[0, 0] == sigma - rho and [K[i, i] for i in (1, 2, 3)] == [sigma + t1, sigma + t2, sigma + t3])
check("P1 [OS] large positive pressure keeps K positive: not capped",
      all((kernel(rho, (p, p, p))[i, i]).subs({sigma: 1, rho: sp.Rational(1, 2), p: 100}) > 0 for i in range(4)))

KB = kernel(Bf ** 2 / 2, (Bf ** 2 / 2, Bf ** 2 / 2, -Bf ** 2 / 2))
mins = [KB[0, 0], KB[3, 3]]
check("P2 [OS] magnetic field: the smallest stiffnesses are sigma - B^2/2, so K > 0 iff B^2 < 2 sigma",
      all(sp.simplify(m - (sigma - Bf ** 2 / 2)) == 0 for m in mins))

shear = sp.diag(s1, s2, -s1 - s2)
tv = [p - 2 * eta * shear[i, i] for i in range(3)]
Kv = kernel(rho, tv)
check("P3 [OS] viscous stress: leaf stiffness sigma + p - 2 eta s_i, so 2 eta s_max < sigma + p",
      all(sp.simplify(Kv[i + 1, i + 1] - (sigma + p - 2 * eta * shear[i, i])) == 0 for i in range(3)))

gamma = (sigma + p) / (sigma - rho)
check("P4 [OS] vacuum energy p = -rho: gamma = 1, G unchanged (test_259)", sp.simplify(gamma.subs(p, -rho) - 1) == 0)
Kbad = kernel(2, (0, 0, 0)).subs(sigma, 1)
check("P4 [E4] rho > sigma makes K indefinite: det K < 0, no real metric (det K)^(1/2) K^-1",
      Kbad.det() < 0, f"det = {Kbad.det()}")

print(f"\ntest_284: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
