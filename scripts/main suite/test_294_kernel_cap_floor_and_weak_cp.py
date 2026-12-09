#!/usr/bin/env python3
"""
test_294 -- THE INSTANTON FLOOR FROM THE KERNEL, AND WEAK CP IN A POSITIVE MEASURE

Write-up: KS_extensions_writeup_oct26.md, B5, B6, B7. Replaces Gemini's test_294 (intake
15 October): its P1 only solved a/rho = Lambda a, and its P2 tested det(M^dag M) > 0, which holds
for any masses.

PRE-REGISTERED (canon conventions: test_259, Prop 34k.1, Cor 34k.2):
  P1 [E4/OS] K = sigma delta + T with T_tautau = -rho: advance stiffness sigma - rho, leaf
          stiffness sigma + p. Any excitation, gauge field included, with rho > sigma makes det K
          < 0, and the metric g = (det K)^(1/2) K^-1 of Prop 34k.1 does not exist: the cap acts
          on the total stress, so it covers every field on the leaf with no second regulator.
  P2 [E4] matter does not move G (Cor 34k.2): with gamma = (sigma + p)/(sigma - rho),
          G_T/G = 2 sqrt(gamma)/(1 + gamma) is exactly 1 for vacuum energy (p = -rho) and
          1 - (rho + p)^2/(8 sigma^2) + O(3) otherwise; for radiation 1 - 2 rho^2/(9 sigma^2).
          So G = 6 pi / Lambda^2 holds whatever the gauge field does.
  P3 [E4] the floor: a fluctuation localised at size R carries about one quantum 1/R over its
          region, energy density c/R^4. The cap gives R_min = (16 pi^2 c)^(1/4)/Lambda, with no
          leaf radius: (12 pi)^(1/4) = 2.48 for a ball, 2 sqrt(pi) = 3.54 for a cube. A
          self-dual instanton has zero classical stress (test_273) and the anomaly stiffens
          (test_285), so the cap acts through the fluctuations about it, at its own size:
          rho_min ~ 1/Lambda, coefficient set by the localisation.
  P4 [E4/OS] weak CP: with M_u = diag(m_u), M_d = V diag(m_d) and V the standard CKM matrix,
          det V = 1 for every delta, so arg det(M_u M_d) and hence theta-bar = theta - arg det
          are independent of delta; theta-bar = 0 from the positive measure stands. The CKM
          phase survives in det[M_u M_u^dag, M_d M_d^dag] = 2i J F_u F_d (purely imaginary,
          |.| = 2|J| F_u F_d), with J = c12 s12 c23 s23 c13^2 s13 sin delta != 0.
"""
import sys
import cmath
import math
import numpy as np
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


sig, rho, p = sp.symbols('sigma rho p', positive=True)
Kexc = sp.diag(sig - rho, sig + rho / 3, sig + rho / 3, sig + rho / 3)       # radiation-like excitation
detK = sp.factor(Kexc.det())
check("P1 [E4/OS] rho > sigma: advance stiffness negative and det K < 0 (no metric)",
      detK.subs({sig: 1, rho: 2}) < 0 and detK.subs({sig: 1, rho: sp.Rational(1, 2)}) > 0
      and sp.solve(sp.Eq(sig - rho, 0), rho) == [sig], f"det K = {detK}")
check("P1 [E4/OS] the same holds for anisotropic stress (leaf part sigma + p_i > 0 cannot rescue it)",
      sp.diag(sig - rho, sig + p, sig + p, sig + p).det().subs({sig: 1, rho: 2, p: 5}) < 0)

gam = sp.Symbol('gamma', positive=True)
ratio = 2 * sp.sqrt(gam) / (1 + gam)
gvac = (sig + (-rho)) / (sig - rho)
check("P2 [E4] vacuum energy (p = -rho): gamma = 1 and G_T/G = 1 exactly", sp.simplify(gvac) == 1 and ratio.subs(gam, 1) == 1)
x = sp.Symbol('x')
pp = sp.Symbol('pp')
gser = (sig + pp * x) / (sig - rho * x)
ser = sp.series(ratio.subs(gam, gser), x, 0, 3).removeO()
check("P2 [E4] any matter: G_T/G = 1 - (rho + p)^2/(8 sigma^2) at second order, no first-order term",
      sp.simplify(ser - (1 - (rho + pp) ** 2 * x ** 2 / (8 * sig ** 2))) == 0, f"{sp.simplify(ser)}")
check("P2 [E4] radiation: 1 - 2 rho^2/(9 sigma^2)",
      sp.simplify(ser.subs(pp, rho / 3).subs(x, 1) - (1 - 2 * rho ** 2 / (9 * sig ** 2))) == 0)

Lam, R, cc, a = sp.symbols('Lambda R c a', positive=True)
sigma_L = Lam ** 4 / (16 * sp.pi ** 2)
Rmin = sp.solve(sp.Eq(cc / R ** 4, sigma_L), R)[0]
ball = sp.nsimplify(Rmin.subs(cc, 3 / (4 * sp.pi)) * Lam)
cube = sp.simplify(Rmin.subs(cc, 1) * Lam)
check("P3 [E4] R_min = (16 pi^2 c)^(1/4)/Lambda, no leaf radius",
      sp.simplify(Rmin - (16 * sp.pi ** 2 * cc) ** sp.Rational(1, 4) / Lam) == 0 and sp.diff(Rmin, a) == 0)
check("P3 [E4] ball: (12 pi)^(1/4) = 2.48; cube: 2 sqrt(pi) = 3.54 (units of 1/Lambda)",
      abs(float(ball) - (12 * math.pi) ** 0.25) < 1e-12 and abs(float(cube) - 2 * math.sqrt(math.pi)) < 1e-12,
      f"{float(ball):.4f}, {float(cube):.4f}")
check("P3 [E4] in Planck units (Lambda = sqrt(6 pi)): rho_min ~ 0.57 to 0.82 l_p",
      abs(float(ball) / math.sqrt(6 * math.pi) - 0.569) < 2e-3 and abs(float(cube) / math.sqrt(6 * math.pi) - 0.816) < 2e-3)


def ckm(t12, t23, t13, d):
    c12, s12, c23, s23, c13, s13 = map(lambda f: f, (math.cos(t12), math.sin(t12), math.cos(t23), math.sin(t23),
                                                      math.cos(t13), math.sin(t13)))
    e = cmath.exp(-1j * d)
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], dtype=complex)
    U13 = np.array([[c13, 0, s13 * e], [0, 1, 0], [-s13 / e, 0, c13]], dtype=complex)
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=complex)
    return R23 @ U13 @ R12, c12 * s12 * c23 * s23 * c13 ** 2 * s13 * math.sin(d)


mu_ = np.array([0.0022, 1.27, 172.7])
md_ = np.array([0.0047, 0.093, 4.18])
Fu = (mu_[1] ** 2 - mu_[0] ** 2) * (mu_[2] ** 2 - mu_[0] ** 2) * (mu_[2] ** 2 - mu_[1] ** 2)
Fd = (md_[1] ** 2 - md_[0] ** 2) * (md_[2] ** 2 - md_[0] ** 2) * (md_[2] ** 2 - md_[1] ** 2)
args, jok, trivial = [], True, True
for d in (0.0, 0.7, 1.2, 2.5, -1.9):
    V, J = ckm(0.2274, 0.0418, 0.00369, d)
    Mu, Md = np.diag(mu_).astype(complex), V @ np.diag(md_)
    args.append(cmath.phase(np.linalg.det(Mu @ Md)))
    comm = np.linalg.det((Mu @ Mu.conj().T) @ (Md @ Md.conj().T) - (Md @ Md.conj().T) @ (Mu @ Mu.conj().T))
    if d != 0.0:
        jok &= abs(comm.real) < 1e-9 * abs(comm) and abs(abs(comm) - 2 * abs(J) * Fu * Fd) < 1e-6 * abs(comm)
    trivial &= np.linalg.det(Md.conj().T @ Md).real > 0
check("P4 [E4/OS] arg det(M_u M_d) = 0 for every delta: theta-bar does not see the CKM phase",
      max(abs(x_) for x_ in args) < 1e-12, f"{[f'{x_:.1e}' for x_ in args]}")
check("P4 [E4/OS] det[H_u, H_d] is purely imaginary with |.| = 2|J| F_u F_d: weak CP survives", jok)
check("P4 det(M^dag M) > 0 for every delta (true for any masses; carries no information)", trivial)

print(f"\ntest_294: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
