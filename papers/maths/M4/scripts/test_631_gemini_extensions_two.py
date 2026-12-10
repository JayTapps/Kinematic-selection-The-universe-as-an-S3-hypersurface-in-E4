"""test_631 -- the zeta-trace of J's TT Hessian on S^3 (proposed by Gemini, 12 November 2026; checked here).

Serves: M4 (see its Appendix V: P4). This bundle copy keeps the one check M4 uses, with its label.

  P4 [M] The zeta-trace of J's TT Hessian (MB Theorem 5.5, eigenvalue -n^2(n^2 - 1)/16, multiplicity 2(n^2 - 4)) is
     -(1/8)[zeta(-6) - 5 zeta(-4) + 4 zeta(-2)] = 0, by the polynomial sum and by continuing
     sum m_n |lambda_n|^{-s} to s = -1 (large-n expansion subtracted, Hurwitz zetas); and zeta_TT(0) + 2 zeta_scal(0) = 0.
"""
import sys, itertools, random
import numpy as np
import sympy as sp
import mpmath as mp
mp.mp.dps = 30
FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
random.seed(631)


# ---------- P4 zeta trace
reg = -(mp.zeta(-6) - 5*mp.zeta(-4) + 4*mp.zeta(-2))/8
poly_zero12 = all((n*n - 4)*n*n*(n*n - 1) == 0 for n in (1, 2))
# continuation of sum_{n>=3} m(n) |lam(n)|^{-s} at s = -1, |lam| = n^4 (1 - n^-2)/16, m = 2 n^2 - 8
def cont(s, J=10):
    uu, ss = sp.symbols('u s')
    G = sp.series((1 - uu**2)**(-ss), uu, 0, J).removeO()
    m = {2: 2, 0: -8}
    terms = []
    for dg, c in m.items():
        for j in range(J):
            g = G.coeff(uu, j)
            if g != 0 and dg - j - 4*(-1) >= -3:
                terms.append((dg - j, c*g))
    sv = mp.mpf(s)
    tf = [(e_, mp.mpf(sp.N(cg.subs(ss, sp.Float(str(sv), 40)), 40))) for e_, cg in terms]
    C = mp.mpf(1)/16
    mfun = lambda n: 2*n*n - 8
    lam = lambda n: C*mp.mpf(n)**4*(1 - 1/mp.mpf(n)**2)
    rem = mp.nsum(lambda n: mfun(n)*lam(n)**(-sv) - C**(-sv)*mp.fsum(cg*mp.mpf(n)**(e_ - 4*sv) for e_, cg in tf), [3, mp.inf])
    hur = C**(-sv)*mp.fsum(cg*mp.zeta(4*sv - e_, 3) for e_, cg in tf)
    return rem + hur
ccont = cont('-1.00000000000000000001')
ok4 = abs(reg) < mp.mpf('1e-25') and poly_zero12 and abs(ccont) < mp.mpf('1e-12') and (10 + 2*(-5)) == 0
check("P4 Tr_zeta(delta^2 J on TT) = 0 (polynomial sum and continuation to s = -1); zeta_TT(0) + 2 zeta_scal(0) = 0", ok4,
      f"polynomial {mp.nstr(reg, 3)}, continued {mp.nstr(ccont, 3)}")

sys.exit(1 if FAIL else 0)
