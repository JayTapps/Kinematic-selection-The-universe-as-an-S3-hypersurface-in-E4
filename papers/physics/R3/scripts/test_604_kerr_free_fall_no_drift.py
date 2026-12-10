#!/usr/bin/env python3
"""
test_604 -- IN KERR, THE ZERO-ANGULAR-MOMENTUM CONGRUENCE FALLING FROM REST AT INFINITY HAS NO MERIDIONAL DRIFT AT ANY
            ORDER IN THE SPIN; THE O(J^2) DRIFT OF DERIVATION SECTION 32 COMES FROM A METRIC TRUNCATED AT O(J)

For R3 (notes and FINDINGS F5). This script checks the source of R3's main claim; it gates no draft.

The claim examined (derivation section 32, Proposition 33.5, Corollary 33.6; Paper 7 section 3.3): in the slow-rotation
exterior ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2 - (4J/r) sin^2(theta) dt dphi, f = 1 - 2M/r, the Hamilton-Jacobi
function S = -E t + W(r, theta) with zero angular momentum has W = W0(r) + J^2 W2 + O(J^4), W2 = -2 E^2 sin^2(theta) I(r),
I' = 1/(f^2 r^4 sqrt(E^2 - f)); "the meridional drift is u_theta = -d_theta S = 2 E^2 J^2 sin(2 theta) I(r)", and "the
tensor content is sourced by the meridional drift".

Conventions. G = c = 1. Boyer-Lindquist Kerr with rho^2 = r^2 + a^2 cos^2(theta), Delta = r^2 - 2 M r + a^2, angular
momentum J = M a. Exact symbolic arithmetic.

PRE-REGISTERED:
  P1 [OS] (control) The Kerr inverse metric g^{ab} (written out in closed form) is the inverse of the BL metric, exactly.
     At a = 0 the Hamilton-Jacobi equation g^{ab} dS dS = -1 with S = t + W(r), u = -dS, gives W'^2 = (1 - f)/f^2 (the
     Painleve-Gullstrand free fall, E = -u_t = 1, future-directed; W' > 0 is the ingoing branch).
  P2 [OS] For Kerr with E = 1 and L = 0, rho^2 (g^{ab} dS_a dS_b + 1) = Delta W_r^2 + W_theta^2 - [(r^2 + a^2)^2/Delta -
     r^2 - a^2] identically, for any W(r, theta). The bracket does not depend on theta, so W = W(r) with
     Delta W_r^2 = (r^2 + a^2)^2/Delta - r^2 - a^2 solves the equation exactly: u_theta = 0 at every order in a. (Carter's
     constant Q = 0.)
  P3 [OS] For the truncated metric of section 32, with E = 1 and L = 0, the O(J^2) part of g^{ab} dS dS + 1, with
     W = W0(r) + J^2 W2(r, theta), contains a theta-dependent source: the coefficient of J^2 in g^{tt} is
     +4 sin^2(theta)/(f^2 r^4) (theta-dependent), so W2 must depend on theta; and W2 = -2 sin^2(theta) I(r) with
     I' = 1/(f^2 r^4 sqrt(1 - f)) solves the O(J^2) equation (the corpus's result is reproduced).
  P4 [OS] The truncated metric is not Kerr at O(a^2): with J = M a, Kerr's metric minus the truncated metric is O(a^2)
     and nonzero in g_tt, g_rr, g_thth and g_phph (each O(a^2) coefficient computed and required to be nonzero).
  P5 [OS] With those O(a^2) terms restored (Kerr), the theta-dependent O(a^2) source of P3 is cancelled: the O(a^2) part
     of rho^2 (g^{ab} dS dS + 1) for W = W0(r) is a function of r alone.

Re-posed checks (first run, 2 November 2026): P3's first check was registered with the coefficient -4 sin^2/(f^2 r^4)
and failed: the computed coefficient is +4 sin^2(theta)/(f^2 r^4). The registered sign was this script's own error
(g^tt = g_phph/(g_tt g_phph - g_tphi^2) = -(1/f)(1 + 4 J^2 sin^2/(f r^4))^-1, whose J^2 term is positive). The property
the check exists for, theta-dependence, holds in both runs; the corpus's W2 is reproduced exactly in both.

Edit (9 November 2026): the congruence is written S = t + W with u = -dS, which is future-directed (E = -u_t = 1); it
was S = -t + W, which with u = -dS is past-directed. The Hamilton-Jacobi equation is quadratic in dS and L = 0, so no
check depends on the sign; rerun.
"""
import sys
import time
import sympy as sp

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


r, th, M, a, J = sp.symbols("r theta M a J", positive=True)
s, c = sp.sin(th), sp.cos(th)
rho2 = r ** 2 + a ** 2 * c ** 2
Dl = r ** 2 - 2 * M * r + a ** 2
g = sp.zeros(4)                                   # (t, r, theta, phi)
g[0, 0] = -(1 - 2 * M * r / rho2)
g[0, 3] = g[3, 0] = -2 * M * a * r * s ** 2 / rho2
g[1, 1] = rho2 / Dl
g[2, 2] = rho2
g[3, 3] = (r ** 2 + a ** 2 + 2 * M * a ** 2 * r * s ** 2 / rho2) * s ** 2
gi = sp.zeros(4)
gi[0, 0] = -((r ** 2 + a ** 2) ** 2 - a ** 2 * Dl * s ** 2) / (rho2 * Dl)
gi[0, 3] = gi[3, 0] = -2 * M * a * r / (rho2 * Dl)
gi[1, 1] = Dl / rho2
gi[2, 2] = 1 / rho2
gi[3, 3] = (Dl - a ** 2 * s ** 2) / (rho2 * Dl * s ** 2)

W = sp.Function("W")(r, th)
dS = [1, sp.diff(W, r), sp.diff(W, th), 0]        # S = t + W, u = -dS: E = -u_t = 1, L = 0


def hj(ginv):
    return sum(ginv[i, j] * dS[i] * dS[j] for i in range(4) for j in range(4)) + 1


# ------------------------------------------------------------------------------------------------- P1
print("P1  [OS] control: the Kerr inverse metric; Painleve-Gullstrand at a = 0")
ok_inv = sp.simplify(g * gi - sp.eye(4)) == sp.zeros(4)
f = 1 - 2 * M / r
Wr = sp.Function("w")(r)
hj0 = hj(gi.subs(a, 0)).subs(W, Wr).doit()
sol = sp.solve(sp.Eq(sp.simplify(hj0), 0), sp.diff(Wr, r) ** 2)
ok_pg = len(sol) == 1 and sp.simplify(sol[0] - (1 - f) / f ** 2) == 0 if sol else False
if not sol:
    expr = sp.simplify(hj0.subs(sp.diff(Wr, r), sp.sqrt((1 - f) / f ** 2)))
    ok_pg = expr == 0
check("g g^-1 = 1 exactly; a = 0: W'^2 = (1 - f)/f^2", ok_inv and ok_pg)

# ------------------------------------------------------------------------------------------------- P2
print("P2  [OS] Kerr, E = 1, L = 0: the equation separates with no theta dependence")
lhs = sp.simplify(rho2 * hj(gi))
rhs = Dl * sp.diff(W, r) ** 2 + sp.diff(W, th) ** 2 - ((r ** 2 + a ** 2) ** 2 / Dl - r ** 2 - a ** 2)
ok_sep = sp.simplify(lhs - rhs) == 0
bracket = (r ** 2 + a ** 2) ** 2 / Dl - r ** 2 - a ** 2
ok_free = sp.diff(bracket, th) == 0
check("rho^2 (g^ab dS dS + 1) = Delta W_r^2 + W_th^2 - [(r^2+a^2)^2/Delta - r^2 - a^2]; bracket theta-free",
      ok_sep and ok_free)

# ------------------------------------------------------------------------------------------------- P3
print("P3  [OS] the truncated metric of section 32: a theta-dependent O(J^2) source, and the corpus's W2")
gT = sp.zeros(4)
gT[0, 0] = -f
gT[1, 1] = 1 / f
gT[2, 2] = r ** 2
gT[3, 3] = r ** 2 * s ** 2
gT[0, 3] = gT[3, 0] = -2 * J * s ** 2 / r
giT = sp.simplify(gT.inv())
gtt2 = sp.simplify(sp.series(giT[0, 0], J, 0, 3).removeO().coeff(J, 2))
ok_src = sp.simplify(gtt2 - 4 * s ** 2 / (f ** 2 * r ** 4)) == 0 and sp.diff(gtt2, th) != 0
W0 = sp.Function("W0")(r)
Ifun = sp.Function("I")(r)
W2c = -2 * s ** 2 * Ifun
Wtrial = W0 + J ** 2 * W2c
dST = [-1, sp.diff(Wtrial, r), sp.diff(Wtrial, th), 0]
hjT = sum(giT[i, j] * dST[i] * dST[j] for i in range(4) for j in range(4)) + 1
hjT2 = sp.series(hjT, J, 0, 3).removeO()
o0 = sp.simplify(hjT2.coeff(J, 0))
o2 = sp.simplify(hjT2.coeff(J, 2))
W0p = sp.sqrt(1 - f) / f
o2s = sp.simplify(o2.subs(sp.diff(W0, r), W0p).subs(sp.diff(Ifun, r), 1 / (f ** 2 * r ** 4 * sp.sqrt(1 - f))))
ok_o0 = sp.simplify(o0.subs(sp.diff(W0, r), W0p)) == 0
check("coefficient of J^2 in g^tt is +4 sin^2/(f^2 r^4): theta-dependent", ok_src, f"J^2 coeff = {gtt2}")
check("W = W0 + J^2 (-2 sin^2 I), I' = 1/(f^2 r^4 sqrt(1-f)) solves the O(J^0) and O(J^2) equations", ok_o0 and o2s == 0,
      f"O(J^2) residual = {o2s}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [OS] the truncated metric is not Kerr at O(a^2)")
gK2 = g.applyfunc(lambda e: sp.series(e, a, 0, 3).removeO())
gTa = gT.subs(J, M * a)
diff2 = (gK2 - gTa).applyfunc(sp.simplify)
coeffs = {nm: sp.simplify(diff2[i, i].coeff(a, 2)) for nm, i in (("g_tt", 0), ("g_rr", 1), ("g_thth", 2), ("g_phph", 3))}
ok_lin = all(sp.simplify(diff2[i, j].coeff(a, 1)) == 0 and sp.simplify(diff2[i, j].coeff(a, 0)) == 0
             for i in range(4) for j in range(4))
ok_nz = all(v != 0 for v in coeffs.values())
check("Kerr - truncated = O(a^2), nonzero in g_tt, g_rr, g_thth, g_phph", ok_lin and ok_nz,
      "; ".join(f"{k}: {sp.factor(v)}" for k, v in coeffs.items()))

# ------------------------------------------------------------------------------------------------- P5
print("P5  [OS] Kerr's O(a^2) terms cancel the theta-dependent source")
W0K = sp.Function("W0")(r)
dSK = [-1, sp.diff(W0K, r), 0, 0]
hjK = sp.simplify(rho2 * (sum(gi[i, j] * dSK[i] * dSK[j] for i in range(4) for j in range(4)) + 1))
hjK2 = sp.series(hjK, a, 0, 3).removeO()
ok_r = all(sp.simplify(sp.diff(hjK2.coeff(a, k), th)) == 0 for k in (0, 1, 2))
check("the O(a^0..a^2) parts of rho^2 (g^ab dS dS + 1) with W = W0(r) are theta-free", ok_r)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_604: FAILURES:", FAILURES)
    sys.exit(1)
print("test_604: ALL PASS")
