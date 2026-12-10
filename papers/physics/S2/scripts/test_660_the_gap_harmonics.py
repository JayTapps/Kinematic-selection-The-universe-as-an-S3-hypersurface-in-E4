"""test_660 -- what two leaves share is a sum of one-leaf free energies over the harmonics of the doubled gap.

Derivation §99 and §80.4; ledger rows 166 and 167. From Fable's x05 (rh/fable_nov26, 11 November), rewritten.
Euclidean throughout; no reconstruction used.

F(nu) is the leaf's free energy for a scalar of mass nu on the unit leaf (§99; operator -Delta + 1 + nu^2, levels
n^2 + nu^2, degeneracy n^2), R1(nu) = F(nu) + (pi/6) nu^3 its non-volume part, and
I(u) = -(1/2) sum n^2 ln(1 - e^{-2nu}) what two leaves at separation u share (§86.1, read not re-derived).

Claims registered before the run:
 P1. I(u) - u/240 = -(1/2) F(0) + pi^4/(720 u^3) - sum_{k>=1} R1(pi k/u), at u = 0.7, 1, 2, to 1e-12.
     The k = 0 harmonic is the stage operator (-(1/2)F(0) = -zeta(3)/8 pi^2, cell 26.7); each k >= 1 is the leaf with
     mass nu_k = pi k/u, the k-th harmonic of a circle of length 2u.
 P2. §86.4's sigma_3 remainder equals the same tower: -sum_m sigma_3(m) g(m,u) e^{-2 m pi^2/u} = -sum_k R1(pi k/u),
     with g(m,u) = pi^2/(2 m u^2) + 1/(2 m^2 u) + 1/(4 pi^2 m^3).
 P3. The Stefan-Boltzmann term is the volume rung summed over the harmonics: (pi^4/6 u^3) zeta(-3) = pi^4/(720 u^3).
 P4. R1(nu) = pi int_nu^oo t^2/(e^{2 pi t} - 1) dt is a sum over windings w of a great circle (checked at nu = 0.8
     to 1e-25), and at nu_k = pi k/u the (harmonic k, winding w) term is exactly k^3 g(kw, u) e^{-2 pi^2 kw/u}
     (symbolic). So the factor e^{-2 m pi^2/u} collects every pair with kw = m, each weighted k^3: sigma_3(m).
 P5. Per mode the two-leaf correlation is r = e^{-n |du|} (cell 35.3, read not re-derived); it multiplies along the
     advance, r13 = r12 r23, so the partial correlation of the outer leaves given the middle one is zero: I(A;C|B) = 0.
 P6. The middle leaf given both outer ones is a forward factor times a backward factor: the product reproduces the
     conditional mean and variance.
 P7. That variance is 2 sinh(n d1) sinh(n d2)/sinh(n(d1 + d2)), zero at either end.

Exits 0 if every check passes, 1 otherwise.
"""
import sys

import mpmath as mp
import sympy as sp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


def F_direct(nu):
    nu = mp.mpmathify(nu)
    if nu == 0:
        return -mp.zeta(-2, 1, 1)
    q = 1 + 1j*nu
    dZ = (mp.diff(lambda s: mp.zeta(s - 2, q), 0) - 2j*nu*mp.diff(lambda s: mp.zeta(s - 1, q), 0)
          - nu**2*mp.diff(lambda s: mp.zeta(s, q), 0))
    return -mp.re(dZ)


def R1(nu):
    return F_direct(nu) + mp.pi/6*nu**3


def I_shared(u):
    return -mp.nsum(lambda k: k**2*mp.log1p(-mp.exp(-2*k*u)), [1, mp.inf])/2


def g(m, u):
    return mp.pi**2/(2*m*u**2) + 1/(2*m**2*u) + 1/(4*mp.pi**2*m**3)


def sigma3(m):
    return sum(d**3 for d in range(1, m + 1) if m % d == 0)


okP1 = okP2 = True
for u in (mp.mpf('0.7'), mp.mpf(1), mp.mpf(2)):
    tower = sum(R1(mp.pi*k/u) for k in range(1, 7))
    lhs = I_shared(u) - u/240
    rhs = -F_direct(0)/2 + mp.pi**4/(720*u**3) - tower
    series = -sum(sigma3(m)*g(m, u)*mp.exp(-2*m*mp.pi**2/u) for m in range(1, 40))
    print(f"      u = {mp.nstr(u, 3)}: I - u/240 = {mp.nstr(lhs, 18)};  harmonics = {mp.nstr(rhs, 18)}")
    okP1 &= abs(lhs - rhs) < mp.mpf(10)**-12
    okP2 &= abs(series + tower) < mp.mpf(10)**-12
gate("P1 shared information = sum over the gap's harmonics of one-leaf free energies (u = 0.7, 1, 2)", okP1)
gate("P1 the k = 0 harmonic is the stage operator: -(1/2)F(0) = -zeta(3)/8 pi^2",
     abs(-F_direct(0)/2 + mp.zeta(3)/(8*mp.pi**2)) < mp.mpf(10)**-30)
gate("P2 §86.4's sigma_3 remainder = -sum_k R1(pi k/u)", okP2)
gate("P3 the Stefan-Boltzmann term is the volume rung summed over harmonics: (pi^4/6) zeta(-3) = pi^4/720",
     abs(mp.pi**4/6*mp.zeta(-3) - mp.pi**4/720) < mp.mpf(10)**-30)

# P4: R1(nu) = pi int_nu^oo t^2 dt/(e^{2 pi t} - 1) is a sum over windings w of a great circle,
# pi sum_w e^{-2 pi w nu} (nu^2/(2 pi w) + nu/(2 pi^2 w^2) + 1/(4 pi^3 w^3)). At nu_k = pi k/u the (k, w) term is
# exactly k^3 g(kw, u) e^{-2 pi^2 kw/u}: so e^{-2 m pi^2/u} collects every (harmonic k, winding w) with kw = m,
# each weighted k^3, and that sum is sigma_3(m).
nu0 = mp.mpf('0.8')
wind = mp.pi*mp.nsum(lambda w: mp.exp(-2*mp.pi*w*nu0)*(nu0**2/(2*mp.pi*w) + nu0/(2*mp.pi**2*w**2)
                                                       + 1/(4*mp.pi**3*w**3)), [1, mp.inf])
okw = abs(R1(nu0) - wind) < mp.mpf(10)**-25
ks, ws, us = sp.symbols('k w u', positive=True)
nuk = sp.pi*ks/us
term = sp.pi*(nuk**2/(2*sp.pi*ws) + nuk/(2*sp.pi**2*ws**2) + 1/(4*sp.pi**3*ws**3))
mm = ks*ws
gsym = sp.pi**2/(2*mm*us**2) + 1/(2*mm**2*us) + 1/(4*sp.pi**2*mm**3)
okkw = sp.simplify(term - ks**3*gsym) == 0
pairs = {m: sum(k**3 for k in range(1, m + 1) if m % k == 0) for m in range(1, 13)}
gate("P4 R1 is a sum over windings; harmonic k at winding w is k^3 g(kw,u) e^{-2 pi^2 kw/u}; regrouped, sigma_3(m)",
     okw and okkw and all(pairs[m] == sigma3(m) for m in pairs))

# P5-P7
nn, d1, d2 = sp.symbols('n d1 d2', positive=True)
r12, r23, r13 = sp.exp(-nn*d1), sp.exp(-nn*d2), sp.exp(-nn*(d1 + d2))
gate("P5 the correlation multiplies along the advance: r13 = r12 r23", sp.simplify(r13 - r12*r23) == 0)
partial = sp.simplify((r13 - r12*r23)/sp.sqrt((1 - r12**2)*(1 - r23**2)))
gate("P5 the outer leaves are independent given the middle one: I(A;C|B) = 0", partial == 0)
x1, x3 = sp.symbols('x1 x3', real=True)
S_oo = sp.Matrix([[1, r13], [r13, 1]])
S_mo = sp.Matrix([[r12, r23]])
var_direct = sp.simplify(1 - (S_mo*S_oo.inv()*S_mo.T)[0, 0])
mean_direct = sp.simplify((S_mo*S_oo.inv()*sp.Matrix([x1, x3]))[0, 0])
prec = 1/(1 - r12**2) + r23**2/(1 - r23**2)
gate("P6 forward x backward factor gives the conditional variance", sp.simplify(var_direct - 1/prec) == 0)
gate("P6 and the conditional mean",
     sp.simplify(mean_direct - (r12*x1/(1 - r12**2) + r23*x3/(1 - r23**2))/prec) == 0)
spindle = 2*sp.sinh(nn*d1)*sp.sinh(nn*d2)/sp.sinh(nn*(d1 + d2))
gate("P7 the variance is 2 sinh(n d1) sinh(n d2)/sinh(n(d1 + d2))",
     sp.simplify((var_direct - spindle).rewrite(sp.exp)) == 0)
gate("P7 it vanishes at either end", sp.limit(spindle, d1, 0) == 0 and sp.limit(spindle, d2, 0) == 0)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
