"""x05 -- (a) where sigma_3 comes from; (b) the native measure is Markov from leaf to leaf.

Setting: all Euclidean ([E4]/[M]); no reconstruction used.

Claims registered before the first run.

A. The two-leaf shared information is a sum of one-leaf free energies over the harmonics of the doubled gap.
   With F(nu) as in x02 (operator -Delta + 1 + nu^2 on the unit S^3), R1(nu) = F(nu) + (pi/6) nu^3, and
   I(u) = -(1/2) sum n^2 ln(1 - e^{-2nu})  (derivation 86.1, read not re-derived):

       I(u) - u/240  =  -(1/2) F(0)  +  pi^4/(720 u^3)  -  sum_{k>=1} R1(pi k/u).

   Term by term: -(1/2)F(0) = -zeta(3)/(8 pi^2) is the k = 0 harmonic (the stage operator);
   pi^4/(720 u^3) is the zeta-regularised sum of the volume-rung terms, (pi^4/6u^3) zeta(-3);
   and the remainder is one R1 per harmonic nu_k = pi k/u = 2 pi k/beta at beta = 2u.
   So sigma_3(m) = sum over k | m of k^3 counts (harmonic k of the gap) x (m/k windings of a great circle).
A2. Hence 86.4's remainder: -sum_m sigma_3(m) g(m,u) e^{-2 m pi^2/u} = -sum_k R1(pi k/u).

B. Per mode the two-leaf correlation is r = (a_</a_>)^n = e^{-n |du|} (matrix cell 35.3, read not re-derived).
   Because it multiplies along the advance, three leaves form a Gaussian Markov chain:
   the partial correlation of the outer two given the middle one is zero, I(A;C|B) = 0.
B2. So the middle leaf's density given both outer leaves is a product of a forward factor and a backward
   factor, and its variance is (1-r12^2)(1-r23^2)/(1-r13^2) = 2 sinh(n d1) sinh(n d2)/sinh(n(d1+d2)):
   zero at either end, largest in between.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# ------------------------------------------------------------------ A
def F_direct(nu):
    nu = mp.mpmathify(nu)
    if nu == 0:
        return -mp.zeta(-2, 1, 1)
    q = 1 + 1j*nu
    dZp = (mp.diff(lambda s: mp.zeta(s - 2, q), 0)
           - 2j*nu*mp.diff(lambda s: mp.zeta(s - 1, q), 0)
           - nu**2*mp.diff(lambda s: mp.zeta(s, q), 0))
    return -mp.re(dZp)


def R1(nu):
    return F_direct(nu) + mp.pi/6*nu**3


def I_shared(u):
    return -mp.nsum(lambda n: n**2*mp.log1p(-mp.exp(-2*n*u)), [1, mp.inf])/2


def g(m, u):
    return mp.pi**2/(2*m*u**2) + 1/(2*m**2*u) + 1/(4*mp.pi**2*m**3)


def sigma3(m):
    return sum(d**3 for d in range(1, m + 1) if m % d == 0)


for u in (mp.mpf('0.7'), mp.mpf(1), mp.mpf(2)):
    K = 6
    tower = sum(R1(mp.pi*k/u) for k in range(1, K + 1))
    lhs = I_shared(u) - u/240
    rhs = -F_direct(0)/2 + mp.pi**4/(720*u**3) - tower
    print(f"      u = {u}:  I - u/240 = {mp.nstr(lhs, 18)}   tower form = {mp.nstr(rhs, 18)}")
    gate(f"A  shared information = sum over the gap's harmonics of one-leaf free energies, u = {u}",
         abs(lhs - rhs) < mp.mpf(10)**-12)
    series = -sum(sigma3(m)*g(m, u)*mp.exp(-2*m*mp.pi**2/u) for m in range(1, 40))
    gate(f"A2 the sigma_3 remainder of 86.4 = -sum_k R1(pi k/u), u = {u}",
         abs(series + tower) < mp.mpf(10)**-12)

gate("A  the Stefan-Boltzmann term is the volume rung summed over harmonics: (pi^4/6) zeta(-3) = pi^4/720",
     abs(mp.pi**4/6*mp.zeta(-3) - mp.pi**4/720) < mp.mpf(10)**-30)

# ------------------------------------------------------------------ B
n, d1, d2 = sp.symbols('n d1 d2', positive=True)
r12, r23 = sp.exp(-n*d1), sp.exp(-n*d2)
r13 = sp.exp(-n*(d1 + d2))
gate("B  the correlation multiplies along the advance: r13 = r12 r23", sp.simplify(r13 - r12*r23) == 0)
partial = sp.simplify((r13 - r12*r23)/sp.sqrt((1 - r12**2)*(1 - r23**2)))
gate("B  partial correlation of the outer leaves given the middle one is zero, so I(A;C|B) = 0", partial == 0)

x1, x2, x3 = sp.symbols('x1 x2 x3', real=True)
S = sp.Matrix([[1, r12, r13], [r12, 1, r23], [r13, r23, 1]])
# direct conditioning of the middle variable on the outer two
S_oo = sp.Matrix([[1, r13], [r13, 1]])
S_mo = sp.Matrix([[r12, r23]])
var_direct = sp.simplify(1 - (S_mo*S_oo.inv()*S_mo.T)[0, 0])
mean_direct = sp.simplify((S_mo*S_oo.inv()*sp.Matrix([x1, x3]))[0, 0])
# product of the forward kernel p(x2|x1) and the backward factor p(x3|x2)
prec = 1/(1 - r12**2) + r23**2/(1 - r23**2)
var_prod = sp.simplify(1/prec)
mean_prod = sp.simplify((r12*x1/(1 - r12**2) + r23*x3/(1 - r23**2))/prec)
gate("B2 forward factor x backward factor reproduces the conditional variance", sp.simplify(var_direct - var_prod) == 0)
gate("B2 and the conditional mean", sp.simplify(mean_direct - mean_prod) == 0)
spindle = 2*sp.sinh(n*d1)*sp.sinh(n*d2)/sp.sinh(n*(d1 + d2))
gate("B2 the variance is 2 sinh(n d1) sinh(n d2)/sinh(n(d1+d2))",
     sp.simplify((var_direct - spindle).rewrite(sp.exp)) == 0)
gate("B2 it vanishes at either end", sp.limit(spindle, d1, 0) == 0 and sp.limit(spindle, d2, 0) == 0)

print("\nALL PASS" if ok else "\nSOME FAIL")
