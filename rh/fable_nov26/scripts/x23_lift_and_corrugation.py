"""x23 -- lift and corrugation together: what the second variation is, and where it sits in the form of x22.

Jay: the second variation of the walled measure would be corrugations too; does mass induce corrugations as well
as lift (spin, the chiral halves, the gravitomagnetic sector)? Do the measure with both; the Fisher/Madelung/Bohm
rows measure the same thing.

Claims registered before the first run (15 November, late night).

C. ONE FIELD, TWO ORDERS [E4]
 C1. For the radial graph r = a(1 + h) over the unit leaf the induced metric is a^2[(1+h)^2 gamma + dh x dh].
     Its volume element is (1+h)^2 sqrt((1+h)^2 + |grad h|^2) = 1 + 3h + 3h^2 + |grad h|^2/2 + (third order).
     At fixed enclosed four-volume the second variation is (|grad h|^2 - 3h^2)/2: the dent operator B^2 - 4.
     So the first order of the one field h is the lift (conformal); the second order is dh x dh, the stretch.
 C2. Helicity-s modes on the leaf: level n carries (n + s)(n - s) = n^2 - s^2 of each chirality, the SU(2)xSU(2)
     representation ((n-1+s)/2, (n-1-s)/2) and its mirror. That number is the eigenvalue of D_0 - s^2 on level n:
     D_0 for s = 0, -Laplacian for s = 1, the dent operator for s = 2. (Extends "levels n^2, degeneracy n^2".)
 C3. Only the scalar ladder keeps the primes: n^2 - s^2 is multiplicative for s = 0 and not for s = 1, 2
     (first failure at 2 x 3). So a spin ladder's own mode count has no Euler product.

H. THE HEAT-TRACE PART OF x22's FORM IS THE PAIR TERM [M]
 H1. With K(v) = e^(-v/2)/(1 - e^(-2v)), for even g with transform h:
        -(1/2 pi) int h(r) Re psi(1/4 + i r/2) dr = 2 int_0^oo [ g(v) K(v) - g(0) e^(-2v)/(2v) ] dv
     (Gauss's formula for psi). Checked for x22's Gaussian profile at separations 0 and 0.375, to 1e-25.
 H2. K(v) = e^(-v/2) sum_{l>=0} (e^(-l v))^2: the half-density times the trace of the SQUARE of canon's angular
     transfer e^(-u(B-1)) on the nondegenerate ladder. The same series is the transfer's trace over the modes even
     under the half turn, (1/2) sum_l (1 + (-1)^l) e^(-l v). (v = 0.7, to 1e-25.)

F. FISHER AND BOHM [M]
 F1. The second variation of a measure is its Fisher metric. For the tilt family along the advance it is
     (ln xi)''(1/2 + k) = Var(u) > 0 at every real tilt: checked at k = 0, 5, 20, 40, where at k = 20 and 40 the
     first zero's own term 2(g1^2 - k^2)/(k^2 + g1^2)^2 is negative. Unconditional: the free positivity.
 F2. On the turned axis the same quantity's positivity is Laguerre's inequality, Xi'^2 - Xi Xi'' > 0: Bohm's
     osmotic velocity Xi'/Xi decreases between nodes. It holds on 0 <= E <= 60 (step 0.25). Necessary for the
     hypothesis, not sufficient.
"""
import math

import mpmath as mp
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


# ------------------------------------------------------------------ C1
eps, h, p1, p2, p3 = sp.symbols('epsilon h p1 p2 p3', real=True)
grad = sp.Matrix([p1, p2, p3])
gmat = (1 + eps*h)**2*sp.eye(3) + eps**2*grad*grad.T
vol = sp.sqrt(sp.factor(gmat.det()))
closed = (1 + eps*h)**2*sp.sqrt((1 + eps*h)**2 + eps**2*(p1**2 + p2**2 + p3**2))
ser = sp.series(closed, eps, 0, 3).removeO()
target = 1 + 3*eps*h + eps**2*(3*h**2 + (p1**2 + p2**2 + p3**2)/2)
four = sp.series((1 + eps*h)**4/4, eps, 0, 3).removeO()            # enclosed four-volume density
jac = sp.expand(ser - 3*four)                                      # area - 3 x volume: multiplier = mean curvature 3
okC1 = (sp.simplify(vol**2 - closed**2) == 0 and sp.expand(ser - target) == 0
        and sp.expand(jac.coeff(eps, 2) - ((p1**2 + p2**2 + p3**2)/2 - sp.Rational(3, 2)*h**2)) == 0 and jac.coeff(eps, 1) == 0)
gate("C1 one field: first order the lift, second order dh x dh; second variation at fixed volume is the dent operator", okC1)

# ------------------------------------------------------------------ C2, C3
okC2 = all((n - 1 + s + 1)*(n - 1 - s + 1) == n*n - s*s for n in range(1, 13) for s in (0, 1, 2) if n > s)
gate("C2 helicity-s modes per chirality at level n: n^2 - s^2, the eigenvalue of D_0 - s^2", okC2)
def multiplicative(s):
    for m in range(s + 1, 13):
        for n in range(s + 1, 13):
            if math.gcd(m, n) == 1 and (m*n)**2 - s*s != (m*m - s*s)*(n*n - s*s):
                return (m, n)
    return None
print(f"      first failure of multiplicativity: s = 1 at {multiplicative(1)}, s = 2 at {multiplicative(2)}", flush=True)
gate("C3 only the scalar ladder's count is multiplicative", multiplicative(0) is None and multiplicative(1) is not None and multiplicative(2) is not None)

# ------------------------------------------------------------------ H
mp.mp.dps = 40
sig = mp.mpf('0.15')
K = lambda v: mp.exp(-v/2)/(-mp.expm1(-2*v))
okH = True
for d in (mp.mpf(0), mp.mpf('0.375')):
    g = lambda u: sig*mp.sqrt(mp.pi)/2*(mp.exp(-(u - d)**2/(4*sig**2)) + mp.exp(-(u + d)**2/(4*sig**2)))
    lhs = -sig**2*2*mp.quad(lambda r: mp.exp(-sig**2*r*r)*mp.cos(r*d)*mp.re(mp.digamma(mp.mpf(1)/4 + 1j*r/2)), mp.linspace(0, 60, 61))
    rhs = 2*mp.quad(lambda v: g(v)*K(v) - g(0)*mp.exp(-2*v)/(2*v), [0, 0.1, 0.3, 0.6, 1, 2, 4, 8, 20, 60])
    print(f"      separation {mp.nstr(d, 3)}: digamma side {mp.nstr(lhs, 18)};  pair-kernel side {mp.nstr(rhs, 18)}", flush=True)
    okH &= abs(lhs - rhs) < mp.mpf(10)**-25
gate("H1 the heat-trace part of the form is the kernel K(v) = e^(-v/2)/(1 - e^(-2v)), subtracted at zero separation", okH)
v0 = mp.mpf('0.7')
# (first run: mp.nsum's extrapolation mishandled the alternating factor (-1)**l and the gate failed. A geometric
#  series, so my numerics. Now 400 explicit terms. Claim unchanged.)
sq = mp.exp(-v0/2)*sum(mp.exp(-l*v0)**2 for l in range(400))
ev = mp.exp(-v0/2)*sum((1 + (-1)**l)*mp.exp(-l*v0)/2 for l in range(400))
gate("H2 K = half-density x trace of the squared angular transfer = its trace over half-turn-even modes",
     abs(sq - K(v0)) < mp.mpf(10)**-25 and abs(ev - K(v0)) < mp.mpf(10)**-25)

# ------------------------------------------------------------------ F
mp.mp.dps = 30
xi = lambda z: z*(z - 1)/2*mp.power(mp.pi, -z/2)*mp.gamma(z/2)*mp.zeta(z)
g1 = mp.zetazero(1).imag
okF1 = True
for k in (0, 5, 20, 40):
    fis = mp.diff(lambda z: mp.log(xi(z)), mp.mpf(1)/2 + k, 2)
    first = 2*(g1**2 - k*k)/(k*k + g1**2)**2
    print(f"      tilt k = {k}: Fisher (ln xi)'' = {mp.nstr(fis, 8)};  the first zero's own term {mp.nstr(first, 4)}", flush=True)
    okF1 &= fis > 0 and (first < 0 if k >= 20 else first > 0)
gate("F1 Fisher metric of the tilt family is positive at every real tilt, past where the first zero's term turns negative", okF1)
Xi = lambda E: mp.re(xi(mp.mpf(1)/2 + 1j*E))
worst = None
okF2 = True
for i in range(0, 241):
    E = mp.mpf(i)/4
    scale = mp.exp(mp.pi*E/2)
    Lg = (mp.diff(Xi, E)**2 - Xi(E)*mp.diff(Xi, E, 2))*scale
    okF2 &= Lg > 0
    worst = Lg if worst is None else min(worst, Lg)
print(f"      Laguerre expression x e^(pi E/2) on 0 <= E <= 60: smallest value {mp.nstr(worst, 4)}", flush=True)
gate("F2 on the turned axis the same positivity is Laguerre's inequality: holds on 0 <= E <= 60", okF2)

print("\nALL PASS" if ok else "\nSOME FAIL")
