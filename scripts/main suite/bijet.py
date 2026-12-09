"""bijet.py — exact-rational (eps, x, u)-jet arithmetic for the KS chain.

A quantity is carried as a 3-index array of RATIONALS
      Q[i][j][k]  =  coefficient of  eps^i x^j u^k
with i <= 2, j <= JX, k <= JU, where x = r - r0 and u = theta - theta0.

WHY.  Three prior attempts carried symbolic trig through Christoffel -> Ricci
-> Ktilde -> Cod and died in sp.cancel.  Expanding about a RATIONAL POINT ON
THE CIRCLE (cos t0 = 3/5, sin t0 = 4/5) removes trig entirely: every
coefficient is an exact rational and every operation is rational polynomial
arithmetic with truncation.  Nothing is simplified because nothing needs to be.

Derivatives are index shifts, so no derivative is ever taken symbolically.
"""
import sympy as sp
from sympy import Rational as R

JX, JU = 4, 4          # truncation orders in x and u (Cod needs 3)
NE = 3                 # eps orders 0,1,2


def zero():
    return [[[R(0)]*(JU+1) for _ in range(JX+1)] for _ in range(NE)]


def const(c):
    a = zero(); a[0][0][0] = R(c); return a


def eps1(c):
    a = zero(); a[1][0][0] = R(c); return a


def add(a, b):
    return [[[a[i][j][k] + b[i][j][k] for k in range(JU+1)]
             for j in range(JX+1)] for i in range(NE)]


def sub(a, b):
    return [[[a[i][j][k] - b[i][j][k] for k in range(JU+1)]
             for j in range(JX+1)] for i in range(NE)]


def smul(c, a):
    c = R(c)
    return [[[c*a[i][j][k] for k in range(JU+1)]
             for j in range(JX+1)] for i in range(NE)]


def mul(a, b):
    out = zero()
    for i1 in range(NE):
        for j1 in range(JX+1):
            for k1 in range(JU+1):
                c1 = a[i1][j1][k1]
                if c1 == 0:
                    continue
                for i2 in range(NE-i1):
                    for j2 in range(JX+1-j1):
                        for k2 in range(JU+1-k1):
                            c2 = b[i2][j2][k2]
                            if c2 == 0:
                                continue
                            out[i1+i2][j1+j2][k1+k2] += c1*c2
    return out


def inv(a):
    """1/a by geometric series; a[0][0][0] must be nonzero."""
    a0 = a[0][0][0]
    assert a0 != 0, "inv: constant term vanishes"
    out = const(1/a0)
    # a = a0 (1 + w),  1/a = (1/a0)(1 - w + w^2 - ...)
    w = smul(1/a0, a)
    w = sub(w, const(1))
    term = const(1)
    acc = const(1)
    # need enough terms to saturate all truncation orders
    for n in range(1, NE + JX + JU + 1):
        term = mul(term, w)
        if all(term[i][j][k] == 0 for i in range(NE)
               for j in range(JX+1) for k in range(JU+1)):
            break
        acc = add(acc, smul((-1)**n, term))
    return smul(1/a0, acc)


def sqrtj(a):
    """sqrt(a); a[0][0][0] must be a positive rational square-friendly value."""
    a0 = a[0][0][0]
    assert a0 > 0, "sqrtj: constant term not positive"
    s0 = sp.sqrt(a0)
    w = sub(smul(1/a0, a), const(1))       # a = a0(1+w)
    # (1+w)^{1/2} = sum C(1/2,n) w^n
    acc = const(1)
    term = const(1)
    coef = R(1)
    for n in range(1, NE + JX + JU + 1):
        term = mul(term, w)
        if all(term[i][j][k] == 0 for i in range(NE)
               for j in range(JX+1) for k in range(JU+1)):
            break
        coef = coef * (R(1, 2) - (n-1)) / n
        acc = add(acc, smul(coef, term))
    # s0 may be irrational; carry it as a symbol-free scalar multiplier
    return [[[s0*acc[i][j][k] for k in range(JU+1)]
             for j in range(JX+1)] for i in range(NE)]


def dx(a):
    out = zero()
    for i in range(NE):
        for j in range(JX):
            for k in range(JU+1):
                out[i][j][k] = (j+1)*a[i][j+1][k]
    return out


def du(a):
    out = zero()
    for i in range(NE):
        for j in range(JX+1):
            for k in range(JU):
                out[i][j][k] = (k+1)*a[i][j][k+1]
    return out


def val(a, i):
    """value of the eps^i part at the expansion point"""
    return sp.nsimplify(a[i][0][0])


def iszero(a, i):
    return all(a[i][j][k] == 0 for j in range(JX+1) for k in range(JU+1))


# ---- trig at a RATIONAL point on the circle: cos t0 = 3/5, sin t0 = 4/5 ----
C0, S0 = R(3, 5), R(4, 5)


def set_point(c, s):
    """Set (cos theta0, sin theta0); must lie on the unit circle.

    RESTORED 29 October 2026.  t107h, t109 and t110 call this, but the archived copy of
    this file had lost it, so those scripts did not run as archived (RETRACTIONS,
    29 October 2026 evening).  The clean successor library is ratjets.py.
    """
    global C0, S0
    c, s = sp.sympify(c), sp.sympify(s)
    assert sp.simplify(c**2 + s**2 - 1) == 0, "set_point: not on the unit circle"
    C0, S0 = c, s


def cos_u():
    """cos(theta0 + u) as a u-jet: C0*cos u - S0*sin u"""
    a = zero()
    cu = [R(1), R(0), R(-1, 2), R(0), R(1, 24)][:JU+1]
    su = [R(0), R(1), R(0), R(-1, 6), R(0)][:JU+1]
    for k in range(JU+1):
        a[0][0][k] = C0*cu[k] - S0*su[k]
    return a


def sin_u():
    """sin(theta0 + u) = S0*cos u + C0*sin u"""
    a = zero()
    cu = [R(1), R(0), R(-1, 2), R(0), R(1, 24)][:JU+1]
    su = [R(0), R(1), R(0), R(-1, 6), R(0)][:JU+1]
    for k in range(JU+1):
        a[0][0][k] = S0*cu[k] + C0*su[k]
    return a


def poly_x(coeffs):
    """a polynomial in x given by its Taylor coefficients [c0,c1,...] (already divided)"""
    a = zero()
    for j, c in enumerate(coeffs):
        if j <= JX:
            a[0][j][0] = R(c)
    return a


def _selftest():
    # 1/(1+x) = 1 - x + x^2 - x^3 + x^4
    one_plus_x = poly_x([1, 1])
    got = inv(one_plus_x)
    assert [got[0][j][0] for j in range(5)] == [1, -1, 1, -1, 1], "inv selftest"
    # sqrt(1+x) = 1 + x/2 - x^2/8 + x^3/16
    got = sqrtj(poly_x([1, 1]))
    assert [got[0][j][0] for j in range(4)] == [R(1), R(1, 2), R(-1, 8), R(1, 16)], "sqrt selftest"
    # d/du cos = -sin  at the expansion point
    assert du(cos_u())[0][0][0] == -sin_u()[0][0][0], "trig derivative selftest"
    # sin^2 + cos^2 = 1 as a full jet
    p = add(mul(sin_u(), sin_u()), mul(cos_u(), cos_u()))
    assert p[0][0][0] == 1 and all(p[0][0][k] == 0 for k in range(1, JU+1)), "pythagoras selftest"


_selftest()
