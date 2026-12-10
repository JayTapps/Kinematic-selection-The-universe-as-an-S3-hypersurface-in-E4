"""test_662 -- the hypersurface's one normal field at two orders: the lift first, the normal variation second.

Serves: M3 and M4 (see their Appendix V). Written 15 November 2026.

The hypersurface has one normal, so its displacement is one function h. Claims registered before the run:
 P1. For the radial graph r = a(1 + h) over the unit hypersurface, the induced metric is a^2[(1 + h)^2 gamma + dh x dh]
     (in an orthonormal frame of gamma: (1 + h)^2 delta + grad h grad h), with volume element
     (1 + h)^2 sqrt((1 + h)^2 + |grad h|^2) = 1 + 3h + 3h^2 + |grad h|^2/2 + O(3).
     First order: the lift, a conformal factor. Second order: dh x dh, the stretch.
 P2. At fixed enclosed four-volume (density (1 + h)^4/4) the first variation of area - 3 x volume vanishes and the
     second is (|grad h|^2 - 3 h^2)/2: the perturbation operator -Delta - 3 (eigenvalue n^2 - 4 on level n).
 P3. Helicity-s modes on the hypersurface: level n carries the SU(2) x SU(2) representation ((n-1+s)/2, (n-1-s)/2) and its
     mirror, dimension n^2 - s^2 each: s = 0 gives the scalar's n^2, s = 1 the transverse vector's 2(n^2 - 1),
     s = 2 the transverse-traceless tensor's 2(n^2 - 4) (the standard S^3 degeneracies). Each equals the eigenvalue of
     D_0 - s^2 on level n: D_0 = n^2, -Delta = n^2 - 1, the perturbation operator n^2 - 4.
 P4. Only the scalar ladder's count is multiplicative (n^2 - 1 fails at 2 x 3, n^2 - 4 at 3 x 4), so only its spectral
     zeta has an Euler product: sum n^2 n^-w = zeta(w - 2) (Proposition 44.2), while the vector and tensor ladders give
     zeta(w - 2) - s^2 zeta(w).
 P5. Control: P3's dimension formula, checked independently by the Weyl character of SO(4) restricted to the
     diagonal SU(2): the representation ((n-1+s)/2, (n-1-s)/2) decomposes into spins |j1 - j2| .. j1 + j2, i.e.
     s .. n - 1, whose dimensions sum to n^2 - s^2.

[First run, 3 December 2026: P4 failed on how sympy returned the symbolic sum (a Piecewise it did not reduce to
zeta(w - 2)), not on the claim. Now checked with mpmath at w = 5 and 7 to 1e-20 for s = 0, 1, 2 (at w = 6.5 mpmath's series acceleration
reaches only 1e-15, so the integer points are used). Claim unchanged.]

Exits 0 if every check passes, 1 otherwise.
"""
import math
import sys

import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


eps, h, p1, p2, p3 = sp.symbols('epsilon h p1 p2 p3', real=True)
grad = sp.Matrix([p1, p2, p3])
gmat = (1 + eps*h)**2*sp.eye(3) + eps**2*grad*grad.T
closed = (1 + eps*h)**2*sp.sqrt((1 + eps*h)**2 + eps**2*(p1**2 + p2**2 + p3**2))
ser = sp.series(closed, eps, 0, 3).removeO()
target = 1 + 3*eps*h + eps**2*(3*h**2 + (p1**2 + p2**2 + p3**2)/2)
gate("P1 det = (1+h)^4 ((1+h)^2 + |grad h|^2); volume element 1 + 3h + 3h^2 + |grad h|^2/2",
     sp.simplify(gmat.det() - closed**2) == 0 and sp.expand(ser - target) == 0)
four = sp.series((1 + eps*h)**4/4, eps, 0, 3).removeO()
jac = sp.expand(ser - 3*four)
gate("P2 at fixed four-volume: no first variation; the second is (|grad h|^2 - 3h^2)/2, the perturbation operator",
     jac.coeff(eps, 1) == 0
     and sp.expand(jac.coeff(eps, 2) - ((p1**2 + p2**2 + p3**2)/2 - sp.Rational(3, 2)*h**2)) == 0)

okP3 = True
for nn in range(1, 15):
    for s in (0, 1, 2):
        if nn <= s:
            continue
        j1, j2 = sp.Rational(nn - 1 + s, 2), sp.Rational(nn - 1 - s, 2)
        dim = (2*j1 + 1)*(2*j2 + 1)
        okP3 &= dim == nn*nn - s*s
gate("P3 level n carries n^2 - s^2 helicity-s modes per chirality = the eigenvalue of D_0 - s^2 there", okP3)


def first_failure(s):
    for m in range(s + 1, 13):
        for nn in range(s + 1, 13):
            if math.gcd(m, nn) == 1 and (m*nn)**2 - s*s != (m*m - s*s)*(nn*nn - s*s):
                return (m, nn)
    return None


print(f"      first failure of multiplicativity: s = 1 at {first_failure(1)}, s = 2 at {first_failure(2)}")
import mpmath as mp
mp.mp.dps = 30
okz = True
for wv in (mp.mpf(5), mp.mpf(7)):
    for s in (0, 1, 2):
        direct = mp.nsum(lambda q: (q*q - s*s)*q**(-wv), [1, mp.inf])
        okz &= abs(direct - (mp.zeta(wv - 2) - s*s*mp.zeta(wv))) < mp.mpf(10)**-20
gate("P4 only the scalar ladder's count is multiplicative; the ladders' zetas are zeta(w - 2) - s^2 zeta(w)",
     first_failure(0) is None and first_failure(1) == (2, 3) and first_failure(2) == (3, 4) and okz)

okP5 = True
for nn in range(1, 15):
    for s in (0, 1, 2):
        if nn <= s:
            continue
        j1, j2 = sp.Rational(nn - 1 + s, 2), sp.Rational(nn - 1 - s, 2)
        spins = [abs(j1 - j2) + i for i in range(int(j1 + j2 - abs(j1 - j2)) + 1)]
        okP5 &= spins[0] == s and spins[-1] == nn - 1 and sum(2*j + 1 for j in spins) == nn*nn - s*s
gate("P5 control: the diagonal SU(2) content s .. n-1 sums to n^2 - s^2", okP5)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
