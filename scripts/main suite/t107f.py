"""t107f — second root of the third (D) family, across bases and radii.

For each (base, r): evaluate the O(eps^2) residual at s = 0, 1, 2.
Since s=1 is always a root and the dependence is quadratic,
    f(s) = a s^2 + b s + c,  c = f(0),  a = (f(2)+c)/2,
and the product of roots gives the SECOND root directly:
    s2 = c/a = 2 f(0) / ( f(0) + f(2) ).
Tabulated against the base invariants Q, P and the dimensionless ratio Q/P,
to test whether s2 has closed form in the base data.
"""
import sympy as sp, time
from sympy import Rational as R
import bijet as B

r = sp.Symbol('r')


def residual(Af, Ff, r0, sval, which=(0, 1, 1)):
    """O(eps^2) value of one Codazzi component at (r0, theta0)."""
    Ax = [R(sp.nsimplify(sp.diff(Af, r, k).subs(r, r0)/sp.factorial(k))) for k in range(B.JX+1)]
    Fx = [R(sp.nsimplify(sp.diff(Ff, r, k).subs(r, r0)/sp.factorial(k))) for k in range(B.JX+1)]
    A0, F0 = Ax[0], Fx[0]
    F1 = R(sp.nsimplify(sp.diff(Ff, r).subs(r, r0)))
    cpr = A0**2/F1
    beta = sval*(-F0*cpr)
    mu = cpr**2

    A_, F_ = B.poly_x(Ax), B.poly_x(Fx)
    cos_t, sin_t = B.cos_u(), B.sin_u()
    A2 = B.mul(A_, A_)
    g = [[B.zero() for _ in range(3)] for _ in range(3)]
    grr = B.zero(); tw = B.smul(2, B.mul(A2, cos_t))
    for j in range(B.JX+1):
        for k in range(B.JU+1):
            grr[0][j][k] = A2[0][j][k]; grr[1][j][k] = tw[0][j][k]
    grr[2][0][0] += mu
    g[0][0] = grr
    grt = B.zero(); bs = B.smul(beta, sin_t)
    for j in range(B.JX+1):
        for k in range(B.JU+1):
            grt[1][j][k] = bs[0][j][k]
    g[0][1] = g[1][0] = grt
    F2 = B.mul(F_, F_)
    g[1][1] = F2
    g[2][2] = B.mul(F2, B.mul(sin_t, sin_t))
    D = [B.dx, B.du, lambda a: B.zero()]

    ginv = [[B.zero() for _ in range(3)] for _ in range(3)]
    ginv[2][2] = B.inv(g[2][2])
    det2 = B.sub(B.mul(g[0][0], g[1][1]), B.mul(g[0][1], g[0][1]))
    di = B.inv(det2)
    ginv[0][0] = B.mul(g[1][1], di); ginv[1][1] = B.mul(g[0][0], di)
    ginv[0][1] = ginv[1][0] = B.smul(-1, B.mul(g[0][1], di))

    dg = [[[D[k](g[i][j]) for k in range(3)] for j in range(3)] for i in range(3)]
    Gam = [[[None]*3 for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for j in range(3):
                acc = B.zero()
                for m in range(3):
                    t = B.sub(B.add(dg[m][i][j], dg[m][j][i]), dg[i][j][m])
                    acc = B.add(acc, B.mul(ginv[l][m], t))
                Gam[l][i][j] = B.smul(R(1, 2), acc)

    Ric = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for l in range(3):
                acc = B.add(acc, D[l](Gam[l][i][j]))
                acc = B.sub(acc, D[j](Gam[l][i][l]))
                for m in range(3):
                    acc = B.add(acc, B.mul(Gam[l][l][m], Gam[m][i][j]))
                    acc = B.sub(acc, B.mul(Gam[l][j][m], Gam[m][i][l]))
            Ric[i][j] = acc
    Rs = B.zero()
    for i in range(3):
        for j in range(3):
            Rs = B.add(Rs, B.mul(ginv[i][j], Ric[i][j]))
    Mlow = [[B.smul(-1, B.sub(Ric[i][j], B.smul(R(1, 2), B.mul(Rs, g[i][j]))))
             for j in range(3)] for i in range(3)]
    M = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for m in range(3):
                acc = B.add(acc, B.mul(ginv[i][m], Mlow[m][j]))
            M[i][j] = acc

    def det3(X):
        t = B.zero()
        for (p, q, s2, sg) in [(0,1,2,1),(1,2,0,1),(2,0,1,1),(0,2,1,-1),(2,1,0,-1),(1,0,2,-1)]:
            t = B.add(t, B.smul(sg, B.mul(X[0][p], B.mul(X[1][q], X[2][s2]))))
        return t

    def adj3(X):
        Aj = [[B.zero() for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                r1, r2 = [a for a in range(3) if a != i]
                c1, c2 = [a for a in range(3) if a != j]
                cof = B.sub(B.mul(X[r1][c1], X[r2][c2]), B.mul(X[r1][c2], X[r2][c1]))
                Aj[j][i] = B.smul((-1)**(i+j), cof)
        return Aj

    dM = det3(M); sq = B.sqrtj(dM); iD = B.inv(dM); aM = adj3(M)
    Kmix = [[B.mul(sq, B.mul(aM[i][j], iD)) for j in range(3)] for i in range(3)]
    K = [[B.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = B.zero()
            for m in range(3):
                acc = B.add(acc, B.mul(g[i][m], Kmix[m][j]))
            K[i][j] = acc

    a, j, k = which
    t = B.sub(D[a](K[j][k]), D[j](K[a][k]))
    for m in range(3):
        t = B.sub(t, B.mul(Gam[m][a][j], K[m][k]))
        t = B.sub(t, B.mul(Gam[m][a][k], K[j][m]))
        t = B.add(t, B.mul(Gam[m][j][a], K[m][k]))
        t = B.add(t, B.mul(Gam[m][j][k], K[a][m]))
    return B.val(t, 2)


bases = {
    "B2  A=1+r^2/4, Phi=r-r^3/12": (1 + r**2/4, r - r**3/12),
    "B3  A=2+r^2,   Phi=r+r^2/5":  (2 + r**2, r + r**2/5),
    "B4  A=1+r^2/2, Phi=r-r^3/8":  (1 + r**2/2, r - r**3/8),
}
radii = [R(1, 2), R(1, 3), R(3, 4)]

print(f"{'base':30s} {'r':6s} {'Q/P':>14s} {'s2':>16s} {'s2 num':>10s}")
rows = []
for nm, (Af, Ff) in bases.items():
    for r0 in radii:
        A0 = Af.subs(r, r0); F0 = Ff.subs(r, r0)
        Fp = sp.diff(Ff, r).subs(r, r0); Ap = sp.diff(Af, r).subs(r, r0)
        Fpp = sp.diff(Ff, r, 2).subs(r, r0)
        Q = sp.nsimplify((A0**2 - Fp**2)/(A0**2*F0**2))
        P = sp.nsimplify((Ap*Fp - A0*Fpp)/(A0**3*F0))
        if not (Q > 0 and P > 0):
            print(f"{nm:30s} {str(r0):6s}   off branch (Q={float(Q):.3f}, P={float(P):.3f})")
            continue
        f0 = residual(Af, Ff, r0, R(0))
        f2 = residual(Af, Ff, r0, R(2))
        s2 = sp.nsimplify(sp.simplify(2*f0/(f0 + f2)))
        rows.append((nm, r0, Q, P, s2))
        print(f"{nm:30s} {str(r0):6s} {str(sp.nsimplify(Q/P))[:14]:>14s} {str(s2)[:16]:>16s} {float(s2):>10.6f}")

print("\n--- structure search: is s2 a function of Q/P ? ---")
for nm, r0, Q, P, s2 in rows:
    x = sp.nsimplify(Q/P)
    print(f"  Q/P={float(x):>12.5f}   s2={float(s2):.6f}   "
          f"1-s2={float(1-s2):.6f}   s2/(1-s2)={float(s2/(1-s2)):.6f}")
