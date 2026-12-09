"""test_668 -- the leaf's Gauss map is a degree-one Skyrme field: its quartic Skyrme term is the squared intrinsic
Einstein tensor, its energy is bounded by J, and the bound is saturated only by the round leaf.

Derivation §34g (Remark 34g.7); ledger row 174. From Gemini's independent-route draft, Extension III, E3.1 and
Part III.2 (rh/gemini_nov26, 17 November), gated by Fable's x18 E3.1 (the completed square); here the strain, the
degree, the bound and its equality case are computed.

Manton's geometric Skyrme energy of a map U: Sigma -> S^3 is built from its strain D = U*(round metric):
E = (kappa2/2) int sigma_1(D) + (kappa4/2) int sigma_2(D). For the leaf's Gauss map nu, Weingarten gives
d nu = K, so D = K^2 (the third fundamental form).

Claims registered before the run:
 P1. (symbolic, 3x3 symmetric K) sigma_1(K^2) = |K|^2, sigma_2(K^2) = |adj K|^2 = tr M^2 = |G|^2 (M = adj K = -G by
     Gauss), sigma_3(K^2) = (det K)^2 = det M. The Gauss map's quartic Skyrme term is the squared intrinsic Einstein
     tensor.
 P2. On an ellipsoid of E^4 (semi-axes 1, 1.3, 0.8, 1.6) the Gauss map's strain is K^2 at sampled points (finite
     differences of the unit normal against the Weingarten map), and int det K dV / 2 pi^2 = 1: degree one.
 P3. (symbolic) (kappa2/2)|K|^2 + (kappa4/2)|adj K|^2 = (kappa2/2)|K - s l adj K|^2 + 3 sqrt(kappa2 kappa4) |det K|,
     l = sqrt(kappa4/kappa2), s = sign det K; so E >= 3 sqrt(kappa2 kappa4) J, and with J >= 2 pi^2 (MB Proposition
     5.1) E >= 6 pi^2 sqrt(kappa2 kappa4).
 P4. Equality: K = s l adj K pointwise forces |k1| = |k2| = |k3| = 1/l, so the round leaf of radius l. On round
     leaves E(a) = 3 pi^2 (kappa2 a + kappa4/a), least at a = l with E = 6 pi^2 sqrt(kappa2 kappa4); the ellipsoid of P2
     lies strictly above the bound.
 P5. With canon's round-leaf energy, 3 pi a/2G (the energy rung) + 31/240a (Remark 34j.9), kappa2 = 1/2 pi G and
     kappa4 = 31/720 pi^2, so l^2 = 31 G/360 pi: with G = 6 pi/Lambda^2, Lambda l = sqrt(31/60) = 0.719, below the first
     ignition (Lambda a = 1).

[First run, 3 December 2026: P3 failed on a slip in the check, not the claim: its negative-determinant case was
diag(-k1, -k2, k3), whose determinant is positive. Now three cases, each with its sign checked: diag(k1, k2, k3),
diag(-k1, -k2, k3) (positive) and diag(-k1, k2, k3) (negative). Claim unchanged.]

Exits 0 if every check passes, 1 otherwise.
"""
import math
import sys

import numpy as np
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# P1
ks = sp.symbols('k11 k12 k13 k22 k23 k33', real=True)
K = sp.Matrix([[ks[0], ks[1], ks[2]], [ks[1], ks[3], ks[4]], [ks[2], ks[4], ks[5]]])
D = K*K
lam = sp.symbols('lam')
cp = sp.expand((lam*sp.eye(3) - D).det())
s1D, s2D, s3D = -cp.coeff(lam, 2), cp.coeff(lam, 1), -cp.coeff(lam, 0)
adjK = K.adjugate()
okP1 = (sp.expand(s1D - (K*K).trace()) == 0 and sp.expand(s2D - (adjK*adjK).trace()) == 0
        and sp.expand(s3D - K.det()**2) == 0 and sp.expand(adjK.det() - K.det()**2) == 0)
gate("P1 sigma_1(K^2) = |K|^2, sigma_2(K^2) = |adj K|^2 = tr M^2, sigma_3(K^2) = det M", okP1)

# P2: ellipsoid x^T A x = 1 in E^4
axes = np.array([1.0, 1.3, 0.8, 1.6])
Ainv2 = np.diag(1/axes**2)


def point(u):            # u in S^3 -> ellipsoid point
    return axes*u


def normal(xp):
    n = Ainv2 @ xp
    return n/np.linalg.norm(n)


rng = np.random.default_rng(3)
okP2 = True
for _ in range(5):
    u = rng.normal(size=4)
    u /= np.linalg.norm(u)
    xp = point(u)
    nrm = normal(xp)
    # orthonormal tangent basis
    Q_, _ = np.linalg.qr(np.column_stack([nrm, rng.normal(size=(4, 3))]))
    T = Q_[:, 1:]
    h = 1e-6
    # Weingarten map from the implicit surface: dN = P (A^-2 dx)/|A^-2 x|
    gradn = np.linalg.norm(Ainv2 @ xp)
    Pn = np.eye(4) - np.outer(nrm, nrm)
    W = T.T @ (Pn @ Ainv2 @ T)/gradn
    # numerical: move along tangent directions on the ellipsoid (project back) and difference the normal
    dN = np.zeros((4, 3))
    for j in range(3):
        y = xp + h*T[:, j]
        y = y/np.sqrt(y @ Ainv2 @ y)
        dN[:, j] = (normal(y) - nrm)/h
    strain_num = dN.T @ dN
    okP2 &= np.allclose(strain_num, W @ W, atol=1e-4)
# degree by quadrature over S^3: int det K dV = int (Gauss-Kronecker) over the ellipsoid = 2 pi^2 deg nu
from scipy import integrate


def integrand(c, b, a):    # hyperspherical coordinates on S^3
    u = np.array([math.cos(a), math.sin(a)*math.cos(b), math.sin(a)*math.sin(b)*math.cos(c),
                  math.sin(a)*math.sin(b)*math.sin(c)])
    xp = point(u)
    # for the ellipsoid, Gauss-Kronecker curvature times area element pulled back to u-sphere:
    # det K dA = det(dN/du) dOmega; use K dA = (prod 1/axes)/|A^-1 u|^4 ... computed directly below
    gk = 1/(np.prod(axes)**2*np.linalg.norm(Ainv2 @ xp)**5)
    dA = np.prod(axes)*np.linalg.norm(Ainv2 @ xp)        # area element of the ellipsoid per unit S^3 measure
    return gk*dA*math.sin(a)**2*math.sin(b)


val, err = integrate.tplquad(integrand, 0, math.pi, 0, math.pi, 0, 2*math.pi, epsabs=1e-10, epsrel=1e-10)
deg = val/(2*math.pi**2)
print(f"      ellipsoid: int det K dV / 2 pi^2 = {deg:.10f}")
okP2 &= abs(deg - 1) < 1e-7
gate("P2 the Gauss map's strain is K^2 (finite differences on an ellipsoid of E^4); its degree is 1", okP2)

# P3
k1, k2, k3, k2_, k4_ = sp.symbols('k1 k2 k3 kappa2 kappa4', positive=True)
Kd = sp.diag(k1, k2, k3)
ell = sp.sqrt(k4_/k2_)
okP3 = True
for sgn, Kx in ((1, Kd), (1, sp.diag(-k1, -k2, k3)), (-1, sp.diag(-k1, k2, k3))):
    lhs = k2_/2*(Kx*Kx).trace() + k4_/2*(Kx.adjugate()**2).trace()
    sq = Kx - sgn*ell*Kx.adjugate()
    rhs = k2_/2*(sq*sq).trace() + 3*sp.sqrt(k2_*k4_)*sp.Abs(Kx.det())
    okP3 &= sp.simplify(lhs - rhs) == 0 and sp.sign(Kx.det()) == sgn
gate("P3 the completed square: E >= 3 sqrt(kappa2 kappa4) J >= 6 pi^2 sqrt(kappa2 kappa4)", okP3)

# P4
a = sp.symbols('a', positive=True)
Eround = k2_/2*3/a**2*2*sp.pi**2*a**3 + k4_/2*3/a**4*2*sp.pi**2*a**3
amin = sp.solve(sp.diff(Eround, a), a)
okP4 = len(amin) == 1 and sp.simplify(amin[0] - ell) == 0 and sp.simplify(Eround.subs(a, amin[0]) - 6*sp.pi**2*sp.sqrt(k2_*k4_)) == 0
# K = l adj K with all k > 0 forces k_i = 1/l
sol = sp.solve([k1 - ell*k2*k3, k2 - ell*k1*k3, k3 - ell*k1*k2], [k1, k2, k3], dict=True)
okP4 &= all(sp.simplify(sd[k1] - 1/ell) == 0 and sp.simplify(sd[k2] - 1/ell) == 0 and sp.simplify(sd[k3] - 1/ell) == 0
            for sd in sol if all(sd[v].is_positive for v in (k1, k2, k3)))


def E_ellipsoid(kap2, kap4):
    def f(c, b, aa):
        u = np.array([math.cos(aa), math.sin(aa)*math.cos(b), math.sin(aa)*math.sin(b)*math.cos(c),
                      math.sin(aa)*math.sin(b)*math.sin(c)])
        xp = point(u)
        nrm = normal(xp)
        Q_, _ = np.linalg.qr(np.column_stack([nrm, np.eye(4)[:, :3]]))
        T = Q_[:, 1:]
        W = T.T @ ((np.eye(4) - np.outer(nrm, nrm)) @ Ainv2 @ T)/np.linalg.norm(Ainv2 @ xp)
        kk = np.linalg.eigvalsh((W + W.T)/2)
        dens = kap2/2*np.sum(kk**2) + kap4/2*(kk[0]**2*kk[1]**2 + kk[1]**2*kk[2]**2 + kk[0]**2*kk[2]**2)
        dA = np.prod(axes)*np.linalg.norm(Ainv2 @ xp)
        return dens*dA*math.sin(aa)**2*math.sin(b)
    v, _ = integrate.tplquad(f, 0, math.pi, 0, math.pi, 0, 2*math.pi, epsabs=1e-7, epsrel=1e-7)
    return v


Eell = E_ellipsoid(1.0, 1.0)
bound = 6*math.pi**2
print(f"      ellipsoid's Skyrme energy (kappa2 = kappa4 = 1): {Eell:.6f}, bound 6 pi^2 = {bound:.6f}")
okP4 &= Eell > bound*(1 + 1e-3)
gate("P4 equality only on the round leaf of radius sqrt(kappa4/kappa2); the ellipsoid lies above", okP4)

# P5
G_, L_ = sp.symbols('G Lambda', positive=True)
kap2c = sp.solve(sp.Eq(3*sp.pi**2*k2_*a, 3*sp.pi*a/(2*G_)), k2_)[0]
kap4c = sp.solve(sp.Eq(3*sp.pi**2*k4_/a, sp.Rational(31, 240)/a), k4_)[0]
l2 = sp.simplify(kap4c/kap2c)
Ll = sp.sqrt(sp.simplify(l2.subs(G_, 6*sp.pi/L_**2)*L_**2))
print(f"      kappa2 = {kap2c}, kappa4 = {kap4c}, l^2 = {l2}, Lambda l = {Ll} = {float(Ll):.4f}")
gate("P5 canon's round-leaf coefficients: l^2 = 31 G/360 pi, Lambda l = sqrt(31/60) < 1",
     sp.simplify(kap2c - 1/(2*sp.pi*G_)) == 0 and sp.simplify(kap4c - sp.Rational(31, 720)/sp.pi**2) == 0
     and sp.simplify(l2 - 31*G_/(360*sp.pi)) == 0 and sp.simplify(Ll - sp.sqrt(sp.Rational(31, 60))) == 0 and Ll < 1)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
