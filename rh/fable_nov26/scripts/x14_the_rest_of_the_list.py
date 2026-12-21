"""x14 -- the rest of the list: everything left as a statement that can be computed.

Sides are marked per part. Nothing here re-runs an archive test.

Claims registered before the first run (12 November).

A. FLAT AMBIENT. [E4]
 A1. In a space form of curvature c, under unit normal advance (kappa_i' = -(kappa_i^2 + c), dV' = sigma_1 dV),
     the Steiner chain becomes, pointwise and for any principal curvatures,
         d(sigma_k dV)/dr = [(k+1) sigma_{k+1} - c (n-k+1) sigma_{k-1}] dV,      n = 3.
     So in a curved ambient each rung feeds the rung below as well as the rung above.
 A2. On geodesic spheres of S^4 (c = 1), H^4 (c = -1) and E^4 (c = 0) the rungs
     W_k = C(3,k) 2 pi^2 s^(3-k) s'^k  (s = sin r, sinh r, r) obey that chain.
 A3. The top rung W_3 is constant only for c = 0.
 A4. (principal curvature) x (intrinsic radius) = cos r, cosh r, 1: the leaves of the stack are similar to
     each other only for c = 0.
 A5. With canon's ladder (E = W_2/4 pi G, S = W_1/4G) the temperature the first law needs, (dE/dr)/(dS/dr),
     is kappa/2 pi = 1/(2 pi a) for c = 0. For c = 1 it is neither kappa/2 pi nor 1/(2 pi sin r), and it
     changes sign at tan^2 r = 1/2.

B. THE FACTOR TWO BETWEEN THE COUNT AND THE ZERO-POINT SUM. [E4]
 B1. For a leaf of dimension d (degeneracy n^(d-1), frequency n/a) the ratio
     (zero-point sum)/(joint-cutoff count) per unit advance is pi/((d+1) Beta(d/2, 3/2)):
     1, pi/2, 2, 3 pi/4 at d = 1, 2, 3, 4.
 B2. A ladder with E ~ a^(d-2), S ~ a^(d-1), T ~ 1/a and dE = T dS has E/F = d - 1.
     (This d-dimensional ladder is my extrapolation of canon's d = 3 ladder.)
 B3. The two ratios agree at d = 3 and at no other d from 2 to 12.
     So NOTES 8.1's "the factor two is the ladder's E = 2F" holds for the three-dimensional leaf only.

C. ENTROPY AND THE IGNITIONS. [E4]
 C1. With G = 6 pi/Lambda^2: S = 3 pi^2 a^2/2G = (pi/4)(Lambda a)^2 and E = 3 pi a/2G = Lambda^2 a/4, exactly.
 C2. Hence, with N = Lambda a: S = (pi/2) sum_{n<=N} n and E = (1/2a) sum_{n<=N} n, each up to relative 1/N.
     Level n has n^2 modes of frequency n/a, so sum n = Tr(B^-1) under the wall: the ladder's energy is one
     half-quantum per ignited LEVEL, and each ignition adds (pi/2) n to the entropy, pi/(2n) per new mode.

D. HAMILTON-JACOBI WITH A LAPSE. [E4]
 D1. f = 2 nu ln Z turns  f_w = alpha(x) + (1/2) f_x^2 + nu f_xx  into  Z_w = nu Z_xx + (alpha/2 nu) Z,
     identically: the lapse enters as a potential and nothing else changes.
 D2. With nu = hbar/2m and alpha = -c^2 N (the weight exp(-m c^2 int N dw / hbar)), the potential is
     V = m c^2 N; for N = 1 + Phi/c^2 that is the rest energy plus m Phi.

E. STATE-OPERATOR. [M]
 E1. Harmonic homogeneous polynomials of degree l on E^4 have dimension C(l+3,3) - C(l+1,3) = (l+1)^2.
 E2. r^l Y is harmonic on E^4 iff -Delta_{S^3} Y = l(l+2) Y. So the stage operator's level n = l+1 is
     (number of derivatives at the centre) + 1: the scaling dimension of the free field's l-th derivative.
 E3. sum n^2 q^n = q (1 - q^2)/(1 - q)^4: four derivative directions, minus the field equation.

F. THE VECTOR CONSTRAINT. [E4]
 F1. Durrer's eq. (2.53), -(1/2)(Delta + 2K) sigma = 8 pi G (rho+p) a^2 Omega, on the transverse vector
     harmonics of the unit S^3 (rough Laplacian -((l+1)^2 - 2), l >= 1) has the multiplier
     (l+1)^2 - 4 = (l-1)(l+3): x10 C's operator, zero on the Killing fields.

G. THE ENERGY'S BALANCE POINT. [E4]
 G1. E(a) = 3 pi a/2G + 31/(240 a) has its minimum at a^2 = 31 G/(360 pi), i.e. Lambda a = sqrt(31/60) < 1:
     below the first ignition. So E is increasing on every leaf that carries a mode.

H. THE FIFTH VALUATION. [E4]
 H1. int_0^a (Lambda^4/16 pi^2) W_0 da' = (Lambda^4/16 pi^2) V_4 with V_4 = pi^2 a^4/2 the enclosed 4-volume.
 H2. int_0^a E da' = S/2 pi.

I. THE SCALAR IN THE COUNT. [E4], algebra only
 I1. For D^2 + M^2 with a 4-component spinor, the step count's local density is
     (1/8 pi^2)[(Lambda^2 - M^2)^2 - (R/6)(Lambda^2 - M^2)]; its M-dependent part is
     (1/8 pi^2)[M^4 + (R/6) M^2 - 2 Lambda^2 M^2].
 I2. The same M^4 and R M^2 terms come from the a_4 coefficient with E = -(R/4 + M^2):
     tr(E^2/2 + R E/6) contains 2 M^4 + (1/3) R M^2. With the kinetic term 2 (dM)^2 from the same trace,
     the curvature coupling is xi = 1/6.
 I3. Chamseddine-Connes-Marcolli's eq. (4.10), g^2 f_0/2 pi^2 = 1/4, with the step's f_0 = 1 gives
     g^2 = pi^2/2, more than ten times the measured g_2^2 at any scale (0.25 to 0.43).

J. PRIOR ART FOR THE CLOSED FORMS. [M]
 J1. x02's F(nu) equals minus Anninos-Denef-Law-Sun's eq. (50):
     F = -pi nu^3/6 + Li_3(e^{-2 pi nu})/4 pi^2 + (nu/2 pi) Li_2(e^{-2 pi nu}) + (nu^2/2) Li_1(e^{-2 pi nu}).
 J2. dF/d(nu^2) = -(pi/4) nu coth(pi nu): Klebanov-Pufu-Safdi's eq. (91).
 J3. x08's Dirac form has dF_D/d(nu^2) = (4 nu^2 + 1) pi tanh(pi nu)/(8 nu): their eq. (99).
"""
import math
import mpmath as mp
import sympy as sp

mp.mp.dps = 30
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# ------------------------------------------------------------------ A
k1, k2, k3, c, r = sp.symbols('kappa1 kappa2 kappa3 c r', real=True)
ks = (k1, k2, k3)
sig = {-1: sp.Integer(0), 0: sp.Integer(1), 1: k1 + k2 + k3, 2: k1*k2 + k1*k3 + k2*k3, 3: k1*k2*k3, 4: sp.Integer(0)}
allk = True
for k in range(4):
    lhs = sum(sp.diff(sig[k], ki)*(-(ki**2 + c)) for ki in ks) + sig[1]*sig[k]
    rhs = (k + 1)*sig[k + 1] - c*(3 - k + 1)*sig[k - 1]
    allk &= sp.expand(lhs - rhs) == 0
gate("A1 space-form Steiner chain, pointwise, any principal curvatures, k = 0..3", allk)

rp = sp.symbols('r', positive=True)
fam = {1: (sp.sin(rp), sp.cos(rp)), -1: (sp.sinh(rp), sp.cosh(rp)), 0: (rp, sp.Integer(1))}
W = {cc: [sp.binomial(3, k)*2*sp.pi**2*s**(3 - k)*ds**k for k in range(4)] for cc, (s, ds) in fam.items()}
okA2 = True
for cc in fam:
    Wc = W[cc] + [0]
    for k in range(4):
        low = Wc[k - 1] if k >= 1 else 0
        okA2 &= sp.simplify(sp.diff(Wc[k], rp) - ((k + 1)*Wc[k + 1] - cc*(3 - k + 1)*low)) == 0
gate("A2 geodesic spheres of S^4, H^4, E^4 obey it", okA2)
gate("A3 W_3 is constant for c = 0 and not for c = +1, -1",
     sp.diff(W[0][3], rp) == 0 and sp.simplify(sp.diff(W[1][3], rp)) != 0 and sp.simplify(sp.diff(W[-1][3], rp)) != 0)
shape = {cc: sp.simplify((ds/s)*s) for cc, (s, ds) in fam.items()}
gate("A4 curvature x intrinsic radius = cos r, cosh r, 1",
     shape[1] == sp.cos(rp) and shape[-1] == sp.cosh(rp) and shape[0] == 1)
Gs = sp.symbols('G', positive=True)
Tfl = {cc: sp.simplify(sp.diff(W[cc][2]/(4*sp.pi*Gs), rp)/sp.diff(W[cc][1]/(4*Gs), rp)) for cc in fam}
gate("A5 flat: first-law temperature = kappa/2 pi = 1/(2 pi a)", sp.simplify(Tfl[0] - 1/(2*sp.pi*rp)) == 0)
r0 = sp.atan(1/sp.sqrt(2))
gate("A5 S^4: it is neither cot r/2 pi nor 1/(2 pi sin r), and vanishes at tan^2 r = 1/2",
     sp.simplify(Tfl[1] - sp.cot(rp)/(2*sp.pi)) != 0 and sp.simplify(Tfl[1] - 1/(2*sp.pi*sp.sin(rp))) != 0
     and abs(sp.N(Tfl[1].subs(rp, r0))) < 1e-12 and sp.N(Tfl[1].subs(rp, 0.3)) > 0 and sp.N(Tfl[1].subs(rp, 0.8)) < 0)
print("      S^4 first-law temperature:", sp.simplify(Tfl[1]))
print("      H^4 first-law temperature:", sp.simplify(Tfl[-1]), "  -> ", sp.limit(Tfl[-1], rp, sp.oo), "as r -> oo")

# ------------------------------------------------------------------ B
d = sp.symbols('d', positive=True)


def ratio(dd):
    # (first run: sympy left Beta unevaluated and gates B1, B3 failed on form, not value; written with Gamma)
    h = sp.Rational(dd, 2)
    return sp.simplify(sp.pi*sp.gamma(h + sp.Rational(3, 2))/((dd + 1)*sp.gamma(h)*sp.gamma(sp.Rational(3, 2))))


vals = [ratio(dd) for dd in (1, 2, 3, 4)]
print("      zero-point/count for d = 1..4:", vals)
gate("B1 the ratio is 1, pi/2, 2, 3 pi/4", vals == [1, sp.pi/2, 2, 3*sp.pi/4])
# direct numerical confirmation at d = 3 and d = 2, X = 400
for dd, target in ((3, 2.0), (2, math.pi/2)):
    X = 400.0
    cnt = sum(n**(dd - 1)*math.sqrt(X*X - n*n)/math.pi for n in range(1, 400))
    zp = sum(n**(dd - 1)*n/2 for n in range(1, 401))
    gate(f"B1 direct sums at d = {dd}, X = 400: ratio {zp/cnt:.4f}", abs(zp/cnt - target) < 0.02)
a = sp.symbols('a', positive=True)
E_d = a**(d - 2)
S_d = sp.symbols('s0', positive=True)*a**(d - 1)
T_d = sp.symbols('t0', positive=True)/a
s0, t0 = sp.symbols('s0 t0', positive=True)
sol = sp.solve(sp.Eq(sp.diff(E_d, a), T_d*sp.diff(S_d, a)), s0)[0]
EF = sp.simplify(E_d/(E_d - T_d*S_d.subs(s0, sol)))
gate("B2 the d-dimensional ladder has E/F = d - 1", sp.simplify(EF - (d - 1)) == 0)
agree = [dd for dd in range(2, 13) if sp.simplify(ratio(dd) - (dd - 1)) == 0]
gate("B3 the two ratios agree at d = 3 only (d = 2..12)", agree == [3])

# ------------------------------------------------------------------ C
Lam, N = sp.symbols('Lambda N', positive=True)
Gw = 6*sp.pi/Lam**2
S_l = 3*sp.pi**2*a**2/(2*Gw)
E_l = 3*sp.pi*a/(2*Gw)
gate("C1 S = (pi/4)(Lambda a)^2 and E = Lambda^2 a/4", sp.simplify(S_l - sp.pi/4*(Lam*a)**2) == 0
     and sp.simplify(E_l - Lam**2*a/4) == 0)
sumn = N*(N + 1)/2
gate("C2 S/((pi/2) sum n) -> 1 and E/((1/2a) sum n) -> 1, each with relative error 1/N",
     sp.limit((sp.pi/4*N**2)/(sp.pi/2*sumn), N, sp.oo) == 1
     and sp.simplify((sp.pi/2*sumn - sp.pi/4*N**2)/(sp.pi/4*N**2) - 1/N) == 0)

# ------------------------------------------------------------------ D
x, w, nu = sp.symbols('x w nu', positive=True)
Z = sp.Function('Z')(x, w)
alpha = sp.Function('alpha')(x)
f = 2*nu*sp.log(Z)
res = sp.diff(f, w) - alpha - sp.diff(f, x)**2/2 - nu*sp.diff(f, x, 2)
res = res.subs(sp.Derivative(Z, w), nu*sp.diff(Z, x, 2) + alpha/(2*nu)*Z)
gate("D1 Cole-Hopf with a lapse: the lapse is the potential", sp.simplify(res) == 0)
hbar, m, cl, Phi = sp.symbols('hbar m c_l Phi', positive=True)
Nl = 1 + Phi/cl**2
V = -hbar*((-cl**2*Nl)/(2*(hbar/(2*m))))        # hbar Z_w = (hbar^2/2m) Z_xx - V Z
gate("D2 V = m c^2 + m Phi", sp.simplify(V - (m*cl**2 + m*Phi)) == 0)

# ------------------------------------------------------------------ E
l, q = sp.symbols('l q', positive=True)
gate("E1 dim of harmonic polynomials of degree l on E^4 is (l+1)^2",
     sp.simplify(sp.expand_func(sp.binomial(l + 3, 3) - sp.binomial(l + 1, 3)) - (l + 1)**2) == 0)
rr = sp.symbols('rr', positive=True)
gate("E2 radial part: (d^2/dr^2 + (3/r) d/dr) r^l = l(l+2) r^(l-2)",
     sp.simplify(sp.diff(rr**l, rr, 2) + 3/rr*sp.diff(rr**l, rr) - l*(l + 2)*rr**(l - 2)) == 0)
nn = sp.symbols('n', integer=True, positive=True)
ser = sp.series(q*(1 - q**2)/(1 - q)**4, q, 0, 12).removeO()
gate("E3 sum n^2 q^n = q (1 - q^2)/(1 - q)^4", all(ser.coeff(q, j) == j*j for j in range(1, 12)))

# ------------------------------------------------------------------ F
gate("F1 (l+1)^2 - 2 - 2 = (l-1)(l+3)", sp.expand((l + 1)**2 - 4 - (l - 1)*(l + 3)) == 0)

# ------------------------------------------------------------------ G
Eb = 3*sp.pi*a/(2*Gs) + sp.Rational(31, 240)/a
astar = sp.solve(sp.diff(Eb, a), a)[0]
gate("G1 balance point a^2 = 31 G/(360 pi), Lambda a = sqrt(31/60) < 1",
     sp.simplify(astar**2 - 31*Gs/(360*sp.pi)) == 0
     and sp.simplify((astar*sp.sqrt(6*sp.pi/Gs))**2 - sp.Rational(31, 60)) == 0)
print(f"      balance point {float(astar.subs(Gs, 1)):.4f} sqrt(G);  cutoff leaf 1/Lambda = {1/math.sqrt(6*math.pi):.4f} sqrt(G)")

# ------------------------------------------------------------------ H
ap = sp.symbols('ap', positive=True)
gate("H1 the tension rung integrates to tension x enclosed four-volume",
     sp.integrate(2*sp.pi**2*ap**3, (ap, 0, a)) == sp.pi**2*a**4/2)
gate("H2 the energy rung integrates to S/2 pi",
     sp.simplify(sp.integrate(3*sp.pi*ap/(2*Gs), (ap, 0, a)) - (3*sp.pi**2*a**2/(2*Gs))/(2*sp.pi)) == 0)

# ------------------------------------------------------------------ I
M, R = sp.symbols('M R', real=True)
dens = ((Lam**2 - M**2)**2 - R/6*(Lam**2 - M**2))/(8*sp.pi**2)
Mpart = sp.expand(dens - dens.subs(M, 0))
gate("I1 M-dependent part of the count: (1/8 pi^2)[M^4 + (R/6) M^2 - 2 Lambda^2 M^2]",
     sp.expand(Mpart - (M**4 + R/6*M**2 - 2*Lam**2*M**2)/(8*sp.pi**2)) == 0)
Eend = -(R/4 + M**2)
a4 = sp.expand(4*(Eend**2/2 + R*Eend/6))
gate("I2 the a_4 trace contains 2 M^4 + (1/3) R M^2; against 2 (dM)^2 that is xi = 1/6",
     a4.coeff(M, 4) == 2 and a4.coeff(M, 2) == R/3 and sp.Rational(1, 3)/2 == sp.Rational(1, 6))
g2 = math.pi**2/2
gate(f"I3 the step's f_0 = 1 in CCM's relation gives g^2 = {g2:.2f} > 10 x 0.43", g2 > 4.3)

# ------------------------------------------------------------------ J
def F_closed(v):
    v = mp.mpf(v)
    return mp.zeta(3)/(4*mp.pi**2) - mp.pi/6*v**3 - mp.pi*mp.quad(lambda t: t**2/mp.expm1(2*mp.pi*t), [0, v])


def F_adls(v):
    v = mp.mpf(v)
    e = mp.exp(-2*mp.pi*v)
    return -(mp.pi*v**3/6 - mp.polylog(3, e)/(4*mp.pi**2) - v/(2*mp.pi)*mp.polylog(2, e) - v**2/2*mp.polylog(1, e))


def F_direct(v):
    v = mp.mpf(v)
    qq = 1 + 1j*v
    dZp = (mp.diff(lambda s: mp.zeta(s - 2, qq), 0) - 2j*v*mp.diff(lambda s: mp.zeta(s - 1, qq), 0)
           - v**2*mp.diff(lambda s: mp.zeta(s, qq), 0))
    return -mp.re(dZp)


okJ = True
for v in ('0.3', '1', '2.5'):
    okJ &= abs(F_closed(v) - F_adls(v)) < mp.mpf(10)**-20 and abs(F_direct(v) - F_adls(v)) < mp.mpf(10)**-12
gate("J1 x02's closed form = minus ADLS eq. (50) = the direct zeta determinant, at nu = 0.3, 1, 2.5", okJ)
# (first run crashed here: a string was passed to mp.diff; typing slip, claim unchanged)
okJ2 = all(abs(mp.diff(F_adls, mp.mpf(v))/(2*mp.mpf(v)) + mp.pi/4*mp.mpf(v)*mp.coth(mp.pi*mp.mpf(v))) < mp.mpf(10)**-15
           for v in ('0.3', '1', '2.5'))
gate("J2 dF/d(nu^2) = -(pi/4) nu coth(pi nu)  (KPS eq. 91)", okJ2)
t = sp.symbols('t', positive=True)
dFD = sp.pi*(t**2 + sp.Rational(1, 4)) - 2*sp.pi*(t**2 + sp.Rational(1, 4))/(sp.exp(2*sp.pi*t) + 1)
gate("J3 dF_D/d(nu^2) = (4 nu^2 + 1) pi tanh(pi nu)/(8 nu)  (KPS eq. 99)",
     sp.simplify((dFD/(2*t) - (4*t**2 + 1)*sp.pi*sp.tanh(sp.pi*t)/(8*t)).rewrite(sp.exp)) == 0)

print("\nALL PASS" if ok else "\nSOME FAIL")
