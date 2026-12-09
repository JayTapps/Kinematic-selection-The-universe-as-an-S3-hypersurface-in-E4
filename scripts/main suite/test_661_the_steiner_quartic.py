"""test_661 -- the leaf's Steiner quartic in the advance: Alexandrov-Fenchel is Newton's inequalities, the round leaf is
its fourfold zero, and real zeros alone do not select roundness.

Derivation §34g; ledger row 168. From Fable's x19 (rh/fable_nov26, 15 November), rewritten and extended (3 December):
x19's registered expectation Z2 is kept as P4; P5 is new and corrects NOTES §16.5's "only the round leaf has all four
zeros real".

The collar's four-volume (§34, row 39) is V(Omega + delta B) = sum_j C(4,j) W_j delta^j, a quartic in the advance
delta, with W_0 the volume and W_4 = pi^2/2. A convex leaf is given by its support function; for zonal leaves
h(chi) on S^3 the quermassintegrals are one-dimensional integrals.

Claims registered before the run:
 P1. The advance acts on the quartic by shifts: for every body below, the zeros after an advance of 0.3 are the zeros
     before it, shifted by -0.3 (to 1e-6).
 P2. Alexandrov-Fenchel, W_j^2 >= W_(j-1) W_(j+1), is Newton's inequalities for this quartic: (a) a quartic with four
     real zeros satisfies them (checked on 200 random real-rooted quartics with positive coefficients); (b) all three
     are equalities exactly when the quartic is W_0 (1 + delta/R)^4, a fourfold zero (symbolic); (c) in canon's
     notation (Remark 34g.5, W_k = int sigma_k, V the enclosed volume, V(delta) = V + W_0 delta + W_1 delta^2/2
     + W_2 delta^3/3 + W_3 delta^4/4) the three are 3 W_0^2 >= 4 V W_1, W_1^2 >= 3 W_0 W_2 and W_2^2 >= 3 W_1 W_3
     (symbolic).
 P3. The round leaf of radius R: one fourfold zero at -R.
 P4. Near the round leaf, smooth convex zonal deformations h = 1 + eps Y_l (l = 2, 3; eps = 0.02, 0.05, 0.1 where
     convex) satisfy every Newton inequality strictly and split the fourfold zero into two real zeros and a complex
     pair whose imaginary part is linear in eps (ratios within 3% of the eps ratios).
 P5. Real zeros alone do not single out the round leaf. The 4-cube of unit side has intrinsic volumes C(4, j), so its
     quartic is 1 + 8 delta + 6 pi delta^2 + (16 pi/3) delta^3 + (pi^2/2) delta^4: four sign changes on
     [-1.7, -1.3, -0.8, -0.4, 0] at 40 digits, so four real zeros (about -1.557, -1.033, -0.592, -0.213). Its parallel
     body C + rB, a C^(1,1) convex body, has the same zeros shifted by -r. Boxes 2 x 1 x 1 x 1 and 5 x 1 x 1 x 1 also
     have four real zeros.
 P6. Control, two dimensions: A + L t + pi t^2 has real zeros iff L^2 >= 4 pi A, the isoperimetric inequality, which
     every convex body satisfies (square, disk with a double zero, 3:1 ellipse).

[P2 (c) added 3 December 2026, after the first run of P1-P6, and registered before its own run: the canon-notation
form of the three Newton inequalities, for Remark 34g.6.]

Exits 0 if every check passes, 1 otherwise.
"""
import itertools
import random
import sys

import mpmath as mp
import numpy as np
import sympy as sp

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


chi = sp.symbols('chi')
meas = 4*sp.pi*sp.sin(chi)**2


def quermass(hexpr):
    rad = sp.diff(hexpr, chi, 2) + hexpr
    tan = sp.diff(hexpr, chi)*sp.cos(chi)/sp.sin(chi) + hexpr
    fs = [sp.lambdify(chi, e*meas, 'mpmath') for e in (hexpr*rad*tan**2/4, rad*tan**2/4, (2*rad*tan + tan**2)/12,
                                                         (rad + 2*tan)/12)]
    mp.mp.dps = 30
    V = [mp.quad(g, mp.linspace(0, mp.pi, 9)) for g in fs] + [mp.pi**2/2]
    convex = all(sp.lambdify(chi, e, 'mpmath')(x) > 0 for e in (rad, tan) for x in mp.linspace(0.01, mp.pi - 0.01, 200))
    return [float(v) for v in V], convex


def zeros(V):
    return np.roots([V[4], 4*V[3], 6*V[2], 4*V[1], V[0]])


def newton(V):
    return [V[j]**2 - V[j - 1]*V[j + 1] for j in (1, 2, 3)]


# P3 and P1 for the round leaf
V, _ = quermass(sp.Integer(1) + 0*chi)
z = zeros(V)
okP3 = np.allclose(z, -1, atol=2e-3) and max(abs(x) for x in newton(V)) < 1e-9
print("      round leaf:", np.round(z, 4))

# P4 and P1 for zonal deformations
Y = {2: 4*sp.cos(chi)**2 - 1, 3: 8*sp.cos(chi)**3 - 4*sp.cos(chi)}
okP1 = True
okP4 = True
for l in (2, 3):
    ims = []
    for e in (0.02, 0.05, 0.1):
        hexpr = 1 + e*Y[l]
        V, cv = quermass(hexpr)
        z = zeros(V)
        V2, _ = quermass(hexpr + sp.Rational(3, 10))
        okP1 &= np.allclose(np.sort_complex(zeros(V2) + 0.3), np.sort_complex(z), atol=1e-6)
        nreal = int(np.sum(np.abs(z.imag) < 1e-7))
        print(f"      l = {l}, eps = {e}: convex {cv}; zeros {np.round(z, 5)}; Newton gaps "
              f"{[f'{x:.2e}' for x in newton(V)]}")
        if cv:
            okP4 &= nreal == 2 and min(newton(V)) > 0
            ims.append((e, max(abs(z.imag))))
    for (e1, i1), (e2, i2) in zip(ims, ims[1:]):
        okP4 &= abs((i2/i1)/(e2/e1) - 1) < 0.03

# P2 (a): random real-rooted quartics with negative zeros have positive coefficients and satisfy Newton
random.seed(1)
okP2a = True
for _ in range(200):
    rts = [-random.uniform(0.1, 3) for _ in range(4)]
    c = np.poly(rts)[::-1]                                   # c[j] = coefficient of delta^j
    Vn = [c[j]/sp.binomial(4, j) for j in range(5)]
    okP2a &= all(float(Vn[j])**2 - float(Vn[j - 1])*float(Vn[j + 1]) >= -1e-12 for j in (1, 2, 3))
# P2 (b): Newton equalities <=> geometric W_j = W_0 r^j <=> W_0 (1 + r delta)^4
W0, r, dl = sp.symbols('W0 r delta', positive=True)
Wg = [W0*r**j for j in range(5)]
quart = sum(sp.binomial(4, j)*Wg[j]*dl**j for j in range(5))
okP2b = sp.expand(quart - W0*(1 + r*dl)**4) == 0 and all(sp.simplify(Wg[j]**2 - Wg[j - 1]*Wg[j + 1]) == 0
                                                        for j in (1, 2, 3))
w = sp.symbols('w0:5', positive=True)
sol = sp.solve([w[1]**2 - w[0]*w[2], w[2]**2 - w[1]*w[3], w[3]**2 - w[2]*w[4]], [w[2], w[3], w[4]], dict=True)
okP2b &= len(sol) == 1 and all(sp.simplify(sol[0][w[j]] - w[0]*(w[1]/w[0])**j) == 0 for j in (2, 3, 4))
# P2 (c): the same three in canon's notation
Vc, w0, w1, w2, w3 = sp.symbols('V W_0 W_1 W_2 W_3', positive=True)
Qc = [Vc, w0/4, w1/12, w2/12, w3/4]                       # V(delta) = sum C(4,j) Q_j delta^j
okP2c = sp.expand(sum(sp.binomial(4, j)*Qc[j]*dl**j for j in range(5))
                  - (Vc + w0*dl + w1*dl**2/2 + w2*dl**3/3 + w3*dl**4/4)) == 0
okP2c &= sp.simplify(48*(Qc[1]**2 - Qc[0]*Qc[2]) - (3*w0**2 - 4*Vc*w1)) == 0
okP2c &= sp.simplify(144*(Qc[2]**2 - Qc[1]*Qc[3]) - (w1**2 - 3*w0*w2)) == 0
okP2c &= sp.simplify(144*(Qc[3]**2 - Qc[2]*Qc[4]) - (w2**2 - 3*w1*w3)) == 0
gate("P1 the advance acts on the quartic by shifts (zeros move by -0.3 under an advance of 0.3)", okP1)
gate("P2 Alexandrov-Fenchel is Newton's inequalities: real zeros imply them; all equalities iff a fourfold zero",
     okP2a and okP2b and okP2c)
gate("P3 the round leaf: one fourfold zero at -R, every Newton inequality an equality", okP3)
gate("P4 smooth convex zonal deformations: Newton strict, two real zeros and a complex pair, linear in eps", okP4)

# P5
mp.mp.dps = 40
kap = [mp.mpf(1), mp.mpf(2), mp.pi, 4*mp.pi/3, mp.pi**2/2]


def steiner_coeffs(Vint):          # intrinsic volumes V_0..V_4 -> coefficients of delta^0..delta^4
    c = [mp.mpf(0)]*5
    for j in range(5):
        c[4 - j] += Vint[j]*kap[4 - j]
    return c


def box(sides):
    return [mp.mpf(1)] + [sum(mp.fprod(cmb) for cmb in itertools.combinations([mp.mpf(s) for s in sides], j))
                          for j in range(1, 5)]


cube = steiner_coeffs(box((1, 1, 1, 1)))
target = [1, 8, 6*mp.pi, 16*mp.pi/3, mp.pi**2/2]
pcube = lambda t: sum(cube[j]*t**j for j in range(5))
signs = [mp.sign(pcube(mp.mpf(t))) for t in ('-1.7', '-1.3', '-0.8', '-0.4', '0')]
changes = sum(1 for s1, s2 in zip(signs, signs[1:]) if s1 != s2)
zc = sorted(mp.polyroots(cube[::-1], maxsteps=200, extraprec=60), key=lambda q: mp.re(q))
print("      4-cube zeros:", [mp.nstr(q, 6) for q in zc])
rr = mp.mpf('0.25')
shifted = [sum(cube[j]*mp.binomial(j, i)*rr**(j - i) for j in range(i, 5)) for i in range(5)]   # p(delta + r)
zs = sorted(mp.polyroots(shifted[::-1], maxsteps=200, extraprec=60), key=lambda q: mp.re(q))
okP5 = (all(abs(cube[j] - target[j]) < mp.mpf(10)**-35 for j in range(5)) and changes == 4
        and all(abs(mp.im(q)) < mp.mpf(10)**-25 for q in zc)
        and all(abs(a1 - (a2 - rr)) < mp.mpf(10)**-25 for a1, a2 in zip(zs, zc)))
for sides in ((2, 1, 1, 1), (5, 1, 1, 1)):
    zb = mp.polyroots(steiner_coeffs(box(sides))[::-1], maxsteps=200, extraprec=60)
    okP5 &= all(abs(mp.im(q)) < mp.mpf(10)**-25 for q in zb)
gate("P5 the 4-cube, its parallel bodies and two boxes have four real zeros: real zeros do not select roundness", okP5)

# P6
okP6 = True
for A, Lp in ((1, 4), (mp.pi, 2*mp.pi), (mp.pi*3, 4*mp.ellipe(1 - mp.mpf(1)/9)*3)):
    disc = Lp**2 - 4*mp.pi*A
    okP6 &= disc >= -mp.mpf(10)**-25
okP6 &= abs((2*mp.pi)**2 - 4*mp.pi*mp.pi) < mp.mpf(10)**-30       # the disk: double zero
gate("P6 control, two dimensions: real zeros <=> isoperimetric inequality, true for every convex body", okP6)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
